import BoolCert.Spec

/-!
# Kernel-Reducible 256-Bit GMP Truth-Table Checker for Zero-NOT 8-Bit S-Box Circuits

Each signal's complete 256-input truth table is packed into a single `Nat < 2^256`:
bit `x` (`0 ≤ x < 256`) of `tt` is the signal's Boolean value on input byte `x`.
Lean 4's kernel delegates `Nat.land`, `Nat.lor`, and `Nat.xor` on literals to GMP.
-/

namespace BoolCert

/-- `(2^256) - 1`: all 256 truth-table bits set to 1. -/
def all256 : Nat := 2 ^ 256 - 1

/-- Exact 256-bit truth table of input wire `j` (`0 ≤ j < 8`, msb0: wire `j` = bit `7 - j` of `x`). -/
def inputTTAux (j : Nat) : Nat → Nat
  | 0 => 0
  | k + 1 => inputTTAux j k ||| (bif Nat.testBit k (7 - j) then 2 ^ k else 0)

def inputTT (j : Nat) : Nat := inputTTAux j 256

/-- Expected 256-bit truth table of S-box output bit `i` (`0 ≤ i < 8`, msb0). -/
def sboxTTAux (i : Nat) : List Nat → Nat → Nat
  | [], _ => 0
  | y :: ys, x => (bif Nat.testBit y (7 - i) then 2 ^ x else 0) ||| sboxTTAux i ys (x + 1)

def sboxTT (tbl : SBoxTable) (i : Nat) : Nat := sboxTTAux i tbl 0

/-- Signal metadata `(tt, ad, gd)` kept newest-first during kernel reduction. -/
structure Sig where
  tt : Nat
  ad : Nat
  gd : Nat
  deriving Repr, DecidableEq

def zeroSig : Sig := ⟨0, 0, 0⟩

def getR : List Sig → Nat → Sig
  | [], _ => zeroSig
  | s :: _, 0 => s
  | _ :: l, i + 1 => getR l i

/-- Combine two operand signals under `op`. -/
def combine (op : GateOp) (p q : Sig) : Sig :=
  match op with
  | .and  => ⟨p.tt &&& q.tt, Nat.max p.ad q.ad + 1, Nat.max p.gd q.gd + 1⟩
  | .xor  => ⟨p.tt ^^^ q.tt, Nat.max p.ad q.ad,     Nat.max p.gd q.gd + 1⟩
  | .xnor => ⟨(p.tt ^^^ q.tt) ^^^ all256, Nat.max p.ad q.ad, Nat.max p.gd q.gd + 1⟩

/-- Initial 8-input table (newest-first: wire `k-1` at head, wire `0` at tail). -/
def inputTableAux : Nat → List Sig
  | 0 => []
  | k + 1 => ⟨inputTT k, 0, 0⟩ :: inputTableAux k

def inputTable8 : List Sig := inputTableAux 8

/-- Execute all gates in forward order, checking well-formedness and accumulating `(table, andCount)`. -/
def run : List Gate → List Sig → Nat → Nat → Option (List Sig × Nat)
  | [], acc, _, ac => some (acc, ac)
  | g :: gs, acc, len, ac =>
    bif Nat.blt g.a len && Nat.blt g.b len then
      let s := combine g.op (getR acc (len - 1 - g.a)) (getR acc (len - 1 - g.b))
      let ac' := match g.op with | .and => ac + 1 | _ => ac
      run gs (s :: acc) (len + 1) ac'
    else none

/-- Check outputs `i, i+1, ...` against expected S-box truth tables, tracking `(maxAD, maxGD)`. -/
def checkOuts (tbl : SBoxTable) (acc : List Sig) (total : Nat) :
    Nat → List Nat → Option (Nat × Nat)
  | _, [] => some (0, 0)
  | i, o :: os =>
    bif Nat.blt o total then
      let s := getR acc (total - 1 - o)
      bif Nat.beq s.tt (sboxTT tbl i) then
        match checkOuts tbl acc total (i + 1) os with
        | none => none
        | some (ad, gd) => some (Nat.max s.ad ad, Nat.max s.gd gd)
      else none
    else none

/-- Bitmask of all signals directly referenced by `outputs` (bit `o` set iff `o ∈ outputs`). -/
def outMask : List Nat → Nat
  | [] => 0
  | o :: os => 2 ^ o ||| outMask os

/-- Backward pass over reversed gates verifying every gate signal `n + k` is used (`used.testBit (n + k)`),
and adding its operands' usage bits as we walk backward. -/
def checkNoDeadRev : List Gate → Nat → Nat → Bool
  | [], _, _ => true
  | g :: gs, sigId, used =>
    bif used.testBit sigId then
      checkNoDeadRev gs (sigId - 1) (used ||| 2 ^ g.a ||| 2 ^ g.b)
    else false

/-- Full executable certificate checker for an 8-bit zero-NOT S-box circuit. -/
def check (c : Circuit) (tbl : SBoxTable) (A AD G GD : Nat) : Bool :=
  Nat.beq c.n 8 &&
  Nat.beq c.outputs.length 8 &&
  Nat.beq tbl.length 256 &&
  Nat.beq c.gates.length G &&
  match run c.gates inputTable8 8 0 with
  | none => false
  | some (acc, ac) =>
    Nat.beq ac A &&
    checkNoDeadRev c.gates.reverse (8 + c.gates.length - 1) (outMask c.outputs) &&
    match checkOuts tbl acc (8 + c.gates.length) 0 c.outputs with
    | none => false
    | some (ad, gd) => Nat.beq ad AD && Nat.beq gd GD

end BoolCert
