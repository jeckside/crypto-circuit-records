/-!
# BoolCert Specification: Zero-NOT `{AND, XOR, XNOR}` Circuits for 8-Bit Cryptographic S-Boxes

Everything a verifier must trust about the meaning of a nonlinear S-box certificate lives in this file.
Zero `NOT` gates are permitted by construction (`GateOp` has only `and`, `xor`, `xnor`).

Bit ordering (`msb0`, matching NIST NCFF & RFC 3713/5794/6114/7801/8998):
* Input signal `j` (`0 ≤ j < 8`) on byte `x : Nat` (`x < 256`) has Boolean value `x.testBit (7 - j)`.
* Output signal `i` (`0 ≤ i < 8`) on byte `x` must equal `(sbox.getD x 0).testBit (7 - i)`.
-/

namespace BoolCert

/-- Permitted 2-input Boolean gates: strictly zero-NOT `{AND, XOR, XNOR}`. -/
inductive GateOp where
  | and
  | xor
  | xnor
  deriving Repr, DecidableEq

/-- A single 2-input gate `z := a op b`. -/
structure Gate where
  op : GateOp
  a : Nat
  b : Nat
  deriving Repr, DecidableEq

/-- A straight-line zero-NOT Boolean circuit over `n` inputs. -/
structure Circuit where
  n : Nat
  gates : List Gate
  outputs : List Nat
  deriving Repr, DecidableEq

/-- An 8-bit S-box lookup table (256 output bytes, each `< 256`). -/
abbrev SBoxTable := List Nat

/-- Evaluate one gate on two Booleans. -/
def evalOp : GateOp → Bool → Bool → Bool
  | .and, x, y => x && y
  | .xor, x, y => x ^^ y
  | .xnor, x, y => !(x ^^ y)

/-- Value of one gate given the values of all earlier signals. -/
def gateVal (vs : List Bool) (g : Gate) : Bool :=
  evalOp g.op (vs.getD g.a false) (vs.getD g.b false)

/-- Execute gates sequentially, appending each signal's Boolean value. -/
def runGates : List Gate → List Bool → List Bool
  | [], vs => vs
  | g :: gs, vs => runGates gs (vs ++ [gateVal vs g])

/-- Input assignment (msb0) on byte `x`: wire `j` is bit `7 - j` of `x`. -/
def inputBits8 (x : Nat) : List Bool :=
  (List.range 8).map fun j => x.testBit (7 - j)

/-- Expected output bits (msb0) of an 8-bit S-box table on byte `x`. -/
def sboxBits8 (tbl : SBoxTable) (x : Nat) : List Bool :=
  let y := tbl.getD x 0
  (List.range 8).map fun i => y.testBit (7 - i)

/-- Values of all signals (8 inputs followed by each gate) on byte `x`. -/
def Circuit.signals8 (c : Circuit) (x : Nat) : List Bool :=
  runGates c.gates (inputBits8 x)

/-- Values of all outputs on byte `x`. -/
def Circuit.eval8 (c : Circuit) (x : Nat) : List Bool :=
  c.outputs.map fun o => (c.signals8 x).getD o false

/-- Every gate reads strictly earlier signals; every output names a valid signal. -/
def WellFormed (c : Circuit) : Prop :=
  (∀ k (h : k < c.gates.length), c.gates[k].a < c.n + k ∧ c.gates[k].b < c.n + k) ∧
  (∀ o ∈ c.outputs, o < c.n + c.gates.length)

/-- Correctness on all 256 8-bit inputs (strictly 8 inputs, 8 outputs, zero-NOT by type). -/
def ComputesSBox8 (c : Circuit) (tbl : SBoxTable) : Prop :=
  c.n = 8 ∧ c.outputs.length = 8 ∧ tbl.length = 256 ∧ WellFormed c ∧
  ∀ x : Nat, x < 256 → c.eval8 x = sboxBits8 tbl x

/-- Gate-depth step (inputs = 0; every gate adds +1). -/
def gdStep (ds : List Nat) (g : Gate) : List Nat :=
  ds ++ [max (ds.getD g.a 0) (ds.getD g.b 0) + 1]

/-- Multiplicative-depth step (inputs = 0; `AND` adds +1, `XOR`/`XNOR` adds +0). -/
def adStep (ds : List Nat) (g : Gate) : List Nat :=
  let inc := match g.op with | .and => 1 | .xor => 0 | .xnor => 0
  ds ++ [max (ds.getD g.a 0) (ds.getD g.b 0) + inc]

/-- Gate depth of every signal. -/
def Circuit.gateDepths (c : Circuit) : List Nat :=
  c.gates.foldl gdStep (List.replicate c.n 0)

/-- Multiplicative (AND) depth of every signal. -/
def Circuit.andDepths (c : Circuit) : List Nat :=
  c.gates.foldl adStep (List.replicate c.n 0)

/-- Circuit gate depth: maximum gate depth over all outputs. -/
def Circuit.gateDepth (c : Circuit) : Nat :=
  (c.outputs.map fun o => c.gateDepths.getD o 0).foldr max 0

/-- Circuit multiplicative depth: maximum AND depth over all outputs. -/
def Circuit.andDepth (c : Circuit) : Nat :=
  (c.outputs.map fun o => c.andDepths.getD o 0).foldr max 0

/-- Total gate count `G`. -/
def Circuit.gateCount (c : Circuit) : Nat := c.gates.length

/-- Total AND gate count `A`. -/
def Circuit.andCount (c : Circuit) : Nat :=
  c.gates.foldl (fun acc g => match g.op with | .and => acc + 1 | _ => acc) 0

/-- Every gate signal `n + k` is used either as an output or as an operand of a later gate (`dead = 0`). -/
def NoDeadGates (c : Circuit) : Prop :=
  ∀ k, k < c.gates.length →
    (c.n + k ∈ c.outputs) ∨
    ∃ j, k < j ∧ ∃ h : j < c.gates.length, c.gates[j].a = c.n + k ∨ c.gates[j].b = c.n + k

/-- **The `A/AD/G/GD` Zero-NOT Zero-Dead Certificate Claim.** -/
def Certified (c : Circuit) (tbl : SBoxTable) (A AD G GD : Nat) : Prop :=
  ComputesSBox8 c tbl ∧
  NoDeadGates c ∧
  c.andCount = A ∧
  c.andDepth = AD ∧
  c.gateCount = G ∧
  c.gateDepth = GD

end BoolCert
