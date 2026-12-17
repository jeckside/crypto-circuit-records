import BoolCert.Spec

/-!
# Kernel-Evaluated NCFF Parser for Zero-NOT `{AND, XOR, XNOR}` S-Box Circuits

Embeds the exact raw bytes of a `.circ.txt` NCFF file as 7-byte hex chunks (`fileBytes`, matching
`XorCert.Parse`), lexes and parses strictly `{AND, XOR, XNOR}` gates inside `begin SLP .. end SLP`
(rejecting any `NOT`, `OR`, `NAND`, duplicate names, or undefined operands), and produces a `Circuit`
verified inside the Lean 4 kernel (`decide +kernel`).
-/

namespace BoolCert.Parse

def takeBytes (v len : Nat) : Nat → List Nat → List Nat
  | 0, acc => acc
  | k + 1, acc => takeBytes v len k ((v >>> (8 * (len - 1 - k))) % 256 :: acc)

def chunkBytes (v : Nat) : Option (List Nat) :=
  let len := Nat.log2 v / 8
  bif Nat.beq (v >>> (8 * len)) 1 && Nat.ble len 7 then some (takeBytes v len len []) else none

def fileBytes : List Nat → Option (List Nat)
  | [] => some []
  | v :: vs =>
    match chunkBytes v, fileBytes vs with
    | some a, some b => some (a ++ b)
    | _, _ => none

def pushTok (tok : List Nat) (line : List (List Nat)) : List (List Nat) :=
  match tok with
  | [] => line
  | _ => tok.reverse :: line

def pushLine (line : List (List Nat)) (ls : List (List (List Nat))) : List (List (List Nat)) :=
  match line with
  | [] => ls
  | _ => line.reverse :: ls

def lexAux : List Nat → Bool → List Nat → List (List Nat) → List (List (List Nat)) →
    List (List (List Nat))
  | [], _, tok, line, ls => (pushLine (pushTok tok line) ls).reverse
  | b :: bs, com, tok, line, ls =>
    bif Nat.blt 37 b then
      (bif com then lexAux bs true [] line ls else lexAux bs false (b :: tok) line ls)
    else bif Nat.beq b 10 then lexAux bs false [] [] (pushLine (pushTok tok line) ls)
    else bif com then lexAux bs true [] line ls
    else bif Nat.beq b 37 || Nat.beq b 35 then lexAux bs true [] (pushTok tok line) ls
    else bif Nat.beq b 32 || Nat.beq b 9 || Nat.beq b 13 then lexAux bs false [] (pushTok tok line) ls
    else lexAux bs false (b :: tok) line ls

def lex (bs : List Nat) : List (List (List Nat)) := lexAux bs false [] [] []

def eqB : List Nat → List Nat → Bool
  | [], [] => true
  | a :: as, b :: bs => Nat.beq a b && eqB as bs
  | _, _ => false

def rawKey (t : List Nat) : Nat := t.foldl (fun k b => k * 256 + b) 1

def isDigit (b : Nat) : Bool := Nat.blt 47 b && Nat.blt b 58
def isLetter (b : Nat) : Bool := (Nat.blt 64 b && Nat.blt b 91) || (Nat.blt 96 b && Nat.blt b 123)

def decimal (t : List Nat) : Option Nat :=
  match t with
  | [] => none
  | [48] => some 0
  | 48 :: _ => none
  | _ => bif t.all isDigit then some (t.foldl (fun k b => k * 10 + (b - 48)) 0) else none

def keyOf (t : List Nat) : Nat :=
  match t with
  | c :: ds =>
    bif isLetter c then
      match decimal ds with
      | some d => 2 * (128 * d + c)
      | none => 2 * rawKey t + 1
    else 2 * rawKey t + 1
  | [] => 1

def digitsAux : Nat → Nat → List Nat → List Nat
  | 0, _, acc => acc
  | f + 1, v, acc =>
    bif Nat.blt v 10 then (v + 48) :: acc else digitsAux f (v / 10) ((v % 10 + 48) :: acc)

def digits (v : Nat) : List Nat := digitsAux 40 v []

def splitName (t : List Nat) : Option (List Nat × Nat) :=
  let p := t.takeWhile isLetter
  match p with
  | [] => none
  | _ => (decimal (t.drop p.length)).map fun a => (p, a)

def splitColon : List Nat → List Nat → Option (List Nat × List Nat)
  | [], _ => none
  | b :: bs, acc => bif Nat.beq b 58 then some (acc.reverse, bs) else splitColon bs (b :: acc)

def rangeKeys (p : List Nat) : Nat → Nat → List Nat
  | 0, _ => []
  | c + 1, a => keyOf (p ++ digits a) :: rangeKeys p c (a + 1)

def expandTok (t : List Nat) : Option (List Nat) :=
  match splitColon t [] with
  | none => some [keyOf t]
  | some (l, r) =>
    match splitName l, splitName r with
    | some (p, a), some (q, b) =>
      bif eqB p q && Nat.ble a b then some (rangeKeys p (b + 1 - a) a) else none
    | _, _ => none

def expandToks : List (List Nat) → Option (List Nat)
  | [] => some []
  | t :: ts =>
    match expandTok t, expandToks ts with
    | some a, some b => some (a ++ b)
    | _, _ => none

def isNone : Option Nat → Bool
  | none => true
  | some _ => false

inductive Trie where
  | leaf
  | node (v : Option Nat) (l r : Trie)

def Trie.find : Trie → Nat → Option Nat
  | .leaf, _ => none
  | .node v l r, k =>
    bif Nat.beq k 0 then v else bif Nat.beq (k % 2) 0 then l.find (k / 2) else r.find (k / 2)

def Trie.insert : Nat → Trie → Nat → Nat → Option Trie
  | 0, _, _, _ => none
  | f + 1, t, k, i =>
    let (v, l, r) := match t with
      | .leaf => ((none : Option Nat), Trie.leaf, Trie.leaf)
      | .node v l r => (v, l, r)
    bif Nat.beq k 0 then (bif isNone v then some (.node (some i) l r) else none)
    else bif Nat.beq (k % 2) 0 then (Trie.insert f l (k / 2) i).map fun l' => .node v l' r
    else (Trie.insert f r (k / 2) i).map fun r' => .node v l r'

def keyFuel : Nat := 520

def addInputs : List Nat → Nat → Trie → Option Trie
  | [], _, t => some t
  | k :: ks, i, t =>
    match t.insert keyFuel k i with
    | some t' => addInputs ks (i + 1) t'
    | none => none

def resolve (t : Trie) : List Nat → Option (List Nat)
  | [] => some []
  | k :: ks =>
    match t.find k, resolve t ks with
    | some i, some os => some (i :: os)
    | _, _ => none

structure St where
  phase : Nat
  inputs : Option (List Nat)
  outputs : Option (List Nat)
  table : Trie
  count : Nat
  gates : List Gate

def tokInputs  : List Nat := [73, 110, 112, 117, 116, 115, 58]      -- "Inputs:"
def tokOutputs : List Nat := [79, 117, 116, 112, 117, 116, 115, 58] -- "Outputs:"
def tokBegin   : List Nat := [98, 101, 103, 105, 110]               -- "begin"
def tokEnd     : List Nat := [101, 110, 100]                        -- "end"
def tokSLP     : List Nat := [83, 76, 80]                           -- "SLP"
def tokCircuit : List Nat := [99, 105, 114, 99, 117, 105, 116]      -- "circuit"
def tokAND     : List Nat := [65, 78, 68]                           -- "AND"
def tokXOR     : List Nat := [88, 79, 82]                           -- "XOR"
def tokXNOR    : List Nat := [88, 78, 79, 82]                       -- "XNOR"

def gateLine (s : St) (op : GateOp) (z a b : List Nat) : Option St :=
  match s.table.find (keyOf a), s.table.find (keyOf b) with
  | some ia, some ib =>
    (s.table.insert keyFuel (keyOf z) s.count).map fun t =>
      { s with table := t, count := s.count + 1, gates := ⟨op, ia, ib⟩ :: s.gates }
  | _, _ => none

def isPair : List (List Nat) → List Nat → List Nat → Bool
  | [a, b], x, y => eqB a x && eqB b y
  | _, _, _ => false

def stepLine (s : St) (line : List (List Nat)) : Option St :=
  match s.phase with
  | 0 =>
    bif isPair line tokBegin tokSLP then
      match s.inputs with
      | some ins =>
        match addInputs ins 0 .leaf with
        | some t => some { s with phase := 1, table := t, count := ins.length }
        | none => none
      | none => none
    else
      match line with
      | b :: rest =>
        bif eqB b tokInputs then
          match s.inputs, expandToks rest with
          | none, some ks => some { s with inputs := some ks }
          | _, _ => none
        else bif eqB b tokOutputs then
          match s.outputs, expandToks rest with
          | none, some ks => some { s with outputs := some ks }
          | _, _ => none
        else some s
      | [] => some s
  | 1 =>
    bif isPair line tokEnd tokSLP then some { s with phase := 2 }
    else
      match line with
      | [op, z, a, b] =>
        bif eqB op tokAND then gateLine s .and z a b
        else bif eqB op tokXOR then gateLine s .xor z a b
        else bif eqB op tokXNOR then gateLine s .xnor z a b
        else none
      | _ => none
  | _ => bif isPair line tokEnd tokCircuit then some s else none

def stepLines : Option St → List (List (List Nat)) → Option St
  | s, [] => s
  | none, _ :: _ => none
  | some s, l :: ls => stepLines (stepLine s l) ls

def parseCircuitBytes (bs : List Nat) : Option Circuit :=
  match stepLines (some ⟨0, none, none, .leaf, 0, []⟩) (lex bs) with
  | some s =>
    match s.phase, s.inputs, s.outputs with
    | 2, some ins, some outs =>
      (resolve s.table outs).map fun os =>
        { n := ins.length, gates := s.gates.reverse, outputs := os }
    | _, _, _ => none
  | none => none

/-- Parse a NIST NCFF zero-NOT S-box circuit file encoded as 7-byte chunks. -/
def parseCircuit (chunks : List Nat) : Option Circuit :=
  (fileBytes chunks).bind parseCircuitBytes

end BoolCert.Parse
