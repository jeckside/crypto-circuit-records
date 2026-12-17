import BoolCert.Spec
import BoolCert.Check

/-!
# Soundness of `BoolCert.check`

Proves `check_sound : check c tbl A AD G GD = true → Certified c tbl A AD G GD`
using ONLY Lean 4's standard axioms (`propext`, `Classical.choice`, `Quot.sound`),
zero `sorry`, and zero `native_decide`.
-/

namespace BoolCert

/-! ## Bitwise truth-table lemmas -/

theorem testBit_all256 (x : Nat) (hx : x < 256) : all256.testBit x = true := by
  unfold all256
  rw [Nat.testBit_two_pow_sub_one]
  exact decide_eq_true hx

theorem testBit_evalOp (op : GateOp) (p q : Sig) (x : Nat) (hx : x < 256) :
    (combine op p q).tt.testBit x = evalOp op (p.tt.testBit x) (q.tt.testBit x) := by
  cases op with
  | and =>
    simp [combine, evalOp, Nat.testBit_and]
  | xor =>
    simp [combine, evalOp, Nat.testBit_xor]
  | xnor =>
    simp [combine, evalOp, Nat.testBit_xor, testBit_all256 x hx]

theorem testBit_inputTTAux (j m x : Nat) :
    (inputTTAux j m).testBit x = (decide (x < m) && x.testBit (7 - j)) := by
  induction m with
  | zero =>
    simp [inputTTAux]
  | succ m ih =>
    simp only [inputTTAux, Nat.testBit_or, ih]
    by_cases hxm : x < m
    · have hne : m ≠ x := by omega
      have hlt : x < m + 1 := by omega
      cases hm : m.testBit (7 - j) <;> simp [hxm, hlt, hne]
    · by_cases heq : x = m
      · subst heq
        cases hm : x.testBit (7 - j) <;> simp
      · have hne : m ≠ x := by omega
        have hlt : ¬ x < m + 1 := by omega
        cases hm : m.testBit (7 - j) <;> simp [hxm, hlt, hne]

theorem testBit_inputTT (j x : Nat) (hx : x < 256) :
    (inputTT j).testBit x = x.testBit (7 - j) := by
  simp [inputTT, testBit_inputTTAux, hx]

theorem testBit_sboxTTAux (i : Nat) :
    ∀ (ys : List Nat) (base x : Nat),
    (sboxTTAux i ys base).testBit x =
      if base ≤ x ∧ x < base + ys.length then
        (ys.getD (x - base) 0).testBit (7 - i)
      else false := by
  intro ys
  induction ys with
  | nil =>
    intro base x
    simp [sboxTTAux]
  | cons y ys ih =>
    intro base x
    simp only [sboxTTAux, Nat.testBit_or, ih, List.length_cons]
    by_cases hbx : x = base
    · subst hbx
      have hnot : ¬ (x + 1 ≤ x ∧ x < x + 1 + ys.length) := by omega
      have hin : x ≤ x ∧ x < x + (ys.length + 1) := by omega
      cases hy : y.testBit (7 - i) <;> simp [hnot, hin, hy]
    · have hne : base ≠ x := fun e => hbx e.symm
      have hbit0 : (bif y.testBit (7 - i) then 2 ^ base else 0).testBit x = false := by
        cases y.testBit (7 - i) <;> simp [hne]
      rw [hbit0, Bool.false_or]
      by_cases hrange : base + 1 ≤ x ∧ x < base + 1 + ys.length
      · have hin : base ≤ x ∧ x < base + (ys.length + 1) := by omega
        have hidx : x - base = (x - (base + 1)) + 1 := by omega
        simp [hrange, hin, hidx]
      · have hout : ¬ (base ≤ x ∧ x < base + (ys.length + 1)) := by omega
        simp [hrange, hout]

theorem testBit_sboxTT (tbl : SBoxTable) (i x : Nat) (hx : x < tbl.length) :
    (sboxTT tbl i).testBit x = (tbl.getD x 0).testBit (7 - i) := by
  have h := testBit_sboxTTAux i tbl 0 x
  simp only [sboxTT, Nat.zero_le, Nat.zero_add, Nat.sub_zero, true_and] at h ⊢
  rw [h, if_pos hx]

/-! ## List helper lemmas -/

theorem getR_eq (l : List Sig) (i : Nat) : getR l i = l.getD i zeroSig := by
  induction l generalizing i with
  | nil => simp [getR]
  | cons s l ih =>
    cases i with
    | zero => simp [getR]
    | succ i => simp [getR, ih]

theorem getD_map' {α β : Type} (f : α → β) (l : List α) (d : α) (i : Nat) :
    (l.map f).getD i (f d) = f (l.getD i d) := by
  induction l generalizing i with
  | nil => simp
  | cons a l ih =>
    cases i with
    | zero => simp
    | succ i => simp

theorem getR_reverse (L : List Sig) (a : Nat) (h : a < L.length) :
    getR L.reverse (L.length - 1 - a) = L.getD a zeroSig := by
  rw [getR_eq]
  have h1 : L.length - 1 - a < L.reverse.length := by simp; omega
  simp only [List.getD_eq_getElem?_getD, List.getElem?_eq_getElem h1,
    List.getElem?_eq_getElem h, Option.getD_some, List.getElem_reverse]
  congr 1
  omega

/-! ## Forward simulation soundness -/

def sigVal (x : Nat) (s : Sig) : Bool := s.tt.testBit x

theorem sigVal_zero (x : Nat) : sigVal x zeroSig = false := by
  simp [sigVal, zeroSig]

theorem run_sound (x : Nat) (hx : x < 256) :
    ∀ (gs : List Gate) (L : List Sig) (ac0 : Nat) (acc : List Sig) (ac : Nat),
    run gs L.reverse L.length ac0 = some (acc, ac) →
    (∀ i (h : i < gs.length), gs[i].a < L.length + i ∧ gs[i].b < L.length + i) ∧
    ac = gs.foldl (fun a g => match g.op with | .and => a + 1 | _ => a) ac0 ∧
    ∃ L' : List Sig, acc = L'.reverse ∧ L'.length = L.length + gs.length ∧
      L'.map (sigVal x) = runGates gs (L.map (sigVal x)) ∧
      L'.map Sig.ad = gs.foldl adStep (L.map Sig.ad) ∧
      L'.map Sig.gd = gs.foldl gdStep (L.map Sig.gd) := by
  intro gs
  induction gs with
  | nil =>
    intro L ac0 acc ac h
    simp only [run, Option.some.injEq, Prod.mk.injEq] at h
    obtain ⟨h1, h2⟩ := h
    subst h1; subst h2
    refine ⟨fun i hi => absurd hi (by simp), rfl, L, rfl, by simp, by simp [runGates], by simp, by simp⟩
  | cons g gs ih =>
    intro L ac0 acc ac h
    simp only [run] at h
    cases hab : (Nat.blt g.a L.length && Nat.blt g.b L.length) with
    | false => rw [hab] at h; simp at h
    | true =>
      rw [hab] at h
      simp only [Bool.cond_true] at h
      simp only [Bool.and_eq_true, Nat.blt_eq] at hab
      obtain ⟨ha, hb⟩ := hab
      rw [getR_reverse L g.a ha, getR_reverse L g.b hb] at h
      generalize hs : combine g.op (L.getD g.a zeroSig) (L.getD g.b zeroSig) = s at h
      have hrev : s :: L.reverse = (L ++ [s]).reverse := by simp
      have hlen : L.length + 1 = (L ++ [s]).length := by simp
      rw [hrev, hlen] at h
      obtain ⟨hwf, hac, L', hacc, hL'len, hv, had, hgd⟩ :=
        ih (L ++ [s]) (match g.op with | .and => ac0 + 1 | _ => ac0) acc ac h
      refine ⟨?_, ?_, L', hacc, ?_, ?_, ?_, ?_⟩
      · intro i hi
        cases i with
        | zero => simp; omega
        | succ i =>
          have := hwf i (by simpa using hi)
          simp only [List.length_append, List.length_singleton] at this
          simp only [List.getElem_cons_succ]
          omega
      · simp only [List.foldl_cons]
        exact hac
      · simp [hL'len]; omega
      · rw [hv]
        simp only [runGates]
        congr 1
        simp only [List.map_append, List.map_cons, List.map_nil]
        congr 2
        have e1 := getD_map' (sigVal x) L zeroSig g.a
        have e2 := getD_map' (sigVal x) L zeroSig g.b
        rw [sigVal_zero] at e1 e2
        rw [gateVal, e1, e2, ← hs]
        exact testBit_evalOp g.op _ _ x hx
      · rw [had, List.foldl_cons]
        congr 1
        simp only [adStep, List.map_append, List.map_cons, List.map_nil]
        congr 2
        have e1 := getD_map' Sig.ad L zeroSig g.a
        have e2 := getD_map' Sig.ad L zeroSig g.b
        simp only [zeroSig] at e1 e2
        rw [e1, e2, ← hs]
        cases g.op <;> simp [combine] <;> rfl
      · rw [hgd, List.foldl_cons]
        congr 1
        simp only [gdStep, List.map_append, List.map_cons, List.map_nil]
        congr 2
        have e1 := getD_map' Sig.gd L zeroSig g.a
        have e2 := getD_map' Sig.gd L zeroSig g.b
        simp only [zeroSig] at e1 e2
        rw [e1, e2, ← hs]
        cases g.op <;> simp [combine] <;> rfl

/-! ## Input table soundness -/

theorem inputTableAux_eq (n : Nat) :
    inputTableAux n = ((List.range n).map fun j => (⟨inputTT j, 0, 0⟩ : Sig)).reverse := by
  induction n with
  | zero => rfl
  | succ n ih => simp [inputTableAux, ih, List.range_succ]

theorem inputTable8_values (x : Nat) (hx : x < 256) :
    ((List.range 8).map fun j => (⟨inputTT j, 0, 0⟩ : Sig)).map (sigVal x) = inputBits8 x := by
  rw [List.map_map, inputBits8]
  apply List.map_congr_left
  intro j _
  exact testBit_inputTT j x hx

theorem inputTable8_ad :
    ((List.range 8).map fun j => (⟨inputTT j, 0, 0⟩ : Sig)).map Sig.ad = List.replicate 8 0 := by
  rfl

theorem inputTable8_gd :
    ((List.range 8).map fun j => (⟨inputTT j, 0, 0⟩ : Sig)).map Sig.gd = List.replicate 8 0 := by
  rfl

/-! ## Output check soundness -/

theorem checkOuts_sound (tbl : SBoxTable) (htbl : tbl.length = 256) (L' : List Sig) :
    ∀ (i : Nat) (os : List Nat) (ad gd : Nat),
    checkOuts tbl L'.reverse L'.length i os = some (ad, gd) →
    (∀ o ∈ os, o < L'.length) ∧
    (∀ x, x < 256 →
      os.map (fun o => (L'.map (sigVal x)).getD o false) =
      (List.range os.length).map (fun k => (tbl.getD x 0).testBit (7 - (i + k)))) ∧
    ad = (os.map fun o => (L'.map Sig.ad).getD o 0).foldr max 0 ∧
    gd = (os.map fun o => (L'.map Sig.gd).getD o 0).foldr max 0 := by
  intro i os
  induction os generalizing i with
  | nil =>
    intro ad gd h
    simp only [checkOuts, Option.some.injEq, Prod.mk.injEq] at h
    obtain ⟨h1, h2⟩ := h
    subst h1; subst h2
    exact ⟨by simp, by intro _ _; simp, rfl, rfl⟩
  | cons o os ih =>
    intro ad gd h
    simp only [checkOuts] at h
    cases ho : Nat.blt o L'.length with
    | false => rw [ho] at h; simp at h
    | true =>
      rw [ho] at h
      simp only [Bool.cond_true] at h
      have holt : o < L'.length := Nat.blt_eq.mp ho
      rw [getR_reverse L' o holt] at h
      cases htt : Nat.beq (L'.getD o zeroSig).tt (sboxTT tbl i) with
      | false => rw [htt] at h; simp at h
      | true =>
        rw [htt] at h
        simp only [Bool.cond_true] at h
        have htt_eq : (L'.getD o zeroSig).tt = sboxTT tbl i := Nat.eq_of_beq_eq_true htt
        cases hrec : checkOuts tbl L'.reverse L'.length (i + 1) os with
        | none => rw [hrec] at h; simp at h
        | some p =>
          obtain ⟨ad', gd'⟩ := p
          rw [hrec] at h
          simp only [Option.some.injEq, Prod.mk.injEq] at h
          obtain ⟨had_eq, hgd_eq⟩ := h
          subst had_eq; subst hgd_eq
          obtain ⟨hwf, heval, had', hgd'⟩ := ih (i + 1) ad' gd' hrec
          refine ⟨?_, ?_, ?_, ?_⟩
          · intro o' ho'
            simp only [List.mem_cons] at ho'
            rcases ho' with rfl | hm
            · exact holt
            · exact hwf o' hm
          · intro x hx
            simp only [List.map_cons, List.length_cons, List.range_succ_eq_map, List.map_map]
            congr 1
            · have e := getD_map' (sigVal x) L' zeroSig o
              rw [sigVal_zero] at e
              rw [e, sigVal, htt_eq, testBit_sboxTT tbl i x (by omega)]
              simp
            · rw [heval x hx]
              apply List.map_congr_left
              intro k _
              simp only [Function.comp]
              congr 1
              omega
          · simp only [List.map_cons, List.foldr_cons, ← had']
            have e := getD_map' Sig.ad L' zeroSig o
            simp only [zeroSig] at e
            rw [e]
            rfl
          · simp only [List.map_cons, List.foldr_cons, ← hgd']
            have e := getD_map' Sig.gd L' zeroSig o
            simp only [zeroSig] at e
            rw [e]
            rfl

/-! ## Dead-gate absence soundness -/

theorem testBit_outMask (os : List Nat) (s : Nat) :
    (outMask os).testBit s = true → s ∈ os := by
  induction os with
  | nil => simp [outMask]
  | cons o os ih =>
    intro h
    simp only [outMask, Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true] at h
    rcases h with h1 | h2
    · have : o = s := of_decide_eq_true h1
      subst this
      exact List.mem_cons_self
    · exact List.mem_cons_of_mem o (ih h2)

/-- Invariant for backward walk on `rev`: `rev.reverse ++ suf` is the full gate list. -/
theorem checkNoDeadRev_sound (n : Nat) (outs : List Nat) :
    ∀ (rev suf : List Gate) (used : Nat),
    (∀ s, used.testBit s = true →
      s ∈ outs ∨ ∃ j, rev.length ≤ j ∧ ∃ h : j < (rev.reverse ++ suf).length,
        (rev.reverse ++ suf)[j].a = s ∨ (rev.reverse ++ suf)[j].b = s) →
    checkNoDeadRev rev (n + rev.length - 1) used = true →
    ∀ k, k < rev.length →
      (n + k ∈ outs) ∨
      ∃ j, k < j ∧ ∃ h : j < (rev.reverse ++ suf).length,
        (rev.reverse ++ suf)[j].a = n + k ∨ (rev.reverse ++ suf)[j].b = n + k := by
  intro rev
  induction rev with
  | nil =>
    intro suf used _ _ k hk
    simp at hk
  | cons g gs ih =>
    intro suf used hinv hchk k hk
    simp only [List.length_cons] at hchk hk hinv ⊢
    have hsig : n + (gs.length + 1) - 1 = n + gs.length := by omega
    rw [hsig] at hchk
    simp only [checkNoDeadRev] at hchk
    cases hbit : used.testBit (n + gs.length) with
    | false => rw [hbit] at hchk; simp at hchk
    | true =>
      rw [hbit] at hchk
      simp only [Bool.cond_true] at hchk
      have hlist : (g :: gs).reverse ++ suf = gs.reverse ++ (g :: suf) := by simp
      rw [hlist]
      by_cases hlast : k = gs.length
      · subst hlast
        have huse := hinv (n + gs.length) hbit
        rcases huse with hout | ⟨j, hjge, hjlt, huseg⟩
        · exact Or.inl hout
        · refine Or.inr ⟨j, by omega, by rw [← hlist]; exact hjlt, ?_⟩
          simpa [hlist] using huseg
      · have hk' : k < gs.length := by omega
        have hinv' : ∀ s, (used ||| 2 ^ g.a ||| 2 ^ g.b).testBit s = true →
            s ∈ outs ∨ ∃ j, gs.length ≤ j ∧ ∃ h : j < (gs.reverse ++ (g :: suf)).length,
              (gs.reverse ++ (g :: suf))[j].a = s ∨ (gs.reverse ++ (g :: suf))[j].b = s := by
          intro s hs
          simp only [Nat.testBit_or, Nat.testBit_two_pow, Bool.or_eq_true] at hs
          rcases hs with (h1 | h2) | h3
          · rcases hinv s h1 with hout | ⟨j, hjge, hjlt, huseg⟩
            · exact Or.inl hout
            · refine Or.inr ⟨j, by omega, by rw [← hlist]; exact hjlt, ?_⟩
              simpa [hlist] using huseg
          · have ha : g.a = s := of_decide_eq_true h2
            refine Or.inr ⟨gs.length, Nat.le_refl _, by simp, Or.inl ?_⟩
            simp [ha]
          · have hb : g.b = s := of_decide_eq_true h3
            refine Or.inr ⟨gs.length, Nat.le_refl _, by simp, Or.inr ?_⟩
            simp [hb]
        have hchk' : checkNoDeadRev gs (n + gs.length - 1) (used ||| 2 ^ g.a ||| 2 ^ g.b) = true := hchk
        exact ih (g :: suf) (used ||| 2 ^ g.a ||| 2 ^ g.b) hinv' hchk' k hk'

/-! ## Main Soundness Theorem -/

theorem check_sound (c : Circuit) (tbl : SBoxTable) (A AD G GD : Nat) :
    check c tbl A AD G GD = true → Certified c tbl A AD G GD := by
  intro h
  simp only [check, Bool.and_eq_true] at h
  obtain ⟨⟨⟨⟨hn8, ho8⟩, htbl256⟩, hG⟩, hrun⟩ := h
  have hn : c.n = 8 := Nat.eq_of_beq_eq_true hn8
  have ho : c.outputs.length = 8 := Nat.eq_of_beq_eq_true ho8
  have htbl : tbl.length = 256 := Nat.eq_of_beq_eq_true htbl256
  have hglen : c.gates.length = G := Nat.eq_of_beq_eq_true hG
  cases hres : run c.gates inputTable8 8 0 with
  | none => rw [hres] at hrun; simp at hrun
  | some p =>
    obtain ⟨acc, ac⟩ := p
    rw [hres] at hrun
    simp only [Bool.and_eq_true] at hrun
    obtain ⟨⟨hac, hdead⟩, houts⟩ := hrun
    have hac_eq : ac = A := Nat.eq_of_beq_eq_true hac
    let L0 : List Sig := (List.range 8).map fun j => ⟨inputTT j, 0, 0⟩
    have hL0_len : L0.length = 8 := by simp [L0]
    have hL0_rev : inputTable8 = L0.reverse := inputTableAux_eq 8
    rw [hL0_rev, ← hL0_len] at hres
    obtain ⟨hwf_g, hac_fold, L', hacc_eq, hL'len, _, had_L', hgd_L'⟩ :=
      run_sound 0 (by decide) c.gates L0 0 acc ac hres
    rw [hacc_eq, show 8 + c.gates.length = L'.length by omega] at houts
    cases hco : checkOuts tbl L'.reverse L'.length 0 c.outputs with
    | none => rw [hco] at houts; simp at houts
    | some q =>
      obtain ⟨ad, gd⟩ := q
      rw [hco] at houts
      simp only [Bool.and_eq_true] at houts
      have had_eq : ad = AD := Nat.eq_of_beq_eq_true houts.1
      have hgd_eq : gd = GD := Nat.eq_of_beq_eq_true houts.2
      obtain ⟨hwf_o, heval_o, had_fold, hgd_fold⟩ := checkOuts_sound tbl htbl L' 0 c.outputs ad gd hco
      have hwf : WellFormed c := by
        refine ⟨?_, ?_⟩
        · intro k hk
          have := hwf_g k hk
          omega
        · intro o hom
          have := hwf_o o hom
          omega
      have hcomp : ComputesSBox8 c tbl := by
        refine ⟨hn, ho, htbl, hwf, ?_⟩
        intro x hx
        obtain ⟨_, _, Lx, hacc_x, _, hv_x, _, _⟩ :=
          run_sound x hx c.gates L0 0 acc ac hres
        have hLx_eq : Lx = L' := by
          have := congrArg List.reverse (hacc_x.symm.trans hacc_eq)
          simpa using this
        subst hLx_eq
        have hev := heval_o x hx
        rw [Circuit.eval8, Circuit.signals8, ← inputTable8_values x hx, ← hv_x]
        rw [hev, sboxBits8, ho]
        simp
      have hnodead : NoDeadGates c := by
        intro k hk
        have hbase : ∀ s, (outMask c.outputs).testBit s = true →
            s ∈ c.outputs ∨ ∃ j, c.gates.reverse.length ≤ j ∧
              ∃ h : j < (c.gates.reverse.reverse ++ []).length,
                (c.gates.reverse.reverse ++ [])[j].a = s ∨
                (c.gates.reverse.reverse ++ [])[j].b = s := by
          intro s hs
          exact Or.inl (testBit_outMask c.outputs s hs)
        have hdead' : checkNoDeadRev c.gates.reverse (8 + c.gates.reverse.length - 1) (outMask c.outputs) = true := by
          simpa using hdead
        have hnd := checkNoDeadRev_sound 8 c.outputs c.gates.reverse [] (outMask c.outputs) hbase hdead' k (by simpa using hk)
        simp only [List.reverse_reverse, List.append_nil] at hnd
        rw [hn]
        exact hnd
      refine ⟨hcomp, hnodead, ?_, ?_, hglen, ?_⟩
      · exact hac_fold.symm.trans hac_eq
      · rw [Circuit.andDepth, Circuit.andDepths, hn, ← inputTable8_ad, ← had_L', ← had_fold, had_eq]
      · rw [Circuit.gateDepth, Circuit.gateDepths, hn, ← inputTable8_gd, ← hgd_L', ← hgd_fold, hgd_eq]

end BoolCert
