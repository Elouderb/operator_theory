/-
# The Schanuel-conditional route (opgroups2, schanuel_route note, 2026-12-10)

Informal source: `D:\claudes_corner\notes\opgroups2\schanuel_route.md`.

Schanuel's conjecture is NOT an axiom: it is `PiTower.SchanuelConjecture`, passed as a hypothesis.
The Hermite–Lindemann `Prop` of `Transcendence.lean` is *derived* from it here
(`hermiteLindemann_of_schanuel`), so every theorem below has the single hypothesis `hS`.

Results (q ∈ (0,1), a > 0 algebraic):
* `hermiteLindemann_of_schanuel` : Schanuel ⇒ Hermite–Lindemann (real form);
* `schanuel_bound`               : the counting form used everywhere: if `z` is ℚ-independent and
                                   all `zᵢ, exp zᵢ` are algebraic over `ℚ[S]`, then `n ≤ |S|`;
* `expNegOne_sub_log_transcendental` : `e⁻¹ − log a` transcendental (`a ≠ 1`);
* `qminus_transcendental`        : the parabolic curve `q₋(a)` is transcendental (`a ≠ 1`);
* `a_plus_transcendental`        : the parabolic base `a₊(q)` is transcendental;
* `multiplier_transcendental`    : the Koenigs multiplier `λ = Φ_q(a)/Φ_q′(L)` at any positive fixed
                                   point `L` of `b ↦ M_q(a,b)` is transcendental (`a ≠ 1`);
* `T_three_transcendental`       : `T_q(a,3) = M_q(a, M_q(a,a))` is transcendental (`a ≠ 1`).
                                   This is the n = 3 step of the tetration induction (S2), carried out
                                   in full: base case `(ℓ, log T(a,2))` independent, then the
                                   linear-independence step and the transcendence-degree count.
-/
import Hyperops.Groups.PiTower
import Hyperops.Groups.Transcendence

open Hyperops Real

namespace Hyperops.Groups.SchanuelRoute

open PiTower Hyperops.Groups.Transcendence

/-! ### Algebraicity over `ℚ[S]` (the closure in the algebraic-independence matroid) -/

/-- `Cl S x` : `x` is algebraic over `ℚ[S]`. -/
def Cl (S : Set ℂ) (x : ℂ) : Prop := IsAlgebraic (Algebra.adjoin ℚ S) x

lemma cl_add {S : Set ℂ} {x y : ℂ} (hx : Cl S x) (hy : Cl S y) : Cl S (x + y) :=
  IsAlgebraic.add hx hy

lemma cl_mul {S : Set ℂ} {x y : ℂ} (hx : Cl S x) (hy : Cl S y) : Cl S (x * y) :=
  IsAlgebraic.mul hx hy

lemma cl_inv {S : Set ℂ} {x : ℂ} (hx : Cl S x) : Cl S x⁻¹ := IsAlgebraic.inv hx

lemma cl_of_mem {S : Set ℂ} {x : ℂ} (hx : x ∈ S) : Cl S x := by
  show IsAlgebraic _ x
  simpa using isAlgebraic_algebraMap (A := ℂ)
    (⟨x, Algebra.subset_adjoin hx⟩ : Algebra.adjoin ℚ S)

lemma cl_of_alg {S : Set ℂ} {x : ℂ} (hx : IsAlgebraic ℚ x) : Cl S x :=
  hx.extendScalars (FaithfulSMul.algebraMap_injective ℚ (Algebra.adjoin ℚ S))

lemma cl_ofReal {S : Set ℂ} {x : ℝ} (hx : IsAlgebraic ℚ x) : Cl S (x : ℂ) := by
  apply cl_of_alg
  have := (isAlgebraic_algebraMap_iff (R := ℚ) (A := ℂ)
    (FaithfulSMul.algebraMap_injective ℝ ℂ)).mpr hx
  simpa using this

lemma cl_neg {S : Set ℂ} {x : ℂ} (hx : Cl S x) : Cl S (-x) := by
  have h : -x = ((-1 : ℝ) : ℂ) * x := by push_cast; ring
  rw [h]; exact cl_mul (cl_ofReal (alg_neg alg_one)) hx

lemma cl_sub {S : Set ℂ} {x y : ℂ} (hx : Cl S x) (hy : Cl S y) : Cl S (x - y) := by
  rw [sub_eq_add_neg]; exact cl_add hx (cl_neg hy)

lemma cl_exp_log {S : Set ℂ} {x : ℝ} (hx : 0 < x) (h : Cl S (x : ℂ)) :
    Cl S (Complex.exp ((Real.log x : ℝ) : ℂ)) := by
  rw [← Complex.ofReal_exp, Real.exp_log hx]; exact h

/-! ### The counting form of Schanuel's conjecture -/

theorem schanuel_bound (hS : SchanuelConjecture) {n : ℕ} (z : Fin n → ℂ)
    (hz : LinearIndependent ℚ z) (S : Set ℂ) (h1 : ∀ i, Cl S (z i))
    (h2 : ∀ i, Cl S (Complex.exp (z i))) : (n : ℕ∞) ≤ S.encard := by
  obtain ⟨I, hIsub, hIind, hIcard⟩ := hS n z hz
  have hall : ∀ y ∈ I, IsAlgebraic (Algebra.adjoin ℚ S) y := by
    intro y hy
    rcases hIsub hy with ⟨j, rfl⟩ | ⟨j, rfl⟩
    · exact h1 j
    · exact h2 j
  have := encard_le_of_isAlgebraic hIind hall
  rwa [hIcard] at this

/-! ### Linear independence of real numbers, viewed in `ℂ` -/

lemma linIndep_one {x : ℝ} (hx : x ≠ 0) : LinearIndependent ℚ ![(x : ℂ)] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg i
  fin_cases i
  simp only [Fin.sum_univ_one, Matrix.cons_val_zero, Rat.smul_def] at hg
  have h' : (((g 0 : ℝ) * x : ℝ) : ℂ) = 0 := by push_cast; exact hg
  have h'' : (g 0 : ℝ) * x = 0 := Complex.ofReal_eq_zero.mp h'
  have : (g 0 : ℝ) = 0 := (mul_eq_zero.mp h'').resolve_right hx
  simpa using this

lemma linIndep_two {x y : ℝ}
    (h : ∀ u v : ℚ, (u : ℝ) * x + (v : ℝ) * y = 0 → u = 0 ∧ v = 0) :
    LinearIndependent ℚ ![(x : ℂ), (y : ℂ)] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one,
    Rat.smul_def] at hg
  have h' : (((g 0 : ℝ) * x + (g 1 : ℝ) * y : ℝ) : ℂ) = 0 := by push_cast; exact hg
  obtain ⟨h0, h1⟩ := h _ _ (Complex.ofReal_eq_zero.mp h')
  intro i; fin_cases i
  · exact h0
  · exact h1

lemma linIndep_three {x y w : ℝ}
    (h : ∀ u v t : ℚ, (u : ℝ) * x + (v : ℝ) * y + (t : ℝ) * w = 0 → u = 0 ∧ v = 0 ∧ t = 0) :
    LinearIndependent ℚ ![(x : ℂ), (y : ℂ), (w : ℂ)] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two, Matrix.tail_cons, Matrix.head_cons, Rat.smul_def] at hg
  have h' : (((g 0 : ℝ) * x + (g 1 : ℝ) * y + (g 2 : ℝ) * w : ℝ) : ℂ) = 0 := by
    push_cast; exact hg
  obtain ⟨h0, h1, h2⟩ := h _ _ _ (Complex.ofReal_eq_zero.mp h')
  intro i; fin_cases i
  · exact h0
  · exact h1
  · exact h2

/-! ### Small algebraic lemmas -/

lemma alg_zpow {a : ℝ} (haa : IsAlgebraic ℚ a) (n : ℤ) : IsAlgebraic ℚ (a ^ n) := by
  rcases Int.eq_nat_or_neg n with ⟨k, rfl | rfl⟩
  · simpa [zpow_natCast] using alg_pow haa k
  · rw [zpow_neg, zpow_natCast]; exact (alg_pow haa k).inv

/-- If `log L = r · log a` with `r ∈ ℚ` and `a` algebraic, then `L` is algebraic. -/
lemma alg_of_log_eq_rat_mul {a L : ℝ} (ha : 0 < a) (haa : IsAlgebraic ℚ a) (hL : 0 < L)
    (r : ℚ) (h : Real.log L = r * Real.log a) : IsAlgebraic ℚ L := by
  have hd : 0 < r.den := r.den_pos
  have hnum : (r : ℝ) * (r.den : ℝ) = (r.num : ℝ) := by exact_mod_cast Rat.mul_den_eq_num r
  have hpow : L ^ r.den = a ^ r.num := by
    have e1 : L ^ r.den = Real.exp ((r.den : ℝ) * Real.log L) := by
      rw [Real.exp_nat_mul, Real.exp_log hL]
    have e2 : a ^ r.num = Real.exp (Real.log a * (r.num : ℝ)) := by
      rw [← Real.rpow_def_of_pos ha, Real.rpow_intCast]
    rw [e1, e2, h]
    congr 1
    rw [← hnum]; ring
  exact IsAlgebraic.of_pow hd (hpow ▸ alg_zpow haa r.num)

/-- The fixed-point / scalar-action relation in log form:
`log M_q(a,b) = b(α a + log a) − α M_q(a,b)`. -/
lemma log_M {q a : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (b : ℝ) :
    Real.log (M q a b) = b * (α q * a + Real.log a) - α q * M q a b := by
  have h := Φ_M hq hq1 ha (b := b)
  rw [Φ_eq_mul q _ hq, Φ_eq_mul q a hq] at h
  have h' : α q * M q a b + Real.log (M q a b) = b * (α q * a + Real.log a) :=
    mul_left_cancel₀ hq.ne' (h.trans (by ring))
  linarith

/-! ### 1. Schanuel ⇒ Hermite–Lindemann -/

theorem hermiteLindemann_of_schanuel (hS : SchanuelConjecture) : HermiteLindemann := by
  intro x hx hx0 hexp
  have hb := schanuel_bound hS ![(x : ℂ)] (linIndep_one hx0) ∅
    (by intro i; fin_cases i; exact cl_ofReal hx)
    (by intro i; fin_cases i
        show Cl ∅ (Complex.exp (x : ℂ))
        rw [← Complex.ofReal_exp]; exact cl_ofReal hexp)
  simp at hb

/-! ### 2. The parabolic data: `e⁻¹ − log a`, `q₋(a)`, `a₊(q)` -/

theorem expNegOne_sub_log_transcendental (hS : SchanuelConjecture) {a : ℝ} (ha : 0 < a)
    (haa : IsAlgebraic ℚ a) (ha1 : a ≠ 1) :
    Transcendental ℚ (Real.exp (-1) - Real.log a) := by
  intro hβ
  have hHL := hermiteLindemann_of_schanuel hS
  have hind : LinearIndependent ℚ ![((1 : ℝ) : ℂ), ((Real.log a : ℝ) : ℂ)] := by
    apply linIndep_two
    intro u v huv
    by_cases hv : v = 0
    · subst hv
      refine ⟨?_, rfl⟩
      simpa using huv
    · exfalso
      have hv' : (v : ℝ) ≠ 0 := by exact_mod_cast hv
      have hl : Real.log a = ((-u / v : ℚ) : ℝ) := by
        push_cast; field_simp; linarith
      exact log_transcendental hHL ha haa ha1 (by rw [hl]; exact alg_rat _)
  have hb := schanuel_bound hS _ hind {Complex.exp 1}
    (by
      intro i; fin_cases i
      · exact cl_ofReal alg_one
      · show Cl _ ((Real.log a : ℝ) : ℂ)
        have e1 : ((Real.log a : ℝ) : ℂ) =
            (Complex.exp 1)⁻¹ - ((Real.exp (-1) - Real.log a : ℝ) : ℂ) := by
          rw [← Complex.exp_neg]; push_cast; ring
        rw [e1]
        exact cl_sub (cl_inv (cl_of_mem rfl)) (cl_ofReal hβ))
    (by
      intro i; fin_cases i
      · show Cl _ (Complex.exp ((1 : ℝ) : ℂ))
        rw [Complex.ofReal_one]; exact cl_of_mem rfl
      · exact cl_exp_log ha (cl_ofReal haa))
  rw [Set.encard_singleton] at hb
  norm_num at hb

/-- **q₋(a) is transcendental** (Schanuel). -/
theorem qminus_transcendental (hS : SchanuelConjecture) {a : ℝ} (ha : 0 < a)
    (haa : IsAlgebraic ℚ a) (ha1 : a ≠ 1) :
    Transcendental ℚ ((a - 1) / (a - 1 + Real.exp (-1) - Real.log a)) := fun h =>
  expNegOne_sub_log_transcendental hS ha haa ha1 ((qminus_algebraic_iff ha haa ha1).mp h)

/-- **a₊(q) is transcendental** for algebraic `q ∈ (0,1)` (Schanuel). At `q = 1` this is
`e^{1/e}`. -/
theorem a_plus_transcendental (hS : SchanuelConjecture) {q : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) : Transcendental ℚ (a_plus q) := by
  intro h
  have hC := C_a_plus hq hq1
  have hpos := a_plus_pos hq hq1
  have h1 : a_plus q ≠ 1 := by
    intro h1; rw [h1, Real.log_one] at hC
    have := Real.exp_pos (-1); simp at hC; linarith
  have hE : Real.exp (-1) - Real.log (a_plus q) = α q * (a_plus q - 1) := by linarith
  exact expNegOne_sub_log_transcendental hS hpos h h1
    (by rw [hE]; exact alg_mul (alg_α hqa) (alg_sub h alg_one))

/-! ### 3. Koenigs multipliers -/

/-- **The multiplier `λ = Φ_q(a)/Φ_q′(L)` is transcendental** at every positive fixed point `L` of
`b ↦ M_q(a,b)` (Schanuel; `q`, `a` algebraic, `a ≠ 1`). -/
theorem multiplier_transcendental (hS : SchanuelConjecture) {q a L : ℝ} (hq : 0 < q)
    (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a) (ha1 : a ≠ 1)
    (hL : 0 < L) (hfix : M q a L = L) :
    Transcendental ℚ (Φ q a / ((1 - q) + q / L)) := by
  intro hlam
  have hHL := hermiteLindemann_of_schanuel hS
  set ℓ := Real.log a with hℓdef
  set lam := Φ q a / ((1 - q) + q / L) with hlamdef
  have hα := α_pos hq hq1
  have hℓ0 : ℓ ≠ 0 := Real.log_ne_zero_of_pos_of_ne_one ha ha1
  have hlogL : Real.log L = L * (α q * a + ℓ) - α q * L := by
    have := log_M hq hq1 ha L; rwa [hfix] at this
  -- (ℓ, log L) is ℚ-linearly independent (Hermite–Lindemann only)
  have hind : LinearIndependent ℚ ![((ℓ : ℝ) : ℂ), ((Real.log L : ℝ) : ℂ)] := by
    apply linIndep_two
    intro u v huv
    by_cases hv : v = 0
    · subst hv
      have : (u : ℝ) * ℓ = 0 := by simpa using huv
      exact ⟨by exact_mod_cast (mul_eq_zero.mp this).resolve_right hℓ0, rfl⟩
    · exfalso
      have hv' : (v : ℝ) ≠ 0 := by exact_mod_cast hv
      set r : ℚ := -u / v with hr
      have hlr : Real.log L = r * ℓ := by
        rw [hr]; push_cast; field_simp; linarith
      have hLa : IsAlgebraic ℚ L := alg_of_log_eq_rat_mul ha haa hL r hlr
      have hkey : ((r : ℝ) - L) * ℓ = α q * L * (a - 1) := by
        rw [hlr] at hlogL; linarith
      by_cases hrL : (r : ℝ) - L = 0
      · rw [hrL, zero_mul] at hkey
        have : α q * L * (a - 1) ≠ 0 :=
          mul_ne_zero (mul_ne_zero hα.ne' hL.ne') (sub_ne_zero.mpr ha1)
        exact this hkey.symm
      · have hl : ℓ = α q * L * (a - 1) / ((r : ℝ) - L) := by
          field_simp; linarith
        exact log_transcendental hHL ha haa ha1 (by
          show IsAlgebraic ℚ ℓ
          rw [hl]
          exact alg_div (alg_mul (alg_mul (alg_α hqa) hLa) (alg_sub haa alg_one))
            (alg_sub (alg_rat r) hLa))
  -- if λ were algebraic, ℓ would be algebraic over ℚ[L]
  have hD : (1 - q) + q / L ≠ 0 := by
    have : 0 < q / L := div_pos hq hL; linarith
  have hℓeq : ℓ = lam * (1 - q) / q + lam * L⁻¹ - α q * a := by
    have h1 : Φ q a = lam * ((1 - q) + q / L) := by
      rw [hlamdef, div_mul_cancel₀ _ hD]
    rw [Φ_eq_mul q a hq] at h1
    field_simp
    field_simp at h1
    linarith
  have hclℓ : Cl {(L : ℂ)} ((ℓ : ℝ) : ℂ) := by
    have e : ((ℓ : ℝ) : ℂ) = ((lam * (1 - q) / q : ℝ) : ℂ) + (lam : ℂ) * (L : ℂ)⁻¹
        - ((α q * a : ℝ) : ℂ) := by
      rw [hℓeq]; push_cast; ring
    rw [e]
    exact cl_sub (cl_add (cl_ofReal (alg_div (alg_mul hlam (alg_sub alg_one hqa)) hqa))
      (cl_mul (cl_ofReal hlam) (cl_inv (cl_of_mem rfl)))) (cl_ofReal (alg_mul (alg_α hqa) haa))
  have hb := schanuel_bound hS _ hind {(L : ℂ)}
    (by
      intro i; fin_cases i
      · exact hclℓ
      · show Cl _ ((Real.log L : ℝ) : ℂ)
        have e : ((Real.log L : ℝ) : ℂ) =
            (L : ℂ) * (((α q * a : ℝ) : ℂ) + ((ℓ : ℝ) : ℂ)) - ((α q : ℝ) : ℂ) * (L : ℂ) := by
          rw [hlogL]; push_cast; ring
        rw [e]
        exact cl_sub (cl_mul (cl_of_mem rfl) (cl_add (cl_ofReal (alg_mul (alg_α hqa) haa)) hclℓ))
          (cl_mul (cl_ofReal (alg_α hqa)) (cl_of_mem rfl)))
    (by
      intro i; fin_cases i
      · exact cl_exp_log ha (cl_ofReal haa)
      · exact cl_exp_log hL (cl_of_mem rfl))
  rw [Set.encard_singleton] at hb
  norm_num at hb

/-! ### 4. Tetration at height 3 -/

/-- **`T_q(a,3)` is transcendental** (Schanuel; `q ∈ (0,1)`, `a > 0` algebraic, `a ≠ 1`).
For `a = 2` this is the unconditional `T_two_three`. -/
theorem T_three_transcendental (hS : SchanuelConjecture) {q a : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a) (ha1 : a ≠ 1) :
    Transcendental ℚ (M q a (M q a a)) := by
  have hHL := hermiteLindemann_of_schanuel hS
  by_cases ha2 : a = 2
  · subst ha2; exact T_two_three hHL hq hq1 hqa
  intro hy3
  set ℓ := Real.log a with hℓdef
  set y2 := M q a a with hy2def
  set y3 := M q a y2 with hy3def
  have hy2pos : 0 < y2 := M_pos hq hq1 ha
  have hy3pos : 0 < y3 := M_pos hq hq1 ha
  have hα := α_pos hq hq1
  have hαa := alg_α hqa
  have hℓ0 : ℓ ≠ 0 := Real.log_ne_zero_of_pos_of_ne_one ha ha1
  have hl2 : Real.log y2 = a * (α q * a + ℓ) - α q * y2 := log_M hq hq1 ha a
  have hl3 : Real.log y3 = y2 * (α q * a + ℓ) - α q * y3 := log_M hq hq1 ha y2
  -- base case: (ℓ, log y2) is ℚ-independent (Hermite–Lindemann; uses a ≠ 1, 2)
  have hind2 : LinearIndependent ℚ ![((ℓ : ℝ) : ℂ), ((Real.log y2 : ℝ) : ℂ)] := by
    apply linIndep_two
    intro u v huv
    by_cases hv : v = 0
    · subst hv
      have : (u : ℝ) * ℓ = 0 := by simpa using huv
      exact ⟨by exact_mod_cast (mul_eq_zero.mp this).resolve_right hℓ0, rfl⟩
    · exfalso
      have hv' : (v : ℝ) ≠ 0 := by exact_mod_cast hv
      set r : ℚ := -u / v with hr
      have hlr : Real.log y2 = r * ℓ := by
        rw [hr]; push_cast; field_simp; linarith
      have hy2a : IsAlgebraic ℚ y2 := alg_of_log_eq_rat_mul ha haa hy2pos r hlr
      have hkey : (a - r) * ℓ = α q * (y2 - a ^ 2) := by
        rw [hlr] at hl2; linear_combination -hl2
      by_cases har : a - (r : ℝ) = 0
      · rw [har, zero_mul] at hkey
        have hy2sq : y2 = a ^ 2 := by
          have := (mul_eq_zero.mp hkey.symm).resolve_left hα.ne'; linarith
        have hlog2 : Real.log y2 = 2 * ℓ := by
          rw [hy2sq, Real.log_pow]; push_cast; ring
        have : (a - 2) * ℓ = 0 := by
          have hra : (r : ℝ) = a := by linarith
          rw [hlr, hra] at hlog2; linarith
        exact ha2 (by linarith [(mul_eq_zero.mp this).resolve_right hℓ0])
      · have hl : ℓ = α q * (y2 - a ^ 2) / (a - r) := by
          field_simp; linarith
        exact log_transcendental hHL ha haa ha1 (by
          show IsAlgebraic ℚ ℓ
          rw [hl]
          exact alg_div (alg_mul hαa (alg_sub hy2a (alg_pow haa 2))) (alg_sub haa (alg_rat r)))
  have hcl2 : ∀ S : Set ℂ, Cl S ((ℓ : ℝ) : ℂ) → Cl S (y2 : ℂ) →
      Cl S ((Real.log y2 : ℝ) : ℂ) := by
    intro S h1 h2
    have e : ((Real.log y2 : ℝ) : ℂ) =
        (a : ℂ) * (((α q * a : ℝ) : ℂ) + ((ℓ : ℝ) : ℂ)) - ((α q : ℝ) : ℂ) * (y2 : ℂ) := by
      rw [hl2]; push_cast; ring
    rw [e]
    exact cl_sub (cl_mul (cl_ofReal haa) (cl_add (cl_ofReal (alg_mul hαa haa)) h1))
      (cl_mul (cl_ofReal hαa) h2)
  -- y2 = T(a,2) is transcendental
  have hy2t : ¬ IsAlgebraic ℚ y2 := by
    intro h2
    have hb := schanuel_bound hS _ hind2 {((ℓ : ℝ) : ℂ)}
      (by
        intro i; fin_cases i
        · exact cl_of_mem rfl
        · exact hcl2 _ (cl_of_mem rfl) (cl_ofReal h2))
      (by
        intro i; fin_cases i
        · exact cl_exp_log ha (cl_ofReal haa)
        · exact cl_exp_log hy2pos (cl_ofReal h2))
    rw [Set.encard_singleton] at hb
    norm_num at hb
  -- ℓ and y2 satisfy no relation  ℓ(c₀ + m y2) + c₁ y2 + c₂ = 0  with (m, c₀, c₁) ≠ 0
  have indep2 : ∀ (c0 c1 c2 : ℝ) (m : ℚ), IsAlgebraic ℚ c0 → IsAlgebraic ℚ c1 →
      IsAlgebraic ℚ c2 → ℓ * (c0 + m * y2) + c1 * y2 + c2 = 0 →
      m = 0 ∧ c0 = 0 ∧ c1 = 0 := by
    intro c0 c1 c2 m h0 h1 h2 hrel
    by_cases hD : c0 + m * y2 = 0
    · have hm : m = 0 := by
        by_contra hm
        have hm' : (m : ℝ) ≠ 0 := by exact_mod_cast hm
        apply hy2t
        have : y2 = -c0 / m := by field_simp; linarith
        rw [this]; exact alg_div (alg_neg h0) (alg_rat m)
      subst hm
      have hc0 : c0 = 0 := by simpa using hD
      refine ⟨rfl, hc0, ?_⟩
      by_contra hc1
      apply hy2t
      rw [hD, mul_zero, zero_add] at hrel
      have : y2 = -c2 / c1 := by field_simp; linarith
      rw [this]; exact alg_div (alg_neg h2) h1
    · exfalso
      have hlq : ℓ = -(c1 * y2 + c2) * (c0 + m * y2)⁻¹ := by
        rw [eq_mul_inv_iff_mul_eq₀ hD]; linarith
      have hclℓ : Cl {(y2 : ℂ)} ((ℓ : ℝ) : ℂ) := by
        have e : ((ℓ : ℝ) : ℂ) = -((c1 : ℂ) * (y2 : ℂ) + (c2 : ℂ)) *
            ((c0 : ℂ) + ((m : ℝ) : ℂ) * (y2 : ℂ))⁻¹ := by
          rw [hlq]; push_cast; ring
        rw [e]
        exact cl_mul (cl_neg (cl_add (cl_mul (cl_ofReal h1) (cl_of_mem rfl)) (cl_ofReal h2)))
          (cl_inv (cl_add (cl_ofReal h0) (cl_mul (cl_ofReal (alg_rat m)) (cl_of_mem rfl))))
      have hb := schanuel_bound hS _ hind2 {(y2 : ℂ)}
        (by
          intro i; fin_cases i
          · exact hclℓ
          · exact hcl2 _ hclℓ (cl_of_mem rfl))
        (by
          intro i; fin_cases i
          · exact cl_exp_log ha (cl_ofReal haa)
          · exact cl_exp_log hy2pos (cl_of_mem rfl))
      rw [Set.encard_singleton] at hb
      norm_num at hb
  -- the step: (ℓ, log y2, log y3) is ℚ-independent when y3 is algebraic
  have hind3 : LinearIndependent ℚ
      ![((ℓ : ℝ) : ℂ), ((Real.log y2 : ℝ) : ℂ), ((Real.log y3 : ℝ) : ℂ)] := by
    apply linIndep_three
    intro u v w huvw
    rw [hl2, hl3] at huvw
    have hrel : ℓ * ((u + v * a) + w * y2) + (α q * (w * a - v)) * y2
        + α q * (v * a ^ 2 - w * y3) = 0 := by linear_combination huvw
    obtain ⟨hw, hc0, hc1⟩ := indep2 _ _ _ w
      (alg_add (alg_rat u) (alg_mul (alg_rat v) haa))
      (alg_mul hαa (alg_sub (alg_mul (alg_rat w) haa) (alg_rat v)))
      (alg_mul hαa (alg_sub (alg_mul (alg_rat v) (alg_pow haa 2)) (alg_mul (alg_rat w) hy3)))
      hrel
    subst hw
    have hv : (v : ℝ) = 0 := by
      have := (mul_eq_zero.mp hc1).resolve_left hα.ne'; push_cast at this; linarith
    have hv' : v = 0 := by exact_mod_cast hv
    subst hv'
    have hu : (u : ℝ) = 0 := by simpa using hc0
    exact ⟨by exact_mod_cast hu, rfl, rfl⟩
  -- the count: everything is algebraic over ℚ[ℓ, y2]
  have hb := schanuel_bound hS _ hind3 {((ℓ : ℝ) : ℂ), (y2 : ℂ)}
    (by
      intro i; fin_cases i
      · exact cl_of_mem (by simp)
      · exact hcl2 _ (cl_of_mem (by simp)) (cl_of_mem (by simp))
      · show Cl _ ((Real.log y3 : ℝ) : ℂ)
        have e : ((Real.log y3 : ℝ) : ℂ) = (y2 : ℂ) * (((α q * a : ℝ) : ℂ) + ((ℓ : ℝ) : ℂ))
            - ((α q * y3 : ℝ) : ℂ) := by
          rw [hl3]; push_cast; ring
        rw [e]
        exact cl_sub (cl_mul (cl_of_mem (by simp))
          (cl_add (cl_ofReal (alg_mul hαa haa)) (cl_of_mem (by simp))))
          (cl_ofReal (alg_mul hαa hy3)))
    (by
      intro i; fin_cases i
      · exact cl_exp_log ha (cl_ofReal haa)
      · exact cl_exp_log hy2pos (cl_of_mem (by simp))
      · exact cl_exp_log hy3pos (cl_ofReal hy3))
  have h2 : ({((ℓ : ℝ) : ℂ), (y2 : ℂ)} : Set ℂ).encard ≤ 2 :=
    calc ({((ℓ : ℝ) : ℂ), (y2 : ℂ)} : Set ℂ).encard ≤ ({(y2 : ℂ)} : Set ℂ).encard + 1 :=
          Set.encard_insert_le _ _
      _ = 2 := by rw [Set.encard_singleton]; rfl
  have h3 := hb.trans h2
  norm_num at h3

end Hyperops.Groups.SchanuelRoute

#print axioms Hyperops.Groups.SchanuelRoute.hermiteLindemann_of_schanuel
#print axioms Hyperops.Groups.SchanuelRoute.qminus_transcendental
#print axioms Hyperops.Groups.SchanuelRoute.a_plus_transcendental
#print axioms Hyperops.Groups.SchanuelRoute.multiplier_transcendental
#print axioms Hyperops.Groups.SchanuelRoute.T_three_transcendental
