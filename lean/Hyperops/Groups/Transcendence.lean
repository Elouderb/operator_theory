/-
# Transcendence rules for Construction A at algebraic data

Informal source: `D:\claudes_corner\notes\opgroups2\transcendence_rules.md`.

Mathlib (this version) has only the *analytic part* of Lindemann–Weierstrass
(`Mathlib/NumberTheory/Transcendental/Lindemann/AnalyticalPart.lean`), not the theorem itself,
and has no Baker theorem. Both enter here as explicit `Prop`s passed as hypotheses
(never as `axiom`s):

* `HermiteLindemann` : `x` real algebraic, `x ≠ 0` ⇒ `exp x` transcendental
  (the real case of Hermite 1873 / Lindemann 1882);
* `BakerTwoLogs` : if `log x₁, log x₂` (`x_i > 0` algebraic) are `ℚ`-linearly independent, then
  `1, log x₁, log x₂` are linearly independent over the real algebraic numbers
  (a special case of Baker 1966).

Results (q ∈ (0,1) algebraic throughout):

* `log_transcendental`     : `y > 0` algebraic, `y ≠ 1` ⇒ `log y` transcendental;
* `wexp_transcendental`    : `w` algebraic, `w ≠ 0` ⇒ `w·e^w` transcendental
                             ("`W(a)` algebraic nonzero ⇒ `a` transcendental");
* `lambertW_transcendental`: `a > 0` algebraic ⇒ `W₀(a)` transcendental;
* `e_transcendental`       : the identity `e_q` is transcendental;
* `A_algebraic_iff`        : `A_q(a,b)` algebraic ⇔ `a + b = a·b` (then `A = a + b`);
* `rank_one_transcendental`: an algebraic triple off `L₁` has transcendental strip-1 rank;
* `M_nat_algebraic`        : `M_q(a,n)` (`n ∈ ℕ`) algebraic ⇒ `M = n·a = a^n`;
* `T_two_three`            : `T_q(2,3) = M_q(2,4)` is transcendental;
* `qstar_transcendental`   : `q*(a) = a/(a − log a)` transcendental for algebraic `a ≠ 1`;
* `qminus_algebraic_iff`   : `q₋(a)` algebraic ⇔ `e⁻¹ − log a` algebraic (`a ≠ 1`);
* `M_algebraic` (+Baker)   : `M_q(a,c)` algebraic with `c` algebraic ⇒ `M = c·a`, `log M = c log a`,
                             and `c ∈ ℚ` when `a ≠ 1`;
* `fixedPoint_algebraic` (+Baker) : an algebraic fixed point of `b ↦ M_q(a,b)` forces `a = 1 = L`;
* `degeneracy_consistent`  : `2[r]2 = 4` lies on the exceptional locus `a + b = ab`.
-/
import Hyperops.ConstructionA

namespace Hyperops.Groups.Transcendence

open Hyperops Real

/-- Hermite–Lindemann (real case), as an explicit hypothesis. -/
def HermiteLindemann : Prop :=
  ∀ x : ℝ, IsAlgebraic ℚ x → x ≠ 0 → Transcendental ℚ (Real.exp x)

/-- Baker's theorem for two logarithms with a constant term, real algebraic coefficients. -/
def BakerTwoLogs : Prop :=
  ∀ b0 b1 b2 x1 x2 : ℝ, IsAlgebraic ℚ b0 → IsAlgebraic ℚ b1 → IsAlgebraic ℚ b2 →
    IsAlgebraic ℚ x1 → IsAlgebraic ℚ x2 → 0 < x1 → 0 < x2 →
    (∀ m n : ℤ, (m : ℝ) * Real.log x1 + n * Real.log x2 = 0 → m = 0 ∧ n = 0) →
    b0 + b1 * Real.log x1 + b2 * Real.log x2 = 0 → b0 = 0 ∧ b1 = 0 ∧ b2 = 0

/-! ### Closure of real algebraic numbers -/

theorem alg_add {x y : ℝ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x + y) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.add hy

theorem alg_mul {x y : ℝ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x * y) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.mul hy

theorem alg_neg {x : ℝ} (hx : IsAlgebraic ℚ x) : IsAlgebraic ℚ (-x) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.neg

theorem alg_sub {x y : ℝ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x - y) := by
  rw [sub_eq_add_neg]; exact alg_add hx (alg_neg hy)

theorem alg_div {x y : ℝ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x / y) := by
  rw [div_eq_mul_inv]; exact alg_mul hx hy.inv

theorem alg_nat (n : ℕ) : IsAlgebraic ℚ (n : ℝ) := isAlgebraic_natCast n

theorem alg_two : IsAlgebraic ℚ (2 : ℝ) := by
  have := alg_nat 2
  norm_num at this
  exact this

theorem alg_one : IsAlgebraic ℚ (1 : ℝ) := by simpa using alg_nat 1

theorem alg_rat (r : ℚ) : IsAlgebraic ℚ (r : ℝ) := by
  simpa using isAlgebraic_algebraMap (R := ℚ) (A := ℝ) r

theorem alg_pow {x : ℝ} (hx : IsAlgebraic ℚ x) (n : ℕ) : IsAlgebraic ℚ (x ^ n) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.pow n

theorem alg_α {q : ℝ} (hq : IsAlgebraic ℚ q) : IsAlgebraic ℚ (α q) :=
  alg_div (alg_sub alg_one hq) hq

/-! ### Basic consequences of Hermite–Lindemann -/

/-- `log y` is transcendental for algebraic `y > 0`, `y ≠ 1`. -/
theorem log_transcendental (hHL : HermiteLindemann) {y : ℝ} (hy : 0 < y)
    (halg : IsAlgebraic ℚ y) (hy1 : y ≠ 1) : Transcendental ℚ (Real.log y) := by
  intro hl
  have hne : Real.log y ≠ 0 := Real.log_ne_zero_of_pos_of_ne_one hy hy1
  have h := hHL _ hl hne
  rw [Real.exp_log hy] at h
  exact h halg

/-- Contrapositive form: an algebraic `log y` (with `y > 0` algebraic) forces `y = 1`. -/
theorem eq_one_of_log_alg (hHL : HermiteLindemann) {y : ℝ} (hy : 0 < y)
    (halg : IsAlgebraic ℚ y) (hl : IsAlgebraic ℚ (Real.log y)) : y = 1 := by
  by_contra h
  exact log_transcendental hHL hy halg h hl

/-- **`W(a)` algebraic and nonzero ⇒ `a` transcendental**: `w·e^w` is transcendental. -/
theorem wexp_transcendental (hHL : HermiteLindemann) {w : ℝ} (hw : IsAlgebraic ℚ w)
    (hw0 : w ≠ 0) : Transcendental ℚ (wexp w) := by
  intro h
  have : Real.exp w = wexp w / w := by unfold wexp; field_simp
  exact hHL w hw hw0 (this ▸ alg_div h hw)

/-- `W₀(a)` is transcendental for algebraic `a > 0`. -/
theorem lambertW_transcendental (hHL : HermiteLindemann) {a : ℝ} (ha : 0 < a)
    (halg : IsAlgebraic ℚ a) : Transcendental ℚ (lambertW a) := by
  intro hw
  obtain ⟨hnn, hwe⟩ := lambertW_props ha.le
  have hw0 : lambertW a ≠ 0 := by
    intro h0; rw [h0, wexp_zero] at hwe; linarith
  have hx : IsAlgebraic ℚ (wexp (lambertW a)) := by rw [hwe]; exact halg
  exact wexp_transcendental hHL hw hw0 hx

/-! ### (a) The identity element -/

/-- **(a)** For algebraic `q ∈ (0,1)` the identity `e_q = W(α)/α` is transcendental. -/
theorem e_transcendental (hHL : HermiteLindemann) {q : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) : Transcendental ℚ (e q) := by
  intro he
  have hpos := e_pos hq hq1
  have hΦ := Φ_e hq hq1
  simp only [Φ] at hΦ
  have hlog : Real.log (e q) = -(α q) * e q := by
    simp only [α]; field_simp; linarith
  have h1 : e q ≠ 1 := by
    intro h; rw [h, Real.log_one] at hΦ; linarith
  exact log_transcendental hHL hpos he h1 (hlog ▸ alg_mul (alg_neg (alg_α hqa)) he)

/-! ### (b) The law `A_q` -/

/-- **(b)** `A_q(a,b)` algebraic (`a, b, q` algebraic) ⇒ `A = a + b` and `A = a·b`. -/
theorem A_algebraic (hHL : HermiteLindemann) {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (hb : 0 < b) (haa : IsAlgebraic ℚ a)
    (hba : IsAlgebraic ℚ b) (hc : IsAlgebraic ℚ (A q a b)) :
    A q a b = a + b ∧ A q a b = a * b := by
  set c := A q a b with hcdef
  have hcpos : 0 < c := A_pos hq hq1 ha hb
  have hΦ := Φ_A hq hq1 ha hb
  rw [← hcdef] at hΦ
  simp only [Φ] at hΦ
  have hab : 0 < a * b := mul_pos ha hb
  have hlogr : Real.log (c / (a * b)) = α q * (a + b - c) := by
    rw [Real.log_div hcpos.ne' hab.ne', Real.log_mul ha.ne' hb.ne']
    simp only [α]; field_simp; linarith
  have hr : c / (a * b) = 1 := by
    refine eq_one_of_log_alg hHL (div_pos hcpos hab) (alg_div hc (alg_mul haa hba)) ?_
    rw [hlogr]
    exact alg_mul (alg_α hqa) (alg_sub (alg_add haa hba) hc)
  have hcab : c = a * b := by
    field_simp at hr; linarith
  refine ⟨?_, hcab⟩
  rw [hr, Real.log_one] at hlogr
  have hα : α q ≠ 0 := (α_pos hq hq1).ne'
  have := (mul_eq_zero.mp hlogr.symm).resolve_left hα
  linarith

/-- Converse: on the locus `a + b = a·b`, `A_q(a,b) = a + b` (algebraic). -/
theorem A_on_locus {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b)
    (hL : a + b = a * b) : A q a b = a + b := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (A_pos hq hq1 ha hb))
    (Set.mem_Ioi.mpr (by linarith)) ?_
  rw [Φ_A hq hq1 ha hb]
  have hlog : Real.log (a + b) = Real.log a + Real.log b := by
    rw [hL, Real.log_mul ha.ne' hb.ne']
  simp only [Φ]
  rw [hlog]
  ring

/-- **(b), iff form.** -/
theorem A_algebraic_iff (hHL : HermiteLindemann) {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (hb : 0 < b) (haa : IsAlgebraic ℚ a)
    (hba : IsAlgebraic ℚ b) : IsAlgebraic ℚ (A q a b) ↔ a + b = a * b := by
  constructor
  · intro hc
    obtain ⟨h1, h2⟩ := A_algebraic hHL hq hq1 hqa ha hb haa hba hc
    rw [← h1, ← h2]
  · intro hL
    rw [A_on_locus hq hq1 ha hb hL]
    exact alg_add haa hba

/-- **(d), strip 1.** An algebraic triple `(a,b,c)` that is not on `L₁` (`c = a+b = ab`) has
transcendental rank: no algebraic `q ∈ (0,1)` satisfies `A_q(a,b) = c`. -/
theorem rank_one_transcendental (hHL : HermiteLindemann) {q a b c : ℝ} (hq : 0 < q)
    (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) (haa : IsAlgebraic ℚ a) (hba : IsAlgebraic ℚ b)
    (hca : IsAlgebraic ℚ c) (hoff : ¬ (c = a + b ∧ c = a * b)) (hA : A q a b = c) :
    Transcendental ℚ q := by
  intro hqa
  subst hA
  exact hoff (A_algebraic hHL hq hq1 hqa ha hb haa hba hca)

/-! ### (c) The scalar action `M_q`, natural scalars (Hermite–Lindemann only) -/

theorem M_nat_algebraic (hHL : HermiteLindemann) {q a : ℝ} (n : ℕ) (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a)
    (hy : IsAlgebraic ℚ (M q a n)) : M q a n = n * a ∧ M q a n = a ^ n := by
  set y := M q a n with hydef
  have hypos : 0 < y := M_pos hq hq1 ha
  have hΦ := Φ_M hq hq1 ha (b := (n : ℝ))
  rw [← hydef] at hΦ
  simp only [Φ] at hΦ
  have han : 0 < a ^ n := pow_pos ha n
  have hlogr : Real.log (y / a ^ n) = α q * (n * a - y) := by
    rw [Real.log_div hypos.ne' han.ne', Real.log_pow]
    simp only [α]; field_simp; linarith
  have hr : y / a ^ n = 1 := by
    refine eq_one_of_log_alg hHL (div_pos hypos han) (alg_div hy (alg_pow haa n)) ?_
    rw [hlogr]
    exact alg_mul (alg_α hqa) (alg_sub (alg_mul (alg_nat n) haa) hy)
  have hyan : y = a ^ n := by field_simp at hr; linarith
  refine ⟨?_, hyan⟩
  rw [hr, Real.log_one] at hlogr
  have hα : α q ≠ 0 := (α_pos hq hq1).ne'
  have := (mul_eq_zero.mp hlogr.symm).resolve_left hα
  linarith

/-- **Tetration strip, height 3, base 2.** `T_q(2,3) = M_q(2, T_q(2,2)) = M_q(2,4)` is
transcendental for algebraic `q ∈ (0,1)` (the endpoint values are 8 and 16). -/
theorem T_two_three (hHL : HermiteLindemann) {q : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) : Transcendental ℚ (M q 2 (M q 2 2)) := by
  rw [M_two_two hq hq1]
  intro h
  have h' : IsAlgebraic ℚ (M q 2 ((4 : ℕ) : ℝ)) := by simpa using h
  obtain ⟨h1, h2⟩ := M_nat_algebraic hHL 4 hq hq1 hqa (by norm_num) alg_two h'
  rw [h1] at h2
  norm_num at h2

/-! ### (e) The identity curve and the parabolic curve -/

/-- **(e)** `q*(a) = a/(a − log a)` is transcendental for algebraic `a > 0`, `a ≠ 1`. -/
theorem qstar_transcendental (hHL : HermiteLindemann) {a : ℝ} (ha : 0 < a)
    (haa : IsAlgebraic ℚ a) (ha1 : a ≠ 1) : Transcendental ℚ (a / (a - Real.log a)) := by
  intro hs
  have hd : 0 < a - Real.log a := by
    have := Real.log_le_sub_one_of_pos ha; linarith
  have hlog : Real.log a = a - a / (a / (a - Real.log a)) := by
    field_simp; ring
  exact log_transcendental hHL ha haa ha1 (hlog ▸ alg_sub haa (alg_div haa hs))

/-- **(e′)** `q₋(a) = (a−1)/(a−1+e⁻¹−log a)` is algebraic iff `e⁻¹ − log a` is algebraic
(`a > 0` algebraic, `a ≠ 1`). Neither side is decided by Lindemann/Baker. -/
theorem qminus_algebraic_iff {a : ℝ} (ha : 0 < a) (haa : IsAlgebraic ℚ a) (ha1 : a ≠ 1) :
    IsAlgebraic ℚ ((a - 1) / (a - 1 + Real.exp (-1) - Real.log a)) ↔
      IsAlgebraic ℚ (Real.exp (-1) - Real.log a) := by
  have hD : 0 < a - 1 + Real.exp (-1) - Real.log a := by
    have := Real.log_le_sub_one_of_pos ha; have := Real.exp_pos (-1); linarith
  have hn : a - 1 ≠ 0 := sub_ne_zero.mpr ha1
  have ha1' : IsAlgebraic ℚ (a - 1) := alg_sub haa alg_one
  constructor
  · intro hs
    have hs0 : (a - 1) / (a - 1 + Real.exp (-1) - Real.log a) ≠ 0 :=
      div_ne_zero hn hD.ne'
    have hDalg := alg_div ha1' hs
    have : (a - 1) / ((a - 1) / (a - 1 + Real.exp (-1) - Real.log a)) =
        a - 1 + Real.exp (-1) - Real.log a := by
      field_simp
    rw [this] at hDalg
    have h2 := alg_sub hDalg ha1'
    have : a - 1 + Real.exp (-1) - Real.log a - (a - 1) = Real.exp (-1) - Real.log a := by ring
    rwa [this] at h2
  · intro hE
    have : a - 1 + Real.exp (-1) - Real.log a = (a - 1) + (Real.exp (-1) - Real.log a) := by ring
    rw [this]
    exact alg_div ha1' (alg_add ha1' hE)

/-! ### (c) and (f) with Baker: algebraic scalars and fixed points -/

/-- **(c)** For algebraic `q ∈ (0,1)`, `a > 0`, scalar `c`: if `y = M_q(a,c)` is algebraic then
`y = c·a`, `log y = c·log a` (i.e. `y = a^c`), and `c ∈ ℚ` unless `a = 1`. -/
theorem M_algebraic (hHL : HermiteLindemann) (hB : BakerTwoLogs) {q a c : ℝ} (hq : 0 < q)
    (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a)
    (hca : IsAlgebraic ℚ c) (hy : IsAlgebraic ℚ (M q a c)) :
    M q a c = c * a ∧ Real.log (M q a c) = c * Real.log a ∧ (a ≠ 1 → ∃ r : ℚ, c = r) := by
  set y := M q a c with hydef
  have hypos : 0 < y := M_pos hq hq1 ha
  have hΦ := Φ_M hq hq1 ha (b := c)
  rw [← hydef] at hΦ
  simp only [Φ] at hΦ
  have hα : α q ≠ 0 := (α_pos hq hq1).ne'
  -- the linear form  α(y − c a) + log y − c log a = 0
  have hform : α q * (y - c * a) + (-c) * Real.log a + 1 * Real.log y = 0 := by
    simp only [α]; field_simp; linarith
  have hb0 : IsAlgebraic ℚ (α q * (y - c * a)) :=
    alg_mul (alg_α hqa) (alg_sub hy (alg_mul hca haa))
  -- the case a = 1 (handled by Hermite–Lindemann alone)
  have case_a1 : a = 1 → y = c * a ∧ Real.log y = c * Real.log a := by
    intro h1
    subst h1
    rw [Real.log_one, mul_zero, add_zero] at hform
    have hl : Real.log y = α q * (c - y) := by linarith
    have hy1 : y = 1 := eq_one_of_log_alg hHL hypos hy
      (hl ▸ alg_mul (alg_α hqa) (alg_sub hca hy))
    rw [hy1, Real.log_one] at hl
    have := (mul_eq_zero.mp hl.symm).resolve_left hα
    refine ⟨by rw [hy1]; linarith, by rw [hy1]; simp⟩
  by_cases hind : ∀ m n : ℤ, (m : ℝ) * Real.log a + n * Real.log y = 0 → m = 0 ∧ n = 0
  · exfalso
    have := hB _ _ _ a y hb0 (alg_neg hca) alg_one haa hy ha hypos hind hform
    exact one_ne_zero this.2.2
  · push Not at hind
    obtain ⟨m, n, hmn, hnz⟩ := hind
    by_cases ha1 : a = 1
    · obtain ⟨h1, h2⟩ := case_a1 ha1
      exact ⟨h1, h2, fun h => absurd ha1 h⟩
    have hla : Real.log a ≠ 0 := Real.log_ne_zero_of_pos_of_ne_one ha ha1
    have hn0 : n ≠ 0 := by
      intro hn
      subst hn
      have hm : m ≠ 0 := fun h => hnz h rfl
      have hmn' : (m : ℝ) * Real.log a = 0 := by simpa using hmn
      rcases mul_eq_zero.mp hmn' with h | h
      · exact hm (by exact_mod_cast h)
      · exact hla h
    set r : ℚ := -(m : ℚ) / n with hrdef
    have hlogy : Real.log y = (r : ℝ) * Real.log a := by
      have hn' : (n : ℝ) ≠ 0 := by exact_mod_cast hn0
      rw [hrdef]; push_cast
      field_simp
      linarith
    have hform2 : α q * (y - c * a) + ((r : ℝ) - c) * Real.log a = 0 := by
      rw [hlogy] at hform; linarith
    have hrc : (r : ℝ) = c := by
      by_contra hne
      have hsub : (r : ℝ) - c ≠ 0 := sub_ne_zero.mpr hne
      have hl : Real.log a = -(α q * (y - c * a)) / ((r : ℝ) - c) := by
        field_simp; linarith
      exact log_transcendental hHL ha haa ha1
        (hl ▸ alg_div (alg_neg hb0) (alg_sub (alg_rat r) hca))
    rw [hrc, sub_self, zero_mul, add_zero] at hform2
    have := (mul_eq_zero.mp hform2).resolve_left hα
    refine ⟨by linarith, by rw [hlogy, hrc], fun _ => ⟨r, hrc.symm⟩⟩

/-- **(f)** An algebraic fixed point `L` of `b ↦ M_q(a,b)` (`a`, `q` algebraic) forces
`a = 1` and `L = 1`; in particular for `a ≠ 1` every positive fixed point is transcendental. -/
theorem fixedPoint_algebraic (hHL : HermiteLindemann) (hB : BakerTwoLogs) {q a L : ℝ}
    (hq : 0 < q) (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a)
    (hL : 0 < L) (hLa : IsAlgebraic ℚ L) (hfix : M q a L = L) : a = 1 ∧ L = 1 := by
  have hy : IsAlgebraic ℚ (M q a L) := by rw [hfix]; exact hLa
  have h := M_algebraic hHL hB hq hq1 hqa ha haa hLa hy
  rw [hfix] at h
  obtain ⟨h1, h2, -⟩ := h
  have ha1 : a = 1 := by
    have : L * (a - 1) = 0 := by linarith
    have := (mul_eq_zero.mp this).resolve_left hL.ne'
    linarith
  refine ⟨ha1, ?_⟩
  rw [ha1, Real.log_one, mul_zero] at h2
  exact Real.eq_one_of_pos_of_log_eq_zero hL h2

/-! ### Sanity: the degeneracy `2[r]2 = 4` is an exceptional (algebraic-output) case -/

theorem degeneracy_consistent {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    A q 2 2 = 4 ∧ (2 : ℝ) + 2 = 2 * 2 ∧ M q 2 2 = 4 ∧ (2 : ℝ) * 2 = 2 ^ (2 : ℕ) :=
  ⟨A_two_two hq hq1, by norm_num, M_two_two hq hq1, by norm_num⟩

end Hyperops.Groups.Transcendence
