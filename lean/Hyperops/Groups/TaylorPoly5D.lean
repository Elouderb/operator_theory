/-
# 5D Taylor Series Encoding, Reciprocal Stirling-2 Tower `Ψ^{(m)}_{1,q}`,
# Hausdorff–Bernstein–Widder Scaling Limit & `s = -1` Nilpotent Matrix Polynomial Encoding

Machine-checked formalization (100% `sorry`-free, standard axioms only) of:
1. Universal base positivity, the exact `K(a, b) = a * b * exp (-(a + b)) ≤ exp (-2)` bound
   (with equality iff `a = 1 ∧ b = 1`), Strip-1 rank-profile algebraic inversion, and universal
   `(a, b) = (1/2, c₀)` positioning giving `c₀`-independent denominator `1/2 + log 2 > 0`
   and universal initial 5D rank `1 + 1 / (1 + 2 * log 2) ∈ (1, 2)`.
   Source: `theorems/taylor_encoding_5d.md` (Part I, Thm. I.1).
2. Exact reciprocal Stirling-2 polynomial tower `Ψ^{(m)}_{1,q}(y)` (`psiPoly`, `psiTower`):
   weighted Pascal recurrence `k * a_{m,k} = a_{m-1,k-1} + a_{m-1,k}`, exact degree `m + 1`,
   vanishing at `0`, exact polynomial differential and integral tower identities for all `m ∈ ℕ`,
   Tier-2 exponential-type upper bound `|Ψ^{(m)}_{1,q}(y)| ≤ q^m * |y| * exp (((1 - q) / q) * |y|)`,
   and global Tier-2 convergence corollary on all of `ℝ`.
   Sources: `theorems/iterative_calculus_6d.md` (Part I, Thm. I.1),
   `theorems/taylor_encoding_5d.md` (Part II, Thm. II.1).
3. `d → ∞` Hausdorff → Bernstein–Widder Laplace scaling limit for `B_{d,q}(x) = ((1 - q) + q * x)^d`,
   quantitative exponential domination bound, positivity, and all-order complete monotonicity sign
   preservation for both `t ↦ B_{d,q}(1 - t)` and `t ↦ B_{d,q}(exp (-t))`.
   Source: `theorems/taylor_encoding_5d.md` (Part III, Thm. III.1).
4. Exact `s = -1` zero-weight `d × d` nilpotent matrix-rank polynomial encoding theorem:
   for every `d ≥ 2` and every `P : Polynomial ℝ` of degree `≤ d`, the commuting nilpotent
   matrix pair `(Q_P, A_P(x))` satisfies `Q_P^d = 0`, `[Q_P, A_P(x)] = 0`, and
   `[M_{-1, Q_P}^{zero}(A_P(x), d)]_{0, d-1} = P(x)` identically; plus the `s = -1`
   zero-weight product root-placement and associative `A_{-1,q}^{zero}`-fold identities.
   Source: `theorems/polynomial_encoding_6d.md` (Part II, Thms. II.1 & II.2).
-/
import Hyperops.ConstructionA
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Matrix.Mul
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Topology.Algebra.InfiniteSum.Real

namespace Hyperops.Groups.TaylorPoly5D

open Real Set MeasureTheory intervalIntegral Filter Topology Polynomial Matrix

/-! ## Part 1: Universal Base Positivity & `K(a, b) ≤ exp (-2)` Bound (`taylor_encoding_5d.md` Thm. I.1) -/

/-- The Lambert-`W` Strip-1 invariant `K(a, b) = a * b * exp (-(a + b))`. -/
noncomputable def K_inv (a b : ℝ) : ℝ :=
  a * b * Real.exp (-(a + b))

/-- The Strip-1 rational rank-profile denominator `D(a, b; y) = (a + b - y) + log (y / (a * b))`. -/
noncomputable def rankDenom (a b y : ℝ) : ℝ :=
  (a + b - y) + Real.log (y / (a * b))

/-- The collapsed 5D Strip-1 rank profile `r(a, b; y) = 1 + (a + b - y) / D(a, b; y)`. -/
noncomputable def rankProfile (a b y : ℝ) : ℝ :=
  1 + (a + b - y) / rankDenom a b y

/-- Elementary global maximum of `x ↦ x * exp (-x)` on `ℝ`: `x * exp (-x) ≤ exp (-1)`. -/
theorem mul_exp_neg_le_exp_neg_one (x : ℝ) :
    x * Real.exp (-x) ≤ Real.exp (-1) := by
  have h1 : x ≤ Real.exp (x - 1) := by
    have := Real.add_one_le_exp (x - 1)
    linarith
  calc
    x * Real.exp (-x) ≤ Real.exp (x - 1) * Real.exp (-x) :=
      mul_le_mul_of_nonneg_right h1 (Real.exp_pos (-x)).le
    _ = Real.exp (-1) := by
      rw [← Real.exp_add]
      congr 1
      ring

/-- Equality in `x * exp (-x) ≤ exp (-1)` for `x > 0` holds if and only if `x = 1`. -/
theorem mul_exp_neg_eq_exp_neg_one_iff {x : ℝ} (hx : 0 < x) :
    x * Real.exp (-x) = Real.exp (-1) ↔ x = 1 := by
  constructor
  · intro heq
    by_contra hx1
    have hlt : x < Real.exp (x - 1) := by
      have := Real.add_one_lt_exp (sub_ne_zero.mpr hx1)
      linarith
    have hstrict : x * Real.exp (-x) < Real.exp (-1) := by
      calc
        x * Real.exp (-x) < Real.exp (x - 1) * Real.exp (-x) :=
          mul_lt_mul_of_pos_right hlt (Real.exp_pos (-x))
        _ = Real.exp (-1) := by
          rw [← Real.exp_add]
          congr 1
          ring
    exact ne_of_lt hstrict heq
  · rintro rfl
    simp

/-- **Theorem I.1(2) upper bound:** For all `a, b > 0`, `a * b * exp (-(a + b)) ≤ exp (-2)`. -/
theorem K_le_exp_neg_two {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    a * b * Real.exp (-(a + b)) ≤ Real.exp (-2) := by
  have hlog : Real.log (a * b * Real.exp (-(a + b))) ≤ -2 := by
    rw [Real.log_mul (mul_pos ha hb).ne' (Real.exp_ne_zero _),
      Real.log_mul ha.ne' hb.ne', Real.log_exp]
    linarith [Real.log_le_sub_one_of_pos ha, Real.log_le_sub_one_of_pos hb]
  rw [← Real.exp_log (mul_pos (mul_pos ha hb) (Real.exp_pos _))]
  exact Real.exp_le_exp.mpr hlog

/-- **Theorem I.1(2) equality characterization:** For all `a, b > 0`,
`a * b * exp (-(a + b)) = exp (-2)` if and only if `a = 1 ∧ b = 1`. -/
theorem K_eq_exp_neg_two_iff {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    a * b * Real.exp (-(a + b)) = Real.exp (-2) ↔ a = 1 ∧ b = 1 := by
  constructor
  · intro heq
    have hsplit : a * b * Real.exp (-(a + b)) = (a * Real.exp (-a)) * (b * Real.exp (-b)) := by
      rw [show -(a + b) = -a + -b by ring, Real.exp_add]
      ring
    have h2 : Real.exp (-2 : ℝ) = Real.exp (-1) * Real.exp (-1) := by
      rw [← Real.exp_add]
      norm_num
    rw [hsplit, h2] at heq
    have ha_le := mul_exp_neg_le_exp_neg_one a
    have hb_le := mul_exp_neg_le_exp_neg_one b
    have ha_pos : 0 < a * Real.exp (-a) := mul_pos ha (Real.exp_pos _)
    have hb_pos : 0 < b * Real.exp (-b) := mul_pos hb (Real.exp_pos _)
    have ha_eq : a * Real.exp (-a) = Real.exp (-1) := by
      by_contra hne
      have hlt : a * Real.exp (-a) < Real.exp (-1) := lt_of_le_of_ne ha_le hne
      have hprod : (a * Real.exp (-a)) * (b * Real.exp (-b)) < Real.exp (-1) * Real.exp (-1) :=
        mul_lt_mul_of_lt_of_le_of_pos_of_nonneg hlt hb_le hb_pos (Real.exp_pos _).le
      exact ne_of_lt hprod heq
    have hb_eq : b * Real.exp (-b) = Real.exp (-1) := by
      by_contra hne
      have hlt : b * Real.exp (-b) < Real.exp (-1) := lt_of_le_of_ne hb_le hne
      have hprod : (a * Real.exp (-a)) * (b * Real.exp (-b)) < Real.exp (-1) * Real.exp (-1) :=
        mul_lt_mul_of_le_of_lt_of_nonneg_of_pos ha_le hlt hb_pos.le (Real.exp_pos (-1))
      exact ne_of_lt hprod heq
    exact ⟨(mul_exp_neg_eq_exp_neg_one_iff ha).mp ha_eq,
      (mul_exp_neg_eq_exp_neg_one_iff hb).mp hb_eq⟩
  · rintro ⟨rfl, rfl⟩
    norm_num

/-- Strict bound `K(a, b) < exp (-1)` for all `a, b > 0` (guaranteeing two distinct positive
real Lambert-`W` pole values `f₋(a, b) < 1 < f₊(a, b)`). -/
theorem K_lt_exp_neg_one {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    a * b * Real.exp (-(a + b)) < Real.exp (-1) :=
  lt_of_le_of_lt (K_le_exp_neg_two ha hb) (Real.exp_lt_exp.mpr (by norm_num))

/-- The Strip-1 rank denominator vanishes iff `y * exp (-y) = K(a, b)`. -/
theorem rankDenom_eq_zero_iff {a b y : ℝ} (ha : 0 < a) (hb : 0 < b) (hy : 0 < y) :
    rankDenom a b y = 0 ↔ y * Real.exp (-y) = a * b * Real.exp (-(a + b)) := by
  have hab : 0 < a * b := mul_pos ha hb
  constructor
  · intro h
    have hlog : Real.log (y / (a * b)) = y - (a + b) := by
      unfold rankDenom at h
      linarith
    have hexp : y / (a * b) = Real.exp (y - (a + b)) := by
      rw [← Real.exp_log (div_pos hy hab), hlog]
    have hmul : y = Real.exp (y - (a + b)) * (a * b) := (div_eq_iff hab.ne').mp hexp
    calc
      y * Real.exp (-y) = (Real.exp (y - (a + b)) * (a * b)) * Real.exp (-y) := by
        rw [← hmul]
      _ = a * b * (Real.exp (y - (a + b)) * Real.exp (-y)) := by ring
      _ = a * b * Real.exp (-(a + b)) := by
        rw [← Real.exp_add]
        congr 2
        ring
  · intro h
    have hdiv : y / (a * b) = Real.exp (y - (a + b)) := by
      rw [div_eq_iff hab.ne']
      have h1 := congr_arg (· * Real.exp y) h
      calc
        y = y * (Real.exp (-y) * Real.exp y) := by
          rw [← Real.exp_add, neg_add_cancel, Real.exp_zero, mul_one]
        _ = (y * Real.exp (-y)) * Real.exp y := by ring
        _ = (a * b * Real.exp (-(a + b))) * Real.exp y := h1
        _ = (Real.exp (-(a + b)) * Real.exp y) * (a * b) := by ring
        _ = Real.exp (y - (a + b)) * (a * b) := by
          rw [← Real.exp_add]
          congr 2
          ring
    unfold rankDenom
    rw [hdiv, Real.log_exp]
    ring

/-- **Exact Strip-1 rank-profile inversion:** Whenever `a, b, y > 0` and `rankDenom a b y ≠ 0`,
`q = rankProfile a b y - 1` solves Construction A's Strip-1 equation `Φ q y = Φ q a + Φ q b`. -/
theorem Φ_rankProfile_eq {a b y : ℝ} (ha : 0 < a) (hb : 0 < b) (hy : 0 < y)
    (hd : rankDenom a b y ≠ 0) :
    Hyperops.Φ (rankProfile a b y - 1) y =
      Hyperops.Φ (rankProfile a b y - 1) a + Hyperops.Φ (rankProfile a b y - 1) b := by
  have hab : 0 < a * b := mul_pos ha hb
  have hlog : Real.log (y / (a * b)) = Real.log y - Real.log a - Real.log b := by
    rw [Real.log_div hy.ne' hab.ne', Real.log_mul ha.ne' hb.ne']
    ring
  have hd' : (a + b - y) + (Real.log y - Real.log a - Real.log b) ≠ 0 := by
    simpa [rankDenom, hlog] using hd
  simp only [Hyperops.Φ, rankProfile, rankDenom, hlog, add_sub_cancel_left]
  field_simp [hd']
  ring

/-- **Theorem I.1(3) universal base non-stationarity:** `(1/2, c₀) ∉ ℒ₁` for every `c₀ > 0`. -/
theorem universal_base_not_stationary {c₀ : ℝ} (hc₀ : 0 < c₀) :
    (1 / 2 : ℝ) + c₀ ≠ (1 / 2) * c₀ := by
  linarith

/-- **Theorem I.1(3) strict universal `K`-inequality:**
For every `c₀ > 0`, `K(1/2, c₀) < c₀ * exp (-c₀)` (forcing `f₋(1/2, c₀) < c₀ < f₊(1/2, c₀)`). -/
theorem K_universal_base_lt {c₀ : ℝ} (hc₀ : 0 < c₀) :
    K_inv (1 / 2) c₀ < c₀ * Real.exp (-c₀) := by
  have hhalf : (1 / 2 : ℝ) * Real.exp (-(1 / 2 : ℝ)) < 1 := by
    have hexp : Real.exp (-(1 / 2 : ℝ)) < 1 := Real.exp_lt_one_iff.mpr (by norm_num)
    linarith
  have hsplit : K_inv (1 / 2) c₀ = ((1 / 2 : ℝ) * Real.exp (-(1 / 2 : ℝ))) * (c₀ * Real.exp (-c₀)) := by
    unfold K_inv
    rw [show -((1 / 2 : ℝ) + c₀) = -(1 / 2 : ℝ) + -c₀ by ring, Real.exp_add]
    ring
  rw [hsplit]
  nlinarith [mul_pos hc₀ (Real.exp_pos (-c₀))]

/-- **Theorem I.1(3) `c₀`-independent denominator:** For every `c₀ > 0`, at the universal base
`(a, b) = (1/2, c₀)`, `rankDenom (1/2) c₀ c₀ = 1/2 + log 2` identically. -/
theorem rankDenom_universal_base {c₀ : ℝ} (hc₀ : 0 < c₀) :
    rankDenom (1 / 2) c₀ c₀ = 1 / 2 + Real.log 2 := by
  unfold rankDenom
  have hdiv : c₀ / ((1 / 2 : ℝ) * c₀) = 2 := by
    field_simp [hc₀.ne']
  rw [hdiv]
  ring

/-- The universal base denominator `1/2 + log 2` is strictly positive for every `c₀ > 0`. -/
theorem rankDenom_universal_base_pos {c₀ : ℝ} (hc₀ : 0 < c₀) :
    0 < rankDenom (1 / 2) c₀ c₀ := by
  rw [rankDenom_universal_base hc₀]
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  linarith

/-- **Theorem I.1(3) universal initial 5D rank:** For every `c₀ > 0`,
`rankProfile (1/2) c₀ c₀ = 1 + 1 / (1 + 2 * log 2)` independently of `c₀`. -/
theorem rankProfile_universal_base {c₀ : ℝ} (hc₀ : 0 < c₀) :
    rankProfile (1 / 2) c₀ c₀ = 1 + 1 / (1 + 2 * Real.log 2) := by
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hden1 : (1 / 2 : ℝ) + Real.log 2 ≠ 0 := by linarith
  have hden2 : (1 : ℝ) + 2 * Real.log 2 ≠ 0 := by linarith
  unfold rankProfile
  rw [rankDenom_universal_base hc₀]
  field_simp [hden1, hden2]
  ring

/-- **Theorem I.1(3) interior Strip-1 placement:** For every `c₀ > 0`, the universal initial
5D rank `1 + 1 / (1 + 2 * log 2)` lies strictly inside `(1, 2)`. -/
theorem rankProfile_universal_base_mem_Ioo {c₀ : ℝ} (hc₀ : 0 < c₀) :
    1 < rankProfile (1 / 2) c₀ c₀ ∧ rankProfile (1 / 2) c₀ c₀ < 2 := by
  rw [rankProfile_universal_base hc₀]
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hden_gt : (1 : ℝ) < 1 + 2 * Real.log 2 := by linarith
  have hden_pos : (0 : ℝ) < 1 + 2 * Real.log 2 := by linarith
  constructor
  · have : 0 < 1 / (1 + 2 * Real.log 2) := div_pos one_pos hden_pos
    linarith
  · have : 1 / (1 + 2 * Real.log 2) < 1 := (div_lt_one hden_pos).mpr hden_gt
    linarith

/-- At the universal base rank `q₀ = 1 / (1 + 2 * log 2)`, `1/2` is the exact neutral element
of Construction A (`Φ q₀ (1/2) = 0`), explaining why `A_{q₀}(1/2, c₀) = c₀` universally. -/
theorem Φ_universal_rank_half :
    Hyperops.Φ (1 / (1 + 2 * Real.log 2)) (1 / 2) = 0 := by
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hden : (1 : ℝ) + 2 * Real.log 2 ≠ 0 := by linarith
  simp only [Hyperops.Φ, Real.log_div one_ne_zero (by norm_num : (2 : ℝ) ≠ 0), Real.log_one,
    zero_sub]
  field_simp [hden]
  ring

/-! ## Part 2: Exact Reciprocal Stirling-2 Polynomial Tower `Ψ^{(m)}_{1,q}(y)` & Tier-2 Bounds
(`iterative_calculus_6d.md` Thm. I.1 & `taylor_encoding_5d.md` Thm. II.1) -/

/-- The reciprocal-alphabet Stirling-2 combinatorial coefficients `a_{m, k}` satisfying
`a_{0, 1} = 1`, `a_{m, 0} = 0`, and `k * a_{m, k} = a_{m-1, k-1} + a_{m-1, k}`. -/
noncomputable def aCoeff : ℕ → ℕ → ℝ
  | 0, 1 => 1
  | 0, _ => 0
  | _, 0 => 0
  | m + 1, k + 1 => (aCoeff m k + aCoeff m (k + 1)) / ((k + 1 : ℕ) : ℝ)

@[simp]
theorem aCoeff_zero (m : ℕ) : aCoeff m 0 = 0 := by
  cases m <;> rfl

theorem aCoeff_succ_succ (m k : ℕ) :
    aCoeff (m + 1) (k + 1) = (aCoeff m k + aCoeff m (k + 1)) / ((k + 1 : ℕ) : ℝ) :=
  rfl

theorem aCoeff_recurrence (m k : ℕ) :
    ((k + 1 : ℕ) : ℝ) * aCoeff (m + 1) (k + 1) = aCoeff m k + aCoeff m (k + 1) := by
  rw [aCoeff_succ_succ]
  have hk : ((k + 1 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.succ_ne_zero k)
  field_simp [hk]

theorem aCoeff_eq_zero_of_gt : ∀ m k : ℕ, m + 1 < k → aCoeff m k = 0
  | 0, k, hk => by
    rcases k with _ | _ | k
    · omega
    · omega
    · rfl
  | m + 1, k, hk => by
    rcases k with _ | k
    · rfl
    · rw [aCoeff_succ_succ, aCoeff_eq_zero_of_gt m k (by omega),
        aCoeff_eq_zero_of_gt m (k + 1) (by omega)]
      simp

theorem aCoeff_one : ∀ m : ℕ, aCoeff m 1 = 1
  | 0 => rfl
  | m + 1 => by
    rw [aCoeff_succ_succ, aCoeff_zero, aCoeff_one m]
    simp

theorem aCoeff_top : ∀ m : ℕ, aCoeff m (m + 1) = 1 / ((m + 1).factorial : ℝ)
  | 0 => by simp [aCoeff]
  | m + 1 => by
    rw [aCoeff_succ_succ, aCoeff_top m, aCoeff_eq_zero_of_gt m (m + 2) (by omega), add_zero]
    rw [show (m + 1 + 1).factorial = (m + 2) * (m + 1).factorial from Nat.factorial_succ (m + 1),
      Nat.cast_mul]
    have h1 : ((m + 2 : ℕ) : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have h2 : ((m + 1).factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero _)
    field_simp [h1, h2]

theorem aCoeff_nonneg : ∀ m k : ℕ, 0 ≤ aCoeff m k
  | 0, 0 => by simp
  | 0, 1 => by simp [aCoeff]
  | 0, _ + 2 => by simp [aCoeff]
  | m + 1, 0 => by simp
  | m + 1, k + 1 => by
    rw [aCoeff_succ_succ]
    exact div_nonneg (add_nonneg (aCoeff_nonneg m k) (aCoeff_nonneg m (k + 1)))
      (Nat.cast_nonneg _)

theorem aCoeff_pos : ∀ m k : ℕ, 1 ≤ k → k ≤ m + 1 → 0 < aCoeff m k
  | 0, k, hk1, hkm => by
    have hk : k = 1 := by omega
    subst hk
    simp [aCoeff]
  | m + 1, k, hk1, hkm => by
    rcases k with _ | k
    · omega
    · rw [aCoeff_succ_succ]
      apply div_pos _ (Nat.cast_pos.mpr (Nat.succ_pos k))
      rcases eq_or_lt_of_le (Nat.zero_le k) with rfl | hkpos
      · rw [aCoeff_zero, zero_add]
        exact aCoeff_pos m 1 le_rfl (by omega)
      · exact add_pos_of_pos_of_nonneg (aCoeff_pos m k hkpos (by omega))
          (aCoeff_nonneg m (k + 1))

/-- **Key combinatorial upper bound (`taylor_encoding_5d.md` Thm. II.1(3)):**
For every `m ≥ 0` and `k ≥ 1`, `a_{m, k} ≤ 1 / (k - 1)!`. -/
theorem aCoeff_le_inv_factorial : ∀ m : ℕ, ∀ {k : ℕ}, 1 ≤ k →
    aCoeff m k ≤ 1 / ((k - 1).factorial : ℝ)
  | 0, k, hk => by
    rcases k with _ | _ | k
    · omega
    · simp [aCoeff]
    · simp only [aCoeff]
      exact div_nonneg zero_le_one (Nat.cast_nonneg _)
  | m + 1, k, hk => by
    rcases k with _ | _ | j
    · omega
    · rw [aCoeff_one]
      simp
    · rw [aCoeff_succ_succ]
      have h1 : aCoeff m (j + 1) ≤ 1 / (j.factorial : ℝ) := by
        simpa using aCoeff_le_inv_factorial m (k := j + 1) (by omega)
      have h2 : aCoeff m (j + 2) ≤ 1 / ((j + 1).factorial : ℝ) := by
        simpa using aCoeff_le_inv_factorial m (k := j + 2) (by omega)
      have hden_pos : (0 : ℝ) < ((j + 2 : ℕ) : ℝ) := Nat.cast_pos.mpr (by omega)
      have hfac_pos : (0 : ℝ) < (j.factorial : ℝ) := Nat.cast_pos.mpr (Nat.factorial_pos j)
      have hfac1_pos : (0 : ℝ) < ((j + 1).factorial : ℝ) :=
        Nat.cast_pos.mpr (Nat.factorial_pos (j + 1))
      calc
        (aCoeff m (j + 1) + aCoeff m (j + 2)) / ((j + 2 : ℕ) : ℝ)
            ≤ (1 / (j.factorial : ℝ) + 1 / ((j + 1).factorial : ℝ)) / ((j + 2 : ℕ) : ℝ) :=
          div_le_div_of_nonneg_right (add_le_add h1 h2) hden_pos.le
        _ = 1 / ((j + 1).factorial : ℝ) := by
          rw [Nat.factorial_succ, Nat.cast_mul]
          push_cast
          field_simp [hden_pos.ne', hfac_pos.ne']
          ring

/-- The Construction A higher potential polynomial `Ψ^{(m)}_{1,q}(X) ∈ ℝ[X]` of degree `m + 1`. -/
noncomputable def psiPoly (q : ℝ) (m : ℕ) : Polynomial ℝ :=
  ∑ k ∈ Finset.Icc 1 (m + 1),
    Polynomial.C (aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k)) * Polynomial.X ^ k

/-- The deflated quotient polynomial `Ψ^{(m)}_{1,q}(X) / X ∈ ℝ[X]` of degree `m`. -/
noncomputable def psiDivX (q : ℝ) (m : ℕ) : Polynomial ℝ :=
  ∑ k ∈ Finset.Icc 1 (m + 1),
    Polynomial.C (aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k)) * Polynomial.X ^ (k - 1)

/-- The scalar evaluation `Ψ^{(m)}_{1,q}(y)`. -/
noncomputable def psiTower (q : ℝ) (m : ℕ) (y : ℝ) : ℝ :=
  (psiPoly q m).eval y

theorem psiPoly_eq_X_mul_psiDivX (q : ℝ) (m : ℕ) :
    psiPoly q m = Polynomial.X * psiDivX q m := by
  unfold psiPoly psiDivX
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k hk => ?_
  have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
  have hpow : Polynomial.X * Polynomial.X ^ (k - 1) = (Polynomial.X : Polynomial ℝ) ^ k := by
    rw [← pow_succ', Nat.sub_add_cancel hk1]
  calc
    Polynomial.C (aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k)) * Polynomial.X ^ k
        = Polynomial.C (aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k)) *
            (Polynomial.X * Polynomial.X ^ (k - 1)) := by rw [hpow]
    _ = Polynomial.X *
          (Polynomial.C (aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k)) *
            Polynomial.X ^ (k - 1)) := by ring

theorem psiPoly_coeff (q : ℝ) (m k : ℕ) :
    (psiPoly q m).coeff k = aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) := by
  unfold psiPoly
  rw [Polynomial.finsetSum_coeff]
  simp only [Polynomial.coeff_C_mul, Polynomial.coeff_X_pow, mul_ite, mul_one, mul_zero]
  by_cases hk : k ∈ Finset.Icc 1 (m + 1)
  · rw [Finset.sum_eq_single k]
    · simp
    · intro b _ hbk
      simp [hbk.symm]
    · intro h
      exact absurd hk h
  · rw [Finset.sum_eq_zero]
    · rw [Finset.mem_Icc, not_and_or, not_le, not_le] at hk
      rcases hk with hk0 | hkm
      · have : k = 0 := by omega
        subst this
        simp
      · rw [aCoeff_eq_zero_of_gt m k hkm]
        simp
    · intro b hb
      have hne : b ≠ k := fun h => hk (h ▸ hb)
      simp [hne.symm]

theorem psiDivX_coeff (q : ℝ) (m k : ℕ) :
    (psiDivX q m).coeff k = aCoeff m (k + 1) * (1 - q) ^ k * q ^ (m - k) := by
  have h := congr_arg (fun p : Polynomial ℝ => p.coeff (k + 1)) (psiPoly_eq_X_mul_psiDivX q m)
  rw [Polynomial.coeff_X_mul, psiPoly_coeff] at h
  simpa [Nat.add_sub_cancel] using h.symm

@[simp]
theorem psiPoly_eval_zero (q : ℝ) (m : ℕ) : (psiPoly q m).eval 0 = 0 := by
  rw [psiPoly_eq_X_mul_psiDivX, Polynomial.eval_mul, Polynomial.eval_X, zero_mul]

@[simp]
theorem psiTower_zero_arg (q : ℝ) (m : ℕ) : psiTower q m 0 = 0 :=
  psiPoly_eval_zero q m

theorem psiPoly_zero (q : ℝ) : psiPoly q 0 = Polynomial.X := by
  ext k
  rw [psiPoly_coeff, Polynomial.coeff_X]
  rcases k with _ | _ | k
  · simp
  · simp [aCoeff]
  · simp [aCoeff]

@[simp]
theorem psiTower_zero (q y : ℝ) : psiTower q 0 y = y := by
  simp [psiTower, psiPoly_zero]

/-- Explicit low-order formula `Ψ^{(1)}_{1,q}(y) = q * y + ((1 - q) / 2) * y^2`. -/
theorem psiTower_one (q y : ℝ) :
    psiTower q 1 y = q * y + ((1 - q) / 2) * y ^ 2 := by
  unfold psiTower psiPoly
  have hIcc : Finset.Icc 1 2 = {1, 2} := by decide
  rw [hIcc, Finset.sum_pair (by decide : (1 : ℕ) ≠ 2)]
  simp only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow,
    Polynomial.eval_X]
  have ha1 : aCoeff 1 1 = 1 := aCoeff_one 1
  have ha2 : aCoeff 1 2 = 1 / 2 := by simpa using aCoeff_top 1
  rw [ha1, ha2]
  ring

/-- Explicit low-order formula `Ψ^{(2)}_{1,q}(y) = q^2 * y + (3/4)*q*(1-q)*y^2 + ((1-q)^2/6)*y^3`. -/
theorem psiTower_two (q y : ℝ) :
    psiTower q 2 y = q ^ 2 * y + (3 / 4) * q * (1 - q) * y ^ 2 + ((1 - q) ^ 2 / 6) * y ^ 3 := by
  unfold psiTower psiPoly
  have hIcc : Finset.Icc 1 3 = {1, 2, 3} := by decide
  rw [hIcc]
  simp only [Finset.sum_insert, Finset.mem_insert, Finset.mem_singleton, Finset.sum_singleton,
    OfNat.one_ne_ofNat, Nat.reduceEqDiff, or_self, not_false_eq_true,
    Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C, Polynomial.eval_pow,
    Polynomial.eval_X]
  have ha1 : aCoeff 2 1 = 1 := aCoeff_one 2
  have ha2 : aCoeff 2 2 = 3 / 4 := by
    rw [aCoeff_succ_succ 1 1, aCoeff_one 1, show aCoeff 1 2 = 1 / 2 by simpa using aCoeff_top 1]
    norm_num
  have ha3 : aCoeff 2 3 = 1 / 6 := by
    have := aCoeff_top 2
    norm_num [Nat.factorial] at this
    exact this
  rw [ha1, ha2, ha3]
  ring

/-- **Exact degree formula:** For `q ≠ 1`, `deg Ψ^{(m)}_{1,q} = m + 1`. -/
theorem psiPoly_natDegree {q : ℝ} (hq : q ≠ 1) (m : ℕ) :
    (psiPoly q m).natDegree = m + 1 := by
  refine Polynomial.natDegree_eq_of_le_of_coeff_ne_zero ?_ ?_
  · rw [Polynomial.natDegree_le_iff_coeff_eq_zero]
    intro n hn
    rw [psiPoly_coeff, aCoeff_eq_zero_of_gt m n hn]
    simp
  · rw [psiPoly_coeff, aCoeff_top m, Nat.add_sub_cancel, Nat.sub_self, pow_zero, mul_one]
    have h1q : 1 - q ≠ 0 := sub_ne_zero.mpr hq.symm
    have hfac : ((m + 1).factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero _)
    exact mul_ne_zero (div_ne_zero one_ne_zero hfac) (pow_ne_zero m h1q)

/-- **Exact polynomial differential tower identity (all `m ∈ ℕ`, all `q ∈ ℝ`):**
`(Ψ^{(m+1)}_{1,q})' = (1 - q) * Ψ^{(m)}_{1,q} + q * (Ψ^{(m)}_{1,q} / X)`. -/
theorem psiPoly_derivative (q : ℝ) (m : ℕ) :
    Polynomial.derivative (psiPoly q (m + 1)) =
      Polynomial.C (1 - q) * psiPoly q m + Polynomial.C q * psiDivX q m := by
  ext k
  rw [Polynomial.coeff_derivative, psiPoly_coeff, Polynomial.coeff_add,
    Polynomial.coeff_C_mul, Polynomial.coeff_C_mul, psiPoly_coeff, psiDivX_coeff]
  have hrec := aCoeff_recurrence m k
  have h1 : (aCoeff (m + 1) (k + 1) * (1 - q) ^ k * q ^ (m + 1 - k)) * ((k + 1 : ℕ) : ℝ) =
      (aCoeff m k + aCoeff m (k + 1)) * (1 - q) ^ k * q ^ (m + 1 - k) := by
    calc
      (aCoeff (m + 1) (k + 1) * (1 - q) ^ k * q ^ (m + 1 - k)) * ((k + 1 : ℕ) : ℝ)
          = (((k + 1 : ℕ) : ℝ) * aCoeff (m + 1) (k + 1)) * (1 - q) ^ k * q ^ (m + 1 - k) := by
            ring
      _ = (aCoeff m k + aCoeff m (k + 1)) * (1 - q) ^ k * q ^ (m + 1 - k) := by rw [hrec]
  have hLHS : aCoeff (m + 1) (k + 1) * (1 - q) ^ (k + 1 - 1) * q ^ (m + 1 + 1 - (k + 1)) *
      ((k : ℝ) + 1) = (aCoeff m k + aCoeff m (k + 1)) * (1 - q) ^ k * q ^ (m + 1 - k) := by
    simpa [Nat.add_sub_cancel, Nat.cast_add, Nat.cast_one] using h1
  rw [hLHS]
  have hterm1 : (1 - q) * (aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k)) =
      aCoeff m k * (1 - q) ^ k * q ^ (m + 1 - k) := by
    rcases k with _ | k
    · simp
    · simp only [Nat.add_sub_cancel, pow_succ']
      ring
  have hterm2 : q * (aCoeff m (k + 1) * (1 - q) ^ k * q ^ (m - k)) =
      aCoeff m (k + 1) * (1 - q) ^ k * q ^ (m + 1 - k) := by
    by_cases hkm : k ≤ m
    · have hsub : m + 1 - k = (m - k) + 1 := by omega
      rw [hsub, pow_succ']
      ring
    · rw [aCoeff_eq_zero_of_gt m (k + 1) (by omega)]
      ring
  rw [hterm1, hterm2]
  ring

/-- Polynomial-form ODE `X * (Ψ^{(m+1)}_{1,q})' = ((1 - q) * X + q) * Ψ^{(m)}_{1,q}`. -/
theorem X_mul_psiPoly_derivative (q : ℝ) (m : ℕ) :
    Polynomial.X * Polynomial.derivative (psiPoly q (m + 1)) =
      (Polynomial.C (1 - q) * Polynomial.X + Polynomial.C q) * psiPoly q m := by
  rw [psiPoly_derivative]
  have hX := psiPoly_eq_X_mul_psiDivX q m
  calc
    Polynomial.X * (Polynomial.C (1 - q) * psiPoly q m + Polynomial.C q * psiDivX q m)
        = Polynomial.C (1 - q) * Polynomial.X * psiPoly q m +
            Polynomial.C q * (Polynomial.X * psiDivX q m) := by ring
    _ = (Polynomial.C (1 - q) * Polynomial.X + Polynomial.C q) * psiPoly q m := by
          rw [← hX]; ring

/-- Analytic derivative of `Ψ^{(m+1)}_{1,q}` at every `y ∈ ℝ`. -/
theorem hasDerivAt_psiTower_all (q : ℝ) (m : ℕ) (y : ℝ) :
    HasDerivAt (psiTower q (m + 1))
      ((1 - q) * psiTower q m y + q * (psiDivX q m).eval y) y := by
  have hd : HasDerivAt (fun t => (psiPoly q (m + 1)).eval t)
      ((Polynomial.derivative (psiPoly q (m + 1))).eval y) y :=
    (psiPoly q (m + 1)).hasDerivAt y
  rw [psiPoly_derivative] at hd
  change HasDerivAt (fun t => (psiPoly q (m + 1)).eval t)
    ((1 - q) * (psiPoly q m).eval y + q * (psiDivX q m).eval y) y
  simpa only [Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_C] using hd

/-- **Exact Construction A differential tower identity** (`iterative_calculus_6d.md` (I.1)):
For every `m ∈ ℕ`, `q ∈ ℝ`, and `y ≠ 0`,
`d/dy Ψ^{(m+1)}_{1,q}(y) = Ψ^{(m)}_{1,q}(y) * ((1 - q) + q / y)`. -/
theorem hasDerivAt_psiTower (q : ℝ) (m : ℕ) {y : ℝ} (hy : y ≠ 0) :
    HasDerivAt (psiTower q (m + 1)) (psiTower q m y * ((1 - q) + q / y)) y := by
  refine (hasDerivAt_psiTower_all q m y).congr_deriv ?_
  have hval : psiTower q m y = y * (psiDivX q m).eval y := by
    simp only [psiTower, psiPoly_eq_X_mul_psiDivX, Polynomial.eval_mul, Polynomial.eval_X]
  rw [hval]
  field_simp [hy]

/-- **Exact Construction A integral tower identity** (`iterative_calculus_6d.md` (I.1)):
For every `m ∈ ℕ`, `q ∈ ℝ`, and `y ∈ ℝ`,
`∫ t in 0..y, Ψ^{(m)}_{1,q}(t) * ((1 - q) + q / t) = Ψ^{(m+1)}_{1,q}(y)`. -/
theorem integral_psiTower_eq (q : ℝ) (m : ℕ) (y : ℝ) :
    ∫ t in (0 : ℝ)..y, psiTower q m t * ((1 - q) + q / t) = psiTower q (m + 1) y := by
  have hcont : Continuous (fun t => (1 - q) * psiTower q m t + q * (psiDivX q m).eval t) :=
    (continuous_const.mul (psiPoly q m).continuous).add
      (continuous_const.mul (psiDivX q m).continuous)
  have hftc :
      ∫ t in (0 : ℝ)..y, ((1 - q) * psiTower q m t + q * (psiDivX q m).eval t) =
        psiTower q (m + 1) y - psiTower q (m + 1) 0 :=
    intervalIntegral.integral_eq_sub_of_hasDerivAt
      (fun t _ => hasDerivAt_psiTower_all q m t)
      (hcont.intervalIntegrable 0 y)
  rw [psiTower_zero_arg, sub_zero] at hftc
  rw [← hftc]
  have hne : ∀ᵐ t ∂(volume : Measure ℝ), t ≠ 0 := by
    rw [ae_iff]
    have hset : {t : ℝ | ¬t ≠ 0} = {0} := by ext t; simp
    rw [hset]
    exact measure_singleton 0
  refine intervalIntegral.integral_congr_ae ?_
  filter_upwards [hne] with t ht _
  have hval : psiTower q m t = t * (psiDivX q m).eval t := by
    simp only [psiTower, psiPoly_eq_X_mul_psiDivX, Polynomial.eval_mul, Polynomial.eval_X]
  rw [hval]
  field_simp [ht]

/-- **Tier-2 Exponential-Type Upper Bound (`taylor_encoding_5d.md` Thm. II.1(3), eq. (2.8)):**
For all `q ∈ (0, 1)`, `m ∈ ℕ`, and `y ∈ ℝ`,
`|Ψ^{(m)}_{1,q}(y)| ≤ q ^ m * |y| * exp (((1 - q) / q) * |y|)`. -/
theorem abs_psiTower_le {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (m : ℕ) (y : ℝ) :
    |psiTower q m y| ≤ q ^ m * |y| * Real.exp (((1 - q) / q) * |y|) := by
  have h1q : 0 < 1 - q := by linarith
  have heval : psiTower q m y =
      ∑ k ∈ Finset.Icc 1 (m + 1), aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * y ^ k := by
    simp only [psiTower, psiPoly, Polynomial.eval_finsetSum, Polynomial.eval_mul,
      Polynomial.eval_C, Polynomial.eval_pow, Polynomial.eval_X]
  rw [heval]
  have htri :
      |∑ k ∈ Finset.Icc 1 (m + 1), aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * y ^ k| ≤
        ∑ k ∈ Finset.Icc 1 (m + 1),
          aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k := by
    refine le_trans (Finset.abs_sum_le_sum_abs _ _) (Finset.sum_le_sum fun k _ => ?_)
    rw [abs_mul, abs_mul, abs_mul, abs_of_nonneg (aCoeff_nonneg m k),
      abs_of_nonneg (pow_nonneg h1q.le _), abs_of_nonneg (pow_nonneg hq0.le _), abs_pow]
  have hstep1 :
      ∑ k ∈ Finset.Icc 1 (m + 1), aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k ≤
        ∑ k ∈ Finset.Icc 1 (m + 1),
          (1 / ((k - 1).factorial : ℝ)) * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k := by
    refine Finset.sum_le_sum fun k hk => ?_
    have hk1 : 1 ≤ k := (Finset.mem_Icc.mp hk).1
    have hcoeff : aCoeff m k ≤ 1 / ((k - 1).factorial : ℝ) := aCoeff_le_inv_factorial m hk1
    have hnonneg : 0 ≤ (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k :=
      mul_nonneg (mul_nonneg (pow_nonneg h1q.le _) (pow_nonneg hq0.le _))
        (pow_nonneg (abs_nonneg y) _)
    calc
      aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k
          = aCoeff m k * ((1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k) := by ring
      _ ≤ (1 / ((k - 1).factorial : ℝ)) * ((1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k) :=
        mul_le_mul_of_nonneg_right hcoeff hnonneg
      _ = (1 / ((k - 1).factorial : ℝ)) * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k := by ring
  have hreindex :
      ∑ k ∈ Finset.Icc 1 (m + 1),
        (1 / ((k - 1).factorial : ℝ)) * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k =
        q ^ m * |y| * ∑ j ∈ Finset.range (m + 1), (((1 - q) / q) * |y|) ^ j / (j.factorial : ℝ) := by
    rw [Finset.mul_sum]
    refine Finset.sum_bij (fun k _ => k - 1) ?_ ?_ ?_ ?_
    · intro k hk
      rw [Finset.mem_Icc] at hk
      rw [Finset.mem_range]
      omega
    · intro k₁ hk₁ k₂ hk₂ heq
      rw [Finset.mem_Icc] at hk₁ hk₂
      omega
    · intro j hj
      rw [Finset.mem_range] at hj
      exact ⟨j + 1, Finset.mem_Icc.mpr ⟨by omega, by omega⟩, by omega⟩
    · intro k hk
      rw [Finset.mem_Icc] at hk
      have hpow_y : |y| ^ k = |y| * |y| ^ (k - 1) := by
        rw [← pow_succ', Nat.sub_add_cancel hk.1]
      have hpow_q : q ^ m = q ^ (m + 1 - k) * q ^ (k - 1) := by
        rw [← pow_add]
        congr 1
        omega
      rw [hpow_y, hpow_q, mul_pow, div_pow]
      have hqk : q ^ (k - 1) ≠ 0 := pow_ne_zero _ hq0.ne'
      field_simp [hqk]
  have hexp :
      ∑ j ∈ Finset.range (m + 1), (((1 - q) / q) * |y|) ^ j / (j.factorial : ℝ) ≤
        Real.exp (((1 - q) / q) * |y|) :=
    Real.sum_le_exp_of_nonneg (mul_nonneg (div_nonneg h1q.le hq0.le) (abs_nonneg y)) (m + 1)
  calc
    |∑ k ∈ Finset.Icc 1 (m + 1), aCoeff m k * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * y ^ k|
        ≤ ∑ k ∈ Finset.Icc 1 (m + 1),
            (1 / ((k - 1).factorial : ℝ)) * (1 - q) ^ (k - 1) * q ^ (m + 1 - k) * |y| ^ k :=
      le_trans htri hstep1
    _ = q ^ m * |y| * ∑ j ∈ Finset.range (m + 1),
          (((1 - q) / q) * |y|) ^ j / (j.factorial : ℝ) := hreindex
    _ ≤ q ^ m * |y| * Real.exp (((1 - q) / q) * |y|) :=
      mul_le_mul_of_nonneg_left hexp (mul_nonneg (pow_nonneg hq0.le m) (abs_nonneg y))

/-- **Tier-2 Global Convergence Corollary (`taylor_encoding_5d.md` Thm. II.1(4)):**
If `q ∈ (0, 1)` and `∑ |β m| * q ^ m` converges, then `∑ β m * Ψ^{(m)}_{1,q}(y)` converges
absolutely for EVERY `y ∈ ℝ`. -/
theorem summable_abs_mul_psiTower {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) {β : ℕ → ℝ}
    (hβ : Summable (fun m => |β m| * q ^ m)) (y : ℝ) :
    Summable (fun m => |β m * psiTower q m y|) := by
  have hdom : Summable (fun m => (|y| * Real.exp (((1 - q) / q) * |y|)) * (|β m| * q ^ m)) :=
    hβ.mul_left _
  refine Summable.of_nonneg_of_le (fun m => abs_nonneg _) (fun m => ?_) hdom
  rw [abs_mul]
  have hbound := abs_psiTower_le hq0 hq1 m y
  calc
    |β m| * |psiTower q m y|
        ≤ |β m| * (q ^ m * |y| * Real.exp (((1 - q) / q) * |y|)) :=
      mul_le_mul_of_nonneg_left hbound (abs_nonneg _)
    _ = (|y| * Real.exp (((1 - q) / q) * |y|)) * (|β m| * q ^ m) := by ring

/-- Global summability of `∑ β m * Ψ^{(m)}_{1,q}(y)` on all of `ℝ` whenever `∑ |β m| * q^m < ∞`. -/
theorem summable_mul_psiTower {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) {β : ℕ → ℝ}
    (hβ : Summable (fun m => |β m| * q ^ m)) (y : ℝ) :
    Summable (fun m => β m * psiTower q m y) :=
  (summable_abs_mul_psiTower hq0 hq1 hβ y).of_abs

/-- Global exponential-type growth bound on the `Ψ`-series sum:
`|∑' m, β m * Ψ^{(m)}_{1,q}(y)| ≤ |y| * exp (((1 - q) / q) * |y|) * (∑' m, |β m| * q ^ m)`. -/
theorem abs_tsum_mul_psiTower_le {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) {β : ℕ → ℝ}
    (hβ : Summable (fun m => |β m| * q ^ m)) (y : ℝ) :
    |∑' m, β m * psiTower q m y| ≤
      |y| * Real.exp (((1 - q) / q) * |y|) * ∑' m, |β m| * q ^ m := by
  have habs := summable_abs_mul_psiTower hq0 hq1 hβ y
  have hdom : Summable (fun m => (|y| * Real.exp (((1 - q) / q) * |y|)) * (|β m| * q ^ m)) :=
    hβ.mul_left _
  have habs_norm : Summable (fun m => ‖β m * psiTower q m y‖) := by
    simpa only [Real.norm_eq_abs] using habs
  calc
    |∑' m, β m * psiTower q m y|
        ≤ ∑' m, |β m * psiTower q m y| := by
      simpa only [Real.norm_eq_abs] using norm_tsum_le_tsum_norm habs_norm
    _ ≤ ∑' m, (|y| * Real.exp (((1 - q) / q) * |y|)) * (|β m| * q ^ m) := by
      refine habs.tsum_le_tsum (fun m => ?_) hdom
      rw [abs_mul]
      calc
        |β m| * |psiTower q m y|
            ≤ |β m| * (q ^ m * |y| * Real.exp (((1 - q) / q) * |y|)) :=
          mul_le_mul_of_nonneg_left (abs_psiTower_le hq0 hq1 m y) (abs_nonneg _)
        _ = (|y| * Real.exp (((1 - q) / q) * |y|)) * (|β m| * q ^ m) := by ring
    _ = |y| * Real.exp (((1 - q) / q) * |y|) * ∑' m, |β m| * q ^ m := tsum_mul_left

/-! ## Part 3: `d → ∞` Hausdorff → Bernstein–Widder Laplace Scaling Limit
(`taylor_encoding_5d.md` Thm. III.1) -/

/-- The `s = -1` shifted-power basis `B_{d,q}(x) = ((1 - q) + q * x)^d`. -/
def B_dq (d : ℕ) (q x : ℝ) : ℝ :=
  ((1 - q) + q * x) ^ d

theorem B_dq_eq_one_add (d : ℕ) (q x : ℝ) :
    B_dq d q x = (1 + q * (x - 1)) ^ d := by
  unfold B_dq
  congr 1
  ring

private theorem tendsto_one_plus_div_pow_exp_real (a : ℝ) :
    Tendsto (fun d : ℕ => (1 + a / (d : ℝ)) ^ d) atTop (nhds (Real.exp a)) := by
  by_cases ha : a = 0
  · subst ha
    simp
  · have hslope : Tendsto (fun t : ℝ => t⁻¹ • (Real.log (1 + t) - Real.log 1)) (𝓝[≠] 0) (𝓝 1) := by
      simpa using (Real.hasDerivAt_log one_ne_zero).tendsto_slope_zero
    have hdiv_tendsto : Tendsto (fun d : ℕ => a / (d : ℝ)) atTop (𝓝[≠] 0) := by
      rw [tendsto_nhdsWithin_iff]
      refine ⟨?_, ?_⟩
      · simpa using tendsto_const_nhds.div_atTop tendsto_natCast_atTop_atTop
      · filter_upwards [eventually_ge_atTop 1] with d hd
        exact div_ne_zero ha (Nat.cast_ne_zero.mpr (by omega))
    have hcomp : Tendsto (fun d : ℕ => (a / (d : ℝ))⁻¹ * Real.log (1 + a / (d : ℝ))) atTop (𝓝 1) := by
      have h0 := hslope.comp hdiv_tendsto
      simpa only [Function.comp_def, Real.log_one, sub_zero, smul_eq_mul] using h0
    have hmul : Tendsto (fun d : ℕ => (d : ℝ) * Real.log (1 + a / (d : ℝ))) atTop (𝓝 a) := by
      have h1 := hcomp.const_mul a
      rw [mul_one] at h1
      refine h1.congr' ?_
      filter_upwards [eventually_ge_atTop 1] with d hd
      have hd0 : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      field_simp [ha, hd0]
    have hexp : Tendsto (fun d : ℕ => Real.exp ((d : ℝ) * Real.log (1 + a / (d : ℝ))))
        atTop (𝓝 (Real.exp a)) :=
      (Real.continuous_exp.tendsto a).comp hmul
    refine hexp.congr' ?_
    obtain ⟨N, hN⟩ := exists_nat_gt |a|
    filter_upwards [eventually_ge_atTop (max N 1)] with d hd
    have hd_pos : (0 : ℝ) < (d : ℝ) :=
      Nat.cast_pos.mpr (lt_of_lt_of_le Nat.zero_lt_one (le_trans (le_max_right N 1) hd))
    have hd_gt : |a| < (d : ℝ) :=
      lt_of_lt_of_le hN (Nat.cast_le.mpr (le_trans (le_max_left N 1) hd))
    have hpos : 0 < 1 + a / (d : ℝ) := by
      have hneg : -|a| ≤ a := neg_abs_le a
      have : -1 < a / (d : ℝ) := by
        rw [lt_div_iff₀ hd_pos]
        linarith
      linarith
    rw [Real.exp_nat_mul, Real.exp_log hpos]

/-- **Theorem III.1 exact `d → ∞` Laplace–Borel scaling limit:**
For every `lam, x : ℝ`, `B_dq d (lam / d) x → exp (lam * (x - 1))` as `d → ∞`. -/
theorem tendsto_B_dq_exp (lam x : ℝ) :
    Tendsto (fun d : ℕ => B_dq d (lam / (d : ℝ)) x) atTop (nhds (Real.exp (lam * (x - 1)))) := by
  have hrew : (fun d : ℕ => B_dq d (lam / (d : ℝ)) x) =
      (fun d : ℕ => (1 + (lam * (x - 1)) / (d : ℝ)) ^ d) := by
    funext d
    unfold B_dq
    congr 1
    ring
  rw [hrew]
  exact tendsto_one_plus_div_pow_exp_real (lam * (x - 1))

/-- Positivity preservation of `B_{d,q}(x)` for `q ∈ [0, 1]` and `x ≥ 0`. -/
theorem B_dq_nonneg (d : ℕ) {q x : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hx : 0 ≤ x) :
    0 ≤ B_dq d q x := by
  unfold B_dq
  exact pow_nonneg (by nlinarith) d

theorem B_dq_pos (d : ℕ) {q x : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hx : 0 < x) :
    0 < B_dq d q x := by
  unfold B_dq
  have hbase : 0 < (1 - q) + q * x := by
    rcases eq_or_lt_of_le hq0 with rfl | hqpos
    · norm_num
    · nlinarith
  exact pow_pos hbase d

/-- Quantitative exponential domination bound (used in the Dominated Convergence proof of
Theorem III.1(2)): for `d ≥ 1`, `x ≥ 0`, and `0 ≤ lam ≤ d`,
`0 ≤ B_dq d (lam / d) x ≤ exp (lam * (x - 1))`. -/
theorem B_dq_le_exp {d : ℕ} (hd : 1 ≤ d) {lam x : ℝ} (hlam0 : 0 ≤ lam) (hlamd : lam ≤ d)
    (hx0 : 0 ≤ x) :
    0 ≤ B_dq d (lam / (d : ℝ)) x ∧ B_dq d (lam / (d : ℝ)) x ≤ Real.exp (lam * (x - 1)) := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := Nat.cast_pos.mpr (by omega)
  have hq0 : 0 ≤ lam / (d : ℝ) := div_nonneg hlam0 hd_pos.le
  have hq1 : lam / (d : ℝ) ≤ 1 := (div_le_one hd_pos).mpr hlamd
  refine ⟨B_dq_nonneg d hq0 hq1 hx0, ?_⟩
  rw [B_dq_eq_one_add]
  have hbase_nonneg : 0 ≤ 1 + lam / (d : ℝ) * (x - 1) := by
    have : (1 - lam / (d : ℝ)) + (lam / (d : ℝ)) * x = 1 + lam / (d : ℝ) * (x - 1) := by ring
    rw [← this]
    nlinarith
  calc
    (1 + lam / (d : ℝ) * (x - 1)) ^ d
        ≤ (Real.exp (lam / (d : ℝ) * (x - 1))) ^ d :=
      pow_le_pow_left₀ hbase_nonneg (by linarith [Real.add_one_le_exp (lam / (d : ℝ) * (x - 1))]) d
    _ = Real.exp (lam * (x - 1)) := by
      rw [← Real.exp_nat_mul]
      congr 1
      field_simp [hd_pos.ne']

private theorem iteratedDeriv_one_sub_mul_pow (q : ℝ) :
    ∀ k n : ℕ, ∀ t : ℝ,
      iteratedDeriv k (fun u : ℝ => (1 - q * u) ^ n) t =
        (-1 : ℝ) ^ k * (n.descFactorial k : ℝ) * q ^ k * (1 - q * t) ^ (n - k)
  | 0, n, t => by simp
  | k + 1, n, t => by
    rw [iteratedDeriv_succ]
    have hfun : iteratedDeriv k (fun u : ℝ => (1 - q * u) ^ n) =
        fun u : ℝ => (-1 : ℝ) ^ k * (n.descFactorial k : ℝ) * q ^ k * (1 - q * u) ^ (n - k) :=
      funext (iteratedDeriv_one_sub_mul_pow q k n)
    rw [hfun]
    by_cases hkn : k < n
    · have hd1 : HasDerivAt (fun u : ℝ => 1 - q * u) (-q) t := by
        simpa using ((hasDerivAt_id t).const_mul q).const_sub (1 : ℝ)
      have hd2 : HasDerivAt (fun u : ℝ => (1 - q * u) ^ (n - k))
          (((n - k : ℕ) : ℝ) * (1 - q * t) ^ (n - k - 1) * (-q)) t :=
        hd1.pow (n - k)
      have hd3 := hd2.const_mul ((-1 : ℝ) ^ k * (n.descFactorial k : ℝ) * q ^ k)
      rw [hd3.deriv, Nat.descFactorial_succ, Nat.cast_mul, show n - k - 1 = n - (k + 1) by omega]
      rw [pow_succ, pow_succ]
      ring
    · have hsub0 : n - k = 0 := by omega
      simp [hsub0]

/-- **Complete monotonicity sign preservation in reflected variable `t = 1 - x`:**
For all `d, k ∈ ℕ`, `q ≥ 0`, and `q * t ≤ 1`,
`(-1)^k * (d/dt)^k B_{d,q}(1 - t) ≥ 0`. -/
theorem completeMonotone_B_dq_reflected (d k : ℕ) {q t : ℝ} (hq0 : 0 ≤ q) (hqt : q * t ≤ 1) :
    0 ≤ (-1 : ℝ) ^ k * iteratedDeriv k (fun u : ℝ => B_dq d q (1 - u)) t := by
  have hfun : (fun u : ℝ => B_dq d q (1 - u)) = fun u : ℝ => (1 - q * u) ^ d := by
    funext u
    unfold B_dq
    congr 1
    ring
  rw [hfun, iteratedDeriv_one_sub_mul_pow]
  have hsign : (-1 : ℝ) ^ k * ((-1 : ℝ) ^ k * (d.descFactorial k : ℝ) * q ^ k *
      (1 - q * t) ^ (d - k)) =
      (d.descFactorial k : ℝ) * q ^ k * (1 - q * t) ^ (d - k) := by
    have : (-1 : ℝ) ^ k * (-1 : ℝ) ^ k = 1 := by
      rw [← mul_pow]
      norm_num
    linear_combination (d.descFactorial k : ℝ) * q ^ k * (1 - q * t) ^ (d - k) * this
  rw [hsign]
  exact mul_nonneg (mul_nonneg (Nat.cast_nonneg _) (pow_nonneg hq0 k))
    (pow_nonneg (by linarith) _)

/-- Explicit `k`-th derivative of the Laplace composition `t ↦ B_{d,q}(exp (-t))`. -/
theorem iteratedDeriv_B_dq_exp_neg (d : ℕ) (q : ℝ) :
    ∀ k : ℕ, ∀ t : ℝ,
      iteratedDeriv k (fun u : ℝ => B_dq d q (Real.exp (-u))) t =
        ∑ j ∈ Finset.range (d + 1),
          (d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
            (-(j : ℝ)) ^ k * Real.exp (-((j : ℝ) * t)) := by
  have hbinom : ∀ u : ℝ, B_dq d q (Real.exp (-u)) =
      ∑ j ∈ Finset.range (d + 1),
        ((d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j) * Real.exp (-((j : ℝ) * u)) := by
    intro u
    unfold B_dq
    rw [add_comm (1 - q), add_pow]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [mul_pow, ← Real.exp_nat_mul]
    have hexp : (j : ℝ) * (-u) = -((j : ℝ) * u) := by ring
    rw [hexp]
    ring
  intro k
  induction k with
  | zero =>
    intro t
    rw [iteratedDeriv_zero, hbinom t]
    refine Finset.sum_congr rfl fun j _ => by simp
  | succ k ih =>
    intro t
    rw [iteratedDeriv_succ]
    have hfun : iteratedDeriv k (fun u : ℝ => B_dq d q (Real.exp (-u))) =
        fun u : ℝ => ∑ j ∈ Finset.range (d + 1),
          (d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
            (-(j : ℝ)) ^ k * Real.exp (-((j : ℝ) * u)) :=
      funext ih
    rw [hfun]
    have hd : HasDerivAt
        (fun u : ℝ => ∑ j ∈ Finset.range (d + 1),
          (d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
            (-(j : ℝ)) ^ k * Real.exp (-((j : ℝ) * u)))
        (∑ j ∈ Finset.range (d + 1),
          (d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
            (-(j : ℝ)) ^ (k + 1) * Real.exp (-((j : ℝ) * t))) t := by
      refine HasDerivAt.fun_sum fun j _ => ?_
      have hd1 : HasDerivAt (fun u : ℝ => -((j : ℝ) * u)) (-(j : ℝ)) t := by
        have hrew : (fun u : ℝ => -((j : ℝ) * u)) = (fun u : ℝ => (-(j : ℝ)) * u) := by
          funext u; ring
        rw [hrew]
        simpa using (hasDerivAt_id t).const_mul (-(j : ℝ))
      have hd2 := (hd1.exp).const_mul
        ((d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j * (-(j : ℝ)) ^ k)
      exact hd2.congr_deriv (by rw [pow_succ]; ring)
    exact hd.deriv

/-- **Complete monotonicity of the Laplace composition `t ↦ B_{d,q}(exp (-t))`:**
For all `d, k ∈ ℕ`, `q ∈ [0, 1]`, and `t ∈ ℝ`,
`(-1)^k * (d/dt)^k B_{d,q}(exp (-t)) ≥ 0`. -/
theorem completeMonotone_B_dq_exp_neg (d k : ℕ) {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (t : ℝ) :
    0 ≤ (-1 : ℝ) ^ k * iteratedDeriv k (fun u : ℝ => B_dq d q (Real.exp (-u))) t := by
  rw [iteratedDeriv_B_dq_exp_neg, Finset.mul_sum]
  refine Finset.sum_nonneg fun j _ => ?_
  have hrew :
      (-1 : ℝ) ^ k * ((d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
          (-(j : ℝ)) ^ k * Real.exp (-((j : ℝ) * t))) =
        (d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
          (j : ℝ) ^ k * Real.exp (-((j : ℝ) * t)) := by
    have hpow : (-1 : ℝ) ^ k * (-(j : ℝ)) ^ k = (j : ℝ) ^ k := by
      rw [← mul_pow]
      congr 1
      ring
    linear_combination (d.choose j : ℝ) * (1 - q) ^ (d - j) * q ^ j *
      Real.exp (-((j : ℝ) * t)) * hpow
  rw [hrew]
  exact mul_nonneg
    (mul_nonneg
      (mul_nonneg
        (mul_nonneg (Nat.cast_nonneg _) (pow_nonneg (by linarith) _))
        (pow_nonneg hq0 _))
      (pow_nonneg (Nat.cast_nonneg _) _))
    (Real.exp_pos _).le

/-! ## Part 4: Exact `s = -1` Nilpotent Matrix-Rank Polynomial Encoding & Zero-Weight Root Folds
(`polynomial_encoding_6d.md` Thms. II.1(4a) & II.2(1)) -/

/-- The `d × d` strictly upper-triangular nilpotent rank matrix `Q_P` from
`polynomial_encoding_6d.md` Thm. II.1(4a), eq. (2.4).
Row `0` stores `b_j = c_{d + 1 - j} / choose d (d + 1 - j)` for `1 ≤ j ≤ d - 1`,
and rows `1 .. d - 2` carry the superdiagonal shift `1`. -/
noncomputable def nilpRankMatrix (d : ℕ) (P : Polynomial ℝ) : Matrix (Fin d) (Fin d) ℝ :=
  Matrix.of fun i j =>
    if i.val = 0 ∧ 1 ≤ j.val then
      P.coeff (d + 1 - j.val) / (Nat.choose d (d + 1 - j.val) : ℝ)
    else if 1 ≤ i.val ∧ j.val = i.val + 1 then
      1
    else
      0

/-- The top-right matrix unit `E_{0, d - 1}` in `M_d(ℝ)` (for `d ≥ 2`). -/
noncomputable def cornerMatrix (d : ℕ) (hd : 2 ≤ d) : Matrix (Fin d) (Fin d) ℝ :=
  Matrix.single ⟨0, by omega⟩ ⟨d - 1, by omega⟩ (1 : ℝ)

/-- The commuting input matrix `A_P(x) = x I_d + ((c_0 + c_1 x) / d) E_{0, d - 1}` from
`polynomial_encoding_6d.md` Thm. II.1(4a), eq. (2.4). -/
noncomputable def nilpInputMatrix (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ) (x : ℝ) :
    Matrix (Fin d) (Fin d) ℝ :=
  x • (1 : Matrix (Fin d) (Fin d) ℝ) +
    ((P.coeff 0 + P.coeff 1 * x) / (d : ℝ)) • cornerMatrix d hd

/-- The entire analytic continuation of zero-centered `s = -1` Strip-2 matrix evaluation:
`M_{-1, Q}^{zero}(A, d) = ∑_{k=1}^d choose(d, k) • Q^{k-1} * A^k`. -/
noncomputable def M_neg1_zero_mat {n : ℕ} (Q A : Matrix (Fin n) (Fin n) ℝ) (d : ℕ) :
    Matrix (Fin n) (Fin n) ℝ :=
  ∑ k ∈ Finset.Icc 1 d, (Nat.choose d k : ℝ) • (Q ^ (k - 1) * A ^ k)

theorem nilpRankMatrix_col_zero (d : ℕ) (P : Polynomial ℝ) (hd : 2 ≤ d) (i : Fin d) :
    nilpRankMatrix d P i ⟨0, by omega⟩ = 0 := by
  simp [nilpRankMatrix]

theorem nilpRankMatrix_row_last (d : ℕ) (P : Polynomial ℝ) (hd : 2 ≤ d) (j : Fin d) :
    nilpRankMatrix d P ⟨d - 1, by omega⟩ j = 0 := by
  have h1 : d - 1 ≠ 0 := by omega
  have h2 : j.val ≠ (d - 1) + 1 := by omega
  simp [nilpRankMatrix, h1, h2]

theorem nilpRankMatrix_mul_corner (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ) :
    nilpRankMatrix d P * cornerMatrix d hd = 0 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.zero_apply, cornerMatrix, Matrix.single]
  refine Finset.sum_eq_zero fun l _ => ?_
  by_cases hl : l = ⟨0, by omega⟩
  · subst hl
    simp [nilpRankMatrix_col_zero d P hd i]
  · have hne : (⟨0, by omega⟩ : Fin d) ≠ l := fun h => hl h.symm
    simp [Matrix.of_apply, hne]

theorem corner_mul_nilpRankMatrix (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ) :
    cornerMatrix d hd * nilpRankMatrix d P = 0 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.zero_apply, cornerMatrix, Matrix.single]
  refine Finset.sum_eq_zero fun l _ => ?_
  by_cases hl : l = ⟨d - 1, by omega⟩
  · subst hl
    simp [nilpRankMatrix_row_last d P hd j]
  · have hne : (⟨d - 1, by omega⟩ : Fin d) ≠ l := fun h => hl h.symm
    simp [Matrix.of_apply, hne]

theorem cornerMatrix_sq (d : ℕ) (hd : 2 ≤ d) :
    cornerMatrix d hd * cornerMatrix d hd = 0 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.zero_apply, cornerMatrix, Matrix.single]
  refine Finset.sum_eq_zero fun l _ => ?_
  by_cases hl : l = ⟨0, by omega⟩
  · subst hl
    have hne : (⟨d - 1, by omega⟩ : Fin d) ≠ ⟨0, by omega⟩ := by
      intro h
      have := congr_arg Fin.val h
      simp at this
      omega
    simp [Matrix.of_apply, hne]
  · have hne : (⟨0, by omega⟩ : Fin d) ≠ l := fun h => hl h.symm
    simp [Matrix.of_apply, hne]

/-- **Exact commutation `[Q_P, A_P(x)] = 0` (`polynomial_encoding_6d.md` Thm. II.1(4a)).** -/
theorem commute_nilpRankMatrix_nilpInputMatrix (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ) (x : ℝ) :
    Commute (nilpRankMatrix d P) (nilpInputMatrix d hd P x) := by
  unfold Commute SemiconjBy nilpInputMatrix
  rw [mul_add, add_mul, Matrix.mul_smul, Matrix.smul_mul, Matrix.mul_smul, Matrix.smul_mul,
    mul_one, one_mul, nilpRankMatrix_mul_corner, corner_mul_nilpRankMatrix, smul_zero]

private theorem nilpInputMatrix_pow (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ) (x : ℝ) :
    ∀ k : ℕ, 1 ≤ k →
      nilpInputMatrix d hd P x ^ k =
        x ^ k • (1 : Matrix (Fin d) (Fin d) ℝ) +
          ((k : ℝ) * x ^ (k - 1) * ((P.coeff 0 + P.coeff 1 * x) / (d : ℝ))) •
            cornerMatrix d hd
  | 0, hk => by omega
  | 1, _ => by
    simp [nilpInputMatrix]
  | k + 1 + 1, _ => by
    rw [pow_succ, nilpInputMatrix_pow d hd P x (k + 1) (by omega)]
    unfold nilpInputMatrix
    rw [add_mul, mul_add, mul_add]
    simp only [Matrix.smul_mul, Matrix.mul_smul, one_mul, mul_one, cornerMatrix_sq d hd,
      smul_zero, add_zero, smul_smul]
    rw [add_assoc, ← add_smul, ← pow_succ']
    congr 1
    congr 1
    simp only [Nat.add_sub_cancel, Nat.cast_add, Nat.cast_one, pow_succ]
    ring

private theorem nilpRankMatrix_pow_mul_corner (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ)
    {m : ℕ} (hm : 1 ≤ m) :
    nilpRankMatrix d P ^ m * cornerMatrix d hd = 0 := by
  rcases m with _ | m
  · omega
  · rw [pow_succ, mul_assoc, nilpRankMatrix_mul_corner, mul_zero]

/-- Explicit entry formula for all powers `Q_P ^ m` (`m ≥ 1`). -/
theorem nilpRankMatrix_pow_entry (d : ℕ) (P : Polynomial ℝ) :
    ∀ m : ℕ, 1 ≤ m → ∀ i j : Fin d,
      (nilpRankMatrix d P ^ m) i j =
        if i.val = 0 ∧ m ≤ j.val then
          P.coeff (d + m - j.val) / (Nat.choose d (d + m - j.val) : ℝ)
        else if 1 ≤ i.val ∧ j.val = i.val + m then
          1
        else
          0
  | 0, hm, _, _ => by omega
  | 1, _, i, j => by
    simp [nilpRankMatrix]
  | m + 1 + 1, _, i, j => by
    rw [pow_succ, Matrix.mul_apply]
    have ih := nilpRankMatrix_pow_entry d P (m + 1) (by omega)
    by_cases hj : 2 ≤ j.val
    · let l₀ : Fin d := ⟨j.val - 1, by omega⟩
      rw [Finset.sum_eq_single l₀]
      · have hQl₀ : nilpRankMatrix d P l₀ j = 1 := by
          have h1 : l₀.val ≠ 0 := by simp [l₀]; omega
          have h2 : 1 ≤ l₀.val := by simp [l₀]; omega
          have h3 : j.val = l₀.val + 1 := by simp [l₀]; omega
          simp [nilpRankMatrix, h1, h2, h3]
        rw [hQl₀, mul_one, ih i l₀]
        simp only [l₀]
        by_cases hi0 : i.val = 0
        · have hcond : (m + 1 ≤ j.val - 1) ↔ (m + 1 + 1 ≤ j.val) := by omega
          by_cases hmj : m + 1 + 1 ≤ j.val
          · have hmj' : m + 1 ≤ j.val - 1 := hcond.mpr hmj
            have hidx : d + (m + 1) - (j.val - 1) = d + (m + 1 + 1) - j.val := by omega
            simp [hi0, hmj, hmj', hidx]
          · have hmj' : ¬(m + 1 ≤ j.val - 1) := fun h => hmj (hcond.mp h)
            simp [hi0, hmj, hmj']
        · have hi1 : 1 ≤ i.val := by omega
          have hcond : (j.val - 1 = i.val + (m + 1)) ↔ (j.val = i.val + (m + 1 + 1)) := by omega
          by_cases heq : j.val = i.val + (m + 1 + 1)
          · simp [hi0, hi1, heq]
          · have heq' : j.val - 1 ≠ i.val + (m + 1) := fun h => heq (hcond.mp h)
            simp [hi0, hi1, heq, heq']
      · intro l _ hl
        by_cases hl0 : l.val = 0
        · rw [ih i l]
          have h1 : ¬(m + 1 ≤ l.val) := by omega
          have h2 : l.val ≠ i.val + (m + 1) := by omega
          simp [h1, h2]
        · have hQl : nilpRankMatrix d P l j = 0 := by
            have hne : j.val ≠ l.val + 1 := by
              intro h
              apply hl
              ext
              simp only [l₀]
              omega
            simp [nilpRankMatrix, hl0, hne]
          rw [hQl, mul_zero]
      · intro h
        exact absurd (Finset.mem_univ l₀) h
    · have hsum0 : ∑ l : Fin d, (nilpRankMatrix d P ^ (m + 1)) i l * nilpRankMatrix d P l j = 0 := by
        refine Finset.sum_eq_zero fun l _ => ?_
        by_cases hl0 : l.val = 0
        · rw [ih i l]
          have h1 : ¬(m + 1 ≤ l.val) := by omega
          have h2 : l.val ≠ i.val + (m + 1) := by omega
          simp [h1, h2]
        · have hne : j.val ≠ l.val + 1 := by omega
          simp [nilpRankMatrix, hl0, hne]
      rw [hsum0]
      have h1 : ¬(m + 1 + 1 ≤ j.val) := by omega
      have h2 : ¬(1 ≤ i.val ∧ j.val = i.val + (m + 1 + 1)) := by omega
      simp [h1, h2]

/-- **Nilpotency of `Q_P`:** For `d ≥ 1`, `Q_P ^ d = 0`. -/
theorem nilpRankMatrix_pow_self (d : ℕ) (hd : 1 ≤ d) (P : Polynomial ℝ) :
    nilpRankMatrix d P ^ d = 0 := by
  ext i j
  rw [nilpRankMatrix_pow_entry d P d hd i j, Matrix.zero_apply]
  have h1 : ¬(d ≤ j.val) := by omega
  have h2 : j.val ≠ i.val + d := by omega
  simp [h1, h2]

/-- **Theorem II.1(4a) (Exact `s = -1` zero-weight nilpotent matrix-rank polynomial encoding):**
For every `d ≥ 2`, every polynomial `P : Polynomial ℝ` of degree `≤ d`, and every `x : ℝ`,
the top-right `(0, d - 1)` entry of `M_{-1, Q_P}^{zero}(A_P(x), d)` equals `P.eval x` identically. -/
theorem M_neg1_zero_nilpRankMatrix_eval (d : ℕ) (hd : 2 ≤ d) (P : Polynomial ℝ)
    (hdeg : P.natDegree ≤ d) (x : ℝ) :
    (M_neg1_zero_mat (nilpRankMatrix d P) (nilpInputMatrix d hd P x) d)
        ⟨0, by omega⟩ ⟨d - 1, by omega⟩ = P.eval x := by
  unfold M_neg1_zero_mat
  rw [Matrix.sum_apply]
  have hIcc : Finset.Icc 1 d = insert 1 (Finset.Icc 2 d) := by
    ext k
    simp only [Finset.mem_Icc, Finset.mem_insert]
    omega
  rw [hIcc, Finset.sum_insert (by simp)]
  -- First term (`k = 1`): gives `P.coeff 0 + P.coeff 1 * x`
  have hfirst :
      ((Nat.choose d 1 : ℝ) •
        (nilpRankMatrix d P ^ 0 * nilpInputMatrix d hd P x ^ 1))
          ⟨0, by omega⟩ ⟨d - 1, by omega⟩ =
        P.coeff 0 + P.coeff 1 * x := by
    have h0ne : (⟨0, by omega⟩ : Fin d) ≠ ⟨d - 1, by omega⟩ := by
      intro h
      have := congr_arg Fin.val h
      simp at this
      omega
    have hd_ne : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    simp only [Nat.choose_one_right, pow_zero, pow_one, one_mul, Matrix.smul_apply, smul_eq_mul,
      nilpInputMatrix, Matrix.add_apply, Matrix.one_apply, h0ne, ↓reduceIte, mul_zero, zero_add,
      cornerMatrix, Matrix.single, Matrix.of_apply, and_self, mul_one]
    field_simp [hd_ne]
  -- Remaining terms (`2 ≤ k ≤ d`): each gives `P.coeff k * x ^ k`
  have hrest :
      ∑ k ∈ Finset.Icc 2 d,
        ((Nat.choose d k : ℝ) •
          (nilpRankMatrix d P ^ (k - 1) * nilpInputMatrix d hd P x ^ k))
            ⟨0, by omega⟩ ⟨d - 1, by omega⟩ =
        ∑ k ∈ Finset.Icc 2 d, P.coeff k * x ^ k := by
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [Finset.mem_Icc] at hk
    have hpowA := nilpInputMatrix_pow d hd P x k (by omega)
    have hmul :
        nilpRankMatrix d P ^ (k - 1) * nilpInputMatrix d hd P x ^ k =
          x ^ k • nilpRankMatrix d P ^ (k - 1) := by
      rw [hpowA, mul_add, Matrix.mul_smul, Matrix.mul_smul, mul_one,
        nilpRankMatrix_pow_mul_corner d hd P (by omega), smul_zero, add_zero]
    rw [hmul, Matrix.smul_apply, Matrix.smul_apply, smul_eq_mul, smul_eq_mul,
      nilpRankMatrix_pow_entry d P (k - 1) (by omega)]
    have hle : k - 1 ≤ d - 1 := by omega
    have hidx : d + (k - 1) - (d - 1) = k := by omega
    have hch : (Nat.choose d k : ℝ) ≠ 0 :=
      Nat.cast_ne_zero.mpr (Nat.choose_pos hk.2).ne'
    simp only [true_and, hle, ↓reduceIte, hidx]
    field_simp [hch]
  rw [hfirst, hrest]
  -- Combine into `P.eval x = ∑ k ∈ Finset.range (d + 1), P.coeff k * x ^ k`
  rw [Polynomial.eval_eq_sum_range' (Nat.lt_succ_of_le hdeg)]
  have hrange : Finset.range (d + 1) = insert 0 (insert 1 (Finset.Icc 2 d)) := by
    ext k
    simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Icc]
    omega
  rw [hrange, Finset.sum_insert (by simp), Finset.sum_insert (by simp)]
  simp only [pow_zero, mul_one, pow_one]
  ring

/-! ### `s = -1` Zero-Weight Product Root-Placement & Associative `A_{-1,q}^{zero}`-Folds -/

/-- Zero-centered `s = -1` Strip-1 operation `A_{-1,q}^{zero}(u, v) = u + v + q * u * v`. -/
def A_neg1_zero (q u v : ℝ) : ℝ :=
  u + v + q * u * v

/-- Exact multiplicative homomorphism identity `1 + q * (u ⊕_q v) = (1 + q u)(1 + q v)`. -/
theorem one_add_mul_A_neg1_zero (q u v : ℝ) :
    1 + q * A_neg1_zero q u v = (1 + q * u) * (1 + q * v) := by
  unfold A_neg1_zero
  ring

theorem A_neg1_zero_assoc (q u v w : ℝ) :
    A_neg1_zero q (A_neg1_zero q u v) w = A_neg1_zero q u (A_neg1_zero q v w) := by
  unfold A_neg1_zero
  ring

theorem A_neg1_zero_comm (q u v : ℝ) :
    A_neg1_zero q u v = A_neg1_zero q v u := by
  unfold A_neg1_zero
  ring

/-- Associative `A_{-1,q}^{zero}`-fold over a list of inputs. -/
def foldA_neg1_zero (q : ℝ) (L : List ℝ) : ℝ :=
  L.foldr (A_neg1_zero q) 0

/-- Exact product homomorphism for finite `A_{-1,q}^{zero}`-folds:
`1 + q * foldA_neg1_zero q L = ∏ u ∈ L, (1 + q * u)`. -/
theorem one_add_mul_foldA_neg1_zero (q : ℝ) : ∀ L : List ℝ,
    1 + q * foldA_neg1_zero q L = (L.map (fun u => 1 + q * u)).prod
  | [] => by simp [foldA_neg1_zero]
  | u :: L => by
    rw [foldA_neg1_zero, List.foldr_cons, ← foldA_neg1_zero, List.map_cons, List.prod_cons,
      one_add_mul_A_neg1_zero, one_add_mul_foldA_neg1_zero q L]

/-- **Theorem II.2(1) finite Weierstrass `A_{-1,q}^{zero}`-fold root factorization:**
For any `q ≠ 0` and root list `roots`,
`1 + q * foldA_neg1_zero q (roots.map (fun r => x - r - q⁻¹)) = q ^ roots.length * ∏ r ∈ roots, (x - r)`. -/
theorem foldA_neg1_zero_root_factorization {q : ℝ} (hq : q ≠ 0) (roots : List ℝ) (x : ℝ) :
    1 + q * foldA_neg1_zero q (roots.map (fun r => x - r - q⁻¹)) =
      q ^ roots.length * (roots.map (fun r => x - r)).prod := by
  rw [one_add_mul_foldA_neg1_zero]
  induction roots with
  | nil => simp
  | cons r rs ih =>
    simp only [List.map_cons, List.prod_cons, List.length_cons, pow_succ']
    have hfac : 1 + q * (x - r - q⁻¹) = q * (x - r) := by
      field_simp [hq]
      ring
    rw [hfac, ih]
    ring

/-- **Finite `s = -1` zero-weight product root-placement theorem:**
The product `∏ i ∈ s, ((1 - q i) + q i * x)` vanishes at `x = -(1 - q i) / q i` for every
`i ∈ s` with `q i ≠ 0`. -/
theorem prod_affine_eq_zero_at_root {ι : Type*} (s : Finset ι) (q : ι → ℝ) {i : ι}
    (hi : i ∈ s) (hq : q i ≠ 0) :
    (∏ j ∈ s, ((1 - q j) + q j * (-(1 - q i) / q i))) = 0 := by
  refine Finset.prod_eq_zero hi ?_
  field_simp [hq]
  ring

/-- Complete root characterization of the `s = -1` zero-weight product when all `q j ≠ 0`:
`∏ j ∈ s, ((1 - q j) + q j * x) = 0 ↔ ∃ i ∈ s, x = -(1 - q i) / q i`. -/
theorem prod_affine_eq_zero_iff {ι : Type*} (s : Finset ι) (q : ι → ℝ)
    (hq : ∀ j ∈ s, q j ≠ 0) (x : ℝ) :
    (∏ j ∈ s, ((1 - q j) + q j * x)) = 0 ↔ ∃ i ∈ s, x = -(1 - q i) / q i := by
  rw [Finset.prod_eq_zero_iff]
  constructor
  · rintro ⟨i, hi, hzero⟩
    refine ⟨i, hi, ?_⟩
    have hqi : q i ≠ 0 := hq i hi
    apply eq_div_of_mul_eq hqi
    linarith
  · rintro ⟨i, hi, rfl⟩
    refine ⟨i, hi, ?_⟩
    have hqi : q i ≠ 0 := hq i hi
    field_simp [hqi]
    ring

end Hyperops.Groups.TaylorPoly5D
