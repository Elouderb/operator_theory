/-
# Clock world and quantum composition rules: clean lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\rog_qm.md`.

* `thales_of_sum_rules` : if two outcome amplitudes sum to 1 (U fixes the uniform state) and their squared moduli
                          sum to 1 (unitarity), then |A|² = Re A.  The Thales identity is a corollary of the two
                          normalisations, not a source of the square.
* `thales_sphere`       : N outcomes: Σ A_j = 1 and Σ |A_j|² = 1 ⇒ Σ |A_j − ½|² = N/4.
* `two_level_defect`    : for A = (1−p) + p e^{iφ}: |A|² − Re A = p(2p−1)(1 − cos φ).
* `weyl_gauge_breaks_thales` : in the flip-invariant gauge the return amplitude is real, cos θ, and |A|² ≠ Re A
                          at θ = π/3.
* `no_sqrt_neg_one_nonelliptic` : in ℝ[j]/(j² + τ) with τ ≤ 0 (dual, split) nothing squares to −1.
* `sqrt_neg_one_elliptic` : for τ > 0 the element j/√τ squares to −1.
* `dual_char_on_AJ`     : the GKS-C2 log-probability α ln t + γ (t²/t) on the dual Abel–Jacobi curve equals
                          (α+γ)·Φ_q(t), q = α/(α+γ).
* `born_exponent_half`  : 2·(1/2)^(p/2) = 1 ↔ p = 2 (equal split of the clock at h = ½ conserves Σ|A|^p iff p = 2).
-/
import Mathlib

namespace Hyperops.ClockQM

open Complex

theorem thales_of_sum_rules (A B : ℂ) (h1 : A + B = 1)
    (h2 : Complex.normSq A + Complex.normSq B = 1) : Complex.normSq A = A.re := by
  have hB : B = 1 - A := by rw [← h1]; ring
  subst hB
  have hre : (1 - A).re = 1 - A.re := by simp
  have him : (1 - A).im = -A.im := by simp
  rw [Complex.normSq_apply, Complex.normSq_apply, hre, him] at h2
  rw [Complex.normSq_apply]
  nlinarith [h2]

theorem thales_sphere {n : ℕ} (a : Fin n → ℂ) (h1 : ∑ j, a j = 1)
    (h2 : ∑ j, Complex.normSq (a j) = 1) :
    ∑ j, Complex.normSq (a j - 1 / 2) = (n : ℝ) / 4 := by
  have key : ∀ j, Complex.normSq (a j - 1 / 2) = Complex.normSq (a j) - (a j).re + 1 / 4 := by
    intro j
    rw [Complex.normSq_apply, Complex.normSq_apply]
    simp
    ring
  simp_rw [key]
  rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, h2]
  have hre : ∑ j, (a j).re = 1 := by
    have := congrArg Complex.re h1
    simpa [Complex.re_sum] using this
  rw [hre]
  simp
  ring

theorem two_level_defect (p φ : ℝ) :
    Complex.normSq ((1 - p : ℂ) + p * Complex.exp (φ * I)) -
        ((1 - p : ℂ) + p * Complex.exp (φ * I)).re
      = p * (2 * p - 1) * (1 - Real.cos φ) := by
  rw [Complex.exp_mul_I]
  have hc : (Complex.cos φ).re = Real.cos φ := Complex.cos_ofReal_re φ
  have hs : (Complex.sin φ).re = Real.sin φ := Complex.sin_ofReal_re φ
  have hc' : (Complex.cos φ).im = 0 := by rw [← Complex.ofReal_cos]; simp
  have hs' : (Complex.sin φ).im = 0 := by rw [← Complex.ofReal_sin]; simp
  simp [Complex.normSq_apply, hc, hs, hc', hs']
  linear_combination p ^ 2 * Real.cos_sq_add_sin_sq φ

theorem weyl_gauge_breaks_thales :
    Complex.normSq (Real.cos (Real.pi / 3) : ℂ) ≠ ((Real.cos (Real.pi / 3) : ℂ)).re := by
  rw [Real.cos_pi_div_three]
  simp

/-- Multiplication in ℝ[j]/(j² + τ) on pairs. -/
def ckMul (τ : ℝ) (x y : ℝ × ℝ) : ℝ × ℝ := (x.1 * y.1 - τ * x.2 * y.2, x.1 * y.2 + x.2 * y.1)

theorem no_sqrt_neg_one_nonelliptic (τ : ℝ) (hτ : τ ≤ 0) (x : ℝ × ℝ) :
    ckMul τ x x ≠ (-1, 0) := by
  intro h
  have h1 := congrArg Prod.fst h
  simp [ckMul] at h1
  nlinarith [sq_nonneg x.1, sq_nonneg x.2, mul_nonneg (neg_nonneg.mpr hτ) (sq_nonneg x.2)]

theorem sqrt_neg_one_elliptic (τ : ℝ) (hτ : 0 < τ) :
    ckMul τ (0, 1 / Real.sqrt τ) (0, 1 / Real.sqrt τ) = (-1, 0) := by
  have hs : Real.sqrt τ ^ 2 = τ := Real.sq_sqrt hτ.le
  have hne : Real.sqrt τ ≠ 0 := (Real.sqrt_pos.mpr hτ).ne'
  simp only [ckMul, Prod.mk.injEq]
  constructor
  · field_simp
    nlinarith [hs]
  · ring

theorem dual_char_on_AJ (α γ t : ℝ) (ht : 0 < t) (hs : α + γ ≠ 0) :
    α * Real.log t + γ * (t ^ 2 / t) =
      (α + γ) * ((1 - α / (α + γ)) * t + α / (α + γ) * Real.log t) := by
  have ht' : t ≠ 0 := ht.ne'
  field_simp
  ring

theorem born_exponent_half (p : ℝ) : 2 * (1 / 2 : ℝ) ^ (p / 2) = 1 ↔ p = 2 := by
  constructor
  · intro h
    have h' : (1 / 2 : ℝ) ^ (p / 2) = 1 / 2 := by linarith
    have hl := congrArg Real.log h'
    rw [Real.log_rpow (by norm_num)] at hl
    have hne : Real.log (1 / 2 : ℝ) ≠ 0 := by
      have : Real.log (1 / 2 : ℝ) < 0 := Real.log_neg (by norm_num) (by norm_num)
      exact this.ne
    have : p / 2 = 1 := by
      have := mul_right_cancel₀ hne (hl.trans (one_mul _).symm)
      exact this
    linarith
  · intro h
    subst h
    norm_num

end Hyperops.ClockQM
