/-
# The probability thread: algebraic cores

Informal source: `D:\claudes_corner\notes\opgroups2\stats_thread.md`.

* `gw_progeny_rank`   : if T = u·e^{λ(T-1)} (Poisson(λ) Galton–Watson total-progeny pgf, in log form) and
                        q(1-λ) = 1, then Φ_q T = q log u + Φ_q 1 with Φ_q t = (1-q) t + q log t.
                        The progeny pgf is the transition map from rank 1 (×) to rank q.
* `gw_hom`            : consequently T(u₁u₂) is the identity-1 rank-q sum of T(u₁), T(u₂).
* `subordinator_cgf`  : Φ_q(1-θ) = (1-q) - K(θ), K(θ) = (1-q)θ - q log(1-θ) the CGF of (1-q) + Gamma(q,1).
* `nu_variance`       : the mixing law of the Stieltjes representation has m₁ = q, m₂ = q(1+s+q(1-s))/2,
                        hence variance (1+s) q (1-q)/2.
* `half_mixture`      : s = 1/2: ((1-q) + q y)² = (1-q)² + 2q(1-q) y + q² /x when y² = 1/x
                        (binomial mixture of Beta(k/2,(2-k)/2) atoms).
* `urn_gf_s1`         : s = 1 generating function of the rank-q binomials:
                        (1-q)/(1-w) + q/(1-wz) = (1/(1-w)) · ((1-q) + q/x),  x = (1-wz)/(1-w).
* `nef_var_s1_at_one` : s = 1 variance function V(μ) = (μ + q - 1)²/q equals q at μ = 1.
-/
import Mathlib

namespace Hyperops.StatThread

open Real

/-- Poisson Galton–Watson progeny: Φ_q(T) = q log u + Φ_q(1) when q(1-λ) = 1. -/
theorem gw_progeny_rank (T u q lam : ℝ)
    (hT : Real.log T = Real.log u + lam * (T - 1)) (hq : q * (1 - lam) = 1) :
    (1 - q) * T + q * Real.log T = q * Real.log u + ((1 - q) * 1 + q * Real.log 1) := by
  rw [Real.log_one, hT]
  linear_combination (1 - T) * hq

/-- Homomorphism form: Φ(T(u₁u₂)) = Φ(T u₁) + Φ(T u₂) - Φ(1). -/
theorem gw_hom (T₁ T₂ T₁₂ u₁ u₂ q lam : ℝ) (hu₁ : u₁ ≠ 0) (hu₂ : u₂ ≠ 0)
    (h₁ : Real.log T₁ = Real.log u₁ + lam * (T₁ - 1))
    (h₂ : Real.log T₂ = Real.log u₂ + lam * (T₂ - 1))
    (h₁₂ : Real.log T₁₂ = Real.log (u₁ * u₂) + lam * (T₁₂ - 1))
    (hq : q * (1 - lam) = 1) :
    (1 - q) * T₁₂ + q * Real.log T₁₂
      = ((1 - q) * T₁ + q * Real.log T₁) + ((1 - q) * T₂ + q * Real.log T₂) - (1 - q) := by
  rw [h₁, h₂, h₁₂, Real.log_mul hu₁ hu₂]
  linear_combination (T₁ + T₂ - T₁₂ - 1) * hq

/-- Φ_q is the reflected CGF of (1-q) + Gamma(q,1). -/
theorem subordinator_cgf (q θ : ℝ) :
    (1 - q) * (1 - θ) + q * Real.log (1 - θ)
      = (1 - q) - ((1 - q) * θ - q * Real.log (1 - θ)) := by
  ring

/-- Variance of the mixing law ν_{s,q}. -/
theorem nu_variance (s q : ℝ) :
    q * (1 + s + q * (1 - s)) / 2 - q ^ 2 = (1 + s) * q * (1 - q) / 2 := by
  ring

/-- s = 1/2: the generator derivative is a Binomial(2,q) mixture of the atoms 1, x^{-1/2}, x^{-1}. -/
theorem half_mixture (q x y : ℝ) (hy : y ^ 2 = 1 / x) :
    ((1 - q) + q * y) ^ 2 = (1 - q) ^ 2 + 2 * q * (1 - q) * y + q ^ 2 * (1 / x) := by
  rw [← hy]; ring

/-- s = 1 generating function of the rank-q binomials (all-or-nothing law). -/
theorem urn_gf_s1 (q w z : ℝ) (hw : 1 - w ≠ 0) (hwz : 1 - w * z ≠ 0) :
    (1 - q) / (1 - w) + q / (1 - w * z)
      = (1 / (1 - w)) * ((1 - q) + q / ((1 - w * z) / (1 - w))) := by
  field_simp

/-- s = 1 NEF variance function at the identity μ = 1 is q. -/
theorem nef_var_s1_at_one (q : ℝ) (hq : q ≠ 0) : (1 + q - 1) ^ 2 / q = q := by
  field_simp; ring

end Hyperops.StatThread
