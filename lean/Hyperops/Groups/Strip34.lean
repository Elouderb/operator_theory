/-
# The 3→4 strip: three clean lemmas

Informal source: `claudes_corner/notes/opgroups2/strip_3_4.md`.

* `rescale_identity` (§5 there): with `y = L v`, `x = L u` (`L, u > 0`) the third-strip relation
  `Φ_q(x) - Φ_q(L) = c (y - L)`, `Φ_q(x) = (1-q) x + q log x`, divided by `(1-q) L`, is the
  two-parameter normal form `(u - 1) + ε log u = κ (v - 1)` with `ε = q/((1-q)L)`,
  `κ = c/(1-q)`. (Exact; this is what makes the `q → 0` limit tractable.)
* `nonlin_nonneg`: the Koenigs remainder `R = q L (w - 1 - log w)/((1-q)L + q)` is `≥ 0`,
  because `log w ≤ w - 1`.
* `pencil_unit_modulus` (§7 there, regime (B)): if `|p ζ + (1 - p)| = 1` for every `ζ` on the unit
  circle then `p = 0` or `p = 1`. This is the step that turns the minimal-type pencil
  `w(h) = p e^{iπh} + (1-p) e^{-iπh}` plus "`log |ψ ∘ T|` affine" into the two minimal windings.
-/
import Mathlib

namespace Hyperops.Groups.Strip34

open Real

/-- Exact rescaling of the third-strip relation to the normal form `(u-1) + ε log u = κ (v-1)`. -/
theorem rescale_identity (q c L u v : ℝ) (hq : q ≠ 1) (hL : 0 < L) (hu : 0 < u)
    (h : (1 - q) * (L * u) + q * Real.log (L * u) - ((1 - q) * L + q * Real.log L)
        = c * (L * v - L)) :
    (u - 1) + q / ((1 - q) * L) * Real.log u = c / (1 - q) * (v - 1) := by
  have h1 : (1 - q) ≠ 0 := sub_ne_zero.mpr (Ne.symm hq)
  have hL' : L ≠ 0 := ne_of_gt hL
  rw [Real.log_mul hL' (ne_of_gt hu)] at h
  field_simp
  linear_combination h

/-- The Koenigs remainder of `f_{q,a}` at its fixed point has a sign: `w - 1 - log w ≥ 0`. -/
theorem nonlin_nonneg (q L w : ℝ) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (hL : 0 < L) (hw : 0 < w) :
    0 ≤ q * L * (w - 1 - Real.log w) / ((1 - q) * L + q) := by
  have h1 : Real.log w ≤ w - 1 := Real.log_le_sub_one_of_pos hw
  have hden : 0 ≤ (1 - q) * L + q := by nlinarith
  apply div_nonneg _ hden
  have : 0 ≤ w - 1 - Real.log w := by linarith
  have : 0 ≤ q * L := mul_nonneg hq0 hL.le
  positivity

/-- The unit-modulus pencil: `|p ζ + (1-p)| = 1` on the whole unit circle forces `p ∈ {0,1}`. -/
theorem pencil_unit_modulus (p : ℂ)
    (h : ∀ θ : ℝ, ‖p * Complex.exp (θ * Complex.I) + (1 - p)‖ = 1) : p = 0 ∨ p = 1 := by
  have hpi := h Real.pi
  have hp2 := h (Real.pi / 2)
  have hm2 := h (-(Real.pi / 2))
  have e1 : Complex.exp (↑Real.pi * Complex.I) = -1 := Complex.exp_pi_mul_I
  have e2 : Complex.exp (↑(Real.pi / 2) * Complex.I) = Complex.I := by
    rw [show (↑(Real.pi / 2) : ℂ) * Complex.I = ↑Real.pi / 2 * Complex.I by push_cast; ring]
    exact Complex.exp_pi_div_two_mul_I
  have e3 : Complex.exp (↑(-(Real.pi / 2)) * Complex.I) = -Complex.I := by
    rw [show (↑(-(Real.pi / 2)) : ℂ) * Complex.I = -(↑Real.pi / 2 * Complex.I) by push_cast; ring,
      Complex.exp_neg, Complex.exp_pi_div_two_mul_I, Complex.inv_I]
  rw [e1] at hpi; rw [e2] at hp2; rw [e3] at hm2
  -- pass to squared moduli in real coordinates
  have sq : ∀ z : ℂ, ‖z‖ = 1 → z.re ^ 2 + z.im ^ 2 = 1 := by
    intro z hz
    have := Complex.sq_norm z
    rw [hz, Complex.normSq_apply] at this
    nlinarith [this]
  have A := sq _ hpi
  have B := sq _ hp2
  have C := sq _ hm2
  simp only [Complex.add_re, Complex.add_im, Complex.mul_re, Complex.mul_im, Complex.sub_re,
    Complex.sub_im, Complex.one_re, Complex.one_im, Complex.neg_re, Complex.neg_im,
    Complex.I_re, Complex.I_im] at A B C
  have hy : p.im = 0 := by nlinarith [A, B, C]
  have hx : p.re * (p.re - 1) = 0 := by
    rw [hy] at A; nlinarith [A]
  rcases mul_eq_zero.mp hx with h0 | h1
  · left; exact Complex.ext (by simpa using h0) (by simpa using hy)
  · right; exact Complex.ext (by simp; linarith) (by simpa using hy)

end Hyperops.Groups.Strip34
