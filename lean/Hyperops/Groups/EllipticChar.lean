/-
# Algebraic heart of the elliptic horizontal-chord characterization

Informal source: `claudes_corner/notes/opgroups/elliptic_characterization.md` §2-3.

On the real identity branch of a Weierstrass curve `y² = f(x) = 4x³ - g₂x - g₃`, a *horizontal
chord* is a triple of distinct points with the same `y²`, i.e. three distinct `x`-values
with `f x = f y = f z`.  Two facts are the core of the structure theorem for the first-strip
condition `Φ(a) + Φ(b) = Φ(a + b)` along such chords:

* `fibre_sum_zero` : `x + y + z = 0`, `xy + yz + zx = -g₂/4`, `x² + y² + z² = g₂/2`
  (Vieta, derived from distinctness and equality of values only);
* `trace_kernel` : the trace `h ↦ h(x) + h(y) + h(z)` kills `x` and `x² - g₂/6`.
  Hence `Φ = ℘'·h(℘)` with `h ∈ span{x, x² - g₂/6}·ℝ[f]` solves the condition
  (the module `ker Tr = ℝ[f]·x ⊕ ℝ[f]·(x² - g₂/6)`; `ℝ[f]`-multiples are handled by `trace_mul_fibre_const`,
  because `f x = f y = f z` makes any function of `f` a common factor).
-/
import Mathlib

namespace Hyperops.Groups

/-- The Weierstrass cubic `f(x) = 4x³ - g₂ x - g₃`. -/
def wcubic (g₂ g₃ x : ℝ) : ℝ := 4 * x ^ 3 - g₂ * x - g₃

/-- Three distinct points with equal `f`-value: `x + y + z = 0`. -/
theorem fibre_sum_zero (g₂ g₃ x y z : ℝ) (hxy : x ≠ y) (hyz : y ≠ z) (hxz : x ≠ z)
    (h1 : wcubic g₂ g₃ x = wcubic g₂ g₃ y) (h2 : wcubic g₂ g₃ y = wcubic g₂ g₃ z) :
    x + y + z = 0 := by
  unfold wcubic at h1 h2
  have e1 : (x - y) * (4 * (x ^ 2 + x * y + y ^ 2) - g₂) = 0 := by nlinarith
  have e2 : (y - z) * (4 * (y ^ 2 + y * z + z ^ 2) - g₂) = 0 := by nlinarith
  have f1 : 4 * (x ^ 2 + x * y + y ^ 2) - g₂ = 0 :=
    (mul_eq_zero.mp e1).resolve_left (sub_ne_zero.mpr hxy)
  have f2 : 4 * (y ^ 2 + y * z + z ^ 2) - g₂ = 0 :=
    (mul_eq_zero.mp e2).resolve_left (sub_ne_zero.mpr hyz)
  have e3 : (x - z) * (x + y + z) = 0 := by nlinarith
  exact (mul_eq_zero.mp e3).resolve_left (sub_ne_zero.mpr hxz)

/-- Second Vieta relation and the power sum `x² + y² + z² = g₂ / 2`. -/
theorem fibre_power_sum (g₂ g₃ x y z : ℝ) (hxy : x ≠ y) (hyz : y ≠ z) (hxz : x ≠ z)
    (h1 : wcubic g₂ g₃ x = wcubic g₂ g₃ y) (h2 : wcubic g₂ g₃ y = wcubic g₂ g₃ z) :
    x ^ 2 + y ^ 2 + z ^ 2 = g₂ / 2 := by
  have hs := fibre_sum_zero g₂ g₃ x y z hxy hyz hxz h1 h2
  unfold wcubic at h1
  have e1 : (x - y) * (4 * (x ^ 2 + x * y + y ^ 2) - g₂) = 0 := by nlinarith
  have f1 : 4 * (x ^ 2 + x * y + y ^ 2) - g₂ = 0 :=
    (mul_eq_zero.mp e1).resolve_left (sub_ne_zero.mpr hxy)
  have hz : z = -x - y := by linarith
  subst hz
  nlinarith

/-- **Trace kernel.** On a horizontal-chord fibre the traces of `x` and of `x² - g₂/6` vanish. -/
theorem trace_kernel (g₂ g₃ x y z : ℝ) (hxy : x ≠ y) (hyz : y ≠ z) (hxz : x ≠ z)
    (h1 : wcubic g₂ g₃ x = wcubic g₂ g₃ y) (h2 : wcubic g₂ g₃ y = wcubic g₂ g₃ z) :
    (x + y + z = 0) ∧ ((x ^ 2 - g₂ / 6) + (y ^ 2 - g₂ / 6) + (z ^ 2 - g₂ / 6) = 0) := by
  refine ⟨fibre_sum_zero g₂ g₃ x y z hxy hyz hxz h1 h2, ?_⟩
  have := fibre_power_sum g₂ g₃ x y z hxy hyz hxz h1 h2
  linarith

/-- Multiplying by any function of `f` (same value `w` at all three fibre points) keeps the
trace zero: this is the `ℝ[f]`-module structure of the kernel. -/
theorem trace_mul_fibre_const (g₂ g₃ x y z : ℝ) (q : ℝ → ℝ) (hxy : x ≠ y) (hyz : y ≠ z)
    (hxz : x ≠ z) (h1 : wcubic g₂ g₃ x = wcubic g₂ g₃ y) (h2 : wcubic g₂ g₃ y = wcubic g₂ g₃ z) :
    x * q (wcubic g₂ g₃ x) + y * q (wcubic g₂ g₃ y) + z * q (wcubic g₂ g₃ z) = 0 ∧
    (x ^ 2 - g₂ / 6) * q (wcubic g₂ g₃ x) + (y ^ 2 - g₂ / 6) * q (wcubic g₂ g₃ y)
      + (z ^ 2 - g₂ / 6) * q (wcubic g₂ g₃ z) = 0 := by
  obtain ⟨a, b⟩ := trace_kernel g₂ g₃ x y z hxy hyz hxz h1 h2
  have e1 : wcubic g₂ g₃ y = wcubic g₂ g₃ x := h1.symm
  have e2 : wcubic g₂ g₃ z = wcubic g₂ g₃ x := h2.symm.trans e1
  rw [e1, e2]
  constructor
  · calc _ = (x + y + z) * q (wcubic g₂ g₃ x) := by ring
      _ = 0 := by rw [a]; ring
  · calc _ = ((x ^ 2 - g₂ / 6) + (y ^ 2 - g₂ / 6) + (z ^ 2 - g₂ / 6)) * q (wcubic g₂ g₃ x) := by ring
      _ = 0 := by rw [b]; ring

/-- **Horizontal-chord equation for `Φ = P·h(x)`-type generators.** If `Φ` is odd under the
reflection (`Φ(2ω - a) = -Φ(a)`, `Φ(a_k) = c·H(x_k)` with common `c = ℘'` on the fibre) and the
trace of `H` vanishes, then `Φ(a_i) + Φ(a_j) = Φ(2ω - a_k)`. -/
theorem chord_equation_of_trace (c Hx Hy Hz Φx Φy Φz Φrx Φry Φrz : ℝ)
    (hx : Φx = c * Hx) (hy : Φy = c * Hy) (hz : Φz = c * Hz)
    (hrx : Φrx = -Φx) (hry : Φry = -Φy) (hrz : Φrz = -Φz)
    (htr : Hx + Hy + Hz = 0) :
    Φx + Φy = Φrz ∧ Φx + Φz = Φry ∧ Φy + Φz = Φrx := by
  have hΦ : Φx + Φy + Φz = 0 := by rw [hx, hy, hz]; linear_combination c * htr
  refine ⟨?_, ?_, ?_⟩ <;> linarith

#print axioms fibre_sum_zero
#print axioms fibre_power_sum
#print axioms trace_kernel
#print axioms trace_mul_fibre_const
#print axioms chord_equation_of_trace

end Hyperops.Groups
