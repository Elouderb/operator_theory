/-
# Polynomial shadows of `Hom(G_m, G_a) = 0` and `Hom(G_a, G_m) = 0`

Informal source: `claudes_corner/notes/opgroups/algebraic_track.md` §3 and
`claudes_corner/notes/operator_theory_groups.md` §6: `G_m × G_a` has exactly two
one-dimensional algebraic subgroups because there are no nonzero algebraic homomorphisms
between `G_m` and `G_a`.  These are the two elementary halves, stated over `ℝ`:

* `poly_log_eq_zero`: a real polynomial with `p(xy) = p(x) + p(y)` for all `x, y > 0`
  is `0` (no polynomial logarithm; only positive arguments are used, as in Construction A).
* `poly_exp_trivial`: a real polynomial with `p(x + y) = p(x) p(y)` for all `x, y` is
  `0` or `1` (no polynomial exponential).

They are the reason why the algebraic members of the pencil `(1-q) dx + q dx/x` are only the
two endpoints: an algebraic law in between would need a polynomial (more generally rational)
logarithm or exponential.  (The full non-algebraicity theorem uses a residue argument that is
not formalized here.)
-/
import Mathlib

namespace Hyperops.Groups

open Polynomial

/-- **No polynomial logarithm.** If `p(xy) = p(x) + p(y)` for all `x, y > 0`, then `p = 0`. -/
theorem poly_log_eq_zero (p : ℝ[X])
    (h : ∀ x y : ℝ, 0 < x → 0 < y → p.eval (x * y) = p.eval x + p.eval y) : p = 0 := by
  -- the identity `p(2x) = p(x) + p(2)` on `(0, ∞)` is a polynomial identity
  have hcomp : p.comp (C 2 * X) = p + C (p.eval 2) := by
    apply eq_of_infinite_eval_eq
    apply (Set.Ioi_infinite (0 : ℝ)).mono
    intro x hx
    simp only [Set.mem_ofPred_eq, eval_comp, eval_mul, eval_C, eval_X, eval_add]
    rw [h 2 x two_pos hx, add_comm]
  -- compare coefficients: `2^n c_n = c_n` for `n ≥ 1`
  have hn : ∀ n, 1 ≤ n → p.coeff n = 0 := by
    intro n hn
    have hn0 : n ≠ 0 := by omega
    have hc := congrArg (fun r => r.coeff n) hcomp
    simp only [comp_C_mul_X_coeff, coeff_add, coeff_C, hn0, ite_false, add_zero] at hc
    have h2 : (2 : ℝ) ^ n ≠ 1 := (one_lt_pow₀ (by norm_num : (1 : ℝ) < 2) (by omega)).ne'
    have hm : p.coeff n * ((2 : ℝ) ^ n - 1) = 0 := by rw [mul_sub, hc]; ring
    rcases mul_eq_zero.mp hm with h0 | h0
    · exact h0
    · exact absurd (sub_eq_zero.mp h0) h2
  have hp : p = C (p.coeff 0) := by
    ext n
    rcases n with _ | n
    · simp
    · rw [hn _ (by omega), coeff_C]
      simp
  have h11 := h 1 1 one_pos one_pos
  rw [hp] at h11
  simp only [mul_one, eval_C] at h11
  have h0 : p.coeff 0 = 0 := by linarith
  rw [hp, h0, map_zero]

/-- **No polynomial exponential.** If `p(x + y) = p(x) p(y)` for all real `x, y`, then
`p = 0` or `p = 1`. -/
theorem poly_exp_trivial (p : ℝ[X])
    (h : ∀ x y : ℝ, p.eval (x + y) = p.eval x * p.eval y) : p = 0 ∨ p = 1 := by
  have hsq : p.comp (C 2 * X) = p ^ 2 := by
    apply Polynomial.funext
    intro x
    simp only [eval_comp, eval_mul, eval_C, eval_X, eval_pow]
    rw [two_mul, h, sq]
  have hdeg : p.natDegree = 0 := by
    have := congrArg natDegree hsq
    rw [natDegree_comp, natDegree_C_mul_X _ two_ne_zero, mul_one, natDegree_pow] at this
    omega
  obtain ⟨c, rfl⟩ := natDegree_eq_zero.mp hdeg
  have h00 := h 0 0
  simp only [add_zero, eval_C] at h00
  have hc : c * (c - 1) = 0 := by rw [mul_sub, ← h00]; ring
  rcases mul_eq_zero.mp hc with h0 | h0
  · left; rw [h0, map_zero]
  · right; rw [sub_eq_zero.mp h0, map_one]

end Hyperops.Groups

#print axioms Hyperops.Groups.poly_log_eq_zero
#print axioms Hyperops.Groups.poly_exp_trivial
