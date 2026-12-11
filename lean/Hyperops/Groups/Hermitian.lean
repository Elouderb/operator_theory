/-
# Hermitian / Jordan side remarks for Construction A

Informal source: `hermitian_jordan.md` (claudes_corner notes, opgroups2).

* `degeneracy_comm`: on square matrices over a field, the degeneracy relation `A * B = A + B`
  forces `A * B = B * A` (since `(A - 1) * (B - 1) = 1` and one-sided inverses of square
  matrices are two-sided).  Hence the matrix degeneracy locus lies in the commuting variety,
  where every rank-q law agrees with `+` and `×`.
* `polarize_jordan`: a symmetric biadditive product with `H • H = H * H` is the Jordan product,
  `2 • (H • K) = H * K + K * H`.  This is the algebraic core of the trilemma: the linearisation at
  the identity of a product extending `×` on commuting pairs is the Jordan multiplication.
* `harmonic_field`: the translation field `1/Φ_q'(x) = x / ((1-q) x + q)`, i.e. the Kubo–Ando
  representing function of the weighted harmonic mean.
* `pencil_deriv_neg_of_gt_one`, `pencil_deriv_neg_of_neg`: outside `q ∈ [0,1]` the scalar
  derivative `(1-q) + q/x` of `Φ_q` is negative somewhere on `(0,∞)`, so `Φ_q` is not even
  monotone there (hence not operator monotone).
-/
import Mathlib

namespace Hyperops.Groups.Hermitian

open Matrix

/-- The matrix degeneracy locus is commutative. -/
theorem degeneracy_comm {n K : Type*} [Fintype n] [DecidableEq n] [Field K]
    (A B : Matrix n n K) (h : A * B = A + B) : A * B = B * A := by
  have h1 : (A - 1) * (B - 1) = 1 := by
    simp only [sub_mul, mul_sub, mul_one, one_mul, h]; abel
  have h2 : (B - 1) * (A - 1) = 1 := mul_eq_one_comm.mp h1
  have h3 : B * A = B + A := by
    have := h2
    simp only [sub_mul, mul_sub, mul_one, one_mul] at this
    calc B * A = (B * A - A - (B - 1)) + A + (B - 1) := by abel
      _ = 1 + A + (B - 1) := by rw [this]
      _ = B + A := by abel
  rw [h, h3, add_comm]

/-- Polarisation: a symmetric biadditive product agreeing with the square on the diagonal is
the (doubled) Jordan product. -/
theorem polarize_jordan {R : Type*} [Ring R] (f : R → R → R)
    (hadd_l : ∀ a b c, f (a + b) c = f a c + f b c)
    (hadd_r : ∀ a b c, f a (b + c) = f a b + f a c)
    (hsymm : ∀ a b, f a b = f b a)
    (hsq : ∀ a, f a a = a * a) (H K : R) :
    f H K + f H K = H * K + K * H := by
  have e := hsq (H + K)
  rw [hadd_l, hadd_r, hadd_r, hsq H, hsq K, hsymm K H] at e
  have hexp : (H + K) * (H + K) = H * H + (H * K + K * H) + K * K := by noncomm_ring
  rw [hexp] at e
  have key : f H K + f H K - (H * K + K * H) =
      (H * H + f H K + (f H K + K * K)) - (H * H + (H * K + K * H) + K * K) := by abel
  rw [e, sub_self] at key
  exact sub_eq_zero.mp key

/-- The translation field of `A_q` is the Kubo–Ando function of the weighted harmonic mean. -/
theorem harmonic_field (q x : ℝ) (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    1 / ((1 - q) + q / x) = x / ((1 - q) * x + q) := by
  have hx' : x ≠ 0 := hx.ne'
  have hden : (1 - q) * x + q ≠ 0 := by
    rcases eq_or_lt_of_le hq0 with h | h
    · subst h; simpa using hx'
    · have : 0 < (1 - q) * x + q := by nlinarith
      exact this.ne'
  field_simp

/-- For `q > 1` the derivative `(1-q) + q/x` of `Φ_q` is negative beyond the zero
`x = q/(q-1)`, which lies on the carrier `(0,∞)`. -/
theorem pencil_deriv_neg_of_gt_one (q : ℝ) (hq : 1 < q) :
    ∃ x : ℝ, 0 < x ∧ (1 - q) + q / x < 0 := by
  refine ⟨2 * q / (q - 1), by positivity, ?_⟩
  have h1 : q - 1 ≠ 0 := by linarith
  have hq0 : q ≠ 0 := by linarith
  have : q / (2 * q / (q - 1)) = (q - 1) / 2 := by field_simp
  rw [this]; linarith

/-- For `q < 0` the derivative `(1-q) + q/x` is negative near `0`, below the zero
`x = -q/(1-q) ∈ (0,1)`. -/
theorem pencil_deriv_neg_of_neg (q : ℝ) (hq : q < 0) :
    ∃ x : ℝ, 0 < x ∧ (1 - q) + q / x < 0 := by
  refine ⟨-q / (2 * (1 - q)), ?_, ?_⟩
  · apply div_pos <;> linarith
  · have h1 : (1 - q) ≠ 0 := by linarith
    have hq0 : q ≠ 0 := by linarith
    have : q / (-q / (2 * (1 - q))) = -(2 * (1 - q)) := by field_simp
    rw [this]; linarith

/-- For `q ∈ [0,1]` the derivative is nonnegative on the whole carrier (both pencil
coefficients are nonnegative; the operator-monotone range). -/
theorem pencil_deriv_nonneg (q x : ℝ) (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    0 ≤ (1 - q) + q / x := by
  have : 0 ≤ q / x := div_nonneg hq0 hx.le
  linarith

end Hyperops.Groups.Hermitian

#print axioms Hyperops.Groups.Hermitian.degeneracy_comm
#print axioms Hyperops.Groups.Hermitian.polarize_jordan
#print axioms Hyperops.Groups.Hermitian.harmonic_field
#print axioms Hyperops.Groups.Hermitian.pencil_deriv_neg_of_gt_one
#print axioms Hyperops.Groups.Hermitian.pencil_deriv_neg_of_neg
#print axioms Hyperops.Groups.Hermitian.pencil_deriv_nonneg
