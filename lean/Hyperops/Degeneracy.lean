/-
# Endpoint degeneracy for the generator family `Φ_q = (1-q)·x + q·ln x`

Formalization of the *endpoint-degeneracy lemma* of
`continuous_hyperoperation_framework_checkpoint.md` §22.1.

`Φ_q` is **linear in `q`**: it is the affine combination `(1-q)·id + q·log` of the two
endpoint generators.  Consequently any relation that is affine in the generator and that
holds for both `id` and `log` holds for every `Φ_q`.  That mechanism is isolated as
`degenerate_of_affine_combination` (D4); `first_strip_degenerate` (D1) and
`second_strip_degenerate` (D2) are its two concrete instances, and `two_two_four_*` (D3)
the numeric endpoint case `2[r]2 = 4`.
-/
import Mathlib

namespace Hyperops

open Real

/-- The Construction-A generator family: `Φ_q x = (1-q) x + q ln x`.
`Φ 0 = id` and `Φ 1 = log` are the two strip endpoints. -/
noncomputable def Φ (q x : ℝ) : ℝ := (1 - q) * x + q * Real.log x

@[simp] theorem Φ_zero (x : ℝ) : Φ 0 x = x := by simp [Φ]

@[simp] theorem Φ_one (x : ℝ) : Φ 1 x = Real.log x := by simp [Φ]

/-- `Φ q` is the affine combination `(1-q) • id + q • log` of the endpoint generators. -/
theorem Φ_eq_affine_combination (q x : ℝ) :
    Φ q x = (1 - q) * (id x) + q * (Real.log x) := rfl

/-! ### D4 — the general principle: additive-type relations are preserved by affine
combination of the generators. -/

/-- **D4 (endpoint-degeneracy preservation, additive form).**  If two generators `f` and `g`
each satisfy the first-strip relation at `(a,b;c)`, so does every affine combination
`(1-q)•f + q•g`.  This is the "linear in `q`" mechanism of §22.1. -/
theorem degenerate_of_affine_combination (f g : ℝ → ℝ) (a b c q : ℝ)
    (hf : f a + f b = f c) (hg : g a + g b = g c) :
    ((1 - q) * f a + q * g a) + ((1 - q) * f b + q * g b)
      = (1 - q) * f c + q * g c := by
  linear_combination (1 - q) * hf + q * hg

/-- **D4′ (scalar-multiplication form).**  The same mechanism for the second-strip relation
`b · Φ(a) = Φ(c)`. -/
theorem degenerate_of_affine_combination_smul (f g : ℝ → ℝ) (a b c q : ℝ)
    (hf : b * f a = f c) (hg : b * g a = g c) :
    b * ((1 - q) * f a + q * g a) = (1 - q) * f c + q * g c := by
  linear_combination (1 - q) * hf + q * hg

/-! ### D1 — first strip (ranks 1→2): the locus `a + b = ab`. -/

/-- **D1 (first-strip degeneracy).**  On the invariant locus `a + b = c = a·b`
(equivalently `(a-1)(b-1) = 1`) the addition-strip relation `Φ_q a + Φ_q b = Φ_q c`
holds for *every* `q`, hence `A_q(a,b) = c` for all `q`. -/
theorem first_strip_degenerate (q a b c : ℝ) (ha : 0 < a) (hb : 0 < b)
    (h1 : a + b = c) (h2 : a * b = c) :
    Φ q a + Φ q b = Φ q c := by
  have hlog : Real.log a + Real.log b = Real.log c := by
    rw [← h2, Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
  simp only [Φ]
  rw [← hlog, ← h1]
  ring

/-! ### D2 — second strip (ranks 2→3): the locus `ab = a^b`. -/

/-- **D2 (second-strip degeneracy).**  On the invariant locus `a·b = c = a^b`
(equivalently `a^(b-1) = b`) the multiplication-strip relation `b · Φ_q a = Φ_q c` holds
for *every* `q`, hence `M_q(a,b) = c` for all `q`.  Here `a ^ b` is `Real.rpow`. -/
theorem second_strip_degenerate (q a b c : ℝ) (ha : 0 < a)
    (h1 : a * b = c) (h2 : a ^ b = c) :
    b * Φ q a = Φ q c := by
  have hlog : b * Real.log a = Real.log c := by
    rw [← h2, Real.log_rpow ha]
  simp only [Φ]
  rw [← hlog, ← h1]
  ring

/-! ### D3 — the concrete endpoint instance `2[r]2 = 4`. -/

theorem log_four : Real.log 4 = 2 * Real.log 2 := by
  have : (4 : ℝ) = 2 ^ (2 : ℕ) := by norm_num
  rw [this, Real.log_pow]
  norm_num

/-- **D3a.**  `(2,2;4)` lies on the first-strip locus: `2 + 2 = 4 = 2 * 2`. -/
theorem two_two_four_first (q : ℝ) : Φ q 2 + Φ q 2 = Φ q 4 :=
  first_strip_degenerate q 2 2 4 (by norm_num) (by norm_num) (by norm_num) (by norm_num)

/-- **D3b.**  `(2,2;4)` lies on the second-strip locus: `2 * 2 = 4 = 2 ^ 2`. -/
theorem two_two_four_second (q : ℝ) : 2 * Φ q 2 = Φ q 4 :=
  second_strip_degenerate q 2 2 4 (by norm_num) (by norm_num)
    (by rw [show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]; norm_num)

/-- **D3 (combined).**  `(2,2;4)` is degenerate at *both* integer endpoints of both the
first and the second strip, which by D4 is what forces `2[r]2 = 4` for all `r ∈ [1,3]`. -/
theorem two_two_four (q : ℝ) : Φ q 2 + Φ q 2 = Φ q 4 ∧ 2 * Φ q 2 = Φ q 4 :=
  ⟨two_two_four_first q, two_two_four_second q⟩

end Hyperops
