/-
# Rank projective: algebraic facts behind `rank_projective.md`

Informal source: `claudes_corner/notes/opgroups2/rank_projective.md` (exploratory note, round 5).

1. **sl₂ closure.** The Wronskian bracket `f g' - f' g` of two quadratics is a quadratic, with the
   explicit sl₂ structure constants (`sl2_bracket`). Brackets with `1` and `x` (ranks 1, 2) stay
   in span{1, x} (`aff_bracket`).
2. **Homographic formal group laws.** `F(t,s) = (t + s + b t s)/(1 - c t s)` is associative where
   the denominators are nonzero (`homog_assoc`), so all members of the sl₂ class are group laws.
3. **The aff(1) path with identity `4t/(1+3t)` keeps `2[t]2 = 4`** (`affPath_two_two`), and it
   misses the rest of the agreement hyperbola: at `(3, 3/2)` its value differs from `9/2` for
   `0 < t < 1` (`affPath_off_hyperbola`).
4. **Ceiling.** Squaring is not a Möbius map on `(0,∞)` (`sq_not_moebius`). So the recursion
   `H(a,2) = a·a` is impossible when the slot maps of `H` are Möbius maps, which is what a common
   sl₂ forces.
5. **Expansive laws have no identity.** A law with `a ≤ a ⊕ b` on `(0,∞)` cannot be
   `a b / e` (`expansive_ne_mul_div`); the weak inequality passes to pointwise limits
   (`expansive_limit`). These are the two halves of the clopen argument of the projective no-go.
-/
import Mathlib

namespace Hyperops.Groups.RankProjective

open Filter Topology

/-- Bracket of two quadratic vector fields (coefficients) is the explicit quadratic. -/
theorem sl2_bracket (a0 a1 a2 b0 b1 b2 x : ℝ) :
    (a0 + a1 * x + a2 * x ^ 2) * (b1 + 2 * b2 * x) - (a1 + 2 * a2 * x) * (b0 + b1 * x + b2 * x ^ 2)
      = (a0 * b1 - a1 * b0) + 2 * (a0 * b2 - a2 * b0) * x + (a1 * b2 - a2 * b1) * x ^ 2 := by
  ring

/-- The fields of ranks 1 and 2 (coefficients `1` and `x`) close on aff(1): `[∂, x∂] = ∂`. -/
theorem aff_bracket (a0 a1 b0 b1 x : ℝ) :
    (a0 + a1 * x) * b1 - a1 * (b0 + b1 * x) = a0 * b1 - a1 * b0 := by
  ring

/-- The homographic formal group law. -/
noncomputable def homog (b c t s : ℝ) : ℝ := (t + s + b * t * s) / (1 - c * t * s)

theorem homog_assoc (b c t s u : ℝ) (h1 : 1 - c * t * s ≠ 0) (h2 : 1 - c * s * u ≠ 0)
    (h3 : 1 - c * homog b c t s * u ≠ 0) (h4 : 1 - c * t * homog b c s u ≠ 0) :
    homog b c (homog b c t s) u = homog b c t (homog b c s u) := by
  unfold homog at *
  have e3 : (1 - c * t * s) - c * (t + s + b * t * s) * u ≠ 0 := by
    intro h; apply h3; field_simp; linear_combination h
  have e4 : (1 - c * s * u) - c * t * (s + u + b * s * u) ≠ 0 := by
    intro h; apply h4; field_simp; linear_combination h
  have h1' : 1 - t * s * c ≠ 0 := by rwa [show t * s * c = c * t * s by ring]
  have h2' : 1 - s * c * u ≠ 0 := by rwa [show s * c * u = c * s * u by ring]
  rw [div_eq_div_iff]
  · field_simp
    ring
  · intro h; apply e3; field_simp at h; linear_combination h
  · intro h; apply e4; field_simp at h; linear_combination h

/-- The aff(1) path: field `(1-t) + t x`, identity `e`; `z = (1-t) + t x` is multiplicative
relative to `z(e)`. -/
noncomputable def affPath (t e a b : ℝ) : ℝ :=
  (((1 - t) + t * a) * ((1 - t) + t * b) / ((1 - t) + t * e) - (1 - t)) / t

theorem affPath_two_two (t : ℝ) (ht : 0 < t) :
    affPath t (4 * t / (1 + 3 * t)) 2 2 = 4 := by
  unfold affPath
  have h1 : (1 + 3 * t) ≠ 0 := by positivity
  have h2 : (1 - t) + t * (4 * t / (1 + 3 * t)) = (1 + t) ^ 2 / (1 + 3 * t) := by
    field_simp; ring
  rw [h2]
  have h3 : (1 + t) ^ 2 ≠ 0 := by positivity
  field_simp
  ring

theorem affPath_off_hyperbola (t : ℝ) (ht0 : 0 < t) (ht1 : t < 1) :
    affPath t (4 * t / (1 + 3 * t)) 3 (3 / 2) ≠ 9 / 2 := by
  unfold affPath
  have h1 : (1 + 3 * t) ≠ 0 := by positivity
  have h2 : (1 - t) + t * (4 * t / (1 + 3 * t)) = (1 + t) ^ 2 / (1 + 3 * t) := by
    field_simp; ring
  rw [h2]
  have h3 : (1 + t) ^ 2 ≠ 0 := by positivity
  intro h
  field_simp at h
  have : t * (1 - t) = 0 := by nlinarith [h]
  rcases mul_eq_zero.mp this with h | h <;> linarith

/-- Squaring is not a Möbius map on `(0,∞)`. -/
theorem sq_not_moebius (a b c d : ℝ) (hdet : a * d - b * c ≠ 0)
    (h : ∀ x : ℝ, 0 < x → x ^ 2 * (c * x + d) = a * x + b) : False := by
  have e1 := h 1 one_pos
  have e2 := h 2 two_pos
  have e3 := h 3 (by norm_num)
  have e4 := h 4 (by norm_num)
  have hc : c = 0 := by linarith
  have hd : d = 0 := by subst hc; linarith
  have ha : a = 0 := by subst hc; subst hd; linarith
  have hb : b = 0 := by subst hc; subst hd; subst ha; linarith
  apply hdet; rw [ha, hd, hc]; ring

/-- A weakly expansive law on `(0,∞)` is not of the form `a b / e`. -/
theorem expansive_ne_mul_div (op : ℝ → ℝ → ℝ) (hexp : ∀ a b, 0 < a → 0 < b → a ≤ op a b)
    (e : ℝ) (he : 0 < e) (hop : ∀ a b, 0 < a → 0 < b → op a b = a * b / e) : False := by
  have h := hexp e (e / 2) he (by positivity)
  rw [hop e (e / 2) he (by positivity)] at h
  have : e * (e / 2) / e = e / 2 := by field_simp
  rw [this] at h
  linarith

/-- Weak expansivity passes to pointwise limits of laws. -/
theorem expansive_limit (ops : ℕ → ℝ → ℝ → ℝ) (op : ℝ → ℝ → ℝ)
    (hconv : ∀ a b, Tendsto (fun n => ops n a b) atTop (𝓝 (op a b)))
    (hexp : ∀ n a b, 0 < a → 0 < b → a ≤ ops n a b) :
    ∀ a b, 0 < a → 0 < b → a ≤ op a b := by
  intro a b ha hb
  exact ge_of_tendsto (hconv a b) (Eventually.of_forall fun n => hexp n a b ha hb)

end Hyperops.Groups.RankProjective

#print axioms Hyperops.Groups.RankProjective.homog_assoc
#print axioms Hyperops.Groups.RankProjective.affPath_off_hyperbola
#print axioms Hyperops.Groups.RankProjective.sq_not_moebius
#print axioms Hyperops.Groups.RankProjective.expansive_limit
