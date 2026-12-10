/-
# The (s,q) generator surface: exact algebraic lemmas

Informal source: `claudes_corner/notes/opgroups2/generator_surface.md` (round 5).

Surface: `Φ'_{s,q} = [(1-q) + q x^{-s}]^{1/s}`; `s = 1` is Construction A (form `dΦ` linear in `q`),
`s = -1` is the affine/sl₂ family (field `1/Φ'` linear in `q`).

1. `form_and_field_linear` (tradeoff core): if `Φ' = a + b/x` (degeneracy-type, a pencil member) and
   `1/Φ' = α + βx + γx²` (Lie-compatible with `+` and `×`) on `x > 0`, then `a = 0` or `b = 0`:
   only the endpoints `×` and `+`.
2. `deg_gauge`: for every generator there is exactly one additive constant making `2∘2 = 4`
   (`Φ(4) = 2Φ(2)`), so the single equation `2∘2 = 4` carries no information about `s`.
-/
import Mathlib

namespace Hyperops.Groups.GeneratorSurface

/-- If `(a + b/x) * (α + β x + γ x²) = 1` for all `x > 0`, then `a = 0 ∨ b = 0`. -/
theorem form_and_field_linear {a b α β γ : ℝ}
    (h : ∀ x : ℝ, 0 < x → (a + b / x) * (α + β * x + γ * x ^ 2) = 1) : a = 0 ∨ b = 0 := by
  have e : ∀ x : ℝ, 0 < x →
      a * γ * x ^ 3 + (a * β + b * γ) * x ^ 2 + (a * α + b * β) * x + b * α = x := by
    intro x hx
    have := h x hx
    have hx0 : x ≠ 0 := ne_of_gt hx
    field_simp at this
    linear_combination this
  have h1 := e 1 one_pos
  have h2 := e 2 two_pos
  have h3 := e 3 (by norm_num)
  have h4 := e 4 (by norm_num)
  norm_num at h1 h2 h3 h4
  have P3 : a * γ = 0 := by linarith
  have P2 : a * β + b * γ = 0 := by linarith
  have P1 : a * α + b * β = 1 := by linarith
  have P0 : b * α = 0 := by linarith
  by_contra hne
  rw [not_or] at hne
  obtain ⟨ha, hb⟩ := hne
  have hγ : γ = 0 := by
    rcases mul_eq_zero.mp P3 with h | h
    · exact absurd h ha
    · exact h
  have hα : α = 0 := by
    rcases mul_eq_zero.mp P0 with h | h
    · exact absurd h hb
    · exact h
  have hβ : β = 0 := by
    rw [hγ, mul_zero, add_zero] at P2
    rcases mul_eq_zero.mp P2 with h | h
    · exact absurd h ha
    · exact h
  rw [hα, hβ] at P1
  norm_num at P1

/-- Exactly one additive gauge constant makes `2∘2 = 4`. -/
theorem deg_gauge (Φ : ℝ → ℝ) : ∃! C : ℝ, Φ 4 + C = 2 * (Φ 2 + C) := by
  refine ⟨Φ 4 - 2 * Φ 2, by ring, ?_⟩
  intro C hC
  linarith

/-- Pairwise brackets on the Box–Cox slice: the coefficient of `[x^a ∂, x^b ∂]` is
`(b - a) x^(a+b-1)`; with `b = 2 - a` and `1` this closes (sl₂ triple `{a, 1, 2-a}`).
Here: the exponent bookkeeping `a + (2 - a) - 1 = 1` and `a + 1 - 1 = a`, `(2-a) + 1 - 1 = 2 - a`. -/
theorem boxcox_triple_exponents (a : ℝ) :
    a + (2 - a) - 1 = 1 ∧ a + 1 - 1 = a ∧ (2 - a) + 1 - 1 = 2 - a := by
  refine ⟨by ring, by ring, by ring⟩

end Hyperops.Groups.GeneratorSurface

#print axioms Hyperops.Groups.GeneratorSurface.form_and_field_linear
#print axioms Hyperops.Groups.GeneratorSurface.deg_gauge
