/-
# Ranks 3 → 4 → 5 on the (s,q) generator surface: generator-free algebra

Informal source: `claudes_corner/notes/opgroups2/rank5_surface.md`.

Everything here is stated for an arbitrary generator `Φ` with a two-sided inverse `Ψ` (so it covers every
slice `s` of the surface and every gauge), plus two slice-specific identities.

* `fold_A_M`, `fold_T`, `fold_U`: the fold identities.  For any generator and any normalised strip solutions,
  `2[1+q]2 = 2[2+q]2 = 2[3+q]2 = 2[4+q]2 = Ψ(2 Φ 2)`.
* `degeneracy_iff_gauge`: that common value is `4` iff `Φ 4 = 2 Φ 2` (the degeneracy gauge).
* `slot_obstruction`: a carrier symmetry `ι` that conjugates the strip-2→3 map (`M' (ι a) c = ι (M a c)`)
  intertwines the two tetrations at height 2 only at its fixed points `ι a = a`.  This is why `x ↦ 1/x`
  (the `q ↔ 2-q` flip) and `W ↦ 1/W` act on ranks ≤ 3 but not on ranks 4, 5.
* `p0_of_sign`: the lower fixed point of the height map exists as soon as `g - id` changes sign (IVT form
  of the carrier-end criterion `y₀ < x₀`).
* `sm1_conjugation`: on `s = -1`, `ℓ(f y) = D · exp(c · ℓ y)` with `ℓ y = (1-q) + q y`,
  `f y = (exp(q(c y - K)) - (1-q))/q`, `D = exp(-q K - c(1-q))`: strip 3→4 is classical tetration.
* `s1_parabolic`: on `s = 1`, `Φ(L) - L Φ'(L) = q (log L - 1)`, so the rank-4 parabolic point is `L = e`
  for every `q`.
-/
import Mathlib

namespace Hyperops.Groups.Rank5Surface

open Real

section Fold

variable (Φ Ψ : ℝ → ℝ)

/-- strip 1→2 and strip 2→3 laws of a generator. -/
def A (a b : ℝ) : ℝ := Ψ (Φ a + Φ b)
def M (a c : ℝ) : ℝ := Ψ (c * Φ a)

/-- `2[1+q]2 = 2[2+q]2`: both are `Ψ(2 Φ 2)`. -/
theorem fold_A_M : A Φ Ψ 2 2 = M Φ Ψ 2 2 := by
  unfold A M; congr 1; ring

/-- `2[3+q]2 = 2[2+q]2` for any strip-3 solution `T` (`T(h+1) = M a (T h)`, `T 0 = 1`), given `M a 1 = a`. -/
theorem fold_T (T : ℝ → ℝ) (a : ℝ) (hrec : ∀ h, T (h + 1) = M Φ Ψ a (T h)) (h0 : T 0 = 1)
    (hM1 : M Φ Ψ a 1 = a) : T 2 = M Φ Ψ a a := by
  have h1 : T 1 = a := by
    have := hrec 0; rw [zero_add, h0, hM1] at this; exact this
  have := hrec 1; rw [show (1 : ℝ) + 1 = 2 by norm_num, h1] at this; exact this

/-- `2[4+q]2 = 2[3+q]2` for any strip-4 solution `U` (`U(y+1) = T (U y)`, `U 0 = 1`), given `T 1 = a`. -/
theorem fold_U (T U : ℝ → ℝ) (a : ℝ) (hrec : ∀ y, U (y + 1) = T (U y)) (h0 : U 0 = 1)
    (hT1 : T 1 = a) : U 2 = T a := by
  have h1 : U 1 = a := by
    have := hrec 0; rw [zero_add, h0, hT1] at this; exact this
  have := hrec 1; rw [show (1 : ℝ) + 1 = 2 by norm_num, h1] at this; exact this

/-- The common value is `4` iff `Φ 4 = 2 Φ 2`, for a two-sided inverse `Ψ`. -/
theorem degeneracy_iff_gauge (hΨΦ : ∀ x, Ψ (Φ x) = x) (hΦΨ : ∀ t, Φ (Ψ t) = t) :
    M Φ Ψ 2 2 = 4 ↔ Φ 4 = 2 * Φ 2 := by
  unfold M
  constructor
  · intro h
    have := congrArg Φ h; rw [hΦΨ] at this; linarith
  · intro h; rw [← h, hΨΦ]

/-- Additive gauge: `Φ + C` satisfies the degeneracy equation for exactly one constant `C`. -/
theorem gauge_unique (C : ℝ) : (Φ 4 + C = 2 * (Φ 2 + C)) ↔ C = Φ 4 - 2 * Φ 2 := by
  constructor <;> intro h <;> linarith

end Fold

section Slot

/-- A carrier symmetry `ι` conjugating strip 2→3 (`M' (ι a) c = ι (M a c)`, scalar slot untouched)
intertwines the height-2 tetrations `T'(ι a, 2) = ι (T(a, 2))` only where `ι a = a`. -/
theorem slot_obstruction (M M' : ℝ → ℝ → ℝ) (ι : ℝ → ℝ) (a : ℝ)
    (hconj : ∀ b c, M' (ι b) c = ι (M b c)) (hι : Function.Injective ι)
    (hMinj : ∀ c₁ c₂, M a c₁ = M a c₂ → c₁ = c₂)
    (h2 : M' (ι a) (ι a) = ι (M a a)) : ι a = a := by
  rw [hconj] at h2
  exact hMinj _ _ (hι h2)

end Slot

/-- IVT form of the carrier-end criterion: if `g(x₀) < x₀` and `g(x₁) > x₁` on a segment where `g` is
continuous, the height map has a fixed point `p₀ ∈ [x₀, x₁]`. -/
theorem p0_of_sign (g : ℝ → ℝ) (x₀ x₁ : ℝ) (hx : x₀ ≤ x₁)
    (hg : ContinuousOn g (Set.Icc x₀ x₁)) (h0 : g x₀ < x₀) (h1 : x₁ < g x₁) :
    ∃ p ∈ Set.Icc x₀ x₁, g p = p := by
  have hc : ContinuousOn (fun x => g x - x) (Set.Icc x₀ x₁) := hg.sub continuousOn_id
  have := intermediate_value_Icc hx hc
  have hmem : (0 : ℝ) ∈ Set.Icc (g x₀ - x₀) (g x₁ - x₁) := ⟨by linarith, by linarith⟩
  obtain ⟨p, hp, hp0⟩ := this hmem
  exact ⟨p, hp, by simp only at hp0; linarith⟩

/-- `s = -1`: strip 3→4 is conjugate to an exponential: `ℓ(f y) = D · exp(c · ℓ(y))`. -/
theorem sm1_conjugation (q c K y : ℝ) (hq : q ≠ 0) :
    (1 - q) + q * ((Real.exp (q * (c * y - K)) - (1 - q)) / q)
      = Real.exp (-q * K - c * (1 - q)) * Real.exp (c * ((1 - q) + q * y)) := by
  rw [← Real.exp_add]
  field_simp
  ring_nf

/-- `s = 1`: `Φ(L) - L Φ'(L) = q (log L - 1)`, so the parabolic point of the height map is `L = e`. -/
theorem s1_parabolic (q L : ℝ) (hL : L ≠ 0) :
    ((1 - q) * L + q * Real.log L) - L * ((1 - q) + q / L) = q * (Real.log L - 1) := by
  field_simp
  ring

theorem s1_parabolic_e (q : ℝ) :
    ((1 - q) * Real.exp 1 + q * Real.log (Real.exp 1))
      - Real.exp 1 * ((1 - q) + q / Real.exp 1) = 0 := by
  rw [s1_parabolic q _ (Real.exp_pos 1).ne', Real.log_exp]; ring

end Hyperops.Groups.Rank5Surface
