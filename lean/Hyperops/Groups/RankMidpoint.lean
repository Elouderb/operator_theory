/-
# Midpoints between an operation and its inverse (clean lemmas)

Informal source: `D:\claudes_corner\notes\opgroups2\rank_midpoint.md`.

* `no_continuous_sqrt_neg`  : no continuous `g : ℝ → ℝ` with `g ∘ g = -id`
                              (so no continuous real half-inverse of any `ι_q`, which is
                              conjugate to negation by `Φ_q`).
* `twist_medial`            : the twisted law `x ∘ y = x + ζ y` is medial (entropic).
* `twist_assoc_iff`         : it is associative iff `ζ^2 = ζ` (over a domain: `ζ ∈ {0,1}`).
* `twist_comm_iff`          : it is commutative iff `ζ = 1` (over a nontrivial ring with `1 ≠ 0`,
                              tested at `x = 1, y = 0`).
* `half_twist_galois`       : at `ζ = i`, twisting the second slot by negation equals complex
                              conjugation for real generator values (self-duality at t = 1/2).
* `swap_power_eval`         : the principal power `P^h = E₊ + z E₋` of the 2×2 swap, read through
                              `ev (u,v) = u - v`, is multiplication by `z`; and its first component
                              from the state `(1,0)` is `(1+z)/2 = 1/2 + z (1 - 1/2)`, the rotation
                              lift of `x ↦ 1 - x` about `1/2`.
* `homog_two_two`           : any 1-homogeneous combination `F(x, log x)` sends `2 ⋆ 2` to the
                              value at `4` (the invariant `2[r]2 = 4` does not select a midpoint).
-/
import Mathlib

namespace Hyperops.Groups.RankMidpoint

/-- No continuous real square root of negation. -/
theorem no_continuous_sqrt_neg :
    ¬ ∃ g : ℝ → ℝ, Continuous g ∧ ∀ x, g (g x) = -x := by
  rintro ⟨g, hc, hg⟩
  have hinj : Function.Injective g := by
    intro a b hab
    have := congrArg g hab
    rw [hg, hg] at this
    linarith
  rcases hc.strictMono_of_inj hinj with hm | hm
  · have h2 : StrictMono (g ∘ g) := hm.comp hm
    have := h2 (show (0:ℝ) < 1 by norm_num)
    simp only [Function.comp, hg] at this
    linarith
  · have h2 : StrictMono (g ∘ g) := hm.comp hm
    have := h2 (show (0:ℝ) < 1 by norm_num)
    simp only [Function.comp, hg] at this
    linarith

/-- The twisted law `x + ζ y` is medial. -/
theorem twist_medial {R : Type*} [CommRing R] (ζ x y z w : R) :
    (x + ζ * y) + ζ * (z + ζ * w) = (x + ζ * z) + ζ * (y + ζ * w) := by ring

/-- Associativity of the twisted law forces `ζ^2 = ζ`, and conversely. -/
theorem twist_assoc_iff {R : Type*} [CommRing R] (ζ : R) :
    (∀ x y z : R, (x + ζ * y) + ζ * z = x + ζ * (y + ζ * z)) ↔ ζ ^ 2 = ζ := by
  constructor
  · intro h
    have := h 0 0 1
    simp at this
    rw [sq]; exact this.symm
  · intro h x y z
    have : ζ * (ζ * z) = ζ * z := by rw [← mul_assoc, ← sq, h]
    rw [mul_add, this]; ring

/-- Commutativity of the twisted law forces `ζ = 1`. -/
theorem twist_comm_iff {R : Type*} [CommRing R] (ζ : R) :
    (∀ x y : R, x + ζ * y = y + ζ * x) ↔ ζ = 1 := by
  constructor
  · intro h
    have := h 1 0
    simp at this
    exact this.symm
  · rintro rfl x y; ring

/-- At the half step `ζ = i`, inverting the second slot is complex conjugation
(for real generator values `σ = Φ a`, `τ = Φ b`). -/
theorem half_twist_galois (σ τ : ℝ) :
    (σ : ℂ) + Complex.I * ((-τ : ℝ) : ℂ) = (starRingEnd ℂ) ((σ : ℂ) + Complex.I * (τ : ℂ)) := by
  apply Complex.ext <;> simp

/-- The principal power of the swap matrix, as a map on pairs. -/
noncomputable def swapPow (z : ℂ) (v : ℂ × ℂ) : ℂ × ℂ :=
  ((v.1 + v.2) / 2 + z * ((v.1 - v.2) / 2), (v.1 + v.2) / 2 - z * ((v.1 - v.2) / 2))

theorem swap_power_eval (z : ℂ) (v : ℂ × ℂ) :
    (swapPow z v).1 - (swapPow z v).2 = z * (v.1 - v.2) := by
  unfold swapPow; ring

theorem swap_power_first (z : ℂ) :
    (swapPow z (1, 0)).1 = (1 + z) / 2 ∧ (1 + z) / 2 = 1 / 2 + z * (1 - 1 / 2) := by
  unfold swapPow; constructor <;> ring

/-- `swapPow` is a one-parameter group in `z` (multiplicative): `P^h P^k = P^{h+k}`. -/
theorem swapPow_mul (z w : ℂ) (v : ℂ × ℂ) :
    swapPow z (swapPow w v) = swapPow (z * w) v := by
  unfold swapPow; ext <;> simp <;> ring

/-- Any 1-homogeneous `F` gives `F(4, log 4) = 2 F(2, log 2)`: the invariant `2 ⋆ 2 = 4`
holds for every 1-homogeneous mean of the endpoint generators. -/
theorem homog_two_two (F : ℝ → ℝ → ℝ) (hF : ∀ a b : ℝ, F (2 * a) (2 * b) = 2 * F a b) :
    F 4 (Real.log 4) = 2 * F 2 (Real.log 2) := by
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  rw [h4, show (4:ℝ) = 2 * 2 by norm_num, hF]

end Hyperops.Groups.RankMidpoint
