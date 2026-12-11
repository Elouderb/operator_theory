import Mathlib

/-!
# Minkowski and Clifford readings of Construction A (opgroups2, `minkowski_clifford.md`)

Elementary algebraic facts behind the Lorentzian / dual-number dictionary:

* `pencil_norm`, `pencil_timelike_iff`: the light-cone form `Q(α,β) = αβ` on the pencil
  `ω_q = (1-q) du + q dv` is `q(1-q)`, positive exactly on the window `0 < q < 1`.
* `boost_cosh_invariant`: the unit change `(α,β) ↦ (kα,β)` preserves the cosh-rapidity ratio.
* `velocity_of_rank`: `tanh(½ ln c) = 2q-1` written with `exp`, `c = q/(1-q)`.
* `einstein_odds`: multiplying odds `c` is Einstein addition of `v = 2q-1`.
* `causal_window`: `ω_q(γ'(t)) = (1-q) + q/t > 0` on the carrier for `q ∈ [0,1]`;
  `zero_on_carrier`: for `q > 1` or `q < 0` the zero `t = q/(q-1)` lies on the carrier.
* `disc_boost`, `disc_flip`, `flip_rung`: the discriminant form on `⟨dx, dx/x, dx/x²⟩` is
  invariant under `x ↦ kx` and `x ↦ 1/x`, and `x ↦ 1/x` carries the rank-`q` member to `2-q`.
* `dual_arg_add`: the argument `b/a` of a dual number is additive under multiplication.
* `cayley_klein_proj`: projectivised multiplication in `ℝ[j]/(j²+τ)` is `F_τ`.
* `deformed_pencil`: `d/dy` of the Cayley–Klein–deformed generator has zero `y = -q/(1-q)` for all `τ`.
-/

namespace Hyperops.Groups.Minkowski

theorem pencil_norm (q : ℝ) : (1 - q) * q = q * (1 - q) := by ring

theorem pencil_timelike_iff (q : ℝ) : 0 < (1 - q) * q ↔ 0 < q ∧ q < 1 := by
  constructor
  · intro h
    by_contra hc
    rw [not_and_or] at hc
    rcases hc with h1 | h1
    · push Not at h1
      nlinarith
    · push Not at h1
      nlinarith
  · rintro ⟨h0, h1⟩
    exact mul_pos (by linarith) h0

theorem boost_cosh_invariant (k α β α' β' : ℝ) (hk : k ≠ 0) :
    (k * α * β' + k * α' * β) ^ 2 / (4 * (k * α * β) * (k * α' * β')) =
      (α * β' + α' * β) ^ 2 / (4 * (α * β) * (α' * β')) := by
  have e1 : (k * α * β' + k * α' * β) ^ 2 = k ^ 2 * (α * β' + α' * β) ^ 2 := by ring
  have e2 : 4 * (k * α * β) * (k * α' * β') = k ^ 2 * (4 * (α * β) * (α' * β')) := by ring
  rw [e1, e2, mul_div_mul_left _ _ (pow_ne_zero 2 hk)]

theorem velocity_of_rank (q : ℝ) (h0 : 0 < q) (h1 : q < 1) :
    (Real.exp (2 * (Real.log (q / (1 - q)) / 2)) - 1) /
      (Real.exp (2 * (Real.log (q / (1 - q)) / 2)) + 1) = 2 * q - 1 := by
  have hc : 0 < q / (1 - q) := div_pos h0 (by linarith)
  have : 2 * (Real.log (q / (1 - q)) / 2) = Real.log (q / (1 - q)) := by ring
  rw [this, Real.exp_log hc]
  have h1' : (1 - q) ≠ 0 := by linarith
  field_simp
  ring

theorem einstein_odds (q₁ q₂ : ℝ) (a0 : 0 < q₁) (a1 : q₁ < 1) (b0 : 0 < q₂) (b1 : q₂ < 1) :
    2 * (q₁ * q₂ / (q₁ * q₂ + (1 - q₁) * (1 - q₂))) - 1 =
      ((2 * q₁ - 1) + (2 * q₂ - 1)) / (1 + (2 * q₁ - 1) * (2 * q₂ - 1)) := by
  have hD : 0 < q₁ * q₂ + (1 - q₁) * (1 - q₂) := by
    have := mul_pos a0 b0
    have := mul_pos (sub_pos.mpr a1) (sub_pos.mpr b1)
    linarith
  have hE : 1 + (2 * q₁ - 1) * (2 * q₂ - 1) = 2 * (q₁ * q₂ + (1 - q₁) * (1 - q₂)) := by ring
  rw [hE]
  field_simp
  ring

theorem causal_window (q t : ℝ) (ht : 0 < t) (h0 : 0 ≤ q) (h1 : q ≤ 1) :
    0 < (1 - q) + q / t := by
  rcases eq_or_lt_of_le h1 with h | h
  · subst h; simp [ht]
  · have : 0 ≤ q / t := div_nonneg h0 ht.le
    linarith

theorem zero_on_carrier (q : ℝ) (hq : q < 0 ∨ 1 < q) :
    0 < q / (q - 1) ∧ (1 - q) + q / (q / (q - 1)) = 0 := by
  have hq0 : q ≠ 0 := by rcases hq with h | h <;> intro e <;> linarith
  have hq1 : q - 1 ≠ 0 := by rcases hq with h | h <;> intro e <;> linarith
  refine ⟨?_, ?_⟩
  · rcases hq with h | h
    · exact div_pos_of_neg_of_neg h (by linarith)
    · exact div_pos (by linarith) (by linarith)
  · field_simp
    ring

/-- discriminant of the numerator of `(α x² + β x + γ) dx / x²` -/
def disc (α β γ : ℝ) : ℝ := β ^ 2 - 4 * α * γ

theorem disc_boost (k α β γ : ℝ) (hk : k ≠ 0) : disc (k * α) β (γ / k) = disc α β γ := by
  unfold disc; field_simp

theorem disc_flip (α β γ : ℝ) : disc (-γ) (-β) (-α) = disc α β γ := by
  unfold disc; ring

theorem disc_A_plane (q : ℝ) : disc (1 - q) q 0 = q ^ 2 := by unfold disc; ring

/-- `x ↦ 1/x` sends the rung-[0,1] member `(1-q, q, 0)` to `-(0, q, 1-q)`, which is the
rung-[1,2] member `(0, 2-q', q'-1)` at `q' = 2-q`. -/
theorem flip_rung (q : ℝ) : (2 - (2 - q) = q) ∧ ((2 - q) - 1 = 1 - q) := by
  constructor <;> ring

theorem dual_arg_add (a b a' b' : ℝ) (ha : a ≠ 0) (ha' : a' ≠ 0) :
    (a * b' + a' * b) / (a * a') = b / a + b' / a' := by
  field_simp; ring

theorem cayley_klein_proj (τ a b : ℝ) :
    let re := 1 * 1 + (-τ) * (a * b)
    let im := 1 * b + a * 1
    re = 1 - τ * a * b ∧ im = a + b := by
  constructor <;> ring

theorem deformed_pencil (q τ y : ℝ) (hy : y ≠ 0) (hτ : 1 + τ * y ^ 2 ≠ 0) :
    (1 - q) / (1 + τ * y ^ 2) + q / y - q * τ * y / (1 + τ * y ^ 2) =
      (q + (1 - q) * y) / (y * (1 + τ * y ^ 2)) := by
  field_simp; ring

end Hyperops.Groups.Minkowski

#print axioms Hyperops.Groups.Minkowski.einstein_odds
#print axioms Hyperops.Groups.Minkowski.velocity_of_rank
#print axioms Hyperops.Groups.Minkowski.zero_on_carrier
