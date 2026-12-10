/-
# p-adic integrality of the Construction-A formal group: algebraic core

Informal source: `claudes_corner/notes/opgroups2/padic_integrality.md` (exploratory note, round 5).

1. **The Hazewinkel `v₂` condition.** Over `ZMod p`, `μ (1 - μ^p) = 0 ↔ μ = 0 ∨ μ = 1`
   (`v2_condition`). This is the mod-`p` reading of `v₂ = μ(1-μ^p)/p ∈ ℤ_p`, which cuts a unit `μ`
   down to the residue disc `1 + pℤ_p`.
2. **The pole / Tate criterion.** For `λ ∈ ℤ_[p]`, the coefficients `λ^n` of `1/(1+λt)` tend to `0`
   iff `p ∣ λ` (`tate_iff`). With `λ = 1 - μ`, this says that the invariant vector field
   `(1+t)/(1+λt) ∂_t` is rigid-analytic on the closed unit disc iff `μ ∈ 1 + pℤ_p`.
3. **Exponential integrality, closed disc over `ℚ_p`.** `v_p(n!) ≤ n·k` whenever `k ≥ 1`
   (`factorial_val_le`), so `λ^n/n!` is integral when `p ∣ λ`.
4. **The degeneracy rule for any logarithm.** If `L` turns products into sums, the generator
   `Φ x = (1-q) x + q L x` satisfies `Φ a + Φ b = Φ (a b)` whenever `a + b = a b`
   (`degenerate_of_log_hom`). This covers the Iwasawa logarithm, so `2[r]2 = 4` holds verbatim for
   the `p`-adic generator (`two_two_four`).
5. **The valuation recursion of the necessity proof.** With `c = 1/(p-1)`,
   `c - p^n δ = p (c - p^(n-1) δ) - 1` (`aval_step`), and the dominance inequality
   `i (p-1) < p^i - 1` for `i ≥ 2`, `p ≥ 2` (`dominance`).
-/
import Mathlib

namespace Hyperops.Groups.PadicIntegrality

open Filter Topology

/-- Mod `p`, `μ (1 - μ^p)` vanishes only at `μ = 0, 1` (Fermat). -/
theorem v2_condition (p : ℕ) [Fact p.Prime] (μ : ZMod p) :
    μ * (1 - μ ^ p) = 0 ↔ μ = 0 ∨ μ = 1 := by
  rw [ZMod.pow_card, mul_eq_zero, sub_eq_zero]
  constructor
  · rintro (h | h)
    · exact Or.inl h
    · exact Or.inr h.symm
  · rintro (h | h)
    · exact Or.inl h
    · exact Or.inr h.symm

/-- The geometric coefficients `λ^n` tend to `0` in `ℤ_[p]` iff `p ∣ λ`. -/
theorem tate_iff (p : ℕ) [Fact p.Prime] (lam : ℤ_[p]) :
    Tendsto (fun n : ℕ => ‖lam ^ n‖) atTop (𝓝 0) ↔ (p : ℤ_[p]) ∣ lam := by
  rw [← PadicInt.norm_lt_one_iff_dvd]
  simp_rw [norm_pow]
  constructor
  · intro h
    by_contra hge
    push Not at hge
    have h1 : ∀ n : ℕ, (1 : ℝ) ≤ ‖lam‖ ^ n := fun n => one_le_pow₀ hge
    have := ge_of_tendsto' h h1
    linarith
  · intro h
    exact tendsto_pow_atTop_nhds_zero_of_lt_one (norm_nonneg _) h

/-- Legendre bound: `v_p(n!) ≤ n k` for `k ≥ 1`, so `λ^n / n!` is integral when `v_p(λ) ≥ 1`. -/
theorem factorial_val_le (p : ℕ) [Fact p.Prime] (n k : ℕ) (hk : 1 ≤ k) :
    padicValNat p n.factorial ≤ n * k := by
  calc padicValNat p n.factorial ≤ n := padicValNat_factorial_le (p := p) n
    _ = n * 1 := (mul_one n).symm
    _ ≤ n * k := Nat.mul_le_mul_left n hk

/-- The degeneracy rule holds for any logarithm-type map. -/
theorem degenerate_of_log_hom {R : Type*} [CommRing R] (L : R → R)
    (hL : ∀ x y, L (x * y) = L x + L y) (q a b : R) (hab : a + b = a * b) :
    ((1 - q) * a + q * L a) + ((1 - q) * b + q * L b) = (1 - q) * (a * b) + q * L (a * b) := by
  rw [hL, ← hab]; ring

/-- `2[r]2 = 4` at the level of the generator, for any logarithm-type map. -/
theorem two_two_four {R : Type*} [CommRing R] (L : R → R)
    (hL : ∀ x y, L (x * y) = L x + L y) (q : R) :
    2 * ((1 - q) * 2 + q * L 2) = (1 - q) * 4 + q * L 4 := by
  have h4 : L 4 = L 2 + L 2 := by
    rw [← hL]; norm_num
  rw [h4]; ring

/-- One step of the valuation recursion `a_{n+1} = p a_n - 1`, `a_n = c - p^(n-1) δ`. -/
theorem aval_step (p δ : ℝ) (hp : p ≠ 1) (n : ℕ) :
    1 / (p - 1) - p ^ (n + 1) * δ = p * (1 / (p - 1) - p ^ n * δ) - 1 := by
  have h : p - 1 ≠ 0 := sub_ne_zero.mpr hp
  field_simp
  ring

/-- Dominance: `i (p-1) < p^i - 1` for `i ≥ 2`, `p ≥ 2`. -/
theorem dominance (p i : ℕ) (hp : 2 ≤ p) (hi : 2 ≤ i) : i * (p - 1) + 1 < p ^ i := by
  induction i, hi using Nat.le_induction with
  | base =>
    have : (p - 1) + 1 = p := Nat.sub_add_cancel (by omega)
    nlinarith [this]
  | succ m hm ih =>
    have hp1 : (p - 1) + 1 = p := Nat.sub_add_cancel (by omega)
    have : p ^ (m + 1) = p ^ m * p := pow_succ p m
    have hpm : 1 ≤ p ^ m := Nat.one_le_pow _ _ (by omega)
    nlinarith

end Hyperops.Groups.PadicIntegrality

#print axioms Hyperops.Groups.PadicIntegrality.tate_iff
#print axioms Hyperops.Groups.PadicIntegrality.dominance
#print axioms Hyperops.Groups.PadicIntegrality.two_two_four
