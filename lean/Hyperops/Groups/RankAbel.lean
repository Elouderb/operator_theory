/-
# Rank and Abel functions: small exact lemmas

Informal source: `claudes_corner/notes/opgroups2/rank_abel.md` (exploratory note, round 5).

1. **Abel = q · log Koenigs.** With `α = (1-q)/q` and `σ_q x = x e^{α x}`,
   `q log σ_q x = Φ_q x` (`phi_eq_q_log_sigma`).  Hence `Φ_q`-translation is `σ_q`-multiplication
   (`sigma_mul_of_phi_add`): `σ_q` is the Koenigs function of `x ↦ A_q(x,b)` at the boundary fixed
   point `0`, and (`sigma_pow_of_phi_smul`) the Böttcher function of `x ↦ M_q(x,c)` there.
2. **Two ranks never compose to one** (asymptotic-matching step).  If the data at `∞` and at `0` of a
   composite of two translations of ranks `ρ₁, ρ₂` match one translation, then
   `(t₁+t₂)² = (ρ₁t₁+ρ₂t₂)(t₁/ρ₁+t₂/ρ₂)`, which forces `ρ₁ = ρ₂` (`rho_eq_of_matching`).
3. **Boundary selection.** A `1`-periodic function with a limit at `+∞` is constant
   (`periodic_eq_of_tendsto`): the Szekeres/Écalle boundary conditions kill the wobble.
4. **Mixed-rank multiplier.** The generator-derivative ratio `r(x) = Φ_q'(x)/Φ_{q'}'(x)` is strictly
   increasing for `q < q'` (`ratio_strictMono`); this is the step that gives `0 < κ < 1`.
-/
import Mathlib

namespace Hyperops.Groups.RankAbel

open Real Filter

/-- `Φ_q = q · log σ_q`, with `σ_q x = x · exp(α x)`, `α = (1-q)/q`. -/
theorem phi_eq_q_log_sigma {q x : ℝ} (hq : 0 < q) (hx : 0 < x) :
    q * Real.log (x * Real.exp ((1 - q) / q * x)) = (1 - q) * x + q * Real.log x := by
  rw [Real.log_mul hx.ne' (Real.exp_pos _).ne', Real.log_exp]
  field_simp
  ring

/-- If `Φ_q z = Φ_q x + Φ_q b` then `σ_q z = σ_q x · σ_q b` (Koenigs/Schröder form of the
translation `A_q(·,b)`). -/
theorem sigma_mul_of_phi_add {q x b z : ℝ} (hq : 0 < q) (hx : 0 < x) (hb : 0 < b) (hz : 0 < z)
    (h : (1 - q) * z + q * Real.log z = ((1 - q) * x + q * Real.log x) + ((1 - q) * b + q * Real.log b)) :
    z * Real.exp ((1 - q) / q * z) =
      (x * Real.exp ((1 - q) / q * x)) * (b * Real.exp ((1 - q) / q * b)) := by
  have pos : ∀ y : ℝ, 0 < y → 0 < y * Real.exp ((1 - q) / q * y) :=
    fun y hy => mul_pos hy (Real.exp_pos _)
  apply Real.log_injOn_pos (pos z hz) (mul_pos (pos x hx) (pos b hb))
  rw [Real.log_mul (pos x hx).ne' (pos b hb).ne']
  have e : ∀ y : ℝ, 0 < y → Real.log (y * Real.exp ((1 - q) / q * y)) = ((1 - q) * y + q * Real.log y) / q :=
    fun y hy => by
      rw [← phi_eq_q_log_sigma hq hy]; field_simp
  rw [e z hz, e x hx, e b hb, h]
  ring

/-- If `Φ_q z = c Φ_q x` then `σ_q z = (σ_q x)^c` (Böttcher form of `M_q(·,c)` at `0`). -/
theorem sigma_pow_of_phi_smul {q x z c : ℝ} (hq : 0 < q) (hx : 0 < x) (hz : 0 < z)
    (h : (1 - q) * z + q * Real.log z = c * ((1 - q) * x + q * Real.log x)) :
    z * Real.exp ((1 - q) / q * z) = (x * Real.exp ((1 - q) / q * x)) ^ c := by
  have pos : ∀ y : ℝ, 0 < y → 0 < y * Real.exp ((1 - q) / q * y) :=
    fun y hy => mul_pos hy (Real.exp_pos _)
  apply Real.log_injOn_pos (pos z hz) (Real.rpow_pos_of_pos (pos x hx) c)
  rw [Real.log_rpow (pos x hx)]
  have e : ∀ y : ℝ, 0 < y → Real.log (y * Real.exp ((1 - q) / q * y)) = ((1 - q) * y + q * Real.log y) / q :=
    fun y hy => by
      rw [← phi_eq_q_log_sigma hq hy]; field_simp
  rw [e z hz, e x hx, h]
  ring

/-- Cauchy–Schwarz equality step of the composition no-go. -/
theorem rho_eq_of_matching {ρ₁ ρ₂ t₁ t₂ : ℝ} (h₁ : 0 < ρ₁) (h₂ : 0 < ρ₂) (ht : t₁ * t₂ ≠ 0)
    (h : (t₁ + t₂) ^ 2 = (ρ₁ * t₁ + ρ₂ * t₂) * (t₁ / ρ₁ + t₂ / ρ₂)) : ρ₁ = ρ₂ := by
  have key : (ρ₁ * t₁ + ρ₂ * t₂) * (t₁ / ρ₁ + t₂ / ρ₂) - (t₁ + t₂) ^ 2
      = t₁ * t₂ * (ρ₁ - ρ₂) ^ 2 / (ρ₁ * ρ₂) := by
    field_simp
    ring
  rw [← h, sub_self] at key
  have hden : ρ₁ * ρ₂ ≠ 0 := (mul_pos h₁ h₂).ne'
  have h0 : t₁ * t₂ * (ρ₁ - ρ₂) ^ 2 = 0 := by
    rcases div_eq_zero_iff.mp key.symm with h' | h'
    · exact h'
    · exact absurd h' hden
  rcases mul_eq_zero.mp h0 with h' | h'
  · exact absurd h' ht
  · have := (pow_eq_zero_iff two_ne_zero).mp h'
    linarith

/-- A `1`-periodic function with a limit at `+∞` is constant. -/
theorem periodic_eq_of_tendsto {p : ℝ → ℝ} {L : ℝ} (hp : Function.Periodic p 1)
    (hl : Tendsto p atTop (nhds L)) (x : ℝ) : p x = L := by
  have hseq : Tendsto (fun n : ℕ => p (x + n)) atTop (nhds L) :=
    hl.comp (tendsto_atTop_add_const_left _ x tendsto_natCast_atTop_atTop)
  have hconst : (fun n : ℕ => p (x + n)) = fun _ => p x := by
    funext n
    simpa using hp.nat_mul n x
  rw [hconst] at hseq
  exact tendsto_nhds_unique tendsto_const_nhds hseq

/-- For `0 ≤ q < q' ≤ 1` the ratio `((1-q)x+q)/((1-q')x+q')` is strictly increasing on `(0,∞)`. -/
theorem ratio_strictMono {q q' x y : ℝ} (hq : 0 ≤ q) (hqq : q < q') (hq' : q' ≤ 1)
    (hx : 0 < x) (hxy : x < y) :
    ((1 - q) * x + q) / ((1 - q') * x + q') < ((1 - q) * y + q) / ((1 - q') * y + q') := by
  have dx : 0 < (1 - q') * x + q' := by nlinarith
  have dy : 0 < (1 - q') * y + q' := by nlinarith
  rw [div_lt_div_iff₀ dx dy]
  nlinarith [mul_pos (sub_pos.mpr hqq) (sub_pos.mpr hxy)]

end Hyperops.Groups.RankAbel
