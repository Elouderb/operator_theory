/-
# Rank q in quantum mechanics / quantum information: algebraic core lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\qm_general.md`.
Self-contained. `Φ_q(x) = (1−q)x + q log x`, translation field `a_q(x) = 1/Φ_q′(x) = x/((1−q)x+q)`,
crossover `c = q/(1−q)`.

* `harm_eq_MM`        : `a_q(x) = (1+c)·x/(x+c)` (Michaelis–Menten form of the rank-q xp velocity).
* `harm_lt_ceiling`   : `0<q<1`, `0<x` ⇒ `a_q(x) < 1/(1−q) = 1+c` (the energy ceiling of rank-q xp).
* `sierra_threshold`  : `0<q<1` ⇒ (`E(1−q) < 2ℓ` ↔ `E < 2ℓ(1+c)`).
* `bk_endpoint`       : at the BK turning point `X = Eq/(ℓ−E(1−q))`, `EΦ_q(X) − ℓX = Eq(log X − 1)`.
* `one_sub_harm`      : `1 − a_q(x) = q(1−x)/((1−q)x+q)`.
* `lecam_identity`    : `m² − pr = q(1−q)(p−r)² + (2q−1)(p−r)m`, `m = qp+(1−q)r`
                        (the s = 1 quasi-entropy is the Vincze–Le Cam divergence).
* `neg_log_rank_integral` : `0<x` ⇒ `∫_0^1 (1−x)/(x+q(1−x)) dq = −log x`, i.e.
                        `−log x = ∫_0^1 (1 − a_q(x)) dq/q` (Umegaki = rank integral of Le Cam pieces).
* `ssa_gap_product`   : linear-entropy SSA gap of `ρ_AB ⊗ ρ_C` equals `(P_B − P_AB)(1 − P_C)`.
-/
import Mathlib

namespace Hyperops.Groups.QuantumRank

open Real

/-- Rank-q translation field `1/Φ_q′`. -/
noncomputable def aq (q x : ℝ) : ℝ := x / ((1 - q) * x + q)

lemma harm_eq_MM {q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hx : 0 < x) :
    aq q x = (1 + q / (1 - q)) * (x / (x + q / (1 - q))) := by
  have h1 : (1 - q) ≠ 0 := by linarith
  have h2 : (1 - q) * x + q ≠ 0 := by nlinarith
  have h3 : x + q / (1 - q) ≠ 0 := by
    have : 0 < q / (1 - q) := div_pos hq0 (by linarith)
    linarith
  unfold aq
  field_simp
  ring

lemma harm_lt_ceiling {q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hx : 0 < x) :
    aq q x < 1 / (1 - q) := by
  have h1 : 0 < 1 - q := by linarith
  have h2 : 0 < (1 - q) * x + q := by nlinarith
  unfold aq
  rw [div_lt_div_iff₀ h2 h1]
  nlinarith

lemma sierra_threshold {q E ℓ : ℝ} (hq1 : q < 1) :
    E * (1 - q) < 2 * ℓ ↔ E < 2 * ℓ * (1 + q / (1 - q)) := by
  have h1 : 0 < 1 - q := by linarith
  have : 2 * ℓ * (1 + q / (1 - q)) = 2 * ℓ / (1 - q) := by
    field_simp
    ring
  rw [this, lt_div_iff₀ h1]

lemma bk_endpoint {q E ℓ : ℝ} (h : ℓ - E * (1 - q) ≠ 0) :
    let X := E * q / (ℓ - E * (1 - q))
    E * ((1 - q) * X + q * Real.log X) - ℓ * X = E * q * (Real.log X - 1) := by
  intro X
  have hX : (E * (1 - q) - ℓ) * X = - (E * q) := by
    simp only [X]
    field_simp
    ring
  linear_combination hX

lemma one_sub_harm {q x : ℝ} (h : (1 - q) * x + q ≠ 0) :
    1 - aq q x = q * (1 - x) / ((1 - q) * x + q) := by
  unfold aq
  rw [eq_div_iff h, sub_mul, div_mul_cancel₀ _ h]
  ring

lemma lecam_identity (p r q : ℝ) :
    (q * p + (1 - q) * r) ^ 2 - p * r
      = q * (1 - q) * (p - r) ^ 2 + (2 * q - 1) * (p - r) * (q * p + (1 - q) * r) := by
  ring

lemma neg_log_rank_integral {x : ℝ} (hx : 0 < x) :
    ∫ q in (0:ℝ)..1, (1 - x) / (x + q * (1 - x)) = - Real.log x := by
  have hpos : ∀ q ∈ Set.uIcc (0:ℝ) 1, 0 < x + q * (1 - x) := by
    intro q hq
    rw [Set.uIcc_of_le zero_le_one] at hq
    obtain ⟨h0, h1⟩ := hq
    have : x + q * (1 - x) = (1 - q) * x + q * 1 := by ring
    rw [this]
    rcases eq_or_lt_of_le h0 with h | h
    · subst h; simp [hx]
    · nlinarith
  have hderiv : ∀ q ∈ Set.uIcc (0:ℝ) 1,
      HasDerivAt (fun q => Real.log (x + q * (1 - x))) ((1 - x) / (x + q * (1 - x))) q := by
    intro q hq
    have hlin : HasDerivAt (fun q : ℝ => x + q * (1 - x)) (1 - x) q := by
      simpa using ((hasDerivAt_id q).mul_const (1 - x)).const_add x
    exact hlin.log (ne_of_gt (hpos q hq))
  have hcont : ContinuousOn (fun q : ℝ => (1 - x) / (x + q * (1 - x))) (Set.uIcc 0 1) := by
    apply ContinuousOn.div continuousOn_const
    · exact (continuousOn_const.add (continuousOn_id.mul continuousOn_const))
    · intro q hq; exact ne_of_gt (hpos q hq)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv (hcont.intervalIntegrable)]
  simp

lemma ssa_gap_product (PAB PB PC : ℝ) :
    (1 - PAB) + (1 - PB * PC) - (1 - PAB * PC) - (1 - PB) = (PB - PAB) * (1 - PC) := by
  ring

end Hyperops.Groups.QuantumRank

#print axioms Hyperops.Groups.QuantumRank.neg_log_rank_integral
#print axioms Hyperops.Groups.QuantumRank.harm_lt_ceiling
#print axioms Hyperops.Groups.QuantumRank.bk_endpoint
