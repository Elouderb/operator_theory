/-
# Stolarsky Mean, Reflection Duality, Exact Ψ/Ω-Potential Integrals, and KL s-Sensitivity

Machine-checked formalization of:
1. Stolarsky-mean rank average of the power-mean generator derivative `powerMeanDeriv`,
   the boundary integrals `s = 0` and `s = -1`, exact reflection duality `s ↔ -1 - s`,
   and the exact `q = 1/2` triad `{+1, -1/2, -2}` (simultaneously valid for both
   rational `w = x⁻¹` and elliptic `w = ℘(u)`).
   Sources: `theorems/sqr_geometry_integration.md` (Part II), `theorems/suqab_geometry.md` (Part II).
2. Exact `Ψ`-potential and `Ω`-potential integration theorems for Construction A (`s = 1`),
   including `hasDerivAt_lambertW`, `hasDerivAt_M_right`, `hasDerivAt_A_right`,
   `integral_M_eq_Psi1`, `integral_A_weighted_eq_Psi1`, `integral_M_unit_square_inner`,
   and the 4-corner double `Ω`-potential theorems for Strip 1 and Strip 2.
   Sources: `theorems/sqr_geometry_integration.md` (Parts III, V).
3. Elementary inverse-rank reduction (`q_of_A`, `q_of_M`).
   Source: `theorems/sqr_geometry_integration.md` (Part I).
4. Kullback–Leibler `∂_s F` sensitivity identity (`klBern_nonneg`,
   `hasDerivAt_log_powerMeanDeriv_s`, `hasDerivAt_powerMeanDeriv_s`).
   Source: `theorems/suqrab_master_space.md` (Part IV, Thm. IV.1).
-/
import Hyperops.ConstructionA
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv

namespace Hyperops.Groups.StolarskyPsi

open Real Set MeasureTheory intervalIntegral Filter Topology

/-! ## Part 1: Stolarsky Mean, Reflection Duality & Exact `q = 1/2` Triad -/

/-- The `(s, q)` power-mean generator derivative `F_{s,q}(w) = ((1 - q) + q * w ^ s) ^ (1 / s)`
(for `s ≠ 0`), valid simultaneously for rational `w = x⁻¹` and elliptic `w = ℘(u)`. -/
noncomputable def powerMeanDeriv (s q w : ℝ) : ℝ :=
  ((1 - q) + q * w ^ s) ^ (1 / s)

/-- The Stolarsky (extended logarithmic) mean `E_{s+1, s}(1, w) = (s / (s + 1)) * (w^(s+1) - 1) / (w^s - 1)`. -/
noncomputable def stolarskyMean (s w : ℝ) : ℝ :=
  (s / (s + 1)) * ((w ^ (s + 1) - 1) / (w ^ s - 1))

private lemma rpow_ne_one_of_pos_ne_one {w s : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) (hs : s ≠ 0) :
    w ^ s ≠ 1 := by
  intro h
  have hlog : Real.log (w ^ s) = 0 := by rw [h, Real.log_one]
  rw [Real.log_rpow hw] at hlog
  rcases mul_eq_zero.mp hlog with h0 | h0
  · exact hs h0
  · exact hw1 ((Real.log_eq_zero.mp h0).resolve_left (ne_of_gt hw) |>.resolve_right (by linarith))

private lemma affine_rpow_pos {w s q : ℝ} (hw : 0 < w) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    0 < (1 - q) + q * w ^ s := by
  have hws : 0 < w ^ s := Real.rpow_pos_of_pos hw s
  rcases eq_or_lt_of_le hq0 with rfl | hqpos
  · simp
  · nlinarith

private lemma hasDerivAt_affine_rpow (c q : ℝ) :
    HasDerivAt (fun t : ℝ => (1 - t) + t * c) (c - 1) q := by
  have h1 : HasDerivAt (fun t : ℝ => 1 - t) (-1) q :=
    ((hasDerivAt_id q).const_sub (1 : ℝ)).congr_deriv (by ring)
  have h2 : HasDerivAt (fun t : ℝ => t * c) c q :=
    ((hasDerivAt_id q).mul_const c).congr_deriv (by ring)
  exact (h1.add h2).congr_deriv (by ring)

/-- **Stolarsky-mean rank average (FTC):** For `w > 0`, `w ≠ 1`, `s ≠ 0`, `s ≠ -1`,
`∫ q in 0..1, powerMeanDeriv s q w = stolarskyMean s w`. -/
theorem integral_powerMeanDeriv_eq_stolarsky {s w : ℝ}
    (hw : 0 < w) (hw1 : w ≠ 1) (hs0 : s ≠ 0) (hs1 : s ≠ -1) :
    ∫ q in (0 : ℝ)..1, powerMeanDeriv s q w = stolarskyMean s w := by
  have hs1' : s + 1 ≠ 0 := by intro h; apply hs1; linarith
  have hws_ne : w ^ s - 1 ≠ 0 := sub_ne_zero.mpr (rpow_ne_one_of_pos_ne_one hw hw1 hs0)
  have hpos : ∀ q ∈ Set.uIcc (0 : ℝ) 1, 0 < (1 - q) + q * w ^ s := by
    intro q hq
    rw [Set.uIcc_of_le zero_le_one] at hq
    exact affine_rpow_pos hw hq.1 hq.2
  let c : ℝ := s / ((s + 1) * (w ^ s - 1))
  let F : ℝ → ℝ := fun q => c * ((1 - q) + q * w ^ s) ^ (1 / s + 1)
  have hderiv : ∀ q ∈ Set.uIcc (0 : ℝ) 1, HasDerivAt F (powerMeanDeriv s q w) q := by
    intro q hq
    have hu : 0 < (1 - q) + q * w ^ s := hpos q hq
    have hlin := hasDerivAt_affine_rpow (w ^ s) q
    have hpow := hlin.rpow_const (p := 1 / s + 1) (Or.inl (ne_of_gt hu))
    exact (hpow.const_mul c).congr_deriv (by
      simp only [powerMeanDeriv, c, add_sub_cancel_right]
      field_simp [hs0, hs1', hws_ne]
      ring)
  have hcont : ContinuousOn (fun q => powerMeanDeriv s q w) (Set.uIcc 0 1) := by
    refine ContinuousOn.rpow_const ?_ (fun q hq => Or.inl (ne_of_gt (hpos q hq)))
    exact (continuousOn_const.sub continuousOn_id).add (continuousOn_id.mul continuousOn_const)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  have hpow1 : (w ^ s) ^ (1 / s + 1) = w ^ (s + 1) := by
    rw [← Real.rpow_mul hw.le]
    congr 1
    field_simp [hs0]
    ring
  simp only [F, c, sub_self, zero_add, one_mul, sub_zero, zero_mul, add_zero, Real.one_rpow,
    hpow1, stolarskyMean]
  field_simp [hs1', hws_ne]

/-- Boundary rank integral at `s = 0`: `∫ q in 0..1, w ^ q = (w - 1) / log w` (logarithmic mean). -/
theorem integral_powerMeanDeriv_zero {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    ∫ q in (0 : ℝ)..1, w ^ q = (w - 1) / Real.log w := by
  have hlog : Real.log w ≠ 0 := by
    intro h
    exact hw1 ((Real.log_eq_zero.mp h).resolve_left (ne_of_gt hw) |>.resolve_right (by linarith))
  have hderiv : ∀ q ∈ Set.uIcc (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => w ^ t / Real.log w) (w ^ q) q := by
    intro q _
    have h1 : HasDerivAt (fun t : ℝ => w ^ t) (w ^ q * Real.log w) q :=
      ((hasDerivAt_id q).const_rpow hw).congr_deriv (by simp [mul_comm])
    exact (h1.div_const (Real.log w)).congr_deriv (mul_div_cancel_right₀ _ hlog)
  have hcont : ContinuousOn (fun q : ℝ => w ^ q) (Set.uIcc 0 1) :=
    (Continuous.rpow continuous_const continuous_id (fun _ => Or.inl (ne_of_gt hw))).continuousOn
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  simp only [Real.rpow_one, Real.rpow_zero]
  rw [sub_div]

/-- Boundary rank integral at `s = -1`: `∫ q in 0..1, ((1 - q) + q * w⁻¹)⁻¹ = w * log w / (w - 1)`. -/
theorem integral_powerMeanDeriv_neg_one {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    ∫ q in (0 : ℝ)..1, ((1 - q) + q * w⁻¹)⁻¹ = w * Real.log w / (w - 1) := by
  have hw0 : w ≠ 0 := ne_of_gt hw
  have hw1' : w - 1 ≠ 0 := sub_ne_zero.mpr hw1
  have hwinv_ne : w⁻¹ - 1 ≠ 0 := by
    intro h
    apply hw1
    have : w⁻¹ = 1 := sub_eq_zero.mp h
    simpa using congrArg Inv.inv this
  have hpos : ∀ q ∈ Set.uIcc (0 : ℝ) 1, 0 < (1 - q) + q * w⁻¹ := by
    intro q hq
    rw [Set.uIcc_of_le zero_le_one] at hq
    have h1 : w ^ (-1 : ℝ) = w⁻¹ := Real.rpow_neg_one w
    rw [← h1]
    exact affine_rpow_pos hw hq.1 hq.2
  have hderiv : ∀ q ∈ Set.uIcc (0 : ℝ) 1,
      HasDerivAt (fun t : ℝ => Real.log ((1 - t) + t * w⁻¹) / (w⁻¹ - 1))
        (((1 - q) + q * w⁻¹)⁻¹) q := by
    intro q hq
    have hlin := hasDerivAt_affine_rpow w⁻¹ q
    have hlog := hlin.log (ne_of_gt (hpos q hq))
    exact (hlog.div_const (w⁻¹ - 1)).congr_deriv (by
      have hne : (1 - q) + q * w⁻¹ ≠ 0 := ne_of_gt (hpos q hq)
      field_simp [hwinv_ne, hne])
  have hcont : ContinuousOn (fun q : ℝ => ((1 - q) + q * w⁻¹)⁻¹) (Set.uIcc 0 1) := by
    refine ContinuousOn.inv₀ ?_ (fun q hq => ne_of_gt (hpos q hq))
    exact (continuousOn_const.sub continuousOn_id).add (continuousOn_id.mul continuousOn_const)
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  simp only [sub_self, zero_add, one_mul, sub_zero, zero_mul, add_zero, Real.log_inv,
    Real.log_one, zero_div, sub_zero]
  field_simp [hw0, hw1', hwinv_ne]
  ring

/-- **Exact reflection duality about `s = -1/2`:**
`stolarskyMean s w * stolarskyMean (-1 - s) w = w`. -/
theorem stolarsky_reflection {s w : ℝ}
    (hw : 0 < w) (hw1 : w ≠ 1) (hs0 : s ≠ 0) (hs1 : s ≠ -1) :
    stolarskyMean s w * stolarskyMean (-1 - s) w = w := by
  have hs1' : s + 1 ≠ 0 := by intro h; apply hs1; linarith
  have hws_pos : 0 < w ^ s := Real.rpow_pos_of_pos hw s
  have hws1_pos : 0 < w ^ (s + 1) := Real.rpow_pos_of_pos hw (s + 1)
  have hws_ne : w ^ s - 1 ≠ 0 := sub_ne_zero.mpr (rpow_ne_one_of_pos_ne_one hw hw1 hs0)
  have hws1_ne : w ^ (s + 1) - 1 ≠ 0 := sub_ne_zero.mpr (rpow_ne_one_of_pos_ne_one hw hw1 hs1')
  have h1 : w ^ (-1 - s + 1) = (w ^ s)⁻¹ := by
    have : (-1 : ℝ) - s + 1 = -s := by ring
    rw [this, Real.rpow_neg hw.le]
  have h2 : w ^ (-1 - s) = (w ^ (s + 1))⁻¹ := by
    have : (-1 : ℝ) - s = -(s + 1) := by ring
    rw [this, Real.rpow_neg hw.le]
  have h3 : w ^ (s + 1) = w ^ s * w := by
    rw [Real.rpow_add hw, Real.rpow_one]
  have h4 : (w ^ (s + 1))⁻¹ - 1 ≠ 0 := by
    intro h
    apply hws1_ne
    have : (w ^ (s + 1))⁻¹ = 1 := sub_eq_zero.mp h
    have : w ^ (s + 1) = 1 := by simpa using congrArg Inv.inv this
    linarith
  have h5 : (-1 : ℝ) - s + 1 ≠ 0 := by intro h; apply hs0; linarith
  have h1_sub : 1 - w ^ (s + 1) ≠ 0 := by intro h; apply hws1_ne; linarith
  simp only [stolarskyMean, h1, h2]
  have hws0 : w ^ s ≠ 0 := ne_of_gt hws_pos
  have hws10 : w ^ (s + 1) ≠ 0 := ne_of_gt hws1_pos
  rw [h3] at hws1_ne h4 h1_sub hws10 ⊢
  field_simp [hs0, hs1', h5, hws_ne, hws1_ne, h4, h1_sub, hws0, hws10]
  ring

/-- Boundary reflection duality between `s = 0` and `s = -1`. -/
theorem stolarsky_reflection_zero_neg_one {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    ((w - 1) / Real.log w) * (w * Real.log w / (w - 1)) = w := by
  have hlog : Real.log w ≠ 0 := by
    intro h
    exact hw1 ((Real.log_eq_zero.mp h).resolve_left (ne_of_gt hw) |>.resolve_right (by linarith))
  have hw1' : w - 1 ≠ 0 := sub_ne_zero.mpr hw1
  field_simp [hlog, hw1']

/-- **Triad member `s = +1`:** `stolarskyMean 1 w = (1 + w) / 2 = powerMeanDeriv 1 (1/2) w`. -/
theorem stolarsky_one {w : ℝ} (_hw : 0 < w) (hw1 : w ≠ 1) :
    stolarskyMean 1 w = (1 + w) / 2 := by
  have hw1' : w - 1 ≠ 0 := sub_ne_zero.mpr hw1
  have h2 : w ^ ((1 : ℝ) + 1) = w ^ 2 := by
    rw [show (1 : ℝ) + 1 = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
  simp only [stolarskyMean, h2, Real.rpow_one]
  field_simp [hw1']
  ring

theorem stolarsky_one_eq_powerMeanDeriv {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    stolarskyMean 1 w = powerMeanDeriv 1 (1 / 2) w := by
  rw [stolarsky_one hw hw1]
  simp only [powerMeanDeriv, div_one, Real.rpow_one]
  ring

/-- **Triad member `s = -1/2` (self-dual genus-2 phase-boundary collapse):**
`stolarskyMean (-1/2) w = √w = w ^ (1/2)`. -/
theorem stolarsky_neg_half {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    stolarskyMean (-1 / 2) w = Real.sqrt w := by
  have hsq_pos : 0 < Real.sqrt w := Real.sqrt_pos.mpr hw
  have hsq_ne0 : Real.sqrt w ≠ 0 := ne_of_gt hsq_pos
  have hsq_ne1 : Real.sqrt w ≠ 1 := by
    intro h
    apply hw1
    have := congrArg (fun x => x ^ 2) h
    simpa [Real.sq_sqrt hw.le] using this
  have h1 : w ^ ((-1 : ℝ) / 2 + 1) = Real.sqrt w := by
    rw [show (-1 : ℝ) / 2 + 1 = 1 / 2 by norm_num, ← Real.sqrt_eq_rpow]
  have h2 : w ^ ((-1 : ℝ) / 2) = (Real.sqrt w)⁻¹ := by
    rw [show (-1 : ℝ) / 2 = -(1 / 2 : ℝ) by norm_num, Real.rpow_neg hw.le, ← Real.sqrt_eq_rpow]
  have h3 : (Real.sqrt w)⁻¹ - 1 ≠ 0 := by
    intro h
    apply hsq_ne1
    have : (Real.sqrt w)⁻¹ = 1 := sub_eq_zero.mp h
    simpa using congrArg Inv.inv this
  simp only [stolarskyMean, h1, h2]
  field_simp [hsq_ne0, h3]
  ring

theorem stolarsky_neg_half_eq_rpow {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    stolarskyMean (-1 / 2) w = w ^ (1 / 2 : ℝ) := by
  rw [stolarsky_neg_half hw hw1, Real.sqrt_eq_rpow]

/-- **Triad member `s = -2`:** `stolarskyMean (-2) w = 2 * w / (w + 1) = powerMeanDeriv (-1) (1/2) w`
(exact equality with unit proportionality constant). -/
theorem stolarsky_neg_two {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    stolarskyMean (-2) w = 2 * w / (w + 1) := by
  have hw0 : w ≠ 0 := ne_of_gt hw
  have hwp : w + 1 ≠ 0 := by linarith
  have hw1' : w - 1 ≠ 0 := sub_ne_zero.mpr hw1
  have h1_sub : 1 - w ^ 2 ≠ 0 := by
    intro h
    have : (1 - w) * (1 + w) = 0 := by linarith
    rcases mul_eq_zero.mp this with h' | h'
    · exact hw1' (by linarith)
    · exact hwp (by linarith)
  have h1 : w ^ ((-2 : ℝ) + 1) = w⁻¹ := by
    rw [show (-2 : ℝ) + 1 = -1 by norm_num, Real.rpow_neg_one]
  have h2 : w ^ (-2 : ℝ) = (w ^ 2)⁻¹ := by
    rw [show (-2 : ℝ) = -((2 : ℕ) : ℝ) by norm_num, Real.rpow_neg hw.le, Real.rpow_natCast]
  have h3 : (w ^ 2)⁻¹ - 1 ≠ 0 := by
    intro h
    apply h1_sub
    have : (w ^ 2)⁻¹ = 1 := sub_eq_zero.mp h
    have : w ^ 2 = 1 := by simpa using congrArg Inv.inv this
    linarith
  simp only [stolarskyMean, h1, h2]
  field_simp [hw0, hwp, h3, h1_sub]
  ring

theorem stolarsky_neg_two_eq_powerMeanDeriv {w : ℝ} (hw : 0 < w) (hw1 : w ≠ 1) :
    stolarskyMean (-2) w = powerMeanDeriv (-1) (1 / 2) w := by
  rw [stolarsky_neg_two hw hw1]
  have hw0 : w ≠ 0 := ne_of_gt hw
  have hwp : w + 1 ≠ 0 := by linarith
  simp only [powerMeanDeriv, Real.rpow_neg_one, show (1 : ℝ) / (-1) = -1 by norm_num]
  field_simp [hw0, hwp]
  ring

/-! ## Part 2: Exact `Ψ`-Potential & `Ω`-Potential Integration Theorems for Construction A -/

/-- The Construction A (`s = 1`) first potential `Ψ₁(q, y) = ((1 - q)/2) y² + q y`. -/
noncomputable def Psi1 (q y : ℝ) : ℝ :=
  (1 - q) / 2 * y ^ 2 + q * y

/-- The Construction A (`s = 1`) second potential
`Ω₁(q, y) = ((1 - q)²/6) y³ + (3/4) q(1 - q) y² + q² y`, satisfying `Ω₁' = Ψ₁ · Φ'`. -/
noncomputable def Omega1 (q y : ℝ) : ℝ :=
  (1 - q) ^ 2 / 6 * y ^ 3 + 3 / 4 * q * (1 - q) * y ^ 2 + q ^ 2 * y

/-- `Ψ₁'(q, y) = y · Φ_q'(y) = y · ((1 - q) + q / y)` for `y ≠ 0`. -/
theorem hasDerivAt_Psi1 (q : ℝ) {y : ℝ} (hy : y ≠ 0) :
    HasDerivAt (Psi1 q) (y * ((1 - q) + q / y)) y := by
  have h1 := (hasDerivAt_pow 2 y).const_mul ((1 - q) / 2)
  have h2 := (hasDerivAt_id y).const_mul q
  exact (h1.add h2).congr_deriv (by
    norm_num
    field_simp [hy])

/-- `Ω₁'(q, y) = Ψ₁(q, y) · ((1 - q) + q / y)` for `y ≠ 0`. -/
theorem hasDerivAt_Omega1 (q : ℝ) {y : ℝ} (hy : y ≠ 0) :
    HasDerivAt (Omega1 q) (Psi1 q y * ((1 - q) + q / y)) y := by
  have h1 := (hasDerivAt_pow 3 y).const_mul ((1 - q) ^ 2 / 6)
  have h2 := (hasDerivAt_pow 2 y).const_mul (3 / 4 * q * (1 - q))
  have h3 := (hasDerivAt_id y).const_mul (q ^ 2)
  exact ((h1.add h2).add h3).congr_deriv (by
    simp only [Psi1]
    norm_num
    field_simp [hy]
    ring)

/-- Continuity of `lambertW` at every `z > 0` (direct `ε-δ` from strict monotonicity of `wexp`). -/
theorem continuousAt_lambertW {z : ℝ} (hz : 0 < z) : ContinuousAt lambertW z := by
  rw [Metric.continuousAt_iff]
  intro ε hε
  let y : ℝ := lambertW z
  have hy : 0 < y := lambertW_pos hz
  let y₁ : ℝ := max (y / 2) (y - ε / 2)
  let y₂ : ℝ := y + ε / 2
  have hy₁_pos : 0 < y₁ := lt_of_lt_of_le (half_pos hy) (le_max_left _ _)
  have hy₁_lt : y₁ < y := max_lt (half_lt_self hy) (by linarith)
  have hy_lt₂ : y < y₂ := by dsimp [y₂]; linarith
  have hw1 : wexp y₁ < z := by
    rw [← lambertW_wexp hz.le]
    exact wexp_strictMonoOn (Set.mem_Ici.mpr hy₁_pos.le) (Set.mem_Ici.mpr hy.le) hy₁_lt
  have hw2 : z < wexp y₂ := by
    rw [← lambertW_wexp hz.le]
    exact wexp_strictMonoOn (Set.mem_Ici.mpr hy.le) (Set.mem_Ici.mpr (by dsimp [y₂]; linarith)) hy_lt₂
  refine ⟨min (z - wexp y₁) (wexp y₂ - z), lt_min (by linarith) (by linarith), ?_⟩
  intro x hx
  rw [Real.dist_eq] at hx ⊢
  have h1 : wexp y₁ < x := by
    have := (abs_lt.mp hx).1
    have := min_le_left (z - wexp y₁) (wexp y₂ - z)
    linarith
  have h2 : x < wexp y₂ := by
    have := (abs_lt.mp hx).2
    have := min_le_right (z - wexp y₁) (wexp y₂ - z)
    linarith
  have hx_nonneg : 0 ≤ x := le_trans (wexp_nonneg hy₁_pos.le) h1.le
  have hl1 : y₁ < lambertW x := by
    rw [← lambertW_exp_mul hy₁_pos.le]
    exact lambertW_strictMonoOn (Set.mem_Ici.mpr (wexp_nonneg hy₁_pos.le))
      (Set.mem_Ici.mpr hx_nonneg) h1
  have hl2 : lambertW x < y₂ := by
    have hy₂_nonneg : 0 ≤ y₂ := by dsimp [y₂]; linarith
    rw [← lambertW_exp_mul hy₂_nonneg]
    exact lambertW_strictMonoOn (Set.mem_Ici.mpr hx_nonneg)
      (Set.mem_Ici.mpr (wexp_nonneg hy₂_nonneg)) h2
  have hy₁_ge : y - ε / 2 ≤ y₁ := le_max_right _ _
  rw [abs_lt]
  dsimp [y₂] at hl2
  constructor <;> linarith

/-- Derivative of `lambertW` at any `z > 0`:
`W'(z) = W(z) / (z * (W(z) + 1))`. -/
theorem hasDerivAt_lambertW {z : ℝ} (hz : 0 < z) :
    HasDerivAt lambertW (lambertW z / (z * (lambertW z + 1))) z := by
  have hy : 0 < lambertW z := lambertW_pos hz
  have hgw : HasDerivAt wexp ((lambertW z + 1) * Real.exp (lambertW z)) (lambertW z) :=
    ((hasDerivAt_id (lambertW z)).mul (Real.hasDerivAt_exp (lambertW z))).congr_deriv
      (by simp only [id_eq]; ring)
  have hgw_ne : (lambertW z + 1) * Real.exp (lambertW z) ≠ 0 :=
    mul_ne_zero (by linarith) (Real.exp_ne_zero _)
  have hinv : ∀ᶠ x in 𝓝 z, wexp (lambertW x) = x := by
    filter_upwards [Ioi_mem_nhds hz] with x hx
    exact lambertW_wexp hx.le
  have hraw : HasDerivAt lambertW (((lambertW z + 1) * Real.exp (lambertW z))⁻¹) z :=
    hgw.of_local_left_inverse (continuousAt_lambertW hz) hgw_ne hinv
  exact hraw.congr_deriv (by
    have hspec : lambertW z * Real.exp (lambertW z) = z := lambertW_spec hz.le
    have hne1 : lambertW z + 1 ≠ 0 := by linarith
    have hexp : Real.exp (lambertW z) ≠ 0 := Real.exp_ne_zero _
    have hz0 : z ≠ 0 := ne_of_gt hz
    field_simp [hne1, hexp, hz0]
    linarith [hspec])

/-- Derivative of `b ↦ M q a b`:
`∂_b M_q(a, b) = Φ_q(a) / ((1 - q) + q / M_q(a, b))` for ALL `0 < q < 1`, `a > 0`, `b : ℝ`. -/
theorem hasDerivAt_M_right {q a : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (b : ℝ) :
    HasDerivAt (fun t => M q a t) (Φ q a / ((1 - q) + q / M q a b)) b := by
  have hα : 0 < α q := α_pos hq0 hq1
  let u : ℝ → ℝ := fun t => α q * a ^ t * Real.exp (α q * (a * t))
  have hub : 0 < u b := mul_pos (mul_pos hα (Real.rpow_pos_of_pos ha b)) (Real.exp_pos _)
  have hu : HasDerivAt u (u b * (Real.log a + α q * a)) b := by
    have h1 : HasDerivAt (fun t : ℝ => α q * a ^ t) (α q * (a ^ b * Real.log a)) b :=
      (((hasDerivAt_id b).const_rpow ha).const_mul (α q)).congr_deriv
        (by simp only [id_eq, mul_one]; ring)
    have h2 : HasDerivAt (fun t : ℝ => Real.exp (α q * (a * t)))
        (Real.exp (α q * (a * b)) * (α q * a)) b := by
      have hlin : HasDerivAt (fun t : ℝ => α q * (a * t)) (α q * a) b :=
        (((hasDerivAt_id b).const_mul a).const_mul (α q)).congr_deriv (by ring)
      exact hlin.exp.congr_deriv (by ring)
    exact (h1.mul h2).congr_deriv (by simp only [u]; ring)
  have hW : HasDerivAt (fun t => M q a t)
      ((lambertW (u b) / (u b * (lambertW (u b) + 1))) * (u b * (Real.log a + α q * a)) / α q) b :=
    ((hasDerivAt_lambertW hub).comp b hu).div_const (α q)
  exact hW.congr_deriv (by
    have hMpos : 0 < M q a b := M_pos hq0 hq1 ha
    have hM0 : M q a b ≠ 0 := ne_of_gt hMpos
    have hub0 : u b ≠ 0 := ne_of_gt hub
    have hα0 : α q ≠ 0 := ne_of_gt hα
    have hq0' : q ≠ 0 := ne_of_gt hq0
    have h1mq : 1 - q ≠ 0 := by linarith
    have hlin : (1 - q) * M q a b + q ≠ 0 := by nlinarith
    have hMeq : lambertW (u b) = α q * M q a b := by
      simp only [M, u]
      field_simp [hα0]
    rw [hMeq]
    simp only [Φ, α]
    have hα1 : (1 - q) / q * M q a b + 1 = ((1 - q) * M q a b + q) / q := by
      field_simp [hq0']
    have hd1 : (1 - q) + q / M q a b = ((1 - q) * M q a b + q) / M q a b := by
      field_simp [hM0]
    rw [hα1, hd1]
    field_simp [hM0, h1mq, hlin, hub0, hq0']
    ring)

/-- Derivative of `b ↦ A q a b`:
`∂_b A_q(a, b) = ((1 - q) + q / b) / ((1 - q) + q / A_q(a, b))` for `0 < q < 1`, `a > 0`, `b > 0`. -/
theorem hasDerivAt_A_right {q a b : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    HasDerivAt (fun t => A q a t) (((1 - q) + q / b) / ((1 - q) + q / A q a b)) b := by
  have hα : 0 < α q := α_pos hq0 hq1
  let v : ℝ → ℝ := fun t => α q * (a * t) * Real.exp (α q * (a + t))
  have hvb : 0 < v b := mul_pos (mul_pos hα (mul_pos ha hb)) (Real.exp_pos _)
  have hv : HasDerivAt v (v b * (1 / b + α q)) b := by
    have h1 : HasDerivAt (fun t : ℝ => α q * (a * t)) (α q * a) b :=
      (((hasDerivAt_id b).const_mul a).const_mul (α q)).congr_deriv (by ring)
    have h2 : HasDerivAt (fun t : ℝ => Real.exp (α q * (a + t)))
        (Real.exp (α q * (a + b)) * α q) b := by
      have hlin : HasDerivAt (fun t : ℝ => α q * (a + t)) (α q) b :=
        (((hasDerivAt_id b).const_add a).const_mul (α q)).congr_deriv (by ring)
      exact hlin.exp.congr_deriv (by ring)
    exact (h1.mul h2).congr_deriv (by
      simp only [v]
      have hb0 : b ≠ 0 := ne_of_gt hb
      field_simp [hb0])
  have hW : HasDerivAt (fun t => A q a t)
      ((lambertW (v b) / (v b * (lambertW (v b) + 1))) * (v b * (1 / b + α q)) / α q) b :=
    ((hasDerivAt_lambertW hvb).comp b hv).div_const (α q)
  exact hW.congr_deriv (by
    have hApos : 0 < A q a b := A_pos hq0 hq1 ha hb
    have hA0 : A q a b ≠ 0 := ne_of_gt hApos
    have hb0 : b ≠ 0 := ne_of_gt hb
    have hvb0 : v b ≠ 0 := ne_of_gt hvb
    have hα0 : α q ≠ 0 := ne_of_gt hα
    have hq0' : q ≠ 0 := ne_of_gt hq0
    have h1mq : 1 - q ≠ 0 := by linarith
    have hlin : (1 - q) * A q a b + q ≠ 0 := by nlinarith
    have hAeq : lambertW (v b) = α q * A q a b := by
      simp only [A, v]
      field_simp [hα0]
    rw [hAeq]
    simp only [α]
    have hα1 : (1 - q) / q * A q a b + 1 = ((1 - q) * A q a b + q) / q := by
      field_simp [hq0']
    have hd1 : (1 - q) + q / A q a b = ((1 - q) * A q a b + q) / A q a b := by
      field_simp [hA0]
    rw [hα1, hd1]
    field_simp [hA0, hb0, h1mq, hlin, hvb0, hq0']
    ring)

/-- Derivative of `a ↦ M q a b`:
`∂_a M_q(a, b) = b * ((1 - q) + q / a) / ((1 - q) + q / M_q(a, b))`. -/
theorem hasDerivAt_M_left {q a : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (b : ℝ) :
    HasDerivAt (fun t => M q t b) (b * ((1 - q) + q / a) / ((1 - q) + q / M q a b)) a := by
  have hα : 0 < α q := α_pos hq0 hq1
  let u : ℝ → ℝ := fun t => α q * t ^ b * Real.exp (α q * (t * b))
  have hua : 0 < u a := mul_pos (mul_pos hα (Real.rpow_pos_of_pos ha b)) (Real.exp_pos _)
  have hu : HasDerivAt u (u a * (b * (1 / a + α q))) a := by
    have h1 : HasDerivAt (fun t : ℝ => α q * t ^ b) (α q * (b * a ^ (b - 1))) a :=
      (((hasDerivAt_id a).rpow_const (p := b) (Or.inl (ne_of_gt ha))).const_mul (α q)).congr_deriv
        (by simp)
    have h2 : HasDerivAt (fun t : ℝ => Real.exp (α q * (t * b)))
        (Real.exp (α q * (a * b)) * (α q * b)) a := by
      have hlin : HasDerivAt (fun t : ℝ => α q * (t * b)) (α q * b) a :=
        (((hasDerivAt_id a).mul_const b).const_mul (α q)).congr_deriv (by ring)
      exact hlin.exp.congr_deriv (by ring)
    exact (h1.mul h2).congr_deriv (by
      simp only [u]
      have ha0 : a ≠ 0 := ne_of_gt ha
      have hpow : a ^ (b - 1) = a ^ b / a := by
        rw [Real.rpow_sub ha, Real.rpow_one]
      rw [hpow]
      field_simp [ha0])
  have hW : HasDerivAt (fun t => M q t b)
      ((lambertW (u a) / (u a * (lambertW (u a) + 1))) * (u a * (b * (1 / a + α q))) / α q) a :=
    ((hasDerivAt_lambertW hua).comp a hu).div_const (α q)
  exact hW.congr_deriv (by
    have hMpos : 0 < M q a b := M_pos hq0 hq1 ha
    have hM0 : M q a b ≠ 0 := ne_of_gt hMpos
    have ha0 : a ≠ 0 := ne_of_gt ha
    have hua0 : u a ≠ 0 := ne_of_gt hua
    have hα0 : α q ≠ 0 := ne_of_gt hα
    have hq0' : q ≠ 0 := ne_of_gt hq0
    have h1mq : 1 - q ≠ 0 := by linarith
    have hlin : (1 - q) * M q a b + q ≠ 0 := by nlinarith
    have hMeq : lambertW (u a) = α q * M q a b := by
      simp only [M, u]
      field_simp [hα0]
    rw [hMeq]
    simp only [α]
    have hα1 : (1 - q) / q * M q a b + 1 = ((1 - q) * M q a b + q) / q := by
      field_simp [hq0']
    have hd1 : (1 - q) + q / M q a b = ((1 - q) * M q a b + q) / M q a b := by
      field_simp [hM0]
    rw [hα1, hd1]
    field_simp [hM0, ha0, h1mq, hlin, hua0, hq0']
    ring)

/-- **Flagship `Ψ`-Potential FTC Theorem for Strip 2 (`M_q`):**
For `0 < q < 1`, `a > 0`, `Φ q a ≠ 0`, and any `b₁ b₂ : ℝ`,
`∫ b in b₁..b₂, M q a b = (Psi1 q (M q a b₂) - Psi1 q (M q a b₁)) / Φ q a`. -/
theorem integral_M_eq_Psi1 {q a : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a)
    (hΦ : Φ q a ≠ 0) (b₁ b₂ : ℝ) :
    ∫ b in b₁..b₂, M q a b = (Psi1 q (M q a b₂) - Psi1 q (M q a b₁)) / Φ q a := by
  have hderiv : ∀ b ∈ Set.uIcc b₁ b₂,
      HasDerivAt (fun t => Psi1 q (M q a t) / Φ q a) (M q a b) b := by
    intro b _
    have hMpos : 0 < M q a b := M_pos hq0 hq1 ha
    have hcomp := (hasDerivAt_Psi1 q (ne_of_gt hMpos)).comp b (hasDerivAt_M_right hq0 hq1 ha b)
    exact (hcomp.div_const (Φ q a)).congr_deriv (by
      have hdenom : (1 - q) + q / M q a b ≠ 0 := ne_of_gt (by positivity)
      calc M q a b * (1 - q + q / M q a b) * (Φ q a / (1 - q + q / M q a b)) / Φ q a
          = M q a b * ((1 - q + q / M q a b) / (1 - q + q / M q a b)) * (Φ q a / Φ q a) := by ring
        _ = M q a b := by rw [div_self hdenom, div_self hΦ]; ring)
  have hcont : ContinuousOn (fun b => M q a b) (Set.uIcc b₁ b₂) := fun b _ =>
    (hasDerivAt_M_right hq0 hq1 ha b).continuousAt.continuousWithinAt
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable, sub_div]

/-- Weighted form of `integral_M_eq_Psi1` valid even when `Φ q a = 0`. -/
theorem integral_M_mul_Φ_eq_Psi1 {q a : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (b₁ b₂ : ℝ) :
    (∫ b in b₁..b₂, M q a b) * Φ q a = Psi1 q (M q a b₂) - Psi1 q (M q a b₁) := by
  by_cases hΦ : Φ q a = 0
  · have hMconst : ∀ b : ℝ, M q a b = e q := fun b =>
      Φ_injOn q hq0.le hq1.le (Set.mem_Ioi.mpr (M_pos hq0 hq1 ha))
        (Set.mem_Ioi.mpr (e_pos hq0 hq1)) (by rw [Φ_M hq0 hq1 ha, Φ_e hq0 hq1, hΦ, mul_zero])
    rw [hΦ, mul_zero, hMconst b₂, hMconst b₁, sub_self]
  · rw [integral_M_eq_Psi1 hq0 hq1 ha hΦ b₁ b₂, div_mul_cancel₀ _ hΦ]

/-- **Weighted `Ψ`-Potential FTC Theorem for Strip 1 (`A_q`):**
For `0 < q < 1`, `a > 0`, `b₁ > 0`, `b₂ > 0`,
`∫ b in b₁..b₂, A q a b * ((1 - q) + q / b) = Psi1 q (A q a b₂) - Psi1 q (A q a b₁)`. -/
theorem integral_A_weighted_eq_Psi1 {q a b₁ b₂ : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb₁ : 0 < b₁) (hb₂ : 0 < b₂) :
    ∫ b in b₁..b₂, A q a b * ((1 - q) + q / b) = Psi1 q (A q a b₂) - Psi1 q (A q a b₁) := by
  have hbpos : ∀ b ∈ Set.uIcc b₁ b₂, 0 < b := by
    intro b hb
    exact lt_of_lt_of_le (lt_min hb₁ hb₂) hb.1
  have hderiv : ∀ b ∈ Set.uIcc b₁ b₂,
      HasDerivAt (fun t => Psi1 q (A q a t)) (A q a b * ((1 - q) + q / b)) b := by
    intro b hb
    have hb0 : 0 < b := hbpos b hb
    have hApos : 0 < A q a b := A_pos hq0 hq1 ha hb0
    have hcomp := (hasDerivAt_Psi1 q (ne_of_gt hApos)).comp b (hasDerivAt_A_right hq0 hq1 ha hb0)
    exact hcomp.congr_deriv (by
      have hdenom : (1 - q) + q / A q a b ≠ 0 := ne_of_gt (by positivity)
      calc A q a b * (1 - q + q / A q a b) * ((1 - q + q / b) / (1 - q + q / A q a b))
          = A q a b * (1 - q + q / b) * ((1 - q + q / A q a b) / (1 - q + q / A q a b)) := by ring
        _ = A q a b * (1 - q + q / b) := by rw [div_self hdenom, mul_one])
  have hcont : ContinuousOn (fun b => A q a b * ((1 - q) + q / b)) (Set.uIcc b₁ b₂) := by
    refine ContinuousOn.mul (fun b hb =>
      (hasDerivAt_A_right hq0 hq1 ha (hbpos b hb)).continuousAt.continuousWithinAt) ?_
    exact continuousOn_const.add
      (continuousOn_const.div continuousOn_id (fun b hb => ne_of_gt (hbpos b hb)))
  exact intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable

/-- `M q a 0 = e q` for `0 < q < 1` and `a > 0`. -/
theorem M_zero {q a : ℝ} (_hq0 : 0 < q) (_hq1 : q < 1) (_ha : 0 < a) : M q a 0 = e q := by
  simp only [M, e, Real.rpow_zero, mul_zero, Real.exp_zero, mul_one]

/-- **Unit-square inner Strip-2 integral:**
`∫ b in 0..1, M q a b = ((1 - q) / 2 * (a ^ 2 - e q ^ 2) + q * (a - e q)) / Φ q a`. -/
theorem integral_M_unit_square_inner {q a : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a)
    (hΦ : Φ q a ≠ 0) :
    ∫ b in (0 : ℝ)..1, M q a b =
      ((1 - q) / 2 * (a ^ 2 - e q ^ 2) + q * (a - e q)) / Φ q a := by
  rw [integral_M_eq_Psi1 hq0 hq1 ha hΦ 0 1, M_one hq0 hq1 ha, M_zero hq0 hq1 ha]
  simp only [Psi1]
  congr 1
  ring

/-- **4-Corner Double `Ω`-Potential Theorem for Strip 1 (`A_q`):**
`∫ a in a₁..a₂, (∫ b in b₁..b₂, A q a b * Φ'(b)) * Φ'(a)`
`= Ω₁(A(a₂,b₂)) - Ω₁(A(a₂,b₁)) - Ω₁(A(a₁,b₂)) + Ω₁(A(a₁,b₁))`. -/
theorem integral_A_double_eq_Omega1 {q a₁ a₂ b₁ b₂ : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (ha₁ : 0 < a₁) (ha₂ : 0 < a₂) (hb₁ : 0 < b₁) (hb₂ : 0 < b₂) :
    ∫ a in a₁..a₂, (∫ b in b₁..b₂, A q a b * ((1 - q) + q / b)) * ((1 - q) + q / a) =
      Omega1 q (A q a₂ b₂) - Omega1 q (A q a₂ b₁) -
        Omega1 q (A q a₁ b₂) + Omega1 q (A q a₁ b₁) := by
  have hapos : ∀ a ∈ Set.uIcc a₁ a₂, 0 < a := fun a ha => lt_of_lt_of_le (lt_min ha₁ ha₂) ha.1
  have hinner : ∀ a ∈ Set.uIcc a₁ a₂,
      (∫ b in b₁..b₂, A q a b * ((1 - q) + q / b)) * ((1 - q) + q / a) =
        (Psi1 q (A q a b₂) - Psi1 q (A q a b₁)) * ((1 - q) + q / a) := fun a ha => by
    rw [integral_A_weighted_eq_Psi1 hq0 hq1 (hapos a ha) hb₁ hb₂]
  rw [intervalIntegral.integral_congr hinner]
  have hderiv_one : ∀ (b : ℝ), 0 < b → ∀ a ∈ Set.uIcc a₁ a₂,
      HasDerivAt (fun t => Omega1 q (A q t b)) (Psi1 q (A q a b) * ((1 - q) + q / a)) a := by
    intro b hb a ha
    have ha0 := hapos a ha
    have hApos := A_pos hq0 hq1 ha0 hb
    have hA_left : HasDerivAt (fun t => A q t b)
        (((1 - q) + q / a) / ((1 - q) + q / A q a b)) a := by
      have h := hasDerivAt_A_right hq0 hq1 hb ha0
      simpa only [A_comm q b] using h
    have hcomp := (hasDerivAt_Omega1 q (ne_of_gt hApos)).comp a hA_left
    exact hcomp.congr_deriv (by
      have hdenom : (1 - q) + q / A q a b ≠ 0 := ne_of_gt (by positivity)
      calc Psi1 q (A q a b) * (1 - q + q / A q a b) * ((1 - q + q / a) / (1 - q + q / A q a b))
          = Psi1 q (A q a b) * (1 - q + q / a) *
              ((1 - q + q / A q a b) / (1 - q + q / A q a b)) := by ring
        _ = Psi1 q (A q a b) * (1 - q + q / a) := by rw [div_self hdenom, mul_one])
  have hderiv : ∀ a ∈ Set.uIcc a₁ a₂,
      HasDerivAt (fun t => Omega1 q (A q t b₂) - Omega1 q (A q t b₁))
        ((Psi1 q (A q a b₂) - Psi1 q (A q a b₁)) * ((1 - q) + q / a)) a := fun a ha =>
    ((hderiv_one b₂ hb₂ a ha).sub (hderiv_one b₁ hb₁ a ha)).congr_deriv (by ring)
  have hcont_A : ∀ (b : ℝ), 0 < b → ContinuousOn (fun a => A q a b) (Set.uIcc a₁ a₂) := by
    intro b hb a ha
    have h := (hasDerivAt_A_right hq0 hq1 hb (hapos a ha)).continuousAt.continuousWithinAt
      (s := Set.uIcc a₁ a₂)
    simpa only [A_comm q b] using h
  have hcont_Psi : Continuous (Psi1 q) := by unfold Psi1; fun_prop
  have hcont : ContinuousOn (fun a => (Psi1 q (A q a b₂) - Psi1 q (A q a b₁)) * ((1 - q) + q / a))
      (Set.uIcc a₁ a₂) := by
    refine ContinuousOn.mul
      ((hcont_Psi.comp_continuousOn (hcont_A b₂ hb₂)).sub
        (hcont_Psi.comp_continuousOn (hcont_A b₁ hb₁))) ?_
    exact continuousOn_const.add
      (continuousOn_const.div continuousOn_id (fun a ha => ne_of_gt (hapos a ha)))
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  ring

/-- **4-Corner Double `Ω`-Potential Theorem for Strip 2 (`M_q`):**
`∫ a in a₁..a₂, (∫ b in b₁..b₂, M q a b) * (Φ q a * ((1 - q) + q / a))`
`= (Ω₁(M(a₂,b₂)) - Ω₁(M(a₁,b₂))) / b₂ - (Ω₁(M(a₂,b₁)) - Ω₁(M(a₁,b₁))) / b₁`. -/
theorem integral_M_double_eq_Omega1 {q a₁ a₂ b₁ b₂ : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (ha₁ : 0 < a₁) (ha₂ : 0 < a₂) (hb₁ : b₁ ≠ 0) (hb₂ : b₂ ≠ 0) :
    ∫ a in a₁..a₂, (∫ b in b₁..b₂, M q a b) * (Φ q a * ((1 - q) + q / a)) =
      (Omega1 q (M q a₂ b₂) - Omega1 q (M q a₁ b₂)) / b₂ -
        (Omega1 q (M q a₂ b₁) - Omega1 q (M q a₁ b₁)) / b₁ := by
  have hapos : ∀ a ∈ Set.uIcc a₁ a₂, 0 < a := fun a ha => lt_of_lt_of_le (lt_min ha₁ ha₂) ha.1
  have hinner : ∀ a ∈ Set.uIcc a₁ a₂,
      (∫ b in b₁..b₂, M q a b) * (Φ q a * ((1 - q) + q / a)) =
        (Psi1 q (M q a b₂) - Psi1 q (M q a b₁)) * ((1 - q) + q / a) := by
    intro a ha
    rw [← mul_assoc, integral_M_mul_Φ_eq_Psi1 hq0 hq1 (hapos a ha) b₁ b₂]
  rw [intervalIntegral.integral_congr hinner]
  have hderiv_one : ∀ (b : ℝ), b ≠ 0 → ∀ a ∈ Set.uIcc a₁ a₂,
      HasDerivAt (fun t => Omega1 q (M q t b) / b) (Psi1 q (M q a b) * ((1 - q) + q / a)) a := by
    intro b hb a ha
    have ha0 := hapos a ha
    have hMpos : 0 < M q a b := M_pos hq0 hq1 ha0
    have hcomp := (hasDerivAt_Omega1 q (ne_of_gt hMpos)).comp a (hasDerivAt_M_left hq0 hq1 ha0 b)
    exact (hcomp.div_const b).congr_deriv (by
      have hdenom : (1 - q) + q / M q a b ≠ 0 := ne_of_gt (by positivity)
      calc Psi1 q (M q a b) * (1 - q + q / M q a b) *
              (b * (1 - q + q / a) / (1 - q + q / M q a b)) / b
          = Psi1 q (M q a b) * (1 - q + q / a) *
              ((1 - q + q / M q a b) / (1 - q + q / M q a b)) * (b / b) := by ring
        _ = Psi1 q (M q a b) * (1 - q + q / a) := by rw [div_self hdenom, div_self hb]; ring)
  have hderiv : ∀ a ∈ Set.uIcc a₁ a₂,
      HasDerivAt (fun t => Omega1 q (M q t b₂) / b₂ - Omega1 q (M q t b₁) / b₁)
        ((Psi1 q (M q a b₂) - Psi1 q (M q a b₁)) * ((1 - q) + q / a)) a := fun a ha =>
    ((hderiv_one b₂ hb₂ a ha).sub (hderiv_one b₁ hb₁ a ha)).congr_deriv (by ring)
  have hcont_M : ∀ (b : ℝ), ContinuousOn (fun a => M q a b) (Set.uIcc a₁ a₂) := fun b a ha =>
    (hasDerivAt_M_left hq0 hq1 (hapos a ha) b).continuousAt.continuousWithinAt
  have hcont_Psi : Continuous (Psi1 q) := by unfold Psi1; fun_prop
  have hcont : ContinuousOn (fun a => (Psi1 q (M q a b₂) - Psi1 q (M q a b₁)) * ((1 - q) + q / a))
      (Set.uIcc a₁ a₂) := by
    refine ContinuousOn.mul
      ((hcont_Psi.comp_continuousOn (hcont_M b₂)).sub
        (hcont_Psi.comp_continuousOn (hcont_M b₁))) ?_
    exact continuousOn_const.add
      (continuousOn_const.div continuousOn_id (fun a ha => ne_of_gt (hapos a ha)))
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  ring

/-! ## Part 3: Elementary Inverse-Rank Reduction (`q_of_A`, `q_of_M`) -/

/-- **Elementary inverse-rank reduction for Strip 1 (`A_q`):**
Off `a + b = a * b`, `q` is recovered purely elementarily from `y = A q a b` without Lambert `W`. -/
theorem q_of_A {q a b : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b)
    (hne : a + b ≠ a * b) :
    let y := A q a b
    q = (y - (a + b)) / ((y - (a + b)) - Real.log (y / (a * b))) := by
  intro y
  have hy : 0 < y := A_pos hq0 hq1 ha hb
  have hab : 0 < a * b := mul_pos ha hb
  have hΦ : Φ q y = Φ q a + Φ q b := Φ_A hq0 hq1 ha hb
  have hlog : Real.log (y / (a * b)) = Real.log y - (Real.log a + Real.log b) := by
    rw [Real.log_div (ne_of_gt hy) (ne_of_gt hab), Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
  have hlin : (1 - q) * (y - (a + b)) + q * Real.log (y / (a * b)) = 0 := by
    simp only [Φ] at hΦ
    rw [hlog]
    linarith
  have hdenom : (y - (a + b)) - Real.log (y / (a * b)) ≠ 0 := by
    intro h0
    have hy_sum : y = a + b := by
      have : y - (a + b) = q * ((y - (a + b)) - Real.log (y / (a * b))) := by linarith
      rw [h0, mul_zero] at this
      linarith
    have hlog0 : Real.log (y / (a * b)) = 0 := by linarith
    have hdiv1 : y / (a * b) = 1 :=
      ((Real.log_eq_zero.mp hlog0).resolve_left (ne_of_gt (div_pos hy hab))).resolve_right
        (by linarith [div_pos hy hab])
    have hy_prod : y = a * b := by
      rwa [div_eq_one_iff_eq (ne_of_gt hab)] at hdiv1
    exact hne (hy_sum.symm.trans hy_prod)
  rw [eq_div_iff hdenom]
  linarith

/-- **Elementary inverse-rank reduction for Strip 2 (`M_q`):**
Off `a ^ b = a * b`, `q` is recovered purely elementarily from `y = M q a b` without Lambert `W`. -/
theorem q_of_M {q a b : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hne : a ^ b ≠ a * b) :
    let y := M q a b
    q = (y - a * b) / ((y - a * b) - Real.log (y / (a ^ b))) := by
  intro y
  have hy : 0 < y := M_pos hq0 hq1 ha
  have hab : 0 < a ^ b := Real.rpow_pos_of_pos ha b
  have hΦ : Φ q y = b * Φ q a := Φ_M hq0 hq1 ha
  have hlog : Real.log (y / (a ^ b)) = Real.log y - b * Real.log a := by
    rw [Real.log_div (ne_of_gt hy) (ne_of_gt hab), Real.log_rpow ha]
  have hlin : (1 - q) * (y - a * b) + q * Real.log (y / (a ^ b)) = 0 := by
    simp only [Φ] at hΦ
    rw [hlog]
    linarith
  have hdenom : (y - a * b) - Real.log (y / (a ^ b)) ≠ 0 := by
    intro h0
    have hy_prod : y = a * b := by
      have : y - a * b = q * ((y - a * b) - Real.log (y / (a ^ b))) := by linarith
      rw [h0, mul_zero] at this
      linarith
    have hlog0 : Real.log (y / (a ^ b)) = 0 := by linarith
    have hdiv1 : y / (a ^ b) = 1 :=
      ((Real.log_eq_zero.mp hlog0).resolve_left (ne_of_gt (div_pos hy hab))).resolve_right
        (by linarith [div_pos hy hab])
    have hy_pow : y = a ^ b := by
      rwa [div_eq_one_iff_eq (ne_of_gt hab)] at hdiv1
    exact hne (hy_pow.symm.trans hy_prod)
  rw [eq_div_iff hdenom]
  linarith

/-! ## Part 4: Kullback–Leibler Divergence `∂_s F` Identity -/

/-- Bernoulli Kullback–Leibler divergence `D_KL(Bern(p) || Bern(q))`. -/
noncomputable def klBern (p q : ℝ) : ℝ :=
  p * Real.log (p / q) + (1 - p) * Real.log ((1 - p) / (1 - q))

/-- **Gibbs' inequality for Bernoulli KL-divergence:** `klBern p q ≥ 0` on `(0, 1)²`. -/
theorem klBern_nonneg {p q : ℝ} (hp0 : 0 < p) (hp1 : p < 1) (hq0 : 0 < q) (hq1 : q < 1) :
    0 ≤ klBern p q := by
  have hp1' : 0 < 1 - p := by linarith
  have hq1' : 0 < 1 - q := by linarith
  have h1 : Real.log (q / p) ≤ q / p - 1 := Real.log_le_sub_one_of_pos (div_pos hq0 hp0)
  have h2 : Real.log ((1 - q) / (1 - p)) ≤ (1 - q) / (1 - p) - 1 :=
    Real.log_le_sub_one_of_pos (div_pos hq1' hp1')
  have h1' : -Real.log (p / q) = Real.log (q / p) := by
    rw [Real.log_div (ne_of_gt hp0) (ne_of_gt hq0), Real.log_div (ne_of_gt hq0) (ne_of_gt hp0)]
    ring
  have h2' : -Real.log ((1 - p) / (1 - q)) = Real.log ((1 - q) / (1 - p)) := by
    rw [Real.log_div (ne_of_gt hp1') (ne_of_gt hq1'), Real.log_div (ne_of_gt hq1') (ne_of_gt hp1')]
    ring
  have hm1 : p * (1 - q / p) ≤ p * Real.log (p / q) :=
    mul_le_mul_of_nonneg_left (by linarith) hp0.le
  have hm2 : (1 - p) * (1 - (1 - q) / (1 - p)) ≤ (1 - p) * Real.log ((1 - p) / (1 - q)) :=
    mul_le_mul_of_nonneg_left (by linarith) hp1'.le
  have ha1 : p * (1 - q / p) = p - q := by field_simp [ne_of_gt hp0]
  have ha2 : (1 - p) * (1 - (1 - q) / (1 - p)) = q - p := by
    field_simp [ne_of_gt hp1']
    ring
  unfold klBern
  linarith

/-- **Kullback–Leibler `∂_s log F` identity:**
For `0 < q < 1`, `w > 0`, `s ≠ 0`, with tilted Bernoulli parameter `p = q * w ^ s / ((1 - q) + q * w ^ s)`,
`∂_s log (powerMeanDeriv s q w) = klBern p q / s ^ 2`. -/
theorem hasDerivAt_log_powerMeanDeriv_s {q w s : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (hw : 0 < w) (hs : s ≠ 0) :
    let p := q * w ^ s / ((1 - q) + q * w ^ s)
    HasDerivAt (fun t => Real.log (powerMeanDeriv t q w)) (klBern p q / s ^ 2) s := by
  intro p
  let Z : ℝ → ℝ := fun t => (1 - q) + q * w ^ t
  have hZpos : ∀ t : ℝ, 0 < Z t := fun t => affine_rpow_pos hw hq0.le hq1.le
  have heq : (fun t => Real.log (powerMeanDeriv t q w)) = (fun t => t⁻¹ * Real.log (Z t)) := by
    funext t
    simp only [powerMeanDeriv, Z, one_div]
    exact Real.log_rpow (hZpos t) t⁻¹
  rw [heq]
  have hZderiv : HasDerivAt Z (q * (w ^ s * Real.log w)) s := by
    have hpow : HasDerivAt (fun t : ℝ => w ^ t) (w ^ s * Real.log w) s :=
      ((hasDerivAt_id s).const_rpow hw).congr_deriv (by simp [mul_comm])
    exact ((hpow.const_mul q).const_add (1 - q)).congr_deriv (by ring)
  have hlogZ : HasDerivAt (fun t => Real.log (Z t)) (q * (w ^ s * Real.log w) / Z s) s :=
    hZderiv.log (ne_of_gt (hZpos s))
  have hprod := (hasDerivAt_inv hs).mul hlogZ
  exact hprod.congr_deriv (by
    have hZ0 : Z s ≠ 0 := ne_of_gt (hZpos s)
    have hq0' : q ≠ 0 := ne_of_gt hq0
    have hq1' : 1 - q ≠ 0 := by linarith
    have hws : 0 < w ^ s := Real.rpow_pos_of_pos hw s
    have hp_div_q : p / q = w ^ s / Z s := by
      simp only [p, Z] at hZ0 ⊢
      field_simp [hq0', hZ0]
    have h1mp : 1 - p = (1 - q) / Z s := by
      simp only [p, Z] at hZ0 ⊢
      field_simp [hZ0]
      ring
    have h1mp_div : (1 - p) / (1 - q) = 1 / Z s := by
      rw [h1mp]
      field_simp [hq1', hZ0]
    have hkl : klBern p q = p * (s * Real.log w) - Real.log (Z s) := by
      simp only [klBern]
      rw [hp_div_q, h1mp_div, Real.log_div (ne_of_gt hws) hZ0, Real.log_rpow hw,
        Real.log_div one_ne_zero hZ0, Real.log_one]
      ring
    rw [hkl]
    simp only [p, Z] at hZ0 ⊢
    field_simp [hs, hZ0]
    ring)

/-- **Kullback–Leibler `∂_s F` identity (unlogged form):**
`∂_s F_{s,q}(w) = (F_{s,q}(w) / s ^ 2) * D_KL(Bern(p) || Bern(q))`. -/
theorem hasDerivAt_powerMeanDeriv_s {q w s : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (hw : 0 < w) (hs : s ≠ 0) :
    let p := q * w ^ s / ((1 - q) + q * w ^ s)
    HasDerivAt (fun t => powerMeanDeriv t q w)
      (powerMeanDeriv s q w * (klBern p q / s ^ 2)) s := by
  intro p
  have hpos : ∀ t : ℝ, 0 < powerMeanDeriv t q w := fun t =>
    Real.rpow_pos_of_pos (affine_rpow_pos hw hq0.le hq1.le) (1 / t)
  have heq : (fun t => powerMeanDeriv t q w) =
      (fun t => Real.exp (Real.log (powerMeanDeriv t q w))) := by
    funext t
    exact (Real.exp_log (hpos t)).symm
  rw [heq]
  have hcomp := (hasDerivAt_log_powerMeanDeriv_s hq0 hq1 hw hs).exp
  simpa only [Real.exp_log (hpos s)] using hcomp

/-- Non-negativity of the `s`-sensitivity `∂_s F_{s,q}(w) ≥ 0`. -/
theorem powerMeanDeriv_s_deriv_nonneg {q w s : ℝ}
    (hq0 : 0 < q) (hq1 : q < 1) (hw : 0 < w) :
    let p := q * w ^ s / ((1 - q) + q * w ^ s)
    0 ≤ powerMeanDeriv s q w * (klBern p q / s ^ 2) := by
  intro p
  have hZ : 0 < (1 - q) + q * w ^ s := affine_rpow_pos hw hq0.le hq1.le
  have hws : 0 < w ^ s := Real.rpow_pos_of_pos hw s
  have hp0 : 0 < p := div_pos (mul_pos hq0 hws) hZ
  have hp1 : p < 1 := by
    simp only [p]
    rw [div_lt_one hZ]
    linarith
  have hF : 0 ≤ powerMeanDeriv s q w := (Real.rpow_pos_of_pos hZ (1 / s)).le
  exact mul_nonneg hF (div_nonneg (klBern_nonneg hp0 hp1 hq0 hq1) (sq_nonneg s))

end Hyperops.Groups.StolarskyPsi

#print axioms Hyperops.Groups.StolarskyPsi.integral_powerMeanDeriv_eq_stolarsky
#print axioms Hyperops.Groups.StolarskyPsi.integral_powerMeanDeriv_zero
#print axioms Hyperops.Groups.StolarskyPsi.integral_powerMeanDeriv_neg_one
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_reflection
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_reflection_zero_neg_one
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_one
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_one_eq_powerMeanDeriv
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_neg_half
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_neg_half_eq_rpow
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_neg_two
#print axioms Hyperops.Groups.StolarskyPsi.stolarsky_neg_two_eq_powerMeanDeriv
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_Psi1
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_Omega1
#print axioms Hyperops.Groups.StolarskyPsi.continuousAt_lambertW
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_lambertW
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_M_right
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_A_right
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_M_left
#print axioms Hyperops.Groups.StolarskyPsi.integral_M_eq_Psi1
#print axioms Hyperops.Groups.StolarskyPsi.integral_M_mul_Φ_eq_Psi1
#print axioms Hyperops.Groups.StolarskyPsi.integral_A_weighted_eq_Psi1
#print axioms Hyperops.Groups.StolarskyPsi.M_zero
#print axioms Hyperops.Groups.StolarskyPsi.integral_M_unit_square_inner
#print axioms Hyperops.Groups.StolarskyPsi.integral_A_double_eq_Omega1
#print axioms Hyperops.Groups.StolarskyPsi.integral_M_double_eq_Omega1
#print axioms Hyperops.Groups.StolarskyPsi.q_of_A
#print axioms Hyperops.Groups.StolarskyPsi.q_of_M
#print axioms Hyperops.Groups.StolarskyPsi.klBern_nonneg
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_log_powerMeanDeriv_s
#print axioms Hyperops.Groups.StolarskyPsi.hasDerivAt_powerMeanDeriv_s
#print axioms Hyperops.Groups.StolarskyPsi.powerMeanDeriv_s_deriv_nonneg
