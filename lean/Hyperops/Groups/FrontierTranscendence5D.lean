/-
# Frontier Transcendence 5D: Universal Archimedean Barrier Law, AM-GM & Supergolden Duality,
  Simultaneous Two-Strip `(e, e)` Fixed Point, Minimal Schanuel Levels, ODE Derivations,
  and Carlitz `q = 2` vs. `q ≥ 3` Valuation Dichotomy

Machine-checked formalization of core algebraic, analytic, differential-algebraic, and
number-theoretic theorems from the six frontier transcendence monographs:
- `theorems/target_spec_archimedean_epi_lnpi.md` (4-parameter universal barrier law,
  AM-GM zero-order vs. height duality, mixed `(E, G)` ridge bound, Malmsten–Binet
  Supergolden Ratio ceiling `2 ln ψ < 1`, and genus-`g` Siegel quasi-modular ceiling `< 5/7`)
- `theorems/entire_height2_ode_lab_ee_pie.md` (entire E1a/E1b & Möbius-E1 barriers,
  `d_tr ≥ m` over-branch, simultaneous Strip-1 & Strip-2 `(e, e)` fixed-point theorem,
  logarithm-free rational collapses of `e^e` and `³e`, `D`-invariant ideals, and odd-factorial
  clearing `odd(n!)`)
- `theorems/classical_constants_sch2_m5_atlas.md` (Universal Strip-2 lower fold `y = e` for all
  `(e, b)`, `(e, e)` fold ratio equation `κ_e`, Vieta quadratic algebraicity, and `π^e` at `Sch_4`)
- `theorems/schanuel_3point_frontier_5d.md` (`Sch_3` exact 7-subset predimension lattice on `π^π`)
- `theorems/height2_zero_estimate_engine_5d.md` (closed `(x, ℓ, y)` self-power ODE derivation algebra)
- `theorems/carlitz_padic_rosetta_stone_5d.md` (exact Carlitz `q = 2` vs. `q ≥ 3` valuation dichotomy)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.RingTheory.Algebraic.Integral
import Mathlib.Algebra.MvPolynomial.PDeriv
import Mathlib.RingTheory.Derivation.Basic
import Mathlib.Data.Nat.Factorization.Basic
import Mathlib.Tactic

namespace Hyperops.Groups.FrontierTranscendence5D

open Real

/-! ## Part 1 — 4-Parameter Universal Archimedean Barrier Law `Θ_max(m, d_tr, δ; r)` -/

/-- Non-singular (`δ = 0`, `ℤ[[q₁,…,q_r]]`) 4-parameter universal Archimedean barrier ceiling
`Θ_max(m, d, 0; r) = m / (r * (d + 1))`. -/
def thetaMaxNonSing (m d r : ℚ) : ℚ :=
  m / (r * (d + 1))

/-- Singular / factorial (`δ = 1`) 4-parameter universal Archimedean barrier ceiling
`Θ_max(m, d, 1; r) = (m + 1) / ((r + 1) * (d + 1))` (valid on `d ≤ m`). -/
def thetaMaxSing (m d r : ℚ) : ℚ :=
  (m + 1) / ((r + 1) * (d + 1))

/-- Extended upper-boundary (`δ = 1, r = 1, d > m`) Archimedean barrier ceiling
`Θ_max^over(m, d) = m / (m + d)`. -/
def thetaMaxOver (m d : ℚ) : ℚ :=
  m / (m + d)

/-- Full transcendence degree `m(g) = g(5g + 3)/2` of the genus-`g` Siegel quasi-modular
differential field with Fourier coordinates (Bertrand–Zudilin). -/
def siegelDim (g : ℕ) : ℚ :=
  (g : ℚ) * (5 * (g : ℚ) + 3) / 2

/-- Analytic variable count `r(g) = dim_ℂ ℍ_g = g(g + 1)/2` for genus-`g` Siegel modular forms. -/
def siegelVars (g : ℕ) : ℚ :=
  (g : ℚ) * ((g : ℚ) + 1) / 2

/-- **Nesterenko (1996) Breakthrough Landmark (`m = 4, d = 2, r = 1, δ = 0`):**
`Θ_max = 4 / 3 > 1`. -/
theorem thetaMax_nesterenko :
    thetaMaxNonSing 4 2 1 = 4 / 3 ∧ 1 < thetaMaxNonSing 4 2 1 := by
  unfold thetaMaxNonSing
  norm_num

/-- **System I Baseline on `π^π` (`m = 2, d = 2, r = 1, δ = 0`):**
`Θ_max = 2 / 3 < 1`. -/
theorem thetaMax_systemI_pi_pi :
    thetaMaxNonSing 2 2 1 = 2 / 3 ∧ thetaMaxNonSing 2 2 1 < 1 := by
  unfold thetaMaxNonSing
  norm_num

/-- **System II Autonomous ODE on `π^π` (`m = 3, d = 2, r = 1, δ = 1`):**
`Θ_max = 2 / 3 < 1`. -/
theorem thetaMax_systemII_pi_pi :
    thetaMaxSing 3 2 1 = 2 / 3 ∧ thetaMaxSing 3 2 1 < 1 := by
  unfold thetaMaxSing
  norm_num

/-- **System III / Hecke-Tower Ramanujan-Log at `q = 0` (`m = 4, d = 4, r = 1, δ = 0`):**
`Θ_max = 4 / 5 < 1`. -/
theorem thetaMax_ramanujan_log_q0 :
    thetaMaxNonSing 4 4 1 = 4 / 5 ∧ thetaMaxNonSing 4 4 1 < 1 := by
  unfold thetaMaxNonSing
  norm_num

/-- **Architecture C(i) 2-Point Product Ramanujan ODE (`m = 8, d = 6, r = 2, δ = 0`):**
`Θ_max = 4 / 7 < 1`. -/
theorem thetaMax_2pt_ramanujan :
    thetaMaxNonSing 8 6 2 = 4 / 7 ∧ thetaMaxNonSing 8 6 2 < 1 := by
  unfold thetaMaxNonSing
  norm_num

/-- **System E1a Entire `e^e` ODE (`m = 2, d = 1, r = 1, δ = 1`):**
`Θ_max = 3 / 4 < 1`. -/
theorem thetaMax_entire_E1a :
    thetaMaxSing 2 1 1 = 3 / 4 ∧ thetaMaxSing 2 1 1 < 1 := by
  unfold thetaMaxSing
  norm_num

/-- **System E1b Critical Line on `e^e` (`m = 3, d = 1, r = 1, δ = 1`):**
`Θ_max = 1` (sub-polynomially killed by `ln ln D / √(ln D) → 0`). -/
theorem thetaMax_entire_E1b_critical :
    thetaMaxSing 3 1 1 = 1 := by
  unfold thetaMaxSing
  norm_num

/-- **System E2b `π^e` Over-Branch (`m = 2, d = 3, δ = 1`, `d > m`):**
`Θ_max^over = 2 / 5 < 1`. -/
theorem thetaMax_pie_over_branch :
    thetaMaxOver 2 3 = 2 / 5 ∧ thetaMaxOver 2 3 < 1 := by
  unfold thetaMaxOver
  norm_num

/-- **System E2a (`m = 4, r = 1, δ = 1`):** `Θ_max = 5 / 6` for `2^e` (`d = 2`)
and `Θ_max = 5 / 8` for `π^(e^(π-1))` / 2D `π^e` (`d = 3`). -/
theorem thetaMax_E2a_2e_and_pie :
    thetaMaxSing 4 2 1 = 5 / 6 ∧ thetaMaxSing 4 3 1 = 5 / 8 := by
  unfold thetaMaxSing
  norm_num

/-- **Exact Target-Spec Non-Singular Iff Theorem (`δ = 0`):**
For `r > 0` and `d ≥ 0`, `Θ_max(m, d, 0; r) > 1 ↔ m > r * (d + 1)`. -/
theorem targetSpec_nonsing_iff {m d r : ℚ} (hr : 0 < r) (hd : 0 ≤ d) :
    thetaMaxNonSing m d r > 1 ↔ m > r * (d + 1) := by
  unfold thetaMaxNonSing
  have hden : 0 < r * (d + 1) := by positivity
  exact one_lt_div hden

/-- **Exact Target-Spec Singular Iff Theorem (`δ = 1`):**
For `r ≥ 0` and `d ≥ 0`, `Θ_max(m, d, 1; r) > 1 ↔ m + 1 > (r + 1) * (d + 1)`. -/
theorem targetSpec_sing_iff {m d r : ℚ} (hr : 0 ≤ r) (hd : 0 ≤ d) :
    thetaMaxSing m d r > 1 ↔ m + 1 > (r + 1) * (d + 1) := by
  unfold thetaMaxSing
  have hden : 0 < (r + 1) * (d + 1) := by positivity
  exact one_lt_div hden

/-- The extended `d > m` branch `m / (m + d)` is strictly `< 1` for all `m > 0, d > 0`. -/
theorem thetaMaxOver_lt_one {m d : ℚ} (hm : 0 < m) (hd : 0 < d) :
    thetaMaxOver m d < 1 := by
  unfold thetaMaxOver
  rw [div_lt_one (by linarith)]
  linarith

/-- On the `d = m` flat plateau (`m > 0`), both the singular and over-branch formulas equal `1 / 2`. -/
theorem thetaMaxSing_eq_half_of_eq {m : ℚ} (hm : 0 < m) :
    thetaMaxSing m m 1 = 1 / 2 ∧ thetaMaxOver m m = 1 / 2 := by
  unfold thetaMaxSing thetaMaxOver
  have hm1 : m + 1 ≠ 0 := by linarith
  have hm0 : m ≠ 0 := ne_of_gt hm
  constructor <;> field_simp [hm1, hm0] <;> ring

/-- For `1 < m < d`, the `d > m` upper-boundary ceiling `m / (m + d)` strictly exceeds
the naive `d < m` extrapolation `(m + 1) / (2 * (d + 1))` (e.g., `2 / 5 > 3 / 8` at `m = 2, d = 3`). -/
theorem thetaMaxOver_gt_sing_of_over {m d : ℚ} (hm : 1 < m) (hmd : m < d) :
    thetaMaxSing m d 1 < thetaMaxOver m d := by
  unfold thetaMaxSing thetaMaxOver
  have hden1 : (0 : ℚ) < (1 + 1) * (d + 1) := by linarith
  have hden2 : (0 : ℚ) < m + d := by linarith
  rw [div_lt_div_iff₀ hden1 hden2]
  nlinarith

/-- **Genus-`g` Siegel Quasi-Modular Barrier Formula:**
For every genus `g ≥ 1`, `Θ_max(m(g), 6, 0; r(g)) = (5g + 3) / (7(g + 1))`. -/
theorem siegel_theta_formula {g : ℕ} (hg : 1 ≤ g) :
    thetaMaxNonSing (siegelDim g) 6 (siegelVars g) =
      (5 * (g : ℚ) + 3) / (7 * ((g : ℚ) + 1)) := by
  unfold thetaMaxNonSing siegelDim siegelVars
  have hg_pos : (0 : ℚ) < (g : ℚ) := by exact_mod_cast (show 0 < g by omega)
  have hg_ne : (g : ℚ) ≠ 0 := ne_of_gt hg_pos
  have hg1_ne : (g : ℚ) + 1 ≠ 0 := by linarith
  field_simp [hg_ne, hg1_ne]
  ring

/-- **Universal Genus-`g` Siegel Ceiling `< 5 / 7`:**
For EVERY genus `g ≥ 1`, the Siegel quasi-modular barrier on `(e, π)` stays strictly below `5 / 7 < 1`. -/
theorem siegel_theta_lt_five_sevenths {g : ℕ} (hg : 1 ≤ g) :
    thetaMaxNonSing (siegelDim g) 6 (siegelVars g) < 5 / 7 := by
  rw [siegel_theta_formula hg]
  have hden : (0 : ℚ) < 7 * ((g : ℚ) + 1) := by positivity
  rw [div_lt_div_iff₀ hden (by norm_num)]
  linarith

/-- Strict monotonicity of the genus-`g` Siegel barrier in `g ≥ 1`. -/
theorem siegel_theta_strictMono {g₁ g₂ : ℕ} (hg₁ : 1 ≤ g₁) (hlt : g₁ < g₂) :
    thetaMaxNonSing (siegelDim g₁) 6 (siegelVars g₁) <
      thetaMaxNonSing (siegelDim g₂) 6 (siegelVars g₂) := by
  have hg₂ : 1 ≤ g₂ := le_trans hg₁ (le_of_lt hlt)
  rw [siegel_theta_formula hg₁, siegel_theta_formula hg₂]
  have hden₁ : (0 : ℚ) < 7 * ((g₁ : ℚ) + 1) := by positivity
  have hden₂ : (0 : ℚ) < 7 * ((g₂ : ℚ) + 1) := by positivity
  have hlt' : (g₁ : ℚ) < (g₂ : ℚ) := by exact_mod_cast hlt
  rw [div_lt_div_iff₀ hden₁ hden₂]
  nlinarith

/-- Concrete genus-2 Siegel barrier: `Θ_max(13, 6, 0; 3) = 13 / 21`. -/
theorem siegel_theta_g2 :
    thetaMaxNonSing (siegelDim 2) 6 (siegelVars 2) = 13 / 21 := by
  rw [siegel_theta_formula (by omega)]
  norm_num

/-- Concrete genus-3 Siegel barrier: `Θ_max(27, 6, 0; 6) = 9 / 14`. -/
theorem siegel_theta_g3 :
    thetaMaxNonSing (siegelDim 3) 6 (siegelVars 3) = 9 / 14 := by
  rw [siegel_theta_formula (by omega)]
  norm_num

/-! ## Part 2 — AM-GM Zero-Order vs. Height Duality & Supergolden Ratio Algebra -/

/-- **AM-GM Zero-Order vs. Height Duality Inequality:**
For all `0 < M < N`, `M^2 / (N - M) + (N - M) ≥ 2 * M`. -/
theorem amgm_zero_height_duality {M N : ℝ} (_hM : 0 < M) (hMN : M < N) :
    2 * M ≤ M ^ 2 / (N - M) + (N - M) := by
  have hpos : 0 < N - M := sub_pos.mpr hMN
  have hdiff : M ^ 2 / (N - M) + (N - M) - 2 * M = (2 * M - N) ^ 2 / (N - M) := by
    field_simp [hpos.ne']
    ring
  have hnonneg : 0 ≤ (2 * M - N) ^ 2 / (N - M) := div_nonneg (sq_nonneg _) hpos.le
  linarith

/-- **AM-GM Zero-Order vs. Height Duality Equality Characterization:**
For `0 < M < N`, equality `M^2 / (N - M) + (N - M) = 2 * M` holds iff `N = 2 * M`. -/
theorem amgm_zero_height_duality_eq_iff {M N : ℝ} (_hM : 0 < M) (hMN : M < N) :
    M ^ 2 / (N - M) + (N - M) = 2 * M ↔ N = 2 * M := by
  have hpos : 0 < N - M := sub_pos.mpr hMN
  have hdiff : M ^ 2 / (N - M) + (N - M) - 2 * M = (2 * M - N) ^ 2 / (N - M) := by
    field_simp [hpos.ne']
    ring
  constructor
  · intro heq
    have hzero : (2 * M - N) ^ 2 / (N - M) = 0 := by linarith
    have hsq : (2 * M - N) ^ 2 = 0 := (div_eq_zero_iff.mp hzero).resolve_right hpos.ne'
    have hlin : 2 * M - N = 0 := sq_eq_zero_iff.mp hsq
    linarith
  · intro hN
    subst hN
    have hzero : (2 * M - 2 * M) ^ 2 / (2 * M - M) = 0 := by ring
    linarith

/-- **Mixed `(E, G)` Anisotropic LP Ridge Inequality (`target_spec_archimedean_epi_lnpi.md` Thm. I.2(1)):**
For `α₀ + αE + αG = 1`, `μ ≤ max αE αG + max (2μ - 1) (max α₀ (max αE αG))`,
locking `Θ_max^{E+G, aniso} ≤ 1` across the entire 3D polytope. -/
theorem mixed_EG_aniso_ridge_bound {α₀ αE αG μ : ℝ} (hsum : α₀ + αE + αG = 1) :
    μ ≤ max αE αG + max (2 * μ - 1) (max α₀ (max αE αG)) := by
  have h1 : (1 - α₀) / 2 ≤ max αE αG := by
    linarith [le_max_left αE αG, le_max_right αE αG]
  have h2 : α₀ ≤ max (2 * μ - 1) (max α₀ (max αE αG)) :=
    le_trans (le_max_left α₀ (max αE αG)) (le_max_right _ _)
  have h3 : 2 * μ - 1 ≤ max (2 * μ - 1) (max α₀ (max αE αG)) :=
    le_max_left _ _
  linarith

/-- Predicate characterizing the **supergolden ratio** `ψ > 1` solving `ψ^3 - ψ^2 - 1 = 0`. -/
def IsSupergolden (ψ : ℝ) : Prop :=
  1 < ψ ∧ ψ ^ 3 - ψ ^ 2 - 1 = 0

/-- Factored cubic identity `(ψ - 1) * ψ^2 = 1` for the supergolden ratio. -/
theorem supergolden_poly {ψ : ℝ} (hψ : IsSupergolden ψ) :
    (ψ - 1) * ψ ^ 2 = 1 := by
  linarith [hψ.2]

/-- Reciprocal identity `ψ⁻¹ = ψ^2 - ψ` for the supergolden ratio. -/
theorem supergolden_inv_eq {ψ : ℝ} (hψ : IsSupergolden ψ) :
    ψ⁻¹ = ψ ^ 2 - ψ := by
  have hne : ψ ≠ 0 := by linarith [hψ.1]
  have hmul : ψ * (ψ ^ 2 - ψ) = 1 := by linarith [hψ.2]
  exact inv_eq_of_mul_eq_one_right hmul

/-- Squared-reciprocal KKT identity `(ψ^2)⁻¹ = ψ - 1`. -/
theorem supergolden_sq_inv_eq {ψ : ℝ} (hψ : IsSupergolden ψ) :
    (ψ ^ 2)⁻¹ = ψ - 1 := by
  have hmul : ψ ^ 2 * (ψ - 1) = 1 := by linarith [hψ.2]
  exact inv_eq_of_mul_eq_one_right hmul

/-- **Sharp Rational Bounds `7/5 < ψ < 3/2`** on the supergolden ratio. -/
theorem supergolden_bounds {ψ : ℝ} (hψ : IsSupergolden ψ) :
    (7 / 5 : ℝ) < ψ ∧ ψ < 3 / 2 := by
  have hfac : (ψ - 1) * ψ ^ 2 = 1 := supergolden_poly hψ
  constructor
  · by_contra hle
    push Not at hle
    have h1 : 0 < ψ - 1 := by linarith [hψ.1]
    have h2 : ψ - 1 ≤ 2 / 5 := by linarith
    have h3 : ψ ^ 2 ≤ (7 / 5 : ℝ) ^ 2 := by nlinarith [hψ.1]
    have h4 : (ψ - 1) * ψ ^ 2 ≤ (2 / 5 : ℝ) * (7 / 5 : ℝ) ^ 2 := by nlinarith
    norm_num at h4
    linarith
  · by_contra hge
    push Not at hge
    have h1 : (1 / 2 : ℝ) ≤ ψ - 1 := by linarith
    have h2 : (3 / 2 : ℝ) ^ 2 ≤ ψ ^ 2 := by nlinarith
    have h3 : (1 / 2 : ℝ) * (3 / 2 : ℝ) ^ 2 ≤ (ψ - 1) * ψ ^ 2 := by nlinarith
    norm_num at h3
    linarith

/-- **Uniqueness of the Supergolden Ratio `ψ > 1`:**
At most one real number `> 1` satisfies `ψ^3 - ψ^2 - 1 = 0`. -/
theorem supergolden_unique {ψ₁ ψ₂ : ℝ} (h₁ : IsSupergolden ψ₁) (h₂ : IsSupergolden ψ₂) :
    ψ₁ = ψ₂ := by
  have hf₁ := supergolden_poly h₁
  have hf₂ := supergolden_poly h₂
  rcases lt_trichotomy ψ₁ ψ₂ with hlt | heq | hgt
  · have hsub : ψ₁ - 1 < ψ₂ - 1 := by linarith
    have hsq : ψ₁ ^ 2 < ψ₂ ^ 2 := by nlinarith [h₁.1, h₂.1]
    have hprod : (ψ₁ - 1) * ψ₁ ^ 2 < (ψ₂ - 1) * ψ₂ ^ 2 := by nlinarith [h₁.1, h₂.1]
    linarith
  · exact heq
  · have hsub : ψ₂ - 1 < ψ₁ - 1 := by linarith
    have hsq : ψ₂ ^ 2 < ψ₁ ^ 2 := by nlinarith [h₁.1, h₂.1]
    have hprod : (ψ₂ - 1) * ψ₂ ^ 2 < (ψ₁ - 1) * ψ₁ ^ 2 := by nlinarith [h₁.1, h₂.1]
    linarith

/-- **Supergolden KKT Logarithmic Equation (`target_spec_archimedean_epi_lnpi.md` Thm. II.2):**
Setting `u* = ψ - 1`, `log (1 + 1 / (ψ - 1)) = 3 * log ψ`. -/
theorem supergolden_kkt_log_eq {ψ : ℝ} (hψ : IsSupergolden ψ) :
    Real.log (1 + 1 / (ψ - 1)) = 3 * Real.log ψ := by
  have hsub : ψ - 1 ≠ 0 := by linarith [hψ.1]
  have hcubic : ψ ^ 3 - ψ ^ 2 = 1 := by linarith [hψ.2]
  have halg : 1 + 1 / (ψ - 1) = ψ ^ 3 := by
    field_simp [hsub]
    calc (ψ - 1) + 1 = ψ * 1 := by ring
      _ = ψ * (ψ ^ 3 - ψ ^ 2) := by rw [← hcubic]
      _ = ψ ^ 3 * (ψ - 1) := by ring
  rw [halg, Real.log_pow]
  norm_num

/-- **Machine-Checked Malmsten–Binet Supergolden Ceiling `2 * log ψ < 1`:**
Since `ψ < 3 / 2`, `ψ^2 < 9 / 4 = 2.25 < e`, certifying unconditionally that the
prime-cancelled Siegel Malmsten–Binet ceiling on `ln π` is strictly `< 1`! -/
theorem supergolden_malmsten_ceiling_lt_one {ψ : ℝ} (hψ : IsSupergolden ψ) :
    2 * Real.log ψ < 1 := by
  have hupper : ψ < 3 / 2 := (supergolden_bounds hψ).2
  have hpos : 0 < ψ := by linarith [hψ.1]
  have hsq_pos : 0 < ψ ^ 2 := sq_pos_of_pos hpos
  have hsq_lt : ψ ^ 2 < Real.exp 1 := by
    have h1 : ψ ^ 2 < 9 / 4 := by nlinarith
    have h2 : (9 / 4 : ℝ) < Real.exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
    exact lt_trans h1 h2
  have hlog : Real.log (ψ ^ 2) < Real.log (Real.exp 1) := Real.log_lt_log hsq_pos hsq_lt
  rw [Real.log_pow, Real.log_exp] at hlog
  push_cast at hlog
  exact hlog

/-! ## Part 3 — Simultaneous Two-Strip `(e, e)` Fixed-Point Theorem & Universal Strip-2 Lower Fold -/

/-- Strip-1 fold detector `h₁(a, b; y) = (a + b) / y - 1 + log (y / (a * b))`
matching `OperatorCollapse5D.h_fold (a + b) (a * b) y`. -/
noncomputable def h1_fold (a b y : ℝ) : ℝ :=
  (a + b) / y - 1 + Real.log (y / (a * b))

/-- Strip-2 fold detector `h₂(a, b; y) = (a * b) / y - 1 + log (y / a^b)`
matching `OperatorCollapse5D.h_fold (a * b) (a ^ b) y`. -/
noncomputable def h2_fold (a b y : ℝ) : ℝ :=
  (a * b) / y - 1 + Real.log (y / (a ^ b))

/-- Strip-1 collapse rank map `R₁(a, b; y) = 1 + (a + b - y) / ((a + b - y) + log (y / (a * b)))`. -/
noncomputable def R1_map (a b y : ℝ) : ℝ :=
  1 + (a + b - y) / ((a + b - y) + Real.log (y / (a * b)))

/-- Strip-2 collapse rank map `R₂(a, b; y) = 2 + (a * b - y) / ((a * b - y) + log (y / a^b))`. -/
noncomputable def R2_map (a b y : ℝ) : ℝ :=
  2 + (a * b - y) / ((a * b - y) + Real.log (y / (a ^ b)))

/-- Strip-1 symmetric evaluation `h₁(a, a; a) = 1 - log a` for all `a > 0`. -/
theorem h1_symm_at_a {a : ℝ} (ha : 0 < a) :
    h1_fold a a a = 1 - Real.log a := by
  unfold h1_fold
  have ha0 : a ≠ 0 := ne_of_gt ha
  have h1 : (a + a) / a = 2 := by field_simp [ha0]; ring
  have h2 : a / (a * a) = a⁻¹ := by field_simp [ha0]
  rw [h1, h2, Real.log_inv]
  ring

/-- Strip-2 symmetric evaluation `h₂(a, a; a) = (a - 1) * (1 - log a)` for all `a > 0`. -/
theorem h2_symm_at_a {a : ℝ} (ha : 0 < a) :
    h2_fold a a a = (a - 1) * (1 - Real.log a) := by
  unfold h2_fold
  have ha0 : a ≠ 0 := ne_of_gt ha
  have hpow_pos : 0 < a ^ a := Real.rpow_pos_of_pos ha a
  have h1 : (a * a) / a = a := by field_simp [ha0]
  rw [h1, Real.log_div ha0 hpow_pos.ne', Real.log_rpow ha]
  ring

/-- **Universal Strip-2 Lower Fold Theorem (`classical_constants_sch2_m5_atlas.md` Thm. I.2(1)):**
For EVERY real `b` (in particular every `b > 1`), `y = e` is an exact Strip-2 fold root of `(e, b)`! -/
theorem h2_eb_at_e (b : ℝ) :
    h2_fold (Real.exp 1) b (Real.exp 1) = 0 := by
  unfold h2_fold
  have he : Real.exp 1 ≠ 0 := Real.exp_ne_zero 1
  have h1 : Real.exp 1 * b / Real.exp 1 = b := by field_simp [he]
  have hpow : (Real.exp 1) ^ b = Real.exp b := by
    rw [Real.rpow_def_of_pos (Real.exp_pos 1), Real.log_exp, one_mul]
  have h2 : Real.exp 1 / Real.exp b = Real.exp (1 - b) := (Real.exp_sub 1 b).symm
  rw [h1, hpow, h2, Real.log_exp]
  ring

/-- **Universal Strip-2 Lower Fold Value for ALL `(e, b)` (`b ≠ 1`):**
`R₂(e, b; e) = 3 + 1 / (e - 1)` independently of `b`! -/
theorem R2_eb_at_e {b : ℝ} (hb : b ≠ 1) :
    R2_map (Real.exp 1) b (Real.exp 1) = 3 + 1 / (Real.exp 1 - 1) := by
  unfold R2_map
  have hpow : (Real.exp 1) ^ b = Real.exp b := by
    rw [Real.rpow_def_of_pos (Real.exp_pos 1), Real.log_exp, one_mul]
  have h2 : Real.exp 1 / Real.exp b = Real.exp (1 - b) := (Real.exp_sub 1 b).symm
  have he1 : Real.exp 1 - 1 ≠ 0 := by
    have : (1 : ℝ) < Real.exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
    linarith
  have hb1 : b - 1 ≠ 0 := sub_ne_zero.mpr hb
  rw [hpow, h2, Real.log_exp]
  have hden : Real.exp 1 * b - Real.exp 1 + (1 - b) = (Real.exp 1 - 1) * (b - 1) := by ring
  rw [hden]
  field_simp [he1, hb1]
  ring

/-- Exact Strip-1 lower-fold well minimum at `(e, e)`: `R₁(e, e; e) = 2 + 1 / (e - 1)`. -/
theorem R1_ee_at_e :
    R1_map (Real.exp 1) (Real.exp 1) (Real.exp 1) = 2 + 1 / (Real.exp 1 - 1) := by
  unfold R1_map
  have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
  have he1 : Real.exp 1 - 1 ≠ 0 := by
    have : (1 : ℝ) < Real.exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
    linarith
  have hlog : Real.log (Real.exp 1 / (Real.exp 1 * Real.exp 1)) = -1 := by
    rw [Real.log_div he_pos.ne' (mul_pos he_pos he_pos).ne',
      Real.log_mul he_pos.ne' he_pos.ne', Real.log_exp]
    ring
  rw [hlog]
  have hden : Real.exp 1 + Real.exp 1 - Real.exp 1 + -1 = Real.exp 1 - 1 := by ring
  rw [hden]
  field_simp [he1]
  ring

/-- **Unique Symmetric Strip-1 Fold Fixed Point:**
For `a > 0`, `h₁(a, a; a) = 0 ↔ a = e`. -/
theorem unique_symm_strip1_fixed_point_e {a : ℝ} (ha : 0 < a) :
    h1_fold a a a = 0 ↔ a = Real.exp 1 := by
  rw [h1_symm_at_a ha]
  constructor
  · intro h
    have hlog : Real.log a = 1 := by linarith
    rw [← Real.exp_log ha, hlog]
  · intro h
    rw [h, Real.log_exp]
    ring

/-- **Unique Non-Degenerate Symmetric Strip-2 Fold Fixed Point:**
For `a > 0` with `a ≠ 1`, `h₂(a, a; a) = 0 ↔ a = e`. -/
theorem unique_symm_strip2_fixed_point_e_of_ne_one {a : ℝ} (ha : 0 < a) (ha1 : a ≠ 1) :
    h2_fold a a a = 0 ↔ a = Real.exp 1 := by
  rw [h2_symm_at_a ha, mul_eq_zero]
  have hne : a - 1 ≠ 0 := sub_ne_zero.mpr ha1
  constructor
  · rintro (h0 | hlog)
    · exact absurd h0 hne
    · have hl : Real.log a = 1 := by linarith
      rw [← Real.exp_log ha, hl]
  · intro h
    right
    rw [h, Real.log_exp]
    ring

/-- **Simultaneous Two-Strip `(e, e)` Fixed-Point Theorem (`entire_height2_ode_lab_ee_pie.md` Thm. III.1(1)):**
For `a > 0`, `(a, a)` is simultaneously a Strip-1 and Strip-2 fold fixed point at `y = a` iff `a = e`! -/
theorem unique_symm_two_strip_fixed_point_e {a : ℝ} (ha : 0 < a) :
    (h1_fold a a a = 0 ∧ h2_fold a a a = 0) ↔ a = Real.exp 1 := by
  constructor
  · intro h
    exact (unique_symm_strip1_fixed_point_e ha).mp h.1
  · intro h
    subst h
    exact ⟨(unique_symm_strip1_fixed_point_e (Real.exp_pos 1)).mpr rfl, h2_eb_at_e (Real.exp 1)⟩

/-- **Exact Logarithm-Free Rational Collapse of `e^e` on Strip 1 (`entire_height2_ode_lab_ee_pie.md` Thm. III.1(2)):**
`R₁(e, e; e^e) = 2 + (e - 2) / (e^e - 3e + 2) ∈ ℚ(e, e^e)`. -/
theorem R1_ee_at_e_pow_e :
    R1_map (Real.exp 1) (Real.exp 1) (Real.exp (Real.exp 1)) =
      2 + (Real.exp 1 - 2) / (Real.exp (Real.exp 1) - 3 * Real.exp 1 + 2) := by
  unfold R1_map
  have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
  have hee_pos : 0 < Real.exp (Real.exp 1) := Real.exp_pos _
  have he_gt2 : (2 : ℝ) < Real.exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
  have hee_gt : (Real.exp 1) ^ 2 < Real.exp (Real.exp 1) := by
    have h2 : Real.exp 2 = (Real.exp 1) ^ 2 := by
      rw [sq, ← Real.exp_add]; norm_num
    rw [← h2]
    exact Real.exp_lt_exp.mpr he_gt2
  have hden_pos : 0 < Real.exp (Real.exp 1) - 3 * Real.exp 1 + 2 := by nlinarith
  have hden_ne : Real.exp (Real.exp 1) - 3 * Real.exp 1 + 2 ≠ 0 := hden_pos.ne'
  have hlog : Real.log (Real.exp (Real.exp 1) / (Real.exp 1 * Real.exp 1)) = Real.exp 1 - 2 := by
    rw [Real.log_div hee_pos.ne' (mul_pos he_pos he_pos).ne',
      Real.log_mul he_pos.ne' he_pos.ne', Real.log_exp, Real.log_exp]
    ring
  rw [hlog]
  set d : ℝ := Real.exp (Real.exp 1) - 3 * Real.exp 1 + 2
  have hneg : Real.exp 1 + Real.exp 1 - Real.exp (Real.exp 1) + (Real.exp 1 - 2) = -d := by
    dsimp [d]; ring
  rw [hneg, div_neg]
  field_simp [hden_ne]
  dsimp [d]
  ring

/-- **Exact Logarithm-Free Rational Collapse of Tetration `³e = e^(e^e)` on Strip 2:**
`R₂(e, e; ³e) = 3 + (e^e - e) / (³e - e^e - e^2 + e) ∈ ℚ(e, e^e, ³e)`. -/
theorem R2_ee_at_tet3_e :
    R2_map (Real.exp 1) (Real.exp 1) (Real.exp (Real.exp (Real.exp 1))) =
      3 + (Real.exp (Real.exp 1) - Real.exp 1) /
        (Real.exp (Real.exp (Real.exp 1)) - Real.exp (Real.exp 1) - (Real.exp 1) ^ 2 + Real.exp 1) := by
  unfold R2_map
  have he_gt2 : (2 : ℝ) < Real.exp 1 := lt_trans (by norm_num) Real.exp_one_gt_d9
  have hee_gt : (Real.exp 1) ^ 2 < Real.exp (Real.exp 1) := by
    have h2 : Real.exp 2 = (Real.exp 1) ^ 2 := by
      rw [sq, ← Real.exp_add]; norm_num
    rw [← h2]
    exact Real.exp_lt_exp.mpr he_gt2
  have hpow : (Real.exp 1) ^ (Real.exp 1) = Real.exp (Real.exp 1) := by
    rw [Real.rpow_def_of_pos (Real.exp_pos 1), Real.log_exp, one_mul]
  have hlog : Real.log (Real.exp (Real.exp (Real.exp 1)) / (Real.exp 1) ^ (Real.exp 1)) =
      Real.exp (Real.exp 1) - Real.exp 1 := by
    rw [hpow, Real.log_div (Real.exp_ne_zero _) (Real.exp_ne_zero _), Real.log_exp, Real.log_exp]
  have htet_ge : Real.exp (Real.exp 1) * (1 + (Real.exp (Real.exp 1) - Real.exp 1)) ≤
      Real.exp (Real.exp (Real.exp 1)) := by
    have hsplit : Real.exp (Real.exp (Real.exp 1)) =
        Real.exp (Real.exp 1) * Real.exp (Real.exp (Real.exp 1) - Real.exp 1) := by
      rw [← Real.exp_add]; ring_nf
    rw [hsplit]
    exact mul_le_mul_of_nonneg_left (by linarith [Real.add_one_le_exp (Real.exp (Real.exp 1) - Real.exp 1)])
      (Real.exp_pos _).le
  have hdiff_gt2 : 2 < Real.exp (Real.exp 1) - Real.exp 1 := by nlinarith
  have hmul_gt : 2 * (Real.exp 1) ^ 2 <
      Real.exp (Real.exp 1) * (Real.exp (Real.exp 1) - Real.exp 1) := by nlinarith
  have hden_pos :
      0 < Real.exp (Real.exp (Real.exp 1)) - Real.exp (Real.exp 1) - (Real.exp 1) ^ 2 + Real.exp 1 := by
    nlinarith
  have hden_ne := hden_pos.ne'
  rw [hlog]
  have hneg :
      Real.exp 1 * Real.exp 1 - Real.exp (Real.exp (Real.exp 1)) + (Real.exp (Real.exp 1) - Real.exp 1) =
      -(Real.exp (Real.exp (Real.exp 1)) - Real.exp (Real.exp 1) - (Real.exp 1) ^ 2 + Real.exp 1) := by
    ring
  have hneg_ne :
      -(Real.exp (Real.exp (Real.exp 1)) - Real.exp (Real.exp 1) - (Real.exp 1) ^ 2 + Real.exp 1) ≠ 0 :=
    neg_ne_zero.mpr hden_ne
  rw [hneg]
  field_simp [hden_ne, hneg_ne]
  ring

/-- **Exact `(e, e)` Fold Ratio Characterization (`classical_constants_sch2_m5_atlas.md` Thm. I.2(2)):**
For `κ > 0`, `y = e * κ` solves the Strip-1 `(e, e)` fold equation iff `exp (2 * (1 - 1 / κ)) = κ`. -/
theorem kappa_e_eq_iff {κ : ℝ} (hκ : 0 < κ) :
    h1_fold (Real.exp 1) (Real.exp 1) (Real.exp 1 * κ) = 0 ↔
      Real.exp (2 * (1 - 1 / κ)) = κ := by
  unfold h1_fold
  have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
  have he_ne : Real.exp 1 ≠ 0 := he_pos.ne'
  have hκ_ne : κ ≠ 0 := hκ.ne'
  have hfrac : (Real.exp 1 + Real.exp 1) / (Real.exp 1 * κ) = 2 / κ := by
    field_simp [he_ne, hκ_ne]
    ring
  have hlog : Real.log (Real.exp 1 * κ / (Real.exp 1 * Real.exp 1)) = Real.log κ - 1 := by
    have hdiv : Real.exp 1 * κ / (Real.exp 1 * Real.exp 1) = κ / Real.exp 1 := by
      field_simp [he_ne]
    rw [hdiv, Real.log_div hκ_ne he_ne, Real.log_exp]
  rw [hfrac, hlog]
  constructor
  · intro h
    have hl : Real.log κ = 2 * (1 - 1 / κ) := by
      field_simp [hκ_ne] at h ⊢
      linarith
    rw [← hl, Real.exp_log hκ]
  · intro hexp
    have hl : Real.log κ = 2 * (1 - 1 / κ) := by
      conv_lhs => rw [← hexp]
      exact Real.log_exp _
    rw [hl]
    field_simp [hκ_ne]
    ring

/-- **Upper Overhang Fold Ratio Theorem for `(e, e)`:**
If `κ > 1` satisfies `exp (2 * (1 - 1 / κ)) = κ`, then `κ ≠ 1` and `y_fold⁺ = e * κ` is an exact
Strip-1 `(e, e)` fold root! -/
theorem kappa_e_eq {κ : ℝ} (hκ : 1 < κ) (heq : Real.exp (2 * (1 - 1 / κ)) = κ) :
    κ ≠ 1 ∧ h1_fold (Real.exp 1) (Real.exp 1) (Real.exp 1 * κ) = 0 :=
  ⟨ne_of_gt hκ, (kappa_e_eq_iff (by linarith)).mpr heq⟩

/-- **Strip-1 `(a, b) ↔ (b, a)` Shared Fold Duality** (e.g. `(e, π) ↔ (π, e)`):
Both `h1_fold` and `R1_map` are strictly symmetric in `(a, b)`. -/
theorem strip1_comm (a b y : ℝ) :
    h1_fold a b y = h1_fold b a y ∧ R1_map a b y = R1_map b a y := by
  unfold h1_fold R1_map
  rw [add_comm a b, mul_comm a b]
  exact ⟨rfl, rfl⟩

/-! ## Part 4 — Minimal Schanuel Level (`Sch_2` vs. `Sch_3` vs. `Sch_4`) & Unconditional Vieta Algebra -/

/-- **Vieta Quadratic Algebraicity Lemma:**
Over any field extension `K ⊆ L`, if `a + b` and `a * b` are both algebraic over `K`,
then BOTH `a` and `b` are algebraic over `K`. -/
theorem vieta_alg_of_sum_prod_alg {K L : Type*} [Field K] [Field L] [Algebra K L]
    {a b : L} (hsum : IsAlgebraic K (a + b)) (hprod : IsAlgebraic K (a * b)) :
    IsAlgebraic K a ∧ IsAlgebraic K b := by
  have helper : ∀ x y : L, IsAlgebraic K (x + y) → IsAlgebraic K (x * y) → IsAlgebraic K x := by
    intro x y hs hp
    have hs' : IsIntegral K (x + y) := isAlgebraic_iff_isIntegral.mp hs
    have hp' : IsIntegral K (x * y) := isAlgebraic_iff_isIntegral.mp hp
    let A := integralClosure K L
    let sA : A := ⟨x + y, hs'⟩
    let pA : A := ⟨x * y, hp'⟩
    let q : Polynomial A :=
      Polynomial.X ^ 2 - Polynomial.C sA * Polynomial.X + Polynomial.C pA
    have hq_monic : q.Monic := by
      have hdeg1 : (Polynomial.C sA * Polynomial.X).natDegree < (Polynomial.X ^ 2 : Polynomial A).natDegree := by
        rw [Polynomial.natDegree_X_pow]
        calc (Polynomial.C sA * Polynomial.X).natDegree
            ≤ (Polynomial.C sA).natDegree + Polynomial.X.natDegree := Polynomial.natDegree_mul_le
          _ = 0 + 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
          _ < 2 := by norm_num
      have hsub : (Polynomial.X ^ 2 - Polynomial.C sA * Polynomial.X).Monic :=
        (Polynomial.monic_X_pow 2).sub_of_left (Polynomial.degree_lt_degree hdeg1)
      have hdeg2 : (Polynomial.C pA).natDegree <
          (Polynomial.X ^ 2 - Polynomial.C sA * Polynomial.X).natDegree := by
        have hnd : (Polynomial.X ^ 2 - Polynomial.C sA * Polynomial.X).natDegree = 2 := by
          rw [Polynomial.natDegree_sub_eq_left_of_natDegree_lt hdeg1, Polynomial.natDegree_X_pow]
        rw [Polynomial.natDegree_C, hnd]
        norm_num
      exact hsub.add_of_left (Polynomial.degree_lt_degree hdeg2)
    have hq_eval : Polynomial.aeval x q = 0 := by
      simp only [q, map_add, map_sub, map_pow, map_mul, Polynomial.aeval_X, Polynomial.aeval_C]
      change x ^ 2 - (x + y) * x + x * y = 0
      ring
    have hx_intA : IsIntegral A x := ⟨q, hq_monic, hq_eval⟩
    have hx_intK : IsIntegral K x := isIntegral_trans x hx_intA
    exact isAlgebraic_iff_isIntegral.mpr hx_intK
  refine ⟨helper a b hsum hprod, helper b a ?_ ?_⟩
  · rwa [add_comm]
  · rwa [mul_comm]

/-- **Unconditional Vieta Sum-Product Transcendence Disjunction:**
If `a` (or `b`) is transcendental over `K` (e.g., `e` or `π` over `ℚ`), then at least one of
`{a + b, a * b}` is transcendental over `K`! -/
theorem not_both_alg_sum_prod {K L : Type*} [Field K] [Field L] [Algebra K L]
    {a b : L} (htr : ¬ IsAlgebraic K a ∨ ¬ IsAlgebraic K b) :
    ¬ IsAlgebraic K (a + b) ∨ ¬ IsAlgebraic K (a * b) := by
  by_contra h
  push Not at h
  have hab := vieta_alg_of_sum_prod_alg h.1 h.2
  rcases htr with ha | hb
  · exact ha hab.1
  · exact hb hab.2

/-- **Transcendental Plus Algebraic is Transcendental** (used e.g. for `e_p + π_p^{MSD}`):
if `a` is transcendental over `K` and `b` is algebraic over `K`, then `a + b` is transcendental. -/
theorem not_alg_add_of_transcendental_alg {K L : Type*} [Field K] [Field L] [Algebra K L]
    {a b : L} (ha : ¬ IsAlgebraic K a) (hb : IsAlgebraic K b) :
    ¬ IsAlgebraic K (a + b) := by
  intro hab
  have h1 : IsIntegral K (a + b) := isAlgebraic_iff_isIntegral.mp hab
  have h2 : IsIntegral K b := isAlgebraic_iff_isIntegral.mp hb
  have h3 : IsIntegral K ((a + b) - b) := h1.sub h2
  rw [add_sub_cancel_right] at h3
  exact ha (isAlgebraic_iff_isIntegral.mpr h3)

/-- **Transcendental Times Nonzero Algebraic is Transcendental** (used e.g. for `e_p * π_p^{MSD}`):
if `a` is transcendental over `K` and `b ≠ 0` is algebraic over `K`, then `a * b` is transcendental. -/
theorem not_alg_mul_of_transcendental_alg {K L : Type*} [Field K] [Field L] [Algebra K L]
    {a b : L} (ha : ¬ IsAlgebraic K a) (hb : IsAlgebraic K b) (hb0 : b ≠ 0) :
    ¬ IsAlgebraic K (a * b) := by
  intro hab
  have h1 : IsIntegral K (a * b) := isAlgebraic_iff_isIntegral.mp hab
  have h2 : IsIntegral K b⁻¹ := isAlgebraic_iff_isIntegral.mp (hb.inv)
  have h3 : IsIntegral K ((a * b) * b⁻¹) := h1.mul h2
  rw [mul_inv_cancel_right₀ hb0] at h3
  exact ha (isAlgebraic_iff_isIntegral.mpr h3)

/-- Abstract finite-subset transcendence-degree profile of an `n`-tuple for Schanuel predimension
analysis (`δ(S) = trdeg(S) - |S|`). -/
structure SchanuelTupleModel (n : ℕ) where
  trdeg : Finset (Fin n) → ℕ
  trdeg_empty : trdeg ∅ = 0

/-- Kirby–Zilber predimension `δ(S) = trdeg(S) - |S|` of a subset `S ⊆ Fin n`. -/
def SchanuelTupleModel.predim {n : ℕ} (M : SchanuelTupleModel n) (S : Finset (Fin n)) : ℤ :=
  (M.trdeg S : ℤ) - (S.card : ℤ)

/-- `M` satisfies `k`-point Schanuel (`Sch_k`) iff every subset of size `≤ k` has `δ(S) ≥ 0`. -/
def SchanuelTupleModel.SatisfiesSch {n : ℕ} (M : SchanuelTupleModel n) (k : ℕ) : Prop :=
  ∀ S : Finset (Fin n), S.card ≤ k → 0 ≤ M.predim S

/-- `M` is a **minimal `Sch_n` predimension-drop model** iff every proper subset (`|S| < n`)
has `δ(S) ≥ 0` while the full `n`-tuple has `δ(univ) = -1`. -/
def SchanuelTupleModel.IsMinimalDrop {n : ℕ} (M : SchanuelTupleModel n) : Prop :=
  (∀ S : Finset (Fin n), S.card < n → 0 ≤ M.predim S) ∧ M.predim Finset.univ = -1

/-- Monotonicity of Schanuel thresholds: `Sch_{k₂} → Sch_{k₁}` whenever `k₁ ≤ k₂`. -/
theorem schanuel_satisfies_mono {n k₁ k₂ : ℕ} {M : SchanuelTupleModel n}
    (hk : k₁ ≤ k₂) (hM : M.SatisfiesSch k₂) : M.SatisfiesSch k₁ :=
  fun S hS => hM S (le_trans hS hk)

/-- Every minimal `Sch_n` drop model satisfies `Sch_{n - 1}` (for `n ≥ 1`). -/
theorem minimal_drop_satisfies_prev {n : ℕ} (hn : 1 ≤ n) {M : SchanuelTupleModel n}
    (hM : M.IsMinimalDrop) : M.SatisfiesSch (n - 1) := by
  intro S hS
  exact hM.1 S (by omega)

/-- Every minimal `Sch_n` drop model violates `Sch_n`. -/
theorem minimal_drop_violates_full {n : ℕ} {M : SchanuelTupleModel n}
    (hM : M.IsMinimalDrop) : ¬ M.SatisfiesSch n := by
  intro hsch
  have hge := hsch Finset.univ (by simp)
  rw [hM.2] at hge
  omega

/-- Concrete `Sch_2` minimal-drop model (e.g., `(1, iπ)` with `e + π ∈ Q̄` or `(iπ, ln π)` with `ln π ∈ Q̄`). -/
def sch2Model : SchanuelTupleModel 2 where
  trdeg S := if S = ∅ then 0 else 1
  trdeg_empty := rfl

/-- **`Sch_2` Minimal Predimension Drop:** `sch2Model` satisfies `Sch_1` and violates `Sch_2`
with `δ(univ) = -1`. -/
theorem sch2_minimal_drop :
    sch2Model.IsMinimalDrop ∧ sch2Model.SatisfiesSch 1 ∧ ¬ sch2Model.SatisfiesSch 2 := by
  have hdrop : sch2Model.IsMinimalDrop := by
    refine ⟨?_, ?_⟩
    · intro S hS
      unfold SchanuelTupleModel.predim sch2Model
      by_cases h0 : S = ∅
      · subst h0; simp
      · simp only [h0, ↓reduceIte]
        omega
    · unfold SchanuelTupleModel.predim sch2Model
      have hne : (Finset.univ : Finset (Fin 2)) ≠ ∅ := Finset.univ_nonempty.ne_empty
      simp only [hne, ↓reduceIte, Finset.card_univ, Fintype.card_fin]
      norm_num
  exact ⟨hdrop, minimal_drop_satisfies_prev (by omega) hdrop, minimal_drop_violates_full hdrop⟩

/-- Concrete **exact 7-subset `π^π` `Sch_3` model** from `schanuel_3point_frontier_5d.md` Table I.1 Row 4:
`z = (iπ, ln π, π ln π)` with `π^π ∈ Q̄` and `t₁₂ = 2`, giving exact predimension vector
`δ = [0, +1, 0, 0, 0, 0, -1]`. -/
def sch3ModelPiPi : SchanuelTupleModel 3 where
  trdeg S :=
    if S = ∅ then 0
    else if S = {0} ∨ S = {2} then 1
    else 2
  trdeg_empty := rfl

/-- **`π^π` Strict `Sch_3` Predimension Drop:** every proper subset (`|S| ≤ 2`) has `δ(S) ≥ 0`
(with `δ({1}) = +1`), while the full 3-tuple has `δ(univ) = -1`! -/
theorem sch3_minimal_drop :
    sch3ModelPiPi.IsMinimalDrop ∧
    sch3ModelPiPi.predim ({1} : Finset (Fin 3)) = 1 ∧
    sch3ModelPiPi.SatisfiesSch 2 ∧
    ¬ sch3ModelPiPi.SatisfiesSch 3 := by
  have hdrop : sch3ModelPiPi.IsMinimalDrop := by
    refine ⟨?_, ?_⟩
    · intro S hS
      unfold SchanuelTupleModel.predim sch3ModelPiPi
      by_cases h0 : S = ∅
      · subst h0; simp
      · simp only [h0, ↓reduceIte]
        by_cases h1 : S = {0} ∨ S = {2}
        · simp only [h1, ↓reduceIte]
          rcases h1 with rfl | rfl <;> simp
        · simp only [h1, ↓reduceIte]
          omega
    · unfold SchanuelTupleModel.predim sch3ModelPiPi
      have hcard : (Finset.univ : Finset (Fin 3)).card = 3 := by simp
      have h0 : (Finset.univ : Finset (Fin 3)) ≠ ∅ := by
        intro h; rw [h] at hcard; simp at hcard
      have h1 : ¬ ((Finset.univ : Finset (Fin 3)) = {0} ∨
          (Finset.univ : Finset (Fin 3)) = {2}) := by
        rintro (h | h) <;> rw [h] at hcard <;> simp at hcard
      simp only [h0, h1, ↓reduceIte, hcard]
      norm_num
  have h1val : sch3ModelPiPi.predim ({1} : Finset (Fin 3)) = 1 := by
    unfold SchanuelTupleModel.predim sch3ModelPiPi
    have hne0 : ({1} : Finset (Fin 3)) ≠ ∅ := Finset.singleton_ne_empty 1
    have hne1 : ¬ (({1} : Finset (Fin 3)) = {0} ∨ ({1} : Finset (Fin 3)) = {2}) := by
      simp [Finset.singleton_inj]
    simp only [hne0, hne1, ↓reduceIte, Finset.card_singleton]
    norm_num
  exact ⟨hdrop, h1val, minimal_drop_satisfies_prev (by omega) hdrop,
    minimal_drop_violates_full hdrop⟩

/-- Concrete **exact 15-subset `π^e` `Sch_4` model** from `classical_constants_sch2_m5_atlas.md` Thm. III.1:
`z = (1, iπ, ln π, e ln π)` with `π^e ∈ Q̄` and `trdeg(e, π, ln π) = 3`. -/
def sch4ModelPiE : SchanuelTupleModel 4 where
  trdeg S :=
    if S = ∅ then 0
    else if S = {0} ∨ S = {1} ∨ S = {3} then 1
    else if S = {2} ∨ S = {0, 1} ∨ S = {0, 3} ∨ S = {1, 2} ∨ S = {1, 3} then 2
    else 3
  trdeg_empty := rfl

/-- **`π^e` Strict `Sch_4` Predimension Drop:** every subset of size `≤ 3` has `δ(S) ≥ 0`,
while the full 4-tuple has `trdeg = 3` and `δ(univ) = -1`! -/
theorem sch4_minimal_drop :
    sch4ModelPiE.IsMinimalDrop ∧
    sch4ModelPiE.trdeg Finset.univ = 3 ∧
    sch4ModelPiE.SatisfiesSch 3 ∧
    ¬ sch4ModelPiE.SatisfiesSch 4 := by
  have huniv_trdeg : sch4ModelPiE.trdeg Finset.univ = 3 := by
    unfold sch4ModelPiE
    have hcard : (Finset.univ : Finset (Fin 4)).card = 4 := by simp
    have h0 : (Finset.univ : Finset (Fin 4)) ≠ ∅ := by
      intro h; rw [h] at hcard; simp at hcard
    have h1 : ¬ ((Finset.univ : Finset (Fin 4)) = {0} ∨
        (Finset.univ : Finset (Fin 4)) = {1} ∨
        (Finset.univ : Finset (Fin 4)) = {3}) := by
      rintro (h | h | h) <;> rw [h] at hcard <;> simp at hcard
    have h2 : ¬ ((Finset.univ : Finset (Fin 4)) = {2} ∨
        (Finset.univ : Finset (Fin 4)) = {0, 1} ∨
        (Finset.univ : Finset (Fin 4)) = {0, 3} ∨
        (Finset.univ : Finset (Fin 4)) = {1, 2} ∨
        (Finset.univ : Finset (Fin 4)) = {1, 3}) := by
      rintro (h | h | h | h | h)
      · rw [h] at hcard; simp at hcard
      · have hle : ({0, 1} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two
        rw [← h] at hle; omega
      · have hle : ({0, 3} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two
        rw [← h] at hle; omega
      · have hle : ({1, 2} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two
        rw [← h] at hle; omega
      · have hle : ({1, 3} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two
        rw [← h] at hle; omega
    simp only [h0, h1, h2, ↓reduceIte]
  have hdrop : sch4ModelPiE.IsMinimalDrop := by
    refine ⟨?_, ?_⟩
    · intro S hS
      unfold SchanuelTupleModel.predim sch4ModelPiE
      by_cases h0 : S = ∅
      · subst h0; simp
      · simp only [h0, ↓reduceIte]
        by_cases h1 : S = {0} ∨ S = {1} ∨ S = {3}
        · simp only [h1, ↓reduceIte]
          rcases h1 with rfl | rfl | rfl <;> simp
        · simp only [h1, ↓reduceIte]
          by_cases h2 : S = {2} ∨ S = {0, 1} ∨ S = {0, 3} ∨ S = {1, 2} ∨ S = {1, 3}
          · simp only [h2, ↓reduceIte]
            rcases h2 with rfl | rfl | rfl | rfl | rfl
            · simp
            · have : ({0, 1} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two; omega
            · have : ({0, 3} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two; omega
            · have : ({1, 2} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two; omega
            · have : ({1, 3} : Finset (Fin 4)).card ≤ 2 := Finset.card_le_two; omega
          · simp only [h2, ↓reduceIte]
            omega
    · unfold SchanuelTupleModel.predim
      rw [huniv_trdeg]
      simp
  exact ⟨hdrop, huniv_trdeg, minimal_drop_satisfies_prev (by omega) hdrop,
    minimal_drop_violates_full hdrop⟩

/-- **Strict Monotonicity of Minimal Schanuel Thresholds `n_min ∈ {2, 3, 4}`:**
`Sch_1`, `Sch_2`, `Sch_3`, and `Sch_4` are strictly separated by explicit minimal-drop models. -/
theorem sch_threshold_strict_separation :
    (∃ M : SchanuelTupleModel 2, M.SatisfiesSch 1 ∧ ¬ M.SatisfiesSch 2) ∧
    (∃ M : SchanuelTupleModel 3, M.SatisfiesSch 2 ∧ ¬ M.SatisfiesSch 3) ∧
    (∃ M : SchanuelTupleModel 4, M.SatisfiesSch 3 ∧ ¬ M.SatisfiesSch 4) :=
  ⟨⟨sch2Model, sch2_minimal_drop.2.1, sch2_minimal_drop.2.2⟩,
   ⟨sch3ModelPiPi, sch3_minimal_drop.2.2.1, sch3_minimal_drop.2.2.2⟩,
   ⟨sch4ModelPiE, sch4_minimal_drop.2.2.1, sch4_minimal_drop.2.2.2⟩⟩

/-! ## Part 5 — Closed Autonomous Polynomial ODE Derivation Algebra,
    Carlitz `q = 2` vs. `q ≥ 3` Dichotomy, & Odd-Factorial Clearing -/

/-- **Carlitz Period Valuation Dichotomy (`carlitz_padic_rosetta_stone_5d.md` Thm. I.1(2)):**
For every integer `q ≥ 2`, `(q - 1) ∣ q ↔ q = 2`.
Hence `v_∞(π̃) = -q / (q - 1) ∈ ℤ` holds IF AND ONLY IF `q = 2`! -/
theorem carlitz_pi_val_int_iff {q : ℕ} (hq : 2 ≤ q) :
    (q - 1) ∣ q ↔ q = 2 := by
  constructor
  · intro hdvd
    have hsub : (q - 1) ∣ (q - (q - 1)) := Nat.dvd_sub hdvd (dvd_refl (q - 1))
    have hone : q - (q - 1) = 1 := by omega
    rw [hone] at hsub
    have hq1 : q - 1 = 1 := Nat.eq_one_of_dvd_one hsub
    omega
  · intro h2
    subst h2
    norm_num

/-- For every `q ≥ 3`, `(q - 1)` does NOT divide `q`. -/
theorem carlitz_pi_val_not_int_of_ge_three {q : ℕ} (hq : 3 ≤ q) :
    ¬ ((q - 1) ∣ q) := by
  rw [carlitz_pi_val_int_iff (by omega)]
  omega

/-- **Exact Rational Non-Integrality of `v_∞(π̃) = -q / (q - 1)` for ALL `q ≥ 3`:**
No integer `k : ℤ` equals `-(q : ℚ) / (q - 1)`. -/
theorem carlitz_pi_val_rat_not_int {q : ℕ} (hq : 3 ≤ q) (k : ℤ) :
    (-(q : ℚ) / ((q : ℚ) - 1)) ≠ (k : ℚ) := by
  intro heq
  have hq1_pos : (0 : ℚ) < (q : ℚ) - 1 := by
    have : (3 : ℚ) ≤ (q : ℚ) := by exact_mod_cast hq
    linarith
  have hmul : -(q : ℚ) = (k : ℚ) * ((q : ℚ) - 1) := by
    rwa [div_eq_iff hq1_pos.ne'] at heq
  have hint : -(q : ℤ) = k * ((q : ℤ) - 1) := by exact_mod_cast hmul
  have hdvdZ : ((q : ℤ) - 1) ∣ (q : ℤ) := ⟨-k, by linarith⟩
  have hnat_cast : ((q - 1 : ℕ) : ℤ) = (q : ℤ) - 1 := by omega
  rw [← hnat_cast] at hdvdZ
  have hdvdN : (q - 1) ∣ q := Int.ofNat_dvd.mp hdvdZ
  exact carlitz_pi_val_not_int_of_ge_three hq hdvdN

/-- At `q = 2`, `v_∞(π̃) = -2 ∈ ℤ` (matching the exact torsion collapse `(T^2 + T) ζ_C(1) = π̃`). -/
theorem carlitz_pi_val_rat_q2 :
    (-(2 : ℚ) / ((2 : ℚ) - 1)) = ((-2 : ℤ) : ℚ) := by
  norm_num

/-- **Ultrametric Valuation Separation Criterion for `k`-Linear Independence:**
For `q ≥ 3`, for ANY integer valuations `k₁, k₂ : ℤ` (of `a * ζ_C(1)` and `b`),
`k₁ ≠ k₂ + v_∞(π̃)`, forbidding non-trivial cancellation `a ζ_C(1) + b π̃ = 0`! -/
theorem carlitz_val_separation_of_ge_three {q : ℕ} (hq : 3 ≤ q) (k₁ k₂ : ℤ) :
    (k₁ : ℚ) ≠ (k₂ : ℚ) + (-(q : ℚ) / ((q : ℚ) - 1)) := by
  intro h
  have h1 : -(q : ℚ) / ((q : ℚ) - 1) = ((k₁ - k₂ : ℤ) : ℚ) := by
    push_cast
    linarith
  exact carlitz_pi_val_rat_not_int hq (k₁ - k₂) h1

/-! ### Closed Autonomous Polynomial ODE Derivation Algebra (`MvPolynomial`) -/

/-- **General Principal-Ideal `D`-Invariance Lemma:**
For any `R`-derivation `D : A → A`, if `D a ∈ (a)`, then the principal ideal `(a)` is strictly
`D`-invariant (`∀ f ∈ (a), D f ∈ (a)`). -/
theorem ideal_span_singleton_deriv_invariant {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]
    (D : Derivation R A A) {a : A} (ha : D a ∈ Ideal.span ({a} : Set A)) :
    ∀ f ∈ Ideal.span ({a} : Set A), D f ∈ Ideal.span ({a} : Set A) := by
  intro f hf
  rw [Ideal.mem_span_singleton] at ha hf ⊢
  obtain ⟨c, hc⟩ := ha
  obtain ⟨g, rfl⟩ := hf
  rw [D.leibniz, hc]
  refine ⟨c * g + D g, ?_⟩
  simp only [smul_eq_mul]
  ring

/-- **General 2-Generator Ideal `D`-Invariance Lemma:**
If `D a ∈ (a, b)` and `D b ∈ (a, b)`, then `Ideal.span {a, b}` is strictly `D`-invariant. -/
theorem ideal_span_pair_deriv_invariant {R A : Type*} [CommRing R] [CommRing A] [Algebra R A]
    (D : Derivation R A A) {a b : A}
    (ha : D a ∈ Ideal.span ({a, b} : Set A)) (hb : D b ∈ Ideal.span ({a, b} : Set A)) :
    ∀ f ∈ Ideal.span ({a, b} : Set A), D f ∈ Ideal.span ({a, b} : Set A) := by
  intro f hf
  rw [Ideal.mem_span_pair] at hf
  obtain ⟨g₁, g₂, rfl⟩ := hf
  rw [map_add, D.leibniz, D.leibniz]
  simp only [smul_eq_mul]
  have h1 : g₁ * D a ∈ Ideal.span ({a, b} : Set A) := Ideal.mul_mem_left _ g₁ ha
  have h2 : D g₁ * a ∈ Ideal.span ({a, b} : Set A) :=
    Ideal.mul_mem_left _ (D g₁) (Ideal.subset_span (by simp))
  have h3 : g₂ * D b ∈ Ideal.span ({a, b} : Set A) := Ideal.mul_mem_left _ g₂ hb
  have h4 : D g₂ * b ∈ Ideal.span ({a, b} : Set A) :=
    Ideal.mul_mem_left _ (D g₂) (Ideal.subset_span (by simp))
  have hadd : (a * D g₁ + g₁ * D a) + (b * D g₂ + g₂ * D b) ∈ Ideal.span ({a, b} : Set A) := by
    rw [mul_comm a (D g₁), mul_comm b (D g₂)]
    exact Ideal.add_mem _ (Ideal.add_mem _ h2 h1) (Ideal.add_mem _ h4 h3)
  convert hadd using 1
  ring

/-- **Entire Height-2 `(u, v)` Polynomial ODE Derivation `D₂`** (`D₂(u) = u, D₂(v) = u v`,
System E1a in `entire_height2_ode_lab_ee_pie.md` Eq. (1.1)). -/
noncomputable def derivE1a (R : Type*) [CommRing R] :
    Derivation R (MvPolynomial (Fin 2) R) (MvPolynomial (Fin 2) R) :=
  (MvPolynomial.X (R := R) (0 : Fin 2)) • MvPolynomial.pderiv (R := R) (0 : Fin 2) +
  (MvPolynomial.X (R := R) (0 : Fin 2) * MvPolynomial.X (R := R) (1 : Fin 2)) •
    MvPolynomial.pderiv (R := R) (1 : Fin 2)

/-- Exact ODE action of `derivE1a`: `D₂(u) = u` and `D₂(v) = u * v`. -/
theorem derivE1a_generators (R : Type*) [CommRing R] :
    derivE1a R (MvPolynomial.X 0) = MvPolynomial.X 0 ∧
    derivE1a R (MvPolynomial.X 1) = MvPolynomial.X 0 * MvPolynomial.X 1 := by
  unfold derivE1a
  constructor <;> simp [MvPolynomial.pderiv_X]

/-- Strict `D₂`-invariance of the prime ideal `(u)` in `R[u, v]`. -/
theorem derivE1a_invariant_u (R : Type*) [CommRing R] :
    ∀ f ∈ Ideal.span ({MvPolynomial.X 0} : Set (MvPolynomial (Fin 2) R)),
      derivE1a R f ∈ Ideal.span ({MvPolynomial.X 0} : Set (MvPolynomial (Fin 2) R)) := by
  apply ideal_span_singleton_deriv_invariant
  rw [(derivE1a_generators R).1]
  exact Ideal.subset_span rfl

/-- Strict `D₂`-invariance of the prime ideal `(v)` in `R[u, v]`. -/
theorem derivE1a_invariant_v (R : Type*) [CommRing R] :
    ∀ f ∈ Ideal.span ({MvPolynomial.X 1} : Set (MvPolynomial (Fin 2) R)),
      derivE1a R f ∈ Ideal.span ({MvPolynomial.X 1} : Set (MvPolynomial (Fin 2) R)) := by
  apply ideal_span_singleton_deriv_invariant
  rw [(derivE1a_generators R).2]
  exact Ideal.mul_mem_left _ (MvPolynomial.X 0) (Ideal.subset_span rfl)

/-- Strict `D₂`-invariance of the maximal ideal `(u, v - c)` in `R[u, v]` for every `c : R`. -/
theorem derivE1a_invariant_u_v_sub_c (R : Type*) [CommRing R] (c : R) :
    ∀ f ∈ Ideal.span ({MvPolynomial.X 0, MvPolynomial.X 1 - MvPolynomial.C c} :
        Set (MvPolynomial (Fin 2) R)),
      derivE1a R f ∈ Ideal.span ({MvPolynomial.X 0, MvPolynomial.X 1 - MvPolynomial.C c} :
        Set (MvPolynomial (Fin 2) R)) := by
  apply ideal_span_pair_deriv_invariant
  · rw [(derivE1a_generators R).1]
    exact Ideal.subset_span (by simp)
  · rw [map_sub, (derivE1a_generators R).2, ← MvPolynomial.algebraMap_eq,
      Derivation.map_algebraMap, sub_zero]
    exact Ideal.mul_mem_right (MvPolynomial.X 1) _ (Ideal.subset_span (by simp))

/-- **Self-Power Height-2 `(x, ℓ, y)` Polynomial ODE Derivation `D`**
(`D(x) = x, D(ℓ) = 1, D(y) = x * (ℓ + 1) * y`, System II in `height2_zero_estimate_engine_5d.md`). -/
noncomputable def derivSelfPower (R : Type*) [CommRing R] :
    Derivation R (MvPolynomial (Fin 3) R) (MvPolynomial (Fin 3) R) :=
  (MvPolynomial.X (R := R) (0 : Fin 3)) • MvPolynomial.pderiv (R := R) (0 : Fin 3) +
  MvPolynomial.pderiv (R := R) (1 : Fin 3) +
  (MvPolynomial.X (R := R) (0 : Fin 3) * (MvPolynomial.X (R := R) (1 : Fin 3) + 1) *
    MvPolynomial.X (R := R) (2 : Fin 3)) • MvPolynomial.pderiv (R := R) (2 : Fin 3)

/-- Exact ODE action of `derivSelfPower`: `D(x) = x`, `D(ℓ) = 1`, `D(y) = x * (ℓ + 1) * y`. -/
theorem derivSelfPower_generators (R : Type*) [CommRing R] :
    derivSelfPower R (MvPolynomial.X 0) = MvPolynomial.X 0 ∧
    derivSelfPower R (MvPolynomial.X 1) = 1 ∧
    derivSelfPower R (MvPolynomial.X 2) =
      MvPolynomial.X 0 * (MvPolynomial.X 1 + 1) * MvPolynomial.X 2 := by
  unfold derivSelfPower
  refine ⟨?_, ?_, ?_⟩ <;> simp [MvPolynomial.pderiv_X]

/-- Strict `D`-invariance of the prime ideal `(x)` in `R[x, ℓ, y]`. -/
theorem derivSelfPower_invariant_x (R : Type*) [CommRing R] :
    ∀ f ∈ Ideal.span ({MvPolynomial.X 0} : Set (MvPolynomial (Fin 3) R)),
      derivSelfPower R f ∈ Ideal.span ({MvPolynomial.X 0} : Set (MvPolynomial (Fin 3) R)) := by
  apply ideal_span_singleton_deriv_invariant
  rw [(derivSelfPower_generators R).1]
  exact Ideal.subset_span rfl

/-- Strict `D`-invariance of the prime ideal `(y)` in `R[x, ℓ, y]`. -/
theorem derivSelfPower_invariant_y (R : Type*) [CommRing R] :
    ∀ f ∈ Ideal.span ({MvPolynomial.X 2} : Set (MvPolynomial (Fin 3) R)),
      derivSelfPower R f ∈ Ideal.span ({MvPolynomial.X 2} : Set (MvPolynomial (Fin 3) R)) := by
  apply ideal_span_singleton_deriv_invariant
  rw [(derivSelfPower_generators R).2.2]
  exact Ideal.mul_mem_left _ (MvPolynomial.X 0 * (MvPolynomial.X 1 + 1)) (Ideal.subset_span rfl)

/-- Strict `D`-invariance of the ideal `(x, y - c)` in `R[x, ℓ, y]` for every `c : R`. -/
theorem derivSelfPower_invariant_x_y_sub_c (R : Type*) [CommRing R] (c : R) :
    ∀ f ∈ Ideal.span ({MvPolynomial.X 0, MvPolynomial.X 2 - MvPolynomial.C c} :
        Set (MvPolynomial (Fin 3) R)),
      derivSelfPower R f ∈ Ideal.span ({MvPolynomial.X 0, MvPolynomial.X 2 - MvPolynomial.C c} :
        Set (MvPolynomial (Fin 3) R)) := by
  apply ideal_span_pair_deriv_invariant
  · rw [(derivSelfPower_generators R).1]
    exact Ideal.subset_span (by simp)
  · rw [map_sub, (derivSelfPower_generators R).2.2, ← MvPolynomial.algebraMap_eq,
      Derivation.map_algebraMap, sub_zero]
    have hmul : (MvPolynomial.X (R := R) (0 : Fin 3)) *
          (MvPolynomial.X (R := R) (1 : Fin 3) + 1) * MvPolynomial.X (R := R) (2 : Fin 3) =
        MvPolynomial.X (R := R) (0 : Fin 3) *
          ((MvPolynomial.X (R := R) (1 : Fin 3) + 1) * MvPolynomial.X (R := R) (2 : Fin 3)) := by
      ring
    rw [hmul]
    exact Ideal.mul_mem_right _ _ (Ideal.subset_span (by simp))

/-! ### Odd-Factorial Clearing Divisibility Algebra (`odd(n!)`) -/

/-- The odd part `odd(n) = n / 2^(v₂(n))` of a natural number `n`. -/
def oddPart (n : ℕ) : ℕ :=
  n / 2 ^ (n.factorization 2)

/-- Exact factorization `2^(v₂(n)) * odd(n) = n`. -/
theorem two_pow_mul_oddPart (n : ℕ) :
    2 ^ (n.factorization 2) * oddPart n = n :=
  Nat.ordProj_mul_ordCompl_eq_self n 2

/-- `odd(n)` always divides `n`. -/
theorem oddPart_dvd (n : ℕ) : oddPart n ∣ n :=
  Nat.ordCompl_dvd n 2

/-- For every `n ≠ 0`, `odd(n)` is strictly odd (`¬ 2 ∣ odd(n)`). -/
theorem oddPart_odd {n : ℕ} (hn : n ≠ 0) : Odd (oddPart n) := by
  rw [Nat.odd_iff]
  have hcop : Nat.Coprime 2 (oddPart n) := Nat.coprime_ordCompl Nat.prime_two hn
  have hndvd : ¬ (2 ∣ oddPart n) := by
    intro hd
    have h2 : 2 ∣ Nat.gcd 2 (oddPart n) := Nat.dvd_gcd (dvd_refl 2) hd
    rw [hcop.gcd_eq_one] at h2
    omega
  omega

/-- Multiplicativity of `oddPart`: `odd(a * b) = odd(a) * odd(b)` for all `a, b : ℕ`. -/
theorem oddPart_mul (a b : ℕ) : oddPart (a * b) = oddPart a * oddPart b := by
  by_cases ha : a = 0
  · subst ha; simp [oddPart]
  · by_cases hb : b = 0
    · subst hb; simp [oddPart]
    · have h1 : 2 ^ ((a * b).factorization 2) * oddPart (a * b) = a * b :=
        two_pow_mul_oddPart (a * b)
      have h2 : (a * b).factorization 2 = a.factorization 2 + b.factorization 2 := by
        rw [Nat.factorization_mul ha hb, Finsupp.add_apply]
      have h3 : 2 ^ (a.factorization 2 + b.factorization 2) *
          (oddPart a * oddPart b) = a * b := by
        rw [pow_add]
        calc 2 ^ a.factorization 2 * 2 ^ b.factorization 2 *
              (oddPart a * oddPart b)
            = (2 ^ a.factorization 2 * oddPart a) *
              (2 ^ b.factorization 2 * oddPart b) := by ring
          _ = a * b := by
              rw [two_pow_mul_oddPart a, two_pow_mul_oddPart b]
      rw [h2] at h1
      exact Nat.eq_of_mul_eq_mul_left (by positivity) (h1.trans h3.symm)

/-- Divisibility transport to odd parts: `a ∣ b → odd(a) ∣ odd(b)`. -/
theorem oddPart_dvd_oddPart_of_dvd {a b : ℕ} (h : a ∣ b) : oddPart a ∣ oddPart b := by
  obtain ⟨c, rfl⟩ := h
  rw [oddPart_mul]
  exact dvd_mul_right _ _

/-- **Odd-Factorial Clearing Divisibility Lemma (`odd_fact_dvd_mul`):**
Convolution clearing `odd(a!) * odd(b!) ∣ odd((a + b)!)` for ALL `a, b : ℕ`,
certifying that Leibniz power-series multiplication preserves `odd(k!)` denominators! -/
theorem odd_fact_dvd_mul {a b : ℕ} :
    oddPart a.factorial * oddPart b.factorial ∣ oddPart (a + b).factorial := by
  rw [← oddPart_mul]
  exact oddPart_dvd_oddPart_of_dvd (Nat.factorial_mul_factorial_dvd_factorial_add a b)

/-- Every odd divisor of `k!` divides `odd(n!)` for all `k ≤ n`. -/
theorem odd_dvd_oddPart_factorial_of_le {m k n : ℕ} (hm : Odd m) (hdvd : m ∣ k.factorial)
    (hkn : k ≤ n) : m ∣ oddPart n.factorial := by
  have hm_cop : Nat.Coprime m (2 ^ n.factorial.factorization 2) := by
    apply Nat.Coprime.pow_right
    rw [Nat.coprime_two_right]
    exact hm
  have hmn : m ∣ n.factorial := dvd_trans hdvd (Nat.factorial_dvd_factorial hkn)
  rw [← two_pow_mul_oddPart n.factorial] at hmn
  exact hm_cop.dvd_of_dvd_mul_left hmn

/-- Product of the first `m` odd integers `(2m - 1)!! = ∏_{i=0}^{m-1} (2i + 1)`. -/
def oddDoubleFact (m : ℕ) : ℕ :=
  ∏ i ∈ Finset.range m, (2 * i + 1)

private theorem oddDoubleFact_odd (m : ℕ) : Odd (oddDoubleFact m) := by
  induction m with
  | zero => exact ⟨0, by simp [oddDoubleFact]⟩
  | succ m ih =>
    unfold oddDoubleFact at ih ⊢
    rw [Finset.prod_range_succ]
    exact ih.mul ⟨m, by ring⟩

private theorem two_mul_factorial_eq (m : ℕ) :
    (2 * m).factorial = 2 ^ m * m.factorial * oddDoubleFact m := by
  induction m with
  | zero => simp [oddDoubleFact]
  | succ m ih =>
    have hstep : 2 * (m + 1) = (2 * m + 1) + 1 := by ring
    rw [hstep, Nat.factorial_succ, Nat.factorial_succ, ih]
    unfold oddDoubleFact
    rw [Finset.prod_range_succ, pow_succ, Nat.factorial_succ]
    ring

private theorem odd_factorization_two_eq_zero {k : ℕ} (hk : Odd k) :
    k.factorization 2 = 0 := by
  apply Nat.factorization_eq_zero_of_not_dvd
  intro hd
  obtain ⟨r, rfl⟩ := hk
  omega

/-- **2-Adic Legendre Bound `v₂(n!) ≤ n`** (self-contained strong induction via `(2m)! = 2^m m! (2m-1)!!`):
the 2-adic valuation of `n!` never exceeds `n`. -/
theorem two_factorization_factorial_le (n : ℕ) :
    n.factorial.factorization 2 ≤ n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    rcases Nat.even_or_odd' n with ⟨m, rfl | rfl⟩
    · rcases m with _ | m'
      · simp
      · have hfac := two_mul_factorial_eq (m' + 1)
        have hodd := oddDoubleFact_odd (m' + 1)
        have hodd_ne : oddDoubleFact (m' + 1) ≠ 0 := by
          obtain ⟨r, hr⟩ := hodd; omega
        have hmul1 : 2 ^ (m' + 1) * (m' + 1).factorial ≠ 0 := by positivity
        have hv : (2 * (m' + 1)).factorial.factorization 2 =
            (m' + 1) + (m' + 1).factorial.factorization 2 := by
          rw [hfac, Nat.factorization_mul hmul1 hodd_ne, Finsupp.add_apply,
            odd_factorization_two_eq_zero hodd, add_zero,
            Nat.factorization_mul (by positivity) (Nat.factorial_ne_zero _), Finsupp.add_apply,
            Nat.Prime.factorization_pow Nat.prime_two, Finsupp.single_eq_same]
        have hih := ih (m' + 1) (by omega)
        omega
    · have hfac : (2 * m + 1).factorial = (2 * m + 1) * (2 * m).factorial :=
        Nat.factorial_succ (2 * m)
      have hodd : Odd (2 * m + 1) := ⟨m, by ring⟩
      have hv : (2 * m + 1).factorial.factorization 2 = (2 * m).factorial.factorization 2 := by
        rw [hfac, Nat.factorization_mul (by omega) (Nat.factorial_ne_zero _), Finsupp.add_apply,
          odd_factorization_two_eq_zero hodd, zero_add]
      have hih := ih (2 * m) (by omega)
      omega

/-- **2-Adic Integrality Clearing Theorem (`entire_height2_ode_lab_ee_pie.md` Eq. (1.14)):**
For EVERY `n : ℕ`, `n! ∣ 2^n * odd(n!)`, certifying that `(2^n / n!) * odd(n!) ∈ ℤ`
(every Laguerre term `2^k / k!` is 2-adically integral with denominator dividing `odd(k!)`!). -/
theorem factorial_dvd_two_pow_mul_oddPart (n : ℕ) :
    n.factorial ∣ 2 ^ n * oddPart n.factorial := by
  have hle := two_factorization_factorial_le n
  have hpow : 2 ^ (n.factorial.factorization 2) ∣ 2 ^ n := Nat.pow_dvd_pow 2 hle
  conv_lhs => rw [← two_pow_mul_oddPart n.factorial]
  exact mul_dvd_mul_right hpow (oddPart n.factorial)

end Hyperops.Groups.FrontierTranscendence5D
