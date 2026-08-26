import Hyperops.Char.Interfaces

/-!
# Theorem 4 — Lemma R (asymptotic nonvanishing of the first-strip residual)

Informal source: `theorems/characterization.md` §6 Step 4.

With `Psi g x = log x · g (log x / x)` and `g w = w^K · g₁ w` near `0` (`g₁ 0 = h ≠ 0`,
`K ≥ 1`), the first-strip residual at the locus point `a = x`, `b = x/(x-1)`,
`c = a·b = x²/(x-1)` is eventually nonzero.

Proof shape. In the variable `σ = log u` one has `Psi g u = resG g₁ K (log u)` where
`resG g₁ K σ = σ^{K+1} e^{-Kσ} g₁ (σ e^{-σ})`. Since `log c = log a + log b`, writing
`s = log x` and `η = log (x/(x-1)) ∈ [e^{-s}, 2e^{-s}]` the residual becomes
`resG s + resG η - resG (s+η)`. The mean value theorem turns `resG s - resG (s+η)` into
`-η · resG' ξ` with `resG' σ = σ^{K+1} e^{-Kσ} · resD g₁ K σ` and `resD → -(K·h)`, so that
term is `≍ K·h·s^{K+1} e^{-(K+1)s}`, while `resG η = O(e^{-(K+1)s})` is smaller once
`s^{K+1}` beats the constant.  Numerics: `scratch/residual_numerics.txt`.
-/

namespace Hyperops.Char

open Filter Real Set
open scoped Topology

/-- `resV σ = σ · e^{-σ}`: the value of `log x / x` at `x = e^σ`. -/
noncomputable def resV (σ : ℝ) : ℝ := σ * Real.exp (-σ)

/-- `resG g₁ K σ = σ^{K+1} e^{-Kσ} g₁ (resV σ)`: the value of `Psi g` at `x = e^σ`
once `g w = w^K g₁ w` is substituted. -/
noncomputable def resG (g₁ : ℝ → ℝ) (K : ℕ) (σ : ℝ) : ℝ :=
  σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ)) * g₁ (resV σ)

/-- The derivative of `resG` normalised by `σ^{K+1} e^{-Kσ}`. Tends to `-(K·h)`. -/
noncomputable def resD (g₁ : ℝ → ℝ) (K : ℕ) (σ : ℝ) : ℝ :=
  (((K : ℝ) + 1) / σ - (K : ℝ)) * g₁ (resV σ)
    + (1 - σ) * Real.exp (-σ) * deriv g₁ (resV σ)

theorem resV_tendsto : Tendsto resV atTop (𝓝 0) := by
  change Tendsto (fun σ : ℝ => σ * Real.exp (-σ)) atTop (𝓝 0)
  simpa using tendsto_pow_mul_exp_neg_atTop_nhds_zero 1

theorem resV_nonneg {σ : ℝ} (hσ : 0 ≤ σ) : 0 ≤ resV σ :=
  mul_nonneg hσ (Real.exp_pos _).le

theorem hasDerivAt_resV (σ : ℝ) : HasDerivAt resV ((1 - σ) * Real.exp (-σ)) σ := by
  have h1 : HasDerivAt (fun σ : ℝ => Real.exp (-σ)) (Real.exp (-σ) * (-1)) σ :=
    HasDerivAt.exp ((hasDerivAt_id σ).neg)
  have hid : HasDerivAt (fun x : ℝ => x) 1 σ := hasDerivAt_id σ
  have h2 : HasDerivAt (fun x : ℝ => x * Real.exp (-x))
      (1 * Real.exp (-σ) + σ * (Real.exp (-σ) * (-1))) σ := hid.mul h1
  have heq : (1 : ℝ) * Real.exp (-σ) + σ * (Real.exp (-σ) * (-1))
      = (1 - σ) * Real.exp (-σ) := by ring
  rw [heq] at h2
  exact h2

theorem hasDerivAt_resG (g₁ : ℝ → ℝ) (K : ℕ) {σ : ℝ} (hσ : σ ≠ 0)
    (hd : DifferentiableAt ℝ g₁ (resV σ)) :
    HasDerivAt (resG g₁ K) (σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ)) * resD g₁ K σ) σ := by
  have hP : HasDerivAt (fun x : ℝ => x ^ (K + 1)) ((↑(K + 1) : ℝ) * σ ^ K) σ := by
    simpa using hasDerivAt_pow (K + 1) σ
  have hlin0 : HasDerivAt (fun x : ℝ => -((K : ℝ) * x)) (-((K : ℝ) * 1)) σ :=
    ((hasDerivAt_id σ).const_mul ((K : ℝ))).neg
  rw [mul_one] at hlin0
  have hE : HasDerivAt (fun x : ℝ => Real.exp (-((K : ℝ) * x)))
      (Real.exp (-((K : ℝ) * σ)) * (-(K : ℝ))) σ := HasDerivAt.exp hlin0
  have hG : HasDerivAt (fun x : ℝ => g₁ (resV x))
      (deriv g₁ (resV σ) * ((1 - σ) * Real.exp (-σ))) σ :=
    (hd.hasDerivAt).comp σ (hasDerivAt_resV σ)
  have h : HasDerivAt (fun x : ℝ => x ^ (K + 1) * Real.exp (-((K : ℝ) * x)) * g₁ (resV x))
      (((↑(K + 1) : ℝ) * σ ^ K * Real.exp (-((K : ℝ) * σ))
          + σ ^ (K + 1) * (Real.exp (-((K : ℝ) * σ)) * (-(K : ℝ)))) * g₁ (resV σ)
        + σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ))
            * (deriv g₁ (resV σ) * ((1 - σ) * Real.exp (-σ)))) σ := (hP.mul hE).mul hG
  have heq : ((↑(K + 1) : ℝ) * σ ^ K * Real.exp (-((K : ℝ) * σ))
          + σ ^ (K + 1) * (Real.exp (-((K : ℝ) * σ)) * (-(K : ℝ)))) * g₁ (resV σ)
        + σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ))
            * (deriv g₁ (resV σ) * ((1 - σ) * Real.exp (-σ)))
      = σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ)) * resD g₁ K σ := by
    simp only [resD]
    push_cast
    field_simp
    ring
  rw [heq] at h
  exact h

theorem resV_le_self {w : ℝ} (hw : 0 ≤ w) : resV w ≤ w := by
  have : Real.exp (-w) ≤ 1 := Real.exp_le_one_iff.mpr (by linarith)
  calc resV w = w * Real.exp (-w) := rfl
    _ ≤ w * 1 := by nlinarith [Real.exp_pos (-w)]
    _ = w := mul_one w

/-- `Psi g u` is `resG g₁ K (log u)` wherever the factorisation `g w = w^K g₁ w` applies. -/
theorem psi_eq_resG (g g₁ : ℝ → ℝ) (K : ℕ) {u : ℝ} (hu : 0 < u)
    (hfacu : g (resV (Real.log u)) = resV (Real.log u) ^ K * g₁ (resV (Real.log u))) :
    Psi g u = resG g₁ K (Real.log u) := by
  have hexp : Real.exp (-Real.log u) = u⁻¹ := by rw [Real.exp_neg, Real.exp_log hu]
  have hlog : Real.log u / u = resV (Real.log u) := by
    simp only [resV, hexp]; ring
  have hKe : Real.exp (-((K : ℝ) * Real.log u)) = (u⁻¹) ^ K := by
    rw [← hexp, ← Real.exp_nat_mul]; ring_nf
  rw [Psi, hlog, hfacu, resG]
  simp only [resV, hexp, hKe]
  ring

/-- The normalised derivative tends to `-(K·h)`. -/
theorem resD_tendsto (g₁ : ℝ → ℝ) (K : ℕ) (h : ℝ) (hg₁ : AnalyticAt ℝ g₁ 0) (hg₁0 : g₁ 0 = h) :
    Tendsto (resD g₁ K) atTop (𝓝 (-((K : ℝ) * h))) := by
  have hc : Tendsto (fun σ : ℝ => g₁ (resV σ)) atTop (𝓝 h) := by
    have := (hg₁.continuousAt.tendsto).comp resV_tendsto
    rwa [hg₁0] at this
  have hd : Tendsto (fun σ : ℝ => deriv g₁ (resV σ)) atTop (𝓝 (deriv g₁ 0)) :=
    (hg₁.deriv.continuousAt.tendsto).comp resV_tendsto
  have h1 : Tendsto (fun σ : ℝ => ((K : ℝ) + 1) / σ - (K : ℝ)) atTop (𝓝 (0 - (K : ℝ))) :=
    (Filter.Tendsto.div_atTop tendsto_const_nhds tendsto_id).sub tendsto_const_nhds
  have h2 : Tendsto (fun σ : ℝ => (1 - σ) * Real.exp (-σ)) atTop (𝓝 0) := by
    have : Tendsto (fun σ : ℝ => Real.exp (-σ) - resV σ) atTop (𝓝 (0 - 0)) :=
      Real.tendsto_exp_neg_atTop_nhds_zero.sub resV_tendsto
    have heq : (fun σ : ℝ => Real.exp (-σ) - resV σ) = fun σ : ℝ => (1 - σ) * Real.exp (-σ) := by
      funext σ; simp only [resV]; ring
    rw [heq] at this; simpa using this
  have hfin := (h1.mul hc).add (h2.mul hd)
  have hfun : resD g₁ K = fun σ : ℝ => (((K : ℝ) + 1) / σ - (K : ℝ)) * g₁ (resV σ)
      + (1 - σ) * Real.exp (-σ) * deriv g₁ (resV σ) := rfl
  rw [hfun]
  convert hfin using 1
  ring_nf

/-- The quantitative heart of Lemma R, in the variable `σ = log x`: with `s = log x`
and `η = log (x/(x-1))`, the residual is `resG s + resG η - resG (s+η)`, whose leading
term `≈ K·h·s^{K+1}e^{-(K+1)s}` dominates the `O(e^{-(K+1)s})` term `resG η`. -/
theorem resG_residual_ne_zero (g₁ : ℝ → ℝ) (K : ℕ) (h ε s η : ℝ)
    (hs1 : 1 ≤ s) (hη0 : 0 < η) (hη1 : η ≤ 1)
    (hηlow : Real.exp (-s) ≤ η) (hηup : η ≤ 2 * Real.exp (-s))
    (hdiffε : ∀ w : ℝ, |w| < ε → DifferentiableAt ℝ g₁ w)
    (hV : ∀ σ : ℝ, s ≤ σ → |resV σ| < ε)
    (hD : ∀ σ : ℝ, s ≤ σ → (K : ℝ) * |h| / 2 < |resD g₁ K σ|)
    (hgη : |g₁ (resV η)| ≤ |h| + 1)
    (hkey : 2 ^ (K + 1) * (|h| + 1)
        < s ^ (K + 1) * Real.exp (-(K : ℝ)) * ((K : ℝ) * |h| / 2)) :
    resG g₁ K s + resG g₁ K η - resG g₁ K (s + η) ≠ 0 := by
  have hKn : (0 : ℝ) ≤ (K : ℝ) := Nat.cast_nonneg K
  have hspos : (0 : ℝ) < s := by linarith
  have hlt : s < s + η := by linarith
  have hexps : (0 : ℝ) < Real.exp (-s) := Real.exp_pos _
  -- (1) mean value theorem on `[s, s+η]`
  have hD' : ∀ σ ∈ Set.Icc s (s + η),
      HasDerivAt (resG g₁ K) (σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ)) * resD g₁ K σ) σ := by
    intro σ hσ
    exact hasDerivAt_resG g₁ K (ne_of_gt (by linarith [hσ.1])) (hdiffε _ (hV σ hσ.1))
  have hcont : ContinuousOn (resG g₁ K) (Set.Icc s (s + η)) := fun σ hσ =>
    ((hD' σ hσ).continuousAt).continuousWithinAt
  obtain ⟨ξ, hξ, hslope⟩ := exists_hasDerivAt_eq_slope (resG g₁ K)
    (fun σ => σ ^ (K + 1) * Real.exp (-((K : ℝ) * σ)) * resD g₁ K σ) hlt hcont
    (fun σ hσ => hD' σ (Set.Ioo_subset_Icc_self hσ))
  have hden : s + η - s = η := by ring
  rw [hden] at hslope
  have hdiffG : resG g₁ K (s + η) - resG g₁ K s
      = η * (ξ ^ (K + 1) * Real.exp (-((K : ℝ) * ξ)) * resD g₁ K ξ) := by
    rw [hslope]; field_simp
  -- (2) lower bound for the mean-value term
  have hξ1 : s ≤ ξ := le_of_lt hξ.1
  have hξ2 : ξ ≤ s + η := le_of_lt hξ.2
  have hξpos : (0 : ℝ) < ξ := by linarith
  have hpowξ : s ^ (K + 1) ≤ ξ ^ (K + 1) := by gcongr
  have hexpξ : Real.exp (-((K : ℝ) * s)) * Real.exp (-(K : ℝ))
      ≤ Real.exp (-((K : ℝ) * ξ)) := by
    rw [← Real.exp_add]
    apply Real.exp_le_exp.mpr
    nlinarith
  have hQ0 : (0 : ℝ) ≤ s ^ (K + 1) * (Real.exp (-((K : ℝ) * s)) * Real.exp (-(K : ℝ))) := by
    positivity
  have hQ : s ^ (K + 1) * (Real.exp (-((K : ℝ) * s)) * Real.exp (-(K : ℝ)))
      ≤ ξ ^ (K + 1) * Real.exp (-((K : ℝ) * ξ)) :=
    mul_le_mul hpowξ hexpξ (by positivity) (by positivity)
  have hBD : (K : ℝ) * |h| / 2 ≤ |resD g₁ K ξ| := le_of_lt (hD ξ hξ1)
  have hB0 : (0 : ℝ) ≤ (K : ℝ) * |h| / 2 := by positivity
  have habs : |resG g₁ K (s + η) - resG g₁ K s|
      = η * (ξ ^ (K + 1) * Real.exp (-((K : ℝ) * ξ))) * |resD g₁ K ξ| := by
    rw [hdiffG, abs_mul, abs_mul, abs_of_pos hη0,
      abs_of_pos (mul_pos (pow_pos hξpos _) (Real.exp_pos _))]
    ring
  have hlow : Real.exp (-s) * (s ^ (K + 1) * (Real.exp (-((K : ℝ) * s)) * Real.exp (-(K : ℝ))))
      * ((K : ℝ) * |h| / 2) ≤ |resG g₁ K (s + η) - resG g₁ K s| := by
    rw [habs]
    exact mul_le_mul (mul_le_mul hηlow hQ hQ0 hη0.le) hBD hB0
      (mul_nonneg hη0.le (mul_nonneg (pow_pos hξpos _).le (Real.exp_pos _).le))
  -- (3) upper bound for the small term
  have hexpK : Real.exp (-s) ^ K = Real.exp (-((K : ℝ) * s)) := by
    rw [← Real.exp_nat_mul]; ring_nf
  have hup : |resG g₁ K η|
      ≤ 2 ^ (K + 1) * (|h| + 1) * (Real.exp (-s) * Real.exp (-((K : ℝ) * s))) := by
    have h1 : |resG g₁ K η| = η ^ (K + 1) * Real.exp (-((K : ℝ) * η)) * |g₁ (resV η)| := by
      rw [resG, abs_mul,
        abs_of_pos (show (0:ℝ) < η ^ (K + 1) * Real.exp (-((K : ℝ) * η)) by positivity)]
    have h2 : η ^ (K + 1) ≤ (2 * Real.exp (-s)) ^ (K + 1) := by gcongr
    have h3 : Real.exp (-((K : ℝ) * η)) ≤ 1 := Real.exp_le_one_iff.mpr (by nlinarith)
    have h4 : (2 * Real.exp (-s)) ^ (K + 1)
        = 2 ^ (K + 1) * (Real.exp (-s) * Real.exp (-((K : ℝ) * s))) := by
      rw [mul_pow, pow_succ, ← hexpK]; ring
    rw [h1]
    calc η ^ (K + 1) * Real.exp (-((K : ℝ) * η)) * |g₁ (resV η)|
        ≤ (2 * Real.exp (-s)) ^ (K + 1) * 1 * (|h| + 1) := by
          refine mul_le_mul ?_ hgη (abs_nonneg _) (by positivity)
          exact mul_le_mul h2 h3 (Real.exp_pos _).le (by positivity)
      _ = 2 ^ (K + 1) * (|h| + 1) * (Real.exp (-s) * Real.exp (-((K : ℝ) * s))) := by
          rw [h4]; ring
  -- (4) conclude
  intro hzero
  have heq : resG g₁ K (s + η) - resG g₁ K s = resG g₁ K η := by linarith
  rw [heq] at hlow
  have hpos : (0 : ℝ) < Real.exp (-s) * Real.exp (-((K : ℝ) * s)) := by positivity
  have hcmp : 2 ^ (K + 1) * (|h| + 1) * (Real.exp (-s) * Real.exp (-((K : ℝ) * s)))
      < Real.exp (-s) * (s ^ (K + 1) * (Real.exp (-((K : ℝ) * s)) * Real.exp (-(K : ℝ))))
        * ((K : ℝ) * |h| / 2) := by
    have h6 := mul_lt_mul_of_pos_right hkey hpos
    calc 2 ^ (K + 1) * (|h| + 1) * (Real.exp (-s) * Real.exp (-((K : ℝ) * s)))
        = 2 ^ (K + 1) * (|h| + 1) * (Real.exp (-s) * Real.exp (-((K : ℝ) * s))) := rfl
      _ < s ^ (K + 1) * Real.exp (-(K : ℝ)) * ((K : ℝ) * |h| / 2)
            * (Real.exp (-s) * Real.exp (-((K : ℝ) * s))) := h6
      _ = Real.exp (-s) * (s ^ (K + 1) * (Real.exp (-((K : ℝ) * s)) * Real.exp (-(K : ℝ))))
            * ((K : ℝ) * |h| / 2) := by ring
  linarith [le_trans hlow hup]

theorem res_threshold (C B : ℝ) (hC : 0 < C) (hB : 0 < B) (K : ℕ) (σ : ℝ)
    (hσ : 1 + C * Real.exp ((K : ℝ)) / B ≤ σ) (hσ1 : 1 ≤ σ) :
    C < σ ^ (K + 1) * Real.exp (-(K : ℝ)) * B := by
  have hpow : σ ≤ σ ^ (K + 1) := le_self_pow₀ hσ1 (Nat.succ_ne_zero K)
  have hAe : 0 < Real.exp (-(K : ℝ)) := Real.exp_pos _
  have hee : Real.exp ((K : ℝ)) * Real.exp (-(K : ℝ)) = 1 := by rw [← Real.exp_add]; simp
  have h1 : (1 + C * Real.exp ((K : ℝ)) / B) * (Real.exp (-(K : ℝ)) * B)
      = Real.exp (-(K : ℝ)) * B + C := by
    field_simp
    nlinarith [hee]
  nlinarith [mul_pos hAe hB]

theorem residual_ne_zero (g g₁ : ℝ → ℝ) (K : ℕ) (hK : 1 ≤ K) (h : ℝ) (hh : h ≠ 0)
    (hg₁ : AnalyticAt ℝ g₁ 0) (hg₁0 : g₁ 0 = h)
    (hfac : ∀ᶠ w in nhds (0 : ℝ), g w = w ^ K * g₁ w) :
    ∀ᶠ x in Filter.atTop,
      Psi g x + Psi g (x / (x - 1)) - Psi g (x ^ 2 / (x - 1)) ≠ 0 := by
  have hKr1 : (1 : ℝ) ≤ (K : ℝ) := by exact_mod_cast hK
  have hKpos : (0 : ℝ) < (K : ℝ) := by linarith
  have hA : 0 < |h| := abs_pos.mpr hh
  have hCpos : (0 : ℝ) < 2 ^ (K + 1) * (|h| + 1) := by positivity
  have hBpos : (0 : ℝ) < (K : ℝ) * |h| / 2 := by positivity
  -- a neighbourhood of `0` on which `g` factorises, `g₁` is differentiable and bounded
  have hdiff : ∀ᶠ w in 𝓝 (0 : ℝ), DifferentiableAt ℝ g₁ w := by
    filter_upwards [hg₁.eventually_analyticAt] with w hw using hw.differentiableAt
  have hbdd : ∀ᶠ w in 𝓝 (0 : ℝ), |g₁ w| < |h| + 1 := by
    have h0 : Tendsto (fun w : ℝ => |g₁ w|) (𝓝 (0 : ℝ)) (𝓝 |h|) := by
      have := hg₁.continuousAt.tendsto
      rw [hg₁0] at this
      exact this.abs
    exact h0.eventually_lt_const (by linarith)
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.mp (hfac.and (hdiff.and hbdd))
  have hball' : ∀ w : ℝ, |w| < ε →
      g w = w ^ K * g₁ w ∧ DifferentiableAt ℝ g₁ w ∧ |g₁ w| < |h| + 1 := fun w hw =>
    hball (by simpa [Real.dist_eq] using hw)
  -- thresholds in the `σ = log x` variable
  obtain ⟨S₁, hS₁⟩ : ∃ S₁ : ℝ, ∀ σ ≥ S₁, (K : ℝ) * |h| / 2 < |resD g₁ K σ| := by
    have h0 : Tendsto (fun σ : ℝ => |resD g₁ K σ|) atTop (𝓝 ((K : ℝ) * |h|)) := by
      have := (resD_tendsto g₁ K h hg₁ hg₁0).abs
      rwa [abs_neg, abs_mul, abs_of_nonneg hKpos.le] at this
    exact eventually_atTop.mp (h0.eventually_const_lt (by nlinarith [mul_pos hKpos hA]))
  obtain ⟨S₂, hS₂⟩ : ∃ S₂ : ℝ, ∀ σ ≥ S₂, |resV σ| < ε := by
    have h0 : Tendsto (fun σ : ℝ => |resV σ|) atTop (𝓝 0) := by simpa using resV_tendsto.abs
    exact eventually_atTop.mp (h0.eventually_lt_const hε)
  obtain ⟨S₃, hS₃⟩ : ∃ S₃ : ℝ, ∀ σ ≥ S₃, 2 * Real.exp (-σ) < ε := by
    have h0 : Tendsto (fun σ : ℝ => 2 * Real.exp (-σ)) atTop (𝓝 0) := by
      simpa using Real.tendsto_exp_neg_atTop_nhds_zero.const_mul (2 : ℝ)
    exact eventually_atTop.mp (h0.eventually_lt_const hε)
  set S₄ : ℝ := 1 + 2 ^ (K + 1) * (|h| + 1) * Real.exp ((K : ℝ)) / ((K : ℝ) * |h| / 2) with hS₄def
  obtain ⟨S₀, hb1, hb2, hb3, hb4, hb5⟩ :
      ∃ S₀ : ℝ, S₁ ≤ S₀ ∧ S₂ ≤ S₀ ∧ S₃ ≤ S₀ ∧ S₄ ≤ S₀ ∧ (1 : ℝ) ≤ S₀ :=
    ⟨max (max S₁ S₂) (max S₃ (max S₄ 1)),
      le_max_of_le_left (le_max_left _ _), le_max_of_le_left (le_max_right _ _),
      le_max_of_le_right (le_max_left _ _),
      le_max_of_le_right (le_max_of_le_right (le_max_left _ _)),
      le_max_of_le_right (le_max_of_le_right (le_max_right _ _))⟩
  filter_upwards [eventually_ge_atTop (2 : ℝ),
    Real.tendsto_log_atTop.eventually_ge_atTop S₀] with x hx2 hxS
  have hx0 : (0 : ℝ) < x := by linarith
  have hxm : (0 : ℝ) < x - 1 := by linarith
  have hb0 : (0 : ℝ) < x / (x - 1) := div_pos hx0 hxm
  have hc0 : (0 : ℝ) < x ^ 2 / (x - 1) := div_pos (by positivity) hxm
  have hle1 : S₁ ≤ Real.log x := le_trans hb1 hxS
  have hle2 : S₂ ≤ Real.log x := le_trans hb2 hxS
  have hle3 : S₃ ≤ Real.log x := le_trans hb3 hxS
  have hle4 : S₄ ≤ Real.log x := le_trans hb4 hxS
  have hle5 : (1 : ℝ) ≤ Real.log x := le_trans hb5 hxS
  -- bounds on `η = log (x/(x-1))`
  have hexps : Real.exp (-Real.log x) = x⁻¹ := by rw [Real.exp_neg, Real.exp_log hx0]
  have hηlow : Real.exp (-Real.log x) ≤ Real.log (x / (x - 1)) := by
    have h0 : Real.log ((x - 1) / x) ≤ (x - 1) / x - 1 :=
      Real.log_le_sub_one_of_pos (div_pos hxm hx0)
    have h1 : Real.log ((x - 1) / x) = -Real.log (x / (x - 1)) := by
      rw [← Real.log_inv]; congr 1; field_simp
    have h2 : (x - 1) / x - 1 = -x⁻¹ := by field_simp; ring
    rw [h1, h2] at h0
    rw [hexps]; linarith
  have hηup : Real.log (x / (x - 1)) ≤ 2 * Real.exp (-Real.log x) := by
    have h0 : Real.log (x / (x - 1)) ≤ x / (x - 1) - 1 := Real.log_le_sub_one_of_pos hb0
    have h2 : x / (x - 1) - 1 = 1 / (x - 1) := by field_simp; ring
    have h3 : 2 * x⁻¹ - 1 / (x - 1) = (x - 2) / (x * (x - 1)) := by field_simp; ring
    have h4 : (0 : ℝ) ≤ (x - 2) / (x * (x - 1)) := div_nonneg (by linarith) (by positivity)
    rw [h2] at h0
    rw [hexps]; linarith
  have hη0 : (0 : ℝ) < Real.log (x / (x - 1)) := lt_of_lt_of_le (Real.exp_pos _) hηlow
  have hη1 : Real.log (x / (x - 1)) ≤ 1 := by
    have hxinv : x⁻¹ ≤ 1 / 2 := by
      have hi : 0 < x⁻¹ := inv_pos.mpr hx0
      have hc : x * x⁻¹ = 1 := mul_inv_cancel₀ hx0.ne'
      nlinarith
    have := hηup
    rw [hexps] at this
    linarith
  -- transport the three `Psi` values into `resG`
  have hV : ∀ σ : ℝ, Real.log x ≤ σ → |resV σ| < ε := fun σ hσ => hS₂ σ (le_trans hle2 hσ)
  have hDb : ∀ σ : ℝ, Real.log x ≤ σ → (K : ℝ) * |h| / 2 < |resD g₁ K σ| :=
    fun σ hσ => hS₁ σ (le_trans hle1 hσ)
  have hvη : |resV (Real.log (x / (x - 1)))| < ε := by
    have h1 : |resV (Real.log (x / (x - 1)))| ≤ Real.log (x / (x - 1)) := by
      rw [abs_of_nonneg (resV_nonneg hη0.le)]; exact resV_le_self hη0.le
    have h3 : 2 * Real.exp (-Real.log x) < ε := hS₃ _ hle3
    linarith
  have hlogc : Real.log (x ^ 2 / (x - 1)) = Real.log x + Real.log (x / (x - 1)) := by
    rw [show x ^ 2 / (x - 1) = x * (x / (x - 1)) by field_simp,
      Real.log_mul hx0.ne' hb0.ne']
  have hvc : |resV (Real.log (x ^ 2 / (x - 1)))| < ε := by
    rw [hlogc]; exact hV _ (by linarith)
  rw [psi_eq_resG g g₁ K hx0 (hball' _ (hV _ le_rfl)).1,
    psi_eq_resG g g₁ K hb0 (hball' _ hvη).1,
    psi_eq_resG g g₁ K hc0 (hball' _ hvc).1, hlogc]
  exact resG_residual_ne_zero g₁ K h ε (Real.log x) (Real.log (x / (x - 1)))
    hle5 hη0 hη1 hηlow hηup (fun w hw => (hball' w hw).2.1) hV hDb
    (le_of_lt (hball' _ hvη).2.2)
    (res_threshold _ _ hCpos hBpos K (Real.log x) (by rw [← hS₄def]; exact hle4) hle5)

end Hyperops.Char
