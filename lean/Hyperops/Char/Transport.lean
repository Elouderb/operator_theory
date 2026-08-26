import Hyperops.Char.Strip2

/-!
# Theorem 4, part 1b — Lemma A (transport)

Analyticity of `Φ` at `x = 1` together with the second-strip condition `L2` forces the
shape `Φ x = Φ 1 * x + log x * g (log x / x)` both near `1⁺` and for all large `x`.
-/

namespace Hyperops.Char

open Filter Topology

/-- `w t = t * exp (-t)`; on the level `x = exp t` one has `w t = log x / x`. -/
noncomputable def wfun (t : ℝ) : ℝ := t * Real.exp (-t)

theorem wfun_zero : wfun 0 = 0 := by simp [wfun]

theorem wfun_log (x : ℝ) (hx : 0 < x) : wfun (Real.log x) = Real.log x / x := by
  rw [wfun, Real.exp_neg, Real.exp_log hx]
  ring

theorem analyticAt_wfun : AnalyticAt ℝ wfun 0 := by
  have h : AnalyticAt ℝ (fun t : ℝ => t * Real.exp (-t)) 0 :=
    analyticAt_id.mul (AnalyticAt.rexp' analyticAt_id.neg)
  exact h

theorem hasDerivAt_wfun : HasDerivAt wfun 1 0 := by
  have h : HasDerivAt (fun t : ℝ => t * Real.exp (-t))
      (1 * Real.exp (-(0:ℝ)) + (0:ℝ) * (Real.exp (-(0:ℝ)) * (-1))) 0 :=
    (hasDerivAt_id (0:ℝ)).mul ((hasDerivAt_id (0:ℝ)).neg.exp)
  norm_num at h
  exact h

theorem deriv_wfun_zero : deriv wfun 0 = 1 := hasDerivAt_wfun.deriv

/-- **T4.**  `w` has an analytic local inverse at `0`, fixing `0`, which really is a
local left inverse. -/
theorem analytic_local_inverse_wfun :
    ∃ τ : ℝ → ℝ, AnalyticAt ℝ τ 0 ∧ τ 0 = 0 ∧ ∀ᶠ t in 𝓝 (0:ℝ), τ (wfun t) = t := by
  have hne : deriv wfun 0 ≠ 0 := by rw [deriv_wfun_zero]; norm_num
  set τ : ℝ → ℝ := analyticAt_wfun.hasStrictDerivAt.localInverse wfun (deriv wfun 0) 0 hne
    with hτ
  have hleft : ∀ᶠ t in 𝓝 (0:ℝ), τ (wfun t) = t :=
    HasStrictDerivAt.eventually_left_inverse (f := wfun) (f' := deriv wfun 0) (a := 0)
      analyticAt_wfun.hasStrictDerivAt hne
  have hτ0 : τ 0 = 0 := by
    have := hleft.self_of_nhds
    rwa [wfun_zero] at this
  have hana : AnalyticAt ℝ τ 0 := by
    have := analyticAt_wfun.analyticAt_localInverse hne
    rwa [wfun_zero] at this
  exact ⟨τ, hana, hτ0, hleft⟩

/-- **T3.**  An analytic germ vanishing at `0` factors as `t * K t` with `K` analytic
(`K = dslope F 0`). -/
theorem exists_factor (F : ℝ → ℝ) (hF : AnalyticAt ℝ F 0) (hF0 : F 0 = 0) :
    ∃ K : ℝ → ℝ, AnalyticAt ℝ K 0 ∧ ∀ t, F t = t * K t := by
  obtain ⟨p, hp⟩ := hF
  refine ⟨dslope F 0, (hp.has_fpower_series_dslope_fslope).analyticAt, fun t => ?_⟩
  have h := sub_smul_dslope_of_zero hF0 t
  simpa using h.symm

/-- **Lemma A (transport).**  Analyticity at `1` plus the second-strip condition give a
germ `g` analytic at `0` with `Φ x = Φ 1 * x + log x * g (log x / x)` both for all large
`x` and for `x` just above `1`. -/
theorem transport (Φ : ℝ → ℝ) (hΦ : AnalyticAt ℝ Φ 1) (hL2 : L2 Φ) :
    ∃ g : ℝ → ℝ, AnalyticAt ℝ g 0 ∧ ∃ X₀ δ : ℝ, 0 < δ ∧
      (∀ x, X₀ ≤ x → Φ x = Φ 1 * x + Psi g x) ∧
      (∀ x, 1 < x → x < 1 + δ → Φ x = Φ 1 * x + Psi g x) := by
  -- the normalised generator `Ψ = Φ - Φ 1 * id`
  have hΨ2 : L2 (fun x => Φ x - Φ 1 * x) := by
    intro a b ha hb hab
    have h := hL2 a b ha hb hab
    show b * (Φ a - Φ 1 * a) = Φ (a * b) - Φ 1 * (a * b)
    linear_combination h
  have hΨana : AnalyticAt ℝ (fun x => Φ x - Φ 1 * x) 1 :=
    hΦ.sub (analyticAt_const.mul analyticAt_id)
  -- `F t = Ψ (exp t)` is analytic at `0` and vanishes there
  have hFana : AnalyticAt ℝ (fun t : ℝ => Φ (Real.exp t) - Φ 1 * Real.exp t) 0 := by
    have h1 : AnalyticAt ℝ (fun x => Φ x - Φ 1 * x) (Real.exp 0) := by
      rw [Real.exp_zero]; exact hΨana
    exact h1.comp analyticAt_rexp
  have hF0 : (fun t : ℝ => Φ (Real.exp t) - Φ 1 * Real.exp t) 0 = 0 := by
    simp
  obtain ⟨K, hKana, hKeq⟩ := exists_factor _ hFana hF0
  obtain ⟨τ, hτana, hτ0, hτleft⟩ := analytic_local_inverse_wfun
  obtain ⟨ε, hε, hball⟩ := Metric.eventually_nhds_iff.mp hτleft
  refine ⟨fun s => K (τ s), ?_, ?_⟩
  · have : AnalyticAt ℝ K (τ 0) := by rw [hτ0]; exact hKana
    exact this.comp hτana
  -- the near-`1` window
  set δ : ℝ := Real.exp ε - 1 with hδdef
  have hδ : 0 < δ := by
    have h := Real.add_one_le_exp ε
    rw [hδdef]; linarith
  have hnear : ∀ x, 1 < x → x < 1 + δ →
      Φ x = Φ 1 * x + Psi (fun s => K (τ s)) x := by
    intro x hx1 hxδ
    have hx0 : (0:ℝ) < x := by linarith
    have hlx : 0 < Real.log x := Real.log_pos hx1
    have hxe : x < Real.exp ε := by rw [hδdef] at hxδ; linarith
    have hlxε : Real.log x < ε := by
      have h := Real.log_lt_log hx0 hxe
      rwa [Real.log_exp] at h
    have hdist : dist (Real.log x) 0 < ε := by
      rw [Real.dist_eq, sub_zero, abs_of_pos hlx]; exact hlxε
    have hinv : τ (Real.log x / x) = Real.log x := by
      have h := hball hdist
      rwa [wfun_log x hx0] at h
    have hfac := hKeq (Real.log x)
    rw [Real.exp_log hx0] at hfac
    rw [Psi, hinv]
    linarith
  -- the large-`x` window
  obtain ⟨V, hV⟩ := small_partner_near_one δ hδ
  have hev : ∀ᶠ x : ℝ in atTop, 1 < x ∧ max V (Real.exp 1) < x / Real.log x := by
    filter_upwards [eventually_gt_atTop (1:ℝ),
      tendsto_self_div_log_atTop.eventually_gt_atTop (max V (Real.exp 1))] with x h1 h2
    exact ⟨h1, h2⟩
  obtain ⟨X₀, hX₀⟩ := eventually_atTop.mp hev
  refine ⟨X₀, δ, hδ, ?_, hnear⟩
  intro x hx
  obtain ⟨hx1, hxM⟩ := hX₀ x hx
  have hx0 : (0:ℝ) < x := by linarith
  have hlx : 0 < Real.log x := Real.log_pos hx1
  have hve : Real.exp 1 < x / Real.log x := lt_of_le_of_lt (le_max_right _ _) hxM
  obtain ⟨y, hy1, hye, hyv⟩ := exists_small_partner (x / Real.log x) hve
  have hy0 : (0:ℝ) < y := by linarith
  have hly : 0 < Real.log y := Real.log_pos hy1
  have hyδ : y < 1 + δ :=
    hV y hy1 hye (by rw [hyv]; exact lt_of_le_of_lt (le_max_left _ _) hxM)
  have hnear₁ := hnear y hy1 hyδ
  have hlevel := level_set_of_L2 (fun x => Φ x - Φ 1 * x) hΨ2 x y hx1 hy1 hyv.symm
  have hcross : Real.log y / y = Real.log x / x := by
    have hc : y * Real.log x = x * Real.log y := by
      field_simp at hyv
      linarith
    field_simp
    linarith
  simp only [Psi, hcross] at hnear₁
  have hyval : (Φ y - Φ 1 * y) / Real.log y = K (τ (Real.log x / x)) := by
    rw [div_eq_iff (ne_of_gt hly)]
    linarith
  rw [hyval, div_eq_iff (ne_of_gt hlx)] at hlevel
  show Φ x = Φ 1 * x + Real.log x * K (τ (Real.log x / x))
  linarith

end Hyperops.Char
