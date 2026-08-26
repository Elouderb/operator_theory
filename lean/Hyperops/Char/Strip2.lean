import Hyperops.Char.Interfaces

/-!
# Theorem 4, part 1a — the second strip as a level-set condition

`level_set_of_L2` is the Theorem-3 mechanism in the form Theorem 4 consumes:
`Φ x / log x` is constant on the level sets of `x / log x`.  `exists_small_partner`
and `small_partner_near_one` produce, for a large value `v` of `x / log x`, a partner
`x₁ ∈ (1, e)` on the same level set, and show those partners crowd towards `1`.
-/

namespace Hyperops.Char

/-- **S1 (Theorem 3 direction).**  If `Φ` preserves the second-strip locus then
`Φ x / log x` is constant on level sets of `x / log x` (for `x > 1`). -/
theorem level_set_of_L2 (Φ : ℝ → ℝ) (h : L2 Φ) (x y : ℝ) (hx : 1 < x) (hy : 1 < y)
    (hxy : x / Real.log x = y / Real.log y) :
    Φ x / Real.log x = Φ y / Real.log y := by
  have hx0 : (0:ℝ) < x := lt_trans one_pos hx
  have hy0 : (0:ℝ) < y := lt_trans one_pos hy
  have hlx : 0 < Real.log x := Real.log_pos hx
  have hly : 0 < Real.log y := Real.log_pos hy
  have key : x * Real.log y = y * Real.log x := by
    field_simp at hxy
    linarith
  have hb : 0 < y / x := div_pos hy0 hx0
  have hlogy : Real.log y = y / x * Real.log x := by
    field_simp
    linarith
  have hpow : x ^ (y / x) = x * (y / x) := by
    rw [Real.rpow_def_of_pos hx0]
    have h1 : Real.log x * (y / x) = Real.log y := by rw [hlogy]; ring
    rw [h1, Real.exp_log hy0]
    field_simp
  have hmul : x * (y / x) = y := by field_simp
  have hL := h x (y / x) hx0 hb hpow
  rw [hmul] at hL
  rw [← hL, hlogy, mul_div_mul_left _ _ (ne_of_gt hb)]

/-- **S2.**  Every value `v > e` of `x / log x` is attained by some `x` in `(1, e)`. -/
theorem exists_small_partner (v : ℝ) (hv : Real.exp 1 < v) :
    ∃ x, 1 < x ∧ x < Real.exp 1 ∧ x / Real.log x = v := by
  have he1 : (1:ℝ) < Real.exp 1 := by
    have := Real.add_one_le_exp (1:ℝ); linarith
  have hv0 : (0:ℝ) < v := by linarith
  have hvinv : 0 < 1 / v := by positivity
  set a : ℝ := Real.exp (1 / v) with ha
  have hloga : Real.log a = 1 / v := Real.log_exp _
  have ha1 : 1 < a := by
    have := Real.add_one_le_exp (1 / v); rw [ha]; linarith
  have hae : a < Real.exp 1 := by
    rw [ha, Real.exp_lt_exp]
    rw [div_lt_one hv0]; linarith
  have hfa : v < a / Real.log a := by
    have hrw : a / (1 / v) = a * v := by field_simp
    rw [hloga, hrw]
    nlinarith
  have hfe : Real.exp 1 / Real.log (Real.exp 1) = Real.exp 1 := by
    rw [Real.log_exp]; ring
  have hsub : Set.Icc a (Real.exp 1) ⊆ ({0} : Set ℝ)ᶜ := by
    intro x hx
    simp only [Set.mem_compl_iff, Set.mem_singleton_iff]
    exact ne_of_gt (lt_trans zero_lt_one (lt_of_lt_of_le ha1 hx.1))
  have hcont : ContinuousOn (fun x : ℝ => x / Real.log x) (Set.Icc a (Real.exp 1)) := by
    refine ContinuousOn.div continuousOn_id (Real.continuousOn_log.mono hsub) ?_
    intro x hx
    exact ne_of_gt (Real.log_pos (lt_of_lt_of_le ha1 hx.1))
  have hmem : v ∈ Set.Icc ((fun x : ℝ => x / Real.log x) (Real.exp 1))
      ((fun x : ℝ => x / Real.log x) a) := by
    simp only [Set.mem_Icc]
    exact ⟨le_of_lt (by simpa [hfe] using hv), le_of_lt hfa⟩
  obtain ⟨x, hxmem, hxv⟩ := intermediate_value_Icc' (le_of_lt hae) hcont hmem
  refine ⟨x, lt_of_lt_of_le ha1 hxmem.1, ?_, hxv⟩
  rcases lt_or_eq_of_le hxmem.2 with h | h
  · exact h
  · exfalso
    rw [h] at hxv
    simp only [Real.log_exp, div_one] at hxv
    exact absurd hxv (ne_of_lt hv)

/-- **S3.**  Partners in `(1, e)` of very large values of `x / log x` crowd towards `1`:
there is a threshold `V` beyond which the partner is inside `(1, 1 + δ)`.

The bound used is the crude one `x / log x ≤ e / log (1 + δ')` on `[1 + δ', e)`
(no monotonicity of `x / log x` is needed). -/
theorem small_partner_near_one (δ : ℝ) (hδ : 0 < δ) :
    ∃ V, ∀ x, 1 < x → x < Real.exp 1 → V < x / Real.log x → x < 1 + δ := by
  set d : ℝ := min δ (1 / 2) with hd
  have hd0 : 0 < d := lt_min hδ (by norm_num)
  have hdδ : d ≤ δ := min_le_left _ _
  have hlogd : 0 < Real.log (1 + d) := Real.log_pos (by linarith)
  refine ⟨Real.exp 1 / Real.log (1 + d), ?_⟩
  intro x hx1 hxe hV
  by_contra hcon
  rw [not_lt] at hcon
  have hxd : 1 + d ≤ x := by linarith
  have hlx : 0 < Real.log x := Real.log_pos hx1
  have hmono : Real.log (1 + d) ≤ Real.log x := Real.log_le_log (by linarith) hxd
  have hle : x / Real.log x ≤ Real.exp 1 / Real.log (1 + d) := by
    rw [div_le_div_iff₀ hlx hlogd]
    nlinarith [mul_le_mul_of_nonneg_right (le_of_lt hxe) (le_of_lt hlogd),
      mul_le_mul_of_nonneg_left hmono (le_of_lt (Real.exp_pos 1))]
  linarith

/-- **S4.**  `log x / x → 0` as `x → ∞`. -/
theorem tendsto_log_div_self_atTop :
    Filter.Tendsto (fun x : ℝ => Real.log x / x) Filter.atTop (nhds 0) :=
  Real.isLittleO_log_id_atTop.tendsto_div_nhds_zero

/-- **S5.**  `x / log x → ∞` as `x → ∞`. -/
theorem tendsto_self_div_log_atTop :
    Filter.Tendsto (fun x : ℝ => x / Real.log x) Filter.atTop Filter.atTop := by
  have h0 : Filter.Tendsto (fun x : ℝ => Real.log x / x) Filter.atTop (nhdsWithin 0 (Set.Ioi 0)) := by
    refine tendsto_nhdsWithin_of_tendsto_nhds_of_eventually_within _
      tendsto_log_div_self_atTop ?_
    filter_upwards [Filter.eventually_gt_atTop (1:ℝ)] with x hx
    exact div_pos (Real.log_pos hx) (by linarith)
  have := h0.inv_tendsto_nhdsGT_zero
  refine this.congr ?_
  intro x
  simp [Pi.inv_apply, inv_div]

end Hyperops.Char
