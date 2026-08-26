import Hyperops.Char.Transport
import Hyperops.Char.Residual

/-!
# Theorem 4 — assembly

`theorems/characterization.md` §6.  Both degeneracy loci plus real-analyticity on
`(0, ∞)` force `Φ ∈ span {x, log x}`.
-/

namespace Hyperops.Char

open Filter Topology Set

theorem theorem4 (Φ : ℝ → ℝ) (hΦ : AnalyticOnNhd ℝ Φ (Set.Ioi 0))
    (h1 : L1 Φ) (h2 : L2 Φ) :
    ∃ A B : ℝ, ∀ x : ℝ, 0 < x → Φ x = A * x + B * Real.log x := by
  have hΦ1 : AnalyticAt ℝ Φ 1 := hΦ 1 (by norm_num)
  obtain ⟨g, hg, X₀, δ, hδ, hlarge, hnear⟩ := transport Φ hΦ1 h2
  set B : ℝ := g 0 with hB
  set gt : ℝ → ℝ := fun w => g w - B with hgt
  have hgtana : AnalyticAt ℝ gt 0 := hg.sub analyticAt_const
  have hgt0 : gt 0 = 0 := by simp [hgt, hB]
  set Ψ : ℝ → ℝ := fun x => Φ x - Φ 1 * x - B * Real.log x with hΨdef
  have hPsiEq : ∀ x : ℝ, Psi gt x = Psi g x - B * Real.log x := by
    intro x; simp only [Psi, hgt]; ring
  have hΨlarge : ∀ x, max X₀ 1 ≤ x → Ψ x = Psi gt x := by
    intro x hx
    have h := hlarge x (le_trans (le_max_left X₀ 1) hx)
    show Φ x - Φ 1 * x - B * Real.log x = Psi gt x
    rw [hPsiEq x, h]; ring
  have hΨnear : ∀ x, 1 < x → x < 1 + δ → Ψ x = Psi gt x := by
    intro x hx1 hx2
    have h := hnear x hx1 hx2
    show Φ x - Φ 1 * x - B * Real.log x = Psi gt x
    rw [hPsiEq x, h]; ring
  have hΨ1 : L1 Ψ := by
    intro a b ha hb hab
    have ha' := h1 a b ha hb hab
    have hb' := L1_log a b ha hb hab
    show (Φ a - Φ 1 * a - B * Real.log a) + (Φ b - Φ 1 * b - B * Real.log b)
      = Φ (a * b) - Φ 1 * (a * b) - B * Real.log (a * b)
    linear_combination ha' - Φ 1 * hab - B * hb'
  have hΨana : AnalyticOnNhd ℝ Ψ (Set.Ioi 0) := by
    intro x hx
    exact ((hΦ x hx).sub (analyticAt_const.mul analyticAt_id)).sub
      (analyticAt_const.mul (analyticAt_log hx))
  by_cases hcase : ∀ᶠ w in 𝓝 (0:ℝ), gt w = 0
  · -- **Case A** : the germ `gt` vanishes identically near `0`.
    refine ⟨Φ 1, B, ?_⟩
    have hev0 : ∀ᶠ x : ℝ in atTop, max X₀ 1 ≤ x ∧ gt (Real.log x / x) = 0 := by
      filter_upwards [eventually_ge_atTop (max X₀ 1),
        tendsto_log_div_self_atTop.eventually hcase] with x h1' h2'
      exact ⟨h1', h2'⟩
    obtain ⟨X₁, hX₁⟩ := eventually_atTop.mp hev0
    have hzero : ∀ x, max X₁ 1 < x → Ψ x = 0 := by
      intro x hx
      obtain ⟨hx1, hx2⟩ := hX₁ x (le_of_lt (lt_of_le_of_lt (le_max_left X₁ 1) hx))
      rw [hΨlarge x hx1, Psi, hx2, mul_zero]
    have hz₀ : max X₁ 1 + 1 ∈ Set.Ioi (0:ℝ) := by
      simp only [Set.mem_Ioi]
      have : (1:ℝ) ≤ max X₁ 1 := le_max_right _ _
      linarith
    have hev : Ψ =ᶠ[𝓝 (max X₁ 1 + 1)] 0 := by
      filter_upwards [Ioi_mem_nhds (by linarith : max X₁ 1 < max X₁ 1 + 1)] with x hx
      exact hzero x hx
    have := hΨana.eqOn_zero_of_preconnected_of_eventuallyEq_zero isPreconnected_Ioi hz₀ hev
    intro x hx
    have h := this hx
    simp only [Pi.zero_apply] at h
    change Φ x = Φ 1 * x + B * Real.log x
    have : Φ x - Φ 1 * x - B * Real.log x = 0 := h
    linarith
  · -- **Case B** : `gt` has a finite order `n ≥ 1` at `0`; Lemma R gives a contradiction.
    exfalso
    obtain ⟨n, g₁, hg₁ana, hg₁ne, hfac⟩ :=
      hgtana.exists_eventuallyEq_pow_smul_nonzero_iff.mpr hcase
    have hfac' : ∀ᶠ w in 𝓝 (0:ℝ), gt w = w ^ n * g₁ w := by
      filter_upwards [hfac] with w hw
      simpa using hw
    have hn : 1 ≤ n := by
      rcases Nat.eq_zero_or_pos n with h | h
      · exfalso
        subst h
        have := hfac'.self_of_nhds
        simp only [pow_zero, one_mul] at this
        exact hg₁ne (by rw [← this, hgt0])
      · exact h
    have hres := residual_ne_zero gt g₁ n hn (g₁ 0) hg₁ne hg₁ana rfl hfac'
    have hzero : ∀ᶠ x : ℝ in atTop,
        Psi gt x + Psi gt (x / (x - 1)) - Psi gt (x ^ 2 / (x - 1)) = 0 := by
      filter_upwards [eventually_ge_atTop (max X₀ 1), eventually_gt_atTop (1 + 1 / δ),
        eventually_gt_atTop (1:ℝ)] with x hxX hxδ hx1
      have hx0 : (0:ℝ) < x := by linarith
      have hxm1 : (0:ℝ) < x - 1 := by linarith
      have hb1 : 1 < x / (x - 1) := by
        rw [lt_div_iff₀ hxm1]; linarith
      have hb2 : x / (x - 1) < 1 + δ := by
        rw [div_lt_iff₀ hxm1]
        have hone : 1 / δ < x - 1 := by linarith
        rw [div_lt_iff₀ hδ] at hone
        nlinarith
      have hb0 : (0:ℝ) < x / (x - 1) := by linarith
      obtain ⟨hloc1, hloc2⟩ := locus_point x hx1
      have hL := hΨ1 x (x / (x - 1)) hx0 hb0 hloc1
      rw [hloc2] at hL
      have hc : max X₀ 1 ≤ x ^ 2 / (x - 1) := by
        have : x ≤ x ^ 2 / (x - 1) := by
          rw [le_div_iff₀ hxm1]; nlinarith
        linarith
      rw [hΨlarge x hxX, hΨnear _ hb1 hb2, hΨlarge _ hc] at hL
      linarith
    obtain ⟨x, hx1, hx2⟩ := (hres.and hzero).exists
    exact hx1 hx2

end Hyperops.Char
