/-
# Q7.1 off `s = 1`: the sign lemmas on the `(s,q)` generator surface

Informal source: `claudes_corner/notes/opgroups2/q71_surface.md`.

Slice `(s,q)`, `0 < q < 1`, `r := -s`.  The generator satisfies `1/Φ' = h`, with the field
`h(u) = M_{-s}(1,u) = ((1-q) + q u^r)^(1/r)` (`r ≠ 0`) and `h(u) = u^q` (`s = 0`).  The rank-3 height map
`f = Φ⁻¹(c ·)` has `f' = c h(f)`, so `F := ln f'` has `F' = f' h'(f)/h(f)` and `F'' = f'^2 h''(f)/h(f)`.

Checked here:
* `hasDerivAt_field`, `hasDerivAt_field_deriv` : `h' = q u^(r-1) A^(p-1)` and
  `h'' = q(1-q)(r-1) u^(r-2) A^(p-2)` (`A = (1-q)+q u^r`, `p = 1/r`), for `u > 0`.
* `field_deriv_pos`, `field_second_nonpos_iff`, `field_second_pos_iff`, `field_second_zero_iff` :
  `h' > 0`, and `h'' ≤ 0 ↔ r ≤ 1 ↔ s ≥ -1` (`= 0` iff `s = -1`, `> 0` iff `s < -1`).
* `hasDerivAt_field_s0`, `hasDerivAt_field_s0_deriv`, `field_s0_signs` : the `s = 0` slice (`h = u^q`).
* `logderiv_identities` : the pointwise algebra `F' = f'h'/h`, `F'' = f'^2 h''/h` from `f' = c h(f)`.
* `H3_of_field` : `(H3)` (`F' > 0`, `F'' ≤ 0`) from `h > 0`, `h' > 0`, `h'' ≤ 0`.
* `H3_iff` : on the slice, at a point with `f > 0`: `(H3)` holds there iff `r ≤ 1`, i.e. `s ≥ -1`.
* `eta_deriv_ge_one`, `height_map_concave_sign` : `(H1)` from convexity of the Koenigs function `ψ_f`
  (`η' = 1 - ηκ ≥ 1` when `η < 0 ≤ κ`; then `g''/g' = ln λ_f · η'(g) < 0`).
* `convexOn_iterate` : iterates of a convex monotone self-map are convex (for `ψ_f` convex).
* `convexOn_of_tendsto` : pointwise limits of convex functions are convex.
* `not_antitone_of_tendsto_atBot` : the end-point argument used when `p₀` is absent
  (a function antitone on `(x₀,b)` cannot tend to `-∞` at `x₀⁺`).
-/
import Mathlib
import Hyperops.Groups.Q71

namespace Hyperops.Groups.Q71Surface

open Real Filter Topology Set

/-! ## The field `h = M_{-s}(1,u)` and its two derivatives -/

theorem A_pos {q r u : ℝ} (hq0 : 0 ≤ q) (hq1 : q < 1) (hu : 0 < u) : 0 < (1 - q) + q * u ^ r := by
  have := rpow_pos_of_pos hu r
  nlinarith

/-- `h' = q u^(r-1) A^(p-1)` with `p = 1/r`. -/
theorem hasDerivAt_field {q r p u : ℝ} (hrp : r * p = 1) (hq0 : 0 ≤ q) (hq1 : q < 1) (hu : 0 < u) :
    HasDerivAt (fun u => ((1 - q) + q * u ^ r) ^ p)
      (q * u ^ (r - 1) * ((1 - q) + q * u ^ r) ^ (p - 1)) u := by
  have hA := A_pos (r := r) hq0 hq1 hu
  have d1 := ((Real.hasDerivAt_rpow_const (p := r) (Or.inl hu.ne')).const_mul q).const_add (1 - q)
  have d2 := d1.rpow_const (p := p) (Or.inl hA.ne')
  convert d2 using 1
  linear_combination (-(q * u ^ (r - 1) * ((1 - q) + q * u ^ r) ^ (p - 1))) * hrp

/-- `h'' = q(1-q)(r-1) u^(r-2) A^(p-2)` with `p = 1/r`. -/
theorem hasDerivAt_field_deriv {q r p u : ℝ} (hrp : r * p = 1) (hq0 : 0 ≤ q) (hq1 : q < 1)
    (hu : 0 < u) :
    HasDerivAt (fun u => q * u ^ (r - 1) * ((1 - q) + q * u ^ r) ^ (p - 1))
      (q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2)) u := by
  have hA := A_pos (r := r) hq0 hq1 hu
  have dA := ((Real.hasDerivAt_rpow_const (p := r) (Or.inl hu.ne')).const_mul q).const_add (1 - q)
  have dAp := dA.rpow_const (p := p - 1) (Or.inl hA.ne')
  have du := (Real.hasDerivAt_rpow_const (p := r - 1) (Or.inl hu.ne')).const_mul q
  have d := du.mul dAp
  have key : q * ((r - 1) * u ^ (r - 1 - 1)) * ((1 - q) + q * u ^ r) ^ (p - 1)
      + q * u ^ (r - 1) * (q * (r * u ^ (r - 1)) * (p - 1) * ((1 - q) + q * u ^ r) ^ (p - 1 - 1))
      = q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2) := by
    set A := (1 - q) + q * u ^ r with hAdef
    have e1 : u ^ (r - 1 - 1) = u ^ (r - 2) := by ring_nf
    have e2 : A ^ (p - 1 - 1) = A ^ (p - 2) := by ring_nf
    have e3 : u ^ (r - 1) * u ^ (r - 1) = u ^ (r - 2) * u ^ r := by
      rw [← rpow_add hu, ← rpow_add hu]; ring_nf
    have e4 : A ^ (p - 1) = A ^ (p - 2) * A := by
      rw [← rpow_add_one hA.ne']; ring_nf
    rw [e1, e2, e4]
    linear_combination (q ^ 2 * r * (p - 1) * A ^ (p - 2)) * e3
      + (q * (r - 1) * u ^ (r - 2) * A ^ (p - 2)) * hAdef
      + (q ^ 2 * u ^ (r - 2) * u ^ r * A ^ (p - 2)) * hrp
  exact d.congr_deriv key

theorem field_deriv_pos {q r p u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    0 < q * u ^ (r - 1) * ((1 - q) + q * u ^ r) ^ (p - 1) := by
  have hA := A_pos (r := r) hq0.le hq1 hu
  have := rpow_pos_of_pos hu (r - 1)
  have := rpow_pos_of_pos hA (p - 1)
  positivity

/-- The positive factor of `h''`. -/
theorem field_second_factor_pos {q r p u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    0 < q * (1 - q) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2) := by
  have hA := A_pos (r := r) hq0.le hq1 hu
  have h1 : 0 < 1 - q := by linarith
  have := rpow_pos_of_pos hu (r - 2)
  have := rpow_pos_of_pos hA (p - 2)
  positivity

theorem field_second_nonpos_iff {q r p u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2) ≤ 0 ↔ r ≤ 1 := by
  have hP := field_second_factor_pos (r := r) (p := p) hq0 hq1 hu
  have e : q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2)
      = (r - 1) * (q * (1 - q) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2)) := by ring
  rw [e]
  constructor
  · intro h
    by_contra hc
    have : 0 < (r - 1) * (q * (1 - q) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2)) :=
      mul_pos (by linarith [not_le.mp hc]) hP
    linarith
  · intro h
    exact mul_nonpos_of_nonpos_of_nonneg (by linarith) hP.le

theorem field_second_pos_iff {q r p u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    0 < q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2) ↔ 1 < r := by
  rw [← not_le, field_second_nonpos_iff hq0 hq1 hu, not_le]

theorem field_second_zero_iff {q r p u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2) = 0 ↔ r = 1 := by
  have hP := field_second_factor_pos (r := r) (p := p) hq0 hq1 hu
  have e : q * (1 - q) * (r - 1) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2)
      = (r - 1) * (q * (1 - q) * u ^ (r - 2) * ((1 - q) + q * u ^ r) ^ (p - 2)) := by ring
  rw [e, mul_eq_zero, sub_eq_zero]
  constructor
  · rintro (h | h)
    · exact h
    · exact absurd h hP.ne'
  · intro h; exact Or.inl h

/-! ## The `s = 0` slice: `h = u^q` -/

theorem hasDerivAt_field_s0 {q u : ℝ} (hu : 0 < u) :
    HasDerivAt (fun u => u ^ q) (q * u ^ (q - 1)) u :=
  Real.hasDerivAt_rpow_const (Or.inl hu.ne')

theorem hasDerivAt_field_s0_deriv {q u : ℝ} (hu : 0 < u) :
    HasDerivAt (fun u => q * u ^ (q - 1)) (q * (q - 1) * u ^ (q - 2)) u := by
  have := (Real.hasDerivAt_rpow_const (p := q - 1) (Or.inl hu.ne')).const_mul q
  have e : u ^ (q - 1 - 1) = u ^ (q - 2) := by ring_nf
  rw [e] at this
  exact this.congr_deriv (by ring)

theorem field_s0_signs {q u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    0 < q * u ^ (q - 1) ∧ q * (q - 1) * u ^ (q - 2) < 0 := by
  have h1 := rpow_pos_of_pos hu (q - 1)
  have h2 := rpow_pos_of_pos hu (q - 2)
  refine ⟨by positivity, ?_⟩
  have : q * (q - 1) < 0 := mul_neg_of_pos_of_neg hq0 (by linarith)
  exact mul_neg_of_neg_of_pos this h2

/-! ## From the field to `(H3)` -/

/-- With `f₁ = c h₀`, `f₂ = c h₁ f₁`, `f₃ = c (h₂ f₁² + h₁ f₂)` (the chain rule for `f' = c h(f)`):
`F' = f₂/f₁ = f₁ h₁/h₀` and `F'' = f₃/f₁ - (f₂/f₁)² = f₁² h₂/h₀`. -/
theorem logderiv_identities (c h0 h1 h2 : ℝ) (hc : c ≠ 0) (hh0 : h0 ≠ 0) :
    let f1 := c * h0
    let f2 := c * h1 * f1
    let f3 := c * (h2 * f1 ^ 2 + h1 * f2)
    f2 / f1 = f1 * h1 / h0 ∧ f3 / f1 - (f2 / f1) ^ 2 = f1 ^ 2 * h2 / h0 := by
  intro f1 f2 f3
  have hf1 : f1 ≠ 0 := mul_ne_zero hc hh0
  constructor
  · simp only [f2, f1]; field_simp
  · simp only [f3, f2, f1]; field_simp; ring

theorem H3_of_field (f1 h0 h1 h2 : ℝ) (hf1 : 0 < f1) (hh0 : 0 < h0) (hh1 : 0 < h1) (hh2 : h2 ≤ 0) :
    0 < f1 * h1 / h0 ∧ f1 ^ 2 * h2 / h0 ≤ 0 := by
  refine ⟨by positivity, ?_⟩
  exact div_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonneg_of_nonpos (by positivity) hh2) hh0.le

/-- `(H3)` at a point of the slice with `f > 0` holds iff `r ≤ 1`, i.e. `s ≥ -1`. -/
theorem H3_iff {q r p u f1 : ℝ} (hrp : r * p = 1) (hq0 : 0 < q) (hq1 : q < 1) (hu : 0 < u)
    (hf1 : 0 < f1) :
    let A := (1 - q) + q * u ^ r
    let h0 := A ^ p
    let h1 := q * u ^ (r - 1) * A ^ (p - 1)
    let h2 := q * (1 - q) * (r - 1) * u ^ (r - 2) * A ^ (p - 2)
    (0 < f1 * h1 / h0 ∧ f1 ^ 2 * h2 / h0 ≤ 0) ↔ r ≤ 1 := by
  intro A h0 h1 h2
  have _ := hrp
  have hA : 0 < A := A_pos hq0.le hq1 hu
  have hh0 : 0 < h0 := rpow_pos_of_pos hA p
  have hh1 : 0 < h1 := field_deriv_pos hq0 hq1 hu
  constructor
  · rintro ⟨_, h⟩
    have : h2 ≤ 0 := by
      by_contra hc
      have : 0 < f1 ^ 2 * h2 / h0 := div_pos (mul_pos (pow_pos hf1 2) (not_le.mp hc)) hh0
      linarith
    exact (field_second_nonpos_iff hq0 hq1 hu).mp this
  · intro hr
    exact H3_of_field f1 h0 h1 h2 hf1 hh0 hh1 ((field_second_nonpos_iff hq0 hq1 hu).mpr hr)

/-! ## `(H1)` on every slice -/

/-- `η' = 1 - ηκ ≥ 1` when `η < 0 ≤ κ` (`κ = ψ''/ψ'` of a convex Koenigs function). -/
theorem eta_deriv_ge_one (η κ : ℝ) (hη : η < 0) (hκ : 0 ≤ κ) : 1 ≤ 1 - η * κ := by
  nlinarith

/-- `g'' = ln λ_f · η_f'(g) · g'`: negative when `ln λ_f < 0`, `η_f' > 0`, `g' > 0`. -/
theorem height_map_concave_sign (lnl eta1 g1 : ℝ) (hl : lnl < 0) (he : 0 < eta1) (hg : 0 < g1) :
    lnl * eta1 * g1 < 0 := by
  have : lnl * eta1 < 0 := mul_neg_of_neg_of_pos hl he
  exact mul_neg_of_neg_of_pos this hg

/-- Iterates of a convex, monotone self-map of a convex set are convex. -/
theorem convexOn_iterate {s : Set ℝ} {f : ℝ → ℝ} (hf : ConvexOn ℝ s f) (hm : MonotoneOn f s)
    (hs : MapsTo f s s) : ∀ n : ℕ, ConvexOn ℝ s (f^[n]) ∧ MonotoneOn (f^[n]) s ∧ MapsTo (f^[n]) s s
  | 0 => by
      refine ⟨?_, ?_, ?_⟩
      · simpa using (convexOn_id hf.1)
      · intro x _ y _ h; simpa using h
      · intro x hx; simpa using hx
  | n + 1 => by
      obtain ⟨hc, hmn, hsn⟩ := convexOn_iterate hf hm hs n
      rw [Function.iterate_succ']
      refine ⟨⟨hf.1, fun x hx y hy a b ha hb hab => ?_⟩, ?_, hs.comp hsn⟩
      · have hz := hf.1 hx hy ha hb hab
        have h1 : f^[n] (a • x + b • y) ≤ a • f^[n] x + b • f^[n] y := hc.2 hx hy ha hb hab
        have hw : a • f^[n] x + b • f^[n] y ∈ s := hf.1 (hsn hx) (hsn hy) ha hb hab
        calc (f ∘ f^[n]) (a • x + b • y) = f (f^[n] (a • x + b • y)) := rfl
          _ ≤ f (a • f^[n] x + b • f^[n] y) := hm (hsn hz) hw h1
          _ ≤ a • f (f^[n] x) + b • f (f^[n] y) := hf.2 (hsn hx) (hsn hy) ha hb hab
          _ = a • (f ∘ f^[n]) x + b • (f ∘ f^[n]) y := rfl
      · intro x hx y hy hxy; exact hm (hsn hx) (hsn hy) (hmn hx hy hxy)

/-- Pointwise limits of convex functions are convex. -/
theorem convexOn_of_tendsto {s : Set ℝ} (hs : Convex ℝ s) {F : ℕ → ℝ → ℝ} {φ : ℝ → ℝ}
    (hF : ∀ n, ConvexOn ℝ s (F n)) (hlim : ∀ x ∈ s, Tendsto (fun n => F n x) atTop (𝓝 (φ x))) :
    ConvexOn ℝ s φ := by
  refine ⟨hs, ?_⟩
  intro x hx y hy a b ha hb hab
  have hz : a • x + b • y ∈ s := hs hx hy ha hb hab
  have h1 := hlim _ hz
  have h2 : Tendsto (fun n => a • F n x + b • F n y) atTop (𝓝 (a • φ x + b • φ y)) :=
    ((hlim x hx).const_smul a).add ((hlim y hy).const_smul b)
  exact le_of_tendsto_of_tendsto' h1 h2 (fun n => (hF n).2 hx hy ha hb hab)

/-- End-point lemma: a function antitone on `(x₀, b)` cannot tend to `-∞` at `x₀⁺`. -/
theorem not_antitone_of_tendsto_atBot {V : ℝ → ℝ} {x₀ b : ℝ} (hxb : x₀ < b)
    (hV : Tendsto V (𝓝[>] x₀) atBot) : ¬ AntitoneOn V (Ioo x₀ b) := by
  intro hA
  set m := (x₀ + b) / 2
  have hm : m ∈ Ioo x₀ b := ⟨by simp only [m]; linarith, by simp only [m]; linarith⟩
  have ev : ∀ᶠ x in 𝓝[>] x₀, V x < V m - 1 := hV.eventually (eventually_lt_atBot (V m - 1))
  have ev2 : ∀ᶠ x in 𝓝[>] x₀, x ∈ Ioo x₀ m := Ioo_mem_nhdsGT hm.1
  obtain ⟨x, hx1, hx2⟩ := (ev.and ev2).exists
  have : V m ≤ V x := hA ⟨hx2.1, hx2.2.trans hm.2⟩ hm hx2.2.le
  linarith

/-- `p₀` exists iff `Δ < 0` (one direction): a concave `φ = g - id` on `[x₀, b]` with `φ x₀ ≥ 0`,
`φ c > 0` at an interior `c` and `φ b ≥ 0` is strictly positive on `(x₀, b)`, so `g` has no fixed point
there.  (The other direction is the IVT, `Rank5Surface.p0_of_sign`.) -/
theorem concave_pos_between {φ : ℝ → ℝ} {x₀ c b : ℝ} (hφ : ConcaveOn ℝ (Icc x₀ b) φ)
    (h0 : 0 ≤ φ x₀) (hc : 0 < φ c) (hb : 0 ≤ φ b) (hxc : x₀ < c) (hcb : c < b) :
    ∀ x ∈ Ioo x₀ b, 0 < φ x := by
  intro x hx
  have hx0 : x₀ ∈ Icc x₀ b := ⟨le_rfl, by linarith⟩
  have hcI : c ∈ Icc x₀ b := ⟨hxc.le, hcb.le⟩
  have hbI : b ∈ Icc x₀ b := ⟨by linarith, le_rfl⟩
  rcases le_total x c with h | h
  · set t := (x - x₀) / (c - x₀) with ht
    have hcx : 0 < c - x₀ := by linarith
    have ht0 : 0 < t := div_pos (by linarith [hx.1]) hcx
    have ht1 : t ≤ 1 := (div_le_one hcx).mpr (by linarith)
    have key := hφ.2 hx0 hcI (by linarith : (0:ℝ) ≤ 1 - t) ht0.le (by ring)
    have e : (1 - t) • x₀ + t • c = x := by
      simp only [smul_eq_mul, ht]; field_simp; ring
    rw [e] at key
    simp only [smul_eq_mul] at key
    nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ 1 - t) h0, mul_pos ht0 hc]
  · set t := (b - x) / (b - c) with ht
    have hbc : 0 < b - c := by linarith
    have ht0 : 0 < t := div_pos (by linarith [hx.2]) hbc
    have ht1 : t ≤ 1 := (div_le_one hbc).mpr (by linarith)
    have key := hφ.2 hcI hbI ht0.le (by linarith : (0:ℝ) ≤ 1 - t) (by ring)
    have e : t • c + (1 - t) • b = x := by
      simp only [smul_eq_mul, ht]; field_simp; ring
    rw [e] at key
    simp only [smul_eq_mul] at key
    nlinarith [mul_nonneg (by linarith : (0:ℝ) ≤ 1 - t) hb, mul_pos ht0 hc]

/-- Kept from `Q71`: the order step used verbatim on every slice. -/
example (f : ℝ → ℝ) (hc : Continuous f)
    (hup : ∀ z, f z = 0 → ∃ d, 0 < d ∧ HasDerivAt f d z) {z₁ z₂ : ℝ} (h1 : f z₁ = 0)
    (h2 : f z₂ = 0) : z₁ = z₂ :=
  Hyperops.Groups.Q71.zero_unique_of_upcrossing f hc hup h1 h2

end Hyperops.Groups.Q71Surface

#print axioms Hyperops.Groups.Q71Surface.hasDerivAt_field_deriv
#print axioms Hyperops.Groups.Q71Surface.H3_iff
#print axioms Hyperops.Groups.Q71Surface.convexOn_iterate
#print axioms Hyperops.Groups.Q71Surface.convexOn_of_tendsto
#print axioms Hyperops.Groups.Q71Surface.not_antitone_of_tendsto_atBot
#print axioms Hyperops.Groups.Q71Surface.concave_pos_between
