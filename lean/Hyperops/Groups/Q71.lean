/-
# Q7.1: uniqueness of the inflection of the bounded fourth strip

Part I (analytic proof, §3 of the note): the order/sign/limit steps.
* `comp_second_neg` : `(F∘g)'' = F''(g) g'^2 + F'(g) g'' < 0` when `F' > 0`, `F'' ≤ 0`, `g'' < 0`.
* `tail_pos` : `ℓ''(x+n+1) = ℓ''(x+n) + φ''(x+n)` with `φ'' ≤ 0`, `φ''(x) < 0`, `ℓ''(x+n) → 0`
  forces `ℓ''(x) ≥ -φ''(x) > 0`  (log-convexity of the height-map derivative, Lemma 3.1).
* `convex_antitone_comp_concave` : `h'' ≥ 0, h' ≤ 0, g'' ≤ 0 ⟹ (h∘g)'' ≥ 0` (pointwise chain rule form).
* `eta_second_pos_at_zero` : at a zero of `η' = 1 - η κ`, `η'' = -η'κ - ηκ' = -ηκ' > 0` when `η < 0 < κ'`.
* `local_sign_of_hasDerivAt`, `zero_unique_of_upcrossing` : a continuous `f : ℝ → ℝ` whose every zero has
  positive derivative has at most one zero.

Part II (compact reduction, used by the interval certificates, §4 of the note):

Informal source: `claudes_corner/notes/opgroups2/q71_proof.md`.

Setting (paper): `T = T⁽⁴⁾_q(a,·)` is the bounded fourth strip, `s := T''` (or `s := -η₅' ∘ T`, which has the
same sign).  Differentiating `T(y+1) = g(T(y))` twice with `g'' < 0 < g'` gives (PC (1.4))
  `s y ≤ 0 → s (y+1) < 0`   and   `0 ≤ s y → 0 < s (y-1)`.
These two propagation laws alone turn the global question into a compact one:

* `pos_of_pos_on_unit` : `s > 0` on one unit interval `[A, A+1]`  ⟹  `s > 0` on `(-∞, A+1]`;
* `neg_of_neg_on_unit` : `s < 0` on one unit interval `[B, B+1]`  ⟹  `s < 0` on `[B, ∞)`;
* `unique_sign_change` : together with strict monotonicity and continuity of `s` on the gap `[A+1, B]`,
  `s` has exactly one sign change on `ℝ`, at a zero `z`, positive before and negative after.
* `hyps_of_translate_strict_anti` : the stronger transport `s (y+1) < s y` (true for `-η₅' ∘ T`, PC (1.2))
  implies both propagation laws.
* `geom_tail_bound` : the finite-sum form of the Koenigs tail estimate used in the interval certificate,
  `∑_{m<N} λ^{-(m+1)} (M/2) (θ^m t)^2 ≤ (M/(2λ)) t^2 / (1 - θ^2/λ)` for `0 < θ^2 < λ`.

The analytic inputs (the propagation laws, the certified signs on the unit intervals and the gap) are
paper / interval-arithmetic facts; this file checks the order-theoretic and summation steps.
-/
import Mathlib

namespace Hyperops.Groups.Q71

open Set Finset

/-- Backward propagation of positivity from one unit interval to the whole left half-line. -/
theorem pos_of_pos_on_unit (s : ℝ → ℝ) (A : ℝ)
    (hb : ∀ y, 0 ≤ s y → 0 < s (y - 1))
    (hA : ∀ y ∈ Icc A (A + 1), 0 < s y) :
    ∀ y ≤ A + 1, 0 < s y := by
  -- step: positivity at `y + n` gives positivity at `y`
  have step : ∀ n : ℕ, ∀ y, 0 < s (y + n) → 0 < s y := by
    intro n
    induction n with
    | zero => intro y h; simpa using h
    | succ k ih =>
      intro y h
      apply ih
      have := hb (y + ((k + 1 : ℕ) : ℝ)) h.le
      have e : y + ((k + 1 : ℕ) : ℝ) - 1 = y + (k : ℝ) := by push_cast; ring
      rwa [e] at this
  intro y hy
  by_cases h0 : A - y ≤ 0
  · exact hA y ⟨by linarith, hy⟩
  · replace h0 := not_le.mp h0
    set n := ⌈A - y⌉₊ with hn
    have h1 : A - y ≤ (n : ℝ) := Nat.le_ceil _
    have h2 : (n : ℝ) < A - y + 1 := Nat.ceil_lt_add_one h0.le
    exact step n y (hA _ ⟨by linarith, by linarith⟩)

/-- Forward propagation of negativity from one unit interval to the whole right half-line. -/
theorem neg_of_neg_on_unit (s : ℝ → ℝ) (B : ℝ)
    (hf : ∀ y, s y ≤ 0 → s (y + 1) < 0)
    (hB : ∀ y ∈ Icc B (B + 1), s y < 0) :
    ∀ y ≥ B, s y < 0 := by
  have step : ∀ n : ℕ, ∀ y, s (y - n) < 0 → s y < 0 := by
    intro n
    induction n with
    | zero => intro y h; simpa using h
    | succ k ih =>
      intro y h
      apply ih
      have := hf (y - ((k + 1 : ℕ) : ℝ)) h.le
      have e : y - ((k + 1 : ℕ) : ℝ) + 1 = y - (k : ℝ) := by push_cast; ring
      rwa [e] at this
  intro y hy
  by_cases h0 : y - B - 1 ≤ 0
  · exact hB y ⟨hy, by linarith⟩
  · replace h0 := not_le.mp h0
    set n := ⌈y - B - 1⌉₊ with hn
    have h1 : y - B - 1 ≤ (n : ℝ) := Nat.le_ceil _
    have h2 : (n : ℝ) < y - B - 1 + 1 := Nat.ceil_lt_add_one h0.le
    exact step n y (hB _ ⟨by linarith, by linarith⟩)

/-- **Compact reduction of Q7.1.**  Two certified unit intervals plus a strictly decreasing, continuous
gap give exactly one sign change of `s` on all of `ℝ`. -/
theorem unique_sign_change (s : ℝ → ℝ) (A B : ℝ)
    (hb : ∀ y, 0 ≤ s y → 0 < s (y - 1))
    (hf : ∀ y, s y ≤ 0 → s (y + 1) < 0)
    (hA : ∀ y ∈ Icc A (A + 1), 0 < s y)
    (hB : ∀ y ∈ Icc B (B + 1), s y < 0)
    (hAB : A + 1 ≤ B)
    (hmono : StrictAntiOn s (Icc (A + 1) B))
    (hcont : ContinuousOn s (Icc (A + 1) B)) :
    ∃ z, s z = 0 ∧ (∀ y < z, 0 < s y) ∧ (∀ y, z < y → s y < 0) := by
  have hL := pos_of_pos_on_unit s A hb hA
  have hR := neg_of_neg_on_unit s B hf hB
  have hsA : 0 < s (A + 1) := hL _ le_rfl
  have hsB : s B < 0 := hR _ le_rfl
  obtain ⟨z, hz, hz0⟩ : ∃ z ∈ Icc (A + 1) B, s z = 0 :=
    intermediate_value_Icc' hAB hcont ⟨hsB.le, hsA.le⟩
  refine ⟨z, hz0, ?_, ?_⟩
  · intro y hy
    by_cases h : y ≤ A + 1
    · exact hL y h
    · replace h := not_le.mp h
      have hyI : y ∈ Icc (A + 1) B := ⟨h.le, by linarith [hz.2]⟩
      have := hmono hyI hz hy
      linarith
  · intro y hy
    by_cases h : B ≤ y
    · exact hR y h
    · replace h := not_le.mp h
      have hyI : y ∈ Icc (A + 1) B := ⟨by linarith [hz.1], h.le⟩
      have := hmono hz hyI hy
      linarith

/-- The strict transport `s (y+1) < s y` (PC (1.2) for `s = -η₅' ∘ T`) implies both propagation laws. -/
theorem hyps_of_translate_strict_anti (s : ℝ → ℝ) (h : ∀ y, s (y + 1) < s y) :
    (∀ y, 0 ≤ s y → 0 < s (y - 1)) ∧ (∀ y, s y ≤ 0 → s (y + 1) < 0) := by
  refine ⟨fun y hy => ?_, fun y hy => ?_⟩
  · have := h (y - 1)
    rw [sub_add_cancel] at this
    linarith
  · have := h y
    linarith

/-- Finite-sum form of the Koenigs tail bound: if `|x_m - p| ≤ θ^m |t|` and the quadratic remainder is
`≤ (M/2)(x_m - p)^2`, the accumulated error `∑ λ^{-(m+1)} r_m` is at most `(M/(2λ)) t² / (1 - θ²/λ)`. -/
theorem geom_tail_bound (M lam θ t : ℝ) (N : ℕ) (hM : 0 ≤ M) (hlam : 0 < lam)
    (hθl : θ ^ 2 < lam) :
    ∑ m ∈ range N, (M / 2) * (θ ^ m * t) ^ 2 / lam ^ (m + 1)
      ≤ M / (2 * lam) * t ^ 2 / (1 - θ ^ 2 / lam) := by
  set r := θ ^ 2 / lam with hr
  have hr0 : 0 ≤ r := div_nonneg (sq_nonneg θ) hlam.le
  have hr1 : r < 1 := (div_lt_one hlam).2 hθl
  have hterm : ∀ m, (M / 2) * (θ ^ m * t) ^ 2 / lam ^ (m + 1) = M / (2 * lam) * t ^ 2 * r ^ m := by
    intro m
    rw [hr, div_pow]
    have hl : lam ^ m ≠ 0 := pow_ne_zero _ hlam.ne'
    field_simp
    ring
  simp_rw [hterm]
  rw [← mul_sum]
  have hC : 0 ≤ M / (2 * lam) * t ^ 2 := by positivity
  have hgeom : ∑ m ∈ range N, r ^ m ≤ 1 / (1 - r) := by
    have h := mul_neg_geom_sum r N
    rw [le_div_iff₀ (by linarith)]
    have := pow_nonneg hr0 N
    nlinarith
  calc M / (2 * lam) * t ^ 2 * ∑ m ∈ range N, r ^ m
      ≤ M / (2 * lam) * t ^ 2 * (1 / (1 - r)) := mul_le_mul_of_nonneg_left hgeom hC
    _ = M / (2 * lam) * t ^ 2 / (1 - r) := by ring

/-! ## Part I: the analytic proof of Q7.1 -/

/-- Chain rule sign: `(F∘g)'' < 0` when `F` is increasing and concave and `g` strictly concave. -/
theorem comp_second_neg (F1 F2 g1 g2 : ℝ) (hF1 : 0 < F1) (hF2 : F2 ≤ 0) (hg2 : g2 < 0) :
    F2 * g1 ^ 2 + F1 * g2 < 0 := by
  nlinarith [mul_pos hF1 (neg_pos.mpr hg2), mul_nonneg (neg_nonneg.mpr hF2) (sq_nonneg g1)]

/-- Chain rule sign: a convex nonincreasing function of a concave function is convex (pointwise form). -/
theorem convex_antitone_comp_concave (h1 h2 g1 g2 : ℝ) (hh2 : 0 ≤ h2) (hh1 : h1 ≤ 0) (hg2 : g2 ≤ 0) :
    0 ≤ h2 * g1 ^ 2 + h1 * g2 := by
  nlinarith [mul_nonneg hh2 (sq_nonneg g1), mul_nonneg (neg_nonneg.mpr hh1) (neg_nonneg.mpr hg2)]

/-- **Lemma 3.1 (core).**  `ℓ2 n = ℓ''(x+n)`, `φ2 n = (F∘g)''(x+n)`.  From `ℓ(x+1) = ℓ(x) + F(g(x))`,
`ℓ2 (n+1) = ℓ2 n + φ2 n`.  If every `φ2 n ≤ 0`, `φ2 0 < 0` and `ℓ2 n → 0`, then `ℓ2 0 ≥ -φ2 0 > 0`. -/
theorem tail_pos (ℓ2 φ2 : ℕ → ℝ) (hrec : ∀ n, ℓ2 (n + 1) = ℓ2 n + φ2 n) (hφ : ∀ n, φ2 n ≤ 0)
    (hφ0 : φ2 0 < 0) (hlim : Filter.Tendsto ℓ2 Filter.atTop (nhds 0)) :
    -φ2 0 ≤ ℓ2 0 ∧ 0 < ℓ2 0 := by
  have key : ∀ n, ℓ2 (n + 1) ≤ ℓ2 0 + φ2 0 := by
    intro n
    induction n with
    | zero => exact le_of_eq (hrec 0)
    | succ k ih => rw [hrec (k + 1)]; linarith [hφ (k + 1)]
  have ht : Filter.Tendsto (fun n => ℓ2 (n + 1)) Filter.atTop (nhds 0) :=
    hlim.comp (Filter.tendsto_add_atTop_nat 1)
  have h0 : (0 : ℝ) ≤ ℓ2 0 + φ2 0 := le_of_tendsto' ht key
  constructor <;> linarith

/-- **Theorem 3.3 (core).**  At a zero of `η' = 1 - η κ` (`κ = ψ''/ψ'`), `η'' = -η' κ - η κ' = -η κ'`,
which is `> 0` as soon as `η < 0` and `κ' = (ln ψ')'' > 0`. -/
theorem eta_second_pos_at_zero (η κ κ' η1 : ℝ) (hη : η < 0) (hκ' : 0 < κ') (h0 : η1 = 0) :
    0 < -η1 * κ - η * κ' := by
  rw [h0]
  nlinarith [mul_pos (neg_pos.mpr hη) hκ']

/-- A positive derivative at a zero gives the local sign pattern `- | +`. -/
theorem local_sign_of_hasDerivAt (f : ℝ → ℝ) (z d : ℝ) (hz : f z = 0) (hd : 0 < d)
    (h : HasDerivAt f d z) :
    ∃ δ > 0, (∀ x, z < x → x < z + δ → 0 < f x) ∧ (∀ x, z - δ < x → x < z → f x < 0) := by
  have hev : ∀ᶠ x in nhdsWithin z {z}ᶜ, 0 < slope f z x := h.tendsto_slope.eventually (lt_mem_nhds hd)
  rw [eventually_nhdsWithin_iff, Metric.eventually_nhds_iff] at hev
  obtain ⟨ε, hε, hball⟩ := hev
  have hs : ∀ x, |x - z| < ε → x ≠ z → 0 < f x / (x - z) := by
    intro x hx hne
    have := hball (by rwa [Real.dist_eq]) hne
    rwa [slope_def_field, hz, sub_zero] at this
  refine ⟨ε, hε, fun x h1 h2 => ?_, fun x h1 h2 => ?_⟩
  · have := hs x (by rw [abs_lt]; constructor <;> linarith) (ne_of_gt h1)
    rcases div_pos_iff.mp this with ⟨ha, _⟩ | ⟨_, hb⟩
    · exact ha
    · linarith
  · have := hs x (by rw [abs_lt]; constructor <;> linarith) (ne_of_lt h2)
    rcases div_pos_iff.mp this with ⟨_, hb⟩ | ⟨ha, _⟩
    · linarith
    · exact ha

theorem no_two_upcrossings (f : ℝ → ℝ) (hc : Continuous f)
    (hd : ∀ z, f z = 0 → ∃ d, 0 < d ∧ HasDerivAt f d z) {z1 z2 : ℝ}
    (h1 : f z1 = 0) (h2 : f z2 = 0) (hlt : z1 < z2) : False := by
  obtain ⟨d, hd0, hD⟩ := hd z1 h1
  obtain ⟨δ, hδ, hpos, -⟩ := local_sign_of_hasDerivAt f z1 d h1 hd0 hD
  set b := z1 + min (δ / 2) ((z2 - z1) / 2) with hbdef
  have hm1 : 0 < min (δ / 2) ((z2 - z1) / 2) := lt_min (by linarith) (by linarith)
  have hm2 : min (δ / 2) ((z2 - z1) / 2) ≤ δ / 2 := min_le_left _ _
  have hm3 : min (δ / 2) ((z2 - z1) / 2) ≤ (z2 - z1) / 2 := min_le_right _ _
  have hb1 : z1 < b := by linarith
  have hb3 : b < z2 := by linarith
  have fb : 0 < f b := hpos b hb1 (by linarith)
  set A : Set ℝ := Icc b z2 ∩ f ⁻¹' {0} with hA
  have hAc : IsClosed A := isClosed_Icc.inter (isClosed_singleton.preimage hc)
  have hAne : A.Nonempty := ⟨z2, ⟨hb3.le, le_rfl⟩, h2⟩
  have hAbdd : BddBelow A := ⟨b, fun x hx => hx.1.1⟩
  set m := sInf A with hmdef
  have hm : m ∈ A := hAc.csInf_mem hAne hAbdd
  have hfm : f m = 0 := hm.2
  have hbm : b < m := by
    rcases lt_or_eq_of_le hm.1.1 with h | h
    · exact h
    · exfalso; rw [← h] at hfm; linarith
  have hposm : ∀ x, b ≤ x → x < m → 0 < f x := by
    intro x hbx hxm
    by_contra hx
    replace hx := not_lt.mp hx
    obtain ⟨w, hw, hfw⟩ := intermediate_value_Icc' hbx hc.continuousOn ⟨hx, fb.le⟩
    have hwA : w ∈ A := ⟨⟨hw.1, by linarith [hw.2, hm.1.2]⟩, hfw⟩
    have := csInf_le hAbdd hwA
    linarith [hw.2]
  obtain ⟨d', hd', hD'⟩ := hd m hfm
  obtain ⟨δ', hδ', -, hneg⟩ := local_sign_of_hasDerivAt f m d' hfm hd' hD'
  set x := max (m - δ' / 2) ((b + m) / 2) with hx
  have hx1 : m - δ' / 2 ≤ x := le_max_left _ _
  have hx2 : (b + m) / 2 ≤ x := le_max_right _ _
  have hx3 : x < m := max_lt (by linarith) (by linarith)
  have := hneg x (by linarith) hx3
  have := hposm x (by linarith) hx3
  linarith

/-- **Uniqueness of the zero.**  A continuous real function whose every zero is a strict up-crossing
(positive derivative) has at most one zero. -/
theorem zero_unique_of_upcrossing (f : ℝ → ℝ) (hc : Continuous f)
    (hd : ∀ z, f z = 0 → ∃ d, 0 < d ∧ HasDerivAt f d z) {z1 z2 : ℝ}
    (h1 : f z1 = 0) (h2 : f z2 = 0) : z1 = z2 := by
  rcases lt_trichotomy z1 z2 with h | h | h
  · exact (no_two_upcrossings f hc hd h1 h2 h).elim
  · exact h
  · exact (no_two_upcrossings f hc hd h2 h1 h).elim

end Hyperops.Groups.Q71
