/-
# Wobble selection (Part A)

Formalization of the selection results of `theorems/wobble_selection.md`:

* `Hyperops.doubling_bounded_zero` — Theorem D.3: a bounded function satisfying the
  doubling law `p (2*b) = 2 * p b` vanishes identically.
* `Hyperops.periodic_convexOn_const` — Lemma 1.1: a `1`-periodic function that is convex
  on an open interval of length `> 1` is constant.
* `Hyperops.wobble_eq_zero_of_convexOn` / `Hyperops.theoremA_selection` — Theorem A(1):
  if `F b = b * Φa + p b` with `p` `1`-periodic, `p 1 = 0`, and `F` convex on an interval
  of length `> 1`, then `p ≡ 0`, i.e. `F b = b * Φa`.
-/
import Mathlib

namespace Hyperops

open Set

/-! ## Theorem D.3 : the doubling law plus boundedness forces `p ≡ 0`. -/

/-- Iterating the doubling law: `p (2 ^ k * b) = 2 ^ k * p b`. -/
theorem doubling_pow {p : ℝ → ℝ} (hd : ∀ b, p (2 * b) = 2 * p b) (k : ℕ) (b : ℝ) :
    p (2 ^ k * b) = 2 ^ k * p b := by
  induction k with
  | zero => simp
  | succ n ih =>
      have : (2 : ℝ) ^ (n + 1) * b = 2 * (2 ^ n * b) := by ring
      rw [this, hd, ih]; ring

/-- **Theorem D.3.** If `p` is bounded and satisfies the doubling law `p (2 * b) = 2 * p b`,
then `p` vanishes identically. -/
theorem doubling_bounded_zero (p : ℝ → ℝ) (hb : ∃ M, ∀ b, |p b| ≤ M)
    (hd : ∀ b, p (2 * b) = 2 * p b) : ∀ b, p b = 0 := by
  obtain ⟨M, hM⟩ := hb
  intro b
  by_contra hne
  have hpos : 0 < |p b| := abs_pos.mpr hne
  -- `2 ^ k * |p b| ≤ M` for every `k`
  have key : ∀ k : ℕ, (2 : ℝ) ^ k * |p b| ≤ M := by
    intro k
    have := hM (2 ^ k * b)
    rwa [doubling_pow hd k b, abs_mul, abs_of_nonneg (by positivity : (0:ℝ) ≤ 2 ^ k)] at this
  obtain ⟨k, hk⟩ := pow_unbounded_of_one_lt (M / |p b|) (by norm_num : (1:ℝ) < 2)
  have : M < 2 ^ k * |p b| := by
    rw [div_lt_iff₀ hpos] at hk; linarith
  exact absurd (key k) (not_le.mpr this)


/-! ## Two elementary consequences of convexity (secant-slope form). -/

/-- **Flat chord bound.** If a convex function takes the same value at the two endpoints of
a chord, it is bounded above by that value on the whole chord. -/
theorem ConvexOn.le_of_flat_chord {s : Set ℝ} {f : ℝ → ℝ} (hf : ConvexOn ℝ s f)
    {x z : ℝ} (hx : x ∈ s) (hz : z ∈ s) (heq : f x = f z) {w : ℝ} (hw : w ∈ Icc x z) :
    f w ≤ f x := by
  obtain ⟨hxw, hwz⟩ := hw
  rcases eq_or_lt_of_le hxw with rfl | hxw
  · exact le_rfl
  rcases eq_or_lt_of_le hwz with rfl | hwz
  · exact heq.ge
  by_contra hcon
  rw [not_le] at hcon
  have key := hf.slope_mono_adjacent hx hz hxw hwz
  have h1 : 0 < (f w - f x) / (w - x) := div_pos (by linarith) (by linarith)
  have h2 : (f z - f w) / (z - w) < 0 := div_neg_of_neg_of_pos (by linarith) (by linarith)
  linarith

/-- **Three equal values force local constancy.** If a convex function takes the same value
at three points `x < y < z`, it is constant on `[x, z]`. -/
theorem ConvexOn.eq_of_three_eq {s : Set ℝ} {f : ℝ → ℝ} (hf : ConvexOn ℝ s f)
    {x y z : ℝ} (hx : x ∈ s) (hz : z ∈ s) (hxy : x < y) (hyz : y < z)
    (h1 : f x = f y) (h2 : f y = f z) {w : ℝ} (hw : w ∈ Icc x z) : f w = f y := by
  have hsub : Icc x z ⊆ s := hf.1.ordConnected.out hx hz
  have hws : w ∈ s := hsub hw
  have hle : f w ≤ f y := by
    have := ConvexOn.le_of_flat_chord hf hx hz (h1.trans h2) hw
    linarith
  refine le_antisymm hle ?_
  rcases lt_trichotomy w y with hwy | rfl | hwy
  · have key := hf.slope_mono_adjacent hws hz hwy hyz
    have hzero : (f z - f y) / (z - y) = 0 := by rw [← h2]; simp
    rw [hzero] at key
    have hpos : (0:ℝ) < y - w := by linarith
    have := (div_le_iff₀ hpos).mp key
    linarith
  · exact le_rfl
  · have key := hf.slope_mono_adjacent hx hws hxy hwy
    have hzero : (f y - f x) / (y - x) = 0 := by rw [h1]; simp
    rw [hzero] at key
    have hpos : (0:ℝ) < w - y := by linarith
    have := (le_div_iff₀ hpos).mp key
    linarith


/-! ## Lemma 1.1 : a `1`-periodic function convex on an interval of length `> 1`
is constant. -/

/-- **Lemma 1.1.** A `1`-periodic function that is convex on an open interval of length
`ℓ > 1` is constant on all of `ℝ`. -/
theorem periodic_convexOn_const (p : ℝ → ℝ) (hp : Function.Periodic p 1)
    (c ℓ : ℝ) (hℓ : 1 < ℓ) (hc : ConvexOn ℝ (Ioo c (c + ℓ)) p) : ∀ x y, p x = p y := by
  -- a step `δ` small enough that `c+δ, c+2δ, c+δ+1, c+1+2δ` all lie in the interval
  obtain ⟨δ, hδpos, hδ1, hδ4⟩ : ∃ d : ℝ, 0 < d ∧ d < 1 ∧ d ≤ (ℓ - 1) / 4 :=
    ⟨min ((ℓ - 1) / 4) (1 / 2), lt_min (by linarith) (by norm_num),
      lt_of_le_of_lt (min_le_right _ _) (by norm_num), min_le_left _ _⟩
  have hx : c + δ ∈ Ioo c (c + ℓ) := ⟨by linarith, by linarith⟩
  have hxd : c + δ + δ ∈ Ioo c (c + ℓ) := ⟨by linarith, by linarith⟩
  have hx1 : c + δ + 1 ∈ Ioo c (c + ℓ) := ⟨by linarith, by linarith⟩
  have hx1d : c + δ + 1 + δ ∈ Ioo c (c + ℓ) := ⟨by linarith, by linarith⟩
  -- periodicity
  have per1 : p (c + δ + 1) = p (c + δ) := hp (c + δ)
  have per2 : p (c + δ + 1 + δ) = p (c + δ + δ) := by
    have h := hp (c + δ + δ)
    have e : c + δ + 1 + δ = c + δ + δ + 1 := by ring
    rw [e, h]
  -- `p (c+δ+δ) ≥ p (c+δ)` : the chord `[c+δ, c+δ+1]` is flat, so the next secant is ≥ 0
  have hge : p (c + δ) ≤ p (c + δ + δ) := by
    have hs := hc.slope_mono_adjacent hx hx1d (by linarith) (by linarith : c + δ + 1 < c + δ + 1 + δ)
    have hlhs : (p (c + δ + 1) - p (c + δ)) / (c + δ + 1 - (c + δ)) = 0 := by rw [per1]; simp
    rw [hlhs] at hs
    have hden : c + δ + 1 + δ - (c + δ + 1) = δ := by ring
    rw [hden] at hs
    have := (le_div_iff₀ hδpos).mp hs
    rw [per1, per2] at this
    linarith
  -- `p (c+δ+δ) ≤ p (c+δ)` : the flat chord bound
  have hle : p (c + δ + δ) ≤ p (c + δ) :=
    ConvexOn.le_of_flat_chord hc hx hx1 per1.symm ⟨by linarith, by linarith⟩
  have heqd : p (c + δ + δ) = p (c + δ) := le_antisymm hle hge
  -- three equal values at `c+δ < c+δ+δ < c+δ+1` ⟹ constant on `[c+δ, c+δ+1]`
  have const1 : ∀ w ∈ Icc (c + δ) (c + δ + 1), p w = p (c + δ + δ) := fun w hw =>
    ConvexOn.eq_of_three_eq hc hx hx1 (by linarith) (by linarith)
      heqd.symm (heqd.trans per1.symm) hw
  -- every real translates by an integer into `[c+δ, c+δ+1]`
  have main : ∀ y : ℝ, p y = p (c + δ + δ) := by
    intro y
    have h1 : c + δ - y ≤ ((⌈c + δ - y⌉ : ℤ) : ℝ) := Int.le_ceil _
    have h2 : ((⌈c + δ - y⌉ : ℤ) : ℝ) < c + δ - y + 1 := Int.ceil_lt_add_one _
    have hper : p (y + ((⌈c + δ - y⌉ : ℤ) : ℝ)) = p y := by
      have := hp.int_mul (⌈c + δ - y⌉ : ℤ) y
      simpa using this
    rw [← hper]
    exact const1 _ ⟨by linarith, by linarith⟩
  exact fun x y => (main x).trans (main y).symm


/-! ## Theorem A (selection form). -/

/-- Subtracting the linear map `b ↦ b * Φa` from a function convex on `s` leaves a convex
function. -/
theorem concaveOn_mul_const (s : Set ℝ) (hs : Convex ℝ s) (m : ℝ) :
    ConcaveOn ℝ s (fun b : ℝ => b * m) :=
  ⟨hs, fun _ _ _ _ _ _ _ _ _ => le_of_eq (by simp only [smul_eq_mul]; ring)⟩

/-- **Theorem A (1).** Let `F b = b * Φa + p b` with `p` `1`-periodic and `p 1 = 0`
(a *wobble*).  If `F` is convex on an open interval of length `> 1`, then the wobble
vanishes identically. -/
theorem wobble_eq_zero_of_convexOn (Φa : ℝ) (p F : ℝ → ℝ)
    (hp : Function.Periodic p 1) (hp1 : p 1 = 0)
    (hF : ∀ b, F b = b * Φa + p b)
    (c ℓ : ℝ) (hℓ : 1 < ℓ) (hconv : ConvexOn ℝ (Ioo c (c + ℓ)) F) :
    ∀ b, p b = 0 := by
  have hpconv : ConvexOn ℝ (Ioo c (c + ℓ)) p := by
    have h := hconv.sub (concaveOn_mul_const (Ioo c (c + ℓ)) (convex_Ioo c (c + ℓ)) Φa)
    have he : (F - fun b : ℝ => b * Φa) = p := by
      funext b; simp only [Pi.sub_apply, hF b]; ring
    rwa [he] at h
  intro b
  rw [periodic_convexOn_const p hp c ℓ hℓ hpconv b 1, hp1]

/-- **Theorem A (1), stated for `F`.** Under the same hypotheses `F` is the scalar action
`b ↦ b * Φa`. -/
theorem theoremA_selection (Φa : ℝ) (p F : ℝ → ℝ)
    (hp : Function.Periodic p 1) (hp1 : p 1 = 0)
    (hF : ∀ b, F b = b * Φa + p b)
    (c ℓ : ℝ) (hℓ : 1 < ℓ) (hconv : ConvexOn ℝ (Ioo c (c + ℓ)) F) :
    ∀ b, F b = b * Φa := by
  intro b
  rw [hF b, wobble_eq_zero_of_convexOn Φa p F hp hp1 hF c ℓ hℓ hconv b, add_zero]

/-- The concave case follows by applying the convex case to `-F`. -/
theorem theoremA_selection_concave (Φa : ℝ) (p F : ℝ → ℝ)
    (hp : Function.Periodic p 1) (hp1 : p 1 = 0)
    (hF : ∀ b, F b = b * Φa + p b)
    (c ℓ : ℝ) (hℓ : 1 < ℓ) (hconc : ConcaveOn ℝ (Ioo c (c + ℓ)) F) :
    ∀ b, F b = b * Φa := by
  have hnp : Function.Periodic (fun b => -p b) 1 := fun x => by simp [hp x]
  have key := wobble_eq_zero_of_convexOn (-Φa) (fun b => -p b) (fun b => -F b)
    hnp (by simp [hp1]) (fun b => by simp only [hF b]; ring) c ℓ hℓ hconc.neg
  intro b
  have := key b
  simp only [neg_eq_zero] at this
  rw [hF b, this, add_zero]


/-! ## Sharpness : length exactly `1` (closed interval) does not suffice. -/

/-- The sawtooth-parabola wobble `p b = ⌊b⌋-fractional part squared minus itself. -/
noncomputable def fractWobble (b : ℝ) : ℝ := (Int.fract b) ^ 2 - Int.fract b

theorem fractWobble_periodic : Function.Periodic fractWobble 1 := by
  intro x; simp [fractWobble, Int.fract_add_one]

theorem fractWobble_one : fractWobble 1 = 0 := by simp [fractWobble, Int.fract_one]

theorem fractWobble_eq_on_Icc {z : ℝ} (hz : z ∈ Icc (1:ℝ) 2) :
    fractWobble z = z ^ 2 - 3 * z + 2 := by
  obtain ⟨h1, h2⟩ := hz
  rcases h2.eq_or_lt with heq | h2'
  · subst heq; norm_num [fractWobble, Int.fract]
  · have hfl : ⌊z⌋ = 1 := by rw [Int.floor_eq_iff]; constructor <;> push_cast <;> linarith
    simp only [fractWobble, Int.fract, hfl]
    push_cast
    ring

theorem fractWobble_convexOn : ConvexOn ℝ (Icc (1:ℝ) 2) fractWobble := by
  refine ⟨convex_Icc 1 2, ?_⟩
  intro x hx y hy a b ha hb hab
  have hmem : a • x + b • y ∈ Icc (1:ℝ) 2 := convex_Icc 1 2 hx hy ha hb hab
  rw [fractWobble_eq_on_Icc hmem, fractWobble_eq_on_Icc hx, fractWobble_eq_on_Icc hy]
  simp only [smul_eq_mul]
  nlinarith [sq_nonneg (x - y), mul_nonneg ha hb]

/-- **Sharpness.**  There is a genuine wobble (`1`-periodic, vanishing at `1`) that is
convex on the *closed* interval `[1, 2]` of length exactly `1` yet does not vanish
identically.  So the hypothesis `ℓ > 1` in `periodic_convexOn_const` / Theorem A(1)
cannot be relaxed to `ℓ = 1` without an extra regularity assumption. -/
theorem exists_nonzero_wobble_convexOn_Icc :
    ∃ p : ℝ → ℝ, Function.Periodic p 1 ∧ p 1 = 0 ∧ ConvexOn ℝ (Icc (1:ℝ) 2) p ∧
      ∃ b, p b ≠ 0 :=
  ⟨fractWobble, fractWobble_periodic, fractWobble_one, fractWobble_convexOn,
    ⟨3 / 2, by rw [fractWobble_eq_on_Icc (by norm_num)]; norm_num⟩⟩

end Hyperops
