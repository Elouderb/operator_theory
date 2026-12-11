/-
# Cross-interpolation of the three distinguished slices: exact identities

Informal source: `claudes_corner/notes/opgroups2/cross_interpolation.md`.

Slices of the (s,q) surface as functions of `v = 1/x`: `G₁ = (1-q) + q v` (s = 1, arithmetic),
`G₀ = v^q` (s = 0), `G₋₁ = 1/((1-q) + q/v)` (s = -1, harmonic).  Methods on `Φ'`: A (arithmetic),
G (geometric), H (harmonic).

1. `dual_pair_product` : `G_{1,q}(x) · G_{-1,1-q}(x) · x = 1` (the Kubo–Ando dual pair (s,q) ↔ (-s,1-q), s = 1).
2. `AH_weighted_product` : `A_λ(a,b) · H_{1-λ}(a,b) = a b` (Matkowski-type invariance; λ = 1/2 is the AHM).
3. `AHM_limit_sq` : if the AHM iterates both converge to `L`, then `L² = a b` (so `L = √(ab)`).
4. `half_mean_AG` : `M_{1/2} = (A + G)/2` and `half_mean_HG` : `M_{-1/2} = H(H, G)` (equal weights),
   in square-root variables.
5. `duality_A_H` : the inversion `y ↦ P/y` exchanges A and H (and fixes G): the q = 1/2 duality.
6. `quarter_word` : the depth-3 word `A(G(G₁, A(G₀, G₋₁)), A(G₀, A(G₁, G₀)))` equals `M_{1/4}` at q = 1/2
   (variables `v = w⁴`).
7. `H_word_center` : `H(A(G₁,G₀), A(G₀,G₋₁)) = G₀` at q = 1/2.
8. `jet3_affine` : the 3-jet of the arithmetic, geometric (squared form) and harmonic means of two germs with the
   same 1-jet is the affine blend (the core of the "3-jet triangle" theorem), stated for equal weights at order 3.
-/
import Mathlib

namespace Hyperops.Groups.CrossInterpolation

/-- 1. The dual pair `(1,q)` and `(-1,1-q)`: `((1-q) + q/x) · (1/(q + (1-q)x)) · x = 1`. -/
theorem dual_pair_product {q x : ℝ} (hx : 0 < x) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    ((1 - q) + q / x) * (1 / (q + (1 - q) * x)) * x = 1 := by
  have hx0 : x ≠ 0 := ne_of_gt hx
  have hd : q + (1 - q) * x ≠ 0 := by
    rcases eq_or_lt_of_le hq0 with h | h
    · subst h; simp; exact hx0
    · have : 0 < q + (1 - q) * x := by nlinarith
      exact ne_of_gt this
  field_simp
  ring

/-- 2. Weighted arithmetic times complementary weighted harmonic is the product. -/
theorem AH_weighted_product {a b l : ℝ} (ha : 0 < a) (hb : 0 < b) (hl0 : 0 ≤ l) (hl1 : l ≤ 1) :
    ((1 - l) * a + l * b) * (1 / (l / a + (1 - l) / b)) = a * b := by
  have ha0 : a ≠ 0 := ne_of_gt ha
  have hb0 : b ≠ 0 := ne_of_gt hb
  have hden : l / a + (1 - l) / b ≠ 0 := by
    have h1 : 0 ≤ l / a := div_nonneg hl0 ha.le
    have h2 : 0 ≤ (1 - l) / b := div_nonneg (by linarith) hb.le
    rcases eq_or_lt_of_le hl0 with h | h
    · subst h
      have : 0 < (1 - 0) / b := by rw [sub_zero]; exact one_div_pos.mpr hb
      linarith
    · have : 0 < l / a := div_pos h ha
      linarith
  have key : l / a + (1 - l) / b = ((1 - l) * a + l * b) / (a * b) := by
    field_simp; ring
  rw [key]
  have hn : (1 - l) * a + l * b ≠ 0 := by
    intro h0
    rw [h0, zero_div] at key
    exact hden key
  field_simp

/-- One AHM step preserves the product. -/
theorem AHM_step_product {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    ((a + b) / 2) * (2 * a * b / (a + b)) = a * b := by
  have : a + b ≠ 0 := by positivity
  field_simp

/-- 3. If the AHM iterates `(aₙ, hₙ)` (which preserve the product) both converge to `L`, then `L² = a₀ h₀`. -/
theorem AHM_limit_sq (a h : ℕ → ℝ) (L : ℝ) (P : ℝ)
    (hprod : ∀ n, a n * h n = P)
    (ha : Filter.Tendsto a Filter.atTop (nhds L)) (hh : Filter.Tendsto h Filter.atTop (nhds L)) :
    L * L = P := by
  have hm : Filter.Tendsto (fun n => a n * h n) Filter.atTop (nhds (L * L)) := ha.mul hh
  have hc : Filter.Tendsto (fun n => a n * h n) Filter.atTop (nhds P) := by
    simp only [hprod]; exact tendsto_const_nhds
  exact tendsto_nhds_unique hm hc

/-- 4a. `M_{1/2}(a², b²) = ((a+b)/2)² = (A + G)/2` with `A = (a²+b²)/2`, `G = ab`. -/
theorem half_mean_AG (a b : ℝ) : ((a + b) / 2) ^ 2 = ((a ^ 2 + b ^ 2) / 2 + a * b) / 2 := by ring

/-- 4b. `M_{-1/2}(a², b²) = H(H(a²,b²), ab)` for `a, b > 0`. -/
theorem half_mean_HG {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    1 / (((1 / a + 1 / b) / 2) ^ 2) =
      2 * (2 * a ^ 2 * b ^ 2 / (a ^ 2 + b ^ 2)) * (a * b) /
        (2 * a ^ 2 * b ^ 2 / (a ^ 2 + b ^ 2) + a * b) := by
  have h1 : a ^ 2 + b ^ 2 ≠ 0 := by positivity
  have h2 : a + b ≠ 0 := by positivity
  have h3 : 2 * a ^ 2 * b ^ 2 / (a ^ 2 + b ^ 2) + a * b ≠ 0 := by positivity
  have ha0 : a ≠ 0 := ne_of_gt ha
  have hb0 : b ≠ 0 := ne_of_gt hb
  field_simp
  ring

/-- 5. The inversion `y ↦ P/y` sends the arithmetic mean to the harmonic mean. -/
theorem duality_A_H {P a b : ℝ} (hP : 0 < P) (ha : 0 < a) (hb : 0 < b) :
    P / ((a + b) / 2) = 2 * (P / a) * (P / b) / (P / a + P / b) := by
  have : a + b ≠ 0 := by positivity
  have hPa : P / a + P / b ≠ 0 := by positivity
  have ha0 : a ≠ 0 := ne_of_gt ha
  have hb0 : b ≠ 0 := ne_of_gt hb
  have hP0 : P ≠ 0 := ne_of_gt hP
  field_simp
  ring

/-- 6. The quarter word at q = 1/2, `v = w⁴`, `w > 0`:
`G₁ = (1+w⁴)/2`, `G₀ = w²`, `A(G₀,G₋₁) = w²(1+w²)²/(2(1+w⁴))`, so `G(G₁, A(G₀,G₋₁)) = w(1+w²)/2`,
`A(G₀, A(G₁,G₀)) = (1+6w²+w⁴)/8`, and their arithmetic mean is `((1+w)/2)⁴ = M_{1/4}(1, w⁴)`. -/
theorem quarter_word {w : ℝ} (hw : 0 < w) :
    let G1 := (1 + w ^ 4) / 2
    let G0 := w ^ 2
    let Gm1 := 2 * w ^ 4 / (1 + w ^ 4)
    (Real.sqrt (G1 * ((G0 + Gm1) / 2)) + (G0 + (G1 + G0) / 2) / 2) / 2 = ((1 + w) / 2) ^ 4 := by
  intro G1 G0 Gm1
  have h4 : (1 + w ^ 4) ≠ 0 := by positivity
  have hsq : G1 * ((G0 + Gm1) / 2) = (w * (1 + w ^ 2) / 2) ^ 2 := by
    simp only [G1, G0, Gm1]
    field_simp
    ring
  rw [hsq, Real.sqrt_sq (by positivity)]
  simp only [G1, G0]
  ring

/-- 7. `H(A(G₁,G₀), A(G₀,G₋₁)) = G₀` at q = 1/2 (variables `v = w²`). -/
theorem H_word_center {w : ℝ} (hw : 0 < w) :
    let G1 := (1 + w ^ 2) / 2
    let G0 := w
    let Gm1 := 2 * w ^ 2 / (1 + w ^ 2)
    let a := (G1 + G0) / 2
    let b := (G0 + Gm1) / 2
    2 * a * b / (a + b) = G0 := by
  intro G1 G0 Gm1 a b
  have h2 : (1 + w ^ 2) ≠ 0 := by positivity
  have h1 : (1 + w) ≠ 0 := by positivity
  simp only [a, b, G1, G0, Gm1]
  field_simp

/-- 8. Third-order jet: for germs `f = 1 + c₁u + f₂u² + f₃u³`, `g = 1 + c₁u + g₂u² + g₃u³` with the SAME 1-jet,
the geometric mean (in squared form `f g = m²`) and the harmonic mean (`m (f+g) = 2 f g`) agree with the
arithmetic mean `m = 1 + c₁u + ((f₂+g₂)/2)u² + ((f₃+g₃)/2)u³` modulo `u⁴`: the residual polynomials have
vanishing coefficients through `u³`; the remainders are `u⁴ (Δ₂ + Δ₃u)²/4` and `u⁴ (Δ₂ + Δ₃u)²/2`. -/
theorem jet3_affine (c f2 f3 g2 g3 u : ℝ) :
    let f := 1 + c * u + f2 * u ^ 2 + f3 * u ^ 3
    let g := 1 + c * u + g2 * u ^ 2 + g3 * u ^ 3
    let m := 1 + c * u + (f2 + g2) / 2 * u ^ 2 + (f3 + g3) / 2 * u ^ 3
    (∃ r : ℝ, m ^ 2 - f * g = u ^ 4 * r) ∧ (∃ r : ℝ, m * (f + g) - 2 * f * g = u ^ 4 * r) := by
  intro f g m
  refine ⟨⟨(f2 + f3 * u - g2 - g3 * u) ^ 2 / 4, ?_⟩, ⟨(f2 + f3 * u - g2 - g3 * u) ^ 2 / 2, ?_⟩⟩
  · simp only [m, f, g]; ring
  · simp only [m, f, g]; ring

end Hyperops.Groups.CrossInterpolation
