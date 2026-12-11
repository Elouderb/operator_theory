/-
# Construction A as an Archimedean t-norm / copula: clean lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\tnorm_copula.md`.

* `rank_constancy`      : with Φ t = (1-q) t + q log t, the transported (identity-1) law z = T(x,y), i.e.
                          Φ z = Φ x + Φ y - Φ 1, holds iff (1-q)(x+y-1-z) = q log (z/(xy)):
                          Łukasiewicz defect and product defect are proportional with ratio c = q/(1-q).
* `gen_tendsto_atTop`   : for q > 0 the additive generator g = (1-q)(1-x) - q log x → +∞ as x → 0⁺ (strict t-norm).
* `mult_gen`            : exp (-g/q) = x · exp (α (x-1)), α = (1-q)/q: the multiplicative generator is the normalised
                          universal chart σ_q; it is an analytic conjugacy of T_q to the product.
* `third_mono_at_one`   : at x = 1, V'^2 + V V'' = q((2+s)q - (1+s)) for V = 1/Φ'_{s,q} (V(1)=1, V'(1)=q,
                          V''(1) = q^2 + q(sq - s - 1)): the 3-copula threshold q ≥ (1+s)/(2+s).
* `threshold_crossover` : q = (1+s)/(2+s) ⇔ c = q/(1-q) = 1+s.
* `P4_root`             : r = (4 - √10)/6 is a root of P₄ = 6u² - 8u + 1 (4-copula threshold on s = 1).
* `clayton_tau`         : on the Box–Cox slice, τ = (q-1)/(q+1) = -1/(1+2c).
-/
import Mathlib

namespace Hyperops.TNorm

open Real Filter Topology

/-- Construction A generator. -/
noncomputable def Phi (q t : ℝ) : ℝ := (1 - q) * t + q * Real.log t

theorem rank_constancy (q x y z : ℝ) (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    Phi q z = Phi q x + Phi q y - Phi q 1 ↔
      (1 - q) * (x + y - 1 - z) = q * Real.log (z / (x * y)) := by
  have hl : Real.log (z / (x * y)) = Real.log z - Real.log x - Real.log y := by
    rw [Real.log_div hz.ne' (mul_pos hx hy).ne', Real.log_mul hx.ne' hy.ne']; ring
  rw [hl]
  unfold Phi
  rw [Real.log_one]
  constructor <;> intro h <;> linarith

/-- The additive generator of the re-centred t-norm. -/
noncomputable def gen (q x : ℝ) : ℝ := (1 - q) * (1 - x) - q * Real.log x

theorem gen_tendsto_atTop (q : ℝ) (hq : 0 < q) :
    Tendsto (gen q) (𝓝[>] 0) atTop := by
  have hlog : Tendsto (fun x => -(q * Real.log x)) (𝓝[>] (0:ℝ)) atTop := by
    have h1 : Tendsto (fun x => q * Real.log x) (𝓝[>] (0:ℝ)) atBot :=
      Tendsto.const_mul_atBot hq Real.tendsto_log_nhdsGT_zero
    exact tendsto_neg_atBot_atTop.comp h1
  have hlin : Tendsto (fun x : ℝ => (1 - q) * (1 - x)) (𝓝[>] (0:ℝ)) (𝓝 ((1 - q) * (1 - 0))) := by
    have : Continuous (fun x : ℝ => (1 - q) * (1 - x)) := by continuity
    exact (this.tendsto 0).mono_left nhdsWithin_le_nhds
  have := hlin.add_atTop hlog
  refine this.congr' (Eventually.of_forall fun x => ?_)
  simp [gen, sub_eq_add_neg]

theorem mult_gen (q x : ℝ) (hq : 0 < q) (hx : 0 < x) :
    Real.exp (-(gen q x) / q) = x * Real.exp ((1 - q) / q * (x - 1)) := by
  have : -(gen q x) / q = Real.log x + (1 - q) / q * (x - 1) := by
    unfold gen; field_simp; ring
  rw [this, Real.exp_add, Real.exp_log hx]

theorem third_mono_at_one (q s : ℝ) :
    q ^ 2 + (q ^ 2 + q * (s * q - s - 1)) = q * ((2 + s) * q - (1 + s)) := by ring

theorem threshold_crossover (s : ℝ) (hs : -1 < s) :
    let q := (1 + s) / (2 + s); q / (1 - q) = 1 + s := by
  intro q
  have h2 : (2 + s) ≠ 0 := by linarith
  have h1 : 1 - q = 1 / (2 + s) := by simp only [q]; field_simp; ring
  rw [h1]; simp only [q]; field_simp

theorem P4_root : 6 * ((4 - Real.sqrt 10) / 6) ^ 2 - 8 * ((4 - Real.sqrt 10) / 6) + 1 = 0 := by
  have h : Real.sqrt 10 ^ 2 = 10 := Real.sq_sqrt (by norm_num)
  nlinarith [h]

theorem clayton_tau (q : ℝ) (h0 : 0 ≤ q) (h1 : q < 1) :
    (q - 1) / (q + 1) = -1 / (1 + 2 * (q / (1 - q))) := by
  have ha : (1 - q) ≠ 0 := by linarith
  have hb : (q + 1) ≠ 0 := by linarith
  have hc : 1 + 2 * (q / (1 - q)) = (1 + q) / (1 - q) := by field_simp; ring
  rw [hc]; field_simp; ring

end Hyperops.TNorm
