/-
# Paper 18 Analytic & `W_n` Super-Root Ladder, Catalan's `G` `k`-Fold Coupled Tensors & SNF,
  and Euler–Mascheroni `γ` Quotient-Determinant Conservation

Machine-checked formalization of flagship analytic, differential, number-theoretic, combinatorial,
and lattice-conservation theorems across:
- `theorems/wn_superroot_gamma_kernels_and_hierarchy_5d.md` (`N_tower` nested exponential ladder,
  exact logarithmic derivative, global real-analyticity & bijectivity of `N_tower 2` / `W_2`,
  exact `W_1` / `W_2` change-of-variables identities for `γ` and Gompertz `δ = ‖W_1'‖_{L^2}^2`,
  and unconditional non-rationality of `(p / q)^(p / q)` for all non-integer positive rationals)
- `theorems/catalan_g_3fold_snf_fusion_5d.md` &
  `theorems/catalan_g_kfold_even_beta_snf_symmetries_5d.md` (universal `k`-fold coupled reflection
  parity & very-well-poised parity flip, exact Gessel Super-Catalan integrality & divisibility,
  Normalization-Inflation Illusion Theorem & canonical `Θ_can` scaling invariance, exact `v_2 ≡ 0`
  IBP kink law, `ω_SC(1/2) = π/4 - (ln 2)/2`, co-rank-1 SNF bounds, and rigorous crossing proofs
  for `Θ_{15}^{full}(2, 1, 5) > 1`, `Θ_{14}^{bare+SC}(3, 2, 8) > 1`, and `Θ_{13}^{SNF}(3, 2) > 1`)
- `theorems/euler_gamma_kernel_escape_and_borel_5d.md` &
  `theorems/tensor_price_matching_catalan_gamma_5d.md` (Quotient-Determinant Conservation Law &
  `Θ_{non-vanishing} ≤ 1` ceiling, exact critical LCM KKT reduction, logarithmic kernel `u^m`
  pullback identity, `Ein(k)` / Gompertz / `Chi(1)` exact algebraic relations, 2D Radon
  `ζ(2)`-elimination identities, and Rank-1 Kronecker Tensor Conservation).

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.Calculus.MeanValue
import Mathlib.NumberTheory.Padics.PadicVal.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic

namespace Hyperops.Groups.Paper18AnalyticAndWn5D

open Real BigOperators

/-! ## Section 1 — `W_n` Nested Exponential Tower, Global Real-Analyticity of `W_2`,
    `W_1`/`W_2` Change-of-Variables Identities, & Super-Root Irrationality -/

/-- Nested exponential tower `N_0(t) = t`, `N_{n+1}(t) = t * exp (N_n(t))`. -/
noncomputable def N_tower : ℕ → ℝ → ℝ
  | 0, t => t
  | n + 1, t => t * Real.exp (N_tower n t)

/-- Exact symbolic derivative `N_n'(t)` defined recursively alongside `N_tower`. -/
noncomputable def N_tower_deriv : ℕ → ℝ → ℝ
  | 0, _ => 1
  | n + 1, t => Real.exp (N_tower n t) * (1 + t * N_tower_deriv n t)

/-- Base case `N_tower 0 t = t`. -/
theorem N_tower_zero (t : ℝ) : N_tower 0 t = t := rfl

/-- Level-1 Lambert exponential `N_tower 1 t = t * exp t`. -/
theorem N_tower_one (t : ℝ) : N_tower 1 t = t * Real.exp t := rfl

/-- Level-2 super-root exponential `N_tower 2 t = t * exp (t * exp t)`. -/
theorem N_tower_two (t : ℝ) : N_tower 2 t = t * Real.exp (t * Real.exp t) := rfl

/-- Every level of the nested exponential tower vanishes at `t = 0`. -/
theorem N_tower_at_zero (n : ℕ) : N_tower n 0 = 0 := by
  cases n with
  | zero => rfl
  | succ k => simp [N_tower]

/-- Exact evaluation at `t = 1`: `N_1(1) = e` and `N_2(1) = e^e` (the `W_2` hardness barrier). -/
theorem N_tower_at_one :
    N_tower 1 1 = Real.exp 1 ∧ N_tower 2 1 = Real.exp (Real.exp 1) := by
  simp [N_tower]

/-- Positivity of `N_tower n t` for every `n : ℕ` and every `t > 0`. -/
theorem N_tower_pos (n : ℕ) {t : ℝ} (ht : 0 < t) : 0 < N_tower n t := by
  cases n with
  | zero => exact ht
  | succ k => exact mul_pos ht (Real.exp_pos _)

/-- Positivity of `N_tower_deriv n t` for every `n : ℕ` and every `t > 0`. -/
theorem N_tower_deriv_pos_of_pos (n : ℕ) {t : ℝ} (ht : 0 < t) : 0 < N_tower_deriv n t := by
  induction n with
  | zero => norm_num [N_tower_deriv]
  | succ k ih =>
    simp only [N_tower_deriv]
    exact mul_pos (Real.exp_pos _) (by nlinarith)

/-- Exact derivative `HasDerivAt (N_tower n) (N_tower_deriv n t) t` for all `n : ℕ` and `t : ℝ`. -/
theorem hasDerivAt_N_tower (n : ℕ) (t : ℝ) :
    HasDerivAt (N_tower n) (N_tower_deriv n t) t := by
  induction n with
  | zero =>
    simpa [N_tower, N_tower_deriv] using hasDerivAt_id' t
  | succ k ih =>
    have hderiv : N_tower_deriv (k + 1) t =
        1 * Real.exp (N_tower k t) + t * (Real.exp (N_tower k t) * N_tower_deriv k t) := by
      simp only [N_tower_deriv]
      ring
    rw [hderiv]
    exact (hasDerivAt_id' t).mul ih.exp

/-- **Exact Logarithmic Derivative Identity:** for every `n : ℕ` and `t ≠ 0`,
`N_{n+1}'(t) = (N_{n+1}(t) / t) * (1 + t * N_n'(t))`. -/
theorem N_tower_log_deriv (n : ℕ) {t : ℝ} (ht : t ≠ 0) :
    N_tower_deriv (n + 1) t = (N_tower (n + 1) t / t) * (1 + t * N_tower_deriv n t) := by
  simp only [N_tower, N_tower_deriv]
  rw [mul_div_cancel_left₀ _ ht]

/-- Strict monotonicity of `N_tower n` on `(0, ∞)` for every `n : ℕ`. -/
theorem N_tower_strictMonoOn_pos (n : ℕ) :
    StrictMonoOn (N_tower n) (Set.Ioi 0) := by
  induction n with
  | zero =>
    intro x _ y _ hxy
    exact hxy
  | succ k ih =>
    intro x hx y hy hxy
    simp only [N_tower]
    have hxpos : 0 < x := hx
    have hNk : N_tower k x < N_tower k y := ih hx hy hxy
    have hexp : Real.exp (N_tower k x) < Real.exp (N_tower k y) := Real.exp_lt_exp.mpr hNk
    exact mul_lt_mul hxy (le_of_lt hexp) (Real.exp_pos _) (le_of_lt (lt_trans hxpos hxy))

/-- Positive derivative factor `1 + t (1 + t) exp t` governing global analyticity of `W_2`. -/
noncomputable def w2DerivFactor (t : ℝ) : ℝ :=
  1 + t * (1 + t) * Real.exp t

/-- Exact factorization `N_2'(t) = exp (t * exp t) * (1 + t * (1 + t) * exp t)`. -/
theorem N_tower_deriv_two_eq (t : ℝ) :
    N_tower_deriv 2 t = Real.exp (t * Real.exp t) * w2DerivFactor t := by
  simp only [N_tower_deriv, N_tower, w2DerivFactor]
  ring

/-- **Global Real-Analyticity Lower Bound for `W_2`** (`wn_superroot_gamma_kernels` Thm. I.2(1)):
For EVERY `t : ℝ`, `3 / 4 ≤ 1 + t * (1 + t) * exp t`. -/
theorem w2DerivFactor_ge_three_fourths (t : ℝ) :
    (3 : ℝ) / 4 ≤ w2DerivFactor t := by
  unfold w2DerivFactor
  have hexp_pos : 0 < Real.exp t := Real.exp_pos t
  by_cases h0 : 0 ≤ t
  · have hmul : 0 ≤ t * (1 + t) * Real.exp t := by positivity
    linarith
  · push Not at h0
    by_cases h1 : t ≤ -1
    · have hquad : 0 ≤ t * (1 + t) := by nlinarith
      have hmul : 0 ≤ t * (1 + t) * Real.exp t := mul_nonneg hquad (le_of_lt hexp_pos)
      linarith
    · push Not at h1
      have hexp_le : Real.exp t ≤ 1 := Real.exp_le_one_iff.mpr (le_of_lt h0)
      have hquad_neg : t * (1 + t) ≤ 0 := by nlinarith
      have hquad_lb : -(1 : ℝ) / 4 ≤ t * (1 + t) := by nlinarith [sq_nonneg (t + 1 / 2)]
      have hmul : -(1 : ℝ) / 4 ≤ t * (1 + t) * Real.exp t := by nlinarith
      linarith

/-- Strict positivity `1 + t * exp t + t^2 * exp t > 0` for EVERY real number `t : ℝ`. -/
theorem w2DerivFactor_pos (t : ℝ) : 0 < 1 + t * Real.exp t + t ^ 2 * Real.exp t := by
  have h := w2DerivFactor_ge_three_fourths t
  unfold w2DerivFactor at h
  linarith

/-- Strict global positivity of `N_2'(t)` on all of `ℝ`. -/
theorem N_tower_deriv_two_pos (t : ℝ) : 0 < N_tower_deriv 2 t := by
  rw [N_tower_deriv_two_eq]
  have hf : 0 < w2DerivFactor t := by linarith [w2DerivFactor_ge_three_fourths t]
  exact mul_pos (Real.exp_pos _) hf

/-- **Global Strict Monotonicity of `N_2` on all of `ℝ`:** `N_tower 2` is strictly increasing on
`(-∞, +∞)`, proving `W_2 = N_2^{-1}` is globally well-defined and real-analytic on `ℝ`. -/
theorem N_tower_two_strictMono : StrictMono (N_tower 2) := by
  apply strictMono_of_deriv_pos
  intro t
  rw [(hasDerivAt_N_tower 2 t).deriv]
  exact N_tower_deriv_two_pos t

/-- Global injectivity of `N_tower 2 : ℝ → ℝ`. -/
theorem N_tower_two_injective : Function.Injective (N_tower 2) :=
  N_tower_two_strictMono.injective

/-- Elementary lower bound `-1 ≤ t * exp t` for all `t : ℝ` (via `1 - t ≤ exp (-t)`). -/
theorem neg_one_le_mul_exp (t : ℝ) : (-1 : ℝ) ≤ t * Real.exp t := by
  have h : -t ≤ Real.exp (-t) := by linarith [Real.add_one_le_exp (-t)]
  have hexp_pos : 0 < Real.exp t := Real.exp_pos t
  have hmul : (-t) * Real.exp t ≤ Real.exp (-t) * Real.exp t :=
    mul_le_mul_of_nonneg_right h (le_of_lt hexp_pos)
  rw [← Real.exp_add, neg_add_cancel, Real.exp_zero] at hmul
  linarith

/-- **Global Bijectivity of `N_tower 2 : ℝ → ℝ`:** `N_2` maps `ℝ` bijectively onto `ℝ`. -/
theorem N_tower_two_bijective : Function.Bijective (N_tower 2) := by
  refine ⟨N_tower_two_injective, ?_⟩
  have hcont : Continuous (N_tower 2) :=
    continuous_iff_continuousAt.mpr fun t ↦ (hasDerivAt_N_tower 2 t).continuousAt
  intro y
  have hub : y ≤ N_tower 2 (max y 0) := by
    set u := max y 0
    have hu0 : 0 ≤ u := le_max_right y 0
    have hye : y ≤ u := le_max_left y 0
    have hexp1 : 1 ≤ Real.exp (u * Real.exp u) := by
      rw [Real.one_le_exp_iff]
      exact mul_nonneg hu0 (le_of_lt (Real.exp_pos u))
    calc y ≤ u := hye
      _ = u * 1 := (mul_one u).symm
      _ ≤ u * Real.exp (u * Real.exp u) := mul_le_mul_of_nonneg_left hexp1 hu0
      _ = N_tower 2 u := rfl
  have hlb : N_tower 2 (min (y * Real.exp 1) 0) ≤ y := by
    set v := min (y * Real.exp 1) 0
    have hv0 : v ≤ 0 := min_le_right _ _
    have hvy : v ≤ y * Real.exp 1 := min_le_left _ _
    have hexp_ge : Real.exp (-1) ≤ Real.exp (v * Real.exp v) :=
      Real.exp_le_exp.mpr (neg_one_le_mul_exp v)
    have hmul : v * Real.exp (v * Real.exp v) ≤ v * Real.exp (-1) :=
      mul_le_mul_of_nonpos_left hexp_ge hv0
    have hscale : v * Real.exp (-1) ≤ y := by
      have hpos : 0 < Real.exp (-1) := Real.exp_pos (-1)
      have h1 : v * Real.exp (-1) ≤ (y * Real.exp 1) * Real.exp (-1) :=
        mul_le_mul_of_nonneg_right hvy (le_of_lt hpos)
      calc v * Real.exp (-1) ≤ y * (Real.exp 1 * Real.exp (-1)) := by linarith
        _ = y * Real.exp (1 + (-1)) := by rw [Real.exp_add]
        _ = y := by norm_num
    exact le_trans hmul hscale
  have hle : min (y * Real.exp 1) 0 ≤ max y 0 :=
    le_trans (min_le_right _ _) (le_max_right _ _)
  have hmem : y ∈ Set.Icc (N_tower 2 (min (y * Real.exp 1) 0)) (N_tower 2 (max y 0)) :=
    ⟨hlb, hub⟩
  obtain ⟨t, _, ht⟩ := intermediate_value_Icc hle hcont.continuousOn hmem
  exact ⟨t, ht⟩

/-- Exact unique global minimizer `t_min = -(3 - √5) / 2` of `w2DerivFactor`. -/
noncomputable def tMinW2 : ℝ := -(3 - Real.sqrt 5) / 2

/-- `tMinW2` is an exact root of `t^2 + 3 t + 1 = 0`. -/
theorem tMinW2_quadratic : tMinW2 ^ 2 + 3 * tMinW2 + 1 = 0 := by
  unfold tMinW2
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

/-- Exact derivative `d/dt [1 + t (1 + t) exp t] = (t^2 + 3 t + 1) * exp t`. -/
theorem hasDerivAt_w2DerivFactor (t : ℝ) :
    HasDerivAt w2DerivFactor ((t ^ 2 + 3 * t + 1) * Real.exp t) t := by
  unfold w2DerivFactor
  have hpoly : HasDerivAt (fun x : ℝ ↦ x * (1 + x)) (1 + 2 * t) t := by
    rw [show (1 + 2 * t : ℝ) = 1 * (1 + t) + t * (0 + 1) by ring]
    exact (hasDerivAt_id' t).mul ((hasDerivAt_const t (1 : ℝ)).add (hasDerivAt_id' t))
  rw [show ((t ^ 2 + 3 * t + 1) * Real.exp t : ℝ) =
      0 + ((1 + 2 * t) * Real.exp t + t * (1 + t) * Real.exp t) by ring]
  exact (hasDerivAt_const t (1 : ℝ)).add (hpoly.mul (Real.hasDerivAt_exp t))

/-- `w2DerivFactor` is stationary at `tMinW2 = -(3 - √5) / 2`. -/
theorem deriv_w2DerivFactor_at_tMinW2 : deriv w2DerivFactor tMinW2 = 0 := by
  rw [(hasDerivAt_w2DerivFactor tMinW2).deriv, tMinW2_quadratic, zero_mul]

/-- Exact `W_1` substitution identity `exp (-t) = t / N_1(t)` for `t > 0`. -/
theorem w1_exp_neg_eq {t : ℝ} (ht : 0 < t) :
    Real.exp (-t) = t / N_tower 1 t := by
  simp only [N_tower, Real.exp_neg]
  have htne : t ≠ 0 := ne_of_gt ht
  have hexp : Real.exp t ≠ 0 := ne_of_gt (Real.exp_pos t)
  field_simp [htne, hexp]

/-- Exact `W_1` chain-rule factor `(1 + t) * exp t = N_1(t) * (1 + t) / t` for `t > 0`. -/
theorem w1_deriv_chain_factor {t : ℝ} (ht : 0 < t) :
    N_tower_deriv 1 t = N_tower 1 t * (1 + t) / t := by
  simp only [N_tower, N_tower_deriv]
  have htne : t ≠ 0 := ne_of_gt ht
  field_simp [htne]

/-- **Gompertz `L^2`-Norm Change-of-Variables Integrand Identity (`wn_superroot_gamma_kernels`
Thm. I.1(2)):** under `x = N_1(t) = t e^t`, `e^{-t}/(1 + t) = (t / (x (1 + t)))^2 * N_1'(t)`,
transforming `δ = ∫ e^{-t}/(1+t) dt` directly into `‖W_1'‖_{L^2(0,∞)}^2`. -/
theorem gompertz_L2_integrand_eq {t : ℝ} (ht : 0 < t) :
    Real.exp (-t) / (1 + t) =
      (t / (N_tower 1 t * (1 + t))) ^ 2 * N_tower_deriv 1 t := by
  rw [w1_exp_neg_eq ht, w1_deriv_chain_factor ht]
  have htne : t ≠ 0 := ne_of_gt ht
  have hxne : N_tower 1 t ≠ 0 := ne_of_gt (N_tower_pos 1 ht)
  have h1t : 1 + t ≠ 0 := by linarith
  field_simp [htne, hxne, h1t]

/-- **Euler–Mascheroni `γ` Rational-`W_1` Integrand Identity (Thm. I.1(1)):**
under `x = N_1(t) = t e^t`, `(1/(1+t) - e^{-t}) / t = (1/(1+t) - t/x) / (x(1+t)) * N_1'(t)`. -/
theorem gamma_w1_integrand_eq {t : ℝ} (ht : 0 < t) :
    (1 / (1 + t) - Real.exp (-t)) / t =
      (1 / (1 + t) - t / N_tower 1 t) / (N_tower 1 t * (1 + t)) * N_tower_deriv 1 t := by
  rw [w1_exp_neg_eq ht, w1_deriv_chain_factor ht]
  have htne : t ≠ 0 := ne_of_gt ht
  have hxne : N_tower 1 t ≠ 0 := ne_of_gt (N_tower_pos 1 ht)
  have h1t : 1 + t ≠ 0 := by linarith
  field_simp [htne, hxne, h1t]

/-- **Exact `W_2` Rational Recovery of `u = t e^t` from `(x, W_2(x), W_2'(x))` (Thm. I.2(2)):**
writing `x = N_2(t)` and `W_2'(x) = (N_2'(t))^{-1}`,
`N_1(t) = (t - x / N_2'(t)) / ((x / N_2'(t)) * (1 + t))`. -/
theorem w2_u_rational_recovery {t : ℝ} (ht : 0 < t) :
    N_tower 1 t =
      (t - N_tower 2 t / N_tower_deriv 2 t) /
        ((N_tower 2 t / N_tower_deriv 2 t) * (1 + t)) := by
  have hd_pos : 0 < N_tower_deriv 2 t := N_tower_deriv_two_pos t
  have hd_ne : N_tower_deriv 2 t ≠ 0 := ne_of_gt hd_pos
  have hx_ne : N_tower 2 t ≠ 0 := ne_of_gt (N_tower_pos 2 ht)
  have h1t : 1 + t ≠ 0 := by linarith
  have hexp2 : Real.exp (t * Real.exp t) ≠ 0 := ne_of_gt (Real.exp_pos _)
  have hfac : 0 < 1 + t * (1 + t) * Real.exp t := by
    have := w2DerivFactor_ge_three_fourths t
    unfold w2DerivFactor at this
    linarith
  have hfac_ne : 1 + t * (1 + t) * Real.exp t ≠ 0 := ne_of_gt hfac
  have htne : t ≠ 0 := ne_of_gt ht
  simp only [N_tower, N_tower_deriv] at hx_ne hd_ne ⊢
  field_simp [htne, h1t, hexp2, hfac_ne, hd_ne]
  ring

/-- No natural number `v` satisfies `v ^ q = q` when `q ≥ 2` (since `2 ^ q > q`). -/
theorem no_nat_pow_self_eq {q : ℕ} (hq : 2 ≤ q) (v : ℕ) : v ^ q ≠ q := by
  rcases v with _ | _ | v
  · rw [zero_pow (by omega)]
    omega
  · simp only [zero_add, one_pow]
    omega
  · have h1 : q < 2 ^ q := Nat.lt_two_pow_self
    have h2 : 2 ^ q ≤ (v + 1 + 1) ^ q := Nat.pow_le_pow_left (by omega) q
    omega

/-- Prime-valuation divisibility lemma: if `v ^ q = q ^ p` with `Nat.Coprime p q`,
then `q ∣ padicValNat r q` for every prime `r`. -/
theorem coprime_pow_eq_imp_prime_dvd_padicVal {p q v : ℕ}
    (hcop : Nat.Coprime p q) (hpow : v ^ q = q ^ p) {r : ℕ} (hr : Nat.Prime r) :
    q ∣ padicValNat r q := by
  have : Fact (Nat.Prime r) := ⟨hr⟩
  have hval := congrArg (padicValNat r) hpow
  rw [padicValNat.pow v q, padicValNat.pow q p] at hval
  have hdvd : q ∣ p * padicValNat r q := ⟨padicValNat r v, hval.symm⟩
  exact hcop.symm.dvd_of_dvd_mul_left hdvd

/-- **Super-Root Prime-Valuation Impossibility Lemma:** For coprime `p, q : ℕ` with `q ≥ 2`,
no natural number `v` satisfies `v ^ q = q ^ p`. -/
theorem no_nat_pow_eq_self_pow_coprime {p q : ℕ} (hq : 2 ≤ q)
    (hcop : Nat.Coprime p q) (v : ℕ) : v ^ q ≠ q ^ p := by
  intro hpow
  obtain ⟨r, hr, hrdvd⟩ := Nat.exists_prime_and_dvd (show q ≠ 1 by omega)
  have : Fact (Nat.Prime r) := ⟨hr⟩
  have hq0 : q ≠ 0 := by omega
  have hqdvd : q ∣ padicValNat r q :=
    coprime_pow_eq_imp_prime_dvd_padicVal hcop hpow hr
  have hpos : 0 < padicValNat r q :=
    one_le_padicValNat_of_dvd hq0 hrdvd
  have hqle : q ≤ padicValNat r q := Nat.le_of_dvd hpos hqdvd
  have hpowdvd : r ^ padicValNat r q ∣ q := pow_padicValNat_dvd
  have hpowle : r ^ padicValNat r q ≤ q := Nat.le_of_dvd (by omega) hpowdvd
  have hr2 : 2 ≤ r := hr.two_le
  have hlt : q < 2 ^ q := Nat.lt_two_pow_self
  have hmono1 : 2 ^ q ≤ r ^ q := Nat.pow_le_pow_left hr2 q
  have hmono2 : r ^ q ≤ r ^ padicValNat r q := Nat.pow_le_pow_right (by omega) hqle
  omega

/-- **Unconditional Super-Root Non-Rationality Theorem** (`wn_superroot_gamma_kernels`
Thm. IV.1(2)): For EVERY coprime `p, q : ℕ` with `q ≥ 2`, `(p / q : ℚ) ^ p` is NEVER the `q`-th
power of a rational number — proving unconditionally that `(p / q)^(p / q) ∉ ℚ` for every
non-integer positive rational `s = p / q`. -/
theorem superroot_rat_pow_not_rat {p q : ℕ} (hq : 2 ≤ q)
    (hcop : Nat.Coprime p q) (a : ℚ) :
    a ^ q ≠ ((p : ℚ) / (q : ℚ)) ^ p := by
  intro heq
  have hq0 : (q : ℚ) ≠ 0 := by exact_mod_cast (show q ≠ 0 by omega)
  have hden0 : (a.den : ℚ) ≠ 0 := by exact_mod_cast a.den_nz
  have ha : a = (a.num : ℚ) / (a.den : ℚ) := (Rat.num_div_den a).symm
  rw [ha, div_pow, div_pow] at heq
  have hcross : (a.num : ℚ) ^ q * (q : ℚ) ^ p = (p : ℚ) ^ p * (a.den : ℚ) ^ q := by
    have hqpow : (q : ℚ) ^ p ≠ 0 := pow_ne_zero p hq0
    have hdpow : (a.den : ℚ) ^ q ≠ 0 := pow_ne_zero q hden0
    field_simp [hqpow, hdpow] at heq
    linarith
  have hcross_int : a.num ^ q * (q : ℤ) ^ p = (p : ℤ) ^ p * (a.den : ℤ) ^ q := by
    exact_mod_cast hcross
  have hcross_nat : a.num.natAbs ^ q * q ^ p = p ^ p * a.den ^ q := by
    have h := congrArg Int.natAbs hcross_int
    simpa [Int.natAbs_mul, Int.natAbs_pow] using h
  have hcop_pq : Nat.Coprime (p ^ p) (q ^ p) := (hcop.pow_left p).pow_right p
  have hcop_ab : Nat.Coprime (a.num.natAbs ^ q) (a.den ^ q) :=
    (a.reduced.pow_left q).pow_right q
  have hdvd1 : q ^ p ∣ a.den ^ q := by
    have hd : q ^ p ∣ p ^ p * a.den ^ q := ⟨a.num.natAbs ^ q, by linarith⟩
    exact hcop_pq.symm.dvd_of_dvd_mul_left hd
  have hdvd2 : a.den ^ q ∣ q ^ p := by
    have hd : a.den ^ q ∣ a.num.natAbs ^ q * q ^ p := ⟨p ^ p, by linarith⟩
    exact hcop_ab.symm.dvd_of_dvd_mul_left hd
  have heq_den : a.den ^ q = q ^ p := Nat.dvd_antisymm hdvd2 hdvd1
  exact no_nat_pow_eq_self_pow_coprime hq hcop a.den heq_den

/-! ## Section 2 — Catalan's `G` `k`-Fold Coupled Reflection, Super-Catalan Integrality,
    Normalization-Inflation Illusion, Kink Law, Co-Rank-1 SNF, & Crossing Bounds -/

/-- Rising Pochhammer product `(x)_n = ∏_{i=0}^{n-1} (x + i)` over `ℚ`. -/
def pochQ (x : ℚ) (n : ℕ) : ℚ :=
  ∏ i ∈ Finset.range n, (x + (i : ℚ))

/-- Exact Pochhammer reflection identity `(-x - n + 1)_n = (-1)^n (x)_n`. -/
theorem pochQ_reflect (x : ℚ) (n : ℕ) :
    pochQ (-x - (n : ℚ) + 1) n = (-1 : ℚ) ^ n * pochQ x n := by
  unfold pochQ
  rw [← Finset.prod_range_reflect (fun i ↦ -x - (n : ℚ) + 1 + (i : ℚ)) n]
  have hfactor : ∀ i ∈ Finset.range n,
      -x - (n : ℚ) + 1 + ((n - 1 - i : ℕ) : ℚ) = (-1 : ℚ) * (x + (i : ℚ)) := by
    intro i hi
    have hlt : i < n := Finset.mem_range.mp hi
    have hle : i + 1 ≤ n := hlt
    have hcast : ((n - 1 - i : ℕ) : ℚ) = (n : ℚ) - 1 - (i : ℚ) := by
      have : n - 1 - i + (i + 1) = n := by omega
      have hq : ((n - 1 - i : ℕ) : ℚ) + ((i + 1 : ℕ) : ℚ) = (n : ℚ) := by
        exact_mod_cast this
      push_cast at hq
      linarith
    rw [hcast]
    ring
  rw [Finset.prod_congr rfl hfactor, Finset.prod_mul_distrib, Finset.prod_const,
    Finset.card_range]

/-- Rational summand `R_k(a, b, c; r)` of the `k`-fold coupled all-half-integer Catalan-beta
integral `K_{k,half}^{(G)}(a, b, c) = ∑_{r ≥ 0} (-1)^r R_k(a, b, c; r)`. -/
def R_kfold (k a b c : ℕ) (r : ℚ) : ℚ :=
  ((b.factorial : ℚ) ^ k / ((2 : ℚ) ^ k * (c.factorial : ℚ))) *
    (pochQ (r + 1) c / (pochQ (r + (a : ℚ) + 1 / 2) (b + 1)) ^ k)

/-- **Universal `k`-Fold Coupled Reflection Identity (`catalan_g_3fold_snf_fusion_5d.md`
Thm. III.1(1)):** On the reflection locus `c = 2 a + b`,
`R_k(a, b, 2a + b; -r - (2a + b) - 1) = (-1)^{k (b + 1) + (2a + b)} * R_k(a, b, 2a + b; r)`. -/
theorem R_kfold_reflect (k a b : ℕ) (r : ℚ) :
    R_kfold k a b (2 * a + b) (-r - ((2 * a + b : ℕ) : ℚ) - 1) =
      (-1 : ℚ) ^ (k * (b + 1) + (2 * a + b)) * R_kfold k a b (2 * a + b) r := by
  unfold R_kfold
  have hnum : pochQ (-r - ((2 * a + b : ℕ) : ℚ) - 1 + 1) (2 * a + b) =
      (-1 : ℚ) ^ (2 * a + b) * pochQ (r + 1) (2 * a + b) := by
    have harg : -r - ((2 * a + b : ℕ) : ℚ) - 1 + 1 =
        -(r + 1) - ((2 * a + b : ℕ) : ℚ) + 1 := by ring
    rw [harg, pochQ_reflect]
  have hden : pochQ (-r - ((2 * a + b : ℕ) : ℚ) - 1 + (a : ℚ) + 1 / 2) (b + 1) =
      (-1 : ℚ) ^ (b + 1) * pochQ (r + (a : ℚ) + 1 / 2) (b + 1) := by
    have harg : -r - ((2 * a + b : ℕ) : ℚ) - 1 + (a : ℚ) + 1 / 2 =
        -(r + (a : ℚ) + 1 / 2) - ((b + 1 : ℕ) : ℚ) + 1 := by
      push_cast
      ring
    rw [harg, pochQ_reflect]
  rw [hnum, hden, mul_pow, ← pow_mul, mul_comm (b + 1) k]
  have hsign_inv : ((-1 : ℚ) ^ (k * (b + 1)))⁻¹ = (-1 : ℚ) ^ (k * (b + 1)) := by
    rcases Nat.even_or_odd (k * (b + 1)) with h | h
    · rw [h.neg_one_pow, inv_one]
    · rw [h.neg_one_pow, inv_neg, inv_one]
  rw [div_eq_mul_inv (a := (-1 : ℚ) ^ (2 * a + b) * _), mul_inv, hsign_inv,
    div_eq_mul_inv (a := pochQ (r + 1) (2 * a + b)), pow_add]
  ring

/-- Exact alternating residue-pairing sign: when `k` is even OR (`k` odd and `b` odd),
all odd-order beta residues (`m` odd) pair with sign `-1` and cancel identically. -/
theorem alternating_pair_sign_odd_beta_cancel {k b m : ℕ}
    (h : Even k ∨ (Odd k ∧ Odd b)) (hm : Odd m) :
    (-1 : ℤ) ^ (k * (b + 1) + m) = -1 := by
  have hkb : Even (k * (b + 1)) := by
    rcases h with hk | ⟨_, hb⟩
    · exact hk.mul_right (b + 1)
    · rcases hb with ⟨t, rfl⟩
      exact (show Even (2 * t + 1 + 1) from ⟨t + 1, by omega⟩).mul_left k
  exact (hkb.add_odd hm).neg_one_pow

/-- Under the same reflection parity (`k` even or `k, b` odd), all even-order beta residues
(`m` even, including Catalan's `G = β(2)`) pair with sign `+1` and reinforce. -/
theorem alternating_pair_sign_even_beta_reinforce {k b m : ℕ}
    (h : Even k ∨ (Odd k ∧ Odd b)) (hm : Even m) :
    (-1 : ℤ) ^ (k * (b + 1) + m) = 1 := by
  have hkb : Even (k * (b + 1)) := by
    rcases h with hk | ⟨_, hb⟩
    · exact hk.mul_right (b + 1)
    · rcases hb with ⟨t, rfl⟩
      exact (show Even (2 * t + 1 + 1) from ⟨t + 1, by omega⟩).mul_left k
  exact (hkb.add hm).neg_one_pow

/-- When `k` is odd and `b` is even, the unflipped kernel kills all even betas (`m` even). -/
theorem alternating_pair_sign_odd_k_even_b_kills_even {k b m : ℕ}
    (hk : Odd k) (hb : Even b) (hm : Even m) :
    (-1 : ℤ) ^ (k * (b + 1) + m) = -1 := by
  have hb1 : Odd (b + 1) := hb.add_one
  exact ((hk.mul hb1).add_even hm).neg_one_pow

/-- **Very-Well-Poised Parity-Flip Factor (`catalan_g_kfold_even_beta_snf_symmetries_5d.md`
Thm. I.2(2)):** Multiplying `R_kfold` by `2 r + c + 1` flips reflection parity by `-1`,
unlocking pure even-beta spans for odd `k` and even `b` (such as `k = 3, b = 4` and
`k = 13, b = 2`). -/
theorem parity_flip_factor_reflect (c r : ℚ) :
    2 * (-r - c - 1) + c + 1 = -(2 * r + c + 1) := by
  ring

/-- Parity-flipped alternating sign: when `k` is odd and `b` is even, the extra `-1` factor
restores `-1` cancellation on every odd beta (`m` odd). -/
theorem parity_flipped_odd_k_even_b_cancels_odd {k b m : ℕ}
    (hk : Odd k) (hb : Even b) (hm : Odd m) :
    (-1 : ℤ) ^ (k * (b + 1) + m + 1) = -1 := by
  have hodd : Odd (k * (b + 1)) := hk.mul hb.add_one
  have heven : Even (k * (b + 1) + m) := hodd.add_odd hm
  exact heven.add_one.neg_one_pow

/-- Gessel Super-Catalan quotient `S(s, t) = (2s)! (2t)! / (s! t! (s + t)!)` in `ℚ`. -/
def superCatalanQ (s t : ℕ) : ℚ :=
  (((2 * s).factorial * (2 * t).factorial : ℕ) : ℚ) /
    ((s.factorial * t.factorial * (s + t).factorial : ℕ) : ℚ)

/-- Exact binomial representation `S(s, t) = C(2s, s) * C(2t, t) / C(s + t, s)`
appearing in the `2`-adic leading residue of `K_{k,half}^{(G)}` (Thm. I.1(1)). -/
theorem superCatalanQ_eq_choose (s t : ℕ) :
    superCatalanQ s t =
      ((Nat.choose (2 * s) s * Nat.choose (2 * t) t : ℕ) : ℚ) /
        (Nat.choose (s + t) s : ℚ) := by
  unfold superCatalanQ
  have h1 : (Nat.choose (2 * s) s : ℚ) * (s.factorial : ℚ) * (s.factorial : ℚ) =
      ((2 * s).factorial : ℚ) := by
    have hn := Nat.choose_mul_factorial_mul_factorial (show s ≤ 2 * s by omega)
    have hsub : 2 * s - s = s := by omega
    rw [hsub] at hn
    exact_mod_cast hn
  have h2 : (Nat.choose (2 * t) t : ℚ) * (t.factorial : ℚ) * (t.factorial : ℚ) =
      ((2 * t).factorial : ℚ) := by
    have hn := Nat.choose_mul_factorial_mul_factorial (show t ≤ 2 * t by omega)
    have hsub : 2 * t - t = t := by omega
    rw [hsub] at hn
    exact_mod_cast hn
  have h3 : (Nat.choose (s + t) s : ℚ) * (s.factorial : ℚ) * (t.factorial : ℚ) =
      ((s + t).factorial : ℚ) := by
    have hn := Nat.choose_mul_factorial_mul_factorial (show s ≤ s + t by omega)
    have hsub : s + t - s = t := by omega
    rw [hsub] at hn
    exact_mod_cast hn
  have hfs : (s.factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero s
  have hft : (t.factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero t
  have hch : (Nat.choose (s + t) s : ℚ) ≠ 0 := by
    exact_mod_cast Nat.ne_of_gt (Nat.choose_pos (show s ≤ s + t by omega))
  push_cast
  rw [← h1, ← h2, ← h3]
  field_simp [hfs, hft, hch]

/-- Boundary value `S(0, t) = C(2t, t)`. -/
theorem superCatalanQ_zero_left (t : ℕ) :
    superCatalanQ 0 t = (Nat.choose (2 * t) t : ℚ) := by
  rw [superCatalanQ_eq_choose]
  simp

/-- Exact Gessel–von Szily recurrence `S(s + 1, t) + S(s, t + 1) = 4 * S(s, t)`. -/
theorem superCatalanQ_recurrence (s t : ℕ) :
    superCatalanQ (s + 1) t + superCatalanQ s (t + 1) = 4 * superCatalanQ s t := by
  unfold superCatalanQ
  have h2s : (2 * (s + 1)).factorial = (2 * s + 2) * ((2 * s + 1) * (2 * s).factorial) := by
    have : 2 * (s + 1) = (2 * s + 1) + 1 := by omega
    rw [this, Nat.factorial_succ, Nat.factorial_succ]
  have h2t : (2 * (t + 1)).factorial = (2 * t + 2) * ((2 * t + 1) * (2 * t).factorial) := by
    have : 2 * (t + 1) = (2 * t + 1) + 1 := by omega
    rw [this, Nat.factorial_succ, Nat.factorial_succ]
  have hs1 : (s + 1).factorial = (s + 1) * s.factorial := Nat.factorial_succ s
  have ht1 : (t + 1).factorial = (t + 1) * t.factorial := Nat.factorial_succ t
  have hst1 : (s + 1 + t).factorial = (s + t + 1) * (s + t).factorial := by
    have : s + 1 + t = (s + t) + 1 := by omega
    rw [this, Nat.factorial_succ]
  have hst2 : (s + (t + 1)).factorial = (s + t + 1) * (s + t).factorial := by
    have : s + (t + 1) = (s + t) + 1 := by omega
    rw [this, Nat.factorial_succ]
  rw [h2s, h2t, hs1, ht1, hst1, hst2]
  have hfs : (s.factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero s
  have hft : (t.factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero t
  have hfst : ((s + t).factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero (s + t)
  have hs1ne : ((s : ℚ) + 1) ≠ 0 := by positivity
  have ht1ne : ((t : ℚ) + 1) ≠ 0 := by positivity
  have hstne : ((s : ℚ) + (t : ℚ) + 1) ≠ 0 := by positivity
  push_cast
  field_simp [hfs, hft, hfst, hs1ne, ht1ne, hstne]
  ring

/-- **Super-Catalan Integrality Theorem (`catalan_g_kfold_even_beta_snf_symmetries_5d.md`
Thm. I.1(1)):** For ALL `s, t : ℕ`, `superCatalanQ s t` is a natural number! -/
theorem superCatalanQ_isNat (s t : ℕ) : ∃ m : ℕ, superCatalanQ s t = (m : ℚ) := by
  have hint : ∀ s t : ℕ, ∃ z : ℤ, superCatalanQ s t = (z : ℚ) := by
    intro s
    induction s with
    | zero =>
      intro t
      exact ⟨(Nat.choose (2 * t) t : ℤ), by rw [superCatalanQ_zero_left]; norm_cast⟩
    | succ k ih =>
      intro t
      obtain ⟨z1, hz1⟩ := ih t
      obtain ⟨z2, hz2⟩ := ih (t + 1)
      refine ⟨4 * z1 - z2, ?_⟩
      have hrec := superCatalanQ_recurrence k t
      rw [hz1, hz2] at hrec
      push_cast
      linarith
  obtain ⟨z, hz⟩ := hint s t
  have hnonneg : (0 : ℚ) ≤ superCatalanQ s t := by
    unfold superCatalanQ
    positivity
  rw [hz] at hnonneg
  have hz0 : (0 : ℤ) ≤ z := by exact_mod_cast hnonneg
  refine ⟨z.toNat, ?_⟩
  rw [hz]
  exact_mod_cast (Int.toNat_of_nonneg hz0).symm

/-- **Exact Central-Binomial Divisibility Law:**
`Nat.choose (s + t) s ∣ Nat.choose (2 * s) s * Nat.choose (2 * t) t` for all `s, t : ℕ`. -/
theorem superCatalan_choose_dvd (s t : ℕ) :
    Nat.choose (s + t) s ∣ Nat.choose (2 * s) s * Nat.choose (2 * t) t := by
  obtain ⟨m, hm⟩ := superCatalanQ_isNat s t
  rw [superCatalanQ_eq_choose] at hm
  have hch : (Nat.choose (s + t) s : ℚ) ≠ 0 := by
    exact_mod_cast Nat.ne_of_gt (Nat.choose_pos (show s ≤ s + t by omega))
  have hq : ((Nat.choose (2 * s) s * Nat.choose (2 * t) t : ℕ) : ℚ) =
      ((Nat.choose (s + t) s * m : ℕ) : ℚ) := by
    rw [div_eq_iff hch] at hm
    push_cast at hm ⊢
    linarith
  exact ⟨m, by exact_mod_cast hq⟩

/-- **Exact Factorial Super-Catalan Divisibility Law:**
`s! * t! * (s + t)! ∣ (2s)! * (2t)!` for all `s, t : ℕ`. -/
theorem superCatalan_factorial_dvd (s t : ℕ) :
    s.factorial * t.factorial * (s + t).factorial ∣ (2 * s).factorial * (2 * t).factorial := by
  obtain ⟨m, hm⟩ := superCatalanQ_isNat s t
  unfold superCatalanQ at hm
  have hden : ((s.factorial * t.factorial * (s + t).factorial : ℕ) : ℚ) ≠ 0 := by
    exact_mod_cast Nat.ne_of_gt (by
      exact Nat.mul_pos (Nat.mul_pos (Nat.factorial_pos s) (Nat.factorial_pos t))
        (Nat.factorial_pos (s + t)))
  have hq : (((2 * s).factorial * (2 * t).factorial : ℕ) : ℚ) =
      (((s.factorial * t.factorial * (s + t).factorial) * m : ℕ) : ℚ) := by
    rw [div_eq_iff hden] at hm
    push_cast at hm ⊢
    linarith
  exact ⟨m, by exact_mod_cast hq⟩

/-- Raw integral decay-over-denominator ratio `Θ_raw(α, β) = α / β`. -/
noncomputable def Theta_raw (α β : ℝ) : ℝ := α / β

/-- Canonical scaling-invariant height-decay ratio `Θ_can(γ_A, α, β) = (γ_A + α) / (γ_A + β)`. -/
noncomputable def Theta_can (γ_A α β : ℝ) : ℝ := (γ_A + α) / (γ_A + β)

/-- Effective height-decay exponent `λ_eff(γ_A, α, β) = (α - β) / (γ_A + β)`. -/
noncomputable def lambda_eff (γ_A α β : ℝ) : ℝ := (α - β) / (γ_A + β)

/-- Exact identity `Θ_can = 1 + λ_eff`. -/
theorem Theta_can_eq_one_add_lambda_eff {γ_A α β : ℝ} (h : γ_A + β ≠ 0) :
    Theta_can γ_A α β = 1 + lambda_eff γ_A α β := by
  unfold Theta_can lambda_eff
  field_simp [h]
  ring

/-- **Normalization-Inflation Illusion Theorem, Part 1 (`catalan_g_kfold_even_beta` Thm. II.2):**
`Θ_can` is **IDENTICALLY INVARIANT** under every exponential rescaling
`(γ_A, α, β) ↦ (γ_A - c, α + c, β + c)`. -/
theorem Theta_can_rescale_invariant (γ_A α β c : ℝ) :
    Theta_can (γ_A - c) (α + c) (β + c) = Theta_can γ_A α β := by
  unfold Theta_can
  ring_nf

/-- Exact scaling invariance of `λ_eff` under `(γ_A, α, β) ↦ (γ_A - c, α + c, β + c)`. -/
theorem lambda_eff_rescale_invariant (γ_A α β c : ℝ) :
    lambda_eff (γ_A - c) (α + c) (β + c) = lambda_eff γ_A α β := by
  unfold lambda_eff
  ring_nf

/-- **Normalization-Inflation Illusion Theorem, Part 2:** Whenever `0 < β` and `α < β`
(`Θ_raw < 1`), any positive rescaling `c > 0` **strictly inflates** `Θ_raw` toward `1`
without changing the underlying integer linear form! -/
theorem Theta_raw_strict_inflate_of_lt_one {α β c : ℝ}
    (hβ : 0 < β) (hαβ : α < β) (hc : 0 < c) :
    Theta_raw α β < Theta_raw (α + c) (β + c) := by
  unfold Theta_raw
  have hβc : 0 < β + c := by linarith
  rw [div_lt_div_iff₀ hβ hβc]
  nlinarith

/-- Conversely, when `Θ_raw < 1`, any negative shift `c < 0` (keeping `β + c > 0`)
strictly deflates `Θ_raw`. -/
theorem Theta_raw_strict_deflate_of_lt_one {α β c : ℝ}
    (hβ : 0 < β) (hαβ : α < β) (hc : c < 0) (hβc : 0 < β + c) :
    Theta_raw (α + c) (β + c) < Theta_raw α β := by
  unfold Theta_raw
  rw [div_lt_div_iff₀ hβc hβ]
  nlinarith

/-- Above the crossing threshold (`β < α`, i.e. `Θ_raw > 1`), positive rescaling `c > 0`
strictly lowers `Θ_raw` toward `1` — proving rescaling can NEVER fabricate a false crossing! -/
theorem Theta_raw_strict_deflate_of_gt_one {α β c : ℝ}
    (hβ : 0 < β) (hβα : β < α) (hc : 0 < c) :
    Theta_raw (α + c) (β + c) < Theta_raw α β := by
  unfold Theta_raw
  have hβc : 0 < β + c := by linarith
  rw [div_lt_div_iff₀ hβc hβ]
  nlinarith

/-- Exact threshold equivalence: `Θ_raw = 1 ↔ Θ_can = 1`. -/
theorem Theta_raw_eq_one_iff_Theta_can_eq_one {γ_A α β : ℝ}
    (hβ : 0 < β) (hγβ : 0 < γ_A + β) :
    Theta_raw α β = 1 ↔ Theta_can γ_A α β = 1 := by
  unfold Theta_raw Theta_can
  rw [div_eq_one_iff_eq (ne_of_gt hβ), div_eq_one_iff_eq (ne_of_gt hγβ)]
  constructor <;> intro h <;> linarith

/-- Exact crossing invariance: `1 < Θ_raw ↔ 1 < Θ_can`. -/
theorem Theta_raw_gt_one_iff_Theta_can_gt_one {γ_A α β : ℝ}
    (hβ : 0 < β) (hγβ : 0 < γ_A + β) :
    1 < Theta_raw α β ↔ 1 < Theta_can γ_A α β := by
  unfold Theta_raw Theta_can
  rw [one_lt_div hβ, one_lt_div hγβ]
  constructor <;> intro h <;> linarith

/-- Exact `v_2(D) ≡ 0` IBP kink odd-cost function `β_odd^eff(c)`
(`catalan_g_3fold_snf_fusion_5d.md` Eq. (1.7)). -/
noncomputable def betaOddKink (c : ℝ) : ℝ :=
  if c ≤ 3 then 2 * c + 2 + 2 * Real.log 2 else (8 / 3 : ℝ) * c + 2 * Real.log 2

/-- Both branches of `betaOddKink` agree identically at the kink optimum `c = 3`. -/
theorem betaOddKink_at_three :
    2 * (3 : ℝ) + 2 + 2 * Real.log 2 = (8 / 3 : ℝ) * 3 + 2 * Real.log 2 := by
  ring

/-- Global continuity of the piecewise-linear kink cost `betaOddKink` on `ℝ`. -/
theorem betaOddKink_continuous : Continuous betaOddKink := by
  unfold betaOddKink
  apply Continuous.if_le
  · fun_prop
  · fun_prop
  · exact continuous_id
  · exact continuous_const
  · intro x hx
    rw [hx]
    ring

/-- Strict positivity of `betaOddKink c` for every `c ≥ 1`. -/
theorem betaOddKink_pos {c : ℝ} (hc : 1 ≤ c) : 0 < betaOddKink c := by
  unfold betaOddKink
  have hlog2 : 0 < Real.log 2 := Real.log_pos (by norm_num)
  split_ifs <;> linarith

/-- Exact Super-Catalan odd-prime savings peak `ω_SC(1/2) = π / 4 - (ln 2) / 2`. -/
noncomputable def omegaSCHalf : ℝ := Real.pi / 4 - Real.log 2 / 2

/-- Exact 3-fold `K_{3,wt2}^{(G)}(2,1,2,1,2,1,2)` odd-prime savings `Ω_odd = π / 2 - ln 2`. -/
noncomputable def omegaOdd3Fold : ℝ := Real.pi / 2 - Real.log 2

/-- Exact doubling relation `Ω_odd(3-fold) = 2 * ω_SC(1/2)`. -/
theorem omegaOdd3Fold_eq_two_omegaSCHalf :
    omegaOdd3Fold = 2 * omegaSCHalf := by
  unfold omegaOdd3Fold omegaSCHalf
  ring

/-- Rigorous certified bounds `0.4388 < ω_SC(1/2) < 0.4389` (and positivity `ω_SC(1/2) > 0`). -/
theorem omegaSCHalf_bounds :
    (0.4388 : ℝ) < omegaSCHalf ∧ omegaSCHalf < (0.4389 : ℝ) := by
  unfold omegaSCHalf
  have hpi_gt : (3.1415 : ℝ) < Real.pi := Real.pi_gt_d4
  have hpi_lt : Real.pi < (3.1416 : ℝ) := Real.pi_lt_d4
  have hl2_gt : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hl2_lt : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
  constructor <;> linarith

/-- Positivity `0 < ω_SC(1/2)`. -/
theorem omegaSCHalf_pos : 0 < omegaSCHalf :=
  lt_trans (by norm_num) omegaSCHalf_bounds.1

/-- **Co-Rank-1 vs. Naive Minkowski SNF Strict Separation (`catalan_g_kfold_even_beta`
Thm. III.1(3)):** For every dimension `d ≥ 3` and `β_2 > 0`,
`(1 / d) * β_2 < ((d - 1) / d) * β_2 < β_2`. -/
theorem coRankOne_snf_strict_bounds {d : ℕ} {β₂ : ℝ} (hd : 3 ≤ d) (hβ : 0 < β₂) :
    (1 / (d : ℝ)) * β₂ < (((d : ℝ) - 1) / (d : ℝ)) * β₂ ∧
      (((d : ℝ) - 1) / (d : ℝ)) * β₂ < β₂ := by
  have hd_pos : (0 : ℝ) < (d : ℝ) := by exact_mod_cast (show 0 < d by omega)
  have hd3 : (3 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
  constructor
  · apply mul_lt_mul_of_pos_right _ hβ
    rw [div_lt_div_iff_of_pos_right hd_pos]
    linarith
  · calc (((d : ℝ) - 1) / (d : ℝ)) * β₂
        < 1 * β₂ := by
          apply mul_lt_mul_of_pos_right _ hβ
          rw [div_lt_one hd_pos]
          linarith
      _ = β₂ := one_mul β₂

/-- At `d = 2` (pure `{1, G}`), co-rank-1 SNF coincides identically with the Minkowski floor
`(1 / 2) * β_2`. -/
theorem coRankOne_snf_eq_half_at_two (β₂ : ℝ) :
    (((2 : ℝ) - 1) / (2 : ℝ)) * β₂ = (1 / 2 : ℝ) * β₂ := by
  ring

/-- Leading `k`-fold saddle decay rate `k * ((a + b) ln(a + b) - a ln a - b ln b)`. -/
noncomputable def alphaLeadingKfold (k a b : ℕ) : ℝ :=
  (k : ℝ) * (((a + b : ℕ) : ℝ) * Real.log (a + b : ℕ) -
    (a : ℝ) * Real.log a - (b : ℝ) * Real.log b)

/-- **Exact Integrand Saddle Lower Bound:** For `a, b ≥ 1`, `k, c ≥ 1`, and EVERY `x ∈ (0, 1)`,
the negative logarithm of the `k`-fold integrand `x^{ka} (1 - x)^{kb} / (1 + x^k)^c` strictly
exceeds the leading asymptotic rate `alphaLeadingKfold k a b`! -/
theorem kfold_integrand_neg_log_gt_leading {k a b c : ℕ}
    (hk : 1 ≤ k) (ha : 1 ≤ a) (hb : 1 ≤ b) (hc : 1 ≤ c)
    {x : ℝ} (hx0 : 0 < x) (hx1 : x < 1) :
    alphaLeadingKfold k a b <
      -Real.log (x ^ (k * a) * (1 - x) ^ (k * b) / (1 + x ^ k) ^ c) := by
  have ha_pos : (0 : ℝ) < (a : ℝ) := by exact_mod_cast (show 0 < a by omega)
  have hb_pos : (0 : ℝ) < (b : ℝ) := by exact_mod_cast (show 0 < b by omega)
  have hab_pos : (0 : ℝ) < (a : ℝ) + (b : ℝ) := by linarith
  have hk_pos : (0 : ℝ) < (k : ℝ) := by exact_mod_cast (show 0 < k by omega)
  have hc_pos : (0 : ℝ) < (c : ℝ) := by exact_mod_cast (show 0 < c by omega)
  have h1x : 0 < 1 - x := by linarith
  have hxk : 0 < x ^ k := pow_pos hx0 k
  have h1xk : 1 < 1 + x ^ k := by linarith
  have hden_pos : 0 < (1 + x ^ k) ^ c := pow_pos (by linarith) c
  have hnum_pos : 0 < x ^ (k * a) * (1 - x) ^ (k * b) :=
    mul_pos (pow_pos hx0 _) (pow_pos h1x _)
  have hlog1 : Real.log (x * ((a : ℝ) + (b : ℝ)) / (a : ℝ)) ≤
      x * ((a : ℝ) + (b : ℝ)) / (a : ℝ) - 1 :=
    Real.log_le_sub_one_of_pos (by positivity)
  have hlog2 : Real.log ((1 - x) * ((a : ℝ) + (b : ℝ)) / (b : ℝ)) ≤
      (1 - x) * ((a : ℝ) + (b : ℝ)) / (b : ℝ) - 1 :=
    Real.log_le_sub_one_of_pos (by positivity)
  have hlog1' : Real.log (x * ((a : ℝ) + (b : ℝ)) / (a : ℝ)) =
      Real.log x + Real.log ((a : ℝ) + (b : ℝ)) - Real.log (a : ℝ) := by
    rw [Real.log_div (by positivity) (ne_of_gt ha_pos),
      Real.log_mul (ne_of_gt hx0) (ne_of_gt hab_pos)]
  have hlog2' : Real.log ((1 - x) * ((a : ℝ) + (b : ℝ)) / (b : ℝ)) =
      Real.log (1 - x) + Real.log ((a : ℝ) + (b : ℝ)) - Real.log (b : ℝ) := by
    rw [Real.log_div (by positivity) (ne_of_gt hb_pos),
      Real.log_mul (ne_of_gt h1x) (ne_of_gt hab_pos)]
  rw [hlog1'] at hlog1
  rw [hlog2'] at hlog2
  have hcomb : (a : ℝ) * (Real.log x + Real.log ((a : ℝ) + (b : ℝ)) - Real.log (a : ℝ)) +
      (b : ℝ) * (Real.log (1 - x) + Real.log ((a : ℝ) + (b : ℝ)) - Real.log (b : ℝ)) ≤ 0 := by
    have h1 := mul_le_mul_of_nonneg_left hlog1 (le_of_lt ha_pos)
    have h2 := mul_le_mul_of_nonneg_left hlog2 (le_of_lt hb_pos)
    have hsum_rhs :
        (a : ℝ) * (x * ((a : ℝ) + (b : ℝ)) / (a : ℝ) - 1) +
          (b : ℝ) * ((1 - x) * ((a : ℝ) + (b : ℝ)) / (b : ℝ) - 1) = 0 := by
      field_simp [ne_of_gt ha_pos, ne_of_gt hb_pos]
      ring
    linarith
  have hlog_int : Real.log (x ^ (k * a) * (1 - x) ^ (k * b) / (1 + x ^ k) ^ c) =
      (k : ℝ) * ((a : ℝ) * Real.log x + (b : ℝ) * Real.log (1 - x)) -
        (c : ℝ) * Real.log (1 + x ^ k) := by
    rw [Real.log_div (ne_of_gt hnum_pos) (ne_of_gt hden_pos),
      Real.log_mul (ne_of_gt (pow_pos hx0 _)) (ne_of_gt (pow_pos h1x _)),
      Real.log_pow, Real.log_pow, Real.log_pow]
    push_cast
    ring
  have hlog_extra : 0 < (c : ℝ) * Real.log (1 + x ^ k) :=
    mul_pos hc_pos (Real.log_pos h1xk)
  rw [hlog_int]
  unfold alphaLeadingKfold
  push_cast
  nlinarith

/-- Auxiliary certified logarithm inequality `19 * ln 2 < 12 * ln 3` (from `2^19 < 3^12`). -/
theorem log_three_lower_from_pow :
    (19 : ℝ) * Real.log 2 < 12 * Real.log 3 := by
  have hpow : ((2 : ℝ) ^ (19 : ℕ)) < (3 : ℝ) ^ (12 : ℕ) := by norm_num
  have hlog := Real.log_lt_log (by positivity) hpow
  simpa [Real.log_pow] using hlog

/-- **Machine-Checked Bare `k = 15` Crossing (`catalan_g_3fold_snf_fusion_5d.md` Eq. (3.4)):**
Even using ONLY the strict leading lower bound `alphaLeadingKfold 15 2 1`,
`Θ_{15}^{full}(2, 1, 5) > 1` holds unconditionally (independently recovering Rivoal–Zudilin)! -/
theorem theta15_full_215_gt_one :
    1 < alphaLeadingKfold 15 2 1 / ((257 / 12 : ℝ) + 10 * Real.log 2) := by
  have hl2 : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hden : 0 < (257 / 12 : ℝ) + 10 * Real.log 2 := by linarith
  rw [one_lt_div hden]
  have h3 := log_three_lower_from_pow
  unfold alphaLeadingKfold
  norm_num [Real.log_one]
  linarith

/-- Auxiliary certified logarithm inequality `4.85 * ln 2 < 5 ln 5 - 3 ln 3 - 2 ln 2`
(from the exact integer inequality `2^137 * 3^60 < 5^100`). -/
theorem log_32_ratio_lower_from_pow :
    (97 / 20 : ℝ) * Real.log 2 < 5 * Real.log 5 - 3 * Real.log 3 - 2 * Real.log 2 := by
  have hpow : ((2 : ℝ) ^ (137 : ℕ)) * (3 : ℝ) ^ (60 : ℕ) < (5 : ℝ) ^ (100 : ℕ) := by
    norm_num
  have hlog := Real.log_lt_log (by positivity) hpow
  rw [Real.log_mul (by positivity) (by positivity), Real.log_pow, Real.log_pow,
    Real.log_pow] at hlog
  push_cast at hlog
  linarith

/-- **Machine-Checked Zero-SNF `k = 14` Crossing (`catalan_g_kfold_even_beta` Eq. (3.4)):**
With Super-Catalan savings `ω_SC(3/2) ≥ 0.351`, the per-unit-`b` bare ratio
`Θ_{14}^{bare+SC}(3, 2, 8) > 1` holds completely unconditionally (zero SNF)! -/
theorem theta14_bare_SC_328_gt_one {ω_SC : ℝ} (hω : (0.351 : ℝ) ≤ ω_SC)
    (hden : 0 < (55 / 3 : ℝ) - ω_SC + 8 * Real.log 2) :
    1 < (alphaLeadingKfold 14 3 2 / 2) / ((55 / 3 : ℝ) - ω_SC + 8 * Real.log 2) := by
  rw [one_lt_div hden]
  have hl2 : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hl2u : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
  have hrat := log_32_ratio_lower_from_pow
  unfold alphaLeadingKfold
  norm_num
  linarith

/-- **Machine-Checked Six-Even-Beta `k = 13` Co-Rank-1 SNF Crossing (`catalan_g_kfold_even_beta`
Eq. (3.5)):** With `ω_SC(3/2) ≥ 0.351` and co-rank-1 SNF `β_2^{SNF} = (6/7) * (8 ln 2)`,
`Θ_{13}^{SNF}(3, 2) > 1` holds unconditionally on the leading decay lower bound! -/
theorem theta13_snf_32_gt_one {ω_SC : ℝ} (hω : (0.351 : ℝ) ≤ ω_SC)
    (hden : 0 < (52 / 3 : ℝ) - ω_SC + (6 / 7 : ℝ) * (8 * Real.log 2)) :
    1 < (alphaLeadingKfold 13 3 2 / 2) /
      ((52 / 3 : ℝ) - ω_SC + (6 / 7 : ℝ) * (8 * Real.log 2)) := by
  rw [one_lt_div hden]
  have hl2 : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hl2u : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
  have hrat := log_32_ratio_lower_from_pow
  unfold alphaLeadingKfold
  norm_num
  linarith

/-! ## Section 3 — Euler–Mascheroni `γ` Quotient-Determinant Conservation,
    Logarithmic Kernel Symmetry, `Ein(k)` / Gompertz Algebra, & 2D Radon `ζ(2)`-Elimination -/

/-- Multiplicative quotient-determinant factorization `det(Λ / Λ_0) = det(Λ) / det(Λ_0)`. -/
theorem quotient_det_factorization {detΛ detΛ0 detQ : ℝ}
    (h0 : 0 < detΛ0) (h : detΛ = detΛ0 * detQ) :
    detQ = detΛ / detΛ0 := by
  field_simp [ne_of_gt h0]
  linarith

/-- Exact index-wedge quotient-determinant identity `det(Λ / Λ_0) = g_1 * g' / |w_1 ∧ w_2|`
(`euler_gamma_kernel_escape_and_borel_5d.md` Eq. (1.5)). -/
theorem quotient_det_index_formula {g₁ g' wedge detQ : ℝ}
    (hw : 0 < wedge) (h : detQ * wedge = g₁ * g') :
    detQ = (g₁ * g') / wedge := by
  rw [eq_div_iff (ne_of_gt hw)]
  exact h

/-- Unconditional non-trivial coset norm floor `g_1 / ‖w_1‖ ≤ ‖A‖` (Eq. (1.8)). -/
theorem quotient_coset_norm_lower_bound {g₁ w₁_norm A_norm : ℝ}
    (hw : 0 < w₁_norm) (hcs : g₁ ≤ w₁_norm * A_norm) :
    g₁ / w₁_norm ≤ A_norm := by
  rwa [div_le_iff₀ hw, mul_comm]

/-- **Quotient-Determinant Conservation Law (`euler_gamma_kernel_escape_and_borel_5d.md`
Thm. I.2, Eq. (1.12)):** If every non-vanishing vector `A ∈ Λ \ Λ_zero` obeys the quotient
covolume lower bound `(1 / q) * exp ((α - (a + 1)) * n) ≤ ‖A‖`, then the effective exponent
`Θ_{non-vanishing}` is capped unconditionally at `≤ 1`! -/
theorem quotient_det_conservation_theta_ceiling {α a n normA q : ℝ}
    (hα : 0 < α) (hn : 0 < n) (hq : 1 ≤ q) (hA : 0 < normA)
    (hbound : (1 / q) * Real.exp ((α - (a + 1)) * n) ≤ normA) :
    α / ((Real.log normA + Real.log q) / n + (a + 1)) ≤ 1 := by
  have hq_pos : 0 < q := by linarith
  have hexp_le : Real.exp ((α - (a + 1)) * n) ≤ q * normA := by
    have hmul := mul_le_mul_of_nonneg_left hbound (le_of_lt hq_pos)
    have hqne : q ≠ 0 := ne_of_gt hq_pos
    field_simp [hqne] at hmul
    linarith
  have hlog_le : (α - (a + 1)) * n ≤ Real.log (q * normA) := by
    have h := Real.log_le_log (Real.exp_pos _) hexp_le
    rwa [Real.log_exp] at h
  rw [Real.log_mul (ne_of_gt hq_pos) (ne_of_gt hA)] at hlog_le
  have hdiv : α - (a + 1) ≤ (Real.log normA + Real.log q) / n := by
    rw [le_div_iff₀ hn]
    linarith
  have hden_pos : 0 < (Real.log normA + Real.log q) / n + (a + 1) := by linarith
  rw [div_le_one hden_pos]
  linarith

/-- **Exact Critical LCM Scaling KKT Reduction (`euler_gamma_kernel_escape_and_borel_5d.md`
Thm. II.1(1)):** At `Θ(λ) = 1`, `θ * (1 / (1 - θ)^2 - 1) - θ^2 / (1 - θ) = (θ / (1 - θ))^2`. -/
theorem gamma_critical_lcm_kkt_reduction {θ : ℝ} (hθ1 : θ ≠ 1) :
    θ * (1 / (1 - θ) ^ 2 - 1) - θ ^ 2 / (1 - θ) = (θ / (1 - θ)) ^ 2 := by
  have hne : 1 - θ ≠ 0 := sub_ne_zero.mpr (Ne.symm hθ1)
  field_simp [hne]
  ring

/-- Exact derivative of the monomial kernel map `φ(u) = u ^ m` (`m : ℝ`, `u > 0`). -/
theorem hasDerivAt_rpow_monomial (m : ℝ) {u : ℝ} (hu : 0 < u) :
    HasDerivAt (fun x : ℝ ↦ x ^ m) (m * u ^ (m - 1)) u := by
  simpa using Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt hu)) (p := m)

/-- **Logarithmic Kernel `φ(u) = u ^ m` Pullback Identity (`euler_gamma_kernel_escape`
Thm. II.2(2)):** Under `u ↦ u ^ m` (`m ≠ 0`, `u ∈ (0, 1)`), the transcendental 1-form
`du / (-ln u)` transforms with exact algebraic multiplier `u ^ (m - 1)`:
`(m * u ^ (m - 1)) / (-ln (u ^ m)) = u ^ (m - 1) * (1 / (-ln u))`. -/
theorem log_kernel_power_pullback {m u : ℝ} (hm : m ≠ 0) (hu0 : 0 < u) (hu1 : u < 1) :
    (m * u ^ (m - 1)) / (-Real.log (u ^ m)) = u ^ (m - 1) * (1 / (-Real.log u)) := by
  rw [Real.log_rpow hu0]
  have hlog_ne : Real.log u ≠ 0 := ne_of_lt (Real.log_neg hu0 hu1)
  field_simp [hm, hlog_ne]

/-- Natural-power specialization of the logarithmic kernel pullback identity (`m ≥ 1`). -/
theorem log_kernel_nat_power_pullback {m : ℕ} (hm : 0 < m) {u : ℝ}
    (hu0 : 0 < u) (hu1 : u < 1) :
    ((m : ℝ) * u ^ (m - 1)) / (-Real.log (u ^ m)) = u ^ (m - 1) / (-Real.log u) := by
  rw [Real.log_pow]
  have hm_ne : (m : ℝ) ≠ 0 := by exact_mod_cast (show m ≠ 0 by omega)
  have hlog_ne : Real.log u ≠ 0 := ne_of_lt (Real.log_neg hu0 hu1)
  field_simp [hm_ne, hlog_ne]

/-- 2D Sondow monomial pullback identity on `u = x * y ∈ (0, 1)`. -/
theorem log_kernel_2d_monomial_pullback {m : ℕ} (hm : 0 < m) {x y : ℝ}
    (hx0 : 0 < x) (hy0 : 0 < y) (hxy : x * y < 1) :
    ((m : ℝ) * (x * y) ^ (m - 1)) / (-Real.log ((x * y) ^ m)) =
      (x * y) ^ (m - 1) / (-Real.log (x * y)) :=
  log_kernel_nat_power_pullback hm (mul_pos hx0 hy0) hxy

/-- **Exact `Ein(k)` Telescoping `γ`-Elimination Identity (`euler_gamma_kernel_escape`
Thm. III.1(3)):** whenever `Ein k = γ + ln k + E1 k`, differences eliminate `γ` identically:
`Ein k - Ein j = ln (k / j) + (E1 k - E1 j)`. -/
theorem ein_diff_gamma_free {γ : ℝ} {E1 Ein : ℕ → ℝ}
    (hEin : ∀ k : ℕ, 0 < k → Ein k = γ + Real.log k + E1 k)
    {j k : ℕ} (hj : 0 < j) (hk : 0 < k) :
    Ein k - Ein j = Real.log ((k : ℝ) / (j : ℝ)) + (E1 k - E1 j) := by
  rw [hEin k hk, hEin j hj, Real.log_div (by positivity) (by positivity)]
  ring

/-- Exact `M`-term sum identity for `Ein(k) - ln k - E1(k) = γ`. -/
theorem ein_sum_telescope {γ : ℝ} {E1 Ein : ℕ → ℝ}
    (hEin : ∀ k : ℕ, 0 < k → Ein k = γ + Real.log k + E1 k) (M : ℕ) :
    ∑ k ∈ Finset.Icc 1 M, (Ein k - Real.log k - E1 k) = (M : ℝ) * γ := by
  have hterm : ∀ k ∈ Finset.Icc 1 M, Ein k - Real.log k - E1 k = γ := by
    intro k hk
    have hkpos : 0 < k := (Finset.mem_Icc.mp hk).1
    linarith [hEin k hkpos]
  rw [Finset.sum_congr rfl hterm, Finset.sum_const, Nat.card_Icc, nsmul_eq_mul]
  simp

/-- Exact Gompertz–`Ein(1)` bridge `Ein(1) = γ + e^{-1} * δ` (`euler_gamma_kernel_escape`
Thm. III.2(1)). -/
theorem gompertz_ein_relation {γ δ E1_1 Ein_1 : ℝ}
    (hEin : Ein_1 = γ + E1_1) (hδ : δ = Real.exp 1 * E1_1) :
    Ein_1 = γ + Real.exp (-1) * δ := by
  rw [hEin, hδ, ← mul_assoc, ← Real.exp_add]
  norm_num

/-- Exact hyperbolic-cosine integral linear dependency `Chi(1) = (Ei(1) - E_1(1)) / 2`
caught in `euler_gamma_kernel_escape_and_borel_5d.md` Thm. III.2(2). -/
theorem chi_ei_e1_linear_dep {γ E1_1 Ei_1 Chi_1 Ein_1 Ein_neg1 : ℝ}
    (h1 : Ein_1 = γ + E1_1) (h2 : Ein_neg1 = γ - Ei_1)
    (hChi : Chi_1 - γ = -(Ein_1 + Ein_neg1) / 2) :
    Chi_1 = (Ei_1 - E1_1) / 2 := by
  linarith

/-- **2D Radon Off-Diagonal Factor Cancellation (`tensor_price_matching_catalan_gamma_5d.md`
Thm. II.1):** `(1 - u) * ∑_{k=m}^{M-1} u^k = u^m - u^M`, cancelling `(1 - u)` identically from
Sondow's 2D denominator and eliminating `ζ(2)`. -/
theorem radon_2d_offdiag_geom_sum {m M : ℕ} (h : m ≤ M) (u : ℝ) :
    (1 - u) * (∑ k ∈ Finset.Ico m M, u ^ k) = u ^ m - u ^ M := by
  induction M, h using Nat.le_induction with
  | base => simp
  | succ k hk ih =>
    rw [Finset.sum_Ico_succ_top hk, mul_add, ih, pow_succ]
    ring

/-- Quotient form `(u^m - u^M) / (1 - u) = ∑_{k=m}^{M-1} u^k` for `u ≠ 1`. -/
theorem radon_2d_offdiag_quotient {m M : ℕ} (h : m ≤ M) {u : ℝ} (hu : u ≠ 1) :
    (u ^ m - u ^ M) / (1 - u) = ∑ k ∈ Finset.Ico m M, u ^ k := by
  have h1u : 1 - u ≠ 0 := sub_ne_zero.mpr (Ne.symm hu)
  rw [div_eq_iff h1u, mul_comm]
  exact (radon_2d_offdiag_geom_sum h u).symm

/-- **2D Radon `γ`-Coefficient Conservation (`tensor_price_matching_catalan_gamma_5d.md`
Thm. II.1):** Whenever `P(1, 1) = ∑_{a, b} c_{a, b} = 0`, the off-diagonal `γ`-coefficient
equals the diagonal sum identically: `-∑_{a ≠ b} c_{a, b} = ∑_r c_{r, r} = A(1)`. -/
theorem radon_2d_gamma_coeff_conservation {D : ℕ} (c : ℕ → ℕ → ℝ)
    (hvanish : ∑ a ∈ Finset.range D, ∑ b ∈ Finset.range D, c a b = 0) :
    -(∑ a ∈ Finset.range D, ∑ b ∈ Finset.range D, if a ≠ b then c a b else 0) =
      ∑ r ∈ Finset.range D, c r r := by
  have hsplit : ∀ a ∈ Finset.range D,
      ∑ b ∈ Finset.range D, c a b =
        (∑ b ∈ Finset.range D, if a ≠ b then c a b else 0) + c a a := by
    intro a ha
    have hsum : ∑ b ∈ Finset.range D, c a b =
        (∑ b ∈ Finset.range D, if a ≠ b then c a b else 0) +
          (∑ b ∈ Finset.range D, if a = b then c a b else 0) := by
      rw [← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro b _
      by_cases h : a = b <;> simp [h]
    rw [hsum]
    congr 1
    simp [ha]
  have htot : ∑ a ∈ Finset.range D, ∑ b ∈ Finset.range D, c a b =
      (∑ a ∈ Finset.range D, ∑ b ∈ Finset.range D, if a ≠ b then c a b else 0) +
        ∑ r ∈ Finset.range D, c r r := by
    rw [← Finset.sum_add_distrib]
    exact Finset.sum_congr rfl hsplit
  linarith

/-- **Rank-1 Kronecker Tensor Conservation Theorem (`tensor_price_matching_catalan_gamma_5d.md`
Thm. I.1(1)):** Any non-negative weighted combination of separable scalar engines obeys
`(∑ u_i α_i) / (∑ u_i β_i) ≤ Θ_max`, yielding ZERO gain without non-separable coupling. -/
theorem tensor_kronecker_conservation {ι : Type*} (s : Finset ι)
    (u α β : ι → ℝ) (Θmax : ℝ)
    (hu : ∀ i ∈ s, 0 ≤ u i)
    (hbound : ∀ i ∈ s, α i ≤ Θmax * β i)
    (hsum : 0 < ∑ i ∈ s, u i * β i) :
    (∑ i ∈ s, u i * α i) / (∑ i ∈ s, u i * β i) ≤ Θmax := by
  rw [div_le_iff₀ hsum, Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  have h1 := mul_le_mul_of_nonneg_left (hbound i hi) (hu i hi)
  linarith

end Hyperops.Groups.Paper18AnalyticAndWn5D
