/-
# Paper 34: Meta-Newton & Closed-Form Meta-Halley Fixed Points, `s = -2` Schwarzian
  Curvature Error Law, Commutative-Algebra `f'/f` Jacobian Collapse vs. Quaternionic
  `[NULL]`, `p`-Adic Hensel–Newton / Composite-Base Chimeras, Pointwise Taylor-Bundle
  Collapses, Burgers/Lambert-`W`, Curved `s = -2` Jets Across `∞`, & Global Mahler
  Binomial Collapse in `ℳ_5`

Machine-checked Lean 4 formalization of the unconditional theorems across two monographs
in Ethan Louderback's continuous hyperoperations / 5D Master Space program:
- Part I: `meta_newton_halley_hensel_wn_5d.md`
  (Meta-Newton `𝒩[g] = z - g/g'` fixed-point equivalence, codomain scale invariance,
   exact `HasDerivAt` proof that any Lambert-`W` branch `g_c(z) = -e^{w(z)}/c = -z/w(z)`
   satisfies `𝒩[g_c] = g_c` identically while `+z/w(z)` lands on `g_c` in 1 step;
   shifted vs. multiplicative eigenfunction separation `[NULL]` for `e^{α z}`;
   exact Meta-Halley `ℋ[g] = g` scaling reduction to Riccati `v' = (s-v)(v-1)/(2s)`,
   Kummer linearization `2s Y'' + (1-s) Y' + (1/2) Y = 0`, closed-form `erfi`/`erf`
   parametric solutions, and conserved first integral `dI/dt = 0`;
   iterated Meta-Newton collapses on `z^α`, `e^{α z}`, all-`d` rational orbit of `z^d - 1`,
   and exact Fréchet operator `D𝒩|_{g_c}[H] = (1+w)(H - H')` with eigenfunctions
   `e^w (1+w)^{-λ}` and discrete spectrum `{-k}` on `e^w ℝ[w]`;
   Halley `s = -2` Möbius/Einstein parabolic law, `H_f = N_{f/√f'}`, osculating Padé `[1/1]`
   root, 1-step `PSL_2` exactness, Order-4 Schwarzian Curvature Error Law
   `H_f(r+h) - r = -(1/6){f,r} h^3 - (1/8){f,r}' h^4 + O(h^5)` with vanishing cross-term,
   and `Φ_{-2,q}` relativistic expansion `-(1/6) K_q z^3 - (17/60) K_q^2 z^5 + O(z^7)`;
   universal commutative-algebra `f'/f` Jacobian collapse instantiated on 2D Eisenstein
   `ℚ(ω)`, 3D Klein Cubic `K_7`, and 4D Penrose `ℚ(ζ_5)`, contrasted with the sharp
   Quaternionic `[NULL]` wall `Df_i(j) = 0 ≠ 2k`, `det J_F(q) = 16 (Re q)^2 |q|^2` vs.
   `det ρ_L(2q) = 16 |q|^4`, and exact Slice-Regular Rescue on commuting slices `ℂ_I`;
   `p`-adic Hensel–Newton quadratic valuation-doubling, 3-way `∞`-multiplier trichotomy
   `λ_∞ = d/(d-1)`, certified 2-cycles `{0 ↔ 1}` and `{-1 ↔ 0}` (`λ = 56/15`), and
   composite-base chimera witnesses on `R_6` and `R_10`.)
- Part II: `pointwise_taylor_bundle_collapse_5d.md`
  (Faà di Bruno jet pushforward orders `k = 1..4`, pointwise-vs.-Lie rigidity `[NULL]`
   witness `2a ≠ e·a`, inviscid Burgers PDE `u_t + u u_a = 0` from self-shift
   `u = u_0(a - t u)` with closed-form Lambert-`W` solution `W(t e^a)/t` and gradient
   blowup condition `1 + t u_0' = 0`, multiplicative eigen-collapses on `e^{α a}` and
   Mellin `a^s` with `[NULL]` wall `μ > 2`;
   kernel-weighted moment-to-operator collapses: Borel–Euler `(1-D)^{-1}` on `e^{α a}`
   (`|α| < 1` vs. `[NULL]` `α = 1`) and integral resolvent `(1-D)(e^a F(a)) = f(a)`,
   Gaussian heat collapse `e^{(1/4)D^2} H_n(a) = (2a)^n` on Hermite `H_0..H_4`,
   Euler–Maclaurin non-positivity `[NULL]` witness `B_4 = -1/30 < 0`,
   Gevrey-1 divergence of `(1-D)^{-1}(1/a) = ∑ (-1)^n n!/a^{n+1}` for all `a ≠ 0`,
   and Cauchy flat bump `e^{-1/a^2}` vanishing all derivatives at `0`;
   curved `s = -2` Möbius differential operator `𝒟_q = (1 + q a^2) d/da`, exact `tan`/`tanh`
   chain rules, crossing-through-`∞` witness `2 ⊕_{+1} 1 = -3`, and landing-on-`∞` witness;
   Legendre `p`-adic factorial valuation `[NULL]` Taylor radius wall vs. exact Global Mahler
   Polynomial Collapse `∑ (Δ^k P)(a) C(h, k) = P(a + h)` for all `a, h ∈ ℤ` and Frobenius
   `p^m ∣ Δ^{mp} D_p(a)` divisibility.)

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Analysis.Calculus.Deriv.Add
import Mathlib.Analysis.Calculus.Deriv.Comp
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Mul
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Analysis.Calculus.IteratedDeriv.Defs
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.NumberTheory.Padics.PadicVal.Basic
import Mathlib.Tactic

namespace Hyperops.Paper34MetaNewtonTaylorCollapse5D

open Matrix Polynomial BigOperators Filter Topology

/-! ==========================================================================
    PART I — Meta-Newton, Closed-Form Meta-Halley, `s = -2` Schwarzian Error
    Law, Commutative `f'/f` Collapse, & `p`-Adic Hensel–Newton
    (`meta_newton_halley_hensel_wn_5d.md`)
    ========================================================================== -/

/-! ### I.1 Meta-Newton Operator, Lambert-`W` Fixed-Point Manifold, & Shifted
    vs. Multiplicative Eigenfunction Dichotomy -/

section MetaNewtonOperator

/-- Algebraic 1-jet Meta-Newton step `𝒩[g](z) = z - g / g'`. -/
def metaNewtonStep {K : Type*} [Field K] (z g gp : K) : K :=
  z - g / gp

/-- Analytic Meta-Newton operator `𝒩[g](z) = z - g(z) / g'(z)` on `ℝ → ℝ`. -/
noncomputable def metaNewton (g : ℝ → ℝ) (z : ℝ) : ℝ :=
  z - g z / deriv g z

/-- Shifted Meta-Newton operator `𝒩_shift[f](z) = f(z) - f(z) / f'(z)`. -/
noncomputable def metaNewtonShift (f : ℝ → ℝ) (z : ℝ) : ℝ :=
  f z - f z / deriv f z

/-- Multiplicative Meta-Newton operator `𝒩_mult[f](z) = f(z) - f(z)^2 / f'(z)`. -/
noncomputable def metaNewtonMult (f : ℝ → ℝ) (z : ℝ) : ℝ :=
  f z - (f z) ^ 2 / deriv f z

/-- Exact algebraic equivalence of the Meta-Newton fixed-point equation
    `z - g/g' = g ↔ g' = g / (z - g)`. -/
theorem metaNewtonStep_fixed_iff {K : Type*} [Field K] (z g gp : K)
    (hgp : gp ≠ 0) (hzg : z - g ≠ 0) :
    metaNewtonStep z g gp = g ↔ gp = g / (z - g) := by
  unfold metaNewtonStep
  constructor
  · intro h
    have h1 : g / gp = z - g := by linear_combination -h
    have h2 : g = (z - g) * gp := (div_eq_iff hgp).mp h1
    exact ((eq_div_iff hzg).mpr (by rw [mul_comm]; exact h2.symm))
  · intro h
    have h1 : gp * (z - g) = g := (eq_div_iff hzg).mp h
    have h2 : g / gp = z - g := (div_eq_iff hgp).mpr (by rw [mul_comm]; exact h1.symm)
    rw [h2]; ring

/-- Exact codomain scale invariance `𝒩[λ g] = 𝒩[g]` at the 1-jet level (`λ ≠ 0`). -/
theorem metaNewtonStep_scale_invariance {K : Type*} [Field K] (z g gp lam : K)
    (hlam : lam ≠ 0) :
    metaNewtonStep z (lam * g) (lam * gp) = metaNewtonStep z g gp := by
  unfold metaNewtonStep
  rw [mul_div_mul_left g gp hlam]

/-- Exact codomain scale invariance `𝒩[λ g](z) = 𝒩[g](z)` for any differentiable `g`. -/
theorem metaNewton_scale_invariance (g : ℝ → ℝ) (z gp lam : ℝ)
    (hg : HasDerivAt g gp z) (hlam : lam ≠ 0) :
    metaNewton (fun x ↦ lam * g x) z = metaNewton g z := by
  unfold metaNewton
  have hg' : HasDerivAt (fun x ↦ lam * g x) (lam * gp) z := hg.const_mul lam
  rw [hg'.deriv, hg.deriv, mul_div_mul_left (g z) gp hlam]

/-- Exact sign involution: negating `g` leaves `𝒩[g]` unchanged (sending `+z/W(cz)`
    directly onto `-z/W(cz)` in 1 step). -/
theorem metaNewtonStep_sign_involution {K : Type*} [Field K] (z g gp : K) :
    metaNewtonStep z (-g) (-gp) = metaNewtonStep z g gp := by
  unfold metaNewtonStep
  rw [neg_div_neg_eq]

/-- Exact implicit derivative of any Lambert-`W` branch `w(z)` satisfying
    `w(z) e^{w(z)} = c z`: `g_c(z) = -e^{w(z)} / c` has derivative `-1 / (1 + w(z))`. -/
theorem metaNewton_lambertW_deriv (w : ℝ → ℝ) (c z wp : ℝ)
    (hc : c ≠ 0) (hw : HasDerivAt w wp z)
    (hrel : HasDerivAt (fun x ↦ w x * Real.exp (w x)) c z)
    (h1w : 1 + w z ≠ 0) :
    HasDerivAt (fun x ↦ -(Real.exp (w x) / c)) (-(1 / (1 + w z))) z := by
  have hprod : HasDerivAt (fun x ↦ w x * Real.exp (w x))
      (wp * Real.exp (w z) + w z * (Real.exp (w z) * wp)) z :=
    hw.mul (Real.hasDerivAt_exp (w z) |>.comp z hw)
  have heq : wp * Real.exp (w z) + w z * (Real.exp (w z) * wp) = c :=
    hprod.unique hrel
  have hwp : Real.exp (w z) * wp / c = 1 / (1 + w z) := by
    field_simp [hc, h1w]
    linarith
  have hgc : HasDerivAt (fun x ↦ -(Real.exp (w x) / c))
      (-(Real.exp (w z) * wp / c)) z :=
    ((Real.hasDerivAt_exp (w z) |>.comp z hw).div_const c).neg
  rwa [hwp] at hgc

/-- **Theorem 1.1(1) (Exact Lambert-`W` Meta-Newton Fixed-Point Manifold):**
    For ANY branch `w(z)` satisfying `w(z) e^{w(z)} = c z` (`c ≠ 0, 1 + w(z) ≠ 0`),
    `g_c(z) = -e^{w(z)} / c = -z / w(z)` satisfies `𝒩[g_c](z) = g_c(z)` identically. -/
theorem metaNewton_lambertW_fixed (w : ℝ → ℝ) (c z wp : ℝ)
    (hc : c ≠ 0) (hw : HasDerivAt w wp z)
    (hwe : w z * Real.exp (w z) = c * z)
    (hrel : HasDerivAt (fun x ↦ w x * Real.exp (w x)) c z)
    (h1w : 1 + w z ≠ 0) :
    metaNewton (fun x ↦ -(Real.exp (w x) / c)) z = -(Real.exp (w z) / c) := by
  have hderiv := metaNewton_lambertW_deriv w c z wp hc hw hrel h1w
  unfold metaNewton
  rw [hderiv.deriv]
  field_simp [hc, h1w]
  linarith

/-- One-step sign collapse of the opposite branch `+e^{w(z)}/c = +z/w(z)`:
    `𝒩[+e^w/c](z) = -e^w/c = g_c(z)` in a single Meta-Newton iteration. -/
theorem metaNewton_lambertW_pos_branch_one_step (w : ℝ → ℝ) (c z wp : ℝ)
    (hc : c ≠ 0) (hw : HasDerivAt w wp z)
    (hwe : w z * Real.exp (w z) = c * z)
    (hrel : HasDerivAt (fun x ↦ w x * Real.exp (w x)) c z)
    (h1w : 1 + w z ≠ 0) :
    metaNewton (fun x ↦ Real.exp (w x) / c) z = -(Real.exp (w z) / c) := by
  have hprod : HasDerivAt (fun x ↦ w x * Real.exp (w x))
      (wp * Real.exp (w z) + w z * (Real.exp (w z) * wp)) z :=
    hw.mul (Real.hasDerivAt_exp (w z) |>.comp z hw)
  have heq : wp * Real.exp (w z) + w z * (Real.exp (w z) * wp) = c :=
    hprod.unique hrel
  have hwp : Real.exp (w z) * wp / c = 1 / (1 + w z) := by
    field_simp [hc, h1w]
    linarith
  have hpos : HasDerivAt (fun x ↦ Real.exp (w x) / c) (1 / (1 + w z)) z :=
    ((Real.hasDerivAt_exp (w z) |>.comp z hw).div_const c).congr_deriv hwp
  unfold metaNewton
  rw [hpos.deriv]
  field_simp [hc, h1w]
  linarith

/-- The identity function `g(z) = z` is NOT a Meta-Newton fixed point for `z ≠ 0`:
    `𝒩[id](z) = 0`. -/
theorem metaNewton_id_zero (z : ℝ) : metaNewton id z = 0 := by
  unfold metaNewton
  rw [(hasDerivAt_id z).deriv]
  simp

/-- **Theorem 1.1(2) (Shifted Meta-Newton Eigenvalue Equivalence):**
    At any non-zero point, `f - f / f' = λ f ↔ f' = 1 / (1 - λ)` (`λ ≠ 1`). -/
theorem metaNewtonShift_eigen_iff {K : Type*} [Field K] (f fp lam : K)
    (hf : f ≠ 0) (hfp : fp ≠ 0) (hlam : 1 - lam ≠ 0) :
    f - f / fp = lam * f ↔ fp = 1 / (1 - lam) := by
  constructor
  · intro h
    have h1 : f * (1 - 1 / fp) = f * lam := by
      calc f * (1 - 1 / fp) = f - f / fp := by ring
      _ = lam * f := h
      _ = f * lam := by ring
    have h2 : 1 - 1 / fp = lam := mul_left_cancel₀ hf h1
    have h3 : 1 / fp = 1 - lam := by linear_combination -h2
    have h4 : 1 = (1 - lam) * fp := (div_eq_iff hfp).mp h3
    exact (eq_div_iff hlam).mpr (by rw [mul_comm]; exact h4.symm)
  · intro h
    rw [h]
    field_simp [hlam]
    ring

/-- Sharp `[NULL]` wall for shifted Meta-Newton at `λ = 1`: no `f ≠ 0` with `f' ≠ 0`
    satisfies `f - f / f' = f`. -/
theorem metaNewtonShift_lambda_one_null {K : Type*} [Field K] (f fp : K)
    (hf : f ≠ 0) (hfp : fp ≠ 0) :
    f - f / fp ≠ f := by
  intro h
  have h1 : f / fp = 0 := by linear_combination -h
  exact div_ne_zero hf hfp h1

/-- Exact affine-linear solution `f(z) = z / (1 - λ) + C` of `𝒩_shift[f] = λ f`. -/
theorem metaNewtonShift_affine_solution (lam C z : ℝ) (hlam : 1 - lam ≠ 0) :
    metaNewtonShift (fun x ↦ x / (1 - lam) + C) z = lam * (z / (1 - lam) + C) := by
  unfold metaNewtonShift
  have hd : HasDerivAt (fun x ↦ x / (1 - lam) + C) (1 / (1 - lam)) z := by
    simpa using ((hasDerivAt_id z).div_const (1 - lam)).add_const C
  rw [hd.deriv]
  field_simp [hlam]
  ring

/-- Sharp `[NULL]` correction: the exponential `f(z) = C e^{z/(1-λ)}` produces an
    additive translation `f(z) - (1 - λ)` under `𝒩_shift`, NOT `λ f(z)`. -/
theorem metaNewtonShift_exp_null (lam C z : ℝ) (_hlam : 1 - lam ≠ 0) (hC : C ≠ 0) :
    metaNewtonShift (fun x ↦ C * Real.exp (x / (1 - lam))) z =
      C * Real.exp (z / (1 - lam)) - (1 - lam) := by
  unfold metaNewtonShift
  have hd : HasDerivAt (fun x ↦ C * Real.exp (x / (1 - lam)))
      (C * (Real.exp (z / (1 - lam)) * (1 / (1 - lam)))) z := by
    have h1 : HasDerivAt (fun x ↦ x / (1 - lam)) (1 / (1 - lam)) z := by
      simpa using (hasDerivAt_id z).div_const (1 - lam)
    exact (Real.hasDerivAt_exp (z / (1 - lam)) |>.comp z h1).const_mul C
  rw [hd.deriv]
  have hexp : Real.exp (z / (1 - lam)) ≠ 0 := Real.exp_ne_zero _
  field_simp [hC, hexp]

/-- Exact exponential eigenfunctions `f(z) = C e^{z/(1-λ)}` of BOTH multiplicative
    Meta-Newton `𝒩_mult[f] = λ f` AND constant-step Meta-Newton `𝒩[f](z) = z - (1-λ)`. -/
theorem metaNewtonMult_exp_eigen (lam C z : ℝ) (_hlam : 1 - lam ≠ 0) (hC : C ≠ 0) :
    metaNewtonMult (fun x ↦ C * Real.exp (x / (1 - lam))) z =
        lam * (C * Real.exp (z / (1 - lam))) ∧
      metaNewton (fun x ↦ C * Real.exp (x / (1 - lam))) z = z - (1 - lam) := by
  have hd : HasDerivAt (fun x ↦ C * Real.exp (x / (1 - lam)))
      (C * (Real.exp (z / (1 - lam)) * (1 / (1 - lam)))) z := by
    have h1 : HasDerivAt (fun x ↦ x / (1 - lam)) (1 / (1 - lam)) z := by
      simpa using (hasDerivAt_id z).div_const (1 - lam)
    exact (Real.hasDerivAt_exp (z / (1 - lam)) |>.comp z h1).const_mul C
  have hexp : Real.exp (z / (1 - lam)) ≠ 0 := Real.exp_ne_zero _
  constructor
  · unfold metaNewtonMult
    rw [hd.deriv]
    field_simp [hC, hexp]
    ring
  · unfold metaNewton
    rw [hd.deriv]
    field_simp [hC, hexp]

end MetaNewtonOperator

/-! ### I.2 Closed-Form Meta-Halley Riccati `→` Kummer Reduction, Parametric
    `erfi`/`erf` Solutions, & Conserved First Integral -/

section MetaHalleyClosedForm

/-- Algebraic 2-jet Meta-Halley step
    `ℋ[g](z) = z - (g/g') / (1 - g g'' / (2 (g')^2))`. -/
def metaHalleyStep {K : Type*} [Field K] (z g gp gpp : K) : K :=
  z - (g / gp) / (1 - g * gpp / (2 * gp ^ 2))

/-- Exact equivalence of the Meta-Halley fixed-point equation `ℋ[g](z) = g(z)` with
    the cleared second-order ODE `(z - g) * (2 (g')^2 - g g'') = 2 g g'`. -/
theorem metaHalleyStep_fixed_iff {K : Type*} [Field K] [CharZero K]
    (z g gp gpp : K) (hgp : gp ≠ 0) (hden : 2 * gp ^ 2 - g * gpp ≠ 0) :
    metaHalleyStep z g gp gpp = g ↔
      (z - g) * (2 * gp ^ 2 - g * gpp) = 2 * g * gp := by
  unfold metaHalleyStep
  have h1 : 1 - g * gpp / (2 * gp ^ 2) = (2 * gp ^ 2 - g * gpp) / (2 * gp ^ 2) := by
    field_simp [hgp]
  rw [h1]
  constructor
  · intro h
    have h2 : (g / gp) / ((2 * gp ^ 2 - g * gpp) / (2 * gp ^ 2)) = z - g := by
      linear_combination -h
    have h3 : 2 * g * gp / (2 * gp ^ 2 - g * gpp) = z - g := by
      convert h2 using 1
      field_simp [hgp, hden]
    exact ((div_eq_iff hden).mp h3).symm
  · intro h
    have h2 : 2 * g * gp / (2 * gp ^ 2 - g * gpp) = z - g :=
      (div_eq_iff hden).mpr h.symm
    have h3 : (g / gp) / ((2 * gp ^ 2 - g * gpp) / (2 * gp ^ 2)) = z - g := by
      convert h2 using 1
      field_simp [hgp, hden]
    rw [h3]; ring

/-- Exact diagonal scaling symmetry `(z, g) ↦ (λ z, λ g)` of the Meta-Halley operator. -/
theorem metaHalleyStep_scale_invariance {K : Type*} [Field K] [CharZero K]
    (z g gp gpp lam : K) (hlam : lam ≠ 0) :
    metaHalleyStep (lam * z) (lam * g) gp (gpp / lam) =
      lam * metaHalleyStep z g gp gpp := by
  unfold metaHalleyStep
  have hmul : lam * g * (gpp / lam) = g * gpp := by field_simp [hlam]
  rw [hmul]
  ring

/-- **Theorem 1.2(1a) (Exact Scaling Reduction of Meta-Halley to the Riccati ODE):**
    In scaling invariants `v = z/g` and `s = z^2 g'/g^2`, the Meta-Halley ODE
    `(z - g)(2 (g')^2 - g g'') = 2 g g'` implies `2 s v' = (s - v)(v - 1) s'`,
    i.e., `dv/ds = (s - v)(v - 1) / (2 s)`. -/
theorem metaHalley_scaling_reduction_to_riccati (z g gp gpp : ℝ)
    (hz : z ≠ 0) (hg : g ≠ 0) (hzg : z - g ≠ 0)
    (hode : (z - g) * (2 * gp ^ 2 - g * gpp) = 2 * g * gp) :
    let v := z / g
    let s := z ^ 2 * gp / g ^ 2
    let vp := (g - z * gp) / g ^ 2
    let sp := (2 * z * gp * g + z ^ 2 * gpp * g - 2 * z ^ 2 * gp ^ 2) / g ^ 3
    2 * s * vp = (s - v) * (v - 1) * sp := by
  intro v s vp sp
  have hgpp : g * gpp = 2 * gp ^ 2 - 2 * g * gp / (z - g) := by
    have h1 : 2 * gp ^ 2 - g * gpp = 2 * g * gp / (z - g) :=
      (eq_div_iff hzg).mpr (by rw [mul_comm]; exact hode)
    linarith
  have hsp : sp = 2 * z * gp * (g * (z - g) - z * g) / ((z - g) * g ^ 3) := by
    dsimp only [sp]
    have hkey : z ^ 2 * gpp * g = z ^ 2 * (g * gpp) := by ring
    rw [hkey, hgpp]
    field_simp [hg, hzg]
    ring
  dsimp only [v, s, vp]
  rw [hsp]
  field_simp [hz, hg, hzg]
  ring

/-- **Theorem 1.2(1b) (Exact Riccati `→` Kummer Linearization):**
    Under `v(s) = 2 s Y'(s) / Y(s)`, the Riccati equation `v' = (s - v)(v - 1) / (2 s)`
    is algebraically equivalent to Kummer's confluent hypergeometric ODE
    `2 s Y'' + (1 - s) Y' + (1/2) Y = 0`. -/
theorem metaHalley_riccati_to_kummer {K : Type*} [Field K] [CharZero K]
    (s Y Yp Ypp : K) (hs : s ≠ 0) (hY : Y ≠ 0) :
    let v := 2 * s * Yp / Y
    let vp := (2 * (Yp + s * Ypp) * Y - 2 * s * Yp ^ 2) / Y ^ 2
    vp = (s - v) * (v - 1) / (2 * s) ↔
      2 * s * Ypp + (1 - s) * Yp + (1 / 2 : K) * Y = 0 := by
  intro v vp
  dsimp only [v, vp]
  constructor
  · intro h
    have h1 : (2 * (Yp + s * Ypp) * Y - 2 * s * Yp ^ 2) * (2 * s) =
        (s * Y - 2 * s * Yp) * (2 * s * Yp - Y) := by
      have h2 : (2 * (Yp + s * Ypp) * Y - 2 * s * Yp ^ 2) / Y ^ 2 =
          (s * Y - 2 * s * Yp) * (2 * s * Yp - Y) / (2 * s * Y ^ 2) := by
        convert h using 1
        field_simp [hs, hY]
      have h3 := (div_eq_div_iff (pow_ne_zero 2 hY)
        (mul_ne_zero (mul_ne_zero two_ne_zero hs) (pow_ne_zero 2 hY))).mp h2
      have h4 : Y ^ 2 ≠ 0 := pow_ne_zero 2 hY
      apply mul_right_cancel₀ h4
      linear_combination h3
    have h2 : 2 * s * Y * (2 * s * Ypp + (1 - s) * Yp + (1 / 2 : K) * Y) = 0 := by
      linear_combination h1
    have h2sY : 2 * s * Y ≠ 0 := mul_ne_zero (mul_ne_zero two_ne_zero hs) hY
    exact (mul_eq_zero.mp h2).resolve_left h2sY
  · intro h
    have h1 : (2 * (Yp + s * Ypp) * Y - 2 * s * Yp ^ 2) * (2 * s) =
        (s * Y - 2 * s * Yp) * (2 * s * Yp - Y) := by
      linear_combination 2 * s * Y * h
    have h2 : (2 * (Yp + s * Ypp) * Y - 2 * s * Yp ^ 2) / Y ^ 2 =
        (s * Y - 2 * s * Yp) * (2 * s * Yp - Y) / (2 * s * Y ^ 2) := by
      rw [div_eq_div_iff (pow_ne_zero 2 hY)
        (mul_ne_zero (mul_ne_zero two_ne_zero hs) (pow_ne_zero 2 hY))]
      linear_combination Y ^ 2 * h1
    rw [h2]
    field_simp [hs, hY]

private lemma hasDerivAt_sqrt_pos {x : ℝ} (hx : 0 < x) :
    HasDerivAt Real.sqrt (1 / (2 * Real.sqrt x)) x := by
  have h : HasDerivAt (fun y : ℝ ↦ y ^ (1 / 2 : ℝ))
      ((1 / 2 : ℝ) * x ^ ((1 / 2 : ℝ) - 1)) x :=
    Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt hx))
  have hfn : (fun y : ℝ ↦ y ^ (1 / 2 : ℝ)) = Real.sqrt := by
    ext y; exact (Real.sqrt_eq_rpow y).symm
  rw [hfn] at h
  refine h.congr_deriv ?_
  have hsq : Real.sqrt x ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hx)
  have heq : x ^ ((1 / 2 : ℝ) - 1) = (Real.sqrt x)⁻¹ := by
    rw [show (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) by ring, Real.rpow_neg (le_of_lt hx),
      ← Real.sqrt_eq_rpow]
  rw [heq]
  field_simp [hsq]

/-- First Kummer basis solution `Y₁(s) = √(s/2)` solves
    `2 s Y₁'' + (1 - s) Y₁' + (1/2) Y₁ = 0` for all `s > 0`. -/
theorem metaHalley_kummer_basis_Y1 (s : ℝ) (hs : 0 < s) :
    let Y1 : ℝ → ℝ := fun u ↦ Real.sqrt (u / 2)
    let Y1p : ℝ → ℝ := fun u ↦ 1 / (4 * Real.sqrt (u / 2))
    let Y1pp : ℝ → ℝ := fun u ↦ -(1 / (16 * Real.sqrt (u / 2) ^ 3))
    HasDerivAt Y1 (Y1p s) s ∧
    HasDerivAt Y1p (Y1pp s) s ∧
    2 * s * Y1pp s + (1 - s) * Y1p s + (1 / 2 : ℝ) * Y1 s = 0 := by
  intro Y1 Y1p Y1pp
  have hsq : Real.sqrt (s / 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by linarith))
  have hsq2 : Real.sqrt (s / 2) ^ 2 = s / 2 := Real.sq_sqrt (by linarith)
  have hd1 : HasDerivAt Y1 (Y1p s) s := by
    have hlin : HasDerivAt (fun u : ℝ ↦ u / 2) (1 / 2) s := by
      simpa using (hasDerivAt_id s).div_const 2
    refine ((hasDerivAt_sqrt_pos (by linarith : (0 : ℝ) < s / 2)).comp s hlin).congr_deriv ?_
    dsimp only [Y1p]
    field_simp [hsq]
    ring
  have hd2 : HasDerivAt Y1p (Y1pp s) s := by
    have hden : HasDerivAt (fun u : ℝ ↦ 4 * Real.sqrt (u / 2)) (4 * Y1p s) s :=
      hd1.const_mul 4
    have hinv := hden.inv (mul_ne_zero (by norm_num) hsq)
    have hfun : Y1p = fun u ↦ (4 * Real.sqrt (u / 2))⁻¹ := by
      ext u; simp [Y1p, one_div]
    rw [hfun]
    refine hinv.congr_deriv ?_
    dsimp only [Y1p, Y1pp]
    field_simp [hsq]
    ring
  refine ⟨hd1, hd2, ?_⟩
  dsimp only [Y1, Y1p, Y1pp]
  have hcube : Real.sqrt (s / 2) ^ 3 = (s / 2) * Real.sqrt (s / 2) := by
    calc Real.sqrt (s / 2) ^ 3 = Real.sqrt (s / 2) ^ 2 * Real.sqrt (s / 2) := by ring
    _ = (s / 2) * Real.sqrt (s / 2) := by rw [hsq2]
  rw [hcube]
  field_simp [hsq, ne_of_gt hs]
  nlinarith [hsq2]

/-- Second Kummer basis solution `Y₂(s) = e^{s/2} - √(s/2) E(√(s/2))` (where
    `E'(t) = 2 e^{t^2}`, i.e. `E(t) = √π erfi(t)`) solves Kummer's ODE identically! -/
theorem metaHalley_kummer_basis_Y2 (E : ℝ → ℝ) (s : ℝ) (hs : 0 < s)
    (hE : HasDerivAt E (2 * Real.exp (Real.sqrt (s / 2) ^ 2)) (Real.sqrt (s / 2))) :
    let Y2 : ℝ → ℝ := fun u ↦ Real.exp (u / 2) - Real.sqrt (u / 2) * E (Real.sqrt (u / 2))
    let Y2p : ℝ → ℝ := fun u ↦ -(E (Real.sqrt (u / 2)) / (4 * Real.sqrt (u / 2)))
    let Y2pp : ℝ → ℝ := fun u ↦
      -(Real.exp (u / 2) / (4 * u)) + E (Real.sqrt (u / 2)) / (16 * Real.sqrt (u / 2) ^ 3)
    HasDerivAt Y2 (Y2p s) s ∧
    HasDerivAt Y2p (Y2pp s) s ∧
    2 * s * Y2pp s + (1 - s) * Y2p s + (1 / 2 : ℝ) * Y2 s = 0 := by
  intro Y2 Y2p Y2pp
  have hsne : s ≠ 0 := ne_of_gt hs
  have hsq : Real.sqrt (s / 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr (by linarith))
  have hsq2 : Real.sqrt (s / 2) ^ 2 = s / 2 := Real.sq_sqrt (by linarith)
  have hsq_mul : Real.sqrt (s / 2) * Real.sqrt (s / 2) = s / 2 :=
    Real.mul_self_sqrt (by linarith)
  have hrt : HasDerivAt (fun u : ℝ ↦ Real.sqrt (u / 2)) (1 / (4 * Real.sqrt (s / 2))) s := by
    have hlin : HasDerivAt (fun u : ℝ ↦ u / 2) (1 / 2) s := by
      simpa using (hasDerivAt_id s).div_const 2
    refine ((hasDerivAt_sqrt_pos (by linarith : (0 : ℝ) < s / 2)).comp s hlin).congr_deriv ?_
    field_simp [hsq]; ring
  have hEcomp : HasDerivAt (fun u : ℝ ↦ E (Real.sqrt (u / 2)))
      (2 * Real.exp (s / 2) * (1 / (4 * Real.sqrt (s / 2)))) s := by
    have hc := hE.comp s hrt
    rwa [hsq2] at hc
  have hexp : HasDerivAt (fun u : ℝ ↦ Real.exp (u / 2)) (Real.exp (s / 2) * (1 / 2)) s := by
    have hlin : HasDerivAt (fun u : ℝ ↦ u / 2) (1 / 2) s := by
      simpa using (hasDerivAt_id s).div_const 2
    exact hlin.exp
  have hd1 : HasDerivAt Y2 (Y2p s) s := by
    refine (hexp.fun_sub (hrt.fun_mul hEcomp)).congr_deriv ?_
    dsimp only [Y2p]
    field_simp [hsq]
    ring
  have hd2 : HasDerivAt Y2p (Y2pp s) s := by
    have hden : HasDerivAt (fun u : ℝ ↦ 4 * Real.sqrt (u / 2))
        (4 * (1 / (4 * Real.sqrt (s / 2)))) s := hrt.const_mul 4
    refine (hEcomp.fun_div hden (mul_ne_zero (by norm_num) hsq)).fun_neg.congr_deriv ?_
    dsimp only [Y2pp]
    have hcube : Real.sqrt (s / 2) ^ 3 = (s / 2) * Real.sqrt (s / 2) := by
      calc Real.sqrt (s / 2) ^ 3 = Real.sqrt (s / 2) ^ 2 * Real.sqrt (s / 2) := by ring
      _ = (s / 2) * Real.sqrt (s / 2) := by rw [hsq2]
    rw [hcube]
    field_simp [hsq, hsne]
    rw [hsq2]
    ring
  refine ⟨hd1, hd2, ?_⟩
  dsimp only [Y2, Y2p, Y2pp]
  have hcube : Real.sqrt (s / 2) ^ 3 = (s / 2) * Real.sqrt (s / 2) := by
    calc Real.sqrt (s / 2) ^ 3 = Real.sqrt (s / 2) ^ 2 * Real.sqrt (s / 2) := by ring
    _ = (s / 2) * Real.sqrt (s / 2) := by rw [hsq2]
  rw [hcube]
  have hterm : Real.sqrt (s / 2) * (Real.exp (s / 2) - Real.sqrt (s / 2) * E (Real.sqrt (s / 2))) =
      Real.sqrt (s / 2) * Real.exp (s / 2) - (s / 2) * E (Real.sqrt (s / 2)) := by
    calc Real.sqrt (s / 2) * (Real.exp (s / 2) - Real.sqrt (s / 2) * E (Real.sqrt (s / 2)))
        = Real.sqrt (s / 2) * Real.exp (s / 2) -
            (Real.sqrt (s / 2) * Real.sqrt (s / 2)) * E (Real.sqrt (s / 2)) := by ring
      _ = Real.sqrt (s / 2) * Real.exp (s / 2) - (s / 2) * E (Real.sqrt (s / 2)) := by rw [hsq_mul]
  field_simp [hsq, hsne]
  linear_combination 64 * hterm

/-- **Theorem 1.2(2a) (Exact Closed-Form `erfi` Parametric Solution of Meta-Halley):**
    For any `E : ℝ → ℝ` with `E'(t) = 2 e^{t^2}` (i.e. `√π erfi(t)`), the exact
    parametric curve `z(t) = C t / (e^{t^2} + t(κ - E t))`, `g(t) = C / (κ - E t)`
    satisfies `g'(z) = 2 D(t)^2 / A(t)^2` and `ℋ[g](z) = g(z)` identically! -/
theorem metaHalley_parametric_erfi_fixed (E : ℝ → ℝ) (C κ t : ℝ)
    (hE : HasDerivAt E (2 * Real.exp (t ^ 2)) t)
    (hC : C ≠ 0) (hA : κ - E t ≠ 0)
    (hD : Real.exp (t ^ 2) + t * (κ - E t) ≠ 0) :
    let A : ℝ → ℝ := fun u ↦ κ - E u
    let D : ℝ → ℝ := fun u ↦ Real.exp (u ^ 2) + u * A u
    let zf : ℝ → ℝ := fun u ↦ C * u / D u
    let gf : ℝ → ℝ := fun u ↦ C / A u
    let gpFn : ℝ → ℝ := fun u ↦ 2 * D u ^ 2 / A u ^ 2
    let zp : ℝ := C * Real.exp (t ^ 2) / D t ^ 2
    let gp_t : ℝ := 2 * C * Real.exp (t ^ 2) / A t ^ 2
    let gpp_t : ℝ := 4 * D t * (A t ^ 2 + 2 * Real.exp (t ^ 2) * D t) / A t ^ 3
    HasDerivAt zf zp t ∧
    HasDerivAt gf gp_t t ∧
    gp_t / zp = gpFn t ∧
    HasDerivAt gpFn gpp_t t ∧
    metaHalleyStep (zf t) (gf t) (gpFn t) (gpp_t / zp) = gf t := by
  intro A D zf gf gpFn zp gp_t gpp_t
  have hexp : Real.exp (t ^ 2) ≠ 0 := Real.exp_ne_zero _
  have hAd : HasDerivAt A (-(2 * Real.exp (t ^ 2))) t := by
    simpa using hE.const_sub κ
  have hDd : HasDerivAt D (A t) t := by
    have hsq : HasDerivAt (fun u : ℝ ↦ u ^ 2) (2 * t) t := by
      simpa using (hasDerivAt_pow 2 t)
    have he2 : HasDerivAt (fun u : ℝ ↦ Real.exp (u ^ 2)) (Real.exp (t ^ 2) * (2 * t)) t :=
      hsq.exp
    have huA : HasDerivAt (fun u : ℝ ↦ u * A u) (1 * A t + t * (-(2 * Real.exp (t ^ 2)))) t :=
      (hasDerivAt_id t).fun_mul hAd
    exact (he2.fun_add huA).congr_deriv (by ring)
  have hzd : HasDerivAt zf zp t := by
    have hnum : HasDerivAt (fun u : ℝ ↦ C * u) C t := by
      simpa using (hasDerivAt_id t).const_mul C
    refine (hnum.fun_div hDd hD).congr_deriv ?_
    dsimp only [zp, D]
    field_simp [hD]
    ring
  have hgd : HasDerivAt gf gp_t t := by
    refine ((hasDerivAt_const t C).fun_div hAd hA).congr_deriv ?_
    dsimp only [gp_t]
    field_simp [hA]
    ring
  have hgp_eq : gp_t / zp = gpFn t := by
    dsimp only [gp_t, zp, gpFn]
    field_simp [hC, hexp, hA, hD]
  have hgpp_d : HasDerivAt gpFn gpp_t t := by
    have hnum : HasDerivAt (fun u : ℝ ↦ 2 * D u ^ 2) (2 * (2 * D t ^ 1 * A t)) t :=
      (hDd.fun_pow 2).const_mul 2
    have hden : HasDerivAt (fun u : ℝ ↦ A u ^ 2) (2 * A t ^ 1 * (-(2 * Real.exp (t ^ 2)))) t :=
      hAd.fun_pow 2
    refine (hnum.fun_div hden (pow_ne_zero 2 hA)).congr_deriv ?_
    dsimp only [gpp_t]
    field_simp [hA]
    ring
  refine ⟨hzd, hgd, hgp_eq, hgpp_d, ?_⟩
  set a := A t
  set d := D t
  set e := Real.exp (t ^ 2)
  have ha : a ≠ 0 := hA
  have hd : d ≠ 0 := hD
  have he : e ≠ 0 := hexp
  have hd_eq : d = e + t * a := rfl
  have hgp_ne : gpFn t ≠ 0 := by
    dsimp only [gpFn]
    exact div_ne_zero (mul_ne_zero two_ne_zero (pow_ne_zero 2 hd)) (pow_ne_zero 2 ha)
  have hcalc : 2 * gpFn t ^ 2 - gf t * (gpp_t / zp) = -(4 * d ^ 3 / (e * a ^ 2)) := by
    change 2 * (2 * d ^ 2 / a ^ 2) ^ 2 -
      (C / a) * (4 * d * (a ^ 2 + 2 * e * d) / a ^ 3 / (C * e / d ^ 2)) =
      -(4 * d ^ 3 / (e * a ^ 2))
    field_simp [hC, he, ha, hd]
    ring
  have hden_ne : 2 * gpFn t ^ 2 - gf t * (gpp_t / zp) ≠ 0 := by
    rw [hcalc]
    exact neg_ne_zero.mpr (div_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 3 hd))
      (mul_ne_zero he (pow_ne_zero 2 ha)))
  rw [metaHalleyStep_fixed_iff _ _ _ _ hgp_ne hden_ne, hcalc]
  change (C * t / d - C / a) * -(4 * d ^ 3 / (e * a ^ 2)) = 2 * (C / a) * (2 * d ^ 2 / a ^ 2)
  have hta : t * a - d = -e := by linarith [hd_eq]
  field_simp [hC, he, ha, hd]
  linear_combination -(4 * C * d ^ 2) * hta

/-- **Theorem 1.2(2b) (Exact Closed-Form `erf` Negative-Slope Solution of Meta-Halley):**
    For any `F : ℝ → ℝ` with `F'(τ) = 2 e^{-τ^2}` (i.e. `√π erf(τ)`), the real
    negative-slope curve `z(τ) = -C τ / (e^{-τ^2} - τ(κ - F τ))`, `g(τ) = C / (κ - F τ)`
    satisfies `g'(z) = -2 D(τ)^2 / A(τ)^2` and `ℋ[g](z) = g(z)` identically! -/
theorem metaHalley_parametric_erf_fixed (F : ℝ → ℝ) (C κ τ : ℝ)
    (hF : HasDerivAt F (2 * Real.exp (-(τ ^ 2))) τ)
    (hC : C ≠ 0) (hA : κ - F τ ≠ 0)
    (hD : Real.exp (-(τ ^ 2)) - τ * (κ - F τ) ≠ 0) :
    let A : ℝ → ℝ := fun u ↦ κ - F u
    let D : ℝ → ℝ := fun u ↦ Real.exp (-(u ^ 2)) - u * A u
    let zf : ℝ → ℝ := fun u ↦ -(C * u) / D u
    let gf : ℝ → ℝ := fun u ↦ C / A u
    let gpFn : ℝ → ℝ := fun u ↦ -(2 * D u ^ 2 / A u ^ 2)
    let zp : ℝ := -(C * Real.exp (-(τ ^ 2))) / D τ ^ 2
    let gp_t : ℝ := 2 * C * Real.exp (-(τ ^ 2)) / A τ ^ 2
    let gpp_t : ℝ := 4 * D τ * (A τ ^ 2 - 2 * Real.exp (-(τ ^ 2)) * D τ) / A τ ^ 3
    HasDerivAt zf zp τ ∧
    HasDerivAt gf gp_t τ ∧
    gp_t / zp = gpFn τ ∧
    HasDerivAt gpFn gpp_t τ ∧
    metaHalleyStep (zf τ) (gf τ) (gpFn τ) (gpp_t / zp) = gf τ := by
  intro A D zf gf gpFn zp gp_t gpp_t
  have hexp : Real.exp (-(τ ^ 2)) ≠ 0 := Real.exp_ne_zero _
  have hAd : HasDerivAt A (-(2 * Real.exp (-(τ ^ 2)))) τ := by
    simpa using hF.const_sub κ
  have hDd : HasDerivAt D (-(A τ)) τ := by
    have hnsq : HasDerivAt (fun u : ℝ ↦ -(u ^ 2)) (-(2 * τ)) τ := by
      simpa using (hasDerivAt_pow 2 τ).fun_neg
    have he2 : HasDerivAt (fun u : ℝ ↦ Real.exp (-(u ^ 2)))
        (Real.exp (-(τ ^ 2)) * (-(2 * τ))) τ := hnsq.exp
    have huA : HasDerivAt (fun u : ℝ ↦ u * A u)
        (1 * A τ + τ * (-(2 * Real.exp (-(τ ^ 2))))) τ :=
      (hasDerivAt_id τ).fun_mul hAd
    exact (he2.fun_sub huA).congr_deriv (by ring)
  have hzd : HasDerivAt zf zp τ := by
    have hnum : HasDerivAt (fun u : ℝ ↦ -(C * u)) (-C) τ := by
      simpa using ((hasDerivAt_id τ).const_mul C).fun_neg
    refine (hnum.fun_div hDd hD).congr_deriv ?_
    dsimp only [zp, D]
    field_simp [hD]
    ring
  have hgd : HasDerivAt gf gp_t τ := by
    refine ((hasDerivAt_const τ C).fun_div hAd hA).congr_deriv ?_
    dsimp only [gp_t]
    field_simp [hA]
    ring
  have hgp_eq : gp_t / zp = gpFn τ := by
    dsimp only [gp_t, zp, gpFn]
    field_simp [hC, hexp, hA, hD]
  have hgpp_d : HasDerivAt gpFn gpp_t τ := by
    have hnum : HasDerivAt (fun u : ℝ ↦ 2 * D u ^ 2) (2 * (2 * D τ ^ 1 * (-(A τ)))) τ :=
      (hDd.fun_pow 2).const_mul 2
    have hden : HasDerivAt (fun u : ℝ ↦ A u ^ 2)
        (2 * A τ ^ 1 * (-(2 * Real.exp (-(τ ^ 2))))) τ := hAd.fun_pow 2
    refine (hnum.fun_div hden (pow_ne_zero 2 hA)).fun_neg.congr_deriv ?_
    dsimp only [gpp_t]
    field_simp [hA]
    ring
  refine ⟨hzd, hgd, hgp_eq, hgpp_d, ?_⟩
  set a := A τ
  set d := D τ
  set e := Real.exp (-(τ ^ 2))
  have ha : a ≠ 0 := hA
  have hd : d ≠ 0 := hD
  have he : e ≠ 0 := hexp
  have hd_eq : d = e - τ * a := rfl
  have hgp_ne : gpFn τ ≠ 0 := by
    dsimp only [gpFn]
    exact neg_ne_zero.mpr (div_ne_zero (mul_ne_zero two_ne_zero (pow_ne_zero 2 hd))
      (pow_ne_zero 2 ha))
  have hcalc : 2 * gpFn τ ^ 2 - gf τ * (gpp_t / zp) = 4 * d ^ 3 / (e * a ^ 2) := by
    change 2 * (-(2 * d ^ 2 / a ^ 2)) ^ 2 -
      (C / a) * (4 * d * (a ^ 2 - 2 * e * d) / a ^ 3 / (-(C * e) / d ^ 2)) =
      4 * d ^ 3 / (e * a ^ 2)
    field_simp [hC, he, ha, hd]
    ring
  have hden_ne : 2 * gpFn τ ^ 2 - gf τ * (gpp_t / zp) ≠ 0 := by
    rw [hcalc]
    exact div_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 3 hd))
      (mul_ne_zero he (pow_ne_zero 2 ha))
  rw [metaHalleyStep_fixed_iff _ _ _ _ hgp_ne hden_ne, hcalc]
  change (-(C * τ) / d - C / a) * (4 * d ^ 3 / (e * a ^ 2)) =
    2 * (C / a) * -(2 * d ^ 2 / a ^ 2)
  have hta : -(τ * a) - d = -e := by linarith [hd_eq]
  field_simp [hC, he, ha, hd]
  linear_combination 4 * C * d ^ 2 * hta

/-- **Theorem 1.2(2c) (Exact Conserved First Integral `I(z, g, g') ≡ κ`, `dI/dt = 0`):**
    Along the closed-form Meta-Halley parametric curve `(z(t), g(t))`, the exact first
    integral `I(t) = E(t) + z(t) e^{t^2} / (t (g(t) - z(t)))` equals `κ` identically
    and satisfies `HasDerivAt I 0 t`. -/
theorem metaHalley_first_integral_conserved (E : ℝ → ℝ) (C κ t : ℝ)
    (hE : HasDerivAt E (2 * Real.exp (t ^ 2)) t)
    (hC : C ≠ 0) (ht : t ≠ 0) (hA : κ - E t ≠ 0)
    (hD : Real.exp (t ^ 2) + t * (κ - E t) ≠ 0) :
    let A : ℝ → ℝ := fun u ↦ κ - E u
    let D : ℝ → ℝ := fun u ↦ Real.exp (u ^ 2) + u * A u
    let zf : ℝ → ℝ := fun u ↦ C * u / D u
    let gf : ℝ → ℝ := fun u ↦ C / A u
    let I : ℝ → ℝ := fun u ↦ E u + zf u * Real.exp (u ^ 2) / (u * (gf u - zf u))
    I t = κ ∧ HasDerivAt I 0 t := by
  intro A D zf gf I
  set a := A t
  set d := D t
  set e := Real.exp (t ^ 2)
  have ha : a ≠ 0 := hA
  have hd : d ≠ 0 := hD
  have he : e ≠ 0 := Real.exp_ne_zero _
  have hd_eq : d = e + t * a := rfl
  have hgz : gf t - zf t = C * e / (a * d) := by
    change C / a - C * t / d = C * e / (a * d)
    have : d - t * a = e := by linarith [hd_eq]
    field_simp [ha, hd]
    linear_combination C * this
  have hgz_ne : gf t - zf t ≠ 0 := by
    rw [hgz]
    exact div_ne_zero (mul_ne_zero hC he) (mul_ne_zero ha hd)
  have hval : I t = κ := by
    change E t + (C * t / d) * e / (t * (gf t - zf t)) = κ
    rw [hgz]
    have ha_eq : a = κ - E t := rfl
    field_simp [hC, ht, he, ha, hd]
    linarith [ha_eq]
  refine ⟨hval, ?_⟩
  have hAd : HasDerivAt A (-(2 * Real.exp (t ^ 2))) t := by
    simpa using hE.const_sub κ
  have hDd : HasDerivAt D (A t) t := by
    have hsq : HasDerivAt (fun u : ℝ ↦ u ^ 2) (2 * t) t := by
      simpa using (hasDerivAt_pow 2 t)
    have he2 : HasDerivAt (fun u : ℝ ↦ Real.exp (u ^ 2)) (Real.exp (t ^ 2) * (2 * t)) t :=
      hsq.exp
    have huA : HasDerivAt (fun u : ℝ ↦ u * A u) (1 * A t + t * (-(2 * Real.exp (t ^ 2)))) t :=
      (hasDerivAt_id t).fun_mul hAd
    exact (he2.fun_add huA).congr_deriv (by ring)
  have hzd : HasDerivAt zf (C * e / d ^ 2) t := by
    have hnum : HasDerivAt (fun u : ℝ ↦ C * u) C t := by
      simpa using (hasDerivAt_id t).const_mul C
    refine (hnum.fun_div hDd hd).congr_deriv ?_
    change (C * d - C * t * a) / d ^ 2 = C * e / d ^ 2
    have : d - t * a = e := by linarith [hd_eq]
    field_simp [hd]
    linear_combination C * this
  have hgd : HasDerivAt gf (2 * C * e / a ^ 2) t := by
    refine ((hasDerivAt_const t C).fun_div hAd ha).congr_deriv ?_
    change (0 * a - C * -(2 * e)) / a ^ 2 = 2 * C * e / a ^ 2
    field_simp [ha]
    ring
  have he2 : HasDerivAt (fun u : ℝ ↦ Real.exp (u ^ 2)) (e * (2 * t)) t :=
    (by simpa using (hasDerivAt_pow 2 t) : HasDerivAt (fun u : ℝ ↦ u ^ 2) (2 * t) t).exp
  have hnum : HasDerivAt (fun u ↦ zf u * Real.exp (u ^ 2))
      (C * e / d ^ 2 * e + zf t * (e * (2 * t))) t := hzd.fun_mul he2
  have hden : HasDerivAt (fun u ↦ u * (gf u - zf u))
      (1 * (gf t - zf t) + t * (2 * C * e / a ^ 2 - C * e / d ^ 2)) t :=
    (hasDerivAt_id t).fun_mul (hgd.fun_sub hzd)
  refine (hE.fun_add (hnum.fun_div hden (mul_ne_zero ht hgz_ne))).congr_deriv ?_
  rw [hgz]
  change 2 * e + ((C * e / d ^ 2 * e + C * t / d * (e * (2 * t))) * (t * (C * e / (a * d))) -
    C * t / d * e * (1 * (C * e / (a * d)) + t * (2 * C * e / a ^ 2 - C * e / d ^ 2))) /
    (t * (C * e / (a * d))) ^ 2 = 0
  field_simp [hC, ht, he, ha, hd]
  linear_combination (2 * C ^ 2 * e ^ 2 * t ^ 2 * a + 2 * C ^ 2 * e ^ 2 * t * d -
    2 * C ^ 2 * e ^ 2 * t ^ 2 * a) * (hd_eq)

end MetaHalleyClosedForm

/-! ### I.3 Iterated Meta-Newton Orbits & Exact Fréchet Spectrum `D𝒩|_{g_c}` -/

section IteratedOrbitsAndFrechet

/-- **Theorem 1.3(1a) (1-Step Monomial Collapse):**
    `𝒩[z^α](z) = ((α - 1)/α) z` for all `α ≠ 0, z > 0`. -/
theorem metaNewton_monomial_collapse (α z : ℝ) (hα : α ≠ 0) (hz : 0 < z) :
    metaNewton (fun x : ℝ ↦ x ^ α) z = ((α - 1) / α) * z := by
  unfold metaNewton
  have hd : HasDerivAt (fun x : ℝ ↦ x ^ α) (α * z ^ (α - 1)) z :=
    Real.hasDerivAt_rpow_const (Or.inl (ne_of_gt hz))
  rw [hd.deriv]
  have hpow : z ^ α = z ^ (α - 1) * z := by
    rw [← Real.rpow_add_one (ne_of_gt hz)]; ring_nf
  have hpne : z ^ (α - 1) ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos hz _)
  dsimp only
  rw [hpow]
  field_simp [hα, hpne]

/-- Second step on any homogeneous linear function `c * z` (`c ≠ 0`) collapses to `0`. -/
theorem metaNewton_linear_collapse (c z : ℝ) (hc : c ≠ 0) :
    metaNewton (fun x ↦ c * x) z = 0 := by
  unfold metaNewton
  have hd : HasDerivAt (fun x ↦ c * x) c z := by
    simpa using (hasDerivAt_id z).const_mul c
  rw [hd.deriv]
  field_simp [hc]
  ring

/-- **Theorem 1.3(1b) (1-Step Exponential Collapse):**
    `𝒩[e^{α z}](z) = z - 1/α` (and one more step maps `z - 1/α` to the constant `1/α`). -/
theorem metaNewton_exp_collapse (α z : ℝ) (hα : α ≠ 0) :
    metaNewton (fun x ↦ Real.exp (α * x)) z = z - 1 / α ∧
      metaNewton (fun x ↦ x - 1 / α) z = 1 / α := by
  constructor
  · unfold metaNewton
    have hd : HasDerivAt (fun x ↦ Real.exp (α * x)) (Real.exp (α * z) * α) z :=
      (Real.hasDerivAt_exp (α * z)).comp z (by simpa using (hasDerivAt_id z).const_mul α)
    rw [hd.deriv]
    have hexp : Real.exp (α * z) ≠ 0 := Real.exp_ne_zero _
    field_simp [hexp, hα]
  · unfold metaNewton
    have hd : HasDerivAt (fun x ↦ x - 1 / α) 1 z := by
      simpa using (hasDerivAt_id z).sub_const (1 / α)
    rw [hd.deriv]
    ring

/-- **Theorem 1.3(2a) (Exact All-`d` Rational Orbit of `z^d - 1`, Step 1):**
    `f₀(z) = z^d - 1 ↦ f₁(z) = ((d - 1) z^d + 1) / (d z^{d-1})`. -/
theorem metaNewton_zd_sub_one_step1 (d : ℕ) (hd : 2 ≤ d) (z : ℝ) (hz : z ≠ 0) :
    metaNewton (fun x ↦ x ^ d - 1) z =
      (((d : ℝ) - 1) * z ^ d + 1) / ((d : ℝ) * z ^ (d - 1)) := by
  unfold metaNewton
  have hder : HasDerivAt (fun x : ℝ ↦ x ^ d - 1) ((d : ℝ) * z ^ (d - 1)) z := by
    simpa using (hasDerivAt_pow d z).sub_const 1
  rw [hder.deriv]
  have hdne : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hzp : z ^ (d - 1) ≠ 0 := pow_ne_zero (d - 1) hz
  have hpow : z ^ (d - 1) * z = z ^ d := by
    rw [← pow_succ, Nat.sub_add_cancel (by omega)]
  field_simp [hdne, hzp]
  linear_combination (d : ℝ) * hpow

/-- **Theorem 1.3(2b) (Exact All-`d` Rational Orbit of `z^d - 1`, Step 2 — Pole Cascade!):**
    `f₁(z) = ((d - 1) z^d + 1) / (d z^{d-1}) ↦ f₂(z) = -d z / ((d - 1) (z^d - 1))`,
    turning EVERY `d`-th root of unity into a simple pole! -/
theorem metaNewton_zd_sub_one_step2 (d : ℕ) (hd : 2 ≤ d) (z : ℝ)
    (hz : z ≠ 0) (hzd : z ^ d - 1 ≠ 0) :
    let f1 : ℝ → ℝ := fun x ↦ (((d : ℝ) - 1) * x ^ d + 1) / ((d : ℝ) * x ^ (d - 1))
    metaNewton f1 z = -((d : ℝ) * z) / (((d : ℝ) - 1) * (z ^ d - 1)) := by
  intro f1
  have hdne : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd1ne : (d : ℝ) - 1 ≠ 0 := by
    have : (2 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
    linarith
  have hzp : z ^ (d - 1) ≠ 0 := pow_ne_zero (d - 1) hz
  have hpow : z ^ (d - 1) * z = z ^ d := by
    rw [← pow_succ, Nat.sub_add_cancel (by omega)]
  have hpow2 : z ^ (d - 2) * z = z ^ (d - 1) := by
    rw [← pow_succ, show d - 2 + 1 = d - 1 by omega]
  have hnum : HasDerivAt (fun x : ℝ ↦ ((d : ℝ) - 1) * x ^ d + 1)
      (((d : ℝ) - 1) * ((d : ℝ) * z ^ (d - 1))) z := by
    simpa using ((hasDerivAt_pow d z).const_mul ((d : ℝ) - 1)).add_const 1
  have hden : HasDerivAt (fun x : ℝ ↦ (d : ℝ) * x ^ (d - 1))
      ((d : ℝ) * (((d - 1 : ℕ) : ℝ) * z ^ (d - 1 - 1))) z :=
    (hasDerivAt_pow (d - 1) z).const_mul (d : ℝ)
  have hcast : ((d - 1 : ℕ) : ℝ) = (d : ℝ) - 1 := by
    rw [Nat.cast_sub (by omega : 1 ≤ d), Nat.cast_one]
  have hsub2 : d - 1 - 1 = d - 2 := by omega
  have hf1d : HasDerivAt f1 ((((d : ℝ) - 1) * (z ^ d - 1)) / ((d : ℝ) * z ^ d)) z := by
    refine (hnum.fun_div hden (mul_ne_zero hdne hzp)).congr_deriv ?_
    rw [hcast, hsub2]
    have hzd_ne : z ^ d ≠ 0 := pow_ne_zero d hz
    have hpow_key : z ^ d * z ^ (d - 2) = (z ^ (d - 1)) ^ 2 := by
      calc z ^ d * z ^ (d - 2) = (z ^ (d - 1) * z) * z ^ (d - 2) := by rw [← hpow]
      _ = z ^ (d - 1) * (z ^ (d - 2) * z) := by ring
      _ = (z ^ (d - 1)) ^ 2 := by rw [hpow2]; ring
    field_simp [hdne, hzp, hzd_ne]
    linear_combination -(((d : ℝ) - 1) * z ^ d + 1) * hpow_key
  unfold metaNewton
  rw [hf1d.deriv]
  dsimp only [f1]
  have hzd_ne : z ^ d ≠ 0 := pow_ne_zero d hz
  field_simp [hdne, hd1ne, hzp, hzd, hzd_ne]
  linear_combination ((d : ℝ) - 1) * (z ^ d - 1) * hpow + (d : ℝ) * hpow

/-- **Theorem 1.3(2c) (Exact All-`d` Rational Orbit of `z^d - 1`, Step 3):**
    `f₂(z) = -d z / ((d - 1)(z^d - 1)) ↦ f₃(z) = d z^{d+1} / ((d - 1) z^d + 1)`. -/
theorem metaNewton_zd_sub_one_step3 (d : ℕ) (hd : 2 ≤ d) (z : ℝ)
    (hzd : z ^ d - 1 ≠ 0) (hden3 : ((d : ℝ) - 1) * z ^ d + 1 ≠ 0) :
    let f2 : ℝ → ℝ := fun x ↦ -((d : ℝ) * x) / (((d : ℝ) - 1) * (x ^ d - 1))
    metaNewton f2 z = (d : ℝ) * z ^ (d + 1) / (((d : ℝ) - 1) * z ^ d + 1) := by
  intro f2
  have hdne : (d : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd1ne : (d : ℝ) - 1 ≠ 0 := by
    have : (2 : ℝ) ≤ (d : ℝ) := by exact_mod_cast hd
    linarith
  have hpow : z ^ (d - 1) * z = z ^ d := by
    rw [← pow_succ, Nat.sub_add_cancel (by omega)]
  have hnum : HasDerivAt (fun x : ℝ ↦ -((d : ℝ) * x)) (-(d : ℝ)) z := by
    simpa using ((hasDerivAt_id z).const_mul (d : ℝ)).fun_neg
  have hden : HasDerivAt (fun x : ℝ ↦ ((d : ℝ) - 1) * (x ^ d - 1))
      (((d : ℝ) - 1) * ((d : ℝ) * z ^ (d - 1))) z :=
    ((hasDerivAt_pow d z).sub_const 1).const_mul ((d : ℝ) - 1)
  have hf2d : HasDerivAt f2
      (((d : ℝ) * (((d : ℝ) - 1) * z ^ d + 1)) /
        (((d : ℝ) - 1) * (z ^ d - 1) ^ 2)) z := by
    refine (hnum.fun_div hden (mul_ne_zero hd1ne hzd)).congr_deriv ?_
    field_simp [hd1ne, hzd]
    linear_combination (d : ℝ) * hpow
  unfold metaNewton
  rw [hf2d.deriv]
  dsimp only [f2]
  field_simp [hdne, hd1ne, hzd, hden3]
  rw [pow_succ]
  ring

/-- **Theorem 1.3(3a) (Exact Fréchet Derivative of Meta-Newton):**
    Linearizing `ε ↦ z - (g + ε h) / (g' + ε h')` at `ε = 0` yields
    `D𝒩|_{g}[h] = (g h' - g' h) / (g')^2`. -/
theorem metaNewton_frechet_formula (z g gp h hp : ℝ) (hgp : gp ≠ 0) :
    HasDerivAt (fun ε : ℝ ↦ z - (g + ε * h) / (gp + ε * hp))
      ((g * hp - gp * h) / gp ^ 2) 0 := by
  have h1 : HasDerivAt (fun ε : ℝ ↦ g + ε * h) h 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const h).const_add g
  have h2 : HasDerivAt (fun ε : ℝ ↦ gp + ε * hp) hp 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).mul_const hp).const_add gp
  refine (h1.fun_div h2 (by simpa using hgp)).const_sub z |>.congr_deriv ?_
  field_simp [hgp]
  ring

/-- **Theorem 1.3(3b) (Exact Fréchet Collapse at Lambert-`W` Fixed Point `g_c`):**
    At `g_c(z) = -e^w / c`, `g_c' = -(1+w)⁻¹`, and `h(z) = H(w(z))` with
    `w' = c / (e^w (1+w))`, the Fréchet derivative collapses identically to
    `D𝒩|_{g_c}[H(w)] = (1 + w) (H(w) - H'(w))`. -/
theorem metaNewton_frechet_lambertW_collapse (c w H Hp : ℝ)
    (hc : c ≠ 0) (h1w : 1 + w ≠ 0) :
    let gc := -(Real.exp w / c)
    let gcp := -(1 / (1 + w))
    let wp := c / (Real.exp w * (1 + w))
    (gc * (Hp * wp) - gcp * H) / gcp ^ 2 = (1 + w) * (H - Hp) := by
  intro gc gcp wp
  dsimp only [gc, gcp, wp]
  have hexp : Real.exp w ≠ 0 := Real.exp_ne_zero w
  field_simp [hc, h1w, hexp]
  ring

/-- **Theorem 1.3(3c) (Exact Analytic Eigenfunctions `H_λ(w) = e^w (1 + w)^{-λ}`):**
    For EVERY `λ ∈ ℝ` and `1 + w > 0`, `H_λ(w) = e^w (1 + w)^{-λ}` is an exact
    eigenfunction of `D𝒩|_{g_c}` with eigenvalue `λ`! -/
theorem metaNewton_frechet_eigenfunction (lam w : ℝ) (h1w : 0 < 1 + w) :
    let H : ℝ → ℝ := fun u ↦ Real.exp u * (1 + u) ^ (-lam)
    let Hp : ℝ := Real.exp w * (1 + w) ^ (-lam) * (1 - lam / (1 + w))
    HasDerivAt H Hp w ∧ (1 + w) * (H w - Hp) = lam * H w := by
  intro H Hp
  have h1wne : 1 + w ≠ 0 := ne_of_gt h1w
  have hpow : HasDerivAt (fun u : ℝ ↦ (1 + u) ^ (-lam))
      ((-lam) * (1 + w) ^ (-lam - 1) * 1) w := by
    have hlin : HasDerivAt (fun u : ℝ ↦ 1 + u) 1 w := by
      simpa using (hasDerivAt_id w).const_add (1 : ℝ)
    exact (Real.hasDerivAt_rpow_const (Or.inl h1wne)).comp w hlin
  have hmul : HasDerivAt H
      (Real.exp w * (1 + w) ^ (-lam) + Real.exp w * ((-lam) * (1 + w) ^ (-lam - 1) * 1)) w :=
    (Real.hasDerivAt_exp w).mul hpow
  have hpow_rel : (1 + w) ^ (-lam - 1) = (1 + w) ^ (-lam) / (1 + w) := by
    rw [Real.rpow_sub h1w, Real.rpow_one]
  have hHd : HasDerivAt H Hp w := by
    convert hmul using 1
    dsimp only [Hp]
    rw [hpow_rel]
    field_simp [h1wne]
    ring
  refine ⟨hHd, ?_⟩
  dsimp only [H, Hp]
  field_simp [h1wne]
  ring

/-- **Theorem 1.3(3d) (Unbounded Upper-Triangular Spectrum `{-k}` on `e^w ℝ[w]`):**
    For every `k : ℕ`, `P_k(w) = e^w w^k` satisfies
    `(1 + w)(P_k(w) - P_k'(w)) = -k (e^w w^k) - k (e^w w^{k-1})`, establishing
    discrete eigenvalues `0, -1, -2, ...` and linear instability of `{g_c}`! -/
theorem metaNewton_frechet_poly_envelope (k : ℕ) (w : ℝ) :
    let P : ℝ → ℝ := fun u ↦ Real.exp u * u ^ k
    let Pp : ℝ := Real.exp w * w ^ k + Real.exp w * ((k : ℝ) * w ^ (k - 1))
    HasDerivAt P Pp w ∧
    (1 + w) * (P w - Pp) =
      -((k : ℝ) * (Real.exp w * w ^ k)) - (k : ℝ) * (Real.exp w * w ^ (k - 1)) := by
  intro P Pp
  have hPd : HasDerivAt P Pp w := (Real.hasDerivAt_exp w).mul (hasDerivAt_pow k w)
  refine ⟨hPd, ?_⟩
  dsimp only [P, Pp]
  cases k with
  | zero => simp
  | succ m =>
    simp only [Nat.add_sub_cancel, pow_succ]
    ring

/-- Exact kernel `λ = 0` (`H_0 = e^w`, codomain scale symmetry) and tangent `λ = 1`
    (`H_1 = e^w / (1 + w)`, fixed-point manifold tangent `∂g_c/∂c`). -/
theorem metaNewton_frechet_kernel_and_tangent (w : ℝ) (h1w : 1 + w ≠ 0) :
    let H0 : ℝ → ℝ := fun u ↦ Real.exp u
    let H1 : ℝ → ℝ := fun u ↦ Real.exp u / (1 + u)
    let H1p : ℝ := Real.exp w * w / (1 + w) ^ 2
    HasDerivAt H0 (Real.exp w) w ∧ (1 + w) * (H0 w - Real.exp w) = 0 ∧
    HasDerivAt H1 H1p w ∧ (1 + w) * (H1 w - H1p) = H1 w := by
  intro H0 H1 H1p
  have hlin : HasDerivAt (fun u : ℝ ↦ 1 + u) 1 w := by
    simpa using (hasDerivAt_id w).const_add (1 : ℝ)
  have hH1d : HasDerivAt H1 H1p w := by
    refine ((Real.hasDerivAt_exp w).fun_div hlin h1w).congr_deriv ?_
    dsimp only [H1p]; field_simp [h1w]; ring
  refine ⟨Real.hasDerivAt_exp w, by dsimp only [H0]; ring, hH1d, ?_⟩
  dsimp only [H1, H1p]
  field_simp [h1w]
  ring

end IteratedOrbitsAndFrechet

/-! ### I.4 Halley's Method = `s = -2` Möbius/Einstein Law & Exact Order-4
    Schwarzian Curvature Error Law -/

section HalleySchwarzianErrorLaw

/-- Halley `s = -2` Möbius / curved Einstein step `T_q(u) = u / (1 - q u)`. -/
def halleyStep {K : Type*} [Field K] (u q : K) : K :=
  u / (1 - q * u)

/-- Halley's root-finding iteration `H_f(z) = z - T_{f''/(2 f')}(f / f')`. -/
def halleyMap {K : Type*} [Field K] (z f0 f1 f2 : K) : K :=
  z - halleyStep (f0 / f1) (f2 / (2 * f1))

/-- Exact 3-jet Schwarzian derivative `{f, z} = f'''/f' - (3/2)(f''/f')^2`. -/
def schwarzian3 {K : Type*} [Field K] (f1 f2 f3 : K) : K :=
  f3 / f1 - (3 / 2 : K) * (f2 / f1) ^ 2

/-- Derivative of the Schwarzian:
    `{f, z}' = f''''/f' - 4 f'' f'''/(f')^2 + 3 (f'')^3 / (f')^3`. -/
def schwarzianDeriv3 {K : Type*} [Field K] (f1 f2 f3 f4 : K) : K :=
  f4 / f1 - 4 * f2 * f3 / f1 ^ 2 + 3 * f2 ^ 3 / f1 ^ 3

/-- **Theorem 2.1(1a) (1-Parameter Parabolic `PSL_2` Subgroup Law for Halley Step):**
    `T_{q₁}(T_{q₂}(u)) = T_{q₁ + q₂}(u)` identically. -/
theorem halleyStep_parabolic_group {K : Type*} [Field K] (u q1 q2 : K)
    (h1 : 1 - q2 * u ≠ 0) (_h2 : 1 - (q1 + q2) * u ≠ 0) :
    halleyStep (halleyStep u q2) q1 = halleyStep u (q1 + q2) := by
  unfold halleyStep
  have hden : 1 - q1 * (u / (1 - q2 * u)) = (1 - (q1 + q2) * u) / (1 - q2 * u) := by
    rw [eq_div_iff h1]
    have hmul : q1 * (u / (1 - q2 * u)) * (1 - q2 * u) = q1 * u := by
      rw [mul_assoc, div_mul_cancel₀ u h1]
    linear_combination -hmul
  rw [hden, div_div_div_cancel_right₀ h1]

/-- **Theorem 2.1(1b) (Halley = Newton on `(-1/2)`-Density `f / √f'`):**
    `H_f(z) = N_{f / √f'}(z)` identically for every `f'(z) > 0`. -/
theorem halley_eq_newton_half_density (f fp : ℝ → ℝ) (z f1 f2 : ℝ)
    (hf : HasDerivAt f f1 z) (hfp : HasDerivAt fp f2 z)
    (hf1 : 0 < f1) (hfp_eq : fp z = f1) :
    let g : ℝ → ℝ := fun x ↦ f x / Real.sqrt (fp x)
    let gp : ℝ := (2 * f1 ^ 2 - f z * f2) / (2 * f1 * Real.sqrt f1)
    HasDerivAt g gp z ∧ z - g z / gp = halleyMap z (f z) f1 f2 := by
  intro g gp
  have hf1ne : f1 ≠ 0 := ne_of_gt hf1
  have hsq : Real.sqrt f1 ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hf1)
  have hsq2 : Real.sqrt f1 ^ 2 = f1 := Real.sq_sqrt (le_of_lt hf1)
  have hrt : HasDerivAt (fun x ↦ Real.sqrt (fp x)) (f2 / (2 * Real.sqrt f1)) z := by
    have h1 := (hasDerivAt_sqrt_pos (by rw [hfp_eq]; exact hf1)).comp z hfp
    rw [hfp_eq] at h1
    exact h1.congr_deriv (by ring)
  have hgd : HasDerivAt g gp z := by
    have hdiv := hf.fun_div hrt (by rw [hfp_eq]; exact hsq)
    rw [hfp_eq] at hdiv
    refine hdiv.congr_deriv ?_
    dsimp only [gp]
    field_simp [hsq, hf1ne]
    rw [hsq2]
    ring
  refine ⟨hgd, ?_⟩
  dsimp only [g, gp]
  rw [hfp_eq]
  unfold halleyMap halleyStep
  by_cases hden : 2 * f1 ^ 2 - f z * f2 = 0
  · have h1 : 1 - f2 / (2 * f1) * (f z / f1) = 0 := by
      field_simp [hf1ne]; linarith
    rw [hden, h1]; simp
  · have h1 : 1 - f2 / (2 * f1) * (f z / f1) = (2 * f1 ^ 2 - f z * f2) / (2 * f1 ^ 2) := by
      field_simp [hf1ne]
    rw [h1]
    set D := 2 * f1 ^ 2 - f z * f2
    have hD : D ≠ 0 := hden
    field_simp [hf1ne, hsq, hD]

/-- **Theorem 2.1(1c) (Halley = Exact Root of the Osculating Padé `[1/1]` Möbius Map):**
    `w = H_f(z)` is the exact zero of `M_z(w) = f(z) + f'(z)(w - z) / (1 - q (w - z))`. -/
theorem halley_eq_pade11_mobius_root {K : Type*} [Field K] [CharZero K]
    (z f0 f1 f2 : K) (hf1 : f1 ≠ 0) (hden : 2 * f1 ^ 2 - f0 * f2 ≠ 0) :
    let q := f2 / (2 * f1)
    let w := halleyMap z f0 f1 f2
    f0 + f1 * (w - z) / (1 - q * (w - z)) = 0 := by
  intro q w
  dsimp only [q, w, halleyMap, halleyStep]
  set D := 2 * f1 ^ 2 - f0 * f2
  have hD : D ≠ 0 := hden
  have hD_eq : D = 2 * f1 ^ 2 - f0 * f2 := rfl
  have h1 : 1 - f2 / (2 * f1) * (f0 / f1) = D / (2 * f1 ^ 2) := by
    rw [hD_eq]; field_simp [hf1]
  have hwz : z - f0 / f1 / (1 - f2 / (2 * f1) * (f0 / f1)) - z = -(2 * f0 * f1 / D) := by
    rw [h1]; field_simp [hf1, hD]; ring
  rw [hwz]
  have h2 : 1 - f2 / (2 * f1) * -(2 * f0 * f1 / D) = 2 * f1 ^ 2 / D := by
    field_simp [hf1, hD]
    linear_combination hD_eq
  rw [h2]
  field_simp [hf1, hD]
  ring

/-- **Theorem 2.1(1d) (1-Step `PSL_2` Exactness of Halley's Method):**
    For EVERY Möbius transformation `M(z) = (a z + b) / (c z + d)` with `a ≠ 0`,
    `a d - b c ≠ 0`, `c z + d ≠ 0`, Halley recovers the exact root `-b / a` in 1 step! -/
theorem halley_mobius_one_step_exact {K : Type*} [Field K] [CharZero K]
    (a b c d z : K) (ha : a ≠ 0) (hdet : a * d - b * c ≠ 0) (hu : c * z + d ≠ 0) :
    let u := c * z + d
    let Δ := a * d - b * c
    halleyMap z ((a * z + b) / u) (Δ / u ^ 2) (-(2 * c * Δ) / u ^ 3) = -(b / a) := by
  intro u Δ
  set U := c * z + d
  set D := a * d - b * c
  have hU : U ≠ 0 := hu
  have hD : D ≠ 0 := hdet
  have hU_eq : U = c * z + d := rfl
  have hD_eq : D = a * d - b * c := rfl
  change halleyMap z ((a * z + b) / U) (D / U ^ 2) (-(2 * c * D) / U ^ 3) = -(b / a)
  unfold halleyMap halleyStep
  have hq : -(2 * c * D) / U ^ 3 / (2 * (D / U ^ 2)) = -(c / U) := by
    field_simp [hD, hU]
  have hstep : (a * z + b) / U / (D / U ^ 2) = (a * z + b) * U / D := by
    field_simp [hD, hU]
  rw [hq, hstep]
  have hden : 1 - -(c / U) * ((a * z + b) * U / D) = a * U / D := by
    field_simp [hD, hU]
    linear_combination hD_eq - a * hU_eq
  rw [hden]
  field_simp [ha, hD, hU]
  ring

/-- Exact analytic derivative of the Schwarzian `{f, z}' = schwarzianDeriv3`. -/
theorem schwarzian_deriv_formula (f1 f2 f3 : ℝ → ℝ) (z d1 d2 d3 d4 : ℝ)
    (h1 : HasDerivAt f1 d2 z) (h2 : HasDerivAt f2 d3 z) (h3 : HasDerivAt f3 d4 z)
    (heq1 : f1 z = d1) (heq2 : f2 z = d2) (heq3 : f3 z = d3) (hd1 : d1 ≠ 0) :
    HasDerivAt (fun x ↦ schwarzian3 (f1 x) (f2 x) (f3 x))
      (schwarzianDeriv3 d1 d2 d3 d4) z := by
  unfold schwarzian3 schwarzianDeriv3
  have hq3 : HasDerivAt (fun x ↦ f3 x / f1 x) ((d4 * d1 - d3 * d2) / d1 ^ 2) z := by
    have := h3.fun_div h1 (by rw [heq1]; exact hd1)
    rwa [heq1, heq3] at this
  have hq2 : HasDerivAt (fun x ↦ f2 x / f1 x) ((d3 * d1 - d2 * d2) / d1 ^ 2) z := by
    have := h2.fun_div h1 (by rw [heq1]; exact hd1)
    rwa [heq1, heq2] at this
  have hsq : HasDerivAt (fun x ↦ (3 / 2 : ℝ) * (f2 x / f1 x) ^ 2)
      ((3 / 2 : ℝ) * (2 * (d2 / d1) ^ 1 * ((d3 * d1 - d2 * d2) / d1 ^ 2))) z := by
    have := (hq2.fun_pow 2).const_mul (3 / 2 : ℝ)
    rwa [heq1, heq2] at this
  refine (hq3.fun_sub hsq).congr_deriv ?_
  field_simp [hd1]
  ring

/-- Helper: `halleyMap (r + h) f f1 f2 - r = (2 h f1^2 - h f f2 - 2 f f1) / (2 f1^2 - f f2)`. -/
theorem halleyMap_sub_root_eq_div {K : Type*} [Field K] [CharZero K]
    (r h f f1 f2 : K) (hf1 : f1 ≠ 0) (hden : 2 * f1 ^ 2 - f * f2 ≠ 0) :
    halleyMap (r + h) f f1 f2 - r =
      (2 * h * f1 ^ 2 - h * f * f2 - 2 * f * f1) / (2 * f1 ^ 2 - f * f2) := by
  unfold halleyMap halleyStep
  set D := 2 * f1 ^ 2 - f * f2
  have hD : D ≠ 0 := hden
  have hD_eq : D = 2 * f1 ^ 2 - f * f2 := rfl
  have h1 : 1 - f2 / (2 * f1) * (f / f1) = D / (2 * f1 ^ 2) := by
    rw [hD_eq]; field_simp [hf1]
  rw [h1]
  have hq : f / f1 / (D / (2 * f1 ^ 2)) = 2 * f * f1 / D := by
    field_simp [hf1, hD]
  rw [hq]
  field_simp [hD]
  linear_combination h * hD_eq

private lemma coeff_mul_range {K : Type*} [Semiring K] (p q : Polynomial K) (n : ℕ) :
    (p * q).coeff n = ∑ i ∈ Finset.range (n + 1), p.coeff i * q.coeff (n - i) := by
  rw [Polynomial.coeff_mul,
    Finset.Nat.sum_antidiagonal_eq_sum_range_succ (fun i j ↦ p.coeff i * q.coeff j) n]

/-- **Theorem 2.1(2a) (Exact Order-4 Schwarzian Curvature Error Law — All Polynomials):**
    For EVERY polynomial `P : Polynomial K` (arbitrary degree!) with a simple root at `0`
    (`P.coeff 0 = 0`, `c₁ = P.coeff 1 ≠ 0`), let `S₀ = {P, 0}` and `S₀' = {P, 0}'`. Then
    `X ^ 5` divides
    `(2 X (P')² - X P P'' - 2 P P') - (-(1/6) S₀ X³ - (1/8) S₀' X⁴)(2 (P')² - P P'')`,
    proving `H_P(h) = -(1/6) {P, 0} h³ - (1/8) {P, 0}' h⁴ + O(h⁵)` with **exact vanishing**
    of the `(P''/P') {P, 0}` cross-term! -/
theorem halley_order4_schwarzian_error_law {K : Type*} [Field K] [CharZero K]
    (P : Polynomial K) (h0 : P.coeff 0 = 0) (h1 : P.coeff 1 ≠ 0) :
    let P1 := P.derivative
    let P2 := P1.derivative
    let c1 := P.coeff 1
    let c2 := P.coeff 2
    let c3 := P.coeff 3
    let c4 := P.coeff 4
    let S0 := schwarzian3 c1 (2 * c2) (6 * c3)
    let S0p := schwarzianDeriv3 c1 (2 * c2) (6 * c3) (24 * c4)
    let num := 2 * X * P1 ^ 2 - X * P * P2 - 2 * P * P1
    let den := 2 * P1 ^ 2 - P * P2
    X ^ 5 ∣ num - (C (-(1 / 6 : K) * S0) * X ^ 3 + C (-(1 / 8 : K) * S0p) * X ^ 4) * den := by
  intro P1 P2 c1 c2 c3 c4 S0 S0p num den
  rw [Polynomial.X_pow_dvd_iff]
  intro d hd
  have hP1 : ∀ k, P1.coeff k = (k + 1 : K) * P.coeff (k + 1) := by
    intro k; simp [P1, Polynomial.coeff_derivative]; ring
  have hP2 : ∀ k, P2.coeff k = (k + 1 : K) * (k + 2 : K) * P.coeff (k + 2) := by
    intro k; simp [P2, P1, Polynomial.coeff_derivative]; ring
  have hd_cases : d = 0 ∨ d = 1 ∨ d = 2 ∨ d = 3 ∨ d = 4 := by omega
  rcases hd_cases with rfl | rfl | rfl | rfl | rfl
  · simp [num, den, coeff_mul_range, Finset.sum_range_succ, h0]
  · simp [num, den, coeff_mul_range, Finset.sum_range_succ, h0, hP1, hP2, sq]
    ring
  · simp [num, den, coeff_mul_range, Finset.sum_range_succ, Polynomial.coeff_X, h0, hP1, hP2, sq]
    ring
  · simp only [num, den, S0, S0p, schwarzian3, schwarzianDeriv3, c1, c2, c3, c4, sq,
      Polynomial.coeff_sub, Polynomial.coeff_add, coeff_mul_range,
      Polynomial.coeff_X_pow, Polynomial.coeff_X,
      Finset.sum_range_succ, Finset.range_zero,
      Finset.sum_empty, h0, hP1, hP2]
    norm_num
    field_simp [h1]
    ring
  · simp only [num, den, S0, S0p, schwarzian3, schwarzianDeriv3, c1, c2, c3, c4, sq,
      Polynomial.coeff_sub, Polynomial.coeff_add, coeff_mul_range,
      Polynomial.coeff_X_pow, Polynomial.coeff_X,
      Finset.sum_range_succ, Finset.range_zero,
      Finset.sum_empty, h0, hP1, hP2]
    norm_num
    field_simp [h1]
    ring

/-- **Theorem 2.1(2b) (4th-Order Acceleration iff `{P, 0} = 0`):**
    Halley's error is `O(h^4)` (`X^4 ∣ num`) if and only if `{P, 0} = 0`. -/
theorem halley_fourth_order_iff_schwarzian_zero {K : Type*} [Field K] [CharZero K]
    (P : Polynomial K) (h0 : P.coeff 0 = 0) (h1 : P.coeff 1 ≠ 0) :
    let P1 := P.derivative
    let P2 := P1.derivative
    let num := 2 * X * P1 ^ 2 - X * P * P2 - 2 * P * P1
    (X ^ 4 ∣ num) ↔ schwarzian3 (P.coeff 1) (2 * P.coeff 2) (6 * P.coeff 3) = 0 := by
  intro P1 P2 num
  have hP1 : ∀ k, P1.coeff k = (k + 1 : K) * P.coeff (k + 1) := by
    intro k; simp [P1, Polynomial.coeff_derivative]; ring
  have hP2 : ∀ k, P2.coeff k = (k + 1 : K) * (k + 2 : K) * P.coeff (k + 2) := by
    intro k; simp [P2, P1, Polynomial.coeff_derivative]; ring
  rw [Polynomial.X_pow_dvd_iff]
  constructor
  · intro h
    have h3 := h 3 (by omega)
    simp only [num, sq, Polynomial.coeff_sub, coeff_mul_range, Polynomial.coeff_X,
      Finset.sum_range_succ, Finset.range_zero, Finset.sum_empty, h0, hP1, hP2] at h3
    norm_num at h3
    unfold schwarzian3
    field_simp [h1]
    linear_combination -3 * h3
  · intro hS d hd
    have hd_cases : d = 0 ∨ d = 1 ∨ d = 2 ∨ d = 3 := by omega
    rcases hd_cases with rfl | rfl | rfl | rfl
    · simp [num, coeff_mul_range, Finset.sum_range_succ, h0]
    · simp [num, coeff_mul_range, Finset.sum_range_succ, h0, hP1, hP2, sq]; ring
    · simp [num, coeff_mul_range, Finset.sum_range_succ, Polynomial.coeff_X, h0, hP1, hP2, sq]
      ring
    · simp only [num, sq, Polynomial.coeff_sub, coeff_mul_range, Polynomial.coeff_X,
        Finset.sum_range_succ, Finset.range_zero, Finset.sum_empty, h0, hP1, hP2]
      norm_num
      unfold schwarzian3 at hS
      have hS' : 6 * P.coeff 3 * P.coeff 1 - 6 * P.coeff 2 ^ 2 = 0 := by
        have hmul : (6 * P.coeff 3 / P.coeff 1 - (3 / 2 : K) * (2 * P.coeff 2 / P.coeff 1) ^ 2) *
            P.coeff 1 ^ 2 = 0 := by rw [hS]; ring
        field_simp [h1] at hmul
        linear_combination hmul
      linear_combination -(1 / 3 : K) * hS'

/-- **Theorem 2.1(2c) (5th-Order Acceleration iff `{P, 0} = {P, 0}' = 0`):**
    Halley's error is `O(h^5)` (`X^5 ∣ num`) if and only if `{P, 0} = 0 ∧ {P, 0}' = 0`. -/
theorem halley_fifth_order_iff_schwarzian_and_deriv_zero {K : Type*} [Field K] [CharZero K]
    (P : Polynomial K) (h0 : P.coeff 0 = 0) (h1 : P.coeff 1 ≠ 0) :
    let P1 := P.derivative
    let P2 := P1.derivative
    let num := 2 * X * P1 ^ 2 - X * P * P2 - 2 * P * P1
    (X ^ 5 ∣ num) ↔
      schwarzian3 (P.coeff 1) (2 * P.coeff 2) (6 * P.coeff 3) = 0 ∧
      schwarzianDeriv3 (P.coeff 1) (2 * P.coeff 2) (6 * P.coeff 3) (24 * P.coeff 4) = 0 := by
  intro P1 P2 num
  have hlaw := halley_order4_schwarzian_error_law P h0 h1
  set S0 := schwarzian3 (P.coeff 1) (2 * P.coeff 2) (6 * P.coeff 3)
  set S0p := schwarzianDeriv3 (P.coeff 1) (2 * P.coeff 2) (6 * P.coeff 3) (24 * P.coeff 4)
  set den := 2 * P1 ^ 2 - P * P2
  have hden0 : den.coeff 0 = 2 * P.coeff 1 ^ 2 := by
    simp [den, P1, coeff_mul_range, h0, Polynomial.coeff_derivative, sq]
  constructor
  · intro h5
    have h4 : X ^ 4 ∣ num := dvd_trans (pow_dvd_pow X (by omega)) h5
    have hS0 : S0 = 0 := (halley_fourth_order_iff_schwarzian_zero P h0 h1).mp h4
    refine ⟨hS0, ?_⟩
    have hdiff : X ^ 5 ∣
        (C (-(1 / 6 : K) * S0) * X ^ 3 + C (-(1 / 8 : K) * S0p) * X ^ 4) * den := by
      have hsub := dvd_sub h5 hlaw
      convert hsub using 1
      ring
    rw [hS0] at hdiff
    simp only [mul_zero, map_zero, zero_mul, zero_add] at hdiff
    have hc4 := (Polynomial.X_pow_dvd_iff.mp hdiff) 4 (by omega)
    have hcalc : (C (-(1 / 8 : K) * S0p) * X ^ 4 * den).coeff 4 =
        -(1 / 8 : K) * S0p * (2 * P.coeff 1 ^ 2) := by
      rw [mul_assoc, Polynomial.coeff_C_mul, Polynomial.coeff_X_pow_mul',
        ite_eq_left_iff.mpr (fun h ↦ absurd (le_refl 4) h), Nat.sub_self, hden0]
    rw [hcalc] at hc4
    have hne : -(1 / 4 : K) * P.coeff 1 ^ 2 ≠ 0 :=
      mul_ne_zero (by norm_num) (pow_ne_zero 2 h1)
    have hmul : (-(1 / 4 : K) * P.coeff 1 ^ 2) * S0p = 0 := by linear_combination hc4
    exact (mul_eq_zero.mp hmul).resolve_left hne
  · rintro ⟨hS0, hS0p⟩
    have hlaw' : X ^ 5 ∣ num -
        (C (-(1 / 6 : K) * S0) * X ^ 3 + C (-(1 / 8 : K) * S0p) * X ^ 4) * den := hlaw
    rw [hS0, hS0p] at hlaw'
    simpa using hlaw'

/-- **Theorem 2.1(3) (Paper 28 `s = -2` Relativistic Chart `Φ_{-2,q}` Halley Expansion):**
    For `Φ_{-2,q}(z) = z + (1/6) K_q z³ + (3/40) K_q² z⁵ + O(z⁷)` (normalized so `Φ'(0)=1`),
    `H_{Φ_{-2,q}}(z) = -(1/6) K_q z³ - (17/60) K_q² z⁵ + O(z⁷)` identically! -/
theorem halley_phi_s_neg2_curvature_law {K : Type*} [Field K] [CharZero K] (Kq z : K) :
    let f := z + (Kq / 6) * z ^ 3 + (3 * Kq ^ 2 / 40) * z ^ 5
    let f1 := 1 + (Kq / 2) * z ^ 2 + (3 * Kq ^ 2 / 8) * z ^ 4
    let f2 := Kq * z + (3 * Kq ^ 2 / 2) * z ^ 3
    let num := 2 * z * f1 ^ 2 - z * f * f2 - 2 * f * f1
    let den := 2 * f1 ^ 2 - f * f2
    num - (-(1 / 6 : K) * Kq * z ^ 3 - (17 / 60 : K) * Kq ^ 2 * z ^ 5) * den =
      z ^ 7 * ((203 / 360 : K) * Kq ^ 3 + (5 / 18 : K) * Kq ^ 4 * z ^ 2 +
        (713 / 4800 : K) * Kq ^ 5 * z ^ 4 + (153 / 3200 : K) * Kq ^ 6 * z ^ 6) := by
  intro f f1 f2 num den
  dsimp only [num, den, f, f1, f2]
  ring

/-- **Theorem 2.2(2) (Householder `H_2 = N_f` and `H_3 = H_f`):**
    Algebraic identity showing Householder's order-2 and order-3 rational iterations
    `z + (m - 1) (1/f)^{(m-2)} / (1/f)^{(m-1)}` equal Newton and Halley identically. -/
theorem householder_order2_and_order3 {K : Type*} [Field K] [CharZero K]
    (z f f1 f2 : K) (_hf : f ≠ 0) (hf1 : f1 ≠ 0) (hden : 2 * f1 ^ 2 - f * f2 ≠ 0) :
    let g0 := f⁻¹
    let g1 := -f1 / f ^ 2
    let g2 := (2 * f1 ^ 2 - f * f2) / f ^ 3
    z + g0 / g1 = metaNewtonStep z f f1 ∧
    z + 2 * g1 / g2 = halleyMap z f f1 f2 := by
  intro g0 g1 g2
  constructor
  · dsimp only [g0, g1, metaNewtonStep]
    field_simp [_hf, hf1]
    ring
  · dsimp only [g1, g2, halleyMap, halleyStep]
    have h1 : 1 - f2 / (2 * f1) * (f / f1) = (2 * f1 ^ 2 - f * f2) / (2 * f1 ^ 2) := by
      field_simp [hf1]
    rw [h1]
    field_simp [_hf, hf1, hden]
    ring

end HalleySchwarzianErrorLaw

/-! ### I.5 Universal Commutative-Algebra `f'/f` Jacobian Collapse vs.
    Sharp Quaternionic `[NULL]` Wall & Slice-Regular Rescue -/

section CommutativeAlgebraJacobianCollapse

/-- **Theorem 3.1(a) (Universal Monomial Linear Term in ANY Commutative Ring):**
    For EVERY commutative ring `A`, EVERY `n : ℕ`, and ALL `x, h ∈ A`,
    `(x + h)^n = x^n + n x^{n-1} h + h^2 * Q` (hence `D(x^n)_x(h) = ρ(n x^{n-1}) h`!). -/
theorem commRing_pow_linear_term {A : Type*} [CommRing A] (n : ℕ) (x h : A) :
    ∃ Q : A, (x + h) ^ n = x ^ n + (n : A) * x ^ (n - 1) * h + h ^ 2 * Q := by
  induction n with
  | zero => exact ⟨0, by simp⟩
  | succ m ih =>
    rcases ih with ⟨Q, hQ⟩
    cases m with
    | zero => exact ⟨0, by simp⟩
    | succ k =>
      refine ⟨(x + h) * Q + (k + 1 : A) * x ^ k, ?_⟩
      calc (x + h) ^ (k + 1 + 1) = (x + h) * (x + h) ^ (k + 1) := by rw [pow_succ']
      _ = (x + h) * (x ^ (k + 1) + ((k + 1 : ℕ) : A) * x ^ k * h + h ^ 2 * Q) := by
          rw [hQ]; simp
      _ = x ^ (k + 1 + 1) + ((k + 1 + 1 : ℕ) : A) * x ^ (k + 1) * h +
            h ^ 2 * ((x + h) * Q + (k + 1 : A) * x ^ k) := by
          push_cast; rw [pow_succ']; ring

/-- **Theorem 3.1(b) (Universal Polynomial `f'/f` Jacobian Collapse over ANY Commutative Ring):**
    For EVERY commutative ring `A` and EVERY polynomial `f : Polynomial A`,
    `f(x + h) = f(x) + f'(x) * h + h^2 * Q`, collapsing the Fréchet derivative identically
    to left multiplication `Df_x(h) = f'(x) * h = ρ(f'(x)) h`! -/
theorem commRing_poly_linear_term {A : Type*} [CommRing A] (f : Polynomial A) (x h : A) :
    ∃ Q : A, f.eval (x + h) = f.eval x + f.derivative.eval x * h + h ^ 2 * Q := by
  induction f using Polynomial.induction_on' with
  | add p q ihp ihq =>
    rcases ihp with ⟨Qp, hQp⟩
    rcases ihq with ⟨Qq, hQq⟩
    refine ⟨Qp + Qq, ?_⟩
    simp only [Polynomial.eval_add, Polynomial.derivative_add, hQp, hQq]
    ring
  | monomial n a =>
    rcases commRing_pow_linear_term n x h with ⟨Q, hQ⟩
    refine ⟨a * Q, ?_⟩
    simp only [Polynomial.eval_monomial, Polynomial.derivative_monomial, hQ]
    cases n with
    | zero => simp; ring
    | succ m =>
      simp only [Nat.add_sub_cancel]
      push_cast
      ring

/-- Regular matrix representation collapse: if `ρ : A →+* M_d(R)` is a ring homomorphism
    and `u * f'(x) = 1`, then `ρ(u) * ρ(f'(x)) = 1`, so `J_F⁻¹ F = ρ(f'⁻¹) F`. -/
theorem commAlg_regular_rep_newton_collapse {A R : Type*} [CommRing A] [CommRing R]
    {d : ℕ} (ρ : A →+* Matrix (Fin d) (Fin d) R) (f : Polynomial A) (x u : A)
    (hu : u * f.derivative.eval x = 1) :
    ρ u * ρ (f.derivative.eval x) = 1 ∧
      ρ u * ρ (f.eval x) = ρ (u * f.eval x) := by
  constructor
  · rw [← map_mul, hu, map_one]
  · rw [← map_mul]

/-- 2D Eisenstein algebra `R[ω]/(ω^2 + ω + 1)`: pair `(a, b)` represents `a + b ω`. -/
def eisenMul {R : Type*} [CommRing R] (u v : R × R) : R × R :=
  (u.1 * v.1 - u.2 * v.2, u.1 * v.2 + u.2 * v.1 - u.2 * v.2)

/-- 2×2 regular matrix representation `ρ(a + b ω)` on 2D Eisenstein `R[ω]`. -/
def eisenRegMat {R : Type*} [CommRing R] (u : R × R) : Matrix (Fin 2) (Fin 2) R :=
  !![u.1, -u.2; u.2, u.1 - u.2]

/-- Explicit 2D Eisenstein Jacobian Collapse: for `f(z) = z^2` and `f(z) = z^3` on
    `R[ω]/(ω^2 + ω + 1)`, the exact 2×2 Jacobian equals `ρ(f'(z))` with `det = N(f'(z))`. -/
theorem eisenstein_jacobian_collapse {R : Type*} [CommRing R] (a b : R) :
    let sq := eisenMul (a, b) (a, b)
    let j2 : Matrix (Fin 2) (Fin 2) R := !![2 * a, -(2 * b); 2 * b, 2 * a - 2 * b]
    let j3 : Matrix (Fin 2) (Fin 2) R :=
      !![3 * (a ^ 2 - b ^ 2), -3 * (2 * a * b - b ^ 2);
         3 * (2 * a * b - b ^ 2), 3 * (a ^ 2 - b ^ 2) - 3 * (2 * a * b - b ^ 2)]
    j2 = eisenRegMat (2 * a, 2 * b) ∧
    j3 = eisenRegMat (3 * sq.1, 3 * sq.2) ∧
    j2.det = 4 * (a ^ 2 - a * b + b ^ 2) := by
  intro sq j2 j3
  refine ⟨?_, ?_, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> simp [j2, eisenRegMat]
  · ext i j; fin_cases i <;> fin_cases j <;> simp [j3, sq, eisenMul, eisenRegMat] <;> ring
  · simp [j2, Matrix.det_fin_two]; ring

/-- Exact `ℤ/3ℤ` rotational equivariance of Newton's map on `z^3 - 1` over `R[ω]`:
    multiplying by `ω = (0, 1)` commutes with `f(z) = z^3 - 1` and its Newton map! -/
theorem eisenstein_Z3_newton_equivariance {R : Type*} [CommRing R] (a b : R) :
    let ω : R × R := (0, 1)
    let z : R × R := (a, b)
    let wz := eisenMul ω z
    let z3 := eisenMul (eisenMul z z) z
    let wz3 := eisenMul (eisenMul wz wz) wz
    wz3 = z3 ∧ eisenMul ω (eisenMul z z) = eisenMul (eisenMul wz wz) (eisenMul ω ω) := by
  intro ω z wz z3 wz3
  constructor
  · ext <;> simp [wz3, z3, wz, ω, z, eisenMul] <;> ring
  · ext <;> simp [wz, ω, z, eisenMul] <;> ring

/-- 3D Klein Cubic `K_7 = R[η] / (η^3 + η^2 - 2η - 1)`: `(a, b, c) ↦ a + b η + c η^2`. -/
def kleinMul {R : Type*} [CommRing R] (u v : R × R × R) : R × R × R :=
  let (a0, a1, a2) := u
  let (b0, b1, b2) := v
  let c3 := a1 * b2 + a2 * b1
  let c4 := a2 * b2
  (a0 * b0 + c3 - c4,
   a0 * b1 + a1 * b0 + 2 * c3 - c4,
   a0 * b2 + a1 * b1 + a2 * b0 - c3 + 3 * c4)

/-- 3×3 regular matrix representation `ρ(u)` on 3D Klein Cubic `K_7`. -/
def kleinRegMat {R : Type*} [CommRing R] (u : R × R × R) : Matrix (Fin 3) (Fin 3) R :=
  let (a0, a1, a2) := u
  !![a0, a2, a1 - a2;
     a1, a0 + 2 * a2, 2 * a1 - a2;
     a2, a1 - a2, a0 - a1 + 3 * a2]

/-- Explicit 3D Klein Cubic `K_7` Jacobian Collapse: `ρ(u)` acts as `kleinMul u`, and
    the exact 3×3 Jacobian of `x ↦ x^2` equals `ρ(2 x)` identically! -/
theorem kleinCubic_jacobian_collapse {R : Type*} [CommRing R] (a0 a1 a2 h0 h1 h2 : R) :
    let x := (a0, a1, a2)
    let h := (h0, h1, h2)
    let x2 := kleinMul x x
    let lin := kleinMul (2 * a0, 2 * a1, 2 * a2) h
    let xh2 := kleinMul (a0 + h0, a1 + h1, a2 + h2) (a0 + h0, a1 + h1, a2 + h2)
    let hh := kleinMul h h
    xh2 = (x2.1 + lin.1 + hh.1, x2.2.1 + lin.2.1 + hh.2.1, x2.2.2 + lin.2.2 + hh.2.2) ∧
    (kleinRegMat (2 * a0, 2 * a1, 2 * a2)).mulVec ![h0, h1, h2] =
      ![lin.1, lin.2.1, lin.2.2] := by
  intro x h x2 lin xh2 hh
  constructor
  · ext <;> simp [xh2, x2, lin, hh, x, h, kleinMul] <;> ring
  · ext i; fin_cases i <;> simp [kleinRegMat, lin, h, kleinMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_three] <;> ring

/-- 4D Penrose Cyclotomic `R[ζ_5] / (ζ_5^4 + ζ_5^3 + ζ_5^2 + ζ_5 + 1)`. -/
def penroseMul {R : Type*} [CommRing R] (u v : Fin 4 → R) : Fin 4 → R :=
  let p4 := u 1 * v 3 + u 2 * v 2 + u 3 * v 1
  ![u 0 * v 0 - p4 + (u 2 * v 3 + u 3 * v 2),
    (u 0 * v 1 + u 1 * v 0) - p4 + u 3 * v 3,
    (u 0 * v 2 + u 1 * v 1 + u 2 * v 0) - p4,
    (u 0 * v 3 + u 1 * v 2 + u 2 * v 1 + u 3 * v 0) - p4]

/-- 4×4 regular matrix representation `ρ(u)` on 4D Penrose `R[ζ_5]`. -/
def penroseRegMat {R : Type*} [CommRing R] (u : Fin 4 → R) : Matrix (Fin 4) (Fin 4) R :=
  !![u 0, -u 3, u 3 - u 2, u 2 - u 1;
     u 1, u 0 - u 3, -u 2, u 3 - u 1;
     u 2, u 1 - u 3, u 0 - u 2, -u 1;
     u 3, u 2 - u 3, u 1 - u 2, u 0 - u 1]

/-- Explicit 4D Penrose `ℚ(ζ_5)` Jacobian Collapse: the exact 4×4 Fréchet Jacobian of
    `x ↦ x^2` equals `penroseRegMat (2 x)` identically! -/
theorem penrose_jacobian_collapse {R : Type*} [CommRing R] (a h : Fin 4 → R) :
    let x2 := penroseMul a a
    let twoA : Fin 4 → R := fun i ↦ 2 * a i
    let lin := penroseMul twoA h
    let xh2 := penroseMul (fun i ↦ a i + h i) (fun i ↦ a i + h i)
    let hh := penroseMul h h
    (∀ i, xh2 i = x2 i + lin i + hh i) ∧
    (penroseRegMat twoA).mulVec h = lin := by
  intro x2 twoA lin xh2 hh
  constructor
  · intro i; fin_cases i <;> simp [xh2, x2, lin, hh, twoA, penroseMul] <;> ring
  · ext i; fin_cases i <;> simp [penroseRegMat, lin, twoA, penroseMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four] <;> ring

/-- Explicit 4D Hamilton Quaternions `ℍ = R ⊕ R i ⊕ R j ⊕ R k`. -/
@[ext]
structure Quat (R : Type*) where
  re : R
  imI : R
  imJ : R
  imK : R
  deriving DecidableEq

/-- Non-commutative Hamilton quaternion multiplication. -/
def quatMul {R : Type*} [CommRing R] (p q : Quat R) : Quat R :=
  ⟨p.re * q.re - p.imI * q.imI - p.imJ * q.imJ - p.imK * q.imK,
   p.re * q.imI + p.imI * q.re + p.imJ * q.imK - p.imK * q.imJ,
   p.re * q.imJ - p.imI * q.imK + p.imJ * q.re + p.imK * q.imI,
   p.re * q.imK + p.imI * q.imJ - p.imJ * q.imI + p.imK * q.re⟩

/-- Quaternion addition. -/
def quatAdd {R : Type*} [CommRing R] (p q : Quat R) : Quat R :=
  ⟨p.re + q.re, p.imI + q.imI, p.imJ + q.imJ, p.imK + q.imK⟩

/-- Quaternion scalar multiplication. -/
def quatSmul {R : Type*} [CommRing R] (c : R) (q : Quat R) : Quat R :=
  ⟨c * q.re, c * q.imI, c * q.imJ, c * q.imK⟩

/-- Quaternion squared norm `|q|^2 = q₀^2 + q₁^2 + q₂^2 + q₃^2`. -/
def quatNormSq {R : Type*} [CommRing R] (q : Quat R) : R :=
  q.re ^ 2 + q.imI ^ 2 + q.imJ ^ 2 + q.imK ^ 2

/-- Exact 4×4 real Jacobian matrix of `f(q) = q^2` on `ℍ` (`Df_q(h) = q h + h q`). -/
def quatSqJac {R : Type*} [CommRing R] (q : Quat R) : Matrix (Fin 4) (Fin 4) R :=
  !![2 * q.re, -(2 * q.imI), -(2 * q.imJ), -(2 * q.imK);
     2 * q.imI, 2 * q.re, 0, 0;
     2 * q.imJ, 0, 2 * q.re, 0;
     2 * q.imK, 0, 0, 2 * q.re]

/-- Naive left-regular matrix `ρ_L(2 q)` on `ℍ` (`h ↦ (2 q) * h`). -/
def quatLeftReg2 {R : Type*} [CommRing R] (q : Quat R) : Matrix (Fin 4) (Fin 4) R :=
  !![2 * q.re, -(2 * q.imI), -(2 * q.imJ), -(2 * q.imK);
     2 * q.imI, 2 * q.re, -(2 * q.imK), 2 * q.imJ;
     2 * q.imJ, 2 * q.imK, 2 * q.re, -(2 * q.imI);
     2 * q.imK, -(2 * q.imJ), 2 * q.imI, 2 * q.re]

/-- **Theorem 3.2(1a) (Exact Symmetrized Jordan Derivative `Df_q(h) = q h + h q` on `ℍ`):**
    Expanding `(q + t h)^2 = q^2 + t (q h + h q) + t^2 h^2` identifies the exact Fréchet
    derivative `Df_q(h) = q h + h q` and matches `quatSqJac q`. -/
theorem quat_sq_frechet_jordan {R : Type*} [CommRing R] (q h : Quat R) (t : R) :
    let qth := quatAdd q (quatSmul t h)
    let df := quatAdd (quatMul q h) (quatMul h q)
    quatMul qth qth =
      quatAdd (quatAdd (quatMul q q) (quatSmul t df)) (quatSmul (t ^ 2) (quatMul h h)) ∧
    (quatSqJac q).mulVec ![h.re, h.imI, h.imJ, h.imK] = ![df.re, df.imI, df.imJ, df.imK] := by
  intro qth df
  constructor
  · ext <;> simp [qth, df, quatAdd, quatMul, quatSmul] <;> ring
  · ext i; fin_cases i <;> simp [quatSqJac, df, quatAdd, quatMul, Matrix.mulVec, dotProduct,
      Fin.sum_univ_four] <;> ring

/-- **Theorem 3.2(1b) (Sharp Quaternionic `[NULL]` Wall at `q = i, h = j`):**
    `Df_i(j) = i j + j i = 0 ≠ 2 k = 2 i j = ρ_L(2 i)(j)`! -/
theorem quat_null_wall_at_i_j :
    let qi : Quat ℚ := ⟨0, 1, 0, 0⟩
    let qj : Quat ℚ := ⟨0, 0, 1, 0⟩
    let qk : Quat ℚ := ⟨0, 0, 0, 1⟩
    quatAdd (quatMul qi qj) (quatMul qj qi) = ⟨0, 0, 0, 0⟩ ∧
    quatSmul 2 (quatMul qi qj) = quatSmul 2 qk ∧
    quatAdd (quatMul qi qj) (quatMul qj qi) ≠ quatSmul 2 (quatMul qi qj) := by
  refine ⟨?_, ?_, ?_⟩
  · ext <;> norm_num [quatAdd, quatMul]
  · ext <;> norm_num [quatSmul, quatMul]
  · intro h
    have hk := congr_arg Quat.imK h
    norm_num [quatAdd, quatMul, quatSmul] at hk

/-- **Theorem 3.2(1c) (Global Determinant Separation on `ℍ`):**
    `det J_F(q) = 16 (Re q)^2 |q|^2` whereas `det ρ_L(2 q) = 16 |q|^4` identically! -/
theorem quat_det_jacobian_vs_left_reg {R : Type*} [CommRing R] (q : Quat R) :
    (quatSqJac q).det = 16 * q.re ^ 2 * quatNormSq q ∧
    (quatLeftReg2 q).det = 16 * quatNormSq q ^ 2 := by
  constructor
  · rw [Matrix.det_succ_row_zero]
    simp [quatSqJac, quatNormSq, Matrix.det_fin_three, Fin.sum_univ_four, Fin.succAbove]
    ring
  · rw [Matrix.det_succ_row_zero]
    simp [quatLeftReg2, quatNormSq, Matrix.det_fin_three, Fin.sum_univ_four, Fin.succAbove]
    ring

/-- **Theorem 3.2(1d) (Pure-Imaginary Singularity Wall at `q = i`):**
    `det J_F(i) = 0` (singular!) while `det ρ_L(2 i) = 16 ≠ 0` (invertible!). -/
theorem quat_pure_imag_singular_wall :
    let qi : Quat ℚ := ⟨0, 1, 0, 0⟩
    (quatSqJac qi).det = 0 ∧ (quatLeftReg2 qi).det = 16 := by
  intro qi
  have h := quat_det_jacobian_vs_left_reg qi
  norm_num [qi, quatNormSq] at h
  exact h

/-- **Theorem 3.2(2) (Exact Slice-Regular Rescue on Commuting Slices `ℂ_I ⊂ ℍ`):**
    Whenever `q` and `h` commute (`q * h = h * q`, e.g. both lie in any complex slice
    `ℂ_I = ℝ ⊕ ℝ I` with `I^2 = -1`), `Df_q(h) = q h + h q = 2 q h = ρ_L(2 q)(h)`
    identically, restoring scalar Newton collapse on every slice `ℂ_I`! -/
theorem quat_slice_regular_rescue {R : Type*} [CommRing R] (q h : Quat R)
    (hcomm : quatMul q h = quatMul h q) :
    quatAdd (quatMul q h) (quatMul h q) = quatSmul 2 (quatMul q h) := by
  rw [← hcomm]
  ext <;> simp [quatAdd, quatSmul] <;> ring

end CommutativeAlgebraJacobianCollapse

/-! ### I.6 `p`-Adic Hensel–Newton Doubling, `∞`-Multiplier Trichotomy,
    Certified 2-Cycles, & Composite-Base Chimera Witnesses (`R_6`, `R_{10}`) -/

section PadicHenselChimeras

/-- Exact Taylor quadratic remainder for ANY `f : Polynomial ℤ` around any point `x`:
    `f(x + h) = f(x) + f'(x) h + h^2 Q`. -/
theorem int_poly_taylor_quadratic (f : Polynomial ℤ) (x h : ℤ) :
    ∃ Q : ℤ, f.eval (x + h) = f.eval x + f.derivative.eval x * h + h ^ 2 * Q :=
  commRing_poly_linear_term f x h

/-- Exact algebraic Newton-step Taylor identity: for ANY `f : Polynomial ℤ` and any
    root `r` (`f.eval r = 0`), `f'(x) (x - r) - f(x)` is divisible by `(x - r)^2` in `ℤ`,
    giving `f'(x) * (x' - r) = (x - r)^2 * Q` over `ℚ`! -/
theorem hensel_newton_step_exact_identity (f : Polynomial ℤ) (x r : ℤ) (hr : f.eval r = 0) :
    ∃ Q : ℤ, f.derivative.eval x * (x - r) - f.eval x = (x - r) ^ 2 * Q := by
  rcases int_poly_taylor_quadratic f r (x - r) with ⟨Q1, hQ1⟩
  rcases int_poly_taylor_quadratic f.derivative r (x - r) with ⟨Q2, hQ2⟩
  have hrx : r + (x - r) = x := by ring
  rw [hrx, hr, zero_add] at hQ1
  rw [hrx] at hQ2
  refine ⟨f.derivative.derivative.eval r + (x - r) * Q2 - Q1, ?_⟩
  rw [hQ1, hQ2]
  ring

/-- **Theorem 4.1(a) (Unconditional Quadratic Modulus-Doubling Theorem on `ℤ`):**
    For EVERY `f : Polynomial ℤ` and ANY modulus `M : ℤ` (in particular `M = p^k`),
    if `M ∣ f(x)` and `M ∣ (f'(x) * u - 1)`, then `x' := x - f(x) * u` satisfies
    `M ^ 2 ∣ f(x')` — exact quadratic digit-doubling `p^k ↦ p^{2k}`! -/
theorem hensel_newton_modulus_doubling (f : Polynomial ℤ) (M x u : ℤ)
    (hfx : M ∣ f.eval x) (hu : M ∣ f.derivative.eval x * u - 1) :
    M ^ 2 ∣ f.eval (x - f.eval x * u) := by
  rcases int_poly_taylor_quadratic f x (-(f.eval x * u)) with ⟨Q, hQ⟩
  have hsub : x + -(f.eval x * u) = x - f.eval x * u := by ring
  rw [hsub] at hQ
  rw [hQ]
  rcases hfx with ⟨a, ha⟩
  rcases hu with ⟨b, hb⟩
  have h1 : 1 - f.derivative.eval x * u = -(M * b) := by linarith
  refine ⟨-a * b + a ^ 2 * u ^ 2 * Q, ?_⟩
  calc f.eval x + f.derivative.eval x * -(f.eval x * u) + (-(f.eval x * u)) ^ 2 * Q
      = f.eval x * (1 - f.derivative.eval x * u) + (f.eval x) ^ 2 * u ^ 2 * Q := by ring
    _ = (M * a) * (-(M * b)) + (M * a) ^ 2 * u ^ 2 * Q := by rw [ha, h1]
    _ = M ^ 2 * (-a * b + a ^ 2 * u ^ 2 * Q) := by ring

/-- **Theorem 4.1(b) (Exact `p`-Adic Valuation-Doubling Inequality on `ℤ`):**
    For any prime `p`, polynomial `f : Polynomial ℤ` with root `r`, if `p^m ∣ (x - r)`
    and `p^δ ∣ f'(x)` with `f'(x) = p^δ * d` and `2 * m ≥ δ`, then the scaled Newton
    error satisfies `p ^ (2 * m - δ) ∣ (f'(x) * (x - r) - f(x)) / p^δ` — encoding
    `v_p(x_{k+1} - r) ≥ 2 v_p(x_k - r) - v_p(f'(r))`! -/
theorem hensel_newton_padic_valuation_doubling (f : Polynomial ℤ) (p : ℕ) (m δ : ℕ)
    (x r : ℤ) (hr : f.eval r = 0) (hp : (p : ℤ) ≠ 0)
    (hm : (p : ℤ) ^ m ∣ x - r) (hδ : δ ≤ 2 * m) :
    (p : ℤ) ^ (2 * m) ∣ f.derivative.eval x * (x - r) - f.eval x ∧
      ((p : ℤ) ^ δ ∣ f.derivative.eval x * (x - r) - f.eval x →
        (p : ℤ) ^ (2 * m - δ) ∣
          (f.derivative.eval x * (x - r) - f.eval x) / (p : ℤ) ^ δ) := by
  rcases hensel_newton_step_exact_identity f x r hr with ⟨Q, hQ⟩
  rcases hm with ⟨t, ht⟩
  have h2m : (p : ℤ) ^ (2 * m) ∣ f.derivative.eval x * (x - r) - f.eval x := by
    rw [hQ, ht]
    refine ⟨t ^ 2 * Q, ?_⟩
    rw [mul_pow, ← pow_mul, mul_comm m 2]
    ring
  refine ⟨h2m, ?_⟩
  intro _
  rcases h2m with ⟨k, hk⟩
  have hsplit : (p : ℤ) ^ (2 * m) = (p : ℤ) ^ δ * (p : ℤ) ^ (2 * m - δ) := by
    rw [← pow_add, Nat.add_sub_of_le hδ]
  rw [hk, hsplit, mul_assoc]
  have hpδ : (p : ℤ) ^ δ ≠ 0 := pow_ne_zero δ hp
  rw [Int.mul_ediv_cancel_left _ hpδ]
  exact dvd_mul_right _ _

/-- **Theorem 4.2(1a) (Exact `∞`-Multiplier Formula `λ_∞(N_f) = d / (d - 1)`):**
    For any monic degree-`d` polynomial `f(x) = x^d + c_{d-1} x^{d-1} + ...` in inverted
    coordinate `w = 1/x`, the leading coefficient of `1 / N_f(1/w)` is `d / (d - 1)`. -/
theorem newton_infty_multiplier_formula {K : Type*} [Field K] [CharZero K]
    (d : ℕ) (hd : 2 ≤ d) (w : K) (hw : w ≠ 0) :
    let x := w⁻¹
    let fx := x ^ d
    let fpx := (d : K) * x ^ (d - 1)
    (x - fx / fpx)⁻¹ = ((d : K) / ((d : K) - 1)) * w := by
  intro x fx fpx
  have hdne : (d : K) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd1ne : (d : K) - 1 ≠ 0 := by
    intro h0
    have : ((d - 1 : ℕ) : K) = 0 := by rwa [Nat.cast_sub (by omega : 1 ≤ d), Nat.cast_one]
    exact Nat.cast_ne_zero.mpr (by omega : d - 1 ≠ 0) this
  have hxne : x ≠ 0 := inv_ne_zero hw
  have hxp : x ^ (d - 1) ≠ 0 := pow_ne_zero (d - 1) hxne
  have hpow : x ^ d = x ^ (d - 1) * x := by
    rw [← pow_succ, Nat.sub_add_cancel (by omega)]
  have hstep : x - fx / fpx = (((d : K) - 1) / (d : K)) * x := by
    dsimp only [fx, fpx]
    rw [hpow]
    field_simp [hdne, hxp]
  rw [hstep, mul_inv, inv_div]
  simp [x]

/-- **Theorem 4.2(1b) (Exact 3-Way `p`-Adic `∞`-Multiplier Trichotomy on `λ_∞ = d/(d-1)`):**
    Because `gcd(d, d - 1) = 1`, for every prime `p` and `d ≥ 2` exactly one holds:
    - `p ∣ d`: `v_p(d) ≥ 1, v_p(d - 1) = 0` (`∞` is **attracting** on `𝒯_p`!);
    - `p ∣ d - 1`: `v_p(d) = 0, v_p(d - 1) ≥ 1` (`∞` is **repelling**);
    - `p ∤ d ∧ p ∤ d - 1`: `v_p(d) = 0, v_p(d - 1) = 0` (`∞` is **indifferent**). -/
theorem newton_infty_padic_trichotomy (p d : ℕ) (hp : Nat.Prime p) (hd : 2 ≤ d) :
    have : Fact p.Prime := ⟨hp⟩
    (p ∣ d → 1 ≤ padicValNat p d ∧ padicValNat p (d - 1) = 0) ∧
    (p ∣ d - 1 → padicValNat p d = 0 ∧ 1 ≤ padicValNat p (d - 1)) ∧
    (¬ p ∣ d ∧ ¬ p ∣ d - 1 → padicValNat p d = 0 ∧ padicValNat p (d - 1) = 0) := by
  have : Fact p.Prime := ⟨hp⟩
  have hd0 : d ≠ 0 := by omega
  have hd1 : d - 1 ≠ 0 := by omega
  have hcop : ¬ (p ∣ d ∧ p ∣ d - 1) := by
    rintro ⟨h1, h2⟩
    have hsub : p ∣ d - (d - 1) := Nat.dvd_sub h1 h2
    have h1eq : d - (d - 1) = 1 := by omega
    rw [h1eq] at hsub
    exact hp.not_dvd_one hsub
  refine ⟨?_, ?_, ?_⟩
  · intro hpd
    have hnd : ¬ p ∣ d - 1 := fun h ↦ hcop ⟨hpd, h⟩
    exact ⟨one_le_padicValNat_of_dvd hd0 hpd, padicValNat.eq_zero_of_not_dvd hnd⟩
  · intro hpd1
    have hnd : ¬ p ∣ d := fun h ↦ hcop ⟨h, hpd1⟩
    exact ⟨padicValNat.eq_zero_of_not_dvd hnd, one_le_padicValNat_of_dvd hd1 hpd1⟩
  · rintro ⟨h1, h2⟩
    exact ⟨padicValNat.eq_zero_of_not_dvd h1, padicValNat.eq_zero_of_not_dvd h2⟩

/-- Rational Newton map for a cubic `f(x) = x^3 + a x^2 + b x + c`. -/
def cubicNewton (a b c x : ℚ) : ℚ :=
  x - (x ^ 3 + a * x ^ 2 + b * x + c) / (3 * x ^ 2 + 2 * a * x + b)

/-- Rational derivative of the Newton map `N_f'(x) = f(x) f''(x) / f'(x)^2` for a cubic. -/
def cubicNewtonDeriv (a b c x : ℚ) : ℚ :=
  (x ^ 3 + a * x ^ 2 + b * x + c) * (6 * x + 2 * a) / (3 * x ^ 2 + 2 * a * x + b) ^ 2

/-- **Theorem 4.2(2a) (Certified Super-Attracting 2-Cycle `{0 ↔ 1}`, `λ = 0`):**
    For `f(x) = x^3 - 2 x + 2`, `N_f(0) = 1`, `N_f(1) = 0`, and `λ = N_f'(0) N_f'(1) = 0`. -/
theorem newton_two_cycle_superattracting :
    cubicNewton 0 (-2) 2 0 = 1 ∧
    cubicNewton 0 (-2) 2 1 = 0 ∧
    cubicNewtonDeriv 0 (-2) 2 0 * cubicNewtonDeriv 0 (-2) 2 1 = 0 := by
  norm_num [cubicNewton, cubicNewtonDeriv]

/-- **Theorem 4.2(2b) (Certified Multi-Regime 2-Cycle `{-1 ↔ 0}`, `λ = 56/15`):**
    For `f(x) = x^3 - 4 x^2 - 6 x - 6`, `N_f(-1) = 0`, `N_f(0) = -1`, and
    `λ = N_f'(-1) N_f'(0) = 56/15 = (2^3 · 7) / (3 · 5)` (attracting at `p = 2, 7`,
    repelling at `p = 3, 5`, indifferent at all `p ≥ 11`)! -/
theorem newton_two_cycle_multiregime :
    cubicNewton (-4) (-6) (-6) (-1) = 0 ∧
    cubicNewton (-4) (-6) (-6) 0 = -1 ∧
    cubicNewtonDeriv (-4) (-6) (-6) (-1) * cubicNewtonDeriv (-4) (-6) (-6) 0 = 56 / 15 := by
  norm_num [cubicNewton, cubicNewtonDeriv]

/-- **Theorem 4.2(3a) (Certified `R_6 = ℤ_2 × ℤ_3` Chimera 1 — Hensel Basin × 2-Cycle):**
    For `f(x) = x^3 - 2 x + 2` from `x₀ = 2`:
    - In `ℤ_3`: `v_3(f(2)) = 1 > 0 = 2 v_3(f'(2))` (strict quadratic Hensel root basin!);
    - In `ℤ_2`: `2 ≡ 0 (mod 2)` lies in the super-attracting 2-cycle `{0 ↔ 1}` (`λ = 0`)! -/
theorem chimera_R6_cycle_vs_hensel :
    let f : ℤ → ℤ := fun x ↦ x ^ 3 - 2 * x + 2
    let fp : ℤ → ℤ := fun x ↦ 3 * x ^ 2 - 2
    (3 ∣ f 2 ∧ ¬ (9 ∣ f 2) ∧ ¬ (3 ∣ fp 2)) ∧
    (2 ∣ (2 : ℤ) ∧ cubicNewton 0 (-2) 2 0 = 1 ∧ cubicNewton 0 (-2) 2 1 = 0 ∧
      cubicNewton 0 (-2) 2 2 = 7 / 5) := by
  norm_num [cubicNewton]

/-- **Theorem 4.2(3b) (Certified `R_6` Chimera 2 — `ℤ_2` Hensel × `ℚ_3` Pole Escape):**
    For `f(x) = x^3 + 3 x + 4` from `x₀ = 0`:
    - In `ℤ_2`: `4 ∣ f(0)` and `¬ 2 ∣ f'(0)` (strict quadratic Hensel root basin!);
    - In `ℚ_3`: `x₁ = N_f(0) = -4/3`, and for EVERY `x = a / 3^k` (`k ≥ 1, 3 ∤ a`),
      `N_f(x) = (2 a^3 - 4 · 3^{3k}) / (3^{k+1} (a^2 + 3^{2k}))` has numerator
      `≡ 2 a^3 ≠ 0 (mod 3)` and second denominator factor `≡ a^2 ≠ 0 (mod 3)`, proving
      unconditionally `v_3(x_k) = -k → -∞` for ALL `k ≥ 1`! -/
theorem chimera_R6_pole_escape_vs_hensel (k : ℕ) (hk : 1 ≤ k) (a : ℤ) (ha : ¬ (3 ∣ a)) :
    let f : ℤ → ℤ := fun x ↦ x ^ 3 + 3 * x + 4
    let fp : ℤ → ℤ := fun x ↦ 3 * x ^ 2 + 3
    (4 ∣ f 0 ∧ ¬ (2 ∣ fp 0)) ∧
    cubicNewton 0 3 4 0 = -(4 / 3) ∧
    cubicNewton 0 3 4 ((a : ℚ) / 3 ^ k) =
      ((2 * a ^ 3 - 4 * 3 ^ (3 * k) : ℤ) : ℚ) /
        ((3 ^ (k + 1) * (a ^ 2 + 3 ^ (2 * k)) : ℤ) : ℚ) ∧
    ¬ (3 ∣ (2 * a ^ 3 - 4 * 3 ^ (3 * k))) ∧
    ¬ (3 ∣ (a ^ 2 + 3 ^ (2 * k))) := by
  have ha0 : (a : ℚ) ≠ 0 := by
    intro h0
    have : a = 0 := by exact_mod_cast h0
    exact ha (by simp [this])
  have h3k : (3 : ℚ) ^ k ≠ 0 := pow_ne_zero k (by norm_num)
  have hden : (a : ℚ) ^ 2 + 3 ^ (2 * k) ≠ 0 := by
    have hpos : (0 : ℚ) < (3 : ℚ) ^ (2 * k) := pow_pos (by norm_num) (2 * k)
    have hsq : (0 : ℚ) ≤ (a : ℚ) ^ 2 := sq_nonneg _
    linarith
  have hd3 : (3 : ℤ) ∣ 3 ^ (3 * k) := dvd_pow_self 3 (by omega)
  have hd2 : (3 : ℤ) ∣ 3 ^ (2 * k) := dvd_pow_self 3 (by omega)
  refine ⟨by norm_num, by norm_num [cubicNewton], ?_, ?_, ?_⟩
  · unfold cubicNewton
    push_cast
    have h33 : (3 : ℚ) ^ (3 * k) = ((3 : ℚ) ^ k) ^ 3 := by rw [← pow_mul, mul_comm]
    have h32 : (3 : ℚ) ^ (2 * k) = ((3 : ℚ) ^ k) ^ 2 := by rw [← pow_mul, mul_comm]
    have h31 : (3 : ℚ) ^ (k + 1) = (3 : ℚ) ^ k * 3 := by rw [pow_succ]
    rw [h33, h32, h31]
    have hden' : (a : ℚ) ^ 2 + ((3 : ℚ) ^ k) ^ 2 ≠ 0 := by rwa [← h32]
    have hfp : 3 * ((a : ℚ) / 3 ^ k) ^ 2 + 2 * 0 * ((a : ℚ) / 3 ^ k) + 3 =
        3 * ((a : ℚ) ^ 2 + ((3 : ℚ) ^ k) ^ 2) / ((3 : ℚ) ^ k) ^ 2 := by
      field_simp [h3k]; ring
    rw [hfp]
    field_simp [h3k, hden']
    ring
  · intro hdiv
    have h2a3 : (3 : ℤ) ∣ 2 * a ^ 3 := by
      have hmul : (3 : ℤ) ∣ 4 * 3 ^ (3 * k) := dvd_mul_of_dvd_right hd3 4
      have := dvd_add hdiv hmul
      simpa using this
    have hp3 : Prime (3 : ℤ) := Int.prime_three
    rcases hp3.dvd_or_dvd h2a3 with h2 | ha3
    · omega
    · exact ha (hp3.dvd_of_dvd_pow ha3)
  · intro hdiv
    have ha2 : (3 : ℤ) ∣ a ^ 2 := by
      have := dvd_sub hdiv hd2
      simpa using this
    exact ha (Int.prime_three.dvd_of_dvd_pow ha2)

/-- **Theorem 4.2(3c) (Certified `R_{10}` Chimera 3 — `ℤ_5` Hensel × `ℤ_2` Cycle):**
    For `f(x) = x^3 + 4 x^2 - 6 x + 6` from `x₀ = 4`:
    - In `ℤ_5`: `5 ∣ f(4)` (`f(4) = 110`) and `¬ 5 ∣ f'(4)` (`f'(4) = 74`), Hensel basin;
    - In `ℤ_2`: exact 2-cycle `{0 ↔ 1}` with multiplier `λ = 56/15`
      (`v_2(λ) = 3`, attracting). -/
theorem chimera_R10_cycle_vs_hensel :
    let f : ℤ → ℤ := fun x ↦ x ^ 3 + 4 * x ^ 2 - 6 * x + 6
    let fp : ℤ → ℤ := fun x ↦ 3 * x ^ 2 + 8 * x - 6
    (5 ∣ f 4 ∧ ¬ (25 ∣ f 4) ∧ ¬ (5 ∣ fp 4)) ∧
    (cubicNewton 4 (-6) 6 0 = 1 ∧ cubicNewton 4 (-6) 6 1 = 0 ∧
      cubicNewtonDeriv 4 (-6) 6 0 * cubicNewtonDeriv 4 (-6) 6 1 = 56 / 15) := by
  norm_num [cubicNewton, cubicNewtonDeriv]

end PadicHenselChimeras

/-! ==========================================================================
    PART II — Pointwise Taylor-Bundle Collapses, Burgers/Lambert-`W`,
    Moment-to-Operator, Curved `s = -2` Jets Across `∞`, & `p`-Adic Mahler
    (`pointwise_taylor_bundle_collapse_5d.md`)
    ========================================================================== -/

/-! ### II.1 State-Dependent Collapses, Faà di Bruno Jet Pushforward (`k = 1..4`),
    Pointwise-vs.-Lie Rigidity, Inviscid Burgers / Lambert-`W`, & Eigen-Collapses -/

section StateDependentBurgers

/-- **Theorem II.1.1(a) (Faà di Bruno Jet Pushforward, Order 1):**
    `d/da [f(a + g(a))] = f'(a + g(a)) (1 + g'(a))`. -/
theorem faa_di_bruno_order1 (f g : ℝ → ℝ) (a f1 g1 : ℝ)
    (hf : HasDerivAt f f1 (a + g a)) (hg : HasDerivAt g g1 a) :
    HasDerivAt (fun x ↦ f (x + g x)) (f1 * (1 + g1)) a :=
  hf.comp a ((hasDerivAt_id a).fun_add hg)

/-- **Theorem II.1.1(b) (Faà di Bruno Jet Pushforward, Order 2):**
    `d²/da² [f(a + g(a))] = f''(ψ) (1 + g')² + f'(ψ) g''` (`ψ(a) = a + g(a)`). -/
theorem faa_di_bruno_order2 (f1f g g1f : ℝ → ℝ) (a f1 f2 g1 g2 : ℝ)
    (hf1 : HasDerivAt f1f f2 (a + g a)) (hf1_eq : f1f (a + g a) = f1)
    (hg : HasDerivAt g g1 a) (hg1 : HasDerivAt g1f g2 a) (hg1_eq : g1f a = g1) :
    HasDerivAt (fun x ↦ f1f (x + g x) * (1 + g1f x))
      (f2 * (1 + g1) ^ 2 + f1 * g2) a := by
  have hψ : HasDerivAt (fun x ↦ x + g x) (1 + g1) a := (hasDerivAt_id a).fun_add hg
  have hA : HasDerivAt (fun x ↦ f1f (x + g x)) (f2 * (1 + g1)) a := hf1.comp a hψ
  have hB : HasDerivAt (fun x ↦ 1 + g1f x) g2 a := by simpa using hg1.const_add 1
  refine (hA.fun_mul hB).congr_deriv ?_
  rw [hf1_eq, hg1_eq]; ring

/-- **Theorem II.1.1(c) (Faà di Bruno Jet Pushforward, Order 3):**
    `d³/da³ [f(a + g(a))] = f'''(ψ)(1 + g')³ + 3 f''(ψ)(1 + g') g'' + f'(ψ) g'''`. -/
theorem faa_di_bruno_order3 (f1f f2f g g1f g2f : ℝ → ℝ) (a f1 f2 f3 g1 g2 g3 : ℝ)
    (hf1 : HasDerivAt f1f f2 (a + g a)) (hf1_eq : f1f (a + g a) = f1)
    (hf2 : HasDerivAt f2f f3 (a + g a)) (hf2_eq : f2f (a + g a) = f2)
    (hg : HasDerivAt g g1 a)
    (hg1 : HasDerivAt g1f g2 a) (hg1_eq : g1f a = g1)
    (hg2 : HasDerivAt g2f g3 a) (hg2_eq : g2f a = g2) :
    HasDerivAt (fun x ↦ f2f (x + g x) * (1 + g1f x) ^ 2 + f1f (x + g x) * g2f x)
      (f3 * (1 + g1) ^ 3 + 3 * f2 * (1 + g1) * g2 + f1 * g3) a := by
  have hψ : HasDerivAt (fun x ↦ x + g x) (1 + g1) a := (hasDerivAt_id a).fun_add hg
  have h1 : HasDerivAt (fun x ↦ f1f (x + g x)) (f2 * (1 + g1)) a := hf1.comp a hψ
  have h2 : HasDerivAt (fun x ↦ f2f (x + g x)) (f3 * (1 + g1)) a := hf2.comp a hψ
  have hB : HasDerivAt (fun x ↦ 1 + g1f x) g2 a := by simpa using hg1.const_add 1
  have hB2 := hB.fun_pow 2
  refine ((h2.fun_mul hB2).fun_add (h1.fun_mul hg2)).congr_deriv ?_
  rw [hf1_eq, hf2_eq, hg1_eq, hg2_eq]; ring

/-- **Theorem II.1.1(d) (Faà di Bruno Jet Pushforward, Order 4):**
    Exact partial Bell polynomial expansion
    `f''''(ψ)(1+g')⁴ + 6 f'''(ψ)(1+g')² g'' + f''(ψ)(4(1+g') g''' + 3(g'')²)`
    `+ f'(ψ) g''''`. -/
theorem faa_di_bruno_order4 (f1f f2f f3f g g1f g2f g3f : ℝ → ℝ)
    (a f1 f2 f3 f4 g1 g2 g3 g4 : ℝ)
    (hf1 : HasDerivAt f1f f2 (a + g a)) (hf1_eq : f1f (a + g a) = f1)
    (hf2 : HasDerivAt f2f f3 (a + g a)) (hf2_eq : f2f (a + g a) = f2)
    (hf3 : HasDerivAt f3f f4 (a + g a)) (hf3_eq : f3f (a + g a) = f3)
    (hg : HasDerivAt g g1 a)
    (hg1 : HasDerivAt g1f g2 a) (hg1_eq : g1f a = g1)
    (hg2 : HasDerivAt g2f g3 a) (hg2_eq : g2f a = g2)
    (hg3 : HasDerivAt g3f g4 a) (hg3_eq : g3f a = g3) :
    HasDerivAt
      (fun x ↦ f3f (x + g x) * (1 + g1f x) ^ 3 +
        3 * f2f (x + g x) * (1 + g1f x) * g2f x + f1f (x + g x) * g3f x)
      (f4 * (1 + g1) ^ 4 + 6 * f3 * (1 + g1) ^ 2 * g2 +
        f2 * (4 * (1 + g1) * g3 + 3 * g2 ^ 2) + f1 * g4) a := by
  have hψ : HasDerivAt (fun x ↦ x + g x) (1 + g1) a := (hasDerivAt_id a).fun_add hg
  have h1 : HasDerivAt (fun x ↦ f1f (x + g x)) (f2 * (1 + g1)) a := hf1.comp a hψ
  have h2 : HasDerivAt (fun x ↦ f2f (x + g x)) (f3 * (1 + g1)) a := hf2.comp a hψ
  have h3 : HasDerivAt (fun x ↦ f3f (x + g x)) (f4 * (1 + g1)) a := hf3.comp a hψ
  have hB : HasDerivAt (fun x ↦ 1 + g1f x) g2 a := by simpa using hg1.const_add 1
  have hT1 := h3.fun_mul (hB.fun_pow 3)
  have hT2 := ((h2.const_mul 3).fun_mul hB).fun_mul hg2
  have hT3 := h1.fun_mul hg3
  refine ((hT1.fun_add hT2).fun_add hT3).congr_deriv ?_
  rw [hf1_eq, hf2_eq, hf3_eq, hg1_eq, hg2_eq, hg3_eq]; ring

/-- **Theorem II.1.1(3) (Pointwise Shift vs. Autonomous Lie-Flow `[NULL]` Rigidity Witness):**
    For `g(a) = a` and `f(a) = a`, pointwise Taylor collapse yields `T_id(a, a) = 2 a`,
    whereas the Lie flow `exp(a D)(id) = e · a` strictly disagrees for every `a ≠ 0`! -/
theorem pointwise_vs_lie_rigidity_null (a : ℝ) (ha : a ≠ 0) :
    2 * a ≠ Real.exp 1 * a := by
  intro h
  have he : (2 : ℝ) = Real.exp 1 := mul_right_cancel₀ ha h
  have hgt : (2 : ℝ) < Real.exp 1 := by
    have := Real.add_one_lt_exp (by norm_num : (1 : ℝ) ≠ 0)
    linarith
  linarith

/-- Second-order non-commutativity obstruction: pointwise scaling `t ↦ a + t g(a)` has
    zero `t²`-acceleration, whereas autonomous Lie flow `Φ'(t) = g(Φ(t))` has
    `Φ''(0) = g(a) g'(a)` (vanishing identically iff `g` is constant). -/
theorem pointwise_vs_lie_second_order_obstruction (g Φ : ℝ → ℝ) (a gp : ℝ)
    (hΦ0 : Φ 0 = a) (hΦ1 : HasDerivAt Φ (g a) 0) (hg : HasDerivAt g gp a) :
    HasDerivAt (fun t ↦ g (Φ t)) (gp * g a) 0 ∧
    HasDerivAt (fun _ : ℝ ↦ g a) 0 0 ∧
    (gp * g a = 0 ↔ g a = 0 ∨ gp = 0) := by
  have hg' : HasDerivAt g gp (Φ 0) := by rwa [hΦ0]
  have hcomp : HasDerivAt (fun t ↦ g (Φ t)) (gp * g a) 0 := hg'.comp 0 hΦ1
  refine ⟨hcomp, hasDerivAt_const 0 (g a), ?_⟩
  rw [mul_eq_zero, or_comm]

/-- **Theorem II.1.2(2a) (Spatial Derivative of Self-Shift Burgers Collapse):**
    If `u(a, t) = u₀(a - t u(a, t))` with `HasDerivAt` in `a` and `1 + t u₀'(ξ) ≠ 0`,
    then `u_a = u₀'(ξ) / (1 + t u₀'(ξ))`. -/
theorem burgers_implicit_hasDerivAt_a (u0 u : ℝ → ℝ) (a t ua u0p : ℝ)
    (heq : ∀ x, u x = u0 (x - t * u x))
    (hu : HasDerivAt u ua a) (hu0 : HasDerivAt u0 u0p (a - t * u a))
    (hden : 1 + t * u0p ≠ 0) :
    ua = u0p / (1 + t * u0p) := by
  have harg : HasDerivAt (fun x ↦ x - t * u x) (1 - t * ua) a :=
    (hasDerivAt_id a).fun_sub (hu.const_mul t)
  have hcomp : HasDerivAt (fun x ↦ u0 (x - t * u x)) (u0p * (1 - t * ua)) a :=
    hu0.comp a harg
  have hfn : (fun x ↦ u0 (x - t * u x)) = u := funext (fun x ↦ (heq x).symm)
  rw [hfn] at hcomp
  have huniq : ua = u0p * (1 - t * ua) := hu.unique hcomp
  exact (eq_div_iff hden).mpr (by linear_combination huniq)

/-- **Theorem II.1.2(2b) (Time Derivative of Self-Shift Burgers Collapse):**
    If `u(a, t) = u₀(a - t u(a, t))` with `HasDerivAt` in `t` and `1 + t u₀'(ξ) ≠ 0`,
    then `u_t = -u u₀'(ξ) / (1 + t u₀'(ξ))`. -/
theorem burgers_implicit_hasDerivAt_t (u0 v : ℝ → ℝ) (a t vt u0p : ℝ)
    (heq : ∀ s, v s = u0 (a - s * v s))
    (hv : HasDerivAt v vt t) (hu0 : HasDerivAt u0 u0p (a - t * v t))
    (hden : 1 + t * u0p ≠ 0) :
    vt = -(v t * u0p) / (1 + t * u0p) := by
  have harg : HasDerivAt (fun s ↦ a - s * v s) (-(1 * v t + t * vt)) t := by
    simpa using ((hasDerivAt_id t).fun_mul hv).const_sub a
  have hcomp : HasDerivAt (fun s ↦ u0 (a - s * v s)) (u0p * -(1 * v t + t * vt)) t :=
    hu0.comp t harg
  have hfn : (fun s ↦ u0 (a - s * v s)) = v := funext (fun s ↦ (heq s).symm)
  rw [hfn] at hcomp
  have huniq : vt = u0p * -(1 * v t + t * vt) := hv.unique hcomp
  exact (eq_div_iff hden).mpr (by linear_combination huniq)

/-- **Theorem II.1.2(2c) (Exact Inviscid Burgers PDE `u_t + u u_a = 0`):**
    EVERY smooth solution `u(a, t)` of the self-referential Taylor collapse
    `u(a, t) = u₀(a - t u(a, t))` solves the inviscid Burgers PDE `u_t + u u_a = 0`! -/
theorem burgers_pde_from_self_shift (u0 : ℝ → ℝ) (u : ℝ → ℝ → ℝ)
    (a t ua ut u0p : ℝ)
    (heq : ∀ x s, u x s = u0 (x - s * u x s))
    (hua : HasDerivAt (fun x ↦ u x t) ua a)
    (hut : HasDerivAt (fun s ↦ u a s) ut t)
    (hu0 : HasDerivAt u0 u0p (a - t * u a t))
    (hden : 1 + t * u0p ≠ 0) :
    ut + u a t * ua = 0 := by
  have ha := burgers_implicit_hasDerivAt_a u0 (fun x ↦ u x t) a t ua u0p
    (fun x ↦ heq x t) hua hu0 hden
  have ht := burgers_implicit_hasDerivAt_t u0 (fun s ↦ u a s) a t ut u0p
    (fun s ↦ heq a s) hut hu0 hden
  rw [ha, ht]
  field_simp [hden]
  ring

/-- **Theorem II.1.2(2d) (Exact Gradient-Catastrophe Blowup Condition `1 + t u₀'(ξ) = 0`):**
    At any shock point where `1 + t u₀'(a - t u) = 0` and `u₀'(a - t u) ≠ 0`, NO finite
    spatial derivative `u_a` can exist (`[NULL]` smooth-continuation barrier)! -/
theorem burgers_gradient_blowup_null (u0 u : ℝ → ℝ) (a t u0p : ℝ)
    (heq : ∀ x, u x = u0 (x - t * u x))
    (hu0 : HasDerivAt u0 u0p (a - t * u a))
    (hshock : 1 + t * u0p = 0) (hu0p : u0p ≠ 0) :
    ¬ ∃ ua, HasDerivAt u ua a := by
  rintro ⟨ua, hua⟩
  have harg : HasDerivAt (fun x ↦ x - t * u x) (1 - t * ua) a :=
    (hasDerivAt_id a).fun_sub (hua.const_mul t)
  have hcomp : HasDerivAt (fun x ↦ u0 (x - t * u x)) (u0p * (1 - t * ua)) a :=
    hu0.comp a harg
  have hfn : (fun x ↦ u0 (x - t * u x)) = u := funext (fun x ↦ (heq x).symm)
  rw [hfn] at hcomp
  have huniq : ua = u0p * (1 - t * ua) := hua.unique hcomp
  have hzero : (1 + t * u0p) * ua = u0p := by linear_combination huniq
  rw [hshock, zero_mul] at hzero
  exact hu0p hzero.symm

/-- **Theorem II.1.2(2e) (Exact Arctangent Shock Time `t_* = 1`):**
    For `u₀(ξ) = -arctan(ξ)`, `u₀'(ξ) = -(1 + ξ²)⁻¹ ≥ -1` with equality iff `ξ = 0`,
    so `1 + t u₀'(ξ) > 0` for all `0 ≤ t < 1` and hits `0` at `t_* = 1, ξ = 0`. -/
theorem burgers_arctan_shock_time (ξ t : ℝ) :
    HasDerivAt (fun x ↦ -Real.arctan x) (-(1 + ξ ^ 2)⁻¹) ξ ∧
    (0 ≤ t → t < 1 → 0 < 1 + t * (-(1 + ξ ^ 2)⁻¹)) ∧
    1 + (1 : ℝ) * (-(1 + (0 : ℝ) ^ 2)⁻¹) = 0 := by
  refine ⟨(Real.hasDerivAt_arctan ξ).fun_neg.congr_deriv (by simp [one_div]), ?_, by norm_num⟩
  intro ht0 ht1
  have hpos : 0 < 1 + ξ ^ 2 := by positivity
  have hle : (1 + ξ ^ 2)⁻¹ ≤ 1 := inv_le_one_of_one_le₀ (by nlinarith)
  nlinarith

/-- **Theorem II.1.2(2f) (Closed-Form Lambert-`W` Solution of Inviscid Burgers):**
    For ANY branch `w` satisfying `w(z) e^{w(z)} = z` (`1 + w(t e^a) ≠ 0`, `t ≠ 0`),
    `u(a, t) = w(t e^a) / t` satisfies BOTH the self-shift equation
    `u(a, t) = exp(a - t u(a, t))` AND the exact Burgers PDE `u_t + u u_a = 0`! -/
theorem burgers_lambertW_closed_form (w : ℝ → ℝ) (a t wp : ℝ)
    (ht : t ≠ 0)
    (hw : HasDerivAt w wp (t * Real.exp a))
    (hwe : w (t * Real.exp a) * Real.exp (w (t * Real.exp a)) = t * Real.exp a)
    (hrel : HasDerivAt (fun z ↦ w z * Real.exp (w z)) 1 (t * Real.exp a))
    (h1w : 1 + w (t * Real.exp a) ≠ 0) :
    let u : ℝ → ℝ → ℝ := fun x s ↦ w (s * Real.exp x) / s
    let W := w (t * Real.exp a)
    let ua := W / (t * (1 + W))
    let ut := -(W ^ 2) / (t ^ 2 * (1 + W))
    u a t = Real.exp (a - t * u a t) ∧
    HasDerivAt (fun x ↦ u x t) ua a ∧
    HasDerivAt (fun s ↦ u a s) ut t ∧
    ut + u a t * ua = 0 := by
  intro u W ua ut
  have hexpW : Real.exp W ≠ 0 := Real.exp_ne_zero W
  have hprod : HasDerivAt (fun z ↦ w z * Real.exp (w z))
      (wp * Real.exp W + W * (Real.exp W * wp)) (t * Real.exp a) :=
    hw.fun_mul ((Real.hasDerivAt_exp W).comp (t * Real.exp a) hw)
  have huniq : wp * Real.exp W + W * (Real.exp W * wp) = 1 := hprod.unique hrel
  have hwp : wp * (t * Real.exp a) = W / (1 + W) := by
    rw [← hwe]
    have h1 : wp * (W * Real.exp W) * (1 + W) = W * (wp * Real.exp W + W * (Real.exp W * wp)) := by
      ring
    rw [huniq, mul_one] at h1
    exact (eq_div_iff h1w).mpr h1
  have hself : u a t = Real.exp (a - t * u a t) := by
    dsimp only [u]
    rw [mul_div_cancel₀ _ ht, Real.exp_sub]
    field_simp [ht, hexpW]
    linarith [hwe]
  have hua : HasDerivAt (fun x ↦ u x t) ua a := by
    have harg : HasDerivAt (fun x ↦ t * Real.exp x) (t * Real.exp a) a :=
      (Real.hasDerivAt_exp a).const_mul t
    refine ((hw.comp a harg).div_const t).congr_deriv ?_
    dsimp only [ua]
    rw [hwp]
    field_simp [ht, h1w]
  have hut : HasDerivAt (fun s ↦ u a s) ut t := by
    have harg : HasDerivAt (fun s ↦ s * Real.exp a) (Real.exp a) t := by
      simpa using (hasDerivAt_id t).mul_const (Real.exp a)
    have hnum : HasDerivAt (fun s ↦ w (s * Real.exp a)) (wp * Real.exp a) t :=
      hw.comp t harg
    refine (hnum.fun_div (hasDerivAt_id t) ht).congr_deriv ?_
    dsimp only [ut, id_eq]
    have hmul : wp * Real.exp a * t = W / (1 + W) := by
      have : wp * Real.exp a * t = wp * (t * Real.exp a) := by ring
      rw [this, hwp]
    have hW : w (t * Real.exp a) = W := rfl
    have h1W : 1 + W ≠ 0 := h1w
    rw [hmul, hW]
    field_simp [ht, h1W]
    ring
  refine ⟨hself, hua, hut, ?_⟩
  dsimp only [ut, ua, u]
  field_simp [ht, h1w]
  ring

/-- **Theorem II.1.2(3a) (Multiplicative Eigen-Collapse on `e^{α a}` under Constant Shift):**
    The full pointwise Taylor bundle of `f(a) = C e^{α a}` collapses unconditionally to
    `e^{α c} f(a)` for EVERY shift `c ∈ ℝ`. -/
theorem multiplicative_eigen_exp_shift (C α a c : ℝ) :
    let f : ℝ → ℝ := fun x ↦ C * Real.exp (α * x)
    f (a + c) = Real.exp (α * c) * f a ∧
    HasSum (fun n : ℕ ↦ (α ^ n * f a / (n.factorial : ℝ)) * c ^ n)
      (Real.exp (α * c) * f a) := by
  intro f
  constructor
  · dsimp only [f]
    rw [mul_add, Real.exp_add]; ring
  · have hsum :
        HasSum (fun n : ℕ ↦ (α * c) ^ n / (n.factorial : ℝ)) (Real.exp (α * c)) := by
      rw [Real.exp_eq_exp_ℝ]
      exact NormedSpace.expSeries_div_hasSum_exp (α * c)
    have hfn : (fun n : ℕ ↦ (α ^ n * f a / (n.factorial : ℝ)) * c ^ n) =
        (fun n : ℕ ↦ (α * c) ^ n / (n.factorial : ℝ) * f a) := by
      ext n; rw [mul_pow]; ring
    rw [hfn]
    exact hsum.mul_right (f a)

/-- **Theorem II.1.2(3b) (Mellin Power Dilation Eigen-Collapse & Sharp `μ > 2` `[NULL]` Wall):**
    For `a > 0, μ > 0`, `a^s` satisfies `(a + (μ - 1) a)^s = μ^s a^s`, whereas for
    `μ > 2`, `|μ - 1| > 1`, so `|(μ - 1)^n| → +∞` (`[NULL]`). -/
theorem multiplicative_eigen_mellin_dilation_and_null (a μ s : ℝ) (ha : 0 < a) (hμ : 0 < μ) :
    (a + (μ - 1) * a) ^ s = μ ^ s * a ^ s ∧
    (2 < μ → Tendsto (fun n : ℕ ↦ |(μ - 1) ^ n|) atTop atTop) := by
  constructor
  · have hsum : a + (μ - 1) * a = μ * a := by ring
    rw [hsum, Real.mul_rpow (le_of_lt hμ) (le_of_lt ha)]
  · intro h2
    have hgt : 1 < |μ - 1| := by
      rw [abs_of_pos (by linarith)]; linarith
    have hpow : (fun n : ℕ ↦ |(μ - 1) ^ n|) = (fun n : ℕ ↦ |μ - 1| ^ n) := by
      ext n; exact abs_pow (μ - 1) n
    rw [hpow]
    exact tendsto_pow_atTop_atTop_of_one_lt hgt

end StateDependentBurgers

/-! ### II.2 Kernel-Weighted Operational Collapses & Classical Convergence Wall -/

section KernelOperationalAndConvergenceWall

/-- **Theorem II.2.1(1a) (Borel–Euler Resolvent `(1 - D)^{-1}` on `e^{α a}`, `|α| < 1`):**
    For `|α| < 1`, `∑_{n=0}^∞ α^n e^{α a} = (1 - α)^{-1} e^{α a}` unconditionally! -/
theorem borel_euler_exp_eigen_convergent (α a : ℝ) (hα : |α| < 1) :
    HasSum (fun n : ℕ ↦ α ^ n * Real.exp (α * a)) ((1 - α)⁻¹ * Real.exp (α * a)) := by
  have hgeom : HasSum (fun n : ℕ ↦ α ^ n) (1 - α)⁻¹ := by
    have hnorm : ‖α‖ < 1 := by simpa [Real.norm_eq_abs] using hα
    exact hasSum_geometric_of_norm_lt_one hnorm
  exact hgeom.mul_right (Real.exp (α * a))

/-- **Theorem II.2.2(2) (Critical `α = 1` `[NULL]` Failure of Borel–Euler `(1 - D)^{-1}`):**
    At exponential type `τ = 1`, `f(a) = e^a` has `f^{(n)}(a) = e^a > 0`, so
    `∑ f^{(n)}(a)` fails to be summable at EVERY point `a ∈ ℝ`! -/
theorem borel_euler_critical_alpha_one_null (a : ℝ) :
    ¬ Summable (fun _ : ℕ ↦ Real.exp a) := by
  intro hsum
  have h0 : Tendsto (fun _ : ℕ ↦ Real.exp a) atTop (nhds 0) := hsum.tendsto_atTop_zero
  have hc : Tendsto (fun _ : ℕ ↦ Real.exp a) atTop (nhds (Real.exp a)) := tendsto_const_nhds
  exact Real.exp_ne_zero a (tendsto_nhds_unique hc h0)

/-- **Theorem II.2.1(1b) (Exact Borel–Euler Integral Resolvent Identity):**
    If `F'(a) = -e^{-a} f(a)` (i.e. `F(a) = ∫_a^∞ e^{-t} f(t) dt`), then
    `g(a) = e^a F(a)` satisfies `(1 - D) g(a) = g(a) - g'(a) = f(a)` identically! -/
theorem borel_euler_integral_resolvent_identity (F f : ℝ → ℝ) (a : ℝ)
    (hF : HasDerivAt F (-(Real.exp (-a) * f a)) a) :
    let g : ℝ → ℝ := fun x ↦ Real.exp x * F x
    HasDerivAt g (g a - f a) a ∧ g a - deriv g a = f a := by
  intro g
  have hgd : HasDerivAt g (g a - f a) a := by
    refine ((Real.hasDerivAt_exp a).fun_mul hF).congr_deriv ?_
    dsimp only [g]
    have hprod : Real.exp a * Real.exp (-a) = 1 := by
      rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
    linear_combination -(f a) * hprod
  refine ⟨hgd, ?_⟩
  rw [hgd.deriv]; ring

/-- Exact finite telescoping collapse of `(1 - D)^{-1}` on all cubics `P(a)`:
    `(1 - D)(P + P' + P'' + P''') = P`. -/
theorem borel_euler_cubic_exact {K : Type*} [CommRing K] (c0 c1 c2 c3 a : K) :
    let P := c0 + c1 * a + c2 * a ^ 2 + c3 * a ^ 3
    let P1 := c1 + 2 * c2 * a + 3 * c3 * a ^ 2
    let P2 := 2 * c2 + 6 * c3 * a
    let P3 := 6 * c3
    (P + P1 + P2 + P3) - (P1 + P2 + P3 + 0) = P := by
  ring

/-- Physicists' Hermite polynomials `H_0, H_1, H_2, H_3, H_4`. -/
def hermiteH : ℕ → ℝ → ℝ
  | 0, _ => 1
  | 1, a => 2 * a
  | 2, a => 4 * a ^ 2 - 2
  | 3, a => 8 * a ^ 3 - 12 * a
  | 4, a => 16 * a ^ 4 - 48 * a ^ 2 + 12
  | _, _ => 0

/-- Truncated Gaussian heat operator `e^{t D^2} f = f + t f'' + (t^2 / 2) f''''`
    (exact on all polynomials of degree `≤ 5`). -/
noncomputable def heatOpDeg4 (t f0 f2 f4 : ℝ) : ℝ :=
  f0 + t * f2 + (t ^ 2 / 2) * f4

/-- **Theorem II.2.1(2a) (Exact Gaussian Heat Collapse `e^{(1/4) D^2} H_n(a) = (2 a)^n`):**
    On physicists' Hermite polynomials `H_0, H_1, H_2, H_3, H_4`, the Gaussian heat
    semigroup at `t = 1/4` collapses EVERY `H_n(a)` identically to `(2 a)^n`! -/
theorem hermite_heat_collapse_H0_to_H4 (a : ℝ) :
    heatOpDeg4 (1 / 4) (hermiteH 0 a) 0 0 = (2 * a) ^ 0 ∧
    heatOpDeg4 (1 / 4) (hermiteH 1 a) 0 0 = (2 * a) ^ 1 ∧
    heatOpDeg4 (1 / 4) (hermiteH 2 a) 8 0 = (2 * a) ^ 2 ∧
    heatOpDeg4 (1 / 4) (hermiteH 3 a) (48 * a) 0 = (2 * a) ^ 3 ∧
    heatOpDeg4 (1 / 4) (hermiteH 4 a) (192 * a ^ 2 - 96) 384 = (2 * a) ^ 4 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;> simp [heatOpDeg4, hermiteH] <;> ring

/-- **Theorem II.2.1(2b) (Exact General-`t` Heat Flow Scaling on Hermite Polynomials):**
    For ALL `t, a ∈ ℝ`, `e^{t D^2} H_n(a) = (1 - 4 t)^{n/2} H_n(a / √(1 - 4 t))`
    (polynomial form valid uniformly across `t = 1/4`!). -/
theorem hermite_heat_general_t_scaling (t a : ℝ) :
    heatOpDeg4 t (hermiteH 2 a) 8 0 = 4 * a ^ 2 - 2 * (1 - 4 * t) ∧
    heatOpDeg4 t (hermiteH 3 a) (48 * a) 0 = 8 * a ^ 3 - 12 * (1 - 4 * t) * a ∧
    heatOpDeg4 t (hermiteH 4 a) (192 * a ^ 2 - 96) 384 =
      16 * a ^ 4 - 48 * (1 - 4 * t) * a ^ 2 + 12 * (1 - 4 * t) ^ 2 := by
  refine ⟨?_, ?_, ?_⟩ <;> simp [heatOpDeg4, hermiteH] <;> ring

/-- **Theorem II.2.1(4a) (Exact Bernoulli `B_4 = -1/30` from Defining Recurrence):**
    Solving `∑_{k=0}^4 C(5, k) B_k = 0` with `B_0 = 1, B_1 = -1/2, B_2 = 1/6, B_3 = 0`
    uniquely forces `B_4 = -1/30 < 0`. -/
theorem euler_maclaurin_bernoulli_B4_exact (B4 : ℚ)
    (hrec : (Nat.choose 5 0 : ℚ) * 1 + (Nat.choose 5 1 : ℚ) * (-(1 / 2)) +
      (Nat.choose 5 2 : ℚ) * (1 / 6) + (Nat.choose 5 3 : ℚ) * 0 +
      (Nat.choose 5 4 : ℚ) * B4 = 0) :
    B4 = -(1 / 30) ∧ B4 < 0 := by
  have hB : B4 = -(1 / 30) := by
    norm_num [Nat.choose] at hrec
    linarith
  exact ⟨hB, by rw [hB]; norm_num⟩

/-- **Theorem II.2.1(4b) (Sharp Euler–Maclaurin Non-Positivity `[NULL]` Witness):**
    Because `B_4 = -1/30 < 0`, NO positive Borel/discrete measure (`w_i ≥ 0`) can have
    4th moment `∑ w_i h_i^4 = B_4`! -/
theorem euler_maclaurin_nonpositivity_null {ι : Type*} (s : Finset ι) (w h : ι → ℝ)
    (hw : ∀ i ∈ s, 0 ≤ w i) :
    ∑ i ∈ s, w i * (h i) ^ 4 ≠ -(1 / 30 : ℝ) := by
  have hnn : 0 ≤ ∑ i ∈ s, w i * (h i) ^ 4 := by
    apply Finset.sum_nonneg
    intro i hi
    exact mul_nonneg (hw i hi) (by positivity)
  linarith

/-- Exact `n`-th derivative of `x ↦ x⁻¹`:
    `iteratedDeriv n (fun x ↦ x⁻¹) a = (-1)^n n! / a^{n+1}` for all `a ≠ 0, n : ℕ`. -/
theorem borel_euler_inv_iteratedDeriv (n : ℕ) :
    ∀ a : ℝ, a ≠ 0 →
      iteratedDeriv n (fun x : ℝ ↦ x⁻¹) a =
        (-1 : ℝ) ^ n * (n.factorial : ℝ) / a ^ (n + 1) := by
  induction n with
  | zero =>
    intro a _
    simp [iteratedDeriv_zero]
  | succ m ih =>
    intro a ha
    rw [iteratedDeriv_succ]
    have hev : (iteratedDeriv m (fun x : ℝ ↦ x⁻¹)) =ᶠ[𝓝 a]
        (fun x : ℝ ↦ (-1 : ℝ) ^ m * (m.factorial : ℝ) / x ^ (m + 1)) := by
      filter_upwards [isOpen_ne.mem_nhds ha] with x hx
      exact ih x hx
    rw [hev.deriv_eq]
    have hpow : HasDerivAt (fun x : ℝ ↦ x ^ (m + 1)) (((m + 1 : ℕ) : ℝ) * a ^ m) a :=
      hasDerivAt_pow (m + 1) a
    have hdiv := (hasDerivAt_const a ((-1 : ℝ) ^ m * (m.factorial : ℝ))).fun_div
      hpow (pow_ne_zero (m + 1) ha)
    rw [hdiv.deriv]
    have hfac : ((m + 1).factorial : ℝ) = ((m + 1 : ℕ) : ℝ) * (m.factorial : ℝ) := by
      rw [Nat.factorial_succ, Nat.cast_mul]
    rw [hfac]
    have hap : a ^ (m + 1) = a ^ m * a := pow_succ a m
    have ha_pow : a ^ (m + 1 + 1) = a ^ m * a * a := by rw [pow_succ, hap]
    rw [ha_pow, hap, pow_succ (-1 : ℝ) m]
    have ham : a ^ m ≠ 0 := pow_ne_zero m ha
    field_simp [ha, ham]
    ring

/-- **Theorem II.2.2(3a) (Gevrey-1 Factorial Blowup of `(1 - D)^{-1}(1/a)` for ALL `a ≠ 0`):**
    For EVERY `a ≠ 0`, `n! / |a|^{n+1} → +∞` as `n → ∞`! -/
theorem borel_euler_gevrey1_divergence_inv (a : ℝ) (ha : a ≠ 0) :
    Tendsto (fun n : ℕ ↦ (n.factorial : ℝ) / |a| ^ (n + 1)) atTop atTop := by
  have habs : 0 < |a| := abs_pos.mpr ha
  obtain ⟨N, hN⟩ := exists_nat_gt (2 * |a|)
  have hN1 : 1 ≤ N := by
    by_contra hlt
    have h0 : N = 0 := by omega
    rw [h0] at hN; norm_num at hN; linarith
  have hbase : 0 < (N.factorial : ℝ) / |a| ^ (N + 1) :=
    div_pos (Nat.cast_pos.mpr (Nat.factorial_pos N)) (pow_pos habs (N + 1))
  have hbound : ∀ k : ℕ,
      (N.factorial : ℝ) / |a| ^ (N + 1) * (2 : ℝ) ^ k ≤
        ((N + k).factorial : ℝ) / |a| ^ (N + k + 1) := by
    intro k
    induction k with
    | zero => simp
    | succ m ihm =>
      have hstep : ((N + (m + 1)).factorial : ℝ) / |a| ^ (N + (m + 1) + 1) =
          (((N + m + 1 : ℕ) : ℝ) / |a|) *
            (((N + m).factorial : ℝ) / |a| ^ (N + m + 1)) := by
        rw [show N + (m + 1) = N + m + 1 by omega, Nat.factorial_succ, Nat.cast_mul,
          pow_succ |a| (N + m + 1)]
        field_simp [ne_of_gt habs]
      rw [hstep, pow_succ (2 : ℝ) m]
      have hratio : (2 : ℝ) ≤ ((N + m + 1 : ℕ) : ℝ) / |a| := by
        rw [le_div_iff₀ habs]
        have hcast : (N : ℝ) ≤ ((N + m + 1 : ℕ) : ℝ) := by
          exact_mod_cast (by omega : N ≤ N + m + 1)
        linarith
      have hnonneg : 0 ≤ (N.factorial : ℝ) / |a| ^ (N + 1) * (2 : ℝ) ^ m := by positivity
      nlinarith
  have htend : Tendsto (fun k : ℕ ↦ (N.factorial : ℝ) / |a| ^ (N + 1) * (2 : ℝ) ^ k)
      atTop atTop :=
    Filter.Tendsto.const_mul_atTop hbase
      (tendsto_pow_atTop_atTop_of_one_lt (by norm_num : (1 : ℝ) < 2))
  have hshift : Tendsto (fun k : ℕ ↦ ((N + k).factorial : ℝ) / |a| ^ (N + k + 1))
      atTop atTop :=
    tendsto_atTop_mono hbound htend
  exact (tendsto_add_atTop_iff_nat N).mp (by
    simpa only [add_comm] using hshift)

/-- **Theorem II.2.2(3b) (Universal Non-Summability `[NULL]` of Euler's Divergent Bundle):**
    For EVERY `a ≠ 0`, `∑ (-1)^n n! / a^{n+1}` is NOT summable! -/
theorem borel_euler_gevrey1_not_summable (a : ℝ) (ha : a ≠ 0) :
    ¬ Summable (fun n : ℕ ↦ (-1 : ℝ) ^ n * (n.factorial : ℝ) / a ^ (n + 1)) := by
  intro hsum
  have h0 : Tendsto (fun n : ℕ ↦ ‖(-1 : ℝ) ^ n * (n.factorial : ℝ) / a ^ (n + 1)‖)
      atTop (nhds 0) := by
    simpa using hsum.tendsto_atTop_zero.norm
  have heq : (fun n : ℕ ↦ ‖(-1 : ℝ) ^ n * (n.factorial : ℝ) / a ^ (n + 1)‖) =
      (fun n : ℕ ↦ (n.factorial : ℝ) / |a| ^ (n + 1)) := by
    ext n
    rw [Real.norm_eq_abs, abs_div, abs_mul, abs_pow, abs_neg, abs_one, one_pow, one_mul,
      abs_of_nonneg (Nat.cast_nonneg _), abs_pow]
  rw [heq] at h0
  have hinf := borel_euler_gevrey1_divergence_inv a ha
  have h1 : ∀ᶠ n in atTop, (1 : ℝ) ≤ (n.factorial : ℝ) / |a| ^ (n + 1) :=
    hinf.eventually (Filter.eventually_ge_atTop 1)
  have h2 : ∀ᶠ n in atTop, (n.factorial : ℝ) / |a| ^ (n + 1) < 1 :=
    h0.eventually (Iio_mem_nhds (by norm_num))
  rcases (h1.and h2).exists with ⟨n, hge, hlt⟩
  linarith

/-- Cauchy's non-analytic `C^∞` flat bump function `e^{-1/a^2}` (`0` at `a = 0`). -/
noncomputable def cauchyBump (a : ℝ) : ℝ :=
  if a = 0 then 0 else Real.exp (-(a ^ 2)⁻¹)

/-- Positivity of Cauchy's flat bump at every `a ≠ 0` (proving `T(0, h) = 0 ≠ cauchyBump h`). -/
theorem cauchy_flat_bump_pos (a : ℝ) (ha : a ≠ 0) : 0 < cauchyBump a := by
  simp [cauchyBump, ha, Real.exp_pos]

/-- Exponential damping beats EVERY inverse power:
    `x⁻¹^k exp(-x⁻²) → 0` as `x → 0` (`x ≠ 0`). -/
theorem cauchy_flat_bump_inv_pow_tendsto_zero (k : ℕ) :
    Tendsto (fun x : ℝ ↦ x⁻¹ ^ k * Real.exp (-(x ^ 2)⁻¹)) (𝓝[≠] 0) (𝓝 0) := by
  have hbound : ∀ x : ℝ, x ≠ 0 →
      ‖x⁻¹ ^ k * Real.exp (-(x ^ 2)⁻¹)‖ ≤
        ((k + 1).factorial : ℝ) * |x| ^ (k + 2) := by
    intro x hx
    have hpos : 0 < (x ^ 2)⁻¹ := inv_pos.mpr (sq_pos_of_ne_zero hx)
    have hexp_ge :
        ((x ^ 2)⁻¹) ^ (k + 1) / ((k + 1).factorial : ℝ) ≤ Real.exp ((x ^ 2)⁻¹) :=
      Real.pow_div_factorial_le_exp ((x ^ 2)⁻¹) (le_of_lt hpos) (k + 1)
    have hexp_le : Real.exp (-(x ^ 2)⁻¹) ≤ ((k + 1).factorial : ℝ) * |x| ^ (2 * k + 2) := by
      rw [Real.exp_neg]
      have hfac_pos : (0 : ℝ) < ((k + 1).factorial : ℝ) :=
        Nat.cast_pos.mpr (Nat.factorial_pos _)
      have hpow_pos : (0 : ℝ) < ((x ^ 2)⁻¹) ^ (k + 1) := pow_pos hpos (k + 1)
      have hinv : (Real.exp ((x ^ 2)⁻¹))⁻¹ ≤
          (((x ^ 2)⁻¹) ^ (k + 1) / ((k + 1).factorial : ℝ))⁻¹ :=
        inv_anti₀ (div_pos hpow_pos hfac_pos) hexp_ge
      refine hinv.trans_eq ?_
      rw [inv_div, inv_pow, div_inv_eq_mul, ← sq_abs x, ← pow_mul]
      ring
    rw [Real.norm_eq_abs, abs_mul, abs_pow, abs_inv, abs_of_pos (Real.exp_pos _)]
    have hmul := mul_le_mul_of_nonneg_left hexp_le (pow_nonneg (inv_nonneg.mpr (abs_nonneg x)) k)
    refine hmul.trans_eq ?_
    have habs : |x| ≠ 0 := abs_ne_zero.mpr hx
    have hsplit : |x| ^ (2 * k + 2) = |x| ^ k * |x| ^ (k + 2) := by
      rw [← pow_add]; congr 1; omega
    rw [hsplit]
    calc |x|⁻¹ ^ k * (((k + 1).factorial : ℝ) * (|x| ^ k * |x| ^ (k + 2)))
        = (((k + 1).factorial : ℝ) * |x| ^ (k + 2)) * ((|x| ^ k)⁻¹ * |x| ^ k) := by
          rw [inv_pow]; ring
      _ = ((k + 1).factorial : ℝ) * |x| ^ (k + 2) := by
          rw [inv_mul_cancel₀ (pow_ne_zero k habs), mul_one]
  have hzero :
      Tendsto (fun x : ℝ ↦ ((k + 1).factorial : ℝ) * |x| ^ (k + 2))
        (𝓝[≠] 0) (𝓝 0) := by
    have h1 : Tendsto (fun x : ℝ ↦ |x| ^ (k + 2)) (𝓝[≠] 0) (𝓝 (|0| ^ (k + 2))) :=
      (continuous_abs.pow (k + 2)).continuousAt.tendsto.mono_left nhdsWithin_le_nhds
    simp only [abs_zero, zero_pow (by omega : k + 2 ≠ 0)] at h1
    simpa using h1.const_mul ((k + 1).factorial : ℝ)
  refine squeeze_zero_norm' ?_ hzero
  filter_upwards [self_mem_nhdsWithin] with x hx
  exact hbound x hx

private lemma real_poly_hasDerivAt (P : Polynomial ℝ) (u : ℝ) :
    HasDerivAt (fun t : ℝ ↦ P.eval t) (P.derivative.eval u) u := by
  induction P using Polynomial.induction_on' with
  | add p q ihp ihq =>
    have hfn : (fun t : ℝ ↦ (p + q).eval t) = (fun t : ℝ ↦ p.eval t + q.eval t) := by
      ext t; simp
    rw [hfn, Polynomial.derivative_add, Polynomial.eval_add]
    exact ihp.fun_add ihq
  | monomial n c =>
    have hfn :
        (fun t : ℝ ↦ (Polynomial.monomial n c).eval t) = (fun t : ℝ ↦ c * t ^ n) := by
      ext t; simp [Polynomial.eval_monomial]
    rw [hfn, Polynomial.derivative_monomial]
    cases n with
    | zero => simpa using (hasDerivAt_const u c)
    | succ k =>
      refine ((hasDerivAt_pow (k + 1) u).const_mul c).congr_deriv ?_
      simp [Polynomial.eval_monomial]
      ring

/-- **Theorem II.3.2(1) (Cauchy Flat Bump `e^{-1/a^2}` — ALL `n`-th Derivatives Vanish at `0`!):**
    For EVERY `n : ℕ`, there exists a polynomial `P : Polynomial ℝ` such that
    `iteratedDeriv n cauchyBump x = P.eval x⁻¹ * exp(-1/x²)` for `x ≠ 0` AND
    `iteratedDeriv n cauchyBump 0 = 0` — proving `T_{cauchyBump}(0, h) ≡ 0 ≠ cauchyBump h`! -/
theorem cauchy_flat_bump_all_derivs_zero (n : ℕ) :
    ∃ P : Polynomial ℝ,
      (∀ x ≠ 0, iteratedDeriv n cauchyBump x = P.eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹)) ∧
      iteratedDeriv n cauchyBump 0 = 0 := by
  induction n with
  | zero =>
    refine ⟨1, ?_, ?_⟩
    · intro x hx; simp [iteratedDeriv_zero, cauchyBump, hx]
    · simp [iteratedDeriv_zero, cauchyBump]
  | succ m ih =>
    rcases ih with ⟨P, hP, h0⟩
    set Q : Polynomial ℝ := -(X ^ 2 * P.derivative) + 2 * X ^ 3 * P
    have hlim_poly : ∀ R : Polynomial ℝ,
        Tendsto (fun x : ℝ ↦ R.eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹))
          (𝓝[≠] 0) (𝓝 0) := by
      intro R
      induction R using Polynomial.induction_on' with
      | add p q ihp ihq =>
        have hfn : (fun x : ℝ ↦ (p + q).eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹)) =
            (fun x : ℝ ↦ p.eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹) +
              q.eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹)) := by
          ext x; simp [Polynomial.eval_add, add_mul]
        rw [hfn]
        simpa using ihp.add ihq
      | monomial k c =>
        have hfn :
            (fun x : ℝ ↦ (Polynomial.monomial k c).eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹)) =
            (fun x : ℝ ↦ c * (x⁻¹ ^ k * Real.exp (-(x ^ 2)⁻¹))) := by
          ext x; simp [Polynomial.eval_monomial, mul_assoc]
        rw [hfn]
        simpa using (cauchy_flat_bump_inv_pow_tendsto_zero k).const_mul c
    refine ⟨Q, ?_, ?_⟩
    · intro x hx
      rw [iteratedDeriv_succ]
      have hev : iteratedDeriv m cauchyBump =ᶠ[𝓝 x]
          (fun y : ℝ ↦ P.eval y⁻¹ * Real.exp (-(y ^ 2)⁻¹)) := by
        filter_upwards [isOpen_ne.mem_nhds hx] with y hy
        exact hP y hy
      rw [hev.deriv_eq]
      have hinv : HasDerivAt (fun y : ℝ ↦ y⁻¹) (-(x ^ 2)⁻¹) x := hasDerivAt_inv hx
      have hPe : HasDerivAt (fun y : ℝ ↦ P.eval y⁻¹)
          (P.derivative.eval x⁻¹ * -(x ^ 2)⁻¹) x :=
        (real_poly_hasDerivAt P x⁻¹).comp x hinv
      have harg : HasDerivAt (fun y : ℝ ↦ -(y ^ 2)⁻¹) (2 * x⁻¹ ^ 3) x := by
        have hsq : HasDerivAt (fun y : ℝ ↦ y ^ 2) (2 * x) x := by
          simpa using hasDerivAt_pow 2 x
        refine (hsq.inv (pow_ne_zero 2 hx)).fun_neg.congr_deriv ?_
        field_simp [hx]
      have he : HasDerivAt (fun y : ℝ ↦ Real.exp (-(y ^ 2)⁻¹))
          (Real.exp (-(x ^ 2)⁻¹) * (2 * x⁻¹ ^ 3)) x := harg.exp
      rw [(hPe.fun_mul he).deriv]
      simp only [Q, Polynomial.eval_add, Polynomial.eval_neg, Polynomial.eval_mul,
        Polynomial.eval_pow, Polynomial.eval_X, Polynomial.eval_ofNat]
      field_simp [hx]
    · rw [iteratedDeriv_succ]
      have hslope : Tendsto (fun x : ℝ ↦ (iteratedDeriv m cauchyBump x -
          iteratedDeriv m cauchyBump 0) / (x - 0)) (𝓝[≠] 0) (𝓝 0) := by
        have hfn : (fun x : ℝ ↦ (iteratedDeriv m cauchyBump x -
            iteratedDeriv m cauchyBump 0) / (x - 0)) =ᶠ[𝓝[≠] 0]
            (fun x : ℝ ↦ (X * P).eval x⁻¹ * Real.exp (-(x ^ 2)⁻¹)) := by
          filter_upwards [self_mem_nhdsWithin] with x hx
          rw [hP x hx, h0, sub_zero, sub_zero, Polynomial.eval_mul, Polynomial.eval_X]
          field_simp [hx]
        exact (hlim_poly (X * P)).congr' hfn.symm
      have hd0 : HasDerivAt (iteratedDeriv m cauchyBump) 0 0 := by
        rw [hasDerivAt_iff_tendsto_slope_zero]
        have hfn : (fun t : ℝ ↦ t⁻¹ • (iteratedDeriv m cauchyBump (0 + t) -
            iteratedDeriv m cauchyBump 0)) =
            (fun x : ℝ ↦ (iteratedDeriv m cauchyBump x -
              iteratedDeriv m cauchyBump 0) / (x - 0)) := by
          ext x; simp [smul_eq_mul, div_eq_inv_mul]
        rwa [hfn]
      exact hd0.deriv

end KernelOperationalAndConvergenceWall

/-! ### II.3 Curved `s = -2` Möbius Taylor-Bundle Collapse Crossing Right Through `∞` -/

section CurvedMobiusJets

/-- Curved `s = -2` Möbius projective addition `a ⊕_q h = (a + h) / (1 - q a h)`. -/
noncomputable def mobiusAdd (q a h : ℝ) : ℝ :=
  (a + h) / (1 - q * a * h)

/-- Curved `s = -2` differential Lie generator `𝒟_q f(a) = (1 + q a²) f'(a)`. -/
noncomputable def curvedDerivOp (q : ℝ) (f : ℝ → ℝ) (a : ℝ) : ℝ :=
  (1 + q * a ^ 2) * deriv f a

/-- Exact associativity of curved `s = -2` Möbius addition
    `(a ⊕_q b) ⊕_q c = a ⊕_q (b ⊕_q c)`. -/
theorem mobiusAdd_assoc (q a b c : ℝ)
    (hab : 1 - q * a * b ≠ 0) (hbc : 1 - q * b * c ≠ 0)
    (h1 : 1 - q * a * b - q * (a + b) * c ≠ 0) :
    mobiusAdd q (mobiusAdd q a b) c = mobiusAdd q a (mobiusAdd q b c) := by
  unfold mobiusAdd
  set D1 := 1 - q * a * b
  set D2 := 1 - q * b * c
  set D3 := 1 - q * a * b - q * (a + b) * c
  have hD1 : D1 ≠ 0 := hab
  have hD2 : D2 ≠ 0 := hbc
  have hD3 : D3 ≠ 0 := h1
  have hL : 1 - q * ((a + b) / D1) * c = D3 / D1 := by
    field_simp [hD1]; dsimp only [D1, D3]
  have hR : 1 - q * a * ((b + c) / D2) = D3 / D2 := by
    field_simp [hD2]; dsimp only [D2, D3]; ring
  rw [hL, hR]
  field_simp [hD1, hD2, hD3]
  dsimp only [D1, D2]
  ring

/-- **Theorem II.4.1(1a) (Infinitesimal Generator of `a ⊕_q h` IS `1 + q a²`):**
    `∂/∂h |_{h=0} (a + h) / (1 - q a h) = 1 + q a²`, proving `𝒟_q = (1 + q a²) d/da`
    is the exact Lie generator of `a ⊕_q h`! -/
theorem mobiusAdd_generator_at_zero (q a : ℝ) :
    HasDerivAt (fun h ↦ mobiusAdd q a h) (1 + q * a ^ 2) 0 := by
  unfold mobiusAdd
  have hnum : HasDerivAt (fun h : ℝ ↦ a + h) 1 0 := by
    simpa using (hasDerivAt_id (0 : ℝ)).const_add a
  have hden : HasDerivAt (fun h : ℝ ↦ 1 - q * a * h) (-(q * a)) 0 := by
    simpa using ((hasDerivAt_id (0 : ℝ)).const_mul (q * a)).const_sub 1
  refine (hnum.fun_div hden (by norm_num)).congr_deriv ?_
  ring

/-- **Theorem II.4.1(1b) (Exact `q = +1` Tangent Chain Rule):**
    `d/dθ f(tan θ) = (𝒟_{+1} f)(tan θ)` conjugates `𝒟_{+1} = (1 + a²) d/da` to `d/dθ`! -/
theorem curvedDerivOp_tan_chain_rule (f : ℝ → ℝ) (θ fp : ℝ)
    (hcos : Real.cos θ ≠ 0) (hf : HasDerivAt f fp (Real.tan θ)) :
    HasDerivAt (fun t ↦ f (Real.tan t)) ((1 + Real.tan θ ^ 2) * fp) θ ∧
    deriv (fun t ↦ f (Real.tan t)) θ = curvedDerivOp 1 f (Real.tan θ) := by
  have htan : HasDerivAt Real.tan (1 + Real.tan θ ^ 2) θ := by
    refine (Real.hasDerivAt_tan hcos).congr_deriv ?_
    rw [Real.tan_eq_sin_div_cos]
    field_simp [hcos]
    linarith [Real.sin_sq_add_cos_sq θ]
  have hcomp : HasDerivAt (fun t ↦ f (Real.tan t)) ((1 + Real.tan θ ^ 2) * fp) θ :=
    (hf.comp θ htan).congr_deriv (by ring)
  refine ⟨hcomp, ?_⟩
  rw [hcomp.deriv, curvedDerivOp, hf.deriv]
  ring

/-- **Theorem II.4.1(1c) (Exact `q = -1` Hyperbolic Chain Rule):**
    `d/dη f(tanh η) = (𝒟_{-1} f)(tanh η)`, conjugating `𝒟_{-1} = (1 - a²) d/da`
    directly to flat differentiation `d/dη`. -/
theorem curvedDerivOp_tanh_chain_rule (f : ℝ → ℝ) (η fp : ℝ)
    (hf : HasDerivAt f fp (Real.tanh η)) :
    HasDerivAt (fun t ↦ f (Real.tanh t)) ((1 - Real.tanh η ^ 2) * fp) η ∧
    deriv (fun t ↦ f (Real.tanh t)) η = curvedDerivOp (-1) f (Real.tanh η) := by
  have htanh : HasDerivAt Real.tanh (1 - Real.tanh η ^ 2) η := by
    have hch : Real.cosh η ≠ 0 := ne_of_gt (Real.cosh_pos η)
    have hdef : Real.tanh = fun t ↦ Real.sinh t / Real.cosh t := by
      ext t; exact Real.tanh_eq_sinh_div_cosh t
    rw [hdef]
    refine ((Real.hasDerivAt_sinh η).fun_div (Real.hasDerivAt_cosh η) hch).congr_deriv ?_
    dsimp only
    field_simp [hch]
  have hcomp : HasDerivAt (fun t ↦ f (Real.tanh t)) ((1 - Real.tanh η ^ 2) * fp) η :=
    (hf.comp η htanh).congr_deriv (by ring)
  refine ⟨hcomp, ?_⟩
  rw [hcomp.deriv, curvedDerivOp, hf.deriv]
  ring

/-- Exact curved eigenfunctions of `𝒟_{+1}`:
    `𝒟_{+1}(e^{λ arctan a}) = λ e^{λ arctan a}`! -/
theorem curvedDerivOp_eigenfunction_arctan (lam a : ℝ) :
    let f : ℝ → ℝ := fun x ↦ Real.exp (lam * Real.arctan x)
    HasDerivAt f (lam * f a / (1 + a ^ 2)) a ∧
    curvedDerivOp 1 f a = lam * f a := by
  intro f
  have hpos : 1 + a ^ 2 ≠ 0 := ne_of_gt (by positivity)
  have hd : HasDerivAt f (lam * f a / (1 + a ^ 2)) a := by
    refine ((Real.hasDerivAt_arctan a).const_mul lam).exp.congr_deriv ?_
    dsimp only [f]; field_simp [hpos]
  refine ⟨hd, ?_⟩
  rw [curvedDerivOp, hd.deriv]
  field_simp [hpos]

/-- Exact tangent addition law equals `q = +1` Möbius addition:
    `tan(α + β) = tan α ⊕_{+1} tan β`. -/
theorem mobiusAdd_tan_addition (α β : ℝ)
    (hca : Real.cos α ≠ 0) (hcb : Real.cos β ≠ 0) (hcab : Real.cos (α + β) ≠ 0) :
    Real.tan (α + β) = mobiusAdd 1 (Real.tan α) (Real.tan β) := by
  unfold mobiusAdd
  rw [Real.tan_eq_sin_div_cos, Real.tan_eq_sin_div_cos, Real.tan_eq_sin_div_cos,
    Real.sin_add, Real.cos_add]
  have hden : 1 - 1 * (Real.sin α / Real.cos α) * (Real.sin β / Real.cos β) =
      (Real.cos α * Real.cos β - Real.sin α * Real.sin β) / (Real.cos α * Real.cos β) := by
    field_simp [hca, hcb]
  rw [hden]
  have hcab' : Real.cos α * Real.cos β - Real.sin α * Real.sin β ≠ 0 := by
    rwa [← Real.cos_add]
  field_simp [hca, hcb, hcab']

/-- Exact hyperbolic tangent addition law equals `q = -1` Lorentz Möbius addition:
    `tanh(α + β) = tanh α ⊕_{-1} tanh β` for ALL `α, β ∈ ℝ`! -/
theorem mobiusAdd_tanh_addition (α β : ℝ) :
    Real.tanh (α + β) = mobiusAdd (-1) (Real.tanh α) (Real.tanh β) := by
  unfold mobiusAdd
  rw [Real.tanh_eq_sinh_div_cosh, Real.tanh_eq_sinh_div_cosh, Real.tanh_eq_sinh_div_cosh,
    Real.sinh_add, Real.cosh_add]
  have hca : Real.cosh α ≠ 0 := ne_of_gt (Real.cosh_pos α)
  have hcb : Real.cosh β ≠ 0 := ne_of_gt (Real.cosh_pos β)
  have hcab : Real.cosh α * Real.cosh β + Real.sinh α * Real.sinh β ≠ 0 := by
    rw [← Real.cosh_add]; exact ne_of_gt (Real.cosh_pos _)
  have hden : 1 - -1 * (Real.sinh α / Real.cosh α) * (Real.sinh β / Real.cosh β) =
      (Real.cosh α * Real.cosh β + Real.sinh α * Real.sinh β) /
        (Real.cosh α * Real.cosh β) := by
    field_simp [hca, hcb]; ring
  rw [hden]
  field_simp [hca, hcb, hcab]

/-- **Theorem II.4.1(3a) (Exact Crossing-Through-`∞` Witness on `ℝℙ¹`):**
    `2 ⊕_{+1} 1 = -3` AND `tan(arctan 2 + arctan 1) = -3` (smooth on `ℝℙ¹`, crossing
    directly past the pole `a h = 1` where flat Taylor of `(1 + a²)⁻¹` diverges)! -/
theorem curved_crossing_infinity_witness :
    mobiusAdd 1 2 1 = -3 ∧
    Real.tan (Real.arctan 2 + Real.arctan 1) = -3 := by
  have hmob : mobiusAdd 1 2 1 = -3 := by norm_num [mobiusAdd]
  refine ⟨hmob, ?_⟩
  have hca : Real.cos (Real.arctan 2) ≠ 0 := ne_of_gt (Real.cos_arctan_pos 2)
  have hcb : Real.cos (Real.arctan 1) ≠ 0 := ne_of_gt (Real.cos_arctan_pos 1)
  have hcab : Real.cos (Real.arctan 2 + Real.arctan 1) ≠ 0 := by
    rw [Real.cos_add]
    have ht1 : Real.sin (Real.arctan 2) = 2 * Real.cos (Real.arctan 2) := by
      have h := Real.tan_arctan 2
      rw [Real.tan_eq_sin_div_cos] at h
      exact (div_eq_iff hca).mp h
    have ht2 : Real.sin (Real.arctan 1) = 1 * Real.cos (Real.arctan 1) := by
      have h := Real.tan_arctan 1
      rw [Real.tan_eq_sin_div_cos] at h
      exact (div_eq_iff hcb).mp h
    rw [ht1, ht2]
    have hprod : Real.cos (Real.arctan 2) * Real.cos (Real.arctan 1) ≠ 0 := mul_ne_zero hca hcb
    intro h0
    apply hprod
    linarith
  rw [mobiusAdd_tan_addition _ _ hca hcb hcab, Real.tan_arctan, Real.tan_arctan, hmob]

/-- **Theorem II.4.1(3b) (Exact Landing-On-`∞` Witness on `ℝℙ¹`):**
    At `(a, h) = (1, 1)`, `arctan 1 + arctan 1 = π/2` lands directly ON `∞` (`cos = 0`),
    yet the `ℝℙ¹`-analytic function `g(a) = (a² - 1)/(a² + 1)` lifts to `-cos(2 θ)` and
    evaluates smoothly to `+1` right at `θ = π/2`! -/
theorem curved_landing_on_infinity_witness :
    Real.arctan 1 + Real.arctan 1 = Real.pi / 2 ∧
    Real.cos (Real.arctan 1 + Real.arctan 1) = 0 ∧
    (∀ θ : ℝ, Real.cos θ ≠ 0 →
      ((Real.tan θ) ^ 2 - 1) / ((Real.tan θ) ^ 2 + 1) = -Real.cos (2 * θ)) ∧
    -Real.cos (2 * (Real.pi / 2)) = 1 := by
  have h1 : Real.arctan 1 + Real.arctan 1 = Real.pi / 2 := by
    rw [Real.arctan_one]; ring
  refine ⟨h1, by rw [h1, Real.cos_pi_div_two], ?_, ?_⟩
  · intro θ hcos
    rw [Real.tan_eq_sin_div_cos, Real.cos_two_mul]
    have hsc : Real.sin θ ^ 2 + Real.cos θ ^ 2 = 1 := Real.sin_sq_add_cos_sq θ
    field_simp [hcos]
    rw [hsc]
    linarith [hsc]
  · rw [mul_div_cancel₀ _ (by norm_num : (2 : ℝ) ≠ 0), Real.cos_pi]; norm_num

/-- **Theorem II.4.1(3c) (Relativistic `q = -1` Lorentz Velocity & Gamma Factor):**
    `(1/2) ⊕_{-1} (1/3) = 5/7`, and the Lorentz factor `γ(v) = (1 - v²)^{-1/2}` lifts
    to the entire rapidity function `γ(tanh η) = cosh η`! -/
theorem curved_lorentz_gamma_witness :
    mobiusAdd (-1) (1 / 2) (1 / 3) = 5 / 7 ∧
    ∀ η : ℝ, (Real.sqrt (1 - Real.tanh η ^ 2))⁻¹ = Real.cosh η := by
  refine ⟨by norm_num [mobiusAdd], ?_⟩
  intro η
  have hch : 0 < Real.cosh η := Real.cosh_pos η
  have hchne : Real.cosh η ≠ 0 := ne_of_gt hch
  have h1 : 1 - Real.tanh η ^ 2 = (Real.cosh η)⁻¹ ^ 2 := by
    rw [Real.tanh_eq_sinh_div_cosh]
    field_simp [hchne]
    linarith [Real.cosh_sq_sub_sinh_sq η]
  rw [h1, Real.sqrt_sq (inv_nonneg.mpr (le_of_lt hch)), inv_inv]

end CurvedMobiusJets

/-! ### II.4 `p`-Adic Taylor Radius `[NULL]` Wall vs. Global Mahler Binomial Collapse -/

section PadicMahlerCollapse

/-- **Theorem II.4.2(1a) (Legendre's Exact Prime-Power Factorial Valuation):**
    For EVERY prime `p` and EVERY `k : ℕ`, `(p - 1) * v_p((p^k)!) = p^k - 1`! -/
theorem padic_legendre_prime_pow_factorial (p k : ℕ) (hp : Nat.Prime p) :
    (p - 1) * padicValNat p (p ^ k).factorial = p ^ k - 1 := by
  have : Fact p.Prime := ⟨hp⟩
  have hb : Nat.log p (p ^ k) < k + 1 := by
    rw [Nat.log_pow hp.one_lt k]
    exact Nat.lt_succ_self k
  rw [padicValNat_factorial hb]
  induction k with
  | zero => simp
  | succ m ih =>
    have hsplit : ∑ i ∈ Finset.Ico 1 (m + 1 + 1), p ^ (m + 1) / p ^ i =
        (∑ i ∈ Finset.Ico 1 (m + 1), p ^ m / p ^ i) + p ^ m := by
      have h1 : Finset.Ico 1 (m + 1 + 1) =
          insert 1 (Finset.image (· + 1) (Finset.Ico 1 (m + 1))) := by
        ext x
        simp only [Finset.mem_Ico, Finset.mem_insert, Finset.mem_image]
        constructor
        · intro hx
          rcases Nat.eq_or_lt_of_le hx.1 with rfl | hlt
          · exact Or.inl rfl
          · exact Or.inr ⟨x - 1, ⟨by omega, by omega⟩, by omega⟩
        · rintro (rfl | ⟨y, ⟨hy1, hy2⟩, rfl⟩) <;> omega
      rw [h1, Finset.sum_insert, Finset.sum_image]
      · have hterm1 : p ^ (m + 1) / p ^ 1 = p ^ m := by
          rw [pow_one, pow_succ, Nat.mul_div_cancel _ hp.pos]
        rw [hterm1, add_comm]
        congr 1
        refine Finset.sum_congr rfl ?_
        intro i _
        rw [pow_succ, pow_succ, Nat.mul_div_mul_right _ _ hp.pos]
      · intro a _ b _ hab; dsimp only at hab; omega
      · simp only [Finset.mem_image, Finset.mem_Ico, not_exists, not_and]
        intro y hy hEq; omega
    have hbm : Nat.log p (p ^ m) < m + 1 := by
      rw [Nat.log_pow hp.one_lt m]
      exact Nat.lt_succ_self m
    rw [hsplit, mul_add, ih hbm]
    have hge1 : 1 ≤ p ^ m := Nat.one_le_pow m p hp.pos
    have hp1 : 1 ≤ p := hp.one_le
    zify [hp1, hge1, Nat.one_le_pow (m + 1) p hp.pos]
    rw [pow_succ]
    ring

/-- **Theorem II.4.2(1b) (`p`-Adic Taylor Radius `[NULL]` Wall on Units `ℤ_p^×`):**
    For EVERY prime `p` and `k ≥ 1`, `p^{k-1} ≤ v_p((p^k)!)` — unbounded linear growth
    of `v_p(n!)` destroys classical Taylor convergence of `exp_p(h)` on ALL `h ∈ ℤ_p^×`! -/
theorem padic_taylor_radius_wall_units_null (p k : ℕ) (hp : Nat.Prime p) (hk : 1 ≤ k) :
    p ^ (k - 1) ≤ padicValNat p (p ^ k).factorial := by
  have hleg := padic_legendre_prime_pow_factorial p k hp
  have hp1 : 0 < p - 1 := by have := hp.two_le; omega
  have hmul : (p - 1) * p ^ (k - 1) ≤ (p - 1) * padicValNat p (p ^ k).factorial := by
    rw [hleg]
    have hpow : p ^ k = p * p ^ (k - 1) := by
      rw [← pow_succ', Nat.sub_add_cancel hk]
    have hge1 : 1 ≤ p ^ (k - 1) := Nat.one_le_pow _ p hp.pos
    have hge1' : 1 ≤ p * p ^ (k - 1) := by rw [← hpow]; exact Nat.one_le_pow k p hp.pos
    rw [hpow]
    zify [hp.one_le, hge1']
    have h1 : (1 : ℤ) ≤ (p ^ (k - 1) : ℕ) := by exact_mod_cast hge1
    nlinarith
  exact Nat.le_of_mul_le_mul_left hmul hp1

/-- **Theorem II.4.2(1c) (Sharp `p = 2` `[NULL]` Wall on `2 ℤ_2 \ 4 ℤ_2`):**
    For ALL `k : ℕ`, `v_2((2^k)!) = 2^k - 1`, so `v_2(2^{2^k} / (2^k)!) = 2^k - (2^k - 1) = 1`
    constantly — never tending to `+∞`, proving `exp_2(2)` diverges! -/
theorem padic_taylor_radius_wall_two_exact (k : ℕ) :
    padicValNat 2 (2 ^ k).factorial = 2 ^ k - 1 ∧
    2 ^ k - padicValNat 2 (2 ^ k).factorial = 1 := by
  have h := padic_legendre_prime_pow_factorial 2 k Nat.prime_two
  norm_num at h
  have hge1 : 1 ≤ 2 ^ k := Nat.one_le_pow k 2 (by norm_num)
  exact ⟨h, by omega⟩

/-- Discrete forward-difference operator `(Δ^n f)(a)`. -/
def fwdDiff : ℕ → (ℤ → ℤ) → (ℤ → ℤ)
  | 0, f, a => f a
  | n + 1, f, a => fwdDiff n f (a + 1) - fwdDiff n f a

/-- Exact integer-argument binomial polynomial `C(h, k) = h(h-1)...(h-k+1) / k! ∈ ℚ`. -/
def zChoose (h : ℤ) : ℕ → ℚ
  | 0 => 1
  | k + 1 => zChoose h k * ((h - (k : ℤ) : ℚ) / ((k + 1 : ℕ) : ℚ))

private lemma zChoose_zero (h : ℤ) : zChoose h 0 = 1 := rfl

/-- Exact linearity of `Δ^n` in `f` (addition and scalar multiplication). -/
theorem fwdDiff_add_smul (n : ℕ) (f g : ℤ → ℤ) (c : ℤ) :
    (∀ a, fwdDiff n (fun x ↦ f x + g x) a = fwdDiff n f a + fwdDiff n g a) ∧
    (∀ a, fwdDiff n (fun x ↦ c * f x) a = c * fwdDiff n f a) := by
  induction n with
  | zero => exact ⟨fun _ ↦ rfl, fun _ ↦ rfl⟩
  | succ m ih =>
    constructor
    · intro a
      simp only [fwdDiff, ih.1]; ring
    · intro a
      simp only [fwdDiff, ih.2]; ring

/-- Exact shift equivariance and 1-step recurrence `Δ^n f(a) + Δ^{n+1} f(a) = Δ^n f(a + 1)`. -/
theorem fwdDiff_shift_comm (n : ℕ) (f : ℤ → ℤ) (c a : ℤ) :
    fwdDiff n (fun x ↦ f (x + c)) a = fwdDiff n f (a + c) ∧
    fwdDiff n f a + fwdDiff (n + 1) f a = fwdDiff n f (a + 1) := by
  constructor
  · induction n generalizing a with
    | zero => rfl
    | succ m ih =>
      simp only [fwdDiff, ih]
      have h1 : a + 1 + c = a + c + 1 := by ring
      rw [h1]
  · simp [fwdDiff]

/-- **Theorem II.4.2(2a) (Exact Closed-Form Alternating Binomial Formula for `Δ^n f`):**
    `Δ^n f(a) = ∑_{j=0}^n (-1)^{n - j} C(n, j) f(a + j)`. -/
theorem fwdDiff_closed_form (n : ℕ) (f : ℤ → ℤ) :
    ∀ a : ℤ, fwdDiff n f a =
      ∑ j ∈ Finset.range (n + 1),
        (-1 : ℤ) ^ (n - j) * (Nat.choose n j : ℤ) * f (a + j) := by
  induction n with
  | zero =>
    intro a; simp [fwdDiff]
  | succ m ih =>
    intro a
    simp only [fwdDiff, ih]
    have hshift :
        ∑ j ∈ Finset.range (m + 1),
            (-1 : ℤ) ^ (m - j) * (Nat.choose m j : ℤ) * f (a + 1 + j) =
          ∑ j ∈ Finset.range (m + 2),
            (if j = 0 then 0 else (-1 : ℤ) ^ (m + 1 - j) * (Nat.choose m (j - 1) : ℤ) *
              f (a + j)) := by
      symm
      rw [Finset.sum_range_succ']
      rw [ite_eq_left_iff.mpr (fun h ↦ absurd rfl h), add_zero]
      refine Finset.sum_congr rfl ?_
      intro j _
      simp only [Nat.succ_ne_zero, ↓reduceIte, Nat.succ_sub_succ_eq_sub, Nat.sub_zero]
      push_cast
      have : a + 1 + (j : ℤ) = a + ((j : ℤ) + 1) := by ring
      rw [this]
    have hcur :
        ∑ j ∈ Finset.range (m + 1),
            (-1 : ℤ) ^ (m - j) * (Nat.choose m j : ℤ) * f (a + j) =
          ∑ j ∈ Finset.range (m + 2),
            (if j = m + 1 then 0 else (-1 : ℤ) ^ (m - j) * (Nat.choose m j : ℤ) *
              f (a + j)) := by
      symm
      rw [Finset.sum_range_succ]
      rw [ite_eq_left_iff.mpr (fun h ↦ absurd rfl h), add_zero]
      refine Finset.sum_congr rfl ?_
      intro j hj
      have hjne : j ≠ m + 1 := by
        have := Finset.mem_range.mp hj; omega
      simp [hjne]
    rw [hshift, hcur, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl ?_
    intro j hj
    have hjle : j ≤ m + 1 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hj)
    rcases j with _ | k
    · simp only [↓reduceIte, Nat.zero_ne_add_one, Nat.sub_zero, Nat.choose_zero_right,
        Nat.cast_one, zero_sub]
      rw [pow_succ]; ring
    · by_cases hkm : k + 1 = m + 1
      · have hk : k = m := by omega
        subst hk
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte,
          Nat.add_sub_cancel, Nat.sub_self, pow_zero, Nat.choose_self, Nat.cast_one, sub_zero]
      · have hkle : k + 1 ≤ m := by omega
        simp only [Nat.add_eq_zero_iff, one_ne_zero, and_false, ↓reduceIte, hkm,
          Nat.add_sub_cancel, Nat.choose_succ_succ, Nat.cast_add]
        have hpow : (-1 : ℤ) ^ (m + 1 - (k + 1)) = -((-1 : ℤ) ^ (m - (k + 1))) := by
          have : m + 1 - (k + 1) = (m - (k + 1)) + 1 := by omega
          rw [this, pow_succ]; ring
        rw [hpow]; ring

/-- **Theorem II.4.2(2b) (Exact Pascal Recurrence & `ℕ`-Compatibility of `zChoose`):**
    `zChoose (h + 1) (k + 1) = zChoose h (k + 1) + zChoose h k` for ALL `h : ℤ, k : ℕ`,
    and `zChoose (m : ℤ) k = Nat.choose m k` for ALL `m, k : ℕ`! -/
theorem zChoose_pascal_identity :
    (∀ (h : ℤ) (k : ℕ), zChoose (h + 1) (k + 1) = zChoose h (k + 1) + zChoose h k) ∧
    (∀ (m k : ℕ), zChoose (m : ℤ) k = (Nat.choose m k : ℚ)) := by
  have hpas : ∀ (k : ℕ) (h : ℤ),
      zChoose (h + 1) (k + 1) = zChoose h (k + 1) + zChoose h k := by
    intro k
    induction k with
    | zero =>
      intro h; simp [zChoose]
    | succ j ih =>
      intro h
      have h1 : zChoose (h + 1) (j + 1 + 1) =
          zChoose (h + 1) (j + 1) * (((h + 1 : ℤ) - ((j + 1 : ℕ) : ℤ) : ℚ) /
            ((j + 1 + 1 : ℕ) : ℚ)) := rfl
      rw [h1, ih h]
      have h2 : zChoose h (j + 1 + 1) =
          zChoose h (j + 1) * (((h : ℚ) - ((j + 1 : ℕ) : ℚ)) /
            ((j + 1 + 1 : ℕ) : ℚ)) := by
        simp [zChoose]
      have h3 : zChoose h (j + 1) =
          zChoose h j * (((h : ℚ) - (j : ℚ)) / ((j + 1 : ℕ) : ℚ)) := by
        simp [zChoose]
      rw [h2]
      have hj1 : ((j + 1 : ℕ) : ℚ) ≠ 0 := by positivity
      have hj2 : ((j + 1 + 1 : ℕ) : ℚ) ≠ 0 := by positivity
      push_cast
      have hstep : zChoose h (j + 1) * ((j : ℚ) + 1) = zChoose h j * ((h : ℚ) - (j : ℚ)) := by
        rw [h3]; push_cast; field_simp [hj1]
      field_simp [hj2]
      linear_combination -hstep
  refine ⟨fun h k ↦ hpas k h, ?_⟩
  intro m
  induction m with
  | zero =>
    intro k
    cases k with
    | zero => simp [zChoose]
    | succ j =>
      have h0 : zChoose 0 (j + 1) = 0 := by
        induction j with
        | zero => simp [zChoose]
        | succ r ihr =>
          change zChoose 0 (r + 1) * _ = 0
          rw [ihr, zero_mul]
      simp [h0]
  | succ n ihn =>
    intro k
    cases k with
    | zero => simp [zChoose]
    | succ j =>
      have hcast : ((n + 1 : ℕ) : ℤ) = (n : ℤ) + 1 := by push_cast; ring
      rw [hcast, hpas j n, ihn (j + 1), ihn j, Nat.choose_succ_succ, Nat.cast_add, add_comm]

/-- **Theorem II.4.2(2c) (Integrality of Binomial Polynomials — `|C(h, k)|_p ≤ 1` on `ℤ`):**
    For EVERY `h : ℤ` and EVERY `k : ℕ`, `zChoose h k` is an exact integer! -/
theorem zChoose_is_integer (h : ℤ) (k : ℕ) : ∃ m : ℤ, zChoose h k = (m : ℚ) := by
  induction k generalizing h with
  | zero => exact ⟨1, by simp [zChoose]⟩
  | succ j ihj =>
    induction h using Int.induction_on with
    | zero =>
      have h0 := zChoose_pascal_identity.2 0 (j + 1)
      exact ⟨0, by simpa using h0⟩
    | succ n ihn =>
      rcases ihn with ⟨m1, hm1⟩
      rcases ihj n with ⟨m2, hm2⟩
      refine ⟨m1 + m2, ?_⟩
      rw [zChoose_pascal_identity.1 n j, hm1, hm2]; push_cast; ring
    | pred n ihn =>
      rcases ihn with ⟨m1, hm1⟩
      rcases ihj (-(n : ℤ) - 1) with ⟨m2, hm2⟩
      refine ⟨m1 - m2, ?_⟩
      have hstep := zChoose_pascal_identity.1 (-(n : ℤ) - 1) j
      have hadd : (-(n : ℤ) - 1) + 1 = -(n : ℤ) := by ring
      rw [hadd, hm1, hm2] at hstep
      push_cast; linarith

/-- **Theorem II.4.2(2d) (Vanishing of `(d + 1)`-th Forward Difference on Degree-`≤ d`):**
    For EVERY `P : Polynomial ℤ` with `P.natDegree ≤ d` and EVERY `a : ℤ`,
    `Δ^{d+1} P(a) = 0` identically! -/
theorem fwdDiff_vanishes_above_degree (d : ℕ) :
    ∀ (P : Polynomial ℤ), P.natDegree ≤ d →
      ∀ a : ℤ, fwdDiff (d + 1) (fun x ↦ P.eval x) a = 0 := by
  induction d with
  | zero =>
    intro P hP a
    have hconst := Polynomial.eq_C_of_natDegree_eq_zero (Nat.eq_zero_of_le_zero hP)
    rw [hconst]
    simp [fwdDiff]
  | succ m ih =>
    intro P hP a
    set Q : Polynomial ℤ := P.comp (X + 1) - P
    have hQeval : ∀ x : ℤ, Q.eval x = P.eval (x + 1) - P.eval x := by
      intro x; simp [Q, Polynomial.eval_comp]
    have hQdeg : Q.natDegree ≤ m := by
      rw [Polynomial.natDegree_le_iff_coeff_eq_zero]
      intro k hk
      have hcoeff : ∀ (n : ℕ) (c : ℤ), n ≤ m + 1 →
          ((Polynomial.monomial n c).comp (X + 1) - Polynomial.monomial n c).coeff k = 0 := by
        intro n c hn
        simp only [Polynomial.monomial_comp, Polynomial.coeff_sub, Polynomial.coeff_C_mul,
          Polynomial.coeff_monomial]
        have h1 : (X + 1 : Polynomial ℤ) = X + C 1 := by simp
        have hmonic : ((X + 1 : Polynomial ℤ) ^ n).Monic := by
          rw [h1]; exact (Polynomial.monic_X_add_C (1 : ℤ)).pow n
        have hndeg : ((X + 1 : Polynomial ℤ) ^ n).natDegree = n := by
          rw [h1, Polynomial.natDegree_pow, Polynomial.natDegree_X_add_C, mul_one]
        rcases lt_or_eq_of_le (show n ≤ k by omega) with hlt | rfl
        · have hne : n ≠ k := ne_of_lt hlt
          rw [ite_eq_right_iff.mpr (fun h ↦ absurd h hne), sub_zero,
            Polynomial.coeff_eq_zero_of_natDegree_lt (by omega), mul_zero]
        · rw [ite_eq_left_iff.mpr (fun h ↦ absurd rfl h)]
          have hc1 : ((X + 1 : Polynomial ℤ) ^ n).coeff n = 1 := by
            simpa [hndeg] using hmonic.coeff_natDegree
          rw [hc1, mul_one, sub_self]
      have hsum : Q = ∑ n ∈ Finset.range (m + 2),
          ((Polynomial.monomial n (P.coeff n)).comp (X + 1) -
            Polynomial.monomial n (P.coeff n)) := by
        have hPeq : P = ∑ n ∈ Finset.range (m + 2), Polynomial.monomial n (P.coeff n) :=
          Polynomial.as_sum_range' P (m + 2) (by omega)
        conv_lhs => dsimp only [Q]; rw [hPeq]
        rw [Polynomial.sum_comp, Finset.sum_sub_distrib]
      rw [hsum, Polynomial.finsetSum_coeff]
      apply Finset.sum_eq_zero
      intro n hn
      exact hcoeff n (P.coeff n) (by have := Finset.mem_range.mp hn; omega)
    have hstep : ∀ k (g : ℤ → ℤ) x,
        fwdDiff (k + 1) g x = fwdDiff k (fun y ↦ g (y + 1) - g y) x := by
      intro k
      induction k with
      | zero => intro g x; rfl
      | succ r ihr =>
        intro g x
        calc fwdDiff (r + 1 + 1) g x
            = fwdDiff (r + 1) g (x + 1) - fwdDiff (r + 1) g x := rfl
          _ = fwdDiff r (fun y ↦ g (y + 1) - g y) (x + 1) -
              fwdDiff r (fun y ↦ g (y + 1) - g y) x := by rw [ihr, ihr]
          _ = fwdDiff (r + 1) (fun y ↦ g (y + 1) - g y) x := rfl
    rw [hstep (m + 1) (fun x ↦ P.eval x) a]
    have hfn : (fun y ↦ P.eval (y + 1) - P.eval y) = (fun y ↦ Q.eval y) :=
      funext (fun y ↦ (hQeval y).symm)
    rw [hfn]
    exact ih Q hQdeg a

/-- **Theorem II.4.2(2e) (Exact Discrete Newton–Mahler Shift on `ℕ`):**
    For EVERY `f : ℤ → ℤ`, EVERY `a : ℤ`, and EVERY `m : ℕ`,
    `∑_{k=0}^m (Δ^k f)(a) C(m, k) = f(a + m)`! -/
theorem mahler_global_nat_shift (f : ℤ → ℤ) (m : ℕ) :
    ∀ a : ℤ, ∑ k ∈ Finset.range (m + 1), (fwdDiff k f a : ℚ) * zChoose (m : ℤ) k =
      (f (a + m) : ℚ) := by
  induction m with
  | zero =>
    intro a; simp [fwdDiff, zChoose_zero]
  | succ r ihr =>
    intro a
    have hcast : ((r + 1 : ℕ) : ℤ) = (r : ℤ) + 1 := by push_cast; ring
    rw [hcast]
    have hsplit :
        ∑ k ∈ Finset.range (r + 2), (fwdDiff k f a : ℚ) * zChoose ((r : ℤ) + 1) k =
          (fwdDiff 0 f a : ℚ) * zChoose ((r : ℤ) + 1) 0 +
          ∑ k ∈ Finset.range (r + 1),
            (fwdDiff (k + 1) f a : ℚ) * (zChoose (r : ℤ) (k + 1) + zChoose (r : ℤ) k) := by
      rw [Finset.sum_range_succ', add_comm]
      congr 1
      refine Finset.sum_congr rfl ?_
      intro k _
      rw [zChoose_pascal_identity.1 (r : ℤ) k]
    rw [hsplit, zChoose_zero, mul_one]
    simp only [mul_add, Finset.sum_add_distrib]
    have htop : (fwdDiff (r + 1) f a : ℚ) * zChoose (r : ℤ) (r + 1) = 0 := by
      rw [zChoose_pascal_identity.2 r (r + 1), Nat.choose_eq_zero_of_lt (Nat.lt_succ_self r)]
      simp
    have hS1 :
        ∑ k ∈ Finset.range (r + 1), (fwdDiff (k + 1) f a : ℚ) * zChoose (r : ℤ) (k + 1) =
          ∑ k ∈ Finset.range (r + 1), (fwdDiff k f a : ℚ) * zChoose (r : ℤ) k -
            (fwdDiff 0 f a : ℚ) := by
      have h1 :
          ∑ k ∈ Finset.range (r + 2), (fwdDiff k f a : ℚ) * zChoose (r : ℤ) k =
            (fwdDiff 0 f a : ℚ) * zChoose (r : ℤ) 0 +
              ∑ k ∈ Finset.range (r + 1),
                (fwdDiff (k + 1) f a : ℚ) * zChoose (r : ℤ) (k + 1) := by
        rw [Finset.sum_range_succ', add_comm]
      have h2 :
          ∑ k ∈ Finset.range (r + 2), (fwdDiff k f a : ℚ) * zChoose (r : ℤ) k =
            ∑ k ∈ Finset.range (r + 1), (fwdDiff k f a : ℚ) * zChoose (r : ℤ) k +
              (fwdDiff (r + 1) f a : ℚ) * zChoose (r : ℤ) (r + 1) :=
        Finset.sum_range_succ _ _
      rw [zChoose_zero, mul_one] at h1
      rw [htop, add_zero] at h2
      linarith
    rw [hS1]
    have hcomb :
        (fwdDiff 0 f a : ℚ) +
          ((∑ k ∈ Finset.range (r + 1), (fwdDiff k f a : ℚ) * zChoose (r : ℤ) k -
              (fwdDiff 0 f a : ℚ)) +
            ∑ k ∈ Finset.range (r + 1), (fwdDiff (k + 1) f a : ℚ) * zChoose (r : ℤ) k) =
          ∑ k ∈ Finset.range (r + 1), (fwdDiff k f (a + 1) : ℚ) * zChoose (r : ℤ) k := by
      have hsum :
          ∑ k ∈ Finset.range (r + 1), (fwdDiff k f a : ℚ) * zChoose (r : ℤ) k +
            ∑ k ∈ Finset.range (r + 1), (fwdDiff (k + 1) f a : ℚ) * zChoose (r : ℤ) k =
          ∑ k ∈ Finset.range (r + 1), (fwdDiff k f (a + 1) : ℚ) * zChoose (r : ℤ) k := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl ?_
        intro k _
        rw [← add_mul]
        have hrec := (fwdDiff_shift_comm k f 0 a).2
        have hq : (fwdDiff k f a : ℚ) + (fwdDiff (k + 1) f a : ℚ) =
            (fwdDiff k f (a + 1) : ℚ) := by exact_mod_cast hrec
        rw [hq]
      linarith
    rw [hcomb, ihr (a + 1)]
    have hadd : a + 1 + (r : ℤ) = a + ((r : ℤ) + 1) := by ring
    rw [hadd]

/-- **Theorem II.4.2(2f) (Global Mahler Polynomial Collapse Theorem for ALL `a, h ∈ ℤ`):**
    For EVERY polynomial `P : Polynomial ℤ` of degree `≤ d`, EVERY `a : ℤ`, and EVERY
    integer shift `h ∈ ℤ` (positive, zero, OR NEGATIVE!),
    `∑_{k=0}^d (Δ^k P)(a) C(h, k) = P(a + h)` identically! -/
theorem mahler_global_polynomial_collapse (d : ℕ) (P : Polynomial ℤ) (hP : P.natDegree ≤ d) :
    ∀ a h : ℤ,
      ∑ k ∈ Finset.range (d + 1), (fwdDiff k (fun x ↦ P.eval x) a : ℚ) * zChoose h k =
        ((P.eval (a + h) : ℤ) : ℚ) := by
  have hvan : ∀ a : ℤ, fwdDiff (d + 1) (fun x ↦ P.eval x) a = 0 :=
    fwdDiff_vanishes_above_degree d P hP
  have hshift_step : ∀ (a h : ℤ),
      ∑ k ∈ Finset.range (d + 1), (fwdDiff k (fun x ↦ P.eval x) a : ℚ) * zChoose (h + 1) k =
        ∑ k ∈ Finset.range (d + 1),
          (fwdDiff k (fun x ↦ P.eval x) (a + 1) : ℚ) * zChoose h k := by
    intro a h
    rw [Finset.sum_range_succ', add_comm, zChoose_zero, mul_one]
    have hpas :
        ∑ k ∈ Finset.range d,
            (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose (h + 1) (k + 1) =
          ∑ k ∈ Finset.range d,
            (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose h (k + 1) +
          ∑ k ∈ Finset.range d,
            (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose h k := by
      rw [← Finset.sum_add_distrib]
      refine Finset.sum_congr rfl ?_
      intro k _
      rw [zChoose_pascal_identity.1 h k, mul_add]
    rw [hpas]
    have hS1 :
        (fwdDiff 0 (fun x ↦ P.eval x) a : ℚ) +
          ∑ k ∈ Finset.range d,
            (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose h (k + 1) =
          ∑ k ∈ Finset.range (d + 1),
            (fwdDiff k (fun x ↦ P.eval x) a : ℚ) * zChoose h k := by
      rw [Finset.sum_range_succ', add_comm, zChoose_zero, mul_one]
    have hS2 :
        ∑ k ∈ Finset.range d, (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose h k =
          ∑ k ∈ Finset.range (d + 1),
            (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose h k := by
      rw [Finset.sum_range_succ, hvan a]
      simp
    rw [← add_assoc, hS1, hS2, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl ?_
    intro k _
    rw [← add_mul]
    have hrec := (fwdDiff_shift_comm k (fun x ↦ P.eval x) 0 a).2
    have hq : (fwdDiff k (fun x ↦ P.eval x) a : ℚ) +
        (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) =
        (fwdDiff k (fun x ↦ P.eval x) (a + 1) : ℚ) := by exact_mod_cast hrec
    rw [hq]
  intro a h
  induction h using Int.induction_on generalizing a with
  | zero =>
    rw [Finset.sum_range_succ', add_comm]
    have hrest : ∑ k ∈ Finset.range d,
        (fwdDiff (k + 1) (fun x ↦ P.eval x) a : ℚ) * zChoose 0 (k + 1) = 0 := by
      apply Finset.sum_eq_zero
      intro k _
      have h0 := zChoose_pascal_identity.2 0 (k + 1)
      simp only [Nat.cast_zero, Nat.choose_zero_succ] at h0
      rw [h0, mul_zero]
    rw [hrest, add_zero, zChoose_zero, mul_one]
    simp [fwdDiff]
  | succ n ih =>
    rw [hshift_step a n, ih (a + 1)]
    have heq : a + 1 + (n : ℤ) = a + ((n : ℤ) + 1) := by ring
    rw [heq]
  | pred n ih =>
    have hstep := hshift_step (a - 1) (-(n : ℤ) - 1)
    have h1 : (-(n : ℤ) - 1) + 1 = -(n : ℤ) := by ring
    have h2 : a - 1 + 1 = a := by ring
    rw [h1, h2] at hstep
    rw [← hstep, ih (a - 1)]
    have heq : a - 1 + -(n : ℤ) = a + (-(n : ℤ) - 1) := by ring
    rw [heq]

/-- **Theorem II.4.2(3a) (Exact Frobenius `p^m ∣ Δ^{m p} f(a)` Divisibility for Periodic Maps):**
    For EVERY prime `p`, EVERY `f : ℤ → ℤ` periodic mod `p` (`f(x + p) = f(x)`),
    EVERY `m : ℕ`, and EVERY `a : ℤ`, `(p : ℤ) ^ m ∣ fwdDiff (m * p) f a`! -/
theorem mahler_frobenius_divisibility_periodic (p : ℕ) (hp : Nat.Prime p) :
    ∀ (m : ℕ) (f : ℤ → ℤ), (∀ x, f (x + p) = f x) →
      ∀ a : ℤ, (p : ℤ) ^ m ∣ fwdDiff (m * p) f a := by
  have hndvd_fac : ∀ n < p, ¬ p ∣ n.factorial := by
    intro n
    induction n with
    | zero => intro _; exact hp.not_dvd_one
    | succ r ihr =>
      intro hr
      rw [Nat.factorial_succ]
      intro hdvd
      rcases hp.dvd_mul.mp hdvd with h1 | h2
      · have hle : p ≤ r + 1 := Nat.le_of_dvd (Nat.succ_pos r) h1
        omega
      · exact ihr (by omega) h2
  have h1 : ∀ (f : ℤ → ℤ), (∀ x, f (x + p) = f x) →
      ∀ a : ℤ, (p : ℤ) ∣ fwdDiff p f a := by
    intro f hper a
    rw [fwdDiff_closed_form p f a, Finset.sum_range_succ]
    have hp1 : 1 ≤ p := hp.one_le
    have hrng : p = (p - 1) + 1 := by omega
    have hmid : (p : ℤ) ∣ ∑ k ∈ Finset.range (p - 1),
        (-1 : ℤ) ^ (p - (k + 1)) * (Nat.choose p (k + 1) : ℤ) * f (a + (k + 1 : ℕ)) := by
      apply Finset.dvd_sum
      intro k hk
      have hlt : k + 1 < p := by have := Finset.mem_range.mp hk; omega
      have hch : p ∣ Nat.choose p (k + 1) := by
        have hfac := Nat.choose_mul_factorial_mul_factorial (by omega : k + 1 ≤ p)
        have hdp : p ∣ Nat.choose p (k + 1) * (k + 1).factorial * (p - (k + 1)).factorial := by
          rw [hfac]; exact Nat.dvd_factorial hp.pos (le_refl p)
        have hnd1 : ¬ p ∣ (k + 1).factorial := hndvd_fac (k + 1) hlt
        have hnd2 : ¬ p ∣ (p - (k + 1)).factorial := hndvd_fac (p - (k + 1)) (by omega)
        rcases hp.dvd_mul.mp hdp with h12 | h3
        · exact (hp.dvd_mul.mp h12).resolve_right hnd1
        · exact absurd h3 hnd2
      have hchz : (p : ℤ) ∣ (Nat.choose p (k + 1) : ℤ) := Int.ofNat_dvd.mpr hch
      exact dvd_mul_of_dvd_left (dvd_mul_of_dvd_right hchz _) _
    have hends : (p : ℤ) ∣
        ((-1 : ℤ) ^ (p - 0) * (Nat.choose p 0 : ℤ) * f (a + (0 : ℕ)) +
          (-1 : ℤ) ^ (p - p) * (Nat.choose p p : ℤ) * f (a + (p : ℕ))) := by
      simp only [Nat.sub_zero, Nat.choose_zero_right, Nat.cast_one, mul_one, Nat.cast_zero,
        add_zero, Nat.sub_self, pow_zero, Nat.choose_self, one_mul, hper a]
      rcases hp.eq_two_or_odd with rfl | hodd
      · refine ⟨f a, ?_⟩; ring
      · have hneg : (-1 : ℤ) ^ p = -1 := Odd.neg_one_pow (Nat.odd_iff.mpr hodd)
        rw [hneg]
        refine ⟨0, ?_⟩; ring
    have hrange_eq :
        ∑ x ∈ Finset.range p,
            (-1 : ℤ) ^ (p - x) * (Nat.choose p x : ℤ) * f (a + x) =
        ∑ k ∈ Finset.range (p - 1),
            (-1 : ℤ) ^ (p - (k + 1)) * (Nat.choose p (k + 1) : ℤ) * f (a + (k + 1 : ℕ)) +
          (-1 : ℤ) ^ (p - 0) * (Nat.choose p 0 : ℤ) * f (a + (0 : ℕ)) := by
      have hrf : Finset.range p = Finset.range ((p - 1) + 1) := by congr 1
      rw [hrf, Finset.sum_range_succ']
    rw [hrange_eq, add_assoc]
    exact dvd_add hmid hends
  intro m
  induction m with
  | zero => intro f _ a; simp [fwdDiff]
  | succ r ihr =>
    intro f hper a
    have hcomp : ∀ n1 n2 (g : ℤ → ℤ) x,
        fwdDiff (n1 + n2) g x = fwdDiff n1 (fwdDiff n2 g) x := by
      intro n1
      induction n1 with
      | zero => intro n2 g x; simp [fwdDiff]
      | succ k ihk =>
        intro n2 g x
        have : k + 1 + n2 = (k + n2) + 1 := by omega
        rw [this]
        simp only [fwdDiff, ihk]
    have hmul : (r + 1) * p = r * p + p := by ring
    rw [hmul, hcomp (r * p) p f a]
    set g : ℤ → ℤ := fun x ↦ fwdDiff p f x / (p : ℤ)
    have hfeq : fwdDiff p f = fun x ↦ (p : ℤ) * g x := by
      ext x
      have hd := h1 f hper x
      exact (Int.mul_ediv_cancel' hd).symm
    have hgper : ∀ x, g (x + p) = g x := by
      intro x
      dsimp only [g]
      have hs := (fwdDiff_shift_comm p f p x).1
      have hfn : (fun y ↦ f (y + p)) = f := funext hper
      rw [hfn] at hs
      rw [← hs]
    rw [hfeq, (fwdDiff_add_smul (r * p) g g (p : ℤ)).2 a, pow_succ']
    exact mul_dvd_mul_left (p : ℤ) (ihr g hgper a)

/-- Track 1's `p`-adic digit-extraction map `D_p(x) := x mod p`. -/
def digitExtract (p : ℕ) (x : ℤ) : ℤ :=
  x % (p : ℤ)

/-- **Theorem II.4.2(3b) (Exact Frobenius Mahler Decay Rate on Track 1 Digit Map `D_p`):**
    For EVERY prime `p`, EVERY `m : ℕ`, and EVERY `a : ℤ`,
    `p^m ∣ (Δ^{m p} D_p)(a)` — certifying `v_p(Δ^n D_p(a)) ≥ ⌊n / p⌋`! -/
theorem mahler_digitExtract_frobenius_dvd (p : ℕ) (hp : Nat.Prime p) (m : ℕ) (a : ℤ) :
    (p : ℤ) ^ m ∣ fwdDiff (m * p) (digitExtract p) a := by
  apply mahler_frobenius_divisibility_periodic p hp m (digitExtract p)
  intro x
  simp [digitExtract]

end PadicMahlerCollapse

end Hyperops.Paper34MetaNewtonTaylorCollapse5D

