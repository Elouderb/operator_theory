/-
# Paper 20 Recursive Calculus, Ramanujan–Gauss Nested Integrals & Derivatives,
  Nested-Operator Symplectic ODEs, & Infinite-Order 5D/7D Jet Manifolds

Machine-checked formalization of flagship unconditional theorems across Ethan Louderback's five
Recursive Calculus & Infinite-Jet monographs on the 5D/7D Master Space:
- `theorems/composed_recursive_integral_transforms_5d.md` (exponential tower ODE, power/radical
  3-regime trichotomy, alternating 2-step first integrals, and unconjugated 5D slices `s = -2`, `1`)
- `theorems/ramanujan_nested_integrals_derivatives_5d.md` (calculus analogue of Ramanujan's 3,
  Volterra continued fractions, Gudermannian `cos ↔ sech` duality, `2^k` pantograph strict
  supersolution `√7 < e`, Airy Riccati–Schrödinger reduction, Fermi–Dirac period-2 orbit,
  and 1-step Gauss–Landen CM transformation `j = 1728 → j = 287496`)
- `theorems/nested_operator_odes_painleve_5d.md` (universal period-2 symplectic Hamiltonian
  conservation, Construction A quadratic Hamiltonian, relativistic `s = -2` Lorentz-factor
  conservation and genus-1 lemniscatic CM `j = 1728`, Painlevé Surprise meromorphic ODE,
  Weierstrass `℘` conservation, and period-3 global strict Lyapunov functional)
- `theorems/infinite_order_5d7d_diff_series.md` &
  `theorems/infinite_jet_attractors_fixed_points_5d.md` (7D dual telescoping commutator identity
  in any ring, exact relativistic `s = -2` Borel resolvents, Sophomore's Dream sharp Borel type
  `τ_B = e⁻¹`, universal 5D jet fixed-point manifold across Euclidean, Construction A, harmonic,
  and relativistic slices, and the quantized `α → ∞` Mittag–Leffler staircase
  `u_k = (k+1)^(k+1) / k^k`).

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.DerivHyp
import Mathlib.Analysis.SpecialFunctions.Trigonometric.ArctanDeriv
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Tactic

namespace Hyperops.Groups.Paper20RecursiveCalculus5D

open Real BigOperators

private theorem hasDerivAt_eq {f : ℝ → ℝ} {f' g' x : ℝ}
    (h : HasDerivAt f f' x) (heq : f' = g') : HasDerivAt f g' x :=
  heq ▸ h

private theorem hasDerivAt_fun_eq {f g : ℝ → ℝ} {f' g' x : ℝ}
    (h : HasDerivAt f f' x) (hfun : ∀ t, f t = g t) (hder : f' = g') :
    HasDerivAt g g' x := by
  have hf : f = g := funext hfun
  subst hf
  subst hder
  exact h

private theorem hasDerivAt_sqrt_comp {f : ℝ → ℝ} {f' x : ℝ}
    (hf : HasDerivAt f f' x) (hpos : 0 < f x) :
    HasDerivAt (fun t => Real.sqrt (f t)) (f' / (2 * Real.sqrt (f x))) x := by
  have h := hf.rpow_const (p := (1 / 2 : ℝ)) (Or.inl (ne_of_gt hpos))
  refine hasDerivAt_fun_eq h (fun t => (Real.sqrt_eq_rpow (f t)).symm) ?_
  have hne : Real.sqrt (f x) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
  have hneg : f x ^ ((1 / 2 : ℝ) - 1) = (Real.sqrt (f x))⁻¹ := by
    rw [show (1 / 2 : ℝ) - 1 = -(1 / 2 : ℝ) by norm_num, Real.rpow_neg (le_of_lt hpos),
      ← Real.sqrt_eq_rpow]
  rw [hneg]
  field_simp [hne]

/-! ## Section 1 — Composed Recursive Integral–Function Transforms -/

/-- Exact fixed point of the exponential–integral tower `T_{exp; c}[y] = exp(c + ∫_0^x y)`. -/
noncomputable def y_exp (c x : ℝ) : ℝ :=
  (Real.exp (-c) - x)⁻¹

/-- Initial value `y_exp c 0 = exp c`. -/
theorem y_exp_zero (c : ℝ) : y_exp c 0 = Real.exp c := by
  simp [y_exp, Real.exp_neg]

/-- Positivity of `y_exp c x` strictly before the blowup pole `x_* = exp (-c)`. -/
theorem y_exp_pos {c x : ℝ} (hx : x < Real.exp (-c)) : 0 < y_exp c x := by
  unfold y_exp
  exact inv_pos.mpr (sub_pos.mpr hx)

/-- Exact fixed-point Riccati ODE `y' = y^2` for the exponential–integral tower. -/
theorem hasDerivAt_y_exp {c x : ℝ} (hx : x < Real.exp (-c)) :
    HasDerivAt (y_exp c) (y_exp c x ^ 2) x := by
  have hne : Real.exp (-c) - x ≠ 0 := ne_of_gt (sub_pos.mpr hx)
  have hlin : HasDerivAt (fun t : ℝ => Real.exp (-c) - t) (-1) x :=
    hasDerivAt_fun_eq ((hasDerivAt_const x (Real.exp (-c))).sub (hasDerivAt_id x))
      (fun _ => rfl) (by ring)
  exact hasDerivAt_fun_eq (hlin.inv hne) (fun _ => rfl) (by unfold y_exp; field_simp [hne])

/-- Exact logarithmic-derivative fixed-point law `(log y_exp)' = y_exp`. -/
theorem hasDerivAt_log_y_exp {c x : ℝ} (hx : x < Real.exp (-c)) :
    HasDerivAt (fun t => Real.log (y_exp c t)) (y_exp c x) x := by
  have hne : y_exp c x ≠ 0 := ne_of_gt (y_exp_pos hx)
  exact hasDerivAt_eq ((hasDerivAt_y_exp hx).log hne) (by field_simp [hne])

/-- Critical (`α * β = 1`) power/radical tower fixed point `c^(1/α) * exp(x/α)`. -/
noncomputable def y_pow_crit (α c x : ℝ) : ℝ :=
  c ^ (1 / α) * Real.exp (x / α)

/-- Subcritical (`0 < α * β < 1`) algebraic power/radical tower fixed point. -/
noncomputable def y_pow_sub (α β c x : ℝ) : ℝ :=
  (c ^ (1 - α * β) + (1 - α * β) * x) ^ (β / (1 - α * β))

/-- Supercritical (`α * β > 1`) finite-time blowup power/radical tower fixed point. -/
noncomputable def y_pow_sup (α β c x : ℝ) : ℝ :=
  (c ^ (1 - α * β) - (α * β - 1) * x) ^ (-β / (α * β - 1))

/-- Initial value of the critical exponential regime `y_pow_crit α c 0 = c^(1/α)`. -/
theorem y_pow_crit_zero (α c : ℝ) : y_pow_crit α c 0 = c ^ (1 / α) := by
  simp [y_pow_crit]

/-- Exact derivative `y' = y / α` in the critical regime `α * β = 1`. -/
theorem hasDerivAt_y_pow_crit {α c x : ℝ} (hα : α ≠ 0) :
    HasDerivAt (y_pow_crit α c) (y_pow_crit α c x / α) x := by
  have hlin : HasDerivAt (fun t : ℝ => t / α) (1 / α) x := (hasDerivAt_id x).div_const α
  have hmul := hlin.exp.const_mul (c ^ (1 / α))
  exact hasDerivAt_fun_eq hmul (fun _ => rfl) (by unfold y_pow_crit; field_simp [hα])

/-- Exact fixed-point ODE `(y^α)' = y^α` in the critical regime `α * β = 1`. -/
theorem hasDerivAt_y_pow_crit_rpow {α c x : ℝ} (hα : 0 < α) (hc : 0 < c) :
    HasDerivAt (fun t => (y_pow_crit α c t) ^ α) ((y_pow_crit α c x) ^ α) x := by
  have hαne : α ≠ 0 := ne_of_gt hα
  have hypos : 0 < y_pow_crit α c x := mul_pos (Real.rpow_pos_of_pos hc _) (Real.exp_pos _)
  have hpow := (hasDerivAt_y_pow_crit (c := c) (x := x) hαne).rpow_const (p := α)
    (Or.inl (ne_of_gt hypos))
  refine hasDerivAt_eq hpow ?_
  have hmul : y_pow_crit α c x ^ (α - 1) * y_pow_crit α c x = y_pow_crit α c x ^ α := by
    rw [← Real.rpow_add_one (ne_of_gt hypos), sub_add_cancel]
  calc
    y_pow_crit α c x / α * α * y_pow_crit α c x ^ (α - 1)
        = y_pow_crit α c x ^ (α - 1) * y_pow_crit α c x := by field_simp [hαne]
    _ = y_pow_crit α c x ^ α := hmul

/-- Initial value `y_pow_sub α β c 0 = c ^ β` in the subcritical regime. -/
theorem y_pow_sub_zero {α β c : ℝ} (hc : 0 < c) (h : 1 - α * β ≠ 0) :
    y_pow_sub α β c 0 = c ^ β := by
  unfold y_pow_sub
  rw [mul_zero, add_zero, ← Real.rpow_mul (le_of_lt hc)]
  congr 1
  field_simp [h]

/-- Exact fixed-point ODE `(y^(1/β))' = y^α` in the subcritical regime `0 < α * β < 1`. -/
theorem hasDerivAt_y_pow_sub_ode {α β c x : ℝ} (hβ : 0 < β) (hsub : α * β < 1)
    (hbase : 0 < c ^ (1 - α * β) + (1 - α * β) * x) :
    HasDerivAt (fun t => (y_pow_sub α β c t) ^ (1 / β)) ((y_pow_sub α β c x) ^ α) x := by
  have h1 : 1 - α * β ≠ 0 := ne_of_gt (sub_pos.mpr hsub)
  have hβne : β ≠ 0 := ne_of_gt hβ
  have hlin : HasDerivAt (fun t : ℝ => c ^ (1 - α * β) + (1 - α * β) * t) (1 - α * β) x :=
    hasDerivAt_fun_eq
      ((hasDerivAt_const x (c ^ (1 - α * β))).add ((hasDerivAt_id x).const_mul (1 - α * β)))
      (fun _ => rfl) (by ring)
  have hy := hlin.rpow_const (p := β / (1 - α * β)) (Or.inl (ne_of_gt hbase))
  have hypos : 0 < y_pow_sub α β c x := Real.rpow_pos_of_pos hbase _
  have hcomp := hy.rpow_const (p := 1 / β) (Or.inl (ne_of_gt hypos))
  refine hasDerivAt_fun_eq hcomp (fun _ => rfl) ?_
  unfold y_pow_sub
  set B := c ^ (1 - α * β) + (1 - α * β) * x
  rw [← Real.rpow_mul (le_of_lt hbase), ← Real.rpow_mul (le_of_lt hbase)]
  have hβ1 : β * (1 / β - 1) = 1 - β := by field_simp [hβne]
  have hexp :
      β / (1 - α * β) - 1 + β / (1 - α * β) * (1 / β - 1) = β / (1 - α * β) * α := by
    rw [div_mul_eq_mul_div, hβ1]
    have hmul : (β / (1 - α * β) - 1 + (1 - β) / (1 - α * β)) * (1 - α * β) =
        (β / (1 - α * β) * α) * (1 - α * β) := by
      rw [add_mul, sub_mul, div_mul_cancel₀ _ h1, div_mul_cancel₀ _ h1,
        mul_right_comm (β / (1 - α * β)) α (1 - α * β), div_mul_cancel₀ _ h1]
      ring
    exact mul_right_cancel₀ h1 hmul
  calc
    (1 - α * β) * (β / (1 - α * β)) * B ^ (β / (1 - α * β) - 1) * (1 / β) *
        B ^ (β / (1 - α * β) * (1 / β - 1))
        = B ^ (β / (1 - α * β) - 1) * B ^ (β / (1 - α * β) * (1 / β - 1)) := by
          field_simp [h1, hβne]
    _ = B ^ (β / (1 - α * β) - 1 + β / (1 - α * β) * (1 / β - 1)) :=
          (Real.rpow_add hbase _ _).symm
    _ = B ^ (β / (1 - α * β) * α) := by rw [hexp]

/-- Initial value `y_pow_sup α β c 0 = c ^ β` in the supercritical blowup regime. -/
theorem y_pow_sup_zero {α β c : ℝ} (hc : 0 < c) (h : α * β - 1 ≠ 0) :
    y_pow_sup α β c 0 = c ^ β := by
  unfold y_pow_sup
  rw [mul_zero, sub_zero, ← Real.rpow_mul (le_of_lt hc)]
  congr 1
  field_simp [h]
  ring

/-- Exact fixed-point ODE `(y^(1/β))' = y^α` in the supercritical blowup regime `α * β > 1`. -/
theorem hasDerivAt_y_pow_sup_ode {α β c x : ℝ} (hβ : 0 < β) (hsup : 1 < α * β)
    (hbase : 0 < c ^ (1 - α * β) - (α * β - 1) * x) :
    HasDerivAt (fun t => (y_pow_sup α β c t) ^ (1 / β)) ((y_pow_sup α β c x) ^ α) x := by
  have h1 : α * β - 1 ≠ 0 := ne_of_gt (sub_pos.mpr hsup)
  have hβne : β ≠ 0 := ne_of_gt hβ
  have hlin : HasDerivAt (fun t : ℝ => c ^ (1 - α * β) - (α * β - 1) * t)
      (-(α * β - 1)) x :=
    hasDerivAt_fun_eq
      ((hasDerivAt_const x (c ^ (1 - α * β))).sub ((hasDerivAt_id x).const_mul (α * β - 1)))
      (fun _ => rfl) (by ring)
  have hy := hlin.rpow_const (p := -β / (α * β - 1)) (Or.inl (ne_of_gt hbase))
  have hypos : 0 < y_pow_sup α β c x := Real.rpow_pos_of_pos hbase _
  have hcomp := hy.rpow_const (p := 1 / β) (Or.inl (ne_of_gt hypos))
  refine hasDerivAt_fun_eq hcomp (fun _ => rfl) ?_
  unfold y_pow_sup
  set B := c ^ (1 - α * β) - (α * β - 1) * x
  rw [← Real.rpow_mul (le_of_lt hbase), ← Real.rpow_mul (le_of_lt hbase)]
  have hβ1 : (-β) * (1 / β - 1) = β - 1 := by field_simp [hβne]; ring
  have hexp :
      -β / (α * β - 1) - 1 + -β / (α * β - 1) * (1 / β - 1) = -β / (α * β - 1) * α := by
    rw [div_mul_eq_mul_div, hβ1]
    have hmul : (-β / (α * β - 1) - 1 + (β - 1) / (α * β - 1)) * (α * β - 1) =
        (-β / (α * β - 1) * α) * (α * β - 1) := by
      rw [add_mul, sub_mul, div_mul_cancel₀ _ h1, div_mul_cancel₀ _ h1,
        mul_right_comm (-β / (α * β - 1)) α (α * β - 1), div_mul_cancel₀ _ h1]
      ring
    exact mul_right_cancel₀ h1 hmul
  calc
    -(α * β - 1) * (-β / (α * β - 1)) * B ^ (-β / (α * β - 1) - 1) * (1 / β) *
        B ^ (-β / (α * β - 1) * (1 / β - 1))
        = B ^ (-β / (α * β - 1) - 1) * B ^ (-β / (α * β - 1) * (1 / β - 1)) := by
          field_simp [h1, hβne]
    _ = B ^ (-β / (α * β - 1) - 1 + -β / (α * β - 1) * (1 / β - 1)) :=
          (Real.rpow_add hbase _ _).symm
    _ = B ^ (-β / (α * β - 1) * α) := by rw [hexp]

/-- Exact linear fixed point `√c + x/2` of the square-root tower `(α, β) = (1, 1/2)`. -/
theorem y_pow_sqrt_linear (c x : ℝ) :
    y_pow_sub 1 (1 / 2) c x = Real.sqrt c + x / 2 := by
  unfold y_pow_sub
  have h1 : (1 : ℝ) - 1 * (1 / 2) = 1 / 2 := by norm_num
  have h2 : (1 / 2 : ℝ) / (1 / 2) = 1 := by norm_num
  rw [h1, h2, Real.rpow_one, Real.sqrt_eq_rpow]
  ring

/-- Alternating Sin–Cos tower conserved Hamiltonian `H(u, v) = cos u + sin v`. -/
theorem hasDerivAt_sin_cos_hamiltonian {u v : ℝ → ℝ} {x : ℝ}
    (hu : HasDerivAt u (Real.cos (v x)) x) (hv : HasDerivAt v (Real.sin (u x)) x) :
    HasDerivAt (fun t => Real.cos (u t) + Real.sin (v t)) 0 x :=
  hasDerivAt_fun_eq (hu.cos.add hv.sin) (fun _ => rfl) (by ring)

/-- Alternating Sinh–Cosh tower conserved Hamiltonian `H(u, v) = cosh u - sinh v`. -/
theorem hasDerivAt_sinh_cosh_hamiltonian {u v : ℝ → ℝ} {x : ℝ}
    (hu : HasDerivAt u (Real.cosh (v x)) x) (hv : HasDerivAt v (Real.sinh (u x)) x) :
    HasDerivAt (fun t => Real.cosh (u t) - Real.sinh (v t)) 0 x :=
  hasDerivAt_fun_eq (hu.cosh.sub hv.sinh) (fun _ => rfl) (by ring)

/-- Alternating Exp–Log tower conserved first integral `K(y, z) = y - (z - 1) * exp z`. -/
theorem hasDerivAt_exp_log_first_integral {y z : ℝ → ℝ} {x : ℝ}
    (hy : HasDerivAt y (y x * z x) x) (hz : HasDerivAt z (y x * Real.exp (-z x)) x) :
    HasDerivAt (fun t => y t - (z t - 1) * Real.exp (z t)) 0 x := by
  have hprod := (hz.sub_const 1).mul hz.exp
  refine hasDerivAt_fun_eq (hy.sub hprod) (fun _ => rfl) ?_
  have hcancel : Real.exp (z x) * Real.exp (-z x) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  calc
    y x * z x -
        (y x * Real.exp (-z x) * Real.exp (z x) +
          (z x - 1) * (Real.exp (z x) * (y x * Real.exp (-z x))))
        = y x * z x - y x * z x * (Real.exp (z x) * Real.exp (-z x)) := by ring
    _ = 0 := by rw [hcancel]; ring

/-- Exact entire `K_0 = 0` Exp–Log solution `y(x) = exp(x + 1 + exp x)`, `z(x) = 1 + exp x`. -/
theorem exp_log_entire_solution (x : ℝ) :
    let z : ℝ → ℝ := fun t => 1 + Real.exp t
    let y : ℝ → ℝ := fun t => Real.exp (t + 1 + Real.exp t)
    HasDerivAt y (y x * z x) x ∧
    HasDerivAt z (y x * Real.exp (-z x)) x ∧
    y x - (z x - 1) * Real.exp (z x) = 0 := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · have harg : HasDerivAt (fun t : ℝ => t + 1 + Real.exp t) (1 + Real.exp x) x :=
      hasDerivAt_fun_eq (((hasDerivAt_id x).add_const 1).add (Real.hasDerivAt_exp x))
        (fun _ => rfl) rfl
    exact harg.exp
  · have hz : HasDerivAt (fun t : ℝ => 1 + Real.exp t) (Real.exp x) x :=
      hasDerivAt_fun_eq ((hasDerivAt_const x (1 : ℝ)).add (Real.hasDerivAt_exp x))
        (fun _ => rfl) (by ring)
    refine hasDerivAt_eq hz ?_
    rw [← Real.exp_add]
    congr 1
    ring
  · have hmul : Real.exp x * Real.exp (1 + Real.exp x) = Real.exp (x + 1 + Real.exp x) := by
      rw [← Real.exp_add]
      congr 1
      ring
    linarith [hmul]

/-- Relativistic Lorentz radical `R_q(y) = √((1 - q) + q * y^2)`. -/
noncomputable def R_rel (q y : ℝ) : ℝ :=
  Real.sqrt ((1 - q) + q * y ^ 2)

/-- Unconjugated relativistic `s = -2` fixed point `√((1-q)/q) * csch(τ₀ - √(1-q) * x)`. -/
noncomputable def y_rel_csch (q τ₀ x : ℝ) : ℝ :=
  Real.sqrt ((1 - q) / q) / Real.sinh (τ₀ - Real.sqrt (1 - q) * x)

/-- Exact Lorentz factor along the `s = -2` `csch` fixed point: `R_q(y) = √(1-q) * coth(...)`. -/
theorem R_rel_of_csch {q τ₀ x : ℝ} (hq0 : 0 < q) (hq1 : q < 1)
    (harg : 0 < τ₀ - Real.sqrt (1 - q) * x) :
    R_rel q (y_rel_csch q τ₀ x) =
      Real.sqrt (1 - q) * Real.cosh (τ₀ - Real.sqrt (1 - q) * x) /
        Real.sinh (τ₀ - Real.sqrt (1 - q) * x) := by
  set u := τ₀ - Real.sqrt (1 - q) * x with hu
  have h1q : 0 < 1 - q := sub_pos.mpr hq1
  have hsh : 0 < Real.sinh u := Real.sinh_pos_iff.mpr harg
  have hch : 0 < Real.cosh u := Real.cosh_pos u
  have hshne : Real.sinh u ≠ 0 := ne_of_gt hsh
  have hrad : (1 - q) + q * (y_rel_csch q τ₀ x) ^ 2 =
      (Real.sqrt (1 - q) * Real.cosh u / Real.sinh u) ^ 2 := by
    unfold y_rel_csch
    rw [← hu]
    have hsq1 : Real.sqrt ((1 - q) / q) ^ 2 = (1 - q) / q :=
      Real.sq_sqrt (div_nonneg (le_of_lt h1q) (le_of_lt hq0))
    have hsq2 : Real.sqrt (1 - q) ^ 2 = 1 - q := Real.sq_sqrt (le_of_lt h1q)
    have hch2 : Real.cosh u ^ 2 = Real.sinh u ^ 2 + 1 := by
      linarith [Real.cosh_sq_sub_sinh_sq u]
    rw [div_pow, hsq1, div_pow, mul_pow, hsq2, hch2]
    field_simp [ne_of_gt hq0, hshne]
  unfold R_rel
  rw [hrad, Real.sqrt_sq]
  exact div_nonneg (mul_nonneg (Real.sqrt_nonneg _) (le_of_lt hch)) (le_of_lt hsh)

/-- Exact unconjugated relativistic `s = -2` ODE `y' = y * R_q(y)` for `y_rel_csch`. -/
theorem hasDerivAt_y_rel_csch_ode {q τ₀ x : ℝ} (hq0 : 0 < q) (hq1 : q < 1)
    (harg : 0 < τ₀ - Real.sqrt (1 - q) * x) :
    HasDerivAt (y_rel_csch q τ₀) (y_rel_csch q τ₀ x * R_rel q (y_rel_csch q τ₀ x)) x := by
  set u := τ₀ - Real.sqrt (1 - q) * x with hu
  have hsh : 0 < Real.sinh u := Real.sinh_pos_iff.mpr harg
  have hshne : Real.sinh u ≠ 0 := ne_of_gt hsh
  have hlin : HasDerivAt (fun t : ℝ => τ₀ - Real.sqrt (1 - q) * t) (-Real.sqrt (1 - q)) x :=
    hasDerivAt_fun_eq
      ((hasDerivAt_const x τ₀).sub ((hasDerivAt_id x).const_mul (Real.sqrt (1 - q))))
      (fun _ => rfl) (by ring)
  have hdiv := (hasDerivAt_const x (Real.sqrt ((1 - q) / q))).div hlin.sinh hshne
  refine hasDerivAt_fun_eq hdiv (fun _ => rfl) ?_
  rw [R_rel_of_csch hq0 hq1 harg]
  unfold y_rel_csch
  rw [← hu]
  field_simp [hshne]
  ring

/-- Unconjugated Construction A (`s = 1`) ODE `((1 - q) + q / y) * y' = y` from its quadrature. -/
theorem constrA_unconj_ode_of_quadrature {q : ℝ} {y : ℝ → ℝ} {y' x : ℝ}
    (hy : HasDerivAt y y' x) (hyne : y x ≠ 0)
    (hquad : HasDerivAt (fun t => (1 - q) * Real.log (y t) - q / y t) 1 x) :
    ((1 - q) + q / y x) * y' = y x := by
  have h1 := (hy.log hyne).const_mul (1 - q)
  have h2 := (hasDerivAt_const x q).div hy hyne
  have hdiff : HasDerivAt (fun t => (1 - q) * Real.log (y t) - q / y t)
      ((1 - q) * (y' / y x) - (0 * y x - q * y') / y x ^ 2) x :=
    hasDerivAt_fun_eq (h1.sub h2) (fun _ => rfl) rfl
  have heq : (1 - q) * (y' / y x) - (0 * y x - q * y') / y x ^ 2 = 1 :=
    hdiff.unique hquad
  have hmul : ((1 - q) * (y' / y x) - (0 * y x - q * y') / y x ^ 2) * y x = 1 * y x :=
    congrArg (fun v => v * y x) heq
  field_simp [hyne] at hmul ⊢
  linarith

/-! ## Section 2 — Ramanujan–Gauss Nested Integrals, Derivatives, & 5D Landen Towers -/

/-- Indexed linear Ramanujan tower solution `f_k(x) = (k + c) * (1 + α * x / 2)`. -/
noncomputable def ram_f (k c α x : ℝ) : ℝ :=
  (k + c) * (1 + α * x / 2)

/-- `k`-decoupled polynomial anchor `p_k(x) = (k + c)^2 + α * x + α^2 * x^2 / 4`. -/
noncomputable def ram_p (k c α x : ℝ) : ℝ :=
  (k + c) ^ 2 + α * x + α ^ 2 * x ^ 2 / 4

/-- Exact antiderivative `∫_0^x f_{k+1}(t) dt = (k + c + 1) * (x + α * x^2 / 4)`. -/
noncomputable def ram_int_f (k c α x : ℝ) : ℝ :=
  (k + c + 1) * (x + α * x ^ 2 / 4)

/-- Fundamental Theorem check: `(ram_int_f k c α)' = ram_f (k + 1) c α` and `ram_int_f 0 = 0`. -/
theorem hasDerivAt_ram_int_f (k c α x : ℝ) :
    HasDerivAt (ram_int_f k c α) (ram_f (k + 1) c α x) x ∧ ram_int_f k c α 0 = 0 := by
  refine ⟨?_, by simp [ram_int_f]⟩
  have hsq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * x) x := by
    simpa using hasDerivAt_pow 2 x
  have hinner := (hasDerivAt_id x).add ((hsq.const_mul α).div_const 4)
  have hmul := hinner.const_mul (k + c + 1)
  exact hasDerivAt_fun_eq hmul (fun _ => rfl) (by unfold ram_f; ring)

/-- Universal `k`-decoupled calculus Ramanujan identity:
    `f_k(x)^2 = p_k(x) + α * (k + c - 1) * ∫_0^x f_{k+1}(t) dt`. -/
theorem ram_k_decoupled_identity (k c α x : ℝ) :
    (ram_f k c α x) ^ 2 = ram_p k c α x + α * (k + c - 1) * ram_int_f k c α x := by
  unfold ram_f ram_p ram_int_f
  ring

/-- Calculus analogue of Ramanujan's famous `3`: `f_1(x) = 3(1 + x)` at `(k, c, α) = (1, 2, 2)`. -/
theorem ram_famous_three (x : ℝ) :
    ram_f 1 2 2 x = 3 * (1 + x) ∧
    ram_p 1 2 2 x = 9 + 2 * x + x ^ 2 ∧
    (3 * (1 + x)) ^ 2 = (9 + 2 * x + x ^ 2) + 4 * ram_int_f 1 2 2 x := by
  refine ⟨by unfold ram_f; ring, by unfold ram_p; ring, ?_⟩
  have h := ram_k_decoupled_identity 1 2 2 x
  unfold ram_f ram_p at h
  linarith

/-- Evaluation at `x = 0` recovers Ramanujan's classical nested radical `3`. -/
theorem ram_famous_three_at_zero : ram_f 1 2 2 0 = 3 := by
  unfold ram_f
  norm_num

/-- Constant Volterra continued-fraction fixed point `V_a(x) = (a^2 + 2x)^(-1/2)`. -/
noncomputable def V_const (a x : ℝ) : ℝ :=
  (a ^ 2 + 2 * x) ^ (-(1 / 2 : ℝ))

/-- Initial value `V_const a 0 = a⁻¹` for `a > 0`. -/
theorem V_const_zero {a : ℝ} (ha : 0 < a) : V_const a 0 = a⁻¹ := by
  unfold V_const
  rw [mul_zero, add_zero, ← Real.rpow_natCast a 2, ← Real.rpow_mul (le_of_lt ha)]
  norm_num
  rw [Real.rpow_neg_one]

/-- Exact Volterra continued-fraction ODE `V' = -V^3`. -/
theorem hasDerivAt_V_const {a x : ℝ} (h : 0 < a ^ 2 + 2 * x) :
    HasDerivAt (V_const a) (-(V_const a x ^ 3)) x := by
  have hlin : HasDerivAt (fun t : ℝ => a ^ 2 + 2 * t) 2 x :=
    hasDerivAt_fun_eq ((hasDerivAt_const x (a ^ 2)).add ((hasDerivAt_id x).const_mul 2))
      (fun _ => rfl) (by ring)
  have hpow := hlin.rpow_const (p := -(1 / 2 : ℝ)) (Or.inl (ne_of_gt h))
  refine hasDerivAt_fun_eq hpow (fun _ => rfl) ?_
  unfold V_const
  rw [← Real.rpow_natCast _ 3, ← Real.rpow_mul (le_of_lt h)]
  norm_num

/-- Reciprocal Volterra law `(1 / V_a)' = V_a`. -/
theorem hasDerivAt_inv_V_const {a x : ℝ} (h : 0 < a ^ 2 + 2 * x) :
    HasDerivAt (fun t => (V_const a t)⁻¹) (V_const a x) x := by
  have hVne : V_const a x ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos h _)
  exact hasDerivAt_fun_eq ((hasDerivAt_V_const h).inv hVne) (fun _ => rfl)
    (by field_simp [hVne])

/-- Alternating Volterra continued-fraction fixed point `V_{a, b}(x) = √(b / (a(ab + 2x)))`. -/
noncomputable def V_alt (a b x : ℝ) : ℝ :=
  Real.sqrt (b / (a * (a * b + 2 * x)))

/-- Initial value `V_alt a b 0 = a⁻¹` for `a, b > 0`. -/
theorem V_alt_zero {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : V_alt a b 0 = a⁻¹ := by
  unfold V_alt
  rw [mul_zero, add_zero]
  have hfrac : b / (a * (a * b)) = (a⁻¹) ^ 2 := by
    field_simp [ne_of_gt ha, ne_of_gt hb]
  rw [hfrac, Real.sqrt_sq (le_of_lt (inv_pos.mpr ha))]

/-- Exact alternating Volterra continued-fraction system `(1/V_{a,b})' = V_{b,a}`. -/
theorem hasDerivAt_V_alt_reciprocal {a b x : ℝ} (ha : 0 < a) (hb : 0 < b)
    (h : 0 < a * b + 2 * x) :
    HasDerivAt (fun t => (V_alt a b t)⁻¹) (V_alt b a x) x := by
  have h1 : HasDerivAt (fun t : ℝ => a * b + 2 * t) 2 x :=
    hasDerivAt_fun_eq ((hasDerivAt_const x (a * b)).add ((hasDerivAt_id x).const_mul 2))
      (fun _ => rfl) (by ring)
  have hlin : HasDerivAt (fun t : ℝ => a * (a * b + 2 * t) / b) (2 * a / b) x :=
    hasDerivAt_fun_eq ((h1.const_mul a).div_const b) (fun _ => rfl) (by ring)
  have hpos : 0 < a * (a * b + 2 * x) / b := div_pos (mul_pos ha h) hb
  have hsqrt := hasDerivAt_sqrt_comp hlin hpos
  refine hasDerivAt_fun_eq hsqrt ?_ ?_
  · intro t
    unfold V_alt
    rw [← Real.sqrt_inv, inv_div]
  · unfold V_alt
    have hsq : ((2 * a / b) / (2 * Real.sqrt (a * (a * b + 2 * x) / b))) ^ 2 =
        a / (b * (b * a + 2 * x)) := by
      rw [div_pow, mul_pow, Real.sq_sqrt (le_of_lt hpos)]
      field_simp [ne_of_gt ha, ne_of_gt hb, ne_of_gt h]
    have hnonneg : 0 ≤ (2 * a / b) / (2 * Real.sqrt (a * (a * b + 2 * x) / b)) :=
      div_nonneg (div_nonneg (by positivity) (le_of_lt hb)) (by positivity)
    rw [← hsq, Real.sqrt_sq hnonneg]

/-- Hyperbolic secant `sech x = (cosh x)⁻¹`. -/
noncomputable def sech (x : ℝ) : ℝ :=
  (Real.cosh x)⁻¹

/-- Gudermannian function `gd x = 2 * arctan (exp x) - π / 2`. -/
noncomputable def gd (x : ℝ) : ℝ :=
  2 * Real.arctan (Real.exp x) - Real.pi / 2

/-- Derivative of hyperbolic secant: `(sech x)' = -sech x * (sinh x / cosh x)`. -/
theorem hasDerivAt_sech (x : ℝ) :
    HasDerivAt sech (-sech x * (Real.sinh x / Real.cosh x)) x := by
  have hne : Real.cosh x ≠ 0 := ne_of_gt (Real.cosh_pos x)
  exact hasDerivAt_fun_eq ((Real.hasDerivAt_cosh x).inv hne) (fun _ => rfl)
    (by unfold sech; field_simp [hne])

/-- Exact Gudermannian integral relation `gd'(x) = sech x` with `gd 0 = 0`. -/
theorem hasDerivAt_gd (x : ℝ) : HasDerivAt gd (sech x) x ∧ gd 0 = 0 := by
  refine ⟨?_, ?_⟩
  · have h2 := ((Real.hasDerivAt_exp x).arctan.const_mul 2).sub_const (Real.pi / 2)
    refine hasDerivAt_fun_eq h2 (fun _ => rfl) ?_
    unfold sech
    rw [Real.cosh_eq, Real.exp_neg]
    have hexp : Real.exp x ≠ 0 := ne_of_gt (Real.exp_pos x)
    have hpos : 0 < 1 + Real.exp x ^ 2 := by positivity
    field_simp [hexp, ne_of_gt hpos]
    ring
  · unfold gd
    rw [Real.exp_zero, Real.arctan_one]
    ring

/-- Exact Gudermannian duality `cos (gd x) = sech x` (so `cos (∫_0^x sech) = sech x`). -/
theorem cos_gd_eq_sech (x : ℝ) : Real.cos (gd x) = sech x := by
  unfold gd sech
  rw [Real.cos_sub_pi_div_two, Real.sin_two_mul, Real.sin_arctan, Real.cos_arctan]
  have hpos : 0 < 1 + Real.exp x ^ 2 := by positivity
  have hexp : Real.exp x ≠ 0 := ne_of_gt (Real.exp_pos x)
  rw [Real.cosh_eq, Real.exp_neg]
  have hsq : Real.sqrt (1 + Real.exp x ^ 2) * Real.sqrt (1 + Real.exp x ^ 2) =
      1 + Real.exp x ^ 2 := Real.mul_self_sqrt (le_of_lt hpos)
  calc
    2 * (Real.exp x / Real.sqrt (1 + Real.exp x ^ 2)) * (1 / Real.sqrt (1 + Real.exp x ^ 2))
        = 2 * Real.exp x /
            (Real.sqrt (1 + Real.exp x ^ 2) * Real.sqrt (1 + Real.exp x ^ 2)) := by ring
    _ = 2 * Real.exp x / (1 + Real.exp x ^ 2) := by rw [hsq]
    _ = ((Real.exp x + (Real.exp x)⁻¹) / 2)⁻¹ := by
          field_simp [hexp, ne_of_gt hpos]
          ring

/-- Pantograph `2^k` strict supersolution quadratic inequality: `1 + 2u + 4u^2 < (1 + 2u)^2`. -/
theorem pantograph_supersol_strict_ineq {u : ℝ} (hu : 0 < u) :
    1 + 2 * u + 4 * u ^ 2 < (1 + 2 * u) ^ 2 := by
  nlinarith

/-- Pantograph `2^k` supersolution inequality `1 + 2u + 2u^2 ≤ (1 + 2u)^2` for `u ≥ 0`. -/
theorem pantograph_supersol_ineq {u : ℝ} (hu : 0 ≤ u) :
    1 + 2 * u + 2 * u ^ 2 ≤ (1 + 2 * u) ^ 2 := by
  nlinarith

/-- Strict supersolution radical contraction `√(1 + 2u + 4u^2) < 1 + 2u` for all `u > 0`. -/
theorem pantograph_supersol_sqrt_lt {u : ℝ} (hu : 0 < u) :
    Real.sqrt (1 + 2 * u + 4 * u ^ 2) < 1 + 2 * u := by
  rw [Real.sqrt_lt' (by linarith)]
  nlinarith

/-- Unconditional pantograph separation constant: `√7 < exp 1`, separating `g_min(1) < e`. -/
theorem sqrt_seven_lt_exp_one : Real.sqrt 7 < Real.exp 1 := by
  have he : (2.7 : ℝ) < Real.exp 1 := by
    linarith [Real.exp_one_gt_d9]
  have hsq : Real.sqrt 7 < 2.7 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  linarith

/-- Airy Riccati–Schrödinger equivalence: for `S = -ψ'/ψ`, `S' = S^2 - ψ''/ψ`
    (equivalently `S^2 - S' = ψ'' / ψ`). -/
theorem hasDerivAt_riccati_schrodinger {ψ ψ' : ℝ → ℝ} {ψ'' x : ℝ}
    (h1 : HasDerivAt ψ (ψ' x) x) (h2 : HasDerivAt ψ' ψ'' x) (hne : ψ x ≠ 0) :
    HasDerivAt (fun t => -(ψ' t / ψ t))
      ((-(ψ' x / ψ x)) ^ 2 - ψ'' / ψ x) x :=
  hasDerivAt_fun_eq (h2.div h1 hne).neg (fun _ => rfl) (by field_simp [hne]; ring)

/-- Logistic Fermi–Dirac first orbit function `f(x) = -c / (1 + exp (-c * x))`. -/
noncomputable def fd_f (c x : ℝ) : ℝ :=
  -c / (1 + Real.exp (-c * x))

/-- Logistic Fermi–Dirac partner function `g(x) = c / (1 + exp (c * x))`. -/
noncomputable def fd_g (c x : ℝ) : ℝ :=
  c / (1 + Real.exp (c * x))

/-- Fermi–Dirac period-2 orbit of `ℒ[f] = f'/f`: `f' = f * g` and `g' = g * f`. -/
theorem hasDerivAt_fermi_dirac_period2 (c x : ℝ) :
    HasDerivAt (fd_f c) (fd_f c x * fd_g c x) x ∧
    HasDerivAt (fd_g c) (fd_g c x * fd_f c x) x := by
  have h1pos : 0 < 1 + Real.exp (-c * x) := by positivity
  have h2pos : 0 < 1 + Real.exp (c * x) := by positivity
  have hcancel : Real.exp (c * x) * Real.exp (-(c * x)) = 1 := by
    rw [← Real.exp_add, add_neg_cancel, Real.exp_zero]
  refine ⟨?_, ?_⟩
  · have hlin : HasDerivAt (fun t : ℝ => -c * t) (-c) x :=
      hasDerivAt_fun_eq ((hasDerivAt_id x).const_mul (-c)) (fun _ => rfl) (by ring)
    have hden : HasDerivAt (fun t : ℝ => 1 + Real.exp (-c * t))
        (Real.exp (-c * x) * (-c)) x :=
      hasDerivAt_fun_eq ((hasDerivAt_const x (1 : ℝ)).add hlin.exp) (fun _ => rfl) (by ring)
    have hdiv := (hasDerivAt_const x (-c)).div hden (ne_of_gt h1pos)
    refine hasDerivAt_fun_eq hdiv (fun _ => rfl) ?_
    unfold fd_f fd_g
    field_simp [ne_of_gt h1pos, ne_of_gt h2pos]
    nlinarith [hcancel]
  · have hlin : HasDerivAt (fun t : ℝ => c * t) c x :=
      hasDerivAt_fun_eq ((hasDerivAt_id x).const_mul c) (fun _ => rfl) (by ring)
    have hden : HasDerivAt (fun t : ℝ => 1 + Real.exp (c * t)) (Real.exp (c * x) * c) x :=
      hasDerivAt_fun_eq ((hasDerivAt_const x (1 : ℝ)).add hlin.exp) (fun _ => rfl) (by ring)
    have hdiv := (hasDerivAt_const x c).div hden (ne_of_gt h2pos)
    refine hasDerivAt_fun_eq hdiv (fun _ => rfl) ?_
    unfold fd_f fd_g
    field_simp [ne_of_gt h1pos, ne_of_gt h2pos]
    nlinarith [hcancel]

/-- Gauss–Landen 2-isogeny modular map `landen ρ = 4 √ρ / (1 + √ρ)^2`. -/
noncomputable def landen (ρ : ℝ) : ℝ :=
  4 * Real.sqrt ρ / (1 + Real.sqrt ρ) ^ 2

/-- Exact 1-step Gauss–Landen CM transformation: `j = 1728` (`ρ = (3 - 2√2)^2`) maps
    identically to rational CM `j = 287496` (`ρ = 1/2`). -/
theorem landen_one_step_cm : landen ((3 - 2 * Real.sqrt 2) ^ 2) = 1 / 2 := by
  unfold landen
  have hlt : Real.sqrt 2 < 3 / 2 := by
    rw [Real.sqrt_lt' (by norm_num)]
    norm_num
  have hpos : 0 ≤ 3 - 2 * Real.sqrt 2 := by linarith
  have hne : 3 - 2 * Real.sqrt 2 ≠ 0 := by linarith
  rw [Real.sqrt_sq hpos]
  have hden : (1 + (3 - 2 * Real.sqrt 2)) ^ 2 = 8 * (3 - 2 * Real.sqrt 2) := by
    have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    nlinarith [hs]
  rw [hden]
  field_simp [hne]
  norm_num

/-- Exact Gauss–Landen contraction identity `1 - landen ρ = ((1 - √ρ) / (1 + √ρ))^2`. -/
theorem landen_error_contraction (ρ : ℝ) :
    1 - landen ρ = ((1 - Real.sqrt ρ) / (1 + Real.sqrt ρ)) ^ 2 := by
  unfold landen
  have hden : 1 + Real.sqrt ρ ≠ 0 := ne_of_gt (by positivity)
  field_simp [hden]
  ring

/-! ## Section 3 — Nested-Operator ODEs, Period-2 Symplectic Hamiltonians,
    & Relativistic Lorentz Conservation -/

/-- Universal Period-2 Symplectic Hamiltonian Conservation Theorem:
    if `G1' * y1' = y2`, `G2' * y2' = Ψ`, `K'(y2) = y2 * G2'`, and `U'(y1) = Ψ * G1'`,
    then `H(t) = K(y2 t) - U(y1 t)` has derivative `0` identically. -/
theorem hasDerivAt_period2_symplectic_hamiltonian
    {y1 y2 K U : ℝ → ℝ} {y1' y2' G1' G2' Ψ x : ℝ}
    (hy1 : HasDerivAt y1 y1' x) (hy2 : HasDerivAt y2 y2' x)
    (hK : HasDerivAt K (y2 x * G2') (y2 x)) (hU : HasDerivAt U (Ψ * G1') (y1 x))
    (hode1 : G1' * y1' = y2 x) (hode2 : G2' * y2' = Ψ) :
    HasDerivAt (fun t => K (y2 t) - U (y1 t)) 0 x := by
  have hc1 := hK.comp x hy2
  have hc2 := hU.comp x hy1
  refine hasDerivAt_fun_eq (hc1.sub hc2) (fun _ => rfl) ?_
  calc
    y2 x * G2' * y2' - Ψ * G1' * y1'
        = y2 x * (G2' * y2') - Ψ * (G1' * y1') := by ring
    _ = y2 x * Ψ - Ψ * y2 x := by rw [hode1, hode2]
    _ = 0 := by ring

/-- Construction A (`s = 1`) pure-quadratic period-2 Hamiltonian. -/
noncomputable def H_constrA (q y1 y2 : ℝ) : ℝ :=
  ((1 - q) / 2) * (y2 ^ 2 - y1 ^ 2) + q * (y2 - y1)

/-- Exact conservation of the Construction A quadratic Hamiltonian along the period-2 flow. -/
theorem hasDerivAt_H_constrA {q : ℝ} {y1 y2 : ℝ → ℝ} {y1' y2' x : ℝ}
    (hy1 : HasDerivAt y1 y1' x) (hy2 : HasDerivAt y2 y2' x)
    (h1ne : y1 x ≠ 0) (h2ne : y2 x ≠ 0)
    (hode1 : ((1 - q) + q / y1 x) * y1' = y2 x)
    (hode2 : ((1 - q) + q / y2 x) * y2' = y1 x) :
    HasDerivAt (fun t => H_constrA q (y1 t) (y2 t)) 0 x := by
  let K : ℝ → ℝ := fun u => ((1 - q) / 2) * u ^ 2 + q * u
  have hK : ∀ u : ℝ, u ≠ 0 → HasDerivAt K (u * ((1 - q) + q / u)) u := by
    intro u hu
    have hsq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * u) u := by
      simpa using hasDerivAt_pow 2 u
    have h := (hsq.const_mul ((1 - q) / 2)).add ((hasDerivAt_id u).const_mul q)
    exact hasDerivAt_fun_eq h (fun _ => rfl) (by field_simp [hu])
  have hmain := hasDerivAt_period2_symplectic_hamiltonian hy1 hy2
    (hK (y2 x) h2ne) (hK (y1 x) h1ne) hode1 hode2
  exact hasDerivAt_fun_eq hmain (fun t => by simp only [H_constrA, K]; ring) rfl

/-- Difference-of-squares factorization of `H_constrA` in `u_j = (1 - q) y_j + q`. -/
theorem H_constrA_diff_sq (q y1 y2 : ℝ) :
    2 * (1 - q) * H_constrA q y1 y2 =
      ((1 - q) * y2 + q) ^ 2 - ((1 - q) * y1 + q) ^ 2 := by
  unfold H_constrA
  ring

/-- Derivative of the relativistic Lorentz factor `R_rel q y = √((1 - q) + q y^2)`. -/
theorem hasDerivAt_R_rel {q y : ℝ} (hpos : 0 < (1 - q) + q * y ^ 2) :
    HasDerivAt (R_rel q) (q * y / R_rel q y) y := by
  have hsq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * y) y := by
    simpa using hasDerivAt_pow 2 y
  have hrad : HasDerivAt (fun t : ℝ => (1 - q) + q * t ^ 2) (q * (2 * y)) y :=
    hasDerivAt_fun_eq ((hasDerivAt_const y (1 - q)).add (hsq.const_mul q))
      (fun _ => rfl) (by ring)
  have h := hasDerivAt_sqrt_comp hrad hpos
  refine hasDerivAt_fun_eq h (fun _ => rfl) ?_
  unfold R_rel
  have hRne : Real.sqrt ((1 - q) + q * y ^ 2) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
  field_simp [hRne]

/-- Relativistic `s = -2` Lorentz-factor energy `H_{-2, q}(y1, y2) = (R_q(y2) - R_q(y1)) / q`. -/
noncomputable def H_rel (q y1 y2 : ℝ) : ℝ :=
  (R_rel q y2 - R_rel q y1) / q

/-- Exact Relativistic Lorentz-Factor Energy Conservation along `y1' = y2 * R_q(y1)`,
    `y2' = y1 * R_q(y2)`. -/
theorem hasDerivAt_H_rel {q : ℝ} {y1 y2 : ℝ → ℝ} {x : ℝ} (hq : q ≠ 0)
    (h1pos : 0 < (1 - q) + q * y1 x ^ 2) (h2pos : 0 < (1 - q) + q * y2 x ^ 2)
    (hy1 : HasDerivAt y1 (y2 x * R_rel q (y1 x)) x)
    (hy2 : HasDerivAt y2 (y1 x * R_rel q (y2 x)) x) :
    HasDerivAt (fun t => H_rel q (y1 t) (y2 t)) 0 x := by
  have hR1 := (hasDerivAt_R_rel h1pos).comp x hy1
  have hR2 := (hasDerivAt_R_rel h2pos).comp x hy2
  have hdiv := (hR2.sub hR1).div_const q
  refine hasDerivAt_fun_eq hdiv (fun _ => rfl) ?_
  have h1ne : R_rel q (y1 x) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h1pos)
  have h2ne : R_rel q (y2 x) ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr h2pos)
  field_simp [hq, h1ne, h2ne]
  ring

/-- Legendre modular `j`-invariant `j(η) = 256 (η^4 - η^2 + 1)^3 / (η^4 (η^2 - 1)^2)`
    of the genus-1 relativistic quadric-intersection curve `C_{q, E}`. -/
noncomputable def j_leg (η : ℝ) : ℝ :=
  256 * (η ^ 4 - η ^ 2 + 1) ^ 3 / (η ^ 4 * (η ^ 2 - 1) ^ 2)

/-- Lemniscatic CM locus `j_leg (1 / √2) = 1728` (Gaussian CM `ℤ[i]`). -/
theorem j_leg_inv_sqrt_two : j_leg (1 / Real.sqrt 2) = 1728 := by
  unfold j_leg
  have hs : (1 / Real.sqrt 2) ^ 2 = (1 / 2 : ℝ) := by
    rw [div_pow, one_pow, Real.sq_sqrt (by norm_num)]
  have h4 : (1 / Real.sqrt 2) ^ 4 = (1 / 4 : ℝ) := by
    calc
      (1 / Real.sqrt 2) ^ 4 = ((1 / Real.sqrt 2) ^ 2) ^ 2 := by ring
      _ = (1 / 2 : ℝ) ^ 2 := by rw [hs]
      _ = 1 / 4 := by norm_num
  rw [h4, hs]
  norm_num

/-- Dual lemniscatic CM locus `j_leg (√2) = 1728`. -/
theorem j_leg_sqrt_two : j_leg (Real.sqrt 2) = 1728 := by
  unfold j_leg
  have hs : Real.sqrt 2 ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
  have h4 : Real.sqrt 2 ^ 4 = (4 : ℝ) := by
    calc
      Real.sqrt 2 ^ 4 = (Real.sqrt 2 ^ 2) ^ 2 := by ring
      _ = 2 ^ 2 := by rw [hs]
      _ = 4 := by norm_num
  rw [h4, hs]
  norm_num

/-- Exact modular inversion symmetry `j_leg (η⁻¹) = j_leg η`. -/
theorem j_leg_inv {η : ℝ} (hη : η ≠ 0) : j_leg η⁻¹ = j_leg η := by
  unfold j_leg
  field_simp [hη]
  ring

/-- Weierstrass `g_3` invariant of the relativistic quadric-intersection curve `C_{q, E}`. -/
noncomputable def g3_rel (a qE : ℝ) : ℝ :=
  -((2 * a ^ 2 - qE ^ 2) * (4 * a ^ 2 + qE ^ 2) * (8 * a ^ 2 - qE ^ 2)) / 216

/-- Vanishing of `g3_rel` at both lemniscatic CM energy levels `qE^2 = 2a^2` and `qE^2 = 8a^2`. -/
theorem g3_rel_eq_zero_at_cm {a qE : ℝ}
    (h : qE ^ 2 = 2 * a ^ 2 ∨ qE ^ 2 = 8 * a ^ 2) : g3_rel a qE = 0 := by
  unfold g3_rel
  rcases h with h1 | h2
  · rw [h1]; ring
  · rw [h2]; ring

/-- Painlevé Surprise globally meromorphic solution `y(x) = E / (K * exp (-E * x) - 1)`
    of the period-2 exponential tower `y'' = (y')^2 / y + y * y'`. -/
noncomputable def y_painleve_surprise (E K x : ℝ) : ℝ :=
  E / (K * Real.exp (-E * x) - 1)

/-- First-order Riccati reduction `y' = y * (y + E)` for the Painlevé Surprise solution. -/
theorem hasDerivAt_y_painleve_surprise {E K x : ℝ} (hne : K * Real.exp (-E * x) - 1 ≠ 0) :
    HasDerivAt (y_painleve_surprise E K)
      (y_painleve_surprise E K x * (y_painleve_surprise E K x + E)) x := by
  have hlin : HasDerivAt (fun t : ℝ => -E * t) (-E) x :=
    hasDerivAt_fun_eq ((hasDerivAt_id x).const_mul (-E)) (fun _ => rfl) (by ring)
  have hden := (hlin.exp.const_mul K).sub_const 1
  have hdiv := (hasDerivAt_const x E).div hden hne
  refine hasDerivAt_fun_eq hdiv (fun _ => rfl) ?_
  unfold y_painleve_surprise
  have hne' : K * Real.exp (-(E * x)) - 1 ≠ 0 := by simpa [neg_mul] using hne
  rw [neg_mul]
  field_simp [hne']
  ring

/-- Second-order Painlevé Surprise ODE `y'' = (y')^2 / y + y * y'` verified via `HasDerivAt`. -/
theorem hasDerivAt_y_painleve_surprise_ode {E K x : ℝ} (hE : E ≠ 0)
    (hne : K * Real.exp (-E * x) - 1 ≠ 0) :
    let y := y_painleve_surprise E K
    let y' := fun t => y t * (y t + E)
    HasDerivAt y' ((y' x) ^ 2 / y x + y x * y' x) x := by
  dsimp only
  have hy := hasDerivAt_y_painleve_surprise hne
  have hyne : y_painleve_surprise E K x ≠ 0 := div_ne_zero hE hne
  exact hasDerivAt_fun_eq (hy.mul (hy.add_const E)) (fun _ => rfl)
    (by field_simp [hyne])

/-- Weierstrass `℘` conserved Hamiltonian `H(y, y') = (1/2) (y')^2 - 2 y^3 + (g2 / 2) y`. -/
noncomputable def H_weierstrass (g2 y y' : ℝ) : ℝ :=
  (1 / 2) * y' ^ 2 - 2 * y ^ 3 + (g2 / 2) * y

/-- Exact Hamiltonian conservation along Weierstrass's ODE `y'' = 6 y^2 - g2 / 2`. -/
theorem hasDerivAt_H_weierstrass {g2 : ℝ} {y y' : ℝ → ℝ} {x : ℝ}
    (h1 : HasDerivAt y (y' x) x) (h2 : HasDerivAt y' (6 * y x ^ 2 - g2 / 2) x) :
    HasDerivAt (fun t => H_weierstrass g2 (y t) (y' t)) 0 x := by
  have ha := (h2.pow 2).const_mul (1 / 2 : ℝ)
  have hb := (h1.pow 3).const_mul (2 : ℝ)
  have hc := h1.const_mul (g2 / 2)
  exact hasDerivAt_fun_eq ((ha.sub hb).add hc) (fun _ => rfl) (by ring)

/-- Exact derivative of the monotone period-3 global Lyapunov functional:
    `L' = Φ2' * Φ3(Q3) * (Q3 - Q3^*)`. -/
theorem hasDerivAt_period3_lyapunov
    {Q1 Q2 Q3 Φ2 Φ3 ΨΦ1 P : ℝ → ℝ} {Φ2' Q3_star x : ℝ}
    (hQ1 : HasDerivAt Q1 (Φ2 (Q2 x)) x)
    (hQ2 : HasDerivAt Q2 (Φ3 (Q3 x)) x)
    (hQ3 : HasDerivAt Q3 (ΨΦ1 (Q1 x)) x)
    (hΦ2 : HasDerivAt Φ2 Φ2' (Q2 x))
    (hP : HasDerivAt P (ΨΦ1 (Q1 x)) (Q1 x)) :
    HasDerivAt (fun t => Φ2 (Q2 t) * (Q3 t - Q3_star) - P (Q1 t))
      (Φ2' * Φ3 (Q3 x) * (Q3 x - Q3_star)) x := by
  have h1 := hΦ2.comp x hQ2
  have h2 := hQ3.sub_const Q3_star
  have h3 := hP.comp x hQ1
  exact hasDerivAt_fun_eq ((h1.mul h2).sub h3) (fun _ => rfl)
    (by simp only [Function.comp_apply]; ring)

/-- Non-negativity of the period-3 Lyapunov derivative when `Φ2' ≥ 0` and `Φ3` is increasing
    with `Φ3(Q3^*) = 0`. -/
theorem period3_lyapunov_deriv_nonneg {Φ3 : ℝ → ℝ} {Φ2' Q3_star q3 : ℝ}
    (hΦ2' : 0 ≤ Φ2') (hmono : StrictMono Φ3) (hzero : Φ3 Q3_star = 0) :
    0 ≤ Φ2' * Φ3 q3 * (q3 - Q3_star) := by
  have hprod : 0 ≤ Φ3 q3 * (q3 - Q3_star) := by
    rcases lt_trichotomy q3 Q3_star with hlt | rfl | hgt
    · have h1 : Φ3 q3 < 0 := hzero ▸ hmono hlt
      exact mul_nonneg_of_nonpos_of_nonpos (le_of_lt h1) (sub_nonpos.mpr (le_of_lt hlt))
    · simp [hzero]
    · have h1 : 0 < Φ3 q3 := hzero ▸ hmono hgt
      exact mul_nonneg (le_of_lt h1) (sub_nonneg.mpr (le_of_lt hgt))
  rw [mul_assoc]
  exact mul_nonneg hΦ2' hprod

/-- Strict equilibrium characterization of the period-3 Lyapunov wall:
    `Φ2' * Φ3(q3) * (q3 - Q3^*) = 0 ↔ q3 = Q3^*` whenever `Φ2' > 0` and `StrictMono Φ3`. -/
theorem period3_lyapunov_deriv_eq_zero_iff {Φ3 : ℝ → ℝ} {Φ2' Q3_star q3 : ℝ}
    (hΦ2' : 0 < Φ2') (hmono : StrictMono Φ3) (hzero : Φ3 Q3_star = 0) :
    Φ2' * Φ3 q3 * (q3 - Q3_star) = 0 ↔ q3 = Q3_star := by
  constructor
  · intro h
    rcases lt_trichotomy q3 Q3_star with hlt | heq | hgt
    · have h1 : Φ3 q3 < 0 := hzero ▸ hmono hlt
      have hpos : 0 < Φ2' * Φ3 q3 * (q3 - Q3_star) := by
        rw [mul_assoc]
        exact mul_pos hΦ2' (mul_pos_of_neg_of_neg h1 (sub_neg.mpr hlt))
      linarith
    · exact heq
    · have h1 : 0 < Φ3 q3 := hzero ▸ hmono hgt
      have hpos : 0 < Φ2' * Φ3 q3 * (q3 - Q3_star) := by
        rw [mul_assoc]
        exact mul_pos hΦ2' (mul_pos h1 (sub_pos.mpr hgt))
      linarith
  · intro heq
    rw [heq, sub_self, mul_zero]

/-! ## Section 4 — Infinite-Order 5D/7D Differential Series & `∞`-Jet Fixed-Point Manifolds -/

/-- 7D Dual Telescoping Commutator Identity in ANY non-commutative ring:
    if `L1 = [Φd, L0] = Φd * L0 - L0 * Φd`, then the Duhamel sum telescopes identically to
    `[Φd, L0^n] = Φd * L0^n - L0^n * Φd` for every `n : ℕ`. -/
theorem duhamel_telescoping_commutator {R : Type*} [Ring R] (L0 Φd : R) (n : ℕ) :
    ∑ j ∈ Finset.range n, L0 ^ j * (Φd * L0 - L0 * Φd) * L0 ^ (n - 1 - j) =
      Φd * L0 ^ n - L0 ^ n * Φd := by
  induction n with
  | zero => simp
  | succ k ih =>
    rw [Finset.sum_range_succ']
    have hshift :
        ∑ j ∈ Finset.range k, L0 ^ (j + 1) * (Φd * L0 - L0 * Φd) * L0 ^ (k - (j + 1)) =
        L0 * ∑ j ∈ Finset.range k, L0 ^ j * (Φd * L0 - L0 * Φd) * L0 ^ (k - 1 - j) := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => ?_
      have hsub : k - (j + 1) = k - 1 - j := by omega
      rw [hsub, pow_succ']
      noncomm_ring
    simp only [add_tsub_cancel_right, tsub_zero, pow_zero, one_mul]
    rw [hshift, ih, pow_succ']
    noncomm_ring

/-- Commutative Duhamel collapse: if `L0 * L1 = L1 * L0`, then for every `n ≥ 1`,
    `∑_{j=0}^{n-1} L0^j * L1 * L0^(n-1-j) = n * L0^(n-1) * L1`. -/
theorem duhamel_commuting_collapse {R : Type*} [Ring R] (L0 L1 : R)
    (hcomm : L0 * L1 = L1 * L0) {n : ℕ} (hn : 1 ≤ n) :
    ∑ j ∈ Finset.range n, L0 ^ j * L1 * L0 ^ (n - 1 - j) =
      (n : R) * (L0 ^ (n - 1) * L1) := by
  have hpow : ∀ m : ℕ, L1 * L0 ^ m = L0 ^ m * L1 := by
    intro m
    induction m with
    | zero => simp
    | succ k ih =>
      rw [pow_succ, ← mul_assoc, ih, mul_assoc, ← hcomm, ← mul_assoc]
  have hterm : ∀ j ∈ Finset.range n,
      L0 ^ j * L1 * L0 ^ (n - 1 - j) = L0 ^ (n - 1) * L1 := by
    intro j hj
    have hjlt : j ≤ n - 1 := by
      rw [Finset.mem_range] at hj
      omega
    rw [mul_assoc, hpow (n - 1 - j), ← mul_assoc, ← pow_add, add_tsub_cancel_of_le hjlt]
  rw [Finset.sum_congr rfl hterm, Finset.sum_const, Finset.card_range, nsmul_eq_mul]

/-- Exact relativistic `s = -2` Borel resolvent on `id`: `(x + R_q(x)) / (1 - q)`. -/
noncomputable def B_rel_id (q x : ℝ) : ℝ :=
  (x + R_rel q x) / (1 - q)

/-- Exact relativistic `s = -2` Borel resolvent on `x^2`:
    `(2(1 - q) + x^2 + 2x R_q(x)) / (1 - 4q)`. -/
noncomputable def B_rel_sq (q x : ℝ) : ℝ :=
  (2 * (1 - q) + x ^ 2 + 2 * x * R_rel q x) / (1 - 4 * q)

/-- Exact relativistic Borel identity `(1 - L_{-2, q}) B_rel_id = id`, i.e.,
    `B_rel_id' = (B_rel_id - x) / R_q(x)`. -/
theorem hasDerivAt_B_rel_id {q x : ℝ} (hq : q ≠ 1) (hpos : 0 < (1 - q) + q * x ^ 2) :
    HasDerivAt (B_rel_id q) ((B_rel_id q x - x) / R_rel q x) x := by
  have h1q : 1 - q ≠ 0 := sub_ne_zero.mpr hq.symm
  have hRne : R_rel q x ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
  have hRsq : R_rel q x ^ 2 = (1 - q) + q * x ^ 2 := Real.sq_sqrt (le_of_lt hpos)
  have h := ((hasDerivAt_id x).add (hasDerivAt_R_rel hpos)).div_const (1 - q)
  refine hasDerivAt_fun_eq h (fun _ => rfl) ?_
  unfold B_rel_id
  field_simp [h1q, hRne]
  nlinarith [hRsq]

/-- Exact relativistic Borel quadratic identity `(1 - L_{-2, q}) B_rel_sq = x^2`, i.e.,
    `B_rel_sq' = (B_rel_sq - x^2) / R_q(x)`. -/
theorem hasDerivAt_B_rel_sq {q x : ℝ} (hq : 1 - 4 * q ≠ 0) (hpos : 0 < (1 - q) + q * x ^ 2) :
    HasDerivAt (B_rel_sq q) ((B_rel_sq q x - x ^ 2) / R_rel q x) x := by
  have hRne : R_rel q x ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
  have hRsq : R_rel q x ^ 2 = (1 - q) + q * x ^ 2 := Real.sq_sqrt (le_of_lt hpos)
  have hsq : HasDerivAt (fun t : ℝ => t ^ 2) (2 * x) x := by
    simpa using hasDerivAt_pow 2 x
  have h2x : HasDerivAt (fun t : ℝ => 2 * t) 2 x :=
    hasDerivAt_fun_eq ((hasDerivAt_id x).const_mul 2) (fun _ => rfl) (by ring)
  have hprod := h2x.mul (hasDerivAt_R_rel hpos)
  have hnum := ((hasDerivAt_const x (2 * (1 - q))).add hsq).add hprod
  have h := hnum.div_const (1 - 4 * q)
  refine hasDerivAt_fun_eq h (fun _ => rfl) ?_
  unfold B_rel_sq
  rw [div_eq_div_iff hq hRne]
  have hmul :
      ((2 * (1 - q) + x ^ 2 + 2 * x * R_rel q x) / (1 - 4 * q) - x ^ 2) * (1 - 4 * q) =
      2 * (1 - q) + x ^ 2 + 2 * x * R_rel q x - x ^ 2 * (1 - 4 * q) := by
    rw [sub_mul, div_mul_cancel₀ _ hq]
  rw [hmul]
  field_simp [hRne]
  nlinarith [hRsq]

/-- Sophomore's Dream shift profile `sd_shift t = -t * log t`. -/
noncomputable def sd_shift (t : ℝ) : ℝ :=
  -t * Real.log t

/-- Evaluation at the saddle point `t = e⁻¹`: `sd_shift (exp (-1)) = exp (-1)`. -/
theorem sd_shift_at_exp_neg_one : sd_shift (Real.exp (-1)) = Real.exp (-1) := by
  unfold sd_shift
  rw [Real.log_exp]
  ring

/-- Derivative of the Sophomore's Dream shift profile `(-t * log t)' = -(log t + 1)`. -/
theorem hasDerivAt_sd_shift {t : ℝ} (ht : 0 < t) :
    HasDerivAt sd_shift (-(Real.log t + 1)) t :=
  hasDerivAt_fun_eq (((hasDerivAt_id t).neg).mul (Real.hasDerivAt_log (ne_of_gt ht)))
    (fun _ => rfl) (by simp only [Pi.neg_apply, id_eq]; field_simp [ne_of_gt ht]; ring)

/-- Sharp Sophomore's Dream Borel type `τ_B = e⁻¹`: `-t * log t ≤ exp (-1)` on `t > 0`. -/
theorem sd_shift_le_exp_neg_one {t : ℝ} (ht : 0 < t) :
    sd_shift t ≤ Real.exp (-1) := by
  unfold sd_shift
  have hu : 0 < Real.exp (-1) / t := div_pos (Real.exp_pos _) ht
  have hlog : Real.log (Real.exp (-1) / t) ≤ Real.exp (-1) / t - 1 :=
    Real.log_le_sub_one_of_pos hu
  rw [Real.log_div (ne_of_gt (Real.exp_pos _)) (ne_of_gt ht), Real.log_exp] at hlog
  have hmul := mul_le_mul_of_nonneg_left hlog (le_of_lt ht)
  have hcancel : t * (Real.exp (-1) / t - 1) = Real.exp (-1) - t := by
    field_simp [ne_of_gt ht]
  rw [hcancel] at hmul
  linarith

/-- Uniqueness of the Sophomore's Dream global maximum:
    `-t * log t = exp (-1) ↔ t = exp (-1)` on `t > 0`. -/
theorem sd_shift_eq_exp_neg_one_iff {t : ℝ} (ht : 0 < t) :
    sd_shift t = Real.exp (-1) ↔ t = Real.exp (-1) := by
  constructor
  · intro heq
    unfold sd_shift at heq
    have hu : 0 < Real.exp (-1) / t := div_pos (Real.exp_pos _) ht
    have hlog_eq : Real.log (Real.exp (-1) / t) = Real.exp (-1) / t - 1 := by
      rw [Real.log_div (ne_of_gt (Real.exp_pos _)) (ne_of_gt ht), Real.log_exp]
      field_simp [ne_of_gt ht]
      linarith
    have h1 : Real.exp (-1) / t = 1 := by
      by_contra hne
      have hlt := Real.log_lt_sub_one_of_pos hu hne
      linarith
    exact ((div_eq_one_iff_eq (ne_of_gt ht)).mp h1).symm
  · intro heq
    rw [heq]
    exact sd_shift_at_exp_neg_one

/-- Universal 5D Jet Fixed-Point Manifold: for any generator `Φ` with `Φ' ≠ 0`,
    `f(x) = exp (lam * Φ x)` solves `L_Φ f = (Φ')⁻¹ * f' = lam * f`. -/
theorem hasDerivAt_5d_jet_fixed_point {Φ : ℝ → ℝ} {Φ' lam x : ℝ}
    (hΦ : HasDerivAt Φ Φ' x) :
    HasDerivAt (fun t => Real.exp (lam * Φ t)) (lam * Φ' * Real.exp (lam * Φ x)) x :=
  hasDerivAt_eq (hΦ.const_mul lam).exp (by ring)

/-- Universal 5D Lie-derivative eigenvalue equation `(Φ')⁻¹ * f' = lam * f`. -/
theorem lie_deriv_5d_jet_eigenvalue {Φ : ℝ → ℝ} {Φ' lam x : ℝ} (hΦ' : Φ' ≠ 0) :
    Φ'⁻¹ * (lam * Φ' * Real.exp (lam * Φ x)) = lam * Real.exp (lam * Φ x) := by
  field_simp [hΦ']

/-- Euclidean `s = 0` jet fixed-point slice `exp (lam * (x - 1))`. -/
theorem hasDerivAt_5d_jet_euclidean (lam x : ℝ) :
    HasDerivAt (fun t : ℝ => Real.exp (lam * (t - 1)))
      (lam * Real.exp (lam * (x - 1))) x ∧
    Real.exp (lam * (1 - 1 : ℝ)) = 1 := by
  refine ⟨?_, by simp⟩
  have h := hasDerivAt_5d_jet_fixed_point (lam := lam) ((hasDerivAt_id x).sub_const 1)
  exact hasDerivAt_eq h (by simp only [id_eq]; ring)

/-- Construction A (`s = 1`) Gamma/Laguerre jet fixed-point kernel
    `f_{1, q; lam}(x) = x^(lam * q) * exp (lam * (1 - q) * (x - 1))`. -/
noncomputable def f_jet_constrA (q lam x : ℝ) : ℝ :=
  x ^ (lam * q) * Real.exp (lam * (1 - q) * (x - 1))

/-- Exact Construction A (`s = 1`) jet eigenfunction ODE
    `(x / ((1 - q) x + q)) * f'(x) = lam * f(x)` and normalization `f(1) = 1`. -/
theorem hasDerivAt_5d_jet_constrA {q lam x : ℝ} (hx : 0 < x) :
    HasDerivAt (f_jet_constrA q lam)
      (lam * ((1 - q) + q / x) * f_jet_constrA q lam x) x ∧
    f_jet_constrA q lam 1 = 1 := by
  refine ⟨?_, by simp [f_jet_constrA]⟩
  have h1 : HasDerivAt (fun t : ℝ => (1 - q) * (t - 1)) (1 - q) x :=
    hasDerivAt_fun_eq (((hasDerivAt_id x).sub_const 1).const_mul (1 - q))
      (fun _ => rfl) (by ring)
  have h2 : HasDerivAt (fun t : ℝ => q * Real.log t) (q / x) x :=
    hasDerivAt_fun_eq ((Real.hasDerivAt_log (ne_of_gt hx)).const_mul q)
      (fun _ => rfl) (by field_simp [ne_of_gt hx])
  have hΦ : HasDerivAt (fun t : ℝ => (1 - q) * (t - 1) + q * Real.log t)
      ((1 - q) + q / x) x :=
    hasDerivAt_fun_eq (h1.add h2) (fun _ => rfl) rfl
  have hexp := hasDerivAt_5d_jet_fixed_point (lam := lam) hΦ
  have heq : f_jet_constrA q lam =ᶠ[nhds x]
      (fun t : ℝ => Real.exp (lam * ((1 - q) * (t - 1) + q * Real.log t))) := by
    filter_upwards [lt_mem_nhds hx] with t ht
    unfold f_jet_constrA
    rw [Real.rpow_def_of_pos ht, ← Real.exp_add]
    congr 1
    ring
  refine hasDerivAt_eq (hexp.congr_of_eventuallyEq heq) ?_
  unfold f_jet_constrA
  rw [Real.rpow_def_of_pos hx, ← Real.exp_add]
  congr 2
  ring

/-- Harmonic `s = -1` jet fixed-point slice `((1 - q) + q * x) ^ (lam / q)`. -/
noncomputable def f_jet_harmonic (q lam x : ℝ) : ℝ :=
  ((1 - q) + q * x) ^ (lam / q)

/-- Exact harmonic `s = -1` jet eigenfunction ODE `((1 - q) + q * x) * f'(x) = lam * f(x)`. -/
theorem hasDerivAt_5d_jet_harmonic {q lam x : ℝ} (hq : q ≠ 0) (hbase : 0 < (1 - q) + q * x) :
    HasDerivAt (f_jet_harmonic q lam)
      ((lam / ((1 - q) + q * x)) * f_jet_harmonic q lam x) x ∧
    f_jet_harmonic q lam 1 = 1 := by
  refine ⟨?_, by unfold f_jet_harmonic; norm_num⟩
  have hlin : HasDerivAt (fun t : ℝ => (1 - q) + q * t) q x :=
    hasDerivAt_fun_eq ((hasDerivAt_const x (1 - q)).add ((hasDerivAt_id x).const_mul q))
      (fun _ => rfl) (by ring)
  have h := hlin.rpow_const (p := lam / q) (Or.inl (ne_of_gt hbase))
  refine hasDerivAt_fun_eq h (fun _ => rfl) ?_
  unfold f_jet_harmonic
  set B := (1 - q) + q * x
  have hBne : B ≠ 0 := ne_of_gt hbase
  have hmul : B ^ (lam / q - 1) * B = B ^ (lam / q) := by
    rw [← Real.rpow_add_one hBne, sub_add_cancel]
  calc
    q * (lam / q) * B ^ (lam / q - 1)
        = lam / B * (B ^ (lam / q - 1) * B) := by field_simp [hq, hBne]
    _ = lam / B * B ^ (lam / q) := by rw [hmul]

/-- Relativistic `s = -2` light-cone coordinate `lam_rel q x = (√q * x + R_q(x)) / (1 + √q)`. -/
noncomputable def lam_rel (q x : ℝ) : ℝ :=
  (Real.sqrt q * x + R_rel q x) / (1 + Real.sqrt q)

/-- Relativistic `s = -2` jet character `f_{-2, q; lam}(x) = lam_rel q x ^ (lam / √q)`. -/
noncomputable def f_jet_rel (q lam x : ℝ) : ℝ :=
  (lam_rel q x) ^ (lam / Real.sqrt q)

/-- Exact relativistic light-cone derivative `(lam_rel q)' = (√q / R_q(x)) * lam_rel q x`. -/
theorem hasDerivAt_lam_rel {q x : ℝ} (hq : 0 < q) (hpos : 0 < (1 - q) + q * x ^ 2) :
    HasDerivAt (lam_rel q) ((Real.sqrt q / R_rel q x) * lam_rel q x) x ∧
    lam_rel q 1 = 1 := by
  refine ⟨?_, ?_⟩
  · have hlin : HasDerivAt (fun t : ℝ => Real.sqrt q * t) (Real.sqrt q) x :=
      hasDerivAt_fun_eq ((hasDerivAt_id x).const_mul (Real.sqrt q)) (fun _ => rfl) (by ring)
    have h := (hlin.add (hasDerivAt_R_rel hpos)).div_const (1 + Real.sqrt q)
    refine hasDerivAt_fun_eq h (fun _ => rfl) ?_
    unfold lam_rel
    have hRne : R_rel q x ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
    have hden : 1 + Real.sqrt q ≠ 0 := ne_of_gt (by positivity)
    have hsq : Real.sqrt q * Real.sqrt q = q := Real.mul_self_sqrt (le_of_lt hq)
    have hqx : Real.sqrt q * (Real.sqrt q * x) = q * x := by rw [← mul_assoc, hsq]
    field_simp [hRne, hden]
    linarith [hqx]
  · unfold lam_rel R_rel
    have h1 : (1 - q) + q * (1 : ℝ) ^ 2 = 1 := by ring
    rw [h1, Real.sqrt_one]
    have hden : 1 + Real.sqrt q ≠ 0 := ne_of_gt (by positivity)
    field_simp [hden]
    ring

/-- Exact relativistic `s = -2` jet eigenfunction ODE `R_q(x) * f'(x) = lam * f(x)`
    and normalization `f(1) = 1`. -/
theorem hasDerivAt_5d_jet_relativistic {q lam x : ℝ} (hq : 0 < q)
    (hpos : 0 < (1 - q) + q * x ^ 2) (hlam : 0 < lam_rel q x) :
    HasDerivAt (f_jet_rel q lam) ((lam / R_rel q x) * f_jet_rel q lam x) x ∧
    f_jet_rel q lam 1 = 1 := by
  have ⟨hL, hL1⟩ := hasDerivAt_lam_rel hq hpos
  refine ⟨?_, by unfold f_jet_rel; rw [hL1, Real.one_rpow]⟩
  have hsqq : Real.sqrt q ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hq)
  have hRne : R_rel q x ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hpos)
  have h := hL.rpow_const (p := lam / Real.sqrt q) (Or.inl (ne_of_gt hlam))
  refine hasDerivAt_fun_eq h (fun _ => rfl) ?_
  unfold f_jet_rel
  have hmul : lam_rel q x ^ (lam / Real.sqrt q - 1) * lam_rel q x =
      lam_rel q x ^ (lam / Real.sqrt q) := by
    rw [← Real.rpow_add_one (ne_of_gt hlam), sub_add_cancel]
  calc
    Real.sqrt q / R_rel q x * lam_rel q x * (lam / Real.sqrt q) *
        lam_rel q x ^ (lam / Real.sqrt q - 1)
        = lam / R_rel q x * (lam_rel q x ^ (lam / Real.sqrt q - 1) * lam_rel q x) := by
          field_simp [hsqq, hRne]
    _ = lam / R_rel q x * lam_rel q x ^ (lam / Real.sqrt q) := by rw [hmul]

/-- Quantized `α → ∞` Mittag–Leffler phase-transition staircase `u_k = (k+1)^(k+1) / k^k`. -/
noncomputable def u_stair (k : ℕ) : ℝ :=
  ((k + 1 : ℝ) ^ (k + 1)) / ((k : ℝ) ^ k)

/-- First quantized staircase critical radius `u_1 = 4`. -/
theorem u_stair_one : u_stair 1 = 4 := by
  unfold u_stair
  norm_num

/-- Second quantized staircase critical radius `u_2 = 27 / 4`. -/
theorem u_stair_two : u_stair 2 = 27 / 4 := by
  unfold u_stair
  norm_num

/-- Third quantized staircase critical radius `u_3 = 256 / 27`. -/
theorem u_stair_three : u_stair 3 = 256 / 27 := by
  unfold u_stair
  norm_num

/-- Positivity of every staircase threshold `u_k > 0` for `k ≥ 1`. -/
theorem u_stair_pos {k : ℕ} (hk : 1 ≤ k) : 0 < u_stair k := by
  unfold u_stair
  have hkpos : (0 : ℝ) < k := Nat.cast_pos.mpr (by omega)
  positivity

/-- Strict monotonicity of the quantized Mittag–Leffler staircase: `u_k < u_{k+1}` (`k ≥ 1`). -/
theorem u_stair_strictMono {k : ℕ} (hk : 1 ≤ k) : u_stair k < u_stair (k + 1) := by
  unfold u_stair
  push_cast
  have hkpos : (0 : ℝ) < k := Nat.cast_pos.mpr (by omega)
  have hk1 : (0 : ℝ) < (k : ℝ) + 1 := by linarith
  have hk2 : (0 : ℝ) < (k : ℝ) + 2 := by linarith
  have hkk2 : (0 : ℝ) < (k : ℝ) * ((k : ℝ) + 2) := mul_pos hkpos hk2
  have h1 : (1 + 1 / ((k : ℝ) * ((k : ℝ) + 2))) ^ k ≤
      Real.exp (1 / ((k : ℝ) + 2)) := by
    have hstep : 1 + 1 / ((k : ℝ) * ((k : ℝ) + 2)) ≤
        Real.exp (1 / ((k : ℝ) * ((k : ℝ) + 2))) := by
      linarith [Real.add_one_le_exp (1 / ((k : ℝ) * ((k : ℝ) + 2)))]
    have hpow := pow_le_pow_left₀ (by positivity) hstep k
    rw [← Real.exp_nat_mul] at hpow
    have hmul : (k : ℝ) * (1 / ((k : ℝ) * ((k : ℝ) + 2))) = 1 / ((k : ℝ) + 2) := by
      field_simp [ne_of_gt hkpos, ne_of_gt hk2]
    rwa [hmul] at hpow
  have h2 : Real.exp (1 / ((k : ℝ) + 2)) ≤ ((k : ℝ) + 2) / ((k : ℝ) + 1) := by
    have hneg : 1 - 1 / ((k : ℝ) + 2) ≤ Real.exp (-(1 / ((k : ℝ) + 2))) := by
      linarith [Real.add_one_le_exp (-(1 / ((k : ℝ) + 2)))]
    have hsub : 1 - 1 / ((k : ℝ) + 2) = ((k : ℝ) + 1) / ((k : ℝ) + 2) := by
      field_simp [ne_of_gt hk2]
      ring
    rw [hsub, Real.exp_neg] at hneg
    have hinv := inv_anti₀ (div_pos hk1 hk2) hneg
    rw [inv_inv, inv_div] at hinv
    exact hinv
  have h3 : ((k : ℝ) + 2) / ((k : ℝ) + 1) < (((k : ℝ) + 2) / ((k : ℝ) + 1)) ^ 2 := by
    have hgt1 : (1 : ℝ) < ((k : ℝ) + 2) / ((k : ℝ) + 1) := (one_lt_div hk1).mpr (by linarith)
    nlinarith
  have hcomb : (1 + 1 / ((k : ℝ) * ((k : ℝ) + 2))) ^ k <
      (((k : ℝ) + 2) / ((k : ℝ) + 1)) ^ 2 :=
    lt_of_le_of_lt (le_trans h1 h2) h3
  have hrew : 1 + 1 / ((k : ℝ) * ((k : ℝ) + 2)) =
      ((k : ℝ) + 1) ^ 2 / ((k : ℝ) * ((k : ℝ) + 2)) := by
    field_simp [ne_of_gt hkpos, ne_of_gt hk2]
    ring
  rw [hrew, div_pow, div_pow] at hcomb
  rw [div_lt_div_iff₀ (pow_pos hkpos k) (pow_pos hk1 (k + 1))]
  have hden1 : 0 < ((k : ℝ) * ((k : ℝ) + 2)) ^ k := pow_pos hkk2 k
  have hden2 : 0 < ((k : ℝ) + 1) ^ 2 := pow_pos hk1 2
  rw [div_lt_div_iff₀ hden1 hden2] at hcomb
  have hcast : (k : ℝ) + 1 + 1 = (k : ℝ) + 2 := by ring
  rw [hcast]
  have hlhs : ((k : ℝ) + 1) ^ (k + 1) * ((k : ℝ) + 1) ^ (k + 1) =
      (((k : ℝ) + 1) ^ 2) ^ k * ((k : ℝ) + 1) ^ 2 := by
    rw [← pow_mul, ← pow_add, ← pow_add]
    congr 1
    omega
  have hrhs : ((k : ℝ) + 2) ^ (k + 1 + 1) * (k : ℝ) ^ k =
      ((k : ℝ) + 2) ^ 2 * ((k : ℝ) * ((k : ℝ) + 2)) ^ k := by
    rw [mul_pow]
    have hpow2 : ((k : ℝ) + 2) ^ (k + 1 + 1) = ((k : ℝ) + 2) ^ 2 * ((k : ℝ) + 2) ^ k := by
      rw [← pow_add]
      congr 1
      omega
    rw [hpow2]
    ring
  rw [hlhs, hrhs]
  exact hcomb

/-- Exact Mittag–Leffler tie-circle identity at `u = u_stair k`:
    exponential rates `k * log(u_k / k)` and `(k + 1) * log(u_k / (k + 1))` tie identically. -/
theorem u_stair_tie_identity {k : ℕ} (hk : 1 ≤ k) :
    (k : ℝ) * Real.log (u_stair k / (k : ℝ)) =
      ((k : ℝ) + 1) * Real.log (u_stair k / ((k : ℝ) + 1)) := by
  unfold u_stair
  have hkpos : (0 : ℝ) < k := Nat.cast_pos.mpr (by omega)
  have hk1 : (0 : ℝ) < (k : ℝ) + 1 := by linarith
  have hlhs : ((k + 1 : ℝ) ^ (k + 1) / (k : ℝ) ^ k) / (k : ℝ) =
      (((k : ℝ) + 1) / (k : ℝ)) ^ (k + 1) := by
    rw [div_pow, pow_succ (k : ℝ) k]
    field_simp [ne_of_gt hkpos]
  have hrhs : ((k + 1 : ℝ) ^ (k + 1) / (k : ℝ) ^ k) / ((k : ℝ) + 1) =
      (((k : ℝ) + 1) / (k : ℝ)) ^ k := by
    rw [div_pow, pow_succ ((k : ℝ) + 1) k]
    field_simp [ne_of_gt hkpos, ne_of_gt hk1]
  rw [hlhs, hrhs, Real.log_pow, Real.log_pow]
  push_cast
  ring

end Hyperops.Groups.Paper20RecursiveCalculus5D
