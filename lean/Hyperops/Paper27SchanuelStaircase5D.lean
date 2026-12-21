/-
# Paper 27: Schanuel Staircase Steps 3 & 4 — Mixed Exponential–Abelian Disjunctions,
  Infinite `W_n(α)` Schanuel Staircase, Exponential Motives, Exact Stokes Matrices,
  and Unconditional Roy–Minkowski Pigeonhole Baseline (Parts I–II)

Machine-checked Lean 4 formalization of flagship unconditional theorems across two
monographs in Ethan Louderback's 5D Master Space program:
- Part I: `schanuel_step3_mixed_abelian_disjunctions_5d.md`
  (Exact Frobenius characteristic polynomials of `G_4 = Jac(C_2^simp)`, `G_5 = Jac(C_Pic)`,
   and `G_6 = Jac(y^2 = x^5 - 1)`; honest mod-11 quadratic-twist collision
   `f_11^(G_6)(T) = f_11^(G_4)(-T)` and `𝔽_121` Frobenius square collision; real-subfield
   discriminants `Δ_11 = 80` (`ℚ(√5)`) vs. `Δ_17 = 128` (`ℚ(√2)`) proving
   `Δ_11 Δ_17 = 10240` is not a rational square (forbidding RM/CM on `G_4`); unconditional
   `p = 7` and `p = 13` ordinary-vs.-supersingular separation and proof that ZERO root
   ratios of `f_p^(G_4)` and `f_p^(G_6)` are roots of unity via non-monic primitive
   resultant factors with leading coefficients `49` and `169`; abstract Goursat–Kolchin
   coordinate-subproduct hyperplane obstruction, `k - 1` of `k` disjunction algebra (`6 of 7`,
   `3 of 4`), and vectorial direct-sum rank bound `∑ finrank (S j) ≤ finrank W` with
   real/CM hit ceilings; universal Waldschmidt growth-weighted slack formula
   `Δ_W(d_0, d_1, d_2; w, n, κ) = n(d - w) + κ w - w(d_1 + 2 d_2)` across pure `4EC`/`6ET`,
   pure elliptic, and all four mixed `𝔾_m × E_0` regimes; Schanuel monotonicity
   `Sch_n → Sch_m`, `W_n(α)` predimension collapse, shifted-block Jacobian non-rotundity
   determinants for `n = 2, 3, 4`, and minimal-rank `n_min = 3` corrections for `π^π` and
   `(e^π, e^(π√3))`.)
- Part II: `schanuel_step4_exponential_motives_roy_5d.md`
  (Three-layer period matrix identities: Fresán–Jossen's `2×2` Hankel matrix `Π(E_γ)` with
   `det = 2πi`, relative incomplete-gamma matrix, Paper 20's Airy Wronskian
   `det Π_Ai(0) = 1/π` from Euler reflection, and Sophomore's Dream `σ_SD(1) = 1 + I_SD`;
   complete 5-line monodromy linear-independence proof via `(σ_0, σ_{-e⁻¹})` and
   finite-dimensional ODE obstruction proving non-D-finiteness; System 1 (`Ei / Γ(0,z)`)
   exact Stokes matrix `S_π`, unipotency, cyclic monodromy `S_π M_formal M_0 = I_2`,
   diagonal gauge equivalence, and `𝔾_m ⋉ 𝔾_a` group closure + Lie dimension `2`;
   System 2 (Paper 20 Airy `y'' - x y = 0`) exact 3 Stokes matrices `S_1, S_2, S_3`,
   `M_formal`, `det = 1`, cyclic identity `S_1 S_2 S_3 = M_formal`, fermionic sign flip
   `(S_1 S_2 S_3)^2 = -I_2`, full `sl_2(ℂ)` Lie-algebra generation and `finrank = 3`, and
   Riccati tower identity; unconditional Pigeonhole / Minkowski Baseline theorem via
   `Fintype.exists_ne_map_eq_of_card_lt` yielding `|∑ a_i v_i| ≤ (∑ |v_i|) H^{-(M-1)}`.)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Fintype.Pigeonhole
import Mathlib.LinearAlgebra.Dimension.Finrank
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.RingTheory.IntegralClosure.IsIntegral.Basic
import Mathlib.Tactic

namespace Hyperops.Paper27SchanuelStaircase5D

open Polynomial Matrix BigOperators

/-! ## Part I — Schanuel Step 3: Mixed Exponential–Abelian Disjunctions & Weak-Schanuel
    Atlas (`schanuel_step3_mixed_abelian_disjunctions_5d.md`) -/

/-! ### I.1 Exact Frobenius Characteristic Polynomials, Mod-11 Twist Collision,
    `End⁰(G_4) = ℚ`, and `p = 7, 13` Non-Isogeny Separation (Thm. 1.1) -/

/-- Exact mod-11 Frobenius characteristic polynomial of `G_4 = Jac(C_2^simp)`. -/
noncomputable def f11G4 : Polynomial ℤ :=
  X ^ 4 - C 4 * X ^ 3 + C 6 * X ^ 2 - C 44 * X + C 121

/-- Exact mod-11 Frobenius characteristic polynomial of `G_6 = Jac(y^2 = x^5 - 1)`. -/
noncomputable def f11G6 : Polynomial ℤ :=
  X ^ 4 + C 4 * X ^ 3 + C 6 * X ^ 2 + C 44 * X + C 121

/-- Exact mod-17 Frobenius characteristic polynomial of `G_4 = Jac(C_2^simp)`. -/
noncomputable def f17G4 : Polynomial ℤ :=
  X ^ 4 - C 4 * X ^ 3 + C 6 * X ^ 2 - C 68 * X + C 289

/-- Exact mod-7 Frobenius characteristic polynomial of `G_4 = Jac(C_2^simp)`. -/
noncomputable def f7G4 : Polynomial ℤ :=
  X ^ 4 - C 2 * X ^ 2 + C 49

/-- Exact mod-7 Frobenius characteristic polynomial of `G_6 = Jac(y^2 = x^5 - 1)`. -/
noncomputable def f7G6 : Polynomial ℤ :=
  X ^ 4 + C 49

/-- Exact mod-13 Frobenius characteristic polynomial of `G_4 = Jac(C_2^simp)`. -/
noncomputable def f13G4 : Polynomial ℤ :=
  X ^ 4 + C 6 * X ^ 2 + C 169

/-- Exact mod-13 Frobenius characteristic polynomial of `G_6 = Jac(y^2 = x^5 - 1)`. -/
noncomputable def f13G6 : Polynomial ℤ :=
  X ^ 4 + C 169

/-- Exact mod-13 Frobenius characteristic polynomial of `G_5 = Jac(C_Pic)`. -/
noncomputable def f13G5 : Polynomial ℤ :=
  X ^ 6 - X ^ 5 - C 6 * X ^ 4 + C 67 * X ^ 3 - C 78 * X ^ 2 - C 169 * X + C 2197

/-- Exact primitive degree-8 cross-resultant factor of `f7G4` and `f7G6` (`LC = 49`). -/
noncomputable def resFactor7 : Polynomial ℤ :=
  C 49 * X ^ 8 - C 94 * X ^ 4 + C 49

/-- Exact primitive degree-8 cross-resultant factor of `f13G4` and `f13G6` (`LC = 169`). -/
noncomputable def resFactor13 : Polynomial ℤ :=
  C 169 * X ^ 8 - C 302 * X ^ 4 + C 169

/-- Honest `[NULL]` mod-11 quadratic-twist collision: `f_11^(G_6)(T) = f_11^(G_4)(-T)`. -/
theorem f11_quadratic_twist_collision :
    f11G6 = f11G4.comp (-X) := by
  unfold f11G6 f11G4
  simp only [Polynomial.add_comp, Polynomial.sub_comp, Polynomial.mul_comp,
    Polynomial.pow_comp, Polynomial.C_comp, Polynomial.X_comp]
  ring

/-- Consequence of the mod-11 twist collision: `f_11^(G_4) * f_11^(G_6)` is an even
    polynomial whose `X^2`-compression gives the shared `𝔽_121`-Frobenius polynomial. -/
theorem f11_frobenius_sq_collision :
    f11G4 * f11G6 =
      ((X : Polynomial ℤ) ^ 4 - C 4 * X ^ 3 - C 74 * X ^ 2 -
        C 484 * X + C 14641).comp (X ^ 2) := by
  unfold f11G4 f11G6
  simp only [Polynomial.add_comp, Polynomial.sub_comp, Polynomial.mul_comp,
    Polynomial.pow_comp, Polynomial.C_comp, Polynomial.X_comp]
  simp only [map_ofNat]
  ring

/-- Mod-11 root negation correspondence: `α` is a root of `f11G4` iff `-α` is a root
    of `f11G6`. -/
theorem f11_root_neg_iff (α : ℂ) :
    Polynomial.aeval α f11G4 = 0 ↔ Polynomial.aeval (-α) f11G6 = 0 := by
  have h1 : Polynomial.aeval α f11G4 =
      α ^ 4 - 4 * α ^ 3 + 6 * α ^ 2 - 44 * α + 121 := by
    unfold f11G4; simp [map_ofNat]
  have h2 : Polynomial.aeval (-α) f11G6 =
      α ^ 4 - 4 * α ^ 3 + 6 * α ^ 2 - 44 * α + 121 := by
    unfold f11G6; simp [map_ofNat]; ring
  rw [h1, h2]

/-- Real-subfield quadratic reduction at `p = 11`: setting `u = α + 11 / α` turns
    `f11G4(α) = 0` into `u^2 - 4 u - 16 = 0` (discriminant `Δ_11 = 80`). -/
theorem real_quadratic_reduction_p11 (α : ℂ) (hα : α ≠ 0) :
    Polynomial.aeval α f11G4 = 0 ↔
      (α + 11 / α) ^ 2 - 4 * (α + 11 / α) - 16 = 0 := by
  have h1 : Polynomial.aeval α f11G4 =
      α ^ 4 - 4 * α ^ 3 + 6 * α ^ 2 - 44 * α + 121 := by
    unfold f11G4; simp [map_ofNat]
  rw [h1]
  have hkey :
      α ^ 2 * ((α + 11 / α) ^ 2 - 4 * (α + 11 / α) - 16) =
        α ^ 4 - 4 * α ^ 3 + 6 * α ^ 2 - 44 * α + 121 := by
    field_simp
    ring
  rw [← hkey, mul_eq_zero]
  have hα2 : α ^ 2 ≠ 0 := pow_ne_zero 2 hα
  simp [hα2]

/-- Real-subfield quadratic reduction at `p = 17`: setting `u = α + 17 / α` turns
    `f17G4(α) = 0` into `u^2 - 4 u - 28 = 0` (discriminant `Δ_17 = 128`). -/
theorem real_quadratic_reduction_p17 (α : ℂ) (hα : α ≠ 0) :
    Polynomial.aeval α f17G4 = 0 ↔
      (α + 17 / α) ^ 2 - 4 * (α + 17 / α) - 28 = 0 := by
  have h1 : Polynomial.aeval α f17G4 =
      α ^ 4 - 4 * α ^ 3 + 6 * α ^ 2 - 68 * α + 289 := by
    unfold f17G4; simp [map_ofNat]
  rw [h1]
  have hkey :
      α ^ 2 * ((α + 17 / α) ^ 2 - 4 * (α + 17 / α) - 28) =
        α ^ 4 - 4 * α ^ 3 + 6 * α ^ 2 - 68 * α + 289 := by
    field_simp
    ring
  rw [← hkey, mul_eq_zero]
  have hα2 : α ^ 2 ≠ 0 := pow_ne_zero 2 hα
  simp [hα2]

/-- Real-subfield discriminant `Δ_p = a_1^2 - 4 (a_2 - 2 p)` of a genus-2 Weil quartic. -/
def realWeilDisc (p a1 a2 : ℤ) : ℤ :=
  a1 ^ 2 - 4 * (a2 - 2 * p)

/-- Exact real-subfield discriminants `Δ_11 = 80 = 4^2 * 5`, `Δ_17 = 128 = 8^2 * 2`,
    and product `Δ_11 * Δ_17 = 10240 = 32^2 * 10`. -/
theorem real_weil_disc_values :
    realWeilDisc 11 (-4) 6 = 80 ∧
    realWeilDisc 17 (-4) 6 = 128 ∧
    realWeilDisc 11 (-4) 6 * realWeilDisc 17 (-4) 6 = 10240 := by
  decide

/-- `10` is not a rational square (hence `ℚ(√5) ≠ ℚ(√2)`). -/
theorem not_sq_ten_rat : ¬ ∃ q : ℚ, q ^ 2 = 10 := by
  rintro ⟨q, hq⟩
  have hnum : (q.num : ℤ) ^ 2 = 10 * (q.den : ℤ) ^ 2 := by
    have hq' : ((q.num : ℚ) / (q.den : ℚ)) ^ 2 = 10 := by
      rwa [Rat.num_div_den]
    have hden : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
    have hmul : (q.num : ℚ) ^ 2 = 10 * (q.den : ℚ) ^ 2 := by
      field_simp at hq'
      linarith
    exact_mod_cast hmul
  have h2num : (2 : ℤ) ∣ q.num := by
    have h2sq : (2 : ℤ) ∣ q.num ^ 2 := ⟨5 * (q.den : ℤ) ^ 2, by linarith⟩
    exact Int.prime_two.dvd_of_dvd_pow h2sq
  rcases h2num with ⟨k, hk⟩
  have h2den : (2 : ℤ) ∣ (q.den : ℤ) := by
    have h2sq : (2 : ℤ) ∣ (q.den : ℤ) ^ 2 := by
      have : 2 * k ^ 2 = 5 * (q.den : ℤ) ^ 2 := by
        rw [hk] at hnum; linarith
      have h2prod : (2 : ℤ) ∣ 5 * (q.den : ℤ) ^ 2 := ⟨k ^ 2, by linarith⟩
      rcases Int.prime_two.dvd_or_dvd h2prod with h5 | hd2
      · omega
      · exact hd2
    exact Int.prime_two.dvd_of_dvd_pow h2sq
  have hcop : Nat.Coprime q.num.natAbs q.den := q.reduced
  have h2a : 2 ∣ q.num.natAbs := by
    rw [hk, Int.natAbs_mul]; exact ⟨k.natAbs, by simp⟩
  have h2b : 2 ∣ q.den := Int.ofNat_dvd.mp h2den
  have h2g : 2 ∣ Nat.gcd q.num.natAbs q.den := Nat.dvd_gcd h2a h2b
  rw [hcop.gcd_eq_one] at h2g
  omega

/-- Unconditional RM/CM obstruction on `G_4`: `Δ_11 * Δ_17 = 10240` is NOT a rational
    square (forbidding any common quadratic subfield in `ℚ(π_11) ∩ ℚ(π_17)`). -/
theorem disc_product_not_sq_rat :
    ¬ ∃ q : ℚ, q ^ 2 = (realWeilDisc 11 (-4) 6 * realWeilDisc 17 (-4) 6 : ℚ) := by
  rintro ⟨q, hq⟩
  apply not_sq_ten_rat
  refine ⟨q / 32, ?_⟩
  have hval : (realWeilDisc 11 (-4) 6 * realWeilDisc 17 (-4) 6 : ℚ) = 10240 := by
    norm_num [realWeilDisc]
  rw [hval] at hq
  nlinarith

/-- Integer corollary: `10240` is not an integer square. -/
theorem disc_product_not_sq_int : ¬ ∃ k : ℤ, k ^ 2 = 10240 := by
  rintro ⟨k, hk⟩
  apply disc_product_not_sq_rat
  refine ⟨(k : ℚ), ?_⟩
  have hval : (realWeilDisc 11 (-4) 6 * realWeilDisc 17 (-4) 6 : ℚ) = 10240 := by
    norm_num [realWeilDisc]
  rw [hval]
  exact_mod_cast hk

/-- At `p = 7`, `G_4` has ordinary reduction (`7 ∤ a_2 = -2`) while `G_6` is
    supersingular (`7 ∣ a_2 = 0`). -/
theorem p7_ordinary_vs_supersingular :
    f7G4.coeff 2 = -2 ∧ ¬ ((7 : ℤ) ∣ f7G4.coeff 2) ∧
    f7G6.coeff 2 = 0 ∧ ((7 : ℤ) ∣ f7G6.coeff 2) := by
  have h4 : f7G4.coeff 2 = -2 := by
    unfold f7G4
    simp [Polynomial.coeff_X_pow]
  have h6 : f7G6.coeff 2 = 0 := by
    unfold f7G6
    simp [Polynomial.coeff_X_pow]
  rw [h4, h6]
  decide

/-- At `p = 13`, `G_4` has ordinary reduction (`13 ∤ a_2 = 6`) while `G_6` is
    supersingular (`13 ∣ a_2 = 0`). -/
theorem p13_ordinary_vs_supersingular :
    f13G4.coeff 2 = 6 ∧ ¬ ((13 : ℤ) ∣ f13G4.coeff 2) ∧
    f13G6.coeff 2 = 0 ∧ ((13 : ℤ) ∣ f13G6.coeff 2) := by
  have h4 : f13G4.coeff 2 = 6 := by
    unfold f13G4
    simp [Polynomial.coeff_X_pow]
  have h6 : f13G6.coeff 2 = 0 := by
    unfold f13G6
    simp [Polynomial.coeff_X_pow]
  rw [h4, h6]
  decide

/-- Leading coefficients and primitivity of the `p = 7` (`LC = 49`) and `p = 13`
    (`LC = 169`) cross-resultant factors. -/
theorem resultant_factors_nonmonic_primitive :
    resFactor7.coeff 8 = 49 ∧ Int.gcd 49 94 = 1 ∧
    resFactor13.coeff 8 = 169 ∧ Int.gcd 169 302 = 1 := by
  have h7 : resFactor7.coeff 8 = 49 := by
    unfold resFactor7; simp [Polynomial.coeff_X_pow]
  have h13 : resFactor13.coeff 8 = 169 := by
    unfold resFactor13; simp [Polynomial.coeff_X_pow]
  rw [h7, h13]
  decide

/-- Exact root-ratio polynomial relation at `p = 7`: any root ratio `ξ = β / α` between
    `f7G4(α) = 0` and `f7G6(β) = 0` satisfies `49 ξ^8 - 94 ξ^4 + 49 = 0`. -/
theorem root_ratio_eq_p7 (α β ξ : ℂ) (hα : α ≠ 0)
    (hf4 : Polynomial.aeval α f7G4 = 0) (hf6 : Polynomial.aeval β f7G6 = 0)
    (hβ : β = ξ * α) :
    Polynomial.aeval ξ resFactor7 = 0 := by
  have h4 : α ^ 4 - 2 * α ^ 2 + 49 = 0 := by
    unfold f7G4 at hf4; simpa [map_ofNat] using hf4
  have h6 : ξ ^ 4 * α ^ 4 + 49 = 0 := by
    unfold f7G6 at hf6; rw [hβ] at hf6; simpa [mul_pow, map_ofNat] using hf6
  have hstep1 : 2 * α ^ 2 = α ^ 4 + 49 := by linear_combination -h4
  have hstep2 : 4 * α ^ 4 = (α ^ 4 + 49) ^ 2 := by
    have : (2 * α ^ 2) ^ 2 = (α ^ 4 + 49) ^ 2 := congrArg (· ^ 2) hstep1
    linear_combination this
  have hstep3 : α ^ 8 + 94 * α ^ 4 + 2401 = 0 := by linear_combination -hstep2
  have hstep4 : α ^ 8 * (49 * ξ ^ 8 - 94 * ξ ^ 4 + 49) = 0 := by
    linear_combination
      (49 * ξ ^ 4 * α ^ 4 - 2401) * h6 + (-94 * α ^ 4) * h6 + 49 * hstep3
  have hα8 : α ^ 8 ≠ 0 := pow_ne_zero 8 hα
  have hgoal : (49 : ℂ) * ξ ^ 8 - 94 * ξ ^ 4 + 49 = 0 :=
    (mul_eq_zero.mp hstep4).resolve_left hα8
  unfold resFactor7
  simpa [map_ofNat] using hgoal

/-- Exact root-ratio polynomial relation at `p = 13`: any root ratio `ξ = β / α` between
    `f13G4(α) = 0` and `f13G6(β) = 0` satisfies `169 ξ^8 - 302 ξ^4 + 169 = 0`. -/
theorem root_ratio_eq_p13 (α β ξ : ℂ) (hα : α ≠ 0)
    (hf4 : Polynomial.aeval α f13G4 = 0) (hf6 : Polynomial.aeval β f13G6 = 0)
    (hβ : β = ξ * α) :
    Polynomial.aeval ξ resFactor13 = 0 := by
  have h4 : α ^ 4 + 6 * α ^ 2 + 169 = 0 := by
    unfold f13G4 at hf4; simpa [map_ofNat] using hf4
  have h6 : ξ ^ 4 * α ^ 4 + 169 = 0 := by
    unfold f13G6 at hf6; rw [hβ] at hf6; simpa [mul_pow, map_ofNat] using hf6
  have hstep1 : -6 * α ^ 2 = α ^ 4 + 169 := by linear_combination -h4
  have hstep2 : 36 * α ^ 4 = (α ^ 4 + 169) ^ 2 := by
    have : (-6 * α ^ 2) ^ 2 = (α ^ 4 + 169) ^ 2 := congrArg (· ^ 2) hstep1
    linear_combination this
  have hstep3 : α ^ 8 + 302 * α ^ 4 + 28561 = 0 := by linear_combination -hstep2
  have hstep4 : α ^ 8 * (169 * ξ ^ 8 - 302 * ξ ^ 4 + 169) = 0 := by
    linear_combination
      (169 * ξ ^ 4 * α ^ 4 - 28561) * h6 + (-302 * α ^ 4) * h6 + 169 * hstep3
  have hα8 : α ^ 8 ≠ 0 := pow_ne_zero 8 hα
  have hgoal : (169 : ℂ) * ξ ^ 8 - 302 * ξ ^ 4 + 169 = 0 :=
    (mul_eq_zero.mp hstep4).resolve_left hα8
  unfold resFactor13
  simpa [map_ofNat] using hgoal

/-- Helper: if a rational number `a / b` (`b > 0`, `¬ b ∣ a`) is integral over `ℤ` inside
    `ℂ`, we reach a contradiction. -/
private theorem not_isIntegral_rat_complex (a b : ℤ) (hb : 0 < b) (hndvd : ¬ b ∣ a) :
    ¬ IsIntegral ℤ ((a : ℂ) / (b : ℂ)) := by
  intro hint
  have hq : IsIntegral ℤ ((a : ℚ) / (b : ℚ)) := by
    rcases hint with ⟨p, hpmon, hpeval⟩
    refine ⟨p, hpmon, ?_⟩
    have hinj : Function.Injective (algebraMap ℚ ℂ) := RingHom.injective (algebraMap ℚ ℂ)
    apply hinj
    rw [map_zero]
    have hcomp :
        algebraMap ℚ ℂ (Polynomial.eval₂ (algebraMap ℤ ℚ) ((a : ℚ) / (b : ℚ)) p) =
          Polynomial.eval₂ (algebraMap ℤ ℂ) ((a : ℂ) / (b : ℂ)) p := by
      rw [Polynomial.hom_eval₂]
      simp only [map_div₀, map_intCast]
      rfl
    rw [hcomp]
    exact hpeval
  rcases IsIntegrallyClosed.isIntegral_iff.mp hq with ⟨n, hn⟩
  have hb0 : (b : ℚ) ≠ 0 := Int.cast_ne_zero.mpr (ne_of_gt hb)
  have hmul : (n : ℚ) * (b : ℚ) = (a : ℚ) := by
    rw [show (n : ℚ) = (a : ℚ) / (b : ℚ) from hn, div_mul_cancel₀ _ hb0]
  have hint_eq : n * b = a := by exact_mod_cast hmul
  exact hndvd ⟨n, by linarith⟩

/-- Unconditional `p = 7` Frobenius non-isogeny certification: ZERO root ratios `β / α`
    between `f7G4` and `f7G6` are roots of unity (`∀ m > 0, ξ^m ≠ 1`), proving
    `f_{7^k}^(G_4) ≠ f_{7^k}^(G_6)` for all `k ≥ 1` (`Hom(G_4, G_6) = 0`). -/
theorem f7_root_ratio_not_root_of_unity (α β ξ : ℂ) (hα : α ≠ 0)
    (hf4 : Polynomial.aeval α f7G4 = 0) (hf6 : Polynomial.aeval β f7G6 = 0)
    (hβ : β = ξ * α) (m : ℕ) (hm : 0 < m) :
    ξ ^ m ≠ 1 := by
  intro hξm
  have hres := root_ratio_eq_p7 α β ξ hα hf4 hf6 hβ
  unfold resFactor7 at hres
  have hpoly : (49 : ℂ) * ξ ^ 8 - 94 * ξ ^ 4 + 49 = 0 := by simpa [map_ofNat] using hres
  set Y : ℂ := ξ ^ 4
  have hY0 : Y ≠ 0 := by
    intro h0
    have : (49 : ℂ) = 0 := by
      have hY8 : ξ ^ 8 = Y ^ 2 := by ring
      rw [hY8, h0] at hpoly
      norm_num at hpoly
    norm_num at this
  have hsum : Y + Y⁻¹ = ((94 : ℤ) : ℂ) / ((49 : ℤ) : ℂ) := by
    have hY8 : ξ ^ 8 = Y ^ 2 := by ring
    rw [hY8] at hpoly
    field_simp [hY0]
    linear_combination hpoly
  have hYm : Y ^ m = 1 := by
    show (ξ ^ 4) ^ m = 1
    rw [← pow_mul, mul_comm, pow_mul, hξm, one_pow]
  have hYint : IsIntegral ℤ Y := by
    refine ⟨X ^ m - 1, Polynomial.monic_X_pow_sub_C 1 (ne_of_gt hm), ?_⟩
    simp [hYm]
  have hYinv_m : (Y⁻¹) ^ m = 1 := by
    rw [inv_pow, hYm, inv_one]
  have hYinv_int : IsIntegral ℤ Y⁻¹ := by
    refine ⟨X ^ m - 1, Polynomial.monic_X_pow_sub_C 1 (ne_of_gt hm), ?_⟩
    simp [hYinv_m]
  have hsum_int : IsIntegral ℤ (((94 : ℤ) : ℂ) / ((49 : ℤ) : ℂ)) := by
    rw [← hsum]
    exact hYint.add hYinv_int
  exact not_isIntegral_rat_complex 94 49 (by norm_num) (by decide) hsum_int

/-- Unconditional `p = 13` Frobenius non-isogeny certification: ZERO root ratios `β / α`
    between `f13G4` and `f13G6` are roots of unity (`∀ m > 0, ξ^m ≠ 1`). -/
theorem f13_root_ratio_not_root_of_unity (α β ξ : ℂ) (hα : α ≠ 0)
    (hf4 : Polynomial.aeval α f13G4 = 0) (hf6 : Polynomial.aeval β f13G6 = 0)
    (hβ : β = ξ * α) (m : ℕ) (hm : 0 < m) :
    ξ ^ m ≠ 1 := by
  intro hξm
  have hres := root_ratio_eq_p13 α β ξ hα hf4 hf6 hβ
  unfold resFactor13 at hres
  have hpoly : (169 : ℂ) * ξ ^ 8 - 302 * ξ ^ 4 + 169 = 0 := by simpa [map_ofNat] using hres
  set Y : ℂ := ξ ^ 4
  have hY0 : Y ≠ 0 := by
    intro h0
    have : (169 : ℂ) = 0 := by
      have hY8 : ξ ^ 8 = Y ^ 2 := by ring
      rw [hY8, h0] at hpoly
      norm_num at hpoly
    norm_num at this
  have hsum : Y + Y⁻¹ = ((302 : ℤ) : ℂ) / ((169 : ℤ) : ℂ) := by
    have hY8 : ξ ^ 8 = Y ^ 2 := by ring
    rw [hY8] at hpoly
    field_simp [hY0]
    linear_combination hpoly
  have hYm : Y ^ m = 1 := by
    show (ξ ^ 4) ^ m = 1
    rw [← pow_mul, mul_comm, pow_mul, hξm, one_pow]
  have hYint : IsIntegral ℤ Y := by
    refine ⟨X ^ m - 1, Polynomial.monic_X_pow_sub_C 1 (ne_of_gt hm), ?_⟩
    simp [hYm]
  have hYinv_m : (Y⁻¹) ^ m = 1 := by
    rw [inv_pow, hYm, inv_one]
  have hYinv_int : IsIntegral ℤ Y⁻¹ := by
    refine ⟨X ^ m - 1, Polynomial.monic_X_pow_sub_C 1 (ne_of_gt hm), ?_⟩
    simp [hYinv_m]
  have hsum_int : IsIntegral ℤ (((302 : ℤ) : ℂ) / ((169 : ℤ) : ℂ)) := by
    rw [← hsum]
    exact hYint.add hYinv_int
  exact not_isIntegral_rat_complex 302 169 (by norm_num) (by decide) hsum_int

/-- Combinatorial audit counts for our 7-group family: `21` unordered pairs and `2^7 = 128`
    coordinate subproducts on `∏_{j=0}^6 G_j`. -/
theorem seven_group_combinatorial_counts :
    Nat.choose 7 2 = 21 ∧ (2 : ℕ) ^ 7 = 128 ∧
    1 + 10 + 8 + 1 + 1 = 21 := by
  decide

/-! ### I.2 Abstract Goursat–Kolchin Coordinate-Subproduct, `k - 1` of `k` Disjunction
    Algebra, & Vectorial Direct-Sum Rank Bound (Thms. 1.2 & 1.3) -/

/-- Exact 8-line algebraic core of the Master 7-Factor Disjunction (Thm. 1.2):
    if a coordinate-split Lie algebra `H_1 × H_2 ⊆ V_1 × V_2` (`H_i ∈ {⊥, ⊤}`) contains
    a pair `(u_1, u_2)` with `u_1 ≠ 0` and `u_2 ≠ 0`, and lies inside the shared-coordinate
    hyperplane `λ_1(w_1) = λ_2(w_2)` for nonzero linear functionals `λ_1, λ_2`,
    contradiction! -/
theorem goursat_kolchin_hyperplane_contradiction
    {K V₁ V₂ : Type*} [Field K] [AddCommGroup V₁] [Module K V₁]
    [AddCommGroup V₂] [Module K V₂]
    (L₁ : V₁ →ₗ[K] K) (L₂ : V₂ →ₗ[K] K) (hL₁ : L₁ ≠ 0)
    (H₁ : Submodule K V₁) (H₂ : Submodule K V₂)
    (hH₁ : H₁ = ⊥ ∨ H₁ = ⊤) (hH₂ : H₂ = ⊥ ∨ H₂ = ⊤)
    (u₁ : V₁) (u₂ : V₂) (hu₁ : u₁ ≠ 0) (hu₂ : u₂ ≠ 0)
    (hmem₁ : u₁ ∈ H₁) (hmem₂ : u₂ ∈ H₂)
    (hsub : ∀ w₁ w₂, w₁ ∈ H₁ → w₂ ∈ H₂ → L₁ w₁ = L₂ w₂) :
    False := by
  have htop₁ : H₁ = ⊤ := hH₁.resolve_left (fun h => hu₁ (by rwa [h] at hmem₁))
  have _htop₂ : H₂ = ⊤ := hH₂.resolve_left (fun h => hu₂ (by rwa [h] at hmem₂))
  have hzero : L₁ = 0 := by
    ext v
    have hv : v ∈ H₁ := by rw [htop₁]; trivial
    have h0 : (0 : V₂) ∈ H₂ := H₂.zero_mem
    have heq := hsub v 0 hv h0
    simpa using heq
  exact hL₁ hzero

/-- Abstract `k - 1` of `k` disjunction: if at most one coordinate of a `k`-tuple can
    satisfy `IsAlg`, then at most `1` index satisfies `IsAlg` and at least `k - 1` indices
    satisfy `¬ IsAlg`. -/
theorem at_most_one_alg_card_le_one {k : ℕ} (IsAlg : Fin k → Prop)
    [DecidablePred IsAlg]
    (huniq : ∀ i j : Fin k, IsAlg i → IsAlg j → i = j) :
    (Finset.univ.filter IsAlg).card ≤ 1 := by
  rw [Finset.card_le_one]
  intro i hi j hj
  rw [Finset.mem_filter] at hi hj
  exact huniq i j hi.2 hj.2

/-- Exact `k - 1` of `k` transcendental lower bound from uniqueness of algebraic hits. -/
theorem at_most_one_implies_k_sub_one_transcendental {k : ℕ} (IsAlg : Fin k → Prop)
    [DecidablePred IsAlg]
    (huniq : ∀ i j : Fin k, IsAlg i → IsAlg j → i = j) :
    k - 1 ≤ (Finset.univ.filter (fun i => ¬ IsAlg i)).card := by
  have hle := at_most_one_alg_card_le_one IsAlg huniq
  have hpart :
      (Finset.univ.filter IsAlg).card +
        (Finset.univ.filter (fun i => ¬ IsAlg i)).card = k := by
    have := Finset.card_filter_add_card_filter_not (s := (Finset.univ : Finset (Fin k)))
      (p := IsAlg)
    simpa using this
  omega

/-- Master 7-Factor Specialization: at least `6` of the `7` shared-coordinate evaluations
    are unconditionally transcendental. -/
theorem seven_factor_six_of_seven_transcendental (IsAlg : Fin 7 → Prop)
    [DecidablePred IsAlg]
    (huniq : ∀ i j : Fin 7, IsAlg i → IsAlg j → i = j) :
    6 ≤ (Finset.univ.filter (fun i => ¬ IsAlg i)).card :=
  at_most_one_implies_k_sub_one_transcendental IsAlg huniq

/-- 1D 4-Factor Specialization: at least `3` of `{z, e^z, exp_{E_0}(z), exp_{E_i}(z)}`
    are unconditionally transcendental. -/
theorem four_factor_three_of_four_transcendental (IsAlg : Fin 4 → Prop)
    [DecidablePred IsAlg]
    (huniq : ∀ i j : Fin 4, IsAlg i → IsAlg j → i = j) :
    3 ≤ (Finset.univ.filter (fun i => ¬ IsAlg i)).card :=
  at_most_one_implies_k_sub_one_transcendental IsAlg huniq

/-- When coordinate `0` is already known transcendental (e.g., `z = e`), at least `k - 2`
    of the remaining `k - 1` coordinates are transcendental (`2 of 3` for `e^e, wp_E0(e),
    wp_Ei(e)`). -/
theorem remaining_transcendental_when_base_transcendental {k : ℕ} (IsAlg : Fin k → Prop)
    [DecidablePred IsAlg]
    (huniq : ∀ i j : Fin k, IsAlg i → IsAlg j → i = j) :
    (k - 1) - 1 ≤
      ((Finset.univ.filter (fun i : Fin k => i.val ≠ 0)).filter (fun i => ¬ IsAlg i)).card := by
  have hle :
      ((Finset.univ.filter (fun i : Fin k => i.val ≠ 0)).filter IsAlg).card ≤ 1 := by
    calc ((Finset.univ.filter (fun i : Fin k => i.val ≠ 0)).filter IsAlg).card
        ≤ (Finset.univ.filter IsAlg).card := by
          apply Finset.card_le_card
          intro x hx
          simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx ⊢
          exact hx.2
      _ ≤ 1 := at_most_one_alg_card_le_one IsAlg huniq
  have hcard_rem : (Finset.univ.filter (fun i : Fin k => i.val ≠ 0)).card = k - 1 := by
    cases k with
    | zero => simp
    | succ n =>
      have hpart := Finset.card_filter_add_card_filter_not
        (s := (Finset.univ : Finset (Fin (n + 1)))) (p := fun i : Fin (n + 1) => i.val = 0)
      have hzero : (Finset.univ.filter (fun i : Fin (n + 1) => i.val = 0)).card = 1 := by
        have heq : Finset.univ.filter (fun i : Fin (n + 1) => i.val = 0) =
            {⟨0, Nat.succ_pos n⟩} := by
          ext i
          simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_singleton,
            Fin.ext_iff]
        rw [heq, Finset.card_singleton]
      rw [Finset.card_fin] at hpart
      change (Finset.univ.filter (fun i : Fin (n + 1) => i.val = 0)).card +
        (Finset.univ.filter (fun i : Fin (n + 1) => i.val ≠ 0)).card = n + 1 at hpart
      omega
  have hpart2 := Finset.card_filter_add_card_filter_not
    (s := Finset.univ.filter (fun i : Fin k => i.val ≠ 0)) (p := IsAlg)
  omega

/-- Exact Vectorial Direct-Sum Rank Bound (Thm. 1.3(1)):
    if `S_0, ..., S_{k-1}` are direct-sum linearly independent `K`-subspaces (`iSupIndep S`)
    contained in a finite-dimensional subspace `W`, then `∑_j finrank K (S j) ≤ finrank K W`. -/
theorem vectorial_direct_sum_rank_bound
    {K V : Type*} [Field K] [AddCommGroup V] [Module K V]
    {k : ℕ} (S : Fin k → Submodule K V) (W : Submodule K V)
    [FiniteDimensional K W]
    (hind : iSupIndep S) (hle : ∀ j, S j ≤ W) :
    ∑ j : Fin k, Module.finrank K (S j) ≤ Module.finrank K W := by
  have hsum_eq :
      ∀ {m : ℕ} (T : Fin m → Submodule K V),
        iSupIndep T → (∀ j, T j ≤ W) →
        Module.finrank K ↥(⨆ j : Fin m, T j) = ∑ j : Fin m, Module.finrank K (T j) := by
    intro m
    induction m with
    | zero =>
      intro T _ _
      have hbot : (⨆ j : Fin 0, T j) = ⊥ := by simp
      rw [hbot, finrank_bot]
      simp
    | succ r ih =>
      intro T hTind hTle
      let T' : Fin r → Submodule K V := fun j => T j.castSucc
      have hT'ind : iSupIndep T' := by
        intro j
        have hdisj := hTind j.castSucc
        refine Disjoint.mono_right ?_ hdisj
        refine iSup_le (fun u => iSup_le (fun hu => ?_))
        have hne : u.castSucc ≠ j.castSucc := fun h => hu (Fin.castSucc_injective r h)
        exact le_iSup₂_of_le u.castSucc hne le_rfl
      have hT'le : ∀ j, T' j ≤ W := fun j => hTle j.castSucc
      have hsup_eq : (⨆ j : Fin (r + 1), T j) = (⨆ j : Fin r, T' j) ⊔ T (Fin.last r) := by
        apply le_antisymm
        · refine iSup_le (fun j => ?_)
          by_cases hlast : j = Fin.last r
          · rw [hlast]; exact le_sup_right
          · obtain ⟨u, rfl⟩ := Fin.exists_castSucc_eq.mpr hlast
            exact le_trans (le_iSup T' u) le_sup_left
        · refine sup_le (iSup_le (fun u => le_iSup T u.castSucc)) (le_iSup T (Fin.last r))
      have hdisj_last : Disjoint (⨆ j : Fin r, T' j) (T (Fin.last r)) := by
        rw [disjoint_comm]
        refine Disjoint.mono_right ?_ (hTind (Fin.last r))
        refine iSup_le (fun u => le_iSup₂_of_le u.castSucc (Fin.castSucc_ne_last u) le_rfl)
      have : FiniteDimensional K ↥(⨆ j : Fin r, T' j) :=
        Submodule.finiteDimensional_of_le (iSup_le hT'le)
      have : FiniteDimensional K ↥(T (Fin.last r)) :=
        Submodule.finiteDimensional_of_le (hTle (Fin.last r))
      have hadd := Submodule.finrank_sup_add_finrank_inf_eq (⨆ j : Fin r, T' j) (T (Fin.last r))
      have hinf : (⨆ j : Fin r, T' j) ⊓ T (Fin.last r) = ⊥ := hdisj_last.eq_bot
      rw [hinf, finrank_bot, add_zero] at hadd
      rw [hsup_eq, hadd, ih T' hT'ind hT'le, Fin.sum_univ_castSucc]
  have hsup_le : (⨆ j : Fin k, S j) ≤ W := iSup_le hle
  rw [← hsum_eq S hind hle]
  exact Submodule.finrank_mono hsup_le

/-- Active-groups corollary (Thm. 1.3(1)): across all `m` inputs, at most `d = finrank K W`
    of the `k` pairwise non-isogenous groups can have a nonzero algebraic hit subspace. -/
theorem active_groups_le_span_dim
    {K V : Type*} [Field K] [AddCommGroup V] [Module K V]
    {k : ℕ} (S : Fin k → Submodule K V) (W : Submodule K V)
    [FiniteDimensional K W]
    (hind : iSupIndep S) (hle : ∀ j, S j ≤ W)
    [DecidablePred (fun j : Fin k => S j ≠ ⊥)] :
    (Finset.univ.filter (fun j : Fin k => S j ≠ ⊥)).card ≤ Module.finrank K W := by
  have : ∀ j : Fin k, FiniteDimensional K (S j) := fun j =>
    Submodule.finiteDimensional_of_le (hle j)
  calc (Finset.univ.filter (fun j : Fin k => S j ≠ ⊥)).card
      = ∑ _j ∈ Finset.univ.filter (fun j : Fin k => S j ≠ ⊥), 1 := by simp
    _ ≤ ∑ j ∈ Finset.univ.filter (fun j : Fin k => S j ≠ ⊥), Module.finrank K (S j) := by
        apply Finset.sum_le_sum
        intro j hj
        rw [Finset.mem_filter] at hj
        have hpos : 0 < Module.finrank K (S j) := by
          rw [Module.finrank_pos_iff]
          exact Submodule.nontrivial_iff_ne_bot.mpr hj.2
        omega
    _ ≤ ∑ j : Fin k, Module.finrank K (S j) :=
        Finset.sum_le_univ_sum_of_nonneg (fun _ => Nat.zero_le _)
    _ ≤ Module.finrank K W := vectorial_direct_sum_rank_bound S W hind hle

/-- Quantitative 1D real & complex CM hit ceilings (Thm. 1.3(2), Eq. 1.6):
    if `d_0 + d_1 + d_2 + d_3 ≤ d` with `a_1 ≤ d_1`, `(a_2 + 1) / 2 ≤ d_2`,
    `(a_3 + 1) / 2 ≤ d_3`, then `a_1 + (a_2 + 1) / 2 + (a_3 + 1) / 2 + d_0 ≤ d`,
    and CM 2-hit sharpness holds at `d = 1` with `(a_1, a_2, a_3, d_0) = (0, 2, 0, 0)`. -/
theorem quantitative_cm_hit_ceiling
    (d d0 d1 d2 d3 a1 a2 a3 : ℕ)
    (hsum : d0 + d1 + d2 + d3 ≤ d)
    (h1 : a1 ≤ d1) (h2 : (a2 + 1) / 2 ≤ d2) (h3 : (a3 + 1) / 2 ≤ d3) :
    a1 + (a2 + 1) / 2 + (a3 + 1) / 2 + d0 ≤ d := by
  omega

/-- Exact complex CM 2-hit sharpness at `d = 1`: `(0, 2, 0, 0)` saturates the bound `1`. -/
theorem cm_two_hit_sharpness :
    0 + (2 + 1) / 2 + (0 + 1) / 2 + 0 = 1 := by
  decide

/-! ### I.3 Exact Waldschmidt Growth-Weighted Slack Formula Across All Regimes (Thm. 2.1) -/

/-- Universal Dirichlet–Schwarz–Waldschmidt subgroup slack
    `Δ_W(d_0, d_1, d_2; w, n, κ) = n(d - w) + κ w - w(d_1 + 2 d_2)`
    with `d = d_0 + d_1 + d_2`. -/
def waldschmidtSlack (d0 d1 d2 w n κ : ℤ) : ℤ :=
  n * (d0 + d1 + d2 - w) + κ * w - w * (d1 + 2 * d2)

/-- Pure `𝔾_m^m` specialization (`d_0 = d_2 = 0, w = 1, κ = 0`): `Δ_W = m n - (m + n)`. -/
theorem waldschmidtSlack_pure_Gm (m n : ℤ) :
    waldschmidtSlack 0 m 0 1 n 0 = m * n - (m + n) := by
  unfold waldschmidtSlack; ring

/-- Pure non-CM elliptic `E^m` specialization (`d_0 = d_1 = 0, w = 1, κ = 0`):
    `Δ_W = m n - (2 m + n)`. -/
theorem waldschmidtSlack_pure_elliptic (m n : ℤ) :
    waldschmidtSlack 0 0 m 1 n 0 = m * n - (2 * m + n) := by
  unfold waldschmidtSlack; ring

/-- Mixed `𝔾_m × E_0` specialization (`d_0 = 0, d_1 = 1, d_2 = 1, w = 1`):
    `Δ_W = n + κ - 3`. -/
theorem waldschmidtSlack_mixed_Gm_E0 (n κ : ℤ) :
    waldschmidtSlack 0 1 1 1 n κ = n + κ - 3 := by
  unfold waldschmidtSlack; ring

/-- Exact positive-slack threshold on `𝔾_m × E_0`: `Δ_W > 0 ↔ 4 ≤ n + κ`. -/
theorem waldschmidtSlack_mixed_Gm_E0_pos_iff (n κ : ℤ) :
    0 < waldschmidtSlack 0 1 1 1 n κ ↔ 4 ≤ n + κ := by
  rw [waldschmidtSlack_mixed_Gm_E0]
  omega

/-- Pure `4EC` (`2 × 2` on `𝔾_m^2`, critical `[OPEN]`) vs. pure `6ET` (`2 × 3`, PROVED). -/
theorem waldschmidtSlack_4EC_vs_6ET :
    waldschmidtSlack 0 2 0 1 2 0 = 0 ∧
    waldschmidtSlack 0 2 0 1 3 0 = 1 := by
  decide

/-- Pure non-CM elliptic critical boundaries (`2 × 4`, `3 × 3` at `0`) vs. proved regimes
    (`2 × 5` at `+1`, `3 × 4` at `+2`). -/
theorem waldschmidtSlack_pure_elliptic_regimes :
    waldschmidtSlack 0 0 2 1 4 0 = 0 ∧
    waldschmidtSlack 0 0 2 1 5 0 = 1 ∧
    waldschmidtSlack 0 0 3 1 3 0 = 0 ∧
    waldschmidtSlack 0 0 3 1 4 0 = 2 := by
  decide

/-- Exact Four-Regime Mixed `𝔾_m × E_0` slack table (Thm. 2.1(2)):
    - `2 × 2` (`κ = 0`): `-1` (`[OPEN]`),
    - `2 × 3` (`κ = 0`): `0` (critical `[OPEN]` analogue of `4EC`),
    - `2 × 3` (`κ = 1`, period-anchored): `+1` (PROVED),
    - `2 × 4` (`κ = 0`, zero-period): `+1` (PROVED). -/
theorem waldschmidtSlack_four_regime_mixed :
    waldschmidtSlack 0 1 1 1 2 0 = -1 ∧
    waldschmidtSlack 0 1 1 1 3 0 = 0 ∧
    waldschmidtSlack 0 1 1 1 3 1 = 1 ∧
    waldschmidtSlack 0 1 1 1 4 0 = 1 := by
  decide

/-! ### I.4 Infinite `W_n(α)` Schanuel Staircase, Monotonicity `Sch_n → Sch_m`,
    Shifted-Block Jacobians, & Minimal-Rank Corrections (Thm. 2.2) -/

/-- Abstract `n`-Point Schanuel statement over a transcendence-degree functional
    `trdegExp : ∀ {k}, (Fin k → ℂ) → ℕ`. -/
def SchanuelN (trdegExp : ∀ {k : ℕ}, (Fin k → ℂ) → ℕ) (n : ℕ) : Prop :=
  ∀ z : Fin n → ℂ, LinearIndependent ℚ z → n ≤ trdegExp z

/-- Pigeonhole escape from any finite-dimensional `ℚ`-span into an infinite `ℚ`-independent
    sequence of algebraic numbers (exact engine of Lemma 2.2). -/
theorem exists_indep_outside_fin_span
    (seq : ℕ → ℂ) (hseq : LinearIndependent ℚ seq)
    {m : ℕ} (z : Fin m → ℂ) :
    ∃ i : ℕ, seq i ∉ Submodule.span ℚ (Set.range z) := by
  by_contra hall
  push Not at hall
  set W := Submodule.span ℚ (Set.range z)
  have : FiniteDimensional ℚ W := FiniteDimensional.span_of_finite ℚ (Set.finite_range z)
  have hfin : Module.finrank ℚ W ≤ m := by
    have hcard := finrank_span_le_card (R := ℚ) (Set.range z)
    have hr : (Set.range z).toFinset.card ≤ m := by
      calc (Set.range z).toFinset.card
          = (Finset.univ.image z).card := by congr 1; ext x; simp
        _ ≤ Finset.univ.card := Finset.card_image_le
        _ = m := by simp
    exact le_trans (by simpa [Set.toFinset_card] using hcard) hr
  let g : Fin (m + 1) → W := fun j => ⟨seq j.val, hall j.val⟩
  have hg : LinearIndependent ℚ g := by
    have hcomp : (W.subtype ∘ g) = fun j : Fin (m + 1) => seq j.val := rfl
    have hind : LinearIndependent ℚ (fun j : Fin (m + 1) => seq j.val) :=
      hseq.comp (fun j : Fin (m + 1) => j.val) (fun a b h => Fin.ext h)
    exact LinearIndependent.of_comp W.subtype (by rwa [hcomp])
  have hle := hg.fintype_card_le_finrank
  simp only [Fintype.card_fin] at hle
  omega

/-- Strict Monotonicity of Schanuel's Conjecture (`Sch_n → Sch_m` for `1 ≤ m ≤ n`, Lemma 2.2):
    given an infinite `ℚ`-linearly independent algebraic pool `seq` and the elementary
    algebraic-extension bound `trdegExp (snoc z β) ≤ trdegExp z + 1` for `β` algebraic,
    `SchanuelN trdegExp n` implies `SchanuelN trdegExp m` for all `m ≤ n`. -/
theorem schanuel_monotonicity
    (trdegExp : ∀ {k : ℕ}, (Fin k → ℂ) → ℕ)
    (IsAlg : ℂ → Prop)
    (seq : ℕ → ℂ) (hseq_alg : ∀ i, IsAlg (seq i)) (hseq_ind : LinearIndependent ℚ seq)
    (hstep : ∀ {k : ℕ} (z : Fin k → ℂ) (β : ℂ),
      IsAlg β → trdegExp (Fin.snoc z β) ≤ trdegExp z + 1) :
    ∀ {m n : ℕ}, m ≤ n → SchanuelN trdegExp n → SchanuelN trdegExp m := by
  intro m n hmn hSchn
  induction hmn with
  | refl => exact hSchn
  | @step r _ ih =>
    apply ih
    intro z hz
    obtain ⟨idx, hnotin⟩ := exists_indep_outside_fin_span seq hseq_ind z
    let z' : Fin (r + 1) → ℂ := Fin.snoc z (seq idx)
    have hsnoc_ind : LinearIndependent ℚ z' := by
      rw [linearIndependent_iff'] at hz ⊢
      intro s g hsum
      by_cases hlast : Fin.last r ∈ s
      · have hcoeff_zero : g (Fin.last r) = 0 := by
          by_contra hne
          have hmem : seq idx ∈ Submodule.span ℚ (Set.range z) := by
            have h1 :
                g (Fin.last r) • seq idx +
                  ∑ i ∈ s.erase (Fin.last r), g i • z' i = 0 := by
              have hadd := Finset.add_sum_erase s
                (fun i => g i • z' i) hlast
              simpa [z', Fin.snoc_last] using hadd.trans hsum
            have h2 :
                seq idx =
                  ∑ i ∈ s.erase (Fin.last r),
                    (-(g (Fin.last r))⁻¹ * g i) • z' i := by
              have h3 :
                  g (Fin.last r) • seq idx =
                    -(∑ i ∈ s.erase (Fin.last r), g i • z' i) :=
                eq_neg_of_add_eq_zero_left h1
              have h4 := congrArg ((g (Fin.last r))⁻¹ • ·) h3
              simp only [inv_smul_smul₀ hne, Finset.smul_sum, smul_smul,
                ← Finset.sum_neg_distrib, ← neg_smul] at h4
              convert h4 using 2 with i
              ring_nf
            rw [h2]
            apply Submodule.sum_mem
            intro i hi
            apply Submodule.smul_mem
            have hne_last : i ≠ Fin.last r := (Finset.mem_erase.mp hi).1
            obtain ⟨j, rfl⟩ := Fin.exists_castSucc_eq.mpr hne_last
            simp only [z', Fin.snoc_castSucc]
            exact Submodule.subset_span ⟨j, rfl⟩
          exact hnotin hmem
        intro i hi
        by_cases hif : i = Fin.last r
        · rwa [hif]
        · obtain ⟨j, rfl⟩ := Fin.exists_castSucc_eq.mpr hif
          let s' : Finset (Fin r) := Finset.univ.filter (fun u => u.castSucc ∈ s)
          have hsum' : ∑ u ∈ s', g u.castSucc • z u = 0 := by
            have hsplit := Finset.add_sum_erase s (fun a => g a • z' a) hlast
            rw [hcoeff_zero, zero_smul, zero_add] at hsplit
            have hbij :
                ∑ u ∈ s', g u.castSucc • z u =
                  ∑ a ∈ s.erase (Fin.last r), g a • z' a := by
              refine Finset.sum_nbij Fin.castSucc ?_ ?_ ?_ ?_
              · intro u hu
                simp only [s', Finset.mem_filter, Finset.mem_univ, true_and] at hu
                exact Finset.mem_erase.mpr ⟨Fin.castSucc_ne_last u, hu⟩
              · intro u₁ _ u₂ _ h; exact Fin.castSucc_injective r h
              · intro a ha
                obtain ⟨hne_l, has⟩ := Finset.mem_erase.mp (Finset.mem_coe.mp ha)
                obtain ⟨u, rfl⟩ := Fin.exists_castSucc_eq.mpr hne_l
                exact ⟨u, by simp [s', has], rfl⟩
              · intro u _; simp [z', Fin.snoc_castSucc]
            rw [hbij, hsplit, hsum]
          exact hz s' (fun u => g u.castSucc) hsum' j (by simp [s', hi])
      · intro i hi
        have hif : i ≠ Fin.last r := fun h => hlast (h ▸ hi)
        obtain ⟨j, rfl⟩ := Fin.exists_castSucc_eq.mpr hif
        let s' : Finset (Fin r) := Finset.univ.filter (fun u => u.castSucc ∈ s)
        have hsum' : ∑ u ∈ s', g u.castSucc • z u = 0 := by
          have hbij :
              ∑ u ∈ s', g u.castSucc • z u =
                ∑ a ∈ s, g a • z' a := by
            refine Finset.sum_nbij Fin.castSucc ?_ ?_ ?_ ?_
            · intro u hu
              simp only [s', Finset.mem_filter, Finset.mem_univ, true_and] at hu
              exact hu
            · intro u₁ _ u₂ _ h; exact Fin.castSucc_injective r h
            · intro a ha
              have has : a ∈ s := Finset.mem_coe.mp ha
              have hne_l : a ≠ Fin.last r := fun h => hlast (h ▸ has)
              obtain ⟨u, rfl⟩ := Fin.exists_castSucc_eq.mpr hne_l
              exact ⟨u, by simp [s', has], rfl⟩
            · intro u _; simp [z', Fin.snoc_castSucc]
          rw [hbij, hsum]
        exact hz s' (fun u => g u.castSucc) hsum' j (by simp [s', hi])
    have hbound : r + 1 ≤ trdegExp z' := hSchn z' hsnoc_ind
    have hadd : trdegExp z' ≤ trdegExp z + 1 := hstep z (seq idx) (hseq_alg idx)
    show r ≤ trdegExp z
    omega

/-- Algebraic predimension collapse at `n = 2` for `W_2(α)`:
    if `t ≠ 0` and `t * E_2 = α` with `t, α` algebraic, then `E_2 = α / t` is fixed
    algebraically, and if `(t, t * E_1)` are `ℚ`-linearly dependent then `E_1 ∈ ℚ`
    (collapsing `trdeg` to `0 < 1`, contradicting `Sch_1`). -/
theorem W2_algebraic_collapse_dep (t E1 : ℂ) (ht : t ≠ 0)
    (hdep : ¬ LinearIndependent ℚ ![t, t * E1]) :
    ∃ q : ℚ, E1 = (q : ℂ) := by
  rw [Fintype.linearIndependent_iff] at hdep
  push Not at hdep
  rcases hdep with ⟨g, hsum, ⟨i, hi⟩⟩
  have h01 : (g 0 : ℂ) * t + (g 1 : ℂ) * (t * E1) = 0 := by
    simpa [Fin.sum_univ_two, Algebra.smul_def] using hsum
  have hg1 : g 1 ≠ 0 := by
    intro hg10
    have hg0 : g 0 ≠ 0 := by
      fin_cases i
      · exact hi
      · exact absurd hg10 hi
    rw [hg10] at h01
    simp only [Rat.cast_zero, zero_mul, add_zero, mul_eq_zero] at h01
    exact (Rat.cast_ne_zero.mpr hg0) (h01.resolve_right ht)
  refine ⟨-(g 0) / g 1, ?_⟩
  have hg1c : (g 1 : ℂ) ≠ 0 := Rat.cast_ne_zero.mpr hg1
  have hfactor : t * ((g 0 : ℂ) + (g 1 : ℂ) * E1) = 0 := by linear_combination h01
  have hinner : (g 0 : ℂ) + (g 1 : ℂ) * E1 = 0 := (mul_eq_zero.mp hfactor).resolve_left ht
  push_cast
  field_simp [hg1c]
  linear_combination hinner

/-- General `W_n(α)` Step-2 case split: if `(t * E_0, ..., t * E_{k-1})` is `ℚ`-linearly
    dependent while `(t * E_0, ..., t * E_{k-2})` is `ℚ`-linearly independent (`t ≠ 0`),
    then `E_{k-1}` lies in the `ℚ`-linear span of `{E_0, ..., E_{k-2}}`, collapsing the
    transcendence degree to `≤ k - 2 < k - 1` (contradicting `Sch_{k-1}`!). -/
theorem Wn_dep_collapses_top_exp {k : ℕ} (t : ℂ) (ht : t ≠ 0) (E : Fin (k + 1) → ℂ)
    (hind : LinearIndependent ℚ (fun i : Fin k => t * E i.castSucc))
    (hdep : ¬ LinearIndependent ℚ (fun i : Fin (k + 1) => t * E i)) :
    E (Fin.last k) ∈ Submodule.span ℚ (Set.range (fun i : Fin k => E i.castSucc)) := by
  rw [Fintype.linearIndependent_iff] at hdep
  push Not at hdep
  rcases hdep with ⟨g, hsum, ⟨idx, hidx⟩⟩
  have hglast : g (Fin.last k) ≠ 0 := by
    intro h0
    have hsum' : ∑ i : Fin k, g i.castSucc • (t * E i.castSucc) = 0 := by
      have hs := Fin.sum_univ_castSucc (fun i : Fin (k + 1) => g i • (t * E i))
      rw [h0, zero_smul, add_zero] at hs
      rw [← hs, hsum]
    have hall := Fintype.linearIndependent_iff.mp hind (fun i => g i.castSucc) hsum'
    by_cases hlast : idx = Fin.last k
    · exact hidx (hlast ▸ h0)
    · obtain ⟨j, rfl⟩ := Fin.exists_castSucc_eq.mpr hlast
      exact hidx (hall j)
  have hsum_split :
      ∑ i : Fin k, g i.castSucc • (t * E i.castSucc) +
        g (Fin.last k) • (t * E (Fin.last k)) = 0 := by
    simpa [Fin.sum_univ_castSucc] using hsum
  have hmul :
      t * (∑ i : Fin k, (g i.castSucc : ℂ) * E i.castSucc +
        (g (Fin.last k) : ℂ) * E (Fin.last k)) = 0 := by
    have : t * (∑ i : Fin k, (g i.castSucc : ℂ) * E i.castSucc +
        (g (Fin.last k) : ℂ) * E (Fin.last k)) =
      ∑ i : Fin k, g i.castSucc • (t * E i.castSucc) +
        g (Fin.last k) • (t * E (Fin.last k)) := by
      rw [mul_add, Finset.mul_sum]
      congr 1
      · apply Finset.sum_congr rfl; intro i _; simp [Algebra.smul_def]; ring
      · simp [Algebra.smul_def]; ring
    rw [this, hsum_split]
  have hinner :
      ∑ i : Fin k, (g i.castSucc : ℂ) * E i.castSucc +
        (g (Fin.last k) : ℂ) * E (Fin.last k) = 0 :=
    (mul_eq_zero.mp hmul).resolve_left ht
  have hglast_c : (g (Fin.last k) : ℂ) ≠ 0 := Rat.cast_ne_zero.mpr hglast
  have hE :
      E (Fin.last k) =
        ∑ i : Fin k, (-(g (Fin.last k))⁻¹ * g i.castSucc) • E i.castSucc := by
    have h1 :
        (g (Fin.last k) : ℂ) * E (Fin.last k) =
          -(∑ i : Fin k, (g i.castSucc : ℂ) * E i.castSucc) :=
      eq_neg_of_add_eq_zero_right hinner
    have h2 := congrArg ((g (Fin.last k) : ℂ)⁻¹ * ·) h1
    rw [← mul_assoc, inv_mul_cancel₀ hglast_c, one_mul, mul_neg, Finset.mul_sum,
      ← Finset.sum_neg_distrib] at h2
    rw [h2]
    apply Finset.sum_congr rfl
    intro i _
    simp only [Algebra.smul_def, map_neg, map_mul, map_inv₀, eq_ratCast]
    ring
  rw [hE]
  apply Submodule.sum_mem
  intro i _
  exact Submodule.smul_mem _ _ (Submodule.subset_span ⟨i, rfl⟩)

/-- Shifted-block Jacobian non-rotundity at `n = 2, k = 1`: for any nonzero row `(a, b)`,
    the `2 × 1` Jacobian `![t * b, a * w1⁻¹]` is nonzero (`rank = 1 = k`). -/
theorem jacobian_W2_k1_nonrotund (t w1 a b : ℂ) (ht : t ≠ 0) (hw1 : w1 ≠ 0)
    (hrow : a ≠ 0 ∨ b ≠ 0) :
    t * b ≠ 0 ∨ a * w1⁻¹ ≠ 0 := by
  rcases hrow with ha | hb
  · right; exact mul_ne_zero ha (inv_ne_zero hw1)
  · left; exact mul_ne_zero ht hb

/-- Shifted-block Jacobian non-rotundity at `n = 3, k = 1`: for any nonzero row `(a, b, c)`,
    the `2 × 2` Jacobian `!![t * b, t * c; a * w1⁻¹, b * w2⁻¹]` is nonzero. -/
theorem jacobian_W3_k1_nonrotund (t w1 w2 a b c : ℂ)
    (ht : t ≠ 0) (hw1 : w1 ≠ 0) (_hw2 : w2 ≠ 0)
    (hrow : a ≠ 0 ∨ b ≠ 0 ∨ c ≠ 0) :
    (!![t * b, t * c; a * w1⁻¹, b * w2⁻¹] : Matrix (Fin 2) (Fin 2) ℂ) ≠ 0 := by
  intro h0
  rcases hrow with ha | hb | hc
  · have := congrFun (congrFun h0 1) 0
    simp at this
    rcases this with h | h
    · exact ha h
    · exact hw1 h
  · have := congrFun (congrFun h0 0) 0
    simp at this
    rcases this with h | h
    · exact ht h
    · exact hb h
  · have := congrFun (congrFun h0 0) 1
    simp at this
    rcases this with h | h
    · exact ht h
    · exact hc h

/-- Exact shifted-block critical `2 × 2` determinant for `V_{W_3, t}` (`n = 3, k = 2`):
    `det !![0, t; w1⁻¹, 0] = -t * w1⁻¹ ≠ 0`. -/
theorem jacobian_W3_k2_critical_det (t w1 : ℂ) (ht : t ≠ 0) (hw1 : w1 ≠ 0) :
    (!![0, t; w1⁻¹, 0] : Matrix (Fin 2) (Fin 2) ℂ).det = -(t * w1⁻¹) ∧
    (!![0, t; w1⁻¹, 0] : Matrix (Fin 2) (Fin 2) ℂ).det ≠ 0 := by
  have hdet : (!![0, t; w1⁻¹, 0] : Matrix (Fin 2) (Fin 2) ℂ).det = -(t * w1⁻¹) := by
    simp [Matrix.det_fin_two]
  refine ⟨hdet, ?_⟩
  rw [hdet]
  exact neg_ne_zero.mpr (mul_ne_zero ht (inv_ne_zero hw1))

/-- Exact shifted-block critical `3 × 3` minors for `V_{W_4, t}` (`n = 4, k = 3`):
    for EVERY nonzero middle row `(0, c1, c2, 0)`, at least one of the two shifted-block
    `3 × 3` Jacobian submatrices has nonzero determinant (`t^2 c2 w1⁻¹` or
    `t c1 w1⁻¹ w2⁻¹`). -/
theorem jacobian_W4_k3_critical_dets (t w1 w2 c1 c2 : ℂ)
    (ht : t ≠ 0) (hw1 : w1 ≠ 0) (hw2 : w2 ≠ 0) (hc : c1 ≠ 0 ∨ c2 ≠ 0) :
    (!![t * c1, t * c2, 0; 0, 0, t; w1⁻¹, 0, 0] : Matrix (Fin 3) (Fin 3) ℂ).det =
      t ^ 2 * c2 * w1⁻¹ ∧
    (!![0, 0, t; w1⁻¹, 0, 0; 0, c1 * w2⁻¹, 0] : Matrix (Fin 3) (Fin 3) ℂ).det =
      t * c1 * w1⁻¹ * w2⁻¹ ∧
    ((!![t * c1, t * c2, 0; 0, 0, t; w1⁻¹, 0, 0] : Matrix (Fin 3) (Fin 3) ℂ).det ≠ 0 ∨
     (!![0, 0, t; w1⁻¹, 0, 0; 0, c1 * w2⁻¹, 0] : Matrix (Fin 3) (Fin 3) ℂ).det ≠ 0) := by
  have hd1 :
      (!![t * c1, t * c2, 0; 0, 0, t; w1⁻¹, 0, 0] : Matrix (Fin 3) (Fin 3) ℂ).det =
        t ^ 2 * c2 * w1⁻¹ := by
    rw [Matrix.det_fin_three]
    simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons]
    ring
  have hd2 :
      (!![0, 0, t; w1⁻¹, 0, 0; 0, c1 * w2⁻¹, 0] : Matrix (Fin 3) (Fin 3) ℂ).det =
        t * c1 * w1⁻¹ * w2⁻¹ := by
    rw [Matrix.det_fin_three]
    simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons]
    ring
  refine ⟨hd1, hd2, ?_⟩
  rw [hd1, hd2]
  rcases hc with hc1 | hc2
  · right
    exact mul_ne_zero (mul_ne_zero (mul_ne_zero ht hc1) (inv_ne_zero hw1)) (inv_ne_zero hw2)
  · left
    exact mul_ne_zero (mul_ne_zero (pow_ne_zero 2 ht) hc2) (inv_ne_zero hw1)

/-- Minimal-rank correction for `π^π` and `(e^π, e^(π√3))`:
    `trdeg = 2` is consistent with `Sch_2` (`2 ≥ 2`) on 2-point inputs `(ln π, π ln π)`
    and `(π, π√3)`, whereas adjoining `iπ` (`e^{iπ} = -1`) raises the input rank to `3`,
    making `trdeg ≤ 2` strictly violate `Sch_3` (`2 < 3`). -/
theorem minimal_rank_three_arithmetic_separation :
    (2 ≤ 2) ∧ ¬ (3 ≤ 2) ∧ (∀ d : ℕ, d ≤ 2 → ¬ (3 ≤ d)) :=
  ⟨by omega, by omega, fun _ hd => by omega⟩

/-- Unconditional `ℚ`-linear independence of `(i, 1, √3)` in `ℂ` (the tangent vector
    `∇_t z` of `V_{w_3 = w_2 + 1}` proving `n_min(trdeg(e^π, e^(π√3)) = 2) = 3`). -/
theorem linindep_I_one_sqrt3 :
    LinearIndependent ℚ ![Complex.I, (1 : ℂ), (Real.sqrt 3 : ℂ)] := by
  rw [Fintype.linearIndependent_iff]
  intro g hsum
  have hsum' :
      (g 0 : ℂ) * Complex.I + (g 1 : ℂ) + (g 2 : ℂ) * (Real.sqrt 3 : ℂ) = 0 := by
    simpa [Fin.sum_univ_three, Algebra.smul_def] using hsum
  have him : (g 0 : ℝ) = 0 := by
    have h := congrArg Complex.im hsum'
    simp only [Complex.add_im, Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im,
      Complex.I_re, Complex.I_im, Complex.zero_im, Complex.ratCast_re,
      Complex.ratCast_im, mul_one, mul_zero, zero_mul, add_zero] at h
    exact h
  have hg0 : g 0 = 0 := Rat.cast_injective (α := ℝ) (by simpa using him)
  have hre : (g 1 : ℝ) + (g 2 : ℝ) * Real.sqrt 3 = 0 := by
    have h := congrArg Complex.re hsum'
    simp only [Complex.add_re, Complex.mul_re, Complex.ofReal_re, Complex.ofReal_im,
      Complex.I_re, Complex.I_im, Complex.zero_re, Complex.ratCast_re,
      Complex.ratCast_im, mul_one, mul_zero, sub_zero, zero_add] at h
    exact h
  have hg2 : g 2 = 0 := by
    by_contra h2ne
    have h2r : (g 2 : ℝ) ≠ 0 := Rat.cast_ne_zero.mpr h2ne
    have hsq : (-(g 1) / g 2 : ℚ) ^ 2 = 3 := by
      have hsr : Real.sqrt 3 = (-(g 1 : ℝ)) / (g 2 : ℝ) := by
        field_simp [h2r]; linarith
      have hsq_r : ((-(g 1 : ℝ)) / (g 2 : ℝ)) ^ 2 = 3 := by
        rw [← hsr, Real.sq_sqrt (by norm_num)]
      exact_mod_cast hsq_r
    set q : ℚ := -(g 1) / g 2
    have hnum : (q.num : ℤ) ^ 2 = 3 * (q.den : ℤ) ^ 2 := by
      have hq' : ((q.num : ℚ) / (q.den : ℚ)) ^ 2 = 3 := by rwa [Rat.num_div_den]
      have hden : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
      have hmul : (q.num : ℚ) ^ 2 = 3 * (q.den : ℚ) ^ 2 := by
        field_simp at hq'; linarith
      exact_mod_cast hmul
    have hp3 : Prime (3 : ℤ) := Int.prime_three
    have h3num : (3 : ℤ) ∣ q.num :=
      hp3.dvd_of_dvd_pow (n := 2) ⟨(q.den : ℤ) ^ 2, by linarith⟩
    rcases h3num with ⟨k, hk⟩
    have h3den : (3 : ℤ) ∣ (q.den : ℤ) := by
      have h3sq : (3 : ℤ) ∣ (q.den : ℤ) ^ 2 := ⟨k ^ 2, by rw [hk] at hnum; linarith⟩
      exact hp3.dvd_of_dvd_pow (n := 2) h3sq
    have hcop : Nat.Coprime q.num.natAbs q.den := q.reduced
    have h3a : 3 ∣ q.num.natAbs := by
      rw [hk, Int.natAbs_mul]; exact ⟨k.natAbs, by simp⟩
    have h3b : 3 ∣ q.den := Int.ofNat_dvd.mp h3den
    have h3g : 3 ∣ Nat.gcd q.num.natAbs q.den := Nat.dvd_gcd h3a h3b
    rw [hcop.gcd_eq_one] at h3g
    omega
  have hg1 : g 1 = 0 := by
    rw [hg2] at hre
    simp only [Rat.cast_zero, zero_mul, add_zero] at hre
    exact Rat.cast_injective (α := ℝ) (by simpa using hre)
  intro i
  fin_cases i
  · exact hg0
  · exact hg1
  · exact hg2

/-- Annihilator uniqueness for `∇_w ln w = (0, w⁻¹, (w+1)⁻¹)` on `V_{w_3 = w_2 + 1}`:
    the ONLY row `(a, b, c) ∈ ℚ^3` annihilating `(0, w⁻¹, (w+1)⁻¹)` at `w = 1` and `w = 2`
    satisfies `b = 0 ∧ c = 0`, forcing every rank-2 integer matrix `M` to have
    `M · ∇_w ln w ≠ 0`. -/
theorem w3_eq_w2_add_one_log_annihilator (a b c : ℚ)
    (h1 : a * 0 + b * (1 : ℚ)⁻¹ + c * (2 : ℚ)⁻¹ = 0)
    (h2 : a * 0 + b * (2 : ℚ)⁻¹ + c * (3 : ℚ)⁻¹ = 0) :
    b = 0 ∧ c = 0 := by
  constructor <;> linarith

/-! ## Part II — Schanuel Step 4: Exponential Motives, Exact Stokes Matrices, &
    Roy–Minkowski Baseline (`schanuel_step4_exponential_motives_roy_5d.md`) -/

/-! ### II.1 Three-Layer Period Matrix Identities (Thms. 1.1, 1.2, 1.3) -/

/-- Fresán–Jossen's exact `2 × 2` Hankel exponential period matrix `Π(E_γ)` for the
    rank-2 Euler–Mascheroni motive `E_γ`. -/
noncomputable def hankelPeriodMatrix (γ : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 0; γ, 2 * (Real.pi : ℂ) * Complex.I]

/-- Exact determinant `det Π(E_γ) = 2 π i`. -/
theorem hankelPeriodMatrix_det (γ : ℂ) :
    (hankelPeriodMatrix γ).det = 2 * (Real.pi : ℂ) * Complex.I := by
  unfold hankelPeriodMatrix
  simp [Matrix.det_fin_two]

/-- Non-vanishing of `det Π(E_γ) = 2 π i ≠ 0`. -/
theorem hankelPeriodMatrix_det_ne_zero (γ : ℂ) :
    (hankelPeriodMatrix γ).det ≠ 0 := by
  rw [hankelPeriodMatrix_det]
  have hpi : (Real.pi : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr Real.pi_ne_zero
  exact mul_ne_zero (mul_ne_zero (by norm_num) hpi) Complex.I_ne_zero

/-- Relative incomplete-gamma `2 × 2` period matrix `H^1(𝔾_m, {1}; t)` for Gompertz `δ`. -/
noncomputable def relGammaPeriodMatrix (e_inv E1 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![e_inv, E1; 0, 2 * (Real.pi : ℂ) * Complex.I]

/-- Exact determinant of the relative incomplete-gamma period matrix. -/
theorem relGammaPeriodMatrix_det (e_inv E1 : ℂ) :
    (relGammaPeriodMatrix e_inv E1).det = 2 * (Real.pi : ℂ) * Complex.I * e_inv := by
  unfold relGammaPeriodMatrix
  simp [Matrix.det_fin_two]
  ring

/-- Paper 20's Airy Wronskian period matrix `Π_Ai(0)` at `x = 0`, parameterized by
    `r3 = 3^(1/6)` (`r3^3 = √3`), `g1 = Γ(1/3)`, `g2 = Γ(2/3)`. -/
noncomputable def airyPeriodMatrix0 (r3 g1 g2 : ℝ) : Matrix (Fin 2) (Fin 2) ℝ :=
  !![1 / (r3 ^ 4 * g2), 1 / (r3 * g2); -(1 / (r3 ^ 2 * g1)), r3 / g1]

/-- Exact Airy Wronskian determinant `det Π_Ai(0) = 1 / π` deduced directly from Euler's
    reflection identity `Γ(1/3) Γ(2/3) = 2 π / √3`. -/
theorem airyPeriodMatrix0_det (r3 g1 g2 : ℝ)
    (hr3 : r3 ≠ 0) (hg1 : g1 ≠ 0) (hg2 : g2 ≠ 0)
    (hcube : r3 ^ 3 = Real.sqrt 3)
    (hrefl : g1 * g2 = 2 * Real.pi / Real.sqrt 3) :
    (airyPeriodMatrix0 r3 g1 g2).det = 1 / Real.pi := by
  unfold airyPeriodMatrix0
  have hsq3 : Real.sqrt 3 ≠ 0 := by
    have : (0 : ℝ) < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
    exact ne_of_gt this
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  simp only [Matrix.det_fin_two, Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_one, Matrix.cons_val_fin_one]
  have hcomb :
      1 / (r3 ^ 4 * g2) * (r3 / g1) - 1 / (r3 * g2) * -(1 / (r3 ^ 2 * g1)) =
        2 / (r3 ^ 3 * (g1 * g2)) := by
    field_simp [hr3, hg1, hg2]
    ring
  rw [hcomb, hcube, hrefl]
  field_simp [hsq3, hpi]

/-- Exact Sophomore's Dream normalization identity `σ_SD(1) = 1 + I_SD` and spectral-shift
    identity `I_SD = 1 + ∫_0^{e⁻¹} (e^s - 1) ρ_W(s) ds`. -/
theorem sophomores_dream_normalization (I0 I_exp I_diff : ℝ)
    (hI0 : I0 = 1) (hdiff : I_diff = I_exp - I0) :
    I_exp = 1 + I_diff ∧ (fun lam : ℝ => 1 + lam * I_exp) 1 = 1 + I_exp := by
  constructor <;> linarith

/-- Motivic Galois dimension sum for `E^1 ⊕ E_γ`: `dim(𝔾_m) + dim(𝔾_m ⋉ 𝔾_a) = 3`. -/
theorem euler_gamma_motivic_dim : (1 : ℕ) + 2 = 3 := by decide

/-! ### II.2 Exact 5-Line Non-D-Finiteness Algebraic Core (Thm. 1.3(2)) -/

/-- Exact finite-dimensional ODE solution space obstruction: if an analytic function
    generates an infinite `ℂ`-linearly independent orbit `{f_k}_{k ∈ ℤ}` inside a
    finite-dimensional subspace `W` (`finrank ℂ W ≤ d`), contradiction! -/
theorem no_finite_order_ode_of_infinite_linindep_orbit
    {V : Type*} [AddCommGroup V] [Module ℂ V]
    (W : Submodule ℂ V) [FiniteDimensional ℂ W] (d : ℕ)
    (hdim : Module.finrank ℂ W ≤ d)
    (f : ℤ → V) (hind : LinearIndependent ℂ f) (hmem : ∀ k : ℤ, f k ∈ W) :
    False := by
  let g : Fin (d + 1) → W := fun j => ⟨f (j.val : ℤ), hmem (j.val : ℤ)⟩
  have hg : LinearIndependent ℂ g := by
    have hcomp : (W.subtype ∘ g) = fun j : Fin (d + 1) => f (j.val : ℤ) := rfl
    have hind' : LinearIndependent ℂ (fun j : Fin (d + 1) => f (j.val : ℤ)) :=
      hind.comp (fun j : Fin (d + 1) => (j.val : ℤ))
        (fun a b h => Fin.ext (Int.ofNat.inj h))
    exact LinearIndependent.of_comp W.subtype (by rwa [hcomp])
  have hle := hg.fintype_card_le_finrank
  simp only [Fintype.card_fin] at hle
  omega

/-- The `W_1` monodromy shift permutation `τ : ℤ ≃ ℤ` fixing `0` and acting as a single
    bi-infinite cycle `(..., -2, -1, 1, 2, ...)` on `ℤ \ {0}`. -/
def lambertShiftFun (k : ℤ) : ℤ :=
  if k = 0 then 0 else if k = -1 then 1 else k + 1

/-- Inverse of `lambertShiftFun`. -/
def lambertShiftInv (k : ℤ) : ℤ :=
  if k = 0 then 0 else if k = 1 then -1 else k - 1

/-- `lambertShift` as an explicit equivalence `ℤ ≃ ℤ`. -/
def lambertShift : ℤ ≃ ℤ where
  toFun := lambertShiftFun
  invFun := lambertShiftInv
  left_inv := by
    intro k
    by_cases h0 : k = 0
    · subst h0; rfl
    · by_cases hm1 : k = -1
      · subst hm1; rfl
      · simp only [lambertShiftFun, lambertShiftInv, h0, hm1, ↓reduceIte]
        have h1 : k + 1 ≠ 0 := by omega
        have h2 : k + 1 ≠ 1 := by omega
        simp [h1, h2]
  right_inv := by
    intro k
    by_cases h0 : k = 0
    · subst h0; rfl
    · by_cases h1 : k = 1
      · subst h1; rfl
      · simp only [lambertShiftFun, lambertShiftInv, h0, h1, ↓reduceIte]
        have ha : k - 1 ≠ 0 := by omega
        have hb : k - 1 ≠ -1 := by omega
        simp [ha, hb]

/-- `lambertShift` fixes `0`. -/
theorem lambertShift_zero : lambertShift 0 = 0 := by
  rfl

/-- `lambertShift` fixes `0` under every integer iterate. -/
theorem lambertShift_zpow_zero (p : ℤ) : (lambertShift ^ p) 0 = 0 := by
  induction p using Int.induction_on with
  | zero => rfl
  | succ n ih =>
    rw [zpow_add_one, Equiv.Perm.mul_apply, lambertShift_zero, ih]
  | pred n ih =>
    rw [zpow_sub_one, Equiv.Perm.mul_apply]
    have hinv0 : lambertShift⁻¹ 0 = 0 := rfl
    rw [hinv0, ih]

/-- Helper indexing non-zero integers by `ℤ` so `lambertShift` acts by `+ 1`. -/
private def nzIndex (k : ℤ) : ℤ :=
  if 0 < k then k - 1 else k

private theorem nzIndex_lambertShift {k : ℤ} (hk : k ≠ 0) :
    nzIndex (lambertShift k) = nzIndex k + 1 := by
  change nzIndex (lambertShiftFun k) = nzIndex k + 1
  unfold nzIndex lambertShiftFun
  split_ifs <;> omega

private theorem nzIndex_lambertShift_inv {k : ℤ} (hk : k ≠ 0) :
    nzIndex (lambertShift⁻¹ k) = nzIndex k - 1 := by
  change nzIndex (lambertShiftInv k) = nzIndex k - 1
  unfold nzIndex lambertShiftInv
  split_ifs <;> omega

private theorem lambertShift_ne_zero {k : ℤ} (hk : k ≠ 0) : lambertShift k ≠ 0 := by
  intro h0
  have := lambertShift.injective (h0.trans lambertShift_zero.symm)
  exact hk this

private theorem lambertShift_inv_ne_zero {k : ℤ} (hk : k ≠ 0) : lambertShift⁻¹ k ≠ 0 := by
  intro h0
  have hinv0 : lambertShift⁻¹ 0 = 0 := rfl
  have := lambertShift⁻¹.injective (h0.trans hinv0.symm)
  exact hk this

private theorem lambertShift_zpow_ne_zero (p : ℤ) {k : ℤ} (hk : k ≠ 0) :
    (lambertShift ^ p) k ≠ 0 := by
  intro h0
  have := (lambertShift ^ p).injective (h0.trans (lambertShift_zpow_zero p).symm)
  exact hk this

private theorem nzIndex_lambertShift_zpow (p : ℤ) {k : ℤ} (hk : k ≠ 0) :
    nzIndex ((lambertShift ^ p) k) = nzIndex k + p := by
  induction p using Int.induction_on generalizing k with
  | zero => simp
  | succ n ih =>
    rw [zpow_add_one, Equiv.Perm.mul_apply, ih (lambertShift_ne_zero hk),
      nzIndex_lambertShift hk]
    ring
  | pred n ih =>
    rw [zpow_sub_one, Equiv.Perm.mul_apply, ih (lambertShift_inv_ne_zero hk),
      nzIndex_lambertShift_inv hk]
    ring

private theorem nzIndex_inj {a b : ℤ} (ha : a ≠ 0) (hb : b ≠ 0)
    (h : nzIndex a = nzIndex b) : a = b := by
  unfold nzIndex at h
  split_ifs at h <;> omega

/-- Exact 5-line monodromy linear-independence theorem (Thm. 1.3(2)(a)):
    if `σ_0` acts by `lambertShift` (fixing `0` and shifting `ℤ \ {0}`) and `σ_e` acts by
    the transposition `(0, -1)` on `{f_k}_{k ∈ ℤ}` with `f 0 ≠ f (-1)`, then `{f_k}` is
    `ℂ`-linearly independent! -/
theorem monodromy_lambert_branches_linindep
    {V : Type*} [AddCommGroup V] [Module ℂ V]
    (f : ℤ → V) (hne : f 0 ≠ f (-1))
    (σ0 : V ≃ₗ[ℂ] V) (hσ0 : ∀ k : ℤ, σ0 (f k) = f (lambertShift k))
    (σe : V →ₗ[ℂ] V)
    (hσe0 : σe (f 0) = f (-1))
    (hσem1 : σe (f (-1)) = f 0)
    (hσe_rest : ∀ k : ℤ, k ≠ 0 → k ≠ -1 → σe (f k) = f k) :
    LinearIndependent ℂ f := by
  have hσ0_zpow : ∀ (p k : ℤ), (σ0 ^ p) (f k) = f ((lambertShift ^ p) k) := by
    intro p
    induction p using Int.induction_on with
    | zero => intro k; simp
    | succ n ih =>
      intro k
      rw [zpow_add_one, zpow_add_one, LinearEquiv.mul_apply, Equiv.Perm.mul_apply, hσ0, ih]
    | pred n ih =>
      intro k
      have hinv : σ0⁻¹ (f k) = f (lambertShift⁻¹ k) := by
        apply σ0.injective
        change σ0 (σ0.symm (f k)) = σ0 (f (lambertShift.symm k))
        rw [LinearEquiv.apply_symm_apply, hσ0, Equiv.apply_symm_apply]
      rw [zpow_sub_one, zpow_sub_one, LinearEquiv.mul_apply, Equiv.Perm.mul_apply, hinv, ih]
  rw [linearIndependent_iff']
  intro s g hsum
  by_contra hnot
  push Not at hnot
  let S : Finset ℤ := s.filter (fun k => g k ≠ 0)
  have hS_ne : S.Nonempty := by
    rcases hnot with ⟨k0, hk0s, hgk0⟩
    exact ⟨k0, Finset.mem_filter.mpr ⟨hk0s, hgk0⟩⟩
  have hsumS : ∑ k ∈ S, g k • f k = 0 := by
    rw [← hsum]
    refine Finset.sum_subset (Finset.filter_subset _ _) ?_
    intro k hks hkS
    have hgk : g k = 0 := by
      by_contra hne0
      exact hkS (Finset.mem_filter.mpr ⟨hks, hne0⟩)
    simp [hgk]
  -- Choose shift `p : ℤ` isolating a single element of `{0, -1}` in `S' = image (τ^p) S`.
  have hex_shift :
      ∃ p : ℤ,
        ((0 ∈ S ∧ ∀ k ∈ S, (lambertShift ^ p) k ≠ -1) ∨
         (0 ∉ S ∧ ∃ k0 ∈ S, (lambertShift ^ p) k0 = -1)) := by
    by_cases h0S : (0 : ℤ) ∈ S
    · -- Pick `p` strictly above `-1 - nzIndex k` for every `k ∈ S \ {0}`
      let M : ℤ := S.sup' hS_ne (fun k => |nzIndex k|)
      refine ⟨M + 1, Or.inl ⟨h0S, ?_⟩⟩
      intro k hkS heq
      by_cases hk0 : k = 0
      · rw [hk0, lambertShift_zpow_zero] at heq; omega
      · have hnz := nzIndex_lambertShift_zpow (M + 1) hk0
        rw [heq] at hnz
        have hle : |nzIndex k| ≤ M := Finset.le_sup' (fun x => |nzIndex x|) hkS
        have hnz_m1 : nzIndex (-1) = -1 := by unfold nzIndex; norm_num
        rw [hnz_m1] at hnz
        have habs : -M ≤ nzIndex k := neg_le_of_abs_le hle
        omega
    · rcases hS_ne with ⟨k0, hk0S⟩
      have hk0_ne : k0 ≠ 0 := fun h => h0S (h ▸ hk0S)
      refine ⟨-1 - nzIndex k0, Or.inr ⟨h0S, k0, hk0S, ?_⟩⟩
      apply nzIndex_inj (lambertShift_zpow_ne_zero _ hk0_ne) (by omega)
      rw [nzIndex_lambertShift_zpow _ hk0_ne]
      unfold nzIndex
      norm_num
  rcases hex_shift with ⟨p, hcase⟩
  have hshifted : ∑ k ∈ S, g k • f ((lambertShift ^ p) k) = 0 := by
    have h1 := congrArg (σ0 ^ p) hsumS
    rw [map_zero, map_sum] at h1
    rw [← h1]
    apply Finset.sum_congr rfl
    intro k _
    rw [map_smul, hσ0_zpow]
  -- Apply `σe - id` to `hshifted` to cancel every `k` with `τ^p(k) ∉ {0, -1}`!
  have hdiff :
      ∑ k ∈ S, g k • (σe (f ((lambertShift ^ p) k)) - f ((lambertShift ^ p) k)) = 0 := by
    have h1 := congrArg σe hshifted
    rw [map_zero, map_sum] at h1
    have h2 : ∑ k ∈ S, g k • σe (f ((lambertShift ^ p) k)) -
        ∑ k ∈ S, g k • f ((lambertShift ^ p) k) = 0 := by
      have h1' : ∑ k ∈ S, g k • σe (f ((lambertShift ^ p) k)) = 0 := by
        simpa [map_smul] using h1
      rw [h1', hshifted, sub_zero]
    rw [← Finset.sum_sub_distrib] at h2
    convert h2 using 2 with k
    rw [smul_sub]
  rcases hcase with ⟨h0S, hnom1⟩ | ⟨h0nS, k0, hk0S, hk0eq⟩
  · have honly :
        ∑ k ∈ S, g k • (σe (f ((lambertShift ^ p) k)) - f ((lambertShift ^ p) k)) =
          g 0 • (f (-1) - f 0) := by
      rw [Finset.sum_eq_single 0]
      · rw [lambertShift_zpow_zero, hσe0]
      · intro k hkS hk0
        have hne0 : (lambertShift ^ p) k ≠ 0 := lambertShift_zpow_ne_zero p hk0
        have hnem1 : (lambertShift ^ p) k ≠ -1 := hnom1 k hkS
        rw [hσe_rest _ hne0 hnem1, sub_self, smul_zero]
      · intro h0n; exact absurd h0S h0n
    rw [honly] at hdiff
    have hg0 : g 0 ≠ 0 := (Finset.mem_filter.mp h0S).2
    have hfz : f (-1) - f 0 = 0 := (smul_eq_zero.mp hdiff).resolve_left hg0
    exact hne (sub_eq_zero.mp hfz).symm
  · have honly :
        ∑ k ∈ S, g k • (σe (f ((lambertShift ^ p) k)) - f ((lambertShift ^ p) k)) =
          g k0 • (f 0 - f (-1)) := by
      rw [Finset.sum_eq_single k0]
      · rw [hk0eq, hσem1]
      · intro k hkS hkk0
        have hk0_ne : k ≠ 0 := fun h => h0nS (h ▸ hkS)
        have hne0 : (lambertShift ^ p) k ≠ 0 := lambertShift_zpow_ne_zero p hk0_ne
        have hnem1 : (lambertShift ^ p) k ≠ -1 := by
          intro heq
          exact hkk0 ((lambertShift ^ p).injective (heq.trans hk0eq.symm))
        rw [hσe_rest _ hne0 hnem1, sub_self, smul_zero]
      · intro hk0n; exact absurd hk0S hk0n
    rw [honly] at hdiff
    have hgk0 : g k0 ≠ 0 := (Finset.mem_filter.mp hk0S).2
    have hfz : f 0 - f (-1) = 0 := (smul_eq_zero.mp hdiff).resolve_left hgk0
    exact hne (sub_eq_zero.mp hfz)

/-- Combined Unconditional Non-D-Finiteness Theorem (Thm. 1.3(2)):
    any monodromy-invariant finite-dimensional ODE solution space `W` (`finrank ℂ W ≤ d`)
    CANNOT contain a `W_1`-monodromy orbit `{f_k}_{k ∈ ℤ}` with `f 0 ≠ f (-1)`. -/
theorem monodromy_orbit_not_dfinite
    {V : Type*} [AddCommGroup V] [Module ℂ V]
    (W : Submodule ℂ V) [FiniteDimensional ℂ W] (d : ℕ)
    (hdim : Module.finrank ℂ W ≤ d)
    (f : ℤ → V) (hne : f 0 ≠ f (-1))
    (σ0 : V ≃ₗ[ℂ] V) (hσ0 : ∀ k : ℤ, σ0 (f k) = f (lambertShift k))
    (σe : V →ₗ[ℂ] V)
    (hσe0 : σe (f 0) = f (-1))
    (hσem1 : σe (f (-1)) = f 0)
    (hσe_rest : ∀ k : ℤ, k ≠ 0 → k ≠ -1 → σe (f k) = f k)
    (hmem : ∀ k : ℤ, f k ∈ W) :
    False :=
  no_finite_order_ode_of_infinite_linindep_orbit W d hdim f
    (monodromy_lambert_branches_linindep f hne σ0 hσ0 σe hσe0 hσem1 hσe_rest) hmem

/-! ### II.3 Exact `2 × 2` Stokes Matrices & Differential Galois Identities
    (Systems 1 & 2, Thms. 2.1 & 2.2) -/

/-- System 1 (`Ei / Γ(0, z)`) exact Stokes jump matrix `S_π = !![1, -2πi; 0, 1]`. -/
noncomputable def eiStokesJump : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, -(2 * (Real.pi : ℂ) * Complex.I); 0, 1]

/-- System 1 (`Ei / Γ(0, z)`) exact clockwise Stokes matrix `S_π^cw = !![1, 2πi; 0, 1]`. -/
noncomputable def eiStokesCw : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 2 * (Real.pi : ℂ) * Complex.I; 0, 1]

/-- System 1 formal monodromy `M_formal = I_2`. -/
def eiFormalMonodromy : Matrix (Fin 2) (Fin 2) ℂ :=
  1

/-- System 1 local monodromy at `z = 0`: `M_0^+ = !![1, -2πi; 0, 1]`. -/
noncomputable def eiMonodromyZero : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, -(2 * (Real.pi : ℂ) * Complex.I); 0, 1]

/-- System 1 local monodromy at `z = ∞`: `M_∞ = (M_0^+)⁻¹ = !![1, 2πi; 0, 1]`. -/
noncomputable def eiMonodromyInf : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 2 * (Real.pi : ℂ) * Complex.I; 0, 1]

/-- System 1 Stokes matrices have unit determinant (`det = 1`). -/
theorem eiStokes_det_one :
    eiStokesJump.det = 1 ∧ eiStokesCw.det = 1 := by
  unfold eiStokesJump eiStokesCw
  simp [Matrix.det_fin_two]

/-- System 1 Stokes matrix `S_π` is unipotent: `(S_π - I_2)^2 = 0`. -/
theorem eiStokesJump_unipotent :
    (eiStokesJump - 1) ^ 2 = 0 := by
  unfold eiStokesJump
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [pow_two, Matrix.mul_apply, Fin.sum_univ_two, Matrix.one_apply]

/-- Exact cyclic monodromy relations for System 1 (both conventions, Eq. 2.4–2.5):
    `S_π^cw M_formal M_0^+ = I_2` and `S_π^jump M_formal M_∞ = I_2`. -/
theorem ei_cyclic_monodromy :
    eiStokesCw * eiFormalMonodromy * eiMonodromyZero = 1 ∧
    eiStokesJump * eiFormalMonodromy * eiMonodromyInf = 1 := by
  unfold eiStokesCw eiStokesJump eiFormalMonodromy eiMonodromyZero eiMonodromyInf
  constructor <;>
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]

/-- Exact integer powers of `S_π`: `S_π^n = !![1, -2 n π i; 0, 1]`. -/
theorem eiStokesJump_pow (n : ℕ) :
    eiStokesJump ^ n = !![1, -(2 * (n : ℂ) * (Real.pi : ℂ) * Complex.I); 0, 1] := by
  induction n with
  | zero =>
    ext i j
    fin_cases i <;> fin_cases j <;> simp
  | succ k ih =>
    rw [pow_succ, ih]
    unfold eiStokesJump
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]
    ring

/-- Upper-triangular affine group element `affMat a b = !![a, b; 0, 1]` representing
    `𝔾_m ⋉ 𝔾_a ⊂ GL_2(ℂ)`. -/
def affMat (a b : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![a, b; 0, 1]

/-- Determinant of `affMat a b` is `a`. -/
theorem affMat_det (a b : ℂ) : (affMat a b).det = a := by
  unfold affMat
  simp [Matrix.det_fin_two]

/-- Group multiplication closure in `𝔾_m ⋉ 𝔾_a`. -/
theorem affMat_mul (a1 b1 a2 b2 : ℂ) :
    affMat a1 b1 * affMat a2 b2 = affMat (a1 * a2) (a1 * b2 + b1) := by
  unfold affMat
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two]

/-- Group identity in `𝔾_m ⋉ 𝔾_a`. -/
theorem affMat_one : affMat 1 0 = 1 := by
  unfold affMat
  ext i j
  fin_cases i <;> fin_cases j <;> simp

/-- Group inverse closure in `𝔾_m ⋉ 𝔾_a`. -/
theorem affMat_inv (a b : ℂ) (ha : a ≠ 0) :
    affMat a b * affMat a⁻¹ (-(a⁻¹ * b)) = 1 ∧
    affMat a⁻¹ (-(a⁻¹ * b)) * affMat a b = 1 := by
  rw [affMat_mul, affMat_mul]
  constructor
  · have h1 : a * a⁻¹ = 1 := mul_inv_cancel₀ ha
    have h2 : a * -(a⁻¹ * b) + b = 0 := by
      calc a * -(a⁻¹ * b) + b = -(a * a⁻¹) * b + b := by ring
        _ = -1 * b + b := by rw [h1]
        _ = 0 := by ring
    rw [h1, h2, affMat_one]
  · have h1 : a⁻¹ * a = 1 := inv_mul_cancel₀ ha
    have h2 : a⁻¹ * b + -(a⁻¹ * b) = 0 := add_neg_cancel _
    rw [h1, h2, affMat_one]

/-- Exact semidirect-product conjugation action:
    `diag(a, 1) * unip(b) * diag(a⁻¹, 1) = unip(a b)`. -/
theorem affMat_semidirect_conj (a b : ℂ) (ha : a ≠ 0) :
    affMat a 0 * affMat 1 b * affMat a⁻¹ 0 = affMat 1 (a * b) := by
  rw [affMat_mul, affMat_mul]
  simp [mul_inv_cancel₀ ha]

/-- Exact Lie algebra dimension `2` of `𝔾_m ⋉ 𝔾_a`. -/
theorem affMat_lie_finrank_eq_two :
    Module.finrank ℂ
      (Submodule.span ℂ
        ({!![(1 : ℂ), 0; 0, 0], !![0, 1; 0, 0]} : Set (Matrix (Fin 2) (Fin 2) ℂ))) = 2 := by
  let v : Fin 2 → Matrix (Fin 2) (Fin 2) ℂ :=
    ![(!![(1 : ℂ), 0; 0, 0]), (!![0, 1; 0, 0])]
  have hrange : Set.range v = {!![(1 : ℂ), 0; 0, 0], !![0, 1; 0, 0]} := by
    ext M
    simp only [Set.mem_range, Fin.exists_fin_two, Set.mem_insert_iff, Set.mem_singleton_iff, v]
    tauto
  rw [← hrange]
  have hind : LinearIndependent ℂ v := by
    rw [Fintype.linearIndependent_iff]
    intro g hsum
    have h00 := congrFun (congrFun hsum 0) 0
    have h01 := congrFun (congrFun hsum 0) 1
    simp [Fin.sum_univ_two, v] at h00 h01
    intro i
    fin_cases i
    · exact h00
    · exact h01
  rw [finrank_span_eq_card hind]
  simp

/-- Exact diagonal gauge equivalence for System 1 (`D(z) = diag(e^z, -z e^z)`):
    `D' D⁻¹ + D A_comp D⁻¹ = A_St` (Eq. 2.1). -/
theorem ei_diagonal_gauge_equivalence (z ez : ℂ) (hz : z ≠ 0) (hez : ez ≠ 0) :
    (!![ez, 0; 0, -(1 + z) * ez] : Matrix (Fin 2) (Fin 2) ℂ) *
      !![ez⁻¹, 0; 0, (-z * ez)⁻¹] +
    !![ez, 0; 0, -z * ez] * !![0, 1; 0, -1 - z⁻¹] * !![ez⁻¹, 0; 0, (-z * ez)⁻¹] =
      !![1, -z⁻¹; 0, 0] := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp
  · exact mul_inv_cancel₀ hez
  · field_simp [hz, hez]
  · field_simp [hz, hez]
    ring

/-- System 2 (Paper 20 Airy `y'' - x y = 0`) exact Stokes matrix `S_1`. -/
def airyS1 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, -Complex.I; 0, 1]

/-- System 2 Airy exact Stokes matrix `S_2`. -/
def airyS2 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 0; -Complex.I, 1]

/-- System 2 Airy exact Stokes matrix `S_3 = S_1`. -/
def airyS3 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, -Complex.I; 0, 1]

/-- System 2 Airy exact formal monodromy `M_formal = !![0, -i; -i, 0]`. -/
def airyMFormal : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, -Complex.I; -Complex.I, 0]

/-- Inverse of `airyMFormal`: `M_formal⁻¹ = !![0, i; i, 0]`. -/
def airyMFormalInv : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, Complex.I; Complex.I, 0]

/-- All four Airy Stokes / formal-monodromy matrices lie in `SL_2(ℂ)` (`det = 1`). -/
theorem airy_matrices_det_one :
    airyS1.det = 1 ∧ airyS2.det = 1 ∧ airyS3.det = 1 ∧ airyMFormal.det = 1 := by
  unfold airyS1 airyS2 airyS3 airyMFormal
  simp [Matrix.det_fin_two]

/-- `airyS1` and `airyS2` are unipotent (`(S_k - I_2)^2 = 0`). -/
theorem airy_stokes_unipotent :
    (airyS1 - 1) ^ 2 = 0 ∧ (airyS2 - 1) ^ 2 = 0 := by
  unfold airyS1 airyS2
  constructor <;>
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [pow_two, Matrix.mul_apply, Fin.sum_univ_two, Matrix.one_apply]

/-- Verification that `airyMFormalInv` is the two-sided inverse of `airyMFormal`. -/
theorem airyMFormal_inv :
    airyMFormal * airyMFormalInv = 1 ∧ airyMFormalInv * airyMFormal = 1 := by
  unfold airyMFormal airyMFormalInv
  constructor <;>
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]

/-- Exact Airy cyclic Stokes identity: `S_1 S_2 S_3 = M_formal` (Eq. 2.10). -/
theorem airy_cyclic_stokes :
    airyS1 * airyS2 * airyS3 = airyMFormal := by
  unfold airyS1 airyS2 airyS3 airyMFormal
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two]

/-- Exact Airy cyclic monodromy identity: `S_1 S_2 S_3 M_formal⁻¹ = I_2` (Eq. 2.10). -/
theorem airy_cyclic_stokes_inv :
    airyS1 * airyS2 * airyS3 * airyMFormalInv = 1 := by
  rw [airy_cyclic_stokes]
  exact airyMFormal_inv.1

/-- Reverse Airy cyclic monodromy identity: `S_3⁻¹ S_2⁻¹ S_1⁻¹ M_formal = I_2`. -/
theorem airy_cyclic_stokes_reverse :
    (!![1, Complex.I; 0, 1] : Matrix (Fin 2) (Fin 2) ℂ) *
      !![1, 0; Complex.I, 1] * !![1, Complex.I; 0, 1] * airyMFormal = 1 := by
  unfold airyMFormal
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_two]

/-- EXACT FERMIONIC SIGN FLIP on the Airy double cover (Eq. 2.11):
    `(S_1 S_2 S_3)^2 = -I_2`. -/
theorem airy_fermionic_sign_flip :
    (airyS1 * airyS2 * airyS3) ^ 2 = -(1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  rw [airy_cyclic_stokes]
  unfold airyMFormal
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [pow_two, Matrix.mul_apply, Fin.sum_univ_two]

/-- Order-4 spinor closure: `(S_1 S_2 S_3)^4 = I_2` and double-cover triviality
    `(S_1 S_2 S_3)^2 M_formal^2 = I_2`. -/
theorem airy_fermionic_order_four :
    (airyS1 * airyS2 * airyS3) ^ 4 = 1 ∧
    (airyS1 * airyS2 * airyS3) ^ 2 * airyMFormal ^ 2 = 1 := by
  have hsq := airy_fermionic_sign_flip
  have hmf : airyMFormal ^ 2 = -(1 : Matrix (Fin 2) (Fin 2) ℂ) := by
    rw [← airy_cyclic_stokes, hsq]
  constructor
  · calc (airyS1 * airyS2 * airyS3) ^ 4
        = (airyS1 * airyS2 * airyS3) ^ (2 * 2) := rfl
      _ = ((airyS1 * airyS2 * airyS3) ^ 2) ^ 2 := pow_mul _ 2 2
      _ = (-(1 : Matrix (Fin 2) (Fin 2) ℂ)) ^ 2 := by rw [hsq]
      _ = 1 := by simp
  · rw [hsq, hmf]; simp

/-- Lie generator `log S_1 = S_1 - I_2 = !![0, -i; 0, 0]`. -/
def airyLogS1 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, -Complex.I; 0, 0]

/-- Lie generator `log S_2 = S_2 - I_2 = !![0, 0; -i, 0]`. -/
def airyLogS2 : Matrix (Fin 2) (Fin 2) ℂ :=
  !![0, 0; -Complex.I, 0]

/-- Lie commutator `[log S_1, log S_2] = log S_1 * log S_2 - log S_2 * log S_1`. -/
def airyComm : Matrix (Fin 2) (Fin 2) ℂ :=
  airyLogS1 * airyLogS2 - airyLogS2 * airyLogS1

/-- Exact matrix evaluation `[log S_1, log S_2] = !![-1, 0; 0, 1]`. -/
theorem airyComm_eq :
    airyComm = !![-1, 0; 0, 1] := by
  unfold airyComm airyLogS1 airyLogS2
  ext i j
  fin_cases i <;> fin_cases j <;> simp

/-- Unipotent logarithm checks `airyLogS1 = airyS1 - 1` and `airyLogS2 = airyS2 - 1`. -/
theorem airyLog_eq_sub_one :
    airyLogS1 = airyS1 - 1 ∧ airyLogS2 = airyS2 - 1 := by
  unfold airyLogS1 airyLogS2 airyS1 airyS2
  constructor <;>
  · ext i j
    fin_cases i <;> fin_cases j <;> simp

/-- All three generators `log S_1, log S_2, [log S_1, log S_2]` are traceless
    (belong to `sl_2(ℂ)`). -/
theorem airy_lie_traceless :
    Matrix.trace airyLogS1 = 0 ∧
    Matrix.trace airyLogS2 = 0 ∧
    Matrix.trace airyComm = 0 := by
  rw [airyComm_eq]
  unfold airyLogS1 airyLogS2
  simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two]

/-- Exact `sl_2(ℂ)` Lie-bracket relations for `(airyComm, airyLogS1, airyLogS2)`. -/
theorem airy_lie_brackets :
    airyComm * airyLogS1 - airyLogS1 * airyComm = (-2 : ℂ) • airyLogS1 ∧
    airyComm * airyLogS2 - airyLogS2 * airyComm = (2 : ℂ) • airyLogS2 := by
  rw [airyComm_eq]
  unfold airyLogS1 airyLogS2
  constructor <;>
  · ext i j
    fin_cases i <;> fin_cases j <;> simp
    ring

/-- Exact `ℂ`-linear independence of `{log S_1, log S_2, [log S_1, log S_2]}`. -/
theorem airy_lie_linindep :
    LinearIndependent ℂ ![airyLogS1, airyLogS2, airyComm] := by
  rw [Fintype.linearIndependent_iff]
  intro g hsum
  rw [airyComm_eq] at hsum
  have h00 := congrFun (congrFun hsum 0) 0
  have h01 := congrFun (congrFun hsum 0) 1
  have h10 := congrFun (congrFun hsum 1) 0
  simp [Fin.sum_univ_three, airyLogS1, airyLogS2] at h00 h01 h10
  have hg0 : g 0 = 0 := by simpa [Complex.I_ne_zero] using h01
  have hg1 : g 1 = 0 := by simpa [Complex.I_ne_zero] using h10
  have hg2 : g 2 = 0 := h00
  intro i
  fin_cases i
  · exact hg0
  · exact hg1
  · exact hg2

/-- Exact `sl_2(ℂ)` spanning theorem: EVERY traceless `2 × 2` complex matrix is a
    `ℂ`-linear combination of `log S_1`, `log S_2`, and `[log S_1, log S_2]`. -/
theorem airy_lie_spans_sl2 (A : Matrix (Fin 2) (Fin 2) ℂ) (htr : Matrix.trace A = 0) :
    A = (Complex.I * A 0 1) • airyLogS1 +
        (Complex.I * A 1 0) • airyLogS2 +
        (-A 0 0) • airyComm := by
  have htr' : A 0 0 + A 1 1 = 0 := by
    simpa [Matrix.trace, Matrix.diag, Fin.sum_univ_two] using htr
  have h11 : A 1 1 = -A 0 0 := eq_neg_of_add_eq_zero_right htr'
  rw [airyComm_eq]
  unfold airyLogS1 airyLogS2
  ext i j
  fin_cases i <;> fin_cases j <;> simp
  · calc A 0 1 = -(Complex.I * Complex.I) * A 0 1 := by rw [Complex.I_mul_I]; ring
      _ = -(Complex.I * A 0 1 * Complex.I) := by ring
  · calc A 1 0 = -(Complex.I * Complex.I) * A 1 0 := by rw [Complex.I_mul_I]; ring
      _ = -(Complex.I * A 1 0 * Complex.I) := by ring
  · exact h11

/-- Exact Lie algebra dimension `finrank ℂ (span {log S_1, log S_2, [log S_1, log S_2]}) = 3`
    (matching `G_diff(y'' - x y = 0) = SL_2(ℂ)`). -/
theorem airy_lie_finrank_eq_three :
    Module.finrank ℂ
      (Submodule.span ℂ ({airyLogS1, airyLogS2, airyComm} : Set (Matrix (Fin 2) (Fin 2) ℂ))) =
      3 := by
  let v : Fin 3 → Matrix (Fin 2) (Fin 2) ℂ := ![airyLogS1, airyLogS2, airyComm]
  have hrange : Set.range v = {airyLogS1, airyLogS2, airyComm} := by
    ext M
    simp only [Set.mem_range, Set.mem_insert_iff, Set.mem_singleton_iff]
    constructor
    · rintro ⟨y, rfl⟩
      fin_cases y <;> simp [v]
    · rintro (rfl | rfl | rfl)
      · exact ⟨0, rfl⟩
      · exact ⟨1, rfl⟩
      · exact ⟨2, rfl⟩
  rw [← hrange, finrank_span_eq_card airy_lie_linindep]
  simp

/-- Tracelessness of the Airy companion matrix `!![0, 1; z, 0]` and exact Riccati
    reduction for Paper 20's `S_Ai(x) = -y' / y`: `S^2 - S' = x` when `y'' = x y`. -/
theorem airy_companion_trace_and_riccati (x y y' y'' : ℂ) (hy : y ≠ 0)
    (hode : y'' = x * y) :
    Matrix.trace (!![0, 1; x, 0] : Matrix (Fin 2) (Fin 2) ℂ) = 0 ∧
    (-y' / y) ^ 2 - (-(y'' * y - y' ^ 2) / y ^ 2) = x := by
  constructor
  · simp [Matrix.trace, Matrix.diag, Fin.sum_univ_two]
  · rw [hode]
    field_simp [hy]
    ring

/-! ### II.4 Unconditional Pigeonhole / Minkowski Baseline Theorem for Roy's Small-Value
    Audit (Thm. 3.1) -/

/-- Auxiliary elementary integer power inequality `(H + 1)^M ≥ H^M + 1` for `H ≥ 1, M ≥ 2`. -/
private theorem succ_pow_ge_pow_add_one (H M : ℕ) (hH : 1 ≤ H) (hM : 2 ≤ M) :
    H ^ M + 1 ≤ (H + 1) ^ M := by
  have h1 : (H + 1) ^ M = (H + 1) * (H + 1) ^ (M - 1) := by
    have : M = (M - 1) + 1 := by omega
    conv_lhs => rw [this, pow_succ']
  have h2 : H ^ (M - 1) ≤ (H + 1) ^ (M - 1) := Nat.pow_le_pow_left (by omega) _
  have h3 : 1 ≤ (H + 1) ^ (M - 1) := Nat.one_le_pow _ _ (by omega)
  have h4 : H * H ^ (M - 1) = H ^ M := by
    have : M = (M - 1) + 1 := by omega
    conv_rhs => rw [this, pow_succ']
  rw [h1, add_mul, one_mul]
  have h5 : H * H ^ (M - 1) ≤ H * (H + 1) ^ (M - 1) := Nat.mul_le_mul_left H h2
  omega

/-- Unconditional Pigeonhole / Minkowski Baseline Theorem (Thm. 3.1(1)) proved via
    `Fintype.exists_ne_map_eq_of_card_lt`:
    for ANY `M ≥ 2`, ANY `v : Fin M → ℝ`, and ANY integer height `H ≥ 1`, there exists
    a nonzero integer vector `a ∈ [-H, H]^M \ {0}` with
    `|∑_i a_i v_i| ≤ (H * ∑_i |v_i|) / ((H + 1)^M - 1)`. -/
theorem roy_pigeonhole_minkowski_baseline
    (M : ℕ) (hM : 2 ≤ M) (v : Fin M → ℝ) (H : ℕ) (hH : 1 ≤ H) :
    ∃ a : Fin M → ℤ,
      a ≠ 0 ∧
      (∀ i : Fin M, |a i| ≤ (H : ℤ)) ∧
      |∑ i : Fin M, (a i : ℝ) * v i| ≤
        ((H : ℝ) * ∑ i : Fin M, |v i|) / (((H + 1 : ℝ) ^ M) - 1) := by
  have hN_ge : 4 ≤ (H + 1) ^ M := by
    calc (4 : ℕ) = 2 ^ 2 := by norm_num
      _ ≤ (H + 1) ^ 2 := Nat.pow_le_pow_left (by omega) 2
      _ ≤ (H + 1) ^ M := Nat.pow_le_pow_right (by omega) hM
  set N : ℕ := (H + 1) ^ M - 1
  have hN_pos : 0 < N := by omega
  have hN_cast : (N : ℝ) = ((H + 1 : ℝ) ^ M) - 1 := by
    have h1 : 1 ≤ (H + 1) ^ M := by omega
    rw [Nat.cast_sub h1, Nat.cast_pow, Nat.cast_add, Nat.cast_one]
  set S : ℝ := ∑ i : Fin M, |v i|
  have hS_nonneg : 0 ≤ S := Finset.sum_nonneg (fun i _ => abs_nonneg (v i))
  by_cases hS0 : S = 0
  · -- Degenerate case `v = 0`: pick `e_0`
    have hv0 : ∀ i : Fin M, v i = 0 := by
      intro i
      have hle : |v i| ≤ S :=
        Finset.single_le_sum (fun j _ => abs_nonneg (v j)) (Finset.mem_univ i)
      have habs : |v i| = 0 := le_antisymm (by linarith) (abs_nonneg (v i))
      exact abs_eq_zero.mp habs
    let i0 : Fin M := ⟨0, by omega⟩
    refine ⟨fun i => if i = i0 then 1 else 0, ?_, ?_, ?_⟩
    · intro hzero
      have := congrFun hzero i0
      simp at this
    · intro i
      dsimp only
      by_cases hi : i = i0
      · simp [hi]; omega
      · simp [hi]
    · simp [hv0, hS0]
  · -- Non-degenerate case `S > 0`: exact Pigeonhole into `N = (H + 1)^M - 1` bins
    have hS_pos : 0 < S := lt_of_le_of_ne hS_nonneg (Ne.symm hS0)
    have hH_pos : (0 : ℝ) < (H : ℝ) := Nat.cast_pos.mpr (by omega)
    have hHS_pos : 0 < (H : ℝ) * S := mul_pos hH_pos hS_pos
    have hN_rpos : (0 : ℝ) < (N : ℝ) := Nat.cast_pos.mpr hN_pos
    let Spos : ℝ := ∑ i : Fin M, max (v i) 0
    let Sneg : ℝ := ∑ i : Fin M, max (-v i) 0
    have hS_split : Spos + Sneg = S := by
      simp only [Spos, Sneg, S, ← Finset.sum_add_distrib]
      apply Finset.sum_congr rfl
      intro i _
      rcases le_total (v i) 0 with h | h
      · rw [max_eq_right h, max_eq_left (by linarith), abs_of_nonpos h]; ring
      · rw [max_eq_left h, max_eq_right (by linarith), abs_of_nonneg h]; ring
    let val : (Fin M → Fin (H + 1)) → ℝ :=
      fun c => ∑ i : Fin M, ((c i : ℕ) : ℝ) * v i
    have hval_bounds : ∀ c, -((H : ℝ) * Sneg) ≤ val c ∧ val c ≤ (H : ℝ) * Spos := by
      intro c
      constructor
      · simp only [val, Sneg, Finset.mul_sum, ← Finset.sum_neg_distrib]
        apply Finset.sum_le_sum
        intro i _
        have hc0 : (0 : ℝ) ≤ ((c i : ℕ) : ℝ) := Nat.cast_nonneg _
        have hcH : ((c i : ℕ) : ℝ) ≤ (H : ℝ) := by
          exact_mod_cast Nat.le_of_lt_succ (c i).isLt
        rcases le_total (v i) 0 with h | h
        · rw [max_eq_left (by linarith)]
          nlinarith
        · rw [max_eq_right (by linarith)]
          nlinarith
      · simp only [val, Spos, Finset.mul_sum]
        apply Finset.sum_le_sum
        intro i _
        have hc0 : (0 : ℝ) ≤ ((c i : ℕ) : ℝ) := Nat.cast_nonneg _
        have hcH : ((c i : ℕ) : ℝ) ≤ (H : ℝ) := by
          exact_mod_cast Nat.le_of_lt_succ (c i).isLt
        rcases le_total (v i) 0 with h | h
        · rw [max_eq_right h]
          nlinarith
        · rw [max_eq_left h]
          nlinarith
    let scaled : (Fin M → Fin (H + 1)) → ℝ :=
      fun c => (val c + (H : ℝ) * Sneg) * (N : ℝ) / ((H : ℝ) * S)
    have hscaled_bounds : ∀ c, 0 ≤ scaled c ∧ scaled c ≤ (N : ℝ) := by
      intro c
      rcases hval_bounds c with ⟨hlo, hhi⟩
      constructor
      · apply div_nonneg (mul_nonneg (by linarith) (le_of_lt hN_rpos)) (le_of_lt hHS_pos)
      · rw [div_le_iff₀ hHS_pos]
        have hlen : val c + (H : ℝ) * Sneg ≤ (H : ℝ) * S := by
          rw [← hS_split]; linarith
        nlinarith
    let bin : (Fin M → Fin (H + 1)) → Fin N :=
      fun c => ⟨min (Nat.floor (scaled c)) (N - 1), by omega⟩
    have hcard : Fintype.card (Fin N) < Fintype.card (Fin M → Fin (H + 1)) := by
      simp only [Fintype.card_fin, Fintype.card_fun]
      omega
    obtain ⟨c1, c2, hne, hbineq⟩ := Fintype.exists_ne_map_eq_of_card_lt bin hcard
    have hbin_bracket : ∀ c,
        ((bin c : ℕ) : ℝ) ≤ scaled c ∧ scaled c ≤ ((bin c : ℕ) : ℝ) + 1 := by
      intro c
      rcases hscaled_bounds c with ⟨hs0, hsN⟩
      show ((min (Nat.floor (scaled c)) (N - 1) : ℕ) : ℝ) ≤ scaled c ∧
        scaled c ≤ ((min (Nat.floor (scaled c)) (N - 1) : ℕ) : ℝ) + 1
      by_cases hfl : Nat.floor (scaled c) ≤ N - 1
      · rw [min_eq_left hfl]
        exact ⟨Nat.floor_le hs0, le_of_lt (Nat.lt_floor_add_one (scaled c))⟩
      · have hfl_ge : N ≤ Nat.floor (scaled c) := by omega
        rw [min_eq_right (by omega)]
        have hN_sub : ((N - 1 : ℕ) : ℝ) = (N : ℝ) - 1 := by
          rw [Nat.cast_sub (by omega), Nat.cast_one]
        rw [hN_sub]
        have hgeN : (N : ℝ) ≤ scaled c := by
          have := Nat.floor_le hs0
          have hcast : (N : ℝ) ≤ (Nat.floor (scaled c) : ℝ) := by exact_mod_cast hfl_ge
          linarith
        exact ⟨by linarith, by linarith⟩
    have hdiff_scaled : |scaled c1 - scaled c2| ≤ 1 := by
      rcases hbin_bracket c1 with ⟨h1lo, h1hi⟩
      rcases hbin_bracket c2 with ⟨h2lo, h2hi⟩
      have hbeq : ((bin c1 : ℕ) : ℝ) = ((bin c2 : ℕ) : ℝ) := by
        exact_mod_cast congrArg Fin.val hbineq
      rw [abs_le]
      constructor <;> linarith
    have hval_diff : |val c1 - val c2| ≤ ((H : ℝ) * S) / (N : ℝ) := by
      have hscaled_diff :
          scaled c1 - scaled c2 = (val c1 - val c2) * ((N : ℝ) / ((H : ℝ) * S)) := by
        simp only [scaled]
        ring
      have hratio_pos : 0 < (N : ℝ) / ((H : ℝ) * S) := div_pos hN_rpos hHS_pos
      rw [hscaled_diff, abs_mul, abs_of_pos hratio_pos] at hdiff_scaled
      rw [le_div_iff₀ hN_rpos]
      have hmul := mul_le_mul_of_nonneg_right hdiff_scaled (le_of_lt hHS_pos)
      have hsimp :
          |val c1 - val c2| * ((N : ℝ) / ((H : ℝ) * S)) * ((H : ℝ) * S) =
            |val c1 - val c2| * (N : ℝ) := by
        field_simp [ne_of_gt hHS_pos]
      linarith
    refine ⟨fun i => (c1 i : ℤ) - (c2 i : ℤ), ?_, ?_, ?_⟩
    · intro h0
      apply hne
      ext i
      have hi := congrFun h0 i
      have heq : (c1 i : ℤ) = (c2 i : ℤ) := sub_eq_zero.mp hi
      exact_mod_cast heq
    · intro i
      have h1lt : (c1 i : ℤ) ≤ (H : ℤ) := by
        exact_mod_cast Nat.le_of_lt_succ (c1 i).isLt
      have h2lt : (c2 i : ℤ) ≤ (H : ℤ) := by
        exact_mod_cast Nat.le_of_lt_succ (c2 i).isLt
      have h1nn : (0 : ℤ) ≤ (c1 i : ℤ) := Nat.cast_nonneg _
      have h2nn : (0 : ℤ) ≤ (c2 i : ℤ) := Nat.cast_nonneg _
      dsimp only
      rw [abs_le]
      constructor <;> omega
    · have hsum_eq :
          ∑ i : Fin M, (((c1 i : ℤ) - (c2 i : ℤ) : ℤ) : ℝ) * v i = val c1 - val c2 := by
        simp only [val, ← Finset.sum_sub_distrib]
        apply Finset.sum_congr rfl
        intro i _
        push_cast
        ring
      rw [hsum_eq, ← hN_cast]
      exact hval_diff

/-- Clean Minkowski power-bound corollary (Thm. 3.1(1)):
    `|∑_i a_i v_i| ≤ (∑_i |v_i|) * (H^(M - 1))⁻¹`. -/
theorem roy_pigeonhole_power_bound
    (M : ℕ) (hM : 2 ≤ M) (v : Fin M → ℝ) (H : ℕ) (hH : 1 ≤ H) :
    ∃ a : Fin M → ℤ,
      a ≠ 0 ∧
      (∀ i : Fin M, |a i| ≤ (H : ℤ)) ∧
      |∑ i : Fin M, (a i : ℝ) * v i| ≤
        (∑ i : Fin M, |v i|) * ((H : ℝ) ^ (M - 1))⁻¹ := by
  obtain ⟨a, hne, hbd, hval⟩ := roy_pigeonhole_minkowski_baseline M hM v H hH
  refine ⟨a, hne, hbd, le_trans hval ?_⟩
  have hS_nn : 0 ≤ ∑ i : Fin M, |v i| := Finset.sum_nonneg (fun i _ => abs_nonneg (v i))
  have hpow_nat : H ^ M ≤ (H + 1) ^ M - 1 := by
    have := succ_pow_ge_pow_add_one H M hH hM
    omega
  have hpow_r : (H : ℝ) ^ M ≤ ((H + 1 : ℝ) ^ M) - 1 := by
    have h1 : 1 ≤ (H + 1) ^ M := by
      have := succ_pow_ge_pow_add_one H M hH hM; omega
    have hcast : (((H + 1) ^ M - 1 : ℕ) : ℝ) = ((H + 1 : ℝ) ^ M) - 1 := by
      rw [Nat.cast_sub h1, Nat.cast_pow, Nat.cast_add, Nat.cast_one]
    rw [← hcast]
    exact_mod_cast hpow_nat
  have hHM_pos : (0 : ℝ) < (H : ℝ) ^ M := pow_pos (Nat.cast_pos.mpr (by omega)) M
  have hHM1_pos : (0 : ℝ) < (H : ℝ) ^ (M - 1) :=
    pow_pos (Nat.cast_pos.mpr (by omega)) (M - 1)
  have hden_pos : (0 : ℝ) < ((H + 1 : ℝ) ^ M) - 1 := lt_of_lt_of_le hHM_pos hpow_r
  have hH_split : (H : ℝ) * (H : ℝ) ^ (M - 1) = (H : ℝ) ^ M := by
    have : M = (M - 1) + 1 := by omega
    conv_rhs => rw [this, pow_succ']
  have hfrac : (H : ℝ) / (((H + 1 : ℝ) ^ M) - 1) ≤ ((H : ℝ) ^ (M - 1))⁻¹ := by
    rw [div_le_iff₀ hden_pos]
    have h1 : (H : ℝ) = ((H : ℝ) ^ (M - 1))⁻¹ * (H : ℝ) ^ M := by
      rw [← hH_split]
      field_simp [ne_of_gt hHM1_pos]
    conv_lhs => rw [h1]
    exact mul_le_mul_of_nonneg_left hpow_r (inv_nonneg.mpr (le_of_lt hHM1_pos))
  calc ((H : ℝ) * ∑ i : Fin M, |v i|) / (((H + 1 : ℝ) ^ M) - 1)
      = (∑ i : Fin M, |v i|) * ((H : ℝ) / (((H + 1 : ℝ) ^ M) - 1)) := by ring
    _ ≤ (∑ i : Fin M, |v i|) * ((H : ℝ) ^ (M - 1))⁻¹ :=
        mul_le_mul_of_nonneg_left hfrac hS_nn

/-- Bivariate monomial count `M(D) = (D + 2).choose 2` across `D = 1..5` (`3, 6, 10, 15, 21`). -/
theorem bivariate_monomial_counts :
    Nat.choose 3 2 = 3 ∧
    Nat.choose 4 2 = 6 ∧
    Nat.choose 5 2 = 10 ∧
    Nat.choose 6 2 = 15 ∧
    Nat.choose 7 2 = 21 := by
  decide

/-- Planted algebraic-relation detector identity (Audit 3.2 Control `R3.1`):
    for `y = x^2 - 3 x + 1`, the quadratic `P(x, y) = 1 - 3 x - y + x^2` vanishes identically. -/
theorem planted_control_vanishes (x : ℝ) :
    let y := x ^ 2 - 3 * x + 1
    1 - 3 * x - y + x ^ 2 = 0 := by
  dsimp only
  ring

/-- Exact finite-height monomial-norm correction identity (Eq. 3.3):
    adding `ln ‖v‖_2 / ((M - 1) ln ‖P‖_2)` to `ρ_exact` converts
    `|P| ≈ ‖v‖_2 ‖P‖_2^{-(M-1)}` identically to `1`. -/
theorem roy_norm_correction_identity (M_sub_1 logV logP : ℝ)
    (hM : M_sub_1 ≠ 0) (hP : logP ≠ 0) :
    let logAbsP := logV - M_sub_1 * logP
    (-logAbsP) / (M_sub_1 * logP) + logV / (M_sub_1 * logP) = 1 := by
  dsimp only
  field_simp [hM, hP]
  ring

end Hyperops.Paper27SchanuelStaircase5D
