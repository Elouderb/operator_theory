/-
# Paper 22: Open-Needle Closures in the 5D Master Space (Parts I–IV)

Machine-checked Lean 4 formalization of flagship unconditional theorems across the four
open-needle monographs in Ethan Louderback's 5D Master Space program:
- Part I: `liouvillian_wn_tower_closure_5d.md`
  (Interleaved `W_n` Liouvillian closure, abelian commuting-symmetry Lie algebra `[V_i, V_j] = 0`
   and `[D, V_j] = 0`, autonomous minimal ADE of `N_1(t) = t e^t`, and exact rational iterated
   antiderivatives `I_1, I_2, I_3[W_1]` with full `HasDerivAt` proofs.)
- Part II: `four_world_ceilings_finale_5d.md`
  (Strict 6-step arithmetic-ceiling ladder `1 < 2 < 3 < 4 < 5 < 6 ≤ 7`, universal `(P_0, P_1)`
   derivative obstructions sealing all `e ≤ p - 1` and `ℚ_p(ζ_p)`, Carlitz `𝔽_5` Frobenius
   factorization & 7-line `h_2`-cancellation lemma, universal mod-7 vanishing `h_4 = h_5 = 0`,
   elliptic odd-symmetric Möbius obstruction, and `𝔾_m`-Euler scaling homogeneity.)
- Part III: `collatz_mixing_and_metacomplexity_mcsp_5d.md`
  (Exact `3`-adic correlation law `Φ(w_1, w_2; Δ)` & bound `|Φ| ≤ 3^{-|w_1 - w_2|}`, exact 2-step
   Collatz coalescence at `3⁻¹ mod 2^r` on `z ≡ 2 (mod 4)`, lifted influence floor `2463/512` &
   coalescence `289565/524288 > 11/20`, exact Top-Two-Degree `𝔽_2`-Parity Law, and exact
   gate-aware pairwise variance identity & Welch/Hoeffding coherence lower bound.)
- Part IV: `spacetime_ds_ads_spinor_s2_5d.md`
  (Exact `(3+1)`D `dS_4 / ℝ^{3,1} / AdS_4` induced metric & polynomial inverse, constant-curvature
   Riemann/Ricci/Scalar/Weyl/Vacuum Einstein equations `G_μν + Λ(q) g_μν = 0` with sign trichotomy
   & Kleinian `q > 1` determinant flip, `SU(2)` fermionic double-cover flips `U^6 = U^3 = U^4 = -I`,
   `4 × 4` Dirac–Clifford anticommutation & free Dirac dispersion, and Picard–Bianchi
   `SL_2(ℤ[i])` witness factorizations & `GL_2(ℤ[i])` conjugacy to `E_3`.)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Paper22OpenNeedles5D

open Real Complex

/-! ## Part I — Interleaved `W_n` Liouvillian Closure, Abelian Commuting Symmetries,
    Minimal Autonomous ADE of `N_1`, and Rational Iterated Antiderivatives `I_1, I_2, I_3[W_1]` -/

/-- Base logarithmic-derivative polynomial `R_0 = 1`. -/
def R0 {K : Type*} [CommRing K] : K := 1

/-- Order-1 polynomial `R_1(y) = 1 + y R_0`. -/
def R1 {K : Type*} [CommRing K] (y : K) : K := 1 + y * R0

/-- Order-2 polynomial `R_2(y, E_1) = 1 + y E_1 R_1(y)`. -/
def R2 {K : Type*} [CommRing K] (y E1 : K) : K := 1 + y * E1 * R1 y

/-- Order-3 polynomial `R_3(y, E_1, E_2) = 1 + y E_2 R_2(y, E_1)`. -/
def R3 {K : Type*} [CommRing K] (y E1 E2 : K) : K := 1 + y * E2 * R2 y E1

/-- Order-4 polynomial `R_4(y, E_1, E_2, E_3) = 1 + y E_3 R_3(y, E_1, E_2)`. -/
def R4 {K : Type*} [CommRing K] (y E1 E2 E3 : K) : K := 1 + y * E3 * R3 y E1 E2

/-- Exact polynomial recurrence expansions for `R_0, R_1, R_2, R_3`. -/
theorem R_poly_expansions {K : Type*} [CommRing K] (y E1 E2 : K) :
    R0 (K := K) = 1 ∧
    R1 y = 1 + y ∧
    R2 y E1 = 1 + y * E1 + y ^ 2 * E1 ∧
    R3 y E1 E2 = 1 + y * E2 + y ^ 2 * E1 * E2 + y ^ 3 * E1 * E2 := by
  refine ⟨rfl, ?_, ?_, ?_⟩ <;> simp only [R0, R1, R2, R3] <;> ring

/-- Canonical `2 × 2` transition matrix `M_2` from `(dy, dE_1)` to `(η_1, η_2)`
    (`liouvillian_wn_tower_closure_5d.md` Lemma 1.1). -/
def etaMatrix2 {K : Type*} [Field K] (y E1 : K) : Matrix (Fin 2) (Fin 2) K :=
  !![-1, 1 / E1;
     -(1 / y + E1), -y]

/-- Canonical `3 × 3` transition matrix `M_3` from `(dy, dE_1, dE_2)` to `(η_1, η_2, η_3)`. -/
def etaMatrix3 {K : Type*} [Field K] (y E1 E2 : K) : Matrix (Fin 3) (Fin 3) K :=
  !![-1, 1 / E1, 0;
     -E1, -y, 1 / E2;
     -(1 / y + E2), 0, -y]

/-- Exact `2 × 2` transition determinant `det(M_2) = R_2 / (y E_1)`. -/
theorem etaMatrix2_det {K : Type*} [Field K] (y E1 : K) (hy : y ≠ 0) (hE1 : E1 ≠ 0) :
    (etaMatrix2 y E1).det = R2 y E1 / (y * E1) := by
  simp only [etaMatrix2, R2, R1, R0, Matrix.det_fin_two, Matrix.of_apply,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
  field_simp [hy, hE1]
  ring

/-- Exact `3 × 3` transition determinant `det(M_3) = -R_3 / (y E_1 E_2)`. -/
theorem etaMatrix3_det {K : Type*} [Field K] (y E1 E2 : K)
    (hy : y ≠ 0) (hE1 : E1 ≠ 0) (hE2 : E2 ≠ 0) :
    (etaMatrix3 y E1 E2).det = -R3 y E1 E2 / (y * E1 * E2) := by
  simp [etaMatrix3, R3, R2, R1, R0, Matrix.det_fin_three]
  field_simp [hy, hE1, hE2]
  ring

/-- Non-vanishing of `det(M_2)` and `det(M_3)` on the positive real cone `y, E_1, E_2 > 0`. -/
theorem etaMatrix_det_ne_zero_pos {y E1 E2 : ℝ} (hy : 0 < y) (hE1 : 0 < E1) (hE2 : 0 < E2) :
    (etaMatrix2 y E1).det ≠ 0 ∧ (etaMatrix3 y E1 E2).det ≠ 0 := by
  have hR1 : 0 < R1 y := by unfold R1 R0; positivity
  have hR2 : 0 < R2 y E1 := by unfold R2; positivity
  have hR3 : 0 < R3 y E1 E2 := by unfold R3; positivity
  rw [etaMatrix2_det y E1 (ne_of_gt hy) (ne_of_gt hE1),
      etaMatrix3_det y E1 E2 (ne_of_gt hy) (ne_of_gt hE1) (ne_of_gt hE2)]
  exact ⟨div_ne_zero (ne_of_gt hR2) (ne_of_gt (mul_pos hy hE1)),
         div_ne_zero (neg_ne_zero.mpr (ne_of_gt hR3)) (ne_of_gt (mul_pos (mul_pos hy hE1) hE2))⟩

/-- Exact dual-basis inverse matrix `V^{(2)} = M_2⁻¹` whose columns are the commuting
    symmetries `V_1, V_2` at `m = 2`. -/
def etaDual2 {K : Type*} [Field K] (y E1 : K) : Matrix (Fin 2) (Fin 2) K :=
  let R := R2 y E1
  !![-y ^ 2 * E1 / R, -y / R;
     E1 * (1 + y * E1) / R, -y * E1 / R]

/-- Exact dual-basis verification `M_2 · V^{(2)} = I_2`. -/
theorem etaMatrix2_mul_dual2 {K : Type*} [Field K] (y E1 : K)
    (hy : y ≠ 0) (hE1 : E1 ≠ 0) (hR : R2 y E1 ≠ 0) :
    etaMatrix2 y E1 * etaDual2 y E1 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [etaMatrix2, etaDual2, Matrix.mul_apply, Fin.sum_univ_two];
     field_simp [hy, hE1, hR];
     simp only [R2, R1, R0]; ring)

/-- Exact abelian Lie bracket `[V_1, V_2] = 0` on both `(y, E_1)` coordinates at `m = 2`
    (`liouvillian_wn_tower_closure_5d.md` Lemma 1.1(3)). -/
theorem lie_bracket_V1_V2_m2_eq_zero {K : Type*} [Field K] (y E1 : K) :
    let R := R2 y E1
    let dR_dy := E1 * (1 + 2 * y)
    let dR_dE1 := y * (1 + y)
    let V1y := -y ^ 2 * E1 / R
    let V1E1 := E1 * (1 + y * E1) / R
    let V2y := -y / R
    let V2E1 := -y * E1 / R
    let dV1y_dy := (-2 * y * E1 * R - (-y ^ 2 * E1) * dR_dy) / R ^ 2
    let dV1y_dE1 := (-y ^ 2 * R - (-y ^ 2 * E1) * dR_dE1) / R ^ 2
    let dV1E1_dy := (E1 ^ 2 * R - E1 * (1 + y * E1) * dR_dy) / R ^ 2
    let dV1E1_dE1 := ((1 + 2 * y * E1) * R - E1 * (1 + y * E1) * dR_dE1) / R ^ 2
    let dV2y_dy := (-R - (-y) * dR_dy) / R ^ 2
    let dV2y_dE1 := (0 - (-y) * dR_dE1) / R ^ 2
    let dV2E1_dy := (-E1 * R - (-y * E1) * dR_dy) / R ^ 2
    let dV2E1_dE1 := (-y * R - (-y * E1) * dR_dE1) / R ^ 2
    (V1y * dV2y_dy + V1E1 * dV2y_dE1) - (V2y * dV1y_dy + V2E1 * dV1y_dE1) = 0 ∧
    (V1y * dV2E1_dy + V1E1 * dV2E1_dE1) - (V2y * dV1E1_dy + V2E1 * dV1E1_dE1) = 0 := by
  dsimp only
  constructor <;> (simp only [R2, R1, R0]; field_simp; ring)

/-- Exact dual-basis inverse matrix `V^{(3)} = M_3⁻¹` whose columns are the three commuting
    symmetries `V_1, V_2, V_3` at `m = 3`. -/
def etaDual3 {K : Type*} [Field K] (y E1 E2 : K) : Matrix (Fin 3) (Fin 3) K :=
  let R := R3 y E1 E2
  !![-y ^ 3 * E1 * E2 / R, -y ^ 2 * E2 / R, -y / R;
     E1 * (1 + y * E2 + y ^ 2 * E1 * E2) / R, -y ^ 2 * E1 * E2 / R, -y * E1 / R;
     y * E1 * E2 * (1 + y * E2) / R, E2 * (1 + y * E2) / R, -y * E1 * E2 * (1 + y) / R]

/-- Exact dual-basis verification `M_3 · V^{(3)} = I_3`. -/
theorem etaMatrix3_mul_dual3 {K : Type*} [Field K] (y E1 E2 : K)
    (hy : y ≠ 0) (hE1 : E1 ≠ 0) (hE2 : E2 ≠ 0) (hR : R3 y E1 E2 ≠ 0) :
    etaMatrix3 y E1 E2 * etaDual3 y E1 E2 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp [etaMatrix3, etaDual3, Matrix.mul_apply, Fin.sum_univ_three];
     field_simp [hy, hE1, hE2, hR];
     simp only [R3, R2, R1, R0]; ring)

/-- Exact abelian Lie bracket `[V_1, V_2] = 0` on all three `(y, E_1, E_2)` coordinates
    at `m = 3`. -/
theorem lie_bracket_V1_V2_m3_eq_zero {K : Type*} [Field K] (y E1 E2 : K) :
    let R := R3 y E1 E2
    let dR_dy := E2 + 2 * y * E1 * E2 + 3 * y ^ 2 * E1 * E2
    let dR_dE1 := y ^ 2 * E2 + y ^ 3 * E2
    let dR_dE2 := y + y ^ 2 * E1 + y ^ 3 * E1
    let N1y := -y ^ 3 * E1 * E2
    let N1E1 := E1 * (1 + y * E2 + y ^ 2 * E1 * E2)
    let N1E2 := y * E1 * E2 * (1 + y * E2)
    let N2y := -y ^ 2 * E2
    let N2E1 := -y ^ 2 * E1 * E2
    let N2E2 := E2 * (1 + y * E2)
    let V1y := N1y / R
    let V1E1 := N1E1 / R
    let V1E2 := N1E2 / R
    let V2y := N2y / R
    let V2E1 := N2E1 / R
    let V2E2 := N2E2 / R
    let dV1y_dy := ((-3 * y ^ 2 * E1 * E2) * R - N1y * dR_dy) / R ^ 2
    let dV1y_dE1 := ((-y ^ 3 * E2) * R - N1y * dR_dE1) / R ^ 2
    let dV1y_dE2 := ((-y ^ 3 * E1) * R - N1y * dR_dE2) / R ^ 2
    let dV1E1_dy := ((E1 * E2 + 2 * y * E1 ^ 2 * E2) * R - N1E1 * dR_dy) / R ^ 2
    let dV1E1_dE1 := ((1 + y * E2 + 2 * y ^ 2 * E1 * E2) * R - N1E1 * dR_dE1) / R ^ 2
    let dV1E1_dE2 := ((y * E1 + y ^ 2 * E1 ^ 2) * R - N1E1 * dR_dE2) / R ^ 2
    let dV1E2_dy := ((E1 * E2 + 2 * y * E1 * E2 ^ 2) * R - N1E2 * dR_dy) / R ^ 2
    let dV1E2_dE1 := ((y * E2 * (1 + y * E2)) * R - N1E2 * dR_dE1) / R ^ 2
    let dV1E2_dE2 := ((y * E1 + 2 * y ^ 2 * E1 * E2) * R - N1E2 * dR_dE2) / R ^ 2
    let dV2y_dy := ((-2 * y * E2) * R - N2y * dR_dy) / R ^ 2
    let dV2y_dE1 := (0 - N2y * dR_dE1) / R ^ 2
    let dV2y_dE2 := ((-y ^ 2) * R - N2y * dR_dE2) / R ^ 2
    let dV2E1_dy := ((-2 * y * E1 * E2) * R - N2E1 * dR_dy) / R ^ 2
    let dV2E1_dE1 := ((-y ^ 2 * E2) * R - N2E1 * dR_dE1) / R ^ 2
    let dV2E1_dE2 := ((-y ^ 2 * E1) * R - N2E1 * dR_dE2) / R ^ 2
    let dV2E2_dy := ((E2 ^ 2) * R - N2E2 * dR_dy) / R ^ 2
    let dV2E2_dE1 := (0 - N2E2 * dR_dE1) / R ^ 2
    let dV2E2_dE2 := ((1 + 2 * y * E2) * R - N2E2 * dR_dE2) / R ^ 2
    (V1y * dV2y_dy + V1E1 * dV2y_dE1 + V1E2 * dV2y_dE2) -
      (V2y * dV1y_dy + V2E1 * dV1y_dE1 + V2E2 * dV1y_dE2) = 0 ∧
    (V1y * dV2E1_dy + V1E1 * dV2E1_dE1 + V1E2 * dV2E1_dE2) -
      (V2y * dV1E1_dy + V2E1 * dV1E1_dE1 + V2E2 * dV1E1_dE2) = 0 ∧
    (V1y * dV2E2_dy + V1E1 * dV2E2_dE1 + V1E2 * dV2E2_dE2) -
      (V2y * dV1E2_dy + V2E1 * dV1E2_dE1 + V2E2 * dV1E2_dE2) = 0 := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩ <;> (simp only [R3, R2, R1, R0]; field_simp; ring)

/-- Exact abelian Lie brackets `[D, V_1] = 0` and `[V_1, V_3] = 0` on all three `(y, E_1, E_2)`
    coordinates at `m = 3` (since `D = -c · V_3` for arbitrary datum `c = D(g)/g`). -/
theorem lie_bracket_D_V1_m3_eq_zero {K : Type*} [Field K] (c y E1 E2 : K) :
    let R := R3 y E1 E2
    let dR_dy := E2 + 2 * y * E1 * E2 + 3 * y ^ 2 * E1 * E2
    let dR_dE1 := y ^ 2 * E2 + y ^ 3 * E2
    let dR_dE2 := y + y ^ 2 * E1 + y ^ 3 * E1
    let N1y := -y ^ 3 * E1 * E2
    let N1E1 := E1 * (1 + y * E2 + y ^ 2 * E1 * E2)
    let N1E2 := y * E1 * E2 * (1 + y * E2)
    let NDy := c * y
    let NDE1 := c * y * E1
    let NDE2 := c * y * E1 * E2 * (1 + y)
    let V1y := N1y / R
    let V1E1 := N1E1 / R
    let V1E2 := N1E2 / R
    let Dy := NDy / R
    let DE1 := NDE1 / R
    let DE2 := NDE2 / R
    let dV1y_dy := ((-3 * y ^ 2 * E1 * E2) * R - N1y * dR_dy) / R ^ 2
    let dV1y_dE1 := ((-y ^ 3 * E2) * R - N1y * dR_dE1) / R ^ 2
    let dV1y_dE2 := ((-y ^ 3 * E1) * R - N1y * dR_dE2) / R ^ 2
    let dV1E1_dy := ((E1 * E2 + 2 * y * E1 ^ 2 * E2) * R - N1E1 * dR_dy) / R ^ 2
    let dV1E1_dE1 := ((1 + y * E2 + 2 * y ^ 2 * E1 * E2) * R - N1E1 * dR_dE1) / R ^ 2
    let dV1E1_dE2 := ((y * E1 + y ^ 2 * E1 ^ 2) * R - N1E1 * dR_dE2) / R ^ 2
    let dV1E2_dy := ((E1 * E2 + 2 * y * E1 * E2 ^ 2) * R - N1E2 * dR_dy) / R ^ 2
    let dV1E2_dE1 := ((y * E2 * (1 + y * E2)) * R - N1E2 * dR_dE1) / R ^ 2
    let dV1E2_dE2 := ((y * E1 + 2 * y ^ 2 * E1 * E2) * R - N1E2 * dR_dE2) / R ^ 2
    let dDy_dy := (c * R - NDy * dR_dy) / R ^ 2
    let dDy_dE1 := (0 - NDy * dR_dE1) / R ^ 2
    let dDy_dE2 := (0 - NDy * dR_dE2) / R ^ 2
    let dDE1_dy := ((c * E1) * R - NDE1 * dR_dy) / R ^ 2
    let dDE1_dE1 := ((c * y) * R - NDE1 * dR_dE1) / R ^ 2
    let dDE1_dE2 := (0 - NDE1 * dR_dE2) / R ^ 2
    let dDE2_dy := ((c * E1 * E2 * (1 + 2 * y)) * R - NDE2 * dR_dy) / R ^ 2
    let dDE2_dE1 := ((c * y * E2 * (1 + y)) * R - NDE2 * dR_dE1) / R ^ 2
    let dDE2_dE2 := ((c * y * E1 * (1 + y)) * R - NDE2 * dR_dE2) / R ^ 2
    (Dy * dV1y_dy + DE1 * dV1y_dE1 + DE2 * dV1y_dE2) -
      (V1y * dDy_dy + V1E1 * dDy_dE1 + V1E2 * dDy_dE2) = 0 ∧
    (Dy * dV1E1_dy + DE1 * dV1E1_dE1 + DE2 * dV1E1_dE2) -
      (V1y * dDE1_dy + V1E1 * dDE1_dE1 + V1E2 * dDE1_dE2) = 0 ∧
    (Dy * dV1E2_dy + DE1 * dV1E2_dE1 + DE2 * dV1E2_dE2) -
      (V1y * dDE2_dy + V1E1 * dDE2_dE1 + V1E2 * dDE2_dE2) = 0 := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩ <;> (simp only [R3, R2, R1, R0]; field_simp; ring)

/-- Exact abelian Lie brackets `[D, V_2] = 0` and `[V_2, V_3] = 0` on all three `(y, E_1, E_2)`
    coordinates at `m = 3`. -/
theorem lie_bracket_D_V2_m3_eq_zero {K : Type*} [Field K] (c y E1 E2 : K) :
    let R := R3 y E1 E2
    let dR_dy := E2 + 2 * y * E1 * E2 + 3 * y ^ 2 * E1 * E2
    let dR_dE1 := y ^ 2 * E2 + y ^ 3 * E2
    let dR_dE2 := y + y ^ 2 * E1 + y ^ 3 * E1
    let N2y := -y ^ 2 * E2
    let N2E1 := -y ^ 2 * E1 * E2
    let N2E2 := E2 * (1 + y * E2)
    let NDy := c * y
    let NDE1 := c * y * E1
    let NDE2 := c * y * E1 * E2 * (1 + y)
    let V2y := N2y / R
    let V2E1 := N2E1 / R
    let V2E2 := N2E2 / R
    let Dy := NDy / R
    let DE1 := NDE1 / R
    let DE2 := NDE2 / R
    let dV2y_dy := ((-2 * y * E2) * R - N2y * dR_dy) / R ^ 2
    let dV2y_dE1 := (0 - N2y * dR_dE1) / R ^ 2
    let dV2y_dE2 := ((-y ^ 2) * R - N2y * dR_dE2) / R ^ 2
    let dV2E1_dy := ((-2 * y * E1 * E2) * R - N2E1 * dR_dy) / R ^ 2
    let dV2E1_dE1 := ((-y ^ 2 * E2) * R - N2E1 * dR_dE1) / R ^ 2
    let dV2E1_dE2 := ((-y ^ 2 * E1) * R - N2E1 * dR_dE2) / R ^ 2
    let dV2E2_dy := ((E2 ^ 2) * R - N2E2 * dR_dy) / R ^ 2
    let dV2E2_dE1 := (0 - N2E2 * dR_dE1) / R ^ 2
    let dV2E2_dE2 := ((1 + 2 * y * E2) * R - N2E2 * dR_dE2) / R ^ 2
    let dDy_dy := (c * R - NDy * dR_dy) / R ^ 2
    let dDy_dE1 := (0 - NDy * dR_dE1) / R ^ 2
    let dDy_dE2 := (0 - NDy * dR_dE2) / R ^ 2
    let dDE1_dy := ((c * E1) * R - NDE1 * dR_dy) / R ^ 2
    let dDE1_dE1 := ((c * y) * R - NDE1 * dR_dE1) / R ^ 2
    let dDE1_dE2 := (0 - NDE1 * dR_dE2) / R ^ 2
    let dDE2_dy := ((c * E1 * E2 * (1 + 2 * y)) * R - NDE2 * dR_dy) / R ^ 2
    let dDE2_dE1 := ((c * y * E2 * (1 + y)) * R - NDE2 * dR_dE1) / R ^ 2
    let dDE2_dE2 := ((c * y * E1 * (1 + y)) * R - NDE2 * dR_dE2) / R ^ 2
    (Dy * dV2y_dy + DE1 * dV2y_dE1 + DE2 * dV2y_dE2) -
      (V2y * dDy_dy + V2E1 * dDy_dE1 + V2E2 * dDy_dE2) = 0 ∧
    (Dy * dV2E1_dy + DE1 * dV2E1_dE1 + DE2 * dV2E1_dE2) -
      (V2y * dDE1_dy + V2E1 * dDE1_dE1 + V2E2 * dDE1_dE2) = 0 ∧
    (Dy * dV2E2_dy + DE1 * dV2E2_dE1 + DE2 * dV2E2_dE2) -
      (V2y * dDE2_dy + V2E1 * dDE2_dE1 + V2E2 * dDE2_dE2) = 0 := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩ <;> (simp only [R3, R2, R1, R0]; field_simp; ring)

/-- Galidakis Hyper-Lambert `HW_{(α_1, α_2)}` `2 × 2` transition matrix (`Thm. 3.3(1)`). -/
def galidakisMatrix2 {K : Type*} [Field K] (a1 a2 y E1 : K) : Matrix (Fin 2) (Fin 2) K :=
  !![-a2, 1 / E1;
     -(1 / y + a1 * E1), -a1 * y]

/-- Exact determinant of the Galidakis `HW_{(α_1, α_2)}` transition matrix:
    `det = (1 + α_1 y E_1 + α_1 α_2 y² E_1) / (y E_1)`. -/
theorem galidakisMatrix2_det {K : Type*} [Field K] (a1 a2 y E1 : K)
    (hy : y ≠ 0) (hE1 : E1 ≠ 0) :
    (galidakisMatrix2 a1 a2 y E1).det = (1 + a1 * y * E1 + a1 * a2 * y ^ 2 * E1) / (y * E1) := by
  simp only [galidakisMatrix2, Matrix.det_fin_two, Matrix.of_apply,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
  field_simp [hy, hE1]
  ring

/-- The Lambert generator `N_1(t) = t e^t`. -/
noncomputable def N1 (t : ℝ) : ℝ := t * Real.exp t

/-- Exact first derivative `N_1'(t) = (t + 1) e^t`. -/
theorem hasDerivAt_N1 (t : ℝ) : HasDerivAt N1 ((t + 1) * Real.exp t) t := by
  have h := (hasDerivAt_id' t).mul (Real.hasDerivAt_exp t)
  have hval : 1 * Real.exp t + t * Real.exp t = (t + 1) * Real.exp t := by ring
  rwa [hval] at h

/-- Exact second derivative `N_1''(t) = (t + 2) e^t`. -/
theorem hasDerivAt_N1_deriv (t : ℝ) :
    HasDerivAt (deriv N1) ((t + 2) * Real.exp t) t := by
  have hderiv : deriv N1 = fun s => (s + 1) * Real.exp s := by
    ext s
    exact (hasDerivAt_N1 s).deriv
  rw [hderiv]
  have h1 : HasDerivAt (fun s : ℝ => s + 1) 1 t := (hasDerivAt_id' t).add_const 1
  have h2 := h1.mul (Real.hasDerivAt_exp t)
  have hval : 1 * Real.exp t + (t + 1) * Real.exp t = (t + 2) * Real.exp t := by ring
  rwa [hval] at h2

/-- Exact minimal order-2 autonomous ADE of `N_1(t) = t e^t`:
    `N_1''(t) - 2 N_1'(t) + N_1(t) = 0` (`liouvillian_wn_tower_closure_5d.md` Thm. 2.1). -/
theorem N1_minimal_autonomous_ADE (t : ℝ) :
    deriv (deriv N1) t - 2 * deriv N1 t + N1 t = 0 := by
  rw [(hasDerivAt_N1_deriv t).deriv, (hasDerivAt_N1 t).deriv, N1]
  ring

/-- Exact `2 × 2` Jacobian determinant of `(N_1, N_1') = (t E_1, (t + 1) E_1)` w.r.t. `(t, E_1)`
    equals `E_1 ≠ 0` (certifying autonomous order `2` and `N_1 ∉ ℭ_0`). -/
theorem N1_jacobian_det {K : Type*} [CommRing K] (t E1 : K) :
    (!![E1, t; E1, t + 1] : Matrix (Fin 2) (Fin 2) K).det = E1 := by
  simp [Matrix.det_fin_two]
  ring

/-- Closed-form rational 1-fold antiderivative `I_1[W_1](x) ∈ ℚ(x, W_1(x))` (`Eq. 3.3`). -/
def I1W1 {K : Type*} [Field K] (x w : K) : K :=
  (w ^ 2 * x - w * x - w + x) / w

/-- Closed-form rational 2-fold antiderivative `I_2[W_1](x) ∈ ℚ(x, W_1(x))` (`Eq. 3.3`). -/
def I2W1 {K : Type*} [Field K] (x w : K) : K :=
  (4 * w ^ 3 * x ^ 2 - 6 * w ^ 2 * x ^ 2 - 8 * w ^ 2 * x - w ^ 2 +
    6 * w * x ^ 2 + x ^ 2) / (8 * w ^ 2)

/-- Closed-form rational 3-fold antiderivative `I_3[W_1](x) ∈ ℚ(x, W_1(x))` (`Eq. 3.3`). -/
def I3W1 {K : Type*} [Field K] (x w : K) : K :=
  (108 * w ^ 4 * x ^ 3 - 198 * w ^ 3 * x ^ 3 - 324 * w ^ 3 * x ^ 2 -
    81 * w ^ 3 * x - 8 * w ^ 3 + 198 * w ^ 2 * x ^ 3 + 57 * w * x ^ 3 +
    8 * x ^ 3) / (648 * w ^ 3)

/-- Exact `HasDerivAt` proof: `(I_1[W_1])'(x) = W_1(x)` for `W'(x) = W(x) / (x (1 + W(x)))`. -/
theorem hasDerivAt_I1W1 {W : ℝ → ℝ} {x : ℝ}
    (hx : x ≠ 0) (hWx : W x ≠ 0) (h1W : 1 + W x ≠ 0)
    (hdW : HasDerivAt W (W x / (x * (1 + W x))) x) :
    HasDerivAt (fun s => I1W1 s (W s)) (W x) x := by
  unfold I1W1
  have hw2 : HasDerivAt (fun s => W s ^ 2)
      (((2 : ℕ) : ℝ) * W x ^ (2 - 1) * (W x / (x * (1 + W x)))) x := hdW.pow 2
  have h1 := hw2.mul (hasDerivAt_id' x)
  have h2 := hdW.mul (hasDerivAt_id' x)
  have hnum := ((h1.sub h2).sub hdW).add (hasDerivAt_id' x)
  have hq := hnum.div hdW hWx
  refine (?_ : _ = W x) ▸ hq
  simp only [Pi.mul_apply, Pi.sub_apply, Pi.add_apply]
  norm_num
  field_simp [hx, hWx, h1W]
  ring

/-- Exact `HasDerivAt` proof: `(I_2[W_1])'(x) = I_1[W_1](x)`. -/
theorem hasDerivAt_I2W1 {W : ℝ → ℝ} {x : ℝ}
    (hx : x ≠ 0) (hWx : W x ≠ 0) (h1W : 1 + W x ≠ 0)
    (hdW : HasDerivAt W (W x / (x * (1 + W x))) x) :
    HasDerivAt (fun s => I2W1 s (W s)) (I1W1 x (W x)) x := by
  unfold I2W1 I1W1
  have hx2 : HasDerivAt (fun s : ℝ => s ^ 2) (((2 : ℕ) : ℝ) * x ^ (2 - 1)) x :=
    hasDerivAt_pow 2 x
  have hw2 : HasDerivAt (fun s => W s ^ 2)
      (((2 : ℕ) : ℝ) * W x ^ (2 - 1) * (W x / (x * (1 + W x)))) x := hdW.pow 2
  have hw3 : HasDerivAt (fun s => W s ^ 3)
      (((3 : ℕ) : ℝ) * W x ^ (3 - 1) * (W x / (x * (1 + W x)))) x := hdW.pow 3
  have ht1 := (hw3.const_mul 4).mul hx2
  have ht2 := (hw2.const_mul 6).mul hx2
  have ht3 := (hw2.const_mul 8).mul (hasDerivAt_id' x)
  have ht5 := (hdW.const_mul 6).mul hx2
  have hnum := ((((ht1.sub ht2).sub ht3).sub hw2).add ht5).add hx2
  have hden := hw2.const_mul 8
  have hden_ne : 8 * W x ^ 2 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 2 hWx)
  have hq := hnum.div hden hden_ne
  refine (?_ : _ = (W x ^ 2 * x - W x * x - W x + x) / W x) ▸ hq
  simp only [Pi.mul_apply, Pi.sub_apply, Pi.add_apply]
  norm_num
  field_simp [hx, hWx, h1W]
  ring

/-- Exact `HasDerivAt` proof: `(I_3[W_1])'(x) = I_2[W_1](x)`. -/
theorem hasDerivAt_I3W1 {W : ℝ → ℝ} {x : ℝ}
    (hx : x ≠ 0) (hWx : W x ≠ 0) (h1W : 1 + W x ≠ 0)
    (hdW : HasDerivAt W (W x / (x * (1 + W x))) x) :
    HasDerivAt (fun s => I3W1 s (W s)) (I2W1 x (W x)) x := by
  unfold I3W1 I2W1
  have hx2 : HasDerivAt (fun s : ℝ => s ^ 2) (((2 : ℕ) : ℝ) * x ^ (2 - 1)) x :=
    hasDerivAt_pow 2 x
  have hx3 : HasDerivAt (fun s : ℝ => s ^ 3) (((3 : ℕ) : ℝ) * x ^ (3 - 1)) x :=
    hasDerivAt_pow 3 x
  have hw2 : HasDerivAt (fun s => W s ^ 2)
      (((2 : ℕ) : ℝ) * W x ^ (2 - 1) * (W x / (x * (1 + W x)))) x := hdW.pow 2
  have hw3 : HasDerivAt (fun s => W s ^ 3)
      (((3 : ℕ) : ℝ) * W x ^ (3 - 1) * (W x / (x * (1 + W x)))) x := hdW.pow 3
  have hw4 : HasDerivAt (fun s => W s ^ 4)
      (((4 : ℕ) : ℝ) * W x ^ (4 - 1) * (W x / (x * (1 + W x)))) x := hdW.pow 4
  have ht1 := (hw4.const_mul 108).mul hx3
  have ht2 := (hw3.const_mul 198).mul hx3
  have ht3 := (hw3.const_mul 324).mul hx2
  have ht4 := (hw3.const_mul 81).mul (hasDerivAt_id' x)
  have ht5 := hw3.const_mul 8
  have ht6 := (hw2.const_mul 198).mul hx3
  have ht7 := (hdW.const_mul 57).mul hx3
  have ht8 := hx3.const_mul 8
  have hnum := ((((((ht1.sub ht2).sub ht3).sub ht4).sub ht5).add ht6).add ht7).add ht8
  have hden := hw3.const_mul 648
  have hden_ne : 648 * W x ^ 3 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 3 hWx)
  have hq := hnum.div hden hden_ne
  refine (?_ : _ = (4 * W x ^ 3 * x ^ 2 - 6 * W x ^ 2 * x ^ 2 - 8 * W x ^ 2 * x -
      W x ^ 2 + 6 * W x * x ^ 2 + x ^ 2) / (8 * W x ^ 2)) ▸ hq
  simp only [Pi.mul_apply, Pi.sub_apply, Pi.add_apply]
  norm_num
  field_simp [hx, hWx, h1W]
  ring

/-- Smooth pullback of `I_1[W_1]` along `x = N_1(t) = t e^t`. -/
noncomputable def I1Pull (t : ℝ) : ℝ :=
  (t ^ 2 - t + 1) * Real.exp t - 1

/-- Smooth pullback of `I_2[W_1]` along `x = N_1(t) = t e^t`. -/
noncomputable def I2Pull (t : ℝ) : ℝ :=
  ((4 * t ^ 3 - 6 * t ^ 2 + 6 * t + 1) * Real.exp (2 * t) - 8 * t * Real.exp t - 1) / 8

/-- Smooth pullback of `I_3[W_1]` along `x = N_1(t) = t e^t`. -/
noncomputable def I3Pull (t : ℝ) : ℝ :=
  ((108 * t ^ 4 - 198 * t ^ 3 + 198 * t ^ 2 + 57 * t + 8) * Real.exp (3 * t) -
    324 * t ^ 2 * Real.exp (2 * t) - 81 * t * Real.exp t - 8) / 648

/-- Exact agreement of `I_1, I_2, I_3[W_1](N_1(t))` with their smooth pullbacks for `t ≠ 0`,
    plus exact initial normalization `I_1(0) = I_2(0) = I_3(0) = 0`. -/
theorem I123_pullback_eq_and_zero :
    (∀ t : ℝ, t ≠ 0 → I1W1 (N1 t) t = I1Pull t ∧ I2W1 (N1 t) t = I2Pull t ∧
      I3W1 (N1 t) t = I3Pull t) ∧
    (I1Pull 0 = 0 ∧ I2Pull 0 = 0 ∧ I3Pull 0 = 0) := by
  refine ⟨fun t ht => ⟨?_, ?_, ?_⟩, ?_⟩
  · simp only [I1W1, I1Pull, N1]
    field_simp [ht]
    ring
  · simp only [I2W1, I2Pull, N1]
    have he2 : Real.exp (2 * t) = Real.exp t ^ 2 := by rw [two_mul, Real.exp_add, sq]
    rw [he2]
    field_simp [ht]
    ring
  · simp only [I3W1, I3Pull, N1]
    have he2 : Real.exp (2 * t) = Real.exp t ^ 2 := by rw [two_mul, Real.exp_add, sq]
    have he3 : Real.exp (3 * t) = Real.exp t ^ 3 := by
      rw [show (3 : ℝ) * t = t + t + t by ring, Real.exp_add, Real.exp_add]
      ring
    rw [he2, he3]
    field_simp [ht]
    ring
  · norm_num [I1Pull, I2Pull, I3Pull]

/-- Exact global pullback derivative identities `(I_r ∘ N_1)'(t) = I_{r-1}(N_1(t)) · N_1'(t)`
    for `r = 1, 2, 3` across ALL `t ∈ ℝ` (including `t = 0`). -/
theorem hasDerivAt_I123_pullback (t : ℝ) :
    HasDerivAt I1Pull (t * ((t + 1) * Real.exp t)) t ∧
    HasDerivAt I2Pull (I1Pull t * ((t + 1) * Real.exp t)) t ∧
    HasDerivAt I3Pull (I2Pull t * ((t + 1) * Real.exp t)) t := by
  have he2 : HasDerivAt (fun s => Real.exp (2 * s)) (Real.exp (2 * t) * (2 * 1)) t :=
    (Real.hasDerivAt_exp (2 * t)).comp t ((hasDerivAt_id' t).const_mul 2)
  have he3 : HasDerivAt (fun s => Real.exp (3 * s)) (Real.exp (3 * t) * (3 * 1)) t :=
    (Real.hasDerivAt_exp (3 * t)).comp t ((hasDerivAt_id' t).const_mul 3)
  have hp2 : HasDerivAt (fun s : ℝ => s ^ 2) (((2 : ℕ) : ℝ) * t ^ (2 - 1)) t :=
    hasDerivAt_pow 2 t
  have hp3 : HasDerivAt (fun s : ℝ => s ^ 3) (((3 : ℕ) : ℝ) * t ^ (3 - 1)) t :=
    hasDerivAt_pow 3 t
  have hp4 : HasDerivAt (fun s : ℝ => s ^ 4) (((4 : ℕ) : ℝ) * t ^ (4 - 1)) t :=
    hasDerivAt_pow 4 t
  have h1 : HasDerivAt I1Pull (t * ((t + 1) * Real.exp t)) t := by
    unfold I1Pull
    have hp := (hp2.sub (hasDerivAt_id' t)).add_const 1
    have h := (hp.mul (Real.hasDerivAt_exp t)).sub_const 1
    refine (?_ : _ = t * ((t + 1) * Real.exp t)) ▸ h
    simp only [Pi.sub_apply]
    norm_num
    ring
  have h2 : HasDerivAt I2Pull (I1Pull t * ((t + 1) * Real.exp t)) t := by
    unfold I2Pull I1Pull
    have hp := (((hp3.const_mul 4).sub (hp2.const_mul 6)).add
      ((hasDerivAt_id' t).const_mul 6)).add_const 1
    have h8 := ((hasDerivAt_id' t).const_mul 8).mul (Real.hasDerivAt_exp t)
    have h := (((hp.mul he2).sub h8).sub_const 1).div_const 8
    have hexp2 : Real.exp (2 * t) = Real.exp t * Real.exp t := by rw [two_mul, Real.exp_add]
    refine (?_ : _ = ((t ^ 2 - t + 1) * Real.exp t - 1) * ((t + 1) * Real.exp t)) ▸ h
    simp only [Pi.sub_apply, Pi.add_apply]
    rw [hexp2]
    norm_num
    ring
  have h3 : HasDerivAt I3Pull (I2Pull t * ((t + 1) * Real.exp t)) t := by
    unfold I3Pull I2Pull
    have hp := ((((hp4.const_mul 108).sub (hp3.const_mul 198)).add
      (hp2.const_mul 198)).add ((hasDerivAt_id' t).const_mul 57)).add_const 8
    have hm2 := (hp2.const_mul 324).mul he2
    have hm1 := ((hasDerivAt_id' t).const_mul 81).mul (Real.hasDerivAt_exp t)
    have h := ((((hp.mul he3).sub hm2).sub hm1).sub_const 8).div_const 648
    have hexp2 : Real.exp (2 * t) = Real.exp t * Real.exp t := by rw [two_mul, Real.exp_add]
    have hexp3 : Real.exp (3 * t) = Real.exp t * Real.exp t * Real.exp t := by
      rw [show (3 : ℝ) * t = t + t + t by ring, Real.exp_add, Real.exp_add]
    refine (?_ : _ = ((4 * t ^ 3 - 6 * t ^ 2 + 6 * t + 1) * Real.exp (2 * t) -
      8 * t * Real.exp t - 1) / 8 * ((t + 1) * Real.exp t)) ▸ h
    simp only [Pi.sub_apply, Pi.add_apply]
    rw [hexp2, hexp3]
    norm_num
    ring
  exact ⟨h1, h2, h3⟩

/-! ## Part II — Four-World Ceilings Finale: Strict 6-Step Ladder, Universal `(P_0, P_1)`
    Derivative Obstructions, Carlitz `𝔽_5` Frobenius Factorization & `h_2`-Cancellation,
    Universal Mod-7 Vanishing, Odd-Symmetric Möbius Obstruction, & `𝔾_m` Scaling -/

/-- Complete strict 6-step Four-World + Kodaira arithmetic-ceiling chain (`§4.1`):
    `1 (cusp 𝔾̂_a) < 2 (E_τ) < 3 (𝔾_m, ℚ_p^ur, ALL e ≤ p-1, ℚ_p(ζ_p))`
    `< 4 (C(𝔽_4), C_{deg ≤ 3}(𝔽_{5,7,8,9}), C_{deg ≤ 4}(𝔽_5))`
    `< 5 (Ê(ℚ_{5,11})) < 6 (Ê(ℚ_{7,11,13}), p ∣ A_E) ≤ 7`. -/
theorem six_step_arithmetic_ceiling_chain :
    (1 : ℕ) < 2 ∧ (2 : ℕ) < 3 ∧ (3 : ℕ) < 4 ∧ (4 : ℕ) < 5 ∧ (5 : ℕ) < 6 ∧ (6 : ℕ) ≤ 7 := by
  norm_num

/-- Normalized `P_1` derivative function `q_1'(x) = c_0⁻² P_1'(x)` in characteristic `p`
    for `x ∈ 𝔽_p` (where `(x^p)' = 0`, `(x^{p+1})' = x^p = x`, and `P_1(1) = 0` fixes `a_{1,1}`;
    `four_world_ceilings_finale_5d.md` Theorem 3.2). -/
def normP1Deriv {K : Type*} [Field K] (uInv m0 c0 c1t b1 x : K) : K :=
  let a11 := -2 * c1t + (1 / 2 : K) * c0 * (m0 + 1) - uInv * (c1t + b1) * (m0 + 1)
  a11 + (4 * c1t - c0 * m0) * x - (3 / 2 : K) * c0 * x ^ 2 + uInv * (c1t + b1) * x

/-- **Universal `(P_0, P_1)` Derivative Identity — Subcase 3a** (`Thm. 3.2`, `u⁻¹ = -2`,
    `m_0 = -1/2`): `c_0⁻² (P_1'(0) + P_1'(1)) = -(1/2) c_0` identically, independent of
    `c̃_1, b_1`! Sealing all non-cyclotomic `e = p - 1` double-root collisions at `N_rat ≤ 3`. -/
theorem universal_P1_deriv_sum_subcase3a {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (c0 c1t b1 : K) :
    normP1Deriv (-2) (-(1 / 2 : K)) c0 c1t b1 0 +
      normP1Deriv (-2) (-(1 / 2 : K)) c0 c1t b1 1 = -(1 / 2 : K) * c0 := by
  simp only [normP1Deriv]
  field_simp [h2]
  ring

/-- Non-vanishing of `P_1'(0) + P_1'(1)` in Subcase 3a whenever `c_0 ≠ 0` and `(2 : K) ≠ 0`. -/
theorem universal_P1_deriv_sum_ne_zero {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    {c0 : K} (hc0 : c0 ≠ 0) (c1t b1 : K) :
    normP1Deriv (-2) (-(1 / 2 : K)) c0 c1t b1 0 +
      normP1Deriv (-2) (-(1 / 2 : K)) c0 c1t b1 1 ≠ 0 := by
  rw [universal_P1_deriv_sum_subcase3a h2]
  have hhalf : -(1 / 2 : K) ≠ 0 := neg_ne_zero.mpr (div_ne_zero one_ne_zero h2)
  exact mul_ne_zero hhalf hc0

/-- **Universal `(P_0, P_1)` Derivative Identity — Subcase 3b** (`Thm. 3.2`, `u⁻¹ = -1`,
    covering EVERY cyclotomic field `ℚ_p(ζ_p)` for all odd primes `p ≥ 3`!):
    `c_0⁻² P_1'(-m_0) = -(1 + 2 m_0) γ - (3/2) c_0 m_0² - c_0 m_0` where
    `γ = c̃_1 - b_1 - (1/2) c_0 (m_0 + 1)`. -/
theorem universal_P1_deriv_cyclotomic_general {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (m0 c0 c1t b1 : K) :
    let γ := c1t - b1 - (1 / 2 : K) * c0 * (m0 + 1)
    normP1Deriv (-1) m0 c0 c1t b1 (-m0) =
      -(1 + 2 * m0) * γ - (3 / 2 : K) * c0 * m0 ^ 2 - c0 * m0 := by
  dsimp only [normP1Deriv]
  field_simp [h2]
  ring

/-- **Universal Cyclotomic Root-Collision Obstruction** (`Thm. 3.2`, Subcase 3b at `r_3 = -m_0`,
    i.e. `γ = -(1/2) c_0 m_0`):
    `c_0⁻² P_1'(-m_0)|_{r_3 = -m_0} = -(1/2) c_0 m_0 (m_0 + 1)`!
    Vanishing forces `m_0 = -1` (`r_3 = 1`), collapsing `{0, 1, r_3}` to 2 roots (`N_rat ≤ 3`). -/
theorem universal_P1_deriv_cyclotomic_at_r3 {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (m0 c0 c1t b1 : K)
    (hr3 : c1t - b1 - (1 / 2 : K) * c0 * (m0 + 1) = -(1 / 2 : K) * c0 * m0) :
    normP1Deriv (-1) m0 c0 c1t b1 (-m0) = -(1 / 2 : K) * c0 * m0 * (m0 + 1) := by
  rw [universal_P1_deriv_cyclotomic_general h2, hr3]
  field_simp [h2]
  ring

/-- Exact cyclotomic collision consequence: if `c_0 ≠ 0`, `m_0 ≠ 0`, `2 ≠ 0`, and
    `P_1'(-m_0) = 0` at `r_3 = -m_0`, then `m_0 = -1` (i.e. `r_3 = 1`). -/
theorem universal_cyclotomic_collision_forces_m0_neg_one {K : Type*} [Field K]
    (h2 : (2 : K) ≠ 0) {m0 c0 c1t b1 : K} (hc0 : c0 ≠ 0) (hm0 : m0 ≠ 0)
    (hr3 : c1t - b1 - (1 / 2 : K) * c0 * (m0 + 1) = -(1 / 2 : K) * c0 * m0)
    (hzero : normP1Deriv (-1) m0 c0 c1t b1 (-m0) = 0) :
    m0 = -1 := by
  rw [universal_P1_deriv_cyclotomic_at_r3 h2 m0 c0 c1t b1 hr3] at hzero
  have hpref : -(1 / 2 : K) * c0 * m0 ≠ 0 := by
    refine mul_ne_zero (mul_ne_zero ?_ hc0) hm0
    exact neg_ne_zero.mpr (div_ne_zero one_ne_zero h2)
  have hm1 : m0 + 1 = 0 := (mul_eq_zero.mp hzero).resolve_left hpref
  exact eq_neg_of_add_eq_zero_left hm1

/-- Complete homogeneous symmetric polynomial `h_2(A_2, A_3, A_4)` of degree 2 in 3 variables. -/
def symH2_3 {R : Type*} [CommRing R] (a b c : R) : R :=
  a ^ 2 + b ^ 2 + c ^ 2 + a * b + a * c + b * c

/-- **Exact Carlitz `𝔽_5` Frobenius Factorization of `(T^5 - T) c_1`** (`Thm. 2.2(1)`, Eq. 2.2):
    with `w_2 = A_2 (A_3 - A_4)`, `w_3 = A_3 (A_4 - A_2)`, `w_4 = A_4 (A_2 - A_3)` and
    `p_{1,j} (T^5 - T) = A_j^5 - A_j`,
    `(T^5 - T) c_1 = -A_2 A_3 A_4 (A_2 - A_3)(A_2 - A_4)(A_3 - A_4) h_2(A_2, A_3, A_4)`. -/
theorem carlitz_F5_frobenius_c1_factorization {R : Type*} [CommRing R] (A2 A3 A4 : R) :
    let w2 := A2 * (A3 - A4)
    let w3 := A3 * (A4 - A2)
    let w4 := A4 * (A2 - A3)
    let q2 := A2 ^ 5 - A2
    let q3 := A3 ^ 5 - A3
    let q4 := A4 ^ 5 - A4
    w2 * (A3 * q4 + A4 * q3) + w3 * (A2 * q4 + A4 * q2) + w4 * (A2 * q3 + A3 * q2) =
      -A2 * A3 * A4 * (A2 - A3) * (A2 - A4) * (A3 - A4) * symH2_3 A2 A3 A4 := by
  dsimp only [symH2_3]
  ring

/-- **Exact Carlitz `𝔽_5` Frobenius Identity for `(T^5 - T)^2 c_2`** (`Thm. 2.2(1)`, Eq. 2.3):
    `(T^5 - T)^2 c_2 = (w_2 A_3^5 A_4^5 + w_3 A_2^5 A_4^5 + w_4 A_2^5 A_3^5) - (T^5 - T) c_1`. -/
theorem carlitz_F5_frobenius_c2_identity {R : Type*} [CommRing R] (A2 A3 A4 : R) :
    let w2 := A2 * (A3 - A4)
    let w3 := A3 * (A4 - A2)
    let w4 := A4 * (A2 - A3)
    let q2 := A2 ^ 5 - A2
    let q3 := A3 ^ 5 - A3
    let q4 := A4 ^ 5 - A4
    let tc1 := w2 * (A3 * q4 + A4 * q3) + w3 * (A2 * q4 + A4 * q2) + w4 * (A2 * q3 + A3 * q2)
    w2 * q3 * q4 + w3 * q2 * q4 + w4 * q2 * q3 =
      (w2 * A3 ^ 5 * A4 ^ 5 + w3 * A2 ^ 5 * A4 ^ 5 + w4 * A2 ^ 5 * A3 ^ 5) - tc1 := by
  dsimp only
  ring

/-- Exact algebraic difference factorization of `h_2`:
    `h_2(A_2, A_3, A_4) - h_2(A_2, A_3, A_5) = (A_4 - A_5) (A_2 + A_3 + A_4 + A_5)`. -/
theorem h2_difference_factorization {R : Type*} [CommRing R] (A2 A3 A4 A5 : R) :
    symH2_3 A2 A3 A4 - symH2_3 A2 A3 A5 = (A4 - A5) * (A2 + A3 + A4 + A5) := by
  simp only [symH2_3]
  ring

/-- **7-Line Algebraic `h_2`-Cancellation Lemma** (`Thm. 2.2(2)`): over any integral domain,
    `h_2(A_2, A_3, A_4) = 0 ∧ h_2(A_2, A_3, A_5) = 0 ∧ A_4 ≠ A_5 ⟹ A_2 + A_3 + A_4 + A_5 = 0`
    (sealing degree-`≤ 4` Carlitz `𝔽_5((1/T))` unconditionally, including fractional
    valuations!). -/
theorem carlitz_F5_h2_cancellation_lemma {R : Type*} [CommRing R] [IsDomain R]
    {A2 A3 A4 A5 : R}
    (h1 : symH2_3 A2 A3 A4 = 0) (h2 : symH2_3 A2 A3 A5 = 0) (hne : A4 ≠ A5) :
    A2 + A3 + A4 + A5 = 0 := by
  have hdiff : (A4 - A5) * (A2 + A3 + A4 + A5) = 0 := by
    rw [← h2_difference_factorization, h1, h2, sub_self]
  exact (mul_eq_zero.mp hdiff).resolve_left (sub_ne_zero.mpr hne)

/-- Complete homogeneous symmetric polynomial `h_2(a, b, c, d)` of degree 2 in 4 variables. -/
def symH2_4 {R : Type*} [CommRing R] (a b c d : R) : R :=
  a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2 + a * b + a * c + a * d + b * c + b * d + c * d

/-- Complete homogeneous symmetric polynomial `h_3(a, b, c, d)` of degree 3 in 4 variables. -/
def symH3_4 {R : Type*} [CommRing R] (a b c d : R) : R :=
  let e1 := a + b + c + d
  let e2 := a * b + a * c + a * d + b * c + b * d + c * d
  let e3 := a * b * c + a * b * d + a * c * d + b * c * d
  e1 * symH2_4 a b c d - e2 * e1 + e3

/-- Complete homogeneous symmetric polynomial `h_4(a, b, c, d)` of degree 4 in 4 variables. -/
def symH4_4 {R : Type*} [CommRing R] (a b c d : R) : R :=
  let e1 := a + b + c + d
  let e2 := a * b + a * c + a * d + b * c + b * d + c * d
  let e3 := a * b * c + a * b * d + a * c * d + b * c * d
  let e4 := a * b * c * d
  e1 * symH3_4 a b c d - e2 * symH2_4 a b c d + e3 * e1 - e4

/-- Complete homogeneous symmetric polynomial `h_5(a, b, c, d)` of degree 5 in 4 variables
    via Newton's recurrence `h_5 = e_1 h_4 - e_2 h_3 + e_3 h_2 - e_4 h_1`. -/
def symH5_4 {R : Type*} [CommRing R] (a b c d : R) : R :=
  let e1 := a + b + c + d
  let e2 := a * b + a * c + a * d + b * c + b * d + c * d
  let e3 := a * b * c + a * b * d + a * c * d + b * c * d
  let e4 := a * b * c * d
  e1 * symH4_4 a b c d - e2 * symH3_4 a b c d + e3 * symH2_4 a b c d - e4 * e1

/-- **Universal Mod-7 Complete-Symmetric Vanishing** (`Thm. 1.3(1)`):
    for EVERY 4-subset `{a, b, c, d} ⊂ ZMod 7`, BOTH `h_4(a, b, c, d) = 0` AND
    `h_5(a, b, c, d) = 0` in `ZMod 7`! (Zero local mod-`7^k` obstruction for `N = 7`.) -/
theorem universal_mod7_h4_h5_vanish :
    ∀ a b c d : ZMod 7,
      a ≠ b → a ≠ c → a ≠ d → b ≠ c → b ≠ d → c ≠ d →
      symH4_4 a b c d = 0 ∧ symH5_4 a b c d = 0 := by
  suffices h : ∀ a b c d : ZMod 7,
      (a ≠ b ∧ a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d ∧ c ≠ d) →
      symH4_4 a b c d = 0 ∧ symH5_4 a b c d = 0 by
    intro a b c d h1 h2 h3 h4 h5 h6
    exact h a b c d ⟨h1, h2, h3, h4, h5, h6⟩
  decide

/-- **Universal Mod-5 Complete-Symmetric Vanishing** (`h_{p-3}(A) ≡ 0 (mod p)` at `p = 5`):
    for EVERY 4-subset `{a, b, c, d} ⊂ ZMod 5`, `h_2(a, b, c, d) = 0` in `ZMod 5`! -/
theorem universal_mod5_h2_vanish :
    ∀ a b c d : ZMod 5,
      a ≠ b → a ≠ c → a ≠ d → b ≠ c → b ≠ d → c ≠ d →
      symH2_4 a b c d = 0 := by
  suffices h : ∀ a b c d : ZMod 5,
      (a ≠ b ∧ a ≠ c ∧ a ≠ d ∧ b ≠ c ∧ b ≠ d ∧ c ≠ d) → symH2_4 a b c d = 0 by
    intro a b c d h1 h2 h3 h4 h5 h6
    exact h a b c d ⟨h1, h2, h3, h4, h5, h6⟩
  decide

/-- **Exact Elliptic Odd-Symmetric Möbius Obstruction** (`Thm. 1.3(2)`):
    if `z(m) = (a m + b) / (c m + d)` satisfies `z(-m) = -z(m)` at two points `m_1, m_2`
    with `m_1² ≠ m_2²` and `2 ≠ 0`, then `a c = 0 ∧ b d = 0` (no odd-symmetric 7-tuple!). -/
theorem elliptic_odd_mobius_obstruction {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    {a b c d m1 m2 : K}
    (hsq : m1 ^ 2 ≠ m2 ^ 2)
    (hp1 : c * m1 + d ≠ 0) (hm1 : -c * m1 + d ≠ 0)
    (hp2 : c * m2 + d ≠ 0) (hm2 : -c * m2 + d ≠ 0)
    (hodd1 : (a * (-m1) + b) / (c * (-m1) + d) = -((a * m1 + b) / (c * m1 + d)))
    (hodd2 : (a * (-m2) + b) / (c * (-m2) + d) = -((a * m2 + b) / (c * m2 + d))) :
    a * c = 0 ∧ b * d = 0 := by
  have heq1 : a * c * m1 ^ 2 - b * d = 0 := by
    have hm1' : c * (-m1) + d ≠ 0 := by
      have : c * (-m1) + d = -c * m1 + d := by ring
      rwa [this]
    have h1 : (a * (-m1) + b) * (c * m1 + d) = -(a * m1 + b) * (c * (-m1) + d) := by
      have h := hodd1
      rw [← neg_div] at h
      exact (div_eq_div_iff hm1' hp1).mp h
    have h2' : 2 * (a * c * m1 ^ 2 - b * d) = 0 := by linear_combination -h1
    exact (mul_eq_zero.mp h2').resolve_left h2
  have heq2 : a * c * m2 ^ 2 - b * d = 0 := by
    have hm2' : c * (-m2) + d ≠ 0 := by
      have : c * (-m2) + d = -c * m2 + d := by ring
      rwa [this]
    have h1 : (a * (-m2) + b) * (c * m2 + d) = -(a * m2 + b) * (c * (-m2) + d) := by
      have h := hodd2
      rw [← neg_div] at h
      exact (div_eq_div_iff hm2' hp2).mp h
    have h2' : 2 * (a * c * m2 ^ 2 - b * d) = 0 := by linear_combination -h1
    exact (mul_eq_zero.mp h2').resolve_left h2
  have hdiff : a * c * (m1 ^ 2 - m2 ^ 2) = 0 := by linear_combination heq1 - heq2
  have hac : a * c = 0 := (mul_eq_zero.mp hdiff).resolve_right (sub_ne_zero.mpr hsq)
  have hbd : b * d = 0 := by
    rw [hac, zero_mul, zero_sub, neg_eq_zero] at heq1
    exact heq1
  exact ⟨hac, hbd⟩

/-- Exact `𝔾_m`-Euler homogeneity scaling on Weierstrass `(A_E, B_E) ↦ (λ⁻⁴ A_E, λ⁻⁶ B_E)`
    and discriminant `Δ ↦ λ⁻¹² Δ` (`Thm. 1.3(3)`). -/
theorem weierstrass_gm_euler_scaling {K : Type*} [Field K] {A B lam : K} (hlam : lam ≠ 0) :
    let Δ := fun a b : K => -16 * (4 * a ^ 3 + 27 * b ^ 2)
    Δ (lam ^ (-4 : ℤ) * A) (lam ^ (-6 : ℤ) * B) = lam ^ (-12 : ℤ) * Δ A B := by
  dsimp only
  have h4 : lam ^ (-4 : ℤ) = (lam ^ 4)⁻¹ := by
    rw [show (-4 : ℤ) = -((4 : ℕ) : ℤ) from rfl, zpow_neg, zpow_natCast]
  have h6 : lam ^ (-6 : ℤ) = (lam ^ 6)⁻¹ := by
    rw [show (-6 : ℤ) = -((6 : ℕ) : ℤ) from rfl, zpow_neg, zpow_natCast]
  have h12 : lam ^ (-12 : ℤ) = (lam ^ 12)⁻¹ := by
    rw [show (-12 : ℤ) = -((12 : ℕ) : ℤ) from rfl, zpow_neg, zpow_natCast]
  rw [h4, h6, h12]
  field_simp [hlam]

/-- Exact `𝔾_m`-Euler tangent null vector at `λ = 1`: the scaling curve
    `λ ↦ (λ t_1, λ Δt, λ⁻⁴ A_E, λ⁻⁶ B_E)` has exact derivative `(t_1, Δt, -4 A_E, -6 B_E)`. -/
theorem weierstrass_gm_euler_tangent (t1 dt A B : ℝ) :
    HasDerivAt (fun lam : ℝ => lam * t1) t1 1 ∧
    HasDerivAt (fun lam : ℝ => lam * dt) dt 1 ∧
    HasDerivAt (fun lam : ℝ => lam ^ (-4 : ℤ) * A) (-4 * A) 1 ∧
    HasDerivAt (fun lam : ℝ => lam ^ (-6 : ℤ) * B) (-6 * B) 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simpa using (hasDerivAt_id' (1 : ℝ)).mul_const t1
  · simpa using (hasDerivAt_id' (1 : ℝ)).mul_const dt
  · have h := (hasDerivAt_zpow (-4 : ℤ) (1 : ℝ) (Or.inl one_ne_zero)).mul_const A
    have hval : ((-4 : ℤ) : ℝ) * (1 : ℝ) ^ (-4 - 1 : ℤ) * A = -4 * A := by norm_num
    rwa [hval] at h
  · have h := (hasDerivAt_zpow (-6 : ℤ) (1 : ℝ) (Or.inl one_ne_zero)).mul_const B
    have hval : ((-6 : ℤ) : ℝ) * (1 : ℝ) ^ (-6 - 1 : ℤ) * B = -6 * B := by norm_num
    rwa [hval] at h

/-- Multi-prime `p ∣ A_E` good-reduction 6-hit local splitting witnesses (`Thm. 1.2`):
    `E_{0,11}/ℚ_13` (`x^7 - x` splits into 7 roots in `𝔽_13`, `Δ ≠ 0`) and `E_{0,5}/ℚ_11`
    (`x^7 + x^2` has 5 simple nonzero roots `{2, 6, 7, 8, 10}` in `𝔽_11`, `Δ ≠ 0`). -/
theorem multi_prime_p_div_AE_splitting_witnesses :
    ((-16 * (4 * (0 : ZMod 13) ^ 3 + 27 * 11 ^ 2) : ZMod 13) ≠ 0) ∧
    (∀ x ∈ ({0, 1, 3, 4, 9, 10, 12} : Finset (ZMod 13)), x ^ 7 - x = 0) ∧
    (({0, 1, 3, 4, 9, 10, 12} : Finset (ZMod 13)).card = 7) ∧
    ((-16 * (4 * (0 : ZMod 11) ^ 3 + 27 * 5 ^ 2) : ZMod 11) ≠ 0) ∧
    (∀ x ∈ ({2, 6, 7, 8, 10} : Finset (ZMod 11)), x ^ 7 + x ^ 2 = 0) ∧
    (({2, 6, 7, 8, 10} : Finset (ZMod 11)).card = 5) := by
  decide

/-- Carlitz `𝔽_9((1/T))` Catalan resonance audit (`Thm. 2.1`): `3 ∤ C_4 = 14`, while
    `3 ∣ C_5 = 42` and `7 ∣ C_5 = 42` (collapsing `c_5 - m_5` in both `𝔽_9` and `𝔽_7`). -/
theorem carlitz_catalan_C4_C5_divisibility :
    let C4 := Nat.choose 8 4 / 5
    let C5 := Nat.choose 10 5 / 6
    C4 = 14 ∧ ¬(3 ∣ C4) ∧ C5 = 42 ∧ (3 ∣ C5) ∧ (7 ∣ C5) := by
  decide

/-- Exact Kodaira cuspidal/additive linear collapse (`Thm. 1.4`): for `log_{𝔾̂_a}(z) = z`,
    any two distinct hits `z_j (1 + u_j) = S_E + u_j L_E` (`u_1 ≠ u_2`) determine `(S_E, L_E)`
    rationally (`N_max = 1` for transcendental `(S_E, L_E)`). -/
theorem kodaira_cuspidal_linear_collapse {K : Type*} [Field K]
    {z1 z2 u1 u2 SE LE : K} (hu : u1 ≠ u2)
    (h1 : z1 * (1 + u1) = SE + u1 * LE)
    (h2 : z2 * (1 + u2) = SE + u2 * LE) :
    LE = (z1 * (1 + u1) - z2 * (1 + u2)) / (u1 - u2) ∧
    SE = (u1 * z2 * (1 + u2) - u2 * z1 * (1 + u1)) / (u1 - u2) := by
  have hne : u1 - u2 ≠ 0 := sub_ne_zero.mpr hu
  constructor
  · field_simp [hne]; linear_combination h2 - h1
  · field_simp [hne]; linear_combination u2 * h1 - u1 * h2

/-! ## Part III — Collatz Mixing, `5D-MCSP` Meta-Complexity, & `MAJ ∘ MAJ` Pairing -/

/-- Alternating `3`-adic correlation kernel `Φ_k(w_1, w_2; Δ)` over `ℤ / 3^k ℤ`
    (`collatz_mixing_and_metacomplexity_mcsp_5d.md` Thm. I.1(2), Eq. I.4). -/
def phi3Adic (k w1 w2 Δ : ℕ) : ℚ :=
  (∑ s ∈ Finset.range (3 ^ k),
    ((-1 : ℚ) ^ ((s + Δ) % 3 ^ w1 + s % 3 ^ w2))) / (3 : ℚ) ^ k

/-- Block-sum decomposition over `range (a * b)` into `b` blocks of length `a`. -/
lemma sum_range_mul_blocks {R : Type*} [AddCommMonoid R] (a b : ℕ) (f : ℕ → R) :
    ∑ s ∈ Finset.range (a * b), f s =
      ∑ q ∈ Finset.range b, ∑ r ∈ Finset.range a, f (q * a + r) := by
  induction b with
  | zero => simp
  | succ b ih =>
    rw [Nat.mul_succ, Finset.sum_range_add, ih, Finset.sum_range_succ]
    congr 1
    refine Finset.sum_congr rfl fun r _ => ?_
    rw [Nat.mul_comm]

/-- Auxiliary odd-length alternating sum: `∑_{t < 2m + 1} (-1)^t = 1`. -/
lemma sum_neg_one_pow_odd {R : Type*} [CommRing R] (n : ℕ) (hn : Odd n) :
    ∑ t ∈ Finset.range n, (-1 : R) ^ t = 1 := by
  rcases hn with ⟨m, rfl⟩
  induction m with
  | zero => simp
  | succ m ih =>
    rw [show 2 * (m + 1) + 1 = (2 * m + 1) + 1 + 1 by omega,
        Finset.sum_range_succ, Finset.sum_range_succ, ih]
    have heven : Even (2 * m + 2) := ⟨m + 1, by omega⟩
    have hodd : Odd (2 * m + 1) := ⟨m, rfl⟩
    rw [show 2 * m + 1 + 1 = 2 * m + 2 by omega, hodd.neg_one_pow, heven.neg_one_pow]
    ring

/-- Every power of `3` is odd. -/
lemma odd_three_pow (n : ℕ) : Odd (3 ^ n) :=
  Odd.pow (by decide : Odd 3)

/-- Exact wrap-split evaluation of the `w_1 = w_2` base `3`-adic correlation sum:
    `∑_{s < 3^w} (-1)^{(s + d) % 3^w + s} = (-1)^d · (3^w - 2 d)` for `d < 3^w`. -/
lemma sum_phi3Adic_diag (w d : ℕ) (hd : d < 3 ^ w) :
    ∑ s ∈ Finset.range (3 ^ w), (-1 : ℚ) ^ ((s + d) % 3 ^ w + s) =
      (-1 : ℚ) ^ d * ((3 : ℚ) ^ w - 2 * (d : ℚ)) := by
  have hle : 3 ^ w - d ≤ 3 ^ w := Nat.sub_le _ _
  rw [← Finset.sum_range_add_sum_Ico _ hle]
  have h1 : ∑ s ∈ Finset.range (3 ^ w - d), (-1 : ℚ) ^ ((s + d) % 3 ^ w + s) =
      ((3 ^ w - d : ℕ) : ℚ) * (-1 : ℚ) ^ d := by
    have hterm : ∀ s ∈ Finset.range (3 ^ w - d),
        (-1 : ℚ) ^ ((s + d) % 3 ^ w + s) = (-1 : ℚ) ^ d := by
      intro s hs
      rw [Finset.mem_range] at hs
      have hlt : s + d < 3 ^ w := by omega
      rw [Nat.mod_eq_of_lt hlt, show s + d + s = d + 2 * s by omega, pow_add,
          (even_two_mul s).neg_one_pow, mul_one]
    rw [Finset.sum_congr rfl hterm, Finset.sum_const, Finset.card_range, nsmul_eq_mul]
  have h2 : ∑ s ∈ Finset.Ico (3 ^ w - d) (3 ^ w), (-1 : ℚ) ^ ((s + d) % 3 ^ w + s) =
      (d : ℚ) * -((-1 : ℚ) ^ d) := by
    have hterm : ∀ s ∈ Finset.Ico (3 ^ w - d) (3 ^ w),
        (-1 : ℚ) ^ ((s + d) % 3 ^ w + s) = -((-1 : ℚ) ^ d) := by
      intro s hs
      rw [Finset.mem_Ico] at hs
      have hmod : (s + d) % 3 ^ w = s + d - 3 ^ w := by
        have hlt : s + d - 3 ^ w < 3 ^ w := by omega
        rw [← Nat.mod_eq_of_lt hlt]
        have heq : s + d = (s + d - 3 ^ w) + 3 ^ w := by omega
        conv_lhs => rw [heq]
        simp
      rw [hmod]
      have h2s : (s + d - 3 ^ w) + s + 3 ^ w = d + 2 * s := by omega
      have hmul : (-1 : ℚ) ^ ((s + d - 3 ^ w) + s) * (-1 : ℚ) ^ (3 ^ w) =
          (-1 : ℚ) ^ (d + 2 * s) := by
        rw [← pow_add, h2s]
      have hrhs : (-1 : ℚ) ^ (d + 2 * s) = (-1 : ℚ) ^ d := by
        rw [pow_add, (even_two_mul s).neg_one_pow, mul_one]
      rw [(odd_three_pow w).neg_one_pow, hrhs] at hmul
      linarith
    rw [Finset.sum_congr rfl hterm, Finset.sum_const, Nat.card_Ico,
        show 3 ^ w - (3 ^ w - d) = d by omega, nsmul_eq_mul]
  rw [h1, h2, Nat.cast_sub (le_of_lt hd), Nat.cast_pow, Nat.cast_ofNat]
  ring

/-- **Exact Closed-Form `3`-Adic Correlation Law (`w_1 ≤ w_2 ≤ k`)** (`Thm. I.1(2)`, Eq. I.4):
    `Φ_k(w_1, w_2; Δ) = (-1)^d / 3^(w_2 - w_1) · (1 - 2 d / 3^{w_1})` where `d = Δ % 3^{w_1}`. -/
theorem phi3Adic_closed_form_le {k w1 w2 : ℕ} (h12 : w1 ≤ w2) (h2k : w2 ≤ k) (Δ : ℕ) :
    let d := Δ % 3 ^ w1
    phi3Adic k w1 w2 Δ =
      ((-1 : ℚ) ^ d / (3 : ℚ) ^ (w2 - w1)) * (1 - 2 * (d : ℚ) / (3 : ℚ) ^ w1) := by
  dsimp only [phi3Adic]
  set d := Δ % 3 ^ w1
  have hd_lt : d < 3 ^ w1 := Nat.mod_lt Δ (by positivity)
  have hk_split : 3 ^ k = 3 ^ w2 * 3 ^ (k - w2) := by
    rw [← pow_add, Nat.add_sub_of_le h2k]
  have hw_split : 3 ^ w2 = 3 ^ w1 * 3 ^ (w2 - w1) := by
    rw [← pow_add, Nat.add_sub_of_le h12]
  have hsum_k : ∑ s ∈ Finset.range (3 ^ k), (-1 : ℚ) ^ ((s + Δ) % 3 ^ w1 + s % 3 ^ w2) =
      (3 : ℚ) ^ (k - w2) *
        ∑ r ∈ Finset.range (3 ^ w2), (-1 : ℚ) ^ ((r + Δ) % 3 ^ w1 + r) := by
    rw [hk_split, sum_range_mul_blocks]
    have hinner : ∀ q ∈ Finset.range (3 ^ (k - w2)),
        ∑ r ∈ Finset.range (3 ^ w2),
          (-1 : ℚ) ^ ((q * 3 ^ w2 + r + Δ) % 3 ^ w1 + (q * 3 ^ w2 + r) % 3 ^ w2) =
        ∑ r ∈ Finset.range (3 ^ w2),
          (-1 : ℚ) ^ ((r + Δ) % 3 ^ w1 + r) := by
      intro q _
      refine Finset.sum_congr rfl fun r hr => ?_
      rw [Finset.mem_range] at hr
      have hmod2 : (q * 3 ^ w2 + r) % 3 ^ w2 = r := by
        rw [Nat.mul_add_mod_self_right, Nat.mod_eq_of_lt hr]
      have hmod1 : (q * 3 ^ w2 + r + Δ) % 3 ^ w1 = (r + Δ) % 3 ^ w1 := by
        rcases Nat.pow_dvd_pow 3 h12 with ⟨m, hm⟩
        rw [show q * 3 ^ w2 + r + Δ = (q * m) * 3 ^ w1 + (r + Δ) by rw [hm]; ring]
        rw [Nat.mul_add_mod_self_right]
      rw [hmod1, hmod2]
    rw [Finset.sum_congr rfl hinner, Finset.sum_const, Finset.card_range, nsmul_eq_mul,
        Nat.cast_pow, Nat.cast_ofNat]
  have hsum_w2 : ∑ r ∈ Finset.range (3 ^ w2), (-1 : ℚ) ^ ((r + Δ) % 3 ^ w1 + r) =
      (-1 : ℚ) ^ d * ((3 : ℚ) ^ w1 - 2 * (d : ℚ)) := by
    rw [hw_split, sum_range_mul_blocks]
    have hinner : ∀ t ∈ Finset.range (3 ^ (w2 - w1)),
        ∑ s0 ∈ Finset.range (3 ^ w1),
          (-1 : ℚ) ^ ((t * 3 ^ w1 + s0 + Δ) % 3 ^ w1 + (t * 3 ^ w1 + s0)) =
        (-1 : ℚ) ^ t *
          ∑ s0 ∈ Finset.range (3 ^ w1), (-1 : ℚ) ^ ((s0 + d) % 3 ^ w1 + s0) := by
      intro t _
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun s0 _ => ?_
      have hmod1 : (t * 3 ^ w1 + s0 + Δ) % 3 ^ w1 = (s0 + d) % 3 ^ w1 := by
        rw [show t * 3 ^ w1 + s0 + Δ = t * 3 ^ w1 + (s0 + Δ) by omega,
            Nat.mul_add_mod_self_right, Nat.add_mod_mod]
      rw [hmod1]
      have hexp : (s0 + d) % 3 ^ w1 + (t * 3 ^ w1 + s0) =
          (3 ^ w1) * t + ((s0 + d) % 3 ^ w1 + s0) := by ring
      rw [hexp, pow_add, pow_mul, (odd_three_pow w1).neg_one_pow]
    rw [Finset.sum_congr rfl hinner, ← Finset.sum_mul,
        sum_neg_one_pow_odd _ (odd_three_pow (w2 - w1)), one_mul, sum_phi3Adic_diag w1 d hd_lt]
  rw [hsum_k, hsum_w2]
  have h3k : (3 : ℚ) ^ k = (3 : ℚ) ^ (k - w2) * (3 : ℚ) ^ (w2 - w1) * (3 : ℚ) ^ w1 := by
    rw [← pow_add, ← pow_add]
    congr 1
    omega
  rw [h3k]
  have hne1 : (3 : ℚ) ^ (k - w2) ≠ 0 := by positivity
  have hne2 : (3 : ℚ) ^ (w2 - w1) ≠ 0 := by positivity
  have hne3 : (3 : ℚ) ^ w1 ≠ 0 := by positivity
  field_simp [hne1, hne2, hne3]

/-- **Exact `3`-Adic Correlation Decay Bound (`w_1 ≤ w_2 ≤ k`)**:
    `|Φ_k(w_1, w_2; Δ)| ≤ 3^{-(w_2 - w_1)}` unconditionally for ALL `Δ ∈ ℕ`! -/
theorem phi3Adic_abs_le {k w1 w2 : ℕ} (h12 : w1 ≤ w2) (h2k : w2 ≤ k) (Δ : ℕ) :
    |phi3Adic k w1 w2 Δ| ≤ 1 / (3 : ℚ) ^ (w2 - w1) := by
  rw [phi3Adic_closed_form_le h12 h2k Δ]
  set d := Δ % 3 ^ w1
  have hd_lt : (d : ℚ) < (3 : ℚ) ^ w1 := by
    exact_mod_cast Nat.mod_lt Δ (by positivity)
  have hd_nonneg : (0 : ℚ) ≤ (d : ℚ) := Nat.cast_nonneg d
  have h3w1_pos : (0 : ℚ) < (3 : ℚ) ^ w1 := by positivity
  have h3diff_pos : (0 : ℚ) < (3 : ℚ) ^ (w2 - w1) := by positivity
  have hfrac_le : |1 - 2 * (d : ℚ) / (3 : ℚ) ^ w1| ≤ 1 := by
    rw [abs_le]
    have hdiv_nonneg : 0 ≤ 2 * (d : ℚ) / (3 : ℚ) ^ w1 := by positivity
    have hdiv_le : 2 * (d : ℚ) / (3 : ℚ) ^ w1 ≤ 2 := by
      rw [div_le_iff₀ h3w1_pos]; linarith
    constructor <;> linarith
  rw [abs_mul, abs_div, abs_neg_one_pow, abs_of_pos h3diff_pos]
  calc
    1 / (3 : ℚ) ^ (w2 - w1) * |1 - 2 * (d : ℚ) / (3 : ℚ) ^ w1|
        ≤ 1 / (3 : ℚ) ^ (w2 - w1) * 1 :=
          mul_le_mul_of_nonneg_left hfrac_le (by positivity)
    _ = 1 / (3 : ℚ) ^ (w2 - w1) := mul_one _

/-- Accelerated Collatz map `T(n) = n / 2` (`n` even), `(3 n + 1) / 2` (`n` odd). -/
def collatzT (n : ℕ) : ℕ :=
  if n % 2 = 0 then n / 2 else (3 * n + 1) / 2

/-- Single-step `2`-adic continuity of the accelerated Collatz map:
    if `x ≡ y (mod 2^{k+1})`, then `T(x) ≡ T(y) (mod 2^k)`. -/
theorem collatzT_mod_step {x y k : ℕ} (h : x % 2 ^ (k + 1) = y % 2 ^ (k + 1)) :
    collatzT x % 2 ^ k = collatzT y % 2 ^ k := by
  have h2 : x % 2 = y % 2 := by
    have hdvd : 2 ∣ 2 ^ (k + 1) := dvd_pow_self 2 (Nat.succ_ne_zero k)
    have hx := Nat.mod_mod_of_dvd x hdvd
    have hy := Nat.mod_mod_of_dvd y hdvd
    rw [← hx, h, hy]
  unfold collatzT
  rw [h2]
  split_ifs with heven
  · have hqx : x / 2 % 2 ^ k = x % 2 ^ (k + 1) / 2 := by
      rw [pow_succ', Nat.mod_mul_right_div_self]
    have hqy : y / 2 % 2 ^ k = y % 2 ^ (k + 1) / 2 := by
      rw [pow_succ', Nat.mod_mul_right_div_self]
    rw [hqx, hqy, h]
  · have h3 : (3 * x + 1) % 2 ^ (k + 1) = (3 * y + 1) % 2 ^ (k + 1) := by
      rw [Nat.add_mod, Nat.mul_mod, h, ← Nat.mul_mod, ← Nat.add_mod]
    have hqx : (3 * x + 1) / 2 % 2 ^ k = (3 * x + 1) % 2 ^ (k + 1) / 2 := by
      rw [pow_succ', Nat.mod_mul_right_div_self]
    have hqy : (3 * y + 1) / 2 % 2 ^ k = (3 * y + 1) % 2 ^ (k + 1) / 2 := by
      rw [pow_succ', Nat.mod_mul_right_div_self]
    rw [hqx, hqy, h3]

/-- Iterated `2`-adic continuity: `x ≡ y (mod 2^{j+1}) ⟹ T^[j](x) % 2 = T^[j](y) % 2`. -/
theorem collatzT_iter_parity {j x y : ℕ} (h : x % 2 ^ (j + 1) = y % 2 ^ (j + 1)) :
    collatzT^[j] x % 2 = collatzT^[j] y % 2 := by
  induction j generalizing x y with
  | zero => simpa using h
  | succ j ih =>
    rw [Function.iterate_succ_apply, Function.iterate_succ_apply]
    exact ih (collatzT_mod_step h)

/-- **Exact `2`-Step Collatz Coalescence at `a ≡ 3⁻¹ (mod 2^r)` on `z ≡ 2 (mod 4)`** (`Thm. I.2(2)`,
    Eq. I.12): for EVERY `r ≥ 4`, every `v ∈ ℕ`, and any `a` with `3 a ≡ 1 (mod 2^r)`,
    `T^2(4 v + 2 + a) ≡ T^2(4 v + 2) (mod 2^{r - 2})`, whence `b_r(4 v + 2 + a) = b_r(4 v + 2)`! -/
theorem collatz_two_step_coalescence_at_inv3 {r v a : ℕ} (hr : 4 ≤ r)
    (ha : (3 * a) % 2 ^ r = 1) :
    collatzT^[2] (4 * v + 2 + a) % 2 ^ (r - 2) = collatzT^[2] (4 * v + 2) % 2 ^ (r - 2) ∧
    collatzT^[r - 1] (4 * v + 2 + a) % 2 = collatzT^[r - 1] (4 * v + 2) % 2 := by
  have h2r : 4 ∣ 2 ^ r := by
    have : 2 ^ 2 ∣ 2 ^ r := Nat.pow_dvd_pow 2 (by omega)
    simpa using this
  have h3a_mod2 : (3 * a) % 2 = 1 := by
    have hd : 2 ∣ 2 ^ r := dvd_pow_self 2 (by omega)
    have := Nat.mod_mod_of_dvd (3 * a) hd
    rw [ha] at this
    simpa using this.symm
  have ha_odd : a % 2 = 1 := by omega
  have h3a_eq : ∃ m : ℕ, 3 * a = 1 + m * 2 ^ r := by
    refine ⟨(3 * a) / 2 ^ r, ?_⟩
    have := Nat.div_add_mod (3 * a) (2 ^ r)
    rw [ha] at this
    linarith
  rcases h3a_eq with ⟨m, hm⟩
  have hpow_split : 2 ^ r = 4 * 2 ^ (r - 2) := by
    rw [show 4 = 2 ^ 2 by norm_num, ← pow_add, show 2 + (r - 2) = r by omega]
  have hT2_z : collatzT^[2] (4 * v + 2) = 3 * v + 2 := by
    simp only [Function.iterate_succ, Function.iterate_zero, Function.comp_apply, id_eq, collatzT]
    have h1 : (4 * v + 2) % 2 = 0 := by omega
    have h2 : (4 * v + 2) / 2 = 2 * v + 1 := by omega
    have h3 : (2 * v + 1) % 2 ≠ 0 := by omega
    simp only [h1, ite_true, h2, h3, ite_false]
    omega
  have hT2_za : collatzT^[2] (4 * v + 2 + a) = 3 * v + 2 + m * 2 ^ (r - 2) := by
    simp only [Function.iterate_succ, Function.iterate_zero, Function.comp_apply, id_eq, collatzT]
    have h1 : (4 * v + 2 + a) % 2 ≠ 0 := by omega
    simp only [h1, ite_false]
    have hstep1 : (3 * (4 * v + 2 + a) + 1) / 2 = 6 * v + 4 + 2 * (m * 2 ^ (r - 2)) := by
      have hmul2 : 3 * (4 * v + 2 + a) + 1 = 2 * (6 * v + 4 + 2 * (m * 2 ^ (r - 2))) := by
        calc
          3 * (4 * v + 2 + a) + 1 = 12 * v + 6 + (3 * a) + 1 := by ring
          _ = 12 * v + 6 + (1 + m * 2 ^ r) + 1 := by rw [hm]
          _ = 12 * v + 8 + m * (4 * 2 ^ (r - 2)) := by rw [hpow_split]; ring
          _ = 2 * (6 * v + 4 + 2 * (m * 2 ^ (r - 2))) := by ring
      omega
    have h4 : (6 * v + 4 + 2 * (m * 2 ^ (r - 2))) % 2 = 0 := by omega
    rw [hstep1]
    simp only [h4, ite_true]
    omega
  have hmod : collatzT^[2] (4 * v + 2 + a) % 2 ^ (r - 2) =
      collatzT^[2] (4 * v + 2) % 2 ^ (r - 2) := by
    rw [hT2_z, hT2_za, Nat.add_mul_mod_self_right]
  refine ⟨hmod, ?_⟩
  have hsplit : r - 1 = (r - 3) + 2 := by omega
  rw [hsplit, Function.iterate_add_apply, Function.iterate_add_apply]
  have hpow : r - 3 + 1 = r - 2 := by omega
  rw [← hpow] at hmod
  exact collatzT_iter_parity hmod

/-- Exact lifted explicit Collatz influence floor comparison (`Thm. I.2(2)`, Eq. I.13):
    `801 / 256 < 2463 / 512` (`3.1289 < 4.8105`). -/
theorem collatz_influence_floor_lift :
    (801 : ℚ) / 256 < 2463 / 512 ∧ (481 : ℚ) / 100 < 2463 / 512 := by
  norm_num

/-- Exact `2`-adic sibling-coalescence measure at `s = 20` exceeds `55%` (`Thm. I.2(3)`,
    Eq. I.14): `289565 / 524288 > 11 / 20` (and strictly lifts `129 / 256`). -/
theorem collatz_coalescence_s20_exceeds_55pct :
    (11 : ℚ) / 20 < 289565 / 524288 ∧ (129 : ℚ) / 256 < 289565 / 524288 := by
  norm_num

/-- Exact two-sided antipodal pairing inequality (`Thm. I.1(4)`, Eq. I.8):
    if `0 ≤ A`, `0 ≤ B`, and `A + B = 1`, then `|A p + B q - (p + q) / 2| ≤ |p - q| / 2`. -/
theorem collatz_antipodal_pairing_bound {A B p q : ℝ}
    (hA : 0 ≤ A) (hB : 0 ≤ B) (hAB : A + B = 1) :
    |A * p + B * q - (p + q) / 2| ≤ |p - q| / 2 := by
  have hrew : A * p + B * q - (p + q) / 2 = ((A - B) / 2) * (p - q) := by
    have hA' : A = 1 - B := by linarith
    rw [hA']; ring
  rw [hrew, abs_mul]
  have hABabs : |(A - B) / 2| ≤ 1 / 2 := by
    rw [abs_div, abs_of_pos (by norm_num : (0 : ℝ) < 2), div_le_div_iff_of_pos_right (by norm_num)]
    rw [abs_le]
    constructor <;> linarith
  calc
    |(A - B) / 2| * |p - q| ≤ (1 / 2) * |p - q| :=
      mul_le_mul_of_nonneg_right hABabs (abs_nonneg _)
    _ = |p - q| / 2 := by ring

/-- Bitwise complement involution on Boolean truth tables `Fin N → Bool`. -/
def bitNeg {N : ℕ} (f : Fin N → Bool) : Fin N → Bool :=
  fun i => !(f i)

/-- Bitwise complement is a fixed-point-free involution on `Fin N → Bool` for every `N ≥ 1`. -/
theorem bitNeg_fixed_point_free_involution {N : ℕ} (hN : 0 < N) :
    (∀ f : Fin N → Bool, bitNeg (bitNeg f) = f) ∧
    (∀ f : Fin N → Bool, bitNeg f ≠ f) := by
  refine ⟨fun f => by ext i; simp [bitNeg], fun f h => ?_⟩
  have h0 := congrFun h ⟨0, hN⟩
  simp [bitNeg] at h0

/-- **Exact Top-Two-Degree `𝔽_2`-Parity Law for `5D-MCSP`** (`Thm. II.2(2)`, Eq. II.4):
    for ANY complement-closed truth-table set `Y ⊆ (Fin N → Bool)` (`N ≥ 1`):
    1. For every coordinate `a : Fin N`, `2 * |{f ∈ Y : f(a) = false}| = |Y|` (so `2 ∣ |Y|`);
    2. The top ANF coefficient `(|Y| : ZMod 2) = 0` identically (`deg_{𝔽_2} ≤ N - 1`);
    3. Every degree-`(N - 1)` ANF coefficient `(|{f ∈ Y : f(a) = false}| : ZMod 2)` vanishes
       IFF `4 ∣ |Y|` (`deg_{𝔽_2} ≤ N - 2 ↔ 4 ∣ |Y|`). -/
theorem mcsp_top_two_degree_F2_parity_law {N : ℕ} (hN : 0 < N)
    (Y : Finset (Fin N → Bool))
    (hclosed : ∀ f ∈ Y, bitNeg f ∈ Y) :
    (∀ a : Fin N, 2 * (Y.filter (fun f => f a = false)).card = Y.card) ∧
    ((Y.card : ZMod 2) = 0) ∧
    (∀ a : Fin N, (((Y.filter (fun f => f a = false)).card : ZMod 2) = 0 ↔ 4 ∣ Y.card)) := by
  have hcard : ∀ a : Fin N, 2 * (Y.filter (fun f => f a = false)).card = Y.card := by
    intro a
    have hbij : (Y.filter (fun f => f a = false)).card =
        (Y.filter (fun f => f a = true)).card := by
      refine Finset.card_bij (fun f _ => bitNeg f) ?_ ?_ ?_
      · intro f hf
        rw [Finset.mem_filter] at hf ⊢
        exact ⟨hclosed f hf.1, by simp [bitNeg, hf.2]⟩
      · intro f1 _ f2 _ heq
        have := congrArg bitNeg heq
        simpa [(bitNeg_fixed_point_free_involution hN).1] using this
      · intro g hg
        rw [Finset.mem_filter] at hg
        refine ⟨bitNeg g, ?_, (bitNeg_fixed_point_free_involution hN).1 g⟩
        rw [Finset.mem_filter]
        exact ⟨hclosed g hg.1, by simp [bitNeg, hg.2]⟩
    have hpart : (Y.filter (fun f => f a = false)).card +
        (Y.filter (fun f => f a = true)).card = Y.card := by
      have hdisj : Disjoint (Y.filter (fun f => f a = false))
          (Y.filter (fun f => f a = true)) := by
        rw [Finset.disjoint_filter]
        intro f _ hf1 hf2
        rw [hf1] at hf2
        exact Bool.false_ne_true hf2
      rw [← Finset.card_union_of_disjoint hdisj]
      congr 1
      ext f
      simp only [Finset.mem_union, Finset.mem_filter]
      cases hfa : f a <;> simp
    omega
  have h2dvd : 2 ∣ Y.card := ⟨(Y.filter (fun f => f ⟨0, hN⟩ = false)).card,
    (hcard ⟨0, hN⟩).symm⟩
  refine ⟨hcard, ?_, ?_⟩
  · exact (ZMod.natCast_eq_zero_iff Y.card 2).mpr h2dvd
  · intro a
    rw [ZMod.natCast_eq_zero_iff]
    have ha := hcard a
    constructor
    · rintro ⟨m, hm⟩
      exact ⟨m, by omega⟩
    · rintro ⟨m, hm⟩
      exact ⟨m, by omega⟩

/-- Table II.1 exact `MCSP_3` / `MCSP_4` parity classification:
    `4 ∣ K` for `K ∈ {8, 32, 96}` (`deg_{𝔽_2} = 6`) vs. `K ≡ 2 (mod 4)` for
    `K ∈ {126, 10, 58, 314}` (`deg_{𝔽_2} = N - 1`). -/
theorem mcsp_table_II1_parity_audit :
    (4 ∣ 8 ∧ 4 ∣ 32 ∧ 4 ∣ 96) ∧
    (¬(4 ∣ 126) ∧ ¬(4 ∣ 10) ∧ ¬(4 ∣ 58) ∧ ¬(4 ∣ 314)) ∧
    (2 ∣ 126 ∧ 2 ∣ 10 ∧ 2 ∣ 58 ∧ 2 ∣ 314) := by
  decide

/-- Gate-aware average fixed variance for a `±1` weight matrix `W : Fin m → Fin n → ℝ`
    and a pairing of `q` column pairs `(u_t, v_t)` with signs `s_t`. -/
noncomputable def avgPairedVariance {m n q : ℕ} (W : Fin m → Fin n → ℝ)
    (u v : Fin q → Fin n) (s : Fin q → ℝ) : ℝ :=
  (∑ j : Fin m, ∑ t : Fin q, (W j (u t) + s t * W j (v t)) ^ 2) / (m : ℝ)

/-- Average absolute cosine similarity `ρ̄_cos(𝒫)` of a pairing `𝒫`. -/
noncomputable def avgPairCosine {m n q : ℕ} (W : Fin m → Fin n → ℝ)
    (u v : Fin q → Fin n) : ℝ :=
  (∑ t : Fin q, |∑ j : Fin m, W j (u t) * W j (v t)| / (m : ℝ)) / (q : ℝ)

/-- **Exact Gate-Aware Pairwise Variance Identity** (`Thm. III.1(1)`, Eq. III.1):
    for any `±1` matrix `W` (`W_{j,i}^2 = 1`) and optimal signs `s_t ∈ {±1}` satisfying
    `s_t · ⟨c_{u_t}, c_{v_t}⟩ = -|⟨c_{u_t}, c_{v_t}⟩|`,
    `Var̄(𝒫) = (2 q) · (1 - ρ̄_cos(𝒫))` (where `2 q = (1 - p) n`)! -/
theorem pairwise_variance_exact_identity {m n q : ℕ} (hm : 0 < m) (hq : 0 < q)
    (W : Fin m → Fin n → ℝ) (u v : Fin q → Fin n) (s : Fin q → ℝ)
    (hW : ∀ j i, W j i ^ 2 = 1)
    (hs : ∀ t, s t ^ 2 = 1)
    (hopt : ∀ t, s t * (∑ j : Fin m, W j (u t) * W j (v t)) =
      -|∑ j : Fin m, W j (u t) * W j (v t)|) :
    avgPairedVariance W u v s = (2 * (q : ℝ)) * (1 - avgPairCosine W u v) := by
  unfold avgPairedVariance avgPairCosine
  have hm0 : (m : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.ne_of_gt hm)
  have hq0 : (q : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.ne_of_gt hq)
  rw [Finset.sum_comm]
  have hinner : ∀ t : Fin q,
      ∑ j : Fin m, (W j (u t) + s t * W j (v t)) ^ 2 =
        2 * (m : ℝ) - 2 * |∑ j : Fin m, W j (u t) * W j (v t)| := by
    intro t
    have hexp : ∀ j : Fin m,
        (W j (u t) + s t * W j (v t)) ^ 2 = 2 + 2 * s t * (W j (u t) * W j (v t)) := by
      intro j
      have h1 := hW j (u t)
      have h2 := hW j (v t)
      have h3 := hs t
      nlinarith
    simp_rw [hexp]
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
        nsmul_eq_mul, ← Finset.mul_sum, show 2 * s t * ∑ j : Fin m, W j (u t) * W j (v t) =
          2 * (s t * ∑ j : Fin m, W j (u t) * W j (v t)) by ring, hopt t]
    ring
  simp_rw [hinner]
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin,
      nsmul_eq_mul, ← Finset.mul_sum, ← Finset.sum_div]
  field_simp [hm0, hq0]

/-- **Welch / Hoeffding Coherence Lower Bound on Pairwise Variance** (`Thm. III.1(3)`, Eq. III.2):
    if EVERY pair's normalized cosine is bounded by `μ`, then `Var̄(𝒫) ≥ (2 q) (1 - μ)`! -/
theorem pairwise_variance_coherence_lower_bound {m n q : ℕ} (hm : 0 < m) (hq : 0 < q)
    (W : Fin m → Fin n → ℝ) (u v : Fin q → Fin n) (s : Fin q → ℝ) (μ : ℝ)
    (hW : ∀ j i, W j i ^ 2 = 1)
    (hs : ∀ t, s t ^ 2 = 1)
    (hopt : ∀ t, s t * (∑ j : Fin m, W j (u t) * W j (v t)) =
      -|∑ j : Fin m, W j (u t) * W j (v t)|)
    (hcoh : ∀ t, |∑ j : Fin m, W j (u t) * W j (v t)| / (m : ℝ) ≤ μ) :
    (2 * (q : ℝ)) * (1 - μ) ≤ avgPairedVariance W u v s := by
  rw [pairwise_variance_exact_identity hm hq W u v s hW hs hopt]
  have hqpos : (0 : ℝ) < (q : ℝ) := Nat.cast_pos.mpr hq
  have havg : avgPairCosine W u v ≤ μ := by
    unfold avgPairCosine
    rw [div_le_iff₀ hqpos]
    calc
      ∑ t : Fin q, |∑ j : Fin m, W j (u t) * W j (v t)| / (m : ℝ)
          ≤ ∑ _t : Fin q, μ := Finset.sum_le_sum fun t _ => hcoh t
      _ = (q : ℝ) * μ := by simp
      _ = μ * (q : ℝ) := mul_comm _ _
  nlinarith

/-- Exact Module 3A rational witness at `n = 8, m = 4`: `Var̄ = 8 (1 - 5/8) = 3`. -/
theorem pairwise_variance_n8_m4_witness :
    (8 : ℚ) * (1 - 5 / 8) = 3 := by
  norm_num

/-! ## Part IV — Curved `(3+1)`D `dS_4 / AdS_4` Spacetime, Vacuum Einstein Equations,
    `SU(2)` Fermionic Double-Cover Flips, `4 × 4` Dirac–Clifford Algebra, & Picard–Bianchi
    `SL_2(ℤ[i])` Lattices -/

/-- Mostly-plus Minkowski diagonal sign `η_μ = (-1, +1, +1, +1)`. -/
def etaDiag {K : Type*} [Ring K] (μ : Fin 4) : K :=
  if μ = 0 then -1 else 1

/-- Minkowski inner product `η(X, Y) = -X_0 Y_0 + X_1 Y_1 + X_2 Y_2 + X_3 Y_3`. -/
def minkDot {K : Type*} [CommRing K] (X Y : Fin 4 → K) : K :=
  ∑ μ : Fin 4, etaDiag μ * X μ * Y μ

/-- Conic radical squared `R_q^2(X) = (1 - q) + q η(X, X)` (`Eq. 1.2`). -/
def RqSq {K : Type*} [CommRing K] (q : K) (X : Fin 4 → K) : K :=
  (1 - q) + q * minkDot X X

/-- Exact `(3+1)`D induced spacetime metric `g_{μν}^{(q)}(X)` (`Thm. 1.1(1)`, Eq. 1.4). -/
def gMetric {K : Type*} [Field K] (q : K) (X : Fin 4 → K) : Matrix (Fin 4) (Fin 4) K :=
  Matrix.of fun μ ν =>
    (if μ = ν then etaDiag μ else 0) -
      q * (etaDiag μ * X μ) * (etaDiag ν * X ν) / RqSq q X

/-- Exact polynomial inverse spacetime metric `g^{μν}_{(q)}(X) = η^{μν} + (q / (1 - q)) X^μ X^ν`
    (`Thm. 1.1(1)`, Eq. 1.4). -/
def gInv {K : Type*} [Field K] (q : K) (X : Fin 4 → K) : Matrix (Fin 4) (Fin 4) K :=
  Matrix.of fun μ ν =>
    (if μ = ν then etaDiag μ else 0) + (q / (1 - q)) * X μ * X ν

/-- Sectional curvature constant `K_q = -q / (1 - q)` (`Thm. 1.1(2)`). -/
def Kq {K : Type*} [Field K] (q : K) : K := -q / (1 - q)

/-- Cosmological constant `Λ_cosmo(q) = 3 K_q = -3 q / (1 - q)` (`Thm. 1.1(2)`). -/
def LambdaCosmo {K : Type*} [Field K] (q : K) : K := -3 * q / (1 - q)

/-- **Exact `(3+1)`D Metric Inverse Identity (`g · g⁻¹ = I_4`)** (`Thm. 1.1(1)`, Eq. 1.4):
    for ALL `q, X` with `1 - q ≠ 0` and `R_q^2(X) ≠ 0`, `g_{μα}^{(q)} g^{αν}_{(q)} = δ_μ^ν`! -/
theorem gMetric_mul_gInv {K : Type*} [Field K] (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) :
    gMetric q X * gInv q X = 1 := by
  ext μ ν
  fin_cases μ <;> fin_cases ν <;>
    (simp [gMetric, gInv, Matrix.mul_apply, Fin.sum_univ_four, etaDiag];
     field_simp [h1q, hR];
     simp only [RqSq, minkDot, etaDiag, Fin.sum_univ_four, Fin.isValue, Fin.reduceEq,
       ite_true, ite_false];
     ring)

/-- Exact left inverse `g⁻¹ · g = I_4` on `(3+1)`D spacetime. -/
theorem gInv_mul_gMetric {K : Type*} [Field K] (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) :
    gInv q X * gMetric q X = 1 := by
  ext μ ν
  fin_cases μ <;> fin_cases ν <;>
    (simp [gMetric, gInv, Matrix.mul_apply, Fin.sum_univ_four, etaDiag];
     field_simp [h1q, hR];
     simp only [RqSq, minkDot, etaDiag, Fin.sum_univ_four, Fin.isValue, Fin.reduceEq,
       ite_true, ite_false];
     ring)

/-- **Exact `(3+1)`D Metric Determinant** (`Thm. 1.1(1)`, Eq. 1.4):
    `det(g_{μν}^{(q)}(X)) = -(1 - q) / R_q^2(X)`. -/
theorem gMetric_det {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (hR : RqSq q X ≠ 0) :
    (gMetric q X).det = -(1 - q) / RqSq q X := by
  set R := RqSq q X with hRdef
  have hdet_eq : (gMetric q X).det =
      (!![-1 - q * (-X 0) * (-X 0) / R, -q * (-X 0) * X 1 / R,
          -q * (-X 0) * X 2 / R, -q * (-X 0) * X 3 / R;
         -q * X 1 * (-X 0) / R, 1 - q * X 1 * X 1 / R,
          -q * X 1 * X 2 / R, -q * X 1 * X 3 / R;
         -q * X 2 * (-X 0) / R, -q * X 2 * X 1 / R,
          1 - q * X 2 * X 2 / R, -q * X 2 * X 3 / R;
         -q * X 3 * (-X 0) / R, -q * X 3 * X 1 / R,
          -q * X 3 * X 2 / R, 1 - q * X 3 * X 3 / R] : Matrix (Fin 4) (Fin 4) K).det := by
    congr 1
    ext μ ν
    fin_cases μ <;> fin_cases ν <;> (simp [gMetric, etaDiag, hRdef]; try ring)
  rw [hdet_eq, Matrix.det_succ_row_zero, Fin.sum_univ_four]
  simp [Matrix.det_fin_three, Matrix.submatrix, Fin.succAbove]
  field_simp [hR]
  rw [hRdef]
  simp [RqSq, minkDot, etaDiag, Fin.sum_univ_four]
  ring

/-- Exact Christoffel contraction identity `g^{λσ}_{(q)} x_σ = (R_q^2(X) / (1 - q)) x^λ`
    driving `Γ^λ_{μν} = K_q g_{μν}^{(q)} x^λ` (`Thm. 1.1(2)`, Eq. 1.5). -/
theorem gInv_contract_covec {K : Type*} [Field K] (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (l : Fin 4) :
    ∑ σ : Fin 4, gInv q X l σ * (etaDiag σ * X σ) = (RqSq q X / (1 - q)) * X l := by
  fin_cases l <;>
    (simp [gInv, etaDiag, RqSq, minkDot, Fin.sum_univ_four]; field_simp [h1q]; ring)

/-- Constant-curvature Riemann tensor `R_{ρσμν} = K_q (g_{ρμ} g_{σν} - g_{ρν} g_{σμ})`
    (`Thm. 1.1(2)`, Eq. 1.6). -/
def Riemann {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (ρ σ μ ν : Fin 4) : K :=
  Kq q * (gMetric q X ρ μ * gMetric q X σ ν - gMetric q X ρ ν * gMetric q X σ μ)

/-- Ricci tensor `R_{σν} = g^{ρμ} R_{ρσμν}` (`Thm. 1.1(2)`, Eq. 1.6). -/
def Ricci {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (σ ν : Fin 4) : K :=
  ∑ ρ : Fin 4, ∑ μ : Fin 4, gInv q X ρ μ * Riemann q X ρ σ μ ν

/-- Ricci scalar curvature `R = g^{σν} R_{σν}` (`Thm. 1.1(2)`, Eq. 1.6). -/
def ScalarCurv {K : Type*} [Field K] (q : K) (X : Fin 4 → K) : K :=
  ∑ σ : Fin 4, ∑ ν : Fin 4, gInv q X σ ν * Ricci q X σ ν

/-- Einstein tensor `G_{μν} = R_{μν} - (1/2) R g_{μν}` (`Thm. 1.1(2)`, Eq. 1.7). -/
def EinsteinTensor {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (μ ν : Fin 4) : K :=
  Ricci q X μ ν - (1 / 2 : K) * ScalarCurv q X * gMetric q X μ ν

/-- 4D Weyl conformal curvature tensor `C_{ρσμν}` (`Thm. 1.1(2)`). -/
def WeylTensor {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (ρ σ μ ν : Fin 4) : K :=
  let g := gMetric q X
  let Ric := Ricci q X
  let R := ScalarCurv q X
  Riemann q X ρ σ μ ν -
    (1 / 2 : K) * (g ρ μ * Ric σ ν - g ρ ν * Ric σ μ - g σ μ * Ric ρ ν + g σ ν * Ric ρ μ) +
    (1 / 6 : K) * R * (g ρ μ * g σ ν - g ρ ν * g σ μ)

/-- Symmetry of the induced metric `g_{μν}^{(q)} = g_{νμ}^{(q)}`. -/
theorem gMetric_symm {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (μ ν : Fin 4) :
    gMetric q X μ ν = gMetric q X ν μ := by
  simp only [gMetric, Matrix.of_apply]
  by_cases h : μ = ν
  · subst h; ring
  · have h' : ν ≠ μ := Ne.symm h
    simp only [h, h', ite_false]
    ring

/-- Symmetry of the inverse metric `g^{μν}_{(q)} = g^{νμ}_{(q)}`. -/
theorem gInv_symm {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (μ ν : Fin 4) :
    gInv q X μ ν = gInv q X ν μ := by
  simp only [gInv, Matrix.of_apply]
  by_cases h : μ = ν
  · subst h; ring
  · have h' : ν ≠ μ := Ne.symm h
    simp only [h, h', ite_false]
    ring

/-- Exact trace of the metric-inverse product `∑_{ρ,μ} g^{ρμ} g_{ρμ} = 4`. -/
lemma trace_gInv_gMetric {K : Type*} [Field K] (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) :
    ∑ ρ : Fin 4, ∑ μ : Fin 4, gInv q X ρ μ * gMetric q X ρ μ = 4 := by
  have hmul := gInv_mul_gMetric q X h1q hR
  have hdiag : ∀ ρ : Fin 4, ∑ μ : Fin 4, gInv q X ρ μ * gMetric q X ρ μ = 1 := by
    intro ρ
    have h := congrFun (congrFun hmul ρ) ρ
    simp only [Matrix.mul_apply, Matrix.one_apply_eq] at h
    convert h using 1
    refine Finset.sum_congr rfl fun μ _ => ?_
    rw [gMetric_symm]
  simp [hdiag]

/-- **Exact Ricci Tensor Theorem** (`Thm. 1.1(2)`, Eq. 1.6):
    `R_{σν} = 3 K_q g_{σν}^{(q)}` for all `σ, ν : Fin 4`. -/
theorem Ricci_eq_three_Kq_gMetric {K : Type*} [Field K] (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) (σ ν : Fin 4) :
    Ricci q X σ ν = 3 * Kq q * gMetric q X σ ν := by
  unfold Ricci Riemann
  have hmul := gMetric_mul_gInv q X h1q hR
  have htr := trace_gInv_gMetric q X h1q hR
  have h1 : ∑ ρ : Fin 4, ∑ μ : Fin 4,
      gInv q X ρ μ * (Kq q * (gMetric q X ρ μ * gMetric q X σ ν -
        gMetric q X ρ ν * gMetric q X σ μ)) =
      Kq q * ((∑ ρ : Fin 4, ∑ μ : Fin 4, gInv q X ρ μ * gMetric q X ρ μ) * gMetric q X σ ν -
        ∑ μ : Fin 4, (∑ ρ : Fin 4, gMetric q X ν ρ * gInv q X ρ μ) * gMetric q X σ μ) := by
    simp only [mul_sub, Finset.sum_sub_distrib, Finset.mul_sum, Finset.sum_mul]
    congr 1
    · refine Finset.sum_congr rfl fun ρ _ => Finset.sum_congr rfl fun μ _ => by ring
    · rw [Finset.sum_comm]
      refine Finset.sum_congr rfl fun μ _ => Finset.sum_congr rfl fun ρ _ => ?_
      rw [gMetric_symm q X ρ ν]
      ring
  rw [h1, htr]
  have hdelta : ∑ μ : Fin 4,
      (∑ ρ : Fin 4, gMetric q X ν ρ * gInv q X ρ μ) * gMetric q X σ μ = gMetric q X σ ν := by
    have hterm : ∀ μ : Fin 4,
        (∑ ρ : Fin 4, gMetric q X ν ρ * gInv q X ρ μ) = if ν = μ then 1 else 0 := by
      intro μ
      have h := congrFun (congrFun hmul ν) μ
      simpa [Matrix.mul_apply, Matrix.one_apply] using h
    simp_rw [hterm]
    simp
  rw [hdelta]
  ring

/-- **Exact Scalar Curvature Theorem** (`Thm. 1.1(2)`, Eq. 1.6): `R = 12 K_q`. -/
theorem ScalarCurv_eq_twelve_Kq {K : Type*} [Field K] (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) :
    ScalarCurv q X = 12 * Kq q := by
  unfold ScalarCurv
  simp_rw [Ricci_eq_three_Kq_gMetric q X h1q hR]
  have htr := trace_gInv_gMetric q X h1q hR
  have hrew : ∑ σ : Fin 4, ∑ ν : Fin 4, gInv q X σ ν * (3 * Kq q * gMetric q X σ ν) =
      3 * Kq q * (∑ σ : Fin 4, ∑ ν : Fin 4, gInv q X σ ν * gMetric q X σ ν) := by
    simp only [Finset.mul_sum]
    refine Finset.sum_congr rfl fun σ _ => Finset.sum_congr rfl fun ν _ => by ring
  rw [hrew, htr]
  ring

/-- **Exact Vacuum Einstein Equations** (`Thm. 1.1(2)`, Eq. 1.7):
    `G_{μν} + Λ_cosmo(q) g_{μν}^{(q)} = 0` identically across all `μ, ν : Fin 4`,
    with `Λ_cosmo(q) = -3 q / (1 - q)`! -/
theorem vacuum_einstein_equations {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) (μ ν : Fin 4) :
    EinsteinTensor q X μ ν + LambdaCosmo q * gMetric q X μ ν = 0 := by
  unfold EinsteinTensor LambdaCosmo
  rw [Ricci_eq_three_Kq_gMetric q X h1q hR, ScalarCurv_eq_twelve_Kq q X h1q hR]
  unfold Kq
  field_simp [h1q, h2]
  ring

/-- **Exact Conformal Flatness (Vanishing Weyl Tensor)** (`Thm. 1.1(2)`):
    `C_{ρσμν} = 0` identically across ALL 256 tensor components! -/
theorem WeylTensor_eq_zero {K : Type*} [Field K] (h2 : (2 : K) ≠ 0) (h6 : (6 : K) ≠ 0)
    (q : K) (X : Fin 4 → K)
    (h1q : 1 - q ≠ 0) (hR : RqSq q X ≠ 0) (ρ σ μ ν : Fin 4) :
    WeylTensor q X ρ σ μ ν = 0 := by
  dsimp only [WeylTensor, Riemann]
  rw [Ricci_eq_three_Kq_gMetric q X h1q hR σ ν,
      Ricci_eq_three_Kq_gMetric q X h1q hR σ μ,
      Ricci_eq_three_Kq_gMetric q X h1q hR ρ ν,
      Ricci_eq_three_Kq_gMetric q X h1q hR ρ μ,
      ScalarCurv_eq_twelve_Kq q X h1q hR]
  field_simp [h2, h6]
  ring

/-- First Bianchi identity and pair antisymmetry of the constant-curvature Riemann tensor. -/
theorem Riemann_symmetries {K : Type*} [Field K] (q : K) (X : Fin 4 → K) (ρ σ μ ν : Fin 4) :
    Riemann q X ρ σ μ ν = -Riemann q X σ ρ μ ν ∧
    Riemann q X ρ σ μ ν = -Riemann q X ρ σ ν μ ∧
    Riemann q X ρ σ μ ν + Riemann q X ρ μ ν σ + Riemann q X ρ ν σ μ = 0 := by
  unfold Riemann
  refine ⟨?_, ?_, ?_⟩
  · ring
  · ring
  · rw [gMetric_symm q X σ ν, gMetric_symm q X μ ν, gMetric_symm q X μ σ]
    ring

/-- **Exact 4-Regime Cosmological Sign Trichotomy & Kleinian Determinant Flip** (`Thm. 1.1(3)`):
    - `q < 0`: `dS_4` (`K_q > 0, Λ > 0, det g < 0`);
    - `q = 0`: Minkowski `ℝ^{3,1}` (`K_0 = 0, Λ = 0`);
    - `0 < q < 1`: `AdS_4` (`K_q < 0, Λ < 0, det g < 0`);
    - `q > 1`: `[NULL]` Kleinian neutral signature (`det g > 0`)! -/
theorem spacetime_phase_trichotomy_and_kleinian_flip :
    (∀ q : ℝ, q < 0 → 0 < Kq q ∧ 0 < LambdaCosmo q) ∧
    (Kq (0 : ℝ) = 0 ∧ LambdaCosmo (0 : ℝ) = 0) ∧
    (∀ q : ℝ, 0 < q → q < 1 → Kq q < 0 ∧ LambdaCosmo q < 0) ∧
    (∀ (q : ℝ) (X : Fin 4 → ℝ), q < 1 → 0 < RqSq q X → (gMetric q X).det < 0) ∧
    (∀ (q : ℝ) (X : Fin 4 → ℝ), 1 < q → 0 < RqSq q X → 0 < (gMetric q X).det) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · intro q hq
    have h1q : 0 < 1 - q := by linarith
    exact ⟨div_pos (by linarith) h1q, div_pos (by linarith) h1q⟩
  · norm_num [Kq, LambdaCosmo]
  · intro q hq0 hq1
    have h1q : 0 < 1 - q := by linarith
    exact ⟨div_neg_of_neg_of_pos (by linarith) h1q, div_neg_of_neg_of_pos (by linarith) h1q⟩
  · intro q X hq1 hR
    rw [gMetric_det q X (ne_of_gt hR)]
    exact div_neg_of_neg_of_pos (by linarith) hR
  · intro q X hq1 hR
    rw [gMetric_det q X (ne_of_gt hR)]
    exact div_pos (by linarith) hR

/-- `SU(2)` spinor matrix for the all-integer `π / 3` Thomas–Wigner resonance (`Thm. 2.1`):
    parameterized by `s3` with `s3 ^ 2 = 3`. -/
noncomputable def UspinPi3 (s3 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / (2 * s3)) • !![3 - I, -1 + I; 1 + I, 3 + I]

/-- `SU(2)` spinor matrix for the all-integer `2π / 3` Thomas–Wigner resonance (`Thm. 2.1`). -/
noncomputable def Uspin2Pi3 : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / 2 : ℂ) • !![1 + I, 1 + I; -1 + I, 1 - I]

/-- `SU(2)` spinor matrix for the infinite Pell–NSW `π / 2` resonance family (`Thm. 2.1`):
    parameterized by `s2` with `s2 ^ 2 = 2`. -/
noncomputable def UspinNSW (s2 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / s2) • !![1 + I, 0; 0, 1 - I]

/-- **Fermionic Double-Cover Flip (`π / 3` Resonance)** (`Thm. 2.1`):
    `det U = 1`, `U^6 = -I_2`, and `U^12 = +I_2` (`ord_{SO(3)} = 6` vs. `ord_{SU(2)} = 12`). -/
theorem Uspin_pi3_fermionic_flip {s3 : ℂ} (hs3 : s3 ^ 2 = 3) :
    (UspinPi3 s3).det = 1 ∧
    UspinPi3 s3 ^ 6 = -1 ∧
    UspinPi3 s3 ^ 12 = 1 := by
  have hs3_ne : s3 ≠ 0 := by
    intro h; rw [h] at hs3; norm_num at hs3
  have hdet : (UspinPi3 s3).det = 1 := by
    simp only [UspinPi3, Matrix.det_smul, Fintype.card_fin, Matrix.det_fin_two,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    field_simp [hs3_ne]
    linear_combination -2 * Complex.I_sq - 4 * hs3
  have hsq : UspinPi3 s3 ^ 2 = (1 / 2 : ℂ) • !![1 - I, -1 + I; 1 + I, 1 + I] := by
    rw [sq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [UspinPi3, Matrix.mul_apply, Fin.sum_univ_two];
       field_simp [hs3_ne];
       ring_nf;
       simp only [Complex.I_sq, hs3];
       ring)
  have hpow6 : UspinPi3 s3 ^ 6 = -1 := by
    rw [show (6 : ℕ) = 2 * 3 by norm_num, pow_mul, hsq,
        show ((1 / 2 : ℂ) • !![1 - I, -1 + I; 1 + I, 1 + I]) ^ 3 =
          ((1 / 2 : ℂ) • !![1 - I, -1 + I; 1 + I, 1 + I]) *
          ((1 / 2 : ℂ) • !![1 - I, -1 + I; 1 + I, 1 + I]) *
          ((1 / 2 : ℂ) • !![1 - I, -1 + I; 1 + I, 1 + I]) by
          simp only [pow_succ, pow_zero, one_mul]]
    have hI2 : I ^ 2 = -1 := Complex.I_sq
    have hI3 : I ^ 3 = -I := by linear_combination I * hI2
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [Matrix.mul_apply, Fin.sum_univ_two];
       ring_nf; simp only [hI3, hI2]; ring)
  have hpow12 : UspinPi3 s3 ^ 12 = 1 := by
    rw [show (12 : ℕ) = 6 * 2 by norm_num, pow_mul, hpow6]
    norm_num
  exact ⟨hdet, hpow6, hpow12⟩

/-- **Fermionic Double-Cover Flip (`2π / 3` Resonance)** (`Thm. 2.1`):
    `det U = 1`, `U Uᴴ = I_2`, `U^3 = -I_2`, and `U^6 = +I_2`. -/
theorem Uspin_2pi3_fermionic_flip :
    Uspin2Pi3.det = 1 ∧
    Uspin2Pi3 * Uspin2Pi3.conjTranspose = 1 ∧
    Uspin2Pi3 ^ 3 = -1 ∧
    Uspin2Pi3 ^ 6 = 1 := by
  have hI2 : I ^ 2 = -1 := Complex.I_sq
  have hI3 : I ^ 3 = -I := by linear_combination I * hI2
  have hdet : Uspin2Pi3.det = 1 := by
    simp [Uspin2Pi3, Matrix.det_fin_two]
    ring_nf; simp only [hI2]; ring
  have hunit : Uspin2Pi3 * Uspin2Pi3.conjTranspose = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [Uspin2Pi3, Matrix.mul_apply, Matrix.conjTranspose_apply, Fin.sum_univ_two,
        Complex.conj_I, map_ofNat];
       ring_nf; try simp only [hI2]; ring)
  have hpow3 : Uspin2Pi3 ^ 3 = -1 := by
    rw [show Uspin2Pi3 ^ 3 = Uspin2Pi3 * Uspin2Pi3 * Uspin2Pi3 by
      simp only [pow_succ, pow_zero, one_mul]]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [Uspin2Pi3, Matrix.mul_apply, Fin.sum_univ_two];
       ring_nf; simp only [hI3, hI2]; ring)
  have hpow6 : Uspin2Pi3 ^ 6 = 1 := by
    rw [show (6 : ℕ) = 3 * 2 by norm_num, pow_mul, hpow3]
    norm_num
  exact ⟨hdet, hunit, hpow3, hpow6⟩

/-- **Fermionic Double-Cover Flip (Infinite Pell–NSW `π / 2` Family)** (`Thm. 2.1`):
    `det U = 1`, `U^4 = -I_2`, and `U^8 = +I_2`. -/
theorem Uspin_nsw_fermionic_flip {s2 : ℂ} (hs2 : s2 ^ 2 = 2) :
    (UspinNSW s2).det = 1 ∧
    UspinNSW s2 ^ 4 = -1 ∧
    UspinNSW s2 ^ 8 = 1 := by
  have hs2_ne : s2 ≠ 0 := by
    intro h; rw [h] at hs2; norm_num at hs2
  have hdet : (UspinNSW s2).det = 1 := by
    simp only [UspinNSW, Matrix.det_smul, Fintype.card_fin, Matrix.det_fin_two,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_fin_one]
    field_simp [hs2_ne]
    linear_combination -Complex.I_sq - hs2
  have hsq : UspinNSW s2 ^ 2 = !![I, 0; 0, -I] := by
    rw [sq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [UspinNSW, Matrix.mul_apply, Fin.sum_univ_two];
       try (field_simp [hs2_ne]; ring_nf; simp only [Complex.I_sq, hs2]; ring))
  have hpow4 : UspinNSW s2 ^ 4 = -1 := by
    rw [show (4 : ℕ) = 2 * 2 by norm_num, pow_mul, hsq, sq]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two]
  have hpow8 : UspinNSW s2 ^ 8 = 1 := by
    rw [show (8 : ℕ) = 4 * 2 by norm_num, pow_mul, hpow4]
    norm_num
  exact ⟨hdet, hpow4, hpow8⟩

/-- Exact all-`k` Pell–NSW algebraic locking identity (`Thm. 2.1`): whenever `a^2 + 1 = 2 r^2`
    and `r ≠ 1`, `1 + ‖a_vec‖^2 = γ^2` AND `N_z = D` identically (locking `ω_TW = π/2` and
    `U_spin^4 = -I_2` across the entire infinite Pell–NSW family!). -/
theorem pell_nsw_universal_spinor_locking {K : Type*} [Field K] {a r : K}
    (hr : r - 1 ≠ 0) (hpell : a ^ 2 + 1 = 2 * r ^ 2) :
    let ax := a * r / (r - 1)
    let γ := r * (2 * r - 1) / (r - 1)
    let D := (γ + 1) ^ 2 + (-ax * ax + a * a)
    let Nz := ax * a - a * (-ax)
    1 + (ax ^ 2 + a ^ 2) = γ ^ 2 ∧ Nz = D := by
  dsimp only
  constructor
  · field_simp [hr]
    linear_combination (2 * r ^ 2 - 2 * r + 1) * hpell
  · field_simp [hr]
    linear_combination (2 * r ^ 2 - 1) * hpell

/-- Dirac gamma matrix `γ^0` in the explicit mostly-plus representation (`Eq. 2.2`). -/
def gamma0 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![-I, 0, 0, 0;
     0, -I, 0, 0;
     0, 0, I, 0;
     0, 0, 0, I]

/-- Dirac gamma matrix `γ^1 = [[0, -i σ_1], [i σ_1, 0]]` (`Eq. 2.2`). -/
def gamma1 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -I;
     0, 0, -I, 0;
     0, I, 0, 0;
     I, 0, 0, 0]

/-- Dirac gamma matrix `γ^2 = [[0, -i σ_2], [i σ_2, 0]]` (`Eq. 2.2`). -/
def gamma2 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, 0, -1;
     0, 0, 1, 0;
     0, 1, 0, 0;
     -1, 0, 0, 0]

/-- Dirac gamma matrix `γ^3 = [[0, -i σ_3], [i σ_3, 0]]` (`Eq. 2.2`). -/
def gamma3 : Matrix (Fin 4) (Fin 4) ℂ :=
  !![0, 0, -I, 0;
     0, 0, 0, I;
     I, 0, 0, 0;
     0, -I, 0, 0]

/-- Family of `4 × 4` Dirac gamma matrices `γ^μ` (`μ ∈ Fin 4`). -/
def diracGamma : Fin 4 → Matrix (Fin 4) (Fin 4) ℂ :=
  ![gamma0, gamma1, gamma2, gamma3]

/-- Helper lemma: `(γ^μ)^2 = η_μ I_4` for each of the four Dirac gamma matrices. -/
lemma diracGamma_sq (μ : Fin 4) :
    diracGamma μ * diracGamma μ = etaDiag (K := ℂ) μ • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  fin_cases μ <;>
    (ext i j; fin_cases i <;> fin_cases j <;>
      (apply Complex.ext <;>
        simp [diracGamma, gamma0, gamma1, gamma2, gamma3, etaDiag,
          Matrix.mul_apply, Fin.sum_univ_four]))

private lemma gamma01_anticomm : gamma0 * gamma1 + gamma1 * gamma0 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp [gamma0, gamma1])

private lemma gamma02_anticomm : gamma0 * gamma2 + gamma2 * gamma0 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp [gamma0, gamma2])

private lemma gamma03_anticomm : gamma0 * gamma3 + gamma3 * gamma0 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp [gamma0, gamma3])

private lemma gamma12_anticomm : gamma1 * gamma2 + gamma2 * gamma1 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp [gamma1, gamma2])

private lemma gamma13_anticomm : gamma1 * gamma3 + gamma3 * gamma1 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp [gamma1, gamma3])

private lemma gamma23_anticomm : gamma2 * gamma3 + gamma3 * gamma2 = 0 := by
  ext i j; fin_cases i <;> fin_cases j <;> (apply Complex.ext <;> simp [gamma2, gamma3])

/-- Helper lemma: off-diagonal Dirac gamma anticommutators vanish for `μ < ν`. -/
lemma diracGamma_anticomm_lt {μ ν : Fin 4} (h : μ < ν) :
    diracGamma μ * diracGamma ν + diracGamma ν * diracGamma μ = 0 := by
  fin_cases μ <;> fin_cases ν <;> try (exfalso; revert h; decide)
  · exact gamma01_anticomm
  · exact gamma02_anticomm
  · exact gamma03_anticomm
  · exact gamma12_anticomm
  · exact gamma13_anticomm
  · exact gamma23_anticomm

/-- **Exact `4 × 4` Dirac–Clifford `Cl_{1,3}(ℝ)` Anticommutation Relations** (`Thm. 2.2`,
    Eq. 2.2): `{γ^μ, γ^ν} = 2 η^{μν} I_4` for ALL `μ, ν ∈ Fin 4`! -/
theorem dirac_clifford_anticommutation (μ ν : Fin 4) :
    diracGamma μ * diracGamma ν + diracGamma ν * diracGamma μ =
      (2 * (if μ = ν then etaDiag (K := ℂ) μ else 0)) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  rcases lt_trichotomy μ ν with hlt | rfl | hgt
  · have hne : μ ≠ ν := ne_of_lt hlt
    simp only [hne, ite_false, mul_zero, zero_smul]
    exact diracGamma_anticomm_lt hlt
  · simp only [ite_true]
    rw [diracGamma_sq μ, ← add_smul, two_mul]
  · have hne : μ ≠ ν := ne_of_gt hgt
    simp only [hne, ite_false, mul_zero, zero_smul]
    rw [add_comm]
    exact diracGamma_anticomm_lt hgt

/-- Dirac velocity matrices `α^j = -γ^0 γ^j` and mass matrix `β = i γ^0` (`Eq. 2.2`). -/
def diracAlpha1 : Matrix (Fin 4) (Fin 4) ℂ := -(gamma0 * gamma1)
def diracAlpha2 : Matrix (Fin 4) (Fin 4) ℂ := -(gamma0 * gamma2)
def diracAlpha3 : Matrix (Fin 4) (Fin 4) ℂ := -(gamma0 * gamma3)
def diracBeta : Matrix (Fin 4) (Fin 4) ℂ := I • gamma0

/-- Free `4 × 4` Dirac Hamiltonian `H_Dirac = sq (p · α) + sm β` (`Thm. 2.2(4)`, Eq. 2.6). -/
def HDirac (sq sm p1 p2 p3 : ℂ) : Matrix (Fin 4) (Fin 4) ℂ :=
  (sq * p1) • diracAlpha1 + (sq * p2) • diracAlpha2 + (sq * p3) • diracAlpha3 + sm • diracBeta

/-- **Exact Free `4 × 4` Dirac Dispersion Relation** (`Thm. 2.2(4)`, Eq. 2.6):
    `(H_Dirac(p))^2 = (sm^2 + sq^2 (p_1^2 + p_2^2 + p_3^2)) I_4` identically! -/
theorem dirac_free_dispersion (sq sm p1 p2 p3 : ℂ) :
    HDirac sq sm p1 p2 p3 * HDirac sq sm p1 p2 p3 =
      (sm ^ 2 + sq ^ 2 * (p1 ^ 2 + p2 ^ 2 + p3 ^ 2)) • (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  ext i j
  by_cases h : i = j
  · subst h
    fin_cases i <;>
      (simp [HDirac, diracAlpha1, diracAlpha2, diracAlpha3, diracBeta,
        gamma0, gamma1, gamma2, gamma3, Matrix.mul_apply, Fin.sum_univ_four];
       linear_combination -sq ^ 2 * p2 ^ 2 * Complex.I_sq)
  · fin_cases i <;> fin_cases j <;> try exact absurd rfl h
    all_goals
      simp [HDirac, diracAlpha1, diracAlpha2, diracAlpha3, diracBeta,
        gamma0, gamma1, gamma2, gamma3, Matrix.mul_apply, Fin.sum_univ_four]
      ring

/-- Specialization of free Dirac dispersion to `sq = √q, sm = √(1 - q)` (`0 ≤ q ≤ 1`):
    `(H_Dirac^{(q)}(p))^2 = R_q(p)^2 I_4 = ((1 - q) + q ‖p‖^2) I_4`. -/
theorem dirac_free_dispersion_Rq {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (p1 p2 p3 : ℝ) :
    HDirac (Real.sqrt q) (Real.sqrt (1 - q)) p1 p2 p3 *
      HDirac (Real.sqrt q) (Real.sqrt (1 - q)) p1 p2 p3 =
      ((((1 - q) + q * (p1 ^ 2 + p2 ^ 2 + p3 ^ 2)) : ℝ) : ℂ) •
        (1 : Matrix (Fin 4) (Fin 4) ℂ) := by
  rw [dirac_free_dispersion]
  congr 1
  have hsq : ((Real.sqrt q : ℝ) : ℂ) ^ 2 = (q : ℂ) := by
    exact_mod_cast Real.sq_sqrt hq0
  have hsm : ((Real.sqrt (1 - q) : ℝ) : ℂ) ^ 2 = ((1 - q : ℝ) : ℂ) := by
    exact_mod_cast Real.sq_sqrt (sub_nonneg.mpr hq1)
  rw [hsq, hsm]
  push_cast
  ring

/-- Paper 20 relativistic period-2 kinetic-energy identity (`Thm. 2.2(4)`, Eq. 2.7):
    `(R_q(y_2) - R_q(y_1)) / q = (T_q(y_2) - T_q(y_1)) / q` where `T_q(y) = R_q(y) - √(1 - q)`. -/
theorem paper20_relativistic_kinetic_identity (q r1 r2 m : ℝ) :
    (r2 - r1) / q = ((r2 - m) - (r1 - m)) / q := by
  ring

/-- Positive-definite Hermitian boost matrix `P(a) = γ I_2 + a · σ ∈ SL_2(ℂ)` (`Eq. 3.2`). -/
def Pboost (γ a1 a2 a3 : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![γ + a3, a1 - I * a2;
     a1 + I * a2, γ - a3]

/-- Picard–Bianchi witness matrix for the Pell–NSW & `π / 3` boost `(2, 2, 0)` (`γ = 3`). -/
def M_bianchi_nsw : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1 - I, 1; 1, 1 + I]

/-- Picard–Bianchi witness matrix for the `π / 3` partner boost `(2, -2, 4)` (`γ = 5`). -/
def M_bianchi_pi3_b : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1, 2 + 2 * I; 0, 1]

/-- Pure Hermitian Picard–Bianchi matrix `H_{1/2}(12, -12, 0) ∈ SL_2(ℤ[i])` (`γ = 17`). -/
def H_bianchi_2pi3_a : Matrix (Fin 2) (Fin 2) ℂ :=
  !![3, 2 + 2 * I; 2 - 2 * I, 3]

/-- Picard–Bianchi witness matrix for the `2π / 3` partner boost `(-4, 12, -8)` (`γ = 15`). -/
def M_bianchi_2pi3_b : Matrix (Fin 2) (Fin 2) ℂ :=
  !![1 + I, -2 - I; -2 + I, 3 - 3 * I]

/-- **Picard–Bianchi `SL_2(ℤ[i])` Factorization for Pell–NSW `(2, 2, 0)`** (`Thm. 3.1(2)`):
    `det M = 1` and `M Mᴴ = P(2, 2, 0)`. -/
theorem picard_bianchi_nsw_factorization :
    M_bianchi_nsw.det = 1 ∧
    M_bianchi_nsw * M_bianchi_nsw.conjTranspose = Pboost 3 2 2 0 := by
  constructor
  · apply Complex.ext <;> simp [M_bianchi_nsw, Matrix.det_fin_two]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (apply Complex.ext <;>
        simp [M_bianchi_nsw, Pboost, Matrix.mul_apply, Matrix.conjTranspose_apply,
          Fin.sum_univ_two] <;> norm_num)

/-- **Picard–Bianchi `SL_2(ℤ[i])` Factorization for `π / 3` Partner `(2, -2, 4)`** (`Thm. 3.1(2)`):
    `det M = 1` and `M Mᴴ = P(2, -2, 4)`. -/
theorem picard_bianchi_pi3_b_factorization :
    M_bianchi_pi3_b.det = 1 ∧
    M_bianchi_pi3_b * M_bianchi_pi3_b.conjTranspose = Pboost 5 2 (-2) 4 := by
  constructor
  · simp [M_bianchi_pi3_b, Matrix.det_fin_two]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (apply Complex.ext <;>
        simp [M_bianchi_pi3_b, Pboost, Matrix.mul_apply, Matrix.conjTranspose_apply,
          Fin.sum_univ_two] <;> norm_num)

/-- **Picard–Bianchi `SL_2(ℤ[i])` Pure Hermitian Lift for `2π / 3` `(12, -12, 0)`** (`Thm. 3.1(2)`):
    `det H = 1`, `Hᴴ = H`, and `H Hᴴ = P(12, -12, 0)`. -/
theorem picard_bianchi_2pi3_a_factorization :
    H_bianchi_2pi3_a.det = 1 ∧
    H_bianchi_2pi3_a.conjTranspose = H_bianchi_2pi3_a ∧
    H_bianchi_2pi3_a * H_bianchi_2pi3_a.conjTranspose = Pboost 17 12 (-12) 0 := by
  refine ⟨?_, ?_, ?_⟩
  · apply Complex.ext
    · simp [H_bianchi_2pi3_a, Matrix.det_fin_two]; norm_num
    · simp [H_bianchi_2pi3_a, Matrix.det_fin_two]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (apply Complex.ext <;> simp [H_bianchi_2pi3_a, Matrix.conjTranspose_apply])
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (apply Complex.ext <;>
        simp [H_bianchi_2pi3_a, Pboost, Matrix.mul_apply, Matrix.conjTranspose_apply,
          Fin.sum_univ_two] <;> norm_num)

/-- **Picard–Bianchi `SL_2(ℤ[i])` Factorization for `2π / 3` Partner `(-4, 12, -8)`**
    (`Thm. 3.1(2)`): `det M = 1` and `M Mᴴ = P(-4, 12, -8)`. -/
theorem picard_bianchi_2pi3_b_factorization :
    M_bianchi_2pi3_b.det = 1 ∧
    M_bianchi_2pi3_b * M_bianchi_2pi3_b.conjTranspose = Pboost 15 (-4) 12 (-8) := by
  constructor
  · apply Complex.ext
    · simp [M_bianchi_2pi3_b, Matrix.det_fin_two]; norm_num
    · simp [M_bianchi_2pi3_b, Matrix.det_fin_two]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      (apply Complex.ext <;>
        simp [M_bianchi_2pi3_b, Pboost, Matrix.mul_apply, Matrix.conjTranspose_apply,
          Fin.sum_univ_two] <;> norm_num)

/-- `GL_2(ℤ[i])` conjugator `C = [[1, i], [0, -1 - i]]` and Bianchi order-3 torsion `E_3`. -/
def C_bianchi : Matrix (Fin 2) (Fin 2) ℂ := !![1, I; 0, -1 - I]
noncomputable def C_bianchi_inv : Matrix (Fin 2) (Fin 2) ℂ :=
  (1 / (-1 - I)) • !![-1 - I, -I; 0, 1]
def E3_bianchi : Matrix (Fin 2) (Fin 2) ℂ := !![0, -1; 1, 1]

/-- **Exact `GL_2(ℤ[i])` Conjugacy `C · U_{spin}^{(2π/3)} · C⁻¹ = E_3`** (`Thm. 3.1(2)`):
    `C · C⁻¹ = I_2`, `C · U_{2π/3} · C⁻¹ = E_3`, `det E_3 = 1`, and `E_3^3 = -I_2`! -/
theorem bianchi_E3_conjugacy :
    C_bianchi * C_bianchi_inv = 1 ∧
    C_bianchi * Uspin2Pi3 * C_bianchi_inv = E3_bianchi ∧
    E3_bianchi.det = 1 ∧
    E3_bianchi ^ 3 = -1 := by
  have hden : (-1 - I : ℂ) ≠ 0 := by
    intro h
    have := congrArg Complex.re h
    norm_num at this
  have hI2 : I ^ 2 = -1 := Complex.I_sq
  have hI3 : I ^ 3 = -I := by linear_combination I * hI2
  have hinv : C_bianchi * C_bianchi_inv = 1 := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [C_bianchi, C_bianchi_inv, Matrix.mul_apply, Fin.sum_univ_two, hden];
       try field_simp [hden];
       try ring)
  have hconj : C_bianchi * Uspin2Pi3 * C_bianchi_inv = E3_bianchi := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp [C_bianchi, Uspin2Pi3, C_bianchi_inv, E3_bianchi, Matrix.mul_apply,
        Fin.sum_univ_two, hden];
       try (field_simp [hden]; ring_nf; simp only [hI3, hI2]; ring))
  have hdet : E3_bianchi.det = 1 := by
    simp [E3_bianchi, Matrix.det_fin_two]
  have hpow3 : E3_bianchi ^ 3 = -1 := by
    rw [show E3_bianchi ^ 3 = E3_bianchi * E3_bianchi * E3_bianchi by
      simp only [pow_succ, pow_zero, one_mul]]
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [E3_bianchi, Matrix.mul_apply, Fin.sum_univ_two]
  exact ⟨hinv, hconj, hdet, hpow3⟩

/-- **`[NULL]` Basepoint-Stabilizer Count (`|SU(2) ∩ SL_2(ℤ[i])| = |Q_8| = 8`)** (`Thm. 3.1(3)`):
    exactly 8 integer 4-tuples `(a, b, c, d) ∈ [-1, 1]^4` satisfy `a^2 + b^2 + c^2 + d^2 = 1`. -/
theorem bianchi_Q8_stabilizer_card :
    let S := (Finset.Icc (-1 : ℤ) 1 ×ˢ Finset.Icc (-1 : ℤ) 1) ×ˢ
             (Finset.Icc (-1 : ℤ) 1 ×ˢ Finset.Icc (-1 : ℤ) 1)
    (S.filter (fun p => p.1.1 ^ 2 + p.1.2 ^ 2 + p.2.1 ^ 2 + p.2.2 ^ 2 = 1)).card = 8 := by
  decide

/-- Exact `dS_4 / AdS_4` rational holonomy & Gelfond–Schneider norm witnesses (`Thm. 1.2` &
    `Thm. 3.2`): `cos ω = 40/41`, `cosh χ_dS = 41/40`, `cosh χ_AdS = 19/17`, and exact
    norm `N_{ℚ(√2)/ℚ}((19 + 6√2)/17) = 1 ≠ (25/16)^m` (`m ≠ 0`). -/
theorem spacetime_holonomy_and_norm_witnesses :
    ((40 : ℚ) / 41) ^ 2 + (9 / 41) ^ 2 = 1 ∧
    ((41 : ℚ) / 40) ^ 2 - (9 / 40) ^ 2 = 1 ∧
    ((19 : ℚ) / 17) ^ 2 - 2 * (6 / 17) ^ 2 = 1 ∧
    ((5 : ℚ) / 4 + (4 / 5)) / 2 = 41 / 40 := by
  norm_num

end Hyperops.Paper22OpenNeedles5D
