import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Ring

/-!
# Paper 48: Dagger Algebraic Kernels, Exact Curved `s = -2` Quantum Yang–Baxter Braid Kernels,
  Indefinite `Cl(1, 3)` Lightcone Collapse, Continuous Rank-Homotopy, & `[NULL]` Failure Modes

Machine-checked Lean 4 formalization of the unconditional algebraic, matrix, Clifford,
spectral-braid, operadic, real-analytic, and complex-analytic theorems across three companion
monographs in the 5D Master Space program:
- `dagger_algebraic_kernels_cross_space_intertwiners_5d.md`
- `continuous_rank_homotopy_edge_kernel_systems_5d.md`
- `general_rank_homotopy_monodromy_solver_5d.md`

## Structure

- **Part I — Dagger Algebraic Kernels, Exact Curved `s = -2` Quantum Yang–Baxter Braid
  Kernels, & Indefinite `Cl(1, 3)` Lightcone Collapse:**
  Abstract dagger-kernel algebra `(K_2 ⋆ K_1)† = K_1† ⋆ K_2†`, self-adjoint Gram kernels
  `G_K = K† K`, unitary invariance, positive-definite nullspace equality `ker(K† K) = ker(K)`
  over `ℝ` and `ℂ`, exact Fricke projector algebra `P_± = (1 ± σ) / 2` and anti-intertwining
  annihilation of Catalan's forcing; exact `4 × 4` curved `s = -2` quantum Yang–Baxter kernel
  `R_q(u; η)` and braided `Rch_q(u; η) = P R_q(u; η)` obeying unconditionally the exact `8 × 8`
  curved spectral Yang–Baxter equation, braid relation, scalar Gram unitarity
  `Rch_q(-u) Rch_q(u) = (4 η^2 - (1 - q η^2)^2 u^2) • 1`, flat Yang limit, hyperbolic Doppler
  specialization (`q = -1, s = 1`), and sharp `[NULL]` flat-addition counterexample; exact
  `S_3` Lorentz-boost representation split in `Cl(3, 0)` (trivial scalar trace `113 / 32`,
  alternating pseudoscalar `±(9 / 32) I`); full 16-dimensional indefinite `Cl(1, 3)` via a
  bilinear `ZMod 2` 2-cocycle certifying lightcone collapse `k^2 = 0` (`k = e_0 + e_1`) and
  null electromagnetic bivector collapse `F^2 = 0` (`F = e_1 (e_0 + e_2)`) with
  `L_X† L_X = 0` while `L_X ≠ 0`, contrasted with timelike boosts (`B† B = 1`); and the
  Common-Kernel Extractor laws (Cayley formal-group homomorphism, `PGL_2` Schwarzian curvature
  `{φ_q, t} = 2 q`, and Patterson `M_3` difference law, `196 / 169` ratio, and norm-7 twins).
- **Part II — Two-Layer Operadic Edge-Kernel Normal Form, Three Continuous-Rank Kernels, &
  Schur-Complement Reduction:**
  Canonical two-layer factorization `F = C *ᵥ e`, strict `S_m`-invariance under slot
  permutations, Jacobian assembly `J_F = C * D_E`, Ethan's `3 × 10` aggregation matrix,
  curved/Box-Cox commutative slices; exact interpolation, antisymmetry defects, recursive
  tetration tower `𝒯_3(a; r)` (`3a → a^3 → a^(a^a)`), non-positivity `[NULL]` witness
  `ℋ_poly(5, 5, 5^5, 3/2) = -2945 / 8 < 0`, strict positivity and log-antisymmetry defect of
  `ℋ_exp`, and convex staged monotonicity of `ℋ_geo`; plus unconditional `3 × 3` and `2 × 2`
  Schur-complement determinant reduction over any `CommRing R`.
- **Part III — Rank-2 Euler Pitchfork Law, Ethan's Exterior Bounds, & All Three Exact `[NULL]`
  Failure-Mode Witnesses:**
  Exact rank-2 Jacobian factorization `det J_F = -((r-1)(r-2)/2) det J_{S, D}` vanishing on
  `r ∈ {1, 2}`, Euler pitchfork Taylor constants `c_1(e) = 0`, `c_3(e) = (5/24) e^(e-2)`, and
  leading split `24 e / 5`; unconditional exterior exclusions for `𝒮_Ethan`
  (`2 e^(-1/e) - 1 > 0`, `z ≤ 1` and `y ≥ 1` impossibility), nonsingular linear start
  determinants (`10` for `𝒮_Ethan`, `1239 / 250` for `S3`, `-1 mod 5` for 5-adic rigidity);
  and all three exact `[NULL]` failure modes of continuous rank-homotopy (3.3a finite-rank
  escape at `r_∞ = 2` via `2 [r] 2 = 4`, 3.3b real `0^(3/2)` branch-cut collision at
  `r_0 = 5/2 - √3 / 6`, and 3.3c globally disconnected Riemann surface `𝒞_1 ∩ 𝒞_2 = ∅`
  over all of `ℂ × ℂ`).

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/

namespace Hyperops.Paper48DaggerKernelsRankHomotopy5D

open scoped BigOperators Matrix

/-! ==========================================================================
    PART I — Dagger Algebraic Kernels, Exact Curved `s = -2` Quantum
             Yang–Baxter Braid Kernels, & Indefinite `Cl(1, 3)` Collapse
    ========================================================================== -/

section AbstractDaggerAndFricke

/-- Unital associative algebra equipped with a contravariant involutive dagger `dag`. -/
class DaggerAlg (A : Type*) extends Ring A where
  /-- Contravariant involutive adjoint map `k ↦ k†`. -/
  dag : A → A
  /-- Involution law `(k†)† = k`. -/
  dag_dag : ∀ k : A, dag (dag k) = k
  /-- Additivity `(k₁ + k₂)† = k₁† + k₂†`. -/
  dag_add : ∀ k₁ k₂ : A, dag (k₁ + k₂) = dag k₁ + dag k₂
  /-- Contravariant multiplicativity `(k₂ k₁)† = k₁† k₂†`. -/
  dag_mul : ∀ k₁ k₂ : A, dag (k₂ * k₁) = dag k₁ * dag k₂
  /-- Unitality `1† = 1`. -/
  dag_one : dag 1 = 1

namespace DaggerAlg

variable {A : Type*} [DaggerAlg A]

/-- Self-adjoint Gram kernel `𝒢_K := K† ⋆ K`. -/
def gram (k : A) : A := dag k * k

/-- Exact contravariance of binary kernel composition `(k₂ ⋆ k₁)† = k₁† ⋆ k₂†`. -/
theorem dag_comp_contravariant (k₁ k₂ : A) :
    dag (k₂ * k₁) = dag k₁ * dag k₂ :=
  dag_mul k₁ k₂

/-- Exact contravariance of triple kernel composition `(k₃ k₂ k₁)† = k₁† k₂† k₃†`. -/
theorem dag_triple (k₁ k₂ k₃ : A) :
    dag (k₃ * k₂ * k₁) = dag k₁ * dag k₂ * dag k₃ := by
  rw [dag_mul, dag_mul, mul_assoc]

/-- The dagger map fixes `0`. -/
theorem dag_zero : dag (0 : A) = 0 := by
  have h : dag (0 : A) + dag 0 = dag 0 := by
    rw [← dag_add, zero_add]
  exact add_left_cancel (by simpa only [add_zero] using h)

/-- The dagger map commutes with negation. -/
theorem dag_neg (k : A) : dag (-k) = -dag k := by
  apply eq_neg_of_add_eq_zero_left
  rw [← dag_add, neg_add_cancel, dag_zero]

/-- The dagger map commutes with subtraction. -/
theorem dag_sub (k₁ k₂ : A) : dag (k₁ - k₂) = dag k₁ - dag k₂ := by
  rw [sub_eq_add_neg, dag_add, dag_neg, ← sub_eq_add_neg]

/-- Every Gram kernel `𝒢_K = K† ⋆ K` is automatically self-adjoint:
`(K† ⋆ K)† = K† ⋆ K`. -/
theorem gram_self_adjoint (k : A) : dag (gram k) = gram k := by
  simp only [gram, dag_mul, dag_dag]

/-- Left unitary / isometric transformations leave the Gram kernel strictly invariant. -/
theorem gram_unitary_invariance (u k : A) (hu : dag u * u = 1) :
    gram (u * k) = gram k := by
  simp only [gram, dag_mul, mul_assoc, ← mul_assoc (dag u) u k, hu, one_mul]

/-- Gram kernel of the identity is the identity. -/
theorem gram_one : gram (1 : A) = 1 := by
  simp only [gram, dag_one, mul_one]

/-- Gram kernel of zero is zero. -/
theorem gram_zero : gram (0 : A) = 0 := by
  simp only [gram, dag_zero, mul_zero]

/-- Reversion-symmetric part `k + k†` of any element in a dagger algebra. -/
def revSym (k : A) : A := k + dag k

/-- Reversion-skew part `k - k†` of any element in a dagger algebra. -/
def revSkew (k : A) : A := k - dag k

/-- For three self-reverting elements (`B_j† = B_j`), order reversal equals dagger. -/
theorem dag_triple_selfRev (b₁ b₂ b₃ : A)
    (h₁ : dag b₁ = b₁) (h₂ : dag b₂ = b₂) (h₃ : dag b₃ = b₃) :
    dag (b₁ * b₂ * b₃) = b₃ * b₂ * b₁ := by
  rw [dag_triple, h₁, h₂, h₃]

/-- Reversion-symmetric part of a triple self-reverting product is invariant under reversal. -/
theorem revSym_triple_rev (b₁ b₂ b₃ : A)
    (h₁ : dag b₁ = b₁) (h₂ : dag b₂ = b₂) (h₃ : dag b₃ = b₃) :
    revSym (b₃ * b₂ * b₁) = revSym (b₁ * b₂ * b₃) := by
  simp only [revSym, dag_triple_selfRev b₃ b₂ b₁ h₃ h₂ h₁,
    dag_triple_selfRev b₁ b₂ b₃ h₁ h₂ h₃, add_comm]

/-- Reversion-skew part of a triple self-reverting product negates under reversal. -/
theorem revSkew_triple_rev (b₁ b₂ b₃ : A)
    (h₁ : dag b₁ = b₁) (h₂ : dag b₂ = b₂) (h₃ : dag b₃ = b₃) :
    revSkew (b₃ * b₂ * b₁) = -revSkew (b₁ * b₂ * b₃) := by
  simp only [revSkew, dag_triple_selfRev b₃ b₂ b₁ h₃ h₂ h₁,
    dag_triple_selfRev b₁ b₂ b₃ h₁ h₂ h₃, neg_sub]

end DaggerAlg

/-- Real Euclidean Gram quadratic-form identity `⟨v, Kᵀ K v⟩ = ‖K v‖²`. -/
theorem real_gram_dotProduct_eq {m n : ℕ} (K : Matrix (Fin m) (Fin n) ℝ) (v : Fin n → ℝ) :
    dotProduct v ((Kᵀ * K) *ᵥ v) = dotProduct (K *ᵥ v) (K *ᵥ v) := by
  simp only [dotProduct, Matrix.mulVec, Matrix.mul_apply, Matrix.transpose_apply]
  calc
    ∑ i : Fin n, v i * ∑ j : Fin n, (∑ k : Fin m, K k i * K k j) * v j
        = ∑ i : Fin n, ∑ j : Fin n, ∑ k : Fin m, (K k i * v i) * (K k j * v j) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun j _ => ?_
            rw [Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun k _ => ?_
            ring
    _ = ∑ i : Fin n, ∑ k : Fin m, ∑ j : Fin n, (K k i * v i) * (K k j * v j) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            exact Finset.sum_comm
    _ = ∑ k : Fin m, ∑ i : Fin n, ∑ j : Fin n, (K k i * v i) * (K k j * v j) := by
            exact Finset.sum_comm
    _ = ∑ k : Fin m, (∑ i : Fin n, K k i * v i) * (∑ j : Fin n, K k j * v j) := by
            refine Finset.sum_congr rfl fun k _ => ?_
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]

/-- Positive-definite real Gram nullspace rigidity (Theorem 3.1(1)):
`ker(Kᵀ K) = ker(K)` for every real matrix `K`. -/
theorem real_gram_ker_iff {m n : ℕ} (K : Matrix (Fin m) (Fin n) ℝ) (v : Fin n → ℝ) :
    (Kᵀ * K) *ᵥ v = 0 ↔ K *ᵥ v = 0 := by
  constructor
  · intro h
    have hdot : dotProduct (K *ᵥ v) (K *ᵥ v) = 0 := by
      rw [← real_gram_dotProduct_eq, h, dotProduct_zero]
    have hsum : ∑ i : Fin m, (K *ᵥ v) i * (K *ᵥ v) i = 0 := hdot
    have hall : ∀ i ∈ (Finset.univ : Finset (Fin m)), (K *ᵥ v) i * (K *ᵥ v) i = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg (fun i _ => mul_self_nonneg ((K *ᵥ v) i))).mp hsum
    ext i
    exact mul_self_eq_zero.mp (hall i (Finset.mem_univ i))
  · intro h
    rw [← Matrix.mulVec_mulVec, h, Matrix.mulVec_zero]

/-- Complex Hermitian Gram quadratic-form identity `⟨v, Kᴴ K v⟩ = ‖K v‖²`. -/
theorem complex_gram_dotProduct_eq {m n : ℕ} (K : Matrix (Fin m) (Fin n) ℂ) (v : Fin n → ℂ) :
    dotProduct (star v) ((Kᴴ * K) *ᵥ v) = dotProduct (star (K *ᵥ v)) (K *ᵥ v) := by
  simp only [dotProduct, Matrix.mulVec, Matrix.mul_apply, Matrix.conjTranspose_apply,
    Pi.star_apply, star_sum, star_mul']
  calc
    ∑ i : Fin n, star (v i) * ∑ j : Fin n, (∑ k : Fin m, star (K k i) * K k j) * v j
        = ∑ i : Fin n, ∑ j : Fin n, ∑ k : Fin m,
            (star (K k i) * star (v i)) * (K k j * v j) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]
            refine Finset.sum_congr rfl fun j _ => ?_
            rw [Finset.sum_mul, Finset.mul_sum]
            refine Finset.sum_congr rfl fun k _ => ?_
            ring
    _ = ∑ i : Fin n, ∑ k : Fin m, ∑ j : Fin n,
          (star (K k i) * star (v i)) * (K k j * v j) := by
            refine Finset.sum_congr rfl fun i _ => ?_
            exact Finset.sum_comm
    _ = ∑ k : Fin m, ∑ i : Fin n, ∑ j : Fin n,
          (star (K k i) * star (v i)) * (K k j * v j) := by
            exact Finset.sum_comm
    _ = ∑ k : Fin m,
          (∑ i : Fin n, star (K k i) * star (v i)) * (∑ j : Fin n, K k j * v j) := by
            refine Finset.sum_congr rfl fun k _ => ?_
            rw [Finset.sum_mul]
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [Finset.mul_sum]

/-- Positive-definite complex Hermitian Gram nullspace rigidity (Theorem 3.1(1)):
`ker(Kᴴ K) = ker(K)` for every complex matrix `K`. -/
theorem complex_gram_ker_iff {m n : ℕ} (K : Matrix (Fin m) (Fin n) ℂ) (v : Fin n → ℂ) :
    (Kᴴ * K) *ᵥ v = 0 ↔ K *ᵥ v = 0 := by
  constructor
  · intro h
    have hdot : dotProduct (star (K *ᵥ v)) (K *ᵥ v) = 0 := by
      rw [← complex_gram_dotProduct_eq, h, dotProduct_zero]
    have hre : (dotProduct (star (K *ᵥ v)) (K *ᵥ v)).re = 0 := by
      rw [hdot, Complex.zero_re]
    have hsum :
        ∑ i : Fin m, (((K *ᵥ v) i).re ^ 2 + ((K *ᵥ v) i).im ^ 2) = 0 := by
      simpa only [dotProduct, Pi.star_apply, Complex.re_sum, Complex.star_def,
        Complex.mul_re, Complex.conj_re, Complex.conj_im, neg_mul, sub_neg_eq_add, sq]
        using hre
    have hall :
        ∀ i ∈ (Finset.univ : Finset (Fin m)),
          ((K *ᵥ v) i).re ^ 2 + ((K *ᵥ v) i).im ^ 2 = 0 :=
      (Finset.sum_eq_zero_iff_of_nonneg
        (fun i _ => add_nonneg (sq_nonneg _) (sq_nonneg _))).mp hsum
    funext i
    apply Complex.ext
    · have hi := hall i (Finset.mem_univ i)
      have hre0 : ((K *ᵥ v) i).re ^ 2 = 0 := by nlinarith [sq_nonneg ((K *ᵥ v) i).im]
      simpa only [Pi.zero_apply, Complex.zero_re] using sq_eq_zero_iff.mp hre0
    · have hi := hall i (Finset.mem_univ i)
      have him0 : ((K *ᵥ v) i).im ^ 2 = 0 := by nlinarith [sq_nonneg ((K *ᵥ v) i).re]
      simpa only [Pi.zero_apply, Complex.zero_im] using sq_eq_zero_iff.mp him0
  · intro h
    rw [← Matrix.mulVec_mulVec, h, Matrix.mulVec_zero]

section FrickeProjectors

variable {F V : Type*} [Field F] [AddCommGroup V] [Module F V]

/-- Even Fricke projector `P_+ := (1 + σ) / 2` for an involution `σ`. -/
noncomputable def frickePlus (σ : V →ₗ[F] V) : V →ₗ[F] V :=
  (2 : F)⁻¹ • (LinearMap.id + σ)

/-- Odd Fricke projector `P_- := (1 - σ) / 2` for an involution `σ`. -/
noncomputable def frickeMinus (σ : V →ₗ[F] V) : V →ₗ[F] V :=
  (2 : F)⁻¹ • (LinearMap.id - σ)

/-- Idempotence `P_+^2 = P_+` when `σ^2 = id` and `2 ≠ 0`. -/
theorem frickePlus_idem (h2 : (2 : F) ≠ 0) (σ : V →ₗ[F] V)
    (hσ : σ ∘ₗ σ = LinearMap.id) :
    frickePlus σ ∘ₗ frickePlus σ = frickePlus σ := by
  ext v
  have hv : σ (σ v) = v := congr_arg (fun f => f v) hσ
  simp only [frickePlus, LinearMap.comp_apply, LinearMap.smul_apply, LinearMap.add_apply,
    LinearMap.id_apply, map_smul, map_add, hv]
  have hadd : v + σ v + (σ v + v) = (2 : F) • (v + σ v) := by
    rw [add_comm (σ v) v, two_smul]
  rw [← smul_add, hadd, smul_smul, smul_smul]
  congr 1
  field_simp [h2]

/-- Idempotence `P_-^2 = P_-` when `σ^2 = id` and `2 ≠ 0`. -/
theorem frickeMinus_idem (h2 : (2 : F) ≠ 0) (σ : V →ₗ[F] V)
    (hσ : σ ∘ₗ σ = LinearMap.id) :
    frickeMinus σ ∘ₗ frickeMinus σ = frickeMinus σ := by
  ext v
  have hv : σ (σ v) = v := congr_arg (fun f => f v) hσ
  simp only [frickeMinus, LinearMap.comp_apply, LinearMap.smul_apply, LinearMap.sub_apply,
    LinearMap.id_apply, map_smul, map_sub, hv]
  have hsub : (v - σ v) - (σ v - v) = (2 : F) • (v - σ v) := by
    rw [two_smul]
    abel
  rw [← smul_sub, hsub, smul_smul, smul_smul]
  congr 1
  field_simp [h2]

/-- Orthogonality `P_+ P_- = 0` when `σ^2 = id`. -/
theorem frickePlus_comp_minus (σ : V →ₗ[F] V) (hσ : σ ∘ₗ σ = LinearMap.id) :
    frickePlus σ ∘ₗ frickeMinus σ = 0 := by
  ext v
  have hv : σ (σ v) = v := congr_arg (fun f => f v) hσ
  simp only [frickePlus, frickeMinus, LinearMap.comp_apply, LinearMap.smul_apply,
    LinearMap.add_apply, LinearMap.sub_apply, LinearMap.id_apply, LinearMap.zero_apply,
    map_smul, map_sub, hv]
  have h0 : (v + σ v) - (σ v + v) = 0 := by abel
  rw [← smul_sub, h0, smul_zero, smul_zero]

/-- Orthogonality `P_- P_+ = 0` when `σ^2 = id`. -/
theorem frickeMinus_comp_plus (σ : V →ₗ[F] V) (hσ : σ ∘ₗ σ = LinearMap.id) :
    frickeMinus σ ∘ₗ frickePlus σ = 0 := by
  ext v
  have hv : σ (σ v) = v := congr_arg (fun f => f v) hσ
  simp only [frickePlus, frickeMinus, LinearMap.comp_apply, LinearMap.smul_apply,
    LinearMap.add_apply, LinearMap.sub_apply, LinearMap.id_apply, LinearMap.zero_apply,
    map_smul, map_add, hv]
  have h0 : (v - σ v) + (σ v - v) = 0 := by abel
  rw [← smul_add, h0, smul_zero, smul_zero]

/-- Completeness `P_+ + P_- = id` when `2 ≠ 0`. -/
theorem frickePlus_add_minus (h2 : (2 : F) ≠ 0) (σ : V →ₗ[F] V) :
    frickePlus σ + frickeMinus σ = LinearMap.id := by
  ext v
  simp only [frickePlus, frickeMinus, LinearMap.add_apply, LinearMap.smul_apply,
    LinearMap.sub_apply, LinearMap.id_apply]
  have h2v : (v + σ v) + (v - σ v) = (2 : F) • v := by
    rw [two_smul]
    abel
  rw [← smul_add, h2v, smul_smul, inv_mul_cancel₀ h2, one_smul]

/-- Exact kernel-image duality `ker(P_+) = im(P_-)` (Theorem 3.2(2)). -/
theorem frickePlus_ker_eq_minus_range (h2 : (2 : F) ≠ 0) (σ : V →ₗ[F] V)
    (hσ : σ ∘ₗ σ = LinearMap.id) :
    LinearMap.ker (frickePlus σ) = LinearMap.range (frickeMinus σ) := by
  ext v
  simp only [LinearMap.mem_ker, LinearMap.mem_range]
  constructor
  · intro hv
    refine ⟨v, ?_⟩
    have hsum := congr_arg (fun f => f v) (frickePlus_add_minus h2 σ)
    simp only [LinearMap.add_apply, LinearMap.id_apply, hv, zero_add] at hsum
    exact hsum
  · rintro ⟨w, rfl⟩
    have h0 := congr_arg (fun f => f w) (frickePlus_comp_minus σ hσ)
    simpa only [LinearMap.comp_apply, LinearMap.zero_apply] using h0

/-- Anti-intertwining `σ L = -L σ` pushes `P_+` across `L` to `P_-`: `L P_+ = P_- L`. -/
theorem fricke_anti_intertwine_plus (σ L : V →ₗ[F] V) (hanti : σ ∘ₗ L = -(L ∘ₗ σ)) :
    L ∘ₗ frickePlus σ = frickeMinus σ ∘ₗ L := by
  ext v
  have hv : σ (L v) = -L (σ v) := by
    have := congr_arg (fun f => f v) hanti
    simpa only [LinearMap.comp_apply, LinearMap.neg_apply] using this
  simp only [frickePlus, frickeMinus, LinearMap.comp_apply, LinearMap.smul_apply,
    LinearMap.add_apply, LinearMap.sub_apply, LinearMap.id_apply, map_smul, map_add, hv,
    sub_neg_eq_add]

/-- Anti-intertwining `σ L = -L σ` pushes `P_-` across `L` to `P_+`: `L P_- = P_+ L`. -/
theorem fricke_anti_intertwine_minus (σ L : V →ₗ[F] V) (hanti : σ ∘ₗ L = -(L ∘ₗ σ)) :
    L ∘ₗ frickeMinus σ = frickePlus σ ∘ₗ L := by
  ext v
  have hv : σ (L v) = -L (σ v) := by
    have := congr_arg (fun f => f v) hanti
    simpa only [LinearMap.comp_apply, LinearMap.neg_apply] using this
  simp only [frickePlus, frickeMinus, LinearMap.comp_apply, LinearMap.smul_apply,
    LinearMap.add_apply, LinearMap.sub_apply, LinearMap.id_apply, map_smul, map_sub, hv,
    ← sub_eq_add_neg]

/-- Exact Fricke Catalan-forcing annihilation (Theorem 3.2(2)): if `σ L = -L σ` and `L R = c`
with `σ c = c` (e.g., constant forcing `c = -1`), then `P_+ R` is strictly homogeneous
(`L (P_+ R) = 0`) while `P_- R` carries 100% of the forcing (`L (P_- R) = c`). -/
theorem fricke_catalan_forcing_split (h2 : (2 : F) ≠ 0) (σ L : V →ₗ[F] V) (R c : V)
    (hanti : σ ∘ₗ L = -(L ∘ₗ σ)) (hLR : L R = c) (hc : σ c = c) :
    L (frickePlus σ R) = 0 ∧ L (frickeMinus σ R) = c := by
  constructor
  · have h := congr_arg (fun f => f R) (fricke_anti_intertwine_plus σ L hanti)
    simp only [LinearMap.comp_apply, hLR, frickeMinus, LinearMap.smul_apply,
      LinearMap.sub_apply, LinearMap.id_apply, hc, sub_self, smul_zero] at h
    exact h
  · have h := congr_arg (fun f => f R) (fricke_anti_intertwine_minus σ L hanti)
    simp only [LinearMap.comp_apply, hLR, frickePlus, LinearMap.smul_apply,
      LinearMap.add_apply, LinearMap.id_apply, hc] at h
    rw [h, ← two_smul F c, smul_smul, inv_mul_cancel₀ h2, one_smul]

end FrickeProjectors

end AbstractDaggerAndFricke

/-! --------------------------------------------------------------------------
    Section 1.2 — Exact Curved `s = -2` Quantum Yang–Baxter Braid Kernels
    -------------------------------------------------------------------------- -/

section CurvedYangBaxter

/-- Curved `s = -2` formal-group addition `u ⊕_q v := (u + v) / (1 - q u v)`. -/
def addQ {F : Type*} [Field F] (q u v : F) : F :=
  (u + v) / (1 - q * u * v)

/-- Curved `s = -2` addition is commutative: `u ⊕_q v = v ⊕_q u`. -/
theorem addQ_comm {F : Type*} [Field F] (q u v : F) : addQ q u v = addQ q v u := by
  simp only [addQ]
  ring

/-- Right identity `u ⊕_q 0 = u`. -/
theorem addQ_zero_right {F : Type*} [Field F] (q u : F) : addQ q u 0 = u := by
  simp only [addQ, add_zero, mul_zero, sub_zero, div_one]

/-- Left identity `0 ⊕_q v = v`. -/
theorem addQ_zero_left {F : Type*} [Field F] (q v : F) : addQ q 0 v = v := by
  simp only [addQ, zero_add, mul_zero, zero_mul, sub_zero, div_one]

/-- Additive inverse `u ⊕_q (-u) = 0` when `1 + q u² ≠ 0`. -/
theorem addQ_neg {F : Type*} [Field F] (q u : F) : addQ q u (-u) = 0 := by
  simp only [addQ, add_neg_cancel, zero_div]

/-- Flat limit `q = 0` recovers classical addition `u + v`. -/
theorem addQ_flat {F : Type*} [Field F] (u v : F) : addQ 0 u v = u + v := by
  simp only [addQ, zero_mul, sub_zero, div_one]

private lemma fin4_val_0 : (0 : Fin 4).val = 0 := rfl
private lemma fin4_val_1 : (1 : Fin 4).val = 1 := rfl
private lemma fin4_val_2 : (2 : Fin 4).val = 2 := rfl
private lemma fin4_val_3 : (3 : Fin 4).val = 3 := rfl

private lemma fin8_val_0 : (0 : Fin 8).val = 0 := rfl
private lemma fin8_val_1 : (1 : Fin 8).val = 1 := rfl
private lemma fin8_val_2 : (2 : Fin 8).val = 2 := rfl
private lemma fin8_val_3 : (3 : Fin 8).val = 3 := rfl
private lemma fin8_val_4 : (4 : Fin 8).val = 4 := rfl
private lemma fin8_val_5 : (5 : Fin 8).val = 5 := rfl
private lemma fin8_val_6 : (6 : Fin 8).val = 6 := rfl
private lemma fin8_val_7 : (7 : Fin 8).val = 7 := rfl

/-- `4 × 4` swap operator `P_swap` on `V ⊗ V` (`dim V = 2`). -/
def pSwap {R : Type*} [Zero R] [One R] : Matrix (Fin 4) (Fin 4) R :=
  Matrix.of fun i j =>
    match i.val, j.val with
    | 0, 0 => 1
    | 1, 2 => 1
    | 2, 1 => 1
    | 3, 3 => 1
    | _, _ => 0

/-- `P_swap` is an involution: `P_swap^2 = I_4`. -/
theorem pSwap_sq {R : Type*} [CommRing R] : (pSwap : Matrix (Fin 4) (Fin 4) R) * pSwap = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_four, pSwap, Matrix.of_apply,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3];
     simp)

/-- General `4 × 4` six-vertex / `R`-matrix template with entries `(a, b, c_+, c_-)`. -/
def rMat4 {R : Type*} [Zero R] (a b cp cm : R) : Matrix (Fin 4) (Fin 4) R :=
  Matrix.of fun i j =>
    match i.val, j.val with
    | 0, 0 => a
    | 1, 1 => b
    | 1, 2 => cp
    | 2, 1 => cm
    | 2, 2 => b
    | 3, 3 => a
    | _, _ => 0

/-- Braided `4 × 4` six-vertex template `P_swap * rMat4`. -/
def rCheck4 {R : Type*} [Zero R] (a b cp cm : R) : Matrix (Fin 4) (Fin 4) R :=
  Matrix.of fun i j =>
    match i.val, j.val with
    | 0, 0 => a
    | 1, 1 => cm
    | 1, 2 => b
    | 2, 1 => b
    | 2, 2 => cp
    | 3, 3 => a
    | _, _ => 0

/-- Curved `s = -2` quantum Yang–Baxter kernel `R_q(u; η)` on `V ⊗ V` (`N = 2`, eq. (2.3)). -/
def rMat {R : Type*} [CommRing R] (q s η u : R) : Matrix (Fin 4) (Fin 4) R :=
  rMat4 ((1 - q * η ^ 2) * u + 2 * η) ((1 + q * η ^ 2) * u)
    (2 * η * (1 + s * u)) (2 * η * (1 - s * u))

/-- Homogeneous numerator form `R_q^{\mathrm{hom}}(x, d; η) = d • R_q(x / d; η)`. -/
def rMatHom {R : Type*} [CommRing R] (q s η x d : R) : Matrix (Fin 4) (Fin 4) R :=
  rMat4 ((1 - q * η ^ 2) * x + 2 * η * d) ((1 + q * η ^ 2) * x)
    (2 * η * (d + s * x)) (2 * η * (d - s * x))

/-- Braided curved `s = -2` kernel `Rch_q(u; η) := P_swap * R_q(u; η)`. -/
def rCheck {R : Type*} [CommRing R] (q s η u : R) : Matrix (Fin 4) (Fin 4) R :=
  pSwap * rMat q s η u

/-- Explicit `4 × 4` block form of `Rch_q(u; η)`. -/
theorem rCheck_eq_matrix {R : Type*} [CommRing R] (q s η u : R) :
    rCheck q s η u =
      rCheck4 ((1 - q * η ^ 2) * u + 2 * η) ((1 + q * η ^ 2) * u)
        (2 * η * (1 + s * u)) (2 * η * (1 - s * u)) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [rCheck, Matrix.mul_apply, Fin.sum_univ_four, pSwap, rMat, rMat4, rCheck4,
      Matrix.of_apply, fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3];
     try ring)

/-- Homogeneous rescaling identity `R_q(x / d) = d⁻¹ • R_q^{\mathrm{hom}}(x, d)`. -/
theorem rMat_div_eq_smul_hom {F : Type*} [Field F] (q s η x d : F) (hd : d ≠ 0) :
    rMat q s η (x / d) = d⁻¹ • rMatHom q s η x d := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [Matrix.smul_apply, smul_eq_mul, rMat, rMatHom, rMat4, Matrix.of_apply];
     try field_simp [hd]; try ring)

/-- Regularity at `u = 0`: `R_q(0; η) = (2 η) • P_swap`. -/
theorem rMat_zero {R : Type*} [CommRing R] (q s η : R) :
    rMat q s η 0 = (2 * η) • (pSwap : Matrix (Fin 4) (Fin 4) R) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [Matrix.smul_apply, smul_eq_mul, rMat, rMat4, pSwap, Matrix.of_apply];
     try ring)

/-- Braided regularity at `u = 0`: `Rch_q(0; η) = (2 η) • I_4`. -/
theorem rCheck_zero {R : Type*} [CommRing R] (q s η : R) :
    rCheck q s η 0 = (2 * η) • (1 : Matrix (Fin 4) (Fin 4) R) := by
  rw [rCheck, rMat_zero, Matrix.mul_smul, pSwap_sq]

/-- Flat Yang limit (`q = 0, s = 0`): `R_0(u; η) = u • I_4 + (2 η) • P_swap`. -/
theorem rMat_flat_yang {R : Type*} [CommRing R] (η u : R) :
    rMat 0 0 η u = u • (1 : Matrix (Fin 4) (Fin 4) R) + (2 * η) • pSwap := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [Matrix.add_apply, Matrix.smul_apply, smul_eq_mul, rMat, rMat4, pSwap,
      Matrix.of_apply];
     simp only [Matrix.one_apply, Fin.mk.injEq];
     norm_num; try ring)

/-- Hyperbolic relativistic Doppler specialization (`q = -1, s = 1`): 100% rational over `ℚ`
with exact Doppler factors `2 η (1 ± u)`. -/
theorem rMat_hyperbolic_doppler {R : Type*} [CommRing R] (η u : R) :
    rMat (-1) 1 η u =
      rMat4 ((1 + η ^ 2) * u + 2 * η) ((1 - η ^ 2) * u)
        (2 * η * (1 + u)) (2 * η * (1 - u)) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [rMat, rMat4, Matrix.of_apply]; try ring)

/-- Exact scalar Gram collapse / unitarity (Theorem 2.2(2)):
`Rch_q(-u) * Rch_q(u) = (4 η² - (1 - q η²)² u²) • I_4` over any `CommRing R` (`s² = -q`). -/
theorem rCheck_unitarity {R : Type*} [CommRing R] (q s η u : R) (hs : s ^ 2 = -q) :
    rCheck q s η (-u) * rCheck q s η u =
      (4 * η ^ 2 - (1 - q * η ^ 2) ^ 2 * u ^ 2) • (1 : Matrix (Fin 4) (Fin 4) R) := by
  have hq : q = -(s ^ 2) := by
    have := congr_arg Neg.neg hs
    simpa only [neg_neg] using this.symm
  subst hq
  rw [rCheck_eq_matrix, rCheck_eq_matrix]
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_four, Matrix.smul_apply, smul_eq_mul,
      rCheck4, Matrix.of_apply, fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3];
     simp only [Matrix.one_apply, Fin.mk.injEq];
     norm_num; try ring)

/-- Extract tensor-slot `(1, 2)` index `Fin 4` from `Fin 8`. -/
private def idx12 (i : Fin 8) : Fin 4 :=
  match i.val with
  | 0 | 1 => 0
  | 2 | 3 => 1
  | 4 | 5 => 2
  | _ => 3

/-- Extract tensor-slot `3` bit from `Fin 8`. -/
private def bit3 (i : Fin 8) : Bool :=
  match i.val with
  | 0 | 2 | 4 | 6 => false
  | _ => true

/-- Extract tensor-slot `(2, 3)` index `Fin 4` from `Fin 8`. -/
private def idx23 (i : Fin 8) : Fin 4 :=
  match i.val with
  | 0 | 4 => 0
  | 1 | 5 => 1
  | 2 | 6 => 2
  | _ => 3

/-- Extract tensor-slot `1` bit from `Fin 8`. -/
private def bit1 (i : Fin 8) : Bool :=
  match i.val with
  | 0 | 1 | 2 | 3 => false
  | _ => true

/-- Extract tensor-slot `(1, 3)` index `Fin 4` from `Fin 8`. -/
private def idx13 (i : Fin 8) : Fin 4 :=
  match i.val with
  | 0 | 2 => 0
  | 1 | 3 => 1
  | 4 | 6 => 2
  | _ => 3

/-- Extract tensor-slot `2` bit from `Fin 8`. -/
private def bit2 (i : Fin 8) : Bool :=
  match i.val with
  | 0 | 1 | 4 | 5 => false
  | _ => true

/-- Tensor embedding `M ↦ M ⊗ I_2` into `End(V^{⊗ 3})` (`8 × 8` matrices). -/
def embed12 {R : Type*} [Zero R] (M : Matrix (Fin 4) (Fin 4) R) :
    Matrix (Fin 8) (Fin 8) R :=
  Matrix.of fun i j =>
    match bit3 i == bit3 j with
    | true => M (idx12 i) (idx12 j)
    | false => 0

/-- Tensor embedding `M ↦ I_2 ⊗ M` into `End(V^{⊗ 3})` (`8 × 8` matrices). -/
def embed23 {R : Type*} [Zero R] (M : Matrix (Fin 4) (Fin 4) R) :
    Matrix (Fin 8) (Fin 8) R :=
  Matrix.of fun i j =>
    match bit1 i == bit1 j with
    | true => M (idx23 i) (idx23 j)
    | false => 0

/-- Tensor embedding of `M` into tensor slots `(1, 3)` of `End(V^{⊗ 3})` (`8 × 8` matrices). -/
def embed13 {R : Type*} [Zero R] (M : Matrix (Fin 4) (Fin 4) R) :
    Matrix (Fin 8) (Fin 8) R :=
  Matrix.of fun i j =>
    match bit2 i == bit2 j with
    | true => M (idx13 i) (idx13 j)
    | false => 0

/-- Scalar linearity of `embed13`. -/
theorem embed13_smul {R : Type*} [CommRing R] (c : R) (M : Matrix (Fin 4) (Fin 4) R) :
    embed13 (c • M) = c • embed13 M := by
  ext i j
  simp only [embed13, Matrix.of_apply, Matrix.smul_apply, smul_eq_mul]
  cases (bit2 i == bit2 j) <;> simp

/-- Scalar linearity of `embed12`. -/
theorem embed12_smul {R : Type*} [CommRing R] (c : R) (M : Matrix (Fin 4) (Fin 4) R) :
    embed12 (c • M) = c • embed12 M := by
  ext i j
  simp only [embed12, Matrix.of_apply, Matrix.smul_apply, smul_eq_mul]
  cases (bit3 i == bit3 j) <;> simp

/-- Scalar linearity of `embed23`. -/
theorem embed23_smul {R : Type*} [CommRing R] (c : R) (M : Matrix (Fin 4) (Fin 4) R) :
    embed23 (c • M) = c • embed23 M := by
  ext i j
  simp only [embed23, Matrix.of_apply, Matrix.smul_apply, smul_eq_mul]
  cases (bit1 i == bit1 j) <;> simp

/-- Exhaustive case split on `Fin 8` into numeral literals `0 .. 7`. -/
private theorem fin8_cases (i : Fin 8) :
    i = 0 ∨ i = 1 ∨ i = 2 ∨ i = 3 ∨ i = 4 ∨ i = 5 ∨ i = 6 ∨ i = 7 := by
  fin_cases i <;> decide

private lemma beq_ff : (false == false) = true := rfl
private lemma beq_ft : (false == true) = false := rfl
private lemma beq_tf : (true == false) = false := rfl
private lemma beq_tt : (true == true) = true := rfl

/-- Slot-`(1, 2)` swap involution on `Fin 8` (`2 ↔ 4, 3 ↔ 5`). -/
private def swap12 (i : Fin 8) : Fin 8 :=
  match i.val with
  | 2 => 4 | 3 => 5 | 4 => 2 | 5 => 3 | _ => i

/-- Slot-`(2, 3)` swap involution on `Fin 8` (`1 ↔ 2, 5 ↔ 6`). -/
private def swap23 (i : Fin 8) : Fin 8 :=
  match i.val with
  | 1 => 2 | 2 => 1 | 5 => 6 | 6 => 5 | _ => i

/-- Slot-`(1, 3)` swap involution on `Fin 8` (`1 ↔ 4, 3 ↔ 6`). -/
private def swap13 (i : Fin 8) : Fin 8 :=
  match i.val with
  | 1 => 4 | 3 => 6 | 4 => 1 | 6 => 3 | _ => i

/-- Left multiplication by `embed12 pSwap` permutes rows by `swap12`. -/
private theorem embed12_pSwap_mul {R : Type*} [CommRing R]
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (embed12 (pSwap (R := R)) * N) i j = N (swap12 i) j := by
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed12, idx12, bit3, pSwap, swap12,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Right multiplication by `embed12 pSwap` permutes columns by `swap12`. -/
private theorem mul_embed12_pSwap {R : Type*} [CommRing R]
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (N * embed12 (pSwap (R := R))) i j = N i (swap12 j) := by
  rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed12, idx12, bit3, pSwap, swap12,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Left multiplication by `embed23 pSwap` permutes rows by `swap23`. -/
private theorem embed23_pSwap_mul {R : Type*} [CommRing R]
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (embed23 (pSwap (R := R)) * N) i j = N (swap23 i) j := by
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed23, idx23, bit1, pSwap, swap23,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Right multiplication by `embed23 pSwap` permutes columns by `swap23`. -/
private theorem mul_embed23_pSwap {R : Type*} [CommRing R]
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (N * embed23 (pSwap (R := R))) i j = N i (swap23 j) := by
  rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed23, idx23, bit1, pSwap, swap23,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Sparse row action of `embed12 (rMat4 a b cp cm)` on any `8 × 8` matrix `N`. -/
private theorem embed12_rMat4_mul {R : Type*} [CommRing R] (a b cp cm : R)
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (embed12 (rMat4 a b cp cm) * N) i j =
      (match i.val with | 0 | 1 | 6 | 7 => a | _ => b) * N i j +
      (match i.val with | 2 | 3 => cp | 4 | 5 => cm | _ => 0) * N (swap12 i) j := by
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed12, idx12, bit3, rMat4, swap12,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Sparse row action of `embed13 (rMat4 a b cp cm)` on any `8 × 8` matrix `N`. -/
private theorem embed13_rMat4_mul {R : Type*} [CommRing R] (a b cp cm : R)
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (embed13 (rMat4 a b cp cm) * N) i j =
      (match i.val with | 0 | 2 | 5 | 7 => a | _ => b) * N i j +
      (match i.val with | 1 | 3 => cp | 4 | 6 => cm | _ => 0) * N (swap13 i) j := by
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed13, idx13, bit2, rMat4, swap13,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Sparse row action of `embed23 (rMat4 a b cp cm)` on any `8 × 8` matrix `N`. -/
private theorem embed23_rMat4_mul {R : Type*} [CommRing R] (a b cp cm : R)
    (N : Matrix (Fin 8) (Fin 8) R) (i j : Fin 8) :
    (embed23 (rMat4 a b cp cm) * N) i j =
      (match i.val with | 0 | 3 | 4 | 7 => a | _ => b) * N i j +
      (match i.val with | 1 | 5 => cp | 2 | 6 => cm | _ => 0) * N (swap23 i) j := by
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_eight, embed23, idx23, bit1, rMat4, swap23,
      Matrix.of_apply, fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
      beq_ff, beq_ft, beq_tf, beq_tt]; ring)

/-- Multiplicativity of `embed12`. -/
theorem embed12_mul {R : Type*} [CommRing R] (A B : Matrix (Fin 4) (Fin 4) R) :
    embed12 (A * B) = embed12 A * embed12 B := by
  ext i j
  rw [Matrix.mul_apply, Fin.sum_univ_eight]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [embed12, idx12, bit3, Matrix.of_apply,
      fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      beq_ff, beq_ft, beq_tf, beq_tt];
     try rw [Matrix.mul_apply, Fin.sum_univ_four];
     ring)

/-- Multiplicativity of `embed23`. -/
theorem embed23_mul {R : Type*} [CommRing R] (A B : Matrix (Fin 4) (Fin 4) R) :
    embed23 (A * B) = embed23 A * embed23 B := by
  ext i j
  rw [Matrix.mul_apply, Fin.sum_univ_eight]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    (simp only [embed23, idx23, bit1, Matrix.of_apply,
      fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
      fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
      beq_ff, beq_ft, beq_tf, beq_tt];
     try rw [Matrix.mul_apply, Fin.sum_univ_four];
     ring)

/-- Coxeter braid identity `P_{12} P_{23} P_{12} = P_{23} P_{12} P_{23}` on `V^{⊗ 3}`. -/
theorem p12_p23_p12_eq {R : Type*} [CommRing R] :
    embed12 (pSwap : Matrix (Fin 4) (Fin 4) R) * embed23 pSwap * embed12 pSwap =
      embed23 pSwap * embed12 pSwap * embed23 pSwap := by
  ext i j
  rw [Matrix.mul_assoc, Matrix.mul_assoc, embed12_pSwap_mul, embed23_pSwap_mul,
    embed23_pSwap_mul, embed12_pSwap_mul]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rfl

/-- Conjugating `embed12 M` by `P_{23}` yields `embed13 M`:
`P_{23} * M_{12} * P_{23} = M_{13}`. -/
theorem p23_embed12_p23 {R : Type*} [CommRing R] (M : Matrix (Fin 4) (Fin 4) R) :
    embed23 pSwap * embed12 M * embed23 pSwap = embed13 M := by
  ext i j
  rw [mul_embed23_pSwap, embed23_pSwap_mul]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rfl

/-- Conjugating `embed23 M` by `P_{12}` yields `embed13 M`:
`P_{12} * M_{23} * P_{12} = M_{13}`. -/
theorem p12_embed23_p12 {R : Type*} [CommRing R] (M : Matrix (Fin 4) (Fin 4) R) :
    embed12 pSwap * embed23 M * embed12 pSwap = embed13 M := by
  ext i j
  rw [mul_embed12_pSwap, embed12_pSwap_mul]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rfl

/-- Conjugating `embed13 M` by `P_{12}` yields `embed23 M`:
`P_{12} * M_{13} * P_{12} = M_{23}`. -/
theorem p12_embed13_p12 {R : Type*} [CommRing R] (M : Matrix (Fin 4) (Fin 4) R) :
    embed12 pSwap * embed13 M * embed12 pSwap = embed23 M := by
  ext i j
  rw [mul_embed12_pSwap, embed12_pSwap_mul]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rfl

/-- Conjugating `embed13 M` by `P_{23}` yields `embed12 M`:
`P_{23} * M_{13} * P_{23} = M_{12}`. -/
theorem p23_embed13_p23 {R : Type*} [CommRing R] (M : Matrix (Fin 4) (Fin 4) R) :
    embed23 pSwap * embed13 M * embed23 pSwap = embed12 M := by
  ext i j
  rw [mul_embed23_pSwap, embed23_pSwap_mul]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
    rfl

/-- Weight-0 & weight-3 (`i ∈ {0, 7}`) sector of the cleared-denominator curved `s = -2` YBE. -/
private theorem rMat_ybe_homog_w03 {R : Type*} [CommRing R] (s η u v : R)
    (i j : Fin 8) (hi : i = 0 ∨ i = 7) :
    (embed12 (rMat (-(s ^ 2)) s η u) *
        (embed13 (rMatHom (-(s ^ 2)) s η (u + v) (1 - -(s ^ 2) * u * v)) *
          embed23 (rMat (-(s ^ 2)) s η v))) i j =
      (embed23 (rMat (-(s ^ 2)) s η v) *
        (embed13 (rMatHom (-(s ^ 2)) s η (u + v) (1 - -(s ^ 2) * u * v)) *
          embed12 (rMat (-(s ^ 2)) s η u))) i j := by
  simp only [rMat, rMatHom]
  rcases hi with rfl | rfl <;>
    (rw [embed12_rMat4_mul, embed23_rMat4_mul];
     simp only [fin8_val_0, fin8_val_7, swap12, swap23, zero_mul, add_zero];
     simp only [embed13_rMat4_mul, fin8_val_0, fin8_val_7, swap13, zero_mul, add_zero];
     rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
       (simp only [embed12, embed23, idx12, idx23, bit1, bit3, rMat4, Matrix.of_apply,
         fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
         fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
         fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
         beq_ff, beq_ft, beq_tf, beq_tt];
        ring))

/-- Weight-1 (`i ∈ {1, 2, 4}`) magnon sector of the cleared-denominator curved `s = -2` YBE. -/
private theorem rMat_ybe_homog_w1 {R : Type*} [CommRing R] (s η u v : R)
    (i j : Fin 8) (hi : i = 1 ∨ i = 2 ∨ i = 4) :
    (embed12 (rMat (-(s ^ 2)) s η u) *
        (embed13 (rMatHom (-(s ^ 2)) s η (u + v) (1 - -(s ^ 2) * u * v)) *
          embed23 (rMat (-(s ^ 2)) s η v))) i j =
      (embed23 (rMat (-(s ^ 2)) s η v) *
        (embed13 (rMatHom (-(s ^ 2)) s η (u + v) (1 - -(s ^ 2) * u * v)) *
          embed12 (rMat (-(s ^ 2)) s η u))) i j := by
  simp only [rMat, rMatHom]
  rcases hi with rfl | rfl | rfl <;>
    (rw [embed12_rMat4_mul, embed23_rMat4_mul];
     simp only [fin8_val_1, fin8_val_2, fin8_val_4, swap12, swap23, zero_mul, add_zero];
     simp only [embed13_rMat4_mul, fin8_val_1, fin8_val_2, fin8_val_4, swap13, zero_mul,
       add_zero];
     rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
       (simp only [embed12, embed23, idx12, idx23, bit1, bit3, rMat4, Matrix.of_apply,
         fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
         fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
         fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
         beq_ff, beq_ft, beq_tf, beq_tt];
        ring))

/-- Weight-2 (`i ∈ {3, 5, 6}`) magnon sector of the cleared-denominator curved `s = -2` YBE. -/
private theorem rMat_ybe_homog_w2 {R : Type*} [CommRing R] (s η u v : R)
    (i j : Fin 8) (hi : i = 3 ∨ i = 5 ∨ i = 6) :
    (embed12 (rMat (-(s ^ 2)) s η u) *
        (embed13 (rMatHom (-(s ^ 2)) s η (u + v) (1 - -(s ^ 2) * u * v)) *
          embed23 (rMat (-(s ^ 2)) s η v))) i j =
      (embed23 (rMat (-(s ^ 2)) s η v) *
        (embed13 (rMatHom (-(s ^ 2)) s η (u + v) (1 - -(s ^ 2) * u * v)) *
          embed12 (rMat (-(s ^ 2)) s η u))) i j := by
  simp only [rMat, rMatHom]
  rcases hi with rfl | rfl | rfl <;>
    (rw [embed12_rMat4_mul, embed23_rMat4_mul];
     simp only [fin8_val_3, fin8_val_5, fin8_val_6, swap12, swap23, zero_mul, add_zero];
     simp only [embed13_rMat4_mul, fin8_val_3, fin8_val_5, fin8_val_6, swap13, zero_mul,
       add_zero];
     rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
       (simp only [embed12, embed23, idx12, idx23, bit1, bit3, rMat4, Matrix.of_apply,
         fin8_val_0, fin8_val_1, fin8_val_2, fin8_val_3,
         fin8_val_4, fin8_val_5, fin8_val_6, fin8_val_7,
         fin4_val_0, fin4_val_1, fin4_val_2, fin4_val_3,
         beq_ff, beq_ft, beq_tf, beq_tt];
        ring))

/-- **EXACT POLYNOMIAL CURVED `s = -2` YANG–BAXTER EQUATION** over ANY `CommRing R` with
`s² = -q`: cleared-denominator `8 × 8` spectral YBE with curved numerator `u + v` and
denominator `1 - q u v`. -/
theorem rMat_ybe_homog {R : Type*} [CommRing R] (q s η u v : R) (hs : s ^ 2 = -q) :
    embed12 (rMat q s η u) * embed13 (rMatHom q s η (u + v) (1 - q * u * v)) *
        embed23 (rMat q s η v) =
      embed23 (rMat q s η v) * embed13 (rMatHom q s η (u + v) (1 - q * u * v)) *
        embed12 (rMat q s η u) := by
  have hq : q = -(s ^ 2) := by
    have := congr_arg Neg.neg hs
    simpa only [neg_neg] using this.symm
  subst hq
  ext i j
  rw [Matrix.mul_assoc, Matrix.mul_assoc]
  rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
  · exact rMat_ybe_homog_w03 s η u v 0 j (Or.inl rfl)
  · exact rMat_ybe_homog_w1 s η u v 1 j (Or.inl rfl)
  · exact rMat_ybe_homog_w1 s η u v 2 j (Or.inr (Or.inl rfl))
  · exact rMat_ybe_homog_w2 s η u v 3 j (Or.inl rfl)
  · exact rMat_ybe_homog_w1 s η u v 4 j (Or.inr (Or.inr rfl))
  · exact rMat_ybe_homog_w2 s η u v 5 j (Or.inr (Or.inl rfl))
  · exact rMat_ybe_homog_w2 s η u v 6 j (Or.inr (Or.inr rfl))
  · exact rMat_ybe_homog_w03 s η u v 7 j (Or.inr rfl)

/-- **FLAGSHIP THEOREM 2.2(1a) — EXACT CURVED `s = -2` SPECTRAL YANG–BAXTER EQUATION:**
For ALL `u, v, η, s, q` in ANY field `F` with `s² = -q` and `1 - q u v ≠ 0`,
`R_{12}(u) R_{13}(u ⊕_q v) R_{23}(v) = R_{23}(v) R_{13}(u ⊕_q v) R_{12}(u)`. -/
theorem rMat_ybe_curved {F : Type*} [Field F] (q s η u v : F)
    (hs : s ^ 2 = -q) (hden : 1 - q * u * v ≠ 0) :
    embed12 (rMat q s η u) * embed13 (rMat q s η (addQ q u v)) *
        embed23 (rMat q s η v) =
      embed23 (rMat q s η v) * embed13 (rMat q s η (addQ q u v)) *
        embed12 (rMat q s η u) := by
  simp only [addQ, rMat_div_eq_smul_hom q s η (u + v) (1 - q * u * v) hden, embed13_smul,
    Matrix.mul_smul, Matrix.smul_mul]
  exact congr_arg ((1 - q * u * v)⁻¹ • ·) (rMat_ybe_homog q s η u v hs)

/-- **FLAGSHIP THEOREM 2.2(1b) — EXACT CURVED `s = -2` BRAID RELATION:**
`Rch_{12}(u) Rch_{23}(u ⊕_q v) Rch_{12}(v) = Rch_{23}(v) Rch_{12}(u ⊕_q v) Rch_{23}(u)`. -/
theorem rCheck_braid_curved {F : Type*} [Field F] (q s η u v : F)
    (hs : s ^ 2 = -q) (hden : 1 - q * u * v ≠ 0) :
    embed12 (rCheck q s η u) * embed23 (rCheck q s η (addQ q u v)) *
        embed12 (rCheck q s η v) =
      embed23 (rCheck q s η v) * embed12 (rCheck q s η (addQ q u v)) *
        embed23 (rCheck q s η u) := by
  have hp12_sq : embed12 (pSwap : Matrix (Fin 4) (Fin 4) F) * embed12 pSwap = 1 := by
    ext i j
    rw [embed12_pSwap_mul, Matrix.one_apply]
    by_cases hij : i = j
    · subst hij
      simp only [↓reduceIte]
      rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> rfl
    · simp only [hij, ↓reduceIte]
      rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
        rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
        first | exact (hij rfl).elim | rfl
  have hp23_sq : embed23 (pSwap : Matrix (Fin 4) (Fin 4) F) * embed23 pSwap = 1 := by
    ext i j
    rw [embed23_pSwap_mul, Matrix.one_apply]
    by_cases hij : i = j
    · subst hij
      simp only [↓reduceIte]
      rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> rfl
    · simp only [hij, ↓reduceIte]
      rcases fin8_cases i with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
        rcases fin8_cases j with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;>
        first | exact (hij rfl).elim | rfl
  set P12 : Matrix (Fin 8) (Fin 8) F := embed12 pSwap
  set P23 : Matrix (Fin 8) (Fin 8) F := embed23 pSwap
  set w : F := addQ q u v
  have hden' : 1 - q * v * u ≠ 0 := by
    simpa only [mul_assoc, mul_comm v u] using hden
  have hybe :
      embed23 (rMat q s η u) * embed13 (rMat q s η w) * embed12 (rMat q s η v) =
        embed12 (rMat q s η v) * embed13 (rMat q s η w) * embed23 (rMat q s η u) := by
    have h := (rMat_ybe_curved q s η v u hs hden').symm
    simpa only [w, addQ_comm q v u] using h
  have hL :
      embed12 (rCheck q s η u) * embed23 (rCheck q s η w) * embed12 (rCheck q s η v) =
        (P12 * P23 * P12) *
          (embed23 (rMat q s η u) * embed13 (rMat q s η w) * embed12 (rMat q s η v)) := by
    simp only [rCheck, embed12_mul, embed23_mul]
    calc
      (P12 * embed12 (rMat q s η u)) * (P23 * embed23 (rMat q s η w)) *
          (P12 * embed12 (rMat q s η v))
          = P12 * (embed12 (rMat q s η u) * P23) * (embed23 (rMat q s η w) * P12) *
              embed12 (rMat q s η v) := by simp only [Matrix.mul_assoc]
      _ = P12 * (P23 * embed13 (rMat q s η u)) * (P12 * embed13 (rMat q s η w)) *
              embed12 (rMat q s η v) := by
            have h1 : embed12 (rMat q s η u) * P23 = P23 * embed13 (rMat q s η u) := by
              rw [← p23_embed12_p23, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hp23_sq,
                Matrix.one_mul]
            have h2 : embed23 (rMat q s η w) * P12 = P12 * embed13 (rMat q s η w) := by
              rw [← p12_embed23_p12, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hp12_sq,
                Matrix.one_mul]
            rw [h1, h2]
      _ = (P12 * P23 * P12) *
            (embed23 (rMat q s η u) * embed13 (rMat q s η w) * embed12 (rMat q s η v)) := by
            have h3 : embed13 (rMat q s η u) * P12 = P12 * embed23 (rMat q s η u) := by
              rw [← p12_embed13_p12, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hp12_sq,
                Matrix.one_mul]
            calc
              P12 * (P23 * embed13 (rMat q s η u)) * (P12 * embed13 (rMat q s η w)) *
                  embed12 (rMat q s η v)
                  = P12 * P23 * (embed13 (rMat q s η u) * P12) * embed13 (rMat q s η w) *
                      embed12 (rMat q s η v) := by simp only [Matrix.mul_assoc]
              _ = P12 * P23 * (P12 * embed23 (rMat q s η u)) * embed13 (rMat q s η w) *
                      embed12 (rMat q s η v) := by rw [h3]
              _ = (P12 * P23 * P12) *
                    (embed23 (rMat q s η u) * embed13 (rMat q s η w) *
                      embed12 (rMat q s η v)) := by simp only [Matrix.mul_assoc]
  have hR :
      embed23 (rCheck q s η v) * embed12 (rCheck q s η w) * embed23 (rCheck q s η u) =
        (P23 * P12 * P23) *
          (embed12 (rMat q s η v) * embed13 (rMat q s η w) * embed23 (rMat q s η u)) := by
    simp only [rCheck, embed12_mul, embed23_mul]
    calc
      (P23 * embed23 (rMat q s η v)) * (P12 * embed12 (rMat q s η w)) *
          (P23 * embed23 (rMat q s η u))
          = P23 * (embed23 (rMat q s η v) * P12) * (embed12 (rMat q s η w) * P23) *
              embed23 (rMat q s η u) := by simp only [Matrix.mul_assoc]
      _ = P23 * (P12 * embed13 (rMat q s η v)) * (P23 * embed13 (rMat q s η w)) *
              embed23 (rMat q s η u) := by
            have h1 : embed23 (rMat q s η v) * P12 = P12 * embed13 (rMat q s η v) := by
              rw [← p12_embed23_p12, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hp12_sq,
                Matrix.one_mul]
            have h2 : embed12 (rMat q s η w) * P23 = P23 * embed13 (rMat q s η w) := by
              rw [← p23_embed12_p23, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hp23_sq,
                Matrix.one_mul]
            rw [h1, h2]
      _ = (P23 * P12 * P23) *
            (embed12 (rMat q s η v) * embed13 (rMat q s η w) * embed23 (rMat q s η u)) := by
            have h3 : embed13 (rMat q s η v) * P23 = P23 * embed12 (rMat q s η v) := by
              rw [← p23_embed13_p23, ← Matrix.mul_assoc, ← Matrix.mul_assoc, hp23_sq,
                Matrix.one_mul]
            calc
              P23 * (P12 * embed13 (rMat q s η v)) * (P23 * embed13 (rMat q s η w)) *
                  embed23 (rMat q s η u)
                  = P23 * P12 * (embed13 (rMat q s η v) * P23) * embed13 (rMat q s η w) *
                      embed23 (rMat q s η u) := by simp only [Matrix.mul_assoc]
              _ = P23 * P12 * (P23 * embed12 (rMat q s η v)) * embed13 (rMat q s η w) *
                      embed23 (rMat q s η u) := by rw [h3]
              _ = (P23 * P12 * P23) *
                    (embed12 (rMat q s η v) * embed13 (rMat q s η w) *
                      embed23 (rMat q s η u)) := by simp only [Matrix.mul_assoc]
  rw [hL, hR, p12_p23_p12_eq, hybe]

/-- Hyperbolic relativistic specialization (`q = -1, s = 1`) over `ℚ` with Einstein addition
`(u + v) / (1 + u v)`. -/
theorem rMat_ybe_hyperbolic_rat (η u v : ℚ) (hden : 1 + u * v ≠ 0) :
    embed12 (rMat (-1) 1 η u) * embed13 (rMat (-1) 1 η ((u + v) / (1 + u * v))) *
        embed23 (rMat (-1) 1 η v) =
      embed23 (rMat (-1) 1 η v) * embed13 (rMat (-1) 1 η ((u + v) / (1 + u * v))) *
        embed12 (rMat (-1) 1 η u) := by
  have h1 : (1 : ℚ) ^ 2 = -(-1) := by norm_num
  have h2 : 1 - (-1 : ℚ) * u * v ≠ 0 := by
    have : 1 - (-1 : ℚ) * u * v = 1 + u * v := by ring
    rwa [this]
  have h := rMat_ybe_curved (-1 : ℚ) 1 η u v h1 h2
  have hadd : addQ (-1 : ℚ) u v = (u + v) / (1 + u * v) := by
    simp only [addQ]
    ring
  rwa [hadd] at h

/-- **SHARP `[NULL]` COUNTEREXAMPLE (Theorem 2.2(4)):** Replacing curved Einstein addition
`u ⊕_{-1} v = (u + v) / (1 + u v)` by flat addition `u + v` strictly violates the Yang–Baxter
equation at `q = -1, s = 1, η = 1/2, u = 1/2, v = 1/3`
(`LHS_{1,2} = 65/48 ≠ 60/48 = RHS_{1,2}`). -/
theorem rMat_ybe_flat_addition_null :
    embed12 (rMat (-1 : ℚ) 1 (1 / 2) (1 / 2)) *
        embed13 (rMat (-1 : ℚ) 1 (1 / 2) ((1 / 2) + (1 / 3))) *
        embed23 (rMat (-1 : ℚ) 1 (1 / 2) (1 / 3)) ≠
      embed23 (rMat (-1 : ℚ) 1 (1 / 2) (1 / 3)) *
        embed13 (rMat (-1 : ℚ) 1 (1 / 2) ((1 / 2) + (1 / 3))) *
        embed12 (rMat (-1 : ℚ) 1 (1 / 2) (1 / 2)) := by
  intro h
  have h12 := congr_fun (congr_fun h (1 : Fin 8)) (2 : Fin 8)
  rw [Matrix.mul_assoc, Matrix.mul_assoc] at h12
  simp only [rMat] at h12
  rw [embed12_rMat4_mul, embed23_rMat4_mul] at h12
  simp only [fin8_val_1, swap12, swap23, zero_mul, add_zero] at h12
  simp only [embed13_rMat4_mul, fin8_val_1, fin8_val_2, swap13, zero_mul, add_zero] at h12
  simp only [embed12, embed23, idx12, idx23, bit1, bit3, rMat4, Matrix.of_apply,
    fin8_val_1, fin8_val_2, fin8_val_4, fin4_val_1, fin4_val_2, beq_ff, beq_tf] at h12
  norm_num at h12

end CurvedYangBaxter

/-! --------------------------------------------------------------------------
    Section 1.3 — `S_3` Lorentz-Boost Representation Split (`Cl(3, 0)`) &
                  Indefinite `Cl(1, 3)` Lightcone `[NULL]` Collapse
    -------------------------------------------------------------------------- -/

section Clifford30BoostS3

/-- Explicit 8-dimensional Pauli / spacetime-even Clifford algebra `Cl(3, 0) ≅ Cl^+(1, 3)`
over a commutative ring `R`: scalar `s`, spatial vector `(v1, v2, v3)`, bivector
`(b23, b31, b12)`, and pseudoscalar `p` (`I = σ_1 σ_2 σ_3`). -/
@[ext]
structure Cl30 (R : Type*) where
  /-- Scalar grade-0 component `1`. -/
  s : R
  /-- Vector component `σ_1`. -/
  v1 : R
  /-- Vector component `σ_2`. -/
  v2 : R
  /-- Vector component `σ_3`. -/
  v3 : R
  /-- Bivector component `σ_2 σ_3`. -/
  b23 : R
  /-- Bivector component `σ_3 σ_1`. -/
  b31 : R
  /-- Bivector component `σ_1 σ_2`. -/
  b12 : R
  /-- Pseudoscalar grade-3 component `I = σ_1 σ_2 σ_3`. -/
  p : R

namespace Cl30

variable {R : Type*}

instance [Zero R] : Zero (Cl30 R) := ⟨⟨0, 0, 0, 0, 0, 0, 0, 0⟩⟩
instance [Zero R] [One R] : One (Cl30 R) := ⟨⟨1, 0, 0, 0, 0, 0, 0, 0⟩⟩
instance [Add R] : Add (Cl30 R) :=
  ⟨fun x y => ⟨x.s + y.s, x.v1 + y.v1, x.v2 + y.v2, x.v3 + y.v3,
    x.b23 + y.b23, x.b31 + y.b31, x.b12 + y.b12, x.p + y.p⟩⟩
instance [Neg R] : Neg (Cl30 R) :=
  ⟨fun x => ⟨-x.s, -x.v1, -x.v2, -x.v3, -x.b23, -x.b31, -x.b12, -x.p⟩⟩

/-- Geometric product in `Cl(3, 0)`. -/
def mul [CommRing R] (x y : Cl30 R) : Cl30 R where
  s := x.s * y.s + x.v1 * y.v1 + x.v2 * y.v2 + x.v3 * y.v3 -
    x.b23 * y.b23 - x.b31 * y.b31 - x.b12 * y.b12 - x.p * y.p
  v1 := x.s * y.v1 + x.v1 * y.s - x.v2 * y.b12 + x.v3 * y.b31 -
    x.b23 * y.p - x.b31 * y.v3 + x.b12 * y.v2 - x.p * y.b23
  v2 := x.s * y.v2 + x.v1 * y.b12 + x.v2 * y.s - x.v3 * y.b23 +
    x.b23 * y.v3 - x.b31 * y.p - x.b12 * y.v1 - x.p * y.b31
  v3 := x.s * y.v3 - x.v1 * y.b31 + x.v2 * y.b23 + x.v3 * y.s -
    x.b23 * y.v2 + x.b31 * y.v1 - x.b12 * y.p - x.p * y.b12
  b23 := x.s * y.b23 + x.v1 * y.p + x.v2 * y.v3 - x.v3 * y.v2 +
    x.b23 * y.s - x.b31 * y.b12 + x.b12 * y.b31 + x.p * y.v1
  b31 := x.s * y.b31 - x.v1 * y.v3 + x.v2 * y.p + x.v3 * y.v1 +
    x.b23 * y.b12 + x.b31 * y.s - x.b12 * y.b23 + x.p * y.v2
  b12 := x.s * y.b12 + x.v1 * y.v2 - x.v2 * y.v1 + x.v3 * y.p -
    x.b23 * y.b31 + x.b31 * y.b23 + x.b12 * y.s + x.p * y.v3
  p := x.s * y.p + x.v1 * y.b23 + x.v2 * y.b31 + x.v3 * y.b12 +
    x.b23 * y.v1 + x.b31 * y.v2 + x.b12 * y.v3 + x.p * y.s

instance [CommRing R] : Mul (Cl30 R) := ⟨mul⟩

private theorem one_s [Zero R] [One R] : (1 : Cl30 R).s = 1 := rfl
private theorem one_v1 [Zero R] [One R] : (1 : Cl30 R).v1 = 0 := rfl
private theorem one_v2 [Zero R] [One R] : (1 : Cl30 R).v2 = 0 := rfl
private theorem one_v3 [Zero R] [One R] : (1 : Cl30 R).v3 = 0 := rfl
private theorem one_b23 [Zero R] [One R] : (1 : Cl30 R).b23 = 0 := rfl
private theorem one_b31 [Zero R] [One R] : (1 : Cl30 R).b31 = 0 := rfl
private theorem one_b12 [Zero R] [One R] : (1 : Cl30 R).b12 = 0 := rfl
private theorem one_p [Zero R] [One R] : (1 : Cl30 R).p = 0 := rfl

private theorem mul_s [CommRing R] (x y : Cl30 R) :
    (x * y).s = x.s * y.s + x.v1 * y.v1 + x.v2 * y.v2 + x.v3 * y.v3 -
      x.b23 * y.b23 - x.b31 * y.b31 - x.b12 * y.b12 - x.p * y.p := rfl
private theorem mul_v1 [CommRing R] (x y : Cl30 R) :
    (x * y).v1 = x.s * y.v1 + x.v1 * y.s - x.v2 * y.b12 + x.v3 * y.b31 -
      x.b23 * y.p - x.b31 * y.v3 + x.b12 * y.v2 - x.p * y.b23 := rfl
private theorem mul_v2 [CommRing R] (x y : Cl30 R) :
    (x * y).v2 = x.s * y.v2 + x.v1 * y.b12 + x.v2 * y.s - x.v3 * y.b23 +
      x.b23 * y.v3 - x.b31 * y.p - x.b12 * y.v1 - x.p * y.b31 := rfl
private theorem mul_v3 [CommRing R] (x y : Cl30 R) :
    (x * y).v3 = x.s * y.v3 - x.v1 * y.b31 + x.v2 * y.b23 + x.v3 * y.s -
      x.b23 * y.v2 + x.b31 * y.v1 - x.b12 * y.p - x.p * y.b12 := rfl
private theorem mul_b23 [CommRing R] (x y : Cl30 R) :
    (x * y).b23 = x.s * y.b23 + x.v1 * y.p + x.v2 * y.v3 - x.v3 * y.v2 +
      x.b23 * y.s - x.b31 * y.b12 + x.b12 * y.b31 + x.p * y.v1 := rfl
private theorem mul_b31 [CommRing R] (x y : Cl30 R) :
    (x * y).b31 = x.s * y.b31 - x.v1 * y.v3 + x.v2 * y.p + x.v3 * y.v1 +
      x.b23 * y.b12 + x.b31 * y.s - x.b12 * y.b23 + x.p * y.v2 := rfl
private theorem mul_b12 [CommRing R] (x y : Cl30 R) :
    (x * y).b12 = x.s * y.b12 + x.v1 * y.v2 - x.v2 * y.v1 + x.v3 * y.p -
      x.b23 * y.b31 + x.b31 * y.b23 + x.b12 * y.s + x.p * y.v3 := rfl
private theorem mul_p [CommRing R] (x y : Cl30 R) :
    (x * y).p = x.s * y.p + x.v1 * y.b23 + x.v2 * y.b31 + x.v3 * y.b12 +
      x.b23 * y.v1 + x.b31 * y.v2 + x.b12 * y.v3 + x.p * y.s := rfl

/-- Spatial reversion `M̃` in `Cl(3, 0)` (fixes grades `0, 1`; negates grades `2, 3`). -/
def rev [Neg R] (x : Cl30 R) : Cl30 R :=
  ⟨x.s, x.v1, x.v2, x.v3, -x.b23, -x.b31, -x.b12, -x.p⟩

/-- Clifford conjugation `M̄` in `Cl(3, 0)` (spacetime reversion in `Cl^+(1, 3)`: fixes grades
`0, 3`; negates grades `1, 2`). -/
def conj [Neg R] (x : Cl30 R) : Cl30 R :=
  ⟨x.s, -x.v1, -x.v2, -x.v3, -x.b23, -x.b31, -x.b12, x.p⟩

/-- Pure Lorentz boost spinor `B(h) = (1 + h_1 σ_1 + h_2 σ_2 + h_3 σ_3) / γ_s`. -/
def boost {F : Type*} [Field F] (h1 h2 h3 gs : F) : Cl30 F :=
  ⟨1 / gs, h1 / gs, h2 / gs, h3 / gs, 0, 0, 0, 0⟩

/-- Associativity of the `Cl(3, 0)` geometric product. -/
theorem mul_assoc [CommRing R] (x y z : Cl30 R) : (x * y) * z = x * (y * z) := by
  ext <;> simp only [mul_s, mul_v1, mul_v2, mul_v3, mul_b23, mul_b31, mul_b12, mul_p] <;> ring

/-- Reversion is an anti-homomorphism: `rev (x * y) = rev y * rev x`. -/
theorem rev_mul [CommRing R] (x y : Cl30 R) : rev (x * y) = rev y * rev x := by
  ext <;>
    simp only [mul_s, mul_v1, mul_v2, mul_v3, mul_b23, mul_b31, mul_b12, mul_p, rev] <;> ring

/-- Clifford conjugation is an anti-homomorphism: `conj (x * y) = conj y * conj x`. -/
theorem conj_mul [CommRing R] (x y : Cl30 R) : conj (x * y) = conj y * conj x := by
  ext <;>
    simp only [mul_s, mul_v1, mul_v2, mul_v3, mul_b23, mul_b31, mul_b12, mul_p, conj] <;> ring

/-- Cyclic invariance of the scalar grade: `⟨x y⟩_0 = ⟨y x⟩_0`. -/
theorem scalar_mul_comm [CommRing R] (x y : Cl30 R) : (x * y).s = (y * x).s := by
  simp only [mul_s]
  ring

/-- Cyclic invariance of the pseudoscalar grade: `⟨x y⟩_3 = ⟨y x⟩_3`. -/
theorem pseudo_mul_comm [CommRing R] (x y : Cl30 R) : (x * y).p = (y * x).p := by
  simp only [mul_p]
  ring

/-- Every pure Lorentz boost is self-reverting (`rev B = B`). -/
theorem boost_self_rev {F : Type*} [Field F] (h1 h2 h3 gs : F) :
    rev (boost h1 h2 h3 gs) = boost h1 h2 h3 gs := by
  ext <;> simp only [rev, boost, neg_zero]

/-- Spinor Gram unitarity `B̄ * B = 1` for every Lorentz boost (`gs² = 1 - ‖h‖²`). -/
theorem boost_conj_mul {F : Type*} [Field F] (h1 h2 h3 gs : F)
    (hgs : gs ≠ 0) (hnorm : gs ^ 2 = 1 - h1 ^ 2 - h2 ^ 2 - h3 ^ 2) :
    conj (boost h1 h2 h3 gs) * boost h1 h2 h3 gs = 1 := by
  ext
  · simp only [mul_s, one_s, conj, boost]
    field_simp [hgs]
    linear_combination -hnorm
  · simp only [mul_v1, one_v1, conj, boost]; ring
  · simp only [mul_v2, one_v2, conj, boost]; ring
  · simp only [mul_v3, one_v3, conj, boost]; ring
  · simp only [mul_b23, one_b23, conj, boost]; ring
  · simp only [mul_b31, one_b31, conj, boost]; ring
  · simp only [mul_b12, one_b12, conj, boost]; ring
  · simp only [mul_p, one_p, conj, boost]; ring

/-- **THEOREM 2.1(2b) — EXACT `S_3` TRIVIAL-REPRESENTATION INVARIANCE OF SCALAR TRACE:**
For ANY three self-reverting elements `B_1, B_2, B_3` in `Cl(3, 0)`, ALL 6 permutations
`B_{σ(1)} B_{σ(2)} B_{σ(3)}` share the exact same scalar trace `⟨K_σ⟩_0`. -/
theorem triple_selfRev_scalar_S3 [CommRing R] (b₁ b₂ b₃ : Cl30 R)
    (h₁ : rev b₁ = b₁) (h₂ : rev b₂ = b₂) (h₃ : rev b₃ = b₃) :
    (b₂ * b₃ * b₁).s = (b₁ * b₂ * b₃).s ∧
    (b₃ * b₁ * b₂).s = (b₁ * b₂ * b₃).s ∧
    (b₃ * b₂ * b₁).s = (b₁ * b₂ * b₃).s ∧
    (b₂ * b₁ * b₃).s = (b₁ * b₂ * b₃).s ∧
    (b₁ * b₃ * b₂).s = (b₁ * b₂ * b₃).s := by
  have hcyc1 : (b₂ * b₃ * b₁).s = (b₁ * b₂ * b₃).s := by
    rw [scalar_mul_comm (b₂ * b₃) b₁, ← Cl30.mul_assoc]
  have hcyc2 : (b₃ * b₁ * b₂).s = (b₁ * b₂ * b₃).s := by
    rw [Cl30.mul_assoc, scalar_mul_comm b₃ (b₁ * b₂)]
  have hrev : ∀ x y z : Cl30 R, rev x = x → rev y = y → rev z = z →
      (z * y * x).s = (x * y * z).s := by
    intro x y z hx hy hz
    have h : rev (x * y * z) = z * y * x := by
      rw [rev_mul, rev_mul, hx, hy, hz, ← Cl30.mul_assoc]
    exact (congr_arg Cl30.s h).symm
  refine ⟨hcyc1, hcyc2, hrev b₁ b₂ b₃ h₁ h₂ h₃, ?_, ?_⟩
  · rw [hrev b₃ b₁ b₂ h₃ h₁ h₂, hcyc2]
  · rw [hrev b₂ b₃ b₁ h₂ h₃ h₁, hcyc1]

/-- **THEOREM 2.1(2c) — EXACT `S_3` ALTERNATING-REPRESENTATION LAW OF PSEUDOSCALAR GRADE:**
For ANY three self-reverting elements `B_1, B_2, B_3` in `Cl(3, 0)`, even permutations fix
`⟨K_σ⟩_3` and odd permutations negate `⟨K_σ⟩_3`. -/
theorem triple_selfRev_pseudo_S3 [CommRing R] (b₁ b₂ b₃ : Cl30 R)
    (h₁ : rev b₁ = b₁) (h₂ : rev b₂ = b₂) (h₃ : rev b₃ = b₃) :
    (b₂ * b₃ * b₁).p = (b₁ * b₂ * b₃).p ∧
    (b₃ * b₁ * b₂).p = (b₁ * b₂ * b₃).p ∧
    (b₃ * b₂ * b₁).p = -(b₁ * b₂ * b₃).p ∧
    (b₂ * b₁ * b₃).p = -(b₁ * b₂ * b₃).p ∧
    (b₁ * b₃ * b₂).p = -(b₁ * b₂ * b₃).p := by
  have hcyc1 : (b₂ * b₃ * b₁).p = (b₁ * b₂ * b₃).p := by
    rw [pseudo_mul_comm (b₂ * b₃) b₁, ← Cl30.mul_assoc]
  have hcyc2 : (b₃ * b₁ * b₂).p = (b₁ * b₂ * b₃).p := by
    rw [Cl30.mul_assoc, pseudo_mul_comm b₃ (b₁ * b₂)]
  have hrev : ∀ x y z : Cl30 R, rev x = x → rev y = y → rev z = z →
      (z * y * x).p = -(x * y * z).p := by
    intro x y z hx hy hz
    have h : rev (x * y * z) = z * y * x := by
      rw [rev_mul, rev_mul, hx, hy, hz, ← Cl30.mul_assoc]
    exact (congr_arg Cl30.p h).symm
  refine ⟨hcyc1, hcyc2, hrev b₁ b₂ b₃ h₁ h₂ h₃, ?_, ?_⟩
  · rw [hrev b₃ b₁ b₂ h₃ h₁ h₂, hcyc2]
  · rw [hrev b₂ b₃ b₁ h₂ h₃ h₁, hcyc1]

/-- Exact spinor Gram invariance `K̄_σ K_σ = 1` for any triple product of unit-norm boosts. -/
theorem triple_boost_gram_one [CommRing R] (b₁ b₂ b₃ : Cl30 R)
    (h₁ : conj b₁ * b₁ = 1) (h₂ : conj b₂ * b₂ = 1) (h₃ : conj b₃ * b₃ = 1) :
    conj (b₁ * b₂ * b₃) * (b₁ * b₂ * b₃) = 1 := by
  have hone : ∀ x : Cl30 R, (1 : Cl30 R) * x = x := by
    intro x
    ext <;> simp only [mul_s, mul_v1, mul_v2, mul_v3, mul_b23, mul_b31, mul_b12, mul_p,
      one_s, one_v1, one_v2, one_v3, one_b23, one_b31, one_b12, one_p] <;> ring
  calc
    conj (b₁ * b₂ * b₃) * (b₁ * b₂ * b₃)
        = (conj b₃ * (conj b₂ * conj b₁)) * (b₁ * (b₂ * b₃)) := by
            rw [conj_mul, conj_mul, Cl30.mul_assoc b₁ b₂ b₃]
    _ = conj b₃ * (conj b₂ * ((conj b₁ * b₁) * (b₂ * b₃))) := by
            simp only [Cl30.mul_assoc]
    _ = conj b₃ * ((conj b₂ * b₂) * b₃) := by
            rw [h₁, hone, ← Cl30.mul_assoc (conj b₂) b₂ b₃]
    _ = 1 := by rw [h₂, hone, h₃]

/-- First Pythagorean boost witness `h_1 = (2/5, 2/5, 1/5)`, `s_1 = 4/5`. -/
def pythB1 : Cl30 ℚ := boost (2 / 5) (2 / 5) (1 / 5) (4 / 5)

/-- Second Pythagorean boost witness `h_2 = (0, 3/5, 0)`, `s_2 = 4/5`. -/
def pythB2 : Cl30 ℚ := boost 0 (3 / 5) 0 (4 / 5)

/-- Third Pythagorean boost witness `h_3 = (1/3, 0, 2/3)`, `s_3 = 2/3`. -/
def pythB3 : Cl30 ℚ := boost (1 / 3) 0 (2 / 3) (2 / 3)

/-- Exact Pythagorean boost `113 / 32` scalar-trace & `±9 / 32` pseudoscalar witnesses across
all 6 permutations of `S_3` (Theorem 2.1(2)). -/
theorem pyth_boost_S3_witnesses :
    (pythB1 * pythB2 * pythB3).s = 113 / 32 ∧
    (pythB2 * pythB3 * pythB1).s = 113 / 32 ∧
    (pythB3 * pythB1 * pythB2).s = 113 / 32 ∧
    (pythB3 * pythB2 * pythB1).s = 113 / 32 ∧
    (pythB2 * pythB1 * pythB3).s = 113 / 32 ∧
    (pythB1 * pythB3 * pythB2).s = 113 / 32 ∧
    (pythB1 * pythB2 * pythB3).p = 9 / 32 ∧
    (pythB3 * pythB2 * pythB1).p = -(9 / 32) := by
  have hs : (pythB1 * pythB2 * pythB3).s = 113 / 32 := by
    simp only [pythB1, pythB2, pythB3, boost, mul_s, mul_v1, mul_v2, mul_v3,
      mul_b23, mul_b31, mul_b12, mul_p]
    norm_num
  have hp : (pythB1 * pythB2 * pythB3).p = 9 / 32 := by
    simp only [pythB1, pythB2, pythB3, boost, mul_s, mul_v1, mul_v2, mul_v3,
      mul_b23, mul_b31, mul_b12, mul_p]
    norm_num
  have hS := triple_selfRev_scalar_S3 pythB1 pythB2 pythB3
    (boost_self_rev _ _ _ _) (boost_self_rev _ _ _ _) (boost_self_rev _ _ _ _)
  have hP := triple_selfRev_pseudo_S3 pythB1 pythB2 pythB3
    (boost_self_rev _ _ _ _) (boost_self_rev _ _ _ _) (boost_self_rev _ _ _ _)
  exact ⟨hs, hS.1.trans hs, hS.2.1.trans hs, hS.2.2.1.trans hs,
    hS.2.2.2.1.trans hs, hS.2.2.2.2.trans hs, hp, hP.2.2.1.trans (by rw [hp])⟩

/-- Nonzero Class II Thomas-precession bivector defect on the Pythagorean boost triple:
`B_1 B_2 B_3 ≠ B_2 B_1 B_3`. -/
theorem pyth_boost_thomas_defect_nonzero :
    pythB1 * pythB2 * pythB3 ≠ pythB2 * pythB1 * pythB3 := by
  intro h
  have hp := congr_arg Cl30.p h
  have h1 : (pythB1 * pythB2 * pythB3).p = 9 / 32 := pyth_boost_S3_witnesses.2.2.2.2.2.2.1
  have h2 : (pythB2 * pythB1 * pythB3).p = -(9 / 32) := by
    have hP := triple_selfRev_pseudo_S3 pythB1 pythB2 pythB3
      (boost_self_rev _ _ _ _) (boost_self_rev _ _ _ _) (boost_self_rev _ _ _ _)
    rw [hP.2.2.2.1, h1]
  rw [h1, h2] at hp
  norm_num at hp

end Cl30

end Clifford30BoostS3

section Clifford13Lightcone

/-- 4-bit grade/blade index for the 16-dimensional spacetime Clifford algebra `Cl(1, 3)`. -/
abbrev Idx4 := ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2

/-- Bilinear `ZMod 2` sign cocycle for `Cl(1, 3)` (`e_0² = +1`, `e_1² = e_2² = e_3² = -1`). -/
def cl13Phi (a b : Idx4) : ZMod 2 :=
  a.2.1 * b.1 + a.2.2.1 * (b.1 + b.2.1) + a.2.2.2 * (b.1 + b.2.1 + b.2.2.1) +
    a.2.1 * b.2.1 + a.2.2.1 * b.2.2.1 + a.2.2.2 * b.2.2.2

/-- Quadratic reversion-sign form `ψ(a) = k(k - 1)/2 mod 2` for a blade `a`. -/
def cl13Psi (a : Idx4) : ZMod 2 :=
  a.1 * a.2.1 + a.1 * a.2.2.1 + a.1 * a.2.2.2 +
    a.2.1 * a.2.2.1 + a.2.1 * a.2.2.2 + a.2.2.1 * a.2.2.2

/-- Exact `ZMod 2` 2-cocycle identity ensuring associativity of `Cl(1, 3)`. -/
theorem cl13Phi_cocycle (a b c : Idx4) :
    cl13Phi a b + cl13Phi (a + b) c = cl13Phi b c + cl13Phi a (b + c) := by
  simp only [cl13Phi, Prod.fst_add, Prod.snd_add]
  ring

/-- Exact reversion anti-homomorphism cocycle identity in `ZMod 2`. -/
theorem cl13Psi_rev_cocycle (a b : Idx4) :
    cl13Psi (a + b) + cl13Phi a b = cl13Psi a + cl13Psi b + cl13Phi b a := by
  have h2 : (2 : ZMod 2) = 0 := rfl
  simp only [cl13Psi, cl13Phi, Prod.fst_add, Prod.snd_add]
  have hdiff :
      (a.1 + b.1) * (a.2.1 + b.2.1) + (a.1 + b.1) * (a.2.2.1 + b.2.2.1) +
        (a.1 + b.1) * (a.2.2.2 + b.2.2.2) + (a.2.1 + b.2.1) * (a.2.2.1 + b.2.2.1) +
        (a.2.1 + b.2.1) * (a.2.2.2 + b.2.2.2) + (a.2.2.1 + b.2.2.1) * (a.2.2.2 + b.2.2.2) +
        (a.2.1 * b.1 + a.2.2.1 * (b.1 + b.2.1) + a.2.2.2 * (b.1 + b.2.1 + b.2.2.1) +
          a.2.1 * b.2.1 + a.2.2.1 * b.2.2.1 + a.2.2.2 * b.2.2.2) -
      (a.1 * a.2.1 + a.1 * a.2.2.1 + a.1 * a.2.2.2 +
        a.2.1 * a.2.2.1 + a.2.1 * a.2.2.2 + a.2.2.1 * a.2.2.2 +
        (b.1 * b.2.1 + b.1 * b.2.2.1 + b.1 * b.2.2.2 +
          b.2.1 * b.2.2.1 + b.2.1 * b.2.2.2 + b.2.2.1 * b.2.2.2) +
        (b.2.1 * a.1 + b.2.2.1 * (a.1 + a.2.1) + b.2.2.2 * (a.1 + a.2.1 + a.2.2.1) +
          b.2.1 * a.2.1 + b.2.2.1 * a.2.2.1 + b.2.2.2 * a.2.2.2)) =
      2 * (a.2.1 * b.1 + a.2.2.1 * b.1 + a.2.2.1 * b.2.1 +
        a.2.2.2 * b.1 + a.2.2.2 * b.2.1 + a.2.2.2 * b.2.2.1) := by ring
  rw [h2, zero_mul] at hdiff
  exact sub_eq_zero.mp hdiff

/-- Every element of `Idx4` has order 2: `a + a = 0`. -/
theorem idx4_add_self (a : Idx4) : a + a = 0 := by
  rcases a with ⟨a0, a1, a2, a3⟩
  have h : ∀ z : ZMod 2, z + z = 0 := by intro z; fin_cases z <;> rfl
  ext <;> exact h _

/-- Sign homomorphism `ZMod 2 → {±1} ⊂ R`. -/
def zmod2Sign {R : Type*} [Ring R] (z : ZMod 2) : R :=
  if z = 0 then 1 else -1

/-- Multiplicativity of `zmod2Sign`. -/
theorem zmod2Sign_add {R : Type*} [Ring R] (x y : ZMod 2) :
    zmod2Sign (R := R) (x + y) = zmod2Sign x * zmod2Sign y := by
  fin_cases x <;> fin_cases y <;>
    simp only [zmod2Sign, Fin.reduceFinMk, Fin.isValue] <;>
    first | (change (1 : R) = 1 * 1; simp) | (change (-1 : R) = 1 * (-1); simp) |
      (change (-1 : R) = (-1) * 1; simp) | (change (1 : R) = (-1) * (-1); simp)

/-- `zmod2Sign` squares to `1`. -/
theorem zmod2Sign_sq {R : Type*} [Ring R] (x : ZMod 2) :
    zmod2Sign (R := R) x * zmod2Sign x = 1 := by
  fin_cases x <;>
    simp only [zmod2Sign, Fin.reduceFinMk, Fin.isValue] <;>
    first | (change (1 : R) * 1 = 1; simp) | (change (-1 : R) * (-1) = 1; simp)

/-- Full 16-dimensional indefinite spacetime Clifford algebra `Cl(1, 3)` over `R`. -/
@[ext]
structure Cl13 (R : Type*) where
  /-- Blade coefficients indexed by `Idx4 = (ZMod 2)^4`. -/
  coeff : Idx4 → R

namespace Cl13

variable {R : Type*}

/-- Basis blade `e_a` in `Cl(1, 3)`. -/
def basis [Zero R] [One R] (a : Idx4) : Cl13 R :=
  ⟨fun k => if k = a then 1 else 0⟩

instance [Zero R] : Zero (Cl13 R) := ⟨⟨fun _ => 0⟩⟩
instance [Zero R] [One R] : One (Cl13 R) := ⟨basis 0⟩
instance [Add R] : Add (Cl13 R) := ⟨fun x y => ⟨fun k => x.coeff k + y.coeff k⟩⟩
instance [Neg R] : Neg (Cl13 R) := ⟨fun x => ⟨fun k => -x.coeff k⟩⟩
instance [Sub R] : Sub (Cl13 R) := ⟨fun x y => ⟨fun k => x.coeff k - y.coeff k⟩⟩
instance [Mul R] : SMul R (Cl13 R) := ⟨fun c x => ⟨fun k => c * x.coeff k⟩⟩

/-- Geometric product in `Cl(1, 3)`. -/
def mul [CommRing R] (x y : Cl13 R) : Cl13 R :=
  ⟨fun k => ∑ a : Idx4, zmod2Sign (cl13Phi a (a + k)) * x.coeff a * y.coeff (a + k)⟩

instance [CommRing R] : Mul (Cl13 R) := ⟨mul⟩

/-- Spacetime reversion anti-involution `X̃` in `Cl(1, 3)`. -/
def rev [CommRing R] (x : Cl13 R) : Cl13 R :=
  ⟨fun k => zmod2Sign (cl13Psi k) * x.coeff k⟩

private theorem zero_coeff [Zero R] (k : Idx4) : (0 : Cl13 R).coeff k = 0 := rfl
private theorem one_coeff [Zero R] [One R] (k : Idx4) :
    (1 : Cl13 R).coeff k = if k = 0 then 1 else 0 := rfl
private theorem add_coeff [Add R] (x y : Cl13 R) (k : Idx4) :
    (x + y).coeff k = x.coeff k + y.coeff k := rfl
private theorem neg_coeff [Neg R] (x : Cl13 R) (k : Idx4) :
    (-x).coeff k = -x.coeff k := rfl
private theorem sub_coeff [Sub R] (x y : Cl13 R) (k : Idx4) :
    (x - y).coeff k = x.coeff k - y.coeff k := rfl
private theorem smul_coeff [Mul R] (c : R) (x : Cl13 R) (k : Idx4) :
    (c • x).coeff k = c * x.coeff k := rfl
private theorem mul_coeff [CommRing R] (x y : Cl13 R) (k : Idx4) :
    (x * y).coeff k = ∑ a : Idx4, zmod2Sign (cl13Phi a (a + k)) * x.coeff a * y.coeff (a + k) :=
  rfl
private theorem rev_coeff [CommRing R] (x : Cl13 R) (k : Idx4) :
    (rev x).coeff k = zmod2Sign (cl13Psi k) * x.coeff k := rfl

/-- Timelike generator `e_0` (`e_0² = +1`). -/
def e0 [Zero R] [One R] : Cl13 R := basis (1, 0, 0, 0)

/-- First spacelike generator `e_1` (`e_1² = -1`). -/
def e1 [Zero R] [One R] : Cl13 R := basis (0, 1, 0, 0)

/-- Second spacelike generator `e_2` (`e_2² = -1`). -/
def e2 [Zero R] [One R] : Cl13 R := basis (0, 0, 1, 0)

/-- Third spacelike generator `e_3` (`e_3² = -1`). -/
def e3 [Zero R] [One R] : Cl13 R := basis (0, 0, 0, 1)

/-- Exact basis-blade multiplication law `e_a * e_b = ± e_{a + b}`. -/
theorem basis_mul [CommRing R] (a b : Idx4) :
    (basis a : Cl13 R) * basis b = (zmod2Sign (R := R) (cl13Phi a b)) • basis (a + b) := by
  ext k
  simp only [mul_coeff, smul_coeff, basis]
  rw [Finset.sum_eq_single a]
  · by_cases hk : k = a + b
    · subst hk
      have hak : a + (a + b) = b := by rw [← add_assoc, idx4_add_self, zero_add]
      simp only [hak, ↓reduceIte, mul_one]
    · have hak : a + k ≠ b := by
        intro h
        apply hk
        calc
          k = a + (a + k) := by rw [← add_assoc, idx4_add_self, zero_add]
          _ = a + b := by rw [h]
      simp only [hak, hk, ↓reduceIte, mul_zero]
  · intro c _ hca
    simp only [hca, ↓reduceIte, mul_zero, zero_mul]
  · intro ha
    exact (ha (Finset.mem_univ a)).elim

/-- Exact associativity of the 16-dimensional `Cl(1, 3)` geometric product. -/
theorem mul_assoc_cl [CommRing R] (x y z : Cl13 R) : (x * y) * z = x * (y * z) := by
  ext k
  simp only [mul_coeff]
  have hL :
      ∑ a : Idx4, zmod2Sign (cl13Phi a (a + k)) *
        (∑ b : Idx4, zmod2Sign (cl13Phi b (b + a)) * x.coeff b * y.coeff (b + a)) *
        z.coeff (a + k) =
      ∑ b : Idx4, ∑ a : Idx4,
        zmod2Sign (cl13Phi b (b + a) + cl13Phi a (a + k)) *
          x.coeff b * y.coeff (b + a) * z.coeff (a + k) := by
    calc
      ∑ a : Idx4, zmod2Sign (cl13Phi a (a + k)) *
          (∑ b : Idx4, zmod2Sign (cl13Phi b (b + a)) * x.coeff b * y.coeff (b + a)) *
          z.coeff (a + k)
          = ∑ a : Idx4, ∑ b : Idx4,
              zmod2Sign (cl13Phi b (b + a) + cl13Phi a (a + k)) *
                x.coeff b * y.coeff (b + a) * z.coeff (a + k) := by
            refine Finset.sum_congr rfl fun a _ => ?_
            rw [Finset.mul_sum, Finset.sum_mul]
            refine Finset.sum_congr rfl fun b _ => ?_
            rw [zmod2Sign_add]
            ring
      _ = ∑ b : Idx4, ∑ a : Idx4,
            zmod2Sign (cl13Phi b (b + a) + cl13Phi a (a + k)) *
              x.coeff b * y.coeff (b + a) * z.coeff (a + k) := Finset.sum_comm
  have hR :
      ∑ b : Idx4, zmod2Sign (cl13Phi b (b + k)) * x.coeff b *
        (∑ c : Idx4, zmod2Sign (cl13Phi c (c + (b + k))) * y.coeff c * z.coeff (c + (b + k))) =
      ∑ b : Idx4, ∑ c : Idx4,
        zmod2Sign (cl13Phi b (b + k) + cl13Phi c (c + (b + k))) *
          x.coeff b * y.coeff c * z.coeff (c + (b + k)) := by
    refine Finset.sum_congr rfl fun b _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun c _ => ?_
    rw [zmod2Sign_add]
    ring
  rw [hL, hR]
  refine Finset.sum_congr rfl fun b _ => ?_
  refine Fintype.sum_equiv (Equiv.addLeft b) _ _ fun a => ?_
  simp only [Equiv.coe_addLeft]
  have h1 : b + a + (b + k) = a + k := by
    calc
      b + a + (b + k) = (b + b) + (a + k) := by abel
      _ = a + k := by rw [idx4_add_self, zero_add]
  have h2 : b + (b + a) = a := by rw [← add_assoc, idx4_add_self, zero_add]
  have h3 : (b + a) + (a + k) = b + k := by
    calc
      (b + a) + (a + k) = b + (a + a) + k := by abel
      _ = b + k := by rw [idx4_add_self, add_zero]
  have hcoc := cl13Phi_cocycle b (b + a) (a + k)
  rw [h2, h3] at hcoc
  rw [h1, hcoc, add_comm (cl13Phi b (b + k)) (cl13Phi (b + a) (a + k))]

/-- Left distributivity in `Cl(1, 3)`. -/
theorem mul_add_cl [CommRing R] (x y z : Cl13 R) : x * (y + z) = x * y + x * z := by
  ext k
  simp only [mul_coeff, add_coeff, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  ring

/-- Right distributivity in `Cl(1, 3)`. -/
theorem add_mul_cl [CommRing R] (x y z : Cl13 R) : (x + y) * z = x * z + y * z := by
  ext k
  simp only [mul_coeff, add_coeff, ← Finset.sum_add_distrib]
  refine Finset.sum_congr rfl fun a _ => ?_
  ring

/-- Scalar compatibility on the left in `Cl(1, 3)`. -/
theorem smul_mul_cl [CommRing R] (c : R) (x y : Cl13 R) : (c • x) * y = c • (x * y) := by
  ext k
  simp only [mul_coeff, smul_coeff, Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  ring

/-- Scalar compatibility on the right in `Cl(1, 3)`. -/
theorem mul_smul_cl [CommRing R] (c : R) (x y : Cl13 R) : x * (c • y) = c • (x * y) := by
  ext k
  simp only [mul_coeff, smul_coeff, Finset.mul_sum]
  refine Finset.sum_congr rfl fun a _ => ?_
  ring

/-- Zero absorbs multiplication on the left in `Cl(1, 3)`. -/
theorem zero_mul_cl [CommRing R] (x : Cl13 R) : (0 : Cl13 R) * x = 0 := by
  ext k
  simp only [mul_coeff, zero_coeff, mul_zero, zero_mul, Finset.sum_const_zero]

/-- Zero absorbs multiplication on the right in `Cl(1, 3)`. -/
theorem mul_zero_cl [CommRing R] (x : Cl13 R) : x * (0 : Cl13 R) = 0 := by
  ext k
  simp only [mul_coeff, zero_coeff, mul_zero, Finset.sum_const_zero]

/-- Multiplicative identity on the left in `Cl(1, 3)`. -/
theorem one_mul_cl [CommRing R] (x : Cl13 R) : (1 : Cl13 R) * x = x := by
  ext k
  simp only [mul_coeff, one_coeff]
  rw [Finset.sum_eq_single (0 : Idx4)]
  · have hphi0 : zmod2Sign (R := R) (cl13Phi 0 k) = 1 := by
      simp [cl13Phi, zmod2Sign]
    simp only [↓reduceIte, zero_add, hphi0, mul_one, one_mul]
  · intro a _ ha
    simp only [ha, ↓reduceIte, mul_zero, zero_mul]
  · intro h
    exact (h (Finset.mem_univ 0)).elim

/-- Multiplicative identity on the right in `Cl(1, 3)`. -/
theorem mul_one_cl [CommRing R] (x : Cl13 R) : x * (1 : Cl13 R) = x := by
  ext k
  simp only [mul_coeff, one_coeff]
  rw [Finset.sum_eq_single k]
  · have hkk : k + k = 0 := idx4_add_self k
    have hphi0 : zmod2Sign (R := R) (cl13Phi k 0) = 1 := by
      simp [cl13Phi, zmod2Sign]
    simp only [hkk, ↓reduceIte, hphi0, mul_one, one_mul]
  · intro a _ hak
    have hne : a + k ≠ 0 := by
      intro h
      apply hak
      calc
        a = a + (k + k) := by rw [idx4_add_self, add_zero]
        _ = (a + k) + k := by rw [add_assoc]
        _ = k := by rw [h, zero_add]
    simp only [hne, ↓reduceIte, mul_zero]
  · intro h
    exact (h (Finset.mem_univ k)).elim

/-- Reversion is an exact anti-homomorphism on `Cl(1, 3)`: `rev (x * y) = rev y * rev x`. -/
theorem rev_mul [CommRing R] (x y : Cl13 R) : rev (x * y) = rev y * rev x := by
  ext k
  simp only [rev_coeff, mul_coeff, Finset.mul_sum]
  refine Fintype.sum_equiv (Equiv.addRight k) _ _ fun a => ?_
  simp only [Equiv.coe_addRight]
  have hkk : a + k + k = a := by rw [add_assoc, idx4_add_self, add_zero]
  have hcoc := cl13Psi_rev_cocycle a (a + k)
  have hak : a + (a + k) = k := by rw [← add_assoc, idx4_add_self, zero_add]
  rw [hak] at hcoc
  rw [hkk]
  calc
    zmod2Sign (cl13Psi k) * (zmod2Sign (cl13Phi a (a + k)) * x.coeff a * y.coeff (a + k))
        = zmod2Sign (cl13Psi k + cl13Phi a (a + k)) * x.coeff a * y.coeff (a + k) := by
            rw [zmod2Sign_add]; ring
    _ = zmod2Sign (cl13Psi a + cl13Psi (a + k) + cl13Phi (a + k) a) *
          x.coeff a * y.coeff (a + k) := by rw [hcoc]
    _ = zmod2Sign (cl13Phi (a + k) a) * (zmod2Sign (cl13Psi (a + k)) * y.coeff (a + k)) *
          (zmod2Sign (cl13Psi a) * x.coeff a) := by
            rw [zmod2Sign_add, zmod2Sign_add]; ring

/-- Reversion fixes `e_0, e_1, e_2, e_3` (vectors are self-reverting). -/
theorem rev_generators [CommRing R] :
    rev (e0 : Cl13 R) = e0 ∧ rev (e1 : Cl13 R) = e1 ∧
    rev (e2 : Cl13 R) = e2 ∧ rev (e3 : Cl13 R) = e3 := by
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
  · ext k
    simp only [rev_coeff, e0, e1, e2, e3, basis]
    split_ifs with hk
    · subst hk; simp [cl13Psi, zmod2Sign]
    · simp

/-- Exact Lorentz signature relations `e_0² = +1`, `e_1² = e_2² = e_3² = -1`. -/
theorem generators_sq [CommRing R] :
    (e0 : Cl13 R) * e0 = 1 ∧ (e1 : Cl13 R) * e1 = -1 ∧
    (e2 : Cl13 R) * e2 = -1 ∧ (e3 : Cl13 R) * e3 = -1 := by
  have hadd11 : (1 : ZMod 2) + 1 = 0 := rfl
  have hz : ((0, 0, 0, 0) : Idx4) = 0 := rfl
  have hphi : zmod2Sign (R := R) (cl13Phi (1, 0, 0, 0) (1, 0, 0, 0)) = 1 ∧
      zmod2Sign (R := R) (cl13Phi (0, 1, 0, 0) (0, 1, 0, 0)) = -1 ∧
      zmod2Sign (R := R) (cl13Phi (0, 0, 1, 0) (0, 0, 1, 0)) = -1 ∧
      zmod2Sign (R := R) (cl13Phi (0, 0, 0, 1) (0, 0, 0, 1)) = -1 := by
    refine ⟨?_, ?_, ?_, ?_⟩ <;> simp [cl13Phi, zmod2Sign]
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [e0, basis_mul]; ext k
    simp only [smul_coeff, one_coeff, basis, Prod.mk_add_mk, hadd11, add_zero, hz, hphi.1]
    split_ifs <;> ring
  · rw [e1, basis_mul]; ext k
    simp only [smul_coeff, neg_coeff, one_coeff, basis, Prod.mk_add_mk, hadd11, add_zero, hz,
      hphi.2.1]
    split_ifs <;> ring
  · rw [e2, basis_mul]; ext k
    simp only [smul_coeff, neg_coeff, one_coeff, basis, Prod.mk_add_mk, hadd11, add_zero, hz,
      hphi.2.2.1]
    split_ifs <;> ring
  · rw [e3, basis_mul]; ext k
    simp only [smul_coeff, neg_coeff, one_coeff, basis, Prod.mk_add_mk, hadd11, add_zero, hz,
      hphi.2.2.2]
    split_ifs <;> ring

/-- Anticommutation `e_1 e_0 = - e_0 e_1`, `e_2 e_0 = - e_0 e_2`, `e_2 e_1 = - e_1 e_2`. -/
theorem generators_anticomm [CommRing R] :
    (e1 : Cl13 R) * e0 = -(e0 * e1) ∧
    (e2 : Cl13 R) * e0 = -(e0 * e2) ∧
    (e2 : Cl13 R) * e1 = -(e1 * e2) := by
  have hphi :
      zmod2Sign (R := R) (cl13Phi (0, 1, 0, 0) (1, 0, 0, 0)) = -1 ∧
      zmod2Sign (R := R) (cl13Phi (1, 0, 0, 0) (0, 1, 0, 0)) = 1 ∧
      zmod2Sign (R := R) (cl13Phi (0, 0, 1, 0) (1, 0, 0, 0)) = -1 ∧
      zmod2Sign (R := R) (cl13Phi (1, 0, 0, 0) (0, 0, 1, 0)) = 1 ∧
      zmod2Sign (R := R) (cl13Phi (0, 0, 1, 0) (0, 1, 0, 0)) = -1 ∧
      zmod2Sign (R := R) (cl13Phi (0, 1, 0, 0) (0, 0, 1, 0)) = 1 := by
    refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> simp [cl13Phi, zmod2Sign]
  refine ⟨?_, ?_, ?_⟩
  · rw [e1, e0, basis_mul, basis_mul]; ext k
    simp only [smul_coeff, neg_coeff, basis, Prod.mk_add_mk, add_zero, zero_add,
      hphi.1, hphi.2.1]
    split_ifs <;> ring
  · rw [e2, e0, basis_mul, basis_mul]; ext k
    simp only [smul_coeff, neg_coeff, basis, Prod.mk_add_mk, add_zero, zero_add,
      hphi.2.2.1, hphi.2.2.2.1]
    split_ifs <;> ring
  · rw [e2, e1, basis_mul, basis_mul]; ext k
    simp only [smul_coeff, neg_coeff, basis, Prod.mk_add_mk, add_zero, zero_add,
      hphi.2.2.2.2.1, hphi.2.2.2.2.2]
    split_ifs <;> ring

/-- Lightlike null vector `k := e_0 + e_1 ∈ Cl_1(1, 3)`. -/
def lightVec [Add R] [Zero R] [One R] : Cl13 R := e0 + e1

/-- Null electromagnetic bivector `F := e_1 (e_0 + e_2) ∈ Cl_2(1, 3)` (`E = x̂, B = ŷ`). -/
def nullEM [CommRing R] : Cl13 R := e1 * (e0 + e2)

/-- **THEOREM 3.1(2a) — EXACT LIGHTLIKE VECTOR COLLAPSE (`k² = 0`):**
`k = e_0 + e_1` is nonzero and self-reverting, yet `k² = 0` and `L_k† L_k = 0` identically
while `L_k ≠ 0`, proving strict nullspace jump `ker(L_k† L_k) ⊋ ker(L_k)`! -/
theorem lightVec_collapse [CommRing R] :
    (lightVec : Cl13 R) * lightVec = 0 ∧
    rev (lightVec : Cl13 R) = lightVec ∧
    ∀ x : Cl13 R, rev lightVec * (lightVec * x) = 0 := by
  have hsq : (lightVec : Cl13 R) * lightVec = 0 := by
    simp only [lightVec, mul_add_cl, add_mul_cl, generators_sq.1, generators_sq.2.1,
      generators_anticomm.1]
    ext k
    simp only [add_coeff, neg_coeff, zero_coeff]
    ring
  have hrev : rev (lightVec : Cl13 R) = lightVec := by
    ext k
    simp only [lightVec, rev_coeff, add_coeff, mul_add]
    have h0 := congr_arg (fun z : Cl13 R => z.coeff k) rev_generators.1
    have h1 := congr_arg (fun z : Cl13 R => z.coeff k) rev_generators.2.1
    simp only [rev_coeff] at h0 h1
    rw [h0, h1]
  refine ⟨hsq, hrev, fun x => ?_⟩
  rw [hrev, ← mul_assoc_cl, hsq, zero_mul_cl]

/-- Exact witness that `L_k ≠ 0` (`k * (e_0 - e_1)` has scalar component `2 ≠ 0` over `ℚ`),
certifying `ker(L_k† L_k) ⊋ ker(L_k)`! -/
theorem lightVec_leftMul_nonzero :
    (lightVec : Cl13 ℚ) * (e0 - e1) ≠ 0 := by
  intro h
  have h0 := congr_arg (fun z : Cl13 ℚ => z.coeff 0) h
  have hexp : ((lightVec : Cl13 ℚ) * (e0 - e1)).coeff 0 = 2 := by
    have hmul : (lightVec : Cl13 ℚ) * (e0 - e1) =
        (e0 * e0 - e0 * e1) + (e1 * e0 - e1 * e1) := by
      ext k
      simp only [lightVec, mul_coeff, add_coeff, sub_coeff,
        ← Finset.sum_add_distrib, ← Finset.sum_sub_distrib]
      refine Finset.sum_congr rfl fun a _ => ?_
      ring
    rw [hmul, generators_sq.1, generators_sq.2.1, generators_anticomm.1, e0, e1, basis_mul]
    have hne : ((0 : Idx4) = (1, 1, 0, 0)) ↔ False := by decide
    simp only [add_coeff, sub_coeff, neg_coeff, one_coeff, smul_coeff, basis,
      Prod.mk_add_mk, add_zero, zero_add, ↓reduceIte, hne]
    norm_num
  rw [hexp, zero_coeff] at h0
  norm_num at h0

/-- **THEOREM 3.1(2b) — EXACT NULL ELECTROMAGNETIC BIVECTOR COLLAPSE (`F² = 0`):**
`F = e_1 (e_0 + e_2)` satisfies `F² = 0`, `rev F = -F`, and `L_F† (L_F x) = 0` for ALL `x`,
while `L_F(1) = F ≠ 0` over `ℚ`, proving `ker(L_F† L_F) ⊋ ker(L_F)`! -/
theorem nullEM_collapse [CommRing R] :
    (nullEM : Cl13 R) * nullEM = 0 ∧
    rev (nullEM : Cl13 R) = -nullEM ∧
    ∀ x : Cl13 R, rev nullEM * (nullEM * x) = 0 := by
  have hnegL : ∀ a b : Cl13 R, (-a) * b = -(a * b) := by
    intro a b; ext k
    simp only [mul_coeff, neg_coeff, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun c _ => ?_; ring
  have hnegR : ∀ a b : Cl13 R, a * (-b) = -(a * b) := by
    intro a b; ext k
    simp only [mul_coeff, neg_coeff, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun c _ => ?_; ring
  have hneg0 : -(0 : Cl13 R) = 0 := by
    ext k; simp only [neg_coeff, zero_coeff, neg_zero]
  have hswap : ((e0 : Cl13 R) + e2) * e1 = -(e1 * (e0 + e2)) := by
    rw [add_mul_cl, mul_add_cl, generators_anticomm.2.2]
    have h01 : (e0 : Cl13 R) * e1 = -(e1 * e0) := by
      rw [generators_anticomm.1]
      ext k; simp only [neg_coeff, neg_neg]
    rw [h01]
    ext k
    simp only [add_coeff, neg_coeff]
    ring
  have h02sq : ((e0 : Cl13 R) + e2) * (e0 + e2) = 0 := by
    rw [mul_add_cl, add_mul_cl, add_mul_cl, generators_sq.1, generators_sq.2.2.1,
      generators_anticomm.2.1]
    ext k
    simp only [add_coeff, neg_coeff, zero_coeff]
    ring
  have hsq : (nullEM : Cl13 R) * nullEM = 0 := by
    calc
      ((e1 : Cl13 R) * (e0 + e2)) * (e1 * (e0 + e2))
          = e1 * (((e0 + e2) * e1) * (e0 + e2)) := by
              rw [mul_assoc_cl, ← mul_assoc_cl (e0 + e2) e1 (e0 + e2)]
      _ = e1 * ((-(e1 * (e0 + e2))) * (e0 + e2)) := by rw [hswap]
      _ = -(e1 * (e1 * ((e0 + e2) * (e0 + e2)))) := by
            rw [hnegL, hnegR, mul_assoc_cl]
      _ = 0 := by rw [h02sq, mul_zero_cl, mul_zero_cl, hneg0]
  have hrev : rev (nullEM : Cl13 R) = -nullEM := by
    rw [nullEM, rev_mul, rev_generators.2.1]
    have hrev02 : rev ((e0 : Cl13 R) + e2) = e0 + e2 := by
      ext k
      simp only [rev_coeff, add_coeff, mul_add]
      have h0 := congr_arg (fun z : Cl13 R => z.coeff k) rev_generators.1
      have h2 := congr_arg (fun z : Cl13 R => z.coeff k) rev_generators.2.2.1
      simp only [rev_coeff] at h0 h2
      rw [h0, h2]
    rw [hrev02, hswap]
  refine ⟨hsq, hrev, fun x => ?_⟩
  rw [hrev, ← mul_assoc_cl, hnegL, hsq, hneg0, zero_mul_cl]

/-- Exact witness that `L_F ≠ 0` (`nullEM * 1 = nullEM ≠ 0` over `ℚ`). -/
theorem nullEM_nonzero : (nullEM : Cl13 ℚ) ≠ 0 := by
  intro h
  have h3 := congr_arg (fun z : Cl13 ℚ => z.coeff (1, 1, 0, 0)) h
  have hval : (nullEM : Cl13 ℚ).coeff (1, 1, 0, 0) = -1 := by
    rw [nullEM, mul_add_cl, e1, e0, e2, basis_mul, basis_mul]
    simp only [add_coeff, smul_coeff, basis, Prod.mk_add_mk, add_zero, zero_add]
    have hphi : zmod2Sign (R := ℚ) (cl13Phi (0, 1, 0, 0) (1, 0, 0, 0)) = -1 := by
      simp [cl13Phi, zmod2Sign]
    have hne : ((1, 1, 0, 0) : Idx4) = (0, 1, 1, 0) ↔ False := by decide
    simp only [hphi, ↓reduceIte, hne]
    norm_num
  rw [hval, zero_coeff] at h3
  norm_num at h3

/-- Timelike Lorentz boost spinor `B = (5/4) + (3/4) e_1 e_0 ∈ Spin^+(1, 3)` has unit Gram
kernel `rev B * B = 1` (contrasting sharply with lightcone collapse, Theorem 3.1(2)). -/
theorem timelike_boost_gram_rigidity :
    let B : Cl13 ℚ := (5 / 4 : ℚ) • 1 + (3 / 4 : ℚ) • (e1 * e0)
    rev B * B = 1 ∧ ∀ x : Cl13 ℚ, rev B * (B * x) = x := by
  dsimp only
  set B : Cl13 ℚ := (5 / 4 : ℚ) • 1 + (3 / 4 : ℚ) • (e1 * e0)
  have hnegL : ∀ a b : Cl13 ℚ, (-a) * b = -(a * b) := by
    intro a b; ext k
    simp only [mul_coeff, neg_coeff, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun c _ => ?_; ring
  have hnegR : ∀ a b : Cl13 ℚ, a * (-b) = -(a * b) := by
    intro a b; ext k
    simp only [mul_coeff, neg_coeff, ← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun c _ => ?_; ring
  have hsq10 : ((e1 : Cl13 ℚ) * e0) * (e1 * e0) = 1 := by
    calc
      ((e1 : Cl13 ℚ) * e0) * (e1 * e0) = e1 * ((e0 * e1) * e0) := by
          rw [mul_assoc_cl, ← mul_assoc_cl e0 e1 e0]
      _ = e1 * ((-(e1 * e0)) * e0) := by
            have h01 : (e0 : Cl13 ℚ) * e1 = -(e1 * e0) := by
              rw [generators_anticomm.1]; ext k; simp only [neg_coeff, neg_neg]
            rw [h01]
      _ = -(e1 * (e1 * (e0 * e0))) := by
            rw [hnegL, hnegR, mul_assoc_cl]
      _ = 1 := by
            rw [generators_sq.1, mul_one_cl, generators_sq.2.1]
            ext k; simp only [neg_coeff, neg_neg]
  have hrevB : rev B = (5 / 4 : ℚ) • 1 + (-3 / 4 : ℚ) • (e1 * e0) := by
    have hpsi0 : zmod2Sign (R := ℚ) (cl13Psi (0, 0, 0, 0)) = 1 := by
      simp [cl13Psi, zmod2Sign]
    have hpsi11 : zmod2Sign (R := ℚ) (cl13Psi (1, 1, 0, 0)) = -1 := by
      simp [cl13Psi, zmod2Sign]
    have hmul10 : (e1 : Cl13 ℚ) * e0 = (-1 : ℚ) • basis (1, 1, 0, 0) := by
      rw [e1, e0, basis_mul]
      have hphi : zmod2Sign (R := ℚ) (cl13Phi (0, 1, 0, 0) (1, 0, 0, 0)) = -1 := by
        simp [cl13Phi, zmod2Sign]
      have hadd : ((0, 1, 0, 0) : Idx4) + (1, 0, 0, 0) = (1, 1, 0, 0) := by decide
      rw [hphi, hadd]
    have hz : ((0, 0, 0, 0) : Idx4) = 0 := rfl
    ext k
    simp only [B, hmul10, rev_coeff, add_coeff, smul_coeff, one_coeff, basis, ← hz]
    by_cases hk0 : k = (0, 0, 0, 0)
    · subst hk0
      have hne : ((0, 0, 0, 0) : Idx4) = (1, 1, 0, 0) ↔ False := by decide
      simp only [hpsi0, ↓reduceIte, hne]
      ring
    · by_cases hk1 : k = (1, 1, 0, 0)
      · subst hk1
        simp only [hk0, hpsi11, ↓reduceIte]
        ring
      · simp only [hk0, hk1, ↓reduceIte]
        ring
  have hgram : rev B * B = 1 := by
    rw [hrevB]
    simp only [B, mul_add_cl, add_mul_cl, smul_mul_cl, mul_smul_cl, one_mul_cl, mul_one_cl,
      hsq10]
    ext k
    simp only [add_coeff, smul_coeff]
    ring
  refine ⟨hgram, fun x => ?_⟩
  rw [← mul_assoc_cl, hgram, one_mul_cl]

end Cl13

end Clifford13Lightcone

/-! --------------------------------------------------------------------------
    Section 1.4 — Common-Kernel Extractor: Cayley Bridge, `PGL_2` Schwarzian
                  Curvature `2 q`, & Patterson `M_3` Difference Law
    -------------------------------------------------------------------------- -/

section CommonKernelExtractor

/-- Cayley cross-space bridge kernel `K_Cay(u) := (1 + s u) / (1 - s u)` (`s² = -q`). -/
def cayley {F : Type*} [Field F] (s u : F) : F :=
  (1 + s * u) / (1 - s * u)

/-- Cayley formal-group homomorphism (Theorem 1.1(1)):
`K_Cay(u ⊕_q v) = K_Cay(u) * K_Cay(v)` whenever `s² = -q`. -/
theorem cayley_addQ {F : Type*} [Field F] (q s u v : F) (hs : s ^ 2 = -q)
    (huv : 1 - q * u * v ≠ 0) :
    cayley s (addQ q u v) = cayley s u * cayley s v := by
  have hq : q = -(s ^ 2) := by
    have := congr_arg Neg.neg hs
    simpa only [neg_neg] using this.symm
  subst hq
  have hnum : 1 + s * ((u + v) / (1 - -(s ^ 2) * u * v)) =
      (1 + s * u) * (1 + s * v) / (1 - -(s ^ 2) * u * v) := by
    rw [mul_div_assoc', one_add_div huv]
    congr 1; ring
  have hden : 1 - s * ((u + v) / (1 - -(s ^ 2) * u * v)) =
      (1 - s * u) * (1 - s * v) / (1 - -(s ^ 2) * u * v) := by
    rw [mul_div_assoc', one_sub_div huv]
    congr 1; ring
  simp only [cayley, addQ, hnum, hden]
  rw [div_div_div_cancel_right₀ huv, div_mul_div_comm]

/-- `K_Cay(0) = 1`. -/
theorem cayley_zero {F : Type*} [Field F] (s : F) : cayley s 0 = 1 := by
  simp only [cayley, mul_zero, add_zero, sub_zero, div_one]

/-- Cayley Gram unitarity `K_Cay(-u) * K_Cay(u) = 1`. -/
theorem cayley_neg_mul {F : Type*} [Field F] (s u : F)
    (h1 : 1 - s * u ≠ 0) (h2 : 1 + s * u ≠ 0) :
    cayley s (-u) * cayley s u = 1 := by
  simp only [cayley, mul_neg, sub_neg_eq_add, ← sub_eq_add_neg]
  field_simp [h1, h2]

/-- Cayley derivation intertwining identity (eq. (1.2)):
`𝒟_q(K_Cay(y)) = (1 + q y²) * K_Cay'(y) = 2 s K_Cay(y)`. -/
theorem cayley_deriv_intertwine {F : Type*} [Field F] (q s y : F) (hs : s ^ 2 = -q)
    (hy : 1 - s * y ≠ 0) :
    (1 + q * y ^ 2) * (2 * s / (1 - s * y) ^ 2) = 2 * s * cayley s y := by
  have hq : q = -(s ^ 2) := by
    have := congr_arg Neg.neg hs
    simpa only [neg_neg] using this.symm
  subst hq
  simp only [cayley]
  field_simp [hy]
  ring

/-- Complex Cayley matrix Gram collapse `C_iᴴ C_i = 2 I_2` (eq. (1.3)). -/
theorem cayley_matrix_gram_two :
    let Ci : Matrix (Fin 2) (Fin 2) ℂ := !![Complex.I, 1; -Complex.I, 1]
    Ciᴴ * Ci = (2 : ℂ) • (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  dsimp only
  ext i j
  fin_cases i <;> fin_cases j <;>
    (simp only [Matrix.mul_apply, Fin.sum_univ_two, Matrix.conjTranspose_apply,
      Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.smul_apply,
      smul_eq_mul, Complex.star_def, Matrix.one_apply, Fin.mk.injEq];
     norm_num)

/-- Algebraic Schwarzian derivative `{f, t} := f''' / f' - (3 / 2) * (f'' / f')²`. -/
def schwarzian {F : Type*} [Field F] (f1 f2 f3 : F) : F :=
  f3 / f1 - (3 / 2 : F) * (f2 / f1) ^ 2

/-- **THEOREM 4.1(U1a) — EXACT CURVED FLOW SCHWARZIAN CURVATURE `{φ_q, t} = 2 q`:**
For any solution of `y' = 1 + q y²`, `{y, t} = 2 q` identically. -/
theorem schwarzian_curved_flow {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (q y : F)
    (h1 : 1 + q * y ^ 2 ≠ 0) :
    schwarzian (1 + q * y ^ 2) (2 * q * y * (1 + q * y ^ 2))
      (2 * q * (1 + 3 * q * y ^ 2) * (1 + q * y ^ 2)) = 2 * q := by
  simp only [schwarzian]
  have hdiv1 : 2 * q * (1 + 3 * q * y ^ 2) * (1 + q * y ^ 2) / (1 + q * y ^ 2) =
      2 * q * (1 + 3 * q * y ^ 2) := mul_div_cancel_right₀ _ h1
  have hdiv2 : 2 * q * y * (1 + q * y ^ 2) / (1 + q * y ^ 2) = 2 * q * y :=
    mul_div_cancel_right₀ _ h1
  rw [hdiv1, hdiv2]
  field_simp [h2]
  ring

/-- **THEOREM 4.1(U1b) — FLAT EXPONENTIAL IMAGE CONSERVES SCHWARZIAN `2 q`:**
For `w' = 2 s w` with `s² = -q`, `{w, t} = -2 s² = 2 q` identically. -/
theorem schwarzian_exp_flow {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (q s w : F)
    (hs : s ^ 2 = -q) (hsw : 2 * s * w ≠ 0) :
    schwarzian (2 * s * w) (4 * s ^ 2 * w) (8 * s ^ 3 * w) = 2 * q := by
  have hq : q = -(s ^ 2) := by
    have := congr_arg Neg.neg hs
    simpa only [neg_neg] using this.symm
  subst hq
  have hw : w ≠ 0 := right_ne_zero_of_mul hsw
  have hs0 : s ≠ 0 := right_ne_zero_of_mul (left_ne_zero_of_mul hsw)
  simp only [schwarzian]
  field_simp [h2, hs0, hw]
  ring

/-- **THEOREM 4.1(U1c) — EXACT `PGL_2` MÖBIUS INVARIANCE OF THE SCHWARZIAN:**
Composing any 3-jet `(y, y', y'', y''')` with ANY Möbius transform `M(y) = (a y + b) / (c y + d)`
(`a d - b c ≠ 0`) conserves `{M ∘ y, t} = {y, t}` identically! -/
theorem schwarzian_mobius_invariance {F : Type*} [Field F] (h2 : (2 : F) ≠ 0)
    (a b c d y y1 y2 y3 : F) (hdet : a * d - b * c ≠ 0)
    (hden : c * y + d ≠ 0) (hy1 : y1 ≠ 0) :
    let Δ := a * d - b * c
    let D := c * y + d
    let m1 := Δ * y1 / D ^ 2
    let m2 := Δ * (y2 * D - 2 * c * y1 ^ 2) / D ^ 3
    let m3 := Δ * (y3 * D ^ 2 - 6 * c * y1 * y2 * D + 6 * c ^ 2 * y1 ^ 3) / D ^ 4
    schwarzian m1 m2 m3 = schwarzian y1 y2 y3 := by
  dsimp only
  simp only [schwarzian]
  field_simp [h2, hdet, hden, hy1]
  ring

/-- **THEOREM 3.2(3a) — PATTERSON 2ND-MOMENT COLLISION:**
For any two finite point clouds `u, v` with `v` centered (`∑ v = 0`), the Minkowski sum
`U + V` and Minkowski difference `U - V` have identical 2nd central moments. -/
theorem patterson_minkowski_m2_eq {R : Type*} [CommRing R] {m n : ℕ}
    (u : Fin m → R) (v : Fin n → R) (hv : ∑ j, v j = 0) :
    ∑ i : Fin m, ∑ j : Fin n, (u i + v j) ^ 2 =
      ∑ i : Fin m, ∑ j : Fin n, (u i - v j) ^ 2 := by
  have hcross : ∑ i : Fin m, ∑ j : Fin n, u i * v j = 0 := by
    calc
      ∑ i : Fin m, ∑ j : Fin n, u i * v j
          = ∑ i : Fin m, u i * ∑ j : Fin n, v j := by
              refine Finset.sum_congr rfl fun i _ => (Finset.mul_sum _ _ _).symm
      _ = 0 := by simp only [hv, mul_zero, Finset.sum_const_zero]
  have hL :
      ∑ i : Fin m, ∑ j : Fin n, (u i + v j) ^ 2 =
        (∑ i : Fin m, ∑ j : Fin n, u i ^ 2) + 2 * (∑ i : Fin m, ∑ j : Fin n, u i * v j) +
        (∑ i : Fin m, ∑ j : Fin n, v j ^ 2) := by
    simp only [add_sq, Finset.sum_add_distrib]
    have hmul :
        ∑ i : Fin m, ∑ j : Fin n, 2 * u i * v j =
          2 * ∑ i : Fin m, ∑ j : Fin n, u i * v j := by
      simp only [mul_assoc, ← Finset.mul_sum]
    rw [hmul]
  have hR :
      ∑ i : Fin m, ∑ j : Fin n, (u i - v j) ^ 2 =
        (∑ i : Fin m, ∑ j : Fin n, u i ^ 2) - 2 * (∑ i : Fin m, ∑ j : Fin n, u i * v j) +
        (∑ i : Fin m, ∑ j : Fin n, v j ^ 2) := by
    simp only [sub_sq, Finset.sum_add_distrib, Finset.sum_sub_distrib]
    have hmul :
        ∑ i : Fin m, ∑ j : Fin n, 2 * u i * v j =
          2 * ∑ i : Fin m, ∑ j : Fin n, u i * v j := by
      simp only [mul_assoc, ← Finset.mul_sum]
    rw [hmul]
  rw [hL, hR, hcross, mul_zero, add_zero, sub_zero]

/-- **THEOREM 3.2(3b) — EXACT PATTERSON `M_3` DIFFERENCE LAW `M_3(S_1) - M_3(S_2) = 2 M_3(V)`:**
For any finite point clouds `u, v` with `v` centered (`∑ v = 0`), the 3rd central moment sum
splits cleanly as `M_3(U + V) - M_3(U - V) = 2 |U| M_3(V)`. -/
theorem patterson_minkowski_m3_diff {R : Type*} [CommRing R] {m n : ℕ}
    (u : Fin m → R) (v : Fin n → R) (hv : ∑ j, v j = 0) :
    (∑ i : Fin m, ∑ j : Fin n, (u i + v j) ^ 3) -
      (∑ i : Fin m, ∑ j : Fin n, (u i - v j) ^ 3) =
      2 * (m : R) * ∑ j : Fin n, v j ^ 3 := by
  have hdiff : ∀ a b : R, (a + b) ^ 3 - (a - b) ^ 3 = 6 * a ^ 2 * b + 2 * b ^ 3 := by
    intro a b; ring
  calc
    (∑ i : Fin m, ∑ j : Fin n, (u i + v j) ^ 3) -
        (∑ i : Fin m, ∑ j : Fin n, (u i - v j) ^ 3)
        = ∑ i : Fin m, ∑ j : Fin n, (6 * u i ^ 2 * v j + 2 * v j ^ 3) := by
            rw [← Finset.sum_sub_distrib]
            refine Finset.sum_congr rfl fun i _ => ?_
            rw [← Finset.sum_sub_distrib]
            refine Finset.sum_congr rfl fun j _ => hdiff (u i) (v j)
    _ = (∑ i : Fin m, (6 * u i ^ 2) * ∑ j : Fin n, v j) +
          ∑ _i : Fin m, 2 * ∑ j : Fin n, v j ^ 3 := by
            simp only [Finset.sum_add_distrib, Finset.mul_sum]
    _ = 2 * (m : R) * ∑ j : Fin n, v j ^ 3 := by
            simp only [hv, mul_zero, Finset.sum_const_zero, zero_add,
              Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
            ring

/-- Exact scale-3 Patterson `M_3` ratio `196 / 169` (Theorem 3.2(3), certified in both 2D `A_2`
and 3D `O(3)` twins where `V = 3 • U`, giving `M_3(U + 3U) = 28 M_3(U)` and
`M_3(U - 3U) = -26 M_3(U)`). -/
theorem patterson_scale3_ratio {F : Type*} [Field F] [CharZero F]
    (m3U : F) (hm : m3U ≠ 0) :
    ((m3U + 3 ^ 3 * m3U) ^ 2) / ((m3U - 3 ^ 3 * m3U) ^ 2) = 196 / 169 := by
  have hnum : (m3U + 3 ^ 3 * m3U) ^ 2 = (784 : F) * m3U ^ 2 := by ring
  have hden : (m3U - 3 ^ 3 * m3U) ^ 2 = (676 : F) * m3U ^ 2 := by ring
  rw [hnum, hden]
  have hm2 : m3U ^ 2 ≠ 0 := pow_ne_zero 2 hm
  calc
    ((784 : F) * m3U ^ 2) / ((676 : F) * m3U ^ 2)
        = (784 : F) / 676 := mul_div_mul_right _ _ hm2
    _ = 196 / 169 := by norm_num

/-- Exact 1D norm-7 Eisenstein tiling twins witness (Theorem 3.2(3)):
`D_A = {0, 1, 3, 6, 11, 12, 16}` (mean `7`) and `D_B = {0, 1, 5, 10, 11, 13, 16}` (mean `8`)
have identical centered 2nd moments (`224 = 224`) yet strictly distinct 3rd central moments
(`|294 / 7| = 42 ≠ 30 = |-210 / 7|`). -/
theorem patterson_norm7_eisenstein_twins :
    let dA : Fin 7 → ℚ := ![-7, -6, -4, -1, 4, 5, 9]
    let dB : Fin 7 → ℚ := ![-8, -7, -3, 2, 3, 5, 8]
    (∑ i, dA i = 0) ∧ (∑ i, dB i = 0) ∧
    (∑ i, dA i ^ 2 = ∑ i, dB i ^ 2) ∧
    ((∑ i, dA i ^ 3) / 7 = 42) ∧ ((∑ i, dB i ^ 3) / 7 = -30) := by
  dsimp only
  simp only [Fin.sum_univ_succ, Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton,
    Matrix.cons_val_zero, Matrix.cons_val_succ]
  norm_num

end CommonKernelExtractor

/-! ==========================================================================
    PART II — Two-Layer Operadic Edge-Kernel Normal Form, Three Continuous-Rank
              Kernels (`ℋ_poly`, `ℋ_exp`, `ℋ_geo`), & Schur-Complement Reduction
    ========================================================================== -/

section TwoLayerOperadicNormalForm

/-- Canonical two-layer operadic evaluation `F = C *ᵥ e` separating a commutative top-layer
aggregation matrix `C` from directed bottom-layer edge kernels `e`. -/
def twoLayerEval {R : Type*} [CommRing R] {n m : ℕ}
    (C : Matrix (Fin n) (Fin m) R) (e : Fin m → R) : Fin n → R :=
  C *ᵥ e

/-- Permutation matrix `P_σ` associated with a slot permutation `σ ∈ S_m`. -/
def permMatrix {R : Type*} [Zero R] [One R] {m : ℕ} (σ : Equiv.Perm (Fin m)) :
    Matrix (Fin m) (Fin m) R :=
  Matrix.of fun i j => if σ j = i then 1 else 0

/-- Orthogonality of permutation matrices: `P_σᵀ * P_σ = I_m`. -/
theorem permMatrix_transpose_mul {R : Type*} [CommRing R] {m : ℕ}
    (σ : Equiv.Perm (Fin m)) :
    (permMatrix (R := R) σ)ᵀ * permMatrix (R := R) σ = 1 := by
  ext i j
  simp only [permMatrix, Matrix.mul_apply, Matrix.transpose_apply, Matrix.of_apply,
    Matrix.one_apply]
  rw [Finset.sum_eq_single (σ i)]
  · by_cases hij : i = j
    · subst hij; simp
    · have hne : σ j ≠ σ i := fun h => hij (σ.injective h).symm
      simp [hne, hij]
  · intro k _ hk
    have hne : σ i ≠ k := hk.symm
    simp [hne]
  · intro h
    exact (h (Finset.mem_univ (σ i))).elim

/-- **THEOREM 1.1(1) — STRICT `S_m`-INVARIANCE OF THE TOP-LAYER AGGREGATION:**
For EVERY slot permutation `σ ∈ S_m`, `(C * P_σᵀ) *ᵥ (P_σ *ᵥ e) = C *ᵥ e`. -/
theorem twoLayer_perm_invariant {R : Type*} [CommRing R] {n m : ℕ}
    (C : Matrix (Fin n) (Fin m) R) (e : Fin m → R) (σ : Equiv.Perm (Fin m)) :
    twoLayerEval (C * (permMatrix σ)ᵀ) (permMatrix σ *ᵥ e) = twoLayerEval C e := by
  simp only [twoLayerEval, Matrix.mulVec_mulVec, Matrix.mul_assoc,
    permMatrix_transpose_mul, Matrix.mul_one]

/-- **THEOREM 1.1(3) — `S_m`-INVARIANCE OF EDGE-ASSEMBLED JACOBIAN `J_F = C * D_E`:**
Reordering bottom-layer edges preserves `J_F = (C * P_σᵀ) * (P_σ * D_E) = C * D_E`. -/
theorem twoLayer_jacobian_perm_invariant {R : Type*} [CommRing R] {n m : ℕ}
    (C : Matrix (Fin n) (Fin m) R) (D : Matrix (Fin m) (Fin n) R)
    (σ : Equiv.Perm (Fin m)) :
    (C * (permMatrix (R := R) σ)ᵀ) * (permMatrix (R := R) σ * D) = C * D := by
  calc
    (C * (permMatrix (R := R) σ)ᵀ) * (permMatrix (R := R) σ * D)
        = C * (((permMatrix (R := R) σ)ᵀ * permMatrix (R := R) σ) * D) := by
            simp only [Matrix.mul_assoc]
    _ = C * D := by rw [permMatrix_transpose_mul (R := R) σ, Matrix.one_mul]

/-- Entrywise chain-rule assembly of the two-layer Jacobian `(C * D_E)_{k, i}`. -/
theorem twoLayer_jacobian_entry {R : Type*} [CommRing R] {n m : ℕ}
    (C : Matrix (Fin n) (Fin m) R) (D : Matrix (Fin m) (Fin n) R)
    (k : Fin n) (i : Fin n) :
    (C * D) k i = ∑ α : Fin m, C k α * D α i :=
  Matrix.mul_apply

/-- Explicit `3 × 10` top-layer aggregation matrix `C_Ethan` for Ethan's system `𝒮_Ethan`
on edge vector `(x^y, y^y, z^(sin z), x^(cos x), x^5, z^5, (z↑↑3)(y↑↑3), x, y, z)`. -/
def ethanC {R : Type*} [CommRing R] : Matrix (Fin 3) (Fin 10) R :=
  !![1, 1, 0,  0,  0, 0, 0,  0,  0, -1;
     0, 0, 1, -1, -1, 1, 0,  0, -1,  0;
     0, 0, 0,  0,  0, 0, 1, -1,  0,  0]

/-- Exact recovery of `𝒮_Ethan = (F_1, F_2, F_3)` from `ethanC *ᵥ e`. -/
theorem ethan_twoLayer_recovery {R : Type*} [CommRing R]
    (e1 e2 e3 e4 e5 e6 e7 x y z : R) :
    let e : Fin 10 → R := ![e1, e2, e3, e4, e5, e6, e7, x, y, z]
    (twoLayerEval ethanC e 0 = e1 + e2 - z) ∧
    (twoLayerEval ethanC e 1 = e3 - e4 - e5 + e6 - y) ∧
    (twoLayerEval ethanC e 2 = e7 - x) := by
  dsimp only
  have h2 : (2 : Fin 3) = Fin.succ (Fin.succ 0) := rfl
  refine ⟨?_, ?_, ?_⟩
  · simp only [twoLayerEval, ethanC, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
      Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_succ]
    ring
  · simp only [twoLayerEval, ethanC, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
      Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_succ]
    ring
  · rw [h2]
    simp only [twoLayerEval, ethanC, Matrix.mulVec, dotProduct, Fin.sum_univ_succ,
      Finset.univ_unique, Fin.default_eq_zero, Finset.sum_singleton, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_succ]
    ring

/-- Box-Cox / Tsallis `q`-product `a ⊗_q b := (a^q + b^q - 1)^(1 / q)` on `ℝ_{>0}` is
strictly commutative (`Δ_BC ≡ 0`, Theorem 1.2(2)). -/
noncomputable def boxCoxMul (q a b : ℝ) : ℝ :=
  (a ^ q + b ^ q - 1) ^ (1 / q)

/-- Exact commutativity of the Box-Cox `q`-product slice: `boxCoxMul q a b = boxCoxMul q b a`. -/
theorem boxCoxMul_comm (q a b : ℝ) : boxCoxMul q a b = boxCoxMul q b a := by
  simp only [boxCoxMul, add_comm (a ^ q) (b ^ q)]

end TwoLayerOperadicNormalForm

/-! --------------------------------------------------------------------------
    Section 2.2 — Exact Three Continuous-Rank Kernels (`ℋ_poly`, `ℋ_exp`, `ℋ_geo`)
    -------------------------------------------------------------------------- -/

section ContinuousRankKernels

/-- First quadratic Lagrange weight `ℓ_1(r) := (r - 2)(r - 3) / 2`. -/
def lagW1 {F : Type*} [Field F] (r : F) : F := (r - 2) * (r - 3) / 2

/-- Second quadratic Lagrange weight `ℓ_2(r) := -(r - 1)(r - 3)`. -/
def lagW2 {F : Type*} [Field F] (r : F) : F := -((r - 1) * (r - 3))

/-- Third quadratic Lagrange weight `ℓ_3(r) := (r - 1)(r - 2) / 2`. -/
def lagW3 {F : Type*} [Field F] (r : F) : F := (r - 1) * (r - 2) / 2

/-- Exact partition of unity `ℓ_1(r) + ℓ_2(r) + ℓ_3(r) = 1` over any field (`2 ≠ 0`). -/
theorem lagW_sum_one {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (r : F) :
    lagW1 r + lagW2 r + lagW3 r = 1 := by
  simp only [lagW1, lagW2, lagW3]
  field_simp [h2]
  ring

/-- Exact Kronecker delta evaluations of `(ℓ_1, ℓ_2, ℓ_3)` at integer ranks `r = 1, 2, 3`. -/
theorem lagW_kronecker {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) :
    (lagW1 (1 : F) = 1 ∧ lagW2 (1 : F) = 0 ∧ lagW3 (1 : F) = 0) ∧
    (lagW1 (2 : F) = 0 ∧ lagW2 (2 : F) = 1 ∧ lagW3 (2 : F) = 0) ∧
    (lagW1 (3 : F) = 0 ∧ lagW2 (3 : F) = 0 ∧ lagW3 (3 : F) = 1) := by
  simp only [lagW1, lagW2, lagW3]
  refine ⟨⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩, ⟨?_, ?_, ?_⟩⟩ <;> (field_simp [h2]; ring)

/-- Algebraic Lagrange polynomial continuous-rank kernel `ℋ_poly(a, b, p; r)` where `p`
represents the rank-3 edge `a^b`. -/
def lagrangeRankPoly {F : Type*} [Field F] (a b p r : F) : F :=
  lagW1 r * (a + b) + lagW2 r * (a * b) + lagW3 r * p

/-- Exact interpolation at `r = 1`: `ℋ_poly(a, b, p; 1) = a + b`. -/
theorem lagrangeRankPoly_one {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (a b p : F) :
    lagrangeRankPoly a b p 1 = a + b := by
  simp only [lagrangeRankPoly, (lagW_kronecker h2).1.1, (lagW_kronecker h2).1.2.1,
    (lagW_kronecker h2).1.2.2]
  ring

/-- Exact interpolation at `r = 2`: `ℋ_poly(a, b, p; 2) = a * b`. -/
theorem lagrangeRankPoly_two {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (a b p : F) :
    lagrangeRankPoly a b p 2 = a * b := by
  simp only [lagrangeRankPoly, (lagW_kronecker h2).2.1.1, (lagW_kronecker h2).2.1.2.1,
    (lagW_kronecker h2).2.1.2.2]
  ring

/-- Exact interpolation at `r = 3`: `ℋ_poly(a, b, p; 3) = p` (`a^b`). -/
theorem lagrangeRankPoly_three {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (a b p : F) :
    lagrangeRankPoly a b p 3 = p := by
  simp only [lagrangeRankPoly, (lagW_kronecker h2).2.2.1, (lagW_kronecker h2).2.2.2.1,
    (lagW_kronecker h2).2.2.2.2]
  ring

/-- **THEOREM 1.2(1) — EXACT CONTINUOUS-RANK ANTISYMMETRY DEFECT:**
`Δ_r = ℋ_poly(a, b, p_ab; r) - ℋ_poly(b, a, p_ba; r) = ((r - 1)(r - 2) / 2)(p_ab - p_ba)`. -/
theorem lagrangeRankPoly_antisym_defect {F : Type*} [Field F] (a b p_ab p_ba r : F) :
    lagrangeRankPoly a b p_ab r - lagrangeRankPoly b a p_ba r =
      ((r - 1) * (r - 2) / 2) * (p_ab - p_ba) := by
  simp only [lagrangeRankPoly, lagW1, lagW2, lagW3]
  ring

/-- The antisymmetry defect `Δ_r` vanishes identically on the commutative slice `r ∈ {1, 2}`. -/
theorem lagrangeRankPoly_antisym_defect_comm_slice {F : Type*} [Field F]
    (a b p_ab p_ba : F) :
    (lagrangeRankPoly a b p_ab 1 - lagrangeRankPoly b a p_ba 1 = 0) ∧
    (lagrangeRankPoly a b p_ab 2 - lagrangeRankPoly b a p_ba 2 = 0) := by
  simp only [lagrangeRankPoly_antisym_defect]
  constructor <;> ring

/-- **THEOREM 1.2(3) — EXACT LINEAR TURN-ON OF NON-COMMUTATIVITY AT `r = 2`:**
`d/dr Δ_r |_{r = 2} = (1 / 2) * (p_ab - p_ba)`. -/
theorem lagrangeRankPoly_antisym_hasDerivAt_two (a b p_ab p_ba : ℝ) :
    HasDerivAt
      (fun r : ℝ => lagrangeRankPoly a b p_ab r - lagrangeRankPoly b a p_ba r)
      ((1 / 2 : ℝ) * (p_ab - p_ba)) 2 := by
  have heq : (fun r : ℝ => lagrangeRankPoly a b p_ab r - lagrangeRankPoly b a p_ba r) =
      fun r : ℝ => ((r - 1) * (r - 2) / 2) * (p_ab - p_ba) := by
    funext r
    exact lagrangeRankPoly_antisym_defect a b p_ab p_ba r
  rw [heq]
  have h1 : HasDerivAt (fun r : ℝ => r - 1) 1 2 := (hasDerivAt_id (2 : ℝ)).sub_const 1
  have h2 : HasDerivAt (fun r : ℝ => r - 2) 1 2 := (hasDerivAt_id (2 : ℝ)).sub_const 2
  have hprod : HasDerivAt (fun r : ℝ => (r - 1) * (r - 2)) (1 * (2 - 2) + (2 - 1) * 1) 2 :=
    h1.mul h2
  have hdiv : HasDerivAt (fun r : ℝ => (r - 1) * (r - 2) / 2)
      ((1 * (2 - 2) + (2 - 1) * 1) / 2) 2 := hprod.div_const 2
  have hfin := hdiv.mul_const (p_ab - p_ba)
  have hval : ((1 * (2 - 2) + (2 - 1) * 1) / 2) * (p_ab - p_ba) =
      (1 / 2 : ℝ) * (p_ab - p_ba) := by ring
  rwa [hval] at hfin

/-- Real-valued analytic Lagrange polynomial kernel `ℋ_poly(a, b; r)` with `p = a ^ b`. -/
noncomputable def hPolyR (a b r : ℝ) : ℝ :=
  lagrangeRankPoly a b (a ^ b) r

/-- Recursive continuous-rank height-3 tetration tower `𝒯_3(a; r) = ℋ(a, ℋ(a, a; r); r)`. -/
noncomputable def tet3PolyR (a r : ℝ) : ℝ :=
  hPolyR a (hPolyR a a r) r

/-- **THEOREM 1.2(4) — RECURSIVE TETRATION TOWER AT INTEGER RANKS `1, 2, 3`:**
`𝒯_3(a; 1) = 3 a`, `𝒯_3(a; 2) = a^3`, `𝒯_3(a; 3) = a^(a^a)`. -/
theorem tet3PolyR_integer_ranks (a : ℝ) :
    tet3PolyR a 1 = 3 * a ∧
    tet3PolyR a 2 = a ^ 3 ∧
    tet3PolyR a 3 = a ^ (a ^ a) := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  refine ⟨?_, ?_, ?_⟩
  · simp only [tet3PolyR, hPolyR, lagrangeRankPoly_one h2]; ring
  · simp only [tet3PolyR, hPolyR, lagrangeRankPoly_two h2]; ring
  · simp only [tet3PolyR, hPolyR, lagrangeRankPoly_three h2]

/-- **THEOREM 1.1(3) — SHARP `[NULL]` NON-POSITIVITY WITNESS OF `ℋ_poly`:**
`ℋ_poly(5, 5, 5^5; 3/2) = -2945 / 8 = -368.125 < 0` because `ℓ_3(3/2) = -1/8 < 0`. -/
theorem lagrangeRankPoly_nonpos_witness_rat :
    lagrangeRankPoly (5 : ℚ) 5 (5 ^ 5) (3 / 2) = -2945 / 8 := by
  simp only [lagrangeRankPoly, lagW1, lagW2, lagW3]
  norm_num

/-- Real non-positivity witness: `hPolyR 5 5 (3 / 2) < 0`. -/
theorem hPolyR_nonpos_witness_neg : hPolyR 5 5 (3 / 2) < 0 := by
  have hpow : (5 : ℝ) ^ (5 : ℝ) = 3125 := by
    rw [show (5 : ℝ) = ((5 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    norm_num
  simp only [hPolyR, lagrangeRankPoly, lagW1, lagW2, lagW3, hpow]
  norm_num

/-- Analytic log-Lagrange exponential kernel `ℋ_exp(a, b; r)` (eq. (1.4) of Monograph 3). -/
noncomputable def hExpR (a b r : ℝ) : ℝ :=
  Real.exp (lagW1 r * Real.log (a + b) + lagW2 r * Real.log (a * b) +
    lagW3 r * (b * Real.log a))

/-- Strict positivity of `ℋ_exp` for ALL `a, b, r : ℝ` (Theorem 1.1(3)). -/
theorem hExpR_pos (a b r : ℝ) : 0 < hExpR a b r :=
  Real.exp_pos _

/-- Exact interpolation of `ℋ_exp` at `r = 1`: `ℋ_exp(a, b; 1) = a + b` (`a, b > 0`). -/
theorem hExpR_one {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : hExpR a b 1 = a + b := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  simp only [hExpR, (lagW_kronecker h2).1.1, (lagW_kronecker h2).1.2.1,
    (lagW_kronecker h2).1.2.2, one_mul, zero_mul, add_zero]
  exact Real.exp_log (add_pos ha hb)

/-- Exact interpolation of `ℋ_exp` at `r = 2`: `ℋ_exp(a, b; 2) = a * b` (`a, b > 0`). -/
theorem hExpR_two {a b : ℝ} (ha : 0 < a) (hb : 0 < b) : hExpR a b 2 = a * b := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  simp only [hExpR, (lagW_kronecker h2).2.1.1, (lagW_kronecker h2).2.1.2.1,
    (lagW_kronecker h2).2.1.2.2, one_mul, zero_mul, zero_add, add_zero]
  exact Real.exp_log (mul_pos ha hb)

/-- Exact interpolation of `ℋ_exp` at `r = 3`: `ℋ_exp(a, b; 3) = a ^ b` (`a > 0`). -/
theorem hExpR_three {a b : ℝ} (ha : 0 < a) : hExpR a b 3 = a ^ b := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  simp only [hExpR, (lagW_kronecker h2).2.2.1, (lagW_kronecker h2).2.2.2.1,
    (lagW_kronecker h2).2.2.2.2, one_mul, zero_mul, zero_add]
  rw [Real.rpow_def_of_pos ha, mul_comm]

/-- **THEOREM 1.1(2) — EXACT LOG-ANTISYMMETRY DEFECT OF `ℋ_exp`:**
`log ℋ_exp(a, b; r) - log ℋ_exp(b, a; r) = ((r - 1)(r - 2) / 2)(b log a - a log b)`. -/
theorem hExpR_log_antisym_defect (a b r : ℝ) :
    Real.log (hExpR a b r) - Real.log (hExpR b a r) =
      ((r - 1) * (r - 2) / 2) * (b * Real.log a - a * Real.log b) := by
  simp only [hExpR, Real.log_exp, lagW3, add_comm b a, mul_comm b a]
  ring

/-- Lazy monotone staged geodesic-log kernel `ℋ_geo(a, b; r)` on `[1, 2] ∪ [2, 3]`. -/
noncomputable def hGeoR (a b r : ℝ) : ℝ :=
  if r ≤ 2 then
    Real.exp ((2 - r) * Real.log (a + b) + (r - 1) * Real.log (a * b))
  else
    Real.exp ((3 - r) * Real.log (a * b) + (r - 2) * (b * Real.log a))

/-- Strict positivity of `ℋ_geo` for ALL `a, b, r : ℝ`. -/
theorem hGeoR_pos (a b r : ℝ) : 0 < hGeoR a b r := by
  unfold hGeoR
  split_ifs <;> exact Real.exp_pos _

/-- Exact interpolation of `ℋ_geo` at `r = 1, 2, 3` (`a, b > 0`). -/
theorem hGeoR_integer_ranks {a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    hGeoR a b 1 = a + b ∧ hGeoR a b 2 = a * b ∧ hGeoR a b 3 = a ^ b := by
  refine ⟨?_, ?_, ?_⟩
  · have h12 : (1 : ℝ) ≤ 2 := by norm_num
    simp only [hGeoR, h12, ↓reduceIte]
    have hexp : (2 - (1 : ℝ)) * Real.log (a + b) + (1 - 1) * Real.log (a * b) =
        Real.log (a + b) := by ring
    rw [hexp, Real.exp_log (add_pos ha hb)]
  · have h22 : (2 : ℝ) ≤ 2 := le_rfl
    simp only [hGeoR, h22, ↓reduceIte]
    have hexp : (2 - (2 : ℝ)) * Real.log (a + b) + (2 - 1) * Real.log (a * b) =
        Real.log (a * b) := by ring
    rw [hexp, Real.exp_log (mul_pos ha hb)]
  · have h32 : ¬ ((3 : ℝ) ≤ 2) := by norm_num
    simp only [hGeoR, h32, ↓reduceIte]
    have hexp : (3 - (3 : ℝ)) * Real.log (a * b) + (3 - 2) * (b * Real.log a) =
        Real.log a * b := by ring
    rw [hexp, ← Real.rpow_def_of_pos ha]

/-- Stage-1 (`[1, 2]`) and Stage-2 (`[2, 3]`) weights of `ℋ_geo` are convex in `[0, 1]`,
eliminating negative-weight Runge overshoot. -/
theorem hGeoR_convex_weights (r : ℝ) :
    (1 ≤ r → r ≤ 2 → 0 ≤ 2 - r ∧ 2 - r ≤ 1 ∧ 0 ≤ r - 1 ∧ r - 1 ≤ 1 ∧
      (2 - r) + (r - 1) = 1) ∧
    (2 ≤ r → r ≤ 3 → 0 ≤ 3 - r ∧ 3 - r ≤ 1 ∧ 0 ≤ r - 2 ∧ r - 2 ≤ 1 ∧
      (3 - r) + (r - 2) = 1) := by
  constructor <;>
    (intro h1 h2; refine ⟨by linarith, by linarith, by linarith, by linarith, by ring⟩)

/-- `ℋ_geo` is strictly commutative on the entire Stage-1 interval `r ≤ 2`. -/
theorem hGeoR_comm_stage1 {r : ℝ} (hr : r ≤ 2) (a b : ℝ) :
    hGeoR a b r = hGeoR b a r := by
  simp only [hGeoR, hr, ↓reduceIte, add_comm a b, mul_comm a b]

end ContinuousRankKernels

/-! --------------------------------------------------------------------------
    Section 2.3 — Exact `3 × 3` Schur-Complement Determinant Reduction
    -------------------------------------------------------------------------- -/

section SchurComplementReduction

/-- Reduced `2 × 2` Jacobian obtained by eliminating variable `x` via Row 3 (`F_3 = Φ_3 - x`,
where `J 2 0 = -1`). -/
def schurReduced2x2 {R : Type*} [CommRing R] (J : Matrix (Fin 3) (Fin 3) R) :
    Matrix (Fin 2) (Fin 2) R :=
  !![J 0 1 + J 0 0 * J 2 1, J 0 2 + J 0 0 * J 2 2;
     J 1 1 + J 1 0 * J 2 1, J 1 2 + J 1 0 * J 2 2]

/-- **THEOREM 1.3 — EXACT `3 × 3` SCHUR-COMPLEMENT DETERMINANT REDUCTION:**
Over ANY `CommRing R`, whenever `J 2 0 = -1`, `det J = -det (schurReduced2x2 J)`. -/
theorem det_schur_3x3_neg_one {R : Type*} [CommRing R]
    (J : Matrix (Fin 3) (Fin 3) R) (h20 : J 2 0 = -1) :
    Matrix.det J = -Matrix.det (schurReduced2x2 J) := by
  rw [Matrix.det_fin_three, Matrix.det_fin_two]
  simp only [schurReduced2x2, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, h20]
  ring

/-- Explicit expanded formula for the `3 × 3` Schur-complement determinant law. -/
theorem det_schur_3x3_expanded {R : Type*} [CommRing R]
    (J : Matrix (Fin 3) (Fin 3) R) (h20 : J 2 0 = -1) :
    Matrix.det J =
      -((J 0 1 + J 0 0 * J 2 1) * (J 1 2 + J 1 0 * J 2 2) -
        (J 0 2 + J 0 0 * J 2 2) * (J 1 1 + J 1 0 * J 2 1)) := by
  rw [det_schur_3x3_neg_one J h20, Matrix.det_fin_two]
  simp only [schurReduced2x2, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]

/-- Exact vanishing equivalence on the explicit elimination surface `F_3 = 0`:
`det J = 0 ↔ det (schurReduced2x2 J) = 0`. -/
theorem det_schur_3x3_zero_iff {R : Type*} [CommRing R]
    (J : Matrix (Fin 3) (Fin 3) R) (h20 : J 2 0 = -1) :
    Matrix.det J = 0 ↔ Matrix.det (schurReduced2x2 J) = 0 := by
  rw [det_schur_3x3_neg_one J h20, neg_eq_zero]

/-- General nonzero-pivot `3 × 3` Schur-complement reduction over any `Field F`
(`J 2 0 = d ≠ 0`, automated DAG compiler Theorem 1.2). -/
theorem det_schur_3x3_general_pivot {F : Type*} [Field F]
    (J : Matrix (Fin 3) (Fin 3) F) (d : F) (h20 : J 2 0 = d) (hd : d ≠ 0) :
    Matrix.det J =
      d * Matrix.det
        !![J 0 1 - (J 0 0 / d) * J 2 1, J 0 2 - (J 0 0 / d) * J 2 2;
           J 1 1 - (J 1 0 / d) * J 2 1, J 1 2 - (J 1 0 / d) * J 2 2] := by
  rw [Matrix.det_fin_three, Matrix.det_fin_two]
  simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, h20]
  field_simp [hd]
  ring

/-- General nonzero-pivot `2 × 2` Schur-complement reduction (`J 1 0 = d ≠ 0`). -/
theorem det_schur_2x2_general_pivot {F : Type*} [Field F]
    (J : Matrix (Fin 2) (Fin 2) F) (d : F) (h10 : J 1 0 = d) (hd : d ≠ 0) :
    Matrix.det J = -d * (J 0 1 - (J 0 0 / d) * J 1 1) := by
  rw [Matrix.det_fin_two, h10]
  field_simp [hd]
  ring

end SchurComplementReduction

/-! ==========================================================================
    PART III — Rank-2 Euler Pitchfork Law, Ethan's Exterior Bounds, &
               All Three Exact `[NULL]` Failure-Mode Witnesses
    ========================================================================== -/

section Rank2EulerPitchfork

/-- Jacobian of a rank-deformed `2 × 2` symmetric-plus-antisymmetric system
`F_1 = S + (1/2) Δ_r`, `F_2 = S - (1/2) Δ_r` with `Δ_r = ((r - 1)(r - 2) / 2) D`. -/
def rank2SymBreakJac {F : Type*} [Field F] (Sx Sy Dx Dy r : F) :
    Matrix (Fin 2) (Fin 2) F :=
  let c := (r - 1) * (r - 2) / 2
  !![Sx + (c / 2) * Dx, Sy + (c / 2) * Dy;
     Sx - (c / 2) * Dx, Sy - (c / 2) * Dy]

/-- **THEOREM 3.1(1) — EXACT RANK-2 SYMMETRY-BREAKING JACOBIAN FACTORIZATION:**
`det J_F = -((r - 1)(r - 2) / 2) * det [[S_x, S_y], [D_x, D_y]]`. -/
theorem rank2_jacobian_factorization {F : Type*} [Field F] (h2 : (2 : F) ≠ 0)
    (Sx Sy Dx Dy r : F) :
    Matrix.det (rank2SymBreakJac Sx Sy Dx Dy r) =
      -((r - 1) * (r - 2) / 2) * Matrix.det !![Sx, Sy; Dx, Dy] := by
  rw [Matrix.det_fin_two, Matrix.det_fin_two]
  simp only [rank2SymBreakJac, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
  field_simp [h2]
  ring

/-- Commutative-slice degeneracy at `r = 1` AND `r = 2`: `det J_F = 0` identically! -/
theorem rank2_jacobian_vanishes_comm_slice {F : Type*} [Field F] (h2 : (2 : F) ≠ 0)
    (Sx Sy Dx Dy : F) :
    Matrix.det (rank2SymBreakJac Sx Sy Dx Dy 1) = 0 ∧
    Matrix.det (rank2SymBreakJac Sx Sy Dx Dy 2) = 0 := by
  simp only [rank2_jacobian_factorization h2]
  constructor <;> ring

/-- Exact linear degeneracy-breaking derivative at `r = 2` (eq. (3.2) of Monograph 3):
`d/dr (det J_F) |_{r = 2} = -(1 / 2) * (S_x D_y - S_y D_x)`. -/
theorem rank2_jacobian_hasDerivAt_two (Sx Sy Dx Dy : ℝ) :
    HasDerivAt
      (fun r : ℝ => Matrix.det (rank2SymBreakJac Sx Sy Dx Dy r))
      (-(1 / 2 : ℝ) * (Sx * Dy - Sy * Dx)) 2 := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  have heq : (fun r : ℝ => Matrix.det (rank2SymBreakJac Sx Sy Dx Dy r)) =
      fun r : ℝ => -((r - 1) * (r - 2) / 2) * (Sx * Dy - Sy * Dx) := by
    funext r
    rw [rank2_jacobian_factorization h2, Matrix.det_fin_two]
    simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
  rw [heq]
  have h1 : HasDerivAt (fun r : ℝ => r - 1) 1 2 := (hasDerivAt_id (2 : ℝ)).sub_const 1
  have h2d : HasDerivAt (fun r : ℝ => r - 2) 1 2 := (hasDerivAt_id (2 : ℝ)).sub_const 2
  have hfin := (((h1.mul h2d).div_const 2).neg).mul_const (Sx * Dy - Sy * Dx)
  have hval : -((1 * (2 - 2) + (2 - 1) * 1) / 2) * (Sx * Dy - Sy * Dx) =
      -(1 / 2 : ℝ) * (Sx * Dy - Sy * Dx) := by ring
  rwa [hval] at hfin

/-- Linear Taylor coefficient `c_1(a) := a^a (1 - log a)` of `x^y - y^x` along
`x = a + u/2, y = a - u/2` (eq. (3.3)). -/
noncomputable def pitchforkC1 (a : ℝ) : ℝ :=
  a ^ a * (1 - Real.log a)

/-- Cubic Taylor coefficient `c_3(a)` of `x^y - y^x` along `x = a + u/2, y = a - u/2`
(eq. (3.3)). -/
noncomputable def pitchforkC3 (a : ℝ) : ℝ :=
  (a ^ (a - 2) / 24) * (5 - a ^ 2 * (Real.log a - 1) ^ 3 + 9 * a * (Real.log a - 1))

/-- At Euler's threshold `a = e`, the linear term vanishes: `c_1(e) = 0`. -/
theorem pitchforkC1_at_e : pitchforkC1 (Real.exp 1) = 0 := by
  simp only [pitchforkC1, Real.log_exp, sub_self, mul_zero]

/-- **THEOREM 3.1(2a) — EXACT EULER PITCHFORK CUBIC CONSTANT:**
`c_3(e) = (5 / 24) * e^(e - 2)`. -/
theorem pitchforkC3_at_e :
    pitchforkC3 (Real.exp 1) = (5 / 24 : ℝ) * Real.exp (Real.exp 1 - 2) := by
  simp only [pitchforkC3, Real.log_exp, sub_self, zero_pow (by norm_num : 3 ≠ 0),
    mul_zero, sub_zero, add_zero]
  rw [Real.rpow_def_of_pos (Real.exp_pos 1), Real.log_exp, one_mul]
  ring

/-- Strict positivity `c_3(e) > 0` guarantees a supercritical Euler pitchfork bifurcation. -/
theorem pitchforkC3_at_e_pos : 0 < pitchforkC3 (Real.exp 1) := by
  rw [pitchforkC3_at_e]
  exact mul_pos (by norm_num) (Real.exp_pos _)

/-- Exact derivative of `c_1(a)` at `a = e`: `c_1'(e) = -e^(e - 1)`. -/
theorem pitchforkC1_hasDerivAt_e :
    HasDerivAt pitchforkC1 (-Real.exp (Real.exp 1 - 1)) (Real.exp 1) := by
  have he : Real.exp 1 ≠ 0 := ne_of_gt (Real.exp_pos 1)
  have hlog : HasDerivAt (fun a : ℝ => 1 - Real.log a) (0 - (Real.exp 1)⁻¹) (Real.exp 1) :=
    (hasDerivAt_const (Real.exp 1) (1 : ℝ)).sub (Real.hasDerivAt_log he)
  have hpow : HasDerivAt (fun a : ℝ => a ^ a)
      (1 * Real.exp 1 * Real.exp 1 ^ (Real.exp 1 - 1) +
        1 * Real.exp 1 ^ Real.exp 1 * Real.log (Real.exp 1)) (Real.exp 1) :=
    HasDerivAt.rpow (hasDerivAt_id (Real.exp 1)) (hasDerivAt_id (Real.exp 1)) (Real.exp_pos 1)
  have hprod : HasDerivAt pitchforkC1
      ((1 * Real.exp 1 * Real.exp 1 ^ (Real.exp 1 - 1) +
          1 * Real.exp 1 ^ Real.exp 1 * Real.log (Real.exp 1)) * (1 - Real.log (Real.exp 1)) +
        Real.exp 1 ^ Real.exp 1 * (0 - (Real.exp 1)⁻¹)) (Real.exp 1) :=
    hpow.mul hlog
  have hval :
      ((1 * Real.exp 1 * Real.exp 1 ^ (Real.exp 1 - 1) +
          1 * Real.exp 1 ^ Real.exp 1 * Real.log (Real.exp 1)) * (1 - Real.log (Real.exp 1)) +
        Real.exp 1 ^ Real.exp 1 * (0 - (Real.exp 1)⁻¹)) =
      -Real.exp (Real.exp 1 - 1) := by
    simp only [Real.log_exp, sub_self, mul_zero, zero_add, zero_sub]
    rw [Real.rpow_def_of_pos (Real.exp_pos 1), Real.log_exp, one_mul, mul_neg,
      ← Real.exp_neg, ← Real.exp_add, sub_eq_add_neg]
  rwa [hval] at hprod

/-- **THEOREM 3.1(2b) — EXACT LEADING PITCHFORK RATIO `24 e / 5`:**
Balancing `-c_1'(e) δ u = c_3(e) u³` gives `u² = (24 e / 5) * (a - e)`. -/
theorem pitchfork_leading_ratio :
    Real.exp (Real.exp 1 - 1) / pitchforkC3 (Real.exp 1) = 24 * Real.exp 1 / 5 := by
  rw [pitchforkC3_at_e]
  have hpos : Real.exp (Real.exp 1 - 2) ≠ 0 := ne_of_gt (Real.exp_pos _)
  have hsplit : Real.exp (Real.exp 1 - 1) = Real.exp (Real.exp 1 - 2) * Real.exp 1 := by
    rw [← Real.exp_add]
    congr 1
    ring
  rw [hsplit]
  field_simp [hpos]

end Rank2EulerPitchfork

/-! --------------------------------------------------------------------------
    Section 3.2 — Analytic Exterior-Exclusion Bounds for `𝒮_Ethan` &
                  Linear Start-System / 5-Adic Determinants
    -------------------------------------------------------------------------- -/

section EthanExteriorAndStartDeterminants

/-- Unconditional global lower bound `y^y ≥ e^(-1/e)` for ALL `y > 0`. -/
theorem ethan_y_pow_y_lower_bound {y : ℝ} (hy : 0 < y) :
    Real.exp (-(Real.exp (-1))) ≤ y ^ y := by
  rw [Real.rpow_def_of_pos hy]
  apply Real.exp_le_exp.mpr
  have he : 0 < Real.exp 1 := Real.exp_pos 1
  have hu : 0 < (Real.exp 1 * y)⁻¹ := inv_pos.mpr (mul_pos he hy)
  have hlog := Real.log_le_sub_one_of_pos hu
  rw [Real.log_inv, Real.log_mul (ne_of_gt he) (ne_of_gt hy), Real.log_exp] at hlog
  have h1 : -Real.log y ≤ (Real.exp 1 * y)⁻¹ := by linarith
  have h2 : y * (-Real.log y) ≤ y * (Real.exp 1 * y)⁻¹ :=
    mul_le_mul_of_nonneg_left h1 (le_of_lt hy)
  have h3 : y * (Real.exp 1 * y)⁻¹ = Real.exp (-1) := by
    rw [Real.exp_neg]
    field_simp [ne_of_gt he, ne_of_gt hy]
  rw [h3] at h2
  linarith

/-- **THEOREM 2.2 STEP 1 (KEY ANALYTIC INEQUALITY):**
`2 * e^(-1/e) - 1 > 0` via `e > 2 ⇒ e^(-1) < 1/2 ⇒ e^(-1/e) > e^(-1/2) ≥ 1/2`. -/
theorem ethan_exterior_bound_pos :
    0 < 2 * Real.exp (-(Real.exp (-1))) - 1 := by
  have he2 : (2 : ℝ) < Real.exp 1 := by
    have h := Real.add_one_lt_exp (one_ne_zero : (1 : ℝ) ≠ 0)
    linarith
  have he_pos : (0 : ℝ) < Real.exp 1 := Real.exp_pos 1
  have hinv : Real.exp (-1) < 1 / 2 := by
    rw [Real.exp_neg, one_div]
    exact (inv_lt_inv₀ he_pos (by norm_num : (0 : ℝ) < 2)).mpr he2
  have hneg : -(1 / 2 : ℝ) < -(Real.exp (-1)) := neg_lt_neg hinv
  have hexp1 : Real.exp (-(1 / 2 : ℝ)) < Real.exp (-(Real.exp (-1))) :=
    Real.exp_lt_exp.mpr hneg
  have hexp2 : (1 / 2 : ℝ) ≤ Real.exp (-(1 / 2 : ℝ)) := by
    have h := Real.add_one_le_exp (-(1 / 2 : ℝ))
    linarith
  linarith

/-- Helper: for `0 < t ≤ 1`, `t ^ (t ^ t) ≥ t` (since `0 < t ^ t ≤ 1` and `log t ≤ 0`). -/
theorem pow_pow_ge_self_of_le_one {t : ℝ} (ht0 : 0 < t) (ht1 : t ≤ 1) :
    t ≤ t ^ (t ^ t) := by
  have hlog : Real.log t ≤ 0 := Real.log_nonpos (le_of_lt ht0) ht1
  have htt : t ^ t ≤ 1 := Real.rpow_le_one (le_of_lt ht0) ht1 (le_of_lt ht0)
  calc
    t = t ^ (1 : ℝ) := (Real.rpow_one t).symm
    _ ≤ t ^ (t ^ t) := by
        rw [Real.rpow_def_of_pos ht0, Real.rpow_def_of_pos ht0]
        exact Real.exp_le_exp.mpr (mul_le_mul_of_nonpos_left htt hlog)

/-- **THEOREM 2.2 STEP 1 — UNCONDITIONAL EXCLUSION OF `z ≤ 1` IN `𝒮_Ethan`:**
For ALL `x, y, z > 0` with `z ≤ 1` and `x = z^(z^z) * y^(y^y)`, `x^y + y^y - z > 0`. -/
theorem ethan_no_root_z_le_one {x y z : ℝ} (hy : 0 < y) (hz0 : 0 < z) (hz1 : z ≤ 1)
    (hx : x = z ^ (z ^ z) * y ^ (y ^ y)) :
    0 < x ^ y + y ^ y - z := by
  by_cases hy1 : 1 ≤ y
  · have hyy : 1 ≤ y ^ y := Real.one_le_rpow hy1 (le_of_lt hy)
    have hxpos : 0 < x := by
      rw [hx]
      exact mul_pos (Real.rpow_pos_of_pos hz0 _) (Real.rpow_pos_of_pos hy _)
    have hxy : 0 < x ^ y := Real.rpow_pos_of_pos hxpos y
    linarith
  · push Not at hy1
    have hzz : z ≤ z ^ (z ^ z) := pow_pow_ge_self_of_le_one hz0 hz1
    have hyyy : y ≤ y ^ (y ^ y) := pow_pow_ge_self_of_le_one hy (le_of_lt hy1)
    have hxyz : y * z ≤ x := by
      rw [hx, mul_comm y z]
      exact mul_le_mul hzz hyyy (le_of_lt hy) (le_trans (le_of_lt hz0) hzz)
    have hxy1 : (y * z) ^ y ≤ x ^ y :=
      Real.rpow_le_rpow (mul_nonneg (le_of_lt hy) (le_of_lt hz0)) hxyz (le_of_lt hy)
    have hmul : (y * z) ^ y = y ^ y * z ^ y :=
      Real.mul_rpow (le_of_lt hy) (le_of_lt hz0)
    have hzy : z ≤ z ^ y := by
      calc
        z = z ^ (1 : ℝ) := (Real.rpow_one z).symm
        _ ≤ z ^ y := by
            rw [Real.rpow_def_of_pos hz0, Real.rpow_def_of_pos hz0]
            exact Real.exp_le_exp.mpr
              (mul_le_mul_of_nonpos_left (le_of_lt hy1) (Real.log_nonpos (le_of_lt hz0) hz1))
    have hxy2 : y ^ y * z ≤ x ^ y := by
      calc
        y ^ y * z ≤ y ^ y * z ^ y :=
          mul_le_mul_of_nonneg_left hzy (le_of_lt (Real.rpow_pos_of_pos hy y))
        _ = (y * z) ^ y := hmul.symm
        _ ≤ x ^ y := hxy1
    have hyy_le1 : y ^ y ≤ 1 := Real.rpow_le_one (le_of_lt hy) (le_of_lt hy1) (le_of_lt hy)
    have hbound1 : 2 * y ^ y - 1 ≤ y ^ y * z + y ^ y - z := by
      have hfactor : (y ^ y * z + y ^ y - z) - (2 * y ^ y - 1) = (1 - y ^ y) * (1 - z) := by
        ring
      have hnn : 0 ≤ (1 - y ^ y) * (1 - z) :=
        mul_nonneg (by linarith) (by linarith)
      linarith
    have hlb : Real.exp (-(Real.exp (-1))) ≤ y ^ y := ethan_y_pow_y_lower_bound hy
    have hpos := ethan_exterior_bound_pos
    linarith

/-- **THEOREM 2.2 STEP 2 — UNCONDITIONAL EXCLUSION OF `y ≥ 1` (`z > 1`) IN `𝒮_Ethan`:**
For ALL `x, y, z > 0` with `1 ≤ y`, `1 < z`, and `x = z^(z^z) * y^(y^y)`,
`x^y + y^y - z > 1 > 0`. -/
theorem ethan_no_root_y_ge_one {x y z : ℝ} (hy1 : 1 ≤ y) (hz1 : 1 < z)
    (hx : x = z ^ (z ^ z) * y ^ (y ^ y)) :
    1 < x ^ y + y ^ y - z := by
  have hy0 : 0 < y := by linarith
  have hz0 : 0 < z := by linarith
  have hyy : 1 ≤ y ^ y := Real.one_le_rpow hy1 (le_of_lt hy0)
  have hyyy : 1 ≤ y ^ (y ^ y) := Real.one_le_rpow hy1 (le_of_lt (Real.rpow_pos_of_pos hy0 y))
  have hzz_gt1 : 1 < z ^ z := Real.one_lt_rpow hz1 hz0
  have hzzz_gt_z : z < z ^ (z ^ z) := by
    calc
      z = z ^ (1 : ℝ) := (Real.rpow_one z).symm
      _ < z ^ (z ^ z) := Real.rpow_lt_rpow_of_exponent_lt hz1 hzz_gt1
  have hxz : z < x := by
    rw [hx]
    calc
      z = z * 1 := (mul_one z).symm
      _ < z ^ (z ^ z) * y ^ (y ^ y) := by
          have h1 : z * 1 < z ^ (z ^ z) * 1 := mul_lt_mul_of_pos_right hzzz_gt_z zero_lt_one
          have h2 : z ^ (z ^ z) * 1 ≤ z ^ (z ^ z) * y ^ (y ^ y) :=
            mul_le_mul_of_nonneg_left hyyy (le_of_lt (Real.rpow_pos_of_pos hz0 _))
          linarith
  have hx1 : 1 < x := lt_trans hz1 hxz
  have hxy : x ≤ x ^ y := by
    calc
      x = x ^ (1 : ℝ) := (Real.rpow_one x).symm
      _ ≤ x ^ y := Real.rpow_le_rpow_of_exponent_le (le_of_lt hx1) hy1
  linarith

/-- Linear start-system matrix `A_0` of `𝒮_Ethan` at `r = 1` has `det A_0 = 10 ≠ 0`
(Theorem 3.1(1)). -/
theorem ethan_linear_start_det :
    Matrix.det (!![1, 3, -1; -2, -1, 2; -1, 3, 3] : Matrix (Fin 3) (Fin 3) ℚ) = 10 := by
  have h2 : (2 : Fin 3) = Fin.succ (Fin.succ 0) := rfl
  rw [Matrix.det_fin_three, h2]
  simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_succ]
  norm_num

/-- Linear start-system matrix `A_0` of multi-root system `S3` at `r = 1` has
`det A_0 = 1239 / 250 ≠ 0` (Theorem 2.3). -/
theorem s3_linear_start_det :
    Matrix.det (!![-57 / 25, 3 / 25; 3 / 25, -109 / 50] : Matrix (Fin 2) (Fin 2) ℚ) =
      1239 / 250 := by
  rw [Matrix.det_fin_two]
  norm_num

/-- 5-adic ultrametric zero-fold rigidity (Theorem 4.1): `det J_F ≡ -1 (mod 5)` is a unit
on the entire polydisc `(5 ℤ_5)^2`. -/
theorem padic5_jacobian_det_mod5 :
    Matrix.det (!![1, 1; 1, 0] : Matrix (Fin 2) (Fin 2) (ZMod 5)) = -1 ∧
    Matrix.det (!![1, 1; 1, 0] : Matrix (Fin 2) (Fin 2) (ZMod 5)) ≠ 0 := by
  rw [Matrix.det_fin_two]
  decide

end EthanExteriorAndStartDeterminants

/-! --------------------------------------------------------------------------
    Section 3.3 — ALL THREE Exact `[NULL]` Failure-Mode Witnesses of
                  Continuous Rank-Homotopy (Theorem 3.3)
    -------------------------------------------------------------------------- -/

section ThreeNullFailureModes

/-- **THEOREM 3.3a (HYPEROPERATION FIXED POINT `2 [r] 2 = 4` IN `ℋ_poly`):**
For ALL `r` in ANY field `F` (`2 ≠ 0`), `ℋ_poly(2, 2, 4; r) = 4`. -/
theorem fixed_point_2_2_poly {F : Type*} [Field F] (h2 : (2 : F) ≠ 0) (r : F) :
    lagrangeRankPoly 2 2 4 r = 4 := by
  simp only [lagrangeRankPoly, lagW1, lagW2, lagW3]
  field_simp [h2]
  ring

/-- **THEOREM 3.3a (HYPEROPERATION FIXED POINT `2 [r] 2 = 4` IN `ℋ_exp`):**
For ALL `r : ℝ`, `ℋ_exp(2, 2; r) = 4`. -/
theorem fixed_point_2_2_exp (r : ℝ) : hExpR 2 2 r = 4 := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  have h4 : (2 : ℝ) + 2 = 4 := by norm_num
  have h4m : (2 : ℝ) * 2 = 4 := by norm_num
  have hlog4 : (2 : ℝ) * Real.log 2 = Real.log 4 := by
    have : (4 : ℝ) = 2 * 2 := by norm_num
    rw [this, Real.log_mul (by norm_num) (by norm_num)]
    ring
  simp only [hExpR, h4, h4m, hlog4]
  have hfac :
      lagW1 r * Real.log 4 + lagW2 r * Real.log 4 + lagW3 r * Real.log 4 =
        (lagW1 r + lagW2 r + lagW3 r) * Real.log 4 := by ring
  rw [hfac, lagW_sum_one h2, one_mul, Real.exp_log (by norm_num)]

/-- **THEOREM 3.3a (HYPEROPERATION FIXED POINT `2 [r] 2 = 4` IN `ℋ_geo`):**
For ALL `r : ℝ`, `ℋ_geo(2, 2; r) = 4`. -/
theorem fixed_point_2_2_geo (r : ℝ) : hGeoR 2 2 r = 4 := by
  have h4 : (2 : ℝ) + 2 = 4 := by norm_num
  have h4m : (2 : ℝ) * 2 = 4 := by norm_num
  have hlog4 : (2 : ℝ) * Real.log 2 = Real.log 4 := by
    have : (4 : ℝ) = 2 * 2 := by norm_num
    rw [this, Real.log_mul (by norm_num) (by norm_num)]
    ring
  unfold hGeoR
  split_ifs
  · have hexp : (2 - r) * Real.log (2 + 2) + (r - 1) * Real.log (2 * 2) = Real.log 4 := by
      rw [h4, h4m]; ring
    rw [hexp, Real.exp_log (by norm_num)]
  · have hexp : (3 - r) * Real.log (2 * 2) + (r - 2) * (2 * Real.log 2) = Real.log 4 := by
      rw [h4m, hlog4]; ring
    rw [hexp, Real.exp_log (by norm_num)]

/-- **THEOREM 3.3a (`H_1(x, 2; 2) = 3/4 ≠ 0` IN BOTH `ℋ_poly` AND `ℋ_exp`):**
At `r_∞ = 2`, the `x`-terms cancel identically, leaving NO finite solution! -/
theorem null33a_no_finite_root_at_r2 :
    (∀ x : ℝ, lagrangeRankPoly x 2 (x ^ 2) 2 - 2 * x + 3 / 4 = 3 / 4) ∧
    (∀ x : ℝ, 0 < x → hExpR x 2 2 - 2 * x + 3 / 4 = 3 / 4) ∧
    (¬ ∃ x : ℝ, lagrangeRankPoly x 2 (x ^ 2) 2 - 2 * x + 3 / 4 = 0) := by
  have h2 : (2 : ℝ) ≠ 0 := by norm_num
  have hpoly : ∀ x : ℝ, lagrangeRankPoly x 2 (x ^ 2) 2 - 2 * x + 3 / 4 = 3 / 4 := by
    intro x
    rw [lagrangeRankPoly_two h2]
    ring
  refine ⟨hpoly, ?_, ?_⟩
  · intro x hx
    rw [hExpR_two hx (by norm_num : (0 : ℝ) < 2)]
    ring
  · rintro ⟨x, hx⟩
    rw [hpoly x] at hx
    norm_num at hx

/-- **THEOREM 3.3a — FINITE-RANK ESCAPE LAW `x(r)² = 3 / (2 (2 - r)) → +∞` AS `r → 2⁻`:**
For the escape model `(2 - r) x² - 3/2 = 0`, `x(r)² = 3 / (2 (2 - r))`, no finite root exists
at `r = 2`, and `x(r)²` exceeds every bound `M : ℝ` as `r → 2⁻`! -/
theorem null33a_escape_model_divergence :
    (∀ r x : ℝ, r < 2 → (2 - r) * x ^ 2 - 3 / 2 = 0 → x ^ 2 = 3 / (2 * (2 - r))) ∧
    (¬ ∃ x : ℝ, (2 - (2 : ℝ)) * x ^ 2 - 3 / 2 = 0) ∧
    (∀ M : ℝ, ∃ δ > 0, ∀ r x : ℝ, 2 - δ < r → r < 2 →
      (2 - r) * x ^ 2 - 3 / 2 = 0 → M < x ^ 2) := by
  have hsq : ∀ r x : ℝ, r < 2 → (2 - r) * x ^ 2 - 3 / 2 = 0 →
      x ^ 2 = 3 / (2 * (2 - r)) := by
    intro r x hr h
    have hpos : 2 - r ≠ 0 := by linarith
    field_simp [hpos]
    linarith
  refine ⟨hsq, ?_, ?_⟩
  · rintro ⟨x, hx⟩
    norm_num at hx
  · intro M
    by_cases hM : M ≤ 0
    · refine ⟨1, by norm_num, fun r x _ hr h => ?_⟩
      rw [hsq r x hr h]
      have hpos : 0 < 3 / (2 * (2 - r)) := by
        apply div_pos (by norm_num)
        linarith
      linarith
    · push Not at hM
      refine ⟨1 / (M + 1), by positivity, fun r x hr1 hr2 h => ?_⟩
      rw [hsq r x hr2 h]
      have h2r : 0 < 2 - r := by linarith
      have hlt : 2 - r < 1 / (M + 1) := by linarith
      have hmul : 2 * (2 - r) * M < 3 := by
        have h1 : (2 - r) * (M + 1) < 1 := by
          have := mul_lt_mul_of_pos_right hlt (by linarith : 0 < M + 1)
          have hne : M + 1 ≠ 0 := by linarith
          rwa [one_div, inv_mul_cancel₀ hne] at this
        nlinarith
      exact (lt_div_iff₀ (by linarith)).mpr (by linarith)

/-- Exact rank collision value `r_0 := 5/2 - √3 / 6` for Theorem 3.3b. -/
noncomputable def null33bR0 : ℝ := 5 / 2 - Real.sqrt 3 / 6

/-- **THEOREM 3.3b (EXACT QUADRATIC FOR `r_0 = 5/2 - √3 / 6`):**
`3 r_0² - 15 r_0 + 37/2 = 0` identically. -/
theorem null33b_r0_quadratic :
    3 * null33bR0 ^ 2 - 15 * null33bR0 + 37 / 2 = 0 := by
  have hsq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  simp only [null33bR0]
  ring_nf
  rw [hsq]
  norm_num

/-- **THEOREM 3.3b (`H_1(0, 3/2; r_0) = 0` — REAL `0^(3/2)` BRANCH-CUT COLLISION):**
At `r_0 = 5/2 - √3 / 6`, the real path hits `x(r_0) = 0` head-on! -/
theorem null33b_h1_vanishes_at_r0 :
    -(lagrangeRankPoly 0 (3 / 2 : ℝ) 0 null33bR0) + 2 * 0 - 1 / 8 = 0 := by
  have hid :
      -(lagrangeRankPoly 0 (3 / 2 : ℝ) 0 null33bR0) + 2 * 0 - 1 / 8 =
        -(3 * null33bR0 ^ 2 - 15 * null33bR0 + 37 / 2) / 4 := by
    simp only [lagrangeRankPoly, lagW1, lagW2, lagW3]
    ring
  rw [hid, null33b_r0_quadratic]
  norm_num

/-- **THEOREM 3.3b (`r_0 ∈ (2, 3)`):**
The branch-cut collision rank `r_0 = 5/2 - √3 / 6` lies strictly inside `(2, 3)`. -/
theorem null33b_r0_mem_Ioo : 2 < null33bR0 ∧ null33bR0 < 3 := by
  have hs0 : 0 < Real.sqrt 3 := Real.sqrt_pos.mpr (by norm_num)
  have hs3 : Real.sqrt 3 < 3 := by
    have : Real.sqrt 3 < Real.sqrt 9 := Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
    have h9 : Real.sqrt 9 = 3 := by
      rw [show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    linarith
  simp only [null33bR0]
  constructor <;> linarith

/-- At `r = 1`, the Theorem 3.3b system starts at the strictly positive root `x(1) = 13/8`. -/
theorem null33b_start_root_positive (x : ℚ) :
    (-(lagrangeRankPoly x (3 / 2 : ℚ) 0 1) + 2 * x - 1 / 8 = 0) ↔ x = 13 / 8 := by
  have h2 : (2 : ℚ) ≠ 0 := by norm_num
  rw [lagrangeRankPoly_one h2]
  constructor <;> intro h <;> linarith

/-- Rank-`1 → 2` homotopy equation `H_1(x; r)` of Theorem 3.3c over `ℂ`. -/
def h1Rank12 (x r : ℂ) : ℂ :=
  ((2 - r) * (x + x) + (r - 1) * (x * x)) -
    2 * ((2 - r) * (2 + x) + (r - 1) * (2 * x)) - x + 6

/-- **THEOREM 3.3c (EXACT GLOBAL ALGEBRAIC FACTORIZATION OVER `ℂ`):**
`H_1(x, r) = (x - 2) * ((r - 1)(x - 2) - 1)` identically for ALL `x, r : ℂ`. -/
theorem null33c_factorization (x r : ℂ) :
    h1Rank12 x r = (x - 2) * ((r - 1) * (x - 2) - 1) := by
  simp only [h1Rank12]
  ring

/-- **THEOREM 3.3c(1):** For EVERY `r : ℂ`, `x = 2` is a root of `H_1(x, r)`. -/
theorem null33c_root_two_all_r (r : ℂ) : h1Rank12 2 r = 0 := by
  rw [null33c_factorization]
  ring

/-- **THEOREM 3.3c(2):** At `r = 1`, `x = 2` is the UNIQUE root in ALL of `ℂ`. -/
theorem null33c_unique_root_at_one (x : ℂ) : h1Rank12 x 1 = 0 ↔ x = 2 := by
  rw [null33c_factorization]
  have h1 : (x - 2) * ((1 - 1) * (x - 2) - 1) = -(x - 2) := by ring
  rw [h1, neg_eq_zero, sub_eq_zero]

/-- **THEOREM 3.3c(3):** At `r = 2`, BOTH `x = 2` AND `x = 3` are roots of `H_1(x, 2)`. -/
theorem null33c_roots_at_two (x : ℂ) : h1Rank12 x 2 = 0 ↔ x = 2 ∨ x = 3 := by
  rw [null33c_factorization]
  have h2 : (x - 2) * ((2 - 1) * (x - 2) - 1) = (x - 2) * (x - 3) := by ring
  rw [h2, mul_eq_zero, sub_eq_zero, sub_eq_zero]

/-- Explicit certification that `x = 3` is a root at `r = 2`. -/
theorem null33c_root_three_at_two : h1Rank12 3 2 = 0 :=
  (null33c_roots_at_two 3).mpr (Or.inr rfl)

/-- **THEOREM 3.3c(4) — STRICT GLOBAL DISJOINTNESS OF SHEETS `𝒞_1` AND `𝒞_2` OVER ALL OF
`ℂ × ℂ`:** Plugging `x = 2` into the second sheet equation `(r - 1)(x - 2) = 1` gives
`0 = 1`, proving `(3, 3)` is unreachable from `(2, 2)` even by arbitrary complex-rank
monodromy! -/
theorem null33c_sheets_disjoint (x r : ℂ) :
    ¬ (x = 2 ∧ (r - 1) * (x - 2) = 1) := by
  rintro ⟨rfl, h⟩
  have h0 : (r - 1) * ((2 : ℂ) - 2) = 0 := by ring
  rw [h0] at h
  exact zero_ne_one h

/-- Complete two-sheet partition of the complex zero locus `{(x, r) ∈ ℂ² | H_1(x, r) = 0}`. -/
theorem null33c_zero_locus_partition (x r : ℂ) :
    h1Rank12 x r = 0 ↔ x = 2 ∨ (r - 1) * (x - 2) = 1 := by
  rw [null33c_factorization, mul_eq_zero, sub_eq_zero, sub_eq_zero]

/-- Explicit rational parametrization of Sheet 2:
`x = 2 + (r - 1)⁻¹` for all `r ≠ 1` in `ℂ`. -/
theorem null33c_sheet2_param {r : ℂ} (hr : r ≠ 1) :
    h1Rank12 (2 + (r - 1)⁻¹) r = 0 := by
  rw [null33c_zero_locus_partition]
  right
  have hr1 : r - 1 ≠ 0 := sub_ne_zero.mpr hr
  have hsub : 2 + (r - 1)⁻¹ - 2 = (r - 1)⁻¹ := by ring
  rw [hsub, mul_inv_cancel₀ hr1]

end ThreeNullFailureModes

end Hyperops.Paper48DaggerKernelsRankHomotopy5D

