/-
# Paper 39: Eisenstein Twisted Loops, Non-Congruent Patterson Homometric Twins,
  Two-Prime Adelic Solenoid & Matrix-Adic Double-Loop Time-Reversal, &
  Hybrid `p`-Adic / Base-`β` / Adelic Hilbert Space Transforms in `ℳ_5`

Machine-checked Lean 4 formalization of unconditional theorems across three monographs:
- Part I (`eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md`):
  Computable Eisenstein ring `Eisen R`, base `β = 3 + ω` (`N(β) = 7`, unit-rotation equivalence
  `(1 + ω)(3 + ω) = 2 + 3ω`), Row-1 loop counts `[3, 4, 9, 13, 12, 7]` (sum `48`, product
  `117936 = N(β^6 - 1)`), general Eisenstein `C_6`-DFT (`3` vanishing modes `m = 2, 3, 4`) vs.
  Gaussian `C_4`-DFT (`1` vanishing mode `m = 2`), minimal 3-count & 2-count reconstruction,
  exact `±3` determinant law on all `12` non-antipodal twist pairs, perturbation atlas polynomials
  (integer Perron ladder `3, 4, 5`, golden-ratio boundary twin `x^2 - 5x + 5`, 6-neighbor
  non-Gosper twin `x^3 - 5x^2 + 7x - 4` with root bracket `(3.205, 3.206)` & no integer root,
  periodic cycles of lengths `1, 2, 3`, coset-preserving non-tilers `m = 3, 4, 12`), abstract CAOA
  observation–evolution algebra (`[E_j, U] U⁻¹ = D_j`, telescoping, commuting `C_6` angular
  projections `Π_m`, free nonzero `C_6` orbits), and flagship unconditional non-congruent
  Patterson homometric tiling twins `D_A = [0,1,3,6,11,12,16]` vs. `D_B = [0,1,5,10,11,13,16]`
  (CRS mod `7`, cyclotomic factorizations in `ℤ[X]`, exact reciprocal polynomial homometry &
  unit-circle power spectrum equality, equal second central moments, and strict 2D Euclidean
  non-congruence via third central moments `|κ_3(D_A)| = 42 ≠ 30 = |κ_3(D_B)|`).
- Part II (`two_prime_matrix_adic_solenoid_wheel_fusion_5d.md`):
  Pure-rotation transfer multiplier `q = β / β̄ = (8 + 5ω)/7` (`7 q^2 - 11 q + 7 = 0`, `|q|_ℂ^2=1`),
  3-place product formula, Eisenstein `S`-integer loop pruning (`β = (-ω)(1 + ω β̄)`, unique pruned
  twist `β̄ ∣ (β^N - ρ^k) ↔ k ≡ -N (mod 6)`), blind Broken-DFT second-prime detector & recovery of
  `Δ_N`, `k*(N)`, and `β^N`, 4-class matrix-adic taxonomy (companion `t^2 - 2`, anisotropic
  `B_ram` vs. `B_split`, Jordan block `B_J = [[2,1],[0,2]]` with `N = 6` fixed-point separation,
  and 4D non-commuting `M_2(ℤ[ω])` pair `B_1, B_2` with carry 2-cocycle & cross-matrix carry
  non-commutativity witness), and Double-Loop Fusion `ℙ¹(C_{N,k})` (dihedral time-reversal
  `J ∘ T ∘ J⁻¹ = T⁻¹`, exact `β`-scaling covariance of `⊕_{μ,λ}`, Row-1 loop ring atlas, and
  explicit `[NULL]` additive-solenoid `J`-lift counterexample).
- Part III (`hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md`):
  5-variable isotropic `[NULL]` wall (exact anisotropy ceilings for `p = 2, 3, 5, 7`, exhaustive
  mod-8 proof for `p = 2`, Hensel-lifted 5-variable witnesses mod `8, 16, 32, 64`), flagship
  unconditional `p`-independent Carry-Defect Commutator Law for Monna digit-reversal `ρ_{p,k}`
  for ALL `p ≥ 2, k ≥ 2` (exact `k + 1` carry-cascade boundaries, exact step-2 skeleton cycle
  `r ↦ (r + 2) mod (k + 1)`, parity-split cycle structure, and `p`-independent squared
  Hilbert–Schmidt norm `‖[A, B]‖_HS^2 = 2(k + 1)`), three hybrid unitary product-balance laws
  (base-`3/2` tri-channel balance + signed resolution-trade operator `D^3 = D` + periodic orders
  `3^N - 2^N`; Pisot unit `φ` collapse vs. base-`2φ` balance; two-prime Eisenstein `q`-periodic
  orders `3 s_N^2` with zero `7`-pruning), and zero-ramification even unimodular adelic vacuum
  (`E_8` & `Λ_24` vs. ramified `A_2`, `D_4`).

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Adjugate
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.Tactic

namespace Hyperops.Paper39EisensteinPattersonSolenoidHilbert5D

open Matrix BigOperators Polynomial

/-! ============================================================================
## Part I — Eisenstein Twisted Loops, Isospectral Perturbation Atlas,
           CAOA Observation Algebra, & Non-Congruent Patterson Twins
============================================================================ -/

/-! ### I.1 Computable Eisenstein Ring `Eisen R` & Base `β = 3 + ω` Arithmetic -/

/-- Exact Eisenstein ring `R[ω] / (ω^2 + ω + 1)`, with `⟨a, b⟩` representing `a + b ω`. -/
@[ext]
structure Eisen (R : Type*) where
  a : R
  b : R
  deriving DecidableEq, Repr

namespace Eisen

section CommRingInst

variable {R : Type*} [CommRing R]

instance : Zero (Eisen R) := ⟨⟨0, 0⟩⟩
instance : One (Eisen R) := ⟨⟨1, 0⟩⟩
instance : Add (Eisen R) := ⟨fun x y ↦ ⟨x.a + y.a, x.b + y.b⟩⟩
instance : Neg (Eisen R) := ⟨fun x ↦ ⟨-x.a, -x.b⟩⟩
instance : Sub (Eisen R) := ⟨fun x y ↦ ⟨x.a - y.a, x.b - y.b⟩⟩
instance : Mul (Eisen R) :=
  ⟨fun x y ↦ ⟨x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a - x.b * y.b⟩⟩
instance : NatCast (Eisen R) := ⟨fun n ↦ ⟨n, 0⟩⟩
instance : IntCast (Eisen R) := ⟨fun n ↦ ⟨n, 0⟩⟩

@[simp] lemma zero_a : (0 : Eisen R).a = 0 := rfl
@[simp] lemma zero_b : (0 : Eisen R).b = 0 := rfl
@[simp] lemma one_a : (1 : Eisen R).a = 1 := rfl
@[simp] lemma one_b : (1 : Eisen R).b = 0 := rfl
@[simp] lemma add_a (x y : Eisen R) : (x + y).a = x.a + y.a := rfl
@[simp] lemma add_b (x y : Eisen R) : (x + y).b = x.b + y.b := rfl
@[simp] lemma neg_a (x : Eisen R) : (-x).a = -x.a := rfl
@[simp] lemma neg_b (x : Eisen R) : (-x).b = -x.b := rfl
@[simp] lemma sub_a (x y : Eisen R) : (x - y).a = x.a - y.a := rfl
@[simp] lemma sub_b (x y : Eisen R) : (x - y).b = x.b - y.b := rfl
@[simp] lemma mul_a (x y : Eisen R) : (x * y).a = x.a * y.a - x.b * y.b := rfl
@[simp] lemma mul_b (x y : Eisen R) :
    (x * y).b = x.a * y.b + x.b * y.a - x.b * y.b := rfl
@[simp] lemma natCast_a (n : ℕ) : (n : Eisen R).a = n := rfl
@[simp] lemma natCast_b (n : ℕ) : (n : Eisen R).b = 0 := rfl
@[simp] lemma intCast_a (n : ℤ) : (n : Eisen R).a = n := rfl
@[simp] lemma intCast_b (n : ℤ) : (n : Eisen R).b = 0 := rfl

instance : CommRing (Eisen R) where
  add_assoc x y z := by ext <;> simp only [add_a, add_b] <;> ring
  zero_add x := by ext <;> simp only [add_a, add_b, zero_a, zero_b, zero_add]
  add_zero x := by ext <;> simp only [add_a, add_b, zero_a, zero_b, add_zero]
  nsmul := nsmulRec
  zsmul := zsmulRec
  neg_add_cancel x := by
    ext <;> simp only [add_a, add_b, neg_a, neg_b, zero_a, zero_b, neg_add_cancel]
  add_comm x y := by ext <;> simp only [add_a, add_b] <;> ring
  left_distrib x y z := by ext <;> simp only [add_a, add_b, mul_a, mul_b] <;> ring
  right_distrib x y z := by ext <;> simp only [add_a, add_b, mul_a, mul_b] <;> ring
  zero_mul x := by ext <;> simp only [mul_a, mul_b, zero_a, zero_b] <;> ring
  mul_zero x := by ext <;> simp only [mul_a, mul_b, zero_a, zero_b] <;> ring
  mul_assoc x y z := by ext <;> simp only [mul_a, mul_b] <;> ring
  one_mul x := by ext <;> simp only [mul_a, mul_b, one_a, one_b] <;> ring
  mul_one x := by ext <;> simp only [mul_a, mul_b, one_a, one_b] <;> ring
  mul_comm x y := by ext <;> simp only [mul_a, mul_b] <;> ring
  sub_eq_add_neg x y := by
    ext <;> simp only [sub_a, sub_b, add_a, add_b, neg_a, neg_b, sub_eq_add_neg]
  natCast_zero := by ext <;> simp only [natCast_a, natCast_b, zero_a, zero_b, Nat.cast_zero]
  natCast_succ n := by
    ext <;> simp only [natCast_a, natCast_b, add_a, add_b, one_a, one_b, Nat.cast_succ, add_zero]
  intCast_ofNat n := by
    ext <;> simp only [intCast_a, intCast_b, natCast_a, natCast_b, Int.cast_natCast]
  intCast_negSucc n := by
    ext <;> simp only [intCast_a, intCast_b, neg_a, neg_b, natCast_a, natCast_b,
      Int.cast_negSucc, neg_zero]

@[simp] lemma ofNat_a (n : ℕ) [n.AtLeastTwo] :
    (no_index (OfNat.ofNat n) : Eisen R).a = OfNat.ofNat n := rfl
@[simp] lemma ofNat_b (n : ℕ) [n.AtLeastTwo] :
    (no_index (OfNat.ofNat n) : Eisen R).b = 0 := rfl

/-- Primitive cube root of unity `ω = ⟨0, 1⟩` in `Eisen R`. -/
def omega : Eisen R := ⟨0, 1⟩

/-- Primitive sixth root of unity `ρ = 1 + ω = ⟨1, 1⟩` in `Eisen R`. -/
def rho : Eisen R := ⟨1, 1⟩

/-- Eisenstein Galois conjugation `conj (a + b ω) = (a - b) - b ω`. -/
def conj (x : Eisen R) : Eisen R := ⟨x.a - x.b, -x.b⟩

/-- Eisenstein algebraic norm `N(a + b ω) = a^2 - a b + b^2`. -/
def norm (x : Eisen R) : R := x.a ^ 2 - x.a * x.b + x.b ^ 2

/-- Eisenstein trace `Tr(a + b ω) = 2 a - b`. -/
def trace (x : Eisen R) : R := 2 * x.a - x.b

lemma rho_pow0 : (rho : Eisen R) ^ 0 = ⟨1, 0⟩ := rfl
lemma rho_pow1 : (rho : Eisen R) ^ 1 = ⟨1, 1⟩ := by
  rw [pow_one]; rfl
lemma rho_pow2 : (rho : Eisen R) ^ 2 = ⟨0, 1⟩ := by
  ext <;> simp only [rho, sq, mul_a, mul_b] <;> ring
lemma rho_pow3 : (rho : Eisen R) ^ 3 = ⟨-1, 0⟩ := by
  ext <;> simp only [rho, pow_succ, pow_zero, mul_a, mul_b, one_a, one_b] <;> ring
lemma rho_pow4 : (rho : Eisen R) ^ 4 = ⟨-1, -1⟩ := by
  ext <;> simp only [rho, pow_succ, pow_zero, mul_a, mul_b, one_a, one_b] <;> ring
lemma rho_pow5 : (rho : Eisen R) ^ 5 = ⟨0, -1⟩ := by
  ext <;> simp only [rho, pow_succ, pow_zero, mul_a, mul_b, one_a, one_b] <;> ring

/-- Minimal cyclotomic relation `ω^2 + ω + 1 = 0`. -/
theorem omega_sq : (omega : Eisen R) ^ 2 + omega + 1 = 0 := by
  ext <;> simp only [omega, sq, add_a, add_b, mul_a, mul_b, one_a, one_b, zero_a, zero_b] <;> ring

/-- Exact order-3 identity `ω^3 = 1`. -/
theorem omega_cube : (omega : Eisen R) ^ 3 = 1 := by
  ext <;> simp only [omega, pow_succ, pow_zero, mul_a, mul_b, one_a, one_b] <;> ring

/-- Exact half-turn identity `ρ^3 = -1` for `ρ = 1 + ω`. -/
theorem rho_cube : (rho : Eisen R) ^ 3 = -1 := by
  rw [rho_pow3]
  ext <;> simp only [neg_a, neg_b, one_a, one_b, neg_zero]

/-- Exact order-6 identity `ρ^6 = 1`. -/
theorem rho_pow_six : (rho : Eisen R) ^ 6 = 1 := by
  have h : (rho : Eisen R) ^ 6 = ((rho : Eisen R) ^ 3) ^ 2 := by ring
  rw [h, rho_cube]
  ring

/-- Exact norm-conjugate factorization `x * conj x = ⟨norm x, 0⟩`. -/
theorem mul_conj (x : Eisen R) : x * conj x = ⟨norm x, 0⟩ := by
  ext <;> simp only [conj, norm, mul_a, mul_b] <;> ring

/-- Exact trace-conjugate sum `x + conj x = ⟨trace x, 0⟩`. -/
theorem add_conj (x : Eisen R) : x + conj x = ⟨trace x, 0⟩ := by
  ext <;> simp only [conj, trace, add_a, add_b] <;> ring

/-- Exact multiplicativity of the Eisenstein norm `N(x * y) = N(x) * N(y)`. -/
theorem norm_mul (x y : Eisen R) : norm (x * y) = norm x * norm y := by
  simp only [norm, mul_a, mul_b]
  ring

/-- Conjugation is a multiplicative endomorphism (`conj (x * y) = conj x * conj y`). -/
theorem conj_mul (x y : Eisen R) : conj (x * y) = conj x * conj y := by
  ext <;> simp only [conj, mul_a, mul_b] <;> ring

/-- Conjugation of `ρ` satisfies `conj ρ = ρ^5`. -/
theorem conj_rho_eq_pow5 : conj (rho : Eisen R) = rho ^ 5 := by
  rw [rho_pow5]
  ext
  · simp only [conj, rho]; ring
  · rfl

/-- Exact norm of `ρ^k` is `1` for all `k`. -/
theorem norm_rho_pow (k : ℕ) : norm ((rho : Eisen R) ^ k) = 1 := by
  induction k with
  | zero => simp only [pow_zero, norm, one_a, one_b]; ring
  | succ k ih =>
    rw [pow_succ, norm_mul, ih, one_mul]
    simp only [norm, rho]
    ring

/-- Explicit periodicity `ρ^(k + 6) = ρ^k`. -/
theorem rho_pow_add_six (k : ℕ) : (rho : Eisen R) ^ (k + 6) = rho ^ k := by
  rw [pow_add, rho_pow_six, mul_one]

/-- Exact periodicity `ρ^(n % 6) = ρ^n`. -/
theorem rho_pow_mod_six (n : ℕ) : (rho : Eisen R) ^ (n % 6) = rho ^ n := by
  conv_rhs => rw [← Nat.div_add_mod n 6]
  rw [pow_add, pow_mul, rho_pow_six, one_pow, one_mul]

/-- Exact 6-fold root-of-unity product factorization `∏_{k=0}^5 (x - ρ^k) = x^6 - 1`. -/
theorem prod_sub_rho_pow (x : Eisen R) :
    (∏ k : Fin 6, (x - rho ^ (k : ℕ))) = x ^ 6 - 1 := by
  rw [Fin.prod_univ_six]
  change (x - rho ^ 0) * (x - rho ^ 1) * (x - rho ^ 2) *
      (x - rho ^ 3) * (x - rho ^ 4) * (x - rho ^ 5) = x ^ 6 - 1
  rw [rho_pow0, rho_pow1, rho_pow2, rho_pow3, rho_pow4, rho_pow5]
  have hx6 : x ^ 6 = x * x * x * x * x * x := by ring
  rw [hx6]
  ext <;> simp only [sub_a, sub_b, mul_a, mul_b, one_a, one_b] <;> ring

end CommRingInst

/-- Coercion from `Eisen ℤ` to `Eisen ℚ`. -/
def toRat (x : Eisen ℤ) : Eisen ℚ := ⟨x.a, x.b⟩

end Eisen

section Beta31Arithmetic

/-- Canonical Handoff Eisenstein base `β = 3 + ω`. -/
def beta31 : Eisen ℤ := ⟨3, 1⟩

/-- Galois conjugate `β̄ = 2 - ω` of `β = 3 + ω`. -/
def betaBar : Eisen ℤ := ⟨2, -1⟩

/-- Exact norm `N(3 + ω) = 7`. -/
theorem beta31_norm : Eisen.norm beta31 = 7 := by
  simp only [Eisen.norm, beta31]
  norm_num

/-- Exact unit-rotation equivalence to `Paper35`: `(1 + ω)(3 + ω) = 2 + 3ω`. -/
theorem beta31_unit_equiv_paper35 : Eisen.rho * beta31 = ⟨2, 3⟩ := by
  ext <;> simp only [Eisen.rho, beta31, Eisen.mul_a, Eisen.mul_b] <;> norm_num

/-- Exact Galois sum and product `conj β = β̄`, `β + β̄ = 5`, and `β · β̄ = 7`. -/
theorem beta31_conj_sum_prod :
    Eisen.conj beta31 = betaBar ∧ beta31 + betaBar = 5 ∧ beta31 * betaBar = 7 := by
  refine ⟨?_, ?_, ?_⟩ <;>
    ext <;>
    simp only [Eisen.conj, beta31, betaBar, Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
      Eisen.ofNat_a, Eisen.ofNat_b] <;>
    norm_num

/-- Twisted periodic loop count `P_k(β) = N(β - ρ^k)` for any Eisenstein integer `β`. -/
def loopCount (β : Eisen ℤ) (k : Fin 6) : ℤ :=
  Eisen.norm (β - Eisen.rho ^ (k : ℕ))

/-- Exact Row-1 twisted loop counts of `β = 3 + ω`: `[3, 4, 9, 13, 12, 7]`. -/
theorem beta31_row1_counts :
    ∀ k : Fin 6, loopCount beta31 k = ![3, 4, 9, 13, 12, 7] k := by
  intro k
  fin_cases k <;> decide

/-- Exact Row-1 count sum `∑ P_{1,k} = 48 = 6(N(β) + 1)`. -/
theorem beta31_row1_sum :
    (∑ k : Fin 6, loopCount beta31 k) = 48 ∧ 48 = 6 * (Eisen.norm beta31 + 1) := by
  constructor
  · decide
  · rw [beta31_norm]; norm_num

/-- Exact Row-1 count product `∏ P_{1,k} = 117936 = N(β^6 - 1)`. -/
theorem beta31_row1_prod :
    (∏ k : Fin 6, loopCount beta31 k) = 117936 ∧
    Eisen.norm (beta31 ^ 6 - 1) = 117936 := by
  exact ⟨by decide, by decide⟩

end Beta31Arithmetic

/-! ### I.2 General Eisenstein `C_6`-DFT & Gaussian `C_4`-DFT Reconstruction Theorems -/

section GeneralC6AndC4DFT

/-- Exact 6-scaled `C_6`-DFT of a 6-tuple `P : Fin 6 → ℤ` in `Eisen ℤ`. -/
def c6DFT (P : Fin 6 → ℤ) (m : Fin 6) : Eisen ℤ :=
  ∑ k : Fin 6, (P k : Eisen ℤ) * Eisen.rho ^ (m.val * k.val)

private lemma loopCount_0 (β : Eisen ℤ) :
    loopCount β 0 = Eisen.norm β + 1 - 2 * β.a + β.b := by
  change Eisen.norm (β - Eisen.rho ^ 0) = _
  rw [Eisen.rho_pow0]
  simp only [Eisen.norm, Eisen.sub_a, Eisen.sub_b]
  ring

private lemma loopCount_1 (β : Eisen ℤ) :
    loopCount β 1 = Eisen.norm β + 1 - β.a - β.b := by
  change Eisen.norm (β - Eisen.rho ^ 1) = _
  rw [Eisen.rho_pow1]
  simp only [Eisen.norm, Eisen.sub_a, Eisen.sub_b]
  ring

private lemma loopCount_2 (β : Eisen ℤ) :
    loopCount β 2 = Eisen.norm β + 1 + β.a - 2 * β.b := by
  change Eisen.norm (β - Eisen.rho ^ 2) = _
  rw [Eisen.rho_pow2]
  simp only [Eisen.norm, Eisen.sub_a, Eisen.sub_b]
  ring

private lemma loopCount_3 (β : Eisen ℤ) :
    loopCount β 3 = Eisen.norm β + 1 + 2 * β.a - β.b := by
  change Eisen.norm (β - Eisen.rho ^ 3) = _
  rw [Eisen.rho_pow3]
  simp only [Eisen.norm, Eisen.sub_a, Eisen.sub_b]
  ring

private lemma loopCount_4 (β : Eisen ℤ) :
    loopCount β 4 = Eisen.norm β + 1 + β.a + β.b := by
  change Eisen.norm (β - Eisen.rho ^ 4) = _
  rw [Eisen.rho_pow4]
  simp only [Eisen.norm, Eisen.sub_a, Eisen.sub_b]
  ring

private lemma loopCount_5 (β : Eisen ℤ) :
    loopCount β 5 = Eisen.norm β + 1 - β.a + 2 * β.b := by
  change Eisen.norm (β - Eisen.rho ^ 5) = _
  rw [Eisen.rho_pow5]
  simp only [Eisen.norm, Eisen.sub_a, Eisen.sub_b]
  ring

private lemma c6DFT_expand (P : Fin 6 → ℤ) (m : Fin 6) :
    c6DFT P m =
      (P 0 : Eisen ℤ) * Eisen.rho ^ ((m.val * 0) % 6) +
      (P 1 : Eisen ℤ) * Eisen.rho ^ ((m.val * 1) % 6) +
      (P 2 : Eisen ℤ) * Eisen.rho ^ ((m.val * 2) % 6) +
      (P 3 : Eisen ℤ) * Eisen.rho ^ ((m.val * 3) % 6) +
      (P 4 : Eisen ℤ) * Eisen.rho ^ ((m.val * 4) % 6) +
      (P 5 : Eisen ℤ) * Eisen.rho ^ ((m.val * 5) % 6) := by
  simp only [c6DFT, Fin.sum_univ_six, Eisen.rho_pow_mod_six]
  rfl

/-- General `C_6`-DFT Mode `m = 0`: `6 · P̂_0 = 6(N(β) + 1)` for ANY Eisenstein base `β`. -/
theorem eisen_c6DFT_mode0 (β : Eisen ℤ) :
    c6DFT (loopCount β) 0 = ⟨6 * (Eisen.norm β + 1), 0⟩ := by
  rw [c6DFT_expand, loopCount_0, loopCount_1, loopCount_2, loopCount_3, loopCount_4, loopCount_5]
  change _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 0 +
      _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 0 = _
  rw [Eisen.rho_pow0]
  ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
    Eisen.intCast_a, Eisen.intCast_b, Int.cast_id] <;> ring

/-- General `C_6`-DFT Mode `m = 1`: `6 · P̂_1 = -6 β` for ANY Eisenstein base `β`. -/
theorem eisen_c6DFT_mode1 (β : Eisen ℤ) :
    c6DFT (loopCount β) 1 = -6 * β := by
  rw [c6DFT_expand, loopCount_0, loopCount_1, loopCount_2, loopCount_3, loopCount_4, loopCount_5]
  change _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 1 + _ * Eisen.rho ^ 2 +
      _ * Eisen.rho ^ 3 + _ * Eisen.rho ^ 4 + _ * Eisen.rho ^ 5 = _
  rw [Eisen.rho_pow0, Eisen.rho_pow1, Eisen.rho_pow2, Eisen.rho_pow3, Eisen.rho_pow4,
    Eisen.rho_pow5]
  ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b, Eisen.neg_a, Eisen.neg_b,
    Eisen.intCast_a, Eisen.intCast_b, Int.cast_id, Eisen.ofNat_a, Eisen.ofNat_b] <;> ring

/-- General `C_6`-DFT Vanishing Checksum Mode `m = 2`: `6 · P̂_2 = 0` for ANY `β`. -/
theorem eisen_c6DFT_mode2 (β : Eisen ℤ) :
    c6DFT (loopCount β) 2 = 0 := by
  rw [c6DFT_expand, loopCount_0, loopCount_1, loopCount_2, loopCount_3, loopCount_4, loopCount_5]
  change _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 2 + _ * Eisen.rho ^ 4 +
      _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 2 + _ * Eisen.rho ^ 4 = _
  rw [Eisen.rho_pow0, Eisen.rho_pow2, Eisen.rho_pow4]
  ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
    Eisen.intCast_a, Eisen.intCast_b, Int.cast_id, Eisen.zero_a, Eisen.zero_b] <;> ring

/-- General `C_6`-DFT Vanishing Checksum Mode `m = 3`: `6 · P̂_3 = 0` for ANY `β`. -/
theorem eisen_c6DFT_mode3 (β : Eisen ℤ) :
    c6DFT (loopCount β) 3 = 0 := by
  rw [c6DFT_expand, loopCount_0, loopCount_1, loopCount_2, loopCount_3, loopCount_4, loopCount_5]
  change _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 3 + _ * Eisen.rho ^ 0 +
      _ * Eisen.rho ^ 3 + _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 3 = _
  rw [Eisen.rho_pow0, Eisen.rho_pow3]
  ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
    Eisen.intCast_a, Eisen.intCast_b, Int.cast_id, Eisen.zero_a, Eisen.zero_b] <;> ring

/-- General `C_6`-DFT Vanishing Checksum Mode `m = 4`: `6 · P̂_4 = 0` for ANY `β`. -/
theorem eisen_c6DFT_mode4 (β : Eisen ℤ) :
    c6DFT (loopCount β) 4 = 0 := by
  rw [c6DFT_expand, loopCount_0, loopCount_1, loopCount_2, loopCount_3, loopCount_4, loopCount_5]
  change _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 4 + _ * Eisen.rho ^ 2 +
      _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 4 + _ * Eisen.rho ^ 2 = _
  rw [Eisen.rho_pow0, Eisen.rho_pow2, Eisen.rho_pow4]
  ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
    Eisen.intCast_a, Eisen.intCast_b, Int.cast_id, Eisen.zero_a, Eisen.zero_b] <;> ring

/-- General `C_6`-DFT Mode `m = 5`: `6 · P̂_5 = -6 conj β` for ANY Eisenstein base `β`. -/
theorem eisen_c6DFT_mode5 (β : Eisen ℤ) :
    c6DFT (loopCount β) 5 = -6 * Eisen.conj β := by
  rw [c6DFT_expand, loopCount_0, loopCount_1, loopCount_2, loopCount_3, loopCount_4, loopCount_5]
  change _ * Eisen.rho ^ 0 + _ * Eisen.rho ^ 5 + _ * Eisen.rho ^ 4 +
      _ * Eisen.rho ^ 3 + _ * Eisen.rho ^ 2 + _ * Eisen.rho ^ 1 = _
  rw [Eisen.rho_pow0, Eisen.rho_pow1, Eisen.rho_pow2, Eisen.rho_pow3, Eisen.rho_pow4,
    Eisen.rho_pow5]
  ext <;> simp only [Eisen.conj, Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
    Eisen.neg_a, Eisen.neg_b, Eisen.intCast_a, Eisen.intCast_b, Int.cast_id,
    Eisen.ofNat_a, Eisen.ofNat_b] <;> ring

/-- General 6-twist product law: `∏_{k=0}^5 P_k(β) = N(β^6 - 1)` for ANY `β : Eisen ℤ`. -/
theorem eisen_c6_prod_identity (β : Eisen ℤ) :
    (∏ k : Fin 6, loopCount β k) = Eisen.norm (β ^ 6 - 1) := by
  rw [← Eisen.prod_sub_rho_pow β]
  simp only [loopCount, Fin.prod_univ_six, Eisen.norm_mul]

/-- Antipodal count sum law: `P_k(β) + P_{k+3}(β) = 2(N(β) + 1)` for all `β` and `k`. -/
theorem eisen_antipodal_sum (β : Eisen ℤ) (k : Fin 6) :
    loopCount β k + loopCount β ⟨(k.val + 3) % 6, Nat.mod_lt _ (by norm_num)⟩ =
      2 * (Eisen.norm β + 1) := by
  fin_cases k
  · change loopCount β 0 + loopCount β 3 = _; rw [loopCount_0, loopCount_3]; ring
  · change loopCount β 1 + loopCount β 4 = _; rw [loopCount_1, loopCount_4]; ring
  · change loopCount β 2 + loopCount β 5 = _; rw [loopCount_2, loopCount_5]; ring
  · change loopCount β 3 + loopCount β 0 = _; rw [loopCount_3, loopCount_0]; ring
  · change loopCount β 4 + loopCount β 1 = _; rw [loopCount_4, loopCount_1]; ring
  · change loopCount β 5 + loopCount β 2 = _; rw [loopCount_5, loopCount_2]; ring

/-- Minimal 2-count & 3-count exact integer reconstruction of ANY `β = a + b ω`:
    `2 s = P_0 + P_3`, `3 a = 2 s - P_0 - P_1`, and `b = s - P_1 - a`. -/
theorem eisen_minimal_reconstruction (β : Eisen ℤ) :
    let s := Eisen.norm β + 1
    let P0 := loopCount β 0
    let P1 := loopCount β 1
    let P3 := loopCount β 3
    2 * s = P0 + P3 ∧ 3 * β.a = 2 * s - P0 - P1 ∧ β.b = s - P1 - β.a := by
  dsimp only
  rw [loopCount_0, loopCount_1, loopCount_3]
  refine ⟨by ring, by ring, by ring⟩

/-- Trace coefficient `c_k = Tr(ρ^{-k})` for the linear twist system `s - P_k = c_k a + d_k b`. -/
def twistC (k : Fin 6) : ℤ := ![2, 1, -1, -2, -1, 1] k

/-- Trace coefficient `d_k = Tr(ω ρ^{-k})` for the linear twist system `s - P_k = c_k a + d_k b`. -/
def twistD (k : Fin 6) : ℤ := ![-1, 1, 2, 1, -1, -2] k

/-- Exact linear trace equation `N(β) + 1 - P_k(β) = c_k a + d_k b` for all `β` and `k`. -/
theorem eisen_twist_linear_system (β : Eisen ℤ) (k : Fin 6) :
    Eisen.norm β + 1 - loopCount β k = twistC k * β.a + twistD k * β.b := by
  fin_cases k
  · change _ - loopCount β 0 = 2 * β.a + (-1) * β.b; rw [loopCount_0]; ring
  · change _ - loopCount β 1 = 1 * β.a + 1 * β.b; rw [loopCount_1]; ring
  · change _ - loopCount β 2 = (-1) * β.a + 2 * β.b; rw [loopCount_2]; ring
  · change _ - loopCount β 3 = (-2) * β.a + 1 * β.b; rw [loopCount_3]; ring
  · change _ - loopCount β 4 = (-1) * β.a + (-1) * β.b; rw [loopCount_4]; ring
  · change _ - loopCount β 5 = 1 * β.a + (-2) * β.b; rw [loopCount_5]; ring

/-- Complete Twist-Pair Determinant Law: `det [[c_{k1}, d_{k1}], [c_{k2}, d_{k2}]]` equals `0`
    iff `k1 ≡ k2 (mod 3)`, and equals `±3` for EVERY non-antipodal twist pair! -/
theorem eisen_twist_pair_det (k1 k2 : Fin 6) :
    let d := twistC k1 * twistD k2 - twistD k1 * twistC k2
    (k1.val % 3 = k2.val % 3 → d = 0) ∧
    (k1.val % 3 ≠ k2.val % 3 → d = 3 ∨ d = -3) := by
  fin_cases k1 <;> fin_cases k2 <;> decide

/-- There are exactly `12` unordered non-antipodal twist pairs `(k1 < k2, k1 ≢ k2 mod 3)`. -/
theorem eisen_non_antipodal_pair_count :
    ((Finset.univ : Finset (Fin 6 × Fin 6)).filter
      (fun p ↦ p.1 < p.2 ∧ p.1.val % 3 ≠ p.2.val % 3)).card = 12 := by
  decide

/-- Exact Gaussian ring `R[i] / (i^2 + 1)`, with `⟨a, b⟩` representing `a + b i`. -/
@[ext]
structure Gauss (R : Type*) where
  a : R
  b : R
  deriving DecidableEq, Repr

namespace Gauss

variable {R : Type*} [CommRing R]

instance : Zero (Gauss R) := ⟨⟨0, 0⟩⟩
instance : One (Gauss R) := ⟨⟨1, 0⟩⟩
instance : Add (Gauss R) := ⟨fun x y ↦ ⟨x.a + y.a, x.b + y.b⟩⟩
instance : Neg (Gauss R) := ⟨fun x ↦ ⟨-x.a, -x.b⟩⟩
instance : Sub (Gauss R) := ⟨fun x y ↦ ⟨x.a - y.a, x.b - y.b⟩⟩
instance : Mul (Gauss R) :=
  ⟨fun x y ↦ ⟨x.a * y.a - x.b * y.b, x.a * y.b + x.b * y.a⟩⟩
instance : NatCast (Gauss R) := ⟨fun n ↦ ⟨n, 0⟩⟩
instance : IntCast (Gauss R) := ⟨fun n ↦ ⟨n, 0⟩⟩

@[simp] lemma zero_a : (0 : Gauss R).a = 0 := rfl
@[simp] lemma zero_b : (0 : Gauss R).b = 0 := rfl
@[simp] lemma one_a : (1 : Gauss R).a = 1 := rfl
@[simp] lemma one_b : (1 : Gauss R).b = 0 := rfl
@[simp] lemma add_a (x y : Gauss R) : (x + y).a = x.a + y.a := rfl
@[simp] lemma add_b (x y : Gauss R) : (x + y).b = x.b + y.b := rfl
@[simp] lemma neg_a (x : Gauss R) : (-x).a = -x.a := rfl
@[simp] lemma neg_b (x : Gauss R) : (-x).b = -x.b := rfl
@[simp] lemma sub_a (x y : Gauss R) : (x - y).a = x.a - y.a := rfl
@[simp] lemma sub_b (x y : Gauss R) : (x - y).b = x.b - y.b := rfl
@[simp] lemma mul_a (x y : Gauss R) : (x * y).a = x.a * y.a - x.b * y.b := rfl
@[simp] lemma mul_b (x y : Gauss R) : (x * y).b = x.a * y.b + x.b * y.a := rfl
@[simp] lemma natCast_a (n : ℕ) : (n : Gauss R).a = n := rfl
@[simp] lemma natCast_b (n : ℕ) : (n : Gauss R).b = 0 := rfl
@[simp] lemma intCast_a (n : ℤ) : (n : Gauss R).a = n := rfl
@[simp] lemma intCast_b (n : ℤ) : (n : Gauss R).b = 0 := rfl

instance : CommRing (Gauss R) where
  add_assoc x y z := by ext <;> simp only [add_a, add_b] <;> ring
  zero_add x := by ext <;> simp only [add_a, add_b, zero_a, zero_b, zero_add]
  add_zero x := by ext <;> simp only [add_a, add_b, zero_a, zero_b, add_zero]
  nsmul := nsmulRec
  zsmul := zsmulRec
  neg_add_cancel x := by
    ext <;> simp only [add_a, add_b, neg_a, neg_b, zero_a, zero_b, neg_add_cancel]
  add_comm x y := by ext <;> simp only [add_a, add_b] <;> ring
  left_distrib x y z := by ext <;> simp only [add_a, add_b, mul_a, mul_b] <;> ring
  right_distrib x y z := by ext <;> simp only [add_a, add_b, mul_a, mul_b] <;> ring
  zero_mul x := by ext <;> simp only [mul_a, mul_b, zero_a, zero_b] <;> ring
  mul_zero x := by ext <;> simp only [mul_a, mul_b, zero_a, zero_b] <;> ring
  mul_assoc x y z := by ext <;> simp only [mul_a, mul_b] <;> ring
  one_mul x := by ext <;> simp only [mul_a, mul_b, one_a, one_b] <;> ring
  mul_one x := by ext <;> simp only [mul_a, mul_b, one_a, one_b] <;> ring
  mul_comm x y := by ext <;> simp only [mul_a, mul_b] <;> ring
  sub_eq_add_neg x y := by
    ext <;> simp only [sub_a, sub_b, add_a, add_b, neg_a, neg_b, sub_eq_add_neg]
  natCast_zero := by ext <;> simp only [natCast_a, natCast_b, zero_a, zero_b, Nat.cast_zero]
  natCast_succ n := by
    ext <;> simp only [natCast_a, natCast_b, add_a, add_b, one_a, one_b, Nat.cast_succ, add_zero]
  intCast_ofNat n := by
    ext <;> simp only [intCast_a, intCast_b, natCast_a, natCast_b, Int.cast_natCast]
  intCast_negSucc n := by
    ext <;> simp only [intCast_a, intCast_b, neg_a, neg_b, natCast_a, natCast_b,
      Int.cast_negSucc, neg_zero]

@[simp] lemma ofNat_a (n : ℕ) [n.AtLeastTwo] :
    (no_index (OfNat.ofNat n) : Gauss R).a = OfNat.ofNat n := rfl
@[simp] lemma ofNat_b (n : ℕ) [n.AtLeastTwo] :
    (no_index (OfNat.ofNat n) : Gauss R).b = 0 := rfl

/-- Imaginary unit `i = ⟨0, 1⟩` in `Gauss R`. -/
def I : Gauss R := ⟨0, 1⟩

/-- Gaussian conjugation `conj (a + b i) = a - b i`. -/
def conj (x : Gauss R) : Gauss R := ⟨x.a, -x.b⟩

/-- Gaussian norm `N(a + b i) = a^2 + b^2`. -/
def norm (x : Gauss R) : R := x.a ^ 2 + x.b ^ 2

lemma I_pow0 : (I : Gauss R) ^ 0 = ⟨1, 0⟩ := rfl
lemma I_pow1 : (I : Gauss R) ^ 1 = ⟨0, 1⟩ := by rw [pow_one]; rfl
lemma I_pow2 : (I : Gauss R) ^ 2 = ⟨-1, 0⟩ := by
  ext <;> simp only [I, sq, mul_a, mul_b] <;> ring
lemma I_pow3 : (I : Gauss R) ^ 3 = ⟨0, -1⟩ := by
  ext <;> simp only [I, pow_succ, pow_zero, mul_a, mul_b, one_a, one_b] <;> ring
lemma I_pow4 : (I : Gauss R) ^ 4 = 1 := by
  ext <;> simp only [I, pow_succ, pow_zero, mul_a, mul_b, one_a, one_b] <;> ring
lemma I_pow_mod_four (n : ℕ) : (I : Gauss R) ^ (n % 4) = I ^ n := by
  conv_rhs => rw [← Nat.div_add_mod n 4]
  rw [pow_add, pow_mul, I_pow4, one_pow, one_mul]

end Gauss

/-- Twisted Gaussian loop count `P_k^{(4)}(γ) = N(γ - i^k)`. -/
def gaussLoopCount (γ : Gauss ℤ) (k : Fin 4) : ℤ :=
  Gauss.norm (γ - Gauss.I ^ (k : ℕ))

/-- Exact 4-scaled Gaussian `C_4`-DFT in `Gauss ℤ`. -/
def c4DFT (P : Fin 4 → ℤ) (m : Fin 4) : Gauss ℤ :=
  ∑ k : Fin 4, (P k : Gauss ℤ) * Gauss.I ^ (m.val * k.val)

private lemma gaussLoopCount_0 (γ : Gauss ℤ) :
    gaussLoopCount γ 0 = Gauss.norm γ + 1 - 2 * γ.a := by
  change Gauss.norm (γ - Gauss.I ^ 0) = _
  rw [Gauss.I_pow0]; simp only [Gauss.norm, Gauss.sub_a, Gauss.sub_b]; ring

private lemma gaussLoopCount_1 (γ : Gauss ℤ) :
    gaussLoopCount γ 1 = Gauss.norm γ + 1 - 2 * γ.b := by
  change Gauss.norm (γ - Gauss.I ^ 1) = _
  rw [Gauss.I_pow1]; simp only [Gauss.norm, Gauss.sub_a, Gauss.sub_b]; ring

private lemma gaussLoopCount_2 (γ : Gauss ℤ) :
    gaussLoopCount γ 2 = Gauss.norm γ + 1 + 2 * γ.a := by
  change Gauss.norm (γ - Gauss.I ^ 2) = _
  rw [Gauss.I_pow2]; simp only [Gauss.norm, Gauss.sub_a, Gauss.sub_b]; ring

private lemma gaussLoopCount_3 (γ : Gauss ℤ) :
    gaussLoopCount γ 3 = Gauss.norm γ + 1 + 2 * γ.b := by
  change Gauss.norm (γ - Gauss.I ^ 3) = _
  rw [Gauss.I_pow3]; simp only [Gauss.norm, Gauss.sub_a, Gauss.sub_b]; ring

private lemma c4DFT_expand (P : Fin 4 → ℤ) (m : Fin 4) :
    c4DFT P m =
      (P 0 : Gauss ℤ) * Gauss.I ^ ((m.val * 0) % 4) +
      (P 1 : Gauss ℤ) * Gauss.I ^ ((m.val * 1) % 4) +
      (P 2 : Gauss ℤ) * Gauss.I ^ ((m.val * 2) % 4) +
      (P 3 : Gauss ℤ) * Gauss.I ^ ((m.val * 3) % 4) := by
  simp only [c4DFT, Fin.sum_univ_four, Gauss.I_pow_mod_four]
  rfl

/-- General Gaussian `C_4`-DFT Theorem: `1` vanishing mode (`m = 2`, vs. `3` for Eisenstein `C_6`),
    with `4 P̂_0 = 4(N(γ)+1)`, `4 P̂_1 = -4 γ`, `4 P̂_2 = 0`, `4 P̂_3 = -4 conj γ`. -/
theorem gauss_c4DFT_modes (γ : Gauss ℤ) :
    c4DFT (gaussLoopCount γ) 0 = ⟨4 * (Gauss.norm γ + 1), 0⟩ ∧
    c4DFT (gaussLoopCount γ) 1 = -4 * γ ∧
    c4DFT (gaussLoopCount γ) 2 = 0 ∧
    c4DFT (gaussLoopCount γ) 3 = -4 * Gauss.conj γ := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · rw [c4DFT_expand, gaussLoopCount_0, gaussLoopCount_1, gaussLoopCount_2, gaussLoopCount_3]
    change _ * Gauss.I ^ 0 + _ * Gauss.I ^ 0 + _ * Gauss.I ^ 0 + _ * Gauss.I ^ 0 = _
    rw [Gauss.I_pow0]
    ext <;> simp only [Gauss.add_a, Gauss.add_b, Gauss.mul_a, Gauss.mul_b,
      Gauss.intCast_a, Gauss.intCast_b, Int.cast_id] <;> ring
  · rw [c4DFT_expand, gaussLoopCount_0, gaussLoopCount_1, gaussLoopCount_2, gaussLoopCount_3]
    change _ * Gauss.I ^ 0 + _ * Gauss.I ^ 1 + _ * Gauss.I ^ 2 + _ * Gauss.I ^ 3 = _
    rw [Gauss.I_pow0, Gauss.I_pow1, Gauss.I_pow2, Gauss.I_pow3]
    ext <;> simp only [Gauss.add_a, Gauss.add_b, Gauss.mul_a, Gauss.mul_b, Gauss.neg_a,
      Gauss.neg_b, Gauss.intCast_a, Gauss.intCast_b, Int.cast_id,
      Gauss.ofNat_a, Gauss.ofNat_b] <;> ring
  · rw [c4DFT_expand, gaussLoopCount_0, gaussLoopCount_1, gaussLoopCount_2, gaussLoopCount_3]
    change _ * Gauss.I ^ 0 + _ * Gauss.I ^ 2 + _ * Gauss.I ^ 0 + _ * Gauss.I ^ 2 = _
    rw [Gauss.I_pow0, Gauss.I_pow2]
    ext <;> simp only [Gauss.add_a, Gauss.add_b, Gauss.mul_a, Gauss.mul_b,
      Gauss.intCast_a, Gauss.intCast_b, Int.cast_id, Gauss.zero_a, Gauss.zero_b] <;> ring
  · rw [c4DFT_expand, gaussLoopCount_0, gaussLoopCount_1, gaussLoopCount_2, gaussLoopCount_3]
    change _ * Gauss.I ^ 0 + _ * Gauss.I ^ 3 + _ * Gauss.I ^ 2 + _ * Gauss.I ^ 1 = _
    rw [Gauss.I_pow0, Gauss.I_pow1, Gauss.I_pow2, Gauss.I_pow3]
    ext <;> simp only [Gauss.conj, Gauss.add_a, Gauss.add_b, Gauss.mul_a, Gauss.mul_b,
      Gauss.neg_a, Gauss.neg_b, Gauss.intCast_a, Gauss.intCast_b, Int.cast_id,
      Gauss.ofNat_a, Gauss.ofNat_b] <;> ring

/-- Gaussian 4-twist product law `∏_{k=0}^3 P_k^{(4)}(γ) = N(γ^4 - 1)` and minimal 3-count
    reconstruction (`2 s = P_0 + P_2`, `2 a = s - P_0`, `2 b = s - P_1`). -/
theorem gauss_c4_prod_and_reconstruct (γ : Gauss ℤ) :
    (∏ k : Fin 4, gaussLoopCount γ k) = Gauss.norm (γ ^ 4 - 1) ∧
    gaussLoopCount γ 0 + gaussLoopCount γ 2 = 2 * (Gauss.norm γ + 1) ∧
    2 * γ.a = (Gauss.norm γ + 1) - gaussLoopCount γ 0 ∧
    2 * γ.b = (Gauss.norm γ + 1) - gaussLoopCount γ 1 := by
  rw [Fin.prod_univ_four, gaussLoopCount_0, gaussLoopCount_1, gaussLoopCount_2, gaussLoopCount_3]
  have h4 : γ ^ 4 = γ * γ * γ * γ := by ring
  rw [h4]
  simp only [Gauss.norm, Gauss.sub_a, Gauss.sub_b, Gauss.mul_a, Gauss.mul_b,
    Gauss.one_a, Gauss.one_b]
  refine ⟨by ring, by ring, by ring, by ring⟩

end GeneralC6AndC4DFT

/-! ### I.3 Perturbation Atlas Polynomials, Perron Eigenvalues, Cycles, & Non-Tilers -/

section PerturbationAtlas

/-- Canonical Gosper Bandt–Wang 6-neighbor transition matrix `M_N(D_0)`. -/
def matGosperD0 : Matrix (Fin 6) (Fin 6) ℤ :=
  Matrix.of fun i j ↦
    if i = j then 2
    else match i.val, j.val with
      | 0, 2 | 1, 0 | 2, 4 | 3, 1 | 4, 5 | 5, 3 => 1
      | _, _ => 0

/-- 6-neighbor non-Gosper twin transition matrix `M_N(S1_u3)` (`1 ↦ 1 - β`). -/
def matTwinS1u3 : Matrix (Fin 6) (Fin 6) ℤ :=
  Matrix.of fun i j ↦
    match i.val, j.val with
      | 0, 0 | 0, 2 | 1, 1 | 4, 4 | 5, 3 | 5, 5 => 2
      | 1, 0 | 1, 3 | 2, 2 | 2, 4 | 3, 1 | 3, 3 | 4, 2 | 4, 5 => 1
      | _, _ => 0

/-- Canonical Gosper `D_0` has uniform out-degree `3` (Perron eigenvalue `ρ = 3`) and exact
    characteristic polynomial `(x - 3)(x - 1)(x^2 - 5x + 7)(x^2 - 3x + 3)`. -/
theorem gosper_D0_perron_and_charpoly (x : ℤ) :
    (∀ i : Fin 6, (∑ j : Fin 6, matGosperD0 i j) = 3) ∧
    Matrix.det (x • (1 : Matrix (Fin 6) (Fin 6) ℤ) - matGosperD0) =
      (x - 3) * (x - 1) * (x ^ 2 - 5 * x + 7) * (x ^ 2 - 3 * x + 3) := by
  constructor
  · intro i; fin_cases i <;> decide
  · let σ : Equiv.Perm (Fin 6) :=
      { toFun := fun i ↦ match i.val with
          | 0 => 0 | 1 => 2 | 2 => 4 | 3 => 5 | 4 => 3 | _ => 1
        invFun := fun i ↦ match i.val with
          | 0 => 0 | 1 => 5 | 2 => 1 | 3 => 4 | 4 => 2 | _ => 3
        left_inv := by intro i; fin_cases i <;> decide
        right_inv := by intro i; fin_cases i <;> decide }
    let C : Matrix (Fin 6) (Fin 6) ℤ :=
      Matrix.of fun i j ↦
        if i = j then x - 2
        else if (i.val + 1) % 6 = j.val then -1
        else 0
    have hconj : (x • (1 : Matrix (Fin 6) (Fin 6) ℤ) - matGosperD0).submatrix σ σ = C := by
      ext i j
      by_cases hij : i = j
      · subst hij
        simp only [Matrix.submatrix_apply, Matrix.sub_apply, Matrix.smul_apply,
          Matrix.one_apply_eq, smul_eq_mul, mul_one, C, Matrix.of_apply, ↓reduceIte]
        have hdiag : matGosperD0 (σ i) (σ i) = 2 := by
          fin_cases i <;> decide
        rw [hdiag]
      · have hσ : σ i ≠ σ j := fun h ↦ hij (σ.injective h)
        simp only [Matrix.submatrix_apply, Matrix.sub_apply, Matrix.smul_apply,
          Matrix.one_apply_ne hσ, smul_eq_mul, mul_zero, zero_sub, C, Matrix.of_apply, hij,
          ↓reduceIte]
        fin_cases i <;> fin_cases j <;> first | exact absurd rfl hij | decide
    have hdet_eq :
        Matrix.det (x • (1 : Matrix (Fin 6) (Fin 6) ℤ) - matGosperD0) = Matrix.det C := by
      rw [← hconj, Matrix.det_submatrix_equiv_self]
    rw [hdet_eq, Matrix.det_succ_row_zero, Fin.sum_univ_six]
    have hC0 : C 0 0 = x - 2 ∧ C 0 1 = -1 ∧ C 0 2 = 0 ∧ C 0 3 = 0 ∧ C 0 4 = 0 ∧ C 0 5 = 0 :=
      ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
    simp only [hC0, zero_mul, mul_zero, add_zero, Fin.val_zero, Fin.val_one, pow_zero, pow_one,
      one_mul, neg_mul]
    have hU : (C.submatrix Fin.succ (Fin.succAbove 0)).IsUpperTriangular := by
      intro i j hij
      fin_cases i <;> fin_cases j <;>
        simp only [id_eq, Fin.lt_def] at hij <;>
        first | omega | rfl
    let τ : Equiv.Perm (Fin 5) :=
      { toFun := fun j ↦ match j.val with | 0 => 1 | 1 => 2 | 2 => 3 | 3 => 4 | _ => 0
        invFun := fun j ↦ match j.val with | 0 => 4 | 1 => 0 | 2 => 1 | 3 => 2 | _ => 3
        left_inv := by intro j; fin_cases j <;> decide
        right_inv := by intro j; fin_cases j <;> decide }
    have hτsign : Equiv.Perm.sign τ = 1 := by decide
    have hL : ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ).IsLowerTriangular := by
      intro i j hij
      fin_cases i <;> fin_cases j <;>
        simp only [OrderDual.toDual_lt_toDual, Fin.lt_def] at hij <;>
        first | omega | rfl
    have hdetL : Matrix.det (C.submatrix Fin.succ (Fin.succAbove 1)) = -1 := by
      have hperm : Matrix.det ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ) =
          Matrix.det (C.submatrix Fin.succ (Fin.succAbove 1)) := by
        rw [Matrix.det_permute', hτsign, Units.val_one, Int.cast_one, one_mul]
      rw [← hperm, Matrix.det_of_isLowerTriangular _ hL, Fin.prod_univ_five]
      have hd :
          ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ) 0 0 = -1 ∧
          ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ) 1 1 = -1 ∧
          ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ) 2 2 = -1 ∧
          ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ) 3 3 = -1 ∧
          ((C.submatrix Fin.succ (Fin.succAbove 1)).submatrix id τ) 4 4 = -1 :=
        ⟨rfl, rfl, rfl, rfl, rfl⟩
      rw [hd.1, hd.2.1, hd.2.2.1, hd.2.2.2.1, hd.2.2.2.2]
      norm_num
    rw [Matrix.det_of_isUpperTriangular hU, hdetL, Fin.prod_univ_five]
    have hUdiag :
        (C.submatrix Fin.succ (Fin.succAbove 0)) 0 0 = x - 2 ∧
        (C.submatrix Fin.succ (Fin.succAbove 0)) 1 1 = x - 2 ∧
        (C.submatrix Fin.succ (Fin.succAbove 0)) 2 2 = x - 2 ∧
        (C.submatrix Fin.succ (Fin.succAbove 0)) 3 3 = x - 2 ∧
        (C.submatrix Fin.succ (Fin.succAbove 0)) 4 4 = x - 2 := ⟨rfl, rfl, rfl, rfl, rfl⟩
    rw [hUdiag.1, hUdiag.2.1, hUdiag.2.2.1, hUdiag.2.2.2.1, hUdiag.2.2.2.2]
    ring

/-- 6-neighbor non-Gosper twin `S1_u3` breaks uniform out-degree into `(4, 4, 2, 2, 4, 4)` and
    has exact characteristic polynomial `x (x^2 - 5x + 7)(x^3 - 5x^2 + 7x - 4)`. -/
theorem twin_S1u3_rows_and_charpoly (x : ℤ) :
    (∀ i : Fin 6, (∑ j : Fin 6, matTwinS1u3 i j) = ![4, 4, 2, 2, 4, 4] i) ∧
    Matrix.det (x • (1 : Matrix (Fin 6) (Fin 6) ℤ) - matTwinS1u3) =
      x * (x ^ 2 - 5 * x + 7) * (x ^ 3 - 5 * x ^ 2 + 7 * x - 4) := by
  constructor
  · intro i; fin_cases i <;> decide
  · let A : Matrix (Fin 6) (Fin 6) ℤ :=
      Matrix.of fun i j ↦ match i.val, j.val with
        | 0, 0 | 1, 1 | 4, 4 | 5, 5 => x - 2
        | 2, 2 | 3, 3 => x - 1
        | 0, 2 | 5, 3 => -2
        | 1, 0 | 1, 3 | 2, 4 | 3, 1 | 4, 2 | 4, 5 => -1
        | _, _ => 0
    have hA : x • (1 : Matrix (Fin 6) (Fin 6) ℤ) - matTwinS1u3 = A := by
      ext i j
      by_cases hij : i = j
      · subst hij
        simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_eq, smul_eq_mul, mul_one]
        fin_cases i <;> rfl
      · simp only [Matrix.sub_apply, Matrix.smul_apply, Matrix.one_apply_ne hij, smul_eq_mul,
          mul_zero, zero_sub]
        fin_cases i <;> fin_cases j <;> first | exact absurd rfl hij | rfl
    rw [hA]
    let M0 : Matrix (Fin 5) (Fin 5) ℤ :=
      Matrix.of fun i j ↦ match i.val, j.val with
        | 0, 0 | 3, 3 | 4, 4 => x - 2
        | 1, 1 | 2, 2 => x - 1
        | 4, 2 => -2
        | 0, 2 | 1, 3 | 2, 0 | 3, 1 | 3, 4 => -1
        | _, _ => 0
    let M2 : Matrix (Fin 5) (Fin 5) ℤ :=
      Matrix.of fun i j ↦ match i.val, j.val with
        | 0, 1 | 3, 3 | 4, 4 => x - 2
        | 2, 2 => x - 1
        | 4, 2 => -2
        | 0, 0 | 0, 2 | 1, 3 | 2, 1 | 3, 4 => -1
        | _, _ => 0
    have hM0 : A.submatrix Fin.succ (Fin.succAbove 0) = M0 := by
      ext i j; fin_cases i <;> fin_cases j <;> rfl
    have hM2 : A.submatrix Fin.succ (Fin.succAbove 2) = M2 := by
      ext i j; fin_cases i <;> fin_cases j <;> rfl
    rw [Matrix.det_succ_row_zero, Fin.sum_univ_six]
    have hA0 : A 0 0 = x - 2 ∧ A 0 1 = 0 ∧ A 0 2 = -2 ∧ A 0 3 = 0 ∧ A 0 4 = 0 ∧ A 0 5 = 0 :=
      ⟨rfl, rfl, rfl, rfl, rfl, rfl⟩
    simp only [hA0, hM0, hM2, zero_mul, mul_zero, add_zero, Fin.val_zero, Fin.val_two,
      pow_zero, one_mul]
    have hdetM0 : Matrix.det M0 = (x - 2) * (x ^ 2 - 3 * x + 1) ^ 2 := by
      let B0 : Matrix (Fin 4) (Fin 4) ℤ :=
        Matrix.of fun i j ↦ match i.val, j.val with
          | 0, 0 | 1, 1 => x - 1
          | 2, 2 | 3, 3 => x - 2
          | 3, 1 => -2
          | 0, 2 | 2, 0 | 2, 3 => -1
          | _, _ => 0
      let B2 : Matrix (Fin 4) (Fin 4) ℤ :=
        Matrix.of fun i j ↦ match i.val, j.val with
          | 0, 1 => x - 1
          | 2, 2 | 3, 3 => x - 2
          | 0, 2 | 1, 0 | 2, 1 | 2, 3 => -1
          | _, _ => 0
      have hB0 : M0.submatrix Fin.succ (Fin.succAbove 0) = B0 := by
        ext i j; fin_cases i <;> fin_cases j <;> rfl
      have hB2 : M0.submatrix Fin.succ (Fin.succAbove 2) = B2 := by
        ext i j; fin_cases i <;> fin_cases j <;> rfl
      rw [Matrix.det_succ_row_zero, Fin.sum_univ_five]
      have hm0 : M0 0 0 = x - 2 ∧ M0 0 1 = 0 ∧ M0 0 2 = -1 ∧ M0 0 3 = 0 ∧ M0 0 4 = 0 :=
        ⟨rfl, rfl, rfl, rfl, rfl⟩
      simp only [hm0, hB0, hB2, zero_mul, mul_zero, add_zero, Fin.val_zero, Fin.val_two,
        pow_zero, one_mul]
      have hdetB0 : Matrix.det B0 = (x - 1) * (x - 2) * (x ^ 2 - 3 * x + 1) := by
        let T0 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 0, 0 => x - 1 | 1, 1 | 2, 2 => x - 2 | 1, 2 => -1 | 2, 0 => -2 | _, _ => 0
        let T2 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 0, 1 => x - 1 | 2, 2 => x - 2 | 1, 0 | 1, 2 => -1 | 2, 1 => -2 | _, _ => 0
        have hT0 : B0.submatrix Fin.succ (Fin.succAbove 0) = T0 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        have hT2 : B0.submatrix Fin.succ (Fin.succAbove 2) = T2 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        rw [Matrix.det_succ_row_zero, Fin.sum_univ_four]
        have hb0 : B0 0 0 = x - 1 ∧ B0 0 1 = 0 ∧ B0 0 2 = -1 ∧ B0 0 3 = 0 := ⟨rfl, rfl, rfl, rfl⟩
        simp only [hb0, hT0, hT2, zero_mul, mul_zero, add_zero, Fin.val_zero, Fin.val_two,
          pow_zero, one_mul]
        rw [Matrix.det_fin_three, Matrix.det_fin_three]
        simp only [T0, T2, Matrix.of_apply, Fin.val_zero, Fin.val_one, Fin.val_two]
        ring
      have hdetB2 : Matrix.det B2 = (x - 2) * (x ^ 2 - 3 * x + 1) := by
        let S1 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 1, 1 | 2, 2 => x - 2 | 0, 0 | 1, 2 => -1 | _, _ => 0
        let S2 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 2, 2 => x - 2 | 0, 0 | 1, 1 | 1, 2 => -1 | _, _ => 0
        have hS1 : B2.submatrix Fin.succ (Fin.succAbove 1) = S1 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        have hS2 : B2.submatrix Fin.succ (Fin.succAbove 2) = S2 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        rw [Matrix.det_succ_row_zero, Fin.sum_univ_four]
        have hb2 : B2 0 0 = 0 ∧ B2 0 1 = x - 1 ∧ B2 0 2 = -1 ∧ B2 0 3 = 0 := ⟨rfl, rfl, rfl, rfl⟩
        simp only [hb2, hS1, hS2, zero_mul, mul_zero, add_zero, zero_add, Fin.val_one, Fin.val_two,
          pow_one]
        rw [Matrix.det_fin_three, Matrix.det_fin_three]
        simp only [S1, S2, Matrix.of_apply, Fin.val_zero, Fin.val_one, Fin.val_two]
        ring
      rw [hdetB0, hdetB2]
      ring
    have hdetM2 : Matrix.det M2 = 2 := by
      have hM2_swap : Matrix.det M2 = - Matrix.det (M2.submatrix (Equiv.swap 0 1) id) := by
        rw [Matrix.det_permute, Equiv.Perm.sign_swap (by decide : (0 : Fin 5) ≠ 1)]
        norm_num
      let N2 : Matrix (Fin 5) (Fin 5) ℤ :=
        Matrix.of fun i j ↦ match i.val, j.val with
          | 1, 1 | 3, 3 | 4, 4 => x - 2
          | 2, 2 => x - 1
          | 4, 2 => -2
          | 0, 3 | 1, 0 | 1, 2 | 2, 1 | 3, 4 => -1
          | _, _ => 0
      have hN2 : M2.submatrix (Equiv.swap 0 1) id = N2 := by
        ext i j; fin_cases i <;> fin_cases j <;> rfl
      rw [hM2_swap, hN2, Matrix.det_succ_row_zero, Fin.sum_univ_five]
      have hn0 : N2 0 0 = 0 ∧ N2 0 1 = 0 ∧ N2 0 2 = 0 ∧ N2 0 3 = -1 ∧ N2 0 4 = 0 :=
        ⟨rfl, rfl, rfl, rfl, rfl⟩
      simp only [hn0, zero_mul, mul_zero, add_zero, zero_add]
      let K : Matrix (Fin 4) (Fin 4) ℤ :=
        Matrix.of fun i j ↦ match i.val, j.val with
          | 0, 1 | 3, 3 => x - 2
          | 1, 2 => x - 1
          | 3, 2 => -2
          | 0, 0 | 0, 2 | 1, 1 | 2, 3 => -1
          | _, _ => 0
      have hK : N2.submatrix Fin.succ (Fin.succAbove 3) = K := by
        ext i j; fin_cases i <;> fin_cases j <;> rfl
      rw [hK]
      have hdetK : Matrix.det K = -2 := by
        let K0 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 0, 1 => x - 1 | 2, 2 => x - 2 | 2, 1 => -2 | 0, 0 | 1, 2 => -1 | _, _ => 0
        let K1 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 0, 1 => x - 1 | 2, 2 => x - 2 | 2, 1 => -2 | 1, 2 => -1 | _, _ => 0
        let K2 : Matrix (Fin 3) (Fin 3) ℤ :=
          Matrix.of fun i j ↦ match i.val, j.val with
            | 2, 2 => x - 2 | 0, 1 | 1, 2 => -1 | _, _ => 0
        have hK0 : K.submatrix Fin.succ (Fin.succAbove 0) = K0 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        have hK1 : K.submatrix Fin.succ (Fin.succAbove 1) = K1 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        have hK2 : K.submatrix Fin.succ (Fin.succAbove 2) = K2 := by
          ext i j; fin_cases i <;> fin_cases j <;> rfl
        rw [Matrix.det_succ_row_zero, Fin.sum_univ_four]
        have hk0 : K 0 0 = -1 ∧ K 0 1 = x - 2 ∧ K 0 2 = -1 ∧ K 0 3 = 0 := ⟨rfl, rfl, rfl, rfl⟩
        simp only [hk0, hK0, hK1, hK2, zero_mul, mul_zero, add_zero, Fin.val_zero, Fin.val_one,
          Fin.val_two, pow_zero, pow_one, one_mul]
        rw [Matrix.det_fin_three, Matrix.det_fin_three, Matrix.det_fin_three]
        simp only [K0, K1, K2, Matrix.of_apply, Fin.val_zero, Fin.val_one, Fin.val_two]
        ring
      rw [hdetK]
      norm_num
    rw [hdetM0, hdetM2]
    ring

/-- Exact root bracket `(3.205, 3.206)` for the `S1_u3` cubic `x^3 - 5x^2 + 7x - 4 = 0`. -/
theorem twin_S1u3_cubic_root_bracket :
    let f : ℚ → ℚ := fun x ↦ x ^ 3 - 5 * x ^ 2 + 7 * x - 4
    f (3205 / 1000) < 0 ∧ 0 < f (3206 / 1000) := by
  dsimp only
  constructor <;> norm_num

/-- Unconditional proof that the `S1_u3` Perron cubic `x^3 - 5x^2 + 7x - 4` has NO integer root
    (hence is irreducible over `ℚ`!). -/
theorem twin_S1u3_cubic_no_int_root (n : ℤ) :
    n ^ 3 - 5 * n ^ 2 + 7 * n - 4 ≠ 0 := by
  intro h
  have hdvd : n ∣ 4 := ⟨n ^ 2 - 5 * n + 7, by linarith⟩
  have hle : n.natAbs ≤ 4 := Nat.le_of_dvd (by norm_num) (Int.natAbs_dvd_natAbs.mpr hdvd)
  have hlo : -4 ≤ n := by omega
  have hhi : n ≤ 4 := by omega
  interval_cases n <;> norm_num at h

/-- Golden-Ratio boundary twin `S1_u2`: `ρ = (5 + √5) / 2 = 1 + φ^2` satisfies `x^2 - 5x + 5 = 0`
    and sits strictly inside the integer Perron ladder `3 < 3.206 < ρ < 4 < 5`. -/
theorem golden_boundary_twin_and_ladder :
    let φ : ℝ := (1 + Real.sqrt 5) / 2
    let ρ : ℝ := (5 + Real.sqrt 5) / 2
    ρ ^ 2 - 5 * ρ + 5 = 0 ∧ ρ = 1 + φ ^ 2 ∧
    (3 : ℝ) < 3206 / 1000 ∧ (3206 / 1000 : ℝ) < ρ ∧ ρ < 4 ∧ (4 : ℝ) < 5 := by
  dsimp only
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hlo : (2236 / 1000 : ℝ) < Real.sqrt 5 := by
    have h1 : (2236 / 1000 : ℝ) ^ 2 < 5 := by norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have hhi : Real.sqrt 5 < (2237 / 1000 : ℝ) := by
    have h1 : (5 : ℝ) < (2237 / 1000 : ℝ) ^ 2 := by norm_num
    nlinarith [Real.sqrt_nonneg 5]
  refine ⟨?_, ?_, by norm_num, by linarith, by linarith, by norm_num⟩
  · nlinarith [h5]
  · nlinarith [h5]

/-- Explicit non-terminating periodic cycles for `β = 3 + ω`:
    length 1 (`z = 1` in `S1_u3`), length 2 (`-1 ↔ 1` in `S2_sym3`), and
    length 3 (`-1 - ω → 1 → ω → -1 - ω` in `C3_u5`). -/
theorem non_terminating_periodic_cycles :
    let d1 : Eisen ℤ := 1 - beta31
    let d2p : Eisen ℤ := 1 + beta31
    let d2m : Eisen ℤ := -1 - beta31
    let g : Eisen ℤ := 1 - beta31 * Eisen.omega
    (1 - d1 = beta31 * 1) ∧
    (1 - d2p = beta31 * (-1) ∧ (-1) - d2m = beta31 * 1) ∧
    ((-1 - Eisen.omega) - Eisen.omega ^ 2 * g = beta31 * 1 ∧
      1 - g = beta31 * Eisen.omega ∧
      Eisen.omega - Eisen.omega * g = beta31 * (-1 - Eisen.omega)) := by
  dsimp only
  refine ⟨?_, ⟨?_, ?_⟩, ⟨?_, ?_, ?_⟩⟩ <;>
    ext <;>
    simp only [beta31, Eisen.omega, pow_succ, pow_zero, Eisen.add_a, Eisen.add_b,
      Eisen.sub_a, Eisen.sub_b, Eisen.mul_a, Eisen.mul_b, Eisen.neg_a, Eisen.neg_b,
      Eisen.one_a, Eisen.one_b] <;>
    norm_num

/-- Coset-preserving non-tiler factors `g_3 = 1 - β` (`m = 3`), `g_4 = 1 + βω = 2ω` (`m = 4`),
    and `g_12 = 1 - βω` (`m = 12`): all preserve every coset mod `β` while collapsing tiling! -/
theorem coset_preserving_nontilers_m3_m4_m12 :
    let g3 : Eisen ℤ := 1 - beta31
    let g4 : Eisen ℤ := 1 + beta31 * Eisen.omega
    let g12 : Eisen ℤ := 1 - beta31 * Eisen.omega
    Eisen.norm g3 = 3 ∧ Eisen.norm g4 = 4 ∧ Eisen.norm g12 = 12 ∧
    g4 = 2 * Eisen.omega ∧
    (∀ d : Eisen ℤ, g3 * d - d = beta31 * (-d)) ∧
    (∀ d : Eisen ℤ, g4 * d - d = beta31 * (Eisen.omega * d)) ∧
    (∀ d : Eisen ℤ, g12 * d - d = beta31 * (-Eisen.omega * d)) := by
  dsimp only
  refine ⟨by decide, by decide, by decide, ?_, ?_, ?_, ?_⟩
  · ext <;> simp only [beta31, Eisen.omega, Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
      Eisen.one_a, Eisen.one_b, Eisen.ofNat_a, Eisen.ofNat_b] <;> norm_num
  · intro d; ring
  · intro d; ring
  · intro d; ring

end PerturbationAtlas

/-! ### I.4 Abstract CAOA Observation–Evolution Algebra & Commuting `C_6` Sectors -/

section CAOAAlgebra

/-- Abstract Eisenstein CAOA Observation–Evolution Algebra over ANY `(Eisen ℚ)`-algebra `A`:
    nested projections `E_j`, invertible shift `U`, and commuting order-6 rotation `S`. -/
structure CAOA (A : Type*) [Ring A] [Algebra (Eisen ℚ) A] where
  E : ℤ → A
  U : A
  Uinv : A
  S : A
  E_mul : ∀ j k : ℤ, E j * E k = E (min j k)
  U_mul_Uinv : U * Uinv = 1
  Uinv_mul_U : Uinv * U = 1
  shift_cov : ∀ j : ℤ, U * E j * Uinv = E (j - 1)
  S_pow6 : S ^ 6 = 1
  S_comm_E : ∀ j : ℤ, S * E j = E j * S
  S_comm_U : S * U = U * S

variable {A : Type*} [Ring A] [Algebra (Eisen ℚ) A]

/-- Resolution-band projection `D_j = E_j - E_{j-1}` in a CAOA algebra. -/
def CAOA.band (C : CAOA A) (j : ℤ) : A := C.E j - C.E (j - 1)

/-- `C_6` angular sector projection `Π_m = (1/6) ∑_{k=0}^5 ρ^{-mk} S^k` in `A`. -/
def CAOA.angProj (C : CAOA A) (m : Fin 6) : A :=
  ((⟨1 / 6, 0⟩ : Eisen ℚ)) •
    ∑ k : Fin 6, (Eisen.rho ^ ((6 - (m.val * k.val) % 6) % 6) : Eisen ℚ) • C.S ^ (k : ℕ)

/-- Every resolution projection `E_j` is idempotent (`E_j^2 = E_j`). -/
theorem CAOA.E_idem (C : CAOA A) (j : ℤ) : C.E j * C.E j = C.E j := by
  rw [C.E_mul, min_self]

/-- Exact single-step observation–evolution commutator `[E_j, U] U⁻¹ = E_j - E_{j-1} = D_j`. -/
theorem CAOA.band_commutator (C : CAOA A) (j : ℤ) :
    (C.E j * C.U - C.U * C.E j) * C.Uinv = C.band j := by
  rw [sub_mul, mul_assoc (C.E j), C.U_mul_Uinv, mul_one, C.shift_cov]
  rfl

/-- Exact pairwise orthogonality & idempotence of resolution bands: `D_j D_k = δ_{jk} D_j`. -/
theorem CAOA.band_orth (C : CAOA A) (j k : ℤ) :
    C.band j * C.band k = if j = k then C.band j else 0 := by
  simp only [CAOA.band, mul_sub, sub_mul, C.E_mul]
  by_cases h : j = k
  · subst h
    have h1 : min j (j - 1) = j - 1 := by omega
    have h2 : min (j - 1) j = j - 1 := by omega
    simp only [↓reduceIte, min_self, h1, h2]
    abel
  · simp only [h, ↓reduceIte]
    rcases lt_or_gt_of_ne h with hlt | hgt
    · have h1 : min j k = j := by omega
      have h2 : min j (k - 1) = j := by omega
      have h3 : min (j - 1) k = j - 1 := by omega
      have h4 : min (j - 1) (k - 1) = j - 1 := by omega
      rw [h1, h2, h3, h4]
      abel
    · have h1 : min j k = k := by omega
      have h2 : min j (k - 1) = k - 1 := by omega
      have h3 : min (j - 1) k = k := by omega
      have h4 : min (j - 1) (k - 1) = k - 1 := by omega
      rw [h1, h2, h3, h4]
      abel

/-- Exact `k`-step shift covariance `U^k E_j U^{-k} = E_{j - k}` for all `k : ℕ`. -/
theorem CAOA.shift_cov_pow (C : CAOA A) (j : ℤ) :
    ∀ k : ℕ, C.U ^ k * C.E j * C.Uinv ^ k = C.E (j - k)
  | 0 => by simp only [pow_zero, one_mul, mul_one, Nat.cast_zero, sub_zero]
  | k + 1 => by
    rw [pow_succ', pow_succ, mul_assoc C.U (C.U ^ k), mul_assoc C.U (C.U ^ k * C.E j),
      ← mul_assoc (C.U ^ k * C.E j), C.shift_cov_pow j k, ← mul_assoc, C.shift_cov]
    congr 1
    push_cast
    ring

/-- Exact `k`-step telescoping commutator `[E_j, U^k] U^{-k} = E_j - E_{j-k} = ∑_{s<k} D_{j-s}`. -/
theorem CAOA.telescoping_commutator (C : CAOA A) (j : ℤ) (k : ℕ) :
    (C.E j * C.U ^ k - C.U ^ k * C.E j) * C.Uinv ^ k = C.E j - C.E (j - k) ∧
    C.E j - C.E (j - k) = ∑ s ∈ Finset.range k, C.band (j - s) := by
  have hU : ∀ n : ℕ, C.U ^ n * C.Uinv ^ n = 1 := by
    intro n
    induction n with
    | zero => simp only [pow_zero, mul_one]
    | succ n ih =>
      rw [pow_succ', pow_succ, mul_assoc C.U, ← mul_assoc (C.U ^ n), ih, one_mul, C.U_mul_Uinv]
  constructor
  · rw [sub_mul, mul_assoc (C.E j), hU k, mul_one, C.shift_cov_pow]
  · induction k with
    | zero => simp only [Nat.cast_zero, sub_zero, sub_self, Finset.range_zero, Finset.sum_empty]
    | succ k ih =>
      rw [Finset.sum_range_succ, ← ih]
      simp only [CAOA.band]
      have hsub : j - (k : ℤ) - 1 = j - ((k + 1 : ℕ) : ℤ) := by push_cast; ring
      rw [hsub]
      abel

private lemma c6_char_orth_rat (r : Fin 6) :
    (∑ m : Fin 6, (Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * r.val) % 6) % 6)) =
      if r = 0 then (6 : Eisen ℚ) else 0 := by
  rw [Fin.sum_univ_six]
  fin_cases r
  · change (Eisen.rho : Eisen ℚ) ^ 0 + Eisen.rho ^ 0 + Eisen.rho ^ 0 +
      Eisen.rho ^ 0 + Eisen.rho ^ 0 + Eisen.rho ^ 0 = 6
    rw [Eisen.rho_pow0]
    ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.ofNat_a, Eisen.ofNat_b] <;> norm_num
  · change (Eisen.rho : Eisen ℚ) ^ 0 + Eisen.rho ^ 5 + Eisen.rho ^ 4 +
      Eisen.rho ^ 3 + Eisen.rho ^ 2 + Eisen.rho ^ 1 = 0
    rw [Eisen.rho_pow0, Eisen.rho_pow1, Eisen.rho_pow2, Eisen.rho_pow3,
      Eisen.rho_pow4, Eisen.rho_pow5]
    ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.zero_a, Eisen.zero_b] <;> norm_num
  · change (Eisen.rho : Eisen ℚ) ^ 0 + Eisen.rho ^ 4 + Eisen.rho ^ 2 +
      Eisen.rho ^ 0 + Eisen.rho ^ 4 + Eisen.rho ^ 2 = 0
    rw [Eisen.rho_pow0, Eisen.rho_pow2, Eisen.rho_pow4]
    ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.zero_a, Eisen.zero_b] <;> norm_num
  · change (Eisen.rho : Eisen ℚ) ^ 0 + Eisen.rho ^ 3 + Eisen.rho ^ 0 +
      Eisen.rho ^ 3 + Eisen.rho ^ 0 + Eisen.rho ^ 3 = 0
    rw [Eisen.rho_pow0, Eisen.rho_pow3]
    ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.zero_a, Eisen.zero_b] <;> norm_num
  · change (Eisen.rho : Eisen ℚ) ^ 0 + Eisen.rho ^ 2 + Eisen.rho ^ 4 +
      Eisen.rho ^ 0 + Eisen.rho ^ 2 + Eisen.rho ^ 4 = 0
    rw [Eisen.rho_pow0, Eisen.rho_pow2, Eisen.rho_pow4]
    ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.zero_a, Eisen.zero_b] <;> norm_num
  · change (Eisen.rho : Eisen ℚ) ^ 0 + Eisen.rho ^ 1 + Eisen.rho ^ 2 +
      Eisen.rho ^ 3 + Eisen.rho ^ 4 + Eisen.rho ^ 5 = 0
    rw [Eisen.rho_pow0, Eisen.rho_pow1, Eisen.rho_pow2, Eisen.rho_pow3,
      Eisen.rho_pow4, Eisen.rho_pow5]
    ext <;> simp only [Eisen.add_a, Eisen.add_b, Eisen.zero_a, Eisen.zero_b] <;> norm_num

/-- Partition of unity for `C_6` angular projections: `∑_{m=0}^5 Π_m = 1`. -/
theorem CAOA.angProj_sum (C : CAOA A) :
    (∑ m : Fin 6, C.angProj m) = 1 := by
  simp only [CAOA.angProj, ← Finset.smul_sum]
  rw [Finset.sum_comm]
  have hinner :
      (∑ k : Fin 6, ∑ m : Fin 6,
          ((Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * k.val) % 6) % 6)) • C.S ^ (k : ℕ)) =
        (6 : Eisen ℚ) • (1 : A) := by
    have hterm : ∀ k : Fin 6,
        (∑ m : Fin 6,
            ((Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * k.val) % 6) % 6)) • C.S ^ (k : ℕ)) =
          (if k = 0 then (6 : Eisen ℚ) else 0) • C.S ^ (k : ℕ) := by
      intro k
      rw [← Finset.sum_smul, c6_char_orth_rat k]
    simp only [hterm, Fin.sum_univ_six, Fin.isValue, Fin.reduceEq, ↓reduceIte, zero_smul,
      add_zero, Fin.val_zero, pow_zero]
  rw [hinner, smul_smul]
  have h1 : (⟨1 / 6, 0⟩ : Eisen ℚ) * (6 : Eisen ℚ) = 1 := by
    ext <;> simp only [Eisen.mul_a, Eisen.mul_b, Eisen.ofNat_a, Eisen.ofNat_b,
      Eisen.one_a, Eisen.one_b] <;> norm_num
  rw [h1, one_smul]

private lemma CAOA.S_pow_mod6 (C : CAOA A) (n : ℕ) : C.S ^ (n % 6) = C.S ^ n := by
  conv_rhs => rw [← Nat.div_add_mod n 6]
  rw [pow_add, pow_mul, C.S_pow6, one_pow, one_mul]

private lemma c6_conv_orth_rat (m n r : Fin 6) :
    (∑ k : Fin 6,
      (Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * k.val) % 6) % 6) *
      (Eisen.rho : Eisen ℚ) ^ ((6 - (n.val * ((6 + r.val - k.val) % 6)) % 6) % 6)) =
    if m = n then (6 : Eisen ℚ) * (Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * r.val) % 6) % 6)
    else 0 := by
  have hstep : ∀ k : Fin 6,
      (Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * k.val) % 6) % 6) *
      (Eisen.rho : Eisen ℚ) ^ ((6 - (n.val * ((6 + r.val - k.val) % 6)) % 6) % 6) =
      (Eisen.rho : Eisen ℚ) ^ ((6 - (n.val * r.val) % 6) % 6) *
      (Eisen.rho : Eisen ℚ) ^ ((6 - (((6 + m.val - n.val) % 6) * k.val) % 6) % 6) := by
    intro k
    rw [← pow_add, ← pow_add]
    have hmod :
        ((6 - m.val * k.val % 6) % 6 + (6 - n.val * ((6 + r.val - k.val) % 6) % 6) % 6) % 6 =
        ((6 - n.val * r.val % 6) % 6 + (6 - (6 + m.val - n.val) % 6 * k.val % 6) % 6) % 6 := by
      fin_cases m <;> fin_cases n <;> fin_cases r <;> fin_cases k <;> decide
    calc (Eisen.rho : Eisen ℚ) ^ ((6 - m.val * k.val % 6) % 6 +
            (6 - n.val * ((6 + r.val - k.val) % 6) % 6) % 6)
        = Eisen.rho ^ (((6 - m.val * k.val % 6) % 6 +
            (6 - n.val * ((6 + r.val - k.val) % 6) % 6) % 6) % 6) :=
          (Eisen.rho_pow_mod_six _).symm
      _ = Eisen.rho ^ (((6 - n.val * r.val % 6) % 6 +
            (6 - (6 + m.val - n.val) % 6 * k.val % 6) % 6) % 6) := by rw [hmod]
      _ = Eisen.rho ^ ((6 - n.val * r.val % 6) % 6 +
            (6 - (6 + m.val - n.val) % 6 * k.val % 6) % 6) := Eisen.rho_pow_mod_six _
  simp only [hstep, ← Finset.mul_sum]
  let d : Fin 6 := ⟨(6 + m.val - n.val) % 6, Nat.mod_lt _ (by norm_num)⟩
  have hsum : (∑ k : Fin 6,
      (Eisen.rho : Eisen ℚ) ^ ((6 - (d.val * k.val) % 6) % 6)) =
      if d = 0 then (6 : Eisen ℚ) else 0 := by
    have hcomm : ∀ k : Fin 6, d.val * k.val = k.val * d.val := fun k ↦ Nat.mul_comm _ _
    simp only [hcomm]
    exact c6_char_orth_rat d
  rw [hsum]
  by_cases hmn : m = n
  · subst hmn
    have hd0 : d = 0 := by
      ext; dsimp only [d]; omega
    simp only [hd0, ↓reduceIte]
    ring
  · have hdne : d ≠ 0 := by
      intro hd0
      have hval := congrArg Fin.val hd0
      dsimp only [d] at hval
      apply hmn
      ext
      omega
    simp only [hdne, hmn, ↓reduceIte, mul_zero]

/-- Exact orthogonality and idempotence of `C_6` angular projections: `Π_m Π_n = δ_{mn} Π_m`. -/
theorem CAOA.angProj_mul (C : CAOA A) (m n : Fin 6) :
    C.angProj m * C.angProj n = if m = n then C.angProj m else 0 := by
  simp only [CAOA.angProj, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, smul_smul]
  have hprod :
      (∑ k : Fin 6, (Eisen.rho ^ ((6 - (m.val * k.val) % 6) % 6) : Eisen ℚ) • C.S ^ (k : ℕ)) *
      (∑ l : Fin 6, (Eisen.rho ^ ((6 - (n.val * l.val) % 6) % 6) : Eisen ℚ) • C.S ^ (l : ℕ)) =
      ∑ r : Fin 6,
        (∑ k : Fin 6,
          (Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * k.val) % 6) % 6) *
          (Eisen.rho : Eisen ℚ) ^ ((6 - (n.val * ((6 + r.val - k.val) % 6)) % 6) % 6)) •
          C.S ^ (r : ℕ) := by
    rw [Finset.sum_mul]
    have hinner : ∀ k : Fin 6,
        ((Eisen.rho ^ ((6 - (m.val * k.val) % 6) % 6) : Eisen ℚ) • C.S ^ (k : ℕ)) *
        (∑ l : Fin 6, (Eisen.rho ^ ((6 - (n.val * l.val) % 6) % 6) : Eisen ℚ) • C.S ^ (l : ℕ)) =
        ∑ r : Fin 6,
          ((Eisen.rho : Eisen ℚ) ^ ((6 - (m.val * k.val) % 6) % 6) *
            (Eisen.rho : Eisen ℚ) ^ ((6 - (n.val * ((6 + r.val - k.val) % 6)) % 6) % 6)) •
            C.S ^ (r : ℕ) := by
      intro k
      rw [Finset.mul_sum]
      let e : Fin 6 ≃ Fin 6 :=
        { toFun := fun l ↦ ⟨(k.val + l.val) % 6, Nat.mod_lt _ (by norm_num)⟩
          invFun := fun r ↦ ⟨(6 + r.val - k.val) % 6, Nat.mod_lt _ (by norm_num)⟩
          left_inv := fun l ↦ by
            ext; dsimp only; have := k.isLt; have := l.isLt; omega
          right_inv := fun r ↦ by
            ext; dsimp only; have := k.isLt; have := r.isLt; omega }
      refine Fintype.sum_equiv e _ _ fun l ↦ ?_
      have hk := k.isLt
      have hl := l.isLt
      have heval : (e l).val = (k.val + l.val) % 6 := rfl
      have hsub : (6 + (e l).val - k.val) % 6 = l.val := by rw [heval]; omega
      rw [hsub, heval, Algebra.smul_mul_assoc, Algebra.mul_smul_comm, smul_smul, ← pow_add C.S,
        C.S_pow_mod6 (k.val + l.val)]
    simp only [hinner]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun r _ ↦ ?_
    rw [Finset.sum_smul]
  rw [hprod]
  simp only [c6_conv_orth_rat]
  by_cases hmn : m = n
  · subst hmn
    simp only [↓reduceIte, mul_smul]
    rw [← Finset.smul_sum, smul_smul, smul_smul]
    congr 1
    ext <;> simp only [Eisen.mul_a, Eisen.mul_b, Eisen.ofNat_a, Eisen.ofNat_b] <;> norm_num
  · simp only [hmn, ↓reduceIte, zero_smul, Finset.sum_const_zero, smul_zero]

/-- Exact commutation `[Π_m, E_j] = 0` and `[Π_m, D_j] = 0` for all `m` and `j`. -/
theorem CAOA.angProj_comm_band (C : CAOA A) (m : Fin 6) (j : ℤ) :
    C.angProj m * C.E j = C.E j * C.angProj m ∧
    C.angProj m * C.band j = C.band j * C.angProj m := by
  have hSpow : ∀ (k : ℕ) (i : ℤ), C.S ^ k * C.E i = C.E i * C.S ^ k := by
    intro k i
    induction k with
    | zero => simp only [pow_zero, one_mul, mul_one]
    | succ k ih =>
      rw [pow_succ, mul_assoc, C.S_comm_E, ← mul_assoc, ih, mul_assoc]
  have hcommE : ∀ i : ℤ, C.angProj m * C.E i = C.E i * C.angProj m := by
    intro i
    simp only [CAOA.angProj, Algebra.smul_mul_assoc, Algebra.mul_smul_comm,
      Finset.sum_mul, Finset.mul_sum]
    congr 1
    refine Finset.sum_congr rfl fun k _ ↦ ?_
    rw [hSpow]
  refine ⟨hcommE j, ?_⟩
  simp only [CAOA.band, mul_sub, sub_mul, hcommE j, hcommE (j - 1)]

/-- Freeness of nonzero `C_6` frequency orbits: for every `k ∈ {1..5}`, `ρ^k x = x` in `Eisen ℚ`
    forces `x = 0` (certifying that all 6 angular sectors `Π_m D_j` are equally non-empty). -/
theorem eisen_c6_orbit_free (k : Fin 6) (hk : k ≠ 0) (x : Eisen ℚ)
    (hfix : Eisen.rho ^ (k : ℕ) * x = x) : x = 0 := by
  fin_cases k
  · exact absurd rfl hk
  all_goals
    have ha := congrArg Eisen.a hfix
    have hb := congrArg Eisen.b hfix
    simp only [Eisen.rho, pow_succ, pow_zero, Eisen.mul_a, Eisen.mul_b,
      Eisen.one_a, Eisen.one_b] at ha hb
    ext <;> simp only [Eisen.zero_a, Eisen.zero_b] <;> linarith

end CAOAAlgebra

/-! ### I.5 FLAGSHIP — Unconditional Non-Congruent Patterson Homometric Tiling Twins (`D_A, D_B`) -/

section PattersonHomometricTwins

/-- Patterson Twin A: `D_A = [0, 1, 3, 6, 11, 12, 16]`. -/
def pattersonDA : List ℤ := [0, 1, 3, 6, 11, 12, 16]

/-- Patterson Twin B: `D_B = [0, 1, 5, 10, 11, 13, 16]`. -/
def pattersonDB : List ℤ := [0, 1, 5, 10, 11, 13, 16]

/-- Both `D_A` and `D_B` are 7-element complete residue systems modulo `7` (covering `ZMod 7`
    bijectively) and primitive (`gcd = 1`, hence multiplicity-1 plane tilers). -/
theorem patterson_twins_CRS_mod7_and_primitive :
    pattersonDA.length = 7 ∧ pattersonDB.length = 7 ∧
    (pattersonDA.map (fun d : ℤ ↦ (d : ZMod 7))).toFinset = Finset.univ ∧
    (pattersonDB.map (fun d : ℤ ↦ (d : ZMod 7))).toFinset = Finset.univ ∧
    pattersonDA.foldl (fun (acc : ℕ) (d : ℤ) ↦ Int.gcd acc d) 0 = 1 ∧
    pattersonDB.foldl (fun (acc : ℕ) (d : ℤ) ↦ Int.gcd acc d) 0 = 1 := by
  decide

/-- 7th cyclotomic polynomial `Φ_7(t) = 1 + t + t^2 + t^3 + t^4 + t^5 + t^6` in `ℤ[X]`. -/
noncomputable def polyPhi7 : ℤ[X] :=
  1 + X + X ^ 2 + X ^ 3 + X ^ 4 + X ^ 5 + X ^ 6

/-- Digit generating polynomial `P_{D_A}(t)` in `ℤ[X]`. -/
noncomputable def polyDA : ℤ[X] :=
  1 + X + X ^ 3 + X ^ 6 + X ^ 11 + X ^ 12 + X ^ 16

/-- Digit generating polynomial `P_{D_B}(t)` in `ℤ[X]`. -/
noncomputable def polyDB : ℤ[X] :=
  1 + X + X ^ 5 + X ^ 10 + X ^ 11 + X ^ 13 + X ^ 16

/-- Reciprocal polynomial `P_{D_A}^*(t) = t^{16} P_{D_A}(1/t)` in `ℤ[X]`. -/
noncomputable def polyDA_rev : ℤ[X] :=
  1 + X ^ 4 + X ^ 5 + X ^ 10 + X ^ 13 + X ^ 15 + X ^ 16

/-- Reciprocal polynomial `P_{D_B}^*(t) = t^{16} P_{D_B}(1/t)` in `ℤ[X]`. -/
noncomputable def polyDB_rev : ℤ[X] :=
  1 + X ^ 3 + X ^ 5 + X ^ 6 + X ^ 11 + X ^ 15 + X ^ 16

/-- Exact cyclotomic factorization of `P_{D_A}(t)` in `ℤ[X]`:
    `P_{D_A}(t) = Φ_7(t) (t^3 - t^2 + 1) (t^7 - t^4 + 1)`. -/
theorem patterson_polyDA_factor :
    polyDA = polyPhi7 * (X ^ 3 - X ^ 2 + 1) * (X ^ 7 - X ^ 4 + 1) := by
  simp only [polyDA, polyPhi7]
  ring

/-- Exact cyclotomic factorization of `P_{D_B}(t)` in `ℤ[X]`:
    `P_{D_B}(t) = Φ_7(t) (t^3 - t^2 + 1) (t^7 - t^3 + 1)`. -/
theorem patterson_polyDB_factor :
    polyDB = polyPhi7 * (X ^ 3 - X ^ 2 + 1) * (X ^ 7 - X ^ 3 + 1) := by
  simp only [polyDB, polyPhi7]
  ring

/-- Exact Polynomial Patterson Homometry in `ℤ[X]`:
    `P_{D_A}(t) · P_{D_A}^*(t) = P_{D_B}(t) · P_{D_B}^*(t)` identically
    (proving `D_A` and `D_B` have 100% identical difference multisets!). -/
theorem patterson_homometry_poly_eq :
    polyDA * polyDA_rev = polyDB * polyDB_rev := by
  simp only [polyDA, polyDA_rev, polyDB, polyDB_rev]
  ring

private lemma unit_circle_mul_conj_pow {z : ℂ} (hz : Complex.normSq z = 1) (k : ℕ) (hk : k ≤ 16) :
    z ^ 16 * star (z ^ k) = z ^ (16 - k) := by
  have hmul : z * star z = 1 := by
    rw [RCLike.star_def, Complex.mul_conj, hz]
    norm_num
  have hpow : z ^ k * star (z ^ k) = 1 := by
    rw [star_pow, ← mul_pow, hmul, one_pow]
  have hsplit : z ^ 16 = z ^ (16 - k) * z ^ k := by
    rw [← pow_add, Nat.sub_add_cancel hk]
  rw [hsplit, mul_assoc, hpow, mul_one]

/-- Exact Unit-Circle Power Spectrum Homometry: for EVERY `z ∈ ℂ` with `|z| = 1`,
    `|P_{D_A}(z)|^2 = |P_{D_B}(z)|^2` identically! -/
theorem patterson_unit_circle_power_spectrum (z : ℂ) (hz : ‖z‖ = 1) :
    Complex.normSq (Polynomial.aeval z polyDA) =
      Complex.normSq (Polynomial.aeval z polyDB) := by
  have hnsq : Complex.normSq z = 1 := by
    rw [Complex.normSq_eq_norm_sq, hz]
    norm_num
  have hz0 : z ^ 16 ≠ 0 := by
    apply pow_ne_zero
    intro h0
    rw [h0, norm_zero] at hz
    norm_num at hz
  have h1 : z ^ 16 * star z = z ^ 15 := by
    simpa only [pow_one] using unit_circle_mul_conj_pow hnsq 1 (by norm_num)
  have hA : z ^ 16 * star (Polynomial.aeval z polyDA) = Polynomial.aeval z polyDA_rev := by
    simp only [polyDA, polyDA_rev, map_add, map_one, map_pow, aeval_X, star_add, star_one, mul_add,
      mul_one]
    rw [h1,
      unit_circle_mul_conj_pow hnsq 3 (by norm_num),
      unit_circle_mul_conj_pow hnsq 6 (by norm_num),
      unit_circle_mul_conj_pow hnsq 11 (by norm_num),
      unit_circle_mul_conj_pow hnsq 12 (by norm_num),
      unit_circle_mul_conj_pow hnsq 16 (by norm_num)]
    ring
  have hB : z ^ 16 * star (Polynomial.aeval z polyDB) = Polynomial.aeval z polyDB_rev := by
    simp only [polyDB, polyDB_rev, map_add, map_one, map_pow, aeval_X, star_add, star_one, mul_add,
      mul_one]
    rw [h1,
      unit_circle_mul_conj_pow hnsq 5 (by norm_num),
      unit_circle_mul_conj_pow hnsq 10 (by norm_num),
      unit_circle_mul_conj_pow hnsq 11 (by norm_num),
      unit_circle_mul_conj_pow hnsq 13 (by norm_num),
      unit_circle_mul_conj_pow hnsq 16 (by norm_num)]
    ring
  have hpoly := congrArg (Polynomial.aeval z) patterson_homometry_poly_eq
  rw [map_mul, map_mul, ← hA, ← hB] at hpoly
  have hcancel :
      Polynomial.aeval z polyDA * star (Polynomial.aeval z polyDA) =
      Polynomial.aeval z polyDB * star (Polynomial.aeval z polyDB) := by
    apply mul_left_cancel₀ hz0
    linear_combination hpoly
  rw [RCLike.star_def, Complex.mul_conj, Complex.mul_conj] at hcancel
  exact Complex.ofReal_injective hcancel

/-- Exact means (`μ(D_A) = 7`, `μ(D_B) = 8`), identical second central moments
    (`∑(d - μ)^2 = 224 = 7 · 32`), and strictly distinct third central moments
    (`∑(d - μ)^3 = +294 = 7 · 42` vs. `-210 = 7 · (-30)`). -/
theorem patterson_exact_central_moments :
    pattersonDA.sum = 7 * 7 ∧
    pattersonDB.sum = 7 * 8 ∧
    (pattersonDA.map (fun d ↦ (d - 7) ^ 2)).sum = 224 ∧
    (pattersonDB.map (fun d ↦ (d - 8) ^ 2)).sum = 224 ∧
    (pattersonDA.map (fun d ↦ (d - 7) ^ 3)).sum = 7 * 42 ∧
    (pattersonDB.map (fun d ↦ (d - 8) ^ 3)).sum = 7 * (-30) ∧
    Int.natAbs 42 ≠ Int.natAbs (-30) := by
  decide

/-- Unconditional 2D Euclidean Non-Congruence of Patterson Twins `D_A` and `D_B`:
    NO planar isometry `z ↦ u · z + t` (nor reflection `z ↦ u · conj z + t`) with `‖u‖ = 1`
    can map the multiset `D_A ⊂ ℂ` onto `D_B ⊂ ℂ`! -/
theorem patterson_non_congruent_2d_isometry (u t : ℂ) (hu : ‖u‖ = 1) :
    (Multiset.ofList (pattersonDA.map (fun d : ℤ ↦ u * (d : ℂ) + t))) ≠
    (Multiset.ofList (pattersonDB.map (fun d : ℤ ↦ (d : ℂ)))) := by
  intro heq
  have hsum : (Multiset.ofList (pattersonDA.map (fun d : ℤ ↦ u * (d : ℂ) + t))).sum =
      (Multiset.ofList (pattersonDB.map (fun d : ℤ ↦ (d : ℂ)))).sum :=
    congrArg Multiset.sum heq
  simp only [Multiset.sum_coe, pattersonDA, pattersonDB, List.map_cons, List.map_nil,
    List.sum_cons, List.sum_nil, Int.cast_zero, Int.cast_one, Int.cast_ofNat] at hsum
  have ht : t = 8 - 7 * u := by
    have h7 : (7 : ℂ) * t = (7 : ℂ) * (8 - 7 * u) := by linear_combination hsum
    exact mul_left_cancel₀ (by norm_num : (7 : ℂ) ≠ 0) h7
  have hcube :
      (Multiset.map (fun z : ℂ ↦ (z - 8) ^ 3)
        (Multiset.ofList (pattersonDA.map (fun d : ℤ ↦ u * (d : ℂ) + t)))).sum =
      (Multiset.map (fun z : ℂ ↦ (z - 8) ^ 3)
        (Multiset.ofList (pattersonDB.map (fun d : ℤ ↦ (d : ℂ))))).sum := by
    rw [heq]
  simp only [Multiset.map_coe, Multiset.sum_coe, pattersonDA, pattersonDB, List.map_cons,
    List.map_nil, List.sum_cons, List.sum_nil, Int.cast_zero, Int.cast_one, Int.cast_ofNat,
    ht] at hcube
  have hu3 : (294 : ℂ) * u ^ 3 = (-210 : ℂ) := by linear_combination hcube
  have hnorm := congrArg (fun w : ℂ ↦ ‖w‖) hu3
  simp only [norm_mul, norm_pow, hu, one_pow, mul_one, Complex.norm_ofNat, norm_neg] at hnorm
  norm_num at hnorm

end PattersonHomometricTwins

/-! ============================================================================
## Part II — Two-Prime Adelic Eisenstein Solenoid `X`, Broken-DFT `S`-Pruning,
            4D `M_2(ℤ[ω])` Matrix-Adic Systems, & Double-Loop Time-Reversal
============================================================================ -/

/-! ### II.1 Pure-Rotation Multiplier `q = β / β̄` & Exact 3-Place Product Formula -/

section TwoPrimeSolenoidAndQ

/-- Exact pure-rotation transfer multiplier `q = β / β̄ = (8 + 5 ω) / 7` in `Eisen ℚ`. -/
def qRot : Eisen ℚ := ⟨8 / 7, 5 / 7⟩

/-- Exact inverse `β⁻¹ = (2 - ω) / 7` in `Eisen ℚ`. -/
def beta31Inv : Eisen ℚ := ⟨2 / 7, -1 / 7⟩

/-- Exact inverse `β̄⁻¹ = (3 + ω) / 7` in `Eisen ℚ`. -/
def betaBarInv : Eisen ℚ := ⟨3 / 7, 1 / 7⟩

/-- Exact defining quotient identity `q · β̄ = β` in `Eisen ℚ`. -/
theorem qRot_mul_betaBar : qRot * Eisen.toRat betaBar = Eisen.toRat beta31 := by
  ext <;>
    simp only [qRot, Eisen.toRat, betaBar, beta31, Eisen.mul_a, Eisen.mul_b] <;>
    norm_num

/-- Exact minimal polynomial `7 q^2 - 11 q + 7 = 0` of `q = β / β̄`. -/
theorem qRot_minpoly : 7 * qRot ^ 2 - 11 * qRot + 7 = 0 := by
  ext <;>
    simp only [qRot, sq, Eisen.add_a, Eisen.add_b, Eisen.sub_a, Eisen.sub_b,
      Eisen.mul_a, Eisen.mul_b, Eisen.ofNat_a, Eisen.ofNat_b, Eisen.zero_a, Eisen.zero_b] <;>
    norm_num

/-- Exact unit algebraic norm `N(q) = 1` and conjugate inverse `q · conj q = 1`. -/
theorem qRot_norm_and_conj :
    Eisen.norm qRot = 1 ∧ Eisen.conj qRot = ⟨3 / 7, -5 / 7⟩ ∧ qRot * Eisen.conj qRot = 1 := by
  refine ⟨?_, ?_, ?_⟩
  · simp only [Eisen.norm, qRot]; norm_num
  · ext <;> simp only [Eisen.conj, qRot] <;> norm_num
  · ext <;> simp only [Eisen.conj, qRot, Eisen.mul_a, Eisen.mul_b,
      Eisen.one_a, Eisen.one_b] <;> norm_num

/-- Standard complex embedding `Eisen ℚ → ℂ` sending `ω ↦ (-1 + i √3) / 2`. -/
noncomputable def eisenToComplex (x : Eisen ℚ) : ℂ :=
  ⟨(x.a : ℝ) - (x.b : ℝ) / 2, (x.b : ℝ) * Real.sqrt 3 / 2⟩

/-- The complex embedding preserves the algebraic norm: `|ι(x)|_ℂ^2 = N(x)`. -/
theorem eisenToComplex_normSq (x : Eisen ℚ) :
    Complex.normSq (eisenToComplex x) = ((Eisen.norm x : ℚ) : ℝ) := by
  have h3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  simp only [eisenToComplex, Complex.normSq_apply, Eisen.norm]
  push_cast
  nlinarith [h3]

/-- Pure-rotation Archimedean signature: `|q|_ℂ^2 = 1` and `Re(q) = cos(θ_q) = 11 / 14`. -/
theorem qRot_complex_unit_and_re :
    Complex.normSq (eisenToComplex qRot) = 1 ∧ (eisenToComplex qRot).re = 11 / 14 := by
  constructor
  · rw [eisenToComplex_normSq, qRot_norm_and_conj.1]; norm_num
  · simp only [eisenToComplex, qRot]; norm_num

/-- Exact inverse relations `β · β⁻¹ = 1` and `β̄ · β̄⁻¹ = 1` in `Eisen ℚ`. -/
theorem beta31_betaBar_inv :
    Eisen.toRat beta31 * beta31Inv = 1 ∧ Eisen.toRat betaBar * betaBarInv = 1 := by
  constructor <;>
    ext <;>
    simp only [Eisen.toRat, beta31, betaBar, beta31Inv, betaBarInv, Eisen.mul_a, Eisen.mul_b,
      Eisen.one_a, Eisen.one_b] <;>
    norm_num

/-- Integer power `u^a` in `Eisen ℚ` built from an explicit inverse `uinv`. -/
def zpowEisen (u uinv : Eisen ℚ) : ℤ → Eisen ℚ
  | Int.ofNat n => u ^ n
  | Int.negSucc n => uinv ^ (n + 1)

private lemma norm_pow_eisen {R : Type*} [CommRing R] (x : Eisen R) (n : ℕ) :
    Eisen.norm (x ^ n) = (Eisen.norm x) ^ n := by
  induction n with
  | zero => simp only [pow_zero, Eisen.norm, Eisen.one_a, Eisen.one_b]; ring
  | succ n ih => rw [pow_succ, pow_succ, Eisen.norm_mul, ih]

private lemma norm_zpow_seven (u uinv : Eisen ℚ) (hu : Eisen.norm u = 7)
    (hi : Eisen.norm uinv = 1 / 7) (a : ℤ) :
    ((Eisen.norm (zpowEisen u uinv a) : ℚ) : ℝ) = (7 : ℝ) ^ a := by
  cases a with
  | ofNat n =>
    simp only [zpowEisen, norm_pow_eisen, hu, Int.ofNat_eq_natCast, zpow_natCast]
    norm_num
  | negSucc n =>
    simp only [zpowEisen, norm_pow_eisen, hi, zpow_negSucc]
    push_cast
    rw [one_div, inv_pow]

/-- Exact 3-Place Adelic Product Formula on `E[1/7]ˣ`: for EVERY `z = ρ^c β^a β̄^b`
    (`c : ℕ`, `a b : ℤ`), `N(z) · 7^{-v_β(z)} · 7^{-v_{β̄}(z)} = 1`. -/
theorem three_place_product_formula (c : ℕ) (a b : ℤ) :
    let z : Eisen ℚ :=
      (Eisen.rho : Eisen ℚ) ^ c *
      zpowEisen (Eisen.toRat beta31) beta31Inv a *
      zpowEisen (Eisen.toRat betaBar) betaBarInv b
    ((Eisen.norm z : ℚ) : ℝ) * (7 : ℝ) ^ (-a) * (7 : ℝ) ^ (-b) = 1 := by
  dsimp only
  have hnb : Eisen.norm (Eisen.toRat beta31) = 7 := by
    simp only [Eisen.norm, Eisen.toRat, beta31]; norm_num
  have hnbi : Eisen.norm beta31Inv = 1 / 7 := by
    simp only [Eisen.norm, beta31Inv]; norm_num
  have hnc : Eisen.norm (Eisen.toRat betaBar) = 7 := by
    simp only [Eisen.norm, Eisen.toRat, betaBar]; norm_num
  have hnci : Eisen.norm betaBarInv = 1 / 7 := by
    simp only [Eisen.norm, betaBarInv]; norm_num
  simp only [Eisen.norm_mul, Eisen.norm_rho_pow, one_mul, Rat.cast_mul]
  rw [norm_zpow_seven _ _ hnb hnbi a, norm_zpow_seven _ _ hnc hnci b]
  have h7 : (7 : ℝ) ≠ 0 := by norm_num
  calc (7 : ℝ) ^ a * (7 : ℝ) ^ b * (7 : ℝ) ^ (-a) * (7 : ℝ) ^ (-b)
      = ((7 : ℝ) ^ a * (7 : ℝ) ^ (-a)) * ((7 : ℝ) ^ b * (7 : ℝ) ^ (-b)) := by ring
    _ = (7 : ℝ) ^ (a + -a) * (7 : ℝ) ^ (b + -b) := by rw [← zpow_add₀ h7, ← zpow_add₀ h7]
    _ = 1 := by simp only [add_neg_cancel, zpow_zero, mul_one]

end TwoPrimeSolenoidAndQ

/-! ### II.2 Eisenstein `S`-Integer Loop Pruning & Broken-DFT Second-Prime Detector -/

section BrokenDFTPruning

/-- Exact fundamental Eisenstein pruning identity `β = (-ω)(1 + ω β̄)`. -/
theorem beta31_bar_factorization :
    beta31 = (-Eisen.omega) * (1 + Eisen.omega * betaBar) := by
  ext <;>
    simp only [beta31, betaBar, Eisen.omega, Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
      Eisen.neg_a, Eisen.neg_b, Eisen.one_a, Eisen.one_b] <;>
    norm_num

/-- Exact Row-1 conjugate divisibility `β - ρ^5 = β̄ · ρ`. -/
theorem beta31_sub_rho5_eq :
    beta31 - Eisen.rho ^ 5 = betaBar * Eisen.rho := by
  rw [Eisen.rho_pow5]
  ext <;>
    simp only [beta31, betaBar, Eisen.rho, Eisen.sub_a, Eisen.sub_b,
      Eisen.mul_a, Eisen.mul_b] <;>
    norm_num

/-- Residue ring homomorphism `E →+* ZMod 7` modulo `β̄ = 2 - ω` (sending `ω ↦ 2`). -/
def modBetaBar : Eisen ℤ →+* ZMod 7 where
  toFun x := (x.a : ZMod 7) + 2 * (x.b : ZMod 7)
  map_one' := by simp only [Eisen.one_a, Eisen.one_b, Int.cast_one, Int.cast_zero, mul_zero,
    add_zero]
  map_mul' x y := by
    simp only [Eisen.mul_a, Eisen.mul_b, Int.cast_sub, Int.cast_add, Int.cast_mul]
    have h7 : (4 : ZMod 7) + 2 + 1 = 0 := by decide
    linear_combination (x.b : ZMod 7) * (y.b : ZMod 7) * (-h7)
  map_zero' := by simp only [Eisen.zero_a, Eisen.zero_b, Int.cast_zero, mul_zero, add_zero]
  map_add' x y := by
    simp only [Eisen.add_a, Eisen.add_b, Int.cast_add]
    ring

/-- Exact kernel characterization: `β̄ ∣ x` in `Eisen ℤ` iff `modBetaBar x = 0`. -/
theorem betaBar_dvd_iff_modBetaBar (x : Eisen ℤ) :
    (∃ q : Eisen ℤ, x = betaBar * q) ↔ modBetaBar x = 0 := by
  constructor
  · rintro ⟨q, rfl⟩
    rw [map_mul]
    have hbar : modBetaBar betaBar = 0 := by decide
    rw [hbar, zero_mul]
  · intro h0
    have hmod : ((x.a + 2 * x.b : ℤ) : ZMod 7) = 0 := by
      simpa only [modBetaBar, RingHom.coe_mk, MonoidHom.coe_mk, OneHom.coe_mk,
        Int.cast_add, Int.cast_mul, Int.cast_ofNat] using h0
    have hdvd1 : (7 : ℤ) ∣ x.a + 2 * x.b := (ZMod.intCast_zmod_eq_zero_iff_dvd _ 7).mp hmod
    rcases hdvd1 with ⟨m, hm⟩
    have hdvd2 : (7 : ℤ) ∣ 3 * x.a - x.b := ⟨3 * m - x.b, by linarith⟩
    rcases hdvd2 with ⟨n, hn⟩
    refine ⟨⟨n, m⟩, ?_⟩
    ext
    · simp only [betaBar, Eisen.mul_a]; linarith
    · simp only [betaBar, Eisen.mul_b]; linarith

/-- Exact Unique Pruned Twist Theorem: for ALL `N : ℕ` and ALL `k : Fin 6`,
    `β̄ ∣ (β^N - ρ^k)` in `Eisen ℤ` IF AND ONLY IF `k + N ≡ 0 (mod 6)`! -/
theorem betaBar_dvd_loop_iff_twist (N : ℕ) (k : Fin 6) :
    (∃ q : Eisen ℤ, beta31 ^ N - Eisen.rho ^ (k : ℕ) = betaBar * q) ↔ (k.val + N) % 6 = 0 := by
  rw [betaBar_dvd_iff_modBetaBar, map_sub, map_pow, map_pow]
  have hb : modBetaBar beta31 = (5 : ZMod 7) := by decide
  have hr : modBetaBar Eisen.rho = (3 : ZMod 7) := by decide
  rw [hb, hr]
  have h5pow : (5 : ZMod 7) ^ N = (5 : ZMod 7) ^ (N % 6) := by
    conv_lhs => rw [← Nat.div_add_mod N 6]
    have h6 : (5 : ZMod 7) ^ 6 = 1 := by decide
    rw [pow_add, pow_mul, h6, one_pow, one_mul]
  rw [h5pow, sub_eq_zero]
  have hmodN : N % 6 < 6 := Nat.mod_lt N (by norm_num)
  have hklt : k.val < 6 := k.isLt
  have hmod_eq : (k.val + N) % 6 = (k.val + N % 6) % 6 := by omega
  rw [hmod_eq]
  generalize N % 6 = r at hmodN ⊢
  fin_cases k <;> interval_cases r <;> decide

/-- Pruned 6-tuple `P_{N,k}^{(7)} = P_{N,k} - Δ · δ_{k, k*(N)}` where `k*(N) ≡ -N (mod 6)`. -/
def prunedCount (β : Eisen ℤ) (N : ℕ) (Δ : ℤ) (k : Fin 6) : ℤ :=
  loopCount (β ^ N) k - if (k.val + N) % 6 = 0 then Δ else 0

private lemma c6DFT_sub (P Q : Fin 6 → ℤ) (m : Fin 6) :
    c6DFT (fun k ↦ P k - Q k) m = c6DFT P m - c6DFT Q m := by
  simp only [c6DFT, ← Finset.sum_sub_distrib]
  refine Finset.sum_congr rfl fun k _ ↦ ?_
  push_cast
  ring

private lemma c6DFT_delta_spike (N : ℕ) (Δ : ℤ) (m : Fin 6) :
    c6DFT (fun k ↦ if (k.val + N) % 6 = 0 then Δ else 0) m =
      (Δ : Eisen ℤ) * Eisen.rho ^ ((m.val * ((6 - N % 6) % 6)) % 6) := by
  let k0 : Fin 6 := ⟨(6 - N % 6) % 6, Nat.mod_lt _ (by norm_num)⟩
  have hcond : ∀ k : Fin 6, ((k.val + N) % 6 = 0) ↔ k = k0 := by
    intro k
    constructor
    · intro h; ext; dsimp only [k0]; omega
    · intro h; subst h; dsimp only [k0]; omega
  simp only [c6DFT]
  rw [Finset.sum_eq_single k0]
  · have hk0 : (k0.val + N) % 6 = 0 := (hcond k0).mpr rfl
    simp only [hk0, ↓reduceIte, Eisen.rho_pow_mod_six]
    rfl
  · intro k _ hne
    have hfalse : ¬ ((k.val + N) % 6 = 0) := fun h ↦ hne ((hcond k).mp h)
    simp only [hfalse, ↓reduceIte, Int.cast_zero, zero_mul]
  · intro habs; exact absurd (Finset.mem_univ k0) habs

/-- Exact Broken-DFT Rank-One Checksum Signature (modes `m = 2, 3, 4`):
    inverting `β̄` breaks all three vanishing checksum modes with an exact rank-one spike! -/
theorem broken_c6DFT_modes_2_3_4 (β : Eisen ℤ) (N : ℕ) (Δ : ℤ) :
    c6DFT (prunedCount β N Δ) 2 = -(Δ : Eisen ℤ) * Eisen.rho ^ ((2 * ((6 - N % 6) % 6)) % 6) ∧
    c6DFT (prunedCount β N Δ) 3 = -(Δ : Eisen ℤ) * ((-1 : Eisen ℤ) ^ N) ∧
    c6DFT (prunedCount β N Δ) 4 = -(Δ : Eisen ℤ) * Eisen.rho ^ ((4 * ((6 - N % 6) % 6)) % 6) := by
  have h2 : c6DFT (prunedCount β N Δ) 2 =
      c6DFT (loopCount (β ^ N)) 2 - (Δ : Eisen ℤ) * Eisen.rho ^ ((2 * ((6 - N % 6) % 6)) % 6) := by
    change c6DFT (fun k ↦ loopCount (β ^ N) k - if (k.val + N) % 6 = 0 then Δ else 0) 2 = _
    rw [c6DFT_sub, c6DFT_delta_spike]; rfl
  have h3 : c6DFT (prunedCount β N Δ) 3 =
      c6DFT (loopCount (β ^ N)) 3 - (Δ : Eisen ℤ) * Eisen.rho ^ ((3 * ((6 - N % 6) % 6)) % 6) := by
    change c6DFT (fun k ↦ loopCount (β ^ N) k - if (k.val + N) % 6 = 0 then Δ else 0) 3 = _
    rw [c6DFT_sub, c6DFT_delta_spike]; rfl
  have h4 : c6DFT (prunedCount β N Δ) 4 =
      c6DFT (loopCount (β ^ N)) 4 - (Δ : Eisen ℤ) * Eisen.rho ^ ((4 * ((6 - N % 6) % 6)) % 6) := by
    change c6DFT (fun k ↦ loopCount (β ^ N) k - if (k.val + N) % 6 = 0 then Δ else 0) 4 = _
    rw [c6DFT_sub, c6DFT_delta_spike]; rfl
  rw [eisen_c6DFT_mode2, zero_sub] at h2
  rw [eisen_c6DFT_mode3, zero_sub] at h3
  rw [eisen_c6DFT_mode4, zero_sub] at h4
  have hsign : (Eisen.rho : Eisen ℤ) ^ ((3 * ((6 - N % 6) % 6)) % 6) = (-1 : Eisen ℤ) ^ N := by
    have hpar : (-1 : Eisen ℤ) ^ N = (-1 : Eisen ℤ) ^ (N % 2) := by
      conv_lhs => rw [← Nat.div_add_mod N 2]
      rw [pow_add, pow_mul]
      norm_num
    rw [hpar]
    have hlt : N % 6 < 6 := Nat.mod_lt N (by norm_num)
    have h2mod : N % 2 = (N % 6) % 2 := by omega
    rw [h2mod]
    generalize N % 6 = r at hlt ⊢
    interval_cases r
    · exact Eisen.rho_pow0
    · exact Eisen.rho_cube
    · exact Eisen.rho_pow0
    · exact Eisen.rho_cube
    · exact Eisen.rho_pow0
    · exact Eisen.rho_cube
  rw [hsign] at h3
  exact ⟨by rw [h2]; ring, by rw [h3]; ring, by rw [h4]; ring⟩

/-- Blind Recovery of Pruning Defect `Δ_N` and Unique Pruned Twist `k*(N)` from Broken-DFT:
    `-(-1)^N · (6 P̂_{N,3}^{(7)}) = Δ_N` and `P̂_{N,4}^{(7)} = ρ^{k*(N)} · P̂_{N,3}^{(7)}`. -/
theorem broken_c6DFT_recover_delta_and_twist (β : Eisen ℤ) (N : ℕ) (Δ : ℤ) :
    -((-1 : Eisen ℤ) ^ N) * c6DFT (prunedCount β N Δ) 3 = (Δ : Eisen ℤ) ∧
    c6DFT (prunedCount β N Δ) 4 =
      Eisen.rho ^ ((6 - N % 6) % 6) * c6DFT (prunedCount β N Δ) 3 := by
  rcases broken_c6DFT_modes_2_3_4 β N Δ with ⟨_, h3, h4⟩
  have hsq : ((-1 : Eisen ℤ) ^ N) * ((-1 : Eisen ℤ) ^ N) = 1 := by
    rw [← mul_pow]; norm_num
  constructor
  · rw [h3]
    calc -((-1 : Eisen ℤ) ^ N) * (-(Δ : Eisen ℤ) * (-1 : Eisen ℤ) ^ N)
        = (Δ : Eisen ℤ) * (((-1 : Eisen ℤ) ^ N) * ((-1 : Eisen ℤ) ^ N)) := by ring
      _ = (Δ : Eisen ℤ) := by rw [hsq, mul_one]
  · rw [h3, h4]
    have hexp :
        Eisen.rho ^ ((4 * ((6 - N % 6) % 6)) % 6) =
          Eisen.rho ^ ((6 - N % 6) % 6) * ((-1 : Eisen ℤ) ^ N) := by
      have hpar : (-1 : Eisen ℤ) ^ N = (-1 : Eisen ℤ) ^ ((N % 6) % 2) := by
        have h2mod : N % 2 = (N % 6) % 2 := by omega
        conv_lhs => rw [← Nat.div_add_mod N 2]
        rw [pow_add, pow_mul, h2mod]
        norm_num
      rw [hpar]
      have hlt : N % 6 < 6 := Nat.mod_lt N (by norm_num)
      generalize N % 6 = r at hlt ⊢
      interval_cases r <;> decide
    rw [hexp]
    ring

/-- FLAGSHIP Blind Broken-DFT Recovery of `β^N`:
    `(-1)^N · (6 P̂_{N,4}^{(7)}) - (6 P̂_{N,1}^{(7)}) = 6 β^N` for ALL `β`, `N`, `Δ`! -/
theorem broken_c6DFT_blind_recover_betaN (β : Eisen ℤ) (N : ℕ) (Δ : ℤ) :
    ((-1 : Eisen ℤ) ^ N) * c6DFT (prunedCount β N Δ) 4 - c6DFT (prunedCount β N Δ) 1 =
      6 * β ^ N := by
  have h1 : c6DFT (prunedCount β N Δ) 1 =
      -6 * β ^ N - (Δ : Eisen ℤ) * Eisen.rho ^ ((6 - N % 6) % 6) := by
    change c6DFT (fun k ↦ loopCount (β ^ N) k - if (k.val + N) % 6 = 0 then Δ else 0) 1 = _
    rw [c6DFT_sub, c6DFT_delta_spike, eisen_c6DFT_mode1]
    have h1m : ((1 : Fin 6).val * ((6 - N % 6) % 6)) % 6 = (6 - N % 6) % 6 := by
      simp only [Fin.val_one, one_mul]; omega
    rw [h1m]
  have h4 := (broken_c6DFT_modes_2_3_4 β N Δ).2.2
  have hcancel :
      ((-1 : Eisen ℤ) ^ N) * Eisen.rho ^ ((4 * ((6 - N % 6) % 6)) % 6) =
        Eisen.rho ^ ((6 - N % 6) % 6) := by
    have hpar : (-1 : Eisen ℤ) ^ N = (-1 : Eisen ℤ) ^ ((N % 6) % 2) := by
      have h2mod : N % 2 = (N % 6) % 2 := by omega
      conv_lhs => rw [← Nat.div_add_mod N 2]
      rw [pow_add, pow_mul, h2mod]
      norm_num
    rw [hpar]
    have hlt : N % 6 < 6 := Nat.mod_lt N (by norm_num)
    generalize N % 6 = r at hlt ⊢
    interval_cases r <;> decide
  rw [h1, h4]
  linear_combination -(Δ : Eisen ℤ) * hcancel

/-- Concrete Row-1 Broken-DFT certificate for `β = 3 + ω`: pruned counts `[3, 4, 9, 13, 12, 1]`
    blindly recover `Δ_1 = 6` (second-prime pruning factor `7 / 1 = 7`) and `β = 3 + ω`. -/
theorem broken_c6DFT_row1_certificate :
    (∀ k : Fin 6, prunedCount beta31 1 6 k = ![3, 4, 9, 13, 12, 1] k) ∧
    c6DFT (prunedCount beta31 1 6) 3 = 6 ∧
    ((-1 : Eisen ℤ) ^ 1) * c6DFT (prunedCount beta31 1 6) 4 -
      c6DFT (prunedCount beta31 1 6) 1 = 6 * beta31 := by
  refine ⟨fun k ↦ by fin_cases k <;> decide, by decide, ?_⟩
  simpa only [pow_one] using broken_c6DFT_blind_recover_betaN beta31 1 6

end BrokenDFTPruning

/-! ### II.3 4-Class Matrix-Adic Taxonomy & 4D Non-Commuting `M_2(ℤ[ω])` Systems -/

section MatrixAdicTaxonomy

/-- Class I companion matrix for `t^2 - 2`. -/
def matComp : Matrix (Fin 2) (Fin 2) ℤ := !![0, 2; 1, 0]

/-- Class II ramified anisotropic hyperbolic matrix `B_ram = [[3, 1], [1, 2]]`. -/
def matRam : Matrix (Fin 2) (Fin 2) ℤ := !![3, 1; 1, 2]

/-- Unimodular unit factor `U = B_ram - I = [[2, 1], [1, 1]] ∈ SL_2(ℤ)`. -/
def matRamU : Matrix (Fin 2) (Fin 2) ℤ := !![2, 1; 1, 1]

/-- Class II split anisotropic hyperbolic matrix `B_split = [[4, 1], [1, 3]]`. -/
def matSplit : Matrix (Fin 2) (Fin 2) ℤ := !![4, 1; 1, 3]

/-- Class III non-diagonalizable Jordan block `B_J = [[2, 1], [0, 2]]`. -/
def matJordan : Matrix (Fin 2) (Fin 2) ℤ := !![2, 1; 0, 2]

/-- Class I companion `t^2 - 2`: `B^2 = 2 I` and `det B = -2`. -/
theorem class1_companion_sq_det :
    matComp ^ 2 = (2 : ℤ) • (1 : Matrix (Fin 2) (Fin 2) ℤ) ∧ Matrix.det matComp = -2 := by
  constructor
  · ext i j; fin_cases i <;> fin_cases j <;> decide
  · rw [Matrix.det_fin_two]; decide

/-- Class II anisotropic dichotomy: `B_ram^2 = 5 U` (`det U = 1`, `det B_ram = 5`) vs.
    `B_split` (`det B_split = 11`, `B_split^2 - 7 B_split + 11 I = 0`). -/
theorem class2_anisotropic_ram_vs_split :
    Matrix.det matRam = 5 ∧ Matrix.det matRamU = 1 ∧
    matRam ^ 2 = (5 : ℤ) • matRamU ∧
    matRam ^ 2 - (5 : ℤ) • matRam + (5 : ℤ) • 1 = 0 ∧
    Matrix.det matSplit = 11 ∧
    matSplit ^ 2 - (7 : ℤ) • matSplit + (11 : ℤ) • 1 = 0 := by
  refine ⟨by rw [Matrix.det_fin_two]; decide, by rw [Matrix.det_fin_two]; decide, ?_, ?_,
    by rw [Matrix.det_fin_two]; decide, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> decide
  · ext i j; fin_cases i <;> fin_cases j <;> decide
  · ext i j; fin_cases i <;> fin_cases j <;> decide

/-- Class III Jordan block exact power law: `B_J^k = [[2^k, k · 2^{k-1}], [0, 2^k]]` (`k ≥ 1`). -/
theorem class3_jordan_pow (k : ℕ) (hk : 1 ≤ k) :
    matJordan ^ k = !![(2 : ℤ) ^ k, (k : ℤ) * (2 : ℤ) ^ (k - 1); 0, (2 : ℤ) ^ k] := by
  obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hk
  induction m with
  | zero =>
    ext i j; fin_cases i <;> fin_cases j <;> decide
  | succ m ih =>
    have ih' := ih (by omega)
    rw [pow_succ, ih']
    refine Matrix.ext fun i j ↦ ?_
    fin_cases i <;> fin_cases j
    · change (2 : ℤ) ^ (m + 1) * 2 + ((m + 1 : ℕ) : ℤ) * 2 ^ (m + 1 - 1) * 0 = 2 ^ (m + 1 + 1)
      ring
    · change (2 : ℤ) ^ (m + 1) * 1 + ((m + 1 : ℕ) : ℤ) * 2 ^ (m + 1 - 1) * 2 =
        ((m + 1 + 1 : ℕ) : ℤ) * 2 ^ (m + 1 + 1 - 1)
      simp only [Nat.add_sub_cancel]
      push_cast
      ring
    · change (0 : ℤ) * 2 + 2 ^ (m + 1) * 0 = 0
      ring
    · change (0 : ℤ) * 1 + 2 ^ (m + 1) * 2 = 2 ^ (m + 1 + 1)
      ring

/-- Class III Jordan determinant `det(B_J^N - I) = (2^N - 1)^2` and cofinality
    `B_J^{k+1} = 2^k · [[2, k + 1], [0, 2]]` for all `k ≥ 1`. -/
theorem class3_jordan_det_and_cofinality (N : ℕ) (hN : 1 ≤ N) :
    Matrix.det (matJordan ^ N - 1) = ((2 : ℤ) ^ N - 1) ^ 2 ∧
    matJordan ^ (N + 1) = (2 : ℤ) ^ N • !![(2 : ℤ), (N : ℤ) + 1; 0, 2] := by
  constructor
  · rw [class3_jordan_pow N hN, Matrix.det_fin_two]
    simp only [Matrix.sub_apply, Matrix.one_apply, Matrix.of_apply, Matrix.cons_val_zero,
      Matrix.cons_val_one, Fin.isValue, ↓reduceIte, Fin.reduceEq]
    ring
  · rw [class3_jordan_pow (N + 1) (by omega)]
    refine Matrix.ext fun i j ↦ ?_
    fin_cases i <;> fin_cases j
    · change (2 : ℤ) ^ (N + 1) = 2 ^ N * 2; ring
    · change ((N + 1 : ℕ) : ℤ) * 2 ^ (N + 1 - 1) = 2 ^ N * ((N : ℤ) + 1)
      simp only [Nat.add_sub_cancel]; push_cast; ring
    · change (0 : ℤ) = 2 ^ N * 0; ring
    · change (2 : ℤ) ^ (N + 1) = 2 ^ N * 2; ring

/-- Exact `N = 6` Jordan fixed-point group separation from `2 I`:
    `gcd(N, 2^N - 1) = 1` for `N = 1..5`, jumping to `gcd(6, 63) = 3 ≠ 1` (`3969 = 3 · 1323`)! -/
theorem class3_jordan_N6_separation :
    (∀ N ∈ ({1, 2, 3, 4, 5} : Finset ℕ), Nat.gcd N (2 ^ N - 1) = 1) ∧
    Nat.gcd 6 (2 ^ 6 - 1) = 3 ∧
    (2 ^ 6 - 1) ^ 2 = 3 * 1323 := by
  decide

/-- Class IV 4D non-commuting Eisenstein matrix `B_1 = [[0, -β], [1, 1]] ∈ M_2(ℤ[ω])`. -/
def matB1 : Matrix (Fin 2) (Fin 2) (Eisen ℤ) := !![0, -beta31; 1, 1]

/-- Class IV 4D non-commuting Eisenstein matrix `B_2 = [[1, -β], [1, 0]] ∈ M_2(ℤ[ω])`. -/
def matB2 : Matrix (Fin 2) (Fin 2) (Eisen ℤ) := !![1, -beta31; 1, 0]

/-- Class IV 4D matrices `B_1, B_2`: common determinant `β` (`|det_ℝ| = 7`), common characteristic
    polynomial `t^2 - t + β = 0`, yet non-zero commutator `[B_1, B_2] = [[0, 2β], [2, 0]] ≠ 0`! -/
theorem class4_B1_B2_noncommuting :
    Matrix.det matB1 = beta31 ∧ Matrix.det matB2 = beta31 ∧
    matB1 ^ 2 - matB1 + beta31 • (1 : Matrix (Fin 2) (Fin 2) (Eisen ℤ)) = 0 ∧
    matB2 ^ 2 - matB2 + beta31 • (1 : Matrix (Fin 2) (Fin 2) (Eisen ℤ)) = 0 ∧
    matB1 * matB2 - matB2 * matB1 = !![0, 2 * beta31; 2, 0] ∧
    matB1 * matB2 ≠ matB2 * matB1 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [Matrix.det_fin_two]; decide
  · rw [Matrix.det_fin_two]; decide
  · refine Matrix.ext fun i j ↦ ?_; fin_cases i <;> fin_cases j <;> decide
  · refine Matrix.ext fun i j ↦ ?_; fin_cases i <;> fin_cases j <;> decide
  · refine Matrix.ext fun i j ↦ ?_; fin_cases i <;> fin_cases j <;> decide
  · intro heq
    have h10 := congrArg (fun M : Matrix (Fin 2) (Fin 2) (Eisen ℤ) ↦ M 1 0) heq
    have hne : (matB1 * matB2) 1 0 ≠ (matB2 * matB1) 1 0 := by decide
    exact hne h10

/-- Universal Matrix-Adic Carry 2-Cocycle Law: over ANY `CommRing R`, invertible matrix `Binv`,
    and digit selector `δ`, the quotient shift `T_B(x) = B⁻¹(x - δ(x))` and carry
    `c_B(x, y) = B⁻¹(δ(x) + δ(y) - δ(x + y))` satisfy exact additivity & 2-cocycle equations. -/
theorem matrix_carry_2cocycle {R : Type*} [CommRing R] {n : ℕ}
    (Binv : Matrix (Fin n) (Fin n) R) (δ : (Fin n → R) → (Fin n → R))
    (x y z : Fin n → R) :
    let T := fun v ↦ Binv *ᵥ (v - δ v)
    let c := fun u v ↦ Binv *ᵥ (δ u + δ v - δ (u + v))
    T (x + y) = T x + T y + c x y ∧
    c x y + c (x + y) z = c y z + c x (y + z) := by
  dsimp only
  constructor
  · rw [← Matrix.mulVec_add, ← Matrix.mulVec_add]
    congr 1
    ext i
    simp only [Pi.add_apply, Pi.sub_apply]
    ring
  · rw [← Matrix.mulVec_add, ← Matrix.mulVec_add]
    congr 1
    ext i
    rw [add_assoc x y z]
    simp only [Pi.add_apply, Pi.sub_apply]
    ring

/-- Explicit 4D Cross-Matrix Carry Non-Commutativity Witness at `w = (1, ω) ∈ ℤ[ω]^2`:
    `[T_{B1}, S_{B2}](w) = (1 - 2ω, 0) ≠ (3ω, -ω) = [T_{B2}, S_{B1}](w)`! -/
theorem class4_cross_matrix_carry_noncomm_witness :
    let B1 : Matrix (Fin 2) (Fin 2) (Eisen ℚ) := !![0, -Eisen.toRat beta31; 1, 1]
    let B1inv : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
      !![beta31Inv, 1; -beta31Inv, 0]
    let B2 : Matrix (Fin 2) (Fin 2) (Eisen ℚ) := !![1, -Eisen.toRat beta31; 1, 0]
    let B2inv : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
      !![0, 1; -beta31Inv, beta31Inv]
    let w : Fin 2 → Eisen ℚ := ![1, Eisen.omega]
    let d1_w : Fin 2 → Eisen ℚ := ![1, 0]
    let d1_B2w : Fin 2 → Eisen ℚ := ![1, 0]
    let d2_w : Fin 2 → Eisen ℚ := ![Eisen.omega, 0]
    let d2_B1w : Fin 2 → Eisen ℚ := ![-1 - Eisen.omega, 0]
    let comm12 := B1inv *ᵥ (B2 *ᵥ w - d1_B2w) - B2 *ᵥ (B1inv *ᵥ (w - d1_w))
    let comm21 := B2inv *ᵥ (B1 *ᵥ w - d2_B1w) - B1 *ᵥ (B2inv *ᵥ (w - d2_w))
    B1inv * B1 = 1 ∧ B2inv * B2 = 1 ∧
    comm12 = ![1 - 2 * Eisen.omega, 0] ∧
    comm21 = ![3 * Eisen.omega, -Eisen.omega] ∧
    comm12 ≠ comm21 := by
  dsimp only
  have h1 : (!![beta31Inv, 1; -beta31Inv, 0] : Matrix (Fin 2) (Fin 2) (Eisen ℚ)) *
      !![0, -Eisen.toRat beta31; 1, 1] = 1 := by
    refine Matrix.ext fun i j ↦ ?_
    fin_cases i <;> fin_cases j <;>
      simp only [Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.one_apply, Fin.isValue, ↓reduceIte] <;>
      refine Eisen.ext ?_ ?_ <;>
      simp only [beta31Inv, Eisen.toRat, beta31, Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
        Eisen.one_a, Eisen.one_b] <;>
      norm_num
  have h2 : (!![0, 1; -beta31Inv, beta31Inv] : Matrix (Fin 2) (Fin 2) (Eisen ℚ)) *
      !![1, -Eisen.toRat beta31; 1, 0] = 1 := by
    refine Matrix.ext fun i j ↦ ?_
    fin_cases i <;> fin_cases j <;>
      simp only [Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply, Matrix.cons_val_zero,
        Matrix.cons_val_one, Matrix.one_apply, Fin.isValue, ↓reduceIte] <;>
      refine Eisen.ext ?_ ?_ <;>
      simp only [beta31Inv, Eisen.toRat, beta31, Eisen.add_a, Eisen.add_b, Eisen.mul_a, Eisen.mul_b,
        Eisen.one_a, Eisen.one_b] <;>
      norm_num
  have hc12 :
      (!![beta31Inv, 1; -beta31Inv, 0] : Matrix (Fin 2) (Fin 2) (Eisen ℚ)) *ᵥ
        (!![1, -Eisen.toRat beta31; 1, 0] *ᵥ ![1, Eisen.omega] - ![1, 0]) -
      !![1, -Eisen.toRat beta31; 1, 0] *ᵥ
        (!![beta31Inv, 1; -beta31Inv, 0] *ᵥ (![1, Eisen.omega] - ![1, 0])) =
      ![1 - 2 * Eisen.omega, 0] := by
    funext i
    fin_cases i <;>
      simp only [Matrix.mulVec, dotProduct, Fin.sum_univ_two, Pi.sub_apply, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue] <;>
      refine Eisen.ext ?_ ?_ <;>
      simp only [beta31Inv, Eisen.toRat, beta31, Eisen.omega, Eisen.add_a, Eisen.add_b,
        Eisen.sub_a, Eisen.sub_b, Eisen.mul_a, Eisen.mul_b, Eisen.neg_a, Eisen.neg_b,
        Eisen.one_a, Eisen.one_b, Eisen.zero_a, Eisen.zero_b] <;>
      norm_num
  have hc21 :
      (!![0, 1; -beta31Inv, beta31Inv] : Matrix (Fin 2) (Fin 2) (Eisen ℚ)) *ᵥ
        (!![0, -Eisen.toRat beta31; 1, 1] *ᵥ ![1, Eisen.omega] - ![-1 - Eisen.omega, 0]) -
      !![0, -Eisen.toRat beta31; 1, 1] *ᵥ
        (!![0, 1; -beta31Inv, beta31Inv] *ᵥ (![1, Eisen.omega] - ![Eisen.omega, 0])) =
      ![3 * Eisen.omega, -Eisen.omega] := by
    funext i
    fin_cases i <;>
      simp only [Matrix.mulVec, dotProduct, Fin.sum_univ_two, Pi.sub_apply, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Fin.isValue] <;>
      refine Eisen.ext ?_ ?_ <;>
      simp only [beta31Inv, Eisen.toRat, beta31, Eisen.omega, Eisen.add_a, Eisen.add_b,
        Eisen.sub_a, Eisen.sub_b, Eisen.mul_a, Eisen.mul_b, Eisen.neg_a, Eisen.neg_b,
        Eisen.one_a, Eisen.one_b, Eisen.zero_a, Eisen.zero_b] <;>
      norm_num
  refine ⟨h1, h2, hc12, hc21, ?_⟩
  rw [hc12, hc21]
  intro heq
  have h0 := congrArg (fun v : Fin 2 → Eisen ℚ ↦ (v 0).a) heq
  simp only [Matrix.cons_val_zero, Eisen.sub_a, Eisen.mul_a, Eisen.one_a, Eisen.omega,
    Eisen.ofNat_a, Eisen.ofNat_b] at h0
  norm_num at h0

end MatrixAdicTaxonomy

/-! ### II.4 Double-Loop Fusion `ℙ¹(C_{N,k})`, Dihedral Time-Reversal, & `[NULL]` Lift Wall -/

section DoubleLoopFusion

variable {R : Type*} [CommRing R]

/-- Homogeneous projective equivalence on `R × R` modulo `Rˣ`. -/
def projEq (p q : R × R) : Prop :=
  ∃ u : Rˣ, p.1 = (u : R) * q.1 ∧ p.2 = (u : R) * q.2

/-- Projective equivalence `projEq` is a genuine equivalence relation over ANY `CommRing R`. -/
theorem projEq_equivalence : Equivalence (@projEq R _) where
  refl p := ⟨1, by simp only [Units.val_one, one_mul], by simp only [Units.val_one, one_mul]⟩
  symm := by
    rintro p q ⟨u, h1, h2⟩
    refine ⟨u⁻¹, ?_, ?_⟩
    · rw [h1, ← mul_assoc, Units.inv_mul, one_mul]
    · rw [h2, ← mul_assoc, Units.inv_mul, one_mul]
  trans := by
    rintro p q r ⟨u, h1, h2⟩ ⟨v, k1, k2⟩
    refine ⟨u * v, ?_, ?_⟩
    · rw [h1, k1, Units.val_mul, mul_assoc]
    · rw [h2, k2, Units.val_mul, mul_assoc]

/-- Solenoid scale shift `T([x : y]) = [β x : y]` on homogeneous coordinates. -/
def wheelShift (β : Rˣ) (p : R × R) : R × R := ((β : R) * p.1, p.2)

/-- Inverse scale shift `T⁻¹([x : y]) = [β⁻¹ x : y]` on homogeneous coordinates. -/
def wheelShiftInv (β : Rˣ) (p : R × R) : R × R := (((β⁻¹ : Rˣ) : R) * p.1, p.2)

/-- Value-infinity Möbius inversion `J([x : y]) = [-y : x]`. -/
def wheelJ (p : R × R) : R × R := (-p.2, p.1)

/-- Curved `s = -2` / Artin–Schreier projective wheel addition `p ⊕_{μ,λ} q`. -/
def wheelAdd (μ lam : R) (p q : R × R) : R × R :=
  (p.1 * q.2 + p.2 * q.1 + μ * p.1 * q.1, p.2 * q.2 - lam * p.1 * q.1)

/-- Exact involutive projective law `J^2 = id` over ANY `CommRing R`. -/
theorem double_loop_J_sq (p : R × R) :
    projEq (wheelJ (wheelJ p)) p := by
  refine ⟨-1, ?_, ?_⟩
  · simp only [wheelJ, Units.val_neg, Units.val_one, neg_one_mul]
  · simp only [wheelJ, Units.val_neg, Units.val_one, neg_one_mul]

/-- FLAGSHIP Double-Loop Dihedral Time-Reversal Law over ANY `CommRing R` and unit `β ∈ Rˣ`:
    `J ∘ T ∘ J⁻¹ = T⁻¹` projectively! -/
theorem double_loop_dihedral_time_reversal (β : Rˣ) (p : R × R) :
    projEq (wheelJ (wheelShift β (wheelJ p))) (wheelShiftInv β p) := by
  refine ⟨-β, ?_, ?_⟩
  · simp only [wheelJ, wheelShift, wheelShiftInv, Units.val_neg, neg_mul, ← mul_assoc,
      Units.mul_inv, one_mul]
  · simp only [wheelJ, wheelShift, wheelShiftInv, Units.val_neg, neg_mul, mul_neg]

/-- Exact `β`-Scaling Covariance of Curved Projective Addition over ANY `CommRing R` and `β ∈ Rˣ`:
    `T(p ⊕_{μ,λ} q) = T(p) ⊕_{β⁻¹ μ, β⁻² λ} T(q)` identically! -/
theorem double_loop_beta_scaling_covariance (β : Rˣ) (μ lam : R) (p q : R × R) :
    wheelShift β (wheelAdd μ lam p q) =
      wheelAdd (((β⁻¹ : Rˣ) : R) * μ) (((β⁻¹ : Rˣ) : R) ^ 2 * lam)
        (wheelShift β p) (wheelShift β q) := by
  have hinv : (β : R) * ((β⁻¹ : Rˣ) : R) = 1 := β.mul_inv
  ext
  · simp only [wheelShift, wheelAdd]
    calc (β : R) * (p.1 * q.2 + p.2 * q.1 + μ * p.1 * q.1)
        = (β : R) * p.1 * q.2 + p.2 * ((β : R) * q.1) +
            ((β : R) * ((β⁻¹ : Rˣ) : R)) * (μ * ((β : R) * p.1) * q.1) := by
          rw [hinv]; ring
      _ = (β : R) * p.1 * q.2 + p.2 * ((β : R) * q.1) +
            ((β⁻¹ : Rˣ) : R) * μ * ((β : R) * p.1) * ((β : R) * q.1) := by ring
  · simp only [wheelShift, wheelAdd]
    have hsq : ((β⁻¹ : Rˣ) : R) ^ 2 * (β : R) ^ 2 = 1 := by
      rw [← mul_pow, mul_comm, hinv, one_pow]
    calc p.2 * q.2 - lam * p.1 * q.1
        = p.2 * q.2 - (((β⁻¹ : Rˣ) : R) ^ 2 * (β : R) ^ 2) * (lam * p.1 * q.1) := by
          rw [hsq, one_mul]
      _ = p.2 * q.2 - ((β⁻¹ : Rˣ) : R) ^ 2 * lam * ((β : R) * p.1) * ((β : R) * q.1) := by
          ring

/-- Bare `λ = 1` inversion covariance: `J(p) ⊕_1 J(q) = p ⊕_1 q` projectively. -/
theorem double_loop_J_bare_add (p q : R × R) :
    projEq (wheelAdd 0 1 (wheelJ p) (wheelJ q)) (wheelAdd 0 1 p q) := by
  refine ⟨-1, ?_, ?_⟩
  · simp only [wheelAdd, wheelJ, Units.val_neg, Units.val_one]; ring
  · simp only [wheelAdd, wheelJ, Units.val_neg, Units.val_one]; ring

/-- Complete Row-1 Twisted Loop Ring Atlas for `β = 3 + ω`: exact generators `α_k = β - ρ^k`
    and norms `3, 4, 9, 13, 12, 7` realizing `𝔽_3, 𝔽_4, 𝔽_3[ε]/(ε^2), 𝔽_13, 𝔽_4×𝔽_3, 𝔽_7`. -/
theorem row1_twisted_loop_ring_atlas :
    (beta31 - 1 = ⟨2, 1⟩ ∧ Eisen.norm (beta31 - 1) = 3) ∧
    (beta31 - Eisen.rho = ⟨2, 0⟩ ∧ Eisen.norm (beta31 - Eisen.rho) = 4) ∧
    (beta31 - Eisen.rho ^ 2 = ⟨3, 0⟩ ∧ Eisen.norm (beta31 - Eisen.rho ^ 2) = 9) ∧
    (beta31 - Eisen.rho ^ 3 = ⟨4, 1⟩ ∧ Eisen.norm (beta31 - Eisen.rho ^ 3) = 13) ∧
    (beta31 - Eisen.rho ^ 4 = 2 * ⟨2, 1⟩ ∧ Eisen.norm (beta31 - Eisen.rho ^ 4) = 12) ∧
    (beta31 - Eisen.rho ^ 5 = ⟨3, 2⟩ ∧ Eisen.norm (beta31 - Eisen.rho ^ 5) = 7) := by
  decide

/-- Sharp `[NULL]` Additive Solenoid `J`-Lift Obstruction: at `(x, z) = (1, 3)` with shift `v = 1`,
    componentwise `J(x, z) = (-1/x, -1/z)` fails anti-diagonal matching (`w_ℂ = 1/2 ≠ 1/6 = w_β`),
    so `J` cannot descend to `Σ_β` or `𝔸_{ℚ(ω)} / ℚ(ω)`. -/
theorem additive_solenoid_J_lift_null :
    let x : ℚ := 1
    let z : ℚ := 3
    let v : ℚ := 1
    let wC : ℚ := (-1 / (x + v)) - (-1 / x)
    let wB : ℚ := -((-1 / (z - v)) - (-1 / z))
    wC = 1 / 2 ∧ wB = 1 / 6 ∧ wC ≠ wB ∧
    ¬ (∃ w : ℚ, (-1 / (x + v)) - (-1 / x) = w ∧ (-1 / (z - v)) - (-1 / z) = -w) := by
  dsimp only
  refine ⟨by norm_num, by norm_num, by norm_num, ?_⟩
  rintro ⟨w, h1, h2⟩
  linarith

end DoubleLoopFusion

/-! ============================================================================
## Part III — Hybrid `p`-Adic, Base-`β`, & Adelic Hilbert Space Transforms
============================================================================ -/

/-! ### III.1 5-Variable Isotropic `[NULL]` Wall & Exact Anisotropy Ceilings -/

section IsotropicNullWall

/-- Exact anisotropy ceiling at `p = 5` (`d_max = 1`): isotropic 2-variable witness
    `1^2 + 2^2 = 0`. -/
theorem isotropic_p5_d2 : (1 : ZMod 5) ^ 2 + (2 : ZMod 5) ^ 2 = 0 := by
  decide

/-- Exact anisotropy ceiling at `p = 3` (`d_max = 2`): anisotropic in `2` variables,
    isotropic witness `1^2 + 1^2 + 1^2 = 0` in `3` variables. -/
theorem anisotropy_ceiling_p3 :
    (∀ x y : ZMod 3, x ^ 2 + y ^ 2 = 0 → x = 0 ∧ y = 0) ∧
    ((1 : ZMod 3) ^ 2 + 1 ^ 2 + 1 ^ 2 = 0) := by
  decide

/-- Exact anisotropy ceiling at `p = 7` (`d_max = 2`): anisotropic in `2` variables,
    isotropic witness `1^2 + 2^2 + 3^2 = 0` in `3` variables. -/
theorem anisotropy_ceiling_p7 :
    (∀ x y : ZMod 7, x ^ 2 + y ^ 2 = 0 → x = 0 ∧ y = 0) ∧
    ((1 : ZMod 7) ^ 2 + 2 ^ 2 + 3 ^ 2 = 0) := by
  decide

/-- Exhaustive mod-8 anisotropy proof for `p = 2` (`d_max = 4`):
    `x_1^2 + x_2^2 + x_3^2 + x_4^2 ≡ 0 (mod 8)` forces ALL four coordinates to be even! -/
theorem anisotropic_p2_d4_mod8 (x1 x2 x3 x4 : ZMod 8)
    (h : x1 ^ 2 + x2 ^ 2 + x3 ^ 2 + x4 ^ 2 = 0) :
    x1.val % 2 = 0 ∧ x2.val % 2 = 0 ∧ x3.val % 2 = 0 ∧ x4.val % 2 = 0 := by
  revert x1 x2 x3 x4 h
  decide

/-- Integer version of `p = 2` 4-variable anisotropy: `8 ∣ ∑_{i=1}^4 x_i^2` implies all `x_i`
    are even. -/
theorem anisotropic_p2_d4_int (x1 x2 x3 x4 : ℤ)
    (h : (8 : ℤ) ∣ x1 ^ 2 + x2 ^ 2 + x3 ^ 2 + x4 ^ 2) :
    (2 : ℤ) ∣ x1 ∧ (2 : ℤ) ∣ x2 ∧ (2 : ℤ) ∣ x3 ∧ (2 : ℤ) ∣ x4 := by
  have hz :
      ((x1 : ZMod 8) ^ 2 + (x2 : ZMod 8) ^ 2 + (x3 : ZMod 8) ^ 2 + (x4 : ZMod 8) ^ 2) = 0 := by
    have h0 := (ZMod.intCast_zmod_eq_zero_iff_dvd _ 8).mpr h
    simpa only [Int.cast_add, Int.cast_pow] using h0
  rcases anisotropic_p2_d4_mod8 x1 x2 x3 x4 hz with ⟨h1, h2, h3, h4⟩
  have h2dvd : ∀ a : ℤ, (a : ZMod 8).val % 2 = 0 → (2 : ℤ) ∣ a := by
    intro a ha
    have hmod : (a : ZMod 8) = ((a : ZMod 8).val : ZMod 8) := (ZMod.natCast_zmod_val _).symm
    have hm : (a : ZMod 2) = 0 := by
      have hcast := congrArg (ZMod.castHom (by norm_num : 2 ∣ 8) (ZMod 2)) hmod
      simp only [map_intCast, map_natCast] at hcast
      rw [hcast, ZMod.natCast_eq_zero_iff]
      exact Nat.dvd_of_mod_eq_zero ha
    exact (ZMod.intCast_zmod_eq_zero_iff_dvd a 2).mp hm
  exact ⟨h2dvd x1 h1, h2dvd x2 h2, h2dvd x3 h3, h2dvd x4 h4⟩

/-- 5-Variable Isotropic `[NULL]` Witnesses for `p = 2` mod `8, 16, 32, 64`:
    `1^2 + 1^2 + 1^2 + 1^2 + 2^2 ≡ 0 (mod 8)` and Hensel-lifted `1^2 + 1^2 + 1^2 + 2^2 + z^2 ≡ 0`
    for `z = 1 (mod 8)`, `z = 3 (mod 16)`, `z = 5 (mod 32)`, `z = 21 (mod 64)`. -/
theorem isotropic_p2_d5_mod8_16_32_64 :
    ((1 : ZMod 8) ^ 2 + 1 ^ 2 + 1 ^ 2 + 1 ^ 2 + 2 ^ 2 = 0) ∧
    ((1 : ZMod 16) ^ 2 + 1 ^ 2 + 1 ^ 2 + 2 ^ 2 + 3 ^ 2 = 0) ∧
    ((1 : ZMod 32) ^ 2 + 1 ^ 2 + 1 ^ 2 + 2 ^ 2 + 5 ^ 2 = 0) ∧
    ((1 : ZMod 64) ^ 2 + 1 ^ 2 + 1 ^ 2 + 2 ^ 2 + 21 ^ 2 = 0) := by
  decide

/-- Exact Cuntz `𝒪_p` one-sided digit-shift defect rank `p^k - p^{k-1} = (p - 1) p^{k-1}`. -/
theorem cuntz_shift_defect_rank (p k : ℕ) (hk : 1 ≤ k) :
    p ^ k - p ^ (k - 1) = (p - 1) * p ^ (k - 1) := by
  have hpow : p ^ k = p * p ^ (k - 1) := by
    conv_lhs => rw [← Nat.sub_add_cancel hk, pow_succ']
  rw [hpow, Nat.sub_mul, one_mul]

end IsotropicNullWall

/-! ### III.2 FLAGSHIP — Exact `p`-Independent Carry-Defect Commutator Law (ALL `p ≥ 2, k ≥ 2`) -/

section MonnaCarryDefectCommutator

/-- Exact `k`-digit base-`p` Monna digit-reversal map `ρ_{p,k}` on `{0, ..., p^k - 1}`. -/
def monnaRev (p : ℕ) : ℕ → ℕ → ℕ
  | 0, _ => 0
  | k + 1, x => (x % p) * p ^ k + monnaRev p k (x / p)

/-- Range bound `monnaRev p k x < p^k` for every `p ≥ 2` and `k, x : ℕ`. -/
theorem monnaRev_lt (p : ℕ) (hp : 2 ≤ p) : ∀ k x : ℕ, monnaRev p k x < p ^ k
  | 0, _ => by simp only [monnaRev, pow_zero]; omega
  | k + 1, x => by
    have ih := monnaRev_lt p hp k (x / p)
    have hmod : x % p < p := Nat.mod_lt x (by omega)
    have hmul : (x % p) * p ^ k + p ^ k ≤ p * p ^ k := by
      have hle : x % p + 1 ≤ p := hmod
      calc (x % p) * p ^ k + p ^ k = (x % p + 1) * p ^ k := by ring
        _ ≤ p * p ^ k := Nat.mul_le_mul_right _ hle
    simp only [monnaRev, pow_succ']
    omega

/-- MSB-shift law for Monna reversal: prepending top digit `d < p` to `x < p^k` appends `d`
    at the LSB of the reversed word. -/
theorem monnaRev_shift (p : ℕ) (hp : 2 ≤ p) :
    ∀ k x d : ℕ, x < p ^ k → d < p →
      monnaRev p (k + 1) (d * p ^ k + x) = monnaRev p k x * p + d
  | 0, x, d, hx, hd => by
    have hx0 : x = 0 := by simp only [pow_zero] at hx; omega
    subst hx0
    simp only [monnaRev, pow_zero, mul_one, add_zero, zero_mul, zero_add,
      Nat.mod_eq_of_lt hd]
  | k + 1, x, d, hx, hd => by
    have hp0 : 0 < p := by omega
    have hdiv_lt : x / p < p ^ k := by
      rw [Nat.div_lt_iff_lt_mul hp0]
      simpa only [pow_succ] using hx
    have hmul_eq : d * p ^ (k + 1) + x = x + (d * p ^ k) * p := by
      rw [pow_succ]; ring
    have hmod : (d * p ^ (k + 1) + x) % p = x % p := by
      rw [hmul_eq, Nat.add_mul_mod_self_right]
    have hdiv : (d * p ^ (k + 1) + x) / p = d * p ^ k + x / p := by
      rw [hmul_eq, Nat.add_mul_div_right _ _ hp0, add_comm]
    rw [monnaRev, hmod, hdiv, monnaRev_shift p hp k (x / p) d hdiv_lt hd]
    rw [monnaRev, pow_succ]
    ring

/-- Monna digit-reversal is an exact involution on `{0, ..., p^k - 1}` for all `p ≥ 2, k : ℕ`. -/
theorem monnaRev_invol (p : ℕ) (hp : 2 ≤ p) :
    ∀ k x : ℕ, x < p ^ k → monnaRev p k (monnaRev p k x) = x
  | 0, x, hx => by simp only [pow_zero] at hx; simp only [monnaRev]; omega
  | k + 1, x, hx => by
    have hp0 : 0 < p := by omega
    have hdiv_lt : x / p < p ^ k := by
      rw [Nat.div_lt_iff_lt_mul hp0]
      simpa only [pow_succ] using hx
    have hrev_lt : monnaRev p k (x / p) < p ^ k := monnaRev_lt p hp k (x / p)
    have hmod_lt : x % p < p := Nat.mod_lt x hp0
    have hstep : monnaRev p (k + 1) x = (x % p) * p ^ k + monnaRev p k (x / p) := rfl
    rw [hstep, monnaRev_shift p hp k (monnaRev p k (x / p)) (x % p) hrev_lt hmod_lt,
      monnaRev_invol p hp k (x / p) hdiv_lt]
    have hdm := Nat.div_add_mod x p
    rw [mul_comm] at hdm
    omega

/-- Exact Monna reversal of a leading run of `r` maximal digits `(p - 1)` above `z < p^m`. -/
theorem monnaRev_top_run (p : ℕ) (hp : 2 ≤ p) :
    ∀ r m z : ℕ, z < p ^ m →
      monnaRev p (r + m) (p ^ (r + m) - p ^ m + z) = (p ^ r - 1) + p ^ r * monnaRev p m z
  | 0, m, z, _ => by
    simp only [zero_add, Nat.sub_self, pow_zero, one_mul]
  | r + 1, m, z, hz => by
    have hpm_pos : 1 ≤ p ^ m := Nat.one_le_pow m p (by omega)
    have hprm_le : p ^ m ≤ p ^ (r + m) := Nat.pow_le_pow_right (by omega) (by omega)
    have harg : p ^ (r + 1 + m) - p ^ m + z =
        (p - 1) * p ^ (r + m) + (p ^ (r + m) - p ^ m + z) := by
      have hpow : p ^ (r + 1 + m) = p * p ^ (r + m) := by
        rw [show r + 1 + m = (r + m) + 1 by omega, pow_succ']
      have hsub : (p - 1) * p ^ (r + m) + p ^ (r + m) = p * p ^ (r + m) := by
        rw [Nat.sub_mul, one_mul, Nat.sub_add_cancel (Nat.le_mul_of_pos_left _ (by omega))]
      omega
    have hlt : p ^ (r + m) - p ^ m + z < p ^ (r + m) := by omega
    have hadd_eq : r + 1 + m = (r + m) + 1 := by omega
    rw [harg, hadd_eq, monnaRev_shift p hp (r + m) _ (p - 1) hlt (by omega),
      monnaRev_top_run p hp r m z hz]
    have hpr_pos : 1 ≤ p ^ r := Nat.one_le_pow r p (by omega)
    have hmul1 : (p ^ r - 1) * p + (p - 1) = p ^ (r + 1) - 1 := by
      have h1 : p ^ (r + 1) = p ^ r * p := pow_succ p r
      rw [Nat.sub_mul, one_mul, h1]
      have h2 : p ≤ p ^ r * p := Nat.le_mul_of_pos_left p hpr_pos
      omega
    have hmul2 : p ^ r * monnaRev p m z * p = p ^ (r + 1) * monnaRev p m z := by
      rw [pow_succ]; ring
    rw [Nat.add_mul, hmul2]
    omega

/-- Exact Monna reversal of a `0`-padded number `z < p^m` inside `r + m` digits. -/
theorem monnaRev_zero_top (p : ℕ) (hp : 2 ≤ p) :
    ∀ r m z : ℕ, z < p ^ m →
      monnaRev p (r + m) z = p ^ r * monnaRev p m z
  | 0, m, z, _ => by simp only [zero_add, pow_zero, one_mul]
  | r + 1, m, z, hz => by
    have hlt : z < p ^ (r + m) :=
      lt_of_lt_of_le hz (Nat.pow_le_pow_right (by omega) (by omega))
    have hadd_eq : r + 1 + m = (r + m) + 1 := by omega
    have hz0 : z = 0 * p ^ (r + m) + z := by simp only [zero_mul, zero_add]
    rw [hadd_eq]
    conv_lhs => rw [hz0]
    rw [monnaRev_shift p hp (r + m) z 0 hlt (by omega), add_zero,
      monnaRev_zero_top p hp r m z hz, pow_succ]
    ring

/-- Monna reversal fixes the maximal element `p^k - 1`. -/
theorem monnaRev_max (p : ℕ) (hp : 2 ≤ p) (k : ℕ) :
    monnaRev p k (p ^ k - 1) = p ^ k - 1 := by
  have h := monnaRev_top_run p hp k 0 0 (by simp only [pow_zero]; omega)
  simpa only [add_zero, pow_zero, monnaRev, mul_zero] using h

/-- Monna-conjugated `p`-adic odometer `A(y) = ρ_{p,k}((ρ_{p,k}(y) + 1) mod p^k)`. -/
def monnaOpA (p k y : ℕ) : ℕ := monnaRev p k ((monnaRev p k y + 1) % p ^ k)

/-- Circular real translation `B(y) = (y + 1) mod p^k`. -/
def monnaOpB (p k y : ℕ) : ℕ := (y + 1) % p ^ k

/-- Inverse odometer `A⁻¹(y) = ρ_{p,k}((ρ_{p,k}(y) + p^k - 1) mod p^k)`. -/
def monnaOpAInv (p k y : ℕ) : ℕ := monnaRev p k ((monnaRev p k y + p ^ k - 1) % p ^ k)

/-- Inverse circular translation `B⁻¹(y) = (y + p^k - 1) mod p^k`. -/
def monnaOpBInv (p k y : ℕ) : ℕ := (y + p ^ k - 1) % p ^ k

/-- Multiplicative commutator `C_{p,k} = A ∘ B ∘ A⁻¹ ∘ B⁻¹` on `{0, ..., p^k - 1}`. -/
def monnaComm (p k y : ℕ) : ℕ :=
  monnaOpA p k (monnaOpB p k (monnaOpAInv p k (monnaOpBInv p k y)))

/-- Exact bijective inverse identities for `A` and `B` on `{0, ..., p^k - 1}`. -/
theorem monnaOp_inverses (p k y : ℕ) (hp : 2 ≤ p) (hy : y < p ^ k) :
    monnaOpA p k (monnaOpAInv p k y) = y ∧
    monnaOpAInv p k (monnaOpA p k y) = y ∧
    monnaOpB p k (monnaOpBInv p k y) = y ∧
    monnaOpBInv p k (monnaOpB p k y) = y := by
  have hpk : 0 < p ^ k := Nat.pos_of_ne_zero (pow_ne_zero k (by omega))
  have hmod_inv : ∀ u : ℕ, u < p ^ k →
      ((u + p ^ k - 1) % p ^ k + 1) % p ^ k = u ∧
      ((u + 1) % p ^ k + p ^ k - 1) % p ^ k = u := by
    intro u hu
    constructor
    · by_cases hu0 : u = 0
      · subst hu0
        have hlt : p ^ k - 1 < p ^ k := by omega
        rw [zero_add, Nat.mod_eq_of_lt hlt, Nat.sub_add_cancel hpk, Nat.mod_self]
      · have heq : u + p ^ k - 1 = (u - 1) + p ^ k := by omega
        rw [heq, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega : u - 1 < p ^ k),
          Nat.sub_add_cancel (by omega : 1 ≤ u), Nat.mod_eq_of_lt hu]
    · by_cases hum : u + 1 = p ^ k
      · rw [hum, Nat.mod_self, zero_add, Nat.mod_eq_of_lt (by omega : p ^ k - 1 < p ^ k)]
        omega
      · have hlt : u + 1 < p ^ k := by omega
        rw [Nat.mod_eq_of_lt hlt]
        have heq : u + 1 + p ^ k - 1 = u + p ^ k := by omega
        rw [heq, Nat.add_mod_right, Nat.mod_eq_of_lt hu]
  have hr : monnaRev p k y < p ^ k := monnaRev_lt p hp k y
  refine ⟨?_, ?_, (hmod_inv y hy).1, (hmod_inv y hy).2⟩
  · simp only [monnaOpA, monnaOpAInv]
    rw [monnaRev_invol p hp k _ (Nat.mod_lt _ hpk), (hmod_inv _ hr).1,
      monnaRev_invol p hp k y hy]
  · simp only [monnaOpA, monnaOpAInv]
    rw [monnaRev_invol p hp k _ (Nat.mod_lt _ hpk), (hmod_inv _ hr).2,
      monnaRev_invol p hp k y hy]

/-- Base level `k = 1`: `A_{p,1} = B_{p,1}`, so `[A_{p,1}, B_{p,1}] = 0`. -/
theorem monna_k1_commute (p y : ℕ) (hp : 2 ≤ p) (hy : y < p) :
    monnaOpA p 1 y = monnaOpB p 1 y ∧
    monnaOpA p 1 (monnaOpB p 1 y) = monnaOpB p 1 (monnaOpA p 1 y) := by
  have heq : ∀ u < p, monnaOpA p 1 u = monnaOpB p 1 u := by
    intro u hu
    simp only [monnaOpA, monnaOpB, monnaRev, pow_zero, pow_one, mul_one, add_zero,
      Nat.mod_eq_of_lt hu, Nat.mod_mod]
  have hlt : monnaOpB p 1 y < p := by
    simp only [monnaOpB, pow_one]; exact Nat.mod_lt _ (by omega)
  exact ⟨heq y hy, by rw [heq _ hlt, heq y hy]⟩

/-- Exact closed-form action of the odometer `A_{p,k}` on every non-maximal carry interval
    `[p^k - p^{k-r}, p^k - p^{k-1-r})` (`0 ≤ r < k`), and at `p^k - 1`. -/
theorem monnaOpA_closed_form (p k : ℕ) (hp : 2 ≤ p) :
    monnaOpA p k (p ^ k - 1) = 0 ∧
    ∀ r y : ℕ, r < k → p ^ k - p ^ (k - r) ≤ y → y < p ^ k - p ^ (k - 1 - r) →
      monnaOpA p k y = y - (p ^ k - p ^ (k - r)) + p ^ (k - 1 - r) := by
  constructor
  · simp only [monnaOpA]
    rw [monnaRev_max p hp k, Nat.sub_add_cancel (Nat.one_le_pow k p (by omega)), Nat.mod_self]
    induction k with
    | zero => rfl
    | succ k ih => simp only [monnaRev, Nat.zero_mod, zero_mul, Nat.zero_div, zero_add, ih]
  · intro r y hr hlo hhi
    set m : ℕ := k - r with hm_def
    have hm1 : 1 ≤ m := by omega
    have hrm : r + m = k := by omega
    have hm_sub : m - 1 = k - 1 - r := by omega
    set z : ℕ := y - (p ^ k - p ^ m) with hz_def
    have hpm_le : p ^ m ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
    have hpm1_le : p ^ (m - 1) ≤ p ^ m := Nat.pow_le_pow_right (by omega) (by omega)
    have hy_eq : y = p ^ (r + m) - p ^ m + z := by rw [hrm]; omega
    have hz_lt_m1 : z < p ^ m - p ^ (m - 1) := by rw [hm_sub]; omega
    have hz_lt : z < p ^ m := by omega
    have hpm_eq : p ^ m = p * p ^ (m - 1) := by
      conv_lhs => rw [← Nat.sub_add_cancel hm1, pow_succ']
    set d : ℕ := z / p ^ (m - 1) with hd_def
    set z' : ℕ := z % p ^ (m - 1) with hz'_def
    have hpm1_pos : 0 < p ^ (m - 1) := Nat.pos_of_ne_zero (pow_ne_zero _ (by omega))
    have hz'_lt : z' < p ^ (m - 1) := Nat.mod_lt z hpm1_pos
    have hz_decomp : z = d * p ^ (m - 1) + z' := by
      have hdm := Nat.div_add_mod z (p ^ (m - 1))
      rw [mul_comm] at hdm
      exact hdm.symm
    have hd_lt : d + 1 < p := by
      have hsub_eq : p ^ m - p ^ (m - 1) = (p - 1) * p ^ (m - 1) := by
        rw [hpm_eq, Nat.sub_mul, one_mul]
      have hz_bound : z < (p - 1) * p ^ (m - 1) := hsub_eq ▸ hz_lt_m1
      have hd_lt_pm1 : d < p - 1 := by
        rw [hd_def, Nat.div_lt_iff_lt_mul hpm1_pos]
        exact hz_bound
      omega
    have hrev_y : monnaRev p k y = (p ^ r - 1) + p ^ r * (monnaRev p (m - 1) z' * p + d) := by
      rw [← hrm, hy_eq, monnaRev_top_run p hp r m z hz_lt]
      congr 2
      conv_lhs => rw [← Nat.sub_add_cancel hm1, hz_decomp]
      exact monnaRev_shift p hp (m - 1) z' d hz'_lt (by omega)
    have hzp_lt : z + p ^ (m - 1) < p ^ m := by omega
    have hzp_decomp : z + p ^ (m - 1) = (d + 1) * p ^ (m - 1) + z' := by
      rw [hz_decomp]; ring
    have hrev_next :
        monnaRev p k (z + p ^ (m - 1)) =
          p ^ r * (monnaRev p (m - 1) z' * p + (d + 1)) := by
      rw [← hrm, monnaRev_zero_top p hp r m (z + p ^ (m - 1)) hzp_lt]
      congr 1
      have hshift_next :
          monnaRev p (m - 1 + 1) ((d + 1) * p ^ (m - 1) + z') =
            monnaRev p (m - 1) z' * p + (d + 1) :=
        monnaRev_shift p hp (m - 1) z' (d + 1) hz'_lt hd_lt
      rw [Nat.sub_add_cancel hm1, ← hzp_decomp] at hshift_next
      exact hshift_next
    have hsucc_eq : monnaRev p k y + 1 = monnaRev p k (z + p ^ (m - 1)) := by
      rw [hrev_y, hrev_next]
      have hpr_pos : 1 ≤ p ^ r := Nat.one_le_pow r p (by omega)
      have h1 : (p ^ r - 1) + 1 = p ^ r := Nat.sub_add_cancel hpr_pos
      have h2 : p ^ r * (monnaRev p (m - 1) z' * p + (d + 1)) =
          p ^ r + p ^ r * (monnaRev p (m - 1) z' * p + d) := by ring
      omega
    have hzp_lt_k : z + p ^ (m - 1) < p ^ k := lt_of_lt_of_le hzp_lt hpm_le
    simp only [monnaOpA]
    rw [hsucc_eq, Nat.mod_eq_of_lt (monnaRev_lt p hp k _),
      monnaRev_invol p hp k (z + p ^ (m - 1)) hzp_lt_k, hm_sub]

/-- The exact `k + 1` carry-cascade boundary points `ℬ_{p,k}` (`r = 0..k`). -/
def carryBoundary (p k : ℕ) (r : Fin (k + 1)) : ℕ :=
  if r.val < k then p ^ k - p ^ (k - 1 - r.val) - 1 else p ^ k - 1

/-- The exact `k + 1` carry-cascade skeleton points `𝒮_{p,k} = (0, p^{k-1}, ..., p, 1)`. -/
def carrySkeleton (p k : ℕ) (r : Fin (k + 1)) : ℕ :=
  if r.val = 0 then 0 else p ^ (k - r.val)

/-- Strict monotonicity & injectivity of the `k + 1` boundary points `ℬ_{p,k}`. -/
theorem carryBoundary_strictMono (p k : ℕ) (hp : 2 ≤ p) :
    StrictMono (carryBoundary p k) := by
  intro r1 r2 hlt
  have h1 := r1.isLt
  have h2 := r2.isLt
  have hltv : r1.val < r2.val := hlt
  simp only [carryBoundary]
  split_ifs with hr1 hr2
  · have hpow_lt : p ^ (k - 1 - r2.val) < p ^ (k - 1 - r1.val) :=
      Nat.pow_lt_pow_right (by omega) (by omega)
    have hlt1 : p ^ (k - 1 - r1.val) < p ^ k := Nat.pow_lt_pow_right (by omega) (by omega)
    have hlt2 : p ^ (k - 1 - r2.val) < p ^ k := Nat.pow_lt_pow_right (by omega) (by omega)
    have hpos1 : 1 ≤ p ^ (k - 1 - r1.val) := Nat.one_le_pow _ p (by omega)
    have hpos2 : 1 ≤ p ^ (k - 1 - r2.val) := Nat.one_le_pow _ p (by omega)
    omega
  · have hlt1 : p ^ (k - 1 - r1.val) < p ^ k := Nat.pow_lt_pow_right (by omega) (by omega)
    have hpos1 : 1 ≤ p ^ (k - 1 - r1.val) := Nat.one_le_pow _ p (by omega)
    have hpk : 1 ≤ p ^ k := Nat.one_le_pow k p (by omega)
    omega
  · omega
  · omega

/-- Injectivity of the `k + 1` carry-cascade skeleton points `𝒮_{p,k}` (`∀ p ≥ 2`). -/
theorem carrySkeleton_injective (p k : ℕ) (hp : 2 ≤ p) :
    Function.Injective (carrySkeleton p k) := by
  intro r1 r2 heq
  have h1 := r1.isLt
  have h2 := r2.isLt
  simp only [carrySkeleton] at heq
  split_ifs at heq with hr1 hr2
  · ext; omega
  · have hpos : 0 < p ^ (k - r2.val) := Nat.pos_of_ne_zero (pow_ne_zero _ (by omega))
    omega
  · have hpos : 0 < p ^ (k - r1.val) := Nat.pos_of_ne_zero (pow_ne_zero _ (by omega))
    omega
  · have hexp : k - r1.val = k - r2.val := Nat.pow_right_injective (by omega : 2 ≤ p) heq
    ext; omega

/-- Exact evaluation of `B(A(y_r)) = v_r` and `A(B(y_r)) = v_{(r+2) mod (k+1)}` on all `k + 1`
    carry-cascade boundaries `y_r ∈ ℬ_{p,k}` (for ALL `p ≥ 2, k ≥ 2`)! -/
theorem monna_boundary_eval (p k : ℕ) (hp : 2 ≤ p) (hk : 2 ≤ k) (r : Fin (k + 1)) :
    monnaOpB p k (monnaOpA p k (carryBoundary p k r)) = carrySkeleton p k r ∧
    monnaOpA p k (monnaOpB p k (carryBoundary p k r)) =
      carrySkeleton p k ⟨(r.val + 2) % (k + 1), Nat.mod_lt _ (Nat.succ_pos k)⟩ := by
  have hclosed := monnaOpA_closed_form p k hp
  have hrlt := r.isLt
  have hpk_pos : 1 ≤ p ^ k := Nat.one_le_pow k p (by omega)
  by_cases hrk : r.val < k
  · have hy_eq : carryBoundary p k r = p ^ k - p ^ (k - 1 - r.val) - 1 := by
      simp only [carryBoundary, hrk, ↓reduceIte]
    have hpow_lt : p ^ (k - 1 - r.val) < p ^ (k - r.val) :=
      Nat.pow_lt_pow_right (by omega) (by omega)
    have hpow_le : p ^ (k - r.val) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
    have hpow1_pos : 1 ≤ p ^ (k - 1 - r.val) := Nat.one_le_pow _ p (by omega)
    have hAy : monnaOpA p k (carryBoundary p k r) = p ^ (k - r.val) - 1 := by
      rw [hy_eq, hclosed.2 r.val _ hrk (by omega) (by omega)]
      omega
    have hBA : monnaOpB p k (monnaOpA p k (carryBoundary p k r)) = carrySkeleton p k r := by
      rw [hAy]
      simp only [monnaOpB, carrySkeleton]
      by_cases hr0 : r.val = 0
      · simp only [hr0, Nat.sub_zero, ↓reduceIte, Nat.sub_add_cancel hpk_pos, Nat.mod_self]
      · simp only [hr0, ↓reduceIte]
        have hlt_k : p ^ (k - r.val) < p ^ k := Nat.pow_lt_pow_right (by omega) (by omega)
        have hpos_r : 1 ≤ p ^ (k - r.val) := Nat.one_le_pow _ p (by omega)
        rw [Nat.sub_add_cancel hpos_r, Nat.mod_eq_of_lt hlt_k]
    have hBy : monnaOpB p k (carryBoundary p k r) = p ^ k - p ^ (k - 1 - r.val) := by
      rw [hy_eq]
      simp only [monnaOpB]
      have hlt_k : p ^ k - p ^ (k - 1 - r.val) < p ^ k := by omega
      have hsub_add : p ^ k - p ^ (k - 1 - r.val) - 1 + 1 = p ^ k - p ^ (k - 1 - r.val) := by omega
      rw [hsub_add, Nat.mod_eq_of_lt hlt_k]
    refine ⟨hBA, ?_⟩
    rw [hBy]
    by_cases hlast : r.val + 1 < k
    · have hpow_next : p ^ (k - 1 - (r.val + 1)) < p ^ (k - (r.val + 1)) :=
        Nat.pow_lt_pow_right (by omega) (by omega)
      have hle_next : p ^ (k - (r.val + 1)) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
      have hEq1 : k - (r.val + 1) = k - 1 - r.val := by omega
      have hAB := hclosed.2 (r.val + 1) (p ^ k - p ^ (k - 1 - r.val)) hlast (by rw [hEq1])
        (by rw [hEq1] at hpow_next; omega)
      rw [hAB, hEq1, Nat.sub_self, zero_add]
      have hmod : (r.val + 2) % (k + 1) = r.val + 2 := Nat.mod_eq_of_lt (by omega)
      simp only [carrySkeleton, hmod]
      have hne0 : r.val + 2 ≠ 0 := by omega
      simp only [hne0, ↓reduceIte]
      congr 1; omega
    · have hr_eq : r.val = k - 1 := by omega
      have hzero : k - 1 - r.val = 0 := by omega
      rw [hzero, pow_zero, hclosed.1]
      have hmod : (r.val + 2) % (k + 1) = 0 := by
        rw [hr_eq, show k - 1 + 2 = k + 1 by omega, Nat.mod_self]
      simp only [carrySkeleton, hmod, ↓reduceIte]
  · have hr_eq : r.val = k := by omega
    have hy_eq : carryBoundary p k r = p ^ k - 1 := by
      simp only [carryBoundary, hrk, ↓reduceIte]
    have hBA : monnaOpB p k (monnaOpA p k (carryBoundary p k r)) = carrySkeleton p k r := by
      rw [hy_eq, hclosed.1]
      simp only [monnaOpB, carrySkeleton, zero_add, hr_eq]
      have hk0 : k ≠ 0 := by omega
      have h1lt : 1 < p ^ k := one_lt_pow₀ (by omega : 1 < p) hk0
      simp only [hk0, ↓reduceIte, Nat.sub_self, pow_zero, Nat.mod_eq_of_lt h1lt]
    have hBy : monnaOpB p k (carryBoundary p k r) = 0 := by
      rw [hy_eq]
      simp only [monnaOpB, Nat.sub_add_cancel hpk_pos, Nat.mod_self]
    refine ⟨hBA, ?_⟩
    rw [hBy]
    have h0_lt : 0 < p ^ k - p ^ (k - 1 - 0) := by
      have hlt_k : p ^ (k - 1) < p ^ k := Nat.pow_lt_pow_right (by omega) (by omega)
      simp only [Nat.sub_zero]; omega
    have hAB := hclosed.2 0 0 (by omega) (by simp only [Nat.sub_zero, Nat.sub_self, le_refl]) h0_lt
    rw [hAB]
    simp only [Nat.sub_zero, Nat.sub_self, zero_add]
    have hmod : (r.val + 2) % (k + 1) = 1 := by
      rw [hr_eq, show k + 2 = (k + 1) + 1 by omega, Nat.add_mod_left,
        Nat.mod_eq_of_lt (by omega : 1 < k + 1)]
    simp only [carrySkeleton, hmod]
    norm_num

private lemma exists_carry_interval (p k y : ℕ) (hp : 2 ≤ p) (hy : y < p ^ k - 1) :
    ∃ r : ℕ, r < k ∧ p ^ k - p ^ (k - r) ≤ y ∧ y < p ^ k - p ^ (k - 1 - r) := by
  induction k generalizing y with
  | zero => simp only [pow_zero] at hy; omega
  | succ k ih =>
    have hpk1 : p ^ (k + 1) = p * p ^ k := pow_succ' p k
    have hle : p ^ k ≤ p ^ (k + 1) := Nat.pow_le_pow_right (by omega) (by omega)
    by_cases h0 : y < p ^ (k + 1) - p ^ k
    · refine ⟨0, by omega, ?_, ?_⟩
      · simp only [Nat.sub_zero, Nat.sub_self, zero_le]
      · simpa only [Nat.add_sub_cancel, Nat.sub_zero] using h0
    · have hy' : y - (p ^ (k + 1) - p ^ k) < p ^ k - 1 := by omega
      rcases ih (y - (p ^ (k + 1) - p ^ k)) hy' with ⟨r, hr, hlo', hhi'⟩
      refine ⟨r + 1, by omega, ?_, ?_⟩
      · have heq : k + 1 - (r + 1) = k - r := by omega
        have hle_r : p ^ (k - r) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
        rw [heq]; omega
      · have heq : k + 1 - 1 - (r + 1) = k - 1 - r := by omega
        have hle_r : p ^ (k - 1 - r) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
        rw [heq]; omega

/-- FLAGSHIP Exact `p`-Independent Carry-Cascade Support Law:
    for ALL `p ≥ 2, k ≥ 2` and EVERY `y < p^k`, `A(B(y)) ≠ B(A(y))` IF AND ONLY IF
    `y` is one of the exact `k + 1` carry-cascade boundary points `ℬ_{p,k}`! -/
theorem monna_commutator_exact_support (p k y : ℕ) (hp : 2 ≤ p) (hk : 2 ≤ k) (hy : y < p ^ k) :
    monnaOpA p k (monnaOpB p k y) ≠ monnaOpB p k (monnaOpA p k y) ↔
      ∃ r : Fin (k + 1), y = carryBoundary p k r := by
  constructor
  · intro hne
    by_contra hnot
    apply hne
    have hylt : y < p ^ k - 1 := by
      by_contra hge
      have hy_eq : y = p ^ k - 1 := by omega
      exact hnot ⟨⟨k, Nat.lt_succ_self k⟩, by simp only [carryBoundary, lt_self_iff_false,
        ↓reduceIte, hy_eq]⟩
    rcases exists_carry_interval p k y hp hylt with ⟨r, hr, hlo, hhi⟩
    have hnot_end : y ≠ p ^ k - p ^ (k - 1 - r) - 1 := by
      intro heq
      exact hnot ⟨⟨r, by omega⟩, by simp only [carryBoundary, hr, ↓reduceIte, heq]⟩
    have hhi1 : y + 1 < p ^ k - p ^ (k - 1 - r) := by omega
    have hclosed := (monnaOpA_closed_form p k hp).2
    have hBy : monnaOpB p k y = y + 1 := by
      simp only [monnaOpB, Nat.mod_eq_of_lt (by omega : y + 1 < p ^ k)]
    have hAy : monnaOpA p k y = y - (p ^ k - p ^ (k - r)) + p ^ (k - 1 - r) :=
      hclosed r y hr hlo hhi
    have hABy : monnaOpA p k (monnaOpB p k y) =
        (y + 1) - (p ^ k - p ^ (k - r)) + p ^ (k - 1 - r) := by
      rw [hBy]
      exact hclosed r (y + 1) hr (by omega) hhi1
    have hpow_le : p ^ (k - r) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
    have hAy_lt : monnaOpA p k y + 1 < p ^ k := by
      rw [hAy]; omega
    have hBAy : monnaOpB p k (monnaOpA p k y) = monnaOpA p k y + 1 := by
      simp only [monnaOpB, Nat.mod_eq_of_lt hAy_lt]
    rw [hABy, hBAy, hAy]
    omega
  · rintro ⟨r, rfl⟩
    rw [(monna_boundary_eval p k hp hk r).1, (monna_boundary_eval p k hp hk r).2]
    intro heq
    have hfin := carrySkeleton_injective p k hp heq
    have hval := congrArg Fin.val hfin
    dsimp only at hval
    have hrlt := r.isLt
    have hne_mod : (r.val + 2) % (k + 1) ≠ r.val := by
      have hk3 : 3 ≤ k + 1 := by omega
      by_cases hlt : r.val + 2 < k + 1
      · rw [Nat.mod_eq_of_lt hlt]; omega
      · have heq2 : r.val + 2 = (r.val + 2 - (k + 1)) + (k + 1) := by omega
        rw [heq2, Nat.add_mod_right, Nat.mod_eq_of_lt (by omega : r.val + 2 - (k + 1) < k + 1)]
        omega
    exact hne_mod hval

/-- FLAGSHIP Exact `p`-Independent Skeleton Cycle Law: on the `(k + 1)`-element carry skeleton
    `𝒮_{p,k} = {0, p^{k-1}, ..., p, 1}`, the multiplicative commutator `C_{p,k} = A B A⁻¹ B⁻¹`
    acts literally as `r ↦ (r + 2) mod (k + 1)`, and fixes EVERY point outside `𝒮_{p,k}`! -/
theorem monna_commutator_skeleton_cycle (p k : ℕ) (hp : 2 ≤ p) (hk : 2 ≤ k) :
    (∀ r : Fin (k + 1),
      monnaComm p k (carrySkeleton p k r) =
        carrySkeleton p k ⟨(r.val + 2) % (k + 1), Nat.mod_lt _ (Nat.succ_pos k)⟩) ∧
    (∀ y : ℕ, y < p ^ k → (∀ r : Fin (k + 1), y ≠ carrySkeleton p k r) →
      monnaComm p k y = y) := by
  have hpk : 0 < p ^ k := Nat.pos_of_ne_zero (pow_ne_zero k (by omega))
  constructor
  · intro r
    have hby_lt : carryBoundary p k r < p ^ k := by
      have h1 := r.isLt
      simp only [carryBoundary]
      split_ifs with h
      · have hpos : 1 ≤ p ^ (k - 1 - r.val) := Nat.one_le_pow _ p (by omega)
        have hle : p ^ (k - 1 - r.val) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
        omega
      · omega
    have hA_lt : monnaOpA p k (carryBoundary p k r) < p ^ k := monnaRev_lt p hp k _
    have hev := monna_boundary_eval p k hp hk r
    simp only [monnaComm]
    rw [← hev.1, (monnaOp_inverses p k _ hp hA_lt).2.2.2,
      (monnaOp_inverses p k _ hp hby_lt).2.1, hev.2]
  · intro y hy hout
    set x : ℕ := monnaOpAInv p k (monnaOpBInv p k y) with hx_def
    have hBinv_lt : monnaOpBInv p k y < p ^ k := Nat.mod_lt _ hpk
    have hx_lt : x < p ^ k := monnaRev_lt p hp k _
    have hBAx : monnaOpB p k (monnaOpA p k x) = y := by
      rw [hx_def, (monnaOp_inverses p k _ hp hBinv_lt).1, (monnaOp_inverses p k y hp hy).2.2.1]
    have hnot_bd : ¬ (∃ r : Fin (k + 1), x = carryBoundary p k r) := by
      rintro ⟨r, hxr⟩
      have hy_eq : y = carrySkeleton p k r := by
        rw [← hBAx, hxr, (monna_boundary_eval p k hp hk r).1]
      exact hout r hy_eq
    have hcomm_x : monnaOpA p k (monnaOpB p k x) = monnaOpB p k (monnaOpA p k x) := by
      by_contra hne
      exact hnot_bd ((monna_commutator_exact_support p k x hp hk hx_lt).mp hne)
    simpa only [monnaComm, ← hx_def, hBAx] using hcomm_x

/-- FLAGSHIP Exact `p`-Independent Squared Hilbert–Schmidt Norm Law:
    for ALL `p ≥ 2` and ALL `k ≥ 2`, `‖[A_{p,k}, B_{p,k}]‖_HS^2 = 2(k + 1)` — completely
    independent of the prime/base `p`! -/
theorem monna_HS_norm_sq_p_independent (p k : ℕ) (hp : 2 ≤ p) (hk : 2 ≤ k) :
    (∑ y : Fin (p ^ k),
      if monnaOpA p k (monnaOpB p k y.val) = monnaOpB p k (monnaOpA p k y.val)
      then (0 : ℕ) else 2) = 2 * (k + 1) := by
  let S : Finset (Fin (p ^ k)) :=
    Finset.univ.filter
      (fun y ↦ monnaOpA p k (monnaOpB p k y.val) ≠ monnaOpB p k (monnaOpA p k y.val))
  have hsum :
      (∑ y : Fin (p ^ k),
        if monnaOpA p k (monnaOpB p k y.val) = monnaOpB p k (monnaOpA p k y.val)
        then (0 : ℕ) else 2) = 2 * S.card := by
    have hrew : ∀ y : Fin (p ^ k),
        (if monnaOpA p k (monnaOpB p k y.val) = monnaOpB p k (monnaOpA p k y.val)
         then (0 : ℕ) else 2) =
        (if y ∈ S then 2 else 0) := by
      intro y
      by_cases h : monnaOpA p k (monnaOpB p k y.val) = monnaOpB p k (monnaOpA p k y.val)
      · have hnot : y ∉ S := by
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, not_not]
          exact h
        simp only [h, hnot, ↓reduceIte]
      · have hmem : y ∈ S := by
          simp only [S, Finset.mem_filter, Finset.mem_univ, true_and]
          exact h
        simp only [h, hmem, ↓reduceIte]
    simp only [hrew, Finset.sum_ite_mem, Finset.univ_inter, Finset.sum_const, smul_eq_mul]
    ring
  rw [hsum]
  congr 1
  have hbd_lt : ∀ r : Fin (k + 1), carryBoundary p k r < p ^ k := by
    intro r
    have h1 := r.isLt
    simp only [carryBoundary]
    split_ifs with h
    · have hpos : 1 ≤ p ^ (k - 1 - r.val) := Nat.one_le_pow _ p (by omega)
      have hle : p ^ (k - 1 - r.val) ≤ p ^ k := Nat.pow_le_pow_right (by omega) (by omega)
      omega
    · have hpk : 1 ≤ p ^ k := Nat.one_le_pow k p (by omega)
      omega
  let f : Fin (k + 1) → Fin (p ^ k) := fun r ↦ ⟨carryBoundary p k r, hbd_lt r⟩
  have hfinj : Function.Injective f := by
    intro r1 r2 heq
    exact (carryBoundary_strictMono p k hp).injective (congrArg Fin.val heq)
  have hSeq : S = Finset.univ.image f := by
    ext y
    simp only [S, Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_image, f]
    rw [monna_commutator_exact_support p k y.val hp hk y.isLt]
    constructor
    · rintro ⟨r, hr⟩; exact ⟨r, Fin.ext hr.symm⟩
    · rintro ⟨r, hr⟩; exact ⟨r, (congrArg Fin.val hr).symm⟩
  rw [hSeq, Finset.card_image_of_injective _ hfinj, Finset.card_univ, Fintype.card_fin]

/-- Exact Cycle-Structure Parity Dichotomy for `r ↦ (r + 2) mod (k + 1)`:
    even `k` yields ONE `(k + 1)`-cycle (`gcd(2, k + 1) = 1`), whereas odd `k = 2m + 1`
    splits into TWO `(k + 1)/2`-cycles preserving parity! -/
theorem monna_skeleton_cycle_parity_split (m : ℕ) :
    (Nat.Coprime 2 (2 * m + 1) ∧ ∀ t : ℕ, (2 * t) % (2 * m + 1) = 0 ↔ (2 * m + 1) ∣ t) ∧
    (∀ r : ℕ, ((r + 2) % (2 * m + 2)) % 2 = r % 2) ∧
    ((2 * (m + 1)) % (2 * m + 2) = 0) := by
  have hcop : Nat.Coprime 2 (2 * m + 1) := by
    rw [Nat.coprime_two_left]
    exact ⟨m, by ring⟩
  refine ⟨⟨hcop, fun t ↦ ?_⟩, fun r ↦ ?_, ?_⟩
  · rw [Nat.dvd_iff_mod_eq_zero.symm]
    exact ⟨fun h ↦ hcop.symm.dvd_of_dvd_mul_left h, fun h ↦ dvd_mul_of_dvd_right h 2⟩
  · have h2 : 2 ∣ 2 * m + 2 := ⟨m + 1, by ring⟩
    rw [Nat.mod_mod_of_dvd _ h2]
    omega
  · rw [show 2 * (m + 1) = 2 * m + 2 by ring, Nat.mod_self]

end MonnaCarryDefectCommutator

/-! ### III.3 Three Hybrid Unitary Product-Balance Laws & Zero-Ramification Unimodular Vacuum -/

section HybridBalancesAndUnimodularVacuum

/-- Hybrid A (Base-`3/2`): exact 3-place Haar balance `|3/2|_∞ · |3/2|_2 · |3/2|_3 = 1`. -/
theorem base32_tri_channel_balance : (3 / 2 : ℚ) * 2 * (1 / 3) = 1 := by
  norm_num

/-- Hybrid A Signed Resolution-Trade Operator `D = E_{m,n} - E_{m+1,n-1}` over ANY `Ring A`:
    decomposes as `P_+ - P_-` of orthogonal projections and obeys `D^3 = D`
    (exact spectrum `⊆ {-1, 0, +1}`)! -/
theorem base32_signed_resolution_trade {A : Type*} [Ring A] (E1 E2 E0 : A)
    (h1 : E1 * E1 = E1) (h2 : E2 * E2 = E2) (h0 : E0 * E0 = E0)
    (h12 : E1 * E2 = E0) (h21 : E2 * E1 = E0)
    (h10 : E1 * E0 = E0) (h01 : E0 * E1 = E0)
    (h20 : E2 * E0 = E0) (h02 : E0 * E2 = E0) :
    let D := E1 - E2
    let Pp := E1 - E0
    let Pm := E2 - E0
    D = Pp - Pm ∧
    Pp * Pp = Pp ∧ Pm * Pm = Pm ∧ Pp * Pm = 0 ∧ Pm * Pp = 0 ∧
    D * Pp = Pp ∧ D * Pm = -Pm ∧
    D ^ 3 = D := by
  dsimp only
  have hsub : E1 - E2 = (E1 - E0) - (E2 - E0) := by abel
  have hPp : (E1 - E0) * (E1 - E0) = E1 - E0 := by
    rw [mul_sub, sub_mul, sub_mul, h1, h10, h01, h0]; abel
  have hPm : (E2 - E0) * (E2 - E0) = E2 - E0 := by
    rw [mul_sub, sub_mul, sub_mul, h2, h20, h02, h0]; abel
  have hPpPm : (E1 - E0) * (E2 - E0) = 0 := by
    rw [mul_sub, sub_mul, sub_mul, h12, h10, h02, h0]; abel
  have hPmPp : (E2 - E0) * (E1 - E0) = 0 := by
    rw [mul_sub, sub_mul, sub_mul, h21, h20, h01, h0]; abel
  have hDPp : (E1 - E2) * (E1 - E0) = E1 - E0 := by
    rw [hsub, sub_mul, hPp, hPmPp, sub_zero]
  have hDPm : (E1 - E2) * (E2 - E0) = -(E2 - E0) := by
    rw [hsub, sub_mul, hPpPm, hPm, zero_sub]
  have hD2 : (E1 - E2) * (E1 - E2) = (E1 - E0) + (E2 - E0) := by
    calc (E1 - E2) * (E1 - E2)
        = (E1 - E2) * ((E1 - E0) - (E2 - E0)) := by rw [hsub]
      _ = (E1 - E2) * (E1 - E0) - (E1 - E2) * (E2 - E0) := mul_sub _ _ _
      _ = (E1 - E0) - -(E2 - E0) := by rw [hDPp, hDPm]
      _ = (E1 - E0) + (E2 - E0) := sub_neg_eq_add _ _
  have hD3 : (E1 - E2) ^ 3 = E1 - E2 := by
    calc (E1 - E2) ^ 3 = (E1 - E2) * ((E1 - E2) * (E1 - E2)) := by
          rw [pow_succ, pow_succ, pow_one, mul_assoc]
      _ = (E1 - E2) * ((E1 - E0) + (E2 - E0)) := by rw [hD2]
      _ = (E1 - E2) * (E1 - E0) + (E1 - E2) * (E2 - E0) := mul_add _ _ _
      _ = (E1 - E0) + -(E2 - E0) := by rw [hDPp, hDPm]
      _ = E1 - E2 := by abel
  exact ⟨hsub, hPp, hPm, hPpPm, hPmPp, hDPp, hDPm, hD3⟩

/-- Hybrid A periodic loop orders `3^N - 2^N` are coprime to `6` for ALL `N ≥ 1`
    (zero `(2,3)`-pruning) and evaluate to `[1, 5, 19, 65, 211, 665]` for `N = 1..6`. -/
theorem base32_periodic_loop_orders :
    (∀ N : ℕ, 1 ≤ N → Nat.Coprime (3 ^ N - 2 ^ N) 6) ∧
    ([1, 2, 3, 4, 5, 6].map (fun N ↦ 3 ^ N - 2 ^ N)) = [1, 5, 19, 65, 211, 665] := by
  constructor
  · intro N hN
    have h2 : Nat.Coprime (3 ^ N - 2 ^ N) 2 := by
      rw [Nat.coprime_two_right]
      have h3odd_all : ∀ n : ℕ, 3 ^ n % 2 = 1 := by
        intro n
        induction n with
        | zero => rfl
        | succ m ihm => rw [pow_succ, Nat.mul_mod, ihm]
      have h3odd : 3 ^ N % 2 = 1 := h3odd_all N
      have h2even : 2 ^ N % 2 = 0 := by
        obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hN
        rw [pow_succ, Nat.mul_mod]
        norm_num
      have hle : 2 ^ N ≤ 3 ^ N := Nat.pow_le_pow_left (by norm_num) N
      rw [Nat.odd_iff]
      omega
    have h3 : Nat.Coprime (3 ^ N - 2 ^ N) 3 := by
      have hle : 2 ^ N ≤ 3 ^ N := Nat.pow_le_pow_left (by norm_num) N
      have h30 : 3 ^ N % 3 = 0 := by
        obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hN
        rw [pow_succ]; omega
      have h2ne : 2 ^ N % 3 ≠ 0 := by
        intro h0
        have hd : 3 ∣ 2 ^ N := Nat.dvd_of_mod_eq_zero h0
        have hp3 : Nat.Prime 3 := by decide
        have hd2 : 3 ∣ 2 := hp3.dvd_of_dvd_pow hd
        omega
      have hnd : ¬ (3 ∣ 3 ^ N - 2 ^ N) := by
        intro hd
        have hmod : (3 ^ N - 2 ^ N) % 3 = 0 := Nat.mod_eq_zero_of_dvd hd
        omega
      exact (Nat.Prime.coprime_iff_not_dvd (by decide)).mpr hnd |>.symm
    have h6 : (6 : ℕ) = 2 * 3 := by norm_num
    rw [h6]
    exact Nat.Coprime.mul_right h2 h3
  · decide

/-- Hybrid B Pisot Unit `[NULL]` Collapse: over ANY `CommRing R`, if `φ^2 = φ + 1` then
    `φ · (φ - 1) = 1`, so `IsUnit φ` (forcing `R / (φ^k) = 0`!). -/
theorem pisot_phi_unit_collapse {R : Type*} [CommRing R] (φ : R) (hφ : φ ^ 2 = φ + 1) :
    φ * (φ - 1) = 1 ∧ IsUnit φ := by
  have hinv : φ * (φ - 1) = 1 := by linear_combination hφ
  exact ⟨hinv, isUnit_iff_exists_inv.mpr ⟨φ - 1, hinv⟩⟩

/-- Hybrid B Base-`2φ` 3-Channel Unitary Balance: `(2 φ)(2 φ⁻¹)(1/4) = 1`. -/
theorem base_2phi_three_channel_balance :
    let φ : ℝ := (1 + Real.sqrt 5) / 2
    φ ^ 2 = φ + 1 ∧ (2 * φ) * (2 * φ⁻¹) * (1 / 4 : ℝ) = 1 := by
  dsimp only
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hpos : (0 : ℝ) < (1 + Real.sqrt 5) / 2 := by
    have : (0 : ℝ) ≤ Real.sqrt 5 := Real.sqrt_nonneg 5
    linarith
  have hne : (1 + Real.sqrt 5) / 2 ≠ 0 := ne_of_gt hpos
  constructor
  · nlinarith [h5]
  · field_simp [hne]
    ring

/-- Lucas sequence `L_0 = 2, L_1 = 1, L_{n+2} = L_{n+1} + L_n`. -/
def lucasL : ℕ → ℤ
  | 0 => 2
  | 1 => 1
  | n + 2 => lucasL (n + 1) + lucasL n

/-- Hybrid B exact finite unitary periodic orders `|(-4)^N - 2^N L_N + 1|` for `N = 1..5`:
    `[5, 5, 95, 145, 1375]` (all odd, zero `2`-pruning!). -/
theorem base_2phi_periodic_orders_1_to_5 :
    ([1, 2, 3, 4, 5].map (fun N ↦ Int.natAbs ((-4 : ℤ) ^ N - 2 ^ N * lucasL N + 1))) =
      [5, 5, 95, 145, 1375] := by
  decide

/-- Hybrid C Eisenstein Lucas sequence `s_0 = 0, s_1 = 1, s_{n+2} = 5 s_{n+1} - 7 s_n`. -/
def lucasS : ℕ → ℤ
  | 0 => 0
  | 1 => 1
  | n + 2 => 5 * lucasS (n + 1) - 7 * lucasS n

/-- Exact Lucas factorization `β^N - β̄^N = (β - β̄) · s_N` in `Eisen ℤ` for ALL `N : ℕ`. -/
theorem eisen_beta_sub_betaBar_pow :
    ∀ N : ℕ, beta31 ^ N - betaBar ^ N = (beta31 - betaBar) * (lucasS N : Eisen ℤ) := by
  have hb2 : beta31 ^ 2 = 5 * beta31 - 7 := by decide
  have hc2 : betaBar ^ 2 = 5 * betaBar - 7 := by decide
  intro N
  induction N using Nat.strong_induction_on with
  | _ N ih =>
    match N with
    | 0 => simp only [pow_zero, sub_self, lucasS, Int.cast_zero, mul_zero]
    | 1 => simp only [pow_one, lucasS, Int.cast_one, mul_one]
    | n + 2 =>
      have ih1 := ih (n + 1) (by omega)
      have ih0 := ih n (by omega)
      have hstep : beta31 ^ (n + 2) - betaBar ^ (n + 2) =
          5 * (beta31 ^ (n + 1) - betaBar ^ (n + 1)) - 7 * (beta31 ^ n - betaBar ^ n) := by
        calc beta31 ^ (n + 2) - betaBar ^ (n + 2)
            = beta31 ^ n * beta31 ^ 2 - betaBar ^ n * betaBar ^ 2 := by
              rw [pow_add, pow_add]
          _ = beta31 ^ n * (5 * beta31 - 7) - betaBar ^ n * (5 * betaBar - 7) := by
              rw [hb2, hc2]
          _ = 5 * (beta31 ^ (n + 1) - betaBar ^ (n + 1)) - 7 * (beta31 ^ n - betaBar ^ n) := by
              rw [pow_succ, pow_succ]; ring
      rw [hstep, ih1, ih0, lucasS]
      push_cast
      ring

/-- Hybrid C Two-Prime Eisenstein `q`-Periodic Order Formula:
    `N(β^N - β̄^N) = 3 · s_N^2` for ALL `N : ℕ` (universal ramified-3 factor!), evaluating to
    `[3, 75, 972, 9075, 66603, 388800]` for `N = 1..6` with ZERO `7`-pruning! -/
theorem eisen_q_periodic_order_law :
    (∀ N : ℕ, Eisen.norm (beta31 ^ N - betaBar ^ N) = 3 * (lucasS N) ^ 2) ∧
    ([1, 2, 3, 4, 5, 6].map (fun N ↦ 3 * (lucasS N) ^ 2)) =
      [3, 75, 972, 9075, 66603, 388800] ∧
    (∀ N : ℕ, 1 ≤ N → ¬ ((7 : ℤ) ∣ 3 * (lucasS N) ^ 2)) := by
  have hnorm_diff : Eisen.norm (beta31 - betaBar) = 3 := by decide
  have hmod7 : ∀ N : ℕ, 1 ≤ N → (lucasS N : ZMod 7) = (5 : ZMod 7) ^ (N - 1) := by
    intro N
    induction N using Nat.strong_induction_on with
    | _ N ih =>
      intro hN
      match N with
      | 0 => omega
      | 1 => simp only [lucasS, Int.cast_one, Nat.sub_self, pow_zero]
      | 2 => simp only [lucasS]; decide
      | n + 3 =>
        have ih1 := ih (n + 2) (by omega) (by omega)
        rw [lucasS]
        simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
        have h70 : (7 : ZMod 7) = 0 := by decide
        rw [h70, zero_mul, sub_zero, ih1]
        have heq : n + 3 - 1 = (n + 2 - 1) + 1 := by omega
        rw [heq, pow_succ']
  refine ⟨fun N ↦ ?_, by decide, fun N hN hdvd ↦ ?_⟩
  · rw [eisen_beta_sub_betaBar_pow N, Eisen.norm_mul, hnorm_diff]
    simp only [Eisen.norm, Eisen.intCast_a, Eisen.intCast_b, Int.cast_id]
    ring
  · have hz : ((3 * (lucasS N) ^ 2 : ℤ) : ZMod 7) = 0 :=
      (ZMod.intCast_zmod_eq_zero_iff_dvd _ 7).mpr hdvd
    simp only [Int.cast_mul, Int.cast_ofNat, Int.cast_pow] at hz
    rw [hmod7 N hN] at hz
    have hpow : (5 : ZMod 7) ^ (N - 1) = (5 : ZMod 7) ^ ((N - 1) % 6) := by
      conv_lhs => rw [← Nat.div_add_mod (N - 1) 6]
      have h6 : (5 : ZMod 7) ^ 6 = 1 := by decide
      rw [pow_add, pow_mul, h6, one_pow, one_mul]
    rw [hpow] at hz
    have hlt : (N - 1) % 6 < 6 := Nat.mod_lt _ (by norm_num)
    generalize (N - 1) % 6 = r at hlt hz
    interval_cases r <;> revert hz <;> decide

/-- Ramified Gram determinants: `det(A_2) = 3` (ramified at `p = 3`) and `det(D_4) = 4`
    (ramified at `p = 2`). -/
theorem ramified_A2_D4_gram_dets :
    Matrix.det !![(2 : ℤ), -1; -1, 2] = 3 ∧
    Matrix.det !![(2 : ℤ), -1, 0, 0; -1, 2, -1, -1; 0, -1, 2, 0; 0, -1, 0, 2] = 4 := by
  constructor
  · rw [Matrix.det_fin_two]; decide
  · simp only [Matrix.det_succ_row_zero, Fin.sum_univ_four, Fin.sum_univ_three,
      Fin.sum_univ_two, Fin.sum_univ_one]
    decide

/-- Even unimodular `E_8` Cartan/Gram matrix (leaves-inward ordering: arms `0-1`, `2-3-4-5`, `6`
    joined at central node `7`). -/
def gramE8 : Matrix (Fin 8) (Fin 8) ℤ :=
  Matrix.of fun i j ↦
    if i = j then 2
    else match i.val, j.val with
      | 0, 1 | 1, 0 | 1, 7 | 7, 1 | 2, 3 | 3, 2 | 3, 4 | 4, 3
      | 4, 5 | 5, 4 | 5, 7 | 7, 5 | 6, 7 | 7, 6 => -1
      | _, _ => 0

/-- Exact integer-cleared lower-triangular Cholesky factor `60 · L` of `E_8`. -/
def choleskyL_E8_int : Matrix (Fin 8) (Fin 8) ℤ :=
  Matrix.of fun i j ↦
    if i = j then 60
    else match i.val, j.val with
      | 1, 0 | 3, 2 | 7, 6 => -30
      | 4, 3 | 7, 1 => -40
      | 5, 4 => -45
      | 7, 5 => -48
      | _, _ => 0

/-- Exact integer-cleared diagonal Cholesky vector `60 · D` of `E_8` (`∏ D_i = 60^8`). -/
def choleskyD_E8_int (i : Fin 8) : ℤ :=
  match i.val with
  | 0 | 2 | 6 => 120
  | 1 | 3 => 90
  | 4 => 80
  | 5 => 75
  | _ => 2

/-- Machine-checked `E_8` Even Unimodular Certificate:
    `G_{E_8}ᵀ = G_{E_8}`, all diagonal entries `= 2` (even!), and `det(G_{E_8}) = 1`
    (proved purely in `ℤ` via cleared Cholesky `216000 · G_{E_8} = L_int D_int L_intᵀ`)! -/
theorem gramE8_even_unimodular :
    gramE8ᵀ = gramE8 ∧ (∀ i : Fin 8, gramE8 i i = 2) ∧ Matrix.det gramE8 = 1 := by
  refine ⟨?_, fun i ↦ by fin_cases i <;> decide, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;> decide
  · have htriL : choleskyL_E8_int.IsLowerTriangular := by
      intro i j hij
      fin_cases i <;> fin_cases j <;>
        simp only [OrderDual.toDual_lt_toDual, Fin.lt_def] at hij <;>
        first | omega | rfl
    have hdetL : Matrix.det choleskyL_E8_int = 60 ^ 8 := by
      rw [Matrix.det_of_isLowerTriangular choleskyL_E8_int htriL, Fin.prod_univ_eight]
      decide
    have hdetD : Matrix.det (Matrix.diagonal choleskyD_E8_int) = 60 ^ 8 := by
      rw [Matrix.det_diagonal, Fin.prod_univ_eight]
      decide
    have hfact : (216000 : ℤ) • gramE8 =
        choleskyL_E8_int * Matrix.diagonal choleskyD_E8_int * choleskyL_E8_intᵀ := by
      ext i j
      fin_cases i <;> fin_cases j <;> decide
    have hdet := congrArg Matrix.det hfact
    rw [Matrix.det_smul, Fintype.card_fin, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose,
      hdetL, hdetD] at hdet
    have hmul : (216000 : ℤ) ^ 8 * Matrix.det gramE8 = (216000 : ℤ) ^ 8 * 1 := by
      rw [hdet]; norm_num
    exact mul_left_cancel₀ (by norm_num : (216000 : ℤ) ^ 8 ≠ 0) hmul

/-- Universal Zero-Ramification Even Unimodular Adelic Vacuum Theorem (covering `E_8` & `Λ_24`!):
    for ANY symmetric even unimodular integer Gram matrix `G : Matrix (Fin d) (Fin d) ℤ`
    (`Gᵀ = G`, `∀ i, 2 ∣ G i i`, `det G = 1`):
    1. ZERO ramified primes (`∀ p prime, ¬ (p ∣ det G)`, so `|det G|_p = 1` for all `p ≥ 2`);
    2. Even quadratic form (`∀ x, 2 ∣ xᵀ G x`, so Weil `T_1` fixes `1_{Λ_p}` even at `p = 2`);
    3. Integral self-duality (`∃ Ginv, G * Ginv = 1 ∧ Ginv * G = 1`, so `Λ_p^* = Λ_p`). -/
theorem unimodular_even_zero_ramification {d : ℕ} (G : Matrix (Fin d) (Fin d) ℤ)
    (hsym : Gᵀ = G) (heven : ∀ i : Fin d, (2 : ℤ) ∣ G i i) (hdet : Matrix.det G = 1) :
    (∀ p : ℕ, Nat.Prime p → ¬ ((p : ℤ) ∣ Matrix.det G)) ∧
    (∀ x : Fin d → ℤ, (2 : ℤ) ∣ dotProduct x (G *ᵥ x)) ∧
    (∃ Ginv : Matrix (Fin d) (Fin d) ℤ, G * Ginv = 1 ∧ Ginv * G = 1) := by
  refine ⟨?_, ?_, ?_⟩
  · intro p hp hdvd
    rw [hdet] at hdvd
    have hle : p ≤ 1 := Nat.le_of_dvd (by norm_num) (Int.ofNat_dvd.mp hdvd)
    have h2 := hp.two_le
    omega
  · intro x
    have hquad : dotProduct x (G *ᵥ x) =
        ∑ i : Fin d, G i i * x i ^ 2 +
        2 * ∑ i : Fin d, ∑ j ∈ Finset.univ.filter (fun j : Fin d ↦ i < j), G i j * x i * x j := by
      have hsym_ij : ∀ i j : Fin d, G j i = G i j := fun i j ↦ by
        have h := congrFun (congrFun hsym i) j
        simpa only [Matrix.transpose_apply] using h
      simp only [dotProduct, Matrix.mulVec, Finset.mul_sum]
      have hsplit : ∀ i : Fin d,
          (∑ j : Fin d, x i * (G i j * x j)) =
          G i i * x i ^ 2 +
          (∑ j ∈ Finset.univ.filter (fun j : Fin d ↦ i < j), G i j * x i * x j) +
          (∑ j ∈ Finset.univ.filter (fun j : Fin d ↦ j < i), G i j * x i * x j) := by
        intro i
        have hpart : (Finset.univ : Finset (Fin d)) =
            insert i (Finset.univ.filter (fun j ↦ i < j) ∪ Finset.univ.filter (fun j ↦ j < i)) := by
          ext j
          simp only [Finset.mem_univ, Finset.mem_insert, Finset.mem_union, Finset.mem_filter,
            true_and, true_iff]
          rcases lt_trichotomy j i with hlt | rfl | hgt
          · exact Or.inr (Or.inr hlt)
          · exact Or.inl rfl
          · exact Or.inr (Or.inl hgt)
        have hdisj : Disjoint (Finset.univ.filter (fun j : Fin d ↦ i < j))
            (Finset.univ.filter (fun j : Fin d ↦ j < i)) := by
          rw [Finset.disjoint_filter]
          intro j _ h1 h2; exact absurd (lt_trans h1 h2) (lt_irrefl i)
        have hnotmem : i ∉ Finset.univ.filter (fun j : Fin d ↦ i < j) ∪
            Finset.univ.filter (fun j : Fin d ↦ j < i) := by
          simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and, lt_irrefl,
            or_self, not_false_eq_true]
        conv_lhs => rw [hpart]
        rw [Finset.sum_insert hnotmem, Finset.sum_union hdisj]
        have h1 : x i * (G i i * x i) = G i i * x i ^ 2 := by ring
        have h2 : ∀ j : Fin d, x i * (G i j * x j) = G i j * x i * x j := fun j ↦ by ring
        simp only [h1, h2]
        ring
      simp only [hsplit, Finset.sum_add_distrib]
      have hswap :
          (∑ i : Fin d, ∑ j ∈ Finset.univ.filter (fun j : Fin d ↦ j < i), G i j * x i * x j) =
          (∑ i : Fin d, ∑ j ∈ Finset.univ.filter (fun j : Fin d ↦ i < j), G i j * x i * x j) := by
        simp only [Finset.sum_filter]
        rw [Finset.sum_comm]
        refine Finset.sum_congr rfl fun i _ ↦ Finset.sum_congr rfl fun j _ ↦ ?_
        split_ifs
        · rw [hsym_ij i j]; ring
        · rfl
      rw [hswap]
      simp only [← Finset.mul_sum]
      ring
    rw [hquad]
    refine dvd_add ?_ (dvd_mul_right 2 _)
    refine Finset.dvd_sum fun i _ ↦ dvd_mul_of_dvd_left (heven i) _
  · refine ⟨Matrix.adjugate G, ?_, ?_⟩
    · rw [Matrix.mul_adjugate, hdet, one_smul]
    · rw [Matrix.adjugate_mul, hdet, one_smul]

end HybridBalancesAndUnimodularVacuum

end Hyperops.Paper39EisensteinPattersonSolenoidHilbert5D
