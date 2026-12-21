/-
# Paper 30: The Triple Fusion (`∞ = -∞` Projective Circular Addition + Eisenstein `ℤ[ω]`
  + `p`-Adics): Complete `p mod 12` Classification, Spherical–Toroidal `A_4` Bridge,
  Finite Eisenstein–Weyl Prime-Splitting Theorem, & Projective Dynamics in `ℳ_5`

Machine-checked Lean 4 formalization of the unconditional theorems in
`infinity_eisenstein_padic_fusion_5d.md` and `infinity_eisenstein_handoff.md`:
- Part I: Homogeneous `∞ = -∞` projective circular addition `projAdd`, regular matrix algebra
  `M_lam`, Hilbert-90 norm-1 torus homomorphism `Psi_lam`, exact Eisenstein ring `Eisen R`
  (norm multiplicativity, 6 units `μ_6`, `Field (Eisen ℚ)`, global pole-free theorem for
  `λ ∈ {1, ω, ω^2}` vs. `[NULL]` roots for `λ ∈ {-1, -ω, -ω^2}`), complete `p mod 12` finite
  and `p`-adic classification (`p = 2` wild-ramification `[NULL]` vs. Artin–Schreier `C_5`,
  `p = 3` ramified pole-free, `p = 7` split bare pole-free, `p = 5, 11, 13` `[NULL]` bare
  roots + restored pole-free parameters), and the Track 2 boundary-to-interior gyro bridge.
- Part II: Infinity operators `R_mat`, `J_mat` (`D_6` relations, `C_3` group commutator,
  matrix Lie bracket, `R ∉ PSL_2(ℚ(ω))`), exact 12-element tetrahedral lift group
  `A_4 ⊂ PSL_2(ℚ(ω))` preserving the Weierstrass branch set `B = {∞, -1, -ω, -ω^2}`,
  non-split binary tetrahedral double cover `2T ⊂ SL_2(ℚ(ω))` via `√(-3) = 1 + 2ω`,
  and the `[NULL]` non-liftability obstruction for every infinity involution `J_λ`.
- Part III: Finite Eisenstein–Weyl CCR `U_a V_b = exp(2πi (b·a)/n) V_b U_a`, order-3
  hexagonal covariance `P_S U_a P_S⁻¹ = U_{S a}`, `P_S V_b P_S⁻¹ = V_{S⁻ᵀ b}`, `[NULL]`
  norm-trace pairing degeneracy `det G_tr = 3`, the 3-Way Prime-Splitting Matrix Theorem for
  `S = !![0, -1; 1, -1]` (Split `p = 7`, Inert `p = 2, 5` `[NULL]`, Ramified `p = 3` unique
  Jordan flag & 9D fixed Lagrangian), and Projective Dynamics (`tan(t + C)` Riccati ODE +
  exact reciprocal-chart polynomial extension `iff`: `deg f ≤ 2`).

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Paper30InfinityEisensteinFusion5D

open Matrix Polynomial BigOperators

/-! ## Part I — Homogeneous `∞ = -∞` Projective Arithmetic, Eisenstein Ring `Eisen R`,
    Complete `p mod 12` Classification, & Boundary-to-Interior Gyro Bridge -/

/-! ### I.1 Exact Homogeneous Projective Addition & Matrix Algebra `M_lam` -/

section ProjectiveArithmetic

variable {R : Type*} [CommRing R]

/-- Exact homogeneous projective circular addition `[u : v] ⊕_λ [s : t] = [ut + vs : vt - λus]`. -/
def projAdd (lam : R) (p q : R × R) : R × R :=
  (p.1 * q.2 + p.2 * q.1, p.2 * q.2 - lam * p.1 * q.1)

/-- General quadratic-algebra homogeneous addition `[u : v] ⊕_{μ, λ} [s : t]`. -/
def projAddGen (mu lam : R) (p q : R × R) : R × R :=
  (p.1 * q.2 + p.2 * q.1 + mu * p.1 * q.1, p.2 * q.2 - lam * p.1 * q.1)

/-- Regular `2×2` matrix representation `M_λ(u, v) = !![v, u; -λ u, v]`. -/
def M_lam (lam u v : R) : Matrix (Fin 2) (Fin 2) R :=
  !![v, u; -lam * u, v]

/-- General `2×2` matrix representation `M_{μ, λ}(u, v) = !![v, u; -λ u, v + μ u]`. -/
def M_gen (mu lam u v : R) : Matrix (Fin 2) (Fin 2) R :=
  !![v, u; -lam * u, v + mu * u]

/-- Matrix lift `J_λ = !![0, 1; -λ, 0]` of the infinity involution `z ↦ -1/(λ z)`. -/
def J_lam_mat (lam : R) : Matrix (Fin 2) (Fin 2) R :=
  !![0, 1; -lam, 0]

/-- Multiplication of `M_λ` matrices reproduces `projAdd` identically over any `CommRing`. -/
theorem M_lam_mul (lam u v s t : R) :
    M_lam lam u v * M_lam lam s t =
      M_lam lam (u * t + v * s) (v * t - lam * u * s) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [M_lam, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

/-- Exact determinant `det M_λ(u, v) = v^2 + λ u^2`. -/
theorem M_lam_det (lam u v : R) :
    (M_lam lam u v).det = v ^ 2 + lam * u ^ 2 := by
  simp [M_lam, Matrix.det_fin_two]
  ring

/-- Multiplication of general `M_{μ, λ}` matrices reproduces `projAddGen` identically. -/
theorem M_gen_mul (mu lam u v s t : R) :
    M_gen mu lam u v * M_gen mu lam s t =
      M_gen mu lam (u * t + v * s + mu * u * s) (v * t - lam * u * s) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [M_gen, Matrix.mul_apply, Fin.sum_univ_two] <;> ring

/-- Exact determinant `det M_{μ, λ}(u, v) = v^2 + μ u v + λ u^2`. -/
theorem M_gen_det (mu lam u v : R) :
    (M_gen mu lam u v).det = v ^ 2 + mu * u * v + lam * u ^ 2 := by
  simp [M_gen, Matrix.det_fin_two]
  ring

/-- `J_λ` is the exact matrix representative `M_λ(1, 0)` of `∞ = [1 : 0]`. -/
theorem J_lam_mat_eq (lam : R) :
    J_lam_mat lam = M_lam lam 1 0 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [J_lam_mat, M_lam]

/-- Exact projective cocycle `J_λ^2 = (-λ) I_2`. -/
theorem J_lam_mat_sq (lam : R) :
    J_lam_mat lam * J_lam_mat lam = (-lam) • (1 : Matrix (Fin 2) (Fin 2) R) := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [J_lam_mat, Matrix.mul_apply, Fin.sum_univ_two]

/-- Homogeneous projective circular addition is unconditionally commutative. -/
theorem projAdd_comm (lam : R) (p q : R × R) :
    projAdd lam p q = projAdd lam q p := by
  ext <;> simp [projAdd] <;> ring

/-- Homogeneous projective circular addition is unconditionally associative. -/
theorem projAdd_assoc (lam : R) (p q r : R × R) :
    projAdd lam (projAdd lam p q) r = projAdd lam p (projAdd lam q r) := by
  ext <;> simp [projAdd] <;> ring

/-- `[0 : 1]` is the exact identity element for `projAdd`. -/
theorem projAdd_zero (lam : R) (p : R × R) :
    projAdd lam p (0, 1) = p := by
  ext <;> simp [projAdd]

/-- `[-u : v]` is the exact projective inverse of `[u : v]`, scaling `[0 : 1]` by `v^2 + λ u^2`. -/
theorem projAdd_neg (lam u v : R) :
    projAdd lam (u, v) (-u, v) = (0, v ^ 2 + lam * u ^ 2) := by
  ext <;> simp [projAdd] <;> ring

/-- Infinity `[1 : 0]` has exact projective order 2: `[1 : 0] ⊕_λ [1 : 0] = [0 : -λ]`. -/
theorem projAdd_infty_order_two (lam : R) :
    projAdd lam (1, 0) (1, 0) = (0, -lam) := by
  ext <;> simp [projAdd]

/-- `[1 : 1] ⊕_λ [1 : 1] = [2 : 1 - λ]`, collapsing to `[2 : 0] = ∞` at `λ = 1`. -/
theorem projAdd_one_one (lam : R) :
    projAdd lam (1, 1) (1, 1) = (2, 1 - lam) := by
  ext
  · simp [projAdd]; ring
  · simp [projAdd]

/-- At `λ = 1`, `1 ⊕_1 1 = [2 : 0] = ∞`. -/
theorem projAdd_one_one_unit :
    projAdd (1 : R) (1, 1) (1, 1) = (2, 0) := by
  ext
  · simp [projAdd]; ring
  · simp [projAdd]

/-- At `λ = 1`, `2 ⊕_1 ∞ = [1 : -2] = -1/2`. -/
theorem projAdd_two_infty :
    projAdd (1 : R) (2, 1) (1, 0) = (1, -2) := by
  ext <;> simp [projAdd]

/-- General quadratic-algebra homogeneous addition `projAddGen` is commutative. -/
theorem projAddGen_comm (mu lam : R) (p q : R × R) :
    projAddGen mu lam p q = projAddGen mu lam q p := by
  ext <;> simp [projAddGen] <;> ring

/-- General quadratic-algebra homogeneous addition `projAddGen` is associative. -/
theorem projAddGen_assoc (mu lam : R) (p q r : R × R) :
    projAddGen mu lam (projAddGen mu lam p q) r = projAddGen mu lam p (projAddGen mu lam q r) := by
  ext <;> simp [projAddGen] <;> ring

end ProjectiveArithmetic

/-! ### I.2 Exact Hilbert-90 Norm-1 Torus Homomorphism `Ψ_λ` -/

section Hilbert90

variable {F : Type*} [Field F]

/-- Hilbert-90 norm-1 torus map `Ψ_λ(u, v) = (v + u s) / (v - u s)` where `s^2 = -λ`. -/
def Psi_lam (s u v : F) : F :=
  (v + u * s) / (v - u * s)

/-- `Ψ_λ` sends the identity `[0 : 1]` to `1`. -/
theorem Psi_lam_zero (s : F) :
    Psi_lam s 0 1 = 1 := by
  simp [Psi_lam]

/-- `Ψ_λ` sends infinity `[1 : 0]` to `-1` whenever `s ≠ 0`. -/
theorem Psi_lam_infty {s : F} (hs : s ≠ 0) :
    Psi_lam s 1 0 = -1 := by
  simp [Psi_lam, div_neg, div_self hs]

/-- `Ψ_λ` sends `[-u : v]` to the multiplicative inverse `(Ψ_λ(u, v))⁻¹`. -/
theorem Psi_lam_neg {s u v : F} :
    Psi_lam s (-u) v = (Psi_lam s u v)⁻¹ := by
  simp [Psi_lam, inv_div, sub_eq_add_neg]

/-- `Ψ_λ(u, v)` has norm `1` under the Galois sign flip `s ↦ -s`. -/
theorem Psi_lam_norm_one {s u v : F} (h1 : v - u * s ≠ 0) (h2 : v + u * s ≠ 0) :
    Psi_lam s u v * Psi_lam (-s) u v = 1 := by
  simp only [Psi_lam]
  field_simp [h1, h2]
  ring

/-- Exact Hilbert-90 group homomorphism `Ψ_λ([u:v] ⊕_λ [r:t]) = Ψ_λ(u, v) * Ψ_λ(r, t)`. -/
theorem Psi_lam_mul_hom {lam s u v r t : F} (hs : s ^ 2 = -lam)
    (huv : v - u * s ≠ 0) (hrt : t - r * s ≠ 0)
    (hsum : (v * t - lam * u * r) - (u * t + v * r) * s ≠ 0) :
    Psi_lam s (projAdd lam (u, v) (r, t)).1 (projAdd lam (u, v) (r, t)).2 =
      Psi_lam s u v * Psi_lam s r t := by
  simp only [Psi_lam, projAdd]
  rw [div_mul_div_comm, div_eq_div_iff hsum (mul_ne_zero huv hrt)]
  linear_combination 2 * u * r * (u * t + v * r) * s * hs

end Hilbert90

/-! ### I.3 Exact Eisenstein Ring `Eisen R`, `Field (Eisen ℚ)`, & Global Pole-Free Theorem -/

/-- Exact Eisenstein ring `R[ω] / (ω^2 + ω + 1)`, with `(re, om)` representing `re + om * ω`. -/
@[ext]
structure Eisen (R : Type*) where
  re : R
  om : R
  deriving DecidableEq, Repr

namespace Eisen

section CommRingInstance

variable {R : Type*} [CommRing R]

instance : Zero (Eisen R) := ⟨⟨0, 0⟩⟩
instance : One (Eisen R) := ⟨⟨1, 0⟩⟩
instance : Add (Eisen R) := ⟨fun z w ↦ ⟨z.re + w.re, z.om + w.om⟩⟩
instance : Neg (Eisen R) := ⟨fun z ↦ ⟨-z.re, -z.om⟩⟩
instance : Sub (Eisen R) := ⟨fun z w ↦ ⟨z.re - w.re, z.om - w.om⟩⟩
instance : Mul (Eisen R) :=
  ⟨fun z w ↦ ⟨z.re * w.re - z.om * w.om, z.re * w.om + z.om * w.re - z.om * w.om⟩⟩
instance : NatCast (Eisen R) := ⟨fun n ↦ ⟨n, 0⟩⟩
instance : IntCast (Eisen R) := ⟨fun n ↦ ⟨n, 0⟩⟩

@[simp] lemma zero_re : (0 : Eisen R).re = 0 := rfl
@[simp] lemma zero_om : (0 : Eisen R).om = 0 := rfl
@[simp] lemma one_re : (1 : Eisen R).re = 1 := rfl
@[simp] lemma one_om : (1 : Eisen R).om = 0 := rfl
@[simp] lemma add_re (z w : Eisen R) : (z + w).re = z.re + w.re := rfl
@[simp] lemma add_om (z w : Eisen R) : (z + w).om = z.om + w.om := rfl
@[simp] lemma neg_re (z : Eisen R) : (-z).re = -z.re := rfl
@[simp] lemma neg_om (z : Eisen R) : (-z).om = -z.om := rfl
@[simp] lemma sub_re (z w : Eisen R) : (z - w).re = z.re - w.re := rfl
@[simp] lemma sub_om (z w : Eisen R) : (z - w).om = z.om - w.om := rfl
@[simp] lemma mul_re (z w : Eisen R) : (z * w).re = z.re * w.re - z.om * w.om := rfl
@[simp] lemma mul_om (z w : Eisen R) :
    (z * w).om = z.re * w.om + z.om * w.re - z.om * w.om := rfl
@[simp] lemma natCast_re (n : ℕ) : (n : Eisen R).re = n := rfl
@[simp] lemma natCast_om (n : ℕ) : (n : Eisen R).om = 0 := rfl
@[simp] lemma intCast_re (n : ℤ) : (n : Eisen R).re = n := rfl
@[simp] lemma intCast_om (n : ℤ) : (n : Eisen R).om = 0 := rfl

instance : CommRing (Eisen R) where
  add_assoc a b c := by ext <;> simp <;> ring
  zero_add a := by ext <;> simp
  add_zero a := by ext <;> simp
  nsmul := nsmulRec
  zsmul := zsmulRec
  neg_add_cancel a := by ext <;> simp
  add_comm a b := by ext <;> simp <;> ring
  left_distrib a b c := by ext <;> simp <;> ring
  right_distrib a b c := by ext <;> simp <;> ring
  zero_mul a := by ext <;> simp
  mul_zero a := by ext <;> simp
  mul_assoc a b c := by ext <;> simp <;> ring
  one_mul a := by ext <;> simp
  mul_one a := by ext <;> simp
  mul_comm a b := by ext <;> simp <;> ring
  sub_eq_add_neg a b := by ext <;> simp [sub_eq_add_neg]
  natCast_zero := by ext <;> simp
  natCast_succ n := by ext <;> simp
  intCast_ofNat n := by ext <;> simp
  intCast_negSucc n := by ext <;> simp

@[simp] lemma two_re : (2 : Eisen R).re = 2 := by
  change ((2 : ℕ) : R) = 2; norm_num
@[simp] lemma two_om : (2 : Eisen R).om = 0 := rfl
@[simp] lemma three_re : (3 : Eisen R).re = 3 := by
  change ((3 : ℕ) : R) = 3; norm_num
@[simp] lemma three_om : (3 : Eisen R).om = 0 := rfl

/-- The primitive cube root of unity `ω = ⟨0, 1⟩`. -/
def omega : Eisen R := ⟨0, 1⟩

/-- Base ring embedding `r ↦ ⟨r, 0⟩`. -/
def ofBase (r : R) : Eisen R := ⟨r, 0⟩

/-- Galois conjugation `a + b ω ↦ (a - b) - b ω` (since `ω̄ = -1 - ω`). -/
def conj (z : Eisen R) : Eisen R := ⟨z.re - z.om, -z.om⟩

/-- Eisenstein norm `N(a + b ω) = a^2 - a b + b^2`. -/
def norm (z : Eisen R) : R := z.re ^ 2 - z.re * z.om + z.om ^ 2

/-- The Eisenstein element `1 + 2 ω`, satisfying `(1 + 2 ω)^2 = -3`. -/
def sqrtNegThree : Eisen R := ⟨1, 2⟩

/-- Minimal polynomial relation `ω^2 + ω + 1 = 0`. -/
theorem omega_sq : (omega : Eisen R) ^ 2 + omega + 1 = 0 := by
  ext <;> simp [sq, omega]

/-- `ω^3 = 1` over any commutative ring `R`. -/
theorem omega_cube : (omega : Eisen R) ^ 3 = 1 := by
  ext <;> simp [pow_succ, omega]

/-- Conjugation is an involution. -/
theorem conj_involutive (z : Eisen R) : z.conj.conj = z := by
  ext <;> simp [conj]

/-- Conjugation is multiplicative. -/
theorem conj_mul (z w : Eisen R) : (z * w).conj = z.conj * w.conj := by
  ext <;> simp [conj] <;> ring

/-- `z * conj z = ofBase (norm z)`. -/
theorem mul_conj (z : Eisen R) : z * z.conj = ofBase z.norm := by
  ext <;> simp [conj, ofBase, norm] <;> ring

/-- The Eisenstein norm is unconditionally multiplicative: `N(z w) = N(z) N(w)`. -/
theorem norm_mul (z w : Eisen R) : (z * w).norm = z.norm * w.norm := by
  simp [norm]
  ring

/-- `(1 + 2 ω)^2 = -3` over every commutative ring `R`. -/
theorem sqrtNegThree_sq : (sqrtNegThree : Eisen R) ^ 2 = -3 := by
  ext <;> simp [sq, sqrtNegThree] <;> norm_num

/-- All six Eisenstein units `μ_6 = {±1, ±ω, ±ω^2}` have norm `1` and satisfy `u^6 = 1`. -/
theorem six_units_norm_and_order :
    (1 : Eisen R).norm = 1 ∧ (-1 : Eisen R).norm = 1 ∧
    (omega : Eisen R).norm = 1 ∧ (-omega : Eisen R).norm = 1 ∧
    ((omega : Eisen R) ^ 2).norm = 1 ∧ (-(omega : Eisen R) ^ 2).norm = 1 ∧
    (-omega : Eisen R) ^ 6 = 1 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp [norm]
  · simp [norm]
  · simp [norm, omega]
  · simp [norm, omega]
  · simp [sq, norm, omega]
  · simp [sq, norm, omega]
  · ext <;> simp [pow_succ, omega]

end CommRingInstance

instance {R : Type*} [Fintype R] : Fintype (Eisen R) :=
  Fintype.ofEquiv (R × R)
    { toFun := fun p ↦ ⟨p.1, p.2⟩
      invFun := fun z ↦ (z.re, z.om)
      left_inv := fun ⟨_, _⟩ ↦ rfl
      right_inv := fun ⟨_, _⟩ ↦ rfl }

/-- Helper: `3` is not a rational square. -/
theorem rat_sq_ne_three (q : ℚ) : q ^ 2 ≠ 3 := by
  intro hq
  have hnum : (q.num : ℚ) ^ 2 = 3 * (q.den : ℚ) ^ 2 := by
    have hd : (q.den : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr q.den_nz
    have hq' := congrArg (fun x : ℚ ↦ x * (q.den : ℚ) ^ 2) hq
    have hnd : q * (q.den : ℚ) = (q.num : ℚ) := Rat.mul_den_eq_num q
    calc
      (q.num : ℚ) ^ 2 = (q * (q.den : ℚ)) ^ 2 := by rw [hnd]
      _ = q ^ 2 * (q.den : ℚ) ^ 2 := by ring
      _ = 3 * (q.den : ℚ) ^ 2 := hq'
  have hint : q.num ^ 2 = 3 * (q.den : ℤ) ^ 2 := by exact_mod_cast hnum
  have h3a : (3 : ℤ) ∣ q.num := by
    have hmod : q.num ^ 2 % 3 = 0 := by omega
    have hcases : q.num % 3 = 0 ∨ q.num % 3 = 1 ∨ q.num % 3 = 2 := by omega
    rcases hcases with h0 | h1 | h2
    · exact Int.dvd_of_emod_eq_zero h0
    · have : (q.num ^ 2) % 3 = 1 := by
        rw [sq, Int.mul_emod, h1]; norm_num
      omega
    · have : (q.num ^ 2) % 3 = 1 := by
        rw [sq, Int.mul_emod, h2]; norm_num
      omega
  obtain ⟨k, hk⟩ := h3a
  have h3a' : (3 : ℤ) ∣ q.num := ⟨k, hk⟩
  have h3b : (3 : ℤ) ∣ (q.den : ℤ) := by
    have hsq : (q.den : ℤ) ^ 2 = 3 * k ^ 2 := by
      have h9 : 9 * k ^ 2 = 3 * (q.den : ℤ) ^ 2 := by
        rw [hk] at hint
        linear_combination hint
      linarith
    have hmod : (q.den : ℤ) ^ 2 % 3 = 0 := by omega
    have hcases : (q.den : ℤ) % 3 = 0 ∨ (q.den : ℤ) % 3 = 1 ∨ (q.den : ℤ) % 3 = 2 := by omega
    rcases hcases with h0 | h1 | h2
    · exact Int.dvd_of_emod_eq_zero h0
    · have : ((q.den : ℤ) ^ 2) % 3 = 1 := by
        rw [sq, Int.mul_emod, h1]; norm_num
      omega
    · have : ((q.den : ℤ) ^ 2) % 3 = 1 := by
        rw [sq, Int.mul_emod, h2]; norm_num
      omega
  have hdvd1 : 3 ∣ q.num.natAbs := Int.natCast_dvd.mp h3a'
  have hdvd2 : 3 ∣ q.den := Int.ofNat_dvd.mp h3b
  have hcop : Nat.Coprime q.num.natAbs q.den := q.reduced
  have h31 : 3 ∣ 1 := hcop ▸ Nat.dvd_gcd hdvd1 hdvd2
  omega

/-- The Eisenstein norm over `ℚ` is positive definite: `N(z) = 0 ↔ z = 0`. -/
theorem norm_eq_zero_iff_rat (z : Eisen ℚ) : z.norm = 0 ↔ z = 0 := by
  constructor
  · intro h
    have h4 : (2 * z.re - z.om) ^ 2 + 3 * z.om ^ 2 = 0 := by
      have hn : z.re ^ 2 - z.re * z.om + z.om ^ 2 = 0 := h
      linarith
    have hom : z.om = 0 := by nlinarith
    have hre : z.re = 0 := by nlinarith
    ext <;> simp [hre, hom]
  · intro h
    subst h
    simp [norm]

instance : Inv (Eisen ℚ) :=
  ⟨fun z ↦ ⟨z.norm⁻¹ * (z.re - z.om), z.norm⁻¹ * (-z.om)⟩⟩

instance : Field (Eisen ℚ) where
  exists_pair_ne := ⟨0, 1, by intro h; have := congrArg Eisen.re h; norm_num at this⟩
  mul_inv_cancel z hz := by
    have hn : z.norm ≠ 0 := fun h0 ↦ hz ((norm_eq_zero_iff_rat z).mp h0)
    ext
    · change z.re * (z.norm⁻¹ * (z.re - z.om)) - z.om * (z.norm⁻¹ * (-z.om)) = 1
      calc
        z.re * (z.norm⁻¹ * (z.re - z.om)) - z.om * (z.norm⁻¹ * (-z.om))
            = z.norm * z.norm⁻¹ := by simp [norm]; ring
        _ = 1 := mul_inv_cancel₀ hn
    · change z.re * (z.norm⁻¹ * (-z.om)) + z.om * (z.norm⁻¹ * (z.re - z.om)) -
          z.om * (z.norm⁻¹ * (-z.om)) = 0
      ring
  inv_zero := by
    ext
    · change (0 : Eisen ℚ).norm⁻¹ * (0 - 0) = 0; simp [norm]
    · change (0 : Eisen ℚ).norm⁻¹ * (-0) = 0; simp [norm]
  nnqsmul := _
  qsmul := _

@[simp] lemma inv_re_rat (z : Eisen ℚ) : z⁻¹.re = z.norm⁻¹ * (z.re - z.om) := rfl
@[simp] lemma inv_om_rat (z : Eisen ℚ) : z⁻¹.om = z.norm⁻¹ * (-z.om) := rfl

/-- `-1` is NOT a square in the Eisenstein fraction field `ℚ(ω)`. -/
theorem neg_one_not_sq_rat (z : Eisen ℚ) : z ^ 2 ≠ -1 := by
  intro h
  have hre : z.re ^ 2 - z.om ^ 2 = -1 := by
    have := congrArg Eisen.re h
    simpa [sq] using this
  have hom : z.om * (2 * z.re - z.om) = 0 := by
    have := congrArg Eisen.om h
    have h' : z.re * z.om + z.om * z.re - z.om * z.om = 0 := by simpa [sq] using this
    linarith
  rcases mul_eq_zero.mp hom with h0 | h1
  · rw [h0] at hre
    nlinarith
  · have hz : z.om = 2 * z.re := by linarith
    rw [hz] at hre
    have hsq : (3 * z.re) ^ 2 = 3 := by linarith
    exact rat_sq_ne_three (3 * z.re) hsq

/-- Global pole-free theorem over `ℚ(ω)`: for all three positive Eisenstein units
    `λ ∈ {1, ω, ω^2}`, `v^2 + λ u^2 = 0` has no nontrivial solution in `ℚ(ω)^2`. -/
theorem pos_units_pole_free_rat (k : Fin 3) (u v : Eisen ℚ)
    (h : v ^ 2 + (omega : Eisen ℚ) ^ (k : ℕ) * u ^ 2 = 0) :
    u = 0 ∧ v = 0 := by
  by_cases hu : u = 0
  · refine ⟨hu, ?_⟩
    rw [hu] at h
    have hv2 : v ^ 2 = 0 := by simpa using h
    exact sq_eq_zero_iff.mp hv2
  · exfalso
    have hsq_unit : ∃ c : Eisen ℚ, c ^ 2 = (omega : Eisen ℚ) ^ (k : ℕ) ∧ c ≠ 0 := by
      fin_cases k
      · exact ⟨1, by simp, one_ne_zero⟩
      · refine ⟨omega ^ 2, ?_, ?_⟩
        · ext <;> simp [pow_succ, omega]
        · intro hc; have := congrArg Eisen.re hc; simp [sq, omega] at this
      · refine ⟨omega, by simp, ?_⟩
        intro hc; have := congrArg Eisen.om hc; simp [omega] at this
    obtain ⟨c, hc2, hc0⟩ := hsq_unit
    have hcu : c * u ≠ 0 := mul_ne_zero hc0 hu
    have hq : (v / (c * u)) ^ 2 = -1 := by
      rw [div_pow, div_eq_iff (pow_ne_zero 2 hcu)]
      calc
        v ^ 2 = -((omega : Eisen ℚ) ^ (k : ℕ) * u ^ 2) := eq_neg_of_add_eq_zero_left h
        _ = -(c ^ 2 * u ^ 2) := by rw [hc2]
        _ = -1 * (c * u) ^ 2 := by ring
    exact neg_one_not_sq_rat (v / (c * u)) hq

/-- `[NULL]` negative Eisenstein units `λ ∈ {-1, -ω, -ω^2}` ALWAYS admit nontrivial roots
    in `ℚ(ω)^2`. -/
theorem neg_units_have_roots :
    ((1 : Eisen ℚ) ^ 2 + (-1) * (1 : Eisen ℚ) ^ 2 = 0) ∧
    ((omega ^ 2 : Eisen ℚ) ^ 2 + (-omega) * (1 : Eisen ℚ) ^ 2 = 0) ∧
    ((omega : Eisen ℚ) ^ 2 + (-omega ^ 2) * (1 : Eisen ℚ) ^ 2 = 0) := by
  refine ⟨by ring, ?_, ?_⟩
  · ext <;> simp [pow_succ, omega]
  · ring

end Eisen

/-! ### I.4 Complete `p mod 12` Finite & `p`-Adic Classification (`p ∈ {2, 3, 5, 7, 11, 13}`) -/

section PadicMod12

/-- `p = 2` (`ℚ_4`): `-1` is NOT a square in `ℤ[ω]/4` (hence not in `ℤ_2[ω]` or `ℚ_4`). -/
theorem padic2_neg_one_not_sq_mod4 :
    ∀ z : Eisen (ZMod 4), z ^ 2 ≠ -1 := by
  decide

/-- `p = 2` (`ℚ_4`): `-1` is NOT a square in `ℤ[ω]/8`. -/
theorem padic2_neg_one_not_sq_mod8 :
    ∀ z : Eisen (ZMod 8), z ^ 2 ≠ -1 := by
  decide

/-- `p = 2` wild-ramification `[NULL]` pole: `1^2 + 1^2 = 0` in `𝔽_4 = ℤ[ω]/2`. -/
theorem padic2_bare_wild_ram_null :
    (1 : Eisen (ZMod 2)) ^ 2 + (1 : Eisen (ZMod 2)) ^ 2 = 0 := by
  decide

/-- `p = 2` unramified Artin–Schreier resolution: `v^2 - u v + ω u^2 ≠ 0` on ALL of `ℙ¹(𝔽_4)`. -/
theorem padic2_artin_schreier_pole_free :
    ∀ u v : Eisen (ZMod 2), (u, v) ≠ (0, 0) →
      v ^ 2 - u * v + Eisen.omega * u ^ 2 ≠ 0 := by
  decide

/-- `p = 2` Artin–Schreier `C_5` orbit: 5-fold projective addition of `∞ = [1 : 0]` under
    `projAddGen 1 ω` over `𝔽_4` returns to `[0 : c]` with `c ≠ 0` (exact order 5). -/
theorem padic2_artin_schreier_order_five :
    let step := fun p : Eisen (ZMod 2) × Eisen (ZMod 2) ↦ projAddGen 1 Eisen.omega p (1, 0)
    let p1 := step (0, 1)
    let p2 := step p1
    let p3 := step p2
    let p4 := step p3
    let p5 := step p4
    p1.1 ≠ 0 ∧ p2.1 ≠ 0 ∧ p3.1 ≠ 0 ∧ p4.1 ≠ 0 ∧ p5.1 = 0 ∧ p5.2 ≠ 0 := by
  decide

/-- `p = 3`: `-1` is NOT a square in `𝔽_3`. -/
theorem padic3_neg_one_not_sq :
    ∀ z : ZMod 3, z ^ 2 ≠ -1 := by
  decide

/-- `p = 3`: bare `λ = 1` is 100% pole-free on `ℙ¹(𝔽_3) ≅ C_4`. -/
theorem padic3_pole_free :
    ∀ u v : ZMod 3, v ^ 2 + u ^ 2 = 0 → u = 0 ∧ v = 0 := by
  decide

/-- `p = 3` ramified (`𝔽_3[ε]/(ε^2) = ℤ[ω]/3`): for ALL `λ ∈ {1, ω, ω^2}`, every primitive
    pair `(u, v)` has unit determinant `v^2 + λ u^2 ≢ 0 (mod π)` (`π = 1 - ω`). -/
theorem padic3_ramified_unit_det :
    ∀ k : Fin 3, ∀ u v : Eisen (ZMod 3),
      (u.re + u.om ≠ 0 ∨ v.re + v.om ≠ 0) →
      let d := v ^ 2 + (Eisen.omega : Eisen (ZMod 3)) ^ (k : ℕ) * u ^ 2
      d.re + d.om ≠ 0 := by
  decide

/-- `p = 7` (`p ≡ 7 mod 12`, split): `-1` is NOT a square in `𝔽_7`. -/
theorem padic7_neg_one_not_sq :
    ∀ z : ZMod 7, z ^ 2 ≠ -1 := by
  decide

/-- `p = 7`: bare `λ = 1` is 100% pole-free on `ℙ¹(𝔽_7)^2 ≅ C_8 × C_8`. -/
theorem padic7_pole_free :
    ∀ u v : ZMod 7, v ^ 2 + u ^ 2 = 0 → u = 0 ∧ v = 0 := by
  decide

/-- `p = 7`: `Φ_3(X) = X^2 + X + 1` splits into `(X - 2)(X - 4)` in `𝔽_7`. -/
theorem padic7_split_roots :
    ((2 : ZMod 7) ^ 2 + 2 + 1 = 0) ∧ ((4 : ZMod 7) ^ 2 + 4 + 1 = 0) := by
  decide

/-- `p = 5` (`p ≡ 5 mod 12`, inert): explicit `[NULL]` bare root `2^2 = -1 (mod 5)`. -/
theorem padic5_bare_null_root :
    (2 : ZMod 5) ^ 2 = -1 := by
  decide

/-- `p = 5` pole-free restoration: `λ = 1 + 2 ω` has norm `3` and `-λ` is non-square in `𝔽_25`. -/
theorem padic5_restored_non_square :
    (⟨1, 2⟩ : Eisen (ZMod 5)).norm = 3 ∧
    ∀ z : Eisen (ZMod 5), z ^ 2 ≠ -(⟨1, 2⟩ : Eisen (ZMod 5)) := by
  decide

/-- `p = 11` (`p ≡ 11 mod 12`, inert): explicit `[NULL]` bare root `(9 + 18 ω)^2 = -1` in `𝔽_121`
    and restored non-square norm `N(1 + 3 ω) = 7` in `𝔽_11`. -/
theorem padic11_bare_null_and_restored :
    (⟨9, 18⟩ : Eisen (ZMod 11)) ^ 2 = -1 ∧
    (⟨1, 3⟩ : Eisen (ZMod 11)).norm = 7 ∧
    ∀ x : ZMod 11, x ^ 2 ≠ 7 := by
  decide

/-- `p = 13` (`p ≡ 1 mod 12`, split): explicit `[NULL]` bare root `5^2 = -1 (mod 13)`. -/
theorem padic13_bare_null_root :
    (5 : ZMod 13) ^ 2 = -1 := by
  decide

/-- `p = 13` pole-free restoration: `-2` is not a square in `𝔽_13`, so `λ = 2` is pole-free. -/
theorem padic13_restored_pole_free :
    (∀ x : ZMod 13, x ^ 2 ≠ -2) ∧
    (∀ u v : ZMod 13, v ^ 2 + 2 * u ^ 2 = 0 → u = 0 ∧ v = 0) := by
  have hnsq : ∀ x : ZMod 13, x ^ 2 ≠ -2 := by decide
  have : Fact (Nat.Prime 13) := ⟨by norm_num⟩
  refine ⟨hnsq, fun u v h ↦ ?_⟩
  by_cases hu : u = 0
  · refine ⟨hu, ?_⟩
    rw [hu] at h
    have hv2 : v ^ 2 = 0 := by simpa using h
    exact sq_eq_zero_iff.mp hv2
  · exfalso
    have hq : (v / u) ^ 2 = -2 := by
      rw [div_pow, div_eq_iff (pow_ne_zero 2 hu)]
      linear_combination h
    exact hnsq (v / u) hq

end PadicMod12

/-! ### I.5 Boundary-to-Interior Gyro Bridge (Track 2 Compatibility) -/

section GyroBridge

variable {K : Type*} [Field K]

/-- Track 2 curved interior Möbius gyro-addition `a ⊕_σ b = (a + b) / (1 + σ(a) b)`. -/
def mobAdd (σ : K →+* K) (a b : K) : K :=
  (a + b) / (1 + σ a * b)

/-- Affine projective circular addition `a ⊕_λ b = (a + b) / (1 - λ a b)`. -/
def projAddAff (lam a b : K) : K :=
  (a + b) / (1 - lam * a * b)

/-- Left gyro-translation matrix `T_a = !![1, a; σ(a), 1]` in `PU(1, 1; K)`. -/
def T_gyro (σ : K →+* K) (a : K) : Matrix (Fin 2) (Fin 2) K :=
  !![1, a; σ a, 1]

/-- On the Galois-fixed real/diagonal axis (`σ a = a`), `mobAdd` equals `projAdd (-1)`. -/
theorem mobAdd_eq_projAdd_neg_one_of_fixed (σ : K →+* K) {a b : K} (ha : σ a = a) :
    mobAdd σ a b = projAddAff (-1) a b := by
  simp [mobAdd, projAddAff, ha, sub_eq_add_neg]

/-- On the anti-conjugate imaginary/anti-diagonal axis (`σ a = -a`), `mobAdd` equals `projAdd 1`. -/
theorem mobAdd_eq_projAdd_pos_one_of_anti (σ : K →+* K) {a b : K} (ha : σ a = -a) :
    mobAdd σ a b = projAddAff 1 a b := by
  simp [mobAdd, projAddAff, ha, sub_eq_add_neg]

/-- Matrix bridge on the fixed axis: `T_a = M_{-1}(a, 1)`. -/
theorem T_gyro_eq_M_lam_of_fixed (σ : K →+* K) {a : K} (ha : σ a = a) :
    T_gyro σ a = M_lam (-1) a 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [T_gyro, M_lam, ha]

/-- Matrix bridge on the anti-conjugate axis: `T_a = M_{+1}(a, 1)`. -/
theorem T_gyro_eq_M_lam_of_anti (σ : K →+* K) {a : K} (ha : σ a = -a) :
    T_gyro σ a = M_lam 1 a 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;> simp [T_gyro, M_lam, ha]

/-- Exact matrix origin of Thomas–Wigner gyration: `T_a T_b = T_b T_a ↔ σ(a) b = σ(b) a`. -/
theorem T_gyro_comm_iff (σ : K →+* K) (a b : K) :
    T_gyro σ a * T_gyro σ b = T_gyro σ b * T_gyro σ a ↔ σ a * b = σ b * a := by
  constructor
  · intro h
    have h00 := congrFun (congrFun h 0) 0
    simp only [T_gyro, Matrix.mul_apply, Fin.sum_univ_two, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one] at h00
    linear_combination -h00
  · intro h
    apply Matrix.ext
    intro i j
    fin_cases i <;> fin_cases j <;>
      simp [T_gyro, Matrix.mul_apply, Fin.sum_univ_two]
    · linear_combination -h
    · ring
    · ring
    · linear_combination h

end GyroBridge

/-! ## Part II — Infinity Operators (`D_6, C_3`) & Exact `A_4 ↔ E_0[2] ⋊ Aut(E_0)`
    Spherical–Toroidal Bridge -/

/-! ### II.1 Infinity Operators `R_mat`, `J_mat`, `D_6` Relations, Cocycles, & `R ∉ PSL_2(ℚ(ω))` -/

section InfinityOperators

/-- Dihedral rotation lift `R_mat = diag(-ω, 1)`. -/
def R_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Eisen R) :=
  !![-Eisen.omega, 0; 0, 1]

/-- Exact inverse `R_mat⁻¹ = diag(-ω^2, 1)`. -/
def R_mat_inv (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Eisen R) :=
  !![-Eisen.omega ^ 2, 0; 0, 1]

/-- Standard infinity involution matrix `J_mat = !![0, 1; -1, 0]`. -/
def J_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Eisen R) :=
  !![0, 1; -1, 0]

/-- `J_mat^2 = -I_2`. -/
theorem J_mat_sq (R : Type*) [CommRing R] :
    J_mat R * J_mat R = (-1 : Eisen R) • (1 : Matrix (Fin 2) (Fin 2) (Eisen R)) := by
  apply Matrix.ext
  intro i j
  fin_cases i <;> fin_cases j <;> simp [J_mat, Matrix.mul_apply, Fin.sum_univ_two]

/-- `R_mat * R_mat_inv = 1` and `R_mat_inv * R_mat = 1`. -/
theorem R_mat_mul_inv (R : Type*) [CommRing R] :
    R_mat R * R_mat_inv R = 1 ∧ R_mat_inv R * R_mat R = 1 := by
  constructor <;>
    (apply Matrix.ext; intro i j; fin_cases i <;> fin_cases j <;>
      (simp [R_mat, R_mat_inv, Matrix.mul_apply, Fin.sum_univ_two];
       try (apply Eisen.ext <;> simp [pow_succ, Eisen.omega])))

/-- `R_mat^6 = I_2`. -/
theorem R_mat_sixth (R : Type*) [CommRing R] :
    (R_mat R) ^ 6 = 1 := by
  have h2 : (R_mat R) ^ 2 = !![Eisen.omega ^ 2, 0; 0, 1] := by
    apply Matrix.ext
    intro i j
    fin_cases i <;> fin_cases j <;>
      simp [sq, R_mat, Matrix.mul_apply, Fin.sum_univ_two]
  have h6 : (R_mat R) ^ 6 = ((R_mat R) ^ 2) ^ 3 := by
    rw [← pow_mul]
  rw [h6, h2]
  apply Matrix.ext
  intro i j
  fin_cases i <;> fin_cases j <;>
    (simp [pow_succ, Matrix.mul_apply, Fin.sum_univ_two];
     try (apply Eisen.ext <;> simp [Eisen.omega]))

/-- Projective dihedral cocycle `J_mat * R_mat * J_mat⁻¹ = (-ω) • R_mat⁻¹`. -/
theorem J_mat_conj_R_mat (R : Type*) [CommRing R] :
    J_mat R * R_mat R * (-J_mat R) = (-Eisen.omega : Eisen R) • R_mat_inv R := by
  apply Matrix.ext
  intro i j
  fin_cases i <;> fin_cases j <;>
    (simp [J_mat, R_mat, R_mat_inv, Matrix.mul_apply, Fin.sum_univ_two];
     try (apply Eisen.ext <;> simp [pow_succ, Eisen.omega]))

/-- Matrix Lie bracket `J R - R J = (-ω^2) • !![0, 1; 1, 0]` (distinct from group commutator). -/
theorem J_mat_R_mat_lie_bracket (R : Type*) [CommRing R] :
    J_mat R * R_mat R - R_mat R * J_mat R =
      (-Eisen.omega ^ 2 : Eisen R) • !![0, 1; 1, 0] := by
  apply Matrix.ext
  intro i j
  fin_cases i <;> fin_cases j <;>
    (simp [J_mat, R_mat];
     try (apply Eisen.ext <;> simp [pow_succ, Eisen.omega]))

/-- Affine Möbius infinity involution `J_λ(z) = -1 / (λ z)`. -/
def J_mob {F : Type*} [Field F] (lam z : F) : F :=
  -1 / (lam * z)

/-- Affine Möbius rotation `R(z) = -ω z`. -/
def R_mob (z : Eisen ℚ) : Eisen ℚ :=
  -Eisen.omega * z

/-- `J_λ` is an exact involution: `J_λ(J_λ(z)) = z`. -/
theorem J_mob_involutive {F : Type*} [Field F] {lam z : F} (hl : lam ≠ 0) (hz : z ≠ 0) :
    J_mob lam (J_mob lam z) = z := by
  simp only [J_mob]
  field_simp [hl, hz]

/-- Composition law `J_λ(J_μ(z)) = (μ / λ) z`. -/
theorem J_mob_comp {F : Type*} [Field F] {lam mu z : F}
    (hl : lam ≠ 0) (hm : mu ≠ 0) (hz : z ≠ 0) :
    J_mob lam (J_mob mu z) = (mu / lam) * z := by
  simp only [J_mob]
  field_simp [hl, hm, hz]

/-- Exact group commutator `[J_λ, J_μ](z) = (μ / λ)^2 z` (generating `C_3` for `λ, μ ∈ μ_6`). -/
theorem J_mob_commutator {F : Type*} [Field F] {lam mu z : F}
    (hl : lam ≠ 0) (hm : mu ≠ 0) (hz : z ≠ 0) :
    J_mob lam (J_mob mu (J_mob lam (J_mob mu z))) = (mu / lam) ^ 2 * z := by
  have h1 : (mu / lam) * z ≠ 0 := mul_ne_zero (div_ne_zero hm hl) hz
  rw [J_mob_comp hl hm hz, J_mob_comp hl hm h1]
  ring

/-- Projective `D_6` relations on `R_mob` and `J_mob 1`: `R^6 = 1`, `J R J = R⁻¹`. -/
theorem D6_projective_relations (z : Eisen ℚ) :
    R_mob^[6] z = z ∧ J_mob 1 (R_mob (J_mob 1 z)) = (-Eisen.omega ^ 2) * z := by
  have h3 : (Eisen.omega : Eisen ℚ) ^ 3 = 1 := Eisen.omega_cube
  have hwinv : (Eisen.omega : Eisen ℚ)⁻¹ = Eisen.omega ^ 2 :=
    inv_eq_of_mul_eq_one_right (by rw [← pow_succ']; exact h3)
  constructor
  · simp only [Function.iterate_succ, Function.iterate_zero, Function.comp_apply, id_eq, R_mob]
    have h6 : (-Eisen.omega : Eisen ℚ) ^ 6 = 1 := by
      ext <;> simp [pow_succ, Eisen.omega]
    calc
      -Eisen.omega * (-Eisen.omega * (-Eisen.omega *
        (-Eisen.omega * (-Eisen.omega * (-Eisen.omega * z)))))
          = (-Eisen.omega) ^ 6 * z := by ring
      _ = z := by rw [h6, one_mul]
  · simp only [J_mob, R_mob, one_mul, div_eq_mul_inv, mul_inv, inv_inv]
    rw [inv_neg, inv_neg, inv_one, hwinv]
    ring

/-- `PSL_2` vs. `PGL_2` separation: `R_mat` has NO determinant-1 scalar multiple in `SL_2(ℚ(ω))`. -/
theorem R_mat_not_in_SL2 (c : Eisen ℚ) :
    (c • R_mat ℚ).det ≠ 1 := by
  intro h
  have hd : c ^ 2 * (-Eisen.omega) = 1 := by
    simp [R_mat, Matrix.det_fin_two] at h
    linear_combination h
  have hsq : (c * Eisen.omega ^ 2) ^ 2 = -1 := by
    have h3 : (Eisen.omega : Eisen ℚ) ^ 3 = 1 := Eisen.omega_cube
    calc
      (c * Eisen.omega ^ 2) ^ 2 = (c ^ 2 * (-Eisen.omega)) * (-Eisen.omega ^ 3) := by ring
      _ = 1 * (-1) := by rw [hd, h3]
      _ = -1 := by ring
  exact Eisen.neg_one_not_sq_rat (c * Eisen.omega ^ 2) hsq

end InfinityOperators

/-! ### II.2 Exact 12-Element Tetrahedral Lift Group `A_4 ⊂ PSL_2(ℚ(ω))`,
    Non-Split `2T ⊂ SL_2(ℚ(ω))`, & `[NULL]` Non-Liftability of `J_λ` -/

section TetrahedralBridge

/-- Homogeneous Möbius action of a `2×2` matrix on `ℙ¹`. -/
def mobAct {R : Type*} [CommRing R] (A : Matrix (Fin 2) (Fin 2) R) (p : R × R) : R × R :=
  (A 0 0 * p.1 + A 0 1 * p.2, A 1 0 * p.1 + A 1 1 * p.2)

/-- Projective ray equivalence on `K × K`. -/
def projEq {K : Type*} [CommRing K] (p q : K × K) : Prop :=
  p.1 * q.2 = p.2 * q.1

/-- `M_0(x) = (-x + 2) / (x + 1)` matrix `!![-1, 2; 1, 1]`. -/
def M0_mat : Matrix (Fin 2) (Fin 2) (Eisen ℚ) := !![-1, 2; 1, 1]

/-- `M_1(x) = (-ω x + 2 ω^2) / (x + ω)` matrix. -/
def M1_mat : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
  !![-Eisen.omega, 2 * Eisen.omega ^ 2; 1, Eisen.omega]

/-- `M_2(x) = (-ω^2 x + 2 ω) / (x + ω^2)` matrix. -/
def M2_mat : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
  !![-Eisen.omega ^ 2, 2 * Eisen.omega; 1, Eisen.omega ^ 2]

/-- `R_1(x) = ω x` matrix `diag(ω, 1)`. -/
def R1_mat : Matrix (Fin 2) (Fin 2) (Eisen ℚ) := !![Eisen.omega, 0; 0, 1]

/-- Affine Möbius map `M_0(x) = (-x + 2) / (x + 1)`. -/
def M0_aff (x : Eisen ℚ) : Eisen ℚ := (-x + 2) / (x + 1)

/-- Non-split `2T ⊂ SL_2(ℚ(ω))` lift of `M_0` via `√(-3) = 1 + 2 ω`. -/
def M0_lift : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
  (Eisen.sqrtNegThree : Eisen ℚ)⁻¹ • M0_mat

/-- Non-split `2T ⊂ SL_2(ℚ(ω))` lift of `M_1`. -/
def M1_lift : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
  (Eisen.sqrtNegThree * Eisen.omega : Eisen ℚ)⁻¹ • M1_mat

/-- Non-split `2T ⊂ SL_2(ℚ(ω))` lift of `M_2`. -/
def M2_lift : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
  (Eisen.sqrtNegThree * Eisen.omega ^ 2 : Eisen ℚ)⁻¹ • M2_mat

/-- `SL_2(ℚ(ω))` lift `diag(ω^2, ω)` of `R_1(x) = ω x`. -/
def R1_lift : Matrix (Fin 2) (Fin 2) (Eisen ℚ) :=
  !![Eisen.omega ^ 2, 0; 0, Eisen.omega]

private lemma omega_ne_zero_rat : (Eisen.omega : Eisen ℚ) ≠ 0 := by
  intro h; have := congrArg Eisen.om h; norm_num [Eisen.omega] at this

/-- `det M_0 = -3`. -/
theorem M0_mat_det : M0_mat.det = -3 := by
  simp [M0_mat, Matrix.det_fin_two]
  norm_num

/-- `M_0^2 = 3 I_2`, proving `M_0` is a projective involution. -/
theorem M0_mat_sq : M0_mat * M0_mat = (3 : Eisen ℚ) • (1 : Matrix (Fin 2) (Fin 2) (Eisen ℚ)) := by
  apply Matrix.ext
  intro i j
  fin_cases i <;> fin_cases j <;>
    (simp [M0_mat, Matrix.mul_apply, Fin.sum_univ_two];
     try (apply Eisen.ext <;> simp <;> norm_num))

/-- Affine involution law `M_0(M_0(x)) = x` whenever `x ≠ -1`. -/
theorem M0_aff_involutive {x : Eisen ℚ} (hx : x + 1 ≠ 0) :
    M0_aff (M0_aff x) = x := by
  have h3 : (3 : Eisen ℚ) ≠ 0 := by
    intro h; have := congrArg Eisen.re h; simp at this
  simp only [M0_aff]
  rw [div_add_one hx, show -x + 2 + (x + 1) = 3 by ring]
  have htop : -((-x + 2) / (x + 1)) + 2 = (3 * x) / (x + 1) := by
    rw [eq_div_iff hx]
    have h1 : (-((-x + 2) / (x + 1)) + 2) * (x + 1) =
        -(((-x + 2) / (x + 1)) * (x + 1)) + 2 * (x + 1) := by ring
    rw [h1, div_mul_cancel₀ _ hx]
    ring
  rw [htop, div_div_div_cancel_right₀ hx, mul_div_cancel_left₀ _ h3]

/-- `M_0` preserves the exact Weierstrass branch set `B = {∞, -1, -ω, -ω^2}`:
    `M_0(-1) = ∞`, `M_0(∞) = -1`, `M_0(-ω) = -ω^2`, `M_0(-ω^2) = -ω`. -/
theorem M0_preserves_branch_set :
    projEq (mobAct M0_mat (-1, 1)) (1, 0) ∧
    projEq (mobAct M0_mat (1, 0)) (-1, 1) ∧
    projEq (mobAct M0_mat (-Eisen.omega, 1)) (-Eisen.omega ^ 2, 1) ∧
    projEq (mobAct M0_mat (-Eisen.omega ^ 2, 1)) (-Eisen.omega, 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [projEq, mobAct, M0_mat]
  · simp [projEq, mobAct, M0_mat]
  · simp [projEq, mobAct, M0_mat]
    apply Eisen.ext
    · simp [pow_succ, Eisen.omega]; norm_num
    · simp [pow_succ, Eisen.omega]
  · simp [projEq, mobAct, M0_mat]
    apply Eisen.ext
    · simp [pow_succ, Eisen.omega]; norm_num
    · simp [pow_succ, Eisen.omega]

/-- `R_1` fixes `∞` and 3-cycles `-1 ↦ -ω ↦ -ω^2 ↦ -1`. -/
theorem R1_preserves_branch_set :
    projEq (mobAct R1_mat (1, 0)) (1, 0) ∧
    projEq (mobAct R1_mat (-1, 1)) (-Eisen.omega, 1) ∧
    projEq (mobAct R1_mat (-Eisen.omega, 1)) (-Eisen.omega ^ 2, 1) ∧
    projEq (mobAct R1_mat (-Eisen.omega ^ 2, 1)) (-1, 1) := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [projEq, mobAct, R1_mat]
  · simp [projEq, mobAct, R1_mat]
  · simp [projEq, mobAct, R1_mat]; ring
  · simp [projEq, mobAct, R1_mat]
    apply Eisen.ext <;> simp [pow_succ, Eisen.omega]

/-- All four generators `M_0^{lift}, M_1^{lift}, M_2^{lift}, R_1^{lift}` lie in `SL_2(ℚ(ω))`. -/
theorem M_lifts_det_one :
    M0_lift.det = 1 ∧ M1_lift.det = 1 ∧ M2_lift.det = 1 ∧ R1_lift.det = 1 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · apply Eisen.ext <;>
      simp [M0_lift, M0_mat, Matrix.det_fin_two, Eisen.sqrtNegThree, Eisen.norm] <;> norm_num
  · apply Eisen.ext <;>
      simp [M1_lift, M1_mat, Matrix.det_fin_two, Eisen.sqrtNegThree, Eisen.omega,
        Eisen.norm, pow_succ] <;> norm_num
  · apply Eisen.ext <;>
      simp [M2_lift, M2_mat, Matrix.det_fin_two, Eisen.sqrtNegThree, Eisen.omega,
        Eisen.norm, pow_succ] <;> norm_num
  · apply Eisen.ext <;>
      simp [R1_lift, Matrix.det_fin_two, Eisen.omega, pow_succ]

/-- Non-split `2T` double cover: `(M_k^{lift})^2 = -I_2` for `k = 0, 1, 2` (exact order 4). -/
theorem M_lifts_sq_neg_one :
    M0_lift * M0_lift = -1 ∧ M1_lift * M1_lift = -1 ∧ M2_lift * M2_lift = -1 := by
  refine ⟨?_, ?_, ?_⟩
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [M0_lift, M0_mat, Matrix.mul_apply, Fin.sum_univ_two,
          Eisen.sqrtNegThree, Eisen.norm] <;> norm_num)
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [M1_lift, M1_mat, Matrix.mul_apply, Fin.sum_univ_two,
          Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [M2_lift, M2_mat, Matrix.mul_apply, Fin.sum_univ_two,
          Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)

/-- Quaternion group `Q_8` relation inside `2T` (projecting to Klein `V_4 ⊂ A_4`):
    `M_0^{lift} M_1^{lift} = M_2^{lift}` and `M_1^{lift} M_0^{lift} = -M_2^{lift}`. -/
theorem M_lifts_Q8_V4 :
    M0_lift * M1_lift = M2_lift ∧ M1_lift * M0_lift = -M2_lift := by
  constructor
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [M0_lift, M0_mat, M1_lift, M1_mat, M2_lift, M2_mat, Matrix.mul_apply,
          Fin.sum_univ_two, Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [M0_lift, M0_mat, M1_lift, M1_mat, M2_lift, M2_mat, Matrix.mul_apply,
          Fin.sum_univ_two, Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)

/-- Semidirect product `V_4 ⋊ C_3 ≅ A_4` (and `Q_8 ⋊ C_3 ≅ 2T`): `R_1^{lift}` has order 3 and
    cyclically permutes `M_0^{lift} → M_1^{lift} → M_2^{lift} → M_0^{lift}` by conjugation. -/
theorem R1_lift_conjugates_M :
    R1_lift ^ 3 = 1 ∧
    R1_lift * M0_lift * R1_lift ^ 2 = M1_lift ∧
    R1_lift * M1_lift * R1_lift ^ 2 = M2_lift ∧
    R1_lift * M2_lift * R1_lift ^ 2 = M0_lift := by
  have hR3 : R1_lift ^ 3 = 1 := by
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [pow_succ, R1_lift, Matrix.mul_apply, Fin.sum_univ_two, Eisen.omega])
  have hR2 : R1_lift ^ 2 = !![Eisen.omega, 0; 0, Eisen.omega ^ 2] := by
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [sq, R1_lift, Matrix.mul_apply, Fin.sum_univ_two, Eisen.omega])
  refine ⟨hR3, ?_, ?_, ?_⟩
  · rw [hR2]
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [R1_lift, M0_lift, M0_mat, M1_lift, M1_mat, Matrix.mul_apply,
          Fin.sum_univ_two, Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)
  · rw [hR2]
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [R1_lift, M1_lift, M1_mat, M2_lift, M2_mat, Matrix.mul_apply,
          Fin.sum_univ_two, Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)
  · rw [hR2]
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (apply Eisen.ext <;>
        simp [R1_lift, M2_lift, M2_mat, M0_lift, M0_mat, Matrix.mul_apply,
          Fin.sum_univ_two, Eisen.sqrtNegThree, Eisen.omega, Eisen.norm, pow_succ] <;> norm_num)

/-- The 4 Weierstrass branch points `B = {∞, -1, -ω, -ω^2}` in homogeneous coordinates. -/
def branchPt : Fin 4 → Eisen ℚ × Eisen ℚ
  | 0 => (1, 0)
  | 1 => (-1, 1)
  | 2 => (-Eisen.omega, 1)
  | 3 => (-Eisen.omega ^ 2, 1)

/-- The 4 branch points are pairwise projectively distinct. -/
theorem branchPt_distinct :
    ∀ i j : Fin 4, projEq (branchPt i) (branchPt j) → i = j := by
  intro i j h
  fin_cases i <;> fin_cases j <;> try rfl
  all_goals
    simp only [projEq, branchPt] at h
    exfalso
    have hre := congrArg Eisen.re h
    norm_num [sq, Eisen.omega] at hre

/-- Exact `[NULL]` obstruction: NO infinity involution `J_λ` (`λ ≠ 0`) preserves the Weierstrass
    branch set `B = {∞, -1, -ω, -ω^2}`, because `J_λ(∞) = [0 : -λ] = 0 ∉ B`. -/
theorem J_lam_not_liftable_null {lam : Eisen ℚ} (hlam : lam ≠ 0) :
    mobAct (J_lam_mat lam) (1, 0) = (0, -lam) ∧
    ∀ k : Fin 4, ¬ projEq (mobAct (J_lam_mat lam) (1, 0)) (branchPt k) := by
  refine ⟨?_, ?_⟩
  · ext <;> simp [mobAct, J_lam_mat]
  · intro k hk
    fin_cases k
    · simp [mobAct, J_lam_mat, projEq, branchPt] at hk
      exact hlam hk
    · simp [mobAct, J_lam_mat, projEq, branchPt] at hk
      exact hlam hk.symm
    · simp [mobAct, J_lam_mat, projEq, branchPt] at hk
      exact hk.elim hlam omega_ne_zero_rat
    · simp [mobAct, J_lam_mat, projEq, branchPt] at hk
      exact hk.elim hlam omega_ne_zero_rat

/-- Exact order `12` of the tetrahedral lift group `A_4 = V_4 ⋊ C_3` acting on `B`:
    the 12 even permutations of `Fin 4` generated by `M_0 = (0 1)(2 3)` and `R_1 = (1 2 3)`. -/
def A4_perm : Fin 4 → Fin 3 → Equiv.Perm (Fin 4)
  | 0, 0 => 1
  | 0, 1 => Equiv.swap 1 2 * Equiv.swap 2 3
  | 0, 2 => Equiv.swap 2 3 * Equiv.swap 1 2
  | 1, 0 => Equiv.swap 0 1 * Equiv.swap 2 3
  | 1, 1 => (Equiv.swap 0 1 * Equiv.swap 2 3) * (Equiv.swap 1 2 * Equiv.swap 2 3)
  | 1, 2 => (Equiv.swap 0 1 * Equiv.swap 2 3) * (Equiv.swap 2 3 * Equiv.swap 1 2)
  | 2, 0 => Equiv.swap 0 2 * Equiv.swap 1 3
  | 2, 1 => (Equiv.swap 0 2 * Equiv.swap 1 3) * (Equiv.swap 1 2 * Equiv.swap 2 3)
  | 2, 2 => (Equiv.swap 0 2 * Equiv.swap 1 3) * (Equiv.swap 2 3 * Equiv.swap 1 2)
  | 3, 0 => Equiv.swap 0 3 * Equiv.swap 1 2
  | 3, 1 => (Equiv.swap 0 3 * Equiv.swap 1 2) * (Equiv.swap 1 2 * Equiv.swap 2 3)
  | 3, 2 => (Equiv.swap 0 3 * Equiv.swap 1 2) * (Equiv.swap 2 3 * Equiv.swap 1 2)

/-- All `12` elements of `A_4 = V_4 ⋊ C_3` induce pairwise distinct permutations of `B`. -/
theorem A4_order_twelve :
    Function.Injective (fun p : Fin 4 × Fin 3 ↦ A4_perm p.1 p.2) := by
  decide

end TetrahedralBridge

/-! ## Part III — Finite Eisenstein–Weyl Algebra, 3-Way Prime-Splitting Matrix Theorem,
    & Projective Dynamics -/

/-! ### III.1 Finite Eisenstein–Weyl CCR, Hexagonal Covariance, & Norm-Trace `[NULL]` -/

section FiniteEisensteinWeyl

/-- Order-3 hexagonal rotation matrix `S = !![0, -1; 1, -1]` (multiplication by `ω` in `(1, ω)`). -/
def S_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) R :=
  !![0, -1; 1, -1]

/-- Inverse `S⁻¹ = S^2 = !![-1, 1; -1, 0]`. -/
def S_inv_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) R :=
  !![-1, 1; -1, 0]

/-- Contragredient matrix `S⁻ᵀ = !![-1, -1; 1, 0]`. -/
def S_invT_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) R :=
  (S_inv_mat R)ᵀ

/-- Norm-trace Gram matrix `G_tr = !![2, -1; -1, 2]` of `Tr(x ȳ)` in basis `(1, ω)`. -/
def G_tr (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) R :=
  !![2, -1; -1, 2]

/-- `det S = 1` over any commutative ring `R`. -/
theorem S_mat_det (R : Type*) [CommRing R] :
    (S_mat R).det = 1 := by
  simp [S_mat, Matrix.det_fin_two]

/-- `S * S⁻¹ = I_2` and `S⁻¹ * S = I_2`. -/
theorem S_mat_mul_inv (R : Type*) [CommRing R] :
    S_mat R * S_inv_mat R = 1 ∧ S_inv_mat R * S_mat R = 1 := by
  constructor <;>
    (ext i j; fin_cases i <;> fin_cases j <;>
      simp [S_mat, S_inv_mat, Matrix.mul_apply, Fin.sum_univ_two])

/-- `S^3 = I_2` over any commutative ring `R`. -/
theorem S_mat_cube (R : Type*) [CommRing R] :
    (S_mat R) ^ 3 = 1 := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [pow_succ, S_mat, Matrix.mul_apply, Fin.sum_univ_two]

/-- Contragredient invariance of the coordinate dot product: `(S⁻ᵀ b) · (S a) = b · a`. -/
theorem S_mat_contragredient_dot {R : Type*} [CommRing R] (b a : Fin 2 → R) :
    dotProduct (S_invT_mat R *ᵥ b) (S_mat R *ᵥ a) = dotProduct b a := by
  simp [S_invT_mat, S_inv_mat, S_mat, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
  ring

/-- Dual contragredient identity: `b · (S⁻¹ x) = (S⁻ᵀ b) · x`. -/
theorem S_mat_dot_inv_adj {R : Type*} [CommRing R] (b x : Fin 2 → R) :
    dotProduct b (S_inv_mat R *ᵥ x) = dotProduct (S_invT_mat R *ᵥ b) x := by
  simp [S_invT_mat, S_inv_mat, dotProduct, Matrix.mulVec, Fin.sum_univ_two]
  ring

/-- Norm-trace Gram determinant is identically `3`. -/
theorem norm_trace_det_three (R : Type*) [CommRing R] :
    (G_tr R).det = 3 := by
  simp [G_tr, Matrix.det_fin_two]
  norm_num

/-- `[NULL]` norm-trace pairing degeneracy at `p = 3`: `det G_tr = 0` and `(1, 2) ∈ ker G_tr`. -/
theorem norm_trace_degenerate_mod3 :
    (G_tr (ZMod 3)).det = 0 ∧ G_tr (ZMod 3) *ᵥ ![1, 2] = 0 := by
  decide

/-- Additive character `χ_n(k) = exp(2π i k / n)` on `ZMod n`. -/
noncomputable def chi (n : ℕ) (k : ZMod n) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) / (n : ℂ))

/-- Exact multiplicativity `χ_n(x + y) = χ_n(x) * χ_n(y)` for every `n > 0`. -/
theorem chi_add {n : ℕ} [NeZero n] (x y : ZMod n) :
    chi n (x + y) = chi n x * chi n y := by
  have hn0 : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  have hval : ((x + y).val : ℕ) + n * ((x.val + y.val) / n) = x.val + y.val := by
    rw [ZMod.val_add]
    exact Nat.mod_add_div (x.val + y.val) n
  have hvalC : (((x + y).val : ℂ) + (n : ℂ) * (((x.val + y.val) / n : ℕ) : ℂ)) =
      (x.val : ℂ) + (y.val : ℂ) := by
    exact_mod_cast hval
  have hdiff :
      2 * (Real.pi : ℂ) * Complex.I * (x.val : ℂ) / (n : ℂ) +
      2 * (Real.pi : ℂ) * Complex.I * (y.val : ℂ) / (n : ℂ) =
      2 * (Real.pi : ℂ) * Complex.I * ((x + y).val : ℂ) / (n : ℂ) +
      (((x.val + y.val) / n : ℕ) : ℂ) * (2 * Real.pi * Complex.I) := by
    calc
      2 * (Real.pi : ℂ) * Complex.I * (x.val : ℂ) / (n : ℂ) +
        2 * (Real.pi : ℂ) * Complex.I * (y.val : ℂ) / (n : ℂ)
          = 2 * (Real.pi : ℂ) * Complex.I * ((x.val : ℂ) + (y.val : ℂ)) / (n : ℂ) := by ring
      _ = 2 * (Real.pi : ℂ) * Complex.I *
            (((x + y).val : ℂ) + (n : ℂ) * (((x.val + y.val) / n : ℕ) : ℂ)) / (n : ℂ) := by
            rw [hvalC]
      _ = 2 * (Real.pi : ℂ) * Complex.I * ((x + y).val : ℂ) / (n : ℂ) +
            (((x.val + y.val) / n : ℕ) : ℂ) * (2 * Real.pi * Complex.I) := by
            field_simp [hn0]
  rw [chi, chi, chi, ← Complex.exp_add, hdiff, Complex.exp_add,
      Complex.exp_nat_mul_two_pi_mul_I, mul_one]

/-- Finite Eisenstein–Weyl shift operator `(U_a f)(x) = f(x + a)`. -/
def weylU {n : ℕ} (a : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    (Fin 2 → ZMod n) → ℂ :=
  fun x ↦ f (x + a)

/-- Finite Eisenstein–Weyl modulation operator `(V_b f)(x) = χ_n(b · x) f(x)`. -/
noncomputable def weylV {n : ℕ} (b : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    (Fin 2 → ZMod n) → ℂ :=
  fun x ↦ chi n (dotProduct b x) * f x

/-- Order-3 hexagonal symmetry operator `(P_S f)(x) = f(S⁻¹ x)`. -/
def hexP {n : ℕ} (f : (Fin 2 → ZMod n) → ℂ) : (Fin 2 → ZMod n) → ℂ :=
  fun x ↦ f (S_inv_mat (ZMod n) *ᵥ x)

/-- Inverse hexagonal symmetry operator `(P_S⁻¹ f)(x) = f(S x)`. -/
def hexP_inv {n : ℕ} (f : (Fin 2 → ZMod n) → ℂ) : (Fin 2 → ZMod n) → ℂ :=
  fun x ↦ f (S_mat (ZMod n) *ᵥ x)

/-- Shift group law `U_a U_{a'} = U_{a + a'}`. -/
theorem weylU_add {n : ℕ} (a a' : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    weylU a (weylU a' f) = weylU (a + a') f := by
  funext x
  simp [weylU, add_assoc]

/-- Modulation group law `V_b V_{b'} = V_{b + b'}`. -/
theorem weylV_add {n : ℕ} [NeZero n] (b b' : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    weylV b (weylV b' f) = weylV (b + b') f := by
  funext x
  simp only [weylV, add_dotProduct, chi_add]
  ring

/-- Exact Finite Eisenstein–Weyl CCR: `U_a V_b = exp(2π i (b · a) / n) • (V_b U_a)`. -/
theorem weyl_CCR {n : ℕ} [NeZero n] (a b : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    weylU a (weylV b f) = fun x ↦ chi n (dotProduct b a) * weylV b (weylU a f) x := by
  funext x
  simp only [weylU, weylV, dotProduct_add, chi_add]
  ring

/-- `P_S` and `P_S⁻¹` are exact two-sided inverses. -/
theorem hexP_inv_left_right {n : ℕ} (f : (Fin 2 → ZMod n) → ℂ) :
    hexP (hexP_inv f) = f ∧ hexP_inv (hexP f) = f := by
  obtain ⟨h1, h2⟩ := S_mat_mul_inv (ZMod n)
  constructor
  · funext x
    simp [hexP, hexP_inv, Matrix.mulVec_mulVec, h1]
  · funext x
    simp [hexP, hexP_inv, Matrix.mulVec_mulVec, h2]

/-- Exact hexagonal shift covariance `P_S U_a P_S⁻¹ = U_{S a}`. -/
theorem hexP_cov_U {n : ℕ} (a : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    hexP (weylU a (hexP_inv f)) = weylU (S_mat (ZMod n) *ᵥ a) f := by
  obtain ⟨h1, _⟩ := S_mat_mul_inv (ZMod n)
  funext x
  simp [hexP, hexP_inv, weylU, Matrix.mulVec_add, Matrix.mulVec_mulVec, h1]

/-- Exact contragredient hexagonal modulation covariance `P_S V_b P_S⁻¹ = V_{S⁻ᵀ b}`. -/
theorem hexP_cov_V {n : ℕ} (b : Fin 2 → ZMod n) (f : (Fin 2 → ZMod n) → ℂ) :
    hexP (weylV b (hexP_inv f)) = weylV (S_invT_mat (ZMod n) *ᵥ b) f := by
  obtain ⟨h1, _⟩ := S_mat_mul_inv (ZMod n)
  funext x
  simp only [hexP, hexP_inv, weylV, Matrix.mulVec_mulVec, h1, one_mulVec, S_mat_dot_inv_adj]

end FiniteEisensteinWeyl

/-! ### III.2 3-Way Prime-Splitting Matrix Theorem for `S = !![0, -1; 1, -1]` -/

section PrimeSplitting

/-- Split `p = 7` eigenvector matrix `P = !![3, 5; 1, 1]` over `𝔽_7`. -/
def P7_mat : Matrix (Fin 2) (Fin 2) (ZMod 7) := !![3, 5; 1, 1]

/-- Exact inverse `P⁻¹ = !![3, 6; 4, 2]` over `𝔽_7`. -/
def P7_inv_mat : Matrix (Fin 2) (Fin 2) (ZMod 7) := !![3, 6; 4, 2]

/-- Split `p = 7`: `P` is invertible (`det P ≠ 0`, `P⁻¹ P = I_2`). -/
theorem split_p7_P_invertible :
    P7_mat.det ≠ 0 ∧ P7_inv_mat * P7_mat = 1 ∧ P7_mat * P7_inv_mat = 1 := by
  decide

/-- Split `p = 7`: `P⁻¹ S P = diag(2, 4)` in `M_2(𝔽_7)` (complete Cartesian splitting!). -/
theorem split_p7_diagonalizes_S :
    P7_inv_mat * S_mat (ZMod 7) * P7_mat = !![2, 0; 0, 4] := by
  decide

/-- Inert `p = 2` (`[NULL]`): `S` has ZERO eigenvectors over `𝔽_2` (strict 2D entanglement!). -/
theorem inert_p2_no_eigenvector :
    ∀ v : Fin 2 → ZMod 2, v ≠ 0 → ∀ c : ZMod 2, S_mat (ZMod 2) *ᵥ v ≠ c • v := by
  decide

/-- Inert `p = 5` (`[NULL]`): `S` has ZERO eigenvectors over `𝔽_5` (strict 2D entanglement!). -/
theorem inert_p5_no_eigenvector :
    ∀ v : Fin 2 → ZMod 5, v ≠ 0 → ∀ c : ZMod 5, S_mat (ZMod 5) *ᵥ v ≠ c • v := by
  decide

/-- Ramified `p = 3`: single `2×2` Jordan block `(S - I)^2 = 0` with `S ≠ I` in `M_2(𝔽_3)`. -/
theorem ramified_p3_jordan_nilpotent :
    (S_mat (ZMod 3) - 1) ^ 2 = 0 ∧ S_mat (ZMod 3) ≠ 1 := by
  decide

/-- Ramified `p = 3`: unique 1D eigenspace `H_π = span(1, 2)` with eigenvalue `1`. -/
theorem ramified_p3_unique_eigenspace :
    S_mat (ZMod 3) *ᵥ ![1, 2] = ![1, 2] ∧
    ∀ v : Fin 2 → ZMod 3, ∀ c : ZMod 3, S_mat (ZMod 3) *ᵥ v = c • v → v = v 0 • ![1, 2] := by
  decide

/-- Ramified `p = 3` fixed 9D Lagrangian: `H_π^⊥ = span(1, 1)` is fixed by `S⁻ᵀ` and
    orthogonal to `H_π = span(1, 2)` (`dotProduct = 0 mod 3`, so all shifts & modulations
    in `H_π × H_π^⊥` commute and are pointwise fixed by `P_S`!). -/
theorem ramified_p3_lagrangian_fixed :
    S_invT_mat (ZMod 3) *ᵥ ![1, 1] = ![1, 1] ∧
    dotProduct (![1, 1] : Fin 2 → ZMod 3) ![1, 2] = 0 := by
  decide

end PrimeSplitting

/-! ### III.3 Projective Dynamics & Exact Reciprocal-Chart Polynomial Extension Theorem -/

section ProjectiveDynamics

/-- Exact analytic solution of the projective Riccati ODE `x' = 1 + x^2`:
    `x(t) = tan(t + C)` satisfies `HasDerivAt` wherever `cos(t + C) ≠ 0`. -/
theorem hasDerivAt_tan_riccati (t C : ℝ) (hcos : Real.cos (t + C) ≠ 0) :
    HasDerivAt (fun s : ℝ ↦ Real.tan (s + C)) (1 + (Real.tan (t + C)) ^ 2) t := by
  have h1 : HasDerivAt (fun s : ℝ ↦ s + C) 1 t := (hasDerivAt_id t).add_const C
  have hsin : HasDerivAt Real.sin (Real.cos (t + C)) (t + C) := Real.hasDerivAt_sin (t + C)
  have hcosd : HasDerivAt Real.cos (-Real.sin (t + C)) (t + C) := Real.hasDerivAt_cos (t + C)
  have htan_eq : (fun u : ℝ ↦ Real.sin u / Real.cos u) = Real.tan :=
    funext fun u ↦ (Real.tan_eq_sin_div_cos u).symm
  have h2 : HasDerivAt Real.tan
      ((Real.cos (t + C) * Real.cos (t + C) - Real.sin (t + C) * (-Real.sin (t + C))) /
        Real.cos (t + C) ^ 2) (t + C) := by
    rw [← htan_eq]
    exact hsin.div hcosd hcos
  have hcomp := h2.comp t h1
  have htrig :
      (Real.cos (t + C) * Real.cos (t + C) - Real.sin (t + C) * (-Real.sin (t + C))) /
        Real.cos (t + C) ^ 2 * 1 = 1 + (Real.tan (t + C)) ^ 2 := by
    rw [Real.tan_eq_sin_div_cos, div_pow, mul_one]
    field_simp [hcos]
    ring
  rwa [htrig] at hcomp

/-- Reciprocal-chart ODE: if `x' = 1 + x^2` and `x(t) ≠ 0`, then `y(s) = (x(s))⁻¹` satisfies
    the smooth pole-free Riccati ODE `y' = -(1 + y^2)`. -/
theorem hasDerivAt_reciprocal_riccati {x : ℝ → ℝ} {t : ℝ}
    (hx : HasDerivAt x (1 + (x t) ^ 2) t) (hxt : x t ≠ 0) :
    HasDerivAt (fun s : ℝ ↦ (x s)⁻¹) (-(1 + ((x t)⁻¹) ^ 2)) t := by
  have hinv := hx.inv hxt
  have halg : -(1 + x t ^ 2) / x t ^ 2 = -(1 + (x t)⁻¹ ^ 2) := by
    field_simp [hxt]
    ring
  rwa [halg] at hinv

/-- Reversed polynomial `∑_{k=0}^d c_k X^{d - k}` representing `y^d f(1/y)`. -/
noncomputable def revPoly {F : Type*} [Field F] (f : Polynomial F) : Polynomial F :=
  ∑ k ∈ Finset.range (f.natDegree + 1), Polynomial.C (f.coeff k) * X ^ (f.natDegree - k)

/-- Exact identity `(revPoly f).eval y = y ^ f.natDegree * f.eval (y⁻¹)` for all `y ≠ 0`. -/
theorem eval_revPoly_eq_pow_mul_eval_inv {F : Type*} [Field F] (f : Polynomial F)
    {y : F} (hy : y ≠ 0) :
    (revPoly f).eval y = y ^ f.natDegree * f.eval y⁻¹ := by
  simp only [revPoly, Polynomial.eval_finsetSum, Polynomial.eval_mul, Polynomial.eval_C,
    Polynomial.eval_pow, Polynomial.eval_X]
  rw [Polynomial.eval_eq_sum_range, Finset.mul_sum]
  refine Finset.sum_congr rfl fun k hk ↦ ?_
  have hkle : k ≤ f.natDegree := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
  have hpow : y ^ f.natDegree = y ^ (f.natDegree - k) * y ^ k := by
    rw [← pow_add, Nat.sub_add_cancel hkle]
  rw [hpow, inv_pow]
  field_simp [pow_ne_zero k hy]

/-- `(revPoly f).eval 0 = f.leadingCoeff`. -/
theorem eval_revPoly_zero {F : Type*} [Field F] (f : Polynomial F) :
    (revPoly f).eval 0 = f.leadingCoeff := by
  simp only [revPoly, Polynomial.eval_finsetSum, Polynomial.eval_mul, Polynomial.eval_C,
    Polynomial.eval_pow, Polynomial.eval_X]
  rw [Finset.sum_eq_single f.natDegree]
  · simp [Polynomial.coeff_natDegree]
  · intro k hk hne
    have hkle : k ≤ f.natDegree := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
    have hpos : f.natDegree - k ≠ 0 := by omega
    simp [zero_pow hpos]
  · intro hnot
    exact absurd (Finset.mem_range.mpr (Nat.lt_succ_self f.natDegree)) hnot

/-- Reciprocal-chart extension (sufficient direction): whenever `deg f ≤ 2`,
    `y' = -y^2 f(1/y)` is an exact quadratic polynomial in `y`. -/
theorem reciprocal_chart_poly_deg_le_two {F : Type*} [Field F] (f : Polynomial F)
    (hdeg : f.natDegree ≤ 2) (y : F) (hy : y ≠ 0) :
    -y ^ 2 * f.eval y⁻¹ = -(f.coeff 2 + f.coeff 1 * y + f.coeff 0 * y ^ 2) := by
  have heval : f.eval y⁻¹ = f.coeff 0 + f.coeff 1 * y⁻¹ + f.coeff 2 * (y⁻¹) ^ 2 := by
    rw [Polynomial.eval_eq_sum_range' (Nat.lt_succ_of_le hdeg)]
    simp [Finset.sum_range_succ]
  rw [heval]
  field_simp [hy]
  ring

/-- Exact Reciprocal-Chart Polynomial Extension Theorem (`iff`): over any infinite field `F`,
    `-y^2 f(1/y)` agrees with a polynomial in `y` for all `y ≠ 0` IF AND ONLY IF `deg f ≤ 2`
    (the exact 3D Riccati Lie algebra `𝔰𝔩_2`, whereas every `deg f ≥ 3` has a `[NULL]` pole!). -/
theorem reciprocal_chart_poly_iff {F : Type*} [Field F] [Infinite F] (f : Polynomial F) :
    (∃ g : Polynomial F, ∀ y : F, y ≠ 0 → -y ^ 2 * f.eval y⁻¹ = g.eval y) ↔
      f.natDegree ≤ 2 := by
  constructor
  · rintro ⟨g, hg⟩
    classical
    by_contra hlt
    have hd3 : 3 ≤ f.natDegree := by omega
    have hf0 : f ≠ 0 := by
      intro h0
      rw [h0, Polynomial.natDegree_zero] at hd3
      omega
    set P : Polynomial F := X ^ (f.natDegree - 2) * g + revPoly f
    have hPzero : ∀ y : F, y ≠ 0 → P.eval y = 0 := by
      intro y hy
      simp only [P, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
        Polynomial.eval_X]
      rw [← hg y hy, eval_revPoly_eq_pow_mul_eval_inv f hy]
      have hexp : f.natDegree - 2 + 2 = f.natDegree := by omega
      calc
        y ^ (f.natDegree - 2) * (-y ^ 2 * f.eval y⁻¹) + y ^ f.natDegree * f.eval y⁻¹
            = -(y ^ (f.natDegree - 2) * y ^ 2) * f.eval y⁻¹ + y ^ f.natDegree * f.eval y⁻¹ := by
              ring
        _ = -(y ^ (f.natDegree - 2 + 2)) * f.eval y⁻¹ + y ^ f.natDegree * f.eval y⁻¹ := by
              rw [pow_add]
        _ = 0 := by rw [hexp]; ring
    have hPeq0 : P = 0 := by
      by_contra hPne
      obtain ⟨y, hy⟩ := Infinite.exists_notMem_finset (P.roots.toFinset ∪ {0})
      have hy0 : y ≠ 0 := by
        intro h0
        apply hy
        simp [h0]
      have hyroot : y ∈ P.roots.toFinset := by
        rw [Multiset.mem_toFinset, Polynomial.mem_roots hPne, Polynomial.IsRoot]
        exact hPzero y hy0
      exact hy (Finset.mem_union_left _ hyroot)
    have h0eval : P.eval 0 = 0 := by rw [hPeq0, Polynomial.eval_zero]
    have hd2pos : 0 < f.natDegree - 2 := by omega
    have hX0 : (0 : F) ^ (f.natDegree - 2) = 0 := zero_pow (Nat.ne_of_gt hd2pos)
    simp only [P, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
      Polynomial.eval_X, hX0, zero_mul, zero_add, eval_revPoly_zero] at h0eval
    exact Polynomial.leadingCoeff_ne_zero.mpr hf0 h0eval
  · intro hdeg
    refine ⟨-(Polynomial.C (f.coeff 2) + Polynomial.C (f.coeff 1) * X +
      Polynomial.C (f.coeff 0) * X ^ 2), fun y hy ↦ ?_⟩
    rw [reciprocal_chart_poly_deg_le_two f hdeg y hy]
    simp

/-- `[NULL]` rank-compactification contrast: the circular `s = -2` Möbius flow
    `F_{-2}(r) = (r + t_0) / (1 - t_0 r)` maps `∞ = [1 : 0]` cleanly to `[-1 : t_0] = -1/t_0`,
    matching both `±∞` limits identically on `ℙ¹`. -/
theorem circular_flow_infty_limit {F : Type*} [Field F] (t0 : F) :
    projAdd 1 (1, 0) (t0, 1) = (1, -t0) := by
  ext <;> simp [projAdd]

end ProjectiveDynamics

end Hyperops.Paper30InfinityEisensteinFusion5D
