/-
# Paper 31: Swappable Tiling & Simplex Cores for the Triple Fusion (`ℤ[ζ_5]` Penrose
  Quasicrystal, `ℍℙ¹ ≅ S⁴` Hurwitz/Icosian Quaternions, Klein Quartic `𝒪_{2,3,7}` at
  `p = 7`, & the Unimodular `E_8` Self-Dual Finite Weyl Algebra) in `ℳ_5`

Machine-checked Lean 4 formalization of the unconditional theorems in
`swappable_tiling_cores_triple_fusion_5d.md`:
- Part I: Computable 4D Penrose cyclotomic ring `Cyc5 R` (`R[ζ_5] / (Φ_5)`), Galois group
  `C_4`, multiplicative norm, `Field (Cyc5 ℚ)`, global pole-free theorem for `λ ∈ μ_5`,
  exact order-20 dihedral infinity group `D_10` with derived subgroup `C_5`, matrix cocycle
  `J_M R_M J_M⁻¹ = (-ζ_5) R_M⁻¹`, `R_5 ∉ PSL_2(ℚ(ζ_5))`, complete `p mod 20` finite and
  `p`-adic pole-free classification (`p = 2` mod-4 non-square & Artin–Schreier `C_17`,
  odd inert `p = 3, 7` bare `[NULL]` & Universal Inert Restoration `λ = 1 - ζ_5`, ramified
  `p = 5` `λ = 2`, 2-way split `p = 19`, 4-way split `p = 11` bare pole-free & `p = 41`
  `λ = 3`), and the 4-Way Penrose–Weyl Companion Matrix Theorem for `S_5` on `(ℤ/pℤ)^4`
  (split `p = 11` diagonalization, 2-way `p = 19` irreducible quadratics, inert `p = 2, 3`
  `[NULL]` zero 1D/2D invariant subspaces, ramified `p = 5` length-4 Jordan block, 4-step
  flag, 25D fixed abelian `𝒜_fix`, and 625D maximal Lagrangian `𝒜_Lag`).
- Part II: Computable non-commutative quaternion ring `Quat R` and `DivisionRing (Quat ℚ)`,
  exact `Sp(2)` Cartan polar factorization `M(a) M(b) = M(a ⊕_ℍ b) diag(1 - a b̄, 1 - ā b)`,
  square-root-free `Spin(4)` holonomy `gyr_ℍ[a,b](w) = (1 - a b̄) w (1 - b̄ a) / |1 - a b̄|²`,
  gyrocommutativity, left cancellation, left gyroassociativity, left loop property,
  equatorial antipodal witness `i ⊕_ℍ j = j, j ⊕_ℍ j = ∞`, order-2 infinity rules with
  non-commutative asymmetry, Unique `p = 2` Division-Quaternion Theorem (mod-8 anisotropy
  vs. universal odd-prime splitting `x^2 + y^2 = -1` & explicit `p = 3, 5, 7, 11` zero
  divisors), exact 24-unit Hurwitz group `2T`, and Icosian `2I` `(2, 3, 5)` presentation
  over `ℤ[φ]`.
- Part III: Klein Quartic cubic ring `KleinCubic R` (`η^3 + η^2 - 2η - 1 = 0`), Eisenstein
  `ε = η - 2` mod-7 nilpotency, trace-pairing `[NULL]` (`det = 49`), order-21 Jordan block
  `S_η`, `PSL_2(𝔽_7)` `(2, 3, 7)` generators, faithful self-dual `Sym^2` preserving
  `G_disc`; universal `A_d` Gram determinant `det G_{A_d} = d + 1` for all `d` and exact
  `[NULL]` degeneracy kernel whenever `gcd(n, d + 1) > 1`; Unimodular `E_8` Self-Dual
  Finite Weyl Theorem (explicit integer `G_{E_8}⁻¹`, `L D Lᵀ` proof of `det G_{E_8} = 1`,
  universal non-degeneracy for all `n ≥ 2`, all 8 simple reflections `R_k^2 = 1`,
  `det R_k = -1`, `R_kᵀ G_{E_8} R_k = G_{E_8}`, 100% self-dual `W(E_8)` Weyl covariance
  with zero contragredient `w⁻ᵀ` for all `n ≥ 2`, and exact Arf-0 `E_8 / 2 E_8` orbit
  count `1 + 135 + 120 = 256` with `R_k`-invariance of `q_{E_8}`).

Zero `sorry`s, zero custom axioms, zero warnings, zero `Lean.ofReduceBool`.
-/
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Paper31SwappableCoresE8Weyl5D

open Matrix BigOperators

/-! ## Part I — 4D Penrose Quasicrystal Core `ℤ[ζ_5]` & 4-Way Prime-Splitting
    Weyl Algebra -/

/-! ### I.1 Computable Cyclotomic Ring `Cyc5 R` (`R[ζ_5] / (Φ_5)`) -/

/-- Exact 5th cyclotomic ring `R[ζ_5] / (Φ_5)`, with `⟨c0, c1, c2, c3⟩` representing
    `c0 + c1 ζ_5 + c2 ζ_5^2 + c3 ζ_5^3`. -/
@[ext]
structure Cyc5 (R : Type*) where
  c0 : R
  c1 : R
  c2 : R
  c3 : R
  deriving DecidableEq, Repr

namespace Cyc5

section CommRingInstance

variable {R : Type*} [CommRing R]

instance : Zero (Cyc5 R) := ⟨⟨0, 0, 0, 0⟩⟩
instance : One (Cyc5 R) := ⟨⟨1, 0, 0, 0⟩⟩
instance : Add (Cyc5 R) :=
  ⟨fun a b ↦ ⟨a.c0 + b.c0, a.c1 + b.c1, a.c2 + b.c2, a.c3 + b.c3⟩⟩
instance : Neg (Cyc5 R) :=
  ⟨fun a ↦ ⟨-a.c0, -a.c1, -a.c2, -a.c3⟩⟩
instance : Sub (Cyc5 R) :=
  ⟨fun a b ↦ ⟨a.c0 - b.c0, a.c1 - b.c1, a.c2 - b.c2, a.c3 - b.c3⟩⟩
instance : Mul (Cyc5 R) :=
  ⟨fun a b ↦
    let p4 := a.c1 * b.c3 + a.c2 * b.c2 + a.c3 * b.c1
    ⟨a.c0 * b.c0 - p4 + (a.c2 * b.c3 + a.c3 * b.c2),
     (a.c0 * b.c1 + a.c1 * b.c0) - p4 + a.c3 * b.c3,
     (a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0) - p4,
     (a.c0 * b.c3 + a.c1 * b.c2 + a.c2 * b.c1 + a.c3 * b.c0) - p4⟩⟩
instance : NatCast (Cyc5 R) := ⟨fun n ↦ ⟨n, 0, 0, 0⟩⟩
instance : IntCast (Cyc5 R) := ⟨fun n ↦ ⟨n, 0, 0, 0⟩⟩

@[simp] lemma zero_c0 : (0 : Cyc5 R).c0 = 0 := rfl
@[simp] lemma zero_c1 : (0 : Cyc5 R).c1 = 0 := rfl
@[simp] lemma zero_c2 : (0 : Cyc5 R).c2 = 0 := rfl
@[simp] lemma zero_c3 : (0 : Cyc5 R).c3 = 0 := rfl
@[simp] lemma one_c0 : (1 : Cyc5 R).c0 = 1 := rfl
@[simp] lemma one_c1 : (1 : Cyc5 R).c1 = 0 := rfl
@[simp] lemma one_c2 : (1 : Cyc5 R).c2 = 0 := rfl
@[simp] lemma one_c3 : (1 : Cyc5 R).c3 = 0 := rfl
@[simp] lemma add_c0 (a b : Cyc5 R) : (a + b).c0 = a.c0 + b.c0 := rfl
@[simp] lemma add_c1 (a b : Cyc5 R) : (a + b).c1 = a.c1 + b.c1 := rfl
@[simp] lemma add_c2 (a b : Cyc5 R) : (a + b).c2 = a.c2 + b.c2 := rfl
@[simp] lemma add_c3 (a b : Cyc5 R) : (a + b).c3 = a.c3 + b.c3 := rfl
@[simp] lemma neg_c0 (a : Cyc5 R) : (-a).c0 = -a.c0 := rfl
@[simp] lemma neg_c1 (a : Cyc5 R) : (-a).c1 = -a.c1 := rfl
@[simp] lemma neg_c2 (a : Cyc5 R) : (-a).c2 = -a.c2 := rfl
@[simp] lemma neg_c3 (a : Cyc5 R) : (-a).c3 = -a.c3 := rfl
@[simp] lemma sub_c0 (a b : Cyc5 R) : (a - b).c0 = a.c0 - b.c0 := rfl
@[simp] lemma sub_c1 (a b : Cyc5 R) : (a - b).c1 = a.c1 - b.c1 := rfl
@[simp] lemma sub_c2 (a b : Cyc5 R) : (a - b).c2 = a.c2 - b.c2 := rfl
@[simp] lemma sub_c3 (a b : Cyc5 R) : (a - b).c3 = a.c3 - b.c3 := rfl
@[simp] lemma mul_c0 (a b : Cyc5 R) :
    (a * b).c0 = a.c0 * b.c0 - (a.c1 * b.c3 + a.c2 * b.c2 + a.c3 * b.c1) +
      (a.c2 * b.c3 + a.c3 * b.c2) := rfl
@[simp] lemma mul_c1 (a b : Cyc5 R) :
    (a * b).c1 = (a.c0 * b.c1 + a.c1 * b.c0) - (a.c1 * b.c3 + a.c2 * b.c2 + a.c3 * b.c1) +
      a.c3 * b.c3 := rfl
@[simp] lemma mul_c2 (a b : Cyc5 R) :
    (a * b).c2 = (a.c0 * b.c2 + a.c1 * b.c1 + a.c2 * b.c0) -
      (a.c1 * b.c3 + a.c2 * b.c2 + a.c3 * b.c1) := rfl
@[simp] lemma mul_c3 (a b : Cyc5 R) :
    (a * b).c3 = (a.c0 * b.c3 + a.c1 * b.c2 + a.c2 * b.c1 + a.c3 * b.c0) -
      (a.c1 * b.c3 + a.c2 * b.c2 + a.c3 * b.c1) := rfl
@[simp] lemma natCast_c0 (n : ℕ) : (n : Cyc5 R).c0 = n := rfl
@[simp] lemma natCast_c1 (n : ℕ) : (n : Cyc5 R).c1 = 0 := rfl
@[simp] lemma natCast_c2 (n : ℕ) : (n : Cyc5 R).c2 = 0 := rfl
@[simp] lemma natCast_c3 (n : ℕ) : (n : Cyc5 R).c3 = 0 := rfl
@[simp] lemma intCast_c0 (n : ℤ) : (n : Cyc5 R).c0 = n := rfl
@[simp] lemma intCast_c1 (n : ℤ) : (n : Cyc5 R).c1 = 0 := rfl
@[simp] lemma intCast_c2 (n : ℤ) : (n : Cyc5 R).c2 = 0 := rfl
@[simp] lemma intCast_c3 (n : ℤ) : (n : Cyc5 R).c3 = 0 := rfl
@[simp] lemma two_c0 : (2 : Cyc5 R).c0 = 2 := by change ((2 : ℕ) : R) = 2; norm_num
@[simp] lemma two_c1 : (2 : Cyc5 R).c1 = 0 := rfl
@[simp] lemma two_c2 : (2 : Cyc5 R).c2 = 0 := rfl
@[simp] lemma two_c3 : (2 : Cyc5 R).c3 = 0 := rfl

instance : CommRing (Cyc5 R) where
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

/-- Base ring embedding `r ↦ ⟨r, 0, 0, 0⟩`. -/
def ofBase (r : R) : Cyc5 R := ⟨r, 0, 0, 0⟩

/-- Primitive 5th root of unity `ζ_5 = ⟨0, 1, 0, 0⟩`. -/
def zeta : Cyc5 R := ⟨0, 1, 0, 0⟩

/-- Explicit `√5 = 1 + 2 ζ_5^2 + 2 ζ_5^3` inside `ℤ[ζ_5]`. -/
def sqrtFive : Cyc5 R := ⟨1, 0, 2, 2⟩

/-- Generator `σ_2 : ζ_5 ↦ ζ_5^2` of `Gal(ℚ(ζ_5)/ℚ) ≅ C_4`. -/
def sigma2 (z : Cyc5 R) : Cyc5 R :=
  ⟨z.c0 - z.c2, z.c3 - z.c2, z.c1 - z.c2, -z.c2⟩

/-- Complex conjugation `σ_4 : ζ_5 ↦ ζ_5^4 = -1 - ζ_5 - ζ_5^2 - ζ_5^3`. -/
def conj (z : Cyc5 R) : Cyc5 R :=
  ⟨z.c0 - z.c1, -z.c1, z.c3 - z.c1, z.c2 - z.c1⟩

/-- Galois product of the three non-trivial conjugates `σ_2(z) * conj(z) * σ_2(conj(z))`. -/
def adjugate (z : Cyc5 R) : Cyc5 R :=
  sigma2 z * conj z * sigma2 (conj z)

/-- Cyclotomic norm `N_{K_5/ℚ}(z) = (z * σ_2(z) * conj(z) * σ_3(z)).c0`. -/
def norm (z : Cyc5 R) : R :=
  let u := z * conj z
  u.c0 ^ 2 - u.c0 * u.c2 - u.c2 ^ 2

@[simp] lemma ofBase_mul (r s : R) : ofBase r * ofBase s = ofBase (r * s) := by
  ext <;> simp [ofBase]

/-- Cyclotomic minimal polynomial `Φ_5(ζ_5) = ζ_5^4 + ζ_5^3 + ζ_5^2 + ζ_5 + 1 = 0`. -/
theorem zeta_Phi5 :
    (zeta : Cyc5 R) ^ 4 + zeta ^ 3 + zeta ^ 2 + zeta + 1 = 0 := by
  ext <;> simp [pow_succ, zeta]

/-- Exact 5th root of unity relation `ζ_5^5 = 1`. -/
theorem zeta_fifth : (zeta : Cyc5 R) ^ 5 = 1 := by
  ext <;> simp [pow_succ, zeta]

/-- `(-ζ_5)^10 = 1` over any commutative ring `R`. -/
theorem neg_zeta_tenth : (-zeta : Cyc5 R) ^ 10 = 1 := by
  have h5 : (-zeta : Cyc5 R) ^ 5 = -1 := by
    ext <;> simp [pow_succ, zeta]
  rw [show (10 : ℕ) = 5 * 2 by rfl, pow_mul, h5]
  ring

/-- `√5` identity `(1 + 2 ζ_5^2 + 2 ζ_5^3)^2 = 5` over every commutative ring `R`. -/
theorem sqrtFive_sq : (sqrtFive : Cyc5 R) ^ 2 = ofBase 5 := by
  ext <;> simp [sq, sqrtFive, ofBase] <;> ring

/-- Galois generator `σ_2` is multiplicative. -/
theorem sigma2_mul (z w : Cyc5 R) : sigma2 (z * w) = sigma2 z * sigma2 w := by
  ext <;> simp [sigma2] <;> ring

/-- `σ_2^2 = conj` (complex conjugation is the unique order-2 Galois automorphism). -/
theorem sigma2_sq_eq_conj (z : Cyc5 R) : sigma2 (sigma2 z) = conj z := by
  ext <;> (simp [sigma2, conj]; try ring)

/-- Complex conjugation `conj` is an involution. -/
theorem conj_involutive (z : Cyc5 R) : conj (conj z) = z := by
  ext <;> simp [conj]

/-- Complex conjugation `conj` is multiplicative. -/
theorem conj_mul (z w : Cyc5 R) : conj (z * w) = conj z * conj w := by
  ext <;> simp [conj] <;> ring

/-- `σ_2` has exact order dividing 4: `σ_2^4(z) = z`. -/
theorem sigma2_fourth (z : Cyc5 R) : sigma2 (sigma2 (sigma2 (sigma2 z))) = z := by
  rw [sigma2_sq_eq_conj, sigma2_sq_eq_conj, conj_involutive]

/-- `z * conj(z)` lies in the real quadratic subfield `R[ζ_5^2 + ζ_5^3]`. -/
theorem mul_conj_real_form (z : Cyc5 R) :
    (z * conj z).c1 = 0 ∧ (z * conj z).c3 = (z * conj z).c2 := by
  constructor <;> simp [conj] <;> ring

/-- Exact Galois norm identity `z * adjugate(z) = ofBase (norm z)`. -/
theorem mul_adjugate_eq_ofBase_norm (z : Cyc5 R) :
    z * adjugate z = ofBase (norm z) := by
  have h1 : z * adjugate z = (z * conj z) * sigma2 (z * conj z) := by
    simp only [adjugate, sigma2_mul]
    ring
  rw [h1]
  obtain ⟨h1c, h3c⟩ := mul_conj_real_form z
  set u := z * conj z
  have hu : u = ⟨u.c0, 0, u.c2, u.c2⟩ := by
    ext <;> simp [h1c, h3c]
  change u * sigma2 u = ofBase (u.c0 ^ 2 - u.c0 * u.c2 - u.c2 ^ 2)
  rw [hu]
  ext <;> simp [sigma2, ofBase] <;> ring

/-- Multiplicativity of the cyclotomic norm: `N(z w) = N(z) N(w)`. -/
theorem norm_mul (z w : Cyc5 R) : norm (z * w) = norm z * norm w := by
  have h1 : (z * w) * adjugate (z * w) = ofBase (norm (z * w)) :=
    mul_adjugate_eq_ofBase_norm (z * w)
  have hadj : adjugate (z * w) = adjugate z * adjugate w := by
    simp only [adjugate, conj_mul, sigma2_mul]
    ring
  have h2 : (z * w) * adjugate (z * w) = ofBase (norm z * norm w) := by
    calc
      (z * w) * adjugate (z * w)
          = (z * adjugate z) * (w * adjugate w) := by rw [hadj]; ring
      _ = ofBase (norm z) * ofBase (norm w) := by
            rw [mul_adjugate_eq_ofBase_norm, mul_adjugate_eq_ofBase_norm]
      _ = ofBase (norm z * norm w) := ofBase_mul _ _
  have h3 := h1.symm.trans h2
  exact congrArg Cyc5.c0 h3

/-- Canonical inert-restoration element `1 - ζ_5` has exact norm `5`. -/
theorem norm_one_sub_zeta : norm (1 - (zeta : Cyc5 R)) = 5 := by
  simp [norm, conj, zeta]
  norm_num

/-- `norm (-z) = norm z` (since `deg Φ_5 = 4` is even). -/
lemma norm_neg (z : Cyc5 R) : norm (-z) = norm z := by
  have h : (-z) * conj (-z) = z * conj z := by
    ext <;> simp [conj] <;> ring
  simp only [norm, h]

/-- Every positive 5th root of unity is a square in `ℤ[ζ_5]`: `ζ_5 = (ζ_5^3)^2`,
    and all 10 torsion units `±ζ_5^k` have norm `1`. -/
theorem torsion_units_square_and_norm :
    (zeta : Cyc5 R) = (zeta ^ 3) ^ 2 ∧
    ∀ k : Fin 5, norm ((zeta : Cyc5 R) ^ (k : ℕ)) = 1 ∧
      norm (-((zeta : Cyc5 R) ^ (k : ℕ))) = 1 := by
  refine ⟨?_, ?_⟩
  · ext <;> simp [pow_succ, zeta]
  · intro k
    have hzk : norm (zeta : Cyc5 R) = 1 := by simp [norm, conj, zeta]
    have hpow : ∀ m : ℕ, norm ((zeta : Cyc5 R) ^ m) = 1 := by
      intro m
      induction m with
      | zero => simp [norm, conj]
      | succ m ih => rw [pow_succ, norm_mul, ih, hzk, mul_one]
    exact ⟨hpow k, by rw [norm_neg]; exact hpow k⟩

end CommRingInstance

instance {R : Type*} [Fintype R] : Fintype (Cyc5 R) :=
  Fintype.ofEquiv (R × R × R × R)
    { toFun := fun p ↦ ⟨p.1, p.2.1, p.2.2.1, p.2.2.2⟩
      invFun := fun z ↦ (z.c0, z.c1, z.c2, z.c3)
      left_inv := fun ⟨_, _, _, _⟩ ↦ rfl
      right_inv := fun ⟨_, _, _, _⟩ ↦ rfl }

/-- Helper: `5` is not a rational square. -/
private lemma rat_sq_ne_five (q : ℚ) : q ^ 2 ≠ 5 := by
  intro hq
  have hnum : (q.num : ℚ) ^ 2 = 5 * (q.den : ℚ) ^ 2 := by
    have hq' := congrArg (fun x : ℚ ↦ x * (q.den : ℚ) ^ 2) hq
    have hnd : q * (q.den : ℚ) = (q.num : ℚ) := Rat.mul_den_eq_num q
    calc
      (q.num : ℚ) ^ 2 = (q * (q.den : ℚ)) ^ 2 := by rw [hnd]
      _ = q ^ 2 * (q.den : ℚ) ^ 2 := by ring
      _ = 5 * (q.den : ℚ) ^ 2 := hq'
  have hint : q.num ^ 2 = 5 * (q.den : ℤ) ^ 2 := by exact_mod_cast hnum
  have h5dvd : ∀ m : ℤ, (5 : ℤ) ∣ m ^ 2 → (5 : ℤ) ∣ m := by
    intro m hm
    have hmod : m ^ 2 % 5 = 0 := Int.emod_eq_zero_of_dvd hm
    have hc : m % 5 = 0 ∨ m % 5 = 1 ∨ m % 5 = 2 ∨ m % 5 = 3 ∨ m % 5 = 4 := by omega
    rcases hc with h0 | h1 | h2 | h3 | h4
    · exact Int.dvd_of_emod_eq_zero h0
    · have : m ^ 2 % 5 = 1 := by rw [sq, Int.mul_emod, h1]; norm_num
      omega
    · have : m ^ 2 % 5 = 4 := by rw [sq, Int.mul_emod, h2]; norm_num
      omega
    · have : m ^ 2 % 5 = 4 := by rw [sq, Int.mul_emod, h3]; norm_num
      omega
    · have : m ^ 2 % 5 = 1 := by rw [sq, Int.mul_emod, h4]; norm_num
      omega
  have h5a : (5 : ℤ) ∣ q.num := h5dvd q.num ⟨(q.den : ℤ) ^ 2, hint⟩
  obtain ⟨k, hk⟩ := h5a
  have h5b : (5 : ℤ) ∣ (q.den : ℤ) := by
    apply h5dvd (q.den : ℤ)
    refine ⟨k ^ 2, ?_⟩
    rw [hk] at hint
    linarith
  have hdvd1 : 5 ∣ q.num.natAbs := Int.natCast_dvd.mp ⟨k, hk⟩
  have hdvd2 : 5 ∣ q.den := Int.ofNat_dvd.mp h5b
  have h51 : 5 ∣ 1 := q.reduced ▸ Nat.dvd_gcd hdvd1 hdvd2
  omega

/-- Over `ℚ`, the cyclotomic norm is definite: `norm z = 0 ↔ z = 0`. -/
theorem norm_eq_zero_iff_rat (z : Cyc5 ℚ) : z.norm = 0 ↔ z = 0 := by
  constructor
  · intro h
    set u := z * conj z
    have hu0 : u.c0 ^ 2 - u.c0 * u.c2 - u.c2 ^ 2 = 0 := h
    have huc2 : u.c2 = 0 := by
      by_contra hc2
      have hq : ((2 * u.c0 - u.c2) / u.c2) ^ 2 = 5 := by
        rw [div_pow, div_eq_iff (pow_ne_zero 2 hc2)]
        linarith
      exact rat_sq_ne_five ((2 * u.c0 - u.c2) / u.c2) hq
    have huc0 : u.c0 = 0 := by
      rw [huc2] at hu0
      nlinarith
    have hsum : 2 * (2 * u.c0 - u.c2) =
        (z.c0 - z.c1) ^ 2 + (z.c0 - z.c2) ^ 2 + (z.c0 - z.c3) ^ 2 +
        (z.c1 - z.c2) ^ 2 + (z.c1 - z.c3) ^ 2 + (z.c2 - z.c3) ^ 2 +
        z.c0 ^ 2 + z.c1 ^ 2 + z.c2 ^ 2 + z.c3 ^ 2 := by
      simp only [u, conj, mul_c0, mul_c2]
      ring
    rw [huc0, huc2] at hsum
    ext <;> (simp only [zero_c0, zero_c1, zero_c2, zero_c3]; nlinarith)
  · intro h
    subst h
    simp [norm, conj]

instance : Inv (Cyc5 ℚ) :=
  ⟨fun z ↦ ofBase z.norm⁻¹ * adjugate z⟩

instance : Field (Cyc5 ℚ) where
  exists_pair_ne := ⟨0, 1, by intro h; have := congrArg Cyc5.c0 h; norm_num at this⟩
  mul_inv_cancel z hz := by
    have hn : z.norm ≠ 0 := fun h0 ↦ hz ((norm_eq_zero_iff_rat z).mp h0)
    change z * (ofBase z.norm⁻¹ * adjugate z) = 1
    calc
      z * (ofBase z.norm⁻¹ * adjugate z)
          = ofBase z.norm⁻¹ * (z * adjugate z) := by ring
      _ = ofBase z.norm⁻¹ * ofBase z.norm := by rw [mul_adjugate_eq_ofBase_norm]
      _ = ofBase (z.norm⁻¹ * z.norm) := ofBase_mul _ _
      _ = 1 := by rw [inv_mul_cancel₀ hn]; rfl
  inv_zero := by
    change ofBase (0 : Cyc5 ℚ).norm⁻¹ * adjugate 0 = 0
    ext <;> simp [norm, conj, ofBase, adjugate, sigma2]
  nnqsmul := _
  qsmul := _

/-- `-1` is NOT a square in the 5th cyclotomic field `ℚ(ζ_5)`. -/
theorem neg_one_not_sq_rat (z : Cyc5 ℚ) : z ^ 2 ≠ -1 := by
  intro h
  have hconj : conj z ^ 2 = -1 := by
    rw [sq, ← conj_mul, ← sq, h]
    ext <;> simp [conj]
  set u : Cyc5 ℚ := ofBase (1 / 2) * (z + conj z)
  set v : Cyc5 ℚ := ofBase (1 / 2) * (z - conj z)
  have huv_zero : u * v = 0 := by
    have : u * v = ofBase (1 / 4) * (z ^ 2 - conj z ^ 2) := by
      simp only [u, v]
      calc
        ofBase (1 / 2) * (z + conj z) * (ofBase (1 / 2) * (z - conj z))
            = (ofBase (1 / 2) * ofBase (1 / 2)) * (z ^ 2 - conj z ^ 2) := by ring
        _ = ofBase (1 / 4) * (z ^ 2 - conj z ^ 2) := by rw [ofBase_mul]; norm_num
    rw [this, h, hconj, sub_self, mul_zero]
  have huv_sq : u ^ 2 + v ^ 2 = -1 := by
    have h2 : (2 : Cyc5 ℚ) = ofBase 2 := by
      change ((2 : ℕ) : Cyc5 ℚ) = ofBase 2
      ext <;> simp [ofBase]
    have : u ^ 2 + v ^ 2 = ofBase (1 / 2) * (z ^ 2 + conj z ^ 2) := by
      simp only [u, v]
      calc
        (ofBase (1 / 2) * (z + conj z)) ^ 2 + (ofBase (1 / 2) * (z - conj z)) ^ 2
            = (ofBase (1 / 2) * ofBase (1 / 2)) * ((2 : Cyc5 ℚ) * (z ^ 2 + conj z ^ 2)) := by ring
        _ = ofBase (1 / 4) * (ofBase 2 * (z ^ 2 + conj z ^ 2)) := by
              rw [ofBase_mul, h2]; norm_num
        _ = (ofBase (1 / 4) * ofBase 2) * (z ^ 2 + conj z ^ 2) := by ring
        _ = ofBase (1 / 2) * (z ^ 2 + conj z ^ 2) := by rw [ofBase_mul]; norm_num
    rw [this, h, hconj]
    ext <;> (simp [ofBase]; try norm_num)
  rcases mul_eq_zero.mp huv_zero with hu0 | hv0
  · rw [hu0] at huv_sq
    have hv2 : v ^ 2 = -1 := by simpa using huv_sq
    have hv_anti : conj v = -v := by
      ext <;> simp [v, conj, ofBase] <;> ring
    have hv1 : v.c1 = 2 * v.c0 := by
      have := congrArg Cyc5.c0 hv_anti; simp [conj] at this; linarith
    have hv3 : v.c3 = 2 * v.c0 - v.c2 := by
      have := congrArg Cyc5.c2 hv_anti; simp [conj] at this; linarith
    set c : ℚ := v.c0
    set d : ℚ := v.c2 - v.c0
    have hv_form : v = ⟨c, 2 * c, c + d, c - d⟩ := by
      ext <;> (simp [c, d, hv1, hv3]; try ring)
    rw [hv_form] at hv2
    have hc2 : c ^ 2 - d ^ 2 + 4 * c * d = 0 := by
      have := congrArg Cyc5.c2 hv2
      simp [sq] at this
      linarith
    have hc0 : -2 * c ^ 2 - 3 * d ^ 2 + 2 * c * d = -1 := by
      have := congrArg Cyc5.c0 hv2
      simp [sq] at this
      linarith
    have hd0 : d = 0 := by
      by_contra hd
      have hq : ((c + 2 * d) / d) ^ 2 = 5 := by
        rw [div_pow, div_eq_iff (pow_ne_zero 2 hd)]
        linarith
      exact rat_sq_ne_five ((c + 2 * d) / d) hq
    rw [hd0] at hc2 hc0
    have hc_zero : c = 0 := by nlinarith
    rw [hc_zero] at hc0
    norm_num at hc0
  · rw [hv0] at huv_sq
    have hu2 : u ^ 2 = -1 := by simpa using huv_sq
    have hu_fix : conj u = u := by
      ext <;> simp [u, conj, ofBase] <;> ring
    have hu1 : u.c1 = 0 := by
      have := congrArg Cyc5.c0 hu_fix; simp [conj] at this; linarith
    have hu3 : u.c3 = u.c2 := by
      have := congrArg Cyc5.c2 hu_fix; simp [conj, hu1] at this; linarith
    have hu_form : u = ⟨u.c0, 0, u.c2, u.c2⟩ := by
      ext <;> simp [hu1, hu3]
    rw [hu_form] at hu2
    have hre : u.c0 ^ 2 + u.c2 ^ 2 = -1 := by
      have := congrArg Cyc5.c0 hu2
      simp [sq] at this
      linarith
    nlinarith

/-- Global `K_5` pole-free theorem: for all 5 positive units `λ ∈ μ_5`, `v^2 + λ u^2 = 0`
    has NO nontrivial solution in `ℚ(ζ_5)^2`. -/
theorem pos_units_pole_free_rat (k : Fin 5) (u v : Cyc5 ℚ)
    (h : v ^ 2 + (zeta : Cyc5 ℚ) ^ (k : ℕ) * u ^ 2 = 0) :
    u = 0 ∧ v = 0 := by
  by_cases hu : u = 0
  · refine ⟨hu, ?_⟩
    rw [hu] at h
    exact sq_eq_zero_iff.mp (by simpa using h)
  · exfalso
    have hsq_unit : ∃ c : Cyc5 ℚ, c ^ 2 = (zeta : Cyc5 ℚ) ^ (k : ℕ) ∧ c ≠ 0 := by
      refine ⟨(zeta : Cyc5 ℚ) ^ (3 * (k : ℕ)), ?_, ?_⟩
      · rw [← pow_mul, show 3 * (k : ℕ) * 2 = 6 * (k : ℕ) by ring, pow_mul]
        have h6 : (zeta : Cyc5 ℚ) ^ 6 = zeta := by
          rw [pow_succ, zeta_fifth, one_mul]
        rw [h6]
      · exact pow_ne_zero _ (by intro h0; have := congrArg Cyc5.c1 h0; norm_num [zeta] at this)
    obtain ⟨c, hc2, hc0⟩ := hsq_unit
    have hcu : c * u ≠ 0 := mul_ne_zero hc0 hu
    have hq : (v / (c * u)) ^ 2 = -1 := by
      rw [div_pow, div_eq_iff (pow_ne_zero 2 hcu)]
      calc
        v ^ 2 = -((zeta : Cyc5 ℚ) ^ (k : ℕ) * u ^ 2) := eq_neg_of_add_eq_zero_left h
        _ = -(c ^ 2 * u ^ 2) := by rw [hc2]
        _ = -1 * (c * u) ^ 2 := by ring
    exact neg_one_not_sq_rat (v / (c * u)) hq

/-- `[NULL]` negative Penrose units `λ ∈ -μ_5` admit nontrivial roots in `ℚ(ζ_5)^2`. -/
theorem neg_units_have_roots (k : Fin 5) :
    ((zeta : Cyc5 ℚ) ^ (3 * (k : ℕ))) ^ 2 +
      (-((zeta : Cyc5 ℚ) ^ (k : ℕ))) * (1 : Cyc5 ℚ) ^ 2 = 0 := by
  rw [← pow_mul, show 3 * (k : ℕ) * 2 = 6 * (k : ℕ) by ring, pow_mul]
  have h6 : (zeta : Cyc5 ℚ) ^ 6 = zeta := by
    rw [pow_succ, zeta_fifth, one_mul]
  rw [h6]
  ring

end Cyc5

/-! ### I.2 Exact `D_10` Symmetry Group (Order 20), Matrix Cocycle, Commutator `C_5`,
    & `R_5 ∉ PSL_2(ℚ(ζ_5))` -/

section PenroseD10

/-- Dihedral rotation matrix lift `R_M = diag(-ζ_5, 1)`. -/
def R5_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Cyc5 R) :=
  !![-Cyc5.zeta, 0; 0, 1]

/-- Exact inverse `R_M⁻¹ = diag(-ζ_5^4, 1)`. -/
def R5_mat_inv (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Cyc5 R) :=
  !![-Cyc5.zeta ^ 4, 0; 0, 1]

/-- Infinity involution matrix lift `J_M = !![0, 1; -1, 0]`. -/
def J5_mat (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Cyc5 R) :=
  !![0, 1; -1, 0]

/-- Exact `SL_2(ℤ[ζ_5])` lift `diag(ζ_5, ζ_5^4)` of `R_5^2(z) = ζ_5^2 z`. -/
def R5_sq_SL2 (R : Type*) [CommRing R] : Matrix (Fin 2) (Fin 2) (Cyc5 R) :=
  !![Cyc5.zeta, 0; 0, Cyc5.zeta ^ 4]

/-- `R_M * R_M⁻¹ = I_2` and `R_M⁻¹ * R_M = I_2`. -/
theorem R5_mat_mul_inv (R : Type*) [CommRing R] :
    R5_mat R * R5_mat_inv R = 1 ∧ R5_mat_inv R * R5_mat R = 1 := by
  constructor <;>
    (apply Matrix.ext; intro i j; fin_cases i <;> fin_cases j <;>
      (simp [R5_mat, R5_mat_inv, Matrix.mul_apply, Fin.sum_univ_two];
       try (apply Cyc5.ext <;> simp [pow_succ, Cyc5.zeta])))

/-- `J_M^2 = -I_2`. -/
theorem J5_mat_sq (R : Type*) [CommRing R] :
    J5_mat R * J5_mat R = (-1 : Cyc5 R) • (1 : Matrix (Fin 2) (Fin 2) (Cyc5 R)) := by
  apply Matrix.ext; intro i j
  fin_cases i <;> fin_cases j <;> simp [J5_mat, Matrix.mul_apply, Fin.sum_univ_two]

/-- `R_M^10 = I_2` over any commutative ring `R`. -/
theorem R5_mat_tenth (R : Type*) [CommRing R] : (R5_mat R) ^ 10 = 1 := by
  have h5 : (R5_mat R) ^ 5 = !![-1, 0; 0, 1] := by
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (simp [pow_succ, R5_mat, Matrix.mul_apply, Fin.sum_univ_two];
       try (apply Cyc5.ext <;> simp [Cyc5.zeta]))
  rw [show (10 : ℕ) = 5 * 2 by rfl, pow_mul, h5]
  apply Matrix.ext; intro i j
  fin_cases i <;> fin_cases j <;>
    simp [sq, Matrix.mul_apply, Fin.sum_univ_two]

/-- Exact projective dihedral cocycle `J_M R_M J_M⁻¹ = (-ζ_5) • R_M⁻¹`. -/
theorem J5_mat_conj_R5_mat (R : Type*) [CommRing R] :
    J5_mat R * R5_mat R * (-J5_mat R) = (-Cyc5.zeta : Cyc5 R) • R5_mat_inv R := by
  apply Matrix.ext; intro i j
  fin_cases i <;> fin_cases j <;>
    (simp [J5_mat, R5_mat, R5_mat_inv, Matrix.mul_apply, Fin.sum_univ_two];
     try (apply Cyc5.ext <;> simp [pow_succ, Cyc5.zeta]))

/-- Affine Möbius rotation `R_5(z) = -ζ_5 z` on `ℚ(ζ_5)`. -/
def R5_mob (z : Cyc5 ℚ) : Cyc5 ℚ := -Cyc5.zeta * z

/-- Affine Möbius infinity involution `J_λ(z) = -1 / (λ z)`. -/
def J5_mob (lam z : Cyc5 ℚ) : Cyc5 ℚ := -1 / (lam * z)

/-- Exact `D_10` relations: `R_5^10 = id`, `R_5^5 ≠ id`, `R_5^2 ≠ id`, `J R_5 J = R_5⁻¹`. -/
theorem D10_projective_relations (z : Cyc5 ℚ) :
    R5_mob^[10] z = z ∧
    R5_mob^[5] 1 ≠ 1 ∧
    R5_mob^[2] 1 ≠ 1 ∧
    J5_mob 1 (R5_mob (J5_mob 1 z)) = (-Cyc5.zeta ^ 4) * z := by
  have hzinv : (Cyc5.zeta : Cyc5 ℚ)⁻¹ = Cyc5.zeta ^ 4 :=
    inv_eq_of_mul_eq_one_right (by rw [← pow_succ']; exact Cyc5.zeta_fifth)
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp only [Function.iterate_succ, Function.iterate_zero, Function.comp_apply, id_eq, R5_mob]
    calc
      -Cyc5.zeta * (-Cyc5.zeta * (-Cyc5.zeta * (-Cyc5.zeta * (-Cyc5.zeta *
        (-Cyc5.zeta * (-Cyc5.zeta * (-Cyc5.zeta * (-Cyc5.zeta * (-Cyc5.zeta * z)))))))))
          = (-Cyc5.zeta) ^ 10 * z := by ring
      _ = z := by rw [Cyc5.neg_zeta_tenth, one_mul]
  · intro h
    have h0 := congrArg Cyc5.c0 h
    simp [Function.iterate_succ, R5_mob, Cyc5.zeta] at h0
    norm_num at h0
  · intro h
    have h0 := congrArg Cyc5.c0 h
    simp [Function.iterate_succ, R5_mob, Cyc5.zeta] at h0
  · simp only [J5_mob, R5_mob, one_mul, div_eq_mul_inv, mul_inv, inv_inv]
    rw [inv_neg, inv_neg, inv_one, hzinv]
    ring

/-- The 20 elements of `D_10 = ⟨R_5, J⟩` act as 20 pairwise distinct maps on `ℚ(ζ_5)`. -/
def D10_elem (b : Bool) (k : Fin 10) (z : Cyc5 ℚ) : Cyc5 ℚ :=
  if b then (-Cyc5.zeta) ^ (k : ℕ) * (-1 / z) else (-Cyc5.zeta) ^ (k : ℕ) * z

/-- Exact order 20 of `D_10`: `D10_elem` is injective into `ℚ(ζ_5) → ℚ(ζ_5)`. -/
theorem D10_order_twenty :
    Function.Injective (fun p : Bool × Fin 10 ↦ D10_elem p.1 p.2) := by
  have hdist : ∀ k : Fin 10, ∀ j : Fin 10,
      (-Cyc5.zeta : Cyc5 ℚ) ^ (k : ℕ) = (-Cyc5.zeta : Cyc5 ℚ) ^ (j : ℕ) → k = j := by
    have hZ : ∀ k j : Fin 10,
        (-Cyc5.zeta : Cyc5 ℤ) ^ (k : ℕ) = (-Cyc5.zeta : Cyc5 ℤ) ^ (j : ℕ) → k = j := by
      decide
    have hcast : ∀ n : ℕ,
        ((-Cyc5.zeta : Cyc5 ℚ) ^ n).c0 = (((-Cyc5.zeta : Cyc5 ℤ) ^ n).c0 : ℚ) ∧
        ((-Cyc5.zeta : Cyc5 ℚ) ^ n).c1 = (((-Cyc5.zeta : Cyc5 ℤ) ^ n).c1 : ℚ) ∧
        ((-Cyc5.zeta : Cyc5 ℚ) ^ n).c2 = (((-Cyc5.zeta : Cyc5 ℤ) ^ n).c2 : ℚ) ∧
        ((-Cyc5.zeta : Cyc5 ℚ) ^ n).c3 = (((-Cyc5.zeta : Cyc5 ℤ) ^ n).c3 : ℚ) := by
      intro n
      induction n with
      | zero => simp
      | succ n ih =>
        obtain ⟨h0, h1, h2, h3⟩ := ih
        refine ⟨?_, ?_, ?_, ?_⟩
        · rw [pow_succ, pow_succ]
          simp only [Cyc5.mul_c0, Cyc5.neg_c0, Cyc5.neg_c1, Cyc5.neg_c2, Cyc5.neg_c3,
            h0, h1, h2, h3]
          simp only [Cyc5.zeta]; push_cast; ring
        · rw [pow_succ, pow_succ]
          simp only [Cyc5.mul_c1, Cyc5.neg_c0, Cyc5.neg_c1, Cyc5.neg_c2, Cyc5.neg_c3,
            h0, h1, h2, h3]
          simp only [Cyc5.zeta]; push_cast; ring
        · rw [pow_succ, pow_succ]
          simp only [Cyc5.mul_c2, Cyc5.neg_c0, Cyc5.neg_c1, Cyc5.neg_c2, Cyc5.neg_c3,
            h0, h1, h2, h3]
          simp only [Cyc5.zeta]; push_cast; ring
        · rw [pow_succ, pow_succ]
          simp only [Cyc5.mul_c3, Cyc5.neg_c0, Cyc5.neg_c1, Cyc5.neg_c2, Cyc5.neg_c3,
            h0, h1, h2, h3]
          simp only [Cyc5.zeta]; push_cast; ring
    intro k j h
    apply hZ k j
    obtain ⟨a0, a1, a2, a3⟩ := hcast k
    obtain ⟨b0, b1, b2, b3⟩ := hcast j
    ext
    · exact_mod_cast (a0.symm.trans ((congrArg Cyc5.c0 h).trans b0))
    · exact_mod_cast (a1.symm.trans ((congrArg Cyc5.c1 h).trans b1))
    · exact_mod_cast (a2.symm.trans ((congrArg Cyc5.c2 h).trans b2))
    · exact_mod_cast (a3.symm.trans ((congrArg Cyc5.c3 h).trans b3))
  have h2ne : (2 : Cyc5 ℚ) ≠ 0 := by
    intro h0; have := congrArg Cyc5.c0 h0; change ((2 : ℕ) : ℚ) = 0 at this; norm_num at this
  have h4ne1 : (2 : Cyc5 ℚ) ≠ 1 / 2 := by
    intro h2eq
    have h3 : (4 : Cyc5 ℚ) = 1 := by
      calc (4 : Cyc5 ℚ) = (2 : Cyc5 ℚ) * 2 := by ring
        _ = (1 / 2) * 2 := congrArg (· * 2) h2eq
        _ = 1 := one_div_mul_cancel h2ne
    have hc0 := congrArg Cyc5.c0 h3
    change ((4 : ℕ) : ℚ) = 1 at hc0
    norm_num at hc0
  rintro ⟨b1, k1⟩ ⟨b2, k2⟩ h
  have h1 := congrFun h 1
  have h2 := congrFun h 2
  cases b1 <;> cases b2
  · simp only [D10_elem, Bool.false_eq_true, ↓reduceIte, mul_one] at h1
    exact Prod.ext rfl (hdist k1 k2 h1)
  · simp only [D10_elem, Bool.false_eq_true, ↓reduceIte, mul_one, div_one] at h1
    simp only [D10_elem, Bool.false_eq_true, ↓reduceIte] at h2
    have h4 : ((-Cyc5.zeta : Cyc5 ℚ) ^ (k1 : ℕ)) * 2 =
        (-Cyc5.zeta : Cyc5 ℚ) ^ (k1 : ℕ) * (1 / 2) := by
      calc
        (-Cyc5.zeta) ^ (k1 : ℕ) * 2 = (-Cyc5.zeta) ^ (k2 : ℕ) * (-1 / 2) := h2
        _ = ((-Cyc5.zeta) ^ (k2 : ℕ) * (-1)) * (1 / 2) := by ring
        _ = (-Cyc5.zeta) ^ (k1 : ℕ) * (1 / 2) := by rw [h1]
    have hne : (-Cyc5.zeta : Cyc5 ℚ) ^ (k1 : ℕ) ≠ 0 :=
      pow_ne_zero _ (by intro h0; have := congrArg Cyc5.c1 h0; simp [Cyc5.zeta] at this)
    exact absurd (mul_left_cancel₀ hne h4) h4ne1
  · simp only [D10_elem, Bool.false_eq_true, ↓reduceIte, mul_one, div_one] at h1
    simp only [D10_elem, Bool.false_eq_true, ↓reduceIte] at h2
    have h4 : ((-Cyc5.zeta : Cyc5 ℚ) ^ (k2 : ℕ)) * 2 =
        (-Cyc5.zeta : Cyc5 ℚ) ^ (k2 : ℕ) * (1 / 2) := by
      calc
        (-Cyc5.zeta) ^ (k2 : ℕ) * 2 = (-Cyc5.zeta) ^ (k1 : ℕ) * (-1 / 2) := h2.symm
        _ = ((-Cyc5.zeta) ^ (k1 : ℕ) * (-1)) * (1 / 2) := by ring
        _ = (-Cyc5.zeta) ^ (k2 : ℕ) * (1 / 2) := by rw [h1]
    have hne : (-Cyc5.zeta : Cyc5 ℚ) ^ (k2 : ℕ) ≠ 0 :=
      pow_ne_zero _ (by intro h0; have := congrArg Cyc5.c1 h0; simp [Cyc5.zeta] at this)
    exact absurd (mul_left_cancel₀ hne h4) h4ne1
  · simp only [D10_elem, ↓reduceIte, div_one] at h1
    have h1' : (-Cyc5.zeta : Cyc5 ℚ) ^ (k1 : ℕ) = (-Cyc5.zeta : Cyc5 ℚ) ^ (k2 : ℕ) := by
      have := congrArg (fun x ↦ -x) h1
      simpa using this
    exact Prod.ext rfl (hdist k1 k2 h1')

/-- Exact derived subgroup `C_5`: commutator `[J_λ, J_μ](z) = (μ / λ)^2 z`, and for
    `λ = 1, μ = -ζ_5^3`, `(μ / λ)^2 = ζ_5` generates `C_5` of order 5. -/
theorem C5_commutator_subgroup {lam mu z : Cyc5 ℚ}
    (hl : lam ≠ 0) (hm : mu ≠ 0) (hz : z ≠ 0) :
    J5_mob lam (J5_mob mu (J5_mob lam (J5_mob mu z))) = (mu / lam) ^ 2 * z ∧
    ((-Cyc5.zeta ^ 3 : Cyc5 ℚ) / 1) ^ 2 = Cyc5.zeta := by
  constructor
  · have hcomp : ∀ a b w : Cyc5 ℚ, a ≠ 0 → b ≠ 0 → w ≠ 0 →
        J5_mob a (J5_mob b w) = (b / a) * w := by
      intro a b w ha hb hw
      simp only [J5_mob]
      field_simp [ha, hb, hw]
    rw [hcomp lam mu z hl hm hz, hcomp lam mu _ hl hm (mul_ne_zero (div_ne_zero hm hl) hz)]
    ring
  · ext <;> simp [pow_succ, Cyc5.zeta]

/-- `PSL_2` vs. `PGL_2` separation: `R_5` has NO determinant-1 scalar multiple in `SL_2(ℚ(ζ_5))`,
    whereas `R_5^2` lifts to `diag(ζ_5, ζ_5^4) ∈ SL_2(ℤ[ζ_5])`. -/
theorem R5_not_in_SL2_and_sq_in_SL2 :
    (∀ c : Cyc5 ℚ, (c • R5_mat ℚ).det ≠ 1) ∧ (R5_sq_SL2 ℤ).det = 1 := by
  constructor
  · intro c h
    have hd : c ^ 2 * (-Cyc5.zeta) = 1 := by
      simp [R5_mat, Matrix.det_fin_two] at h
      linear_combination h
    have hsq : (c * Cyc5.zeta ^ 3) ^ 2 = -1 := by
      calc
        (c * Cyc5.zeta ^ 3) ^ 2 = (c ^ 2 * (-Cyc5.zeta)) * (-(Cyc5.zeta ^ 5)) := by ring
        _ = 1 * (-1) := by rw [hd, Cyc5.zeta_fifth]
        _ = -1 := by ring
    exact Cyc5.neg_one_not_sq_rat (c * Cyc5.zeta ^ 3) hsq
  · simp [R5_sq_SL2, Matrix.det_fin_two]
    rw [← pow_succ']
    exact Cyc5.zeta_fifth

end PenroseD10

/-! ### I.3 Complete `p mod 20` Finite & `p`-Adic Pole-Free Classification -/

section PadicMod20

/-- General quadratic homogeneous addition `[u : v] ⊕_{μ, λ} [s : t]`. -/
def projAddGen5 {R : Type*} [CommRing R] (mu lam : R) (p q : R × R) : R × R :=
  (p.1 * q.2 + p.2 * q.1 + mu * p.1 * q.1, p.2 * q.2 - lam * p.1 * q.1)

/-- `p = 2` (`ℚ_16`): `-1` is NOT a square in `ℤ[ζ_5]/4` (hence bare `λ ∈ μ_5` is pole-free
    on `ℙ¹(ℚ_16)`). -/
theorem padic2_cyc5_neg_one_not_sq_mod4 :
    ∀ z : Cyc5 (ZMod 4), z ^ 2 ≠ -1 := by
  have hf16 : ∀ w : Cyc5 (ZMod 2), w ^ 2 = 1 → w = 1 := by decide
  have hmod2 : ∀ a : ZMod 4, ((a.val : ZMod 2)) = 0 → a = 0 ∨ a = 2 := by decide
  have hmod2_1 : ∀ a : ZMod 4, ((a.val : ZMod 2)) = 1 → a = 1 ∨ a = 3 := by decide
  intro z hz
  let w : Cyc5 (ZMod 2) := ⟨z.c0.val, z.c1.val, z.c2.val, z.c3.val⟩
  have hhom : ∀ a b : ZMod 4, ((a + b).val : ZMod 2) = (a.val : ZMod 2) + (b.val : ZMod 2) ∧
      ((a - b).val : ZMod 2) = (a.val : ZMod 2) - (b.val : ZMod 2) ∧
      ((a * b).val : ZMod 2) = (a.val : ZMod 2) * (b.val : ZMod 2) := by decide
  have hw2 : w ^ 2 = 1 := by
    have h0 := congrArg Cyc5.c0 hz
    have h1 := congrArg Cyc5.c1 hz
    have h2 := congrArg Cyc5.c2 hz
    have h3 := congrArg Cyc5.c3 hz
    have hm1 : ((-1 : ZMod 4).val : ZMod 2) = 1 := by decide
    have hm0 : ((0 : ZMod 4).val : ZMod 2) = 0 := by decide
    have h32 : (3 : ZMod 2) = 1 := by decide
    ext
    · have h := congrArg (fun x : ZMod 4 ↦ (x.val : ZMod 2)) h0
      simpa [w, sq, hhom, hm1, h32] using h
    · have h := congrArg (fun x : ZMod 4 ↦ (x.val : ZMod 2)) h1
      simpa [w, sq, hhom, hm0] using h
    · have h := congrArg (fun x : ZMod 4 ↦ (x.val : ZMod 2)) h2
      simpa [w, sq, hhom, hm0] using h
    · have h := congrArg (fun x : ZMod 4 ↦ (x.val : ZMod 2)) h3
      simpa [w, sq, hhom, hm0] using h
  have hw1 : w = 1 := hf16 w hw2
  have hc0 : z.c0 = 1 ∨ z.c0 = 3 := hmod2_1 z.c0 (congrArg Cyc5.c0 hw1)
  have hc1 : z.c1 = 0 ∨ z.c1 = 2 := hmod2 z.c1 (congrArg Cyc5.c1 hw1)
  have hc2 : z.c2 = 0 ∨ z.c2 = 2 := hmod2 z.c2 (congrArg Cyc5.c2 hw1)
  have hc3 : z.c3 = 0 ∨ z.c3 = 2 := hmod2 z.c3 (congrArg Cyc5.c3 hw1)
  have hsq4 : ∀ a0 a1 a2 a3 : ZMod 4,
      (a0 = 1 ∨ a0 = 3) → (a1 = 0 ∨ a1 = 2) →
      (a2 = 0 ∨ a2 = 2) → (a3 = 0 ∨ a3 = 2) →
      (⟨a0, a1, a2, a3⟩ : Cyc5 (ZMod 4)) ^ 2 ≠ -1 := by
    intro a0 a1 a2 a3 h0 h1 h2 h3
    rcases h0 with rfl | rfl <;> rcases h1 with rfl | rfl <;>
      rcases h2 with rfl | rfl <;> rcases h3 with rfl | rfl <;> decide
  exact hsq4 z.c0 z.c1 z.c2 z.c3 hc0 hc1 hc2 hc3 hz

/-- `p = 2` wild-ramification `[NULL]` pole mod 2: `1^2 + 1^2 = 0` in `𝔽_16 = ℤ[ζ_5]/2`. -/
theorem padic2_cyc5_wild_ram_null :
    (1 : Cyc5 (ZMod 2)) ^ 2 + (1 : Cyc5 (ZMod 2)) ^ 2 = 0 := by
  decide

/-- `p = 2` Artin–Schreier `(μ = 1, λ = ζ_5)` pole-free resolution on `ℙ¹(𝔽_16)`. -/
theorem padic2_cyc5_artin_schreier_pole_free :
    ∀ u v : Cyc5 (ZMod 2), (u, v) ≠ (0, 0) →
      v ^ 2 - u * v + Cyc5.zeta * u ^ 2 ≠ 0 := by
  decide

/-- `p = 2` Artin–Schreier exact order 17 on `ℙ¹(𝔽_16) ≅ C_17`: iterating `∞` step
    from `[0 : 1]` returns to `[0 : c]` (`c ≠ 0`) for the first time at step 17. -/
theorem padic2_cyc5_artin_schreier_order_17 :
    let step := fun p : Cyc5 (ZMod 2) × Cyc5 (ZMod 2) ↦
      projAddGen5 1 Cyc5.zeta p (1, 0)
    (∀ k : Fin 16, (step^[k.val + 1] (0, 1)).1 ≠ 0) ∧
    (step^[17] (0, 1)).1 = 0 ∧ (step^[17] (0, 1)).2 ≠ 0 := by
  decide

/-- Odd inert `p = 3` (`𝔽_81`): explicit `[NULL]` bare witness `i_3^2 = -1` via `√5`. -/
theorem padic3_cyc5_bare_null_witness :
    (Cyc5.sqrtFive : Cyc5 (ZMod 3)) ^ 2 = -1 := by
  decide

/-- Odd inert `p = 7` (`𝔽_2401`): explicit `[NULL]` bare witness `(2 √5)^2 = -1`. -/
theorem padic7_cyc5_bare_null_witness :
    (2 * Cyc5.sqrtFive : Cyc5 (ZMod 7)) ^ 2 = -1 := by
  decide

/-- Universal Inert Restoration Law: over ANY commutative ring `R` where `5` is not a square
    (in particular EVERY odd inert prime `p ≡ 2, 3 (mod 5)` by Quadratic Reciprocity!),
    `-(1 - ζ_5)` is NOT a square in `Cyc5 R`, restoring pole-freeness via `λ = 1 - ζ_5`! -/
theorem universal_inert_restoration {R : Type*} [CommRing R] (h5 : ∀ x : R, x ^ 2 ≠ 5) :
    ∀ z : Cyc5 R, z ^ 2 ≠ -(1 - Cyc5.zeta) := by
  intro z hz
  have hn : (z.norm) ^ 2 = 5 := by
    calc
      z.norm ^ 2 = (z * z).norm := by rw [Cyc5.norm_mul, sq]
      _ = (z ^ 2).norm := by rw [sq]
      _ = (-(1 - (Cyc5.zeta : Cyc5 R))).norm := by rw [hz]
      _ = (1 - (Cyc5.zeta : Cyc5 R)).norm := Cyc5.norm_neg _
      _ = 5 := Cyc5.norm_one_sub_zeta
  exact h5 z.norm hn

/-- Explicit odd-inert restorations at `p = 3` and `p = 7`: `-(1 - ζ_5)` is a non-square
    in `𝔽_81` and `𝔽_2401` (`λ = 1 - ζ_5` restores pole-freeness). -/
theorem padic3_and_7_inert_restoration :
    (∀ z : Cyc5 (ZMod 3), z ^ 2 ≠ -(1 - Cyc5.zeta)) ∧
    (∀ z : Cyc5 (ZMod 7), z ^ 2 ≠ -(1 - Cyc5.zeta)) :=
  ⟨universal_inert_restoration (by decide), universal_inert_restoration (by decide)⟩

/-- Residue homomorphism `ℤ[ζ_5] / 5 → 𝔽_5` sending `ζ_5 ↦ 1` (kernel `(1 - ζ_5)`). -/
def res5 (z : Cyc5 (ZMod 5)) : ZMod 5 :=
  z.c0 + z.c1 + z.c2 + z.c3

private lemma res5_add (a b : Cyc5 (ZMod 5)) : res5 (a + b) = res5 a + res5 b := by
  simp [res5]; ring

private lemma res5_mul (a b : Cyc5 (ZMod 5)) : res5 (a * b) = res5 a * res5 b := by
  have h5 : (5 : ZMod 5) = 0 := by decide
  simp only [res5, Cyc5.mul_c0, Cyc5.mul_c1, Cyc5.mul_c2, Cyc5.mul_c3]
  linear_combination -(a.c1 * b.c3 + a.c2 * b.c2 + a.c3 * b.c1) * h5

/-- Ramified `p = 5`: bare `[NULL]` witness `2^2 = -1 (mod 5)` and global pole-free
    restoration `λ = 2` (`v^2 + 2 u^2 ≢ 0 mod π_5` for every primitive `(u, v)`). -/
theorem padic5_cyc5_bare_null_and_restored :
    (2 : ZMod 5) ^ 2 = -1 ∧
    (∀ x : ZMod 5, x ^ 2 ≠ -2) ∧
    (∀ u v : Cyc5 (ZMod 5), (res5 u ≠ 0 ∨ res5 v ≠ 0) →
      res5 (v ^ 2 + 2 * u ^ 2) ≠ 0) := by
  have hnsq : ∀ x : ZMod 5, x ^ 2 ≠ -2 := by decide
  have hr2 : res5 (2 : Cyc5 (ZMod 5)) = 2 := by decide
  have : Fact (Nat.Prime 5) := ⟨by norm_num⟩
  refine ⟨by decide, hnsq, ?_⟩
  intro u v huv h0
  have heq : (res5 v) ^ 2 + 2 * (res5 u) ^ 2 = 0 := by
    simpa [sq, res5_add, res5_mul, hr2] using h0
  by_cases hu : res5 u = 0
  · rw [hu] at heq
    have hv : res5 v = 0 := sq_eq_zero_iff.mp (by simpa using heq)
    exact huv.elim (fun h ↦ h hu) (fun h ↦ h hv)
  · have hq : (res5 v / res5 u) ^ 2 = -2 := by
      rw [div_pow, div_eq_iff (pow_ne_zero 2 hu)]
      linear_combination heq
    exact hnsq (res5 v / res5 u) hq

/-- 2-way split `p = 19`: exact factorization `Φ_5(t) = (t^2 + 5t + 1)(t^2 + 15t + 1)` over
    `𝔽_19` into two irreducible quadratics, plus explicit bare `[NULL]` witness `i_19^2 = -1`. -/
theorem padic19_cyc5_two_way_split_and_null :
    (∀ t : ZMod 19, t ^ 4 + t ^ 3 + t ^ 2 + t + 1 =
      (t ^ 2 + 5 * t + 1) * (t ^ 2 + 15 * t + 1)) ∧
    (∀ t : ZMod 19, t ^ 2 + 5 * t + 1 ≠ 0 ∧ t ^ 2 + 15 * t + 1 ≠ 0) ∧
    (⟨1, 2, 12, 9⟩ : Cyc5 (ZMod 19)) ^ 2 = -1 := by
  decide

/-- 4-way split `p = 11`: `Φ_5(t) = (t - 3)(t - 4)(t - 5)(t - 9)` and bare `λ = 1` is
    100% globally pole-free (`-1` non-square mod 11). -/
theorem padic11_cyc5_four_way_split_pole_free :
    (∀ t : ZMod 11, t ^ 4 + t ^ 3 + t ^ 2 + t + 1 =
      (t - 3) * (t - 4) * (t - 5) * (t - 9)) ∧
    (∀ x : ZMod 11, x ^ 2 ≠ -1) ∧
    (∀ u v : ZMod 11, v ^ 2 + u ^ 2 = 0 → u = 0 ∧ v = 0) := by
  have hnsq : ∀ x : ZMod 11, x ^ 2 ≠ -1 := by decide
  have : Fact (Nat.Prime 11) := ⟨by norm_num⟩
  refine ⟨by decide, hnsq, fun u v h ↦ ?_⟩
  by_cases hu : u = 0
  · refine ⟨hu, ?_⟩
    rw [hu] at h
    exact sq_eq_zero_iff.mp (by simpa using h)
  · exfalso
    have hq : (v / u) ^ 2 = -1 := by
      rw [div_pow, div_eq_iff (pow_ne_zero 2 hu)]
      linear_combination h
    exact hnsq (v / u) hq

/-- 4-way split `p = 41`: `Φ_5` splits into `{10, 16, 18, 37}`, bare `[NULL]` witness
    `9^2 = -1 (mod 41)`, and pole-free restoration via `λ = 3`. -/
theorem padic41_cyc5_four_way_split_restored :
    (∀ t : ZMod 41, t ^ 4 + t ^ 3 + t ^ 2 + t + 1 =
      (t - 10) * (t - 16) * (t - 18) * (t - 37)) ∧
    (9 : ZMod 41) ^ 2 = -1 ∧
    (∀ x : ZMod 41, x ^ 2 ≠ -3) ∧
    (∀ u v : ZMod 41, v ^ 2 + 3 * u ^ 2 = 0 → u = 0 ∧ v = 0) := by
  have hnsq : ∀ x : ZMod 41, x ^ 2 ≠ -3 := by decide
  have : Fact (Nat.Prime 41) := ⟨by norm_num⟩
  refine ⟨by decide, by decide, hnsq, fun u v h ↦ ?_⟩
  by_cases hu : u = 0
  · refine ⟨hu, ?_⟩
    rw [hu] at h
    exact sq_eq_zero_iff.mp (by simpa using h)
  · exfalso
    have hq : (v / u) ^ 2 = -3 := by
      rw [div_pow, div_eq_iff (pow_ne_zero 2 hu)]
      linear_combination h
    exact hnsq (v / u) hq

end PadicMod20

/-! ### I.4 4-Way Penrose–Weyl Companion Matrix `S_5` Theorems on `(ℤ/pℤ)^4` -/

section PenroseWeylS5

/-- `4×4` companion matrix `S_5` of `Φ_5(X)` in basis `(1, ζ_5, ζ_5^2, ζ_5^3)`. -/
def S5_mat (R : Type*) [CommRing R] : Matrix (Fin 4) (Fin 4) R :=
  !![0, 0, 0, -1; 1, 0, 0, -1; 0, 1, 0, -1; 0, 0, 1, -1]

/-- Exact inverse `S_5⁻¹ = S_5^4`. -/
def S5_inv_mat (R : Type*) [CommRing R] : Matrix (Fin 4) (Fin 4) R :=
  !![-1, 1, 0, 0; -1, 0, 1, 0; -1, 0, 0, 1; -1, 0, 0, 0]

/-- Contragredient matrix `S_5⁻ᵀ`. -/
def S5_invT_mat (R : Type*) [CommRing R] : Matrix (Fin 4) (Fin 4) R :=
  (S5_inv_mat R)ᵀ

/-- `S_5 * S_5⁻¹ = I_4` and `S_5⁻¹ * S_5 = I_4`. -/
theorem S5_mat_mul_inv (R : Type*) [CommRing R] :
    S5_mat R * S5_inv_mat R = 1 ∧ S5_inv_mat R * S5_mat R = 1 := by
  constructor <;>
    (ext i j; fin_cases i <;> fin_cases j <;>
      simp [S5_mat, S5_inv_mat, Matrix.mul_apply, Fin.sum_univ_four])

/-- `S_5^5 = I_4` over any commutative ring `R`. -/
theorem S5_mat_fifth (R : Type*) [CommRing R] : (S5_mat R) ^ 5 = 1 := by
  have h2 : (S5_mat R) ^ 2 = !![0, 0, -1, 1; 0, 0, -1, 0; 1, 0, -1, 0; 0, 1, -1, 0] := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [sq, S5_mat, Matrix.mul_apply, Fin.sum_univ_four]
  have h4 : (S5_mat R) ^ 4 = S5_inv_mat R := by
    have h4' : (S5_mat R) ^ 4 = ((S5_mat R) ^ 2) ^ 2 := by rw [← pow_mul]
    rw [h4', h2]
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [sq, S5_inv_mat, Matrix.mul_apply, Fin.sum_univ_four]
  rw [pow_succ', h4]
  exact (S5_mat_mul_inv R).1

/-- Cayley–Hamilton cyclotomic identity `S_5^4 + S_5^3 + S_5^2 + S_5 + I_4 = 0`. -/
theorem S5_mat_Phi5 (R : Type*) [CommRing R] :
    (S5_mat R) ^ 4 + (S5_mat R) ^ 3 + (S5_mat R) ^ 2 + S5_mat R + 1 = 0 := by
  have h2 : (S5_mat R) ^ 2 = !![0, 0, -1, 1; 0, 0, -1, 0; 1, 0, -1, 0; 0, 1, -1, 0] := by
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [sq, S5_mat, Matrix.mul_apply, Fin.sum_univ_four]
  have h3 : (S5_mat R) ^ 3 = !![0, -1, 1, 0; 0, -1, 0, 1; 0, -1, 0, 0; 1, -1, 0, 0] := by
    rw [pow_succ, h2]
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [S5_mat, Matrix.mul_apply, Fin.sum_univ_four]
  have h4 : (S5_mat R) ^ 4 = S5_inv_mat R := by
    rw [pow_succ, h3]
    ext i j; fin_cases i <;> fin_cases j <;>
      simp [S5_mat, S5_inv_mat, Matrix.mul_apply, Fin.sum_univ_four]
  rw [h4, h3, h2]
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [S5_mat, S5_inv_mat]

/-- Any eigenvector `S_5 v = c • v` satisfies `(c^4 + c^3 + c^2 + c + 1) • v = 0`. -/
theorem S5_eigenvector_charpoly {R : Type*} [CommRing R] {v : Fin 4 → R} {c : R}
    (hv : S5_mat R *ᵥ v = c • v) :
    (c ^ 4 + c ^ 3 + c ^ 2 + c + 1) • v = 0 := by
  have hpow : ∀ k : ℕ, (S5_mat R) ^ k *ᵥ v = c ^ k • v := by
    intro k
    induction k with
    | zero => simp
    | succ k ih =>
      rw [pow_succ', ← Matrix.mulVec_mulVec, ih, Matrix.mulVec_smul, hv, smul_smul,
        mul_comm, ← pow_succ']
  have hsum : ((S5_mat R) ^ 4 + (S5_mat R) ^ 3 + (S5_mat R) ^ 2 + S5_mat R + 1) *ᵥ v = 0 := by
    rw [S5_mat_Phi5, Matrix.zero_mulVec]
  simpa [Matrix.add_mulVec, hpow, hv, add_smul, one_smul] using hsum

/-- Split `p = 11` eigenvector matrix `P_11 ∈ GL_4(𝔽_11)` diagonalizing `S_5`. -/
def P11_mat : Matrix (Fin 4) (Fin 4) (ZMod 11) :=
  !![7, 8, 2, 6; 2, 10, 9, 3; 4, 5, 6, 10; 1, 1, 1, 1]

/-- Exact inverse `P_11⁻¹ ∈ GL_4(𝔽_11)`. -/
def P11_inv_mat : Matrix (Fin 4) (Fin 4) (ZMod 11) :=
  !![10, 8, 2, 6; 9, 3, 1, 4; 4, 9, 1, 5; 10, 2, 7, 8]

/-- Class 1 (4-way split `p = 11`): `P_11⁻¹ S_5 P_11 = diag(3, 4, 5, 9)` (complete 4-factor
    1D Cartesian diagonalization of the finite Penrose–Weyl symmetry `S_5`). -/
theorem split4_p11_S5_diagonalization :
    P11_inv_mat * P11_mat = 1 ∧
    P11_mat * P11_inv_mat = 1 ∧
    P11_inv_mat * S5_mat (ZMod 11) * P11_mat = Matrix.diagonal ![3, 4, 5, 9] := by
  decide

/-- Class 2 (2-way split `p = 19`): `S_5` splits via `(S_5^2 + 5 S_5 + I)(S_5^2 + 15 S_5 + I) = 0`
    with both quadratic blocks nonzero and ZERO eigenvectors in `𝔽_19^4`. -/
theorem split2_p19_S5_two_quadratics_no_eigenvector :
    ((S5_mat (ZMod 19)) ^ 2 + (5 : ZMod 19) • S5_mat (ZMod 19) + 1) *
      ((S5_mat (ZMod 19)) ^ 2 + (15 : ZMod 19) • S5_mat (ZMod 19) + 1) = 0 ∧
    (S5_mat (ZMod 19)) ^ 2 + (5 : ZMod 19) • S5_mat (ZMod 19) + 1 ≠ 0 ∧
    (S5_mat (ZMod 19)) ^ 2 + (15 : ZMod 19) • S5_mat (ZMod 19) + 1 ≠ 0 ∧
    (∀ v : Fin 4 → ZMod 19, v ≠ 0 →
      ∀ c : ZMod 19, S5_mat (ZMod 19) *ᵥ v ≠ c • v) := by
  have h1 : ((S5_mat (ZMod 19)) ^ 2 + (5 : ZMod 19) • S5_mat (ZMod 19) + 1) *
      ((S5_mat (ZMod 19)) ^ 2 + (15 : ZMod 19) • S5_mat (ZMod 19) + 1) = 0 := by decide
  have h2 : (S5_mat (ZMod 19)) ^ 2 + (5 : ZMod 19) • S5_mat (ZMod 19) + 1 ≠ 0 := by decide
  have h3 : (S5_mat (ZMod 19)) ^ 2 + (15 : ZMod 19) • S5_mat (ZMod 19) + 1 ≠ 0 := by decide
  have hphi : ∀ c : ZMod 19, c ^ 4 + c ^ 3 + c ^ 2 + c + 1 ≠ 0 := by decide
  have : Fact (Nat.Prime 19) := ⟨by norm_num⟩
  refine ⟨h1, h2, h3, fun v hv c hvc ↦ ?_⟩
  have h0 := S5_eigenvector_charpoly hvc
  rcases smul_eq_zero.mp h0 with hc | hv0
  · exact hphi c hc
  · exact hv hv0

/-- Class 3 (inert `p = 2`, `[NULL]`): `S_5` has ZERO eigenvectors (no 1D invariant subspaces)
    and ZERO quadratic relations `S_5^2 v + a S_5 v + b v = 0` for `v ≠ 0` (no 2D invariant
    subspaces) in `𝔽_2^4`. -/
theorem inert_p2_S5_no_1d_or_2d_invariant :
    (∀ v : Fin 4 → ZMod 2, v ≠ 0 → ∀ c : ZMod 2, S5_mat (ZMod 2) *ᵥ v ≠ c • v) ∧
    (∀ a b : ZMod 2, ∀ v : Fin 4 → ZMod 2, v ≠ 0 →
      ((S5_mat (ZMod 2)) ^ 2 + a • S5_mat (ZMod 2) + b • 1) *ᵥ v ≠ 0) := by
  decide

/-- Class 3 (inert `p = 3`, `[NULL]`): `S_5` has ZERO eigenvectors (no 1D invariant subspaces)
    and every monic quadratic `S_5^2 + a S_5 + b I_4` is invertible in `M_4(𝔽_3)` (no 2D
    invariant subspaces!). -/
theorem inert_p3_S5_no_1d_or_2d_invariant :
    (∀ v : Fin 4 → ZMod 3, v ≠ 0 → ∀ c : ZMod 3, S5_mat (ZMod 3) *ᵥ v ≠ c • v) ∧
    (∀ a b : ZMod 3, ((S5_mat (ZMod 3)) ^ 2 + a • S5_mat (ZMod 3) + b • 1).det ≠ 0) := by
  have hphi : ∀ c : ZMod 3, c ^ 4 + c ^ 3 + c ^ 2 + c + 1 ≠ 0 := by decide
  have : Fact (Nat.Prime 3) := ⟨by norm_num⟩
  refine ⟨fun v hv c hvc ↦ ?_, by decide⟩
  rcases smul_eq_zero.mp (S5_eigenvector_charpoly hvc) with hc | hv0
  · exact hphi c hc
  · exact hv hv0

/-- Explicit Jordan flag basis vectors `f_1, f_2, f_3, f_4 ∈ 𝔽_5^4` for ramified `p = 5`. -/
def flag5_f1 : Fin 4 → ZMod 5 := ![1, 2, 3, 4]
def flag5_f2 : Fin 4 → ZMod 5 := ![1, 3, 1, 0]
def flag5_f3 : Fin 4 → ZMod 5 := ![4, 1, 0, 0]
def flag5_f4 : Fin 4 → ZMod 5 := ![1, 0, 0, 0]

/-- Dual Lagrangian basis vectors `g_1 ∈ F_3^⊥`, `g_2 ∈ F_2^⊥` in `𝔽_5^4`. -/
def flag5_g1 : Fin 4 → ZMod 5 := ![1, 1, 1, 1]
def flag5_g2 : Fin 4 → ZMod 5 := ![0, 1, 2, 3]

/-- Class 4 (ramified `p = 5`): single length-4 Jordan block `(S_5 - I)^4 = 0`,
    `(S_5 - I)^3 ≠ 0`, and 4-step parabolic Jordan flag `F_1 ⊂ F_2 ⊂ F_3 ⊂ 𝔽_5^4`. -/
theorem ramified_p5_S5_jordan_flag :
    let N := S5_mat (ZMod 5) - 1
    N ^ 4 = 0 ∧ N ^ 3 ≠ 0 ∧
    N *ᵥ flag5_f1 = 0 ∧
    N *ᵥ flag5_f2 = (4 : ZMod 5) • flag5_f1 ∧
    N *ᵥ flag5_f3 = flag5_f2 ∧
    N *ᵥ flag5_f4 = flag5_f3 ∧
    (Matrix.of ![flag5_f1, flag5_f2, flag5_f3, flag5_f4]).det ≠ 0 := by
  decide

/-- Ramified `p = 5` exact 25-dim pointwise-fixed abelian subalgebra `𝒜_fix` (`F_1 × F_3^⊥`):
    `F_1` is fixed by `S_5`, `F_3^⊥` is fixed by `S_5⁻ᵀ`, and `b · a = 0` for all
    `(a, b) ∈ F_1 × F_3^⊥`. -/
theorem ramified_p5_Afix_abelian_and_fixed :
    S5_mat (ZMod 5) *ᵥ flag5_f1 = flag5_f1 ∧
    S5_invT_mat (ZMod 5) *ᵥ flag5_g1 = flag5_g1 ∧
    ∀ c d : ZMod 5, dotProduct (d • flag5_g1) (c • flag5_f1) = 0 := by
  decide

/-- Ramified `p = 5` exact 625-dim `P_{S_5}`-invariant maximal abelian Lagrangian `𝒜_Lag`
    (`F_2 × F_2^⊥`): `F_2` is `S_5`-invariant, `F_2^⊥` is `S_5⁻ᵀ`-invariant, and
    `b · a = 0` for all `(a, b) ∈ F_2 × F_2^⊥` (containing `𝒜_fix`). -/
theorem ramified_p5_ALag_invariant_and_abelian :
    S5_mat (ZMod 5) *ᵥ flag5_f2 = flag5_f2 + (4 : ZMod 5) • flag5_f1 ∧
    S5_invT_mat (ZMod 5) *ᵥ flag5_g2 = flag5_g2 - flag5_g1 ∧
    ∀ c1 c2 d1 d2 : ZMod 5,
      dotProduct (d1 • flag5_g1 + d2 • flag5_g2) (c1 • flag5_f1 + c2 • flag5_f2) = 0 := by
  have h1 : S5_mat (ZMod 5) *ᵥ flag5_f2 = flag5_f2 + (4 : ZMod 5) • flag5_f1 := by decide
  have h2 : S5_invT_mat (ZMod 5) *ᵥ flag5_g2 = flag5_g2 - flag5_g1 := by decide
  have hg1f1 : dotProduct flag5_g1 flag5_f1 = 0 := by decide
  have hg1f2 : dotProduct flag5_g1 flag5_f2 = 0 := by decide
  have hg2f1 : dotProduct flag5_g2 flag5_f1 = 0 := by decide
  have hg2f2 : dotProduct flag5_g2 flag5_f2 = 0 := by decide
  refine ⟨h1, h2, fun c1 c2 d1 d2 ↦ ?_⟩
  simp [add_dotProduct, dotProduct_add, smul_dotProduct, dotProduct_smul,
    hg1f1, hg1f2, hg2f1, hg2f2]

end PenroseWeylS5

/-! ## Part II — Non-Commutative 4D Quaternionic `ℍℙ¹ ≅ S⁴`, Unique `p = 2`
    Division-Quaternion Theorem, Hurwitz `2T`, & Icosians `2I` -/

/-! ### II.1 Computable Non-Commutative Quaternion Ring `Quat R` & `DivisionRing (Quat ℚ)` -/

/-- Exact non-commutative Hamilton quaternion ring `ℍ(R) = R ⊕ R i ⊕ R j ⊕ R k`. -/
@[ext]
structure Quat (R : Type*) where
  re : R
  imI : R
  imJ : R
  imK : R
  deriving DecidableEq, Repr

namespace Quat

section RingInstance

variable {R : Type*} [CommRing R]

instance : Zero (Quat R) := ⟨⟨0, 0, 0, 0⟩⟩
instance : One (Quat R) := ⟨⟨1, 0, 0, 0⟩⟩
instance : Add (Quat R) :=
  ⟨fun a b ↦ ⟨a.re + b.re, a.imI + b.imI, a.imJ + b.imJ, a.imK + b.imK⟩⟩
instance : Neg (Quat R) :=
  ⟨fun a ↦ ⟨-a.re, -a.imI, -a.imJ, -a.imK⟩⟩
instance : Sub (Quat R) :=
  ⟨fun a b ↦ ⟨a.re - b.re, a.imI - b.imI, a.imJ - b.imJ, a.imK - b.imK⟩⟩
instance : Mul (Quat R) :=
  ⟨fun a b ↦
    ⟨a.re * b.re - a.imI * b.imI - a.imJ * b.imJ - a.imK * b.imK,
     a.re * b.imI + a.imI * b.re + a.imJ * b.imK - a.imK * b.imJ,
     a.re * b.imJ - a.imI * b.imK + a.imJ * b.re + a.imK * b.imI,
     a.re * b.imK + a.imI * b.imJ - a.imJ * b.imI + a.imK * b.re⟩⟩
instance : NatCast (Quat R) := ⟨fun n ↦ ⟨n, 0, 0, 0⟩⟩
instance : IntCast (Quat R) := ⟨fun n ↦ ⟨n, 0, 0, 0⟩⟩

@[simp] lemma zero_re : (0 : Quat R).re = 0 := rfl
@[simp] lemma zero_imI : (0 : Quat R).imI = 0 := rfl
@[simp] lemma zero_imJ : (0 : Quat R).imJ = 0 := rfl
@[simp] lemma zero_imK : (0 : Quat R).imK = 0 := rfl
@[simp] lemma one_re : (1 : Quat R).re = 1 := rfl
@[simp] lemma one_imI : (1 : Quat R).imI = 0 := rfl
@[simp] lemma one_imJ : (1 : Quat R).imJ = 0 := rfl
@[simp] lemma one_imK : (1 : Quat R).imK = 0 := rfl
@[simp] lemma add_re (a b : Quat R) : (a + b).re = a.re + b.re := rfl
@[simp] lemma add_imI (a b : Quat R) : (a + b).imI = a.imI + b.imI := rfl
@[simp] lemma add_imJ (a b : Quat R) : (a + b).imJ = a.imJ + b.imJ := rfl
@[simp] lemma add_imK (a b : Quat R) : (a + b).imK = a.imK + b.imK := rfl
@[simp] lemma neg_re (a : Quat R) : (-a).re = -a.re := rfl
@[simp] lemma neg_imI (a : Quat R) : (-a).imI = -a.imI := rfl
@[simp] lemma neg_imJ (a : Quat R) : (-a).imJ = -a.imJ := rfl
@[simp] lemma neg_imK (a : Quat R) : (-a).imK = -a.imK := rfl
@[simp] lemma sub_re (a b : Quat R) : (a - b).re = a.re - b.re := rfl
@[simp] lemma sub_imI (a b : Quat R) : (a - b).imI = a.imI - b.imI := rfl
@[simp] lemma sub_imJ (a b : Quat R) : (a - b).imJ = a.imJ - b.imJ := rfl
@[simp] lemma sub_imK (a b : Quat R) : (a - b).imK = a.imK - b.imK := rfl
@[simp] lemma mul_re (a b : Quat R) :
    (a * b).re = a.re * b.re - a.imI * b.imI - a.imJ * b.imJ - a.imK * b.imK := rfl
@[simp] lemma mul_imI (a b : Quat R) :
    (a * b).imI = a.re * b.imI + a.imI * b.re + a.imJ * b.imK - a.imK * b.imJ := rfl
@[simp] lemma mul_imJ (a b : Quat R) :
    (a * b).imJ = a.re * b.imJ - a.imI * b.imK + a.imJ * b.re + a.imK * b.imI := rfl
@[simp] lemma mul_imK (a b : Quat R) :
    (a * b).imK = a.re * b.imK + a.imI * b.imJ - a.imJ * b.imI + a.imK * b.re := rfl
@[simp] lemma natCast_re (n : ℕ) : (n : Quat R).re = n := rfl
@[simp] lemma natCast_imI (n : ℕ) : (n : Quat R).imI = 0 := rfl
@[simp] lemma natCast_imJ (n : ℕ) : (n : Quat R).imJ = 0 := rfl
@[simp] lemma natCast_imK (n : ℕ) : (n : Quat R).imK = 0 := rfl
@[simp] lemma intCast_re (n : ℤ) : (n : Quat R).re = n := rfl
@[simp] lemma intCast_imI (n : ℤ) : (n : Quat R).imI = 0 := rfl
@[simp] lemma intCast_imJ (n : ℤ) : (n : Quat R).imJ = 0 := rfl
@[simp] lemma intCast_imK (n : ℤ) : (n : Quat R).imK = 0 := rfl

instance : Ring (Quat R) where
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
  sub_eq_add_neg a b := by ext <;> simp [sub_eq_add_neg]
  natCast_zero := by ext <;> simp
  natCast_succ n := by ext <;> simp
  intCast_ofNat n := by ext <;> simp
  intCast_negSucc n := by ext <;> simp

/-- Base scalar embedding `r ↦ ⟨r, 0, 0, 0⟩` (central in `Quat R`). -/
def ofBase (r : R) : Quat R := ⟨r, 0, 0, 0⟩

/-- Imaginary quaternion units `i, j, k`. -/
def qI : Quat R := ⟨0, 1, 0, 0⟩
def qJ : Quat R := ⟨0, 0, 1, 0⟩
def qK : Quat R := ⟨0, 0, 0, 1⟩

/-- Quaternion conjugation `q̄ = q_0 - q_1 i - q_2 j - q_3 k`. -/
def conj (q : Quat R) : Quat R := ⟨q.re, -q.imI, -q.imJ, -q.imK⟩

/-- Reduced quaternion norm `N(q) = q_0^2 + q_1^2 + q_2^2 + q_3^2`. -/
def norm (q : Quat R) : R :=
  q.re ^ 2 + q.imI ^ 2 + q.imJ ^ 2 + q.imK ^ 2

@[simp] lemma ofBase_mul (r s : R) : ofBase r * ofBase s = ofBase (r * s) := by
  ext <;> simp [ofBase]

lemma ofBase_comm (r : R) (q : Quat R) : ofBase r * q = q * ofBase r := by
  ext <;> simp [ofBase] <;> ring

/-- Hamilton's fundamental relations `i^2 = j^2 = k^2 = i j k = -1` and `i j = -j i = k`. -/
theorem hamilton_relations :
    (qI : Quat R) ^ 2 = -1 ∧ (qJ : Quat R) ^ 2 = -1 ∧ (qK : Quat R) ^ 2 = -1 ∧
    (qI : Quat R) * qJ = qK ∧ (qJ : Quat R) * qI = -qK ∧
    (qI : Quat R) * qJ * qK = -1 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;> ext <;> simp [sq, qI, qJ, qK]

/-- Conjugation is an involution. -/
theorem conj_involutive (q : Quat R) : q.conj.conj = q := by
  ext <;> simp [conj]

/-- Conjugation is an anti-automorphism: `conj (p * q) = conj q * conj p`. -/
theorem conj_mul (p q : Quat R) : (p * q).conj = q.conj * p.conj := by
  ext <;> simp [conj] <;> ring

/-- `conj (p + q) = conj p + conj q` and `conj (p - q) = conj p - conj q`. -/
lemma conj_add_sub (p q : Quat R) :
    (p + q).conj = p.conj + q.conj ∧ (p - q).conj = p.conj - q.conj := by
  constructor <;> (ext <;> simp [conj] <;> ring)

/-- `q * q̄ = q̄ * q = ofBase (norm q)`. -/
theorem mul_conj (q : Quat R) :
    q * q.conj = ofBase q.norm ∧ q.conj * q = ofBase q.norm := by
  constructor <;> (ext <;> simp [conj, ofBase, norm] <;> ring)

/-- Euler four-square norm multiplicativity: `N(p q) = N(p) N(q)`. -/
theorem norm_mul (p q : Quat R) : (p * q).norm = p.norm * q.norm := by
  simp [norm]
  ring

/-- `N(q̄) = N(q)`. -/
lemma norm_conj (q : Quat R) : q.conj.norm = q.norm := by
  simp [norm, conj]

/-- Cartan denominator norm identity `N(1 - a b̄) = N(1 - ā b) = (1+N(a))(1+N(b))-N(a+b)`. -/
theorem norm_one_sub_mul_conj (a b : Quat R) :
    (1 - a * b.conj).norm = (1 - a.conj * b).norm ∧
    (1 - a * b.conj).norm = (1 + a.norm) * (1 + b.norm) - (a + b).norm := by
  constructor <;> simp [norm, conj] <;> ring

/-- Key non-commutative `(2, 1)` Cartan identity `(1 - b̄ a)(ā + b̄) = (ā + b̄)(1 - a b̄)`. -/
theorem cartan_polar_21_identity (a b : Quat R) :
    (1 - b.conj * a) * (a.conj + b.conj) = (a.conj + b.conj) * (1 - a * b.conj) := by
  ext <;> simp [conj] <;> ring

/-- Conjugate Cartan identity `(1 - a b̄)(a + b) = (a + b)(1 - b̄ a)`. -/
theorem cartan_polar_12_identity (a b : Quat R) :
    (1 - a * b.conj) * (a + b) = (a + b) * (1 - b.conj * a) := by
  ext <;> simp [conj] <;> ring

end RingInstance

/-- Over `ℚ`, the quaternion norm is positive definite: `N(q) = 0 ↔ q = 0`. -/
theorem norm_eq_zero_iff_rat (q : Quat ℚ) : q.norm = 0 ↔ q = 0 := by
  constructor
  · intro h
    have hn : q.re ^ 2 + q.imI ^ 2 + q.imJ ^ 2 + q.imK ^ 2 = 0 := h
    ext <;> (simp only [zero_re, zero_imI, zero_imJ, zero_imK]; nlinarith)
  · intro h; subst h; simp [norm]

instance : Inv (Quat ℚ) :=
  ⟨fun q ↦ ofBase q.norm⁻¹ * q.conj⟩

instance : DivisionRing (Quat ℚ) where
  exists_pair_ne := ⟨0, 1, by intro h; have := congrArg Quat.re h; norm_num at this⟩
  mul_inv_cancel q hq := by
    have hn : q.norm ≠ 0 := fun h0 ↦ hq ((norm_eq_zero_iff_rat q).mp h0)
    change q * (ofBase q.norm⁻¹ * q.conj) = 1
    calc
      q * (ofBase q.norm⁻¹ * q.conj)
          = (q * ofBase q.norm⁻¹) * q.conj := (mul_assoc _ _ _).symm
      _ = (ofBase q.norm⁻¹ * q) * q.conj := by rw [ofBase_comm]
      _ = ofBase q.norm⁻¹ * (q * q.conj) := mul_assoc _ _ _
      _ = ofBase q.norm⁻¹ * ofBase q.norm := by rw [(mul_conj q).1]
      _ = ofBase (q.norm⁻¹ * q.norm) := ofBase_mul _ _
      _ = 1 := by rw [inv_mul_cancel₀ hn]; rfl
  inv_zero := by
    change ofBase (0 : Quat ℚ).norm⁻¹ * (0 : Quat ℚ).conj = 0
    ext <;> simp [norm, conj, ofBase]
  nnqsmul := _
  qsmul := _

lemma inv_eq_ofBase_norm_inv_mul_conj (q : Quat ℚ) :
    q⁻¹ = ofBase q.norm⁻¹ * q.conj := rfl

lemma conj_inv_rat (q : Quat ℚ) : q⁻¹.conj = q.conj⁻¹ := by
  rw [inv_eq_ofBase_norm_inv_mul_conj, inv_eq_ofBase_norm_inv_mul_conj, norm_conj, conj_mul,
    conj_involutive]
  have hcb : (ofBase q.norm⁻¹).conj = ofBase q.norm⁻¹ := by ext <;> simp [conj, ofBase]
  rw [hcb, ofBase_comm]

end Quat

/-! ### II.2 Non-Commutative `ℍℙ¹ ≅ S⁴` Quaternionic Spherical Gyrogroup,
    `Spin(4)` Holonomy, Equatorial Antipodal Witness, & Order-2 Infinity Rules -/

section QuatGyrogroup

open Quat

/-- Unnormalized `Sp(2)` transvection matrix `M(a) = !![1, a; -ā, 1]`. -/
def M_quat {R : Type*} [CommRing R] (a : Quat R) : Matrix (Fin 2) (Fin 2) (Quat R) :=
  !![1, a; -a.conj, 1]

/-- Infinity involution matrix `J_ℍ = !![0, 1; -1, 0]` in `Sp(2)`. -/
def J_quat {R : Type*} [CommRing R] : Matrix (Fin 2) (Fin 2) (Quat R) :=
  !![0, 1; -1, 0]

/-- Non-commutative right-quotient circular addition `a ⊕_ℍ b = (a + b)(1 - ā b)⁻¹`. -/
def qAdd (a b : Quat ℚ) : Quat ℚ :=
  (a + b) * (1 - a.conj * b)⁻¹

/-- Exact square-root-free `Spin(4) = Sp(1) × Sp(1)` gyro-holonomy on `ℍℙ¹ ≅ S⁴`:
    `gyr_ℍ[a, b](w) = (1 - a b̄) w (1 - b̄ a) / |1 - a b̄|²`. -/
def qGyr (a b w : Quat ℚ) : Quat ℚ :=
  ofBase (1 - a * b.conj).norm⁻¹ * ((1 - a * b.conj) * w * (1 - b.conj * a))

/-- `gyr_ℍ[a, b](w) = (1 - a b̄) w (1 - ā b)⁻¹` (`Sp(1) × Sp(1)` left-right action). -/
theorem qGyr_eq_mul_inv (a b w : Quat ℚ) :
    qGyr a b w = (1 - a * b.conj) * w * (1 - a.conj * b)⁻¹ := by
  have hconj : (1 - a.conj * b).conj = 1 - b.conj * a := by
    ext <;> simp [Quat.conj] <;> ring
  rw [qGyr, inv_eq_ofBase_norm_inv_mul_conj, hconj, (norm_one_sub_mul_conj a b).1]
  rw [← mul_assoc, ← mul_assoc]
  calc
    ofBase (1 - a.conj * b).norm⁻¹ * (1 - a * b.conj) * w * (1 - b.conj * a)
        = (1 - a * b.conj) * ofBase (1 - a.conj * b).norm⁻¹ * w * (1 - b.conj * a) := by
            rw [ofBase_comm]
    _ = (1 - a * b.conj) * w * ofBase (1 - a.conj * b).norm⁻¹ * (1 - b.conj * a) := by
            rw [mul_assoc (1 - a * b.conj), ofBase_comm, ← mul_assoc]
    _ = (1 - a * b.conj) * w * (ofBase (1 - a.conj * b).norm⁻¹ * (1 - b.conj * a)) := by
            rw [mul_assoc]

/-- Exact `Sp(2)` Cartan polar factorization over non-commuting quaternions:
    `M(a) M(b) = M(a ⊕_ℍ b) diag(1 - a b̄, 1 - ā b)` whenever `1 - ā b ≠ 0`. -/
theorem cartan_polar_factorization {a b : Quat ℚ} (h : 1 - a.conj * b ≠ 0) :
    M_quat a * M_quat b = M_quat (qAdd a b) * !![1 - a * b.conj, 0; 0, 1 - a.conj * b] := by
  have h1 : 1 - b.conj * a ≠ 0 := by
    intro h0
    apply h
    have hc : (1 - b.conj * a).conj = 0 := by rw [h0]; rfl
    have heq : (1 - b.conj * a).conj = 1 - a.conj * b := by ext <;> simp [Quat.conj] <;> ring
    rwa [heq] at hc
  apply Matrix.ext; intro i j
  fin_cases i <;> fin_cases j
  · simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two, sub_eq_add_neg]
  · simp [M_quat, qAdd, Matrix.mul_apply, Fin.sum_univ_two]
    rw [mul_assoc, inv_mul_cancel₀ h, mul_one, add_comm]
  · simp [M_quat, qAdd, Matrix.mul_apply, Fin.sum_univ_two]
    have hc : ((a + b) * (1 - a.conj * b)⁻¹).conj =
        (1 - b.conj * a)⁻¹ * (a.conj + b.conj) := by
      rw [Quat.conj_mul, (conj_add_sub a b).1, conj_inv_rat]
      congr 2
      ext <;> simp [Quat.conj] <;> ring
    rw [hc, mul_assoc, ← cartan_polar_21_identity a b, ← mul_assoc,
      inv_mul_cancel₀ h1, one_mul]
    abel
  · simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two]
    abel

/-- `gyr_ℍ[a, b]` is an exact norm-preserving `SO(4)` isometry whenever `1 - a b̄ ≠ 0`. -/
theorem qGyr_norm_preserving {a b w : Quat ℚ} (h : 1 - a * b.conj ≠ 0) :
    (qGyr a b w).norm = w.norm := by
  have hn : (1 - a * b.conj).norm ≠ 0 := fun h0 ↦ h ((norm_eq_zero_iff_rat _).mp h0)
  have hnb : (1 - b.conj * a).norm = (1 - a * b.conj).norm := by
    have : (1 - b.conj * a) = (1 - a.conj * b).conj := by ext <;> simp [Quat.conj] <;> ring
    rw [this, norm_conj, ← (norm_one_sub_mul_conj a b).1]
  have hof : ∀ r : ℚ, (ofBase r).norm = r ^ 2 := by intro r; simp [ofBase, Quat.norm]
  simp only [qGyr, Quat.norm_mul, hof, hnb]
  field_simp [hn]

/-- `gyr_ℍ[b, a]` is the exact two-sided inverse of `gyr_ℍ[a, b]`. -/
theorem qGyr_inv_eq_swap {a b w : Quat ℚ} (h : 1 - a.conj * b ≠ 0) :
    qGyr b a (qGyr a b w) = w := by
  have h' : 1 - a * b.conj ≠ 0 := by
    intro h0
    have hn : (1 - a.conj * b).norm = 0 := by
      rw [← (norm_one_sub_mul_conj a b).1, h0]; simp [Quat.norm]
    exact h ((norm_eq_zero_iff_rat _).mp hn)
  have hba : 1 - b * a.conj = (1 - a * b.conj).conj := by ext <;> simp [Quat.conj] <;> ring
  have hba' : 1 - b.conj * a = (1 - a.conj * b).conj := by ext <;> simp [Quat.conj] <;> ring
  have hn : (1 - a * b.conj).norm ≠ 0 := fun h0 ↦ h' ((norm_eq_zero_iff_rat _).mp h0)
  rw [qGyr_eq_mul_inv, qGyr_eq_mul_inv, hba, hba', ← conj_inv_rat]
  have hL : (1 - a * b.conj).conj * (1 - a * b.conj) = ofBase (1 - a * b.conj).norm :=
    (mul_conj _).2
  have hR : (1 - a.conj * b)⁻¹ * (1 - a.conj * b)⁻¹.conj =
      ofBase (1 - a * b.conj).norm⁻¹ := by
    rw [inv_eq_ofBase_norm_inv_mul_conj, Quat.conj_mul, conj_involutive]
    have hcb : (ofBase (1 - a.conj * b).norm⁻¹).conj = ofBase (1 - a.conj * b).norm⁻¹ := by
      ext <;> simp [Quat.conj, ofBase]
    rw [hcb, ← mul_assoc, mul_assoc (ofBase _), ← ofBase_comm, ← mul_assoc, ofBase_mul,
      (mul_conj _).2, ofBase_mul, ← (norm_one_sub_mul_conj a b).1]
    congr 1
    field_simp [hn]
  calc
    (1 - a * b.conj).conj * ((1 - a * b.conj) * w * (1 - a.conj * b)⁻¹) *
        (1 - a.conj * b)⁻¹.conj
        = ((1 - a * b.conj).conj * (1 - a * b.conj)) * w *
          ((1 - a.conj * b)⁻¹ * (1 - a.conj * b)⁻¹.conj) := by noncomm_ring
    _ = ofBase (1 - a * b.conj).norm * w * ofBase (1 - a * b.conj).norm⁻¹ := by
          rw [hL, hR]
    _ = ofBase (1 - a * b.conj).norm * ofBase (1 - a * b.conj).norm⁻¹ * w := by
          rw [mul_assoc, ← ofBase_comm _ w, ← mul_assoc]
    _ = ofBase ((1 - a * b.conj).norm * (1 - a * b.conj).norm⁻¹) * w := by rw [ofBase_mul]
    _ = w := by rw [mul_inv_cancel₀ hn]; exact one_mul w

/-- Basic quaternionic gyrogroup identities: identity `0`, inverse `-a`, automorphic inverse,
    and trivial gyrations `gyr[0, b] = gyr[a, 0] = id`. -/
theorem qAdd_basic_axioms (a b w : Quat ℚ) :
    qAdd a 0 = a ∧ qAdd 0 b = b ∧ qAdd a (-a) = 0 ∧
    qAdd (-a) (-b) = -qAdd a b ∧ qGyr 0 b w = w ∧ qGyr a 0 w = w := by
  have hc0 : (0 : Quat ℚ).conj = 0 := by ext <;> simp [Quat.conj]
  have hob1 : ofBase (1 : ℚ) = 1 := rfl
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp [qAdd]
  · simp [qAdd, hc0]
  · simp [qAdd]
  · simp only [qAdd]
    have hneg : (-a).conj = -a.conj := by ext <;> simp [Quat.conj]
    rw [hneg, neg_mul_neg, ← neg_add, neg_mul]
  · simp [qGyr, Quat.norm, hob1]
  · simp [qGyr, hc0, Quat.norm, hob1]

/-- Non-commutative quaternionic gyrocommutativity: `a ⊕_ℍ b = gyr_ℍ[a, b](b ⊕_ℍ a)`. -/
theorem qAdd_gyrocomm {a b : Quat ℚ} (h : 1 - b.conj * a ≠ 0) :
    qAdd a b = qGyr a b (qAdd b a) := by
  rw [qGyr_eq_mul_inv, qAdd, qAdd, add_comm b a]
  calc
    (a + b) * (1 - a.conj * b)⁻¹
        = (a + b) * ((1 - b.conj * a) * (1 - b.conj * a)⁻¹) * (1 - a.conj * b)⁻¹ := by
            rw [mul_inv_cancel₀ h, mul_one]
    _ = ((a + b) * (1 - b.conj * a)) * (1 - b.conj * a)⁻¹ * (1 - a.conj * b)⁻¹ := by
            noncomm_ring
    _ = ((1 - a * b.conj) * (a + b)) * (1 - b.conj * a)⁻¹ * (1 - a.conj * b)⁻¹ := by
            rw [cartan_polar_12_identity a b]
    _ = (1 - a * b.conj) * ((a + b) * (1 - b.conj * a)⁻¹) * (1 - a.conj * b)⁻¹ := by
            noncomm_ring

/-- Quaternionic left cancellation: `(-a) ⊕_ℍ (a ⊕_ℍ b) = b` on non-antipodal locus. -/
theorem qAdd_left_cancel {a b : Quat ℚ} (h1 : 1 - a.conj * b ≠ 0)
    (h2 : 1 - (-a).conj * qAdd a b ≠ 0) :
    qAdd (-a) (qAdd a b) = b := by
  have hM : M_quat (-a) * M_quat a =
      ofBase (1 + a.norm) • (1 : Matrix (Fin 2) (Fin 2) (Quat ℚ)) := by
    apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      (simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two, Quat.conj, ofBase, Quat.norm];
       try (ext <;> simp <;> ring))
  have hprod : M_quat (-a) * (M_quat a * M_quat b) =
      M_quat (qAdd (-a) (qAdd a b)) *
        (!![1 - (-a) * (qAdd a b).conj, 0; 0, 1 - (-a).conj * qAdd a b] *
          !![1 - a * b.conj, 0; 0, 1 - a.conj * b]) := by
    rw [cartan_polar_factorization h1, ← Matrix.mul_assoc, cartan_polar_factorization h2,
      Matrix.mul_assoc]
  have hL : M_quat (-a) * (M_quat a * M_quat b) =
      ofBase (1 + a.norm) • M_quat b := by
    rw [← Matrix.mul_assoc, hM, smul_mul_assoc, one_mul]
  rw [hL] at hprod
  have h01 := congrFun (congrFun hprod 0) 1
  have h11 := congrFun (congrFun hprod 1) 1
  simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two] at h01 h11
  have h1a : ofBase (1 + a.norm) ≠ 0 := by
    intro h0
    have hre := congrArg Quat.re h0
    simp only [ofBase, zero_re, Quat.norm] at hre
    nlinarith
  have hd : (1 - (-a).conj * qAdd a b) * (1 - a.conj * b) ≠ 0 := mul_ne_zero h2 h1
  calc
    qAdd (-a) (qAdd a b)
        = qAdd (-a) (qAdd a b) * ((1 - (-a).conj * qAdd a b) * (1 - a.conj * b)) *
          ((1 - (-a).conj * qAdd a b) * (1 - a.conj * b))⁻¹ := by
            rw [mul_assoc, mul_inv_cancel₀ hd, mul_one]
    _ = (ofBase (1 + a.norm) * b) * (ofBase (1 + a.norm))⁻¹ := by
            rw [← h01, ← h11]
    _ = b * (ofBase (1 + a.norm) * (ofBase (1 + a.norm))⁻¹) := by
            rw [ofBase_comm, mul_assoc]
    _ = b := by rw [mul_inv_cancel₀ h1a, mul_one]

/-- Exact diagonal conjugation of `M_quat` by `Sp(1) × Sp(1)` yields `gyr_ℍ`. -/
lemma diag_mul_M_quat {p q c : Quat ℚ} (hpq : p.norm = q.norm) (hq : q ≠ 0) :
    !![p, 0; 0, q] * M_quat c = M_quat (p * c * q⁻¹) * !![p, 0; 0, q] := by
  have hn : q.norm ≠ 0 := fun h0 ↦ hq ((norm_eq_zero_iff_rat q).mp h0)
  apply Matrix.ext; intro i j
  fin_cases i <;> fin_cases j
  · simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two]
  · simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two]
    rw [mul_assoc, inv_mul_cancel₀ hq, mul_one]
  · simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two]
    rw [Quat.conj_mul, Quat.conj_mul, conj_inv_rat]
    have hpconj : p.conj * p = ofBase q.norm := by rw [(mul_conj p).2, hpq]
    have hqinv : q.conj⁻¹ * ofBase q.norm = q := by
      rw [inv_eq_ofBase_norm_inv_mul_conj, norm_conj, conj_involutive,
        mul_assoc, ofBase_comm, mul_assoc, ofBase_mul, mul_inv_cancel₀ hn]
      exact mul_one q
    calc
      q * c.conj = q.conj⁻¹ * ofBase q.norm * c.conj := by rw [hqinv]
      _ = q.conj⁻¹ * c.conj * ofBase q.norm := by rw [mul_assoc, ofBase_comm, ← mul_assoc]
      _ = q.conj⁻¹ * c.conj * (p.conj * p) := by rw [hpconj]
      _ = q.conj⁻¹ * (c.conj * p.conj) * p := by noncomm_ring
  · simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two]

/-- Exact non-commutative quaternionic left gyroassociativity on `ℍℙ¹ ≅ S⁴`:
    `a ⊕_ℍ (b ⊕_ℍ c) = (a ⊕_ℍ b) ⊕_ℍ gyr_ℍ[a,b](c)` on the non-antipodal locus. -/
theorem qAdd_left_gyroassoc {a b c : Quat ℚ}
    (hab : 1 - a.conj * b ≠ 0) (hbc : 1 - b.conj * c ≠ 0)
    (hL : 1 - a.conj * qAdd b c ≠ 0)
    (hR : 1 - (qAdd a b).conj * qGyr a b c ≠ 0) :
    qAdd a (qAdd b c) = qAdd (qAdd a b) (qGyr a b c) := by
  have h1 : M_quat a * (M_quat b * M_quat c) =
      M_quat (qAdd a (qAdd b c)) *
        (!![1 - a * (qAdd b c).conj, 0; 0, 1 - a.conj * qAdd b c] *
          !![1 - b * c.conj, 0; 0, 1 - b.conj * c]) := by
    rw [cartan_polar_factorization hbc, ← Matrix.mul_assoc, cartan_polar_factorization hL,
      Matrix.mul_assoc]
  have h2 : (M_quat a * M_quat b) * M_quat c =
      M_quat (qAdd (qAdd a b) (qGyr a b c)) *
        (!![1 - qAdd a b * (qGyr a b c).conj, 0; 0, 1 - (qAdd a b).conj * qGyr a b c] *
          !![1 - a * b.conj, 0; 0, 1 - a.conj * b]) := by
    rw [cartan_polar_factorization hab, Matrix.mul_assoc,
      diag_mul_M_quat (norm_one_sub_mul_conj a b).1 hab, ← qGyr_eq_mul_inv a b c,
      ← Matrix.mul_assoc, cartan_polar_factorization hR, Matrix.mul_assoc]
  have heq : M_quat (qAdd a (qAdd b c)) *
      (!![1 - a * (qAdd b c).conj, 0; 0, 1 - a.conj * qAdd b c] *
        !![1 - b * c.conj, 0; 0, 1 - b.conj * c]) =
      M_quat (qAdd (qAdd a b) (qGyr a b c)) *
      (!![1 - qAdd a b * (qGyr a b c).conj, 0; 0, 1 - (qAdd a b).conj * qGyr a b c] *
        !![1 - a * b.conj, 0; 0, 1 - a.conj * b]) := by
    rw [← h1, ← h2, Matrix.mul_assoc]
  have h01 := congrFun (congrFun heq 0) 1
  have h11 := congrFun (congrFun heq 1) 1
  simp [M_quat, Matrix.mul_apply, Fin.sum_univ_two] at h01 h11
  have hd : (1 - a.conj * qAdd b c) * (1 - b.conj * c) ≠ 0 := mul_ne_zero hL hbc
  rw [← h11] at h01
  exact mul_right_cancel₀ hd h01

/-- Exact quaternionic left loop property: `gyr_ℍ[a ⊕_ℍ b, b] = gyr_ℍ[a, b]` on the
    non-antipodal locus (`1 - |b|² - 2 Re(a b̄) ≠ 0`). -/
theorem qGyr_left_loop {a b w : Quat ℚ} (hab : 1 - a.conj * b ≠ 0)
    (hs : 1 - b.norm - (a * b.conj + b * a.conj).re ≠ 0) :
    qGyr (qAdd a b) b w = qGyr a b w := by
  have hnab : (1 - a * b.conj).norm ≠ 0 := by
    rw [(norm_one_sub_mul_conj a b).1]
    exact fun h0 ↦ hab ((norm_eq_zero_iff_rat _).mp h0)
  set s : ℚ := 1 - b.norm - (a * b.conj + b * a.conj).re
  have hsc : ofBase s = 1 - ofBase b.norm - (a * b.conj + b * a.conj) := by
    ext <;> simp [s, ofBase, Quat.norm, Quat.conj] <;> ring
  have hL : 1 - qAdd a b * b.conj = ofBase (s / (1 - a * b.conj).norm) * (1 - a * b.conj) := by
    have hconj : (1 - a.conj * b).conj = 1 - b.conj * a := by ext <;> simp [Quat.conj] <;> ring
    have hmul : ofBase (1 - a * b.conj).norm * (1 - qAdd a b * b.conj) =
        ofBase s * (1 - a * b.conj) := by
      rw [qAdd, inv_eq_ofBase_norm_inv_mul_conj, hconj, ← (norm_one_sub_mul_conj a b).1]
      have hterm : ofBase (1 - a * b.conj).norm *
          ((a + b) * (ofBase (1 - a * b.conj).norm⁻¹ * (1 - b.conj * a)) * b.conj) =
          (1 - a * b.conj) * (a * b.conj + ofBase b.norm) := by
        have hmove : (a + b) * (ofBase (1 - a * b.conj).norm⁻¹ * (1 - b.conj * a)) =
            ofBase (1 - a * b.conj).norm⁻¹ * ((a + b) * (1 - b.conj * a)) := by
          rw [← mul_assoc, ← ofBase_comm (1 - a * b.conj).norm⁻¹ (a + b), mul_assoc]
        have h1eq : ofBase (1 - a * b.conj).norm * ofBase (1 - a * b.conj).norm⁻¹ = 1 := by
          rw [ofBase_mul, mul_inv_cancel₀ hnab]; rfl
        calc
          ofBase (1 - a * b.conj).norm *
              ((a + b) * (ofBase (1 - a * b.conj).norm⁻¹ * (1 - b.conj * a)) * b.conj)
              = (ofBase (1 - a * b.conj).norm * ofBase (1 - a * b.conj).norm⁻¹) *
                (((a + b) * (1 - b.conj * a)) * b.conj) := by
                  rw [hmove, mul_assoc (ofBase (1 - a * b.conj).norm⁻¹), ← mul_assoc]
          _ = ((1 - a * b.conj) * (a + b)) * b.conj := by
                rw [h1eq, one_mul, cartan_polar_12_identity a b]
          _ = (1 - a * b.conj) * (a * b.conj + b * b.conj) := by noncomm_ring
          _ = (1 - a * b.conj) * (a * b.conj + ofBase b.norm) := by rw [(mul_conj b).1]
      rw [mul_sub, mul_one, hterm, ← (mul_conj (1 - a * b.conj)).1]
      have h1ab : (1 - a * b.conj).conj = 1 - b * a.conj := by ext <;> simp [Quat.conj] <;> ring
      rw [h1ab, ← mul_sub, ofBase_comm, hsc]
      noncomm_ring
    have hinv : ofBase (1 - a * b.conj).norm⁻¹ * ofBase (1 - a * b.conj).norm = 1 := by
      rw [ofBase_mul, inv_mul_cancel₀ hnab]; rfl
    calc
      1 - qAdd a b * b.conj
          = ofBase (1 - a * b.conj).norm⁻¹ *
            (ofBase (1 - a * b.conj).norm * (1 - qAdd a b * b.conj)) := by
              rw [← mul_assoc, hinv, one_mul]
      _ = ofBase (1 - a * b.conj).norm⁻¹ * (ofBase s * (1 - a * b.conj)) := by rw [hmul]
      _ = ofBase (s / (1 - a * b.conj).norm) * (1 - a * b.conj) := by
            rw [← mul_assoc, ofBase_mul, div_eq_mul_inv, mul_comm]
  have hR : 1 - (qAdd a b).conj * b = ofBase (s / (1 - a * b.conj).norm) * (1 - a.conj * b) := by
    have hmul : ofBase (1 - a * b.conj).norm * (1 - (qAdd a b).conj * b) =
        ofBase s * (1 - a.conj * b) := by
      have hc : (qAdd a b).conj =
          ofBase (1 - a * b.conj).norm⁻¹ * ((1 - a.conj * b) * (a.conj + b.conj)) := by
        rw [qAdd, Quat.conj_mul, (conj_add_sub a b).1, conj_inv_rat,
          inv_eq_ofBase_norm_inv_mul_conj, norm_conj, ← (norm_one_sub_mul_conj a b).1,
          conj_involutive, mul_assoc]
      have hterm : ofBase (1 - a * b.conj).norm * ((qAdd a b).conj * b) =
          (a.conj * b + ofBase b.norm) * (1 - a.conj * b) := by
        have hba_id : (1 - a.conj * b) * (a.conj + b.conj) * b =
            (a.conj * b + ofBase b.norm) * (1 - a.conj * b) := by
          ext <;> simp [Quat.conj, ofBase, Quat.norm] <;> ring
        have h1eq : ofBase (1 - a * b.conj).norm * ofBase (1 - a * b.conj).norm⁻¹ = 1 := by
          rw [ofBase_mul, mul_inv_cancel₀ hnab]; rfl
        calc
          ofBase (1 - a * b.conj).norm * ((qAdd a b).conj * b)
              = (ofBase (1 - a * b.conj).norm * ofBase (1 - a * b.conj).norm⁻¹) *
                ((1 - a.conj * b) * (a.conj + b.conj) * b) := by
                  rw [hc, mul_assoc (ofBase (1 - a * b.conj).norm⁻¹), ← mul_assoc]
          _ = (1 - a.conj * b) * (a.conj + b.conj) * b := by rw [h1eq, one_mul]
          _ = (a.conj * b + ofBase b.norm) * (1 - a.conj * b) := hba_id
      rw [mul_sub, mul_one, hterm, (norm_one_sub_mul_conj a b).1, ← (mul_conj (1 - a.conj * b)).2]
      have h1ab : (1 - a.conj * b).conj = 1 - b.conj * a := by ext <;> simp [Quat.conj] <;> ring
      rw [h1ab, ← sub_mul]
      have hsc' : (1 - b.conj * a) - (a.conj * b + ofBase b.norm) = ofBase s := by
        ext <;> simp [s, ofBase, Quat.norm, Quat.conj] <;> ring
      rw [hsc']
    have hinv : ofBase (1 - a * b.conj).norm⁻¹ * ofBase (1 - a * b.conj).norm = 1 := by
      rw [ofBase_mul, inv_mul_cancel₀ hnab]; rfl
    calc
      1 - (qAdd a b).conj * b
          = ofBase (1 - a * b.conj).norm⁻¹ *
            (ofBase (1 - a * b.conj).norm * (1 - (qAdd a b).conj * b)) := by
              rw [← mul_assoc, hinv, one_mul]
      _ = ofBase (1 - a * b.conj).norm⁻¹ * (ofBase s * (1 - a.conj * b)) := by rw [hmul]
      _ = ofBase (s / (1 - a * b.conj).norm) * (1 - a.conj * b) := by
            rw [← mul_assoc, ofBase_mul, div_eq_mul_inv, mul_comm]
  set lam : ℚ := s / (1 - a * b.conj).norm
  have hlam : lam ≠ 0 := div_ne_zero hs hnab
  have hlam_inv : (ofBase lam)⁻¹ = ofBase lam⁻¹ := by
    rw [inv_eq_ofBase_norm_inv_mul_conj]
    ext <;> simp [ofBase, Quat.norm, Quat.conj]
    field_simp [hlam]
  rw [qGyr_eq_mul_inv, qGyr_eq_mul_inv, hL, hR, _root_.mul_inv_rev, hlam_inv]
  have h1lam : ofBase lam * ofBase lam⁻¹ = 1 := by
    rw [ofBase_mul, mul_inv_cancel₀ hlam]; rfl
  calc
    ofBase lam * (1 - a * b.conj) * w * ((1 - a.conj * b)⁻¹ * ofBase lam⁻¹)
        = (ofBase lam * ((1 - a * b.conj) * w * (1 - a.conj * b)⁻¹)) * ofBase lam⁻¹ := by
            noncomm_ring
    _ = ((1 - a * b.conj) * w * (1 - a.conj * b)⁻¹) * (ofBase lam * ofBase lam⁻¹) := by
            rw [ofBase_comm lam, mul_assoc]
    _ = (1 - a * b.conj) * w * (1 - a.conj * b)⁻¹ := by rw [h1lam, mul_one]

/-- Explicit equatorial antipodal witness on `S³ ⊂ S⁴`:
    `i ⊕ j = j`, `j ⊕ i = i`, `gyr[i, j](i) = j`, and `1 - j̄ j = 0` (`j ⊕ j = ∞`). -/
theorem equatorial_antipodal_witness :
    qAdd qI qJ = qJ ∧ qAdd qJ qI = qI ∧ qGyr qI qJ qI = qJ ∧
    1 - (qJ : Quat ℚ).conj * qJ = 0 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · ext <;>
      (simp [qAdd, inv_eq_ofBase_norm_inv_mul_conj, qI, qJ, Quat.conj, Quat.norm, ofBase];
       try norm_num)
  · ext <;>
      (simp [qAdd, inv_eq_ofBase_norm_inv_mul_conj, qI, qJ, Quat.conj, Quat.norm, ofBase];
       try norm_num)
  · ext <;> simp [qGyr, qI, qJ, Quat.conj, Quat.norm, ofBase]
  · ext <;> simp [qJ, Quat.conj]

/-- Exact order-2 infinity rules on `ℍℙ¹ ≅ S⁴` (with genuine non-commutative left-vs-right
    asymmetry `a ⊕_ℍ ∞ = -ā⁻¹ ≠ -a⁻¹ = ∞ ⊕_ℍ a` when `a ∉ ℝ`):
    `M(a)[1:0]_R = [-ā⁻¹:1]_R`, `J[a:1]_R = [-a⁻¹:1]_R`, `J[1:0]_R = [0:1]_R`. -/
theorem quat_infinity_rules (a : Quat ℚ) (ha : a ≠ 0) :
    M_quat a *ᵥ ![1, 0] = ![-(a.conj⁻¹) * (-a.conj), 1 * (-a.conj)] ∧
    (J_quat (R := ℚ)) *ᵥ ![a, 1] = ![-a⁻¹ * (-a), 1 * (-a)] ∧
    (J_quat (R := ℚ)) *ᵥ ![1, 0] = ![0, -1] ∧
    -(qI : Quat ℚ).conj⁻¹ ≠ -(qI : Quat ℚ)⁻¹ := by
  have hca : a.conj ≠ 0 := fun h0 ↦ ha (by rw [← conj_involutive a, h0]; rfl)
  refine ⟨?_, ?_, ?_, ?_⟩
  · funext i; fin_cases i
    · simp [M_quat, Matrix.mulVec, dotProduct, Fin.sum_univ_two, inv_mul_cancel₀ hca]
    · simp [M_quat, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  · funext i; fin_cases i
    · simp [J_quat, Matrix.mulVec, dotProduct, Fin.sum_univ_two, inv_mul_cancel₀ ha]
    · simp [J_quat, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  · funext i; fin_cases i <;> simp [J_quat, Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  · intro h
    have hi := congrArg Quat.imI h
    simp [inv_eq_ofBase_norm_inv_mul_conj, qI, Quat.conj, Quat.norm, ofBase] at hi
    norm_num at hi

end QuatGyrogroup

/-! ### II.3 Unique `p = 2` Division-Quaternion Theorem -/

section UniqueP2Quat

/-- Unique `p = 2` mod-8 anisotropy: `x_0^2 + x_1^2 + x_2^2 + x_3^2 ≡ 0 (mod 8)` forces
    EVERY coordinate to be even (proving `ℍ_{ℚ_2}` is a division algebra!). -/
theorem padic2_quat_mod8_anisotropic (x0 x1 x2 x3 : ZMod 8)
    (h : x0 ^ 2 + x1 ^ 2 + x2 ^ 2 + x3 ^ 2 = 0) :
    x0.val % 2 = 0 ∧ x1.val % 2 = 0 ∧ x2.val % 2 = 0 ∧ x3.val % 2 = 0 := by
  have hsq : ∀ x : ZMod 8,
      (x.val % 2 = 0 ∧ (x ^ 2 = 0 ∨ x ^ 2 = 4)) ∨ (x.val % 2 = 1 ∧ x ^ 2 = 1) := by decide
  have hcheck : ∀ s0 s1 s2 s3 : ZMod 8,
      (s0 = 0 ∨ s0 = 4 ∨ s0 = 1) → (s1 = 0 ∨ s1 = 4 ∨ s1 = 1) →
      (s2 = 0 ∨ s2 = 4 ∨ s2 = 1) → (s3 = 0 ∨ s3 = 4 ∨ s3 = 1) →
      s0 + s1 + s2 + s3 = 0 → s0 ≠ 1 ∧ s1 ≠ 1 ∧ s2 ≠ 1 ∧ s3 ≠ 1 := by
    intro s0 s1 s2 s3 h0 h1 h2 h3 hs
    rcases h0 with rfl | rfl | rfl <;> rcases h1 with rfl | rfl | rfl <;>
      rcases h2 with rfl | rfl | rfl <;> rcases h3 with rfl | rfl | rfl <;>
      revert hs <;> decide
  have h0 := hsq x0; have h1 := hsq x1; have h2 := hsq x2; have h3 := hsq x3
  have hs0 : x0 ^ 2 = 0 ∨ x0 ^ 2 = 4 ∨ x0 ^ 2 = 1 := by
    rcases h0 with ⟨_, h0' | h0'⟩ | ⟨_, h0'⟩ <;> simp [h0']
  have hs1 : x1 ^ 2 = 0 ∨ x1 ^ 2 = 4 ∨ x1 ^ 2 = 1 := by
    rcases h1 with ⟨_, h1' | h1'⟩ | ⟨_, h1'⟩ <;> simp [h1']
  have hs2 : x2 ^ 2 = 0 ∨ x2 ^ 2 = 4 ∨ x2 ^ 2 = 1 := by
    rcases h2 with ⟨_, h2' | h2'⟩ | ⟨_, h2'⟩ <;> simp [h2']
  have hs3 : x3 ^ 2 = 0 ∨ x3 ^ 2 = 4 ∨ x3 ^ 2 = 1 := by
    rcases h3 with ⟨_, h3' | h3'⟩ | ⟨_, h3'⟩ <;> simp [h3']
  obtain ⟨hn0, hn1, hn2, hn3⟩ := hcheck _ _ _ _ hs0 hs1 hs2 hs3 h
  refine ⟨?_, ?_, ?_, ?_⟩
  · rcases h0 with ⟨he, _⟩ | ⟨_, ho⟩; exact he; exact absurd ho hn0
  · rcases h1 with ⟨he, _⟩ | ⟨_, ho⟩; exact he; exact absurd ho hn1
  · rcases h2 with ⟨he, _⟩ | ⟨_, ho⟩; exact he; exact absurd ho hn2
  · rcases h3 with ⟨he, _⟩ | ⟨_, ho⟩; exact he; exact absurd ho hn3

/-- Explicit `2×2` splitting algebra homomorphism `Φ_{x, y} : ℍ(R) → M_2(R)` whenever
    `x^2 + y^2 = -1`. -/
def splitQuatMat {R : Type*} [CommRing R] (x y : R) (q : Quat R) : Matrix (Fin 2) (Fin 2) R :=
  !![q.re + q.imI * x + q.imK * y, q.imI * y - q.imJ - q.imK * x;
     q.imI * y + q.imJ - q.imK * x, q.re - q.imI * x - q.imK * y]

/-- Whenever `x^2 + y^2 = -1`, `splitQuatMat x y` is a ring homomorphism with
    `det (splitQuatMat x y q) = N(q)` and explicit nonzero zero-divisor `1 + x i + y k`. -/
theorem splitQuatMat_hom_and_zero_divisor {R : Type*} [CommRing R] {x y : R}
    (hxy : x ^ 2 + y ^ 2 = -1) (p q : Quat R) :
    splitQuatMat x y (p * q) = splitQuatMat x y p * splitQuatMat x y q ∧
    (splitQuatMat x y q).det = q.norm ∧
    (⟨1, x, 0, y⟩ : Quat R) * (⟨1, x, 0, y⟩ : Quat R).conj = 0 := by
  refine ⟨?_, ?_, ?_⟩
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      simp [splitQuatMat, Matrix.mul_apply, Fin.sum_univ_two]
    · linear_combination -(p.imI * q.imI + p.imK * q.imK) * hxy
    · linear_combination (p.imI * q.imK - p.imK * q.imI) * hxy
    · linear_combination -(p.imI * q.imK - p.imK * q.imI) * hxy
    · linear_combination -(p.imI * q.imI + p.imK * q.imK) * hxy
  · simp [splitQuatMat, Matrix.det_fin_two, Quat.norm]
    linear_combination -(q.imI ^ 2 + q.imK ^ 2) * hxy
  · rw [(Quat.mul_conj _).1]
    ext <;> simp [Quat.ofBase, Quat.norm]
    linear_combination hxy

/-- Universal Odd-Prime Pigeonhole Theorem: for EVERY odd prime `p`, there exist
    `x, y ∈ ZMod p` with `x^2 + y^2 = -1`, splitting quaternion algebras over odd `p`. -/
theorem odd_prime_exists_sq_add_sq_eq_neg_one (p : ℕ) [Fact p.Prime] (hp2 : p ≠ 2) :
    ∃ x y : ZMod p, x ^ 2 + y ^ 2 = -1 := by
  let S : Finset (ZMod p) := Finset.univ.image (fun x : ZMod p ↦ x ^ 2)
  let T : Finset (ZMod p) := Finset.univ.image (fun y : ZMod p ↦ -1 - y ^ 2)
  have hS_card : p + 1 ≤ 2 * S.card := by
    have h0 : (0 : ZMod p) ∈ S := Finset.mem_image.mpr ⟨0, Finset.mem_univ 0, by simp⟩
    have hsub : (Finset.univ.erase (0 : ZMod p)).card ≤ 2 * (S.erase 0).card := by
      have hmaps : ∀ a ∈ Finset.univ.erase (0 : ZMod p), a ^ 2 ∈ S.erase 0 := by
        intro a ha
        have ha0 : a ≠ 0 := (Finset.mem_erase.mp ha).1
        exact Finset.mem_erase.mpr ⟨pow_ne_zero 2 ha0,
          Finset.mem_image.mpr ⟨a, Finset.mem_univ a, rfl⟩⟩
      have hfib : ∀ b ∈ S.erase 0,
          ((Finset.univ.erase (0 : ZMod p)).filter (fun a ↦ a ^ 2 = b)).card ≤ 2 := by
        intro b hb
        obtain ⟨a0, _, rfl⟩ := Finset.mem_image.mp (Finset.mem_of_mem_erase hb)
        have hsub2 : (Finset.univ.erase (0 : ZMod p)).filter (fun a ↦ a ^ 2 = a0 ^ 2) ⊆
            {a0, -a0} := by
          intro a ha
          have heq : a ^ 2 = a0 ^ 2 := (Finset.mem_filter.mp ha).2
          rcases sq_eq_sq_iff_eq_or_eq_neg.mp heq with rfl | rfl <;> simp
        exact (Finset.card_le_card hsub2).trans (Finset.card_le_two)
      calc
        (Finset.univ.erase (0 : ZMod p)).card
            = ∑ b ∈ S.erase 0,
                ((Finset.univ.erase (0 : ZMod p)).filter (fun a ↦ a ^ 2 = b)).card :=
              Finset.card_eq_sum_card_fiberwise hmaps
        _ ≤ ∑ _b ∈ S.erase 0, 2 := Finset.sum_le_sum hfib
        _ = 2 * (S.erase 0).card := by rw [Finset.sum_const, smul_eq_mul, mul_comm]
    have hcard_univ : (Finset.univ : Finset (ZMod p)).card = p := ZMod.card p
    have hpos : 1 ≤ p := (Fact.out : p.Prime).one_le
    have h1 : (Finset.univ.erase (0 : ZMod p)).card = p - 1 := by
      rw [Finset.card_erase_of_mem (Finset.mem_univ 0), hcard_univ]
    have h2 : (S.erase 0).card = S.card - 1 := Finset.card_erase_of_mem h0
    have hSc : 1 ≤ S.card := Finset.card_pos.mpr ⟨0, h0⟩
    omega
  have hT_eq : T.card = S.card := by
    have hT : T = S.image (fun s ↦ -1 - s) := by
      ext z
      simp only [T, S, Finset.mem_image, Finset.mem_univ, true_and]
      constructor
      · rintro ⟨y, rfl⟩; exact ⟨y ^ 2, ⟨y, rfl⟩, rfl⟩
      · rintro ⟨s, ⟨y, rfl⟩, rfl⟩; exact ⟨y, rfl⟩
    rw [hT]
    exact Finset.card_image_of_injective S (fun a b h ↦ by linear_combination -h)
  have hnotdisj : ¬ Disjoint S T := by
    intro hdisj
    have hle : (S ∪ T).card ≤ p := by
      calc (S ∪ T).card ≤ (Finset.univ : Finset (ZMod p)).card :=
            Finset.card_le_card (Finset.subset_univ _)
        _ = p := ZMod.card p
    rw [Finset.card_union_of_disjoint hdisj, hT_eq] at hle
    have hp_odd : p % 2 = 1 :=
      Nat.Prime.eq_two_or_odd (Fact.out : p.Prime) |>.resolve_left hp2
    omega
  obtain ⟨z, hzS, hzT⟩ := Finset.not_disjoint_iff.mp hnotdisj
  obtain ⟨x, _, hx⟩ := Finset.mem_image.mp hzS
  obtain ⟨y, _, hy⟩ := Finset.mem_image.mp hzT
  refine ⟨x, y, ?_⟩
  have heq : x ^ 2 = -1 - y ^ 2 := hx.trans hy.symm
  linear_combination heq

/-- Explicit `[NULL]` odd-prime quaternion splitting witnesses & nonzero zero-divisors
    for `p = 3, 5, 7, 11`. -/
theorem odd_prime_explicit_split_witnesses :
    ((1 : ZMod 3) ^ 2 + 1 ^ 2 = -1 ∧
      (⟨1, 1, 0, 1⟩ : Quat (ZMod 3)) * (⟨1, 1, 0, 1⟩ : Quat (ZMod 3)).conj = 0) ∧
    ((2 : ZMod 5) ^ 2 + 0 ^ 2 = -1 ∧
      (⟨1, 2, 0, 0⟩ : Quat (ZMod 5)) * (⟨1, 2, 0, 0⟩ : Quat (ZMod 5)).conj = 0) ∧
    ((3 : ZMod 7) ^ 2 + 2 ^ 2 = -1 ∧
      (⟨1, 3, 0, 2⟩ : Quat (ZMod 7)) * (⟨1, 3, 0, 2⟩ : Quat (ZMod 7)).conj = 0) ∧
    ((3 : ZMod 11) ^ 2 + 1 ^ 2 = -1 ∧
      (⟨1, 3, 0, 1⟩ : Quat (ZMod 11)) * (⟨1, 3, 0, 1⟩ : Quat (ZMod 11)).conj = 0) := by
  decide

/-- Unique `p = 2` Hurwitz uniformizer `π_ℍ = 1 + i` (`N = 2`) and `𝔽_4` residue generator
    `ω_ℍ = (-1 + i + j + k) / 2` (`ω_ℍ^2 + ω_ℍ + 1 = 0`). -/
theorem hurwitz_2adic_uniformizer_and_F4 :
    (⟨1, 1, 0, 0⟩ : Quat ℚ).norm = 2 ∧
    let w : Quat ℚ := ⟨-1 / 2, 1 / 2, 1 / 2, 1 / 2⟩
    w ^ 2 + w + 1 = 0 ∧ w.norm = 1 := by
  refine ⟨by simp [Quat.norm]; norm_num, ?_, ?_⟩
  · ext <;> simp [sq] <;> norm_num
  · simp [Quat.norm]; norm_num

end UniqueP2Quat

/-! ### II.4 Hurwitz 24-Unit Group `2T` & Icosian 600-Cell Group `2I` over `ℤ[φ]` -/

section HurwitzAndIcosians

/-- Predicate characterizing the 24 Hurwitz units `U(ℋ_Hur) = 2T`:
    `q = (1/2) ⟨a, b, c, d⟩`, `a, b, c, d ∈ ℤ` of equal parity, `a^2+b^2+c^2+d^2 = 4`. -/
def IsHurwitzUnit (q : Quat ℚ) : Prop :=
  ∃ a b c d : ℤ,
    q = ⟨(a : ℚ) / 2, (b : ℚ) / 2, (c : ℚ) / 2, (d : ℚ) / 2⟩ ∧
    a ^ 2 + b ^ 2 + c ^ 2 + d ^ 2 = 4 ∧
    a % 2 = b % 2 ∧ b % 2 = c % 2 ∧ c % 2 = d % 2

/-- Every Hurwitz unit has norm `1`. -/
theorem hurwitz_unit_norm_one {q : Quat ℚ} (hq : IsHurwitzUnit q) : q.norm = 1 := by
  obtain ⟨a, b, c, d, rfl, h4, _⟩ := hq
  have h4q : (a : ℚ) ^ 2 + (b : ℚ) ^ 2 + (c : ℚ) ^ 2 + (d : ℚ) ^ 2 = 4 := by
    exact_mod_cast h4
  simp only [Quat.norm]
  linarith

/-- Exact multiplicative closure of the 24-unit Hurwitz group `2T` (algebraic proof covering
    all `24 × 24 = 576` products with zero brute force!). -/
theorem hurwitz_2T_mul_closed {p q : Quat ℚ} (hp : IsHurwitzUnit p) (hq : IsHurwitzUnit q) :
    IsHurwitzUnit (p * q) := by
  obtain ⟨a1, b1, c1, d1, rfl, h1, hp1, hp2, hp3⟩ := hp
  obtain ⟨a2, b2, c2, d2, rfl, h2, hq1, hq2, hq3⟩ := hq
  have heven : ∀ u v w t : ℤ,
      u % 2 = v % 2 → v % 2 = w % 2 → w % 2 = t % 2 →
      ∀ x y z r : ℤ,
      x % 2 = y % 2 → y % 2 = z % 2 → z % 2 = r % 2 →
      let n0 := u * x - v * y - w * z - t * r
      let n1 := u * y + v * x + w * r - t * z
      let n2 := u * z - v * r + w * x + t * y
      let n3 := u * r + v * z - w * y + t * x
      n0 % 2 = 0 ∧ n1 % 2 = 0 ∧ n2 % 2 = 0 ∧ n3 % 2 = 0 ∧
      (n0 / 2) % 2 = (n1 / 2) % 2 ∧ (n1 / 2) % 2 = (n2 / 2) % 2 ∧
      (n2 / 2) % 2 = (n3 / 2) % 2 := by
    intro u v w t h12 h23 h34 x y z r k12 k23 k34
    have hu : u = 2 * (u / 2) + u % 2 := by omega
    have hv : v = 2 * (v / 2) + u % 2 := by omega
    have hw : w = 2 * (w / 2) + u % 2 := by omega
    have ht : t = 2 * (t / 2) + u % 2 := by omega
    have hx : x = 2 * (x / 2) + x % 2 := by omega
    have hy : y = 2 * (y / 2) + x % 2 := by omega
    have hz : z = 2 * (z / 2) + x % 2 := by omega
    have hr : r = 2 * (r / 2) + x % 2 := by omega
    have hcheck : ∀ p q : ℤ, (∃ k : ℤ, p = 2 * k) → p % 2 = 0 := by
      rintro p _ ⟨k, rfl⟩; omega
    have hsame : ∀ a b : ℤ, (∃ k : ℤ, a - b = 2 * k) → a % 2 = b % 2 := by
      rintro a b ⟨k, hk⟩; omega
    have hmod_half : ∀ n0 n1 n2 n3 q0 q1 q2 q3 : ℤ,
        n0 = 2 * q0 → n1 = 2 * q1 → n2 = 2 * q2 → n3 = 2 * q3 →
        (∃ k : ℤ, q0 - q1 = 2 * k) → (∃ k : ℤ, q1 - q2 = 2 * k) →
        (∃ k : ℤ, q2 - q3 = 2 * k) →
        n0 % 2 = 0 ∧ n1 % 2 = 0 ∧ n2 % 2 = 0 ∧ n3 % 2 = 0 ∧
        (n0 / 2) % 2 = (n1 / 2) % 2 ∧ (n1 / 2) % 2 = (n2 / 2) % 2 ∧
        (n2 / 2) % 2 = (n3 / 2) % 2 := by
      rintro _ _ _ _ q0 q1 q2 q3 rfl rfl rfl rfl ⟨k1, hk1⟩ ⟨k2, hk2⟩ ⟨k3, hk3⟩
      refine ⟨by omega, by omega, by omega, by omega, by omega, by omega, by omega⟩
    have hum : u % 2 = 0 ∨ u % 2 = 1 := by omega
    have hxm : x % 2 = 0 ∨ x % 2 = 1 := by omega
    set u' := u / 2; set v' := v / 2; set w' := w / 2; set t' := t / 2
    set x' := x / 2; set y' := y / 2; set z' := z / 2; set r' := r / 2
    rcases hum with hu0 | hu1 <;> rcases hxm with hx0 | hx1
    · rw [hu0] at hu hv hw ht; rw [hx0] at hx hy hz hr
      apply hmod_half _ _ _ _
        (2 * (u' * x' - v' * y' - w' * z' - t' * r'))
        (2 * (u' * y' + v' * x' + w' * r' - t' * z'))
        (2 * (u' * z' - v' * r' + w' * x' + t' * y'))
        (2 * (u' * r' + v' * z' - w' * y' + t' * x'))
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · exact ⟨(u' * x' - v' * y' - w' * z' - t' * r') -
          (u' * y' + v' * x' + w' * r' - t' * z'), by ring⟩
      · exact ⟨(u' * y' + v' * x' + w' * r' - t' * z') -
          (u' * z' - v' * r' + w' * x' + t' * y'), by ring⟩
      · exact ⟨(u' * z' - v' * r' + w' * x' + t' * y') -
          (u' * r' + v' * z' - w' * y' + t' * x'), by ring⟩
    · rw [hu0] at hu hv hw ht; rw [hx1] at hx hy hz hr
      apply hmod_half _ _ _ _
        (2 * (u' * x' - v' * y' - w' * z' - t' * r') + (u' - v' - w' - t'))
        (2 * (u' * y' + v' * x' + w' * r' - t' * z') + (u' + v' + w' - t'))
        (2 * (u' * z' - v' * r' + w' * x' + t' * y') + (u' - v' + w' + t'))
        (2 * (u' * r' + v' * z' - w' * y' + t' * x') + (u' + v' - w' + t'))
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · exact ⟨(u' * x' - v' * y' - w' * z' - t' * r') -
          (u' * y' + v' * x' + w' * r' - t' * z') - v' - w', by ring⟩
      · exact ⟨(u' * y' + v' * x' + w' * r' - t' * z') -
          (u' * z' - v' * r' + w' * x' + t' * y') + v' - t', by ring⟩
      · exact ⟨(u' * z' - v' * r' + w' * x' + t' * y') -
          (u' * r' + v' * z' - w' * y' + t' * x') - v' + w', by ring⟩
    · rw [hu1] at hu hv hw ht; rw [hx0] at hx hy hz hr
      apply hmod_half _ _ _ _
        (2 * (u' * x' - v' * y' - w' * z' - t' * r') + (x' - y' - z' - r'))
        (2 * (u' * y' + v' * x' + w' * r' - t' * z') + (y' + x' + r' - z'))
        (2 * (u' * z' - v' * r' + w' * x' + t' * y') + (z' - r' + x' + y'))
        (2 * (u' * r' + v' * z' - w' * y' + t' * x') + (r' + z' - y' + x'))
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · exact ⟨(u' * x' - v' * y' - w' * z' - t' * r') -
          (u' * y' + v' * x' + w' * r' - t' * z') - y' - r', by ring⟩
      · exact ⟨(u' * y' + v' * x' + w' * r' - t' * z') -
          (u' * z' - v' * r' + w' * x' + t' * y') - z' + r', by ring⟩
      · exact ⟨(u' * z' - v' * r' + w' * x' + t' * y') -
          (u' * r' + v' * z' - w' * y' + t' * x') + y' - r', by ring⟩
    · rw [hu1] at hu hv hw ht; rw [hx1] at hx hy hz hr
      apply hmod_half _ _ _ _
        (2 * (u' * x' - v' * y' - w' * z' - t' * r') + (u' + x' - v' - y' - w' - z' - t' - r' - 1))
        (2 * (u' * y' + v' * x' + w' * r' - t' * z') + (u' + y' + v' + x' + w' + r' - t' - z' + 1))
        (2 * (u' * z' - v' * r' + w' * x' + t' * y') + (u' + z' - v' - r' + w' + x' + t' + y' + 1))
        (2 * (u' * r' + v' * z' - w' * y' + t' * x') + (u' + r' + v' + z' - w' - y' + t' + x' + 1))
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · rw [hu, hv, hw, ht, hx, hy, hz, hr]; ring
      · exact ⟨(u' * x' - v' * y' - w' * z' - t' * r') -
          (u' * y' + v' * x' + w' * r' - t' * z') - v' - y' - w' - r' - 1, by ring⟩
      · exact ⟨(u' * y' + v' * x' + w' * r' - t' * z') -
          (u' * z' - v' * r' + w' * x' + t' * y') + v' + r' - t' - z', by ring⟩
      · exact ⟨(u' * z' - v' * r' + w' * x' + t' * y') -
          (u' * r' + v' * z' - w' * y' + t' * x') - v' - r' + w' + y', by ring⟩
  obtain ⟨e0, e1, e2, e3, m1, m2, m3⟩ := heven a1 b1 c1 d1 hp1 hp2 hp3 a2 b2 c2 d2 hq1 hq2 hq3
  set n0 := a1 * a2 - b1 * b2 - c1 * c2 - d1 * d2
  set n1 := a1 * b2 + b1 * a2 + c1 * d2 - d1 * c2
  set n2 := a1 * c2 - b1 * d2 + c1 * a2 + d1 * b2
  set n3 := a1 * d2 + b1 * c2 - c1 * b2 + d1 * a2
  refine ⟨n0 / 2, n1 / 2, n2 / 2, n3 / 2, ?_, ?_, m1, m2, m3⟩
  · have hq0 : ((n0 / 2 : ℤ) : ℚ) = (n0 : ℚ) / 2 := by
      have : 2 * (n0 / 2) = n0 := by omega
      have hq' : (2 : ℚ) * ((n0 / 2 : ℤ) : ℚ) = (n0 : ℚ) := by exact_mod_cast this
      linarith
    have hq1' : ((n1 / 2 : ℤ) : ℚ) = (n1 : ℚ) / 2 := by
      have : 2 * (n1 / 2) = n1 := by omega
      have hq' : (2 : ℚ) * ((n1 / 2 : ℤ) : ℚ) = (n1 : ℚ) := by exact_mod_cast this
      linarith
    have hq2' : ((n2 / 2 : ℤ) : ℚ) = (n2 : ℚ) / 2 := by
      have : 2 * (n2 / 2) = n2 := by omega
      have hq' : (2 : ℚ) * ((n2 / 2 : ℤ) : ℚ) = (n2 : ℚ) := by exact_mod_cast this
      linarith
    have hq3' : ((n3 / 2 : ℤ) : ℚ) = (n3 : ℚ) / 2 := by
      have : 2 * (n3 / 2) = n3 := by omega
      have hq' : (2 : ℚ) * ((n3 / 2 : ℤ) : ℚ) = (n3 : ℚ) := by exact_mod_cast this
      linarith
    ext
    · rw [hq0]; simp [n0]; ring
    · rw [hq1']; simp [n1]; ring
    · rw [hq2']; simp [n2]; ring
    · rw [hq3']; simp [n3]; ring
  · have heuler : n0 ^ 2 + n1 ^ 2 + n2 ^ 2 + n3 ^ 2 =
        (a1 ^ 2 + b1 ^ 2 + c1 ^ 2 + d1 ^ 2) * (a2 ^ 2 + b2 ^ 2 + c2 ^ 2 + d2 ^ 2) := by
      simp only [n0, n1, n2, n3]; ring
    rw [h1, h2] at heuler
    have d0 : n0 = 2 * (n0 / 2) := by omega
    have d1' : n1 = 2 * (n1 / 2) := by omega
    have d2' : n2 = 2 * (n2 / 2) := by omega
    have d3' : n3 = 2 * (n3 / 2) := by omega
    rw [d0, d1', d2', d3'] at heuler
    linarith

/-- Explicit enumeration of all 24 Hurwitz units `2T` (scaled by `2` in `ℤ^4`). -/
def hurwitz2T_coords (k : Fin 24) : ℤ × ℤ × ℤ × ℤ :=
  match k.val with
  | 0 => (2, 0, 0, 0)    | 1 => (-2, 0, 0, 0)
  | 2 => (0, 2, 0, 0)    | 3 => (0, -2, 0, 0)
  | 4 => (0, 0, 2, 0)    | 5 => (0, 0, -2, 0)
  | 6 => (0, 0, 0, 2)    | 7 => (0, 0, 0, -2)
  | 8 => (1, 1, 1, 1)    | 9 => (1, 1, 1, -1)
  | 10 => (1, 1, -1, 1)  | 11 => (1, 1, -1, -1)
  | 12 => (1, -1, 1, 1)  | 13 => (1, -1, 1, -1)
  | 14 => (1, -1, -1, 1) | 15 => (1, -1, -1, -1)
  | 16 => (-1, 1, 1, 1)  | 17 => (-1, 1, 1, -1)
  | 18 => (-1, 1, -1, 1) | 19 => (-1, 1, -1, -1)
  | 20 => (-1, -1, 1, 1) | 21 => (-1, -1, 1, -1)
  | 22 => (-1, -1, -1, 1)| _ => (-1, -1, -1, -1)

/-- Exact order 24 of the Hurwitz unit group `2T`: `hurwitz2T_coords` lists 24 pairwise
    distinct Hurwitz units, and EVERY Hurwitz unit equals one of these 24 elements! -/
theorem hurwitz_2T_order_24 :
    Function.Injective hurwitz2T_coords ∧
    (∀ k : Fin 24,
      let t := hurwitz2T_coords k
      IsHurwitzUnit
        ⟨(t.1 : ℚ) / 2, (t.2.1 : ℚ) / 2, (t.2.2.1 : ℚ) / 2, (t.2.2.2 : ℚ) / 2⟩) ∧
    (∀ q : Quat ℚ, IsHurwitzUnit q →
      ∃ k : Fin 24,
        let t := hurwitz2T_coords k
        q =
          ⟨(t.1 : ℚ) / 2, (t.2.1 : ℚ) / 2, (t.2.2.1 : ℚ) / 2, (t.2.2.2 : ℚ) / 2⟩) := by
  refine ⟨by decide, ?_, ?_⟩
  · intro k
    fin_cases k <;>
      exact ⟨_, _, _, _, rfl, by decide, by decide, by decide, by decide⟩
  · rintro q ⟨a, b, c, d, rfl, h4, hp1, hp2, hp3⟩
    have ha : -2 ≤ a ∧ a ≤ 2 := ⟨by nlinarith, by nlinarith⟩
    have hb : -2 ≤ b ∧ b ≤ 2 := ⟨by nlinarith, by nlinarith⟩
    have hc : -2 ≤ c ∧ c ≤ 2 := ⟨by nlinarith, by nlinarith⟩
    have hd : -2 ≤ d ∧ d ≤ 2 := ⟨by nlinarith, by nlinarith⟩
    have hex : ∃ k : Fin 24, hurwitz2T_coords k = (a, b, c, d) := by
      have ha_c : a = -2 ∨ a = -1 ∨ a = 0 ∨ a = 1 ∨ a = 2 := by omega
      have hb_c : b = -2 ∨ b = -1 ∨ b = 0 ∨ b = 1 ∨ b = 2 := by omega
      have hc_c : c = -2 ∨ c = -1 ∨ c = 0 ∨ c = 1 ∨ c = 2 := by omega
      have hd_c : d = -2 ∨ d = -1 ∨ d = 0 ∨ d = 1 ∨ d = 2 := by omega
      rcases ha_c with rfl | rfl | rfl | rfl | rfl <;>
        rcases hb_c with rfl | rfl | rfl | rfl | rfl <;>
        rcases hc_c with rfl | rfl | rfl | rfl | rfl <;>
        rcases hd_c with rfl | rfl | rfl | rfl | rfl <;>
        first
        | omega
        | exact ⟨0, rfl⟩ | exact ⟨1, rfl⟩ | exact ⟨2, rfl⟩ | exact ⟨3, rfl⟩
        | exact ⟨4, rfl⟩ | exact ⟨5, rfl⟩ | exact ⟨6, rfl⟩ | exact ⟨7, rfl⟩
        | exact ⟨8, rfl⟩ | exact ⟨9, rfl⟩ | exact ⟨10, rfl⟩ | exact ⟨11, rfl⟩
        | exact ⟨12, rfl⟩ | exact ⟨13, rfl⟩ | exact ⟨14, rfl⟩ | exact ⟨15, rfl⟩
        | exact ⟨16, rfl⟩ | exact ⟨17, rfl⟩ | exact ⟨18, rfl⟩ | exact ⟨19, rfl⟩
        | exact ⟨20, rfl⟩ | exact ⟨21, rfl⟩ | exact ⟨22, rfl⟩ | exact ⟨23, rfl⟩
    obtain ⟨k, hk⟩ := hex
    refine ⟨k, ?_⟩
    rw [hk]

/-- Hurwitz `2T` generator `ζ = (1 + i + j + k) / 2`: exact norm `1`, `ζ^3 = -1`, `ζ^6 = 1`,
    and cyclic conjugation `ζ i ζ⁻¹ = j`, `ζ j ζ⁻¹ = k`, `ζ k ζ⁻¹ = i`. -/
theorem hurwitz_zeta_relations :
    let z : Quat ℚ := ⟨1 / 2, 1 / 2, 1 / 2, 1 / 2⟩
    z.norm = 1 ∧ z ^ 3 = -1 ∧ z ^ 6 = 1 ∧
    z * Quat.qI * z.conj = Quat.qJ ∧
    z * Quat.qJ * z.conj = Quat.qK ∧
    z * Quat.qK * z.conj = Quat.qI := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩
  · simp [Quat.norm]; norm_num
  · ext <;> simp [pow_succ] <;> norm_num
  · ext <;> simp [pow_succ] <;> norm_num
  · ext <;> (simp [Quat.qI, Quat.qJ, Quat.conj]; try norm_num)
  · ext <;> (simp [Quat.qJ, Quat.qK, Quat.conj]; try norm_num)
  · ext <;> (simp [Quat.qK, Quat.qI, Quat.conj]; try norm_num)

/-- Exact golden-ratio quadratic ring `R[φ] / (φ^2 - φ - 1)` for the Icosian group `2I`. -/
@[ext]
structure QuadPhi (R : Type*) where
  a : R
  b : R
  deriving DecidableEq, Repr

namespace QuadPhi

variable {R : Type*} [CommRing R]

instance : Zero (QuadPhi R) := ⟨⟨0, 0⟩⟩
instance : One (QuadPhi R) := ⟨⟨1, 0⟩⟩
instance : Add (QuadPhi R) := ⟨fun x y ↦ ⟨x.a + y.a, x.b + y.b⟩⟩
instance : Neg (QuadPhi R) := ⟨fun x ↦ ⟨-x.a, -x.b⟩⟩
instance : Sub (QuadPhi R) := ⟨fun x y ↦ ⟨x.a - y.a, x.b - y.b⟩⟩
instance : Mul (QuadPhi R) :=
  ⟨fun x y ↦ ⟨x.a * y.a + x.b * y.b, x.a * y.b + x.b * y.a + x.b * y.b⟩⟩
instance : NatCast (QuadPhi R) := ⟨fun n ↦ ⟨n, 0⟩⟩
instance : IntCast (QuadPhi R) := ⟨fun n ↦ ⟨n, 0⟩⟩

@[simp] lemma zero_a : (0 : QuadPhi R).a = 0 := rfl
@[simp] lemma zero_b : (0 : QuadPhi R).b = 0 := rfl
@[simp] lemma one_a : (1 : QuadPhi R).a = 1 := rfl
@[simp] lemma one_b : (1 : QuadPhi R).b = 0 := rfl
@[simp] lemma add_a (x y : QuadPhi R) : (x + y).a = x.a + y.a := rfl
@[simp] lemma add_b (x y : QuadPhi R) : (x + y).b = x.b + y.b := rfl
@[simp] lemma neg_a (x : QuadPhi R) : (-x).a = -x.a := rfl
@[simp] lemma neg_b (x : QuadPhi R) : (-x).b = -x.b := rfl
@[simp] lemma sub_a (x y : QuadPhi R) : (x - y).a = x.a - y.a := rfl
@[simp] lemma sub_b (x y : QuadPhi R) : (x - y).b = x.b - y.b := rfl
@[simp] lemma mul_a (x y : QuadPhi R) : (x * y).a = x.a * y.a + x.b * y.b := rfl
@[simp] lemma mul_b (x y : QuadPhi R) :
    (x * y).b = x.a * y.b + x.b * y.a + x.b * y.b := rfl
@[simp] lemma natCast_a (n : ℕ) : (n : QuadPhi R).a = n := rfl
@[simp] lemma natCast_b (n : ℕ) : (n : QuadPhi R).b = 0 := rfl
@[simp] lemma intCast_a (n : ℤ) : (n : QuadPhi R).a = n := rfl
@[simp] lemma intCast_b (n : ℤ) : (n : QuadPhi R).b = 0 := rfl

instance : CommRing (QuadPhi R) where
  add_assoc x y z := by ext <;> simp <;> ring
  zero_add x := by ext <;> simp
  add_zero x := by ext <;> simp
  nsmul := nsmulRec
  zsmul := zsmulRec
  neg_add_cancel x := by ext <;> simp
  add_comm x y := by ext <;> simp <;> ring
  left_distrib x y z := by ext <;> simp <;> ring
  right_distrib x y z := by ext <;> simp <;> ring
  zero_mul x := by ext <;> simp
  mul_zero x := by ext <;> simp
  mul_assoc x y z := by ext <;> simp <;> ring
  one_mul x := by ext <;> simp
  mul_one x := by ext <;> simp
  mul_comm x y := by ext <;> simp <;> ring
  sub_eq_add_neg x y := by ext <;> simp [sub_eq_add_neg]
  natCast_zero := by ext <;> simp
  natCast_succ n := by ext <;> simp
  intCast_ofNat n := by ext <;> simp
  intCast_negSucc n := by ext <;> simp

/-- Golden ratio element `φ = ⟨0, 1⟩` in `QuadPhi R`. -/
def phi : QuadPhi R := ⟨0, 1⟩

/-- `φ^2 = φ + 1` and `φ * (φ - 1) = 1` over every commutative ring `R`. -/
theorem phi_sq_and_inv :
    (phi : QuadPhi R) ^ 2 = phi + 1 ∧ (phi : QuadPhi R) * (phi - 1) = 1 := by
  constructor <;> (ext <;> simp [sq, phi])

end QuadPhi

/-- Icosian `2I` golden order-5 generator `τ = (φ + (φ - 1) i + j) / 2` in `ℍ(ℚ[φ])`. -/
def icosianTau : Quat (QuadPhi ℚ) :=
  ⟨⟨0, 1 / 2⟩, ⟨-1 / 2, 1 / 2⟩, ⟨1 / 2, 0⟩, 0⟩

/-- Icosian `2I` order-3 generator `σ = (1 + φ i + (φ - 1) j) / 2` in `ℍ(ℚ[φ])`. -/
def icosianSigma : Quat (QuadPhi ℚ) :=
  ⟨⟨1 / 2, 0⟩, ⟨0, 1 / 2⟩, ⟨-1 / 2, 1 / 2⟩, 0⟩

/-- Exact Icosian `2I` binary icosahedral `(2, 3, 5)` presentation over `ℚ[φ]`:
    `N(τ) = 1`, `N(σ) = 1`, `τ^5 = -1`, `τ^10 = 1`, `σ^3 = -1`, and `(τ σ)^2 = -1`. -/
theorem icosian_2I_presentation :
    icosianTau.norm = 1 ∧
    icosianSigma.norm = 1 ∧
    icosianTau ^ 5 = -1 ∧
    icosianTau ^ 10 = 1 ∧
    icosianSigma ^ 3 = -1 ∧
    (icosianTau * icosianSigma) ^ 2 = -1 := by
  have h5 : icosianTau ^ 5 = -1 := by
    ext <;> simp [pow_succ, icosianTau] <;> norm_num
  refine ⟨?_, ?_, h5, ?_, ?_, ?_⟩
  · ext <;> simp [Quat.norm, sq, icosianTau] <;> norm_num
  · ext <;> simp [Quat.norm, sq, icosianSigma] <;> norm_num
  · rw [show (10 : ℕ) = 5 * 2 by rfl, pow_mul, h5]; norm_num
  · ext <;> simp [pow_succ, icosianSigma] <;> norm_num
  · ext <;> simp [sq, icosianTau, icosianSigma] <;> norm_num

end HurwitzAndIcosians

/-! ## Part III — Klein Quartic `𝒪_{2,3,7}` at `p = 7`, Universal `A_d` Degeneracy
    Ceiling, & Unimodular `E_8` Self-Dual Finite Weyl Theorem -/

/-! ### III.1 Klein Quartic Cubic Core `𝒪_{2,3,7}` at Totally Ramified `p = 7` -/

/-- Exact Klein Quartic cubic ring `R[η] / (η^3 + η^2 - 2η - 1)` (`η = 2 cos(2π/7)`). -/
@[ext]
structure KleinCubic (R : Type*) where
  c0 : R
  c1 : R
  c2 : R
  deriving DecidableEq, Repr

namespace KleinCubic

variable {R : Type*} [CommRing R]

instance : Zero (KleinCubic R) := ⟨⟨0, 0, 0⟩⟩
instance : One (KleinCubic R) := ⟨⟨1, 0, 0⟩⟩
instance : Add (KleinCubic R) := ⟨fun x y ↦ ⟨x.c0 + y.c0, x.c1 + y.c1, x.c2 + y.c2⟩⟩
instance : Neg (KleinCubic R) := ⟨fun x ↦ ⟨-x.c0, -x.c1, -x.c2⟩⟩
instance : Sub (KleinCubic R) := ⟨fun x y ↦ ⟨x.c0 - y.c0, x.c1 - y.c1, x.c2 - y.c2⟩⟩
instance : Mul (KleinCubic R) :=
  ⟨fun x y ↦
    let p3 := x.c1 * y.c2 + x.c2 * y.c1
    let p4 := x.c2 * y.c2
    ⟨x.c0 * y.c0 + p3 - p4,
     (x.c0 * y.c1 + x.c1 * y.c0) + 2 * p3 - p4,
     (x.c0 * y.c2 + x.c1 * y.c1 + x.c2 * y.c0) - p3 + 3 * p4⟩⟩
instance : NatCast (KleinCubic R) := ⟨fun n ↦ ⟨n, 0, 0⟩⟩
instance : IntCast (KleinCubic R) := ⟨fun n ↦ ⟨n, 0, 0⟩⟩

@[simp] lemma zero_c0 : (0 : KleinCubic R).c0 = 0 := rfl
@[simp] lemma zero_c1 : (0 : KleinCubic R).c1 = 0 := rfl
@[simp] lemma zero_c2 : (0 : KleinCubic R).c2 = 0 := rfl
@[simp] lemma one_c0 : (1 : KleinCubic R).c0 = 1 := rfl
@[simp] lemma one_c1 : (1 : KleinCubic R).c1 = 0 := rfl
@[simp] lemma one_c2 : (1 : KleinCubic R).c2 = 0 := rfl
@[simp] lemma add_c0 (x y : KleinCubic R) : (x + y).c0 = x.c0 + y.c0 := rfl
@[simp] lemma add_c1 (x y : KleinCubic R) : (x + y).c1 = x.c1 + y.c1 := rfl
@[simp] lemma add_c2 (x y : KleinCubic R) : (x + y).c2 = x.c2 + y.c2 := rfl
@[simp] lemma neg_c0 (x : KleinCubic R) : (-x).c0 = -x.c0 := rfl
@[simp] lemma neg_c1 (x : KleinCubic R) : (-x).c1 = -x.c1 := rfl
@[simp] lemma neg_c2 (x : KleinCubic R) : (-x).c2 = -x.c2 := rfl
@[simp] lemma sub_c0 (x y : KleinCubic R) : (x - y).c0 = x.c0 - y.c0 := rfl
@[simp] lemma sub_c1 (x y : KleinCubic R) : (x - y).c1 = x.c1 - y.c1 := rfl
@[simp] lemma sub_c2 (x y : KleinCubic R) : (x - y).c2 = x.c2 - y.c2 := rfl
@[simp] lemma mul_c0 (x y : KleinCubic R) :
    (x * y).c0 = x.c0 * y.c0 + (x.c1 * y.c2 + x.c2 * y.c1) - x.c2 * y.c2 := rfl
@[simp] lemma mul_c1 (x y : KleinCubic R) :
    (x * y).c1 = (x.c0 * y.c1 + x.c1 * y.c0) + 2 * (x.c1 * y.c2 + x.c2 * y.c1) -
      x.c2 * y.c2 := rfl
@[simp] lemma mul_c2 (x y : KleinCubic R) :
    (x * y).c2 = (x.c0 * y.c2 + x.c1 * y.c1 + x.c2 * y.c0) - (x.c1 * y.c2 + x.c2 * y.c1) +
      3 * (x.c2 * y.c2) := rfl
@[simp] lemma natCast_c0 (n : ℕ) : (n : KleinCubic R).c0 = n := rfl
@[simp] lemma natCast_c1 (n : ℕ) : (n : KleinCubic R).c1 = 0 := rfl
@[simp] lemma natCast_c2 (n : ℕ) : (n : KleinCubic R).c2 = 0 := rfl
@[simp] lemma intCast_c0 (n : ℤ) : (n : KleinCubic R).c0 = n := rfl
@[simp] lemma intCast_c1 (n : ℤ) : (n : KleinCubic R).c1 = 0 := rfl
@[simp] lemma intCast_c2 (n : ℤ) : (n : KleinCubic R).c2 = 0 := rfl
@[simp] lemma two_c0 : (2 : KleinCubic R).c0 = 2 := by change ((2 : ℕ) : R) = 2; norm_num
@[simp] lemma two_c1 : (2 : KleinCubic R).c1 = 0 := rfl
@[simp] lemma two_c2 : (2 : KleinCubic R).c2 = 0 := rfl
@[simp] lemma seven_c0 : (7 : KleinCubic R).c0 = 7 := by change ((7 : ℕ) : R) = 7; norm_num
@[simp] lemma seven_c1 : (7 : KleinCubic R).c1 = 0 := rfl
@[simp] lemma seven_c2 : (7 : KleinCubic R).c2 = 0 := rfl
@[simp] lemma fourteen_c0 : (14 : KleinCubic R).c0 = 14 := by change ((14 : ℕ) : R) = 14; norm_num
@[simp] lemma fourteen_c1 : (14 : KleinCubic R).c1 = 0 := rfl
@[simp] lemma fourteen_c2 : (14 : KleinCubic R).c2 = 0 := rfl

instance : CommRing (KleinCubic R) where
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

/-- Cubic generator `η = ⟨0, 1, 0⟩`. -/
def eta : KleinCubic R := ⟨0, 1, 0⟩

/-- Totally ramified Eisenstein uniformizer `ε = η - 2`. -/
def eps : KleinCubic R := eta - 2

/-- Minimal polynomial `η^3 + η^2 - 2η - 1 = 0`. -/
theorem eta_minpoly :
    (eta : KleinCubic R) ^ 3 + eta ^ 2 - 2 * eta - 1 = 0 := by
  ext <;> simp [pow_succ, eta]

/-- Exact Eisenstein shift `ε^3 + 7 ε^2 + 14 ε + 7 = 0` over every commutative ring `R`. -/
theorem eps_eisenstein :
    (eps : KleinCubic R) ^ 3 + 7 * eps ^ 2 + 14 * eps + 7 = 0 := by
  ext <;> simp [pow_succ, eps, eta] <;> ring

/-- Mod-7 nilpotency `ε^3 = 0` with `ε^2 ≠ 0` in `ℤ[η] / (7) ≅ 𝔽_7[ε] / (ε^3)`. -/
theorem eps_nilpotent_mod7 :
    (eps : KleinCubic (ZMod 7)) ^ 3 = 0 ∧ (eps : KleinCubic (ZMod 7)) ^ 2 ≠ 0 := by
  decide

end KleinCubic

section KleinQuarticP7

/-- Companion matrix `S_η` of multiplication by `η` in basis `(1, η, η^2)`. -/
def S_eta (R : Type*) [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![0, 0, 1; 1, 0, 2; 0, 1, -1]

/-- Trace pairing Gram matrix `G_{tr, K_7}` with entries `Tr(η^{i+j})`. -/
def G_tr_K7 (R : Type*) [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![3, -1, 5; -1, 5, -4; 5, -4, 13]

/-- Non-degenerate discriminant bilinear form `G_disc` preserved by `Sym^2(SL_2)`. -/
def G_disc (R : Type*) [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![0, 0, -2; 0, 1, 0; -2, 0, 0]

/-- `PSL_2(𝔽_7)` Klein Quartic generators `S_K = a_7` (order 2) and `T_K = b_7` (order 3). -/
def S_K : Matrix (Fin 2) (Fin 2) (ZMod 7) := !![0, -1; 1, 0]
def T_K : Matrix (Fin 2) (Fin 2) (ZMod 7) := !![1, -1; 1, 0]

/-- Symmetric square representation `Sym^2 : M_2(R) → M_3(R)`. -/
def sym2Mat {R : Type*} [CommRing R] (A : Matrix (Fin 2) (Fin 2) R) : Matrix (Fin 3) (Fin 3) R :=
  !![A 0 0 ^ 2, A 0 0 * A 0 1, A 0 1 ^ 2;
     2 * A 0 0 * A 1 0, A 0 0 * A 1 1 + A 0 1 * A 1 0, 2 * A 0 1 * A 1 1;
     A 1 0 ^ 2, A 1 0 * A 1 1, A 1 1 ^ 2]

/-- Trace-pairing `[NULL]` degeneracy at `p = 7`: `det G_{tr, K_7} = 49 ≡ 0 (mod 7)` with
    2D kernel spanned by `![1, 1, 1]` and `![1, 3, 0]`. -/
theorem klein_trace_pairing_null :
    (G_tr_K7 ℤ).det = 49 ∧
    (G_tr_K7 (ZMod 7)).det = 0 ∧
    G_tr_K7 (ZMod 7) *ᵥ ![1, 1, 1] = 0 ∧
    G_tr_K7 (ZMod 7) *ᵥ ![1, 3, 0] = 0 := by
  refine ⟨by simp [G_tr_K7, Matrix.det_fin_three], by decide, by decide, by decide⟩

/-- Ramified companion matrix `S_η` over `𝔽_7` is a single length-3 Jordan block of exact
    multiplicative order 21 in `GL_3(𝔽_7)`. -/
theorem S_eta_jordan_and_order_21 :
    (S_eta (ZMod 7) - (2 : ZMod 7) • 1) ^ 3 = 0 ∧
    (S_eta (ZMod 7) - (2 : ZMod 7) • 1) ^ 2 ≠ 0 ∧
    (S_eta (ZMod 7)) ^ 21 = 1 ∧
    (S_eta (ZMod 7)) ^ 7 ≠ 1 ∧
    (S_eta (ZMod 7)) ^ 3 ≠ 1 := by
  have h7 : (S_eta (ZMod 7)) ^ 7 = !![2, 0, 0; 0, 2, 0; 0, 0, 2] := by decide
  refine ⟨by decide, by decide, ?_, by decide, by decide⟩
  have h21 : (S_eta (ZMod 7)) ^ 21 = ((S_eta (ZMod 7)) ^ 7) ^ 3 := by rw [← pow_mul]
  rw [h21, h7]
  decide

/-- Exact `(2, 3, 7)` triangle-group relations of `S_K, T_K` in `SL_2(𝔽_7)` (projecting to
    orders 2, 3, 7 in `PSL_2(𝔽_7)`). -/
theorem klein_PSL2_F7_generators :
    S_K.det = 1 ∧ T_K.det = 1 ∧
    S_K ^ 2 = -1 ∧ T_K ^ 3 = -1 ∧
    (S_K * T_K) ^ 7 = -1 ∧
    (∀ k : Fin 6, (S_K * T_K) ^ (k.val + 1) ≠ 1 ∧ (S_K * T_K) ^ (k.val + 1) ≠ -1) := by
  decide

/-- `Sym^2` is multiplicative, kills `-I_2` (factoring through `PSL_2`), and has
    `det (Sym^2 A) = (det A)^3` over every commutative ring `R`. -/
theorem sym2Mat_hom_and_det {R : Type*} [CommRing R] (A B : Matrix (Fin 2) (Fin 2) R) :
    sym2Mat (A * B) = sym2Mat A * sym2Mat B ∧
    sym2Mat (-A) = sym2Mat A ∧
    (sym2Mat A).det = A.det ^ 3 := by
  refine ⟨?_, ?_, ?_⟩
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;>
      simp [sym2Mat, Matrix.mul_apply, Fin.sum_univ_two, Fin.sum_univ_three] <;> ring
  · apply Matrix.ext; intro i j
    fin_cases i <;> fin_cases j <;> simp [sym2Mat]
  · simp [sym2Mat, Matrix.det_fin_three, Matrix.det_fin_two]
    ring

/-- Exact 100% self-dual bilinear preservation of `G_disc` by `Sym^2`:
    `(Sym^2 A)ᵀ G_disc (Sym^2 A) = (det A)^2 • G_disc`, placing `Sym^2(SL_2(𝔽_7))` inside
    `SO_3(𝔽_7, G_disc)` with non-degenerate `det G_disc = 3 ≠ 0 (mod 7)`! -/
theorem sym2Mat_preserves_G_disc {R : Type*} [CommRing R] (A : Matrix (Fin 2) (Fin 2) R) :
    (sym2Mat A)ᵀ * G_disc R * sym2Mat A = (A.det ^ 2) • G_disc R := by
  apply Matrix.ext; intro i j
  fin_cases i <;> fin_cases j <;>
    simp [sym2Mat, G_disc, Matrix.mul_apply, Matrix.det_fin_two, Fin.sum_univ_three] <;> ring

/-- Exact `(2, 3, 7)` Klein Quartic action in `SO_3(𝔽_7, G_disc)` (`det G_disc = 3`). -/
theorem sym2_klein_SO3_orders_mod7 :
    (G_disc (ZMod 7)).det = 3 ∧
    (sym2Mat S_K) ^ 2 = 1 ∧ (sym2Mat S_K) ≠ 1 ∧
    (sym2Mat T_K) ^ 3 = 1 ∧ (sym2Mat T_K) ≠ 1 ∧
    (sym2Mat (S_K * T_K)) ^ 7 = 1 ∧ (sym2Mat (S_K * T_K)) ≠ 1 := by
  decide

end KleinQuarticP7

/-! ### III.2 Universal `A_d` Gram Matrix Determinant `det G_{A_d} = d + 1` & `[NULL]` Wall -/

section AdDegeneracyWall

/-- Universal `d × d` Cartan/Gram matrix `G_{A_d}` of the `A_d` root lattice. -/
def G_Ad (R : Type*) [CommRing R] (d : ℕ) : Matrix (Fin d) (Fin d) R :=
  Matrix.of fun i j ↦
    if i = j then 2
    else if (i : ℕ) + 1 = (j : ℕ) ∨ (j : ℕ) + 1 = (i : ℕ) then -1
    else 0

/-- Ramp vector `v_0 = (1, 2, ..., d)^T` generating the `A_d` degeneracy kernel. -/
def rampVec (R : Type*) [CommRing R] (d : ℕ) : Fin d → R :=
  fun i ↦ ((i : ℕ) + 1 : R)

/-- Universal `A_d` Gram matrix determinant theorem: `det G_{A_d} = d + 1` for EVERY
    dimension `d : ℕ` and EVERY commutative ring `R`! -/
theorem G_Ad_det (R : Type*) [CommRing R] : ∀ d : ℕ, (G_Ad R d).det = (d : R) + 1 := by
  intro d
  induction d using Nat.strong_induction_on with
  | h d ih =>
    match d with
    | 0 => simp [G_Ad]
    | 1 =>
      rw [Matrix.det_unique]
      simp [G_Ad]
      norm_num
    | d + 2 =>
      rw [Matrix.det_succ_row_zero]
      rw [Fin.sum_univ_succ, Fin.sum_univ_succ]
      have hrest : ∑ i : Fin d,
          (-1 : R) ^ ((i.succ.succ : ℕ)) * G_Ad R (d + 2) 0 i.succ.succ *
            ((G_Ad R (d + 2)).submatrix Fin.succ i.succ.succ.succAbove).det = 0 := by
        apply Finset.sum_eq_zero
        intro i _
        have hzero : G_Ad R (d + 2) 0 i.succ.succ = 0 := by
          have hv0 : ((0 : Fin (d + 2)) : ℕ) = 0 := rfl
          have hvi : ((i.succ.succ : Fin (d + 2)) : ℕ) = (i : ℕ) + 2 := rfl
          have hne : (0 : Fin (d + 2)) ≠ i.succ.succ := by
            intro h; have := congrArg Fin.val h; omega
          have hne2 : ¬ ((0 : ℕ) + 1 = (i : ℕ) + 2 ∨ (i : ℕ) + 2 + 1 = 0) := by omega
          simp only [G_Ad, Matrix.of_apply, hne, ↓reduceIte, hv0, hvi, hne2]
        rw [hzero, mul_zero, zero_mul]
      rw [hrest, add_zero]
      have hsub0 : (G_Ad R (d + 2)).submatrix Fin.succ (0 : Fin (d + 2)).succAbove =
          G_Ad R (d + 1) := by
        ext i j
        simp only [Matrix.submatrix_apply, Fin.succAbove_zero, G_Ad, Matrix.of_apply,
          Fin.succ_inj, Fin.val_succ]
        split_ifs <;> try rfl
        all_goals omega
      have h1eq : (0 : Fin (d + 1)).succ = (1 : Fin (d + 2)) := rfl
      have hsub1_det :
          ((G_Ad R (d + 2)).submatrix Fin.succ (1 : Fin (d + 2)).succAbove).det =
            -(G_Ad R d).det := by
        have hs0 : ((1 : Fin (d + 2)).succAbove 0 : ℕ) = 0 := by
          have hlt : (0 : Fin (d + 1)).castSucc < (1 : Fin (d + 2)) := by
            change (0 : ℕ) < 1; omega
          rw [Fin.succAbove_of_castSucc_lt _ _ hlt]; rfl
        rw [Matrix.det_succ_column_zero]
        rw [Fin.sum_univ_succ]
        have hcol_rest : ∑ i : Fin d,
            (-1 : R) ^ ((i.succ : ℕ)) *
              ((G_Ad R (d + 2)).submatrix Fin.succ (1 : Fin (d + 2)).succAbove) i.succ 0 *
              (((G_Ad R (d + 2)).submatrix Fin.succ (1 : Fin (d + 2)).succAbove).submatrix
                i.succ.succAbove Fin.succ).det = 0 := by
          apply Finset.sum_eq_zero
          intro i _
          have h0 : ((G_Ad R (d + 2)).submatrix Fin.succ (1 : Fin (d + 2)).succAbove) i.succ 0 =
              0 := by
            have hvi : (i.succ.succ : ℕ) = (i : ℕ) + 2 := rfl
            have hne : i.succ.succ ≠ (1 : Fin (d + 2)).succAbove 0 := by
              intro h; have := congrArg Fin.val h; omega
            have hne2 : ¬ ((i : ℕ) + 2 + 1 = 0 ∨ (0 : ℕ) + 1 = (i : ℕ) + 2) := by omega
            simp only [Matrix.submatrix_apply, G_Ad, Matrix.of_apply, hne, ↓reduceIte, hvi, hs0,
              hne2]
          rw [h0, mul_zero, zero_mul]
        rw [hcol_rest, add_zero]
        have h00 : ((G_Ad R (d + 2)).submatrix Fin.succ (1 : Fin (d + 2)).succAbove) 0 0 = -1 := by
          have hv1 : ((0 : Fin (d + 1)).succ : ℕ) = 1 := rfl
          have hne : (0 : Fin (d + 1)).succ ≠ (1 : Fin (d + 2)).succAbove 0 := by
            intro h; have := congrArg Fin.val h; omega
          simp only [Matrix.submatrix_apply, G_Ad, Matrix.of_apply, hne, ↓reduceIte, hv1, hs0]
          simp
        have hsub00 :
            (((G_Ad R (d + 2)).submatrix Fin.succ (1 : Fin (d + 2)).succAbove).submatrix
              (0 : Fin (d + 1)).succAbove Fin.succ) = G_Ad R d := by
          ext i j
          simp only [Matrix.submatrix_apply, Fin.succAbove_zero, G_Ad, Matrix.of_apply]
          have hsj : ((1 : Fin (d + 2)).succAbove j.succ : ℕ) = (j : ℕ) + 2 := by
            have hlt : (1 : Fin (d + 2)) ≤ j.succ.castSucc := by
              change 1 ≤ (j : ℕ) + 1; omega
            rw [Fin.succAbove_of_le_castSucc _ _ hlt]
            rfl
          simp only [Fin.ext_iff, Fin.val_succ, hsj]
          split_ifs <;> try rfl
          all_goals omega
        rw [h00, hsub00]
        simp
      have h00 : G_Ad R (d + 2) 0 0 = 2 := by simp [G_Ad]
      have h01 : G_Ad R (d + 2) 0 (1 : Fin (d + 2)) = -1 := by
        have hv0 : ((0 : Fin (d + 2)) : ℕ) = 0 := rfl
        have hv1 : ((1 : Fin (d + 2)) : ℕ) = 1 := rfl
        have hne : (0 : Fin (d + 2)) ≠ (1 : Fin (d + 2)) := by
          intro h; have := congrArg Fin.val h; omega
        simp only [G_Ad, Matrix.of_apply, hne, ↓reduceIte, hv0, hv1]
        simp
      rw [h1eq, hsub0, hsub1_det, h00, h01]
      rw [ih (d + 1) (by omega), ih d (by omega)]
      simp only [Fin.val_zero, Fin.val_one, pow_zero, pow_one]
      push_cast
      ring

/-- Exact ramp action: `G_{A_d} *ᵥ (1, 2, ..., d)^T = (0, ..., 0, d + 1)^T` for all `d ≥ 1`. -/
theorem G_Ad_mulVec_ramp (R : Type*) [CommRing R] (d : ℕ) (i : Fin d) :
    (G_Ad R d *ᵥ rampVec R d) i = if (i : ℕ) + 1 = d then (d : R) + 1 else 0 := by
  simp only [Matrix.mulVec, dotProduct, G_Ad, Matrix.of_apply, rampVec]
  have hsum : ∀ j : Fin d,
      (if i = j then (2 : R)
        else if (i : ℕ) + 1 = (j : ℕ) ∨ (j : ℕ) + 1 = (i : ℕ) then -1 else 0)
        * ((j : ℕ) + 1 : R) =
      (if j = i then 2 * ((i : ℕ) + 1 : R) else 0) +
      (if (j : ℕ) + 1 = (i : ℕ) then -((i : ℕ) : R) else 0) +
      (if (i : ℕ) + 1 = (j : ℕ) then -((i : ℕ) + 2 : R) else 0) := by
    intro j
    by_cases h1 : i = j
    · subst h1; simp
    · by_cases h2 : (i : ℕ) + 1 = (j : ℕ)
      · have hne : j ≠ i := Ne.symm h1
        have h3 : ¬ (j : ℕ) + 1 = (i : ℕ) := by omega
        have hcast : ((j : ℕ) : R) = ((i : ℕ) : R) + 1 := by
          rw [← h2, Nat.cast_add, Nat.cast_one]
        simp [h1, h2, hne, h3, hcast]; ring
      · by_cases h3 : (j : ℕ) + 1 = (i : ℕ)
        · have hne : j ≠ i := Ne.symm h1
          have hcast : ((j : ℕ) : R) + 1 = ((i : ℕ) : R) := by
            rw [← h3, Nat.cast_add, Nat.cast_one]
          simp [h1, h2, h3, hne, hcast]
        · have hne : j ≠ i := Ne.symm h1
          simp [h1, h2, h3, hne]
  simp_rw [hsum, Finset.sum_add_distrib]
  have hS1 : (∑ j : Fin d, if j = i then 2 * ((i : ℕ) + 1 : R) else 0) =
      2 * ((i : ℕ) + 1 : R) := by simp
  have hS2 : (∑ j : Fin d, if (j : ℕ) + 1 = (i : ℕ) then -((i : ℕ) : R) else 0) =
      if (i : ℕ) = 0 then 0 else -((i : ℕ) : R) := by
    by_cases hi0 : (i : ℕ) = 0
    · simp only [hi0, ↓reduceIte]
      apply Finset.sum_eq_zero; intro j _
      simp only [show (j : ℕ) + 1 ≠ 0 by omega, ↓reduceIte]
    · simp only [hi0, ↓reduceIte]
      let p : Fin d := ⟨(i : ℕ) - 1, by omega⟩
      rw [Finset.sum_eq_single p]
      · have hp : (p : ℕ) + 1 = (i : ℕ) := by simp [p]; omega
        simp [hp]
      · intro j _ hjp
        have hne : (j : ℕ) + 1 ≠ (i : ℕ) := by
          intro heq; apply hjp; ext; simp [p]; omega
        simp [hne]
      · intro h; exact absurd (Finset.mem_univ p) h
  have hS3 : (∑ j : Fin d, if (i : ℕ) + 1 = (j : ℕ) then -((i : ℕ) + 2 : R) else 0) =
      if (i : ℕ) + 1 = d then 0 else -((i : ℕ) + 2 : R) := by
    by_cases hid : (i : ℕ) + 1 = d
    · simp only [hid, ↓reduceIte]
      apply Finset.sum_eq_zero; intro j _
      simp only [show d ≠ (j : ℕ) by have := j.isLt; omega, ↓reduceIte]
    · simp only [hid, ↓reduceIte]
      let q : Fin d := ⟨(i : ℕ) + 1, by omega⟩
      rw [Finset.sum_eq_single q]
      · simp [q]
      · intro j _ hjq
        have hne : (i : ℕ) + 1 ≠ (j : ℕ) := by
          intro heq; apply hjq; ext; simp [q]; omega
        simp [hne]
      · intro h; exact absurd (Finset.mem_univ q) h
  rw [hS1, hS2, hS3]
  by_cases hi0 : (i : ℕ) = 0 <;> by_cases hid : (i : ℕ) + 1 = d
  · have hd1 : d = 1 := by omega
    simp only [hi0, ↓reduceIte, Nat.cast_zero, zero_add, add_zero, hd1, Nat.cast_one]
    ring
  · have hdne : (1 : ℕ) ≠ d := by omega
    simp only [hi0, hdne, ↓reduceIte, Nat.cast_zero, zero_add, add_zero]
    ring
  · have hid' : ((i : ℕ) : R) + 1 = (d : R) := by
      rw [← Nat.cast_one, ← Nat.cast_add, hid]
    simp only [hi0, hid, ↓reduceIte]
    linear_combination hid'
  · simp only [hi0, hid, ↓reduceIte]
    ring

/-- Sharp `[NULL]` `A_d` Norm-Trace Degeneracy Wall: for EVERY dimension `d ≥ 1` and EVERY
    modulus `n ≥ 2` with `gcd(n, d + 1) > 1`, `G_{A_d} mod n` has an EXPLICIT nonzero kernel
    vector `((n / gcd(n, d + 1)) • rampVec)`! -/
theorem G_Ad_degenerate_wall {d n : ℕ} (hd : 1 ≤ d) (hn : 2 ≤ n)
    (hg : 1 < Nat.gcd n (d + 1)) :
    let v : Fin d → ZMod n := ((n / Nat.gcd n (d + 1) : ℕ) : ZMod n) • rampVec (ZMod n) d
    v ≠ 0 ∧ G_Ad (ZMod n) d *ᵥ v = 0 := by
  have : NeZero n := ⟨by omega⟩
  set g := Nat.gcd n (d + 1)
  have hg_dvd_n : g ∣ n := Nat.gcd_dvd_left n (d + 1)
  have hg_dvd_d : g ∣ d + 1 := Nat.gcd_dvd_right n (d + 1)
  have hdiv_pos : 0 < n / g := Nat.div_pos (Nat.le_of_dvd (by omega) hg_dvd_n) (by omega)
  have hdiv_lt : n / g < n := Nat.div_lt_self (by omega) hg
  constructor
  · intro hv0
    have h0 := congrFun hv0 ⟨0, by omega⟩
    simp only [Pi.smul_apply, smul_eq_mul, rampVec, Nat.cast_zero, zero_add,
      mul_one, Pi.zero_apply] at h0
    have hdvd : n ∣ n / g := (ZMod.natCast_eq_zero_iff (n / g) n).mp h0
    exact absurd (Nat.le_of_dvd hdiv_pos hdvd) (by omega)
  · ext i
    rw [Matrix.mulVec_smul, Pi.smul_apply, G_Ad_mulVec_ramp, Pi.zero_apply]
    split_ifs
    · simp only [smul_eq_mul]
      have hmul : (n / g) * (d + 1) = n * ((d + 1) / g) := by
        calc
          (n / g) * (d + 1) = (n / g) * (g * ((d + 1) / g)) := by
            rw [Nat.mul_div_cancel' hg_dvd_d]
          _ = ((n / g) * g) * ((d + 1) / g) := by ring
          _ = n * ((d + 1) / g) := by rw [Nat.div_mul_cancel hg_dvd_n]
      have hcast : ((n / g : ℕ) : ZMod n) * ((d : ZMod n) + 1) =
          (((n / g) * (d + 1) : ℕ) : ZMod n) := by push_cast; rfl
      rw [hcast, hmul, Nat.cast_mul, ZMod.natCast_self, zero_mul]
    · simp

end AdDegeneracyWall

/-! ### III.3 The Unimodular `E_8` Self-Dual Finite Weyl Theorem & `E_8 / 2 E_8`
    Arf-0 Orbit Decomposition (`1 + 135 + 120 = 256`) -/

section UnimodularE8Weyl

/-- Bourbaki `8×8` `E_8` Cartan/Gram matrix `G_{E_8}` over any commutative ring `R`. -/
def G_E8 (R : Type*) [CommRing R] : Matrix (Fin 8) (Fin 8) R :=
  !![ 2,  0, -1,  0,  0,  0,  0,  0;
      0,  2,  0, -1,  0,  0,  0,  0;
     -1,  0,  2, -1,  0,  0,  0,  0;
      0, -1, -1,  2, -1,  0,  0,  0;
      0,  0,  0, -1,  2, -1,  0,  0;
      0,  0,  0,  0, -1,  2, -1,  0;
      0,  0,  0,  0,  0, -1,  2, -1;
      0,  0,  0,  0,  0,  0, -1,  2]

/-- Exact integer inverse `G_{E_8}⁻¹ ∈ M_8(ℤ)` (proving universal unimodularity!). -/
def G_E8_inv (R : Type*) [CommRing R] : Matrix (Fin 8) (Fin 8) R :=
  !![ 4,  5,  7, 10,  8,  6,  4,  2;
      5,  8, 10, 15, 12,  9,  6,  3;
      7, 10, 14, 20, 16, 12,  8,  4;
     10, 15, 20, 30, 24, 18, 12,  6;
      8, 12, 16, 24, 20, 15, 10,  5;
      6,  9, 12, 18, 15, 12,  8,  4;
      4,  6,  8, 12, 10,  8,  6,  3;
      2,  3,  4,  6,  5,  4,  3,  2]

/-- Exact integer-scaled lower-triangular Cholesky factor `60 • L_{E_8} ∈ M_8(ℤ)` of
    `216000 • G_{E_8} = L_{E_8,ℤ} D_{E_8,ℤ} L_{E_8,ℤ}ᵀ`. -/
def L_E8_int : Matrix (Fin 8) (Fin 8) ℤ :=
  !![ 60,   0,   0,   0,   0,   0,   0,  0;
       0,  60,   0,   0,   0,   0,   0,  0;
     -30,   0,  60,   0,   0,   0,   0,  0;
       0, -30, -40,  60,   0,   0,   0,  0;
       0,   0,   0, -72,  60,   0,   0,  0;
       0,   0,   0,   0, -75,  60,   0,  0;
       0,   0,   0,   0,   0, -80,  60,  0;
       0,   0,   0,   0,   0,   0, -90, 60]

/-- Exact integer-scaled positive diagonal pivots `60 • D_{E_8}` (product = `60^8`!). -/
def D_E8_int : Fin 8 → ℤ := ![120, 120, 90, 50, 48, 45, 40, 30]

/-- `G_{E_8}` is symmetric over every commutative ring `R`. -/
theorem G_E8_symm (R : Type*) [CommRing R] : (G_E8 R)ᵀ = G_E8 R := by
  ext i j; fin_cases i <;> fin_cases j <;> rfl

/-- Exact integer inverse identity `G_{E_8} * G_{E_8}⁻¹ = I_8` and `G_{E_8}⁻¹ * G_{E_8} = I_8`
    over `ℤ`. -/
theorem G_E8_mul_inv_int :
    G_E8 ℤ * G_E8_inv ℤ = 1 ∧ G_E8_inv ℤ * G_E8 ℤ = 1 := by
  decide

/-- Exact integer map `G_E8 R = (G_E8 ℤ).map (Int.castRingHom R)`. -/
private lemma G_E8_map_int (R : Type*) [CommRing R] :
    G_E8 R = (G_E8 ℤ).map (Int.castRingHom R) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [G_E8]

private lemma G_E8_inv_map_int (R : Type*) [CommRing R] :
    G_E8_inv R = (G_E8_inv ℤ).map (Int.castRingHom R) := by
  ext i j; fin_cases i <;> fin_cases j <;> simp [G_E8_inv]

/-- Universal inverse identity `G_{E_8} * G_{E_8}⁻¹ = I_8` over EVERY commutative ring `R`
    (in particular `ZMod n` for EVERY `n ≥ 2`!). -/
theorem G_E8_mul_inv (R : Type*) [CommRing R] :
    G_E8 R * G_E8_inv R = 1 ∧ G_E8_inv R * G_E8 R = 1 := by
  rw [G_E8_map_int, G_E8_inv_map_int]
  constructor
  · rw [← Matrix.map_mul, G_E8_mul_inv_int.1, Matrix.map_one _ (map_zero _) (map_one _)]
  · rw [← Matrix.map_mul, G_E8_mul_inv_int.2, Matrix.map_one _ (map_zero _) (map_one _)]

/-- Integer `L D Lᵀ` factorization `216000 • G_{E_8} = L_{E_8,ℤ} D_{E_8,ℤ} L_{E_8,ℤ}ᵀ`
    over `ℤ` (proving both `det = 1` and positive definiteness in milliseconds!). -/
theorem G_E8_LDLT_int :
    (216000 : ℤ) • G_E8 ℤ = L_E8_int * Matrix.diagonal D_E8_int * L_E8_intᵀ := by
  decide

/-- Unimodularity of `E_8`: `det G_{E_8} = 1` over `ℤ` and over EVERY commutative ring `R`
    (hence `det (G_{E_8} mod n) = 1`, a unit for EVERY `n ≥ 2`!). -/
theorem G_E8_det_one (R : Type*) [CommRing R] : (G_E8 R).det = 1 := by
  have hZ : (G_E8 ℤ).det = 1 := by
    have hdet := congrArg Matrix.det G_E8_LDLT_int
    rw [Matrix.det_smul, Fintype.card_fin, Matrix.det_mul, Matrix.det_mul, Matrix.det_transpose,
      Matrix.det_diagonal] at hdet
    have hUT : L_E8_intᵀ.BlockTriangular id := by
      intro i j hij
      fin_cases i <;> fin_cases j <;> simp_all [L_E8_int]
    have hLdet : L_E8_int.det = (60 : ℤ) ^ 8 := by
      rw [← Matrix.det_transpose, Matrix.det_of_isUpperTriangular hUT]
      decide
    have hDprod : (∏ i : Fin 8, D_E8_int i) = (60 : ℤ) ^ 8 := by decide
    rw [hLdet, hDprod] at hdet
    have hpow :
        (60 : ℤ) ^ 8 * (60 : ℤ) ^ 8 * (60 : ℤ) ^ 8 = (216000 : ℤ) ^ 8 * 1 := by norm_num
    rw [hpow] at hdet
    exact mul_left_cancel₀ (by norm_num : (216000 : ℤ) ^ 8 ≠ 0) hdet
  rw [G_E8_map_int R]
  calc
    ((G_E8 ℤ).map (Int.castRingHom R)).det
        = (Int.castRingHom R) (G_E8 ℤ).det :=
          (RingHom.map_det (Int.castRingHom R) (G_E8 ℤ)).symm
    _ = 1 := by rw [hZ, map_one]

/-- Universal Non-Degeneracy of `E_8 / n E_8`: for EVERY `n ≥ 2`, `G_{E_8} mod n` has
    ZERO kernel (`G_{E_8} *ᵥ b = 0 ↔ b = 0`) — 100% non-degenerate norm-trace pairing! -/
theorem G_E8_universal_nondegenerate (n : ℕ) [NeZero n] (b : Fin 8 → ZMod n) :
    G_E8 (ZMod n) *ᵥ b = 0 ↔ b = 0 := by
  constructor
  · intro h
    have hinv := congrArg (fun v ↦ G_E8_inv (ZMod n) *ᵥ v) h
    rw [Matrix.mulVec_mulVec, (G_E8_mul_inv (ZMod n)).2, Matrix.one_mulVec,
      Matrix.mulVec_zero] at hinv
    exact hinv
  · intro h; subst h; simp

/-- The 8 integral simple reflection matrices `R_k = I_8 - E_{kk} G_{E_8} ∈ GL_8(ℤ)` generating
    the Weyl group `W(E_8)` (order `696,729,600`). -/
def E8_refl (R : Type*) [CommRing R] (k : Fin 8) : Matrix (Fin 8) (Fin 8) R :=
  Matrix.of fun i j ↦ (1 : Matrix (Fin 8) (Fin 8) R) i j - if i = k then G_E8 R k j else 0

private lemma G_E8_diag_two (R : Type*) [CommRing R] (k : Fin 8) : G_E8 R k k = 2 := by
  fin_cases k <;> rfl

/-- Every simple reflection `R_k` (`k = 0..7`) is an exact involution: `R_k^2 = I_8`. -/
theorem E8_refl_sq (R : Type*) [CommRing R] (k : Fin 8) :
    E8_refl R k * E8_refl R k = 1 := by
  ext i j
  simp only [E8_refl, Matrix.mul_apply, Matrix.of_apply]
  have hdiag : G_E8 R k k = 2 := G_E8_diag_two R k
  by_cases hik : i = k
  · subst hik
    simp only [↓reduceIte, Matrix.one_apply]
    have hsum : ∀ x : Fin 8,
        ((if i = x then (1 : R) else 0) - G_E8 R i x) *
          ((if x = j then 1 else 0) - if x = i then G_E8 R i j else 0) =
        (if x = j then (if i = j then 1 else 0) - G_E8 R i j else 0) -
        (if x = i then (1 - G_E8 R i i) * G_E8 R i j else 0) := by
      intro x
      by_cases hxi : x = i <;> by_cases hxj : x = j
      · subst hxi; subst hxj; simp; ring
      · subst hxi; simp [hxj]
      · subst hxj; simp [Ne.symm hxi, hxi]
      · simp [Ne.symm hxi, hxi, hxj]
    simp only [hsum, Finset.sum_sub_distrib, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte,
      hdiag]
    ring
  · simp only [hik, ↓reduceIte, sub_zero, Matrix.one_apply]
    have hsum : ∀ x : Fin 8,
        (if i = x then (1 : R) else 0) *
          ((if x = j then 1 else 0) - if x = k then G_E8 R k j else 0) =
        if x = i then (if i = j then 1 else 0) else 0 := by
      intro x
      by_cases hxi : x = i
      · subst hxi; simp [hik]
      · simp [Ne.symm hxi, hxi]
    simp only [hsum, Finset.sum_ite_eq', Finset.mem_univ, ↓reduceIte]

/-- Every simple reflection `R_k` (`k = 0..7`) has determinant `-1` over every commutative
    ring `R`. -/
theorem E8_refl_det (R : Type*) [CommRing R] (k : Fin 8) : (E8_refl R k).det = -1 := by
  rw [← Matrix.det_transpose, Matrix.det_apply']
  rw [Finset.sum_eq_single (1 : Equiv.Perm (Fin 8))]
  · simp only [Equiv.Perm.sign_one, Units.val_one, Equiv.Perm.coe_one, id_eq,
      Matrix.transpose_apply]
    rw [Finset.prod_eq_single k]
    · simp [E8_refl, G_E8_diag_two]
      norm_num
    · intro i _ hik; simp [E8_refl, hik]
    · intro h; exact absurd (Finset.mem_univ k) h
  · intro σ _ hσ1
    have hex : ∃ i : Fin 8, i ≠ k ∧ σ i ≠ i := by
      by_contra hall
      push Not at hall
      apply hσ1
      apply Equiv.ext
      intro x
      change σ x = x
      by_cases hxk : x = k
      · subst hxk
        by_contra hne
        exact hne (σ.injective (hall (σ x) hne))
      · exact hall x hxk
    obtain ⟨i, hik, hσi⟩ := hex
    have hzero : (E8_refl R k)ᵀ (σ i) i = 0 := by
      simp [E8_refl, hik, Ne.symm hσi]
    have hprod : (∏ j : Fin 8, (E8_refl R k)ᵀ (σ j) j) = 0 :=
      Finset.prod_eq_zero (Finset.mem_univ i) hzero
    rw [hprod, mul_zero]
  · intro h; exact absurd (Finset.mem_univ 1) h

/-- Exact `E_8` lattice isometry of all 8 simple reflections: `R_kᵀ G_{E_8} R_k = G_{E_8}`
    over EVERY commutative ring `R`! -/
theorem E8_refl_isometry (R : Type*) [CommRing R] (k : Fin 8) :
    (E8_refl R k)ᵀ * G_E8 R * E8_refl R k = G_E8 R := by
  have hsym : ∀ a b : Fin 8, G_E8 R a b = G_E8 R b a := fun a b ↦
    congrFun (congrFun (G_E8_symm R) b) a
  have hdiag : G_E8 R k k = 2 := G_E8_diag_two R k
  have hRG : G_E8 R * E8_refl R k =
      Matrix.of fun i j ↦ G_E8 R i j - G_E8 R i k * G_E8 R k j := by
    ext i j
    simp only [Matrix.mul_apply, E8_refl, Matrix.of_apply, Matrix.one_apply, mul_sub]
    rw [Finset.sum_sub_distrib]
    have h1 : (∑ x : Fin 8, G_E8 R i x * (if x = j then 1 else 0)) = G_E8 R i j := by
      simp [mul_ite]
    have h2 : (∑ x : Fin 8, G_E8 R i x * (if x = k then G_E8 R k j else 0)) =
        G_E8 R i k * G_E8 R k j := by
      simp [mul_ite]
    rw [h1, h2]
  rw [Matrix.mul_assoc, hRG]
  ext i j
  simp only [Matrix.mul_apply, Matrix.transpose_apply, E8_refl, Matrix.of_apply,
    Matrix.one_apply, sub_mul]
  rw [Finset.sum_sub_distrib]
  have h1 : (∑ x : Fin 8, (if x = i then (1 : R) else 0) * (G_E8 R x j - G_E8 R x k * G_E8 R k j))
      = G_E8 R i j - G_E8 R i k * G_E8 R k j := by simp
  have h2 :
      (∑ x : Fin 8, (if x = k then G_E8 R k i else 0) * (G_E8 R x j - G_E8 R x k * G_E8 R k j))
      = G_E8 R k i * (G_E8 R k j - G_E8 R k k * G_E8 R k j) := by simp
  rw [h1, h2, hdiag, hsym k i]
  ring

/-- Exact bilinear-form invariance under every simple reflection:
    `(R_k a)ᵀ G_{E_8} (R_k b) = aᵀ G_{E_8} b`. -/
theorem E8_refl_bilinear_invariance (R : Type*) [CommRing R] (k : Fin 8) (a b : Fin 8 → R) :
    dotProduct (E8_refl R k *ᵥ a) (G_E8 R *ᵥ (E8_refl R k *ᵥ b)) =
      dotProduct a (G_E8 R *ᵥ b) := by
  calc
    dotProduct (E8_refl R k *ᵥ a) (G_E8 R *ᵥ (E8_refl R k *ᵥ b))
        = dotProduct (G_E8 R *ᵥ (E8_refl R k *ᵥ b)) (E8_refl R k *ᵥ a) := dotProduct_comm _ _
    _ = dotProduct ((G_E8 R *ᵥ (E8_refl R k *ᵥ b)) ᵥ* E8_refl R k) a :=
          Matrix.dotProduct_mulVec _ _ _
    _ = dotProduct ((E8_refl R k)ᵀ *ᵥ (G_E8 R *ᵥ (E8_refl R k *ᵥ b))) a := by
          rw [← Matrix.mulVec_transpose]
    _ = dotProduct a (((E8_refl R k)ᵀ * G_E8 R * E8_refl R k) *ᵥ b) := by
          rw [dotProduct_comm, Matrix.mulVec_mulVec, Matrix.mulVec_mulVec, Matrix.mul_assoc]
    _ = dotProduct a (G_E8 R *ᵥ b) := by rw [E8_refl_isometry]

/-- Additive character `χ_n(k) = exp(2π i k / n)` on `ZMod n`. -/
noncomputable def chiE8 (n : ℕ) (k : ZMod n) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I * (k.val : ℂ) / (n : ℂ))

/-- Exact multiplicativity `χ_n(x + y) = χ_n(x) * χ_n(y)`. -/
theorem chiE8_add {n : ℕ} [NeZero n] (x y : ZMod n) :
    chiE8 n (x + y) = chiE8 n x * chiE8 n y := by
  have hn0 : (n : ℂ) ≠ 0 := Nat.cast_ne_zero.mpr (NeZero.ne n)
  have hval : ((x + y).val : ℕ) + n * ((x.val + y.val) / n) = x.val + y.val := by
    rw [ZMod.val_add]
    exact Nat.mod_add_div (x.val + y.val) n
  have hvalC : (((x + y).val : ℂ) + (n : ℂ) * (((x.val + y.val) / n : ℕ) : ℂ)) =
      (x.val : ℂ) + (y.val : ℂ) := by exact_mod_cast hval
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
            (((x + y).val : ℂ) +
              (n : ℂ) * (((x.val + y.val) / n : ℕ) : ℂ)) / (n : ℂ) := by
            rw [hvalC]
      _ = 2 * (Real.pi : ℂ) * Complex.I * ((x + y).val : ℂ) / (n : ℂ) +
            (((x.val + y.val) / n : ℕ) : ℂ) * (2 * Real.pi * Complex.I) := by
            field_simp [hn0]
  rw [chiE8, chiE8, chiE8, ← Complex.exp_add, hdiff, Complex.exp_add,
    Complex.exp_nat_mul_two_pi_mul_I, mul_one]

/-- Natural norm-trace `E_8` Finite Weyl shift operator `(U_a f)(x) = f(x + a)`. -/
def weylE8_U {n : ℕ} (a : Fin 8 → ZMod n) (f : (Fin 8 → ZMod n) → ℂ) :
    (Fin 8 → ZMod n) → ℂ :=
  fun x ↦ f (x + a)

/-- Natural norm-trace `E_8` Finite Weyl modulation operator
    `(V_b f)(x) = exp(2π i (bᵀ G_{E_8} x) / n) f(x)`. -/
noncomputable def weylE8_V {n : ℕ} (b : Fin 8 → ZMod n) (f : (Fin 8 → ZMod n) → ℂ) :
    (Fin 8 → ZMod n) → ℂ :=
  fun x ↦ chiE8 n (dotProduct b (G_E8 (ZMod n) *ᵥ x)) * f x

/-- Unitary Weyl-group permutation operator `(P_w f)(x) = f(w⁻¹ x)`. -/
def weylE8_P {n : ℕ} (winv : Matrix (Fin 8) (Fin 8) (ZMod n)) (f : (Fin 8 → ZMod n) → ℂ) :
    (Fin 8 → ZMod n) → ℂ :=
  fun x ↦ f (winv *ᵥ x)

/-- Exact `G_{E_8}`-paired Finite Weyl CCR: `U_a V_b = exp(2π i (bᵀ G_{E_8} a) / n) V_b U_a`
    for EVERY modulus `n ≥ 2`! -/
theorem weylE8_CCR {n : ℕ} [NeZero n] (a b : Fin 8 → ZMod n) (f : (Fin 8 → ZMod n) → ℂ) :
    weylE8_U a (weylE8_V b f) =
      fun x ↦ chiE8 n (dotProduct b (G_E8 (ZMod n) *ᵥ a)) * weylE8_V b (weylE8_U a f) x := by
  funext x
  simp only [weylE8_U, weylE8_V, Matrix.mulVec_add, dotProduct_add, chiE8_add]
  ring

/-- 100% Self-Dual `W(E_8)` Weyl Covariance Theorem (ZERO contragredient `w⁻ᵀ` needed!):
    for ANY `G_{E_8}`-isometry `w` (`wᵀ G_{E_8} w = G_{E_8}`) and EVERY modulus `n ≥ 2`,
    BOTH shifts AND modulations transform by the IDENTICAL matrix `w`:
    `P_w U_a P_w⁻¹ = U_{w a}` AND `P_w V_b P_w⁻¹ = V_{w b}`! -/
theorem weylE8_selfDual_covariance {n : ℕ}
    {w winv : Matrix (Fin 8) (Fin 8) (ZMod n)}
    (hl : w * winv = 1)
    (hiso : wᵀ * G_E8 (ZMod n) * w = G_E8 (ZMod n))
    (a b : Fin 8 → ZMod n) (f : (Fin 8 → ZMod n) → ℂ) :
    weylE8_P winv (weylE8_U a (weylE8_P w f)) = weylE8_U (w *ᵥ a) f ∧
    weylE8_P winv (weylE8_V b (weylE8_P w f)) = weylE8_V (w *ᵥ b) f := by
  constructor
  · funext x
    simp [weylE8_P, weylE8_U, Matrix.mulVec_add, Matrix.mulVec_mulVec, hl]
  · funext x
    have hgw : G_E8 (ZMod n) * winv = wᵀ * G_E8 (ZMod n) := by
      calc
        G_E8 (ZMod n) * winv = (wᵀ * G_E8 (ZMod n) * w) * winv := by rw [hiso]
        _ = wᵀ * G_E8 (ZMod n) * (w * winv) := by rw [Matrix.mul_assoc]
        _ = wᵀ * G_E8 (ZMod n) := by rw [hl, Matrix.mul_one]
    have hdot : dotProduct b (G_E8 (ZMod n) *ᵥ (winv *ᵥ x)) =
        dotProduct (w *ᵥ b) (G_E8 (ZMod n) *ᵥ x) := by
      rw [Matrix.mulVec_mulVec, hgw, ← Matrix.mulVec_mulVec,
        Matrix.dotProduct_mulVec, ← Matrix.mulVec_transpose, Matrix.transpose_transpose]
    simp only [weylE8_P, weylE8_V]
    rw [hdot, Matrix.mulVec_mulVec, hl, Matrix.one_mulVec]

/-- Explicit specialization of 100% self-dual Weyl covariance to ALL 8 simple reflections
    `R_k` (`k = 0..7`) for EVERY modulus `n ≥ 2`! -/
theorem weylE8_simple_refl_selfDual {n : ℕ} (k : Fin 8)
    (a b : Fin 8 → ZMod n) (f : (Fin 8 → ZMod n) → ℂ) :
    weylE8_P (E8_refl (ZMod n) k) (weylE8_U a (weylE8_P (E8_refl (ZMod n) k) f)) =
      weylE8_U (E8_refl (ZMod n) k *ᵥ a) f ∧
    weylE8_P (E8_refl (ZMod n) k) (weylE8_V b (weylE8_P (E8_refl (ZMod n) k) f)) =
      weylE8_V (E8_refl (ZMod n) k *ᵥ b) f :=
  weylE8_selfDual_covariance (E8_refl_sq (ZMod n) k)
    (E8_refl_isometry (ZMod n) k) a b f

/-- Arf-0 quadratic form `q(x) = (1/2) xᵀ G_{E_8} x (mod 2)` on `E_8 / 2 E_8`. -/
def qE8 (x : Fin 8 → ZMod 2) : ZMod 2 :=
  x 0 + x 1 + x 2 + x 3 + x 4 + x 5 + x 6 + x 7 +
  x 0 * x 2 + x 1 * x 3 + x 2 * x 3 + x 3 * x 4 + x 4 * x 5 + x 5 * x 6 + x 6 * x 7

/-- `q_{E_8}` is 100% invariant under ALL 8 simple reflections `R_k mod 2` (`k = 0..7`) for
    every `x ∈ 𝔽_2^8`! -/
theorem qE8_refl_invariant (k : Fin 8) (x : Fin 8 → ZMod 2) :
    qE8 (E8_refl (ZMod 2) k *ᵥ x) = qE8 x := by
  have hsq : ∀ a : ZMod 2, a ^ 2 = a := by decide
  have hsub : ∀ a b : ZMod 2, a - b = a + b := by decide
  have hneg : ∀ a : ZMod 2, -a = a := by decide
  have h20 : (2 : ZMod 2) = 0 := by decide
  fin_cases k
  · have hv : E8_refl (ZMod 2) 0 *ᵥ x =
        ![x 0 + x 2, x 1, x 2, x 3, x 4, x 5, x 6, x 7] := by
      ext i; fin_cases i <;>
        simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20]
    change qE8 (E8_refl (ZMod 2) 0 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 1 *ᵥ x =
        ![x 0, x 1 + x 3, x 2, x 3, x 4, x 5, x 6, x 7] := by
      ext i; fin_cases i <;>
        simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20]
    change qE8 (E8_refl (ZMod 2) 1 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 2 *ᵥ x =
        ![x 0, x 1, x 2 + x 0 + x 3, x 3, x 4, x 5, x 6, x 7] := by
      ext i; fin_cases i <;>
        (simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20];
         try ring)
    change qE8 (E8_refl (ZMod 2) 2 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 3 *ᵥ x =
        ![x 0, x 1, x 2, x 3 + x 1 + x 2 + x 4, x 4, x 5, x 6, x 7] := by
      ext i; fin_cases i <;>
        (simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20];
         try ring)
    change qE8 (E8_refl (ZMod 2) 3 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 4 *ᵥ x =
        ![x 0, x 1, x 2, x 3, x 4 + x 3 + x 5, x 5, x 6, x 7] := by
      ext i; fin_cases i <;>
        (simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20];
         try ring)
    change qE8 (E8_refl (ZMod 2) 4 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 5 *ᵥ x =
        ![x 0, x 1, x 2, x 3, x 4, x 5 + x 4 + x 6, x 6, x 7] := by
      ext i; fin_cases i <;>
        (simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20];
         try ring)
    change qE8 (E8_refl (ZMod 2) 5 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 6 *ᵥ x =
        ![x 0, x 1, x 2, x 3, x 4, x 5, x 6 + x 5 + x 7, x 7] := by
      ext i; fin_cases i <;>
        (simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20];
         try ring)
    change qE8 (E8_refl (ZMod 2) 6 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring
  · have hv : E8_refl (ZMod 2) 7 *ᵥ x =
        ![x 0, x 1, x 2, x 3, x 4, x 5, x 6, x 7 + x 6] := by
      ext i; fin_cases i <;>
        (simp [E8_refl, G_E8, Matrix.mulVec, dotProduct, Fin.sum_univ_eight, hsub, hneg, h20];
         try ring)
    change qE8 (E8_refl (ZMod 2) 7 *ᵥ x) = qE8 x
    rw [hv]; simp only [qE8, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val]
    ring_nf; simp [hsq, h20]; ring

/-- Triangular linear bijection `(Fin 8 → ZMod 2) ≃ (ZMod 2)^4 × (ZMod 2)^4` decoupling `qE8`
    into two independent 4-variable blocks. -/
def qE8_blockEquiv :
    (Fin 8 → ZMod 2) ≃
      (ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2) × (ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2) where
  toFun x := ((x 0 + x 3, x 2, x 1 + x 4, x 3), (x 4 + x 6, x 5, x 6, x 7))
  invFun p :=
    let a := p.1; let b := p.2
    ![a.1 + a.2.2.2, a.2.2.1 + b.1 + b.2.2.1, a.2.1, a.2.2.2,
      b.1 + b.2.2.1, b.2.1, b.2.2.1, b.2.2.2]
  left_inv x := by
    have h20 : (2 : ZMod 2) = 0 := by decide
    ext i; fin_cases i <;> (dsimp; try (ring_nf; simp [h20]))
  right_inv p := by
    have h20 : (2 : ZMod 2) = 0 := by decide
    rcases p with ⟨⟨u0, v0, u1, v1⟩, ⟨u2, v2, u3, v3⟩⟩
    ext <;> (dsimp; try (ring_nf; simp [h20]))

/-- Four-variable Arf-0 block form `B_L(u0, v0, u1, v1) = (u0 v0 + u0 + v0) + (u1 v1 + u1)`. -/
def qE8_blockL (a : ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2) : ZMod 2 :=
  a.1 * a.2.1 + a.1 + a.2.1 + a.2.2.1 * a.2.2.2 + a.2.2.1

/-- Four-variable Arf-0 block form `B_R(u2, v2, u3, v3) = (u2 v2 + v2) + (u3 v3 + u3 + v3)`. -/
def qE8_blockR (b : ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2) : ZMod 2 :=
  b.1 * b.2.1 + b.2.1 + b.2.2.1 * b.2.2.2 + b.2.2.1 + b.2.2.2

/-- Exact block decoupling identity: `qE8 x = B_L(p.1) + B_R(p.2)`. -/
theorem qE8_eq_blocks (x : Fin 8 → ZMod 2) :
    qE8 x = qE8_blockL (qE8_blockEquiv x).1 + qE8_blockR (qE8_blockEquiv x).2 := by
  simp only [qE8, qE8_blockEquiv, qE8_blockL, qE8_blockR, Equiv.coe_fn_mk]
  ring_nf

/-- Exact `E_8 / 2 E_8` Arf-0 Orbit Decomposition Theorem:
    among all `256` vectors of `E_8 / 2 E_8 ≅ 𝔽_2^8`, there is EXACTLY
    `1` zero vector + `135` nonzero isotropic (`q = 0`) + `120` anisotropic (`q = 1`) = `256`! -/
theorem E8_mod2_arf0_orbit_counts :
    Fintype.card (Fin 8 → ZMod 2) = 256 ∧
    (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ x ≠ 0 ∧ qE8 x = 0)).card = 135 ∧
    (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 1)).card = 120 := by
  let S4 := ZMod 2 × ZMod 2 × ZMod 2 × ZMod 2
  have hL0 : (Finset.univ.filter (fun a : S4 ↦ qE8_blockL a = 0)).card = 6 := by decide
  have hL1 : (Finset.univ.filter (fun a : S4 ↦ qE8_blockL a = 1)).card = 10 := by decide
  have hR0 : (Finset.univ.filter (fun b : S4 ↦ qE8_blockR b = 0)).card = 6 := by decide
  have hR1 : (Finset.univ.filter (fun b : S4 ↦ qE8_blockR b = 1)).card = 10 := by decide
  have hcard256 : Fintype.card (Fin 8 → ZMod 2) = 256 := by
    simp [Fintype.card_pi, ZMod.card]
  have hbij0 :
      (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0)).card =
      (Finset.univ.filter (fun p : S4 × S4 ↦ qE8_blockL p.1 + qE8_blockR p.2 = 0)).card := by
    refine Finset.card_bij (fun x _ ↦ qE8_blockEquiv x) ?_ ?_ ?_
    · intro x hx
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hx ⊢
      rw [← qE8_eq_blocks, hx]
    · intro x1 _ x2 _ h; exact qE8_blockEquiv.injective h
    · intro p hp
      refine ⟨qE8_blockEquiv.symm p, ?_, qE8_blockEquiv.apply_symm_apply p⟩
      simp only [Finset.mem_filter, Finset.mem_univ, true_and] at hp ⊢
      rw [qE8_eq_blocks, qE8_blockEquiv.apply_symm_apply, hp]
  have hprod0 :
      (Finset.univ.filter (fun p : S4 × S4 ↦ qE8_blockL p.1 + qE8_blockR p.2 = 0)) =
      (Finset.univ.filter (fun a : S4 ↦ qE8_blockL a = 0) ×ˢ
        Finset.univ.filter (fun b : S4 ↦ qE8_blockR b = 0)) ∪
      (Finset.univ.filter (fun a : S4 ↦ qE8_blockL a = 1) ×ˢ
        Finset.univ.filter (fun b : S4 ↦ qE8_blockR b = 1)) := by
    ext ⟨a, b⟩
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_union, Finset.mem_product]
    have h2 : ∀ u v : ZMod 2, u + v = 0 ↔ (u = 0 ∧ v = 0) ∨ (u = 1 ∧ v = 1) := by decide
    exact h2 (qE8_blockL a) (qE8_blockR b)
  have hdisj0 : Disjoint
      (Finset.univ.filter (fun a : S4 ↦ qE8_blockL a = 0) ×ˢ
        Finset.univ.filter (fun b : S4 ↦ qE8_blockR b = 0))
      (Finset.univ.filter (fun a : S4 ↦ qE8_blockL a = 1) ×ˢ
        Finset.univ.filter (fun b : S4 ↦ qE8_blockR b = 1)) := by
    rw [Finset.disjoint_left]
    intro p h1 h2
    simp only [Finset.mem_product, Finset.mem_filter, Finset.mem_univ, true_and] at h1 h2
    have : (0 : ZMod 2) = 1 := h1.1.symm.trans h2.1
    exact zero_ne_one this
  have h136 : (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0)).card = 136 := by
    rw [hbij0, hprod0, Finset.card_union_of_disjoint hdisj0, Finset.card_product,
      Finset.card_product, hL0, hR0, hL1, hR1]
  have h0in : (0 : Fin 8 → ZMod 2) ∈
      Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0) :=
    Finset.mem_filter.mpr ⟨Finset.mem_univ _, by decide⟩
  have h135 :
      (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ x ≠ 0 ∧ qE8 x = 0)).card = 135 := by
    have heq : Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ x ≠ 0 ∧ qE8 x = 0) =
        (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0)).erase 0 := by
      ext x; simp [Finset.mem_erase]
    rw [heq, Finset.card_erase_of_mem h0in, h136]
  have h120 : (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 1)).card = 120 := by
    have hcomp :
        (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0)).card +
        (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 1)).card = 256 := by
      have hunion :
          (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0)) ∪
          (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 1)) = Finset.univ := by
        ext x
        simp only [Finset.mem_union, Finset.mem_filter, Finset.mem_univ, true_and, iff_true]
        have hcases : ∀ z : ZMod 2, z = 0 ∨ z = 1 := by decide
        exact hcases (qE8 x)
      have hdisj : Disjoint
          (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 0))
          (Finset.univ.filter (fun x : Fin 8 → ZMod 2 ↦ qE8 x = 1)) := by
        rw [Finset.disjoint_left]
        intro x h0 h1
        simp only [Finset.mem_filter, Finset.mem_univ, true_and] at h0 h1
        exact zero_ne_one (h0.symm.trans h1)
      rw [← Finset.card_union_of_disjoint hdisj, hunion, Finset.card_univ, hcard256]
    omega
  exact ⟨hcard256, h135, h120⟩

end UnimodularE8Weyl

end Hyperops.Paper31SwappableCoresE8Weyl5D
