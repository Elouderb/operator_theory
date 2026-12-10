/-
# Weyl multiplication = commutative rank-q law × central phase (clean lemmas)

Informal source: `D:\claudes_corner\notes\opgroups2\quaternion_weyl.md` (Task 2).

Heisenberg group in matrix coordinates `(x, y, z) ↔ I + x E₁₂ + y E₂₃ + z E₁₃`, so the
group law is `(x,y,z)(x',y',z') = (x+x', y+y', z+z'+x y')`.  The identity-normalised rank-q
generator `Φ̃_q(g) = (1-q)(g - 1) + q log g` sends `I + N` to `N - (q/2) N²`, i.e. it is the
coordinate change `z ↦ z - τ x y` with `τ = q/2`.

* `heis_mul_coord`     : in `τ`-coordinates the product is the commutative sum plus a central
                         phase `cocycle τ`: `ab = Ã_q(a,b) · exp(c_τ(a,b) E₁₃)`.
* `cocycle_identity`   : `c_τ` is a 2-cocycle on `R × R` (it is bilinear).
* `cocycle_coboundary` : `c_τ - c_τ'` is the coboundary of `v ↦ (τ' - τ) v₁ v₂`: the
                         cohomology class does not depend on `τ` (on `q`).
* `cocycle_antisymm`   : the antisymmetrisation of `c_τ` is the symplectic form
                         `x y' - x' y`, independent of `τ`.
* `cocycle_weyl`       : at `τ = 1/2` (q = 1) the cocycle is `½ ω` (Weyl / symmetric ordering).
* `no_finite_ccr`      : a commutator of finite square matrices over a field of characteristic 0
                         is never a nonzero scalar (trace), so the principal-log identity
                         `ab = exp(log a + log b) exp(½[log a, log b])` with a *central*
                         commutator cannot hold for finite clock/shift matrices.
* `swap_conj`          : for the 2×2 swap lift `P(c) = E₊ + c E₋` (c = e^{iπh}),
                         `Z P(c) Z = E₋ + c E₊ = c • P(c⁻¹)` for `c ≠ 0`: the would-be Weyl relation
                         for fractional powers reverses `h` instead of producing a central phase.
* `comm_law_lower_bound` : any commutative law misses `ab` or `ba` by at least `d(ab, ba)/2`.
-/
import Mathlib

namespace Hyperops.Groups.WeylPhase

variable {R : Type*} [CommRing R]

/-- Heisenberg product in matrix (standard-ordered) coordinates. -/
def heisMul (a b : R × R × R) : R × R × R :=
  (a.1 + b.1, a.2.1 + b.2.1, a.2.2 + b.2.2 + a.1 * b.2.1)

/-- The `Φ̃_q` coordinates, `τ = q/2`: `z ↦ z - τ x y`. -/
def coord (τ : R) (a : R × R × R) : R × R × R :=
  (a.1, a.2.1, a.2.2 - τ * a.1 * a.2.1)

/-- The phase cocycle `c_τ(v,w) = x y' - τ (x y' + x' y)` on `R × R`. -/
def cocycle (τ : R) (v w : R × R) : R :=
  v.1 * w.2 - τ * (v.1 * w.2 + w.1 * v.2)

/-- Product = commutative (transported) sum + central phase, in `τ`-coordinates. -/
theorem heis_mul_coord (τ : R) (a b : R × R × R) :
    coord τ (heisMul a b) =
      coord τ a + coord τ b + (0, 0, cocycle τ (a.1, a.2.1) (b.1, b.2.1)) := by
  simp only [coord, heisMul, cocycle, Prod.mk_add_mk, add_zero]
  refine Prod.ext rfl (Prod.ext rfl ?_)
  simp only
  ring

/-- The 2-cocycle identity. -/
theorem cocycle_identity (τ : R) (u v w : R × R) :
    cocycle τ u v + cocycle τ (u + v) w = cocycle τ v w + cocycle τ u (v + w) := by
  simp only [cocycle, Prod.fst_add, Prod.snd_add]
  ring

/-- Changing `τ` (i.e. `q`) changes the cocycle by a coboundary. -/
theorem cocycle_coboundary (τ τ' : R) (v w : R × R) :
    cocycle τ v w - cocycle τ' v w =
      (τ' - τ) * (v + w).1 * (v + w).2 - (τ' - τ) * v.1 * v.2 - (τ' - τ) * w.1 * w.2 := by
  simp only [cocycle, Prod.fst_add, Prod.snd_add]
  ring

/-- The antisymmetric part is the symplectic form, for every `τ`. -/
theorem cocycle_antisymm (τ : R) (v w : R × R) :
    cocycle τ v w - cocycle τ w v = v.1 * w.2 - w.1 * v.2 := by
  simp only [cocycle]
  ring

/-- At `τ = 1/2` (rank q = 1) the cocycle is half the symplectic form (Weyl ordering). -/
theorem cocycle_weyl {K : Type*} [Field K] [CharZero K] (v w : K × K) :
    cocycle (1 / 2 : K) v w = (v.1 * w.2 - w.1 * v.2) / 2 := by
  simp only [cocycle]
  ring

/-- No finite-dimensional canonical commutation relation: a commutator of square matrices over
a characteristic-zero field is a scalar only if that scalar is zero. -/
theorem no_finite_ccr {n K : Type*} [Fintype n] [DecidableEq n] [Nonempty n] [Field K]
    [CharZero K] (A B : Matrix n n K) (c : K) (h : A * B - B * A = c • (1 : Matrix n n K)) :
    c = 0 := by
  have ht := congrArg Matrix.trace h
  rw [Matrix.trace_sub, Matrix.trace_mul_comm A B, sub_self, Matrix.trace_smul,
    Matrix.trace_one, smul_eq_mul] at ht
  have hcard : (Fintype.card n : K) ≠ 0 := by
    exact_mod_cast (Fintype.card_pos (α := n)).ne'
  rcases mul_eq_zero.mp ht.symm with h1 | h1
  · exact h1
  · exact absurd h1 hcard

/-- The 2×2 symmetric and antisymmetric projectors and the clock `Z`. -/
noncomputable def Ep : Matrix (Fin 2) (Fin 2) ℂ := !![1/2, 1/2; 1/2, 1/2]
noncomputable def Em : Matrix (Fin 2) (Fin 2) ℂ := !![1/2, -(1/2); -(1/2), 1/2]
def Zc : Matrix (Fin 2) (Fin 2) ℂ := !![1, 0; 0, -1]

theorem Z_Ep_Z : Zc * Ep * Zc = Em := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [Zc, Ep, Em, Matrix.mul_apply, Fin.sum_univ_two]

theorem Z_Em_Z : Zc * Em * Zc = Ep := by
  ext i j; fin_cases i <;> fin_cases j <;>
    simp [Zc, Ep, Em, Matrix.mul_apply, Fin.sum_univ_two]

/-- Conjugating the swap lift `E₊ + c E₋` by the clock exchanges the projectors:
`Z (E₊ + c E₋) Z = E₋ + c E₊`. -/
theorem swap_conj (c : ℂ) : Zc * (Ep + c • Em) * Zc = Em + c • Ep := by
  rw [Matrix.mul_add, Matrix.add_mul, Z_Ep_Z, Matrix.mul_smul, Matrix.smul_mul, Z_Em_Z]

/-- Hence `Z P(c) Z = c • P(c⁻¹)`: for `c = e^{iπh}`, `Z P^h Z = e^{iπh} P^{-h}`. -/
theorem swap_conj_inv (c : ℂ) (hc : c ≠ 0) :
    Zc * (Ep + c • Em) * Zc = c • (Ep + c⁻¹ • Em) := by
  rw [swap_conj, smul_add, smul_smul, mul_inv_cancel₀ hc, one_smul, add_comm]

/-- Any commutative law misses one of `ab`, `ba` by at least half their distance. -/
theorem comm_law_lower_bound {G : Type*} [Mul G] [PseudoMetricSpace G] (op : G → G → G)
    (hop : ∀ a b, op a b = op b a) (a b : G) :
    dist (a * b) (b * a) / 2 ≤ max (dist (a * b) (op a b)) (dist (b * a) (op b a)) := by
  have h1 := dist_triangle (a * b) (op a b) (b * a)
  rw [dist_comm (op a b) (b * a), hop a b] at h1
  have h2 := le_max_left (dist (a * b) (op b a)) (dist (b * a) (op b a))
  have h3 := le_max_right (dist (a * b) (op b a)) (dist (b * a) (op b a))
  rw [hop a b]
  linarith

end Hyperops.Groups.WeylPhase
