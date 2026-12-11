/-
# Rank q as quantization ordering: the q ↔ 2 − q reflection (clean lemmas)

Informal source: `D:\claudes_corner\notes\opgroups2\weyl_quantization.md`.
Self-contained (does not import `WeylPhase.lean`); same coordinates:
Heisenberg `(x,y,z) ↔ I + x E₁₂ + y E₂₃ + z E₁₃`, `τ = q/2`, `coord τ : z ↦ z − τ x y`.

* `heisInv_spec`  : `heisInv` is the group inverse.
* `coord_inv`     : `coord τ (g⁻¹) = − coord (1−τ) g`, i.e. `Φ̃_q(g⁻¹) = −Φ̃_{2−q}(g)`:
                    inversion (adjoint) reflects rank `q ↦ 2 − q` (standard ↔ anti-standard).
* `cocycle_reverse` : `c_{1−τ}(w,v) = − c_τ(v,w)`.
* `cocycle_affine`  : `c_τ = (1−τ) c_0 + τ c_1` (affine in the rank).
* `cocycle_reflect_avg` : `(c_τ + c_{1−τ})/2 = c_{1/2}`: every reflection-symmetric rank
                    average of the *cocycles* is Weyl (Born–Jordan only appears after averaging
                    the exponentials, not the cocycles).
* `boxcox_inv`    : on the `s = 0` slice, `Φ_{0,q}(1/x) = −Φ_{0,2−q}(x)` for `x > 0`, `q ≠ 1`.
-/
import Mathlib

namespace Hyperops.Groups.WeylOrdering

variable {R : Type*} [CommRing R]

def heisMul (a b : R × R × R) : R × R × R :=
  (a.1 + b.1, a.2.1 + b.2.1, a.2.2 + b.2.2 + a.1 * b.2.1)

def heisInv (a : R × R × R) : R × R × R :=
  (-a.1, -a.2.1, -a.2.2 + a.1 * a.2.1)

def coord (τ : R) (a : R × R × R) : R × R × R :=
  (a.1, a.2.1, a.2.2 - τ * a.1 * a.2.1)

def cocycle (τ : R) (v w : R × R) : R :=
  v.1 * w.2 - τ * (v.1 * w.2 + w.1 * v.2)

theorem heisInv_spec (a : R × R × R) :
    heisMul a (heisInv a) = (0, 0, 0) ∧ heisMul (heisInv a) a = (0, 0, 0) := by
  refine ⟨?_, ?_⟩ <;>
  · simp only [heisMul, heisInv]
    refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> simp only <;> ring

theorem coord_inv (τ : R) (a : R × R × R) :
    coord τ (heisInv a) = -coord (1 - τ) a := by
  simp only [coord, heisInv]
  refine Prod.ext ?_ (Prod.ext ?_ ?_) <;> simp <;> ring

theorem cocycle_reverse (τ : R) (v w : R × R) :
    cocycle (1 - τ) w v = -cocycle τ v w := by
  simp only [cocycle]; ring

theorem cocycle_affine (τ : R) (v w : R × R) :
    cocycle τ v w = (1 - τ) * cocycle 0 v w + τ * cocycle 1 v w := by
  simp only [cocycle]; ring

theorem cocycle_reflect_avg {K : Type*} [Field K] [CharZero K] (τ : K) (v w : K × K) :
    (cocycle τ v w + cocycle (1 - τ) v w) / 2 = cocycle (1 / 2) v w := by
  simp only [cocycle]; field_simp; ring

theorem boxcox_inv {x q : ℝ} (hx : 0 < x) (hq : q ≠ 1) :
    ((x⁻¹) ^ (1 - q) - 1) / (1 - q) = -((x ^ (1 - (2 - q)) - 1) / (1 - (2 - q))) := by
  have h1 : (1 : ℝ) - (2 - q) = -(1 - q) := by ring
  have hq' : (1 : ℝ) - q ≠ 0 := sub_ne_zero.mpr (Ne.symm hq)
  rw [h1, Real.inv_rpow hx.le, Real.rpow_neg hx.le]
  have hp : x ^ (1 - q) ≠ 0 := (Real.rpow_pos_of_pos hx _).ne'
  have hq'' : -(1 - q) ≠ (0 : ℝ) := neg_ne_zero.mpr hq'
  field_simp

end Hyperops.Groups.WeylOrdering

