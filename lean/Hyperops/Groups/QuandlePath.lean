/-
# The quandle path `x ▷ y = φ(y)⁻¹ x φ(y)`

Informal source: `claudes_corner/notes/operator_theory_groups.md` §6 ("Result on item 2") and
`claudes_corner/notes/opgroups/algebraic_track.md` §4.

Let `φ : G → G` be **conjugation-equivariant**: `φ (g y g⁻¹) = g φ(y) g⁻¹`.  Then

* `x ▷ y := φ(y)⁻¹ x φ(y)` is right self-distributive, idempotent, and each right
  translation is a bijection: a quandle (`tri_self_distrib`, `tri_idem`, `tri_bijective`);
* a map `ψ` with `ψ(φ(y)⁻¹ x φ(y)) = ψ(y)⁻¹ ψ(x) ψ(y)` is a quandle morphism to the
  (right) conjugation quandle (`tri_hom`);
* integer powers `y ↦ y ^ n` are conjugation-equivariant, and `ψ = (·)^n` is such a morphism
  (`zpow_equivariant`, `zpow_tri_hom`).  This is the discrete shadow of the real-power path
  `x ▷_t y = y^{-t} x y^t` on a Lie group (real powers are not formalized here).

The same construction in Mathlib's left-handed convention (`act y x = φ(y) x φ(y)⁻¹`) is
packaged as a `Quandle` instance on `PhiConj φ`, with `ψ` giving a `ShelfHom` into Mathlib's
`Quandle.Conj G` (`PhiConj.toConj`).
-/
import Mathlib

namespace Hyperops.Groups

variable {G : Type*} [Group G]

/-- The right-handed operation `x ▷ y = φ(y)⁻¹ x φ(y)`. -/
def tri (φ : G → G) (x y : G) : G := (φ y)⁻¹ * x * φ y

/-- Conjugation-equivariance of a map `G → G`. -/
def ConjEquivariant (φ : G → G) : Prop := ∀ g y : G, φ (g * y * g⁻¹) = g * φ y * g⁻¹

/-- **Right self-distributivity**: `(x ▷ y) ▷ z = (x ▷ z) ▷ (y ▷ z)`. -/
theorem tri_self_distrib {φ : G → G} (hφ : ConjEquivariant φ) (x y z : G) :
    tri φ (tri φ x y) z = tri φ (tri φ x z) (tri φ y z) := by
  have h := hφ (φ z)⁻¹ y
  rw [inv_inv] at h
  unfold tri
  rw [h]
  group

/-- **Idempotence** `x ▷ x = x` (equivariance at `g = x` forces `φ x` to commute with `x`). -/
theorem tri_idem {φ : G → G} (hφ : ConjEquivariant φ) (x : G) : tri φ x x = x := by
  have h := hφ x x
  rw [mul_inv_cancel_right, eq_mul_inv_iff_mul_eq] at h
  -- h : φ x * x = x * φ x
  unfold tri
  rw [mul_assoc, ← h, inv_mul_cancel_left]

/-- Each right translation `x ↦ x ▷ y` is a bijection (no hypothesis on `φ` needed). -/
theorem tri_bijective (φ : G → G) (y : G) : Function.Bijective (fun x => tri φ x y) := by
  refine ⟨fun a b hab => ?_, fun x => ⟨φ y * x * (φ y)⁻¹, ?_⟩⟩
  · simpa [tri] using hab
  · simp [tri, mul_assoc]

/-- **Morphism lemma.** If `ψ (φ(y)⁻¹ x φ(y)) = ψ(y)⁻¹ ψ(x) ψ(y)` for all `x, y`, then `ψ`
carries `▷_φ` to plain (right) conjugation `▷_id`. -/
theorem tri_hom {φ ψ : G → G}
    (hψ : ∀ x y : G, ψ ((φ y)⁻¹ * x * φ y) = (ψ y)⁻¹ * ψ x * ψ y) (x y : G) :
    ψ (tri φ x y) = tri id (ψ x) (ψ y) := hψ x y

/-- Integer powers are conjugation-equivariant. -/
theorem zpow_equivariant (n : ℤ) : ConjEquivariant (fun y : G => y ^ n) :=
  fun _ _ => conj_zpow

/-- `ψ = (·)^n` maps the power quandle `▷_n` (with `φ = (·)^n`) to conjugation:
`(y⁻ⁿ x yⁿ)ⁿ = (yⁿ)⁻¹ xⁿ yⁿ`. -/
theorem zpow_tri_hom (n : ℤ) (x y : G) :
    (tri (fun y : G => y ^ n) x y) ^ n = tri id (x ^ n) (y ^ n) := by
  unfold tri
  have := conj_zpow (i := n) (a := (y ^ n)⁻¹) (b := x)
  rw [inv_inv] at this
  simpa using this

/-! ### Mathlib packaging (left-handed convention) -/

/-- A conjugation-equivariant self-map, bundled. -/
structure EquivariantMap (G : Type*) [Group G] where
  /-- the map -/
  toFun : G → G
  /-- `φ (g y g⁻¹) = g φ(y) g⁻¹` -/
  equivariant : ConjEquivariant toFun

/-- Type synonym carrying the quandle `y ◃ x = φ(y) x φ(y)⁻¹`. -/
def PhiConj {G : Type*} [Group G] (_φ : EquivariantMap G) : Type _ := G

/-- The left-handed action `y ◃ x = φ(y) x φ(y)⁻¹` on `G`. -/
def phiAct (φ : EquivariantMap G) (y x : G) : G := φ.toFun y * x * (φ.toFun y)⁻¹

/-- Inverse action. -/
def phiInvAct (φ : EquivariantMap G) (y x : G) : G := (φ.toFun y)⁻¹ * x * φ.toFun y

theorem phiAct_self_distrib (φ : EquivariantMap G) (x y z : G) :
    phiAct φ x (phiAct φ y z) = phiAct φ (phiAct φ x y) (phiAct φ x z) := by
  unfold phiAct
  rw [φ.equivariant]
  group

theorem phiAct_fix (φ : EquivariantMap G) (x : G) : phiAct φ x x = x := by
  have h := φ.equivariant x x
  rw [mul_inv_cancel_right, eq_mul_inv_iff_mul_eq] at h
  unfold phiAct
  rw [h, mul_inv_cancel_right]

theorem phiAct_left_inv (φ : EquivariantMap G) (y x : G) : phiInvAct φ y (phiAct φ y x) = x := by
  unfold phiInvAct phiAct
  group

theorem phiAct_right_inv (φ : EquivariantMap G) (y x : G) : phiAct φ y (phiInvAct φ y x) = x := by
  unfold phiInvAct phiAct
  group

instance PhiConj.quandle (φ : EquivariantMap G) : Quandle (PhiConj φ) where
  act := @phiAct G _ φ
  self_distrib := fun {x y z} => phiAct_self_distrib φ x y z
  invAct := @phiInvAct G _ φ
  left_inv := fun y x => phiAct_left_inv φ y x
  right_inv := fun y x => phiAct_right_inv φ y x
  fix := fun {x} => phiAct_fix φ x

theorem PhiConj.act_def (φ : EquivariantMap G) (y x : PhiConj φ) :
    Shelf.act y x = @phiAct G _ φ y x := rfl

/-- **Quandle morphism into Mathlib's conjugation quandle**: a map `ψ` with
`ψ(φ(y) x φ(y)⁻¹) = ψ(y) ψ(x) ψ(y)⁻¹` is a `ShelfHom (PhiConj φ) (Quandle.Conj G)`. -/
def PhiConj.toConj (φ : EquivariantMap G) (ψ : G → G)
    (hψ : ∀ x y : G, ψ (φ.toFun y * x * (φ.toFun y)⁻¹) = ψ y * ψ x * (ψ y)⁻¹) :
    ShelfHom (PhiConj φ) (Quandle.Conj G) where
  toFun := ψ
  map_act' := by
    intro y x
    rw [PhiConj.act_def, Quandle.conj_act_eq_conj]
    exact hψ x y

/-- The power map `y ↦ yⁿ` as an equivariant map. -/
def EquivariantMap.zpow (n : ℤ) : EquivariantMap G := ⟨fun y => y ^ n, zpow_equivariant n⟩

/-- `x ↦ xⁿ` is a quandle morphism from the power quandle to Mathlib's conjugation quandle. -/
def PhiConj.zpowToConj (n : ℤ) :
    ShelfHom (PhiConj (EquivariantMap.zpow (G := G) n)) (Quandle.Conj G) :=
  PhiConj.toConj _ (fun x => x ^ n) (fun _ _ => conj_zpow)

/-- At `n = 1` the morphism is the identity map onto conjugation. -/
theorem PhiConj.zpowToConj_one (x : G) : (PhiConj.zpowToConj (G := G) 1).toFun x = x := by
  show x ^ (1 : ℤ) = x
  simp

end Hyperops.Groups

#print axioms Hyperops.Groups.tri_self_distrib
#print axioms Hyperops.Groups.tri_idem
#print axioms Hyperops.Groups.tri_bijective
#print axioms Hyperops.Groups.tri_hom
#print axioms Hyperops.Groups.zpow_tri_hom
#print axioms Hyperops.Groups.PhiConj.quandle
#print axioms Hyperops.Groups.PhiConj.toConj
#print axioms Hyperops.Groups.PhiConj.zpowToConj
