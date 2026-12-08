/-
# The abelian obstruction for generator-conjugated laws

Informal source: `claudes_corner/notes/operator_theory_groups.md` §3 ("any law obtained by
conjugating `+` with a map is abelian") and `claudes_corner/notes/opgroups/algebraic_track.md` §4.

For a bijection `L : X ≃ G` onto an additive structure, the *transported law*
`transport L a b = L⁻¹ (L a + L b)` is commutative as soon as `+` is, and associative as soon
as `+` is.  Construction A is the case `X = (0,∞)`, `G = ℝ`, `L = Φ_q`.  Consequently a
multiplication that is non-commutative can never be written as a transported `+`
(`not_forall_eq_transport`); the symmetric group `S₃` is a concrete instance
(`perm_fin3_not_transport`).

No hypothesis beyond the stated typeclasses is used: `L` is an arbitrary bijection
(no continuity, no measurability).
-/
import Mathlib

namespace Hyperops.Groups

/-- The law obtained by transporting `+` along a bijection `L : X ≃ G`:
`transport L a b = L⁻¹ (L a + L b)`. -/
def transport {X G : Type*} [Add G] (L : X ≃ G) (a b : X) : X :=
  L.symm (L a + L b)

/-- `L` turns the transported law back into `+`. -/
@[simp] theorem apply_transport {X G : Type*} [Add G] (L : X ≃ G) (a b : X) :
    L (transport L a b) = L a + L b := by
  simp [transport]

/-- The transported law is Mathlib's transferred addition `Equiv.add`. -/
theorem transport_eq_equiv_add {X G : Type*} [Add G] (L : X ≃ G) (a b : X) :
    transport L a b = (@HAdd.hAdd X X X (@instHAdd X L.add) a b) := rfl

/-- Commutativity is inherited from `+`. -/
theorem transport_comm {X G : Type*} [AddCommMagma G] (L : X ≃ G) (a b : X) :
    transport L a b = transport L b a := by
  simp only [transport, add_comm]

/-- Associativity is inherited from `+`. -/
theorem transport_assoc {X G : Type*} [AddSemigroup G] (L : X ≃ G) (a b c : X) :
    transport L (transport L a b) c = transport L a (transport L b c) := by
  simp only [transport, Equiv.apply_symm_apply, add_assoc]

/-- The neutral element of the transported law is `L⁻¹ 0` (for Construction A: `e_q`). -/
theorem transport_zero_left {X G : Type*} [AddZeroClass G] (L : X ≃ G) (a : X) :
    transport L (L.symm 0) a = a := by
  simp [transport]

/-- **Abelian obstruction.** If a multiplication on `X` agrees with a law transported from
a commutative `+`, the multiplication is commutative. -/
theorem mul_comm_of_eq_transport {X G : Type*} [Mul X] [AddCommMagma G] (L : X ≃ G)
    (h : ∀ a b : X, a * b = transport L a b) (a b : X) : a * b = b * a := by
  rw [h, h, transport_comm]

/-- **Abelian obstruction, contrapositive.** A non-commutative multiplication is not a
transported commutative `+`, for any bijection `L` whatsoever. -/
theorem not_forall_eq_transport {X G : Type*} [Mul X] [AddCommMagma G]
    (hX : ∃ a b : X, a * b ≠ b * a) (L : X ≃ G) :
    ¬ ∀ a b : X, a * b = transport L a b := by
  intro h
  obtain ⟨a, b, hab⟩ := hX
  exact hab (mul_comm_of_eq_transport L h a b)

/-- A family version: no member of any family of bijections `L t` produces a
non-commutative product (the interpolation parameter cannot help). -/
theorem not_exists_param_eq_transport {X G T : Type*} [Mul X] [AddCommMagma G]
    (hX : ∃ a b : X, a * b ≠ b * a) (L : T → X ≃ G) :
    ¬ ∃ t : T, ∀ a b : X, a * b = transport (L t) a b := by
  rintro ⟨t, ht⟩
  exact not_forall_eq_transport hX (L t) ht

/-- Concrete instance: the product of `S₃` is not a transported `+` from any additive
commutative magma. -/
theorem perm_fin3_not_transport {G : Type*} [AddCommMagma G] (L : Equiv.Perm (Fin 3) ≃ G) :
    ¬ ∀ a b : Equiv.Perm (Fin 3), a * b = transport L a b :=
  not_forall_eq_transport ⟨Equiv.swap 0 1, Equiv.swap 1 2, by decide⟩ L

end Hyperops.Groups

#print axioms Hyperops.Groups.transport_comm
#print axioms Hyperops.Groups.transport_assoc
#print axioms Hyperops.Groups.transport_zero_left
#print axioms Hyperops.Groups.not_forall_eq_transport
#print axioms Hyperops.Groups.not_exists_param_eq_transport
#print axioms Hyperops.Groups.perm_fin3_not_transport
