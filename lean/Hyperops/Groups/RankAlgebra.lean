/-
# Rank algebra: which ranks distribute over which

Informal source: `D:\claudes_corner\notes\opgroups2\rank_algebra.md` (§1, §3).

Generic part (any bijection `L : X ≃ ℝ`, no regularity):
* `tadd L a b = L⁻¹(L a + L b)` (strip 1 shape) and `tsmul L a s = L⁻¹(s · L a)` (strip 2 shape)
  satisfy the four vector-space identities (`tsmul_tadd`, `tsmul_add`, `tsmul_mul`, `tsmul_one`):
  rank `2+q` acts on rank `1+q` exactly as scalars act on a real line.
* `zero_eq_of_right_distrib`: if `tsmul Ψ` right-distributes over `tadd Φ`, the two generators
  have the same zero.  This is the algebraic core of "right distributivity forces `q = q'`".
* `subsingleton_of_tadd_distrib`: one transported addition never distributes over another
  (on a type with two distinct points).
* `eckmann_hilton_tadd`: two transported additions satisfying the interchange law are equal
  (Mathlib's Eckmann–Hilton argument).

Construction-A part (`Φ q x = (1-q) x + q log x`):
* `Φ_zero_unique`: `Φ_q` and `Φ_q'` share a zero on `(0,∞)` only if `q = q'` (any real `q,q'`).
* `M_right_distrib_A`: `M_q(A_q(a,b),s) = A_q(M_q(a,s),M_q(b,s))`.
* `M_right_distrib_A_iff`: for `q,q' ∈ (0,1)`, `M_{q'}` right-distributes over `A_q` iff `q = q'`.
* `M_left_distrib_add`: `M_q(a, s+t) = A_q(M_q(a,s), M_q(a,t))`.
* `A_not_distrib_add`: for `q ∈ (0,1)`, `A_q` does not distribute over `+`.
-/
import Mathlib
import Hyperops.ConstructionA

namespace Hyperops.Groups.RankAlgebra

open Hyperops

/-! ### Generic transported structure -/

section Generic

variable {X : Type*}

/-- Transported addition `L⁻¹(L a + L b)`. -/
def tadd (L : X ≃ ℝ) (a b : X) : X := L.symm (L a + L b)

/-- Transported scalar action `L⁻¹(s · L a)`; the scalar `s` is a real number. -/
def tsmul (L : X ≃ ℝ) (a : X) (s : ℝ) : X := L.symm (s * L a)

@[simp] theorem apply_tadd (L : X ≃ ℝ) (a b : X) : L (tadd L a b) = L a + L b := by
  simp [tadd]

@[simp] theorem apply_tsmul (L : X ≃ ℝ) (a : X) (s : ℝ) : L (tsmul L a s) = s * L a := by
  simp [tsmul]

/-- Right distributivity of rank `2+q` over rank `1+q` (`(ab)^s = a^s b^s` at `q = 1`). -/
theorem tsmul_tadd (L : X ≃ ℝ) (a b : X) (s : ℝ) :
    tsmul L (tadd L a b) s = tadd L (tsmul L a s) (tsmul L b s) := by
  apply L.injective; simp; ring

/-- Mixed left distributivity: rank `2+q` sends rank `1` (in the scalar slot) to rank `1+q`
(`a^(s+t) = a^s a^t` at `q = 1`). -/
theorem tsmul_add (L : X ≃ ℝ) (a : X) (s t : ℝ) :
    tsmul L a (s + t) = tadd L (tsmul L a s) (tsmul L a t) := by
  apply L.injective; simp; ring

/-- `(a^s)^t = a^(st)` at `q = 1`. -/
theorem tsmul_mul (L : X ≃ ℝ) (a : X) (s t : ℝ) :
    tsmul L (tsmul L a s) t = tsmul L a (t * s) := by
  apply L.injective; simp; ring

theorem tsmul_one (L : X ≃ ℝ) (a : X) : tsmul L a 1 = a := by
  apply L.injective; simp

/-- **Right distributivity across generators forces a common zero.**  If the scalar action of
`Ψ` right-distributes over the addition of `Φ`, then `Φ⁻¹ 0 = Ψ⁻¹ 0`. -/
theorem zero_eq_of_right_distrib (Φ Ψ : X ≃ ℝ)
    (h : ∀ a b : X, ∀ s : ℝ, tsmul Ψ (tadd Φ a b) s = tadd Φ (tsmul Ψ a s) (tsmul Ψ b s)) :
    Φ.symm 0 = Ψ.symm 0 := by
  set z := Ψ.symm 0 with hz
  have h0 : ∀ a : X, tsmul Ψ a 0 = z := fun a => by simp [tsmul, hz]
  have key := h z z 0
  rw [h0, h0] at key
  have : Φ z = Φ z + Φ z := by
    have := congrArg Φ key
    simpa [tadd] using this
  have hΦz : Φ z = 0 := by linarith
  rw [← hΦz, Equiv.symm_apply_apply]

/-- **No transported addition distributes over another** unless the carrier is trivial. -/
theorem subsingleton_of_tadd_distrib (Φ Ψ : X ≃ ℝ)
    (h : ∀ a b c : X, tadd Ψ a (tadd Φ b c) = tadd Φ (tadd Ψ a b) (tadd Ψ a c)) :
    Subsingleton X := by
  set e := Φ.symm 0
  have hee : tadd Φ e e = e := by apply Φ.injective; simp [e]
  -- `a ⊗ e` is `Φ`-idempotent, hence equals `e`
  have hidem : ∀ a, tadd Ψ a e = e := by
    intro a
    have key := h a e e
    rw [hee] at key
    have h2 : Φ (tadd Ψ a e) = Φ (tadd Ψ a e) + Φ (tadd Ψ a e) := by
      have := congrArg Φ key; simpa [tadd] using this
    have h3 : Φ (tadd Ψ a e) = 0 := by linarith
    apply Φ.injective; rw [h3]; simp [e]
  have hall : ∀ a, Ψ a = 0 := by
    intro a
    have := congrArg Ψ (hidem a)
    simp only [apply_tadd] at this
    linarith
  refine ⟨fun a b => Ψ.injective ?_⟩
  rw [hall a, hall b]

/-- **Eckmann–Hilton across ranks.**  Two transported additions satisfying the interchange law
`(a ⊕' b) ⊕ (c ⊕' d) = (a ⊕ c) ⊕' (b ⊕ d)` are the same law with the same identity. -/
theorem eckmann_hilton_tadd (Φ Ψ : X ≃ ℝ)
    (h : ∀ a b c d : X,
      tadd Φ (tadd Ψ a b) (tadd Ψ c d) = tadd Ψ (tadd Φ a c) (tadd Φ b d)) :
    Φ.symm 0 = Ψ.symm 0 ∧ tadd Φ = tadd Ψ := by
  have u : ∀ L : X ≃ ℝ, EckmannHilton.IsUnital (tadd L) (L.symm 0) := fun L =>
    { left_id := fun a => by apply L.injective; simp
      right_id := fun a => by apply L.injective; simp }
  exact ⟨EckmannHilton.one (u Φ) (u Ψ) h, EckmannHilton.mul (u Φ) (u Ψ) h⟩

end Generic

/-! ### Construction A -/

/-- `Φ_q` and `Φ_{q'}` have a common zero on `(0,∞)` only when `q = q'` (no range condition). -/
theorem Φ_zero_unique {q q' x : ℝ} (hx : 0 < x) (h1 : Φ q x = 0) (h2 : Φ q' x = 0) :
    q = q' := by
  simp only [Φ] at h1 h2
  have : (q' - q) * x = 0 := by linear_combination q' * h1 - q * h2
  rcases mul_eq_zero.mp this with h | h
  · linarith
  · linarith

theorem M_zero {q a : ℝ} : M q a 0 = e q := by
  simp [M, e]

/-- Right distributivity of `M_q` over `A_q` (scalars arbitrary real). -/
theorem M_right_distrib_A {q a b : ℝ} (s : ℝ) (hq : 0 < q) (hq1 : q < 1)
    (ha : 0 < a) (hb : 0 < b) :
    M q (A q a b) s = A q (M q a s) (M q b s) := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (M_pos hq hq1 (A_pos hq hq1 ha hb)))
    (Set.mem_Ioi.mpr (A_pos hq hq1 (M_pos hq hq1 ha) (M_pos hq hq1 hb))) ?_
  rw [Φ_M hq hq1 (A_pos hq hq1 ha hb), Φ_A hq hq1 ha hb,
    Φ_A hq hq1 (M_pos hq hq1 ha) (M_pos hq hq1 hb), Φ_M hq hq1 ha, Φ_M hq hq1 hb]
  ring

/-- **Classification of right distributivity on the open strips.**  For `q, q' ∈ (0,1)`,
`M_{q'}` (rank `2+q'`) right-distributes over `A_q` (rank `1+q`) iff `q = q'`. -/
theorem M_right_distrib_A_iff {q q' : ℝ} (hq : 0 < q) (hq1 : q < 1) (hq' : 0 < q')
    (hq1' : q' < 1) :
    (∀ a b : ℝ, 0 < a → 0 < b → ∀ s : ℝ, M q' (A q a b) s = A q (M q' a s) (M q' b s)) ↔
      q = q' := by
  constructor
  · intro h
    have he := e_pos hq' hq1'
    have key := h (e q') (e q') he he 0
    simp only [M_zero] at key
    -- `e q'` is `A_q`-idempotent, so it is the zero of `Φ_q`
    have h2 := congrArg (Φ q) key
    rw [Φ_A hq hq1 he he] at h2
    have h3 : Φ q (e q') = 0 := by linarith
    exact Φ_zero_unique he h3 (Φ_e hq' hq1')
  · rintro rfl a b ha hb s
    exact M_right_distrib_A s hq hq1 ha hb

/-- Mixed left distributivity `M_q(a, s+t) = A_q(M_q(a,s), M_q(a,t))`. -/
theorem M_left_distrib_add {q a : ℝ} (s t : ℝ) (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    M q a (s + t) = A q (M q a s) (M q a t) := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (M_pos hq hq1 ha))
    (Set.mem_Ioi.mpr (A_pos hq hq1 (M_pos hq hq1 ha) (M_pos hq hq1 ha))) ?_
  rw [Φ_M hq hq1 ha, Φ_A hq hq1 (M_pos hq hq1 ha) (M_pos hq hq1 ha), Φ_M hq hq1 ha,
    Φ_M hq hq1 ha]
  ring

/-- `Φ_q(2z) − Φ_q(z) = (1-q) z + q log 2`. -/
theorem Φ_two_mul_sub {q z : ℝ} (hz : 0 < z) :
    Φ q (2 * z) - Φ q z = (1 - q) * z + q * Real.log 2 := by
  simp only [Φ]
  rw [Real.log_mul (by norm_num) hz.ne']
  ring

/-- **`A_q` does not distribute over `+`** for `q ∈ (0,1)`: already `A_q(1, 1+1) ≠ A_q(1,1) + A_q(1,1)`. -/
theorem A_not_distrib_add {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    ¬ ∀ a b c : ℝ, 0 < a → 0 < b → 0 < c → A q a (b + c) = A q a b + A q a c := by
  intro h
  have key := h 1 1 1 one_pos one_pos one_pos
  set y := A q 1 1 with hy
  have ypos : 0 < y := A_pos hq hq1 one_pos one_pos
  have e1 : Φ q y = Φ q 1 + Φ q 1 := Φ_A hq hq1 one_pos one_pos
  have e2 : Φ q (2 * y) = Φ q 1 + Φ q 2 := by
    rw [two_mul, ← key, show (1 : ℝ) + 1 = 2 by norm_num]
    exact Φ_A hq hq1 one_pos two_pos
  have d1 := Φ_two_mul_sub (q := q) ypos
  have d2 := Φ_two_mul_sub (q := q) (z := 1) one_pos
  rw [mul_one] at d2
  -- hence (1-q) y = (1-q) · 1, so y = 1, so Φ_q 1 = 0; but Φ_q 1 = 1 - q ≠ 0
  have hyy : (1 - q) * y = (1 - q) * 1 := by linarith
  have hy1 : y = 1 := by
    have : (1 - q) ≠ 0 := by linarith
    exact mul_left_cancel₀ this hyy
  rw [hy1] at e1
  have : Φ q 1 = 1 - q := by simp [Φ]
  linarith

end Hyperops.Groups.RankAlgebra
