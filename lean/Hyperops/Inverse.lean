/-
# Inverse structure at ranks `1+q` and `2+q`

Machine-checked core of `theorems/inverse_structure.md` (card `be34ac36`): the first
strip is a group, deformed subtraction inverts `A_q`, the second-strip scalar action
`M_q(M_q(a,s),t) = M_q(a,s·t)` and its first-slot cancellation, and the identity
profile at rank `1+q` (`S_q(a,a) = e_q`).

Formalized here: Theorem 1.1 (inverse `ι_q`), Theorem 1.2 (`ι_q b = M_q(b,-1)`),
Definition 1.3 (`S_q`), Theorem 2.1(1),(2),(4) (cancellation and the scalar action),
Theorem 2.4 (the user's pattern `a[-(1+q)]b = a[1+q](b[2+q](-1))`), Theorem 3.2(1)
(`S_q(a,a) = e_q`), and Corollary 2.2 / Remark 2.8 (`M_q(a,0) = e_q`, the constant map
`m_0` — the deformation of the classical `a^0 = 1` that makes the pattern collapse at
rank `2+q`).  Theorem 2.6(3) itself — bijectivity of `M_q(1,·)` for `q < 1` and its
collapse at `q = 1` — is **not** formalized.

Everything goes through `Φ_injOn` on `(0,∞)` and the explicit inverse `Φ_inv`, so all
statements are operation-level, not generator-level.  Not formalized: anything on the
third strip (`T_q` needs the Koenigs function, which is not in this development).
-/
import Hyperops.ConstructionA

namespace Hyperops

open Set

variable {q a b s t : ℝ}

/-! ### The explicit inverse of `Φ_q`, as a function -/

/-- `Φ_q⁻¹ s = W(α e^{s/q}) / α`, packaged as a definition (`ConstructionA.Φ_inv`
gives the defining property). -/
noncomputable def Φinv (q s : ℝ) : ℝ := lambertW (α q * Real.exp (s / q)) / α q

theorem Φ_Φinv (s : ℝ) (hq : 0 < q) (hq1 : q < 1) : Φ q (Φinv q s) = s := Φ_inv s hq hq1

theorem Φinv_pos (s : ℝ) (hq : 0 < q) (hq1 : q < 1) : 0 < Φinv q s := Φ_inv_pos s hq hq1

/-- A one-step recipe: two positive numbers with the same `Φ_q` are equal. -/
theorem eq_of_Φ_eq (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b)
    (h : Φ q a = Φ q b) : a = b :=
  Φ_injOn q hq.le hq1.le (mem_Ioi.mpr ha) (mem_Ioi.mpr hb) h

/-! ### `ι_q` — the group inverse on the first strip (Theorem 1.1) -/

/-- **Theorem 1.1.**  The `A_q`-inverse of `b`: `ι_q b = Φ_q⁻¹(-Φ_q b)`. -/
noncomputable def ι (q b : ℝ) : ℝ := Φinv q (-Φ q b)

theorem ι_pos (hq : 0 < q) (hq1 : q < 1) : 0 < ι q b := Φinv_pos _ hq hq1

theorem Φ_ι (hq : 0 < q) (hq1 : q < 1) : Φ q (ι q b) = -Φ q b := Φ_Φinv _ hq hq1

/-- **Theorem 1.1.**  `A_q (a, ι_q a) = e_q`: every element has an inverse. -/
theorem A_ι (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) : A q a (ι q a) = e q := by
  refine eq_of_Φ_eq hq hq1 (A_pos hq hq1 ha (ι_pos hq hq1)) (e_pos hq hq1) ?_
  rw [Φ_A hq hq1 ha (ι_pos hq hq1), Φ_ι hq hq1, Φ_e hq hq1, add_neg_cancel]

/-- **Theorem 1.2.**  `ι_q b = M_q(b, -1)`: the group inverse at rank `1+q` is the
`(-1)`-st scalar multiple at rank `2+q`.  This is the `n = 1` instance of the user's
pattern `a[-n]b = a[n](b[n+1](-1))`. -/
theorem ι_eq_M_neg_one (hq : 0 < q) (hq1 : q < 1) (hb : 0 < b) : ι q b = M q b (-1) := by
  refine eq_of_Φ_eq hq hq1 (ι_pos hq hq1) (M_pos hq hq1 hb) ?_
  rw [Φ_ι hq hq1, Φ_M hq hq1 hb, neg_one_mul]

/-! ### `S_q` — deformed subtraction (Definition 1.3) -/

/-- **Definition 1.3.**  `S_q(a,b) = Φ_q⁻¹(Φ_q a − Φ_q b)`, the rank-`-(1+q)` operation. -/
noncomputable def S (q a b : ℝ) : ℝ := Φinv q (Φ q a - Φ q b)

theorem S_pos (hq : 0 < q) (hq1 : q < 1) : 0 < S q a b := Φinv_pos _ hq hq1

theorem Φ_S (hq : 0 < q) (hq1 : q < 1) : Φ q (S q a b) = Φ q a - Φ q b := Φ_Φinv _ hq hq1

/-- **Theorem 2.4 (the user's pattern at `n = 1+q`).**
`a[-(1+q)]b = a[1+q](b[2+q](-1))`, i.e. `S_q(a,b) = A_q(a, M_q(b,-1))`. -/
theorem S_eq_A_M_neg_one (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    S q a b = A q a (M q b (-1)) := by
  refine eq_of_Φ_eq hq hq1 (S_pos hq hq1) (A_pos hq hq1 ha (M_pos hq hq1 hb)) ?_
  rw [Φ_S hq hq1, Φ_A hq hq1 ha (M_pos hq hq1 hb), Φ_M hq hq1 hb, neg_one_mul]
  ring

/-- **Theorem 2.1(1).**  `S_q(A_q(a,b), b) = a`. -/
theorem S_A_cancel (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    S q (A q a b) b = a := by
  refine eq_of_Φ_eq hq hq1 (S_pos hq hq1) ha ?_
  rw [Φ_S hq hq1, Φ_A hq hq1 ha hb, add_sub_cancel_right]

/-- **Theorem 2.1(1).**  `A_q(S_q(a,b), b) = a`. -/
theorem A_S_cancel (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    A q (S q a b) b = a := by
  refine eq_of_Φ_eq hq hq1 (A_pos hq hq1 (S_pos hq hq1) hb) ha ?_
  rw [Φ_A hq hq1 (S_pos hq hq1) hb, Φ_S hq hq1, sub_add_cancel]

/-- **Theorem 3.2(1).**  The identity profile at rank `1+q`: `2[-(1+q)]2 = e_q`, and more
generally `S_q(a,a) = e_q` for every base `a`. -/
theorem S_self_eq_e (hq : 0 < q) (hq1 : q < 1) : S q a a = e q := by
  refine eq_of_Φ_eq hq hq1 (S_pos hq hq1) (e_pos hq hq1) ?_
  rw [Φ_S hq hq1, Φ_e hq hq1, sub_self]

/-! ### The scalar action on the second strip (Theorem 2.1(2),(4)) -/

/-- **Theorem 2.1(4).**  The scalar action: `M_q(M_q(a,s),t) = M_q(a, s·t)`.  This is the
rank-`(2+q)` exponent law `(a^s)^t = a^{st}`; Theorem 4.5 of the note shows it has no
analogue at rank `3+q`. -/
theorem M_scalar_action (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    M q (M q a s) t = M q a (s * t) := by
  refine eq_of_Φ_eq hq hq1 (M_pos hq hq1 (M_pos hq hq1 ha)) (M_pos hq hq1 ha) ?_
  rw [Φ_M hq hq1 (M_pos hq hq1 ha), Φ_M hq hq1 ha, Φ_M hq hq1 ha]
  ring

/-- **Theorem 2.1(2).**  First-slot cancellation ("root = fractional scalar"):
`M_q(M_q(a,b), b⁻¹) = a` for `b ≠ 0`. -/
theorem M_M_inv_cancel (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : b ≠ 0) :
    M q (M q a b) b⁻¹ = a := by
  rw [M_scalar_action hq hq1 ha, mul_inv_cancel₀ hb, M_one hq hq1 ha]

/-- **Corollary 2.2 / Remark 2.8.**  `M_q(a,0) = e_q` for every base `a`: the scalar `0`
is the non-invertible element of the acting monoid `(ℝ,·)`, so `m_0` is the constant map.
At `q = 1` this is the classical `a^0 = 1`, which is exactly why the pattern
`a[-n]b = a[n](b[n+1](-1))` collapses at rank `2+q`.  (This is *not* Theorem 2.6(3), which
is about the bijectivity of `M_q(1,·)`.) -/
theorem M_zero (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) : M q a 0 = e q := by
  refine eq_of_Φ_eq hq hq1 (M_pos hq hq1 ha) (e_pos hq hq1) ?_
  rw [Φ_M hq hq1 ha, Φ_e hq hq1, zero_mul]

end Hyperops
