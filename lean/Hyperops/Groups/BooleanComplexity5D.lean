/-
# 5D Boolean Circuits, De Morgan Gauge Involution, Universal Threshold-Gate Computer,
# Bonami–Beckner Möbius Rank Flow, Universal Self-Dual Curvature `-2/3`, & Eisenstein DFT Revival

Machine-checked formalization (100% `sorry`-free, standard axioms only) of:
1. Exact `s = -1` Boolean gates (`OR`, `XOR`, `ADD`, `AND`, `IMP`, `NAND`, `NOR`, `XNOR`),
   exact De Morgan gauge-exchange involution `1 - A_{-1,q}^{zero}(1 - u, 1 - v) = A_{-1,-q}^{BC}(u, v)`
   (binary and `n`-ary over any `CommRing R`), and the `[NULL]` non-closure obstruction inside
   the zero-centered family.
   Source: `theorems/boolean_circuits_5d.md` (Part I, Thm. I.1).
2. Exact `n`-ary Schaefer fold polynomial `schaeferPoly w`, binomial identity
   `1 + X * schaeferPoly w = (1 + X)^w`, universal shifted geometric sum
   `(schaeferPoly w).comp (X - 1) = ∑ j ∈ range w, X^j` over any `CommRing R`,
   characteristic-2 `𝔽₂[ε]/(ε^n)` multi-threshold computer, and real `iteratedDeriv`
   threshold-gate / `Majority_{2k+1}` identity at `q = -1`.
   Sources: `theorems/iterated_combinatorics_boolean_5d.md` (Part II, Thm. II.1),
   `theorems/heterogeneous_domains_5d.md` (Part II, Thm. II.2).
3. Exact Bonami–Beckner noise Möbius rank flow `mobiusRank ρ q = 2 ρ q / (2 + q (1 - ρ))`:
   semigroup law, Cayley linearization `cayleyXi (mobiusRank ρ q) = ρ * cayleyXi q`,
   exact fixed points (`0` and `-2`), `OR` decay `-2ρ/(1+ρ)`, bit-flip involution `-q/(1+q)`,
   exact multiplicative factor/product closure, and the autonomous logistic heat-flow ODE
   `d/dτ mobiusRank(e^{-τ}, q) = -q̃ (q̃ + 2) / 2`.
   Source: `theorems/iterated_combinatorics_boolean_5d.md` (Part II, Thm. II.3).
4. Universal self-dual 5D curvature invariant `-2/3`: exact value, first derivative `-1 / log 3`,
   second derivative `-2 / (3 * (log 3)^2)`, universal ratio `R''(3/2) / (R'(3/2))^2 = -2/3`,
   and the general theorem that EVERY twice-differentiable self-dual reliability curve
   `p(1 - t) + p(t) = 1` with `p'(1/2) ≠ 0` obeys `r_C''(1/2) / (r_C'(1/2))^2 = -2/3`!
   Source: `theorems/iterated_combinatorics_boolean_5d.md` (Part I, Thm. I.1).
5. Exact `n = 2, 3` `det ↝ perm` algebraic deformations (`D2_q`, `P2_q`, `D3_q`, `P3_q`),
   universal `n = 2` determinantal complexity `dc = 2`, exact `n = 3` Eisenstein DFT revival
   `det(Ω₃ ∘ X) = ω² D₃^{(q₊)}(X)` and conjugate `det(Ω₃^{(2)} ∘ X) = ω D₃^{(q₋)}(X)`,
   and the exact Hadamard-revival necessity `(2q - 1)^3 = -1` (including Pólya's `3 × 3`
   permanent obstruction at `q = 1`).
   Source: `theorems/det_perm_deformation_5d.md` (Part I, Thm. I.2).
-/
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Analysis.Calculus.IteratedDeriv.Lemmas
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.ExpDeriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic

namespace Hyperops.Groups.BooleanComplexity5D

open Real Polynomial Matrix Filter Topology

/-! ## Part 1: Exact `s = -1` Boolean Gates & De Morgan Gauge-Exchange Involution
    (`boolean_circuits_5d.md` Thm. I.1) -/

section BooleanGates

variable {R : Type*} [CommRing R]

/-- Zero-centered `s = -1` Strip-1 binary operation `u ⊕_q v = u + v + q u v`. -/
def A_neg1_zero (q u v : R) : R :=
  u + v + q * u * v

/-- Box–Cox (unit-anchored) `s = -1` Strip-1 binary operation
    `A_{-1, p}^{BC}(u, v) = (1 - p)(u + v - 1) + p u v`. -/
def A_neg1_BC (p u v : R) : R :=
  (1 - p) * (u + v - 1) + p * u * v

/-- Multiplicative homomorphism identity for `A_neg1_zero`. -/
theorem one_add_mul_A_neg1_zero (q u v : R) :
    1 + q * A_neg1_zero q u v = (1 + q * u) * (1 + q * v) := by
  unfold A_neg1_zero
  ring

/-- Multiplicative homomorphism identity for `A_neg1_BC`. -/
theorem bc_hom_A_neg1_BC (p u v : R) :
    (1 - p) + p * A_neg1_BC p u v = ((1 - p) + p * u) * ((1 - p) + p * v) := by
  unfold A_neg1_BC
  ring

theorem A_neg1_zero_comm (q u v : R) : A_neg1_zero q u v = A_neg1_zero q v u := by
  unfold A_neg1_zero; ring

theorem A_neg1_zero_assoc (q u v w : R) :
    A_neg1_zero q (A_neg1_zero q u v) w = A_neg1_zero q u (A_neg1_zero q v w) := by
  unfold A_neg1_zero; ring

theorem A_neg1_zero_zero_right (q u : R) : A_neg1_zero q u 0 = u := by
  unfold A_neg1_zero; ring

theorem A_neg1_zero_zero_left (q v : R) : A_neg1_zero q 0 v = v := by
  unfold A_neg1_zero; ring

theorem A_neg1_BC_comm (p u v : R) : A_neg1_BC p u v = A_neg1_BC p v u := by
  unfold A_neg1_BC; ring

theorem A_neg1_BC_assoc (p u v w : R) :
    A_neg1_BC p (A_neg1_BC p u v) w = A_neg1_BC p u (A_neg1_BC p v w) := by
  unfold A_neg1_BC; ring

theorem A_neg1_BC_one_right (p u : R) : A_neg1_BC p u 1 = u := by
  unfold A_neg1_BC; ring

theorem A_neg1_BC_one_left (p v : R) : A_neg1_BC p 1 v = v := by
  unfold A_neg1_BC; ring

/-- Exact Boolean `OR` gate at `q = -1`: `u ⊕_{-1} v = u ∨ v` on `{0, 1}`. -/
theorem A_neg1_zero_neg_one_bool (a b : Bool) :
    A_neg1_zero (-1 : R) (a.toNat : R) (b.toNat : R) = ((a || b).toNat : R) := by
  cases a <;> cases b <;> simp [A_neg1_zero]

/-- Exact Boolean `XOR` gate at `q = -2`: `u ⊕_{-2} v = u ⊕ v` on `{0, 1}`. -/
theorem A_neg1_zero_neg_two_bool (a b : Bool) :
    A_neg1_zero (-2 : R) (a.toNat : R) (b.toNat : R) = ((xor a b).toNat : R) := by
  cases a <;> cases b <;> simp [A_neg1_zero]
  ring

/-- Exact group homomorphism `(u ↦ 1 - 2u)` at `q = -2` (`XOR ↦ ×` on `{±1}`). -/
theorem A_neg1_zero_neg_two_parity_hom (u v : R) :
    1 - 2 * A_neg1_zero (-2 : R) u v = (1 - 2 * u) * (1 - 2 * v) := by
  unfold A_neg1_zero; ring

/-- Exact addition at `q = 0`. -/
theorem A_neg1_zero_at_zero (u v : R) : A_neg1_zero (0 : R) u v = u + v := by
  unfold A_neg1_zero; ring

/-- Exact Boolean `AND` gate via multiplication (`A_{-1, 1}^{BC}`). -/
theorem A_neg1_BC_at_one (u v : R) : A_neg1_BC (1 : R) u v = u * v := by
  unfold A_neg1_BC; ring

theorem mul_bool_eq_and (a b : Bool) :
    (a.toNat : R) * (b.toNat : R) = ((a && b).toNat : R) := by
  cases a <;> cases b <;> simp

/-- Exact Boolean implication `u → v = (¬u) ⊕_{-1} v = 1 - u + u v`. -/
theorem A_neg1_zero_imp_bool (a b : Bool) :
    A_neg1_zero (-1 : R) (1 - (a.toNat : R)) (b.toNat : R) = (((!a) || b).toNat : R) := by
  cases a <;> cases b <;> simp [A_neg1_zero]

theorem A_neg1_zero_imp_formula (u v : R) :
    A_neg1_zero (-1 : R) (1 - u) v = 1 - u + u * v := by
  unfold A_neg1_zero; ring

/-- Exact Boolean `NAND`, `NOR`, `XNOR` realizations. -/
theorem A_neg1_zero_nand_bool (a b : Bool) :
    A_neg1_zero (-1 : R) (1 - (a.toNat : R)) (1 - (b.toNat : R)) = ((!(a && b)).toNat : R) := by
  cases a <;> cases b <;> simp [A_neg1_zero]

theorem A_neg1_zero_nor_bool (a b : Bool) :
    1 - A_neg1_zero (-1 : R) (a.toNat : R) (b.toNat : R) = ((!(a || b)).toNat : R) := by
  cases a <;> cases b <;> simp [A_neg1_zero]

theorem A_neg1_BC_at_two_xnor_bool (a b : Bool) :
    A_neg1_BC (2 : R) (a.toNat : R) (b.toNat : R) = ((!(xor a b)).toNat : R) := by
  cases a <;> cases b <;> simp [A_neg1_BC]
  ring

/-- Exact Łukasiewicz pre-t-norm at `p = 0`: `A_{-1, 0}^{BC}(u, v) = u + v - 1`. -/
theorem A_neg1_BC_at_zero (u v : R) : A_neg1_BC (0 : R) u v = u + v - 1 := by
  unfold A_neg1_BC; ring

/-- **Theorem I.1(2) (De Morgan Gauge-Exchange Involution — binary):**
    Over ANY commutative ring `R`, De Morgan conjugation exchanges `A_{-1, q}^{zero}`
    and `A_{-1, -q}^{BC}` identically. -/
theorem deMorgan_A_neg1_zero (q u v : R) :
    1 - A_neg1_zero q (1 - u) (1 - v) = A_neg1_BC (-q) u v := by
  unfold A_neg1_zero A_neg1_BC
  ring

/-- Reverse direction of the exact De Morgan gauge-exchange involution. -/
theorem deMorgan_A_neg1_BC (p u v : R) :
    1 - A_neg1_BC p (1 - u) (1 - v) = A_neg1_zero (-p) u v := by
  unfold A_neg1_zero A_neg1_BC
  ring

/-- **`[NULL]` Non-Closure Obstruction inside `A_{-1, q'}^{zero}`:**
    Over any nontrivial commutative ring `R`, no pair `(q, q')` satisfies
    `1 - A_{-1, q}^{zero}(1 - u, 1 - v) = A_{-1, q'}^{zero}(u, v)` identically. -/
theorem not_exists_deMorgan_closure [Nontrivial R] (q : R) :
    ¬ ∃ q' : R, ∀ u v : R, 1 - A_neg1_zero q (1 - u) (1 - v) = A_neg1_zero q' u v := by
  rintro ⟨q', h⟩
  have h10 := h 1 0
  unfold A_neg1_zero at h10
  exact zero_ne_one (by linear_combination h10)

/-- `n`-ary fold of the zero-centered `s = -1` operation `A_neg1_zero q` (neutral element `0`). -/
def fold_A_neg1_zero (q : R) : List R → R
  | [] => 0
  | x :: xs => A_neg1_zero q x (fold_A_neg1_zero q xs)

/-- `n`-ary fold of the Box–Cox `s = -1` operation `A_neg1_BC p` (neutral element `1`). -/
def fold_A_neg1_BC (p : R) : List R → R
  | [] => 1
  | x :: xs => A_neg1_BC p x (fold_A_neg1_BC p xs)

/-- Exact multiplicative homomorphism for the `n`-ary zero-centered fold. -/
theorem one_add_mul_fold_A_neg1_zero (q : R) (xs : List R) :
    1 + q * fold_A_neg1_zero q xs = (xs.map (fun x => 1 + q * x)).prod := by
  induction xs with
  | nil => simp [fold_A_neg1_zero]
  | cons x xs ih =>
    simp only [fold_A_neg1_zero, List.map_cons, List.prod_cons]
    rw [one_add_mul_A_neg1_zero, ih]

/-- Exact multiplicative homomorphism for the `n`-ary Box–Cox fold. -/
theorem bc_hom_fold_A_neg1_BC (p : R) (xs : List R) :
    (1 - p) + p * fold_A_neg1_BC p xs = (xs.map (fun x => (1 - p) + p * x)).prod := by
  induction xs with
  | nil => simp [fold_A_neg1_BC]
  | cons x xs ih =>
    simp only [fold_A_neg1_BC, List.map_cons, List.prod_cons]
    rw [bc_hom_A_neg1_BC, ih]

/-- **Theorem I.1(2) (`n`-ary De Morgan Gauge-Exchange Involution):**
    Over ANY commutative ring `R` and ANY arity `n`, De Morgan conjugation of the `n`-ary
    zero-centered fold equals the `n`-ary Box–Cox fold with negated rank `-q`. -/
theorem deMorgan_fold_A_neg1_zero (q : R) (xs : List R) :
    1 - fold_A_neg1_zero q (xs.map (fun x => 1 - x)) = fold_A_neg1_BC (-q) xs := by
  induction xs with
  | nil => simp [fold_A_neg1_zero, fold_A_neg1_BC]
  | cons x xs ih =>
    simp only [List.map_cons, fold_A_neg1_zero, fold_A_neg1_BC]
    have hsub : fold_A_neg1_zero q (xs.map (fun y => 1 - y)) = 1 - fold_A_neg1_BC (-q) xs := by
      linear_combination -ih
    rw [hsub, deMorgan_A_neg1_zero]

end BooleanGates

/-! ## Part 2: Exact `n`-ary Schaefer Fold, Universal Threshold-Gate Identity &
    Characteristic-2 `𝔽₂[ε]/(ε^n)` Multi-Threshold Computer
    (`iterated_combinatorics_boolean_5d.md` Thm. II.1 & `heterogeneous_domains_5d.md` Thm. II.2) -/

section SchaeferThreshold

variable {R : Type*} [CommRing R]

/-- The Schaefer Hamming-weight polynomial `F_{w}(q) = ∑_{k=0}^{w-1} C(w, k+1) q^k`
    over ANY commutative ring `R` (requiring zero division by `q`). -/
noncomputable def schaeferPoly (w : ℕ) : Polynomial R :=
  ∑ k ∈ Finset.range w, Polynomial.C (Nat.choose w (k + 1) : R) * Polynomial.X ^ k

@[simp]
theorem schaeferPoly_zero : schaeferPoly (R := R) 0 = 0 := by
  simp [schaeferPoly]

/-- Exact binomial identity `1 + X * schaeferPoly w = (1 + X) ^ w` over ANY `CommRing R`. -/
theorem one_add_X_mul_schaeferPoly (w : ℕ) :
    (1 : Polynomial R) + Polynomial.X * schaeferPoly (R := R) w = (1 + Polynomial.X) ^ w := by
  rw [add_comm (1 : Polynomial R) Polynomial.X, add_pow, Finset.sum_range_succ']
  simp only [pow_zero, one_pow, mul_one, Nat.choose_zero_right, Nat.cast_one,
    add_comm _ (1 : Polynomial R)]
  congr 1
  unfold schaeferPoly
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  rw [Polynomial.C_eq_natCast]
  ring

/-- Pascal recurrence for `schaeferPoly`: `schaeferPoly (w + 1) = 1 + (1 + X) * schaeferPoly w`. -/
theorem schaeferPoly_succ (w : ℕ) :
    schaeferPoly (R := R) (w + 1) = 1 + (1 + Polynomial.X) * schaeferPoly (R := R) w := by
  have hmul :
      Polynomial.X * schaeferPoly (R := R) (w + 1) =
        Polynomial.X * (1 + (1 + Polynomial.X) * schaeferPoly (R := R) w) := by
    have h1 := one_add_X_mul_schaeferPoly (R := R) (w + 1)
    have h2 := one_add_X_mul_schaeferPoly (R := R) w
    have h3 : (1 + Polynomial.X : Polynomial R) ^ (w + 1) =
        (1 + Polynomial.X) * (1 + Polynomial.X) ^ w := by
      rw [pow_succ']
    calc
      Polynomial.X * schaeferPoly (R := R) (w + 1)
          = (1 + Polynomial.X) ^ (w + 1) - 1 := by linear_combination h1
      _ = (1 + Polynomial.X) *
            ((1 : Polynomial R) + Polynomial.X * schaeferPoly (R := R) w) - 1 := by
            rw [h3, ← h2]
      _ = Polynomial.X * (1 + (1 + Polynomial.X) * schaeferPoly (R := R) w) := by ring
  ext n
  have hcoeff := congrArg (fun p : Polynomial R => p.coeff (n + 1)) hmul
  simpa [Polynomial.coeff_X_mul] using hcoeff

/-- Exact Hamming-weight collapse: the `n`-ary `s = -1` fold on ANY Boolean list `xs`
    equals `schaeferPoly (xs.count true)` evaluated at `q`, over ANY `CommRing R`. -/
theorem fold_A_neg1_zero_bool_eq_schaeferPoly (q : R) (xs : List Bool) :
    fold_A_neg1_zero q (xs.map (fun b => (b.toNat : R))) =
      (schaeferPoly (R := R) (xs.count true)).eval q := by
  induction xs with
  | nil => simp [fold_A_neg1_zero]
  | cons b xs ih =>
    cases b with
    | false =>
      simp [fold_A_neg1_zero, A_neg1_zero_zero_left, ih]
    | true =>
      simp only [List.map_cons, Bool.toNat_true, Nat.cast_one, fold_A_neg1_zero,
        List.count_cons_self, schaeferPoly_succ, Polynomial.eval_add, Polynomial.eval_one,
        Polynomial.eval_mul, Polynomial.eval_X, ih, A_neg1_zero]
      ring

/-- **Flagship Threshold-Gate Taylor Theorem (`iterated_combinatorics_boolean_5d.md` Thm. II.1 &
    `heterogeneous_domains_5d.md` Thm. II.2):**
    Over ANY commutative ring `R`, shifting `schaeferPoly w` by `X - 1` produces the
    exact finite geometric sum `∑ j ∈ range w, X ^ j`! -/
theorem schaeferPoly_comp_X_sub_one (w : ℕ) :
    (schaeferPoly (R := R) w).comp (Polynomial.X - 1) = ∑ j ∈ Finset.range w, Polynomial.X ^ j := by
  induction w with
  | zero => simp
  | succ w ih =>
    rw [schaeferPoly_succ, Polynomial.add_comp, Polynomial.one_comp, Polynomial.mul_comp,
      Polynomial.add_comp, Polynomial.one_comp, Polynomial.X_comp, ih]
    have hsimp : (1 + (Polynomial.X - 1) : Polynomial R) = Polynomial.X := by ring
    rw [hsimp, Finset.mul_sum, Finset.sum_range_succ']
    simp only [pow_zero, add_comm _ (1 : Polynomial R)]
    congr 1
    refine Finset.sum_congr rfl fun j _ => ?_
    ring

/-- **Universal Threshold-Gate Coefficient Identity (valid in ALL characteristics, including `ℤ`,
    `ℚ`, `ℝ`, and `ZMod 2`):** the `m`-th Taylor coefficient of `schaeferPoly w` around `-1`
    is identically the `(m + 1)`-threshold indicator `1[m < w] = 1[w ≥ m + 1]`. -/
theorem schaeferPoly_taylor_coeff (w m : ℕ) :
    ((schaeferPoly (R := R) w).comp (Polynomial.X - 1)).coeff m = if m < w then 1 else 0 := by
  rw [schaeferPoly_comp_X_sub_one, Polynomial.finsetSum_coeff]
  simp only [Polynomial.coeff_X_pow]
  by_cases hm : m < w
  · simp only [hm, ↓reduceIte]
    rw [Finset.sum_eq_single m]
    · simp
    · intro b _ hbm
      simp [Ne.symm hbm]
    · intro hnot
      exact absurd (Finset.mem_range.mpr hm) hnot
  · simp only [hm, ↓reduceIte]
    refine Finset.sum_eq_zero fun b hb => ?_
    have hne : m ≠ b := by
      intro heq
      exact hm (heq ▸ Finset.mem_range.mp hb)
    simp [hne]

/-- Direct evaluation at `-1 + η` in ANY commutative ring `R` (the jet-ring thermometer sum). -/
theorem schaeferPoly_eval_neg_one_add (w : ℕ) (η : R) :
    (schaeferPoly (R := R) w).eval (-1 + η) = ∑ j ∈ Finset.range w, η ^ j := by
  have h := congrArg (Polynomial.eval η) (schaeferPoly_comp_X_sub_one (R := R) w)
  simp only [Polynomial.eval_comp, Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_one,
    Polynomial.eval_finsetSum, Polynomial.eval_pow] at h
  have hsub : η - 1 = -1 + η := by ring
  rwa [hsub] at h

/-- **Jet-Ring Multi-Threshold Computer (`heterogeneous_domains_5d.md` Thm. II.2(2)):**
    For ANY commutative ring `R` and ANY nilpotent jet generator `η : R` with `η ^ (k + 1) = 0`,
    evaluating `schaeferPoly w` at `-1 + η` simultaneously encodes ALL thresholds
    `Thr_1, …, Thr_{k+1}` with zero factorials and zero division. -/
theorem schaeferPoly_eval_nilpotent_jet (w k : ℕ) {η : R} (hη : η ^ (k + 1) = 0) :
    (schaeferPoly (R := R) w).eval (-1 + η) =
      ∑ j ∈ Finset.range (k + 1), (if j < w then (1 : R) else 0) * η ^ j := by
  rw [schaeferPoly_eval_neg_one_add]
  by_cases hwk : w ≤ k + 1
  · symm
    calc
      ∑ j ∈ Finset.range (k + 1), (if j < w then (1 : R) else 0) * η ^ j
          = ∑ j ∈ Finset.range (k + 1), if j < w then η ^ j else 0 := by
              refine Finset.sum_congr rfl fun j _ => by split_ifs <;> simp
      _ = ∑ j ∈ (Finset.range (k + 1)).filter (· < w), η ^ j := by
              rw [Finset.sum_filter]
      _ = ∑ j ∈ Finset.range w, η ^ j := by
              congr 1
              ext j
              simp only [Finset.mem_filter, Finset.mem_range]
              exact ⟨fun h => h.2, fun h => ⟨lt_of_lt_of_le h hwk, h⟩⟩
  · have hlt : k + 1 < w := lt_of_not_ge hwk
    have hsplit :
        ∑ j ∈ Finset.range w, η ^ j =
          (∑ j ∈ Finset.range (k + 1), η ^ j) +
            ∑ j ∈ Finset.Ico (k + 1) w, η ^ j := by
      rw [← Finset.sum_range_add_sum_Ico _ (le_of_lt hlt)]
    rw [hsplit]
    have htail : ∑ j ∈ Finset.Ico (k + 1) w, η ^ j = 0 := by
      refine Finset.sum_eq_zero fun j hj => ?_
      have hle : k + 1 ≤ j := (Finset.mem_Ico.mp hj).1
      obtain ⟨d, rfl⟩ := Nat.exists_eq_add_of_le hle
      rw [pow_add, hη, zero_mul]
    rw [htail, add_zero]
    refine Finset.sum_congr rfl fun j hj => ?_
    have hjw : j < w := lt_trans (Finset.mem_range.mp hj) hlt
    simp [hjw]

/-- **Characteristic-2 `𝔽₂[ε]/(ε^n)` Multi-Threshold Computer (`heterogeneous_domains_5d.md` Thm. II.2):**
    Over `ZMod 2`, `-1 = 1`, so shifting `schaeferPoly w` by `X + 1` extracts every
    Boolean threshold gate `Thr_{m+1}` natively in characteristic 2 without factorials. -/
theorem schaeferPoly_char2_threshold (w m : ℕ) :
    ((schaeferPoly (R := ZMod 2) w).comp (Polynomial.X + 1)).coeff m =
      if m < w then (1 : ZMod 2) else 0 := by
  have h1 : (1 : ZMod 2) = -1 := by decide
  have hpoly1 : (1 : Polynomial (ZMod 2)) = -1 := by
    rw [← Polynomial.C_1, ← Polynomial.C_neg]
    exact congrArg Polynomial.C h1
  have hneg : (Polynomial.X + 1 : Polynomial (ZMod 2)) = Polynomial.X - 1 := by
    rw [sub_eq_add_neg, ← hpoly1]
  rw [hneg]
  exact schaeferPoly_taylor_coeff (R := ZMod 2) w m

/-- Specializations of `schaeferPoly` at `q = 0` (addition), `q = -1` (`OR`), and `q = -2` (`Parity`). -/
theorem schaeferPoly_eval_zero (w : ℕ) : (schaeferPoly (R := R) w).eval 0 = (w : R) := by
  have h := schaeferPoly_eval_neg_one_add (R := R) w 1
  simp only [neg_add_cancel, one_pow, Finset.sum_const, Finset.card_range, nsmul_eq_mul,
    mul_one] at h
  exact h

theorem schaeferPoly_eval_neg_one (w : ℕ) :
    (schaeferPoly (R := R) w).eval (-1) = if 0 < w then 1 else 0 := by
  have h := schaeferPoly_eval_neg_one_add (R := R) w 0
  rw [add_zero] at h
  rw [h]
  cases w with
  | zero => simp
  | succ w =>
    rw [Finset.sum_range_succ']
    simp

theorem one_sub_two_mul_schaeferPoly_eval_neg_two (w : ℕ) :
    1 - 2 * (schaeferPoly (R := R) w).eval (-2) = (-1 : R) ^ w := by
  have h := congrArg (Polynomial.eval (-2 : R)) (one_add_X_mul_schaeferPoly (R := R) w)
  simp only [Polynomial.eval_add, Polynomial.eval_one, Polynomial.eval_mul, Polynomial.eval_X,
    Polynomial.eval_pow] at h
  have h1 : (1 + (-2 : R)) = -1 := by ring
  rw [h1] at h
  linear_combination h

/-- Helper: exact `m`-th derivative of `x ↦ (x + c) ^ j` on `ℝ`. -/
private theorem iteratedDeriv_add_const_pow (m j : ℕ) (c x₀ : ℝ) :
    iteratedDeriv m (fun x : ℝ => (x + c) ^ j) x₀ =
      (Nat.descFactorial j m : ℝ) * (x₀ + c) ^ (j - m) := by
  induction m generalizing x₀ with
  | zero => simp
  | succ m ih =>
    rw [iteratedDeriv_succ]
    have hfun : iteratedDeriv m (fun x : ℝ => (x + c) ^ j) =
        fun x : ℝ => (Nat.descFactorial j m : ℝ) * (x + c) ^ (j - m) := by
      ext x; exact ih x
    rw [hfun]
    by_cases hjm : m < j
    · have hderiv : HasDerivAt (fun x : ℝ => (Nat.descFactorial j m : ℝ) * (x + c) ^ (j - m))
          ((Nat.descFactorial j m : ℝ) * (((j - m : ℕ) : ℝ) * (x₀ + c) ^ (j - (m + 1)) * 1)) x₀ := by
        have h1 : HasDerivAt (fun x : ℝ => x + c) 1 x₀ := (hasDerivAt_id x₀).add_const c
        have h2 : HasDerivAt (fun x : ℝ => (x + c) ^ (j - m))
            (((j - m : ℕ) : ℝ) * (x₀ + c) ^ (j - m - 1) * 1) x₀ := h1.pow (j - m)
        simpa [Nat.sub_sub] using h2.const_mul (Nat.descFactorial j m : ℝ)
      rw [hderiv.deriv, mul_one, ← mul_assoc]
      congr 1
      rw [Nat.descFactorial_succ, Nat.cast_mul, mul_comm]
    · have hzero : j - m = 0 := by omega
      have hdesc : Nat.descFactorial j (m + 1) = 0 := Nat.descFactorial_eq_zero_iff_lt.mpr (by omega)
      rw [hdesc]
      simp [hzero]

/-- Helper: `q ↦ ∑ j ∈ range w, (q + 1) ^ j` is `ContDiff ℝ m`. -/
private theorem contDiff_sum_add_one_pow (m w : ℕ) :
    ContDiff ℝ m (fun q : ℝ => ∑ j ∈ Finset.range w, (q + 1) ^ j) := by
  induction w with
  | zero =>
    simpa using (contDiff_const (c := (0 : ℝ)))
  | succ w ih =>
    have hsplit : (fun q : ℝ => ∑ j ∈ Finset.range (w + 1), (q + 1) ^ j) =
        (fun q : ℝ => (∑ j ∈ Finset.range w, (q + 1) ^ j) + (q + 1) ^ w) := by
      ext q; exact Finset.sum_range_succ _ w
    rw [hsplit]
    exact ih.add ((contDiff_id.add contDiff_const).pow w)

/-- Helper: `iteratedDeriv` distributes over finite sums of `x ↦ (x + 1) ^ j`. -/
private theorem iteratedDeriv_sum_add_one_pow (m w : ℕ) (x₀ : ℝ) :
    iteratedDeriv m (fun q : ℝ => ∑ j ∈ Finset.range w, (q + 1) ^ j) x₀ =
      ∑ j ∈ Finset.range w, iteratedDeriv m (fun q : ℝ => (q + 1) ^ j) x₀ := by
  induction w with
  | zero => simp
  | succ w ih =>
    have hsplit : (fun q : ℝ => ∑ j ∈ Finset.range (w + 1), (q + 1) ^ j) =
        (fun q : ℝ => ∑ j ∈ Finset.range w, (q + 1) ^ j) + (fun q : ℝ => (q + 1) ^ w) := by
      ext q; simp [Finset.sum_range_succ]
    rw [hsplit, Finset.sum_range_succ, ← ih]
    have hf : ContDiffAt ℝ m (fun q : ℝ => ∑ j ∈ Finset.range w, (q + 1) ^ j) x₀ :=
      (contDiff_sum_add_one_pow m w).contDiffAt
    have hg : ContDiffAt ℝ m (fun q : ℝ => (q + 1) ^ w) x₀ :=
      ((contDiff_id.add contDiff_const).pow w).contDiffAt
    exact iteratedDeriv_add hf hg

/-- **Real-Derivative Threshold-Gate Theorem (`iterated_combinatorics_boolean_5d.md` Thm. II.1(2)):**
    At `q = -1`, the `m`-th real derivative of `q ↦ (schaeferPoly w).eval q` equals
    `m!` if `m < w` and `0` otherwise. -/
theorem iteratedDeriv_schaeferPoly_at_neg_one (w m : ℕ) :
    iteratedDeriv m (fun q : ℝ => (schaeferPoly (R := ℝ) w).eval q) (-1) =
      if m < w then (m.factorial : ℝ) else 0 := by
  have heq : (fun q : ℝ => (schaeferPoly (R := ℝ) w).eval q) =
      (fun q : ℝ => ∑ j ∈ Finset.range w, (q + 1) ^ j) := by
    ext q
    have h := schaeferPoly_eval_neg_one_add (R := ℝ) w (q + 1)
    have hq : (-1 : ℝ) + (q + 1) = q := by ring
    rwa [hq] at h
  rw [heq, iteratedDeriv_sum_add_one_pow]
  have hterm : ∀ j : ℕ, iteratedDeriv m (fun q : ℝ => (q + 1) ^ j) (-1) =
      if j = m then (m.factorial : ℝ) else 0 := by
    intro j
    rw [iteratedDeriv_add_const_pow]
    have hzero : (-1 : ℝ) + 1 = 0 := by ring
    rw [hzero]
    by_cases hjm : j = m
    · subst hjm
      simp [Nat.descFactorial_self]
    · simp only [hjm, ↓reduceIte]
      by_cases hlt : j < m
      · simp [Nat.descFactorial_eq_zero_iff_lt.mpr hlt]
      · have hpos : j - m ≠ 0 := by omega
        simp [zero_pow hpos]
  simp_rw [hterm]
  by_cases hmw : m < w
  · simp only [hmw, ↓reduceIte]
    rw [Finset.sum_eq_single m]
    · simp
    · intro b _ hbm; simp [hbm]
    · intro hnot; exact absurd (Finset.mem_range.mpr hmw) hnot
  · simp only [hmw, ↓reduceIte]
    refine Finset.sum_eq_zero fun b hb => ?_
    have hbm : b ≠ m := fun h => hmw (h ▸ Finset.mem_range.mp hb)
    simp [hbm]

/-- **Exact `Majority_{2k+1}` Threshold Extraction Corollary:**
    Dividing the `k`-th `q`-derivative at `q = -1` by `k!` yields the exact threshold
    `1[w ≥ k + 1]` (hence `Majority_{2k+1}` on `{0, 1}^{2k+1}`). -/
theorem schaeferPoly_majority_at_neg_one (k w : ℕ) :
    iteratedDeriv k (fun q : ℝ => (schaeferPoly (R := ℝ) w).eval q) (-1) / (k.factorial : ℝ) =
      if k + 1 ≤ w then 1 else 0 := by
  rw [iteratedDeriv_schaeferPoly_at_neg_one]
  have hfac : (k.factorial : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.factorial_ne_zero k)
  by_cases h : k < w
  · have hle : k + 1 ≤ w := h
    simp [h, hle, div_self hfac]
  · have hnle : ¬ k + 1 ≤ w := h
    simp [h, hnle]

end SchaeferThreshold

/-! ## Part 3: Exact Bonami–Beckner Noise Möbius Rank Flow
    (`iterated_combinatorics_boolean_5d.md` Thm. II.3) -/

section MobiusRankFlow

/-- Noise-renormalized Möbius rank `q̃(ρ, q) = 2 ρ q / (2 + q (1 - ρ))`. -/
noncomputable def mobiusRank (ρ q : ℝ) : ℝ :=
  2 * ρ * q / (2 + q * (1 - ρ))

/-- Schaefer Cayley linearizing coordinate `ξ(q) = q / (2 + q)`. -/
noncomputable def cayleyXi (q : ℝ) : ℝ :=
  q / (2 + q)

/-- Identity element `ρ = 1`: `q̃(1, q) = q`. -/
theorem mobiusRank_one (q : ℝ) : mobiusRank 1 q = q := by
  unfold mobiusRank
  ring

/-- Infinite-noise limit `ρ = 0`: `q̃(0, q) = 0`. -/
theorem mobiusRank_zero (q : ℝ) : mobiusRank 0 q = 0 := by
  unfold mobiusRank
  simp

/-- **Exact Möbius Semigroup Law (`Thm. II.3(2)`):**
    `q̃(ρ₁, q̃(ρ₂, q)) = q̃(ρ₁ ρ₂, q)` under nonzero denominators. -/
theorem mobiusRank_semigroup {ρ₁ ρ₂ q : ℝ}
    (h₂ : 2 + q * (1 - ρ₂) ≠ 0) (h₁₂ : 2 + q * (1 - ρ₁ * ρ₂) ≠ 0) :
    mobiusRank ρ₁ (mobiusRank ρ₂ q) = mobiusRank (ρ₁ * ρ₂) q := by
  unfold mobiusRank
  have houter_eq : 2 + 2 * ρ₂ * q / (2 + q * (1 - ρ₂)) * (1 - ρ₁) =
      2 * (2 + q * (1 - ρ₁ * ρ₂)) / (2 + q * (1 - ρ₂)) := by
    field_simp [h₂]
    ring
  have houter : 2 + 2 * ρ₂ * q / (2 + q * (1 - ρ₂)) * (1 - ρ₁) ≠ 0 := by
    rw [houter_eq]
    exact div_ne_zero (mul_ne_zero two_ne_zero h₁₂) h₂
  rw [div_eq_div_iff houter h₁₂, houter_eq]
  field_simp [h₂]

/-- **Exact Cayley Linearization (`Thm. II.3(2)`):**
    `ξ(q̃(ρ, q)) = ρ · ξ(q)`. -/
theorem cayleyXi_mobiusRank {ρ q : ℝ}
    (hq : 2 + q ≠ 0) (hden : 2 + q * (1 - ρ) ≠ 0) :
    cayleyXi (mobiusRank ρ q) = ρ * cayleyXi q := by
  unfold cayleyXi mobiusRank
  have hden2_eq : 2 + 2 * ρ * q / (2 + q * (1 - ρ)) =
      2 * (2 + q) / (2 + q * (1 - ρ)) := by
    field_simp [hden]
    ring
  have hden2 : 2 + 2 * ρ * q / (2 + q * (1 - ρ)) ≠ 0 := by
    rw [hden2_eq]
    exact div_ne_zero (mul_ne_zero two_ne_zero hq) hden
  rw [← mul_div_assoc, div_eq_div_iff hden2 hq, hden2_eq]
  field_simp [hden]

/-- Fixed point `q = 0` (integer addition): `q̃(ρ, 0) = 0`. -/
theorem mobiusRank_fixed_zero (ρ : ℝ) : mobiusRank ρ 0 = 0 := by
  unfold mobiusRank
  simp

/-- Fixed point `q = -2` (`Parity`): `q̃(ρ, -2) = -2` for all `ρ ≠ 0`. -/
theorem mobiusRank_fixed_neg_two {ρ : ℝ} (hρ : ρ ≠ 0) : mobiusRank ρ (-2) = -2 := by
  unfold mobiusRank
  have hden : 2 + (-2 : ℝ) * (1 - ρ) ≠ 0 := by
    have : 2 + (-2 : ℝ) * (1 - ρ) = 2 * ρ := by ring
    rw [this]
    exact mul_ne_zero two_ne_zero hρ
  rw [div_eq_iff hden]
  ring

/-- Exact smooth decay of `OR` (`q = -1`): `q̃(ρ, -1) = -2ρ / (1 + ρ)`. -/
theorem mobiusRank_neg_one (ρ : ℝ) : mobiusRank ρ (-1) = -(2 * ρ) / (1 + ρ) := by
  unfold mobiusRank
  congr 1 <;> ring

/-- Exact bit-flip / De Morgan involution (`ρ = -1`): `q̃(-1, q) = -q / (1 + q)`. -/
theorem mobiusRank_bit_flip (q : ℝ) : mobiusRank (-1) q = -q / (1 + q) := by
  unfold mobiusRank
  by_cases h : 1 + q = 0
  · have h2 : 2 + q * (1 - -1) = 0 := by linarith
    rw [h, h2, div_zero, div_zero]
  · have h2 : 2 + q * (1 - -1) ≠ 0 := by
      have : 2 + q * (1 - -1) = 2 * (1 + q) := by ring
      rw [this]
      exact mul_ne_zero two_ne_zero h
    rw [div_eq_div_iff h2 h]
    ring

/-- The bit-flip map `q ↦ q̃(-1, q)` is an exact involution on `q ≠ -1`. -/
theorem mobiusRank_bit_flip_involutive {q : ℝ} (hq : 1 + q ≠ 0) :
    mobiusRank (-1) (mobiusRank (-1) q) = q := by
  rw [mobiusRank_bit_flip, mobiusRank_bit_flip]
  have hden_eq : 1 + -q / (1 + q) = 1 / (1 + q) := by
    field_simp [hq]; ring
  have hden : 1 + -q / (1 + q) ≠ 0 := by
    rw [hden_eq]
    exact one_div_ne_zero hq
  rw [div_eq_iff hden, hden_eq]
  field_simp [hq]

/-- **Exact Bonami–Beckner Single-Coordinate Factor Closure (`Thm. II.3(1)`):**
    `1 + q ((1 - ρ)/2 + ρ x) = (1 + q (1 - ρ)/2) (1 + q̃(ρ, q) x)`. -/
theorem bonami_beckner_factor_closure {ρ q : ℝ} (x : ℝ) (hden : 2 + q * (1 - ρ) ≠ 0) :
    1 + q * ((1 - ρ) / 2 + ρ * x) = (1 + q * (1 - ρ) / 2) * (1 + mobiusRank ρ q * x) := by
  unfold mobiusRank
  field_simp [hden]
  ring

/-- **Exact `n`-Coordinate Product Closure under `T_ρ`:** -/
theorem bonami_beckner_prod_closure {ι : Type*} (s : Finset ι) {ρ q : ℝ}
    (x : ι → ℝ) (hden : 2 + q * (1 - ρ) ≠ 0) :
    ∏ i ∈ s, (1 + q * ((1 - ρ) / 2 + ρ * x i)) =
      (1 + q * (1 - ρ) / 2) ^ s.card * ∏ i ∈ s, (1 + mobiusRank ρ q * x i) := by
  calc
    ∏ i ∈ s, (1 + q * ((1 - ρ) / 2 + ρ * x i))
        = ∏ i ∈ s, ((1 + q * (1 - ρ) / 2) * (1 + mobiusRank ρ q * x i)) := by
            refine Finset.prod_congr rfl fun i _ => bonami_beckner_factor_closure (x i) hden
    _ = (∏ _i ∈ s, (1 + q * (1 - ρ) / 2)) * ∏ i ∈ s, (1 + mobiusRank ρ q * x i) :=
          Finset.prod_mul_distrib
    _ = (1 + q * (1 - ρ) / 2) ^ s.card * ∏ i ∈ s, (1 + mobiusRank ρ q * x i) := by
          rw [Finset.prod_const]

/-- **Autonomous Logistic Ornstein–Uhlenbeck Heat-Flow ODE (`Thm. II.3(2)`):**
    Setting `ρ(τ) = exp (-τ)`, the noise-renormalized rank `q̃(τ) = mobiusRank (exp (-τ)) q`
    satisfies `d q̃ / dτ = -q̃ (q̃ + 2) / 2`. -/
theorem hasDerivAt_mobiusRank_heat {q τ : ℝ} (hden : 2 + q * (1 - Real.exp (-τ)) ≠ 0) :
    HasDerivAt (fun t => mobiusRank (Real.exp (-t)) q)
      (-(mobiusRank (Real.exp (-τ)) q) * (mobiusRank (Real.exp (-τ)) q + 2) / 2) τ := by
  have hexp : HasDerivAt (fun t : ℝ => Real.exp (-t)) (-Real.exp (-τ)) τ := by
    simpa using (hasDerivAt_neg τ).exp
  have hnum : HasDerivAt (fun t : ℝ => 2 * Real.exp (-t) * q)
      (2 * (-Real.exp (-τ)) * q) τ :=
    (hexp.const_mul 2).mul_const q
  have h1 : HasDerivAt (fun t : ℝ => 1 - Real.exp (-t)) (- -Real.exp (-τ)) τ :=
    hexp.const_sub 1
  have hdenom : HasDerivAt (fun t : ℝ => 2 + q * (1 - Real.exp (-t)))
      (q * (- -Real.exp (-τ))) τ :=
    (h1.const_mul q).const_add 2
  have hquot : HasDerivAt (fun t : ℝ => 2 * Real.exp (-t) * q / (2 + q * (1 - Real.exp (-t))))
      ((2 * (-Real.exp (-τ)) * q * (2 + q * (1 - Real.exp (-τ))) -
        2 * Real.exp (-τ) * q * (q * - -Real.exp (-τ))) /
        (2 + q * (1 - Real.exp (-τ))) ^ 2) τ :=
    hnum.div hdenom hden
  refine hquot.congr_deriv ?_
  unfold mobiusRank
  field_simp [hden]
  ring

end MobiusRankFlow

/-! ## Part 4: Universal Self-Dual 5D Curvature Invariant `-2/3`
    (`iterated_combinatorics_boolean_5d.md` Thm. I.1) -/

section SelfDualCurvature

/-- The `c₀ = 1` 5D Strip-1 rank curve `R₁(y) = 1 + (3/2 - y) / ((3/2 - y) + log (2y))`. -/
noncomputable def R_selfDual (y : ℝ) : ℝ :=
  1 + (3 / 2 - y) / ((3 / 2 - y) + Real.log (2 * y))

/-- Closed-form derivative `R₁'(y) = (1 - 3/(2y) - log(2y)) / ((3/2 - y) + log(2y))²`. -/
noncomputable def R_selfDual_deriv (y : ℝ) : ℝ :=
  (1 - 3 / (2 * y) - Real.log (2 * y)) / ((3 / 2 - y) + Real.log (2 * y)) ^ 2

private theorem log_three_pos : (0 : ℝ) < Real.log 3 :=
  Real.log_pos (by norm_num)

private theorem log_three_ne_zero : Real.log 3 ≠ 0 :=
  ne_of_gt log_three_pos

/-- Exact critical rung crossing `R₁(3/2) = 1`. -/
theorem R_selfDual_at_three_halves : R_selfDual (3 / 2) = 1 := by
  unfold R_selfDual
  norm_num

/-- Exact pointwise first derivative of `R_selfDual` wherever `y > 0` and denominator `≠ 0`. -/
theorem hasDerivAt_R_selfDual {y : ℝ} (hy : 0 < y)
    (hden : (3 / 2 - y) + Real.log (2 * y) ≠ 0) :
    HasDerivAt R_selfDual (R_selfDual_deriv y) y := by
  have hy2 : 2 * y ≠ 0 := mul_ne_zero two_ne_zero hy.ne'
  have hnum : HasDerivAt (fun t : ℝ => 3 / 2 - t) (-1) y :=
    (hasDerivAt_id y).const_sub (3 / 2 : ℝ)
  have hlog : HasDerivAt (fun t : ℝ => Real.log (2 * t)) (2 / (2 * y)) y := by
    have hmul : HasDerivAt (fun t : ℝ => 2 * t) 2 y := by
      simpa using (hasDerivAt_id y).const_mul (2 : ℝ)
    simpa [div_eq_mul_inv, mul_comm] using hmul.log hy2
  have hdenom : HasDerivAt (fun t : ℝ => (3 / 2 - t) + Real.log (2 * t))
      (-1 + 2 / (2 * y)) y := hnum.add hlog
  have hquot : HasDerivAt (fun t : ℝ => (3 / 2 - t) / ((3 / 2 - t) + Real.log (2 * t)))
      ((-1 * ((3 / 2 - y) + Real.log (2 * y)) - (3 / 2 - y) * (-1 + 2 / (2 * y))) /
        ((3 / 2 - y) + Real.log (2 * y)) ^ 2) y := hnum.div hdenom hden
  have hfull : HasDerivAt R_selfDual
      ((-1 * ((3 / 2 - y) + Real.log (2 * y)) - (3 / 2 - y) * (-1 + 2 / (2 * y))) /
        ((3 / 2 - y) + Real.log (2 * y)) ^ 2) y :=
    hquot.const_add (1 : ℝ)
  refine hfull.congr_deriv ?_
  unfold R_selfDual_deriv
  have hyne : y ≠ 0 := hy.ne'
  field_simp [hden, hyne]
  ring

/-- **First Derivative at the Critical Rung (`Thm. I.1(2)`):**
    `R₁'(3/2) = -1 / log 3`. -/
theorem hasDerivAt_R_selfDual_three_halves :
    HasDerivAt R_selfDual (-1 / Real.log 3) (3 / 2) := by
  have hden : (3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2)) ≠ 0 := by
    have : (3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2)) = Real.log 3 := by norm_num
    rw [this]
    exact log_three_ne_zero
  have h := hasDerivAt_R_selfDual (by norm_num : (0 : ℝ) < 3 / 2) hden
  refine h.congr_deriv ?_
  unfold R_selfDual_deriv
  have h23 : (2 : ℝ) * (3 / 2) = 3 := by norm_num
  have hsub : (3 / 2 : ℝ) - 3 / 2 = 0 := by norm_num
  rw [h23, hsub]
  have hlog := log_three_ne_zero
  field_simp [hlog]
  ring

theorem deriv_R_selfDual_three_halves : deriv R_selfDual (3 / 2) = -1 / Real.log 3 :=
  hasDerivAt_R_selfDual_three_halves.deriv

/-- Eventually in `𝓝 (3/2)`, `deriv R_selfDual = R_selfDual_deriv`. -/
private theorem deriv_R_selfDual_eventuallyEq :
    deriv R_selfDual =ᶠ[𝓝 (3 / 2 : ℝ)] R_selfDual_deriv := by
  have hpos : ∀ᶠ y in 𝓝 (3 / 2 : ℝ), (0 : ℝ) < y :=
    isOpen_Ioi.mem_nhds (by norm_num : (0 : ℝ) < 3 / 2)
  have hcont : ContinuousAt (fun y : ℝ => (3 / 2 - y) + Real.log (2 * y)) (3 / 2) := by
    refine ContinuousAt.add (continuousAt_const.sub continuousAt_id) ?_
    refine ContinuousAt.log (continuousAt_const.mul continuousAt_id) (by norm_num)
  have hne0 : (3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2)) ≠ 0 := by
    have : (3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2)) = Real.log 3 := by norm_num
    rw [this]
    exact log_three_ne_zero
  have hden : ∀ᶠ y in 𝓝 (3 / 2 : ℝ), (3 / 2 - y) + Real.log (2 * y) ≠ 0 :=
    hcont.eventually_ne hne0
  filter_upwards [hpos, hden] with y hy hdy
  exact (hasDerivAt_R_selfDual hy hdy).deriv

/-- Exact derivative of `R_selfDual_deriv` at `y = 3/2`: `-2 / (3 * (log 3)²)`. -/
theorem hasDerivAt_R_selfDual_deriv_three_halves :
    HasDerivAt R_selfDual_deriv (-2 / (3 * (Real.log 3) ^ 2)) (3 / 2) := by
  have h2y0 : (2 : ℝ) * (3 / 2) ≠ 0 := by norm_num
  have hlog : Real.log 3 ≠ 0 := log_three_ne_zero
  have hmul : HasDerivAt (fun y : ℝ => 2 * y) 2 (3 / 2) := by
    simpa using (hasDerivAt_id (3 / 2 : ℝ)).const_mul (2 : ℝ)
  have hnum : HasDerivAt (fun y : ℝ => 1 - 3 / (2 * y) - Real.log (2 * y)) 0 (3 / 2) := by
    have hfrac : HasDerivAt (fun y : ℝ => 3 / (2 * y))
        ((0 * (2 * (3 / 2)) - 3 * 2) / (2 * (3 / 2)) ^ 2) (3 / 2) :=
      (hasDerivAt_const (3 / 2 : ℝ) (3 : ℝ)).div hmul h2y0
    have hlogd : HasDerivAt (fun y : ℝ => Real.log (2 * y)) (2 / (2 * (3 / 2))) (3 / 2) := by
      simpa [div_eq_mul_inv, mul_comm] using hmul.log h2y0
    have hsub := (hfrac.const_sub (1 : ℝ)).sub hlogd
    refine hsub.congr_deriv ?_
    norm_num
  have hbase : HasDerivAt (fun y : ℝ => (3 / 2 - y) + Real.log (2 * y)) (-1 / 3) (3 / 2) := by
    have h1 : HasDerivAt (fun y : ℝ => 3 / 2 - y) (-1) (3 / 2) :=
      (hasDerivAt_id (3 / 2 : ℝ)).const_sub (3 / 2 : ℝ)
    have h2 : HasDerivAt (fun y : ℝ => Real.log (2 * y)) (2 / (2 * (3 / 2))) (3 / 2) := by
      simpa [div_eq_mul_inv, mul_comm] using hmul.log h2y0
    refine (h1.add h2).congr_deriv ?_
    norm_num
  have hden_deriv : HasDerivAt (fun y : ℝ => ((3 / 2 - y) + Real.log (2 * y)) ^ 2)
      (2 * ((3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2))) ^ (2 - 1) * (-1 / 3)) (3 / 2) :=
    hbase.pow 2
  have hden_ne : ((3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2))) ^ 2 ≠ 0 := by
    have : ((3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2))) ^ 2 = (Real.log 3) ^ 2 := by norm_num
    rw [this]
    exact pow_ne_zero 2 hlog
  have hquot : HasDerivAt R_selfDual_deriv
      ((0 * ((3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2))) ^ 2 -
        (1 - 3 / (2 * (3 / 2)) - Real.log (2 * (3 / 2))) *
          (2 * ((3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2))) ^ (2 - 1) * (-1 / 3))) /
        (((3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2))) ^ 2) ^ 2) (3 / 2) :=
    hnum.div hden_deriv hden_ne
  refine hquot.congr_deriv ?_
  have h23 : (2 : ℝ) * (3 / 2) = 3 := by norm_num
  have hsub : (3 / 2 : ℝ) - 3 / 2 = 0 := by norm_num
  rw [h23, hsub]
  field_simp [hlog]
  ring

/-- **Second Derivative of `R_selfDual` at `y = 3/2` (`Thm. I.1(2)`):**
    `R₁''(3/2) = -2 / (3 * (log 3)²)`. -/
theorem hasDerivAt_deriv_R_selfDual_three_halves :
    HasDerivAt (deriv R_selfDual) (-2 / (3 * (Real.log 3) ^ 2)) (3 / 2) :=
  hasDerivAt_R_selfDual_deriv_three_halves.congr_of_eventuallyEq deriv_R_selfDual_eventuallyEq

theorem iteratedDeriv_two_R_selfDual_three_halves :
    iteratedDeriv 2 R_selfDual (3 / 2) = -2 / (3 * (Real.log 3) ^ 2) := by
  rw [iteratedDeriv_succ, iteratedDeriv_one]
  exact hasDerivAt_deriv_R_selfDual_three_halves.deriv

/-- **Universal Rational Curvature Invariant (`Thm. I.1(3)`):**
    `R₁''(3/2) / (R₁'(3/2))² = -2/3` (`log 3` cancels identically!). -/
theorem R_selfDual_curvature_invariant :
    iteratedDeriv 2 R_selfDual (3 / 2) / (deriv R_selfDual (3 / 2)) ^ 2 = -2 / 3 := by
  rw [iteratedDeriv_two_R_selfDual_three_halves, deriv_R_selfDual_three_halves]
  have hlog : Real.log 3 ≠ 0 := log_three_ne_zero
  field_simp [hlog]

/-- Every self-dual reliability function `p(1 - t) + p(t) = 1` crosses `p(1/2) = 1/2`. -/
theorem selfDual_reliability_at_half {p : ℝ → ℝ} (hsd : ∀ t, p (1 - t) + p t = 1) :
    p (1 / 2) = 1 / 2 := by
  have h := hsd (1 / 2)
  have hhalf : (1 : ℝ) - 1 / 2 = 1 / 2 := by norm_num
  rw [hhalf] at h
  linarith

/-- Every twice-differentiable self-dual reliability function has vanishing second derivative
    at `t = 1/2`: `p''(1/2) = 0`. -/
theorem selfDual_reliability_second_deriv_zero {p : ℝ → ℝ}
    (hsd : ∀ t, p (1 - t) + p t = 1)
    (hdiff1 : ∀ᶠ t in 𝓝 (1 / 2 : ℝ), DifferentiableAt ℝ p t)
    (hdiff2 : DifferentiableAt ℝ (deriv p) (1 / 2)) :
    deriv (deriv p) (1 / 2) = 0 := by
  have hrefl : ContinuousAt (fun t : ℝ => 1 - t) (1 / 2) :=
    continuousAt_const.sub continuousAt_id
  have hmap : Filter.Tendsto (fun t : ℝ => 1 - t) (𝓝 (1 / 2 : ℝ)) (𝓝 (1 / 2 : ℝ)) := by
    have hhalf : (1 : ℝ) - 1 / 2 = 1 / 2 := by norm_num
    have ht := hrefl.tendsto
    rwa [hhalf] at ht
  have hdiff1_refl : ∀ᶠ t in 𝓝 (1 / 2 : ℝ), DifferentiableAt ℝ p (1 - t) :=
    hmap.eventually hdiff1
  have hsymm : (fun t : ℝ => deriv p (1 - t)) =ᶠ[𝓝 (1 / 2 : ℝ)] deriv p := by
    filter_upwards [hdiff1, hdiff1_refl] with t ht htr
    have h1 : HasDerivAt (fun s : ℝ => 1 - s) (-1) t :=
      (hasDerivAt_id t).const_sub (1 : ℝ)
    have hcomp : HasDerivAt (fun s : ℝ => p (1 - s)) (deriv p (1 - t) * (-1)) t :=
      htr.hasDerivAt.comp t h1
    have hsum : HasDerivAt (fun s : ℝ => p (1 - s) + p s)
        (deriv p (1 - t) * (-1) + deriv p t) t := hcomp.add ht.hasDerivAt
    have hconst : (fun s : ℝ => p (1 - s) + p s) = fun _ => (1 : ℝ) := funext hsd
    have h0 : deriv p (1 - t) * (-1) + deriv p t = 0 := by
      have hd := hsum.deriv
      rw [hconst, deriv_const] at hd
      exact hd.symm
    linarith
  have hd_lhs : HasDerivAt (fun s : ℝ => deriv p (1 - s))
      (deriv (deriv p) (1 / 2) * (-1)) (1 / 2) := by
    have h1 : HasDerivAt (fun s : ℝ => 1 - s) (-1) (1 / 2) :=
      (hasDerivAt_id (1 / 2 : ℝ)).const_sub (1 : ℝ)
    have hhalf : (1 : ℝ) - 1 / 2 = 1 / 2 := by norm_num
    have hdp : HasDerivAt (deriv p) (deriv (deriv p) (1 / 2)) (1 - 1 / 2) := by
      rw [hhalf]; exact hdiff2.hasDerivAt
    exact hdp.comp (1 / 2) h1
  have hd_rhs : HasDerivAt (fun s : ℝ => deriv p (1 - s)) (deriv (deriv p) (1 / 2)) (1 / 2) :=
    hdiff2.hasDerivAt.congr_of_eventuallyEq hsymm
  have heq : deriv (deriv p) (1 / 2) * (-1) = deriv (deriv p) (1 / 2) :=
    hd_lhs.unique hd_rhs
  linarith

/-- **Theorem I.1(3) (Universal Self-Dual 5D Curvature Law for ALL Self-Dual Circuits):**
    For EVERY self-dual reliability curve `p(1 - t) + p(t) = 1` that is twice differentiable near
    `t = 1/2` with nonzero critical influence `I = p'(1/2) ≠ 0`, the 5D rank curve
    `r_C(t) = R_selfDual (1 + p t)` satisfies:
    1. `r_C'(1/2) = (-1 / log 3) * p'(1/2)`,
    2. `r_C''(1/2) = (-2 / (3 * (log 3)²)) * (p'(1/2))²`, and
    3. `r_C''(1/2) / (r_C'(1/2))² = -2 / 3` (independent of `p` and `n`!). -/
theorem universal_selfDual_circuit_curvature {p : ℝ → ℝ}
    (hsd : ∀ t, p (1 - t) + p t = 1)
    (hdiff1 : ∀ᶠ t in 𝓝 (1 / 2 : ℝ), DifferentiableAt ℝ p t)
    (hdiff2 : DifferentiableAt ℝ (deriv p) (1 / 2))
    (hI : deriv p (1 / 2) ≠ 0) :
    let rC := fun t => R_selfDual (1 + p t)
    deriv rC (1 / 2) = (-1 / Real.log 3) * deriv p (1 / 2) ∧
    iteratedDeriv 2 rC (1 / 2) = (-2 / (3 * (Real.log 3) ^ 2)) * (deriv p (1 / 2)) ^ 2 ∧
    iteratedDeriv 2 rC (1 / 2) / (deriv rC (1 / 2)) ^ 2 = -2 / 3 := by
  intro rC
  have hp_half : p (1 / 2) = 1 / 2 := selfDual_reliability_at_half hsd
  have h1p_half : (1 : ℝ) + p (1 / 2) = 3 / 2 := by linarith
  have hp2_zero : deriv (deriv p) (1 / 2) = 0 :=
    selfDual_reliability_second_deriv_zero hsd hdiff1 hdiff2
  have hp_cont : ContinuousAt (fun t => 1 + p t) (1 / 2) :=
    continuousAt_const.add (hdiff1.self_of_nhds.continuousAt)
  have htend : Filter.Tendsto (fun t => 1 + p t) (𝓝 (1 / 2 : ℝ)) (𝓝 (3 / 2 : ℝ)) := by
    have ht := hp_cont.tendsto
    rwa [h1p_half] at ht
  have hR_pos : ∀ᶠ y in 𝓝 (3 / 2 : ℝ), (0 : ℝ) < y :=
    isOpen_Ioi.mem_nhds (by norm_num : (0 : ℝ) < 3 / 2)
  have hR_den : ∀ᶠ y in 𝓝 (3 / 2 : ℝ), (3 / 2 - y) + Real.log (2 * y) ≠ 0 := by
    have hcont : ContinuousAt (fun y : ℝ => (3 / 2 - y) + Real.log (2 * y)) (3 / 2) :=
      (continuousAt_const.sub continuousAt_id).add
        ((continuousAt_const.mul continuousAt_id).log (by norm_num))
    have hne : (3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2)) ≠ 0 := by
      have : (3 / 2 - (3 / 2 : ℝ)) + Real.log (2 * (3 / 2)) = Real.log 3 := by norm_num
      rw [this]; exact log_three_ne_zero
    exact hcont.eventually_ne hne
  have hderiv_ev : deriv rC =ᶠ[𝓝 (1 / 2 : ℝ)]
      fun t => R_selfDual_deriv (1 + p t) * deriv p t := by
    filter_upwards [hdiff1, htend.eventually hR_pos, htend.eventually hR_den] with t ht hpos hden
    have h1 : HasDerivAt (fun s => 1 + p s) (deriv p t) t := ht.hasDerivAt.const_add (1 : ℝ)
    have h2 : HasDerivAt R_selfDual (R_selfDual_deriv (1 + p t)) (1 + p t) :=
      hasDerivAt_R_selfDual hpos hden
    exact (h2.comp t h1).deriv
  have hr1 : deriv rC (1 / 2) = (-1 / Real.log 3) * deriv p (1 / 2) := by
    have h1 : HasDerivAt (fun s => 1 + p s) (deriv p (1 / 2)) (1 / 2) :=
      hdiff1.self_of_nhds.hasDerivAt.const_add (1 : ℝ)
    have h2 : HasDerivAt R_selfDual (-1 / Real.log 3) (1 + p (1 / 2)) := by
      rw [h1p_half]; exact hasDerivAt_R_selfDual_three_halves
    exact (h2.comp (1 / 2) h1).deriv
  have hRd_val : R_selfDual_deriv (1 + p (1 / 2)) = -1 / Real.log 3 := by
    rw [h1p_half]
    have h := deriv_R_selfDual_eventuallyEq.self_of_nhds
    rw [← h, deriv_R_selfDual_three_halves]
  have hr2_has : HasDerivAt (deriv rC)
      ((-2 / (3 * (Real.log 3) ^ 2)) * (deriv p (1 / 2)) ^ 2) (1 / 2) := by
    have h1 : HasDerivAt (fun s => 1 + p s) (deriv p (1 / 2)) (1 / 2) :=
      hdiff1.self_of_nhds.hasDerivAt.const_add (1 : ℝ)
    have hRd : HasDerivAt R_selfDual_deriv (-2 / (3 * (Real.log 3) ^ 2)) (1 + p (1 / 2)) := by
      rw [h1p_half]; exact hasDerivAt_R_selfDual_deriv_three_halves
    have hcomp := hRd.comp (1 / 2) h1
    have hprod := hcomp.mul hdiff2.hasDerivAt
    have hcongr : HasDerivAt (deriv rC)
        ((-2 / (3 * (Real.log 3) ^ 2)) * deriv p (1 / 2) * deriv p (1 / 2) +
          R_selfDual_deriv (1 + p (1 / 2)) * deriv (deriv p) (1 / 2)) (1 / 2) :=
      hprod.congr_of_eventuallyEq hderiv_ev
    refine hcongr.congr_deriv ?_
    rw [hp2_zero, hRd_val]
    ring
  have hr2 : iteratedDeriv 2 rC (1 / 2) =
      (-2 / (3 * (Real.log 3) ^ 2)) * (deriv p (1 / 2)) ^ 2 := by
    rw [iteratedDeriv_succ, iteratedDeriv_one]
    exact hr2_has.deriv
  refine ⟨hr1, hr2, ?_⟩
  rw [hr1, hr2]
  have hlog : Real.log 3 ≠ 0 := log_three_ne_zero
  field_simp [hlog, hI]

end SelfDualCurvature

/-! ## Part 5: Exact `n = 2, 3` `det ↝ perm` Algebraic Identities & Eisenstein DFT Revival
    (`det_perm_deformation_5d.md` Thm. I.2) -/

section DetPermDeformation

variable {R : Type*} [CommRing R]

/-- `n = 2` linear parity-weight deformation `D₂^{(q)}(X) = X₀₀ X₁₁ + (2q - 1) X₀₁ X₁₀`. -/
def D2_q (q : R) (X : Matrix (Fin 2) (Fin 2) R) : R :=
  X 0 0 * X 1 1 + (2 * q - 1) * X 0 1 * X 1 0

/-- `n = 2` Hecke inversion-weight deformation `P₂^{(q)}(X) = X₀₀ X₁₁ + (2q - 1) X₀₁ X₁₀`. -/
def P2_q (q : R) (X : Matrix (Fin 2) (Fin 2) R) : R :=
  X 0 0 * X 1 1 + (2 * q - 1) * X 0 1 * X 1 0

/-- `n = 2` permanent `perm₂(X) = X₀₀ X₁₁ + X₀₁ X₁₀`. -/
def perm2 (X : Matrix (Fin 2) (Fin 2) R) : R :=
  X 0 0 * X 1 1 + X 0 1 * X 1 0

theorem P2_q_eq_D2_q (q : R) (X : Matrix (Fin 2) (Fin 2) R) : P2_q q X = D2_q q X := rfl

theorem P2_q_zero (X : Matrix (Fin 2) (Fin 2) R) : P2_q 0 X = X.det := by
  unfold P2_q
  rw [Matrix.det_fin_two]
  ring

theorem P2_q_one (X : Matrix (Fin 2) (Fin 2) R) : P2_q 1 X = perm2 X := by
  unfold P2_q perm2
  ring

/-- **Theorem I.2(2) (`n = 2` Universality, `dc = 2` for ALL `q`):**
    `P₂^{(q)}(X) = D₂^{(q)}(X)` is identically a `2 × 2` determinant for every `q`. -/
theorem P2_q_eq_det (q : R) (X : Matrix (Fin 2) (Fin 2) R) :
    P2_q q X = (Matrix.of ![![X 0 0, -(2 * q - 1) * X 0 1], ![X 1 0, X 1 1]]).det := by
  unfold P2_q
  rw [Matrix.det_fin_two]
  simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one]
  ring

/-- `n = 3` even permutation sum `E₃(X)`. -/
def E3 (X : Matrix (Fin 3) (Fin 3) R) : R :=
  X 0 0 * X 1 1 * X 2 2 + X 0 1 * X 1 2 * X 2 0 + X 0 2 * X 1 0 * X 2 1

/-- `n = 3` odd permutation sum `O₃(X)`. -/
def O3 (X : Matrix (Fin 3) (Fin 3) R) : R :=
  X 0 0 * X 1 2 * X 2 1 + X 0 1 * X 1 0 * X 2 2 + X 0 2 * X 1 1 * X 2 0

/-- `n = 3` permanent `perm₃(X) = E₃(X) + O₃(X)`. -/
def perm3 (X : Matrix (Fin 3) (Fin 3) R) : R :=
  E3 X + O3 X

theorem det3_eq_E3_sub_O3 (X : Matrix (Fin 3) (Fin 3) R) : X.det = E3 X - O3 X := by
  rw [Matrix.det_fin_three]
  unfold E3 O3
  ring

/-- `n = 3` linear parity-weight pencil `D₃^{(q)}(X) = E₃(X) + (2q - 1) O₃(X)`. -/
def D3_q (q : R) (X : Matrix (Fin 3) (Fin 3) R) : R :=
  E3 X + (2 * q - 1) * O3 X

/-- `n = 3` Hecke inversion-weight `q`-determinant `P₃^{(q)}(X)`. -/
def P3_q (q : R) (X : Matrix (Fin 3) (Fin 3) R) : R :=
  X 0 0 * X 1 1 * X 2 2
    + (2 * q - 1) * (X 0 0 * X 1 2 * X 2 1 + X 0 1 * X 1 0 * X 2 2)
    + (2 * q - 1) ^ 2 * (X 0 1 * X 1 2 * X 2 0 + X 0 2 * X 1 0 * X 2 1)
    + (2 * q - 1) ^ 3 * (X 0 2 * X 1 1 * X 2 0)

theorem D3_q_eq_pencil (q : R) (X : Matrix (Fin 3) (Fin 3) R) :
    D3_q q X = (1 - q) * X.det + q * perm3 X := by
  rw [det3_eq_E3_sub_O3]
  unfold D3_q perm3
  ring

theorem D3_q_zero (X : Matrix (Fin 3) (Fin 3) R) : D3_q 0 X = X.det := by
  rw [D3_q_eq_pencil]; ring

theorem D3_q_one (X : Matrix (Fin 3) (Fin 3) R) : D3_q 1 X = perm3 X := by
  rw [D3_q_eq_pencil]; ring

theorem P3_q_zero (X : Matrix (Fin 3) (Fin 3) R) : P3_q 0 X = X.det := by
  rw [det3_eq_E3_sub_O3]
  unfold P3_q E3 O3
  ring

theorem P3_q_one (X : Matrix (Fin 3) (Fin 3) R) : P3_q 1 X = perm3 X := by
  unfold P3_q perm3 E3 O3
  ring

/-- Entrywise (Hadamard) product of two `3 × 3` matrices. -/
def hadamard3 (A B : Matrix (Fin 3) (Fin 3) R) : Matrix (Fin 3) (Fin 3) R :=
  Matrix.of fun i j => A i j * B i j

/-- `3 × 3` Discrete Fourier Transform (Vandermonde) phase matrix `(Ω₃(ω))_{i,j} = ω^{i·j}`. -/
def dft3 (ω : R) : Matrix (Fin 3) (Fin 3) R :=
  Matrix.of fun i j => ω ^ (i.val * j.val)

/-- **Theorem I.2(4) (Exact `n = 3` Eisenstein DFT Revival — algebraic form over `ℂ`):**
    For ANY primitive cube root of unity `ω ∈ ℂ` satisfying `ω² + ω + 1 = 0`,
    setting `q₊ = (1 - ω²) / 2` gives `det₃(Ω₃(ω) ∘ X) = ω² · D₃^{(q₊)}(X)` identically! -/
theorem eisenstein_dft_revival_pos {ω : ℂ} (hω : ω ^ 2 + ω + 1 = 0)
    (X : Matrix (Fin 3) (Fin 3) ℂ) :
    (hadamard3 (dft3 ω) X).det = ω ^ 2 * D3_q ((1 - ω ^ 2) / 2) X := by
  rw [det3_eq_E3_sub_O3]
  unfold D3_q E3 O3 hadamard3 dft3
  simp only [Matrix.of_apply, Fin.val_zero, Fin.val_one, Fin.val_two]
  have hω3 : ω ^ 3 = 1 := by linear_combination (ω - 1) * hω
  have hω4 : ω ^ 4 = ω := by linear_combination ω * hω3
  have hω5 : ω ^ 5 = ω ^ 2 := by linear_combination ω ^ 2 * hω3
  linear_combination
    (X 0 0 * X 1 1 * X 2 2) * hω5 + (X 0 2 * X 1 1 * X 2 0) * hω4

/-- **Conjugate `n = 3` Eisenstein DFT Revival (`Ω₃(ω²) ∘ X`):**
    For ANY `ω ∈ ℂ` with `ω² + ω + 1 = 0`, setting `q₋ = (1 - ω) / 2` gives
    `det₃(Ω₃(ω²) ∘ X) = ω · D₃^{(q₋)}(X)` identically! -/
theorem eisenstein_dft_revival_neg {ω : ℂ} (hω : ω ^ 2 + ω + 1 = 0)
    (X : Matrix (Fin 3) (Fin 3) ℂ) :
    (hadamard3 (dft3 (ω ^ 2)) X).det = ω * D3_q ((1 - ω) / 2) X := by
  have hω3 : ω ^ 3 = 1 := by linear_combination (ω - 1) * hω
  have hω2_rel : (ω ^ 2) ^ 2 + ω ^ 2 + 1 = 0 := by
    linear_combination hω + ω * hω3
  have h := eisenstein_dft_revival_pos hω2_rel X
  have hpow : (ω ^ 2) ^ 2 = ω := by linear_combination ω * hω3
  simpa [hpow] using h

/-- Explicit primitive cube root `ω = (-1 + i√3) / 2` and Eisenstein triad points
    `q± = (3 ± i√3) / 4`. -/
noncomputable def ω_eisenstein : ℂ := (-1 + Complex.I * Real.sqrt 3) / 2
noncomputable def q_eisenstein_pos : ℂ := (3 + Complex.I * Real.sqrt 3) / 4
noncomputable def q_eisenstein_neg : ℂ := (3 - Complex.I * Real.sqrt 3) / 4

theorem ω_eisenstein_sq_add_add_one : ω_eisenstein ^ 2 + ω_eisenstein + 1 = 0 := by
  unfold ω_eisenstein
  have hsq : ((Real.sqrt 3 : ℂ)) ^ 2 = 3 := by
    norm_cast
    exact Real.sq_sqrt (by norm_num)
  have hI : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination (1 / 4 : ℂ) * (hI * ((Real.sqrt 3 : ℂ)) ^ 2 + (-1) * hsq)

theorem q_eisenstein_pos_eq : (1 - ω_eisenstein ^ 2) / 2 = q_eisenstein_pos := by
  unfold ω_eisenstein q_eisenstein_pos
  have hsq : ((Real.sqrt 3 : ℂ)) ^ 2 = 3 := by
    norm_cast
    exact Real.sq_sqrt (by norm_num)
  have hI : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination -(1 / 8 : ℂ) * (hI * ((Real.sqrt 3 : ℂ)) ^ 2 + (-1) * hsq)

theorem q_eisenstein_neg_eq : (1 - ω_eisenstein) / 2 = q_eisenstein_neg := by
  unfold ω_eisenstein q_eisenstein_neg
  ring

theorem eisenstein_dft_revival_concrete_pos (X : Matrix (Fin 3) (Fin 3) ℂ) :
    (hadamard3 (dft3 ω_eisenstein) X).det = ω_eisenstein ^ 2 * D3_q q_eisenstein_pos X := by
  rw [← q_eisenstein_pos_eq]
  exact eisenstein_dft_revival_pos ω_eisenstein_sq_add_add_one X

theorem eisenstein_dft_revival_concrete_neg (X : Matrix (Fin 3) (Fin 3) ℂ) :
    (hadamard3 (dft3 (ω_eisenstein ^ 2)) X).det = ω_eisenstein * D3_q q_eisenstein_neg X := by
  rw [← q_eisenstein_neg_eq]
  exact eisenstein_dft_revival_neg ω_eisenstein_sq_add_add_one X

/-- **Exact Eisenstein Triad Necessity & Pólya `3 × 3` Obstruction (`Thm. I.2(4)`):**
    If `D₃^{(q)}(X) = c · det₃(C ∘ X)` identically for some `c : ℂ` and phase matrix `C`,
    then `(2q - 1)^3 = -1` (so `q` MUST lie in the exact Eisenstein triad `{0, (3 ± i√3)/4}`).
    In particular, Pólya's `3 × 3` permanent obstruction (`q = 1`) holds immediately since `1 ≠ -1`. -/
theorem hadamard_revival_necessity_fin3 {q c : ℂ} {C : Matrix (Fin 3) (Fin 3) ℂ}
    (h : ∀ X : Matrix (Fin 3) (Fin 3) ℂ, D3_q q X = c * (hadamard3 C X).det) :
    (2 * q - 1) ^ 3 = -1 := by
  have he1 := h (Matrix.of ![![1, 0, 0], ![0, 1, 0], ![0, 0, 1]])
  have he2 := h (Matrix.of ![![0, 1, 0], ![0, 0, 1], ![1, 0, 0]])
  have he3 := h (Matrix.of ![![0, 0, 1], ![1, 0, 0], ![0, 1, 0]])
  have ho1 := h (Matrix.of ![![1, 0, 0], ![0, 0, 1], ![0, 1, 0]])
  have ho2 := h (Matrix.of ![![0, 1, 0], ![1, 0, 0], ![0, 0, 1]])
  have ho3 := h (Matrix.of ![![0, 0, 1], ![0, 1, 0], ![1, 0, 0]])
  simp only [D3_q, E3, O3, hadamard3, Matrix.det_fin_three, Matrix.of_apply,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
    Matrix.tail_cons, mul_zero, zero_mul, mul_one, add_zero,
    zero_add, sub_zero, zero_sub] at he1 he2 he3 ho1 ho2 ho3
  have heven : (1 : ℂ) =
      c ^ 3 * (C 0 0 * C 1 1 * C 2 2 * (C 0 1 * C 1 2 * C 2 0) * (C 0 2 * C 1 0 * C 2 1)) := by
    calc
      (1 : ℂ) = 1 * 1 * 1 := by ring
      _ = (c * (C 0 0 * C 1 1 * C 2 2)) * (c * (C 0 1 * C 1 2 * C 2 0)) *
            (c * (C 0 2 * C 1 0 * C 2 1)) := by rw [← he1, ← he2, ← he3]
      _ = c ^ 3 * (C 0 0 * C 1 1 * C 2 2 * (C 0 1 * C 1 2 * C 2 0) *
            (C 0 2 * C 1 0 * C 2 1)) := by ring
  have hodd : (2 * q - 1) ^ 3 =
      -(c ^ 3 * (C 0 0 * C 1 2 * C 2 1 * (C 0 1 * C 1 0 * C 2 2) * (C 0 2 * C 1 1 * C 2 0))) := by
    calc
      (2 * q - 1) ^ 3 = (2 * q - 1) * (2 * q - 1) * (2 * q - 1) := by ring
      _ = (c * -(C 0 0 * C 1 2 * C 2 1)) * (c * -(C 0 1 * C 1 0 * C 2 2)) *
            (c * -(C 0 2 * C 1 1 * C 2 0)) := by rw [← ho1, ← ho2, ← ho3]
      _ = -(c ^ 3 * (C 0 0 * C 1 2 * C 2 1 * (C 0 1 * C 1 0 * C 2 2) *
            (C 0 2 * C 1 1 * C 2 0))) := by ring
  have hprod :
      C 0 0 * C 1 2 * C 2 1 * (C 0 1 * C 1 0 * C 2 2) * (C 0 2 * C 1 1 * C 2 0) =
      C 0 0 * C 1 1 * C 2 2 * (C 0 1 * C 1 2 * C 2 0) * (C 0 2 * C 1 0 * C 2 1) := by ring
  rw [hprod] at hodd
  rw [hodd, ← heven]

/-- **Pólya's 1913 `3 × 3` Permanent Hadamard Obstruction:**
    There exist no scalar `c : ℂ` and phase matrix `C` with `perm₃(X) = c · det₃(C ∘ X)`. -/
theorem polya_obstruction_perm3 :
    ¬ ∃ (c : ℂ) (C : Matrix (Fin 3) (Fin 3) ℂ),
        ∀ X : Matrix (Fin 3) (Fin 3) ℂ, perm3 X = c * (hadamard3 C X).det := by
  rintro ⟨c, C, h⟩
  have hD : ∀ X : Matrix (Fin 3) (Fin 3) ℂ, D3_q 1 X = c * (hadamard3 C X).det := by
    intro X; rw [D3_q_one]; exact h X
  have hcontra := hadamard_revival_necessity_fin3 hD
  norm_num at hcontra

end DetPermDeformation

end Hyperops.Groups.BooleanComplexity5D
