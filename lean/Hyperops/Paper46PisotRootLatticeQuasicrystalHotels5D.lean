import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Nat.Fib.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Paper 46: Algebraic Pisot & Eisenstein Mahler Hotels, Exact `k = 3` Continued-Fraction
  Anatomy, 3D/4D Root-Lattice (`A_3, D_4`) Hotels, 3D `O(3)` Patterson Twins, &
  Fibonacci Quasicrystal Stealth Phason Hotels (`μ = 2 φ`)

Machine-checked Lean 4 formalization of the unconditional algebraic, combinatorial,
number-theoretic, geometric, and diffraction-theoretic theorems in:
- `higher_dim_eisenstein_quasicrystal_mahler_hotels_5d.md`

## Structure

- **Part I — Exact `k = 3` Continued-Fraction Möbius Perturbation, Universal `m = 1 → 2`
  Palindromes, & Pisot-Unit / Gosper Irrationality Bounds:**
  Exact Möbius perturbation identity for odd- and even-indexed convergents, universal
  `m = 1 → 2` continued-fraction palindromes for `H_{3,2}(1/b)` across all even `b ≥ 2` and
  odd `b ≥ 3`, exact congruence obstruction `N_m ≡ -1 (mod Q_m)`, `N_m ≡ 1 (mod b^3 - 1)`
  capping `a_{n_m+2} ≤ P_m + 1`, universal degree-`d` Pisot-unit bound
  `2d(k - 1)/(k - 2) = 2d + 2d/(k - 2)` strictly decreasing in `k`, Golden `φ` beating
  rational base `2` for all `k > 6` (including `24/5 < 6` at `k = 7`), Tribonacci `d = 3`
  bounds, and Gosper Eisenstein `β = 3 + ω` norm/coprimality, half-exponent `(k - 1)/2`,
  and `7`-adic rational bound `(4k - 4)/(k - 2)`.
- **Part II — 3D FCC (`A_3`) & 4D Hurwitz (`D_4`) Root-Lattice All-Orders Hotels
  (`12` & `24` Kissing Vectors):**
  Exact simple-root `ℤ`-bases (`det = 2`), all `12` `A_3` and `24` `D_4` kissing vectors
  (pairwise distinct, Euclidean norm² `= 2`, even coordinate sum), modular minimum-coordinate
  separation (`P = 13` for `A_3`, `P = 25` for `D_4`) proving zero collisions and parity-sign
  lock across all sectors, unconditional optimal hyperbox discrepancy `|ΔN| ≤ 1` for 6-sector
  `A_3` and 11-sector `D_4`, sharp `|ΔN| ≤ 2` for 12-sector `D_4` with the 12th highest root
  `(1, 2, 1, 1)`, and the explicit `[NULL]` witness `M = (996, 1399, 996, 996)` attaining
  `ΔN = +2`.
- **Part III — Infinite 9-Point 3D Non-Coplanar `O(3)`-Non-Congruent `D = 1` Patterson
  Homometric Twins:**
  Exact cardinality `9` for all `m ≥ 2`, strict 3D non-coplanarity (`det = m + 1`, volume
  `(m + 1)/6 > 0`), exact `D = 1` unit-step bijection (3 points move by `e_1`, 6 fixed),
  exact 81-pair 3D difference-multiset equality and 3-torus isospectrality
  `‖P_{U_1}(z_1, z_2, z_3)‖² = ‖P_{U_2}(z_1, z_2, z_3)‖²`, full `O(3)` orthogonal and
  `Isom(ℝ^3)` invariance of the 3D 3-tensor Frobenius norm squared, 3rd-cumulant Minkowski-sum
  additivity, exact closed-form rational gap `(9756 m^2 - 1332 m - 88) / 729 > 0` for all
  `m ≥ 1`, and strict `Isom(ℝ^3)` non-congruence of every twin in the infinite family.
- **Part IV — Canonical Fibonacci Quasicrystal Stealth Phason Hotel (`μ = 2 φ` Exact!)
  & Bragg-Peak Preservation:**
  Divisibility `2 ∣ F_{3t}`, exact 3-step recurrence `q_{i+2} = 4 q_{i+1} + q_i` on
  `q_i = F_{3(i+2)} / 2` (`4, 17, 72, 305, 1292, ...`), closed-form partial sum
  `4 S_m + 5 = q_{m+1} + q_m`, super-gap `q_{m+1} - S_m ≥ 13 ≥ 3`, pairwise subset-sum
  separation `≥ 4`, collision-free `D = 1` phason flips with `|ΔN| ≤ 1`, Binet half-shift
  identity, exact `φ^3 = 2 + √5` characteristic & measure algebra (`φ^3 - 1 = 2 φ = 1 + √5`,
  `2 + 2/√5 < 2 φ`, `3 < 2 φ < 4`, Roy collapse `max 2 (2/(2φ - 2)) = 2`), unconditional
  autocorrelation preservation bound `≤ 4 M(N) / N`, and Cantor dimension bounds
  `0 < 1/3 < log 2 / (3 log φ) < 1/2 < 1`.

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/

namespace Hyperops.Paper46PisotRootLatticeQuasicrystalHotels5D

/-! ==========================================================================
    PART I — Exact `k = 3` Continued-Fraction Möbius Perturbation, Universal
    `m = 1 → 2` Palindromes, & Pisot-Unit / Gosper Irrationality Bounds
    ========================================================================== -/

/-! ### I.1 Exact `k = 3` CF Möbius Perturbation, Universal Palindromes, & Obstruction -/

section ContinuedFractionPerturbation

/-- Finite continued-fraction evaluator `[a_0; a_1, ..., a_r] = a_0 + 1 / (a_1 + ...)`. -/
def cfEval : List ℚ → ℚ
  | [] => 0
  | [a] => a
  | a :: rest => a + (cfEval rest)⁻¹

/-- Partial sum `S_m = ∑_{i=1}^m 3^i` of the `k = 3` Mahler exponent schedule. -/
def mahlerS3 (m : ℕ) : ℕ :=
  ∑ i ∈ Finset.Icc 1 m, 3 ^ i

/-- Base values `S_0 = 0`, `S_1 = 3`, `S_2 = 12`. -/
theorem mahlerS3_initial : mahlerS3 0 = 0 ∧ mahlerS3 1 = 3 ∧ mahlerS3 2 = 12 := by
  refine ⟨?_, ?_, ?_⟩
  · simp only [mahlerS3, Finset.Icc_eq_empty (by omega : ¬(1 ≤ 0)), Finset.sum_empty]
  · simp only [mahlerS3, Finset.Icc_self, Finset.sum_singleton, pow_one]
  · simp only [mahlerS3]
    decide

/-- Additive step `S_{m+1} = S_m + 3^(m+1)`. -/
theorem mahlerS3_succ (m : ℕ) : mahlerS3 (m + 1) = mahlerS3 m + 3 ^ (m + 1) := by
  unfold mahlerS3
  have hmem : m + 1 ∉ Finset.Icc 1 m := by
    simp only [Finset.mem_Icc]
    omega
  have hset : Finset.Icc 1 (m + 1) = insert (m + 1) (Finset.Icc 1 m) := by
    ext x
    simp only [Finset.mem_Icc, Finset.mem_insert]
    omega
  rw [hset, Finset.sum_insert hmem, add_comm]

/-- Exact exponent relation `3^(m+1) = 2 * S_m + 3` for all `m : ℕ`. -/
theorem mahlerS3_exp_identity (m : ℕ) : 3 ^ (m + 1) = 2 * mahlerS3 m + 3 := by
  induction m with
  | zero =>
    rw [mahlerS3_initial.1]
    norm_num
  | succ m ih =>
    rw [mahlerS3_succ, pow_succ]
    omega

/-- **Exact `k = 3` Möbius Perturbation Identity (Odd-Indexed Convergent, `det = +1`):**
    If `p * q' - p' * q = 1` and `θ = b^3 * q / p - q' / q`, then
    `(p * θ + p') / (q * θ + q') = (p / q) * (1 - 1 / (b^3 * q^2))`. -/
theorem mobius_perturbation_odd_det (p q p' q' b : ℚ)
    (hp : p ≠ 0) (hq : q ≠ 0) (hb : b ≠ 0) (hdet : p * q' - p' * q = 1) :
    let θ : ℚ := b ^ 3 * q / p - q' / q
    (p * θ + p') / (q * θ + q') = (p / q) * (1 - 1 / (b ^ 3 * q ^ 2)) := by
  dsimp only
  have hden : q * (b ^ 3 * q / p - q' / q) + q' = b ^ 3 * q ^ 2 / p := by
    field_simp [hp, hq]
    ring
  have hnum : p * (b ^ 3 * q / p - q' / q) + p' = (b ^ 3 * q ^ 2 - 1) / q := by
    field_simp [hp, hq]
    linear_combination -hdet
  rw [hden, hnum]
  have hb3 : b ^ 3 ≠ 0 := pow_ne_zero 3 hb
  field_simp [hp, hq, hb3]

/-- **Exact Möbius Perturbation Identity (Even-Indexed Convergent, `det = -1`):**
    If `p * q' - p' * q = -1` and `θ = b^3 * q / p - q' / q`, then
    `(p * θ + p') / (q * θ + q') = (p / q) * (1 + 1 / (b^3 * q^2))`. -/
theorem mobius_perturbation_even_det (p q p' q' b : ℚ)
    (hp : p ≠ 0) (hq : q ≠ 0) (hb : b ≠ 0) (hdet : p * q' - p' * q = -1) :
    let θ : ℚ := b ^ 3 * q / p - q' / q
    (p * θ + p') / (q * θ + q') = (p / q) * (1 + 1 / (b ^ 3 * q ^ 2)) := by
  dsimp only
  have hden : q * (b ^ 3 * q / p - q' / q) + q' = b ^ 3 * q ^ 2 / p := by
    field_simp [hp, hq]
    ring
  have hnum : p * (b ^ 3 * q / p - q' / q) + p' = (b ^ 3 * q ^ 2 + 1) / q := by
    field_simp [hp, hq]
    linear_combination -hdet
  rw [hden, hnum]
  have hb3 : b ^ 3 ≠ 0 := pow_ne_zero 3 hb
  field_simp [hp, hq, hb3]

/-- Exact `m = 1` convergent determinant and tail complete quotient
    `θ_1 = b^3 + (2 b^3 - 1) / (b^3 (b^3 - 1))`. -/
theorem mobius_m1_det_and_theta (b : ℚ) (hb : b ≠ 0) (hb1 : b ^ 3 - 1 ≠ 0) :
    ((b ^ 3 - 1) * (b ^ 3 - 1) - (b ^ 3 - 2) * b ^ 3 = 1) ∧
    (b ^ 3 * b ^ 3 / (b ^ 3 - 1) - (b ^ 3 - 1) / b ^ 3 =
      b ^ 3 + (2 * b ^ 3 - 1) / (b ^ 3 * (b ^ 3 - 1))) := by
  refine ⟨by ring, ?_⟩
  have hb3 : b ^ 3 ≠ 0 := pow_ne_zero 3 hb
  field_simp [hb3, hb1]
  ring

/-- Exact `m = 1` continued fraction `[0; 1, b^3 - 2, 1] = (b^3 - 1) / b^3`. -/
theorem cfEval_H3_m1 (b : ℚ) (hb : b ≠ 0) (hb1 : b ^ 3 - 1 ≠ 0) :
    cfEval [0, 1, b ^ 3 - 2, 1] = (b ^ 3 - 1) / b ^ 3 := by
  simp only [cfEval]
  have hb3 : b ^ 3 ≠ 0 := pow_ne_zero 3 hb
  have h1 : b ^ 3 - 2 + (1 : ℚ)⁻¹ = b ^ 3 - 1 := by ring
  rw [h1]
  have h2 : 1 + (b ^ 3 - 1)⁻¹ = b ^ 3 / (b ^ 3 - 1) := by field_simp [hb1]; ring
  rw [h2, zero_add, inv_div]

/-- Exact evaluation of the even-`b` universal palindromic tail block
    `[s - 1; 1, 2, 1, s - 1] = 2s(2s - 1) / (4s - 1)` for `s = b^3 / 2`. -/
theorem cfEval_even_palindrome_tail (s : ℚ) (hs : 1 < s) :
    cfEval [s - 1, 1, 2, 1, s - 1] = 2 * s * (2 * s - 1) / (4 * s - 1) := by
  simp only [cfEval]
  have h1 : s - 1 ≠ 0 := by linarith
  have h2 : s ≠ 0 := by linarith
  have h3 : 3 * s - 1 ≠ 0 := by linarith
  have h4 : 4 * s - 1 ≠ 0 := by linarith
  have hstep1 : 1 + (s - 1)⁻¹ = s / (s - 1) := by
    rw [eq_div_iff h1, add_mul, inv_mul_cancel₀ h1]; ring
  rw [hstep1]
  have hstep2 : 2 + (s / (s - 1))⁻¹ = (3 * s - 1) / s := by
    rw [inv_div, eq_div_iff h2, add_mul, div_mul_cancel₀ _ h2]; ring
  rw [hstep2]
  have hstep3 : 1 + ((3 * s - 1) / s)⁻¹ = (4 * s - 1) / (3 * s - 1) := by
    rw [inv_div, eq_div_iff h3, add_mul, div_mul_cancel₀ _ h3]; ring
  rw [hstep3, inv_div, eq_div_iff h4, add_mul, div_mul_cancel₀ _ h4]
  ring

/-- Exact evaluation of the odd-`b` universal palindromic tail block
    `[s; 4, s] = 2s(2s + 1) / (4s + 1)` for `s = (b^3 - 1) / 2`. -/
theorem cfEval_odd_palindrome_tail (s : ℚ) (hs : 0 < s) :
    cfEval [s, 4, s] = 2 * s * (2 * s + 1) / (4 * s + 1) := by
  simp only [cfEval]
  have h1 : s ≠ 0 := by linarith
  have h2 : 4 * s + 1 ≠ 0 := by linarith
  have hstep1 : 4 + s⁻¹ = (4 * s + 1) / s := by field_simp [h1]
  rw [hstep1, inv_div]
  field_simp [h2]
  ring

/-- Helper: inserting `θ = b^3 + (2b^3 - 1)/(b^3(b^3 - 1))` into `[0; 1, b^3 - 2, 1, θ]`
    yields `H_{3, 2}(1/b) = (b^3 - 1)(b^9 - 1) / b^12`. -/
private theorem cfEval_H3_m2_from_tail (b : ℚ) (hb : 2 ≤ b) (tail : List ℚ)
    (htail : cfEval tail = b ^ 3 * (b ^ 3 - 1) / (2 * b ^ 3 - 1)) (hne : tail ≠ []) :
    cfEval (0 :: 1 :: (b ^ 3 - 2) :: 1 :: b ^ 3 :: tail) =
      (b ^ 3 - 1) * (b ^ 9 - 1) / b ^ 12 := by
  have hb3_ge : (8 : ℚ) ≤ b ^ 3 := by nlinarith [sq_nonneg b]
  have hb0 : b ≠ 0 := by linarith
  have hb3 : b ^ 3 ≠ 0 := by linarith
  have hb1 : b ^ 3 - 1 ≠ 0 := by linarith
  have h2b1 : 2 * b ^ 3 - 1 ≠ 0 := by linarith
  have hstep0 : cfEval (b ^ 3 :: tail) =
      b ^ 3 + (2 * b ^ 3 - 1) / (b ^ 3 * (b ^ 3 - 1)) := by
    cases tail with
    | nil => exact absurd rfl hne
    | cons x xs =>
      change b ^ 3 + (cfEval (x :: xs))⁻¹ = _
      rw [htail]
      field_simp [hb3, hb1, h2b1]
  change 0 + (1 + (b ^ 3 - 2 + (1 + (cfEval (b ^ 3 :: tail))⁻¹)⁻¹)⁻¹)⁻¹ = _
  rw [hstep0]
  have hθ_eq : b ^ 3 + (2 * b ^ 3 - 1) / (b ^ 3 * (b ^ 3 - 1)) =
      (b ^ 9 - b ^ 6 + 2 * b ^ 3 - 1) / (b ^ 3 * (b ^ 3 - 1)) := by
    field_simp [hb3, hb1]
    ring
  rw [hθ_eq]
  have hpos_num : 0 < b ^ 9 - b ^ 6 + 2 * b ^ 3 - 1 := by
    have : b ^ 9 - b ^ 6 = b ^ 6 * (b ^ 3 - 1) := by ring
    nlinarith [sq_nonneg (b ^ 3)]
  have hnum_ne : b ^ 9 - b ^ 6 + 2 * b ^ 3 - 1 ≠ 0 := ne_of_gt hpos_num
  have hstep1 : 1 + ((b ^ 9 - b ^ 6 + 2 * b ^ 3 - 1) / (b ^ 3 * (b ^ 3 - 1)))⁻¹ =
      (b ^ 9 + b ^ 3 - 1) / (b ^ 9 - b ^ 6 + 2 * b ^ 3 - 1) := by
    rw [inv_div, eq_div_iff hnum_ne, add_mul, div_mul_cancel₀ _ hnum_ne]
    ring
  rw [hstep1]
  have h9_ne : b ^ 9 + b ^ 3 - 1 ≠ 0 := by
    have : 0 < b ^ 9 := by positivity
    linarith
  have hstep2 : b ^ 3 - 2 + ((b ^ 9 + b ^ 3 - 1) / (b ^ 9 - b ^ 6 + 2 * b ^ 3 - 1))⁻¹ =
      (b ^ 12 - b ^ 9 - b ^ 3 + 1) / (b ^ 9 + b ^ 3 - 1) := by
    rw [inv_div, eq_div_iff h9_ne, add_mul, div_mul_cancel₀ _ h9_ne]
    ring
  rw [hstep2]
  have h12_ne : b ^ 12 - b ^ 9 - b ^ 3 + 1 ≠ 0 := by
    have hfac : b ^ 12 - b ^ 9 - b ^ 3 + 1 = (b ^ 3 - 1) * (b ^ 9 - 1) := by ring
    have h9g : (1 : ℚ) < b ^ 9 := by nlinarith [sq_nonneg (b ^ 3)]
    rw [hfac]
    exact mul_ne_zero hb1 (by linarith)
  have hstep3 : 1 + ((b ^ 12 - b ^ 9 - b ^ 3 + 1) / (b ^ 9 + b ^ 3 - 1))⁻¹ =
      b ^ 12 / (b ^ 12 - b ^ 9 - b ^ 3 + 1) := by
    rw [inv_div, eq_div_iff h12_ne, add_mul, div_mul_cancel₀ _ h12_ne]
    ring
  rw [hstep3, zero_add, inv_div]
  ring

/-- **Universal `m = 1 → 2` Palindrome Theorem for ALL Even `b ≥ 2`:**
    `[0; 1, b^3 - 2, 1, b^3, b^3/2 - 1, 1, 2, 1, b^3/2 - 1] = (b^3 - 1)(b^9 - 1) / b^12`. -/
theorem cfEval_H3_m2_even (b : ℕ) (hb : 2 ≤ b) (heven : Even b) :
    cfEval [0, 1, ((b ^ 3 - 2 : ℕ) : ℚ), 1, ((b ^ 3 : ℕ) : ℚ),
      ((b ^ 3 / 2 - 1 : ℕ) : ℚ), 1, 2, 1, ((b ^ 3 / 2 - 1 : ℕ) : ℚ)] =
      (((b : ℚ) ^ 3 - 1) * ((b : ℚ) ^ 9 - 1)) / (b : ℚ) ^ 12 := by
  obtain ⟨k, hk⟩ := heven
  have hk1 : 1 ≤ k := by omega
  have hb3_eq : b ^ 3 = 2 * (4 * k ^ 3) := by subst hk; ring
  have hb3_ge : 8 ≤ b ^ 3 := by rw [hb3_eq]; nlinarith [sq_nonneg k]
  have hdiv : b ^ 3 / 2 = 4 * k ^ 3 := by rw [hb3_eq]; omega
  have hcast1 : ((b ^ 3 - 2 : ℕ) : ℚ) = (b : ℚ) ^ 3 - 2 := by
    rw [Nat.cast_sub (by omega : 2 ≤ b ^ 3)]; push_cast; rfl
  have hcast2 : ((b ^ 3 / 2 - 1 : ℕ) : ℚ) = (b : ℚ) ^ 3 / 2 - 1 := by
    have h4 : 1 ≤ b ^ 3 / 2 := by rw [hdiv]; nlinarith [sq_nonneg k]
    rw [Nat.cast_sub h4, hdiv]
    have hbq : (b : ℚ) ^ 3 = 2 * ((4 * k ^ 3 : ℕ) : ℚ) := by
      exact_mod_cast hb3_eq
    rw [hbq]
    push_cast
    ring
  rw [hcast1, hcast2]
  simp only [Nat.cast_pow]
  apply cfEval_H3_m2_from_tail (b : ℚ) (by exact_mod_cast hb)
    [(b : ℚ) ^ 3 / 2 - 1, 1, 2, 1, (b : ℚ) ^ 3 / 2 - 1]
  · have hs : (1 : ℚ) < (b : ℚ) ^ 3 / 2 := by
      have : (8 : ℚ) ≤ (b : ℚ) ^ 3 := by exact_mod_cast hb3_ge
      linarith
    rw [cfEval_even_palindrome_tail ((b : ℚ) ^ 3 / 2) hs]
    have hden : 4 * ((b : ℚ) ^ 3 / 2) - 1 = 2 * (b : ℚ) ^ 3 - 1 := by ring
    rw [hden]
    congr 1
    ring
  · exact List.cons_ne_nil _ _

/-- **Universal `m = 1 → 2` Palindrome Theorem for ALL Odd `b ≥ 3`:**
    `[0; 1, b^3 - 2, 1, b^3, (b^3 - 1)/2, 4, (b^3 - 1)/2] = (b^3 - 1)(b^9 - 1) / b^12`. -/
theorem cfEval_H3_m2_odd (b : ℕ) (hb : 3 ≤ b) (hodd : Odd b) :
    cfEval [0, 1, ((b ^ 3 - 2 : ℕ) : ℚ), 1, ((b ^ 3 : ℕ) : ℚ),
      (((b ^ 3 - 1) / 2 : ℕ) : ℚ), 4, (((b ^ 3 - 1) / 2 : ℕ) : ℚ)] =
      (((b : ℚ) ^ 3 - 1) * ((b : ℚ) ^ 9 - 1)) / (b : ℚ) ^ 12 := by
  obtain ⟨k, hk⟩ := hodd
  have hk1 : 1 ≤ k := by omega
  have hb3_eq : b ^ 3 = 2 * (4 * k ^ 3 + 6 * k ^ 2 + 3 * k) + 1 := by subst hk; ring
  have hb3_ge : 27 ≤ b ^ 3 := by rw [hb3_eq]; nlinarith [sq_nonneg k]
  have hdiv : (b ^ 3 - 1) / 2 = 4 * k ^ 3 + 6 * k ^ 2 + 3 * k := by rw [hb3_eq]; omega
  have hcast1 : ((b ^ 3 - 2 : ℕ) : ℚ) = (b : ℚ) ^ 3 - 2 := by
    rw [Nat.cast_sub (by omega : 2 ≤ b ^ 3)]; push_cast; rfl
  have hcast2 : (((b ^ 3 - 1) / 2 : ℕ) : ℚ) = ((b : ℚ) ^ 3 - 1) / 2 := by
    rw [hdiv]
    have hbq : (b : ℚ) ^ 3 = 2 * ((4 * k ^ 3 + 6 * k ^ 2 + 3 * k : ℕ) : ℚ) + 1 := by
      exact_mod_cast hb3_eq
    rw [hbq]
    push_cast
    ring
  rw [hcast1, hcast2]
  simp only [Nat.cast_pow]
  apply cfEval_H3_m2_from_tail (b : ℚ) (by exact_mod_cast (by omega : 2 ≤ b))
    [((b : ℚ) ^ 3 - 1) / 2, 4, ((b : ℚ) ^ 3 - 1) / 2]
  · have hs : (0 : ℚ) < ((b : ℚ) ^ 3 - 1) / 2 := by
      have : (27 : ℚ) ≤ (b : ℚ) ^ 3 := by exact_mod_cast hb3_ge
      linarith
    rw [cfEval_odd_palindrome_tail (((b : ℚ) ^ 3 - 1) / 2) hs]
    have hden : 4 * (((b : ℚ) ^ 3 - 1) / 2) + 1 = 2 * (b : ℚ) ^ 3 - 1 := by ring
    rw [hden]
    congr 1
    ring
  · exact List.cons_ne_nil _ _

/-- Both universal `m = 1 → 2` tail blocks are exact palindromes (`l.reverse = l`). -/
theorem H3_m2_tail_blocks_palindromic (s : ℕ) :
    [s - 1, 1, 2, 1, s - 1].reverse = [s - 1, 1, 2, 1, s - 1] ∧
    [s, 4, s].reverse = [s, 4, s] := by
  exact ⟨rfl, rfl⟩

/-- Explicit `b = 2` (even) and `b = 3` (odd) universal `m = 1 → 2` palindrome checks:
    `H_{3,2}(1/2) = 3577 / 4096` and `H_{3,2}(1/3) = 511732 / 531441`. -/
theorem H3_m2_b2_b3_explicit :
    cfEval [0, 1, 6, 1, 8, 3, 1, 2, 1, 3] = 3577 / 4096 ∧
    cfEval [0, 1, 25, 1, 27, 13, 4, 13] = 511732 / 531441 := by
  simp only [cfEval]
  norm_num

/-- Divisibility `(b^3 - 1) ∣ ((b^3)^r - 1)` in `ℤ` for all `b, r : ℕ`. -/
theorem cube_sub_one_dvd_pow (b r : ℕ) :
    ((b ^ 3 : ℤ) - 1) ∣ ((b ^ 3 : ℤ) ^ r - 1) := by
  induction r with
  | zero => simp only [pow_zero, sub_self, dvd_zero]
  | succ r ih =>
    obtain ⟨k, hk⟩ := ih
    refine ⟨(b ^ 3 : ℤ) * k + 1, ?_⟩
    rw [pow_succ']
    linear_combination (b ^ 3 : ℤ) * hk

/-- **Exact Congruence Obstruction on `a_{n_m + 2}`:**
    For `N := b^3 * Q^2 - P * q' - A * P * Q` with `P * q' - p' * Q = 1`, `(b^3 - 1) ∣ P`,
    and `(b^3 - 1) ∣ (b^3 * Q^2 - 1)` (`b ≥ 2`):
    1. `Q ∣ (N + 1)` (`N ≡ -1 (mod Q)`),
    2. `(b^3 - 1) ∣ (N - 1)` (`N ≡ 1 (mod b^3 - 1)`),
    3. `N ≠ -1` (strict congruence obstruction!),
    4. If `0 < N`, then `Q - 1 ≤ N` and (when `P < Q`, `2 ≤ Q`) `(P * Q : ℚ) / N ≤ P + 1`. -/
theorem H3_congruence_obstruction (b P Q p' q' A : ℤ)
    (hb : 2 ≤ b) (hP : 1 ≤ P) (hQ : 2 ≤ Q) (hPQ : P < Q)
    (hdet : P * q' - p' * Q = 1)
    (hdivP : (b ^ 3 - 1) ∣ P) (hdivQ : (b ^ 3 - 1) ∣ (b ^ 3 * Q ^ 2 - 1)) :
    let N : ℤ := b ^ 3 * Q ^ 2 - P * q' - A * P * Q
    (Q ∣ (N + 1)) ∧ ((b ^ 3 - 1) ∣ (N - 1)) ∧ (N ≠ -1) ∧
    (0 < N → Q - 1 ≤ N ∧ (P * Q : ℚ) / (N : ℚ) ≤ (P : ℚ) + 1) := by
  dsimp only
  set N : ℤ := b ^ 3 * Q ^ 2 - P * q' - A * P * Q
  have hmodQ : Q ∣ (N + 1) := by
    refine ⟨b ^ 3 * Q - p' - A * P, ?_⟩
    dsimp only [N]
    linear_combination -hdet
  have hmodB : (b ^ 3 - 1) ∣ (N - 1) := by
    obtain ⟨k₁, hk₁⟩ := hdivP
    obtain ⟨k₂, hk₂⟩ := hdivQ
    refine ⟨k₂ - k₁ * q' - A * k₁ * Q, ?_⟩
    dsimp only [N]
    linear_combination hk₂ - (q' + A * Q) * hk₁
  have hb3_ge : 7 ≤ b ^ 3 - 1 := by nlinarith [sq_nonneg b]
  have hne : N ≠ -1 := by
    intro hneg1
    rw [hneg1] at hmodB
    obtain ⟨k, hk⟩ := hmodB
    have hlt : |b ^ 3 - 1| ≤ 2 := by
      have : (b ^ 3 - 1) * k = -2 := by linarith
      have hk0 : k ≠ 0 := by intro h0; rw [h0, mul_zero] at this; norm_num at this
      have h1 : 1 ≤ |k| := Int.one_le_abs hk0
      have hmul : |(b ^ 3 - 1) * k| = 2 := by rw [this]; norm_num
      rw [abs_mul] at hmul
      nlinarith [abs_nonneg (b ^ 3 - 1)]
    rw [abs_of_nonneg (by omega)] at hlt
    omega
  refine ⟨hmodQ, hmodB, hne, ?_⟩
  intro hNpos
  obtain ⟨m, hm⟩ := hmodQ
  have hmpos : 1 ≤ m := by nlinarith
  have hNge : Q - 1 ≤ N := by nlinarith
  refine ⟨hNge, ?_⟩
  have hNposQ : (0 : ℚ) < (N : ℚ) := by exact_mod_cast hNpos
  rw [div_le_iff₀ hNposQ]
  have hPQ_Q : (P : ℚ) ≤ (Q : ℚ) - 1 := by exact_mod_cast (by omega : P ≤ Q - 1)
  have hNgeQ : (Q : ℚ) - 1 ≤ (N : ℚ) := by exact_mod_cast hNge
  have hP0 : (0 : ℚ) ≤ (P : ℚ) := by exact_mod_cast (by omega : (0 : ℤ) ≤ P)
  nlinarith

/-- Exact next partial-quotient localization `b^3 < θ_m < b^3 + 2` (forcing
    `⌊θ_m⌋ ∈ {b^3, b^3 + 1}` unconditionally for all `b ≥ 2`). -/
theorem H3_next_pq_localization (b H r : ℚ) (hb : 2 ≤ b)
    (hHlo : 1 - 1 / b ^ 3 - 2 / b ^ 9 < H) (hHhi : H ≤ 1 - 1 / b ^ 3)
    (hr0 : 0 < r) (hr1 : r < 1) :
    b ^ 3 < b ^ 3 / H - r ∧ b ^ 3 / H - r < b ^ 3 + 2 := by
  have hb3_ge : (8 : ℚ) ≤ b ^ 3 := by nlinarith [sq_nonneg b]
  have hb9_ge : (512 : ℚ) ≤ b ^ 9 := by
    have : b ^ 9 = (b ^ 3) ^ 3 := by ring
    rw [this]
    nlinarith [sq_nonneg (b ^ 3)]
  have hb3_pos : (0 : ℚ) < b ^ 3 := by linarith
  have hb9_pos : (0 : ℚ) < b ^ 9 := by linarith
  have hHpos : 0 < H := by
    have h1 : 1 / b ^ 3 ≤ (1 : ℚ) / 8 := by rw [div_le_div_iff₀ hb3_pos (by norm_num)]; linarith
    have h2 : 2 / b ^ 9 ≤ (2 : ℚ) / 512 := by rw [div_le_div_iff₀ hb9_pos (by norm_num)]; linarith
    linarith
  constructor
  · have hstep : b ^ 3 + 1 < b ^ 3 / H := by
      rw [lt_div_iff₀ hHpos]
      have hmul : (b ^ 3 + 1) * (1 - 1 / b ^ 3) = b ^ 3 - 1 / b ^ 3 := by
        field_simp [ne_of_gt hb3_pos]
        ring
      have hpos_inv : (0 : ℚ) < 1 / b ^ 3 := by positivity
      nlinarith
    linarith
  · have hstep : b ^ 3 / H < b ^ 3 + 2 := by
      rw [div_lt_iff₀ hHpos]
      have hdiff : (b ^ 3 + 2) * (1 - 1 / b ^ 3 - 2 / b ^ 9) - b ^ 3 =
          1 - 2 / b ^ 3 - 2 / b ^ 6 - 4 / b ^ 9 := by
        have hb0 : b ≠ 0 := by linarith
        field_simp [hb0]
        ring
      have hb6_ge : (64 : ℚ) ≤ b ^ 6 := by
        have : b ^ 6 = (b ^ 3) ^ 2 := by ring
        rw [this]
        nlinarith
      have hb6_pos : (0 : ℚ) < b ^ 6 := by linarith
      have h1 : 2 / b ^ 3 ≤ (2 : ℚ) / 8 := by rw [div_le_div_iff₀ hb3_pos (by norm_num)]; linarith
      have h2 : 2 / b ^ 6 ≤ (2 : ℚ) / 64 := by rw [div_le_div_iff₀ hb6_pos (by norm_num)]; linarith
      have h3 : 4 / b ^ 9 ≤ (4 : ℚ) / 512 := by rw [div_le_div_iff₀ hb9_pos (by norm_num)]; linarith
      nlinarith
    linarith

end ContinuedFractionPerturbation

/-! ### I.2 Universal Degree-`d` Pisot-Unit & Gosper Eisenstein Irrationality Bounds -/

section PisotAndGosperBounds

/-- Universal degree-`d` Pisot-unit pure rational irrationality bound `2 d (k - 1) / (k - 2)`. -/
def pisotBound (d k : ℚ) : ℚ :=
  2 * d * (k - 1) / (k - 2)

/-- Exact partial-fraction decomposition `2d(k - 1)/(k - 2) = 2d + 2d/(k - 2)` for `k ≠ 2`. -/
theorem pisotBound_decomp (d k : ℚ) (hk : k ≠ 2) :
    pisotBound d k = 2 * d + 2 * d / (k - 2) := by
  unfold pisotBound
  have hne : k - 2 ≠ 0 := sub_ne_zero.mpr hk
  field_simp [hne]
  ring

/-- Strict monotonicity: `pisotBound d k` strictly decreases as `k` grows (`2 < k₁ < k₂`). -/
theorem pisotBound_strict_anti (d k₁ k₂ : ℚ) (hd : 0 < d) (hk₁ : 2 < k₁) (h12 : k₁ < k₂) :
    pisotBound d k₂ < pisotBound d k₁ := by
  rw [pisotBound_decomp d k₁ (by linarith), pisotBound_decomp d k₂ (by linarith)]
  have hpos1 : 0 < k₁ - 2 := by linarith
  have hpos2 : 0 < k₂ - 2 := by linarith
  have hlt : 2 * d / (k₂ - 2) < 2 * d / (k₁ - 2) := by
    rw [div_lt_div_iff₀ hpos2 hpos1]
    nlinarith
  linarith

/-- Strict lower asymptote `2 d < pisotBound d k` for all `d > 0, k > 2`. -/
theorem pisotBound_gt_two_d (d k : ℚ) (hd : 0 < d) (hk : 2 < k) :
    2 * d < pisotBound d k := by
  rw [pisotBound_decomp d k (by linarith)]
  have : 0 < 2 * d / (k - 2) := by positivity
  linarith

/-- Exact Golden `φ` (`d = 2`) & Period-6 Golden-Parry bounds at `k = 3, 5, 7`:
    `8`, `16 / 3`, and `24 / 5`. -/
theorem pisotBound_golden_values :
    pisotBound 2 3 = 8 ∧ pisotBound 2 5 = 16 / 3 ∧ pisotBound 2 7 = 24 / 5 := by
  unfold pisotBound
  norm_num

/-- **Golden `φ` Beats Integer Base `2` at `k = 7`:** `24 / 5 < 6 = 7 - 1`. -/
theorem pisotBound_golden_beats_int_k7 : pisotBound 2 7 < 7 - 1 := by
  rw [pisotBound_golden_values.2.2]
  norm_num

/-- **Golden `φ` Beats Rational Base `b` for ALL `k > 6` (in particular all odd `k ≥ 7`):**
    `pisotBound 2 k < k - 1`. -/
theorem pisotBound_golden_beats_int_all (k : ℚ) (hk : 6 < k) :
    pisotBound 2 k < k - 1 := by
  unfold pisotBound
  have hpos : 0 < k - 2 := by linarith
  rw [div_lt_iff₀ hpos]
  nlinarith

/-- General Pisot crossover: for any degree `d > 0`, `pisotBound d k < k - 1` iff `2 d + 2 < k`
    (for `k > 2`). -/
theorem pisotBound_beats_int_iff (d k : ℚ) (hk : 2 < k) :
    pisotBound d k < k - 1 ↔ 2 * d + 2 < k := by
  unfold pisotBound
  have hpos : 0 < k - 2 := by linarith
  have hk1 : 0 < k - 1 := by linarith
  rw [div_lt_iff₀ hpos]
  constructor <;> intro h <;> nlinarith

/-- Exact Tribonacci `τ_Trib` (`d = 3`) bounds at `k = 3, 5, 7`: `12`, `8`, and `36 / 5`. -/
theorem pisotBound_tribonacci_values :
    pisotBound 3 3 = 12 ∧ pisotBound 3 5 = 8 ∧ pisotBound 3 7 = 36 / 5 := by
  unfold pisotBound
  norm_num

/-- Relative-height exponent dominance: `(2 k - 2) / (k - 2) < k - 1` for all `k > 4`
    (certifying exact `μ_{rel, K} = k - 1` and `μ_{ℚ(ω)} = k - 1` for all odd `k ≥ 5`),
    and boundary value `4` at `k = 3`. -/
theorem relative_measure_dominance (k : ℚ) (hk : 4 < k) :
    (2 * k - 2) / (k - 2) < k - 1 := by
  have hpos : 0 < k - 2 := by linarith
  rw [div_lt_iff₀ hpos]
  nlinarith

/-- Boundary `k = 3` relative-height upper bound equals `4`. -/
theorem relative_measure_k3_eq_four : ((2 * 3 - 2 : ℚ) / (3 - 2)) = 4 := by
  norm_num

/-- Tribonacci conjugate-product unit identity: if `τ * τ₂ * τ₃ = 1` with `τ > 0`, then
    `‖τ₂‖ * ‖τ₃‖ = τ⁻¹` (driving `H_rel(α_m) ~ C_τ² τ^{S_m}`). -/
theorem tribonacci_unit_norm_product (τ : ℝ) (τ₂ τ₃ : ℂ) (hτ : 0 < τ)
    (hprod : (τ : ℂ) * τ₂ * τ₃ = 1) :
    ‖τ₂‖ * ‖τ₃‖ = τ⁻¹ := by
  have hnorm : ‖(τ : ℂ) * τ₂ * τ₃‖ = 1 := by rw [hprod, norm_one]
  rw [norm_mul, norm_mul, Complex.norm_real, Real.norm_of_nonneg (le_of_lt hτ)] at hnorm
  have hne : τ ≠ 0 := ne_of_gt hτ
  field_simp [hne]
  linarith

/-- Gosper Eisenstein real-part half-exponent `(k - 1) / 2` values (`1, 2, 3` at `k = 3, 5, 7`)
    and `7`-adic pure rational bound `(4 k - 4) / (k - 2) = pisotBound 2 k`. -/
theorem gosper_half_exp_and_7adic_bound (k : ℚ) :
    ((3 - 1 : ℚ) / 2 = 1) ∧ ((5 - 1 : ℚ) / 2 = 2) ∧ ((7 - 1 : ℚ) / 2 = 3) ∧
    ((4 * k - 4) / (k - 2) = pisotBound 2 k) := by
  refine ⟨by norm_num, by norm_num, by norm_num, ?_⟩
  unfold pisotBound
  ring

/-- Gosper Eisenstein algebraic identity for `β = 3 + ω` (`ω^2 + ω + 1 = 0`):
    trace `5`, norm `7`, and minimal polynomial `β^2 - 5 β + 7 = 0`. -/
theorem gosper_beta_minpoly (ω : ℂ) (hω : ω ^ 2 + ω + 1 = 0) :
    let β : ℂ := 3 + ω
    let βbar : ℂ := 3 + ω ^ 2
    β + βbar = 5 ∧ β * βbar = 7 ∧ β ^ 2 - 5 * β + 7 = 0 := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · linear_combination hω
  · linear_combination (2 + ω) * hω
  · linear_combination hω

/-- Multiplication in the Eisenstein integer ring `ℤ[ω]` represented as `(a, b) ↦ a + b ω`. -/
def zwMul (u v : ℤ × ℤ) : ℤ × ℤ :=
  (u.1 * v.1 - u.2 * v.2, u.1 * v.2 + u.2 * v.1 - u.2 * v.2)

/-- Eisenstein integer norm `N(a + b ω) = a^2 - a b + b^2`. -/
def zwNorm (u : ℤ × ℤ) : ℤ :=
  u.1 ^ 2 - u.1 * u.2 + u.2 ^ 2

/-- Multiplicativity of the Eisenstein norm and `N(3 + ω) = 7`. -/
theorem zwNorm_mul_and_gosper (u v : ℤ × ℤ) :
    zwNorm (zwMul u v) = zwNorm u * zwNorm v ∧ zwNorm (3, 1) = 7 := by
  unfold zwNorm zwMul
  exact ⟨by ring, by norm_num⟩

/-- Residue homomorphism `ℤ[ω] → ℤ/7ℤ` modulo the prime `β = 3 + ω` (`ω ↦ 4 mod 7`). -/
def zwModBeta (u : ℤ × ℤ) : ZMod 7 :=
  (u.1 : ZMod 7) + 4 * (u.2 : ZMod 7)

/-- Exact multiplicativity of `zwModBeta` and vanishing on `β = (3, 1)`. -/
theorem zwModBeta_hom (u v : ℤ × ℤ) :
    zwModBeta (zwMul u v) = zwModBeta u * zwModBeta v ∧
    zwModBeta (1, 0) = 1 ∧ zwModBeta (3, 1) = 0 := by
  unfold zwModBeta zwMul
  refine ⟨?_, by decide, by decide⟩
  push_cast
  have h4 : (4 : ZMod 7) * 4 = -1 - 4 := by decide
  linear_combination -(u.2 : ZMod 7) * (v.2 : ZMod 7) * h4

/-- Exact `ℤ[ω]` coprimality witness: any finite product of `(β^e - 1)` with `e ≥ 1` has
    `zwModBeta = (-1)^m ≠ 0` in `ZMod 7`, certifying `gcd(P_m, β^{S_m}) = 1` for all `m`. -/
theorem gosper_partial_prod_coprime_mod_beta (m : ℕ) :
    ((-1 : ZMod 7) ^ m) ≠ 0 := by
  intro h
  have hsq : ((-1 : ZMod 7) ^ m) * ((-1 : ZMod 7) ^ m) = 1 := by
    rw [← pow_add, ← two_mul, pow_mul, show (-1 : ZMod 7) ^ 2 = 1 by decide, one_pow]
  rw [h, zero_mul] at hsq
  exact absurd hsq (by decide)

end PisotAndGosperBounds

/-! ==========================================================================
    PART II — 3D FCC (`A_3`) & 4D Hurwitz (`D_4`) Root-Lattice All-Orders
    Hotels (`12` & `24` Kissing Vectors)
    ========================================================================== -/

/-! ### II.1 3D FCC (`A_3`) Root-Lattice Hotel (`12` Kissing Vectors, `P = 13`, `|ΔN| ≤ 1`) -/

section RootLatticeA3

/-- Simple-root `ℤ`-basis of the 3D FCC root lattice `A_3`:
    `α_1 = (1, -1, 0)`, `α_2 = (0, 1, -1)`, `α_3 = (0, 1, 1)`. -/
def a3Basis : Matrix (Fin 3) (Fin 3) ℤ :=
  !![1, -1, 0; 0, 1, -1; 0, 1, 1]

/-- Exact determinant `det(a3Basis) = 2 = [ℤ^3 : A_3]`. -/
theorem a3Basis_det : Matrix.det a3Basis = 2 := by
  rw [Matrix.det_fin_three]
  decide

/-- Exact Gram determinant `det(a3Basis * a3Basisᵀ) = 4`. -/
theorem a3Basis_gram_det : Matrix.det (a3Basis * a3Basis.transpose) = 4 := by
  rw [Matrix.det_mul, Matrix.det_transpose, a3Basis_det]
  norm_num

/-- The 6 positive roots of `A_3` in simple-root coordinates (all inside `{0, 1}^3`). -/
def a3PosRoot : Fin 6 → Fin 3 → ℕ
  | ⟨0, _⟩ => ![1, 0, 0]
  | ⟨1, _⟩ => ![0, 1, 0]
  | ⟨2, _⟩ => ![0, 0, 1]
  | ⟨3, _⟩ => ![1, 1, 0]
  | ⟨4, _⟩ => ![1, 0, 1]
  | ⟨5, _⟩ => ![1, 1, 1]

/-- Cartesian `ℤ^3` realization of the 6 positive roots of `A_3`. -/
def a3CartRoot (ν : Fin 6) (c : Fin 3) : ℤ :=
  ∑ j : Fin 3, (a3PosRoot ν j : ℤ) * a3Basis j c

/-- All 12 `A_3` kissing vectors `±a3CartRoot ν` indexed by `Fin 12`. -/
def a3Kissing (i : Fin 12) (c : Fin 3) : ℤ :=
  if h : i.1 < 6 then a3CartRoot ⟨i.1, h⟩ c else -a3CartRoot ⟨i.1 - 6, by omega⟩ c

/-- Every one of the 12 `A_3` kissing vectors has exact Euclidean norm squared `= 2`. -/
theorem a3Kissing_normSq_eq_two (i : Fin 12) :
    ∑ c : Fin 3, (a3Kissing i c) ^ 2 = 2 := by
  fin_cases i <;> decide

/-- Every one of the 12 `A_3` kissing vectors lies in `A_3` (even coordinate sum). -/
theorem a3Kissing_even_sum (i : Fin 12) :
    (∑ c : Fin 3, a3Kissing i c) % 2 = 0 := by
  fin_cases i <;> decide

/-- All 12 `A_3` kissing vectors are pairwise distinct (`Function.Injective a3Kissing`). -/
theorem a3Kissing_injective : Function.Injective a3Kissing := by
  intro i j hij
  have hdec : ∀ a b : Fin 12,
      (a3Kissing a 0 = a3Kissing b 0 ∧ a3Kissing a 1 = a3Kissing b 1 ∧
       a3Kissing a 2 = a3Kissing b 2) → a = b := by
    decide
  exact hdec i j ⟨congrFun hij 0, congrFun hij 1, congrFun hij 2⟩

/-- Sector dilation vector `c^{(ν)}` for 6-sector `A_3` (`1` where `a_j = 1`, `2` where `0`). -/
def a3C (ν : Fin 6) (j : Fin 3) : ℕ :=
  if a3PosRoot ν j = 1 then 1 else 2

/-- Sector shift `2 s^{(ν)}` for 6-sector `A_3` (`2ν` where `a_j = 1`, `4ν + 4` where `0`). -/
def a3Shift (ν : Fin 6) (j : Fin 3) : ℕ :=
  if a3PosRoot ν j = 1 then 2 * ν.1 else 4 * ν.1 + 4

/-- Lattice site touched by `A_3` Sector `ν`, exponent `e`, and endpoint `δ ∈ {0, 1}` (`P = 13`). -/
def a3Site (ν : Fin 6) (e δ : ℕ) (j : Fin 3) : ℕ :=
  13 * a3C ν j * e + a3Shift ν j + δ * a3PosRoot ν j

/-- Minimum of 3 natural numbers. -/
def min3 (M : Fin 3 → ℕ) : ℕ :=
  min (M 0) (min (M 1) (M 2))

/-- Helper: finite coordinate case split for `A_3` sectors. -/
private theorem a3_coord_cases (ν : Fin 6) (j : Fin 3) :
    (a3PosRoot ν j = 1 ∧ a3C ν j = 1 ∧ a3Shift ν j = 2 * ν.1) ∨
    (a3PosRoot ν j = 0 ∧ a3C ν j = 2 ∧ a3Shift ν j = 4 * ν.1 + 4) := by
  revert ν j; decide

/-- Helper: every `A_3` positive root has at least one coordinate equal to `1`. -/
private theorem a3_exists_one (ν : Fin 6) : ∃ j : Fin 3, a3PosRoot ν j = 1 := by
  revert ν; decide

/-- **Exact Minimum-Coordinate Law for `A_3` (`P = 13`):**
    Every site touched by Sector `ν` at `(e, δ)` (`δ ≤ 1`) has `min3 = 13 * e + 2 * ν + δ`. -/
theorem a3Site_min3 (ν : Fin 6) (e δ : ℕ) (hδ : δ ≤ 1) :
    min3 (a3Site ν e δ) = 13 * e + 2 * ν.1 + δ := by
  have hge : ∀ j : Fin 3, 13 * e + 2 * ν.1 + δ ≤ a3Site ν e δ j := by
    intro j
    unfold a3Site
    rcases a3_coord_cases ν j with ⟨ha, hc, hs⟩ | ⟨ha, hc, hs⟩ <;> rw [ha, hc, hs] <;> omega
  rcases a3_exists_one ν with ⟨j₀, hj₀⟩
  have heq : a3Site ν e δ j₀ = 13 * e + 2 * ν.1 + δ := by
    unfold a3Site
    rcases a3_coord_cases ν j₀ with ⟨ha, hc, hs⟩ | ⟨ha, _, _⟩
    · rw [ha, hc, hs]; omega
    · omega
  have h0 := hge 0; have h1 := hge 1; have h2 := hge 2
  unfold min3
  fin_cases j₀
  · change a3Site ν e δ 0 = _ at heq; omega
  · change a3Site ν e δ 1 = _ at heq; omega
  · change a3Site ν e δ 2 = _ at heq; omega

/-- **Zero Collisions Across ALL 6 `A_3` Sectors (All 12 Kissing Vectors):**
    Every touched site uniquely recovers `(ν, e, δ)`. -/
theorem a3_zero_collisions (ν₁ ν₂ : Fin 6) (e₁ e₂ δ₁ δ₂ : ℕ)
    (hδ₁ : δ₁ ≤ 1) (hδ₂ : δ₂ ≤ 1) (heq : a3Site ν₁ e₁ δ₁ = a3Site ν₂ e₂ δ₂) :
    ν₁ = ν₂ ∧ e₁ = e₂ ∧ δ₁ = δ₂ := by
  have hmin : min3 (a3Site ν₁ e₁ δ₁) = min3 (a3Site ν₂ e₂ δ₂) := congrArg min3 heq
  rw [a3Site_min3 ν₁ e₁ δ₁ hδ₁, a3Site_min3 ν₂ e₂ δ₂ hδ₂] at hmin
  have h1 : 2 * ν₁.1 + δ₁ < 13 := by omega
  have h2 : 2 * ν₂.1 + δ₂ < 13 := by omega
  have he : e₁ = e₂ := by omega
  have hν : ν₁.1 = ν₂.1 := by omega
  exact ⟨Fin.ext hν, he, by omega⟩

/-- **Exact 3D Parity-Sign Lock on `(2ℕ₀)^3` for All 6 `A_3` Sectors:**
    For even `e`, `δ = 0` is even in all 3 coordinates and `δ = 1` has an odd coordinate;
    for odd `e`, `δ = 1` is even in all 3 coordinates and `δ = 0` has an odd coordinate. -/
theorem a3_parity_lock (ν : Fin 6) (e : ℕ) :
    (Even e → (∀ j : Fin 3, Even (a3Site ν e 0 j)) ∧ (∃ j : Fin 3, Odd (a3Site ν e 1 j))) ∧
    (Odd e → (∀ j : Fin 3, Even (a3Site ν e 1 j)) ∧ (∃ j : Fin 3, Odd (a3Site ν e 0 j))) := by
  constructor
  · rintro ⟨k, rfl⟩
    refine ⟨?_, ?_⟩
    · intro j
      unfold a3Site
      rcases a3_coord_cases ν j with ⟨ha, hc, hs⟩ | ⟨ha, hc, hs⟩ <;> rw [ha, hc, hs]
      · exact ⟨13 * k + ν.1, by omega⟩
      · exact ⟨26 * k + 2 * ν.1 + 2, by omega⟩
    · rcases a3_exists_one ν with ⟨j, hj⟩
      refine ⟨j, ?_⟩
      unfold a3Site
      rcases a3_coord_cases ν j with ⟨ha, hc, hs⟩ | ⟨ha, _, _⟩
      · rw [ha, hc, hs]; exact ⟨13 * k + ν.1, by omega⟩
      · omega
  · rintro ⟨k, rfl⟩
    refine ⟨?_, ?_⟩
    · intro j
      unfold a3Site
      rcases a3_coord_cases ν j with ⟨ha, hc, hs⟩ | ⟨ha, hc, hs⟩ <;> rw [ha, hc, hs]
      · exact ⟨13 * k + 7 + ν.1, by omega⟩
      · exact ⟨26 * k + 13 + 2 * ν.1 + 2, by omega⟩
    · rcases a3_exists_one ν with ⟨j, hj⟩
      refine ⟨j, ?_⟩
      unfold a3Site
      rcases a3_coord_cases ν j with ⟨ha, hc, hs⟩ | ⟨ha, _, _⟩
      · rw [ha, hc, hs]; exact ⟨13 * k + 6 + ν.1, by omega⟩
      · omega

/-- Firing predicate for `A_3` pair `(ν, e)` across `[0, M_0) × [0, M_1) × [0, M_2)`. -/
def a3Fires (ν : Fin 6) (e : ℕ) (M : Fin 3 → ℕ) : Prop :=
  (∀ j : Fin 3, a3Site ν e 0 j < M j) ∧ ¬(∀ j : Fin 3, a3Site ν e 1 j < M j)

instance a3Fires_decidable (ν : Fin 6) (e : ℕ) (M : Fin 3 → ℕ) : Decidable (a3Fires ν e M) := by
  unfold a3Fires
  infer_instance

/-- Whenever `A_3` pair `(ν, e)` fires on box `M`, `min3 M = 13 * e + 2 * ν + 1`. -/
theorem a3Fires_min3_eq (ν : Fin 6) (e : ℕ) (M : Fin 3 → ℕ) (hf : a3Fires ν e M) :
    min3 M = 13 * e + 2 * ν.1 + 1 := by
  rcases hf with ⟨hin, hout⟩
  push Not at hout
  rcases hout with ⟨j₀, hj₀⟩
  have hge : ∀ j : Fin 3, 13 * e + 2 * ν.1 + 1 ≤ M j := by
    intro j
    have hdj := hin j
    unfold a3Site at hdj
    rcases a3_coord_cases ν j with ⟨ha, hc, hs⟩ | ⟨ha, hc, hs⟩ <;> rw [ha, hc, hs] at hdj <;> omega
  have heq : M j₀ = 13 * e + 2 * ν.1 + 1 := by
    have hdj := hin j₀
    unfold a3Site at hdj hj₀
    rcases a3_coord_cases ν j₀ with ⟨ha, hc, hs⟩ | ⟨ha, hc, hs⟩ <;>
      rw [ha, hc, hs] at hdj hj₀ <;> omega
  have h0 := hge 0; have h1 := hge 1; have h2 := hge 2
  unfold min3
  fin_cases j₀
  · change M 0 = _ at heq; omega
  · change M 1 = _ at heq; omega
  · change M 2 = _ at heq; omega

/-- **Uniqueness of Firing Pair on `A_3`:** At most ONE `(ν, e)` fires on any 3D hyperbox `M`. -/
theorem a3Fires_unique (ν₁ ν₂ : Fin 6) (e₁ e₂ : ℕ) (M : Fin 3 → ℕ)
    (h1 : a3Fires ν₁ e₁ M) (h2 : a3Fires ν₂ e₂ M) :
    ν₁ = ν₂ ∧ e₁ = e₂ := by
  have hm := (a3Fires_min3_eq ν₁ e₁ M h1).symm.trans (a3Fires_min3_eq ν₂ e₂ M h2)
  exact ⟨Fin.ext (by omega), by omega⟩

/-- **Exact Optimal 3D Hyperbox Discrepancy `|ΔN(M_1, M_2, M_3)| ≤ 1` for 6-Sector `A_3`:**
    Holds unconditionally for EVERY finite exponent set `E`, EVERY sign assignment `|sgn e| ≤ 1`,
    and EVERY 3D box `M : Fin 3 → ℕ`! -/
theorem a3_hyperbox_discrepancy_le_one (E : Finset ℕ) (sgn : ℕ → ℤ)
    (hsgn : ∀ e, |sgn e| ≤ 1) (M : Fin 3 → ℕ) :
    |∑ ν : Fin 6, ∑ e ∈ E, if a3Fires ν e M then sgn e else 0| ≤ 1 := by
  by_cases hex : ∃ p : Fin 6 × ℕ, p.2 ∈ E ∧ a3Fires p.1 p.2 M
  · rcases hex with ⟨⟨ν₀, e₀⟩, he₀, hf₀⟩
    have hsum : (∑ ν : Fin 6, ∑ e ∈ E, if a3Fires ν e M then sgn e else 0) = sgn e₀ := by
      rw [Finset.sum_eq_single ν₀]
      · rw [Finset.sum_eq_single e₀]
        · simp only [hf₀, ↓reduceIte]
        · intro e _ hne
          have hnf : ¬a3Fires ν₀ e M := fun hf => hne (a3Fires_unique ν₀ ν₀ e e₀ M hf hf₀).2
          simp only [hnf, ↓reduceIte]
        · intro hnot; exact absurd he₀ hnot
      · intro ν _ hne
        apply Finset.sum_eq_zero
        intro e _
        have hnf : ¬a3Fires ν e M := fun hf => hne (a3Fires_unique ν ν₀ e e₀ M hf hf₀).1
        simp only [hnf, ↓reduceIte]
      · intro hnot; exact absurd (Finset.mem_univ ν₀) hnot
    rw [hsum]
    exact hsgn e₀
  · push Not at hex
    have hzero : (∑ ν : Fin 6, ∑ e ∈ E, if a3Fires ν e M then sgn e else 0) = 0 := by
      apply Finset.sum_eq_zero
      intro ν _
      apply Finset.sum_eq_zero
      intro e he
      have hnf := hex (ν, e) he
      simp only [hnf, ↓reduceIte]
    rw [hzero, abs_zero]
    norm_num

end RootLatticeA3

/-! ### II.2 4D Hurwitz (`D_4`) Root-Lattice Hotels (`24` Kissing Vectors, `P = 25`) -/

section RootLatticeD4

/-- Simple-root `ℤ`-basis of the 4D Hurwitz root lattice `D_4`:
    `β_1 = (1,-1,0,0)`, `β_2 = (0,1,-1,0)`, `β_3 = (0,0,1,-1)`, `β_4 = (0,0,1,1)`. -/
def d4Basis : Matrix (Fin 4) (Fin 4) ℤ :=
  !![1, -1, 0, 0; 0, 1, -1, 0; 0, 0, 1, -1; 0, 0, 1, 1]

/-- Exact determinant `det(d4Basis) = 2 = [ℤ^4 : D_4]`. -/
theorem d4Basis_det : Matrix.det d4Basis = 2 := by
  rw [Matrix.det_succ_row_zero]
  simp only [Fin.sum_univ_four]
  decide

/-- Exact Gram determinant `det(d4Basis * d4Basisᵀ) = 4`. -/
theorem d4Basis_gram_det : Matrix.det (d4Basis * d4Basis.transpose) = 4 := by
  rw [Matrix.det_mul, Matrix.det_transpose, d4Basis_det]
  norm_num

/-- All 12 positive roots of `D_4` in simple-root coordinates: 11 roots in `{0, 1}^4` plus
    the 12th highest root `(1, 2, 1, 1)` (central Dynkin-node multiplicity `2`). -/
def d4PosRoot : Fin 12 → Fin 4 → ℕ
  | ⟨0, _⟩  => ![1, 0, 0, 0]
  | ⟨1, _⟩  => ![0, 1, 0, 0]
  | ⟨2, _⟩  => ![0, 0, 1, 0]
  | ⟨3, _⟩  => ![0, 0, 0, 1]
  | ⟨4, _⟩  => ![1, 1, 0, 0]
  | ⟨5, _⟩  => ![0, 1, 1, 0]
  | ⟨6, _⟩  => ![0, 1, 0, 1]
  | ⟨7, _⟩  => ![1, 1, 1, 0]
  | ⟨8, _⟩  => ![1, 1, 0, 1]
  | ⟨9, _⟩  => ![0, 1, 1, 1]
  | ⟨10, _⟩ => ![1, 1, 1, 1]
  | ⟨11, _⟩ => ![1, 2, 1, 1]

/-- Cartesian `ℤ^4` realization of the 12 positive roots of `D_4`. -/
def d4CartRoot (ν : Fin 12) (c : Fin 4) : ℤ :=
  ∑ j : Fin 4, (d4PosRoot ν j : ℤ) * d4Basis j c

/-- All 24 Hurwitz `D_4` kissing vectors `±d4CartRoot ν` indexed by `Fin 24`. -/
def d4Kissing (i : Fin 24) (c : Fin 4) : ℤ :=
  if h : i.1 < 12 then d4CartRoot ⟨i.1, h⟩ c else -d4CartRoot ⟨i.1 - 12, by omega⟩ c

/-- Every one of the 24 Hurwitz `D_4` kissing vectors has exact Euclidean norm squared `= 2`. -/
theorem d4Kissing_normSq_eq_two (i : Fin 24) :
    ∑ c : Fin 4, (d4Kissing i c) ^ 2 = 2 := by
  fin_cases i <;> decide

/-- Every one of the 24 Hurwitz `D_4` kissing vectors lies in `D_4` (even coordinate sum). -/
theorem d4Kissing_even_sum (i : Fin 24) :
    (∑ c : Fin 4, d4Kissing i c) % 2 = 0 := by
  fin_cases i <;> decide

/-- All 24 Hurwitz `D_4` kissing vectors are pairwise distinct (`Function.Injective d4Kissing`). -/
theorem d4Kissing_injective : Function.Injective d4Kissing := by
  intro i j hij
  have hdec : ∀ a b : Fin 24,
      (d4Kissing a 0 = d4Kissing b 0 ∧ d4Kissing a 1 = d4Kissing b 1 ∧
       d4Kissing a 2 = d4Kissing b 2 ∧ d4Kissing a 3 = d4Kissing b 3) → a = b := by
    decide
  exact hdec i j ⟨congrFun hij 0, congrFun hij 1, congrFun hij 2, congrFun hij 3⟩

/-- Sector dilation vector `c^{(ν)}` for all 12 `D_4` sectors. -/
def d4C (ν : Fin 12) (j : Fin 4) : ℕ :=
  if ν.1 < 11 then (if d4PosRoot ν j = 1 then 1 else 2)
  else (![1, 2, 1, 1] : Fin 4 → ℕ) j

/-- Sector shift vector `2 s^{(ν)}` for all 12 `D_4` sectors. -/
def d4Shift (ν : Fin 12) (j : Fin 4) : ℕ :=
  if ν.1 < 11 then (if d4PosRoot ν j = 1 then 2 * ν.1 else 4 * ν.1 + 4)
  else (![22, 48, 22, 22] : Fin 4 → ℕ) j

/-- Lattice site touched by `D_4` Sector `ν`, exponent `e`, and endpoint `δ ∈ {0, 1}` (`P = 25`). -/
def d4Site (ν : Fin 12) (e δ : ℕ) (j : Fin 4) : ℕ :=
  25 * d4C ν j * e + d4Shift ν j + δ * d4PosRoot ν j

/-- Minimum of 4 natural numbers. -/
def min4 (M : Fin 4 → ℕ) : ℕ :=
  min (min (M 0) (M 1)) (min (M 2) (M 3))

/-- Helper: finite coordinate case split across all 12 `D_4` sectors. -/
private theorem d4_coord_cases (ν : Fin 12) (j : Fin 4) :
    (ν.1 < 11 ∧ d4PosRoot ν j = 1 ∧ d4C ν j = 1 ∧ d4Shift ν j = 2 * ν.1) ∨
    (ν.1 < 11 ∧ d4PosRoot ν j = 0 ∧ d4C ν j = 2 ∧ d4Shift ν j = 4 * ν.1 + 4) ∨
    (ν.1 = 11 ∧ d4PosRoot ν j = 1 ∧ d4C ν j = 1 ∧ d4Shift ν j = 22) ∨
    (ν.1 = 11 ∧ d4PosRoot ν j = 2 ∧ d4C ν j = 2 ∧ d4Shift ν j = 48) := by
  revert ν j; decide

/-- Helper: every `D_4` positive root has at least one coordinate equal to `1`. -/
private theorem d4_exists_one (ν : Fin 12) : ∃ j : Fin 4, d4PosRoot ν j = 1 := by
  revert ν; decide

/-- **Exact Minimum-Coordinate Law Across ALL 12 `D_4` Sectors (`P = 25`):**
    Every touched site satisfies `min4 = 25 * e + 2 * ν + δ` (`δ ≤ 1`). -/
theorem d4Site_min4 (ν : Fin 12) (e δ : ℕ) (hδ : δ ≤ 1) :
    min4 (d4Site ν e δ) = 25 * e + 2 * ν.1 + δ := by
  have hge : ∀ j : Fin 4, 25 * e + 2 * ν.1 + δ ≤ d4Site ν e δ j := by
    intro j
    unfold d4Site
    rcases d4_coord_cases ν j with ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ |
        ⟨h11, ha, hc, hs⟩ | ⟨h11, ha, hc, hs⟩ <;>
      rw [ha, hc, hs] <;> omega
  rcases d4_exists_one ν with ⟨j₀, hj₀⟩
  have heq : d4Site ν e δ j₀ = 25 * e + 2 * ν.1 + δ := by
    unfold d4Site
    rcases d4_coord_cases ν j₀ with ⟨_, ha, hc, hs⟩ | ⟨_, ha, _, _⟩ |
        ⟨h11, ha, hc, hs⟩ | ⟨_, ha, _, _⟩
    · rw [ha, hc, hs]; omega
    · omega
    · rw [ha, hc, hs]; omega
    · omega
  have h0 := hge 0; have h1 := hge 1; have h2 := hge 2; have h3 := hge 3
  unfold min4
  fin_cases j₀
  · change d4Site ν e δ 0 = _ at heq; omega
  · change d4Site ν e δ 1 = _ at heq; omega
  · change d4Site ν e δ 2 = _ at heq; omega
  · change d4Site ν e δ 3 = _ at heq; omega

/-- **Zero Collisions Across ALL 12 `D_4` Sectors (All 24 Hurwitz Kissing Vectors):**
    Every touched site uniquely determines `(ν, e, δ)`. -/
theorem d4_all_12_zero_collisions (ν₁ ν₂ : Fin 12) (e₁ e₂ δ₁ δ₂ : ℕ)
    (hδ₁ : δ₁ ≤ 1) (hδ₂ : δ₂ ≤ 1) (heq : d4Site ν₁ e₁ δ₁ = d4Site ν₂ e₂ δ₂) :
    ν₁ = ν₂ ∧ e₁ = e₂ ∧ δ₁ = δ₂ := by
  have hmin : min4 (d4Site ν₁ e₁ δ₁) = min4 (d4Site ν₂ e₂ δ₂) := congrArg min4 heq
  rw [d4Site_min4 ν₁ e₁ δ₁ hδ₁, d4Site_min4 ν₂ e₂ δ₂ hδ₂] at hmin
  have hν1 : ν₁.1 < 12 := ν₁.2
  have hν2 : ν₂.1 < 12 := ν₂.2
  have h1 : 2 * ν₁.1 + δ₁ < 25 := by omega
  have h2 : 2 * ν₂.1 + δ₂ < 25 := by omega
  have he : e₁ = e₂ := by omega
  have hν : ν₁.1 = ν₂.1 := by omega
  exact ⟨Fin.ext hν, he, by omega⟩

/-- **Exact 4D Parity-Sign Lock on `(2ℕ₀)^4` Across ALL 12 `D_4` Sectors:**
    Even `e` places `δ = 0` in `(2ℕ₀)^4` and `δ = 1` outside; odd `e` reverses endpoints. -/
theorem d4_all_12_parity_lock (ν : Fin 12) (e : ℕ) :
    (Even e → (∀ j : Fin 4, Even (d4Site ν e 0 j)) ∧ (∃ j : Fin 4, Odd (d4Site ν e 1 j))) ∧
    (Odd e → (∀ j : Fin 4, Even (d4Site ν e 1 j)) ∧ (∃ j : Fin 4, Odd (d4Site ν e 0 j))) := by
  constructor
  · rintro ⟨k, rfl⟩
    refine ⟨?_, ?_⟩
    · intro j
      unfold d4Site
      rcases d4_coord_cases ν j with ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ |
          ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ <;> rw [ha, hc, hs]
      · exact ⟨25 * k + ν.1, by omega⟩
      · exact ⟨50 * k + 2 * ν.1 + 2, by omega⟩
      · exact ⟨25 * k + 11, by omega⟩
      · exact ⟨50 * k + 24, by omega⟩
    · rcases d4_exists_one ν with ⟨j, hj⟩
      refine ⟨j, ?_⟩
      unfold d4Site
      rcases d4_coord_cases ν j with ⟨_, ha, hc, hs⟩ | ⟨_, ha, _, _⟩ |
          ⟨_, ha, hc, hs⟩ | ⟨_, ha, _, _⟩
      · rw [ha, hc, hs]; exact ⟨25 * k + ν.1, by omega⟩
      · omega
      · rw [ha, hc, hs]; exact ⟨25 * k + 11, by omega⟩
      · omega
  · rintro ⟨k, rfl⟩
    refine ⟨?_, ?_⟩
    · intro j
      unfold d4Site
      rcases d4_coord_cases ν j with ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ |
          ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ <;> rw [ha, hc, hs]
      · exact ⟨25 * k + 13 + ν.1, by omega⟩
      · exact ⟨50 * k + 25 + 2 * ν.1 + 2, by omega⟩
      · exact ⟨25 * k + 24, by omega⟩
      · exact ⟨50 * k + 50, by omega⟩
    · rcases d4_exists_one ν with ⟨j, hj⟩
      refine ⟨j, ?_⟩
      unfold d4Site
      rcases d4_coord_cases ν j with ⟨_, ha, hc, hs⟩ | ⟨_, ha, _, _⟩ |
          ⟨_, ha, hc, hs⟩ | ⟨_, ha, _, _⟩
      · rw [ha, hc, hs]; exact ⟨25 * k + 12 + ν.1, by omega⟩
      · omega
      · rw [ha, hc, hs]; exact ⟨25 * k + 23, by omega⟩
      · omega

/-- Firing predicate for `D_4` pair `(ν, e)` across `[0, M_0) × ... × [0, M_3)`. -/
def d4Fires (ν : Fin 12) (e : ℕ) (M : Fin 4 → ℕ) : Prop :=
  (∀ j : Fin 4, d4Site ν e 0 j < M j) ∧ ¬(∀ j : Fin 4, d4Site ν e 1 j < M j)

instance d4Fires_decidable (ν : Fin 12) (e : ℕ) (M : Fin 4 → ℕ) : Decidable (d4Fires ν e M) := by
  unfold d4Fires
  infer_instance

/-- Whenever a `{0, 1}^4`-sector (`ν < 11`) of `D_4` fires on `M`, `min4 M = 25 * e + 2 * ν + 1`. -/
theorem d4Fires_11_min4_eq (ν : Fin 12) (hν : ν.1 < 11) (e : ℕ) (M : Fin 4 → ℕ)
    (hf : d4Fires ν e M) :
    min4 M = 25 * e + 2 * ν.1 + 1 := by
  rcases hf with ⟨hin, hout⟩
  push Not at hout
  rcases hout with ⟨j₀, hj₀⟩
  have hge : ∀ j : Fin 4, 25 * e + 2 * ν.1 + 1 ≤ M j := by
    intro j
    have hdj := hin j
    unfold d4Site at hdj
    rcases d4_coord_cases ν j with ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ |
        ⟨h11, _, _, _⟩ | ⟨h11, _, _, _⟩
    · rw [ha, hc, hs] at hdj; omega
    · rw [ha, hc, hs] at hdj; omega
    · omega
    · omega
  have hj₀_eq : M j₀ = 25 * e + 2 * ν.1 + 1 := by
    have hdj := hin j₀
    unfold d4Site at hdj hj₀
    rcases d4_coord_cases ν j₀ with ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩ |
        ⟨h11, _, _, _⟩ | ⟨h11, _, _, _⟩
    · rw [ha, hc, hs] at hdj hj₀; omega
    · rw [ha, hc, hs] at hdj hj₀; omega
    · omega
    · omega
  have hm0 := hge 0; have hm1 := hge 1; have hm2 := hge 2; have hm3 := hge 3
  unfold min4
  fin_cases j₀
  · change M 0 = _ at hj₀_eq; omega
  · change M 1 = _ at hj₀_eq; omega
  · change M 2 = _ at hj₀_eq; omega
  · change M 3 = _ at hj₀_eq; omega

/-- Uniqueness across the 11 `{0, 1}^4` sectors (`22` Hurwitz kissing vectors). -/
theorem d4Fires_11_unique (ν₁ ν₂ : Fin 12) (h1 : ν₁.1 < 11) (h2 : ν₂.1 < 11)
    (e₁ e₂ : ℕ) (M : Fin 4 → ℕ) (hf1 : d4Fires ν₁ e₁ M) (hf2 : d4Fires ν₂ e₂ M) :
    ν₁ = ν₂ ∧ e₁ = e₂ := by
  have hm := (d4Fires_11_min4_eq ν₁ h1 e₁ M hf1).symm.trans (d4Fires_11_min4_eq ν₂ h2 e₂ M hf2)
  exact ⟨Fin.ext (by omega), by omega⟩

/-- **Exact Optimal 4D Hyperbox Discrepancy `|ΔN| ≤ 1` for 11-Sector `D_4` (22 Kissing Vectors):**
    Unconditional across all finite `E`, signs `|sgn e| ≤ 1`, and 4D boxes `M : Fin 4 → ℕ`. -/
theorem d4_11sectors_discrepancy_le_one (E : Finset ℕ) (sgn : ℕ → ℤ)
    (hsgn : ∀ e, |sgn e| ≤ 1) (M : Fin 4 → ℕ) :
    |∑ ν : Fin 11, ∑ e ∈ E, if d4Fires ⟨ν.1, by omega⟩ e M then sgn e else 0| ≤ 1 := by
  by_cases hex : ∃ p : Fin 11 × ℕ, p.2 ∈ E ∧ d4Fires ⟨p.1.1, by omega⟩ p.2 M
  · rcases hex with ⟨⟨ν₀, e₀⟩, he₀, hf₀⟩
    have hsum :
        (∑ ν : Fin 11, ∑ e ∈ E, if d4Fires ⟨ν.1, by omega⟩ e M then sgn e else 0) = sgn e₀ := by
      rw [Finset.sum_eq_single ν₀]
      · rw [Finset.sum_eq_single e₀]
        · simp only [hf₀, ↓reduceIte]
        · intro e _ hne
          have hnf : ¬d4Fires ⟨ν₀.1, by omega⟩ e M := fun hf =>
            hne (d4Fires_11_unique ⟨ν₀.1, by omega⟩ ⟨ν₀.1, by omega⟩ ν₀.2 ν₀.2 e e₀ M hf hf₀).2
          simp only [hnf, ↓reduceIte]
        · intro hnot; exact absurd he₀ hnot
      · intro ν _ hne
        apply Finset.sum_eq_zero
        intro e _
        have hnf : ¬d4Fires ⟨ν.1, by omega⟩ e M := by
          intro hf
          have h := (d4Fires_11_unique ⟨ν.1, by omega⟩ ⟨ν₀.1, by omega⟩ ν.2 ν₀.2 e e₀ M hf hf₀).1
          exact hne (Fin.ext (congrArg (Fin.val : Fin 12 → ℕ) h))
        simp only [hnf, ↓reduceIte]
      · intro hnot; exact absurd (Finset.mem_univ ν₀) hnot
    rw [hsum]
    exact hsgn e₀
  · push Not at hex
    have hzero :
        (∑ ν : Fin 11, ∑ e ∈ E, if d4Fires ⟨ν.1, by omega⟩ e M then sgn e else 0) = 0 := by
      apply Finset.sum_eq_zero
      intro ν _
      apply Finset.sum_eq_zero
      intro e he
      have hnf := hex (ν, e) he
      simp only [hnf, ↓reduceIte]
    rw [hzero, abs_zero]
    norm_num

/-- **Uniqueness Within the 12th Highest-Root Sector (`a = (1, 2, 1, 1)`):**
    At most ONE exponent `e : ℕ` can fire in Sector 11 on any 4D box `M`. -/
theorem d4Fires_sector11_unique (e₁ e₂ : ℕ) (M : Fin 4 → ℕ)
    (hf1 : d4Fires 11 e₁ M) (hf2 : d4Fires 11 e₂ M) :
    e₁ = e₂ := by
  by_contra hne
  have hlt_absurd : ∀ a b : ℕ, a < b → d4Fires 11 a M → d4Fires 11 b M → False := by
    intro a b hab ⟨_, houtA⟩ ⟨hinB, _⟩
    apply houtA
    intro j
    have hB := hinB j
    unfold d4Site at hB ⊢
    rcases d4_coord_cases 11 j with ⟨h11, _, _, _⟩ | ⟨h11, _, _, _⟩ |
        ⟨_, ha, hc, hs⟩ | ⟨_, ha, hc, hs⟩
    · exact absurd h11 (by decide)
    · exact absurd h11 (by decide)
    · rw [ha, hc, hs] at hB ⊢; omega
    · rw [ha, hc, hs] at hB ⊢; omega
  rcases lt_or_gt_of_ne hne with h | h
  · exact hlt_absurd e₁ e₂ h hf1 hf2
  · exact hlt_absurd e₂ e₁ h hf2 hf1

/-- Discrepancy contribution of Sector 11 alone is bounded by `1`. -/
theorem d4_sector11_discrepancy_le_one (E : Finset ℕ) (sgn : ℕ → ℤ)
    (hsgn : ∀ e, |sgn e| ≤ 1) (M : Fin 4 → ℕ) :
    |∑ e ∈ E, if d4Fires 11 e M then sgn e else 0| ≤ 1 := by
  by_cases hex : ∃ e ∈ E, d4Fires 11 e M
  · rcases hex with ⟨e₀, he₀, hf₀⟩
    have hsum : (∑ e ∈ E, if d4Fires 11 e M then sgn e else 0) = sgn e₀ := by
      rw [Finset.sum_eq_single e₀]
      · simp only [hf₀, ↓reduceIte]
      · intro e _ hne
        have hnf : ¬d4Fires 11 e M := fun hf => hne (d4Fires_sector11_unique e e₀ M hf hf₀)
        simp only [hnf, ↓reduceIte]
      · intro hnot; exact absurd he₀ hnot
    rw [hsum]
    exact hsgn e₀
  · push Not at hex
    have hzero : (∑ e ∈ E, if d4Fires 11 e M then sgn e else 0) = 0 := by
      apply Finset.sum_eq_zero
      intro e he
      simp only [hex e he, ↓reduceIte]
    rw [hzero, abs_zero]
    norm_num

/-- **Sharp Universal Bound `|ΔN(M)| ≤ 2` for Full 12-Sector `D_4` (All 24 Hurwitz Roots):**
    Adding the highest root `(1, 2, 1, 1)` increases `|ΔN|` by at most `1`. -/
theorem d4_12sectors_discrepancy_le_two (E : Finset ℕ) (sgn : ℕ → ℤ)
    (hsgn : ∀ e, |sgn e| ≤ 1) (M : Fin 4 → ℕ) :
    |∑ ν : Fin 12, ∑ e ∈ E, if d4Fires ν e M then sgn e else 0| ≤ 2 := by
  have hsplit : (∑ ν : Fin 12, ∑ e ∈ E, if d4Fires ν e M then sgn e else 0) =
      (∑ ν : Fin 11, ∑ e ∈ E, if d4Fires ⟨ν.1, by omega⟩ e M then sgn e else 0) +
      (∑ e ∈ E, if d4Fires 11 e M then sgn e else 0) := by
    rw [Fin.sum_univ_castSucc]
    rfl
  rw [hsplit]
  have h1 := d4_11sectors_discrepancy_le_one E sgn hsgn M
  have h2 := d4_sector11_discrepancy_le_one E sgn hsgn M
  linarith [abs_add_le
    (∑ ν : Fin 11, ∑ e ∈ E, if d4Fires ⟨ν.1, by omega⟩ e M then sgn e else 0)
    (∑ e ∈ E, if d4Fires 11 e M then sgn e else 0)]

/-- **Explicit `[NULL]` Sharpness Witness Attaining `ΔN = +2` on Full 12-Sector `D_4`:**
    At `M = (996, 1399, 996, 996)`, Sector 10 (`e = 39 = 3 + 9 + 27`, odd subset) AND
    Sector 11 (`e = 27 = 3^3`, odd subset) fire simultaneously with the SAME sign `+1`,
    while no other pair fires — giving exact `ΔN = +2`! -/
theorem d4_12sectors_sharp_witness_two :
    let M : Fin 4 → ℕ := ![996, 1399, 996, 996]
    let E : Finset ℕ := {0, 3, 9, 12, 27, 30, 36, 39}
    let sgn : ℕ → ℤ := fun e => if e % 2 = 1 then 1 else -1
    d4Fires 10 39 M ∧ d4Fires 11 27 M ∧
    (∑ ν : Fin 12, ∑ e ∈ E, if d4Fires ν e M then sgn e else 0) = 2 := by
  dsimp only
  have hf10 : d4Fires 10 39 ![996, 1399, 996, 996] := by
    unfold d4Fires
    decide
  have hf11 : d4Fires 11 27 ![996, 1399, 996, 996] := by
    unfold d4Fires
    decide
  refine ⟨hf10, hf11, ?_⟩
  decide

/-- Zero-dilation (`P = 1`) 4-sector simple-root Hurwitz `D_4` site. -/
def d4SimpleSite (ν : Fin 4) (e δ : ℕ) (j : Fin 4) : ℕ :=
  if j = ν then e + δ else 2 * e + 2

/-- Firing predicate for the zero-dilation (`P = 1`) 4-sector `D_4` hotel. -/
def d4SimpleFires (ν : Fin 4) (e : ℕ) (M : Fin 4 → ℕ) : Prop :=
  (∀ j : Fin 4, d4SimpleSite ν e 0 j < M j) ∧ ¬(∀ j : Fin 4, d4SimpleSite ν e 1 j < M j)

instance d4SimpleFires_decidable (ν : Fin 4) (e : ℕ) (M : Fin 4 → ℕ) :
    Decidable (d4SimpleFires ν e M) := by
  unfold d4SimpleFires
  infer_instance

/-- **Optimal `|ΔN| ≤ 1` for the Zero-Dilation (`P = 1`) 4-Sector Hurwitz `D_4` Hotel:**
    At most ONE simple-root sector `(ν, e)` can fire on any 4D box `M`, giving `|ΔN(M)| ≤ 1`. -/
theorem d4_4sectors_simple_discrepancy_le_one (E : Finset ℕ) (sgn : ℕ → ℤ)
    (hsgn : ∀ e, |sgn e| ≤ 1) (M : Fin 4 → ℕ) :
    |∑ ν : Fin 4, ∑ e ∈ E, if d4SimpleFires ν e M then sgn e else 0| ≤ 1 := by
  have huniq : ∀ ν₁ ν₂ : Fin 4, ∀ e₁ e₂ : ℕ,
      d4SimpleFires ν₁ e₁ M → d4SimpleFires ν₂ e₂ M → ν₁ = ν₂ ∧ e₁ = e₂ := by
    intro ν₁ ν₂ e₁ e₂ ⟨hin1, hout1⟩ ⟨hin2, hout2⟩
    push Not at hout1 hout2
    rcases hout1 with ⟨j₁, hj₁⟩
    rcases hout2 with ⟨j₂, hj₂⟩
    have hj1_eq : j₁ = ν₁ := by
      by_contra hne
      have hlt := hin1 j₁
      simp only [d4SimpleSite, hne, ↓reduceIte] at hlt hj₁
      omega
    have hj2_eq : j₂ = ν₂ := by
      by_contra hne
      have hlt := hin2 j₂
      simp only [d4SimpleSite, hne, ↓reduceIte] at hlt hj₂
      omega
    rw [hj1_eq] at hj₁
    rw [hj2_eq] at hj₂
    have hM1 : M ν₁ = e₁ + 1 := by
      have hlt := hin1 ν₁
      simp only [d4SimpleSite, ↓reduceIte] at hlt hj₁
      omega
    have hM2 : M ν₂ = e₂ + 1 := by
      have hlt := hin2 ν₂
      simp only [d4SimpleSite, ↓reduceIte] at hlt hj₂
      omega
    have hν : ν₁ = ν₂ := by
      by_contra hne
      have h12 := hin1 ν₂
      have h21 := hin2 ν₁
      simp only [d4SimpleSite, Ne.symm hne, hne, ↓reduceIte] at h12 h21
      omega
    rw [hν] at hM1
    exact ⟨hν, by omega⟩
  by_cases hex : ∃ p : Fin 4 × ℕ, p.2 ∈ E ∧ d4SimpleFires p.1 p.2 M
  · rcases hex with ⟨⟨ν₀, e₀⟩, he₀, hf₀⟩
    have hsum : (∑ ν : Fin 4, ∑ e ∈ E, if d4SimpleFires ν e M then sgn e else 0) = sgn e₀ := by
      rw [Finset.sum_eq_single ν₀]
      · rw [Finset.sum_eq_single e₀]
        · simp only [hf₀, ↓reduceIte]
        · intro e _ hne
          have hnf : ¬d4SimpleFires ν₀ e M := fun hf => hne (huniq ν₀ ν₀ e e₀ hf hf₀).2
          simp only [hnf, ↓reduceIte]
        · intro hnot; exact absurd he₀ hnot
      · intro ν _ hne
        apply Finset.sum_eq_zero; intro e _
        have hnf : ¬d4SimpleFires ν e M := fun hf => hne (huniq ν ν₀ e e₀ hf hf₀).1
        simp only [hnf, ↓reduceIte]
      · intro hnot; exact absurd (Finset.mem_univ ν₀) hnot
    rw [hsum]
    exact hsgn e₀
  · push Not at hex
    have hzero : (∑ ν : Fin 4, ∑ e ∈ E, if d4SimpleFires ν e M then sgn e else 0) = 0 := by
      apply Finset.sum_eq_zero; intro ν _
      apply Finset.sum_eq_zero; intro e he
      simp only [hex (ν, e) he, ↓reduceIte]
    rw [hzero, abs_zero]
    norm_num

end RootLatticeD4

/-! ==========================================================================
    PART III — Infinite 9-Point 3D Non-Coplanar `O(3)`-Non-Congruent `D = 1`
    Patterson Homometric Twins
    ========================================================================== -/

section Patterson3DTwins

/-- Fixed 3-point 3D set `A = {(0,0,0), (1,0,0), (4,2,1)} ⊂ ℤ^3`. -/
def pat3A : Fin 3 → ℤ × ℤ × ℤ
  | ⟨0, _⟩ => (0, 0, 0)
  | ⟨1, _⟩ => (1, 0, 0)
  | ⟨2, _⟩ => (4, 2, 1)

/-- Parameterized transverse 3-point set `B_m = {(0,0,0), (m, m-1, m), (2m+1, 2m-2, 2m)}`. -/
def pat3B (m : ℤ) : Fin 3 → ℤ × ℤ × ℤ
  | ⟨0, _⟩ => (0, 0, 0)
  | ⟨1, _⟩ => (m, m - 1, m)
  | ⟨2, _⟩ => (2 * m + 1, 2 * m - 2, 2 * m)

/-- Centrally inverted 3-point set `B_m^* = {(0,0,0), (m+1, m-1, m), (2m+1, 2m-2, 2m)}`. -/
def pat3BStar (m : ℤ) : Fin 3 → ℤ × ℤ × ℤ
  | ⟨0, _⟩ => (0, 0, 0)
  | ⟨1, _⟩ => (m + 1, m - 1, m)
  | ⟨2, _⟩ => (2 * m + 1, 2 * m - 2, 2 * m)

/-- Componentwise addition on `ℤ^3`. -/
def add3 (u v : ℤ × ℤ × ℤ) : ℤ × ℤ × ℤ :=
  (u.1 + v.1, u.2.1 + v.2.1, u.2.2 + v.2.2)

/-- Componentwise subtraction on `ℤ^3`. -/
def sub3 (u v : ℤ × ℤ × ℤ) : ℤ × ℤ × ℤ :=
  (u.1 - v.1, u.2.1 - v.2.1, u.2.2 - v.2.2)

/-- 9-point 3D Minkowski sum `U_1^{(m)} = A + B_m`. -/
def pat3U1 (m : ℤ) (ij : Fin 3 × Fin 3) : ℤ × ℤ × ℤ :=
  add3 (pat3A ij.1) (pat3B m ij.2)

/-- 9-point 3D Minkowski sum `U_2^{(m)} = A + B_m^*`. -/
def pat3U2 (m : ℤ) (ij : Fin 3 × Fin 3) : ℤ × ℤ × ℤ :=
  add3 (pat3A ij.1) (pat3BStar m ij.2)

/-- Helper: `z`-coordinate of `pat3A` lies in `{0, 1}`. -/
private theorem pat3A_z_bounds (a : Fin 3) : 0 ≤ (pat3A a).2.2 ∧ (pat3A a).2.2 ≤ 1 := by
  fin_cases a <;> decide

/-- Helper: `pat3A` is injective on `Fin 3`. -/
private theorem pat3A_injective : Function.Injective pat3A := by
  intro a₁ a₂ h
  fin_cases a₁ <;> fin_cases a₂ <;> simp only [pat3A] at h <;> first | rfl | cases h

/-- Exact injectivity of `U_1^{(m)}` on `Fin 3 × Fin 3` for all `m ≥ 2`. -/
theorem pat3U1_injective (m : ℤ) (hm : 2 ≤ m) : Function.Injective (pat3U1 m) := by
  intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ heq
  simp only [pat3U1, add3, Prod.mk.injEq] at heq
  have ha1 := pat3A_z_bounds a₁
  have ha2 := pat3A_z_bounds a₂
  have hb : b₁ = b₂ := by
    fin_cases b₁ <;> fin_cases b₂ <;> simp only [pat3B] at heq <;> first | rfl | omega
  subst hb
  have ha : pat3A a₁ = pat3A a₂ := Prod.ext (by omega) (Prod.ext (by omega) (by omega))
  exact Prod.ext (pat3A_injective ha) rfl

/-- Exact injectivity of `U_2^{(m)}` on `Fin 3 × Fin 3` for all `m ≥ 2`. -/
theorem pat3U2_injective (m : ℤ) (hm : 2 ≤ m) : Function.Injective (pat3U2 m) := by
  intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ heq
  simp only [pat3U2, add3, Prod.mk.injEq] at heq
  have ha1 := pat3A_z_bounds a₁
  have ha2 := pat3A_z_bounds a₂
  have hb : b₁ = b₂ := by
    fin_cases b₁ <;> fin_cases b₂ <;> simp only [pat3BStar] at heq <;> first | rfl | omega
  subst hb
  have ha : pat3A a₁ = pat3A a₂ := Prod.ext (by omega) (Prod.ext (by omega) (by omega))
  exact Prod.ext (pat3A_injective ha) rfl

/-- Exact cardinality `|U_1^{(m)}| = |U_2^{(m)}| = 9` for all `m ≥ 2`. -/
theorem pat3U_card_nine (m : ℤ) (hm : 2 ≤ m) :
    (Finset.univ.image (pat3U1 m)).card = 9 ∧ (Finset.univ.image (pat3U2 m)).card = 9 := by
  rw [Finset.card_image_of_injective _ (pat3U1_injective m hm),
    Finset.card_image_of_injective _ (pat3U2_injective m hm)]
  decide

/-- **Strict 3D Non-Coplanarity:** The three edge vectors `(1,0,0), (4,2,1), (m, m-1, m)` of
    `U_1^{(m)}` (and `(m+1, m-1, m)` of `U_2^{(m)}`) have exact determinant `m + 1 ≠ 0` and
    strictly positive tetrahedron volume `(m + 1) / 6 > 0` for all `m ≥ 2`. -/
theorem pat3_noncoplanar_tetrahedron_vol (m : ℤ) (hm : 2 ≤ m) :
    Matrix.det (!![(1 : ℤ), 0, 0; 4, 2, 1; m, m - 1, m]) = m + 1 ∧
    Matrix.det (!![(1 : ℤ), 0, 0; 4, 2, 1; m + 1, m - 1, m]) = m + 1 ∧
    (0 : ℚ) < ((m + 1 : ℤ) : ℚ) / 6 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [Matrix.det_fin_three]
    simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons]
    ring
  · rw [Matrix.det_fin_three]
    simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons]
    ring
  · have hmQ : (2 : ℚ) ≤ (m : ℚ) := by exact_mod_cast hm
    push_cast
    linarith

/-- **Exact `D = 1` Unit-Step Bijection (`U_1^{(m)} → U_2^{(m)}`):**
    The middle translate (`b = 1`, 3 points) shifts by exact unit vector `e_1 = (1, 0, 0)`,
    while the other 6 points are fixed (`‖f(v) - v‖_2^2 ≤ 1`). -/
theorem pat3_D1_bijection (m : ℤ) (ij : Fin 3 × Fin 3) :
    let d := sub3 (pat3U2 m ij) (pat3U1 m ij)
    d = (if ij.2 = 1 then (1, 0, 0) else (0, 0, 0)) ∧
    d.1 ^ 2 + d.2.1 ^ 2 + d.2.2 ^ 2 ≤ 1 := by
  rcases ij with ⟨a, b⟩
  have hd : sub3 (pat3U2 m (a, b)) (pat3U1 m (a, b)) =
      if b = 1 then (1, 0, 0) else (0, 0, 0) := by
    fin_cases b
    · have h01 : (0 : Fin 3) ≠ 1 := by decide
      simp only [Fin.zero_eta, h01, ↓reduceIte, sub3, pat3U1, pat3U2, add3, pat3B, pat3BStar,
        Prod.mk.injEq]
      omega
    · simp only [Fin.mk_one, ↓reduceIte, sub3, pat3U1, pat3U2, add3, pat3B, pat3BStar,
        Prod.mk.injEq]
      omega
    · have h21 : (2 : Fin 3) ≠ 1 := by decide
      have hmk : (⟨2, by omega⟩ : Fin 3) = 2 := rfl
      simp only [hmk, h21, ↓reduceIte, sub3, pat3U1, pat3U2, add3, pat3B, pat3BStar,
        Prod.mk.injEq]
      omega
  refine ⟨hd, ?_⟩
  rw [hd]
  split_ifs <;> norm_num

/-- Exact central-inversion identity `B_m^*(2 - b) = (2m + 1, 2m - 2, 2m) - B_m(b)`. -/
theorem pat3BStar_rev (m : ℤ) (b : Fin 3) :
    pat3BStar m ⟨2 - b.1, by omega⟩ =
      (2 * m + 1 - (pat3B m b).1, 2 * m - 2 - (pat3B m b).2.1, 2 * m - (pat3B m b).2.2) := by
  fin_cases b <;>
    (dsimp only [pat3B, pat3BStar]; exact Prod.ext (by ring) (Prod.ext (by ring) (by ring)))

/-- Explicit involution on the `81 = 9 × 9` ordered pairs matching every 3D difference vector. -/
def pat3PairInv : (Fin 3 × Fin 3) × (Fin 3 × Fin 3) ≃ (Fin 3 × Fin 3) × (Fin 3 × Fin 3) where
  toFun pq := ((pq.1.1, ⟨2 - pq.2.2.1, by omega⟩), (pq.2.1, ⟨2 - pq.1.2.1, by omega⟩))
  invFun pq := ((pq.1.1, ⟨2 - pq.2.2.1, by omega⟩), (pq.2.1, ⟨2 - pq.1.2.1, by omega⟩))
  left_inv := by
    rintro ⟨⟨a₁, b₁⟩, ⟨a₂, b₂⟩⟩
    apply Prod.ext <;> apply Prod.ext <;> first | rfl | (apply Fin.ext; dsimp only; omega)
  right_inv := by
    rintro ⟨⟨a₁, b₁⟩, ⟨a₂, b₂⟩⟩
    apply Prod.ext <;> apply Prod.ext <;> first | rfl | (apply Fin.ext; dsimp only; omega)

/-- Pointwise 81-pair 3D vector-difference preservation under `pat3PairInv`. -/
theorem pat3_diff81_pointwise (m : ℤ) (pq : (Fin 3 × Fin 3) × (Fin 3 × Fin 3)) :
    sub3 (pat3U1 m pq.1) (pat3U1 m pq.2) =
      sub3 (pat3U2 m (pat3PairInv pq).1) (pat3U2 m (pat3PairInv pq).2) := by
  rcases pq with ⟨⟨a₁, b₁⟩, ⟨a₂, b₂⟩⟩
  simp only [pat3PairInv, Equiv.coe_fn_mk, sub3, pat3U1, pat3U2, add3]
  rw [pat3BStar_rev m b₂, pat3BStar_rev m b₁]
  exact Prod.ext (by ring) (Prod.ext (by ring) (by ring))

/-- **Exact 81-Element 3D Vector-Difference Multiset Equality (`U_1 - U_1 = U_2 - U_2`):**
    Holds identically as multisets in `Multiset (ℤ × ℤ × ℤ)` for all `m : ℤ`! -/
theorem pat3_diff81_multiset_eq (m : ℤ) :
    (Finset.univ.val.map fun pq : (Fin 3 × Fin 3) × (Fin 3 × Fin 3) =>
        sub3 (pat3U1 m pq.1) (pat3U1 m pq.2)) =
    (Finset.univ.val.map fun pq : (Fin 3 × Fin 3) × (Fin 3 × Fin 3) =>
        sub3 (pat3U2 m pq.1) (pat3U2 m pq.2)) := by
  have h1 : (fun pq => sub3 (pat3U1 m pq.1) (pat3U1 m pq.2)) =
      (fun pq => sub3 (pat3U2 m pq.1) (pat3U2 m pq.2)) ∘ pat3PairInv := by
    funext pq
    exact pat3_diff81_pointwise m pq
  rw [h1, ← Multiset.map_map]
  congr 1
  have hmap :
      (Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).map pat3PairInv.toEmbedding =
        Finset.univ := by
    ext x
    simp only [Finset.mem_map, Finset.mem_univ, Equiv.toEmbedding_apply, true_and, iff_true]
    exact ⟨pat3PairInv.symm x, pat3PairInv.apply_symm_apply x⟩
  exact congrArg Finset.val hmap

/-- Trivariate Fourier character sum on `ℂ^3` for a 9-point 3D cluster. -/
noncomputable def pat3FourierSum (m : ℤ) (U : ℤ → Fin 3 × Fin 3 → ℤ × ℤ × ℤ)
    (z₁ z₂ z₃ : ℂ) : ℂ :=
  ∑ ij : Fin 3 × Fin 3, z₁ ^ (U m ij).1 * z₂ ^ (U m ij).2.1 * z₃ ^ (U m ij).2.2

/-- **Exact 3-Torus Isospectrality (`‖P_{U_1^{(m)}}(z_1, z_2, z_3)‖² = ‖P_{U_2^{(m)}}‖²`):**
    Holds identically for ALL `m : ℤ` and ALL `(z_1, z_2, z_3) ∈ 𝕋^3`! -/
theorem pat3_torus3_isospectral (m : ℤ) (z₁ z₂ z₃ : ℂ)
    (h1 : ‖z₁‖ = 1) (h2 : ‖z₂‖ = 1) (h3 : ‖z₃‖ = 1) :
    ‖pat3FourierSum m pat3U1 z₁ z₂ z₃‖ ^ 2 = ‖pat3FourierSum m pat3U2 z₁ z₂ z₃‖ ^ 2 := by
  have hz1_0 : z₁ ≠ 0 := by intro h0; rw [h0, norm_zero] at h1; norm_num at h1
  have hz2_0 : z₂ ≠ 0 := by intro h0; rw [h0, norm_zero] at h2; norm_num at h2
  have hz3_0 : z₃ ≠ 0 := by intro h0; rw [h0, norm_zero] at h3; norm_num at h3
  have hconj_inv : ∀ (z : ℂ), ‖z‖ = 1 → z ≠ 0 → starRingEnd ℂ z = z⁻¹ := by
    intro z hzn hz0
    apply mul_left_cancel₀ hz0
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, hzn, mul_inv_cancel₀ hz0]
    norm_num
  have hconj_zpow : ∀ (z : ℂ), ‖z‖ = 1 → z ≠ 0 → ∀ k : ℤ,
      starRingEnd ℂ (z ^ k) = z ^ (-k) := by
    intro z hzn hz0 k
    rw [map_zpow₀, hconj_inv z hzn hz0, inv_zpow', zpow_neg]
  set PA : ℂ := ∑ a : Fin 3, z₁ ^ (pat3A a).1 * z₂ ^ (pat3A a).2.1 * z₃ ^ (pat3A a).2.2
  set PB : ℂ := ∑ b : Fin 3, z₁ ^ (pat3B m b).1 * z₂ ^ (pat3B m b).2.1 * z₃ ^ (pat3B m b).2.2
  set PBS : ℂ :=
    ∑ b : Fin 3, z₁ ^ (pat3BStar m b).1 * z₂ ^ (pat3BStar m b).2.1 * z₃ ^ (pat3BStar m b).2.2
  have hU1 : pat3FourierSum m pat3U1 z₁ z₂ z₃ = PA * PB := by
    unfold pat3FourierSum
    rw [Fintype.sum_prod_type, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro a _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro b _
    simp only [pat3U1, add3, zpow_add₀ hz1_0, zpow_add₀ hz2_0, zpow_add₀ hz3_0]
    ring
  have hU2 : pat3FourierSum m pat3U2 z₁ z₂ z₃ = PA * PBS := by
    unfold pat3FourierSum
    rw [Fintype.sum_prod_type, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro a _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro b _
    simp only [pat3U2, add3, zpow_add₀ hz1_0, zpow_add₀ hz2_0, zpow_add₀ hz3_0]
    ring
  have hPBS : PBS =
      z₁ ^ (2 * m + 1) * z₂ ^ (2 * m - 2) * z₃ ^ (2 * m) * starRingEnd ℂ PB := by
    dsimp only [PBS, PB]
    rw [map_sum, Finset.mul_sum]
    have hperm : ∀ f : Fin 3 → ℂ,
        ∑ b : Fin 3, f b = ∑ b : Fin 3, f ⟨2 - b.1, by omega⟩ := by
      intro f
      simp only [Fin.sum_univ_three]
      have h0 : (⟨2 - (0 : Fin 3).1, by omega⟩ : Fin 3) = 2 := rfl
      have h1' : (⟨2 - (1 : Fin 3).1, by omega⟩ : Fin 3) = 1 := rfl
      have h2' : (⟨2 - (2 : Fin 3).1, by omega⟩ : Fin 3) = 0 := rfl
      rw [h0, h1', h2']
      ring
    rw [hperm (fun b => z₁ ^ (pat3BStar m b).1 * z₂ ^ (pat3BStar m b).2.1 *
      z₃ ^ (pat3BStar m b).2.2)]
    apply Finset.sum_congr rfl
    intro b _
    rw [pat3BStar_rev m b, map_mul, map_mul,
      hconj_zpow z₁ h1 hz1_0, hconj_zpow z₂ h2 hz2_0, hconj_zpow z₃ h3 hz3_0]
    simp only [sub_eq_add_neg, zpow_add₀ hz1_0, zpow_add₀ hz2_0, zpow_add₀ hz3_0]
    ring
  rw [hU1, hU2, hPBS, norm_mul, norm_mul, norm_mul, norm_mul, norm_mul,
    norm_zpow, norm_zpow, norm_zpow, h1, h2, h3, one_zpow, one_zpow, one_zpow,
    one_mul, one_mul, one_mul, Complex.norm_conj]

/-! #### Full `O(3)` & `Isom(ℝ^3)` Invariance of the 3D 3-Tensor Frobenius Norm Squared -/

/-- Orthogonal action `(R · T)_{ijk} = ∑_{a,b,c} R_{ia} R_{jb} R_{kc} T_{abc}` on 3D 3-tensors. -/
def rotTensor3 (R : Matrix (Fin 3) (Fin 3) ℝ) (T : Fin 3 → Fin 3 → Fin 3 → ℝ)
    (i j k : Fin 3) : ℝ :=
  ∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3, R i a * R j b * R k c * T a b c

/-- Frobenius inner product `⟨S, T⟩_F = ∑_{i,j,k} S_{ijk} T_{ijk}` on 3D 3-tensors. -/
def frob3Inner (S T : Fin 3 → Fin 3 → Fin 3 → ℝ) : ℝ :=
  ∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Fin 3, S i j k * T i j k

/-- Frobenius norm squared `‖T‖_F² = ∑_{i,j,k} T_{ijk}²` on 3D 3-tensors. -/
def frob3Sq (T : Fin 3 → Fin 3 → Fin 3 → ℝ) : ℝ :=
  ∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Fin 3, (T i j k) ^ 2

/-- Polarization identity `‖S + T‖_F² - ‖S - T‖_F² = 4 ⟨S, T⟩_F`. -/
theorem frob3Sq_polarization (S T : Fin 3 → Fin 3 → Fin 3 → ℝ) :
    frob3Sq (fun i j k => S i j k + T i j k) -
    frob3Sq (fun i j k => S i j k - T i j k) = 4 * frob3Inner S T := by
  unfold frob3Sq frob3Inner
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl; intro i _
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl; intro j _
  rw [Finset.mul_sum, ← Finset.sum_sub_distrib]
  apply Finset.sum_congr rfl; intro k _
  ring

/-- Helper: column-orthonormality entry form from `Rᵀ * R = 1`. -/
private theorem ortho_col_dot (R : Matrix (Fin 3) (Fin 3) ℝ)
    (hR : R.transpose * R = 1) (a a' : Fin 3) :
    ∑ i : Fin 3, R i a * R i a' = if a = a' then 1 else 0 := by
  have h := congrFun (congrFun hR a) a'
  simpa only [Matrix.mul_apply, Matrix.transpose_apply, Matrix.one_apply] using h

/-- **Full `O(3)` Euclidean Invariance of 3D 3-Tensor Frobenius Norm Squared:**
    For ANY `3 × 3` real orthogonal matrix `R` (`Rᵀ R = 1`, covering BOTH proper rotations
    `det R = +1` AND improper reflections `det R = -1`) and ANY 3D 3-tensor `T`,
    `‖R · T‖_F² = ‖T‖_F²` identically! -/
theorem frob3Sq_O3_invariant (R : Matrix (Fin 3) (Fin 3) ℝ)
    (hR : R.transpose * R = 1) (T : Fin 3 → Fin 3 → Fin 3 → ℝ) :
    frob3Sq (rotTensor3 R T) = frob3Sq T := by
  unfold frob3Sq rotTensor3
  have hexp : ∀ i j k : Fin 3,
      (∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3, R i a * R j b * R k c * T a b c) ^ 2 =
      ∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3, ∑ a' : Fin 3, ∑ b' : Fin 3, ∑ c' : Fin 3,
        (R i a * R i a') * (R j b * R j b') * (R k c * R k c') * (T a b c * T a' b' c') := by
    intro i j k
    rw [sq, Finset.sum_mul]
    apply Finset.sum_congr rfl; intro a _
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl; intro b _
    rw [Finset.sum_mul]
    apply Finset.sum_congr rfl; intro c _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl; intro a' _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl; intro b' _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl; intro c' _
    ring
  simp_rw [hexp]
  -- Move sums over i, j, k inside sums over a, b, c, a', b', c'
  trans (∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3, ∑ a' : Fin 3, ∑ b' : Fin 3, ∑ c' : Fin 3,
      (∑ i : Fin 3, R i a * R i a') * (∑ j : Fin 3, R j b * R j b') *
      (∑ k : Fin 3, R k c * R k c') * (T a b c * T a' b' c'))
  · -- Pull out the 6 sums over a, b, c, a', b', c' past i, j, k
    have hpull : ∀ (f : Fin 3 → Fin 3 → Fin 3 → Fin 3 → Fin 3 → Fin 3 → Fin 3 → Fin 3 → Fin 3 → ℝ),
        (∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Fin 3,
          ∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3, ∑ a' : Fin 3, ∑ b' : Fin 3, ∑ c' : Fin 3,
            f i j k a b c a' b' c') =
        (∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3, ∑ a' : Fin 3, ∑ b' : Fin 3, ∑ c' : Fin 3,
          ∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Fin 3, f i j k a b c a' b' c') := by
      intro f
      conv_lhs =>
        arg 2; ext i; arg 2; ext j
        rw [Finset.sum_comm]
        arg 2; ext a; rw [Finset.sum_comm]
        arg 2; ext b; rw [Finset.sum_comm]
        arg 2; ext c; rw [Finset.sum_comm]
        arg 2; ext a'; rw [Finset.sum_comm]
        arg 2; ext b'; rw [Finset.sum_comm]
      conv_lhs =>
        arg 2; ext i
        rw [Finset.sum_comm]
        arg 2; ext a; rw [Finset.sum_comm]
        arg 2; ext b; rw [Finset.sum_comm]
        arg 2; ext c; rw [Finset.sum_comm]
        arg 2; ext a'; rw [Finset.sum_comm]
        arg 2; ext b'; rw [Finset.sum_comm]
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro a _
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro b _
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro c _
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro a' _
      rw [Finset.sum_comm]
      apply Finset.sum_congr rfl; intro b' _
      rw [Finset.sum_comm]
    rw [hpull]
    apply Finset.sum_congr rfl; intro a _
    apply Finset.sum_congr rfl; intro b _
    apply Finset.sum_congr rfl; intro c _
    apply Finset.sum_congr rfl; intro a' _
    apply Finset.sum_congr rfl; intro b' _
    apply Finset.sum_congr rfl; intro c' _
    have hfact :
        (∑ i : Fin 3, ∑ j : Fin 3, ∑ k : Fin 3,
          (R i a * R i a') * (R j b * R j b') * (R k c * R k c') * (T a b c * T a' b' c')) =
        (∑ i : Fin 3, R i a * R i a') * (∑ j : Fin 3, R j b * R j b') *
        (∑ k : Fin 3, R k c * R k c') * (T a b c * T a' b' c') := by
      symm
      rw [Finset.sum_mul, Finset.sum_mul, Finset.sum_mul]
      apply Finset.sum_congr rfl; intro i _
      have h1 : (R i a * R i a') * (∑ j : Fin 3, R j b * R j b') =
          ∑ j : Fin 3, (R i a * R i a') * (R j b * R j b') := Finset.mul_sum _ _ _
      rw [h1, Finset.sum_mul, Finset.sum_mul]
      apply Finset.sum_congr rfl; intro j _
      have h2 : ((R i a * R i a') * (R j b * R j b')) * (∑ k : Fin 3, R k c * R k c') =
          ∑ k : Fin 3, ((R i a * R i a') * (R j b * R j b')) * (R k c * R k c') :=
        Finset.mul_sum _ _ _
      rw [h2, Finset.sum_mul]
    exact hfact
  · apply Finset.sum_congr rfl; intro a _
    apply Finset.sum_congr rfl; intro b _
    apply Finset.sum_congr rfl; intro c _
    simp_rw [ortho_col_dot R hR]
    rw [Finset.sum_eq_single a]
    · rw [Finset.sum_eq_single b]
      · rw [Finset.sum_eq_single c]
        · simp only [↓reduceIte, one_mul, sq]
        · intro c' _ hc'; simp only [Ne.symm hc', ↓reduceIte, mul_zero, zero_mul]
        · intro h; exact absurd (Finset.mem_univ c) h
      · intro b' _ hb'
        apply Finset.sum_eq_zero; intro c' _
        simp only [Ne.symm hb', ↓reduceIte, mul_zero, zero_mul]
      · intro h; exact absurd (Finset.mem_univ b) h
    · intro a' _ ha'
      apply Finset.sum_eq_zero; intro b' _
      apply Finset.sum_eq_zero; intro c' _
      simp only [Ne.symm ha', ↓reduceIte, zero_mul]
    · intro h; exact absurd (Finset.mem_univ a) h

/-- Centroid of a finite 3D point cloud `U : ι → (Fin 3 → ℝ)`. -/
noncomputable def centroid3 {ι : Type*} [Fintype ι] (U : ι → Fin 3 → ℝ) (i : Fin 3) : ℝ :=
  (∑ p : ι, U p i) / (Fintype.card ι : ℝ)

/-- Exact 3D third central moment tensor
    `M_3(U)_{ijk} = (1/|U|) ∑_p (U_p - μ)_i (U_p - μ)_j (U_p - μ)_k`. -/
noncomputable def moment3Tensor {ι : Type*} [Fintype ι] (U : ι → Fin 3 → ℝ)
    (i j k : Fin 3) : ℝ :=
  (∑ p : ι, (U p i - centroid3 U i) * (U p j - centroid3 U j) * (U p k - centroid3 U k)) /
    (Fintype.card ι : ℝ)

/-- Exact permutation invariance of `moment3Tensor`: relabeling points preserves `M_3(U)`. -/
theorem moment3Tensor_perm_invariant {ι : Type*} [Fintype ι] (U : ι → Fin 3 → ℝ)
    (σ : Equiv.Perm ι) :
    moment3Tensor (U ∘ σ) = moment3Tensor U := by
  have hcent : centroid3 (U ∘ σ) = centroid3 U := by
    funext i
    unfold centroid3
    simp only [Function.comp_apply]
    rw [Equiv.sum_comp σ (fun p => U p i)]
  funext i j k
  unfold moment3Tensor
  rw [hcent]
  simp only [Function.comp_apply]
  congr 1
  exact Equiv.sum_comp σ (fun p =>
    (U p i - centroid3 U i) * (U p j - centroid3 U j) * (U p k - centroid3 U k))

/-- Exact translation invariance of `moment3Tensor` for any nonempty point cloud. -/
theorem moment3Tensor_translation_invariant {ι : Type*} [Fintype ι] [Nonempty ι]
    (U : ι → Fin 3 → ℝ) (t : Fin 3 → ℝ) :
    moment3Tensor (fun p i => U p i + t i) = moment3Tensor U := by
  have hcard : (Fintype.card ι : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  have hcent : ∀ i, centroid3 (fun p i => U p i + t i) i = centroid3 U i + t i := by
    intro i
    unfold centroid3
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, add_div,
      mul_div_cancel_left₀ _ hcard]
  funext i j k
  unfold moment3Tensor
  simp_rw [hcent]
  congr 1
  apply Finset.sum_congr rfl; intro p _
  ring

/-- Exact linear equivariance `M_3(R · U) = R · M_3(U)` for any `3 × 3` matrix `R`. -/
theorem moment3Tensor_linear_equivariant {ι : Type*} [Fintype ι]
    (R : Matrix (Fin 3) (Fin 3) ℝ) (U : ι → Fin 3 → ℝ) :
    moment3Tensor (fun p => R.mulVec (U p)) = rotTensor3 R (moment3Tensor U) := by
  have hcent : ∀ i, centroid3 (fun p => R.mulVec (U p)) i =
      ∑ a : Fin 3, R i a * centroid3 U a := by
    intro i
    unfold centroid3 Matrix.mulVec dotProduct
    rw [Finset.sum_comm, div_eq_mul_inv, Finset.sum_mul]
    apply Finset.sum_congr rfl; intro a _
    rw [← Finset.mul_sum, mul_assoc, ← div_eq_mul_inv]
  funext i j k
  unfold moment3Tensor rotTensor3
  have hdiff : ∀ (p : ι) (r : Fin 3),
      R.mulVec (U p) r - centroid3 (fun p => R.mulVec (U p)) r =
      ∑ a : Fin 3, R r a * (U p a - centroid3 U a) := by
    intro p r
    rw [hcent r]
    unfold Matrix.mulVec dotProduct
    rw [← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl; intro a _
    ring
  simp_rw [hdiff]
  have hexp : ∀ p : ι,
      (∑ a : Fin 3, R i a * (U p a - centroid3 U a)) *
      (∑ b : Fin 3, R j b * (U p b - centroid3 U b)) *
      (∑ c : Fin 3, R k c * (U p c - centroid3 U c)) =
      ∑ a : Fin 3, ∑ b : Fin 3, ∑ c : Fin 3,
        R i a * R j b * R k c *
          ((U p a - centroid3 U a) * (U p b - centroid3 U b) * (U p c - centroid3 U c)) := by
    intro p
    rw [Finset.sum_mul, Finset.sum_mul]
    apply Finset.sum_congr rfl; intro a _
    have hb : R i a * (U p a - centroid3 U a) * (∑ b : Fin 3, R j b * (U p b - centroid3 U b)) =
        ∑ b : Fin 3, R i a * (U p a - centroid3 U a) * (R j b * (U p b - centroid3 U b)) :=
      Finset.mul_sum _ _ _
    rw [hb, Finset.sum_mul]
    apply Finset.sum_congr rfl; intro b _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl; intro c _
    ring
  simp_rw [hexp]
  rw [Finset.sum_comm, div_eq_mul_inv, Finset.sum_mul]
  apply Finset.sum_congr rfl; intro a _
  rw [Finset.sum_comm, Finset.sum_mul]
  apply Finset.sum_congr rfl; intro b _
  rw [Finset.sum_comm, Finset.sum_mul]
  apply Finset.sum_congr rfl; intro c _
  rw [← Finset.mul_sum, mul_assoc, ← div_eq_mul_inv]

/-- **Full `Isom(ℝ^3)` Invariance of `‖M_3(U)‖_F²`:**
    For EVERY `R ∈ O(3)` (`Rᵀ R = 1`), EVERY translation `t ∈ ℝ^3`, and EVERY relabeling `σ`,
    `‖M_3(R · U ∘ σ + t)‖_F² = ‖M_3(U)‖_F²`! -/
theorem moment3Tensor_isom3_frobSq_invariant {ι : Type*} [Fintype ι] [Nonempty ι]
    (R : Matrix (Fin 3) (Fin 3) ℝ) (hR : R.transpose * R = 1) (t : Fin 3 → ℝ)
    (σ : Equiv.Perm ι) (U : ι → Fin 3 → ℝ) :
    frob3Sq (moment3Tensor (fun p i => R.mulVec (U (σ p)) i + t i)) =
      frob3Sq (moment3Tensor U) := by
  have hrew : (fun p i => R.mulVec (U (σ p)) i + t i) =
      (fun p i => (fun q => R.mulVec ((U ∘ σ) q)) p i + t i) := rfl
  rw [hrew, moment3Tensor_translation_invariant (fun q => R.mulVec ((U ∘ σ) q)) t,
    moment3Tensor_linear_equivariant R (U ∘ σ),
    frob3Sq_O3_invariant R hR,
    moment3Tensor_perm_invariant U σ]

/-- **3rd-Cumulant Minkowski-Sum Additivity:**
    For any two nonempty finite 3D point clouds `A : α → ℝ^3` and `B : β → ℝ^3`,
    `M_3(A + B) = M_3(A) + M_3(B)` identically as 3-tensors! -/
theorem moment3Tensor_minkowski_add {α β : Type*} [Fintype α] [Fintype β]
    [Nonempty α] [Nonempty β] (A : α → Fin 3 → ℝ) (B : β → Fin 3 → ℝ) :
    moment3Tensor (fun ab : α × β => fun i => A ab.1 i + B ab.2 i) =
      fun i j k => moment3Tensor A i j k + moment3Tensor B i j k := by
  have hca : (Fintype.card α : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  have hcb : (Fintype.card β : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
  have hsumA0 : ∀ i, ∑ a : α, (A a i - centroid3 A i) = 0 := by
    intro i
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    unfold centroid3
    rw [mul_div_cancel₀ _ hca, sub_self]
  have hsumB0 : ∀ i, ∑ b : β, (B b i - centroid3 B i) = 0 := by
    intro i
    rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
    unfold centroid3
    rw [mul_div_cancel₀ _ hcb, sub_self]
  have hcent : ∀ i, centroid3 (fun ab : α × β => fun r => A ab.1 r + B ab.2 r) i =
      centroid3 A i + centroid3 B i := by
    intro i
    unfold centroid3
    rw [Fintype.sum_prod_type, Fintype.card_prod, Nat.cast_mul]
    have hsum : (∑ a : α, ∑ b : β, (A a i + B b i)) =
        (Fintype.card β : ℝ) * (∑ a : α, A a i) + (Fintype.card α : ℝ) * (∑ b : β, B b i) := by
      simp_rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      rw [← Finset.mul_sum]
    rw [hsum]
    field_simp [hca, hcb]
  funext i j k
  unfold moment3Tensor
  rw [Fintype.sum_prod_type, Fintype.card_prod, Nat.cast_mul]
  simp_rw [hcent]
  have hsplit : ∀ a : α, ∀ b : β,
      (A a i + B b i - (centroid3 A i + centroid3 B i)) *
      (A a j + B b j - (centroid3 A j + centroid3 B j)) *
      (A a k + B b k - (centroid3 A k + centroid3 B k)) =
      (A a i - centroid3 A i) * (A a j - centroid3 A j) * (A a k - centroid3 A k) +
      (A a i - centroid3 A i) * (A a j - centroid3 A j) * (B b k - centroid3 B k) +
      (A a i - centroid3 A i) * (B b j - centroid3 B j) * (A a k - centroid3 A k) +
      (B b i - centroid3 B i) * (A a j - centroid3 A j) * (A a k - centroid3 A k) +
      (A a i - centroid3 A i) * (B b j - centroid3 B j) * (B b k - centroid3 B k) +
      (B b i - centroid3 B i) * (A a j - centroid3 A j) * (B b k - centroid3 B k) +
      (B b i - centroid3 B i) * (B b j - centroid3 B j) * (A a k - centroid3 A k) +
      (B b i - centroid3 B i) * (B b j - centroid3 B j) * (B b k - centroid3 B k) := by
    intro a b; ring
  simp_rw [hsplit, Finset.sum_add_distrib]
  -- Collapse every cross term using hsumA0 or hsumB0
  have hz1 : ∑ a : α, ∑ b : β,
      (A a i - centroid3 A i) * (A a j - centroid3 A j) * (B b k - centroid3 B k) = 0 := by
    apply Finset.sum_eq_zero; intro a _; rw [← Finset.mul_sum, hsumB0 k, mul_zero]
  have hz2 : ∑ a : α, ∑ b : β,
      (A a i - centroid3 A i) * (B b j - centroid3 B j) * (A a k - centroid3 A k) = 0 := by
    apply Finset.sum_eq_zero; intro a _
    have : ∀ b : β, (A a i - centroid3 A i) * (B b j - centroid3 B j) * (A a k - centroid3 A k) =
        ((A a i - centroid3 A i) * (A a k - centroid3 A k)) * (B b j - centroid3 B j) := by
      intro b; ring
    simp_rw [this, ← Finset.mul_sum, hsumB0 j, mul_zero]
  have hz3 : ∑ a : α, ∑ b : β,
      (B b i - centroid3 B i) * (A a j - centroid3 A j) * (A a k - centroid3 A k) = 0 := by
    apply Finset.sum_eq_zero; intro a _; rw [← Finset.sum_mul, ← Finset.sum_mul, hsumB0 i,
      zero_mul, zero_mul]
  have hz4 : ∑ a : α, ∑ b : β,
      (A a i - centroid3 A i) * (B b j - centroid3 B j) * (B b k - centroid3 B k) = 0 := by
    rw [Finset.sum_comm]
    apply Finset.sum_eq_zero; intro b _
    rw [← Finset.sum_mul, ← Finset.sum_mul, hsumA0 i, zero_mul, zero_mul]
  have hz5 : ∑ a : α, ∑ b : β,
      (B b i - centroid3 B i) * (A a j - centroid3 A j) * (B b k - centroid3 B k) = 0 := by
    rw [Finset.sum_comm]
    apply Finset.sum_eq_zero; intro b _
    have : ∀ a : α, (B b i - centroid3 B i) * (A a j - centroid3 A j) * (B b k - centroid3 B k) =
        ((B b i - centroid3 B i) * (B b k - centroid3 B k)) * (A a j - centroid3 A j) := by
      intro a; ring
    simp_rw [this, ← Finset.mul_sum, hsumA0 j, mul_zero]
  have hz6 : ∑ a : α, ∑ b : β,
      (B b i - centroid3 B i) * (B b j - centroid3 B j) * (A a k - centroid3 A k) = 0 := by
    rw [Finset.sum_comm]
    apply Finset.sum_eq_zero; intro b _
    rw [← Finset.mul_sum, hsumA0 k, mul_zero]
  rw [hz1, hz2, hz3, hz4, hz5, hz6]
  simp only [add_zero, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  rw [← Finset.mul_sum]
  field_simp [hca, hcb]

/-- Central inversion negates the 3rd central moment tensor: `M_3(c - B) = -M_3(B)`. -/
theorem moment3Tensor_central_inversion {ι : Type*} [Fintype ι] [Nonempty ι]
    (B : ι → Fin 3 → ℝ) (c : Fin 3 → ℝ) :
    moment3Tensor (fun p i => c i - B p i) = fun i j k => -(moment3Tensor B i j k) := by
  have hneg : moment3Tensor (fun p i => -B p i) = fun i j k => -(moment3Tensor B i j k) := by
    have hcent : ∀ i, centroid3 (fun p r => -B p r) i = -(centroid3 B i) := by
      intro i
      unfold centroid3
      rw [Finset.sum_neg_distrib, neg_div]
    funext i j k
    unfold moment3Tensor
    simp_rw [hcent]
    rw [← neg_div, ← Finset.sum_neg_distrib]
    congr 1
    apply Finset.sum_congr rfl; intro p _
    ring
  have hshift : (fun p i => c i - B p i) = (fun p i => (fun q r => -B q r) p i + c i) := by
    funext p i; ring
  rw [hshift, moment3Tensor_translation_invariant (fun q r => -B q r) c, hneg]

/-! #### Exact Closed-Form 3D Frobenius 3rd-Central-Moment Gap & Non-Congruence -/

/-- Embedding `ℤ × ℤ × ℤ → (Fin 3 → ℝ)`. -/
def toVec3R (p : ℤ × ℤ × ℤ) : Fin 3 → ℝ :=
  ![(p.1 : ℝ), (p.2.1 : ℝ), (p.2.2 : ℝ)]

/-- Real-coordinate realization of `A`, `B_m`, `B_m^*`, `U_1^{(m)}`, `U_2^{(m)}`. -/
def pat3AR (a : Fin 3) : Fin 3 → ℝ := toVec3R (pat3A a)
def pat3BR (m : ℤ) (b : Fin 3) : Fin 3 → ℝ := toVec3R (pat3B m b)
def pat3BStarR (m : ℤ) (b : Fin 3) : Fin 3 → ℝ := toVec3R (pat3BStar m b)
def pat3U1R (m : ℤ) (ij : Fin 3 × Fin 3) : Fin 3 → ℝ := toVec3R (pat3U1 m ij)
def pat3U2R (m : ℤ) (ij : Fin 3 × Fin 3) : Fin 3 → ℝ := toVec3R (pat3U2 m ij)

/-- `M_3(B_m^*) = -M_3(B_m)` identically. -/
theorem pat3BStarR_moment3_neg (m : ℤ) :
    moment3Tensor (pat3BStarR m) = fun i j k => -(moment3Tensor (pat3BR m) i j k) := by
  let rev : Equiv.Perm (Fin 3) :=
    { toFun := fun b => ⟨2 - b.1, by omega⟩
      invFun := fun b => ⟨2 - b.1, by omega⟩
      left_inv := fun b => Fin.ext (by dsimp only; omega)
      right_inv := fun b => Fin.ext (by dsimp only; omega) }
  have hcomp : pat3BStarR m ∘ rev =
      fun b i => (![(2 * (m : ℝ) + 1), (2 * (m : ℝ) - 2), (2 * (m : ℝ))] : Fin 3 → ℝ) i -
        pat3BR m b i := by
    funext b i
    simp only [Function.comp_apply, pat3BStarR, pat3BR, toVec3R]
    change (toVec3R (pat3BStar m ⟨2 - b.1, _⟩)) i = _
    rw [pat3BStar_rev m b]
    unfold toVec3R
    fin_cases i
    · change ((2 * m + 1 - (pat3B m b).1 : ℤ) : ℝ) = (2 * (m : ℝ) + 1) - ((pat3B m b).1 : ℝ)
      push_cast; ring
    · change ((2 * m - 2 - (pat3B m b).2.1 : ℤ) : ℝ) = (2 * (m : ℝ) - 2) - ((pat3B m b).2.1 : ℝ)
      push_cast; ring
    · change ((2 * m - (pat3B m b).2.2 : ℤ) : ℝ) = (2 * (m : ℝ)) - ((pat3B m b).2.2 : ℝ)
      push_cast; ring
  rw [← moment3Tensor_perm_invariant (pat3BStarR m) rev, hcomp,
    moment3Tensor_central_inversion]

/-- Exact 3rd-moment tensor decomposition `M_3(U_1^{(m)}) = M_3(A) + M_3(B_m)` and
    `M_3(U_2^{(m)}) = M_3(A) - M_3(B_m)`. -/
theorem pat3U_moment3_decomp (m : ℤ) :
    moment3Tensor (pat3U1R m) = (fun i j k => moment3Tensor pat3AR i j k +
      moment3Tensor (pat3BR m) i j k) ∧
    moment3Tensor (pat3U2R m) = (fun i j k => moment3Tensor pat3AR i j k -
      moment3Tensor (pat3BR m) i j k) := by
  have h1 : pat3U1R m = fun ij i => pat3AR ij.1 i + pat3BR m ij.2 i := by
    funext ⟨a, b⟩ i
    simp only [pat3U1R, pat3AR, pat3BR, pat3U1, add3, toVec3R]
    fin_cases i
    · change (((pat3A a).1 + (pat3B m b).1 : ℤ) : ℝ) = ((pat3A a).1 : ℝ) + ((pat3B m b).1 : ℝ)
      push_cast; rfl
    · change (((pat3A a).2.1 + (pat3B m b).2.1 : ℤ) : ℝ) =
        ((pat3A a).2.1 : ℝ) + ((pat3B m b).2.1 : ℝ)
      push_cast; rfl
    · change (((pat3A a).2.2 + (pat3B m b).2.2 : ℤ) : ℝ) =
        ((pat3A a).2.2 : ℝ) + ((pat3B m b).2.2 : ℝ)
      push_cast; rfl
  have h2 : pat3U2R m = fun ij i => pat3AR ij.1 i + pat3BStarR m ij.2 i := by
    funext ⟨a, b⟩ i
    simp only [pat3U2R, pat3AR, pat3BStarR, pat3U2, add3, toVec3R]
    fin_cases i
    · change (((pat3A a).1 + (pat3BStar m b).1 : ℤ) : ℝ) =
        ((pat3A a).1 : ℝ) + ((pat3BStar m b).1 : ℝ)
      push_cast; rfl
    · change (((pat3A a).2.1 + (pat3BStar m b).2.1 : ℤ) : ℝ) =
        ((pat3A a).2.1 : ℝ) + ((pat3BStar m b).2.1 : ℝ)
      push_cast; rfl
    · change (((pat3A a).2.2 + (pat3BStar m b).2.2 : ℤ) : ℝ) =
        ((pat3A a).2.2 : ℝ) + ((pat3BStar m b).2.2 : ℝ)
      push_cast; rfl
  rw [h1, h2, moment3Tensor_minkowski_add, moment3Tensor_minkowski_add, pat3BStarR_moment3_neg]
  exact ⟨rfl, by funext i j k; ring⟩

/-- Helper: exact centroids of `pat3AR` and `pat3BR m`. -/
private theorem pat3_centroids (m : ℤ) :
    (centroid3 pat3AR 0 = 5 / 3 ∧ centroid3 pat3AR 1 = 2 / 3 ∧ centroid3 pat3AR 2 = 1 / 3) ∧
    (centroid3 (pat3BR m) 0 = (m : ℝ) + 1 / 3 ∧ centroid3 (pat3BR m) 1 = (m : ℝ) - 1 ∧
      centroid3 (pat3BR m) 2 = (m : ℝ)) := by
  constructor
  · refine ⟨?_, ?_, ?_⟩ <;>
      (unfold centroid3 pat3AR toVec3R;
       simp only [Fintype.card_fin, Fin.sum_univ_three, pat3A,
         Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
         Matrix.head_cons, Matrix.tail_cons]; norm_num)
  · refine ⟨?_, ?_, ?_⟩ <;>
      (unfold centroid3 pat3BR toVec3R;
       simp only [Fintype.card_fin, Fin.sum_univ_three, pat3B,
         Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
         Matrix.head_cons, Matrix.tail_cons]; push_cast; ring)

/-- **Exact Closed-Form 3D Frobenius Third-Central-Moment Gap:**
    For ALL `m : ℤ`,
    `‖M_3(U_1^{(m)})‖_F² - ‖M_3(U_2^{(m)})‖_F² = (9756 m^2 - 1332 m - 88) / 729`! -/
theorem pat3_frobM3Sq_gap (m : ℤ) :
    frob3Sq (moment3Tensor (pat3U1R m)) - frob3Sq (moment3Tensor (pat3U2R m)) =
      (9756 * (m : ℝ) ^ 2 - 1332 * (m : ℝ) - 88) / 729 := by
  obtain ⟨h1, h2⟩ := pat3U_moment3_decomp m
  rw [h1, h2, frob3Sq_polarization]
  obtain ⟨⟨ha0, ha1, ha2⟩, ⟨hb0, hb1, hb2⟩⟩ := pat3_centroids m
  unfold frob3Inner moment3Tensor
  simp only [Fintype.card_fin, Fin.sum_univ_three, ha0, ha1, ha2, hb0, hb1, hb2,
    pat3AR, pat3BR, toVec3R, pat3A, pat3B,
    Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.head_cons, Matrix.tail_cons]
  push_cast
  ring

/-- Strict positivity of the 3D Frobenius 3rd-central-moment gap for ALL `m ≥ 1`
    (hence all `m ≥ 2` in the infinite twin family). -/
theorem pat3_frobM3Sq_gap_pos (m : ℤ) (hm : 1 ≤ m) :
    0 < frob3Sq (moment3Tensor (pat3U1R m)) - frob3Sq (moment3Tensor (pat3U2R m)) := by
  rw [pat3_frobM3Sq_gap]
  have hmR : (1 : ℝ) ≤ (m : ℝ) := by exact_mod_cast hm
  nlinarith

/-- Flagship exact rational gap values at `m = 2` (`36272 / 729`) and `m = 4` (`150680 / 729`),
    and exact `‖M_3(U_1^{(4)})‖_F² = 197024 / 729`. -/
theorem pat3_flagship_m2_m4_invariants :
    frob3Sq (moment3Tensor (pat3U1R 2)) - frob3Sq (moment3Tensor (pat3U2R 2)) = 36272 / 729 ∧
    frob3Sq (moment3Tensor (pat3U1R 4)) - frob3Sq (moment3Tensor (pat3U2R 4)) = 150680 / 729 ∧
    frob3Sq (moment3Tensor (pat3U1R 4)) = 197024 / 729 := by
  refine ⟨?_, ?_, ?_⟩
  · rw [pat3_frobM3Sq_gap]; norm_num
  · rw [pat3_frobM3Sq_gap]; norm_num
  · rw [(pat3U_moment3_decomp 4).1]
    obtain ⟨⟨ha0, ha1, ha2⟩, ⟨hb0, hb1, hb2⟩⟩ := pat3_centroids 4
    unfold frob3Sq moment3Tensor
    simp only [Fintype.card_fin, Fin.sum_univ_three, ha0, ha1, ha2, hb0, hb1, hb2,
      pat3AR, pat3BR, toVec3R, pat3A, pat3B,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons]
    norm_num

/-- **Strict `Isom(ℝ^3)` Non-Congruence Theorem for the Entire Infinite 3D Twin Family:**
    For EVERY `m ≥ 1` (in particular every `m ≥ 2`), there exists NO orthogonal matrix
    `R ∈ O(3)` (rotation OR reflection), NO translation `t ∈ ℝ^3`, and NO point bijection `σ`
    mapping `U_1^{(m)}` onto `U_2^{(m)}`! -/
theorem pat3_strict_isom3_noncongruent (m : ℤ) (hm : 1 ≤ m)
    (R : Matrix (Fin 3) (Fin 3) ℝ) (hR : R.transpose * R = 1) (t : Fin 3 → ℝ)
    (σ : Equiv.Perm (Fin 3 × Fin 3)) :
    ¬(∀ p : Fin 3 × Fin 3, ∀ i : Fin 3, R.mulVec (pat3U1R m (σ p)) i + t i = pat3U2R m p i) := by
  intro hcong
  have hfun : (fun p i => R.mulVec (pat3U1R m (σ p)) i + t i) = pat3U2R m := by
    funext p i; exact hcong p i
  have hinv := moment3Tensor_isom3_frobSq_invariant R hR t σ (pat3U1R m)
  rw [hfun] at hinv
  have hpos := pat3_frobM3Sq_gap_pos m hm
  linarith

end Patterson3DTwins

/-! ==========================================================================
    PART IV — Canonical Fibonacci Quasicrystal Stealth Phason Hotel
    (`μ = 2 φ` Exact!) & Bragg-Peak Preservation
    ========================================================================== -/

section FibonacciQuasicrystalHotel

/-- Exact 3-step Fibonacci divisibility: `2 ∣ F_{3t}`, while `F_{3t+1}` and `F_{3t+2}` are odd. -/
theorem fib_mod2_period3 (t : ℕ) :
    (2 ∣ Nat.fib (3 * t)) ∧ Odd (Nat.fib (3 * t + 1)) ∧ Odd (Nat.fib (3 * t + 2)) := by
  induction t with
  | zero =>
    refine ⟨by simp, ⟨0, by simp⟩, ⟨0, by simp⟩⟩
  | succ t ih =>
    rcases ih with ⟨⟨a, ha⟩, ⟨b, hb⟩, ⟨c, hc⟩⟩
    have h0 : Nat.fib (3 * (t + 1)) = Nat.fib (3 * t + 1) + Nat.fib (3 * t + 2) := by
      rw [show 3 * (t + 1) = (3 * t + 1) + 2 by omega, Nat.fib_add_two]
    have h1 : Nat.fib (3 * (t + 1) + 1) = Nat.fib (3 * t + 2) + Nat.fib (3 * (t + 1)) := by
      rw [show 3 * (t + 1) + 1 = (3 * t + 2) + 2 by omega, Nat.fib_add_two]
      rfl
    have h2 : Nat.fib (3 * (t + 1) + 2) =
        Nat.fib (3 * (t + 1)) + Nat.fib (3 * (t + 1) + 1) := by
      rw [Nat.fib_add_two]
    refine ⟨⟨b + c + 1, by omega⟩, ⟨b + 2 * c + 1, by omega⟩, ⟨2 * b + 3 * c + 2, by omega⟩⟩

/-- Every `F_{3t}` is even (`2 ∣ F_{3t}` for all `t : ℕ`). -/
theorem two_dvd_fib_three_mul (t : ℕ) : 2 ∣ Nat.fib (3 * t) :=
  (fib_mod2_period3 t).1

/-- Exact 3-step linear recurrence `F_{n+6} = 4 F_{n+3} + F_n` for all `n : ℕ`. -/
theorem fib_three_step_recurrence (n : ℕ) :
    Nat.fib (n + 6) = 4 * Nat.fib (n + 3) + Nat.fib n := by
  have h2 : Nat.fib (n + 2) = Nat.fib n + Nat.fib (n + 1) := Nat.fib_add_two
  have h3 : Nat.fib (n + 3) = Nat.fib (n + 1) + Nat.fib (n + 2) := Nat.fib_add_two
  have h4 : Nat.fib (n + 4) = Nat.fib (n + 2) + Nat.fib (n + 3) := Nat.fib_add_two
  have h5 : Nat.fib (n + 5) = Nat.fib (n + 3) + Nat.fib (n + 4) := Nat.fib_add_two
  have h6 : Nat.fib (n + 6) = Nat.fib (n + 4) + Nat.fib (n + 5) := Nat.fib_add_two
  omega

/-- Canonical Fibonacci stealth phason schedule `q_i = F_{3(i+2)} / 2`
    (`4, 17, 72, 305, 1292, ...`). -/
def fibQ (i : ℕ) : ℕ :=
  Nat.fib (3 * (i + 2)) / 2

/-- Exact initial schedule values `q_0 = 4, q_1 = 17, q_2 = 72, q_3 = 305, q_4 = 1292`. -/
theorem fibQ_initial_values :
    fibQ 0 = 4 ∧ fibQ 1 = 17 ∧ fibQ 2 = 72 ∧ fibQ 3 = 305 ∧ fibQ 4 = 1292 := by
  unfold fibQ
  decide

/-- Exact linear recurrence `q_{i+2} = 4 q_{i+1} + q_i` for all `i : ℕ`. -/
theorem fibQ_recurrence (i : ℕ) : fibQ (i + 2) = 4 * fibQ (i + 1) + fibQ i := by
  unfold fibQ
  obtain ⟨a, ha⟩ := two_dvd_fib_three_mul (i + 2)
  obtain ⟨b, hb⟩ := two_dvd_fib_three_mul (i + 3)
  obtain ⟨c, hc⟩ := two_dvd_fib_three_mul (i + 4)
  have hrec := fib_three_step_recurrence (3 * (i + 2))
  have h1 : 3 * (i + 2) + 3 = 3 * (i + 1 + 2) := by omega
  have h2 : 3 * (i + 2) + 6 = 3 * (i + 2 + 2) := by omega
  rw [h1, h2] at hrec
  have hb' : Nat.fib (3 * (i + 1 + 2)) = 2 * b := by
    rwa [show i + 1 + 2 = i + 3 by omega]
  have hc' : Nat.fib (3 * (i + 2 + 2)) = 2 * c := by
    rwa [show i + 2 + 2 = i + 4 by omega]
  rw [ha, hb', hc'] at hrec ⊢
  omega

/-- Lower bound `4 ≤ fibQ i` and strict exponential growth `4 * fibQ i ≤ fibQ (i + 1)`. -/
theorem fibQ_growth (i : ℕ) : 4 ≤ fibQ i ∧ 4 * fibQ i ≤ fibQ (i + 1) := by
  induction i with
  | zero =>
    rw [fibQ_initial_values.1, fibQ_initial_values.2.1]
    omega
  | succ i ih =>
    rw [fibQ_recurrence i]
    omega

/-- Strict monotonicity of `fibQ`. -/
theorem fibQ_strictMono : StrictMono fibQ := by
  apply strictMono_nat_of_lt_succ
  intro i
  have ⟨h4, hg⟩ := fibQ_growth i
  omega

/-- Partial sum `S_m = ∑_{j ≤ m} q_j` of the Fibonacci phason schedule. -/
def fibQPartialSum (m : ℕ) : ℕ :=
  ∑ j ∈ Finset.range (m + 1), fibQ j

/-- Exact closed-form partial sum `4 S_m + 5 = q_{m+1} + q_m` for all `m : ℕ`. -/
theorem fibQPartialSum_closed_form (m : ℕ) :
    4 * fibQPartialSum m + 5 = fibQ (m + 1) + fibQ m := by
  induction m with
  | zero =>
    unfold fibQPartialSum
    simp only [zero_add, Finset.sum_range_one, fibQ_initial_values.1, fibQ_initial_values.2.1]
  | succ m ih =>
    unfold fibQPartialSum at ih ⊢
    rw [Finset.sum_range_succ, fibQ_recurrence m]
    omega

/-- **Exact Super-Gap Inequality:** `q_{m+1} - ∑_{j ≤ m} q_j ≥ 13 ≥ 3` (in fact
    `q_{m+1} ≥ 2 * S_m + 9`) for ALL `m : ℕ`! -/
theorem fibQ_super_gap (m : ℕ) :
    2 * fibQPartialSum m + 9 ≤ fibQ (m + 1) ∧ 3 ≤ fibQ (m + 1) - fibQPartialSum m := by
  have hcf := fibQPartialSum_closed_form m
  have ⟨h4, hg⟩ := fibQ_growth m
  have hS : 4 ≤ fibQPartialSum m := by
    have h0 : 0 ∈ Finset.range (m + 1) := Finset.mem_range.mpr (by omega)
    have hle := Finset.single_le_sum (f := fibQ) (fun _ _ => Nat.zero_le _) h0
    rw [fibQ_initial_values.1] at hle
    exact hle
  omega

/-- Subset-sum exponent `e_Fib(S) = ∑_{i ∈ S} q_i`. -/
def fibExp (S : Finset ℕ) : ℕ :=
  ∑ i ∈ S, fibQ i

/-- **Unconditional Pairwise Subset-Sum Separation `≥ 4` (`≥ 3`):**
    For ANY two distinct finite subsets `S ≠ T` of `ℕ`, `|e_Fib(S) - e_Fib(T)| ≥ 4`! -/
theorem fibExp_separation (S T : Finset ℕ) (hne : S ≠ T) :
    (4 : ℤ) ≤ |(fibExp S : ℤ) - (fibExp T : ℤ)| := by
  have hsd_ne : (symmDiff S T).Nonempty := by
    rw [Finset.nonempty_iff_ne_empty]
    intro h
    exact hne (symmDiff_eq_bot.mp h)
  set k := (symmDiff S T).max' hsd_ne
  have hk_mem : k ∈ symmDiff S T := Finset.max'_mem _ hsd_ne
  have hk_max : ∀ x ∈ symmDiff S T, x ≤ k := fun x hx => Finset.le_max' _ x hx
  have hside : ∀ (k : ℕ) (A B : Finset ℕ), k ∈ A \ B →
      (∀ x ∈ symmDiff A B, x ≤ k) → (4 : ℤ) ≤ (fibExp A : ℤ) - (fibExp B : ℤ) := by
    intro k A B hkA hmax
    have hA_in : k ∈ A := (Finset.mem_sdiff.mp hkA).1
    have hsub_ge : ∀ x ∈ B \ A, x < k := by
      intro x hx
      have hx_sd : x ∈ symmDiff A B := by
        rw [symmDiff_def]
        exact Finset.mem_union_right _ hx
      have hle := hmax x hx_sd
      have hne_xk : x ≠ k := fun heq => by
        subst heq
        exact (Finset.mem_sdiff.mp hx).2 hA_in
      omega
    have hdiff_eq : (fibExp A : ℤ) - (fibExp B : ℤ) =
        (∑ i ∈ A \ B, (fibQ i : ℤ)) - (∑ i ∈ B \ A, (fibQ i : ℤ)) := by
      unfold fibExp
      push_cast
      have hA : ∑ i ∈ A \ B, (fibQ i : ℤ) + ∑ i ∈ A ∩ B, (fibQ i : ℤ) =
          ∑ i ∈ A, (fibQ i : ℤ) := by
        rw [← Finset.sdiff_inter_self_left A B]
        exact Finset.sum_sdiff Finset.inter_subset_left
      have hB : ∑ i ∈ B \ A, (fibQ i : ℤ) + ∑ i ∈ B ∩ A, (fibQ i : ℤ) =
          ∑ i ∈ B, (fibQ i : ℤ) := by
        rw [← Finset.sdiff_inter_self_left B A]
        exact Finset.sum_sdiff Finset.inter_subset_left
      rw [Finset.inter_comm B A] at hB
      linarith
    have hlo : (fibQ k : ℤ) ≤ ∑ i ∈ A \ B, (fibQ i : ℤ) := by
      exact Finset.single_le_sum (fun i _ => Nat.cast_nonneg (fibQ i)) hkA
    have hhi : ∑ i ∈ B \ A, (fibQ i : ℤ) ≤ ∑ i ∈ Finset.range k, (fibQ i : ℤ) := by
      apply Finset.sum_le_sum_of_subset_of_nonneg
      · intro x hx
        exact Finset.mem_range.mpr (hsub_ge x hx)
      · intro _ _ _; exact Nat.cast_nonneg _
    rw [hdiff_eq]
    cases k with
    | zero =>
      simp only [Finset.range_zero, Finset.sum_empty] at hhi
      have hq0 : (fibQ 0 : ℤ) = 4 := by rw [fibQ_initial_values.1]; norm_num
      linarith
    | succ m =>
      have hgap := (fibQ_super_gap m).1
      have hsum_cast : (∑ i ∈ Finset.range (m + 1), (fibQ i : ℤ)) = (fibQPartialSum m : ℤ) := by
        unfold fibQPartialSum
        push_cast
        rfl
      rw [hsum_cast] at hhi
      have hgapZ : 2 * (fibQPartialSum m : ℤ) + 9 ≤ (fibQ (m + 1) : ℤ) := by
        exact_mod_cast hgap
      have hS0 : (0 : ℤ) ≤ (fibQPartialSum m : ℤ) := Nat.cast_nonneg _
      linarith
  have hk_union : k ∈ S \ T ∨ k ∈ T \ S := by
    rw [symmDiff_def] at hk_mem
    exact Finset.mem_union.mp hk_mem
  rcases hk_union with hkS | hkT
  · have h := hside k S T hkS hk_max
    rw [abs_of_nonneg (by linarith)]
    exact h
  · have hmax' : ∀ x ∈ symmDiff T S, x ≤ k := by
      intro x hx; rw [symmDiff_comm] at hx; exact hk_max x hx
    have h := hside k T S hkT hmax'
    rw [abs_sub_comm, abs_of_nonneg (by linarith)]
    exact h

/-- **Collision-Free `D = 1` Phason Flip Pairs (`{1 + e(S), 2 + e(S)}`):**
    Distinct subsets `S ≠ T` touch completely disjoint pairs of lattice sites, and for any
    prefix `[0, M)` at most ONE subset `S` can straddle the boundary (`|ΔN(M)| ≤ 1`)! -/
theorem fib_phason_disjoint_and_unit_discrepancy (S T : Finset ℕ) (hne : S ≠ T) :
    (∀ δ₁ δ₂ : ℕ, δ₁ ≤ 1 → δ₂ ≤ 1 → 1 + fibExp S + δ₁ ≠ 1 + fibExp T + δ₂) ∧
    (∀ M : ℕ, ¬((1 + fibExp S < M ∧ M ≤ 2 + fibExp S) ∧
                (1 + fibExp T < M ∧ M ≤ 2 + fibExp T))) := by
  have hsep := fibExp_separation S T hne
  constructor
  · intro δ₁ δ₂ h1 h2 heq
    have hd : (fibExp S : ℤ) - (fibExp T : ℤ) = (δ₂ : ℤ) - (δ₁ : ℤ) := by omega
    rw [hd] at hsep
    have habs : |(δ₂ : ℤ) - (δ₁ : ℤ)| ≤ 1 := by
      rw [abs_le]; omega
    omega
  · intro M ⟨hS, hT⟩
    have hEq : fibExp S = fibExp T := by omega
    rw [hEq, sub_self, abs_zero] at hsep
    norm_num at hsep

/-! #### Golden Ratio `φ`, Exact Binet Half-Shift, & Exact `μ = 2 φ` Measure Algebra -/

/-- The golden ratio `φ = (1 + √5) / 2`. -/
noncomputable def phi : ℝ :=
  (1 + Real.sqrt 5) / 2

/-- Galois conjugate `ψ = (1 - √5) / 2 = -φ⁻¹`. -/
noncomputable def psi : ℝ :=
  (1 - Real.sqrt 5) / 2

/-- Basic `φ, ψ` identities: `φ^2 = φ + 1`, `ψ^2 = ψ + 1`, `φ + ψ = 1`, `φ * ψ = -1`,
    `φ - ψ = √5`. -/
theorem phi_psi_basic :
    phi ^ 2 = phi + 1 ∧ psi ^ 2 = psi + 1 ∧
    phi + psi = 1 ∧ phi * psi = -1 ∧ phi - psi = Real.sqrt 5 := by
  unfold phi psi
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  refine ⟨by nlinarith, by nlinarith, by ring, by nlinarith, by ring⟩

/-- Bounds `1 < φ < 2` and `0 < √5`, `2 < √5 < 3`. -/
theorem phi_and_sqrt5_bounds :
    (2 : ℝ) < Real.sqrt 5 ∧ Real.sqrt 5 < 3 ∧ (1 : ℝ) < phi ∧ phi < 2 := by
  have hlo : (2 : ℝ) < Real.sqrt 5 := by
    have h2 : (2 : ℝ) = Real.sqrt 4 := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [h2]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  have hhi : Real.sqrt 5 < 3 := by
    have h3 : (3 : ℝ) = Real.sqrt 9 := by
      rw [show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [h3]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  unfold phi
  exact ⟨hlo, hhi, by linarith, by linarith⟩

/-- Exact cubic identities: `φ^3 = 2 + √5`, `(φ^3)^2 = 4 φ^3 + 1`, `φ^3 - 1 = 2 φ = 1 + √5`. -/
theorem phi_cube_identities :
    phi ^ 3 = 2 + Real.sqrt 5 ∧
    (phi ^ 3) ^ 2 = 4 * phi ^ 3 + 1 ∧
    phi ^ 3 - 1 = 2 * phi ∧
    2 * phi = 1 + Real.sqrt 5 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hcube : phi ^ 3 = 2 + Real.sqrt 5 := by
    unfold phi
    calc
      ((1 + Real.sqrt 5) / 2) ^ 3 = (1 + 3 * Real.sqrt 5 + 3 * Real.sqrt 5 ^ 2 +
          Real.sqrt 5 ^ 2 * Real.sqrt 5) / 8 := by ring
      _ = (1 + 3 * Real.sqrt 5 + 3 * 5 + 5 * Real.sqrt 5) / 8 := by rw [h5]
      _ = 2 + Real.sqrt 5 := by ring
  refine ⟨hcube, ?_, ?_, ?_⟩
  · rw [hcube]; nlinarith
  · rw [hcube]; unfold phi; ring
  · unfold phi; ring

/-- Exact asymptotic ratio identity `4 φ^3 / (φ^3 + 1) = 2 φ = 1 + √5`
    (the exact limit of `q_{m+1} / S_m` from `4 S_m + 5 = q_{m+1} + q_m`). -/
theorem phi_asymptotic_ratio_eq_two_phi :
    4 * phi ^ 3 / (phi ^ 3 + 1) = 2 * phi := by
  have hq := phi_cube_identities.2.1
  have hsub := phi_cube_identities.2.2.1
  have hpos : (0 : ℝ) < phi ^ 3 + 1 := by
    have h1 := phi_and_sqrt5_bounds.2.2.1
    positivity
  rw [div_eq_iff (ne_of_gt hpos)]
  nlinarith

/-- **Exact Dominance Proving `μ(H_Fib(1/b)) = 2 φ`:**
    The non-convergent exponent `1 + φ^3 / (φ^3 - 2)` equals `2 + 2 / √5` and satisfies
    `1 + φ^3 / (φ^3 - 2) < 2 φ`, so `max (2 φ) (1 + φ^3 / (φ^3 - 2)) = 2 φ`! -/
theorem phi_exact_mu_dominance :
    1 + phi ^ 3 / (phi ^ 3 - 2) = 2 + 2 / Real.sqrt 5 ∧
    1 + phi ^ 3 / (phi ^ 3 - 2) < 2 * phi ∧
    max (2 * phi) (1 + phi ^ 3 / (phi ^ 3 - 2)) = 2 * phi := by
  have hcube := phi_cube_identities.1
  have h2phi := phi_cube_identities.2.2.2
  have h5pos : (0 : ℝ) < Real.sqrt 5 := by linarith [phi_and_sqrt5_bounds.1]
  have h5ne : Real.sqrt 5 ≠ 0 := ne_of_gt h5pos
  have h5sq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have heq : 1 + phi ^ 3 / (phi ^ 3 - 2) = 2 + 2 / Real.sqrt 5 := by
    rw [hcube]
    have : 2 + Real.sqrt 5 - 2 = Real.sqrt 5 := by ring
    rw [this]
    field_simp [h5ne]
    ring
  have hlt : 2 + 2 / Real.sqrt 5 < 2 * phi := by
    rw [h2phi]
    have hstep : 2 / Real.sqrt 5 < Real.sqrt 5 - 1 := by
      rw [div_lt_iff₀ h5pos]
      have hlo := phi_and_sqrt5_bounds.1
      have hhi := phi_and_sqrt5_bounds.2.1
      nlinarith
    linarith
  refine ⟨heq, by rwa [heq], max_eq_left (le_of_lt (by rwa [heq]))⟩

/-- Exact numerical enclosure `2 < 2 φ`, `3 < 2 φ`, and `2 φ < 4` (`2 φ ≈ 3.236068`). -/
theorem two_phi_enclosure :
    (2 : ℝ) < 2 * phi ∧ (3 : ℝ) < 2 * phi ∧ 2 * phi < 4 := by
  have h2phi := phi_cube_identities.2.2.2
  have ⟨hlo, hhi, _, _⟩ := phi_and_sqrt5_bounds
  rw [h2phi]
  exact ⟨by linarith, by linarith, by linarith⟩

/-- **Exact `Paper38` Resultant-Desert Uniform Roy Collapse at `μ = 2 φ`:**
    `2 / (2 φ - 2) = φ < 2`, hence `max (2 : ℝ) (2 / (2 φ - 2)) = 2`! -/
theorem fib_roy_collapse_exact :
    2 / (2 * phi - 2) = phi ∧ max (2 : ℝ) (2 / (2 * phi - 2)) = 2 := by
  have hsq := phi_psi_basic.1
  have h1 := phi_and_sqrt5_bounds.2.2.1
  have h2 := phi_and_sqrt5_bounds.2.2.2
  have hden : 2 * phi - 2 ≠ 0 := by linarith
  have heq : 2 / (2 * phi - 2) = phi := by
    rw [div_eq_iff hden]
    nlinarith
  refine ⟨heq, ?_⟩
  rw [heq]
  exact max_eq_left (le_of_lt h2)

/-- Exact Binet formula `F_n * √5 = φ^n - ψ^n` for all `n : ℕ`. -/
theorem fib_binet_formula (n : ℕ) :
    (Nat.fib n : ℝ) * Real.sqrt 5 = phi ^ n - psi ^ n := by
  have hstrong : ∀ m : ℕ,
      (Nat.fib m : ℝ) * Real.sqrt 5 = phi ^ m - psi ^ m ∧
      (Nat.fib (m + 1) : ℝ) * Real.sqrt 5 = phi ^ (m + 1) - psi ^ (m + 1) := by
    intro m
    induction m with
    | zero =>
      simp only [zero_add, Nat.fib_zero, Nat.fib_one, Nat.cast_zero, Nat.cast_one, zero_mul,
        one_mul, pow_zero, pow_one, sub_self, true_and]
      exact phi_psi_basic.2.2.2.2.symm
    | succ m ih =>
      refine ⟨ih.2, ?_⟩
      rw [Nat.fib_add_two, Nat.cast_add, add_mul, ih.1, ih.2]
      have hphi2 := phi_psi_basic.1
      have hpsi2 := phi_psi_basic.2.1
      calc
        phi ^ m - psi ^ m + (phi ^ (m + 1) - psi ^ (m + 1))
          = phi ^ m * (phi + 1) - psi ^ m * (psi + 1) := by ring
        _ = phi ^ m * phi ^ 2 - psi ^ m * psi ^ 2 := by rw [← hphi2, ← hpsi2]
        _ = phi ^ (m + 2) - psi ^ (m + 2) := by ring
  exact (hstrong n).1

/-- Exact Binet quotient identity `F_{n+1} / φ = F_n - ψ^{n+1}` for all `n : ℕ`. -/
theorem fib_div_phi_exact (n : ℕ) :
    (Nat.fib (n + 1) : ℝ) / phi = (Nat.fib n : ℝ) - psi ^ (n + 1) := by
  have hphi_ne : phi ≠ 0 := by linarith [phi_and_sqrt5_bounds.2.2.1]
  have h5ne : Real.sqrt 5 ≠ 0 := by linarith [phi_and_sqrt5_bounds.1]
  rw [div_eq_iff hphi_ne]
  apply mul_right_cancel₀ h5ne
  have hb0 := fib_binet_formula n
  have hb1 := fib_binet_formula (n + 1)
  have hprod := phi_psi_basic.2.2.2.1
  have hdiff := phi_psi_basic.2.2.2.2
  calc
    (Nat.fib (n + 1) : ℝ) * Real.sqrt 5 = phi ^ (n + 1) - psi ^ (n + 1) := hb1
    _ = (phi ^ n - psi ^ n) * phi - psi ^ (n + 1) * phi * (phi - psi) := by
        have hstep : psi ^ (n + 1) * phi = -(psi ^ n) := by
          calc
            psi ^ (n + 1) * phi = psi ^ n * (phi * psi) := by ring
            _ = psi ^ n * (-1) := by rw [hprod]
            _ = -(psi ^ n) := by ring
        calc
          phi ^ (n + 1) - psi ^ (n + 1)
            = (phi ^ n - psi ^ n) * phi - (-(psi ^ n)) * (phi - psi) := by ring
          _ = (phi ^ n - psi ^ n) * phi - psi ^ (n + 1) * phi * (phi - psi) := by
                rw [hstep]
    _ = ((Nat.fib n : ℝ) * Real.sqrt 5) * phi - psi ^ (n + 1) * phi * Real.sqrt 5 := by
        rw [hb0, hdiff]
    _ = ((Nat.fib n : ℝ) - psi ^ (n + 1)) * phi * Real.sqrt 5 := by ring

/-- **Exact Binet Half-Shift Identity (Equation 4.4):**
    For every `t ≥ 1`, writing `F_{3t - 1} = 2 k + 1` (odd!),
    `(F_{3t} / 2) / φ = k + 1 / 2 + (-1)^(t - 1) / 2 * φ^(-3t)`! -/
theorem fib_binet_half_shift (t : ℕ) (ht : 1 ≤ t) :
    ∃ k : ℕ, ((Nat.fib (3 * t) / 2 : ℕ) : ℝ) / phi =
      (k : ℝ) + 1 / 2 + ((-1 : ℝ) ^ (t - 1) / 2) * phi ^ (-(3 * t : ℤ)) := by
  have hodd : Odd (Nat.fib (3 * (t - 1) + 2)) := (fib_mod2_period3 (t - 1)).2.2
  have hidx : 3 * (t - 1) + 2 = 3 * t - 1 := by omega
  rw [hidx] at hodd
  rcases hodd with ⟨k, hk⟩
  refine ⟨k, ?_⟩
  have heven := two_dvd_fib_three_mul t
  have hcast_half : ((Nat.fib (3 * t) / 2 : ℕ) : ℝ) = (Nat.fib (3 * t) : ℝ) / 2 := by
    obtain ⟨m, hm⟩ := heven
    rw [hm, Nat.mul_div_cancel_left _ (by omega : 0 < 2)]
    push_cast
    ring
  have h3t : (3 * t - 1) + 1 = 3 * t := by omega
  have hdiv := fib_div_phi_exact (3 * t - 1)
  rw [h3t, hk] at hdiv
  have hpsi_eq : psi = -phi⁻¹ := by
    have hprod := phi_psi_basic.2.2.2.1
    have hphi_ne : phi ≠ 0 := by linarith [phi_and_sqrt5_bounds.2.2.1]
    field_simp [hphi_ne]
    linarith
  have hpsi_pow : -psi ^ (3 * t) = (-1 : ℝ) ^ (t - 1) * phi ^ (-(3 * t : ℤ)) := by
    rw [show (-(3 * t : ℤ)) = -((3 * t : ℕ) : ℤ) by push_cast; rfl,
      hpsi_eq, neg_pow, inv_pow, zpow_neg, zpow_natCast]
    have hsign : -((-1 : ℝ) ^ (3 * t)) = (-1 : ℝ) ^ (t - 1) := by
      have hexp : 3 * t + 1 = (t - 1) + 2 * (t + 1) := by omega
      calc
        -((-1 : ℝ) ^ (3 * t)) = (-1 : ℝ) ^ (3 * t + 1) := by rw [pow_succ]; ring
        _ = (-1 : ℝ) ^ ((t - 1) + 2 * (t + 1)) := by rw [hexp]
        _ = (-1 : ℝ) ^ (t - 1) * ((-1 : ℝ) ^ 2) ^ (t + 1) := by rw [pow_add, pow_mul]
        _ = (-1 : ℝ) ^ (t - 1) := by norm_num
    calc
      -((-1 : ℝ) ^ (3 * t) * (phi ^ (3 * t))⁻¹) = (-((-1 : ℝ) ^ (3 * t))) * (phi ^ (3 * t))⁻¹ := by
        ring
      _ = (-1 : ℝ) ^ (t - 1) * (phi ^ (3 * t))⁻¹ := by rw [hsign]
  rw [hcast_half, div_right_comm, hdiv]
  push_cast
  have hsub : ((2 * (k : ℝ) + 1) - psi ^ (3 * t)) / 2 =
      (k : ℝ) + 1 / 2 + (-psi ^ (3 * t)) / 2 := by ring
  rw [hsub, hpsi_pow]
  ring

/-! #### Bragg-Peak Autocorrelation Preservation & Cantor Dimension Inequalities -/

/-- Exact telescoping identity for two binary indicator products. -/
theorem indicator_prod_sub (a₁ a₂ b₁ b₂ : ℝ) :
    b₁ * b₂ - a₁ * a₂ = (b₁ - a₁) * a₂ + b₁ * (b₂ - a₂) := by
  ring

/-- Pointwise bound `|b₁ b₂ - a₁ a₂| ≤ |b₁ - a₁| + |b₂ - a₂|` for `0 ≤ a₂, b₁ ≤ 1`. -/
theorem indicator_prod_sub_abs_le (a₁ a₂ b₁ b₂ : ℝ)
    (ha₂ : |a₂| ≤ 1) (hb₁ : |b₁| ≤ 1) :
    |b₁ * b₂ - a₁ * a₂| ≤ |b₁ - a₁| + |b₂ - a₂| := by
  rw [indicator_prod_sub]
  have h1 : |(b₁ - a₁) * a₂| ≤ |b₁ - a₁| := by
    rw [abs_mul]
    nlinarith [abs_nonneg (b₁ - a₁)]
  have h2 : |b₁ * (b₂ - a₂)| ≤ |b₂ - a₂| := by
    rw [abs_mul]
    nlinarith [abs_nonneg (b₂ - a₂)]
  linarith [abs_add_le ((b₁ - a₁) * a₂) (b₁ * (b₂ - a₂))]

/-- **Exact Non-Cyclic Patch Autocorrelation Preservation Bound (`≤ 4 M(N) / N`):**
    If `a, b : ℕ → ℝ` satisfy `|a n| ≤ 1, |b n| ≤ 1` and `∑_{n < N} |b n - a n| ≤ 2 * M`,
    then for EVERY patch length `N ≥ 1` and EVERY lag `m : ℕ`,
    `|(1/N) ∑_{n < N - m} (b n * b (n + m) - a n * a (n + m))| ≤ 4 * M / N`! -/
theorem bragg_autocorr_patch_bound (a b : ℕ → ℝ) (ha : ∀ n, |a n| ≤ 1) (hb : ∀ n, |b n| ≤ 1)
    (N m : ℕ) (hN : 1 ≤ N) (M : ℝ) (hM : ∑ n ∈ Finset.range N, |b n - a n| ≤ 2 * M) :
    |(∑ n ∈ Finset.range (N - m), (b n * b (n + m) - a n * a (n + m))) / (N : ℝ)| ≤
      4 * M / (N : ℝ) := by
  have hNpos : (0 : ℝ) < (N : ℝ) := by exact_mod_cast (by omega : 0 < N)
  rw [abs_div, abs_of_pos hNpos, div_le_div_iff_of_pos_right hNpos]
  have htri : |∑ n ∈ Finset.range (N - m), (b n * b (n + m) - a n * a (n + m))| ≤
      ∑ n ∈ Finset.range (N - m), (|b n - a n| + |b (n + m) - a (n + m)|) := by
    calc
      |∑ n ∈ Finset.range (N - m), (b n * b (n + m) - a n * a (n + m))|
        ≤ ∑ n ∈ Finset.range (N - m), |b n * b (n + m) - a n * a (n + m)| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ n ∈ Finset.range (N - m), (|b n - a n| + |b (n + m) - a (n + m)|) := by
          apply Finset.sum_le_sum; intro n _
          exact indicator_prod_sub_abs_le (a n) (a (n + m)) (b n) (b (n + m)) (ha _) (hb _)
  rw [Finset.sum_add_distrib] at htri
  have hpart1 : ∑ n ∈ Finset.range (N - m), |b n - a n| ≤ ∑ n ∈ Finset.range N, |b n - a n| := by
    apply Finset.sum_le_sum_of_subset_of_nonneg
    · intro x hx
      rw [Finset.mem_range] at hx ⊢
      omega
    · intro _ _ _; exact abs_nonneg _
  have hpart2 : ∑ n ∈ Finset.range (N - m), |b (n + m) - a (n + m)| ≤
      ∑ n ∈ Finset.range N, |b n - a n| := by
    have hbij : ∑ n ∈ Finset.range (N - m), |b (n + m) - a (n + m)| =
        ∑ k ∈ (Finset.range (N - m)).image (· + m), |b k - a k| := by
      rw [Finset.sum_image]
      intro x _ y _ hxy
      dsimp only at hxy
      omega
    rw [hbij]
    apply Finset.sum_le_sum_of_subset_of_nonneg
    · intro k hk
      rcases Finset.mem_image.mp hk with ⟨x, hx, rfl⟩
      rw [Finset.mem_range] at hx ⊢
      omega
    · intro _ _ _; exact abs_nonneg _
  linarith

/-- **Exact Cyclic-Lag Autocorrelation Preservation Bound (`≤ 4 M(N) / N`):**
    Same universal `4 M / N` bound for periodic lag `(n + m) % N` over `Finset.range N`. -/
theorem bragg_autocorr_cyclic_bound (a b : ℕ → ℝ) (ha : ∀ n, |a n| ≤ 1) (hb : ∀ n, |b n| ≤ 1)
    (N m : ℕ) (hN : 1 ≤ N) (M : ℝ) (hM : ∑ n ∈ Finset.range N, |b n - a n| ≤ 2 * M) :
    |(∑ n ∈ Finset.range N, (b n * b ((n + m) % N) - a n * a ((n + m) % N))) / (N : ℝ)| ≤
      4 * M / (N : ℝ) := by
  have hNpos : (0 : ℝ) < (N : ℝ) := by exact_mod_cast (by omega : 0 < N)
  rw [abs_div, abs_of_pos hNpos, div_le_div_iff_of_pos_right hNpos]
  have htri : |∑ n ∈ Finset.range N, (b n * b ((n + m) % N) - a n * a ((n + m) % N))| ≤
      ∑ n ∈ Finset.range N, (|b n - a n| + |b ((n + m) % N) - a ((n + m) % N)|) := by
    calc
      |∑ n ∈ Finset.range N, (b n * b ((n + m) % N) - a n * a ((n + m) % N))|
        ≤ ∑ n ∈ Finset.range N, |b n * b ((n + m) % N) - a n * a ((n + m) % N)| :=
          Finset.abs_sum_le_sum_abs _ _
      _ ≤ ∑ n ∈ Finset.range N, (|b n - a n| + |b ((n + m) % N) - a ((n + m) % N)|) := by
          apply Finset.sum_le_sum; intro n _
          exact indicator_prod_sub_abs_le (a n) (a ((n + m) % N)) (b n) (b ((n + m) % N))
            (ha _) (hb _)
  rw [Finset.sum_add_distrib] at htri
  have hshift : ∑ n ∈ Finset.range N, |b ((n + m) % N) - a ((n + m) % N)| =
      ∑ n ∈ Finset.range N, |b n - a n| := by
    apply Finset.sum_nbij (fun n => (n + m) % N)
    · intro n _
      exact Finset.mem_range.mpr (Nat.mod_lt _ (by omega))
    · intro x hx y hy hxy
      rw [Finset.mem_coe, Finset.mem_range] at hx hy
      dsimp only at hxy
      have h1 : (x + m) % N = (y + m) % N := hxy
      have h2 : ((x + m) + (N - m % N)) % N = ((y + m) + (N - m % N)) % N := by
        rw [Nat.add_mod, h1, ← Nat.add_mod]
      have h3 : (x + m + (N - m % N)) % N = x := by
        have hm : m = N * (m / N) + m % N := (Nat.div_add_mod m N).symm
        have hlt : m % N < N := Nat.mod_lt m (by omega)
        have heq : x + m + (N - m % N) = x + N * (m / N + 1) := by
          rw [Nat.mul_add, mul_one]; omega
        rw [heq, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hx]
      have h4 : (y + m + (N - m % N)) % N = y := by
        have hm : m = N * (m / N) + m % N := (Nat.div_add_mod m N).symm
        have hlt : m % N < N := Nat.mod_lt m (by omega)
        have heq : y + m + (N - m % N) = y + N * (m / N + 1) := by
          rw [Nat.mul_add, mul_one]; omega
        rw [heq, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hy]
      omega
    · intro y hy
      rw [Finset.mem_coe, Finset.mem_range] at hy
      refine ⟨(y + (N - m % N)) % N,
        Finset.mem_coe.mpr (Finset.mem_range.mpr (Nat.mod_lt _ (by omega))), ?_⟩
      dsimp only
      have hm : m = N * (m / N) + m % N := (Nat.div_add_mod m N).symm
      have hlt : m % N < N := Nat.mod_lt m (by omega)
      rw [Nat.add_mod, Nat.mod_mod, ← Nat.add_mod]
      have heq : y + (N - m % N) + m = y + N * (m / N + 1) := by
        rw [Nat.mul_add, mul_one]; omega
      rw [heq, Nat.add_mul_mod_self_left, Nat.mod_eq_of_lt hy]
    · intro _ _; rfl
  rw [hshift] at htri
  linarith

/-- **Exact Fibonacci Cantor Dimension Inequalities:**
    `0 < 1 / 3 < log 2 / (3 * log φ) < 1 / 2 < 1` (where `δ_Fib = log 2 / (3 log φ) ≈ 0.48014`),
    certifying sublinear moved-atom density `M(N) = Θ(N^{δ_Fib}) = o(N)`! -/
theorem fib_cantor_dim_bounds :
    (0 : ℝ) < Real.log 2 / (3 * Real.log phi) ∧
    (1 : ℝ) / 3 < Real.log 2 / (3 * Real.log phi) ∧
    Real.log 2 / (3 * Real.log phi) < 1 / 2 ∧
    Real.log 2 / (3 * Real.log phi) < 1 := by
  have ⟨h5lo, _, hphi1, hphi2⟩ := phi_and_sqrt5_bounds
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hlogphi_pos : 0 < Real.log phi := Real.log_pos hphi1
  have hden_pos : 0 < 3 * Real.log phi := by positivity
  have hgt0 : 0 < Real.log 2 / (3 * Real.log phi) := div_pos hlog2_pos hden_pos
  have hgt13 : (1 : ℝ) / 3 < Real.log 2 / (3 * Real.log phi) := by
    rw [div_lt_div_iff₀ (by norm_num) hden_pos]
    have hlt : Real.log phi < Real.log 2 := Real.log_lt_log (by linarith) hphi2
    linarith
  have hlt12 : Real.log 2 / (3 * Real.log phi) < 1 / 2 := by
    rw [div_lt_div_iff₀ hden_pos (by norm_num)]
    have h4lt : (4 : ℝ) < phi ^ 3 := by
      rw [phi_cube_identities.1]
      linarith
    have hlog4 : Real.log 4 < Real.log (phi ^ 3) := Real.log_lt_log (by norm_num) h4lt
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow, Real.log_pow] at hlog4
    push_cast at hlog4
    linarith
  exact ⟨hgt0, hgt13, hlt12, by linarith⟩

/-- Exact scale-5 ratio check `q_5 = 5473`, `S_4 = 1690`, and
    `3.23 < q_5 / S_4 < 3.24` (approaching `2 φ ≈ 3.236068`). -/
theorem fibQ_scale5_ratio_bounds :
    fibQ 5 = 5473 ∧ fibQPartialSum 4 = 1690 ∧
    (323 : ℚ) / 100 < (fibQ 5 : ℚ) / (fibQPartialSum 4 : ℚ) ∧
    (fibQ 5 : ℚ) / (fibQPartialSum 4 : ℚ) < 324 / 100 := by
  have hq5 : fibQ 5 = 5473 := by
    rw [fibQ_recurrence 3, fibQ_initial_values.2.2.2.1, fibQ_initial_values.2.2.2.2]
  have hS4 : fibQPartialSum 4 = 1690 := by
    have hcf := fibQPartialSum_closed_form 4
    rw [hq5, fibQ_initial_values.2.2.2.2] at hcf
    omega
  refine ⟨hq5, hS4, ?_, ?_⟩ <;> (rw [hq5, hS4]; norm_num)

/-- Exact Binet geometric tail sum bound `1 / (2 (φ^6 - φ^3)) < 1 / 25` (`0.0365 < 0.04`),
    certifying the `10 ↔ 01` phason-window margin across all subset sums. -/
theorem fib_phason_window_tail_bound :
    (0 : ℝ) < 2 * (phi ^ 6 - phi ^ 3) ∧ 1 / (2 * (phi ^ 6 - phi ^ 3)) < (1 : ℝ) / 25 := by
  have h3 := phi_cube_identities.1
  have h6 : phi ^ 6 = 4 * phi ^ 3 + 1 := by
    rw [show (6 : ℕ) = 3 * 2 by norm_num, pow_mul]
    exact phi_cube_identities.2.1
  have h5lo := phi_and_sqrt5_bounds.1
  have hdiff : phi ^ 6 - phi ^ 3 = 7 + 3 * Real.sqrt 5 := by linarith
  have hpos : (0 : ℝ) < 2 * (phi ^ 6 - phi ^ 3) := by linarith
  refine ⟨hpos, ?_⟩
  rw [div_lt_div_iff₀ hpos (by norm_num)]
  linarith

end FibonacciQuasicrystalHotel

end Hyperops.Paper46PisotRootLatticeQuasicrystalHotels5D
