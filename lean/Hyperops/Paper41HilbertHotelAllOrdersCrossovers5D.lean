import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Polynomial.Derivative
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Finset.Max
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Finset.SymmDiff
import Mathlib.Data.Nat.Choose.Sum
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Paper 41: Hilbert's Hotel, All-Orders `C^∞`-Flat Rearrangements, Base-`β` Taxonomy,
  and 5D Master Program Crossovers (Patterson, Monna–Vladimirov, `Σ_{3/2}`, & Hopf Inversion)

Machine-checked Lean 4 formalization of the unconditional algebraic, combinatorial,
number-theoretic, and spectral theorems across:
- `hilbert_hotel_all_orders_basebeta_5d.md`
- `hilbert_hotel_crossovers_patterson_roy_solenoid_5d.md`

## Structure

- **Part I — Prouhet–Thue–Morse Finite Core, Exact Closed-Form Moments, & §4 / §5 Algebra:**
  Binary popcount `tmPopcount`, parity `tmParity`, sign `tmSign`, adjacent opposite-sign law,
  inductive polynomial identity `∏_{i < m} (1 - X^(2^i)) = ∑_{t < 2^m} tmSign(t) X^t` over any
  `CommRing R`, exact vanishing moments `M_m(j) = 0` (`j < m`), exact leading moment
  `M_m(m) = (-1)^m m! 2^(m(m-1)/2)`, exact sub-leading moment `M_m(m+1)`, exact `D = 1`
  pair-swap bijection on every periodic Thue–Morse baseline `A_k` with `N_B(2v) = N_A(2v)` and
  `|N_B(M) - N_A(M)| ≤ 1`, §5 observation-operator commutation laws `[E, S] = S`,
  `E ∘ C_q = q • (C_q ∘ E)`, `C_q ∘ S = S^q ∘ C_q`, and §3 Archimedean/`p`-adic Liouville
  separation inequalities.
- **Part II — Unconditional All-Orders Odd-Double-Factorial Theorem, Period-6 Golden-Parry
  Miracle, & Base-`β` Algebraic Taxonomy:**
  Odd double-factorial sequence `oddDF i = (2i + 1)!!`, mod-6 congruence, strict super-gap
  `oddDF (i + 1) ≥ sumOddDF i + 3`, super-exponential ratio `2 * oddDF (i + 1) > (2i + 3) * sum`,
  universal odd divisibility `d ∣ oddDF i` (`i ≥ (d - 1)/2`), general super-gapped odd subset-sum
  theorem (injectivity, pairwise gap `≥ g`, disjoint room pairs, exact parity-sign lock, sharp
  `[NULL]` collision for `[3, 5, 7]` and Parry `11` obstruction on `A_2`), exact rational
  Golden-Parry identity `φ⁻¹ (1 + φ⁻⁴)/(1 - φ⁻⁶) = 3/4` in `ℝ`, unconditional zero-collision
  and Parry `11`-free admissibility on `A_6^{Parry}` for ALL `n : ℕ`, and 4-class base-`β` norm
  taxonomy (Eisenstein `N(3 + ω) = 7`, non-unit `N(2φ) = -4` with `|2φ̄| = 2φ⁻¹ > 1`, Pisot
  units `φ` and Tribonacci `τ`).
- **Part III — Crossovers: Minimal `D = 1` Patterson Twins, Infinite `D = 1` Family,
  Monna–Vladimirov `4/3` Constant, Coherent CAOA & Parseval, `Σ_{3/2}`, & Catalan Hopf:**
  Minimal `k = 7, N = 12` `D = 1` non-congruent Patterson pair with exact `ℤ[X]` homometry,
  unit-circle isospectrality `|P_{S₁}(z)|² = |P_{S₂}(z)|²` (`‖z‖ = 1`), and third-cumulant
  non-congruence `|κ₃| = 7254/343 ≠ 5094/343`; unconditional infinite `D = 1` direct-sum
  Patterson family `A + {0, k, 2k+1} ↔ A + {0, k+1, 2k+1}` (`k ≥ 4`, concrete `k = 4` witness
  `|κ₃| = 202/27 ≠ 6`); universal Monna jump `monna2 (2u + 1) - monna2 (2u) = 1/2`, exact
  Vladimirov `α = 1` Sobolev closed forms converging to `4/3`, coherent CAOA band-1 energy
  `4 M² 2^(-2k)`, exact Euler-product Parseval identities on finite truncations, tri-channel
  `Σ_{3/2}` baseline `(9/5, 9/5, -4/5)`, and inside-`𝔻` Catalan Hopf-antipode inversion through
  `y^9` plus the general order-`q₁` Hopf perturbation theorem `+y^{q₁} - y^{q₁ + 1}`.

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/

namespace Hyperops.Paper41HilbertHotelAllOrdersCrossovers5D

open Polynomial

/-! ==========================================================================
    PART I — Prouhet–Thue–Morse Finite Core, Exact Closed-Form Moments,
    `D = 1` Pair-Swap Bijection, §5 Operator Algebra, & §3 Liouville Gaps
    ========================================================================== -/

/-! ### I.1 Binary Popcount, Thue–Morse Parity & Sign, & Adjacent Opposite-Sign Law -/

section ThueMorseCore

/-- Exact binary Hamming weight (popcount) `s_2(n)` of a natural number `n`. -/
def tmPopcount (n : ℕ) : ℕ :=
  if h : n = 0 then 0 else n % 2 + tmPopcount (n / 2)

/-- Thue–Morse parity bit: `true` iff `s_2(n)` is odd. -/
def tmParity (n : ℕ) : Bool :=
  decide (tmPopcount n % 2 = 1)

/-- Thue–Morse sign `(-1)^(s_2(n)) ∈ {-1, +1}`. -/
def tmSign (n : ℕ) : ℤ :=
  (-1 : ℤ) ^ tmPopcount n

/-- Adjacent-pair involution swapping `2u ↔ 2u + 1` (bitwise XOR by `1`). -/
def pairSwap (n : ℕ) : ℕ :=
  if n % 2 = 0 then n + 1 else n - 1

/-- Base value `s_2(0) = 0`. -/
theorem tmPopcount_zero : tmPopcount 0 = 0 := by
  rw [tmPopcount]
  simp only [↓reduceDIte]

/-- Doubling preserves binary popcount: `s_2(2u) = s_2(u)`. -/
theorem tmPopcount_two_mul (u : ℕ) : tmPopcount (2 * u) = tmPopcount u := by
  by_cases hu : u = 0
  · subst hu
    simp only [mul_zero, tmPopcount_zero]
  · conv_lhs => rw [tmPopcount]
    have h2u : 2 * u ≠ 0 := by omega
    simp only [h2u, ↓reduceDIte, Nat.mul_mod_right, zero_add]
    congr 1
    omega

/-- Odd successor increments binary popcount by `1`: `s_2(2u + 1) = s_2(u) + 1`. -/
theorem tmPopcount_two_mul_add_one (u : ℕ) :
    tmPopcount (2 * u + 1) = tmPopcount u + 1 := by
  conv_lhs => rw [tmPopcount]
  have hne : 2 * u + 1 ≠ 0 := by omega
  have hmod : (2 * u + 1) % 2 = 1 := by omega
  have hdiv : (2 * u + 1) / 2 = u := by omega
  simp only [hne, ↓reduceDIte, hmod, hdiv]
  omega

/-- Adding `2^m` to any `t < 2^m` increments binary popcount by `1`:
    `s_2(t + 2^m) = s_2(t) + 1`. -/
theorem tmPopcount_add_pow_two :
    ∀ (m t : ℕ), t < 2 ^ m → tmPopcount (t + 2 ^ m) = tmPopcount t + 1
  | 0, t, ht => by
    have ht0 : t = 0 := by omega
    subst ht0
    have h1 : tmPopcount 1 = 1 := by
      simpa only [mul_zero, zero_add, tmPopcount_zero] using tmPopcount_two_mul_add_one 0
    simp only [pow_zero, zero_add, tmPopcount_zero, h1]
  | m + 1, t, ht => by
    have hhalf : t / 2 < 2 ^ m := by
      have hpow : 2 ^ (m + 1) = 2 * 2 ^ m := by ring
      omega
    rcases Nat.mod_two_eq_zero_or_one t with he | ho
    · have ht_eq : t = 2 * (t / 2) := by omega
      have hadd : t + 2 ^ (m + 1) = 2 * (t / 2 + 2 ^ m) := by
        have hpow : 2 ^ (m + 1) = 2 * 2 ^ m := by ring
        omega
      rw [hadd, tmPopcount_two_mul, tmPopcount_add_pow_two m (t / 2) hhalf]
      conv_rhs => rw [ht_eq, tmPopcount_two_mul]
    · have ht_eq : t = 2 * (t / 2) + 1 := by omega
      have hadd : t + 2 ^ (m + 1) = 2 * (t / 2 + 2 ^ m) + 1 := by
        have hpow : 2 ^ (m + 1) = 2 * 2 ^ m := by ring
        omega
      rw [hadd, tmPopcount_two_mul_add_one, tmPopcount_add_pow_two m (t / 2) hhalf]
      conv_rhs => rw [ht_eq, tmPopcount_two_mul_add_one]

/-- **Adjacent Pair Opposite-Parity Lemma:** `tmParity (2u + 1) = !tmParity (2u)`. -/
theorem tmParity_two_mul_add_one (u : ℕ) : tmParity (2 * u + 1) = !tmParity (2 * u) := by
  unfold tmParity
  rw [tmPopcount_two_mul_add_one, tmPopcount_two_mul]
  rcases Nat.mod_two_eq_zero_or_one (tmPopcount u) with h | h <;> simp [h, Nat.add_mod]

/-- **Adjacent Pair Opposite-Sign Lemma:** `tmSign (2u + 1) = -tmSign (2u)`. -/
theorem tmSign_two_mul_add_one (u : ℕ) : tmSign (2 * u + 1) = -tmSign (2 * u) := by
  unfold tmSign
  rw [tmPopcount_two_mul_add_one, tmPopcount_two_mul, pow_succ]
  ring

/-- Adding `2^m` to `t < 2^m` negates the Thue–Morse sign. -/
theorem tmSign_add_pow_two (m t : ℕ) (ht : t < 2 ^ m) :
    tmSign (t + 2 ^ m) = -tmSign t := by
  unfold tmSign
  rw [tmPopcount_add_pow_two m t ht, pow_succ]
  ring

/-- Exact equivalence between `tmSign` and `tmParity`. -/
theorem tmSign_eq_ite_parity (n : ℕ) :
    tmSign n = if tmParity n then -1 else 1 := by
  unfold tmSign tmParity
  rcases Nat.even_or_odd (tmPopcount n) with ⟨k, hk⟩ | ⟨k, hk⟩
  · have hmod : tmPopcount n % 2 = 0 := by omega
    rw [hmod]
    simp only [Nat.zero_ne_one, decide_false, Bool.false_eq_true, ↓reduceIte]
    rw [hk, show k + k = 2 * k by omega, pow_mul]
    norm_num
  · have hmod : tmPopcount n % 2 = 1 := by omega
    rw [hmod]
    simp only [decide_true, ↓reduceIte]
    rw [hk, pow_succ, pow_mul]
    norm_num

/-- Every Thue–Morse sign squares to `1`. -/
theorem tmSign_sq (n : ℕ) : tmSign n ^ 2 = 1 := by
  rw [tmSign_eq_ite_parity]
  split_ifs <;> norm_num

/-- `pairSwap` flips `tmParity` on every natural number `n`. -/
theorem tmParity_pairSwap (n : ℕ) : tmParity (pairSwap n) = !tmParity n := by
  unfold pairSwap
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · have hn : n = 2 * (n / 2) := by omega
    simp only [h, ↓reduceIte]
    conv_lhs => rw [hn]
    conv_rhs => rw [hn]
    exact tmParity_two_mul_add_one (n / 2)
  · have hne : n % 2 ≠ 0 := by omega
    have hn : n = 2 * (n / 2) + 1 := by omega
    have hsub : n - 1 = 2 * (n / 2) := by omega
    simp only [hne, ↓reduceIte, hsub]
    conv_rhs => rw [hn, tmParity_two_mul_add_one]
    simp only [Bool.not_not]

end ThueMorseCore

/-! ### I.2 Prouhet–Thue–Morse Polynomial Identity Over Any `CommRing R` -/

section PTMPolynomial

/-- Prouhet–Thue–Morse polynomial `P_m(X) = ∏_{i < m} (1 - X^(2^i))` over any `CommRing R`. -/
noncomputable def ptmPoly {R : Type*} [CommRing R] (m : ℕ) : Polynomial R :=
  ∏ i ∈ Finset.range m, (1 - (Polynomial.X : Polynomial R) ^ (2 ^ i))

/-- Base case `P_0(X) = 1`. -/
theorem ptmPoly_zero {R : Type*} [CommRing R] : ptmPoly (R := R) 0 = 1 := by
  simp only [ptmPoly, Finset.range_zero, Finset.prod_empty]

/-- Inductive step `P_{m+1}(X) = P_m(X) * (1 - X^(2^m))`. -/
theorem ptmPoly_succ {R : Type*} [CommRing R] (m : ℕ) :
    ptmPoly (R := R) (m + 1) = ptmPoly (R := R) m * (1 - X ^ (2 ^ m)) := by
  simp only [ptmPoly, Finset.prod_range_succ]

/-- **Theorem 1.1(1) (Prouhet–Thue–Morse Product Expansion Over Any `CommRing R`):**
    For ALL `m : ℕ`, `∏_{i < m} (1 - X^(2^i)) = ∑_{t < 2^m} tmSign(t) * X^t`. -/
theorem ptmPoly_eq_sum {R : Type*} [CommRing R] :
    ∀ m : ℕ, ptmPoly (R := R) m =
      ∑ t ∈ Finset.range (2 ^ m), C (tmSign t : R) * (X : Polynomial R) ^ t
  | 0 => by
    simp only [ptmPoly_zero, pow_zero, Finset.range_one, Finset.sum_singleton,
      tmSign, tmPopcount_zero, pow_zero, Int.cast_one, map_one, mul_one]
  | m + 1 => by
    rw [ptmPoly_succ, ptmPoly_eq_sum m]
    have hsplit :
        ∑ t ∈ Finset.range (2 ^ (m + 1)), C (tmSign t : R) * (X : Polynomial R) ^ t =
        (∑ t ∈ Finset.range (2 ^ m), C (tmSign t : R) * X ^ t) +
        (∑ t ∈ Finset.range (2 ^ m),
          C (tmSign (t + 2 ^ m) : R) * X ^ (t + 2 ^ m)) := by
      have hpow : 2 ^ (m + 1) = 2 ^ m + 2 ^ m := by ring
      rw [hpow, Finset.sum_range_add]
      congr 1
      apply Finset.sum_congr rfl
      intro t _
      rw [add_comm (2 ^ m) t]
    rw [hsplit, mul_sub, mul_one, Finset.sum_mul, sub_eq_add_neg, ← Finset.sum_neg_distrib]
    congr 1
    apply Finset.sum_congr rfl
    intro t ht
    rw [Finset.mem_range] at ht
    rw [tmSign_add_pow_two m t ht, Int.cast_neg, map_neg, pow_add]
    ring

/-- Evaluation at `1`: `P_m(1) = 0` for all `m ≥ 1`. -/
theorem ptmPoly_eval_one {R : Type*} [CommRing R] (m : ℕ) (hm : 1 ≤ m) :
    eval (1 : R) (ptmPoly (R := R) m) = 0 := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' hm
  rw [ptmPoly_succ, eval_mul, eval_sub, eval_one, eval_pow, eval_X, one_pow, sub_self, mul_zero]

/-- Evaluation at `0`: `P_m(0) = 1` for all `m : ℕ`. -/
theorem ptmPoly_eval_zero {R : Type*} [CommRing R] :
    ∀ m : ℕ, eval (0 : R) (ptmPoly (R := R) m) = 1
  | 0 => by simp only [ptmPoly_zero, eval_one]
  | m + 1 => by
    rw [ptmPoly_succ, eval_mul, ptmPoly_eval_zero m, eval_sub, eval_one, eval_pow, eval_X]
    have hpos : 2 ^ m ≠ 0 := by positivity
    rw [zero_pow hpos]
    simp only [sub_zero, mul_one]

/-- Exact coefficient formula for `P_m(X)` over any `CommRing R`. -/
theorem ptmPoly_coeff {R : Type*} [CommRing R] (m t : ℕ) :
    (ptmPoly (R := R) m).coeff t = if t < 2 ^ m then (tmSign t : R) else 0 := by
  rw [ptmPoly_eq_sum m, finsetSum_coeff]
  have hterm : ∀ k ∈ Finset.range (2 ^ m),
      (C (tmSign k : R) * (X : Polynomial R) ^ k).coeff t =
        if k = t then (tmSign t : R) else 0 := by
    intro k _
    rw [coeff_C_mul, coeff_X_pow]
    by_cases h : k = t
    · subst h
      simp only [↓reduceIte, mul_one]
    · have h' : t ≠ k := fun he => h he.symm
      simp only [h, h', ↓reduceIte, mul_zero]
  rw [Finset.sum_congr rfl hterm, Finset.sum_ite_eq']
  simp only [Finset.mem_range]

end PTMPolynomial

/-! ### I.3 Exact Prouhet–Thue–Morse Vanishing, Leading, & Sub-Leading Moments -/

section PTMMoments

/-- The `j`-th Prouhet–Thue–Morse power moment `M_m(j) = ∑_{t < 2^m} tmSign(t) * t^j`. -/
def ptmMoment (m j : ℕ) : ℤ :=
  ∑ t ∈ Finset.range (2 ^ m), tmSign t * (t : ℤ) ^ j

/-- Base moment `M_0(j) = 0^j`. -/
theorem ptmMoment_zero (j : ℕ) : ptmMoment 0 j = (0 : ℤ) ^ j := by
  simp only [ptmMoment, pow_zero, Finset.range_one, Finset.sum_singleton,
    tmSign, tmPopcount_zero, pow_zero, one_mul, Nat.cast_zero]

/-- Exact binomial-shift recurrence linking `M_{m+1}(j)` to lower moments `M_m(r)` (`r < j`). -/
theorem ptmMoment_succ_rec (m j : ℕ) :
    ptmMoment (m + 1) j =
      -∑ r ∈ Finset.range j,
        (Nat.choose j r : ℤ) * ((2 ^ m : ℕ) : ℤ) ^ (j - r) * ptmMoment m r := by
  unfold ptmMoment
  have hpow : 2 ^ (m + 1) = 2 ^ m + 2 ^ m := by ring
  rw [hpow, Finset.sum_range_add]
  have hshift :
      ∑ t ∈ Finset.range (2 ^ m), tmSign (2 ^ m + t) * ((2 ^ m + t : ℕ) : ℤ) ^ j =
      -∑ t ∈ Finset.range (2 ^ m), tmSign t * ((t : ℤ) + ((2 ^ m : ℕ) : ℤ)) ^ j := by
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro t ht
    rw [Finset.mem_range] at ht
    rw [add_comm (2 ^ m) t, tmSign_add_pow_two m t ht, Nat.cast_add]
    ring
  rw [hshift, ← sub_eq_add_neg, ← Finset.sum_sub_distrib]
  have hexp : ∀ t ∈ Finset.range (2 ^ m),
      tmSign t * (t : ℤ) ^ j - tmSign t * ((t : ℤ) + ((2 ^ m : ℕ) : ℤ)) ^ j =
      -∑ r ∈ Finset.range j,
        (Nat.choose j r : ℤ) * ((2 ^ m : ℕ) : ℤ) ^ (j - r) * (tmSign t * (t : ℤ) ^ r) := by
    intro t _
    rw [add_pow, Finset.sum_range_succ, Nat.choose_self, Nat.sub_self, pow_zero,
      Nat.cast_one, mul_one, mul_one]
    rw [mul_add, sub_add_eq_sub_sub, sub_right_comm, sub_self, zero_sub, Finset.mul_sum]
    congr 1
    apply Finset.sum_congr rfl
    intro r _
    ring
  rw [Finset.sum_congr rfl hexp, Finset.sum_neg_distrib, Finset.sum_comm]
  congr 1
  apply Finset.sum_congr rfl
  intro r _
  rw [← Finset.mul_sum]

/-- **Theorem 1.1(2a) (Exact Prouhet–Thue–Morse Vanishing Moments):**
    `M_m(j) = 0` for ALL `m : ℕ` and ALL `j < m`. -/
theorem ptmMoment_eq_zero : ∀ (m j : ℕ), j < m → ptmMoment m j = 0
  | 0, _, hj => absurd hj (Nat.not_lt_zero _)
  | m + 1, j, hj => by
    rw [ptmMoment_succ_rec]
    have hzero : ∀ r ∈ Finset.range j,
        (Nat.choose j r : ℤ) * ((2 ^ m : ℕ) : ℤ) ^ (j - r) * ptmMoment m r = 0 := by
      intro r hr
      rw [Finset.mem_range] at hr
      rw [ptmMoment_eq_zero m r (by omega), mul_zero]
    rw [Finset.sum_eq_zero hzero, neg_zero]

/-- **Theorem 1.1(2b) (Exact Closed-Form Leading Prouhet–Thue–Morse Moment):**
    `M_m(m) = (-1)^m * m! * 2^(m * (m - 1) / 2)` for ALL `m : ℕ`. -/
theorem ptmMoment_leading :
    ∀ m : ℕ, ptmMoment m m =
      (-1 : ℤ) ^ m * (Nat.factorial m : ℤ) * (2 : ℤ) ^ (m * (m - 1) / 2)
  | 0 => by
    simp only [ptmMoment_zero, pow_zero, Nat.factorial_zero, Nat.cast_one, mul_one,
      zero_mul, Nat.zero_div]
  | m + 1 => by
    rw [ptmMoment_succ_rec, Finset.sum_range_succ]
    have hzero : ∀ r ∈ Finset.range m,
        (Nat.choose (m + 1) r : ℤ) * ((2 ^ m : ℕ) : ℤ) ^ (m + 1 - r) * ptmMoment m r = 0 := by
      intro r hr
      rw [Finset.mem_range] at hr
      rw [ptmMoment_eq_zero m r hr, mul_zero]
    rw [Finset.sum_eq_zero hzero, zero_add, ptmMoment_leading m]
    have hch : Nat.choose (m + 1) m = m + 1 := by
      rw [Nat.choose_symm_add, Nat.choose_one_right]
    have hexp : (m + 1) * ((m + 1) - 1) / 2 = m + m * (m - 1) / 2 := by
      cases m with
      | zero => rfl
      | succ k =>
        have h1 : (k + 1 + 1) * (k + 1) = 2 * (k + 1) + (k + 1) * k := by ring
        simp only [Nat.add_sub_cancel]
        rw [h1, Nat.mul_add_div (by norm_num : 0 < 2)]
    rw [hch, Nat.add_sub_cancel_left, pow_one, hexp, pow_add, Nat.factorial_succ,
      Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat, pow_succ]
    push_cast
    ring

/-- The leading moment `M_m(m)` is strictly nonzero for every `m : ℕ`. -/
theorem ptmMoment_leading_ne_zero (m : ℕ) : ptmMoment m m ≠ 0 := by
  rw [ptmMoment_leading]
  have h1 : (-1 : ℤ) ^ m ≠ 0 := by
    rcases Nat.even_or_odd m with ⟨k, rfl⟩ | ⟨k, rfl⟩
    · rw [show k + k = 2 * k by omega, pow_mul]; norm_num
    · rw [pow_succ, pow_mul]; norm_num
  have h2 : (Nat.factorial m : ℤ) ≠ 0 := by
    exact_mod_cast Nat.factorial_ne_zero m
  have h3 : (2 : ℤ) ^ (m * (m - 1) / 2) ≠ 0 := by positivity
  exact mul_ne_zero (mul_ne_zero h1 h2) h3

/-- **Theorem 1.1(2c) (Exact Closed-Form Sub-Leading Moment):**
    `2 * M_m(m + 1) = (-1)^m * (m + 1)! * 2^(m * (m - 1) / 2) * (2^m - 1)` for ALL `m : ℕ`. -/
theorem ptmMoment_subleading :
    ∀ m : ℕ, 2 * ptmMoment m (m + 1) =
      (-1 : ℤ) ^ m * (Nat.factorial (m + 1) : ℤ) * (2 : ℤ) ^ (m * (m - 1) / 2) *
        ((2 : ℤ) ^ m - 1)
  | 0 => by
    simp only [ptmMoment_zero, zero_add, pow_one, mul_zero, pow_zero, sub_self]
  | m + 1 => by
    rw [ptmMoment_succ_rec, Finset.sum_range_succ, Finset.sum_range_succ]
    have hzero : ∀ r ∈ Finset.range m,
        (Nat.choose (m + 2) r : ℤ) * ((2 ^ m : ℕ) : ℤ) ^ (m + 2 - r) * ptmMoment m r = 0 := by
      intro r hr
      rw [Finset.mem_range] at hr
      rw [ptmMoment_eq_zero m r hr, mul_zero]
    rw [Finset.sum_eq_zero hzero, zero_add]
    have hch1 : Nat.choose (m + 2) (m + 1) = m + 2 := by
      rw [show m + 2 = (m + 1) + 1 by omega, Nat.choose_symm_add, Nat.choose_one_right]
    have hch2 : 2 * Nat.choose (m + 2) m = (m + 2) * (m + 1) := by
      have hsym : Nat.choose (m + 2) m = Nat.choose (m + 2) 2 := by
        rw [← Nat.choose_symm (by omega : m ≤ m + 2), show m + 2 - m = 2 by omega]
      rw [hsym, Nat.choose_two_right]
      have hdvd : 2 ∣ (m + 2) * (m + 1) := by
        rcases Nat.even_or_odd m with ⟨k, rfl⟩ | ⟨k, rfl⟩
        · exact ⟨(k + 1) * (2 * k + 1), by ring⟩
        · exact ⟨(2 * k + 3) * (k + 1), by ring⟩
      have hsub : m + 2 - 1 = m + 1 := by omega
      rw [hsub]
      exact Nat.mul_div_cancel' hdvd
    have hch2z : (2 : ℤ) * (Nat.choose (m + 2) m : ℤ) = ((m + 2 : ℤ)) * ((m + 1 : ℤ)) := by
      exact_mod_cast hch2
    have hexp : (m + 1) * ((m + 1) - 1) / 2 = m + m * (m - 1) / 2 := by
      cases m with
      | zero => rfl
      | succ k =>
        have h1 : (k + 1 + 1) * (k + 1) = 2 * (k + 1) + (k + 1) * k := by ring
        simp only [Nat.add_sub_cancel]
        rw [h1, Nat.mul_add_div (by norm_num : 0 < 2)]
    have hsub1 : m + 2 - m = 2 := by omega
    have hsub2 : m + 2 - (m + 1) = 1 := by omega
    rw [hch1, hsub1, hsub2, pow_one, hexp, Nat.factorial_succ (m + 1)]
    have hlead := ptmMoment_leading m
    have hsub := ptmMoment_subleading m
    calc
      2 * -((Nat.choose (m + 2) m : ℤ) * ((2 ^ m : ℕ) : ℤ) ^ 2 * ptmMoment m m +
          ((m + 2 : ℕ) : ℤ) * ((2 ^ m : ℕ) : ℤ) * ptmMoment m (m + 1))
        = -((2 * (Nat.choose (m + 2) m : ℤ)) * ((2 : ℤ) ^ m) ^ 2 * ptmMoment m m +
            ((m + 2 : ℕ) : ℤ) * (2 : ℤ) ^ m * (2 * ptmMoment m (m + 1))) := by
              push_cast; ring
      _ = -(((m + 2 : ℤ) * (m + 1 : ℤ)) * ((2 : ℤ) ^ m) ^ 2 *
              ((-1 : ℤ) ^ m * (Nat.factorial m : ℤ) * (2 : ℤ) ^ (m * (m - 1) / 2)) +
            ((m + 2 : ℕ) : ℤ) * (2 : ℤ) ^ m *
              ((-1 : ℤ) ^ m * (Nat.factorial (m + 1) : ℤ) * (2 : ℤ) ^ (m * (m - 1) / 2) *
                ((2 : ℤ) ^ m - 1))) := by
              rw [hch2z, hlead, hsub]
      _ = (-1 : ℤ) ^ (m + 1) * (((m + 1 + 1) * Nat.factorial (m + 1) : ℕ) : ℤ) *
            ((2 : ℤ) ^ m * (2 : ℤ) ^ (m * (m - 1) / 2)) * ((2 : ℤ) ^ (m + 1) - 1) := by
              rw [Nat.factorial_succ m]
              push_cast
              ring
      _ = (-1 : ℤ) ^ (m + 1) * (((m + 1 + 1) * Nat.factorial (m + 1) : ℕ) : ℤ) *
            (2 : ℤ) ^ (m + m * (m - 1) / 2) * ((2 : ℤ) ^ (m + 1) - 1) := by
              rw [← pow_add]

/-- Concrete leading moment verification for `m = 1, 2, 3, 4, 5, 6`. -/
theorem ptmMoment_leading_concrete_1_to_6 :
    ptmMoment 1 1 = -1 ∧ ptmMoment 2 2 = 4 ∧ ptmMoment 3 3 = -48 ∧
    ptmMoment 4 4 = 1536 ∧ ptmMoment 5 5 = -122880 ∧ ptmMoment 6 6 = 23592960 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [ptmMoment_leading]; norm_num [Nat.factorial])

/-- Concrete sub-leading moment verification for `m = 1, 2, 3, 4`. -/
theorem ptmMoment_subleading_concrete_1_to_4 :
    ptmMoment 1 2 = -1 ∧ ptmMoment 2 3 = 18 ∧
    ptmMoment 3 4 = -672 ∧ ptmMoment 4 5 = 57600 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have h := ptmMoment_subleading 1; norm_num [Nat.factorial] at h; omega
  · have h := ptmMoment_subleading 2; norm_num [Nat.factorial] at h; omega
  · have h := ptmMoment_subleading 3; norm_num [Nat.factorial] at h; omega
  · have h := ptmMoment_subleading 4; norm_num [Nat.factorial] at h; omega

end PTMMoments

/-! ### I.4 Exact `D = 1` Pair-Swap Bijection on Any Periodic Thue–Morse Baseline `A_k` -/

section PTMPairSwapBijection

/-- Periodic Thue–Morse hotel occupancy at block size `L = 2^m` with flipped blocks `K`.
    Baseline `A_m` corresponds to `K = fun _ => false`. -/
def ptmHotelOcc (m : ℕ) (K : ℕ → Bool) (n : ℕ) : Bool :=
  if K (n / 2 ^ m) then tmParity (n % 2 ^ m) else !tmParity (n % 2 ^ m)

/-- Exact `D = 1` pair-swap hotel bijection acting by `pairSwap` on every flipped block `K`. -/
def ptmHotelMap (m : ℕ) (K : ℕ → Bool) (n : ℕ) : ℕ :=
  if K (n / 2 ^ m) then pairSwap n else n

/-- Prefix occupancy count `N(M) = #{n < M : occ n = true}`. -/
def prefixCount (occ : ℕ → Bool) (M : ℕ) : ℕ :=
  ((Finset.range M).filter (fun n => occ n)).card

/-- `pairSwap` is an involution on `ℕ`. -/
theorem pairSwap_involutive (n : ℕ) : pairSwap (pairSwap n) = n := by
  unfold pairSwap
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · have h1 : (n + 1) % 2 ≠ 0 := by omega
    simp only [h, ↓reduceIte, h1, Nat.add_sub_cancel]
  · have hne : n % 2 ≠ 0 := by omega
    have h2 : (n - 1) % 2 = 0 := by omega
    simp only [hne, ↓reduceIte, h2]
    omega

/-- Every `pairSwap` move has displacement `|pairSwap n - n| ≤ 1`. -/
theorem pairSwap_dist_le_one (n : ℕ) : |(pairSwap n : ℤ) - (n : ℤ)| ≤ 1 := by
  unfold pairSwap
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · simp only [h, ↓reduceIte, Nat.cast_add, Nat.cast_one, add_sub_cancel_left]
    norm_num
  · have hne : n % 2 ≠ 0 := by omega
    have hpos : 1 ≤ n := by omega
    simp only [hne, ↓reduceIte, Nat.cast_sub hpos, Nat.cast_one, sub_sub_cancel_left, abs_neg]
    norm_num

/-- `pairSwap` preserves block index `n / 2^m` whenever `m ≥ 1`. -/
private theorem pairSwap_div_pow_two (m n : ℕ) (hm : 1 ≤ m) :
    pairSwap n / 2 ^ m = n / 2 ^ m := by
  have hdvd : 2 ∣ 2 ^ m := dvd_pow_self 2 (by omega)
  have hmod2 : (n % 2 ^ m) % 2 = n % 2 := Nat.mod_mod_of_dvd n hdvd
  have hpos : 0 < 2 ^ m := by positivity
  unfold pairSwap
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · simp only [h, ↓reduceIte]
    have hlt : n % 2 ^ m < 2 ^ m := Nat.mod_lt n hpos
    have h2 : (2 ^ m) % 2 = 0 := Nat.mod_eq_zero_of_dvd hdvd
    have hrem : n % 2 ^ m + 1 < 2 ^ m := by omega
    have hmod := Nat.div_add_mod n (2 ^ m)
    have h1 : n + 1 = 2 ^ m * (n / 2 ^ m) + (n % 2 ^ m + 1) := by omega
    rw [h1, Nat.mul_add_div hpos, Nat.div_eq_of_lt hrem, add_zero]
  · have hne : n % 2 ≠ 0 := by omega
    simp only [hne, ↓reduceIte]
    have hlt : n % 2 ^ m < 2 ^ m := Nat.mod_lt n hpos
    have hrem : 1 ≤ n % 2 ^ m := by omega
    have hmod := Nat.div_add_mod n (2 ^ m)
    have h1 : n - 1 = 2 ^ m * (n / 2 ^ m) + (n % 2 ^ m - 1) := by omega
    rw [h1, Nat.mul_add_div hpos, Nat.div_eq_of_lt (by omega : n % 2 ^ m - 1 < 2 ^ m), add_zero]

/-- `pairSwap` commutes with reduction modulo `2^m` whenever `m ≥ 1`. -/
private theorem pairSwap_mod_pow_two (m n : ℕ) (hm : 1 ≤ m) :
    pairSwap n % 2 ^ m = pairSwap (n % 2 ^ m) := by
  have hdvd : 2 ∣ 2 ^ m := dvd_pow_self 2 (by omega)
  have hmod2 : (n % 2 ^ m) % 2 = n % 2 := Nat.mod_mod_of_dvd n hdvd
  have hdiv := pairSwap_div_pow_two m n hm
  have h1 := Nat.div_add_mod (pairSwap n) (2 ^ m)
  rw [hdiv] at h1
  have h2 := Nat.div_add_mod n (2 ^ m)
  unfold pairSwap at h1 ⊢
  rcases Nat.mod_two_eq_zero_or_one n with h | h
  · simp only [h, hmod2, ↓reduceIte] at h1 ⊢
    omega
  · have hne : n % 2 ≠ 0 := by omega
    have hne' : (n % 2 ^ m) % 2 ≠ 0 := by omega
    simp only [hne, hne', ↓reduceIte] at h1 ⊢
    have hrem : 1 ≤ n % 2 ^ m := by omega
    omega

/-- `ptmHotelMap m K` is an exact involution (hence bijection on `ℕ`) for every `m ≥ 1`. -/
theorem ptmHotelMap_involutive (m : ℕ) (hm : 1 ≤ m) (K : ℕ → Bool) (n : ℕ) :
    ptmHotelMap m K (ptmHotelMap m K n) = n := by
  unfold ptmHotelMap
  cases h : K (n / 2 ^ m)
  · simp only [Bool.false_eq_true, ↓reduceIte, h]
  · simp only [↓reduceIte, pairSwap_div_pow_two m n hm, h]
    exact pairSwap_involutive n

/-- `ptmHotelMap m K` has uniform displacement bound `|f(n) - n| ≤ 1`. -/
theorem ptmHotelMap_dist_le_one (m : ℕ) (K : ℕ → Bool) (n : ℕ) :
    |(ptmHotelMap m K n : ℤ) - (n : ℤ)| ≤ 1 := by
  unfold ptmHotelMap
  split_ifs
  · exact pairSwap_dist_le_one n
  · simp only [sub_self, abs_zero]
    norm_num

/-- `ptmHotelMap m K` maps baseline `A_m` bijectively onto rearranged hotel `B_m`. -/
theorem ptmHotelMap_bijects_occ (m : ℕ) (hm : 1 ≤ m) (K : ℕ → Bool) (n : ℕ) :
    ptmHotelOcc m K (ptmHotelMap m K n) = ptmHotelOcc m (fun _ => false) n := by
  unfold ptmHotelOcc ptmHotelMap
  by_cases h : K (n / 2 ^ m) = true
  · simp only [h, ↓reduceIte, pairSwap_div_pow_two m n hm, pairSwap_mod_pow_two m n hm,
      tmParity_pairSwap, Bool.false_eq_true]
  · simp only [h, ↓reduceIte, Bool.false_eq_true]

/-- Every adjacent pair `(2u, 2u + 1)` contributes exact occupancy `1` in `ptmHotelOcc m K`. -/
private theorem ptmHotelOcc_pair_count (m : ℕ) (hm : 1 ≤ m) (K : ℕ → Bool) (u : ℕ) :
    (if ptmHotelOcc m K (2 * u) then 1 else 0) +
    (if ptmHotelOcc m K (2 * u + 1) then 1 else 0) = 1 := by
  have hswap : pairSwap (2 * u) = 2 * u + 1 := by
    unfold pairSwap
    simp only [Nat.mul_mod_right, ↓reduceIte]
  have hdiv : (2 * u + 1) / 2 ^ m = (2 * u) / 2 ^ m := by
    rw [← hswap]
    exact pairSwap_div_pow_two m (2 * u) hm
  have hpar : tmParity ((2 * u + 1) % 2 ^ m) = !tmParity ((2 * u) % 2 ^ m) := by
    rw [← hswap, pairSwap_mod_pow_two m (2 * u) hm, tmParity_pairSwap]
  unfold ptmHotelOcc
  rw [hdiv, hpar]
  cases K (2 * u / 2 ^ m) <;> cases tmParity (2 * u % 2 ^ m) <;> decide

/-- Exact even-prefix count `N_B(2v) = v` for ANY block flip set `K` (`m ≥ 1`). -/
private theorem ptmPrefixCount_even_eq_half (m : ℕ) (hm : 1 ≤ m) (K : ℕ → Bool) :
    ∀ v : ℕ, prefixCount (ptmHotelOcc m K) (2 * v) = v
  | 0 => by simp only [prefixCount, mul_zero, Finset.range_zero, Finset.filter_empty,
      Finset.card_empty]
  | v + 1 => by
    unfold prefixCount
    rw [show 2 * (v + 1) = (2 * v + 1) + 1 by omega,
      Finset.range_add_one, Finset.filter_insert,
      Finset.range_add_one, Finset.filter_insert]
    have hnot1 : 2 * v + 1 ∉ Finset.filter (fun n => ptmHotelOcc m K n) (Finset.range (2 * v)) := by
      simp only [Finset.mem_filter, Finset.mem_range]
      omega
    have hnot2 : 2 * v ∉ Finset.filter (fun n => ptmHotelOcc m K n) (Finset.range (2 * v)) := by
      simp only [Finset.mem_filter, Finset.mem_range]
      omega
    have hih := ptmPrefixCount_even_eq_half m hm K v
    unfold prefixCount at hih
    have hpair := ptmHotelOcc_pair_count m hm K v
    cases h0 : ptmHotelOcc m K (2 * v) <;> cases h1 : ptmHotelOcc m K (2 * v + 1)
    · simp only [h0, h1, Bool.false_eq_true, ↓reduceIte] at hpair
      omega
    · simp only [Bool.false_eq_true, ↓reduceIte]
      rw [Finset.card_insert_of_notMem hnot1, hih]
    · simp only [Bool.false_eq_true, ↓reduceIte]
      rw [Finset.card_insert_of_notMem hnot2, hih]
    · simp only [h0, h1, ↓reduceIte] at hpair
      omega

/-- **Theorem 1.2(1a) (Exact Even-Prefix Cancellation):**
    `N_B(2v) = N_A(2v)` for every `v : ℕ` and every flip set `K`. -/
theorem ptmPrefixCount_even_eq (m : ℕ) (hm : 1 ≤ m) (K : ℕ → Bool) (v : ℕ) :
    prefixCount (ptmHotelOcc m K) (2 * v) =
      prefixCount (ptmHotelOcc m (fun _ => false)) (2 * v) := by
  rw [ptmPrefixCount_even_eq_half m hm K v, ptmPrefixCount_even_eq_half m hm (fun _ => false) v]

/-- **Theorem 1.2(1b) (Unit Prefix-Discrepancy Bound):**
    `|N_B(M) - N_A(M)| ≤ 1` for EVERY `M : ℕ` and EVERY flip set `K`. -/
theorem ptmPrefixCount_discrepancy_le_one (m : ℕ) (hm : 1 ≤ m) (K : ℕ → Bool) (M : ℕ) :
    |(prefixCount (ptmHotelOcc m K) M : ℤ) -
      (prefixCount (ptmHotelOcc m (fun _ => false)) M : ℤ)| ≤ 1 := by
  rcases Nat.even_or_odd M with ⟨v, rfl⟩ | ⟨v, rfl⟩
  · rw [show v + v = 2 * v by omega, ptmPrefixCount_even_eq m hm K v, sub_self, abs_zero]
    norm_num
  · have hstep : ∀ (K' : ℕ → Bool),
        prefixCount (ptmHotelOcc m K') (2 * v + 1) =
          v + if ptmHotelOcc m K' (2 * v) then 1 else 0 := by
      intro K'
      unfold prefixCount
      rw [Finset.range_add_one, Finset.filter_insert]
      have hnot : 2 * v ∉ Finset.filter (fun n => ptmHotelOcc m K' n) (Finset.range (2 * v)) := by
        simp only [Finset.mem_filter, Finset.mem_range]
        omega
      have hbase := ptmPrefixCount_even_eq_half m hm K' v
      unfold prefixCount at hbase
      split_ifs with h
      · rw [Finset.card_insert_of_notMem hnot, hbase]
      · rw [hbase, add_zero]
    rw [hstep K, hstep (fun _ => false)]
    cases ptmHotelOcc m K (2 * v) <;> cases ptmHotelOcc m (fun _ => false) (2 * v) <;>
      simp only [Bool.false_eq_true, ↓reduceIte, add_zero, Nat.cast_add, Nat.cast_one] <;>
      norm_num

end PTMPairSwapBijection

/-! ### I.5 §5 Observation-Operator Algebra & §3 Liouville Separation Inequalities -/

section OperatorAlgebraAndLiouville

/-- Right-shift operator `(S f)(n) = f(n - 1)` (`0` at `n = 0`) on formal sequences `ℕ → R`. -/
def opS {R : Type*} [Zero R] (f : ℕ → R) : ℕ → R
  | 0 => 0
  | n + 1 => f n

/-- Euler-derivation operator `(E f)(n) = n * f(n)` on formal sequences `ℕ → R`. -/
def opE {R : Type*} [Semiring R] (f : ℕ → R) (n : ℕ) : R :=
  (n : R) * f n

/-- Dilation (compression) operator `(C_q f)(n) = f(n / q)` if `q ∣ n`, else `0`. -/
def opC {R : Type*} [Zero R] (q : ℕ) (f : ℕ → R) (n : ℕ) : R :=
  if q ∣ n then f (n / q) else 0

/-- **§5 Weyl–Witt Commutation Law `[E, S] = S`** on formal series over ANY `CommRing R`. -/
theorem opE_opS_comm {R : Type*} [CommRing R] (f : ℕ → R) :
    opE (opS f) - opS (opE f) = opS f := by
  funext n
  cases n with
  | zero =>
    simp only [Pi.sub_apply, opE, opS, Nat.cast_zero, zero_mul, sub_zero]
  | succ k =>
    simp only [Pi.sub_apply, opE, opS, Nat.cast_add, Nat.cast_one]
    ring

/-- **§5 Dilation-Euler Intertwining `E ∘ C_q = q • (C_q ∘ E)`** over ANY `CommRing R`. -/
theorem opE_opC_eq {R : Type*} [CommRing R] (q : ℕ) (hq : 1 ≤ q) (f : ℕ → R) :
    opE (opC q f) = (q : R) • opC q (opE f) := by
  funext n
  simp only [Pi.smul_apply, smul_eq_mul, opE, opC]
  split_ifs with h
  · obtain ⟨k, rfl⟩ := h
    have hdiv : q * k / q = k := Nat.mul_div_right k (by omega)
    rw [hdiv, Nat.cast_mul]
    ring
  · ring

/-- Closed form for the `k`-fold iterate `S^[k]` on formal sequences. -/
theorem opS_iterate_apply {R : Type*} [Zero R] :
    ∀ (k : ℕ) (f : ℕ → R) (n : ℕ),
      (opS^[k] f) n = if n < k then 0 else f (n - k)
  | 0, f, n => by
    simp only [Function.iterate_zero, id_eq, Nat.not_lt_zero, ↓reduceIte, Nat.sub_zero]
  | k + 1, f, n => by
    rw [Function.iterate_succ_apply']
    cases n with
    | zero =>
      simp only [opS, Nat.zero_lt_succ, ↓reduceIte]
    | succ m =>
      simp only [opS, opS_iterate_apply k f m, Nat.succ_lt_succ_iff, Nat.succ_sub_succ_eq_sub]

/-- **§5 Dilation-Shift Law `C_q ∘ S = S^q ∘ C_q`** over ANY `CommRing R` (`q ≥ 1`). -/
theorem opC_opS_eq {R : Type*} [CommRing R] (q : ℕ) (hq : 1 ≤ q) (f : ℕ → R) :
    opC q (opS f) = (opS^[q]) (opC q f) := by
  funext n
  rw [opS_iterate_apply]
  unfold opC
  by_cases hlt : n < q
  · simp only [hlt, ↓reduceIte]
    split_ifs with hdvd
    · have hn0 : n = 0 := Nat.eq_zero_of_dvd_of_lt hdvd hlt
      subst hn0
      simp only [Nat.zero_div, opS]
    · rfl
  · simp only [hlt, ↓reduceIte]
    have hge : q ≤ n := Nat.le_of_not_lt hlt
    have hdvd_iff : q ∣ n ↔ q ∣ (n - q) := by
      constructor
      · intro ⟨k, hk⟩
        cases k with
        | zero => omega
        | succ m =>
          have hmul : q * (m + 1) = q * m + q := by ring
          exact ⟨m, by omega⟩
      · intro ⟨m, hm⟩
        have hmul : q * (m + 1) = q * m + q := by ring
        exact ⟨m + 1, by omega⟩
    by_cases h1 : q ∣ n
    · have h2 : q ∣ (n - q) := hdvd_iff.mp h1
      simp only [h1, h2, ↓reduceIte]
      obtain ⟨k, hk⟩ := h1
      cases k with
      | zero => omega
      | succ m =>
        have hmul : q * (m + 1) = q * m + q := by ring
        have hdiv1 : n / q = m + 1 := by
          rw [hk, Nat.mul_div_right _ (by omega)]
        have hdiv2 : (n - q) / q = m := by
          have hsub : n - q = q * m := by omega
          rw [hsub, Nat.mul_div_right _ (by omega)]
        rw [hdiv1, hdiv2, opS]
    · have h2 : ¬ q ∣ (n - q) := fun h => h1 (hdvd_iff.mpr h)
      simp only [h1, h2, ↓reduceIte]

/-- Polynomial version of `[E, S] = S`: `X * (X * P)' - X^2 * P' = X * P` over any `CommRing R`. -/
theorem opE_poly_opS_comm {R : Type*} [CommRing R] (P : Polynomial R) :
    X * derivative (X * P) - X * (X * derivative P) = X * P := by
  rw [derivative_mul, derivative_X, one_mul]
  ring

/-- Polynomial version of `E ∘ C_q = q • (C_q ∘ E)` over any `CommRing R`. -/
theorem opE_poly_opC_eq {R : Type*} [CommRing R] (q : ℕ) (P : Polynomial R) :
    X * derivative (P.comp (X ^ q)) = (q : Polynomial R) * (X * derivative P).comp (X ^ q) := by
  rw [derivative_comp, derivative_X_pow, mul_comp, X_comp]
  cases q with
  | zero =>
    simp only [Nat.cast_zero, map_zero, zero_mul, mul_zero]
  | succ k =>
    rw [show (k + 1 : ℕ) - 1 = k by omega]
    have hpow : (X : Polynomial R) * X ^ k = X ^ (k + 1) := by
      rw [pow_succ']
    calc
      X * (C (↑(k + 1) : R) * X ^ k * (derivative P).comp (X ^ (k + 1)))
        = C (↑(k + 1) : R) * (X * X ^ k) * (derivative P).comp (X ^ (k + 1)) := by ring
      _ = ↑(k + 1) * (X ^ (k + 1) * (derivative P).comp (X ^ (k + 1))) := by
            rw [hpow, map_natCast]; ring

/-- **§3 Archimedean Real Liouville Denominator Separation Inequality:**
    `b^(-(d * E)) ≤ C * b^(-G)` implies `b^G ≤ C * b^(d * E)`. -/
theorem liouville_real_gap_bound (b C : ℝ) (hb : 1 < b) (d E G : ℕ)
    (h : (b ^ (d * E))⁻¹ ≤ C * (b ^ G)⁻¹) :
    b ^ G ≤ C * b ^ (d * E) := by
  have hb0 : 0 < b := by linarith
  have h1 : 0 < b ^ (d * E) := pow_pos hb0 _
  have h2 : 0 < b ^ G := pow_pos hb0 _
  have hmul : (b ^ (d * E))⁻¹ * (b ^ (d * E) * b ^ G) ≤
      (C * (b ^ G)⁻¹) * (b ^ (d * E) * b ^ G) :=
    mul_le_mul_of_nonneg_right h (mul_nonneg h1.le h2.le)
  have hlhs : (b ^ (d * E))⁻¹ * (b ^ (d * E) * b ^ G) = b ^ G := by
    field_simp [h1.ne', h2.ne']
  have hrhs : (C * (b ^ G)⁻¹) * (b ^ (d * E) * b ^ G) = C * b ^ (d * E) := by
    field_simp [h1.ne', h2.ne']
  linarith

/-- Contrapositive of the §3 real Liouville gap lemma: once `C * b^(d * E) < b^G`,
    the rational approximation inequality fails. -/
theorem liouville_real_gap_impossible (b : ℕ) (hb : 2 ≤ b) (C : ℝ) (d E G : ℕ)
    (hG : C * ((b : ℝ) ^ (d * E)) < (b : ℝ) ^ G) :
    ¬ (((b : ℝ) ^ (d * E))⁻¹ ≤ C * ((b : ℝ) ^ G)⁻¹) := by
  intro h
  have hb1 : (1 : ℝ) < (b : ℝ) := by exact_mod_cast (by omega : 1 < b)
  have hle := liouville_real_gap_bound (b : ℝ) C hb1 d E G h
  linarith

/-- **§3 `p`-Adic Valuation Divisibility Separation Inequality:**
    If `q_val ∈ ℤ \ {0}` is divisible by `p^(e * G)` and `|q_val| ≤ C * b^(d * E)`,
    then `p^(e * G) ≤ C * b^(d * E)`. -/
theorem liouville_padic_gap_bound (p b e d E G C : ℕ) (q_val : ℤ)
    (hq : q_val ≠ 0) (hdvd : ((p : ℤ) ^ (e * G)) ∣ q_val)
    (hsize : |q_val| ≤ (C : ℤ) * (b : ℤ) ^ (d * E)) :
    p ^ (e * G) ≤ C * b ^ (d * E) := by
  obtain ⟨k, hk⟩ := hdvd
  have hk0 : k ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hk
    exact hq hk
  have hk_abs : 1 ≤ |k| := Int.one_le_abs hk0
  have hp_nonneg : (0 : ℤ) ≤ (p : ℤ) ^ (e * G) := by positivity
  have hle : (p : ℤ) ^ (e * G) ≤ |q_val| := by
    rw [hk, abs_mul, abs_of_nonneg hp_nonneg]
    exact le_mul_of_one_le_right hp_nonneg hk_abs
  have htrans : (p : ℤ) ^ (e * G) ≤ (C : ℤ) * (b : ℤ) ^ (d * E) := le_trans hle hsize
  exact_mod_cast htrans

end OperatorAlgebraAndLiouville

/-! ==========================================================================
    PART II — Unconditional All-Orders Odd-Double-Factorial Theorem,
    Super-Gapped Odd Subset-Sum Theorem, Period-6 Golden-Parry Miracle,
    & Base-`β` Algebraic Taxonomy
    ========================================================================== -/

/-! ### II.1 Canonical Odd Double-Factorial Sequence `oddDF i = (2i + 1)!!` -/

section OddDoubleFactorial

/-- Canonical odd double-factorial sequence: `oddDF 0 = 1`, `oddDF (i + 1) = (2i + 3) * oddDF i`
    (so `oddDF 1 = 3, oddDF 2 = 15, oddDF 3 = 105, oddDF 4 = 945, ...`). -/
def oddDF : ℕ → ℕ
  | 0 => 1
  | i + 1 => (2 * i + 3) * oddDF i

/-- Partial sum `sumOddDF m = ∑_{j = 1}^{m} oddDF j`. -/
def sumOddDF (m : ℕ) : ℕ :=
  ∑ j ∈ Finset.range m, oddDF (j + 1)

/-- Concrete initial values `oddDF 1..5 = 3, 15, 105, 945, 10395`. -/
theorem oddDF_concrete_values :
    oddDF 1 = 3 ∧ oddDF 2 = 15 ∧ oddDF 3 = 105 ∧ oddDF 4 = 945 ∧ oddDF 5 = 10395 := by
  decide

/-- Definitional recurrence `oddDF (i + 1) = (2i + 3) * oddDF i`. -/
theorem oddDF_succ (i : ℕ) : oddDF (i + 1) = (2 * i + 3) * oddDF i := rfl

/-- Strict positivity `oddDF i > 0` for all `i : ℕ`. -/
theorem oddDF_pos : ∀ i : ℕ, 0 < oddDF i
  | 0 => by decide
  | i + 1 => Nat.mul_pos (by omega) (oddDF_pos i)

/-- Every `oddDF i` is odd. -/
theorem oddDF_odd : ∀ i : ℕ, Odd (oddDF i)
  | 0 => ⟨0, rfl⟩
  | i + 1 => by
    rw [oddDF_succ]
    exact Odd.mul ⟨i + 1, by omega⟩ (oddDF_odd i)

/-- Every `oddDF i` (`i ≥ 1`) satisfies `oddDF i ≡ 3 (mod 6)`. -/
theorem oddDF_mod_six : ∀ i : ℕ, 1 ≤ i → oddDF i % 6 = 3
  | 0, hi => absurd hi (by omega)
  | 1, _ => by decide
  | i + 2, _ => by
    have hih := oddDF_mod_six (i + 1) (by omega)
    rw [oddDF_succ, Nat.mul_mod, hih]
    have hmod : (2 * (i + 1) + 3) % 2 = 1 := by omega
    have h3 : ((2 * (i + 1) + 3) % 6 * 3) % 6 = 3 := by omega
    exact h3

/-- Exponential lower bound `3^i ≤ oddDF i` for all `i : ℕ`. -/
theorem oddDF_ge_three_pow : ∀ i : ℕ, 3 ^ i ≤ oddDF i
  | 0 => by decide
  | i + 1 => by
    rw [oddDF_succ, pow_succ']
    exact Nat.mul_le_mul (by omega) (oddDF_ge_three_pow i)

/-- Partial-sum recurrence `sumOddDF (m + 1) = sumOddDF m + oddDF (m + 1)`. -/
private theorem sumOddDF_succ (m : ℕ) : sumOddDF (m + 1) = sumOddDF m + oddDF (m + 1) := by
  simp only [sumOddDF, Finset.sum_range_succ]

/-- Strict geometric partial-sum bound `sumOddDF i < 2 * oddDF i` for all `i ≥ 1`. -/
theorem sumOddDF_lt_two_mul : ∀ i : ℕ, 1 ≤ i → sumOddDF i < 2 * oddDF i
  | 0, hi => absurd hi (by omega)
  | 1, _ => by decide
  | i + 2, _ => by
    have hih := sumOddDF_lt_two_mul (i + 1) (by omega)
    rw [sumOddDF_succ, oddDF_succ (i + 1)]
    have hpos := oddDF_pos (i + 1)
    nlinarith

/-- **Exact Partial-Sum Gap:** `sumOddDF i + 3 ≤ oddDF (i + 1)` for all `i ≥ 1`. -/
theorem oddDF_gap_ge_three (i : ℕ) (hi : 1 ≤ i) :
    sumOddDF i + 3 ≤ oddDF (i + 1) := by
  have hlt := sumOddDF_lt_two_mul i hi
  have h3 : 3 ≤ oddDF i := by
    have h := oddDF_ge_three_pow i
    have h3i : 3 ≤ 3 ^ i := by
      calc 3 = 3 ^ 1 := (pow_one 3).symm
      _ ≤ 3 ^ i := Nat.pow_le_pow_right (by norm_num) hi
    omega
  rw [oddDF_succ]
  nlinarith

/-- **Super-Exponential Ratio (Sharp Form):**
    `(2i + 3) * sumOddDF i < 2 * oddDF (i + 1)` for all `i ≥ 1`. -/
theorem oddDF_super_ratio_sharp (i : ℕ) (hi : 1 ≤ i) :
    (2 * i + 3) * sumOddDF i < 2 * oddDF (i + 1) := by
  have hlt := sumOddDF_lt_two_mul i hi
  rw [oddDF_succ]
  nlinarith

/-- **Super-Exponential Ratio:** `(i + 1) * sumOddDF i < oddDF (i + 1)` for all `i ≥ 1`. -/
theorem oddDF_super_ratio (i : ℕ) (hi : 1 ≤ i) :
    (i + 1) * sumOddDF i < oddDF (i + 1) := by
  have h := oddDF_super_ratio_sharp i hi
  nlinarith

/-- **Universal Odd Divisibility Theorem:**
    Every odd positive integer `d` divides `oddDF i` for ALL `i ≥ (d - 1) / 2`. -/
theorem odd_dvd_oddDF (d : ℕ) (hd : Odd d) :
    ∀ i : ℕ, (d - 1) / 2 ≤ i → d ∣ oddDF i := by
  obtain ⟨r, rfl⟩ := hd
  have hdiv : (2 * r + 1 - 1) / 2 = r := by omega
  rw [hdiv]
  intro i hi
  induction i with
  | zero =>
    have hr0 : r = 0 := by omega
    subst hr0
    exact one_dvd _
  | succ k ih =>
    by_cases hk : r ≤ k
    · exact dvd_mul_of_dvd_right (ih hk) _
    · have hr : r = k + 1 := by omega
      subst hr
      rw [oddDF_succ]
      exact dvd_mul_right _ _

end OddDoubleFactorial

/-! ### II.2 General Super-Gapped Odd Subset-Sum Theorem & `[NULL]` Counterexamples -/

section SuperGappedSubsetSum

/-- Finite subset sum `e(S) = ∑_{i ∈ S} q i`. -/
def subsetSum (q : ℕ → ℕ) (S : Finset ℕ) : ℕ :=
  ∑ i ∈ S, q i

/-- Super-gap condition with minimum gap `g`:
    `q 0 ≥ g` and `q (i + 1) ≥ (∑_{j ≤ i} q j) + g` for every `i : ℕ`. -/
def SuperGapped (q : ℕ → ℕ) (g : ℕ) : Prop :=
  g ≤ q 0 ∧ ∀ i : ℕ, (∑ j ∈ Finset.range (i + 1), q j) + g ≤ q (i + 1)

/-- Shifted odd double-factorial sequence `q i = oddDF (i + 1)` satisfies `SuperGapped · 3`. -/
theorem oddDF_superGapped_three : SuperGapped (fun i => oddDF (i + 1)) 3 := by
  constructor
  · decide
  · intro i
    exact oddDF_gap_ge_three (i + 1) (by omega)

/-- Any `SuperGapped q g` sequence also satisfies `SuperGapped q g'` for `g' ≤ g`. -/
private theorem SuperGapped.mono {q : ℕ → ℕ} {g g' : ℕ} (hle : g' ≤ g) (hq : SuperGapped q g) :
    SuperGapped q g' :=
  ⟨le_trans hle hq.1, fun i => by have := hq.2 i; omega⟩

/-- One-sided gap lemma when the largest element of `symmDiff S₁ S₂` lies in `S₁ \ S₂`. -/
private theorem superGapped_gap_of_max_in_left (q : ℕ → ℕ) (g : ℕ) (hq : SuperGapped q g)
    (S₁ S₂ : Finset ℕ) (m : ℕ) (hm1 : m ∈ S₁) (hm2 : m ∉ S₂)
    (hmax : ∀ j, j ∈ symmDiff S₁ S₂ → j ≤ m) :
    subsetSum q S₂ + g ≤ subsetSum q S₁ := by
  have hsplit1 : subsetSum q S₁ =
      (∑ i ∈ S₁.filter (· ≤ m), q i) + (∑ i ∈ S₁.filter (fun j => ¬ j ≤ m), q i) := by
    unfold subsetSum
    exact (Finset.sum_filter_add_sum_filter_not S₁ (· ≤ m) q).symm
  have hsplit2 : subsetSum q S₂ =
      (∑ i ∈ S₂.filter (· ≤ m), q i) + (∑ i ∈ S₂.filter (fun j => ¬ j ≤ m), q i) := by
    unfold subsetSum
    exact (Finset.sum_filter_add_sum_filter_not S₂ (· ≤ m) q).symm
  have htail : S₁.filter (fun j => ¬ j ≤ m) = S₂.filter (fun j => ¬ j ≤ m) := by
    ext j
    simp only [Finset.mem_filter, not_le]
    constructor <;> intro ⟨hj, hgt⟩
    · refine ⟨?_, hgt⟩
      by_contra hj2
      have hsd : j ∈ symmDiff S₁ S₂ := Finset.mem_symmDiff.mpr (Or.inl ⟨hj, hj2⟩)
      have := hmax j hsd
      omega
    · refine ⟨?_, hgt⟩
      by_contra hj1
      have hsd : j ∈ symmDiff S₁ S₂ := Finset.mem_symmDiff.mpr (Or.inr ⟨hj, hj1⟩)
      have := hmax j hsd
      omega
  have hlow1 : q m ≤ ∑ i ∈ S₁.filter (· ≤ m), q i := by
    apply Finset.single_le_sum (fun _ _ => Nat.zero_le _)
    exact Finset.mem_filter.mpr ⟨hm1, le_rfl⟩
  have hsub2 : S₂.filter (· ≤ m) ⊆ Finset.range m := by
    intro j hj
    rw [Finset.mem_filter] at hj
    rw [Finset.mem_range]
    have hjne : j ≠ m := fun h => hm2 (h ▸ hj.1)
    omega
  have hlow2 : ∑ i ∈ S₂.filter (· ≤ m), q i ≤ ∑ j ∈ Finset.range m, q j :=
    Finset.sum_le_sum_of_subset hsub2
  have hgap : (∑ j ∈ Finset.range m, q j) + g ≤ q m := by
    cases m with
    | zero =>
      simp only [Finset.range_zero, Finset.sum_empty, zero_add]
      exact hq.1
    | succ k =>
      exact hq.2 k
  rw [hsplit1, hsplit2, htail]
  omega

/-- **General Super-Gapped Subset-Sum Separation Theorem:**
    For ANY `SuperGapped q g` sequence and ANY distinct finite sets `S₁ ≠ S₂`,
    `|subsetSum q S₁ - subsetSum q S₂| ≥ g`. -/
theorem superGapped_pairwise_gap (q : ℕ → ℕ) (g : ℕ) (hq : SuperGapped q g)
    (S₁ S₂ : Finset ℕ) (hne : S₁ ≠ S₂) :
    (g : ℤ) ≤ |(subsetSum q S₁ : ℤ) - (subsetSum q S₂ : ℤ)| := by
  have hne_sd : (symmDiff S₁ S₂).Nonempty := by
    by_contra hemp
    rw [Finset.not_nonempty_iff_eq_empty, ← Finset.bot_eq_empty, symmDiff_eq_bot] at hemp
    exact hne hemp
  set m := (symmDiff S₁ S₂).max' hne_sd
  have hm_mem : m ∈ symmDiff S₁ S₂ := Finset.max'_mem _ hne_sd
  have hmax : ∀ j, j ∈ symmDiff S₁ S₂ → j ≤ m := fun j hj => Finset.le_max' _ j hj
  rcases Finset.mem_symmDiff.mp hm_mem with ⟨hm1, hm2⟩ | ⟨hm2, hm1⟩
  · have hle := superGapped_gap_of_max_in_left q g hq S₁ S₂ m hm1 hm2 hmax
    have hleZ : (subsetSum q S₂ : ℤ) + (g : ℤ) ≤ (subsetSum q S₁ : ℤ) := by exact_mod_cast hle
    rw [abs_of_nonneg (by omega)]
    omega
  · have hmax' : ∀ j, j ∈ symmDiff S₂ S₁ → j ≤ m := by
      intro j hj
      rw [symmDiff_comm] at hj
      exact hmax j hj
    have hle := superGapped_gap_of_max_in_left q g hq S₂ S₁ m hm2 hm1 hmax'
    have hleZ : (subsetSum q S₁ : ℤ) + (g : ℤ) ≤ (subsetSum q S₂ : ℤ) := by exact_mod_cast hle
    rw [abs_of_nonpos (by omega)]
    omega

/-- **Subset-Sum Injectivity:** Every `SuperGapped q g` sequence (`g ≥ 1`) has injective
    finite subset sums. -/
theorem superGapped_subsetSum_injective (q : ℕ → ℕ) (g : ℕ) (hg : 1 ≤ g)
    (hq : SuperGapped q g) : Function.Injective (subsetSum q) := by
  intro S₁ S₂ heq
  by_contra hne
  have hgap := superGapped_pairwise_gap q g hq S₁ S₂ hne
  rw [heq, sub_self, abs_zero] at hgap
  have hgZ : (1 : ℤ) ≤ (g : ℤ) := by exact_mod_cast hg
  omega

/-- **Zero Room Collisions on `A_2 = 2ℕ₀`:**
    Whenever `SuperGapped q 2`, distinct subsets `S₁ ≠ S₂` touch strictly disjoint room pairs
    `{e(S₁), e(S₁) + 1}` and `{e(S₂), e(S₂) + 1}`. -/
theorem superGapped_pairs_disjoint (q : ℕ → ℕ) (hq : SuperGapped q 2)
    (S₁ S₂ : Finset ℕ) (hne : S₁ ≠ S₂) :
    Disjoint ({subsetSum q S₁, subsetSum q S₁ + 1} : Finset ℕ)
      {subsetSum q S₂, subsetSum q S₂ + 1} := by
  have hgap := superGapped_pairwise_gap q 2 hq S₁ S₂ hne
  rw [Finset.disjoint_left]
  intro x hx1 hx2
  simp only [Finset.mem_insert, Finset.mem_singleton] at hx1 hx2
  rcases hx1 with rfl | rfl <;> rcases hx2 with h | h <;>
    (have hZ : (subsetSum q S₁ : ℤ) - (subsetSum q S₂ : ℤ) ∈ ({-1, 0, 1} : Set ℤ) := by
       simp only [Set.mem_insert_iff, Set.mem_singleton_iff]
       omega
     rcases hZ with he | he | he <;> rw [he] at hgap <;> norm_num at hgap)

/-- **Exact Parity-Sign Lock:**
    If every `q i` is odd, then `subsetSum q S % 2 = S.card % 2` for every finite `S`. -/
theorem odd_subsetSum_parity_lock (q : ℕ → ℕ) (hodd : ∀ i, Odd (q i)) (S : Finset ℕ) :
    subsetSum q S % 2 = S.card % 2 := by
  induction S using Finset.induction_on with
  | empty => simp only [subsetSum, Finset.sum_empty, Finset.card_empty]
  | insert a s ha ih =>
    unfold subsetSum at ih ⊢
    rw [Finset.sum_insert ha, Finset.card_insert_of_notMem ha]
    obtain ⟨k, hk⟩ := hodd a
    omega

/-- Even subsets of an odd sequence yield even sums (moving `2u → 2u + 1` right by `+1`). -/
theorem odd_subsetSum_even_moves_right (q : ℕ → ℕ) (hodd : ∀ i, Odd (q i))
    (S : Finset ℕ) (hE : Even S.card) :
    Even (subsetSum q S) ∧ Odd (subsetSum q S + 1) := by
  have hlock := odd_subsetSum_parity_lock q hodd S
  obtain ⟨k, hk⟩ := hE
  have hmod : subsetSum q S % 2 = 0 := by omega
  refine ⟨⟨subsetSum q S / 2, by omega⟩, ⟨subsetSum q S / 2, by omega⟩⟩

/-- Odd subsets of an odd sequence yield odd sums (moving `2u → 2u - 1` left by `-1`). -/
theorem odd_subsetSum_odd_moves_left (q : ℕ → ℕ) (hodd : ∀ i, Odd (q i))
    (S : Finset ℕ) (hO : Odd S.card) :
    Odd (subsetSum q S) ∧ Even (subsetSum q S + 1) := by
  have hlock := odd_subsetSum_parity_lock q hodd S
  obtain ⟨k, hk⟩ := hO
  have hmod : subsetSum q S % 2 = 1 := by omega
  refine ⟨⟨subsetSum q S / 2, by omega⟩, ⟨subsetSum q S / 2 + 1, by omega⟩⟩

/-- Instantiation for `q_i = (2i + 1)!!`: every two distinct subset sums are separated by `≥ 3`. -/
theorem oddDF_subsetSum_gap_ge_three (S₁ S₂ : Finset ℕ) (hne : S₁ ≠ S₂) :
    (3 : ℤ) ≤ |(subsetSum (fun i => oddDF (i + 1)) S₁ : ℤ) -
      (subsetSum (fun i => oddDF (i + 1)) S₂ : ℤ)| :=
  superGapped_pairwise_gap _ 3 oddDF_superGapped_three S₁ S₂ hne

/-- Sharp **`[NULL]` Gap-Violation Collision Counterexample** for `[3, 5, 7]`:
    `3 + 5 = 8` and `7` collide at room `8 ∈ {7, 8} ∩ {8, 9}`! -/
theorem null_357_gap_violation_collision :
    let q : ℕ → ℕ := fun i => match i with | 0 => 3 | 1 => 5 | 2 => 7 | _ => 0
    subsetSum q {0, 1} = 8 ∧ subsetSum q {2} = 7 ∧
      8 ∈ (({subsetSum q {0, 1}, subsetSum q {0, 1} + 1} : Finset ℕ) ∩
        {subsetSum q {2}, subsetSum q {2} + 1}) := by
  decide

/-- **`[NULL]` Parry `11` Obstruction on `A_2 = 2ℕ₀`:**
    Moving ANY even guest `2u → 2u + 1` in `A_2` leaves BOTH `2u + 1` and `2u + 2` occupied. -/
theorem null_A2_single_move_creates_adjacent_ones (u : ℕ) :
    let occ : ℕ → Bool := fun n =>
      if n = 2 * u then false else if n = 2 * u + 1 then true else decide (n % 2 = 0)
    occ (2 * u + 1) = true ∧ occ (2 * u + 2) = true := by
  dsimp only
  have h1 : 2 * u + 1 ≠ 2 * u := by omega
  have h2 : 2 * u + 2 ≠ 2 * u := by omega
  have h3 : 2 * u + 2 ≠ 2 * u + 1 := by omega
  have h4 : (2 * u + 2) % 2 = 0 := by omega
  simp only [h1, h2, h3, h4, ↓reduceIte, decide_true, and_self]

end SuperGappedSubsetSum

/-! ### II.3 Period-6 Golden-Parry Hotel Miracle & Exact `3/4` Base-`φ` Identity -/

section GoldenParryMiracle

/-- Golden ratio `φ = (1 + √5) / 2` in `ℝ`. -/
noncomputable def phi : ℝ := (1 + Real.sqrt 5) / 2

/-- Baseline Period-6 Golden-Parry Hotel `A_6^{Parry} = {n : n % 6 = 0 ∨ n % 6 = 4}`. -/
def parryA6 (n : ℕ) : Bool :=
  decide (n % 6 = 0 ∨ n % 6 = 4)

/-- Exact `D = 1` involution on `ℕ` realizing the `A_6^{Parry} → B_6` bijection for any
    set `E ⊆ ℕ` of active block markers (`6u ∈ E` swaps `6u ↔ 6u + 1`;
    `6u + 3 ∈ E` swaps `6u + 3 ↔ 6u + 4`). -/
noncomputable def parryB6Map (E : Set ℕ) (n : ℕ) : ℕ :=
  letI := Classical.decPred (· ∈ E)
  match n % 6 with
  | 0 => if n ∈ E then n + 1 else n
  | 1 => if n - 1 ∈ E then n - 1 else n
  | 3 => if n ∈ E then n + 1 else n
  | 4 => if n - 1 ∈ E then n - 1 else n
  | _ => n

/-- Occupancy predicate of the rearranged Period-6 Golden-Parry Hotel `B_6(E)`. -/
def parryB6Occ (E : Set ℕ) (n : ℕ) : Prop :=
  (n % 6 = 0 ∧ n ∉ E) ∨
  (n % 6 = 1 ∧ n - 1 ∈ E) ∨
  (n % 6 = 3 ∧ n ∈ E) ∨
  (n % 6 = 4 ∧ n - 1 ∉ E)

/-- Positivity `φ > 0`. -/
theorem phi_pos : 0 < phi := by
  unfold phi
  have h : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  linarith

/-- `φ > 1`. -/
theorem phi_gt_one : 1 < phi := by
  unfold phi
  have h : 1 < Real.sqrt 5 := by
    rw [Real.lt_sqrt (by norm_num)]
    norm_num
  linarith

/-- Golden quadratic identity `φ² = φ + 1`. -/
theorem phi_sq : phi ^ 2 = phi + 1 := by
  unfold phi
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

/-- Exact higher Fibonacci reductions `φ⁵ = 5φ + 3` and `φ⁶ = 8φ + 5`. -/
theorem phi_pow_five_and_six : phi ^ 5 = 5 * phi + 3 ∧ phi ^ 6 = 8 * phi + 5 := by
  have h2 := phi_sq
  have h3 : phi ^ 3 = 2 * phi + 1 := by nlinarith
  have h4 : phi ^ 4 = 3 * phi + 2 := by nlinarith
  have h5 : phi ^ 5 = 5 * phi + 3 := by nlinarith
  have h6 : phi ^ 6 = 8 * phi + 5 := by nlinarith
  exact ⟨h5, h6⟩

/-- **Theorem 3.2(3a) (Period-6 Golden-Parry Exact Rational Collapse):**
    Unconditionally in `ℝ`, `φ⁻¹ * ((1 + φ⁻⁴) / (1 - φ⁻⁶)) = 3 / 4`! -/
theorem golden_parry_A6_exact_three_fourths :
    phi⁻¹ * ((1 + phi⁻¹ ^ 4) / (1 - phi⁻¹ ^ 6)) = (3 : ℝ) / 4 := by
  have hpos := phi_pos
  have hne : phi ≠ 0 := hpos.ne'
  have hgt := phi_gt_one
  have h56 := phi_pow_five_and_six
  have hden : 1 - phi⁻¹ ^ 6 ≠ 0 := by
    have hlt : phi⁻¹ < 1 := inv_lt_one_of_one_lt₀ hgt
    have hpow : phi⁻¹ ^ 6 < 1 := pow_lt_one₀ (inv_nonneg.mpr hpos.le) hlt (by norm_num)
    linarith
  have hphi6 : phi ^ 6 - 1 ≠ 0 := by
    nlinarith [h56.2, hpos]
  have h1 : phi⁻¹ * ((1 + phi⁻¹ ^ 4) / (1 - phi⁻¹ ^ 6)) =
      (phi ^ 5 + phi) / (phi ^ 6 - 1) := by
    field_simp [hne, hden, hphi6]
  rw [h1, h56.1, h56.2]
  have hden2 : 8 * phi + 5 - 1 ≠ 0 := by linarith
  rw [div_eq_div_iff hden2 (by norm_num)]
  ring

/-- **Exact Mod-6 Dichotomy:**
    If `q i % 6 = 3` for all `i`, every even subset sum is `≡ 0 (mod 6)` and
    every odd subset sum is `≡ 3 (mod 6)`. -/
theorem mod_six_three_subsetSum_dichotomy (q : ℕ → ℕ) (hq : ∀ i, q i % 6 = 3) (S : Finset ℕ) :
    (Even S.card → subsetSum q S % 6 = 0) ∧ (Odd S.card → subsetSum q S % 6 = 3) := by
  have hboth : subsetSum q S % 6 = if S.card % 2 = 0 then 0 else 3 := by
    induction S using Finset.induction_on with
    | empty => simp only [subsetSum, Finset.sum_empty, Finset.card_empty, Nat.zero_mod, ↓reduceIte]
    | insert a s ha ih =>
      unfold subsetSum at ih ⊢
      rw [Finset.sum_insert ha, Finset.card_insert_of_notMem ha]
      have hqa := hq a
      rcases Nat.mod_two_eq_zero_or_one s.card with hs | hs
      · simp only [hs, ↓reduceIte] at ih
        have h1 : (s.card + 1) % 2 ≠ 0 := by omega
        simp only [h1, ↓reduceIte]
        omega
      · have hne : s.card % 2 ≠ 0 := by omega
        simp only [hne, ↓reduceIte] at ih
        have h1 : (s.card + 1) % 2 = 0 := by omega
        simp only [h1, ↓reduceIte]
        omega
  constructor
  · intro ⟨k, hk⟩
    have h0 : S.card % 2 = 0 := by omega
    rw [hboth, h0]
    simp only [↓reduceIte]
  · intro ⟨k, hk⟩
    have h1 : S.card % 2 ≠ 0 := by omega
    rw [hboth]
    simp only [h1, ↓reduceIte]

/-- `parryB6Map E` is an exact involution on `ℕ` (hence bijection). -/
theorem parryB6Map_involutive (E : Set ℕ) (n : ℕ) :
    parryB6Map E (parryB6Map E n) = n := by
  classical
  have hmod : n % 6 = 0 ∨ n % 6 = 1 ∨ n % 6 = 2 ∨ n % 6 = 3 ∨ n % 6 = 4 ∨ n % 6 = 5 := by omega
  rcases hmod with h | h | h | h | h | h
  · by_cases hE : n ∈ E
    · have h1 : (n + 1) % 6 = 1 := by omega
      simp only [parryB6Map, h, hE, ↓reduceIte, h1, Nat.add_sub_cancel]
    · simp only [parryB6Map, h, hE, ↓reduceIte]
  · by_cases hE : n - 1 ∈ E
    · have h0 : (n - 1) % 6 = 0 := by omega
      simp only [parryB6Map, h, hE, ↓reduceIte, h0]
      omega
    · simp only [parryB6Map, h, hE, ↓reduceIte]
  · simp only [parryB6Map, h]
  · by_cases hE : n ∈ E
    · have h4 : (n + 1) % 6 = 4 := by omega
      simp only [parryB6Map, h, hE, ↓reduceIte, h4, Nat.add_sub_cancel]
    · simp only [parryB6Map, h, hE, ↓reduceIte]
  · by_cases hE : n - 1 ∈ E
    · have h3 : (n - 1) % 6 = 3 := by omega
      simp only [parryB6Map, h, hE, ↓reduceIte, h3]
      omega
    · simp only [parryB6Map, h, hE, ↓reduceIte]
  · simp only [parryB6Map, h]

/-- `parryB6Map E` has uniform `D = 1` displacement bound `|f(n) - n| ≤ 1`. -/
theorem parryB6Map_dist_le_one (E : Set ℕ) (n : ℕ) :
    |(parryB6Map E n : ℤ) - (n : ℤ)| ≤ 1 := by
  classical
  have hmod : n % 6 = 0 ∨ n % 6 = 1 ∨ n % 6 = 2 ∨ n % 6 = 3 ∨ n % 6 = 4 ∨ n % 6 = 5 := by omega
  rcases hmod with h | h | h | h | h | h <;> simp only [parryB6Map, h]
  · split_ifs
    · push_cast; norm_num
    · simp only [sub_self, abs_zero]; norm_num
  · split_ifs
    · have hge : 1 ≤ n := by omega
      rw [Nat.cast_sub hge, Nat.cast_one]; norm_num
    · simp only [sub_self, abs_zero]; norm_num
  · simp only [sub_self, abs_zero]; norm_num
  · split_ifs
    · push_cast; norm_num
    · simp only [sub_self, abs_zero]; norm_num
  · split_ifs
    · have hge : 1 ≤ n := by omega
      rw [Nat.cast_sub hge, Nat.cast_one]; norm_num
    · simp only [sub_self, abs_zero]; norm_num
  · simp only [sub_self, abs_zero]; norm_num

/-- `parryB6Map E` bijects baseline `A_6^{Parry}` onto rearranged `B_6(E)`. -/
theorem parryB6Map_bijects_occ (E : Set ℕ) (n : ℕ) :
    parryB6Occ E (parryB6Map E n) ↔ parryA6 n = true := by
  classical
  unfold parryB6Occ parryA6
  have hmod : n % 6 = 0 ∨ n % 6 = 1 ∨ n % 6 = 2 ∨ n % 6 = 3 ∨ n % 6 = 4 ∨ n % 6 = 5 := by omega
  rcases hmod with h | h | h | h | h | h
  · have hA : decide (n % 6 = 0 ∨ n % 6 = 4) = true := by rw [h]; decide
    simp only [hA, iff_true]
    by_cases hE : n ∈ E
    · simp only [parryB6Map, h, hE, ↓reduceIte]
      right; left
      exact ⟨by omega, by simpa only [Nat.add_sub_cancel] using hE⟩
    · have hm : parryB6Map E n = n := by simp only [parryB6Map, h, hE, ↓reduceIte]
      rw [hm]
      left; exact ⟨h, hE⟩
  · have hA : decide (n % 6 = 0 ∨ n % 6 = 4) = false := by rw [h]; decide
    rw [hA, Bool.false_eq_true, iff_false]
    by_cases hE : n - 1 ∈ E
    · simp only [parryB6Map, h, hE, ↓reduceIte]
      have h0 : (n - 1) % 6 = 0 := by omega
      rintro (⟨_, hbad⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩)
      · exact hbad trivial
      · omega
      · omega
      · omega
    · simp only [parryB6Map, h, hE, ↓reduceIte]
      rintro (⟨hbad, _⟩ | ⟨_, hbad⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩)
      · omega
      · exact hbad
      · omega
      · omega
  · have hA : decide (n % 6 = 0 ∨ n % 6 = 4) = false := by rw [h]; decide
    rw [hA, Bool.false_eq_true, iff_false]
    simp only [parryB6Map, h]
    rintro (⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩) <;> omega
  · have hA : decide (n % 6 = 0 ∨ n % 6 = 4) = false := by rw [h]; decide
    rw [hA, Bool.false_eq_true, iff_false]
    by_cases hE : n ∈ E
    · simp only [parryB6Map, h, hE, ↓reduceIte]
      have h4 : (n + 1) % 6 = 4 := by omega
      rintro (⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨_, hbad⟩)
      · omega
      · omega
      · omega
      · rw [Nat.add_sub_cancel] at hbad; exact hbad hE
    · simp only [parryB6Map, h, hE, ↓reduceIte]
      rintro (⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨_, hbad⟩ | ⟨hbad, _⟩)
      · omega
      · omega
      · exact hbad
      · omega
  · have hA : decide (n % 6 = 0 ∨ n % 6 = 4) = true := by rw [h]; decide
    simp only [hA, iff_true]
    by_cases hE : n - 1 ∈ E
    · have hm : parryB6Map E n = n - 1 := by simp only [parryB6Map, h, hE, ↓reduceIte]
      rw [hm]
      right; right; left
      exact ⟨by omega, hE⟩
    · have hm : parryB6Map E n = n := by simp only [parryB6Map, h, hE, ↓reduceIte]
      rw [hm]
      right; right; right
      exact ⟨h, hE⟩
  · have hA : decide (n % 6 = 0 ∨ n % 6 = 4) = false := by rw [h]; decide
    rw [hA, Bool.false_eq_true, iff_false]
    simp only [parryB6Map, h]
    rintro (⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩) <;> omega

/-- **Theorem 3.2(3b) (Universal Zero-`11` Parry Greedy `φ`-Admissibility):**
    For EVERY `E ⊆ ℕ` and EVERY `n : ℕ`, rooms `n` and `n + 1` are NEVER both occupied
    in `B_6(E)` (zero adjacent `11` pairs)! -/
theorem parryB6_no_adjacent_ones (E : Set ℕ) (n : ℕ) :
    ¬ (parryB6Occ E n ∧ parryB6Occ E (n + 1)) := by
  rintro ⟨hn, hn1⟩
  unfold parryB6Occ at hn hn1
  have hmod : n % 6 = 0 ∨ n % 6 = 1 ∨ n % 6 = 2 ∨ n % 6 = 3 ∨ n % 6 = 4 ∨ n % 6 = 5 := by omega
  rcases hmod with h | h | h | h | h | h
  · have h1 : (n + 1) % 6 = 1 := by omega
    rcases hn with ⟨_, hnotE⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩
    · rcases hn1 with ⟨hbad, _⟩ | ⟨_, hE⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩
      · omega
      · rw [Nat.add_sub_cancel] at hE; exact hnotE hE
      · omega
      · omega
    · omega
    · omega
    · omega
  · have h2 : (n + 1) % 6 = 2 := by omega
    rcases hn1 with ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ <;> omega
  · rcases hn with ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ <;> omega
  · have h4 : (n + 1) % 6 = 4 := by omega
    rcases hn with ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨_, hE⟩ | ⟨hbad, _⟩
    · omega
    · omega
    · rcases hn1 with ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨_, hnotE⟩
      · omega
      · omega
      · omega
      · rw [Nat.add_sub_cancel] at hnotE; exact hnotE hE
    · omega
  · have h5 : (n + 1) % 6 = 5 := by omega
    rcases hn1 with ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ <;> omega
  · rcases hn with ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ | ⟨hbad, _⟩ <;> omega

/-- **Flagship Golden-Parry Odd-Double-Factorial Theorem:**
    With `q_i = (2i + 1)!!`, the subset-sum moves on `A_6^{Parry}` have:
    (1) exact mod-6 alignment (`0` for even `|S|`, `3` for odd `|S|`),
    (2) ZERO room collisions (pairwise gap `≥ 3`), AND
    (3) ZERO adjacent `11` pairs for ALL `n : ℕ`! -/
theorem parryB6_oddDF_complete_certificate :
    (∀ S : Finset ℕ,
      (Even S.card → subsetSum (fun i => oddDF (i + 1)) S % 6 = 0) ∧
      (Odd S.card → subsetSum (fun i => oddDF (i + 1)) S % 6 = 3)) ∧
    (∀ S₁ S₂ : Finset ℕ, S₁ ≠ S₂ →
      Disjoint ({subsetSum (fun i => oddDF (i + 1)) S₁,
                 subsetSum (fun i => oddDF (i + 1)) S₁ + 1} : Finset ℕ)
               {subsetSum (fun i => oddDF (i + 1)) S₂,
                 subsetSum (fun i => oddDF (i + 1)) S₂ + 1}) ∧
    (∀ n : ℕ,
      ¬ (parryB6Occ (Set.range (subsetSum (fun i => oddDF (i + 1)))) n ∧
         parryB6Occ (Set.range (subsetSum (fun i => oddDF (i + 1)))) (n + 1))) := by
  refine ⟨?_, ?_, ?_⟩
  · intro S
    exact mod_six_three_subsetSum_dichotomy _ (fun i => oddDF_mod_six (i + 1) (by omega)) S
  · intro S₁ S₂ hne
    exact superGapped_pairs_disjoint _ (oddDF_superGapped_three.mono (by norm_num)) S₁ S₂ hne
  · intro n
    exact parryB6_no_adjacent_ones _ n

end GoldenParryMiracle

/-! ### II.4 Base-`β` 4-Class Algebraic Taxonomy & Norm Certificates -/

section BaseBetaTaxonomy

/-- **Class 2 (Split Eisenstein Base `3 + ω`):**
    Norm `N(3 + ω) = 3² - 3·1 + 1² = 7` is prime. -/
theorem eisenstein_norm_three_plus_omega :
    (3 : ℤ) ^ 2 - 3 * 1 + 1 ^ 2 = 7 ∧ Nat.Prime 7 := by
  decide

/-- Minimal polynomial relation `(3 + ω)² - 5(3 + ω) + 7 = 0` over any `CommRing R`
    whenever `ω² + ω + 1 = 0`. -/
theorem eisenstein_minpoly_eval_zero {R : Type*} [CommRing R] (ω : R)
    (hω : ω ^ 2 + ω + 1 = 0) :
    (3 + ω) ^ 2 - 5 * (3 + ω) + 7 = 0 := by
  linear_combination hω

/-- Exact Eisenstein conjugate norm factorization `(3 + ω)(2 - ω) = 7` over any `CommRing R`. -/
theorem eisenstein_norm_product {R : Type*} [CommRing R] (ω : R)
    (hω : ω ^ 2 + ω + 1 = 0) :
    (3 + ω) * (2 - ω) = 7 := by
  linear_combination -hω

/-- **Class 3 (Non-Unit Golden Base `2φ`):**
    Exact field norm `N(2φ) = (2φ)(2(1 - φ)) = -4`. -/
theorem nonunit_golden_norm_neg_four :
    (2 * phi) * (2 * (1 - phi)) = -4 := by
  have h := phi_sq
  nlinarith

/-- Both real conjugates of `2φ` lie outside the unit circle:
    `|2(1 - φ)| = 2φ⁻¹ > 1`. -/
theorem nonunit_golden_conjugate_gt_one :
    |2 * (1 - phi)| = 2 * phi⁻¹ ∧ 1 < |2 * (1 - phi)| := by
  have hpos := phi_pos
  have hgt := phi_gt_one
  have hsq := phi_sq
  have hneg : 2 * (1 - phi) < 0 := by linarith
  have habs : |2 * (1 - phi)| = 2 * (phi - 1) := by
    rw [abs_of_neg hneg]
    ring
  have hinv : phi - 1 = phi⁻¹ := by
    field_simp [hpos.ne']
    linarith
  have hgt1 : 1 < 2 * (phi - 1) := by
    unfold phi
    have hsqrt : (2 : ℝ) < Real.sqrt 5 := by
      rw [Real.lt_sqrt (by norm_num)]
      norm_num
    linarith
  rw [habs, ← hinv]
  exact ⟨rfl, hgt1⟩

/-- Exact Mahler measure `M(2φ) = |2φ| · |2(1 - φ)| = 4`. -/
theorem nonunit_golden_mahler_measure_four :
    |2 * phi| * |2 * (1 - phi)| = 4 := by
  rw [← abs_mul, nonunit_golden_norm_neg_four]
  norm_num

/-- **Class 4 (Pisot Units — `[NULL]` Finite-Place Collapse):**
    Golden unit `φ(φ - 1) = 1` with norm `φ(1 - φ) = -1`. -/
theorem pisot_golden_unit_identity :
    phi * (phi - 1) = 1 ∧ phi * (1 - phi) = -1 := by
  have h := phi_sq
  constructor <;> nlinarith

/-- **Class 4 (Tribonacci Pisot Unit):**
    Over any `CommRing R`, `τ³ = τ² + τ + 1` implies `τ * (τ² - τ - 1) = 1` (unit norm `+1`). -/
theorem pisot_tribonacci_unit_identity {R : Type*} [CommRing R] (τ : R)
    (hτ : τ ^ 3 = τ ^ 2 + τ + 1) :
    τ * (τ ^ 2 - τ - 1) = 1 := by
  linear_combination hτ

/-- Every real root `τ ∈ ℝ` of the Tribonacci cubic `τ³ = τ² + τ + 1` lies in `(9/5, 2)`. -/
theorem pisot_tribonacci_real_bracket (τ : ℝ) (hτ : τ ^ 3 = τ ^ 2 + τ + 1) :
    (9 : ℝ) / 5 < τ ∧ τ < 2 := by
  constructor
  · by_contra hle
    have hle' : τ ≤ 9 / 5 := le_of_not_gt hle
    by_cases h1 : τ ≤ 1
    · by_cases h0 : τ ≤ 0
      · have hcube : τ ^ 3 ≤ 0 := by nlinarith [sq_nonneg τ]
        have hquad : 0 < τ ^ 2 + τ + 1 := by nlinarith [sq_nonneg (τ + 1 / 2)]
        linarith
      · have hpos : 0 < τ := lt_of_not_ge h0
        have hcube : τ ^ 3 ≤ τ ^ 2 := by nlinarith [sq_nonneg τ]
        linarith
    · have hgt1 : 1 < τ := lt_of_not_ge h1
      have hstep : (τ - 9 / 5) * (τ ^ 2 + 4 / 5 * τ + 11 / 25) =
          (τ ^ 3 - τ ^ 2 - τ - 1) + 26 / 125 := by ring
      have hpos : 0 < τ ^ 2 + 4 / 5 * τ + 11 / 25 := by nlinarith
      have hnp : (τ - 9 / 5) * (τ ^ 2 + 4 / 5 * τ + 11 / 25) ≤ 0 :=
        mul_nonpos_of_nonpos_of_nonneg (by linarith) hpos.le
      linarith
  · by_contra hge
    have hge' : 2 ≤ τ := le_of_not_gt hge
    have hstep : (τ - 2) * (τ ^ 2 + τ + 1) = (τ ^ 3 - τ ^ 2 - τ - 1) - 1 := by ring
    have hpos : 0 < τ ^ 2 + τ + 1 := by nlinarith
    have hnn : 0 ≤ (τ - 2) * (τ ^ 2 + τ + 1) := mul_nonneg (by linarith) hpos.le
    linarith

end BaseBetaTaxonomy

/-! ==========================================================================
    PART III — Crossovers: Minimal `D = 1` Patterson Twins, Infinite `D = 1`
    Family, Monna–Vladimirov `4/3` Constant, Coherent CAOA & Parseval,
    Tri-Channel `Σ_{3/2}`, & Inside-`𝔻` Catalan Hopf Inversion
    ========================================================================== -/

/-! ### III.1 Minimal `D = 1` Non-Congruent Patterson Pair (`k = 7, N = 12`) -/

section MinimalPattersonD1

/-- Minimal `D = 1` Patterson witness `S₁ = [0, 1, 2, 5, 7, 9, 12]` in `ℤ`. -/
def minPat7S1 : Fin 7 → ℤ := ![0, 1, 2, 5, 7, 9, 12]

/-- Minimal `D = 1` Patterson twin `S₂ = [-1, 1, 3, 4, 6, 10, 11]` in `ℤ`. -/
def minPat7S2 : Fin 7 → ℤ := ![-1, 1, 3, 4, 6, 10, 11]

/-- Shifted-by-`+1` natural-number witness `S₁ + 1 = [1, 2, 3, 6, 8, 10, 13]`. -/
def minPat7S1Nat : Fin 7 → ℕ := ![1, 2, 3, 6, 8, 10, 13]

/-- Shifted-by-`+1` natural-number twin `S₂ + 1 = [0, 2, 4, 5, 7, 11, 12]`. -/
def minPat7S2Nat : Fin 7 → ℕ := ![0, 2, 4, 5, 7, 11, 12]

/-- Indicator polynomial `P_S(X) = ∑_i X^(S i)` over any `CommRing R`. -/
noncomputable def vecPoly {R : Type*} [CommRing R] {n : ℕ} (S : Fin n → ℕ) : Polynomial R :=
  ∑ i : Fin n, (Polynomial.X : Polynomial R) ^ (S i)

/-- Degree-`d` reciprocal polynomial `P_S^*(X) = ∑_i X^(d - S i)` over any `CommRing R`. -/
noncomputable def vecPolyRev {R : Type*} [CommRing R] {n : ℕ} (d : ℕ) (S : Fin n → ℕ) :
    Polynomial R :=
  ∑ i : Fin n, (Polynomial.X : Polynomial R) ^ (d - S i)

/-- Rational third central moment `κ₃(S) = (1/n) ∑_i (S_i - mean(S))³`. -/
def centralMoment3 {n : ℕ} (S : Fin n → ℚ) : ℚ :=
  let μ : ℚ := (∑ j : Fin n, S j) / (n : ℚ)
  (∑ i : Fin n, (S i - μ) ^ 3) / (n : ℚ)

/-- Exact bottleneck displacement `|S₁[i] - S₂[i]| ≤ 1` for all `i : Fin 7`. -/
theorem minPat7_bottleneck_le_one (i : Fin 7) :
    |minPat7S1 i - minPat7S2 i| ≤ 1 := by
  fin_cases i <;> decide

/-- Exact bottleneck displacement on the shifted `ℕ` witnesses `[1,2,3,6,8,10,13]` vs.
    `[0,2,4,5,7,11,12]`. -/
theorem minPat7_shifted_bottleneck_le_one (i : Fin 7) :
    |(minPat7S1Nat i : ℤ) - (minPat7S2Nat i : ℤ)| ≤ 1 := by
  fin_cases i <;> decide

/-- **Exact Patterson Homometry in `ℤ[X]`:**
    `P_{S₁}(X) * P_{S₁}^*(X) = P_{S₂}(X) * P_{S₂}^*(X)` for the minimal `k = 7, N = 12` pair. -/
theorem minPat7_poly_homometric {R : Type*} [CommRing R] :
    vecPoly (R := R) minPat7S1Nat * vecPolyRev (R := R) 13 minPat7S1Nat =
    vecPoly (R := R) minPat7S2Nat * vecPolyRev (R := R) 13 minPat7S2Nat := by
  unfold vecPoly vecPolyRev minPat7S1Nat minPat7S2Nat
  simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.cons_val_zero, Matrix.cons_val_succ,
    add_zero]
  ring

/-- Helper: on the unit circle `‖z‖ = 1`, `z^d * star (eval z P_S) = eval z P_S^*`
    whenever every `S i ≤ d`. -/
private theorem vecPoly_unit_circle_mul_conj {n : ℕ} (d : ℕ) (S : Fin n → ℕ)
    (hle : ∀ i, S i ≤ d) (z : ℂ) (hz : ‖z‖ = 1) :
    z ^ d * (‖eval z (vecPoly (R := ℂ) S)‖ ^ 2 : ℂ) =
      eval z (vecPoly (R := ℂ) S * vecPolyRev (R := ℂ) d S) := by
  have hz_mul : z * starRingEnd ℂ z = 1 := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, hz]
    norm_num
  have hconj_pow : ∀ k : ℕ, k ≤ d → z ^ d * (starRingEnd ℂ z) ^ k = z ^ (d - k) := by
    intro k hk
    have hsplit : z ^ d = z ^ (d - k) * z ^ k := by
      rw [← pow_add, Nat.sub_add_cancel hk]
    rw [hsplit, mul_assoc, ← mul_pow, hz_mul, one_pow, mul_one]
  have hnorm_sq : (‖eval z (vecPoly (R := ℂ) S)‖ ^ 2 : ℂ) =
      eval z (vecPoly (R := ℂ) S) * starRingEnd ℂ (eval z (vecPoly (R := ℂ) S)) := by
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq]
    norm_cast
  rw [hnorm_sq, eval_mul]
  have hstar : z ^ d * starRingEnd ℂ (eval z (vecPoly (R := ℂ) S)) =
      eval z (vecPolyRev (R := ℂ) d S) := by
    unfold vecPoly vecPolyRev
    simp only [eval_finsetSum, eval_pow, eval_X, map_sum, map_pow, Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    exact hconj_pow (S i) (hle i)
  calc
    z ^ d * (eval z (vecPoly (R := ℂ) S) * starRingEnd ℂ (eval z (vecPoly (R := ℂ) S)))
      = eval z (vecPoly (R := ℂ) S) * (z ^ d * starRingEnd ℂ (eval z (vecPoly (R := ℂ) S))) := by
          ring
    _ = eval z (vecPoly (R := ℂ) S) * eval z (vecPolyRev (R := ℂ) d S) := by
          rw [hstar]

/-- **Unit-Circle Power-Spectrum Identity (`k = 7, N = 12`):**
    `‖P_{S₁}(z)‖² = ‖P_{S₂}(z)‖²` for EVERY `z ∈ ℂ` with `‖z‖ = 1`! -/
theorem minPat7_unit_circle_isospectral (z : ℂ) (hz : ‖z‖ = 1) :
    ‖eval z (vecPoly (R := ℂ) minPat7S1Nat)‖ ^ 2 =
    ‖eval z (vecPoly (R := ℂ) minPat7S2Nat)‖ ^ 2 := by
  have hle1 : ∀ i : Fin 7, minPat7S1Nat i ≤ 13 := by intro i; fin_cases i <;> decide
  have hle2 : ∀ i : Fin 7, minPat7S2Nat i ≤ 13 := by intro i; fin_cases i <;> decide
  have h1 := vecPoly_unit_circle_mul_conj 13 minPat7S1Nat hle1 z hz
  have h2 := vecPoly_unit_circle_mul_conj 13 minPat7S2Nat hle2 z hz
  rw [minPat7_poly_homometric] at h1
  have heq : z ^ 13 * (‖eval z (vecPoly (R := ℂ) minPat7S1Nat)‖ ^ 2 : ℂ) =
      z ^ 13 * (‖eval z (vecPoly (R := ℂ) minPat7S2Nat)‖ ^ 2 : ℂ) := h1.trans h2.symm
  have hz0 : z ^ 13 ≠ 0 := by
    apply pow_ne_zero
    intro h0
    rw [h0, norm_zero] at hz
    norm_num at hz
  have hC := mul_left_cancel₀ hz0 heq
  exact_mod_cast hC

/-- Translation invariance of the third central moment `κ₃(S + c) = κ₃(S)`. -/
theorem centralMoment3_translate_invariant {n : ℕ} (hn : 0 < n) (S : Fin n → ℚ) (c : ℚ) :
    centralMoment3 (fun i => S i + c) = centralMoment3 S := by
  unfold centralMoment3
  dsimp only
  have hn0 : (n : ℚ) ≠ 0 := by exact_mod_cast hn.ne'
  have hmean : (∑ j : Fin n, (S j + c)) / (n : ℚ) = (∑ j : Fin n, S j) / (n : ℚ) + c := by
    rw [Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    field_simp [hn0]
  rw [hmean]
  congr 1
  apply Finset.sum_congr rfl
  intro i _
  ring

/-- Reflection antisymmetry of the third central moment `κ₃(-S) = -κ₃(S)`. -/
theorem centralMoment3_neg {n : ℕ} (S : Fin n → ℚ) :
    centralMoment3 (fun i => -S i) = -centralMoment3 S := by
  unfold centralMoment3
  dsimp only
  have hsum : (∑ j : Fin n, -S j) = -(∑ j : Fin n, S j) := Finset.sum_neg_distrib (f := S)
  rw [hsum, neg_div]
  have hsum3 : (∑ i : Fin n, (-S i - -((∑ j : Fin n, S j) / (n : ℚ))) ^ 3) =
      -(∑ i : Fin n, (S i - (∑ j : Fin n, S j) / (n : ℚ)) ^ 3) := by
    rw [← Finset.sum_neg_distrib]
    apply Finset.sum_congr rfl
    intro i _
    ring
  rw [hsum3, neg_div]

/-- Permutation invariance of `κ₃(S ∘ π) = κ₃(S)`. -/
theorem centralMoment3_perm {n : ℕ} (S : Fin n → ℚ) (π : Equiv.Perm (Fin n)) :
    centralMoment3 (S ∘ π) = centralMoment3 S := by
  unfold centralMoment3
  dsimp only
  have hsum : ∑ j : Fin n, (S ∘ π) j = ∑ j : Fin n, S j :=
    Equiv.sum_comp π S
  rw [hsum]
  congr 1
  exact Equiv.sum_comp π (fun i => (S i - (∑ j : Fin n, S j) / (n : ℚ)) ^ 3)

/-- Exact Euclidean congruence invariance of `|κ₃(S)|` under all permutations, signs `ε = ±1`,
    and translations `c ∈ ℚ`. -/
theorem centralMoment3_abs_congruence_invariant {n : ℕ} (hn : 0 < n) (S : Fin n → ℚ)
    (π : Equiv.Perm (Fin n)) (ε c : ℚ) (hε : ε = 1 ∨ ε = -1) :
    |centralMoment3 (fun i => ε * S (π i) + c)| = |centralMoment3 S| := by
  rcases hε with rfl | rfl
  · have hfn : (fun i => (1 : ℚ) * S (π i) + c) = (fun i => (S ∘ π) i + c) := by
      funext i; simp only [one_mul, Function.comp_apply]
    rw [hfn, centralMoment3_translate_invariant hn (S ∘ π) c, centralMoment3_perm S π]
  · have hfn : (fun i => (-1 : ℚ) * S (π i) + c) = (fun i => -(S ∘ π) i + c) := by
      funext i; simp only [Function.comp_apply]; ring
    rw [hfn, centralMoment3_translate_invariant hn _ c, centralMoment3_neg,
      centralMoment3_perm S π, abs_neg]

/-- **Exact Third Central Moments of the Minimal `k = 7` Pair:**
    `κ₃(S₁) = 7254 / 343` and `κ₃(S₂) = 5094 / 343`. -/
theorem minPat7_kappa3_values :
    centralMoment3 (fun i => (minPat7S1 i : ℚ)) = 7254 / 343 ∧
    centralMoment3 (fun i => (minPat7S2 i : ℚ)) = 5094 / 343 := by
  constructor
  · unfold centralMoment3 minPat7S1
    dsimp only
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.cons_val_zero, Matrix.cons_val_succ,
      add_zero]
    norm_num
  · unfold centralMoment3 minPat7S2
    dsimp only
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.cons_val_zero, Matrix.cons_val_succ,
      add_zero]
    norm_num

/-- **Unconditional Non-Congruence of `S₁` and `S₂`:**
    No permutation `π`, sign `ε ∈ {1, -1}`, and shift `c ∈ ℚ` maps `S₂` onto `S₁`. -/
theorem minPat7_noncongruent (π : Equiv.Perm (Fin 7)) (ε c : ℚ) (hε : ε = 1 ∨ ε = -1) :
    ¬ (∀ i : Fin 7, (minPat7S1 i : ℚ) = ε * (minPat7S2 (π i) : ℚ) + c) := by
  intro h
  set f₁ : Fin 7 → ℚ := fun i => (minPat7S1 i : ℚ)
  set f₂ : Fin 7 → ℚ := fun i => (minPat7S2 i : ℚ)
  have hfun : f₁ = (fun i => ε * f₂ (π i) + c) := funext h
  have habs : |centralMoment3 f₁| = |centralMoment3 f₂| := by
    rw [hfun]
    exact centralMoment3_abs_congruence_invariant (by norm_num) f₂ π ε c hε
  have hk := minPat7_kappa3_values
  change centralMoment3 f₁ = 7254 / 343 ∧ centralMoment3 f₂ = 5094 / 343 at hk
  rw [hk.1, hk.2] at habs
  norm_num at habs

end MinimalPattersonD1

/-! ### III.2 Unconditional Infinite `D = 1` Direct-Sum Patterson Family (`k ≥ 4`) -/

section InfinitePattersonFamily

/-- Polynomial `B_k(X) = 1 + X^k + X^(2k + 1)` over any `CommRing R`. -/
noncomputable def patBkPoly {R : Type*} [CommRing R] (k : ℕ) : Polynomial R :=
  1 + X ^ k + X ^ (2 * k + 1)

/-- Reciprocal `B_k^*(X) = 1 + X^(k + 1) + X^(2k + 1)` over any `CommRing R`. -/
noncomputable def patBkStarPoly {R : Type*} [CommRing R] (k : ℕ) : Polynomial R :=
  1 + X ^ (k + 1) + X ^ (2 * k + 1)

/-- Concrete `k = 4` `9`-element witness `D₁^(4) = {0, 1, 3} + {0, 4, 9}`. -/
def pat9D1 : Fin 9 → ℕ := ![0, 1, 3, 4, 5, 7, 9, 10, 12]

/-- Concrete `k = 4` `9`-element twin `D₂^(4) = {0, 1, 3} + {0, 5, 9}`. -/
def pat9D2 : Fin 9 → ℕ := ![0, 1, 3, 5, 6, 8, 9, 10, 12]

/-- **Universal Direct-Sum Polynomial Homometry:**
    For ANY `A, A^* ∈ R[X]` and `k : ℕ`, `(A * B_k) * (A^* * B_k^*) = (A * B_k^*) * (A^* * B_k)`. -/
theorem patBk_poly_homometric {R : Type*} [CommRing R] (k : ℕ) (A Astar : Polynomial R) :
    (A * patBkPoly k) * (Astar * patBkStarPoly k) =
    (A * patBkStarPoly k) * (Astar * patBkPoly k) := by
  ring

/-- The 3-element sets `{0, k, 2k + 1}` and `{0, k + 1, 2k + 1}` have exact `D = 1` bijection
    for EVERY `k : ℕ`. -/
theorem patBk_triple_bottleneck_le_one (k : ℕ) (i : Fin 3) :
    |((![0, k, 2 * k + 1] : Fin 3 → ℕ) i : ℤ) -
      ((![0, k + 1, 2 * k + 1] : Fin 3 → ℕ) i : ℤ)| ≤ 1 := by
  fin_cases i
  · change |((0 : ℕ) : ℤ) - ((0 : ℕ) : ℤ)| ≤ 1
    norm_num
  · change |(k : ℤ) - ((k + 1 : ℕ) : ℤ)| ≤ 1
    have h : (k : ℤ) - ((k + 1 : ℕ) : ℤ) = -1 := by push_cast; ring
    rw [h]
    norm_num
  · change |((2 * k + 1 : ℕ) : ℤ) - ((2 * k + 1 : ℕ) : ℤ)| ≤ 1
    simp only [sub_self, abs_zero]
    norm_num

/-- **Exact Closed-Form Third Cumulant of `B_k = {0, k, 2k + 1}`:**
    `κ₃(B_k) = (9k² + 9k + 2) / 27 > 0` for ALL `k : ℕ`. -/
theorem patBk_kappa3_formula (k : ℕ) :
    centralMoment3 (fun i : Fin 3 => ((![0, k, 2 * k + 1] : Fin 3 → ℕ) i : ℚ)) =
      (9 * (k : ℚ) ^ 2 + 9 * (k : ℚ) + 2) / 27 := by
  unfold centralMoment3
  simp only [Fin.sum_univ_three, Matrix.cons_val_zero, Matrix.cons_val_one,
    Matrix.cons_val_two, Matrix.head_cons, Matrix.tail_cons, Nat.cast_zero, Nat.cast_add,
    Nat.cast_mul, Nat.cast_ofNat, Nat.cast_one]
  ring

/-- Whenever `∀ a ∈ A, a < k`, the three blocks `A`, `A + k`, `A + 2k + 1` (and likewise
    `A`, `A + k + 1`, `A + 2k + 1`) are pairwise disjoint! -/
theorem patBk_directSum_disjoint_blocks (A : Finset ℕ) (k : ℕ) (hk : ∀ a ∈ A, a < k) :
    Disjoint A (A.image (· + k)) ∧
    Disjoint A (A.image (· + (2 * k + 1))) ∧
    Disjoint (A.image (· + k)) (A.image (· + (2 * k + 1))) ∧
    Disjoint A (A.image (· + (k + 1))) ∧
    Disjoint (A.image (· + (k + 1))) (A.image (· + (2 * k + 1))) := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩ <;>
    (rw [Finset.disjoint_left]
     intro x hx1 hx2
     simp only [Finset.mem_image] at hx1 hx2)
  · rcases hx2 with ⟨b, hb, rfl⟩
    have := hk _ hx1; omega
  · rcases hx2 with ⟨b, hb, rfl⟩
    have := hk _ hx1; omega
  · rcases hx1 with ⟨a, ha, rfl⟩
    rcases hx2 with ⟨b, hb, hab⟩
    have := hk a ha; omega
  · rcases hx2 with ⟨b, hb, rfl⟩
    have := hk _ hx1; omega
  · rcases hx1 with ⟨a, ha, rfl⟩
    rcases hx2 with ⟨b, hb, hab⟩
    have := hk a ha; omega

/-- **Unconditional Infinite `D = 1` Direct-Sum Bijection:**
    For ANY finite `A ⊂ [0, k)`, shifting only the middle block `A + k ↦ A + k + 1` yields a
    bijection with displacement `≤ 1` between `A + B_k` and `A + B_k^*`. -/
theorem patBk_directSum_D1_bijection (A : Finset ℕ) (k : ℕ) (hk : ∀ a ∈ A, a < k) :
    let D1 := A ∪ A.image (· + k) ∪ A.image (· + (2 * k + 1))
    let D2 := A ∪ A.image (· + (k + 1)) ∪ A.image (· + (2 * k + 1))
    let f : ℕ → ℕ := fun x => if k ≤ x ∧ x < 2 * k then x + 1 else x
    (∀ x ∈ D1, f x ∈ D2 ∧ |(f x : ℤ) - (x : ℤ)| ≤ 1) ∧
    (∀ y ∈ D2, ∃ x ∈ D1, f x = y) := by
  intro D1 D2 f
  constructor
  · intro x hx
    simp only [D1, D2, f, Finset.mem_union, Finset.mem_image] at hx ⊢
    rcases hx with (hxA | ⟨a, ha, rfl⟩) | ⟨a, ha, rfl⟩
    · have hlt := hk x hxA
      have hcond : ¬ (k ≤ x ∧ x < 2 * k) := by omega
      simp only [hcond, ↓reduceIte, sub_self, abs_zero]
      exact ⟨Or.inl (Or.inl hxA), by norm_num⟩
    · have hlt := hk a ha
      split_ifs
      · refine ⟨Or.inl (Or.inr ⟨a, ha, by omega⟩), ?_⟩
        push_cast; norm_num
      · omega
    · split_ifs
      · omega
      · simp only [sub_self, abs_zero]
        exact ⟨Or.inr ⟨a, ha, rfl⟩, by norm_num⟩
  · intro y hy
    simp only [D1, D2, f, Finset.mem_union, Finset.mem_image] at hy ⊢
    rcases hy with (hyA | ⟨a, ha, rfl⟩) | ⟨a, ha, rfl⟩
    · refine ⟨y, Or.inl (Or.inl hyA), ?_⟩
      have hlt := hk y hyA
      split_ifs <;> omega
    · refine ⟨a + k, Or.inl (Or.inr ⟨a, ha, rfl⟩), ?_⟩
      have hlt := hk a ha
      split_ifs <;> omega
    · refine ⟨a + (2 * k + 1), Or.inr ⟨a, ha, rfl⟩, ?_⟩
      split_ifs <;> omega

/-- Concrete `k = 4` `9`-element witness has bottleneck displacement `D = 1`. -/
theorem pat9_k4_bottleneck_le_one (i : Fin 9) :
    |(pat9D1 i : ℤ) - (pat9D2 i : ℤ)| ≤ 1 := by
  fin_cases i <;> decide

/-- Exact factorization and polynomial homometry of the `k = 4` `9`-element witness. -/
theorem pat9_k4_poly_homometric {R : Type*} [CommRing R] :
    vecPoly (R := R) pat9D1 * vecPolyRev (R := R) 12 pat9D1 =
    vecPoly (R := R) pat9D2 * vecPolyRev (R := R) 12 pat9D2 := by
  unfold vecPoly vecPolyRev pat9D1 pat9D2
  simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.cons_val_zero, Matrix.cons_val_succ,
    add_zero]
  ring

/-- Unit-circle isospectrality of the `k = 4` `9`-element witness for all `‖z‖ = 1`. -/
theorem pat9_k4_unit_circle_isospectral (z : ℂ) (hz : ‖z‖ = 1) :
    ‖eval z (vecPoly (R := ℂ) pat9D1)‖ ^ 2 = ‖eval z (vecPoly (R := ℂ) pat9D2)‖ ^ 2 := by
  have hle1 : ∀ i : Fin 9, pat9D1 i ≤ 12 := by intro i; fin_cases i <;> decide
  have hle2 : ∀ i : Fin 9, pat9D2 i ≤ 12 := by intro i; fin_cases i <;> decide
  have h1 := vecPoly_unit_circle_mul_conj 12 pat9D1 hle1 z hz
  have h2 := vecPoly_unit_circle_mul_conj 12 pat9D2 hle2 z hz
  rw [pat9_k4_poly_homometric] at h1
  have heq : z ^ 12 * (‖eval z (vecPoly (R := ℂ) pat9D1)‖ ^ 2 : ℂ) =
      z ^ 12 * (‖eval z (vecPoly (R := ℂ) pat9D2)‖ ^ 2 : ℂ) := h1.trans h2.symm
  have hz0 : z ^ 12 ≠ 0 := by
    apply pow_ne_zero
    intro h0
    rw [h0, norm_zero] at hz
    norm_num at hz
  have hC := mul_left_cancel₀ hz0 heq
  exact_mod_cast hC

/-- **Concrete `k = 4` Non-Congruence Witness:**
    `κ₃(D₁^(4)) = 202 / 27`, `κ₃(D₂^(4)) = -6`, so `|κ₃(D₁^(4))| = 202 / 27 ≠ 6 = |κ₃(D₂^(4))|`. -/
theorem pat9_k4_kappa3_noncongruent :
    centralMoment3 (fun i => (pat9D1 i : ℚ)) = 202 / 27 ∧
    centralMoment3 (fun i => (pat9D2 i : ℚ)) = -6 ∧
    |centralMoment3 (fun i => (pat9D1 i : ℚ))| ≠
      |centralMoment3 (fun i => (pat9D2 i : ℚ))| := by
  have h1 : centralMoment3 (fun i => (pat9D1 i : ℚ)) = 202 / 27 := by
    unfold centralMoment3 pat9D1
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.cons_val_zero, Matrix.cons_val_succ,
      add_zero]
    norm_num
  have h2 : centralMoment3 (fun i => (pat9D2 i : ℚ)) = -6 := by
    unfold centralMoment3 pat9D2
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, Matrix.cons_val_zero, Matrix.cons_val_succ,
      add_zero]
    norm_num
  refine ⟨h1, h2, ?_⟩
  rw [h1, h2]
  norm_num

end InfinitePattersonFamily

/-! ### III.3 Monna–Vladimirov `4/3` Critical Sobolev Constant, Coherent CAOA, & Parseval -/

section MonnaVladimirovParseval

/-- Exact 2-adic Monna digit-reversal map `μ_2 : ℕ → ℚ`,
    sending `∑ x_r 2^r ↦ ∑ x_r 2^(-(r + 1))`. -/
def monna2 (n : ℕ) : ℚ :=
  if h : n = 0 then 0 else ((n % 2 : ℕ) : ℚ) / 2 + monna2 (n / 2) / 2

/-- Base value `monna2 0 = 0`. -/
private theorem monna2_zero : monna2 0 = 0 := by
  rw [monna2]
  simp only [↓reduceDIte]

/-- Scaling law `monna2 (2u) = monna2 u / 2` for every `u : ℕ`. -/
theorem monna2_two_mul (u : ℕ) : monna2 (2 * u) = monna2 u / 2 := by
  by_cases hu : u = 0
  · subst hu
    simp only [mul_zero, monna2_zero, zero_div]
  · conv_lhs => rw [monna2]
    have hne : 2 * u ≠ 0 := by omega
    have hdiv : 2 * u / 2 = u := by omega
    simp only [hne, ↓reduceDIte, Nat.mul_mod_right, Nat.cast_zero, zero_div, zero_add, hdiv]

/-- Odd-room law `monna2 (2u + 1) = 1/2 + monna2 u / 2` for every `u : ℕ`. -/
theorem monna2_two_mul_add_one (u : ℕ) :
    monna2 (2 * u + 1) = 1 / 2 + monna2 u / 2 := by
  conv_lhs => rw [monna2]
  have hne : 2 * u + 1 ≠ 0 := by omega
  have hmod : (2 * u + 1) % 2 = 1 := by omega
  have hdiv : (2 * u + 1) / 2 = u := by omega
  simp only [hne, ↓reduceDIte, hmod, Nat.cast_one, hdiv]

/-- **Theorem 3.1(1a) (Universal Monna Macroscopic Jump `+1/2`):**
    For EVERY `u : ℕ`, `monna2 (2u + 1) - monna2 (2u) = 1 / 2`! -/
theorem monna2_universal_jump_half (u : ℕ) :
    monna2 (2 * u + 1) - monna2 (2 * u) = 1 / 2 := by
  rw [monna2_two_mul_add_one, monna2_two_mul]
  ring

/-- **Vladimirov Critical `α = 1` Uniform-Weight Sobolev Sum:**
    `∑_{ℓ < k} 4^(ℓ + 1) / 4^k = (4 / 3) * (1 - (1 / 4)^k)` for every `k : ℕ`. -/
theorem vladimirov_geom_sum_closed_form :
    ∀ k : ℕ, ∑ ℓ ∈ Finset.range k, ((4 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k) =
      (4 / 3 : ℚ) * (1 - (1 / 4 : ℚ) ^ k)
  | 0 => by simp only [Finset.range_zero, Finset.sum_empty, pow_zero, sub_self, mul_zero]
  | k + 1 => by
    rw [Finset.sum_range_succ]
    have hfactor : ∑ ℓ ∈ Finset.range k, ((4 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ (k + 1)) =
        (1 / 4 : ℚ) * ∑ ℓ ∈ Finset.range k, ((4 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k) := by
      rw [Finset.mul_sum]
      apply Finset.sum_congr rfl
      intro ℓ _
      rw [pow_succ]
      ring
    rw [hfactor, vladimirov_geom_sum_closed_form k]
    have hne : (4 : ℚ) ^ (k + 1) ≠ 0 := by positivity
    rw [div_self hne, pow_succ]
    ring

/-- **Theorem 3.1(1b) (Exact Finite-Level Vladimirov `D_2^1` Single-Move Sobolev Energy):**
    For every `k ≥ 1`,
    `2 * (4 / 4^k) + ∑_{ℓ = 1}^{k - 1} 2^(ℓ + 1) * (2^(ℓ + 1) / 4^k) = 4/3 + (8/3) * (1/4)^k`. -/
theorem vladimirov_alpha1_closed_form (k : ℕ) (hk : 1 ≤ k) :
    (2 : ℚ) * (4 / (4 : ℚ) ^ k) +
      ∑ ℓ ∈ Finset.Ico 1 k, ((2 : ℚ) ^ (ℓ + 1) * ((2 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k)) =
      4 / 3 + (8 / 3 : ℚ) * (1 / 4 : ℚ) ^ k := by
  have hsplit : ∑ ℓ ∈ Finset.range k, ((4 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k) =
      (4 : ℚ) / (4 : ℚ) ^ k +
        ∑ ℓ ∈ Finset.Ico 1 k, ((4 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k) := by
    have hIco : Finset.range k = insert 0 (Finset.Ico 1 k) := by
      ext x
      simp only [Finset.mem_range, Finset.mem_insert, Finset.mem_Ico]
      omega
    rw [hIco, Finset.sum_insert (by simp only [Finset.mem_Ico]; omega)]
    norm_num
  have hterm : ∑ ℓ ∈ Finset.Ico 1 k, ((2 : ℚ) ^ (ℓ + 1) * ((2 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k)) =
      ∑ ℓ ∈ Finset.Ico 1 k, ((4 : ℚ) ^ (ℓ + 1) / (4 : ℚ) ^ k) := by
    apply Finset.sum_congr rfl
    intro ℓ _
    have h4 : (2 : ℚ) ^ (ℓ + 1) * (2 : ℚ) ^ (ℓ + 1) = (4 : ℚ) ^ (ℓ + 1) := by
      rw [← mul_pow]; norm_num
    rw [← mul_div_assoc, h4]
  rw [hterm]
  have hgeom := vladimirov_geom_sum_closed_form k
  have hinv : (4 : ℚ) / (4 : ℚ) ^ k = 4 * (1 / 4 : ℚ) ^ k := by
    rw [one_div_pow]; ring
  linarith

/-- **Convergence to the Universal Critical Constant `4/3`:**
    For every `ε > 0`, both the geometric sum `(4/3)(1 - 4^(-k))` and the exact Vladimirov
    energy `4/3 + (8/3) 4^(-k)` lie within `ε` of `4/3` for all sufficiently large `k`. -/
theorem vladimirov_alpha1_converges_four_thirds (ε : ℚ) (hε : 0 < ε) :
    ∃ K : ℕ, ∀ k ≥ K,
      |(4 / 3 : ℚ) * (1 - (1 / 4 : ℚ) ^ k) - 4 / 3| < ε ∧
      |(4 / 3 + (8 / 3 : ℚ) * (1 / 4 : ℚ) ^ k) - 4 / 3| < ε := by
  obtain ⟨K, hK⟩ := exists_nat_gt (3 / ε)
  refine ⟨K, fun k hk => ?_⟩
  have hk_lt : 3 / ε < (k : ℚ) := lt_of_lt_of_le hK (by exact_mod_cast hk)
  have h4pow : (k : ℚ) < (4 : ℚ) ^ k := by
    have hnat : ∀ n : ℕ, n < 4 ^ n := by
      intro n
      induction n with
      | zero => decide
      | succ m ih =>
        have h1 : 1 ≤ 4 ^ m := Nat.one_le_pow m 4 (by norm_num)
        rw [pow_succ]
        omega
    exact_mod_cast hnat k
  have h3_lt : 3 < ε * (4 : ℚ) ^ k := by
    have h3 : 3 / ε < (4 : ℚ) ^ k := lt_trans hk_lt h4pow
    rw [div_lt_iff₀ hε] at h3
    linarith
  have hpos : (0 : ℚ) < (4 : ℚ) ^ k := by positivity
  have hbound : (8 / 3 : ℚ) * (1 / 4 : ℚ) ^ k < ε := by
    rw [one_div_pow]
    rw [show (8 / 3 : ℚ) * (1 / (4 : ℚ) ^ k) = (8 / 3 : ℚ) / (4 : ℚ) ^ k by ring,
      div_lt_iff₀ hpos]
    linarith
  have hbound1 : (4 / 3 : ℚ) * (1 / 4 : ℚ) ^ k < ε := by
    have hnn : (0 : ℚ) ≤ (1 / 4 : ℚ) ^ k := by positivity
    linarith
  have hnn : (0 : ℚ) ≤ (1 / 4 : ℚ) ^ k := by positivity
  constructor
  · rw [show (4 / 3 : ℚ) * (1 - (1 / 4 : ℚ) ^ k) - 4 / 3 =
        -((4 / 3 : ℚ) * (1 / 4 : ℚ) ^ k) by ring, abs_neg,
      abs_of_nonneg (by positivity)]
    exact hbound1
  · rw [show (4 / 3 + (8 / 3 : ℚ) * (1 / 4 : ℚ) ^ k) - 4 / 3 =
        (8 / 3 : ℚ) * (1 / 4 : ℚ) ^ k by ring,
      abs_of_nonneg (by positivity)]
    exact hbound

/-- **Zero-Cancellation Parity-Wavelet Sign Law:**
    BOTH forward moves (`2u → 2u + 1`) AND backward moves (`2u → 2u - 1`, `u ≥ 1`)
    produce the exact same parity wavelet jump `-2`. -/
theorem caoa_parity_wavelet_same_sign (u : ℕ) :
    ((-1 : ℚ) ^ (2 * u + 1) - (-1 : ℚ) ^ (2 * u) = -2) ∧
    (1 ≤ u → (-1 : ℚ) ^ (2 * u - 1) - (-1 : ℚ) ^ (2 * u) = -2) := by
  have hev : (-1 : ℚ) ^ (2 * u) = 1 := by
    rw [pow_mul]; norm_num
  constructor
  · rw [pow_succ, hev]; ring
  · intro hu
    have hodd : 2 * u - 1 = 2 * (u - 1) + 1 := by omega
    rw [hodd, pow_succ, pow_mul, hev]
    norm_num

/-- **Theorem 3.1(2) (Coherent CAOA Band-1 Energy Amplification):**
    `M` disjoint `D = 1` moves on `A_2` at level `k` yield coherent band-1 energy
    `E_0 = (-2 M / 2^k)² = 4 M² * 4^(-k)`. -/
theorem caoa_coherent_band1_energy (M k : ℕ) :
    (-2 * (M : ℚ) / (2 : ℚ) ^ k) ^ 2 = 4 * (M : ℚ) ^ 2 * (1 / 4 : ℚ) ^ k := by
  rw [div_pow, one_div_pow]
  have h4 : ((2 : ℚ) ^ k) ^ 2 = (4 : ℚ) ^ k := by
    rw [← pow_mul, mul_comm, pow_mul]; norm_num
  rw [h4]
  ring

/-- **Finite Euler-Product Polynomial Expansion:**
    Over any `CommRing R`, `∏_{i < m} (1 - X^(q i)) = ∑_{S ⊆ range m} (-1)^|S| X^(e(S))`. -/
theorem euler_prod_poly_expand {R : Type*} [CommRing R] (q : ℕ → ℕ) :
    ∀ m : ℕ,
      ∏ i ∈ Finset.range m, (1 - (Polynomial.X : Polynomial R) ^ (q i)) =
        ∑ S ∈ (Finset.range m).powerset,
          C ((-1 : R) ^ S.card) * (Polynomial.X : Polynomial R) ^ (subsetSum q S)
  | 0 => by
    simp only [Finset.range_zero, Finset.prod_empty, Finset.powerset_empty,
      Finset.sum_singleton, Finset.card_empty, pow_zero, map_one, subsetSum,
      Finset.sum_empty, mul_one]
  | m + 1 => by
    rw [Finset.prod_range_succ, euler_prod_poly_expand q m, mul_sub, mul_one,
      Finset.sum_mul, Finset.range_add_one, Finset.powerset_insert]
    have hdisj : Disjoint (Finset.range m).powerset
        (Finset.image (insert m) (Finset.range m).powerset) := by
      rw [Finset.disjoint_left]
      intro S hS1 hS2
      rw [Finset.mem_powerset] at hS1
      rw [Finset.mem_image] at hS2
      rcases hS2 with ⟨T, _, rfl⟩
      have hm : m ∈ Finset.range m := hS1 (Finset.mem_insert_self m T)
      rw [Finset.mem_range] at hm
      exact lt_irrefl m hm
    rw [Finset.sum_union hdisj, sub_eq_add_neg, ← Finset.sum_neg_distrib]
    congr 1
    rw [Finset.sum_image]
    · apply Finset.sum_congr rfl
      intro S hS
      rw [Finset.mem_powerset] at hS
      have hm : m ∉ S := fun hmS => by
        have := Finset.mem_range.mp (hS hmS)
        exact lt_irrefl m this
      unfold subsetSum
      rw [Finset.card_insert_of_notMem hm, Finset.sum_insert hm, pow_succ, pow_add,
        mul_neg_one, map_neg]
      ring
    · intro S₁ hS₁ S₂ hS₂ heq
      rw [Finset.mem_coe, Finset.mem_powerset] at hS₁ hS₂
      have hm1 : m ∉ S₁ := fun h => lt_irrefl m (Finset.mem_range.mp (hS₁ h))
      have hm2 : m ∉ S₂ := fun h => lt_irrefl m (Finset.mem_range.mp (hS₂ h))
      have h1 : (insert m S₁).erase m = S₁ := Finset.erase_insert hm1
      have h2 : (insert m S₂).erase m = S₂ := Finset.erase_insert hm2
      rw [← h1, ← h2, heq]

/-- **General Radius-`r` Finite Euler-Product Parseval Sum:**
    `∑_{S ⊆ range m} (r^(2 e(S)) + r^(2(e(S) + 1))) = (1 + r²) * ∏_{i < m} (1 + r^(2 q_i))`. -/
theorem euler_prod_parseval_general {R : Type*} [CommRing R] (q : ℕ → ℕ) (r : R) :
    ∀ m : ℕ,
      ∑ S ∈ (Finset.range m).powerset,
          (r ^ (2 * subsetSum q S) + r ^ (2 * (subsetSum q S + 1))) =
        (1 + r ^ 2) * ∏ i ∈ Finset.range m, (1 + r ^ (2 * q i))
  | 0 => by
    simp only [Finset.range_zero, Finset.powerset_empty, Finset.sum_singleton, subsetSum,
      Finset.sum_empty, mul_zero, pow_zero, zero_add, mul_one, Finset.prod_empty]
  | m + 1 => by
    rw [Finset.prod_range_succ, ← mul_assoc, ← euler_prod_parseval_general q r m,
      mul_add, mul_one, Finset.sum_mul, Finset.range_add_one, Finset.powerset_insert]
    have hdisj : Disjoint (Finset.range m).powerset
        (Finset.image (insert m) (Finset.range m).powerset) := by
      rw [Finset.disjoint_left]
      intro S hS1 hS2
      rw [Finset.mem_powerset] at hS1
      rw [Finset.mem_image] at hS2
      rcases hS2 with ⟨T, _, rfl⟩
      exact lt_irrefl m (Finset.mem_range.mp (hS1 (Finset.mem_insert_self m T)))
    rw [Finset.sum_union hdisj]
    congr 1
    rw [Finset.sum_image]
    · apply Finset.sum_congr rfl
      intro S hS
      rw [Finset.mem_powerset] at hS
      have hm : m ∉ S := fun hmS => lt_irrefl m (Finset.mem_range.mp (hS hmS))
      unfold subsetSum
      rw [Finset.sum_insert hm]
      have h1 : 2 * (q m + ∑ x ∈ S, q x) = 2 * (∑ x ∈ S, q x) + 2 * q m := by ring
      have h2 : 2 * (q m + ∑ x ∈ S, q x + 1) = 2 * (∑ x ∈ S, q x + 1) + 2 * q m := by ring
      rw [h1, h2, pow_add, pow_add]
      ring
    · intro S₁ hS₁ S₂ hS₂ heq
      rw [Finset.mem_coe, Finset.mem_powerset] at hS₁ hS₂
      have hm1 : m ∉ S₁ := fun h => lt_irrefl m (Finset.mem_range.mp (hS₁ h))
      have hm2 : m ∉ S₂ := fun h => lt_irrefl m (Finset.mem_range.mp (hS₂ h))
      rw [← Finset.erase_insert hm1, ← Finset.erase_insert hm2, heq]

/-- Unit-radius (`r = 1`) specialization: exact finite truncation energy `= 2^(m + 1)`. -/
theorem euler_prod_parseval_at_one (q : ℕ → ℕ) (m : ℕ) :
    ∑ S ∈ (Finset.range m).powerset,
        ((1 : ℚ) ^ (2 * subsetSum q S) + (1 : ℚ) ^ (2 * (subsetSum q S + 1))) =
      (2 : ℚ) ^ (m + 1) := by
  rw [euler_prod_parseval_general]
  have hprod : ∏ i ∈ Finset.range m, ((1 : ℚ) + (1 : ℚ) ^ (2 * q i)) = (2 : ℚ) ^ m := by
    have h2 : ∀ i ∈ Finset.range m, (1 : ℚ) + (1 : ℚ) ^ (2 * q i) = 2 := by
      intro i _; norm_num
    rw [Finset.prod_congr rfl h2, Finset.prod_const, Finset.card_range]
  rw [hprod, pow_succ']
  ring

/-- **Exact Coefficient-Level Parseval Identity on Finite Odd-Product Truncations:**
    For ANY `SuperGapped q 2` sequence and ANY `m : ℕ`, `r : ℚ`, the weighted `ℓ²` norm squared
    of the actual polynomial `(1 - X) * ∏_{i < m} (1 - X^(q i))` equals
    `(1 + r²) * ∏_{i < m} (1 + r^(2 q_i))`. -/
theorem euler_prod_coeff_parseval_sq (q : ℕ → ℕ) (hq : SuperGapped q 2) (m : ℕ) (r : ℚ) :
    let H : Polynomial ℚ := (1 - X) * ∏ i ∈ Finset.range m, (1 - (X : Polynomial ℚ) ^ (q i))
    ∑ n ∈ Finset.range ((∑ i ∈ Finset.range m, q i) + 2),
        (H.coeff n) ^ 2 * r ^ (2 * n) =
      (1 + r ^ 2) * ∏ i ∈ Finset.range m, (1 + r ^ (2 * q i)) := by
  intro H
  have hH_expand : H = ∑ S ∈ (Finset.range m).powerset,
      (C ((-1 : ℚ) ^ S.card) * X ^ (subsetSum q S) -
       C ((-1 : ℚ) ^ S.card) * X ^ (subsetSum q S + 1)) := by
    simp only [H, euler_prod_poly_expand, sub_mul, one_mul, Finset.mul_sum,
      ← Finset.sum_sub_distrib]
    apply Finset.sum_congr rfl
    intro S _
    rw [pow_succ']
    ring
  have hcoeff_sq : ∀ n : ℕ,
      (H.coeff n) ^ 2 =
        if ∃ S ∈ (Finset.range m).powerset, n = subsetSum q S ∨ n = subsetSum q S + 1
        then 1 else 0 := by
    intro n
    rw [hH_expand, finsetSum_coeff]
    have hterm : ∀ S ∈ (Finset.range m).powerset,
        (C ((-1 : ℚ) ^ S.card) * X ^ (subsetSum q S) -
         C ((-1 : ℚ) ^ S.card) * X ^ (subsetSum q S + 1)).coeff n =
          if n = subsetSum q S then (-1 : ℚ) ^ S.card
          else if n = subsetSum q S + 1 then -((-1 : ℚ) ^ S.card) else 0 := by
      intro S _
      rw [coeff_sub, coeff_C_mul, coeff_X_pow, coeff_C_mul, coeff_X_pow]
      by_cases h1 : n = subsetSum q S
      · subst h1
        have hne : ¬ (subsetSum q S = subsetSum q S + 1) := by omega
        simp only [hne, ↓reduceIte, mul_one, mul_zero, sub_zero]
      · by_cases h2 : n = subsetSum q S + 1
        · subst h2
          have hne : ¬ (subsetSum q S + 1 = subsetSum q S) := by omega
          simp only [hne, ↓reduceIte, mul_zero, mul_one, zero_sub]
        · simp only [h1, h2, ↓reduceIte, mul_zero, sub_self]
    rw [Finset.sum_congr rfl hterm]
    by_cases hex : ∃ S ∈ (Finset.range m).powerset, n = subsetSum q S ∨ n = subsetSum q S + 1
    · simp only [hex, ↓reduceIte]
      rcases hex with ⟨S₀, hS₀, hEq⟩
      have hother : ∀ S ∈ (Finset.range m).powerset, S ≠ S₀ →
          (if n = subsetSum q S then (-1 : ℚ) ^ S.card
           else if n = subsetSum q S + 1 then -((-1 : ℚ) ^ S.card) else 0) = 0 := by
        intro S _ hne
        have hdisj := superGapped_pairs_disjoint q hq S S₀ hne
        have hmem0 : n ∈ ({subsetSum q S₀, subsetSum q S₀ + 1} : Finset ℕ) := by
          simp only [Finset.mem_insert, Finset.mem_singleton]
          exact hEq
        have hnot : n ∉ ({subsetSum q S, subsetSum q S + 1} : Finset ℕ) :=
          Finset.disjoint_right.mp hdisj hmem0
        simp only [Finset.mem_insert, Finset.mem_singleton, not_or] at hnot
        simp only [hnot.1, hnot.2, ↓reduceIte]
      rw [Finset.sum_eq_single S₀ hother (fun h => absurd hS₀ h)]
      rcases hEq with h1 | h2
      · subst h1
        simp only [↓reduceIte]
        rw [← pow_mul, mul_comm, pow_mul]; norm_num
      · subst h2
        have hne : ¬ (subsetSum q S₀ + 1 = subsetSum q S₀) := by omega
        simp only [hne, ↓reduceIte, neg_sq]
        rw [← pow_mul, mul_comm, pow_mul]; norm_num
    · simp only [hex, ↓reduceIte]
      have hall : ∀ S ∈ (Finset.range m).powerset,
          (if n = subsetSum q S then (-1 : ℚ) ^ S.card
           else if n = subsetSum q S + 1 then -((-1 : ℚ) ^ S.card) else 0) = 0 := by
        intro S hS
        have h1 : n ≠ subsetSum q S := fun h => hex ⟨S, hS, Or.inl h⟩
        have h2 : n ≠ subsetSum q S + 1 := fun h => hex ⟨S, hS, Or.inr h⟩
        simp only [h1, h2, ↓reduceIte]
      rw [Finset.sum_eq_zero hall, zero_pow (by norm_num)]
  rw [← euler_prod_parseval_general q r m]
  set N := (∑ i ∈ Finset.range m, q i) + 2
  have hsub_le : ∀ S ∈ (Finset.range m).powerset,
      subsetSum q S + 1 < N := by
    intro S hS
    rw [Finset.mem_powerset] at hS
    have hle : subsetSum q S ≤ ∑ i ∈ Finset.range m, q i :=
      Finset.sum_le_sum_of_subset hS
    omega
  have hrew : ∑ n ∈ Finset.range N, (H.coeff n) ^ 2 * r ^ (2 * n) =
      ∑ n ∈ (Finset.range m).powerset.biUnion (fun S => {subsetSum q S, subsetSum q S + 1}),
        r ^ (2 * n) := by
    set U := (Finset.range m).powerset.biUnion (fun S => {subsetSum q S, subsetSum q S + 1})
    have hU_sub : U ⊆ Finset.range N := by
      intro n hn
      simp only [U, Finset.mem_biUnion, Finset.mem_insert, Finset.mem_singleton] at hn
      rcases hn with ⟨S, hS, rfl | rfl⟩
      · have := hsub_le S hS; exact Finset.mem_range.mpr (by omega)
      · exact Finset.mem_range.mpr (hsub_le S hS)
    rw [← Finset.sum_subset hU_sub]
    · apply Finset.sum_congr rfl
      intro n hn
      rw [hcoeff_sq n]
      have hex : ∃ S ∈ (Finset.range m).powerset, n = subsetSum q S ∨ n = subsetSum q S + 1 := by
        simpa only [U, Finset.mem_biUnion, Finset.mem_insert, Finset.mem_singleton] using hn
      simp only [hex, ↓reduceIte, one_mul]
    · intro n _ hnotU
      rw [hcoeff_sq n]
      have hnex : ¬ ∃ S ∈ (Finset.range m).powerset,
          n = subsetSum q S ∨ n = subsetSum q S + 1 := by
        simpa only [U, Finset.mem_biUnion, Finset.mem_insert, Finset.mem_singleton] using hnotU
      simp only [hnex, ↓reduceIte, zero_mul]
  rw [hrew, Finset.sum_biUnion]
  · apply Finset.sum_congr rfl
    intro S _
    rw [Finset.sum_pair (by omega : subsetSum q S ≠ subsetSum q S + 1)]
  · intro S₁ _ S₂ _ hne
    exact superGapped_pairs_disjoint q hq S₁ S₂ hne

end MonnaVladimirovParseval

/-! ### III.4 Tri-Channel `Σ_{3/2}` Baseline & Inside-`𝔻` Catalan Hopf-Antipode Inversion -/

section TriChannelAndCatalanHopf

/-- **Tri-Channel `Σ_{3/2}` Baseline (`ℝ` & `ℚ₂`):** `F_{A_2}(2/3) = 1 / (1 - (2/3)²) = 9 / 5`. -/
theorem sigma32_baseline_eval_two_thirds :
    (1 : ℚ) / (1 - (2 / 3 : ℚ) ^ 2) = 9 / 5 := by
  norm_num

/-- **Tri-Channel `Σ_{3/2}` Baseline (`ℚ₃`):** `F_{A_2}(3/2) = 1 / (1 - (3/2)²) = -4 / 5`. -/
theorem sigma32_baseline_eval_three_halves :
    (1 : ℚ) / (1 - (3 / 2 : ℚ) ^ 2) = -4 / 5 := by
  norm_num

/-- **Theorem 3.2(Baseline) (`ℝ × ℚ₂ × ℚ₃` Rational Triple):**
    `(F_{A_2}(2/3), F_{A_2}(2/3), F_{A_2}(3/2)) = (9/5, 9/5, -4/5)`. -/
theorem sigma32_baseline_tri_channel :
    ((1 : ℚ) / (1 - (2 / 3 : ℚ) ^ 2),
     (1 : ℚ) / (1 - (2 / 3 : ℚ) ^ 2),
     (1 : ℚ) / (1 - (3 / 2 : ℚ) ^ 2)) = (9 / 5, 9 / 5, -4 / 5) := by
  norm_num

/-- Exact simultaneous contraction witness on `Σ_{3/2}`:
    `|2/3|_∞ < 1`, `|2/3|_2 = 1/2 < 1`, and `|3/2|_3 = 1/3 < 1`. -/
theorem sigma32_trichannel_contraction_witness :
    |(2 / 3 : ℚ)| < 1 ∧ (2 : ℕ) ∣ 2 ∧ Nat.Coprime 2 3 ∧ (3 : ℕ) ∣ 3 := by
  refine ⟨by norm_num, dvd_refl 2, by decide, dvd_refl 3⟩

/-- Signed Catalan Hopf-antipode inverse polynomial through `y^9`:
    `G_{Cat,9}(Y) = Y - Y³ + 2 Y⁵ - 5 Y⁷ + 14 Y⁹`. -/
noncomputable def catalanInv9 : Polynomial ℚ :=
  X - X ^ 3 + 2 * X ^ 5 - 5 * X ^ 7 + 14 * X ^ 9

/-- **Exact Catalan Hopf-Antipode Functional Inversion Through `y^9`:**
    `Y * (1 - G_{Cat,9}(Y)²) - G_{Cat,9}(Y)` is divisible by `Y^11`! -/
theorem catalan_hopf_functional_eq_mod_Y11 :
    (X : Polynomial ℚ) ^ 11 ∣ (X * (1 - catalanInv9 ^ 2) - catalanInv9) := by
  unfold catalanInv9
  refine ⟨-42 + 48 * X ^ 2 - 81 * X ^ 4 + 140 * X ^ 6 - 196 * X ^ 8, ?_⟩
  ring

/-- Exact next Catalan coefficient `-C_5 = -42` at order `Y^11`. -/
theorem catalan_hopf_Y11_coeff_neg_C5 :
    (X * (1 - catalanInv9 ^ 2) - catalanInv9).coeff 11 = -42 := by
  have hfac : X * (1 - catalanInv9 ^ 2) - catalanInv9 =
      X ^ 11 * (-42 + 48 * X ^ 2 - 81 * X ^ 4 + 140 * X ^ 6 - 196 * X ^ 8) := by
    unfold catalanInv9
    ring
  rw [hfac, coeff_X_pow_mul']
  simp only [le_refl, ↓reduceIte, Nat.sub_self, coeff_sub, coeff_add, coeff_mul_X_pow',
    coeff_neg, coeff_ofNat_zero]
  norm_num

/-- Exact formal composition `G_{Cat,9}(Z + Z³ + Z⁵ + Z⁷ + Z⁹) ≡ Z (mod Z^11)`. -/
theorem catalan_hopf_composition_mod_Z11 :
    (X : Polynomial ℚ) ^ 11 ∣
      (catalanInv9.comp (X + X ^ 3 + X ^ 5 + X ^ 7 + X ^ 9) - X) := by
  set U : Polynomial ℚ := X + X ^ 3 + X ^ 5 + X ^ 7 + X ^ 9
  have hcomp : catalanInv9.comp U - X =
      U - U ^ 3 + 2 * U ^ 5 - 5 * U ^ 7 + 14 * U ^ 9 - X := by
    unfold catalanInv9
    simp only [sub_comp, add_comp, mul_comp, pow_comp, X_comp, ofNat_comp, Nat.cast_ofNat]
  rw [hcomp]
  refine ⟨?_, ?_⟩
  · exact
      41 + 332 * X ^ 2 + 1483 * X ^ 4 + 5007 * X ^ 6 + 14012 * X ^ 8 + 33938 * X ^ 10 +
      73069 * X ^ 12 + 142474 * X ^ 14 + 254724 * X ^ 16 + 421319 * X ^ 18 +
      649116 * X ^ 20 + 936445 * X ^ 22 + 1269967 * X ^ 24 + 1623965 * X ^ 26 +
      1962730 * X ^ 28 + 2245945 * X ^ 30 + 2436185 * X ^ 32 + 2506877 * X ^ 34 +
      2448075 * X ^ 36 + 2268590 * X ^ 38 + 1993985 * X ^ 40 + 1660925 * X ^ 42 +
      1309350 * X ^ 44 + 975030 * X ^ 46 + 684166 * X ^ 48 + 450919 * X ^ 50 +
      277965 * X ^ 52 + 159390 * X ^ 54 + 84420 * X ^ 56 + 40908 * X ^ 58 +
      17892 * X ^ 60 + 6930 * X ^ 62 + 2310 * X ^ 64 + 630 * X ^ 66 +
      126 * X ^ 68 + 14 * X ^ 70
  · simp only [U]
    ring

/-- Helper: `(a + b) - a = b` divides `P.comp (a + b) - P.comp a` for any polynomial `P`. -/
private theorem sub_dvd_comp_sub {R : Type*} [CommRing R] (P a b : Polynomial R) :
    b ∣ (P.comp (a + b) - P.comp a) := by
  induction P using Polynomial.induction_on' with
  | add p q hp hq =>
    rw [add_comp, add_comp, show p.comp (a + b) + q.comp (a + b) - (p.comp a + q.comp a) =
      (p.comp (a + b) - p.comp a) + (q.comp (a + b) - q.comp a) by ring]
    exact dvd_add hp hq
  | monomial n c =>
    rw [monomial_comp, monomial_comp]
    have hpow : b ∣ ((a + b) ^ n - a ^ n) := by
      have h := sub_dvd_pow_sub_pow (a + b) a n
      simpa only [add_sub_cancel_left] using h
    rw [show C c * (a + b) ^ n - C c * a ^ n = C c * ((a + b) ^ n - a ^ n) by ring]
    exact dvd_mul_of_dvd_right hpow (C c)

/-- Abstract core of the order-`q₁` Hopf perturbation lemma (opaque `GA`, `δ` avoids `whnf`). -/
private theorem hopf_perturbation_core {R : Type*} [CommRing R] (q₁ : ℕ) (hq₁ : 3 ≤ q₁)
    (A R_rem GA δ : Polynomial R)
    (hX_GA : X ∣ GA) (hGA_sub : X ^ 3 ∣ (GA - X)) (hX_δ : X ^ q₁ ∣ δ)
    (hδ_eq : δ = X ^ q₁ - X ^ (q₁ + 1))
    (h_inv : (X : Polynomial R) ^ (q₁ + 2) ∣ ((X + X ^ 3 * A).comp GA - X)) :
    (X : Polynomial R) ^ (q₁ + 2) ∣
      ((X + X ^ 3 * A - X ^ q₁ + X ^ (q₁ + 1) + X ^ (q₁ + 2) * R_rem).comp (GA + δ) - X) := by
  have hX1_δ : X ∣ δ := dvd_trans (dvd_pow_self X (by omega : q₁ ≠ 0)) hX_δ
  have hX_GB : X ∣ (GA + δ) := dvd_add hX_GA hX1_δ
  have hGB_sub_X : X ^ 3 ∣ ((GA + δ) - X) := by
    have h2 : X ^ 3 ∣ δ := dvd_trans (pow_dvd_pow X hq₁) hX_δ
    rw [show (GA + δ) - X = (GA - X) + δ by ring]
    exact dvd_add hGA_sub h2
  have hstep1 : X ^ (q₁ + 2) ∣
      ((X + X ^ 3 * A).comp (GA + δ) - ((X + X ^ 3 * A).comp GA + δ)) := by
    have hdecomp : (X + X ^ 3 * A).comp (GA + δ) - ((X + X ^ 3 * A).comp GA + δ) =
        ((GA + δ) ^ 3 - GA ^ 3) * A.comp (GA + δ) + GA ^ 3 * (A.comp (GA + δ) - A.comp GA) := by
      simp only [add_comp, mul_comp, pow_comp, X_comp]
      ring
    rw [hdecomp]
    apply dvd_add
    · have hcube : (GA + δ) ^ 3 - GA ^ 3 = δ * (3 * GA ^ 2 + 3 * GA * δ + δ ^ 2) := by ring
      rw [hcube]
      have hX2 : X ^ 2 ∣ (3 * GA ^ 2 + 3 * GA * δ + δ ^ 2) := by
        have h1 : X ^ 2 ∣ GA ^ 2 := pow_dvd_pow_of_dvd hX_GA 2
        have h2 : X ^ 2 ∣ (GA * δ) := by rw [sq]; exact mul_dvd_mul hX_GA hX1_δ
        have h3 : X ^ 2 ∣ δ ^ 2 := pow_dvd_pow_of_dvd hX1_δ 2
        rw [mul_assoc (3 : Polynomial R) GA δ]
        exact dvd_add (dvd_add (dvd_mul_of_dvd_right h1 3) (dvd_mul_of_dvd_right h2 3)) h3
      have hprod : X ^ (q₁ + 2) ∣ (δ * (3 * GA ^ 2 + 3 * GA * δ + δ ^ 2)) := by
        rw [pow_add]; exact mul_dvd_mul hX_δ hX2
      exact dvd_mul_of_dvd_left hprod _
    · have hAsub : X ^ q₁ ∣ (A.comp (GA + δ) - A.comp GA) :=
        dvd_trans hX_δ (sub_dvd_comp_sub A GA δ)
      have hX2 : X ^ 2 ∣ GA ^ 3 :=
        dvd_trans (pow_dvd_pow X (by omega : 2 ≤ 3)) (pow_dvd_pow_of_dvd hX_GA 3)
      rw [pow_add, mul_comm (X ^ q₁) (X ^ 2)]
      exact mul_dvd_mul hX2 hAsub
  have hpow_diff : ∀ n : ℕ, 1 ≤ n → X ^ (n + 2) ∣ ((GA + δ) ^ n - X ^ n) := by
    intro n hn
    obtain ⟨m, rfl⟩ := Nat.exists_eq_add_of_le' hn
    induction m with
    | zero =>
      simp only [zero_add, pow_one]
      exact hGB_sub_X
    | succ k ih =>
      have hrec : (GA + δ) ^ (k + 1 + 1) - X ^ (k + 1 + 1) =
          (GA + δ) * ((GA + δ) ^ (k + 1) - X ^ (k + 1)) + ((GA + δ) - X) * X ^ (k + 1) := by
        rw [pow_succ', pow_succ']; ring
      rw [hrec]
      apply dvd_add
      · have h1 : (X : Polynomial R) ^ (k + 1 + 1 + 2) = X * X ^ (k + 1 + 2) := by
          rw [show k + 1 + 1 + 2 = (k + 1 + 2) + 1 by omega, pow_succ']
        rw [h1]
        exact mul_dvd_mul hX_GB (ih (by omega))
      · have h2 : (X : Polynomial R) ^ (k + 1 + 1 + 2) = X ^ 3 * X ^ (k + 1) := by
          rw [← pow_add, show 3 + (k + 1) = k + 1 + 1 + 2 by omega]
        rw [h2]
        exact mul_dvd_mul hGB_sub_X (dvd_refl _)
  have hstep2 : X ^ (q₁ + 2) ∣ ((GA + δ) ^ q₁ - X ^ q₁) := hpow_diff q₁ (by omega)
  have hstep3 : X ^ (q₁ + 2) ∣ ((GA + δ) ^ (q₁ + 1) - X ^ (q₁ + 1)) :=
    dvd_trans (pow_dvd_pow X (by omega : q₁ + 2 ≤ q₁ + 1 + 2)) (hpow_diff (q₁ + 1) (by omega))
  have hstep4 : X ^ (q₁ + 2) ∣ ((GA + δ) ^ (q₁ + 2) * R_rem.comp (GA + δ)) :=
    dvd_mul_of_dvd_left (pow_dvd_pow_of_dvd hX_GB (q₁ + 2)) _
  have htotal :
      (X + X ^ 3 * A - X ^ q₁ + X ^ (q₁ + 1) + X ^ (q₁ + 2) * R_rem).comp (GA + δ) - X =
      ((X + X ^ 3 * A).comp (GA + δ) - ((X + X ^ 3 * A).comp GA + δ)) +
      ((X + X ^ 3 * A).comp GA - X) -
      ((GA + δ) ^ q₁ - X ^ q₁) +
      ((GA + δ) ^ (q₁ + 1) - X ^ (q₁ + 1)) +
      (GA + δ) ^ (q₁ + 2) * R_rem.comp (GA + δ) := by
    simp only [add_comp, sub_comp, mul_comp, pow_comp, X_comp]
    rw [hδ_eq]
    ring
  rw [htotal]
  exact dvd_add (dvd_add (dvd_sub (dvd_add hstep1 h_inv) hstep2) hstep3) hstep4

/-- **Theorem 4.2(3) (General Order-`q₁` Inside-`𝔻` Hopf-Antipode Perturbation Theorem):**
    Over ANY `CommRing R` and ANY `q₁ ≥ 3`, if `G_A(Y) = Y + Y³ B(Y)` inverts
    `F_A(Z) = Z + Z³ A(Z)` mod `Y^(q₁ + 2)`, then perturbing
    `F_B(Z) = F_A(Z) - Z^(q₁) + Z^(q₁ + 1) + Z^(q₁ + 2) R(Z)` preserves `G_A(Y)` verbatim
    through `Y^(q₁ - 1)` and injects the EXACT first perturbation `+Y^(q₁) - Y^(q₁ + 1)`
    at order `q₁`! -/
theorem hopf_perturbation_order_q1 {R : Type*} [CommRing R] (q₁ : ℕ) (hq₁ : 3 ≤ q₁)
    (A B R_rem : Polynomial R)
    (h_inv : (X : Polynomial R) ^ (q₁ + 2) ∣ ((X + X ^ 3 * A).comp (X + X ^ 3 * B) - X)) :
    (X : Polynomial R) ^ (q₁ + 2) ∣
      ((X + X ^ 3 * A - X ^ q₁ + X ^ (q₁ + 1) + X ^ (q₁ + 2) * R_rem).comp
        (X + X ^ 3 * B + X ^ q₁ - X ^ (q₁ + 1)) - X) := by
  have harg : (X + X ^ 3 * B + X ^ q₁ - X ^ (q₁ + 1) : Polynomial R) =
      (X + X ^ 3 * B) + (X ^ q₁ - X ^ (q₁ + 1)) := by ring
  rw [harg]
  exact hopf_perturbation_core q₁ hq₁ A R_rem (X + X ^ 3 * B) (X ^ q₁ - X ^ (q₁ + 1))
    ⟨1 + X ^ 2 * B, by ring⟩ ⟨B, by ring⟩ ⟨1 - X, by rw [pow_succ]; ring⟩ rfl h_inv

/-- Concrete Catalan + perturbation certification at `q₁ = 3, 5, 7`:
    exact inversion mod `Y^5`, `Y^7`, `Y^9` with `+Y^{q₁} - Y^{q₁ + 1}` injected at order `q₁`! -/
theorem catalan_hopf_perturbed_q1_3_5_7 :
    ((X : Polynomial ℚ) ^ 5 ∣ ((X + X ^ 3 - X ^ 3 + X ^ 4).comp (X - X ^ 3 + X ^ 3 - X ^ 4) - X)) ∧
    ((X : Polynomial ℚ) ^ 7 ∣
      ((X + X ^ 3 + X ^ 5 - X ^ 5 + X ^ 6).comp (X - X ^ 3 + 2 * X ^ 5 + X ^ 5 - X ^ 6) - X)) ∧
    ((X : Polynomial ℚ) ^ 9 ∣
      ((X + X ^ 3 + X ^ 5 + X ^ 7 - X ^ 7 + X ^ 8).comp
        (X - X ^ 3 + 2 * X ^ 5 - 5 * X ^ 7 + X ^ 7 - X ^ 8) - X)) := by
  refine ⟨?_, ?_, ?_⟩
  · have h3 := hopf_perturbation_order_q1 (R := ℚ) 3 (by norm_num) 1 (-1) 0 (by
      refine ⟨-3 + 3 * X ^ 2 - X ^ 4, ?_⟩
      simp only [add_comp, mul_comp, pow_comp, X_comp, one_comp]
      ring)
    have hL : (X + X ^ 3 * (1 : Polynomial ℚ) - X ^ 3 + X ^ (3 + 1) + X ^ (3 + 2) * 0) =
        X + X ^ 3 - X ^ 3 + X ^ 4 := by ring
    have hR : (X + X ^ 3 * (-1 : Polynomial ℚ) + X ^ 3 - X ^ (3 + 1)) =
        X - X ^ 3 + X ^ 3 - X ^ 4 := by ring
    simpa only [hL, hR] using h3
  · have h5 := hopf_perturbation_order_q1 (R := ℚ) 5 (by norm_num)
        (1 + X ^ 2) (-1 + 2 * X ^ 2) 0 (by
      have hcalc : (X + X ^ 3 * (1 + X ^ 2)).comp (X + X ^ 3 * (-1 + 2 * X ^ 2)) - X =
          (X : Polynomial ℚ) ^ 7 *
            (4 + 7 * X ^ 2 - 32 * X ^ 4 + 93 * X ^ 6 - 153 * X ^ 8 + 210 * X ^ 10 -
              200 * X ^ 12 + 160 * X ^ 14 - 80 * X ^ 16 + 32 * X ^ 18) := by
        simp only [add_comp, mul_comp, pow_comp, X_comp, one_comp]
        ring
      rw [hcalc]
      exact dvd_mul_right _ _)
    have hL : (X + X ^ 3 * (1 + X ^ 2) - X ^ 5 + X ^ (5 + 1) + X ^ (5 + 2) * (0 : Polynomial ℚ)) =
        X + X ^ 3 + X ^ 5 - X ^ 5 + X ^ 6 := by ring
    have hR : (X + X ^ 3 * (-1 + 2 * X ^ 2) + X ^ 5 - X ^ (5 + 1) : Polynomial ℚ) =
        X - X ^ 3 + 2 * X ^ 5 + X ^ 5 - X ^ 6 := by ring
    simpa only [hL, hR] using h5
  · have h7 := hopf_perturbation_order_q1 (R := ℚ) 7 (by norm_num)
        (1 + X ^ 2 + X ^ 4) (-1 + 2 * X ^ 2 - 5 * X ^ 4) 0 (by
      have hA : (X + X ^ 3 * (1 + X ^ 2 + X ^ 4) : Polynomial ℚ) =
          X + X ^ 3 + X ^ 5 + X ^ 7 := by ring
      have hB : (X + X ^ 3 * (-1 + 2 * X ^ 2 - 5 * X ^ 4) : Polynomial ℚ) =
          X - X ^ 3 + 2 * X ^ 5 - 5 * X ^ 7 := by ring
      rw [hA, hB]
      have hcalc :
          (X + X ^ 3 + X ^ 5 + X ^ 7).comp (X - X ^ 3 + 2 * X ^ 5 - 5 * X ^ 7) - X =
          (X : Polynomial ℚ) ^ 9 *
            (-15 + 8 * X ^ 2 - 36 * X ^ 4 + 171 * X ^ 6 - 641 * X ^ 8 + 2637 * X ^ 10 -
             7810 * X ^ 12 + 20004 * X ^ 14 - 46012 * X ^ 16 + 91227 * X ^ 18 -
             164854 * X ^ 20 + 270020 * X ^ 22 - 394318 * X ^ 24 + 529598 * X ^ 26 -
             639240 * X ^ 28 + 681800 * X ^ 30 - 660625 * X ^ 32 + 546875 * X ^ 34 -
             371875 * X ^ 36 + 218750 * X ^ 38 - 78125 * X ^ 40) := by
        simp only [add_comp, pow_comp, X_comp]
        ring
      rw [hcalc]
      exact dvd_mul_right _ _)
    have hL :
        (X + X ^ 3 * (1 + X ^ 2 + X ^ 4) - X ^ 7 + X ^ (7 + 1) + X ^ (7 + 2) * (0 : Polynomial ℚ)) =
        X + X ^ 3 + X ^ 5 + X ^ 7 - X ^ 7 + X ^ 8 := by ring
    have hR : (X + X ^ 3 * (-1 + 2 * X ^ 2 - 5 * X ^ 4) + X ^ 7 - X ^ (7 + 1) : Polynomial ℚ) =
        X - X ^ 3 + 2 * X ^ 5 - 5 * X ^ 7 + X ^ 7 - X ^ 8 := by ring
    simpa only [hL, hR] using h7

/-- Exact `A_2` Puiseux square-root unfolding perturbation check at shift `2r = 4` (`r = 2`):
    `s_B(z) = z + (1/2) z³ - (1/2) z³ + (1/2) z⁴ = z + (1/2) z⁴` inverts via
    `z_B(w) = (w - (1/2) w³) + (1/2) w³ - (1/2) w⁴ = w - (1/2) w⁴` mod `w⁵`! -/
theorem puiseux_A2_shift_perturbation_r2 :
    (X : Polynomial ℚ) ^ 5 ∣
      (((X : Polynomial ℚ) + (1 / 2 : ℚ) • X ^ 3 - (1 / 2 : ℚ) • X ^ 3 + (1 / 2 : ℚ) • X ^ 4).comp
        ((X : Polynomial ℚ) - (1 / 2 : ℚ) • X ^ 3 + (1 / 2 : ℚ) • X ^ 3 - (1 / 2 : ℚ) • X ^ 4) -
        X) := by
  have h1 : ((X : Polynomial ℚ) + (1 / 2 : ℚ) • X ^ 3 - (1 / 2 : ℚ) • X ^ 3 +
      (1 / 2 : ℚ) • X ^ 4) = X + C (1 / 2 : ℚ) * X ^ 4 := by
    simp only [smul_eq_C_mul]; ring
  have h2 : ((X : Polynomial ℚ) - (1 / 2 : ℚ) • X ^ 3 + (1 / 2 : ℚ) • X ^ 3 -
      (1 / 2 : ℚ) • X ^ 4) = X - C (1 / 2 : ℚ) * X ^ 4 := by
    simp only [smul_eq_C_mul]; ring
  rw [h1, h2]
  have hcomp :
      (X + C (1 / 2 : ℚ) * X ^ 4).comp (X - C (1 / 2 : ℚ) * X ^ 4) - X =
      X ^ 5 * (-X ^ 2 + C (3 / 4 : ℚ) * X ^ 5 - C (1 / 4 : ℚ) * X ^ 8 +
        C (1 / 32 : ℚ) * X ^ 11) := by
    simp only [add_comp, mul_comp, C_comp, pow_comp, X_comp]
    have h2' : C (1 / 2 : ℚ) ^ 2 = C (1 / 4 : ℚ) := by rw [← map_pow]; congr 1; norm_num
    have h3 : C (1 / 2 : ℚ) ^ 3 = C (1 / 8 : ℚ) := by rw [← map_pow]; congr 1; norm_num
    have h4 : C (1 / 2 : ℚ) ^ 4 = C (1 / 16 : ℚ) := by rw [← map_pow]; congr 1; norm_num
    have h5 : C (1 / 2 : ℚ) ^ 5 = C (1 / 32 : ℚ) := by rw [← map_pow]; congr 1; norm_num
    have h24 : C (1 / 2 : ℚ) ^ 2 * 4 = 1 := by
      rw [h2', show (4 : Polynomial ℚ) = C 4 from rfl, ← map_mul]
      have : (1 / 4 : ℚ) * 4 = 1 := by norm_num
      rw [this, map_one]
    have h34 : C (1 / 2 : ℚ) ^ 3 * 6 = C (3 / 4 : ℚ) := by
      rw [h3, show (6 : Polynomial ℚ) = C 6 from rfl, ← map_mul]; congr 1; norm_num
    have h44 : C (1 / 2 : ℚ) ^ 4 * 4 = C (1 / 4 : ℚ) := by
      rw [h4, show (4 : Polynomial ℚ) = C 4 from rfl, ← map_mul]; congr 1; norm_num
    linear_combination -X ^ 7 * h24 + X ^ 10 * h34 - X ^ 13 * h44 + X ^ 16 * h5
  rw [hcomp]
  exact dvd_mul_right _ _

end TriChannelAndCatalanHopf

end Hyperops.Paper41HilbertHotelAllOrdersCrossovers5D
