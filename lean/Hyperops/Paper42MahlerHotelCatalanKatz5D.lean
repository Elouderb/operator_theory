import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Finset.Max
import Mathlib.Data.Finset.SymmDiff
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Matrix.Mul
import Mathlib.Data.Nat.Factorization.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.NumberTheory.Divisors
import Mathlib.NumberTheory.Wilson
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Paper 42: Non-Liouville Mahler Hotels, 2D Eisenstein Hotels, Curved `s = -2` / Zudilin
  Cancellation, Katz `p`-Curvature Algebra, Modular Covers, & Crystalline Frobenius Cancellation

Machine-checked Lean 4 formalization of the unconditional algebraic, combinatorial,
number-theoretic, and matrix-theoretic theorems across:
- `mahler_all_orders_nonliouville_2d_eisenstein_hotel_5d.md`
- `catalan_g_2d_lucas_cancellation_higher_s_katz_5d.md`
- `catalan_g_gaussian_holonomy_modular_covers_frobenius_5d.md`

## Structure

- **Part I — Non-Liouville All-Orders Mahler Hotel (`q_i = k^i`, Odd `k ≥ 3`) & 2D Triangular
  Eisenstein Lattice Hotels:**
  Exact odd-power Mahler partial sums, geometric recursions, super-gap `k^(m+1) - S_m ≥ 6`,
  general pairwise subset-sum separation `|e_k(S) - e_k(T)| ≥ k ≥ 3`, parity-sign lock,
  exact mod-6 Golden-Parry trichotomy (`k ≡ 3 mod 6` zero-collision & `11`-free admissibility,
  explicit `[NULL]` witnesses for `k = 5, 7`, universal 3-dilated rescue), self-contained
  Mahler irrationality-measure algebra (`gcd(P_m, Q_m) = 1`, exact dominance `k - 1 >
  (2k - 2)/(k - 2)` for `k ≥ 5`, Resultant-Desert Roy collapse), 2D Gosper rational value
  `49 / 39`, 2D parity-sign lock, disjoint hexagonal sectors & unit box-prefix non-simultaneity,
  and the infinite 2D non-collinear `D = 1` Eisenstein Patterson twin family `T_1^(m), T_2^(m)`
  (exact 81-pair difference bijection, 2-torus isospectrality, and exact Frobenius 3rd-central-
  moment gap `(1179 m^2 + 504 m - 83) / 729 > 0`).
- **Part II — Curved `s = -2` Contaminant Elimination, Zudilin Cubic Self-Cancellation,
  Penrose `H_5` Mod-5 Hasse–Witt Trichotomy, & Wilson–Hasse–Cartier Katz `p`-Curvature Algebra:**
  Curved `s = -2` reflection symmetry & `π/4`-coefficient vanishing, exact algebraic saddle
  `t_* = 2 - √3` maximizing `t^2 (1 - t)^4 / (1 + t^2)^4` at `1 / 64`, Zudilin `(3; 1, 1, 1, 1)`
  alternating reflection symmetry & cubic-to-square (`3 → 2`) pole self-cancellation, exact
  3-way mod-5 Hasse–Witt trichotomy for `H_5 : y^2 = x^5 + 4`, universal Wilson–Hasse–Cartier
  rank-1 Katz `p`-curvature matrix (`Ψ^2 = 0, tr = 0, det = 0, Ψ (a,b)^T = 0`, Wilson constant
  `-(p - 1)! = 1` in `ZMod p`), `E_1` non-nilpotent idempotent contrast, and the `3 × 3`
  inhomogeneous Katz extension proving the exact `2 → 3` nilpotency jump.
- **Part III — Modular Covers of `X_0(4)`, Fricke Quotients, Gaussian `Li_2(i)` Cubic Saddle
  & `3/4` Conjugate Penalty, & Crystalline Frobenius Cancellation:**
  Fricke involutions `w_4, w_3`, invariant Hauptmoduls `t_4^+, t_3^+`, exact orbifold maxima
  `1 / 64` and `1 / 108`, Zagier E deck involution `σ_E`, ramification identity
  `1 - 16 t_4 = (1 - 8 t)^2`, exact `-1` eigenvalue splitting theorem, unconditional
  torsion-freeness of `Γ_0(4)` in `SL_2(ℤ)` (`|a + d| ≥ 2`), Gaussian Beukers cubic saddle
  Vieta relations, norm-squaring & exact `3/4` conjugate-decoupling penalty, and exact
  crystalline Frobenius `p`-pole cancellation on Dirichlet-weighted Lambert coefficients
  collapsing under the full odd-prime Euler product to `q / (1 + q)`.

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/

namespace Hyperops.Paper42MahlerHotelCatalanKatz5D

/-! ==========================================================================
    PART I — Non-Liouville All-Orders Mahler Hotel (`q_i = k^i`, Odd `k ≥ 3`)
    & 2D Triangular Eisenstein Lattice Hilbert's Hotels
    ========================================================================== -/

/-! ### I.1 Odd-Power Mahler Schedule, Exact Recursions, Super-Gap, & Separation -/

section MahlerSchedule

/-- Odd-power Mahler partial sum `S_m(k) = ∑_{i=1}^m k^i`. -/
def mahlerSum (k m : ℕ) : ℕ :=
  ∑ i ∈ Finset.Icc 1 m, k ^ i

/-- Odd-power Mahler subset exponent `e_k(S) = ∑_{i ∈ S} k^i`. -/
def mahlerExp (k : ℕ) (S : Finset ℕ) : ℕ :=
  ∑ i ∈ S, k ^ i

/-- Base value `S_0(k) = 0`. -/
theorem mahlerSum_zero (k : ℕ) : mahlerSum k 0 = 0 := by
  simp only [mahlerSum, Finset.Icc_eq_empty (by omega : ¬(1 ≤ 0)), Finset.sum_empty]

/-- First value `S_1(k) = k`. -/
theorem mahlerSum_one (k : ℕ) : mahlerSum k 1 = k := by
  simp only [mahlerSum, Finset.Icc_self, Finset.sum_singleton, pow_one]

/-- Additive step `S_{m+1}(k) = S_m(k) + k^(m+1)`. -/
theorem mahlerSum_succ (k m : ℕ) : mahlerSum k (m + 1) = mahlerSum k m + k ^ (m + 1) := by
  unfold mahlerSum
  have hmem : m + 1 ∉ Finset.Icc 1 m := by
    simp only [Finset.mem_Icc]
    omega
  have hset : Finset.Icc 1 (m + 1) = insert (m + 1) (Finset.Icc 1 m) := by
    ext x
    simp only [Finset.mem_Icc, Finset.mem_insert]
    omega
  rw [hset, Finset.sum_insert hmem, add_comm]

/-- Exact geometric closed form `(k - 1) * S_m(k) = k^(m+1) - k` for all `k ≥ 1`. -/
theorem mahlerSum_closed_form (k m : ℕ) (hk : 1 ≤ k) :
    (k - 1) * mahlerSum k m = k ^ (m + 1) - k := by
  induction m with
  | zero =>
    simp only [mahlerSum_zero, mul_zero, zero_add, pow_one, Nat.sub_self]
  | succ m ih =>
    rw [mahlerSum_succ, mul_add, ih]
    have hge : k ≤ k ^ (m + 1) := by
      calc
        k = k ^ 1 := (pow_one k).symm
        _ ≤ k ^ (m + 1) := Nat.pow_le_pow_right hk (by omega)
    have hpow : k ^ (m + 1 + 1) = k ^ (m + 1) + (k - 1) * k ^ (m + 1) := by
      have hk1 : 1 + (k - 1) = k := by omega
      calc
        k ^ (m + 1 + 1) = k * k ^ (m + 1) := by ring
        _ = (1 + (k - 1)) * k ^ (m + 1) := by rw [hk1]
        _ = k ^ (m + 1) + (k - 1) * k ^ (m + 1) := by ring
    omega

/-- Exact geometric power identity `k^(m+1) = (k - 1) * S_m(k) + k` for all `k ≥ 1`. -/
theorem mahlerPow_succ_eq_linear_mahlerSum (k m : ℕ) (hk : 1 ≤ k) :
    k ^ (m + 1) = (k - 1) * mahlerSum k m + k := by
  have hcf := mahlerSum_closed_form k m hk
  have hge : k ≤ k ^ (m + 1) := by
    calc
      k = k ^ 1 := (pow_one k).symm
      _ ≤ k ^ (m + 1) := Nat.pow_le_pow_right hk (by omega)
  omega

/-- Exact multiplicative recursion `S_{m+1}(k) = k * S_m(k) + k` for all `k ≥ 1`. -/
theorem mahlerSum_succ_mul (k m : ℕ) (hk : 1 ≤ k) :
    mahlerSum k (m + 1) = k * mahlerSum k m + k := by
  rw [mahlerSum_succ, mahlerPow_succ_eq_linear_mahlerSum k m hk]
  have hk1 : 1 + (k - 1) = k := by omega
  calc
    mahlerSum k m + ((k - 1) * mahlerSum k m + k)
      = (1 + (k - 1)) * mahlerSum k m + k := by ring
    _ = k * mahlerSum k m + k := by rw [hk1]

/-- Monotonicity lower bound `k ≤ S_m(k)` for all `m ≥ 1`. -/
theorem mahlerSum_ge_base (k m : ℕ) (hm : 1 ≤ m) : k ≤ mahlerSum k m := by
  have h1 : 1 ∈ Finset.Icc 1 m := Finset.mem_Icc.mpr ⟨le_rfl, hm⟩
  calc
    k = k ^ 1 := (pow_one k).symm
    _ ≤ ∑ i ∈ Finset.Icc 1 m, k ^ i :=
      Finset.single_le_sum (fun _ _ => Nat.zero_le _) h1

/-- Exact super-gap `S_m(k) + k ≤ k^(m+1)` for all `k ≥ 3` and `m ≥ 0`. -/
theorem mahlerPow_sub_mahlerSum_ge_k (k m : ℕ) (hk : 3 ≤ k) :
    mahlerSum k m + k ≤ k ^ (m + 1) := by
  rw [mahlerPow_succ_eq_linear_mahlerSum k m (by omega)]
  have h2 : 1 ≤ k - 1 := by omega
  have hle : 1 * mahlerSum k m ≤ (k - 1) * mahlerSum k m := Nat.mul_le_mul_right _ h2
  omega

/-- Sharp Mahler super-gap `k^(m+1) - S_m(k) ≥ 6` for all `k ≥ 3` and `m ≥ 1`. -/
theorem mahlerPow_sub_mahlerSum_ge_six (k m : ℕ) (hk : 3 ≤ k) (hm : 1 ≤ m) :
    6 ≤ k ^ (m + 1) - mahlerSum k m := by
  have hlin := mahlerPow_succ_eq_linear_mahlerSum k m (by omega)
  have hsum := mahlerSum_ge_base k m hm
  have h2 : 2 ≤ k - 1 := by omega
  have hmul : 2 * mahlerSum k m ≤ (k - 1) * mahlerSum k m := Nat.mul_le_mul_right _ h2
  omega

/-- One-sided separation lemma when `max(S △ T) ∈ S \ T`. -/
private theorem mahlerExp_gap_of_max_in_left (k : ℕ) (hk : 3 ≤ k) (S T : Finset ℕ)
    (hT : ∀ i ∈ T, 1 ≤ i) (m : ℕ) (hm_pos : 1 ≤ m) (hmS : m ∈ S) (hmT : m ∉ T)
    (hmax : ∀ j, j ∈ symmDiff S T → j ≤ m) :
    mahlerExp k T + k ≤ mahlerExp k S := by
  have hsplitS : mahlerExp k S =
      (∑ i ∈ S.filter (· ≤ m), k ^ i) + (∑ i ∈ S.filter (fun j => ¬ j ≤ m), k ^ i) := by
    unfold mahlerExp
    exact (Finset.sum_filter_add_sum_filter_not S (· ≤ m) (fun i => k ^ i)).symm
  have hsplitT : mahlerExp k T =
      (∑ i ∈ T.filter (· ≤ m), k ^ i) + (∑ i ∈ T.filter (fun j => ¬ j ≤ m), k ^ i) := by
    unfold mahlerExp
    exact (Finset.sum_filter_add_sum_filter_not T (· ≤ m) (fun i => k ^ i)).symm
  have htail : S.filter (fun j => ¬ j ≤ m) = T.filter (fun j => ¬ j ≤ m) := by
    ext j
    simp only [Finset.mem_filter, not_le]
    constructor <;> intro ⟨hj, hgt⟩
    · refine ⟨?_, hgt⟩
      by_contra hjT
      have hsd : j ∈ symmDiff S T := Finset.mem_symmDiff.mpr (Or.inl ⟨hj, hjT⟩)
      have := hmax j hsd
      omega
    · refine ⟨?_, hgt⟩
      by_contra hjS
      have hsd : j ∈ symmDiff S T := Finset.mem_symmDiff.mpr (Or.inr ⟨hj, hjS⟩)
      have := hmax j hsd
      omega
  have hlowS : k ^ m ≤ ∑ i ∈ S.filter (· ≤ m), k ^ i := by
    apply Finset.single_le_sum (fun _ _ => Nat.zero_le _)
    exact Finset.mem_filter.mpr ⟨hmS, le_rfl⟩
  have hsubT : T.filter (· ≤ m) ⊆ Finset.Icc 1 (m - 1) := by
    intro j hj
    rw [Finset.mem_filter] at hj
    rw [Finset.mem_Icc]
    have hj1 : 1 ≤ j := hT j hj.1
    have hjne : j ≠ m := fun h => hmT (h ▸ hj.1)
    omega
  have hupT : ∑ i ∈ T.filter (· ≤ m), k ^ i ≤ mahlerSum k (m - 1) :=
    Finset.sum_le_sum_of_subset hsubT
  have hgap : mahlerSum k (m - 1) + k ≤ k ^ m := by
    have hmp : m - 1 + 1 = m := by omega
    simpa only [hmp] using mahlerPow_sub_mahlerSum_ge_k k (m - 1) hk
  rw [hsplitS, hsplitT, htail]
  omega

/-- **General Mahler Subset-Sum Separation Theorem:**
    For any `k ≥ 3` and any distinct finite `S ≠ T ⊂ ℕ_{≥ 1}`,
    `|e_k(S) - e_k(T)| ≥ k`. -/
theorem mahlerExp_pairwise_gap (k : ℕ) (hk : 3 ≤ k) (S T : Finset ℕ)
    (hS : ∀ i ∈ S, 1 ≤ i) (hT : ∀ i ∈ T, 1 ≤ i) (hne : S ≠ T) :
    (k : ℤ) ≤ |(mahlerExp k S : ℤ) - (mahlerExp k T : ℤ)| := by
  have hne_sd : (symmDiff S T).Nonempty := by
    by_contra hemp
    rw [Finset.not_nonempty_iff_eq_empty, ← Finset.bot_eq_empty, symmDiff_eq_bot] at hemp
    exact hne hemp
  set m := (symmDiff S T).max' hne_sd
  have hm_mem : m ∈ symmDiff S T := Finset.max'_mem _ hne_sd
  have hmax : ∀ j, j ∈ symmDiff S T → j ≤ m := fun j hj => Finset.le_max' _ j hj
  rcases Finset.mem_symmDiff.mp hm_mem with ⟨hmS, hmT⟩ | ⟨hmT, hmS⟩
  · have hle := mahlerExp_gap_of_max_in_left k hk S T hT m (hS m hmS) hmS hmT hmax
    have hleZ : (mahlerExp k T : ℤ) + (k : ℤ) ≤ (mahlerExp k S : ℤ) := by exact_mod_cast hle
    rw [abs_of_nonneg (by omega)]
    omega
  · have hmax' : ∀ j, j ∈ symmDiff T S → j ≤ m := by
      intro j hj
      rw [symmDiff_comm] at hj
      exact hmax j hj
    have hle := mahlerExp_gap_of_max_in_left k hk T S hS m (hT m hmT) hmT hmS hmax'
    have hleZ : (mahlerExp k S : ℤ) + (k : ℤ) ≤ (mahlerExp k T : ℤ) := by exact_mod_cast hle
    rw [abs_of_nonpos (by omega)]
    omega

/-- Uniform separation `|e_k(S) - e_k(T)| ≥ 3` for all `k ≥ 3` and distinct `S, T ⊂ ℕ_{≥ 1}`. -/
theorem mahlerExp_pairwise_gap_ge_three (k : ℕ) (hk : 3 ≤ k) (S T : Finset ℕ)
    (hS : ∀ i ∈ S, 1 ≤ i) (hT : ∀ i ∈ T, 1 ≤ i) (hne : S ≠ T) :
    (3 : ℤ) ≤ |(mahlerExp k S : ℤ) - (mahlerExp k T : ℤ)| := by
  have hgap := mahlerExp_pairwise_gap k hk S T hS hT hne
  have hkZ : (3 : ℤ) ≤ (k : ℤ) := by exact_mod_cast hk
  omega

/-- Injectivity of `e_k` on finite subsets of `ℕ_{≥ 1}` for all `k ≥ 3`. -/
theorem mahlerExp_injective_pos (k : ℕ) (hk : 3 ≤ k) {S T : Finset ℕ}
    (hS : ∀ i ∈ S, 1 ≤ i) (hT : ∀ i ∈ T, 1 ≤ i) (heq : mahlerExp k S = mahlerExp k T) :
    S = T := by
  by_contra hne
  have hgap := mahlerExp_pairwise_gap_ge_three k hk S T hS hT hne
  rw [heq, sub_self, abs_zero] at hgap
  omega

/-- Zero collisions on `A_2 = 2ℕ₀`: distinct subsets `S ≠ T ⊂ ℕ_{≥ 1}` touch strictly disjoint
    room pairs `{e_k(S), e_k(S) + 1}` and `{e_k(T), e_k(T) + 1}`. -/
theorem mahlerExp_pairs_disjoint (k : ℕ) (hk : 3 ≤ k) {S T : Finset ℕ}
    (hS : ∀ i ∈ S, 1 ≤ i) (hT : ∀ i ∈ T, 1 ≤ i) (hne : S ≠ T) :
    Disjoint ({mahlerExp k S, mahlerExp k S + 1} : Finset ℕ)
      {mahlerExp k T, mahlerExp k T + 1} := by
  have hgap := mahlerExp_pairwise_gap_ge_three k hk S T hS hT hne
  rw [Finset.disjoint_left]
  intro x hxS hxT
  simp only [Finset.mem_insert, Finset.mem_singleton] at hxS hxT
  rcases hxS with rfl | rfl <;> rcases hxT with h | h <;>
    (have hZ : (mahlerExp k S : ℤ) - (mahlerExp k T : ℤ) ∈ ({-1, 0, 1} : Set ℤ) := by
       simp only [Set.mem_insert_iff, Set.mem_singleton_iff]
       omega
     rcases hZ with he | he | he <;> rw [he] at hgap <;> norm_num at hgap)

end MahlerSchedule

/-! ### I.2 Parity-Sign Lock, Mod-6 Golden-Parry Trichotomy, & Universal 3-Dilated Rescue -/

section MahlerParityParry

/-- Period-6 Golden-Parry baseline `A_6^{Parry} = {n ∈ ℕ | n % 6 = 0 ∨ n % 6 = 4}`. -/
def parryA6 (n : ℕ) : Prop :=
  n % 6 = 0 ∨ n % 6 = 4

/-- Every power of an odd natural number is odd. -/
theorem odd_pow_of_odd (k i : ℕ) (hk : Odd k) : Odd (k ^ i) :=
  Odd.pow hk

/-- **Exact Parity-Sign Lock:** For every odd `k`, `e_k(S) % 2 = S.card % 2`. -/
theorem mahlerExp_parity_lock (k : ℕ) (hk : Odd k) (S : Finset ℕ) :
    mahlerExp k S % 2 = S.card % 2 := by
  induction S using Finset.induction_on with
  | empty => simp only [mahlerExp, Finset.sum_empty, Finset.card_empty]
  | insert a s ha ih =>
    unfold mahlerExp at ih ⊢
    rw [Finset.sum_insert ha, Finset.card_insert_of_notMem ha]
    obtain ⟨r, hr⟩ := odd_pow_of_odd k a hk
    omega

/-- Even-cardinality subsets vacate even rooms `e_k(S)` and occupy odd rooms `e_k(S) + 1`. -/
theorem mahlerExp_even_card_move (k : ℕ) (hk : Odd k) (S : Finset ℕ) (hE : Even S.card) :
    Even (mahlerExp k S) ∧ Odd (mahlerExp k S + 1) := by
  have hlock := mahlerExp_parity_lock k hk S
  obtain ⟨r, hr⟩ := hE
  refine ⟨⟨mahlerExp k S / 2, by omega⟩, ⟨mahlerExp k S / 2, by omega⟩⟩

/-- Odd-cardinality subsets vacate even rooms `e_k(S) + 1` and occupy odd rooms `e_k(S)`. -/
theorem mahlerExp_odd_card_move (k : ℕ) (hk : Odd k) (S : Finset ℕ) (hO : Odd S.card) :
    Odd (mahlerExp k S) ∧ Even (mahlerExp k S + 1) := by
  have hlock := mahlerExp_parity_lock k hk S
  obtain ⟨r, hr⟩ := hO
  refine ⟨⟨mahlerExp k S / 2, by omega⟩, ⟨mahlerExp k S / 2 + 1, by omega⟩⟩

/-- Exact mod-6 idempotence: if `k % 6 = 3`, then `k^i % 6 = 3` for all `i ≥ 1`. -/
theorem pow_mod_six_eq_three (k i : ℕ) (hk : k % 6 = 3) (hi : 1 ≤ i) : k ^ i % 6 = 3 := by
  induction i with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => simpa only [zero_add, pow_one] using hk
    | succ r =>
      have hprev := ih (by omega)
      rw [pow_succ, Nat.mul_mod, hprev, hk]

/-- **Exact Mod-6 Golden-Parry Law (`k ≡ 3 mod 6`):**
    `e_k(S) % 6 = 0` for even `|S|` and `e_k(S) % 6 = 3` for odd `|S|`. -/
theorem mahlerExp_mod_six_of_mod_six_three (k : ℕ) (hk : k % 6 = 3) (S : Finset ℕ)
    (hS : ∀ i ∈ S, 1 ≤ i) :
    (Even S.card → mahlerExp k S % 6 = 0) ∧ (Odd S.card → mahlerExp k S % 6 = 3) := by
  have hmod : mahlerExp k S % 6 = (3 * S.card) % 6 := by
    induction S using Finset.induction_on with
    | empty => simp only [mahlerExp, Finset.sum_empty, Finset.card_empty, mul_zero]
    | insert a s ha ih =>
      have hs : ∀ i ∈ s, 1 ≤ i := fun i hi => hS i (Finset.mem_insert_of_mem hi)
      have ha1 : 1 ≤ a := hS a (Finset.mem_insert_self a s)
      have ih' := ih hs
      unfold mahlerExp at ih' ⊢
      rw [Finset.sum_insert ha, Finset.card_insert_of_notMem ha]
      have hka := pow_mod_six_eq_three k a hk ha1
      omega
  constructor
  · intro ⟨r, hr⟩
    rw [hmod, hr]
    omega
  · intro ⟨r, hr⟩
    rw [hmod, hr]
    omega

/-- When `k % 6 = 3`, every even-`|S|` move vacates an occupied room of `A_6^{Parry}` into an
    empty room, and every odd-`|S|` move vacates an occupied room into an empty room. -/
theorem mahlerExp_preserves_parryA6 (k : ℕ) (hk : k % 6 = 3) (S : Finset ℕ)
    (hS : ∀ i ∈ S, 1 ≤ i) :
    (Even S.card → parryA6 (mahlerExp k S) ∧ ¬parryA6 (mahlerExp k S + 1)) ∧
    (Odd S.card → ¬parryA6 (mahlerExp k S) ∧ parryA6 (mahlerExp k S + 1)) := by
  obtain ⟨hE, hO⟩ := mahlerExp_mod_six_of_mod_six_three k hk S hS
  constructor
  · intro he
    have hm := hE he
    refine ⟨Or.inl hm, ?_⟩
    unfold parryA6
    omega
  · intro ho
    have hm := hO ho
    refine ⟨?_, Or.inr (by omega)⟩
    unfold parryA6
    omega

/-- **Unconditional Parry `11`-Free Admissibility on `A_6^{Parry}`:**
    For ANY choice of per-block switches `evenFired, oddFired : ℕ → Bool` on the period-6 blocks
    `[6u, 6u + 5]`, the rearranged occupancy `occ` contains ZERO adjacent `11` pairs. -/
theorem parryA6_rearranged_no_adjacent_ones (evenFired oddFired : ℕ → Bool) (n : ℕ) :
    let occ : ℕ → Bool := fun m =>
      let u := m / 6
      match m % 6 with
      | 0 => !evenFired u
      | 1 => evenFired u
      | 3 => oddFired u
      | 4 => !oddFired u
      | _ => false
    ¬(occ n = true ∧ occ (n + 1) = true) := by
  dsimp only
  have hr : n % 6 < 6 := Nat.mod_lt n (by omega)
  have hq : n = 6 * (n / 6) + n % 6 := (Nat.div_add_mod n 6).symm
  interval_cases hrem : n % 6
  · have h1 : (n + 1) / 6 = n / 6 := by omega
    have h2 : (n + 1) % 6 = 1 := by omega
    rw [h1, h2]
    cases evenFired (n / 6) <;> simp only [Bool.not_false, Bool.not_true, and_false, false_and,
      not_false_eq_true, Bool.false_eq_true]
  · have h2 : (n + 1) % 6 = 2 := by omega
    rw [h2]
    simp only [Bool.false_eq_true, and_false, not_false_eq_true]
  · simp only [Bool.false_eq_true, false_and, not_false_eq_true]
  · have h1 : (n + 1) / 6 = n / 6 := by omega
    have h2 : (n + 1) % 6 = 4 := by omega
    rw [h1, h2]
    cases oddFired (n / 6) <;> simp only [Bool.not_false, Bool.not_true, and_false, false_and,
      not_false_eq_true, Bool.false_eq_true]
  · have h2 : (n + 1) % 6 = 5 := by omega
    rw [h2]
    simp only [Bool.false_eq_true, and_false, not_false_eq_true]
  · simp only [Bool.false_eq_true, false_and, not_false_eq_true]

/-- **`[NULL]` Witness for `k = 5` on `A_6^{Parry}`:**
    `e_5({1}) = 5` moves `6 → 5` creating adjacent `11` at `(4, 5)`, while `e_5({2}) = 25`
    attempts to vacate empty room `26 ≡ 2 (mod 6)`. -/
theorem null_parryA6_k5_obstruction :
    mahlerExp 5 {1} = 5 ∧ parryA6 4 ∧ parryA6 6 ∧
    mahlerExp 5 {2} = 25 ∧ ¬parryA6 26 ∧ 26 % 6 = 2 := by
  unfold mahlerExp parryA6
  norm_num

/-- **`[NULL]` Witness for `k = 7` on `A_6^{Parry}`:**
    `e_7({1}) = 7` attempts to vacate empty room `8 ≡ 2 (mod 6)` and collides adjacent to `6`. -/
theorem null_parryA6_k7_obstruction :
    mahlerExp 7 {1} = 7 ∧ parryA6 6 ∧ ¬parryA6 8 ∧ 8 % 6 = 2 := by
  unfold mahlerExp parryA6
  norm_num

/-- **Universal 3-Dilated Mod-6 Rescue:**
    `(3 * k^i) % 6 = 3` for EVERY odd `k` and EVERY `i : ℕ`. -/
theorem dilated3_pow_mod_six (k i : ℕ) (hk : Odd k) : (3 * k ^ i) % 6 = 3 := by
  obtain ⟨r, hr⟩ := odd_pow_of_odd k i hk
  omega

/-- For EVERY odd `k`, the 3-dilated Mahler exponent `3 * e_k(S)` is `0 (mod 6)` for even `|S|`
    and `3 (mod 6)` for odd `|S|`. -/
theorem dilated3_mahlerExp_mod_six (k : ℕ) (hk : Odd k) (S : Finset ℕ) :
    (Even S.card → (3 * mahlerExp k S) % 6 = 0) ∧
    (Odd S.card → (3 * mahlerExp k S) % 6 = 3) := by
  have hlock := mahlerExp_parity_lock k hk S
  constructor
  · intro ⟨r, hr⟩
    omega
  · intro ⟨r, hr⟩
    omega

/-- Universal 3-dilated pairwise gap `|3 e_k(S) - 3 e_k(T)| ≥ 3 * k ≥ 9` for all `k ≥ 3`. -/
theorem dilated3_mahlerExp_pairwise_gap (k : ℕ) (hk : 3 ≤ k) (S T : Finset ℕ)
    (hS : ∀ i ∈ S, 1 ≤ i) (hT : ∀ i ∈ T, 1 ≤ i) (hne : S ≠ T) :
    (3 * k : ℤ) ≤ |(3 * (mahlerExp k S : ℤ)) - (3 * (mahlerExp k T : ℤ))| ∧
    (9 : ℤ) ≤ |(3 * (mahlerExp k S : ℤ)) - (3 * (mahlerExp k T : ℤ))| := by
  have hgap := mahlerExp_pairwise_gap k hk S T hS hT hne
  have hfac : |(3 * (mahlerExp k S : ℤ)) - (3 * (mahlerExp k T : ℤ))| =
      3 * |(mahlerExp k S : ℤ) - (mahlerExp k T : ℤ)| := by
    have hmul : (3 * (mahlerExp k S : ℤ)) - (3 * (mahlerExp k T : ℤ)) =
        3 * ((mahlerExp k S : ℤ) - (mahlerExp k T : ℤ)) := by ring
    rw [hmul, abs_mul]
    norm_num
  rw [hfac]
  have hkZ : (3 : ℤ) ≤ (k : ℤ) := by exact_mod_cast hk
  constructor <;> linarith

end MahlerParityParry

/-! ### I.3 Self-Contained Mahler Irrationality-Measure Algebra & Roy Collapse -/

section MahlerIrrationalityAlgebra

/-- Partial-product Mahler numerator `P_m(b, k) = ∏_{i=1}^m (b^(k^i) - 1)`. -/
def mahlerNumer (b k m : ℕ) : ℕ :=
  ∏ i ∈ Finset.Icc 1 m, (b ^ (k ^ i) - 1)

/-- Partial-product Mahler denominator `Q_m(b, k) = b^(S_m(k))`. -/
def mahlerDenom (b k m : ℕ) : ℕ :=
  b ^ mahlerSum k m

/-- Every factor `b^(k^i) - 1` (`b ≥ 2, k ≥ 1`) is coprime to `b`. -/
theorem pow_sub_one_coprime_base (b r : ℕ) (hb : 2 ≤ b) (hr : 1 ≤ r) :
    Nat.Coprime (b ^ r - 1) b := by
  have hbr : 1 ≤ b ^ r := Nat.one_le_pow r b (by omega)
  have hdvd : b ∣ b ^ r := dvd_pow_self b (by omega)
  rw [Nat.coprime_iff_gcd_eq_one]
  by_contra hne
  have hg_pos : 0 < Nat.gcd (b ^ r - 1) b := Nat.gcd_pos_of_pos_right _ (by omega)
  have hg_ge2 : 2 ≤ Nat.gcd (b ^ r - 1) b := by omega
  have hd1 : Nat.gcd (b ^ r - 1) b ∣ b ^ r - 1 := Nat.gcd_dvd_left _ _
  have hd2 : Nat.gcd (b ^ r - 1) b ∣ b := Nat.gcd_dvd_right _ _
  have hd3 : Nat.gcd (b ^ r - 1) b ∣ b ^ r := dvd_trans hd2 hdvd
  have hd_one : Nat.gcd (b ^ r - 1) b ∣ 1 := by
    have hsub := Nat.dvd_sub hd3 hd1
    have heq : b ^ r - (b ^ r - 1) = 1 := by omega
    rwa [heq] at hsub
  have hle := Nat.le_of_dvd (by omega) hd_one
  omega

/-- Exact coprimality `gcd(∏_{i=1}^m (b^(k^i) - 1), b^(S_m(k))) = 1` for all `b ≥ 2, k ≥ 1`. -/
theorem mahlerNumer_coprime_denom (b k m : ℕ) (hb : 2 ≤ b) (hk : 1 ≤ k) :
    Nat.Coprime (mahlerNumer b k m) (mahlerDenom b k m) := by
  unfold mahlerNumer mahlerDenom
  apply Nat.Coprime.pow_right
  apply Nat.Coprime.prod_left
  intro i _
  exact pow_sub_one_coprime_base b (k ^ i) hb (Nat.one_le_pow i k (by omega))

/-- Exact denominator recursion `Q_{m+1} = b^k * Q_m^k`. -/
theorem mahlerDenom_succ_eq (b k m : ℕ) (hk : 1 ≤ k) :
    mahlerDenom b k (m + 1) = b ^ k * (mahlerDenom b k m) ^ k := by
  unfold mahlerDenom
  rw [mahlerSum_succ_mul k m hk, pow_add, ← pow_mul, mul_comm (mahlerSum k m) k, mul_comm]

/-- Exact error-denominator power law `b^(k^(m+1)) = b^k * Q_m^(k - 1)`. -/
theorem mahlerPow_eq_base_mul_denom_pow (b k m : ℕ) (hk : 1 ≤ k) :
    b ^ (k ^ (m + 1)) = b ^ k * (mahlerDenom b k m) ^ (k - 1) := by
  unfold mahlerDenom
  rw [mahlerPow_succ_eq_linear_mahlerSum k m hk, pow_add, ← pow_mul,
    mul_comm (mahlerSum k m) (k - 1), mul_comm]

/-- At `k = 3`, the Mahler upper-bound exponent `(2k - 2) / (k - 2)` equals `4` identically. -/
theorem mahler_mu_k3_eq_four : ((2 * (3 : ℝ) - 2) / ((3 : ℝ) - 2)) = 4 := by
  norm_num

/-- Exact algebraic difference `(k - 1) - (2k - 2)/(k - 2) = (k - 1)(k - 4)/(k - 2)`. -/
theorem mahler_mu_dominance_diff (k : ℝ) (hk : k ≠ 2) :
    (k - 1) - (2 * k - 2) / (k - 2) = (k - 1) * (k - 4) / (k - 2) := by
  have hsub : k - 2 ≠ 0 := sub_ne_zero.mpr hk
  field_simp [hsub]
  ring

/-- **Exact Mahler Exponent Dominance:** For every `k ≥ 5`, `(k - 1) > (2k - 2) / (k - 2)`. -/
theorem mahler_mu_dominance (k : ℕ) (hk : 5 ≤ k) :
    ((2 * (k : ℝ) - 2) / ((k : ℝ) - 2)) < (k : ℝ) - 1 := by
  have hkR : (5 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
  have hdiff := mahler_mu_dominance_diff (k : ℝ) (by linarith)
  have h1 : (0 : ℝ) < (k : ℝ) - 1 := by linarith
  have h4 : (0 : ℝ) < (k : ℝ) - 4 := by linarith
  have h2 : (0 : ℝ) < (k : ℝ) - 2 := by linarith
  have hpos : (0 : ℝ) < ((k : ℝ) - 1) * ((k : ℝ) - 4) / ((k : ℝ) - 2) := by
    positivity
  linarith

/-- For every `k ≥ 5`, `max (k - 1) ((2k - 2)/(k - 2)) = k - 1`, locking `μ = k - 1`. -/
theorem mahler_mu_max_eq (k : ℕ) (hk : 5 ≤ k) :
    max ((k : ℝ) - 1) ((2 * (k : ℝ) - 2) / ((k : ℝ) - 2)) = (k : ℝ) - 1 :=
  max_eq_left (le_of_lt (mahler_mu_dominance k hk))

/-- **Unconditional Resultant-Desert Roy Collapse:**
    For every `2 ≤ n ≤ k - 2`, `max n (n / ((k - 1) - n)) = n`. -/
theorem mahler_roy_collapse (k n : ℕ) (hn2 : 2 ≤ n) (hnk : n + 2 ≤ k) :
    max (n : ℝ) ((n : ℝ) / (((k : ℝ) - 1) - (n : ℝ))) = (n : ℝ) := by
  have hnR : (2 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn2
  have hnkR : (n : ℝ) + 2 ≤ (k : ℝ) := by exact_mod_cast hnk
  have hden : (1 : ℝ) ≤ ((k : ℝ) - 1) - (n : ℝ) := by linarith
  have hle : (n : ℝ) / (((k : ℝ) - 1) - (n : ℝ)) ≤ (n : ℝ) := by
    rw [div_le_iff₀ (by linarith)]
    nlinarith
  exact max_eq_left hle

/-- Explicit flagship Roy collapses at `k = 5` (`n = 2, 3`) and `k = 7` (`n = 2..5`). -/
theorem mahler_roy_collapse_k5_k7 :
    max (2 : ℝ) (2 / (((5 : ℝ) - 1) - 2)) = 2 ∧
    max (3 : ℝ) (3 / (((5 : ℝ) - 1) - 3)) = 3 ∧
    max (5 : ℝ) (5 / (((7 : ℝ) - 1) - 5)) = 5 := by
  refine ⟨?_, ?_, ?_⟩
  · simpa using mahler_roy_collapse 5 2 (by omega) (by omega)
  · simpa using mahler_roy_collapse 5 3 (by omega) (by omega)
  · simpa using mahler_roy_collapse 7 5 (by omega) (by omega)

end MahlerIrrationalityAlgebra

/-! ### I.4 2D Triangular Eisenstein Hotels & Infinite `D = 1` Patterson Twin Family -/

section EisensteinHotels

/-- **Exact Rational Gosper Conjugate Identity (Symmetric Form):**
    Whenever `β + β̄ = 5` and `β * β̄ = 7`, `(β β̄)^2 / ((β β̄)^2 - (β^2 + β̄^2) + 1) = 49 / 39`. -/
theorem eisenstein_gosper_rational_symm (β βbar : ℂ)
    (hsum : β + βbar = 5) (hprod : β * βbar = 7) :
    ((β * βbar) ^ 2) / ((β * βbar) ^ 2 - (β ^ 2 + βbar ^ 2) + 1) = (49 : ℂ) / 39 := by
  have hsq : β ^ 2 + βbar ^ 2 = 11 := by
    linear_combination (β + βbar + 5) * hsum - 2 * hprod
  rw [hprod, hsq]
  norm_num

/-- **Exact Rational Gosper Conjugate Evaluation of `F_{A_hex}(β⁻¹, β̄⁻¹)`:**
    `1 / ((1 - (β⁻¹)^2) * (1 - (β̄⁻¹)^2)) = 49 / 39`. -/
theorem eisenstein_gosper_rational_gf (β βbar : ℂ)
    (hsum : β + βbar = 5) (hprod : β * βbar = 7) :
    ((1 - β⁻¹ ^ 2) * (1 - βbar⁻¹ ^ 2))⁻¹ = (49 : ℂ) / 39 := by
  have hβ0 : β ≠ 0 := by
    intro h0
    rw [h0, zero_mul] at hprod
    norm_num at hprod
  have hβb0 : βbar ≠ 0 := by
    intro h0
    rw [h0, mul_zero] at hprod
    norm_num at hprod
  have hsq : β ^ 2 + βbar ^ 2 = 11 := by
    linear_combination (β + βbar + 5) * hsum - 2 * hprod
  have hden : (β * βbar) ^ 2 - (β ^ 2 + βbar ^ 2) + 1 = 39 := by
    rw [hprod, hsq]
    norm_num
  have hfact : (1 - β⁻¹ ^ 2) * (1 - βbar⁻¹ ^ 2) = (39 : ℂ) / 49 := by
    field_simp [hβ0, hβb0]
    calc
      (β ^ 2 - 1) * (βbar ^ 2 - 1) * 49
        = ((β * βbar) ^ 2 - (β ^ 2 + βbar ^ 2) + 1) * 49 := by ring
      _ = 39 * 49 := by rw [hden]
      _ = (β * βbar) ^ 2 * 39 := by rw [hprod]; ring
      _ = β ^ 2 * βbar ^ 2 * 39 := by ring
  rw [hfact]
  norm_num

/-- **2D Parity-Sign Lock Lemma on `A_hex = (2ℕ₀)^2`:**
    If `(q i, r i) ≡ (a, b) (mod 2)` for all `i`, then every finite subset sum `(∑ q, ∑ r)`
    obeys `(∑ q) % 2 = (|S| * a) % 2` and `(∑ r) % 2 = (|S| * b) % 2`. -/
theorem eisenstein_2d_parity_lock (a b : ℕ) (q r : ℕ → ℕ)
    (hq : ∀ i, q i % 2 = a % 2) (hr : ∀ i, r i % 2 = b % 2) (S : Finset ℕ) :
    (∑ i ∈ S, q i) % 2 = (S.card * a) % 2 ∧ (∑ i ∈ S, r i) % 2 = (S.card * b) % 2 := by
  induction S using Finset.induction_on with
  | empty => simp only [Finset.sum_empty, Finset.card_empty, zero_mul, Nat.zero_mod, and_self]
  | insert u s hu ih =>
    rw [Finset.sum_insert hu, Finset.sum_insert hu, Finset.card_insert_of_notMem hu]
    have hqu := hq u
    have hru := hr u
    have hmul_a : (s.card + 1) * a = s.card * a + a := by ring
    have hmul_b : (s.card + 1) * b = s.card * b + b := by ring
    rw [hmul_a, hmul_b]
    constructor <;> omega

/-- Three hexagonal direction specializations `(1, 0)`, `(0, 1)`, and `(1, 1)` of 2D parity lock. -/
theorem eisenstein_three_directions_parity_lock (q r : ℕ → ℕ) (S : Finset ℕ) :
    ((∀ i, q i % 2 = 1 ∧ r i % 2 = 0) →
      (∑ i ∈ S, q i) % 2 = S.card % 2 ∧ (∑ i ∈ S, r i) % 2 = 0) ∧
    ((∀ i, q i % 2 = 0 ∧ r i % 2 = 1) →
      (∑ i ∈ S, q i) % 2 = 0 ∧ (∑ i ∈ S, r i) % 2 = S.card % 2) ∧
    ((∀ i, q i % 2 = 1 ∧ r i % 2 = 1) →
      (∑ i ∈ S, q i) % 2 = S.card % 2 ∧ (∑ i ∈ S, r i) % 2 = S.card % 2) := by
  refine ⟨?_, ?_, ?_⟩
  · intro h
    have hlock := eisenstein_2d_parity_lock 1 0 q r (fun i => (h i).1) (fun i => (h i).2) S
    simpa only [mul_one, mul_zero, Nat.zero_mod] using hlock
  · intro h
    have hlock := eisenstein_2d_parity_lock 0 1 q r (fun i => (h i).1) (fun i => (h i).2) S
    simpa only [mul_one, mul_zero, Nat.zero_mod] using hlock
  · intro h
    have hlock := eisenstein_2d_parity_lock 1 1 q r (fun i => (h i).1) (fun i => (h i).2) S
    simpa only [mul_one] using hlock

/-- **Pairwise Disjointness of the Three Hexagonal Sectors:**
    Sector 1 has `n - m ≥ 1`, Sector 2 has `n - m = 0`, and Sector 3 has `n - m ≤ -1`. -/
theorem eisenstein_three_sectors_disjoint (e : ℕ) :
    ((2 * e + 2 : ℤ) - (e : ℤ) ≥ 1 ∧ (2 * e + 2 : ℤ) - ((e + 1 : ℕ) : ℤ) ≥ 1) ∧
    (((e + 2 : ℕ) : ℤ) - ((e + 2 : ℕ) : ℤ) = 0 ∧
      ((e + 3 : ℕ) : ℤ) - ((e + 3 : ℕ) : ℤ) = 0) ∧
    ((e : ℤ) - ((2 * e + 2 : ℕ) : ℤ) ≤ -1 ∧ ((e + 1 : ℕ) : ℤ) - ((2 * e + 2 : ℕ) : ℤ) ≤ -1) := by
  refine ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩, ⟨by omega, by omega⟩⟩

/-- **Optimal Unit 2D Box-Prefix Bound (`|ΔN(M₁, M₂)| ≤ 1`):**
    If `E ⊂ ℕ` has pairwise separation `≥ 3`, then for EVERY box `[0, M₁) × [0, M₂)`,
    at most ONE of the three sectors can fire simultaneously! -/
theorem eisenstein_box_prefix_at_most_one_sector (E : Set ℕ)
    (hgap : ∀ a ∈ E, ∀ b ∈ E, a ≠ b → (3 : ℤ) ≤ |(a : ℤ) - (b : ℤ)|)
    (M₁ M₂ : ℕ) :
    let s1 : Prop := M₂ > 2 * M₁ ∧ 1 ≤ M₁ ∧ (M₁ - 1) ∈ E
    let s2 : Prop := 3 ≤ min M₁ M₂ ∧ (min M₁ M₂ - 3) ∈ E
    let s3 : Prop := M₁ > 2 * M₂ ∧ 1 ≤ M₂ ∧ (M₂ - 1) ∈ E
    ¬(s1 ∧ s3) ∧ ¬(s1 ∧ s2) ∧ ¬(s3 ∧ s2) := by
  dsimp only
  refine ⟨?_, ?_, ?_⟩
  · intro ⟨⟨h1, _, _⟩, ⟨h3, _, _⟩⟩
    omega
  · intro ⟨⟨h1, hM1, hE1⟩, ⟨hmin3, hE2⟩⟩
    have hmin_eq : min M₁ M₂ = M₁ := min_eq_left (by omega)
    rw [hmin_eq] at hmin3 hE2
    have hne : M₁ - 1 ≠ M₁ - 3 := by omega
    have hg := hgap (M₁ - 1) hE1 (M₁ - 3) hE2 hne
    have hdiff : ((M₁ - 1 : ℕ) : ℤ) - ((M₁ - 3 : ℕ) : ℤ) = 2 := by omega
    rw [hdiff] at hg
    norm_num at hg
  · intro ⟨⟨h3, hM2, hE3⟩, ⟨hmin3, hE2⟩⟩
    have hmin_eq : min M₁ M₂ = M₂ := min_eq_right (by omega)
    rw [hmin_eq] at hmin3 hE2
    have hne : M₂ - 1 ≠ M₂ - 3 := by omega
    have hg := hgap (M₂ - 1) hE3 (M₂ - 3) hE2 hne
    have hdiff : ((M₂ - 1 : ℕ) : ℤ) - ((M₂ - 3 : ℕ) : ℤ) = 2 := by omega
    rw [hdiff] at hg
    norm_num at hg

/-! #### Infinite 2D Non-Collinear `D = 1` Eisenstein Patterson Homometric Twin Family -/

/-- Fixed scalene Eisenstein triangle `A = {(0,0), (1,0), (4,2)} ⊂ ℤ[ω]`. -/
def eisPatA : Fin 3 → ℤ × ℤ
  | ⟨0, _⟩ => (0, 0)
  | ⟨1, _⟩ => (1, 0)
  | ⟨2, _⟩ => (4, 2)

/-- Parameterized non-collinear triangle `B_m = {(0,0), (m, m-1), (2m+1, 2m-2)} ⊂ ℤ[ω]`. -/
def eisPatB (m : ℤ) : Fin 3 → ℤ × ℤ
  | ⟨0, _⟩ => (0, 0)
  | ⟨1, _⟩ => (m, m - 1)
  | ⟨2, _⟩ => (2 * m + 1, 2 * m - 2)

/-- Inverted triangle `B_m^* = {(0,0), (m+1, m-1), (2m+1, 2m-2)} ⊂ ℤ[ω]`. -/
def eisPatBStar (m : ℤ) : Fin 3 → ℤ × ℤ
  | ⟨0, _⟩ => (0, 0)
  | ⟨1, _⟩ => (m + 1, m - 1)
  | ⟨2, _⟩ => (2 * m + 1, 2 * m - 2)

/-- 9-point 2D Eisenstein Minkowski sum `T_1^(m) = A + B_m`. -/
def eisPatT1 (m : ℤ) (ij : Fin 3 × Fin 3) : ℤ × ℤ :=
  ((eisPatA ij.1).1 + (eisPatB m ij.2).1, (eisPatA ij.1).2 + (eisPatB m ij.2).2)

/-- 9-point 2D Eisenstein Minkowski sum `T_2^(m) = A + B_m^*`. -/
def eisPatT2 (m : ℤ) (ij : Fin 3 × Fin 3) : ℤ × ℤ :=
  ((eisPatA ij.1).1 + (eisPatBStar m ij.2).1, (eisPatA ij.1).2 + (eisPatBStar m ij.2).2)

/-- Non-collinearity of `A` and `B_m` (`m ≥ 2`): exact non-vanishing area determinants. -/
theorem eisPat_noncollinear (m : ℤ) (hm : 2 ≤ m) :
    ((eisPatA 1).1 * (eisPatA 2).2 - (eisPatA 1).2 * (eisPatA 2).1 = 2) ∧
    ((eisPatB m 1).1 * (eisPatB m 2).2 - (eisPatB m 1).2 * (eisPatB m 2).1 = -(m - 1)) ∧
    ((eisPatB m 1).1 * (eisPatB m 2).2 - (eisPatB m 1).2 * (eisPatB m 2).1 ≠ 0) := by
  refine ⟨by decide, ?_, ?_⟩
  · simp only [eisPatB]
    ring
  · simp only [eisPatB]
    linarith

/-- Helper: the `ω`-coordinate of `A` lies in `[0, 2]`. -/
private theorem eisPatA_snd_bounds (a : Fin 3) : 0 ≤ (eisPatA a).2 ∧ (eisPatA a).2 ≤ 2 := by
  fin_cases a <;> decide

/-- Helper: `eisPatA` is injective on `Fin 3`. -/
private theorem eisPatA_injective : Function.Injective eisPatA := by
  intro a₁ a₂ h
  fin_cases a₁ <;> fin_cases a₂ <;> simp only [eisPatA] at h <;> first | rfl | cases h

/-- Exact cardinality 9: `eisPatT1 m` is injective on `Fin 3 × Fin 3` for all `m ≥ 4`. -/
theorem eisPatT1_injective (m : ℤ) (hm : 4 ≤ m) : Function.Injective (eisPatT1 m) := by
  intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ heq
  simp only [eisPatT1, Prod.mk.injEq] at heq
  have ha1 := eisPatA_snd_bounds a₁
  have ha2 := eisPatA_snd_bounds a₂
  have hb : b₁ = b₂ := by
    fin_cases b₁ <;> fin_cases b₂ <;> simp only [eisPatB] at heq <;> first | rfl | omega
  subst hb
  have ha : eisPatA a₁ = eisPatA a₂ := Prod.ext (by omega) (by omega)
  exact Prod.ext (eisPatA_injective ha) rfl

/-- Exact cardinality 9: `eisPatT2 m` is injective on `Fin 3 × Fin 3` for all `m ≥ 4`. -/
theorem eisPatT2_injective (m : ℤ) (hm : 4 ≤ m) : Function.Injective (eisPatT2 m) := by
  intro ⟨a₁, b₁⟩ ⟨a₂, b₂⟩ heq
  simp only [eisPatT2, Prod.mk.injEq] at heq
  have ha1 := eisPatA_snd_bounds a₁
  have ha2 := eisPatA_snd_bounds a₂
  have hb : b₁ = b₂ := by
    fin_cases b₁ <;> fin_cases b₂ <;> simp only [eisPatBStar] at heq <;> first | rfl | omega
  subst hb
  have ha : eisPatA a₁ = eisPatA a₂ := Prod.ext (by omega) (by omega)
  exact Prod.ext (eisPatA_injective ha) rfl

/-- **Exact 2D `D = 1` Hexagonal Bijection:** Every guest shifts by either `0` or `+1`
    (Eisenstein unit of Euclidean length `1`). -/
theorem eisPat_D1_displacement (m : ℤ) (ij : Fin 3 × Fin 3) :
    ((eisPatT2 m ij).1 - (eisPatT1 m ij).1 = 0 ∨ (eisPatT2 m ij).1 - (eisPatT1 m ij).1 = 1) ∧
    (eisPatT2 m ij).2 - (eisPatT1 m ij).2 = 0 := by
  rcases ij with ⟨a, b⟩
  fin_cases b <;> simp only [eisPatT1, eisPatT2, eisPatB, eisPatBStar] <;> omega

/-- Exact inversion identity `B_m^*(2 - b) = (2m + 1, 2m - 2) - B_m(b)` for all `b : Fin 3`. -/
theorem eisPatBStar_rev (m : ℤ) (b : Fin 3) :
    eisPatBStar m ⟨2 - b.1, by omega⟩ =
      (2 * m + 1 - (eisPatB m b).1, 2 * m - 2 - (eisPatB m b).2) := by
  fin_cases b <;> (dsimp only [eisPatB, eisPatBStar]; exact Prod.ext (by ring) (by ring))

/-- **Exact 81-Element 2D Difference-Multiset Bijection (`T_1^(m)` vs. `T_2^(m)`):**
    The explicit involution `((a₁, b₁), (a₂, b₂)) ↦ ((a₁, 2 - b₂), (a₂, 2 - b₁))` on all
    `9 × 9 = 81` ordered pairs preserves every 2D difference vector identically! -/
theorem eisPat_difference_bijection (m : ℤ) (p q : Fin 3 × Fin 3) :
    let rev : Fin 3 → Fin 3 := fun b => ⟨2 - b.1, by omega⟩
    let p' : Fin 3 × Fin 3 := (p.1, rev q.2)
    let q' : Fin 3 × Fin 3 := (q.1, rev p.2)
    ((eisPatT1 m p).1 - (eisPatT1 m q).1 = (eisPatT2 m p').1 - (eisPatT2 m q').1) ∧
    ((eisPatT1 m p).2 - (eisPatT1 m q).2 = (eisPatT2 m p').2 - (eisPatT2 m q').2) := by
  dsimp only
  rcases p with ⟨a₁, b₁⟩
  rcases q with ⟨a₂, b₂⟩
  simp only [eisPatT1, eisPatT2]
  have h1 := eisPatBStar_rev m b₂
  have h2 := eisPatBStar_rev m b₁
  rw [h1, h2]
  constructor <;> ring

/-- Bivariate Fourier character sum on `ℂ × ℂ` for a 9-point Eisenstein set with `ℕ` coords. -/
noncomputable def eisFourierSum (m : ℕ) (T : ℤ → Fin 3 × Fin 3 → ℤ × ℤ) (z₁ z₂ : ℂ) : ℂ :=
  ∑ ij : Fin 3 × Fin 3, z₁ ^ (T (m : ℤ) ij).1 * z₂ ^ (T (m : ℤ) ij).2

/-- **Exact 2-Torus Isospectrality `‖P_{T_1^(m)}(z₁, z₂)‖² = ‖P_{T_2^(m)}(z₁, z₂)‖²`:**
    Holds identically for ALL `m : ℕ` (`1 ≤ m`) and ALL `(z₁, z₂) ∈ ℂ²` with `‖z₁‖ = ‖z₂‖ = 1`! -/
theorem eisPat_torus_isospectral (m : ℕ) (z₁ z₂ : ℂ) (h1 : ‖z₁‖ = 1) (h2 : ‖z₂‖ = 1) :
    ‖eisFourierSum m eisPatT1 z₁ z₂‖ ^ 2 = ‖eisFourierSum m eisPatT2 z₁ z₂‖ ^ 2 := by
  have hz1_0 : z₁ ≠ 0 := by intro h0; rw [h0, norm_zero] at h1; norm_num at h1
  have hz2_0 : z₂ ≠ 0 := by intro h0; rw [h0, norm_zero] at h2; norm_num at h2
  have hz1_inv : starRingEnd ℂ z₁ = z₁⁻¹ := by
    apply mul_left_cancel₀ hz1_0
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, h1, mul_inv_cancel₀ hz1_0]
    norm_num
  have hz2_inv : starRingEnd ℂ z₂ = z₂⁻¹ := by
    apply mul_left_cancel₀ hz2_0
    rw [Complex.mul_conj, Complex.normSq_eq_norm_sq, h2, mul_inv_cancel₀ hz2_0]
    norm_num
  have hconj_zpow : ∀ (z : ℂ) (hz : starRingEnd ℂ z = z⁻¹) (k : ℤ),
      starRingEnd ℂ (z ^ k) = z ^ (-k) := by
    intro z hz k
    rw [map_zpow₀, hz, inv_zpow', zpow_neg]
  set PA : ℂ := ∑ a : Fin 3, z₁ ^ (eisPatA a).1 * z₂ ^ (eisPatA a).2
  set PB : ℂ := ∑ b : Fin 3, z₁ ^ (eisPatB m b).1 * z₂ ^ (eisPatB m b).2
  set PBS : ℂ := ∑ b : Fin 3, z₁ ^ (eisPatBStar m b).1 * z₂ ^ (eisPatBStar m b).2
  have hT1 : eisFourierSum m eisPatT1 z₁ z₂ = PA * PB := by
    unfold eisFourierSum
    rw [Fintype.sum_prod_type, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro a _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro b _
    simp only [eisPatT1, zpow_add₀ hz1_0, zpow_add₀ hz2_0]
    ring
  have hT2 : eisFourierSum m eisPatT2 z₁ z₂ = PA * PBS := by
    unfold eisFourierSum
    rw [Fintype.sum_prod_type, Finset.sum_mul]
    apply Finset.sum_congr rfl
    intro a _
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro b _
    simp only [eisPatT2, zpow_add₀ hz1_0, zpow_add₀ hz2_0]
    ring
  have hPBS : PBS = z₁ ^ (2 * (m : ℤ) + 1) * z₂ ^ (2 * (m : ℤ) - 2) * starRingEnd ℂ PB := by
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
    rw [hperm (fun b => z₁ ^ (eisPatBStar m b).1 * z₂ ^ (eisPatBStar m b).2)]
    apply Finset.sum_congr rfl
    intro b _
    rw [eisPatBStar_rev m b, map_mul, hconj_zpow z₁ hz1_inv, hconj_zpow z₂ hz2_inv]
    rw [sub_eq_add_neg, sub_eq_add_neg, zpow_add₀ hz1_0, zpow_add₀ hz2_0]
    ring
  rw [hT1, hT2, hPBS, norm_mul, norm_mul, norm_mul, norm_mul,
    norm_zpow, norm_zpow, h1, h2, one_zpow, one_zpow, one_mul, one_mul,
    Complex.norm_conj]

/-- Rational Eisenstein coordinate conversion `(a, b) ↦ (x, s) = (a - b/2, b/2)`,
    so the Euclidean coordinates in `ℝ²` are `(x, s√3)`. -/
def eisToXS (p : ℤ × ℤ) : ℚ × ℚ :=
  ((p.1 : ℚ) - (p.2 : ℚ) / 2, (p.2 : ℚ) / 2)

/-- Exact Euclidean Frobenius norm squared `‖M_3(T)‖_F²` of the 2D third central moment tensor
    for a finite point cloud `T : Fin n → ℚ × ℚ` in `(x, s)` coordinates (`y = s√3`). -/
def eisFrobM3Sq {n : ℕ} (T : Fin n → ℚ × ℚ) : ℚ :=
  let μx : ℚ := (∑ i : Fin n, (T i).1) / (n : ℚ)
  let μs : ℚ := (∑ i : Fin n, (T i).2) / (n : ℚ)
  let m30 : ℚ := (∑ i : Fin n, ((T i).1 - μx) ^ 3) / (n : ℚ)
  let m21 : ℚ := (∑ i : Fin n, ((T i).1 - μx) ^ 2 * ((T i).2 - μs)) / (n : ℚ)
  let m12 : ℚ := (∑ i : Fin n, ((T i).1 - μx) * ((T i).2 - μs) ^ 2) / (n : ℚ)
  let m03 : ℚ := (∑ i : Fin n, ((T i).2 - μs) ^ 3) / (n : ℚ)
  m30 ^ 2 + 9 * m21 ^ 2 + 27 * m12 ^ 2 + 27 * m03 ^ 2

/-- Index `Fin 9` enumeration of `T_1^(m)` in `(x, s)` coordinates. -/
def eisPatT1XS (m : ℚ) : Fin 9 → ℚ × ℚ :=
  ![(0, 0), (1, 0), (3, 1),
    ((m + 1) / 2, (m - 1) / 2), ((m + 3) / 2, (m - 1) / 2), ((m + 7) / 2, (m + 1) / 2),
    (m + 2, m - 1), (m + 3, m - 1), (m + 5, m)]

/-- Index `Fin 9` enumeration of `T_2^(m)` in `(x, s)` coordinates. -/
def eisPatT2XS (m : ℚ) : Fin 9 → ℚ × ℚ :=
  ![(0, 0), (1, 0), (3, 1),
    ((m + 3) / 2, (m - 1) / 2), ((m + 5) / 2, (m - 1) / 2), ((m + 9) / 2, (m + 1) / 2),
    (m + 2, m - 1), (m + 3, m - 1), (m + 5, m)]

/-- Consistency check: `eisPatT1XS` matches `eisToXS ∘ eisPatT1` on all 9 points. -/
theorem eisPatT1XS_matches (m : ℤ) (a b : Fin 3) :
    eisToXS (eisPatT1 m (a, b)) = eisPatT1XS (m : ℚ) ⟨3 * b.1 + a.1, by omega⟩ := by
  fin_cases a <;> fin_cases b
  · change eisToXS (0 + 0, 0 + 0) = (0, 0)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (0 + m, 0 + (m - 1)) = (((m : ℚ) + 1) / 2, ((m : ℚ) - 1) / 2)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (0 + (2 * m + 1), 0 + (2 * m - 2)) = ((m : ℚ) + 2, (m : ℚ) - 1)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (1 + 0, 0 + 0) = (1, 0)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (1 + m, 0 + (m - 1)) = (((m : ℚ) + 3) / 2, ((m : ℚ) - 1) / 2)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (1 + (2 * m + 1), 0 + (2 * m - 2)) = ((m : ℚ) + 3, (m : ℚ) - 1)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (4 + 0, 2 + 0) = (3, 1)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (4 + m, 2 + (m - 1)) = (((m : ℚ) + 7) / 2, ((m : ℚ) + 1) / 2)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (4 + (2 * m + 1), 2 + (2 * m - 2)) = ((m : ℚ) + 5, (m : ℚ))
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring

/-- Consistency check: `eisPatT2XS` matches `eisToXS ∘ eisPatT2` on all 9 points. -/
theorem eisPatT2XS_matches (m : ℤ) (a b : Fin 3) :
    eisToXS (eisPatT2 m (a, b)) = eisPatT2XS (m : ℚ) ⟨3 * b.1 + a.1, by omega⟩ := by
  fin_cases a <;> fin_cases b
  · change eisToXS (0 + 0, 0 + 0) = (0, 0)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (0 + (m + 1), 0 + (m - 1)) = (((m : ℚ) + 3) / 2, ((m : ℚ) - 1) / 2)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (0 + (2 * m + 1), 0 + (2 * m - 2)) = ((m : ℚ) + 2, (m : ℚ) - 1)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (1 + 0, 0 + 0) = (1, 0)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (1 + (m + 1), 0 + (m - 1)) = (((m : ℚ) + 5) / 2, ((m : ℚ) - 1) / 2)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (1 + (2 * m + 1), 0 + (2 * m - 2)) = ((m : ℚ) + 3, (m : ℚ) - 1)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (4 + 0, 2 + 0) = (3, 1)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (4 + (m + 1), 2 + (m - 1)) = (((m : ℚ) + 9) / 2, ((m : ℚ) + 1) / 2)
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring
  · change eisToXS (4 + (2 * m + 1), 2 + (2 * m - 2)) = ((m : ℚ) + 5, (m : ℚ))
    simp only [eisToXS, Prod.mk.injEq]; push_cast; constructor <;> ring

/-- Helper: exact third central moment components of `T_1^(m)`. -/
private theorem eisPatT1XS_moments (m : ℚ) :
    let T := eisPatT1XS m
    let μx : ℚ := (∑ i : Fin 9, (T i).1) / 9
    let μs : ℚ := (∑ i : Fin 9, (T i).2) / 9
    (∑ i : Fin 9, ((T i).1 - μx) ^ 3) / 9 = (9 * m ^ 2 + 36 * m + 115) / 108 ∧
    (∑ i : Fin 9, ((T i).1 - μx) ^ 2 * ((T i).2 - μs)) / 9 =
      (3 * m ^ 2 + 3 * m + 16) / 54 ∧
    (∑ i : Fin 9, ((T i).1 - μx) * ((T i).2 - μs) ^ 2) / 9 =
      (3 * m ^ 2 - 6 * m + 23) / 108 ∧
    (∑ i : Fin 9, ((T i).2 - μs) ^ 3) / 9 = 2 / 27 := by
  dsimp only
  have hμx : (∑ i : Fin 9, (eisPatT1XS m i).1) / 9 = (3 * m + 13) / 6 := by
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, eisPatT1XS, Matrix.cons_val_zero,
      Matrix.cons_val_succ, add_zero]
    ring
  have hμs : (∑ i : Fin 9, (eisPatT1XS m i).2) / 9 = (3 * m - 1) / 6 := by
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, eisPatT1XS, Matrix.cons_val_zero,
      Matrix.cons_val_succ, add_zero]
    ring
  rw [hμx, hμs]
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    (simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, eisPatT1XS, Matrix.cons_val_zero,
      Matrix.cons_val_succ, add_zero]; ring)

/-- Helper: exact third central moment components of `T_2^(m)`. -/
private theorem eisPatT2XS_moments (m : ℚ) :
    let T := eisPatT2XS m
    let μx : ℚ := (∑ i : Fin 9, (T i).1) / 9
    let μs : ℚ := (∑ i : Fin 9, (T i).2) / 9
    (∑ i : Fin 9, ((T i).1 - μx) ^ 3) / 9 = -(9 * m ^ 2 + 36 * m - 45) / 108 ∧
    (∑ i : Fin 9, ((T i).1 - μx) ^ 2 * ((T i).2 - μs)) / 9 =
      -(3 * m ^ 2 + 3 * m - 28) / 54 ∧
    (∑ i : Fin 9, ((T i).1 - μx) * ((T i).2 - μs) ^ 2) / 9 =
      -(3 * m ^ 2 - 6 * m - 17) / 108 ∧
    (∑ i : Fin 9, ((T i).2 - μs) ^ 3) / 9 = 2 / 27 := by
  dsimp only
  have hμx : (∑ i : Fin 9, (eisPatT2XS m i).1) / 9 = (3 * m + 15) / 6 := by
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, eisPatT2XS, Matrix.cons_val_zero,
      Matrix.cons_val_succ, add_zero]
    ring
  have hμs : (∑ i : Fin 9, (eisPatT2XS m i).2) / 9 = (3 * m - 1) / 6 := by
    simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, eisPatT2XS, Matrix.cons_val_zero,
      Matrix.cons_val_succ, add_zero]
    ring
  rw [hμx, hμs]
  refine ⟨?_, ?_, ?_, ?_⟩ <;>
    (simp only [Fin.sum_univ_succ, Fin.sum_univ_zero, eisPatT2XS, Matrix.cons_val_zero,
      Matrix.cons_val_succ, add_zero]; ring)

/-- **Exact Closed-Form 2D Frobenius Third-Central-Moment Gap:**
    `‖M_3(T_1^(m))‖_F² - ‖M_3(T_2^(m))‖_F² = (1179 m² + 504 m - 83) / 729` for ALL `m ∈ ℚ`! -/
theorem eisPat_frobM3Sq_gap (m : ℚ) :
    eisFrobM3Sq (eisPatT1XS m) - eisFrobM3Sq (eisPatT2XS m) =
      (1179 * m ^ 2 + 504 * m - 83) / 729 := by
  obtain ⟨h1a, h1b, h1c, h1d⟩ := eisPatT1XS_moments m
  obtain ⟨h2a, h2b, h2c, h2d⟩ := eisPatT2XS_moments m
  unfold eisFrobM3Sq
  simp only [Nat.cast_ofNat]
  rw [h1a, h1b, h1c, h1d, h2a, h2b, h2c, h2d]
  ring

/-- Strict positivity of the Frobenius third-moment gap for ALL `m ≥ 1` (hence all `m ≥ 4`). -/
theorem eisPat_frobM3Sq_gap_pos (m : ℤ) (hm : 1 ≤ m) :
    0 < eisFrobM3Sq (eisPatT1XS (m : ℚ)) - eisFrobM3Sq (eisPatT2XS (m : ℚ)) := by
  rw [eisPat_frobM3Sq_gap]
  have hmQ : (1 : ℚ) ≤ (m : ℚ) := by exact_mod_cast hm
  nlinarith

/-- Flagship `m = 4` exact rational Frobenius third-moment invariants:
    `‖M_3(T_1^(4))‖_F² = 107929 / 2916`, `‖M_3(T_2^(4))‖_F² = 2749 / 324`, gap `20797 / 729`. -/
theorem eisPat_flagship_m4_invariants :
    eisFrobM3Sq (eisPatT1XS 4) = 107929 / 2916 ∧
    eisFrobM3Sq (eisPatT2XS 4) = 2749 / 324 ∧
    eisFrobM3Sq (eisPatT1XS 4) - eisFrobM3Sq (eisPatT2XS 4) = 20797 / 729 := by
  obtain ⟨h1a, h1b, h1c, h1d⟩ := eisPatT1XS_moments 4
  obtain ⟨h2a, h2b, h2c, h2d⟩ := eisPatT2XS_moments 4
  unfold eisFrobM3Sq
  simp only [Nat.cast_ofNat]
  rw [h1a, h1b, h1c, h1d, h2a, h2b, h2c, h2d]
  norm_num

/-- **Euclidean `O(2)` Invariance of the 2D Symmetric 3-Tensor Frobenius Norm Squared:**
    For ANY real orthogonal matrix `Q = !![c₁, c₂; s₁, s₂]` (`Q^T Q = I_2`), the Frobenius norm
    squared `T_30² + 3 T_21² + 3 T_12² + T_03²` of the rotated 3rd tensor is IDENTICALLY
    preserved! -/
theorem sym3Tensor_frobSq_orthogonal_invariant (c₁ c₂ s₁ s₂ t30 t21 t12 t03 : ℝ)
    (hcol1 : c₁ ^ 2 + s₁ ^ 2 = 1) (hcol2 : c₂ ^ 2 + s₂ ^ 2 = 1)
    (horth : c₁ * c₂ + s₁ * s₂ = 0) :
    let u30 := c₁ ^ 3 * t30 + 3 * c₁ ^ 2 * c₂ * t21 + 3 * c₁ * c₂ ^ 2 * t12 + c₂ ^ 3 * t03
    let u21 := c₁ ^ 2 * s₁ * t30 + (2 * c₁ * c₂ * s₁ + c₁ ^ 2 * s₂) * t21 +
      (c₂ ^ 2 * s₁ + 2 * c₁ * c₂ * s₂) * t12 + c₂ ^ 2 * s₂ * t03
    let u12 := c₁ * s₁ ^ 2 * t30 + (c₂ * s₁ ^ 2 + 2 * c₁ * s₁ * s₂) * t21 +
      (2 * c₂ * s₁ * s₂ + c₁ * s₂ ^ 2) * t12 + c₂ * s₂ ^ 2 * t03
    let u03 := s₁ ^ 3 * t30 + 3 * s₁ ^ 2 * s₂ * t21 + 3 * s₁ * s₂ ^ 2 * t12 + s₂ ^ 3 * t03
    u30 ^ 2 + 3 * u21 ^ 2 + 3 * u12 ^ 2 + u03 ^ 2 =
      t30 ^ 2 + 3 * t21 ^ 2 + 3 * t12 ^ 2 + t03 ^ 2 := by
  dsimp only
  have hdet_sq : (c₁ * s₂ - s₁ * c₂) ^ 2 = 1 := by
    calc
      (c₁ * s₂ - s₁ * c₂) ^ 2 = (c₁ ^ 2 + s₁ ^ 2) * (c₂ ^ 2 + s₂ ^ 2) -
          (c₁ * c₂ + s₁ * s₂) ^ 2 := by ring
      _ = 1 * 1 - 0 ^ 2 := by rw [hcol1, hcol2, horth]
      _ = 1 := by norm_num
  have hdet : c₁ * s₂ - s₁ * c₂ = 1 ∨ c₁ * s₂ - s₁ * c₂ = -1 := sq_eq_one_iff.mp hdet_sq
  have hunit : (c₁ ^ 2 + s₁ ^ 2) ^ 3 = 1 := by rw [hcol1, one_pow]
  rcases hdet with hd | hd
  · have hc2 : c₂ = -s₁ := by
      linear_combination -c₂ * hcol1 + c₁ * horth - s₁ * hd
    have hs2 : s₂ = c₁ := by
      linear_combination -s₂ * hcol1 + s₁ * horth + c₁ * hd
    rw [hc2, hs2]
    linear_combination (t30 ^ 2 + 3 * t21 ^ 2 + 3 * t12 ^ 2 + t03 ^ 2) * hunit
  · have hc2 : c₂ = s₁ := by
      linear_combination -c₂ * hcol1 + c₁ * horth - s₁ * hd
    have hs2 : s₂ = -c₁ := by
      linear_combination -s₂ * hcol1 + s₁ * horth + c₁ * hd
    rw [hc2, hs2]
    linear_combination (t30 ^ 2 + 3 * t21 ^ 2 + 3 * t12 ^ 2 + t03 ^ 2) * hunit

end EisensteinHotels

/-! ==========================================================================
    PART II — Curved `s = -2` Contaminant Elimination, Zudilin Cubic
    Self-Cancellation, Penrose `H_5` Mod-5 Hasse–Witt Trichotomy, &
    Wilson–Hasse–Cartier Katz `p`-Curvature Algebra
    ========================================================================== -/

/-! ### II.1 Curved `s = -2` Symmetric Tensor Square `K_n(α, β)` & Saddle `t_* = 2 - √3` -/

section CurvedCatalanSaddle

/-- Odd denominator shift `m_j = 2 α n + 2 j + 1` in the curved `s = -2` integral `K_n(α, β)`. -/
def curvedShift (α n j : ℕ) : ℕ :=
  2 * α * n + 2 * j + 1

/-- Every pole shift `m_j` is odd (eliminating `π²` and `ln 2` automatically). -/
theorem curvedShift_odd (α n j : ℕ) : Odd (curvedShift α n j) :=
  ⟨α * n + j, by unfold curvedShift; ring⟩

/-- Exact reflection symmetry `m_j + m_{βn - j} = 2 (e + 1)` where `e = (2α + β) n`. -/
theorem curvedShift_reflection (α β n j : ℕ) (hj : j ≤ β * n) :
    curvedShift α n j + curvedShift α n (β * n - j) = 2 * ((2 * α + β) * n + 1) := by
  unfold curvedShift
  have hdist : (2 * α + β) * n = 2 * α * n + β * n := by ring
  rw [hdist]
  omega

/-- Exact `π / 4`-coefficient pairing factor `1 - (-1)^(2(α + β)n) = 0`. -/
theorem curved_pi_pairing_zero (α β n : ℕ) :
    (1 : ℤ) - (-1 : ℤ) ^ (2 * (α + β) * n) = 0 := by
  have hpow : (-1 : ℤ) ^ (2 * (α + β) * n) = ((-1 : ℤ) ^ 2) ^ ((α + β) * n) := by
    rw [← pow_mul]
    congr 1
    ring
  rw [hpow]
  norm_num

/-- Exact Catalan `G`-coefficient pairing factor `1 + (-1)^(2(α + β)n) = 2`. -/
theorem curved_catalan_pairing_two (α β n : ℕ) :
    (1 : ℤ) + (-1 : ℤ) ^ (2 * (α + β) * n) = 2 := by
  have hpow : (-1 : ℤ) ^ (2 * (α + β) * n) = ((-1 : ℤ) ^ 2) ^ ((α + β) * n) := by
    rw [← pow_mul]
    congr 1
    ring
  rw [hpow]
  norm_num

/-- **Exact `π / 4`-Coefficient Vanishing on `K_n(α, β)`:**
    Whenever `B_{βn - j} = -(-1)^e B_j` with `e = (2α + β) n`, the alternating `π/4` residue sum
    `∑_{j=0}^{βn} (-1)^(αn + j) B_j` vanishes identically! -/
theorem curved_pi_residue_sum_zero (α β n : ℕ) (B : ℕ → ℚ)
    (hB : ∀ j ≤ β * n, B (β * n - j) = -((-1 : ℚ) ^ ((2 * α + β) * n) * B j)) :
    ∑ j ∈ Finset.range (β * n + 1), (-1 : ℚ) ^ (α * n + j) * B j = 0 := by
  set S := ∑ j ∈ Finset.range (β * n + 1), (-1 : ℚ) ^ (α * n + j) * B j
  have hrev : S = ∑ j ∈ Finset.range (β * n + 1),
      (-1 : ℚ) ^ (α * n + (β * n - j)) * B (β * n - j) := by
    dsimp only [S]
    exact (Finset.sum_range_reflect (fun j => (-1 : ℚ) ^ (α * n + j) * B j) (β * n + 1)).symm
  have hneg : S = -S := by
    calc
      S = ∑ j ∈ Finset.range (β * n + 1),
            (-1 : ℚ) ^ (α * n + (β * n - j)) * B (β * n - j) := hrev
      _ = ∑ j ∈ Finset.range (β * n + 1), -((-1 : ℚ) ^ (α * n + j) * B j) := by
            apply Finset.sum_congr rfl
            intro j hj
            have hjle : j ≤ β * n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hj)
            rw [hB j hjle]
            have hsign : (-1 : ℚ) ^ (α * n + (β * n - j)) * (-1 : ℚ) ^ ((2 * α + β) * n) =
                (-1 : ℚ) ^ (α * n + j) := by
              have hdist : (2 * α + β) * n = 2 * (α * n) + β * n := by ring
              have hexp : α * n + (β * n - j) + (2 * α + β) * n =
                  (α * n + j) + 2 * (α * n + β * n - j) := by rw [hdist]; omega
              rw [← pow_add, hexp, pow_add, pow_mul]
              norm_num
            calc
              (-1 : ℚ) ^ (α * n + (β * n - j)) * -((-1 : ℚ) ^ ((2 * α + β) * n) * B j)
                = -(((-1 : ℚ) ^ (α * n + (β * n - j)) * (-1 : ℚ) ^ ((2 * α + β) * n)) * B j) := by
                    ring
              _ = -((-1 : ℚ) ^ (α * n + j) * B j) := by rw [hsign]
      _ = -S := by rw [Finset.sum_neg_distrib]
  linarith

/-- Exact algebraic saddle `t_* = 2 - √3` of `K_n(1, 2)`. -/
noncomputable def saddleTStar : ℝ :=
  2 - Real.sqrt 3

/-- Positivity `0 < t_* < 1`. -/
theorem saddleTStar_bounds : 0 < saddleTStar ∧ saddleTStar < 1 := by
  unfold saddleTStar
  have h1 : (1 : ℝ) < Real.sqrt 3 := by
    rw [← Real.sqrt_one]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  have h2 : Real.sqrt 3 < 2 := by
    have h4 : Real.sqrt 4 = 2 := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [← h4]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  constructor <;> linarith

/-- Quadratic minimal equation `t_*^2 - 4 t_* + 1 = 0`. -/
theorem saddleTStar_quad : saddleTStar ^ 2 - 4 * saddleTStar + 1 = 0 := by
  unfold saddleTStar
  have hsq : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  nlinarith

/-- Exact algebraic saddle value `t_*^2 (1 - t_*)^4 / (1 + t_*^2)^4 = 1 / 64` in `ℝ`. -/
theorem saddleTStar_val_eq_one_sixtyfourth :
    saddleTStar ^ 2 * (1 - saddleTStar) ^ 4 / (1 + saddleTStar ^ 2) ^ 4 = (1 : ℝ) / 64 := by
  have hq := saddleTStar_quad
  have hpos := saddleTStar_bounds.1
  have h1 : 1 + saddleTStar ^ 2 = 4 * saddleTStar := by linarith
  have h2 : (1 - saddleTStar) ^ 2 = 2 * saddleTStar := by nlinarith
  have h4 : (1 - saddleTStar) ^ 4 = 4 * saddleTStar ^ 2 := by
    calc
      (1 - saddleTStar) ^ 4 = ((1 - saddleTStar) ^ 2) ^ 2 := by ring
      _ = (2 * saddleTStar) ^ 2 := by rw [h2]
      _ = 4 * saddleTStar ^ 2 := by ring
  rw [h1, h4]
  have hne : saddleTStar ≠ 0 := ne_of_gt hpos
  field_simp [hne]
  ring

/-- Global optimality of `t_* = 2 - √3`: `t^2 (1 - t)^4 / (1 + t^2)^4 ≤ 1 / 64` for all `t ≥ 0`. -/
theorem curved_saddle_global_max (t : ℝ) (ht : 0 ≤ t) :
    t ^ 2 * (1 - t) ^ 4 / (1 + t ^ 2) ^ 4 ≤ (1 : ℝ) / 64 := by
  have hden : (0 : ℝ) < (1 + t ^ 2) ^ 4 := by positivity
  rw [div_le_iff₀ hden]
  have hident : (1 + t ^ 2) ^ 4 - 64 * t ^ 2 * (1 - t) ^ 4 =
      (t ^ 2 - 4 * t + 1) ^ 2 * ((1 + t ^ 2) ^ 2 + 8 * t * (1 - t) ^ 2) := by
    ring
  have hnonneg : 0 ≤ (t ^ 2 - 4 * t + 1) ^ 2 * ((1 + t ^ 2) ^ 2 + 8 * t * (1 - t) ^ 2) := by
    positivity
  linarith

end CurvedCatalanSaddle

/-! ### II.2 Zudilin `(3; 1, 1, 1, 1)` Reflection Symmetry & Cubic Self-Cancellation -/

section ZudilinCancellation

/-- **General Even-Sum Alternating Antisymmetric Vanishing Lemma:**
    If `a + b` is even and `C (a + b - j) = -C j` on `[a, b]`, then
    `∑_{j=a}^b (-1)^j C_j = 0`. -/
theorem alternating_antisymm_Icc_sum_zero (a b : ℕ) (heven : Even (a + b)) (C : ℕ → ℚ)
    (hC : ∀ j ∈ Finset.Icc a b, C (a + b - j) = -C j) :
    ∑ j ∈ Finset.Icc a b, (-1 : ℚ) ^ j * C j = 0 := by
  set S := ∑ j ∈ Finset.Icc a b, (-1 : ℚ) ^ j * C j
  have hbij : S = ∑ j ∈ Finset.Icc a b, (-1 : ℚ) ^ (a + b - j) * C (a + b - j) := by
    dsimp only [S]
    symm
    apply Finset.sum_nbij (fun j => a + b - j)
    · intro j hj
      rw [Finset.mem_Icc] at hj ⊢
      omega
    · intro x hx y hy hxy
      rw [Finset.mem_coe, Finset.mem_Icc] at hx hy
      dsimp only at hxy
      omega
    · intro y hy
      rw [Finset.mem_coe, Finset.mem_Icc] at hy
      refine ⟨a + b - y, Finset.mem_coe.mpr (Finset.mem_Icc.mpr (by omega)), ?_⟩
      dsimp only
      omega
    · intro _ _
      rfl
  obtain ⟨r, hr⟩ := heven
  have hneg : S = -S := by
    calc
      S = ∑ j ∈ Finset.Icc a b, (-1 : ℚ) ^ (a + b - j) * C (a + b - j) := hbij
      _ = ∑ j ∈ Finset.Icc a b, -((-1 : ℚ) ^ j * C j) := by
            apply Finset.sum_congr rfl
            intro j hj
            have hjI : a ≤ j ∧ j ≤ b := Finset.mem_Icc.mp hj
            rw [hC j hj]
            have hsign : (-1 : ℚ) ^ (a + b - j) = (-1 : ℚ) ^ j := by
              have hexp : a + b - j + j = 2 * r := by omega
              have hmul : (-1 : ℚ) ^ (a + b - j) * (-1 : ℚ) ^ j = 1 := by
                rw [← pow_add, hexp, pow_mul]
                norm_num
              have hsq : (-1 : ℚ) ^ j * (-1 : ℚ) ^ j = 1 := by
                rw [← pow_add, ← two_mul, pow_mul]
                norm_num
              calc
                (-1 : ℚ) ^ (a + b - j)
                  = (-1 : ℚ) ^ (a + b - j) * ((-1 : ℚ) ^ j * (-1 : ℚ) ^ j) := by
                      rw [hsq, mul_one]
                _ = ((-1 : ℚ) ^ (a + b - j) * (-1 : ℚ) ^ j) * (-1 : ℚ) ^ j := by ring
                _ = (-1 : ℚ) ^ j := by rw [hmul, one_mul]
            rw [hsign]
            ring
      _ = -S := by rw [Finset.sum_neg_distrib]
  linarith

/-- **Zudilin `(h₀; ...)` Full-Range Reflection Vanishing (`β(3) = π³/32` & `β(1) = π/4`):**
    Whenever `h₀ * n` is even and `C_{h₀n - j} = -C_j`, `∑_{j=0}^{h₀n} (-1)^j C_j = 0`. -/
theorem zudilin_full_reflection_vanishing (h0 n : ℕ) (heven : Even (h0 * n)) (C : ℕ → ℚ)
    (hC : ∀ j ≤ h0 * n, C (h0 * n - j) = -C j) :
    ∑ j ∈ Finset.Icc 0 (h0 * n), (-1 : ℚ) ^ j * C j = 0 := by
  apply alternating_antisymm_Icc_sum_zero 0 (h0 * n) (by simpa only [zero_add] using heven) C
  intro j hj
  rw [zero_add]
  exact hC j (Finset.mem_Icc.mp hj).2

/-- **Zudilin `(3; 1, 1, 1, 1)` Cubic-Pole Sum Vanishing:**
    For every even `n`, if `C_{3n - j} = -C_j` on `[n, 2n]`, then
    `∑_{j=n}^{2n} (-1)^j C_j = 0`. -/
theorem zudilin_cubic_pole_sum_zero (n : ℕ) (heven : Even n) (C : ℕ → ℚ)
    (hC : ∀ j ∈ Finset.Icc n (2 * n), C (3 * n - j) = -C j) :
    ∑ j ∈ Finset.Icc n (2 * n), (-1 : ℚ) ^ j * C j = 0 := by
  have hev3 : Even (n + 2 * n) := by
    obtain ⟨r, hr⟩ := heven
    exact ⟨3 * r, by omega⟩
  apply alternating_antisymm_Icc_sum_zero n (2 * n) hev3 C
  intro j hj
  have h3 : n + 2 * n = 3 * n := by ring
  rw [h3]
  exact hC j hj

/-- **Exact Cubic-to-Square (`3 → 2`) Self-Cancellation Theorem:**
    For every even `n`, every index `t < n` occurs inside EVERY truncated odd cubic harmonic sum
    `h_3(j) = ∑_{u < j} (-1)^u / (2u + 1)^3` (`n ≤ j ≤ 2n`), so the total weight on
    `(2t + 1)^{-3}` vanishes identically, leaving only terms with `u ≥ n`! -/
theorem zudilin_cubic_to_square_self_cancellation (n : ℕ) (heven : Even n) (C : ℕ → ℚ)
    (hC : ∀ j ∈ Finset.Icc n (2 * n), C (3 * n - j) = -C j) :
    ∑ j ∈ Finset.Icc n (2 * n),
        (-1 : ℚ) ^ j * C j *
          (∑ u ∈ Finset.range j, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) =
    ∑ j ∈ Finset.Icc n (2 * n),
        (-1 : ℚ) ^ j * C j *
          (∑ u ∈ Finset.Ico n j, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) := by
  have hsplit : ∀ j ∈ Finset.Icc n (2 * n),
      (∑ u ∈ Finset.range j, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) =
      (∑ u ∈ Finset.range n, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) +
      (∑ u ∈ Finset.Ico n j, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) := by
    intro j hj
    have hnj : n ≤ j := (Finset.mem_Icc.mp hj).1
    have h1 := Finset.sum_Ico_consecutive
      (f := fun u => (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) (Nat.zero_le n) hnj
    simpa only [Nat.Ico_zero_eq_range] using h1.symm
  have hcongr : ∑ j ∈ Finset.Icc n (2 * n),
        (-1 : ℚ) ^ j * C j *
          (∑ u ∈ Finset.range j, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) =
      (∑ j ∈ Finset.Icc n (2 * n), (-1 : ℚ) ^ j * C j) *
        (∑ u ∈ Finset.range n, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) +
      ∑ j ∈ Finset.Icc n (2 * n),
        (-1 : ℚ) ^ j * C j *
          (∑ u ∈ Finset.Ico n j, (-1 : ℚ) ^ u / ((2 * u + 1 : ℕ) : ℚ) ^ 3) := by
    rw [Finset.sum_mul, ← Finset.sum_add_distrib]
    apply Finset.sum_congr rfl
    intro j hj
    rw [hsplit j hj]
    ring
  rw [hcongr, zudilin_cubic_pole_sum_zero n heven C hC, zero_mul, zero_add]

end ZudilinCancellation

/-! ### II.3 `s = -5` Penrose `H_5 : y^2 = x^5 + 4` Exact Mod-5 Hasse–Witt Trichotomy -/

section PenroseHasseWitt

/-- Exact `2 × 2` Hasse–Witt support `{(i, j) ∈ {1, 2}² | 5 ∣ (p * i - j)}` for `H_5`,
    indexed via `Fin 2` (`0 ↦ 1`, `1 ↦ 2`). -/
def penroseHWSupport (p : ℕ) : Finset (Fin 2 × Fin 2) :=
  Finset.univ.filter (fun ij => (5 : ℤ) ∣ (p : ℤ) * ((ij.1.1 + 1 : ℕ) : ℤ) - ((ij.2.1 + 1 : ℕ) : ℤ))

/-- Helper: `5 ∣ (p * i - j)` in `ℤ` depends only on `p % 5`. -/
private theorem dvd_five_sub_iff_mod (p : ℕ) (i j : ℕ) :
    ((5 : ℤ) ∣ (p : ℤ) * (i : ℤ) - (j : ℤ)) ↔
      ((p % 5 : ℕ) * i : ℤ) % 5 = (j : ℤ) % 5 := by
  have hp : (p : ℤ) = 5 * ((p / 5 : ℕ) : ℤ) + ((p % 5 : ℕ) : ℤ) := by
    have := Nat.div_add_mod p 5
    omega
  have hmul : (p : ℤ) * (i : ℤ) =
      5 * (((p / 5 : ℕ) : ℤ) * (i : ℤ)) + ((p % 5 : ℕ) : ℤ) * (i : ℤ) := by
    rw [hp]
    ring
  rw [hmul]
  constructor
  · intro ⟨k, hk⟩
    omega
  · intro h
    refine ⟨((p / 5 : ℕ) : ℤ) * (i : ℤ) + (((p % 5 : ℕ) : ℤ) * (i : ℤ) - (j : ℤ)) / 5, ?_⟩
    omega

/-- **`p ≡ 1 (mod 5)` (Ordinary, `p`-rank 2):** Support is diagonal `{(1,1), (2,2)}`. -/
theorem penroseHW_mod5_eq_one (p : ℕ) (hp : p % 5 = 1) :
    penroseHWSupport p = {(0, 0), (1, 1)} := by
  ext ⟨i, j⟩
  simp only [penroseHWSupport, Finset.mem_filter, Finset.mem_univ, true_and,
    Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq]
  rw [dvd_five_sub_iff_mod, hp]
  fin_cases i <;> fin_cases j <;> decide

/-- **`p ≡ 2 (mod 5)` (Supersingular, `a = 1`, strictly upper-triangular):**
    Support is `{(1, 2)}`. -/
theorem penroseHW_mod5_eq_two (p : ℕ) (hp : p % 5 = 2) :
    penroseHWSupport p = {(0, 1)} := by
  ext ⟨i, j⟩
  simp only [penroseHWSupport, Finset.mem_filter, Finset.mem_univ, true_and,
    Finset.mem_singleton, Prod.mk.injEq]
  rw [dvd_five_sub_iff_mod, hp]
  fin_cases i <;> fin_cases j <;> decide

/-- **`p ≡ 3 (mod 5)` (Supersingular, `a = 1`, strictly lower-triangular):**
    Support is `{(2, 1)}`. -/
theorem penroseHW_mod5_eq_three (p : ℕ) (hp : p % 5 = 3) :
    penroseHWSupport p = {(1, 0)} := by
  ext ⟨i, j⟩
  simp only [penroseHWSupport, Finset.mem_filter, Finset.mem_univ, true_and,
    Finset.mem_singleton, Prod.mk.injEq]
  rw [dvd_five_sub_iff_mod, hp]
  fin_cases i <;> fin_cases j <;> decide

/-- **`p ≡ 4 (mod 5)` (Superspecial, `a = 2`):** Support is empty `∅`. -/
theorem penroseHW_mod5_eq_four (p : ℕ) (hp : p % 5 = 4) :
    penroseHWSupport p = ∅ := by
  ext ⟨i, j⟩
  simp only [penroseHWSupport, Finset.mem_filter, Finset.mem_univ, true_and,
    Finset.notMem_empty, iff_false]
  rw [dvd_five_sub_iff_mod, hp]
  fin_cases i <;> fin_cases j <;> decide

/-- **Complete 3-Way Mod-5 Matrix Classification for `H_5`:**
    Any `2 × 2` matrix `M` over a `CommRing R` supported on `penroseHWSupport p` (`5 ∤ p`) is:
    - diagonal with `det M = M 0 0 * M 1 1` when `p % 5 = 1`;
    - square-zero (`M^2 = 0, tr M = 0, det M = 0`) when `p % 5 = 2` or `p % 5 = 3`;
    - identically zero (`M = 0`) when `p % 5 = 4`! -/
theorem penroseHW_matrix_trichotomy {R : Type*} [CommRing R] (p : ℕ) (hp5 : ¬(5 ∣ p))
    (M : Matrix (Fin 2) (Fin 2) R)
    (hsupp : ∀ i j : Fin 2, (i, j) ∉ penroseHWSupport p → M i j = 0) :
    (p % 5 = 1 ∧ M 0 1 = 0 ∧ M 1 0 = 0 ∧ Matrix.det M = M 0 0 * M 1 1) ∨
    ((p % 5 = 2 ∨ p % 5 = 3) ∧ M ^ 2 = 0 ∧ Matrix.trace M = 0 ∧ Matrix.det M = 0) ∨
    (p % 5 = 4 ∧ M = 0) := by
  have hmod : p % 5 = 1 ∨ p % 5 = 2 ∨ p % 5 = 3 ∨ p % 5 = 4 := by
    have hlt : p % 5 < 5 := Nat.mod_lt p (by omega)
    have hne0 : p % 5 ≠ 0 := fun h0 => hp5 (Nat.dvd_of_mod_eq_zero h0)
    omega
  rcases hmod with h1 | h2 | h3 | h4
  · left
    have hs := penroseHW_mod5_eq_one p h1
    have h01 : M 0 1 = 0 := hsupp 0 1 (by rw [hs]; decide)
    have h10 : M 1 0 = 0 := hsupp 1 0 (by rw [hs]; decide)
    refine ⟨h1, h01, h10, ?_⟩
    rw [Matrix.det_fin_two, h01, h10]
    ring
  · right; left
    have hs := penroseHW_mod5_eq_two p h2
    have h00 : M 0 0 = 0 := hsupp 0 0 (by rw [hs]; decide)
    have h10 : M 1 0 = 0 := hsupp 1 0 (by rw [hs]; decide)
    have h11 : M 1 1 = 0 := hsupp 1 1 (by rw [hs]; decide)
    refine ⟨Or.inl h2, ?_, ?_, ?_⟩
    · ext i j
      rw [sq, Matrix.mul_apply, Fin.sum_univ_two]
      fin_cases i <;> fin_cases j <;>
        simp only [Fin.zero_eta, Fin.mk_one, Matrix.zero_apply, h00, h10, h11] <;> ring
    · rw [Matrix.trace_fin_two, h00, h11, add_zero]
    · rw [Matrix.det_fin_two, h00, h10]
      ring
  · right; left
    have hs := penroseHW_mod5_eq_three p h3
    have h00 : M 0 0 = 0 := hsupp 0 0 (by rw [hs]; decide)
    have h01 : M 0 1 = 0 := hsupp 0 1 (by rw [hs]; decide)
    have h11 : M 1 1 = 0 := hsupp 1 1 (by rw [hs]; decide)
    refine ⟨Or.inr h3, ?_, ?_, ?_⟩
    · ext i j
      rw [sq, Matrix.mul_apply, Fin.sum_univ_two]
      fin_cases i <;> fin_cases j <;>
        simp only [Fin.zero_eta, Fin.mk_one, Matrix.zero_apply, h00, h01, h11] <;> ring
    · rw [Matrix.trace_fin_two, h00, h11, add_zero]
    · rw [Matrix.det_fin_two, h00, h01]
      ring
  · right; right
    have hs := penroseHW_mod5_eq_four p h4
    refine ⟨h4, ?_⟩
    ext i j
    exact hsupp i j (by rw [hs]; exact Finset.notMem_empty _)

/-- Every prime `p ≥ 7` satisfies `¬(5 ∣ p)`, feeding directly into the `H_5` trichotomy. -/
theorem prime_ge_seven_not_dvd_five (p : ℕ) (hp : Nat.Prime p) (h7 : 7 ≤ p) : ¬(5 ∣ p) := by
  intro hd
  rcases (Nat.dvd_prime hp).mp hd with h1 | h5 <;> omega

end PenroseHasseWitt

/-! ### II.4 Wilson–Hasse–Cartier Katz `p`-Curvature Matrix Theorem & `2 → 3` Jump -/

section KatzPCurvatureAlgebra

/-- Universal rank-1 Wilson–Hasse–Cartier Katz `p`-curvature matrix
    `c • !![-(a * b), a²; -b², a * b]` over any `CommRing R`. -/
def katzRank1 {R : Type*} [CommRing R] (c a b : R) : Matrix (Fin 2) (Fin 2) R :=
  c • !![-(a * b), a ^ 2; -(b ^ 2), a * b]

/-- Helper: canonical numeral `2 : Fin 3`. -/
private theorem fin3_mk_two : (⟨2, by omega⟩ : Fin 3) = 2 := rfl

/-- Universal nilpotency: `(katzRank1 c a b)² = 0`. -/
theorem katzRank1_sq_zero {R : Type*} [CommRing R] (c a b : R) :
    (katzRank1 c a b) ^ 2 = 0 := by
  ext i j
  rw [sq, Matrix.mul_apply, Fin.sum_univ_two]
  unfold katzRank1
  fin_cases i <;> fin_cases j <;>
    simp only [Fin.zero_eta, Fin.mk_one, Matrix.smul_apply, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.zero_apply, smul_eq_mul] <;> ring

/-- Universal trace vanishing: `tr(katzRank1 c a b) = 0`. -/
theorem katzRank1_trace_zero {R : Type*} [CommRing R] (c a b : R) :
    Matrix.trace (katzRank1 c a b) = 0 := by
  rw [Matrix.trace_fin_two]
  unfold katzRank1
  simp only [Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    smul_eq_mul]
  ring

/-- Universal determinant vanishing: `det(katzRank1 c a b) = 0`. -/
theorem katzRank1_det_zero {R : Type*} [CommRing R] (c a b : R) :
    Matrix.det (katzRank1 c a b) = 0 := by
  rw [Matrix.det_fin_two]
  unfold katzRank1
  simp only [Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one,
    smul_eq_mul]
  ring

/-- Universal kernel eigenvector: `katzRank1 c a b *ᵥ ![a, b] = 0` (`(H_p, H_p')^T ∈ ker Ψ_p`). -/
theorem katzRank1_mulVec_kernel {R : Type*} [CommRing R] (c a b : R) :
    Matrix.mulVec (katzRank1 c a b) ![a, b] = 0 := by
  ext i
  rw [Matrix.mulVec, dotProduct, Fin.sum_univ_two]
  unfold katzRank1
  fin_cases i <;>
    simp only [Fin.zero_eta, Fin.mk_one, Matrix.smul_apply, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Pi.zero_apply, smul_eq_mul] <;> ring

/-- Non-vanishing of `katzRank1 c a b` over a domain when `c ≠ 0` and `(a, b) ≠ (0, 0)`. -/
theorem katzRank1_ne_zero {R : Type*} [CommRing R] [IsDomain R] (c a b : R)
    (hc : c ≠ 0) (hab : a ≠ 0 ∨ b ≠ 0) :
    katzRank1 c a b ≠ 0 := by
  intro h0
  rcases hab with ha | hb
  · have h := congrFun (congrFun h0 0) 1
    simp only [katzRank1, Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val',
      Matrix.cons_val_zero, Matrix.cons_val_fin_one, Matrix.cons_val_one,
      Matrix.zero_apply, smul_eq_mul] at h
    exact mul_ne_zero hc (pow_ne_zero 2 ha) h
  · have h := congrFun (congrFun h0 1) 0
    simp only [katzRank1, Matrix.smul_apply, Matrix.of_apply, Matrix.cons_val',
      Matrix.cons_val_zero, Matrix.cons_val_fin_one, Matrix.cons_val_one,
      Matrix.zero_apply, smul_eq_mul, mul_neg, neg_eq_zero] at h
    exact mul_ne_zero hc (pow_ne_zero 2 hb) h

/-- **Exact Wilson Leading Constant `+1` in `ZMod p`:**
    For every prime `p`, `-((p - 1)! : ZMod p) = 1`. -/
theorem wilson_katz_leading_const (p : ℕ) [Fact p.Prime] :
    -((Nat.factorial (p - 1) : ℕ) : ZMod p) = 1 := by
  rw [ZMod.wilsons_lemma p, neg_neg]

/-- Specialization of `katzRank1` to the Wilson constant `-(p - 1)! = 1` over `ZMod p`. -/
theorem wilson_katzRank1_eq_one (p : ℕ) [Fact p.Prime] (a b : ZMod p) :
    katzRank1 (-((Nat.factorial (p - 1) : ℕ) : ZMod p)) a b = katzRank1 1 a b := by
  rw [wilson_katz_leading_const p]

/-- Non-geometric exponential-integral `E_1` Katz `p`-curvature idempotent `!![0, u; 0, 1]`. -/
def e1Katz {R : Type*} [CommRing R] (u : R) : Matrix (Fin 2) (Fin 2) R :=
  !![0, u; 0, 1]

/-- Idempotency of `E_1` `p`-curvature: `(e1Katz u)² = e1Katz u`. -/
theorem e1Katz_sq {R : Type*} [CommRing R] (u : R) :
    (e1Katz u) ^ 2 = e1Katz u := by
  ext i j
  rw [sq, Matrix.mul_apply, Fin.sum_univ_two]
  unfold e1Katz
  fin_cases i <;> fin_cases j <;>
    simp only [Fin.zero_eta, Fin.mk_one, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one] <;> ring

/-- All positive powers of `e1Katz u` equal `e1Katz u`. -/
theorem e1Katz_pow {R : Type*} [CommRing R] (u : R) (k : ℕ) (hk : 1 ≤ k) :
    (e1Katz u) ^ k = e1Katz u := by
  induction k with
  | zero => omega
  | succ m ih =>
    cases m with
    | zero => simp only [zero_add, pow_one]
    | succ r =>
      rw [pow_succ, ih (by omega), ← sq, e1Katz_sq]

/-- Trace of `e1Katz u` equals `+1` (blocking nilpotency in every characteristic!). -/
theorem e1Katz_trace {R : Type*} [CommRing R] (u : R) :
    Matrix.trace (e1Katz u) = 1 := by
  rw [Matrix.trace_fin_two]
  unfold e1Katz
  simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_fin_one, Matrix.cons_val_one, zero_add]

/-- Determinant of `e1Katz u` equals `0`. -/
theorem e1Katz_det {R : Type*} [CommRing R] (u : R) :
    Matrix.det (e1Katz u) = 0 := by
  rw [Matrix.det_fin_two]
  unfold e1Katz
  simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_fin_one, Matrix.cons_val_one]
  ring

/-- Non-vanishing & all-powers non-nilpotency of `E_1` over any nontrivial `CommRing R`. -/
theorem e1Katz_not_nilpotent {R : Type*} [CommRing R] [Nontrivial R] (u : R)
    (k : ℕ) (hk : 1 ≤ k) :
    (e1Katz u) ^ k ≠ 0 := by
  rw [e1Katz_pow u k hk]
  intro h0
  have h11 := congrFun (congrFun h0 1) 1
  dsimp only [e1Katz, Matrix.of_apply, Matrix.vecCons, Fin.cases, Matrix.zero_apply] at h11
  exact one_ne_zero h11

/-- Exact `3 × 3` inhomogeneous Katz `p`-curvature extension matrix for forced Catalan /
    `L(2, χ_{-3})` normal functions `0 → H¹(E_t) → E_t → ℚ(-1) → 0`. -/
def katzExt3 {R : Type*} [CommRing R] (c a b w₁ w₂ : R) : Matrix (Fin 3) (Fin 3) R :=
  !![-(c * a * b), c * a ^ 2, w₁; -(c * b ^ 2), c * a * b, w₂; 0, 0, 0]

/-- Trace of the `3 × 3` inhomogeneous Katz extension vanishes identically. -/
theorem katzExt3_trace_zero {R : Type*} [CommRing R] (c a b w₁ w₂ : R) :
    Matrix.trace (katzExt3 c a b w₁ w₂) = 0 := by
  rw [Matrix.trace_fin_three]
  unfold katzExt3
  simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.head_cons, Matrix.tail_cons]
  ring

/-- Determinant of the `3 × 3` inhomogeneous Katz extension vanishes identically. -/
theorem katzExt3_det_zero {R : Type*} [CommRing R] (c a b w₁ w₂ : R) :
    Matrix.det (katzExt3 c a b w₁ w₂) = 0 := by
  rw [Matrix.det_fin_three]
  unfold katzExt3
  simp only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.head_cons, Matrix.tail_cons]
  ring

/-- Exact closed form of `(katzExt3 c a b w₁ w₂)²` isolating the Griffiths–Katz normal-function
    obstruction `a * w₂ - b * w₁`. -/
theorem katzExt3_sq_eq {R : Type*} [CommRing R] (c a b w₁ w₂ : R) :
    (katzExt3 c a b w₁ w₂) ^ 2 =
      !![0, 0, c * a * (a * w₂ - b * w₁); 0, 0, c * b * (a * w₂ - b * w₁); 0, 0, 0] := by
  ext i j
  rw [sq, Matrix.mul_apply, Fin.sum_univ_three]
  unfold katzExt3
  fin_cases i <;> fin_cases j <;>
    simp only [Fin.zero_eta, Fin.mk_one, fin3_mk_two, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons] <;> ring

/-- Universal nilpotency bound `(katzExt3 c a b w₁ w₂)³ = 0`. -/
theorem katzExt3_cube_zero {R : Type*} [CommRing R] (c a b w₁ w₂ : R) :
    (katzExt3 c a b w₁ w₂) ^ 3 = 0 := by
  rw [pow_succ, katzExt3_sq_eq]
  ext i j
  rw [Matrix.mul_apply, Fin.sum_univ_three]
  unfold katzExt3
  fin_cases i <;> fin_cases j <;>
    simp only [Fin.zero_eta, Fin.mk_one, fin3_mk_two, Matrix.of_apply,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
      Matrix.head_cons, Matrix.tail_cons, Matrix.zero_apply] <;> ring

/-- **Exact `2 → 3` Nilpotency Index Jump Characterization:**
    Over any domain `R` with `c ≠ 0` and `(a, b) ≠ (0, 0)`,
    `(katzExt3 c a b w₁ w₂)² ≠ 0 ↔ a * w₂ - b * w₁ ≠ 0` (while its cube is always `0`). -/
theorem katzExt3_nilpotency_jump_iff {R : Type*} [CommRing R] [IsDomain R]
    (c a b w₁ w₂ : R) (hc : c ≠ 0) (hab : a ≠ 0 ∨ b ≠ 0) :
    (katzExt3 c a b w₁ w₂) ^ 2 ≠ 0 ↔ a * w₂ - b * w₁ ≠ 0 := by
  rw [katzExt3_sq_eq]
  constructor
  · intro hne hzero
    apply hne
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp only [Fin.zero_eta, Fin.mk_one, fin3_mk_two, Matrix.of_apply,
        Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
        Matrix.head_cons, Matrix.tail_cons, Matrix.zero_apply, hzero, mul_zero]
  · intro hobs hzero
    rcases hab with ha | hb
    · have h02 : c * a * (a * w₂ - b * w₁) = 0 := by
        simpa only [Matrix.of_apply, Matrix.cons_val_zero, Matrix.cons_val_two,
          Matrix.head_cons, Matrix.tail_cons, Matrix.zero_apply] using
          congrFun (congrFun hzero 0) 2
      exact mul_ne_zero (mul_ne_zero hc ha) hobs h02
    · have h12 : c * b * (a * w₂ - b * w₁) = 0 := by
        have h := congrFun (congrFun hzero 1) 2
        exact h
      exact mul_ne_zero (mul_ne_zero hc hb) hobs h12

end KatzPCurvatureAlgebra

/-! ==========================================================================
    PART III — Modular Covers of `X_0(4)`, Fricke Quotients, Gaussian
    `Li_2(i)` Cubic Saddle & `3/4` Penalty, & Crystalline Frobenius
    ========================================================================== -/

/-! ### III.1 Fricke Quotients `X_0^+(4)` & `X_0^+(3)` and Exact Orbifold Maxima -/

section FrickeQuotients

/-- Fricke involution `w_4(t) = 1/16 - t` on `X_0(4)`. -/
noncomputable def frickeW4 (t : ℝ) : ℝ :=
  1 / 16 - t

/-- Fricke involution `w_3(t) = 1/27 - t` on `X_0(3)`. -/
noncomputable def frickeW3 (t : ℝ) : ℝ :=
  1 / 27 - t

/-- Fricke-invariant Hauptmodul `t_4^+(t) = t (1 - 16 t)` on `X_0^+(4) ≅ X_0(2)`. -/
def t4Plus (t : ℝ) : ℝ :=
  t * (1 - 16 * t)

/-- Fricke-invariant Hauptmodul `t_3^+(t) = t (1 - 27 t)` on `X_0^+(3)`. -/
def t3Plus (t : ℝ) : ℝ :=
  t * (1 - 27 * t)

/-- Involutivity `w_4(w_4(t)) = t`. -/
theorem frickeW4_involutive (t : ℝ) : frickeW4 (frickeW4 t) = t := by
  unfold frickeW4
  ring

/-- Involutivity `w_3(w_3(t)) = t`. -/
theorem frickeW3_involutive (t : ℝ) : frickeW3 (frickeW3 t) = t := by
  unfold frickeW3
  ring

/-- Unique fixed point `t = 1 / 32` of `w_4` (CM fiber `E_i`). -/
theorem frickeW4_fixed_iff (t : ℝ) : frickeW4 t = t ↔ t = 1 / 32 := by
  unfold frickeW4
  constructor <;> intro h <;> linarith

/-- Unique fixed point `t = 1 / 54` of `w_3` (CM fiber `E_0`). -/
theorem frickeW3_fixed_iff (t : ℝ) : frickeW3 t = t ↔ t = 1 / 54 := by
  unfold frickeW3
  constructor <;> intro h <;> linarith

/-- Exact Fricke invariance `t_4^+(w_4(t)) = t_4^+(t)`. -/
theorem t4Plus_fricke_invariant (t : ℝ) : t4Plus (frickeW4 t) = t4Plus t := by
  unfold t4Plus frickeW4
  ring

/-- Exact Fricke invariance `t_3^+(w_3(t)) = t_3^+(t)`. -/
theorem t3Plus_fricke_invariant (t : ℝ) : t3Plus (frickeW3 t) = t3Plus t := by
  unfold t3Plus frickeW3
  ring

/-- Exact orbifold fixed values `t_4^+(1/32) = 1/64` and `t_3^+(1/54) = 1/108`. -/
theorem t4Plus_t3Plus_fixed_values :
    t4Plus (1 / 32) = 1 / 64 ∧ t3Plus (1 / 54) = 1 / 108 := by
  unfold t4Plus t3Plus
  norm_num

/-- Global real maximum `t_4^+(t) ≤ 1 / 64` for all `t ∈ ℝ` (attained iff `t = 1 / 32`). -/
theorem t4Plus_le_max (t : ℝ) : t4Plus t ≤ 1 / 64 := by
  unfold t4Plus
  have hsq : 0 ≤ (1 - 32 * t) ^ 2 := sq_nonneg _
  linarith

/-- Global real maximum `t_3^+(t) ≤ 1 / 108` for all `t ∈ ℝ` (attained iff `t = 1 / 54`). -/
theorem t3Plus_le_max (t : ℝ) : t3Plus t ≤ 1 / 108 := by
  unfold t3Plus
  have hsq : 0 ≤ (1 - 54 * t) ^ 2 := sq_nonneg _
  linarith

/-- Strict attainment characterizations for `t_4^+` and `t_3^+`. -/
theorem t4Plus_t3Plus_eq_max_iff (t : ℝ) :
    (t4Plus t = 1 / 64 ↔ t = 1 / 32) ∧ (t3Plus t = 1 / 108 ↔ t = 1 / 54) := by
  unfold t4Plus t3Plus
  constructor
  · constructor
    · intro h
      have hsq : (1 - 32 * t) ^ 2 = 0 := by linarith
      have h0 := sq_eq_zero_iff.mp hsq
      linarith
    · intro h; rw [h]; norm_num
  · constructor
    · intro h
      have hsq : (1 - 54 * t) ^ 2 = 0 := by linarith
      have h0 := sq_eq_zero_iff.mp hsq
      linarith
    · intro h; rw [h]; norm_num

/-- Normalized modular orbifold radius hierarchy `16 < 27 < 64 < 108` and Gauss quadratic
    argument identity `4 (16 t) (1 - 16 t) = 64 t_4^+(t)`. -/
theorem orbifold_radii_and_gauss_quad (t : ℝ) :
    (16 : ℕ) < 27 ∧ (27 : ℕ) < 64 ∧ (64 : ℕ) < 108 ∧
    4 * (16 * t) * (1 - 16 * t) = 64 * t4Plus t := by
  refine ⟨by norm_num, by norm_num, by norm_num, ?_⟩
  unfold t4Plus
  ring

end FrickeQuotients

/-! ### III.2 Zagier E Deck Involution `σ_E` & Exact `-1` Eigenvalue Splitting Theorem -/

section ZagierEDeckSplitting

/-- Deck involution `σ_E(t) = 1/4 - t` of the degree-2 cover `X_0(8) → X_0(4)`. -/
noncomputable def sigmaE (t : ℝ) : ℝ :=
  1 / 4 - t

/-- Degree-2 covering map `t_4 = t (1 - 4 t)` from `X_0(8)` (`t_E`) to `X_0(4)` (`t_4`). -/
def coverT4 (t : ℝ) : ℝ :=
  t * (1 - 4 * t)

/-- `σ_E`-even projection `R^+(t) = (R(t) + R(σ_E(t))) / 2`. -/
noncomputable def evenPartE (R : ℝ → ℝ) (t : ℝ) : ℝ :=
  (R t + R (sigmaE t)) / 2

/-- `σ_E`-odd projection `R^-(t) = (R(t) - R(σ_E(t))) / 2`. -/
noncomputable def oddPartE (R : ℝ → ℝ) (t : ℝ) : ℝ :=
  (R t - R (sigmaE t)) / 2

/-- Involutivity `σ_E(σ_E(t)) = t` and unique ramification fixed point `t = 1/8`. -/
theorem sigmaE_involutive_and_fixed (t : ℝ) :
    sigmaE (sigmaE t) = t ∧ (sigmaE t = t ↔ t = 1 / 8) := by
  unfold sigmaE
  refine ⟨by ring, ?_⟩
  constructor <;> intro h <;> linarith

/-- Exact deck invariance `t_4(σ_E(t)) = t_4(t)` and ramification image `t_4(1/8) = 1/16`. -/
theorem coverT4_sigmaE_invariant (t : ℝ) :
    coverT4 (sigmaE t) = coverT4 t ∧ coverT4 (1 / 8) = 1 / 16 := by
  unfold coverT4 sigmaE
  exact ⟨by ring, by norm_num⟩

/-- Exact square-root ramification identity `1 - 16 t_4(t) = (1 - 8 t)²`. -/
theorem coverT4_ramification_sq (t : ℝ) :
    1 - 16 * coverT4 t = (1 - 8 * t) ^ 2 := by
  unfold coverT4
  ring

/-- Exact `-1` oddness of the ramification factor `1 - 8 t` and Zagier E potential `32 t - 4`. -/
theorem sigmaE_factors_odd (t : ℝ) :
    1 - 8 * sigmaE t = -(1 - 8 * t) ∧ 32 * sigmaE t - 4 = -(32 * t - 4) := by
  unfold sigmaE
  constructor <;> ring

/-- Decomposition `R = R^+ + R^-` with exact `σ_E`-parities. -/
theorem evenPartE_oddPartE_props (R : ℝ → ℝ) (t : ℝ) :
    evenPartE R t + oddPartE R t = R t ∧
    evenPartE R (sigmaE t) = evenPartE R t ∧
    oddPartE R (sigmaE t) = -(oddPartE R t) := by
  have hinv := (sigmaE_involutive_and_fixed t).1
  unfold evenPartE oddPartE
  rw [hinv]
  refine ⟨by ring, by ring, by ring⟩

/-- **Exact `-1` Eigenvalue Splitting Theorem for Catalan's Forcing:**
    If an `ℝ`-linear operator `L` anticommutes with `σ_E` (`L(f ∘ σ_E) = -(L f) ∘ σ_E`) and
    `L(R) = -1` identically, then the even part `R^+` is purely homogeneous (`L(R^+) = 0`) while
    the odd part `R^-` carries 100% of Catalan's forcing (`L(R^-) = -1`)! -/
theorem sigmaE_eigenvalue_splitting (L : (ℝ → ℝ) →ₗ[ℝ] (ℝ → ℝ)) (R : ℝ → ℝ)
    (hanti : ∀ (f : ℝ → ℝ) (t : ℝ), L (fun x => f (sigmaE x)) t = -(L f (sigmaE t)))
    (hforce : ∀ t : ℝ, L R t = -1) :
    (∀ t : ℝ, L (evenPartE R) t = 0) ∧ (∀ t : ℝ, L (oddPartE R) t = -1) := by
  have heven_eq : evenPartE R = ((1 / 2 : ℝ) • (R + fun x => R (sigmaE x))) := by
    ext t
    simp only [evenPartE, Pi.smul_apply, Pi.add_apply, smul_eq_mul]
    ring
  have hodd_eq : oddPartE R = ((1 / 2 : ℝ) • (R - fun x => R (sigmaE x))) := by
    ext t
    simp only [oddPartE, Pi.smul_apply, Pi.sub_apply, smul_eq_mul]
    ring
  constructor
  · intro t
    rw [heven_eq, map_smul, map_add, Pi.smul_apply, Pi.add_apply, smul_eq_mul,
      hanti R t, hforce t, hforce (sigmaE t)]
    norm_num
  · intro t
    rw [hodd_eq, map_smul, map_sub, Pi.smul_apply, Pi.sub_apply, smul_eq_mul,
      hanti R t, hforce t, hforce (sigmaE t)]
    norm_num

end ZagierEDeckSplitting

/-! ### III.3 Unconditional Torsion-Freeness of `Γ_0(4)` in `SL_2(ℤ)` -/

section Gamma04TorsionFree

/-- For any `A ∈ Γ_0(4)` (`a d - 4 b c = 1`), `a + d ≠ 0` (no order-2 torsion). -/
theorem gamma0_4_trace_ne_zero (a b c d : ℤ) (hdet : a * d - 4 * b * c = 1) :
    a + d ≠ 0 := by
  intro h0
  have hd : d = -a := by omega
  subst hd
  have hmod : (-(a * a) - 4 * (b * c)) % 4 = 1 % 4 := by
    have heq : a * -a - 4 * b * c = -(a * a) - 4 * (b * c) := by ring
    rw [← heq, hdet]
  have ha : a % 4 = 0 ∨ a % 4 = 1 ∨ a % 4 = 2 ∨ a % 4 = 3 := by omega
  rcases ha with h | h | h | h <;>
    (have hsq : (a * a) % 4 = ((a % 4) * (a % 4)) % 4 := Int.mul_emod a a 4
     rw [h] at hsq
     omega)

/-- For any `A ∈ Γ_0(4)`, `a + d ≠ 1` (no order-3/6 torsion). -/
theorem gamma0_4_trace_ne_one (a b c d : ℤ) (hdet : a * d - 4 * b * c = 1) :
    a + d ≠ 1 := by
  intro h1
  have hd : d = 1 - a := by omega
  subst hd
  have heven : Even (a * (1 - a)) := by
    rcases Int.even_or_odd a with ⟨k, hk⟩ | ⟨k, hk⟩
    · refine ⟨k * (1 - 2 * k), ?_⟩
      rw [hk]
      ring
    · refine ⟨-k * (2 * k + 1), ?_⟩
      rw [hk]
      ring
  obtain ⟨m, hm⟩ := heven
  have h4 : 4 * b * c = 2 * (2 * b * c) := by ring
  rw [hm, h4] at hdet
  omega

/-- For any `A ∈ Γ_0(4)`, `a + d ≠ -1` (no order-3/6 torsion). -/
theorem gamma0_4_trace_ne_neg_one (a b c d : ℤ) (hdet : a * d - 4 * b * c = 1) :
    a + d ≠ -1 := by
  intro h1
  have hd : d = -1 - a := by omega
  subst hd
  have heven : Even (a * (-1 - a)) := by
    rcases Int.even_or_odd a with ⟨k, hk⟩ | ⟨k, hk⟩
    · refine ⟨k * (-1 - 2 * k), ?_⟩
      rw [hk]
      ring
    · refine ⟨-(k + 1) * (2 * k + 1), ?_⟩
      rw [hk]
      ring
  obtain ⟨m, hm⟩ := heven
  have h4 : 4 * b * c = 2 * (2 * b * c) := by ring
  rw [hm, h4] at hdet
  omega

/-- **Unconditional Torsion-Freeness of `Γ_0(4)` in `SL_2(ℤ)`:**
    Every matrix in `Γ_0(4)` has `|tr(A)| ≥ 2` (forbidding all elliptic elements!). -/
theorem gamma0_4_torsion_free (a b c d : ℤ) (hdet : a * d - 4 * b * c = 1) :
    a + d ≠ 0 ∧ a + d ≠ 1 ∧ a + d ≠ -1 ∧ 2 ≤ |a + d| := by
  have h0 := gamma0_4_trace_ne_zero a b c d hdet
  have h1 := gamma0_4_trace_ne_one a b c d hdet
  have hm1 := gamma0_4_trace_ne_neg_one a b c d hdet
  refine ⟨h0, h1, hm1, ?_⟩
  rcases le_or_gt 0 (a + d) with hpos | hneg
  · rw [abs_of_nonneg hpos]
    omega
  · rw [abs_of_neg hneg]
    omega

end Gamma04TorsionFree

/-! ### III.4 Gaussian Beukers Cubic Saddle `i t³ - 2 t + 1 = 0` & `3/4` Penalty -/

section GaussianBeukersCubic

/-- **Exact Vieta Relations for the Gaussian Beukers Cubic `i t³ - 2 t + 1 = 0`:**
    Sum of roots `= 0`, pairwise product sum `= 2i`, product of roots `= i`. -/
theorem gaussian_cubic_vieta (t₁ t₂ t₃ : ℂ)
    (hfac : ∀ t : ℂ, Complex.I * t ^ 3 - 2 * t + 1 =
      Complex.I * (t - t₁) * (t - t₂) * (t - t₃)) :
    t₁ + t₂ + t₃ = 0 ∧
    t₁ * t₂ + t₂ * t₃ + t₃ * t₁ = 2 * Complex.I ∧
    t₁ * t₂ * t₃ = Complex.I := by
  have h0 := hfac 0
  have h1 := hfac 1
  have hm1 := hfac (-1)
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  have he3 : t₁ * t₂ * t₃ = Complex.I := by
    have hmul : -Complex.I * (t₁ * t₂ * t₃) = 1 := by linear_combination -h0
    linear_combination Complex.I * hmul + (t₁ * t₂ * t₃) * hI2
  have he1 : t₁ + t₂ + t₃ = 0 := by
    have hsum : -2 * Complex.I * (t₁ + t₂ + t₃) = 0 := by
      linear_combination -(h1 + hm1) + 2 * h0
    have hne : (-2 * Complex.I : ℂ) ≠ 0 := by
      exact mul_ne_zero (by norm_num) Complex.I_ne_zero
    exact (mul_eq_zero.mp hsum).resolve_left hne
  have he2 : t₁ * t₂ + t₂ * t₃ + t₃ * t₁ = 2 * Complex.I := by
    have hdiff : Complex.I * (t₁ * t₂ + t₂ * t₃ + t₃ * t₁) = -2 := by
      linear_combination -(h1 - hm1) / 2
    linear_combination -Complex.I * hdiff + (t₁ * t₂ + t₂ * t₃ + t₃ * t₁) * hI2
  exact ⟨he1, he2, he3⟩

/-- Exact Gaussian norm-squaring `(1 - i)(1 + i) = 2`. -/
theorem gaussian_one_sub_I_mul_add_I :
    (1 - Complex.I) * (1 + Complex.I) = 2 := by
  have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination -hI2

/-- Exact power norm-squaring `(1 + i)^n (1 - i)^n = 2^n` for all `n : ℕ`. -/
theorem gaussian_pow_norm_sq (n : ℕ) :
    (1 + Complex.I) ^ n * (1 - Complex.I) ^ n = (2 : ℂ) ^ n := by
  rw [← mul_pow, mul_comm, gaussian_one_sub_I_mul_add_I]

/-- Exact norm-squaring of the 1D `ℤ[i]` leading coefficient `A_n = i^{-(n+1)} (1 + i)^n`:
    `conj(A_n) * A_n = 2^n`. -/
theorem gaussian_leading_coeff_norm_sq (n : ℕ) :
    starRingEnd ℂ ((Complex.I ^ (n + 1))⁻¹ * (1 + Complex.I) ^ n) *
      ((Complex.I ^ (n + 1))⁻¹ * (1 + Complex.I) ^ n) = (2 : ℂ) ^ n := by
  rw [map_mul, map_inv₀, map_pow, map_pow, map_add, map_one, Complex.conj_I]
  have hI0 : Complex.I ≠ 0 := Complex.I_ne_zero
  have hnegI : (-Complex.I) ^ (n + 1) * Complex.I ^ (n + 1) = 1 := by
    rw [← mul_pow]
    have hprod : -Complex.I * Complex.I = 1 := by
      have hI2 : Complex.I ^ 2 = -1 := Complex.I_sq
      linear_combination -hI2
    rw [hprod, one_pow]
  calc
    ((-Complex.I) ^ (n + 1))⁻¹ * (1 + -Complex.I) ^ n *
        ((Complex.I ^ (n + 1))⁻¹ * (1 + Complex.I) ^ n)
      = (((-Complex.I) ^ (n + 1) * Complex.I ^ (n + 1))⁻¹) *
          ((1 + Complex.I) ^ n * (1 - Complex.I) ^ n) := by
        rw [mul_inv]
        ring
    _ = (2 : ℂ) ^ n := by
        rw [hnegI, inv_one, one_mul, gaussian_pow_norm_sq n]

/-- **Exact `3 / 4` Conjugate-Decoupling Asymptotic Penalty:**
    `(3 ln 2 / 8) / (ln 4 / 4) = 3 / 4`, strictly dropping `Θ_{pure G} < Θ_{ℤ[i]}`! -/
theorem gaussian_conjugate_penalty_ratio :
    (3 * Real.log 2 / 8) / (Real.log 4 / 4) = (3 : ℝ) / 4 ∧
    3 * Real.log 2 / 8 < Real.log 4 / 4 := by
  have hlog4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
    norm_num
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hlog2_ne : Real.log 2 ≠ 0 := ne_of_gt hlog2_pos
  rw [hlog4]
  constructor
  · field_simp [hlog2_ne]
    ring
  · linarith

end GaussianBeukersCubic

/-! ### III.5 Exact Crystalline Frobenius `p`-Pole Cancellation & Odd-Prime Euler Collapse -/

section CrystallineFrobenius

/-- Primitive quadratic Dirichlet character `χ_{-4}(n) ∈ {-1, 0, +1}`. -/
def chiNeg4 (n : ℕ) : ℤ :=
  if n % 4 = 1 then 1 else if n % 4 = 3 then -1 else 0

/-- Basic values `χ_{-4}(0) = 0`, `χ_{-4}(1) = 1`, and `χ_{-4}(2k) = 0`. -/
theorem chiNeg4_basics (k : ℕ) :
    chiNeg4 0 = 0 ∧ chiNeg4 1 = 1 ∧ chiNeg4 (2 * k) = 0 := by
  unfold chiNeg4
  refine ⟨by norm_num, by norm_num, ?_⟩
  have h1 : (2 * k) % 4 ≠ 1 := by omega
  have h3 : (2 * k) % 4 ≠ 3 := by omega
  simp only [h1, h3, ↓reduceIte]

/-- For every odd `n`, `χ_{-4}(n)² = 1`. -/
theorem chiNeg4_sq_of_odd (n : ℕ) (ho : Odd n) : chiNeg4 n ^ 2 = 1 := by
  obtain ⟨r, hr⟩ := ho
  unfold chiNeg4
  have hmod : n % 4 = 1 ∨ n % 4 = 3 := by omega
  rcases hmod with h1 | h3
  · simp only [h1, ↓reduceIte, one_pow]
  · simp only [h3, show (3 : ℕ) ≠ 1 by omega, ↓reduceIte]
    norm_num

/-- **Complete Multiplicativity of `χ_{-4}`:** `χ_{-4}(a * b) = χ_{-4}(a) * χ_{-4}(b)`. -/
theorem chiNeg4_mul (a b : ℕ) : chiNeg4 (a * b) = chiNeg4 a * chiNeg4 b := by
  unfold chiNeg4
  have ha : a % 4 < 4 := Nat.mod_lt a (by omega)
  have hb : b % 4 < 4 := Nat.mod_lt b (by omega)
  rw [Nat.mul_mod]
  interval_cases h1 : a % 4 <;> interval_cases h2 : b % 4 <;> norm_num

/-- Raw Dirichlet-weighted Lambert `q^n`-coefficient of `-E_2^{(4)}(-q) =
    ∑_{m ≥ 1} (χ_{-4}(m)/m²) q^m / (1 + q^m)`. -/
def lambertCoeff (n : ℕ) : ℚ :=
  ∑ d ∈ Nat.divisors n, ((-1 : ℚ) ^ (n / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2

/-- `P`-filtered crystalline Lambert `q^n`-coefficient after applying `∏_{p ∈ P} (1 - F_p)`. -/
def lambertCoeffFiltered (P : Finset ℕ) (n : ℕ) : ℚ :=
  ∑ d ∈ (Nat.divisors n).filter (fun d => ∀ q ∈ P, ¬ q ∣ d),
    ((-1 : ℚ) ^ (n / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2

/-- At `P = ∅`, the filtered Lambert coefficient equals the raw Lambert coefficient. -/
theorem lambertCoeffFiltered_empty (n : ℕ) :
    lambertCoeffFiltered ∅ n = lambertCoeff n := by
  unfold lambertCoeffFiltered lambertCoeff
  simp only [Finset.notMem_empty, IsEmpty.forall_iff, implies_true, Finset.filter_true]

/-- When `p ∤ n`, the `p`-Frobenius filter leaves the `q^n`-coefficient unchanged. -/
theorem lambertCoeffFiltered_insert_of_not_dvd (P : Finset ℕ) (p n : ℕ) (hndvd : ¬ p ∣ n) :
    lambertCoeffFiltered (insert p P) n = lambertCoeffFiltered P n := by
  unfold lambertCoeffFiltered
  congr 1
  ext d
  simp only [Finset.mem_filter, Finset.mem_insert, Nat.mem_divisors]
  constructor
  · intro ⟨hd, hall⟩
    exact ⟨hd, fun q hq => hall q (Or.inr hq)⟩
  · intro ⟨hd, hall⟩
    refine ⟨hd, ?_⟩
    intro q hq
    rcases hq with rfl | hqP
    · exact fun hpd => hndvd (dvd_trans hpd hd.1)
    · exact hall q hqP

/-- **Exact Single-Prime Crystalline Frobenius `p`-Pole Cancellation Identity:**
    For ANY prime `p`, ANY finite set `P` of primes with `p ∉ P`, and ANY `m ≥ 1`,
    applying `(1 - (χ_{-4}(p)/p²) F_p)` cancels EVERY `p`-divisible divisor term identically! -/
theorem lambertCoeffFiltered_insert_mul (P : Finset ℕ) (hPprime : ∀ q ∈ P, Nat.Prime q)
    (p m : ℕ) (hp : Nat.Prime p) (hp_not : p ∉ P) (hm : 1 ≤ m) :
    lambertCoeffFiltered P (p * m) -
      (chiNeg4 p : ℚ) / (p : ℚ) ^ 2 * lambertCoeffFiltered P m =
      lambertCoeffFiltered (insert p P) (p * m) := by
  have hp_pos : 0 < p := hp.pos
  have hpm_ne : p * m ≠ 0 := Nat.mul_ne_zero hp.ne_zero (by omega)
  have hm_ne : m ≠ 0 := by omega
  unfold lambertCoeffFiltered
  set S := (Nat.divisors (p * m)).filter (fun d => ∀ q ∈ P, ¬ q ∣ d)
  have hsplit : ∑ d ∈ S, ((-1 : ℚ) ^ (p * m / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2 =
      (∑ d ∈ S.filter (fun d => p ∣ d),
        ((-1 : ℚ) ^ (p * m / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2) +
      (∑ d ∈ S.filter (fun d => ¬ p ∣ d),
        ((-1 : ℚ) ^ (p * m / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2) :=
    (Finset.sum_filter_add_sum_filter_not S (fun d => p ∣ d) _).symm
  have hnot_eq : S.filter (fun d => ¬ p ∣ d) =
      (Nat.divisors (p * m)).filter (fun d => ∀ q ∈ insert p P, ¬ q ∣ d) := by
    ext d
    simp only [S, Finset.mem_filter, Finset.mem_insert]
    constructor
    · intro ⟨⟨hd, hall⟩, hnp⟩
      refine ⟨hd, ?_⟩
      intro q hq
      rcases hq with rfl | hqP
      · exact hnp
      · exact hall q hqP
    · intro ⟨hd, hall⟩
      exact ⟨⟨hd, fun q hq => hall q (Or.inr hq)⟩, hall p (Or.inl rfl)⟩
  have hdvd_eq : ∑ d ∈ S.filter (fun d => p ∣ d),
        ((-1 : ℚ) ^ (p * m / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2 =
      (chiNeg4 p : ℚ) / (p : ℚ) ^ 2 *
        ∑ d' ∈ (Nat.divisors m).filter (fun d' => ∀ q ∈ P, ¬ q ∣ d'),
          ((-1 : ℚ) ^ (m / d' - 1)) * (chiNeg4 d' : ℚ) / (d' : ℚ) ^ 2 := by
    rw [Finset.mul_sum]
    symm
    apply Finset.sum_nbij (fun d' => p * d')
    · intro d' hd'
      simp only [S, Finset.mem_filter, Nat.mem_divisors] at hd' ⊢
      refine ⟨⟨⟨mul_dvd_mul_left p hd'.1.1, hpm_ne⟩, ?_⟩, dvd_mul_right p d'⟩
      intro q hq hqmul
      have hqp := hPprime q hq
      rcases hqp.dvd_mul.mp hqmul with hqp_dvd | hqd'
      · have hqeq : q = p := ((Nat.dvd_prime hp).mp hqp_dvd).resolve_left hqp.ne_one
        exact hp_not (hqeq ▸ hq)
      · exact hd'.2 q hq hqd'
    · intro a _ b _ hab
      exact Nat.eq_of_mul_eq_mul_left hp_pos hab
    · intro d hd
      have hd1 := Finset.mem_filter.mp hd
      have hd2 := Finset.mem_filter.mp hd1.1
      have hd3 := Nat.mem_divisors.mp hd2.1
      obtain ⟨d', rfl⟩ := hd1.2
      refine ⟨d', ?_, rfl⟩
      simp only [Finset.mem_coe, Finset.mem_filter, Nat.mem_divisors]
      refine ⟨⟨(mul_dvd_mul_iff_left hp.ne_zero).mp hd3.1, hm_ne⟩, ?_⟩
      intro q hq hqd'
      exact hd2.2 q hq (dvd_mul_of_dvd_right hqd' p)
    · intro d' _
      rw [Nat.mul_div_mul_left m d' hp_pos, chiNeg4_mul]
      push_cast
      ring
  rw [hsplit, hdvd_eq, hnot_eq]
  ring

/-- Immediate base case `P = ∅`: raw single-prime crystalline cancellation for any prime `p`. -/
theorem crystalline_single_prime_cancellation (p m : ℕ) (hp : Nat.Prime p) (hm : 1 ≤ m) :
    lambertCoeff (p * m) - (chiNeg4 p : ℚ) / (p : ℚ) ^ 2 * lambertCoeff m =
      lambertCoeffFiltered {p} (p * m) := by
  have h := lambertCoeffFiltered_insert_mul ∅ (by simp) p m hp (Finset.notMem_empty p) hm
  have hs : insert p (∅ : Finset ℕ) = {p} := by
    ext x
    simp only [Finset.mem_insert, Finset.notMem_empty, or_false, Finset.mem_singleton]
  rw [lambertCoeffFiltered_empty, lambertCoeffFiltered_empty, hs] at h
  exact h

/-- **Full Odd-Prime Euler Product Collapse to `q / (1 + q)`:**
    Filtering by all odd primes `≤ n` annihilates every divisor `d > 1` with `χ_{-4}(d) ≠ 0`,
    collapsing the `q^n`-coefficient identically to `(-1)^(n - 1)` — the exact coefficient of
    `q / (1 + q) = ∑_{n ≥ 1} (-1)^(n - 1) q^n`! -/
theorem crystalline_full_odd_euler_collapse (n : ℕ) (hn : 1 ≤ n)
    [DecidablePred Nat.Prime] :
    lambertCoeffFiltered ((Finset.Icc 3 n).filter Nat.Prime) n = (-1 : ℚ) ^ (n - 1) := by
  unfold lambertCoeffFiltered
  set P := (Finset.Icc 3 n).filter Nat.Prime
  set F := (Nat.divisors n).filter (fun d => ∀ q ∈ P, ¬ q ∣ d)
  have h1mem : 1 ∈ F := by
    rw [Finset.mem_filter, Nat.mem_divisors]
    refine ⟨⟨one_dvd n, by omega⟩, ?_⟩
    intro q hq hq1
    have hqp : Nat.Prime q := (Finset.mem_filter.mp hq).2
    exact hqp.ne_one (Nat.eq_one_of_dvd_one hq1)
  have hterm_zero : ∀ d ∈ F, d ≠ 1 →
      ((-1 : ℚ) ^ (n / d - 1)) * (chiNeg4 d : ℚ) / (d : ℚ) ^ 2 = 0 := by
    intro d hd hd1
    have hd_f := Finset.mem_filter.mp hd
    have hdn : d ∣ n := (Nat.mem_divisors.mp hd_f.1).1
    have hall := hd_f.2
    have hd_pos : 0 < d := Nat.pos_of_dvd_of_pos hdn (by omega)
    have hd_le : d ≤ n := Nat.le_of_dvd (by omega) hdn
    rcases Nat.even_or_odd d with ⟨k, hk⟩ | hodd
    · have hchi : chiNeg4 d = 0 := by
        have h2k : d = 2 * k := by omega
        rw [h2k]
        exact (chiNeg4_basics k).2.2
      rw [hchi]
      simp only [Int.cast_zero, mul_zero, zero_div]
    · obtain ⟨p, hp_prime, hp_dvd⟩ := Nat.exists_prime_and_dvd hd1
      have hp_ne2 : p ≠ 2 := by
        intro h2
        subst h2
        obtain ⟨r, hr⟩ := hodd
        obtain ⟨s, hs⟩ := hp_dvd
        omega
      have hp_ge3 : 3 ≤ p := by
        have hp2 := hp_prime.two_le
        omega
      have hp_le : p ≤ n := le_trans (Nat.le_of_dvd hd_pos hp_dvd) hd_le
      have hp_mem : p ∈ P :=
        Finset.mem_filter.mpr ⟨Finset.mem_Icc.mpr ⟨hp_ge3, hp_le⟩, hp_prime⟩
      exact False.elim (hall p hp_mem hp_dvd)
  rw [Finset.sum_eq_single 1 hterm_zero (fun h => False.elim (h h1mem))]
  simp only [Nat.div_one, (chiNeg4_basics 0).2.1, Int.cast_one, mul_one, Nat.cast_one,
    one_pow, div_one]

end CrystallineFrobenius

end Hyperops.Paper42MahlerHotelCatalanKatz5D
