import Mathlib.Algebra.BigOperators.Field
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Complex.Basic
import Mathlib.Analysis.Complex.Norm
import Mathlib.Analysis.Normed.Field.Basic
import Mathlib.Analysis.Real.Sqrt
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Finset.Card
import Mathlib.Data.Matrix.Basic
import Mathlib.Data.Nat.ChineseRemainder
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.Nat.Totient
import Mathlib.Data.Rat.Defs
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Block
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.IntervalCases
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Paper 49: Superelliptic `W^r` Cartier-Delay, Unique Global Optimality of `r = 24`,
  4-Curve `50%` Tame `p`-FREE Classification, `100%` Multi-Dimensional Jacobian Union-Delay,
  Golden-Corridor `β = 4` / Tribonacci Zeckendorf Pair-Collapse, & ADE `E_6`–`E_8`
  Kac-Support / Infinite 4D `D_4` & 8D `E_8` Patterson Twins

Machine-checked Lean 4 formalization of the unconditional number-theoretic, algebraic,
combinatorial, Diophantine, and geometric theorems across four companion monographs:
- `superelliptic_wr_cartier_delay_density_breaker_5d.md`
- `superelliptic_escape_hatches_pfree_jacobian_measures_5d.md`
- `tribonacci_pisot_phason_hotels_roy_golden_corridor_5d.md`
- `ade_e6_e7_e8_kac_mark_penrose_quasicrystal_hotels_5d.md`

## Structure

- **Part I — Superelliptic `W^r` Cartier-Delay, Unique Global Optimality of `r = 24` for
  `Δ_3(r)`, & Complete 4-Curve Coprime `50%` Tame `p`-FREE Classification:**
  Universal unit-involution anti-symmetry on `unitsFinset L` and `ZMod L`, Meta-Wall I
  exact `1/2` conservation, exact Kummer-orbit inequalities in both holomorphic and
  meromorphic regimes plus the `(8, 3, 5)` boundary tie, cyclotomic splitting `1 - 1/r`
  and unbounded towers `d = p^(R-1) + 1`, unconditional global optimality of `r = 24`
  (`Δ_3(24) = 23/48`) over ALL `r ≥ 2` via CRT square-subgroup obstructions (`16 ∣ r`,
  odd `p^2 ∣ r`, prime `p ≥ 5` dividing `r`) with unique #2 `r = 12` (`11/24`), tied #3
  `r ∈ {8, 40}` (`7/16`), and universal `< 9/20` cap for `r ∤ 24`; complete unconditional
  4-curve coprime classification `{(4, 3), (6, 5), (8, 3), (8, 5)}`, exact collapse
  constants `κ(4, 3) = 3/8`, `κ(6, 5) = 25/96`, `κ(8, 3) = 7/16`, `κ(8, 5) = 59/192`,
  and the unbounded expectation lower bound `∑_{k=1}^K Δ_k(r) ≥ (r/φ(r))(1 - (1 - 1/r)^K)`.
- **Part II — Multi-Dimensional Jacobian Union-Delay Rigidity (`50% → 100%`):**
  Canonical monomial basis `ℬ_{r, d}` for ALL `2 ≤ r < d`, exact genus formula
  `2 |ℬ_{r, d}| = (r - 1)(d - 1) - (gcd(r, d) - 1)`, strict monotonicity of horizontal
  slices `N(a) = (a d - 1) / r`, unconditional rigidity `H_ord(r, d) = {1}` and
  `H_all(r, d) = {-1}`, exact anti-correlation `a(x) + a(-x) = g`, average `a`-number
  `g / 2`, union-delay density `1 - 1 / φ(L) → 1`, and flagship Jacobian atlases.
- **Part III — Golden-Corridor `β = 4` Phase Transition & Tribonacci Zeckendorf
  Pair-Collapse:**
  Exact `β = 4` phase transition, Roy Golden Corridor bounds inside `(3, 4)`, All-Degrees
  Diophantine Tower (`β ≥ d + 2`, `β ≥ 2 d + 2`, `ŵ_d = d`, `w_d = β - 2`), partial-product
  coprimality, Tribonacci sequence `T_{n+3} = T_{n+2} + T_{n+1} + T_n`, exact zero-carry
  pair-collapse identities, super-gap block-disjointness, and Bragg phase cancellation.
- **Part IV — ADE `E_6`–`E_8` Kac-Support Law & Infinite 4D `D_4` / 8D `E_8` Patterson
  Twins:**
  Exact ADE root counts, kissing numbers, Coxeter–Kac identity `h = 1 + ∑ m_i`, universal
  even-form parity-support lemma, Dynkin Kac-support ceiling `min(r, 1 + #{i : m_i ≥ 2})`,
  optimal `2P`-periodic crystal width `W = m_max + 1`, universal `4R`-class separation and
  `|ΔN| ≤ 1` unique-firing theorem, universal `O(d)` 3-tensor Gram identity and Minkowski
  difference-multiset equality, and infinite 4D Hurwitz `D_4` (`9`-point) and 8D spinor
  `E_8` (`21`-point) Patterson twins with exact positive Frobenius gaps for ALL `m ≥ 1`.

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/

namespace Hyperops.Paper49SuperellipticJacobianPisotADE5D

open scoped BigOperators Matrix

/-! ==========================================================================
    PART I — Superelliptic `W^r` Cartier-Delay, Unique Global Optimality
             of `r = 24` for `Δ_3(r)`, & 4-Curve `50%` Tame `p`-FREE
    ========================================================================== -/

section UnitInvolutionAndKummer

/-- The finite set of reduced residues `0 ≤ x < L` coprime to `L`. -/
def unitsFinset (L : ℕ) : Finset ℕ :=
  (Finset.range L).filter fun x => Nat.Coprime x L

/-- The cardinality of `unitsFinset L` is Euler's totient `Nat.totient L`. -/
theorem card_unitsFinset (L : ℕ) : (unitsFinset L).card = Nat.totient L := by
  simp only [unitsFinset, Nat.totient]
  congr 1
  ext x
  simp [Nat.coprime_comm]

/-- Every element of `unitsFinset L` is positive when `L ≥ 2`. -/
theorem pos_of_mem_unitsFinset {L x : ℕ} (hL : 2 ≤ L) (hx : x ∈ unitsFinset L) : 0 < x := by
  simp only [unitsFinset, Finset.mem_filter, Finset.mem_range] at hx
  by_contra h0
  have hx0 : x = 0 := Nat.eq_zero_of_not_pos h0
  subst hx0
  have hL1 : L = 1 := by simpa using hx.2
  omega

/-- Every element of `unitsFinset L` is strictly less than `L`. -/
theorem lt_of_mem_unitsFinset {L x : ℕ} (hx : x ∈ unitsFinset L) : x < L := by
  simp only [unitsFinset, Finset.mem_filter, Finset.mem_range] at hx
  exact hx.1

/-- Every element of `unitsFinset L` is coprime to `L`. -/
theorem coprime_of_mem_unitsFinset {L x : ℕ} (hx : x ∈ unitsFinset L) : Nat.Coprime x L := by
  simp only [unitsFinset, Finset.mem_filter, Finset.mem_range] at hx
  exact hx.2

/-- `1` belongs to `unitsFinset L` whenever `L ≥ 2`. -/
theorem one_mem_unitsFinset {L : ℕ} (hL : 2 ≤ L) : 1 ∈ unitsFinset L := by
  simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
  exact ⟨by omega, Nat.coprime_one_left L⟩

/-- For `L ≥ 2`, `Nat.totient L` is positive. -/
theorem totient_pos_of_ge_two {L : ℕ} (hL : 2 ≤ L) : 0 < Nat.totient L :=
  Nat.totient_pos.mpr (by omega)

/-- Negation `x ↦ L - x` preserves `unitsFinset L` for all `L ≥ 2`. -/
theorem sub_mem_unitsFinset {L x : ℕ} (hL : 2 ≤ L) (hx : x ∈ unitsFinset L) :
    L - x ∈ unitsFinset L := by
  have hxpos : 0 < x := pos_of_mem_unitsFinset hL hx
  have hxlt : x < L := lt_of_mem_unitsFinset hx
  have hcop : Nat.Coprime x L := coprime_of_mem_unitsFinset hx
  simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
  refine ⟨by omega, ?_⟩
  rw [Nat.coprime_comm]
  exact (Nat.coprime_self_sub_right (le_of_lt hxlt)).mpr hcop.symm

/-- Negation `x ↦ L - x` is an involution on `unitsFinset L`. -/
theorem sub_sub_cancel_of_mem_unitsFinset {L x : ℕ} (hx : x ∈ unitsFinset L) :
    L - (L - x) = x := by
  have hxlt := lt_of_mem_unitsFinset hx
  omega

/-- Negation `x ↦ L - x` is fixed-point-free on `unitsFinset L` for all `L ≥ 3`. -/
theorem sub_ne_self_of_mem_unitsFinset {L x : ℕ} (hL : 3 ≤ L) (hx : x ∈ unitsFinset L) :
    L - x ≠ x := by
  intro heq
  have hcop := coprime_of_mem_unitsFinset hx
  have h2x : L = 2 * x := by omega
  have hdiv : x ∣ L := ⟨2, by omega⟩
  have hx1 : x = 1 := by
    have := Nat.dvd_gcd (dvd_refl x) hdiv
    rw [hcop.gcd_eq_one] at this
    exact Nat.eq_one_of_dvd_one this
  omega

/-- Elementary coprimality invariance under modular reduction. -/
theorem coprime_mod_left_iff (a m : ℕ) : Nat.Coprime (a % m) m ↔ Nat.Coprime a m := by
  simp only [Nat.Coprime, Nat.gcd_comm _ m, Nat.gcd_rec m a]

/-- Modular addition cancellation for values strictly below the modulus `N`. -/
private theorem add_mod_eq_cancel {N s u₁ u₂ : ℕ} (h1 : u₁ < N) (h2 : u₂ < N) (hs : s < N)
    (heq : (u₁ + s) % N = (u₂ + s) % N) : u₁ = u₂ := by
  by_cases ha : u₁ + s < N <;> by_cases hb : u₂ + s < N
  · rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_of_lt hb] at heq; omega
  · rw [Nat.mod_eq_of_lt ha, Nat.mod_eq_sub_mod (by omega),
      Nat.mod_eq_of_lt (by omega)] at heq
    omega
  · rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega),
      Nat.mod_eq_of_lt hb] at heq
    omega
  · rw [Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega),
      Nat.mod_eq_sub_mod (by omega), Nat.mod_eq_of_lt (by omega)] at heq
    omega

/-- If `m ∣ L` (`m ≥ 2`) and `x ∈ unitsFinset L`, then `x % m` is coprime to `m` and positive. -/
theorem mod_coprime_and_pos_of_dvd {L m x : ℕ} (hm : 2 ≤ m) (hdvd : m ∣ L)
    (hx : x ∈ unitsFinset L) : Nat.Coprime (x % m) m ∧ 0 < x % m := by
  have hcop : Nat.Coprime x m := (coprime_of_mem_unitsFinset hx).coprime_dvd_right hdvd
  refine ⟨(coprime_mod_left_iff x m).mpr hcop, ?_⟩
  by_contra h0
  have hmod0 : x % m = 0 := Nat.eq_zero_of_not_pos h0
  have hdv : m ∣ x := Nat.dvd_of_mod_eq_zero hmod0
  have hgm := Nat.dvd_gcd hdv (dvd_refl m)
  rw [hcop.gcd_eq_one] at hgm
  have hm1 := Nat.eq_one_of_dvd_one hgm
  omega

/-- Exact modular negation law: for `m ∣ L` (`m ≥ 2`) and `x ∈ unitsFinset L`,
`(L - x) % m = m - x % m`. -/
theorem sub_mod_eq_sub_mod {L m x : ℕ} (hm : 2 ≤ m) (hdvd : m ∣ L)
    (hx : x ∈ unitsFinset L) : (L - x) % m = m - x % m := by
  have hxlt : x < L := lt_of_mem_unitsFinset hx
  have hpos : 0 < x % m := (mod_coprime_and_pos_of_dvd hm hdvd hx).2
  have hlt : x % m < m := Nat.mod_lt x (by omega)
  rcases hdvd with ⟨k, rfl⟩
  have hdiv : m * (x / m) + x % m = x := Nat.div_add_mod x m
  have hq : x / m < k := by nlinarith
  have hrew : m * k - x = m * (k - 1 - x / m) + (m - x % m) := by
    have : m * (k - 1 - x / m) + m * (x / m) + m = m * k := by
      calc m * (k - 1 - x / m) + m * (x / m) + m
          = m * (k - 1 - x / m + x / m + 1) := by ring
        _ = m * k := by rw [show k - 1 - x / m + x / m + 1 = k by omega]
    omega
  rw [hrew, Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]

/-- Universal unit-involution ratio anti-symmetry on `unitsFinset L`:
negating `x ↦ L - x` exactly negates `(x % d)/d - (x % r)/r`. -/
theorem involution_ratio_diff_neg {L r d x : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d)
    (hrL : r ∣ L) (hdL : d ∣ L) (hx : x ∈ unitsFinset L) :
    (((L - x) % d : ℕ) : ℚ) / d - (((L - x) % r : ℕ) : ℚ) / r =
      -((((x % d : ℕ) : ℚ) / d) - (((x % r : ℕ) : ℚ) / r)) := by
  rw [sub_mod_eq_sub_mod hd hdL hx, sub_mod_eq_sub_mod hr hrL hx]
  have hrlt : x % r ≤ r := le_of_lt (Nat.mod_lt x (by omega))
  have hdlt : x % d ≤ d := le_of_lt (Nat.mod_lt x (by omega))
  rw [Nat.cast_sub hdlt, Nat.cast_sub hrlt]
  have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd0 : (d : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  field_simp [hr0, hd0]
  ring

/-- Universal unit-involution inequality swap:
`(-x) mod d / d < (-x) mod r / r ↔ x mod d / d > x mod r / r`. -/
theorem involution_ratio_lt_iff_gt {L r d x : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d)
    (hrL : r ∣ L) (hdL : d ∣ L) (hx : x ∈ unitsFinset L) :
    (((L - x) % d : ℕ) : ℚ) / d < (((L - x) % r : ℕ) : ℚ) / r ↔
      (((x % r : ℕ) : ℚ) / r) < (((x % d : ℕ) : ℚ) / d) := by
  have h := involution_ratio_diff_neg hr hd hrL hdL hx
  constructor <;> intro hlt <;> linarith

/-- Exact `ZMod L` formulation of the unit-involution modular negation law. -/
theorem zmod_neg_val_mod_eq {L m : ℕ} [NeZero L] (hL : 2 ≤ L) (hm : 2 ≤ m) (hdvd : m ∣ L)
    (x : ZMod L) (hcop : Nat.Coprime x.val L) :
    ((-x).val % m) = m - x.val % m := by
  have hxmem : x.val ∈ unitsFinset L := by
    simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
    exact ⟨ZMod.val_lt x, hcop⟩
  have hxpos : 0 < x.val := pos_of_mem_unitsFinset hL hxmem
  have hxlt : x.val < L := ZMod.val_lt x
  rw [ZMod.neg_val' x, Nat.mod_eq_of_lt (by omega : L - x.val < L)]
  exact sub_mod_eq_sub_mod hm hdvd hxmem

/-- Exact `ZMod L` unit-involution anti-symmetry:
`(-x).val % d / d < (-x).val % r / r ↔ x.val % r / r < x.val % d / d`. -/
theorem zmod_involution_ratio_anti_symmetry {L r d : ℕ} [NeZero L] (hL : 2 ≤ L)
    (hr : 2 ≤ r) (hd : 2 ≤ d) (hrL : r ∣ L) (hdL : d ∣ L)
    (x : ZMod L) (hcop : Nat.Coprime x.val L) :
    (((-x).val % d : ℕ) : ℚ) / d < (((-x).val % r : ℕ) : ℚ) / r ↔
      (((x.val % r : ℕ) : ℚ) / r) < (((x.val % d : ℕ) : ℚ) / d) := by
  have hxmem : x.val ∈ unitsFinset L := by
    simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
    exact ⟨ZMod.val_lt x, hcop⟩
  have hxpos : 0 < x.val := pos_of_mem_unitsFinset hL hxmem
  have hxlt : x.val < L := ZMod.val_lt x
  rw [ZMod.neg_val' x, Nat.mod_eq_of_lt (by omega : L - x.val < L)]
  exact involution_ratio_lt_iff_gt hr hd hrL hdL hxmem

/-- Off-diagonal rigidity: for any distinct `r ≠ d` (`r, d ≥ 2`) and any unit
`x ∈ unitsFinset (Nat.lcm r d)`, the reduced fractions `(x % d)/d` and `(x % r)/r`
are strictly unequal. -/
theorem unit_ratio_ne_of_ne {r d x : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) (hne : r ≠ d)
    (hx : x ∈ unitsFinset (Nat.lcm r d)) :
    (((x % d : ℕ) : ℚ) / d) ≠ (((x % r : ℕ) : ℚ) / r) := by
  intro heq
  have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hd0 : (d : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hmulQ : ((x % d : ℕ) : ℚ) * r = ((x % r : ℕ) : ℚ) * d := by
    field_simp [hr0, hd0] at heq
    linarith
  have hmul : (x % d) * r = (x % r) * d := by exact_mod_cast hmulQ
  have hcd : Nat.Coprime (x % d) d :=
    (mod_coprime_and_pos_of_dvd hd (Nat.dvd_lcm_right r d) hx).1
  have hcr : Nat.Coprime (x % r) r :=
    (mod_coprime_and_pos_of_dvd hr (Nat.dvd_lcm_left r d) hx).1
  have hd_dvd_r : d ∣ r := hcd.symm.dvd_of_dvd_mul_left ⟨x % r, by linarith⟩
  have hr_dvd_d : r ∣ d := hcr.symm.dvd_of_dvd_mul_left ⟨x % d, by linarith⟩
  exact hne (Nat.dvd_antisymm hr_dvd_d hd_dvd_r)

/-- Universal Meta-Wall I Exact `1/2` Involution Pairing Theorem:
for ALL `r, d ≥ 2` with `r ≠ d`, setting `L = Nat.lcm r d`, exactly half of
`unitsFinset L` satisfy `(x % r)/r < (x % d)/d`. -/
theorem card_delayed_units_eq_half {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) (hne : r ≠ d) :
    2 * ((unitsFinset (Nat.lcm r d)).filter
      fun x => (((x % r : ℕ) : ℚ) / r) < (((x % d : ℕ) : ℚ) / d)).card =
      Nat.totient (Nat.lcm r d) := by
  set L := Nat.lcm r d
  have hrL : r ∣ L := Nat.dvd_lcm_left r d
  have hdL : d ∣ L := Nat.dvd_lcm_right r d
  have hL : 2 ≤ L := le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) hrL)
  set S_gt := (unitsFinset L).filter
    fun x => (((x % r : ℕ) : ℚ) / r) < (((x % d : ℕ) : ℚ) / d)
  set S_lt := (unitsFinset L).filter
    fun x => (((x % d : ℕ) : ℚ) / d) < (((x % r : ℕ) : ℚ) / r)
  have hcard_eq : S_gt.card = S_lt.card := by
    refine Finset.card_bij (fun x _ => L - x) ?_ ?_ ?_
    · intro x hx
      simp only [S_gt, S_lt, Finset.mem_filter] at hx ⊢
      exact ⟨sub_mem_unitsFinset hL hx.1,
        (involution_ratio_lt_iff_gt hr hd hrL hdL hx.1).mpr hx.2⟩
    · intro x₁ hx₁ x₂ hx₂ heq
      have h1 := lt_of_mem_unitsFinset (Finset.mem_filter.mp hx₁).1
      have h2 := lt_of_mem_unitsFinset (Finset.mem_filter.mp hx₂).1
      omega
    · intro y hy
      simp only [S_lt, Finset.mem_filter] at hy
      refine ⟨L - y, ?_, sub_sub_cancel_of_mem_unitsFinset hy.1⟩
      simp only [S_gt, Finset.mem_filter]
      refine ⟨sub_mem_unitsFinset hL hy.1, ?_⟩
      have hswap := (involution_ratio_lt_iff_gt hr hd hrL hdL (sub_mem_unitsFinset hL hy.1)).mp
      rw [sub_sub_cancel_of_mem_unitsFinset hy.1] at hswap
      exact hswap hy.2
  have hdisj : Disjoint S_gt S_lt := by
    rw [Finset.disjoint_left]
    intro x hx1 hx2
    simp only [S_gt, S_lt, Finset.mem_filter] at hx1 hx2
    linarith
  have hunion : S_gt ∪ S_lt = unitsFinset L := by
    ext x
    simp only [S_gt, S_lt, Finset.mem_union, Finset.mem_filter]
    constructor
    · rintro (⟨h, _⟩ | ⟨h, _⟩) <;> exact h
    · intro hx
      have hne' := unit_ratio_ne_of_ne hr hd hne hx
      rcases lt_or_gt_of_ne hne' with h | h
      · exact Or.inr ⟨hx, h⟩
      · exact Or.inl ⟨hx, h⟩
  have hsum := Finset.card_union_of_disjoint hdisj
  rw [hunion, card_unitsFinset] at hsum
  omega

/-- Global first-delay Dirichlet density `δ_{≥ 2}(r, d)` on `unitsFinset (Nat.lcm r d)`. -/
def delta2 (r d : ℕ) : ℚ :=
  (((unitsFinset (Nat.lcm r d)).filter
    fun x => (((x % r : ℕ) : ℚ) / r) < (((x % d : ℕ) : ℚ) / d)).card : ℚ) /
    (Nat.totient (Nat.lcm r d) : ℚ)

/-- Universal Meta-Wall I Conservation Law: for ALL `r, d ≥ 2` with `r ≠ d`,
`delta2 r d = 1 / 2`. -/
theorem delta2_eq_half {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) (hne : r ≠ d) :
    delta2 r d = 1 / 2 := by
  unfold delta2
  set cnt := ((unitsFinset (Nat.lcm r d)).filter
    fun x => (((x % r : ℕ) : ℚ) / r) < (((x % d : ℕ) : ℚ) / d)).card
  have hL : 2 ≤ Nat.lcm r d :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have htot : (Nat.totient (Nat.lcm r d) : ℚ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (ne_of_gt (totient_pos_of_ge_two hL))
  have hcard : (2 : ℚ) * (cnt : ℚ) = (Nat.totient (Nat.lcm r d) : ℚ) := by
    exact_mod_cast card_delayed_units_eq_half hr hd hne
  field_simp [htot]
  linarith

/-- Exact Holomorphic Kummer-Orbit Equivalence (ZERO small-prime exceptions):
whenever `c * r < a * d` (`1 ≤ a < r`, `1 ≤ c < d`, `p ≥ 2`) and `r * α₁ + a = u₁ * p`,
`d * k₁ + c = q₁ * p`, we have `k₁ > α₁ ↔ q₁ * r > u₁ * d`. -/
theorem holomorphic_kummer_orbit_equiv {r d a c p u₁ q₁ α₁ k₁ : ℕ}
    (ha : 1 ≤ a) (har : a < r) (hc : 1 ≤ c) (_hcd : c < d) (hp : 2 ≤ p)
    (hhol : c * r < a * d)
    (hα : r * α₁ + a = u₁ * p) (hk : d * k₁ + c = q₁ * p) :
    α₁ < k₁ ↔ u₁ * d < q₁ * r := by
  have hkey : (r * d : ℤ) * ((k₁ : ℤ) - α₁) =
      ((r * q₁ : ℤ) - d * u₁) * p + ((d * a : ℤ) - r * c) := by
    have hαZ : (r : ℤ) * α₁ + a = u₁ * p := by exact_mod_cast hα
    have hkZ : (d : ℤ) * k₁ + c = q₁ * p := by exact_mod_cast hk
    nlinarith
  have hgap_pos : (0 : ℤ) < (d * a : ℤ) - r * c := by
    have : (c * r : ℤ) < a * d := by exact_mod_cast hhol
    linarith
  have hgap_lt : (d * a : ℤ) - r * c < r * d := by
    have h1 : (a : ℤ) ≤ r - 1 := by omega
    have h2 : (1 : ℤ) ≤ c := by exact_mod_cast hc
    have h3 : (1 : ℤ) ≤ d := by omega
    have h4 : (2 : ℤ) ≤ r := by omega
    nlinarith
  have hrd_pos : (0 : ℤ) < r * d := by nlinarith
  constructor
  · intro hlt
    by_contra hle
    have hleZ : (r * q₁ : ℤ) - d * u₁ ≤ 0 := by
      have : (q₁ * r : ℤ) ≤ u₁ * d := by exact_mod_cast Nat.le_of_not_lt hle
      linarith
    have hpZ : (0 : ℤ) ≤ p := by omega
    have h1 : ((r * q₁ : ℤ) - d * u₁) * p ≤ 0 := mul_nonpos_of_nonpos_of_nonneg hleZ hpZ
    have h2 : (r * d : ℤ) * ((k₁ : ℤ) - α₁) ≥ r * d := by
      have : (1 : ℤ) ≤ (k₁ : ℤ) - α₁ := by omega
      nlinarith
    linarith
  · intro hlt
    have hge1 : (1 : ℤ) ≤ (r * q₁ : ℤ) - d * u₁ := by
      have : (u₁ * d : ℤ) < q₁ * r := by exact_mod_cast hlt
      linarith
    have hpZ : (2 : ℤ) ≤ p := by exact_mod_cast hp
    have hpos : (0 : ℤ) < (r * d : ℤ) * ((k₁ : ℤ) - α₁) := by nlinarith
    have hdiff : (0 : ℤ) < (k₁ : ℤ) - α₁ := by nlinarith
    omega

/-- Exact Canonical Holomorphic Kummer-Orbit Equivalence (`a = 1, c = 1, r < d`):
`α₁ < k₁ ↔ u₁ * d < q₁ * r` with ZERO small-prime exceptions. -/
theorem canonical_holomorphic_kummer_equiv {r d p u₁ q₁ α₁ k₁ : ℕ}
    (hr : 2 ≤ r) (hrd : r < d) (hp : 2 ≤ p)
    (hα : r * α₁ + 1 = u₁ * p) (hk : d * k₁ + 1 = q₁ * p) :
    α₁ < k₁ ↔ u₁ * d < q₁ * r :=
  holomorphic_kummer_orbit_equiv le_rfl (by omega) le_rfl (by omega) hp
    (by nlinarith) hα hk

/-- Exact Meromorphic Boundary Criterion (`r > d ≥ 3`, `a = 1, c = 1`):
`α₁ < k₁ ↔ r - d < (r * q₁ - d * u₁) * p` (over `ℤ`). -/
theorem meromorphic_kummer_boundary_equiv {r d p u₁ q₁ α₁ k₁ : ℕ}
    (hrd : d < r) (hd : 3 ≤ d) (_hp : 2 ≤ p)
    (hα : r * α₁ + 1 = u₁ * p) (hk : d * k₁ + 1 = q₁ * p) :
    α₁ < k₁ ↔ (r - d : ℤ) < ((r * q₁ : ℤ) - d * u₁) * p := by
  have hkey : (r * d : ℤ) * ((k₁ : ℤ) - α₁) =
      ((r * q₁ : ℤ) - d * u₁) * p - ((r : ℤ) - d) := by
    have hαZ : (r : ℤ) * α₁ + 1 = u₁ * p := by exact_mod_cast hα
    have hkZ : (d : ℤ) * k₁ + 1 = q₁ * p := by exact_mod_cast hk
    nlinarith
  have hrd_pos : (0 : ℤ) < r * d := by nlinarith
  constructor
  · intro hlt
    have hge : (1 : ℤ) ≤ (k₁ : ℤ) - α₁ := by omega
    nlinarith
  · intro hgt
    have hpos : (0 : ℤ) < (r * d : ℤ) * ((k₁ : ℤ) - α₁) := by linarith
    have : (0 : ℤ) < (k₁ : ℤ) - α₁ := by nlinarith
    omega

/-- Large-prime meromorphic collapse: when `p > r - d`, the meromorphic carry criterion
reduces to the pure ratio inequality `u₁ * d < q₁ * r`. -/
theorem meromorphic_large_prime_equiv {r d p u₁ q₁ α₁ k₁ : ℕ}
    (hrd : d < r) (hd : 3 ≤ d) (hp : r - d < p)
    (hα : r * α₁ + 1 = u₁ * p) (hk : d * k₁ + 1 = q₁ * p) :
    α₁ < k₁ ↔ u₁ * d < q₁ * r := by
  have hp2 : 2 ≤ p := by omega
  rw [meromorphic_kummer_boundary_equiv hrd hd hp2 hα hk]
  constructor
  · intro hgt
    by_contra hle
    have hleZ : (r * q₁ : ℤ) - d * u₁ ≤ 0 := by
      have : (q₁ * r : ℤ) ≤ u₁ * d := by exact_mod_cast Nat.le_of_not_lt hle
      linarith
    have h1 : ((r * q₁ : ℤ) - d * u₁) * p ≤ 0 :=
      mul_nonpos_of_nonpos_of_nonneg hleZ (by omega)
    omega
  · intro hlt
    have hge1 : (1 : ℤ) ≤ (r * q₁ : ℤ) - d * u₁ := by
      have : (u₁ * d : ℤ) < q₁ * r := by exact_mod_cast hlt
      linarith
    have hpZ : (r : ℤ) - d < p := by omega
    nlinarith

/-- Explicit `[NULL]` small-prime meromorphic boundary tie at `(r, d, p) = (8, 3, 5)`:
`q₁ * r = 16 > 15 = u₁ * d`, yet `k₁ = α₁ = 3` so `¬ (α₁ < k₁)`. -/
theorem meromorphic_boundary_tie_8_3_5 :
    8 * 3 + 1 = 5 * 5 ∧ 3 * 3 + 1 = 2 * 5 ∧ 5 * 3 < 2 * 8 ∧
      ((8 * 2 : ℤ) - 3 * 5) * 5 = (8 - 3 : ℤ) ∧ ¬ (3 < 3) := by
  omega

/-- Cyclotomic splitting ceiling-breaker on prime `d = r + 1`:
conditioning on `u₁ = 1` (`p ≡ 1 mod r`), exactly `r - 1` of the `r` nonzero residues
modulo `r + 1` satisfy `q₁ / (r + 1) > 1 / r`, hitting exact density `1 - 1 / r`. -/
theorem cyclotomic_splitting_prime_r_plus_1 {r : ℕ} (hr : 2 ≤ r) :
    (((Finset.Icc 1 r).filter fun q => r + 1 < q * r).card : ℚ) / (r : ℚ) =
      1 - 1 / (r : ℚ) := by
  have hfilt : (Finset.Icc 1 r).filter (fun q => r + 1 < q * r) = Finset.Icc 2 r := by
    ext q
    simp only [Finset.mem_filter, Finset.mem_Icc]
    constructor
    · rintro ⟨⟨hq1, hqr⟩, hgt⟩
      refine ⟨?_, hqr⟩
      by_contra hq2
      have hqeq : q = 1 := by omega
      subst hqeq
      omega
    · rintro ⟨hq2, hqr⟩
      exact ⟨⟨by omega, hqr⟩, by nlinarith⟩
  rw [hfilt, Nat.card_Icc]
  have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  have hsub : (r + 1 - 2 : ℕ) = r - 1 := by omega
  rw [hsub, Nat.cast_sub (by omega : 1 ≤ r), Nat.cast_one]
  field_simp [hr0]

/-- Unbounded superelliptic tower `d = p^(R - 1) + 1` (`p > r ≥ 2`, `R ≥ 2`):
for every `1 ≤ j ≤ R - 1`, `q_j = d - p^(R - 1 - j)` strictly passes `q_j / d > u / r`
for EVERY `1 ≤ u ≤ r - 1`. -/
theorem unbounded_tower_pass {r p R j u : ℕ} (hr : 2 ≤ r) (hpr : r < p)
    (hR : 2 ≤ R) (hj1 : 1 ≤ j) (hj2 : j ≤ R - 1) (hu : u ≤ r - 1) :
    u * (p ^ (R - 1) + 1) < (p ^ (R - 1) + 1 - p ^ (R - 1 - j)) * r := by
  have hp_pow : p ^ (R - 1 - j) * p ≤ p ^ (R - 1) := by
    calc p ^ (R - 1 - j) * p = p ^ (R - 1 - j + 1) := (pow_succ p _).symm
      _ ≤ p ^ (R - 1) := Nat.pow_le_pow_right (by omega) (by omega)
  have hsub_le : p ^ (R - 1 - j) ≤ p ^ (R - 1) :=
    Nat.pow_le_pow_right (by omega) (by omega)
  have hu_le : u * (p ^ (R - 1) + 1) ≤ (r - 1) * (p ^ (R - 1) + 1) :=
    Nat.mul_le_mul_right _ hu
  have h1 : p ^ (R - 1 - j) * r < p ^ (R - 1) := by
    calc p ^ (R - 1 - j) * r < p ^ (R - 1 - j) * p :=
          Nat.mul_lt_mul_of_pos_left hpr (Nat.pos_of_ne_zero (pow_ne_zero _ (by omega)))
      _ ≤ p ^ (R - 1) := hp_pow
  have hsub_le' : p ^ (R - 1 - j) ≤ p ^ (R - 1) + 1 := by omega
  zify [hsub_le', show 1 ≤ r by omega] at hu_le ⊢
  have h1Z : (p ^ (R - 1 - j) : ℤ) * r < p ^ (R - 1) := by exact_mod_cast h1
  nlinarith

/-- Unbounded superelliptic tower `d = p^(R - 1) + 1` (`p > r ≥ 2`, `R ≥ 2`):
at step `j = R`, `q_R = p^(R - 2)` strictly fails `q_R / d < u / r` for all `u ≥ 1`. -/
theorem unbounded_tower_stop {r p R u : ℕ} (hpr : r < p) (hR : 2 ≤ R) (hu : 1 ≤ u) :
    p ^ (R - 2) * r < u * (p ^ (R - 1) + 1) := by
  have hp_eq : p ^ (R - 2) * p = p ^ (R - 1) := by
    rw [← pow_succ, show R - 2 + 1 = R - 1 by omega]
  have hpos : 0 < p ^ (R - 2) := Nat.pos_of_ne_zero (pow_ne_zero _ (by omega))
  have h1 : p ^ (R - 2) * r < p ^ (R - 1) := by
    rw [← hp_eq]
    exact Nat.mul_lt_mul_of_pos_left hpr hpos
  have hu1 : p ^ (R - 1) + 1 ≤ u * (p ^ (R - 1) + 1) := Nat.le_mul_of_pos_left _ (by omega)
  omega

end UnitInvolutionAndKummer

/-! ### Section 1B — Unique Global Optimality of `r = 24` for `Δ_3(r)` Over ALL `r ≥ 2` -/

section UniqueGlobalOptimalityR24

/-- Mean normalized unit square `μ_r = (1 / φ(r)) ∑_{u ∈ (ℤ/rℤ)ˣ} (u² mod r) / r`. -/
def muR (r : ℕ) : ℚ :=
  (∑ u ∈ unitsFinset r, ((u * u % r : ℕ) : ℚ) / (r : ℚ)) / (Nat.totient r : ℚ)

/-- Asymptotic cubic-or-higher delay density `Δ_3(r) = (1 - μ_r) / 2`. -/
def delta3 (r : ℕ) : ℚ :=
  (1 - muR r) / 2

/-- Integer sum of `u² mod r` over all `u ∈ unitsFinset r`. -/
def sqSum (r : ℕ) : ℕ :=
  ∑ u ∈ unitsFinset r, (u * u % r)

/-- Exact identity relating `muR r` to `sqSum r`. -/
theorem muR_eq_sqSum_div (r : ℕ) :
    muR r = (sqSum r : ℚ) / ((r : ℚ) * (Nat.totient r : ℚ)) := by
  unfold muR sqSum
  rw [← Finset.sum_div, div_div, Nat.cast_sum]

/-- Exact identity relating `delta3 r` to `sqSum r`. -/
theorem delta3_eq_from_sqSum (r : ℕ) :
    delta3 r = (1 - (sqSum r : ℚ) / ((r : ℚ) * (Nat.totient r : ℚ))) / 2 := by
  rw [delta3, muR_eq_sqSum_div]

/-- Exact Carmichael-2 lemma: for every divisor `r` of `24` (`r ≥ 2`) and every unit
`u ∈ unitsFinset r`, we have `u² % r = 1`. -/
theorem sq_mod_eq_one_of_dvd_24 {r u : ℕ} (hr : 2 ≤ r) (hdvd : r ∣ 24)
    (hu : u ∈ unitsFinset r) : u * u % r = 1 := by
  have hcop : Nat.Coprime u r := coprime_of_mem_unitsFinset hu
  have hle : r ≤ 24 := Nat.le_of_dvd (by decide) hdvd
  have hlt : u < r := lt_of_mem_unitsFinset hu
  interval_cases r <;> try (exfalso; revert hdvd; decide)
  all_goals
    interval_cases u <;> simp_all [Nat.Coprime]

/-- Exact Carmichael-2 closed form for `muR r`: for all `r ∣ 24` (`r ≥ 2`), `muR r = 1 / r`. -/
theorem muR_carmichael2 {r : ℕ} (hr : 2 ≤ r) (hdvd : r ∣ 24) :
    muR r = 1 / (r : ℚ) := by
  rw [muR_eq_sqSum_div]
  have hsum : sqSum r = Nat.totient r := by
    unfold sqSum
    calc ∑ u ∈ unitsFinset r, u * u % r
        = ∑ _u ∈ unitsFinset r, 1 := Finset.sum_congr rfl fun u hu =>
            sq_mod_eq_one_of_dvd_24 hr hdvd hu
      _ = (unitsFinset r).card := by simp
      _ = Nat.totient r := card_unitsFinset r
  rw [hsum]
  have htot : (Nat.totient r : ℚ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (ne_of_gt (totient_pos_of_ge_two hr))
  have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  field_simp [htot, hr0]

/-- Exact Carmichael-2 closed form for `Δ_3(r)`:
for every `r ∣ 24` (`r ≥ 2`), `Δ_3(r) = (1 - 1 / r) / 2`. -/
theorem delta3_carmichael2 {r : ℕ} (hr : 2 ≤ r) (hdvd : r ∣ 24) :
    delta3 r = (1 - 1 / (r : ℚ)) / 2 := by
  rw [delta3, muR_carmichael2 hr hdvd]

/-- Exact Carmichael-2 staircase values `Δ_3(r)` for `r ∈ {2, 3, 4, 6, 8, 12, 24}`. -/
theorem delta3_24 : delta3 24 = 23 / 48 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Exact value `Δ_3(12) = 11 / 24`. -/
theorem delta3_12 : delta3 12 = 11 / 24 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Exact value `Δ_3(8) = 7 / 16`. -/
theorem delta3_8 : delta3 8 = 7 / 16 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Exact value `Δ_3(6) = 5 / 12`. -/
theorem delta3_6 : delta3 6 = 5 / 12 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Exact value `Δ_3(4) = 3 / 8`. -/
theorem delta3_4 : delta3 4 = 3 / 8 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Exact value `Δ_3(3) = 1 / 3`. -/
theorem delta3_3 : delta3 3 = 1 / 3 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Exact value `Δ_3(2) = 1 / 4`. -/
theorem delta3_2 : delta3 2 = 1 / 4 := by
  rw [delta3_carmichael2 (by omega) (by decide)]; norm_num

/-- Elementary square negation identity modulo `r`: `(r - x)^2 % r = x^2 % r`. -/
private theorem sub_sq_mod_eq {r x : ℕ} (hx : x ≤ r) :
    (r - x) * (r - x) % r = x * x % r := by
  have h : (r - x) * (r - x) + 2 * x * r = r * r + x * x := by
    zify [hx]; ring
  have h1 : ((r - x) * (r - x) + r * (2 * x)) % r = (r * r + x * x) % r := by
    rw [show r * (2 * x) = 2 * x * r by ring, h]
  rw [Nat.add_mul_mod_self_left, Nat.mul_add_mod] at h1
  exact h1

/-- Elementary prime square injectivity on `1 ≤ a ≤ (p - 1) / 2`. -/
private theorem eq_of_sq_mod_prime_le_half {p a₁ a₂ : ℕ} (hp : Nat.Prime p)
    (h1 : 1 ≤ a₁) (h1' : a₁ ≤ (p - 1) / 2) (h2 : 1 ≤ a₂) (h2' : a₂ ≤ (p - 1) / 2)
    (hmod : a₁ * a₁ % p = a₂ * a₂ % p) : a₁ = a₂ := by
  wlog hle : a₂ ≤ a₁ generalizing a₁ a₂
  · exact (this h2 h2' h1 h1' hmod.symm (by omega)).symm
  have hsqle : a₂ * a₂ ≤ a₁ * a₁ := Nat.mul_le_mul hle hle
  have hdvd : p ∣ (a₁ - a₂) * (a₁ + a₂) := by
    have heq : (a₁ - a₂) * (a₁ + a₂) = a₁ * a₁ - a₂ * a₂ := by
      zify [hle, hsqle]; ring
    rw [heq]
    have d1 := Nat.div_add_mod (a₁ * a₁) p
    have d2 := Nat.div_add_mod (a₂ * a₂) p
    refine ⟨a₁ * a₁ / p - a₂ * a₂ / p, ?_⟩
    have hq : a₂ * a₂ / p ≤ a₁ * a₁ / p := Nat.div_le_div_right hsqle
    zify [hq, hsqle] at d1 d2 ⊢
    linarith
  rcases hp.dvd_mul.mp hdvd with hsub | hadd
  · by_contra hne
    have := Nat.le_of_dvd (by omega) hsub; omega
  · have := Nat.le_of_dvd (by omega) hadd; omega

/-- Complete enumeration of all positive divisors of `24`. -/
private theorem mem_divisors_24 {r : ℕ} (hdvd : r ∣ 24) :
    r = 1 ∨ r = 2 ∨ r = 3 ∨ r = 4 ∨ r = 6 ∨ r = 8 ∨ r = 12 ∨ r = 24 := by
  have hle : r ≤ 24 := Nat.le_of_dvd (by decide) hdvd
  interval_cases r <;> first | (exfalso; revert hdvd; decide) | simp

/-- Helper: shifting `u` by a multiple of `m` where every prime factor of `r` divides `m`
preserves coprimality to `r`. -/
private theorem coprime_add_mul_of_prime_dvd {r m u j : ℕ}
    (hprime : ∀ p, Nat.Prime p → p ∣ r → p ∣ m) (hcop : Nat.Coprime u r) :
    Nat.Coprime ((u + j * m) % r) r := by
  rw [coprime_mod_left_iff]
  by_contra hnc
  obtain ⟨p, hp, hpd1, hpd2⟩ := Nat.Prime.not_coprime_iff_dvd.mp hnc
  have hpm : p ∣ m := hprime p hp hpd2
  have hpjm : p ∣ j * m := dvd_mul_of_dvd_right hpm j
  have hpu : p ∣ u := (Nat.dvd_add_left hpjm).mp hpd1
  exact hp.not_dvd_one (hcop.gcd_eq_one ▸ Nat.dvd_gcd hpu hpd2)

/-- Obstruction 1 (`16 ∣ r`): for EVERY `r` divisible by `16`,
`muR r > 1 / 4` and `delta3 r < 3 / 8`. -/
theorem muR_gt_quarter_of_dvd_16 {r : ℕ} (hr : 16 ∣ r) (hrpos : 0 < r) :
    (1 : ℚ) / 4 < muR r := by
  rcases hr with ⟨k, rfl⟩
  have hk : 1 ≤ k := by omega
  set shift := 4 * k
  have hprime : ∀ p, Nat.Prime p → p ∣ 16 * k → p ∣ shift := by
    intro p hp hpd
    rcases hp.dvd_mul.mp hpd with h16 | hk'
    · have hp2 : p = 2 := by
        have hle : p ≤ 16 := Nat.le_of_dvd (by decide) h16
        have hge := hp.two_le
        interval_cases p
        · rfl
        all_goals exfalso; first | (revert h16; decide) | (revert hp; decide)
      subst hp2
      exact ⟨2 * k, by ring⟩
    · exact dvd_mul_of_dvd_right hk' 4
  let f : ℕ → ℕ := fun u => (u + shift) % (16 * k)
  have hf_mem : ∀ u ∈ unitsFinset (16 * k), f u ∈ unitsFinset (16 * k) := by
    intro u hu
    simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
    refine ⟨Nat.mod_lt _ (by omega), ?_⟩
    simpa [f] using coprime_add_mul_of_prime_dvd (j := 1) hprime (coprime_of_mem_unitsFinset hu)
  have hf_bij : ∀ u ∈ unitsFinset (16 * k),
      ((u + 3 * shift) % (16 * k)) ∈ unitsFinset (16 * k) := by
    intro u hu
    simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
    exact ⟨Nat.mod_lt _ (by omega),
      coprime_add_mul_of_prime_dvd (j := 3) hprime (coprime_of_mem_unitsFinset hu)⟩
  have hsum_eq : sqSum (16 * k) = ∑ u ∈ unitsFinset (16 * k), (f u * f u % (16 * k)) := by
    unfold sqSum
    symm
    refine Finset.sum_bij (fun u _ => f u) hf_mem ?_ ?_ (fun _ _ => rfl)
    · intro u₁ hu₁ u₂ hu₂ heq
      have h1 := lt_of_mem_unitsFinset hu₁
      have h2 := lt_of_mem_unitsFinset hu₂
      exact add_mod_eq_cancel h1 h2 (by omega) heq
    · intro y hy
      refine ⟨(y + 3 * shift) % (16 * k), hf_bij y hy, ?_⟩
      have hylt := lt_of_mem_unitsFinset hy
      change ((y + 3 * shift) % (16 * k) + shift) % (16 * k) = y
      rw [Nat.mod_add_mod, show y + 3 * shift + shift = y + 16 * k by omega,
        Nat.add_mod_right, Nat.mod_eq_of_lt hylt]
  have hpair : ∀ u ∈ unitsFinset (16 * k),
      8 * k + 1 ≤ u * u % (16 * k) + f u * f u % (16 * k) := by
    intro u hu
    have hcop := coprime_of_mem_unitsFinset hu
    have hodd : u % 2 = 1 := by
      have h2 : Nat.Coprime u 2 := hcop.coprime_dvd_right ⟨8 * k, by ring⟩
      have hne0 : u % 2 ≠ 0 := by
        intro h0
        have := Nat.dvd_gcd (Nat.dvd_of_mod_eq_zero h0) (dvd_refl 2)
        rw [h2.gcd_eq_one] at this
        omega
      omega
    have hf_sq : f u * f u % (16 * k) = (u * u % (16 * k) + 8 * k) % (16 * k) := by
      have h1 : f u * f u % (16 * k) = (u + shift) * (u + shift) % (16 * k) := by
        simp [f, Nat.mul_mod]
      rw [h1]
      have hodd_decomp : u = 2 * (u / 2) + 1 := by omega
      have hexp : (u + shift) * (u + shift) =
          u * u + 8 * k + (16 * k) * (u / 2 + k) := by
        have : shift = 4 * k := rfl
        rw [this]
        nlinarith [hodd_decomp]
      rw [hexp, Nat.add_mul_mod_self_left, Nat.mod_add_mod]
    rw [hf_sq]
    have hzpos : 0 < u * u % (16 * k) := by
      have hsq : Nat.Coprime (u * u) (16 * k) := hcop.mul_left hcop
      by_contra h0
      have hdv : 16 * k ∣ u * u := Nat.dvd_of_mod_eq_zero (Nat.eq_zero_of_not_pos h0)
      have := Nat.dvd_gcd hdv (dvd_refl (16 * k))
      rw [hsq.gcd_eq_one] at this
      have := Nat.eq_one_of_dvd_one this
      omega
    have hzlt : u * u % (16 * k) < 16 * k := Nat.mod_lt _ (by omega)
    have hzodd : (u * u % (16 * k)) % 2 = 1 := by
      have h2 : (u * u % (16 * k)) % 2 = (u * u) % 2 :=
        Nat.mod_mod_of_dvd (u * u) ⟨8 * k, by ring⟩
      rw [h2, Nat.mul_mod, hodd]
    set z := u * u % (16 * k)
    by_cases hz : z < 8 * k
    · rw [Nat.mod_eq_of_lt (by omega : z + 8 * k < 16 * k)]; omega
    · rw [Nat.mod_eq_sub_mod (by omega : 16 * k ≤ z + 8 * k),
        Nat.mod_eq_of_lt (by omega : z + 8 * k - 16 * k < 16 * k)]
      omega
  have h2sum : (8 * k + 1) * Nat.totient (16 * k) ≤ 2 * sqSum (16 * k) := by
    calc (8 * k + 1) * Nat.totient (16 * k)
        = ∑ _u ∈ unitsFinset (16 * k), (8 * k + 1) := by
            rw [Finset.sum_const, card_unitsFinset, smul_eq_mul, mul_comm]
      _ ≤ ∑ u ∈ unitsFinset (16 * k), (u * u % (16 * k) + f u * f u % (16 * k)) :=
            Finset.sum_le_sum hpair
      _ = sqSum (16 * k) + ∑ u ∈ unitsFinset (16 * k), (f u * f u % (16 * k)) :=
            Finset.sum_add_distrib
      _ = 2 * sqSum (16 * k) := by rw [← hsum_eq]; ring
  rw [muR_eq_sqSum_div]
  have htot_pos : (0 : ℚ) < Nat.totient (16 * k) :=
    Nat.cast_pos.mpr (totient_pos_of_ge_two (by omega))
  have hr_pos : (0 : ℚ) < (16 * k : ℕ) := Nat.cast_pos.mpr (by omega)
  have h2sumQ : ((8 * k + 1 : ℕ) : ℚ) * (Nat.totient (16 * k) : ℚ) ≤
      2 * (sqSum (16 * k) : ℚ) := by exact_mod_cast h2sum
  rw [div_lt_div_iff₀ (by norm_num) (mul_pos hr_pos htot_pos)]
  push_cast at h2sumQ ⊢
  nlinarith

/-- Obstruction 1 corollary: `16 ∣ r ⟹ Δ_3(r) < 3 / 8`. -/
theorem delta3_lt_three_eighths_of_dvd_16 {r : ℕ} (hr : 16 ∣ r) (hrpos : 0 < r) :
    delta3 r < 3 / 8 := by
  have h := muR_gt_quarter_of_dvd_16 hr hrpos
  unfold delta3
  linarith

/-- Obstruction 2 (`p^2 ∣ r` for any odd prime `p ≥ 3`):
`muR r ≥ (p - 1) / (2 * p) ≥ 1 / 3` and `delta3 r ≤ 1 / 3`. -/
theorem muR_ge_of_odd_prime_sq_dvd {r p : ℕ} (hp : Nat.Prime p) (hp3 : 3 ≤ p)
    (hdvd : p * p ∣ r) (hrpos : 0 < r) :
    ((p - 1 : ℕ) : ℚ) / (2 * (p : ℚ)) ≤ muR r := by
  rcases hdvd with ⟨c, rfl⟩
  have hc : 1 ≤ c := by
    by_contra h0; have : c = 0 := by omega
    subst this; simp at hrpos
  set m := p * c
  have hr_eq : p * p * c = p * m := by ring
  have hm_pos : 0 < m := by positivity
  have hprime : ∀ q, Nat.Prime q → q ∣ p * m → q ∣ m := by
    intro q hq hqd
    rcases hq.dvd_mul.mp hqd with hqp | hqm
    · exact dvd_mul_of_dvd_left hqp c
    · exact hqm
  have hshift_sum : ∀ j ∈ Finset.range p,
      sqSum (p * m) = ∑ u ∈ unitsFinset (p * m),
        (((u + j * m) % (p * m)) * ((u + j * m) % (p * m)) % (p * m)) := by
    intro j hj
    have hjlt : j < p := Finset.mem_range.mp hj
    unfold sqSum
    symm
    refine Finset.sum_bij (fun u _ => (u + j * m) % (p * m)) ?_ ?_ ?_ (fun _ _ => rfl)
    · intro u hu
      simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
      exact ⟨Nat.mod_lt _ (by positivity),
        coprime_add_mul_of_prime_dvd hprime (coprime_of_mem_unitsFinset hu)⟩
    · intro u₁ hu₁ u₂ hu₂ heq
      have h1 := lt_of_mem_unitsFinset hu₁
      have h2 := lt_of_mem_unitsFinset hu₂
      have hjm : j * m < p * m := Nat.mul_lt_mul_of_pos_right hjlt hm_pos
      exact add_mod_eq_cancel h1 h2 hjm heq
    · intro y hy
      refine ⟨(y + (p - j) * m) % (p * m), ?_, ?_⟩
      · simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
        exact ⟨Nat.mod_lt _ (by positivity),
          coprime_add_mul_of_prime_dvd hprime (coprime_of_mem_unitsFinset hy)⟩
      · have hylt := lt_of_mem_unitsFinset hy
        rw [Nat.mod_add_mod]
        have hadd : y + (p - j) * m + j * m = y + p * m := by
          have : (p - j) * m + j * m = p * m := by
            rw [← Nat.add_mul, Nat.sub_add_cancel (le_of_lt hjlt)]
          omega
        rw [hadd, Nat.add_mod_right, Nat.mod_eq_of_lt hylt]
  have hfiber : ∀ u ∈ unitsFinset (p * m),
      p * (p - 1) / 2 * m ≤
        ∑ j ∈ Finset.range p,
          (((u + j * m) % (p * m)) * ((u + j * m) % (p * m)) % (p * m)) := by
    intro u hu
    have hcop_u : Nat.Coprime u p :=
      (coprime_of_mem_unitsFinset hu).coprime_dvd_right (dvd_mul_right p m)
    have hcop_2 : Nat.Coprime 2 p := by
      rw [Nat.coprime_comm]
      exact hp.coprime_iff_not_dvd.mpr (fun h => by
        have := Nat.le_of_dvd (by decide) h; omega)
    have hcop_2u : Nat.Coprime (2 * u) p := hcop_2.mul_left hcop_u
    set q₀ := (u * u % (p * m)) / m
    set z₀ := (u * u % (p * m)) % m
    have huu : u * u % (p * m) = q₀ * m + z₀ := by
      have hdm := Nat.div_add_mod (u * u % (p * m)) m
      rw [Nat.mul_comm] at hdm
      exact hdm.symm
    have hsq_j : ∀ j ∈ Finset.range p,
        ((u + j * m) % (p * m)) * ((u + j * m) % (p * m)) % (p * m) =
          ((q₀ + 2 * u * j) % p) * m + z₀ := by
      intro j _
      have hmod1 : ((u + j * m) % (p * m)) * ((u + j * m) % (p * m)) % (p * m) =
          (u + j * m) * (u + j * m) % (p * m) := by simp [Nat.mul_mod]
      rw [hmod1]
      have hexp : (u + j * m) * (u + j * m) = u * u + (2 * u * j) * m + (p * m) * (j * j * c) := by
        dsimp only [m]; ring
      rw [hexp, Nat.add_mul_mod_self_left, ← Nat.mod_add_mod, huu]
      have hre : q₀ * m + z₀ + 2 * u * j * m = (q₀ + 2 * u * j) * m + z₀ := by ring
      rw [hre]
      have hzlt : z₀ < m := Nat.mod_lt _ hm_pos
      have hdivp : (q₀ + 2 * u * j) = p * ((q₀ + 2 * u * j) / p) + (q₀ + 2 * u * j) % p :=
        (Nat.div_add_mod _ p).symm
      have hre2 : (q₀ + 2 * u * j) * m + z₀ =
          (p * m) * ((q₀ + 2 * u * j) / p) + (((q₀ + 2 * u * j) % p) * m + z₀) := by
        nlinarith [hdivp]
      rw [hre2, Nat.mul_add_mod]
      have hlt_pm : ((q₀ + 2 * u * j) % p) * m + z₀ < p * m := by
        have hrem : (q₀ + 2 * u * j) % p + 1 ≤ p := Nat.mod_lt _ (by omega)
        nlinarith
      exact Nat.mod_eq_of_lt hlt_pm
    rw [Finset.sum_congr rfl hsq_j]
    have hperm : ∑ j ∈ Finset.range p, (((q₀ + 2 * u * j) % p) * m + z₀) ≥
        ∑ k ∈ Finset.range p, k * m := by
      let g : ℕ → ℕ := fun j => (q₀ + 2 * u * j) % p
      have hg_inj : Set.InjOn g (Finset.range p) := by
        intro j₁ hj₁ j₂ hj₂ heq
        have hj1 : j₁ < p := Finset.mem_range.mp hj₁
        have hj2 : j₂ < p := Finset.mem_range.mp hj₂
        wlog hle : j₂ ≤ j₁ generalizing j₁ j₂
        · exact (this hj₂ hj₁ heq.symm hj2 hj1 (by omega)).symm
        have hdvd : p ∣ 2 * u * (j₁ - j₂) := by
          have hsub : 2 * u * (j₁ - j₂) = (q₀ + 2 * u * j₁) - (q₀ + 2 * u * j₂) := by
            have hle' : q₀ + 2 * u * j₂ ≤ q₀ + 2 * u * j₁ := by
              exact Nat.add_le_add_left (Nat.mul_le_mul_left _ hle) _
            zify [hle, hle']; ring
          rw [hsub]
          have d1 := Nat.div_add_mod (q₀ + 2 * u * j₁) p
          have d2 := Nat.div_add_mod (q₀ + 2 * u * j₂) p
          have hqle : (q₀ + 2 * u * j₂) / p ≤ (q₀ + 2 * u * j₁) / p :=
            Nat.div_le_div_right (Nat.add_le_add_left (Nat.mul_le_mul_left _ hle) _)
          have hle' : q₀ + 2 * u * j₂ ≤ q₀ + 2 * u * j₁ :=
            Nat.add_le_add_left (Nat.mul_le_mul_left _ hle) _
          refine ⟨(q₀ + 2 * u * j₁) / p - (q₀ + 2 * u * j₂) / p, ?_⟩
          have heq' : (q₀ + 2 * u * j₁) % p = (q₀ + 2 * u * j₂) % p := heq
          zify [hqle, hle'] at d1 d2 heq' ⊢
          linarith
        have hdj : p ∣ j₁ - j₂ := hcop_2u.symm.dvd_of_dvd_mul_left hdvd
        by_contra hne
        have := Nat.le_of_dvd (by omega) hdj; omega
      have hg_img : (Finset.range p).image g = Finset.range p := by
        refine Finset.eq_of_subset_of_card_le ?_ ?_
        · intro y hy
          rcases Finset.mem_image.mp hy with ⟨j, _, rfl⟩
          exact Finset.mem_range.mpr (Nat.mod_lt _ (by omega))
        · rw [Finset.card_image_of_injOn hg_inj]
      have hbij : ∑ j ∈ Finset.range p, g j * m = ∑ k ∈ Finset.range p, k * m := by
        conv_rhs => rw [← hg_img]
        exact (Finset.sum_image (f := fun k => k * m) (fun x hx y hy h => hg_inj hx hy h)).symm
      calc ∑ k ∈ Finset.range p, k * m
          = ∑ j ∈ Finset.range p, ((q₀ + 2 * u * j) % p) * m := hbij.symm
        _ ≤ ∑ j ∈ Finset.range p, (((q₀ + 2 * u * j) % p) * m + z₀) :=
            Finset.sum_le_sum fun _ _ => Nat.le_add_right _ _
    have htri : ∑ k ∈ Finset.range p, k * m = p * (p - 1) / 2 * m := by
      rw [← Finset.sum_mul, Finset.sum_range_id]
    omega
  have htotal : (p * (p - 1) / 2 * m) * Nat.totient (p * m) ≤ p * sqSum (p * m) := by
    calc (p * (p - 1) / 2 * m) * Nat.totient (p * m)
        = ∑ _u ∈ unitsFinset (p * m), (p * (p - 1) / 2 * m) := by
            rw [Finset.sum_const, card_unitsFinset, smul_eq_mul, mul_comm]
      _ ≤ ∑ u ∈ unitsFinset (p * m), ∑ j ∈ Finset.range p,
            (((u + j * m) % (p * m)) * ((u + j * m) % (p * m)) % (p * m)) :=
            Finset.sum_le_sum hfiber
      _ = ∑ j ∈ Finset.range p, ∑ u ∈ unitsFinset (p * m),
            (((u + j * m) % (p * m)) * ((u + j * m) % (p * m)) % (p * m)) :=
            Finset.sum_comm
      _ = ∑ _j ∈ Finset.range p, sqSum (p * m) :=
            Finset.sum_congr rfl fun j hj => (hshift_sum j hj).symm
      _ = p * sqSum (p * m) := by simp
  rw [hr_eq, muR_eq_sqSum_div]
  have h2div : 2 ∣ p * (p - 1) := by
    rcases Nat.even_or_odd p with ⟨k, hk⟩ | ⟨k, hk⟩
    · exact ⟨k * (p - 1), by rw [hk]; ring⟩
    · exact ⟨p * k, by rw [show p - 1 = 2 * k by omega]; ring⟩
  have htot_pos : (0 : ℚ) < Nat.totient (p * m) :=
    Nat.cast_pos.mpr (totient_pos_of_ge_two (by nlinarith))
  have hpm_pos : (0 : ℚ) < (p * m : ℕ) := Nat.cast_pos.mpr (by positivity)
  have hp_pos : (0 : ℚ) < p := Nat.cast_pos.mpr (by omega)
  have htotal2 : p * (p - 1) * m * Nat.totient (p * m) ≤ 2 * p * sqSum (p * m) := by
    have hmul := Nat.div_mul_cancel h2div
    have h2 : 2 * (p * (p - 1) / 2 * m * Nat.totient (p * m)) ≤ 2 * (p * sqSum (p * m)) :=
      Nat.mul_le_mul_left 2 htotal
    calc p * (p - 1) * m * Nat.totient (p * m)
        = (p * (p - 1) / 2 * 2) * m * Nat.totient (p * m) := by rw [hmul]
      _ = 2 * (p * (p - 1) / 2 * m * Nat.totient (p * m)) := by ring
      _ ≤ 2 * (p * sqSum (p * m)) := h2
      _ = 2 * p * sqSum (p * m) := by ring
  have htotal2Q : (p : ℚ) * ((p - 1 : ℕ) : ℚ) * (m : ℚ) * (Nat.totient (p * m) : ℚ) ≤
      2 * (p : ℚ) * (sqSum (p * m) : ℚ) := by exact_mod_cast htotal2
  rw [div_le_div_iff₀ (by positivity) (mul_pos hpm_pos htot_pos)]
  push_cast
  linarith

/-- Obstruction 2 corollary: if `p^2 ∣ r` for any odd prime `p ≥ 3`, then
`muR r ≥ 1 / 3` and `delta3 r ≤ 1 / 3`. -/
theorem delta3_le_third_of_odd_prime_sq_dvd {r p : ℕ} (hp : Nat.Prime p) (hp3 : 3 ≤ p)
    (hdvd : p * p ∣ r) (hrpos : 0 < r) : delta3 r ≤ 1 / 3 := by
  have h := muR_ge_of_odd_prime_sq_dvd hp hp3 hdvd hrpos
  have h13 : (1 : ℚ) / 3 ≤ ((p - 1 : ℕ) : ℚ) / (2 * (p : ℚ)) := by
    rw [div_le_div_iff₀ (by norm_num) (by positivity)]
    have hpQ : (3 : ℚ) ≤ p := by exact_mod_cast hp3
    rw [Nat.cast_sub (by omega : 1 ≤ p), Nat.cast_one]
    linarith
  unfold delta3
  linarith

/-- Elementary sum lower bound for `n` distinct natural numbers:
any injective map `f : Finset.range n → ℕ` has sum `≥ n * (n - 1) / 2`. -/
theorem sum_ge_tri_of_injOn {S : Finset ℕ} {f : ℕ → ℕ}
    (hinj : Set.InjOn f S) : S.card * (S.card - 1) / 2 ≤ ∑ a ∈ S, f a := by
  have hcard : (S.image f).card = S.card := Finset.card_image_of_injOn hinj
  have hsum_img : ∑ x ∈ S.image f, x = ∑ a ∈ S, f a :=
    Finset.sum_image (fun x hx y hy h => hinj hx hy h)
  rw [← hsum_img]
  suffices h : ∀ T : Finset ℕ, T.card * (T.card - 1) / 2 ≤ ∑ x ∈ T, x by
    simpa [hcard] using h (S.image f)
  intro T
  induction T using Finset.strongInduction with
  | H T ih =>
    by_cases hne : T.Nonempty
    · set m := T.max' hne
      have hm : m ∈ T := Finset.max'_mem T hne
      have hsub : T.erase m ⊂ T := Finset.erase_ssubset hm
      have hih := ih (T.erase m) hsub
      have hcm : (T.erase m).card = T.card - 1 := Finset.card_erase_of_mem hm
      have hge : T.card - 1 ≤ m := by
        have hsub_range : T ⊆ Finset.range (m + 1) := by
          intro x hx
          exact Finset.mem_range.mpr (Nat.lt_succ_of_le (Finset.le_max' T x hx))
        have := Finset.card_le_card hsub_range
        rw [Finset.card_range] at this
        omega
      have hsum_eq : ∑ x ∈ T, x = ∑ x ∈ T.erase m, x + m :=
        (Finset.sum_erase_add T id hm).symm
      rw [hsum_eq]
      rw [hcm] at hih
      have hstep :
          T.card * (T.card - 1) / 2 =
            (T.card - 1) * (T.card - 1 - 1) / 2 + (T.card - 1) := by
        have htc : 1 ≤ T.card := Finset.card_pos.mpr hne
        obtain ⟨k, hk⟩ : ∃ k, T.card = k + 1 := ⟨T.card - 1, by omega⟩
        rw [hk]
        cases k with
        | zero => simp
        | succ n =>
          simp only [Nat.add_sub_cancel]
          have : (n + 1 + 1) * (n + 1) = (n + 1) * n + 2 * (n + 1) := by ring
          omega
      omega
    · rw [Finset.not_nonempty_iff_eq_empty.mp hne]
      simp

/-- Strict version when every image element is positive (`≥ 1`):
`S.card * (S.card + 1) / 2 ≤ ∑ a ∈ S, f a`. -/
theorem sum_ge_tri_pos_of_injOn {S : Finset ℕ} {f : ℕ → ℕ}
    (hinj : Set.InjOn f S) (hpos : ∀ a ∈ S, 1 ≤ f a) :
    S.card * (S.card + 1) / 2 ≤ ∑ a ∈ S, f a := by
  have hinj' : Set.InjOn (fun a => f a - 1) S := by
    intro a₁ ha₁ a₂ ha₂ heq
    dsimp only at heq
    have h1 := hpos a₁ ha₁
    have h2 := hpos a₂ ha₂
    exact hinj ha₁ ha₂ (by omega)
  have h1 := sum_ge_tri_of_injOn hinj'
  have h2 : ∑ a ∈ S, f a = (∑ a ∈ S, (f a - 1)) + S.card := by
    calc ∑ a ∈ S, f a = ∑ a ∈ S, ((f a - 1) + 1) :=
          Finset.sum_congr rfl fun a ha => by have := hpos a ha; omega
      _ = (∑ a ∈ S, (f a - 1)) + S.card := by rw [Finset.sum_add_distrib]; simp
  have hstep : S.card * (S.card + 1) / 2 = S.card * (S.card - 1) / 2 + S.card := by
    cases h : S.card with
    | zero => simp
    | succ k =>
      simp only [Nat.add_sub_cancel]
      have : (k + 1) * (k + 1 + 1) = (k + 1) * k + 2 * (k + 1) := by ring
      omega
  omega

/-- Obstruction 3 (`p ∣ r`, `p ≥ 5` prime, `p ∤ r / p`):
`muR r > (p - 3) / (4 * p)` and `delta3 r < (3 * p + 3) / (8 * p)`. -/
theorem muR_gt_of_prime_ge_5_exact_dvd {p B : ℕ} (hp : Nat.Prime p) (hp5 : 5 ≤ p)
    (hBpos : 1 ≤ B) (hcop : Nat.Coprime p B) :
    ((p - 3 : ℕ) : ℚ) / (4 * (p : ℚ)) < muR (p * B) := by
  have hp_odd : p % 2 = 1 := by
    have := hp.eq_two_or_odd
    omega
  set m := (p - 1) / 2
  have hm_eq : 2 * m = p - 1 := by omega
  have hphi : Nat.totient (p * B) = (p - 1) * Nat.totient B := by
    rw [Nat.totient_mul hcop, Nat.totient_prime hp]
  have hB_tot_pos : 0 < Nat.totient B := Nat.totient_pos.mpr (by omega)
  -- Partition `unitsFinset (p * B)` by `u % B ∈ unitsFinset B`
  have hpart : sqSum (p * B) = ∑ b ∈ unitsFinset B,
      ∑ u ∈ (unitsFinset (p * B)).filter (fun u => u % B = b), (u * u % (p * B)) := by
    unfold sqSum
    symm
    refine Finset.sum_fiberwise_of_maps_to ?_ _
    intro u hu
    simp only [unitsFinset, Finset.mem_filter, Finset.mem_range] at hu ⊢
    refine ⟨Nat.mod_lt u (by omega), ?_⟩
    have hcuB : Nat.Coprime u B := hu.2.coprime_dvd_right (dvd_mul_left B p)
    exact (coprime_mod_left_iff u B).mpr hcuB
  -- For each `b ∈ unitsFinset B`, lower-bound its fiber sum strictly above `B * m * (m - 1)`
  have hfiber : ∀ b ∈ unitsFinset B,
      B * (m * (m - 1)) + 1 ≤
        ∑ u ∈ (unitsFinset (p * B)).filter (fun u => u % B = b), (u * u % (p * B)) := by
    intro b hb
    set Fb := (unitsFinset (p * B)).filter (fun u => u % B = b)
    have hblt : b < B := lt_of_mem_unitsFinset hb
    have hbcop : Nat.Coprime b B := coprime_of_mem_unitsFinset hb
    -- Lift any `a ∈ Icc 1 (p - 1)` to its unique CRT representative `crt a ∈ Fb`
    let crt : ℕ → ℕ := fun a => (Nat.chineseRemainder hcop a b).val % (p * B)
    have hcrt_modp : ∀ a, crt a % p = a % p := by
      intro a
      have h1 := (Nat.chineseRemainder hcop a b).2.1
      have h2 : crt a % p = (Nat.chineseRemainder hcop a b).val % p :=
        Nat.mod_mod_of_dvd _ (dvd_mul_right p B)
      rw [h2]
      exact h1
    have hcrt_modB : ∀ a, crt a % B = b % B := by
      intro a
      have h1 := (Nat.chineseRemainder hcop a b).2.2
      have h2 : crt a % B = (Nat.chineseRemainder hcop a b).val % B :=
        Nat.mod_mod_of_dvd _ (dvd_mul_left B p)
      rw [h2]
      exact h1
    have hcrt_mem : ∀ a ∈ Finset.Icc 1 (p - 1), crt a ∈ Fb := by
      intro a ha
      simp only [Finset.mem_Icc] at ha
      simp only [Fb, unitsFinset, Finset.mem_filter, Finset.mem_range]
      refine ⟨⟨Nat.mod_lt _ (by positivity), ?_⟩, ?_⟩
      · refine Nat.Coprime.mul_right ?_ ?_
        · rw [← coprime_mod_left_iff, hcrt_modp, Nat.mod_eq_of_lt (by omega)]
          exact (hp.coprime_iff_not_dvd.mpr fun h => by
            have := Nat.le_of_dvd (by omega) h; omega).symm
        · rw [← coprime_mod_left_iff, hcrt_modB, Nat.mod_eq_of_lt hblt]
          exact hbcop
      · rw [hcrt_modB, Nat.mod_eq_of_lt hblt]
    -- The two halves `Icc 1 m` and `Icc (m + 1) (p - 1)` map disjointly into `Fb`
    set H1 := (Finset.Icc 1 m).image crt
    set H2 := (Finset.Icc (m + 1) (p - 1)).image crt
    have hH1_sub : H1 ⊆ Fb := by
      intro u hu
      rcases Finset.mem_image.mp hu with ⟨a, ha, rfl⟩
      exact hcrt_mem a (Finset.mem_Icc.mpr ⟨(Finset.mem_Icc.mp ha).1,
        by have := (Finset.mem_Icc.mp ha).2; omega⟩)
    have hH2_sub : H2 ⊆ Fb := by
      intro u hu
      rcases Finset.mem_image.mp hu with ⟨a, ha, rfl⟩
      exact hcrt_mem a (Finset.mem_Icc.mpr ⟨by have := (Finset.mem_Icc.mp ha).1; omega,
        (Finset.mem_Icc.mp ha).2⟩)
    have hdisjH : Disjoint H1 H2 := by
      rw [Finset.disjoint_left]
      intro u hu1 hu2
      rcases Finset.mem_image.mp hu1 with ⟨a₁, ha₁, rfl⟩
      rcases Finset.mem_image.mp hu2 with ⟨a₂, ha₂, heq⟩
      have h1 := Finset.mem_Icc.mp ha₁
      have h2 := Finset.mem_Icc.mp ha₂
      have hm1 := congrArg (· % p) heq
      rw [hcrt_modp, hcrt_modp, Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at hm1
      omega
    have hcrt_inj1 : Set.InjOn crt (Finset.Icc 1 m) := by
      intro a₁ ha₁ a₂ ha₂ heq
      have h1 := Finset.mem_Icc.mp ha₁
      have h2 := Finset.mem_Icc.mp ha₂
      have hm1 := congrArg (· % p) heq
      rw [hcrt_modp, hcrt_modp, Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at hm1
      exact hm1
    have hcrt_inj2 : Set.InjOn crt (Finset.Icc (m + 1) (p - 1)) := by
      intro a₁ ha₁ a₂ ha₂ heq
      have h1 := Finset.mem_Icc.mp ha₁
      have h2 := Finset.mem_Icc.mp ha₂
      have hm1 := congrArg (· % p) heq
      rw [hcrt_modp, hcrt_modp, Nat.mod_eq_of_lt (by omega), Nat.mod_eq_of_lt (by omega)] at hm1
      exact hm1
    -- On `Icc 1 m`, `a ↦ (crt a * crt a % (p * B)) / B` is injective!
    have ht_inj : Set.InjOn (fun a => (crt a * crt a % (p * B)) / B) (Finset.Icc 1 m) := by
      intro a₁ ha₁ a₂ ha₂ heq
      dsimp only at heq
      have h1 := Finset.mem_Icc.mp ha₁
      have h2 := Finset.mem_Icc.mp ha₂
      have hmodB1 : (crt a₁ * crt a₁ % (p * B)) % B = b * b % B := by
        rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B p), Nat.mul_mod, hcrt_modB,
          Nat.mod_eq_of_lt hblt]
      have hmodB2 : (crt a₂ * crt a₂ % (p * B)) % B = b * b % B := by
        rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B p), Nat.mul_mod, hcrt_modB,
          Nat.mod_eq_of_lt hblt]
      have hsq_eq : crt a₁ * crt a₁ % (p * B) = crt a₂ * crt a₂ % (p * B) := by
        have d1 := Nat.div_add_mod (crt a₁ * crt a₁ % (p * B)) B
        have d2 := Nat.div_add_mod (crt a₂ * crt a₂ % (p * B)) B
        rw [heq, hmodB1, ← hmodB2] at d1
        linarith
      have hmodp_eq : a₁ * a₁ % p = a₂ * a₂ % p := by
        have hmp := congrArg (· % p) hsq_eq
        rw [Nat.mod_mod_of_dvd _ (dvd_mul_right p B),
          Nat.mod_mod_of_dvd _ (dvd_mul_right p B),
          Nat.mul_mod (crt a₁), Nat.mul_mod (crt a₂), hcrt_modp a₁, hcrt_modp a₂,
          Nat.mod_eq_of_lt (by omega : a₁ < p), Nat.mod_eq_of_lt (by omega : a₂ < p)] at hmp
        simpa [Nat.mul_mod] using hmp
      exact eq_of_sq_mod_prime_le_half hp h1.1 h1.2 h2.1 h2.2 hmodp_eq
    -- Same square for `p - a` as for `a`!
    have hmirror : ∀ a ∈ Finset.Icc 1 m,
        crt (p - a) * crt (p - a) % (p * B) = crt a * crt a % (p * B) := by
      intro a ha
      have ha' := Finset.mem_Icc.mp ha
      have h1 : (crt (p - a) * crt (p - a)) ≡ (crt a * crt a) [MOD p] := by
        rw [Nat.ModEq, Nat.mul_mod (crt (p - a)), Nat.mul_mod (crt a),
          hcrt_modp (p - a), hcrt_modp a,
          Nat.mod_eq_of_lt (by omega : p - a < p), Nat.mod_eq_of_lt (by omega : a < p)]
        exact sub_sq_mod_eq (by omega : a ≤ p)
      have h2 : (crt (p - a) * crt (p - a)) ≡ (crt a * crt a) [MOD B] := by
        rw [Nat.ModEq, Nat.mul_mod (crt (p - a)), Nat.mul_mod (crt a),
          hcrt_modB (p - a), hcrt_modB a]
      exact (Nat.modEq_and_modEq_iff_modEq_mul hcop).mp ⟨h1, h2⟩
    have hsum_H1_eq_H2 : ∑ u ∈ H2, (u * u % (p * B)) = ∑ u ∈ H1, (u * u % (p * B)) := by
      rw [Finset.sum_image hcrt_inj2, Finset.sum_image hcrt_inj1]
      refine Finset.sum_bij (fun a _ => p - a) ?_ ?_ ?_ ?_
      · intro a ha
        have := Finset.mem_Icc.mp ha
        exact Finset.mem_Icc.mpr ⟨by omega, by omega⟩
      · intro a₁ ha₁ a₂ ha₂ heq
        have := Finset.mem_Icc.mp ha₁
        have := Finset.mem_Icc.mp ha₂
        omega
      · intro a ha
        have := Finset.mem_Icc.mp ha
        exact ⟨p - a, Finset.mem_Icc.mpr ⟨by omega, by omega⟩, by omega⟩
      · intro a ha
        have := Finset.mem_Icc.mp ha
        have hpa : p - a ∈ Finset.Icc 1 m := Finset.mem_Icc.mpr ⟨by omega, by omega⟩
        have hm' := hmirror (p - a) hpa
        rwa [Nat.sub_sub_self (by omega : a ≤ p)] at hm'
    have hH1_sum_ge : 2 * (∑ u ∈ H1, (u * u % (p * B))) ≤ ∑ u ∈ Fb, (u * u % (p * B)) := by
      have hunion_sub : H1 ∪ H2 ⊆ Fb := Finset.union_subset hH1_sub hH2_sub
      calc 2 * (∑ u ∈ H1, (u * u % (p * B)))
          = (∑ u ∈ H1, (u * u % (p * B))) + (∑ u ∈ H2, (u * u % (p * B))) := by
              rw [hsum_H1_eq_H2]; ring
        _ = ∑ u ∈ H1 ∪ H2, (u * u % (p * B)) := (Finset.sum_union hdisjH).symm
        _ ≤ ∑ u ∈ Fb, (u * u % (p * B)) :=
              Finset.sum_le_sum_of_subset_of_nonneg hunion_sub (fun _ _ _ => Nat.zero_le _)
    have hcard_Icc : (Finset.Icc 1 m).card = m := by simp
    have h2div_m : 2 ∣ m * (m - 1) := by
      rcases Nat.even_or_odd m with ⟨k, hk⟩ | ⟨k, hk⟩
      · exact ⟨k * (m - 1), by rw [hk]; ring⟩
      · exact ⟨m * k, by rw [show m - 1 = 2 * k by omega]; ring⟩
    by_cases hB1 : B = 1
    · subst hB1
      have ht_pos : ∀ a ∈ Finset.Icc 1 m, 1 ≤ (crt a * crt a % (p * 1)) / 1 := by
        intro a ha
        simp only [Nat.div_one, Nat.mul_one]
        have ha' := Finset.mem_Icc.mp ha
        have hcp : Nat.Coprime (crt a) p := by
          have hm' := hcrt_mem a (Finset.mem_Icc.mpr ⟨ha'.1, by omega⟩)
          have hmem := (Finset.mem_filter.mp hm').1
          simpa using coprime_of_mem_unitsFinset hmem
        have hsq := hcp.mul_left hcp
        by_contra h0
        have hdv : p ∣ crt a * crt a := Nat.dvd_of_mod_eq_zero (by omega)
        have := Nat.dvd_gcd hdv (dvd_refl p)
        rw [hsq.gcd_eq_one] at this
        exact hp.not_dvd_one this
      have htri := sum_ge_tri_pos_of_injOn ht_inj ht_pos
      rw [hcard_Icc] at htri
      rw [Finset.sum_image hcrt_inj1] at hH1_sum_ge
      have h1 : m * (m + 1) ≤ 2 * ∑ a ∈ Finset.Icc 1 m, (crt a * crt a % (p * 1)) := by
        have h2d : 2 ∣ m * (m + 1) := by
          rcases Nat.even_or_odd m with ⟨k, hk⟩ | ⟨k, hk⟩
          · exact ⟨k * (m + 1), by rw [hk]; ring⟩
          · exact ⟨m * (k + 1), by rw [show m + 1 = 2 * (k + 1) by omega]; ring⟩
        have hmul := Nat.div_mul_cancel h2d
        simp only [Nat.div_one] at htri
        omega
      have hm_ge2 : 2 ≤ m := by omega
      have h2 : 1 * (m * (m - 1)) + 1 ≤ m * (m + 1) := by
        zify [show 1 ≤ m by omega]; nlinarith
      omega
    · have hB2 : 2 ≤ B := by omega
      have hqpos : 1 ≤ b * b % B := by
        have hsq : Nat.Coprime (b * b) B := hbcop.mul_left hbcop
        by_contra h0
        have hdv : B ∣ b * b := Nat.dvd_of_mod_eq_zero (by omega)
        have := Nat.dvd_gcd hdv (dvd_refl B)
        rw [hsq.gcd_eq_one] at this
        have := Nat.eq_one_of_dvd_one this
        omega
      have htri := sum_ge_tri_of_injOn ht_inj
      rw [hcard_Icc] at htri
      have hsum_H1 : B * (m * (m - 1) / 2) + m ≤
          ∑ a ∈ Finset.Icc 1 m, (crt a * crt a % (p * B)) := by
        have hdec : ∀ a ∈ Finset.Icc 1 m,
            B * ((crt a * crt a % (p * B)) / B) + 1 ≤ crt a * crt a % (p * B) := by
          intro a _
          have hdm := Nat.div_add_mod (crt a * crt a % (p * B)) B
          have hmodB : (crt a * crt a % (p * B)) % B = b * b % B := by
            rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B p), Nat.mul_mod, hcrt_modB,
              Nat.mod_eq_of_lt hblt]
          omega
        calc B * (m * (m - 1) / 2) + m
            ≤ B * (∑ a ∈ Finset.Icc 1 m, (crt a * crt a % (p * B)) / B) + m :=
              Nat.add_le_add_right (Nat.mul_le_mul_left B htri) m
          _ = ∑ a ∈ Finset.Icc 1 m, (B * ((crt a * crt a % (p * B)) / B) + 1) := by
              rw [Finset.sum_add_distrib, ← Finset.mul_sum, Finset.sum_const, hcard_Icc]
              simp
          _ ≤ ∑ a ∈ Finset.Icc 1 m, (crt a * crt a % (p * B)) := Finset.sum_le_sum hdec
      rw [Finset.sum_image hcrt_inj1] at hH1_sum_ge
      have hmul := Nat.div_mul_cancel h2div_m
      have hm_ge2 : 2 ≤ m := by omega
      have : 2 * (B * (m * (m - 1) / 2) + m) = B * (m * (m - 1)) + 2 * m := by
        calc 2 * (B * (m * (m - 1) / 2) + m)
            = B * (m * (m - 1) / 2 * 2) + 2 * m := by ring
          _ = B * (m * (m - 1)) + 2 * m := by rw [hmul]
      omega
  have htotal : (B * (m * (m - 1)) + 1) * Nat.totient B ≤ sqSum (p * B) := by
    rw [hpart]
    calc (B * (m * (m - 1)) + 1) * Nat.totient B
        = ∑ _b ∈ unitsFinset B, (B * (m * (m - 1)) + 1) := by
            rw [Finset.sum_const, card_unitsFinset, smul_eq_mul, mul_comm]
      _ ≤ ∑ b ∈ unitsFinset B,
            ∑ u ∈ (unitsFinset (p * B)).filter (fun u => u % B = b), (u * u % (p * B)) :=
            Finset.sum_le_sum hfiber
  rw [muR_eq_sqSum_div, hphi]
  have htotB_pos : (0 : ℚ) < Nat.totient B := Nat.cast_pos.mpr hB_tot_pos
  have hp_pos : (0 : ℚ) < p := Nat.cast_pos.mpr (by omega)
  have hB_pos : (0 : ℚ) < B := Nat.cast_pos.mpr (by omega)
  have hp1_pos : (0 : ℚ) < ((p - 1 : ℕ) : ℚ) := Nat.cast_pos.mpr (by omega)
  have hdenom_pos : (0 : ℚ) < ((p * B : ℕ) : ℚ) * (((p - 1) * Nat.totient B : ℕ) : ℚ) := by
    push_cast; positivity
  rw [div_lt_div_iff₀ (by positivity) hdenom_pos]
  have htotalQ : ((B * (m * (m - 1)) + 1 : ℕ) : ℚ) * (Nat.totient B : ℚ) ≤
      (sqSum (p * B) : ℚ) := by exact_mod_cast htotal
  have hmQ : (2 : ℚ) * m = (p : ℚ) - 1 := by
    have : (2 * m : ℕ) = p - 1 := hm_eq
    have hsub : ((p - 1 : ℕ) : ℚ) = (p : ℚ) - 1 := by
      rw [Nat.cast_sub (by omega : 1 ≤ p), Nat.cast_one]
    exact_mod_cast (show (2 * m : ℕ) = p - 1 from hm_eq) ▸ hsub
  have hm1Q : ((m - 1 : ℕ) : ℚ) = (m : ℚ) - 1 := by
    rw [Nat.cast_sub (by omega : 1 ≤ m), Nat.cast_one]
  have hp3Q : ((p - 3 : ℕ) : ℚ) = (p : ℚ) - 3 := by
    rw [Nat.cast_sub (by omega : 3 ≤ p)]; norm_num
  have hp1Q : ((p - 1 : ℕ) : ℚ) = (p : ℚ) - 1 := by
    rw [Nat.cast_sub (by omega : 1 ≤ p), Nat.cast_one]
  push_cast at htotalQ ⊢
  rw [hm1Q] at htotalQ
  rw [hp3Q, hp1Q]
  have h4m : (4 : ℚ) * ((m : ℚ) * ((m : ℚ) - 1)) = ((p : ℚ) - 1) * ((p : ℚ) - 3) := by
    nlinarith [hmQ]
  have hprod_pos : (0 : ℚ) < (p : ℚ) * (Nat.totient B : ℚ) := mul_pos hp_pos htotB_pos
  have hstep1 : ((p : ℚ) - 3) * ((p : ℚ) * (B : ℚ) * (((p : ℚ) - 1) * (Nat.totient B : ℚ))) =
      4 * (p : ℚ) * ((B : ℚ) * ((m : ℚ) * ((m : ℚ) - 1)) * (Nat.totient B : ℚ)) := by
    linear_combination (p : ℚ) * (B : ℚ) * (Nat.totient B : ℚ) * (-h4m)
  nlinarith [htotalQ, hstep1, hprod_pos]

/-- Obstruction 3 corollary: if a prime `p ≥ 5` divides `r`, then
`delta3 r < (3 * p + 3) / (8 * p)`. -/
theorem delta3_lt_of_prime_ge_5_dvd {r p : ℕ} (hp : Nat.Prime p) (hp5 : 5 ≤ p)
    (hdvd : p ∣ r) (hrpos : 0 < r) :
    delta3 r < (3 * (p : ℚ) + 3) / (8 * (p : ℚ)) := by
  by_cases hsq : p * p ∣ r
  · have hle := delta3_le_third_of_odd_prime_sq_dvd hp (by omega) hsq hrpos
    have hlt : (1 : ℚ) / 3 < (3 * (p : ℚ) + 3) / (8 * (p : ℚ)) := by
      rw [div_lt_div_iff₀ (by norm_num) (by positivity)]
      have hpQ : (5 : ℚ) ≤ p := by exact_mod_cast hp5
      linarith
    linarith
  · rcases hdvd with ⟨B, rfl⟩
    have hBpos : 1 ≤ B := by
      by_contra h0; have : B = 0 := by omega
      subst this; simp at hrpos
    have hcop : Nat.Coprime p B :=
      hp.coprime_iff_not_dvd.mpr fun h => hsq (mul_dvd_mul_left p h)
    have hmu := muR_gt_of_prime_ge_5_exact_dvd hp hp5 hBpos hcop
    unfold delta3
    have hpQ : (0 : ℚ) < p := Nat.cast_pos.mpr (by omega)
    have hp3Q : ((p - 3 : ℕ) : ℚ) = (p : ℚ) - 3 := by
      rw [Nat.cast_sub (by omega : 3 ≤ p)]; norm_num
    rw [hp3Q] at hmu
    have hrew : (1 - ((p : ℚ) - 3) / (4 * (p : ℚ))) / 2 =
        (3 * (p : ℚ) + 3) / (8 * (p : ℚ)) := by
      field_simp [ne_of_gt hpQ]; ring
    linarith

/-- Any `r ≥ 2` not dividing `24` satisfies at least one of the three CRT obstructions:
`16 ∣ r`, `9 ∣ r`, or `∃ prime p ≥ 5, p ∣ r`. -/
theorem obstruction_of_not_dvd_24 {r : ℕ} (hr : 2 ≤ r) (hndvd : ¬ (r ∣ 24)) :
    16 ∣ r ∨ 9 ∣ r ∨ ∃ p, Nat.Prime p ∧ 5 ≤ p ∧ p ∣ r := by
  by_contra hnone
  push Not at hnone
  rcases hnone with ⟨h16, h9, hge5⟩
  -- Every prime factor of `r` is `2` or `3`.
  -- Write `r = 2^a * 3^b * m` or simply bound by `2^3 * 3^1 = 24` via factorization.
  have hall23 : ∀ p, Nat.Prime p → p ∣ r → p = 2 ∨ p = 3 := by
    intro p hp hpd
    have hlt5 : p < 5 := by
      by_contra h5
      exact hge5 p hp (by omega) hpd
    have hge2 := hp.two_le
    interval_cases p
    · exact Or.inl rfl
    · exact Or.inr rfl
    · exact absurd hp (by decide)
  -- Strip factors of 2 (at most 3) and 3 (at most 1)
  have hstrip : ∀ n : ℕ, 1 ≤ n → (∀ p, Nat.Prime p → p ∣ n → p = 2 ∨ p = 3) →
      ¬ (16 ∣ n) → ¬ (9 ∣ n) → n ∣ 24 := by
    intro n hn hall hn16 hn9
    have h2 : n % 8 = 0 ∨ n % 4 = 0 ∨ n % 2 = 0 ∨ n % 2 = 1 := by omega
    -- Simply factor out the largest power of 2 and 3 dividing `n`
    let k2 := if 8 ∣ n then 8 else if 4 ∣ n then 4 else if 2 ∣ n then 2 else 1
    let k3 := if 3 ∣ n then 3 else 1
    have hk2_dvd : k2 ∣ n := by
      dsimp only [k2]
      split_ifs with h8 h4 h2' <;> first | exact h8 | exact h4 | exact h2' | exact one_dvd n
    have hk3_dvd : k3 ∣ n := by
      dsimp only [k3]
      split_ifs with h3 <;> first | exact h3 | exact one_dvd n
    have hk2_24 : k2 ∣ 8 := by
      dsimp only [k2]
      split_ifs <;> decide
    have hk3_3 : k3 ∣ 3 := by
      dsimp only [k3]
      split_ifs <;> decide
    have hcop23 : Nat.Coprime k2 k3 := by
      dsimp only [k2, k3]
      split_ifs <;> decide
    have hk23_dvd : k2 * k3 ∣ n := hcop23.mul_dvd_of_dvd_of_dvd hk2_dvd hk3_dvd
    rcases hk23_dvd with ⟨q, hq⟩
    have hq1 : q = 1 := by
      by_contra hqne1
      have hqpos : 2 ≤ q := by
        have : q ≠ 0 := by intro h0; subst h0; simp at hq; omega
        omega
      obtain ⟨p, hp, hpq⟩ := Nat.exists_prime_and_dvd (by omega : q ≠ 1)
      have hpn : p ∣ n := hq ▸ dvd_mul_of_dvd_right hpq _
      rcases hall p hp hpn with rfl | rfl
      · have h2k2 : 2 * k2 ∣ n := by
          rcases hpq with ⟨t, rfl⟩
          exact ⟨k3 * t, by rw [hq]; ring⟩
        by_cases h8 : 8 ∣ n
        · have hk2 : k2 = 8 := by simp [k2, h8]
          rw [hk2] at h2k2; exact hn16 (by simpa using h2k2)
        · by_cases h4 : 4 ∣ n
          · have hk2 : k2 = 4 := by simp [k2, h8, h4]
            rw [hk2] at h2k2; exact h8 (by simpa using h2k2)
          · by_cases h2' : 2 ∣ n
            · have hk2 : k2 = 2 := by simp [k2, h8, h4, h2']
              rw [hk2] at h2k2; exact h4 (by simpa using h2k2)
            · have hk2 : k2 = 1 := by simp [k2, h8, h4, h2']
              rw [hk2] at h2k2; exact h2' (by simpa using h2k2)
      · have h3k3 : 3 * k3 ∣ n := by
          rcases hpq with ⟨t, rfl⟩
          exact ⟨k2 * t, by rw [hq]; ring⟩
        by_cases h3 : 3 ∣ n
        · have hk3 : k3 = 3 := by simp [k3, h3]
          rw [hk3] at h3k3; exact hn9 (by simpa using h3k3)
        · have hk3 : k3 = 1 := by simp [k3, h3]
          rw [hk3] at h3k3; exact h3 (by simpa using h3k3)
    rw [hq, hq1, mul_one]
    exact mul_dvd_mul hk2_24 hk3_3
  exact hndvd (hstrip r (by omega) hall23 h16 h9)

/-- Universal `< 9 / 20` cap for ALL `r ≥ 2` not dividing `24`! -/
theorem delta3_lt_nine_twentieths_of_not_dvd_24 {r : ℕ} (hr : 2 ≤ r) (hndvd : ¬ (r ∣ 24)) :
    delta3 r < 9 / 20 := by
  rcases obstruction_of_not_dvd_24 hr hndvd with h16 | h9 | ⟨p, hp, hp5, hpr⟩
  · have := delta3_lt_three_eighths_of_dvd_16 h16 (by omega)
    linarith
  · have := delta3_le_third_of_odd_prime_sq_dvd Nat.prime_three le_rfl h9 (by omega)
    linarith
  · have h := delta3_lt_of_prime_ge_5_dvd hp hp5 hpr (by omega)
    have hle : (3 * (p : ℚ) + 3) / (8 * (p : ℚ)) ≤ 9 / 20 := by
      rw [div_le_div_iff₀ (by positivity) (by norm_num)]
      have hpQ : (5 : ℚ) ≤ p := by exact_mod_cast hp5
      linarith
    linarith

/-- **THE MODULAR 24 EXTREMALITY THEOREM (Unique Global Maximum over ALL `r ≥ 2`):**
`r = 24` is the strictly unique global maximizer of `Δ_3(r)` with `Δ_3(24) = 23 / 48`. -/
theorem delta3_unique_global_max_24 {r : ℕ} (hr : 2 ≤ r) (hne : r ≠ 24) :
    delta3 r < delta3 24 := by
  rw [delta3_24]
  by_cases hdvd : r ∣ 24
  · rw [delta3_carmichael2 hr hdvd]
    have hle : r ≤ 12 := by
      rcases mem_divisors_24 hdvd with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
    have hr_pos : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
    have hleQ : (r : ℚ) ≤ 12 := by exact_mod_cast hle
    have hinv : (1 : ℚ) / 12 ≤ 1 / (r : ℚ) := by
      rw [div_le_div_iff₀ (by norm_num) hr_pos]; linarith
    linarith
  · have := delta3_lt_nine_twentieths_of_not_dvd_24 hr hdvd
    linarith

/-- **Unique Second Place over ALL `r ≥ 2`:**
`r = 12` is the strictly unique #2 maximizer of `Δ_3(r)` with `Δ_3(12) = 11 / 24`. -/
theorem delta3_unique_second_12 {r : ℕ} (hr : 2 ≤ r) (hne24 : r ≠ 24) (hne12 : r ≠ 12) :
    delta3 r < delta3 12 := by
  rw [delta3_12]
  by_cases hdvd : r ∣ 24
  · rw [delta3_carmichael2 hr hdvd]
    have hle : r ≤ 8 := by
      rcases mem_divisors_24 hdvd with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
    have hr_pos : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
    have hleQ : (r : ℚ) ≤ 8 := by exact_mod_cast hle
    have hinv : (1 : ℚ) / 8 ≤ 1 / (r : ℚ) := by
      rw [div_le_div_iff₀ (by norm_num) hr_pos]; linarith
    linarith
  · have := delta3_lt_nine_twentieths_of_not_dvd_24 hr hdvd
    linarith

/-- Exact values of `Δ_3` on all 8 sporadic `5 * B` (`B ∣ 24`) candidates. -/
theorem delta3_40 : delta3 40 = 7 / 16 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 40 = 80 := by decide
  have ht : Nat.totient 40 = 16 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(15) = 5 / 12`. -/
theorem delta3_15 : delta3 15 = 5 / 12 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 15 = 20 := by decide
  have ht : Nat.totient 15 = 8 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(120) = 19 / 48`. -/
theorem delta3_120 : delta3 120 = 19 / 48 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 120 = 800 := by decide
  have ht : Nat.totient 120 = 32 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(20) = 3 / 8`. -/
theorem delta3_20 : delta3 20 = 3 / 8 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 20 = 40 := by decide
  have ht : Nat.totient 20 = 8 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(30) = 1 / 3`. -/
theorem delta3_30 : delta3 30 = 1 / 3 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 30 = 80 := by decide
  have ht : Nat.totient 30 = 8 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(60) = 7 / 24`. -/
theorem delta3_60 : delta3 60 = 7 / 24 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 60 = 400 := by decide
  have ht : Nat.totient 60 = 16 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(5) = 1 / 4`. -/
theorem delta3_5 : delta3 5 = 1 / 4 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 5 = 10 := by decide
  have ht : Nat.totient 5 = 4 := by decide
  rw [hs, ht]; norm_num

/-- Exact value `Δ_3(10) = 1 / 4`. -/
theorem delta3_10 : delta3 10 = 1 / 4 := by
  rw [delta3_eq_from_sqSum]
  have hs : sqSum 10 = 20 := by decide
  have ht : Nat.totient 10 = 4 := by decide
  rw [hs, ht]; norm_num

/-- **Exact Tied Third Place over ALL `r ≥ 2`:**
`Δ_3(8) = Δ_3(40) = 7 / 16`, and EVERY `r ≥ 2` outside `{8, 12, 24, 40}` satisfies
`Δ_3(r) < 7 / 16`. -/
theorem delta3_tied_third_8_40 {r : ℕ} (hr : 2 ≤ r)
    (h8 : r ≠ 8) (h12 : r ≠ 12) (h24 : r ≠ 24) (h40 : r ≠ 40) :
    delta3 r < 7 / 16 := by
  by_cases hdvd : r ∣ 24
  · rw [delta3_carmichael2 hr hdvd]
    have hle : r ≤ 6 := by
      rcases mem_divisors_24 hdvd with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
    have hr_pos : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
    have hleQ : (r : ℚ) ≤ 6 := by exact_mod_cast hle
    have hinv : (1 : ℚ) / 6 ≤ 1 / (r : ℚ) := by
      rw [div_le_div_iff₀ (by norm_num) hr_pos]; linarith
    linarith
  · by_cases h16 : 16 ∣ r
    · have := delta3_lt_three_eighths_of_dvd_16 h16 (by omega); linarith
    · by_cases h9 : 9 ∣ r
      · have := delta3_le_third_of_odd_prime_sq_dvd Nat.prime_three le_rfl h9 (by omega)
        linarith
      · by_cases h25 : 25 ∣ r
        · have := delta3_le_third_of_odd_prime_sq_dvd (by decide : Nat.Prime 5)
            (by omega) h25 (by omega)
          linarith
        · by_cases hp7 : ∃ p, Nat.Prime p ∧ 7 ≤ p ∧ p ∣ r
          · rcases hp7 with ⟨p, hp, hp7', hpr⟩
            have h := delta3_lt_of_prime_ge_5_dvd hp (by omega) hpr (by omega)
            have hle : (3 * (p : ℚ) + 3) / (8 * (p : ℚ)) ≤ 3 / 7 := by
              rw [div_le_div_iff₀ (by positivity) (by norm_num)]
              have hpQ : (7 : ℚ) ≤ p := by exact_mod_cast hp7'
              linarith
            linarith
          · push Not at hp7
            -- Hence `5 ∣ r` and `r / 5 ∣ 24`!
            have h5 : 5 ∣ r := by
              rcases obstruction_of_not_dvd_24 hr hdvd with h16' | h9' | ⟨p, hp, hp5, hpr⟩
              · exact absurd h16' h16
              · exact absurd h9' h9
              · have hp_lt7 : p < 7 := by
                  by_contra h7; exact hp7 p hp (by omega) hpr
                have hp_eq5 : p = 5 := by
                  interval_cases p
                  · rfl
                  · exact absurd hp (by decide)
                rwa [← hp_eq5]
            rcases h5 with ⟨B, rfl⟩
            have hB24 : B ∣ 24 := by
              by_cases hB1 : B = 1
              · subst hB1; decide
              · have hB2 : 2 ≤ B := by
                  have : B ≠ 0 := by intro h0; subst h0; omega
                  omega
                by_contra hBndvd
                rcases obstruction_of_not_dvd_24 hB2 hBndvd with hB16 | hB9 | ⟨p, hp, hp5, hpB⟩
                · exact h16 (dvd_mul_of_dvd_right hB16 5)
                · exact h9 (dvd_mul_of_dvd_right hB9 5)
                · by_cases hp5eq : p = 5
                  · subst hp5eq; exact h25 (mul_dvd_mul_left 5 hpB)
                  · have hp7' : 7 ≤ p := by
                      by_contra hlt7
                      interval_cases p
                      · exact absurd rfl hp5eq
                      · exact absurd hp (by decide)
                    exact hp7 p hp hp7' (dvd_mul_of_dvd_right hpB 5)
            rcases mem_divisors_24 hB24 with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
            · rw [show 5 * 1 = 5 by rfl, delta3_5]; norm_num
            · rw [show 5 * 2 = 10 by rfl, delta3_10]; norm_num
            · rw [show 5 * 3 = 15 by rfl, delta3_15]; norm_num
            · rw [show 5 * 4 = 20 by rfl, delta3_20]; norm_num
            · rw [show 5 * 6 = 30 by rfl, delta3_30]; norm_num
            · exact absurd rfl h40
            · rw [show 5 * 12 = 60 by rfl, delta3_60]; norm_num
            · rw [show 5 * 24 = 120 by rfl, delta3_120]; norm_num

end UniqueGlobalOptimalityR24

/-! ### Section 1C — Complete 4-Curve Coprime `50%` Tame `p`-FREE Classification,
        Collapse Constants `κ(r, d)`, & Unbounded Expectation `ℰ(r) ≥ r / φ(r)` -/

section FourCurveClassificationAndExpectation

/-- A unit `x` modulo `L = lcm(r, d)` is tame `p`-FREE for `C_{r, d}` (`r > d`) iff
its full power orbit stays strictly above the diagonal `(x^j % r)/r < (x^j % d)/d`. -/
def isTamePFreeClass (r d x : ℕ) : Prop :=
  ∀ j ≥ 1, d * (x ^ j % r) < r * (x ^ j % d)

/-- `hasHalfTamePFree r d` asserts that `δ_∞(r, d) = 1 / 2`: every unit passing `j = 1`
remains strictly above the diagonal for all `j ≥ 1`. -/
def hasHalfTamePFree (r d : ℕ) : Prop :=
  ∀ x ∈ unitsFinset (Nat.lcm r d),
    d * (x % r) < r * (x % d) → isTamePFreeClass r d x

/-- Necessary square-half condition for `δ_∞(r, d) = 1 / 2`: every unit `x` satisfies
`d * (x² % r) < r * (x² % d)`. -/
theorem sq_ineq_of_hasHalfTamePFree {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) (hne : r ≠ d)
    (hhalf : hasHalfTamePFree r d) :
    ∀ x ∈ unitsFinset (Nat.lcm r d), d * (x * x % r) < r * (x * x % d) := by
  intro x hx
  set L := Nat.lcm r d
  have hrL : r ∣ L := Nat.dvd_lcm_left r d
  have hdL : d ∣ L := Nat.dvd_lcm_right r d
  have hL : 2 ≤ L := le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) hrL)
  have hne' := unit_ratio_ne_of_ne hr hd hne hx
  rcases lt_or_gt_of_ne hne' with hlt | hgt
  · have hx' := sub_mem_unitsFinset hL hx
    have hgt' : (((L - x) % r : ℕ) : ℚ) / r < (((L - x) % d : ℕ) : ℚ) / d := by
      have hdiff := involution_ratio_diff_neg hr hd hrL hdL hx
      linarith
    have hr0 : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
    have hd0 : (0 : ℚ) < d := Nat.cast_pos.mpr (by omega)
    have hj1 : d * ((L - x) % r) < r * ((L - x) % d) := by
      have : (((L - x) % r : ℕ) : ℚ) * d < (((L - x) % d : ℕ) : ℚ) * r := by
        rw [div_lt_div_iff₀ hr0 hd0] at hgt'
        exact hgt'
      exact_mod_cast (show (d : ℚ) * ((L - x) % r : ℕ) < (r : ℚ) * ((L - x) % d : ℕ) by linarith)
    have hj2 := hhalf (L - x) hx' hj1 2 (by omega)
    have hsq_r : (L - x) ^ 2 % r = x * x % r := by
      rw [sq, Nat.mul_mod, sub_mod_eq_sub_mod hr hrL hx,
        sub_sq_mod_eq (le_of_lt (Nat.mod_lt x (by omega))), ← Nat.mul_mod]
    have hsq_d : (L - x) ^ 2 % d = x * x % d := by
      rw [sq, Nat.mul_mod, sub_mod_eq_sub_mod hd hdL hx,
        sub_sq_mod_eq (le_of_lt (Nat.mod_lt x (by omega))), ← Nat.mul_mod]
    rwa [hsq_r, hsq_d] at hj2
  · have hr0 : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
    have hd0 : (0 : ℚ) < d := Nat.cast_pos.mpr (by omega)
    have hj1 : d * (x % r) < r * (x % d) := by
      have : ((x % r : ℕ) : ℚ) * d < ((x % d : ℕ) : ℚ) * r := by
        rw [div_lt_div_iff₀ hr0 hd0] at hgt
        exact hgt
      exact_mod_cast (show (d : ℚ) * (x % r : ℕ) < (r : ℚ) * (x % d : ℕ) by linarith)
    simpa [sq] using hhalf x hx hj1 2 (by omega)

/-- Coprime square bound: if `gcd(r, d) = 1`, `r > d ≥ 3`, and `hasHalfTamePFree r d`,
then EVERY unit `u ∈ unitsFinset r` satisfies `d * (u² % r) < r`. -/
theorem unit_sq_mul_d_lt_r_of_coprime_half {r d : ℕ} (hd : 3 ≤ d) (hrd : d < r)
    (hcop : Nat.Coprime r d) (hhalf : hasHalfTamePFree r d) :
    ∀ u ∈ unitsFinset r, d * (u * u % r) < r := by
  intro u hu
  have hL : Nat.lcm r d = r * d := hcop.lcm_eq_mul
  let x := (Nat.chineseRemainder hcop u 1).val % (r * d)
  have hx_modr : x % r = u := by
    have h1 := (Nat.chineseRemainder hcop u 1).2.1
    have h2 : x % r = (Nat.chineseRemainder hcop u 1).val % r :=
      Nat.mod_mod_of_dvd _ (dvd_mul_right r d)
    rw [h2, h1, Nat.mod_eq_of_lt (lt_of_mem_unitsFinset hu)]
  have hx_modd : x % d = 1 := by
    have h1 := (Nat.chineseRemainder hcop u 1).2.2
    have h2 : x % d = (Nat.chineseRemainder hcop u 1).val % d :=
      Nat.mod_mod_of_dvd _ (dvd_mul_left d r)
    rw [h2, h1, Nat.mod_eq_of_lt (by omega)]
  have hx_mem : x ∈ unitsFinset (Nat.lcm r d) := by
    rw [hL]
    simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
    refine ⟨Nat.mod_lt _ (Nat.mul_pos (by omega) (by omega)), Nat.Coprime.mul_right ?_ ?_⟩
    · rw [← coprime_mod_left_iff, hx_modr]
      exact coprime_of_mem_unitsFinset hu
    · rw [← coprime_mod_left_iff, hx_modd]
      exact Nat.coprime_one_left d
  have hsq := sq_ineq_of_hasHalfTamePFree (by omega) (by omega) (by omega) hhalf x hx_mem
  have hsq_r : x * x % r = u * u % r := by rw [Nat.mul_mod, hx_modr]
  have hsq_d : x * x % d = 1 := by
    rw [Nat.mul_mod, hx_modd]
    simp [Nat.mod_eq_of_lt (by omega : 1 < d)]
  rw [hsq_r, hsq_d, mul_one] at hsq
  exact hsq

/-- Sufficient family: whenever `r > d ≥ 3` and `lcm(r, d) ∣ 24`, `hasHalfTamePFree r d`
holds unconditionally (`x² ≡ 1 mod L` locks the entire power orbit). -/
theorem hasHalfTamePFree_of_lcm_dvd_24 {r d : ℕ} (hd : 3 ≤ d) (hrd : d < r)
    (hlcm : Nat.lcm r d ∣ 24) : hasHalfTamePFree r d := by
  intro x hx hj1 j hj
  have hr24 : r ∣ 24 := dvd_trans (Nat.dvd_lcm_left r d) hlcm
  have hd24 : d ∣ 24 := dvd_trans (Nat.dvd_lcm_right r d) hlcm
  have hL : 2 ≤ Nat.lcm r d :=
    le_trans (by omega : 2 ≤ d)
      (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_right r d))
  have hxsq : x * x % Nat.lcm r d = 1 := sq_mod_eq_one_of_dvd_24 hL hlcm hx
  have hpow : ∀ k, x ^ (2 * k) % Nat.lcm r d = 1 ∧ x ^ (2 * k + 1) % Nat.lcm r d = x := by
    intro k
    induction k with
    | zero =>
      exact ⟨by simp [Nat.mod_eq_of_lt (by omega : 1 < Nat.lcm r d)],
        by simp [Nat.mod_eq_of_lt (lt_of_mem_unitsFinset hx)]⟩
    | succ k ih =>
      have hev : x ^ (2 * (k + 1)) % Nat.lcm r d = 1 := by
        rw [show 2 * (k + 1) = 2 * k + 2 by ring, pow_add, pow_two, Nat.mul_mod,
          ih.1, hxsq, one_mul, Nat.mod_eq_of_lt (by omega : 1 < Nat.lcm r d)]
      refine ⟨hev, ?_⟩
      rw [pow_succ, Nat.mul_mod, hev, one_mul, Nat.mod_mod,
        Nat.mod_eq_of_lt (lt_of_mem_unitsFinset hx)]
  rcases Nat.even_or_odd j with ⟨k, rfl⟩ | ⟨k, rfl⟩
  · have h1 := (hpow k).1
    rw [show k + k = 2 * k by ring]
    rw [← Nat.mod_mod_of_dvd (x ^ (2 * k)) (Nat.dvd_lcm_left r d),
      ← Nat.mod_mod_of_dvd (x ^ (2 * k)) (Nat.dvd_lcm_right r d), h1,
      Nat.mod_eq_of_lt (by omega : 1 < r), Nat.mod_eq_of_lt (by omega : 1 < d)]
    omega
  · have h1 := (hpow k).2
    rw [← Nat.mod_mod_of_dvd (x ^ (2 * k + 1)) (Nat.dvd_lcm_left r d),
      ← Nat.mod_mod_of_dvd (x ^ (2 * k + 1)) (Nat.dvd_lcm_right r d), h1]
    exact hj1

/-- Explicit `50%` tame `p`-FREE certification for `(4, 3)`. -/
theorem hasHalfTamePFree_4_3 : hasHalfTamePFree 4 3 :=
  hasHalfTamePFree_of_lcm_dvd_24 (by omega) (by omega) (by decide)

/-- Explicit `50%` tame `p`-FREE certification for `(8, 3)`. -/
theorem hasHalfTamePFree_8_3 : hasHalfTamePFree 8 3 :=
  hasHalfTamePFree_of_lcm_dvd_24 (by omega) (by omega) (by decide)

/-- Explicit `50%` tame `p`-FREE certification for `(6, 5)`: `φ(6) = 2`, so every unit
passing `j = 1` satisfies `x ≡ 1 (mod 6)`. -/
theorem hasHalfTamePFree_6_5 : hasHalfTamePFree 6 5 := by
  intro x hx hj1 j _
  have hxlt : x < 30 := lt_of_mem_unitsFinset hx
  have hcop : Nat.Coprime x 30 := coprime_of_mem_unitsFinset hx
  have hx6 : x % 6 = 1 := by
    have h6 : x % 6 = 1 ∨ x % 6 = 5 := by
      have hc := (mod_coprime_and_pos_of_dvd (by omega : 2 ≤ 6)
        (Nat.dvd_lcm_left 6 5) hx).1
      have hlt6 := Nat.mod_lt x (by omega : 0 < 6)
      interval_cases (x % 6) <;> simp_all [Nat.Coprime]
    rcases h6 with h1 | h5
    · exact h1
    · have hlt5 := Nat.mod_lt x (by omega : 0 < 5)
      omega
  have hpow6 : ∀ k, x ^ k % 6 = 1 := by
    intro k
    induction k with
    | zero => simp
    | succ n ih => rw [pow_succ, Nat.mul_mod, ih, hx6]
  have hpow5_pos : 1 ≤ x ^ j % 5 := by
    have hc : Nat.Coprime (x ^ j) 5 :=
      (hcop.coprime_dvd_right (by decide : 5 ∣ 30)).pow_left j
    by_contra h0
    have hdv : 5 ∣ x ^ j := Nat.dvd_of_mod_eq_zero (by omega)
    have := Nat.dvd_gcd hdv (dvd_refl 5)
    rw [hc.gcd_eq_one] at this
    omega
  rw [hpow6 j]
  omega

/-- Explicit `50%` tame `p`-FREE certification for the non-cyclotomic curve `(8, 5)`. -/
theorem hasHalfTamePFree_8_5 : hasHalfTamePFree 8 5 := by
  intro x hx hj1 j _
  have hxlt : x < 40 := lt_of_mem_unitsFinset hx
  have hcop : Nat.Coprime x 40 := coprime_of_mem_unitsFinset hx
  have hpow4 : ∀ y : Fin 40, Nat.Coprime y.val 40 → y.val ^ 4 % 40 = 1 := by decide
  have hred : x ^ j % 40 = x ^ (j % 4) % 40 := by
    have hdiv : 4 * (j / 4) + j % 4 = j := Nat.div_add_mod j 4
    conv_lhs => rw [← hdiv, pow_add, pow_mul, Nat.mul_mod]
    have h1 : (x ^ 4) ^ (j / 4) % 40 = 1 := by
      rw [Nat.pow_mod, hpow4 ⟨x, hxlt⟩ hcop]
      simp
    rw [h1, one_mul, Nat.mod_mod]
  rw [← Nat.mod_mod_of_dvd (x ^ j) (by decide : 8 ∣ 40),
    ← Nat.mod_mod_of_dvd (x ^ j) (by decide : 5 ∣ 40), hred]
  have hcheck : ∀ y : Fin 40, Nat.Coprime y.val 40 →
      5 * (y.val % 8) < 8 * (y.val % 5) →
      ∀ r : Fin 4, 5 * (y.val ^ r.val % 40 % 8) < 8 * (y.val ^ r.val % 40 % 5) := by decide
  exact hcheck ⟨x, hxlt⟩ hcop hj1 ⟨j % 4, Nat.mod_lt j (by omega)⟩

/-- Helper: if `p ≥ 7` is prime and `p ∣ r` (`p ∤ r / p`), then some `u ∈ unitsFinset r`
has `3 * (u² % r) ≥ r`. -/
private theorem exists_sq_ge_third_of_prime_ge_7 {p B : ℕ} (hp : Nat.Prime p) (hp7 : 7 ≤ p)
    (hBpos : 1 ≤ B) (hcop : Nat.Coprime p B) :
    ∃ u ∈ unitsFinset (p * B), p * B ≤ 3 * (u * u % (p * B)) := by
  by_cases hp11 : 11 ≤ p
  · let crt : ℕ → ℕ := fun a => (Nat.chineseRemainder hcop a 1).val % (p * B)
    have hcrt_modp : ∀ a, crt a % p = a % p := by
      intro a
      have h1 := (Nat.chineseRemainder hcop a 1).2.1
      rw [Nat.mod_mod_of_dvd _ (dvd_mul_right p B)]; exact h1
    have hcrt_modB : ∀ a, crt a % B = 1 % B := by
      intro a
      have h1 := (Nat.chineseRemainder hcop a 1).2.2
      rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B p)]; exact h1
    have hcrt_mem : ∀ a, 1 ≤ a → a < p → crt a ∈ unitsFinset (p * B) := by
      intro a ha1 hap
      simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
      refine ⟨Nat.mod_lt _ (Nat.mul_pos (by omega) (by omega)), Nat.Coprime.mul_right ?_ ?_⟩
      · rw [← coprime_mod_left_iff, hcrt_modp, Nat.mod_eq_of_lt hap]
        exact (hp.coprime_iff_not_dvd.mpr fun h => by
          have := Nat.le_of_dvd (by omega) h; omega).symm
      · rw [← coprime_mod_left_iff, hcrt_modB, coprime_mod_left_iff]
        exact Nat.coprime_one_left B
    set m := (p - 1) / 2
    have hp_odd : p % 2 = 1 := by have := hp.eq_two_or_odd; omega
    have hm_ge : p ≤ 3 * (m - 1) := by omega
    have ht_inj : Set.InjOn (fun a => (crt a * crt a % (p * B)) / B) (Finset.Icc 1 m) := by
      intro a₁ ha₁ a₂ ha₂ heq
      dsimp only at heq
      have h1 := Finset.mem_Icc.mp ha₁
      have h2 := Finset.mem_Icc.mp ha₂
      have hmB1 : (crt a₁ * crt a₁ % (p * B)) % B = 1 % B := by
        rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B p), Nat.mul_mod, hcrt_modB]; simp
      have hmB2 : (crt a₂ * crt a₂ % (p * B)) % B = 1 % B := by
        rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B p), Nat.mul_mod, hcrt_modB]; simp
      have hsq : crt a₁ * crt a₁ % (p * B) = crt a₂ * crt a₂ % (p * B) := by
        have d1 := Nat.div_add_mod (crt a₁ * crt a₁ % (p * B)) B
        have d2 := Nat.div_add_mod (crt a₂ * crt a₂ % (p * B)) B
        rw [heq, hmB1, ← hmB2] at d1
        linarith
      have hmp : a₁ * a₁ % p = a₂ * a₂ % p := by
        have h := congrArg (· % p) hsq
        rw [Nat.mod_mod_of_dvd _ (dvd_mul_right p B),
          Nat.mod_mod_of_dvd _ (dvd_mul_right p B),
          Nat.mul_mod (crt a₁), Nat.mul_mod (crt a₂), hcrt_modp a₁, hcrt_modp a₂,
          Nat.mod_eq_of_lt (by omega : a₁ < p), Nat.mod_eq_of_lt (by omega : a₂ < p)] at h
        simpa [Nat.mul_mod] using h
      exact eq_of_sq_mod_prime_le_half hp h1.1 h1.2 h2.1 h2.2 hmp
    set Img := (Finset.Icc 1 m).image (fun a => (crt a * crt a % (p * B)) / B)
    have hcard : Img.card = m := by rw [Finset.card_image_of_injOn ht_inj]; simp
    have hne : Img.Nonempty := Finset.card_pos.mp (by omega)
    set tmax := Img.max' hne
    have htmax_ge : m - 1 ≤ tmax := by
      have hsub : Img ⊆ Finset.range (tmax + 1) := fun x hx =>
        Finset.mem_range.mpr (Nat.lt_succ_of_le (Finset.le_max' Img x hx))
      have := Finset.card_le_card hsub
      rw [Finset.card_range, hcard] at this
      omega
    rcases Finset.mem_image.mp (Finset.max'_mem Img hne) with ⟨a, ha, hat⟩
    have ha' := Finset.mem_Icc.mp ha
    refine ⟨crt a, hcrt_mem a ha'.1 (by omega), ?_⟩
    have hdm := Nat.div_add_mod (crt a * crt a % (p * B)) B
    have hmul_le : B * tmax ≤ crt a * crt a % (p * B) := by
      change B * Img.max' hne ≤ crt a * crt a % (p * B)
      rw [← hat]
      omega
    nlinarith
  · have hp_eq7 : p = 7 := by
      have hlt11 : p < 11 := by omega
      interval_cases p
      · rfl
      all_goals exact absurd hp (by decide)
    subst hp_eq7
    let crt : ℕ → ℕ := fun a => (Nat.chineseRemainder hcop a 1).val % (7 * B)
    have hcrt_modp : ∀ a, crt a % 7 = a % 7 := by
      intro a
      have h1 := (Nat.chineseRemainder hcop a 1).2.1
      rw [Nat.mod_mod_of_dvd _ (dvd_mul_right 7 B)]; exact h1
    have hcrt_modB : ∀ a, crt a % B = 1 % B := by
      intro a
      have h1 := (Nat.chineseRemainder hcop a 1).2.2
      rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B 7)]; exact h1
    have hcrt_mem : ∀ a, 1 ≤ a → a < 7 → crt a ∈ unitsFinset (7 * B) := by
      intro a ha1 hap
      simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
      refine ⟨Nat.mod_lt _ (Nat.mul_pos (by omega) (by omega)), Nat.Coprime.mul_right ?_ ?_⟩
      · rw [← coprime_mod_left_iff, hcrt_modp, Nat.mod_eq_of_lt hap]
        exact (hp.coprime_iff_not_dvd.mpr fun h => by
          have := Nat.le_of_dvd (by omega) h; omega).symm
      · rw [← coprime_mod_left_iff, hcrt_modB, coprime_mod_left_iff]
        exact Nat.coprime_one_left B
    have hB7 : 1 ≤ B % 7 ∧ B % 7 < 7 := by
      refine ⟨?_, Nat.mod_lt B (by omega)⟩
      by_contra h0
      have h7B : 7 ∣ B := Nat.dvd_of_mod_eq_zero (by omega)
      have := Nat.dvd_gcd (dvd_refl 7) h7B
      rw [hcop.gcd_eq_one] at this; omega
    have hex_a : ∃ a ∈ ({1, 2, 3} : Finset ℕ),
        3 ≤ (crt a * crt a % (7 * B)) / B := by
      by_contra hall
      push Not at hall
      have h1 := hall 1 (by decide)
      have h2 := hall 2 (by decide)
      have h3 := hall 3 (by decide)
      set t1 := (crt 1 * crt 1 % (7 * B)) / B
      set t2 := (crt 2 * crt 2 % (7 * B)) / B
      set t3 := (crt 3 * crt 3 % (7 * B)) / B
      have hcong : ∀ a, (B * ((crt a * crt a % (7 * B)) / B) + 1 % B) % 7 = a * a % 7 := by
        intro a
        have hmB : (crt a * crt a % (7 * B)) % B = 1 % B := by
          rw [Nat.mod_mod_of_dvd _ (dvd_mul_left B 7), Nat.mul_mod, hcrt_modB]
          simp
        have hdm : B * ((crt a * crt a % (7 * B)) / B) + 1 % B = crt a * crt a % (7 * B) := by
          rw [← hmB]; exact Nat.div_add_mod _ B
        rw [hdm, Nat.mod_mod_of_dvd _ (dvd_mul_right 7 B), Nat.mul_mod, hcrt_modp]
        simp [Nat.mul_mod]
      have hc1 := hcong 1
      have hc2 := hcong 2
      have hc3 := hcong 3
      by_cases hB1 : B = 1
      · subst hB1
        simp only [Nat.mod_self, add_zero, Nat.one_mul] at hc1 hc2 hc3
        omega
      · have h1mB : 1 % B = 1 := Nat.mod_eq_of_lt (by omega)
        rw [h1mB] at hc1 hc2 hc3
        have hmod : ∀ t, (B * t + 1) % 7 = ((B % 7) * t + 1) % 7 := by
          intro t
          rw [Nat.add_mod, Nat.mul_mod B t, Nat.add_mod ((B % 7) * t), Nat.mul_mod (B % 7) t,
            Nat.mod_mod]
        rw [hmod] at hc1 hc2 hc3
        have hfin : ∀ b : Fin 7, ∀ s1 s2 s3 : Fin 3, 1 ≤ b.val →
            ¬ ((b.val * s1.val + 1) % 7 = 1 ∧
               (b.val * s2.val + 1) % 7 = 4 ∧
               (b.val * s3.val + 1) % 7 = 2) := by decide
        exact hfin ⟨B % 7, hB7.2⟩ ⟨t1, h1⟩ ⟨t2, h2⟩ ⟨t3, h3⟩ hB7.1 ⟨hc1, hc2, hc3⟩
    rcases hex_a with ⟨a, ha, ht3⟩
    have ha' : 1 ≤ a ∧ a < 7 := by
      simp only [Finset.mem_insert, Finset.mem_singleton] at ha
      rcases ha with rfl | rfl | rfl <;> omega
    refine ⟨crt a, hcrt_mem a ha'.1 ha'.2, ?_⟩
    have hdm := Nat.div_add_mod (crt a * crt a % (7 * B)) B
    have h3B : B * 3 ≤ crt a * crt a % (7 * B) := by
      calc B * 3 ≤ B * ((crt a * crt a % (7 * B)) / B) := Nat.mul_le_mul_left B ht3
        _ ≤ crt a * crt a % (7 * B) := by omega
    omega

/-- **COMPLETE 4-CURVE COPRIME CLASSIFICATION OF `50%` TAME `p`-FREE FLOWS:**
Unconditionally over ALL coprime pairs `r > d ≥ 3`, `δ_∞(r, d) = 1 / 2` holds
IF AND ONLY IF `(r, d) ∈ {(4, 3), (6, 5), (8, 3), (8, 5)}`. -/
theorem coprime_half_tame_pfree_classification {r d : ℕ} (hd : 3 ≤ d) (hrd : d < r)
    (hcop : Nat.Coprime r d) :
    hasHalfTamePFree r d ↔
      (r, d) ∈ ({(4, 3), (6, 5), (8, 3), (8, 5)} : Finset (ℕ × ℕ)) := by
  constructor
  · intro hhalf
    have hbound := unit_sq_mul_d_lt_r_of_coprime_half hd hrd hcop hhalf
    have h3bound : ∀ u ∈ unitsFinset r, 3 * (u * u % r) < r := fun u hu =>
      lt_of_le_of_lt (Nat.mul_le_mul_right _ hd) (hbound u hu)
    -- Step 1: Rule out `16 ∣ r`
    have hno16 : ¬ (16 ∣ r) := by
      intro h16
      rcases h16 with ⟨k, rfl⟩
      have hk : 1 ≤ k := by omega
      have hprime : ∀ p, Nat.Prime p → p ∣ 16 * k → p ∣ 4 * k := by
        intro p hp hpd
        rcases hp.dvd_mul.mp hpd with h16' | hk'
        · have hp2 : p = 2 := by
            have hle := Nat.le_of_dvd (by decide) h16'
            have hge := hp.two_le
            interval_cases p
            · rfl
            all_goals exfalso; first | (revert h16'; decide) | (revert hp; decide)
          subst hp2; exact ⟨2 * k, by ring⟩
        · exact dvd_mul_of_dvd_right hk' 4
      have hu_mem : (1 + 4 * k) % (16 * k) ∈ unitsFinset (16 * k) := by
        simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]
        refine ⟨Nat.mod_lt _ (by omega), ?_⟩
        simpa using coprime_add_mul_of_prime_dvd (j := 1) hprime (Nat.coprime_one_left _)
      have hu_sq : ((1 + 4 * k) % (16 * k)) * ((1 + 4 * k) % (16 * k)) % (16 * k) = 8 * k + 1 := by
        rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
        have : (1 + 4 * k) * (1 + 4 * k) = (16 * k) * k + (8 * k + 1) := by ring
        rw [this, Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]
      have hlt := h3bound _ hu_mem
      rw [hu_sq] at hlt
      omega
    -- Step 2: Rule out `p^2 ∣ r` for any odd prime `p ≥ 3`
    have hno_odd_sq : ∀ p, Nat.Prime p → 3 ≤ p → ¬ (p * p ∣ r) := by
      intro p hp hp3 hsq
      have hmu := muR_ge_of_odd_prime_sq_dvd hp hp3 hsq (by omega)
      have h13 : (1 : ℚ) / 3 ≤ muR r := by
        have hpQ : (3 : ℚ) ≤ p := by exact_mod_cast hp3
        have : (1 : ℚ) / 3 ≤ ((p - 1 : ℕ) : ℚ) / (2 * (p : ℚ)) := by
          rw [div_le_div_iff₀ (by norm_num) (by positivity)]
          rw [Nat.cast_sub (by omega : 1 ≤ p), Nat.cast_one]; linarith
        linarith
      have hsum_lt : 3 * sqSum r < r * Nat.totient r := by
        calc 3 * sqSum r = ∑ u ∈ unitsFinset r, (3 * (u * u % r)) := by
              rw [sqSum, Finset.mul_sum]
          _ < ∑ _u ∈ unitsFinset r, r :=
              Finset.sum_lt_sum_of_nonempty ⟨1, one_mem_unitsFinset (by omega)⟩ h3bound
          _ = r * Nat.totient r := by rw [Finset.sum_const, card_unitsFinset, smul_eq_mul, mul_comm]
      rw [muR_eq_sqSum_div] at h13
      have htot : (0 : ℚ) < Nat.totient r := Nat.cast_pos.mpr (totient_pos_of_ge_two (by omega))
      have hr0 : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
      rw [div_le_div_iff₀ (by norm_num) (mul_pos hr0 htot)] at h13
      have hsumQ : (3 : ℚ) * (sqSum r : ℚ) < (r : ℚ) * (Nat.totient r : ℚ) := by
        exact_mod_cast hsum_lt
      linarith
    -- Step 3: Rule out any prime `p ≥ 7` dividing `r`
    have hno7 : ∀ p, Nat.Prime p → 7 ≤ p → ¬ (p ∣ r) := by
      intro p hp hp7 hpr
      have hnsq := hno_odd_sq p hp (by omega)
      rcases hpr with ⟨B, rfl⟩
      have hBpos : 1 ≤ B := by
        by_contra h0; have : B = 0 := by omega
        subst this; omega
      have hcopB : Nat.Coprime p B :=
        hp.coprime_iff_not_dvd.mpr fun h => hnsq (mul_dvd_mul_left p h)
      obtain ⟨u, hu, hge⟩ := exists_sq_ge_third_of_prime_ge_7 hp hp7 hBpos hcopB
      have hlt := h3bound u hu
      omega
    -- Step 4: Either `r ∣ 24` or `r = 5 * B` with `B ∣ 24`
    by_cases h24 : r ∣ 24
    · have hr_cases : r = 4 ∨ r = 6 ∨ r = 8 ∨ r = 12 ∨ r = 24 := by
        rcases mem_divisors_24 h24 with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl <;> omega
      rcases hr_cases with rfl | rfl | rfl | rfl | rfl
      · have hd3 : d = 3 := by omega
        subst hd3; decide
      · have hd5 : d = 5 := by
          interval_cases d <;> simp_all [Nat.Coprime]
        subst hd5; decide
      · have hd_cases : d = 3 ∨ d = 5 ∨ d = 7 := by
          interval_cases d <;> simp_all [Nat.Coprime]
        rcases hd_cases with rfl | rfl | rfl
        · decide
        · decide
        · -- `(8, 7)` fails at `x = 5` (`5 % 8 = 5`, `5 % 7 = 5`, `7*5 < 8*5`) at `j = 5`!
          have hx : 5 ∈ unitsFinset (Nat.lcm 8 7) := by decide
          have hf := hhalf 5 hx (by decide) 5 (by omega)
          norm_num at hf
      · have hd_cases : d = 5 ∨ d = 7 ∨ d = 11 := by
          interval_cases d <;> simp_all [Nat.Coprime]
        rcases hd_cases with rfl | rfl | rfl
        · -- `(12, 5)` fails at `x = 53` (`53 % 12 = 5, 53 % 5 = 3`) at `j = 3`
          have hx : 53 ∈ unitsFinset (Nat.lcm 12 5) := by decide
          have hf := hhalf 53 hx (by decide) 3 (by omega)
          norm_num at hf
        · -- `(12, 7)` fails at `x = 53` (`53 % 12 = 5, 53 % 7 = 4`) at `j = 3`
          have hx : 53 ∈ unitsFinset (Nat.lcm 12 7) := by decide
          have hf := hhalf 53 hx (by decide) 3 (by omega)
          norm_num at hf
        · -- `(12, 11)` fails at `x = 5` (`5 % 12 = 5, 5 % 11 = 5`) at `j = 3`
          have hx : 5 ∈ unitsFinset (Nat.lcm 12 11) := by decide
          have hf := hhalf 5 hx (by decide) 3 (by omega)
          norm_num at hf
      · -- `r = 24`: `d ∈ {5, 7, 11, 13, 17, 19, 23}`, all fail at `j = 3`
        have hd_cases : d = 5 ∨ d = 7 ∨ d = 11 ∨ d = 13 ∨ d = 17 ∨ d = 19 ∨ d = 23 := by
          interval_cases d <;> simp_all [Nat.Coprime]
        have hmem_unit : ∀ {a b x : ℕ}, x < Nat.lcm a b → Nat.Coprime x (Nat.lcm a b) →
            x ∈ unitsFinset (Nat.lcm a b) := fun h1 h2 => by
          simp only [unitsFinset, Finset.mem_filter, Finset.mem_range]; exact ⟨h1, h2⟩
        rcases hd_cases with rfl | rfl | rfl | rfl | rfl | rfl | rfl
        · have hf := hhalf 13 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
        · have hf := hhalf 11 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
        · have hf := hhalf 7 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
        · have hf := hhalf 11 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
        · have hf := hhalf 13 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
        · have hf := hhalf 11 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
        · have hf := hhalf 17 (hmem_unit (by decide) (by decide)) (by decide) 3 (by omega)
          norm_num at hf
    · -- `¬ (r ∣ 24)` forces `r = 5 * B` with `B ∣ 24`
      have h5 : 5 ∣ r := by
        rcases obstruction_of_not_dvd_24 (by omega) h24 with h16' | h9' | ⟨p, hp, hp5, hpr⟩
        · exact absurd h16' hno16
        · exact absurd h9' (hno_odd_sq 3 Nat.prime_three le_rfl)
        · by_cases hp5eq : p = 5
          · rwa [← hp5eq]
          · have hp7' : 7 ≤ p := by
              by_contra hlt7
              interval_cases p
              · exact absurd rfl hp5eq
              · exact absurd hp (by decide)
            exact absurd hpr (hno7 p hp hp7')
      rcases h5 with ⟨B, rfl⟩
      have hB24 : B ∣ 24 := by
        by_cases hB1 : B = 1
        · subst hB1; decide
        · have hB2 : 2 ≤ B := by
            have : B ≠ 0 := by intro h0; subst h0; omega
            omega
          by_contra hBndvd
          rcases obstruction_of_not_dvd_24 hB2 hBndvd with hB16 | hB9 | ⟨p, hp, hp5, hpB⟩
          · exact hno16 (dvd_mul_of_dvd_right hB16 5)
          · exact hno_odd_sq 3 Nat.prime_three le_rfl (dvd_mul_of_dvd_right hB9 5)
          · by_cases hp5eq : p = 5
            · subst hp5eq
              exact hno_odd_sq 5 (by decide) (by omega) (mul_dvd_mul_left 5 hpB)
            · have hp7' : 7 ≤ p := by
                by_contra hlt7
                interval_cases p
                · exact absurd rfl hp5eq
                · exact absurd hp (by decide)
              exact hno7 p hp hp7' (dvd_mul_of_dvd_right hpB 5)
      rcases mem_divisors_24 hB24 with rfl | rfl | rfl | rfl | rfl | rfl | rfl | rfl
      · exact absurd (h3bound 2 (by decide)) (by decide)
      · exact absurd (h3bound 3 (by decide)) (by decide)
      · have hd3 : d = 3 := by
          have := hbound 2 (by decide)
          omega
        subst hd3
        exact absurd hcop (by decide)
      · exact absurd (h3bound 3 (by decide)) (by decide)
      · exact absurd (h3bound 7 (by decide)) (by decide)
      · -- `r = 40`: `u = 3` gives `9 * d < 40 ⟹ d ∈ {3, 4}`, `gcd(40, 4) > 1` leaves `(40, 3)`
        have h9d := hbound 3 (by decide)
        have hd3 : d = 3 := by
          have : d = 3 ∨ d = 4 := by omega
          rcases this with rfl | rfl
          · rfl
          · exact absurd hcop (by decide)
        subst hd3
        have hf := hhalf 53 (by decide) (by decide) 3 (by omega)
        norm_num at hf
      · exact absurd (h3bound 7 (by decide)) (by decide)
      · exact absurd (h3bound 7 (by decide)) (by decide)
  · intro hmem
    simp only [Finset.mem_insert, Finset.mem_singleton, Prod.mk.injEq] at hmem
    rcases hmem with ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩ | ⟨rfl, rfl⟩
    · exact hasHalfTamePFree_4_3
    · exact hasHalfTamePFree_6_5
    · exact hasHalfTamePFree_8_3
    · exact hasHalfTamePFree_8_5

/-- Universal denominator collapse constant
`κ(r, d) = (1 / φ(L)) ∑_{x ∈ (ℤ/Lℤ)ˣ, (x % d)/d < (x % r)/r} 1 / (x % d)`. -/
def kappa (r d : ℕ) : ℚ :=
  (∑ x ∈ (unitsFinset (Nat.lcm r d)).filter
      (fun x => (((x % d : ℕ) : ℚ) / d) < (((x % r : ℕ) : ℚ) / r)),
    (1 : ℚ) / ((x % d : ℕ) : ℚ)) / (Nat.totient (Nat.lcm r d) : ℚ)

/-- Helper expressing `kappa r d` via an integer-comparison filter for exact evaluation. -/
private theorem kappa_eq_nat_filter {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) :
    kappa r d =
      (∑ x ∈ (unitsFinset (Nat.lcm r d)).filter (fun x => (x % d) * r < (x % r) * d),
        (1 : ℚ) / ((x % d : ℕ) : ℚ)) / (Nat.totient (Nat.lcm r d) : ℚ) := by
  unfold kappa
  congr 2
  ext x
  simp only [Finset.mem_filter, and_congr_right_iff]
  intro _
  have hr0 : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
  have hd0 : (0 : ℚ) < d := Nat.cast_pos.mpr (by omega)
  rw [div_lt_div_iff₀ hd0 hr0]
  exact_mod_cast Iff.rfl

/-- Exact collapse constant `κ(4, 3) = 3 / 8`. -/
theorem kappa_4_3 : kappa 4 3 = 3 / 8 := by
  rw [kappa_eq_nat_filter (by omega) (by omega)]
  have hL : Nat.lcm 4 3 = 12 := by decide
  have ht : Nat.totient 12 = 4 := by decide
  have hf : (unitsFinset 12).filter (fun x => (x % 3) * 4 < (x % 4) * 3) = {7, 11} := by decide
  rw [hL, ht, hf]
  norm_num

/-- Exact collapse constant `κ(6, 5) = 25 / 96`. -/
theorem kappa_6_5 : kappa 6 5 = 25 / 96 := by
  rw [kappa_eq_nat_filter (by omega) (by omega)]
  have hL : Nat.lcm 6 5 = 30 := by decide
  have ht : Nat.totient 30 = 8 := by decide
  have hf : (unitsFinset 30).filter (fun x => (x % 5) * 6 < (x % 6) * 5) =
      {11, 17, 23, 29} := by decide
  rw [hL, ht, hf]
  norm_num

/-- Exact collapse constant `κ(8, 3) = 7 / 16`. -/
theorem kappa_8_3 : kappa 8 3 = 7 / 16 := by
  rw [kappa_eq_nat_filter (by omega) (by omega)]
  have hL : Nat.lcm 8 3 = 24 := by decide
  have ht : Nat.totient 24 = 8 := by decide
  have hf : (unitsFinset 24).filter (fun x => (x % 3) * 8 < (x % 8) * 3) =
      {7, 13, 19, 23} := by decide
  rw [hL, ht, hf]
  norm_num

/-- Exact collapse constant `κ(8, 5) = 59 / 192`. -/
theorem kappa_8_5 : kappa 8 5 = 59 / 192 := by
  rw [kappa_eq_nat_filter (by omega) (by omega)]
  have hL : Nat.lcm 8 5 = 40 := by decide
  have ht : Nat.totient 40 = 16 := by decide
  have hf : (unitsFinset 40).filter (fun x => (x % 5) * 8 < (x % 8) * 5) =
      {7, 11, 13, 21, 23, 31, 37, 39} := by decide
  rw [hL, ht, hf]
  norm_num

/-- Universal upper bound `κ(r, d) ≤ 1 / 2` for all `r, d ≥ 2` with `r ≠ d`. -/
theorem kappa_le_half {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) (hne : r ≠ d) :
    kappa r d ≤ 1 / 2 := by
  unfold kappa
  set L := Nat.lcm r d
  set S_lt := (unitsFinset L).filter
    fun x => (((x % d : ℕ) : ℚ) / d) < (((x % r : ℕ) : ℚ) / r)
  set S_gt := (unitsFinset L).filter
    fun x => (((x % r : ℕ) : ℚ) / r) < (((x % d : ℕ) : ℚ) / d)
  have hL : 2 ≤ L :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have hcard_lt : 2 * S_lt.card = Nat.totient L := by
    have hgt : 2 * S_gt.card = Nat.totient L := card_delayed_units_eq_half hr hd hne
    have hdisj : Disjoint S_gt S_lt := by
      rw [Finset.disjoint_left]
      intro x h1 h2
      simp only [S_gt, S_lt, Finset.mem_filter] at h1 h2; linarith
    have hunion : S_gt ∪ S_lt = unitsFinset L := by
      ext x; simp only [S_gt, S_lt, Finset.mem_union, Finset.mem_filter]
      constructor
      · rintro (⟨h, _⟩ | ⟨h, _⟩) <;> exact h
      · intro hx
        rcases lt_or_gt_of_ne (unit_ratio_ne_of_ne hr hd hne hx) with h | h
        · exact Or.inr ⟨hx, h⟩
        · exact Or.inl ⟨hx, h⟩
    have hsum := Finset.card_union_of_disjoint hdisj
    rw [hunion, card_unitsFinset] at hsum
    omega
  have hsum_le : ∑ x ∈ S_lt, (1 : ℚ) / ((x % d : ℕ) : ℚ) ≤ (S_lt.card : ℚ) := by
    calc ∑ x ∈ S_lt, (1 : ℚ) / ((x % d : ℕ) : ℚ)
        ≤ ∑ _x ∈ S_lt, (1 : ℚ) := by
          refine Finset.sum_le_sum fun x hx => ?_
          have hpos := (mod_coprime_and_pos_of_dvd hd (Nat.dvd_lcm_right r d)
            (Finset.mem_filter.mp hx).1).2
          have h1 : (1 : ℚ) ≤ (x % d : ℕ) := by exact_mod_cast hpos
          exact div_le_one_of_le₀ h1 (by linarith)
      _ = (S_lt.card : ℚ) := by simp
  have htot : (0 : ℚ) < Nat.totient L := Nat.cast_pos.mpr (totient_pos_of_ge_two hL)
  rw [div_le_div_iff₀ htot (by norm_num)]
  have hcardQ : (2 : ℚ) * (S_lt.card : ℚ) = (Nat.totient L : ℚ) := by exact_mod_cast hcard_lt
  linarith

/-- Higher-order Weil–Weyl limit density
`Δ_k(r) = (1 / φ(r)) ∑_{u ∈ (ℤ/rℤ)ˣ} ∏_{j=1}^{k-1} (1 - (u^j mod r) / r)`. -/
def deltaK (r k : ℕ) : ℚ :=
  (∑ u ∈ unitsFinset r,
    ∏ j ∈ Finset.Icc 1 (k - 1), (1 - ((u ^ j % r : ℕ) : ℚ) / (r : ℚ))) /
    (Nat.totient r : ℚ)

/-- Exact identity `Δ_1(r) = 1` for all `r ≥ 2`. -/
theorem deltaK_one {r : ℕ} (hr : 2 ≤ r) : deltaK r 1 = 1 := by
  unfold deltaK
  simp only [Nat.sub_self, Finset.Icc_eq_empty (by decide : ¬ (1 ≤ 0)),
    Finset.prod_empty, Finset.sum_const, card_unitsFinset, nsmul_eq_mul, mul_one]
  exact div_self (Nat.cast_ne_zero.mpr (ne_of_gt (totient_pos_of_ge_two hr)))

/-- Exact identity `Δ_2(r) = 1 / 2` for all `r ≥ 2`. -/
theorem deltaK_two {r : ℕ} (hr : 2 ≤ r) : deltaK r 2 = 1 / 2 := by
  unfold deltaK
  have hIcc : Finset.Icc 1 (2 - 1) = {1} := by decide
  rw [hIcc]
  simp only [Finset.prod_singleton, pow_one]
  have hsum : ∑ u ∈ unitsFinset r, (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) =
      (Nat.totient r : ℚ) / 2 := by
    have hpair : 2 * ∑ u ∈ unitsFinset r, (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) =
        (Nat.totient r : ℚ) := by
      have hbij : ∑ u ∈ unitsFinset r, (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) =
          ∑ u ∈ unitsFinset r, (1 - (((r - u) % r : ℕ) : ℚ) / (r : ℚ)) := by
        symm
        refine Finset.sum_bij (fun u _ => r - u)
          (fun u hu => sub_mem_unitsFinset hr hu) ?_ ?_ (fun _ _ => rfl)
        · intro u₁ hu₁ u₂ hu₂ heq
          have h1 := lt_of_mem_unitsFinset hu₁; have h2 := lt_of_mem_unitsFinset hu₂; omega
        · intro y hy
          exact ⟨r - y, sub_mem_unitsFinset hr hy, sub_sub_cancel_of_mem_unitsFinset hy⟩
      calc 2 * ∑ u ∈ unitsFinset r, (1 - ((u % r : ℕ) : ℚ) / (r : ℚ))
          = (∑ u ∈ unitsFinset r, (1 - ((u % r : ℕ) : ℚ) / (r : ℚ))) +
            (∑ u ∈ unitsFinset r, (1 - (((r - u) % r : ℕ) : ℚ) / (r : ℚ))) := by
              rw [← hbij]; ring
        _ = ∑ u ∈ unitsFinset r,
              ((1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) +
                (1 - (((r - u) % r : ℕ) : ℚ) / (r : ℚ))) := (Finset.sum_add_distrib).symm
        _ = ∑ _u ∈ unitsFinset r, (1 : ℚ) := by
              refine Finset.sum_congr rfl fun u hu => ?_
              rw [sub_mod_eq_sub_mod hr (dvd_refl r) hu,
                Nat.cast_sub (le_of_lt (Nat.mod_lt u (by omega)))]
              have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
              field_simp [hr0]; ring
        _ = (Nat.totient r : ℚ) := by simp [card_unitsFinset]
    linarith
  rw [hsum]
  have htot : (Nat.totient r : ℚ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (ne_of_gt (totient_pos_of_ge_two hr))
  field_simp [htot]

/-- Exact consistency `Δ_3(r) = deltaK r 3` for all `r ≥ 2`. -/
theorem deltaK_three_eq_delta3 {r : ℕ} (hr : 2 ≤ r) : deltaK r 3 = delta3 r := by
  unfold deltaK delta3 muR
  have hIcc : Finset.Icc 1 (3 - 1) = {1, 2} := by decide
  rw [hIcc]
  have hprod : ∀ u ∈ unitsFinset r,
      ∏ j ∈ ({1, 2} : Finset ℕ), (1 - ((u ^ j % r : ℕ) : ℚ) / (r : ℚ)) =
        (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) := by
    intro u _
    rw [Finset.prod_pair (by decide : (1 : ℕ) ≠ 2), pow_one, sq]
  rw [Finset.sum_congr rfl hprod]
  -- Pair `u` and `r - u`: `(r - u)^2 % r = u^2 % r` while `(1 - u/r) + (1 - (r-u)/r) = 1`!
  have hpair : 2 * ∑ u ∈ unitsFinset r,
      (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) =
      ∑ u ∈ unitsFinset r, (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) := by
    have hbij : ∑ u ∈ unitsFinset r,
        (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) =
      ∑ u ∈ unitsFinset r,
        (1 - (((r - u) % r : ℕ) : ℚ) / (r : ℚ)) *
          (1 - (((r - u) * (r - u) % r : ℕ) : ℚ) / (r : ℚ)) := by
      symm
      refine Finset.sum_bij (fun u _ => r - u)
        (fun u hu => sub_mem_unitsFinset hr hu) ?_ ?_ (fun _ _ => rfl)
      · intro u₁ hu₁ u₂ hu₂ heq
        have h1 := lt_of_mem_unitsFinset hu₁; have h2 := lt_of_mem_unitsFinset hu₂; omega
      · intro y hy
        exact ⟨r - y, sub_mem_unitsFinset hr hy, sub_sub_cancel_of_mem_unitsFinset hy⟩
    calc 2 * ∑ u ∈ unitsFinset r,
            (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ))
        = (∑ u ∈ unitsFinset r,
            (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ))) +
          (∑ u ∈ unitsFinset r,
            (1 - (((r - u) % r : ℕ) : ℚ) / (r : ℚ)) *
              (1 - (((r - u) * (r - u) % r : ℕ) : ℚ) / (r : ℚ))) := by
            rw [← hbij]; ring
      _ = ∑ u ∈ unitsFinset r,
            ((1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) +
             (1 - (((r - u) % r : ℕ) : ℚ) / (r : ℚ)) *
               (1 - (((r - u) * (r - u) % r : ℕ) : ℚ) / (r : ℚ))) :=
            (Finset.sum_add_distrib).symm
      _ = ∑ u ∈ unitsFinset r, (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) := by
            refine Finset.sum_congr rfl fun u hu => ?_
            have hsq : (r - u) * (r - u) % r = u * u % r :=
              sub_sq_mod_eq (le_of_lt (lt_of_mem_unitsFinset hu))
            rw [hsq, sub_mod_eq_sub_mod hr (dvd_refl r) hu,
              Nat.cast_sub (le_of_lt (Nat.mod_lt u (by omega)))]
            have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
            field_simp [hr0]; ring
  have hsub : ∑ u ∈ unitsFinset r, (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ)) =
      (Nat.totient r : ℚ) - ∑ u ∈ unitsFinset r, ((u * u % r : ℕ) : ℚ) / (r : ℚ) := by
    rw [Finset.sum_sub_distrib, Finset.sum_const, card_unitsFinset, nsmul_eq_mul, mul_one]
  set S1 := ∑ u ∈ unitsFinset r,
    (1 - ((u % r : ℕ) : ℚ) / (r : ℚ)) * (1 - ((u * u % r : ℕ) : ℚ) / (r : ℚ))
  set S2 := ∑ u ∈ unitsFinset r, ((u * u % r : ℕ) : ℚ) / (r : ℚ)
  have htot : (Nat.totient r : ℚ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (ne_of_gt (totient_pos_of_ge_two hr))
  field_simp [htot]
  linarith

/-- Universal unit-term lower bound for `Δ_k(r)`:
for ALL `r ≥ 2` and ALL `k ≥ 1`, `Δ_k(r) ≥ (1 - 1 / r)^(k - 1) / φ(r)`. -/
theorem deltaK_ge_unit_term {r k : ℕ} (hr : 2 ≤ r) (_hk : 1 ≤ k) :
    (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1) / (Nat.totient r : ℚ) ≤ deltaK r k := by
  unfold deltaK
  have htot : (0 : ℚ) < Nat.totient r := Nat.cast_pos.mpr (totient_pos_of_ge_two hr)
  refine div_le_div_of_nonneg_right ?_ (le_of_lt htot)
  have hnonneg : ∀ u ∈ unitsFinset r,
      0 ≤ ∏ j ∈ Finset.Icc 1 (k - 1), (1 - ((u ^ j % r : ℕ) : ℚ) / (r : ℚ)) := by
    intro u _
    refine Finset.prod_nonneg fun j _ => ?_
    have hlt : u ^ j % r < r := Nat.mod_lt _ (by omega)
    have hle : ((u ^ j % r : ℕ) : ℚ) ≤ (r : ℚ) := by exact_mod_cast le_of_lt hlt
    have hrpos : (0 : ℚ) < r := Nat.cast_pos.mpr (by omega)
    have : ((u ^ j % r : ℕ) : ℚ) / (r : ℚ) ≤ 1 := div_le_one_of_le₀ hle (le_of_lt hrpos)
    linarith
  have h1mem : 1 ∈ unitsFinset r := one_mem_unitsFinset hr
  have h1val : ∏ j ∈ Finset.Icc 1 (k - 1), (1 - ((1 ^ j % r : ℕ) : ℚ) / (r : ℚ)) =
      (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1) := by
    have hmod : ∀ j ∈ Finset.Icc 1 (k - 1), (1 ^ j % r : ℕ) = 1 := by
      intro j _
      rw [one_pow, Nat.mod_eq_of_lt (by omega)]
    calc ∏ j ∈ Finset.Icc 1 (k - 1), (1 - ((1 ^ j % r : ℕ) : ℚ) / (r : ℚ))
        = ∏ _j ∈ Finset.Icc 1 (k - 1), (1 - (1 : ℚ) / (r : ℚ)) :=
          Finset.prod_congr rfl fun j hj => by rw [hmod j hj]; simp
      _ = (1 - (1 : ℚ) / (r : ℚ)) ^ (Finset.Icc 1 (k - 1)).card := Finset.prod_const _
      _ = (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1) := by rw [Nat.card_Icc]; simp
  calc (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1)
      = ∏ j ∈ Finset.Icc 1 (k - 1), (1 - ((1 ^ j % r : ℕ) : ℚ) / (r : ℚ)) := h1val.symm
    _ ≤ ∑ u ∈ unitsFinset r,
          ∏ j ∈ Finset.Icc 1 (k - 1), (1 - ((u ^ j % r : ℕ) : ℚ) / (r : ℚ)) :=
        Finset.single_le_sum hnonneg h1mem

/-- Exact finite-truncation expectation lower bound:
for ALL `r ≥ 2` and ALL `K ≥ 1`,
`∑_{k=1}^K Δ_k(r) ≥ (r / φ(r)) * (1 - (1 - 1 / r)^K)`,
proving `ℰ(r) ≥ r / φ(r)` unconditionally. -/
theorem partial_expectation_ge_ratio {r K : ℕ} (hr : 2 ≤ r) :
    ((r : ℚ) / (Nat.totient r : ℚ)) * (1 - (1 - (1 : ℚ) / (r : ℚ)) ^ K) ≤
      ∑ k ∈ Finset.Icc 1 K, deltaK r k := by
  have hgeo : ∑ k ∈ Finset.Icc 1 K, (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1) =
      (r : ℚ) * (1 - (1 - (1 : ℚ) / (r : ℚ)) ^ K) := by
    induction K with
    | zero => simp
    | succ n ih =>
      have hIcc : Finset.Icc 1 (n + 1) = insert (n + 1) (Finset.Icc 1 n) := by
        ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
      rw [hIcc, Finset.sum_insert (by simp : n + 1 ∉ Finset.Icc 1 n), ih]
      simp only [Nat.add_sub_cancel]
      rw [pow_succ]
      have hr0 : (r : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      field_simp [hr0]
      ring
  calc ((r : ℚ) / (Nat.totient r : ℚ)) * (1 - (1 - (1 : ℚ) / (r : ℚ)) ^ K)
      = ((r : ℚ) * (1 - (1 - (1 : ℚ) / (r : ℚ)) ^ K)) / (Nat.totient r : ℚ) := by ring
    _ = (∑ k ∈ Finset.Icc 1 K, (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1)) / (Nat.totient r : ℚ) := by
          rw [hgeo]
    _ = ∑ k ∈ Finset.Icc 1 K, (1 - (1 : ℚ) / (r : ℚ)) ^ (k - 1) / (Nat.totient r : ℚ) :=
          Finset.sum_div _ _ _
    _ ≤ ∑ k ∈ Finset.Icc 1 K, deltaK r k :=
          Finset.sum_le_sum fun k hk => deltaK_ge_unit_term hr (Finset.mem_Icc.mp hk).1

/-- Exact primorial expectation lower-bound growth:
`24 / φ(24) = 3 < 120 / φ(120) = 15/4 < 840 / φ(840) = 35/8 < 2310 / φ(2310) = 77/16`. -/
theorem primorial_totient_ratio_growth :
    (24 : ℚ) / (Nat.totient 24 : ℚ) = 3 ∧
      (120 : ℚ) / (Nat.totient 120 : ℚ) = 15 / 4 ∧
      (840 : ℚ) / (Nat.totient 840 : ℚ) = 35 / 8 ∧
      (2310 : ℚ) / (Nat.totient 2310 : ℚ) = 77 / 16 ∧
      (24 : ℚ) / (Nat.totient 24 : ℚ) < (120 : ℚ) / (Nat.totient 120 : ℚ) ∧
      (120 : ℚ) / (Nat.totient 120 : ℚ) < (840 : ℚ) / (Nat.totient 840 : ℚ) ∧
      (840 : ℚ) / (Nat.totient 840 : ℚ) < (2310 : ℚ) / (Nat.totient 2310 : ℚ) := by
  have h24 : Nat.totient 24 = 8 := by decide
  have h120 : Nat.totient 120 = 32 := by decide
  have h840 : Nat.totient 840 = 192 := by
    rw [show (840 : ℕ) = 120 * 7 by rfl, Nat.totient_mul (by decide), h120,
      Nat.totient_prime (by decide)]
  have h2310 : Nat.totient 2310 = 480 := by
    have h30 : Nat.totient 30 = 8 := by decide
    have h7 : Nat.totient 7 = 6 := Nat.totient_prime (by decide)
    have h11 : Nat.totient 11 = 10 := Nat.totient_prime (by decide)
    rw [show (2310 : ℕ) = 30 * 77 by rfl, Nat.totient_mul (by decide),
      show (77 : ℕ) = 7 * 11 by rfl, Nat.totient_mul (by decide), h30, h7, h11]
  rw [h24, h120, h840, h2310]
  norm_num

/-- Multiplicative amplification of `r / φ(r)` by a fresh prime factor `p ∤ r`:
`(p * r) / φ(p * r) = (p / (p - 1)) * (r / φ(r)) > r / φ(r)`. -/
theorem totient_ratio_strict_mul_prime {r p : ℕ} (_hr : 1 ≤ r) (hp : Nat.Prime p)
    (hndvd : ¬ (p ∣ r)) :
    ((p * r : ℕ) : ℚ) / (Nat.totient (p * r) : ℚ) =
      ((p : ℚ) / ((p - 1 : ℕ) : ℚ)) * ((r : ℚ) / (Nat.totient r : ℚ)) := by
  have hcop : Nat.Coprime p r := hp.coprime_iff_not_dvd.mpr hndvd
  rw [Nat.totient_mul hcop, Nat.totient_prime hp]
  push_cast
  ring

/-- Higher-order Carmichael-2 flagship values at `r = 24`:
`Δ_4(24) = 4439 / 13824` and `Δ_5(24) = 102097 / 331776`. -/
theorem deltaK_24_four_and_five :
    deltaK 24 4 = 4439 / 13824 ∧ deltaK 24 5 = 102097 / 331776 := by
  have hu : unitsFinset 24 = {1, 5, 7, 11, 13, 17, 19, 23} := by decide
  have ht : Nat.totient 24 = 8 := by decide
  have hI3 : Finset.Icc 1 (4 - 1) = {1, 2, 3} := by decide
  have hI4 : Finset.Icc 1 (5 - 1) = {1, 2, 3, 4} := by decide
  constructor
  · unfold deltaK; rw [hu, ht, hI3]; norm_num
  · unfold deltaK; rw [hu, ht, hI4]; norm_num

end FourCurveClassificationAndExpectation

/-! ==========================================================================
    PART II — Multi-Dimensional Jacobian Union-Delay Rigidity (`50% → 100%`)
    ========================================================================== -/

section JacobianUnionDelayRigidity

/-- Canonical holomorphic monomial basis
`ℬ_{r, d} = {(a, c) : 1 ≤ a < r, 1 ≤ c < d, c * r < a * d}`. -/
def jacBasis (r d : ℕ) : Finset (ℕ × ℕ) :=
  ((Finset.Ico 1 r) ×ˢ (Finset.Ico 1 d)).filter fun p => p.2 * r < p.1 * d

/-- Horizontal slice of `ℬ_{r, d}` at fixed `a`. -/
def horizSlice (r d a : ℕ) : Finset ℕ :=
  (Finset.Ico 1 d).filter fun c => c * r < a * d

/-- Closed-form cardinality `N(a) = ⌈a d / r⌉ - 1 = (a d - 1) / r` of the `a`-th slice. -/
def sliceSize (r d a : ℕ) : ℕ :=
  (a * d - 1) / r

/-- Exact characterization of each horizontal slice as `Finset.Icc 1 (sliceSize r d a)`. -/
theorem horizSlice_eq_Icc {r d a : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (ha1 : 1 ≤ a) (har : a < r) :
    horizSlice r d a = Finset.Icc 1 (sliceSize r d a) := by
  ext c
  simp only [horizSlice, sliceSize, Finset.mem_filter, Finset.mem_Ico, Finset.mem_Icc]
  have had : 1 ≤ a * d := by nlinarith
  have hlt_d : (a * d - 1) / r < d := by
    rw [Nat.div_lt_iff_lt_mul (by omega : 0 < r)]
    have hmul : a * d < d * r := by nlinarith
    omega
  constructor
  · rintro ⟨⟨hc1, _⟩, hlt⟩
    refine ⟨hc1, ?_⟩
    rw [Nat.le_div_iff_mul_le (by omega : 0 < r)]
    omega
  · rintro ⟨hc1, hcle⟩
    refine ⟨⟨hc1, by omega⟩, ?_⟩
    rw [Nat.le_div_iff_mul_le (by omega : 0 < r)] at hcle
    omega

/-- Exact cardinality of the `a`-th horizontal slice: `|horizSlice r d a| = sliceSize r d a`. -/
theorem card_horizSlice {r d a : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (ha1 : 1 ≤ a) (har : a < r) :
    (horizSlice r d a).card = sliceSize r d a := by
  rw [horizSlice_eq_Icc hr hrd ha1 har, Nat.card_Icc]
  omega

/-- Every horizontal slice is nonempty (`sliceSize r d a ≥ 1`) for `2 ≤ r < d`, `1 ≤ a < r`. -/
theorem sliceSize_pos {r d a : ℕ} (hr : 2 ≤ r) (hrd : r < d) (ha1 : 1 ≤ a) :
    1 ≤ sliceSize r d a := by
  unfold sliceSize
  rw [Nat.le_div_iff_mul_le (by omega : 0 < r)]
  have hgt : r < a * d := by nlinarith
  omega

/-- Strict monotonicity of horizontal slice sizes:
for `2 ≤ r < d` and `1 ≤ a₁ < a₂ < r`, `N(a₁) < N(a₂)`. -/
theorem sliceSize_strictMono {r d a₁ a₂ : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (ha1 : 1 ≤ a₁) (h12 : a₁ < a₂) :
    sliceSize r d a₁ < sliceSize r d a₂ := by
  unfold sliceSize
  have hdiff : (a₁ * d - 1) + r ≤ a₂ * d - 1 := by
    have h1 : 1 ≤ a₁ * d := by nlinarith
    have h2 : a₁ * d + d ≤ a₂ * d := by nlinarith
    omega
  calc (a₁ * d - 1) / r < (a₁ * d - 1) / r + 1 := Nat.lt_succ_self _
    _ = ((a₁ * d - 1) + r) / r := by rw [Nat.add_div_right _ (by omega : 0 < r)]
    _ ≤ (a₂ * d - 1) / r := Nat.div_le_div_right hdiff

/-- First-slice half-width bound: `2 * sliceSize r d 1 < d` for all `2 ≤ r < d`. -/
theorem sliceSize_one_twice_lt {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    2 * sliceSize r d 1 < d := by
  unfold sliceSize
  have h1 : (1 * d - 1) / r * r ≤ 1 * d - 1 := Nat.div_mul_le_self _ r
  have h2 : 2 * ((1 * d - 1) / r) ≤ (1 * d - 1) / r * r := by
    calc 2 * ((1 * d - 1) / r) = ((1 * d - 1) / r) * 2 := mul_comm _ _
      _ ≤ ((1 * d - 1) / r) * r := Nat.mul_le_mul_left _ hr
  omega

/-- The pair `(1, 1)` always belongs to `jacBasis r d` when `2 ≤ r < d`. -/
theorem one_one_mem_jacBasis {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    (1, 1) ∈ jacBasis r d := by
  simp only [jacBasis, Finset.mem_filter, Finset.mem_product, Finset.mem_Ico]
  exact ⟨⟨⟨le_rfl, by omega⟩, ⟨le_rfl, by omega⟩⟩, by omega⟩

/-- The genus `|ℬ_{r, d}|` is positive for all `2 ≤ r < d`. -/
theorem card_jacBasis_pos {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    0 < (jacBasis r d).card :=
  Finset.card_pos.mpr ⟨(1, 1), one_one_mem_jacBasis hr hrd⟩

/-- Horizontal-slice sum decomposition of `|ℬ_{r, d}|`. -/
theorem card_jacBasis_eq_sum_sliceSize {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    (jacBasis r d).card = ∑ a ∈ Finset.Ico 1 r, sliceSize r d a := by
  have hfib : (jacBasis r d).card =
      ∑ a ∈ Finset.Ico 1 r, ((jacBasis r d).filter fun p => p.1 = a).card := by
    rw [Finset.card_eq_sum_ones]
    symm
    calc ∑ a ∈ Finset.Ico 1 r, ((jacBasis r d).filter fun p => p.1 = a).card
        = ∑ a ∈ Finset.Ico 1 r, ∑ _p ∈ (jacBasis r d).filter fun p => p.1 = a, 1 :=
          Finset.sum_congr rfl fun _ _ => Finset.card_eq_sum_ones _
      _ = ∑ _p ∈ jacBasis r d, 1 := Finset.sum_fiberwise_of_maps_to
          (fun p hp => (Finset.mem_product.mp (Finset.mem_filter.mp hp).1).1) _
  rw [hfib]
  refine Finset.sum_congr rfl fun a ha => ?_
  have ha' := Finset.mem_Ico.mp ha
  rw [← card_horizSlice hr hrd ha'.1 ha'.2]
  refine Finset.card_bij (fun p _ => p.2) ?_ ?_ ?_
  · intro p hp
    simp only [jacBasis, horizSlice, Finset.mem_filter, Finset.mem_product] at hp ⊢
    rcases hp with ⟨⟨⟨_, hc⟩, hlt⟩, hpa⟩
    subst hpa
    exact ⟨hc, hlt⟩
  · intro p₁ hp₁ p₂ hp₂ heq
    have h1 := (Finset.mem_filter.mp hp₁).2
    have h2 := (Finset.mem_filter.mp hp₂).2
    exact Prod.ext (by omega) heq
  · intro c hc
    simp only [horizSlice, Finset.mem_filter] at hc
    refine ⟨(a, c), ?_, rfl⟩
    simp only [jacBasis, Finset.mem_filter, Finset.mem_product]
    exact ⟨⟨⟨ha, hc.1⟩, hc.2⟩, trivial⟩

/-- Exact cardinality of the diagonal `{(a, c) ∈ [1, r) × [1, d) : c * r = a * d}` equals
`Nat.gcd r d - 1`. -/
theorem card_diagonal_eq_gcd_sub_one {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) :
    (((Finset.Ico 1 r) ×ˢ (Finset.Ico 1 d)).filter fun p => p.2 * r = p.1 * d).card =
      Nat.gcd r d - 1 := by
  set g := Nat.gcd r d
  have hg_pos : 0 < g := Nat.gcd_pos_of_pos_left d (by omega)
  have hr_g : g ∣ r := Nat.gcd_dvd_left r d
  have hd_g : g ∣ d := Nat.gcd_dvd_right r d
  set r' := r / g
  set d' := d / g
  have hr_eq : g * r' = r := Nat.mul_div_cancel' hr_g
  have hd_eq : g * d' = d := Nat.mul_div_cancel' hd_g
  have hcop : Nat.Coprime r' d' := Nat.coprime_div_gcd_div_gcd hg_pos
  have hr'_pos : 0 < r' := Nat.div_pos (Nat.le_of_dvd (by omega) hr_g) hg_pos
  have hd'_pos : 0 < d' := Nat.div_pos (Nat.le_of_dvd (by omega) hd_g) hg_pos
  have hbij :
      (((Finset.Ico 1 r) ×ˢ (Finset.Ico 1 d)).filter fun p => p.2 * r = p.1 * d).card =
        (Finset.Ico 1 g).card := by
    symm
    refine Finset.card_bij (fun k _ => (k * r', k * d')) ?_ ?_ ?_
    · intro k hk
      simp only [Finset.mem_Ico] at hk
      simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_Ico]
      refine ⟨⟨⟨by nlinarith, by nlinarith⟩, ⟨by nlinarith, by nlinarith⟩⟩, ?_⟩
      calc (k * d') * r = k * d' * (g * r') := by rw [hr_eq]
        _ = (k * r') * (g * d') := by ring
        _ = (k * r') * d := by rw [hd_eq]
    · intro k₁ _ k₂ _ heq
      have h1 : k₁ * r' = k₂ * r' := congrArg Prod.fst heq
      exact Nat.eq_of_mul_eq_mul_right hr'_pos h1
    · intro p hp
      simp only [Finset.mem_filter, Finset.mem_product, Finset.mem_Ico] at hp
      rcases hp with ⟨⟨⟨ha1, har⟩, ⟨hc1, hcd⟩⟩, heq⟩
      have heq' : p.2 * r' = p.1 * d' := by
        have hmul : g * (p.2 * r') = g * (p.1 * d') := by
          calc g * (p.2 * r') = p.2 * (g * r') := by ring
            _ = p.2 * r := by rw [hr_eq]
            _ = p.1 * d := heq
            _ = p.1 * (g * d') := by rw [hd_eq]
            _ = g * (p.1 * d') := by ring
        exact Nat.eq_of_mul_eq_mul_left hg_pos hmul
      have hr'_dvd : r' ∣ p.1 := hcop.dvd_of_dvd_mul_right ⟨p.2, by linarith⟩
      rcases hr'_dvd with ⟨k, hk⟩
      have hck : p.2 = k * d' := by
        have hmul : r' * p.2 = r' * (k * d') := by
          calc r' * p.2 = p.2 * r' := mul_comm _ _
            _ = p.1 * d' := heq'
            _ = r' * k * d' := by rw [hk]
            _ = r' * (k * d') := by ring
        exact Nat.eq_of_mul_eq_mul_left hr'_pos hmul
      have hk1 : 1 ≤ k := by
        by_contra h0; have : k = 0 := by omega
        subst this; simp at hk; omega
      have hkg : k < g := by
        by_contra hge
        have : g * r' ≤ k * r' := Nat.mul_le_mul_right r' (by omega)
        rw [hr_eq, mul_comm k r', ← hk] at this
        omega
      refine ⟨k, Finset.mem_Ico.mpr ⟨hk1, hkg⟩, Prod.ext ?_ ?_⟩
      · rw [hk, mul_comm]
      · exact hck.symm
  rw [hbij, Nat.card_Ico]

/-- **Exact Genus / Cardinality Formula for `ℬ_{r, d}` (coprime OR non-coprime):**
For ALL `2 ≤ r` and `2 ≤ d`, `2 * |ℬ_{r, d}| = (r - 1) * (d - 1) - (gcd(r, d) - 1)`. -/
theorem card_jacBasis_eq {r d : ℕ} (hr : 2 ≤ r) (hd : 2 ≤ d) :
    2 * (jacBasis r d).card = (r - 1) * (d - 1) - (Nat.gcd r d - 1) := by
  set box := (Finset.Ico 1 r) ×ˢ (Finset.Ico 1 d)
  set S_lt := jacBasis r d
  set S_gt := box.filter fun p => p.1 * d < p.2 * r
  set S_eq := box.filter fun p => p.2 * r = p.1 * d
  have hlt_gt : S_lt.card = S_gt.card := by
    refine Finset.card_bij (fun p _ => (r - p.1, d - p.2)) ?_ ?_ ?_
    · intro p hp
      simp only [S_lt, jacBasis, S_gt, box, Finset.mem_filter, Finset.mem_product,
        Finset.mem_Ico] at hp ⊢
      rcases hp with ⟨⟨⟨ha1, har⟩, ⟨hc1, hcd⟩⟩, hlt⟩
      refine ⟨⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩⟩, ?_⟩
      zify [le_of_lt har, le_of_lt hcd] at hlt ⊢
      linarith
    · intro p₁ hp₁ p₂ hp₂ heq
      have h1 := Finset.mem_product.mp (Finset.mem_filter.mp hp₁).1
      have h2 := Finset.mem_product.mp (Finset.mem_filter.mp hp₂).1
      have ha1 := (Finset.mem_Ico.mp h1.1).2; have hc1 := (Finset.mem_Ico.mp h1.2).2
      have ha2 := (Finset.mem_Ico.mp h2.1).2; have hc2 := (Finset.mem_Ico.mp h2.2).2
      have hf := congrArg Prod.fst heq; have hs := congrArg Prod.snd heq
      exact Prod.ext (by omega) (by omega)
    · intro q hq
      simp only [S_gt, box, Finset.mem_filter, Finset.mem_product, Finset.mem_Ico] at hq
      rcases hq with ⟨⟨⟨ha1, har⟩, ⟨hc1, hcd⟩⟩, hgt⟩
      refine ⟨(r - q.1, d - q.2), ?_, Prod.ext (by omega) (by omega)⟩
      simp only [S_lt, jacBasis, Finset.mem_filter, Finset.mem_product, Finset.mem_Ico]
      refine ⟨⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩⟩, ?_⟩
      zify [le_of_lt har, le_of_lt hcd] at hgt ⊢
      linarith
  have hd1 : Disjoint S_lt S_gt := by
    rw [Finset.disjoint_left]; intro p h1 h2
    simp only [S_lt, jacBasis, S_gt, Finset.mem_filter] at h1 h2; omega
  have hd2 : Disjoint (S_lt ∪ S_gt) S_eq := by
    rw [Finset.disjoint_left]; intro p h1 h2
    simp only [S_lt, jacBasis, S_gt, S_eq, Finset.mem_union, Finset.mem_filter] at h1 h2
    rcases h1 with ⟨_, h⟩ | ⟨_, h⟩ <;> omega
  have hunion : S_lt ∪ S_gt ∪ S_eq = box := by
    ext p
    simp only [S_lt, jacBasis, S_gt, S_eq, box, Finset.mem_union, Finset.mem_filter]
    constructor
    · rintro ((⟨h, _⟩ | ⟨h, _⟩) | ⟨h, _⟩) <;> exact h
    · intro hp
      rcases lt_trichotomy (p.2 * r) (p.1 * d) with h | h | h
      · exact Or.inl (Or.inl ⟨hp, h⟩)
      · exact Or.inr ⟨hp, h⟩
      · exact Or.inl (Or.inr ⟨hp, h⟩)
  have hcard_box : box.card = (r - 1) * (d - 1) := by
    simp [box, Finset.card_product, Nat.card_Ico]
  have htot := Finset.card_union_of_disjoint hd2
  rw [hunion, Finset.card_union_of_disjoint hd1, hcard_box, hlt_gt,
    card_diagonal_eq_gcd_sub_one hr hd] at htot
  omega

/-- Lattice multiplication automorphism `μ_x(a, c) = (a * x % r, c * x % d)`. -/
def muMap (r d x : ℕ) (p : ℕ × ℕ) : ℕ × ℕ :=
  (p.1 * x % r, p.2 * x % d)

/-- Exact `a`-number `a(x) = #{p ∈ ℬ_{r, d} : μ_x(p) ∉ ℬ_{r, d}}` of `Jac(C_{r, d})`. -/
def aNumber (r d x : ℕ) : ℕ :=
  ((jacBasis r d).filter fun p => ¬ (muMap r d x p ∈ jacBasis r d)).card

/-- Multiplication by a unit modulo `m` maps `Ico 1 m` injectively onto `Ico 1 m`. -/
theorem mul_mod_mem_and_injOn_Ico {m x : ℕ} (hm : 2 ≤ m) (hcop : Nat.Coprime x m) :
    (∀ a ∈ Finset.Ico 1 m, a * x % m ∈ Finset.Ico 1 m) ∧
      Set.InjOn (fun a => a * x % m) (Finset.Ico 1 m) := by
  refine ⟨?_, ?_⟩
  · intro a ha
    have ha' := Finset.mem_Ico.mp ha
    refine Finset.mem_Ico.mpr ⟨?_, Nat.mod_lt _ (by omega)⟩
    by_contra h0
    have hdv : m ∣ a * x := Nat.dvd_of_mod_eq_zero (by omega)
    have hda : m ∣ a := hcop.symm.dvd_of_dvd_mul_right hdv
    have := Nat.le_of_dvd (by omega) hda
    omega
  · intro a₁ ha₁ a₂ ha₂ heq
    dsimp only at heq
    have h1 := Finset.mem_Ico.mp ha₁
    have h2 := Finset.mem_Ico.mp ha₂
    wlog hle : a₂ ≤ a₁ generalizing a₁ a₂
    · exact (this ha₂ ha₁ heq.symm h2 h1 (by omega)).symm
    have hdv : m ∣ (a₁ - a₂) * x := by
      have hsub : (a₁ - a₂) * x = a₁ * x - a₂ * x := by
        zify [hle, show a₂ * x ≤ a₁ * x by exact Nat.mul_le_mul_right x hle]; ring
      rw [hsub]
      have d1 := Nat.div_add_mod (a₁ * x) m
      have d2 := Nat.div_add_mod (a₂ * x) m
      have hq : a₂ * x / m ≤ a₁ * x / m := Nat.div_le_div_right (Nat.mul_le_mul_right x hle)
      refine ⟨a₁ * x / m - a₂ * x / m, ?_⟩
      zify [hq, show a₂ * x ≤ a₁ * x by exact Nat.mul_le_mul_right x hle] at d1 d2 heq ⊢
      linarith
    have hda : m ∣ a₁ - a₂ := hcop.symm.dvd_of_dvd_mul_right hdv
    by_contra hne
    have := Nat.le_of_dvd (by omega) hda
    omega

/-- Multiplication by a unit modulo `m` permutes `Ico 1 m` bijectively. -/
theorem mul_mod_image_Ico {m x : ℕ} (hm : 2 ≤ m) (hcop : Nat.Coprime x m) :
    (Finset.Ico 1 m).image (fun a => a * x % m) = Finset.Ico 1 m := by
  have ⟨hmem, hinj⟩ := mul_mod_mem_and_injOn_Ico hm hcop
  refine Finset.eq_of_subset_of_card_le ?_ ?_
  · intro y hy
    rcases Finset.mem_image.mp hy with ⟨a, ha, rfl⟩
    exact hmem a ha
  · rw [Finset.card_image_of_injOn hinj]

/-- **Step 1 of Ordinary Rigidity:** if `2 ≤ r < d`, `x ∈ unitsFinset (lcm r d)`, and
`aNumber r d x = 0`, then `x % r = 1`. -/
theorem ord_mod_r_eq_one {r d x : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (hx : x ∈ unitsFinset (Nat.lcm r d)) (ha0 : aNumber r d x = 0) :
    x % r = 1 := by
  have hcop_r : Nat.Coprime x r :=
    (coprime_of_mem_unitsFinset hx).coprime_dvd_right (Nat.dvd_lcm_left r d)
  have hcop_d : Nat.Coprime x d :=
    (coprime_of_mem_unitsFinset hx).coprime_dvd_right (Nat.dvd_lcm_right r d)
  have hpres : ∀ p ∈ jacBasis r d, muMap r d x p ∈ jacBasis r d := by
    intro p hp
    by_contra hnot
    have hmem : p ∈ (jacBasis r d).filter fun q => ¬ (muMap r d x q ∈ jacBasis r d) :=
      Finset.mem_filter.mpr ⟨hp, hnot⟩
    have hpos : 0 < aNumber r d x := Finset.card_pos.mpr ⟨p, hmem⟩
    omega
  have ⟨hmem_r, hinj_r⟩ := mul_mod_mem_and_injOn_Ico hr hcop_r
  have ⟨_, hinj_d⟩ := mul_mod_mem_and_injOn_Ico (by omega : 2 ≤ d) hcop_d
  have hle_slice : ∀ a ∈ Finset.Ico 1 r,
      sliceSize r d a ≤ sliceSize r d (a * x % r) := by
    intro a ha
    have ha' := Finset.mem_Ico.mp ha
    have hax := Finset.mem_Ico.mp (hmem_r a ha)
    rw [← card_horizSlice hr hrd ha'.1 ha'.2, ← card_horizSlice hr hrd hax.1 hax.2]
    have hsub : (horizSlice r d a).image (fun c => c * x % d) ⊆ horizSlice r d (a * x % r) := by
      intro y hy
      rcases Finset.mem_image.mp hy with ⟨c, hc, rfl⟩
      have hc' := Finset.mem_filter.mp hc
      have hp : (a, c) ∈ jacBasis r d :=
        Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨ha, hc'.1⟩, hc'.2⟩
      have hmp := hpres (a, c) hp
      simp only [jacBasis, muMap, Finset.mem_filter, Finset.mem_product] at hmp
      exact Finset.mem_filter.mpr ⟨hmp.1.2, hmp.2⟩
    calc (horizSlice r d a).card
        = ((horizSlice r d a).image (fun c => c * x % d)).card :=
          (Finset.card_image_of_injOn (hinj_d.mono (Finset.filter_subset _ _))).symm
      _ ≤ (horizSlice r d (a * x % r)).card := Finset.card_le_card hsub
  have hsum_eq : ∑ a ∈ Finset.Ico 1 r, sliceSize r d a =
      ∑ a ∈ Finset.Ico 1 r, sliceSize r d (a * x % r) := by
    symm
    calc ∑ a ∈ Finset.Ico 1 r, sliceSize r d (a * x % r)
        = ∑ b ∈ (Finset.Ico 1 r).image (fun a => a * x % r), sliceSize r d b :=
          (Finset.sum_image (fun u hu v hv h => hinj_r hu hv h)).symm
      _ = ∑ b ∈ Finset.Ico 1 r, sliceSize r d b := by rw [mul_mod_image_Ico hr hcop_r]
  have heq_all : ∀ a ∈ Finset.Ico 1 r, sliceSize r d a = sliceSize r d (a * x % r) :=
    (Finset.sum_eq_sum_iff_of_le hle_slice).mp hsum_eq
  have h1mem : 1 ∈ Finset.Ico 1 r := Finset.mem_Ico.mpr ⟨le_rfl, by omega⟩
  have h1eq := heq_all 1 h1mem
  have h1x := Finset.mem_Ico.mp (hmem_r 1 h1mem)
  rw [one_mul] at h1eq h1x
  by_contra hne
  have hgt : 1 < x % r := by omega
  have hlt := sliceSize_strictMono hr hrd le_rfl hgt
  omega

/-- **Step 2 of Ordinary Rigidity (the 6-line `c = ⌊N/y⌋ + 1` proof):**
if `2 ≤ r < d`, `x ∈ unitsFinset (lcm r d)`, `x % r = 1`, and `aNumber r d x = 0`,
then `x % d = 1`. -/
theorem ord_mod_d_eq_one {r d x : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (_hx : x ∈ unitsFinset (Nat.lcm r d)) (hxr : x % r = 1) (ha0 : aNumber r d x = 0) :
    x % d = 1 := by
  have hpres : ∀ p ∈ jacBasis r d, muMap r d x p ∈ jacBasis r d := by
    intro p hp
    by_contra hnot
    have hpos : 0 < aNumber r d x := Finset.card_pos.mpr ⟨p, Finset.mem_filter.mpr ⟨hp, hnot⟩⟩
    omega
  set N := sliceSize r d 1
  have hN_pos : 1 ≤ N := sliceSize_pos hr hrd le_rfl
  have h2N : 2 * N < d := sliceSize_one_twice_lt hr hrd
  have hslice_pres : ∀ c, 1 ≤ c → c ≤ N → 1 ≤ c * x % d ∧ c * x % d ≤ N := by
    intro c hc1 hcN
    have hc_mem : c ∈ horizSlice r d 1 := by
      rw [horizSlice_eq_Icc hr hrd le_rfl (by omega)]
      exact Finset.mem_Icc.mpr ⟨hc1, hcN⟩
    have hc' := Finset.mem_filter.mp hc_mem
    have hp : (1, c) ∈ jacBasis r d :=
      Finset.mem_filter.mpr ⟨Finset.mem_product.mpr ⟨Finset.mem_Ico.mpr ⟨le_rfl, by omega⟩,
        hc'.1⟩, hc'.2⟩
    have hmp := hpres (1, c) hp
    simp only [jacBasis, muMap, one_mul, hxr, Finset.mem_filter, Finset.mem_product] at hmp
    have hm_slice : c * x % d ∈ horizSlice r d 1 :=
      Finset.mem_filter.mpr ⟨hmp.1.2, by simpa [one_mul] using hmp.2⟩
    rw [horizSlice_eq_Icc hr hrd le_rfl (by omega)] at hm_slice
    exact Finset.mem_Icc.mp hm_slice
  set y := x % d
  have hy_mem : 1 ≤ y ∧ y ≤ N := by
    simpa [y] using hslice_pres 1 le_rfl hN_pos
  by_contra hne
  have hy2 : 2 ≤ y := by omega
  set c := N / y + 1
  have hc1 : 1 ≤ c := Nat.succ_le_succ (Nat.zero_le _)
  have hcN : c ≤ N := by
    have hdiv2 : N / y ≤ N / 2 :=
      (Nat.le_div_iff_mul_le (by omega : 0 < 2)).mpr (by have := Nat.mul_div_le N y; nlinarith)
    have hN2 : N / 2 + 1 ≤ N := by
      have : 2 ≤ N := by omega
      omega
    exact le_trans (Nat.add_le_add_right hdiv2 1) hN2
  have hcy_gt : N < c * y := by
    have hdm := Nat.div_add_mod N y
    have hmod_lt : N % y < y := Nat.mod_lt N (by omega)
    have hexp : c * y = y * (N / y) + y := by dsimp only [c]; ring
    omega
  have hcy_lt : c * y < d := by
    have hdiv_le : y * (N / y) ≤ N := Nat.mul_div_le N y
    have hexp : c * y = y * (N / y) + y := by dsimp only [c]; ring
    omega
  have hmod_eq : c * x % d = c * y := by
    calc c * x % d = (c % d * (x % d)) % d := Nat.mul_mod c x d
      _ = (c % d * (y % d)) % d := by rw [show x % d = y by rfl, Nat.mod_mod]
      _ = c * y % d := (Nat.mul_mod c y d).symm
      _ = c * y := Nat.mod_eq_of_lt hcy_lt
  have hres := (hslice_pres c hc1 hcN).2
  omega

/-- **UNCONDITIONAL ORDINARY RIGIDITY THEOREM (`H_ord(r, d) = {1}`):**
For ALL `2 ≤ r < d` and ALL `x ∈ unitsFinset (Nat.lcm r d)`,
`aNumber r d x = 0 ↔ x = 1`. -/
theorem H_ord_eq_singleton_one {r d x : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (hx : x ∈ unitsFinset (Nat.lcm r d)) :
    aNumber r d x = 0 ↔ x = 1 := by
  constructor
  · intro ha0
    have hxr : x % r = 1 := ord_mod_r_eq_one hr hrd hx ha0
    have hxd : x % d = 1 := ord_mod_d_eq_one hr hrd hx hxr ha0
    have hxlt : x < Nat.lcm r d := lt_of_mem_unitsFinset hx
    have hxpos : 0 < x := pos_of_mem_unitsFinset
      (le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))) hx
    have hr_dvd : r ∣ x - 1 := by
      have d1 := Nat.div_add_mod x r; refine ⟨x / r, by omega⟩
    have hd_dvd : d ∣ x - 1 := by
      have d2 := Nat.div_add_mod x d; refine ⟨x / d, by omega⟩
    have hlcm_dvd : Nat.lcm r d ∣ x - 1 := Nat.lcm_dvd hr_dvd hd_dvd
    by_contra hne
    have := Nat.le_of_dvd (by omega) hlcm_dvd
    omega
  · rintro rfl
    unfold aNumber
    rw [Finset.card_eq_zero, Finset.filter_eq_empty_iff]
    intro p hp
    push Not
    simp only [jacBasis, muMap, mul_one, Finset.mem_filter, Finset.mem_product,
      Finset.mem_Ico] at hp ⊢
    rcases hp with ⟨⟨⟨ha1, har⟩, ⟨hc1, hcd⟩⟩, hlt⟩
    rw [Nat.mod_eq_of_lt har, Nat.mod_eq_of_lt hcd]
    exact ⟨⟨⟨ha1, har⟩, ⟨hc1, hcd⟩⟩, hlt⟩

/-- **Exact Anti-Correlation Law (`a(x) + a(-x) = g`):**
For ALL `2 ≤ r < d` and ALL `x ∈ unitsFinset (Nat.lcm r d)`,
`aNumber r d x + aNumber r d (Nat.lcm r d - x) = (jacBasis r d).card`. -/
theorem aNumber_add_neg {r d x : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (hx : x ∈ unitsFinset (Nat.lcm r d)) :
    aNumber r d x + aNumber r d (Nat.lcm r d - x) = (jacBasis r d).card := by
  set L := Nat.lcm r d
  have hrL : r ∣ L := Nat.dvd_lcm_left r d
  have hdL : d ∣ L := Nat.dvd_lcm_right r d
  have hcop_r : Nat.Coprime x r := (coprime_of_mem_unitsFinset hx).coprime_dvd_right hrL
  have hcop_d : Nat.Coprime x d := (coprime_of_mem_unitsFinset hx).coprime_dvd_right hdL
  have ⟨hmem_r, _⟩ := mul_mod_mem_and_injOn_Ico hr hcop_r
  have ⟨hmem_d, _⟩ := mul_mod_mem_and_injOn_Ico (by omega : 2 ≤ d) hcop_d
  have hneg_mem : ∀ p ∈ jacBasis r d,
      muMap r d (L - x) p ∈ jacBasis r d ↔ ¬ (muMap r d x p ∈ jacBasis r d) := by
    intro p hp
    have hp' := Finset.mem_filter.mp hp
    have hbox := Finset.mem_product.mp hp'.1
    have ha := Finset.mem_Ico.mp hbox.1
    have hc := Finset.mem_Ico.mp hbox.2
    have hax_mem := Finset.mem_Ico.mp (hmem_r p.1 hbox.1)
    have hcx_mem := Finset.mem_Ico.mp (hmem_d p.2 hbox.2)
    have hneg_r : p.1 * (L - x) % r = r - p.1 * x % r := by
      rw [Nat.mul_mod, sub_mod_eq_sub_mod hr hrL hx]
      have h1 : p.1 * (r - x % r) + p.1 * (x % r) = p.1 * r := by
        have := le_of_lt (Nat.mod_lt x (by omega : 0 < r))
        zify [this]; ring
      have h2 : (p.1 * (r - x % r) + p.1 * x % r) % r = 0 := by
        calc (p.1 * (r - x % r) + p.1 * x % r) % r
            = (p.1 * (r - x % r) % r + p.1 * x % r % r) % r := Nat.add_mod _ _ _
          _ = (p.1 * (r - x % r) % r + p.1 * x % r) % r := by rw [Nat.mod_mod]
          _ = (p.1 * (r - x % r) % r + (p.1 % r * (x % r)) % r) % r := by rw [Nat.mul_mod p.1 x]
          _ = (p.1 * (r - x % r) % r + (p.1 * (x % r)) % r) % r := by
              rw [Nat.mod_eq_of_lt ha.2]
          _ = (p.1 * (r - x % r) + p.1 * (x % r)) % r := (Nat.add_mod _ _ _).symm
          _ = (p.1 * r) % r := by rw [h1]
          _ = 0 := Nat.mul_mod_left p.1 r
      have hlt1 : p.1 * (r - x % r) % r < r := Nat.mod_lt _ (by omega)
      have h3 : (p.1 * (r - x % r) % r + p.1 * x % r) % r = 0 := by
        rwa [Nat.mod_add_mod]
      have hdv : r ∣ p.1 * (r - x % r) % r + p.1 * x % r := Nat.dvd_of_mod_eq_zero h3
      rcases hdv with ⟨k, hk⟩
      have hk1 : k = 1 := by
        have : 0 < p.1 * x % r := hax_mem.1
        have : p.1 * x % r < r := hax_mem.2
        have hpos : 0 < r * k := by omega
        have hlt2 : r * k < 2 * r := by omega
        nlinarith
      rw [hk1, mul_one] at hk
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
      omega
    have hneg_d : p.2 * (L - x) % d = d - p.2 * x % d := by
      rw [Nat.mul_mod, sub_mod_eq_sub_mod (by omega : 2 ≤ d) hdL hx]
      have h1 : p.2 * (d - x % d) + p.2 * (x % d) = p.2 * d := by
        have := le_of_lt (Nat.mod_lt x (by omega : 0 < d))
        zify [this]; ring
      have h2 : (p.2 * (d - x % d) + p.2 * x % d) % d = 0 := by
        calc (p.2 * (d - x % d) + p.2 * x % d) % d
            = (p.2 * (d - x % d) % d + p.2 * x % d % d) % d := Nat.add_mod _ _ _
          _ = (p.2 * (d - x % d) % d + p.2 * x % d) % d := by rw [Nat.mod_mod]
          _ = (p.2 * (d - x % d) % d + (p.2 % d * (x % d)) % d) % d := by rw [Nat.mul_mod p.2 x]
          _ = (p.2 * (d - x % d) % d + (p.2 * (x % d)) % d) % d := by
              rw [Nat.mod_eq_of_lt hc.2]
          _ = (p.2 * (d - x % d) + p.2 * (x % d)) % d := (Nat.add_mod _ _ _).symm
          _ = (p.2 * d) % d := by rw [h1]
          _ = 0 := Nat.mul_mod_left p.2 d
      have hlt1 : p.2 * (d - x % d) % d < d := Nat.mod_lt _ (by omega)
      have h3 : (p.2 * (d - x % d) % d + p.2 * x % d) % d = 0 := by
        rwa [Nat.mod_add_mod]
      have hdv : d ∣ p.2 * (d - x % d) % d + p.2 * x % d := Nat.dvd_of_mod_eq_zero h3
      rcases hdv with ⟨k, hk⟩
      have hk1 : k = 1 := by
        have : 0 < p.2 * x % d := hcx_mem.1
        have : p.2 * x % d < d := hcx_mem.2
        have hpos : 0 < d * k := by omega
        have hlt2 : d * k < 2 * d := by omega
        nlinarith
      rw [hk1, mul_one] at hk
      rw [Nat.mul_mod, Nat.mod_mod, ← Nat.mul_mod]
      omega
    -- Also `(p.2 * x % d) * r ≠ (p.1 * x % r) * d`, because `p.2 * r < p.1 * d`!
    have hneq_diag : (p.2 * x % d) * r ≠ (p.1 * x % r) * d := by
      intro heq
      -- Both sides divided by `g = gcd(r, d)` satisfy `c' * r' = a' * d'`, so multiplying
      -- by `x⁻¹` would give `p.2 * r ≡ p.1 * d (mod L)`, contradicting `0 < p.1*d - p.2*r < r*d`
      -- Wait: even simpler! `(p.2 * x % d) * r = (p.1 * x % r) * d` implies congruence mod `r * d`.
      have hcong_rd : (p.2 * x * r) % (r * d) = (p.1 * x * d) % (r * d) := by
        have h1 : (p.2 * x * r) % (r * d) = (p.2 * x % d) * r := by
          rw [mul_comm r d, Nat.mul_mod_mul_right]
        have h2 : (p.1 * x * d) % (r * d) = (p.1 * x % r) * d := by
          rw [Nat.mul_mod_mul_right]
        rw [h1, h2, heq]
      have hdv_rd : r * d ∣ x * (p.1 * d - p.2 * r) := by
        have hlt_p : p.2 * r < p.1 * d := hp'.2
        have hsub : x * (p.1 * d - p.2 * r) = p.1 * x * d - p.2 * x * r := by
          have hle' : p.2 * x * r ≤ p.1 * x * d := by nlinarith
          zify [le_of_lt hlt_p, hle']; ring
        rw [hsub]
        have hle' : p.2 * x * r ≤ p.1 * x * d := by nlinarith
        have d1 := Nat.div_add_mod (p.1 * x * d) (r * d)
        have d2 := Nat.div_add_mod (p.2 * x * r) (r * d)
        have hq : p.2 * x * r / (r * d) ≤ p.1 * x * d / (r * d) := Nat.div_le_div_right hle'
        refine ⟨p.1 * x * d / (r * d) - p.2 * x * r / (r * d), ?_⟩
        zify [hq, hle'] at d1 d2 hcong_rd ⊢
        linarith
      have hcop_rd : Nat.Coprime x (r * d) := hcop_r.mul_right hcop_d
      have hdv_diff : r * d ∣ p.1 * d - p.2 * r := hcop_rd.symm.dvd_of_dvd_mul_left hdv_rd
      have hpos_diff : 0 < p.1 * d - p.2 * r := by omega
      have hle_diff := Nat.le_of_dvd hpos_diff hdv_diff
      have hp1d : p.1 * d < r * d := Nat.mul_lt_mul_of_pos_right ha.2 (by omega)
      omega
    simp only [jacBasis, muMap, hneg_r, hneg_d, Finset.mem_filter, Finset.mem_product,
      Finset.mem_Ico]
    have hbox_pos : (1 ≤ p.1 * x % r ∧ p.1 * x % r < r) ∧ (1 ≤ p.2 * x % d ∧ p.2 * x % d < d) :=
      ⟨hax_mem, hcx_mem⟩
    have hbox_neg : (1 ≤ r - p.1 * x % r ∧ r - p.1 * x % r < r) ∧
        (1 ≤ d - p.2 * x % d ∧ d - p.2 * x % d < d) :=
      ⟨⟨by omega, by omega⟩, ⟨by omega, by omega⟩⟩
    constructor
    · rintro ⟨_, hlt_neg⟩ ⟨_, hlt_pos⟩
      zify [le_of_lt hax_mem.2, le_of_lt hcx_mem.2] at hlt_neg hlt_pos
      linarith
    · intro hnot
      refine ⟨hbox_neg, ?_⟩
      have hge_pos : (p.1 * x % r) * d ≤ (p.2 * x % d) * r := by
        by_contra hlt; exact hnot ⟨hbox_pos, by omega⟩
      have hgt_pos : (p.1 * x % r) * d < (p.2 * x % d) * r := lt_of_le_of_ne hge_pos hneq_diag.symm
      zify [le_of_lt hax_mem.2, le_of_lt hcx_mem.2] at hgt_pos ⊢
      linarith
  unfold aNumber
  have hfilt_eq :
      ((jacBasis r d).filter fun p => ¬ (muMap r d (L - x) p ∈ jacBasis r d)) =
        ((jacBasis r d).filter fun p => muMap r d x p ∈ jacBasis r d) := by
    ext p
    simp only [Finset.mem_filter, and_congr_right_iff]
    intro hp
    rw [hneg_mem p hp, not_not]
  rw [hfilt_eq, add_comm]
  exact Finset.card_filter_add_card_filter_not _

/-- **UNCONDITIONAL SUPERSPECIAL RIGIDITY THEOREM (`H_all(r, d) = {-1}`):**
For ALL `2 ≤ r < d` and ALL `x ∈ unitsFinset (Nat.lcm r d)`,
`aNumber r d x = (jacBasis r d).card ↔ x = Nat.lcm r d - 1`. -/
theorem H_all_eq_singleton_neg_one {r d x : ℕ} (hr : 2 ≤ r) (hrd : r < d)
    (hx : x ∈ unitsFinset (Nat.lcm r d)) :
    aNumber r d x = (jacBasis r d).card ↔ x = Nat.lcm r d - 1 := by
  set L := Nat.lcm r d
  have hL : 2 ≤ L :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have hanti : aNumber r d x + aNumber r d (L - x) = (jacBasis r d).card :=
    aNumber_add_neg hr hrd hx
  have hx' := sub_mem_unitsFinset hL hx
  have hord := H_ord_eq_singleton_one hr hrd hx'
  have hxlt : x < L := lt_of_mem_unitsFinset hx
  constructor
  · intro ha_eq
    have h0 : aNumber r d (L - x) = 0 := by omega
    have h1 : L - x = 1 := hord.mp h0
    omega
  · intro hx_eq
    have h1 : L - x = 1 := by omega
    have h0 : aNumber r d (L - x) = 0 := hord.mpr h1
    omega

/-- **Exact Average `a`-Number Theorem:**
`2 * ∑_{x ∈ (ℤ/Lℤ)ˣ} a(x) = g * φ(L)` unconditionally for ALL `2 ≤ r < d`. -/
theorem sum_aNumber_eq {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    2 * ∑ x ∈ unitsFinset (Nat.lcm r d), aNumber r d x =
      (jacBasis r d).card * Nat.totient (Nat.lcm r d) := by
  set L := Nat.lcm r d
  have hL : 2 ≤ L :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have hbij : ∑ x ∈ unitsFinset L, aNumber r d x =
      ∑ x ∈ unitsFinset L, aNumber r d (L - x) := by
    symm
    refine Finset.sum_bij (fun x _ => L - x)
      (fun x hx => sub_mem_unitsFinset hL hx) ?_ ?_ (fun _ _ => rfl)
    · intro x₁ hx₁ x₂ hx₂ heq
      have h1 := lt_of_mem_unitsFinset hx₁; have h2 := lt_of_mem_unitsFinset hx₂; omega
    · intro y hy
      exact ⟨L - y, sub_mem_unitsFinset hL hy, sub_sub_cancel_of_mem_unitsFinset hy⟩
  calc 2 * ∑ x ∈ unitsFinset L, aNumber r d x
      = (∑ x ∈ unitsFinset L, aNumber r d x) + (∑ x ∈ unitsFinset L, aNumber r d (L - x)) := by
          rw [← hbij]; ring
    _ = ∑ x ∈ unitsFinset L, (aNumber r d x + aNumber r d (L - x)) := (Finset.sum_add_distrib).symm
    _ = ∑ _x ∈ unitsFinset L, (jacBasis r d).card :=
          Finset.sum_congr rfl fun x hx => aNumber_add_neg hr hrd hx
    _ = (jacBasis r d).card * Nat.totient L := by
          rw [Finset.sum_const, card_unitsFinset, smul_eq_mul, mul_comm]

/-- Rational average `a`-number equals exact half-genus `g / 2` for ALL `2 ≤ r < d`. -/
theorem avg_aNumber_eq_half_genus {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    (∑ x ∈ unitsFinset (Nat.lcm r d), (aNumber r d x : ℚ)) /
      (Nat.totient (Nat.lcm r d) : ℚ) = ((jacBasis r d).card : ℚ) / 2 := by
  have hL : 2 ≤ Nat.lcm r d :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have htot : (Nat.totient (Nat.lcm r d) : ℚ) ≠ 0 :=
    Nat.cast_ne_zero.mpr (ne_of_gt (totient_pos_of_ge_two hL))
  have hsum : (2 : ℚ) * (∑ x ∈ unitsFinset (Nat.lcm r d), (aNumber r d x : ℚ)) =
      ((jacBasis r d).card : ℚ) * (Nat.totient (Nat.lcm r d) : ℚ) := by
    rw [← Nat.cast_sum]
    exact_mod_cast sum_aNumber_eq hr hrd
  field_simp [htot]
  linarith

/-- Jacobian union-delay (non-ordinary) density `δ_{≥ 2}^{∃ω}(C_{r, d})`. -/
def unionDelayDensity (r d : ℕ) : ℚ :=
  (((unitsFinset (Nat.lcm r d)).filter fun x => 0 < aNumber r d x).card : ℚ) /
    (Nat.totient (Nat.lcm r d) : ℚ)

/-- Jacobian superspecial (all-delayed) density `δ_{≥ 2}^{∀ω}(C_{r, d})`. -/
def superspecialDensity (r d : ℕ) : ℚ :=
  (((unitsFinset (Nat.lcm r d)).filter fun x => aNumber r d x = (jacBasis r d).card).card : ℚ) /
    (Nat.totient (Nat.lcm r d) : ℚ)

/-- **MULTI-DIMENSIONAL JACOBIAN UNION-DELAY THEOREM (`50% → 100%`):**
Unconditionally for ALL `2 ≤ r < d`, `unionDelayDensity r d = 1 - 1 / φ(lcm(r, d))`. -/
theorem unionDelayDensity_eq {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    unionDelayDensity r d = 1 - 1 / (Nat.totient (Nat.lcm r d) : ℚ) := by
  unfold unionDelayDensity
  set L := Nat.lcm r d
  have hL : 2 ≤ L :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have hfilt : (unitsFinset L).filter (fun x => 0 < aNumber r d x) = (unitsFinset L).erase 1 := by
    ext x
    simp only [Finset.mem_filter, Finset.mem_erase]
    constructor
    · rintro ⟨hx, hpos⟩
      refine ⟨?_, hx⟩
      intro hx1
      have := (H_ord_eq_singleton_one hr hrd hx).mpr hx1
      omega
    · rintro ⟨hne1, hx⟩
      refine ⟨hx, ?_⟩
      by_contra h0
      have ha0 : aNumber r d x = 0 := by omega
      exact hne1 ((H_ord_eq_singleton_one hr hrd hx).mp ha0)
  rw [hfilt, Finset.card_erase_of_mem (one_mem_unitsFinset hL), card_unitsFinset]
  have htot_pos : 1 ≤ Nat.totient L := totient_pos_of_ge_two hL
  have htot0 : (Nat.totient L : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  rw [Nat.cast_sub htot_pos, Nat.cast_one]
  field_simp [htot0]

/-- **Jacobian Superspecial Density Theorem:**
Unconditionally for ALL `2 ≤ r < d`, `superspecialDensity r d = 1 / φ(lcm(r, d))`. -/
theorem superspecialDensity_eq {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    superspecialDensity r d = 1 / (Nat.totient (Nat.lcm r d) : ℚ) := by
  unfold superspecialDensity
  set L := Nat.lcm r d
  have hL : 2 ≤ L :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have hfilt :
      (unitsFinset L).filter (fun x => aNumber r d x = (jacBasis r d).card) = {L - 1} := by
    ext x
    simp only [Finset.mem_filter, Finset.mem_singleton]
    constructor
    · rintro ⟨hx, hfull⟩
      exact (H_all_eq_singleton_neg_one hr hrd hx).mp hfull
    · rintro rfl
      have hmem : L - 1 ∈ unitsFinset L := sub_mem_unitsFinset hL (one_mem_unitsFinset hL)
      exact ⟨hmem, (H_all_eq_singleton_neg_one hr hrd hmem).mpr rfl⟩
  rw [hfilt, Finset.card_singleton, Nat.cast_one]

/-- Exact complementary sum `δ_{≥ 2}^{∃ω} + δ_{≥ 2}^{∀ω} = 1` for ALL `2 ≤ r < d`. -/
theorem unionDelay_add_superspecial {r d : ℕ} (hr : 2 ≤ r) (hrd : r < d) :
    unionDelayDensity r d + superspecialDensity r d = 1 := by
  rw [unionDelayDensity_eq hr hrd, superspecialDensity_eq hr hrd]
  ring

/-- Convergence to `100%`: for any tolerance `ε > 0`, whenever `1 / ε < φ(lcm(r, d))`,
`1 - ε < unionDelayDensity r d < 1`. -/
theorem unionDelayDensity_arbitrarily_close_to_one {r d : ℕ} {ε : ℚ}
    (hr : 2 ≤ r) (hrd : r < d) (hε : 0 < ε)
    (hphi : 1 / ε < (Nat.totient (Nat.lcm r d) : ℚ)) :
    1 - ε < unionDelayDensity r d ∧ unionDelayDensity r d < 1 := by
  rw [unionDelayDensity_eq hr hrd]
  have hL : 2 ≤ Nat.lcm r d :=
    le_trans hr (Nat.le_of_dvd (Nat.lcm_pos (by omega) (by omega)) (Nat.dvd_lcm_left r d))
  have htot : (0 : ℚ) < Nat.totient (Nat.lcm r d) := Nat.cast_pos.mpr (totient_pos_of_ge_two hL)
  have h1 : 1 / (Nat.totient (Nat.lcm r d) : ℚ) < ε := by
    rw [div_lt_iff₀ htot]
    rw [div_lt_iff₀ hε] at hphi
    linarith
  have h2 : (0 : ℚ) < 1 / (Nat.totient (Nat.lcm r d) : ℚ) := div_pos zero_lt_one htot
  exact ⟨by linarith, by linarith⟩

/-- Flagship Jacobian `H_5 = C_{2, 5}`: genus `g = 2`, union-delay `3 / 4`. -/
theorem flagship_H5 : (jacBasis 2 5).card = 2 ∧ unionDelayDensity 2 5 = 3 / 4 := by
  constructor
  · have h := card_jacBasis_eq (r := 2) (d := 5) (by omega) (by omega)
    have hg : Nat.gcd 2 5 = 1 := by decide
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega)]
    have hL : Nat.lcm 2 5 = 10 := by decide
    have ht : Nat.totient 10 = 4 := by decide
    rw [hL, ht]; norm_num

/-- Flagship Jacobian `H_7 = C_{2, 7}`: genus `g = 3`, union-delay `5 / 6`. -/
theorem flagship_H7 : (jacBasis 2 7).card = 3 ∧ unionDelayDensity 2 7 = 5 / 6 := by
  constructor
  · have h := card_jacBasis_eq (r := 2) (d := 7) (by omega) (by omega)
    have hg : Nat.gcd 2 7 = 1 := by decide
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega)]
    have hL : Nat.lcm 2 7 = 14 := by decide
    have ht : Nat.totient 14 = 6 := by decide
    rw [hL, ht]; norm_num

/-- Flagship Picard Jacobian `C_{3, 4}`: genus `g = 3`, union-delay `3 / 4`. -/
theorem flagship_C34 : (jacBasis 3 4).card = 3 ∧ unionDelayDensity 3 4 = 3 / 4 := by
  constructor
  · have h := card_jacBasis_eq (r := 3) (d := 4) (by omega) (by omega)
    have hg : Nat.gcd 3 4 = 1 := by decide
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega)]
    have hL : Nat.lcm 3 4 = 12 := by decide
    have ht : Nat.totient 12 = 4 := by decide
    rw [hL, ht]; norm_num

/-- Flagship Picard Jacobian `C_{3, 5}`: genus `g = 4`, union-delay `7 / 8`. -/
theorem flagship_C35 : (jacBasis 3 5).card = 4 ∧ unionDelayDensity 3 5 = 7 / 8 := by
  constructor
  · have h := card_jacBasis_eq (r := 3) (d := 5) (by omega) (by omega)
    have hg : Nat.gcd 3 5 = 1 := by decide
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega)]
    have hL : Nat.lcm 3 5 = 15 := by decide
    have ht : Nat.totient 15 = 8 := by decide
    rw [hL, ht]; norm_num

/-- Flagship Fermat-quotient Jacobian `C_{4, 5}`: genus `g = 6`, union-delay `7 / 8`. -/
theorem flagship_C45 : (jacBasis 4 5).card = 6 ∧ unionDelayDensity 4 5 = 7 / 8 := by
  constructor
  · have h := card_jacBasis_eq (r := 4) (d := 5) (by omega) (by omega)
    have hg : Nat.gcd 4 5 = 1 := by decide
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega)]
    have hL : Nat.lcm 4 5 = 20 := by decide
    have ht : Nat.totient 20 = 8 := by decide
    rw [hL, ht]; norm_num

/-- Flagship Jacobian `C_{5, 7}`: genus `g = 12`, union-delay `23 / 24`. -/
theorem flagship_C57 : (jacBasis 5 7).card = 12 ∧ unionDelayDensity 5 7 = 23 / 24 := by
  constructor
  · have h := card_jacBasis_eq (r := 5) (d := 7) (by omega) (by omega)
    have hg : Nat.gcd 5 7 = 1 := by decide
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega)]
    have hL : Nat.lcm 5 7 = 35 := by decide
    have ht : Nat.totient 35 = 24 := by decide
    rw [hL, ht]; norm_num

/-- Infinite prime hyperelliptic tower `H_q = C_{2, q}` (`q ≥ 3` odd prime):
`2 * g = q - 1` and `unionDelayDensity 2 q = (q - 2) / (q - 1) → 1`. -/
theorem flagship_Hq_prime {q : ℕ} (hq : Nat.Prime q) (hq3 : 3 ≤ q) :
    2 * (jacBasis 2 q).card = q - 1 ∧
      unionDelayDensity 2 q = ((q - 2 : ℕ) : ℚ) / ((q - 1 : ℕ) : ℚ) := by
  have hcop : Nat.Coprime 2 q := by
    rw [Nat.coprime_comm]
    exact hq.coprime_iff_not_dvd.mpr fun h => by have := Nat.le_of_dvd (by decide) h; omega
  constructor
  · have h := card_jacBasis_eq (r := 2) (d := q) (by omega) (by omega)
    rw [hcop.gcd_eq_one] at h
    omega
  · rw [unionDelayDensity_eq (by omega) (by omega), hcop.lcm_eq_mul,
      Nat.totient_mul hcop, Nat.totient_prime Nat.prime_two, Nat.totient_prime hq]
    simp only [show 2 - 1 = 1 by rfl, one_mul]
    have hq1 : ((q - 1 : ℕ) : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    have hq2 : ((q - 2 : ℕ) : ℚ) = ((q - 1 : ℕ) : ℚ) - 1 := by
      rw [Nat.cast_sub (by omega : 2 ≤ q), Nat.cast_sub (by omega : 1 ≤ q)]
      push_cast
      ring
    rw [hq2]
    field_simp [hq1]

end JacobianUnionDelayRigidity

/-! ==========================================================================
    PART III — Golden-Corridor `β = 4` Phase Transition & Tribonacci
               Zeckendorf Pair-Collapse
    ========================================================================== -/

section GoldenCorridorAndDiophantineTower

/-- Exact `β = 4` phase-transition algebraic identity:
`(β - 1) - (2 β - 2) / (β - 2) = (β - 1)(β - 4) / (β - 2)`. -/
theorem beta4_phase_transition_identity {β : ℝ} (hβ : β ≠ 2) :
    (β - 1) - (2 * β - 2) / (β - 2) = (β - 1) * (β - 4) / (β - 2) := by
  have hne : β - 2 ≠ 0 := sub_ne_zero.mpr hβ
  field_simp [hne]
  ring

/-- Sharp `β = 4` phase transition: for `β > 2`, the elementary upper bound
`(2 β - 2) / (β - 2)` collapses to `≤ β - 1` IF AND ONLY IF `β ≥ 4`. -/
theorem beta4_exact_mu_iff {β : ℝ} (hβ : 2 < β) :
    (2 * β - 2) / (β - 2) ≤ β - 1 ↔ 4 ≤ β := by
  have hpos : 0 < β - 2 := by linarith
  have h1 : 0 < β - 1 := by linarith
  rw [div_le_iff₀ hpos]
  constructor <;> intro h <;> nlinarith

/-- Inside the open corridor `2 < β < 4`, the elementary triangle-inequality bound
strictly exceeds `β - 1`. -/
theorem beta4_strict_gap_in_corridor {β : ℝ} (h2 : 2 < β) (h4 : β < 4) :
    β - 1 < (2 * β - 2) / (β - 2) := by
  have hpos : 0 < β - 2 := by linarith
  rw [lt_div_iff₀ hpos]
  nlinarith

/-- Roy Golden Corridor equivalence:
`β - 1 ∈ (2, 5 - √5) ↔ β ∈ (3, 6 - √5)`. -/
theorem roy_corridor_iff (β : ℝ) :
    (2 < β - 1 ∧ β - 1 < 5 - Real.sqrt 5) ↔ (3 < β ∧ β < 6 - Real.sqrt 5) := by
  constructor <;> rintro ⟨h1, h2⟩ <;> exact ⟨by linarith, by linarith⟩

/-- Strict containment of the Roy Golden Corridor inside `(3, 4)`:
`3 < 6 - √5 < 4`. -/
theorem roy_corridor_contained_in_3_4 :
    3 < 6 - Real.sqrt 5 ∧ 6 - Real.sqrt 5 < 4 := by
  have hgt2 : (2 : ℝ) < Real.sqrt 5 := by
    have h4 : Real.sqrt 4 = (2 : ℝ) := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [← h4]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  have hlt3 : Real.sqrt 5 < 3 := by
    have h9 : Real.sqrt 9 = (3 : ℝ) := by
      rw [show (9 : ℝ) = 3 ^ 2 by norm_num, Real.sqrt_sq (by norm_num)]
    rw [← h9]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  exact ⟨by linarith, by linarith⟩

/-- All-Degrees Uniform Collapse Threshold: for every `d ≥ 1` and `β > d + 1`,
`d / (β - 1 - d) ≤ d ↔ β ≥ d + 2`. -/
theorem uniform_collapse_threshold_iff {d : ℕ} {β : ℝ} (hd : 1 ≤ d)
    (hβ : (d : ℝ) + 1 < β) :
    (d : ℝ) / (β - 1 - (d : ℝ)) ≤ (d : ℝ) ↔ (d : ℝ) + 2 ≤ β := by
  have hpos : 0 < β - 1 - (d : ℝ) := by linarith
  have hd_pos : (0 : ℝ) < d := Nat.cast_pos.mpr (by omega)
  rw [div_le_iff₀ hpos]
  constructor <;> intro h <;> nlinarith

/-- Uniform exponent collapse `max(d, d / (β - 1 - d)) = d ↔ β ≥ d + 2`. -/
theorem uniform_max_eq_d_iff {d : ℕ} {β : ℝ} (hd : 1 ≤ d) (hβ : (d : ℝ) + 1 < β) :
    max (d : ℝ) ((d : ℝ) / (β - 1 - (d : ℝ))) = (d : ℝ) ↔ (d : ℝ) + 2 ≤ β := by
  rw [max_eq_left_iff]
  exact uniform_collapse_threshold_iff hd hβ

/-- Exact All-Degrees Ordinary Tower Identity:
`(β - 2) - (d * β) / (β - 1 - d) = (β - 1)(β - (2 d + 2)) / (β - 1 - d)`. -/
theorem ordinary_tower_identity {d : ℕ} {β : ℝ} (hβ : β ≠ (d : ℝ) + 1) :
    (β - 2) - ((d : ℝ) * β) / (β - 1 - (d : ℝ)) =
      (β - 1) * (β - (2 * (d : ℝ) + 2)) / (β - 1 - (d : ℝ)) := by
  have hne : β - 1 - (d : ℝ) ≠ 0 := by intro h; exact hβ (by linarith)
  field_simp [hne]
  ring

/-- **All-Degrees Exact Ordinary Exponent Threshold (`w_d = β - 2 ↔ β ≥ 2 d + 2`):**
for every `d ≥ 1` and `β > d + 1`,
`max(β - 2, d * β / (β - 1 - d)) = β - 2 ↔ β ≥ 2 d + 2`. -/
theorem ordinary_tower_exact_iff {d : ℕ} {β : ℝ} (hd : 1 ≤ d) (hβ : (d : ℝ) + 1 < β) :
    max (β - 2) (((d : ℝ) * β) / (β - 1 - (d : ℝ))) = β - 2 ↔
      2 * (d : ℝ) + 2 ≤ β := by
  rw [max_eq_left_iff]
  have hpos : 0 < β - 1 - (d : ℝ) := by linarith
  have h1 : 0 < β - 1 := by
    have : (1 : ℝ) ≤ d := by exact_mod_cast hd
    linarith
  rw [div_le_iff₀ hpos]
  constructor <;> intro h <;> nlinarith

/-- Flagship `β = 6, d = 2` simultaneous exact witness: `μ = 5`, `w_2 = 4`, `ŵ_2 = 2`. -/
theorem beta6_exact_tower_witness :
    ((6 : ℝ) - 1 = 5) ∧
      max ((6 : ℝ) - 2) ((2 * 6 : ℝ) / (6 - 1 - 2)) = 4 ∧
      max (2 : ℝ) ((2 : ℝ) / (6 - 1 - 2)) = 2 := by
  norm_num

/-- Universal partial-product coprimality for ALL bases `b ≥ 2` and ALL positive schedules:
`gcd(∏_{i < m} (b^(q i) - 1), b^(∑_{i < m} q i)) = 1`. -/
theorem partial_product_coprime {b m : ℕ} {q : ℕ → ℕ} (hb : 2 ≤ b)
    (hq : ∀ i, 1 ≤ q i) :
    Nat.Coprime (∏ i ∈ Finset.range m, (b ^ q i - 1)) (b ^ (∑ i ∈ Finset.range m, q i)) := by
  refine Nat.Coprime.pow_right _ ?_
  refine Nat.Coprime.prod_left fun i _ => ?_
  have hpos : 1 ≤ b ^ q i := Nat.one_le_pow (q i) b (by omega)
  have hb_dvd : b ∣ b ^ q i := dvd_pow_self b (by have := hq i; omega)
  rw [Nat.coprime_comm]
  by_contra hnc
  obtain ⟨p, hp, hpb, hpbm1⟩ := Nat.Prime.not_coprime_iff_dvd.mp hnc
  have hppow : p ∣ b ^ q i := dvd_trans hpb hb_dvd
  have hp1 : p ∣ 1 := by
    have hsub : b ^ q i - (b ^ q i - 1) = 1 := by omega
    rw [← hsub]
    exact Nat.dvd_sub hppow hpbm1
  exact hp.not_dvd_one hp1

/-- The 2-parameter Perron recurrence `q (i + n) = q (i + n - 1) + 2 k * q i` preserves
odd parity forever from any odd seed. -/
theorem perron_recurrence_odd_preserving {n k : ℕ} {q : ℕ → ℕ} (hn : 2 ≤ n)
    (hseed : ∀ i < n, q i % 2 = 1)
    (hrec : ∀ i, q (i + n) = q (i + n - 1) + 2 * k * q i) :
    ∀ i, q i % 2 = 1 := by
  intro i
  induction i using Nat.strong_induction_on with
  | h i ih =>
    by_cases hlt : i < n
    · exact hseed i hlt
    · set j := i - n
      have hi : i = j + n := by omega
      rw [hi, hrec j]
      have hprev : q (j + n - 1) % 2 = 1 := ih (j + n - 1) (by omega)
      have hev : (2 * k * q j) % 2 = 0 := by
        rw [show 2 * k * q j = 2 * (k * q j) by ring, Nat.mul_mod_right]
      omega

/-- The Tribonacci-squared odd recurrence `q (i + 3) = 3 q (i + 2) + q (i + 1) + q i`
preserves odd parity forever. -/
theorem trib_odd_recurrence_odd {q : ℕ → ℕ}
    (h0 : q 0 % 2 = 1) (h1 : q 1 % 2 = 1) (h2 : q 2 % 2 = 1)
    (hrec : ∀ i, q (i + 3) = 3 * q (i + 2) + q (i + 1) + q i) :
    ∀ i, q i % 2 = 1 := by
  intro i
  induction i using Nat.strong_induction_on with
  | h i ih =>
    match i with
    | 0 => exact h0
    | 1 => exact h1
    | 2 => exact h2
    | j + 3 =>
      rw [hrec j]
      have a := ih (j + 2) (by omega)
      have b := ih (j + 1) (by omega)
      have c := ih j (by omega)
      omega

/-- The Silver-17 odd recurrence `q (i + 2) = 3 q (i + 1) + 2 q i` preserves odd parity. -/
theorem silver17_recurrence_odd {q : ℕ → ℕ}
    (h0 : q 0 % 2 = 1) (h1 : q 1 % 2 = 1)
    (hrec : ∀ i, q (i + 2) = 3 * q (i + 1) + 2 * q i) :
    ∀ i, q i % 2 = 1 := by
  intro i
  induction i using Nat.strong_induction_on with
  | h i ih =>
    match i with
    | 0 => exact h0
    | 1 => exact h1
    | j + 2 =>
      rw [hrec j]
      have a := ih (j + 1) (by omega)
      omega

/-- The Bronze-13 odd recurrence `q (i + 2) + 3 = 3 q (i + 1) + q i` preserves odd parity. -/
theorem bronze13_recurrence_odd {q : ℕ → ℕ}
    (h0 : q 0 % 2 = 1) (h1 : q 1 % 2 = 1)
    (hrec : ∀ i, q (i + 2) + 3 = 3 * q (i + 1) + q i) :
    ∀ i, q i % 2 = 1 := by
  intro i
  induction i using Nat.strong_induction_on with
  | h i ih =>
    match i with
    | 0 => exact h0
    | 1 => exact h1
    | j + 2 =>
      have hj := hrec j
      have a := ih (j + 1) (by omega)
      have b := ih j (by omega)
      omega

end GoldenCorridorAndDiophantineTower

/-! ### Section 3B — Tribonacci Sequence, Exact Zero-Carry Pair-Collapse,
        Strict Non-Overlap, & Even-`r` Bragg Phase Cancellation -/

section TribonacciZeckendorfAndBragg

/-- Canonical Tribonacci word-length sequence `T_0 = 1, T_1 = 2, T_2 = 4`,
`T_{n + 3} = T_{n + 2} + T_{n + 1} + T_n`. -/
def trib : ℕ → ℕ
  | 0 => 1
  | 1 => 2
  | 2 => 4
  | n + 3 => trib (n + 2) + trib (n + 1) + trib n

/-- Every Tribonacci length is positive. -/
theorem trib_pos (n : ℕ) : 0 < trib n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    match n with
    | 0 => decide
    | 1 => decide
    | 2 => decide
    | k + 3 =>
      simp only [trib]
      have h1 := ih (k + 2) (by omega)
      omega

/-- Exact step strict increase `trib n < trib (n + 1)`. -/
theorem trib_lt_succ (n : ℕ) : trib n < trib (n + 1) := by
  match n with
  | 0 => decide
  | 1 => decide
  | k + 2 =>
    simp only [trib]
    have h1 := trib_pos (k + 1)
    have h2 := trib_pos k
    omega

/-- Tribonacci lengths are strictly increasing. -/
theorem trib_strictMono : StrictMono trib :=
  strictMono_nat_of_lt_succ trib_lt_succ

/-- Exact zero-carry 3-term Tribonacci collapse identity:
`T_{3m} + T_{3m - 1} + T_{3m - 2} = T_{3m + 1}` for ALL `m ≥ 1`. -/
theorem trib_three_term_collapse {m : ℕ} (hm : 1 ≤ m) :
    trib (3 * m) + trib (3 * m - 1) + trib (3 * m - 2) = trib (3 * m + 1) := by
  obtain ⟨k, rfl⟩ : ∃ k, m = k + 1 := ⟨m - 1, by omega⟩
  have h1 : 3 * (k + 1) + 1 = (3 * k + 1) + 3 := by omega
  have h2 : 3 * (k + 1) = (3 * k + 1) + 2 := by omega
  have h3 : 3 * (k + 1) - 1 = (3 * k + 1) + 1 := by omega
  have h4 : 3 * (k + 1) - 2 = 3 * k + 1 := by omega
  rw [h1, h4, h3, h2]
  rfl

/-- Exact 2-step Tribonacci-squared recurrence:
`T_{n + 6} = 3 T_{n + 4} + T_{n + 2} + T_n` for ALL `n`. -/
theorem trib_even_step_recurrence (n : ℕ) :
    trib (n + 6) = 3 * trib (n + 4) + trib (n + 2) + trib n := by
  have h6 : trib (n + 6) = trib (n + 5) + trib (n + 4) + trib (n + 3) := rfl
  have h5 : trib (n + 5) = trib (n + 4) + trib (n + 3) + trib (n + 2) := rfl
  have h3 : trib (n + 3) = trib (n + 2) + trib (n + 1) + trib n := rfl
  have h4 : trib (n + 4) = trib (n + 3) + trib (n + 2) + trib (n + 1) := rfl
  omega

/-- Exact period-4 parity law for Tribonacci lengths: `T_{n + 4} ≡ T_n (mod 2)`. -/
theorem trib_mod_two_periodic (n : ℕ) : trib (n + 4) % 2 = trib n % 2 := by
  have h4 : trib (n + 4) = trib (n + 3) + trib (n + 2) + trib (n + 1) := rfl
  have h3 : trib (n + 3) = trib (n + 2) + trib (n + 1) + trib n := rfl
  omega

/-- Exact parity pattern of `T_n mod 2` (`1, 0, 0, 1` repeating with period 4):
`T_{2i + 3} + T_{2i + 4}` is ALWAYS even! -/
theorem trib_pair_even (i : ℕ) : 2 ∣ trib (2 * i + 3) + trib (2 * i + 4) := by
  have hmod : ∀ n, trib n % 2 = trib (n % 4) % 2 := by
    intro n
    induction n using Nat.strong_induction_on with
    | h n ih =>
      by_cases h4 : n < 4
      · rw [Nat.mod_eq_of_lt h4]
      · have heq : n = (n - 4) + 4 := by omega
        rw [heq, trib_mod_two_periodic, ih (n - 4) (by omega), Nat.add_mod_right]
  have h1 := hmod (2 * i + 3)
  have h2 := hmod (2 * i + 4)
  have hr : i % 2 = 0 ∨ i % 2 = 1 := by omega
  rcases hr with h0 | h1'
  · have m1 : (2 * i + 3) % 4 = 3 := by omega
    have m2 : (2 * i + 4) % 4 = 0 := by omega
    rw [m1] at h1; rw [m2] at h2
    have t3 : trib 3 % 2 = 1 := by decide
    have t0 : trib 0 % 2 = 1 := by decide
    omega
  · have m1 : (2 * i + 3) % 4 = 1 := by omega
    have m2 : (2 * i + 4) % 4 = 2 := by omega
    rw [m1] at h1; rw [m2] at h2
    have t1 : trib 1 % 2 = 0 := by decide
    have t2 : trib 2 % 2 = 0 := by decide
    omega

/-- Canonical Rauzy-fractal half-shift schedule `q_i^{Rauzy} = (T_{2i + 3} + T_{2i + 4}) / 2`. -/
def qRauzy (i : ℕ) : ℕ :=
  (trib (2 * i + 3) + trib (2 * i + 4)) / 2

/-- Exact doubling identity `2 * qRauzy i = T_{2i + 3} + T_{2i + 4}`. -/
theorem two_mul_qRauzy (i : ℕ) : 2 * qRauzy i = trib (2 * i + 3) + trib (2 * i + 4) := by
  unfold qRauzy
  exact Nat.mul_div_cancel' (trib_pair_even i)

/-- Explicit initial Rauzy shifts `q_1 = 34, q_2 = 115, q_3 = 389, q_4 = 1316`. -/
theorem qRauzy_initial_values :
    qRauzy 1 = 34 ∧ qRauzy 2 = 115 ∧ qRauzy 3 = 389 ∧ qRauzy 4 = 1316 := by
  decide

/-- Exact step difference `qRauzy (i + 1) = qRauzy i + T_{2i + 5}`. -/
theorem qRauzy_step (i : ℕ) : qRauzy (i + 1) = qRauzy i + trib (2 * i + 5) := by
  have h1 := two_mul_qRauzy (i + 1)
  have h2 := two_mul_qRauzy i
  have hrec : trib (2 * (i + 1) + 4) =
      trib (2 * i + 5) + trib (2 * i + 4) + trib (2 * i + 3) := rfl
  have hidx : 2 * (i + 1) + 3 = 2 * i + 5 := by ring
  rw [hidx] at h1
  omega

/-- Exact Tribonacci-squared recurrence for `qRauzy`:
`qRauzy (i + 3) = 3 * qRauzy (i + 2) + qRauzy (i + 1) + qRauzy i`. -/
theorem qRauzy_recurrence (i : ℕ) :
    qRauzy (i + 3) = 3 * qRauzy (i + 2) + qRauzy (i + 1) + qRauzy i := by
  have h3 := two_mul_qRauzy (i + 3)
  have h2 := two_mul_qRauzy (i + 2)
  have h1 := two_mul_qRauzy (i + 1)
  have h0 := two_mul_qRauzy i
  have e1 := trib_even_step_recurrence (2 * i + 3)
  have e2 := trib_even_step_recurrence (2 * i + 4)
  have i1 : 2 * (i + 3) + 3 = (2 * i + 3) + 6 := by ring
  have i2 : 2 * (i + 3) + 4 = (2 * i + 4) + 6 := by ring
  have i3 : 2 * (i + 2) + 3 = (2 * i + 3) + 4 := by ring
  have i4 : 2 * (i + 2) + 4 = (2 * i + 4) + 4 := by ring
  have i5 : 2 * (i + 1) + 3 = (2 * i + 3) + 2 := by ring
  have i6 : 2 * (i + 1) + 4 = (2 * i + 4) + 2 := by ring
  rw [i1, i2] at h3; rw [i3, i4] at h2; rw [i5, i6] at h1
  omega

/-- Exact canonical Zeckendorf telescoping identity:
`qRauzy i = T_0 + ∑_{k=0}^{i+1} T_{2k + 1}` for all `i ≥ 1`. -/
theorem qRauzy_telescoping {i : ℕ} (hi : 1 ≤ i) :
    qRauzy i = trib 0 + ∑ k ∈ Finset.range (i + 2), trib (2 * k + 1) := by
  obtain ⟨m, rfl⟩ : ∃ m, i = m + 1 := ⟨i - 1, by omega⟩
  induction m with
  | zero => decide
  | succ k ih =>
    have hstep := qRauzy_step (k + 1)
    rw [hstep, ih (by omega)]
    conv_rhs => rw [show k + 1 + 1 + 2 = (k + 1 + 2) + 1 by ring, Finset.sum_range_succ]
    rw [show 2 * (k + 1 + 2) + 1 = 2 * (k + 1) + 5 by ring,
      show k + 1 + 2 = k + 3 by ring]
    omega

/-- Exact adjacent pair-collapse to a SINGLE Tribonacci number:
`qRauzy i + qRauzy (i + 1) = T_{2i + 6}` for all `i ≥ 1`. -/
theorem qRauzy_adj_pair_collapse (i : ℕ) :
    qRauzy i + qRauzy (i + 1) = trib (2 * i + 6) := by
  have h1 := two_mul_qRauzy i
  have h2 := qRauzy_step i
  have h6 : trib (2 * i + 6) = trib (2 * i + 5) + trib (2 * i + 4) + trib (2 * i + 3) := rfl
  omega

/-- Exact general Zeckendorf pair-collapse identity for ALL `1 ≤ i < j`:
`qRauzy i + qRauzy j = T_{2i + 6} + ∑_{k = i + 3}^{j + 1} T_{2k + 1}`. -/
theorem qRauzy_pair_collapse {i j : ℕ} (_hi : 1 ≤ i) (hij : i < j) :
    qRauzy i + qRauzy j =
      trib (2 * i + 6) + ∑ k ∈ Finset.Icc (i + 3) (j + 1), trib (2 * k + 1) := by
  obtain ⟨d, rfl⟩ : ∃ d, j = (i + 1) + d := ⟨j - (i + 1), by omega⟩
  induction d with
  | zero =>
    simp only [add_zero, Finset.Icc_eq_empty (by omega : ¬ (i + 3 ≤ i + 1 + 1)),
      Finset.sum_empty]
    exact qRauzy_adj_pair_collapse i
  | succ k ih =>
    have hstep := qRauzy_step (i + 1 + k)
    have hIcc : Finset.Icc (i + 3) (i + 1 + (k + 1) + 1) =
        insert (i + 3 + k) (Finset.Icc (i + 3) (i + 1 + k + 1)) := by
      ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
    rw [show i + 1 + (k + 1) = (i + 1 + k) + 1 by omega, hstep,
      show i + 1 + k + 1 + 1 = i + 1 + (k + 1) + 1 by omega, hIcc,
      Finset.sum_insert (by simp only [Finset.mem_Icc]; omega),
      ← add_assoc, ih (by omega), show 2 * (i + 3 + k) + 1 = 2 * (i + 1 + k) + 5 by ring]
    ring

/-- Exact super-gap inequality for `qRauzy`:
`∑_{i=1}^m qRauzy i + 3 ≤ qRauzy (m + 1)` for ALL `m ≥ 1`. -/
theorem qRauzy_supergap {m : ℕ} (hm : 1 ≤ m) :
    (∑ i ∈ Finset.Icc 1 m, qRauzy i) + 3 ≤ qRauzy (m + 1) := by
  -- Stronger inductive invariant: `2 * ∑_{i=1}^m qRauzy i + 6 ≤ qRauzy (m + 1)`!
  suffices hstrong : ∀ n, 1 ≤ n → 2 * (∑ i ∈ Finset.Icc 1 n, qRauzy i) + 6 ≤ qRauzy (n + 1) by
    have h := hstrong m hm
    omega
  intro n hn
  obtain ⟨k, rfl⟩ : ∃ k, n = k + 1 := ⟨n - 1, by omega⟩
  induction k with
  | zero =>
    have hI : Finset.Icc 1 (0 + 1) = {1} := by decide
    rw [hI, Finset.sum_singleton, show 0 + 1 + 1 = 2 by rfl]
    have hv := qRauzy_initial_values
    omega
  | succ j ih =>
    have hI : Finset.Icc 1 (j + 1 + 1) = insert (j + 2) (Finset.Icc 1 (j + 1)) := by
      ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
    rw [hI, Finset.sum_insert (by simp only [Finset.mem_Icc]; omega)]
    have hih : 2 * ∑ i ∈ Finset.Icc 1 (j + 1), qRauzy i + 6 ≤ qRauzy (j + 2) := ih (by omega)
    have h3 : 3 * qRauzy (j + 2) ≤ qRauzy (j + 3) := by
      match j with
      | 0 =>
        have hv := qRauzy_initial_values
        change 3 * qRauzy 2 ≤ qRauzy 3
        omega
      | r + 1 =>
        have hrec := qRauzy_recurrence (r + 1)
        change 3 * qRauzy (r + 3) ≤ qRauzy (r + 4)
        have hrec' : qRauzy (r + 4) = 3 * qRauzy (r + 3) + qRauzy (r + 2) + qRauzy (r + 1) := hrec
        omega
    change 2 * (qRauzy (j + 2) + ∑ i ∈ Finset.Icc 1 (j + 1), qRauzy i) + 6 ≤ qRauzy (j + 3)
    omega

/-- Universal strict subset-sum separation for ANY super-gapped schedule:
if `q 1 ≥ 3` and `∑_{i=1}^m q i + 3 ≤ q (m + 1)` for all `m ≥ 1`, then distinct
finite subsets `S₁ ≠ S₂` of `ℕ_{≥ 1}` have subset sums separated by at least `3`! -/
theorem supergap_subset_sum_sep {q : ℕ → ℕ} (hq1 : 3 ≤ q 1)
    (hgap : ∀ m ≥ 1, (∑ i ∈ Finset.Icc 1 m, q i) + 3 ≤ q (m + 1))
    {S₁ S₂ : Finset ℕ} (hS₁ : ∀ i ∈ S₁, 1 ≤ i) (hS₂ : ∀ i ∈ S₂, 1 ≤ i)
    (hne : S₁ ≠ S₂) :
    3 ≤ Int.natAbs ((∑ i ∈ S₁, (q i : ℤ)) - (∑ i ∈ S₂, (q i : ℤ))) := by
  have hsym_ne : (symmDiff S₁ S₂).Nonempty := by
    by_contra hempty
    rw [Finset.not_nonempty_iff_eq_empty, ← Finset.bot_eq_empty, symmDiff_eq_bot] at hempty
    exact hne hempty
  set M := (symmDiff S₁ S₂).max' hsym_ne
  have hM_mem : M ∈ symmDiff S₁ S₂ := Finset.max'_mem _ hsym_ne
  have hM_pos : 1 ≤ M := by
    rw [Finset.mem_symmDiff] at hM_mem
    rcases hM_mem with ⟨h, _⟩ | ⟨h, _⟩
    · exact hS₁ M h
    · exact hS₂ M h
  -- Split into the two symmetric cases `M ∈ S₁ \ S₂` vs `M ∈ S₂ \ S₁`.
  have hone : ∀ {A B : Finset ℕ}, (∀ i ∈ A, 1 ≤ i) → (∀ i ∈ B, 1 ≤ i) →
      M ∈ A → M ∉ B → (∀ k ∈ symmDiff A B, k ≤ M) →
      (∑ i ∈ B, q i) + 3 ≤ ∑ i ∈ A, q i := by
    intro A B hA hB hMA hMB hmax
    have hhi : A.filter (fun i => M < i) = B.filter (fun i => M < i) := by
      ext i; simp only [Finset.mem_filter]
      constructor
      · rintro ⟨hiA, hgt⟩
        refine ⟨?_, hgt⟩
        by_contra hiB
        have hle := hmax i (Finset.mem_symmDiff.mpr (Or.inl ⟨hiA, hiB⟩))
        omega
      · rintro ⟨hiB, hgt⟩
        refine ⟨?_, hgt⟩
        by_contra hiA
        have hle := hmax i (Finset.mem_symmDiff.mpr (Or.inr ⟨hiB, hiA⟩))
        omega
    have hsplitA : ∑ i ∈ A, q i =
        (∑ i ∈ A.filter (fun i => M < i), q i) + (∑ i ∈ A.filter (fun i => ¬ (M < i)), q i) :=
      (Finset.sum_filter_add_sum_filter_not A (fun i => M < i) q).symm
    have hsplitB : ∑ i ∈ B, q i =
        (∑ i ∈ B.filter (fun i => M < i), q i) + (∑ i ∈ B.filter (fun i => ¬ (M < i)), q i) :=
      (Finset.sum_filter_add_sum_filter_not B (fun i => M < i) q).symm
    have hMA_filt : M ∈ A.filter (fun i => ¬ (M < i)) :=
      Finset.mem_filter.mpr ⟨hMA, by omega⟩
    have hA_lo : q M ≤ ∑ i ∈ A.filter (fun i => ¬ (M < i)), q i :=
      Finset.single_le_sum (fun _ _ => Nat.zero_le _) hMA_filt
    have hB_sub : B.filter (fun i => ¬ (M < i)) ⊆ Finset.Icc 1 (M - 1) := by
      intro i hi
      rcases Finset.mem_filter.mp hi with ⟨hiB, hle⟩
      have hneM : i ≠ M := fun heq => hMB (heq ▸ hiB)
      exact Finset.mem_Icc.mpr ⟨hB i hiB, by omega⟩
    have hB_lo : ∑ i ∈ B.filter (fun i => ¬ (M < i)), q i ≤
        ∑ i ∈ Finset.Icc 1 (M - 1), q i :=
      Finset.sum_le_sum_of_subset_of_nonneg hB_sub (fun _ _ _ => Nat.zero_le _)
    have hqM_ge : (∑ i ∈ Finset.Icc 1 (M - 1), q i) + 3 ≤ q M := by
      by_cases hM1 : M = 1
      · rw [hM1]; simp [hq1]
      · have h := hgap (M - 1) (by omega)
        rwa [show M - 1 + 1 = M by omega] at h
    rw [hsplitA, hsplitB, hhi]
    omega
  rw [Finset.mem_symmDiff] at hM_mem
  rcases hM_mem with ⟨hM1, hM2⟩ | ⟨hM2, hM1⟩
  · have h := hone hS₁ hS₂ hM1 hM2 (fun k hk => Finset.le_max' _ k hk)
    have hZ : (∑ i ∈ S₂, (q i : ℤ)) + 3 ≤ ∑ i ∈ S₁, (q i : ℤ) := by
      rw [← Nat.cast_sum, ← Nat.cast_sum]; exact_mod_cast h
    omega
  · have h := hone hS₂ hS₁ hM2 hM1 (fun k hk => Finset.le_max' _ k (by rwa [symmDiff_comm]))
    have hZ : (∑ i ∈ S₁, (q i : ℤ)) + 3 ≤ ∑ i ∈ S₂, (q i : ℤ) := by
      rw [← Nat.cast_sum, ← Nat.cast_sum]; exact_mod_cast h
    omega

/-- **Strict Block-Disjointness of Tribonacci Rauzy Stealth Phason Hotels:**
For any two distinct finite subsets `S₁ ≠ S₂` of `ℕ_{≥ 1}`, the flipped `ab ↔ ba` pairs
`{4 + ∑_{S₁} qRauzy, 5 + ∑_{S₁} qRauzy}` and `{4 + ∑_{S₂} qRauzy, 5 + ∑_{S₂} qRauzy}`
are 100% disjoint! -/
theorem rauzy_stealth_hotel_blocks_disjoint {S₁ S₂ : Finset ℕ}
    (hS₁ : ∀ i ∈ S₁, 1 ≤ i) (hS₂ : ∀ i ∈ S₂, 1 ≤ i) (hne : S₁ ≠ S₂) :
    Disjoint ({4 + ∑ i ∈ S₁, qRauzy i, 5 + ∑ i ∈ S₁, qRauzy i} : Finset ℕ)
      ({4 + ∑ i ∈ S₂, qRauzy i, 5 + ∑ i ∈ S₂, qRauzy i} : Finset ℕ) := by
  have hsep := supergap_subset_sum_sep (q := qRauzy)
    (by have := qRauzy_initial_values; omega)
    (fun m hm => qRauzy_supergap hm) hS₁ hS₂ hne
  rw [Finset.disjoint_left]
  intro x hx1 hx2
  simp only [Finset.mem_insert, Finset.mem_singleton] at hx1 hx2
  rw [← Nat.cast_sum, ← Nat.cast_sum] at hsep
  rcases hx1 with rfl | rfl <;> rcases hx2 with h | h <;> omega

/-- Exact complex powerset-product expansion for Bragg diffraction sums:
`∑_{S ⊆ [1, m]} (-1)^|S| ∏_{i ∈ S} z_i = ∏_{i = 1}^m (1 - z_i)`. -/
theorem bragg_powerset_product_identity (z : ℕ → ℂ) (m : ℕ) :
    ∑ S ∈ (Finset.Icc 1 m).powerset, (-1 : ℂ) ^ S.card * ∏ i ∈ S, z i =
      ∏ i ∈ Finset.Icc 1 m, (1 - z i) := by
  have h : ∀ T : Finset ℕ,
      ∑ S ∈ T.powerset, (-1 : ℂ) ^ S.card * ∏ i ∈ S, z i = ∏ i ∈ T, (1 - z i) := by
    intro T
    have h1 := Finset.prod_add (f := fun _ => (1 : ℂ)) (g := fun i => -z i) T
    calc ∑ S ∈ T.powerset, (-1 : ℂ) ^ S.card * ∏ i ∈ S, z i
        = ∑ S ∈ T.powerset, (∏ _i ∈ T \ S, (1 : ℂ)) * ∏ i ∈ S, (-z i) := by
          refine Finset.sum_congr rfl fun S _ => ?_
          rw [Finset.prod_const_one, one_mul, Finset.prod_neg]
      _ = ∑ S ∈ T.powerset, (∏ i ∈ S, (-z i)) * (∏ _i ∈ T \ S, (1 : ℂ)) := by
          refine Finset.sum_congr rfl fun S _ => mul_comm _ _
      _ = ∏ i ∈ T, (1 + (-z i)) := by
          rw [Finset.prod_add]
          refine Finset.sum_bij (fun S _ => T \ S)
            (fun S hS => Finset.mem_powerset.mpr Finset.sdiff_subset) ?_ ?_ ?_
          · intro S₁ hS₁ S₂ hS₂ heq
            have h1 := Finset.mem_powerset.mp hS₁
            have h2 := Finset.mem_powerset.mp hS₂
            rw [← Finset.sdiff_sdiff_eq_self h1, ← Finset.sdiff_sdiff_eq_self h2, heq]
          · intro U hU
            have hU' := Finset.mem_powerset.mp hU
            exact ⟨T \ U, Finset.mem_powerset.mpr Finset.sdiff_subset,
              Finset.sdiff_sdiff_eq_self hU'⟩
          · intro S hS
            have hS' := Finset.mem_powerset.mp hS
            rw [Finset.sdiff_sdiff_eq_self hS', mul_comm]
      _ = ∏ i ∈ T, (1 - z i) := Finset.prod_congr rfl fun _ _ => by ring
  exact h (Finset.Icc 1 m)

/-- Exact even-`r` Bragg phase cancellation:
whenever `r` is even and `m ≥ 1`, `∏_{i = 1}^m (1 - (-1)^r) = 0`. -/
theorem bragg_even_r_phase_cancel {r m : ℕ} (hr : Even r) (hm : 1 ≤ m) :
    ∏ _i ∈ Finset.Icc 1 m, (1 - (-1 : ℂ) ^ r) = 0 := by
  rw [hr.neg_one_pow, sub_self, Finset.prod_const, Nat.card_Icc]
  have : m + 1 - 1 = m := by omega
  rw [this]
  exact zero_pow (by omega)

/-- Exact odd-`r` coherent Bragg Cantor-halo amplification:
whenever `r` is odd, `∏_{i = 1}^m (1 - (-1)^r) = 2^m`. -/
theorem bragg_odd_r_phase_amplify {r m : ℕ} (hr : Odd r) :
    ∏ _i ∈ Finset.Icc 1 m, (1 - (-1 : ℂ) ^ r) = (2 : ℂ) ^ m := by
  rw [hr.neg_one_pow, sub_neg_eq_add, one_add_one_eq_two, Finset.prod_const, Nat.card_Icc]
  have : m + 1 - 1 = m := by omega
  rw [this]

/-- Super-exponential stealth Bragg decay bound:
if `‖1 - z i‖ ≤ C * ρ ^ i` for all `1 ≤ i ≤ m` (`0 ≤ C, 0 ≤ ρ`), then
`‖∏_{i = 1}^m (1 - z i)‖ ≤ C ^ m * ρ ^ (m * (m + 1) / 2)`. -/
theorem bragg_superexp_decay_bound {z : ℕ → ℂ} {C ρ : ℝ} {m : ℕ}
    (_hC : 0 ≤ C) (_hρ : 0 ≤ ρ)
    (hbound : ∀ i ∈ Finset.Icc 1 m, ‖1 - z i‖ ≤ C * ρ ^ i) :
    ‖∏ i ∈ Finset.Icc 1 m, (1 - z i)‖ ≤ C ^ m * ρ ^ (m * (m + 1) / 2) := by
  have hnorm_prod : ∀ S : Finset ℕ, ‖∏ i ∈ S, (1 - z i)‖ = ∏ i ∈ S, ‖1 - z i‖ := by
    intro S
    induction S using Finset.induction_on with
    | empty => simp
    | insert a s ha ih => rw [Finset.prod_insert ha, Finset.prod_insert ha, norm_mul, ih]
  have h3 : ∀ n : ℕ, ∑ i ∈ Finset.Icc 1 n, i = n * (n + 1) / 2 := by
    intro n
    induction n with
    | zero => simp
    | succ k ih =>
      have hI : Finset.Icc 1 (k + 1) = insert (k + 1) (Finset.Icc 1 k) := by
        ext x; simp only [Finset.mem_Icc, Finset.mem_insert]; omega
      rw [hI, Finset.sum_insert (by simp only [Finset.mem_Icc]; omega), ih]
      have : (k + 1) * (k + 1 + 1) = k * (k + 1) + 2 * (k + 1) := by ring
      omega
  rw [hnorm_prod]
  have h1 : ∏ i ∈ Finset.Icc 1 m, ‖1 - z i‖ ≤ ∏ i ∈ Finset.Icc 1 m, (C * ρ ^ i) :=
    Finset.prod_le_prod (fun _ _ => norm_nonneg _) hbound
  have h2 : ∏ i ∈ Finset.Icc 1 m, (C * ρ ^ i) = C ^ m * ρ ^ (∑ i ∈ Finset.Icc 1 m, i) := by
    rw [Finset.prod_mul_distrib, Finset.prod_const, Nat.card_Icc,
      show m + 1 - 1 = m by omega, Finset.prod_pow_eq_pow_sum]
  rw [h2, h3 m] at h1
  exact h1

end TribonacciZeckendorfAndBragg

/-! ==========================================================================
    PART IV — ADE `E_6`–`E_8` Kac-Support Law & Infinite 4D `D_4` / 8D `E_8`
              Patterson Twins
    ========================================================================== -/

section ADEKacSupportAndOptimalCrystal

/-- The eight flagship simply-laced ADE root systems `A_2, A_3, D_4, D_5, D_6, E_6, E_7, E_8`. -/
inductive ADEType
  | A2 | A3 | D4 | D5 | D6 | E6 | E7 | E8
  deriving DecidableEq, Repr

/-- Rank `r` of each simply-laced ADE root system. -/
def ADEType.rank : ADEType → ℕ
  | .A2 => 2 | .A3 => 3 | .D4 => 4 | .D5 => 5
  | .D6 => 6 | .E6 => 6 | .E7 => 7 | .E8 => 8

/-- Exact Cartan matrix determinant `det(C)` of each ADE root system. -/
def ADEType.cartanDet : ADEType → ℕ
  | .A2 => 3 | .A3 => 4 | .D4 => 4 | .D5 => 4
  | .D6 => 4 | .E6 => 3 | .E7 => 2 | .E8 => 1

/-- Exact number of positive roots `|Φ^+(Λ)|`. -/
def ADEType.posRootCount : ADEType → ℕ
  | .A2 => 3  | .A3 => 6  | .D4 => 12 | .D5 => 20
  | .D6 => 30 | .E6 => 36 | .E7 => 63 | .E8 => 120

/-- Exact kissing number `2 |Φ^+(Λ)|`. -/
def ADEType.kissingNum : ADEType → ℕ
  | .A2 => 6  | .A3 => 12 | .D4 => 24  | .D5 => 40
  | .D6 => 60 | .E6 => 72 | .E7 => 126 | .E8 => 240

/-- Exact Coxeter number `h(Λ)`. -/
def ADEType.coxeterNum : ADEType → ℕ
  | .A2 => 3  | .A3 => 4  | .D4 => 6  | .D5 => 8
  | .D6 => 10 | .E6 => 12 | .E7 => 18 | .E8 => 30

/-- Exact Bourbaki highest-root Kac marks `θ_Λ = ∑ m_i α_i`. -/
def ADEType.kacMarks : ADEType → List ℕ
  | .A2 => [1, 1]
  | .A3 => [1, 1, 1]
  | .D4 => [1, 2, 1, 1]
  | .D5 => [1, 2, 2, 1, 1]
  | .D6 => [1, 2, 2, 2, 1, 1]
  | .E6 => [1, 2, 2, 3, 2, 1]
  | .E7 => [2, 2, 3, 4, 3, 2, 1]
  | .E8 => [2, 3, 4, 6, 5, 4, 3, 2]

/-- Maximum Kac mark `m_max(Λ) = max_i m_i(θ_Λ)`. -/
def ADEType.maxKacMark (t : ADEType) : ℕ :=
  t.kacMarks.foldl max 0

/-- Number of Dynkin nodes with Kac mark `≥ 2`: `N_{≥ 2}(Λ) = #{i : m_i ≥ 2}`. -/
def ADEType.numKacGe2 (t : ADEType) : ℕ :=
  (t.kacMarks.filter fun m => 2 ≤ m).length

/-- Exact Dynkin Kac-Support Discrepancy Ceiling on `2Λ^+`:
`min(r, 1 + #{i : m_i(θ_Λ) ≥ 2})`. -/
def ADEType.kacSupportCeiling (t : ADEType) : ℕ :=
  min t.rank (1 + t.numKacGe2)

/-- Optimal `2P`-periodic equal-slope crystal block width `W(Λ) = m_max(Λ) + 1`. -/
def ADEType.optWidth (t : ADEType) : ℕ :=
  t.maxKacMark + 1

/-- Optimal `2P`-periodic equal-slope crystal half-period `P(Λ) = W(Λ) * |Φ^+(Λ)|`. -/
def ADEType.optPeriod (t : ADEType) : ℕ :=
  t.optWidth * t.posRootCount

/-- Exact ADE kissing relation `kissingNum = 2 * posRootCount` across all 8 systems. -/
theorem ade_kissing_eq_two_posRoots (t : ADEType) :
    t.kissingNum = 2 * t.posRootCount := by
  cases t <;> rfl

/-- Exact Lie-theoretic Coxeter identity `2 |Φ^+| = r * h` across all 8 ADE systems. -/
theorem ade_kissing_eq_rank_mul_coxeter (t : ADEType) :
    t.kissingNum = t.rank * t.coxeterNum := by
  cases t <;> rfl

/-- Exact Kac-mark vector length equals rank `r` across all 8 ADE systems. -/
theorem ade_kacMarks_length (t : ADEType) : t.kacMarks.length = t.rank := by
  cases t <;> rfl

/-- Exact Coxeter–Kac highest-root identity `h(Λ) = 1 + ∑ m_i(θ_Λ)` across all 8 ADE systems. -/
theorem ade_coxeter_eq_one_add_sum_kac (t : ADEType) :
    t.coxeterNum = 1 + t.kacMarks.sum := by
  cases t <;> rfl

/-- Exact ADE positive root counts `(3, 6, 12, 20, 30, 36, 63, 120)` and kissing numbers
`(6, 12, 24, 40, 60, 72, 126, 240)`. -/
theorem ade_root_and_kissing_atlas :
    [ADEType.A2, .A3, .D4, .D5, .D6, .E6, .E7, .E8].map ADEType.posRootCount =
      [3, 6, 12, 20, 30, 36, 63, 120] ∧
    [ADEType.A2, .A3, .D4, .D5, .D6, .E6, .E7, .E8].map ADEType.kissingNum =
      [6, 12, 24, 40, 60, 72, 126, 240] := by
  decide

/-- **Exact Dynkin Kac-Support Law Spectrum:**
`min(r, 1 + #{i : m_i ≥ 2}) = (1, 1, 2, 3, 4, 5, 7, 8)` across
`(A_2, A_3, D_4, D_5, D_6, E_6, E_7, E_8)`. -/
theorem ade_kacSupport_spectrum :
    [ADEType.A2, .A3, .D4, .D5, .D6, .E6, .E7, .E8].map ADEType.kacSupportCeiling =
      [1, 1, 2, 3, 4, 5, 7, 8] := by
  decide

/-- Exact optimal `2P`-periodic crystal widths `W = m_max + 1` and periods `P = W |Φ^+|`:
for `E_6, E_7, E_8`, `(W, P) = (4, 144), (5, 315), (7, 840)`. -/
theorem ade_opt_crystal_atlas :
    [ADEType.A2, .A3, .D4, .D5, .D6, .E6, .E7, .E8].map ADEType.optWidth =
      [2, 2, 3, 3, 3, 4, 5, 7] ∧
    [ADEType.A2, .A3, .D4, .D5, .D6, .E6, .E7, .E8].map ADEType.optPeriod =
      [6, 12, 36, 60, 90, 144, 315, 840] ∧
    ADEType.E8.optWidth = 7 ∧ ADEType.E8.optPeriod = 840 := by
  decide

/-- **Universal Even-Quadratic-Form Parity-Support Lemma:**
For ANY rank `r` and ANY symmetric integer matrix `C` with even diagonal (`2 ∣ C i i`),
every vector `a : Fin r → ℤ` of norm-squared `aᵀ C a = 2` has at least one ODD coordinate. -/
theorem even_quad_form_root_has_odd_coord {r : ℕ} (C : Fin r → Fin r → ℤ)
    (hsym : ∀ i j, C i j = C j i) (hdiag : ∀ i, 2 ∣ C i i)
    (a : Fin r → ℤ) (hnorm : ∑ i : Fin r, ∑ j : Fin r, a i * C i j * a j = 2) :
    ∃ i : Fin r, ¬ (2 ∣ a i) := by
  by_contra hall
  push Not at hall
  choose b hb using hall
  have hquad_even : 2 ∣ ∑ i : Fin r, ∑ j : Fin r, b i * C i j * b j := by
    have hsplit : ∑ i : Fin r, ∑ j : Fin r, b i * C i j * b j =
        (∑ i : Fin r, b i * C i i * b i) +
        ∑ p ∈ (Finset.univ : Finset (Fin r × Fin r)).filter (fun p => p.1 ≠ p.2),
          b p.1 * C p.1 p.2 * b p.2 := by
      rw [← Finset.sum_product', Finset.univ_product_univ]
      have hpart := (Finset.sum_filter_add_sum_filter_not
        (Finset.univ : Finset (Fin r × Fin r)) (fun p => p.1 = p.2)
        (fun p => b p.1 * C p.1 p.2 * b p.2)).symm
      rw [hpart]
      congr 1
      refine Finset.sum_bij (fun p _ => p.1) (fun _ _ => Finset.mem_univ _) ?_ ?_ ?_
      · intro p₁ hp₁ p₂ hp₂ heq
        have h1 : p₁.1 = p₁.2 := (Finset.mem_filter.mp hp₁).2
        have h2 : p₂.1 = p₂.2 := (Finset.mem_filter.mp hp₂).2
        exact Prod.ext heq (by rw [← h1, ← h2, heq])
      · intro i _
        exact ⟨(i, i), Finset.mem_filter.mpr ⟨Finset.mem_univ _, rfl⟩, rfl⟩
      · intro p hp
        have h1 : p.1 = p.2 := (Finset.mem_filter.mp hp).2
        rw [h1]
    rw [hsplit]
    refine dvd_add ?_ ?_
    · refine Finset.dvd_sum fun i _ => ?_
      rcases hdiag i with ⟨k, hk⟩
      exact ⟨b i * k * b i, by rw [hk]; ring⟩
    · -- Off-diagonal pairs `(i, j)` with `i < j` and `j < i` contribute identical terms!
      set off := (Finset.univ : Finset (Fin r × Fin r)).filter (fun p => p.1 ≠ p.2)
      set ltSet := off.filter (fun p => p.1 < p.2)
      set gtSet := off.filter (fun p => p.2 < p.1)
      have hdisj : Disjoint ltSet gtSet := by
        rw [Finset.disjoint_left]; intro p h1 h2
        have a1 := (Finset.mem_filter.mp h1).2
        have a2 := (Finset.mem_filter.mp h2).2
        exact lt_asymm a1 a2
      have hunion : ltSet ∪ gtSet = off := by
        ext p; simp only [ltSet, gtSet, off, Finset.mem_union, Finset.mem_filter, Finset.mem_univ,
          true_and]
        constructor
        · rintro (⟨h, _⟩ | ⟨h, _⟩) <;> exact h
        · intro hne
          rcases lt_or_gt_of_ne hne with h | h
          · exact Or.inl ⟨hne, h⟩
          · exact Or.inr ⟨hne, h⟩
      have heq_sums : ∑ p ∈ ltSet, b p.1 * C p.1 p.2 * b p.2 =
          ∑ p ∈ gtSet, b p.1 * C p.1 p.2 * b p.2 := by
        refine Finset.sum_bij (fun p _ => (p.2, p.1)) ?_ ?_ ?_ ?_
        · intro p hp
          simp only [ltSet, gtSet, off, Finset.mem_filter, Finset.mem_univ, true_and] at hp ⊢
          exact ⟨hp.1.symm, hp.2⟩
        · intro p₁ _ p₂ _ heq
          exact Prod.ext (congrArg Prod.snd heq) (congrArg Prod.fst heq)
        · intro q hq
          simp only [gtSet, off, Finset.mem_filter, Finset.mem_univ, true_and] at hq
          exact ⟨(q.2, q.1), by simp [ltSet, off, hq.1.symm, hq.2], rfl⟩
        · intro p _
          rw [hsym p.1 p.2]; ring
      rw [← hunion, Finset.sum_union hdisj, ← heq_sums, ← two_mul]
      exact dvd_mul_right 2 _
  have h4 : ∑ i : Fin r, ∑ j : Fin r, a i * C i j * a j =
      4 * ∑ i : Fin r, ∑ j : Fin r, b i * C i j * b j := by
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [Finset.mul_sum]
    refine Finset.sum_congr rfl fun j _ => ?_
    rw [hb i, hb j]; ring
  rcases hquad_even with ⟨t, ht⟩
  rw [h4, ht] at hnorm
  omega

/-- Residue vector modulo `2 P` of the `(ν, p, δ)`-class in the optimal equal-slope
`2P`-periodic ADE crystal (`P = W * R`). -/
def optResidue {r R : ℕ} (W : ℕ) (a : Fin R → Fin r → ℕ)
    (ν : Fin R) (p δ : Bool) (j : Fin r) : ℕ :=
  ((if p then W * R else 0) + W * ν.val + if δ then a ν j else 0) % (2 * (W * R))

/-- **Universal Optimal `2P`-Periodic Crystal `4R`-Class Separation Theorem:**
For ANY rank `r ≥ 1`, ANY number of positive roots `R ≥ 1`, `W ≥ 2`, and ANY root family
`a : Fin R → Fin r → ℕ` with `∀ ν j, a ν j < W` and `∀ ν, ∃ j, 0 < a ν j`, all `4 R`
residue vectors `optResidue W a ν p δ` in `(ℤ / 2P ℤ)^r` are 100% pairwise distinct! -/
theorem opt_4R_residue_separation {r R W : ℕ} (hr : 1 ≤ r) (hW : 2 ≤ W)
    (a : Fin R → Fin r → ℕ)
    (hbound : ∀ ν j, a ν j < W) (hpos : ∀ ν, ∃ j, 0 < a ν j)
    {ν₁ ν₂ : Fin R} {p₁ p₂ δ₁ δ₂ : Bool}
    (heq : ∀ j : Fin r, optResidue W a ν₁ p₁ δ₁ j = optResidue W a ν₂ p₂ δ₂ j) :
    ν₁ = ν₂ ∧ p₁ = p₂ ∧ δ₁ = δ₂ := by
  set P := W * R
  have hlt2P : ∀ (ν : Fin R) (p δ : Bool) (j : Fin r),
      (if p then P else 0) + W * ν.val + (if δ then a ν j else 0) < 2 * P := by
    intro ν p δ j
    have h1 : W * ν.val + W ≤ P := by
      have : ν.val + 1 ≤ R := ν.isLt
      calc W * ν.val + W = W * (ν.val + 1) := by ring
        _ ≤ W * R := Nat.mul_le_mul_left W this
    have ha : (if δ then a ν j else 0) < W := by cases δ <;> simp [hbound, show 0 < W by omega]
    cases p
    · simp only [Bool.false_eq_true, ↓reduceIte, zero_add]; omega
    · simp only [↓reduceIte]; omega
  have hraw : ∀ j : Fin r,
      (if p₁ then P else 0) + W * ν₁.val + (if δ₁ then a ν₁ j else 0) =
      (if p₂ then P else 0) + W * ν₂.val + (if δ₂ then a ν₂ j else 0) := by
    intro j
    have h := heq j
    unfold optResidue at h
    rwa [Nat.mod_eq_of_lt (hlt2P ν₁ p₁ δ₁ j), Nat.mod_eq_of_lt (hlt2P ν₂ p₂ δ₂ j)] at h
  have j0 : Fin r := ⟨0, by omega⟩
  have h0 := hraw j0
  have hblock : ∀ (ν : Fin R) (δ : Bool) (j : Fin r),
      W * ν.val + (if δ then a ν j else 0) < P := by
    intro ν δ j
    have h1 : W * ν.val + W ≤ P := by
      calc W * ν.val + W = W * (ν.val + 1) := by ring
        _ ≤ W * R := Nat.mul_le_mul_left W ν.isLt
    have ha : (if δ then a ν j else 0) < W := by cases δ <;> simp [hbound, show 0 < W by omega]
    omega
  have hp : p₁ = p₂ := by
    have b1 := hblock ν₁ δ₁ j0
    have b2 := hblock ν₂ δ₂ j0
    cases p₁ <;> cases p₂ <;> simp at h0 <;> try rfl
    all_goals omega
  subst hp
  have hν : ν₁ = ν₂ := by
    have ha1 : (if δ₁ then a ν₁ j0 else 0) < W := by
      cases δ₁ <;> simp [hbound, show 0 < W by omega]
    have ha2 : (if δ₂ then a ν₂ j0 else 0) < W := by
      cases δ₂ <;> simp [hbound, show 0 < W by omega]
    have hsum_eq : W * ν₁.val + (if δ₁ then a ν₁ j0 else 0) =
        W * ν₂.val + (if δ₂ then a ν₂ j0 else 0) := by omega
    have hdiv1 : (W * ν₁.val + (if δ₁ then a ν₁ j0 else 0)) / W = ν₁.val := by
      rw [Nat.mul_add_div (by omega : 0 < W), Nat.div_eq_of_lt ha1, add_zero]
    have hdiv2 : (W * ν₂.val + (if δ₂ then a ν₂ j0 else 0)) / W = ν₂.val := by
      rw [Nat.mul_add_div (by omega : 0 < W), Nat.div_eq_of_lt ha2, add_zero]
    exact Fin.ext (by rw [← hdiv1, ← hdiv2, hsum_eq])
  subst hν
  refine ⟨rfl, rfl, ?_⟩
  obtain ⟨j₁, hj₁⟩ := hpos ν₁
  have h1 := hraw j₁
  cases δ₁ <;> cases δ₂ <;> simp at h1 <;> first | rfl | omega

/-- Firing predicate for sector `ν` at Cantor index `e` in hyperbox `B(M)`:
`u = (P e + W ν) 1 ∈ B(M)` and `u + a(ν) ∉ B(M)`. -/
def optFires {r R : ℕ} (W : ℕ) (a : Fin R → Fin r → ℕ)
    (M : Fin r → ℕ) (ν : Fin R) (e : ℕ) : Prop :=
  (∀ j : Fin r, W * R * e + W * ν.val < M j) ∧
    (∃ j : Fin r, M j ≤ W * R * e + W * ν.val + a ν j)

/-- **Universal Unique-Firing Theorem for Optimal `2P`-Periodic ADE Crystals:**
For ANY rank `r ≥ 1`, ANY root system `a : Fin R → Fin r → ℕ` with `∀ ν j, a ν j < W`,
and ANY hyperbox `M : Fin r → ℕ`, at most ONE pair `(ν, e)` can fire at `M`! -/
theorem opt_unique_firing_pair {r R W : ℕ} (hW : 2 ≤ W)
    (a : Fin R → Fin r → ℕ) (hbound : ∀ ν j, a ν j < W)
    (M : Fin r → ℕ) {ν₁ ν₂ : Fin R} {e₁ e₂ : ℕ}
    (hf₁ : optFires W a M ν₁ e₁) (hf₂ : optFires W a M ν₂ e₂) :
    e₁ = e₂ ∧ ν₁ = ν₂ := by
  set P := W * R
  have hP_pos : 0 < P := by
    have hR : 0 < R := Nat.pos_of_ne_zero (Fin.pos_iff_nonempty.mpr ⟨ν₁⟩ |>.ne')
    exact Nat.mul_pos (by omega) hR
  -- Let `j₁` and `j₂` witness the upper bounds; compare against `M j₁` and `M j₂`!
  rcases hf₁ with ⟨hlo₁, ⟨j₁, hhi₁⟩⟩
  rcases hf₂ with ⟨hlo₂, ⟨j₂, hhi₂⟩⟩
  have h12 : P * e₁ + W * ν₁.val < P * e₂ + W * ν₂.val + W := by
    have h1 := hlo₁ j₂
    have h2 := hbound ν₂ j₂
    dsimp only [P] at *
    omega
  have h21 : P * e₂ + W * ν₂.val < P * e₁ + W * ν₁.val + W := by
    have h1 := hlo₂ j₁
    have h2 := hbound ν₁ j₁
    dsimp only [P] at *
    omega
  -- Both `P * e₁ + W * ν₁` and `P * e₂ + W * ν₂` are multiples of `W` strictly within `W`
  -- of each other, so they MUST be EQUAL!
  have hW_eq : P * e₁ + W * ν₁.val = P * e₂ + W * ν₂.val := by
    have h1 : W * (R * e₁ + ν₁.val) < W * (R * e₂ + ν₂.val + 1) := by
      calc W * (R * e₁ + ν₁.val) = P * e₁ + W * ν₁.val := by dsimp [P]; ring
        _ < P * e₂ + W * ν₂.val + W := h12
        _ = W * (R * e₂ + ν₂.val + 1) := by dsimp [P]; ring
    have h2 : W * (R * e₂ + ν₂.val) < W * (R * e₁ + ν₁.val + 1) := by
      calc W * (R * e₂ + ν₂.val) = P * e₂ + W * ν₂.val := by dsimp [P]; ring
        _ < P * e₁ + W * ν₁.val + W := h21
        _ = W * (R * e₁ + ν₁.val + 1) := by dsimp [P]; ring
    have c1 : R * e₁ + ν₁.val < R * e₂ + ν₂.val + 1 := Nat.lt_of_mul_lt_mul_left h1
    have c2 : R * e₂ + ν₂.val < R * e₁ + ν₁.val + 1 := Nat.lt_of_mul_lt_mul_left h2
    have ceq : R * e₁ + ν₁.val = R * e₂ + ν₂.val := by omega
    calc P * e₁ + W * ν₁.val = W * (R * e₁ + ν₁.val) := by dsimp [P]; ring
      _ = W * (R * e₂ + ν₂.val) := by rw [ceq]
      _ = P * e₂ + W * ν₂.val := by dsimp [P]; ring
  have hR_eq : R * e₁ + ν₁.val = R * e₂ + ν₂.val := by
    have : W * (R * e₁ + ν₁.val) = W * (R * e₂ + ν₂.val) := by
      calc W * (R * e₁ + ν₁.val) = P * e₁ + W * ν₁.val := by dsimp [P]; ring
        _ = P * e₂ + W * ν₂.val := hW_eq
        _ = W * (R * e₂ + ν₂.val) := by dsimp [P]; ring
    exact Nat.eq_of_mul_eq_mul_left (by omega : 0 < W) this
  have hR_pos : 0 < R := Fin.pos_iff_nonempty.mpr ⟨ν₁⟩
  have he : e₁ = e₂ := by
    have d1 : (R * e₁ + ν₁.val) / R = e₁ := by
      rw [Nat.mul_add_div hR_pos, Nat.div_eq_of_lt ν₁.isLt, add_zero]
    have d2 : (R * e₂ + ν₂.val) / R = e₂ := by
      rw [Nat.mul_add_div hR_pos, Nat.div_eq_of_lt ν₂.isLt, add_zero]
    rw [← d1, ← d2, hR_eq]
  subst he
  exact ⟨rfl, Fin.ext (by omega)⟩

/-- **Universal Optimal Discrepancy Bound (`|ΔN(M)| ≤ 1` Everywhere — Including All 240
Roots of `E_8`!):**
For ANY finite Cantor index set `E`, ANY unit signs `|sgn e| ≤ 1`, and ANY hyperbox `M`,
the total discrepancy sum over ALL sectors and indices satisfies `|ΔN(M)| ≤ 1`! -/
theorem opt_discrepancy_abs_le_one {r R W : ℕ} (hW : 2 ≤ W)
    (a : Fin R → Fin r → ℕ) (hbound : ∀ ν j, a ν j < W)
    (M : Fin r → ℕ) (E : Finset ℕ) (sgn : ℕ → ℤ) (hsgn : ∀ e, |sgn e| ≤ 1)
    [DecidablePred fun p : Fin R × ℕ => optFires W a M p.1 p.2] :
    |∑ p ∈ (Finset.univ : Finset (Fin R)) ×ˢ E,
      if optFires W a M p.1 p.2 then sgn p.2 else 0| ≤ 1 := by
  set S := ((Finset.univ : Finset (Fin R)) ×ˢ E).filter fun p => optFires W a M p.1 p.2
  have hsum_eq :
      (∑ p ∈ (Finset.univ : Finset (Fin R)) ×ˢ E,
        if optFires W a M p.1 p.2 then sgn p.2 else 0) =
      ∑ p ∈ S, sgn p.2 := (Finset.sum_filter _ _).symm
  rw [hsum_eq]
  have hcard : S.card ≤ 1 := by
    refine Finset.card_le_one.mpr ?_
    intro p₁ hp₁ p₂ hp₂
    have hf₁ := (Finset.mem_filter.mp hp₁).2
    have hf₂ := (Finset.mem_filter.mp hp₂).2
    have ⟨he, hν⟩ := opt_unique_firing_pair hW a hbound M hf₁ hf₂
    exact Prod.ext hν he
  rcases Nat.le_one_iff_eq_zero_or_eq_one.mp hcard with h0 | h1
  · rw [Finset.card_eq_zero.mp h0, Finset.sum_empty, abs_zero]
    norm_num
  · rcases Finset.card_eq_one.mp h1 with ⟨p, hp⟩
    rw [hp, Finset.sum_singleton]
    exact hsgn p.2

end ADEKacSupportAndOptimalCrystal

/-! ### Section 4B — Universal `O(d)` 3-Tensor Gram Identity, Minkowski Twins, &
        Infinite 4D Hurwitz `D_4` (`9`-Point) / 8D Spinor `E_8` (`21`-Point) Twins -/

section PattersonTwinsD4AndE8

/-- Standard Euclidean inner product on `Fin d → ℚ`. -/
def dotQ {d : ℕ} (u v : Fin d → ℚ) : ℚ :=
  ∑ i : Fin d, u i * v i

/-- Centroid of an indexed point family `S : ι → Fin d → ℚ`. -/
def centroidF {ι : Type*} [Fintype ι] {d : ℕ} (S : ι → Fin d → ℚ) (k : Fin d) : ℚ :=
  (∑ x : ι, S x k) / (Fintype.card ι : ℚ)

/-- Centered point vectors `S̃(x) = S(x) - centroid(S)`. -/
def centeredF {ι : Type*} [Fintype ι] {d : ℕ} (S : ι → Fin d → ℚ) (x : ι) (k : Fin d) : ℚ :=
  S x k - centroidF S k

/-- Exact 3rd-moment tensor entry `M_3(S)_{i j k} = (1 / |S|) ∑_x S̃(x)_i S̃(x)_j S̃(x)_k`. -/
def tensorM3Entry {ι : Type*} [Fintype ι] {d : ℕ} (S : ι → Fin d → ℚ)
    (i j k : Fin d) : ℚ :=
  (∑ x : ι, centeredF S x i * centeredF S x j * centeredF S x k) / (Fintype.card ι : ℚ)

/-- Squared Frobenius norm `‖M_3(S)‖_F² = ∑_{i, j, k} M_3(S)_{i j k}²`. -/
def tensorM3NormSq {ι : Type*} [Fintype ι] {d : ℕ} (S : ι → Fin d → ℚ) : ℚ :=
  ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d, (tensorM3Entry S i j k) ^ 2

/-- Universal `O(d)`-invariant Gram formula `(1 / |S|²) ∑_{x, y} (S̃(x) · S̃(y))³`. -/
def gramM3NormSq {ι : Type*} [Fintype ι] {d : ℕ} (S : ι → Fin d → ℚ) : ℚ :=
  (∑ x : ι, ∑ y : ι, (dotQ (centeredF S x) (centeredF S y)) ^ 3) /
    ((Fintype.card ι : ℚ) ^ 2)

/-- Centered vectors have identically zero sum in every coordinate. -/
theorem sum_centeredF_eq_zero {ι : Type*} [Fintype ι] {d : ℕ}
    (hι : 0 < Fintype.card ι) (S : ι → Fin d → ℚ) (k : Fin d) :
    ∑ x : ι, centeredF S x k = 0 := by
  unfold centeredF centroidF
  rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
  have hne : (Fintype.card ι : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
  field_simp [hne]
  ring

/-- **Universal 3-Tensor Gram Identity:**
For ALL dimensions `d`, ALL finite index sets `ι`, and ALL point families `S : ι → Fin d → ℚ`,
`‖M_3(S)‖_F² = (1 / |S|²) ∑_{x, y} (S̃(x) · S̃(y))³`. -/
theorem tensorM3NormSq_eq_gramM3NormSq {ι : Type*} [Fintype ι] {d : ℕ}
    (S : ι → Fin d → ℚ) :
    tensorM3NormSq S = gramM3NormSq S := by
  unfold tensorM3NormSq gramM3NormSq tensorM3Entry dotQ
  have hcube : ∀ x y : ι,
      (∑ i : Fin d, centeredF S x i * centeredF S y i) ^ 3 =
        ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d,
          (centeredF S x i * centeredF S x j * centeredF S x k) *
          (centeredF S y i * centeredF S y j * centeredF S y k) := by
    intro x y
    rw [pow_three]
    simp only [Finset.sum_mul, Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ =>
      Finset.sum_congr rfl fun k _ => by ring
  have hsq : ∀ i j k : Fin d,
      ((∑ x : ι, centeredF S x i * centeredF S x j * centeredF S x k) /
        (Fintype.card ι : ℚ)) ^ 2 =
      (∑ x : ι, ∑ y : ι,
        (centeredF S x i * centeredF S x j * centeredF S x k) *
        (centeredF S y i * centeredF S y j * centeredF S y k)) / ((Fintype.card ι : ℚ) ^ 2) := by
    intro i j k
    rw [div_pow, sq, Finset.sum_mul]
    congr 1
    refine Finset.sum_congr rfl fun x _ => Finset.mul_sum _ _ _
  simp_rw [hsq, ← Finset.sum_div]
  congr 1
  simp_rw [hcube]
  calc ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d, ∑ x : ι, ∑ y : ι,
        (centeredF S x i * centeredF S x j * centeredF S x k) *
        (centeredF S y i * centeredF S y j * centeredF S y k)
      = ∑ x : ι, ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d, ∑ y : ι,
          (centeredF S x i * centeredF S x j * centeredF S x k) *
          (centeredF S y i * centeredF S y j * centeredF S y k) := by
        conv_lhs => arg 2; ext i; arg 2; ext j; rw [Finset.sum_comm]
        conv_lhs => arg 2; ext i; rw [Finset.sum_comm]
        rw [Finset.sum_comm]
    _ = ∑ x : ι, ∑ y : ι, ∑ i : Fin d, ∑ j : Fin d, ∑ k : Fin d,
          (centeredF S x i * centeredF S x j * centeredF S x k) *
          (centeredF S y i * centeredF S y j * centeredF S y k) := by
        refine Finset.sum_congr rfl fun x _ => ?_
        conv_lhs => arg 2; ext i; arg 2; ext j; rw [Finset.sum_comm]
        conv_lhs => arg 2; ext i; rw [Finset.sum_comm]
        rw [Finset.sum_comm]

/-- **Full `Isom(ℚ^d)` Invariance of `gramM3NormSq` (`O(d)` rotations, improper reflections,
translations, AND reindexing bijections):** -/
theorem gramM3NormSq_isometry_invariant {ι₁ ι₂ : Type*} [Fintype ι₁] [Fintype ι₂]
    [Nonempty ι₁] {d : ℕ} (S : ι₁ → Fin d → ℚ) (e : ι₂ ≃ ι₁)
    (Q : (Fin d → ℚ) →ₗ[ℚ] (Fin d → ℚ))
    (hQ : ∀ u v, dotQ (Q u) (Q v) = dotQ u v) (t : Fin d → ℚ) :
    gramM3NormSq (fun x => Q (S (e x)) + t) = gramM3NormSq S := by
  have hcard : Fintype.card ι₂ = Fintype.card ι₁ := Fintype.card_congr e
  have hcent : ∀ x : ι₂, centeredF (fun y => Q (S (e y)) + t) x = Q (centeredF S (e x)) := by
    intro x
    ext k
    have hsum_t : ∑ y : ι₂, (Q (S (e y)) + t) k =
        Q (fun j => ∑ y : ι₁, S y j) k + (Fintype.card ι₁ : ℚ) * t k := by
      have h1 : ∑ y : ι₂, (Q (S (e y)) + t) k =
          (∑ y : ι₂, Q (S (e y)) k) + ∑ _y : ι₂, t k := Finset.sum_add_distrib
      rw [h1, Finset.sum_const, Finset.card_univ, nsmul_eq_mul, hcard]
      congr 1
      have h2 : ∑ y : ι₂, Q (S (e y)) k = ∑ y : ι₁, Q (S y) k :=
        e.sum_comp (fun y => Q (S y) k)
      rw [h2]
      have hlin : Q (∑ y : ι₁, S y) = ∑ y : ι₁, Q (S y) := map_sum Q S Finset.univ
      have hfun : (∑ y : ι₁, S y) = (fun j => ∑ y : ι₁, S y j) := by
        ext j; simp
      rw [← hfun, hlin]
      simp
    have hQcent : Q (centeredF S (e x)) k =
        Q (S (e x)) k - Q (fun j => ∑ y : ι₁, S y j) k / (Fintype.card ι₁ : ℚ) := by
      have hcf : centeredF S (e x) =
          S (e x) - ((Fintype.card ι₁ : ℚ)⁻¹ • (fun j => ∑ y : ι₁, S y j)) := by
        ext j; simp [centeredF, centroidF, div_eq_inv_mul]
      rw [hcf, map_sub, map_smul]
      simp [div_eq_inv_mul]
    rw [hQcent]
    unfold centeredF centroidF
    rw [hcard, hsum_t]
    have hne : (Fintype.card ι₁ : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr Fintype.card_ne_zero
    simp only [Pi.add_apply]
    field_simp [hne]
    ring
  unfold gramM3NormSq
  rw [hcard]
  congr 1
  calc ∑ x : ι₂, ∑ y : ι₂,
        (dotQ (centeredF (fun z => Q (S (e z)) + t) x)
          (centeredF (fun z => Q (S (e z)) + t) y)) ^ 3
      = ∑ x : ι₂, ∑ y : ι₂, (dotQ (centeredF S (e x)) (centeredF S (e y))) ^ 3 := by
        refine Finset.sum_congr rfl fun x _ => Finset.sum_congr rfl fun y _ => ?_
        rw [hcent x, hcent y, hQ]
    _ = ∑ x : ι₁, ∑ y : ι₁, (dotQ (centeredF S x) (centeredF S y)) ^ 3 := by
        rw [e.sum_comp (fun x => ∑ y : ι₂, (dotQ (centeredF S x) (centeredF S (e y))) ^ 3)]
        refine Finset.sum_congr rfl fun x _ =>
          e.sum_comp (fun y => (dotQ (centeredF S x) (centeredF S y)) ^ 3)

/-- **Universal Minkowski Twin Difference-Multiset Equality Theorem:**
For ANY dimension `d`, ANY finite sets `A : ιA → Fin d → ℚ`, `B : ιB → Fin d → ℚ`, and
ANY reflection center `c : Fin d → ℚ`, the twin sums `S₁(a, b) = A a + B b` and
`S₂(a, b) = A a + (c - B b)` have **IDENTICAL** vector-difference multisets! -/
theorem minkowski_twin_diff_multiset_eq {ιA ιB : Type*} [Fintype ιA] [Fintype ιB] {d : ℕ}
    (A : ιA → Fin d → ℚ) (B : ιB → Fin d → ℚ) (c : Fin d → ℚ) :
    ((Finset.univ : Finset ((ιA × ιB) × (ιA × ιB))).val.map fun p =>
      (A p.1.1 + B p.1.2) - (A p.2.1 + B p.2.2)) =
    ((Finset.univ : Finset ((ιA × ιB) × (ιA × ιB))).val.map fun p =>
      (A p.1.1 + (c - B p.1.2)) - (A p.2.1 + (c - B p.2.2))) := by
  let σ : ((ιA × ιB) × (ιA × ιB)) ≃ ((ιA × ιB) × (ιA × ιB)) :=
    { toFun := fun p => ((p.1.1, p.2.2), (p.2.1, p.1.2))
      invFun := fun p => ((p.1.1, p.2.2), (p.2.1, p.1.2))
      left_inv := fun ⟨⟨_, _⟩, ⟨_, _⟩⟩ => rfl
      right_inv := fun ⟨⟨_, _⟩, ⟨_, _⟩⟩ => rfl }
  have hmap : (Finset.univ : Finset ((ιA × ιB) × (ιA × ιB))).val.map σ =
      (Finset.univ : Finset ((ιA × ιB) × (ιA × ιB))).val := by
    have hfin : (Finset.univ : Finset ((ιA × ιB) × (ιA × ιB))).map σ.toEmbedding = Finset.univ := by
      ext p; simp
    have hval := congrArg Finset.val hfin
    simpa only [Finset.map_val, Equiv.coe_toEmbedding] using hval
  conv_rhs => rw [← hmap, Multiset.map_map]
  refine Multiset.map_congr rfl fun p _ => ?_
  ext k
  simp [σ]
  ring

/-- **Universal 3-Point Minkowski Polarization Theorem:**
For ANY `k ≥ 1`, `d`, `A : Fin k → Fin d → ℚ`, and vectors `v e : Fin d → ℚ`, setting
`B = ![0, v, 2 • v + e]` and `B* = ![0, v + e, 2 • v + e]`, the exact 3rd-moment
Frobenius gap between `S₁ = A + B` and `S₂ = A + B*` is
`(4 / (3 * k)) * ∑ i, ((ã_i · v)² (ã_i · e) + (ã_i · v)(ã_i · e)² + (2 / 9)(ã_i · e)³)`. -/
theorem minkowski_three_point_M3_gap {k d : ℕ} (hk : 1 ≤ k)
    (A : Fin k → Fin d → ℚ) (v e : Fin d → ℚ) :
    let B : Fin 3 → Fin d → ℚ := ![0, v, (2 : ℚ) • v + e]
    let B' : Fin 3 → Fin d → ℚ := ![0, v + e, (2 : ℚ) • v + e]
    gramM3NormSq (fun p : Fin k × Fin 3 => A p.1 + B p.2) -
      gramM3NormSq (fun p : Fin k × Fin 3 => A p.1 + B' p.2) =
    (4 / (3 * (k : ℚ))) * ∑ i : Fin k,
      ((dotQ (centeredF A i) v) ^ 2 * (dotQ (centeredF A i) e) +
       (dotQ (centeredF A i) v) * (dotQ (centeredF A i) e) ^ 2 +
       (2 / 9 : ℚ) * (dotQ (centeredF A i) e) ^ 3) := by
  intro B B'
  rw [← tensorM3NormSq_eq_gramM3NormSq, ← tensorM3NormSq_eq_gramM3NormSq]
  -- Independent sum additivity of `tensorM3Entry`: `M_3(A + X) = M_3(A) + M_3(X)`!
  have hM3_add : ∀ (X : Fin 3 → Fin d → ℚ) (a b c : Fin d),
      tensorM3Entry (fun p : Fin k × Fin 3 => A p.1 + X p.2) a b c =
        tensorM3Entry A a b c + tensorM3Entry X a b c := by
    intro X a b c
    have hcent_prod : ∀ (p : Fin k × Fin 3) (q : Fin d),
        centeredF (fun z : Fin k × Fin 3 => A z.1 + X z.2) p q =
          centeredF A p.1 q + centeredF X p.2 q := by
      intro p q
      unfold centeredF centroidF
      simp only [Fintype.card_prod, Fintype.card_fin, Fintype.sum_prod_type, Pi.add_apply,
        Finset.sum_add_distrib, Finset.sum_const, Finset.card_univ, nsmul_eq_mul]
      have hk0 : (k : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
      rw [← Finset.mul_sum]
      push_cast
      field_simp [hk0]
      ring
    unfold tensorM3Entry
    simp only [Fintype.card_prod, Fintype.card_fin, Fintype.sum_prod_type, hcent_prod]
    have hSA : ∀ q, ∑ x : Fin k, centeredF A x q = 0 :=
      sum_centeredF_eq_zero (by simp; omega) A
    have hSX : ∀ q, ∑ y : Fin 3, centeredF X y q = 0 :=
      sum_centeredF_eq_zero (by simp) X
    have hexp :
        ∑ x : Fin k, ∑ y : Fin 3,
          (centeredF A x a + centeredF X y a) * (centeredF A x b + centeredF X y b) *
            (centeredF A x c + centeredF X y c) =
        3 * (∑ x : Fin k, centeredF A x a * centeredF A x b * centeredF A x c) +
        (k : ℚ) * (∑ y : Fin 3, centeredF X y a * centeredF X y b * centeredF X y c) := by
      have hterm : ∀ x : Fin k, ∑ y : Fin 3,
          (centeredF A x a + centeredF X y a) * (centeredF A x b + centeredF X y b) *
            (centeredF A x c + centeredF X y c) =
          3 * (centeredF A x a * centeredF A x b * centeredF A x c) +
          centeredF A x a * (∑ y : Fin 3, centeredF X y b * centeredF X y c) +
          centeredF A x b * (∑ y : Fin 3, centeredF X y a * centeredF X y c) +
          centeredF A x c * (∑ y : Fin 3, centeredF X y a * centeredF X y b) +
          (∑ y : Fin 3, centeredF X y a * centeredF X y b * centeredF X y c) := by
        intro x
        have h1 : ∀ y : Fin 3,
            (centeredF A x a + centeredF X y a) * (centeredF A x b + centeredF X y b) *
              (centeredF A x c + centeredF X y c) =
            centeredF A x a * centeredF A x b * centeredF A x c +
            (centeredF A x a * centeredF A x b) * centeredF X y c +
            (centeredF A x a * centeredF A x c) * centeredF X y b +
            (centeredF A x b * centeredF A x c) * centeredF X y a +
            centeredF A x a * (centeredF X y b * centeredF X y c) +
            centeredF A x b * (centeredF X y a * centeredF X y c) +
            centeredF A x c * (centeredF X y a * centeredF X y b) +
            centeredF X y a * centeredF X y b * centeredF X y c := fun y => by ring
        simp_rw [h1, Finset.sum_add_distrib, ← Finset.mul_sum, hSX, mul_zero, add_zero,
          Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
        push_cast
        ring
      simp_rw [hterm, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.sum_mul, hSA,
        zero_mul, add_zero, Finset.sum_const, Finset.card_univ, Fintype.card_fin, nsmul_eq_mul]
    rw [hexp]
    have hk0 : (k : ℚ) ≠ 0 := Nat.cast_ne_zero.mpr (by omega)
    push_cast
    field_simp [hk0]
  -- Negation identity `M_3(B') = -M_3(B)` because `B' = (2v + e) - B` reversed!
  have hB'_cent : ∀ (q : Fin d),
      centeredF B 0 q = -v q - (1 / 3 : ℚ) * e q ∧
      centeredF B 1 q = -(1 / 3 : ℚ) * e q ∧
      centeredF B 2 q = v q + (2 / 3 : ℚ) * e q ∧
      centeredF B' 0 q = -centeredF B 2 q ∧
      centeredF B' 1 q = -centeredF B 1 q ∧
      centeredF B' 2 q = -centeredF B 0 q := by
    intro q
    simp only [centeredF, centroidF, B, B', Fintype.card_fin, Fin.sum_univ_three,
      Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two, Matrix.head_cons,
      Matrix.tail_cons, Pi.zero_apply, Pi.add_apply, Pi.smul_apply, smul_eq_mul]
    norm_num
    refine ⟨by ring, by ring, by ring, by ring, by ring, by ring⟩
  have hM3_B' : ∀ a b c : Fin d, tensorM3Entry B' a b c = -tensorM3Entry B a b c := by
    intro a b c
    unfold tensorM3Entry
    simp only [Fintype.card_fin, Fin.sum_univ_three, (hB'_cent a).2.2.2, (hB'_cent b).2.2.2,
      (hB'_cent c).2.2.2]
    ring
  -- Polarization: `(M_A + M_B)² - (M_A - M_B)² = 4 * M_A * M_B`!
  unfold tensorM3NormSq
  simp_rw [hM3_add B, hM3_add B', hM3_B']
  have hpol :
      (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        (tensorM3Entry A a b c + tensorM3Entry B a b c) ^ 2) -
      (∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        (tensorM3Entry A a b c + -tensorM3Entry B a b c) ^ 2) =
      4 * ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
        tensorM3Entry A a b c * tensorM3Entry B a b c := by
    simp_rw [← Finset.sum_sub_distrib, Finset.mul_sum]
    refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
      Finset.sum_congr rfl fun c _ => by ring
  rw [hpol]
  -- Evaluate `∑_{a,b,c} M_3(A)_{abc} M_3(B)_{abc}` as `(1 / (3 k)) ∑_{i, j} (ã_i · b̃_j)³`!
  have hinner :
      ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d, tensorM3Entry A a b c * tensorM3Entry B a b c =
      (1 / (3 * (k : ℚ))) * ∑ i : Fin k, ∑ j : Fin 3,
        (dotQ (centeredF A i) (centeredF B j)) ^ 3 := by
    unfold tensorM3Entry dotQ
    simp only [Fintype.card_fin, Nat.cast_ofNat]
    have hterm : ∀ a b c : Fin d,
        ((∑ i : Fin k, centeredF A i a * centeredF A i b * centeredF A i c) / (k : ℚ)) *
        ((∑ j : Fin 3, centeredF B j a * centeredF B j b * centeredF B j c) / (3 : ℚ)) =
        (1 / (3 * (k : ℚ))) * ∑ i : Fin k, ∑ j : Fin 3,
          (centeredF A i a * centeredF B j a) *
          (centeredF A i b * centeredF B j b) *
          (centeredF A i c * centeredF B j c) := by
      intro a b c
      rw [div_mul_div_comm, mul_comm (k : ℚ) 3, div_eq_mul_inv, one_div, mul_comm]
      congr 1
      rw [Finset.sum_mul]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun j _ => by ring
    simp_rw [hterm, ← Finset.mul_sum]
    congr 1
    have hcube : ∀ i : Fin k, ∀ j : Fin 3,
        (∑ a : Fin d, centeredF A i a * centeredF B j a) ^ 3 =
        ∑ a : Fin d, ∑ b : Fin d, ∑ c : Fin d,
          (centeredF A i a * centeredF B j a) *
          (centeredF A i b * centeredF B j b) *
          (centeredF A i c * centeredF B j c) := by
      intro i j
      rw [pow_three]
      simp_rw [Finset.sum_mul, Finset.mul_sum]
      refine Finset.sum_congr rfl fun a _ => Finset.sum_congr rfl fun b _ =>
        Finset.sum_congr rfl fun c _ => by ring
    simp_rw [hcube]
    conv_lhs => arg 2; ext a; arg 2; ext b; rw [Finset.sum_comm]
    conv_lhs => arg 2; ext a; rw [Finset.sum_comm]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun i _ => ?_
    conv_lhs => arg 2; ext a; arg 2; ext b; rw [Finset.sum_comm]
    conv_lhs => arg 2; ext a; rw [Finset.sum_comm]
    rw [Finset.sum_comm]
  rw [hinner, ← mul_assoc]
  have h4div : (4 : ℚ) * (1 / (3 * (k : ℚ))) = 4 / (3 * (k : ℚ)) := by ring
  rw [h4div]
  congr 1
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Fin.sum_univ_three]
  have hd0 : dotQ (centeredF A i) (centeredF B 0) =
      -dotQ (centeredF A i) v - (1 / 3 : ℚ) * dotQ (centeredF A i) e := by
    unfold dotQ
    calc ∑ q : Fin d, centeredF A i q * centeredF B 0 q
        = ∑ q : Fin d, (-(centeredF A i q * v q) - (1 / 3 : ℚ) * (centeredF A i q * e q)) :=
          Finset.sum_congr rfl fun q _ => by rw [(hB'_cent q).1]; ring
      _ = -(∑ q : Fin d, centeredF A i q * v q) -
          (1 / 3 : ℚ) * (∑ q : Fin d, centeredF A i q * e q) := by
          rw [Finset.sum_sub_distrib, Finset.sum_neg_distrib, ← Finset.mul_sum]
  have hd1 : dotQ (centeredF A i) (centeredF B 1) =
      -(1 / 3 : ℚ) * dotQ (centeredF A i) e := by
    unfold dotQ
    calc ∑ q : Fin d, centeredF A i q * centeredF B 1 q
        = ∑ q : Fin d, (-(1 / 3 : ℚ)) * (centeredF A i q * e q) :=
          Finset.sum_congr rfl fun q _ => by rw [(hB'_cent q).2.1]; ring
      _ = -(1 / 3 : ℚ) * (∑ q : Fin d, centeredF A i q * e q) := (Finset.mul_sum _ _ _).symm
  have hd2 : dotQ (centeredF A i) (centeredF B 2) =
      dotQ (centeredF A i) v + (2 / 3 : ℚ) * dotQ (centeredF A i) e := by
    unfold dotQ
    calc ∑ q : Fin d, centeredF A i q * centeredF B 2 q
        = ∑ q : Fin d, (centeredF A i q * v q + (2 / 3 : ℚ) * (centeredF A i q * e q)) :=
          Finset.sum_congr rfl fun q _ => by rw [(hB'_cent q).2.2.1]; ring
      _ = (∑ q : Fin d, centeredF A i q * v q) +
          (2 / 3 : ℚ) * (∑ q : Fin d, centeredF A i q * e q) := by
          rw [Finset.sum_add_distrib, ← Finset.mul_sum]
  rw [hd0, hd1, hd2]
  ring

/-- Linear dot-product centering identity:
`dotQ (centeredF A i) v = dotQ (A i) v - (∑ x, dotQ (A x) v) / |ι|`. -/
theorem dotQ_centeredF {ι : Type*} [Fintype ι] {d : ℕ} (A : ι → Fin d → ℚ)
    (i : ι) (v : Fin d → ℚ) :
    dotQ (centeredF A i) v =
      dotQ (A i) v - (∑ x : ι, dotQ (A x) v) / (Fintype.card ι : ℚ) := by
  unfold dotQ centeredF centroidF
  have h1 : ∑ k : Fin d, (A i k - (∑ x : ι, A x k) / (Fintype.card ι : ℚ)) * v k =
      (∑ k : Fin d, A i k * v k) -
      ∑ k : Fin d, ((∑ x : ι, A x k) * v k) / (Fintype.card ι : ℚ) := by
    rw [← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl fun k _ => by ring
  rw [h1, ← Finset.sum_div]
  congr 2
  simp_rw [Finset.sum_mul]
  exact Finset.sum_comm

/-! #### Infinite 4D Hurwitz `D_4` (`9`-Point) Patterson Twins (`∀ m ≥ 1`) -/

/-- Membership predicate for the 4D Hurwitz root lattice `D_4`:
integer coordinates with even coordinate sum. -/
def isD4 (x : Fin 4 → ℚ) : Prop :=
  ∃ z : Fin 4 → ℤ, (∀ i, x i = z i) ∧ 2 ∣ ∑ i : Fin 4, z i

/-- The 3-point base set `A_{D_4} = {(0,0,0,0), (1,-1,0,0), (3,1,2,0)} ⊂ D_4`. -/
def baseD4 (i : Fin 3) (k : Fin 4) : ℚ :=
  match i.val, k.val with
  | 1, 0 => 1 | 1, 1 => -1
  | 2, 0 => 3 | 2, 1 => 1 | 2, 2 => 2
  | _, _ => 0

/-- The `D_4` unit kissing root `e_{D_4} = (1, 1, 0, 0)` (`‖e‖² = 2`). -/
def rootD4 (k : Fin 4) : ℚ :=
  match k.val with
  | 0 => 1 | 1 => 1 | _ => 0

/-- The 4D shift vector `v_m = (m, m, m, m) ∈ D_4`. -/
def shiftD4 (m : ℚ) (_k : Fin 4) : ℚ := m

/-- First 9-point 4D Hurwitz `D_4` Patterson twin `W_1^{(m)}`. -/
def twinD4₁ (m : ℚ) (p : Fin 3 × Fin 3) : Fin 4 → ℚ :=
  baseD4 p.1 + (![0, shiftD4 m, (2 : ℚ) • shiftD4 m + rootD4] : Fin 3 → Fin 4 → ℚ) p.2

/-- Second 9-point 4D Hurwitz `D_4` Patterson twin `W_2^{(m)}`. -/
def twinD4₂ (m : ℚ) (p : Fin 3 × Fin 3) : Fin 4 → ℚ :=
  baseD4 p.1 + (![0, shiftD4 m + rootD4, (2 : ℚ) • shiftD4 m + rootD4] : Fin 3 → Fin 4 → ℚ) p.2

/-- The `D_4` root `e_{D_4} = (1, 1, 0, 0)` belongs to `D_4` and has squared norm `2`. -/
theorem rootD4_mem_and_norm : isD4 rootD4 ∧ dotQ rootD4 rootD4 = 2 := by
  refine ⟨⟨![1, 1, 0, 0], ?_, ?_⟩, ?_⟩
  · intro i; fin_cases i <;> rfl
  · simp [Fin.sum_univ_four]
  · simp [dotQ, rootD4, Fin.sum_univ_four]; norm_num

/-- `isD4` is closed under vector addition. -/
theorem isD4_add {x y : Fin 4 → ℚ} (hx : isD4 x) (hy : isD4 y) : isD4 (x + y) := by
  rcases hx with ⟨zx, hzx, hdx⟩
  rcases hy with ⟨zy, hzy, hdy⟩
  refine ⟨zx + zy, fun i => by simp [hzx i, hzy i], ?_⟩
  simp only [Pi.add_apply, Finset.sum_add_distrib]
  exact dvd_add hdx hdy

/-- Every point of `baseD4` and `shiftD4 m` (`m : ℤ`) lies in `D_4`. -/
theorem baseD4_and_shiftD4_mem_D4 (m : ℤ) (i : Fin 3) :
    isD4 (baseD4 i) ∧ isD4 (shiftD4 m) := by
  constructor
  · fin_cases i
    · exact ⟨![0, 0, 0, 0], fun k => by fin_cases k <;> rfl, by simp [Fin.sum_univ_four]⟩
    · exact ⟨![1, -1, 0, 0], fun k => by fin_cases k <;> rfl, by simp [Fin.sum_univ_four]⟩
    · exact ⟨![3, 1, 2, 0], fun k => by fin_cases k <;> rfl, by simp [Fin.sum_univ_four]⟩
  · refine ⟨fun _ => m, fun _ => rfl, ?_⟩
    simp only [Fin.sum_univ_four]
    exact ⟨2 * m, by ring⟩

/-- Every point of `W_1^{(m)}` and `W_2^{(m)}` lies in the `D_4` root lattice for all `m : ℤ`. -/
theorem twinD4_mem_lattice (m : ℤ) (p : Fin 3 × Fin 3) :
    isD4 (twinD4₁ m p) ∧ isD4 (twinD4₂ m p) := by
  have ⟨hA, hV⟩ := baseD4_and_shiftD4_mem_D4 m p.1
  have h0 : isD4 (0 : Fin 4 → ℚ) := ⟨0, fun _ => rfl, by simp⟩
  have he : isD4 rootD4 := rootD4_mem_and_norm.1
  have h2V : isD4 ((2 : ℚ) • shiftD4 m) := by
    have hsum : (2 : ℚ) • shiftD4 m = shiftD4 m + shiftD4 m := by ext k; simp [two_mul]
    rw [hsum]
    exact isD4_add hV hV
  rcases p with ⟨i, j⟩
  fin_cases j
  · exact ⟨isD4_add hA h0, isD4_add hA h0⟩
  · exact ⟨isD4_add hA hV, isD4_add hA (isD4_add hV he)⟩
  · exact ⟨isD4_add hA (isD4_add h2V he), isD4_add hA (isD4_add h2V he)⟩

/-- Exact injectivity of `twinD4₁ m` and `twinD4₂ m` for all `m ≥ 1` (9 distinct 4D points). -/
theorem twinD4_injective {m : ℚ} (hm : 1 ≤ m) :
    Function.Injective (twinD4₁ m) ∧ Function.Injective (twinD4₂ m) := by
  constructor
  · rintro ⟨i₁, j₁⟩ ⟨i₂, j₂⟩ heq
    have h3 : twinD4₁ m (i₁, j₁) 3 = twinD4₁ m (i₂, j₂) 3 := congrFun heq 3
    have h0 : twinD4₁ m (i₁, j₁) 0 = twinD4₁ m (i₂, j₂) 0 := congrFun heq 0
    have hj : j₁ = j₂ := by
      fin_cases i₁ <;> fin_cases i₂ <;> fin_cases j₁ <;> fin_cases j₂ <;>
        simp [twinD4₁, baseD4, shiftD4, rootD4] at h3 <;> first | rfl | linarith
    subst hj
    have hi : i₁ = i₂ := by
      fin_cases i₁ <;> fin_cases i₂ <;> fin_cases j₁ <;>
        simp [twinD4₁, baseD4, shiftD4, rootD4] at h0 <;> rfl
    exact Prod.ext hi rfl
  · rintro ⟨i₁, j₁⟩ ⟨i₂, j₂⟩ heq
    have h3 : twinD4₂ m (i₁, j₁) 3 = twinD4₂ m (i₂, j₂) 3 := congrFun heq 3
    have h0 : twinD4₂ m (i₁, j₁) 0 = twinD4₂ m (i₂, j₂) 0 := congrFun heq 0
    have hj : j₁ = j₂ := by
      fin_cases i₁ <;> fin_cases i₂ <;> fin_cases j₁ <;> fin_cases j₂ <;>
        simp [twinD4₂, baseD4, shiftD4, rootD4] at h3 <;> first | rfl | linarith
    subst hj
    have hi : i₁ = i₂ := by
      fin_cases i₁ <;> fin_cases i₂ <;> fin_cases j₁ <;>
        simp [twinD4₂, baseD4, shiftD4, rootD4] at h0 <;> rfl
    exact Prod.ext hi rfl

/-- Exact 81-element 4D difference-multiset equality `W_1^{(m)} - W_1^{(m)} = W_2^{(m)} - W_2^{(m)}`
for ALL `m : ℚ`! -/
theorem D4_diff_multiset_eq (m : ℚ) :
    ((Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map fun p =>
      twinD4₁ m p.1 - twinD4₁ m p.2) =
    ((Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map fun p =>
      twinD4₂ m p.1 - twinD4₂ m p.2) := by
  let B : Fin 3 → Fin 4 → ℚ := ![0, shiftD4 m, (2 : ℚ) • shiftD4 m + rootD4]
  let c : Fin 4 → ℚ := (2 : ℚ) • shiftD4 m + rootD4
  have h1 : ∀ p, twinD4₁ m p = baseD4 p.1 + B p.2 := fun _ => rfl
  let rev : Fin 3 ≃ Fin 3 :=
    { toFun := ![2, 1, 0], invFun := ![2, 1, 0],
      left_inv := fun i => by fin_cases i <;> rfl,
      right_inv := fun i => by fin_cases i <;> rfl }
  have h2 : ∀ p : Fin 3 × Fin 3, twinD4₂ m p = baseD4 p.1 + (c - B (rev p.2)) := by
    rintro ⟨i, j⟩
    fin_cases j <;> ext k <;> fin_cases k <;>
      simp [twinD4₂, B, c, rev, baseD4, shiftD4, rootD4] <;> ring
  have hmain := minkowski_twin_diff_multiset_eq baseD4 B c
  let σ : ((Fin 3 × Fin 3) × (Fin 3 × Fin 3)) ≃ ((Fin 3 × Fin 3) × (Fin 3 × Fin 3)) :=
    { toFun := fun p => ((p.1.1, rev p.1.2), (p.2.1, rev p.2.2))
      invFun := fun p => ((p.1.1, rev p.1.2), (p.2.1, rev p.2.2))
      left_inv := fun ⟨⟨i₁, j₁⟩, ⟨i₂, j₂⟩⟩ => by fin_cases j₁ <;> fin_cases j₂ <;> rfl
      right_inv := fun ⟨⟨i₁, j₁⟩, ⟨i₂, j₂⟩⟩ => by fin_cases j₁ <;> fin_cases j₂ <;> rfl }
  have hmap : (Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map σ =
      (Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val := by
    have hfin : (Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).map σ.toEmbedding =
        Finset.univ := by ext p; simp
    have hval := congrArg Finset.val hfin
    simpa only [Finset.map_val, Equiv.coe_toEmbedding] using hval
  calc ((Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map fun p =>
          twinD4₁ m p.1 - twinD4₁ m p.2)
      = ((Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map fun p =>
          (baseD4 p.1.1 + (c - B p.1.2)) - (baseD4 p.2.1 + (c - B p.2.2))) := hmain
    _ = (((Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map σ).map fun p =>
          (baseD4 p.1.1 + (c - B p.1.2)) - (baseD4 p.2.1 + (c - B p.2.2))) := by rw [hmap]
    _ = ((Finset.univ : Finset ((Fin 3 × Fin 3) × (Fin 3 × Fin 3))).val.map fun p =>
          twinD4₂ m p.1 - twinD4₂ m p.2) := by
        rw [Multiset.map_map]
        refine Multiset.map_congr rfl fun p _ => ?_
        simp [σ, h2]

/-- Exact 4D simplex determinant `det(a₁, a₂, e_{D_4}, v_m) = -4 m` (volume `m / 6 > 0`
for all `m ≥ 1`, certifying full 4D non-degeneracy via explicit `LU` factorization). -/
theorem D4_simplex_det (m : ℚ) :
    Matrix.det (fun i j : Fin 4 =>
      match i.val with
      | 0 => baseD4 1 j | 1 => baseD4 2 j | 2 => rootD4 j | _ => shiftD4 m j) =
      -4 * m := by
  let M : Matrix (Fin 4) (Fin 4) ℚ := fun i j =>
    match i.val with
    | 0 => baseD4 1 j | 1 => baseD4 2 j | 2 => rootD4 j | _ => shiftD4 m j
  let L : Matrix (Fin 4) (Fin 4) ℚ := fun i j =>
    match i.val, j.val with
    | 0, 0 => 1 | 1, 0 => -3 | 1, 1 => 1
    | 2, 0 => 1 / 2 | 2, 1 => -1 / 2 | 2, 2 => 1
    | 3, 0 => m / 2 | 3, 1 => -m / 2 | 3, 3 => 1
    | _, _ => 0
  let U : Matrix (Fin 4) (Fin 4) ℚ := fun i j =>
    match i.val, j.val with
    | 0, 0 => 1 | 0, 1 => -1
    | 1, 1 => 4 | 1, 2 => 2
    | 2, 2 => -1
    | 3, 3 => m
    | _, _ => 0
  have hLM : L * M = U := by
    ext i j
    fin_cases i <;> fin_cases j <;>
      (simp only [Matrix.mul_apply, Fin.sum_univ_four];
       norm_num [L, M, U, baseD4, rootD4, shiftD4]; try ring)
  have hL_tri : L.BlockTriangular OrderDual.toDual := by
    intro i j hij
    have hlt : i < j := hij
    fin_cases i <;> fin_cases j <;> simp at hlt <;> rfl
  have hU_tri : U.BlockTriangular id := by
    intro i j hij
    have hlt : j < i := hij
    fin_cases i <;> fin_cases j <;> simp at hlt <;> rfl
  have hdetL : L.det = 1 := by
    rw [Matrix.det_of_isLowerTriangular L hL_tri]
    simp only [Fin.prod_univ_four]; norm_num [L]
  have hdetU : U.det = -4 * m := by
    rw [Matrix.det_of_isUpperTriangular hU_tri]
    simp only [Fin.prod_univ_four]
    change 1 * 4 * (-1) * m = -4 * m
    ring
  have hmul : (L * M).det = L.det * M.det := Matrix.det_mul L M
  rw [hLM, hdetL, hdetU, one_mul] at hmul
  exact hmul.symm

/-- Exact `D = 1` unit Hurwitz-root bijection between `W_1^{(m)}` and `W_2^{(m)}`:
3 points move by `e_{D_4} = (1, 1, 0, 0)` and 6 points stay fixed! -/
theorem D4_unit_root_move (m : ℚ) (i : Fin 3) :
    twinD4₂ m (i, 0) = twinD4₁ m (i, 0) ∧
    twinD4₂ m (i, 1) - twinD4₁ m (i, 1) = rootD4 ∧
    twinD4₂ m (i, 2) = twinD4₁ m (i, 2) := by
  refine ⟨rfl, ?_, rfl⟩
  ext k
  change (baseD4 i k + (shiftD4 m k + rootD4 k)) - (baseD4 i k + shiftD4 m k) = rootD4 k
  ring

/-- **Exact 4D `O(4)` 3rd-Moment Frobenius Gap Formula for ALL `m : ℚ`:**
`‖M_3(W_1^{(m)})‖_F² - ‖M_3(W_2^{(m)})‖_F² = (10368 m² + 6912 m + 1024) / 729`. -/
theorem D4_M3_frobenius_gap (m : ℚ) :
    gramM3NormSq (twinD4₁ m) - gramM3NormSq (twinD4₂ m) =
      (10368 * m ^ 2 + 6912 * m + 1024) / 729 := by
  have h := minkowski_three_point_M3_gap (k := 3) (d := 4) (by omega) baseD4 (shiftD4 m) rootD4
  change gramM3NormSq (twinD4₁ m) - gramM3NormSq (twinD4₂ m) = _ at h
  rw [h, Fin.sum_univ_three]
  have hv0 : dotQ (baseD4 0) (shiftD4 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_four]; norm_num [baseD4, shiftD4]
  have hv1 : dotQ (baseD4 1) (shiftD4 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_four]; norm_num [baseD4, shiftD4]
  have hv2 : dotQ (baseD4 2) (shiftD4 m) = 6 * m := by
    simp only [dotQ, Fin.sum_univ_four]; norm_num [baseD4, shiftD4]; linarith
  have he0 : dotQ (baseD4 0) rootD4 = 0 := by
    simp only [dotQ, Fin.sum_univ_four]; norm_num [baseD4, rootD4]
  have he1 : dotQ (baseD4 1) rootD4 = 0 := by
    simp only [dotQ, Fin.sum_univ_four]; norm_num [baseD4, rootD4]
  have he2 : dotQ (baseD4 2) rootD4 = 4 := by
    simp only [dotQ, Fin.sum_univ_four]; norm_num [baseD4, rootD4]
  simp only [dotQ_centeredF, Fintype.card_fin, Fin.sum_univ_three, hv0, hv1, hv2, he0, he1, he2]
  norm_num
  ring

/-- Strict positivity of the 4D `D_4` Frobenius gap for ALL `m ≥ 1`. -/
theorem D4_M3_gap_pos {m : ℚ} (hm : 1 ≤ m) :
    0 < gramM3NormSq (twinD4₁ m) - gramM3NormSq (twinD4₂ m) := by
  rw [D4_M3_frobenius_gap]
  nlinarith

/-- **Strict `Isom(ℚ^4)` Non-Congruence of `W_1^{(m)}` and `W_2^{(m)}` (`∀ m ≥ 1`):**
NO orthogonal transformation `Q ∈ O(4)` (proper rotation OR improper reflection), translation
`t ∈ ℚ^4`, and permutation `σ` can ever map `W_1^{(m)}` onto `W_2^{(m)}`! -/
theorem D4_non_congruent_O4 {m : ℚ} (hm : 1 ≤ m)
    (Q : (Fin 4 → ℚ) →ₗ[ℚ] (Fin 4 → ℚ)) (hQ : ∀ u v, dotQ (Q u) (Q v) = dotQ u v)
    (t : Fin 4 → ℚ) (σ : (Fin 3 × Fin 3) ≃ (Fin 3 × Fin 3)) :
    ¬ (∀ p, Q (twinD4₁ m (σ p)) + t = twinD4₂ m p) := by
  intro heq
  have hfn : (fun p => Q (twinD4₁ m (σ p)) + t) = twinD4₂ m := funext heq
  have hinv := gramM3NormSq_isometry_invariant (twinD4₁ m) σ Q hQ t
  rw [hfn] at hinv
  have hpos := D4_M3_gap_pos hm
  linarith

/-! #### Infinite 8D Half-Integer Spinor `E_8` (`21`-Point) Patterson Twins (`∀ m ≥ 1`) -/

/-- Membership predicate for the integer `D_8` sublattice of `E_8`. -/
def isD8 (x : Fin 8 → ℚ) : Prop :=
  ∃ z : Fin 8 → ℤ, (∀ i, x i = z i) ∧ 2 ∣ ∑ i : Fin 8, z i

/-- Membership predicate for the half-integer spinor coset `E_8 \ D_8`. -/
def isE8Spinor (x : Fin 8 → ℚ) : Prop :=
  ∃ z : Fin 8 → ℤ, (∀ i, x i = (z i : ℚ) + 1 / 2) ∧ 2 ∣ ∑ i : Fin 8, z i

/-- Full 8D `E_8` root lattice `E_8 = D_8 ∪ (D_8 + (1/2)^8)`. -/
def isE8 (x : Fin 8 → ℚ) : Prop :=
  isD8 x ∨ isE8Spinor x

/-- The 7-point base set `A_{E_8} = {0, a_1, ..., a_6} ⊂ D_8 ⊂ E_8`. -/
def baseE8 (i : Fin 7) (k : Fin 8) : ℚ :=
  match i.val, k.val with
  | 1, 0 => 1 | 1, 1 => -1
  | 2, 1 => 1 | 2, 2 => -1
  | 3, 2 => 1 | 3, 3 => -1
  | 4, 3 => 1 | 4, 4 => -1
  | 5, 4 => 1 | 5, 5 => -1
  | 6, 0 => 2 | 6, 1 => 2 | 6, 6 => 2
  | _, _ => 0

/-- Genuine 8D half-integer spinor root `e_{E_8} = (1/2, ..., 1/2) ∈ E_8 \ D_8`. -/
def rootE8 : Fin 8 → ℚ := fun _ => 1 / 2

/-- The 8D shift vector `v_m = (m, m, m, m, m, m, m, 3 m) ∈ D_8 ⊂ E_8`. -/
def shiftE8 (m : ℚ) (k : Fin 8) : ℚ :=
  match k.val with
  | 7 => 3 * m
  | _ => m

/-- First 21-point 8D spinor `E_8` Patterson twin `E_1^{(m)}`. -/
def twinE8₁ (m : ℚ) (p : Fin 7 × Fin 3) : Fin 8 → ℚ :=
  baseE8 p.1 + (![0, shiftE8 m, (2 : ℚ) • shiftE8 m + rootE8] : Fin 3 → Fin 8 → ℚ) p.2

/-- Second 21-point 8D spinor `E_8` Patterson twin `E_2^{(m)}`. -/
def twinE8₂ (m : ℚ) (p : Fin 7 × Fin 3) : Fin 8 → ℚ :=
  baseE8 p.1 + (![0, shiftE8 m + rootE8, (2 : ℚ) • shiftE8 m + rootE8] : Fin 3 → Fin 8 → ℚ) p.2

/-- `e_{E_8} = (1/2)^8` is a genuine spinor root of `E_8`:
`isE8 rootE8`, `¬ isD8 rootE8`, and `dotQ rootE8 rootE8 = 2`. -/
theorem rootE8_spinor_props :
    isE8 rootE8 ∧ ¬ isD8 rootE8 ∧ dotQ rootE8 rootE8 = 2 := by
  refine ⟨Or.inr ⟨fun _ => 0, fun _ => by simp [rootE8], by simp⟩, ?_, ?_⟩
  · rintro ⟨z, hz, _⟩
    have h0 := hz 0
    simp only [rootE8] at h0
    have h2 : (2 : ℚ) * (z 0 : ℚ) = 1 := by linarith
    have h2Z : 2 * z 0 = 1 := by exact_mod_cast h2
    omega
  · simp only [dotQ, rootE8, Fin.sum_univ_eight]; norm_num

/-- Helper: `isD8` is closed under addition, and `isD8 + isE8Spinor` lies in `isE8Spinor`. -/
theorem isD8_add {x y : Fin 8 → ℚ} (hx : isD8 x) (hy : isD8 y) : isD8 (x + y) := by
  rcases hx with ⟨zx, hzx, hdx⟩
  rcases hy with ⟨zy, hzy, hdy⟩
  refine ⟨zx + zy, fun i => by simp [hzx i, hzy i], ?_⟩
  simp only [Pi.add_apply, Finset.sum_add_distrib]
  exact dvd_add hdx hdy

/-- Helper: adding a `D_8` vector to a spinor vector stays in `E_8 \ D_8`. -/
theorem isD8_add_spinor {x y : Fin 8 → ℚ} (hx : isD8 x) (hy : isE8Spinor y) :
    isE8Spinor (x + y) := by
  rcases hx with ⟨zx, hzx, hdx⟩
  rcases hy with ⟨zy, hzy, hdy⟩
  refine ⟨zx + zy, fun i => by simp [hzx i, hzy i]; ring, ?_⟩
  simp only [Pi.add_apply, Finset.sum_add_distrib]
  exact dvd_add hdx hdy

/-- Every point of `baseE8` and `shiftE8 m` (`m : ℤ`) lies in `D_8`. -/
theorem baseE8_and_shiftE8_mem_D8 (m : ℤ) (i : Fin 7) :
    isD8 (baseE8 i) ∧ isD8 (shiftE8 m) := by
  constructor
  · fin_cases i
    · exact ⟨![0, 0, 0, 0, 0, 0, 0, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
    · exact ⟨![1, -1, 0, 0, 0, 0, 0, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
    · exact ⟨![0, 1, -1, 0, 0, 0, 0, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
    · exact ⟨![0, 0, 1, -1, 0, 0, 0, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
    · exact ⟨![0, 0, 0, 1, -1, 0, 0, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
    · exact ⟨![0, 0, 0, 0, 1, -1, 0, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
    · exact ⟨![2, 2, 0, 0, 0, 0, 2, 0], fun k => by fin_cases k <;> rfl,
        by simp [Fin.sum_univ_eight]⟩
  · refine ⟨fun k => match k.val with | 7 => 3 * m | _ => m,
      fun k => by fin_cases k <;> simp [shiftE8], ?_⟩
    simp only [Fin.sum_univ_eight]
    exact ⟨5 * m, by change m + m + m + m + m + m + m + 3 * m = 2 * (5 * m); ring⟩

/-- Every point of both 21-point 8D spinor twins `E_1^{(m)}` and `E_2^{(m)}` lies in `E_8`
for ALL `m : ℤ`! -/
theorem twinE8_mem_lattice (m : ℤ) (p : Fin 7 × Fin 3) :
    isE8 (twinE8₁ m p) ∧ isE8 (twinE8₂ m p) := by
  have ⟨hA, hV⟩ := baseE8_and_shiftE8_mem_D8 m p.1
  have h0 : isD8 (0 : Fin 8 → ℚ) := ⟨0, fun _ => rfl, by simp⟩
  have h2V : isD8 ((2 : ℚ) • shiftE8 m) := by
    have hsum : (2 : ℚ) • shiftE8 m = shiftE8 m + shiftE8 m := by
      ext k; simp [two_mul]
    rw [hsum]
    exact isD8_add hV hV
  have hsp : isE8Spinor rootE8 := ⟨fun _ => 0, fun _ => by simp [rootE8], by simp⟩
  rcases p with ⟨i, j⟩
  fin_cases j
  · exact ⟨Or.inl (isD8_add hA h0), Or.inl (isD8_add hA h0)⟩
  · exact ⟨Or.inl (isD8_add hA hV),
      Or.inr (isD8_add_spinor hA (isD8_add_spinor hV hsp))⟩
  · exact ⟨Or.inr (isD8_add_spinor hA (isD8_add_spinor h2V hsp)),
      Or.inr (isD8_add_spinor hA (isD8_add_spinor h2V hsp))⟩

/-- Exact injectivity of `twinE8₁ m` and `twinE8₂ m` for all `m ≥ 1` (21 distinct 8D points). -/
theorem twinE8_injective {m : ℚ} (hm : 1 ≤ m) :
    Function.Injective (twinE8₁ m) ∧ Function.Injective (twinE8₂ m) := by
  have hbase_inj : Function.Injective baseE8 := by
    intro i₁ i₂ heq
    have hvals : ∀ a b : Fin 7, a ≠ b → ∃ k : Fin 8, baseE8 a k ≠ baseE8 b k := by decide
    by_contra hne
    obtain ⟨k, hk⟩ := hvals i₁ i₂ hne
    exact hk (congrFun heq k)
  have hb7 : ∀ i : Fin 7, baseE8 i 7 = 0 := fun i => by fin_cases i <;> rfl
  have hB1_7 : ∀ j : Fin 3,
      (![0, shiftE8 m, (2 : ℚ) • shiftE8 m + rootE8] : Fin 3 → Fin 8 → ℚ) j 7 =
      match j.val with | 0 => 0 | 1 => 3 * m | _ => 6 * m + 1 / 2 := by
    intro j; fin_cases j <;> (simp [shiftE8, rootE8]; try ring)
  have hB2_7 : ∀ j : Fin 3,
      (![0, shiftE8 m + rootE8, (2 : ℚ) • shiftE8 m + rootE8] : Fin 3 → Fin 8 → ℚ) j 7 =
      match j.val with | 0 => 0 | 1 => 3 * m + 1 / 2 | _ => 6 * m + 1 / 2 := by
    intro j; fin_cases j <;> (simp [shiftE8, rootE8]; try ring)
  constructor
  · rintro ⟨i₁, j₁⟩ ⟨i₂, j₂⟩ heq
    have h7 : twinE8₁ m (i₁, j₁) 7 = twinE8₁ m (i₂, j₂) 7 := congrFun heq 7
    simp only [twinE8₁, Pi.add_apply, hb7, zero_add, hB1_7] at h7
    have hj : j₁ = j₂ := by
      fin_cases j₁ <;> fin_cases j₂ <;> first | rfl | (simp only at h7; linarith)
    subst hj
    have hA : baseE8 i₁ = baseE8 i₂ := by
      ext k
      have hk := congrFun heq k
      simp only [twinE8₁, Pi.add_apply] at hk
      linarith
    exact Prod.ext (hbase_inj hA) rfl
  · rintro ⟨i₁, j₁⟩ ⟨i₂, j₂⟩ heq
    have h7 : twinE8₂ m (i₁, j₁) 7 = twinE8₂ m (i₂, j₂) 7 := congrFun heq 7
    simp only [twinE8₂, Pi.add_apply, hb7, zero_add, hB2_7] at h7
    have hj : j₁ = j₂ := by
      fin_cases j₁ <;> fin_cases j₂ <;> first | rfl | (simp only at h7; linarith)
    subst hj
    have hA : baseE8 i₁ = baseE8 i₂ := by
      ext k
      have hk := congrFun heq k
      simp only [twinE8₂, Pi.add_apply] at hk
      linarith
    exact Prod.ext (hbase_inj hA) rfl

/-- Exact 441-element 8D difference-multiset equality for ALL `m : ℚ`:
`E_1^{(m)} - E_1^{(m)} = E_2^{(m)} - E_2^{(m)}`. -/
theorem E8_diff_multiset_eq (m : ℚ) :
    ((Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map fun p =>
      twinE8₁ m p.1 - twinE8₁ m p.2) =
    ((Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map fun p =>
      twinE8₂ m p.1 - twinE8₂ m p.2) := by
  let B : Fin 3 → Fin 8 → ℚ := ![0, shiftE8 m, (2 : ℚ) • shiftE8 m + rootE8]
  let c : Fin 8 → ℚ := (2 : ℚ) • shiftE8 m + rootE8
  let rev : Fin 3 ≃ Fin 3 :=
    { toFun := ![2, 1, 0], invFun := ![2, 1, 0],
      left_inv := fun i => by fin_cases i <;> rfl,
      right_inv := fun i => by fin_cases i <;> rfl }
  have h2 : ∀ p : Fin 7 × Fin 3, twinE8₂ m p = baseE8 p.1 + (c - B (rev p.2)) := by
    rintro ⟨i, j⟩
    fin_cases j <;> ext k <;> fin_cases k <;>
      simp [twinE8₂, B, c, rev, rootE8] <;> ring
  have hmain := minkowski_twin_diff_multiset_eq baseE8 B c
  let σ : ((Fin 7 × Fin 3) × (Fin 7 × Fin 3)) ≃ ((Fin 7 × Fin 3) × (Fin 7 × Fin 3)) :=
    { toFun := fun p => ((p.1.1, rev p.1.2), (p.2.1, rev p.2.2))
      invFun := fun p => ((p.1.1, rev p.1.2), (p.2.1, rev p.2.2))
      left_inv := fun ⟨⟨i₁, j₁⟩, ⟨i₂, j₂⟩⟩ => by fin_cases j₁ <;> fin_cases j₂ <;> rfl
      right_inv := fun ⟨⟨i₁, j₁⟩, ⟨i₂, j₂⟩⟩ => by fin_cases j₁ <;> fin_cases j₂ <;> rfl }
  have hmap : (Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map σ =
      (Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val := by
    have hfin : (Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).map σ.toEmbedding =
        Finset.univ := by ext p; simp
    have hval := congrArg Finset.val hfin
    simpa only [Finset.map_val, Equiv.coe_toEmbedding] using hval
  calc ((Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map fun p =>
          twinE8₁ m p.1 - twinE8₁ m p.2)
      = ((Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map fun p =>
          (baseE8 p.1.1 + (c - B p.1.2)) - (baseE8 p.2.1 + (c - B p.2.2))) := hmain
    _ = (((Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map σ).map fun p =>
          (baseE8 p.1.1 + (c - B p.1.2)) - (baseE8 p.2.1 + (c - B p.2.2))) := by rw [hmap]
    _ = ((Finset.univ : Finset ((Fin 7 × Fin 3) × (Fin 7 × Fin 3))).val.map fun p =>
          twinE8₂ m p.1 - twinE8₂ m p.2) := by
        rw [Multiset.map_map]
        refine Multiset.map_congr rfl fun p _ => ?_
        simp [σ, h2]

/-- Exact 8D simplex determinant `det(a_1, ..., a_6, e_{E_8}, v_m) = -8 m`
(exact 8D simplex volume `|det| / 8! = m / 5040 > 0` for ALL `m ≥ 1`, certifying
full 8-dimensional non-degeneracy via explicit `LU` factorization). -/
theorem E8_simplex_det (m : ℚ) :
    Matrix.det (fun i j : Fin 8 =>
      match i.val with
      | 0 => baseE8 1 j | 1 => baseE8 2 j | 2 => baseE8 3 j | 3 => baseE8 4 j
      | 4 => baseE8 5 j | 5 => baseE8 6 j | 6 => rootE8 j | _ => shiftE8 m j) = -8 * m := by
  let M : Matrix (Fin 8) (Fin 8) ℚ := fun i j =>
    match i.val with
    | 0 => baseE8 1 j | 1 => baseE8 2 j | 2 => baseE8 3 j | 3 => baseE8 4 j
    | 4 => baseE8 5 j | 5 => baseE8 6 j | 6 => rootE8 j | _ => shiftE8 m j
  let U : Matrix (Fin 8) (Fin 8) ℚ := fun i j =>
    match i.val, j.val with
    | 0, 0 => 1 | 0, 1 => -1
    | 1, 1 => 1 | 1, 2 => -1
    | 2, 2 => 1 | 2, 3 => -1
    | 3, 3 => 1 | 3, 4 => -1
    | 4, 4 => 1 | 4, 5 => -1
    | 5, 5 => 4 | 5, 6 => 2
    | 6, 6 => -1 | 6, 7 => 1 / 2
    | 7, 7 => 2 * m
    | _, _ => 0
  let Ltotal : Matrix (Fin 8) (Fin 8) ℚ := fun i j =>
    match i.val, j.val with
    | 0, 0 => 1 | 1, 1 => 1 | 2, 2 => 1 | 3, 3 => 1 | 4, 4 => 1
    | 5, 0 => -2 | 5, 1 => -4 | 5, 2 => -4 | 5, 3 => -4 | 5, 4 => -4 | 5, 5 => 1
    | 6, 0 => 1 | 6, 1 => 2 | 6, 2 => 3 / 2 | 6, 3 => 1 | 6, 4 => 1 / 2
    | 6, 5 => -3 / 4 | 6, 6 => 1
    | 7, 6 => -2 * m | 7, 7 => 1
    | _, _ => 0
  have hLM : Ltotal * M = U := by
    ext i j
    rw [Matrix.mul_apply, Fin.sum_univ_eight]
    have hM0 : ∀ k : Fin 8, M 0 k = baseE8 1 k := fun _ => rfl
    have hM1 : ∀ k : Fin 8, M 1 k = baseE8 2 k := fun _ => rfl
    have hM2 : ∀ k : Fin 8, M 2 k = baseE8 3 k := fun _ => rfl
    have hM3 : ∀ k : Fin 8, M 3 k = baseE8 4 k := fun _ => rfl
    have hM4 : ∀ k : Fin 8, M 4 k = baseE8 5 k := fun _ => rfl
    have hM5 : ∀ k : Fin 8, M 5 k = baseE8 6 k := fun _ => rfl
    have hM6 : ∀ k : Fin 8, M 6 k = rootE8 k := fun _ => rfl
    have hM7 : ∀ k : Fin 8, M 7 k = shiftE8 m k := fun _ => rfl
    rw [hM0, hM1, hM2, hM3, hM4, hM5, hM6, hM7]
    fin_cases i
    · change 1 * baseE8 1 j + 0 * baseE8 2 j + 0 * baseE8 3 j + 0 * baseE8 4 j +
        0 * baseE8 5 j + 0 * baseE8 6 j + 0 * rootE8 j + 0 * shiftE8 m j = U 0 j
      simp only [zero_mul, add_zero, one_mul]
      fin_cases j <;> rfl
    · change 0 * baseE8 1 j + 1 * baseE8 2 j + 0 * baseE8 3 j + 0 * baseE8 4 j +
        0 * baseE8 5 j + 0 * baseE8 6 j + 0 * rootE8 j + 0 * shiftE8 m j = U 1 j
      simp only [zero_mul, add_zero, zero_add, one_mul]
      fin_cases j <;> rfl
    · change 0 * baseE8 1 j + 0 * baseE8 2 j + 1 * baseE8 3 j + 0 * baseE8 4 j +
        0 * baseE8 5 j + 0 * baseE8 6 j + 0 * rootE8 j + 0 * shiftE8 m j = U 2 j
      simp only [zero_mul, add_zero, zero_add, one_mul]
      fin_cases j <;> rfl
    · change 0 * baseE8 1 j + 0 * baseE8 2 j + 0 * baseE8 3 j + 1 * baseE8 4 j +
        0 * baseE8 5 j + 0 * baseE8 6 j + 0 * rootE8 j + 0 * shiftE8 m j = U 3 j
      simp only [zero_mul, add_zero, zero_add, one_mul]
      fin_cases j <;> rfl
    · change 0 * baseE8 1 j + 0 * baseE8 2 j + 0 * baseE8 3 j + 0 * baseE8 4 j +
        1 * baseE8 5 j + 0 * baseE8 6 j + 0 * rootE8 j + 0 * shiftE8 m j = U 4 j
      simp only [zero_mul, add_zero, zero_add, one_mul]
      fin_cases j <;> rfl
    · change (-2) * baseE8 1 j + (-4) * baseE8 2 j + (-4) * baseE8 3 j + (-4) * baseE8 4 j +
        (-4) * baseE8 5 j + 1 * baseE8 6 j + 0 * rootE8 j + 0 * shiftE8 m j = U 5 j
      simp only [zero_mul, add_zero, one_mul]
      fin_cases j
      · change (-2) * 1 + (-4) * 0 + (-4) * 0 + (-4) * 0 + (-4) * 0 + 2 = 0; norm_num
      · change (-2) * (-1) + (-4) * 1 + (-4) * 0 + (-4) * 0 + (-4) * 0 + 2 = 0; norm_num
      · change (-2) * 0 + (-4) * (-1) + (-4) * 1 + (-4) * 0 + (-4) * 0 + 0 = 0; norm_num
      · change (-2) * 0 + (-4) * 0 + (-4) * (-1) + (-4) * 1 + (-4) * 0 + 0 = 0; norm_num
      · change (-2) * 0 + (-4) * 0 + (-4) * 0 + (-4) * (-1) + (-4) * 1 + 0 = 0; norm_num
      · change (-2) * 0 + (-4) * 0 + (-4) * 0 + (-4) * 0 + (-4) * (-1) + 0 = 4; norm_num
      · change (-2) * 0 + (-4) * 0 + (-4) * 0 + (-4) * 0 + (-4) * 0 + 2 = 2; norm_num
      · change (-2) * 0 + (-4) * 0 + (-4) * 0 + (-4) * 0 + (-4) * 0 + 0 = 0; norm_num
    · change 1 * baseE8 1 j + 2 * baseE8 2 j + (3 / 2) * baseE8 3 j + 1 * baseE8 4 j +
        (1 / 2) * baseE8 5 j + (-3 / 4) * baseE8 6 j + 1 * rootE8 j + 0 * shiftE8 m j = U 6 j
      simp only [zero_mul, add_zero, one_mul]
      fin_cases j
      · change 1 + 2 * 0 + (3 / 2) * 0 + 0 + (1 / 2) * 0 + (-3 / 4) * 2 + 1 / 2 = 0; norm_num
      · change (-1) + 2 * 1 + (3 / 2) * 0 + 0 + (1 / 2) * 0 + (-3 / 4) * 2 + 1 / 2 = 0; norm_num
      · change 0 + 2 * (-1) + (3 / 2) * 1 + 0 + (1 / 2) * 0 + (-3 / 4) * 0 + 1 / 2 = 0; norm_num
      · change 0 + 2 * 0 + (3 / 2) * (-1) + 1 + (1 / 2) * 0 + (-3 / 4) * 0 + 1 / 2 = 0; norm_num
      · change 0 + 2 * 0 + (3 / 2) * 0 + (-1) + (1 / 2) * 1 + (-3 / 4) * 0 + 1 / 2 = 0; norm_num
      · change 0 + 2 * 0 + (3 / 2) * 0 + 0 + (1 / 2) * (-1) + (-3 / 4) * 0 + 1 / 2 = 0; norm_num
      · change 0 + 2 * 0 + (3 / 2) * 0 + 0 + (1 / 2) * 0 + (-3 / 4) * 2 + 1 / 2 = -1; norm_num
      · change 0 + 2 * 0 + (3 / 2) * 0 + 0 + (1 / 2) * 0 + (-3 / 4) * 0 + 1 / 2 = 1 / 2; norm_num
    · change 0 * baseE8 1 j + 0 * baseE8 2 j + 0 * baseE8 3 j + 0 * baseE8 4 j +
        0 * baseE8 5 j + 0 * baseE8 6 j + (-2 * m) * rootE8 j + 1 * shiftE8 m j = U 7 j
      simp only [zero_mul, zero_add, one_mul]
      fin_cases j
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + m = 0; ring
      · change (-2 * m) * (1 / 2) + 3 * m = 2 * m; ring
  have hL_tri : Ltotal.BlockTriangular OrderDual.toDual := by
    intro i j hij
    rcases i with ⟨iv, _⟩; rcases j with ⟨jv, _⟩
    have hlt : iv < jv := hij
    dsimp [Ltotal]
    split <;> first | rfl | omega
  have hU_tri : U.BlockTriangular id := by
    intro i j hij
    rcases i with ⟨iv, _⟩; rcases j with ⟨jv, _⟩
    have hlt : jv < iv := hij
    dsimp [U]
    split <;> first | rfl | omega
  have hdetL : Ltotal.det = 1 := by
    rw [Matrix.det_of_isLowerTriangular Ltotal hL_tri]
    simp only [Fin.prod_univ_eight]
    change 1 * 1 * 1 * 1 * 1 * 1 * 1 * 1 = 1
    ring
  have hdetU : U.det = -8 * m := by
    rw [Matrix.det_of_isUpperTriangular hU_tri]
    simp only [Fin.prod_univ_eight]
    change 1 * 1 * 1 * 1 * 1 * 4 * (-1) * (2 * m) = -8 * m
    ring
  have hmul : (Ltotal * M).det = Ltotal.det * M.det := Matrix.det_mul Ltotal M
  rw [hLM, hdetL, hdetU, one_mul] at hmul
  exact hmul.symm

/-- Exact `D = 1` unit spinor-root bijection between `E_1^{(m)}` and `E_2^{(m)}`:
7 points move by `e_{E_8} = (1/2)^8` and 14 points stay fixed! -/
theorem E8_unit_spinor_move (m : ℚ) (i : Fin 7) :
    twinE8₂ m (i, 0) = twinE8₁ m (i, 0) ∧
    twinE8₂ m (i, 1) - twinE8₁ m (i, 1) = rootE8 ∧
    twinE8₂ m (i, 2) = twinE8₁ m (i, 2) := by
  refine ⟨rfl, ?_, rfl⟩
  ext k
  change (baseE8 i k + (shiftE8 m k + rootE8 k)) - (baseE8 i k + shiftE8 m k) = rootE8 k
  ring

/-- **Exact 8D `O(8)` 3rd-Moment Frobenius Gap Formula for ALL `m : ℚ`:**
`‖M_3(E_1^{(m)})‖_F² - ‖M_3(E_2^{(m)})‖_F² = (4320 m² + 2160 m + 240) / 343`. -/
theorem E8_M3_frobenius_gap (m : ℚ) :
    gramM3NormSq (twinE8₁ m) - gramM3NormSq (twinE8₂ m) =
      (4320 * m ^ 2 + 2160 * m + 240) / 343 := by
  have h := minkowski_three_point_M3_gap (k := 7) (d := 8) (by omega) baseE8 (shiftE8 m) rootE8
  change gramM3NormSq (twinE8₁ m) - gramM3NormSq (twinE8₂ m) = _ at h
  rw [h, Fin.sum_univ_seven]
  have hv0 : dotQ (baseE8 0) (shiftE8 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]
  have hv1 : dotQ (baseE8 1) (shiftE8 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]
  have hv2 : dotQ (baseE8 2) (shiftE8 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]
  have hv3 : dotQ (baseE8 3) (shiftE8 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]
  have hv4 : dotQ (baseE8 4) (shiftE8 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]
  have hv5 : dotQ (baseE8 5) (shiftE8 m) = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]
  have hv6 : dotQ (baseE8 6) (shiftE8 m) = 6 * m := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, shiftE8]; ring
  have he0 : dotQ (baseE8 0) rootE8 = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  have he1 : dotQ (baseE8 1) rootE8 = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  have he2 : dotQ (baseE8 2) rootE8 = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  have he3 : dotQ (baseE8 3) rootE8 = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  have he4 : dotQ (baseE8 4) rootE8 = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  have he5 : dotQ (baseE8 5) rootE8 = 0 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  have he6 : dotQ (baseE8 6) rootE8 = 3 := by
    simp only [dotQ, Fin.sum_univ_eight]; norm_num [baseE8, rootE8]
  simp only [dotQ_centeredF, Fintype.card_fin, Fin.sum_univ_seven,
    hv0, hv1, hv2, hv3, hv4, hv5, hv6, he0, he1, he2, he3, he4, he5, he6]
  norm_num
  ring

/-- Strict positivity of the 8D `E_8` Frobenius gap for ALL `m ≥ 1`. -/
theorem E8_M3_gap_pos {m : ℚ} (hm : 1 ≤ m) :
    0 < gramM3NormSq (twinE8₁ m) - gramM3NormSq (twinE8₂ m) := by
  rw [E8_M3_frobenius_gap]
  nlinarith

/-- **Strict `Isom(ℚ^8)` Non-Congruence of `E_1^{(m)}` and `E_2^{(m)}` (`∀ m ≥ 1`):**
NO orthogonal transformation `Q ∈ O(8)` (proper rotation OR improper reflection), translation
`t ∈ ℚ^8`, and permutation `σ` can ever map `E_1^{(m)}` onto `E_2^{(m)}`! -/
theorem E8_non_congruent_O8 {m : ℚ} (hm : 1 ≤ m)
    (Q : (Fin 8 → ℚ) →ₗ[ℚ] (Fin 8 → ℚ)) (hQ : ∀ u v, dotQ (Q u) (Q v) = dotQ u v)
    (t : Fin 8 → ℚ) (σ : (Fin 7 × Fin 3) ≃ (Fin 7 × Fin 3)) :
    ¬ (∀ p, Q (twinE8₁ m (σ p)) + t = twinE8₂ m p) := by
  intro heq
  have hfn : (fun p => Q (twinE8₁ m (σ p)) + t) = twinE8₂ m := funext heq
  have hinv := gramM3NormSq_isometry_invariant (twinE8₁ m) σ Q hQ t
  rw [hfn] at hinv
  have hpos := E8_M3_gap_pos hm
  linarith

end PattersonTwinsD4AndE8

end Hyperops.Paper49SuperellipticJacobianPisotADE5D
