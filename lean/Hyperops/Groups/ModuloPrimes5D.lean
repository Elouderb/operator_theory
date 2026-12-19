/-
# Modulo-`m` Monoids `(R, ⊕_q)`, Exact `s = -1` Primality Triad, Euler-Fold Homomorphism & `q`-Free Dual Leakage

Machine-checked, `sorry`-free formalization of core discrete modular, prime-detection,
Euler-product fold, and dual-channel leakage theorems across the collapsed 5D framework:

1. **Universal Ring Monoid `(R, ⊕_q)`, CRT Decomposition, 2-Adic Klein-Four Split (`m = 4`),
   Quadratic `C_8` Isomorphism (`m = 8, q = 4`), and Master Modulus `m = 12` Classification**
   (`oplus_assoc`, `oplus_comm`, `oplus_zero_left`, `oplus_zero_right`, `one_add_mul_oplus`,
   `M_zero_succ`, `one_add_mul_M_zero`, `ringHom_map_oplus`, `ringHom_map_M_zero`,
   `crt_map_oplus`, `crt_map_M_zero`, `isOplusUnit_iff_isUnit`, `isOplusUnit_zmod_iff`,
   `oplus_two_mod4_self_zero`, `M_zero_two_mod4`, `oplus_two_mod4_not_cyclic`,
   `M_zero_four_mod8_one`, `M_zero_four_mod8_surj`, `mod12UnitCard_eq_isOplusUnit_card`,
   `mod12_unit_card_table`, `mod12_six_classes_invariants`).
   Source: `theorems/modulo_arithmetic_5d.md` (Thms. I.1, II.1, II.2).

2. **Exact `s = -1` Primality Triad (Strip-2 AKS/Frobenius & Strip-1 Group Wilson)**
   (`M_zero_prime_charP`, `M_zero_prime`, `composite_minFac_not_dvd_choose`,
   `M_zero_poly_prime_iff`, `M_zero_mvPoly_prime_iff`, `strip1_group_wilson_mul`,
   `strip1_group_wilson`, `strip1_group_wilson_prime_iff`).
   Source: `theorems/primes_5d.md` (Thm. II.1).

3. **Finite Euler-Fold Homomorphism & Strip-1 Group Inverse**
   (`one_add_mul_foldOplus`, `foldOplus_append`, `one_add_mul_finsetFoldOplus`,
   `foldOplus_eq_finsetFoldOplus`, `eulerFactor_one_add_u`, `eulerFactor_one_add_v`,
   `eulerFactor_oplus_eq_zero`, `eulerFold_oplus_inverse`).
   Source: `theorems/primes_5d.md` (Thm. I.1).

4. **Exact `q`-Free Dual-Channel Leakage Identity & Individual Möbius Inversion**
   (`dualChannel_mobius_inversion`, `dualChannel_ratio_u_free`,
   `dualChannel_qFree_leakage`, `dualChannel_sNegOne_qFree_leakage`).
   Source: `theorems/transcendental_operations_forcing_5d.md` (Thm. II.2).
-/

import Mathlib.Algebra.MvPolynomial.Basic
import Mathlib.Data.Nat.Choose.Dvd
import Mathlib.Data.ZMod.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.NumberTheory.Wilson
import Mathlib.Tactic

namespace Hyperops.Groups.ModuloPrimes5D

/-! ## Part 1: Universal Ring Monoid `(R, ⊕_q)`, CRT Decomposition & 2-Adic Klein-Four Split -/

section UniversalRingMonoid

variable {R S : Type*} [CommRing R] [CommRing S]

/-- Zero-centered `s = -1` Strip-1 binary operation `u ⊕_q v = u + v + q u v` over any
commutative ring `R`. -/
def oplus (q u v : R) : R :=
  u + v + q * u * v

/-- Zero-centered `s = -1` Strip-2 integer iterate
`M_{-1, q}^{zero}(u, n) = ∑_{k=0}^{n-1} C(n, k+1) q^k u^{k+1}`. -/
def M_zero (q u : R) (n : ℕ) : R :=
  ∑ k ∈ Finset.range n, (Nat.choose n (k + 1) : R) * q ^ k * u ^ (k + 1)

theorem oplus_assoc (q u v w : R) :
    oplus q (oplus q u v) w = oplus q u (oplus q v w) := by
  unfold oplus; ring

theorem oplus_comm (q u v : R) :
    oplus q u v = oplus q v u := by
  unfold oplus; ring

theorem oplus_zero_left (q u : R) :
    oplus q 0 u = u := by
  unfold oplus; ring

theorem oplus_zero_right (q u : R) :
    oplus q u 0 = u := by
  unfold oplus; ring

instance instStdCommutativeOplus (q : R) : Std.Commutative (oplus q) :=
  ⟨oplus_comm q⟩

instance instStdAssociativeOplus (q : R) : Std.Associative (oplus q) :=
  ⟨oplus_assoc q⟩

/-- Multiplicative homomorphism shadow `1 + q (u ⊕_q v) = (1 + q u)(1 + q v)`. -/
theorem one_add_mul_oplus (q u v : R) :
    1 + q * oplus q u v = (1 + q * u) * (1 + q * v) := by
  unfold oplus; ring

theorem M_zero_zero (q u : R) :
    M_zero q u 0 = 0 := by
  simp [M_zero]

theorem M_zero_one (q u : R) :
    M_zero q u 1 = u := by
  simp [M_zero]

/-- Exact recursive step `M_zero q u (n + 1) = M_zero q u n ⊕_q u`, valid over every
commutative ring (including zero divisors and `q = 0`). -/
theorem M_zero_succ (q u : R) (n : ℕ) :
    M_zero q u (n + 1) = oplus q (M_zero q u n) u := by
  unfold M_zero oplus
  have hsplit :
      ∑ k ∈ Finset.range (n + 1), (Nat.choose (n + 1) (k + 1) : R) * q ^ k * u ^ (k + 1) =
        ∑ k ∈ Finset.range (n + 1), (Nat.choose n k : R) * q ^ k * u ^ (k + 1) +
        ∑ k ∈ Finset.range (n + 1), (Nat.choose n (k + 1) : R) * q ^ k * u ^ (k + 1) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun k _ => ?_
    rw [Nat.choose_succ_succ, Nat.cast_add]
    ring
  rw [hsplit]
  have h1 :
      ∑ k ∈ Finset.range (n + 1), (Nat.choose n k : R) * q ^ k * u ^ (k + 1) =
        u + q * (∑ k ∈ Finset.range n, (Nat.choose n (k + 1) : R) * q ^ k * u ^ (k + 1)) * u := by
    rw [Finset.sum_range_succ']
    simp only [Nat.choose_zero_right, Nat.cast_one, pow_zero, one_mul, zero_add, pow_one]
    rw [add_comm]
    congr 1
    rw [Finset.mul_sum, Finset.sum_mul]
    refine Finset.sum_congr rfl fun k _ => ?_
    ring
  have h2 :
      ∑ k ∈ Finset.range (n + 1), (Nat.choose n (k + 1) : R) * q ^ k * u ^ (k + 1) =
        ∑ k ∈ Finset.range n, (Nat.choose n (k + 1) : R) * q ^ k * u ^ (k + 1) := by
    rw [Finset.sum_range_succ]
    simp
  rw [h1, h2]
  ring

/-- Polynomial identity `1 + q * M_zero q u n = (1 + q u)^n` in any commutative ring `R`. -/
theorem one_add_mul_M_zero (q u : R) (n : ℕ) :
    1 + q * M_zero q u n = (1 + q * u) ^ n := by
  induction n with
  | zero => simp [M_zero_zero]
  | succ n ih =>
    rw [M_zero_succ, one_add_mul_oplus, ih, pow_succ]

/-- Every ring homomorphism commutes with `oplus`. -/
theorem ringHom_map_oplus (f : R →+* S) (q u v : R) :
    f (oplus q u v) = oplus (f q) (f u) (f v) := by
  simp [oplus, map_add, map_mul]

/-- Every ring homomorphism commutes with `M_zero`. -/
theorem ringHom_map_M_zero (f : R →+* S) (q u : R) (n : ℕ) :
    f (M_zero q u n) = M_zero (f q) (f u) n := by
  unfold M_zero
  rw [map_sum]
  refine Finset.sum_congr rfl fun k _ => ?_
  simp [map_mul, map_pow, map_natCast]

/-- Exact Chinese Remainder Theorem preservation of `oplus` under `ZMod.chineseRemainder`. -/
theorem crt_map_oplus {m n : ℕ} (h : Nat.Coprime m n) (q u v : ZMod (m * n)) :
    ZMod.chineseRemainder h (oplus q u v) =
      oplus (ZMod.chineseRemainder h q) (ZMod.chineseRemainder h u) (ZMod.chineseRemainder h v) :=
  ringHom_map_oplus (ZMod.chineseRemainder h).toRingHom q u v

/-- Exact Chinese Remainder Theorem preservation of `M_zero` under `ZMod.chineseRemainder`. -/
theorem crt_map_M_zero {m n : ℕ} (h : Nat.Coprime m n) (q u : ZMod (m * n)) (k : ℕ) :
    ZMod.chineseRemainder h (M_zero q u k) =
      M_zero (ZMod.chineseRemainder h q) (ZMod.chineseRemainder h u) k :=
  ringHom_map_M_zero (ZMod.chineseRemainder h).toRingHom q u k

/-- Invertibility in the Jacobson circle monoid `(R, ⊕_q)`. -/
def IsOplusUnit (q u : R) : Prop :=
  ∃ v : R, oplus q u v = 0

/-- Exact characterization of `(R, ⊕_q)ˣ`: `u` is `⊕_q`-invertible iff `1 + q u` is a ring unit,
with explicit inverse `v = -u * (1 + q u)⁻¹`. -/
theorem isOplusUnit_iff_isUnit (q u : R) :
    IsOplusUnit q u ↔ IsUnit (1 + q * u) := by
  constructor
  · rintro ⟨v, hv⟩
    refine isUnit_iff_exists_inv.mpr ⟨1 + q * v, ?_⟩
    rw [← one_add_mul_oplus, hv, mul_zero, add_zero]
  · rintro ⟨w, hw⟩
    refine ⟨-u * (w⁻¹ : Rˣ), ?_⟩
    unfold oplus
    have hmul : (1 + q * u) * (w⁻¹ : Rˣ) = 1 := by
      rw [← hw]; exact w.mul_inv
    calc
      u + -u * (w⁻¹ : Rˣ) + q * u * (-u * (w⁻¹ : Rˣ))
          = u - u * ((1 + q * u) * (w⁻¹ : Rˣ)) := by ring
      _ = u - u * 1 := by rw [hmul]
      _ = 0 := by ring

end UniversalRingMonoid

/-! ### 2-Adic Klein-Four Split (`m = 4`), Quadratic `C_8` (`m = 8, q = 4`), and Master Modulus `m = 12` -/

section SmallModuli

/-- At `m = 4, q = 2`, every element of `(ℤ/4ℤ, ⊕_2)` has order dividing `2`
(`u ⊕_2 u = 2u(u + 1) ≡ 0 (mod 4)`), realizing the Klein four-group `V_4`. -/
theorem oplus_two_mod4_self_zero : ∀ u : ZMod 4, oplus (2 : ZMod 4) u u = 0 := by
  decide

/-- Closed form of Strip-2 iteration on the Klein four-group `(ℤ/4ℤ, ⊕_2)`. -/
theorem M_zero_two_mod4 (u : ZMod 4) (n : ℕ) :
    M_zero (2 : ZMod 4) u n = if n % 2 = 0 then 0 else u := by
  induction n with
  | zero => simp [M_zero_zero]
  | succ n ih =>
    rw [M_zero_succ, ih]
    rcases Nat.even_or_odd' n with ⟨k, rfl | rfl⟩
    · have h1 : (2 * k) % 2 = 0 := by omega
      simp [h1, oplus_zero_left]
    · have h2 : (2 * k + 1 + 1) % 2 = 0 := by omega
      simp [h2, oplus_two_mod4_self_zero]

/-- `(ℤ/4ℤ, ⊕_2)` is strictly non-cyclic (`V_4 ≇ C_4`): no element generates all 4 residues. -/
theorem oplus_two_mod4_not_cyclic :
    ¬ ∃ g : ZMod 4, ∀ x : ZMod 4, ∃ n : ℕ, M_zero (2 : ZMod 4) g n = x := by
  rintro ⟨g, hg⟩
  have hex : ∀ g : ZMod 4, ∃ x : ZMod 4, x ≠ 0 ∧ x ≠ g := by decide
  rcases hex g with ⟨x, hx0, hxg⟩
  rcases hg x with ⟨n, hn⟩
  rw [M_zero_two_mod4] at hn
  split_ifs at hn
  · exact hx0 hn.symm
  · exact hxg hn.symm

/-- Exact quadratic group isomorphism `φ_8(n) = M_zero 4 1 n = n + 2 n (n - 1)` in `ℤ/8ℤ`
(`modulo_arithmetic_5d.md` Thm. II.1(6), eq. (II.2)). -/
theorem M_zero_four_mod8_one (n : ℕ) :
    M_zero (4 : ZMod 8) 1 n = (n : ZMod 8) + 2 * (n : ZMod 8) * ((n : ZMod 8) - 1) := by
  induction n with
  | zero => simp [M_zero_zero]
  | succ n ih =>
    rw [M_zero_succ, ih]
    unfold oplus
    push_cast
    have h8 : (8 : ZMod 8) = 0 := by decide
    have hdiff :
        ((n : ZMod 8) + 2 * n * (n - 1) + 1 + 4 * (n + 2 * n * (n - 1)) * 1) -
          (n + 1 + 2 * (n + 1) * (n + 1 - 1)) =
        (8 : ZMod 8) * ((n : ZMod 8) * ((n : ZMod 8) - 1)) := by ring
    rw [h8, zero_mul] at hdiff
    exact sub_eq_zero.mp hdiff

/-- Every residue in `ℤ/8ℤ` is attained by `M_zero 4 1 n` (`0 ≤ n < 8`), showing
`(ℤ/8ℤ, ⊕_4) ≅ C_8` is cyclic of order `8`. -/
theorem M_zero_four_mod8_surj :
    ∀ x : ZMod 8, ∃ n < 8, M_zero (4 : ZMod 8) 1 n = x := by
  intro x
  have h : ∃ n ∈ Finset.range 8,
      ((n : ZMod 8) + 2 * (n : ZMod 8) * ((n : ZMod 8) - 1)) = x := by
    revert x; decide
  rcases h with ⟨n, hn, hx⟩
  exact ⟨n, Finset.mem_range.mp hn, by rw [M_zero_four_mod8_one, hx]⟩

/-- Exact characterization of `(ℤ/mℤ, ⊕_q)ˣ` (`modulo_arithmetic_5d.md` eq. (I.3)):
`u ∈ ℤ/mℤ` is `⊕_q`-invertible iff `gcd((1 + q u).val, m) = 1`. -/
theorem isOplusUnit_zmod_iff {m : ℕ} [NeZero m] (q u : ZMod m) :
    IsOplusUnit q u ↔ Nat.Coprime (1 + q * u).val m := by
  rw [isOplusUnit_iff_isUnit, ← ZMod.isUnit_iff_coprime, ZMod.natCast_zmod_val]

/-- Decidability of `IsOplusUnit` on `ZMod m` via `isOplusUnit_zmod_iff`. -/
instance instDecidableIsOplusUnit {m : ℕ} [NeZero m] (q u : ZMod m) :
    Decidable (IsOplusUnit q u) :=
  decidable_of_iff (Nat.Coprime (1 + q * u).val m) (isOplusUnit_zmod_iff q u).symm

/-- Number of `⊕_q`-invertible elements in `ℤ/12ℤ`, expressed via the coprimality criterion
`gcd((1 + q u).val, 12) = 1`. -/
def mod12UnitCard (q : ZMod 12) : ℕ :=
  (Finset.univ.filter (fun u : ZMod 12 => Nat.Coprime (1 + q * u).val 12)).card

/-- `mod12UnitCard q` equals the exact cardinality of `{u : ZMod 12 | IsOplusUnit q u}`. -/
theorem mod12UnitCard_eq_isOplusUnit_card (q : ZMod 12) :
    mod12UnitCard q = (Finset.univ.filter (fun u : ZMod 12 => IsOplusUnit q u)).card := by
  unfold mod12UnitCard
  congr 1
  ext u
  simp [isOplusUnit_zmod_iff]

/-- Number of `⊕_q`-2-torsion elements `{u ∈ ℤ/12ℤ : u ⊕_q u = 0}` (every such element is
a unit, being its own inverse). -/
def mod12TwoTorsionCard (q : ZMod 12) : ℕ :=
  (Finset.univ.filter (fun u : ZMod 12 => oplus q u u = 0)).card

/-- Exact unit-group cardinalities across all 12 parameters `q ∈ ℤ/12ℤ`
(`modulo_arithmetic_5d.md` Table II.1):
- `q = 0, 6`: `12` units (`C_12` vs. `C_2 × C_6`);
- `q = 2, 4, 8, 10`: `8` units (`C_2^3` vs. `C_4 × C_2`);
- `q = 3, 9`: `6` units (`C_6`);
- `q = 1, 5, 7, 11`: `4` units (`C_2^2`). -/
theorem mod12_unit_card_table :
    mod12UnitCard 0 = 12 ∧
    mod12UnitCard 6 = 12 ∧
    mod12UnitCard 4 = 8 ∧ mod12UnitCard 8 = 8 ∧
    mod12UnitCard 2 = 8 ∧ mod12UnitCard 10 = 8 ∧
    mod12UnitCard 3 = 6 ∧ mod12UnitCard 9 = 6 ∧
    mod12UnitCard 1 = 4 ∧ mod12UnitCard 5 = 4 ∧
    mod12UnitCard 7 = 4 ∧ mod12UnitCard 11 = 4 := by
  decide

/-- The invariant pair `(mod12UnitCard q, mod12TwoTorsionCard q)` cleanly separates all
6 pairwise non-isomorphic unit-group classes on `ℤ/12ℤ`:
`(12, 2)` (`C_12`), `(12, 4)` (`C_2 × C_6`), `(8, 4)` (`C_4 × C_2`), `(8, 8)` (`C_2^3`),
`(6, 2)` (`C_6`), and `(4, 4)` (`C_2^2`). -/
theorem mod12_six_classes_invariants :
    (mod12UnitCard 0, mod12TwoTorsionCard 0) = (12, 2) ∧
    (mod12UnitCard 6, mod12TwoTorsionCard 6) = (12, 4) ∧
    (mod12UnitCard 4, mod12TwoTorsionCard 4) = (8, 4) ∧
    (mod12UnitCard 2, mod12TwoTorsionCard 2) = (8, 8) ∧
    (mod12UnitCard 3, mod12TwoTorsionCard 3) = (6, 2) ∧
    (mod12UnitCard 1, mod12TwoTorsionCard 1) = (4, 4) := by
  have h2 :
      mod12TwoTorsionCard 0 = 2 ∧
      mod12TwoTorsionCard 6 = 4 ∧
      mod12TwoTorsionCard 4 = 4 ∧
      mod12TwoTorsionCard 2 = 8 ∧
      mod12TwoTorsionCard 3 = 2 ∧
      mod12TwoTorsionCard 1 = 4 := by
    decide
  rcases mod12_unit_card_table with ⟨u0, u6, u4, _, u2, _, u3, _, u1, _, _, _⟩
  rcases h2 with ⟨t0, t6, t4, t2, t3, t1⟩
  simp [u0, u6, u4, u2, u3, u1, t0, t6, t4, t2, t3, t1]

end SmallModuli

/-! ## Part 2: Exact `s = -1` Primality Triad (`primes_5d.md` Thm. II.1) -/

section PrimalityTriad

/-- Forward Strip-2 AKS/Frobenius law in any commutative ring of prime characteristic `p`:
`M_zero q u p = q^(p - 1) * u^p`. -/
theorem M_zero_prime_charP {R : Type*} [CommRing R] (p : ℕ) [hp : Fact (Nat.Prime p)] [CharP R p]
    (q u : R) :
    M_zero q u p = q ^ (p - 1) * u ^ p := by
  unfold M_zero
  have hp1 : p - 1 + 1 = p := Nat.sub_add_cancel hp.out.pos
  conv_lhs => rw [← hp1, Finset.sum_range_succ]
  have hzero :
      ∑ k ∈ Finset.range (p - 1),
        (Nat.choose (p - 1 + 1) (k + 1) : R) * q ^ k * u ^ (k + 1) = 0 := by
    refine Finset.sum_eq_zero fun k hk => ?_
    rw [Finset.mem_range] at hk
    rw [hp1]
    have hdvd : p ∣ Nat.choose p (k + 1) :=
      Nat.Prime.dvd_choose_self hp.out (Nat.succ_ne_zero k) (by omega)
    have hcast : (Nat.choose p (k + 1) : R) = 0 :=
      (CharP.cast_eq_zero_iff R p _).mpr hdvd
    simp [hcast]
  rw [hzero, zero_add, hp1, Nat.choose_self, Nat.cast_one, one_mul]

/-- Forward Strip-2 AKS/Frobenius law over `ZMod p` for every prime `p`. -/
theorem M_zero_prime (p : ℕ) [Fact (Nat.Prime p)] (q u : ZMod p) :
    M_zero q u p = q ^ (p - 1) * u ^ p :=
  M_zero_prime_charP p q u

/-- Elementary descending-factorial non-divisibility helper: if `p` is prime, `p ∣ n`,
and `k < p ≤ n`, then `p ∤ (n - 1).descFactorial k`. -/
private lemma prime_not_dvd_descFactorial {p n : ℕ} (hp : Nat.Prime p) (hdvd : p ∣ n) :
    ∀ k, k < p → k < n → ¬ p ∣ (n - 1).descFactorial k := by
  intro k
  induction k with
  | zero =>
    intro _ _
    simp [Nat.descFactorial_zero]
    exact hp.ne_one
  | succ k ih =>
    intro hkp hkn hdiv
    rw [Nat.descFactorial_succ] at hdiv
    rcases hp.dvd_mul.mp hdiv with h1 | h2
    · have hsum : n = (n - 1 - k) + (k + 1) := by omega
      have hdiv' : p ∣ (n - 1 - k) + (k + 1) := hsum ▸ hdvd
      have hpk : p ∣ k + 1 := (Nat.dvd_add_right h1).mp hdiv'
      have hle : p ≤ k + 1 := Nat.le_of_dvd (Nat.succ_pos k) hpk
      omega
    · exact ih (by omega) (by omega) h2

/-- Helper identity `n.descFactorial (k + 1) = n * (n - 1).descFactorial k` for `n ≥ 1`. -/
private lemma descFactorial_succ_left (n k : ℕ) :
    (n + 1).descFactorial (k + 1) = (n + 1) * n.descFactorial k := by
  induction k with
  | zero => simp
  | succ k ih =>
    rw [Nat.descFactorial_succ, ih, Nat.descFactorial_succ]
    have hsub : n + 1 - (k + 1) = n - k := by omega
    rw [hsub]
    ring

/-- Composite converse of Strip-2 AKS/Frobenius (`primes_5d.md` Thm. II.1(2)):
for every composite `n ≥ 2` with smallest prime factor `p = n.minFac`,
`n ∤ Nat.choose n p`, so the `q^(p-1) u^p` coefficient of `M_zero q u n` is nonzero mod `n`. -/
theorem composite_minFac_not_dvd_choose {n : ℕ} (hn : 2 ≤ n) (hnp : ¬ Nat.Prime n) :
    ¬ (n ∣ Nat.choose n n.minFac) := by
  set p := n.minFac
  have hp : p.Prime := Nat.minFac_prime (by omega)
  have hpdvd : p ∣ n := Nat.minFac_dvd n
  have hplt : p < n := by
    have hle : p ≤ n := Nat.le_of_dvd (by omega) hpdvd
    rcases eq_or_lt_of_le hle with hpeq | hlt
    · exact False.elim (hnp (hpeq ▸ hp))
    · exact hlt
  rintro ⟨c, hc⟩
  have hdesc := Nat.descFactorial_eq_factorial_mul_choose n p
  have hp1 : p - 1 + 1 = p := Nat.sub_add_cancel hp.pos
  have hn1 : n - 1 + 1 = n := Nat.sub_add_cancel (by omega)
  have hfac : p.factorial = p * (p - 1).factorial := by
    conv_lhs => rw [← hp1, Nat.factorial_succ, hp1]
  have hdesc_left : n.descFactorial p = n * (n - 1).descFactorial (p - 1) := by
    conv_lhs => rw [← hn1, ← hp1, descFactorial_succ_left, hn1]
  have heq : n * (p * ((p - 1).factorial * c)) = n * (n - 1).descFactorial (p - 1) := by
    calc
      n * (p * ((p - 1).factorial * c))
          = (p * (p - 1).factorial) * (n * c) := by ring
      _ = p.factorial * Nat.choose n p := by rw [← hfac, ← hc]
      _ = n.descFactorial p := hdesc.symm
      _ = n * (n - 1).descFactorial (p - 1) := hdesc_left
  have hcancel : p * ((p - 1).factorial * c) = (n - 1).descFactorial (p - 1) :=
    Nat.eq_of_mul_eq_mul_left (by omega) heq
  have hp_div_desc : p ∣ (n - 1).descFactorial (p - 1) := ⟨(p - 1).factorial * c, hcancel.symm⟩
  exact prime_not_dvd_descFactorial hp hpdvd (p - 1) (by omega) (by omega) hp_div_desc

/-- Exact Strip-2 polynomial primality characterization (`q = 1` slice in `(ℤ/nℤ)[u]`):
for `n ≥ 2`, `n` is prime iff `M_zero 1 X n = X^n` in `Polynomial (ZMod n)`. -/
theorem M_zero_poly_prime_iff {n : ℕ} (hn : 2 ≤ n) :
    Nat.Prime n ↔
      M_zero (1 : Polynomial (ZMod n)) Polynomial.X n = Polynomial.X ^ n := by
  constructor
  · intro hp
    have : Fact (Nat.Prime n) := ⟨hp⟩
    simpa using M_zero_prime_charP (R := Polynomial (ZMod n)) n 1 Polynomial.X
  · intro heq
    by_contra hnp
    set p := n.minFac
    have hp : Nat.Prime p := Nat.minFac_prime (by omega)
    have hplt : p < n := by
      have hle : p ≤ n := Nat.le_of_dvd (by omega) (Nat.minFac_dvd n)
      rcases eq_or_lt_of_le hle with hpeq | hlt
      · exact False.elim (hnp (hpeq ▸ hp))
      · exact hlt
    have hcoeff := congrArg (fun f : Polynomial (ZMod n) => f.coeff p) heq
    rw [Polynomial.coeff_X_pow] at hcoeff
    simp only [ne_of_lt hplt, ↓reduceIte] at hcoeff
    unfold M_zero at hcoeff
    rw [Polynomial.finsetSum_coeff] at hcoeff
    have hsum :
        ∑ k ∈ Finset.range n,
          (((Nat.choose n (k + 1) : Polynomial (ZMod n)) * 1 ^ k * Polynomial.X ^ (k + 1)).coeff p) =
        (Nat.choose n p : ZMod n) := by
      rw [Finset.sum_eq_single (p - 1)]
      · have hp1 : p - 1 + 1 = p := Nat.sub_add_cancel hp.pos
        rw [hp1, one_pow, mul_one, ← Polynomial.C_eq_natCast, Polynomial.coeff_C_mul_X_pow]
        simp
      · intro k _ hk
        have hne : p ≠ k + 1 := by omega
        rw [one_pow, mul_one, ← Polynomial.C_eq_natCast, Polynomial.coeff_C_mul_X_pow]
        simp [hne]
      · intro hnot
        exact False.elim (hnot (Finset.mem_range.mpr (by omega)))
    rw [hsum] at hcoeff
    have hdvd : n ∣ Nat.choose n p := (ZMod.natCast_eq_zero_iff (Nat.choose n p) n).mp hcoeff
    exact composite_minFac_not_dvd_choose hn hnp hdvd

/-- Exact bivariate Strip-2 AKS/Frobenius primality characterization in `(ℤ/nℤ)[q, u]`:
for `n ≥ 2`, `n` is prime iff `M_zero q u n = q^(n - 1) * u^n` in `MvPolynomial (Fin 2) (ZMod n)`. -/
theorem M_zero_mvPoly_prime_iff {n : ℕ} (hn : 2 ≤ n) :
    Nat.Prime n ↔
      M_zero (MvPolynomial.X 0 : MvPolynomial (Fin 2) (ZMod n)) (MvPolynomial.X 1) n =
        (MvPolynomial.X 0) ^ (n - 1) * (MvPolynomial.X 1) ^ n := by
  constructor
  · intro hp
    have : Fact (Nat.Prime n) := ⟨hp⟩
    exact M_zero_prime_charP (R := MvPolynomial (Fin 2) (ZMod n)) n
      (MvPolynomial.X 0) (MvPolynomial.X 1)
  · intro heq
    rw [M_zero_poly_prime_iff hn]
    let eval : MvPolynomial (Fin 2) (ZMod n) →+* Polynomial (ZMod n) :=
      MvPolynomial.eval₂Hom Polynomial.C (fun i => if i = 0 then 1 else Polynomial.X)
    have hmap := congrArg eval heq
    rw [ringHom_map_M_zero] at hmap
    simpa [eval] using hmap

end PrimalityTriad

/-! ## Part 3: Finite Euler-Fold Homomorphism, Strip-1 Group Inverse & Strip-1 Group Wilson -/

section EulerFoldAndWilson

variable {R : Type*} [CommRing R]

/-- Finite list fold of the `s = -1` Strip-1 operation `oplus q`. -/
def foldOplus (q : R) (l : List R) : R :=
  l.foldr (oplus q) 0

/-- Finite `Finset` fold of the commutative associative Strip-1 operation `oplus q`. -/
def finsetFoldOplus {α : Type*} (q : R) (s : Finset α) (f : α → R) : R :=
  s.fold (oplus q) 0 f

/-- Finite list Euler-fold homomorphism: `1 + q * foldOplus q l = ∏_{u ∈ l} (1 + q u)`. -/
theorem one_add_mul_foldOplus (q : R) (l : List R) :
    1 + q * foldOplus q l = (l.map (fun u => 1 + q * u)).prod := by
  induction l with
  | nil => simp [foldOplus]
  | cons a t ih =>
    simp only [foldOplus, List.foldr_cons, List.map_cons, List.prod_cons]
    rw [one_add_mul_oplus, ← ih]
    rfl

/-- Associativity of `foldOplus` under list concatenation. -/
theorem foldOplus_append (q : R) (l₁ l₂ : List R) :
    foldOplus q (l₁ ++ l₂) = oplus q (foldOplus q l₁) (foldOplus q l₂) := by
  induction l₁ with
  | nil => simp [foldOplus, oplus_zero_left]
  | cons a t ih =>
    simp only [foldOplus, List.cons_append, List.foldr_cons] at ih ⊢
    rw [ih, oplus_assoc]

/-- Finite `Finset` Euler-fold homomorphism:
`1 + q * finsetFoldOplus q s f = ∏_{x ∈ s} (1 + q * f x)`. -/
theorem one_add_mul_finsetFoldOplus {α : Type*} [DecidableEq α] (q : R) (s : Finset α) (f : α → R) :
    1 + q * finsetFoldOplus q s f = ∏ x ∈ s, (1 + q * f x) := by
  classical
  induction s using Finset.induction_on with
  | empty => simp [finsetFoldOplus]
  | @insert a s ha ih =>
    rw [finsetFoldOplus, Finset.fold_insert ha, Finset.prod_insert ha, one_add_mul_oplus]
    exact congrArg ((1 + q * f a) * ·) ih

/-- Bridge between `foldOplus` on a duplicate-free list and `finsetFoldOplus` on `l.toFinset`. -/
theorem foldOplus_eq_finsetFoldOplus {R : Type*} [CommRing R] [DecidableEq R]
    (q : R) {l : List R} (hnd : l.Nodup) :
    foldOplus q l = finsetFoldOplus q l.toFinset id := by
  induction l with
  | nil => simp [foldOplus, finsetFoldOplus]
  | cons a t ih =>
    rcases List.nodup_cons.mp hnd with ⟨ha, ht⟩
    have hnot : a ∉ t.toFinset := by simpa using ha
    simp only [foldOplus, List.foldr_cons, List.toFinset_cons]
    rw [finsetFoldOplus, Finset.fold_insert hnot]
    exact congrArg (oplus q a) (ih ht)

/-- Strip-1 Group Wilson multiplicative form (`primes_5d.md` Thm. II.1(4)):
for every prime `p` and unit `q : (ZMod p)ˣ`,
`1 + q * ⨁_{a ∈ (ℤ/pℤ) \ {-q⁻¹}} a = -1`. -/
theorem strip1_group_wilson_mul (p : ℕ) [Fact (Nat.Prime p)] (q : (ZMod p)ˣ) :
    1 + (q : ZMod p) *
      finsetFoldOplus (q : ZMod p) (Finset.univ.erase (-(↑q⁻¹ : ZMod p))) id = -1 := by
  rw [one_add_mul_finsetFoldOplus]
  simp only [id_eq]
  have hbij :
      ∏ a ∈ Finset.univ.erase (-(↑q⁻¹ : ZMod p)), (1 + (q : ZMod p) * a) =
        ∏ u : (ZMod p)ˣ, (u : ZMod p) := by
    refine Finset.prod_bij
      (fun a ha => Units.mk0 (1 + (q : ZMod p) * a) ?_)
      (fun _ _ => Finset.mem_univ _)
      (fun a₁ _ a₂ _ h => ?_)
      (fun u _ => ?_)
      (fun _ _ => rfl)
    · intro h0
      have ha' := Finset.mem_erase.mp ha
      apply ha'.1
      have hmul : (q : ZMod p) * a = -1 := eq_neg_of_add_eq_zero_right h0
      calc
        a = (↑q⁻¹ : ZMod p) * ((q : ZMod p) * a) := by
          rw [← mul_assoc, ← Units.val_mul, inv_mul_cancel, Units.val_one, one_mul]
        _ = (↑q⁻¹ : ZMod p) * (-1) := by rw [hmul]
        _ = -(↑q⁻¹ : ZMod p) := by ring
    · have hval : 1 + (q : ZMod p) * a₁ = 1 + (q : ZMod p) * a₂ := congrArg Units.val h
      have hmul : (q : ZMod p) * a₁ = (q : ZMod p) * a₂ := add_left_cancel hval
      calc
        a₁ = (↑q⁻¹ : ZMod p) * ((q : ZMod p) * a₁) := by
          rw [← mul_assoc, ← Units.val_mul, inv_mul_cancel, Units.val_one, one_mul]
        _ = (↑q⁻¹ : ZMod p) * ((q : ZMod p) * a₂) := by rw [hmul]
        _ = a₂ := by
          rw [← mul_assoc, ← Units.val_mul, inv_mul_cancel, Units.val_one, one_mul]
    · refine ⟨(↑q⁻¹ : ZMod p) * ((u : ZMod p) - 1), ?_, ?_⟩
      · refine Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩
        intro heq
        have hqmul := congrArg ((q : ZMod p) * ·) heq
        have hqinv : (q : ZMod p) * (↑q⁻¹ : ZMod p) = 1 := by
          rw [← Units.val_mul, mul_inv_cancel, Units.val_one]
        have hu0 : (u : ZMod p) = 0 := by
          have : (u : ZMod p) - 1 = -1 := by
            calc
              (u : ZMod p) - 1
                  = ((q : ZMod p) * (↑q⁻¹ : ZMod p)) * ((u : ZMod p) - 1) := by
                    rw [hqinv, one_mul]
              _ = (q : ZMod p) * ((↑q⁻¹ : ZMod p) * ((u : ZMod p) - 1)) := by ring
              _ = (q : ZMod p) * (-(↑q⁻¹ : ZMod p)) := hqmul
              _ = -((q : ZMod p) * (↑q⁻¹ : ZMod p)) := by ring
              _ = -1 := by rw [hqinv]
          exact sub_eq_neg_self.mp this
        exact u.ne_zero hu0
      · apply Units.ext
        dsimp
        have hqinv : (q : ZMod p) * (↑q⁻¹ : ZMod p) = 1 := by
          rw [← Units.val_mul, mul_inv_cancel, Units.val_one]
        calc
          1 + (q : ZMod p) * ((↑q⁻¹ : ZMod p) * ((u : ZMod p) - 1))
              = 1 + ((q : ZMod p) * (↑q⁻¹ : ZMod p)) * ((u : ZMod p) - 1) := by ring
          _ = 1 + 1 * ((u : ZMod p) - 1) := by rw [hqinv]
          _ = (u : ZMod p) := by ring
  rw [hbij]
  simp_rw [← Units.coeHom_apply, ← map_prod (Units.coeHom (ZMod p)),
    FiniteField.prod_univ_units_id_eq_neg_one, Units.coeHom_apply, Units.val_neg, Units.val_one]

/-- Strip-1 Group Wilson Identity (`primes_5d.md` Thm. II.1(4)):
for every prime `p` and `q : (ZMod p)ˣ`,
`⨁_{a ∈ (ℤ/pℤ) \ {-q⁻¹}} a = -2 q⁻¹`. -/
theorem strip1_group_wilson (p : ℕ) [Fact (Nat.Prime p)] (q : (ZMod p)ˣ) :
    finsetFoldOplus (q : ZMod p) (Finset.univ.erase (-(↑q⁻¹ : ZMod p))) id =
      -2 * (↑q⁻¹ : ZMod p) := by
  have h := strip1_group_wilson_mul p q
  have hmul : (q : ZMod p) *
      finsetFoldOplus (q : ZMod p) (Finset.univ.erase (-(↑q⁻¹ : ZMod p))) id = -2 := by
    linear_combination h
  have hqinv : (↑q⁻¹ : ZMod p) * (q : ZMod p) = 1 := by
    rw [← Units.val_mul, inv_mul_cancel, Units.val_one]
  calc
    finsetFoldOplus (q : ZMod p) (Finset.univ.erase (-(↑q⁻¹ : ZMod p))) id
        = ((↑q⁻¹ : ZMod p) * (q : ZMod p)) *
            finsetFoldOplus (q : ZMod p) (Finset.univ.erase (-(↑q⁻¹ : ZMod p))) id := by
          rw [hqinv, one_mul]
    _ = (↑q⁻¹ : ZMod p) * ((q : ZMod p) *
          finsetFoldOplus (q : ZMod p) (Finset.univ.erase (-(↑q⁻¹ : ZMod p))) id) := by ring
    _ = (↑q⁻¹ : ZMod p) * (-2) := by rw [hmul]
    _ = -2 * (↑q⁻¹ : ZMod p) := by ring

/-- Exact Strip-1 Group Wilson Primality Characterization (`primes_5d.md` Thm. II.1(4)):
for every `n ≥ 2` and every unit `q : (ZMod n)ˣ`,
`⨁_{a ∈ (ℤ/nℤ) \ {-q⁻¹}} a = -2 q⁻¹ ↔ Nat.Prime n`. -/
theorem strip1_group_wilson_prime_iff {n : ℕ} [NeZero n] (hn : 2 ≤ n) (q : (ZMod n)ˣ) :
    finsetFoldOplus (q : ZMod n) (Finset.univ.erase (-(↑q⁻¹ : ZMod n))) id =
      -2 * (↑q⁻¹ : ZMod n) ↔ Nat.Prime n := by
  have hqinv : (q : ZMod n) * (↑q⁻¹ : ZMod n) = 1 := by
    rw [← Units.val_mul, mul_inv_cancel, Units.val_one]
  have hinvq : (↑q⁻¹ : ZMod n) * (q : ZMod n) = 1 := by
    rw [← Units.val_mul, inv_mul_cancel, Units.val_one]
  have hfold_fac :
      1 + (q : ZMod n) *
        finsetFoldOplus (q : ZMod n) (Finset.univ.erase (-(↑q⁻¹ : ZMod n))) id =
      ((Nat.factorial (n - 1) : ℕ) : ZMod n) := by
    rw [one_add_mul_finsetFoldOplus]
    simp only [id_eq]
    have hbij1 :
        ∏ a ∈ Finset.univ.erase (-(↑q⁻¹ : ZMod n)), (1 + (q : ZMod n) * a) =
          ∏ b ∈ Finset.univ.erase (0 : ZMod n), b := by
      refine Finset.prod_bij
        (fun a _ => 1 + (q : ZMod n) * a)
        (fun a ha => Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩)
        (fun a₁ _ a₂ _ h => ?_)
        (fun b hb => ⟨(↑q⁻¹ : ZMod n) * (b - 1), ?_, ?_⟩)
        (fun _ _ => rfl)
      · intro h0
        apply (Finset.mem_erase.mp ha).1
        have hmul : (q : ZMod n) * a = -1 := eq_neg_of_add_eq_zero_right h0
        calc
          a = ((↑q⁻¹ : ZMod n) * (q : ZMod n)) * a := by rw [hinvq, one_mul]
          _ = (↑q⁻¹ : ZMod n) * ((q : ZMod n) * a) := by ring
          _ = (↑q⁻¹ : ZMod n) * (-1) := by rw [hmul]
          _ = -(↑q⁻¹ : ZMod n) := by ring
      · have hmul : (q : ZMod n) * a₁ = (q : ZMod n) * a₂ := add_left_cancel h
        calc
          a₁ = ((↑q⁻¹ : ZMod n) * (q : ZMod n)) * a₁ := by rw [hinvq, one_mul]
          _ = (↑q⁻¹ : ZMod n) * ((q : ZMod n) * a₁) := by ring
          _ = (↑q⁻¹ : ZMod n) * ((q : ZMod n) * a₂) := by rw [hmul]
          _ = ((↑q⁻¹ : ZMod n) * (q : ZMod n)) * a₂ := by ring
          _ = a₂ := by rw [hinvq, one_mul]
      · refine Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩
        intro heq
        apply (Finset.mem_erase.mp hb).1
        have hqmul := congrArg ((q : ZMod n) * ·) heq
        have hb1 : b - 1 = -1 := by
          calc
            b - 1 = ((q : ZMod n) * (↑q⁻¹ : ZMod n)) * (b - 1) := by rw [hqinv, one_mul]
            _ = (q : ZMod n) * ((↑q⁻¹ : ZMod n) * (b - 1)) := by ring
            _ = (q : ZMod n) * (-(↑q⁻¹ : ZMod n)) := hqmul
            _ = -((q : ZMod n) * (↑q⁻¹ : ZMod n)) := by ring
            _ = -1 := by rw [hqinv]
        exact sub_eq_neg_self.mp hb1
      · calc
          1 + (q : ZMod n) * ((↑q⁻¹ : ZMod n) * (b - 1))
              = 1 + ((q : ZMod n) * (↑q⁻¹ : ZMod n)) * (b - 1) := by ring
          _ = 1 + 1 * (b - 1) := by rw [hqinv]
          _ = b := by ring
    have hbij2 :
        ∏ b ∈ Finset.univ.erase (0 : ZMod n), b =
          ∏ x ∈ Finset.Ico 1 n, (x : ZMod n) := by
      refine Finset.prod_bij
        (fun b _ => b.val)
        (fun b hb => Finset.mem_Ico.mpr ⟨?_, ZMod.val_lt b⟩)
        (fun b₁ _ b₂ _ h => ZMod.val_injective n h)
        (fun x hx => ⟨(x : ZMod n), ?_, ?_⟩)
        (fun b _ => (ZMod.natCast_zmod_val b).symm)
      · exact Nat.pos_of_ne_zero fun h0 => (Finset.mem_erase.mp hb).1
          (ZMod.val_injective n (h0.trans (ZMod.val_zero).symm))
      · refine Finset.mem_erase.mpr ⟨?_, Finset.mem_univ _⟩
        intro h0
        have hx' := Finset.mem_Ico.mp hx
        have hval := congrArg ZMod.val h0
        rw [ZMod.val_natCast_of_lt hx'.2, ZMod.val_zero] at hval
        omega
      · exact ZMod.val_natCast_of_lt (Finset.mem_Ico.mp hx).2
    have hfac :
        ∏ x ∈ Finset.Ico 1 n, (x : ZMod n) = ((Nat.factorial (n - 1) : ℕ) : ZMod n) := by
      have hn1 : (n - 1).succ = n := by omega
      rw [← Nat.cast_prod]
      congr 1
      conv_lhs => rw [← hn1]
      exact Finset.prod_Ico_id_eq_factorial (n - 1)
    rw [hbij1, hbij2, hfac]
  rw [Nat.prime_iff_fac_equiv_neg_one (by omega : n ≠ 1), ← hfold_fac]
  constructor
  · intro h
    rw [h]
    calc
      1 + (q : ZMod n) * (-2 * (↑q⁻¹ : ZMod n))
          = 1 - 2 * ((q : ZMod n) * (↑q⁻¹ : ZMod n)) := by ring
      _ = 1 - 2 * 1 := by rw [hqinv]
      _ = -1 := by ring
  · intro h
    have hmul : (q : ZMod n) *
        finsetFoldOplus (q : ZMod n) (Finset.univ.erase (-(↑q⁻¹ : ZMod n))) id = -2 := by
      linear_combination h
    calc
      finsetFoldOplus (q : ZMod n) (Finset.univ.erase (-(↑q⁻¹ : ZMod n))) id
          = ((↑q⁻¹ : ZMod n) * (q : ZMod n)) *
              finsetFoldOplus (q : ZMod n) (Finset.univ.erase (-(↑q⁻¹ : ZMod n))) id := by
            rw [hinvq, one_mul]
      _ = (↑q⁻¹ : ZMod n) * ((q : ZMod n) *
            finsetFoldOplus (q : ZMod n) (Finset.univ.erase (-(↑q⁻¹ : ZMod n))) id) := by ring
      _ = (↑q⁻¹ : ZMod n) * (-2) := by rw [hmul]
      _ = -2 * (↑q⁻¹ : ZMod n) := by ring

end EulerFoldAndWilson

section EulerProductFactors

variable {K : Type*} [Field K]

/-- Euler-factor identity for the `ζ(z)⁻¹`-side summand `u = -1 / (q x)`:
`1 + q u = 1 - x⁻¹`. -/
theorem eulerFactor_one_add_u {q x : K} (hq : q ≠ 0) :
    1 + q * (-(1 / (q * x))) = 1 - x⁻¹ := by
  by_cases hx : x = 0
  · subst hx; simp
  · field_simp
    ring

/-- Euler-factor identity for the `ζ(z)`-side summand `v = 1 / (q (x - 1))`:
`1 + q v = (1 - x⁻¹)⁻¹`. -/
theorem eulerFactor_one_add_v {q x : K} (hq : q ≠ 0) (hx : x ≠ 0) (hx1 : x ≠ 1) :
    1 + q * (1 / (q * (x - 1))) = (1 - x⁻¹)⁻¹ := by
  have hx1' : x - 1 ≠ 0 := sub_ne_zero.mpr hx1
  field_simp
  ring

/-- Exact Strip-1 group inverse between Euler-product summands (`primes_5d.md` Thm. I.1(1)):
`(-1 / (q x)) ⊕_q (1 / (q (x - 1))) = 0`. -/
theorem eulerFactor_oplus_eq_zero {q x : K} (hq : q ≠ 0) (hx : x ≠ 0) (hx1 : x ≠ 1) :
    oplus q (-(1 / (q * x))) (1 / (q * (x - 1))) = 0 := by
  have hx1' : x - 1 ≠ 0 := sub_ne_zero.mpr hx1
  unfold oplus
  field_simp
  ring

/-- Global Strip-1 group inversion for finite Euler folds (`primes_5d.md` Thm. I.1(1)):
for any finite list `xs` with `x ≠ 0, x ≠ 1`, the `ζ⁻¹`-fold and `ζ`-fold are exact
`⊕_q`-inverses. -/
theorem eulerFold_oplus_inverse {q : K} (hq : q ≠ 0) (xs : List K)
    (hxs : ∀ x ∈ xs, x ≠ 0 ∧ x ≠ 1) :
    oplus q (foldOplus q (xs.map fun x => -(1 / (q * x))))
            (foldOplus q (xs.map fun x => 1 / (q * (x - 1)))) = 0 := by
  have h1 :
      1 + q * oplus q (foldOplus q (xs.map fun x => -(1 / (q * x))))
                      (foldOplus q (xs.map fun x => 1 / (q * (x - 1)))) = 1 := by
    rw [one_add_mul_oplus, one_add_mul_foldOplus, one_add_mul_foldOplus]
    induction xs with
    | nil => simp
    | cons x t ih =>
      have ⟨hx0, hx1⟩ := hxs x (by simp)
      have ht : ∀ y ∈ t, y ≠ 0 ∧ y ≠ 1 := fun y hy => hxs y (by simp [hy])
      simp only [List.map_cons, List.prod_cons]
      rw [eulerFactor_one_add_u hq, eulerFactor_one_add_v hq hx0 hx1]
      have hne : (1 : K) - x⁻¹ ≠ 0 := by
        intro h0
        have : x⁻¹ = 1 := (sub_eq_zero.mp h0).symm
        exact hx1 (inv_eq_one.mp this)
      calc
        ((1 - x⁻¹) * ((t.map fun x => -(1 / (q * x))).map fun u => 1 + q * u).prod) *
            ((1 - x⁻¹)⁻¹ * ((t.map fun x => 1 / (q * (x - 1))).map fun u => 1 + q * u).prod)
            = ((1 - x⁻¹) * (1 - x⁻¹)⁻¹) *
                ((((t.map fun x => -(1 / (q * x))).map fun u => 1 + q * u).prod) *
                 (((t.map fun x => 1 / (q * (x - 1))).map fun u => 1 + q * u).prod)) := by ring
        _ = 1 * 1 := by rw [mul_inv_cancel₀ hne, ih ht]
        _ = 1 := one_mul 1
  have hq0 : q * oplus q (foldOplus q (xs.map fun x => -(1 / (q * x))))
                         (foldOplus q (xs.map fun x => 1 / (q * (x - 1)))) = 0 := by
    linear_combination h1
  exact (mul_eq_zero.mp hq0).resolve_left hq

end EulerProductFactors

/-! ## Part 4: Exact `q`-Free Dual-Channel Leakage Identity (`transcendental_operations_forcing_5d.md` Thm. II.2) -/

section DualChannelLeakage

variable {K : Type*} [Field K]

/-- Individual-channel Möbius inversion (`transcendental_operations_forcing_5d.md` Thm. II.2(1)):
from `da = u ((1 - q) a + q) / (a ((1 - q) u + q))`, solving for `a` yields
`a = q u / (((1 - q) u + q) da - (1 - q) u)`. -/
theorem dualChannel_mobius_inversion {q u a da : K}
    (ha : a ≠ 0) (hden : (1 - q) * u + q ≠ 0)
    (hda : da = u * ((1 - q) * a + q) / (a * ((1 - q) * u + q)))
    (hinv : ((1 - q) * u + q) * da - (1 - q) * u ≠ 0) :
    a = q * u / (((1 - q) * u + q) * da - (1 - q) * u) := by
  rw [eq_div_iff hinv]
  have hmul : a * ((1 - q) * u + q) * da = u * ((1 - q) * a + q) := by
    rw [hda]
    field_simp
  linear_combination hmul

/-- Exact `u`-free tangent ratio (`transcendental_operations_forcing_5d.md` Thm. II.2(2)):
`da / db = (b ((1 - q) a + q)) / (a ((1 - q) b + q))`. -/
theorem dualChannel_ratio_u_free {q u a b da db : K}
    (ha : a ≠ 0) (hb : b ≠ 0) (hu : u ≠ 0) (hden : (1 - q) * u + q ≠ 0)
    (hbq : (1 - q) * b + q ≠ 0)
    (hda : da = u * ((1 - q) * a + q) / (a * ((1 - q) * u + q)))
    (hdb : db = u * ((1 - q) * b + q) / (b * ((1 - q) * u + q))) :
    da / db = (b * ((1 - q) * a + q)) / (a * ((1 - q) * b + q)) := by
  set D := (1 - q) * u + q
  rw [hda, hdb]
  field_simp

/-- Exact `q`-free dual-channel leakage identity (`transcendental_operations_forcing_5d.md`
Thm. II.2(2), eq. (II.5)): eliminating `q` between `da` and `db` yields the universal
rank-independent polynomial relation
`(da - db) a b - u (da - 1) a + u (db - 1) b = 0`. -/
theorem dualChannel_qFree_leakage {q u a b da db : K}
    (ha : a ≠ 0) (hb : b ≠ 0) (hden : (1 - q) * u + q ≠ 0)
    (hda : da = u * ((1 - q) * a + q) / (a * ((1 - q) * u + q)))
    (hdb : db = u * ((1 - q) * b + q) / (b * ((1 - q) * u + q))) :
    (da - db) * a * b - u * (da - 1) * a + u * (db - 1) * b = 0 := by
  set D := (1 - q) * u + q
  rw [hda, hdb]
  field_simp
  dsimp only [D]
  ring

/-- Companion `s = -1` `q`-free dual-channel leakage identity: from `da = 1 + q b` and
`db = 1 + q a`, eliminating `q` yields `a (da - 1) = b (db - 1)`. -/
theorem dualChannel_sNegOne_qFree_leakage {R : Type*} [CommRing R] {q a b da db : R}
    (hda : da = 1 + q * b) (hdb : db = 1 + q * a) :
    a * (da - 1) = b * (db - 1) := by
  rw [hda, hdb]
  ring

end DualChannelLeakage

end Hyperops.Groups.ModuloPrimes5D
