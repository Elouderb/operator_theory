/-
# Rank-q modulo: floor form = transported form, and wobble-independence

Informal source: `claudes_corner/notes/opgroups2/rank_modulo.md` §1.

For a bijection `L : X ≃ ℝ` (Construction A: `X = (0,∞)`, `L = Φ_q`) put
* `tadd a b = L⁻¹(L a + L b)`            (strip 1, `A_q`),
* `tsub a b = L⁻¹(L a - L b)`            (its inverse, `⊖`),
* `smul n t = L⁻¹(t · L n)`              (strip 2, `M_q(n,t)`, the `⊗`),
* `tdiv a n = L a / L n`                 (the strip-2 logarithm, `⊘`),
* `tmod n a = L⁻¹(L a - ⌊L a / L n⌋ · L n)` (the transported remainder).

Results:
* `floor_form_eq_tmod`: `a ⊖ (n ⊗ ⌊a ⊘ n⌋) = tmod n a` (definitional once unfolded);
* `tmod_range`: `0 ≤ L (tmod n a) < L n` when `0 < L n` (fundamental domain `[e, n)`);
* `tmod_tadd`: the remainder is compatible with `tadd` (a homomorphism to the quotient);
* `tmod_tadd_smul`: `tmod` is invariant under `A`-translation by integer multiples of `n`;
* `iterate_tadd_eq_smul`: the `k`-fold `A`-iterate of `n` is `smul n k`, so `⊗` at integer
  scalars is forced by the recursion;
* `floor_wobble_indep`: if `f : ℝ → ℝ` is strictly monotone and agrees with `t ↦ t · L n` at
  every integer (any second-strip continuation, wobble included, in `L`-coordinates), then the
  floor of the `f`-preimage of `L a` is `⌊L a / L n⌋`. So the floor-based modulo does not see
  the wobble.
-/
import Mathlib

namespace Hyperops.Groups.RankModulo

variable {X : Type*} (L : X ≃ ℝ)

/-- Transported addition (strip 1). -/
def tadd (a b : X) : X := L.symm (L a + L b)

/-- Transported subtraction `⊖`. -/
def tsub (a b : X) : X := L.symm (L a - L b)

/-- Strip-2 scalar action `n ⊗ t = L⁻¹(t · L n)`. -/
def smul (n : X) (t : ℝ) : X := L.symm (t * L n)

/-- Strip-2 logarithm `a ⊘ n = L a / L n`. -/
noncomputable def tdiv (a n : X) : ℝ := L a / L n

/-- Transported remainder. -/
noncomputable def tmod (n a : X) : X := L.symm (L a - (⌊L a / L n⌋ : ℝ) * L n)

/-- The floor-based definition with matched strips equals the transported one. -/
theorem floor_form_eq_tmod (n a : X) :
    tsub L a (smul L n (⌊tdiv L a n⌋ : ℝ)) = tmod L n a := by
  simp [tsub, smul, tdiv, tmod]

/-- Helper: `x - ⌊x/c⌋ c = c · fract (x/c)` for `c ≠ 0`. -/
lemma sub_floor_mul (x c : ℝ) (hc : c ≠ 0) :
    x - (⌊x / c⌋ : ℝ) * c = c * Int.fract (x / c) := by
  rw [Int.fract]
  field_simp

@[simp] lemma apply_tmod (n a : X) :
    L (tmod L n a) = L a - (⌊L a / L n⌋ : ℝ) * L n := by
  simp [tmod]

/-- The remainder lies in the fundamental domain `[0, L n)` in `L`-coordinates. -/
theorem tmod_range (n a : X) (hn : 0 < L n) :
    0 ≤ L (tmod L n a) ∧ L (tmod L n a) < L n := by
  rw [apply_tmod, sub_floor_mul _ _ hn.ne']
  refine ⟨mul_nonneg hn.le (Int.fract_nonneg _), ?_⟩
  calc L n * Int.fract (L a / L n) < L n * 1 :=
        mul_lt_mul_of_pos_left (Int.fract_lt_one _) hn
    _ = L n := mul_one _

/-- Invariance of `x ↦ x - ⌊x/c⌋ c` under shifts by integer multiples of `c`. -/
lemma red_shift (x c : ℝ) (m : ℤ) (hc : c ≠ 0) :
    (x + m * c) - (⌊(x + m * c) / c⌋ : ℝ) * c = x - (⌊x / c⌋ : ℝ) * c := by
  rw [sub_floor_mul _ _ hc, sub_floor_mul _ _ hc]
  congr 1
  have : (x + m * c) / c = x / c + m := by field_simp
  rw [this, Int.fract_add_intCast]

/-- `tmod` is invariant under `A`-translation by `n ⊗ m`, `m ∈ ℤ`. -/
theorem tmod_tadd_smul (n a : X) (m : ℤ) (hn : L n ≠ 0) :
    tmod L n (tadd L a (smul L n m)) = tmod L n a := by
  apply L.injective
  simp only [apply_tmod, tadd, smul, Equiv.apply_symm_apply]
  have := red_shift (L a) (L n) m hn
  simpa [mul_comm] using this

/-- Compatibility with the transported law: reduction is a homomorphism to the quotient. -/
theorem tmod_tadd (n a b : X) (hn : L n ≠ 0) :
    tmod L n (tadd L a b) = tmod L n (tadd L (tmod L n a) (tmod L n b)) := by
  apply L.injective
  simp only [apply_tmod, tadd, Equiv.apply_symm_apply]
  set c := L n
  set k : ℤ := ⌊L a / c⌋
  set l : ℤ := ⌊L b / c⌋
  have h := red_shift (L a - (k : ℝ) * c + (L b - (l : ℝ) * c)) c (k + l) hn
  have e : L a - (k : ℝ) * c + (L b - (l : ℝ) * c) + ((k + l : ℤ) : ℝ) * c = L a + L b := by
    push_cast; ring
  rw [e] at h
  exact h

/-- The `k`-fold `A`-iterate of `n` starting from the identity `L⁻¹ 0` is `n ⊗ k`. -/
theorem iterate_tadd_eq_smul (n : X) (k : ℕ) :
    (tadd L n)^[k] (L.symm 0) = smul L n k := by
  induction k with
  | zero => simp [smul]
  | succ k ih =>
    rw [Function.iterate_succ_apply', ih]
    apply L.injective
    simp [tadd, smul]
    ring

/-- Wobble-independence of the floor: a strictly monotone `f` agreeing with `t ↦ t · L n` at
the integers (`0 < L n`) has `⌊t⌋ = ⌊L a / L n⌋` whenever `f t = L a`. -/
theorem floor_wobble_indep (n a : X) (hn : 0 < L n) (f : ℝ → ℝ) (hf : StrictMono f)
    (hint : ∀ k : ℤ, f k = k * L n) (t : ℝ) (ht : f t = L a) :
    ⌊t⌋ = ⌊L a / L n⌋ := by
  symm
  rw [Int.floor_eq_iff]
  have h1 : f ⌊t⌋ ≤ f t := hf.monotone (Int.floor_le t)
  have h2 : f t < f (⌊t⌋ + 1 : ℤ) := by
    apply hf
    push_cast
    exact Int.lt_floor_add_one t
  rw [hint, ht] at h1
  rw [hint, ht] at h2
  push_cast at h2
  constructor
  · rw [le_div_iff₀ hn]; exact h1
  · rw [div_lt_iff₀ hn]; exact h2

end Hyperops.Groups.RankModulo
