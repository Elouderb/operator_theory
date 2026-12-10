/-
# The rank inverse of Construction A as the slope of a relation

Informal source: `D:\claudes_corner\notes\opgroups2\rank_inverse.md` §1–§2.

Because `Φ_q = (1-q)·id + q·log` is affine in `q`, a relation `Σ nᵢ Φ_q(xᵢ) = 0` reads
`(1-q)·P + q·Q = 0` with `P = Σ nᵢ xᵢ`, `Q = Σ nᵢ log xᵢ`.  Hence:

* `rank_eq_iff`        : off `P = Q` the relation holds at exactly `q = P/(P-Q)`;
* `rank_unique`        : two distinct ranks force the degenerate relation `P = Q = 0`;
* `rank_mem_Ioo_iff`   : that `q` is admissible (`0<q<1`) iff `P*Q < 0` (the sandwich);
* `P_div_rank`         : `P/q = P - Q`, so `P/q` is additive in the relation;
* `rank_harmonic`      : the rank of a sum of two relations is the `P`-weighted harmonic
                         mean of their ranks;
* `generator_kills`    : the generator `Q·x - P·log x` annihilates the relation
                         (the "rank-generator" of a relation);
* `A_eq_iff`, `M_eq_iff`: for Construction A the strip-1 / strip-2 ternary relations
                         `a[1+q]b = c`, `a[2+q]b = c` are exactly these linear conditions;
* `A_eq_two_ranks`     : if `a[1+q]b = c` at two distinct admissible ranks then
                         `a + b = c` and `a*b = c` (the degeneracy locus).
-/
import Hyperops.ConstructionA

namespace Hyperops.Groups.RankInverse

open Hyperops

/-- The affine relation `(1-q) P + q Q`. -/
def rel (q P Q : ℝ) : ℝ := (1 - q) * P + q * Q

theorem rel_eq_iff {q P Q : ℝ} (h : P ≠ Q) : rel q P Q = 0 ↔ q = P / (P - Q) := by
  have hd : P - Q ≠ 0 := sub_ne_zero.mpr h
  unfold rel
  constructor
  · intro h0
    field_simp
    linarith
  · intro h0
    rw [h0]
    field_simp
    ring

/-- Off the diagonal `P = Q` the relation holds at exactly one rank. -/
theorem rank_eq_iff {q P Q : ℝ} (h : P ≠ Q) : rel q P Q = 0 ↔ q = P / (P - Q) :=
  rel_eq_iff h

/-- Two distinct ranks force the degenerate relation. -/
theorem rank_unique {q q' P Q : ℝ} (hq : q ≠ q') (h1 : rel q P Q = 0) (h2 : rel q' P Q = 0) :
    P = 0 ∧ Q = 0 := by
  unfold rel at h1 h2
  have hsub : (q - q') * (Q - P) = 0 := by linarith
  have hQP : Q - P = 0 := by
    rcases mul_eq_zero.mp hsub with h | h
    · exact absurd (sub_eq_zero.mp h) hq
    · exact h
  have hQ : Q = P := by linarith
  subst hQ
  have : Q = 0 := by nlinarith
  exact ⟨this, this⟩

/-- Admissibility of the rational rank is the sign condition `P Q < 0`. -/
theorem rank_mem_Ioo_iff {P Q : ℝ} (h : P ≠ Q) :
    (0 < P / (P - Q) ∧ P / (P - Q) < 1) ↔ P * Q < 0 := by
  rcases lt_or_gt_of_ne (sub_ne_zero.mpr h) with hd | hd
  · -- P - Q < 0
    constructor
    · rintro ⟨h0, h1⟩
      have hP : P < 0 := by
        by_contra hc
        push Not at hc
        have : P / (P - Q) ≤ 0 := div_nonpos_of_nonneg_of_nonpos hc hd.le
        linarith
      have h1' : P > P - Q := by
        have := (div_lt_one_of_neg hd).mp h1
        linarith
      nlinarith
    · intro hPQ
      have hP : P < 0 := by
        by_contra hc
        push Not at hc
        rcases eq_or_lt_of_le hc with h0 | h0
        · rw [← h0] at hPQ; simp at hPQ
        · have : Q < 0 := by nlinarith
          linarith
      have hQ : 0 < Q := by nlinarith
      exact ⟨div_pos_of_neg_of_neg hP hd, (div_lt_one_of_neg hd).mpr (by linarith)⟩
  · -- P - Q > 0
    constructor
    · rintro ⟨h0, h1⟩
      have hP : 0 < P := by
        by_contra hc
        push Not at hc
        have : P / (P - Q) ≤ 0 := div_nonpos_of_nonpos_of_nonneg hc hd.le
        linarith
      have h1' : P < P - Q := (div_lt_one hd).mp h1
      nlinarith
    · intro hPQ
      have hP : 0 < P := by
        by_contra hc
        push Not at hc
        rcases eq_or_lt_of_le hc with h0 | h0
        · rw [h0] at hPQ; simp at hPQ
        · have : 0 < Q := by nlinarith
          linarith
      have hQ : Q < 0 := by nlinarith
      exact ⟨div_pos hP hd, (div_lt_one hd).mpr (by linarith)⟩

/-- `P / q = P - Q` on the relation: the quantity `P/q` is additive. -/
theorem P_div_rank {q P Q : ℝ} (hq : q ≠ 0) (h : rel q P Q = 0) : P / q = P - Q := by
  unfold rel at h
  field_simp
  linarith

/-- **Harmonic composition law.** If relation 1 holds at rank `q₁` and relation 2 at rank `q₂`,
the summed relation holds at the rank `q` with `(P₁+P₂)/q = P₁/q₁ + P₂/q₂`. -/
theorem rank_harmonic {q₁ q₂ P₁ Q₁ P₂ Q₂ : ℝ} (hq₁ : q₁ ≠ 0) (hq₂ : q₂ ≠ 0)
    (h₁ : rel q₁ P₁ Q₁ = 0) (h₂ : rel q₂ P₂ Q₂ = 0) (hD : P₁ / q₁ + P₂ / q₂ ≠ 0) :
    rel ((P₁ + P₂) / (P₁ / q₁ + P₂ / q₂)) (P₁ + P₂) (Q₁ + Q₂) = 0 := by
  have e₁ := P_div_rank hq₁ h₁
  have e₂ := P_div_rank hq₂ h₂
  rw [e₁, e₂] at hD ⊢
  unfold rel
  field_simp
  ring

/-- The rank-generator `Q·x - P·log x` of a finite relation annihilates it. -/
theorem generator_kills {ι : Type*} (s : Finset ι) (n x : ι → ℝ) :
    let P := ∑ i ∈ s, n i * x i
    let Q := ∑ i ∈ s, n i * Real.log (x i)
    ∑ i ∈ s, n i * (Q * x i - P * Real.log (x i)) = 0 := by
  intro P Q
  have : ∑ i ∈ s, n i * (Q * x i - P * Real.log (x i))
      = Q * (∑ i ∈ s, n i * x i) - P * (∑ i ∈ s, n i * Real.log (x i)) := by
    rw [Finset.mul_sum, Finset.mul_sum, ← Finset.sum_sub_distrib]
    refine Finset.sum_congr rfl (fun i _ => by ring)
  rw [this]
  ring

/-- Strip 1: `a[1+q]b = c` is the linear relation with `P = a+b-c`, `Q = log a + log b - log c`. -/
theorem A_eq_iff {q a b c : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) :
    A q a b = c ↔ rel q (a + b - c) (Real.log a + Real.log b - Real.log c) = 0 := by
  have key : Φ q c = Φ q a + Φ q b ↔ rel q (a + b - c) (Real.log a + Real.log b - Real.log c) = 0 := by
    unfold rel Φ
    constructor <;> intro h <;> linarith
  rw [← key]
  constructor
  · intro h; rw [← h, Φ_A hq hq1 ha hb]
  · intro h
    have hA := Φ_A hq hq1 ha hb
    exact Φ_injOn q hq.le hq1.le (A_pos hq hq1 ha hb) hc (by rw [hA, h])

/-- Strip 2: `a[2+q]b = c` is the linear relation with `P = a b - c`, `Q = b log a - log c`. -/
theorem M_eq_iff {q a b c : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hc : 0 < c) :
    M q a b = c ↔ rel q (a * b - c) (b * Real.log a - Real.log c) = 0 := by
  have key : Φ q c = b * Φ q a ↔ rel q (a * b - c) (b * Real.log a - Real.log c) = 0 := by
    unfold rel Φ
    constructor <;> intro h <;> linarith
  rw [← key]
  constructor
  · intro h; rw [← h, Φ_M hq hq1 ha]
  · intro h
    have hM := Φ_M (b := b) hq hq1 ha
    exact Φ_injOn q hq.le hq1.le (M_pos hq hq1 ha) hc (by rw [hM, h])

/-- The rational rank inverse on strip 1. -/
theorem A_rank_inverse {q a b c : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b)
    (hc : 0 < c) (hPQ : a + b - c ≠ Real.log a + Real.log b - Real.log c) (h : A q a b = c) :
    q = (a + b - c) / ((a + b - c) - (Real.log a + Real.log b - Real.log c)) :=
  (rank_eq_iff hPQ).mp ((A_eq_iff hq hq1 ha hb hc).mp h)

/-- The rational rank inverse on strip 2. -/
theorem M_rank_inverse {q a b c : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hc : 0 < c)
    (hPQ : a * b - c ≠ b * Real.log a - Real.log c) (h : M q a b = c) :
    q = (a * b - c) / ((a * b - c) - (b * Real.log a - Real.log c)) :=
  (rank_eq_iff hPQ).mp ((M_eq_iff hq hq1 ha hc).mp h)

/-- A strip-1 triple realised at two distinct admissible ranks lies on the degeneracy locus:
`a + b = c = a b`. -/
theorem A_eq_two_ranks {q q' a b c : ℝ} (hq : 0 < q) (hq1 : q < 1) (hq' : 0 < q')
    (hq1' : q' < 1) (hne : q ≠ q') (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (h : A q a b = c) (h' : A q' a b = c) : a + b = c ∧ a * b = c := by
  obtain ⟨hP, hQ⟩ := rank_unique hne ((A_eq_iff hq hq1 ha hb hc).mp h)
    ((A_eq_iff hq' hq1' ha hb hc).mp h')
  refine ⟨by linarith, ?_⟩
  have hlog : Real.log (a * b) = Real.log c := by
    rw [Real.log_mul ha.ne' hb.ne']; linarith
  exact Real.log_injOn_pos (mul_pos ha hb) hc hlog

/-- Same on strip 2: `a b = c = a^b`. -/
theorem M_eq_two_ranks {q q' a b c : ℝ} (hq : 0 < q) (hq1 : q < 1) (hq' : 0 < q')
    (hq1' : q' < 1) (hne : q ≠ q') (ha : 0 < a) (hc : 0 < c)
    (h : M q a b = c) (h' : M q' a b = c) : a * b = c ∧ a ^ b = c := by
  obtain ⟨hP, hQ⟩ := rank_unique hne ((M_eq_iff hq hq1 ha hc).mp h)
    ((M_eq_iff hq' hq1' ha hc).mp h')
  refine ⟨by linarith, ?_⟩
  have hlog : Real.log (a ^ b) = Real.log c := by
    rw [Real.log_rpow ha]; linarith
  exact Real.log_injOn_pos (Real.rpow_pos_of_pos ha b) hc hlog

end Hyperops.Groups.RankInverse
