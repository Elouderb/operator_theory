/-
# The rank ladder 0 → 3: polygon of generators, fixed points 2 and 4, rung-3 signs

Informal source: `claudes_corner/notes/opgroups2/rank_ladder_0_3.md` (exploratory note, round 5).

1. **Base-√2 pencil fixes 2 and 4.** `G_q x = (1-q) x + q log_{√2} x` satisfies `G_q 2 = 2` and
   `G_q 4 = 4` for every `q` (`pencil_fix_two`, `pencil_fix_four`); hence `G_q 4 = 2 * G_q 2`,
   which is `2[r]2 = 4` on the whole strip (`pencil_two_two_four`).  Same for the exp-conjugated
   strip `(1-q) √2^x + q x` (`pencil01_fix_two`, `pencil01_fix_four`).
2. **Polygon lemma.** If `u, v, w` are linearly independent and `c₁ u + c₂ v = d₁ v + d₂ w`, then
   `c₁ = 0`, `d₂ = 0` and `c₂ = d₁` (`span_pair_inter`).  This is the linear-algebra core of the
   "no analytic family through two consecutive strips" argument: a generator lying in both
   `span{E, id}` and `span{id, L}` is a multiple of `id`.
3. **Rung-3 left velocity sign.** For `0 < a < 1`: `a^h < a*h` for `h > 1` and `a^h > a*h` for
   `0 < h < 1` (`rpow_lt_mul_of_one_lt`, `mul_lt_rpow_of_lt_one`), so the left rank velocity
   `a^h (a^h - a h)` at rank 3 is negative for `h > 1` and positive for `0 < h < 1`.
-/
import Mathlib

namespace Hyperops.Groups.RankLadder

open Real

lemma log_sqrt_two : Real.log (Real.sqrt 2) = Real.log 2 / 2 := by
  rw [Real.log_sqrt (by norm_num)]

lemma log_two_pos' : 0 < Real.log 2 := Real.log_pos (by norm_num)

lemma logb_sqrt2_two : Real.logb (Real.sqrt 2) 2 = 2 := by
  rw [Real.logb, log_sqrt_two]
  have := log_two_pos'
  field_simp

lemma logb_sqrt2_four : Real.logb (Real.sqrt 2) 4 = 4 := by
  rw [Real.logb, log_sqrt_two]
  have h4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4:ℝ) = 2 ^ 2 by norm_num, Real.log_pow]; norm_num
  rw [h4]
  have := log_two_pos'
  field_simp
  ring

/-- The base-√2 Construction-A generator. -/
noncomputable def G (q x : ℝ) : ℝ := (1 - q) * x + q * Real.logb (Real.sqrt 2) x

theorem pencil_fix_two (q : ℝ) : G q 2 = 2 := by
  simp only [G, logb_sqrt2_two]; ring

theorem pencil_fix_four (q : ℝ) : G q 4 = 4 := by
  simp only [G, logb_sqrt2_four]; ring

theorem pencil_two_two_four (q : ℝ) : G q 4 = G q 2 + G q 2 := by
  rw [pencil_fix_two, pencil_fix_four]; norm_num

lemma sqrt2_rpow_two : Real.sqrt 2 ^ (2:ℝ) = 2 := by
  rw [show (2:ℝ) = ((2:ℕ):ℝ) by norm_num, Real.rpow_natCast]
  simp [Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]

lemma sqrt2_rpow_four : Real.sqrt 2 ^ (4:ℝ) = 4 := by
  rw [show (4:ℝ) = ((4:ℕ):ℝ) by norm_num, Real.rpow_natCast]
  have : Real.sqrt 2 ^ 4 = (Real.sqrt 2 ^ 2) ^ 2 := by ring
  rw [this, Real.sq_sqrt (show (0:ℝ) ≤ 2 by norm_num)]; norm_num

/-- The exp-conjugated (strip 0→1) generator in base √2. -/
noncomputable def G01 (q x : ℝ) : ℝ := (1 - q) * Real.sqrt 2 ^ x + q * x

theorem pencil01_fix_two (q : ℝ) : G01 q 2 = 2 := by
  simp only [G01, sqrt2_rpow_two]; ring

theorem pencil01_fix_four (q : ℝ) : G01 q 4 = 4 := by
  simp only [G01, sqrt2_rpow_four]; ring

/-- Polygon lemma: `span{u,v} ∩ span{v,w} = span{v}` for independent `u v w`. -/
theorem span_pair_inter {V : Type*} [AddCommGroup V] [Module ℝ V] (u v w : V)
    (hli : LinearIndependent ℝ ![u, v, w]) {c₁ c₂ d₁ d₂ : ℝ}
    (h : c₁ • u + c₂ • v = d₁ • v + d₂ • w) : c₁ = 0 ∧ d₂ = 0 ∧ c₂ = d₁ := by
  rw [Fintype.linearIndependent_iff] at hli
  have key := hli ![c₁, c₂ - d₁, -d₂] (by
    simp [Fin.sum_univ_succ, sub_smul, neg_smul]
    rw [← sub_eq_zero] at h
    rw [← h]; abel)
  have h0 := key 0
  have h1 := key 1
  have h2 := key 2
  simp at h0 h1 h2
  exact ⟨h0, h2, by linarith⟩

/-- Rung 3, `h > 1`: `a^h < a h` for `0 < a < 1`. -/
theorem rpow_lt_mul_of_one_lt {a h : ℝ} (ha0 : 0 < a) (ha1 : a < 1) (hh : 1 < h) :
    a ^ h < a * h := by
  have hl : Real.log a < 0 := Real.log_neg ha0 ha1
  have hlog : Real.log (a ^ h) < Real.log (a * h) := by
    rw [Real.log_rpow ha0, Real.log_mul ha0.ne' (by linarith)]
    have : 0 < Real.log h := Real.log_pos hh
    nlinarith
  exact (Real.log_lt_log_iff (Real.rpow_pos_of_pos ha0 h) (by positivity)).1 hlog

/-- Rung 3, `0 < h < 1`: `a h < a^h` for `0 < a < 1`. -/
theorem mul_lt_rpow_of_lt_one {a h : ℝ} (ha0 : 0 < a) (ha1 : a < 1) (hh0 : 0 < h)
    (hh1 : h < 1) : a * h < a ^ h := by
  have hl : Real.log a < 0 := Real.log_neg ha0 ha1
  have hlog : Real.log (a * h) < Real.log (a ^ h) := by
    rw [Real.log_rpow ha0, Real.log_mul ha0.ne' hh0.ne']
    have : Real.log h < 0 := Real.log_neg hh0 hh1
    nlinarith
  exact (Real.log_lt_log_iff (by positivity) (Real.rpow_pos_of_pos ha0 h)).1 hlog

end Hyperops.Groups.RankLadder
