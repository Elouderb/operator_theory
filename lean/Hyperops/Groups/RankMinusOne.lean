/-
# Rank -1 and Negative Ranks: Collapse of Goodstein, Base-√2 Resonance, and Bottom Limits

Informal source: `theorems/rank_minus_one.md` (Parts I–III).

Main formalized results:
1. **Goodstein & Zeration collapse below rank 0:**
   - `goodstein_below_zero_collapse`: Goodstein descent from `H₀ a b = b + 1` collapses to `b + 2`
     on the image of `H₀`.
   - `zer_no_goodstein_pred`: Rubtsov–Romerio zeration `RankZero.zer` admits no Goodstein
     predecessor `f` for any `a : ℕ`.
2. **Iterated base-`c` exponentials and rank `-n` operations:**
   - `E`, `Einv`, `iterE`, `iterEinv`, `opNeg`.
   - For `c > 1`: commutativity (`opNeg_comm`), associativity (`opNeg_assoc`), diagonal formula
     at rank `-1` (`opNeg_one_diag`), and strict lower bound `log_c (log_c 2) < opNeg c 1 a b`
     (`opNeg_one_gt_inf`), showing no neutral element on `ℝ`.
3. **Base-√2 invariance and resonant uniqueness:**
   - `opNeg_sqrt2_two_two`: `opNeg (√2) n 2 2 = 4` for all `n : ℕ`.
   - `opNeg_one_two_two_iff_sqrt2`: among all `c > 1`, `opNeg c 1 2 2 = 4 ↔ c = √2`.
   - `resonant_doubling_iff_sqrt2`: among `c > 1`, fixed points `c^p₁ = p₁` and `c^p₂ = p₂` with
     `p₁ > 0` and `p₂ = 2 * p₁` force `p₁ = 2`, `p₂ = 4`, and `c = √2`.
4. **Bottom limit phase transition (`n → ∞`):**
   - `tendsto_opNeg_sqrt2`: `opNeg (√2) n a b → max (max a b) 4` for all `a b : ℝ`.
   - `tendsto_opNeg_gt_eta`: for `c > exp (exp (-1))`, `opNeg c n a b → max a b` for all `a b : ℝ`.
-/
import Hyperops.Groups.RankZero
import Hyperops.Groups.RankLadder

namespace Hyperops.Groups.RankMinusOne

open Real Filter Topology

/-! ### 1. Goodstein & Zeration Collapse Below Rank 0 -/

/-- Classical Goodstein descent from `H₀ a b = b + 1` collapses on the image of `H₀`:
any `H₋₁` satisfying `(b + 1) + 1 = H₋₁ a (b + 1)` must satisfy `H₋₁ a (b + 1) = b + 2`. -/
theorem goodstein_below_zero_collapse (Hneg1 : ℕ → ℕ → ℕ)
    (hrec : ∀ a b, (b + 1) + 1 = Hneg1 a (b + 1)) :
    ∀ a b, Hneg1 a (b + 1) = b + 2 := by
  intro a b
  exact (hrec a b).symm

/-- For every `a : ℕ`, Rubtsov–Romerio zeration `RankZero.zer` admits no Goodstein predecessor
`f : ℕ → ℕ` satisfying `zer a (b + 1) = f (zer a b)` for all `b : ℕ`. -/
theorem zer_no_goodstein_pred (a : ℕ) :
    ¬ ∃ f : ℕ → ℕ, ∀ b : ℕ, RankZero.zer a (b + 1) = f (RankZero.zer a b) := by
  rintro ⟨f, hf⟩
  have h0 : RankZero.zer a a = a + 2 := by
    simp [RankZero.zer]
  have h1 : RankZero.zer a (a + 1) = a + 2 := by
    have hne : a ≠ a + 1 := by omega
    simp only [RankZero.zer, hne, ite_false]
    omega
  have h2 : RankZero.zer a (a + 2) = a + 3 := by
    have hne : a ≠ a + 2 := by omega
    simp only [RankZero.zer, hne, ite_false]
    omega
  have ha := hf a
  have ha1 := hf (a + 1)
  rw [h0, h1] at ha
  rw [h1, h2] at ha1
  omega

/-! ### 2. Iterated Base-`c` Exponential & Rank `-n` Operations -/

/-- Base-`c` exponential `E c x = c ^ x`. -/
noncomputable def E (c : ℝ) (x : ℝ) : ℝ := c ^ x

/-- Base-`c` logarithm `Einv c y = log_c y`. -/
noncomputable def Einv (c : ℝ) (y : ℝ) : ℝ := Real.logb c y

/-- `n`-fold iterate of `E c`. -/
noncomputable def iterE (c : ℝ) : ℕ → ℝ → ℝ
  | 0 => id
  | n + 1 => E c ∘ iterE c n

/-- `n`-fold iterate of `Einv c`. -/
noncomputable def iterEinv (c : ℝ) : ℕ → ℝ → ℝ
  | 0 => id
  | n + 1 => Einv c ∘ iterEinv c n

/-- Rank `-n` base-`c` Bennett operation (`n = 0` is rank `0` log-sum-exp; `n = 1` is rank `-1`). -/
noncomputable def opNeg (c : ℝ) (n : ℕ) (a b : ℝ) : ℝ :=
  iterEinv c (n + 1) (iterE c (n + 1) a + iterE c (n + 1) b)

/-- Base-`c` exponential tower sequence: `tower c 0 = 0`, `tower c (n + 1) = c ^ (tower c n)`. -/
noncomputable def tower (c : ℝ) : ℕ → ℝ
  | 0 => 0
  | n + 1 => E c (tower c n)

/-! #### Basic properties of `E`, `Einv`, `iterE`, `iterEinv`, and `tower` for `c > 1` -/

lemma iterE_zero (c x : ℝ) : iterE c 0 x = x := rfl

lemma iterE_succ (c : ℝ) (n : ℕ) (x : ℝ) : iterE c (n + 1) x = E c (iterE c n x) := rfl

lemma iterEinv_zero (c y : ℝ) : iterEinv c 0 y = y := rfl

lemma iterEinv_succ (c : ℝ) (n : ℕ) (y : ℝ) : iterEinv c (n + 1) y = Einv c (iterEinv c n y) := rfl

lemma iterE_succ' (c : ℝ) : ∀ (n : ℕ) (x : ℝ), iterE c (n + 1) x = iterE c n (E c x)
  | 0, _ => rfl
  | n + 1, x => by
      change E c (iterE c (n + 1) x) = E c (iterE c n (E c x))
      rw [iterE_succ' c n x]

lemma iterEinv_succ' (c : ℝ) : ∀ (n : ℕ) (y : ℝ), iterEinv c (n + 1) y = iterEinv c n (Einv c y)
  | 0, _ => rfl
  | n + 1, y => by
      change Einv c (iterEinv c (n + 1) y) = Einv c (iterEinv c n (Einv c y))
      rw [iterEinv_succ' c n y]

lemma E_pos {c : ℝ} (hc : 1 < c) (x : ℝ) : 0 < E c x :=
  Real.rpow_pos_of_pos (by linarith) x

lemma E_strictMono {c : ℝ} (hc : 1 < c) : StrictMono (E c) :=
  Real.strictMono_rpow_of_base_gt_one hc

lemma Einv_strictMonoOn {c : ℝ} (hc : 1 < c) : StrictMonoOn (Einv c) (Set.Ioi 0) :=
  Real.strictMonoOn_logb hc

lemma Einv_lt_Einv {c x y : ℝ} (hc : 1 < c) (hx : 0 < x) (hxy : x < y) :
    Einv c x < Einv c y :=
  Einv_strictMonoOn hc hx (lt_trans hx hxy) hxy

lemma Einv_le_Einv {c x y : ℝ} (hc : 1 < c) (hx : 0 < x) (hxy : x ≤ y) :
    Einv c x ≤ Einv c y :=
  (Einv_strictMonoOn hc).monotoneOn hx (lt_of_lt_of_le hx hxy) hxy

lemma Einv_E {c : ℝ} (hc : 1 < c) (x : ℝ) : Einv c (E c x) = x :=
  Real.logb_rpow (by linarith) (ne_of_gt hc)

lemma E_Einv {c : ℝ} (hc : 1 < c) {y : ℝ} (hy : 0 < y) : E c (Einv c y) = y :=
  Real.rpow_logb (by linarith) (ne_of_gt hc) hy

lemma iterE_strictMono {c : ℝ} (hc : 1 < c) : ∀ n, StrictMono (iterE c n)
  | 0 => strictMono_id
  | n + 1 => (E_strictMono hc).comp (iterE_strictMono hc n)

lemma iterE_pos {c : ℝ} (hc : 1 < c) (n : ℕ) (x : ℝ) : 0 < iterE c (n + 1) x :=
  E_pos hc (iterE c n x)

lemma tower_nonneg {c : ℝ} (hc : 1 < c) : ∀ n, 0 ≤ tower c n
  | 0 => le_rfl
  | n + 1 => (E_pos hc (tower c n)).le

lemma tower_pos {c : ℝ} (hc : 1 < c) (n : ℕ) : 0 < tower c (n + 1) :=
  E_pos hc (tower c n)

lemma tower_lt_iterE {c : ℝ} (hc : 1 < c) : ∀ n x, tower c n < iterE c (n + 1) x
  | 0, x => E_pos hc x
  | n + 1, x => E_strictMono hc (tower_lt_iterE hc n x)

lemma iterEinv_iterE {c : ℝ} (hc : 1 < c) : ∀ n x, iterEinv c n (iterE c n x) = x
  | 0, _ => rfl
  | n + 1, x => by
      rw [iterE_succ, iterEinv_succ', Einv_E hc, iterEinv_iterE hc n x]

lemma iterE_iterEinv {c : ℝ} (hc : 1 < c) :
    ∀ n y, tower c n < y → iterE c (n + 1) (iterEinv c (n + 1) y) = y
  | 0, y, hy => E_Einv hc hy
  | n + 1, y, hy => by
      have hy0 : 0 < y := lt_trans (tower_pos hc n) hy
      have hty : tower c n < Einv c y := by
        have hlt := Einv_strictMonoOn hc (tower_pos hc n) hy0 hy
        rwa [show tower c (n + 1) = E c (tower c n) from rfl, Einv_E hc] at hlt
      rw [iterE_succ, iterEinv_succ', iterE_iterEinv hc n (Einv c y) hty, E_Einv hc hy0]

lemma iterEinv_strictMonoOn_tower {c : ℝ} (hc : 1 < c) :
    ∀ n x y, tower c n < x → x < y → iterEinv c (n + 1) x < iterEinv c (n + 1) y
  | 0, x, y, hx, hxy => Einv_strictMonoOn hc hx (lt_trans hx hxy) hxy
  | n + 1, x, y, hx, hxy => by
      have hx0 : 0 < x := lt_trans (tower_pos hc n) hx
      have hy0 : 0 < y := lt_trans hx0 hxy
      have htx : tower c n < Einv c x := by
        have hlt := Einv_strictMonoOn hc (tower_pos hc n) hx0 hx
        rwa [show tower c (n + 1) = E c (tower c n) from rfl, Einv_E hc] at hlt
      have hxy' : Einv c x < Einv c y := Einv_lt_Einv hc hx0 hxy
      rw [iterEinv_succ' c (n + 1) x, iterEinv_succ' c (n + 1) y]
      exact iterEinv_strictMonoOn_tower hc n (Einv c x) (Einv c y) htx hxy'

lemma iterEinv_monoOn_tower {c : ℝ} (hc : 1 < c) (n : ℕ) {x y : ℝ}
    (hx : tower c n < x) (hxy : x ≤ y) :
    iterEinv c (n + 1) x ≤ iterEinv c (n + 1) y := by
  rcases hxy.eq_or_lt with rfl | hlt
  · exact le_rfl
  · exact (iterEinv_strictMonoOn_tower hc n x y hx hlt).le

lemma iterE_opNeg {c : ℝ} (hc : 1 < c) (n : ℕ) (a b : ℝ) :
    iterE c (n + 1) (opNeg c n a b) = iterE c (n + 1) a + iterE c (n + 1) b := by
  unfold opNeg
  apply iterE_iterEinv hc n
  have ha : tower c n < iterE c (n + 1) a := tower_lt_iterE hc n a
  have hb : 0 < iterE c (n + 1) b := iterE_pos hc n b
  linarith

/-! #### Algebraic properties of `opNeg` -/

/-- `opNeg c n` is commutative. -/
theorem opNeg_comm (c : ℝ) (n : ℕ) (a b : ℝ) : opNeg c n a b = opNeg c n b a := by
  unfold opNeg
  rw [add_comm (iterE c (n + 1) a)]

/-- For `c > 1`, `opNeg c n` is associative on all of `ℝ`. -/
theorem opNeg_assoc {c : ℝ} (hc : 1 < c) (n : ℕ) (a b d : ℝ) :
    opNeg c n (opNeg c n a b) d = opNeg c n a (opNeg c n b d) := by
  change iterEinv c (n + 1) (iterE c (n + 1) (opNeg c n a b) + iterE c (n + 1) d) =
    iterEinv c (n + 1) (iterE c (n + 1) a + iterE c (n + 1) (opNeg c n b d))
  rw [iterE_opNeg hc, iterE_opNeg hc, add_assoc]

/-- Diagonal formula at rank `-1`: `opNeg c 1 a a = log_c (c ^ a + log_c 2)`. -/
theorem opNeg_one_diag {c : ℝ} (hc : 1 < c) (a : ℝ) :
    opNeg c 1 a a = Real.logb c (c ^ a + Real.logb c 2) := by
  unfold opNeg
  change Einv c (Einv c (E c (E c a) + E c (E c a))) = Real.logb c (c ^ a + Real.logb c 2)
  rw [← two_mul]
  have hpos : 0 < E c (E c a) := E_pos hc _
  have hlog : Einv c (2 * E c (E c a)) = Real.logb c 2 + c ^ a := by
    unfold Einv
    rw [Real.logb_mul (by norm_num) hpos.ne']
    rw [show Real.logb c (E c (E c a)) = Einv c (E c (E c a)) from rfl, Einv_E hc]
    rfl
  rw [hlog, add_comm]
  rfl

/-- Strict image lower bound at rank `-1`: `log_c (log_c 2) < opNeg c 1 a b` for all `a, b : ℝ`.
In particular, `(ℝ, opNeg c 1)` has no neutral element. -/
theorem opNeg_one_gt_inf {c : ℝ} (hc : 1 < c) (a b : ℝ) :
    Real.logb c (Real.logb c 2) < opNeg c 1 a b := by
  unfold opNeg
  change Real.logb c (Real.logb c 2) < Einv c (Einv c (E c (E c a) + E c (E c b)))
  have h1a : (1 : ℝ) < E c (E c a) := by
    have := E_strictMono hc (E_pos hc a)
    simpa [E] using this
  have h1b : (1 : ℝ) < E c (E c b) := by
    have := E_strictMono hc (E_pos hc b)
    simpa [E] using this
  have hsum : (2 : ℝ) < E c (E c a) + E c (E c b) := by linarith
  have hlog2_pos : 0 < Real.logb c 2 := Real.logb_pos hc (by norm_num)
  have hstep1 : Real.logb c 2 < Einv c (E c (E c a) + E c (E c b)) :=
    Einv_lt_Einv hc (by norm_num) hsum
  exact Einv_lt_Einv hc hlog2_pos hstep1

/-! ### 3. Base-√2 Invariance & Resonant Uniqueness -/

lemma one_lt_sqrt2 : (1 : ℝ) < Real.sqrt 2 := by
  rw [← Real.sqrt_one]
  exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)

lemma iterE_sqrt2_two : ∀ k, iterE (Real.sqrt 2) k 2 = 2
  | 0 => rfl
  | k + 1 => by
      rw [iterE_succ, iterE_sqrt2_two k]
      exact RankLadder.sqrt2_rpow_two

lemma iterE_sqrt2_four : ∀ k, iterE (Real.sqrt 2) k 4 = 4
  | 0 => rfl
  | k + 1 => by
      rw [iterE_succ, iterE_sqrt2_four k]
      exact RankLadder.sqrt2_rpow_four

lemma iterEinv_sqrt2_four : ∀ k, iterEinv (Real.sqrt 2) k 4 = 4
  | 0 => rfl
  | k + 1 => by
      rw [iterEinv_succ, iterEinv_sqrt2_four k]
      exact RankLadder.logb_sqrt2_four

/-- Base-`√2` invariance at every negative integer rank: `opNeg (√2) n 2 2 = 4` for all `n : ℕ`. -/
theorem opNeg_sqrt2_two_two (n : ℕ) : opNeg (Real.sqrt 2) n 2 2 = 4 := by
  unfold opNeg
  rw [iterE_sqrt2_two, show (2 : ℝ) + 2 = 4 by norm_num, iterEinv_sqrt2_four]

/-- Standalone uniqueness of `c = √2` at rank `-1`: among all `c > 1`, `opNeg c 1 2 2 = 4 ↔ c = √2`. -/
theorem opNeg_one_two_two_iff_sqrt2 {c : ℝ} (hc : 1 < c) :
    opNeg c 1 2 2 = 4 ↔ c = Real.sqrt 2 := by
  constructor
  · intro h
    rw [opNeg_one_diag hc 2] at h
    have hlogc_pos : 0 < Real.log c := Real.log_pos hc
    have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
    have hlogb_pos : 0 < Real.logb c 2 := Real.logb_pos hc (by norm_num)
    have hc2_eq : c ^ (2 : ℝ) = c ^ (2 : ℕ) := by
      rw [show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    have hc4_eq : c ^ (4 : ℝ) = c ^ (4 : ℕ) := by
      rw [show (4 : ℝ) = ((4 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    have hpos : 0 < c ^ (2 : ℝ) + Real.logb c 2 := by positivity
    have heq : c ^ (2 : ℝ) + Real.logb c 2 = c ^ (4 : ℝ) := by
      have := congrArg (E c) h
      change E c (Einv c (c ^ (2 : ℝ) + Real.logb c 2)) = c ^ (4 : ℝ) at this
      rwa [E_Einv hc hpos] at this
    rw [hc2_eq, hc4_eq] at heq
    have hkey : Real.logb c 2 = c ^ 4 - c ^ 2 := by linarith
    have hs_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
    have hlog_s : 0 < Real.log (Real.sqrt 2) := Real.log_pos one_lt_sqrt2
    have hsq_s : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    have h2_eq : (2 : ℝ) = Real.log 2 / Real.log (Real.sqrt 2) := RankLadder.logb_sqrt2_two.symm
    rcases lt_trichotomy c (Real.sqrt 2) with hlt | rfl | hgt
    · -- Case `1 < c < √2`: `c^4 - c^2 < 2 < log_c 2`
      have hc2_lt : c ^ 2 < 2 := by
        have := sq_lt_sq' (by linarith) hlt
        linarith
      have hc2_gt1 : 1 < c ^ 2 := by nlinarith
      have hpoly : c ^ 4 - c ^ 2 < 2 := by
        have : c ^ 4 - c ^ 2 = c ^ 2 * (c ^ 2 - 1) := by ring
        nlinarith
      have hlog_lt : Real.log c < Real.log (Real.sqrt 2) :=
        Real.log_lt_log (by linarith) hlt
      have hlogb_gt : 2 < Real.logb c 2 := by
        calc (2 : ℝ) = Real.log 2 / Real.log (Real.sqrt 2) := h2_eq
          _ < Real.log 2 / Real.log c := div_lt_div_of_pos_left hlog2_pos hlogc_pos hlog_lt
          _ = Real.logb c 2 := rfl
      linarith
    · rfl
    · -- Case `√2 < c`: `log_c 2 < 2 < c^4 - c^2`
      have hc2_gt : 2 < c ^ 2 := by
        have := sq_lt_sq' (by linarith) hgt
        linarith
      have hpoly : 2 < c ^ 4 - c ^ 2 := by
        have : c ^ 4 - c ^ 2 = c ^ 2 * (c ^ 2 - 1) := by ring
        nlinarith
      have hlog_gt : Real.log (Real.sqrt 2) < Real.log c :=
        Real.log_lt_log hs_pos hgt
      have hlogb_lt : Real.logb c 2 < 2 := by
        calc Real.logb c 2 = Real.log 2 / Real.log c := rfl
          _ < Real.log 2 / Real.log (Real.sqrt 2) := div_lt_div_of_pos_left hlog2_pos hlog_s hlog_gt
          _ = 2 := h2_eq.symm
      linarith
  · rintro rfl
    exact opNeg_sqrt2_two_two 1

/-- Dynamical uniqueness of `√2`: among bases `c > 1`, two positive fixed points `c^p₁ = p₁` and
`c^p₂ = p₂` satisfying the doubling resonance `p₂ = 2 * p₁` uniquely force `p₁ = 2`, `p₂ = 4`,
and `c = √2`. -/
theorem resonant_doubling_iff_sqrt2 {c p₁ p₂ : ℝ} (hc : 1 < c) (hp1 : 0 < p₁)
    (h1 : c ^ p₁ = p₁) (h2 : c ^ p₂ = p₂) (hdup : p₂ = 2 * p₁) :
    p₁ = 2 ∧ p₂ = 4 ∧ c = Real.sqrt 2 := by
  have hc0 : 0 ≤ c := by linarith
  have hsq : p₁ ^ 2 = 2 * p₁ := by
    have hpow : c ^ (2 * p₁) = p₁ ^ 2 := by
      rw [mul_comm, Real.rpow_mul hc0, h1, show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num,
        Real.rpow_natCast]
    calc p₁ ^ 2 = c ^ (2 * p₁) := hpow.symm
      _ = c ^ p₂ := by rw [hdup]
      _ = p₂ := h2
      _ = 2 * p₁ := hdup
  have hp1_eq : p₁ = 2 := by nlinarith
  have hp2_eq : p₂ = 4 := by linarith
  have hc_sq : c ^ 2 = 2 := by
    have := h1
    rw [hp1_eq, show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast] at this
    exact this
  have hc_eq : c = Real.sqrt 2 := by
    rw [← hc_sq, Real.sqrt_sq hc0]
  exact ⟨hp1_eq, hp2_eq, hc_eq⟩

/-! ### 4. Universal Divergence Lemma & Bottom Limit Theorems -/

/-- Elementary lower bound `c ^ z - c ^ x ≥ (c ^ x * log c) * (z - x)` from `1 + t ≤ exp t`. -/
lemma E_sub_ge_mul_log {c x z : ℝ} (hc : 1 < c) :
    (E c x * Real.log c) * (z - x) ≤ E c z - E c x := by
  have hc_pos : 0 < c := by linarith
  have hEx_pos : 0 < E c x := E_pos hc x
  have hexp : (z - x) * Real.log c ≤ Real.exp ((z - x) * Real.log c) - 1 := by
    linarith [Real.add_one_le_exp ((z - x) * Real.log c)]
  have hmul : E c x * ((z - x) * Real.log c) ≤ E c x * (Real.exp ((z - x) * Real.log c) - 1) :=
    mul_le_mul_of_nonneg_left hexp hEx_pos.le
  have hrhs : E c x * (Real.exp ((z - x) * Real.log c) - 1) = E c z - E c x := by
    unfold E
    rw [mul_sub, mul_one, Real.rpow_def_of_pos hc_pos, Real.rpow_def_of_pos hc_pos,
      ← Real.exp_add]
    congr 2
    ring
  linarith

/-- Universal divergence lemma: for `c > 1`, if `a ≥ b` and `iterE c k a → +∞`, then
`opNeg c n a b → a`. -/
lemma tendsto_opNeg_of_tendsto_iterE_atTop_ge {c a b : ℝ} (hc : 1 < c) (hab : b ≤ a)
    (hdiv : Tendsto (fun k => iterE c k a) atTop atTop) :
    Tendsto (fun n => opNeg c n a b) atTop (nhds a) := by
  have hlogc_pos : 0 < Real.log c := Real.log_pos hc
  rw [tendsto_order]
  refine ⟨?_, ?_⟩
  · -- Lower bound: `a < opNeg c n a b` for every `n`.
    intro a' ha'
    refine Eventually.of_forall fun n => ?_
    have hlt : a < opNeg c n a b := by
      unfold opNeg
      have h1 : tower c n < iterE c (n + 1) a := tower_lt_iterE hc n a
      have h2 : iterE c (n + 1) a < iterE c (n + 1) a + iterE c (n + 1) b := by
        linarith [iterE_pos hc n b]
      have := iterEinv_strictMonoOn_tower hc n _ _ h1 h2
      rwa [iterEinv_iterE hc (n + 1) a] at this
    exact lt_trans ha' hlt
  · -- Upper bound: for any `a' > a`, set `ε = (a' - a) / 2 > 0`; eventually `2 x_k ≤ z_k`.
    intro a' ha'
    set ε : ℝ := (a' - a) / 2 with hε_def
    have hε : 0 < ε := by linarith [hε_def]
    -- Choose `K₀` so that `2 / log c ≤ iterE c (j + 1) a` for all `j ≥ K₀`.
    have hK0 : ∃ K₀ : ℕ, ∀ j ≥ K₀, 2 / Real.log c ≤ iterE c (j + 1) a := by
      have h := (tendsto_atTop.mp hdiv) (2 / Real.log c)
      rw [eventually_atTop] at h
      rcases h with ⟨K₀, hK₀⟩
      exact ⟨K₀, fun j hj => hK₀ (j + 1) (by omega)⟩
    rcases hK0 with ⟨K₀, hK₀⟩
    -- Doubling of `z_j - x_j` for `j ≥ K₀`:
    have hstep : ∀ j ≥ K₀,
        2 * (iterE c j (a + ε) - iterE c j a) ≤
          iterE c (j + 1) (a + ε) - iterE c (j + 1) a := by
      intro j hj
      have hdiff_pos : 0 < iterE c j (a + ε) - iterE c j a := by
        have := iterE_strictMono hc j (by linarith : a < a + ε)
        linarith
      have hfac : 2 ≤ E c (iterE c j a) * Real.log c := by
        have := hK₀ j hj
        rw [iterE_succ] at this
        exact (div_le_iff₀ hlogc_pos).mp this
      have h1 := E_sub_ge_mul_log hc (x := iterE c j a) (z := iterE c j (a + ε))
      have h2 : 2 * (iterE c j (a + ε) - iterE c j a) ≤
          (E c (iterE c j a) * Real.log c) * (iterE c j (a + ε) - iterE c j a) :=
        mul_le_mul_of_nonneg_right hfac hdiff_pos.le
      exact le_trans h2 h1
    have hgeom : ∀ m : ℕ,
        (2 : ℝ) ^ m * (iterE c K₀ (a + ε) - iterE c K₀ a) ≤
          iterE c (K₀ + m) (a + ε) - iterE c (K₀ + m) a := by
      intro m
      induction m with
      | zero => simp
      | succ m ih =>
        have h1 := hstep (K₀ + m) (by omega)
        have h2 : (2 : ℝ) ^ (m + 1) * (iterE c K₀ (a + ε) - iterE c K₀ a) =
            2 * ((2 : ℝ) ^ m * (iterE c K₀ (a + ε) - iterE c K₀ a)) := by ring
        rw [h2, show K₀ + (m + 1) = (K₀ + m) + 1 by omega]
        linarith
    have hd0 : 0 < iterE c K₀ (a + ε) - iterE c K₀ a := by
      have := iterE_strictMono hc K₀ (by linarith : a < a + ε)
      linarith
    -- Since `2 ^ m * d₀ → +∞`, find `M` such that `log_c 2 ≤ z_{K₀+m} - x_{K₀+m}` for `m ≥ M`.
    have hpow_div : Tendsto (fun m : ℕ => (2 : ℝ) ^ m * (iterE c K₀ (a + ε) - iterE c K₀ a))
        atTop atTop :=
      Tendsto.atTop_mul_const hd0 (tendsto_pow_atTop_atTop_of_one_lt (by norm_num))
    rcases (eventually_atTop.mp ((tendsto_atTop.mp hpow_div) (Real.logb c 2))) with ⟨M, hM⟩
    rw [eventually_atTop]
    refine ⟨K₀ + M, fun n hn => ?_⟩
    have hm : M ≤ n - K₀ := by omega
    have hkn : K₀ + (n - K₀) = n := by omega
    have hdiff : Real.logb c 2 ≤ iterE c n (a + ε) - iterE c n a := by
      have := le_trans (hM (n - K₀) hm) (hgeom (n - K₀))
      rwa [hkn] at this
    have h2le : 2 * iterE c (n + 1) a ≤ iterE c (n + 1) (a + ε) := by
      have hratio : (2 : ℝ) ≤ c ^ (iterE c n (a + ε) - iterE c n a) := by
        have hmono : c ^ (Real.logb c 2) ≤ c ^ (iterE c n (a + ε) - iterE c n a) :=
          (E_strictMono hc).monotone hdiff
        rwa [Real.rpow_logb (by linarith) (ne_of_gt hc) (by norm_num)] at hmono
      have hEx_pos : 0 < iterE c (n + 1) a := iterE_pos hc n a
      have hmul := mul_le_mul_of_nonneg_right hratio hEx_pos.le
      have hrhs : c ^ (iterE c n (a + ε) - iterE c n a) * iterE c (n + 1) a =
          iterE c (n + 1) (a + ε) := by
        rw [iterE_succ, iterE_succ]
        unfold E
        rw [← Real.rpow_add (by linarith)]
        congr 1
        ring
      linarith
    have hsum_le : iterE c (n + 1) a + iterE c (n + 1) b ≤ iterE c (n + 1) (a + ε) := by
      have hba : iterE c (n + 1) b ≤ iterE c (n + 1) a := (iterE_strictMono hc (n + 1)).monotone hab
      linarith
    have hop_le : opNeg c n a b ≤ a + ε := by
      unfold opNeg
      have ht : tower c n < iterE c (n + 1) a + iterE c (n + 1) b := by
        linarith [tower_lt_iterE hc n a, iterE_pos hc n b]
      have hmono := iterEinv_monoOn_tower hc n ht hsum_le
      rwa [iterEinv_iterE hc (n + 1) (a + ε)] at hmono
    linarith [hε_def]

/-- Symmetric form of the universal divergence lemma: if `iterE c k (max a b) → +∞`, then
`opNeg c n a b → max a b`. -/
lemma tendsto_opNeg_of_tendsto_iterE_max_atTop {c a b : ℝ} (hc : 1 < c)
    (hdiv : Tendsto (fun k => iterE c k (max a b)) atTop atTop) :
    Tendsto (fun n => opNeg c n a b) atTop (nhds (max a b)) := by
  rcases le_total b a with hab | hba
  · rw [max_eq_left hab] at hdiv ⊢
    exact tendsto_opNeg_of_tendsto_iterE_atTop_ge hc hab hdiv
  · rw [max_eq_right hba] at hdiv ⊢
    have h := tendsto_opNeg_of_tendsto_iterE_atTop_ge hc hba hdiv
    simpa only [opNeg_comm c _ b a] using h

/-! #### Floor-Free Limit for `c > e^{1/e}` -/

/-- For `c > e^{1/e}`, `c ^ x - x` is bounded below by the strictly positive constant
`(1 + log (log c)) / log c` on all of `ℝ`. -/
lemma add_delta_le_E_of_gt_eta {c : ℝ} (hc : Real.exp (Real.exp (-1)) < c) :
    ∃ δ : ℝ, 0 < δ ∧ ∀ x : ℝ, x + δ ≤ E c x := by
  have hc1 : 1 < c := by
    have h1 : (1 : ℝ) < Real.exp (Real.exp (-1)) := Real.one_lt_exp_iff.mpr (Real.exp_pos (-1))
    linarith
  set α : ℝ := Real.log c
  have hα_gt : Real.exp (-1) < α := by
    have := Real.log_lt_log (Real.exp_pos _) hc
    rwa [Real.log_exp] at this
  have hα_pos : 0 < α := lt_trans (Real.exp_pos (-1)) hα_gt
  have hlogα : -1 < Real.log α := by
    have := Real.log_lt_log (Real.exp_pos (-1)) hα_gt
    rwa [Real.log_exp] at this
  have h1log : 0 < 1 + Real.log α := by linarith
  refine ⟨(1 + Real.log α) / α, div_pos h1log hα_pos, fun x => ?_⟩
  have h1 : x * α + Real.log α + 1 ≤ Real.exp (x * α + Real.log α) :=
    Real.add_one_le_exp (x * α + Real.log α)
  have h2 : α⁻¹ * (x * α + Real.log α + 1) ≤ α⁻¹ * Real.exp (x * α + Real.log α) :=
    mul_le_mul_of_nonneg_left h1 (inv_nonneg.mpr hα_pos.le)
  have hlhs : α⁻¹ * (x * α + Real.log α + 1) = x + (1 + Real.log α) / α := by
    field_simp [hα_pos.ne']
    ring
  have hrhs : α⁻¹ * Real.exp (x * α + Real.log α) = E c x := by
    unfold E
    rw [Real.rpow_def_of_pos (by linarith), Real.exp_add, Real.exp_log hα_pos]
    field_simp [hα_pos.ne']
    congr 1
    ring
  linarith

/-- Floor-free bottom limit above Euler's threshold: for `c > e^{1/e}` and all `a, b : ℝ`,
`opNeg c n a b → max a b` as `n → ∞`. -/
theorem tendsto_opNeg_gt_eta {c : ℝ} (hc : Real.exp (Real.exp (-1)) < c) (a b : ℝ) :
    Tendsto (fun n => opNeg c n a b) atTop (nhds (max a b)) := by
  have hc1 : 1 < c := by
    have h1 : (1 : ℝ) < Real.exp (Real.exp (-1)) := Real.one_lt_exp_iff.mpr (Real.exp_pos (-1))
    linarith
  rcases add_delta_le_E_of_gt_eta hc with ⟨δ, hδ, hstep⟩
  have hlin : ∀ k : ℕ, max a b + (k : ℝ) * δ ≤ iterE c k (max a b) := by
    intro k
    induction k with
    | zero => simp [iterE]
    | succ k ih =>
      have := hstep (iterE c k (max a b))
      rw [iterE_succ]
      push_cast
      linarith
  have hdiv_lin : Tendsto (fun k : ℕ => max a b + (k : ℝ) * δ) atTop atTop :=
    tendsto_atTop_add_const_left atTop (max a b)
      (Tendsto.atTop_mul_const hδ tendsto_natCast_atTop_atTop)
  have hdiv : Tendsto (fun k => iterE c k (max a b)) atTop atTop :=
    tendsto_atTop_mono hlin hdiv_lin
  exact tendsto_opNeg_of_tendsto_iterE_max_atTop hc1 hdiv

/-! #### Base-`√2` Dynamics and the Surprise Bottom Limit `max (max a b) 4` -/

/-- Strict convexity inequality for `E (√2)` from `strictConvexOn_exp`. -/
lemma E_sqrt2_strictConvex {x y α β : ℝ} (hxy : x ≠ y) (hα : 0 < α) (hβ : 0 < β)
    (hαβ : α + β = 1) :
    E (Real.sqrt 2) (α * x + β * y) < α * E (Real.sqrt 2) x + β * E (Real.sqrt 2) y := by
  have hs_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hlogs_pos : 0 < Real.log (Real.sqrt 2) := Real.log_pos one_lt_sqrt2
  have hne : x * Real.log (Real.sqrt 2) ≠ y * Real.log (Real.sqrt 2) := by
    intro h
    exact hxy (mul_right_cancel₀ hlogs_pos.ne' h)
  have h := strictConvexOn_exp.2 (Set.mem_univ (x * Real.log (Real.sqrt 2)))
    (Set.mem_univ (y * Real.log (Real.sqrt 2))) hne hα hβ hαβ
  simp only [smul_eq_mul] at h
  have hcomb : α * (x * Real.log (Real.sqrt 2)) + β * (y * Real.log (Real.sqrt 2)) =
      (α * x + β * y) * Real.log (Real.sqrt 2) := by ring
  rw [hcomb] at h
  simpa only [E, Real.rpow_def_of_pos hs_pos, mul_comm (Real.log (Real.sqrt 2))] using h

lemma lt_E_sqrt2_of_lt_two {x : ℝ} (hx : x < 2) : x < E (Real.sqrt 2) x := by
  have hden : 0 < 4 - x := by linarith
  have hconv := E_sqrt2_strictConvex (x := x) (y := 4) (α := 2 / (4 - x)) (β := (2 - x) / (4 - x))
    (by linarith) (by positivity) (by positivity) (by field_simp; ring)
  have harg : 2 / (4 - x) * x + (2 - x) / (4 - x) * 4 = 2 := by field_simp; ring
  rw [harg, show E (Real.sqrt 2) 2 = 2 from RankLadder.sqrt2_rpow_two,
    show E (Real.sqrt 2) 4 = 4 from RankLadder.sqrt2_rpow_four] at hconv
  have hmul : 2 * (4 - x) < (2 / (4 - x) * E (Real.sqrt 2) x + (2 - x) / (4 - x) * 4) * (4 - x) :=
    mul_lt_mul_of_pos_right hconv hden
  have hsimp : (2 / (4 - x) * E (Real.sqrt 2) x + (2 - x) / (4 - x) * 4) * (4 - x) =
      2 * E (Real.sqrt 2) x + 4 * (2 - x) := by field_simp
  linarith

lemma E_sqrt2_lt_of_two_lt_lt_four {x : ℝ} (hx2 : 2 < x) (hx4 : x < 4) :
    E (Real.sqrt 2) x < x := by
  have hconv := E_sqrt2_strictConvex (x := 2) (y := 4) (α := (4 - x) / 2) (β := (x - 2) / 2)
    (by norm_num) (by linarith) (by linarith) (by ring)
  have harg : (4 - x) / 2 * 2 + (x - 2) / 2 * 4 = x := by ring
  rw [harg, show E (Real.sqrt 2) 2 = 2 from RankLadder.sqrt2_rpow_two,
    show E (Real.sqrt 2) 4 = 4 from RankLadder.sqrt2_rpow_four] at hconv
  linarith

lemma lt_E_sqrt2_of_four_lt {x : ℝ} (hx : 4 < x) : x < E (Real.sqrt 2) x := by
  have hden : 0 < x - 2 := by linarith
  have hconv := E_sqrt2_strictConvex (x := 2) (y := x) (α := (x - 4) / (x - 2)) (β := 2 / (x - 2))
    (by linarith) (by positivity) (by positivity) (by field_simp; ring)
  have harg : (x - 4) / (x - 2) * 2 + 2 / (x - 2) * x = 4 := by field_simp; ring
  rw [harg, show E (Real.sqrt 2) 2 = 2 from RankLadder.sqrt2_rpow_two,
    show E (Real.sqrt 2) 4 = 4 from RankLadder.sqrt2_rpow_four] at hconv
  have hmul : 4 * (x - 2) < ((x - 4) / (x - 2) * 2 + 2 / (x - 2) * E (Real.sqrt 2) x) * (x - 2) :=
    mul_lt_mul_of_pos_right hconv hden
  have hsimp : ((x - 4) / (x - 2) * 2 + 2 / (x - 2) * E (Real.sqrt 2) x) * (x - 2) =
      2 * (x - 4) + 2 * E (Real.sqrt 2) x := by field_simp
  linarith

/-- For every `x < 4`, `iterE (√2) k x → 2` as `k → ∞`. -/
lemma tendsto_iterE_sqrt2_two_of_lt_four {x : ℝ} (hx : x < 4) :
    Tendsto (fun k => iterE (Real.sqrt 2) k x) atTop (nhds 2) := by
  have hs_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  have hcont : Continuous (E (Real.sqrt 2)) :=
    continuous_const.rpow continuous_id (fun _ => Or.inl hs_pos.ne')
  rcases lt_trichotomy x 2 with hx2 | rfl | hx2
  · -- Case `x < 2`: increasing sequence bounded above by `2`.
    have hlt2 : ∀ k, iterE (Real.sqrt 2) k x < 2 := by
      intro k
      induction k with
      | zero => exact hx2
      | succ k ih =>
        rw [iterE_succ]
        exact lt_of_lt_of_eq (E_strictMono one_lt_sqrt2 ih) RankLadder.sqrt2_rpow_two
    have hmono : Monotone (fun k => iterE (Real.sqrt 2) k x) :=
      monotone_nat_of_le_succ fun k => (lt_E_sqrt2_of_lt_two (hlt2 k)).le
    have hbdd : BddAbove (Set.range fun k => iterE (Real.sqrt 2) k x) :=
      ⟨2, by rintro _ ⟨k, rfl⟩; exact (hlt2 k).le⟩
    set L := ⨆ k, iterE (Real.sqrt 2) k x
    have hL : Tendsto (fun k => iterE (Real.sqrt 2) k x) atTop (nhds L) :=
      tendsto_atTop_ciSup hmono hbdd
    have hL_le : L ≤ 2 := ciSup_le fun k => (hlt2 k).le
    have hEL : E (Real.sqrt 2) L = L := by
      have h1 : Tendsto (fun k => iterE (Real.sqrt 2) (k + 1) x) atTop (nhds (E (Real.sqrt 2) L)) :=
        (hcont.tendsto L).comp hL
      have h2 : Tendsto (fun k => iterE (Real.sqrt 2) (k + 1) x) atTop (nhds L) :=
        hL.comp (tendsto_add_atTop_nat 1)
      exact tendsto_nhds_unique h1 h2
    have hL_eq : L = 2 := by
      rcases hL_le.eq_or_lt with h | hlt
      · exact h
      · exact absurd hEL (ne_of_gt (lt_E_sqrt2_of_lt_two hlt))
    rwa [hL_eq] at hL
  · -- Case `x = 2`: constant `2`.
    simpa only [iterE_sqrt2_two] using tendsto_const_nhds
  · -- Case `2 < x < 4`: decreasing sequence bounded below by `2`.
    have hbounds : ∀ k, 2 < iterE (Real.sqrt 2) k x ∧ iterE (Real.sqrt 2) k x < 4 := by
      intro k
      induction k with
      | zero => exact ⟨hx2, hx⟩
      | succ k ih =>
        constructor
        · rw [iterE_succ]
          exact lt_of_eq_of_lt RankLadder.sqrt2_rpow_two.symm (E_strictMono one_lt_sqrt2 ih.1)
        · rw [iterE_succ]
          exact lt_of_lt_of_eq (E_strictMono one_lt_sqrt2 ih.2) RankLadder.sqrt2_rpow_four
    have hanti : Antitone (fun k => iterE (Real.sqrt 2) k x) :=
      antitone_nat_of_succ_le fun k =>
        (E_sqrt2_lt_of_two_lt_lt_four (hbounds k).1 (hbounds k).2).le
    have hbdd : BddBelow (Set.range fun k => iterE (Real.sqrt 2) k x) :=
      ⟨2, by rintro _ ⟨k, rfl⟩; exact (hbounds k).1.le⟩
    set L := ⨅ k, iterE (Real.sqrt 2) k x
    have hL : Tendsto (fun k => iterE (Real.sqrt 2) k x) atTop (nhds L) :=
      tendsto_atTop_ciInf hanti hbdd
    have h2_le : 2 ≤ L := le_ciInf fun k => (hbounds k).1.le
    have hL_lt4 : L < 4 := lt_of_le_of_lt (ciInf_le hbdd 0) hx
    have hEL : E (Real.sqrt 2) L = L := by
      have h1 : Tendsto (fun k => iterE (Real.sqrt 2) (k + 1) x) atTop (nhds (E (Real.sqrt 2) L)) :=
        (hcont.tendsto L).comp hL
      have h2 : Tendsto (fun k => iterE (Real.sqrt 2) (k + 1) x) atTop (nhds L) :=
        hL.comp (tendsto_add_atTop_nat 1)
      exact tendsto_nhds_unique h1 h2
    have hL_eq : L = 2 := by
      rcases h2_le.eq_or_lt with h | hlt
      · exact h.symm
      · exact absurd hEL (ne_of_lt (E_sqrt2_lt_of_two_lt_lt_four hlt hL_lt4))
    rwa [hL_eq] at hL

/-- For every `x > 4`, `iterE (√2) k x → +∞` as `k → ∞`. -/
lemma tendsto_iterE_sqrt2_atTop_of_four_lt {x : ℝ} (hx : 4 < x) :
    Tendsto (fun k => iterE (Real.sqrt 2) k x) atTop atTop := by
  have hs_pos : 0 < Real.sqrt 2 := Real.sqrt_pos.mpr (by norm_num)
  set ρ : ℝ := 2 * Real.log 2
  have hρ : 1 < ρ := by
    have he4 : Real.exp 1 < 4 := lt_trans Real.exp_one_lt_d9 (by norm_num)
    have hlog4 : 1 < Real.log 4 := by
      have := Real.log_lt_log (Real.exp_pos 1) he4
      rwa [Real.log_exp] at this
    have h4 : Real.log 4 = 2 * Real.log 2 := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.log_pow]
      norm_num
    linarith
  have hstep : ∀ y : ℝ, 4 ≤ y → 4 + ρ * (y - 4) ≤ E (Real.sqrt 2) y := by
    intro y _
    have h1 : (y - 4) * Real.log (Real.sqrt 2) + 1 ≤
        Real.exp ((y - 4) * Real.log (Real.sqrt 2)) :=
      Real.add_one_le_exp _
    have h2 : 4 * ((y - 4) * Real.log (Real.sqrt 2) + 1) ≤
        4 * Real.exp ((y - 4) * Real.log (Real.sqrt 2)) := by linarith
    have hlhs : 4 * ((y - 4) * Real.log (Real.sqrt 2) + 1) = 4 + ρ * (y - 4) := by
      rw [RankLadder.log_sqrt_two]
      ring
    have hrhs : 4 * Real.exp ((y - 4) * Real.log (Real.sqrt 2)) = E (Real.sqrt 2) y := by
      calc 4 * Real.exp ((y - 4) * Real.log (Real.sqrt 2))
          = Real.sqrt 2 ^ (4 : ℝ) * Real.sqrt 2 ^ (y - 4) := by
            rw [RankLadder.sqrt2_rpow_four, Real.rpow_def_of_pos hs_pos,
              mul_comm (Real.log (Real.sqrt 2))]
        _ = Real.sqrt 2 ^ (4 + (y - 4)) := (Real.rpow_add hs_pos 4 (y - 4)).symm
        _ = E (Real.sqrt 2) y := by unfold E; congr 1; ring
    linarith
  have hgeom : ∀ k : ℕ, 4 + ρ ^ k * (x - 4) ≤ iterE (Real.sqrt 2) k x := by
    intro k
    induction k with
    | zero => simp [iterE]
    | succ k ih =>
      have hy4 : 4 ≤ iterE (Real.sqrt 2) k x := by
        have : 0 ≤ ρ ^ k * (x - 4) := by positivity
        linarith
      have h1 := hstep (iterE (Real.sqrt 2) k x) hy4
      have h2 : ρ * (ρ ^ k * (x - 4)) ≤ ρ * (iterE (Real.sqrt 2) k x - 4) :=
        mul_le_mul_of_nonneg_left (by linarith) (by linarith)
      rw [iterE_succ, pow_succ']
      linarith
  have hdiv_geom : Tendsto (fun k : ℕ => 4 + ρ ^ k * (x - 4)) atTop atTop :=
    tendsto_atTop_add_const_left atTop 4
      (Tendsto.atTop_mul_const (by linarith : 0 < x - 4)
        (tendsto_pow_atTop_atTop_of_one_lt hρ))
  exact tendsto_atTop_mono hgeom hdiv_geom

/-- For every `y > 2`, `iterEinv (√2) k y → 4` as `k → ∞`. -/
lemma tendsto_iterEinv_sqrt2_four_of_two_lt {y : ℝ} (hy : 2 < y) :
    Tendsto (fun k => iterEinv (Real.sqrt 2) k y) atTop (nhds 4) := by
  have hcontAt : ∀ z : ℝ, z ≠ 0 → ContinuousAt (Einv (Real.sqrt 2)) z := fun z hz =>
    (Real.continuousAt_log hz).div_const _
  rcases lt_trichotomy y 4 with hy4 | rfl | hy4
  · -- Case `2 < y < 4`: increasing sequence bounded above by `4`.
    have hbounds : ∀ k, 2 < iterEinv (Real.sqrt 2) k y ∧ iterEinv (Real.sqrt 2) k y < 4 := by
      intro k
      induction k with
      | zero => exact ⟨hy, hy4⟩
      | succ k ih =>
        constructor
        · rw [iterEinv_succ]
          exact lt_of_eq_of_lt RankLadder.logb_sqrt2_two.symm
            (Einv_lt_Einv one_lt_sqrt2 (by norm_num) ih.1)
        · rw [iterEinv_succ]
          exact lt_of_lt_of_eq (Einv_lt_Einv one_lt_sqrt2 (by linarith) ih.2)
            RankLadder.logb_sqrt2_four
    have hstep : ∀ z : ℝ, 2 < z → z < 4 → z < Einv (Real.sqrt 2) z := by
      intro z hz2 hz4
      have hEz : E (Real.sqrt 2) z < z := E_sqrt2_lt_of_two_lt_lt_four hz2 hz4
      have := Einv_lt_Einv one_lt_sqrt2 (E_pos one_lt_sqrt2 z) hEz
      rwa [Einv_E one_lt_sqrt2 z] at this
    have hmono : Monotone (fun k => iterEinv (Real.sqrt 2) k y) :=
      monotone_nat_of_le_succ fun k => (hstep _ (hbounds k).1 (hbounds k).2).le
    have hbdd : BddAbove (Set.range fun k => iterEinv (Real.sqrt 2) k y) :=
      ⟨4, by rintro _ ⟨k, rfl⟩; exact (hbounds k).2.le⟩
    set L := ⨆ k, iterEinv (Real.sqrt 2) k y
    have hL : Tendsto (fun k => iterEinv (Real.sqrt 2) k y) atTop (nhds L) :=
      tendsto_atTop_ciSup hmono hbdd
    have h2_lt : 2 < L := lt_of_lt_of_le hy (le_ciSup hbdd 0)
    have hL_le : L ≤ 4 := ciSup_le fun k => (hbounds k).2.le
    have hEL : Einv (Real.sqrt 2) L = L := by
      have h1 : Tendsto (fun k => iterEinv (Real.sqrt 2) (k + 1) y) atTop
          (nhds (Einv (Real.sqrt 2) L)) :=
        ((hcontAt L (by linarith)).tendsto).comp hL
      have h2 : Tendsto (fun k => iterEinv (Real.sqrt 2) (k + 1) y) atTop (nhds L) :=
        hL.comp (tendsto_add_atTop_nat 1)
      exact tendsto_nhds_unique h1 h2
    have hL_eq : L = 4 := by
      rcases hL_le.eq_or_lt with h | hlt
      · exact h
      · exact absurd hEL (ne_of_gt (hstep L h2_lt hlt))
    rwa [hL_eq] at hL
  · -- Case `y = 4`: constant `4`.
    simpa only [iterEinv_sqrt2_four] using tendsto_const_nhds
  · -- Case `4 < y`: decreasing sequence bounded below by `4`.
    have hgt4 : ∀ k, 4 < iterEinv (Real.sqrt 2) k y := by
      intro k
      induction k with
      | zero => exact hy4
      | succ k ih =>
        rw [iterEinv_succ]
        exact lt_of_eq_of_lt RankLadder.logb_sqrt2_four.symm
          (Einv_lt_Einv one_lt_sqrt2 (by norm_num) ih)
    have hstep : ∀ z : ℝ, 4 < z → Einv (Real.sqrt 2) z < z := by
      intro z hz4
      have hzE : z < E (Real.sqrt 2) z := lt_E_sqrt2_of_four_lt hz4
      have := Einv_lt_Einv one_lt_sqrt2 (by linarith) hzE
      rwa [Einv_E one_lt_sqrt2 z] at this
    have hanti : Antitone (fun k => iterEinv (Real.sqrt 2) k y) :=
      antitone_nat_of_succ_le fun k => (hstep _ (hgt4 k)).le
    have hbdd : BddBelow (Set.range fun k => iterEinv (Real.sqrt 2) k y) :=
      ⟨4, by rintro _ ⟨k, rfl⟩; exact (hgt4 k).le⟩
    set L := ⨅ k, iterEinv (Real.sqrt 2) k y
    have hL : Tendsto (fun k => iterEinv (Real.sqrt 2) k y) atTop (nhds L) :=
      tendsto_atTop_ciInf hanti hbdd
    have h4_le : 4 ≤ L := le_ciInf fun k => (hgt4 k).le
    have hEL : Einv (Real.sqrt 2) L = L := by
      have h1 : Tendsto (fun k => iterEinv (Real.sqrt 2) (k + 1) y) atTop
          (nhds (Einv (Real.sqrt 2) L)) :=
        ((hcontAt L (by linarith)).tendsto).comp hL
      have h2 : Tendsto (fun k => iterEinv (Real.sqrt 2) (k + 1) y) atTop (nhds L) :=
        hL.comp (tendsto_add_atTop_nat 1)
      exact tendsto_nhds_unique h1 h2
    have hL_eq : L = 4 := by
      rcases h4_le.eq_or_lt with h | hlt
      · exact h.symm
      · exact absurd hEL (ne_of_lt (hstep L hlt))
    rwa [hL_eq] at hL

lemma iterEinv_sqrt2_mono_on_gt_two :
    ∀ k x y, 2 < x → x ≤ y → iterEinv (Real.sqrt 2) k x ≤ iterEinv (Real.sqrt 2) k y
  | 0, _, _, _, hxy => hxy
  | k + 1, x, y, hx, hxy => by
      have hx' : 2 < Einv (Real.sqrt 2) x :=
        lt_of_eq_of_lt RankLadder.logb_sqrt2_two.symm (Einv_lt_Einv one_lt_sqrt2 (by norm_num) hx)
      have hxy' : Einv (Real.sqrt 2) x ≤ Einv (Real.sqrt 2) y :=
        Einv_le_Einv one_lt_sqrt2 (by linarith) hxy
      rw [iterEinv_succ' (Real.sqrt 2) k x, iterEinv_succ' (Real.sqrt 2) k y]
      exact iterEinv_sqrt2_mono_on_gt_two k (Einv (Real.sqrt 2) x) (Einv (Real.sqrt 2) y) hx' hxy'

/-- **Surprise Bottom Limit Theorem (base `√2`):** for every `(a, b) ∈ ℝ²`,
`lim_{n → ∞} opNeg (√2) n a b = max (max a b) 4`. -/
theorem tendsto_opNeg_sqrt2 (a b : ℝ) :
    Tendsto (fun n => opNeg (Real.sqrt 2) n a b) atTop (nhds (max (max a b) 4)) := by
  by_cases hM : 4 < max a b
  · -- Case `max a b > 4`: diverges to `max a b`.
    rw [max_eq_left hM.le]
    exact tendsto_opNeg_of_tendsto_iterE_max_atTop one_lt_sqrt2
      (tendsto_iterE_sqrt2_atTop_of_four_lt hM)
  · -- Case `max a b ≤ 4`: squeezed to the floor `4`.
    replace hM : max a b ≤ 4 := le_of_not_gt hM
    rw [max_eq_right hM]
    have ha : a ≤ 4 := le_trans (le_max_left a b) hM
    have hb : b ≤ 4 := le_trans (le_max_right a b) hM
    have hlim : ∀ x : ℝ, x ≤ 4 →
        ∃ L : ℝ, 2 ≤ L ∧ L ≤ 4 ∧ Tendsto (fun k => iterE (Real.sqrt 2) k x) atTop (nhds L) := by
      intro x hx
      rcases hx.eq_or_lt with rfl | hlt
      · exact ⟨4, by norm_num, le_rfl, by simpa only [iterE_sqrt2_four] using tendsto_const_nhds⟩
      · exact ⟨2, le_rfl, by norm_num, tendsto_iterE_sqrt2_two_of_lt_four hlt⟩
    rcases hlim a ha with ⟨La, hLa2, hLa4, hta⟩
    rcases hlim b hb with ⟨Lb, hLb2, hLb4, htb⟩
    have hsum : Tendsto (fun n => iterE (Real.sqrt 2) (n + 1) a + iterE (Real.sqrt 2) (n + 1) b)
        atTop (nhds (La + Lb)) :=
      (hta.add htb).comp (tendsto_add_atTop_nat 1)
    have hlow : ∀ᶠ n in atTop,
        iterEinv (Real.sqrt 2) (n + 1) 3 ≤ opNeg (Real.sqrt 2) n a b := by
      filter_upwards [hsum.eventually (Ioi_mem_nhds (by linarith : (3 : ℝ) < La + Lb))] with n hn
      exact iterEinv_sqrt2_mono_on_gt_two (n + 1) 3 _ (by norm_num) hn.le
    have hhigh : ∀ᶠ n in atTop,
        opNeg (Real.sqrt 2) n a b ≤ iterEinv (Real.sqrt 2) (n + 1) 9 := by
      filter_upwards [hsum.eventually (Ioi_mem_nhds (by linarith : (3 : ℝ) < La + Lb)),
        hsum.eventually (Iio_mem_nhds (by linarith : La + Lb < (9 : ℝ)))] with n hn3 hn9
      exact iterEinv_sqrt2_mono_on_gt_two (n + 1) _ 9 (by linarith) hn9.le
    have ht3 : Tendsto (fun n => iterEinv (Real.sqrt 2) (n + 1) 3) atTop (nhds 4) :=
      (tendsto_iterEinv_sqrt2_four_of_two_lt (by norm_num : (2 : ℝ) < 3)).comp
        (tendsto_add_atTop_nat 1)
    have ht9 : Tendsto (fun n => iterEinv (Real.sqrt 2) (n + 1) 9) atTop (nhds 4) :=
      (tendsto_iterEinv_sqrt2_four_of_two_lt (by norm_num : (2 : ℝ) < 9)).comp
        (tendsto_add_atTop_nat 1)
    exact tendsto_of_tendsto_of_tendsto_of_le_of_le' ht3 ht9 hlow hhigh

end Hyperops.Groups.RankMinusOne

#print axioms Hyperops.Groups.RankMinusOne.goodstein_below_zero_collapse
#print axioms Hyperops.Groups.RankMinusOne.zer_no_goodstein_pred
#print axioms Hyperops.Groups.RankMinusOne.opNeg_comm
#print axioms Hyperops.Groups.RankMinusOne.opNeg_assoc
#print axioms Hyperops.Groups.RankMinusOne.opNeg_one_diag
#print axioms Hyperops.Groups.RankMinusOne.opNeg_one_gt_inf
#print axioms Hyperops.Groups.RankMinusOne.opNeg_sqrt2_two_two
#print axioms Hyperops.Groups.RankMinusOne.opNeg_one_two_two_iff_sqrt2
#print axioms Hyperops.Groups.RankMinusOne.resonant_doubling_iff_sqrt2
#print axioms Hyperops.Groups.RankMinusOne.tendsto_opNeg_sqrt2
#print axioms Hyperops.Groups.RankMinusOne.tendsto_opNeg_gt_eta
