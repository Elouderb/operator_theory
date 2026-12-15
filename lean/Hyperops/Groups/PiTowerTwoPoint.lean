/-
# Universal Two-Point Algebraicity Bounds, Arbitrary-Height Schanuel π-Towers,
# and Strong-Exponential Disjunctions for π^π

Formalizes Parts I–III of `theorems/pi_tower_transcendence.md`:

1. **Unconditional Hermite–Lindemann Two-Rank π^π & π-Tower Theorems (Part I):**
   * `M_ne_of_q_ne`, `M_strictMono_q` : strict separation of `M_q(a,b)` across distinct ranks off `L₂`
   * `two_ranks_M_HL`                 : for ANY `a, b > 0` with `a^b ≠ a*b` and distinct rational
                                        `q₁, q₂ ∈ (0,1)`, not all of `a^b, M_{q₁}(a,b), M_{q₂}(a,b)` are algebraic
   * `pi_rpow_pi_two_ranks_HL`        : specialization to `(π, π)` (only Hermite–Lindemann!)
   * `piTower`, `piTower_gt_two`,
     `pi_tower_two_ranks_HL`          : full arbitrary-height `π`-tower Hermite–Lindemann disjunction

2. **Full Universal Two-Point Algebraicity Bound via Strict Convexity/Concavity of `g(α) = α·y(α)`:**
   * `hasDerivAt_lambertW`            : derivative `W'(x) = W(x) / (x · (W(x) + 1))` on `(0, ∞)`
   * `hasDerivAt_gFunc`,
     `hasDerivAt_gFunc'`              : exact first & second derivatives of `g(α) = α·y(α) = W(α V e^{α P})`
   * `vandermonde_g_ne_zero`          : `Δ_g(α₁, α₂, α₃) ≠ 0` for `0 < α₁ < α₂ < α₃` and `P ≠ V`
   * `universal_three_rational_M_HL`  : for ANY `a, b > 0` with `a^b ≠ a*b` and 3 distinct rational ranks
                                        `q₁, q₂, q₃ ∈ (0,1)`, at least one of `M_{qᵢ}(a,b)` is transcendental
   * `universal_three_rational_A_HL`  : same for Strip 1 `A_q(a,b)` off `a + b = a*b`

3. **Arbitrary-Height Schanuel π-Tower Independence (extending `PiTower.lean` to all `n ≥ 1`):**
   * `schanuel_piTower_indep`         : `log π, π, π^π, ..., piTower n` are algebraically independent over `ℚ`
   * `transcendental_piTower`         : `piTower n` is transcendental for every `n ≥ 1`

4. **Strong Four Exponentials & New Unconditional Roy Disjunction:**
   * `StrongFour`                     : Strong Four Exponentials Conjecture (explicit `Prop`)
   * `strongFour_pi_tower`            : under `StrongFour` + `HL` + `π ∉ ℚ̄`, not both `π^π` and `π^(π^π)` algebraic
   * `pi_tower_three_pow`             : under `StrongSix` + `HL`, not all of `π^π`, `π^(π^π)`, `π^(log a)` algebraic

All deep number-theoretic theorems enter solely as explicit `Prop` hypotheses (zero `axiom`s, zero `sorry`s).
-/
import Hyperops.Groups.PiTower
import Hyperops.Groups.Transcendence
import Hyperops.Groups.GSRoute
import Hyperops.Groups.SchanuelRoute

namespace Hyperops.Groups.PiTowerTwoPoint

open Hyperops Real PiTower Hyperops.Groups.Transcendence Hyperops.Groups.GSRoute
  Hyperops.Groups.SchanuelRoute

/-! ### Helper lemmas for rational ranks and integer powers -/

/-- `α` is injective on `(0, ∞)`. -/
lemma α_inj {q₁ q₂ : ℝ} (hq₁ : 0 < q₁) (hq₂ : 0 < q₂) (h : α q₁ = α q₂) : q₁ = q₂ := by
  simp only [α] at h
  have h1 : (1 - q₁) * q₂ = (1 - q₂) * q₁ := (div_eq_div_iff hq₁.ne' hq₂.ne').mp h
  linarith

/-- `α` is strictly decreasing on `(0, ∞)`. -/
lemma α_strictAnti {q₁ q₂ : ℝ} (hq₁ : 0 < q₁) (hq₂ : 0 < q₂) (h : q₁ < q₂) : α q₂ < α q₁ := by
  simp only [α]
  rw [div_lt_div_iff₀ hq₂ hq₁]
  nlinarith

/-- For rational `q ≠ 0`, `α (q : ℝ)` is the cast of `(1 - q) / q : ℚ`. -/
lemma α_rat_eq (q : ℚ) : α (q : ℝ) = (((1 - q) / q : ℚ) : ℝ) := by
  simp only [α]
  push_cast
  rfl

/-- `Real.exp ((m : ℤ) * Real.log y) = y ^ m` for `y > 0`. -/
lemma exp_int_mul_log {y : ℝ} (hy : 0 < y) (m : ℤ) :
    Real.exp ((m : ℝ) * Real.log y) = y ^ m := by
  rw [mul_comm, ← Real.rpow_def_of_pos hy, Real.rpow_intCast]

/-- Fundamental log-linear equation satisfied by `M q a b`. -/
lemma eq_M_log {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    α q * M q a b + Real.log (M q a b) = α q * (a * b) + Real.log (a ^ b) := by
  have h := log_M hq hq1 ha b
  rw [Real.log_rpow ha]
  linarith

/-- Fundamental log-linear equation satisfied by `A q a b`. -/
lemma eq_A_log {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    α q * A q a b + Real.log (A q a b) = α q * (a + b) + Real.log (a * b) := by
  have h := Φ_A hq hq1 ha hb
  rw [Φ_eq_mul q _ hq, Φ_eq_mul q a hq, Φ_eq_mul q b hq] at h
  have h' : α q * A q a b + Real.log (A q a b) =
      (α q * a + Real.log a) + (α q * b + Real.log b) :=
    mul_left_cancel₀ hq.ne' (h.trans (by ring))
  rw [Real.log_mul ha.ne' hb.ne']
  linarith

/-! ### Part 1: Unconditional Hermite–Lindemann Two-Rank `π^π` & `π`-Tower Theorems -/

/-- Strict separation of `M_q(a, b)` across distinct ranks off `L₂` (`a^b ≠ a*b`). -/
theorem M_ne_of_q_ne {a b q₁ q₂ : ℝ} (ha : 0 < a) (hb : 0 < b) (hoff : a ^ b ≠ a * b)
    (hq₁ : 0 < q₁) (hq₁' : q₁ < 1) (hq₂ : 0 < q₂) (hq₂' : q₂ < 1) (hqne : q₁ ≠ q₂) :
    M q₁ a b ≠ M q₂ a b := by
  intro heq
  set y := M q₁ a b with hydef
  have hypos : 0 < y := M_pos hq₁ hq₁' ha
  have e1 := eq_M_log hq₁ hq₁' ha (b := b)
  have e2 := eq_M_log hq₂ hq₂' ha (b := b)
  rw [← hydef] at e1
  rw [← heq] at e2
  have hdiff : (α q₁ - α q₂) * (y - a * b) = 0 := by linarith
  have hαne : α q₁ - α q₂ ≠ 0 := sub_ne_zero.mpr (fun h => hqne (α_inj hq₁ hq₂ h))
  have hyab : y = a * b := by
    have := (mul_eq_zero.mp hdiff).resolve_left hαne
    linarith
  rw [hyab] at e1
  have hlog : Real.log (a * b) = Real.log (a ^ b) := by linarith
  have hpow : a * b = a ^ b :=
    Real.log_injOn_pos (Set.mem_Ioi.mpr (mul_pos ha hb))
      (Set.mem_Ioi.mpr (Real.rpow_pos_of_pos ha b)) hlog
  exact hoff hpow.symm

/-- When `a * b < a ^ b`, `q ↦ M q a b` is strictly increasing on `(0, 1)`. -/
theorem M_strictMono_q {a b : ℝ} (ha : 0 < a) (hlt : a * b < a ^ b) :
    StrictMonoOn (fun q => M q a b) (Set.Ioo 0 1) := by
  intro q₁ hq₁ q₂ hq₂ hqlt
  set y₁ := M q₁ a b
  set y₂ := M q₂ a b
  have hy₁ : 0 < y₁ := M_pos hq₁.1 hq₁.2 ha
  have hy₂ : 0 < y₂ := M_pos hq₂.1 hq₂.2 ha
  have hα₁ : 0 < α q₁ := α_pos hq₁.1 hq₁.2
  have hα₂ : 0 < α q₂ := α_pos hq₂.1 hq₂.2
  have hαlt : α q₂ < α q₁ := α_strictAnti hq₁.1 hq₂.1 hqlt
  have e1 := eq_M_log hq₁.1 hq₁.2 ha (b := b)
  have e2 := eq_M_log hq₂.1 hq₂.2 ha (b := b)
  -- First show `a * b < y₁`
  have hab_lt_y₁ : a * b < y₁ := by
    by_contra hle
    push Not at hle
    have h1 : α q₁ * y₁ ≤ α q₁ * (a * b) := mul_le_mul_of_nonneg_left hle hα₁.le
    have h2 : Real.log y₁ < Real.log (a ^ b) :=
      Real.log_lt_log hy₁ (lt_of_le_of_lt hle hlt)
    linarith
  -- Now if `y₂ ≤ y₁`, then `α₂ y₂ + log y₂ < α₁ y₁ + log y₁` leads to contradiction
  by_contra hle
  push Not at hle
  have hlog_le : Real.log y₂ ≤ Real.log y₁ := Real.log_le_log hy₂ hle
  have hmul : α q₂ * (y₂ - a * b) ≤ α q₂ * (y₁ - a * b) :=
    mul_le_mul_of_nonneg_left (by linarith) hα₂.le
  have hstrict : α q₂ * (y₁ - a * b) < α q₁ * (y₁ - a * b) :=
    mul_lt_mul_of_pos_right hαlt (by linarith)
  linarith

/-- **Unconditional Hermite–Lindemann Two-Rank Theorem for `M_q(a, b)`.**
For ANY `a, b > 0` with `a^b ≠ a*b` (even completely arbitrary transcendental numbers!)
and ANY two distinct rational ranks `q₁, q₂ ∈ (0, 1)`, not all three of
`a^b`, `M_{q₁}(a, b)`, `M_{q₂}(a, b)` can be algebraic. Uses ONLY Hermite–Lindemann! -/
theorem two_ranks_M_HL (hHL : HermiteLindemann) {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hoff : a ^ b ≠ a * b) {q₁ q₂ : ℚ} (hq₁ : 0 < (q₁ : ℝ)) (hq₁' : (q₁ : ℝ) < 1)
    (hq₂ : 0 < (q₂ : ℝ)) (hq₂' : (q₂ : ℝ) < 1) (hqne : q₁ ≠ q₂) :
    ¬ (IsAlgebraic ℚ (a ^ b) ∧ IsAlgebraic ℚ (M (q₁ : ℝ) a b) ∧ IsAlgebraic ℚ (M (q₂ : ℝ) a b)) := by
  rintro ⟨hV, hy₁, hy₂⟩
  set y₁ := M (q₁ : ℝ) a b with hy₁def
  set y₂ := M (q₂ : ℝ) a b with hy₂def
  set V := a ^ b with hVdef
  set r₁ : ℚ := (1 - q₁) / q₁ with hr₁def
  set r₂ : ℚ := (1 - q₂) / q₂ with hr₂def
  have hα₁eq : α (q₁ : ℝ) = (r₁ : ℝ) := α_rat_eq q₁
  have hα₂eq : α (q₂ : ℝ) = (r₂ : ℝ) := α_rat_eq q₂
  have hα₁ : 0 < α (q₁ : ℝ) := α_pos hq₁ hq₁'
  have hα₂ : 0 < α (q₂ : ℝ) := α_pos hq₂ hq₂'
  have hy₁pos : 0 < y₁ := M_pos hq₁ hq₁' ha
  have hy₂pos : 0 < y₂ := M_pos hq₂ hq₂' ha
  have hVpos : 0 < V := Real.rpow_pos_of_pos ha b
  have hyne : y₁ ≠ y₂ :=
    M_ne_of_q_ne ha hb hoff hq₁ hq₁' hq₂ hq₂' (by exact_mod_cast hqne)
  have e1 := eq_M_log hq₁ hq₁' ha (b := b)
  have e2 := eq_M_log hq₂ hq₂' ha (b := b)
  -- Eliminate P = a * b:
  -- α₁ * α₂ * (y₁ - y₂) = α₁ * log y₂ + (α₂ - α₁) * log V - α₂ * log y₁
  have helim : α (q₁ : ℝ) * α (q₂ : ℝ) * (y₁ - y₂) =
      α (q₁ : ℝ) * Real.log y₂ + (α (q₂ : ℝ) - α (q₁ : ℝ)) * Real.log V
        - α (q₂ : ℝ) * Real.log y₁ := by
    have h1 : α (q₂ : ℝ) * (α (q₁ : ℝ) * y₁ + Real.log y₁) =
        α (q₂ : ℝ) * (α (q₁ : ℝ) * (a * b) + Real.log V) := by
      rw [e1]
    have h2 : α (q₁ : ℝ) * (α (q₂ : ℝ) * y₂ + Real.log y₂) =
        α (q₁ : ℝ) * (α (q₂ : ℝ) * (a * b) + Real.log V) := by
      rw [e2]
    linarith
  -- Clear denominators of r₁, r₂ ∈ ℚ
  set D : ℕ := r₁.den * r₂.den with hDdef
  have hDpos : 0 < D := Nat.mul_pos r₁.den_pos r₂.den_pos
  have hDposR : (0 : ℝ) < (D : ℝ) := Nat.cast_pos.mpr hDpos
  set m₁ : ℤ := r₁.num * (r₂.den : ℤ)
  set m₂ : ℤ := r₂.num * (r₁.den : ℤ)
  have hm₁ : (D : ℝ) * α (q₁ : ℝ) = (m₁ : ℝ) := by
    rw [hα₁eq, hDdef]
    have hmul : (r₁ : ℝ) * (r₁.den : ℝ) = (r₁.num : ℝ) := by exact_mod_cast Rat.mul_den_eq_num r₁
    push_cast [m₁]
    linear_combination (r₂.den : ℝ) * hmul
  have hm₂ : (D : ℝ) * α (q₂ : ℝ) = (m₂ : ℝ) := by
    rw [hα₂eq, hDdef]
    have hmul : (r₂ : ℝ) * (r₂.den : ℝ) = (r₂.num : ℝ) := by exact_mod_cast Rat.mul_den_eq_num r₂
    push_cast [m₂]
    linear_combination (r₁.den : ℝ) * hmul
  set X : ℝ := (D : ℝ) * α (q₁ : ℝ) * α (q₂ : ℝ) * (y₁ - y₂) with hXdef
  have hXeq : X = (m₁ : ℝ) * Real.log y₂ + ((m₂ - m₁ : ℤ) : ℝ) * Real.log V
      - (m₂ : ℝ) * Real.log y₁ := by
    have hmul := congrArg ((D : ℝ) * ·) helim
    push_cast
    linear_combination hmul + (Real.log y₂ - Real.log V) * hm₁ + (Real.log V - Real.log y₁) * hm₂
  have hXalg : IsAlgebraic ℚ X := by
    rw [hXdef, hα₁eq, hα₂eq]
    exact alg_mul (alg_mul (alg_mul (alg_nat D) (alg_rat r₁)) (alg_rat r₂)) (alg_sub hy₁ hy₂)
  have hXne : X ≠ 0 :=
    mul_ne_zero (mul_ne_zero (mul_ne_zero hDposR.ne' hα₁.ne') hα₂.ne') (sub_ne_zero.mpr hyne)
  have hexp : Real.exp X = y₂ ^ m₁ * V ^ (m₂ - m₁) / y₁ ^ m₂ := by
    rw [hXeq, Real.exp_sub, Real.exp_add, exp_int_mul_log hy₂pos, exp_int_mul_log hVpos,
      exp_int_mul_log hy₁pos]
  have hexp_alg : IsAlgebraic ℚ (Real.exp X) := by
    rw [hexp]
    exact alg_div (alg_mul (alg_zpow hy₂ m₁) (alg_zpow hV (m₂ - m₁))) (alg_zpow hy₁ m₂)
  exact hHL X hXalg hXne hexp_alg

/-- `π^π ≠ π * π` (since `π > 3 > 2`, so `π^π > π^2`). -/
lemma pi_rpow_pi_ne_pi_mul_pi : Real.pi ^ Real.pi ≠ Real.pi * Real.pi := by
  have h1 : (1 : ℝ) < Real.pi := by linarith [Real.pi_gt_three]
  have h2 : (2 : ℝ) < Real.pi := by linarith [Real.pi_gt_three]
  have hlt : Real.pi ^ (2 : ℝ) < Real.pi ^ Real.pi :=
    Real.rpow_lt_rpow_of_exponent_lt h1 h2
  have hsq : Real.pi ^ (2 : ℝ) = Real.pi * Real.pi := by
    rw [Real.rpow_two, sq]
  rw [hsq] at hlt
  exact hlt.ne'

/-- **Flagship Corollary (Hermite–Lindemann alone!):**
For ANY two distinct rational ranks `q₁, q₂ ∈ (0, 1)`, at least one of
`π^π`, `M_{q₁}(π, π)`, `M_{q₂}(π, π)` is transcendental. -/
theorem pi_rpow_pi_two_ranks_HL (hHL : HermiteLindemann) {q₁ q₂ : ℚ}
    (hq₁ : 0 < (q₁ : ℝ)) (hq₁' : (q₁ : ℝ) < 1)
    (hq₂ : 0 < (q₂ : ℝ)) (hq₂' : (q₂ : ℝ) < 1) (hqne : q₁ ≠ q₂) :
    ¬ (IsAlgebraic ℚ (Real.pi ^ Real.pi) ∧ IsAlgebraic ℚ (M (q₁ : ℝ) Real.pi Real.pi) ∧
        IsAlgebraic ℚ (M (q₂ : ℝ) Real.pi Real.pi)) :=
  two_ranks_M_HL hHL Real.pi_pos Real.pi_pos pi_rpow_pi_ne_pi_mul_pi hq₁ hq₁' hq₂ hq₂' hqne

/-- The `π`-tower: `piTower 0 = 1`, `piTower (n + 1) = π ^ (piTower n)`. -/
noncomputable def piTower : ℕ → ℝ
  | 0 => 1
  | n + 1 => Real.pi ^ (piTower n)

@[simp] lemma piTower_zero : piTower 0 = 1 := rfl
@[simp] lemma piTower_succ (n : ℕ) : piTower (n + 1) = Real.pi ^ (piTower n) := rfl

lemma piTower_one : piTower 1 = Real.pi := by
  simp [piTower]

lemma piTower_two : piTower 2 = Real.pi ^ Real.pi := by
  simp [piTower]

lemma piTower_pos : ∀ n : ℕ, 0 < piTower n
  | 0 => zero_lt_one
  | n + 1 => Real.rpow_pos_of_pos Real.pi_pos (piTower n)

lemma piTower_ge_pi : ∀ {n : ℕ}, 1 ≤ n → Real.pi ≤ piTower n
  | 0, hn => absurd hn (by decide)
  | 1, _ => by rw [piTower_one]
  | n + 2, _ => by
    have ih : Real.pi ≤ piTower (n + 1) := piTower_ge_pi (Nat.succ_le_succ (Nat.zero_le n))
    have h1 : (1 : ℝ) ≤ piTower (n + 1) := by linarith [Real.pi_gt_three]
    have hpi1 : (1 : ℝ) ≤ Real.pi := by linarith [Real.pi_gt_three]
    calc Real.pi = Real.pi ^ (1 : ℝ) := (Real.rpow_one Real.pi).symm
      _ ≤ Real.pi ^ (piTower (n + 1)) := Real.rpow_le_rpow_of_exponent_le hpi1 h1

lemma piTower_gt_two {n : ℕ} (hn : 1 ≤ n) : 2 < piTower n := by
  linarith [piTower_ge_pi hn, Real.pi_gt_three]

/-- For every `x > 1`, `π * x < π ^ x` (since `log π > 1`, so `(x - 1) log π > x - 1 ≥ log x`). -/
lemma pi_mul_lt_pi_rpow {x : ℝ} (hx : 1 < x) : Real.pi * x < Real.pi ^ x := by
  have hx0 : 0 < x := by linarith
  have hlogpi : 1 < Real.log Real.pi := by
    have hexp : Real.exp 1 < Real.pi := lt_trans Real.exp_one_lt_d9 (by linarith [Real.pi_gt_three])
    rw [← Real.log_exp 1]
    exact Real.log_lt_log (Real.exp_pos 1) hexp
  have hlogx : Real.log x ≤ x - 1 := Real.log_le_sub_one_of_pos hx0
  have hmul : x - 1 < (x - 1) * Real.log Real.pi := by nlinarith
  have hlog_lt : Real.log (Real.pi * x) < Real.log (Real.pi ^ x) := by
    rw [Real.log_mul Real.pi_pos.ne' hx0.ne', Real.log_rpow Real.pi_pos]
    linarith
  exact (Real.log_lt_log_iff (mul_pos Real.pi_pos hx0) (Real.rpow_pos_of_pos Real.pi_pos x)).mp
    hlog_lt

/-- **Arbitrary-Height `π`-Tower Hermite–Lindemann Disjunction:**
For EVERY `k ≥ 1` and ANY two distinct rational ranks `q₁, q₂ ∈ (0, 1)`, not all three of
`piTower (k + 1)`, `M_{q₁}(π, piTower k)`, `M_{q₂}(π, piTower k)` can be algebraic. -/
theorem pi_tower_two_ranks_HL (hHL : HermiteLindemann) {k : ℕ} (hk : 1 ≤ k) {q₁ q₂ : ℚ}
    (hq₁ : 0 < (q₁ : ℝ)) (hq₁' : (q₁ : ℝ) < 1)
    (hq₂ : 0 < (q₂ : ℝ)) (hq₂' : (q₂ : ℝ) < 1) (hqne : q₁ ≠ q₂) :
    ¬ (IsAlgebraic ℚ (piTower (k + 1)) ∧ IsAlgebraic ℚ (M (q₁ : ℝ) Real.pi (piTower k)) ∧
        IsAlgebraic ℚ (M (q₂ : ℝ) Real.pi (piTower k))) := by
  have hgt1 : 1 < piTower k := by linarith [piTower_gt_two hk]
  have hoff : Real.pi ^ (piTower k) ≠ Real.pi * (piTower k) := (pi_mul_lt_pi_rpow hgt1).ne'
  simpa [piTower_succ] using
    two_ranks_M_HL hHL Real.pi_pos (piTower_pos k) hoff hq₁ hq₁' hq₂ hq₂' hqne

/-! ### Part 2: Universal Two-Point Algebraicity Bound via Strict Concavity of `g(α) = α·y(α)` -/

/-- Derivative of `wexp y = y * exp y`. -/
lemma hasDerivAt_wexp (y : ℝ) : HasDerivAt wexp ((y + 1) * Real.exp y) y := by
  have h := (hasDerivAt_id y).mul (Real.hasDerivAt_exp y)
  simp only [id_eq] at h
  have heq : 1 * Real.exp y + y * Real.exp y = (y + 1) * Real.exp y := by ring
  rw [heq] at h
  exact h

/-- Continuity of `lambertW` at any `x > 0` (elementary ε-δ via strict monotonicity). -/
lemma continuousAt_lambertW {x : ℝ} (hx : 0 < x) : ContinuousAt lambertW x := by
  rw [Metric.continuousAt_iff]
  intro ε hε
  set w := lambertW x with hwdef
  have hwpos : 0 < w := lambertW_pos hx
  set w₁ := max 0 (w - ε / 2) with hw₁def
  set w₂ := w + ε / 2 with hw₂def
  have hw₁_nn : 0 ≤ w₁ := le_max_left _ _
  have hw₁_lt : w₁ < w := max_lt hwpos (by linarith)
  have hw₂_gt : w < w₂ := by linarith [hw₂def]
  have hx₁ : wexp w₁ < x := by
    have := wexp_strictMonoOn (Set.mem_Ici.mpr hw₁_nn) (Set.mem_Ici.mpr hwpos.le) hw₁_lt
    rwa [hwdef, lambertW_wexp hx.le] at this
  have hx₂ : x < wexp w₂ := by
    have := wexp_strictMonoOn (Set.mem_Ici.mpr hwpos.le) (Set.mem_Ici.mpr (by linarith)) hw₂_gt
    rwa [hwdef, lambertW_wexp hx.le] at this
  set δ := min (x - wexp w₁) (wexp w₂ - x)
  have hδ : 0 < δ := lt_min (by linarith) (by linarith)
  refine ⟨δ, hδ, fun t ht => ?_⟩
  rw [Real.dist_eq] at ht ⊢
  have ht1 : wexp w₁ < t := by linarith [abs_lt.mp ht, min_le_left (x - wexp w₁) (wexp w₂ - x)]
  have ht2 : t < wexp w₂ := by linarith [abs_lt.mp ht, min_le_right (x - wexp w₁) (wexp w₂ - x)]
  have hw₁x_nn : 0 ≤ wexp w₁ := wexp_nonneg hw₁_nn
  have ht_nn : 0 ≤ t := le_trans hw₁x_nn ht1.le
  have hlt1 : w₁ < lambertW t := by
    have := lambertW_strictMonoOn (Set.mem_Ici.mpr hw₁x_nn) (Set.mem_Ici.mpr ht_nn) ht1
    rwa [show lambertW (wexp w₁) = w₁ from lambertW_exp_mul hw₁_nn] at this
  have hlt2 : lambertW t < w₂ := by
    have := lambertW_strictMonoOn (Set.mem_Ici.mpr ht_nn)
      (Set.mem_Ici.mpr (wexp_nonneg (by linarith))) ht2
    rwa [show lambertW (wexp w₂) = w₂ from lambertW_exp_mul (by linarith)] at this
  have hlow : w - ε / 2 ≤ w₁ := le_max_right _ _
  rw [abs_lt]
  constructor <;> linarith [hw₂def]

/-- **Exact derivative of Lambert `W` on `(0, ∞)`:**
`W'(x) = W(x) / (x · (W(x) + 1))`. -/
theorem hasDerivAt_lambertW {x : ℝ} (hx : 0 < x) :
    HasDerivAt lambertW (lambertW x / (x * (lambertW x + 1))) x := by
  have hwpos : 0 < lambertW x := lambertW_pos hx
  have hne : (lambertW x + 1) * Real.exp (lambertW x) ≠ 0 :=
    mul_ne_zero (by linarith) (Real.exp_ne_zero _)
  have hinv : ∀ᶠ y in nhds x, wexp (lambertW y) = y := by
    filter_upwards [Ioi_mem_nhds hx] with y hy
    exact lambertW_wexp (le_of_lt hy)
  have hderiv := (hasDerivAt_wexp (lambertW x)).of_local_left_inverse
    (continuousAt_lambertW hx) hne hinv
  have hspec : lambertW x * Real.exp (lambertW x) = x := lambertW_spec hx.le
  have hden1 : x * (lambertW x + 1) ≠ 0 := mul_ne_zero hx.ne' (by linarith)
  have heq : ((lambertW x + 1) * Real.exp (lambertW x))⁻¹ =
      lambertW x / (x * (lambertW x + 1)) := by
    symm
    rw [div_eq_iff hden1]
    symm
    rw [inv_mul_eq_iff_eq_mul₀ hne]
    linear_combination -(lambertW x + 1) * hspec
  rwa [heq] at hderiv

/-- Universal `g(α) = W(α · V · e^{α P}) = α · y(α)` for `P, V > 0`. -/
noncomputable def gFunc (P V α : ℝ) : ℝ :=
  lambertW (α * V * Real.exp (α * P))

/-- Universal `y(α) = g(α) / α` for `α > 0`. -/
noncomputable def yFunc (P V α : ℝ) : ℝ :=
  gFunc P V α / α

lemma gFunc_pos {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) : 0 < gFunc P V α :=
  lambertW_pos (mul_pos (mul_pos hα hV) (Real.exp_pos _))

lemma yFunc_pos {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) : 0 < yFunc P V α :=
  div_pos (gFunc_pos hV hα) hα

lemma gFunc_eq_mul_yFunc {P V α : ℝ} (hα : 0 < α) :
    gFunc P V α = α * yFunc P V α := by
  unfold yFunc; field_simp

lemma yFunc_eq_M {q a b : ℝ} :
    yFunc (a * b) (a ^ b) (α q) = M q a b := rfl

lemma yFunc_eq_A {q a b : ℝ} :
    yFunc (a + b) (a * b) (α q) = A q a b := rfl

/-- Defining log-linear equation for `yFunc P V α`:
`α * y(α) + log y(α) = α * P + log V`. -/
lemma eq_yFunc_log {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) :
    α * yFunc P V α + Real.log (yFunc P V α) = α * P + Real.log V := by
  unfold yFunc gFunc
  have hz : 0 < α * V * Real.exp (α * P) := mul_pos (mul_pos hα hV) (Real.exp_pos _)
  rw [lambertW_div_inv hα hz,
    Real.log_mul (mul_pos hα hV).ne' (Real.exp_ne_zero _),
    Real.log_mul hα.ne' hV.ne', Real.log_exp]
  ring

/-- Sign separation of `P - y(α)`: matches `sgn(P - V)` strictly for all `α > 0`. -/
lemma yFunc_gt_P_of_P_lt_V {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) (hPV : P < V) :
    P < yFunc P V α := by
  by_contra hle
  push Not at hle
  have hypos := yFunc_pos (P := P) hV hα
  have heq := eq_yFunc_log (P := P) hV hα
  have h1 : α * yFunc P V α ≤ α * P := mul_le_mul_of_nonneg_left hle hα.le
  have h2 : Real.log (yFunc P V α) < Real.log V := Real.log_lt_log hypos (lt_of_le_of_lt hle hPV)
  linarith

lemma yFunc_lt_P_of_V_lt_P {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) (hVP : V < P) :
    yFunc P V α < P := by
  by_contra hle
  push Not at hle
  have heq := eq_yFunc_log (P := P) hV hα
  have h1 : α * P ≤ α * yFunc P V α := mul_le_mul_of_nonneg_left hle hα.le
  have h2 : Real.log V < Real.log (yFunc P V α) := Real.log_lt_log hV (lt_of_lt_of_le hVP hle)
  linarith

/-- First derivative formula for `g(α) = α · y(α)`:
`g'(α) = y(α) * (α * P + 1) / (α * y(α) + 1)`. -/
noncomputable def gFunc' (P V α : ℝ) : ℝ :=
  yFunc P V α * (α * P + 1) / (α * yFunc P V α + 1)

/-- Second derivative formula for `g(α) = α · y(α)`:
`g''(α) = y(α) * (P - y(α)) * (α * (P + y(α)) + 2) / (α * y(α) + 1)^3`. -/
noncomputable def gFunc'' (P V α : ℝ) : ℝ :=
  yFunc P V α * (P - yFunc P V α) * (α * (P + yFunc P V α) + 2) / (α * yFunc P V α + 1) ^ 3

theorem hasDerivAt_gFunc {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) :
    HasDerivAt (gFunc P V) (gFunc' P V α) α := by
  set z : ℝ → ℝ := fun t => t * V * Real.exp (t * P)
  have hzpos : 0 < z α := mul_pos (mul_pos hα hV) (Real.exp_pos _)
  have hzderiv : HasDerivAt z ((V + α * V * P) * Real.exp (α * P)) α := by
    have h1 : HasDerivAt (fun t => t * V) V α := by
      simpa using (hasDerivAt_id α).mul_const V
    have h2 : HasDerivAt (fun t => Real.exp (t * P)) (Real.exp (α * P) * P) α := by
      simpa using ((hasDerivAt_id α).mul_const P).exp
    have h12 := h1.mul h2
    have heq : V * Real.exp (α * P) + α * V * (Real.exp (α * P) * P) =
        (V + α * V * P) * Real.exp (α * P) := by ring
    rwa [heq] at h12
  have hcomp : HasDerivAt (gFunc P V)
      (lambertW (z α) / (z α * (lambertW (z α) + 1)) * ((V + α * V * P) * Real.exp (α * P))) α :=
    (hasDerivAt_lambertW hzpos).comp α hzderiv
  have heq : lambertW (z α) / (z α * (lambertW (z α) + 1)) * ((V + α * V * P) * Real.exp (α * P)) =
      gFunc' P V α := by
    unfold gFunc' yFunc gFunc
    have hgpos : 0 < lambertW (z α) := lambertW_pos hzpos
    have hden1 : α * (lambertW (z α) / α) + 1 ≠ 0 := by
      have : α * (lambertW (z α) / α) = lambertW (z α) := by field_simp
      rw [this]; linarith
    have hden2 : z α * (lambertW (z α) + 1) ≠ 0 := mul_ne_zero hzpos.ne' (by linarith)
    simp only [z]
    field_simp [hα.ne', hV.ne', Real.exp_ne_zero (α * P), hden1, hden2]
    ring
  rwa [heq] at hcomp

theorem hasDerivAt_yFunc {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) :
    HasDerivAt (yFunc P V) (yFunc P V α * (P - yFunc P V α) / (α * yFunc P V α + 1)) α := by
  have h := (hasDerivAt_gFunc (P := P) hV hα).div (hasDerivAt_id α) hα.ne'
  simp only [id_eq] at h
  have heq : (gFunc' P V α * α - gFunc P V α * 1) / α ^ 2 =
      yFunc P V α * (P - yFunc P V α) / (α * yFunc P V α + 1) := by
    unfold gFunc'
    have hg := gFunc_eq_mul_yFunc (P := P) (V := V) hα
    have hypos := yFunc_pos (P := P) hV hα
    have hden : α * yFunc P V α + 1 ≠ 0 := by
      have : 0 < α * yFunc P V α := mul_pos hα hypos
      linarith
    rw [hg]
    field_simp [hα.ne', hden]
    ring
  rwa [heq] at h

theorem hasDerivAt_gFunc' {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) :
    HasDerivAt (gFunc' P V) (gFunc'' P V α) α := by
  have hy := hasDerivAt_yFunc (P := P) hV hα
  have hypos := yFunc_pos (P := P) hV hα
  have hden : α * yFunc P V α + 1 ≠ 0 := by
    have : 0 < α * yFunc P V α := mul_pos hα hypos
    linarith
  have hnum : HasDerivAt (fun t => yFunc P V t * (t * P + 1))
      ((yFunc P V α * (P - yFunc P V α) / (α * yFunc P V α + 1)) * (α * P + 1) +
        yFunc P V α * P) α := by
    have hlin : HasDerivAt (fun t => t * P + 1) P α := by
      simpa using ((hasDerivAt_id α).mul_const P).add_const (1 : ℝ)
    exact hy.mul hlin
  have hbot : HasDerivAt (fun t => t * yFunc P V t + 1)
      (yFunc P V α + α * (yFunc P V α * (P - yFunc P V α) / (α * yFunc P V α + 1))) α := by
    have hmul := (hasDerivAt_id α).mul hy
    simpa [one_mul] using hmul.add_const (1 : ℝ)
  have hq := hnum.div hbot hden
  have heq : (((yFunc P V α * (P - yFunc P V α) / (α * yFunc P V α + 1)) * (α * P + 1) +
        yFunc P V α * P) * (α * yFunc P V α + 1) -
      yFunc P V α * (α * P + 1) *
        (yFunc P V α + α * (yFunc P V α * (P - yFunc P V α) / (α * yFunc P V α + 1)))) /
      (α * yFunc P V α + 1) ^ 2 = gFunc'' P V α := by
    unfold gFunc''
    field_simp [hden]
    ring
  rwa [heq] at hq

/-- Sign of `g''(α)` on `(0, ∞)` when `P < V`: strictly negative (`g` strictly concave). -/
lemma gFunc''_neg_of_P_lt_V {P V α : ℝ} (hP : 0 < P) (hV : 0 < V) (hα : 0 < α) (hPV : P < V) :
    gFunc'' P V α < 0 := by
  unfold gFunc''
  have hy := yFunc_pos (P := P) hV hα
  have hgt := yFunc_gt_P_of_P_lt_V hV hα hPV
  have hnum : yFunc P V α * (P - yFunc P V α) * (α * (P + yFunc P V α) + 2) < 0 := by
    have h1 : yFunc P V α * (P - yFunc P V α) < 0 :=
      mul_neg_of_pos_of_neg hy (by linarith)
    have h2 : 0 < α * (P + yFunc P V α) + 2 := by nlinarith
    exact mul_neg_of_neg_of_pos h1 h2
  have hden : 0 < (α * yFunc P V α + 1) ^ 3 := by
    have : 0 < α * yFunc P V α + 1 := by nlinarith
    positivity
  exact div_neg_of_neg_of_pos hnum hden

/-- Sign of `g''(α)` on `(0, ∞)` when `V < P`: strictly positive (`g` strictly convex). -/
lemma gFunc''_pos_of_V_lt_P {P V α : ℝ} (hV : 0 < V) (hα : 0 < α) (hVP : V < P) :
    0 < gFunc'' P V α := by
  unfold gFunc''
  have hy := yFunc_pos (P := P) hV hα
  have hlt := yFunc_lt_P_of_V_lt_P hV hα hVP
  have hnum : 0 < yFunc P V α * (P - yFunc P V α) * (α * (P + yFunc P V α) + 2) := by
    have h1 : 0 < yFunc P V α * (P - yFunc P V α) := mul_pos hy (by linarith)
    have h2 : 0 < α * (P + yFunc P V α) + 2 := by nlinarith
    exact mul_pos h1 h2
  have hden : 0 < (α * yFunc P V α + 1) ^ 3 := by
    have : 0 < α * yFunc P V α + 1 := by nlinarith
    positivity
  exact div_pos hnum hden

/-- The Vandermonde elimination determinant:
`Δ_g(α₁, α₂, α₃) = (α₃ - α₂) g(α₁) + (α₁ - α₃) g(α₂) + (α₂ - α₁) g(α₃)`. -/
noncomputable def Δg (P V α₁ α₂ α₃ : ℝ) : ℝ :=
  (α₃ - α₂) * gFunc P V α₁ + (α₁ - α₃) * gFunc P V α₂ + (α₂ - α₁) * gFunc P V α₃

/-- **Lemma I.1(3): Strict nonvanishing of `Δ_g(α₁, α₂, α₃)` for `0 < α₁ < α₂ < α₃` and `P ≠ V`.** -/
theorem vandermonde_g_ne_zero {P V α₁ α₂ α₃ : ℝ} (hP : 0 < P) (hV : 0 < V) (hPV : P ≠ V)
    (hα₁ : 0 < α₁) (h12 : α₁ < α₂) (h23 : α₂ < α₃) :
    Δg P V α₁ α₂ α₃ ≠ 0 := by
  have hcont_g : ∀ a b : ℝ, 0 < a → a < b → ContinuousOn (gFunc P V) (Set.Icc a b) := by
    intro a b ha _ x hx
    exact (hasDerivAt_gFunc (P := P) hV (lt_of_lt_of_le ha hx.1)).continuousAt.continuousWithinAt
  have hcont_g' : ∀ a b : ℝ, 0 < a → a < b → ContinuousOn (gFunc' P V) (Set.Icc a b) := by
    intro a b ha _ x hx
    exact (hasDerivAt_gFunc' (P := P) hV (lt_of_lt_of_le ha hx.1)).continuousAt.continuousWithinAt
  -- Apply MVT to g on [α₁, α₂] and [α₂, α₃]
  obtain ⟨c₁, hc₁, hslope₁⟩ := exists_hasDerivAt_eq_slope (gFunc P V) (gFunc' P V) h12
    (hcont_g α₁ α₂ hα₁ h12)
    (fun x hx => hasDerivAt_gFunc (P := P) hV (lt_trans hα₁ hx.1))
  obtain ⟨c₂, hc₂, hslope₂⟩ := exists_hasDerivAt_eq_slope (gFunc P V) (gFunc' P V) h23
    (hcont_g α₂ α₃ (lt_trans hα₁ h12) h23)
    (fun x hx => hasDerivAt_gFunc (P := P) hV (lt_trans (lt_trans hα₁ h12) hx.1))
  have hc₁_pos : 0 < c₁ := lt_trans hα₁ hc₁.1
  have hc12 : c₁ < c₂ := lt_trans hc₁.2 hc₂.1
  -- Apply MVT to g' on [c₁, c₂]
  obtain ⟨ξ, hξ, hslope''⟩ := exists_hasDerivAt_eq_slope (gFunc' P V) (gFunc'' P V) hc12
    (hcont_g' c₁ c₂ hc₁_pos hc12)
    (fun x hx => hasDerivAt_gFunc' (P := P) hV (lt_trans hc₁_pos hx.1))
  have hξ_pos : 0 < ξ := lt_trans hc₁_pos hξ.1
  -- Relate `Δg` to the difference of slopes `g'(c₂) - g'(c₁)`
  have hΔ : Δg P V α₁ α₂ α₃ =
      (α₃ - α₂) * (α₂ - α₁) * (gFunc' P V c₂ - gFunc' P V c₁) := by
    rw [hslope₁, hslope₂]
    unfold Δg
    have h1 : α₂ - α₁ ≠ 0 := sub_ne_zero.mpr h12.ne'
    have h2 : α₃ - α₂ ≠ 0 := sub_ne_zero.mpr h23.ne'
    field_simp [h1, h2]
    ring
  have hdiff : gFunc' P V c₂ - gFunc' P V c₁ = gFunc'' P V ξ * (c₂ - c₁) := by
    have hcne : c₂ - c₁ ≠ 0 := sub_ne_zero.mpr hc12.ne'
    rw [hslope'', div_mul_cancel₀ _ hcne]
  rw [hΔ, hdiff]
  have hpos1 : (α₃ - α₂) * (α₂ - α₁) ≠ 0 :=
    mul_ne_zero (sub_ne_zero.mpr h23.ne') (sub_ne_zero.mpr h12.ne')
  have hpos2 : c₂ - c₁ ≠ 0 := sub_ne_zero.mpr hc12.ne'
  have hg''ne : gFunc'' P V ξ ≠ 0 := by
    rcases lt_or_gt_of_ne hPV with hlt | hgt
    · exact (gFunc''_neg_of_P_lt_V hP hV hξ_pos hlt).ne
    · exact (gFunc''_pos_of_V_lt_P hV hξ_pos hgt).ne'
  exact mul_ne_zero hpos1 (mul_ne_zero hg''ne hpos2)

/-- Ordered core of Theorem I.2(2): for `0 < r₁ < r₂ < r₃` rational and `P ≠ V`,
not all three `y(rᵢ)` are algebraic (Hermite–Lindemann alone). -/
lemma universal_three_rational_ordered_HL (hHL : HermiteLindemann) {P V : ℝ} (hP : 0 < P)
    (hV : 0 < V) (hPV : P ≠ V) {r₁ r₂ r₃ : ℚ}
    (hr₁ : 0 < (r₁ : ℝ)) (h12 : (r₁ : ℝ) < (r₂ : ℝ)) (h23 : (r₂ : ℝ) < (r₃ : ℝ)) :
    ¬ (IsAlgebraic ℚ (yFunc P V (r₁ : ℝ)) ∧ IsAlgebraic ℚ (yFunc P V (r₂ : ℝ)) ∧
        IsAlgebraic ℚ (yFunc P V (r₃ : ℝ))) := by
  rintro ⟨hy₁, hy₂, hy₃⟩
  have hr₂ : 0 < (r₂ : ℝ) := lt_trans hr₁ h12
  have hr₃ : 0 < (r₃ : ℝ) := lt_trans hr₂ h23
  set α₁ : ℝ := (r₁ : ℝ)
  set α₂ : ℝ := (r₂ : ℝ)
  set α₃ : ℝ := (r₃ : ℝ)
  set y₁ := yFunc P V α₁
  set y₂ := yFunc P V α₂
  set y₃ := yFunc P V α₃
  have hy₁pos : 0 < y₁ := yFunc_pos (P := P) hV hr₁
  have hy₂pos : 0 < y₂ := yFunc_pos (P := P) hV hr₂
  have hy₃pos : 0 < y₃ := yFunc_pos (P := P) hV hr₃
  have e1 := eq_yFunc_log (P := P) hV hr₁
  have e2 := eq_yFunc_log (P := P) hV hr₂
  have e3 := eq_yFunc_log (P := P) hV hr₃
  -- Eliminate P and log V simultaneously
  have helim : Δg P V α₁ α₂ α₃ + (α₃ - α₂) * Real.log y₁ +
      (α₁ - α₃) * Real.log y₂ + (α₂ - α₁) * Real.log y₃ = 0 := by
    unfold Δg
    rw [gFunc_eq_mul_yFunc hr₁, gFunc_eq_mul_yFunc hr₂, gFunc_eq_mul_yFunc hr₃]
    linear_combination (α₃ - α₂) * e1 + (α₁ - α₃) * e2 + (α₂ - α₁) * e3
  -- Common denominator D for r₁, r₂, r₃
  set D : ℕ := r₁.den * r₂.den * r₃.den
  have hDpos : 0 < D := Nat.mul_pos (Nat.mul_pos r₁.den_pos r₂.den_pos) r₃.den_pos
  have hDposR : (0 : ℝ) < (D : ℝ) := Nat.cast_pos.mpr hDpos
  set n₁ : ℤ := r₁.num * (r₂.den : ℤ) * (r₃.den : ℤ)
  set n₂ : ℤ := r₂.num * (r₁.den : ℤ) * (r₃.den : ℤ)
  set n₃ : ℤ := r₃.num * (r₁.den : ℤ) * (r₂.den : ℤ)
  have hn₁ : (D : ℝ) * α₁ = (n₁ : ℝ) := by
    have hm : (r₁ : ℝ) * (r₁.den : ℝ) = (r₁.num : ℝ) := by exact_mod_cast Rat.mul_den_eq_num r₁
    simp only [D, n₁, α₁]; push_cast
    linear_combination (r₂.den : ℝ) * (r₃.den : ℝ) * hm
  have hn₂ : (D : ℝ) * α₂ = (n₂ : ℝ) := by
    have hm : (r₂ : ℝ) * (r₂.den : ℝ) = (r₂.num : ℝ) := by exact_mod_cast Rat.mul_den_eq_num r₂
    simp only [D, n₂, α₂]; push_cast
    linear_combination (r₁.den : ℝ) * (r₃.den : ℝ) * hm
  have hn₃ : (D : ℝ) * α₃ = (n₃ : ℝ) := by
    have hm : (r₃ : ℝ) * (r₃.den : ℝ) = (r₃.num : ℝ) := by exact_mod_cast Rat.mul_den_eq_num r₃
    simp only [D, n₃, α₃]; push_cast
    linear_combination (r₁.den : ℝ) * (r₂.den : ℝ) * hm
  set m₁ : ℤ := n₃ - n₂
  set m₂ : ℤ := n₁ - n₃
  set m₃ : ℤ := n₂ - n₁
  set X : ℝ := -(D : ℝ) * Δg P V α₁ α₂ α₃ with hXdef
  have hXeq : X = (m₁ : ℝ) * Real.log y₁ + (m₂ : ℝ) * Real.log y₂ + (m₃ : ℝ) * Real.log y₃ := by
    simp only [hXdef, m₁, m₂, m₃]; push_cast
    linear_combination -(D : ℝ) * helim + (Real.log y₂ - Real.log y₃) * hn₁ +
      (Real.log y₃ - Real.log y₁) * hn₂ + (Real.log y₁ - Real.log y₂) * hn₃
  have hΔne : Δg P V α₁ α₂ α₃ ≠ 0 := vandermonde_g_ne_zero hP hV hPV hr₁ h12 h23
  have hXne : X ≠ 0 := mul_ne_zero (neg_ne_zero.mpr hDposR.ne') hΔne
  have hΔalg : IsAlgebraic ℚ (Δg P V α₁ α₂ α₃) := by
    unfold Δg
    rw [gFunc_eq_mul_yFunc hr₁, gFunc_eq_mul_yFunc hr₂, gFunc_eq_mul_yFunc hr₃]
    exact alg_add
      (alg_add (alg_mul (alg_sub (alg_rat r₃) (alg_rat r₂)) (alg_mul (alg_rat r₁) hy₁))
        (alg_mul (alg_sub (alg_rat r₁) (alg_rat r₃)) (alg_mul (alg_rat r₂) hy₂)))
      (alg_mul (alg_sub (alg_rat r₂) (alg_rat r₁)) (alg_mul (alg_rat r₃) hy₃))
  have hXalg : IsAlgebraic ℚ X := alg_mul (alg_neg (alg_nat D)) hΔalg
  have hexp : Real.exp X = y₁ ^ m₁ * y₂ ^ m₂ * y₃ ^ m₃ := by
    rw [hXeq, Real.exp_add, Real.exp_add,
      exp_int_mul_log hy₁pos, exp_int_mul_log hy₂pos, exp_int_mul_log hy₃pos]
  have hexp_alg : IsAlgebraic ℚ (Real.exp X) := by
    rw [hexp]
    exact alg_mul (alg_mul (alg_zpow hy₁ m₁) (alg_zpow hy₂ m₂)) (alg_zpow hy₃ m₃)
  exact hHL X hXalg hXne hexp_alg

/-- Unordered version of Theorem I.2(2) for any three distinct positive rationals. -/
theorem universal_three_rational_yFunc_HL (hHL : HermiteLindemann) {P V : ℝ} (hP : 0 < P)
    (hV : 0 < V) (hPV : P ≠ V) {r₁ r₂ r₃ : ℚ}
    (hr₁ : 0 < (r₁ : ℝ)) (hr₂ : 0 < (r₂ : ℝ)) (hr₃ : 0 < (r₃ : ℝ))
    (h12 : r₁ ≠ r₂) (h13 : r₁ ≠ r₃) (h23 : r₂ ≠ r₃) :
    ¬ (IsAlgebraic ℚ (yFunc P V (r₁ : ℝ)) ∧ IsAlgebraic ℚ (yFunc P V (r₂ : ℝ)) ∧
        IsAlgebraic ℚ (yFunc P V (r₃ : ℝ))) := by
  rintro ⟨h1, h2, h3⟩
  have h12' : (r₁ : ℝ) ≠ (r₂ : ℝ) := by exact_mod_cast h12
  have h13' : (r₁ : ℝ) ≠ (r₃ : ℝ) := by exact_mod_cast h13
  have h23' : (r₂ : ℝ) ≠ (r₃ : ℝ) := by exact_mod_cast h23
  rcases lt_or_gt_of_ne h12' with h12lt | h21lt
  · rcases lt_or_gt_of_ne h23' with h23lt | h32lt
    · exact universal_three_rational_ordered_HL hHL hP hV hPV hr₁ h12lt h23lt ⟨h1, h2, h3⟩
    · rcases lt_or_gt_of_ne h13' with h13lt | h31lt
      · exact universal_three_rational_ordered_HL hHL hP hV hPV hr₁ h13lt h32lt ⟨h1, h3, h2⟩
      · exact universal_three_rational_ordered_HL hHL hP hV hPV hr₃ h31lt h12lt ⟨h3, h1, h2⟩
  · rcases lt_or_gt_of_ne h13' with h13lt | h31lt
    · exact universal_three_rational_ordered_HL hHL hP hV hPV hr₂ h21lt h13lt ⟨h2, h1, h3⟩
    · rcases lt_or_gt_of_ne h23' with h23lt | h32lt
      · exact universal_three_rational_ordered_HL hHL hP hV hPV hr₂ h23lt h31lt ⟨h2, h3, h1⟩
      · exact universal_three_rational_ordered_HL hHL hP hV hPV hr₃ h32lt h21lt ⟨h3, h2, h1⟩

/-- **Universal Two-Point Algebraicity Bound (Strip 2 `M_q`, Hermite–Lindemann alone!):**
For ANY `a, b > 0` with `a^b ≠ a*b` and ANY three distinct rational ranks `q₁, q₂, q₃ ∈ (0, 1)`,
at least one of `M_{q₁}(a, b)`, `M_{q₂}(a, b)`, `M_{q₃}(a, b)` is transcendental. -/
theorem universal_three_rational_M_HL (hHL : HermiteLindemann) {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hoff : a ^ b ≠ a * b) {q₁ q₂ q₃ : ℚ}
    (hq₁ : 0 < (q₁ : ℝ)) (hq₁' : (q₁ : ℝ) < 1)
    (hq₂ : 0 < (q₂ : ℝ)) (hq₂' : (q₂ : ℝ) < 1)
    (hq₃ : 0 < (q₃ : ℝ)) (hq₃' : (q₃ : ℝ) < 1)
    (h12 : q₁ ≠ q₂) (h13 : q₁ ≠ q₃) (h23 : q₂ ≠ q₃) :
    ¬ (IsAlgebraic ℚ (M (q₁ : ℝ) a b) ∧ IsAlgebraic ℚ (M (q₂ : ℝ) a b) ∧
        IsAlgebraic ℚ (M (q₃ : ℝ) a b)) := by
  set r₁ : ℚ := (1 - q₁) / q₁
  set r₂ : ℚ := (1 - q₂) / q₂
  set r₃ : ℚ := (1 - q₃) / q₃
  have hα₁ : (r₁ : ℝ) = α (q₁ : ℝ) := (α_rat_eq q₁).symm
  have hα₂ : (r₂ : ℝ) = α (q₂ : ℝ) := (α_rat_eq q₂).symm
  have hα₃ : (r₃ : ℝ) = α (q₃ : ℝ) := (α_rat_eq q₃).symm
  have hr₁ : 0 < (r₁ : ℝ) := hα₁ ▸ α_pos hq₁ hq₁'
  have hr₂ : 0 < (r₂ : ℝ) := hα₂ ▸ α_pos hq₂ hq₂'
  have hr₃ : 0 < (r₃ : ℝ) := hα₃ ▸ α_pos hq₃ hq₃'
  have hr12 : r₁ ≠ r₂ := fun h => h12 (by
    have h' : α (q₁ : ℝ) = α (q₂ : ℝ) := by rw [← hα₁, ← hα₂, h]
    exact_mod_cast α_inj hq₁ hq₂ h')
  have hr13 : r₁ ≠ r₃ := fun h => h13 (by
    have h' : α (q₁ : ℝ) = α (q₃ : ℝ) := by rw [← hα₁, ← hα₃, h]
    exact_mod_cast α_inj hq₁ hq₃ h')
  have hr23 : r₂ ≠ r₃ := fun h => h23 (by
    have h' : α (q₂ : ℝ) = α (q₃ : ℝ) := by rw [← hα₂, ← hα₃, h]
    exact_mod_cast α_inj hq₂ hq₃ h')
  have hmain := universal_three_rational_yFunc_HL hHL (mul_pos ha hb) (Real.rpow_pos_of_pos ha b)
    hoff.symm hr₁ hr₂ hr₃ hr12 hr13 hr23
  rw [hα₁, hα₂, hα₃, yFunc_eq_M, yFunc_eq_M, yFunc_eq_M] at hmain
  exact hmain

/-- **Universal Two-Point Algebraicity Bound (Strip 1 `A_q`, Hermite–Lindemann alone!):**
For ANY `a, b > 0` with `a + b ≠ a * b` and ANY three distinct rational ranks `q₁, q₂, q₃ ∈ (0, 1)`,
at least one of `A_{q₁}(a, b)`, `A_{q₂}(a, b)`, `A_{q₃}(a, b)` is transcendental. -/
theorem universal_three_rational_A_HL (hHL : HermiteLindemann) {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (hoff : a + b ≠ a * b) {q₁ q₂ q₃ : ℚ}
    (hq₁ : 0 < (q₁ : ℝ)) (hq₁' : (q₁ : ℝ) < 1)
    (hq₂ : 0 < (q₂ : ℝ)) (hq₂' : (q₂ : ℝ) < 1)
    (hq₃ : 0 < (q₃ : ℝ)) (hq₃' : (q₃ : ℝ) < 1)
    (h12 : q₁ ≠ q₂) (h13 : q₁ ≠ q₃) (h23 : q₂ ≠ q₃) :
    ¬ (IsAlgebraic ℚ (A (q₁ : ℝ) a b) ∧ IsAlgebraic ℚ (A (q₂ : ℝ) a b) ∧
        IsAlgebraic ℚ (A (q₃ : ℝ) a b)) := by
  set r₁ : ℚ := (1 - q₁) / q₁
  set r₂ : ℚ := (1 - q₂) / q₂
  set r₃ : ℚ := (1 - q₃) / q₃
  have hα₁ : (r₁ : ℝ) = α (q₁ : ℝ) := (α_rat_eq q₁).symm
  have hα₂ : (r₂ : ℝ) = α (q₂ : ℝ) := (α_rat_eq q₂).symm
  have hα₃ : (r₃ : ℝ) = α (q₃ : ℝ) := (α_rat_eq q₃).symm
  have hr₁ : 0 < (r₁ : ℝ) := hα₁ ▸ α_pos hq₁ hq₁'
  have hr₂ : 0 < (r₂ : ℝ) := hα₂ ▸ α_pos hq₂ hq₂'
  have hr₃ : 0 < (r₃ : ℝ) := hα₃ ▸ α_pos hq₃ hq₃'
  have hr12 : r₁ ≠ r₂ := fun h => h12 (by
    have h' : α (q₁ : ℝ) = α (q₂ : ℝ) := by rw [← hα₁, ← hα₂, h]
    exact_mod_cast α_inj hq₁ hq₂ h')
  have hr13 : r₁ ≠ r₃ := fun h => h13 (by
    have h' : α (q₁ : ℝ) = α (q₃ : ℝ) := by rw [← hα₁, ← hα₃, h]
    exact_mod_cast α_inj hq₁ hq₃ h')
  have hr23 : r₂ ≠ r₃ := fun h => h23 (by
    have h' : α (q₂ : ℝ) = α (q₃ : ℝ) := by rw [← hα₂, ← hα₃, h]
    exact_mod_cast α_inj hq₂ hq₃ h')
  have hmain := universal_three_rational_yFunc_HL hHL (add_pos ha hb) (mul_pos ha hb)
    hoff hr₁ hr₂ hr₃ hr12 hr13 hr23
  rw [hα₁, hα₂, hα₃, yFunc_eq_A, yFunc_eq_A, yFunc_eq_A] at hmain
  exact hmain

/-! ### Part 3: Arbitrary-Height Schanuel `π`-Tower Independence -/

/-- Matroid-rank-to-algebraic-independence upgrade: if `z : Fin m → ℂ` is `ℚ`-linearly
independent and all `zᵢ, exp(zᵢ)` are algebraic over `ℚ[range f]` for `f : Fin m → ℂ`,
then Schanuel forces `AlgebraicIndependent ℚ f`. -/
lemma algebraicIndependent_of_schanuel (hS : SchanuelConjecture) {m : ℕ}
    (z f : Fin m → ℂ) (hz : LinearIndependent ℚ z)
    (h1 : ∀ i, Cl (Set.range f) (z i))
    (h2 : ∀ i, Cl (Set.range f) (Complex.exp (z i))) :
    AlgebraicIndependent ℚ f := by
  set S : Set ℂ := Set.range f with hSdef
  set M := AlgebraicIndependent.matroid ℚ ℂ with hMdef
  obtain ⟨I, hIsub, hIind, hIcard⟩ := hS m z hz
  have hall : ∀ y ∈ I, IsAlgebraic (Algebra.adjoin ℚ S) y := by
    intro y hy
    rcases hIsub hy with ⟨j, rfl⟩ | ⟨j, rfl⟩
    · exact h1 j
    · exact h2 j
  have hIcl : I ⊆ M.closure S := by
    rw [hMdef, AlgebraicIndependent.matroid_closure_eq]
    intro y hy
    exact (Subalgebra.mem_algebraicClosure _ _).mpr (hall y hy)
  have hSfin : S.Finite := Set.finite_range f
  have hS_le : S.encard ≤ m := by
    rw [hSdef, ← Set.image_univ]
    calc (f '' Set.univ).encard ≤ (Set.univ : Set (Fin m)).encard := Set.encard_image_le f _
      _ = m := by simp
  have hm_le_eRk : (m : ℕ∞) ≤ M.eRk S := by
    calc (m : ℕ∞) = I.encard := hIcard.symm
      _ ≤ M.eRk (M.closure S) :=
          (AlgebraicIndependent.matroid_indep_iff.mpr hIind).encard_le_eRk_of_subset hIcl
      _ = M.eRk S := M.eRk_closure_eq S
  have heRk_le_S : M.eRk S ≤ S.encard := M.eRk_le_encard S
  have hS_eq_m : S.encard = m := le_antisymm hS_le (hm_le_eRk.trans heRk_le_S)
  have heRk_eq_S : M.eRk S = S.encard := le_antisymm heRk_le_S (hS_eq_m.symm ▸ hm_le_eRk)
  -- S is independent in M
  have hSind : M.Indep S := by
    obtain ⟨B, hB⟩ := M.exists_isBasis' S
    have hBsub : B ⊆ S := hB.subset
    have hBcard : B.encard = S.encard := by
      rw [hB.encard_eq_eRk, heRk_eq_S]
    have hBeq : B = S := (hSfin.subset hBsub).eq_of_subset_of_encard_le hBsub hBcard.ge
    rw [← hBeq]
    exact hB.indep
  have hSindOn : AlgebraicIndepOn ℚ id S := AlgebraicIndependent.matroid_indep_iff.mp hSind
  -- f is injective because |(range f)| = m = |Fin m|
  have hfinj : Function.Injective f := by
    have hcard : (Finset.univ.image f).card = (Finset.univ : Finset (Fin m)).card := by
      have h1 : (S.encard).toNat = m := by rw [hS_eq_m]; simp
      have h2 : S = ↑(Finset.univ.image f) := by ext x; simp [hSdef]
      rw [h2, Set.encard_coe_eq_coe_finsetCard] at h1
      simpa using h1
    have hinjOn : Set.InjOn f ↑(Finset.univ : Finset (Fin m)) := Finset.card_image_iff.mp hcard
    intro x y hxy
    exact hinjOn (Finset.mem_coe.mpr (Finset.mem_univ x))
      (Finset.mem_coe.mpr (Finset.mem_univ y)) hxy
  -- Convert AlgebraicIndepOn ℚ id (range f) + Injective f into AlgebraicIndependent ℚ f
  let e : Fin m ≃ S := Equiv.ofInjective f hfinj
  intro p q hpq
  have hren : MvPolynomial.aeval (fun x : S => id (x : ℂ)) (MvPolynomial.rename e p) =
      MvPolynomial.aeval (fun x : S => id (x : ℂ)) (MvPolynomial.rename e q) := by
    rw [MvPolynomial.aeval_rename, MvPolynomial.aeval_rename]
    exact hpq
  exact MvPolynomial.rename_injective e e.injective (hSindOn hren)

/-- The `(n + 1)`-element `π`-tower family:
index `0 ↦ log π`, index `k ↦ piTower k` for `1 ≤ k ≤ n`. -/
noncomputable def piTowerFamily (n : ℕ) : Fin (n + 1) → ℂ := fun j =>
  if j.val = 0 then ((Real.log Real.pi : ℝ) : ℂ)
  else (piTower j.val : ℂ)

lemma piTowerFamily_zero (n : ℕ) : piTowerFamily n 0 = ((Real.log Real.pi : ℝ) : ℂ) := by
  simp [piTowerFamily]

lemma piTowerFamily_succ (n : ℕ) (k : Fin n) :
    piTowerFamily n k.succ = (piTower (k.val + 1) : ℂ) := by
  simp [piTowerFamily]

/-- **Theorem III.1 (Arbitrary-Height Schanuel `π`-Tower Independence):**
Under Schanuel's Conjecture, for every `n ≥ 1`, the `(n + 1)` complex numbers
`log π, π, π^π, ..., piTower n` are algebraically independent over `ℚ`. -/
theorem schanuel_piTower_indep (hS : SchanuelConjecture) :
    ∀ (n : ℕ), 1 ≤ n → AlgebraicIndependent ℚ (piTowerFamily n)
  | 0, hn => absurd hn (by decide)
  | 1, _ => by
    -- Base case n = 1: z = (i * π, log π), f = (log π, π)
    let z : Fin 2 → ℂ := ![Complex.I * (Real.pi : ℂ), ((Real.log Real.pi : ℝ) : ℂ)]
    have hz : LinearIndependent ℚ z := by
      rw [Fintype.linearIndependent_iff]
      intro g hg
      rw [Fin.sum_univ_two] at hg
      simp only [z, Matrix.cons_val_zero, Matrix.cons_val_one, Rat.smul_def] at hg
      have hre := congrArg Complex.re hg
      have him := congrArg Complex.im hg
      simp at hre him
      have g0 : g 0 = 0 := him
      have g1 : g 1 = 0 := by
        rcases hre with h | h | h
        · exact h
        · linarith [Real.pi_gt_three]
        · linarith [Real.pi_gt_three]
      intro i; fin_cases i
      · exact g0
      · exact g1
    have hLmem : ((Real.log Real.pi : ℝ) : ℂ) ∈ Set.range (piTowerFamily 1) :=
      ⟨0, piTowerFamily_zero 1⟩
    have hpimem : (Real.pi : ℂ) ∈ Set.range (piTowerFamily 1) :=
      ⟨1, by simpa [piTower_one] using piTowerFamily_succ 1 0⟩
    refine algebraicIndependent_of_schanuel hS z (piTowerFamily 1) hz ?_ ?_
    · intro i; fin_cases i
      · exact cl_mul (cl_of_alg isAlgebraic_I) (cl_of_mem hpimem)
      · exact cl_of_mem hLmem
    · intro i; fin_cases i
      · show Cl _ (Complex.exp (Complex.I * (Real.pi : ℂ)))
        rw [mul_comm, Complex.exp_pi_mul_I]
        exact cl_neg (cl_ofReal alg_one)
      · exact cl_exp_log Real.pi_pos (cl_of_mem hpimem)
  | n + 2, _ => by
    have ih : AlgebraicIndependent ℚ (piTowerFamily (n + 1)) :=
      schanuel_piTower_indep hS (n + 1) (Nat.succ_le_succ (Nat.zero_le n))
    -- Construct z : Fin (n + 3) → ℂ:
    -- z 0 = i * π, z (k + 1) = piTower k * log π  (0 ≤ k ≤ n + 1)
    let z : Fin (n + 3) → ℂ := fun j =>
      if h : j.val = 0 then Complex.I * (Real.pi : ℂ)
      else ((piTower (j.val - 1) * Real.log Real.pi : ℝ) : ℂ)
    have hz : LinearIndependent ℚ z := by
      rw [Fintype.linearIndependent_iff]
      intro g hg
      -- Split off j = 0 from the sum
      rw [Fin.sum_univ_succ] at hg
      have hz0 : z 0 = Complex.I * (Real.pi : ℂ) := by simp [z]
      have hzs : ∀ k : Fin (n + 2), z k.succ = ((piTower k.val * Real.log Real.pi : ℝ) : ℂ) := by
        intro k; simp [z]
      simp only [hz0, hzs, Rat.smul_def] at hg
      -- Rewrite the real sum as a single `ofReal`
      have hsum_real : (∑ k : Fin (n + 2), ((g k.succ : ℚ) : ℂ) *
          ((piTower k.val * Real.log Real.pi : ℝ) : ℂ)) =
          ((∑ k : Fin (n + 2), (g k.succ : ℝ) * (piTower k.val * Real.log Real.pi) : ℝ) : ℂ) := by
        push_cast; rfl
      rw [hsum_real] at hg
      -- Imaginary part forces g 0 = 0
      have him := congrArg Complex.im hg
      simp at him
      have hg0 : g 0 = 0 := him
      -- Real part: (∑ k : Fin (n + 2), (g k.succ : ℝ) * piTower k) * log π = 0
      have hre := congrArg Complex.re hg
      simp at hre
      have hLne : Real.log Real.pi ≠ 0 :=
        (Real.log_pos (by linarith [Real.pi_gt_three])).ne'
      have hfac : (∑ k : Fin (n + 2), (g k.succ : ℝ) * piTower k.val) * Real.log Real.pi = 0 := by
        rw [Finset.sum_mul]
        convert hre using 1
        refine Finset.sum_congr rfl (fun k _ => ?_)
        ring
      have hlin : ∑ k : Fin (n + 2), (g k.succ : ℝ) * piTower k.val = 0 :=
        (mul_eq_zero.mp hfac).resolve_right hLne
      -- Split k = 0 (piTower 0 = 1) from k.succ (piTower (k+1))
      rw [Fin.sum_univ_succ] at hlin
      simp only [Fin.val_zero, Fin.val_succ, piTower_zero, mul_one] at hlin
      -- Build linear MvPolynomial over ℚ in `Fin (n + 2)` variables evaluated at `piTowerFamily (n + 1)`
      let P : MvPolynomial (Fin (n + 2)) ℚ :=
        MvPolynomial.C (g (0 : Fin (n + 2)).succ) +
          ∑ k : Fin (n + 1), MvPolynomial.C (g k.succ.succ) * MvPolynomial.X k.succ
      have hPeval : MvPolynomial.aeval (piTowerFamily (n + 1)) P = 0 := by
        simp only [P, map_add, map_sum, map_mul, MvPolynomial.aeval_C, MvPolynomial.aeval_X,
          piTowerFamily_succ]
        have hlinC : (((g (0 : Fin (n + 2)).succ : ℝ) +
            ∑ k : Fin (n + 1), (g k.succ.succ : ℝ) * piTower (k.val + 1) : ℝ) : ℂ) = 0 := by
          rw [hlin, Complex.ofReal_zero]
        simpa [Complex.ofReal_add, Complex.ofReal_sum, Complex.ofReal_mul] using hlinC
      have hPzero : P = 0 := ih (hPeval.trans (map_zero _).symm)
      -- Extract all coefficients of P = 0
      have hg1 : g (0 : Fin (n + 2)).succ = 0 := by
        have hc := congrArg (MvPolynomial.coeff 0) hPzero
        simp only [P, MvPolynomial.coeff_add, MvPolynomial.coeff_C, MvPolynomial.coeff_sum,
          MvPolynomial.coeff_C_mul, MvPolynomial.coeff_X, MvPolynomial.coeff_zero,
          ↓reduceIte] at hc
        have hsum0 : ∑ k : Fin (n + 1), g k.succ.succ *
            (if Finsupp.single k.succ 1 = (0 : Fin (n + 2) →₀ ℕ) then (1 : ℚ) else 0) = 0 := by
          refine Finset.sum_eq_zero (fun k _ => ?_)
          have hne : Finsupp.single k.succ (1 : ℕ) ≠ 0 := Finsupp.single_ne_zero.mpr one_ne_zero
          simp [hne]
        linarith
      have hgk : ∀ k : Fin (n + 1), g k.succ.succ = 0 := by
        intro k
        have hc := congrArg (MvPolynomial.coeff (Finsupp.single k.succ 1)) hPzero
        simp only [P, MvPolynomial.coeff_add, MvPolynomial.coeff_C, MvPolynomial.coeff_sum,
          MvPolynomial.coeff_C_mul, MvPolynomial.coeff_X, MvPolynomial.coeff_zero] at hc
        have h0ne : (0 : Fin (n + 2) →₀ ℕ) ≠ Finsupp.single k.succ 1 :=
          (Finsupp.single_ne_zero.mpr one_ne_zero).symm
        simp only [h0ne, ↓reduceIte, zero_add] at hc
        have hsum : ∑ j : Fin (n + 1), g j.succ.succ *
            (if Finsupp.single j.succ 1 = Finsupp.single k.succ 1 then (1 : ℚ) else 0) =
            g k.succ.succ := by
          rw [Finset.sum_eq_single k]
          · simp
          · intro j _ hjk
            have hne : Finsupp.single j.succ (1 : ℕ) ≠ Finsupp.single k.succ 1 := by
              intro heq
              have := congrArg (fun f => f j.succ) heq
              simp [Fin.succ_inj.ne.mpr hjk] at this
            simp [hne]
          · intro hk; exact absurd (Finset.mem_univ k) hk
        rw [hsum] at hc
        exact hc
      intro i
      refine Fin.cases hg0 (fun j => Fin.cases hg1 hgk j) i
    -- Membership helpers in `Set.range (piTowerFamily (n + 2))`
    have hLmem : ((Real.log Real.pi : ℝ) : ℂ) ∈ Set.range (piTowerFamily (n + 2)) :=
      ⟨0, piTowerFamily_zero (n + 2)⟩
    have hTmem : ∀ m : ℕ, 1 ≤ m → m ≤ n + 2 →
        (piTower m : ℂ) ∈ Set.range (piTowerFamily (n + 2)) := by
      intro m hm1 hm2
      refine ⟨⟨m, Nat.lt_succ_of_le hm2⟩, ?_⟩
      simp [piTowerFamily, Nat.pos_iff_ne_zero.mp hm1]
    have hpimem : (Real.pi : ℂ) ∈ Set.range (piTowerFamily (n + 2)) := by
      simpa [piTower_one] using hTmem 1 (le_refl 1) (by omega)
    refine algebraicIndependent_of_schanuel hS z (piTowerFamily (n + 2)) hz ?_ ?_
    · intro j
      by_cases hj : j.val = 0
      · simp only [z, hj, ↓reduceDIte]
        exact cl_mul (cl_of_alg isAlgebraic_I) (cl_of_mem hpimem)
      · simp only [z, hj, ↓reduceDIte]
        have heq : ((piTower (j.val - 1) * Real.log Real.pi : ℝ) : ℂ) =
            (piTower (j.val - 1) : ℂ) * ((Real.log Real.pi : ℝ) : ℂ) := by push_cast; ring
        rw [heq]
        by_cases hj1 : j.val = 1
        · rw [hj1]; simp only [Nat.sub_self, piTower_zero, Complex.ofReal_one, one_mul]
          exact cl_of_mem hLmem
        · refine cl_mul (cl_of_mem (hTmem (j.val - 1) (by omega) (by omega))) (cl_of_mem hLmem)
    · intro j
      by_cases hj : j.val = 0
      · simp only [z, hj, ↓reduceDIte]
        rw [mul_comm, Complex.exp_pi_mul_I]
        exact cl_neg (cl_ofReal alg_one)
      · simp only [z, hj, ↓reduceDIte]
        have hexp : Complex.exp ((piTower (j.val - 1) * Real.log Real.pi : ℝ) : ℂ) =
            (piTower j.val : ℂ) := by
          rw [← Complex.ofReal_exp]
          congr 1
          have hsub : j.val = (j.val - 1) + 1 := by omega
          conv_rhs => rw [hsub, piTower_succ, Real.rpow_def_of_pos Real.pi_pos, mul_comm]
        rw [hexp]
        exact cl_of_mem (hTmem j.val (by omega) (by omega))

/-- Every element of an `AlgebraicIndependent ℚ` family is transcendental over `ℚ`. -/
lemma transcendental_of_algebraicIndependent {ι : Type*} {f : ι → ℂ}
    (hf : AlgebraicIndependent ℚ f) (i : ι) : Transcendental ℚ (f i) := by
  intro ⟨p, hpne, hpeval⟩
  let q : MvPolynomial ι ℚ := Polynomial.aeval (MvPolynomial.X i) p
  have hq0 : MvPolynomial.aeval f q = 0 := by
    have hcomp : MvPolynomial.aeval f q = Polynomial.aeval (f i) p := by
      simp only [q]
      rw [← Polynomial.aeval_algHom_apply]
      simp
    rw [hcomp, hpeval]
  have hqzero : q = 0 := hf (hq0.trans (map_zero _).symm)
  classical
  have hp0 : p = 0 := by
    have hback := congrArg
      (MvPolynomial.aeval (R := ℚ) (fun j : ι => if j = i then (Polynomial.X : Polynomial ℚ) else 0))
      hqzero
    simp only [q, map_zero] at hback
    rw [← Polynomial.aeval_algHom_apply] at hback
    simpa [Polynomial.aeval_X_left] using hback
  exact hpne hp0

/-- **Corollary: Every `piTower n` (`n ≥ 1`) is transcendental under Schanuel's Conjecture.** -/
theorem transcendental_piTower (hS : SchanuelConjecture) {n : ℕ} (hn : 1 ≤ n) :
    Transcendental ℚ (piTower n) := by
  have hind := schanuel_piTower_indep hS n hn
  have htC : Transcendental ℚ (piTowerFamily n ⟨n, Nat.lt_succ_self n⟩) :=
    transcendental_of_algebraicIndependent hind ⟨n, Nat.lt_succ_self n⟩
  have heq : piTowerFamily n ⟨n, Nat.lt_succ_self n⟩ = (piTower n : ℂ) := by
    simp [piTowerFamily, Nat.pos_iff_ne_zero.mp hn]
  rw [heq] at htC
  exact fun halg => htC (calg_ofReal halg)

/-! ### Part 4: Strong Four Exponentials & New Unconditional Roy Disjunction -/

/-- The Strong Four Exponentials Conjecture (Waldschmidt 1988 / Roy 1992), as an explicit `Prop`. -/
def StrongFour : Prop :=
  ∀ (x y : Fin 2 → ℂ), AlgIndep x → AlgIndep y → ∃ i j, ¬ InLt (x i * y j)

/-- **Theorem II.4(1) (Strong Four Exponentials eliminates the third term):**
Assuming `StrongFour`, `HermiteLindemann`, and `π ∉ ℚ̄`, not both `π^π` and `π^(π^π)`
can be algebraic. -/
theorem strongFour_pi_tower (hF : StrongFour) (hHL : HermiteLindemann)
    (hπ : Transcendental ℚ (Real.pi : ℂ)) :
    ¬ (IsAlgebraic ℚ (Real.pi ^ Real.pi) ∧ IsAlgebraic ℚ (Real.pi ^ (Real.pi ^ Real.pi))) := by
  rintro ⟨hA, hB⟩
  set A := Real.pi ^ Real.pi with hAdef
  set B := Real.pi ^ A with hBdef
  set L := Real.log Real.pi with hLdef
  have hA0 : 0 < A := Real.rpow_pos_of_pos Real.pi_pos _
  have hB0 : 0 < B := Real.rpow_pos_of_pos Real.pi_pos _
  have hlogA : Real.log A = Real.pi * L := Real.log_rpow Real.pi_pos _
  have hlogB : Real.log B = A * L := Real.log_rpow Real.pi_pos _
  have hL0 : 0 < L := Real.log_pos (by linarith [Real.pi_gt_three])
  have hLt : Transcendental ℚ (L : ℂ) := by
    intro hLa
    have hLa' : IsAlgebraic ℚ L := ofReal_alg_iff.mp hLa
    have hB1 : B ≠ 1 := by
      intro h1; rw [h1, Real.log_one] at hlogB
      exact (mul_pos hA0 hL0).ne' hlogB.symm
    exact log_transcendental hHL hB0 hB hB1 (hlogB ▸ alg_mul hA hLa')
  have hAc : IsAlgebraic ℚ (A : ℂ) := calg_ofReal hA
  have hA0c : (A : ℂ) ≠ 0 := by exact_mod_cast hA0.ne'
  obtain ⟨i, j, hij⟩ := hF ![1, (Real.pi : ℂ)] ![1, (L : ℂ)]
    (algIndep_one_t hπ) (algIndep_one_t hLt)
  fin_cases i <;> fin_cases j
  · apply hij; simpa using inLt_alg calg_one
  · apply hij
    have h := inLt_log (b0 := 0) (b := 1 / (A : ℂ)) isAlgebraic_zero
      (calg_div calg_one hAc) hB0 hB
    have e : (0 : ℂ) + 1 / (A : ℂ) * (Real.log B : ℂ) = (1 : ℂ) * (L : ℂ) := by
      rw [hlogB]; push_cast; field_simp; ring
    rw [e] at h; simpa using h
  · apply hij; simpa using pi_inLt
  · apply hij
    have h := inLt_log (b0 := 0) (b := 1) isAlgebraic_zero calg_one hA0 hA
    have e : (0 : ℂ) + 1 * (Real.log A : ℂ) = (Real.pi : ℂ) * (L : ℂ) := by
      rw [hlogA]; push_cast; ring
    rw [e] at h; simpa using h

/-- **Theorem II.3(1) (New Unconditional Roy 3-Term `π`-Tower Disjunction):**
For algebraic `a > 0` with `1, π, log a` linearly independent over `ℚ̄`,
not all three of `π^π`, `π^(π^π)`, `π^(log a)` can be algebraic. -/
theorem pi_tower_three_pow (hR : StrongSix) (hHL : HermiteLindemann) {a : ℝ}
    (ha : 0 < a) (haa : IsAlgebraic ℚ a)
    (hx : AlgIndep ![1, (Real.pi : ℂ), ((Real.log a : ℝ) : ℂ)]) :
    ¬ (IsAlgebraic ℚ (Real.pi ^ Real.pi) ∧ IsAlgebraic ℚ (Real.pi ^ (Real.pi ^ Real.pi)) ∧
        IsAlgebraic ℚ (Real.pi ^ Real.log a)) := by
  rintro ⟨hA, hB, hC⟩
  set A := Real.pi ^ Real.pi with hAdef
  set B := Real.pi ^ A with hBdef
  set C := Real.pi ^ Real.log a with hCdef
  set L := Real.log Real.pi with hLdef
  have hA0 : 0 < A := Real.rpow_pos_of_pos Real.pi_pos _
  have hB0 : 0 < B := Real.rpow_pos_of_pos Real.pi_pos _
  have hC0 : 0 < C := Real.rpow_pos_of_pos Real.pi_pos _
  have hlogA : Real.log A = Real.pi * L := Real.log_rpow Real.pi_pos _
  have hlogB : Real.log B = A * L := Real.log_rpow Real.pi_pos _
  have hlogC : Real.log C = Real.log a * L := Real.log_rpow Real.pi_pos _
  have hL0 : 0 < L := Real.log_pos (by linarith [Real.pi_gt_three])
  have hLt : Transcendental ℚ (L : ℂ) := by
    intro hLa
    have hLa' : IsAlgebraic ℚ L := ofReal_alg_iff.mp hLa
    have hB1 : B ≠ 1 := by
      intro h1; rw [h1, Real.log_one] at hlogB
      exact (mul_pos hA0 hL0).ne' hlogB.symm
    exact log_transcendental hHL hB0 hB hB1 (hlogB ▸ alg_mul hA hLa')
  have hAc : IsAlgebraic ℚ (A : ℂ) := calg_ofReal hA
  have hA0c : (A : ℂ) ≠ 0 := by exact_mod_cast hA0.ne'
  refine no_three_in_Vt hR hLt _ hx ?_ ?_
  · intro i; fin_cases i
    · exact inLt_alg calg_one
    · simpa using pi_inLt
    · have h := inLt_log (b0 := 0) (b := 1) isAlgebraic_zero calg_one ha haa
      simpa using h
  · intro i; fin_cases i
    · have h := inLt_log (b0 := 0) (b := 1 / (A : ℂ)) isAlgebraic_zero
        (calg_div calg_one hAc) hB0 hB
      have e : (0 : ℂ) + 1 / (A : ℂ) * (Real.log B : ℂ) = (1 : ℂ) * (L : ℂ) := by
        rw [hlogB]; push_cast; field_simp; ring
      rw [e] at h; simpa using h
    · have h := inLt_log (b0 := 0) (b := 1) isAlgebraic_zero calg_one hA0 hA
      have e : (0 : ℂ) + 1 * (Real.log A : ℂ) = (Real.pi : ℂ) * (L : ℂ) := by
        rw [hlogA]; push_cast; ring
      rw [e] at h; simpa using h
    · have h := inLt_log (b0 := 0) (b := 1) isAlgebraic_zero calg_one hC0 hC
      have e : (0 : ℂ) + 1 * (Real.log C : ℂ) = ((Real.log a : ℝ) : ℂ) * (L : ℂ) := by
        rw [hlogC]; push_cast; ring
      rw [e] at h; simpa using h

end Hyperops.Groups.PiTowerTwoPoint

#print axioms Hyperops.Groups.PiTowerTwoPoint.M_ne_of_q_ne
#print axioms Hyperops.Groups.PiTowerTwoPoint.M_strictMono_q
#print axioms Hyperops.Groups.PiTowerTwoPoint.two_ranks_M_HL
#print axioms Hyperops.Groups.PiTowerTwoPoint.pi_rpow_pi_two_ranks_HL
#print axioms Hyperops.Groups.PiTowerTwoPoint.pi_tower_two_ranks_HL
#print axioms Hyperops.Groups.PiTowerTwoPoint.hasDerivAt_lambertW
#print axioms Hyperops.Groups.PiTowerTwoPoint.hasDerivAt_gFunc
#print axioms Hyperops.Groups.PiTowerTwoPoint.hasDerivAt_gFunc'
#print axioms Hyperops.Groups.PiTowerTwoPoint.vandermonde_g_ne_zero
#print axioms Hyperops.Groups.PiTowerTwoPoint.universal_three_rational_M_HL
#print axioms Hyperops.Groups.PiTowerTwoPoint.universal_three_rational_A_HL
#print axioms Hyperops.Groups.PiTowerTwoPoint.schanuel_piTower_indep
#print axioms Hyperops.Groups.PiTowerTwoPoint.transcendental_piTower
#print axioms Hyperops.Groups.PiTowerTwoPoint.strongFour_pi_tower
#print axioms Hyperops.Groups.PiTowerTwoPoint.pi_tower_three_pow
