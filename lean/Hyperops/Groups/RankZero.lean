/-
# Rank zero: what sits below addition

Informal source: `claudes_corner/notes/opgroups2/rank_zero.md` (exploratory note, round 5).

1. **Iterates of a transport law.** If `Ψ` is injective and the continuous iterate of the
   transport law `A_Ψ` is a translation, `Ψ (a + f b) = b * Ψ a`, then `f` is completely
   multiplicative-to-additive: `f (b*c) = f b + f c` (`iterShift_mul`).  If moreover
   `f = h log` then `Ψ` is exponential, `Ψ x = Ψ 0 * exp (x / h)` (`psi_exp_of_log`), so the law is
   log-sum-exp at temperature `h`.
2. **No transport law iterates to addition.** There is no injective `Ψ` and constant `c` with
   `Ψ (a + c (n-1)) = n Ψ a` for all `a` and `n ≥ 1` (`no_transport_iterates_affinely`).  In
   particular the Goodstein recursion (`c = 1`, successor-type) is impossible for any
   commutative-associative transport law.
3. **Log-sum-exp.** `lse h a a = a + h log 2`; at `h* = 2 / log 2` this is `a + 2`, so `2[0]2 = 4`
   (`lse_diag`, `lse_hstar_diag`, `lse_hstar_two_two`).
4. **The 0→1 strip is the exp-conjugate of strip 1.** For every `q`, the pencil generator
   `Φ q (exp (x/h))` preserves the transported locus `e^{a/h} + e^{b/h} = e^{(a+b)/h}`
   (`strip01_degenerate`); at `h = h*` the point `(2,2;4)` lies on it, for every `q`
   (`strip01_two_two_four`).
5. **Base √2.** `x ↦ (√2)^x` fixes `2` and `4`; hence one step of the base-√2 Bennett ladder in
   either direction preserves `H(2,2) = 4` (`bennett_up_preserves`, `bennett_down_preserves`).
6. **Zeration** (Rubtsov–Romerio): `z a b = a+2` if `a = b`, else `max a b + 1`.  It is
   commutative, not associative (`zer_not_assoc`), and equals `Nat.log 2 (2^(a+1) + 2^(b+1))`
   (`zer_eq_log`).  The Goodstein recursion with `H₁ = +` forces `H₀ a a = a + 1`
   (`goodstein_forces_diag`), so `2[0]2 = 3`, never `4`.
-/
import Mathlib
import Hyperops.Degeneracy

namespace Hyperops.Groups.RankZero

open Real

/-! ### 1. Iterates of a transport law -/

/-- If the continuous iterate of `A_Ψ` is a translation by `f b`, then `f` turns products into
sums. -/
theorem iterShift_mul (Ψ f : ℝ → ℝ) (hinj : Function.Injective Ψ)
    (h : ∀ a b : ℝ, 0 < b → Ψ (a + f b) = b * Ψ a) {b c : ℝ} (hb : 0 < b) (hc : 0 < c) :
    f (b * c) = f b + f c := by
  have h1 : Ψ (0 + f (b * c)) = Ψ (0 + f b + f c) := by
    rw [h 0 (b * c) (mul_pos hb hc), h (0 + f b) c hc, h 0 b hb]; ring
  have := hinj h1
  linarith

/-- If the translation amount is `h log b`, the generator is exponential. -/
theorem psi_exp_of_log (Ψ : ℝ → ℝ) (hh : (h : ℝ) ≠ 0)
    (hΨ : ∀ a b : ℝ, 0 < b → Ψ (a + h * Real.log b) = b * Ψ a) (x : ℝ) :
    Ψ x = Ψ 0 * Real.exp (x / h) := by
  have := hΨ 0 (Real.exp (x / h)) (Real.exp_pos _)
  rw [Real.log_exp, zero_add, mul_div_cancel₀ x hh] at this
  rw [this]; ring

/-! ### 2. No transport law iterates to addition -/

/-- No injective generator has diagonal iterates that are translations by an amount affine in the
count: `Ψ (a + c (n-1)) = n Ψ a` is impossible.  (`c = 1` is the Goodstein/successor iteration.) -/
theorem no_transport_iterates_affinely :
    ¬ ∃ (Ψ : ℝ → ℝ) (c : ℝ), Function.Injective Ψ ∧
      ∀ (a : ℝ) (n : ℕ), 1 ≤ n → Ψ (a + c * ((n : ℝ) - 1)) = n * Ψ a := by
  rintro ⟨Ψ, c, hinj, h⟩
  have h2 : ∀ a, Ψ (a + c) = 2 * Ψ a := by
    intro a; have := h a 2 (by norm_num); norm_num at this; exact this
  have h4 : ∀ a, Ψ (a + 3 * c) = 4 * Ψ a := by
    intro a; have := h a 4 (by norm_num); norm_num at this
    rw [show a + c * 3 = a + 3 * c by ring] at this; exact this
  have h22 : ∀ a, Ψ (a + 2 * c) = 4 * Ψ a := by
    intro a
    rw [show a + 2 * c = (a + c) + c by ring, h2, h2]; ring
  have hc : c = 0 := by
    have := hinj ((h4 0).trans (h22 0).symm)
    linarith
  have hz : ∀ a, Ψ a = 0 := by
    intro a; have := h2 a; rw [hc, add_zero] at this; linarith
  have := hinj ((hz 0).trans (hz 1).symm)
  norm_num at this

/-! ### 3. Log-sum-exp at temperature `h` -/

/-- Maslov-quantized addition `h log (e^{a/h} + e^{b/h})`. -/
noncomputable def lse (h a b : ℝ) : ℝ := h * Real.log (Real.exp (a / h) + Real.exp (b / h))

theorem lse_comm (h a b : ℝ) : lse h a b = lse h b a := by
  unfold lse; rw [add_comm]

theorem lse_diag (h a : ℝ) (hh : h ≠ 0) : lse h a a = a + h * Real.log 2 := by
  unfold lse
  rw [← two_mul, Real.log_mul (by norm_num) (Real.exp_pos _).ne', Real.log_exp]
  field_simp
  ring

/-- The temperature `h* = 2 / log 2` (log-sum-exp in base `√2`). -/
noncomputable def hstar : ℝ := 2 / Real.log 2

theorem hstar_ne : hstar ≠ 0 := by
  unfold hstar; have := Real.log_pos (by norm_num : (1 : ℝ) < 2); positivity

theorem hstar_mul_log2 : hstar * Real.log 2 = 2 := by
  unfold hstar; have := Real.log_pos (by norm_num : (1 : ℝ) < 2); field_simp

/-- Rubtsov–Romerio's diagonal law `a ∘ a = a + 2` holds exactly for `lse h*`. -/
theorem lse_hstar_diag (a : ℝ) : lse hstar a a = a + 2 := by
  rw [lse_diag _ _ hstar_ne, hstar_mul_log2]

theorem lse_hstar_two_two : lse hstar 2 2 = 4 := by
  rw [lse_hstar_diag]; norm_num

theorem exp_two_div_hstar : Real.exp (2 / hstar) = 2 := by
  have : 2 / hstar = Real.log 2 := by
    unfold hstar; have := Real.log_pos (by norm_num : (1 : ℝ) < 2); field_simp
  rw [this, Real.exp_log (by norm_num)]

theorem exp_four_div_hstar : Real.exp (4 / hstar) = 4 := by
  have : 4 / hstar = 2 / hstar + 2 / hstar := by ring
  rw [this, Real.exp_add, exp_two_div_hstar]; norm_num

/-! ### 4. The strip 0→1 as the exp-conjugate of strip 1 -/

/-- Degeneracy preservation on the strip `0→1`: the generator `x ↦ Φ q (exp (x/h))` (a pencil between
`exp (x/h)` and `x/h`) satisfies the additive relation on the transported locus, for every `q`. -/
theorem strip01_degenerate (q h a b : ℝ)
    (hloc : Real.exp (a / h) + Real.exp (b / h) = Real.exp ((a + b) / h)) :
    Hyperops.Φ q (Real.exp (a / h)) + Hyperops.Φ q (Real.exp (b / h))
      = Hyperops.Φ q (Real.exp ((a + b) / h)) := by
  apply Hyperops.first_strip_degenerate q _ _ _ (Real.exp_pos _) (Real.exp_pos _) hloc
  rw [← Real.exp_add, add_div]

/-- At `h = h*` the invariant `2[r]2 = 4` holds along the whole strip `0→1`. -/
theorem strip01_two_two_four (q : ℝ) :
    Hyperops.Φ q (Real.exp (2 / hstar)) + Hyperops.Φ q (Real.exp (2 / hstar))
      = Hyperops.Φ q (Real.exp (4 / hstar)) := by
  have := strip01_degenerate q hstar 2 2 (by
    rw [exp_two_div_hstar, show (2 + 2 : ℝ) = 4 by norm_num, exp_four_div_hstar])
  rwa [show (2 + 2 : ℝ) = 4 by norm_num] at this

/-! ### 5. The base-√2 Bennett ladder -/

/-- `exp_{√2}` and `log_{√2}`. -/
noncomputable def expS (x : ℝ) : ℝ := Real.exp (x / hstar)
noncomputable def logS (x : ℝ) : ℝ := hstar * Real.log x

theorem expS_two : expS 2 = 2 := exp_two_div_hstar
theorem expS_four : expS 4 = 4 := exp_four_div_hstar

theorem logS_two : logS 2 = 2 := hstar_mul_log2

theorem logS_four : logS 4 = 4 := by
  unfold logS
  rw [show (4 : ℝ) = 2 * 2 by norm_num, Real.log_mul (by norm_num) (by norm_num)]
  linarith [hstar_mul_log2]

/-- Bennett up-step `H' a b = exp_{√2} (H (log_{√2} a) (log_{√2} b))` preserves `H 2 2 = 4`. -/
theorem bennett_up_preserves (H : ℝ → ℝ → ℝ) (h : H 2 2 = 4) :
    expS (H (logS 2) (logS 2)) = 4 := by
  rw [logS_two, h, expS_four]

/-- Bennett down-step `H' a b = log_{√2} (H (exp_{√2} a) (exp_{√2} b))` preserves `H 2 2 = 4`. -/
theorem bennett_down_preserves (H : ℝ → ℝ → ℝ) (h : H 2 2 = 4) :
    logS (H (expS 2) (expS 2)) = 4 := by
  rw [expS_two, h, logS_four]

/-- The base-√2 rank-0 law is `lse h*`: the down-step applied to `+`. -/
theorem bennett_down_add (a b : ℝ) : logS (expS a + expS b) = lse hstar a b := rfl

/-! ### 6. Zeration and the Goodstein recursion -/

/-- Rubtsov–Romerio zeration on `ℕ`. -/
def zer (a b : ℕ) : ℕ := if a = b then a + 2 else max a b + 1

theorem zer_comm (a b : ℕ) : zer a b = zer b a := by
  unfold zer
  by_cases h : a = b
  · subst h; rfl
  · simp only [h, Ne.symm h, ite_false, max_comm]

theorem zer_two_two : zer 2 2 = 4 := rfl

theorem zer_not_assoc : zer (zer 1 3) 3 ≠ zer 1 (zer 3 3) := by decide

/-- Zeration is the floor of a (shifted) base-2 log-sum-exp. -/
theorem zer_eq_log (a b : ℕ) : zer a b = Nat.log 2 (2 ^ (a + 1) + 2 ^ (b + 1)) := by
  unfold zer
  split_ifs with h
  · subst h
    rw [← two_mul, ← pow_succ', Nat.log_pow (by norm_num)]
  · symm
    rw [Nat.log_eq_iff (Or.inl (by omega))]
    rcases lt_or_gt_of_ne h with hab | hab
    · rw [max_eq_right hab.le]
      have : 2 ^ (a + 1) < 2 ^ (b + 1) := Nat.pow_lt_pow_right (by norm_num) (by omega)
      rw [pow_succ 2 (b + 1)]
      generalize 2 ^ (a + 1) = X at *
      generalize 2 ^ (b + 1) = Y at *
      constructor <;> omega
    · rw [max_eq_left hab.le]
      have : 2 ^ (b + 1) < 2 ^ (a + 1) := Nat.pow_lt_pow_right (by norm_num) (by omega)
      rw [pow_succ 2 (a + 1)]
      generalize 2 ^ (b + 1) = X at *
      generalize 2 ^ (a + 1) = Y at *
      constructor <;> omega

/-- The Goodstein recursion `H₁ a (n+1) = H₀ a (H₁ a n)` with `H₁ = +` forces `H₀ a (a+k) = a+k+1`;
at `k = 0`, `H₀ a a = a + 1`, so `2[0]2 = 3`. -/
theorem goodstein_forces_diag (H₀ : ℕ → ℕ → ℕ)
    (hrec : ∀ a n, a + (n + 1) = H₀ a (a + n)) (a : ℕ) : H₀ a a = a + 1 := by
  have := hrec a 0; simpa using this.symm

theorem goodstein_two_zero_two (H₀ : ℕ → ℕ → ℕ)
    (hrec : ∀ a n, a + (n + 1) = H₀ a (a + n)) : H₀ 2 2 = 3 :=
  goodstein_forces_diag H₀ hrec 2

/-- Hence zeration violates the Goodstein recursion. -/
theorem zer_not_goodstein : ¬ ∀ a n, a + (n + 1) = zer a (a + n) := by
  intro h; have := goodstein_two_zero_two zer h; exact absurd this (by decide)

end Hyperops.Groups.RankZero

/-! Axiom audit (kept as comments; uncomment to check):
#print axioms Hyperops.Groups.RankZero.no_transport_iterates_affinely
#print axioms Hyperops.Groups.RankZero.zer_eq_log
#print axioms Hyperops.Groups.RankZero.strip01_two_two_four
-/
