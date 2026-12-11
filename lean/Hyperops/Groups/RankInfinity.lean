/-
# The infinite-rank limit of the hyperoperation ladder: clean lemmas

Informal source: `claudes_corner/notes/opgroups2/rank_infinity.md`.

A *ladder* is a sequence of maps `L n : ℝ → ℝ` (`L n x` plays `a[n₀+n] x`) with
`L (n+1) (x+1) = L n (L (n+1) x)` (each rank is the Abel iterate of the one below),
`L n 0 = 1` and `L n 1 = a`.  Nothing about the real-height extension is assumed beyond
monotonicity, so every lemma holds for Kneser/Koenigs, Hooshmand, linear, or any interpolated-rank
(Construction A, any `(s,q)`) ladder.

* `succ_cap_fixed`: `H(x) = min (x+1) a` solves the ladder fixed-point equation `H (x+1) = H (H x)`
  for every `x` and every `a`; it is normalised (`H 0 = 1`, `H 1 = a`) iff `1 ≤ a ≤ 2`.
* `neg_staircase`: `L (n+k) (-k) = 1 - k` (injective ranks): at negative integers every high rank is
  the successor.
* `two_step`, `c_antitone`, `c_tendsto`: `a[n]2 = a[n-1]a`, so `n ↦ a[n]2` strictly decreases for
  `1 < a < 2`, is constant at `a = 2`, strictly increases for `a > 2`; for `1 < a < 2` it converges.
* `int_lower`, `no_fixed_point`: if `a ≥ 2` and the base rank satisfies `L 0 m ≥ m+1` at integers
  `m ≥ 1`, then no rank has a fixed point on `[0,∞)`; so `a[n]∞` diverges for all `n` (`η_n ≤ 2`).
* `left_zero_assoc`, `succ_cap_idem`: on `[1,∞)` with `a ≤ 2` the limit operation is the left
  projection, an associative idempotent (left-zero band) operation.
-/
import Mathlib

namespace Hyperops.Groups.RankInfinity

/-- The capped successor `H(x) = min (x+1) a` is a fixed point of the ladder map. -/
theorem succ_cap_fixed (a x : ℝ) :
    min (x + 1 + 1) a = min (min (x + 1) a + 1) a := by
  rcases le_total (x + 1) a with h | h
  · rw [min_eq_left h]
  · rw [min_eq_right h]
    have h1 : a ≤ x + 1 + 1 := by linarith
    rw [min_eq_right h1, min_eq_right (by linarith : a ≤ a + 1)]

/-- Normalisation of the capped successor: `H 0 = 1` and `H 1 = a` iff `1 ≤ a ≤ 2`. -/
theorem succ_cap_normalised (a : ℝ) :
    (min ((0 : ℝ) + 1) a = 1 ∧ min ((1 : ℝ) + 1) a = a) ↔ (1 ≤ a ∧ a ≤ 2) := by
  constructor
  · rintro ⟨h0, h1⟩
    refine ⟨?_, ?_⟩
    · have := min_le_right ((0 : ℝ) + 1) a; linarith
    · have := min_le_left ((1 : ℝ) + 1) a; rw [h1] at this; linarith
  · rintro ⟨h1, h2⟩
    exact ⟨by rw [min_eq_left (by linarith)]; norm_num, by rw [min_eq_right (by linarith)]⟩

/-- On `[1,∞)`, for `a ≤ 2`, the capped successor is the left projection. -/
theorem succ_cap_left (a b : ℝ) (hb : 1 ≤ b) (ha : a ≤ 2) : min (b + 1) a = a :=
  min_eq_right (by linarith)

/-- Idempotence `a ∘ a = a` of `a ∘ b = min (b+1) a`, for every `a`. -/
theorem succ_cap_idem (a : ℝ) : min (a + 1) a = a := min_eq_right (by linarith)

/-- Associativity of `a ∘ b = min (b+1) a` on `[1,2]`. -/
theorem left_zero_assoc (a b c : ℝ) (_ha : 1 ≤ a) (ha2 : a ≤ 2) (hb : 1 ≤ b) (hb2 : b ≤ 2)
    (hc : 1 ≤ c) :
    min (c + 1) (min (b + 1) a) = min (min (c + 1) b + 1) a := by
  rw [succ_cap_left a b hb ha2, succ_cap_left a c hc ha2]
  have : min (c + 1) b = b := min_eq_right (by linarith)
  rw [this, succ_cap_left a b hb ha2]

section Ladder

variable (L : ℕ → ℝ → ℝ) (a : ℝ)

/-- At negative integers every rank high enough is the successor: `L (n+k) (-k) = 1 - k`. -/
theorem neg_staircase (rec : ∀ n x, L (n + 1) (x + 1) = L n (L (n + 1) x))
    (zero : ∀ n, L n 0 = 1) (inj : ∀ n, Function.Injective (L n)) :
    ∀ k n : ℕ, L (n + k) (-(k : ℝ)) = 1 - k := by
  intro k
  induction k with
  | zero => intro n; simp [zero]
  | succ k ih =>
    intro n
    have h1 := ih (n + 1)
    have h2 := rec (n + k) (-((k : ℝ) + 1))
    have e : n + 1 + k = n + k + 1 := by omega
    rw [e] at h1
    have e2 : -((k : ℝ) + 1) + 1 = -(k : ℝ) := by ring
    rw [e2, h1] at h2
    -- h2 : 1 - k = L (n+k) (L (n+k+1) (-(k+1)))
    have h3 := ih n
    have : L (n + k + 1) (-((k : ℝ) + 1)) = -(k : ℝ) := inj (n + k) (by rw [h3, ← h2])
    push_cast
    rw [show n + (k + 1) = n + k + 1 by omega, this]; ring

/-- `a[n+2]2 = a[n+1]a` (the fold identity at height 2). -/
theorem two_step (rec : ∀ n x, L (n + 1) (x + 1) = L n (L (n + 1) x))
    (one : ∀ n, L n 1 = a) (n : ℕ) : L (n + 1) 2 = L n a := by
  have := rec n 1
  norm_num at this
  rw [this, one]

/-- The boundary trichotomy: `a[n]2` decreases, stays, or increases with the rank according as
`a < 2`, `a = 2`, `a > 2`. -/
theorem trichotomy (rec : ∀ n x, L (n + 1) (x + 1) = L n (L (n + 1) x))
    (one : ∀ n, L n 1 = a) (mono : ∀ n, StrictMono (L n)) (n : ℕ) :
    (a < 2 → L (n + 1) 2 < L n 2) ∧ (a = 2 → L (n + 1) 2 = L n 2) ∧
      (2 < a → L n 2 < L (n + 1) 2) := by
  rw [two_step L a rec one n]
  exact ⟨fun h => mono n h, fun h => by rw [h], fun h => mono n h⟩

/-- `a[n]2 > a` (strict monotonicity, `a[n]1 = a`). -/
theorem two_gt (one : ∀ n, L n 1 = a) (mono : ∀ n, StrictMono (L n)) (n : ℕ)
    (ha2 : 1 < (2 : ℝ)) : a < L n 2 := by
  have := mono n ha2; rwa [one] at this

/-- For `1 < a < 2` the sequence `a[n]2` is antitone, bounded below by `a`, hence convergent. -/
theorem c_tendsto (rec : ∀ n x, L (n + 1) (x + 1) = L n (L (n + 1) x))
    (one : ∀ n, L n 1 = a) (mono : ∀ n, StrictMono (L n)) (_ha : 1 < a) (ha2 : a < 2) :
    Antitone (fun n => L n 2) ∧ (∀ n, a < L n 2) ∧
      Filter.Tendsto (fun n => L n 2) Filter.atTop (nhds (⨅ n, L n 2)) := by
  have anti : Antitone (fun n => L n 2) :=
    antitone_nat_of_succ_le fun n => ((trichotomy L a rec one mono n).1 ha2).le
  have bdd : ∀ n, a < L n 2 := fun n => two_gt L a one mono n (by norm_num)
  refine ⟨anti, bdd, tendsto_atTop_ciInf anti ⟨a, ?_⟩⟩
  rintro _ ⟨n, rfl⟩; exact (bdd n).le

/-- If `a ≥ 2` and the base rank is at least the successor at integers `≥ 1`, so is every rank. -/
theorem int_lower (rec : ∀ n x, L (n + 1) (x + 1) = L n (L (n + 1) x))
    (one : ∀ n, L n 1 = a) (mono : ∀ n, Monotone (L n)) (ha : 2 ≤ a)
    (base : ∀ m : ℕ, 1 ≤ m → (m : ℝ) + 1 ≤ L 0 m) :
    ∀ n m : ℕ, 1 ≤ m → (m : ℝ) + 1 ≤ L n m := by
  intro n
  induction n with
  | zero => exact base
  | succ n ihn =>
    intro m hm
    induction m with
    | zero => omega
    | succ m ihm =>
      rcases Nat.eq_zero_or_pos m with h0 | hpos
      · subst h0; norm_num [one]; linarith
      · have h1 := ihm hpos
        have h2 := rec n (m : ℝ)
        push_cast
        rw [h2]
        calc (m : ℝ) + 1 + 1 = ((m + 1 : ℕ) : ℝ) + 1 := by push_cast; ring
          _ ≤ L n ((m + 1 : ℕ) : ℝ) := ihn (m + 1) (by omega)
          _ ≤ L n (L (n + 1) m) := mono n (by push_cast; linarith)

/-- For `a ≥ 2` no rank has a fixed point on `[0,∞)`: the orbit `1, a, a[n]a, …` diverges at
every rank, so `η_n ≤ 2` for every monotone extension. -/
theorem no_fixed_point (rec : ∀ n x, L (n + 1) (x + 1) = L n (L (n + 1) x))
    (zero : ∀ n, L n 0 = 1) (one : ∀ n, L n 1 = a) (mono : ∀ n, Monotone (L n)) (ha : 2 ≤ a)
    (base : ∀ m : ℕ, 1 ≤ m → (m : ℝ) + 1 ≤ L 0 m) (n : ℕ) (x : ℝ) (hx : 0 ≤ x) :
    x < L n x := by
  rcases lt_or_ge x 1 with h | h
  · have := mono n hx; rw [zero] at this; linarith
  · set m := Nat.floor x with hm
    have hm1 : 1 ≤ m := by
      rw [hm]; exact Nat.le_floor (by exact_mod_cast h)
    have hle : (m : ℝ) ≤ x := Nat.floor_le hx
    have hlt : x < (m : ℝ) + 1 := Nat.lt_floor_add_one x
    have := int_lower L a rec one mono ha base n m hm1
    have := mono n hle
    linarith

end Ladder

/-- The successor is fixed by the ladder map: `F 0 = 1`, `F (y+1) = F y + 1` forces `F k = k + 1`. -/
theorem succ_ladder_fixed (F : ℝ → ℝ) (h0 : F 0 = 1) (hs : ∀ y, F (y + 1) = F y + 1) :
    ∀ k : ℕ, F k = k + 1 := by
  intro k
  induction k with
  | zero => simp [h0]
  | succ k ih => push_cast; rw [hs, ih]

end Hyperops.Groups.RankInfinity

#print axioms Hyperops.Groups.RankInfinity.neg_staircase
#print axioms Hyperops.Groups.RankInfinity.c_tendsto
#print axioms Hyperops.Groups.RankInfinity.no_fixed_point
#print axioms Hyperops.Groups.RankInfinity.succ_cap_fixed
#print axioms Hyperops.Groups.RankInfinity.left_zero_assoc
