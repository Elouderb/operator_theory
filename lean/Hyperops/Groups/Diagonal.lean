/-
# The diagonal, read statically and dynamically: clean lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\godel_diagonal.md`.

Core Lean only (no Mathlib import). Stages / heights / ticks are `Nat`.

* `Diag.not_ne_self`            : `!b ≠ b` (NOT is fixed-point-free).
* `Diag.stable_fair_is_fixed`   : under any update schedule, if a revision trajectory is constant from some
                                  step on and every coordinate is updated infinitely often there, the constant is
                                  a fixed point of the update map.
* `Diag.fpf_never_stable`       : hence a fixed-point-free system never stabilises under any fair schedule.
* `Diag.liar_never_stable`      : the one-variable liar never stabilises under any fair schedule.
* `Diag.guarded_unique`         : a guarded ("contractive") operator on `Nat`-indexed valuations has at most one
                                  fixed point (the Banach/Löb uniqueness, in its well-founded form).
* `Diag.guarded_fix_isFixed`    : existence: for every seed `c`, `n ↦ (Φ^[n+1] c) n` is a fixed point.
* `Diag.guarded_fix_seed_indep` : and it does not depend on the seed.
* `Diag.godel_isFixed`, `Diag.godel_unique` : on the GL chain (each height sees all lower heights,
                                  `□` = "true at every lower height"), `p ↔ ¬□p` has the unique fixed point
                                  `¬□⊥` (false at height 0, true above): de Jongh–Sambin / Bernardi on a toy frame.
* `Diag.box_record_stable`      : the persistent record `□x` of *any* stream `x` is eventually constant
                                  (in particular the record of the oscillating liar is static).
* `Diag.later_to_const_is_const`: every natural map `▷Δ2 → Δ2` in the topos of trees is constant; so the liar
                                  cannot be stated as a guarded definition of a static truth value.
* `Diag.no_guarded_static_liar` : corollary: no natural `▷Δ2 → Δ2` acts as `not`.
-/

namespace Diag

/-! ## NOT and schedules -/

theorem not_ne_self (b : Bool) : (!b) ≠ b := by cases b <;> decide

/-- One asynchronous/synchronous update: coordinates in `S` are revised by `F`, the rest kept. -/
def step {ι : Type} (F : (ι → Bool) → (ι → Bool)) (S : ι → Bool) (x : ι → Bool) : ι → Bool :=
  fun i => if S i then F x i else x i

/-- The revision trajectory under schedule `s`. -/
def traj {ι : Type} (F : (ι → Bool) → (ι → Bool)) (s : Nat → ι → Bool) (x0 : ι → Bool) :
    Nat → (ι → Bool)
  | 0 => x0
  | n + 1 => step F (s n) (traj F s x0 n)

theorem stable_fair_is_fixed {ι : Type} (F : (ι → Bool) → (ι → Bool)) (s : Nat → ι → Bool)
    (x0 x : ι → Bool) (n : Nat) (hconst : ∀ k, traj F s x0 (n + k) = x)
    (hfair : ∀ i, ∃ k, s (n + k) i = true) : F x = x := by
  funext i
  obtain ⟨k, hk⟩ := hfair i
  have h1 := hconst k
  have h2 := hconst (k + 1)
  have e : traj F s x0 (n + (k + 1)) = step F (s (n + k)) (traj F s x0 (n + k)) := rfl
  rw [e, h1] at h2
  have := congrFun h2 i
  simp only [step, hk, ite_true] at this
  exact this

theorem fpf_never_stable {ι : Type} (F : (ι → Bool) → (ι → Bool)) (hF : ∀ x, F x ≠ x)
    (s : Nat → ι → Bool) (hfair : ∀ i n, ∃ k, s (n + k) i = true) (x0 : ι → Bool) :
    ¬ ∃ n x, ∀ k, traj F s x0 (n + k) = x := by
  rintro ⟨n, x, h⟩
  exact hF x (stable_fair_is_fixed F s x0 x n h (fun i => hfair i n))

theorem liar_never_stable (s : Nat → Unit → Bool) (hfair : ∀ n, ∃ k, s (n + k) () = true)
    (x0 : Unit → Bool) :
    ¬ ∃ n x, ∀ k, traj (fun x _ => !(x ())) s x0 (n + k) = x := by
  apply fpf_never_stable
  · intro x h
    have := congrFun h ()
    exact not_ne_self (x ()) this
  · intro i n; cases i; exact hfair n

/-! ## Guarded (contractive) operators: unique fixed points for every seed -/

/-- `Φ` is guarded: its value at height `n` depends only on the valuation strictly below `n`. -/
def Guarded {α : Type} (Φ : (Nat → α) → (Nat → α)) : Prop :=
  ∀ V W n, (∀ m, m < n → V m = W m) → Φ V n = Φ W n

theorem guarded_unique {α : Type} (Φ : (Nat → α) → (Nat → α)) (hΦ : Guarded Φ)
    (V W : Nat → α) (hV : Φ V = V) (hW : Φ W = W) : V = W := by
  have key : ∀ n, ∀ m, m < n → V m = W m := by
    intro n
    induction n with
    | zero => intro m hm; exact absurd hm (Nat.not_lt_zero m)
    | succ n ih =>
      intro m hm
      by_cases h : m < n
      · exact ih m h
      · have hmn : m = n := by omega
        subst hmn
        rw [← hV, ← hW]
        exact hΦ V W m ih
  funext n
  exact key (n + 1) n (Nat.lt_succ_self n)

/-- Iteration. -/
def it {α : Type} (Φ : (Nat → α) → (Nat → α)) : Nat → (Nat → α) → (Nat → α)
  | 0, A => A
  | n + 1, A => Φ (it Φ n A)

theorem it_add {α : Type} (Φ : (Nat → α) → (Nat → α)) (a b : Nat) (c : Nat → α) :
    it Φ (a + b) c = it Φ a (it Φ b c) := by
  induction a with
  | zero => simp [it]
  | succ a ih =>
    rw [show a + 1 + b = (a + b) + 1 by omega]
    simp only [it, ih]

/-- After `n` applications any two starts agree below `n` (contraction by one height per step). -/
theorem it_agree {α : Type} (Φ : (Nat → α) → (Nat → α)) (hΦ : Guarded Φ) :
    ∀ n (A B : Nat → α) m, m < n → it Φ n A m = it Φ n B m := by
  intro n
  induction n with
  | zero => intro A B m hm; exact absurd hm (Nat.not_lt_zero m)
  | succ n ih =>
    intro A B m _
    exact hΦ _ _ m (fun m' hm' => ih A B m' (by omega))

/-- The guarded fixed point built from a seed `c`. -/
def gfix {α : Type} (Φ : (Nat → α) → (Nat → α)) (c : Nat → α) : Nat → α := fun n => it Φ (n + 1) c n

theorem gfix_eq_it {α : Type} (Φ : (Nat → α) → (Nat → α)) (hΦ : Guarded Φ) (c : Nat → α)
    (m n : Nat) (h : m < n) : gfix Φ c m = it Φ n c m := by
  unfold gfix
  obtain ⟨k, rfl⟩ : ∃ k, n = (m + 1) + k := ⟨n - (m + 1), by omega⟩
  rw [it_add Φ (m + 1) k c]
  exact it_agree Φ hΦ (m + 1) c (it Φ k c) m (Nat.lt_succ_self m)

theorem guarded_fix_isFixed {α : Type} (Φ : (Nat → α) → (Nat → α)) (hΦ : Guarded Φ) (c : Nat → α) :
    Φ (gfix Φ c) = gfix Φ c := by
  funext n
  have : Φ (gfix Φ c) n = Φ (it Φ n c) n :=
    hΦ _ _ n (fun m hm => gfix_eq_it Φ hΦ c m n hm)
  rw [this]
  rfl

theorem guarded_fix_seed_indep {α : Type} (Φ : (Nat → α) → (Nat → α)) (hΦ : Guarded Φ)
    (c d : Nat → α) : gfix Φ c = gfix Φ d :=
  guarded_unique Φ hΦ _ _ (guarded_fix_isFixed Φ hΦ c) (guarded_fix_isFixed Φ hΦ d)

/-! ## The GL chain: `□` = true at every lower height -/

/-- `allBelow V n` = `V m` holds for all `m < n` (the GL box on the chain of heights). -/
def allBelow (V : Nat → Bool) : Nat → Bool
  | 0 => true
  | n + 1 => allBelow V n && V n

theorem allBelow_congr (V W : Nat → Bool) :
    ∀ n, (∀ m, m < n → V m = W m) → allBelow V n = allBelow W n := by
  intro n
  induction n with
  | zero => intro _; rfl
  | succ n ih =>
    intro h
    simp only [allBelow]
    rw [ih (fun m hm => h m (by omega)), h n (Nat.lt_succ_self n)]

/-- The Gödel operator `p ↦ ¬□p`. -/
def godelOp (V : Nat → Bool) : Nat → Bool := fun n => !(allBelow V n)

theorem godelOp_guarded : Guarded godelOp := by
  intro V W n h
  simp only [godelOp, allBelow_congr V W n h]

/-- `¬□⊥`: false at height 0, true above. -/
def godelSentence : Nat → Bool := fun n => !(allBelow (fun _ => false) n)

theorem allBelow_false_succ (n : Nat) : allBelow (fun _ => false) (n + 1) = false := by
  simp [allBelow]

theorem allBelow_succ_of_zero_false (V : Nat → Bool) (h0 : V 0 = false) :
    ∀ n, allBelow V (n + 1) = false := by
  intro n
  induction n with
  | zero => simp [allBelow, h0]
  | succ n ih =>
    show (allBelow V (n + 1) && V (n + 1)) = false
    rw [ih]; rfl

theorem godel_isFixed : godelOp godelSentence = godelSentence := by
  funext n
  cases n with
  | zero => rfl
  | succ n =>
    have h1 : allBelow godelSentence (n + 1) = false :=
      allBelow_succ_of_zero_false godelSentence rfl n
    simp only [godelOp, godelSentence, h1, allBelow_false_succ]

theorem godel_unique (V : Nat → Bool) (hV : godelOp V = V) : V = godelSentence :=
  guarded_unique godelOp godelOp_guarded V godelSentence hV godel_isFixed

/-- The unguarded liar `p ↦ ¬p` has no fixed valuation at all. -/
theorem unguarded_liar_no_fixed (V : Nat → Bool) : (fun n => !(V n)) ≠ V := by
  intro h
  exact not_ne_self (V 0) (congrFun h 0)

/-! ## The persistent record of any stream is eventually constant -/

theorem allBelow_false_after (V : Nat → Bool) (m : Nat) (hm : V m = false) :
    ∀ k, allBelow V (m + 1 + k) = false := by
  intro k
  induction k with
  | zero => simp [allBelow, hm]
  | succ k ih =>
    rw [show m + 1 + (k + 1) = (m + 1 + k) + 1 by omega]
    simp [allBelow, ih]

theorem allBelow_true_of_all (V : Nat → Bool) (h : ∀ m, V m = true) : ∀ n, allBelow V n = true := by
  intro n
  induction n with
  | zero => rfl
  | succ n ih => simp [allBelow, ih, h n]

theorem box_record_stable (V : Nat → Bool) : ∃ N, ∀ k, allBelow V (N + k) = allBelow V N := by
  by_cases h : ∃ m, V m = false
  · obtain ⟨m, hm⟩ := h
    refine ⟨m + 1, fun k => ?_⟩
    rw [allBelow_false_after V m hm k]
    have := allBelow_false_after V m hm 0
    simp only [Nat.add_zero] at this
    rw [this]
  · have h' : ∀ m, V m = true := by
      intro m
      cases hv : V m with
      | false => exact absurd ⟨m, hv⟩ h
      | true => rfl
    exact ⟨0, fun k => by rw [allBelow_true_of_all V h', allBelow_true_of_all V h']⟩

/-! ## Topos of trees: `▷Δ2 → Δ2` is constant -/

/-- A natural transformation `▷Δ2 → Δ2`: stage 0 is a map `1 → 2` (a Bool `g0`), stage `n+1` is a map
`Δ2(n) = Bool → Bool` (`g n`). Restrictions of `Δ2` are identities; `▷Δ2`'s restriction from stage 1
to stage 0 is `Bool → 1`. Naturality is the two equations below. -/
structure LaterToConst where
  g0 : Bool
  g : Nat → Bool → Bool
  nat0 : ∀ b, g 0 b = g0
  natS : ∀ n b, g (n + 1) b = g n b

theorem later_to_const_is_const (φ : LaterToConst) : ∀ n b, φ.g n b = φ.g0 := by
  intro n
  induction n with
  | zero => exact φ.nat0
  | succ n ih => intro b; rw [φ.natS n b, ih b]

theorem no_guarded_static_liar (φ : LaterToConst) : ¬ ∀ n b, φ.g n b = !b := by
  intro h
  have h1 := h 0 true
  have h2 := h 0 false
  rw [φ.nat0] at h1 h2
  rw [h1] at h2
  exact absurd h2 (by decide)

end Diag

#print axioms Diag.stable_fair_is_fixed
#print axioms Diag.liar_never_stable
#print axioms Diag.guarded_unique
#print axioms Diag.guarded_fix_isFixed
#print axioms Diag.guarded_fix_seed_indep
#print axioms Diag.godel_isFixed
#print axioms Diag.godel_unique
#print axioms Diag.unguarded_liar_no_fixed
#print axioms Diag.box_record_stable
#print axioms Diag.later_to_const_is_const
#print axioms Diag.no_guarded_static_liar
