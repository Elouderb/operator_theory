/-
# Generators of generators: clean lemmas

Informal source: `D:\claudes_corner\notes\opgroups2\logic_generator.md`.

* `lawvere_fixed_point`   : (Lawvere 1969, Set case) a point-surjective `φ : A → (A → Y)` forces every
                            `f : Y → Y` to have a fixed point.
* `no_point_surjective_of_fpf` : contrapositive: one fixed-point-free endomap of `Y` rules out every surjection
                            `A → (A → Y)`.
* `bool_fpf_eq_not`       : the only fixed-point-free map `Bool → Bool` is `not` ("A if not A" is the unique liar).
* `bool_not_no_self_rep`  : hence no type surjects onto its own Bool-valued predicates (Cantor via the liar).
* `LoF.cross_ne_self`     : in the free term algebra (initial algebra) of the Laws-of-Form signature no term is
                            its own cross: re-entry is not a term of `E_∞`.
* `LoF.reentry_paradox_iff` : the re-entry equation `X = t(X)` has no Boolean solution iff `t` evaluates as `not`.
* `self_abel_eq_succ`     : a surjective `α : ℝ → ℝ` that is an Abel function of itself (`α (α x) = α x + 1`) is
                            the successor `x ↦ x + 1`.
* `self_schroeder_eq_mul` : a surjective `σ` with `σ (σ x) = c * σ x` is `x ↦ c * x`.
* `iter_value_at_two`     : the Goodstein iteration operator fixes the value at `(a, 2)`:
                            `a [n+2] 2 = a [n+1] a`; with Mathlib's `hyperoperation_two_two_eq_four` this is the
                            degeneracy rule as the invariant of the ladder generator.
* `not_least_period_two`  : the liar clock has least period 2.
-/
import Mathlib

namespace Hyperops.GeneratorChain

/-- Lawvere's fixed-point theorem in `Set`. -/
theorem lawvere_fixed_point {A Y : Type*} (φ : A → A → Y) (hφ : Function.Surjective φ)
    (f : Y → Y) : ∃ y, f y = y := by
  obtain ⟨a, ha⟩ := hφ (fun x => f (φ x x))
  refine ⟨φ a a, ?_⟩
  have := congrFun ha a
  simpa using this.symm

theorem no_point_surjective_of_fpf {A Y : Type*} (f : Y → Y) (hf : ∀ y, f y ≠ y)
    (φ : A → A → Y) : ¬ Function.Surjective φ := by
  intro hφ
  obtain ⟨y, hy⟩ := lawvere_fixed_point φ hφ f
  exact hf y hy

theorem bool_fpf_eq_not (f : Bool → Bool) (hf : ∀ b, f b ≠ b) : f = not := by
  funext b
  have h0 := hf false
  have h1 := hf true
  cases b <;> cases hb0 : f false <;> cases hb1 : f true <;> simp_all

theorem bool_not_no_self_rep {A : Type*} (φ : A → A → Bool) : ¬ Function.Surjective φ :=
  no_point_surjective_of_fpf not (by intro b; cases b <;> decide) φ

theorem not_least_period_two : (not)^[2] = id ∧ (not)^[1] ≠ id := by
  refine ⟨?_, ?_⟩
  · funext b; cases b <;> rfl
  · intro h
    have := congrFun h true
    simp at this

namespace LoF

/-- Free terms of the Laws-of-Form signature in one variable: void, the variable, cross, juxtaposition. -/
inductive Term : Type
  | void : Term
  | var : Term
  | cross : Term → Term
  | juxt : Term → Term → Term
  deriving DecidableEq

/-- Depth (stage index in `E_n`). -/
def Term.depth : Term → ℕ
  | .void => 0
  | .var => 0
  | .cross t => t.depth + 1
  | .juxt t s => max t.depth s.depth + 1

/-- Boolean semantics: cross = not, juxtaposition = or (marked = true). -/
def Term.eval (x : Bool) : Term → Bool
  | .void => false
  | .var => x
  | .cross t => !(t.eval x)
  | .juxt t s => t.eval x || s.eval x

theorem cross_ne_self (t : Term) : Term.cross t ≠ t := by
  intro h
  have := congrArg Term.depth h
  simp [Term.depth] at this

theorem reentry_paradox_iff (t : Term) :
    (∀ x : Bool, t.eval x ≠ x) ↔ (fun x => t.eval x) = not := by
  constructor
  · intro h; exact bool_fpf_eq_not _ h
  · intro h x
    have hx : t.eval x = !x := congrFun h x
    rw [hx]; cases x <;> decide

end LoF

theorem self_abel_eq_succ (α : ℝ → ℝ) (hs : Function.Surjective α)
    (h : ∀ x, α (α x) = α x + 1) : α = fun x => x + 1 := by
  funext y
  obtain ⟨x, rfl⟩ := hs y
  exact h x

theorem self_schroeder_eq_mul (σ : ℝ → ℝ) (c : ℝ) (hs : Function.Surjective σ)
    (h : ∀ x, σ (σ x) = c * σ x) : σ = fun x => c * x := by
  funext y
  obtain ⟨x, rfl⟩ := hs y
  exact h x

theorem iter_value_at_two (n a : ℕ) :
    hyperoperation (n + 2) a 2 = hyperoperation (n + 1) a a := by
  rw [hyperoperation_recursion, hyperoperation_ge_two_eq_self]

theorem degeneracy_invariant (n : ℕ) :
    hyperoperation (n + 2) 2 2 = hyperoperation (n + 1) 2 2 := by
  rw [iter_value_at_two]

end Hyperops.GeneratorChain
