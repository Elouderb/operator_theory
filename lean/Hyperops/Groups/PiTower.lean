/-
PiTower.lean  (opgroups2, pi_tower note, 2026-12-10)

Conditional statement: Schanuel's conjecture implies that π^π is transcendental.

* Schanuel's conjecture is NOT assumed as an axiom. It is the explicit `Prop`
  `SchanuelConjecture`, passed as a hypothesis.
* Formulation used: if z₁,…,zₙ ∈ ℂ are ℚ-linearly independent, then among the 2n numbers
  z₁,…,zₙ, e^{z₁},…,e^{zₙ} there are n algebraically independent ones (over ℚ).
  This is equivalent to the usual "trdeg_ℚ ℚ(z, e^z) ≥ n", because a transcendence basis of a
  finitely generated field extension can be chosen among the generators.
* Mathlib (this version) has `irrational_pi` but not the transcendence of π; the proof only
  needs irrationality of π (for the ℚ-linear independence of iπ, ln π, π ln π).

Proof: z = (iπ, ln π, π ln π) is ℚ-linearly independent (iπ is purely imaginary; the other two
are real, ln π ≠ 0, π ∉ ℚ). Their exponentials are -1, π, π^π. If π^π were algebraic, all six
numbers would be algebraic over ℚ[π, ln π], so at most 2 of them could be algebraically
independent (matroid rank of the algebraic-independence matroid), contradicting Schanuel's 3.
-/
import Mathlib

open Complex Set

namespace PiTower

/-- Schanuel's conjecture, as an explicit proposition (never assumed as an axiom). -/
def SchanuelConjecture : Prop :=
  ∀ (n : ℕ) (z : Fin n → ℂ), LinearIndependent ℚ z →
    ∃ I : Set ℂ, I ⊆ Set.range z ∪ Set.range (fun j => Complex.exp (z j)) ∧
      AlgebraicIndepOn ℚ id I ∧ I.encard = n

/-- Exchange-lemma bound: an algebraically independent set of complex numbers all algebraic
over `ℚ[S]` has at most `|S|` elements. -/
lemma encard_le_of_isAlgebraic {S I : Set ℂ} (hI : AlgebraicIndepOn ℚ id I)
    (h : ∀ y ∈ I, IsAlgebraic (Algebra.adjoin ℚ S) y) : I.encard ≤ S.encard := by
  have hsub : I ⊆ (AlgebraicIndependent.matroid ℚ ℂ).closure S := by
    rw [AlgebraicIndependent.matroid_closure_eq]
    intro y hy
    exact (Subalgebra.mem_algebraicClosure _ _).mpr (h y hy)
  calc I.encard ≤ (AlgebraicIndependent.matroid ℚ ℂ).eRk
          ((AlgebraicIndependent.matroid ℚ ℂ).closure S) :=
        (AlgebraicIndependent.matroid_indep_iff.mpr hI).encard_le_eRk_of_subset hsub
    _ = (AlgebraicIndependent.matroid ℚ ℂ).eRk S := Matroid.eRk_closure_eq _ _
    _ ≤ S.encard := Matroid.eRk_le_encard _ _

lemma isAlgebraic_I : IsAlgebraic ℚ Complex.I := by
  refine ⟨Polynomial.X ^ 2 + 1, ?_, ?_⟩
  · exact (Polynomial.monic_X_pow_add_C (1 : ℚ) two_ne_zero).ne_zero
  · simp [Complex.I_sq]

/-- Unconditional: iπ, ln π, (ln π)·π are ℚ-linearly independent (uses only π ∉ ℚ). -/
lemma linIndep_three :
    LinearIndependent ℚ ![Complex.I * (Real.pi : ℂ), ((Real.log Real.pi : ℝ) : ℂ),
      ((Real.log Real.pi * Real.pi : ℝ) : ℂ)] := by
  rw [Fintype.linearIndependent_iff]
  intro g hg
  rw [Fin.sum_univ_three] at hg
  simp only [Matrix.cons_val_zero, Matrix.cons_val_one, Matrix.cons_val_two,
    Matrix.tail_cons, Matrix.head_cons, Rat.smul_def] at hg
  have hre := congrArg Complex.re hg
  have him := congrArg Complex.im hg
  simp at hre him
  have hpi : Real.pi ≠ 0 := Real.pi_ne_zero
  have hL : Real.log Real.pi ≠ 0 := by
    have : (1 : ℝ) < Real.pi := by linarith [Real.pi_gt_three]
    exact (Real.log_pos this).ne'
  have g0 : g 0 = 0 := by simpa [hpi] using him
  -- real part: g1 L + g2 L π = 0
  have hlin : ((g 1 : ℝ) + (g 2 : ℝ) * Real.pi) * Real.log Real.pi = 0 := by
    linear_combination hre
  have h12 : (g 1 : ℝ) + (g 2 : ℝ) * Real.pi = 0 := by
    rcases mul_eq_zero.mp hlin with h | h
    · exact h
    · exact absurd h hL
  have g2 : g 2 = 0 := by
    by_contra hne
    have hne' : (g 2 : ℝ) ≠ 0 := by exact_mod_cast hne
    have : Real.pi = ((-(g 1 / g 2) : ℚ) : ℝ) := by
      push_cast
      field_simp
      linarith
    exact irrational_pi.ne_rat _ this
  have g1 : g 1 = 0 := by
    rw [g2] at h12; simpa using h12
  intro i
  fin_cases i <;> simp [g0, g1, g2]

/-- **PROVED-CONDITIONAL (Schanuel):** π^π is transcendental. -/
theorem transcendental_pi_rpow_pi (hS : SchanuelConjecture) :
    Transcendental ℚ (Real.pi ^ Real.pi) := by
  intro halg
  set L : ℝ := Real.log Real.pi with hLdef
  have hpos : 0 < Real.pi := Real.pi_pos
  have ht : Real.pi ^ Real.pi = Real.exp (L * Real.pi) := Real.rpow_def_of_pos hpos _
  -- complex algebraicity of π^π
  have halgC : IsAlgebraic ℚ ((Real.pi ^ Real.pi : ℝ) : ℂ) := by
    have := (isAlgebraic_algebraMap_iff (R := ℚ) (A := ℂ)
      (FaithfulSMul.algebraMap_injective ℝ ℂ)).mpr halg
    simpa using this
  obtain ⟨I, hIsub, hIind, hIcard⟩ := hS 3 _ linIndep_three
  set S : Set ℂ := {(Real.pi : ℂ), ((L : ℝ) : ℂ)} with hSdef
  have memA : ∀ x ∈ Algebra.adjoin ℚ S, IsAlgebraic (Algebra.adjoin ℚ S) x := by
    intro x hx
    simpa using isAlgebraic_algebraMap (A := ℂ) (⟨x, hx⟩ : Algebra.adjoin ℚ S)
  have liftQ : ∀ x : ℂ, IsAlgebraic ℚ x → IsAlgebraic (Algebra.adjoin ℚ S) x := fun x hx =>
    hx.extendScalars (FaithfulSMul.algebraMap_injective ℚ (Algebra.adjoin ℚ S))
  have hpiA : (Real.pi : ℂ) ∈ Algebra.adjoin ℚ S := Algebra.subset_adjoin (by simp [hSdef])
  have hLA : ((L : ℝ) : ℂ) ∈ Algebra.adjoin ℚ S := Algebra.subset_adjoin (by simp [hSdef])
  have hall : ∀ y ∈ I, IsAlgebraic (Algebra.adjoin ℚ S) y := by
    intro y hy
    rcases hIsub hy with ⟨j, rfl⟩ | ⟨j, rfl⟩
    · fin_cases j
      · exact (liftQ _ isAlgebraic_I).mul (memA _ hpiA)
      · exact memA _ hLA
      · have : ((L * Real.pi : ℝ) : ℂ) = ((L : ℝ) : ℂ) * (Real.pi : ℂ) := by push_cast; ring
        simp only [Fin.reduceFinMk, Matrix.cons_val]
        rw [this]
        exact memA _ (Subalgebra.mul_mem _ hLA hpiA)
    · fin_cases j
      · have : Complex.exp (Complex.I * (Real.pi : ℂ)) = -1 := by
          rw [mul_comm]; exact Complex.exp_pi_mul_I
        simp only [Fin.zero_eta, Fin.isValue, Matrix.cons_val_zero]
        rw [this]
        simpa using isAlgebraic_algebraMap (A := ℂ) (-1 : Algebra.adjoin ℚ S)
      · have : Complex.exp ((L : ℝ) : ℂ) = (Real.pi : ℂ) := by
          rw [← Complex.ofReal_exp, hLdef, Real.exp_log hpos]
        simp only [Fin.mk_one, Fin.isValue, Matrix.cons_val_one, Matrix.cons_val_zero]
        rw [this]
        exact memA _ hpiA
      · have : Complex.exp ((L * Real.pi : ℝ) : ℂ) = ((Real.pi ^ Real.pi : ℝ) : ℂ) := by
          rw [← Complex.ofReal_exp, ht]
        simp only [Fin.reduceFinMk, Matrix.cons_val]
        rw [this]
        exact liftQ _ halgC
  have h1 := encard_le_of_isAlgebraic hIind hall
  have h2 : S.encard ≤ 2 := by
    rw [hSdef]
    calc ({(Real.pi : ℂ), ((L : ℝ) : ℂ)} : Set ℂ).encard ≤ ({((L : ℝ) : ℂ)} : Set ℂ).encard + 1 :=
          Set.encard_insert_le _ _
      _ = 2 := by rw [Set.encard_singleton]; rfl
  have : (3 : ℕ∞) ≤ 2 := by
    have := h1.trans h2
    rwa [hIcard] at this
  exact absurd this (by decide)

end PiTower
