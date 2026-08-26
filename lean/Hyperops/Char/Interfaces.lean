import Mathlib

/-!
# Theorem 4 — shared interfaces

Fixed by the lead (2026-08-25). The formal proof chain for Theorem 4 of
`theorems/characterization.md` is split across

* `Strip2.lean`    — Theorem-3 direction (level sets of `x / log x`) and normalisation,
* `Transport.lean` — Lemma A: analyticity at `1` + (L2) ⟹ `Φ x = Φ 1 * x + Psi g x`
                     for `x` large and for `x` near `1⁺`, with `g` analytic at `0`,
* `Residual.lean`  — Lemma R: the asymptotic nonvanishing of the first-strip residual,
* `Main.lean`      — assembly.

Both agents must use exactly these definitions and the statement shapes recorded here.
-/

namespace Hyperops.Char

/-- First-strip degeneracy-locus preservation: on `a + b = a * b` the operation
`Φ⁻¹(Φ a + Φ b)` returns the common value. -/
def L1 (Φ : ℝ → ℝ) : Prop :=
  ∀ a b : ℝ, 0 < a → 0 < b → a + b = a * b → Φ a + Φ b = Φ (a * b)

/-- Second-strip degeneracy-locus preservation: on `a ^ b = a * b` (real power) the
operation `Φ⁻¹(b * Φ a)` returns the common value. -/
def L2 (Φ : ℝ → ℝ) : Prop :=
  ∀ a b : ℝ, 0 < a → 0 < b → a ^ b = a * b → b * Φ a = Φ (a * b)

/-- `Psi g x = log x · g (log x / x)` — the shape every Reading-C-type solution takes
for large `x` (and near `1`) once `Φ 1 * x` is subtracted. -/
noncomputable def Psi (g : ℝ → ℝ) (x : ℝ) : ℝ :=
  Real.log x * g (Real.log x / x)

/-! ### Statement shapes (to be proved in the named files; do not restate elsewhere)

`Transport.lean` must provide

```
theorem transport (Φ : ℝ → ℝ) (hΦ : AnalyticAt ℝ Φ 1) (hL2 : L2 Φ) :
    ∃ g : ℝ → ℝ, AnalyticAt ℝ g 0 ∧ ∃ X₀ δ : ℝ, 0 < δ ∧
      (∀ x, X₀ ≤ x → Φ x = Φ 1 * x + Psi g x) ∧
      (∀ x, 1 < x → x < 1 + δ → Φ x = Φ 1 * x + Psi g x)
```

`Residual.lean` must provide

```
theorem residual_ne_zero (g g₁ : ℝ → ℝ) (K : ℕ) (hK : 1 ≤ K) (h : ℝ) (hh : h ≠ 0)
    (hg₁ : AnalyticAt ℝ g₁ 0) (hg₁0 : g₁ 0 = h)
    (hfac : ∀ᶠ w in nhds (0 : ℝ), g w = w ^ K * g₁ w) :
    ∀ᶠ x in Filter.atTop,
      Psi g x + Psi g (x / (x - 1)) - Psi g (x ^ 2 / (x - 1)) ≠ 0
```

`Main.lean` must provide

```
theorem theorem4 (Φ : ℝ → ℝ) (hΦ : AnalyticOnNhd ℝ Φ (Set.Ioi 0))
    (h1 : L1 Φ) (h2 : L2 Φ) :
    ∃ A B : ℝ, ∀ x : ℝ, 0 < x → Φ x = A * x + B * Real.log x
```
-/

/-- The locus identity behind the residual: with `a = x`, `b = x/(x-1)` one has
`a + b = a * b = x^2/(x-1)`. -/
theorem locus_point (x : ℝ) (hx : 1 < x) :
    x + x / (x - 1) = x * (x / (x - 1)) ∧ x * (x / (x - 1)) = x ^ 2 / (x - 1) := by
  have h : x - 1 ≠ 0 := by linarith
  constructor <;> field_simp <;> ring

/-- `x ↦ x` preserves both loci. -/
theorem L1_id : L1 (fun x => x) := by
  intro a b _ _ h; simpa using h

theorem L2_id : L2 (fun x => x) := by
  intro a b _ _ _; ring

/-- `log` preserves both loci. -/
theorem L1_log : L1 Real.log := by
  intro a b ha hb _; exact (Real.log_mul ha.ne' hb.ne').symm

theorem L2_log : L2 Real.log := by
  intro a b ha _ hab
  have : Real.log (a ^ b) = b * Real.log a := Real.log_rpow ha b
  rw [← hab, this]

/-- Both loci are preserved by linear combinations. -/
theorem L1_comb {Φ Ψ : ℝ → ℝ} (hΦ : L1 Φ) (hΨ : L1 Ψ) (c d : ℝ) :
    L1 (fun x => c * Φ x + d * Ψ x) := by
  intro a b ha hb h
  have h1 := hΦ a b ha hb h
  have h2 := hΨ a b ha hb h
  simp only
  linear_combination c * h1 + d * h2

theorem L2_comb {Φ Ψ : ℝ → ℝ} (hΦ : L2 Φ) (hΨ : L2 Ψ) (c d : ℝ) :
    L2 (fun x => c * Φ x + d * Ψ x) := by
  intro a b ha hb h
  have h1 := hΦ a b ha hb h
  have h2 := hΨ a b ha hb h
  simp only
  linear_combination c * h1 + d * h2

end Hyperops.Char
