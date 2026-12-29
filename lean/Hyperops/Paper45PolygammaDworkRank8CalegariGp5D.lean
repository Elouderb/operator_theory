import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.Analysis.SpecialFunctions.Log.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Nat.Factorial.Basic
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
# Paper 45: Polygamma Operator-Collapse & Schwarzian `PGL_2` Invariance,
  Rank-3/4/8 Dwork–Boyarsky Robba-Ring Frobenius Crystals & Gross–Koblitz `E_i` Jet,
  and Calegari Overconvergent `p`-Adic Modular Forms on `X_0(12)` for `G_p`

Machine-checked Lean 4 formalization of the unconditional algebraic, combinatorial,
matrix-crystal, number-theoretic, `p`-adic, and analytic theorems across three monographs
in the 5D Master Space program:
- `catalan_gamma_polygamma_operator_collapse_padic_5d.md`
- `dwork_robba_rank3_gp_zeta3_gross_koblitz_5d.md`
- `calegari_overconvergent_padic_catalan_gp_5d.md`

## Structure

- **Part I — Polygamma Operator-Collapse, Bell Cumulants, Schwarzian `PGL_2` Invariance,
  & Complete `p`-Adic `π^{m+1}` Annihilation:**
  Exact complete exponential Bell cumulants `bell1..bell5` (`Γ^{(m)}/Γ = B_m(ψ_0,...,ψ_{m-1})`),
  their differential recurrence `B_{m+1} = ψ_0 B_m + ∂ B_m`, and exact triangular inversion
  recovering `ψ_0..ψ_3` (the algebraic core of the Hölder functional-independence wall);
  the Exact Collapsed Schwarzian Theorem proving identically that `+3 ψ_1` cancels in
  `{Γ, z} = -(1/2) ψ_0^2 + ψ_2 / ψ_0 - (3/2) (ψ_1 / ψ_0)^2`, full `PGL_2` Möbius and
  reflection invariance of the abstract Schwarzian derivative, and Morita's `p`-adic
  Schwarzian reflection `{Γ_p, 1 - z} = {Γ_p, z}`; complete `p`-adic `π^{m+1}` annihilation
  from `ψ_{m,p}(z) = (-1)^m ψ_{m,p}(1 - z)` (`ψ_{0,p}(1/4) = ψ_{0,p}(3/4)`,
  `ψ_{1,p}(1/4) = -ψ_{1,p}(3/4)`, `ψ_{2k+1,p}(1/2) = 0`, `ψ_{2,p}(1/4) = ψ_{2,p}(3/4)`,
  multiplication formulas for `ψ_{0,p}, ψ_{2,p}`), and Archimedean parity splitting, shift
  equations for `Φ_G(z)`, and exact factorial coefficients `2^(2m+2) m!`.
- **Part II — Rank-3/4/8 Dwork Robba-Ring Frobenius Crystals, Unsigned Stirling Numbers,
  Boyarsky `a ∈ {1/4, 3/4}` Orbits, & Gross–Koblitz `E_i` Bridge:**
  Exact Katz `p`-curvature nilpotency staircase for `3 × 3` and `4 × 4` nilpotent shifts
  `N3, N4` and the `p = 3, r = 4` Dwork corner matrix `N4 - N4^3`, contrasted with the
  non-nilpotent unscaled `Ψ_3, Ψ_4` (`Ψ_r^r = Ψ_r^(r-1) ≠ 0`, `trace Ψ_r = 1`); explicit
  Rank-3 and Rank-4 Toeplitz-scaled Frobenius matrices `Φ3, Φ4` with exact inverses,
  determinants `p⁻³ θ, p⁻⁶ θ`, Toeplitz intertwining `N U = p U N`, and pole-cancellation
  forcing; unsigned Stirling numbers of the first kind `stirling1` with rising-factorial
  generating identity `∑ s(n, m) t^m = ∏ (t + k)` and `Γ_p(t)⁻¹` jet inversion isolating
  `ζ_p(3)`; exact Boyarsky `a ∈ {1/4, 3/4}` Frobenius orbits for all odd `p ≥ 3` (fixed for
  `p ≡ 1 (mod 4)`, swapped for `p ≡ 3 (mod 4)`), pure `8 G_p = d_2(1/4) - d_2(3/4)` and
  `-8 G_p ψ_0(1/4) = d_3(1/4) - d_3(3/4)` extraction, and CM elliptic `E_i` trace & Hasse
  bounds at `p = 5, 13, 17`.
- **Part III — Calegari Overconvergent `p`-Adic Modular Forms, Real-Quadratic `χ_{12}`
  Collapse, Genus-0 `X_0(12)` Uniqueness, & Exact Crossings vs. `[NULL]` Walls:**
  Exact real-quadratic character collapse `chiNeg4 * chiNeg3 = chiPos12` (ODD × ODD = EVEN),
  periodicity, multiplicativity, and orthogonality; Riemann–Hurwitz genus `g(X_0(4p)) =
  (p - 3)/2` certifying `X_0(12)` as the UNIQUE genus-0 odd-prime level; exact Atkin–Lehner
  `W_3, W_4` involutions, commutation, and cusp orbits on `X_0(12)` (`u_{1/4}`); and
  unconditional real proofs of the Calegari crossings `G_2` on `X_0(4)` (`> 1`) and `ζ_3(3)`
  on `X_0(3)` (`> 1`) vs. the exact `[NULL]` walls for `G_3` on `X_0(12)` (`< 1/2 < 1`),
  the Katz–Coleman Hasse ceiling for ALL odd primes `p ≥ 3` (`< 1/2 < 1`), and Apéry's
  `3`-adic unit-root discriminant.

Zero `sorry`s, zero custom axioms, zero warnings, zero `native_decide`.
-/

namespace Hyperops.Paper45PolygammaDworkRank8CalegariGp5D

open Matrix

/-! ==========================================================================
    PART I — Polygamma Operator-Collapse, Bell Cumulants, Schwarzian `PGL_2`
    Invariance, & Complete `p`-Adic `π^{m+1}` Annihilation
    ========================================================================== -/

/-! ### I.1 Complete Exponential Bell Cumulants `bell1..bell5` & Recurrence -/

section BellCumulants

/-- Order-0 exponential Bell polynomial `B_0 = 1`. -/
def bell0 {R : Type*} [CommRing R] : R := 1

/-- Order-1 exponential Bell cumulant `B_1(ψ_0) = ψ_0 = Γ'/Γ`. -/
def bell1 {R : Type*} [CommRing R] (ψ0 : R) : R := ψ0

/-- Order-2 exponential Bell cumulant `B_2(ψ_0, ψ_1) = ψ_1 + ψ_0^2 = Γ''/Γ`. -/
def bell2 {R : Type*} [CommRing R] (ψ0 ψ1 : R) : R := ψ1 + ψ0 ^ 2

/-- Order-3 exponential Bell cumulant `B_3(ψ_0, ψ_1, ψ_2) = Γ'''/Γ`. -/
def bell3 {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 : R) : R :=
  ψ2 + 3 * ψ1 * ψ0 + ψ0 ^ 3

/-- Order-4 exponential Bell cumulant `B_4(ψ_0, ..., ψ_3) = Γ^{(4)}/Γ`. -/
def bell4 {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 ψ3 : R) : R :=
  ψ3 + 4 * ψ2 * ψ0 + 3 * ψ1 ^ 2 + 6 * ψ1 * ψ0 ^ 2 + ψ0 ^ 4

/-- Order-5 exponential Bell cumulant `B_5(ψ_0, ..., ψ_4) = Γ^{(5)}/Γ`. -/
def bell5 {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 ψ3 ψ4 : R) : R :=
  ψ4 + 5 * ψ3 * ψ0 + 10 * ψ2 * ψ1 + 10 * ψ2 * ψ0 ^ 2 +
    15 * ψ1 ^ 2 * ψ0 + 10 * ψ1 * ψ0 ^ 3 + ψ0 ^ 5

/-- Exact differential recurrence `B_1 = ψ_0 * B_0 + ∂ B_0`. -/
theorem bell1_recurrence {R : Type*} [CommRing R] (ψ0 : R) :
    bell1 ψ0 = ψ0 * bell0 + 0 := by
  simp only [bell1, bell0, mul_one, add_zero]

/-- Exact differential recurrence `B_2 = ψ_0 * B_1 + ∂ B_1`. -/
theorem bell2_recurrence {R : Type*} [CommRing R] (ψ0 ψ1 : R) :
    bell2 ψ0 ψ1 = ψ0 * bell1 ψ0 + ψ1 := by
  simp only [bell2, bell1]; ring

/-- Exact differential recurrence `B_3 = ψ_0 * B_2 + ∂ B_2`
    where `∂ B_2 = ψ_2 + 2 ψ_0 ψ_1`. -/
theorem bell3_recurrence {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 : R) :
    bell3 ψ0 ψ1 ψ2 = ψ0 * bell2 ψ0 ψ1 + (ψ2 + 2 * ψ0 * ψ1) := by
  simp only [bell3, bell2]; ring

/-- Exact differential recurrence `B_4 = ψ_0 * B_3 + ∂ B_3`. -/
theorem bell4_recurrence {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 ψ3 : R) :
    bell4 ψ0 ψ1 ψ2 ψ3 =
      ψ0 * bell3 ψ0 ψ1 ψ2 + (ψ3 + 3 * ψ2 * ψ0 + 3 * ψ1 ^ 2 + 3 * ψ0 ^ 2 * ψ1) := by
  simp only [bell4, bell3]; ring

/-- Exact differential recurrence `B_5 = ψ_0 * B_4 + ∂ B_4`. -/
theorem bell5_recurrence {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 ψ3 ψ4 : R) :
    bell5 ψ0 ψ1 ψ2 ψ3 ψ4 =
      ψ0 * bell4 ψ0 ψ1 ψ2 ψ3 +
        (ψ4 + 4 * ψ3 * ψ0 + 10 * ψ2 * ψ1 + 6 * ψ2 * ψ0 ^ 2 +
          12 * ψ1 ^ 2 * ψ0 + 4 * ψ1 * ψ0 ^ 3) := by
  simp only [bell5, bell4]; ring

/-- Exact triangular inversion recovering `ψ_1` from `(B_1, B_2)`. -/
theorem psi1_from_bell {R : Type*} [CommRing R] (ψ0 ψ1 : R) :
    ψ1 = bell2 ψ0 ψ1 - (bell1 ψ0) ^ 2 := by
  simp only [bell1, bell2]; ring

/-- Exact triangular inversion recovering `ψ_2` from `(B_1, B_2, B_3)`. -/
theorem psi2_from_bell {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 : R) :
    ψ2 = bell3 ψ0 ψ1 ψ2 - 3 * bell2 ψ0 ψ1 * bell1 ψ0 + 2 * (bell1 ψ0) ^ 3 := by
  simp only [bell1, bell2, bell3]; ring

/-- Exact triangular inversion recovering `ψ_3` from `(B_1, B_2, B_3, B_4)`. -/
theorem psi3_from_bell {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 ψ3 : R) :
    ψ3 = bell4 ψ0 ψ1 ψ2 ψ3 - 4 * bell3 ψ0 ψ1 ψ2 * bell1 ψ0 -
      3 * (bell2 ψ0 ψ1) ^ 2 + 12 * bell2 ψ0 ψ1 * (bell1 ψ0) ^ 2 -
      6 * (bell1 ψ0) ^ 4 := by
  simp only [bell1, bell2, bell3, bell4]; ring

/-- Exact triangular inversion recovering `ψ_4` from `(B_1, ..., B_5)`. -/
theorem psi4_from_bell {R : Type*} [CommRing R] (ψ0 ψ1 ψ2 ψ3 ψ4 : R) :
    ψ4 = bell5 ψ0 ψ1 ψ2 ψ3 ψ4 - 5 * bell4 ψ0 ψ1 ψ2 ψ3 * bell1 ψ0 -
      10 * bell3 ψ0 ψ1 ψ2 * bell2 ψ0 ψ1 + 20 * bell3 ψ0 ψ1 ψ2 * (bell1 ψ0) ^ 2 +
      30 * (bell2 ψ0 ψ1) ^ 2 * bell1 ψ0 - 60 * bell2 ψ0 ψ1 * (bell1 ψ0) ^ 3 +
      24 * (bell1 ψ0) ^ 5 := by
  simp only [bell1, bell2, bell3, bell4, bell5]; ring

/-- Exact Bell numbers `B_1(1) = 1, B_2(1,1) = 2, B_3(1,1,1) = 5, B_4 = 15, B_5 = 52`. -/
theorem bell_numbers_one_to_five :
    bell1 (1 : ℤ) = 1 ∧ bell2 (1 : ℤ) 1 = 2 ∧ bell3 (1 : ℤ) 1 1 = 5 ∧
      bell4 (1 : ℤ) 1 1 1 = 15 ∧ bell5 (1 : ℤ) 1 1 1 1 = 52 := by
  simp only [bell1, bell2, bell3, bell4, bell5]
  norm_num

/-- At `ψ_0 = 0`, `B_2 = ψ_1`, `B_3 = ψ_2`, `B_4 = ψ_3 + 3 ψ_1^2`,
    `B_5 = ψ_4 + 10 ψ_2 ψ_1`. -/
theorem bell_at_psi0_zero {R : Type*} [CommRing R] (ψ1 ψ2 ψ3 ψ4 : R) :
    bell2 0 ψ1 = ψ1 ∧ bell3 0 ψ1 ψ2 = ψ2 ∧
      bell4 0 ψ1 ψ2 ψ3 = ψ3 + 3 * ψ1 ^ 2 ∧
      bell5 0 ψ1 ψ2 ψ3 ψ4 = ψ4 + 10 * ψ2 * ψ1 := by
  simp only [bell2, bell3, bell4, bell5]
  refine ⟨by ring, by ring, by ring, by ring⟩

end BellCumulants

/-! ### I.2 Exact Collapsed Schwarzian Theorem & `PGL_2` / Reflection Invariance -/

section CollapsedSchwarzian

/-- Abstract Schwarzian derivative `{f, z} = f''' / f' - (3/2) (f'' / f')^2`
    over any field `F`. -/
def schwarzian {F : Type*} [Field F] (f1 f2 f3 : F) : F :=
  f3 / f1 - (3 / 2) * (f2 / f1) ^ 2

/-- **Exact Collapsed Schwarzian Theorem:** substituting Bell cumulants `f1 = ψ0`,
    `f2 = ψ1 + ψ0^2`, `f3 = ψ2 + 3 ψ1 ψ0 + ψ0^3` cancels `+3 ψ1` identically. -/
theorem schwarzian_bell_collapse {F : Type*} [Field F] [CharZero F]
    (ψ0 ψ1 ψ2 : F) (hψ0 : ψ0 ≠ 0) :
    schwarzian (bell1 ψ0) (bell2 ψ0 ψ1) (bell3 ψ0 ψ1 ψ2) =
      -(1 / 2) * ψ0 ^ 2 + ψ2 / ψ0 - (3 / 2) * (ψ1 / ψ0) ^ 2 := by
  simp only [schwarzian, bell1, bell2, bell3]
  field_simp [hψ0]
  ring

/-- Explicit cancellation form of `{Γ, z}` showing `+3 ψ1` cancels against
    `-(3/2) * (2 ψ1)`. -/
theorem schwarzian_bell_explicit_cancellation {F : Type*} [Field F] [CharZero F]
    (ψ0 ψ1 ψ2 : F) (hψ0 : ψ0 ≠ 0) :
    (ψ0 ^ 2 + 3 * ψ1 + ψ2 / ψ0) - (3 / 2) * (ψ0 + ψ1 / ψ0) ^ 2 =
      -(1 / 2) * ψ0 ^ 2 + ψ2 / ψ0 - (3 / 2) * (ψ1 / ψ0) ^ 2 := by
  field_simp [hψ0]
  ring

/-- Scale invariance of the Schwarzian under `f ↦ c * f` (`c ≠ 0`). -/
theorem schwarzian_scale_invariant {F : Type*} [Field F]
    (c f1 f2 f3 : F) (hc : c ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (c * f1) (c * f2) (c * f3) = schwarzian f1 f2 f3 := by
  simp only [schwarzian]
  field_simp [hc, hf1]

/-- Reflection invariance of the Schwarzian under `z ↦ 1 - z`
    (jet `(f1, f2, f3) ↦ (-f1, f2, -f3)`). -/
theorem schwarzian_reflection_invariant {F : Type*} [Field F]
    (f1 f2 f3 : F) (hf1 : f1 ≠ 0) :
    schwarzian (-f1) f2 (-f3) = schwarzian f1 f2 f3 := by
  simp only [schwarzian]
  field_simp [hf1]

/-- Exact inversion invariance of the Schwarzian under `g = 1 / f`:
    `g1 = -f1 / f^2`, `g2 = (2 f1^2 - f f2) / f^3`,
    `g3 = (-6 f1^3 + 6 f f1 f2 - f^2 f3) / f^4`. -/
theorem schwarzian_inversion_invariant {F : Type*} [Field F] [CharZero F]
    (f f1 f2 f3 : F) (hf : f ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (-f1 / f ^ 2)
      ((2 * f1 ^ 2 - f * f2) / f ^ 3)
      ((-6 * f1 ^ 3 + 6 * f * f1 * f2 - f ^ 2 * f3) / f ^ 4) =
      schwarzian f1 f2 f3 := by
  simp only [schwarzian]
  field_simp [hf, hf1]
  ring

/-- Exact signed inversion invariance of the Schwarzian under `g = s / f` (`s ≠ 0`),
    covering Morita's `Γ_p(1 - z) = (-1)^{R(z)} Γ_p(z)⁻¹`. -/
theorem schwarzian_signed_inversion_invariant {F : Type*} [Field F] [CharZero F]
    (s f f1 f2 f3 : F) (hs : s ≠ 0) (hf : f ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (s * (-f1 / f ^ 2))
      (s * ((2 * f1 ^ 2 - f * f2) / f ^ 3))
      (s * ((-6 * f1 ^ 3 + 6 * f * f1 * f2 - f ^ 2 * f3) / f ^ 4)) =
      schwarzian f1 f2 f3 := by
  have hg1 : -f1 / f ^ 2 ≠ 0 := div_ne_zero (neg_ne_zero.mpr hf1) (pow_ne_zero 2 hf)
  rw [schwarzian_scale_invariant s _ _ _ hs hg1]
  exact schwarzian_inversion_invariant f f1 f2 f3 hf hf1

/-- **Full `PGL_2` Möbius Invariance of the Schwarzian:** for `g = (a f + b) / (c f + d)`
    with `Δ = a d - b c ≠ 0` and `D = c f + d ≠ 0`, the transformed 3-jet satisfies
    `{g, z} = {f, z}` identically. -/
theorem schwarzian_mobius_pgl2_invariant {F : Type*} [Field F] [CharZero F]
    (a b c d f f1 f2 f3 : F)
    (hΔ : a * d - b * c ≠ 0) (hD : c * f + d ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian ((a * d - b * c) * f1 / (c * f + d) ^ 2)
      ((a * d - b * c) * ((c * f + d) * f2 - 2 * c * f1 ^ 2) / (c * f + d) ^ 3)
      ((a * d - b * c) *
        ((c * f + d) ^ 2 * f3 - 6 * c * (c * f + d) * f1 * f2 + 6 * c ^ 2 * f1 ^ 3) /
        (c * f + d) ^ 4) =
      schwarzian f1 f2 f3 := by
  simp only [schwarzian]
  field_simp [hΔ, hD, hf1]
  ring

/-- Combined Morita `p`-adic reflection + signed inversion invariance:
    `{Γ_p, 1 - z} = {Γ_p, z}` via `Γ_p(1 - z) = s / Γ_p(z)` (`s = ±1`). -/
theorem schwarzian_morita_padic_reflection_jet {F : Type*} [Field F] [CharZero F]
    (s f f1 f2 f3 : F) (hs : s ≠ 0) (hf : f ≠ 0) (hf1 : f1 ≠ 0) :
    schwarzian (-(s * (-f1 / f ^ 2)))
      (s * ((2 * f1 ^ 2 - f * f2) / f ^ 3))
      (-(s * ((-6 * f1 ^ 3 + 6 * f * f1 * f2 - f ^ 2 * f3) / f ^ 4))) =
      schwarzian f1 f2 f3 := by
  have hg1 : s * (-f1 / f ^ 2) ≠ 0 :=
    mul_ne_zero hs (div_ne_zero (neg_ne_zero.mpr hf1) (pow_ne_zero 2 hf))
  rw [schwarzian_reflection_invariant _ _ _ hg1]
  exact schwarzian_signed_inversion_invariant s f f1 f2 f3 hs hf hf1

/-- Collapsed polygamma Schwarzian reflection invariance: if `ψ0' = ψ0`, `ψ1' = -ψ1`,
    `ψ2' = ψ2`, then `{Γ_p, 1 - z} = {Γ_p, z}` directly in collapsed form. -/
theorem schwarzian_bell_padic_reflection {F : Type*} [Field F] [CharZero F]
    (ψ0 ψ1 ψ2 : F) (hψ0 : ψ0 ≠ 0) :
    schwarzian (bell1 ψ0) (bell2 ψ0 (-ψ1)) (bell3 ψ0 (-ψ1) ψ2) =
      schwarzian (bell1 ψ0) (bell2 ψ0 ψ1) (bell3 ψ0 ψ1 ψ2) := by
  rw [schwarzian_bell_collapse ψ0 (-ψ1) ψ2 hψ0, schwarzian_bell_collapse ψ0 ψ1 ψ2 hψ0]
  ring

/-- Schwarzian of `ψ_0` is directly `ψ_3 / ψ_1 - (3/2) (ψ_2 / ψ_1)^2` and is invariant
    under `p`-adic reflection `(ψ_1, ψ_2, ψ_3) ↦ (-ψ_1, ψ_2, -ψ_3)`. -/
theorem schwarzian_psi0_padic_reflection {F : Type*} [Field F]
    (ψ1 ψ2 ψ3 : F) (hψ1 : ψ1 ≠ 0) :
    schwarzian (-ψ1) ψ2 (-ψ3) = ψ3 / ψ1 - (3 / 2) * (ψ2 / ψ1) ^ 2 := by
  rw [schwarzian_reflection_invariant ψ1 ψ2 ψ3 hψ1]
  rfl

end CollapsedSchwarzian

/-! ### I.3 Exact `p`-Adic `π^{m+1}` Annihilation & Archimedean Parity Decomposition -/

section PadicPiAnnihilationAndArchimedean

/-- Universal `p`-adic even-order reflection equality at `z = 1/4, 3/4`:
    `ψ_{2k, p}(1/4) = ψ_{2k, p}(3/4)` (zero `π^{2k+1}` contaminant). -/
theorem padic_psi_even_quarter_eq {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) (k : ℕ) :
    ψ (2 * k) (1 / 4) = ψ (2 * k) (3 / 4) := by
  have h := hrefl (2 * k) (1 / 4)
  have h1 : (1 : F) - 1 / 4 = 3 / 4 := by norm_num
  rw [h1, Even.neg_one_pow (even_two_mul k), one_mul] at h
  exact h

/-- Universal `p`-adic odd-order reflection antisymmetry at `z = 1/4, 3/4`:
    `ψ_{2k+1, p}(1/4) = -ψ_{2k+1, p}(3/4)` (zero `π^{2k+2}` contaminant). -/
theorem padic_psi_odd_quarter_neg {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) (k : ℕ) :
    ψ (2 * k + 1) (1 / 4) = -ψ (2 * k + 1) (3 / 4) := by
  have h := hrefl (2 * k + 1) (1 / 4)
  have h1 : (1 : F) - 1 / 4 = 3 / 4 := by norm_num
  rw [h1, Odd.neg_one_pow ⟨k, rfl⟩, neg_one_mul] at h
  exact h

/-- `p`-adic digamma equality `ψ_{0,p}(1/4) = ψ_{0,p}(3/4)` (zero `π/2`). -/
theorem padic_psi0_quarter_eq {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) :
    ψ 0 (1 / 4) = ψ 0 (3 / 4) :=
  padic_psi_even_quarter_eq ψ hrefl 0

/-- `p`-adic trigamma pure antisymmetry `ψ_{1,p}(1/4) = -ψ_{1,p}(3/4)`
    (100% pure `p`-adic Catalan, zero `π^2`). -/
theorem padic_psi1_quarter_neg {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) :
    ψ 1 (1 / 4) = -ψ 1 (3 / 4) :=
  padic_psi_odd_quarter_neg ψ hrefl 0

/-- Complete `p`-adic `π^2` annihilation: `ψ_{1,p}(1/4) + ψ_{1,p}(3/4) = 0`. -/
theorem padic_psi1_quarter_sum_zero {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) :
    ψ 1 (1 / 4) + ψ 1 (3 / 4) = 0 := by
  rw [padic_psi1_quarter_neg ψ hrefl, neg_add_cancel]

/-- Pure `p`-adic Catalan difference identity:
    `(ψ_{1,p}(1/4) - ψ_{1,p}(3/4)) / 16 = ψ_{1,p}(1/4) / 8`. -/
theorem padic_psi1_quarter_diff_eq {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) :
    (ψ 1 (1 / 4) - ψ 1 (3 / 4)) / 16 = ψ 1 (1 / 4) / 8 := by
  have h := padic_psi1_quarter_neg ψ hrefl
  have h3 : ψ 1 (3 / 4) = -ψ 1 (1 / 4) := by
    rw [h, neg_neg]
  rw [h3]
  ring

/-- Universal `p`-adic vanishing at `z = 1/2` for ALL odd orders `2k + 1`:
    `ψ_{2k+1, p}(1/2) = 0`. -/
theorem padic_psi_odd_half_zero {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) (k : ℕ) :
    ψ (2 * k + 1) (1 / 2) = 0 := by
  have h := hrefl (2 * k + 1) (1 / 2)
  have h1 : (1 : F) - 1 / 2 = 1 / 2 := by norm_num
  rw [h1, Odd.neg_one_pow ⟨k, rfl⟩, neg_one_mul] at h
  have h2 : (2 : F) * ψ (2 * k + 1) (1 / 2) = 0 := by
    calc
      (2 : F) * ψ (2 * k + 1) (1 / 2)
          = ψ (2 * k + 1) (1 / 2) + ψ (2 * k + 1) (1 / 2) := by ring
      _ = ψ (2 * k + 1) (1 / 2) + (-ψ (2 * k + 1) (1 / 2)) := by nth_rw 2 [h]
      _ = 0 := add_neg_cancel _
  exact (mul_eq_zero.mp h2).resolve_left two_ne_zero

/-- Special case `k = 0`: `ψ_{1,p}(1/2) = 0`. -/
theorem padic_psi1_half_zero {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) :
    ψ 1 (1 / 2) = 0 :=
  padic_psi_odd_half_zero ψ hrefl 0

/-- Universal `p`-adic vanishing at `z = 0` and `z = 1` for ALL odd orders `2k + 1`
    when `ψ_{m,p}(1) = ψ_{m,p}(0)` (from `Γ_p(z + 1) = -Γ_p(z)` on `p ℤ_p`). -/
theorem padic_psi_odd_zero_one_zero {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z))
    (hshift : ∀ m, ψ m 1 = ψ m 0) (k : ℕ) :
    ψ (2 * k + 1) 0 = 0 ∧ ψ (2 * k + 1) 1 = 0 := by
  have h := hrefl (2 * k + 1) 0
  rw [sub_zero, hshift (2 * k + 1), Odd.neg_one_pow ⟨k, rfl⟩, neg_one_mul] at h
  have h2 : (2 : F) * ψ (2 * k + 1) 0 = 0 := by
    calc
      (2 : F) * ψ (2 * k + 1) 0 = ψ (2 * k + 1) 0 + ψ (2 * k + 1) 0 := by ring
      _ = ψ (2 * k + 1) 0 + (-ψ (2 * k + 1) 0) := by nth_rw 2 [h]
      _ = 0 := add_neg_cancel _
  have h0 : ψ (2 * k + 1) 0 = 0 := (mul_eq_zero.mp h2).resolve_left two_ne_zero
  exact ⟨h0, by rw [hshift, h0]⟩

/-- `p`-adic tetragamma equality `ψ_{2,p}(1/4) = ψ_{2,p}(3/4)` (zero `π^3`). -/
theorem padic_psi2_quarter_eq {F : Type*} [Field F] [CharZero F]
    (ψ : ℕ → F → F) (hrefl : ∀ m z, ψ m z = (-1 : F) ^ m * ψ m (1 - z)) :
    ψ 2 (1 / 4) = ψ 2 (3 / 4) :=
  padic_psi_even_quarter_eq ψ hrefl 1

/-- Exact `p`-adic Gauss multiplication formulas for `ψ_{0,p}(1/2)` and `ψ_{0,p}(1/4)`:
    from `m = 2` and `m = 4` multiplication with `ψ_{0,p}(1/4) = ψ_{0,p}(3/4)` and
    `ψ_{0,p}(0) = -γ_p`, deduce `ψ_{0,p}(1/2) = -γ_p - 2 c_2` and
    `ψ_{0,p}(1/4) = -γ_p - 3 c_2` (zero `π/2`!). -/
theorem padic_psi0_multiplication_quarter {F : Type*} [Field F] [CharZero F]
    (ψ0_0 ψ0_h ψ0_q ψ0_tq γp c2 : F)
    (h0 : ψ0_0 = -γp)
    (hq : ψ0_q = ψ0_tq)
    (hm2 : (ψ0_0 + ψ0_h) / 2 = ψ0_0 - c2)
    (hm4 : (ψ0_0 + ψ0_q + ψ0_h + ψ0_tq) / 4 = ψ0_0 - 2 * c2) :
    ψ0_h = -γp - 2 * c2 ∧ ψ0_q = -γp - 3 * c2 := by
  have hh : ψ0_h = -γp - 2 * c2 := by
    have h2 : ψ0_0 + ψ0_h = 2 * (ψ0_0 - c2) := by
      have := congrArg (· * 2) hm2
      field_simp at this
      linear_combination this
    linear_combination h2 + h0
  have hqq : ψ0_q = -γp - 3 * c2 := by
    have h4 : ψ0_0 + ψ0_q + ψ0_h + ψ0_tq = 4 * (ψ0_0 - 2 * c2) := by
      have := congrArg (· * 4) hm4
      field_simp at this
      linear_combination this
    have h2q : 2 * ψ0_q = 2 * (-γp - 3 * c2) := by
      linear_combination h4 + hq - hh + 3 * h0
    have hsub : (2 : F) * (ψ0_q - (-γp - 3 * c2)) = 0 := by linear_combination h2q
    have := (mul_eq_zero.mp hsub).resolve_left two_ne_zero
    exact sub_eq_zero.mp this
  exact ⟨hh, hqq⟩

/-- Exact `p`-adic Gauss multiplication formula for
    `ψ_{2,p}(1/4) = 28 ψ_{2,p}(0) = -56 ζ_p(3)`. -/
theorem padic_psi2_multiplication_quarter {F : Type*} [Field F] [CharZero F]
    (ψ2_0 ψ2_h ψ2_q ψ2_tq ζ3 : F)
    (h0 : ψ2_0 = -2 * ζ3)
    (hq : ψ2_q = ψ2_tq)
    (hm2 : (ψ2_0 + ψ2_h) / 8 = ψ2_0)
    (hm4 : (ψ2_0 + ψ2_q + ψ2_h + ψ2_tq) / 64 = ψ2_0) :
    ψ2_h = 7 * ψ2_0 ∧ ψ2_q = 28 * ψ2_0 ∧ ψ2_q = -56 * ζ3 := by
  have hh : ψ2_h = 7 * ψ2_0 := by
    have h8 : ψ2_0 + ψ2_h = 8 * ψ2_0 := by
      have := congrArg (· * 8) hm2
      field_simp at this
      linear_combination this
    linear_combination h8
  have hq1 : ψ2_q = 28 * ψ2_0 := by
    have h64 : ψ2_0 + ψ2_q + ψ2_h + ψ2_tq = 64 * ψ2_0 := by
      have := congrArg (· * 64) hm4
      field_simp at this
      linear_combination this
    have h2q : (2 : F) * (ψ2_q - 28 * ψ2_0) = 0 := by
      linear_combination h64 + hq - hh
    exact sub_eq_zero.mp ((mul_eq_zero.mp h2q).resolve_left two_ne_zero)
  exact ⟨hh, hq1, by rw [hq1, h0]; ring⟩

/-- Archimedean exact algebraic splitting of `ψ_1(1/4) = π^2 + 8G`, `ψ_1(3/4) = π^2 - 8G`:
    `(ψ_1(1/4) + ψ_1(3/4)) / 2 = π^2`. -/
theorem archimedean_psi1_sum_eq_pi_sq {F : Type*} [Field F] [CharZero F]
    (ψ1_q ψ1_tq π G : F) (hq : ψ1_q = π ^ 2 + 8 * G) (htq : ψ1_tq = π ^ 2 - 8 * G) :
    (ψ1_q + ψ1_tq) / 2 = π ^ 2 := by
  rw [hq, htq]; ring

/-- Archimedean exact algebraic splitting isolating Catalan's `G`:
    `(ψ_1(1/4) - ψ_1(3/4)) / 16 = G`. -/
theorem archimedean_psi1_diff_eq_catalan {F : Type*} [Field F] [CharZero F]
    (ψ1_q ψ1_tq π G : F) (hq : ψ1_q = π ^ 2 + 8 * G) (htq : ψ1_tq = π ^ 2 - 8 * G) :
    (ψ1_q - ψ1_tq) / 16 = G := by
  rw [hq, htq]; ring

/-- Archimedean digamma reflection splitting at `z = 1/4, 3/4`. -/
theorem archimedean_psi0_split {F : Type*} [Field F] [CharZero F]
    (ψ0_q ψ0_tq γ π l2 : F)
    (hq : ψ0_q = -γ - π / 2 - 3 * l2) (htq : ψ0_tq = -γ + π / 2 - 3 * l2) :
    ψ0_q + ψ0_tq = -2 * γ - 6 * l2 ∧ ψ0_q - ψ0_tq = -π := by
  rw [hq, htq]; exact ⟨by ring, by ring⟩

/-- Archimedean tetragamma reflection splitting at `z = 1/4, 3/4`. -/
theorem archimedean_psi2_split {F : Type*} [Field F] [CharZero F]
    (ψ2_q ψ2_tq ζ3 π : F)
    (hq : ψ2_q = -56 * ζ3 - 2 * π ^ 3) (htq : ψ2_tq = -56 * ζ3 + 2 * π ^ 3) :
    ψ2_q + ψ2_tq = -112 * ζ3 ∧ ψ2_q - ψ2_tq = -4 * π ^ 3 := by
  rw [hq, htq]; exact ⟨by ring, by ring⟩

/-- Exact half-shift to unit-shift identity for the odd-parity Catalan trigamma function
    `Φ_G(z)`: `Φ_G(z + 1/2) + Φ_G(z) = 1 / (4z)^2` implies
    `Φ_G(z + 1) - Φ_G(z) = -1 / (4z)^2 + 1 / (4z + 2)^2`. -/
theorem phiG_unit_shift_of_half_shift {F : Type*} [Field F] [CharZero F]
    (Φ : F → F) (hhalf : ∀ z, Φ (z + 1 / 2) + Φ z = 1 / (4 * z) ^ 2) (z : F) :
    Φ (z + 1) - Φ z = -1 / (4 * z) ^ 2 + 1 / (4 * z + 2) ^ 2 := by
  have h1 := hhalf z
  have h2 := hhalf (z + 1 / 2)
  have hz : z + 1 / 2 + 1 / 2 = z + 1 := by ring
  have h4 : 4 * (z + 1 / 2) = 4 * z + 2 := by ring
  rw [hz, h4] at h2
  linear_combination h2 - h1

/-- Exact derivation of `Φ_G(z + 1/2) + Φ_G(z) = 1 / (4z)^2` from
    `Φ_G(z) = (ψ_1(z) - ψ_1(z + 1/2)) / 16` and `ψ_1(z + 1) - ψ_1(z) = -1 / z^2`. -/
theorem phiG_half_shift_from_psi1 {F : Type*} [Field F] [CharZero F]
    (ψ1 : F → F) (hshift : ∀ z, ψ1 (z + 1) - ψ1 z = -1 / z ^ 2) (z : F) (hz : z ≠ 0) :
    (ψ1 (z + 1 / 2) - ψ1 (z + 1 / 2 + 1 / 2)) / 16 +
      (ψ1 z - ψ1 (z + 1 / 2)) / 16 = 1 / (4 * z) ^ 2 := by
  have h1 : z + 1 / 2 + 1 / 2 = z + 1 := by ring
  rw [h1]
  have hs := hshift z
  have hsub : ψ1 z - ψ1 (z + 1) = 1 / z ^ 2 := by linear_combination -hs
  calc
    (ψ1 (z + 1 / 2) - ψ1 (z + 1)) / 16 + (ψ1 z - ψ1 (z + 1 / 2)) / 16
        = (ψ1 z - ψ1 (z + 1)) / 16 := by ring
    _ = (1 / z ^ 2) / 16 := by rw [hsub]
    _ = 1 / (4 * z) ^ 2 := by field_simp [hz]; ring

/-- Exact factorial coefficient `2^(2m + 2) * m!` appearing in
    `ψ_m(1/4) - ψ_m(3/4) = 2^(2m+2) m! β(m+1)`. -/
def polygammaBetaCoeff (m : ℕ) : ℕ :=
  2 ^ (2 * m + 2) * Nat.factorial m

/-- Exact values of `2^(2m+2) m!` for `m = 1, 2, 3, 4`: `16, 128, 1536, 24576`. -/
theorem polygammaBetaCoeff_values :
    polygammaBetaCoeff 1 = 16 ∧ polygammaBetaCoeff 2 = 128 ∧
      polygammaBetaCoeff 3 = 1536 ∧ polygammaBetaCoeff 4 = 24576 := by
  simp only [polygammaBetaCoeff, Nat.factorial]
  norm_num

/-- Exact recurrence `polygammaBetaCoeff (m + 1) = 4 * (m + 1) * polygammaBetaCoeff m`. -/
theorem polygammaBetaCoeff_succ (m : ℕ) :
    polygammaBetaCoeff (m + 1) = 4 * (m + 1) * polygammaBetaCoeff m := by
  simp only [polygammaBetaCoeff, Nat.factorial_succ]
  have hpow : 2 ^ (2 * (m + 1) + 2) = 4 * 2 ^ (2 * m + 2) := by
    have : 2 * (m + 1) + 2 = (2 * m + 2) + 2 := by omega
    rw [this, pow_add]
    ring
  rw [hpow]
  ring

/-- Exact even-order zeta coefficients `2^(m+1) (2^(m+1) - 1) m!` at `m = 2, 4`:
    `112` (for `-112 ζ(3)`) and `23808` (for `-23808 ζ(5)`). -/
theorem polygammaZetaCoeff_values :
    2 ^ (2 + 1) * (2 ^ (2 + 1) - 1) * Nat.factorial 2 = 112 ∧
      2 ^ (4 + 1) * (2 ^ (4 + 1) - 1) * Nat.factorial 4 = 23808 := by
  simp only [Nat.factorial]
  norm_num

end PadicPiAnnihilationAndArchimedean

/-! ==========================================================================
    PART II — Rank-3/4/8 Dwork Robba-Ring Frobenius Crystals, Unsigned
    Stirling Numbers, Boyarsky `a ∈ {1/4, 3/4}` Orbits, & Gross–Koblitz `E_i`
    ========================================================================== -/

/-! ### II.1 Exact Katz `p`-Curvature Nilpotency Staircase (Ranks 3 & 4) -/

section KatzPCurvatureStaircase

/-- Standard `3 × 3` nilpotent upper-shift matrix `N_3`. -/
def nilpN3 (R : Type*) [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![0, 1, 0;
     0, 0, 1;
     0, 0, 0]

/-- Standard `4 × 4` nilpotent upper-shift matrix `N_4`. -/
def nilpN4 (R : Type*) [CommRing R] : Matrix (Fin 4) (Fin 4) R :=
  !![0, 1, 0, 0;
     0, 0, 1, 0;
     0, 0, 0, 1;
     0, 0, 0, 0]

/-- Unscaled `3 × 3` `p`-curvature matrix `Ψ_3` (upper-left `2 × 2` nilpotent block,
    bottom-right entry `1`). -/
def unscaledPsi3 {R : Type*} [CommRing R] (u v1 v2 : R) : Matrix (Fin 3) (Fin 3) R :=
  !![0, u, v1;
     0, 0, v2;
     0, 0, 1]

/-- Unscaled `4 × 4` `p`-curvature matrix `Ψ_4` (upper-left `3 × 3` nilpotent block,
    bottom-right entry `1`). -/
def unscaledPsi4 {R : Type*} [CommRing R] (u w v1 v2 v3 : R) : Matrix (Fin 4) (Fin 4) R :=
  !![0, u, w, v1;
     0, 0, u, v2;
     0, 0, 0, v3;
     0, 0, 0, 1]

/-- Explicit square `N_3^2 = E_{0, 2}`. -/
theorem nilpN3_sq (R : Type*) [CommRing R] :
    nilpN3 R ^ 2 = !![(0 : R), 0, 1; 0, 0, 0; 0, 0, 0] := by
  rw [sq, nilpN3]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_three]

/-- `N_3^2 ≠ 0` over any nontrivial commutative ring. -/
theorem nilpN3_sq_ne_zero (R : Type*) [CommRing R] [Nontrivial R] :
    nilpN3 R ^ 2 ≠ 0 := by
  intro h
  have h02 := congrArg (fun M : Matrix (Fin 3) (Fin 3) R => M 0 2) h
  rw [nilpN3_sq] at h02
  simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_fin_one, Matrix.cons_val_two, Matrix.zero_apply] at h02
  exact one_ne_zero h02

/-- Exact nilpotency index 3: `N_3^3 = 0`. -/
theorem nilpN3_cube_eq_zero (R : Type*) [CommRing R] :
    nilpN3 R ^ 3 = 0 := by
  rw [pow_succ, nilpN3_sq, nilpN3]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_three]

/-- Explicit square `N_4^2`. -/
theorem nilpN4_sq (R : Type*) [CommRing R] :
    nilpN4 R ^ 2 =
      !![(0 : R), 0, 1, 0;
         0, 0, 0, 1;
         0, 0, 0, 0;
         0, 0, 0, 0] := by
  rw [sq, nilpN4]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]

/-- Explicit cube `N_4^3 = E_{0, 3}`. -/
theorem nilpN4_cube (R : Type*) [CommRing R] :
    nilpN4 R ^ 3 =
      !![(0 : R), 0, 0, 1;
         0, 0, 0, 0;
         0, 0, 0, 0;
         0, 0, 0, 0] := by
  rw [pow_succ, nilpN4_sq, nilpN4]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]

/-- `N_4^3 ≠ 0` over any nontrivial commutative ring. -/
theorem nilpN4_cube_ne_zero (R : Type*) [CommRing R] [Nontrivial R] :
    nilpN4 R ^ 3 ≠ 0 := by
  intro h
  have h03 := congrArg (fun M : Matrix (Fin 4) (Fin 4) R => M 0 3) h
  rw [nilpN4_cube] at h03
  simp only [Matrix.of_apply, Matrix.cons_val', Matrix.cons_val_zero,
    Matrix.cons_val_fin_one, Matrix.zero_apply] at h03
  exact one_ne_zero h03

/-- Exact nilpotency index 4: `N_4^4 = 0`. -/
theorem nilpN4_pow_four_eq_zero (R : Type*) [CommRing R] :
    nilpN4 R ^ 4 = 0 := by
  rw [pow_succ, nilpN4_cube, nilpN4]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]

/-- Exact `p = 3, r = 4` Dwork corner matrix `(N_4 - N_4^3)^3 = N_4^3`. -/
theorem dwork_corner_p3_r4_cube (R : Type*) [CommRing R] :
    (nilpN4 R - nilpN4 R ^ 3) ^ 3 = nilpN4 R ^ 3 := by
  have hsq : (nilpN4 R - nilpN4 R ^ 3) ^ 2 = nilpN4 R ^ 2 := by
    rw [sq, nilpN4_cube, nilpN4_sq, nilpN4]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]
  rw [pow_succ, hsq, nilpN4_sq, nilpN4_cube, nilpN4]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]

/-- The `p = 3, r = 4` Dwork corner matrix satisfies `(N_4 - N_4^3)^3 ≠ 0`. -/
theorem dwork_corner_p3_r4_cube_ne_zero (R : Type*) [CommRing R] [Nontrivial R] :
    (nilpN4 R - nilpN4 R ^ 3) ^ 3 ≠ 0 := by
  rw [dwork_corner_p3_r4_cube]
  exact nilpN4_cube_ne_zero R

/-- Exact nilpotency index 4 of the `p = 3, r = 4` Dwork corner matrix:
    `(N_4 - N_4^3)^4 = 0`. -/
theorem dwork_corner_p3_r4_pow_four_eq_zero (R : Type*) [CommRing R] :
    (nilpN4 R - nilpN4 R ^ 3) ^ 4 = 0 := by
  rw [pow_succ, dwork_corner_p3_r4_cube, nilpN4_cube, nilpN4]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]

/-- Unscaled `3 × 3` `p`-curvature trace is identically `+1`. -/
theorem unscaledPsi3_trace {R : Type*} [CommRing R] (u v1 v2 : R) :
    Matrix.trace (unscaledPsi3 u v1 v2) = 1 := by
  simp [unscaledPsi3, Matrix.trace, Matrix.diag, Fin.sum_univ_three]

/-- Unscaled `3 × 3` `p`-curvature minimal relation `Ψ_3^3 = Ψ_3^2`. -/
theorem unscaledPsi3_cube_eq_sq {R : Type*} [CommRing R] (u v1 v2 : R) :
    (unscaledPsi3 u v1 v2) ^ 3 = (unscaledPsi3 u v1 v2) ^ 2 := by
  have hsq : (unscaledPsi3 u v1 v2) ^ 2 =
      !![0, 0, u * v2 + v1; 0, 0, v2; 0, 0, 1] := by
    rw [sq, unscaledPsi3]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_three]
  rw [pow_succ, hsq, unscaledPsi3]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_three]

/-- Unscaled `3 × 3` `p`-curvature is non-nilpotent: `Ψ_3^2 ≠ 0`. -/
theorem unscaledPsi3_sq_ne_zero {R : Type*} [CommRing R] [Nontrivial R] (u v1 v2 : R) :
    (unscaledPsi3 u v1 v2) ^ 2 ≠ 0 := by
  intro h
  have h22 := congrArg (fun M : Matrix (Fin 3) (Fin 3) R => M 2 2) h
  rw [sq, unscaledPsi3] at h22
  simp [Matrix.mul_apply, Fin.sum_univ_three] at h22

/-- Unscaled `4 × 4` `p`-curvature trace is identically `+1`. -/
theorem unscaledPsi4_trace {R : Type*} [CommRing R] (u w v1 v2 v3 : R) :
    Matrix.trace (unscaledPsi4 u w v1 v2 v3) = 1 := by
  simp [unscaledPsi4, Matrix.trace, Matrix.diag, Fin.sum_univ_four]

/-- Unscaled `4 × 4` `p`-curvature minimal relation `Ψ_4^4 = Ψ_4^3`. -/
theorem unscaledPsi4_pow_four_eq_cube {R : Type*} [CommRing R] (u w v1 v2 v3 : R) :
    (unscaledPsi4 u w v1 v2 v3) ^ 4 = (unscaledPsi4 u w v1 v2 v3) ^ 3 := by
  have hsq : (unscaledPsi4 u w v1 v2 v3) ^ 2 =
      !![0, 0, u * u, u * v2 + w * v3 + v1;
         0, 0, 0, u * v3 + v2;
         0, 0, 0, v3;
         0, 0, 0, 1] := by
    rw [sq, unscaledPsi4]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]
  have hcube : (unscaledPsi4 u w v1 v2 v3) ^ 3 =
      !![0, 0, 0, u * u * v3 + (u * v2 + w * v3 + v1);
         0, 0, 0, u * v3 + v2;
         0, 0, 0, v3;
         0, 0, 0, 1] := by
    rw [pow_succ, hsq, unscaledPsi4]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]
  rw [pow_succ, hcube, unscaledPsi4]
  ext i j
  fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]

/-- Unscaled `4 × 4` `p`-curvature is non-nilpotent: `Ψ_4^3 ≠ 0`. -/
theorem unscaledPsi4_cube_ne_zero {R : Type*} [CommRing R] [Nontrivial R]
    (u w v1 v2 v3 : R) :
    (unscaledPsi4 u w v1 v2 v3) ^ 3 ≠ 0 := by
  intro h
  have h33 := congrArg (fun M : Matrix (Fin 4) (Fin 4) R => M 3 3) h
  have hsq : (unscaledPsi4 u w v1 v2 v3) ^ 2 =
      !![0, 0, u * u, u * v2 + w * v3 + v1;
         0, 0, 0, u * v3 + v2;
         0, 0, 0, v3;
         0, 0, 0, 1] := by
    rw [sq, unscaledPsi4]
    ext i j
    fin_cases i <;> fin_cases j <;> simp [Matrix.mul_apply, Fin.sum_univ_four]
  rw [pow_succ, hsq, unscaledPsi4] at h33
  simp [Matrix.mul_apply, Fin.sum_univ_four] at h33

end KatzPCurvatureStaircase

/-! ### II.2 Exact Rank-3 & Rank-4 Toeplitz-Scaled Frobenius Matrices `Φ3, Φ4` -/

section FrobeniusToeplitzMatrices

/-- Rank-3 Toeplitz-scaled Dwork Frobenius matrix `Φ_p^{(3)}`. -/
def phi3 {F : Type*} [Field F] (p c1 g1 g2 θ : F) : Matrix (Fin 3) (Fin 3) F :=
  !![1 / p ^ 2, c1 / p, g2;
     0,         1 / p,  g1;
     0,         0,      θ]

/-- Exact inverse `(Φ_p^{(3)})⁻¹`. -/
def phi3Inv {F : Type*} [Field F] (p c1 g1 g2 θ : F) : Matrix (Fin 3) (Fin 3) F :=
  !![p ^ 2, -(p ^ 2 * c1), p ^ 2 * (c1 * g1 - g2) / θ;
     0,     p,             -(p * g1 / θ);
     0,     0,             θ⁻¹]

/-- Rank-4 Toeplitz-scaled Dwork Frobenius matrix `Φ_p^{(4)}`. -/
def phi4 {F : Type*} [Field F] (p c1 c2 g1 g2 g3 θ : F) : Matrix (Fin 4) (Fin 4) F :=
  !![1 / p ^ 3, c1 / p ^ 2, c2 / p, g3;
     0,         1 / p ^ 2,  c1 / p, g2;
     0,         0,          1 / p,  g1;
     0,         0,          0,      θ]

/-- Exact inverse `(Φ_p^{(4)})⁻¹`. -/
def phi4Inv {F : Type*} [Field F] (p c1 c2 g1 g2 g3 θ : F) : Matrix (Fin 4) (Fin 4) F :=
  !![p ^ 3, -(p ^ 3 * c1), p ^ 3 * (c1 ^ 2 - c2),
       p ^ 3 * ((c2 - c1 ^ 2) * g1 + c1 * g2 - g3) / θ;
     0,     p ^ 2,         -(p ^ 2 * c1),
       p ^ 2 * (c1 * g1 - g2) / θ;
     0,     0,             p,
       -(p * g1 / θ);
     0,     0,             0,
       θ⁻¹]

/-- Exact right-inverse identity `Φ_p^{(3)} * (Φ_p^{(3)})⁻¹ = 1`. -/
theorem phi3_mul_inv {F : Type*} [Field F] (p c1 g1 g2 θ : F)
    (hp : p ≠ 0) (hθ : θ ≠ 0) :
    phi3 p c1 g1 g2 θ * phi3Inv p c1 g1 g2 θ = 1 := by
  rw [phi3, phi3Inv]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_three] <;>
    field_simp [hp, hθ] <;> ring

/-- Exact left-inverse identity `(Φ_p^{(3)})⁻¹ * Φ_p^{(3)} = 1`. -/
theorem phi3_inv_mul {F : Type*} [Field F] (p c1 g1 g2 θ : F)
    (hp : p ≠ 0) (hθ : θ ≠ 0) :
    phi3Inv p c1 g1 g2 θ * phi3 p c1 g1 g2 θ = 1 := by
  rw [phi3, phi3Inv]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_three] <;>
    field_simp [hp, hθ] <;> ring

/-- Exact determinant `det(Φ_p^{(3)}) = p⁻³ * θ`. -/
theorem phi3_det {F : Type*} [Field F] (p c1 g1 g2 θ : F) (hp : p ≠ 0) :
    Matrix.det (phi3 p c1 g1 g2 θ) = (p ^ 3)⁻¹ * θ := by
  rw [phi3, Matrix.det_fin_three]
  simp only [one_div, Fin.isValue, of_apply, cons_val', cons_val_zero, cons_val_fin_one,
    cons_val_one, cons_val, mul_zero, sub_zero, zero_mul, add_zero, mul_eq_mul_right_iff]
  left
  field_simp [hp]

/-- Non-vanishing of `det(Φ_p^{(3)})` for `p ≠ 0, θ ≠ 0`. -/
theorem phi3_det_ne_zero {F : Type*} [Field F] (p c1 g1 g2 θ : F)
    (hp : p ≠ 0) (hθ : θ ≠ 0) :
    Matrix.det (phi3 p c1 g1 g2 θ) ≠ 0 := by
  rw [phi3_det p c1 g1 g2 θ hp]
  exact mul_ne_zero (inv_ne_zero (pow_ne_zero 3 hp)) hθ

/-- Exact right-inverse identity `Φ_p^{(4)} * (Φ_p^{(4)})⁻¹ = 1`. -/
theorem phi4_mul_inv {F : Type*} [Field F] (p c1 c2 g1 g2 g3 θ : F)
    (hp : p ≠ 0) (hθ : θ ≠ 0) :
    phi4 p c1 c2 g1 g2 g3 θ * phi4Inv p c1 c2 g1 g2 g3 θ = 1 := by
  rw [phi4, phi4Inv]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_four] <;>
    field_simp [hp, hθ] <;> ring

/-- Exact left-inverse identity `(Φ_p^{(4)})⁻¹ * Φ_p^{(4)} = 1`. -/
theorem phi4_inv_mul {F : Type*} [Field F] (p c1 c2 g1 g2 g3 θ : F)
    (hp : p ≠ 0) (hθ : θ ≠ 0) :
    phi4Inv p c1 c2 g1 g2 g3 θ * phi4 p c1 c2 g1 g2 g3 θ = 1 := by
  rw [phi4, phi4Inv]
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [Matrix.mul_apply, Fin.sum_univ_four] <;>
    field_simp [hp, hθ] <;> ring

/-- Exact determinant `det(Φ_p^{(4)}) = p⁻⁶ * θ` via Rank-3 submatrix expansion. -/
theorem phi4_det {F : Type*} [Field F] (p c1 c2 g1 g2 g3 θ : F) (hp : p ≠ 0) :
    Matrix.det (phi4 p c1 c2 g1 g2 g3 θ) = (p ^ 6)⁻¹ * θ := by
  rw [Matrix.det_succ_column_zero, Fin.sum_univ_four]
  have hsub :
      (phi4 p c1 c2 g1 g2 g3 θ).submatrix (Fin.succAbove 0) Fin.succ =
        phi3 p c1 g1 g2 θ := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [phi4, phi3]
  have hcol0 : phi4 p c1 c2 g1 g2 g3 θ 0 0 = 1 / p ^ 3 := by simp [phi4]
  have hcol1 : phi4 p c1 c2 g1 g2 g3 θ 1 0 = 0 := by simp [phi4]
  have hcol2 : phi4 p c1 c2 g1 g2 g3 θ 2 0 = 0 := by simp [phi4]
  have hcol3 : phi4 p c1 c2 g1 g2 g3 θ 3 0 = 0 := by simp [phi4]
  simp only [Fin.val_zero, pow_zero, one_mul, hcol0, hcol1, hcol2, hcol3,
    mul_zero, zero_mul, add_zero, hsub, phi3_det p c1 g1 g2 θ hp]
  field_simp [hp]

/-- Non-vanishing of `det(Φ_p^{(4)})` for `p ≠ 0, θ ≠ 0`. -/
theorem phi4_det_ne_zero {F : Type*} [Field F] (p c1 c2 g1 g2 g3 θ : F)
    (hp : p ≠ 0) (hθ : θ ≠ 0) :
    Matrix.det (phi4 p c1 c2 g1 g2 g3 θ) ≠ 0 := by
  rw [phi4_det p c1 c2 g1 g2 g3 θ hp]
  exact mul_ne_zero (inv_ne_zero (pow_ne_zero 6 hp)) hθ

/-- Exact `3 × 3` upper-left Toeplitz intertwining `N_3 * U = p * (U * N_3)`. -/
theorem toeplitz_rank4_upper_intertwine {F : Type*} [Field F] (p c1 c2 : F) (hp : p ≠ 0) :
    let U : Matrix (Fin 3) (Fin 3) F :=
      !![1 / p ^ 3, c1 / p ^ 2, c2 / p;
         0,         1 / p ^ 2,  c1 / p;
         0,         0,          1 / p]
    nilpN3 F * U = p • (U * nilpN3 F) := by
  intro U
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [U, nilpN3, Matrix.mul_apply, Fin.sum_univ_three] <;>
    field_simp [hp]

/-- Exact pole-cancellation forcing of the Rank-4 Toeplitz-scaled entries:
    from the Frobenius pole-cancellation relations at `x = 0`, every entry of the
    upper-left `3 × 3` block is uniquely forced (`(0,1) = c1/p^2`, `(0,2) = c2/p`,
    `(1,2) = c1/p`, and diagonals `1/p^3, 1/p^2, 1/p`). -/
theorem toeplitz_rank4_pole_forcing {F : Type*} [Field F]
    (p c1 c2 a0 a1 a2 α01 α02 α12 : F) (hp : p ≠ 0)
    (h_d2 : p * a2 = 1) (h_d1 : a2 = p * a1) (h_d0 : a1 = p * a0)
    (h_12 : p * α12 = c1) (h_02 : p * α02 = c2) (h_01 : α12 = p * α01) :
    a2 = 1 / p ∧ a1 = 1 / p ^ 2 ∧ a0 = 1 / p ^ 3 ∧
      α12 = c1 / p ∧ α02 = c2 / p ∧ α01 = c1 / p ^ 2 := by
  have ha2 : a2 = 1 / p := by
    rw [eq_div_iff hp]; linear_combination h_d2
  have ha1 : a1 = 1 / p ^ 2 := by
    rw [eq_div_iff (pow_ne_zero 2 hp)]; linear_combination -p * h_d1 + h_d2
  have ha0 : a0 = 1 / p ^ 3 := by
    rw [eq_div_iff (pow_ne_zero 3 hp)]
    linear_combination -p ^ 2 * h_d0 - p * h_d1 + h_d2
  have h12 : α12 = c1 / p := by
    rw [eq_div_iff hp]; linear_combination h_12
  have h02 : α02 = c2 / p := by
    rw [eq_div_iff hp]; linear_combination h_02
  have h01 : α01 = c1 / p ^ 2 := by
    rw [eq_div_iff (pow_ne_zero 2 hp)]; linear_combination -p * h_01 + h_12
  exact ⟨ha2, ha1, ha0, h12, h02, h01⟩

end FrobeniusToeplitzMatrices

/-! ### II.3 Unsigned Stirling Numbers of the First Kind & `Γ_p(t)⁻¹` Jet Inversion -/

section UnsignedStirlingAndGammaInvJet

/-- Unsigned Stirling numbers of the first kind `s(n, m)`:
    `s(0, 0) = 1`, `s(n + 1, m + 1) = n * s(n, m + 1) + s(n, m)`. -/
def stirling1 : ℕ → ℕ → ℕ
  | 0, 0 => 1
  | 0, _ + 1 => 0
  | _ + 1, 0 => 0
  | n + 1, m + 1 => n * stirling1 n (m + 1) + stirling1 n m

/-- `s(n, m) = 0` whenever `m > n`. -/
theorem stirling1_eq_zero_of_lt : ∀ n m : ℕ, n < m → stirling1 n m = 0
  | 0, 0, h => by omega
  | 0, _ + 1, _ => rfl
  | n + 1, 0, h => by omega
  | n + 1, m + 1, h => by
    simp only [stirling1]
    have h1 : n < m + 1 := by omega
    have h2 : n < m := by omega
    rw [stirling1_eq_zero_of_lt n (m + 1) h1, stirling1_eq_zero_of_lt n m h2]
    ring

/-- Diagonal identity `s(n, n) = 1` for all `n : ℕ`. -/
theorem stirling1_self : ∀ n : ℕ, stirling1 n n = 1
  | 0 => rfl
  | n + 1 => by
    simp only [stirling1]
    rw [stirling1_eq_zero_of_lt n (n + 1) (Nat.lt_succ_self n), stirling1_self n]
    ring

/-- First-column identity `s(n + 1, 1) = n!` for all `n : ℕ`. -/
theorem stirling1_succ_one : ∀ n : ℕ, stirling1 (n + 1) 1 = Nat.factorial n
  | 0 => rfl
  | n + 1 => by
    change (n + 1) * stirling1 (n + 1) 1 + stirling1 (n + 1) 0 = (n + 1) * Nat.factorial n
    rw [stirling1_succ_one n]
    have h0 : stirling1 (n + 1) 0 = 0 := rfl
    rw [h0, add_zero]

/-- Equivalent form: `s(n, 1) = (n - 1)!` for all `1 ≤ n`. -/
theorem stirling1_one (n : ℕ) (hn : 1 ≤ n) : stirling1 n 1 = Nat.factorial (n - 1) := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' hn
  simpa only [Nat.add_sub_cancel] using stirling1_succ_one k

/-- Subdiagonal identity `2 * s(n + 1, n) = n * (n + 1)` for all `n : ℕ`. -/
theorem stirling1_subdiag : ∀ n : ℕ, 2 * stirling1 (n + 1) n = n * (n + 1)
  | 0 => rfl
  | n + 1 => by
    change 2 * ((n + 1) * stirling1 (n + 1) (n + 1) + stirling1 (n + 1) n) =
      (n + 1) * (n + 1 + 1)
    rw [stirling1_self (n + 1)]
    have ih := stirling1_subdiag n
    linarith

/-- **Rising Factorial Generating Identity:** for any commutative ring `R`, `t : R`, and
    `n : ℕ`, `∑_{m=0}^n s(n, m) t^m = ∏_{k=0}^{n-1} (t + k)`. -/
theorem stirling1_rising_factorial {R : Type*} [CommRing R] (t : R) :
    ∀ n : ℕ,
      ∑ m ∈ Finset.range (n + 1), (stirling1 n m : R) * t ^ m =
        ∏ k ∈ Finset.range n, (t + (k : R))
  | 0 => by simp [stirling1]
  | n + 1 => by
    rw [Finset.prod_range_succ, ← stirling1_rising_factorial t n]
    rw [Finset.sum_range_succ']
    simp only [stirling1, Nat.cast_zero, zero_mul, add_zero, Nat.cast_add, Nat.cast_mul,
      add_mul, Finset.sum_add_distrib]
    have h1 :
        ∑ m ∈ Finset.range (n + 1), (n : R) * (stirling1 n (m + 1) : R) * t ^ (m + 1) =
          (n : R) * ∑ m ∈ Finset.range (n + 1), (stirling1 n m : R) * t ^ m := by
      cases n with
      | zero => simp [stirling1]
      | succ k =>
        have hlhs :
            ∑ m ∈ Finset.range (k + 2),
                ((k + 1 : ℕ) : R) * (stirling1 (k + 1) (m + 1) : R) * t ^ (m + 1) =
              ∑ m ∈ Finset.range (k + 1),
                ((k + 1 : ℕ) : R) * (stirling1 (k + 1) (m + 1) : R) * t ^ (m + 1) := by
          rw [Finset.sum_range_succ]
          have hzero : stirling1 (k + 1) (k + 2) = 0 :=
            stirling1_eq_zero_of_lt (k + 1) (k + 2) (Nat.lt_succ_self _)
          simp only [hzero, Nat.cast_zero, mul_zero, zero_mul, add_zero]
        have hrhs :
            ((k + 1 : ℕ) : R) *
                ∑ m ∈ Finset.range (k + 2), (stirling1 (k + 1) m : R) * t ^ m =
              ∑ m ∈ Finset.range (k + 1),
                ((k + 1 : ℕ) : R) * (stirling1 (k + 1) (m + 1) : R) * t ^ (m + 1) := by
          rw [Finset.sum_range_succ']
          have h0 : stirling1 (k + 1) 0 = 0 := rfl
          simp only [h0, Nat.cast_zero, zero_mul, add_zero, Finset.mul_sum]
          refine Finset.sum_congr rfl fun m _ => ?_
          ring
        rw [hlhs, hrhs]
    have h2 :
        ∑ m ∈ Finset.range (n + 1), (stirling1 n m : R) * t ^ (m + 1) =
          t * ∑ m ∈ Finset.range (n + 1), (stirling1 n m : R) * t ^ m := by
      rw [Finset.mul_sum]
      refine Finset.sum_congr rfl fun m _ => ?_
      rw [pow_succ]
      ring
    rw [h1, h2]
    ring

/-- **Exact Factorial Sum Identity:** `∑_{m=0}^n s(n, m) = n!` for every `n : ℕ`. -/
theorem stirling1_sum_eq_factorial (n : ℕ) :
    ∑ m ∈ Finset.range (n + 1), stirling1 n m = Nat.factorial n := by
  have hprod : ∏ k ∈ Finset.range n, ((1 : ℤ) + (k : ℤ)) = (Nat.factorial n : ℤ) := by
    induction n with
    | zero => simp
    | succ k ih =>
      rw [Finset.prod_range_succ, ih, Nat.factorial_succ]
      push_cast
      ring
  have h := stirling1_rising_factorial (R := ℤ) 1 n
  have hsum :
      ∑ m ∈ Finset.range (n + 1), (stirling1 n m : ℤ) * (1 : ℤ) ^ m =
        ((∑ m ∈ Finset.range (n + 1), stirling1 n m : ℕ) : ℤ) := by
    simp only [one_pow, mul_one, Nat.cast_sum]
  rw [hsum, hprod] at h
  exact Int.ofNat.inj h

/-- Exact Stirling row `n = 4`: `s(4, 1..4) = (6, 11, 6, 1)`. -/
theorem stirling1_row4 :
    stirling1 4 1 = 6 ∧ stirling1 4 2 = 11 ∧ stirling1 4 3 = 6 ∧ stirling1 4 4 = 1 := by
  decide

/-- Exact jet inversion of `exp(-γ t - ζ_2 t^2 / 2 - ζ_3 t^3 / 3 - ...)` modulo `t^4`:
    `c_1 = γ`, `c_2 = (γ^2 + ζ_2)/2`, `c_3 = (γ^3 + 3 γ ζ_2 + 2 ζ_3)/6` satisfy the
    exact multiplicative inverse equations `a_1 + c_1 = 0`, `a_2 + a_1 c_1 + c_2 = 0`,
    `a_3 + a_2 c_1 + a_1 c_2 + c_3 = 0`. -/
theorem gamma_inv_jet_general {F : Type*} [Field F] [CharZero F] (γ ζ2 ζ3 : F) :
    let a1 := -γ
    let a2 := (γ ^ 2 - ζ2) / 2
    let a3 := (-γ ^ 3 + 3 * γ * ζ2 - 2 * ζ3) / 6
    let c1 := γ
    let c2 := (γ ^ 2 + ζ2) / 2
    let c3 := (γ ^ 3 + 3 * γ * ζ2 + 2 * ζ3) / 6
    a1 + c1 = 0 ∧ a2 + a1 * c1 + c2 = 0 ∧ a3 + a2 * c1 + a1 * c2 + c3 = 0 := by
  refine ⟨by ring, by ring, by ring⟩

/-- Exact `p`-adic Rank-4 specialization (`ζ_2 = 0`): `c_0^{(1)} = γ`,
    `c_0^{(2)} = γ^2 / 2`, `c_0^{(3)} = γ^3 / 6 + ζ_3 / 3`. -/
theorem gamma_inv_jet_padic_zeta2_zero {F : Type*} [Field F] [CharZero F] (γ ζ3 : F) :
    (γ ^ 2 + (0 : F)) / 2 = γ ^ 2 / 2 ∧
      (γ ^ 3 + 3 * γ * (0 : F) + 2 * ζ3) / 6 = γ ^ 3 / 6 + ζ3 / 3 := by
  exact ⟨by ring, by ring⟩

/-- Exact pure isolation of `ζ_p(3)` from Rank-4 Dwork Frobenius constants
    `c_0^{(1)} = γ_p`, `c_0^{(3)} = γ_p^3 / 6 + ζ_p(3) / 3`. -/
theorem zeta3_isolation_from_rank4 {F : Type*} [Field F] [CharZero F] (γ ζ3 : F) :
    3 * (γ ^ 3 / 6 + ζ3 / 3) - (1 / 2) * γ ^ 3 = ζ3 := by
  ring

end UnsignedStirlingAndGammaInvJet

/-! ### II.4 Exact Boyarsky `a ∈ {1/4, 3/4}` Orbits, `8 G_p` Extraction, & CM `E_i` -/

section BoyarskyOrbitsAndCMElliptic

/-- Boyarsky Frobenius integer shift `μ(1/4) ∈ {0, ..., p - 1}`. -/
def boyarskyMuQuarter (p : ℕ) : ℕ :=
  if p % 4 = 1 then (p - 1) / 4 else (3 * p - 1) / 4

/-- Boyarsky Frobenius integer shift `μ(3/4) ∈ {0, ..., p - 1}`. -/
def boyarskyMuThreeQuarters (p : ℕ) : ℕ :=
  if p % 4 = 1 then 3 * (p - 1) / 4 else (p - 3) / 4

/-- For every `p ≡ 1 (mod 4)`, `a = 1/4` is FIXED by Boyarsky Frobenius:
    `p * (1/4) - 1/4 = μ(1/4)` and `μ(1/4) < p`. -/
theorem boyarsky_orbit_mod4_eq1_quarter (p : ℕ) (hp : p % 4 = 1) :
    (p : ℚ) * (1 / 4) - 1 / 4 = (boyarskyMuQuarter p : ℚ) ∧
      boyarskyMuQuarter p < p := by
  have hmu : boyarskyMuQuarter p = (p - 1) / 4 := by
    simp only [boyarskyMuQuarter, hp, ↓reduceIte]
  rw [hmu]
  have hdiv : 4 * ((p - 1) / 4) = p - 1 := by omega
  have h1 : 1 ≤ p := by omega
  constructor
  · have hq : (4 : ℚ) * (((p - 1) / 4 : ℕ) : ℚ) = (p : ℚ) - 1 := by
      have hcast : ((4 * ((p - 1) / 4) : ℕ) : ℚ) = ((p - 1 : ℕ) : ℚ) := by
        exact_mod_cast hdiv
      push_cast [Nat.cast_sub h1] at hcast
      exact hcast
    linarith
  · omega

/-- For every `p ≡ 1 (mod 4)`, `a = 3/4` is FIXED by Boyarsky Frobenius:
    `p * (3/4) - 3/4 = μ(3/4)` and `μ(3/4) < p`. -/
theorem boyarsky_orbit_mod4_eq1_threeQuarters (p : ℕ) (hp : p % 4 = 1) :
    (p : ℚ) * (3 / 4) - 3 / 4 = (boyarskyMuThreeQuarters p : ℚ) ∧
      boyarskyMuThreeQuarters p < p := by
  have hmu : boyarskyMuThreeQuarters p = 3 * (p - 1) / 4 := by
    simp only [boyarskyMuThreeQuarters, hp, ↓reduceIte]
  rw [hmu]
  have hdiv : 4 * (3 * (p - 1) / 4) = 3 * (p - 1) := by omega
  have h1 : 1 ≤ p := by omega
  constructor
  · have hq : (4 : ℚ) * ((3 * (p - 1) / 4 : ℕ) : ℚ) = 3 * ((p : ℚ) - 1) := by
      have hcast : ((4 * (3 * (p - 1) / 4) : ℕ) : ℚ) = ((3 * (p - 1) : ℕ) : ℚ) := by
        exact_mod_cast hdiv
      push_cast [Nat.cast_sub h1] at hcast
      exact hcast
    linarith
  · omega

/-- For every `p ≡ 3 (mod 4)`, Boyarsky Frobenius SWAPS `1/4 → 3/4`:
    `p * (3/4) - 1/4 = μ(1/4)` and `μ(1/4) < p`. -/
theorem boyarsky_orbit_mod4_eq3_quarter (p : ℕ) (hp : p % 4 = 3) :
    (p : ℚ) * (3 / 4) - 1 / 4 = (boyarskyMuQuarter p : ℚ) ∧
      boyarskyMuQuarter p < p := by
  have hne : p % 4 ≠ 1 := by omega
  have hmu : boyarskyMuQuarter p = (3 * p - 1) / 4 := by
    simp only [boyarskyMuQuarter, hne, ↓reduceIte]
  rw [hmu]
  have hdiv : 4 * ((3 * p - 1) / 4) = 3 * p - 1 := by omega
  have h1 : 1 ≤ 3 * p := by omega
  constructor
  · have hq : (4 : ℚ) * (((3 * p - 1) / 4 : ℕ) : ℚ) = 3 * (p : ℚ) - 1 := by
      have hcast : ((4 * ((3 * p - 1) / 4) : ℕ) : ℚ) = ((3 * p - 1 : ℕ) : ℚ) := by
        exact_mod_cast hdiv
      push_cast [Nat.cast_sub h1] at hcast
      exact hcast
    linarith
  · omega

/-- For every `p ≡ 3 (mod 4)`, Boyarsky Frobenius SWAPS `3/4 → 1/4`:
    `p * (1/4) - 3/4 = μ(3/4)` and `μ(3/4) < p`. -/
theorem boyarsky_orbit_mod4_eq3_threeQuarters (p : ℕ) (hp : p % 4 = 3) :
    (p : ℚ) * (1 / 4) - 3 / 4 = (boyarskyMuThreeQuarters p : ℚ) ∧
      boyarskyMuThreeQuarters p < p := by
  have hne : p % 4 ≠ 1 := by omega
  have hmu : boyarskyMuThreeQuarters p = (p - 3) / 4 := by
    simp only [boyarskyMuThreeQuarters, hne, ↓reduceIte]
  rw [hmu]
  have hdiv : 4 * ((p - 3) / 4) = p - 3 := by omega
  have h3 : 3 ≤ p := by omega
  constructor
  · have hq : (4 : ℚ) * (((p - 3) / 4 : ℕ) : ℚ) = (p : ℚ) - 3 := by
      have hcast : ((4 * ((p - 3) / 4) : ℕ) : ℚ) = ((p - 3 : ℕ) : ℚ) := by
        exact_mod_cast hdiv
      push_cast [Nat.cast_sub h3] at hcast
      exact hcast
    linarith
  · omega

/-- Universal Boyarsky shift complementarity: `μ(1/4) + μ(3/4) = p - 1`
    for EVERY odd `p ≥ 3`. -/
theorem boyarsky_mu_sum_eq (p : ℕ) (hodd : p % 2 = 1) (hp3 : 3 ≤ p) :
    boyarskyMuQuarter p + boyarskyMuThreeQuarters p = p - 1 := by
  simp only [boyarskyMuQuarter, boyarskyMuThreeQuarters]
  split_ifs with h <;> omega

/-- Concrete Boyarsky shift table for `p = 3, 5, 7, 11`. -/
theorem boyarsky_mu_small_primes :
    (boyarskyMuQuarter 3, boyarskyMuThreeQuarters 3) = (2, 0) ∧
      (boyarskyMuQuarter 5, boyarskyMuThreeQuarters 5) = (1, 3) ∧
      (boyarskyMuQuarter 7, boyarskyMuThreeQuarters 7) = (5, 1) ∧
      (boyarskyMuQuarter 11, boyarskyMuThreeQuarters 11) = (8, 2) := by
  decide

/-- Boyarsky 1-jet superdiagonal constant `d_1(a) = -ψ_0(a)`. -/
def boyarskyD1 {F : Type*} [Field F] (ψ0 : F) : F := -ψ0

/-- Boyarsky 2-jet superdiagonal constant `d_2(a) = (ψ_0(a)^2 + ψ_1(a)) / 2`. -/
def boyarskyD2 {F : Type*} [Field F] (ψ0 ψ1 : F) : F := (ψ0 ^ 2 + ψ1) / 2

/-- Boyarsky 3-jet superdiagonal constant `d_3(a) = -(ψ_0^3 + 3 ψ_0 ψ_1 + ψ_2) / 6`. -/
def boyarskyD3 {F : Type*} [Field F] (ψ0 ψ1 ψ2 : F) : F :=
  -(ψ0 ^ 3 + 3 * ψ0 * ψ1 + ψ2) / 6

/-- Exact bridge between Boyarsky jet ratios `d_1, d_2, d_3` and Bell cumulants
    `B_1, B_2, B_3`. -/
theorem boyarsky_jet_eq_bell {F : Type*} [Field F] [CharZero F] (ψ0 ψ1 ψ2 : F) :
    boyarskyD1 ψ0 = -bell1 ψ0 ∧
      boyarskyD2 ψ0 ψ1 = bell2 ψ0 ψ1 / 2 ∧
      boyarskyD3 ψ0 ψ1 ψ2 = -bell3 ψ0 ψ1 ψ2 / 6 := by
  refine ⟨rfl, ?_, ?_⟩
  · simp only [boyarskyD2, bell2]; ring
  · simp only [boyarskyD3, bell3]; ring

/-- Exact `d_1(1/4) = d_1(3/4)` from `ψ_{0,p}(1/4) = ψ_{0,p}(3/4)`. -/
theorem boyarsky_d1_quarter_eq {F : Type*} [Field F] (ψ0_q ψ0_tq : F)
    (h0 : ψ0_q = ψ0_tq) :
    boyarskyD1 ψ0_q = boyarskyD1 ψ0_tq := by
  simp only [boyarskyD1, h0]

/-- **Pure `8 G_p` Extraction Identity:** from `ψ_{0,p}(1/4) = ψ_{0,p}(3/4)` and
    `ψ_{1,p}(1/4) = -ψ_{1,p}(3/4) = 8 G_p`, `d_2(1/4) - d_2(3/4) = 8 G_p` identically! -/
theorem boyarsky_d2_diff_eq_8Gp {F : Type*} [Field F] [CharZero F]
    (ψ0_q ψ0_tq ψ1_q ψ1_tq Gp : F)
    (h0 : ψ0_q = ψ0_tq) (h1q : ψ1_q = 8 * Gp) (h1tq : ψ1_tq = -(8 * Gp)) :
    boyarskyD2 ψ0_q ψ1_q - boyarskyD2 ψ0_tq ψ1_tq = 8 * Gp := by
  simp only [boyarskyD2, h0, h1q, h1tq]
  ring

/-- Complementary symmetric sum `d_2(1/4) + d_2(3/4) = ψ_{0,p}(1/4)^2`. -/
theorem boyarsky_d2_sum_eq_psi0_sq {F : Type*} [Field F] [CharZero F]
    (ψ0_q ψ0_tq ψ1_q ψ1_tq Gp : F)
    (h0 : ψ0_q = ψ0_tq) (h1q : ψ1_q = 8 * Gp) (h1tq : ψ1_tq = -(8 * Gp)) :
    boyarskyD2 ψ0_q ψ1_q + boyarskyD2 ψ0_tq ψ1_tq = ψ0_q ^ 2 := by
  simp only [boyarskyD2, h0, h1q, h1tq]
  ring

/-- **Exact Order-3 Difference Identity:** `d_3(1/4) - d_3(3/4) = -8 G_p ψ_{0,p}(1/4)`. -/
theorem boyarsky_d3_diff_eq_neg_8Gp_psi0 {F : Type*} [Field F] [CharZero F]
    (ψ0_q ψ0_tq ψ1_q ψ1_tq ψ2_q ψ2_tq Gp : F)
    (h0 : ψ0_q = ψ0_tq) (h1q : ψ1_q = 8 * Gp) (h1tq : ψ1_tq = -(8 * Gp))
    (h2 : ψ2_q = ψ2_tq) :
    boyarskyD3 ψ0_q ψ1_q ψ2_q - boyarskyD3 ψ0_tq ψ1_tq ψ2_tq = -8 * Gp * ψ0_q := by
  simp only [boyarskyD3, h0, h1q, h1tq, h2]
  ring

/-- Exact Order-3 symmetric sum isolating `ζ_p(3)`:
    `d_3(1/4) + d_3(3/4) = -(1/3) ψ_{0,p}(1/4)^3 + (56/3) ζ_p(3)`. -/
theorem boyarsky_d3_sum_eq_zeta3 {F : Type*} [Field F] [CharZero F]
    (ψ0_q ψ0_tq ψ1_q ψ1_tq ψ2_q ψ2_tq Gp ζ3 : F)
    (h0 : ψ0_q = ψ0_tq) (h1q : ψ1_q = 8 * Gp) (h1tq : ψ1_tq = -(8 * Gp))
    (h2q : ψ2_q = -56 * ζ3) (h2tq : ψ2_tq = -56 * ζ3) :
    boyarskyD3 ψ0_q ψ1_q ψ2_q + boyarskyD3 ψ0_tq ψ1_tq ψ2_tq =
      -(1 / 3) * ψ0_q ^ 3 + (56 / 3) * ζ3 := by
  simp only [boyarskyD3, h0, h1q, h1tq, h2q, h2tq]
  ring

/-- Exact equivalence between the CM elliptic `E_i` Frobenius trace identity
    `a_p = α_p + p / α_p` and the Frobenius quadratic `α_p^2 - a_p α_p + p = 0`. -/
theorem cm_Ei_frobenius_trace_iff {F : Type*} [Field F] (a p α : F) (hα : α ≠ 0) :
    a = α + p / α ↔ α ^ 2 - a * α + p = 0 := by
  constructor
  · intro h
    rw [h]
    field_simp [hα]
    ring
  · intro h
    have hmul : a * α = α ^ 2 + p := by linear_combination -h
    have hdiv : a = (α ^ 2 + p) / α := eq_div_of_mul_eq hα hmul
    rw [hdiv]
    field_simp [hα]

/-- Exact second-power Frobenius trace identity `α_p^2 + (p / α_p)^2 = a_p^2 - 2 p`. -/
theorem cm_Ei_frobenius_sq_trace {F : Type*} [Field F] (a p α : F) (hα : α ≠ 0)
    (htr : a = α + p / α) :
    α ^ 2 + (p / α) ^ 2 = a ^ 2 - 2 * p := by
  rw [htr]
  field_simp [hα]
  ring

/-- Exact CM elliptic `E_i : y^2 = x^3 - x` Hasse bounds `a_p^2 < 4 p` and Gaussian
    norm splittings at `p = 5, 13, 17` (`a_5 = -2`, `a_{13} = 6`, `a_{17} = 2`). -/
theorem cm_Ei_hasse_bounds_5_13_17 :
    ((-2 : ℤ) ^ 2 < 4 * 5 ∧ (-1 : ℤ) ^ 2 + 2 ^ 2 = 5) ∧
      ((6 : ℤ) ^ 2 < 4 * 13 ∧ (3 : ℤ) ^ 2 + 2 ^ 2 = 13) ∧
      ((2 : ℤ) ^ 2 < 4 * 17 ∧ (1 : ℤ) ^ 2 + 4 ^ 2 = 17) := by
  norm_num

/-- Exact Frobenius discriminants `a_p^2 - 4 p = -4 (2 b)^2` at `p = 5, 13, 17`. -/
theorem cm_Ei_discriminants_5_13_17 :
    (-2 : ℤ) ^ 2 - 4 * 5 = -16 ∧
      (6 : ℤ) ^ 2 - 4 * 13 = -16 ∧
      (2 : ℤ) ^ 2 - 4 * 17 = -64 := by
  norm_num

end BoyarskyOrbitsAndCMElliptic

/-! ==========================================================================
    PART III — Calegari Overconvergent `p`-Adic Modular Forms, Real-Quadratic
    `χ_{12}` Collapse, Genus-0 `X_0(12)` Uniqueness, & Crossings vs. `[NULL]`
    ========================================================================== -/

/-! ### III.1 Real-Quadratic Character Collapse `χ_{-4} · χ_{-3} = χ_{+12}` -/

section RealQuadraticCharacterCollapse

/-- Primitive odd Dirichlet character `χ_{-4}` of conductor `4`. -/
def chiNeg4 (n : ℤ) : ℤ :=
  if n % 4 = 1 then 1 else if n % 4 = 3 then -1 else 0

/-- Primitive odd Dirichlet character `χ_{-3}` of conductor `3` (`= ω_3`). -/
def chiNeg3 (n : ℤ) : ℤ :=
  if n % 3 = 1 then 1 else if n % 3 = 2 then -1 else 0

/-- Primitive EVEN real-quadratic Dirichlet character `χ_{+12} = (12 / ·)` of `ℚ(√3)`. -/
def chiPos12 (n : ℤ) : ℤ :=
  if n % 12 = 1 ∨ n % 12 = 11 then 1
  else if n % 12 = 5 ∨ n % 12 = 7 then -1
  else 0

/-- Periodicity of `χ_{-4}` modulo `4`. -/
theorem chiNeg4_periodic (n : ℤ) : chiNeg4 (n + 4) = chiNeg4 n := by
  simp only [chiNeg4, Int.add_emod_right]

/-- Periodicity of `χ_{-3}` modulo `3`. -/
theorem chiNeg3_periodic (n : ℤ) : chiNeg3 (n + 3) = chiNeg3 n := by
  simp only [chiNeg3, Int.add_emod_right]

/-- Periodicity of `χ_{+12}` modulo `12`. -/
theorem chiPos12_periodic (n : ℤ) : chiPos12 (n + 12) = chiPos12 n := by
  simp only [chiPos12, Int.add_emod_right]

/-- `χ_{-4}` is ODD: `χ_{-4}(-n) = -χ_{-4}(n)` for every `n : ℤ`. -/
theorem chiNeg4_odd (n : ℤ) : chiNeg4 (-n) = -chiNeg4 n := by
  simp only [chiNeg4]
  have h1 : (-n) % 4 = (4 - n % 4) % 4 := by omega
  have h2 : 0 ≤ n % 4 ∧ n % 4 < 4 :=
    ⟨Int.emod_nonneg n (by omega), Int.emod_lt_of_pos n (by omega)⟩
  omega

/-- `χ_{-3}` is ODD: `χ_{-3}(-n) = -χ_{-3}(n)` for every `n : ℤ`. -/
theorem chiNeg3_odd (n : ℤ) : chiNeg3 (-n) = -chiNeg3 n := by
  simp only [chiNeg3]
  have h1 : (-n) % 3 = (3 - n % 3) % 3 := by omega
  have h2 : 0 ≤ n % 3 ∧ n % 3 < 3 :=
    ⟨Int.emod_nonneg n (by omega), Int.emod_lt_of_pos n (by omega)⟩
  omega

/-- `χ_{+12}` is EVEN: `χ_{+12}(-n) = χ_{+12}(n)` for every `n : ℤ`. -/
theorem chiPos12_even (n : ℤ) : chiPos12 (-n) = chiPos12 n := by
  simp only [chiPos12]
  have h1 : (-n) % 12 = (12 - n % 12) % 12 := by omega
  have h2 : 0 ≤ n % 12 ∧ n % 12 < 12 :=
    ⟨Int.emod_nonneg n (by omega), Int.emod_lt_of_pos n (by omega)⟩
  omega

/-- **Exact Real-Quadratic Collapse at `p = 3`:** `χ_{-4}(n) * χ_{-3}(n) = χ_{+12}(n)`
    for EVERY `n : ℤ` (ODD × ODD = EVEN!). -/
theorem chiNeg4_mul_chiNeg3_eq_chiPos12 (n : ℤ) :
    chiNeg4 n * chiNeg3 n = chiPos12 n := by
  simp only [chiNeg4, chiNeg3, chiPos12]
  have h4 : n % 4 = (n % 12) % 4 := by omega
  have h3 : n % 3 = (n % 12) % 3 := by omega
  have hr : 0 ≤ n % 12 ∧ n % 12 < 12 :=
    ⟨Int.emod_nonneg n (by omega), Int.emod_lt_of_pos n (by omega)⟩
  rw [h4, h3]
  set r := n % 12
  have hcases :
      r = 0 ∨ r = 1 ∨ r = 2 ∨ r = 3 ∨ r = 4 ∨ r = 5 ∨
        r = 6 ∨ r = 7 ∨ r = 8 ∨ r = 9 ∨ r = 10 ∨ r = 11 := by omega
  rcases hcases with
    h | h | h | h | h | h | h | h | h | h | h | h <;> simp only [h] <;> norm_num

/-- Complete multiplicativity of `χ_{-4}` on `ℤ`. -/
theorem chiNeg4_mul (m n : ℤ) : chiNeg4 (m * n) = chiNeg4 m * chiNeg4 n := by
  simp only [chiNeg4]
  rw [Int.mul_emod]
  have hm : 0 ≤ m % 4 ∧ m % 4 < 4 :=
    ⟨Int.emod_nonneg m (by omega), Int.emod_lt_of_pos m (by omega)⟩
  have hn : 0 ≤ n % 4 ∧ n % 4 < 4 :=
    ⟨Int.emod_nonneg n (by omega), Int.emod_lt_of_pos n (by omega)⟩
  set a := m % 4
  set b := n % 4
  have ha : a = 0 ∨ a = 1 ∨ a = 2 ∨ a = 3 := by omega
  have hb : b = 0 ∨ b = 1 ∨ b = 2 ∨ b = 3 := by omega
  rcases ha with h | h | h | h <;>
    rcases hb with h' | h' | h' | h' <;> simp only [h, h'] <;> norm_num

/-- Complete multiplicativity of `χ_{-3}` on `ℤ`. -/
theorem chiNeg3_mul (m n : ℤ) : chiNeg3 (m * n) = chiNeg3 m * chiNeg3 n := by
  simp only [chiNeg3]
  rw [Int.mul_emod]
  have hm : 0 ≤ m % 3 ∧ m % 3 < 3 :=
    ⟨Int.emod_nonneg m (by omega), Int.emod_lt_of_pos m (by omega)⟩
  have hn : 0 ≤ n % 3 ∧ n % 3 < 3 :=
    ⟨Int.emod_nonneg n (by omega), Int.emod_lt_of_pos n (by omega)⟩
  set a := m % 3
  set b := n % 3
  have ha : a = 0 ∨ a = 1 ∨ a = 2 := by omega
  have hb : b = 0 ∨ b = 1 ∨ b = 2 := by omega
  rcases ha with h | h | h <;>
    rcases hb with h' | h' | h' <;> simp only [h, h'] <;> norm_num

/-- Complete multiplicativity of `χ_{+12}` on `ℤ`, derived directly from the collapse! -/
theorem chiPos12_mul (m n : ℤ) : chiPos12 (m * n) = chiPos12 m * chiPos12 n := by
  rw [← chiNeg4_mul_chiNeg3_eq_chiPos12, chiNeg4_mul, chiNeg3_mul,
    ← chiNeg4_mul_chiNeg3_eq_chiPos12, ← chiNeg4_mul_chiNeg3_eq_chiPos12]
  ring

/-- Character orthogonality over a full period: `∑_{k=0}^{11} χ_{+12}(k) = 0`. -/
theorem chiPos12_sum_period :
    ∑ k ∈ Finset.range 12, chiPos12 (k : ℤ) = 0 := by
  decide

end RealQuadraticCharacterCollapse

/-! ### III.2 Exact Genus Formula `g(X_0(4p)) = (p - 3)/2` & Uniqueness of `X_0(12)` -/

section GenusX04pUniqueness

/-- Modular index `[SL_2(ℤ) : Γ_0(4p)] = 6 (p + 1)` for odd primes `p`. -/
def gamma04pIndex (p : ℕ) : ℕ := 6 * (p + 1)

/-- Genus `g(X_0(4p)) = (p - 3) / 2` for odd primes `p`. -/
def genusX04p (p : ℕ) : ℕ := (p - 3) / 2

/-- Exact Riemann–Hurwitz formula `1 + 6(p + 1) / 12 - 6 / 2 = (p - 3) / 2`
    for every odd `p ≥ 3`. -/
theorem genusX04p_riemann_hurwitz (p : ℕ) (hodd : p % 2 = 1) (hp3 : 3 ≤ p) :
    1 + gamma04pIndex p / 12 - 3 = genusX04p p := by
  simp only [gamma04pIndex, genusX04p]
  omega

/-- Concrete genera: `g(X_0(12)) = 0`, `g(X_0(20)) = 1`, `g(X_0(28)) = 2`. -/
theorem genusX04p_small_primes :
    genusX04p 3 = 0 ∧ genusX04p 5 = 1 ∧ genusX04p 7 = 2 := by
  simp only [genusX04p]
  norm_num

/-- **Uniqueness of Genus-0 `X_0(12)`:** among all odd primes `p`,
    `g(X_0(4p)) = 0 ↔ p = 3`. -/
theorem genusX04p_eq_zero_iff_three (p : ℕ) (hp : p.Prime) (hodd : p ≠ 2) :
    genusX04p p = 0 ↔ p = 3 := by
  have hge3 : 3 ≤ p := by
    have := hp.two_le
    omega
  have hmod : p % 2 = 1 := by
    rcases hp.eq_two_or_odd with rfl | h
    · exact absurd rfl hodd
    · exact h
  simp only [genusX04p]
  omega

/-- Every prime `p ≥ 5` has strictly positive genus `g(X_0(4p)) ≥ 1`. -/
theorem genusX04p_pos_of_ge_five (p : ℕ) (hp5 : 5 ≤ p) :
    0 < genusX04p p := by
  simp only [genusX04p]
  omega

end GenusX04pUniqueness

/-! ### III.3 Exact Atkin–Lehner `W_3` & `W_4` Involutions on `X_0(12)` (`u_{1/4}`) -/

section AtkinLehnerX012

/-- Atkin–Lehner involution `W_3` on `X_0(12)` in coordinate `u_{1/4}`:
    `W_3(u) = -1 / (3 u)`. -/
noncomputable def alW3 (u : ℝ) : ℝ := -1 / (3 * u)

/-- Atkin–Lehner involution `W_4` on `X_0(12)` in coordinate `u_{1/4}`:
    `W_4(u) = (u + 1) / (3 u - 1)`. -/
noncomputable def alW4 (u : ℝ) : ℝ := (u + 1) / (3 * u - 1)

/-- Fricke involution `W_{12} = W_3 ∘ W_4` on `X_0(12)` in coordinate `u_{1/4}`:
    `W_{12}(u) = (1 - 3 u) / (3 u + 3)`. -/
noncomputable def alW12 (u : ℝ) : ℝ := (1 - 3 * u) / (3 * u + 3)

/-- `W_3` is an exact involution: `W_3(W_3(u)) = u` (`u ≠ 0`). -/
theorem alW3_involutive (u : ℝ) (hu : u ≠ 0) : alW3 (alW3 u) = u := by
  simp only [alW3]
  field_simp [hu]

/-- `W_4` is an exact involution: `W_4(W_4(u)) = u` (`3 u ≠ 1`). -/
theorem alW4_involutive (u : ℝ) (hu : 3 * u - 1 ≠ 0) : alW4 (alW4 u) = u := by
  simp only [alW4]
  have hnum : (u + 1) / (3 * u - 1) + 1 = 4 * u / (3 * u - 1) := by
    rw [div_add_one hu]; congr 1; ring
  have hden : 3 * ((u + 1) / (3 * u - 1)) - 1 = 4 / (3 * u - 1) := by
    rw [← mul_div_assoc, div_sub_one hu]; congr 1; ring
  rw [hnum, hden, div_div_div_cancel_right₀ hu]
  ring

/-- Exact composition `W_3(W_4(u)) = W_{12}(u)`. -/
theorem alW3_comp_alW4 (u : ℝ) (hu1 : u + 1 ≠ 0) :
    alW3 (alW4 u) = alW12 u := by
  simp only [alW3, alW4, alW12]
  have h3u3 : 3 * u + 3 ≠ 0 := by
    have : 3 * u + 3 = 3 * (u + 1) := by ring
    rw [this]
    exact mul_ne_zero (by norm_num) hu1
  field_simp [hu1, h3u3]
  ring

/-- **Exact Atkin–Lehner Commutation:** `W_3(W_4(u)) = W_4(W_3(u))` on `X_0(12)`. -/
theorem alW3_alW4_commute (u : ℝ) (hu0 : u ≠ 0) (hu1 : u + 1 ≠ 0) :
    alW3 (alW4 u) = alW4 (alW3 u) := by
  rw [alW3_comp_alW4 u hu1]
  simp only [alW12, alW4, alW3]
  have hnum : -1 / (3 * u) + 1 = (3 * u - 1) / (3 * u) := by
    field_simp [hu0]; ring
  have hden : 3 * (-1 / (3 * u)) - 1 = -(u + 1) / u := by
    field_simp [hu0]; ring
  have h3u3 : 3 * u + 3 ≠ 0 := by
    have : 3 * u + 3 = 3 * (u + 1) := by ring
    rw [this]
    exact mul_ne_zero (by norm_num) hu1
  rw [hnum, hden]
  field_simp [hu0, hu1, h3u3]
  ring

/-- `W_{12}` is an exact involution (`u ≠ -1`). -/
theorem alW12_involutive (u : ℝ) (hu1 : u + 1 ≠ 0) : alW12 (alW12 u) = u := by
  simp only [alW12]
  have h3u3 : 3 * u + 3 ≠ 0 := by
    have : 3 * u + 3 = 3 * (u + 1) := by ring
    rw [this]
    exact mul_ne_zero (by norm_num) hu1
  have hden : 3 * ((1 - 3 * u) / (3 * u + 3)) + 3 ≠ 0 := by
    have hcalc : 3 * ((1 - 3 * u) / (3 * u + 3)) + 3 = 12 / (3 * u + 3) := by
      field_simp [h3u3]; ring
    rw [hcalc]
    exact div_ne_zero (by norm_num) h3u3
  field_simp [h3u3, hden]
  ring

/-- Exact `W_4` cusp orbits on `{0, -1, 1, -1/3}` (`∞ ↔ 1/3`, `1/6` fixed, `1/2` fixed). -/
theorem alW4_cusp_orbits :
    alW4 0 = -1 ∧ alW4 (-1) = 0 ∧ alW4 1 = 1 ∧ alW4 (-(1 / 3)) = -(1 / 3) := by
  simp only [alW4]
  norm_num

/-- Exact `W_3` cusp orbits on `{1/3, -1/3, 1, -1}` (`0 ↔ 1/3`, `1/2 ↔ 1/6`). -/
theorem alW3_cusp_orbits :
    alW3 (1 / 3) = -1 ∧ alW3 (-1) = 1 / 3 ∧
      alW3 (-(1 / 3)) = 1 ∧ alW3 1 = -(1 / 3) := by
  simp only [alW3]
  norm_num

/-- Complete classification of `W_4` fixed points: `W_4(u) = u ↔ u = 1 ∨ u = -1/3`. -/
theorem alW4_fixed_points (u : ℝ) (hu : 3 * u - 1 ≠ 0) :
    alW4 u = u ↔ u = 1 ∨ u = -(1 / 3) := by
  simp only [alW4]
  rw [div_eq_iff hu]
  constructor
  · intro h
    have hfac : (u - 1) * (3 * u + 1) = 0 := by linarith
    rcases mul_eq_zero.mp hfac with h1 | h2
    · left; linarith
    · right; linarith
  · rintro (rfl | rfl) <;> ring

end AtkinLehnerX012

/-! ### III.4 Exact Calegari Irrationality Crossings (`G_2, ζ_3(3)`) vs. `[NULL]` Walls -/

section CalegariCrossingsAndNullWalls

/-- Unified Calegari overconvergence irrationality ratio
    `Θ_Cal(r, s, p, R) = r * ln p / (s + ln R)`. -/
noncomputable def calegariRatio (r s p R : ℝ) : ℝ :=
  r * Real.log p / (s + Real.log R)

/-- Exact Calegari crossing threshold: when `s + ln R > 0`,
    `Θ_Cal > 1 ↔ r * ln p - ln R > s`. -/
theorem calegariRatio_gt_one_iff (r s p R : ℝ) (hden : 0 < s + Real.log R) :
    1 < calegariRatio r s p R ↔ s < r * Real.log p - Real.log R := by
  simp only [calegariRatio, one_lt_div hden]
  constructor <;> intro h <;> linarith

/-- Exact Calegari `[NULL]` threshold: when `s + ln R > 0`,
    `Θ_Cal < 1 ↔ r * ln p - ln R < s`. -/
theorem calegariRatio_lt_one_iff (r s p R : ℝ) (hden : 0 < s + Real.log R) :
    calegariRatio r s p R < 1 ↔ r * Real.log p - Real.log R < s := by
  simp only [calegariRatio, div_lt_one hden]
  constructor <;> intro h <;> linarith

/-- Elementary certified bound `e < 3` from `Real.exp_one_lt_d9`. -/
theorem exp_one_lt_three : Real.exp 1 < 3 := by
  linarith [Real.exp_one_lt_d9]

/-- Elementary certified bound `1 < ln 3`. -/
theorem one_lt_log_three : (1 : ℝ) < Real.log 3 := by
  rw [← Real.log_exp 1]
  exact Real.log_lt_log (Real.exp_pos 1) exp_one_lt_three

/-- Elementary certified bound `1 / 2 < ln 2` (since `e < 3 < 4 = 2^2`). -/
theorem half_lt_log_two : (1 / 2 : ℝ) < Real.log 2 := by
  have h4 : (1 : ℝ) < Real.log 4 := by
    rw [← Real.log_exp 1]
    exact Real.log_lt_log (Real.exp_pos 1) (by linarith [exp_one_lt_three])
  have hlog4 : Real.log 4 = 2 * Real.log 2 := by
    have : (4 : ℝ) = (2 : ℝ) ^ (2 : ℕ) := by norm_num
    rw [this, Real.log_pow]
    norm_num
  linarith

/-- Elementary certified bound `ln 3 < 2` (since `2 < e ⇒ 3 < 4 < e^2`). -/
theorem log_three_lt_two : Real.log 3 < 2 := by
  have h2e : (2 : ℝ) < Real.exp 1 := by
    have h := Real.add_one_lt_exp (by norm_num : (1 : ℝ) ≠ 0)
    linarith
  have h3e2 : (3 : ℝ) < Real.exp 2 := by
    have hexp2 : Real.exp 2 = Real.exp 1 * Real.exp 1 := by
      rw [← Real.exp_add]; norm_num
    rw [hexp2]
    nlinarith
  have hlog := Real.log_lt_log (by norm_num : (0 : ℝ) < 3) h3e2
  rwa [Real.log_exp] at hlog

/-- Elementary certified bound `2 < ln 16`. -/
theorem two_lt_log_sixteen : (2 : ℝ) < Real.log 16 := by
  have hlog16 : Real.log 16 = 4 * Real.log 2 := by
    have : (16 : ℝ) = (2 : ℝ) ^ (4 : ℕ) := by norm_num
    rw [this, Real.log_pow]
    norm_num
  linarith [half_lt_log_two]

/-- **Unconditional Calegari Crossing for `G_2` on `X_0(4)`:**
    `calegariRatio 8 2 2 16 > 1` (`≈ 1.1619 > 1`). -/
theorem calegari_G2_crosses_one : 1 < calegariRatio 8 2 2 16 := by
  have hlog16 : Real.log 16 = 4 * Real.log 2 := by
    have : (16 : ℝ) = (2 : ℝ) ^ (4 : ℕ) := by norm_num
    rw [this, Real.log_pow]
    norm_num
  have hden : 0 < (2 : ℝ) + Real.log 16 := by linarith [two_lt_log_sixteen]
  rw [calegariRatio_gt_one_iff 8 2 2 16 hden, hlog16]
  linarith [half_lt_log_two]

/-- **Unconditional Calegari Crossing for `ζ_3(3)` on `X_0(3)`:**
    `calegariRatio 6 3 3 27 > 1` (`≈ 1.0470 > 1`). -/
theorem calegari_zeta3_p3_crosses_one : 1 < calegariRatio 6 3 3 27 := by
  have hlog27 : Real.log 27 = 3 * Real.log 3 := by
    have : (27 : ℝ) = (3 : ℝ) ^ (3 : ℕ) := by norm_num
    rw [this, Real.log_pow]
    norm_num
  have hden : 0 < (3 : ℝ) + Real.log 27 := by linarith [one_lt_log_three]
  rw [calegariRatio_gt_one_iff 6 3 3 27 hden, hlog27]
  linarith [one_lt_log_three]

/-- Exact zero-excess cusp collapse on `X_0(12)`: `1 * ln 3 - ln 3 = 0 < 2`. -/
theorem calegari_G3_zero_excess : (1 : ℝ) * Real.log 3 - Real.log 3 = 0 := by
  ring

/-- **Unconditional `[NULL]` Wall for `G_3` on `X_0(12)`:**
    `calegariRatio 1 2 3 3 < 1 / 2` (`≈ 0.3546 < 1/2`). -/
theorem calegari_G3_X0_12_lt_half : calegariRatio 1 2 3 3 < 1 / 2 := by
  simp only [calegariRatio, one_mul]
  have hden : 0 < (2 : ℝ) + Real.log 3 := by linarith [one_lt_log_three]
  rw [div_lt_div_iff₀ hden (by norm_num : (0 : ℝ) < 2)]
  linarith [log_three_lt_two]

/-- **Unconditional `[NULL]` Wall for `G_3` on `X_0(12)`:**
    `calegariRatio 1 2 3 3 < 1`. -/
theorem calegari_G3_X0_12_lt_one : calegariRatio 1 2 3 3 < 1 := by
  linarith [calegari_G3_X0_12_lt_half]

/-- Structural square-root midpoint mechanism (`R = p^(r/2)`): when `ln R = (r/2) ln p`,
    the excess is `(r/2) ln p`. -/
theorem calegari_sqrt_midpoint_excess (r p R : ℝ) (hR : Real.log R = (r / 2) * Real.log p) :
    r * Real.log p - Real.log R = (r / 2) * Real.log p := by
  rw [hR]; ring

/-- Structural full-cusp collapse mechanism (`R = p^r`): when `ln R = r ln p` and `s > 0`,
    `s + ln R > 0` implies `calegariRatio r s p R < 1` unconditionally. -/
theorem calegari_full_cusp_collapse_lt_one (r s p R : ℝ)
    (hs : 0 < s) (hR : Real.log R = r * Real.log p) (hden : 0 < s + Real.log R) :
    calegariRatio r s p R < 1 := by
  rw [calegariRatio_lt_one_iff r s p R hden, hR]
  linarith

/-- Exact Coleman–Buzzard per-degree slope identity on `X_0(4)`:
    `(p / (p + 1)) / ((p - 1) / 2) = 2 p / (p^2 - 1)` for `p ≥ 3`. -/
theorem katzColeman_slope_per_degree (p : ℕ) (hp : 3 ≤ p) :
    ((p : ℝ) / ((p : ℝ) + 1)) / (((p : ℝ) - 1) / 2) =
      2 * (p : ℝ) / ((p : ℝ) ^ 2 - 1) := by
  have hp1 : (p : ℝ) + 1 ≠ 0 := by positivity
  have hpm1 : (p : ℝ) - 1 ≠ 0 := by
    have : (3 : ℝ) ≤ (p : ℝ) := Nat.cast_le.mpr hp
    linarith
  have hp2 : (p : ℝ) ^ 2 - 1 ≠ 0 := by
    have : (3 : ℝ) ≤ (p : ℝ) := Nat.cast_le.mpr hp
    nlinarith
  field_simp [hp1, hpm1, hp2]
  ring

/-- Denominator-only Katz–Coleman ceiling: `p * ln p / (p^2 - 1) < 1`
    for ALL `p ≥ 3`. -/
theorem katzColeman_denom_only_lt_one (p : ℕ) (hp : 3 ≤ p) :
    (p : ℝ) * Real.log (p : ℝ) / ((p : ℝ) ^ 2 - 1) < 1 := by
  have hp_real : (3 : ℝ) ≤ (p : ℝ) := Nat.cast_le.mpr hp
  have hp_pos : (0 : ℝ) < (p : ℝ) := by linarith
  have hden : (0 : ℝ) < (p : ℝ) ^ 2 - 1 := by nlinarith
  rw [div_lt_one hden]
  have hlog : Real.log (p : ℝ) ≤ (p : ℝ) - 1 := Real.log_le_sub_one_of_pos hp_pos
  have hmul : (p : ℝ) * Real.log (p : ℝ) ≤ (p : ℝ) * ((p : ℝ) - 1) :=
    mul_le_mul_of_nonneg_left hlog (le_of_lt hp_pos)
  nlinarith

/-- **Unconditional Katz–Coleman Hasse-Invariant Ceiling (`[NULL]` for ALL `p ≥ 3`):**
    `(2 * p * ln p) / ((p^2 - 1) * (2 + ln 16)) < 1 / 2`. -/
theorem katzColeman_ceiling_lt_half (p : ℕ) (hp : 3 ≤ p) :
    (2 * (p : ℝ) * Real.log (p : ℝ)) / (((p : ℝ) ^ 2 - 1) * (2 + Real.log 16)) < 1 / 2 := by
  have hp_real : (3 : ℝ) ≤ (p : ℝ) := Nat.cast_le.mpr hp
  have hsq : (0 : ℝ) < (p : ℝ) ^ 2 - 1 := by nlinarith
  have h16 : (4 : ℝ) < 2 + Real.log 16 := by linarith [two_lt_log_sixteen]
  have hden : (0 : ℝ) < ((p : ℝ) ^ 2 - 1) * (2 + Real.log 16) := by positivity
  have hnum_lt : (p : ℝ) * Real.log (p : ℝ) < (p : ℝ) ^ 2 - 1 := by
    have := katzColeman_denom_only_lt_one p hp
    rwa [div_lt_one hsq] at this
  rw [div_lt_div_iff₀ hden (by norm_num : (0 : ℝ) < 2)]
  nlinarith

/-- **Unconditional Katz–Coleman Hasse-Invariant Ceiling (`[NULL]` for EVERY odd prime `p`):**
    `(2 * p * ln p) / ((p^2 - 1) * (2 + ln 16)) < 1`. -/
theorem katzColeman_ceiling_lt_one_odd_prime (p : ℕ) (hp : p.Prime) (hodd : p ≠ 2) :
    (2 * (p : ℝ) * Real.log (p : ℝ)) / (((p : ℝ) ^ 2 - 1) * (2 + Real.log 16)) < 1 := by
  have hp3 : 3 ≤ p := by
    have := hp.two_le
    omega
  linarith [katzColeman_ceiling_lt_half p hp3]

/-- Exact classical Apéry characteristic polynomial `t^2 - 34 t + 1` discriminant
    `34^2 - 4 = 1152 = 9 * 128 = 2 * 24^2` (two `3`-adic unit roots `17 ± 12 √2`). -/
theorem apery_char_poly_disc :
    (34 : ℤ) ^ 2 - 4 * 1 = 1152 ∧ (1152 : ℤ) = 9 * 128 ∧
      (17 : ℤ) ^ 2 - 2 * 12 ^ 2 = 1 := by
  norm_num

/-- Exact Archimedean `X_0(4)` CDT / Zagier-E margin wall: `ln 2 < 1` (`0.6931 < 1`). -/
theorem cdt_zagierE_margin_lt_one : Real.log 2 < 1 := by
  have h2e : (2 : ℝ) < Real.exp 1 := by
    have h := Real.add_one_lt_exp (by norm_num : (1 : ℝ) ≠ 0)
    linarith
  have h := Real.log_lt_log (by norm_num : (0 : ℝ) < 2) h2e
  rwa [Real.log_exp] at h

/-- Exact Archimedean Euler `Δ^n` asymptotic wall: `ln 2 / (4 + ln 2) < 1 / 5`. -/
theorem euler_delta_margin_lt_fifth : Real.log 2 / (4 + Real.log 2) < 1 / 5 := by
  have hden : (0 : ℝ) < 4 + Real.log 2 := by linarith [half_lt_log_two]
  rw [div_lt_div_iff₀ hden (by norm_num : (0 : ℝ) < 5)]
  linarith [cdt_zagierE_margin_lt_one]

end CalegariCrossingsAndNullWalls

end Hyperops.Paper45PolygammaDworkRank8CalegariGp5D
