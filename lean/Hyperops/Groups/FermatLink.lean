/-
# The FLT crossover: the Fermat-cubic fibres of the e.s.e.p. family miss the positive carrier

Informal source: `claudes_corner/notes/opgroups2/flt_crossover.md` (exploratory note, round 5).

The equal-sum-equal-product curves `E_{s,p} : Y² + sXY + pY = X³` (rational points = rational triples with
sum `s` and product `p`) have `c₄ = s(s³ − 24p)`. So `j = 0` exactly on `s = 0` and on `s³ = 24p`, and on
`s³ = 24p` the curve is `ℚ`-isomorphic to the Fermat cubic `X³ + Y³ = Z³` (`y² = x³ − 432`), see the note.

1. `esep_c4`, `esep_c6_at_24`: the invariants on the `μ = s³/p = 24` fibre (`c₄ = 0`, `c₆ = s⁶/8`).
2. `esep_j1728_factor`: `μ(μ−24)³ − 1728(μ−27) = (μ² − 36μ + 216)²`, so `j = 1728` never occurs at a
   rational `μ` whose square-root discriminant `432` is not a square (the irrationality is not formalized).
3. `amgm_three` and `no_pos_triple_fermat_fibre`: positive reals satisfy `(x+y+z)³ ≥ 27xyz`, hence no positive
   triple has `(x+y+z)³ = 24xyz`. The Fermat-cubic fibre lies entirely outside the framework's positive
   carrier, so the framework's chamber structure says nothing about Euler's `n = 3` case.
-/
import Mathlib

namespace Hyperops.Groups.FermatLink

/-- `c₄` of `Y² + sXY + pY = X³` (`b₂ = s², b₄ = sp`): `b₂² − 24 b₄ = s (s³ − 24 p)`. -/
theorem esep_c4 (s p : ℚ) : (s ^ 2) ^ 2 - 24 * (s * p) = s * (s ^ 3 - 24 * p) := by ring

/-- `c₆ = −b₂³ + 36 b₂ b₄ − 216 b₆` at `p = s³/24` equals `s⁶/8`. -/
theorem esep_c6_at_24 (s : ℚ) :
    -(s ^ 2) ^ 3 + 36 * s ^ 2 * (s * (s ^ 3 / 24)) - 216 * (s ^ 3 / 24) ^ 2 = s ^ 6 / 8 := by ring

/-- `y² = x³ − 54 c₆ = x³ − 27 s⁶/4` is `y² = x³ − 432` scaled by `(s/2)⁶`. -/
theorem esep_fermat_twist (s : ℚ) : -54 * (s ^ 6 / 8) = -432 * (s / 2) ^ 6 := by ring

/-- The `j = 1728` locus of the e.s.e.p. family is a perfect square. -/
theorem esep_j1728_factor (μ : ℚ) :
    μ * (μ - 24) ^ 3 - 1728 * (μ - 27) = (μ ^ 2 - 36 * μ + 216) ^ 2 := by ring

/-- AM–GM for three positive reals, cubed form. -/
theorem amgm_three {x y z : ℝ} (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    27 * (x * y * z) ≤ (x + y + z) ^ 3 := by
  nlinarith [sq_nonneg (x - y), sq_nonneg (y - z), sq_nonneg (z - x), mul_pos hx hy, mul_pos hy hz,
    mul_pos hz hx, mul_nonneg hx.le (sq_nonneg (y - z)), mul_nonneg hy.le (sq_nonneg (z - x)),
    mul_nonneg hz.le (sq_nonneg (x - y))]

/-- No positive triple lies on the Fermat-cubic fibre `s³ = 24 p` of the e.s.e.p. family. -/
theorem no_pos_triple_fermat_fibre {x y z : ℝ} (hx : 0 < x) (hy : 0 < y) (hz : 0 < z) :
    (x + y + z) ^ 3 ≠ 24 * (x * y * z) := by
  intro h
  have h1 := amgm_three hx hy hz
  have h2 : 0 < x * y * z := by positivity
  linarith

end Hyperops.Groups.FermatLink
