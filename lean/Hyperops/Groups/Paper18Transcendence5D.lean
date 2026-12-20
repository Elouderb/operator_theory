/-
# Paper 18 5D Transcendence: Relativistic `s = -2` Lorentz `SO⁺(1,1)` Group Law,
  Chebyshev Strip-2 & Pell–NSW Sub-Semigroup, Strip-1 Concavity & Signed-Real 3-Hit
  Resolution, 2D `(s, r)` Zero-Exception Collapse, and Non-Archimedean Three-World Ceilings

Machine-checked formalization of flagship algebraic, differential, group-theoretic,
combinatorial, and valuation-theoretic theorems from Paper 18:
- `theorems/sr_plane_forcing_and_relativistic_s2_5d.md` (Global `s = -2` Lorentz `SO⁺(1,1)`
  Lie group isomorphism, Einstein velocity addition, symmetric hyperbola level curves,
  diagonal biquadratic & Strip-2 square root, Chebyshev Strip-2 recurrence, Pell–NSW
  integer sub-semigroup, and 2D `(s, r)` zero-exception 2-point algebraic collapse)
- `theorems/general_5d_transcendence_forcing_theory.md` & `theorems/pi_pi_epi_5d_tensor_bridge.md`
  (Exact `HasDerivAt` Strip-1 first & second derivatives, global strict concavity/convexity,
  signed-real `ℝ_{<0}²` 3-hit witness & inflection sign flip, `(e, e)` Case III-log slope bounds,
  and exact tensor-subrank threshold `σ > 3r + 2` + multi-constant coupling penalty)
- `theorems/nonarchimedean_three_world_ceiling_5d.md` (Double-collinearity `3×3` determinant
  splitting, universal Strassmann syzygy `3 a₃ + 2 a₂ = 1/2`, prime-by-prime `p = 2, 3, 5, 7`
  3-hit witnesses, Golden-Ratio 5-hit algebraic theorem in `R[x]/(x² + 3x + 1)` and `ℝ`,
  `E₁` formal-group central binomial law, `p`-adic elliptic & Carlitz Strassmann dominance)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.NumberTheory.Padics.PadicVal.Basic
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Matrix.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Groups.Paper18Transcendence5D

open Real Matrix

/-! ## Section 1 — Relativistic `s = -2` Lorentz `SO⁺(1, 1)` Group Law,
    Chebyshev Strip-2, & Pell–NSW Integer Sub-Semigroup -/

/-- Relativistic square-root factor `R_q(x) = √((1 - q) + q x²)`. -/
noncomputable def R_rel (q x : ℝ) : ℝ :=
  Real.sqrt ((1 - q) + q * x ^ 2)

/-- Light-cone group-isomorphism coordinate `λ_q(x) = (√q · x + R_q(x)) / (1 + √q)`. -/
noncomputable def lam_rel (q x : ℝ) : ℝ :=
  (Real.sqrt q * x + R_rel q x) / (1 + Real.sqrt q)

/-- Exact algebraic inverse of `lam_rel q`:
`x_q(λ) = ((1 + √q) λ - (1 - √q) λ⁻¹) / (2 √q)`. -/
noncomputable def x_of_lam (q lam : ℝ) : ℝ :=
  ((1 + Real.sqrt q) * lam - (1 - Real.sqrt q) * lam⁻¹) / (2 * Real.sqrt q)

/-- Closed-form relativistic `s = -2` Box–Cox Strip-1 binary operation `A_{-2, q}^{BC}(a, b)`. -/
noncomputable def A_rel (q a b : ℝ) : ℝ :=
  (a * R_rel q b + b * R_rel q a - R_rel q a * R_rel q b - q * a * b) / (1 - q)

/-- Exact global algebraic inverse `a^{⊖_{-2}}` on `(ℝ, A_rel q)`. -/
noncomputable def inv_rel (q a : ℝ) : ℝ :=
  (2 * R_rel q a - (1 + q) * a) / (1 - q)

/-- Relativistic velocity coordinate `v_q(x) = (λ_q(x)² - 1) / (λ_q(x)² + 1) ∈ (-1, 1)`. -/
noncomputable def v_rel (q x : ℝ) : ℝ :=
  ((lam_rel q x) ^ 2 - 1) / ((lam_rel q x) ^ 2 + 1)

/-- Lorentz boost `cosh(η_q(x)) = (λ_q(x) + λ_q(x)⁻¹) / 2`. -/
noncomputable def cosh_rel (q x : ℝ) : ℝ :=
  (lam_rel q x + (lam_rel q x)⁻¹) / 2

/-- Lorentz boost `sinh(η_q(x)) = (λ_q(x) - λ_q(x)⁻¹) / 2`. -/
noncomputable def sinh_rel (q x : ℝ) : ℝ :=
  (lam_rel q x - (lam_rel q x)⁻¹) / 2

/-- Symmetric hyperbola cross-coefficient `C_q(u) = (R_q(u) + q u) / (1 - q)`. -/
noncomputable def C_hyp (q u : ℝ) : ℝ :=
  (R_rel q u + q * u) / (1 - q)

/-- Symmetric hyperbola right-hand constant `D_q(u) = (u + R_q(u))² / (1 - q)`. -/
noncomputable def D_hyp (q u : ℝ) : ℝ :=
  (u + R_rel q u) ^ 2 / (1 - q)

/-- Exact `s = -2` Strip-2 square-root operation `M_{-2, q}^{BC}(y, 1/2)`. -/
noncomputable def M_rel_half (q y : ℝ) : ℝ :=
  Real.sqrt ((q * (y + 1) - 1 + R_rel q y) / (2 * q))

/-- Discrete Strip-2 scalar multiplication `M_{-2, q}^{BC}(a, n) = x_q(λ_q(a)^n)`. -/
noncomputable def M_rel_nat (q a : ℝ) (n : ℕ) : ℝ :=
  x_of_lam q ((lam_rel q a) ^ n)

/-- Chebyshev parameter `γ_q(a) = (R_q(a) - q a) / (1 - q) = cosh_rel q a`. -/
noncomputable def gamma_rel (q a : ℝ) : ℝ :=
  (R_rel q a - q * a) / (1 - q)

/-- Newman–Shanks–Williams (NSW) Pell pair `(a_k, r_k)` solving `a_k² + 1 = 2 r_k²`. -/
def pellNSWPair : ℕ → ℕ × ℕ
  | 0 => (1, 1)
  | k + 1 =>
    let p := pellNSWPair k
    (3 * p.1 + 4 * p.2, 2 * p.1 + 3 * p.2)

/-- The NSW Pell sequence `1, 7, 41, 239, 1393, 8119, 47321, 275807, ...`. -/
def pellNSW (k : ℕ) : ℕ :=
  (pellNSWPair k).1

/-- Companion negative-Pell sequence `1, 5, 29, 169, 985, ...` with `a_k² + 1 = 2 r_k²`. -/
def pellNSWR (k : ℕ) : ℕ :=
  (pellNSWPair k).2

/-- Square of `R_rel q x` for `q ∈ [0, 1]`. -/
theorem R_rel_sq {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q ≤ 1) (x : ℝ) :
    (R_rel q x) ^ 2 = (1 - q) + q * x ^ 2 := by
  unfold R_rel
  have hnn : 0 ≤ (1 - q) + q * x ^ 2 := by nlinarith [sq_nonneg x]
  exact Real.sq_sqrt hnn

/-- Global strict positivity `R_rel q x > 0` for all `x ∈ ℝ` and `q ∈ [0, 1)`. -/
theorem R_rel_pos {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q < 1) (x : ℝ) :
    0 < R_rel q x := by
  unfold R_rel
  apply Real.sqrt_pos.mpr
  nlinarith [sq_nonneg x]

/-- Normalization `R_rel q 1 = 1` for all `q : ℝ`. -/
theorem R_rel_one (q : ℝ) : R_rel q 1 = 1 := by
  unfold R_rel
  have h : (1 - q) + q * (1 : ℝ) ^ 2 = 1 := by ring
  rw [h, Real.sqrt_one]

/-- Helper bound `|√q · x| < R_rel q x`, giving global positivity of `R_q(x) ± √q · x`. -/
theorem abs_sqrt_mul_lt_R_rel {q : ℝ} (hq0 : 0 ≤ q) (hq1 : q < 1) (x : ℝ) :
    |Real.sqrt q * x| < R_rel q x := by
  have hR : 0 < R_rel q x := R_rel_pos hq0 hq1 x
  have hsq : (Real.sqrt q * x) ^ 2 < (R_rel q x) ^ 2 := by
    rw [R_rel_sq hq0 (le_of_lt hq1) x, mul_pow, Real.sq_sqrt hq0]
    linarith
  nlinarith [sq_abs (Real.sqrt q * x), abs_nonneg (Real.sqrt q * x)]

/-- Global strict positivity `lam_rel q x > 0` for all `x ∈ ℝ` and `q ∈ (0, 1)`. -/
theorem lam_rel_pos {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (x : ℝ) :
    0 < lam_rel q x := by
  unfold lam_rel
  have hnum : 0 < Real.sqrt q * x + R_rel q x := by
    have h := abs_sqrt_mul_lt_R_rel (le_of_lt hq0) hq1 x
    linarith [(abs_lt.mp h).1]
  have hden : 0 < 1 + Real.sqrt q := by positivity
  exact div_pos hnum hden

/-- Identity normalization `lam_rel q 1 = 1`. -/
theorem lam_rel_one (q : ℝ) : lam_rel q 1 = 1 := by
  unfold lam_rel
  rw [R_rel_one, mul_one]
  have hden : 1 + Real.sqrt q ≠ 0 := by positivity
  field_simp [hden]
  ring

/-- Exact conjugate reciprocal `(lam_rel q x)⁻¹ = (R_rel q x - √q · x) / (1 - √q)`. -/
theorem lam_rel_inv {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (x : ℝ) :
    (lam_rel q x)⁻¹ = (R_rel q x - Real.sqrt q * x) / (1 - Real.sqrt q) := by
  have hs_lt : Real.sqrt q < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have h1ms : 1 - Real.sqrt q ≠ 0 := by linarith
  have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
  have hRsq : (R_rel q x) ^ 2 = (1 - q) + q * x ^ 2 := R_rel_sq (le_of_lt hq0) (le_of_lt hq1) x
  have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
  apply inv_eq_of_mul_eq_one_right
  unfold lam_rel
  field_simp [h1ms, h1ps]
  linear_combination hRsq + (1 - x ^ 2) * hqsq

/-- Left inverse property `x_of_lam q (lam_rel q x) = x` across all of `ℝ`. -/
theorem x_of_lam_lam_rel {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (x : ℝ) :
    x_of_lam q (lam_rel q x) = x := by
  unfold x_of_lam
  rw [lam_rel_inv hq0 hq1 x]
  unfold lam_rel
  have hs_pos : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq0
  have hs_lt : Real.sqrt q < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have h1ms : 1 - Real.sqrt q ≠ 0 := by linarith
  have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt hs_pos
  field_simp [h1ms, h1ps, hs_ne]
  ring

/-- Global injectivity of `lam_rel q : ℝ → ℝ` for every `q ∈ (0, 1)`. -/
theorem lam_rel_inj {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) {a b : ℝ}
    (h : lam_rel q a = lam_rel q b) : a = b := by
  calc
    a = x_of_lam q (lam_rel q a) := (x_of_lam_lam_rel hq0 hq1 a).symm
    _ = x_of_lam q (lam_rel q b) := by rw [h]
    _ = b := x_of_lam_lam_rel hq0 hq1 b

/-- Exact radical formula `R_rel q (x_of_lam q lam) = ((1 + √q) λ + (1 - √q) λ⁻¹) / 2`. -/
theorem R_rel_x_of_lam {q lam : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hlam : 0 < lam) :
    R_rel q (x_of_lam q lam) = ((1 + Real.sqrt q) * lam + (1 - Real.sqrt q) * lam⁻¹) / 2 := by
  have hs_pos : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq0
  have hs_lt : Real.sqrt q < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
  have hhs : 0 ≤ ((1 + Real.sqrt q) * lam + (1 - Real.sqrt q) * lam⁻¹) / 2 := by
    have h1 : 0 < 1 - Real.sqrt q := by linarith
    positivity
  unfold R_rel x_of_lam
  rw [← Real.sqrt_sq hhs]
  congr 1
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt hs_pos
  have hlam_ne : lam ≠ 0 := ne_of_gt hlam
  field_simp [hs_ne, hlam_ne]
  nlinarith [hqsq]

/-- Right inverse property `lam_rel q (x_of_lam q lam) = lam` for every `lam > 0`. -/
theorem lam_rel_x_of_lam {q lam : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hlam : 0 < lam) :
    lam_rel q (x_of_lam q lam) = lam := by
  unfold lam_rel
  rw [R_rel_x_of_lam hq0 hq1 hlam]
  unfold x_of_lam
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hq0)
  have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
  field_simp [hs_ne, h1ps]
  ring

/-- Exact algebraic bridge `x_of_lam q (lam_rel q a * lam_rel q b) = A_rel q a b`. -/
theorem x_of_lam_mul {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b : ℝ) :
    x_of_lam q (lam_rel q a * lam_rel q b) = A_rel q a b := by
  unfold x_of_lam A_rel
  rw [mul_inv, lam_rel_inv hq0 hq1 a, lam_rel_inv hq0 hq1 b]
  unfold lam_rel
  have hs_pos : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq0
  have hs_lt : Real.sqrt q < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt hs_pos
  have h1ms : 1 - Real.sqrt q ≠ 0 := by linarith
  have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
  have h1mq : 1 - q ≠ 0 := by linarith
  have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
  set s := Real.sqrt q
  set Ra := R_rel q a
  set Rb := R_rel q b
  field_simp [hs_ne, h1ms, h1ps, h1mq]
  rw [← hqsq]
  ring

/-- **Flagship Global Lie Group Isomorphism (`sr_plane_forcing_and_relativistic_s2_5d.md`
Thm. I.1):** For EVERY `q ∈ (0, 1)` and ALL `a, b ∈ ℝ`,
`λ_q(A_{-2, q}^{BC}(a, b)) = λ_q(a) · λ_q(b)`. -/
theorem lam_rel_A_rel {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b : ℝ) :
    lam_rel q (A_rel q a b) = lam_rel q a * lam_rel q b := by
  rw [← x_of_lam_mul hq0 hq1 a b]
  exact lam_rel_x_of_lam hq0 hq1 (mul_pos (lam_rel_pos hq0 hq1 a) (lam_rel_pos hq0 hq1 b))

/-- Exact reciprocal bridge `x_of_lam q (lam_rel q a)⁻¹ = inv_rel q a`. -/
theorem x_of_lam_inv {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) :
    x_of_lam q (lam_rel q a)⁻¹ = inv_rel q a := by
  unfold x_of_lam inv_rel
  rw [inv_inv, lam_rel_inv hq0 hq1 a]
  unfold lam_rel
  have hs_pos : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq0
  have hs_lt : Real.sqrt q < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt hs_pos
  have h1ms : 1 - Real.sqrt q ≠ 0 := by linarith
  have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
  have h1mq : 1 - q ≠ 0 := by linarith
  have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
  set s := Real.sqrt q
  set Ra := R_rel q a
  field_simp [hs_ne, h1ms, h1ps, h1mq]
  rw [← hqsq]
  ring

/-- Group-inverse isomorphism `lam_rel q (inv_rel q a) = (lam_rel q a)⁻¹`. -/
theorem lam_rel_inv_rel {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) :
    lam_rel q (inv_rel q a) = (lam_rel q a)⁻¹ := by
  rw [← x_of_lam_inv hq0 hq1 a]
  exact lam_rel_x_of_lam hq0 hq1 (inv_pos.mpr (lam_rel_pos hq0 hq1 a))

/-- Global commutativity of `A_rel q` across all of `ℝ`. -/
theorem A_rel_comm {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b : ℝ) :
    A_rel q a b = A_rel q b a := by
  apply lam_rel_inj hq0 hq1
  rw [lam_rel_A_rel hq0 hq1, lam_rel_A_rel hq0 hq1, mul_comm]

/-- Global associativity of `A_rel q` across all of `ℝ`. -/
theorem A_rel_assoc {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b c : ℝ) :
    A_rel q (A_rel q a b) c = A_rel q a (A_rel q b c) := by
  apply lam_rel_inj hq0 hq1
  simp only [lam_rel_A_rel hq0 hq1, mul_assoc]

/-- Global left and right identity `1` for `A_rel q` across all of `ℝ`. -/
theorem A_rel_one_left {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) :
    A_rel q 1 a = a := by
  apply lam_rel_inj hq0 hq1
  rw [lam_rel_A_rel hq0 hq1, lam_rel_one q, one_mul]

/-- Global right identity `1` for `A_rel q` across all of `ℝ`. -/
theorem A_rel_one_right {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) :
    A_rel q a 1 = a := by
  rw [A_rel_comm hq0 hq1, A_rel_one_left hq0 hq1]

/-- Exact global inverse `A_rel q a (inv_rel q a) = 1` across all of `ℝ`. -/
theorem A_rel_inv_right {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) :
    A_rel q a (inv_rel q a) = 1 := by
  apply lam_rel_inj hq0 hq1
  rw [lam_rel_A_rel hq0 hq1, lam_rel_inv_rel hq0 hq1, lam_rel_one q]
  exact mul_inv_cancel₀ (ne_of_gt (lam_rel_pos hq0 hq1 a))

/-- Involution law `inv_rel q (inv_rel q a) = a` across all of `ℝ`. -/
theorem inv_rel_inv_rel {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) :
    inv_rel q (inv_rel q a) = a := by
  apply lam_rel_inj hq0 hq1
  rw [lam_rel_inv_rel hq0 hq1, lam_rel_inv_rel hq0 hq1, inv_inv]

/-- **Einstein Relativistic Velocity Addition Law:**
`v_q(A_{-2, q}^{BC}(a, b)) = (v_q(a) + v_q(b)) / (1 + v_q(a) v_q(b))`. -/
theorem v_rel_A_rel {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b : ℝ) :
    v_rel q (A_rel q a b) = (v_rel q a + v_rel q b) / (1 + v_rel q a * v_rel q b) := by
  unfold v_rel
  rw [lam_rel_A_rel hq0 hq1]
  have ha : 0 < (lam_rel q a) ^ 2 + 1 := by positivity
  have hb : 0 < (lam_rel q b) ^ 2 + 1 := by positivity
  have hab : 0 < (lam_rel q a * lam_rel q b) ^ 2 + 1 := by positivity
  have hsum : 1 + ((lam_rel q a) ^ 2 - 1) / ((lam_rel q a) ^ 2 + 1) *
      (((lam_rel q b) ^ 2 - 1) / ((lam_rel q b) ^ 2 + 1)) =
      2 * ((lam_rel q a) ^ 2 * (lam_rel q b) ^ 2 + 1) /
        (((lam_rel q a) ^ 2 + 1) * ((lam_rel q b) ^ 2 + 1)) := by
    field_simp [ne_of_gt ha, ne_of_gt hb]
    ring
  rw [hsum]
  have h2pos : 0 < 2 * ((lam_rel q a) ^ 2 * (lam_rel q b) ^ 2 + 1) := by positivity
  field_simp [ne_of_gt ha, ne_of_gt hb, ne_of_gt hab, ne_of_gt h2pos]
  ring

/-- **Lorentz `SO⁺(1, 1)` Boost Matrix Law:** `B_q(A_rel q a b) = B_q(a) · B_q(b)` and
`cosh_rel² - sinh_rel² = 1`. -/
theorem lorentz_boost_mul {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b : ℝ) :
    cosh_rel q (A_rel q a b) =
      cosh_rel q a * cosh_rel q b + sinh_rel q a * sinh_rel q b ∧
    sinh_rel q (A_rel q a b) =
      sinh_rel q a * cosh_rel q b + cosh_rel q a * sinh_rel q b ∧
    (cosh_rel q a) ^ 2 - (sinh_rel q a) ^ 2 = 1 := by
  unfold cosh_rel sinh_rel
  rw [lam_rel_A_rel hq0 hq1, mul_inv]
  have ha : lam_rel q a ≠ 0 := ne_of_gt (lam_rel_pos hq0 hq1 a)
  refine ⟨by ring, by ring, ?_⟩
  field_simp [ha]
  ring

/-- **Exact Radical Landmark (`sr_plane_forcing_and_relativistic_s2_5d.md`):**
`A_{-2, 1/2}^{BC}(2, 3) = -6 - 5√2 + 4√5 + 3√10`. -/
theorem A_rel_half_two_three :
    A_rel (1 / 2) 2 3 = -6 - 5 * Real.sqrt 2 + 4 * Real.sqrt 5 + 3 * Real.sqrt 10 := by
  unfold A_rel R_rel
  have h2 : (1 - (1 / 2 : ℝ)) + (1 / 2) * (2 : ℝ) ^ 2 = 5 / 2 := by norm_num
  have h3 : (1 - (1 / 2 : ℝ)) + (1 / 2) * (3 : ℝ) ^ 2 = 5 := by norm_num
  rw [h2, h3]
  have h52 : Real.sqrt (5 / 2 : ℝ) = Real.sqrt 10 / 2 := by
    have h1 : (5 / 2 : ℝ) = 10 / 4 := by norm_num
    rw [h1, Real.sqrt_div (by norm_num : (0 : ℝ) ≤ 10)]
    have h4 : Real.sqrt (4 : ℝ) = 2 := by
      rw [show (4 : ℝ) = 2 ^ 2 by norm_num, Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 2)]
    rw [h4]
  have h10_5 : Real.sqrt 10 * Real.sqrt 5 = 5 * Real.sqrt 2 := by
    rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 10)]
    have h50 : (10 : ℝ) * 5 = 5 ^ 2 * 2 := by norm_num
    rw [h50, Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 5 ^ 2),
      Real.sqrt_sq (by norm_num : (0 : ℝ) ≤ 5)]
  rw [h52]
  have hsub : Real.sqrt 10 / 2 * Real.sqrt 5 = 5 * Real.sqrt 2 / 2 := by
    rw [div_mul_eq_mul_div, h10_5]
  rw [hsub]
  ring

/-- Hyperbola identity connecting `D_hyp q u` and `C_hyp q u`:
`D_q(u) = (C_q(u)² - 1) · (1 - q) / q`. -/
theorem D_hyp_eq_C_hyp_sq_sub_one {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (u : ℝ) :
    D_hyp q u = ((C_hyp q u) ^ 2 - 1) * (1 - q) / q := by
  unfold D_hyp C_hyp
  have h1mq : 1 - q ≠ 0 := by linarith
  have hq : q ≠ 0 := ne_of_gt hq0
  have hRsq : (R_rel q u) ^ 2 = (1 - q) + q * u ^ 2 := R_rel_sq (le_of_lt hq0) (le_of_lt hq1) u
  field_simp [h1mq, hq]
  nlinarith [hRsq]

/-- Strict bound `C_hyp q u > 1` for every `u > -1` and `q ∈ (0, 1)`. -/
theorem C_hyp_gt_one {q u : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hu : -1 < u) :
    1 < C_hyp q u := by
  unfold C_hyp
  have h1mq : 0 < 1 - q := by linarith
  rw [one_lt_div h1mq]
  have hR : 0 < R_rel q u := R_rel_pos (le_of_lt hq0) hq1 u
  have hRsq : (R_rel q u) ^ 2 = (1 - q) + q * u ^ 2 := R_rel_sq (le_of_lt hq0) (le_of_lt hq1) u
  have hdiff : (R_rel q u) ^ 2 - (1 - q - q * u) ^ 2 = q * (1 - q) * (u + 1) ^ 2 := by
    nlinarith [hRsq]
  have hpos : 0 < q * (1 - q) * (u + 1) ^ 2 := by
    have : 0 < u + 1 := by linarith
    positivity
  have hsq : (1 - q - q * u) ^ 2 < (R_rel q u) ^ 2 := by linarith
  nlinarith [hR, hsq]

/-- **Exact Symmetric Hyperbola Level Curve (Degree 2, Not Degree 4!):**
For all `a, b ∈ ℝ` and `q ∈ (0, 1)`, `a² + 2 C_q(u) a b + b² = D_q(u)` where `u = A_rel q a b`. -/
theorem A_rel_hyperbola {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a b : ℝ) :
    a ^ 2 + 2 * C_hyp q (A_rel q a b) * a * b + b ^ 2 = D_hyp q (A_rel q a b) := by
  set la := lam_rel q a
  set lb := lam_rel q b
  have hla : la ≠ 0 := ne_of_gt (lam_rel_pos hq0 hq1 a)
  have hlb : lb ≠ 0 := ne_of_gt (lam_rel_pos hq0 hq1 b)
  have ha : a = x_of_lam q la := (x_of_lam_lam_rel hq0 hq1 a).symm
  have hb : b = x_of_lam q lb := (x_of_lam_lam_rel hq0 hq1 b).symm
  have hu : A_rel q a b = x_of_lam q (la * lb) := (x_of_lam_mul hq0 hq1 a b).symm
  have hRu : R_rel q (A_rel q a b) =
      ((1 + Real.sqrt q) * (la * lb) + (1 - Real.sqrt q) * (la * lb)⁻¹) / 2 := by
    rw [hu]
    exact R_rel_x_of_lam hq0 hq1 (mul_pos (lam_rel_pos hq0 hq1 a) (lam_rel_pos hq0 hq1 b))
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hq0)
  have h1mq : 1 - q ≠ 0 := by linarith
  have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
  unfold C_hyp D_hyp
  rw [hRu, hu]
  conv_lhs => rw [ha, hb]
  unfold x_of_lam
  set s := Real.sqrt q
  field_simp [hs_ne, h1mq, hla, hlb]
  rw [← hqsq]
  ring

/-- **Exact Diagonal Biquadratic (`sr_plane_forcing_and_relativistic_s2_5d.md` Eq. (1.7)):**
For every `x ∈ ℝ` and `q ∈ (0, 1)`, `y = A_rel q x x` satisfies
`4 q x⁴ + 4 (1 - q(y + 1)) x² - (1 - q)(y + 1)² = 0`. -/
theorem A_rel_diag_biquadratic {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (x : ℝ) :
    4 * q * x ^ 4 + 4 * (1 - q * (A_rel q x x + 1)) * x ^ 2 -
      (1 - q) * (A_rel q x x + 1) ^ 2 = 0 := by
  have h1mq : 1 - q ≠ 0 := by linarith
  have hRsq : (R_rel q x) ^ 2 = (1 - q) + q * x ^ 2 := R_rel_sq (le_of_lt hq0) (le_of_lt hq1) x
  have hA : A_rel q x x + 1 = (2 * x * R_rel q x - 2 * q * x ^ 2) / (1 - q) := by
    unfold A_rel
    field_simp [h1mq]
    linear_combination -hRsq
  rw [hA]
  field_simp [h1mq]
  linear_combination -4 * x ^ 2 * hRsq

/-- Bridge between `M_rel_half q y` and `x_of_lam q (Real.sqrt (lam_rel q y))` for `y ≥ -1`. -/
theorem M_rel_half_eq_x_of_lam {q y : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hy : -1 ≤ y) :
    M_rel_half q y = x_of_lam q (Real.sqrt (lam_rel q y)) := by
  have hlam : 0 < lam_rel q y := lam_rel_pos hq0 hq1 y
  have hmu : 0 < Real.sqrt (lam_rel q y) := Real.sqrt_pos.mpr hlam
  have hs_pos : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq0
  have hs_lt : Real.sqrt q < 1 := by
    rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
    linarith
  have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
  have hR : 0 < R_rel q y := R_rel_pos (le_of_lt hq0) hq1 y
  have hRsq : (R_rel q y) ^ 2 = (1 - q) + q * y ^ 2 := R_rel_sq (le_of_lt hq0) (le_of_lt hq1) y
  have hx_nonneg : 0 ≤ x_of_lam q (Real.sqrt (lam_rel q y)) := by
    unfold x_of_lam
    apply div_nonneg _ (by positivity)
    rw [sub_nonneg]
    have hmul : (1 - Real.sqrt q) ≤ (1 + Real.sqrt q) * lam_rel q y := by
      unfold lam_rel
      have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
      field_simp [h1ps]
      have hdiff : (R_rel q y) ^ 2 - (1 - Real.sqrt q - Real.sqrt q * y) ^ 2 =
          2 * Real.sqrt q * (1 - Real.sqrt q) * (y + 1) := by
        nlinarith [hRsq, hqsq]
      have hnn : 0 ≤ 2 * Real.sqrt q * (1 - Real.sqrt q) * (y + 1) := by
        have : 0 ≤ y + 1 := by linarith
        have : 0 < 1 - Real.sqrt q := by linarith
        positivity
      nlinarith [hR, hdiff, hnn]
    have hmu_ne : Real.sqrt (lam_rel q y) ≠ 0 := ne_of_gt hmu
    have hmu_sq : Real.sqrt (lam_rel q y) * Real.sqrt (lam_rel q y) = lam_rel q y :=
      Real.mul_self_sqrt (le_of_lt hlam)
    have h1 : (1 - Real.sqrt q) * (Real.sqrt (lam_rel q y))⁻¹ ≤
        (1 + Real.sqrt q) * Real.sqrt (lam_rel q y) := by
      rw [mul_inv_le_iff₀ hmu]
      nlinarith [hmul, hmu_sq]
    exact h1
  unfold M_rel_half
  rw [← Real.sqrt_sq hx_nonneg]
  congr 1
  unfold x_of_lam
  have hmu_sq : (Real.sqrt (lam_rel q y)) ^ 2 = lam_rel q y := Real.sq_sqrt (le_of_lt hlam)
  have hmu_ne : Real.sqrt (lam_rel q y) ≠ 0 := ne_of_gt hmu
  have hlam_ne : lam_rel q y ≠ 0 := ne_of_gt hlam
  have hinv_sq : ((Real.sqrt (lam_rel q y))⁻¹) ^ 2 = (lam_rel q y)⁻¹ := by
    rw [inv_pow, hmu_sq]
  have hcross : Real.sqrt (lam_rel q y) * (Real.sqrt (lam_rel q y))⁻¹ = 1 :=
    mul_inv_cancel₀ hmu_ne
  have hsq_exp : ((1 + Real.sqrt q) * Real.sqrt (lam_rel q y) -
      (1 - Real.sqrt q) * (Real.sqrt (lam_rel q y))⁻¹) ^ 2 =
      (1 + Real.sqrt q) ^ 2 * lam_rel q y - 2 * (1 - q) +
        (1 - Real.sqrt q) ^ 2 * (lam_rel q y)⁻¹ := by
    have hstep : ((1 + Real.sqrt q) * Real.sqrt (lam_rel q y) -
        (1 - Real.sqrt q) * (Real.sqrt (lam_rel q y))⁻¹) ^ 2 =
        (1 + Real.sqrt q) ^ 2 * (Real.sqrt (lam_rel q y)) ^ 2 -
          2 * ((1 + Real.sqrt q) * (1 - Real.sqrt q)) *
            (Real.sqrt (lam_rel q y) * (Real.sqrt (lam_rel q y))⁻¹) +
          (1 - Real.sqrt q) ^ 2 * ((Real.sqrt (lam_rel q y))⁻¹) ^ 2 := by ring
    rw [hstep, hmu_sq, hcross, hinv_sq]
    nlinarith [hqsq]
  rw [div_pow, hsq_exp, lam_rel_inv hq0 hq1 y]
  unfold lam_rel
  have h1ms : 1 - Real.sqrt q ≠ 0 := by linarith
  have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
  have hq_ne : q ≠ 0 := ne_of_gt hq0
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt hs_pos
  have h4q : (2 * Real.sqrt q) ^ 2 = 4 * q := by nlinarith [hqsq]
  rw [h4q]
  field_simp [h1ms, h1ps, hq_ne, hs_ne]
  nlinarith [hqsq]

/-- **Exact Strip-2 Square-Root Theorem (`M_{-2, q}^{BC}(y, 1/2)`):**
For all `q ∈ (0, 1)` and `y ≥ -1`, `A_rel q (M_rel_half q y) (M_rel_half q y) = y`. -/
theorem A_rel_M_rel_half {q y : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hy : -1 ≤ y) :
    A_rel q (M_rel_half q y) (M_rel_half q y) = y := by
  apply lam_rel_inj hq0 hq1
  rw [lam_rel_A_rel hq0 hq1, M_rel_half_eq_x_of_lam hq0 hq1 hy]
  rw [lam_rel_x_of_lam hq0 hq1 (Real.sqrt_pos.mpr (lam_rel_pos hq0 hq1 y))]
  exact Real.mul_self_sqrt (le_of_lt (lam_rel_pos hq0 hq1 y))

/-- Exact Strip-2 light-cone power law `lam_rel q (M_rel_nat q a n) = (lam_rel q a) ^ n`. -/
theorem lam_rel_M_rel_nat {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) (n : ℕ) :
    lam_rel q (M_rel_nat q a n) = (lam_rel q a) ^ n := by
  unfold M_rel_nat
  exact lam_rel_x_of_lam hq0 hq1 (pow_pos (lam_rel_pos hq0 hq1 a) n)

/-- Step identity `M_rel_nat q a (n + 1) = A_rel q (M_rel_nat q a n) a`. -/
theorem M_rel_nat_succ {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) (n : ℕ) :
    M_rel_nat q a (n + 1) = A_rel q (M_rel_nat q a n) a := by
  apply lam_rel_inj hq0 hq1
  rw [lam_rel_M_rel_nat hq0 hq1, lam_rel_A_rel hq0 hq1, lam_rel_M_rel_nat hq0 hq1, pow_succ]

/-- **Chebyshev–Lucas Strip-2 Three-Term Recurrence (`sr_plane_forcing_and_relativistic_s2_5d.md`
Thm. I.2):** `M_{-2, q}^{BC}(a, n + 2) = 2 γ_q(a) M_{-2, q}^{BC}(a, n + 1) - M_{-2, q}^{BC}(a, n)`.
-/
theorem M_rel_nat_chebyshev_recurrence {q : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (a : ℝ) (n : ℕ) :
    M_rel_nat q a (n + 2) = 2 * gamma_rel q a * M_rel_nat q a (n + 1) - M_rel_nat q a n := by
  have hgam : 2 * gamma_rel q a = lam_rel q a + (lam_rel q a)⁻¹ := by
    unfold gamma_rel
    rw [lam_rel_inv hq0 hq1 a]
    unfold lam_rel
    have hs_lt : Real.sqrt q < 1 := by
      rw [Real.sqrt_lt' (by norm_num : (0 : ℝ) < 1)]
      linarith
    have h1ms : 1 - Real.sqrt q ≠ 0 := by linarith
    have h1ps : 1 + Real.sqrt q ≠ 0 := by positivity
    have h1mq : 1 - q ≠ 0 := by linarith
    have hqsq : (Real.sqrt q) ^ 2 = q := Real.sq_sqrt (le_of_lt hq0)
    set s := Real.sqrt q
    set Ra := R_rel q a
    field_simp [h1ms, h1ps, h1mq]
    rw [← hqsq]
    ring
  unfold M_rel_nat x_of_lam
  rw [hgam]
  have hlam : lam_rel q a ≠ 0 := ne_of_gt (lam_rel_pos hq0 hq1 a)
  have hs_ne : Real.sqrt q ≠ 0 := ne_of_gt (Real.sqrt_pos.mpr hq0)
  field_simp [hs_ne, hlam]
  ring

/-- Exact NSW Pell recurrence `a_{k+2} + a_k = 6 a_{k+1}`. -/
theorem pellNSW_recurrence (k : ℕ) :
    pellNSW (k + 2) + pellNSW k = 6 * pellNSW (k + 1) := by
  unfold pellNSW
  simp only [pellNSWPair]
  omega

/-- Exact negative-Pell identity `a_k² + 1 = 2 r_k²` for every `k : ℕ`. -/
theorem pellNSW_neg_pell (k : ℕ) :
    (pellNSW k) ^ 2 + 1 = 2 * (pellNSWR k) ^ 2 := by
  unfold pellNSW pellNSWR
  induction k with
  | zero => norm_num [pellNSWPair]
  | succ k ih =>
    simp only [pellNSWPair] at ih ⊢
    zify at ih ⊢
    nlinarith

/-- Exact `ℤ[√2]` power identity `a_k + r_k √2 = (1 + √2)^(2k + 1)`. -/
theorem pellNSW_sqrt2_power (k : ℕ) :
    (pellNSW k : ℝ) + (pellNSWR k : ℝ) * Real.sqrt 2 = (1 + Real.sqrt 2) ^ (2 * k + 1) := by
  unfold pellNSW pellNSWR
  induction k with
  | zero => simp [pellNSWPair]
  | succ k ih =>
    simp only [pellNSWPair, Nat.cast_add, Nat.cast_mul, Nat.cast_ofNat]
    have hpow : (1 + Real.sqrt 2) ^ (2 * (k + 1) + 1) =
        (1 + Real.sqrt 2) ^ (2 * k + 1) * (1 + Real.sqrt 2) ^ 2 := by
      rw [← pow_add, show 2 * (k + 1) + 1 = 2 * k + 1 + 2 by omega]
    rw [hpow, ← ih]
    have h2 : (Real.sqrt 2) ^ 2 = 2 := Real.sq_sqrt (by norm_num)
    linear_combination
      -(((pellNSWPair k).1 : ℝ) + 2 * ((pellNSWPair k).2 : ℝ) +
        ((pellNSWPair k).2 : ℝ) * Real.sqrt 2) * h2

/-- Exact radical simplification `R_rel (1/2) (pellNSW k) = pellNSWR k`. -/
theorem R_rel_pellNSW (k : ℕ) :
    R_rel (1 / 2) (pellNSW k : ℝ) = (pellNSWR k : ℝ) := by
  unfold R_rel
  have hnp : ((pellNSW k : ℝ)) ^ 2 + 1 = 2 * ((pellNSWR k : ℝ)) ^ 2 := by
    exact_mod_cast pellNSW_neg_pell k
  have harg : (1 - (1 / 2 : ℝ)) + (1 / 2) * (pellNSW k : ℝ) ^ 2 = ((pellNSWR k : ℝ)) ^ 2 := by
    linarith
  rw [harg, Real.sqrt_sq (Nat.cast_nonneg _)]

/-- **Exact Pell–NSW Light-Cone Power Law:**
`lam_rel (1/2) (pellNSW k) = (1 + √2)^(2 k)` for ALL `k : ℕ`. -/
theorem lam_rel_pellNSW (k : ℕ) :
    lam_rel (1 / 2) (pellNSW k : ℝ) = (1 + Real.sqrt 2) ^ (2 * k) := by
  unfold lam_rel
  rw [R_rel_pellNSW k]
  have h12 : Real.sqrt (1 / 2 : ℝ) = 1 / Real.sqrt 2 := by
    rw [Real.sqrt_div (by norm_num : (0 : ℝ) ≤ 1), Real.sqrt_one]
  rw [h12]
  have hs2 : Real.sqrt 2 ≠ 0 := by positivity
  have h1ps2 : 1 + Real.sqrt 2 ≠ 0 := by positivity
  have hden : 1 + 1 / Real.sqrt 2 ≠ 0 := by positivity
  have hpow : (pellNSW k : ℝ) + (pellNSWR k : ℝ) * Real.sqrt 2 =
      (1 + Real.sqrt 2) ^ (2 * k) * (1 + Real.sqrt 2) := by
    rw [pellNSW_sqrt2_power k, pow_succ]
  field_simp [hs2, hden]
  linarith [hpow]

/-- **Flagship Pell–NSW Integral Sub-Semigroup Law (Strip 1):**
`A_{-2, 1/2}^{BC}(a_j, a_k) = a_{j + k}` for ALL `j, k : ℕ`! -/
theorem A_rel_pellNSW (j k : ℕ) :
    A_rel (1 / 2) (pellNSW j : ℝ) (pellNSW k : ℝ) = (pellNSW (j + k) : ℝ) := by
  apply lam_rel_inj (by norm_num : (0 : ℝ) < 1 / 2) (by norm_num : (1 / 2 : ℝ) < 1)
  rw [lam_rel_A_rel (by norm_num) (by norm_num), lam_rel_pellNSW j, lam_rel_pellNSW k,
    lam_rel_pellNSW (j + k), ← pow_add]
  congr 1
  omega

/-- **Flagship Pell–NSW Integral Sub-Semigroup Law (Strip 2):**
`M_{-2, 1/2}^{BC}(a_k, n) = a_{n · k}` for ALL `k, n : ℕ`! -/
theorem M_rel_nat_pellNSW (k n : ℕ) :
    M_rel_nat (1 / 2) (pellNSW k : ℝ) n = (pellNSW (n * k) : ℝ) := by
  apply lam_rel_inj (by norm_num : (0 : ℝ) < 1 / 2) (by norm_num : (1 / 2 : ℝ) < 1)
  rw [lam_rel_M_rel_nat (by norm_num) (by norm_num), lam_rel_pellNSW k,
    lam_rel_pellNSW (n * k), ← pow_mul]
  congr 1
  ring

/-- **Certified Pell–NSW Height-2 Tetration Landmark:**
`T_{-2, 1/2}^{(2)}(7) = M_{-2, 1/2}^{BC}(7, 7) = a_7 = 275807 ∈ ℤ`. -/
theorem pellNSW_seven_tetration :
    M_rel_nat (1 / 2) 7 7 = 275807 := by
  have h1 : (7 : ℝ) = (pellNSW 1 : ℝ) := by norm_num [pellNSW, pellNSWPair]
  have h7 : (pellNSW 7 : ℝ) = 275807 := by norm_num [pellNSW, pellNSWPair]
  rw [h1, M_rel_nat_pellNSW 1 7, mul_one, h7]

/-! ## Section 2 — Strip-1 Concavity, Signed-Real 3-Hit Resolution,
    2D `(s, r)` Zero-Exception Collapse, & Tensor-Subrank Threshold -/

/-- **Exact Strip-1 First Derivative (via `HasDerivAt`):**
If `y(t) + t ln y(t) = S + t L` near `u > 0` with `y(u) > 0`, then
`y'(u) = y(u)(y(u) - S) / (u (u + y(u)))`. -/
theorem strip1_first_deriv {y : ℝ → ℝ} {u y' S L : ℝ}
    (hu : 0 < u) (hy : 0 < y u)
    (heq : ∀ᶠ t in nhds u, y t + t * Real.log (y t) = S + t * L)
    (hdy : HasDerivAt y y' u) :
    y' = y u * (y u - S) / (u * (u + y u)) := by
  have hlog : HasDerivAt (fun t => Real.log (y t)) (y' / y u) u :=
    hdy.log (ne_of_gt hy)
  have hlhs : HasDerivAt (fun t => y t + t * Real.log (y t))
      (y' + (1 * Real.log (y u) + u * (y' / y u))) u :=
    hdy.add ((hasDerivAt_id u).mul hlog)
  have hrhs : HasDerivAt (fun t => S + t * L) (0 + (1 * L + u * 0)) u :=
    (hasDerivAt_const u S).add ((hasDerivAt_id u).mul (hasDerivAt_const u L))
  have hd_eq : y' + (1 * Real.log (y u) + u * (y' / y u)) = 0 + (1 * L + u * 0) :=
    (hlhs.congr_of_eventuallyEq (Filter.EventuallyEq.symm heq)).unique hrhs
  have hu_eq : y u + u * Real.log (y u) = S + u * L := heq.self_of_nhds
  have hy_ne : y u ≠ 0 := ne_of_gt hy
  have hu_ne : u ≠ 0 := ne_of_gt hu
  have huy_ne : u + y u ≠ 0 := by linarith
  have hL : L - Real.log (y u) = (y u - S) / u := by
    field_simp [hu_ne]
    linarith
  have h1 : y' * (u + y u) / y u = (y u - S) / u := by
    have : y' * (u + y u) / y u = y' + u * (y' / y u) := by
      field_simp [hy_ne]
      ring
    linarith
  field_simp [hu_ne, huy_ne] at h1 ⊢
  nlinarith [h1, hy_ne]

/-- **Exact Strip-1 Second Derivative (`general_5d_transcendence_forcing_theory.md` Lem. I.1):**
If `y'(t) = y(t)(y(t) - S) / (t (t + y(t)))` near `u > 0` with `y(u) > 0`, then
`y''(u) = -(y(u)(y(u) - S)(y(u) + S + 2 u)) / (u (u + y(u))³)`. -/
theorem strip1_second_deriv {y y' : ℝ → ℝ} {u y'' S : ℝ}
    (hu : 0 < u) (hy : 0 < y u)
    (hy'eq : ∀ᶠ t in nhds u, y' t = y t * (y t - S) / (t * (t + y t)))
    (hdy : HasDerivAt y (y' u) u)
    (hdy' : HasDerivAt y' y'' u) :
    y'' = -(y u * (y u - S) * (y u + S + 2 * u)) / (u * (u + y u) ^ 3) := by
  have hu_ne : u ≠ 0 := ne_of_gt hu
  have huy_ne : u + y u ≠ 0 := by linarith
  have hden_ne : u * (u + y u) ≠ 0 := mul_ne_zero hu_ne huy_ne
  have hN : HasDerivAt (fun t => y t * (y t - S))
      (y' u * (y u - S) + y u * (y' u - 0)) u :=
    hdy.mul (hdy.sub (hasDerivAt_const u S))
  have hD : HasDerivAt (fun t => t * (t + y t))
      (1 * (u + y u) + u * (1 + y' u)) u :=
    (hasDerivAt_id u).mul ((hasDerivAt_id u).add hdy)
  have hQ := hN.div hD hden_ne
  have hval : y'' = ((y' u * (y u - S) + y u * (y' u - 0)) * (u * (u + y u)) -
      y u * (y u - S) * (1 * (u + y u) + u * (1 + y' u))) / (u * (u + y u)) ^ 2 :=
    (hdy'.congr_of_eventuallyEq (Filter.EventuallyEq.symm hy'eq)).unique hQ
  have hy'_at : y' u = y u * (y u - S) / (u * (u + y u)) := hy'eq.self_of_nhds
  rw [hval, hy'_at]
  field_simp [hu_ne, huy_ne]
  ring

/-- **Strict Global Concavity (Regime I):** For `u > 0`, `S ≥ 0`, and `y > S`, `y'' < 0`. -/
theorem strip1_strict_concave {u S y : ℝ} (hu : 0 < u) (hS : 0 ≤ S) (hyS : S < y) :
    -(y * (y - S) * (y + S + 2 * u)) / (u * (u + y) ^ 3) < 0 := by
  have hy : 0 < y := by linarith
  have h1 : 0 < y - S := by linarith
  have h2 : 0 < y + S + 2 * u := by linarith
  have hnum : 0 < y * (y - S) * (y + S + 2 * u) := by positivity
  have hden : 0 < u * (u + y) ^ 3 := by positivity
  rw [div_lt_iff₀ hden]
  linarith

/-- **Strict Global Convexity (Regime II):** For `u > 0` and `0 < y < S`, `y'' > 0`. -/
theorem strip1_strict_convex {u S y : ℝ} (hu : 0 < u) (hy : 0 < y) (hyS : y < S) :
    0 < -(y * (y - S) * (y + S + 2 * u)) / (u * (u + y) ^ 3) := by
  have h1 : 0 < S - y := by linarith
  have h2 : 0 < y + S + 2 * u := by linarith
  have hnum : 0 < y * (S - y) * (y + S + 2 * u) := by positivity
  have hden : 0 < u * (u + y) ^ 3 := by positivity
  rw [lt_div_iff₀ hden]
  nlinarith

/-- **Signed-Real Inflection Sign Criterion (`S < 0`):** For `u > 0, y > 0, S < 0`,
`y'' > 0 ↔ y + S + 2u < 0` and `y'' < 0 ↔ 0 < y + S + 2u`. -/
theorem strip1_signed_inflection_sign {u S y : ℝ} (hu : 0 < u) (hy : 0 < y) (hS : S < 0) :
    (0 < -(y * (y - S) * (y + S + 2 * u)) / (u * (u + y) ^ 3) ↔ y + S + 2 * u < 0) ∧
    (-(y * (y - S) * (y + S + 2 * u)) / (u * (u + y) ^ 3) < 0 ↔ 0 < y + S + 2 * u) := by
  have hden : 0 < u * (u + y) ^ 3 := by positivity
  have hfac : 0 < y * (y - S) := by
    have : 0 < y - S := by linarith
    positivity
  constructor
  · rw [lt_div_iff₀ hden, zero_mul]
    constructor
    · intro h; nlinarith
    · intro h; nlinarith
  · rw [div_lt_iff₀ hden, zero_mul]
    constructor
    · intro h; nlinarith
    · intro h; nlinarith

/-- **Universal `(a, b)`-Free Pure-Integer 3-Point Law (`pi_pi_epi_5d_tensor_bridge.md`
Eq. (1.6)):** At `u = (1/2, 1, 2)`, `exp(3 y₂ - 2 y₁ - y₃) = y₁ y₃² / y₂³`. -/
theorem strip1_pure_integer_three_point_law {y₁ y₂ y₃ P Q : ℝ}
    (hy₁ : 0 < y₁) (hy₂ : 0 < y₂) (hy₃ : 0 < y₃)
    (h1 : y₁ + (1 / 2 : ℝ) * Real.log y₁ = P + (1 / 2 : ℝ) * Q)
    (h2 : y₂ + 1 * Real.log y₂ = P + 1 * Q)
    (h3 : y₃ + 2 * Real.log y₃ = P + 2 * Q) :
    Real.exp (3 * y₂ - 2 * y₁ - y₃) = (y₁ * y₃ ^ 2) / y₂ ^ 3 := by
  have hlin : 3 * y₂ - 2 * y₁ - y₃ =
      Real.log y₁ + 2 * Real.log y₃ - 3 * Real.log y₂ := by
    linarith
  rw [hlin, Real.exp_sub, Real.exp_add]
  have h2e : Real.exp (2 * Real.log y₃) = y₃ ^ 2 := by
    rw [show (2 : ℝ) * Real.log y₃ = ((2 : ℕ) : ℝ) * Real.log y₃ by norm_num,
      Real.exp_nat_mul, Real.exp_log hy₃]
  have h3e : Real.exp (3 * Real.log y₂) = y₂ ^ 3 := by
    rw [show (3 : ℝ) * Real.log y₂ = ((3 : ℕ) : ℝ) * Real.log y₂ by norm_num,
      Real.exp_nat_mul, Real.exp_log hy₂]
  rw [Real.exp_log hy₁, h2e, h3e]

/-- **Exact Signed-Real `ℝ_{<0}²` 3-Hit Witness (`general_5d_transcendence_forcing_theory.md`
Thm. I.1(3)):** `(u, y) ∈ {(6, 1), (8, 2), (12, 4)}` all solve `y + u ln y = S + u L` with
`S = -2 - 24 ln 2 < 0`, `L = 1/2 + 4 ln 2`, AND `S² > 4 P` (`P = 16 e^{1/2}`), certifying a
genuine real negative pair `(a, b) ∈ ℝ_{<0}²`! -/
theorem signed_real_three_hit_witness :
    let S : ℝ := -2 - 24 * Real.log 2
    let L : ℝ := 1 / 2 + 4 * Real.log 2
    (1 + 6 * Real.log 1 = S + 6 * L) ∧
    (2 + 8 * Real.log 2 = S + 8 * L) ∧
    (4 + 12 * Real.log 4 = S + 12 * L) ∧
    S < 0 ∧
    4 * (16 * Real.exp (1 / 2)) < S ^ 2 := by
  dsimp only
  have hlog4 : Real.log 4 = 2 * Real.log 2 := by
    have : (4 : ℝ) = 2 ^ 2 := by norm_num
    rw [this, Real.log_pow]
    norm_num
  have hlog2_gt : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have he_lt : Real.exp 1 < (2.7182818286 : ℝ) := Real.exp_one_lt_d9
  have hehalf : Real.exp (1 / 2) < 2 := by
    have hsq : Real.exp (1 / 2) * Real.exp (1 / 2) = Real.exp 1 := by
      rw [← Real.exp_add]
      norm_num
    have hpos : 0 < Real.exp (1 / 2) := Real.exp_pos _
    nlinarith
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · rw [Real.log_one]; ring
  · ring
  · rw [hlog4]; ring
  · linarith
  · nlinarith

/-- **Exact Unique Inflection Sign Flip on the Signed-Real 3-Hit Witness:**
`y + S + 2u` is strictly negative at `(6, 1)` and `(8, 2)` (convex) and strictly positive at
`(12, 4)` (concave), bracketing the unique inflection point `u_infl ∈ (8, 12)`. -/
theorem signed_real_three_hit_inflection_flip :
    let S : ℝ := -2 - 24 * Real.log 2
    (1 + S + 2 * 6 < 0) ∧ (2 + S + 2 * 8 < 0) ∧ (0 < 4 + S + 2 * 12) := by
  dsimp only
  have hgt : (0.6931471803 : ℝ) < Real.log 2 := Real.log_two_gt_d9
  have hlt : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
  refine ⟨by linarith, by linarith, by linarith⟩

/-- **2D `(s, r)` Algebraic Elimination (Additive `s = 0` + Harmonic `s = -1`):**
If `a + b = u₀` and `a⁻¹ + b⁻¹ = uₘ₁⁻¹`, then both `a` and `b` are roots of
`t² - u₀ t + u₀ uₘ₁ = 0`. -/
theorem collapse_s0_sm1_harmonic {K : Type*} [Field K] {a b u₀ uₘ₁ : K}
    (ha : a ≠ 0) (hb : b ≠ 0) (hu : uₘ₁ ≠ 0)
    (h0 : a + b = u₀) (h1 : a⁻¹ + b⁻¹ = uₘ₁⁻¹) :
    a ^ 2 - u₀ * a + u₀ * uₘ₁ = 0 ∧ b ^ 2 - u₀ * b + u₀ * uₘ₁ = 0 := by
  have hprod : a * b = u₀ * uₘ₁ := by
    have h1' : (a + b) / (a * b) = 1 / uₘ₁ := by
      field_simp [ha, hb, hu] at h1 ⊢
      linear_combination h1
    rw [h0] at h1'
    have hab : a * b ≠ 0 := mul_ne_zero ha hb
    field_simp [hab, hu] at h1'
    exact h1'.symm
  constructor
  · linear_combination a * h0 - hprod
  · linear_combination b * h0 - hprod

/-- **2D `(s, r)` Zero-Exception Collapse on `s = -1` (Two Distinct Ranks `q₁ ≠ q₂`):**
If `A_{-1, q₁}(a, b) = u₁` and `A_{-1, q₂}(a, b) = u₂`, then `a` and `b` are both roots of an
explicit monic quadratic polynomial over `K(q₁, q₂, u₁, u₂)`. -/
theorem collapse_sm1_two_ranks {K : Type*} [Field K] {q₁ q₂ a b u₁ u₂ : K}
    (hq : q₁ ≠ q₂)
    (h1 : (1 - q₁) * (a + b - 1) + q₁ * (a * b) = u₁)
    (h2 : (1 - q₂) * (a + b - 1) + q₂ * (a * b) = u₂) :
    let P' : K := (u₁ - u₂) / (q₁ - q₂)
    let S : K := (u₁ - 1 - q₁ * P') + 2
    let P : K := P' + S - 1
    a ^ 2 - S * a + P = 0 ∧ b ^ 2 - S * b + P = 0 := by
  dsimp only
  have hq' : q₁ - q₂ ≠ 0 := sub_ne_zero.mpr hq
  have hP' : (a - 1) * (b - 1) = (u₁ - u₂) / (q₁ - q₂) := by
    have hsub : (q₁ - q₂) * ((a - 1) * (b - 1)) = u₁ - u₂ := by
      linear_combination h1 - h2
    exact eq_div_of_mul_eq hq' (by linear_combination hsub)
  have hS : a + b = (u₁ - 1 - q₁ * ((u₁ - u₂) / (q₁ - q₂))) + 2 := by
    linear_combination h1 - q₁ * hP'
  have hP : a * b = (u₁ - u₂) / (q₁ - q₂) + ((u₁ - 1 - q₁ * ((u₁ - u₂) / (q₁ - q₂))) + 2) - 1 := by
    linear_combination hP' + hS
  constructor
  · linear_combination a * hS - hP
  · linear_combination b * hS - hP

/-- **2D `(s, r)` Zero-Exception Collapse on `s = -2` (Two Distinct Ranks `q₁ ≠ q₂`):**
For `q₁ ≠ q₂ ∈ (0, 1)` with `u₁ = A_rel q₁ a b > -1` and `u₂ = A_rel q₂ a b > -1`,
`C_hyp q₁ u₁ ≠ C_hyp q₂ u₂`, and both `a²` and `b²` satisfy an explicit monic quadratic! -/
theorem collapse_sm2_two_ranks {q₁ q₂ a b : ℝ}
    (hq₁0 : 0 < q₁) (hq₁1 : q₁ < 1) (hq₂0 : 0 < q₂) (hq₂1 : q₂ < 1)
    (hne : q₁ ≠ q₂)
    (hu₁ : -1 < A_rel q₁ a b) (hu₂ : -1 < A_rel q₂ a b) :
    let C₁ := C_hyp q₁ (A_rel q₁ a b)
    let C₂ := C_hyp q₂ (A_rel q₂ a b)
    let D₁ := D_hyp q₁ (A_rel q₁ a b)
    let D₂ := D_hyp q₂ (A_rel q₂ a b)
    let P := (D₁ - D₂) / (2 * (C₁ - C₂))
    let S₂ := D₁ - 2 * C₁ * P
    C₁ ≠ C₂ ∧ (a ^ 2) ^ 2 - S₂ * (a ^ 2) + P ^ 2 = 0 ∧
      (b ^ 2) ^ 2 - S₂ * (b ^ 2) + P ^ 2 = 0 := by
  dsimp only
  have hh1 := A_rel_hyperbola hq₁0 hq₁1 a b
  have hh2 := A_rel_hyperbola hq₂0 hq₂1 a b
  have hC1 : 1 < C_hyp q₁ (A_rel q₁ a b) := C_hyp_gt_one hq₁0 hq₁1 hu₁
  have hD1 := D_hyp_eq_C_hyp_sq_sub_one hq₁0 hq₁1 (A_rel q₁ a b)
  have hD2 := D_hyp_eq_C_hyp_sq_sub_one hq₂0 hq₂1 (A_rel q₂ a b)
  have hCne : C_hyp q₁ (A_rel q₁ a b) ≠ C_hyp q₂ (A_rel q₂ a b) := by
    intro hCeq
    have hDeq : D_hyp q₁ (A_rel q₁ a b) = D_hyp q₂ (A_rel q₂ a b) := by
      rw [← hh1, ← hh2, hCeq]
    rw [hD1, hD2, hCeq] at hDeq
    have hpos : (C_hyp q₂ (A_rel q₂ a b)) ^ 2 - 1 ≠ 0 := by
      have : 1 < C_hyp q₂ (A_rel q₂ a b) := C_hyp_gt_one hq₂0 hq₂1 hu₂
      nlinarith
    have hq1_ne : q₁ ≠ 0 := ne_of_gt hq₁0
    have hq2_ne : q₂ ≠ 0 := ne_of_gt hq₂0
    field_simp [hq1_ne, hq2_ne] at hDeq
    exact hne (by linarith)
  have h2C : 2 * (C_hyp q₁ (A_rel q₁ a b) - C_hyp q₂ (A_rel q₂ a b)) ≠ 0 :=
    mul_ne_zero (by norm_num) (sub_ne_zero.mpr hCne)
  have hP : a * b = (D_hyp q₁ (A_rel q₁ a b) - D_hyp q₂ (A_rel q₂ a b)) /
      (2 * (C_hyp q₁ (A_rel q₁ a b) - C_hyp q₂ (A_rel q₂ a b))) := by
    apply eq_div_of_mul_eq h2C
    linarith [hh1, hh2]
  have hS₂ : a ^ 2 + b ^ 2 = D_hyp q₁ (A_rel q₁ a b) -
      2 * C_hyp q₁ (A_rel q₁ a b) * ((D_hyp q₁ (A_rel q₁ a b) - D_hyp q₂ (A_rel q₂ a b)) /
        (2 * (C_hyp q₁ (A_rel q₁ a b) - C_hyp q₂ (A_rel q₂ a b)))) := by
    nlinarith [hh1, hP]
  refine ⟨hCne, ?_, ?_⟩
  · rw [← hS₂, ← hP]; ring
  · rw [← hS₂, ← hP]; ring

/-- **2D `(s, r)` Cross-Slice Elimination `(s = -1, s = -2)`:**
If `A_{-1, q₁}(a, b) = u₁` (`q₁ ≠ 0`) and `a² + 2 C₂ a b + b² = D₂`, then `S = a + b` satisfies an
explicit quadratic with nonzero leading coefficient `q₁`. -/
theorem collapse_sm1_sm2 {K : Type*} [Field K] {q₁ a b u₁ C₂ D₂ : K}
    (hq₁ : q₁ ≠ 0)
    (h1 : (1 - q₁) * (a + b - 1) + q₁ * (a * b) = u₁)
    (h2 : a ^ 2 + 2 * C₂ * a * b + b ^ 2 = D₂) :
    q₁ * (a + b) ^ 2 - 2 * (C₂ - 1) * (1 - q₁) * (a + b) +
      (2 * (C₂ - 1) * (u₁ + 1 - q₁) - q₁ * D₂) = 0 := by
  have hP : q₁ * (a * b) = u₁ - (1 - q₁) * (a + b - 1) := by linear_combination h1
  have h2' : (a + b) ^ 2 + 2 * (C₂ - 1) * (a * b) = D₂ := by linear_combination h2
  have _ := hq₁
  linear_combination q₁ * h2' - 2 * (C₂ - 1) * hP

/-- **2D `(s, r)` Cross-Slice Elimination `(s = 0, q = 1/2)` vs. `a + b = u₀`:**
If `√a + √b = c` (`a, b ≥ 0`) and `a + b = u₀`, then `a` and `b` satisfy an explicit monic
quadratic over `ℚ(c, u₀)`. -/
theorem collapse_s0_sm1_half {a b c u₀ : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (h0 : Real.sqrt a + Real.sqrt b = c) (h1 : a + b = u₀) :
    let P := ((c ^ 2 - u₀) / 2) ^ 2
    a ^ 2 - u₀ * a + P = 0 ∧ b ^ 2 - u₀ * b + P = 0 := by
  dsimp only
  have hsqa : (Real.sqrt a) ^ 2 = a := Real.sq_sqrt ha
  have hsqb : (Real.sqrt b) ^ 2 = b := Real.sq_sqrt hb
  have hcross : 2 * (Real.sqrt a * Real.sqrt b) = c ^ 2 - u₀ := by
    have h := congrArg (fun t => t ^ 2) h0
    nlinarith [h, hsqa, hsqb, h1]
  have hab : a * b = ((c ^ 2 - u₀) / 2) ^ 2 := by
    have hmul : (Real.sqrt a * Real.sqrt b) ^ 2 = a * b := by
      rw [mul_pow, hsqa, hsqb]
    nlinarith [hcross, hmul]
  constructor <;> nlinarith [h1, hab]

/-- **2D `(s, r)` Cross-Slice Elimination `(s = 0, q = 1/2)` vs. `s = -2`:**
If `√a + √b = c` (`a, b ≥ 0`) and `a² + 2 C a b + b² = D` (`1 < C`), then `p = √(a b)` satisfies
an explicit quadratic with strictly positive leading coefficient `2(C + 1) > 4`. -/
theorem collapse_s0_sm2_half {a b c C D : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b) (hC : 1 < C)
    (h0 : Real.sqrt a + Real.sqrt b = c) (h2 : a ^ 2 + 2 * C * a * b + b ^ 2 = D) :
    let p := Real.sqrt (a * b)
    4 < 2 * (C + 1) ∧ 2 * (C + 1) * p ^ 2 - 4 * c ^ 2 * p + (c ^ 4 - D) = 0 := by
  dsimp only
  have hp : Real.sqrt (a * b) = Real.sqrt a * Real.sqrt b := Real.sqrt_mul ha b
  have hsqa : (Real.sqrt a) ^ 2 = a := Real.sq_sqrt ha
  have hsqb : (Real.sqrt b) ^ 2 = b := Real.sq_sqrt hb
  have hsum : a + b = c ^ 2 - 2 * Real.sqrt (a * b) := by
    have h := congrArg (fun t => t ^ 2) h0
    nlinarith [h, hp, hsqa, hsqb]
  have hpsq : (Real.sqrt (a * b)) ^ 2 = a * b := Real.sq_sqrt (mul_nonneg ha hb)
  refine ⟨by linarith, ?_⟩
  nlinarith [h2, hsum, hpsq]

/-- **Canonical Strip-1 `(e, e)` Case III-log Slope Bound
(`general_5d_transcendence_forcing_theory.md` Thm. I.1):**
For `u > 0` and `y > 2e`, `y'(u) < 1 - ln 2 < 2 = ln(e²)`. -/
theorem ee_canonical_slope_bound {u y : ℝ} (hu : 0 < u) (hy : 2 * Real.exp 1 < y) :
    y * (2 - Real.log y) / (y + u) < 1 - Real.log 2 ∧ 1 - Real.log 2 < 2 := by
  have he : 0 < Real.exp 1 := Real.exp_pos 1
  have h2e : 0 < 2 * Real.exp 1 := by positivity
  have hy_pos : 0 < y := by linarith
  have hyu : 0 < y + u := by linarith
  have hlog2e : Real.log (2 * Real.exp 1) = Real.log 2 + 1 := by
    rw [Real.log_mul (by norm_num) (ne_of_gt he), Real.log_exp]
  have hlogy : Real.log 2 + 1 < Real.log y := by
    rw [← hlog2e]
    exact Real.log_lt_log h2e hy
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have h2m : 2 - Real.log y < 1 - Real.log 2 := by linarith
  have h1m_pos : 0 < 1 - Real.log 2 := by
    have hlt : Real.log 2 < (0.6931471808 : ℝ) := Real.log_two_lt_d9
    linarith
  constructor
  · rw [div_lt_iff₀ hyu]
    nlinarith
  · linarith

/-- **Box–Cox Strip-1 `(e, e)` Case III-log Slope Bound
(`sr_plane_forcing_and_relativistic_s2_5d.md` Thm. II.1(4)):**
For `u > 0` and `y > 2e - 1`, `y'(u) < 2 - ln(2e - 1) < 2`. -/
theorem ee_boxcox_slope_bound {u y : ℝ} (hu : 0 < u) (hy : 2 * Real.exp 1 - 1 < y) :
    y * (2 - Real.log y) / (y + u) < 2 - Real.log (2 * Real.exp 1 - 1) ∧
      2 - Real.log (2 * Real.exp 1 - 1) < 2 := by
  have he_gt : (2.7182818283 : ℝ) < Real.exp 1 := Real.exp_one_gt_d9
  have h2em1 : 1 < 2 * Real.exp 1 - 1 := by linarith
  have h2em1_pos : 0 < 2 * Real.exp 1 - 1 := by linarith
  have hy_pos : 0 < y := by linarith
  have hyu : 0 < y + u := by linarith
  have hlog_pos : 0 < Real.log (2 * Real.exp 1 - 1) := Real.log_pos h2em1
  have hlogy : Real.log (2 * Real.exp 1 - 1) < Real.log y := Real.log_lt_log h2em1_pos hy
  have h2m_pos : 0 < 2 - Real.log (2 * Real.exp 1 - 1) := by
    have he_lt : Real.exp 1 < (2.7182818286 : ℝ) := Real.exp_one_lt_d9
    have hlt : 2 * Real.exp 1 - 1 < Real.exp 2 := by
      have : Real.exp 2 = Real.exp 1 * Real.exp 1 := by
        rw [← Real.exp_add]; norm_num
      nlinarith
    have hlog_lt : Real.log (2 * Real.exp 1 - 1) < 2 := by
      have := Real.log_lt_log h2em1_pos hlt
      rwa [Real.log_exp] at this
    linarith
  constructor
  · rw [div_lt_iff₀ hyu]
    nlinarith
  · linarith

/-- Compressed-jet / 4-parameter universal transcendence barrier
`Θ_max(α, β, δ, d_tr) = (α + 1) / ((β + δ)(d_tr + 1))`. -/
noncomputable def thetaMax (alpha beta delta d_tr : ℝ) : ℝ :=
  (alpha + 1) / ((beta + delta) * (d_tr + 1))

/-- Kronecker / Schur / Plethysm `k`-fold multi-jet barrier on Möbius-II:
`Θ_max^{Kron}(k) = (3k + 1) / (3(k + 1))`. -/
noncomputable def thetaMaxKron (k : ℕ) : ℝ :=
  (3 * (k : ℝ) + 1) / (3 * ((k : ℝ) + 1))

/-- **Schur/Plethysm Tensor Conservation Wall (`pi_pi_epi_5d_tensor_bridge.md` Thm. II.1):**
`Θ_max^{Kron}(k) < 1` strictly for every tensor order `k : ℕ`. -/
theorem thetaMaxKron_lt_one (k : ℕ) : thetaMaxKron k < 1 := by
  unfold thetaMaxKron
  have hden : (0 : ℝ) < 3 * ((k : ℝ) + 1) := by positivity
  rw [div_lt_one hden]
  linarith

/-- **Exact Tensor-Subrank Threshold (`pi_pi_tier2_routes_and_5d_transcendence.md` Thm. IV.2 &
`pi_pi_epi_5d_tensor_bridge.md` Thm. II.2):** On Möbius-II (`δ = 1, d_tr = 2`),
`Θ_max(α, β, 1, 2) > 1 ↔ α > 3 β + 2`. -/
theorem tensor_subrank_threshold_mobius {alpha beta : ℝ} (hbeta : 0 < beta + 1) :
    1 < thetaMax alpha beta 1 2 ↔ 3 * beta + 2 < alpha := by
  unfold thetaMax
  have hden : 0 < (beta + 1) * (2 + 1) := by linarith
  rw [one_lt_div hden]
  constructor <;> intro h <;> linarith

/-- **Multi-Constant Coupling Penalty Theorem (`pi_pi_epi_5d_tensor_bridge.md` Thm. III.2):**
Adjoining `k > 0` coupled functions/constants sends `(m, d_tr) ↦ (m + k, d_tr + k)` and strictly
decreases `Θ_max` whenever `d_tr < m`. -/
theorem multiConstant_coupling_penalty {m r d_tr k : ℝ}
    (hr : 0 ≤ r) (hd : 0 ≤ d_tr) (hk : 0 < k) (hm : d_tr < m) :
    thetaMax (m + k) r 1 (d_tr + k) < thetaMax m r 1 d_tr := by
  unfold thetaMax
  have h1 : 0 < (r + 1) * (d_tr + k + 1) := by positivity
  have h2 : 0 < (r + 1) * (d_tr + 1) := by positivity
  rw [div_lt_div_iff₀ h1 h2]
  have hdiff : (m + 1) * ((r + 1) * (d_tr + k + 1)) -
      (m + k + 1) * ((r + 1) * (d_tr + 1)) = (r + 1) * k * (m - d_tr) := by ring
  have hpos : 0 < (r + 1) * k * (m - d_tr) := by
    have : 0 < m - d_tr := by linarith
    have : 0 < r + 1 := by linarith
    positivity
  linarith

/-! ## Section 3 — Non-Archimedean Three-World Ceiling Algebra (`ℂ_p`, `ℂ_∞`, & `Ê(ℂ_p)`) -/

/-- Explicit 3-point collinearity determinant `β₀ = (u₃ - u₂)y₁ + (u₁ - u₃)y₂ + (u₂ - u₁)y₃`. -/
def beta0 {R : Type*} [CommRing R] (u₁ u₂ u₃ y₁ y₂ y₃ : R) : R :=
  (u₃ - u₂) * y₁ + (u₁ - u₃) * y₂ + (u₂ - u₁) * y₃

/-- **Double-Collinearity `3 × 3` Determinant Splitting (`nonarchimedean_three_world_ceiling_5d.md`
Lem. 1.1):** Splitting `det [[1, u_j, y_j + u_j l_j]]` into its algebraic collinearity part
`β₀` plus its linear-form-in-logs part. -/
theorem double_collinearity_det_split {R : Type*} [CommRing R]
    (u₁ u₂ u₃ y₁ y₂ y₃ l₁ l₂ l₃ : R) :
    Matrix.det !![(1 : R), u₁, y₁ + u₁ * l₁;
                  1, u₂, y₂ + u₂ * l₂;
                  1, u₃, y₃ + u₃ * l₃] =
      beta0 u₁ u₂ u₃ y₁ y₂ y₃ +
      ((u₃ - u₂) * (u₁ * l₁) + (u₁ - u₃) * (u₂ * l₂) + (u₂ - u₁) * (u₃ * l₃)) := by
  simp [Matrix.det_fin_three, beta0]
  ring

/-- **Collinearity Characterization:** For `u₁ ≠ u₂` in any field `K`,
`beta0 u₁ u₂ u₃ y₁ y₂ y₃ = 0` iff `(u_j, y_j)` lie on a common affine line `y = A + B u`. -/
theorem collinear_iff_beta0_eq_zero {K : Type*} [Field K] {u₁ u₂ u₃ y₁ y₂ y₃ : K}
    (hu : u₁ ≠ u₂) :
    beta0 u₁ u₂ u₃ y₁ y₂ y₃ = 0 ↔
      ∃ A B : K, y₁ = A + B * u₁ ∧ y₂ = A + B * u₂ ∧ y₃ = A + B * u₃ := by
  unfold beta0
  constructor
  · intro h
    have hne : u₂ - u₁ ≠ 0 := sub_ne_zero.mpr hu.symm
    refine ⟨(u₂ * y₁ - u₁ * y₂) / (u₂ - u₁), (y₂ - y₁) / (u₂ - u₁), ?_, ?_, ?_⟩
    · field_simp [hne]; ring
    · field_simp [hne]; ring
    · field_simp [hne]; linear_combination h
  · rintro ⟨A, B, h1, h2, h3⟩
    rw [h1, h2, h3]
    ring

/-- **Rank-1 Multiplicative Collapse Coefficient Identity
(`nonarchimedean_three_world_ceiling_5d.md` Lem. 1.1(2)):**
The two rational log-interpolation weights sum identically to `1`. -/
theorem rank1_coeff_sum_eq_one {K : Type*} [Field K] {u₁ u₂ uj : K}
    (h12 : u₂ ≠ u₁) (huj : uj ≠ 0) :
    (u₁ * (u₂ - uj)) / (uj * (u₂ - u₁)) + (u₂ * (uj - u₁)) / (uj * (u₂ - u₁)) = 1 := by
  have hne : u₂ - u₁ ≠ 0 := sub_ne_zero.mpr h12
  field_simp [hne, huj]
  ring

/-- **Exact Universal Strassmann Syzygy Law
(`nonarchimedean_three_world_ceiling_5d.md` Eq. (1.5)):**
`a₂ = 1 - λ/2` and `a₃ = -(1/2 - λ/3)` satisfy `3 a₃ + 2 a₂ = 1/2` identically for ALL `λ`! -/
theorem strassmann_syzygy {K : Type*} [Field K] [CharZero K] (lam : K) :
    3 * (-(1 / 2 - lam / 3)) + 2 * (1 - lam / 2) = 1 / 2 := by
  ring

/-- **Unramified `p`-Adic Strassmann Dominance (`p ≥ 5, n ≥ 4`):**
For every `p ≥ 5` and every `n ≥ 4`, BOTH `n - v_p(n) ≥ 4` AND `n - v_p(n - 1) ≥ 4`,
strictly beating `min(v_p(a₂) + 2, v_p(a₃) + 3) ≤ 3`! -/
theorem padic_unramified_strassmann_dominance {p n : ℕ} (hp : 5 ≤ p) (hn : 4 ≤ n) :
    4 ≤ n - padicValNat p n ∧ 4 ≤ n - padicValNat p (n - 1) := by
  constructor
  · by_cases h4 : n = 4
    · subst h4
      have hndvd : ¬ p ∣ 4 := by
        intro hd
        have : p ≤ 4 := Nat.le_of_dvd (by norm_num) hd
        omega
      rw [padicValNat.eq_zero_of_not_dvd hndvd]
    · have h5 : 5 ≤ n := by omega
      set k := padicValNat p n
      have hpow : 5 ^ k ≤ n :=
        le_trans (Nat.pow_le_pow_left hp k) (Nat.le_of_dvd (by omega) pow_padicValNat_dvd)
      rcases k with _ | _ | k'
      · omega
      · omega
      · have hlin : (k' + 2) + 4 ≤ 5 ^ (k' + 2) := by
          induction k' with
          | zero => norm_num
          | succ j ih =>
            have : 5 ^ (j + 1 + 2) = 5 * 5 ^ (j + 2) := by ring
            omega
        have hpow2 : 5 ^ (k' + 2) ≤ n := hpow
        omega
  · set k := padicValNat p (n - 1)
    have hpow : 5 ^ k ≤ n - 1 :=
      le_trans (Nat.pow_le_pow_left hp k) (Nat.le_of_dvd (by omega) pow_padicValNat_dvd)
    rcases k with _ | _ | k'
    · omega
    · have : 5 ≤ n - 1 := by simpa using hpow
      omega
    · have hlin : (k' + 2) + 4 ≤ 5 ^ (k' + 2) := by
        induction k' with
        | zero => norm_num
        | succ j ih =>
          have : 5 ^ (j + 1 + 2) = 5 * 5 ^ (j + 2) := by ring
          omega
      have hpow2 : 5 ^ (k' + 2) ≤ n - 1 := hpow
      omega

/-- **Universal Prime-by-Prime 3-Hit Double-Collinearity Family (`Theorem 1.1(2)`):**
For ANY `m ≠ 0` and ANY `d₁`, the triple `y = (1, 1 + m, (1 + m)²)` and
`u = ((2 + m)/m · d₁, u₁ + d₁, u₂ + (1 + m) d₁)` satisfies BOTH algebraic collinearity AND
multiplicative-weight collinearity identically! -/
theorem padic_universal_three_hit_family {K : Type*} [Field K] {m d₁ : K} (hm : m ≠ 0) :
    let u₁ := (2 + m) / m * d₁
    let u₂ := u₁ + d₁
    let u₃ := u₂ + (1 + m) * d₁
    beta0 u₁ u₂ u₃ 1 (1 + m) ((1 + m) ^ 2) = 0 ∧
    beta0 u₁ u₂ u₃ (u₁ * 0) (u₂ * 1) (u₃ * 2) = 0 := by
  dsimp only
  unfold beta0
  constructor <;> (field_simp [hm]; ring)

/-- **Certified Universal 3-Hit Double-Collinearity Witnesses for `p = 2, 3, 5, 7`:**
All four prime witnesses from `nonarchimedean_three_world_ceiling_5d.md` Theorem 1.1(2)
satisfy exact double collinearity over `ℚ`. -/
theorem padic_three_hit_witness_p2_p3_p5_p7 :
    (beta0 (5 : ℚ) 9 45 1 9 81 = 0 ∧ beta0 (5 : ℚ) 9 45 0 9 90 = 0) ∧
    (beta0 (11 : ℚ) 20 110 1 10 100 = 0 ∧ beta0 (11 : ℚ) 20 110 0 20 220 = 0) ∧
    (beta0 (9 : ℚ) (52 / 3) 234 1 26 676 = 0 ∧
      beta0 (9 : ℚ) (52 / 3) 234 0 (52 / 3) 468 = 0) ∧
    (beta0 (51 / 5 : ℚ) 20 510 1 50 2500 = 0 ∧
      beta0 (51 / 5 : ℚ) 20 510 0 20 1020 = 0) := by
  unfold beta0
  norm_num

/-- **THE GOLDEN-RATIO 5-HIT WITNESS ALGEBRAIC THEOREM (Over ANY `CommRing R`!):**
For EVERY commutative ring `R` and EVERY root `x : R` of `x² + 3x + 1 = 0`, setting
`y_k = x^k` and `u_k = 2(x^k + x^3)` for ALL FIVE exponents `k ∈ {0, 1, 3, 5, 6}` satisfies:
1. Exact output collinearity `2 y_k + 2 x³ = u_k`;
2. Exact multiplicative-weight collinearity `5 (u_k · k) = (-432 x - 168) + (-12 x - 3) u_k`! -/
theorem golden_ratio_five_hit_ring {R : Type*} [CommRing R] {x : R}
    (hx : x ^ 2 + 3 * x + 1 = 0) :
    ∀ k ∈ ([0, 1, 3, 5, 6] : List ℕ),
      let yk : R := x ^ k
      let uk : R := 2 * (x ^ k + x ^ 3)
      2 * yk + 2 * x ^ 3 = uk ∧
      5 * (uk * (k : R)) = (-432 * x - 168) + (-12 * x - 3) * uk := by
  intro k hk
  have hx2 : x ^ 2 = -3 * x - 1 := by linear_combination hx
  have hx3 : x ^ 3 = 8 * x + 3 := by
    have : x ^ 3 = x * x ^ 2 := by ring
    rw [this, hx2]
    linear_combination -3 * hx
  have hx4 : x ^ 4 = -21 * x - 8 := by
    have : x ^ 4 = x * x ^ 3 := by ring
    rw [this, hx3]
    linear_combination 8 * hx
  have hx5 : x ^ 5 = 55 * x + 21 := by
    have : x ^ 5 = x * x ^ 4 := by ring
    rw [this, hx4]
    linear_combination -21 * hx
  have hx6 : x ^ 6 = -144 * x - 55 := by
    have : x ^ 6 = x * x ^ 5 := by ring
    rw [this, hx5]
    linear_combination 55 * hx
  simp only [List.mem_cons, List.not_mem_nil, or_false] at hk
  rcases hk with rfl | rfl | rfl | rfl | rfl
  · refine ⟨by ring, ?_⟩
    simp only [pow_zero, Nat.cast_zero]
    rw [hx3]
    linear_combination 192 * hx
  · refine ⟨by ring, ?_⟩
    simp only [pow_one, Nat.cast_one]
    rw [hx3]
    linear_combination 216 * hx
  · refine ⟨by ring, ?_⟩
    simp only [Nat.cast_ofNat]
    rw [hx3]
    linear_combination 384 * hx
  · refine ⟨by ring, ?_⟩
    simp only [Nat.cast_ofNat]
    rw [hx5, hx3]
    linear_combination 1512 * hx
  · refine ⟨by ring, ?_⟩
    simp only [Nat.cast_ofNat]
    rw [hx6, hx3]
    linear_combination -3264 * hx

/-- **Golden-Ratio 5-Hit Real & Strip-1 Instantiation (`nonarchimedean_three_world_ceiling_5d.md`
Thm. 1.2(2)):** At `x = (-3 + √5)/2`, ALL FIVE points `(u_k, y_k)` (`k ∈ {0, 1, 3, 5, 6}`)
satisfy `y_k = u_k/2 - x³`, `u_k · k = 2(48 - 108√5/5) + (3 - 6√5/5) u_k`, AND the exact
Strip-1 equation `y_k + u_k · (k · Lx) = S + u_k · L` for EVERY base logarithm `Lx : ℝ`! -/
theorem golden_ratio_five_hit_real (Lx : ℝ) :
    let x : ℝ := (-3 + Real.sqrt 5) / 2
    let C₀ : ℝ := 48 - 108 * Real.sqrt 5 / 5
    let D₀ : ℝ := 3 - 6 * Real.sqrt 5 / 5
    let S : ℝ := -x ^ 3 + 2 * C₀ * Lx
    let L : ℝ := 1 / 2 + D₀ * Lx
    x ^ 2 + 3 * x + 1 = 0 ∧
    ∀ k ∈ ([0, 1, 3, 5, 6] : List ℕ),
      let yk : ℝ := x ^ k
      let uk : ℝ := 2 * (x ^ k + x ^ 3)
      yk = uk / 2 - x ^ 3 ∧
      uk * (k : ℝ) = 2 * C₀ + D₀ * uk ∧
      yk + uk * ((k : ℝ) * Lx) = S + uk * L := by
  have h5 : (Real.sqrt 5) ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hx : ((-3 + Real.sqrt 5) / 2) ^ 2 + 3 * ((-3 + Real.sqrt 5) / 2) + 1 = 0 := by
    nlinarith [h5]
  refine ⟨hx, fun k hk => ?_⟩
  obtain ⟨hlin, hmult⟩ := golden_ratio_five_hit_ring hx k hk
  dsimp only at hlin hmult ⊢
  have hC : (-432 * ((-3 + Real.sqrt 5) / 2) - 168) / 5 = 2 * (48 - 108 * Real.sqrt 5 / 5) := by
    ring
  have hD : (-12 * ((-3 + Real.sqrt 5) / 2) - 3) / 5 = 3 - 6 * Real.sqrt 5 / 5 := by ring
  have huk : 2 * (((-3 + Real.sqrt 5) / 2) ^ k + ((-3 + Real.sqrt 5) / 2) ^ 3) * (k : ℝ) =
      2 * (48 - 108 * Real.sqrt 5 / 5) +
        (3 - 6 * Real.sqrt 5 / 5) *
          (2 * (((-3 + Real.sqrt 5) / 2) ^ k + ((-3 + Real.sqrt 5) / 2) ^ 3)) := by
    linarith [hmult, hC, hD]
  refine ⟨by linarith, huk, ?_⟩
  linear_combination (1 / 2 : ℝ) * hlin + Lx * huk

/-- **Every Triple From the Golden-Ratio 5-Hit Witness Has Zero `3 × 3` Strip-1 Determinant:** -/
theorem golden_ratio_five_hit_det_zero {R : Type*} [CommRing R] {x : R}
    (hx : x ^ 2 + 3 * x + 1 = 0) (Lx : R)
    {i j k : ℕ}
    (hi : i ∈ ([0, 1, 3, 5, 6] : List ℕ))
    (hj : j ∈ ([0, 1, 3, 5, 6] : List ℕ))
    (hk : k ∈ ([0, 1, 3, 5, 6] : List ℕ)) :
    let u : ℕ → R := fun m => 2 * (x ^ m + x ^ 3)
    let y : ℕ → R := fun m => x ^ m
    5 * Matrix.det !![(1 : R), u i, y i + u i * ((i : R) * Lx);
                      1, u j, y j + u j * ((j : R) * Lx);
                      1, u k, y k + u k * ((k : R) * Lx)] = 0 := by
  simp only []
  rw [double_collinearity_det_split]
  obtain ⟨hi1, hi2⟩ := golden_ratio_five_hit_ring hx i hi
  obtain ⟨hj1, hj2⟩ := golden_ratio_five_hit_ring hx j hj
  obtain ⟨hk1, hk2⟩ := golden_ratio_five_hit_ring hx k hk
  unfold beta0
  have h0 : (2 * (x ^ k + x ^ 3) - 2 * (x ^ j + x ^ 3)) * x ^ i +
      (2 * (x ^ i + x ^ 3) - 2 * (x ^ k + x ^ 3)) * x ^ j +
      (2 * (x ^ j + x ^ 3) - 2 * (x ^ i + x ^ 3)) * x ^ k = 0 := by ring
  rw [h0, zero_add]
  have h5m : 5 * ((2 * (x ^ k + x ^ 3) - 2 * (x ^ j + x ^ 3)) *
        (2 * (x ^ i + x ^ 3) * ((i : R) * Lx)) +
      (2 * (x ^ i + x ^ 3) - 2 * (x ^ k + x ^ 3)) *
        (2 * (x ^ j + x ^ 3) * ((j : R) * Lx)) +
      (2 * (x ^ j + x ^ 3) - 2 * (x ^ i + x ^ 3)) *
        (2 * (x ^ k + x ^ 3) * ((k : R) * Lx))) =
      ((2 * (x ^ k + x ^ 3) - 2 * (x ^ j + x ^ 3)) *
          (5 * (2 * (x ^ i + x ^ 3) * (i : R))) +
        (2 * (x ^ i + x ^ 3) - 2 * (x ^ k + x ^ 3)) *
          (5 * (2 * (x ^ j + x ^ 3) * (j : R))) +
        (2 * (x ^ j + x ^ 3) - 2 * (x ^ i + x ^ 3)) *
          (5 * (2 * (x ^ k + x ^ 3) * (k : R)))) * Lx := by ring
  rw [h5m, hi2, hj2, hk2]
  ring

/-- Formal-group invariant-differential central binomial coefficient `c_{4k+1} = (-1)^k C(2k, k)`
on the lemniscatic CM curve `E₁ : Y² = X³ - X`. -/
def c_E1 (k : ℕ) : ℤ :=
  (-1) ^ k * (Nat.choose (2 * k) k : ℤ)

/-- First five formal-group coefficients on `E₁`: `c₁ = 1, c₅ = -2, c₉ = 6, c₁₃ = -20, c₁₇ = 70`. -/
theorem formal_group_E1_central_binomial_values :
    c_E1 0 = 1 ∧ c_E1 1 = -2 ∧ c_E1 2 = 6 ∧ c_E1 3 = -20 ∧ c_E1 4 = 70 := by
  unfold c_E1
  decide

/-- Auxiliary binomial absorption identity `(n + 1) C(n, k) = (k + 1) C(n + 1, k + 1)`. -/
private theorem succ_mul_choose_eq' (n k : ℕ) :
    (n + 1) * Nat.choose n k = (k + 1) * Nat.choose (n + 1) (k + 1) := by
  induction n generalizing k with
  | zero =>
    cases k with
    | zero => simp
    | succ k =>
      simp only [Nat.choose_zero_succ, mul_zero]
      rw [Nat.choose_eq_zero_of_lt (by omega : 1 < k + 1 + 1), mul_zero]
  | succ n ih =>
    cases k with
    | zero => simp
    | succ k =>
      have hpas : Nat.choose (n + 1) (k + 1) = Nat.choose n k + Nat.choose n (k + 1) :=
        Nat.choose_succ_succ n k
      have h1 := ih k
      have h2 := ih (k + 1)
      rw [Nat.choose_succ_succ (n + 1) (k + 1)]
      calc
        (n + 1 + 1) * Nat.choose (n + 1) (k + 1)
            = (n + 1) * Nat.choose (n + 1) (k + 1) + Nat.choose (n + 1) (k + 1) := by ring
        _ = (n + 1) * (Nat.choose n k + Nat.choose n (k + 1)) +
              Nat.choose (n + 1) (k + 1) := by rw [hpas]
        _ = (n + 1) * Nat.choose n k + (n + 1) * Nat.choose n (k + 1) +
              Nat.choose (n + 1) (k + 1) := by ring
        _ = (k + 1) * Nat.choose (n + 1) (k + 1) +
              (k + 1 + 1) * Nat.choose (n + 1) (k + 1 + 1) +
              Nat.choose (n + 1) (k + 1) := by rw [h1, h2]
        _ = (k + 1 + 1) * (Nat.choose (n + 1) (k + 1) +
              Nat.choose (n + 1) (k + 1 + 1)) := by ring

/-- **Exact Central Binomial Recurrence for `E₁` Formal Group:**
`(k + 1) c_{4(k+1)+1} = -2 (2k + 1) c_{4k+1}` for all `k : ℕ`. -/
theorem formal_group_E1_central_binomial_rec (k : ℕ) :
    ((k : ℤ) + 1) * c_E1 (k + 1) = -2 * (2 * (k : ℤ) + 1) * c_E1 k := by
  unfold c_E1
  have hnat : (k + 1) * Nat.choose (2 * (k + 1)) (k + 1) =
      2 * (2 * k + 1) * Nat.choose (2 * k) k := by
    have h1 : (2 * k + 2) * Nat.choose (2 * k + 1) k =
        (k + 1) * Nat.choose (2 * k + 2) (k + 1) :=
      succ_mul_choose_eq' (2 * k + 1) k
    have h2 : (2 * k + 1) * Nat.choose (2 * k) k =
        (k + 1) * Nat.choose (2 * k + 1) (k + 1) :=
      succ_mul_choose_eq' (2 * k) k
    have hsym : Nat.choose (2 * k + 1) (k + 1) = Nat.choose (2 * k + 1) k := by
      have := Nat.choose_symm (show k + 1 ≤ 2 * k + 1 by omega)
      have hsub : 2 * k + 1 - (k + 1) = k := by omega
      rw [hsub] at this
      exact this.symm
    rw [hsym] at h2
    have h2k : 2 * (k + 1) = 2 * k + 2 := by omega
    rw [h2k]
    nlinarith [h1, h2]
  have hint : ((k : ℤ) + 1) * (Nat.choose (2 * (k + 1)) (k + 1) : ℤ) =
      2 * (2 * (k : ℤ) + 1) * (Nat.choose (2 * k) k : ℤ) := by
    exact_mod_cast hnat
  rw [pow_succ]
  linear_combination (-1 : ℤ) ^ k * (-hint)

/-- **`p`-Adic Elliptic Formal-Group Strassmann Dominance
(`nonarchimedean_three_world_ceiling_5d.md` Thm. 3.1):**
For every prime `p ≥ 5`, every `n ≥ 6` strictly beats `5 - v_p(5)` (forcing `≤ 5` when `p ∤ A_E`),
and every `n ≥ 8` strictly beats `7 - v_p(7)` (forcing `≤ 7` when `p ∣ A_E`). -/
theorem elliptic_padic_strassmann_dominance {p : ℕ} (hprime : Nat.Prime p) (hp : 5 ≤ p) :
    (∀ n ≥ 6, 5 - padicValNat p 5 < n - padicValNat p n) ∧
    (∀ n ≥ 8, 7 - padicValNat p 7 < n - padicValNat p n) := by
  constructor
  · intro n hn
    have hpow : 5 ^ padicValNat p n ≤ n :=
      le_trans (Nat.pow_le_pow_left hp _) (Nat.le_of_dvd (by omega) pow_padicValNat_dvd)
    rcases hk : padicValNat p n with _ | _ | k'
    · omega
    · by_cases h6 : n = 6
      · subst h6
        have hnd : ¬ p ∣ 6 := by
          intro hd
          have hle : p ≤ 6 := Nat.le_of_dvd (by norm_num) hd
          have : p = 5 ∨ p = 6 := by omega
          rcases this with rfl | rfl
          · norm_num at hd
          · exact (by decide : ¬ Nat.Prime 6) hprime
        rw [padicValNat.eq_zero_of_not_dvd hnd] at hk
        omega
      · omega
    · have hpow2 : 5 ^ (k' + 2) ≤ n := by simpa [hk] using hpow
      have hlin : (k' + 2) + 6 ≤ 5 ^ (k' + 2) := by
        clear hk hpow hpow2
        induction k' with
        | zero => norm_num
        | succ j ih =>
          have hstep : 5 ^ (j + 1 + 2) = 5 * 5 ^ (j + 2) := by ring
          linarith
      omega
  · intro n hn
    have hpow : 5 ^ padicValNat p n ≤ n :=
      le_trans (Nat.pow_le_pow_left hp _) (Nat.le_of_dvd (by omega) pow_padicValNat_dvd)
    rcases hk : padicValNat p n with _ | _ | k'
    · omega
    · by_cases h8 : n = 8
      · subst h8
        have hnd : ¬ p ∣ 8 := by
          intro hd
          have hle : p ≤ 8 := Nat.le_of_dvd (by norm_num) hd
          have : p = 5 ∨ p = 6 ∨ p = 7 ∨ p = 8 := by omega
          rcases this with rfl | rfl | rfl | rfl
          · norm_num at hd
          · exact (by decide : ¬ Nat.Prime 6) hprime
          · norm_num at hd
          · exact (by decide : ¬ Nat.Prime 8) hprime
        rw [padicValNat.eq_zero_of_not_dvd hnd] at hk
        omega
      · omega
    · have hpow2 : 5 ^ (k' + 2) ≤ n := by simpa [hk] using hpow
      have hlin : (k' + 2) + 8 ≤ 5 ^ (k' + 2) := by
        clear hk hpow hpow2
        induction k' with
        | zero => norm_num
        | succ j ih =>
          have hstep : 5 ^ (j + 1 + 2) = 5 * 5 ^ (j + 2) := by ring
          linarith
      omega

/-- **Carlitz Strassmann Ceiling Bound (`nonarchimedean_three_world_ceiling_5d.md` Thm. 2.1):**
`max 3 q ≥ 3` for all `q`, with exact equality `= 3` at `q = 2` and `q = 3`. -/
theorem carlitz_strassmann_ceiling_ge_three (q : ℕ) :
    3 ≤ max 3 q ∧ max 3 2 = 3 ∧ max 3 3 = 3 := by
  omega

/-- **Carlitz Newton-Polygon Valuation Dominance (`q ≥ 3`):**
Inside `D_∞(log_C)` (`ε = δ + q / (q - 1) > 0`), both `V_n(λ)` and `W_n` are strictly increasing
in `n ≥ 1`, and the `w²`-term strictly beats `W_1` (`2 δ < W_1`). -/
theorem carlitz_strassmann_val_dominance_ge3 {q : ℕ} (hq : 3 ≤ q) {δ v_lam : ℝ}
    (hε : 0 < δ + (q : ℝ) / ((q : ℝ) - 1)) :
    let ε : ℝ := δ + (q : ℝ) / ((q : ℝ) - 1)
    let V : ℕ → ℝ := fun n => v_lam + ((q : ℝ) ^ n) * ε - (q : ℝ) / ((q : ℝ) - 1)
    let W : ℕ → ℝ := fun n => δ + ((q : ℝ) ^ n) * ε - (q : ℝ) / ((q : ℝ) - 1)
    (∀ n : ℕ, V n < V (n + 1)) ∧
    (∀ n : ℕ, W n < W (n + 1)) ∧
    2 * δ < W 1 := by
  dsimp only
  have hq_real : (3 : ℝ) ≤ (q : ℝ) := by exact_mod_cast hq
  have hqm1 : (0 : ℝ) < (q : ℝ) - 1 := by linarith
  have hq_gt1 : (1 : ℝ) < (q : ℝ) := by linarith
  refine ⟨fun n => ?_, fun n => ?_, ?_⟩
  · have hpow : (q : ℝ) ^ n < (q : ℝ) ^ (n + 1) := by
      rw [pow_succ]
      have hpos : (0 : ℝ) < (q : ℝ) ^ n := by positivity
      nlinarith
    nlinarith
  · have hpow : (q : ℝ) ^ n < (q : ℝ) ^ (n + 1) := by
      rw [pow_succ]
      have hpos : (0 : ℝ) < (q : ℝ) ^ n := by positivity
      nlinarith
    nlinarith
  · rw [pow_one]
    have hdiff : δ + (q : ℝ) * (δ + (q : ℝ) / ((q : ℝ) - 1)) -
        (q : ℝ) / ((q : ℝ) - 1) - 2 * δ =
        ((q : ℝ) - 1) * (δ + (q : ℝ) / ((q : ℝ) - 1)) := by
      field_simp [ne_of_gt hqm1]
      ring
    have hpos : 0 < ((q : ℝ) - 1) * (δ + (q : ℝ) / ((q : ℝ) - 1)) :=
      mul_pos hqm1 hε
    linarith

/-- **Carlitz Newton-Polygon Valuation Dominance (`q = 2`):**
Inside `D_∞(log_C)` (`ε = δ + 2 > 0`), `V_2(λ) = v_λ + 4δ + 6` is strictly beaten by
`W_1 = 3δ + 2` when `v_λ ≥ -2`, and strictly beaten by `v_λ + 2δ + 2` when `v_λ < -2`. -/
theorem carlitz_strassmann_val_dominance_q2 {δ v_lam : ℝ} (hε : 0 < δ + 2) :
    ((-2 ≤ v_lam → 3 * δ + 2 < v_lam + 4 * δ + 6) ∧
     (v_lam < -2 → v_lam + 2 * δ + 2 < v_lam + 4 * δ + 6)) := by
  constructor <;> intro h <;> linarith

end Hyperops.Groups.Paper18Transcendence5D
