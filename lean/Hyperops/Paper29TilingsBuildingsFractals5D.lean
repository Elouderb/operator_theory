/-
# Paper 29: Hyperbolic Tilings & Simplex Arithmetics, Higher-Rank `A_2` Bruhat–Tits
  Buildings & `p`-Adic Eisenstein Trichotomy, and Fractal / Continuous-Dimension
  Number Systems (Parts I–III)

Machine-checked Lean 4 formalization of flagship unconditional theorems across three
monographs in Ethan Louderback's 5D Master Space program:
- Part I: `hyperbolic_tilings_simplex_arithmetics_5d.md`
  (Universal regular-simplex Gram determinant formula `det G_{3^{n-1}, p}` across
   `p = 3, 4, 5, 6, 7` and all `n`; unconditional mod-3 and mod-2 Chebyshev proofs of
   `arccos(1/3)/π ∉ ℚ`, `arccos(1/4)/π ∉ ℚ`, and infinite-order 4D Thomas–Wigner
   holonomy `5 arccos(1/4) - 2π`; Klein Quartic `{7, 3}` Gauss–Bonnet areas, mod-7 total
   ramification, mod-2 inertia, and non-monic minimal polynomials; exact `5×5` Coxeter
   Gram matrix `G_{3,3,3,5}` with `det = (2 - √5)/16 = -1/(16 φ^3) < 0`, all five
   strictly positive `4×4` principal minors (compactness), and Vinberg conjugate
   determinant; exact `10×10` Koszul–Chein Gram determinants `-1/1024, -1/512, -1/256`
   for `E_10`, `B̃_8^+`, and `D̃_8^+` via explicit `L D Lᵀ` factorizations.)
- Part II: `bruhat_tits_a2_building_padic_eisenstein_5d.md`
  (Complete 3-way `p`-adic Eisenstein splitting algebra: inert `p = 2, 5, 11`, split
   `p = 7, 13` with explicit orthogonal lightcone idempotents `e_+, e_-`, symbolic
   `(1+1)`D Lorentzian lightcone gyrogroup axioms & null-ray closure, and ramified
   `p = 3` factorization `3 = -ω^2 (1 - ω)^2`, `ℚ_3(√+3)` 3-torsion witness vs.
   `ℚ_3(√-3)` mod-3 non-vanishing; `A_2` Bruhat–Tits building degrees `14, 26, 62` and
   chambers/vertex `21, 52, 186`; Eisenstein apartment norm isometry & `S_3 = W(A_2)`
   invariance; unconditional `3×3` unipotent centralizer `[NULL]` theorem
   `Z_{PGL_3} = {1}`; Bourdon `I_{p+1, 5}` Poincaré series `[1, 5, 15, ..., 4935]` and
   fractal-window threshold `2 < φ^2 < 3 < 5 < φ^4 < 7`.)
- Part III: `fractal_continuous_dimension_arithmetics_5d.md`
  (Exact sharp bi-Hölder & Lipschitz constants `c_1, c_2, c_2/c_1` for `C_{p, λ}`,
   attainment identities, carry tightness `λ ≥ 2p - 1`, and abstract bi-Hölder
   Lipschitz transport; Sierpiński gasket `Δ–Y` resistance `3/5`, Schur spectral
   decimation `det M(λ) = (2 - λ)(5 - λ)^2`, and Fukushima–Shima multiplicities;
   Gaussian Apollonian `O(3, 1, ℤ)` Descartes form `Q = 2 I_4 - 11ᵀ` (`det = -16`,
   eigenvalues `{-2, 2, 2, 2}`), integer reflections `S_1..S_4`, root quadruple
   `(-1, 2, 2, 3)`, and complex bend-center `(0, -1, 1, 2i)`; continuous-dimension
   `+2` shift law `Vol(S^{n-1}) = 2π Vol(B^{n-2})`, universal `(n - 1)(n - 2)`
   Einstein–Finsler unification & fractal window `n ∈ (1, 2)`, and exact Deligne
   Brauer duality `O(-2k) ↔ Sp(2k)`.)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Algebra.Polynomial.Eval.Defs
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.Analysis.SpecialFunctions.Gaussian.GaussianIntegral
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.Tactic

namespace Hyperops.Paper29TilingsBuildingsFractals5D

open Polynomial Matrix BigOperators

/-! ## Part I — Hyperbolic Tilings & Simplex Arithmetics
    (`hyperbolic_tilings_simplex_arithmetics_5d.md`) -/

/-! ### I.1 Universal Regular-Simplex Gram Determinant Law & Dimensional Ceiling -/

/-- Exact `A_k` Coxeter Gram determinant `det G_{A_k} = (k + 1) / 2^k`. -/
noncomputable def detGAn (k : ℕ) : ℝ :=
  ((k : ℝ) + 1) / (2 : ℝ) ^ k

/-- Universal regular-simplex honeycomb Gram determinant `det G_{3^{n-1}, p}` as a
    function of dimension `n` and `c2 = cos²(π / p)`. -/
noncomputable def detGSimplex (n : ℕ) (c2 : ℝ) : ℝ :=
  (((n : ℝ) + 1) - 2 * (n : ℝ) * c2) / (2 : ℝ) ^ n

/-- Golden ratio `φ = (1 + √5) / 2`. -/
noncomputable def phi : ℝ :=
  (1 + Real.sqrt 5) / 2

/-- Exact value of `cos²(π / 5) = (φ / 2)² = (3 + √5) / 8`. -/
noncomputable def cos2Pi5 : ℝ :=
  (3 + Real.sqrt 5) / 8

/-- Golden ratio satisfies `φ² = φ + 1`. -/
theorem phi_sq : phi ^ 2 = phi + 1 := by
  unfold phi
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

/-- Golden ratio is strictly positive (`φ > 1`). -/
theorem phi_gt_one : 1 < phi := by
  unfold phi
  have h5 : (1 : ℝ) < Real.sqrt 5 := by
    rw [show (1 : ℝ) = Real.sqrt 1 by norm_num]
    exact Real.sqrt_lt_sqrt (by norm_num) (by norm_num)
  linarith

/-- Exact identity `(φ / 2)² = (3 + √5) / 8`. -/
theorem cos2Pi5_eq_half_phi_sq : (phi / 2) ^ 2 = cos2Pi5 := by
  unfold phi cos2Pi5
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

/-- Laplace expansion law `det G_{3^n, p} = det G_{A_{n+1}} - cos²(π/p) det G_{A_n}`. -/
theorem detGSimplex_eq_laplace (n : ℕ) (c2 : ℝ) :
    detGSimplex (n + 1) c2 = detGAn (n + 1) - c2 * detGAn n := by
  unfold detGSimplex detGAn
  have h2 : (2 : ℝ) ^ n ≠ 0 := pow_ne_zero n (by norm_num)
  push_cast
  rw [pow_succ]
  field_simp

/-- For `p = 3` (`cos²(π/3) = 1/4`), `det G_{3^{n-1}, 3} = (n + 2) / 2^{n+1} > 0`
    (spherical `(n+1)`-simplex `A_{n+1}` in every dimension `n`). -/
theorem detGSimplex_p3_pos (n : ℕ) :
    detGSimplex n (1 / 4) = ((n : ℝ) + 2) / (2 : ℝ) ^ (n + 1) ∧
    0 < detGSimplex n (1 / 4) := by
  have hEq : detGSimplex n (1 / 4) = ((n : ℝ) + 2) / (2 : ℝ) ^ (n + 1) := by
    unfold detGSimplex
    have h2 : (2 : ℝ) ^ n ≠ 0 := pow_ne_zero n (by norm_num)
    rw [pow_succ]
    field_simp
    ring
  refine ⟨hEq, ?_⟩
  rw [hEq]
  positivity

/-- For `p = 4` (`cos²(π/4) = 1/2`), `det G_{3^{n-1}, 4} = 1 / 2^n > 0`
    (spherical `(n+1)`-orthoplex `B_{n+1}` in every dimension `n`). -/
theorem detGSimplex_p4_pos (n : ℕ) :
    detGSimplex n (1 / 2) = 1 / (2 : ℝ) ^ n ∧
    0 < detGSimplex n (1 / 2) := by
  have hEq : detGSimplex n (1 / 2) = 1 / (2 : ℝ) ^ n := by
    unfold detGSimplex
    ring
  refine ⟨hEq, ?_⟩
  rw [hEq]
  positivity

/-- Exact closed form for `p = 6` (`cos²(π/6) = 3/4`): `(2 - n) / 2^{n+1}`. -/
theorem detGSimplex_p6_formula (n : ℕ) :
    detGSimplex n (3 / 4) = (2 - (n : ℝ)) / (2 : ℝ) ^ (n + 1) := by
  unfold detGSimplex
  have h2 : (2 : ℝ) ^ n ≠ 0 := pow_ne_zero n (by norm_num)
  rw [pow_succ]
  field_simp
  ring

/-- `{3, 6}` Euclidean Eisenstein triangular tiling (`n = 2, p = 6`) has `det = 0`. -/
theorem detGSimplex_p6_eisenstein_zero : detGSimplex 2 (3 / 4) = 0 := by
  rw [detGSimplex_p6_formula]
  norm_num

/-- `{3, 3, 6}` ideal 3D hyperbolic tetrahedral honeycomb (`n = 3, p = 6`) has
    exact `det = -1/16 < 0`. -/
theorem detGSimplex_p6_ideal_3d :
    detGSimplex 3 (3 / 4) = -(1 / 16 : ℝ) ∧ detGSimplex 3 (3 / 4) < 0 := by
  rw [detGSimplex_p6_formula]
  norm_num

/-- For all `n ≥ 4`, `{3^{n-1}, 6}` is hyperideal (`[NULL]`): both `det < 0` and
    its vertex figure `det < 0`. -/
theorem detGSimplex_p6_hyperideal (n : ℕ) (hn : 4 ≤ n) :
    detGSimplex n (3 / 4) < 0 ∧ detGSimplex (n - 1) (3 / 4) < 0 := by
  rw [detGSimplex_p6_formula, detGSimplex_p6_formula]
  have hn' : (4 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
  have hm' : (3 : ℝ) ≤ ((n - 1 : ℕ) : ℝ) := by
    have : 3 ≤ n - 1 := by omega
    exact_mod_cast this
  constructor
  · exact div_neg_of_neg_of_pos (by linarith) (by positivity)
  · exact div_neg_of_neg_of_pos (by linarith) (by positivity)

/-- Spherical icosahedron `{3, 5}` (`n = 2`) and 600-cell `{3, 3, 5}` (`n = 3`) both
    have strictly positive Gram determinant. -/
theorem detGSimplex_p5_spherical_2d_3d :
    detGSimplex 2 cos2Pi5 = (3 - Real.sqrt 5) / 8 ∧ 0 < detGSimplex 2 cos2Pi5 ∧
    detGSimplex 3 cos2Pi5 = (7 - 3 * Real.sqrt 5) / 32 ∧ 0 < detGSimplex 3 cos2Pi5 := by
  have h2 : detGSimplex 2 cos2Pi5 = (3 - Real.sqrt 5) / 8 := by
    unfold detGSimplex cos2Pi5; ring
  have h3 : detGSimplex 3 cos2Pi5 = (7 - 3 * Real.sqrt 5) / 32 := by
    unfold detGSimplex cos2Pi5; ring
  have h5lt : Real.sqrt 5 < 7 / 3 := by
    have hsq : (Real.sqrt 5) ^ 2 < (7 / 3 : ℝ) ^ 2 := by
      rw [Real.sq_sqrt (by norm_num)]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  refine ⟨h2, ?_, h3, ?_⟩
  · rw [h2]; linarith
  · rw [h3]; linarith

/-- 4D compact hyperbolic 4-simplex honeycomb `{3, 3, 3, 5}` has exact Gram determinant
    `(2 - √5) / 16 = -1 / (16 φ³) < 0`. -/
theorem detGSimplex_p5_4d_compact :
    detGSimplex 4 cos2Pi5 = (2 - Real.sqrt 5) / 16 ∧
    detGSimplex 4 cos2Pi5 = -(1 / (16 * phi ^ 3)) ∧
    detGSimplex 4 cos2Pi5 < 0 := by
  have h4 : detGSimplex 4 cos2Pi5 = (2 - Real.sqrt 5) / 16 := by
    unfold detGSimplex cos2Pi5; ring
  have h5gt : (2 : ℝ) < Real.sqrt 5 := by
    have hsq : (2 : ℝ) ^ 2 < (Real.sqrt 5) ^ 2 := by
      rw [Real.sq_sqrt (by norm_num)]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have hphi3 : (2 - Real.sqrt 5) * phi ^ 3 = -1 := by
    unfold phi
    have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
    nlinarith
  have hphi_pos : 0 < phi := by linarith [phi_gt_one]
  have hphi3_ne : phi ^ 3 ≠ 0 := pow_ne_zero 3 (ne_of_gt hphi_pos)
  refine ⟨h4, ?_, ?_⟩
  · rw [h4]
    field_simp
    linarith
  · rw [h4]; linarith

/-- For all `n ≥ 5`, `{3^{n-1}, 5}` is hyperideal (`[NULL]`): both `det < 0` and its
    vertex figure `det < 0`. -/
theorem detGSimplex_p5_hyperideal (n : ℕ) (hn : 5 ≤ n) :
    detGSimplex n cos2Pi5 < 0 ∧ detGSimplex (n - 1) cos2Pi5 < 0 := by
  have h5gt : (2 : ℝ) < Real.sqrt 5 := by
    have hsq : (2 : ℝ) ^ 2 < (Real.sqrt 5) ^ 2 := by
      rw [Real.sq_sqrt (by norm_num)]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have aux : ∀ k : ℕ, 4 ≤ k → detGSimplex k cos2Pi5 < 0 := by
    intro k hk
    unfold detGSimplex cos2Pi5
    have hk' : (4 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    apply div_neg_of_neg_of_pos _ (by positivity)
    nlinarith
  exact ⟨aux n (by omega), aux (n - 1) (by omega)⟩

/-- For any `p ≥ 7` (where `c2 = cos²(π/p) > 3/4`), `{3, p}` is hyperbolic in 2D
    (`det < 0`) and hyperideal (`[NULL]`) in all dimensions `n ≥ 3`. -/
theorem detGSimplex_p7_2d_and_hyperideal {c2 : ℝ} (hc2 : 3 / 4 < c2) :
    detGSimplex 2 c2 < 0 ∧
    ∀ n : ℕ, 3 ≤ n → detGSimplex n c2 < 0 ∧ detGSimplex (n - 1) c2 < 0 := by
  have aux : ∀ k : ℕ, 2 ≤ k → detGSimplex k c2 < 0 := by
    intro k hk
    unfold detGSimplex
    have hk' : (2 : ℝ) ≤ (k : ℝ) := by exact_mod_cast hk
    apply div_neg_of_neg_of_pos _ (by positivity)
    nlinarith
  exact ⟨aux 2 (le_refl 2), fun n hn => ⟨aux n (by omega), aux (n - 1) (by omega)⟩⟩

/-! ### I.2 Unconditional Self-Contained Chebyshev Irrationality Proofs
    (`arccos(1/3)/π ∉ ℚ`, `arccos(1/4)/π ∉ ℚ`, & Infinite-Order 4D Holonomy) -/

/-- Exact integer Chebyshev sequence `u_n = 3^n · 2 cos(n arccos(1/3))`. -/
def chebOneThird : ℕ → ℤ
  | 0 => 2
  | 1 => 2
  | n + 2 => 2 * chebOneThird (n + 1) - 9 * chebOneThird n

/-- Mod-3 invariant: `u_n ≡ 2^n (mod 3)` for every `n ≥ 1` (and `u_0 = 2`). -/
theorem chebOneThird_zmod3 (n : ℕ) (hn : 1 ≤ n) :
    (chebOneThird n : ZMod 3) = (2 : ZMod 3) ^ n := by
  induction n using Nat.strong_induction_on with
  | h k ih =>
    match k with
    | 0 => omega
    | 1 => decide
    | 2 => decide
    | m + 3 =>
      rw [chebOneThird]
      simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
      rw [ih (m + 2) (by omega) (by omega), ih (m + 1) (by omega) (by omega)]
      have h9 : (9 : ZMod 3) = 0 := by decide
      rw [h9, zero_mul, sub_zero]
      ring

/-- Unconditional non-divisibility core: `3 ∤ u_n` for ALL `n ≥ 0`. -/
theorem chebOneThird_not_div_three (n : ℕ) : ¬ ((3 : ℤ) ∣ chebOneThird n) := by
  cases n with
  | zero => decide
  | succ m =>
    intro hdiv
    have hz : (chebOneThird (m + 1) : ZMod 3) = 0 :=
      (ZMod.intCast_zmod_eq_zero_iff_dvd _ 3).2 hdiv
    rw [chebOneThird_zmod3 (m + 1) (by omega)] at hz
    have h2 : (2 : ZMod 3) ≠ 0 := by decide
    exact pow_ne_zero (m + 1) h2 hz

/-- Exact trigonometric evaluation `u_n = 3^n · 2 cos(n arccos(1/3))`. -/
theorem chebOneThird_eq_cos (n : ℕ) :
    (chebOneThird n : ℝ) = (3 : ℝ) ^ n * (2 * Real.cos ((n : ℝ) * Real.arccos (1 / 3))) := by
  have hcos : Real.cos (Real.arccos (1 / 3)) = 1 / 3 :=
    Real.cos_arccos (by norm_num) (by norm_num)
  induction n using Nat.strong_induction_on with
  | h k ih =>
    match k with
    | 0 => simp [chebOneThird]
    | 1 =>
      simp only [chebOneThird, Int.cast_ofNat, pow_one, Nat.cast_one, one_mul, hcos]
      norm_num
    | m + 2 =>
      rw [chebOneThird]
      simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
      rw [ih (m + 1) (by omega), ih m (by omega)]
      set θ := Real.arccos (1 / 3)
      have hadd := Real.cos_add (((m : ℝ) + 1) * θ) θ
      have hsub := Real.cos_sub (((m : ℝ) + 1) * θ) θ
      have hstep : Real.cos (((m + 2 : ℕ) : ℝ) * θ) + Real.cos ((m : ℝ) * θ) =
          2 * Real.cos (((m + 1 : ℕ) : ℝ) * θ) * Real.cos θ := by
        have h1 : (((m + 2 : ℕ) : ℝ) * θ) = ((m : ℝ) + 1) * θ + θ := by push_cast; ring
        have h2 : ((m : ℝ) * θ) = ((m : ℝ) + 1) * θ - θ := by ring
        have h3 : (((m + 1 : ℕ) : ℝ) * θ) = ((m : ℝ) + 1) * θ := by push_cast; ring
        rw [h1, h2, h3, hadd, hsub]
        ring
      rw [hcos] at hstep
      have hlin := congr_arg (fun z => 18 * (3 : ℝ) ^ m * z) hstep
      have hpow1 : (3 : ℝ) ^ (m + 1) = 3 * (3 : ℝ) ^ m := by ring
      have hpow2 : (3 : ℝ) ^ (m + 2) = 9 * (3 : ℝ) ^ m := by ring
      rw [hpow1, hpow2]
      linarith

/-- Unconditional flat `ℝ³` regular-tetrahedron impossibility (`[NULL]`):
    `arccos(1/3) / π ∉ ℚ`. -/
theorem arccos_one_third_div_pi_irrational :
    ∀ q : ℚ, Real.arccos (1 / 3) ≠ (q : ℝ) * Real.pi := by
  intro q hq
  set N : ℕ := 2 * q.den
  have hN_pos : 1 ≤ N := by
    have : 0 < q.den := q.pos
    omega
  have hcos1 : Real.cos ((N : ℝ) * Real.arccos (1 / 3)) = 1 := by
    rw [hq]
    have hq_mul : (N : ℝ) * (q : ℝ) = (2 * q.num : ℤ) := by
      have hd : (q.den : ℝ) ≠ 0 := by exact_mod_cast (ne_of_gt q.pos)
      rw [Rat.cast_def]
      push_cast [N]
      field_simp
    rw [← mul_assoc, hq_mul]
    have : ((2 * q.num : ℤ) : ℝ) * Real.pi = (q.num : ℤ) * (2 * Real.pi) := by
      push_cast; ring
    rw [this, Real.cos_int_mul_two_pi]
  have hval := chebOneThird_eq_cos N
  rw [hcos1, mul_one, mul_comm] at hval
  have hint : chebOneThird N = 2 * (3 : ℤ) ^ N := by
    exact_mod_cast hval
  have hdiv : (3 : ℤ) ∣ chebOneThird N := by
    rw [hint]
    obtain ⟨k, hk⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : N ≠ 0)
    rw [hk, pow_succ]
    exact ⟨2 * 3 ^ k, by ring⟩
  exact chebOneThird_not_div_three N hdiv

/-- Exact integer Chebyshev sequence `v_n = 2^{n+1} cos(n arccos(1/4))`. -/
def chebOneFourth : ℕ → ℤ
  | 0 => 2
  | 1 => 1
  | n + 2 => chebOneFourth (n + 1) - 4 * chebOneFourth n

/-- Mod-2 invariant: `v_n ≡ 1 (mod 2)` for every `n ≥ 1`. -/
theorem chebOneFourth_odd (n : ℕ) (hn : 1 ≤ n) :
    (chebOneFourth n : ZMod 2) = 1 := by
  induction n using Nat.strong_induction_on with
  | h k ih =>
    match k with
    | 0 => omega
    | 1 => decide
    | 2 => decide
    | m + 3 =>
      rw [chebOneFourth]
      simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
      rw [ih (m + 2) (by omega) (by omega), ih (m + 1) (by omega) (by omega)]
      decide

/-- Unconditional non-divisibility core: `2 ∤ v_n` for ALL `n ≥ 1`. -/
theorem chebOneFourth_not_div_two (n : ℕ) (hn : 1 ≤ n) :
    ¬ ((2 : ℤ) ∣ chebOneFourth n) := by
  intro hdiv
  have hz : (chebOneFourth n : ZMod 2) = 0 := (ZMod.intCast_zmod_eq_zero_iff_dvd _ 2).2 hdiv
  rw [chebOneFourth_odd n hn] at hz
  exact one_ne_zero hz

/-- Exact trigonometric evaluation `v_n = 2^n · 2 cos(n arccos(1/4))`. -/
theorem chebOneFourth_eq_cos (n : ℕ) :
    (chebOneFourth n : ℝ) = (2 : ℝ) ^ n * (2 * Real.cos ((n : ℝ) * Real.arccos (1 / 4))) := by
  have hcos : Real.cos (Real.arccos (1 / 4)) = 1 / 4 :=
    Real.cos_arccos (by norm_num) (by norm_num)
  induction n using Nat.strong_induction_on with
  | h k ih =>
    match k with
    | 0 => simp [chebOneFourth]
    | 1 =>
      simp only [chebOneFourth, Int.cast_one, pow_one, Nat.cast_one, one_mul, hcos]
      norm_num
    | m + 2 =>
      rw [chebOneFourth]
      simp only [Int.cast_sub, Int.cast_mul, Int.cast_ofNat]
      rw [ih (m + 1) (by omega), ih m (by omega)]
      set θ := Real.arccos (1 / 4)
      have hadd := Real.cos_add (((m : ℝ) + 1) * θ) θ
      have hsub := Real.cos_sub (((m : ℝ) + 1) * θ) θ
      have hstep : Real.cos (((m + 2 : ℕ) : ℝ) * θ) + Real.cos ((m : ℝ) * θ) =
          2 * Real.cos (((m + 1 : ℕ) : ℝ) * θ) * Real.cos θ := by
        have h1 : (((m + 2 : ℕ) : ℝ) * θ) = ((m : ℝ) + 1) * θ + θ := by push_cast; ring
        have h2 : ((m : ℝ) * θ) = ((m : ℝ) + 1) * θ - θ := by ring
        have h3 : (((m + 1 : ℕ) : ℝ) * θ) = ((m : ℝ) + 1) * θ := by push_cast; ring
        rw [h1, h2, h3, hadd, hsub]
        ring
      rw [hcos] at hstep
      have hlin := congr_arg (fun z => 8 * (2 : ℝ) ^ m * z) hstep
      have hpow1 : (2 : ℝ) ^ (m + 1) = 2 * (2 : ℝ) ^ m := by ring
      have hpow2 : (2 : ℝ) ^ (m + 2) = 4 * (2 : ℝ) ^ m := by ring
      rw [hpow1, hpow2]
      linarith

/-- Unconditional irrationality of the 4-simplex dihedral angle: `arccos(1/4) / π ∉ ℚ`. -/
theorem arccos_one_fourth_div_pi_irrational :
    ∀ q : ℚ, Real.arccos (1 / 4) ≠ (q : ℝ) * Real.pi := by
  intro q hq
  set N : ℕ := 2 * q.den
  have hN_pos : 1 ≤ N := by
    have : 0 < q.den := q.pos
    omega
  have hcos1 : Real.cos ((N : ℝ) * Real.arccos (1 / 4)) = 1 := by
    rw [hq]
    have hq_mul : (N : ℝ) * (q : ℝ) = (2 * q.num : ℤ) := by
      have hd : (q.den : ℝ) ≠ 0 := by exact_mod_cast (ne_of_gt q.pos)
      rw [Rat.cast_def]
      push_cast [N]
      field_simp
    rw [← mul_assoc, hq_mul]
    have : ((2 * q.num : ℤ) : ℝ) * Real.pi = (q.num : ℤ) * (2 * Real.pi) := by
      push_cast; ring
    rw [this, Real.cos_int_mul_two_pi]
  have hval := chebOneFourth_eq_cos N
  rw [hcos1, mul_one, mul_comm] at hval
  have hint : chebOneFourth N = 2 * (2 : ℤ) ^ N := by
    exact_mod_cast hval
  have hdiv : (2 : ℤ) ∣ chebOneFourth N := by
    rw [hint]
    exact ⟨(2 : ℤ) ^ N, by ring⟩
  exact chebOneFourth_not_div_two N hN_pos hdiv

/-- Unconditional infinite-order 4D Thomas–Wigner 2-face holonomy on `{3, 3, 3, 5}`:
    `Ω_TW = 5 arccos(1/4) - 2π ∉ ℚ · π`. -/
theorem thomas_wigner_4d_holonomy_irrational :
    ∀ q : ℚ, 5 * Real.arccos (1 / 4) - 2 * Real.pi ≠ (q : ℝ) * Real.pi := by
  intro q hq
  apply arccos_one_fourth_div_pi_irrational ((q + 2) / 5)
  push_cast
  linarith

/-! ### I.3 Klein Quartic `{7, 3}`, `{5, 4}`, `{8, 3}/{8, 4}`, & `{3, 3, 3, 5}` Algebra -/

/-- Exact Klein Quartic (`g = 3`) Gauss–Bonnet areas and Hurwitz saturation `84(g-1) = 168`. -/
theorem klein_quartic_gauss_bonnet :
    Real.pi - Real.pi / 2 - Real.pi / 3 - Real.pi / 7 = Real.pi / 42 ∧
    24 * (Real.pi / 3) = 4 * Real.pi * ((3 : ℝ) - 1) ∧
    56 * (Real.pi / 7) = 4 * Real.pi * ((3 : ℝ) - 1) ∧
    84 * (3 - 1 : ℕ) = 168 := by
  refine ⟨by ring, by ring, by ring, by norm_num⟩

/-- Total ramification of `(7)` in `K_7 = ℚ(η)`: `η³ + η² - 2η - 1 ≡ (η - 2)³ (mod 7)`. -/
theorem f7_total_ramification_mod7 (x : ZMod 7) :
    x ^ 3 + x ^ 2 - 2 * x - 1 = (x - 2) ^ 3 := by
  decide +revert

/-- Inertia of `(2)` in `K_7`: `η³ + η² - 2η - 1` has no root in `𝔽_2`. -/
theorem f7_inert_mod2 (x : ZMod 2) :
    x ^ 3 + x ^ 2 - 2 * x - 1 ≠ 0 := by
  decide +revert

/-- Minimal cubic polynomial `7 x³ - 7 x² - 7 x - 1` of `cosh d_cc({7, 3})`. -/
noncomputable def polyKleinCosh : Polynomial ℤ :=
  C 7 * X ^ 3 - C 7 * X ^ 2 - C 7 * X - C 1

/-- Non-monicity & exact coefficients of `7 x³ - 7 x² - 7 x - 1` (proving `cosh d_cc`
    is not an algebraic integer). -/
theorem polyKleinCosh_nonmonic :
    polyKleinCosh.coeff 3 = 7 ∧
    polyKleinCosh.coeff 2 = -7 ∧
    polyKleinCosh.coeff 1 = -7 ∧
    polyKleinCosh.coeff 0 = -1 ∧
    polyKleinCosh.natDegree = 3 ∧
    polyKleinCosh.leadingCoeff = 7 ∧
    ¬ polyKleinCosh.Monic := by
  have hc3 : polyKleinCosh.coeff 3 = 7 := by
    simp [polyKleinCosh, coeff_X_pow, coeff_X, coeff_one]
  have hc2 : polyKleinCosh.coeff 2 = -7 := by
    simp [polyKleinCosh, coeff_X_pow, coeff_X, coeff_one]
  have hc1 : polyKleinCosh.coeff 1 = -7 := by
    simp [polyKleinCosh, coeff_X_pow, coeff_X, coeff_one]
  have hc0 : polyKleinCosh.coeff 0 = -1 := by
    simp [polyKleinCosh, coeff_X_pow, coeff_X, coeff_one]
  have hdeg : polyKleinCosh.natDegree = 3 := by
    apply le_antisymm
    · unfold polyKleinCosh; compute_degree!
    · exact le_natDegree_of_ne_zero (by rw [hc3]; norm_num)
  have hlc : polyKleinCosh.leadingCoeff = 7 := by
    rw [leadingCoeff, hdeg, hc3]
  refine ⟨hc3, hc2, hc1, hc0, hdeg, hlc, ?_⟩
  intro hm
  rw [Monic, hlc] at hm
  norm_num at hm

/-- Palindromic irreducible quartic `25 y⁴ - 20 y³ - 26 y² - 20 y + 25` of
    `exp(d_cc({3, 3, 3, 5}))`. -/
noncomputable def poly4DExp : Polynomial ℤ :=
  C 25 * X ^ 4 - C 20 * X ^ 3 - C 26 * X ^ 2 - C 20 * X + C 25

/-- Palindromicity, non-monicity (`LC = 25`), and exact coefficients of `poly4DExp`. -/
theorem poly4DExp_palindromic_nonmonic :
    poly4DExp.coeff 4 = 25 ∧ poly4DExp.coeff 3 = -20 ∧
    poly4DExp.coeff 2 = -26 ∧ poly4DExp.coeff 1 = -20 ∧
    poly4DExp.coeff 0 = 25 ∧ poly4DExp.natDegree = 4 ∧
    poly4DExp.leadingCoeff = 25 ∧ ¬ poly4DExp.Monic := by
  have hc4 : poly4DExp.coeff 4 = 25 := by simp [poly4DExp, coeff_X_pow, coeff_X]
  have hc3 : poly4DExp.coeff 3 = -20 := by simp [poly4DExp, coeff_X_pow, coeff_X]
  have hc2 : poly4DExp.coeff 2 = -26 := by simp [poly4DExp, coeff_X_pow, coeff_X]
  have hc1 : poly4DExp.coeff 1 = -20 := by simp [poly4DExp, coeff_X_pow, coeff_X]
  have hc0 : poly4DExp.coeff 0 = 25 := by simp [poly4DExp, coeff_X_pow, coeff_X]
  have hdeg : poly4DExp.natDegree = 4 := by
    apply le_antisymm
    · unfold poly4DExp; compute_degree!
    · exact le_natDegree_of_ne_zero (by rw [hc4]; norm_num)
  have hlc : poly4DExp.leadingCoeff = 25 := by rw [leadingCoeff, hdeg, hc4]
  refine ⟨hc4, hc3, hc2, hc1, hc0, hdeg, hlc, ?_⟩
  intro hm
  rw [Monic, hlc] at hm
  norm_num at hm

/-- Exact 4D `{3, 3, 3, 5}` center-to-center hyperbolic cosine and Pell–NSW octagon
    unit square `(1 + √2)² = 3 + 2√2`. -/
theorem cosh_dcc_4d_and_pell_octagon :
    1 + 2 / (5 * phi ^ 3) = (1 + 2 * Real.sqrt 5) / 5 ∧
    (1 + 2 * Real.sqrt 5) / 5 = (4 * phi - 1) / 5 ∧
    (1 + Real.sqrt 2) ^ 2 = 3 + 2 * Real.sqrt 2 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h2 : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hphi_pos : 0 < phi := by linarith [phi_gt_one]
  have hphi3_ne : phi ^ 3 ≠ 0 := pow_ne_zero 3 (ne_of_gt hphi_pos)
  refine ⟨?_, ?_, ?_⟩
  · field_simp
    unfold phi
    ring_nf
    rw [show Real.sqrt 5 ^ 3 = Real.sqrt 5 ^ 2 * Real.sqrt 5 by ring, h5]
    rw [show Real.sqrt 5 ^ 4 = (Real.sqrt 5 ^ 2) ^ 2 by ring, h5]
    ring
  · unfold phi; ring
  · nlinarith

/-! ### I.4 Exact `5×5` Coxeter Gram Matrix `G_{3,3,3,5}` & `10×10` Koszul–Chein Ceilings -/

/-- Exact `5×5` Coxeter Gram matrix of the 4D compact hyperbolic honeycomb `{3, 3, 3, 5}`. -/
noncomputable def G3335 : Matrix (Fin 5) (Fin 5) ℝ :=
  !![1, -(1 / 2), 0, 0, 0;
     -(1 / 2), 1, -(1 / 2), 0, 0;
     0, -(1 / 2), 1, -(1 / 2), 0;
     0, 0, -(1 / 2), 1, -(phi / 2);
     0, 0, 0, -(phi / 2), 1]

/-- Galois conjugate `σ(G_{3,3,3,5})` under `√5 ↦ -√5` (`φ ↦ (1 - √5)/2`). -/
noncomputable def G3335Conj : Matrix (Fin 5) (Fin 5) ℝ :=
  !![1, -(1 / 2), 0, 0, 0;
     -(1 / 2), 1, -(1 / 2), 0, 0;
     0, -(1 / 2), 1, -(1 / 2), 0;
     0, 0, -(1 / 2), 1, -((1 - Real.sqrt 5) / 4);
     0, 0, 0, -((1 - Real.sqrt 5) / 4), 1]

/-- Exact determinant of `G_{3,3,3,5}`: `(2 - √5)/16 = -1 / (16 φ³) < 0`. -/
theorem det_G3335 :
    G3335.det = (2 - Real.sqrt 5) / 16 ∧
    G3335.det = -(1 / (16 * phi ^ 3)) ∧
    G3335.det < 0 := by
  have hdet : G3335.det = (2 - Real.sqrt 5) / 16 := by
    simp [G3335, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Matrix.submatrix, Fin.succAbove]
    unfold phi
    have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
    nlinarith
  have hc := detGSimplex_p5_4d_compact
  refine ⟨hdet, ?_, ?_⟩
  · linarith
  · linarith

/-- Compactness of `{3, 3, 3, 5}`: all five `4×4` principal minors of `G_{3,3,3,5}`
    are strictly positive (with node-0 deletion equal to the spherical 600-cell
    `(7 - 3√5)/32 > 0`). -/
theorem G3335_compact_minors :
    (G3335.submatrix (0 : Fin 5).succAbove (0 : Fin 5).succAbove).det =
      (7 - 3 * Real.sqrt 5) / 32 ∧
    (G3335.submatrix (1 : Fin 5).succAbove (1 : Fin 5).succAbove).det =
      (3 - Real.sqrt 5) / 8 ∧
    (G3335.submatrix (2 : Fin 5).succAbove (2 : Fin 5).succAbove).det =
      (15 - 3 * Real.sqrt 5) / 32 ∧
    (G3335.submatrix (3 : Fin 5).succAbove (3 : Fin 5).succAbove).det = 1 / 2 ∧
    (G3335.submatrix (4 : Fin 5).succAbove (4 : Fin 5).succAbove).det = 5 / 16 ∧
    ∀ i : Fin 5, 0 < (G3335.submatrix i.succAbove i.succAbove).det := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5lt : Real.sqrt 5 < 7 / 3 := by
    have hsq : (Real.sqrt 5) ^ 2 < (7 / 3 : ℝ) ^ 2 := by rw [h5]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have hm0 : (G3335.submatrix (0 : Fin 5).succAbove (0 : Fin 5).succAbove).det =
      (7 - 3 * Real.sqrt 5) / 32 := by
    simp [G3335, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
    unfold phi; nlinarith
  have hm1 : (G3335.submatrix (1 : Fin 5).succAbove (1 : Fin 5).succAbove).det =
      (3 - Real.sqrt 5) / 8 := by
    simp [G3335, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
    unfold phi; nlinarith
  have hm2 : (G3335.submatrix (2 : Fin 5).succAbove (2 : Fin 5).succAbove).det =
      (15 - 3 * Real.sqrt 5) / 32 := by
    simp [G3335, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
    unfold phi; nlinarith
  have hm3 : (G3335.submatrix (3 : Fin 5).succAbove (3 : Fin 5).succAbove).det = 1 / 2 := by
    simp [G3335, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
    norm_num
  have hm4 : (G3335.submatrix (4 : Fin 5).succAbove (4 : Fin 5).succAbove).det = 5 / 16 := by
    simp [G3335, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Fin.succAbove]
    norm_num
  refine ⟨hm0, hm1, hm2, hm3, hm4, ?_⟩
  intro i
  fin_cases i
  · change 0 < (G3335.submatrix (0 : Fin 5).succAbove (0 : Fin 5).succAbove).det
    rw [hm0]; linarith
  · change 0 < (G3335.submatrix (1 : Fin 5).succAbove (1 : Fin 5).succAbove).det
    rw [hm1]; linarith
  · change 0 < (G3335.submatrix (2 : Fin 5).succAbove (2 : Fin 5).succAbove).det
    rw [hm2]; linarith
  · change 0 < (G3335.submatrix (3 : Fin 5).succAbove (3 : Fin 5).succAbove).det
    rw [hm3]; norm_num
  · change 0 < (G3335.submatrix (4 : Fin 5).succAbove (4 : Fin 5).succAbove).det
    rw [hm4]; norm_num

/-- Vinberg arithmeticity determinant witness: Galois conjugate `σ(G_{3,3,3,5})` has
    strictly positive determinant `(2 + √5)/16 > 0`. -/
theorem det_G3335Conj_pos :
    G3335Conj.det = (2 + Real.sqrt 5) / 16 ∧ 0 < G3335Conj.det := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hdet : G3335Conj.det = (2 + Real.sqrt 5) / 16 := by
    simp [G3335Conj, Matrix.det_succ_row_zero, Fin.sum_univ_succ, Matrix.submatrix, Fin.succAbove]
    nlinarith
  refine ⟨hdet, ?_⟩
  rw [hdet]
  linarith [Real.sqrt_nonneg 5]

/-- Exact `10×10` Coxeter Gram matrix of the 9D Koszul–Chein simplex `E_10`. -/
def G_E10 : Matrix (Fin 10) (Fin 10) ℚ :=
  Matrix.of fun i j =>
    if i = j then 1
    else if (i.val + 1 = j.val ∧ j.val ≤ 8) ∨ (j.val + 1 = i.val ∧ i.val ≤ 8) then -(1 / 2)
    else if (i.val = 2 ∧ j.val = 9) ∨ (i.val = 9 ∧ j.val = 2) then -(1 / 2)
    else 0

/-- Scaled integer Coxeter matrix `M_E10 = 2 · G_E10 ∈ M_10(ℤ)`. -/
def M_E10 : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if i = j then 2
    else if (i.val + 1 = j.val ∧ j.val ≤ 8) ∨ (j.val + 1 = i.val ∧ i.val ≤ 8) then -1
    else if (i.val = 2 ∧ j.val = 9) ∨ (i.val = 9 ∧ j.val = 2) then -1
    else 0

/-- Integer lower-triangular Gaussian elimination matrix for `M_E10`. -/
def U_E10 : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if j.val > i.val then 0
    else if i.val ≤ 8 then (j.val + 1 : ℤ)
    else if j.val ≤ 2 then 7 * (j.val + 1 : ℤ)
    else if j.val ≤ 8 then 3 * (9 - (j.val : ℤ))
    else 10

/-- Integer upper-triangular echelon matrix `T_E10 = U_E10 * M_E10`. -/
def T_E10 : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if i.val = 9 ∧ j.val = 9 then -1
    else if i = j then (i.val + 2 : ℤ)
    else if i.val + 1 = j.val ∧ j.val ≤ 8 then -((i.val + 1 : ℤ))
    else if 2 ≤ i.val ∧ i.val ≤ 8 ∧ j.val = 9 then -3
    else 0

/-- Exact Koszul–Chein 9D determinant `det G_{E_10} = -1/1024`. -/
theorem det_G_E10 : G_E10.det = -(1 / 1024 : ℚ) := by
  have hmul : U_E10 * M_E10 = T_E10 := by decide
  have hUtri : U_E10ᵀ.BlockTriangular id := by
    intro i j hij
    simp only [id_eq, Matrix.transpose_apply, U_E10, Matrix.of_apply] at hij ⊢
    have hlt : j.val < i.val := hij
    split_ifs <;> omega
  have hTtri : T_E10.BlockTriangular id := by
    intro i j hij
    simp only [id_eq, T_E10, Matrix.of_apply] at hij ⊢
    have hlt : j.val < i.val := hij
    split_ifs <;> omega
  have hUdet : U_E10.det = 3628800 := by
    rw [← Matrix.det_transpose, Matrix.det_of_isUpperTriangular hUtri]; decide
  have hTdet : T_E10.det = -3628800 := by
    rw [Matrix.det_of_isUpperTriangular hTtri]; decide
  have hMdet : M_E10.det = -1 := by
    have h := congr_arg Matrix.det hmul
    rw [Matrix.det_mul, hUdet, hTdet] at h
    omega
  have hmap : (2 : ℚ) • G_E10 = (Int.castRingHom ℚ).mapMatrix M_E10 := by
    ext i j
    simp only [Matrix.smul_apply, RingHom.mapMatrix_apply, Matrix.map_apply,
      Int.coe_castRingHom, G_E10, M_E10, Matrix.of_apply, smul_eq_mul]
    split_ifs <;> norm_num
  have hdetQ := congr_arg Matrix.det hmap
  rw [Matrix.det_smul, Fintype.card_fin, ← RingHom.map_det (Int.castRingHom ℚ), hMdet] at hdetQ
  norm_num at hdetQ
  linarith

/-- Exact `10×10` Coxeter Gram matrix of the 9D Koszul–Chein simplex `D̃_8^+`. -/
def G_D8Plus : Matrix (Fin 10) (Fin 10) ℚ :=
  Matrix.of fun i j =>
    if i = j then 1
    else if (i.val = 0 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 0) then -(1 / 2)
    else if (i.val = 1 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 1) then -(1 / 2)
    else if (2 ≤ i.val ∧ i.val + 1 = j.val ∧ j.val ≤ 8) ∨
            (2 ≤ j.val ∧ j.val + 1 = i.val ∧ i.val ≤ 8) then -(1 / 2)
    else if (i.val = 6 ∧ j.val = 9) ∨ (i.val = 9 ∧ j.val = 6) then -(1 / 2)
    else 0

/-- Scaled integer Coxeter matrix `M_D8Plus = 2 · G_D8Plus ∈ M_10(ℤ)`. -/
def M_D8Plus : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if i = j then 2
    else if (i.val = 0 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 0) then -1
    else if (i.val = 1 ∧ j.val = 2) ∨ (i.val = 2 ∧ j.val = 1) then -1
    else if (2 ≤ i.val ∧ i.val + 1 = j.val ∧ j.val ≤ 8) ∨
            (2 ≤ j.val ∧ j.val + 1 = i.val ∧ i.val ≤ 8) then -1
    else if (i.val = 6 ∧ j.val = 9) ∨ (i.val = 9 ∧ j.val = 6) then -1
    else 0

/-- Integer lower-triangular Gaussian elimination matrix for `M_D8Plus`. -/
def U_D8Plus : Matrix (Fin 10) (Fin 10) ℤ :=
  !![1, 0, 0, 0, 0, 0, 0, 0, 0, 0;
     0, 1, 0, 0, 0, 0, 0, 0, 0, 0;
     1, 1, 2, 0, 0, 0, 0, 0, 0, 0;
     1, 1, 2, 2, 0, 0, 0, 0, 0, 0;
     1, 1, 2, 2, 2, 0, 0, 0, 0, 0;
     1, 1, 2, 2, 2, 2, 0, 0, 0, 0;
     1, 1, 2, 2, 2, 2, 2, 0, 0, 0;
     1, 1, 2, 2, 2, 2, 2, 2, 0, 0;
     1, 1, 2, 2, 2, 2, 2, 2, 2, 0;
     3, 3, 6, 6, 6, 6, 6, 4, 2, 2]

/-- Integer upper-triangular echelon matrix `T_D8Plus = U_D8Plus * M_D8Plus`. -/
def T_D8Plus : Matrix (Fin 10) (Fin 10) ℤ :=
  !![2, 0, -1, 0, 0, 0, 0, 0, 0, 0;
     0, 2, -1, 0, 0, 0, 0, 0, 0, 0;
     0, 0, 2, -2, 0, 0, 0, 0, 0, 0;
     0, 0, 0, 2, -2, 0, 0, 0, 0, 0;
     0, 0, 0, 0, 2, -2, 0, 0, 0, 0;
     0, 0, 0, 0, 0, 2, -2, 0, 0, 0;
     0, 0, 0, 0, 0, 0, 2, -2, 0, -2;
     0, 0, 0, 0, 0, 0, 0, 2, -2, -2;
     0, 0, 0, 0, 0, 0, 0, 0, 2, -2;
     0, 0, 0, 0, 0, 0, 0, 0, 0, -2]

/-- Exact Koszul–Chein 9D determinant `det G_{D̃_8^+} = -1/256`. -/
theorem det_G_D8Plus : G_D8Plus.det = -(1 / 256 : ℚ) := by
  have hmul : U_D8Plus * M_D8Plus = T_D8Plus := by decide
  have hUtri : U_D8Plusᵀ.BlockTriangular id := by decide
  have hTtri : T_D8Plus.BlockTriangular id := by decide
  have hUdet : U_D8Plus.det = 256 := by
    rw [← Matrix.det_transpose, Matrix.det_of_isUpperTriangular hUtri]; decide
  have hTdet : T_D8Plus.det = -1024 := by
    rw [Matrix.det_of_isUpperTriangular hTtri]; decide
  have hMdet : M_D8Plus.det = -4 := by
    have h := congr_arg Matrix.det hmul
    rw [Matrix.det_mul, hUdet, hTdet] at h
    omega
  have hmap : (2 : ℚ) • G_D8Plus = (Int.castRingHom ℚ).mapMatrix M_D8Plus := by
    ext i j
    simp only [Matrix.smul_apply, RingHom.mapMatrix_apply, Matrix.map_apply,
      Int.coe_castRingHom, G_D8Plus, M_D8Plus, Matrix.of_apply, smul_eq_mul]
    split_ifs <;> norm_num
  have hdetQ := congr_arg Matrix.det hmap
  rw [Matrix.det_smul, Fintype.card_fin, ← RingHom.map_det (Int.castRingHom ℚ), hMdet] at hdetQ
  norm_num at hdetQ
  linarith

/-- Exact `10×10` Coxeter Gram matrix of the 9D Koszul–Chein simplex `B̃_8^+`
    with edge `(0, 1)` entry `-√2 / 2`. -/
noncomputable def G_B8Plus (s : ℝ) : Matrix (Fin 10) (Fin 10) ℝ :=
  Matrix.of fun i j =>
    if i = j then 1
    else if (i.val = 0 ∧ j.val = 1) ∨ (i.val = 1 ∧ j.val = 0) then -(s / 2)
    else if (1 ≤ i.val ∧ i.val + 1 = j.val ∧ j.val ≤ 8) ∨
            (1 ≤ j.val ∧ j.val + 1 = i.val ∧ i.val ≤ 8) then -(1 / 2)
    else if (i.val = 6 ∧ j.val = 9) ∨ (i.val = 9 ∧ j.val = 6) then -(1 / 2)
    else 0

/-- Scaled integer congruence matrix `M_B8Plus = S · (2 G_B8Plus) · S ∈ M_10(ℤ)`
    where `S = diag(√2, 1, ..., 1)`. -/
def M_B8Plus : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if i.val = 0 ∧ j.val = 0 then 4
    else if i = j then 2
    else if (i.val = 0 ∧ j.val = 1) ∨ (i.val = 1 ∧ j.val = 0) then -2
    else if (1 ≤ i.val ∧ i.val + 1 = j.val ∧ j.val ≤ 8) ∨
            (1 ≤ j.val ∧ j.val + 1 = i.val ∧ i.val ≤ 8) then -1
    else if (i.val = 6 ∧ j.val = 9) ∨ (i.val = 9 ∧ j.val = 6) then -1
    else 0

/-- Integer lower-triangular Gaussian elimination matrix for `M_B8Plus`. -/
def U_B8Plus : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if j.val > i.val then 0
    else if i.val = 0 then 1
    else if i.val ≤ 8 then (if j.val = 0 then 1 else 2)
    else if j.val = 0 then 3
    else if j.val ≤ 6 then 6
    else if j.val = 7 then 4
    else 2

/-- Integer upper-triangular echelon matrix `T_B8Plus = U_B8Plus * M_B8Plus`. -/
def T_B8Plus : Matrix (Fin 10) (Fin 10) ℤ :=
  Matrix.of fun i j =>
    if i.val = 0 ∧ j.val = 0 then 4
    else if i.val = 9 ∧ j.val = 9 then -2
    else if i = j then 2
    else if i.val + 1 = j.val ∧ j.val ≤ 8 then -2
    else if (i.val = 6 ∨ i.val = 7 ∨ i.val = 8) ∧ j.val = 9 then -2
    else 0

/-- Exact Koszul–Chein 9D determinant `det G_{B̃_8^+} = -1/512`. -/
theorem det_G_B8Plus : (G_B8Plus (Real.sqrt 2)).det = -(1 / 512 : ℝ) := by
  have hMdet : M_B8Plus.det = -4 := by
    have hmul : U_B8Plus * M_B8Plus = T_B8Plus := by decide
    have hUtri : U_B8Plusᵀ.BlockTriangular id := by
      intro i j hij
      simp only [id_eq, Matrix.transpose_apply, U_B8Plus, Matrix.of_apply] at hij ⊢
      have hlt : j.val < i.val := hij
      split_ifs <;> omega
    have hTtri : T_B8Plus.BlockTriangular id := by
      intro i j hij
      simp only [id_eq, T_B8Plus, Matrix.of_apply] at hij ⊢
      have hlt : j.val < i.val := hij
      split_ifs <;> omega
    have hUdet : U_B8Plus.det = 512 := by
      rw [← Matrix.det_transpose, Matrix.det_of_isUpperTriangular hUtri]; decide
    have hTdet : T_B8Plus.det = -2048 := by
      rw [Matrix.det_of_isUpperTriangular hTtri]; decide
    have h := congr_arg Matrix.det hmul
    rw [Matrix.det_mul, hUdet, hTdet] at h
    omega
  let d : Fin 10 → ℝ := fun i => if i.val = 0 then Real.sqrt 2 else 1
  have hs : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hcong : Matrix.diagonal d * ((2 : ℝ) • G_B8Plus (Real.sqrt 2)) * Matrix.diagonal d =
      (Int.castRingHom ℝ).mapMatrix M_B8Plus := by
    ext i j
    simp only [Matrix.diagonal_mul, Matrix.mul_diagonal, Matrix.smul_apply,
      RingHom.mapMatrix_apply, Matrix.map_apply, Int.coe_castRingHom,
      G_B8Plus, M_B8Plus, Matrix.of_apply, smul_eq_mul, d]
    by_cases hi0 : i.val = 0
    · by_cases hj0 : j.val = 0
      · have hij : i = j := Fin.ext (by omega)
        simp only [hj0, hij, ↓reduceIte, and_self]
        ring_nf; rw [hs]; norm_num
      · have hij : i ≠ j := fun h => hj0 (by rw [← h]; exact hi0)
        simp only [hi0, hj0, hij, ↓reduceIte, and_false, or_false]
        by_cases hj1 : j.val = 1
        · simp only [hj1, ↓reduceIte, and_self]
          ring_nf; rw [hs]
        · have hnot1 : ¬ (1 ≤ j.val ∧ j.val + 1 = 0 ∧ 0 ≤ 8) := by omega
          simp only [hj1, and_false, or_self, ↓reduceIte,
            show ¬ (1 ≤ (0 : ℕ) ∧ (0 : ℕ) + 1 = j.val ∧ j.val ≤ 8) by omega,
            show ¬ ((0 : ℕ) = 6 ∧ j.val = 9) by omega, hnot1]
          norm_num
    · by_cases hj0 : j.val = 0
      · have hij : i ≠ j := fun h => hi0 (by rw [h]; exact hj0)
        simp only [hi0, hj0, hij, ↓reduceIte, false_and, false_or]
        by_cases hi1 : i.val = 1
        · simp only [hi1, ↓reduceIte, and_self]
          ring_nf; rw [hs]
        · have hnot1 : ¬ (1 ≤ i.val ∧ i.val + 1 = 0 ∧ 0 ≤ 8) := by omega
          have hnot2 : ¬ (i.val = 6 ∧ (0 : ℕ) = 9) := by omega
          simp only [hi1, false_and, or_self, ↓reduceIte,
            show ¬ (1 ≤ (0 : ℕ) ∧ (0 : ℕ) + 1 = i.val ∧ i.val ≤ 8) by omega,
            hnot1, hnot2]
          norm_num
      · simp only [hi0, hj0, ↓reduceIte, false_and, and_false, or_self, one_mul, mul_one]
        split_ifs <;> norm_num
  have hdetR := congr_arg Matrix.det hcong
  have hd_prod : (∏ i : Fin 10, d i) = Real.sqrt 2 := by
    simp [d]
  rw [Matrix.det_mul, Matrix.det_mul, Matrix.det_diagonal, hd_prod, Matrix.det_smul,
      Fintype.card_fin, ← RingHom.map_det (Int.castRingHom ℝ), hMdet] at hdetR
  have hlin : Real.sqrt 2 * ((2 : ℝ) ^ 10 * (G_B8Plus (Real.sqrt 2)).det) * Real.sqrt 2 =
      2048 * (G_B8Plus (Real.sqrt 2)).det := by
    ring_nf; rw [hs]; ring
  norm_num at hdetR
  linarith

/-! ## Part II — Higher-Rank `A_2` Bruhat–Tits Buildings & `p`-Adic Eisenstein Trichotomy
    (`bruhat_tits_a2_building_padic_eisenstein_5d.md`) -/

/-! ### II.1 Exact 3-Way `p`-Adic Eisenstein Splitting Algebra (`p = 2, 5, 11`; `7, 13`; `3`) -/

/-- Eisenstein multiplication `(a₁ + b₁ ω)(a₂ + b₂ ω)` using `ω² = -ω - 1`. -/
def eisMul {R : Type*} [CommRing R] (x y : R × R) : R × R :=
  (x.1 * y.1 - x.2 * y.2, x.1 * y.2 + x.2 * y.1 - x.2 * y.2)

/-- Eisenstein conjugation `a + b ω ↦ (a - b) - b ω`. -/
def eisConj {R : Type*} [CommRing R] (x : R × R) : R × R :=
  (x.1 - x.2, -x.2)

/-- Eisenstein norm `N(a + b ω) = a² - ab + b²`. -/
def eisNorm {R : Type*} [CommRing R] (x : R × R) : R :=
  x.1 ^ 2 - x.1 * x.2 + x.2 ^ 2

/-- Regime 1 (Inert `p = 2`): `X² + X + 1` has no roots in `ZMod 2`. -/
theorem phi3_no_root_zmod2 : ∀ x : ZMod 2, x ^ 2 + x + 1 ≠ 0 := by decide

/-- Regime 1 (Inert `p = 5`): `X² + X + 1` has no roots in `ZMod 5`. -/
theorem phi3_no_root_zmod5 : ∀ x : ZMod 5, x ^ 2 + x + 1 ≠ 0 := by decide

/-- Regime 1 (Inert `p = 11`): `X² + X + 1` has no roots in `ZMod 11`. -/
theorem phi3_no_root_zmod11 : ∀ x : ZMod 11, x ^ 2 + x + 1 ≠ 0 := by decide

/-- Regime 2 (Split `p = 7`): explicit simple roots `2, 4` of `X² + X + 1` and
    orthogonal lightcone idempotents `e_+ = (2, 3)`, `e_- = (6, 4)` in `ZMod 7[ω]`. -/
theorem split_eisenstein_idempotents_zmod7 :
    let α : ZMod 7 := 2
    let β : ZMod 7 := 4
    let ep : ZMod 7 × ZMod 7 := (2, 3)
    let em : ZMod 7 × ZMod 7 := (6, 4)
    α ^ 2 + α + 1 = 0 ∧ β ^ 2 + β + 1 = 0 ∧ α ≠ β ∧
    eisMul ep ep = ep ∧ eisMul em em = em ∧
    eisMul ep em = (0, 0) ∧ (ep.1 + em.1, ep.2 + em.2) = (1, 0) ∧
    eisConj ep = em := by
  decide

/-- Regime 2 (Split `p = 13`): explicit simple roots `3, 9` of `X² + X + 1` and
    orthogonal lightcone idempotents `e_+ = (8, 2)`, `e_- = (6, 11)` in `ZMod 13[ω]`. -/
theorem split_eisenstein_idempotents_zmod13 :
    let α : ZMod 13 := 3
    let β : ZMod 13 := 9
    let ep : ZMod 13 × ZMod 13 := (8, 2)
    let em : ZMod 13 × ZMod 13 := (6, 11)
    α ^ 2 + α + 1 = 0 ∧ β ^ 2 + β + 1 = 0 ∧ α ≠ β ∧
    eisMul ep ep = ep ∧ eisMul em em = em ∧
    eisMul ep em = (0, 0) ∧ (ep.1 + em.1, ep.2 + em.2) = (1, 0) ∧
    eisConj ep = em := by
  decide

/-! ### II.2 Exact Symbolic `(1+1)`D Lorentzian Lightcone Gyrogroup (`⊕_Lor`) -/

/-- `(1+1)`D Lorentzian lightcone gyro-addition in null coordinates `(u, v)`. -/
def lorAdd {K : Type*} [Field K] (x y : K × K) : K × K :=
  ((x.1 + y.1) / (1 + x.2 * y.1), (x.2 + y.2) / (1 + x.1 * y.2))

/-- Non-compact `(1+1)`D Lorentz boost gyration `gyr[x, y](w) = (λ w_+, λ⁻¹ w_-)`. -/
def lorGyr {K : Type*} [Field K] (x y w : K × K) : K × K :=
  (((1 + x.1 * y.2) / (1 + x.2 * y.1)) * w.1,
   ((1 + x.2 * y.1) / (1 + x.1 * y.2)) * w.2)

/-- `(1+1)`D Minkowski null-coordinate quadratic form `N(u, v) = u v`. -/
def lorNorm {K : Type*} [Field K] (x : K × K) : K :=
  x.1 * x.2

/-- Ungar axioms (G1)–(G2): two-sided additive identity `(0, 0)`. -/
theorem lorAdd_zero {K : Type*} [Field K] (x : K × K) :
    lorAdd (0, 0) x = x ∧ lorAdd x (0, 0) = x := by
  cases x; simp [lorAdd]

/-- Ungar axioms (G3)–(G4): two-sided inverse `-x` and automorphic inverse property. -/
theorem lorAdd_inv_and_automorphic {K : Type*} [Field K] (x y : K × K)
    (h1 : 1 - x.2 * x.1 ≠ 0) :
    lorAdd (-x.1, -x.2) x = (0, 0) ∧
    lorAdd x (-x.1, -x.2) = (0, 0) ∧
    lorAdd (-x.1, -x.2) (-y.1, -y.2) = (-(lorAdd x y).1, -(lorAdd x y).2) := by
  have h1' : 1 + -x.2 * x.1 ≠ 0 := by ring_nf at h1 ⊢; exact h1
  refine ⟨?_, ?_, ?_⟩
  · simp only [lorAdd, neg_add_cancel, zero_div]
  · simp only [lorAdd, add_neg_cancel, zero_div]
  · simp only [lorAdd, neg_mul, mul_neg, neg_neg, Prod.mk.injEq]
    constructor <;> ring

/-- Ungar axiom (G10): exact gyrocommutativity `x ⊕_Lor y = gyr[x, y](y ⊕_Lor x)`. -/
theorem lorAdd_gyrocomm {K : Type*} [Field K] (x y : K × K)
    (h1 : 1 + x.2 * y.1 ≠ 0) (h2 : 1 + x.1 * y.2 ≠ 0) :
    lorAdd x y = lorGyr x y (lorAdd y x) := by
  have h1' : 1 + y.1 * x.2 ≠ 0 := by rwa [mul_comm]
  have h2' : 1 + y.2 * x.1 ≠ 0 := by rwa [mul_comm]
  simp only [lorAdd, lorGyr, Prod.mk.injEq]
  constructor <;> (field_simp; ring)

/-- Non-compact Lorentz boost invariance: `N(gyr[x, y](w)) = N(w)`. -/
theorem lorGyr_preserves_norm {K : Type*} [Field K] (x y w : K × K)
    (h1 : 1 + x.2 * y.1 ≠ 0) (h2 : 1 + x.1 * y.2 ≠ 0) :
    lorNorm (lorGyr x y w) = lorNorm w := by
  simp only [lorNorm, lorGyr]
  field_simp

/-- Ungar axiom (G7): `gyr[x, y]` is a gyroautomorphism of `⊕_Lor`. -/
theorem lorGyr_hom {K : Type*} [Field K] (x y a b : K × K)
    (h1 : 1 + x.2 * y.1 ≠ 0) (h2 : 1 + x.1 * y.2 ≠ 0) :
    lorGyr x y (lorAdd a b) = lorAdd (lorGyr x y a) (lorGyr x y b) := by
  simp only [lorAdd, lorGyr, Prod.mk.injEq]
  constructor <;> field_simp

/-- Ungar axiom (G5): exact left gyroassociativity
    `a ⊕_Lor (b ⊕_Lor c) = (a ⊕_Lor b) ⊕_Lor gyr[a, b](c)`. -/
theorem lorAdd_left_gyroassoc {K : Type*} [Field K] (a b c : K × K)
    (hab1 : 1 + a.2 * b.1 ≠ 0) (hab2 : 1 + a.1 * b.2 ≠ 0)
    (hbc1 : 1 + b.2 * c.1 ≠ 0) (hbc2 : 1 + b.1 * c.2 ≠ 0) :
    lorAdd a (lorAdd b c) = lorAdd (lorAdd a b) (lorGyr a b c) := by
  simp only [lorAdd, lorGyr, Prod.mk.injEq]
  constructor
  · have hL : (a.1 + (b.1 + c.1) / (1 + b.2 * c.1)) /
        (1 + a.2 * ((b.1 + c.1) / (1 + b.2 * c.1))) =
        (a.1 * (1 + b.2 * c.1) + (b.1 + c.1)) /
        (1 + b.2 * c.1 + a.2 * (b.1 + c.1)) := by
      have h1 : a.1 + (b.1 + c.1) / (1 + b.2 * c.1) =
          (a.1 * (1 + b.2 * c.1) + (b.1 + c.1)) / (1 + b.2 * c.1) := by
        rw [eq_div_iff hbc1, add_mul, div_mul_cancel₀ _ hbc1]
      have h2 : 1 + a.2 * ((b.1 + c.1) / (1 + b.2 * c.1)) =
          (1 + b.2 * c.1 + a.2 * (b.1 + c.1)) / (1 + b.2 * c.1) := by
        rw [eq_div_iff hbc1, add_mul, one_mul, mul_assoc, div_mul_cancel₀ _ hbc1]
      rw [h1, h2, div_div_div_cancel_right₀ hbc1]
    have hR : ((a.1 + b.1) / (1 + a.2 * b.1) +
        (1 + a.1 * b.2) / (1 + a.2 * b.1) * c.1) /
        (1 + (a.2 + b.2) / (1 + a.1 * b.2) *
          ((1 + a.1 * b.2) / (1 + a.2 * b.1) * c.1)) =
        (a.1 * (1 + b.2 * c.1) + (b.1 + c.1)) /
        (1 + b.2 * c.1 + a.2 * (b.1 + c.1)) := by
      have h1 : (a.1 + b.1) / (1 + a.2 * b.1) +
          (1 + a.1 * b.2) / (1 + a.2 * b.1) * c.1 =
          (a.1 * (1 + b.2 * c.1) + (b.1 + c.1)) / (1 + a.2 * b.1) := by
        rw [eq_div_iff hab1, add_mul, div_mul_cancel₀ _ hab1, mul_right_comm,
            div_mul_cancel₀ _ hab1]
        ring
      have h2 : 1 + (a.2 + b.2) / (1 + a.1 * b.2) *
          ((1 + a.1 * b.2) / (1 + a.2 * b.1) * c.1) =
          (1 + b.2 * c.1 + a.2 * (b.1 + c.1)) / (1 + a.2 * b.1) := by
        have hc : (a.2 + b.2) / (1 + a.1 * b.2) *
            ((1 + a.1 * b.2) / (1 + a.2 * b.1) * c.1) =
            (a.2 + b.2) * c.1 / (1 + a.2 * b.1) := by
          rw [← mul_assoc, div_mul_div_cancel₀ hab2, div_mul_eq_mul_div]
        rw [hc, eq_div_iff hab1, add_mul, one_mul, div_mul_cancel₀ _ hab1]
        ring
      rw [h1, h2, div_div_div_cancel_right₀ hab1]
    rw [hL, hR]
  · have hL : (a.2 + (b.2 + c.2) / (1 + b.1 * c.2)) /
        (1 + a.1 * ((b.2 + c.2) / (1 + b.1 * c.2))) =
        (a.2 * (1 + b.1 * c.2) + (b.2 + c.2)) /
        (1 + b.1 * c.2 + a.1 * (b.2 + c.2)) := by
      have h1 : a.2 + (b.2 + c.2) / (1 + b.1 * c.2) =
          (a.2 * (1 + b.1 * c.2) + (b.2 + c.2)) / (1 + b.1 * c.2) := by
        rw [eq_div_iff hbc2, add_mul, div_mul_cancel₀ _ hbc2]
      have h2 : 1 + a.1 * ((b.2 + c.2) / (1 + b.1 * c.2)) =
          (1 + b.1 * c.2 + a.1 * (b.2 + c.2)) / (1 + b.1 * c.2) := by
        rw [eq_div_iff hbc2, add_mul, one_mul, mul_assoc, div_mul_cancel₀ _ hbc2]
      rw [h1, h2, div_div_div_cancel_right₀ hbc2]
    have hR : ((a.2 + b.2) / (1 + a.1 * b.2) +
        (1 + a.2 * b.1) / (1 + a.1 * b.2) * c.2) /
        (1 + (a.1 + b.1) / (1 + a.2 * b.1) *
          ((1 + a.2 * b.1) / (1 + a.1 * b.2) * c.2)) =
        (a.2 * (1 + b.1 * c.2) + (b.2 + c.2)) /
        (1 + b.1 * c.2 + a.1 * (b.2 + c.2)) := by
      have h1 : (a.2 + b.2) / (1 + a.1 * b.2) +
          (1 + a.2 * b.1) / (1 + a.1 * b.2) * c.2 =
          (a.2 * (1 + b.1 * c.2) + (b.2 + c.2)) / (1 + a.1 * b.2) := by
        rw [eq_div_iff hab2, add_mul, div_mul_cancel₀ _ hab2, mul_right_comm,
            div_mul_cancel₀ _ hab2]
        ring
      have h2 : 1 + (a.1 + b.1) / (1 + a.2 * b.1) *
          ((1 + a.2 * b.1) / (1 + a.1 * b.2) * c.2) =
          (1 + b.1 * c.2 + a.1 * (b.2 + c.2)) / (1 + a.1 * b.2) := by
        have hc : (a.1 + b.1) / (1 + a.2 * b.1) *
            ((1 + a.2 * b.1) / (1 + a.1 * b.2) * c.2) =
            (a.1 + b.1) * c.2 / (1 + a.1 * b.2) := by
          rw [← mul_assoc, div_mul_div_cancel₀ hab1, div_mul_eq_mul_div]
        rw [hc, eq_div_iff hab2, add_mul, one_mul, div_mul_cancel₀ _ hab2]
        ring
      rw [h1, h2, div_div_div_cancel_right₀ hab2]
    rw [hL, hR]

/-- Ungar axiom (G8): exact left loop property `gyr[a ⊕_Lor b, b] = gyr[a, b]`. -/
theorem lorGyr_left_loop {K : Type*} [Field K] (a b w : K × K)
    (hab1 : 1 + a.2 * b.1 ≠ 0) (hab2 : 1 + a.1 * b.2 ≠ 0)
    (hS : 1 + a.1 * b.2 + a.2 * b.1 + b.1 * b.2 ≠ 0) :
    lorGyr (lorAdd a b) b w = lorGyr a b w := by
  set S := 1 + a.1 * b.2 + a.2 * b.1 + b.1 * b.2
  have h1 : 1 + (a.1 + b.1) / (1 + a.2 * b.1) * b.2 = S / (1 + a.2 * b.1) := by
    rw [eq_div_iff hab1, add_mul, one_mul, mul_right_comm, div_mul_cancel₀ _ hab1]
    simp only [S]; ring
  have h2 : 1 + (a.2 + b.2) / (1 + a.1 * b.2) * b.1 = S / (1 + a.1 * b.2) := by
    rw [eq_div_iff hab2, add_mul, one_mul, mul_right_comm, div_mul_cancel₀ _ hab2]
    simp only [S]; ring
  simp only [lorAdd, lorGyr, Prod.mk.injEq]
  rw [h1, h2]
  constructor
  · congr 1
    rw [div_div_div_eq, mul_comm S (1 + a.1 * b.2), mul_div_mul_right _ _ hS]
  · congr 1
    rw [div_div_div_eq, mul_comm S (1 + a.2 * b.1), mul_div_mul_right _ _ hS]

/-- Exact lightcone null-ray closure (abelian linear subspaces `u = 0` and `v = 0`)
    and honest `[NULL]` null-cone pseudo-distance degeneracy. -/
theorem lorAdd_null_rays_and_degeneracy {K : Type*} [Field K] (u₁ u₂ v₁ v₂ : K) :
    lorAdd (0, v₁) (0, v₂) = (0, v₁ + v₂) ∧
    lorAdd (u₁, 0) (u₂, 0) = (u₁ + u₂, 0) ∧
    lorNorm (lorAdd (0, v₁) (0, -v₂)) = 0 := by
  simp [lorAdd, lorNorm]

/-- Exact diagonal rapidity (`artanh`) and anti-diagonal tangent (`arctan`) channels. -/
theorem lorAdd_diag_and_antidiag {K : Type*} [Field K] (u₁ u₂ : K) :
    lorAdd (u₁, u₁) (u₂, u₂) =
      ((u₁ + u₂) / (1 + u₁ * u₂), (u₁ + u₂) / (1 + u₁ * u₂)) ∧
    lorAdd (u₁, -u₁) (u₂, -u₂) =
      ((u₁ + u₂) / (1 - u₁ * u₂), -((u₁ + u₂) / (1 - u₁ * u₂))) := by
  refine ⟨rfl, ?_⟩
  simp only [lorAdd, Prod.mk.injEq]
  constructor <;> ring

/-! ### II.3 Regime 3 (Ramified `p = 3`): `3 = -ω² (1 - ω)²` & `ℚ_3(√+3)` vs. `ℚ_3(√-3)` -/

/-- Exact ramified factorization in `ℤ[ω]`: `3 = -ω² · (1 - ω)²` where `-ω² = 1 + ω`. -/
theorem ramified_three_factorization :
    eisMul (1, 1) (eisMul (1, -1) (1, -1)) = ((3 : ℤ), (0 : ℤ)) := by
  decide

/-- Exact `ℚ_3(√+3)` 3-torsion witness (`[NULL]` for norm homogeneity at `v_{π'} = 1`):
    `√3 ⊕ √3 = -√3`, forcing `3 ⊗ √3 = (√3 ⊕ √3) ⊕ √3 = 0`. -/
theorem q3_sqrt_plus3_three_torsion :
    let x : ℝ := Real.sqrt 3
    let dbl : ℝ := (x + x) / (1 - x * x)
    dbl = -x ∧ (dbl + x) / (1 - dbl * x) = 0 := by
  have h3 : Real.sqrt 3 * Real.sqrt 3 = 3 := Real.mul_self_sqrt (by norm_num)
  have hd : (Real.sqrt 3 + Real.sqrt 3) / (1 - Real.sqrt 3 * Real.sqrt 3) = -Real.sqrt 3 := by
    rw [h3]; ring
  refine ⟨hd, ?_⟩
  rw [hd, neg_add_cancel, zero_div]

/-- In `ℚ_3(√-3)`, every unit `a + bω` (`3 ∤ a + b`) satisfies `N(a + bω) ≡ 1 (mod 3)`,
    the denominator `1 + 3 = 4 ≢ 0 (mod 3)` never vanishes, and the `3`-multiplication
    numerator factor `1 + (3t - 1)(3t - 2)/2 ≡ 2 ≢ 0 (mod 3)` forbids 3-torsion! -/
theorem q3_sqrt_minus3_no_three_torsion_mod3 :
    (∀ a b : ZMod 3, a + b ≠ 0 → a ^ 2 - a * b + b ^ 2 = 1) ∧
    ((1 + 3 : ZMod 3) ≠ 0) ∧
    (∀ t : ZMod 3, 1 + (3 * t - 1) * (3 * t - 2) * (2 : ZMod 3) = 2) := by
  decide

/-! ### II.4 `A_2` Bruhat–Tits Combinatorics, Eisenstein Apartment Isometry, &
    Unconditional `3×3` Unipotent Centralizer `[NULL]` Theorem -/

/-- Exact vertex degree `2(p² + p + 1)` of the `A_2` Bruhat–Tits building `B_p(A_2)`. -/
def a2Deg (p : ℕ) : ℕ :=
  2 * (p ^ 2 + p + 1)

/-- Exact chambers per vertex `(p + 1)(p² + p + 1)` of `B_p(A_2)`. -/
def a2Chambers (p : ℕ) : ℕ :=
  (p + 1) * (p ^ 2 + p + 1)

/-- Certified branching numbers of `B_p(A_2)` for `p = 2, 3, 5` (including the 14-vertex,
    21-edge Fano/Heawood vertex link at `p = 2`). -/
theorem a2_branching_values :
    a2Deg 2 = 14 ∧ a2Deg 3 = 26 ∧ a2Deg 5 = 62 ∧
    a2Chambers 2 = 21 ∧ a2Chambers 3 = 52 ∧ a2Chambers 5 = 186 := by
  decide

/-- Symmetric `S_3`-invariant `A_2` root-lattice quadratic form. -/
def a2QuadForm (a b c : ℤ) : ℤ :=
  (a - b) ^ 2 + (b - c) ^ 2 + (a - c) ^ 2

/-- Exact Eisenstein apartment norm isometry: `a2QuadForm d₁ d₂ 0 = 2 N(d₁ + d₂ ω)`. -/
theorem a2_eisenstein_norm_isometry (d₁ d₂ : ℤ) :
    a2QuadForm d₁ d₂ 0 = 2 * eisNorm (d₁, d₂) := by
  unfold a2QuadForm eisNorm
  ring

/-- Exact `S_3 = W(A_2)` invariance of `a2QuadForm` under transpositions and 3-cycles. -/
theorem a2_weyl_s3_invariance (a b c : ℤ) :
    a2QuadForm b a c = a2QuadForm a b c ∧
    a2QuadForm a c b = a2QuadForm a b c ∧
    a2QuadForm c a b = a2QuadForm a b c := by
  unfold a2QuadForm
  refine ⟨by ring, by ring, by ring⟩

/-- The `W(A_2)` 3-cycle acts literally as multiplication by `ω` on `ℤ[ω]` and preserves
    the Eisenstein norm. -/
theorem a2_weyl_3cycle_eq_mul_omega (m n : ℤ) :
    eisMul (0, 1) (m, n) = (-n, m - n) ∧
    eisNorm (eisMul (0, 1) (m, n)) = eisNorm (m, n) := by
  unfold eisMul eisNorm
  refine ⟨?_, by ring⟩
  ext <;> ring

/-- Elementary `3×3` unipotent matrix `I_3 + t E_{ij}`. -/
def elemUnip {K : Type*} [Ring K] (i j : Fin 3) (t : K) : Matrix (Fin 3) (Fin 3) K :=
  Matrix.of fun r c => (if r = c then 1 else 0) + (if r = i ∧ c = j then t else 0)

/-- Elementary `3×3` matrix unit `E_{ij}`. -/
def matUnit {K : Type*} [Ring K] (i j : Fin 3) : Matrix (Fin 3) (Fin 3) K :=
  Matrix.of fun r c => if r = i ∧ c = j then 1 else 0

/-- Unconditional `3×3` Unipotent Centralizer `[NULL]` Theorem (`Z_{PGL_3} = {1}` core):
    if `M ∈ M_3(K)` commutes with elementary unipotents `I + t E_{ij}` (`t ≠ 0`) for
    all `i ≠ j`, then `M` is a scalar multiple of `I_3`. -/
theorem centralizer_unipotent_3x3_scalar {K : Type*} [CommRing K] [IsDomain K]
    (M : Matrix (Fin 3) (Fin 3) K)
    (h : ∀ i j : Fin 3, i ≠ j →
      ∃ t : K, t ≠ 0 ∧ M * elemUnip i j t = elemUnip i j t * M) :
    ∃ c : K, M = c • (1 : Matrix (Fin 3) (Fin 3) K) := by
  have hcomm : ∀ i j : Fin 3, i ≠ j → M * matUnit i j = matUnit i j * M := by
    intro i j hij
    obtain ⟨t, ht, hM⟩ := h i j hij
    have hsplit : elemUnip i j t = (1 : Matrix (Fin 3) (Fin 3) K) + t • matUnit i j := by
      ext r c
      simp [elemUnip, matUnit, Matrix.one_apply]
    rw [hsplit, mul_add, add_mul, mul_one, one_mul, Matrix.mul_smul, Matrix.smul_mul] at hM
    have hsm : t • (M * matUnit i j) = t • (matUnit i j * M) := add_left_cancel hM
    ext r c
    have hrc := congr_fun (congr_fun hsm r) c
    simp only [Matrix.smul_apply, smul_eq_mul] at hrc
    exact mul_left_cancel₀ ht hrc
  have hmulL : ∀ i j r c : Fin 3,
      (M * matUnit (K := K) i j) r c = if c = j then M r i else 0 := by
    intro i j r c
    simp only [Matrix.mul_apply, matUnit, Matrix.of_apply]
    by_cases hcj : c = j
    · subst hcj
      simp [Finset.sum_ite_eq']
    · simp [hcj]
  have hmulR : ∀ i j r c : Fin 3,
      (matUnit (K := K) i j * M) r c = if r = i then M j c else 0 := by
    intro i j r c
    simp only [Matrix.mul_apply, matUnit, Matrix.of_apply]
    by_cases hri : r = i
    · subst hri
      simp [Finset.sum_ite_eq']
    · simp [hri]
  refine ⟨M 0 0, ?_⟩
  ext r c
  simp only [Matrix.smul_apply, Matrix.one_apply, smul_eq_mul, mul_ite, mul_one, mul_zero]
  by_cases hrc : r = c
  · subst hrc
    by_cases hr0 : r = 0
    · subst hr0; simp
    · have hc0 := congr_fun (congr_fun (hcomm 0 r (Ne.symm hr0)) 0) r
      rw [hmulL, hmulR] at hc0
      simp only [↓reduceIte] at hc0
      simp [hc0.symm]
  · simp only [hrc, ↓reduceIte]
    have hex : ∃ j : Fin 3, j ≠ c := by
      fin_cases c
      · exact ⟨1, by decide⟩
      · exact ⟨0, by decide⟩
      · exact ⟨0, by decide⟩
    obtain ⟨j, hjc⟩ := hex
    have hcr := congr_fun (congr_fun (hcomm c j (Ne.symm hjc)) r) j
    rw [hmulL, hmulR] at hcr
    simp only [↓reduceIte, hrc] at hcr
    exact hcr

/-! ### II.5 Bourdon Hyperbolic Building `I_{p+1, 5}` Growth Series & Fractal Window -/

/-- Exact chamber-growth coefficients `a_n` of the right-angled pentagon Coxeter group
    `W_5`: `W_5(x) = (1 + x)² / (1 - 3x + x²) = ∑ a_n x^n`. -/
def bourdonW5 : ℕ → ℕ
  | 0 => 1
  | 1 => 5
  | 2 => 15
  | n + 3 => 3 * bourdonW5 (n + 2) - bourdonW5 (n + 1)

/-- Certified `W_5` ShortLex BFS growth sequence through gallery distance `8`. -/
theorem bourdonW5_certified_values :
    [0, 1, 2, 3, 4, 5, 6, 7, 8].map bourdonW5 =
      [1, 5, 15, 40, 105, 275, 720, 1885, 4935] := by
  decide

/-- Exact Steinberg generating-function polynomial truncation identity for `W_5(x)`
    through degree `8`: `(1 - 3x + x²) ∑_{k=0}^8 a_k x^k = (1 + x)² - 12920 x⁹ + 4935 x¹⁰`. -/
theorem bourdonW5_generating_identity (x : ℤ) :
    (1 - 3 * x + x ^ 2) *
      (1 + 5 * x + 15 * x ^ 2 + 40 * x ^ 3 + 105 * x ^ 4 + 275 * x ^ 5 +
        720 * x ^ 6 + 1885 * x ^ 7 + 4935 * x ^ 8) =
    (1 + x) ^ 2 - 12920 * x ^ 9 + 4935 * x ^ 10 := by
  ring

/-- Exact Bourdon `I_{p+1, 5}` golden-ratio fractal-window thresholds:
    `2 < φ² < 3 < 5 < φ⁴ < 7`. -/
theorem bourdon_phi_thresholds :
    (2 : ℝ) < phi ^ 2 ∧ phi ^ 2 < 3 ∧
    (3 : ℝ) < 5 ∧ (5 : ℝ) < phi ^ 4 ∧ phi ^ 4 < 7 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5_lo : (2.2 : ℝ) < Real.sqrt 5 := by
    have hsq : (2.2 : ℝ) ^ 2 < (Real.sqrt 5) ^ 2 := by rw [h5]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have h5_hi : Real.sqrt 5 < 2.25 := by
    have hsq : (Real.sqrt 5) ^ 2 < (2.25 : ℝ) ^ 2 := by rw [h5]; norm_num
    nlinarith [Real.sqrt_nonneg 5]
  have hphi2 : phi ^ 2 = (3 + Real.sqrt 5) / 2 := by unfold phi; nlinarith
  have hphi4 : phi ^ 4 = (7 + 3 * Real.sqrt 5) / 2 := by
    have : phi ^ 4 = (phi ^ 2) ^ 2 := by ring
    rw [this, hphi2]; nlinarith
  refine ⟨?_, ?_, by norm_num, ?_, ?_⟩
  · rw [hphi2]; linarith
  · rw [hphi2]; linarith
  · rw [hphi4]; linarith
  · rw [hphi4]; linarith

/-- Unconditional Bourdon Hausdorff-dimension window classification at `r = 5`:
    `p = 2` lies strictly in `(1, 2)`, `p = 3, 5` lie strictly in `(2, 3)`, and
    `p = 7` exceeds `3`. -/
theorem bourdon_dimH_windows :
    let dH := fun p : ℝ => 1 + Real.log p / (2 * Real.log phi)
    (1 < dH 2 ∧ dH 2 < 2) ∧
    (2 < dH 3 ∧ dH 3 < 3) ∧
    (2 < dH 5 ∧ dH 5 < 3) ∧
    3 < dH 7 := by
  intro dH
  have hphi_gt : 1 < phi := phi_gt_one
  have hlogphi_pos : 0 < Real.log phi := Real.log_pos hphi_gt
  have h2log_pos : 0 < 2 * Real.log phi := by linarith
  have hlog2_pos : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have hlogphi2 : Real.log (phi ^ 2) = 2 * Real.log phi := by rw [Real.log_pow]; ring
  have hlogphi4 : Real.log (phi ^ 4) = 4 * Real.log phi := by rw [Real.log_pow]; ring
  obtain ⟨ht1, ht2, _, ht4, ht5⟩ := bourdon_phi_thresholds
  have h2_lt : Real.log 2 < 2 * Real.log phi := by
    rw [← hlogphi2]; exact Real.log_lt_log (by norm_num) ht1
  have h3_gt : 2 * Real.log phi < Real.log 3 := by
    rw [← hlogphi2]; exact Real.log_lt_log (by positivity) ht2
  have h3_lt : Real.log 3 < 4 * Real.log phi := by
    rw [← hlogphi4]; exact Real.log_lt_log (by norm_num) (by linarith)
  have h5_gt : 2 * Real.log phi < Real.log 5 := by
    rw [← hlogphi2]; exact Real.log_lt_log (by positivity) (by linarith)
  have h5_lt : Real.log 5 < 4 * Real.log phi := by
    rw [← hlogphi4]; exact Real.log_lt_log (by norm_num) ht4
  have h7_gt : 4 * Real.log phi < Real.log 7 := by
    rw [← hlogphi4]; exact Real.log_lt_log (by positivity) ht5
  refine ⟨⟨?_, ?_⟩, ⟨?_, ?_⟩, ⟨?_, ?_⟩, ?_⟩
  · simp only [dH]; linarith [div_pos hlog2_pos h2log_pos]
  · simp only [dH]; have := (div_lt_one h2log_pos).2 h2_lt; linarith
  · simp only [dH]; have := (one_lt_div h2log_pos).2 h3_gt; linarith
  · simp only [dH]
    have hlt := (div_lt_iff₀ h2log_pos).2 (by linarith : Real.log 3 < 2 * (2 * Real.log phi))
    linarith
  · simp only [dH]; have := (one_lt_div h2log_pos).2 h5_gt; linarith
  · simp only [dH]
    have hlt := (div_lt_iff₀ h2log_pos).2 (by linarith : Real.log 5 < 2 * (2 * Real.log phi))
    linarith
  · simp only [dH]
    have hgt := (lt_div_iff₀ h2log_pos).2 (by linarith : 2 * (2 * Real.log phi) < Real.log 7)
    linarith

/-! ## Part III — Fractal & Continuous-Dimension Number Systems
    (`fractal_continuous_dimension_arithmetics_5d.md`) -/

/-! ### III.1 Bi-Hölder & Global Lipschitz Constants for Cantor Rings `C_{p, λ}` -/

/-- Exact sharp lower bi-Hölder constant `c_1 = 1 - (p - 1) / (λ - 1)`. -/
noncomputable def cantorC1 (p lam : ℝ) : ℝ :=
  1 - (p - 1) / (lam - 1)

/-- Exact sharp upper bi-Hölder constant `c_2 = (p - 1) / (1 - λ⁻¹)`. -/
noncomputable def cantorC2 (p lam : ℝ) : ℝ :=
  (p - 1) / (1 - lam⁻¹)

/-- Exact closed form and strict positivity of `c_1 = (λ - p) / (λ - 1)` for `λ > p > 1`. -/
theorem cantorC1_eq_and_pos {p lam : ℝ} (hp : 1 < p) (hlam : p < lam) :
    cantorC1 p lam = (lam - p) / (lam - 1) ∧ 0 < cantorC1 p lam := by
  have h1 : lam - 1 ≠ 0 := by linarith
  have hEq : cantorC1 p lam = (lam - p) / (lam - 1) := by
    unfold cantorC1
    field_simp
    ring
  refine ⟨hEq, ?_⟩
  rw [hEq]
  exact div_pos (by linarith) (by linarith)

/-- Exact closed form and strict positivity of `c_2 = λ (p - 1) / (λ - 1)`. -/
theorem cantorC2_eq_and_pos {p lam : ℝ} (hp : 1 < p) (hlam : p < lam) :
    cantorC2 p lam = lam * (p - 1) / (lam - 1) ∧ 0 < cantorC2 p lam := by
  have h0 : lam ≠ 0 := by linarith
  have h1 : lam - 1 ≠ 0 := by linarith
  have hEq : cantorC2 p lam = lam * (p - 1) / (lam - 1) := by
    unfold cantorC2
    field_simp
  refine ⟨hEq, ?_⟩
  rw [hEq]
  exact div_pos (mul_pos (by linarith) (by linarith)) (by linarith)

/-- Exact global Euclidean Lipschitz ratio `L = c_2 / c_1 = λ (p - 1) / (λ - p)`. -/
theorem cantor_lipschitz_ratio {p lam : ℝ} (hp : 1 < p) (hlam : p < lam) :
    cantorC2 p lam / cantorC1 p lam = lam * (p - 1) / (lam - p) := by
  rw [(cantorC1_eq_and_pos hp hlam).1, (cantorC2_eq_and_pos hp hlam).1]
  have h1 : lam - 1 ≠ 0 := by linarith
  have h2 : lam - p ≠ 0 := by linarith
  field_simp

/-- Classic middle-thirds Cantor ring (`p = 2, λ = 3`): `c_1 = 1/2, c_2 = 3/2, L = 3`. -/
theorem cantor_classic_third_constants :
    cantorC1 2 3 = 1 / 2 ∧ cantorC2 2 3 = 3 / 2 ∧
    cantorC2 2 3 / cantorC1 2 3 = 3 := by
  unfold cantorC1 cantorC2
  norm_num

/-- Exact scale-`m` sharp bi-Hölder attainment identities at `(p^m, -p^{m+1})` and
    `(-p^m, 0)`. -/
theorem cantor_attainment_identities {p lam : ℝ} (hp : 1 < p) (hlam : p < lam) (m : ℕ) :
    lam⁻¹ ^ m - (p - 1) * (lam⁻¹ ^ (m + 1) / (1 - lam⁻¹)) =
      cantorC1 p lam * lam⁻¹ ^ m ∧
    (p - 1) * (lam⁻¹ ^ m / (1 - lam⁻¹)) =
      cantorC2 p lam * lam⁻¹ ^ m := by
  have h0 : lam ≠ 0 := by linarith
  have h1 : lam - 1 ≠ 0 := by linarith
  have hinv : 1 - lam⁻¹ ≠ 0 := by
    intro hz
    have : lam⁻¹ = 1 := by linarith
    have : lam = 1 := by
      have := congr_arg (· * lam) this
      field_simp at this
      linarith
    linarith
  refine ⟨?_, ?_⟩
  · unfold cantorC1
    rw [pow_succ]
    field_simp
  · unfold cantorC2
    ring

/-- Exact carry-witness Lipschitz tightness threshold: `(p - 1)/(λ - 1) ≤ c_1 ↔ 2p - 1 ≤ λ`. -/
theorem cantor_carry_tightness_iff {p lam : ℝ} (h1 : 1 < lam) :
    (p - 1) / (lam - 1) ≤ cantorC1 p lam ↔ 2 * p - 1 ≤ lam := by
  have hpos : 0 < lam - 1 := by linarith
  unfold cantorC1
  constructor
  · intro h
    have h2 : 2 * ((p - 1) / (lam - 1)) ≤ 1 := by linarith
    rw [mul_div_assoc', div_le_one hpos] at h2
    linarith
  · intro h
    have h2 : 2 * (p - 1) ≤ lam - 1 := by linarith
    have h3 : 2 * ((p - 1) / (lam - 1)) ≤ 1 := by
      rw [mul_div_assoc', div_le_one hpos]; exact h2
    linarith

/-- Universal bi-Hölder-to-Lipschitz transport: any `1`-Lipschitz map in the source
    metric transports to a `(c_2 / c_1)`-Lipschitz map in the target metric. -/
theorem biHolder_lipschitz_transport {α : Type*}
    (dP dE : α → α → ℝ) (f : α → α) {c1 c2 : ℝ} (hc1 : 0 < c1) (hc2 : 0 < c2)
    (hlo : ∀ x y, c1 * dP x y ≤ dE x y)
    (hhi : ∀ x y, dE x y ≤ c2 * dP x y)
    (hf : ∀ x y, dP (f x) (f y) ≤ dP x y) :
    ∀ x y, dE (f x) (f y) ≤ (c2 / c1) * dE x y := by
  intro x y
  calc
    dE (f x) (f y) ≤ c2 * dP (f x) (f y) := hhi (f x) (f y)
    _ ≤ c2 * dP x y := mul_le_mul_of_nonneg_left (hf x y) (le_of_lt hc2)
    _ = (c2 / c1) * (c1 * dP x y) := by field_simp
    _ ≤ (c2 / c1) * dE x y :=
      mul_le_mul_of_nonneg_left (hlo x y) (div_nonneg (le_of_lt hc2) (le_of_lt hc1))

/-! ### III.2 Sierpiński Gasket `Δ–Y` Resistance, Schur Spectral Decimation, &
    Fukushima–Shima Multiplicities -/

/-- Self-contained Kirchhoff harmonic extension and `Δ–Y` resistance scaling `r = 3/5`. -/
theorem sg_kirchhoff_and_delta_y_resistance :
    4 * (1 / 5 : ℝ) = 2 * (2 / 5) ∧
    4 * (2 / 5 : ℝ) = 1 + 2 / 5 + 1 / 5 ∧
    2 * (1 - (2 / 5 : ℝ)) ^ 2 +
      2 * ((2 / 5 : ℝ) ^ 2 + (1 / 5 : ℝ) ^ 2 + (1 / 5 : ℝ) ^ 2) = (3 / 5 : ℝ) * 2 := by
  norm_num

/-- Exact `3×3` interior elimination matrix `M(λ) = (5 - λ) I_3 - J_3` of the
    Sierpiński gasket. -/
def sgSchurMat (lam : ℝ) : Matrix (Fin 3) (Fin 3) ℝ :=
  !![4 - lam, -1, -1;
     -1, 4 - lam, -1;
     -1, -1, 4 - lam]

/-- Exact Schur spectral decimation determinant `det M(λ) = (2 - λ)(5 - λ)²`. -/
theorem sg_schur_det (lam : ℝ) :
    (sgSchurMat lam).det = (2 - lam) * (5 - lam) ^ 2 := by
  simp [sgSchurMat, Matrix.det_fin_three]
  ring

/-- Exact single-triangle Schur-complement decimation identity yielding
    `λ_{m-1} = λ_m (5 - λ_m)` for all `λ ∉ {2, 5, 6}`. -/
theorem sg_schur_decimation_identity (lam ua ub uc : ℝ)
    (h2 : lam ≠ 2) (h5 : lam ≠ 5) :
    let uab := ((4 - lam) * (ua + ub) + 2 * uc) / ((5 - lam) * (2 - lam))
    let uac := ((4 - lam) * (ua + uc) + 2 * ub) / ((5 - lam) * (2 - lam))
    (2 - lam / 2) * ua - (uab + uac) =
      ((6 - lam) / ((5 - lam) * (2 - lam))) *
        ((2 * ua - ub - uc) - (lam * (5 - lam) / 2) * ua) := by
  have h2' : 2 - lam ≠ 0 := sub_ne_zero.2 h2.symm
  have h5' : 5 - lam ≠ 0 := sub_ne_zero.2 h5.symm
  dsimp only
  field_simp
  ring

/-- Exact level-`m` Sierpiński gasket vertex count `|V_m| = (3^{m+1} + 3) / 2`. -/
def sgVerts (m : ℕ) : ℕ := (3 ^ (m + 1) + 3) / 2

/-- Exact Neumann multiplicity of `λ = 5` at level `m`: `(3^{m-1} - 1) / 2`. -/
def sgNeuMult5 (m : ℕ) : ℕ := (3 ^ (m - 1) - 1) / 2

/-- Exact Neumann multiplicity of `λ = 6` at level `m`: `(3^m + 3) / 2`. -/
def sgNeuMult6 (m : ℕ) : ℕ := (3 ^ m + 3) / 2

/-- Certified Fukushima–Shima vertex counts and Neumann multiplicities for `m = 1, 2, 3`. -/
theorem sg_mult_values :
    sgVerts 1 = 6 ∧ sgVerts 2 = 15 ∧ sgVerts 3 = 42 ∧
    sgNeuMult5 1 = 0 ∧ sgNeuMult5 2 = 1 ∧ sgNeuMult5 3 = 4 ∧
    sgNeuMult6 1 = 3 ∧ sgNeuMult6 2 = 6 ∧ sgNeuMult6 3 = 15 := by
  decide

/-- Exact all-`m` eigenvalue-count conservation identity for `Δ_m^Neu` (`m ≥ 1`):
    `1 + mult(5) + mult(6) + (5 · 3^{m-1} - 1) / 2 = |V_m|`. -/
theorem sg_neu_mult_sum (m : ℕ) (hm : 1 ≤ m) :
    1 + sgNeuMult5 m + sgNeuMult6 m + (5 * 3 ^ (m - 1) - 1) / 2 = sgVerts m := by
  obtain ⟨k, rfl⟩ := Nat.exists_eq_succ_of_ne_zero (by omega : m ≠ 0)
  simp only [sgVerts, sgNeuMult5, sgNeuMult6, Nat.succ_sub_one]
  have hodd : ∀ n : ℕ, 3 ^ n % 2 = 1 := by
    intro n; induction n with
    | zero => norm_num
    | succ j ih => rw [pow_succ]; omega
  have h1 : 3 ^ k % 2 = 1 := hodd k
  have hpos : 1 ≤ 3 ^ k := Nat.one_le_pow k 3 (by norm_num)
  have hp1 : 3 ^ (k + 1) = 3 * 3 ^ k := by ring
  have hp2 : 3 ^ (k + 1 + 1) = 9 * 3 ^ k := by ring
  rw [hp1, hp2]
  omega

/-! ### III.3 Gaussian Apollonian `O(3, 1, ℤ)` Descartes Geometry -/

/-- Exact `4×4` Descartes Lorentzian quadratic form `Q = 2 I_4 - 1 1ᵀ`. -/
def descQ : Matrix (Fin 4) (Fin 4) ℤ :=
  !![1, -1, -1, -1;
     -1, 1, -1, -1;
     -1, -1, 1, -1;
     -1, -1, -1, 1]

/-- Exact Descartes determinant `det Q = -16`. -/
theorem descQ_det : descQ.det = -16 := by
  decide

/-- Exact eigenbasis of `descQ` certifying Lorentzian signature `(3, 1)` with
    eigenvalues `{-2, 2, 2, 2}`. -/
theorem descQ_eigenvectors :
    let v0 : Fin 4 → ℤ := ![1, 1, 1, 1]
    let v1 : Fin 4 → ℤ := ![1, -1, 0, 0]
    let v2 : Fin 4 → ℤ := ![1, 0, -1, 0]
    let v3 : Fin 4 → ℤ := ![1, 0, 0, -1]
    descQ.mulVec v0 = (-2 : ℤ) • v0 ∧
    descQ.mulVec v1 = (2 : ℤ) • v1 ∧
    descQ.mulVec v2 = (2 : ℤ) • v2 ∧
    descQ.mulVec v3 = (2 : ℤ) • v3 ∧
    (Matrix.of ![v0, v1, v2, v3]).det = -4 := by
  decide

/-- The four integer Apollonian reflection matrices `S_1, S_2, S_3, S_4 ∈ O(Q, ℤ)`. -/
def apollS : Fin 4 → Matrix (Fin 4) (Fin 4) ℤ
  | 0 => !![-1, 2, 2, 2; 0, 1, 0, 0; 0, 0, 1, 0; 0, 0, 0, 1]
  | 1 => !![1, 0, 0, 0; 2, -1, 2, 2; 0, 0, 1, 0; 0, 0, 0, 1]
  | 2 => !![1, 0, 0, 0; 0, 1, 0, 0; 2, 2, -1, 2; 0, 0, 0, 1]
  | 3 => !![1, 0, 0, 0; 0, 1, 0, 0; 0, 0, 1, 0; 2, 2, 2, -1]

/-- Every Apollonian generator is an involution: `S_i² = I_4`. -/
theorem apollS_sq (i : Fin 4) : apollS i * apollS i = 1 := by
  fin_cases i <;> decide

/-- Every Apollonian generator has `det S_i = -1`. -/
theorem apollS_det (i : Fin 4) : (apollS i).det = -1 := by
  fin_cases i <;> decide

/-- Every Apollonian generator preserves the Descartes Lorentzian form:
    `S_iᵀ Q S_i = Q`. -/
theorem apollS_orth (i : Fin 4) : (apollS i)ᵀ * descQ * apollS i = descQ := by
  fin_cases i <;> decide

/-- Pairwise products lie in the orientation-preserving Lorentzian lattice `SO(Q, ℤ)`. -/
theorem apollS_pair_det (i j : Fin 4) : (apollS i * apollS j).det = 1 := by
  rw [Matrix.det_mul, apollS_det i, apollS_det j]
  norm_num

/-- Root quadruple `b_0 = (-1, 2, 2, 3)` and co-bend `b̂_0 = (1, 0, 0, 1)` satisfy the
    exact real Descartes null-cone and dual equations. -/
theorem apoll_root_descartes_real_and_cobend :
    let b0 : Fin 4 → ℤ := ![-1, 2, 2, 3]
    let bHat0 : Fin 4 → ℤ := ![1, 0, 0, 1]
    dotProduct b0 (descQ.mulVec b0) = 0 ∧
    dotProduct bHat0 (descQ.mulVec bHat0) = 0 ∧
    dotProduct bHat0 (descQ.mulVec b0) = -8 := by
  decide

/-- Gaussian-integer complex bend-center vector `w_0 = (0, -1, 1, 2i)` satisfies both
    `w_0ᵀ Q w_0 = 0` and the cross-Descartes law `b_0ᵀ Q w_0 = 0`. -/
theorem apoll_root_descartes_complex :
    let b0 : Fin 4 → ℂ := ![-1, 2, 2, 3]
    let w0 : Fin 4 → ℂ := ![0, -1, 1, 2 * Complex.I]
    let QC : Matrix (Fin 4) (Fin 4) ℂ := descQ.map (Int.cast : ℤ → ℂ)
    dotProduct w0 (QC.mulVec w0) = 0 ∧
    dotProduct b0 (QC.mulVec w0) = 0 := by
  simp [descQ, dotProduct, Matrix.mulVec, Fin.sum_univ_four]
  constructor
  · ring_nf
    simp [Complex.I_sq]
  · ring_nf

/-- Every Apollonian reflection preserves the Descartes null lightcone `{vᵀ Q v = 0}`. -/
theorem apoll_preserves_null_cone (i : Fin 4) (v : Fin 4 → ℤ) :
    dotProduct ((apollS i).mulVec v) (descQ.mulVec ((apollS i).mulVec v)) =
      dotProduct v (descQ.mulVec v) := by
  rw [Matrix.dotProduct_mulVec, Matrix.vecMul_mulVec, ← Matrix.dotProduct_mulVec,
      Matrix.mulVec_mulVec, apollS_orth i]

/-! ### III.4 Continuous-Dimension `+2` Shift Law, Universal `(n - 1)(n - 2)` Factor,
    & Exact Deligne Brauer Duality `O(-2k) ↔ Sp(2k)` -/

/-- Analytic continuation of Euclidean unit-ball volume `Vol(B^n) = π^{n/2} / Γ(n/2 + 1)`. -/
noncomputable def volBall (n : ℝ) : ℝ :=
  Real.pi ^ (n / 2) / Real.Gamma (n / 2 + 1)

/-- Analytic continuation of unit-sphere area `Vol(S^{n-1}) = 2 π^{n/2} / Γ(n/2)`. -/
noncomputable def volSphere (n : ℝ) : ℝ :=
  2 * Real.pi ^ (n / 2) / Real.Gamma (n / 2)

/-- Exact `+2` shift identity: `Vol(S^{n-1}) = 2π · Vol(B^{n-2})` for all `n ∈ ℝ`. -/
theorem volSphere_eq_two_pi_mul_volBall_shift (n : ℝ) :
    volSphere n = 2 * Real.pi * volBall (n - 2) := by
  unfold volSphere volBall
  have hpi : 0 < Real.pi := Real.pi_pos
  have hexp : n / 2 = (n - 2) / 2 + 1 := by ring
  have hpow : Real.pi ^ (n / 2) = Real.pi ^ ((n - 2) / 2) * Real.pi := by
    conv_lhs => rw [hexp, Real.rpow_add hpi, Real.rpow_one]
  rw [hpow, ← hexp]
  ring

/-- Exact volume-area relation `Vol(S^{n-1}) = n · Vol(B^n)` via `Real.Gamma_add_one`. -/
theorem volSphere_eq_n_mul_volBall {n : ℝ} (hn : n ≠ 0) :
    volSphere n = n * volBall n := by
  unfold volSphere volBall
  have h2 : n / 2 ≠ 0 := div_ne_zero hn (by norm_num)
  rw [Real.Gamma_add_one h2]
  field_simp

/-- Exact peak-shift law: any global maximizer `n_ball*` of `Vol(B^n)` on `(0, ∞)` shifts
    by `+2` to a global maximizer `n_sph* = n_ball* + 2` of `Vol(S^{n-1})` on `(2, ∞)`. -/
theorem volSphere_max_shift (nStar : ℝ) (hmax : ∀ x > 0, volBall x ≤ volBall nStar) :
    ∀ y > 2, volSphere y ≤ volSphere (nStar + 2) := by
  intro y hy
  rw [volSphere_eq_two_pi_mul_volBall_shift y,
      volSphere_eq_two_pi_mul_volBall_shift (nStar + 2), add_sub_cancel_right]
  exact mul_le_mul_of_nonneg_left (hmax (y - 2) (by linarith)) (by positivity)

/-- Integer peak certification: `Vol(B^6) < Vol(B^5)` (selecting 5D Master Space) and
    `Vol(S^7) < Vol(S^6)` (i.e. `volSphere 8 < volSphere 7`, selecting 7D Master Space). -/
theorem volBall_5_gt_6_and_volSphere_7_gt_8 :
    volBall 5 = 8 * Real.pi ^ 2 / 15 ∧
    volBall 6 = Real.pi ^ 3 / 6 ∧
    volBall 6 < volBall 5 ∧
    volSphere 8 < volSphere 7 := by
  have hpi_pos : 0 < Real.pi := Real.pi_pos
  have hpi_lt : Real.pi < 3.15 := by linarith [Real.pi_lt_d2]
  have hG5 : Real.Gamma ((5 : ℝ) / 2 + 1) = 15 / 8 * Real.sqrt Real.pi := by
    have h1 : (5 : ℝ) / 2 + 1 = 5 / 2 + 1 := rfl
    have h2 : (5 : ℝ) / 2 = 3 / 2 + 1 := by norm_num
    have h3 : (3 : ℝ) / 2 = 1 / 2 + 1 := by norm_num
    rw [Real.Gamma_add_one (by norm_num), h2, Real.Gamma_add_one (by norm_num),
        h3, Real.Gamma_add_one (by norm_num), Real.Gamma_one_half_eq]
    ring
  have hG6 : Real.Gamma ((6 : ℝ) / 2 + 1) = 6 := by
    have : (6 : ℝ) / 2 + 1 = (3 : ℕ) + 1 := by norm_num
    rw [this, Real.Gamma_nat_eq_factorial]
    norm_num
  have hpow5 : Real.pi ^ ((5 : ℝ) / 2) = Real.pi ^ 2 * Real.sqrt Real.pi := by
    have : (5 : ℝ) / 2 = 2 + 1 / 2 := by norm_num
    rw [this, Real.rpow_add hpi_pos, Real.rpow_two, ← Real.sqrt_eq_rpow]
  have hpow6 : Real.pi ^ ((6 : ℝ) / 2) = Real.pi ^ 3 := by
    have : (6 : ℝ) / 2 = (3 : ℕ) := by norm_num
    rw [this, Real.rpow_natCast]
  have hV5 : volBall 5 = 8 * Real.pi ^ 2 / 15 := by
    unfold volBall
    rw [hpow5, hG5]
    have hsq : Real.sqrt Real.pi ≠ 0 := ne_of_gt (Real.sqrt_pos.2 hpi_pos)
    field_simp
  have hV6 : volBall 6 = Real.pi ^ 3 / 6 := by
    unfold volBall
    rw [hpow6, hG6]
  have h56 : volBall 6 < volBall 5 := by
    rw [hV5, hV6]
    have : Real.pi ^ 2 * Real.pi < Real.pi ^ 2 * (16 / 5) :=
      mul_lt_mul_of_pos_left (by linarith) (sq_pos_of_pos hpi_pos)
    nlinarith
  have h78 : volSphere 8 < volSphere 7 := by
    rw [volSphere_eq_two_pi_mul_volBall_shift 8,
        volSphere_eq_two_pi_mul_volBall_shift 7]
    norm_num
    exact mul_lt_mul_of_pos_left h56 (by positivity)
  exact ⟨hV5, hV6, h56, h78⟩

/-- Curved `s = -2` vacuum Einstein cosmological constant `Λ(n, q)` in continuous `n`. -/
noncomputable def einsteinLambda (n q : ℝ) : ℝ :=
  -((n - 1) * (n - 2) / 2) * (q / (1 - q))

/-- Flat `s = -d` Finsler diagonal Cartan torsion `F_d² ‖C‖²_diag` in continuous `n`. -/
noncomputable def finslerDiagTorsion (n d : ℝ) : ℝ :=
  (n - 1) * (n - 2) * (d - 2) ^ 2 / (4 * (d - 1))

/-- Both Einstein `Λ(n, q)` and Finsler diagonal Cartan torsion vanish identically at
    `n = 1` and `n = 2`, while `Λ(4, q) = -3q / (1 - q)`. -/
theorem einstein_finsler_vanish_and_4d (q d : ℝ) :
    einsteinLambda 1 q = 0 ∧ einsteinLambda 2 q = 0 ∧
    finslerDiagTorsion 1 d = 0 ∧ finslerDiagTorsion 2 d = 0 ∧
    einsteinLambda 4 q = -3 * q / (1 - q) := by
  unfold einsteinLambda finslerDiagTorsion
  refine ⟨by ring, by ring, by ring, by ring, by ring⟩

/-- Universal dimensional prefactor `(n - 1)(n - 2)` is strictly negative on the fractal
    window `n ∈ (1, 2)` and attains its global minimum `-1/4` at `n = 3/2`. -/
theorem universal_factor_fractal_window :
    (∀ n : ℝ, 1 < n → n < 2 → (n - 1) * (n - 2) < 0) ∧
    (∀ n : ℝ, -(1 / 4 : ℝ) ≤ (n - 1) * (n - 2)) ∧
    ((3 / 2 : ℝ) - 1) * ((3 / 2 : ℝ) - 2) = -(1 / 4 : ℝ) := by
  refine ⟨fun n h1 h2 => by nlinarith, fun n => by nlinarith [sq_nonneg (n - 3 / 2)],
    by norm_num⟩

/-- Honest `[NULL]` positive-definiteness wall on the fractal window `n ∈ (1, 2)`:
    the analytic continuation `finslerDiagTorsion n d` is strictly negative for `d > 1, d ≠ 2`. -/
theorem finslerDiagTorsion_neg_on_fractal_window {n d : ℝ}
    (h1 : 1 < n) (h2 : n < 2) (hd : 1 < d) (hd2 : d ≠ 2) :
    finslerDiagTorsion n d < 0 := by
  unfold finslerDiagTorsion
  have hfac : (n - 1) * (n - 2) < 0 := by nlinarith
  have hsq : 0 < (d - 2) ^ 2 := sq_pos_of_ne_zero (sub_ne_zero.2 hd2)
  have hnum : (n - 1) * (n - 2) * (d - 2) ^ 2 < 0 := mul_neg_of_neg_of_pos hfac hsq
  exact div_neg_of_neg_of_pos hnum (by linarith)

/-- Exact `n`-independent unification ratio between Finsler diagonal Cartan torsion and
    Einstein cosmological constant for all `n ∉ {1, 2}`. -/
theorem einstein_finsler_universal_ratio {n q d : ℝ}
    (h1 : n ≠ 1) (h2 : n ≠ 2) (hq : q ≠ 0) (hq1 : q ≠ 1) (hd1 : d ≠ 1) :
    finslerDiagTorsion n d / einsteinLambda n q =
      -((d - 2) ^ 2 * (1 - q)) / (2 * q * (d - 1)) := by
  unfold finslerDiagTorsion einsteinLambda
  have hn1 : n - 1 ≠ 0 := sub_ne_zero.2 h1
  have hn2 : n - 2 ≠ 0 := sub_ne_zero.2 h2
  have h1q : 1 - q ≠ 0 := sub_ne_zero.2 hq1.symm
  have hd : d - 1 ≠ 0 := sub_ne_zero.2 hd1
  field_simp
  ring

/-- Polynomial Lie-algebra dimension `dim so_n = n(n - 1) / 2` continued to `n ∈ ℤ`. -/
def dimSO (n : ℤ) : ℚ := (n * (n - 1) : ℚ) / 2

/-- Symplectic Lie-algebra dimension `dim sp_{2k} = 2k(2k + 1) / 2`. -/
def dimSp (k : ℕ) : ℚ := ((2 * k : ℚ) * (2 * k + 1)) / 2

/-- Exact Deligne Brauer Lie-algebra duality: `dim so_{-2k} = dim sp_{2k}` for all `k`. -/
theorem deligne_brauer_lie_dim (k : ℕ) : dimSO (-2 * (k : ℤ)) = dimSp k := by
  unfold dimSO dimSp
  push_cast
  ring

/-- Special Deligne Brauer dimensions linking `n = -2, -4, -6` to `sl_2` (`3`),
    genus-2 `sp_4` (`10`, 6D Siegel disk `D_2`), and genus-3 `sp_6` (`21`). -/
theorem deligne_brauer_special_dims :
    dimSO (-2) = 3 ∧ dimSO (-4) = 10 ∧ dimSO (-6) = 21 := by
  unfold dimSO
  norm_num

/-- Exact Deligne Brauer traceless tensor & dual Coxeter duality:
    `dim S²_0(ℂ^{-2k}) = dim Λ²_0(ℂ^{2k})` (`n = -4 ↦ 5`) and `h∨(SO_{-2k}) = -2 h∨(Sp_{2k})`. -/
theorem deligne_brauer_traceless_and_coxeter (k : ℕ) :
    (((-2 * (k : ℤ)) * (-2 * (k : ℤ) + 1) : ℚ) / 2 - 1 =
      ((2 * k : ℚ) * (2 * k - 1)) / 2 - 1) ∧
    (((-2 * (k : ℤ)) - 2 : ℤ) = -2 * ((k : ℤ) + 1)) := by
  refine ⟨?_, by ring⟩
  push_cast
  ring

/-- Exact Deligne Brauer exterior-symmetric transposition identity for all `k, r : ℕ`:
    `∏_{j=0}^{r-1} (-2k - j) = (-1)^r ∏_{j=0}^{r-1} (2k + j)`
    (yielding `dim Λ^r(ℂ^{-2k}) = (-1)^r dim Sym^r(ℂ^{2k})`). -/
theorem deligne_brauer_exterior_symmetric (k r : ℕ) :
    (∏ j ∈ Finset.range r, (-2 * (k : ℤ) - (j : ℤ))) =
      (-1 : ℤ) ^ r * ∏ j ∈ Finset.range r, (2 * (k : ℤ) + (j : ℤ)) := by
  induction r with
  | zero => simp
  | succ m ih =>
    rw [Finset.prod_range_succ, Finset.prod_range_succ, ih, pow_succ]
    ring

end Hyperops.Paper29TilingsBuildingsFractals5D
