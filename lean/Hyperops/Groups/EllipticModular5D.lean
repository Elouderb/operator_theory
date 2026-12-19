/-
# Elliptic Modular, Logistic Belyi, Ramanujan Differential, Cole–Hopf q-Burgers & Exponential-Family Curvature Identities

Machine-checked, `sorry`-free formalization of core algebraic, modular, finite-field,
and differential theorems across the 5D/6D/7D elliptic framework:

1. **2-Torsion Wall Cross-Ratio & `SL₂` Cocycle Equivariance** over any field `K`
   (`crossRatio_twoTorsionWalls`, `twoTorsionWall_add_bijectivityWall`,
   `oddsRatio_twoTorsionWalls_23`, `oddsRatio_twoTorsionWalls_13`,
   `mobiusNegOne_twoTorsionWall`).
   Source: `theorems/modular_picard_fuchs.md` (Part IV, Thm. IV.1).

2. **Legendre `j`-Invariant, Logistic Belyi Map, Twist-Free Bielliptic Companion `E'`,
   `j = 3456 ↦ 1728`, Period-2 `ℚ(√5)` Cycle & Mod-`p` Reductions**
   (`jLegendre_half`, `jLegendre_symm`, `jLegendre_inv`, `invJ_companionJ_eq_logisticMap`,
   `companionJ_3456`, `depth2_lemniscatic_preimage`, `bielliptic_birational_identity`,
   `companion_disc_eq`, `companion_j_eq`, `E3456_companion_lemniscatic`,
   `E2304_companion_twist`, `logisticMap_iter2_sub_factor`, `logisticMap_period2_xPlus5`,
   `companionJ_period2_Qsqrt5`, `logisticMap_sin_sq`, `j3456_mod7`,
   `swinnertonDyerP_p5`, `swinnertonDyerP_p7`, `swinnertonDyerP_p7_root_j`,
   `companionJ_mod23_chain`).
   Sources: `theorems/modular_picard_fuchs.md` (Thm. II.2),
   `theorems/unified_elliptic_thread.md` (Thms. II.1–II.3, III.1, IV.1).

3. **Ramanujan Differential Algebra & Cusp Inflection Identity**
   `72 * D (D E₂) = E₂³ - 3 E₄ E₂ + 2 E₆` and `D (E₄³ - E₆²) = E₂ (E₄³ - E₆²)`
   on `MvPolynomial (Fin 3) ℚ`, plus Vieta factorization & depth-3 `S`-anomaly.
   Source: `theorems/modular_picard_fuchs.md` (Part I, Thm. I.2).

4. **Cole–Hopf Viscous Burgers PDE, `q`-Deformed Modular Burgers PDE & Master
   Schwarzian / Lamé 2-Torsion Wall Reductions**
   (`coleHopf_kpz_of_heat`, `coleHopf_burgers_of_heat`,
   `qBurgers_modular_of_weierstrass_heat`, `qBurgers_modular_q_one`,
   `schwarzian_darboux_riccati`, `master_schwarzian_potential`,
   `master_schwarzian_s_neg_half`, `master_schwarzian_s_one_lame_wall`,
   `master_schwarzian_s_neg_one_wall`).
   Source: `theorems/differential_constructions_6d.md` (Thms. II.3, III.1, III.2).

5. **Exponential-Family Rank-1 Curvature & `s`-Independent Holonomy Ratio**
   (`tiltedBern_eq_sigmoid`, `hasDerivAt_logPowerMean_x`, `hasDerivAt_logPowerMean_q`,
   `hasDerivAt_tiltedBern_s`, `hasDerivAt_tiltedBern_q`, `hasDerivAt_logPowerMean_q_x`,
   `holonomy_ratio_s_independent`, `null_holonomy_kernel_s_independent`,
   `expFam_rank1_holonomy_universal`).
   Source: `theorems/lie_algebroid_6d_kn.md` (Part II, Thm. II.1).
-/

import Mathlib.Algebra.MvPolynomial.Derivation
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.Tactic

namespace Hyperops.Groups.EllipticModular5D

/-! ## Part 1: 2-Torsion Wall Cross-Ratio Theorem & `SL₂` Cocycle Equivariance -/

section CrossRatioWalls

variable {K : Type*} [Field K]

/-- Projective cross-ratio `CR(a, b; c, d) = ((a - c)(b - d)) / ((a - d)(b - c))`. -/
def crossRatio (a b c d : K) : K :=
  ((a - c) * (b - d)) / ((a - d) * (b - c))

/-- The `s = -1` 2-torsion wall weight `q_k = -e_k / (1 - e_k)` (`c_{q_k} = -e_k`). -/
def twoTorsionWall (e : K) : K :=
  -e / (1 - e)

/-- The `s = +1` bijectivity wall weight `q_{max,k} = 1 / (1 - e_k)`. -/
def bijectivityWall (e : K) : K :=
  1 / (1 - e)

/-- The odds parameter `c_q = q / (1 - q)` associated to rank weight `q`. -/
def oddsOfRank (q : K) : K :=
  q / (1 - q)

/-- The `s = -1` modular Möbius action `γ ·_{-1} q = (q m⁻¹) / ((1 - q) + q m⁻¹)`
where `m = (c τ + d)²`. -/
def mobiusNegOne (m q : K) : K :=
  (q * m⁻¹) / ((1 - q) + q * m⁻¹)

/-- The odds parameter of the 2-torsion wall `q_k = -e_k / (1 - e_k)` equals `-e_k`. -/
theorem oddsOfRank_twoTorsionWall {e : K} (he : 1 - e ≠ 0) :
    oddsOfRank (twoTorsionWall e) = -e := by
  unfold oddsOfRank twoTorsionWall
  have h1 : 1 - -e / (1 - e) = 1 / (1 - e) := by
    field_simp [he]
    ring
  rw [h1]
  field_simp [he]

/-- **Rhombic Complementarity (`modular_picard_fuchs.md` eq. IV.4):**
`q_k + q_{max,k} = (-e_k)/(1 - e_k) + 1/(1 - e_k) = 1`. -/
theorem twoTorsionWall_add_bijectivityWall {e : K} (he : 1 - e ≠ 0) :
    twoTorsionWall e + bijectivityWall e = 1 := by
  unfold twoTorsionWall bijectivityWall
  field_simp [he]
  ring

/-- **2-Torsion Wall Cross-Ratio Theorem (`modular_picard_fuchs.md` Thm. IV.1):**
Over ANY field `K` (`ℝ`, `ℂ`, `ℚ_p`, `𝔽_p`), the cross-ratio of `1` with the three
2-torsion walls `q_k = -e_k / (1 - e_k)` equals the Legendre modular `λ = (e₂ - e₃)/(e₁ - e₃)`. -/
theorem crossRatio_twoTorsionWalls {e₁ e₂ e₃ : K}
    (h1 : 1 - e₁ ≠ 0) (h2 : 1 - e₂ ≠ 0) (h3 : 1 - e₃ ≠ 0) (h13 : e₁ - e₃ ≠ 0) :
    crossRatio 1 (twoTorsionWall e₃) (twoTorsionWall e₁) (twoTorsionWall e₂) =
      (e₂ - e₃) / (e₁ - e₃) := by
  unfold crossRatio twoTorsionWall
  have h_1_q1 : (1 : K) - -e₁ / (1 - e₁) = 1 / (1 - e₁) := by
    field_simp [h1]; ring
  have h_1_q2 : (1 : K) - -e₂ / (1 - e₂) = 1 / (1 - e₂) := by
    field_simp [h2]; ring
  have h_q3_q2 : -e₃ / (1 - e₃) - -e₂ / (1 - e₂) = (e₂ - e₃) / ((1 - e₃) * (1 - e₂)) := by
    field_simp [h3, h2]; ring
  have h_q3_q1 : -e₃ / (1 - e₃) - -e₁ / (1 - e₁) = (e₁ - e₃) / ((1 - e₃) * (1 - e₁)) := by
    field_simp [h3, h1]; ring
  rw [h_1_q1, h_1_q2, h_q3_q2, h_q3_q1]
  field_simp [h1, h2, h3, h13]

/-- Companion cross-ratio for the `s = +1` bijectivity walls `q_{max,k} = 1 / (1 - e_k)`:
`CR(0, q_{max,3}; q_{max,1}, q_{max,2}) = (e₂ - e₃) / (e₁ - e₃)`. -/
theorem crossRatio_bijectivityWalls {e₁ e₂ e₃ : K}
    (h1 : 1 - e₁ ≠ 0) (h2 : 1 - e₂ ≠ 0) (h3 : 1 - e₃ ≠ 0) (h13 : e₁ - e₃ ≠ 0) :
    crossRatio 0 (bijectivityWall e₃) (bijectivityWall e₁) (bijectivityWall e₂) =
      (e₂ - e₃) / (e₁ - e₃) := by
  unfold crossRatio bijectivityWall
  have h31 : e₃ - e₁ ≠ 0 := by intro h; apply h13; linear_combination -h
  have h_q3_q2 : (1 : K) / (1 - e₃) - 1 / (1 - e₂) = (e₃ - e₂) / ((1 - e₃) * (1 - e₂)) := by
    field_simp [h3, h2]; ring
  have h_q3_q1 : (1 : K) / (1 - e₃) - 1 / (1 - e₁) = (e₃ - e₁) / ((1 - e₃) * (1 - e₁)) := by
    field_simp [h3, h1]; ring
  rw [h_q3_q2, h_q3_q1]
  field_simp [h1, h2, h3, h13, h31]
  ring

/-- **Wall Odds Ratio `c_{q₂} / c_{q₃}` (`modular_picard_fuchs.md` eq. IV.2):**
For Weierstrass roots summing to `0`, `c_{q₂} / c_{q₃} = (1 - 2λ) / (1 + λ)`. -/
theorem oddsRatio_twoTorsionWalls_23 {e₁ e₂ e₃ : K}
    (hsum : e₁ + e₂ + e₃ = 0)
    (h2 : 1 - e₂ ≠ 0) (h3 : 1 - e₃ ≠ 0) (he3 : e₃ ≠ 0) (h13 : e₁ - e₃ ≠ 0)
    (h1lam : 1 + (e₂ - e₃) / (e₁ - e₃) ≠ 0) :
    oddsOfRank (twoTorsionWall e₂) / oddsOfRank (twoTorsionWall e₃) =
      (1 - 2 * ((e₂ - e₃) / (e₁ - e₃))) / (1 + (e₂ - e₃) / (e₁ - e₃)) := by
  rw [oddsOfRank_twoTorsionWall h2, oddsOfRank_twoTorsionWall h3]
  have he1 : e₁ = -(e₂ + e₃) := by linear_combination hsum
  have hden : 1 + (e₂ - e₃) / (e₁ - e₃) = (-3 * e₃) / (e₁ - e₃) := by
    field_simp [h13]; rw [he1]; ring
  have hnum : 1 - 2 * ((e₂ - e₃) / (e₁ - e₃)) = (-3 * e₂) / (e₁ - e₃) := by
    field_simp [h13]; rw [he1]; ring
  have h3e3 : -3 * e₃ ≠ 0 := by
    intro h
    apply h1lam
    rw [hden, h, zero_div]
  have hneg3 : (-3 : K) ≠ 0 := left_ne_zero_of_mul h3e3
  have h3' : (3 : K) ≠ 0 := neg_ne_zero.mp hneg3
  rw [hnum, hden]
  field_simp [he3, h13, h3']

/-- **Wall Odds Ratio `c_{q₁} / c_{q₃}` (`modular_picard_fuchs.md` eq. IV.2):**
For Weierstrass roots summing to `0`, `c_{q₁} / c_{q₃} = (λ - 2) / (1 + λ)`. -/
theorem oddsRatio_twoTorsionWalls_13 {e₁ e₂ e₃ : K}
    (hsum : e₁ + e₂ + e₃ = 0)
    (h1 : 1 - e₁ ≠ 0) (h3 : 1 - e₃ ≠ 0) (he3 : e₃ ≠ 0) (h13 : e₁ - e₃ ≠ 0)
    (h1lam : 1 + (e₂ - e₃) / (e₁ - e₃) ≠ 0) :
    oddsOfRank (twoTorsionWall e₁) / oddsOfRank (twoTorsionWall e₃) =
      ((e₂ - e₃) / (e₁ - e₃) - 2) / (1 + (e₂ - e₃) / (e₁ - e₃)) := by
  rw [oddsOfRank_twoTorsionWall h1, oddsOfRank_twoTorsionWall h3]
  have he2 : e₂ = -(e₁ + e₃) := by linear_combination hsum
  have hden : 1 + (e₂ - e₃) / (e₁ - e₃) = (-3 * e₃) / (e₁ - e₃) := by
    field_simp [h13]; rw [he2]; ring
  have hnum : (e₂ - e₃) / (e₁ - e₃) - 2 = (-3 * e₁) / (e₁ - e₃) := by
    field_simp [h13]; rw [he2]; ring
  have h3e3 : -3 * e₃ ≠ 0 := by
    intro h
    apply h1lam
    rw [hden, h, zero_div]
  have hneg3 : (-3 : K) ≠ 0 := left_ne_zero_of_mul h3e3
  have h3' : (3 : K) ≠ 0 := neg_ne_zero.mp hneg3
  rw [hnum, hden]
  field_simp [he3, h13, h3']

/-- **Exact `SL₂` Cocycle Equivariance (`modular_picard_fuchs.md` Thm. IV.1(2)):**
Under scaling `e' = m * e` (with `m = (cτ + d)²`), the `s = -1` Möbius action maps
`twoTorsionWall (m * e)` identically back to `twoTorsionWall e`. -/
theorem mobiusNegOne_twoTorsionWall {m e : K}
    (hm : m ≠ 0) (he : 1 - e ≠ 0) (hme : 1 - m * e ≠ 0) :
    mobiusNegOne m (twoTorsionWall (m * e)) = twoTorsionWall e := by
  unfold mobiusNegOne twoTorsionWall
  have hden : 1 - -(m * e) / (1 - m * e) + -(m * e) / (1 - m * e) * m⁻¹ = (1 - e) / (1 - m * e) := by
    field_simp [hm, hme]
    ring
  rw [hden]
  field_simp [hm, he, hme]

end CrossRatioWalls

/-! ## Part 2: Legendre `j`-Invariant, Logistic Belyi Map, Companion `E'`, `ℚ(√5)` Cycle & Mod-`p` -/

section LogisticBelyiAndJ

/-- The Legendre modular `j`-invariant `j(λ) = 256 (λ² - λ + 1)³ / (λ² (1 - λ)²)`. -/
def jLegendre {K : Type*} [Field K] (lam : K) : K :=
  256 * (lam ^ 2 - lam + 1) ^ 3 / (lam ^ 2 * (1 - lam) ^ 2)

/-- The `r = 4` logistic Belyi map `L(x) = 4 x (1 - x)` on any ring. -/
def logisticMap {R : Type*} [CommRing R] (x : R) : R :=
  4 * x * (1 - x)

/-- The bielliptic companion `j`-map `φ(j) = j² / (4 (j - 1728))`. -/
def companionJ {K : Type*} [Field K] (j : K) : K :=
  j ^ 2 / (4 * (j - 1728))

/-- The inverse `j`-coordinate `x(j) = 1728 / j`. -/
def invJ {K : Type*} [Field K] (j : K) : K :=
  1728 / j

/-- At the lemniscatic modulus `λ = 1/2`, `jLegendre (1/2) = 1728`. -/
theorem jLegendre_half : jLegendre (1 / 2 : ℚ) = 1728 := by
  unfold jLegendre
  norm_num

/-- `S₃` anharmonic symmetry #1: `jLegendre (1 - λ) = jLegendre λ`. -/
theorem jLegendre_symm {K : Type*} [Field K] (lam : K) :
    jLegendre (1 - lam) = jLegendre lam := by
  unfold jLegendre
  congr 1
  · congr 1; ring
  · ring

/-- `S₃` anharmonic symmetry #2: `jLegendre (λ⁻¹) = jLegendre λ` for `λ ≠ 0`. -/
theorem jLegendre_inv {K : Type*} [Field K] {lam : K} (hlam : lam ≠ 0) :
    jLegendre lam⁻¹ = jLegendre lam := by
  unfold jLegendre
  by_cases h1 : 1 - lam = 0
  · have hlam1 : lam = 1 := by linear_combination -h1
    subst hlam1
    simp
  · have hnum : (lam⁻¹) ^ 2 - lam⁻¹ + 1 = (lam ^ 2 - lam + 1) / lam ^ 2 := by
      field_simp [hlam]; ring
    have hden : (lam⁻¹) ^ 2 * (1 - lam⁻¹) ^ 2 = (1 - lam) ^ 2 / lam ^ 4 := by
      field_simp [hlam]; ring
    rw [hnum, hden]
    field_simp [hlam, h1]

/-- Full `S₃` anharmonic orbit: `jLegendre ((1 - λ)⁻¹) = jLegendre λ` for `λ ≠ 1`. -/
theorem jLegendre_order3 {K : Type*} [Field K] {lam : K} (h1 : 1 - lam ≠ 0) :
    jLegendre (1 - lam)⁻¹ = jLegendre lam := by
  rw [jLegendre_inv h1, jLegendre_symm]

/-- **Exact Logistic Belyi Law (`modular_picard_fuchs.md` Thm. II.2(1)):**
Under `x = 1728 / j`, the companion map `j' = j² / (4(j - 1728))` is identically
the `r = 4` logistic Belyi map `x' = 4 x (1 - x)` over ANY field `K`. -/
theorem invJ_companionJ_eq_logisticMap {K : Type*} [Field K] {j : K}
    (hj : j ≠ 0) (hj1728 : j - 1728 ≠ 0) (h4 : (4 : K) ≠ 0) :
    invJ (companionJ j) = logisticMap (invJ j) := by
  unfold invJ companionJ logisticMap
  field_simp [hj, hj1728, h4]

/-- Inverse form of the logistic Belyi conjugacy: `φ(1728 / x) = 1728 / L(x)`. -/
theorem companionJ_of_invJ {K : Type*} [Field K] {x : K}
    (hx : x ≠ 0) (hx1 : 1 - x ≠ 0) (h1728 : (1728 : K) ≠ 0) (h4 : (4 : K) ≠ 0) :
    companionJ (1728 / x) = 1728 / logisticMap x := by
  unfold companionJ logisticMap
  have hden : (1728 : K) / x - 1728 = 1728 * (1 - x) / x := by
    field_simp [hx]
  rw [hden]
  field_simp [hx, hx1, h1728, h4]

/-- **`j = 3456 ↦ j' = 1728` (inverse coordinate): `L(1/2) = 1`.** -/
theorem logisticMap_half : logisticMap (1 / 2 : ℚ) = 1 := by
  unfold logisticMap; norm_num

/-- **`j = 3456 ↦ j' = 1728` (`modular_picard_fuchs.md` Thm. II.2(3), `unified_elliptic_thread.md` Thm. II.2):**
The unique double pre-image of lemniscatic CM `j' = 1728` under `φ` is `j = 3456`. -/
theorem companionJ_3456 : companionJ (3456 : ℚ) = 1728 := by
  unfold companionJ; norm_num

/-- Exceptional Eisenstein fixed point `φ(0) = 0`. -/
theorem companionJ_zero : companionJ (0 : ℚ) = 0 := by
  unfold companionJ; norm_num

/-- Non-CM fixed point `φ(2304) = 2304` (corresponding to `x = 3/4`). -/
theorem companionJ_2304 : companionJ (2304 : ℚ) = 2304 := by
  unfold companionJ; norm_num

/-- Fixed point `L(3/4) = 3/4` of the logistic map. -/
theorem logisticMap_three_quarters : logisticMap (3 / 4 : ℚ) = 3 / 4 := by
  unfold logisticMap; norm_num

/-- **Depth-2 Dyadic Pre-Image of `j = 1728` (`unified_elliptic_thread.md` Thm. IV.1(3)):**
Any root `x ∈ ℝ` of `8 x² - 8 x + 1 = 0` (i.e. `4 x (1 - x) = 1/2`) maps under `logisticMap`
to `1/2` and then to `1`, so `j = 1728 / x` satisfies `j ↦ 3456 ↦ 1728`. -/
theorem depth2_lemniscatic_preimage {x : ℝ} (hpoly : 8 * x ^ 2 - 8 * x + 1 = 0) :
    logisticMap x = 1 / 2 ∧
    logisticMap (logisticMap x) = 1 ∧
    companionJ (1728 / x) = 3456 ∧
    companionJ (companionJ (1728 / x)) = 1728 := by
  have hLx : logisticMap x = 1 / 2 := by
    unfold logisticMap; linarith
  have hL2x : logisticMap (logisticMap x) = 1 := by
    rw [hLx]; unfold logisticMap; norm_num
  have hx0 : x ≠ 0 := by
    intro h; rw [h] at hpoly; norm_num at hpoly
  have hx1 : 1 - x ≠ 0 := by
    intro h
    have : x = 1 := by linarith
    rw [this] at hpoly; norm_num at hpoly
  have hcj1 : companionJ (1728 / x) = 3456 := by
    rw [companionJ_of_invJ hx0 hx1 (by norm_num) (by norm_num), hLx]
    norm_num
  have hcj2 : companionJ (companionJ (1728 / x)) = 1728 := by
    rw [hcj1]; unfold companionJ; norm_num
  exact ⟨hLx, hL2x, hcj1, hcj2⟩

/-- Explicit `ℚ(√2)` depth-2 pre-images `x = (2 ± √2)/4` give `j = 3456 (2 ∓ √2)`. -/
theorem depth2_lemniscatic_Qsqrt2 :
    (8 * ((2 + Real.sqrt 2) / 4) ^ 2 - 8 * ((2 + Real.sqrt 2) / 4) + 1 = 0) ∧
    (1728 / ((2 + Real.sqrt 2) / 4) = 3456 * (2 - Real.sqrt 2)) ∧
    (8 * ((2 - Real.sqrt 2) / 4) ^ 2 - 8 * ((2 - Real.sqrt 2) / 4) + 1 = 0) ∧
    (1728 / ((2 - Real.sqrt 2) / 4) = 3456 * (2 + Real.sqrt 2)) := by
  have hsq : Real.sqrt 2 ^ 2 = 2 := Real.sq_sqrt (by norm_num)
  have hp : 2 + Real.sqrt 2 ≠ 0 := by positivity
  have hm : 2 - Real.sqrt 2 ≠ 0 := by
    intro h
    have h2 : Real.sqrt 2 = 2 := by linarith
    have : Real.sqrt 2 ^ 2 = 4 := by rw [h2]; norm_num
    linarith
  refine ⟨by nlinarith, ?_, by nlinarith, ?_⟩
  · field_simp [hp]; nlinarith
  · field_simp [hm]; nlinarith

/-! ### Twist-Free Bielliptic Companion Curve `E'` (`unified_elliptic_thread.md` Thms. II.1–II.3) -/

/-- Short Weierstrass discriminant `Δ(A, B) = -16 (4 A³ + 27 B²)`. -/
def weierstrassDisc {R : Type*} [CommRing R] (A B : R) : R :=
  -16 * (4 * A ^ 3 + 27 * B ^ 2)

/-- Short Weierstrass `j`-invariant `j(A, B) = 1728 · 4 A³ / (4 A³ + 27 B²)`. -/
def weierstrassJ {K : Type*} [Field K] (A B : K) : K :=
  1728 * (4 * A ^ 3) / (4 * A ^ 3 + 27 * B ^ 2)

/-- Companion curve coefficient `A' = -A² / 3`. -/
def companionA {K : Type*} [Field K] (A : K) : K :=
  -A ^ 2 / 3

/-- Companion curve coefficient `B' = 2 A³ / 27 + B²`. -/
def companionB {K : Type*} [Field K] (A B : K) : K :=
  2 * A ^ 3 / 27 + B ^ 2

/-- **Twist-Free Bielliptic Birational Identity (`unified_elliptic_thread.md` Thm. II.1(1)):**
Under `(X', Y') = (B / z² + A / 3, B Y / z³)`, the companion curve equation equals
`(B² / z⁶)` times the genus-2 bielliptic curve equation `Y² - (z⁶ + A z² + B)`. -/
theorem bielliptic_birational_identity {K : Type*} [Field K]
    (h3 : (3 : K) ≠ 0) (A B z Y : K) (hz : z ≠ 0) :
    (B * Y / z ^ 3) ^ 2 -
      ((B / z ^ 2 + A / 3) ^ 3 + companionA A * (B / z ^ 2 + A / 3) + companionB A B) =
    (B ^ 2 / z ^ 6) * (Y ^ 2 - (z ^ 6 + A * z ^ 2 + B)) := by
  unfold companionA companionB
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 ^ 3 := by norm_num
    rw [this]; exact pow_ne_zero 3 h3
  field_simp [h3, h27, hz]
  ring

/-- **Exact Companion Discriminant Law (`unified_elliptic_thread.md` eq. II.2):**
`Δ(E') = B² Δ(E)`. -/
theorem companion_disc_eq {K : Type*} [Field K] (h3 : (3 : K) ≠ 0) (A B : K) :
    weierstrassDisc (companionA A) (companionB A B) = B ^ 2 * weierstrassDisc A B := by
  unfold weierstrassDisc companionA companionB
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 ^ 3 := by norm_num
    rw [this]; exact pow_ne_zero 3 h3
  field_simp [h3, h27]
  ring

/-- **Exact Companion `j`-Invariant Law (`unified_elliptic_thread.md` eq. II.2):**
`j(E') = φ(j(E)) = j(E)² / (4 (j(E) - 1728))`. -/
theorem companion_j_eq {K : Type*} [Field K]
    (h2 : (2 : K) ≠ 0) (h3 : (3 : K) ≠ 0) {A B : K}
    (hB : B ≠ 0) (hΔ : 4 * A ^ 3 + 27 * B ^ 2 ≠ 0) :
    weierstrassJ (companionA A) (companionB A B) = companionJ (weierstrassJ A B) := by
  unfold weierstrassJ companionJ companionA companionB
  have h27 : (27 : K) ≠ 0 := by
    have : (27 : K) = 3 ^ 3 := by norm_num
    rw [this]; exact pow_ne_zero 3 h3
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 ^ 2 := by norm_num
    rw [this]; exact pow_ne_zero 2 h2
  have hden1 : 4 * (-A ^ 2 / 3) ^ 3 + 27 * (2 * A ^ 3 / 27 + B ^ 2) ^ 2 =
      B ^ 2 * (4 * A ^ 3 + 27 * B ^ 2) := by
    field_simp [h3, h27]; ring
  have hden2 : 1728 * (4 * A ^ 3) / (4 * A ^ 3 + 27 * B ^ 2) - 1728 =
      -(1728 * 27 * B ^ 2) / (4 * A ^ 3 + 27 * B ^ 2) := by
    field_simp [hΔ]; ring
  rw [hden1, hden2]
  have h1728 : (1728 : K) ≠ 0 := by
    have : (1728 : K) = 2 ^ 6 * 3 ^ 3 := by norm_num
    rw [this]; exact mul_ne_zero (pow_ne_zero 6 h2) (pow_ne_zero 3 h3)
  field_simp [h2, h3, h4, h27, h1728, hB, hΔ]
  ring

/-- **The `j = 3456` `B = 0` Miracle Transfer (`unified_elliptic_thread.md` Thm. II.2):**
`E_{3456} : Y² = X³ - 6X + 4` has `j = 3456` and companion `E'_{3456} : Y'² = X'³ - 12X'`
with `B' = 0` and lemniscatic `j' = 1728`. -/
theorem E3456_companion_lemniscatic :
    weierstrassJ (-6 : ℚ) 4 = 3456 ∧
    companionA (-6 : ℚ) = -12 ∧
    companionB (-6 : ℚ) 4 = 0 ∧
    weierstrassJ (-12 : ℚ) 0 = 1728 := by
  unfold weierstrassJ companionA companionB
  norm_num

/-- **The `j = 2304` Exact `(-1)`-Quadratic Twist (`unified_elliptic_thread.md` Thm. II.3):**
`E_{2304} : Y² = X³ - 3X + 1` has `j = 2304` and companion `E'_{2304} : Y'² = X'³ - 3X' - 1`. -/
theorem E2304_companion_twist :
    weierstrassJ (-3 : ℚ) 1 = 2304 ∧
    companionA (-3 : ℚ) = -3 ∧
    companionB (-3 : ℚ) 1 = -1 := by
  unfold weierstrassJ companionA companionB
  norm_num

/-! ### Period-2 `ℚ(√5)` Logistic Cycle & Chebyshev Semiconjugacy (`unified_elliptic_thread.md` Thm. IV.1) -/

/-- Exact factorization `L(L(x)) - x = -x (4x - 3) (16x² - 20x + 5)` over any commutative ring. -/
theorem logisticMap_iter2_sub_factor {R : Type*} [CommRing R] (x : R) :
    logisticMap (logisticMap x) - x = -x * (4 * x - 3) * (16 * x ^ 2 - 20 * x + 5) := by
  unfold logisticMap
  ring

/-- The two `ℚ(√5)` period-2 inverse-`j` roots `x_± = (5 ± √5) / 8`. -/
noncomputable def xPlus5 : ℝ := (5 + Real.sqrt 5) / 8
noncomputable def xMinus5 : ℝ := (5 - Real.sqrt 5) / 8

/-- The two `ℚ(√5)` period-2 `j`-invariants `j_± = 3456 (5 ∓ √5) / 5`. -/
noncomputable def jPlus5 : ℝ := 3456 * (5 - Real.sqrt 5) / 5
noncomputable def jMinus5 : ℝ := 3456 * (5 + Real.sqrt 5) / 5

theorem logisticMap_xPlus5 : logisticMap xPlus5 = xMinus5 := by
  unfold logisticMap xPlus5 xMinus5
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

theorem logisticMap_xMinus5 : logisticMap xMinus5 = xPlus5 := by
  unfold logisticMap xPlus5 xMinus5
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  nlinarith

theorem xPlus5_ne_xMinus5 : xPlus5 ≠ xMinus5 := by
  unfold xPlus5 xMinus5
  have hs : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  linarith

/-- **Period-2 `ℚ(√5)` Logistic Cycle (`unified_elliptic_thread.md` Thm. IV.1(2)):**
`L(L(x_+)) = x_+` and `L(x_+) ≠ x_+` (and similarly for `x_-`). -/
theorem logisticMap_period2_xPlus5 :
    logisticMap (logisticMap xPlus5) = xPlus5 ∧ logisticMap xPlus5 ≠ xPlus5 := by
  rw [logisticMap_xPlus5, logisticMap_xMinus5]
  exact ⟨rfl, xPlus5_ne_xMinus5.symm⟩

theorem logisticMap_period2_xMinus5 :
    logisticMap (logisticMap xMinus5) = xMinus5 ∧ logisticMap xMinus5 ≠ xMinus5 := by
  rw [logisticMap_xMinus5, logisticMap_xPlus5]
  exact ⟨rfl, xPlus5_ne_xMinus5⟩

/-- Exact conversion `1728 / x_± = 3456 (5 ∓ √5) / 5`. -/
theorem j_of_xPlus5 : 1728 / xPlus5 = jPlus5 := by
  unfold xPlus5 jPlus5
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hne : 5 + Real.sqrt 5 ≠ 0 := by positivity
  field_simp [hne]
  nlinarith

theorem j_of_xMinus5 : 1728 / xMinus5 = jMinus5 := by
  unfold xMinus5 jMinus5
  have hsq : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have hne : 5 - Real.sqrt 5 ≠ 0 := by
    intro h
    have h1 : Real.sqrt 5 = 5 := by linarith
    have h2 : Real.sqrt 5 ^ 2 = 25 := by rw [h1]; norm_num
    linarith
  field_simp [hne]
  nlinarith

/-- **Period-2 `ℚ(√5)` Companion `j`-Cycle (`unified_elliptic_thread.md` Thm. IV.1(2)):**
`φ(j_+) = j_-`, `φ(j_-) = j_+`, `φ(φ(j_+)) = j_+`, and `j_+ ≠ j_-`. -/
theorem companionJ_period2_Qsqrt5 :
    companionJ jPlus5 = jMinus5 ∧
    companionJ jMinus5 = jPlus5 ∧
    companionJ (companionJ jPlus5) = jPlus5 ∧
    jPlus5 ≠ jMinus5 := by
  have hxP0 : xPlus5 ≠ 0 := by unfold xPlus5; positivity
  have hxM0 : xMinus5 ≠ 0 := by
    unfold xMinus5
    have hsq : Real.sqrt 5 < 3 := by
      rw [Real.sqrt_lt' (by norm_num)]; norm_num
    linarith
  have hxP1 : 1 - xPlus5 ≠ 0 := by
    unfold xPlus5
    have hsq : Real.sqrt 5 < 3 := by
      rw [Real.sqrt_lt' (by norm_num)]; norm_num
    linarith
  have hxM1 : 1 - xMinus5 ≠ 0 := by
    unfold xMinus5
    have hs : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
    linarith
  have h1 : companionJ jPlus5 = jMinus5 := by
    rw [← j_of_xPlus5, companionJ_of_invJ hxP0 hxP1 (by norm_num) (by norm_num),
      logisticMap_xPlus5, j_of_xMinus5]
  have h2 : companionJ jMinus5 = jPlus5 := by
    rw [← j_of_xMinus5, companionJ_of_invJ hxM0 hxM1 (by norm_num) (by norm_num),
      logisticMap_xMinus5, j_of_xPlus5]
  have hne : jPlus5 ≠ jMinus5 := by
    unfold jPlus5 jMinus5
    have hs : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
    linarith
  exact ⟨h1, h2, by rw [h1, h2], hne⟩

/-- **Exact Chebyshev Semiconjugacy (`unified_elliptic_thread.md` eq. IV.1):**
`L(sin² θ) = sin²(2θ)`. -/
theorem logisticMap_sin_sq (θ : ℝ) :
    logisticMap (Real.sin θ ^ 2) = Real.sin (2 * θ) ^ 2 := by
  unfold logisticMap
  rw [Real.sin_two_mul]
  have hsc : 1 - Real.sin θ ^ 2 = Real.cos θ ^ 2 := by
    linarith [Real.sin_sq_add_cos_sq θ]
  rw [hsc]
  ring

/-! ### Exact Mod-`p` Arithmetic & Swinnerton-Dyer Cusp Polynomials (`unified_elliptic_thread.md` Thm. III.1 & IV.1) -/

private instance : Fact (Nat.Prime 7) := ⟨by decide⟩
private instance : Fact (Nat.Prime 23) := ⟨by decide⟩

/-- Exact mod-7 residues: `3456 ≡ 5 (mod 7)` and `1728 ≡ 6 (mod 7)`. -/
theorem j3456_mod7 : (3456 : ZMod 7) = 5 := by decide

theorem j1728_mod7 : (1728 : ZMod 7) = 6 := by decide

/-- Over `𝔽₇`, `companionJ 5 = 6` (the `j = 3456 (ORD) ↦ j' = 1728 (SS)` transition). -/
theorem companionJ_mod7_3456 : companionJ (5 : ZMod 7) = 6 := by
  unfold companionJ
  rw [div_eq_iff (by decide : (4 * (5 - 1728) : ZMod 7) ≠ 0)]
  decide

/-- The homogenized Swinnerton-Dyer cusp polynomial `P_p = B_p³ - 3 B_p E₄ A_p² + 2 E₆ A_p³`. -/
def swinnertonDyerP {R : Type*} [CommRing R] (A B E4 E6 : R) : R :=
  B ^ 3 - 3 * B * E4 * A ^ 2 + 2 * E6 * A ^ 3

/-- At `p = 5` (`A₅ = E₄`, `B₅ = E₆`), `P₅ ≡ -E₆ (E₄³ - E₆²) (mod 5)`. -/
theorem swinnertonDyerP_p5 (E4 E6 : ZMod 5) :
    swinnertonDyerP E4 E6 E4 E6 = -E6 * (E4 ^ 3 - E6 ^ 2) := by
  unfold swinnertonDyerP
  ring

/-- **The `p = 7` Cross-Bridge Miracle (`unified_elliptic_thread.md` eq. III.5):**
At `p = 7` (`A₇ = E₆`, `B₇ = E₄²`), `P₇ ≡ (E₄³ - E₆²)(E₄³ - 2 E₆²) (mod 7)`. -/
theorem swinnertonDyerP_p7 (E4 E6 : ZMod 7) :
    swinnertonDyerP E6 (E4 ^ 2) E4 E6 = (E4 ^ 3 - E6 ^ 2) * (E4 ^ 3 - 2 * E6 ^ 2) := by
  unfold swinnertonDyerP
  ring

/-- Over `𝔽₇`, the unique finite zero `E₄³ = 2 E₆²` (`E₆ ≠ 0`) of `P₇ / Δ` has exact
`j`-invariant `j = 3456 ≡ 5 (mod 7)`. -/
theorem swinnertonDyerP_p7_root_j {E4 E6 : ZMod 7} (hE6 : E6 ≠ 0) (hroot : E4 ^ 3 = 2 * E6 ^ 2) :
    (1728 : ZMod 7) * E4 ^ 3 / (E4 ^ 3 - E6 ^ 2) = (3456 : ZMod 7) := by
  have hE6sq : E6 ^ 2 ≠ 0 := pow_ne_zero 2 hE6
  rw [hroot]
  have hsub : 2 * E6 ^ 2 - E6 ^ 2 = E6 ^ 2 := by ring
  rw [hsub]
  have hmul : (1728 : ZMod 7) * (2 * E6 ^ 2) = (3456 : ZMod 7) * E6 ^ 2 := by
    have h3456 : (1728 : ZMod 7) * 2 = (3456 : ZMod 7) := by decide
    rw [← mul_assoc, h3456]
  rw [hmul, mul_div_cancel_right₀ _ hE6sq]

/-- Exact mod-23 supersingular switching chain `19 (SS) ↦ 6 (ORD) ↦ 3 (SS)`. -/
theorem companionJ_mod23_chain :
    companionJ (19 : ZMod 23) = 6 ∧ companionJ (6 : ZMod 23) = 3 := by
  unfold companionJ
  constructor
  · rw [div_eq_iff (by decide : (4 * (19 - 1728) : ZMod 23) ≠ 0)]; decide
  · rw [div_eq_iff (by decide : (4 * (6 - 1728) : ZMod 23) ≠ 0)]; decide

end LogisticBelyiAndJ

/-! ## Part 3: Ramanujan Differential Algebra & Cusp Inflection Identity -/

section RamanujanDifferential

open MvPolynomial

/-- Polynomial ring `ℚ[E₂, E₄, E₆]` modeled as `MvPolynomial (Fin 3) ℚ`. -/
abbrev EisPoly := MvPolynomial (Fin 3) ℚ

/-- Generators `E₂`, `E₄`, `E₆` in `ℚ[E₂, E₄, E₆]`. -/
noncomputable def E2 : EisPoly := X 0
noncomputable def E4 : EisPoly := X 1
noncomputable def E6 : EisPoly := X 2

/-- **Ramanujan's Differential Derivation `D = q d/dq`** on `ℚ[E₂, E₄, E₆]`
(`modular_picard_fuchs.md` eq. 0.3):
- `D(E₂) = (E₂² - E₄) / 12`
- `D(E₄) = (E₂ E₄ - E₆) / 3`
- `D(E₆) = (E₂ E₆ - E₄²) / 2` -/
noncomputable def ramanujanD : Derivation ℚ EisPoly EisPoly :=
  MvPolynomial.mkDerivation ℚ fun i =>
    match i with
    | ⟨0, _⟩ => C (1 / 12 : ℚ) * (E2 ^ 2 - E4)
    | ⟨1, _⟩ => C (1 / 3 : ℚ) * (E2 * E4 - E6)
    | ⟨2, _⟩ => C (1 / 2 : ℚ) * (E2 * E6 - E4 ^ 2)

@[simp] theorem ramanujanD_E2 : ramanujanD E2 = C (1 / 12 : ℚ) * (E2 ^ 2 - E4) := by
  simp [ramanujanD, E2]

@[simp] theorem ramanujanD_E4 : ramanujanD E4 = C (1 / 3 : ℚ) * (E2 * E4 - E6) := by
  simp [ramanujanD, E4]

@[simp] theorem ramanujanD_E6 : ramanujanD E6 = C (1 / 2 : ℚ) * (E2 * E6 - E4 ^ 2) := by
  simp [ramanujanD, E6]

private lemma ramanujanD_C (q : ℚ) : ramanujanD (C q) = 0 := by
  rw [← MvPolynomial.algebraMap_eq]
  exact ramanujanD.map_algebraMap q

/-- **Flagship Ramanujan-Cubic Inflection Identity (`modular_picard_fuchs.md` Thm. I.2(1)):**
`72 D²(E₂) = E₂³ - 3 E₄ E₂ + 2 E₆` identically in `ℚ[E₂, E₄, E₆]`. -/
theorem ramanujan_cusp_inflection :
    72 * ramanujanD (ramanujanD E2) = E2 ^ 3 - 3 * E4 * E2 + 2 * E6 := by
  rw [ramanujanD_E2, Derivation.leibniz, ramanujanD_C, smul_zero, add_zero,
    smul_eq_mul, map_sub, show E2 ^ 2 = E2 * E2 from sq E2, Derivation.leibniz]
  simp only [smul_eq_mul, ramanujanD_E2, ramanujanD_E4]
  have h12 : (72 : EisPoly) * C (1 / 12 : ℚ) = C 6 := by
    rw [← map_ofNat C 72, ← map_mul]; norm_num
  have h6_12 : (C 6 : EisPoly) * C (1 / 12 : ℚ) = C (1 / 2) := by
    rw [← map_mul]; norm_num
  have h6_3 : (C 6 : EisPoly) * C (1 / 3 : ℚ) = C 2 := by
    rw [← map_mul]; norm_num
  have hhalf : (C (1 / 2 : ℚ) : EisPoly) + C (1 / 2 : ℚ) = 1 := by
    rw [← map_add]; norm_num
  have htwo : (C 2 : EisPoly) = 2 := map_ofNat C 2
  calc (72 : EisPoly) * (C (1 / 12) * (E2 * (C (1 / 12) * (E2 ^ 2 - E4)) +
          E2 * (C (1 / 12) * (E2 ^ 2 - E4)) - C (1 / 3) * (E2 * E4 - E6)))
      = (72 * C (1 / 12)) * (C (1 / 12) * (2 * E2 * (E2 ^ 2 - E4)) - C (1 / 3) * (E2 * E4 - E6)) := by ring
    _ = C 6 * (C (1 / 12) * (2 * E2 * (E2 ^ 2 - E4)) - C (1 / 3) * (E2 * E4 - E6)) := by rw [h12]
    _ = (C 6 * C (1 / 12)) * (2 * E2 * (E2 ^ 2 - E4)) - (C 6 * C (1 / 3)) * (E2 * E4 - E6) := by ring
    _ = C (1 / 2) * (2 * E2 * (E2 ^ 2 - E4)) - C 2 * (E2 * E4 - E6) := by rw [h6_12, h6_3]
    _ = (C (1 / 2) + C (1 / 2)) * (E2 * (E2 ^ 2 - E4)) - C 2 * (E2 * E4 - E6) := by ring
    _ = E2 * (E2 ^ 2 - E4) - 2 * (E2 * E4 - E6) := by rw [hhalf, htwo]; ring
    _ = E2 ^ 3 - 3 * E4 * E2 + 2 * E6 := by ring

/-- **Ramanujan Discriminant Logarithmic Derivative:**
`D(E₄³ - E₆²) = E₂ · (E₄³ - E₆²)` (so `D ln Δ = E₂`, whence `P = 72 D³ ln Δ`). -/
theorem ramanujanD_delta :
    ramanujanD (E4 ^ 3 - E6 ^ 2) = E2 * (E4 ^ 3 - E6 ^ 2) := by
  conv_lhs => rw [map_sub, show E4 ^ 3 = E4 * (E4 * E4) by ring, show E6 ^ 2 = E6 * E6 by ring,
    Derivation.leibniz, Derivation.leibniz, Derivation.leibniz]
  simp only [smul_eq_mul, ramanujanD_E4, ramanujanD_E6]
  have h1 : (C (1 / 3 : ℚ) : EisPoly) + C (1 / 3 : ℚ) + C (1 / 3 : ℚ) = 1 := by
    rw [← map_add, ← map_add]; norm_num
  have h2 : (C (1 / 2 : ℚ) : EisPoly) + C (1 / 2 : ℚ) = 1 := by
    rw [← map_add]; norm_num
  set A : EisPoly := E2 * E4 - E6
  set B : EisPoly := E2 * E6 - E4 ^ 2
  calc E4 * (E4 * (C (1 / 3) * A) + E4 * (C (1 / 3) * A)) + E4 * E4 * (C (1 / 3) * A) -
        (E6 * (C (1 / 2) * B) + E6 * (C (1 / 2) * B))
      = (C (1 / 3) + C (1 / 3) + C (1 / 3)) * (E4 ^ 2 * A) -
        (C (1 / 2) + C (1 / 2)) * (E6 * B) := by ring
    _ = E4 ^ 2 * A - E6 * B := by rw [h1, h2]; ring
    _ = E2 * (E4 ^ 3 - E6 ^ 2) := by simp only [A, B]; ring

/-- **Vieta Factorization of `P = ∏(E₂ + X_k)` (`modular_picard_fuchs.md` Thm. I.2(1)):**
Over any commutative ring `R`, if `X₁, X₂, X₃` have elementary symmetric polynomials
`0, -3 E₄, 2 E₆`, then `(E₂ + X₁)(E₂ + X₂)(E₂ + X₃) = E₂³ - 3 E₄ E₂ + 2 E₆`. -/
theorem cuspPoly_vieta_factorization {R : Type*} [CommRing R]
    {e2 x1 x2 x3 e4 e6 : R}
    (hs1 : x1 + x2 + x3 = 0)
    (hs2 : x1 * x2 + x2 * x3 + x3 * x1 = -3 * e4)
    (hs3 : x1 * x2 * x3 = 2 * e6) :
    (e2 + x1) * (e2 + x2) * (e2 + x3) = e2 ^ 3 - 3 * e4 * e2 + 2 * e6 := by
  calc (e2 + x1) * (e2 + x2) * (e2 + x3)
      = e2 ^ 3 + (x1 + x2 + x3) * e2 ^ 2 + (x1 * x2 + x2 * x3 + x3 * x1) * e2 +
        x1 * x2 * x3 := by ring
    _ = e2 ^ 3 - 3 * e4 * e2 + 2 * e6 := by rw [hs1, hs2, hs3]; ring

/-- **Depth-3 `S`-Transformation Anomaly Expansion (`modular_picard_fuchs.md` eq. I.7):**
`∏ (F_k + ξ) = P + 3 ξ (E₂² - E₄) + 3 ξ² E₂ + ξ³` for `F_k = E₂ + X_k`. -/
theorem cuspPoly_depth3_anomaly {R : Type*} [CommRing R]
    {e2 x1 x2 x3 e4 e6 ξ : R}
    (hs1 : x1 + x2 + x3 = 0)
    (hs2 : x1 * x2 + x2 * x3 + x3 * x1 = -3 * e4)
    (hs3 : x1 * x2 * x3 = 2 * e6) :
    (e2 + x1 + ξ) * (e2 + x2 + ξ) * (e2 + x3 + ξ) =
      (e2 ^ 3 - 3 * e4 * e2 + 2 * e6) + 3 * ξ * (e2 ^ 2 - e4) + 3 * ξ ^ 2 * e2 + ξ ^ 3 := by
  calc (e2 + x1 + ξ) * (e2 + x2 + ξ) * (e2 + x3 + ξ)
      = (e2 + ξ) ^ 3 + (x1 + x2 + x3) * (e2 + ξ) ^ 2 +
        (x1 * x2 + x2 * x3 + x3 * x1) * (e2 + ξ) + x1 * x2 * x3 := by ring
    _ = (e2 ^ 3 - 3 * e4 * e2 + 2 * e6) + 3 * ξ * (e2 ^ 2 - e4) + 3 * ξ ^ 2 * e2 + ξ ^ 3 := by
          rw [hs1, hs2, hs3]; ring

end RamanujanDifferential

/-! ## Part 4: Cole–Hopf `q`-Burgers PDE & Master Schwarzian / Lamé Identities -/

section ColeHopfAndSchwarzian

/-- **Cole–Hopf KPZ / Log-Heat Theorem (`HasDerivAt`):**
If `ψ(x, t) > 0` solves the linear heat equation `ψ_t = ν ψ_xx`, then `h = log ψ`
satisfies `h_t = ν (h_xx + h_x²)`. -/
theorem coleHopf_kpz_of_heat
    {ψ ψ_x : ℝ → ℝ} {ψ_t_fn : ℝ → ℝ} {x t ν ψ_xx ψ_t : ℝ}
    (hψ_pos : 0 < ψ x)
    (hψ_eq : ψ_t_fn t = ψ x)
    (hd_x : HasDerivAt ψ (ψ_x x) x)
    (hd_xx : HasDerivAt ψ_x ψ_xx x)
    (hd_t : HasDerivAt ψ_t_fn ψ_t t)
    (hheat : ψ_t = ν * ψ_xx) :
    HasDerivAt (fun s => Real.log (ψ_t_fn s)) (ψ_t / ψ x) t ∧
    HasDerivAt (fun y => Real.log (ψ y)) (ψ_x x / ψ x) x ∧
    HasDerivAt (fun y => ψ_x y / ψ y) ((ψ_xx * ψ x - ψ_x x ^ 2) / ψ x ^ 2) x ∧
    ψ_t / ψ x = ν * ((ψ_xx * ψ x - ψ_x x ^ 2) / ψ x ^ 2 + (ψ_x x / ψ x) ^ 2) := by
  have hψ_ne : ψ x ≠ 0 := ne_of_gt hψ_pos
  have hψt_ne : ψ_t_fn t ≠ 0 := by rw [hψ_eq]; exact hψ_ne
  have hht : HasDerivAt (fun s => Real.log (ψ_t_fn s)) (ψ_t / ψ x) t := by
    simpa [hψ_eq] using hd_t.log hψt_ne
  have hhx : HasDerivAt (fun y => Real.log (ψ y)) (ψ_x x / ψ x) x := hd_x.log hψ_ne
  have hhxx : HasDerivAt (fun y => ψ_x y / ψ y) ((ψ_xx * ψ x - ψ_x x ^ 2) / ψ x ^ 2) x := by
    have hdiv := hd_xx.div hd_x hψ_ne
    exact hdiv.congr_deriv (by ring)
  have hkpz : ψ_t / ψ x = ν * ((ψ_xx * ψ x - ψ_x x ^ 2) / ψ x ^ 2 + (ψ_x x / ψ x) ^ 2) := by
    rw [hheat]
    field_simp [hψ_ne]
    ring
  exact ⟨hht, hhx, hhxx, hkpz⟩

/-- **Cole–Hopf Viscous Burgers PDE Theorem (`HasDerivAt`):**
For `u = -2 ν (ψ_x / ψ) = -2 ν ∂_x (log ψ)`, if `ψ > 0` solves the linear heat equation
`ψ_t = ν ψ_xx` and its spatial derivative `ψ_xt = ν ψ_xxx`, then `u` satisfies the exact
viscous Burgers PDE `u_t + u · u_x = ν · u_xx`! -/
theorem coleHopf_burgers_of_heat
    {ψ ψ_x ψ_xx : ℝ → ℝ} {ψ_t_fn ψ_xt_fn : ℝ → ℝ}
    {x t ν ψ_xxx ψ_t ψ_xt : ℝ}
    (hψ_pos : 0 < ψ x)
    (hψ_eq : ψ_t_fn t = ψ x)
    (hψx_eq : ψ_xt_fn t = ψ_x x)
    (hd_x : HasDerivAt ψ (ψ_x x) x)
    (hd_xx : HasDerivAt ψ_x (ψ_xx x) x)
    (hd_xxx : HasDerivAt ψ_xx ψ_xxx x)
    (hd_t : HasDerivAt ψ_t_fn ψ_t t)
    (hd_xt : HasDerivAt ψ_xt_fn ψ_xt t)
    (hheat : ψ_t = ν * ψ_xx x)
    (hheat_x : ψ_xt = ν * ψ_xxx) :
    let u := -2 * ν * (ψ_x x / ψ x)
    let u_x := -2 * ν * ((ψ_xx x * ψ x - ψ_x x ^ 2) / ψ x ^ 2)
    let u_xx :=
      -2 * ν * ((ψ_xxx * ψ x ^ 2 - 3 * ψ_xx x * ψ_x x * ψ x + 2 * ψ_x x ^ 3) / ψ x ^ 3)
    let u_t := -2 * ν * ((ψ_xt * ψ x - ψ_x x * ψ_t) / ψ x ^ 2)
    HasDerivAt (fun y => -2 * ν * (ψ_x y / ψ y)) u_x x ∧
    HasDerivAt (fun y => -2 * ν * ((ψ_xx y * ψ y - ψ_x y ^ 2) / ψ y ^ 2)) u_xx x ∧
    HasDerivAt (fun s => -2 * ν * (ψ_xt_fn s / ψ_t_fn s)) u_t t ∧
    u_t + u * u_x = ν * u_xx := by
  have hψ_ne : ψ x ≠ 0 := ne_of_gt hψ_pos
  have hψt_ne : ψ_t_fn t ≠ 0 := by rw [hψ_eq]; exact hψ_ne
  have hψsq_ne : ψ x ^ 2 ≠ 0 := pow_ne_zero 2 hψ_ne
  have hu_x : HasDerivAt (fun y => -2 * ν * (ψ_x y / ψ y))
      (-2 * ν * ((ψ_xx x * ψ x - ψ_x x ^ 2) / ψ x ^ 2)) x := by
    have hdiv := hd_xx.div hd_x hψ_ne
    exact (hdiv.const_mul (-2 * ν)).congr_deriv (by ring)
  have hu_xx : HasDerivAt (fun y => -2 * ν * ((ψ_xx y * ψ y - ψ_x y ^ 2) / ψ y ^ 2))
      (-2 * ν * ((ψ_xxx * ψ x ^ 2 - 3 * ψ_xx x * ψ_x x * ψ x + 2 * ψ_x x ^ 3) / ψ x ^ 3)) x := by
    have hnum : HasDerivAt (fun y => ψ_xx y * ψ y - ψ_x y ^ 2)
        (ψ_xxx * ψ x + ψ_xx x * ψ_x x - 2 * ψ_x x * ψ_xx x) x := by
      have h1 := hd_xxx.mul hd_x
      have h2 : HasDerivAt (fun y => ψ_x y ^ 2) (2 * ψ_x x ^ (2 - 1) * ψ_xx x) x :=
        hd_xx.pow 2
      exact (h1.sub h2).congr_deriv (by ring)
    have hden : HasDerivAt (fun y => ψ y ^ 2) (2 * ψ x * ψ_x x) x := by
      have hmul : HasDerivAt (fun y => ψ y * ψ y) (ψ_x x * ψ x + ψ x * ψ_x x) x :=
        hd_x.mul hd_x
      simpa [sq] using hmul.congr_deriv (by ring)
    have hdiv := hnum.div hden hψsq_ne
    exact (hdiv.const_mul (-2 * ν)).congr_deriv (by
      field_simp [hψ_ne]
      ring)
  have hu_t : HasDerivAt (fun s => -2 * ν * (ψ_xt_fn s / ψ_t_fn s))
      (-2 * ν * ((ψ_xt * ψ x - ψ_x x * ψ_t) / ψ x ^ 2)) t := by
    have hdiv := hd_xt.div hd_t hψt_ne
    exact (hdiv.const_mul (-2 * ν)).congr_deriv (by rw [hψ_eq, hψx_eq])
  have hpde :
      (-2 * ν * ((ψ_xt * ψ x - ψ_x x * ψ_t) / ψ x ^ 2)) +
        (-2 * ν * (ψ_x x / ψ x)) * (-2 * ν * ((ψ_xx x * ψ x - ψ_x x ^ 2) / ψ x ^ 2)) =
      ν * (-2 * ν * ((ψ_xxx * ψ x ^ 2 - 3 * ψ_xx x * ψ_x x * ψ x + 2 * ψ_x x ^ 3) / ψ x ^ 3)) := by
    rw [hheat, hheat_x]
    field_simp [hψ_ne]
    ring
  exact ⟨hu_x, hu_xx, hu_t, hpde⟩

/-- **Exact `q`-Deformed Modular Viscous Burgers PDE (`differential_constructions_6d.md` Thm. II.3(2), eq. II.18):**
For `Φ(u) = (1 - q) u - q ζ(u)` (`q ≠ 0`), if `ζ' = -℘`, `ζ'' = -℘'`, and `ζ` satisfies
the Weierstrass modular heat equation
`κ ζ_τ = -℘' - 2 (ζ - c_η u) ℘ - 2 c_η ζ + (g₂ / 6) u`,
then `Φ` satisfies the exact closed `q`-Burgers PDE (II.18). -/
theorem qBurgers_modular_of_weierstrass_heat
    {ζ wp : ℝ → ℝ} {ζ_τ_fn : ℝ → ℝ}
    {u τ q κ c_η g2 wp' ζ_τ : ℝ}
    (hq : q ≠ 0)
    (hd_ζ : HasDerivAt ζ (-wp u) u)
    (hd_wp : HasDerivAt wp wp' u)
    (hd_ζτ : HasDerivAt ζ_τ_fn ζ_τ τ)
    (hweierstrass_heat :
      κ * ζ_τ = -wp' - 2 * (ζ u - c_η * u) * wp u - 2 * c_η * ζ u + (g2 / 6) * u) :
    let Φ := (1 - q) * u - q * ζ u
    let Φ' := (1 - q) + q * wp u
    let Φ'' := q * wp'
    let Φ_τ := -q * ζ_τ
    HasDerivAt (fun y => (1 - q) * y - q * ζ y) Φ' u ∧
    HasDerivAt (fun y => (1 - q) + q * wp y) Φ'' u ∧
    HasDerivAt (fun s => (1 - q) * u - q * ζ_τ_fn s) Φ_τ τ ∧
    κ * Φ_τ =
      Φ'' + (2 / q) * ((1 - q) * u - Φ - q * c_η * u) * (Φ' - (1 - q)) +
      2 * c_η * ((1 - q) * u - Φ) - (q * g2 / 6) * u := by
  have hd1 : HasDerivAt (fun y => (1 - q) * y - q * ζ y) ((1 - q) + q * wp u) u := by
    have ha : HasDerivAt (fun y => (1 - q) * y) (1 - q) u := by
      simpa using (hasDerivAt_id u).const_mul (1 - q)
    have hb : HasDerivAt (fun y => q * ζ y) (q * (-wp u)) u := hd_ζ.const_mul q
    exact (ha.sub hb).congr_deriv (by ring)
  have hd2 : HasDerivAt (fun y => (1 - q) + q * wp y) (q * wp') u := by
    simpa using (hd_wp.const_mul q).const_add (1 - q)
  have hdτ : HasDerivAt (fun s => (1 - q) * u - q * ζ_τ_fn s) (-q * ζ_τ) τ := by
    have h := (hd_ζτ.const_mul q).const_sub ((1 - q) * u)
    exact h.congr_deriv (by ring)
  have hpde :
      κ * (-q * ζ_τ) =
        q * wp' +
          (2 / q) * ((1 - q) * u - ((1 - q) * u - q * ζ u) - q * c_η * u) *
            (((1 - q) + q * wp u) - (1 - q)) +
          2 * c_η * ((1 - q) * u - ((1 - q) * u - q * ζ u)) - (q * g2 / 6) * u := by
    have hmul : κ * (-q * ζ_τ) = -q * (κ * ζ_τ) := by ring
    rw [hmul, hweierstrass_heat]
    field_simp [hq]
    ring
  exact ⟨hd1, hd2, hdτ, hpde⟩

/-- **`q = 1` Specialization (`differential_constructions_6d.md` eq. II.19):**
At `q = 1` (`Φ = -ζ`), the `q`-Burgers PDE reduces to the modular viscous Burgers equation
`κ Φ_τ = Φ'' - 2 Φ Φ' - 2 c_η (u Φ' + Φ) - (g₂ / 6) u`. -/
theorem qBurgers_modular_q_one
    {u κ c_η g2 Φ Φ' Φ'' Φ_τ : ℝ}
    (h : κ * Φ_τ =
      Φ'' + (2 / 1) * ((1 - 1) * u - Φ - 1 * c_η * u) * (Φ' - (1 - 1)) +
      2 * c_η * ((1 - 1) * u - Φ) - (1 * g2 / 6) * u) :
    κ * Φ_τ = Φ'' - 2 * Φ * Φ' - 2 * c_η * (u * Φ' + Φ) - (g2 / 6) * u := by
  linarith

/-! ### Schwarzian / Darboux-Riccati & Master Lamé Potential (`differential_constructions_6d.md` Thms. III.1–III.2) -/

/-- **Schwarzian–Darboux Riccati Identity (`differential_constructions_6d.md` eq. III.3):**
With superpotential `W = -(1/2) (Φ'' / Φ')`, `W² + W' = -(1/2) S(Φ) = (3/4)(Φ''/Φ')² - (1/2)(Φ'''/Φ')`. -/
theorem schwarzian_darboux_riccati
    {dΦ ddΦ : ℝ → ℝ} {u dddΦ : ℝ}
    (hdΦ_ne : dΦ u ≠ 0)
    (h1 : HasDerivAt dΦ (ddΦ u) u)
    (h2 : HasDerivAt ddΦ dddΦ u) :
    let W := -(1 / 2 : ℝ) * (ddΦ u / dΦ u)
    let W' := -(1 / 2 : ℝ) * ((dddΦ * dΦ u - ddΦ u ^ 2) / dΦ u ^ 2)
    HasDerivAt (fun y => -(1 / 2 : ℝ) * (ddΦ y / dΦ y)) W' u ∧
    W ^ 2 + W' = (3 / 4 : ℝ) * (ddΦ u / dΦ u) ^ 2 - (1 / 2 : ℝ) * (dddΦ / dΦ u) := by
  have hdW : HasDerivAt (fun y => -(1 / 2 : ℝ) * (ddΦ y / dΦ y))
      (-(1 / 2 : ℝ) * ((dddΦ * dΦ u - ddΦ u ^ 2) / dΦ u ^ 2)) u := by
    have hdiv := h2.div h1 hdΦ_ne
    exact (hdiv.const_mul (-(1 / 2 : ℝ))).congr_deriv (by ring)
  have hricc :
      (-(1 / 2 : ℝ) * (ddΦ u / dΦ u)) ^ 2 +
        (-(1 / 2 : ℝ) * ((dddΦ * dΦ u - ddΦ u ^ 2) / dΦ u ^ 2)) =
      (3 / 4 : ℝ) * (ddΦ u / dΦ u) ^ 2 - (1 / 2 : ℝ) * (dddΦ / dΦ u) := by
    field_simp [hdΦ_ne]
    ring
  exact ⟨hdW, hricc⟩

/-- **Master Schwarzian Potential Formula (`differential_constructions_6d.md` Thm. III.2(1), eq. III.10):**
Over any field `K` (`char K ≠ 2`), substituting the Weierstrass ODEs `wp'² = 4 wp³ - g₂ wp - g₃`
and `wp'' = 6 wp² - g₂/2` into `V_eff = W² + W'` yields the universal 3-term master formula. -/
theorem master_schwarzian_potential {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    {s p wp wp' wp'' g2 g3 : K} (hwp : wp ≠ 0)
    (hode1 : wp' ^ 2 = 4 * wp ^ 3 - g2 * wp - g3)
    (hode2 : wp'' = 6 * wp ^ 2 - g2 / 2) :
    (p ^ 2 / 4 - s / 2 * p * (1 - p) + p / 2) * (wp' ^ 2 / wp ^ 2) - (p / 2) * (wp'' / wp) =
      (2 * s + 1) * p * (p - 1) * wp -
        p * (p + 1 - 2 * s * (1 - p)) * g2 / (4 * wp) -
        p * (p + 2 - 2 * s * (1 - p)) * g3 / (4 * wp ^ 2) := by
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 ^ 2 := by norm_num
    rw [this]; exact pow_ne_zero 2 h2
  rw [hode1, hode2]
  field_simp [h2, h4, hwp]
  ring

/-- **Exact `s = -1/2` Quadratic Cancellation (`differential_constructions_6d.md` Thm. III.2(1)):**
At `s = -1/2`, both `wp` and all `p²` terms vanish identically, leaving `-p (g₂/(2 wp) + 3 g₃/(4 wp²))`. -/
theorem master_schwarzian_s_neg_half {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    {p wp g2 g3 : K} (hwp : wp ≠ 0) :
    (2 * (-(1 / 2 : K)) + 1) * p * (p - 1) * wp -
      p * (p + 1 - 2 * (-(1 / 2 : K)) * (1 - p)) * g2 / (4 * wp) -
      p * (p + 2 - 2 * (-(1 / 2 : K)) * (1 - p)) * g3 / (4 * wp ^ 2) =
    -p * (g2 / (2 * wp) + 3 * g3 / (4 * wp ^ 2)) := by
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 ^ 2 := by norm_num
    rw [this]; exact pow_ne_zero 2 h2
  field_simp [h2, h4, hwp]
  ring

/-- **Universal 1-Gap Lamé Collapse on `s = +1` at ALL 2-Torsion Walls
(`differential_constructions_6d.md` Thm. III.2(3), eqs. III.15–III.16):**
Setting `s = 1`, `p = wp / (wp + α)` yields `-3α + f'(-α)/(2(wp+α)) + 3 f(-α)/(4(wp+α)²)`,
whose double pole vanishes identically at every 2-torsion wall `α = -e_k` (`f(e_k) = 0`)! -/
theorem master_schwarzian_s_one_lame_wall {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    {wp α g2 g3 : K} (hwp : wp ≠ 0) (hden : wp + α ≠ 0) :
    let p := wp / (wp + α)
    (2 * (1 : K) + 1) * p * (p - 1) * wp -
      p * (p + 1 - 2 * (1 : K) * (1 - p)) * g2 / (4 * wp) -
      p * (p + 2 - 2 * (1 : K) * (1 - p)) * g3 / (4 * wp ^ 2) =
    -3 * α + (12 * α ^ 2 - g2) / (2 * (wp + α)) +
      3 * (-4 * α ^ 3 + g2 * α - g3) / (4 * (wp + α) ^ 2) := by
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 ^ 2 := by norm_num
    rw [this]; exact pow_ne_zero 2 h2
  dsimp only
  field_simp [h2, h4, hwp, hden]
  ring

/-- **Double Pole Cancellation on `s = -1` at ALL 2-Torsion Walls
(`differential_constructions_6d.md` Thm. III.2(4), eqs. III.17–III.18):**
At `s = -1`, `p = (-e_k) / (wp - e_k)` with `4 e_k³ - g₂ e_k - g₃ = 0`, BOTH `(wp - e_k)`
poles cancel identically, leaving `-e_k - 2 e_k² / wp - 3 g₃ / (4 wp²)`. -/
theorem master_schwarzian_s_neg_one_wall {K : Type*} [Field K] (h2 : (2 : K) ≠ 0)
    {wp ek g2 g3 : K} (hwp : wp ≠ 0) (hden : wp - ek ≠ 0)
    (hroot : 4 * ek ^ 3 - g2 * ek - g3 = 0) :
    let p := -ek / (wp - ek)
    (2 * (-1 : K) + 1) * p * (p - 1) * wp -
      p * (p + 1 - 2 * (-1 : K) * (1 - p)) * g2 / (4 * wp) -
      p * (p + 2 - 2 * (-1 : K) * (1 - p)) * g3 / (4 * wp ^ 2) =
    -ek - 2 * ek ^ 2 / wp - 3 * g3 / (4 * wp ^ 2) := by
  have h4 : (4 : K) ≠ 0 := by
    have : (4 : K) = 2 ^ 2 := by norm_num
    rw [this]; exact pow_ne_zero 2 h2
  dsimp only
  have hg3 : g3 = 4 * ek ^ 3 - g2 * ek := by linear_combination -hroot
  rw [hg3]
  field_simp [h2, h4, hwp, hden]
  ring

end ColeHopfAndSchwarzian

/-! ## Part 5: Exponential-Family Rank-1 Curvature & `s`-Independent Holonomy Ratio -/

section ExponentialFamilyCurvature

/-- Log-power-mean cumulant generator `f(s, q, x) = (1/s) log((1 - q) + q exp(s x))`
(`x = θ = log w`). -/
noncomputable def logPowerMean (s q x : ℝ) : ℝ :=
  (1 / s) * Real.log ((1 - q) + q * Real.exp (s * x))

/-- Tilted Bernoulli probability `p(s, q, x) = q exp(s x) / ((1 - q) + q exp(s x))`. -/
noncomputable def tiltedBern (s q x : ℝ) : ℝ :=
  (q * Real.exp (s * x)) / ((1 - q) + q * Real.exp (s * x))

/-- Logistic sigmoid `σ(η) = (1 + exp(-η))⁻¹`. -/
noncomputable def sigmoid (η : ℝ) : ℝ :=
  (1 + Real.exp (-η))⁻¹

/-- Natural Bernoulli parameter `logit(q) = log(q / (1 - q))`. -/
noncomputable def logit (q : ℝ) : ℝ :=
  Real.log (q / (1 - q))

private lemma mgf_pos {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    0 < (1 - q) + q * Real.exp (s * x) := by
  have h1 : 0 < 1 - q := by linarith
  have h2 : 0 < q * Real.exp (s * x) := mul_pos hq0 (Real.exp_pos _)
  linarith

private lemma tiltedBern_pos {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    0 < tiltedBern s q x := by
  unfold tiltedBern
  exact div_pos (mul_pos hq0 (Real.exp_pos _)) (mgf_pos hq0 hq1)

private lemma one_sub_tiltedBern {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    1 - tiltedBern s q x = (1 - q) / ((1 - q) + q * Real.exp (s * x)) := by
  unfold tiltedBern
  have hpos : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  field_simp [hpos]
  ring

private lemma tiltedBern_var_pos {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    0 < tiltedBern s q x * (1 - tiltedBern s q x) := by
  rw [one_sub_tiltedBern hq0 hq1]
  have h1 : 0 < 1 - q := by linarith
  exact mul_pos (tiltedBern_pos hq0 hq1) (div_pos h1 (mgf_pos hq0 hq1))

/-- **Natural-Parameter Collapse (`lie_algebroid_6d_kn.md` Thm. II.1(1), eq. II.5):**
`p(s, q, x) = σ(logit(q) + s x)`. -/
theorem tiltedBern_eq_sigmoid {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    tiltedBern s q x = sigmoid (logit q + s * x) := by
  unfold tiltedBern sigmoid logit
  have h1q : 0 < 1 - q := by linarith
  have hq_ne : q ≠ 0 := ne_of_gt hq0
  have h1q_ne : 1 - q ≠ 0 := ne_of_gt h1q
  have hexp_pos : 0 < Real.exp (s * x) := Real.exp_pos _
  have hexp_ne : Real.exp (s * x) ≠ 0 := ne_of_gt hexp_pos
  have hlog : Real.exp (-(Real.log (q / (1 - q)) + s * x)) =
      ((1 - q) / q) * (Real.exp (s * x))⁻¹ := by
    rw [neg_add, Real.exp_add, Real.exp_neg, Real.exp_neg,
      Real.exp_log (div_pos hq0 h1q), inv_div]
  rw [hlog]
  have hmgf : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  have hden : 1 + (1 - q) / q * (Real.exp (s * x))⁻¹ ≠ 0 := by positivity
  field_simp [hq_ne, h1q_ne, hexp_ne, hmgf, hden]
  ring

/-- **`∂_x f(s, q, x) = p(s, q, x)` (`lie_algebroid_6d_kn.md` eq. II.5):**
The `x`-derivative of the log-power-mean cumulant generator equals `tiltedBern s q x`. -/
theorem hasDerivAt_logPowerMean_x {s q x : ℝ} (hs : s ≠ 0) (hq0 : 0 < q) (hq1 : q < 1) :
    HasDerivAt (fun y => logPowerMean s q y) (tiltedBern s q x) x := by
  unfold logPowerMean tiltedBern
  have hmgf : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  have hlin : HasDerivAt (fun y => s * y) s x := by
    simpa using (hasDerivAt_id x).const_mul s
  have hexp : HasDerivAt (fun y => Real.exp (s * y)) (Real.exp (s * x) * s) x :=
    hlin.exp
  have hinner : HasDerivAt (fun y => (1 - q) + q * Real.exp (s * y))
      (q * (Real.exp (s * x) * s)) x := by
    simpa using (hexp.const_mul q).const_add (1 - q)
  have hlog := hinner.log hmgf
  exact (hlog.const_mul (1 / s)).congr_deriv (by
    field_simp [hs, hmgf])

/-- **`∂_q f(s, q, x) = (exp(s x) - 1) / (s ((1 - q) + q exp(s x)))` (`lie_algebroid_6d_kn.md` eq. II.3).** -/
theorem hasDerivAt_logPowerMean_q {s q x : ℝ} (hs : s ≠ 0) (hq0 : 0 < q) (hq1 : q < 1) :
    HasDerivAt (fun r => logPowerMean s r x)
      ((Real.exp (s * x) - 1) / (s * ((1 - q) + q * Real.exp (s * x)))) q := by
  unfold logPowerMean
  have hmgf : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  have hinner : HasDerivAt (fun r => (1 - r) + r * Real.exp (s * x))
      (Real.exp (s * x) - 1) q := by
    have h1 : HasDerivAt (fun r : ℝ => 1 - r) (-1) q :=
      ((hasDerivAt_id q).const_sub (1 : ℝ)).congr_deriv (by ring)
    have h2 : HasDerivAt (fun r : ℝ => r * Real.exp (s * x)) (Real.exp (s * x)) q :=
      ((hasDerivAt_id q).mul_const (Real.exp (s * x))).congr_deriv (by ring)
    exact (h1.add h2).congr_deriv (by ring)
  have hlog := hinner.log hmgf
  exact (hlog.const_mul (1 / s)).congr_deriv (by
    field_simp [hs, hmgf])

/-- **`∂_s ∂_x f = p(1 - p) x` (`lie_algebroid_6d_kn.md` Thm. II.1(2)):**
Exact rank-1 curvature `s`-component. -/
theorem hasDerivAt_tiltedBern_s {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    HasDerivAt (fun r => tiltedBern r q x)
      (tiltedBern s q x * (1 - tiltedBern s q x) * x) s := by
  unfold tiltedBern
  have hmgf : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  have hlin : HasDerivAt (fun r => r * x) x s := by
    simpa using (hasDerivAt_id s).mul_const x
  have hexp : HasDerivAt (fun r => Real.exp (r * x)) (Real.exp (s * x) * x) s := hlin.exp
  have hnum : HasDerivAt (fun r => q * Real.exp (r * x)) (q * (Real.exp (s * x) * x)) s :=
    hexp.const_mul q
  have hden : HasDerivAt (fun r => (1 - q) + q * Real.exp (r * x))
      (q * (Real.exp (s * x) * x)) s := by
    simpa using hnum.const_add (1 - q)
  exact (hnum.div hden hmgf).congr_deriv (by
    field_simp [hmgf])

/-- **`∂_q ∂_x f = p(1 - p) / (q (1 - q))` (`lie_algebroid_6d_kn.md` Thm. II.1(2)):**
Exact rank-1 curvature `q`-component. -/
theorem hasDerivAt_tiltedBern_q {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    HasDerivAt (fun r => tiltedBern s r x)
      (tiltedBern s q x * (1 - tiltedBern s q x) / (q * (1 - q))) q := by
  unfold tiltedBern
  have hmgf : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  have hq_ne : q ≠ 0 := ne_of_gt hq0
  have h1q_ne : 1 - q ≠ 0 := by linarith
  have hnum : HasDerivAt (fun r => r * Real.exp (s * x)) (Real.exp (s * x)) q := by
    simpa using (hasDerivAt_id q).mul_const (Real.exp (s * x))
  have hden : HasDerivAt (fun r => (1 - r) + r * Real.exp (s * x))
      (Real.exp (s * x) - 1) q := by
    have h1 : HasDerivAt (fun r : ℝ => 1 - r) (-1) q :=
      ((hasDerivAt_id q).const_sub (1 : ℝ)).congr_deriv (by ring)
    exact (h1.add hnum).congr_deriv (by ring)
  exact (hnum.div hden hmgf).congr_deriv (by
    set M := (1 - q) + q * Real.exp (s * x) with hM
    have hM_ne : M ≠ 0 := hmgf
    have h1sub : 1 - q * Real.exp (s * x) / M = (1 - q) / M := by
      field_simp [hM_ne]; rw [hM]; ring
    rw [h1sub]
    field_simp [hM_ne, hq_ne, h1q_ne]
    rw [hM]
    ring)

/-- **Schwarz Mixed-Partial Verification `∂_x ∂_q f = ∂_q ∂_x f = p(1 - p) / (q(1 - q))`.** -/
theorem hasDerivAt_logPowerMean_q_x {s q x : ℝ} (hs : s ≠ 0) (hq0 : 0 < q) (hq1 : q < 1) :
    HasDerivAt (fun y => (Real.exp (s * y) - 1) / (s * ((1 - q) + q * Real.exp (s * y))))
      (tiltedBern s q x * (1 - tiltedBern s q x) / (q * (1 - q))) x := by
  unfold tiltedBern
  have hmgf : (1 - q) + q * Real.exp (s * x) ≠ 0 := ne_of_gt (mgf_pos hq0 hq1)
  have hq_ne : q ≠ 0 := ne_of_gt hq0
  have h1q_ne : 1 - q ≠ 0 := by linarith
  have hlin : HasDerivAt (fun y => s * y) s x := by
    simpa using (hasDerivAt_id x).const_mul s
  have hexp : HasDerivAt (fun y => Real.exp (s * y)) (Real.exp (s * x) * s) x := hlin.exp
  have hnum : HasDerivAt (fun y => Real.exp (s * y) - 1) (Real.exp (s * x) * s) x :=
    hexp.sub_const 1
  have hden : HasDerivAt (fun y => s * ((1 - q) + q * Real.exp (s * y)))
      (s * (q * (Real.exp (s * x) * s))) x := by
    have hinner : HasDerivAt (fun y => (1 - q) + q * Real.exp (s * y))
        (q * (Real.exp (s * x) * s)) x := by
      simpa using (hexp.const_mul q).const_add (1 - q)
    exact hinner.const_mul s
  have hden_ne : s * ((1 - q) + q * Real.exp (s * x)) ≠ 0 := mul_ne_zero hs hmgf
  exact (hnum.div hden hden_ne).congr_deriv (by
    set M := (1 - q) + q * Real.exp (s * x) with hM
    have hM_ne : M ≠ 0 := hmgf
    have h1sub : 1 - q * Real.exp (s * x) / M = (1 - q) / M := by
      field_simp [hM_ne]; rw [hM]; ring
    rw [h1sub]
    field_simp [hs, hM_ne, hq_ne, h1q_ne]
    rw [hM]
    ring)

/-- **Flagship `s`-Independent Holonomy Ratio (`lie_algebroid_6d_kn.md` Thm. II.1(2), eq. II.1):**
The Bernoulli variance factor `p(1 - p) > 0` cancels identically, making the curvature
ratio `(∂_s ∂_x f) / (∂_q ∂_x f) = q (1 - q) x` strictly independent of `s`! -/
theorem holonomy_ratio_s_independent {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    (tiltedBern s q x * (1 - tiltedBern s q x) * x) /
      (tiltedBern s q x * (1 - tiltedBern s q x) / (q * (1 - q))) =
    q * (1 - q) * x := by
  have hvar : tiltedBern s q x * (1 - tiltedBern s q x) ≠ 0 :=
    ne_of_gt (tiltedBern_var_pos hq0 hq1)
  rw [div_div_eq_mul_div, mul_comm (tiltedBern s q x * (1 - tiltedBern s q x) * x),
    ← mul_assoc, mul_comm (q * (1 - q)), mul_assoc, mul_div_cancel_left₀ _ hvar]

/-- **Null-Holonomy Kernel Direction (`lie_algebroid_6d_kn.md` Thm. II.1(2)):**
The kernel vector `∂_s - q(1 - q) x ∂_q` annihilates the rank-1 curvature `Ω_Lie`
identically for all `s`. -/
theorem null_holonomy_kernel_s_independent {s q x : ℝ} (hq0 : 0 < q) (hq1 : q < 1) :
    (tiltedBern s q x * (1 - tiltedBern s q x) * x) -
      (q * (1 - q) * x) * (tiltedBern s q x * (1 - tiltedBern s q x) / (q * (1 - q))) = 0 := by
  have hq : q ≠ 0 := ne_of_gt hq0
  have h1q : 1 - q ≠ 0 := by linarith
  field_simp [hq, h1q]
  ring

/-- General exponential-family tilted log-generator `(1/s) (A(λ(q) + s x) - A(λ(q)))`. -/
noncomputable def expFamLogGen (A lam : ℝ → ℝ) (s q x : ℝ) : ℝ :=
  (1 / s) * (A (lam q + s * x) - A (lam q))

/-- **Universal Exponential-Family Rank-1 Curvature Theorem (`lie_algebroid_6d_kn.md` Thm. II.1(3), eq. II.7):**
For ANY 1-parameter exponential family with cumulant generator `A` and natural-parameter
map `λ(q)`, the mixed curvature partials factor through `A''(λ(q) + s x)`, so the
holonomy ratio `x / λ'(q)` is universally independent of `s`. -/
theorem expFam_rank1_holonomy_universal
    {A A' lam : ℝ → ℝ} {s q x A'' lam' : ℝ}
    (hs : s ≠ 0)
    (hA : HasDerivAt A (A' (lam q + s * x)) (lam q + s * x))
    (hA' : HasDerivAt A' A'' (lam q + s * x))
    (hlam : HasDerivAt lam lam' q)
    (hA''_ne : A'' ≠ 0) (hlam'_ne : lam' ≠ 0) :
    HasDerivAt (fun y => expFamLogGen A lam s q y) (A' (lam q + s * x)) x ∧
    HasDerivAt (fun r => A' (lam q + r * x)) (A'' * x) s ∧
    HasDerivAt (fun r => A' (lam r + s * x)) (A'' * lam') q ∧
    (A'' * x) / (A'' * lam') = x / lam' := by
  have hx : HasDerivAt (fun y => expFamLogGen A lam s q y) (A' (lam q + s * x)) x := by
    unfold expFamLogGen
    have hη : HasDerivAt (fun y => lam q + s * y) s x := by
      simpa using ((hasDerivAt_id x).const_mul s).const_add (lam q)
    have hcomp : HasDerivAt (fun y => A (lam q + s * y)) (A' (lam q + s * x) * s) x :=
      hA.comp x hη
    exact ((hcomp.sub_const (A (lam q))).const_mul (1 / s)).congr_deriv (by
      field_simp [hs])
  have hds : HasDerivAt (fun r => A' (lam q + r * x)) (A'' * x) s := by
    have hη : HasDerivAt (fun r => lam q + r * x) x s := by
      simpa using ((hasDerivAt_id s).mul_const x).const_add (lam q)
    exact hA'.comp s hη
  have hdq : HasDerivAt (fun r => A' (lam r + s * x)) (A'' * lam') q := by
    have hη : HasDerivAt (fun r => lam r + s * x) lam' q := hlam.add_const (s * x)
    exact hA'.comp q hη
  have hratio : (A'' * x) / (A'' * lam') = x / lam' := by
    field_simp [hA''_ne, hlam'_ne]
  exact ⟨hx, hds, hdq, hratio⟩

end ExponentialFamilyCurvature

end Hyperops.Groups.EllipticModular5D
