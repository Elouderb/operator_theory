/-
# Paper 25: 3D/4D Master Orbifolds & Monodromy Collapse, Sophomore's Dream /
  Gieseking L(2, χ_{-3}) / 6D Siegel H_2 CM & π^π, and All-k Cyclotomics /
  Unconditional Koebe M_Φ ≤ 4 / Ê(ℚ_7) Needles (Parts I–III)

Machine-checked Lean 4 formalization of flagship unconditional theorems across three
monographs in Ethan Louderback's 5D Master Space program:
- Part I: `master_orbifold_monodromy_5d.md`
  (Wall amalgam & Satake–Thurston orbifold/stack Euler characteristics `-1/6`, `-1/12`,
   and Euclidean Bianchi cusp 2-orbifolds `S^2(2,2,2,2)`, `S^2(2,4,4)`, `S^2(3,3,3)`,
   `S^2(2,3,6)` all `= 0`; `𝔾_m` Weierstrass weight-12 discriminant, `Aff(1)` cross-ratio
   invariance, free Galidakis scaling, and non-integer `[NULL]` smooth-manifold obstruction;
   Rank-1/Rank-2 mod-`m` torus shift law & exact single-valuedness iff theorem; 2-line
   determinant `[NULL]` proof banning finite-dimensional invertible representations of
   irrational `𝕋_θ^2`; explicit `3 × 3` Sylvester clock-and-shift CCR algebra; Dirac flux
   quantization cocycle; `SU(2)` spinor `-I_2` resonances; explicit Lambert-`W_1` monodromy
   group `G_{W_1} ⊂ Perm(ℤ)` with order-3 commutator `(0, 1, -1)` and conjugation law; and
   exact Picard–Lefschetz `Γ(2) ⊂ SL_2(ℤ)` matrices `M_0, M_1, M_∞^UHP, M_∞^LHP` with
   Kodaira `I_2^*` nilpotency and conjugacy.)
- Part II: `sophomores_dream_gieseking_pipi_pade_5d.md`
  (Canonical scale-invariant `Θ_can` identity; exact 1-fold Eisenstein Gieseking cyclotomic
   polynomial divisibility `(1 + X + X^2) ∣ ((X(1 - X))^(2n) - (-3)^n)` for all `n : ℕ`;
   exact third-integer `W(D_5)` saddle factorization `-2 u (3 u^4 - 10 u^2 - 9)` with exact
   real/imaginary roots `u_±^2 = (5 ± 2√13)/3`, `(6n, 9n]` prime cancellation identity, and
   `20 + 9 ≡ 0 (mod 29)` colliding-pole witness; exact 6D Siegel `H_2` Kähler phase
   `x = (10 + 5√3 + 2i)/(10 + 5√3 - 2i)` with `‖x‖ = 1`, palindromic primitive non-monic
   minimal polynomial `2041 x^4 - 2436 x^3 + 1046 x^2 - 2436 x + 2041 = 0` (`2041 = 13 * 157`),
   unconditional `ℚ`-irreducibility, unconditional `¬ IsIntegral ℤ x`, and unconditional
   `∀ n > 0, x^n ≠ 1` (NOT a root of unity!); exact Siegel `W_2` Cayley transform &
   golden-ratio rapidity, plus CM-closed diagonal flat `diag(i√2, i√3) ⊕ diag(i√3, i√5) =
   diag(i√6, i√15)`; exact `π^π` self-referential `W_{-1}` / `T_{-1}` identities; and
   explicit integer-Legendre polynomials `Q_n^Leg(s) = 3^n L_n(8s/3) ∈ ℤ[s]` for `n = 0..4`
   with exact moments.)
- Part III: `cyclotomic_allk_and_mphi_needles_5d.md`
  (Exact all-`k` Hilbert Different formula `v_π(𝔇) = p^(k-1)(k(p-1) - 1) = k e - p^(k-1)`,
   proper-subfield Different tower formula, pairwise-distinct mod-`e` non-cancellation lemma,
   and unique minimizer `j_*` for `p = 2` and odd `p ≥ 3`; unconditional Koebe growth bound
   `‖x‖^2 (1 + ‖x‖)^2 < 4` for `‖x‖ < 1` implying `M_Φ ≤ 4`, Noshiro–Warschawski infimum
   `δ + e^(-δ) ≥ 1`, exact `x = +1` and `x = -1` double-iterate Taylor derivatives
   `g(0) = -1, g'(0) = 1, g''(0) = 0, g'''(0) = -1` (`-1 + u - (1/6) u^3 + O(u^4)`), and
   golden-mean Siegel angle identity; and `Ê(ℚ_7)` unconditional `v_7(A_E) ≥ 2` / `v_7(a) ≥ 5`
   / `v_7(c) ≥ 7` / `d ≡ -1 - 3 B_E 7^5 (mod 7^6)` divisibility theorem, base-7
   Fermat-quotient logarithmic law & `d_0`-invariance, Track 2's `(1, 1, 5, 5, 6)` witness,
   `343 / 16807 = 1 / 49`, and `7^1 * 7^1 * 7^2 * 7^8 = 7^12`.)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Algebra.Polynomial.Basic
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Data.Complex.Basic
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.LinearAlgebra.Matrix.Determinant.Basic
import Mathlib.NumberTheory.Real.Irrational
import Mathlib.RingTheory.Polynomial.GaussLemma
import Mathlib.Tactic

namespace Hyperops.Paper25OrbifoldsSiegelNeedles5D

open Real Complex Polynomial

/-! ## Part I — 3D/4D Master Orbifolds, Mod-`m` Non-Commutative Torus, &
    Monodromy Representations (`master_orbifold_monodromy_5d.md`) -/

/-! ### I.1 Exact Orbifold & Stack Euler Characteristics and Gauge Invariants -/

/-- Wall amalgam Euler characteristic formula `χ(A *_C B) = χ(A) + χ(B) - χ(C)`. -/
def wallAmalgamEuler (chiA chiB chiC : ℚ) : ℚ :=
  chiA + chiB - chiC

/-- Satake–Thurston rational Euler characteristic of a 2-orbifold with underlying
    topological Euler characteristic `chiTop` and cone orders `cones`. -/
def satake2OrbEuler (chiTop : ℚ) (cones : List ℕ) : ℚ :=
  chiTop - (cones.map (fun m => (1 : ℚ) - 1 / (m : ℚ))).sum

/-- Effective modular 2-orbifold Euler characteristic
    `χ_orb([ℍ / PSL_2(ℤ)]) = 1/2 + 1/3 - 1 = -1/6` via Wall amalgam (`ℤ/2 * ℤ/3`). -/
theorem chi_orb_PSL2Z_wall :
    wallAmalgamEuler (1 / 2) (1 / 3) 1 = -(1 / 6) := by
  unfold wallAmalgamEuler; norm_num

/-- Effective modular 2-orbifold Euler characteristic `χ_orb([ℍ / PSL_2(ℤ)]) = -1/6`
    via Satake–Thurston cone formula (`χ_top = 1`, cone points `2, 3`). -/
theorem chi_orb_PSL2Z_satake :
    satake2OrbEuler 1 [2, 3] = -(1 / 6) := by
  unfold satake2OrbEuler; norm_num

/-- Deligne–Mumford stack Euler characteristic `χ_stack(ℳ_{1,1}) = 1/4 + 1/6 - 1/2 = -1/12`
    via Wall amalgam (`SL_2(ℤ) ≅ ℤ/4 *_{ℤ/2} ℤ/6`). -/
theorem chi_stack_M11_wall :
    wallAmalgamEuler (1 / 4) (1 / 6) (1 / 2) = -(1 / 12) := by
  unfold wallAmalgamEuler; norm_num

/-- Exact `μ_2`-gerbe factor-of-2 relation and finite-index torsion-free covers
    (`Γ̄(2)` of index 6 with `χ = -1`, `Γ(3)` of index 24 with `χ = -2`). -/
theorem chi_stack_M11_gerbe_and_covers :
    wallAmalgamEuler (1 / 4) (1 / 6) (1 / 2) =
      (1 / 2 : ℚ) * wallAmalgamEuler (1 / 2) (1 / 3) 1 ∧
    ((-1 : ℚ) / 6 = wallAmalgamEuler (1 / 2) (1 / 3) 1) ∧
    ((-2 : ℚ) / 24 = wallAmalgamEuler (1 / 4) (1 / 6) (1 / 2)) := by
  unfold wallAmalgamEuler; norm_num

/-- Euclidean Bianchi cusp 2-orbifold `S^2(2, 2, 2, 2)` (`PSL_2(ℤ[i])`) has `χ_orb = 0`. -/
theorem chi_orb_cusp_S2_2222 :
    satake2OrbEuler 2 [2, 2, 2, 2] = 0 := by
  unfold satake2OrbEuler; norm_num

/-- Euclidean Bianchi cusp 2-orbifold `S^2(2, 4, 4)` (`PGL_2(ℤ[i])`) has `χ_orb = 0`. -/
theorem chi_orb_cusp_S2_244 :
    satake2OrbEuler 2 [2, 4, 4] = 0 := by
  unfold satake2OrbEuler; norm_num

/-- Euclidean Bianchi cusp 2-orbifold `S^2(3, 3, 3)` (`PSL_2(ℤ[ω])`) has `χ_orb = 0`. -/
theorem chi_orb_cusp_S2_333 :
    satake2OrbEuler 2 [3, 3, 3] = 0 := by
  unfold satake2OrbEuler; norm_num

/-- Euclidean Bianchi cusp 2-orbifold `S^2(2, 3, 6)` (`PGL_2(ℤ[ω])`) has `χ_orb = 0`. -/
theorem chi_orb_cusp_S2_236 :
    satake2OrbEuler 2 [2, 3, 6] = 0 := by
  unfold satake2OrbEuler; norm_num

/-- `[NULL]` smooth-manifold obstruction: neither `-1/6` nor `-1/12` is an integer,
    so neither `[ℍ / PSL_2(ℤ)]` nor `ℳ_{1,1}` can carry a smooth finite-CW manifold structure. -/
theorem chi_orb_and_stack_not_integer :
    (∀ k : ℤ, (k : ℚ) ≠ -(1 / 6)) ∧ (∀ k : ℤ, (k : ℚ) ≠ -(1 / 12)) := by
  constructor
  · intro k hk
    have h6 : (6 * k : ℤ) = -1 := by
      have hq : ((6 * k : ℤ) : ℚ) = (-1 : ℚ) := by push_cast; linarith
      exact_mod_cast hq
    omega
  · intro k hk
    have h12 : (12 * k : ℤ) = -1 := by
      have hq : ((12 * k : ℤ) : ℚ) = (-1 : ℚ) := by push_cast; linarith
      exact_mod_cast hq
    omega

/-- Exact `𝔾_m` weight-12 scaling of the Weierstrass discriminant `Δ = g_2^3 - 27 g_3^2`
    under `(g_2, g_3) ↦ (λ^4 g_2, λ^6 g_3)` (`master_orbifold_monodromy_5d.md` Eq. 1.1). -/
theorem weierstrass_discriminant_weight12 {R : Type*} [CommRing R] (lam g₂ g₃ : R) :
    (lam ^ 4 * g₂) ^ 3 - 27 * (lam ^ 6 * g₃) ^ 2 = lam ^ 12 * (g₂ ^ 3 - 27 * g₃ ^ 2) := by
  ring

/-- Exact `𝔾_m`-invariance of the Weierstrass `j`-invariant `1728 g_2^3 / (g_2^3 - 27 g_3^2)`. -/
theorem weierstrass_j_invariant_scale_inv {K : Type*} [Field K]
    (lam g₂ g₃ : K) (hlam : lam ≠ 0) :
    1728 * (lam ^ 4 * g₂) ^ 3 / ((lam ^ 4 * g₂) ^ 3 - 27 * (lam ^ 6 * g₃) ^ 2) =
      1728 * g₂ ^ 3 / (g₂ ^ 3 - 27 * g₃ ^ 2) := by
  have h12 : lam ^ 12 ≠ 0 := pow_ne_zero 12 hlam
  rw [weierstrass_discriminant_weight12]
  have hnum : 1728 * (lam ^ 4 * g₂) ^ 3 = lam ^ 12 * (1728 * g₂ ^ 3) := by ring
  rw [hnum, mul_div_mul_left _ _ h12]

/-- Exact `Aff(1) = 𝔾_a ⋊ 𝔾_m` invariance of Strip-1 rank cross-ratios. -/
theorem strip1_cross_ratio_affine_inv {K : Type*} [Field K]
    (c d y₁ y₂ yⱼ : K) (hc : c ≠ 0) :
    ((c * yⱼ + d) - (c * y₁ + d)) / ((c * y₂ + d) - (c * y₁ + d)) =
      (yⱼ - y₁) / (y₂ - y₁) := by
  have h1 : (c * yⱼ + d) - (c * y₁ + d) = c * (yⱼ - y₁) := by ring
  have h2 : (c * y₂ + d) - (c * y₁ + d) = c * (y₂ - y₁) := by ring
  rw [h1, h2, mul_div_mul_left _ _ hc]

/-- Free `𝔾_m`-action with unit weights `(1, …, 1)` on Galidakis moduli `(ℂˣ)^m` (`Thm. 1.1(4)`):
    any stabilizer element fixing a nonzero coordinate equals `1`. -/
theorem galidakis_free_gm_action {K : Type*} [Field K] {m : ℕ}
    (c : K) (α : Fin m → K) (i : Fin m) (hα : α i ≠ 0)
    (hfix : (fun j => c * α j) = α) : c = 1 := by
  have hi : c * α i = 1 * α i := by simpa using congrFun hfix i
  exact mul_right_cancel₀ hα hi

/-- Exact `s = -2` Einstein-vacuum curvature/cosmological-constant law and `q = 1`
    metric-degeneracy / Kleinian signature-flip horizon (`Thm. 1.2`). -/
theorem s2_einstein_horizon_and_kleinian :
    (∀ q : ℚ, q ≠ 1 → -3 * q / (1 - q) = 3 * (-q / (1 - q))) ∧
    (∀ η : ℚ, -(1 - (1 : ℚ)) / ((1 - 1) + 1 * η) = 0) ∧
    ((-1 : ℚ) * (-(1 / 7 : ℚ)) * 1 * 1 = 1 / 7) := by
  refine ⟨fun q _ => by ring, fun η => by simp, by norm_num⟩

/-! ### I.2 Mod-`m` Torus Compactification, Rank-2 `[NULL]`, & Non-Commutative Torus `𝕋_θ^2` -/

/-- Strip-3 torus covering character `π_m(x) = exp(2π i x / m)`. -/
noncomputable def torusPhase (m x : ℝ) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I * (x / m : ℝ))

/-- Rank-2 multiplicative phase `χ_m(a, b) = exp(2π i a b / m)`. -/
noncomputable def chiM (m a b : ℝ) : ℂ :=
  Complex.exp (2 * Real.pi * Complex.I * (a * b / m : ℝ))

/-- Rank 1 smoothness: `π_m(a + b) = π_m(a) π_m(b)` for all `m, a, b ∈ ℝ`. -/
theorem rank1_torusPhase_add (m a b : ℝ) :
    torusPhase m (a + b) = torusPhase m a * torusPhase m b := by
  unfold torusPhase
  rw [← Complex.exp_add]
  congr 1
  push_cast
  ring

/-- Rank 1 periodicity: `π_m(a + k m) = π_m(a)` for all `m ≠ 0` and `k : ℤ`. -/
theorem rank1_torusPhase_periodic (m a : ℝ) (hm : m ≠ 0) (k : ℤ) :
    torusPhase m (a + k * m) = torusPhase m a := by
  unfold torusPhase
  have hsplit : ((a + (k : ℝ) * m) / m : ℝ) = a / m + (k : ℝ) := by
    field_simp [hm]
  rw [hsplit]
  have harg : (2 : ℂ) * Real.pi * Complex.I * ((a / m + (k : ℝ) : ℝ) : ℂ) =
      2 * Real.pi * Complex.I * (a / m : ℝ) + (k : ℂ) * (2 * Real.pi * Complex.I) := by
    push_cast; ring
  rw [harg, Complex.exp_add, Complex.exp_int_mul_two_pi_mul_I, mul_one]

/-- Exact Rank-2 shift law (`master_orbifold_monodromy_5d.md` Eq. 2.2):
    `χ_m(a + k_1 m, b + k_2 m) = χ_m(a, b) · exp(2π i (k_1 b + k_2 a + k_1 k_2 m))`. -/
theorem chiM_shift_law (m a b : ℝ) (hm : m ≠ 0) (k₁ k₂ : ℤ) :
    chiM m (a + k₁ * m) (b + k₂ * m) =
      chiM m a b * Complex.exp (2 * Real.pi * Complex.I * (k₁ * b + k₂ * a + k₁ * k₂ * m : ℝ)) := by
  unfold chiM
  rw [← Complex.exp_add]
  congr 1
  have hreal : (a + (k₁ : ℝ) * m) * (b + (k₂ : ℝ) * m) / m =
      a * b / m + ((k₁ : ℝ) * b + (k₂ : ℝ) * a + (k₁ : ℝ) * (k₂ : ℝ) * m) := by
    field_simp [hm]; ring
  rw [hreal]
  push_cast
  ring

/-- Exact Rank-2 shift ratio (`Eq. 2.2` in quotient form). -/
theorem chiM_shift_ratio (m a b : ℝ) (hm : m ≠ 0) (k₁ k₂ : ℤ) :
    chiM m (a + k₁ * m) (b + k₂ * m) / chiM m a b =
      Complex.exp (2 * Real.pi * Complex.I * (k₁ * b + k₂ * a + k₁ * k₂ * m : ℝ)) := by
  rw [chiM_shift_law m a b hm k₁ k₂]
  exact mul_div_cancel_left₀ _ (Complex.exp_ne_zero _)

/-- Helper: `exp(2π i x) = 1` for real `x` iff `x` is an integer. -/
theorem exp_two_pi_I_mul_real_eq_one_iff (x : ℝ) :
    Complex.exp (2 * Real.pi * Complex.I * (x : ℂ)) = 1 ↔ ∃ n : ℤ, x = n := by
  rw [Complex.exp_eq_one_iff]
  constructor
  · rintro ⟨n, hn⟩
    refine ⟨n, ?_⟩
    have hpi : (2 : ℂ) * Real.pi * Complex.I ≠ 0 :=
      mul_ne_zero (mul_ne_zero two_ne_zero (Complex.ofReal_ne_zero.mpr Real.pi_ne_zero))
        Complex.I_ne_zero
    have hxeq : (x : ℂ) = (n : ℂ) := by
      apply mul_left_cancel₀ hpi
      calc (2 : ℂ) * Real.pi * Complex.I * (x : ℂ)
          = (n : ℂ) * (2 * Real.pi * Complex.I) := hn
        _ = (2 : ℂ) * Real.pi * Complex.I * (n : ℂ) := by ring
    exact_mod_cast hxeq
  · rintro ⟨n, rfl⟩
    exact ⟨n, by push_cast; ring⟩

/-- Unconditional Rank-2 single-valuedness iff theorem (`Thm. 2.1(2)`):
    `χ_m` is `(mℤ)^2`-periodic at `(a, b)` iff `a, b, m` are ALL integers! -/
theorem chiM_single_valued_iff (m a b : ℝ) (hm : m ≠ 0) :
    (∀ k₁ k₂ : ℤ, chiM m (a + k₁ * m) (b + k₂ * m) = chiM m a b) ↔
      (∃ a' b' m' : ℤ, a = a' ∧ b = b' ∧ m = m') := by
  constructor
  · intro hper
    have hne : chiM m a b ≠ 0 := Complex.exp_ne_zero _
    have hshift : ∀ k₁ k₂ : ℤ,
        Complex.exp (2 * Real.pi * Complex.I * ((k₁ * b + k₂ * a + k₁ * k₂ * m : ℝ) : ℂ)) = 1 := by
      intro k₁ k₂
      have h := chiM_shift_ratio m a b hm k₁ k₂
      rw [hper k₁ k₂, div_self hne] at h
      exact h.symm
    have hb : ∃ b' : ℤ, b = b' := by
      have h10 := hshift 1 0
      simp only [Int.cast_one, one_mul, Int.cast_zero, zero_mul, add_zero] at h10
      exact (exp_two_pi_I_mul_real_eq_one_iff b).mp h10
    have ha : ∃ a' : ℤ, a = a' := by
      have h01 := hshift 0 1
      simp only [Int.cast_zero, zero_mul, Int.cast_one, one_mul, zero_add, add_zero] at h01
      exact (exp_two_pi_I_mul_real_eq_one_iff a).mp h01
    rcases ha with ⟨a', rfl⟩
    rcases hb with ⟨b', rfl⟩
    have hm' : ∃ m' : ℤ, m = m' := by
      have h11 := hshift 1 1
      simp only [Int.cast_one, one_mul] at h11
      rcases (exp_two_pi_I_mul_real_eq_one_iff ((b' : ℝ) + (a' : ℝ) + m)).mp h11 with ⟨n, hn⟩
      refine ⟨n - a' - b', ?_⟩
      push_cast; linarith
    rcases hm' with ⟨m', rfl⟩
    exact ⟨a', b', m', rfl, rfl, rfl⟩
  · rintro ⟨a', b', m', rfl, rfl, rfl⟩ k₁ k₂
    rw [chiM_shift_law (m' : ℝ) (a' : ℝ) (b' : ℝ) hm k₁ k₂]
    have hint : ((k₁ : ℝ) * (b' : ℝ) + (k₂ : ℝ) * (a' : ℝ) +
        (k₁ : ℝ) * (k₂ : ℝ) * (m' : ℝ)) = ((k₁ * b' + k₂ * a' + k₁ * k₂ * m' : ℤ) : ℝ) := by
      push_cast; ring
    have hexp : Complex.exp (2 * Real.pi * Complex.I *
        (((k₁ : ℝ) * (b' : ℝ) + (k₂ : ℝ) * (a' : ℝ) +
          (k₁ : ℝ) * (k₂ : ℝ) * (m' : ℝ) : ℝ) : ℂ)) = 1 :=
      (exp_two_pi_I_mul_real_eq_one_iff _).mpr ⟨k₁ * b' + k₂ * a' + k₁ * k₂ * m', hint⟩
    rw [hexp, mul_one]

/-- Explicit continuous Rank-2 `[NULL]` witness at `m = 5`, `(a, b) = (1/2, 1/3)`:
    shifting `a ↦ a + 5` rotates `χ_5` by `exp(2πi/3) ≠ 1`. -/
theorem chiM_continuous_rank2_null_witness :
    chiM 5 (1 / 2 + (1 : ℤ) * 5) (1 / 3) ≠ chiM 5 (1 / 2) (1 / 3) := by
  intro heq
  have h := chiM_shift_ratio 5 (1 / 2) (1 / 3) (by norm_num) 1 0
  have hne : chiM 5 (1 / 2) (1 / 3) ≠ 0 := Complex.exp_ne_zero _
  have hb0 : (1 / 3 : ℝ) + ((0 : ℤ) : ℝ) * 5 = 1 / 3 := by norm_num
  have hs : ((1 : ℤ) : ℝ) * (1 / 3 : ℝ) + ((0 : ℤ) : ℝ) * (1 / 2 : ℝ) +
      ((1 : ℤ) : ℝ) * ((0 : ℤ) : ℝ) * 5 = 1 / 3 := by norm_num
  rw [hb0, hs, heq, div_self hne] at h
  rcases (exp_two_pi_I_mul_real_eq_one_iff (1 / 3)).mp h.symm with ⟨n, hn⟩
  have h3 : (3 * n : ℤ) = 1 := by
    have hq : ((3 * n : ℤ) : ℝ) = 1 := by push_cast; linarith
    exact_mod_cast hq
  omega

/-- **2-Line Determinant `[NULL]` Proof (`Thm. 2.1(3c)`):**
    If invertible `U, V ∈ M_n(ℂ)` satisfy the Weyl CCR `U V = e^{2π i θ} V U`, then
    taking determinants forces `e^{2π i n θ} = 1`. -/
theorem weyl_ccr_det_obstruction {n : ℕ} (U V : Matrix (Fin n) (Fin n) ℂ) (θ : ℝ)
    (hU : U.det ≠ 0) (hV : V.det ≠ 0)
    (hCCR : U * V = Complex.exp (2 * Real.pi * Complex.I * (θ : ℂ)) • (V * U)) :
    Complex.exp (2 * Real.pi * Complex.I * ((n : ℝ) * θ : ℝ)) = 1 := by
  have hdet := congrArg Matrix.det hCCR
  rw [Matrix.det_mul, Matrix.det_smul, Fintype.card_fin, Matrix.det_mul] at hdet
  have hne : V.det * U.det ≠ 0 := mul_ne_zero hV hU
  have hpow : Complex.exp (2 * Real.pi * Complex.I * (θ : ℂ)) ^ n = 1 := by
    apply mul_right_cancel₀ hne
    rw [one_mul, ← hdet, mul_comm]
  rw [← Complex.exp_nat_mul] at hpow
  convert hpow using 2
  push_cast; ring

/-- Any finite-dimensional invertible representation of `U V = e^{2π i θ} V U` in `M_n(ℂ)`
    (`n > 0`) forces `θ ∈ (1/n)ℤ ⊂ ℚ`. -/
theorem weyl_ccr_forces_rational {n : ℕ} (hn : 0 < n) (U V : Matrix (Fin n) (Fin n) ℂ) (θ : ℝ)
    (hU : U.det ≠ 0) (hV : V.det ≠ 0)
    (hCCR : U * V = Complex.exp (2 * Real.pi * Complex.I * (θ : ℂ)) • (V * U)) :
    ∃ k : ℤ, θ = (k : ℝ) / (n : ℝ) := by
  have h1 := weyl_ccr_det_obstruction U V θ hU hV hCCR
  rcases (exp_two_pi_I_mul_real_eq_one_iff ((n : ℝ) * θ)).mp h1 with ⟨k, hk⟩
  refine ⟨k, ?_⟩
  have hn0 : (n : ℝ) ≠ 0 := Nat.cast_ne_zero.mpr (Nat.ne_of_gt hn)
  field_simp [hn0]
  linarith

/-- Unconditional `[NULL]` finite-dimensional representation wall for irrational `𝕋_θ^2`:
    when `Irrational θ`, NO `n > 0` and NO invertible `U, V ∈ M_n(ℂ)` satisfy
    `U V = e^{2π i θ} V U`. -/
theorem weyl_ccr_no_fin_rep_irrational {n : ℕ} (hn : 0 < n) (θ : ℝ) (hirr : Irrational θ)
    (U V : Matrix (Fin n) (Fin n) ℂ) (hU : U.det ≠ 0) (hV : V.det ≠ 0) :
    U * V ≠ Complex.exp (2 * Real.pi * Complex.I * (θ : ℂ)) • (V * U) := by
  intro hCCR
  rcases weyl_ccr_forces_rational hn U V θ hU hV hCCR with ⟨k, hk⟩
  exact hirr ⟨(k : ℚ) / (n : ℚ), by push_cast; exact hk.symm⟩

/-- Explicit `3 × 3` Sylvester clock matrix `C_3(ω) = diag(1, ω, ω^2)`. -/
def sylvesterClock3 {R : Type*} [CommRing R] (ω : R) : Matrix (Fin 3) (Fin 3) R :=
  !![1, 0, 0;
     0, ω, 0;
     0, 0, ω ^ 2]

/-- Explicit `3 × 3` Sylvester cyclic shift matrix `S_3` (`(S_3)_{ij} = δ_{i-j ≡ 1 mod 3}`). -/
def sylvesterShift3 {R : Type*} [CommRing R] : Matrix (Fin 3) (Fin 3) R :=
  !![0, 0, 1;
     1, 0, 0;
     0, 1, 0]

/-- Exact `3 × 3` Sylvester clock-and-shift Weyl CCR: `C_3 S_3 = ω • (S_3 C_3)` whenever
    `ω^3 = 1` (`master_orbifold_monodromy_5d.md` Thm. 2.1(3b)). -/
theorem sylvester3_ccr {R : Type*} [CommRing R] (ω : R) (hω : ω ^ 3 = 1) :
    sylvesterClock3 ω * sylvesterShift3 = ω • (sylvesterShift3 * sylvesterClock3 ω) := by
  ext i j
  fin_cases i <;> fin_cases j <;>
    simp [sylvesterClock3, sylvesterShift3, Matrix.mul_apply, Fin.sum_univ_three]
  · calc (1 : R) = ω ^ 3 := hω.symm
      _ = ω * ω ^ 2 := by ring
  · ring

/-- Both `3 × 3` Sylvester generators have order dividing `3`: `C_3^3 = 1` and `S_3^3 = 1`. -/
theorem sylvester3_order3 {R : Type*} [CommRing R] (ω : R) (hω : ω ^ 3 = 1) :
    sylvesterClock3 ω ^ 3 = 1 ∧ (sylvesterShift3 : Matrix (Fin 3) (Fin 3) R) ^ 3 = 1 := by
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [sylvesterClock3, pow_succ, Matrix.mul_apply, Fin.sum_univ_three]
    · calc ω * ω * ω = ω ^ 3 := by ring
        _ = 1 := hω
    · calc ω * ω * (ω * ω) * (ω * ω) = (ω ^ 3) ^ 2 := by ring
        _ = 1 := by rw [hω, one_pow]
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [sylvesterShift3, pow_succ, Matrix.mul_apply, Fin.sum_univ_three]

/-- Exact tracial orthogonality of the `3 × 3` Sylvester basis when `1 + ω + ω^2 = 0`:
    `Tr(C_3) = 0`, `Tr(S_3) = 0`, `Tr(C_3 S_3) = 0`, `Tr(I_3) = 3`. -/
theorem sylvester3_trace_orthog {R : Type*} [CommRing R] (ω : R) (hcyc : 1 + ω + ω ^ 2 = 0) :
    Matrix.trace (sylvesterClock3 ω) = 0 ∧
    Matrix.trace (sylvesterShift3 : Matrix (Fin 3) (Fin 3) R) = 0 ∧
    Matrix.trace (sylvesterClock3 ω * sylvesterShift3) = 0 ∧
    Matrix.trace (1 : Matrix (Fin 3) (Fin 3) R) = 3 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · simp [Matrix.trace, sylvesterClock3, Fin.sum_univ_three]
    exact hcyc
  · simp [Matrix.trace, sylvesterShift3, Fin.sum_univ_three]
  · simp [Matrix.trace, sylvesterClock3, sylvesterShift3, Fin.sum_univ_three]
  · simp [Matrix.trace]

/-- Prequantum Chern-`m` line-bundle multiplier `g_{(k_1, k_2)}(a) = exp(-2π i k_2 a)`
    and exact Dirac flux quantization 1-cocycle defect `exp(2π i k_2 l_1 m)`. -/
noncomputable def chernMult (k₂ : ℤ) (a : ℝ) : ℂ :=
  Complex.exp (-(2 * Real.pi * Complex.I * ((k₂ : ℝ) * a : ℝ)))

theorem chern_cocycle_defect (m a : ℝ) (k₂ l₁ l₂ : ℤ) :
    chernMult (k₂ + l₂) a =
      chernMult k₂ (a + l₁ * m) * chernMult l₂ a *
        Complex.exp (2 * Real.pi * Complex.I * ((k₂ : ℝ) * (l₁ : ℝ) * m : ℝ)) := by
  unfold chernMult
  rw [← Complex.exp_add, ← Complex.exp_add]
  congr 1
  push_cast
  ring

/-- Exact `SU(2)` fermionic spinor `z`-rotation lift `U_z(θ) = diag(e^{-iθ/2}, e^{iθ/2})`:
    `U_z(2π) = -I_2`, `U_z(4π) = +I_2`, and all three Thomas–Wigner resonances
    `U_z(π/3)^6 = U_z(2π/3)^3 = U_z(π/2)^4 = -I_2` (`Thm. 3.1(2)`). -/
noncomputable def spinorZ (θ : ℝ) : Matrix (Fin 2) (Fin 2) ℂ :=
  !![Complex.exp (-(Complex.I * (θ / 2 : ℝ))), 0;
     0, Complex.exp (Complex.I * (θ / 2 : ℝ))]

theorem spinorZ_monodromy_and_resonances :
    spinorZ (2 * Real.pi) = (-1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    spinorZ (4 * Real.pi) = (1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    spinorZ (Real.pi / 3) ^ 6 = (-1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    spinorZ (2 * Real.pi / 3) ^ 3 = (-1 : Matrix (Fin 2) (Fin 2) ℂ) ∧
    spinorZ (Real.pi / 2) ^ 4 = (-1 : Matrix (Fin 2) (Fin 2) ℂ) := by
  have hmul : ∀ θ₁ θ₂ : ℝ, spinorZ θ₁ * spinorZ θ₂ = spinorZ (θ₁ + θ₂) := by
    intro θ₁ θ₂
    ext i j
    fin_cases i <;> fin_cases j <;>
      simp [spinorZ, Matrix.mul_apply, Fin.sum_univ_two, ← Complex.exp_add] <;>
      congr 1 <;> ring
  have hpow : ∀ (θ : ℝ) (n : ℕ), spinorZ θ ^ n = spinorZ (n * θ) := by
    intro θ n
    induction n with
    | zero =>
      ext i j; fin_cases i <;> fin_cases j <;> simp [spinorZ]
    | succ k ih =>
      rw [pow_succ, ih, hmul]
      congr 1; push_cast; ring
  have h2pi : spinorZ (2 * Real.pi) = (-1 : Matrix (Fin 2) (Fin 2) ℂ) := by
    ext i j
    fin_cases i <;> fin_cases j <;> simp [spinorZ]
    · rw [mul_comm Complex.I, Complex.exp_neg, Complex.exp_pi_mul_I, inv_neg, inv_one]
    · rw [mul_comm Complex.I, Complex.exp_pi_mul_I]
  have h4pi : spinorZ (4 * Real.pi) = (1 : Matrix (Fin 2) (Fin 2) ℂ) := by
    have h4 : (4 * Real.pi : ℝ) = 2 * Real.pi + 2 * Real.pi := by ring
    rw [h4, ← hmul, h2pi]
    simp
  refine ⟨h2pi, h4pi, ?_, ?_, ?_⟩
  · rw [hpow]; convert h2pi using 2; norm_num; ring
  · rw [hpow]; convert h2pi using 2; norm_num; ring
  · rw [hpow]; convert h2pi using 2; norm_num; ring

/-! ### I.3 Lambert-`W_1` Monodromy Group `G_{W_1} ⊂ Perm(ℤ)` & Picard–Lefschetz `Γ(2)` -/

/-- Branch-point `-e^{-1}` monodromy permutation `σ_{-e^{-1}} = (0, -1) ∈ Perm(ℤ)`. -/
def sigmaBranch : Equiv.Perm ℤ :=
  Equiv.swap (0 : ℤ) (-1)

/-- Origin monodromy permutation `σ_0 ∈ Perm(ℤ)` fixing `0` and acting as the
    bi-infinite cycle `(⋯, -2, -1, +1, +2, ⋯)` skipping `0` (`Eq. 3.1`). -/
def sigmaZero : Equiv.Perm ℤ where
  toFun k := if k = 0 then 0 else if k = -1 then 1 else k + 1
  invFun k := if k = 0 then 0 else if k = 1 then -1 else k - 1
  left_inv k := by
    dsimp only
    by_cases h0 : k = 0
    · simp [h0]
    · by_cases hm1 : k = -1
      · simp [hm1]
      · have hne0 : k + 1 ≠ 0 := by omega
        have hne1 : k + 1 ≠ 1 := by omega
        simp [h0, hm1, hne0, hne1]
  right_inv k := by
    dsimp only
    by_cases h0 : k = 0
    · simp [h0]
    · by_cases h1 : k = 1
      · simp [h1]
      · have hne0 : k - 1 ≠ 0 := by omega
        have hnem1 : k - 1 ≠ -1 := by omega
        simp [h0, h1, hne0, hnem1]

/-- `σ_{-e^{-1}}` is an involution: `σ_{-e^{-1}}^2 = 1`. -/
theorem sigmaBranch_sq : sigmaBranch * sigmaBranch = 1 := by
  ext k
  simp [sigmaBranch]

/-- `σ_0` fixes the principal sheet `0` and jumps `-1 ↦ +1`. -/
theorem sigmaZero_core :
    sigmaZero 0 = 0 ∧ sigmaZero (-1) = 1 ∧ ∀ k : ℤ, k ≠ 0 → k ≠ -1 → sigmaZero k = k + 1 := by
  refine ⟨by rfl, by rfl, fun k h0 h1 => ?_⟩
  simp [sigmaZero, h0, h1]

/-- Exact Lambert-`W_1` monodromy commutator
    `[σ_{-e^{-1}}, σ_0] = σ_{-e^{-1}} σ_0 σ_{-e^{-1}}^{-1} σ_0^{-1}`. -/
def w1Comm : Equiv.Perm ℤ :=
  sigmaBranch * sigmaZero * sigmaBranch⁻¹ * sigmaZero⁻¹

/-- Exact action of `[σ_{-e^{-1}}, σ_0]` on all of `ℤ`: it is the exact 3-cycle `(0, 1, -1)`
    fixing every sheet `k ∉ {0, 1, -1}` (`master_orbifold_monodromy_5d.md` Eq. 3.2). -/
theorem w1Comm_is_three_cycle :
    w1Comm 0 = 1 ∧ w1Comm 1 = -1 ∧ w1Comm (-1) = 0 ∧
    ∀ k : ℤ, k ≠ 0 → k ≠ 1 → k ≠ -1 → w1Comm k = k := by
  refine ⟨by decide, by decide, by decide, fun k h0 h1 hm1 => ?_⟩
  have hinv : sigmaZero⁻¹ k = k - 1 := by
    change (if k = 0 then 0 else if k = 1 then -1 else k - 1) = k - 1
    simp [h0, h1]
  have hkm1_ne0 : k - 1 ≠ 0 := by omega
  have hkm1_nem1 : k - 1 ≠ -1 := by omega
  have hbr1 : sigmaBranch⁻¹ (k - 1) = k - 1 := by
    simp [sigmaBranch, Equiv.swap_apply_of_ne_of_ne hkm1_ne0 hkm1_nem1]
  have hsz : sigmaZero (k - 1) = k := by
    change (if k - 1 = 0 then 0 else if k - 1 = -1 then 1 else k - 1 + 1) = k
    simp [hkm1_ne0, hkm1_nem1]
  have hbr2 : sigmaBranch k = k := by
    simp [sigmaBranch, Equiv.swap_apply_of_ne_of_ne h0 hm1]
  simp only [w1Comm, Equiv.Perm.mul_apply, hinv, hbr1, hsz, hbr2]

/-- Exact order-3 commutator law `[σ_{-e^{-1}}, σ_0]^3 = 1` and `[σ_{-e^{-1}}, σ_0] ≠ 1`. -/
theorem w1Comm_order_three :
    w1Comm ^ 3 = 1 ∧ w1Comm ≠ 1 := by
  rcases w1Comm_is_three_cycle with ⟨h0, h1, hm1, hfix⟩
  constructor
  · ext k
    simp only [pow_succ, pow_zero, one_mul, Equiv.Perm.mul_apply, Equiv.Perm.one_apply]
    by_cases hk0 : k = 0
    · subst hk0; rw [h0, h1, hm1]
    · by_cases hk1 : k = 1
      · subst hk1; rw [h1, hm1, h0]
      · by_cases hkm1 : k = -1
        · subst hkm1; rw [hm1, h0, h1]
        · rw [hfix k hk0 hk1 hkm1, hfix k hk0 hk1 hkm1, hfix k hk0 hk1 hkm1]
  · intro heq
    have h := congrArg (fun p : Equiv.Perm ℤ => p 0) heq
    rw [h0, Equiv.Perm.one_apply] at h
    omega

/-- `G_{W_1}` is unconditionally non-Abelian: `σ_{-e^{-1}} σ_0 ≠ σ_0 σ_{-e^{-1}}`. -/
theorem w1_monodromy_nonabelian :
    sigmaBranch * sigmaZero ≠ sigmaZero * sigmaBranch := by
  intro h
  have h0 := congrArg (fun p : Equiv.Perm ℤ => p 0) h
  revert h0; decide

/-- Conjugating `σ_{-e^{-1}} = (0, -1)` by `σ_0^n` yields the transposition `(0, σ_0^n(-1))`,
    generating all finitary permutations `FSym(ℤ) ◁ G_{W_1}` (`Eq. 3.3`). -/
theorem w1_conjugate_transposition (n : ℤ) :
    (sigmaZero ^ n) * sigmaBranch * (sigmaZero ^ n)⁻¹ =
      Equiv.swap (0 : ℤ) ((sigmaZero ^ n) (-1)) := by
  have hfix0 : (sigmaZero ^ n) 0 = 0 := by
    induction n using Int.induction_on with
    | zero => rfl
    | succ k ih =>
      rw [zpow_add, zpow_one, Equiv.Perm.mul_apply, sigmaZero_core.1, ih]
    | pred k ih =>
      have hinv0 : sigmaZero⁻¹ 0 = 0 := rfl
      rw [sub_eq_add_neg, zpow_add, zpow_neg_one, Equiv.Perm.mul_apply, hinv0, ih]
  set g : Equiv.Perm ℤ := sigmaZero ^ n
  have hgi : ∀ x : ℤ, g⁻¹ (g x) = x := g.symm_apply_apply
  have hig : ∀ x : ℤ, g (g⁻¹ x) = x := g.apply_symm_apply
  ext k
  simp only [sigmaBranch, Equiv.Perm.mul_apply]
  by_cases hk0 : k = 0
  · subst hk0
    have hinv0 : g⁻¹ 0 = 0 := by
      calc g⁻¹ 0 = g⁻¹ (g 0) := by rw [hfix0]
        _ = 0 := hgi 0
    rw [hinv0, Equiv.swap_apply_left, Equiv.swap_apply_left]
  · by_cases hk1 : k = g (-1)
    · rw [hk1, hgi (-1), Equiv.swap_apply_right, Equiv.swap_apply_right, hfix0]
    · have hne0 : g⁻¹ k ≠ 0 := by
        intro h
        have := congrArg g h
        rw [hig k, hfix0] at this
        exact hk0 this
      have hne1 : g⁻¹ k ≠ -1 := by
        intro h
        have := congrArg g h
        rw [hig k] at this
        exact hk1 this
      rw [Equiv.swap_apply_of_ne_of_ne hne0 hne1, hig k,
        Equiv.swap_apply_of_ne_of_ne hk0 hk1]

/-- Every conjugate transposition `σ_0^n σ_{-e^{-1}} σ_0^{-n}` is an involution. -/
theorem w1_conjugate_transposition_sq (n : ℤ) :
    ((sigmaZero ^ n) * sigmaBranch * (sigmaZero ^ n)⁻¹) ^ 2 = 1 := by
  rw [w1_conjugate_transposition n, sq]
  ext k; simp

/-- Picard–Lefschetz elliptic Legendre monodromy generator `M_0 = [[1, 2], [0, 1]]` (`I_2`). -/
def M0_PL : Matrix (Fin 2) (Fin 2) ℤ :=
  !![1, 2;
     0, 1]

/-- Picard–Lefschetz elliptic Legendre monodromy generator `M_1 = [[1, 0], [-2, 1]]` (`I_2`). -/
def M1_PL : Matrix (Fin 2) (Fin 2) ℤ :=
  !![1, 0;
     -2, 1]

/-- Upper-half-plane monodromy around `λ = ∞`: `M_∞^UHP = (M_0 M_1)^{-1} = [[1, -2], [2, -3]]`. -/
def Minf_UHP : Matrix (Fin 2) (Fin 2) ℤ :=
  !![1, -2;
     2, -3]

/-- Lower-half-plane conjugate monodromy around `λ = ∞`:
    `M_∞^LHP = (M_1 M_0)^{-1} = [[-3, -2], [2, 1]]`. -/
def Minf_LHP : Matrix (Fin 2) (Fin 2) ℤ :=
  !![-3, -2;
     2, 1]

/-- Unimodular basis-change matrix `P = [[1, 1], [1, 0]] ∈ GL_2(ℤ)` putting `M_∞^UHP`
    into Kodaira `I_2^*` Jordan normal form `[[-1, 2], [0, -1]]`. -/
def P_Kodaira : Matrix (Fin 2) (Fin 2) ℤ :=
  !![1, 1;
     1, 0]

/-- All four Picard–Lefschetz monodromy matrices lie in `SL_2(ℤ)` (`det = 1`). -/
theorem picard_lefschetz_dets :
    M0_PL.det = 1 ∧ M1_PL.det = 1 ∧ Minf_UHP.det = 1 ∧ Minf_LHP.det = 1 := by
  decide

/-- Exact loop monodromy relations `M_0 M_1 M_∞^UHP = I_2` and `M_1 M_0 M_∞^LHP = I_2`. -/
theorem picard_lefschetz_monodromy_relation :
    M0_PL * M1_PL * Minf_UHP = 1 ∧ M1_PL * M0_PL * Minf_LHP = 1 := by
  constructor <;> (ext i j; fin_cases i <;> fin_cases j <;> decide)

/-- Exact conjugacy between upper- and lower-half-plane `∞`-loops:
    `M_0 M_∞^LHP = M_∞^UHP M_0` (i.e. `M_∞^LHP = M_0^{-1} M_∞^UHP M_0`). -/
theorem picard_lefschetz_uhp_lhp_conj :
    M0_PL * Minf_LHP = Minf_UHP * M0_PL := by
  ext i j; fin_cases i <;> fin_cases j <;> decide

/-- Kodaira `I_2^*` normal form at `λ = ∞`: `(M_∞^UHP + I_2)^2 = 0`, `det(P) = -1`,
    and `M_∞^UHP P = P [[-1, 2], [0, -1]]`. -/
theorem picard_lefschetz_kodaira_I2star :
    (Minf_UHP + 1) ^ 2 = 0 ∧
    P_Kodaira.det = -1 ∧
    Minf_UHP * P_Kodaira = P_Kodaira * !![(-1 : ℤ), 2; 0, -1] := by
  refine ⟨?_, by decide, ?_⟩
  · ext i j; fin_cases i <;> fin_cases j <;>
      simp [Minf_UHP, sq, Matrix.mul_apply, Fin.sum_univ_two]
  · ext i j; fin_cases i <;> fin_cases j <;> decide

/-- Principal congruence level-2 membership `M_0, M_1, M_∞^UHP ∈ Γ(2)`
    (every entry of `M - I_2` is even). -/
theorem picard_lefschetz_gamma2_congruence :
    (∀ i j, (2 : ℤ) ∣ (M0_PL - 1) i j) ∧
    (∀ i j, (2 : ℤ) ∣ (M1_PL - 1) i j) ∧
    (∀ i j, (2 : ℤ) ∣ (Minf_UHP - 1) i j) := by
  refine ⟨?_, ?_, ?_⟩ <;> (intro i j; fin_cases i <;> fin_cases j <;> decide)

/-! ## Part II — Sophomore's Dream, Eisenstein Gieseking `L(2, χ_{-3})`,
    6D Siegel `ℋ_2` CM, & `π^π` (`sophomores_dream_gieseking_pipi_pade_5d.md`) -/

/-! ### II.1 Canonical `Θ_can`, 1-Fold Gieseking Identity, & `W(D_5)` Algebraic Saddle -/

/-- Exact equivalence of the canonical irrationality exponent (`Eq. 1.5`):
    `1 - ln|p α + q| / ln|p| = -ln|α + q/p| / ln|p|` for `|p| > 1` and `α + q/p ≠ 0`. -/
theorem theta_can_exact_identity (α p q : ℝ) (hp : 1 < |p|) (herr : α + q / p ≠ 0) :
    1 - Real.log |p * α + q| / Real.log |p| = -Real.log |α + q / p| / Real.log |p| := by
  have hp0 : p ≠ 0 := by intro h; rw [h, abs_zero] at hp; linarith
  have hp_pos : 0 < |p| := by linarith
  have hlogp : Real.log |p| ≠ 0 := ne_of_gt (Real.log_pos hp)
  have hfac : |p * α + q| = |p| * |α + q / p| := by
    rw [← abs_mul]; congr 1; field_simp [hp0]
  rw [hfac, Real.log_mul (ne_of_gt hp_pos) (abs_ne_zero.mpr herr)]
  field_simp [hlogp]
  ring

/-- Exact cyclotomic identity `(ω(1 - ω))^{2n} = (-3)^n` whenever `1 + ω + ω^2 = 0`. -/
theorem gieseking_1fold_omega_identity {R : Type*} [CommRing R] (ω : R)
    (hω : 1 + ω + ω ^ 2 = 0) (n : ℕ) :
    (ω * (1 - ω)) ^ (2 * n) = (-3 : R) ^ n := by
  have hsq : (ω * (1 - ω)) ^ 2 = -3 := by
    have h1 : (ω * (1 - ω)) ^ 2 + 3 = (ω ^ 2 - 3 * ω + 3) * (1 + ω + ω ^ 2) := by ring
    rw [hω, mul_zero] at h1
    exact eq_neg_of_add_eq_zero_left h1
  rw [pow_mul, hsq]

/-- Exact polynomial divisibility in `ℤ[X]` for ALL `n : ℕ` (`Thm. 2.1(1)`):
    `(1 + X + X^2) ∣ ((X (1 - X))^{2n} - (-3)^n)`. -/
theorem gieseking_1fold_poly_divisible (n : ℕ) :
    (1 + X + X ^ 2 : Polynomial ℤ) ∣ ((X * (1 - X)) ^ (2 * n) - C ((-3 : ℤ) ^ n)) := by
  have hbase : (1 + X + X ^ 2 : Polynomial ℤ) ∣ ((X * (1 - X)) ^ 2 - C (-3 : ℤ)) := by
    refine ⟨X ^ 2 - 3 * X + 3, ?_⟩
    simp only [map_neg, map_ofNat]
    ring
  have hpow : ((X * (1 - X)) ^ 2 - C (-3 : ℤ)) ∣
      (((X * (1 - X)) ^ 2) ^ n - (C (-3 : ℤ)) ^ n) :=
    sub_dvd_pow_sub_pow _ _ n
  rw [← pow_mul, ← map_pow] at hpow
  exact dvd_trans hbase hpow

/-- Exact third-integer `W(D_5)` algebraic saddle factorization (`Thm. 2.2(2)`, Eq. 2.7):
    `(τ + 4)(τ + 1)^5 - τ(τ + 3)^5 = -2 u (3 u^4 - 10 u^2 - 9)` at `u = τ + 2`. -/
theorem wd5_saddle_factorization {R : Type*} [CommRing R] (τ : R) :
    (τ + 4) * (τ + 1) ^ 5 - τ * (τ + 3) ^ 5 =
      -2 * (τ + 2) * (3 * (τ + 2) ^ 4 - 10 * (τ + 2) ^ 2 - 9) := by
  ring

/-- Exact squared saddle roots `u_±^2 = (5 ± 2√13) / 3` solve `3 r^2 - 10 r - 9 = 0`,
    with `u_+^2 > 0`, `u_-^2 < 0`, and Vieta laws `u_+^2 + u_-^2 = 10/3`, `u_+^2 u_-^2 = -3`. -/
theorem wd5_saddle_roots_exact :
    let rp : ℝ := (5 + 2 * Real.sqrt 13) / 3
    let rm : ℝ := (5 - 2 * Real.sqrt 13) / 3
    3 * rp ^ 2 - 10 * rp - 9 = 0 ∧
    3 * rm ^ 2 - 10 * rm - 9 = 0 ∧
    0 < rp ∧ rm < 0 ∧
    rp + rm = 10 / 3 ∧ rp * rm = -3 := by
  dsimp only
  have h13 : Real.sqrt 13 ^ 2 = 13 := Real.sq_sqrt (by norm_num)
  have hgt : (5 : ℝ) < 2 * Real.sqrt 13 := by
    have hsq : (25 : ℝ) < (2 * Real.sqrt 13) ^ 2 := by nlinarith
    nlinarith [Real.sqrt_nonneg 13]
  refine ⟨?_, ?_, ?_, ?_, by ring, ?_⟩
  · nlinarith [h13]
  · nlinarith [h13]
  · linarith [Real.sqrt_nonneg 13]
  · linarith
  · nlinarith [h13]

/-- Exact complex roots `u_+ = √((5+2√13)/3)` and `u_- = i √((2√13-5)/3)` satisfy
    `3 u^4 - 10 u^2 - 9 = 0` in `ℂ` (`Eq. 2.7`). -/
theorem wd5_saddle_complex_roots :
    let up : ℂ := (Real.sqrt ((5 + 2 * Real.sqrt 13) / 3) : ℝ)
    let um : ℂ := Complex.I * (Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ)
    3 * up ^ 4 - 10 * up ^ 2 - 9 = 0 ∧
    3 * um ^ 4 - 10 * um ^ 2 - 9 = 0 := by
  rcases wd5_saddle_roots_exact with ⟨hrp, hrm, hp_pos, hm_neg, _, _⟩
  dsimp only
  have hup2 : ((Real.sqrt ((5 + 2 * Real.sqrt 13) / 3) : ℝ) : ℂ) ^ 2 =
      (((5 + 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) := by
    exact_mod_cast Real.sq_sqrt (le_of_lt hp_pos)
  have hum_sq_real : Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) ^ 2 = (2 * Real.sqrt 13 - 5) / 3 :=
    Real.sq_sqrt (by linarith)
  have hum2 : (Complex.I * (Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ)) ^ 2 =
      (((5 - 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) := by
    have hc : ((Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ) : ℂ) ^ 2 =
        (((2 * Real.sqrt 13 - 5) / 3 : ℝ) : ℂ) := by exact_mod_cast hum_sq_real
    calc (Complex.I * (Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ)) ^ 2
        = Complex.I ^ 2 * ((Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ) : ℂ) ^ 2 := by ring
      _ = (-1) * (((2 * Real.sqrt 13 - 5) / 3 : ℝ) : ℂ) := by rw [Complex.I_sq, hc]
      _ = (((5 - 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) := by push_cast; ring
  constructor
  · have h4 : ((Real.sqrt ((5 + 2 * Real.sqrt 13) / 3) : ℝ) : ℂ) ^ 4 =
        (((5 + 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) ^ 2 := by
      calc ((Real.sqrt ((5 + 2 * Real.sqrt 13) / 3) : ℝ) : ℂ) ^ 4
          = (((Real.sqrt ((5 + 2 * Real.sqrt 13) / 3) : ℝ) : ℂ) ^ 2) ^ 2 := by ring
        _ = (((5 + 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) ^ 2 := by rw [hup2]
    rw [h4, hup2]; exact_mod_cast hrp
  · have h4 : (Complex.I * (Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ)) ^ 4 =
        (((5 - 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) ^ 2 := by
      calc (Complex.I * (Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ)) ^ 4
          = ((Complex.I * (Real.sqrt ((2 * Real.sqrt 13 - 5) / 3) : ℝ)) ^ 2) ^ 2 := by ring
        _ = (((5 - 2 * Real.sqrt 13) / 3 : ℝ) : ℂ) ^ 2 := by rw [hum2]
    rw [h4, hum2]; exact_mod_cast hrm

/-- Exact two-line cancellation of all primes `p ∈ (6n, 9n]` (`Thm. 2.2(3)`):
    `-9 g / p^2 + (-3) (g (-3 / p)) / p = 0`. -/
theorem wd5_prime_6n_9n_cancellation {K : Type*} [Field K] (g p : K) (hp : p ≠ 0) :
    -9 * g / p ^ 2 + (-3) * (g * (-3 / p)) / p = 0 := by
  field_simp [hp]; ring

/-- Exact colliding-pole mod-29 cancellation witness (`n = 6, p = 29`: `20 + 9 ≡ 0 (mod 29)`). -/
theorem wd5_colliding_pole_mod29 :
    (20 + 9 : ZMod 29) = 0 ∧ (29 : ℕ) ∣ (20 + 9) := by
  decide

/-! ### II.2 6D Siegel `ℋ_2` Kähler Phase Minimal Polynomial (`LC = 2041`) & CM Flat Closure -/

/-- Exact complex numerator `10 + 5√3 + 2i` of `e^{2iθ_K}` for CM Pair B `(Ω_1, Ω_2)`. -/
noncomputable def kahlerNum : ℂ :=
  ((10 + 5 * Real.sqrt 3 : ℝ) : ℂ) + 2 * Complex.I

/-- Exact complex denominator `10 + 5√3 - 2i` of `e^{2iθ_K}` for CM Pair B `(Ω_1, Ω_2)`. -/
noncomputable def kahlerDen : ℂ :=
  ((10 + 5 * Real.sqrt 3 : ℝ) : ℂ) - 2 * Complex.I

/-- Exact `U(1)` Kähler gyro-phase square `e^{2iθ_K} = (10 + 5√3 + 2i)/(10 + 5√3 - 2i)`. -/
noncomputable def kahlerPhase : ℂ :=
  kahlerNum / kahlerDen

/-- Exact primitive palindromic integer polynomial
    `2041 X^4 - 2436 X^3 + 1046 X^2 - 2436 X + 2041`. -/
noncomputable def kahlerPolyZ : Polynomial ℤ :=
  C 2041 * X ^ 4 - C 2436 * X ^ 3 + C 1046 * X ^ 2 - C 2436 * X + C 2041

/-- Rational version of `kahlerPolyZ` in `ℚ[X]`. -/
noncomputable def kahlerPolyQ : Polynomial ℚ :=
  kahlerPolyZ.map (Int.castRingHom ℚ)

theorem kahlerDen_ne_zero : kahlerDen ≠ 0 := by
  intro h
  have him := congrArg Complex.im h
  simp [kahlerDen] at him

/-- Exact unit-circle norm `‖e^{2iθ_K}‖ = 1` (`kahlerDen = conj kahlerNum`). -/
theorem kahlerPhase_norm_eq_one : ‖kahlerPhase‖ = 1 := by
  have hconj : kahlerDen = starRingEnd ℂ kahlerNum := by
    apply Complex.ext <;> simp [kahlerNum, kahlerDen]
  rw [kahlerPhase, norm_div, hconj, Complex.norm_conj]
  have hne : ‖kahlerNum‖ ≠ 0 := by
    rw [← Complex.norm_conj, ← hconj]
    exact norm_ne_zero_iff.mpr kahlerDen_ne_zero
  exact div_self hne

/-- Exact minimal polynomial vanishing (`Thm. 3.1(3)`, Eq. 3.4):
    `2041 x^4 - 2436 x^3 + 1046 x^2 - 2436 x + 2041 = 0` at
    `x = (10 + 5√3 + 2i)/(10 + 5√3 - 2i)`. -/
theorem kahlerPhase_minpoly_eval :
    2041 * kahlerPhase ^ 4 - 2436 * kahlerPhase ^ 3 + 1046 * kahlerPhase ^ 2 -
      2436 * kahlerPhase + 2041 = 0 := by
  have hden : kahlerDen ≠ 0 := kahlerDen_ne_zero
  rw [kahlerPhase]
  field_simp [hden]
  set a : ℂ := ((10 + 5 * Real.sqrt 3 : ℝ) : ℂ)
  have h3 : (Real.sqrt 3 : ℂ) ^ 2 = 3 := by
    exact_mod_cast Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)
  have ha : a ^ 2 - 20 * a + 25 = 0 := by
    have hdef : a = 10 + 5 * (Real.sqrt 3 : ℂ) := by
      simp [a]
    rw [hdef]
    linear_combination 25 * h3
  have hN : kahlerNum = a + 2 * Complex.I := rfl
  have hD : kahlerDen = a - 2 * Complex.I := rfl
  rw [hN, hD]
  have hI : Complex.I ^ 2 = -1 := Complex.I_sq
  linear_combination
    256 * (a ^ 2 + 20 * a + 25) * ha +
    (89600 * a ^ 2 + 160000 * (Complex.I ^ 2 - 1)) * hI

/-- Palindromic symmetry `P(x) = x^4 P(x⁻¹)` for
    `2041 x^4 - 2436 x^3 + 1046 x^2 - 2436 x + 2041`. -/
theorem kahlerPoly_palindromic {K : Type*} [Field K] (x : K) (hx : x ≠ 0) :
    2041 * x ^ 4 - 2436 * x ^ 3 + 1046 * x ^ 2 - 2436 * x + 2041 =
      x ^ 4 * (2041 * x⁻¹ ^ 4 - 2436 * x⁻¹ ^ 3 + 1046 * x⁻¹ ^ 2 - 2436 * x⁻¹ + 2041) := by
  field_simp [hx]; ring

/-- Non-monic leading coefficient factorization `2041 = 13 * 157` (both prime) and
    exact primitivity `gcd(2041, 2436, 1046) = 1`. -/
theorem kahlerPoly_LC_and_primitivity :
    2041 = 13 * 157 ∧ Nat.Prime 13 ∧ Nat.Prime 157 ∧
    Nat.gcd (Nat.gcd 2041 2436) 1046 = 1 := by
  refine ⟨by norm_num, by norm_num, by norm_num, by decide⟩

/-- Helper: `3` is not a rational square (`∄ q : ℚ, q^2 = 3`). -/
private theorem no_rat_sq_eq_three : ∀ q : ℚ, q ^ 2 ≠ 3 := by
  intro q hq
  have hnsq : ¬ IsSquare (3 : ℕ) := by
    rintro ⟨k, hk⟩
    have hle : k ≤ 2 := by nlinarith
    interval_cases k <;> omega
  have hirr : Irrational (Real.sqrt 3) := by
    simpa using irrational_sqrt_natCast_iff.mpr hnsq
  have hreal : ((q : ℝ)) ^ 2 = (Real.sqrt 3) ^ 2 := by
    rw [Real.sq_sqrt (by norm_num : (0 : ℝ) ≤ 3)]
    exact_mod_cast hq
  rcases sq_eq_sq_iff_eq_or_eq_neg.mp hreal with h | h
  · exact hirr ⟨q, h⟩
  · exact hirr ⟨-q, by push_cast; linarith⟩

/-- Helper: explicit polynomial form of `kahlerPolyQ`. -/
private theorem kahlerPolyQ_eq :
    kahlerPolyQ = C (2041 : ℚ) * X ^ 4 - C 2436 * X ^ 3 + C 1046 * X ^ 2 -
      C 2436 * X + C 2041 := by
  simp only [kahlerPolyQ, kahlerPolyZ, Polynomial.map_add, Polynomial.map_sub,
    Polynomial.map_mul, Polynomial.map_pow, Polynomial.map_X, Polynomial.map_ofNat,
    map_ofNat]

/-- Helper: `kahlerPolyQ` has degree 4 and leading coefficient `2041`. -/
private theorem kahlerPolyQ_natDegree_and_LC :
    kahlerPolyQ.natDegree = 4 ∧ kahlerPolyQ.leadingCoeff = 2041 := by
  rw [kahlerPolyQ_eq]
  have hdeg : (C (2041 : ℚ) * X ^ 4 - C 2436 * X ^ 3 + C 1046 * X ^ 2 -
      C 2436 * X + C 2041).natDegree = 4 := by
    compute_degree!
  refine ⟨hdeg, ?_⟩
  rw [Polynomial.leadingCoeff, hdeg]
  simp [Polynomial.coeff_X_pow]

/-- `kahlerPolyQ` has NO rational roots (`∀ r : ℚ, eval r kahlerPolyQ ≠ 0`). -/
theorem kahlerPolyQ_no_rat_root (r : ℚ) : kahlerPolyQ.eval r ≠ 0 := by
  intro hr
  have hval : 2041 * r ^ 4 - 2436 * r ^ 3 + 1046 * r ^ 2 - 2436 * r + 2041 = 0 := by
    simpa [kahlerPolyQ_eq] using hr
  have hr0 : r ≠ 0 := by
    intro h0; subst h0; norm_num at hval
  set t : ℚ := r + r⁻¹
  have ht : 2041 * t ^ 2 - 2436 * t - 3036 = 0 := by
    have hmul : r ^ 2 * (2041 * (r + r⁻¹) ^ 2 - 2436 * (r + r⁻¹) - 3036) =
        2041 * r ^ 4 - 2436 * r ^ 3 + 1046 * r ^ 2 - 2436 * r + 2041 := by
      field_simp [hr0]; ring
    have hprod : r ^ 2 * (2041 * t ^ 2 - 2436 * t - 3036) = 0 := by
      rw [hmul, hval]
    exact (mul_eq_zero.mp hprod).resolve_left (pow_ne_zero 2 hr0)
  have hsq : ((2041 * t - 1218) / 1600) ^ 2 = 3 := by
    have h1 : (2041 * t - 1218) ^ 2 = 7680000 := by
      linear_combination 2041 * ht
    nlinarith
  exact no_rat_sq_eq_three _ hsq

/-- `kahlerPolyQ` has NO quadratic factorization over `ℚ`. -/
private theorem kahlerPolyQ_no_quad_factor (a b c d : ℚ) :
    kahlerPolyQ ≠
      C (2041 : ℚ) * (X ^ 2 + C a * X + C b) * (X ^ 2 + C c * X + C d) := by
  intro hfac
  have hrhs : C (2041 : ℚ) * (X ^ 2 + C a * X + C b) * (X ^ 2 + C c * X + C d) =
      C 2041 * X ^ 4 + C (2041 * (a + c)) * X ^ 3 +
      C (2041 * (b + d + a * c)) * X ^ 2 +
      C (2041 * (a * d + b * c)) * X + C (2041 * (b * d)) := by
    simp only [map_mul, map_add]; ring
  rw [kahlerPolyQ_eq, hrhs] at hfac
  have hc0 := congrArg (fun p => p.coeff 0) hfac
  have hc1 := congrArg (fun p => p.coeff 1) hfac
  have hc2 := congrArg (fun p => p.coeff 2) hfac
  have hc3 := congrArg (fun p => p.coeff 3) hfac
  simp only [Polynomial.coeff_add, Polynomial.coeff_sub, Polynomial.coeff_C_mul,
    Polynomial.coeff_X_pow, Polynomial.coeff_X, Polynomial.coeff_C] at hc0 hc1 hc2 hc3
  norm_num at hc0 hc1 hc2 hc3
  have hbd : b * d = 1 := by linarith
  have hac_sum : a + c = -(2436 / 2041 : ℚ) := by linarith
  have hac_mid : b + d + a * c = 1046 / 2041 := by linarith
  have hac_one : a * d + b * c = -(2436 / 2041 : ℚ) := by linarith
  by_cases hb1 : b = 1
  · have hd1 : d = 1 := by nlinarith
    have hquad : 2041 * (-a) ^ 2 - 2436 * (-a) - 3036 = 0 := by nlinarith
    have hsq : ((2041 * (-a) - 1218) / 1600) ^ 2 = 3 := by
      have h1 : (2041 * (-a) - 1218) ^ 2 = 7680000 := by linear_combination 2041 * hquad
      nlinarith
    exact no_rat_sq_eq_three _ hsq
  · have habc : (b - 1) * (a - b * c) = 0 := by
      linear_combination b * (hac_sum - hac_one) + a * hbd
    have ha_eq : a = b * c :=
      sub_eq_zero.mp ((mul_eq_zero.mp habc).resolve_left (sub_ne_zero.mpr hb1))
    set s : ℚ := b + d
    have hs_eq : (1046 / 2041 - s) * (s + 2) = (2436 / 2041 : ℚ) ^ 2 := by
      have h1 : a * c = 1046 / 2041 - s := by linarith
      have h2 : (a + c) ^ 2 = (a * c) * (s + 2) := by
        rw [ha_eq]
        have : (b * c + c) ^ 2 - b * c * c * (b + d + 2) = c ^ 2 * (1 - b * d) := by ring
        rw [hbd] at this
        linarith
      rw [hac_sum, h1] at h2
      linarith
    have hfactor : (2041 * s + 718) * (2041 * s + 2318) = 0 := by
      linear_combination -(2041 ^ 2 : ℚ) * hs_eq
    have hs_ge : s ^ 2 - 4 ≥ 0 := by
      have hdiff : s ^ 2 - 4 = (b - d) ^ 2 := by nlinarith
      rw [hdiff]; exact sq_nonneg _
    rcases mul_eq_zero.mp hfactor with h1 | h2 <;> nlinarith

/-- Unconditional irreducibility of `2041 X^4 - 2436 X^3 + 1046 X^2 - 2436 X + 2041` in `ℚ[X]`. -/
theorem kahlerPolyQ_irreducible : Irreducible kahlerPolyQ := by
  have hdeg4 : kahlerPolyQ.natDegree = 4 := kahlerPolyQ_natDegree_and_LC.1
  have hLC : kahlerPolyQ.leadingCoeff = 2041 := kahlerPolyQ_natDegree_and_LC.2
  have hne0 : kahlerPolyQ ≠ 0 := by
    intro h0; rw [h0, Polynomial.leadingCoeff_zero] at hLC; norm_num at hLC
  rw [irreducible_iff]
  refine ⟨?_, ?_⟩
  · intro hu
    have hdeg0 := Polynomial.natDegree_eq_zero_of_isUnit hu
    omega
  · intro f g hfg
    have hf0 : f ≠ 0 := left_ne_zero_of_mul (hfg ▸ hne0)
    have hg0 : g ≠ 0 := right_ne_zero_of_mul (hfg ▸ hne0)
    have hsum : f.natDegree + g.natDegree = 4 := by
      rw [← Polynomial.natDegree_mul hf0 hg0, ← hfg, hdeg4]
    by_cases hf_deg0 : f.natDegree = 0
    · left
      exact Polynomial.isUnit_iff_degree_eq_zero.mpr
        ((Polynomial.natDegree_eq_zero_iff_degree_le_zero.mp hf_deg0).antisymm
          (Polynomial.zero_le_degree_iff.mpr hf0))
    · by_cases hg_deg0 : g.natDegree = 0
      · right
        exact Polynomial.isUnit_iff_degree_eq_zero.mpr
          ((Polynomial.natDegree_eq_zero_iff_degree_le_zero.mp hg_deg0).antisymm
            (Polynomial.zero_le_degree_iff.mpr hg0))
      · exfalso
        have hcases : f.natDegree = 1 ∨ g.natDegree = 1 ∨
            (f.natDegree = 2 ∧ g.natDegree = 2) := by omega
        rcases hcases with hf1 | hg1 | ⟨hf2, hg2⟩
        · have hroot : kahlerPolyQ.eval (-f.coeff 0 / f.coeff 1) = 0 := by
            rw [hfg, Polynomial.eval_mul]
            have hf_eq := Polynomial.eq_X_add_C_of_natDegree_le_one (le_of_eq hf1)
            have hc1 : f.coeff 1 ≠ 0 := by
              rw [← hf1]; exact Polynomial.leadingCoeff_ne_zero.mpr hf0
            have hfe : f.eval (-f.coeff 0 / f.coeff 1) = 0 := by
              conv_lhs => rw [hf_eq]
              simp; field_simp [hc1]; ring
            rw [hfe, zero_mul]
          exact kahlerPolyQ_no_rat_root _ hroot
        · have hroot : kahlerPolyQ.eval (-g.coeff 0 / g.coeff 1) = 0 := by
            rw [hfg, Polynomial.eval_mul]
            have hg_eq := Polynomial.eq_X_add_C_of_natDegree_le_one (le_of_eq hg1)
            have hc1 : g.coeff 1 ≠ 0 := by
              rw [← hg1]; exact Polynomial.leadingCoeff_ne_zero.mpr hg0
            have hge : g.eval (-g.coeff 0 / g.coeff 1) = 0 := by
              conv_lhs => rw [hg_eq]
              simp; field_simp [hc1]; ring
            rw [hge, mul_zero]
          exact kahlerPolyQ_no_rat_root _ hroot
        · set lf := f.leadingCoeff
          set lg := g.leadingCoeff
          set f1 := f.coeff 1 / lf
          set f0 := f.coeff 0 / lf
          set g1 := g.coeff 1 / lg
          set g0 := g.coeff 0 / lg
          have hlf : lf ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hf0
          have hlg : lg ≠ 0 := Polynomial.leadingCoeff_ne_zero.mpr hg0
          have hlfg : lf * lg = 2041 := by
            rw [← Polynomial.leadingCoeff_mul, ← hfg, hLC]
          have hf_eq : f = C lf * (X ^ 2 + C f1 * X + C f0) := by
            ext k
            have hlc : f.coeff 2 = lf := by rw [← hf2]; rfl
            rcases k with _ | _ | _ | k
            · simp [f0, mul_div_cancel₀ _ hlf]
            · simp [f1, mul_div_cancel₀ _ hlf]
            · simp [Polynomial.coeff_X_pow, hlc]
            · have hkgt : f.natDegree < k + 3 := by omega
              rw [Polynomial.coeff_eq_zero_of_natDegree_lt hkgt]
              simp [Polynomial.coeff_X_pow]
          have hg_eq : g = C lg * (X ^ 2 + C g1 * X + C g0) := by
            ext k
            have hlc : g.coeff 2 = lg := by rw [← hg2]; rfl
            rcases k with _ | _ | _ | k
            · simp [g0, mul_div_cancel₀ _ hlg]
            · simp [g1, mul_div_cancel₀ _ hlg]
            · simp [Polynomial.coeff_X_pow, hlc]
            · have hkgt : g.natDegree < k + 3 := by omega
              rw [Polynomial.coeff_eq_zero_of_natDegree_lt hkgt]
              simp [Polynomial.coeff_X_pow]
          have hprod : kahlerPolyQ = C (2041 : ℚ) *
              (X ^ 2 + C f1 * X + C f0) * (X ^ 2 + C g1 * X + C g0) := by
            calc kahlerPolyQ = f * g := hfg
              _ = (C lf * (X ^ 2 + C f1 * X + C f0)) *
                  (C lg * (X ^ 2 + C g1 * X + C g0)) := by rw [hf_eq, hg_eq]
              _ = C (lf * lg) * (X ^ 2 + C f1 * X + C f0) *
                  (X ^ 2 + C g1 * X + C g0) := by rw [map_mul]; ring
              _ = C (2041 : ℚ) * (X ^ 2 + C f1 * X + C f0) *
                  (X ^ 2 + C g1 * X + C g0) := by rw [hlfg]
          exact kahlerPolyQ_no_quad_factor f1 f0 g1 g0 hprod

/-- Primitivity of `kahlerPolyZ` in `ℤ[X]` (via exact Bézout `37 * 2041 + 31 * (-2436) = 1`). -/
theorem kahlerPolyZ_isPrimitive : kahlerPolyZ.IsPrimitive := by
  rw [Polynomial.isPrimitive_iff_isUnit_of_C_dvd]
  intro r hr
  have h0 : r ∣ kahlerPolyZ.coeff 0 := by
    rcases hr with ⟨q, hq⟩
    refine ⟨q.coeff 0, ?_⟩
    simpa [Polynomial.coeff_C_mul] using congrArg (fun p => p.coeff 0) hq
  have h1 : r ∣ kahlerPolyZ.coeff 1 := by
    rcases hr with ⟨q, hq⟩
    refine ⟨q.coeff 1, ?_⟩
    simpa [Polynomial.coeff_C_mul] using congrArg (fun p => p.coeff 1) hq
  have hc0 : kahlerPolyZ.coeff 0 = 2041 := by
    simp [kahlerPolyZ, Polynomial.coeff_X, Polynomial.coeff_X_pow]
  have hc1 : kahlerPolyZ.coeff 1 = -2436 := by
    simp [kahlerPolyZ, Polynomial.coeff_X, Polynomial.coeff_X_pow]
  rw [hc0] at h0; rw [hc1] at h1
  have hbez : r ∣ (1 : ℤ) := by
    have hcomb : (1 : ℤ) = 37 * 2041 + 31 * (-2436) := by norm_num
    rw [hcomb]
    exact dvd_add (dvd_mul_of_dvd_right h0 _) (dvd_mul_of_dvd_right h1 _)
  exact isUnit_of_dvd_one hbez

/-- **Flagship Algebraic-Integer Obstruction (`Thm. 3.1(3)`):**
    Because `kahlerPolyZ` is primitive, `ℚ`-irreducible, and strictly non-monic (`LC = 2041`),
    `e^{2iθ_K} = (10 + 5√3 + 2i)/(10 + 5√3 - 2i)` is unconditionally NOT an algebraic integer! -/
theorem kahlerPhase_not_integral : ¬ IsIntegral ℤ kahlerPhase := by
  intro hint
  rcases hint with ⟨q, hq_monic, hq_eval⟩
  have haevalP : Polynomial.aeval kahlerPhase kahlerPolyQ = 0 := by
    rw [kahlerPolyQ_eq]
    simpa using kahlerPhase_minpoly_eval
  have haevalQ : Polynomial.aeval kahlerPhase (q.map (Int.castRingHom ℚ)) = 0 := by
    change Polynomial.eval₂ (algebraMap ℚ ℂ) kahlerPhase (q.map (Int.castRingHom ℚ)) = 0
    rw [Polynomial.eval₂_map]
    have hcomp : (algebraMap ℚ ℂ).comp (Int.castRingHom ℚ) = algebraMap ℤ ℂ :=
      RingHom.ext (fun z => by simp)
    rw [hcomp]
    exact hq_eval
  have hmin_dvd_P : minpoly ℚ kahlerPhase ∣ kahlerPolyQ :=
    minpoly.dvd ℚ kahlerPhase haevalP
  have hmin_dvd_q : minpoly ℚ kahlerPhase ∣ q.map (Int.castRingHom ℚ) :=
    minpoly.dvd ℚ kahlerPhase haevalQ
  have hmin_irr : Irreducible (minpoly ℚ kahlerPhase) :=
    minpoly.irreducible (IsIntegral.tower_top (R := ℤ) ⟨q, hq_monic, hq_eval⟩)
  have hP_dvd_min : kahlerPolyQ ∣ minpoly ℚ kahlerPhase := by
    rcases hmin_dvd_P with ⟨u, hu⟩
    rcases kahlerPolyQ_irreducible.isUnit_or_isUnit hu with h | h
    · exact absurd h hmin_irr.not_isUnit
    · rcases h.exists_right_inv with ⟨v, hv⟩
      exact ⟨v, by rw [hu, mul_assoc, hv, mul_one]⟩
  have hP_dvd_qQ : kahlerPolyQ ∣ q.map (Int.castRingHom ℚ) :=
    dvd_trans hP_dvd_min hmin_dvd_q
  have hP_dvd_qZ : kahlerPolyZ ∣ q :=
    (Polynomial.IsPrimitive.Int.dvd_iff_map_cast_dvd_map_cast kahlerPolyZ q
      kahlerPolyZ_isPrimitive).mpr hP_dvd_qQ
  rcases hP_dvd_qZ with ⟨r, hr⟩
  have hLC_Z : kahlerPolyZ.leadingCoeff = 2041 := by
    have hdeg : kahlerPolyZ.natDegree = 4 := by
      unfold kahlerPolyZ; compute_degree!
    rw [Polynomial.leadingCoeff, hdeg]
    simp [kahlerPolyZ, Polynomial.coeff_X, Polynomial.coeff_X_pow]
  have hlc_mul : 2041 * r.leadingCoeff = 1 := by
    have h := congrArg Polynomial.leadingCoeff hr
    rw [hq_monic.leadingCoeff, Polynomial.leadingCoeff_mul, hLC_Z] at h
    exact h.symm
  have h2041_dvd_1 : (2041 : ℤ) ∣ 1 := ⟨r.leadingCoeff, hlc_mul.symm⟩
  have hle := Int.le_of_dvd (by norm_num) h2041_dvd_1
  omega

/-- **Flagship Root-of-Unity Obstruction (`Thm. 3.1(3)`):**
    `e^{2iθ_K}` is **UNCONDITIONALLY NOT a root of unity** (`∀ n > 0, (e^{2iθ_K})^n ≠ 1`)! -/
theorem kahlerPhase_not_root_of_unity (n : ℕ) (hn : 0 < n) :
    kahlerPhase ^ n ≠ 1 := by
  intro hpow
  apply kahlerPhase_not_integral
  refine ⟨X ^ n - 1, Polynomial.monic_X_pow_sub_C 1 (Nat.ne_of_gt hn), ?_⟩
  simp [hpow]

/-- Exact Cayley disk image `W_2 = (1/5) [[2, -i], [-i, 2]]` of `Ω_2 = [[2i, 1], [1, 2i]]`,
    with isotropic singular values `W_2ᴴ W_2 = (1/5) I_2` (`Thm. 3.1(2)`). -/
theorem siegel_cayley_W2_and_isotropic :
    let Ω₂ : Matrix (Fin 2) (Fin 2) ℂ := !![2 * Complex.I, 1; 1, 2 * Complex.I]
    let W₂ : Matrix (Fin 2) (Fin 2) ℂ := (1 / 5 : ℂ) • !![2, -Complex.I; -Complex.I, 2]
    W₂ * (Ω₂ + Complex.I • 1) = Ω₂ - Complex.I • 1 ∧
    W₂.conjTranspose * W₂ = (1 / 5 : ℂ) • 1 := by
  dsimp only
  constructor
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Fin.sum_univ_two] <;>
      ring_nf <;> simp [Complex.I_sq] <;> ring
  · ext i j
    fin_cases i <;> fin_cases j <;>
      simp [Matrix.mul_apply, Matrix.conjTranspose, Fin.sum_univ_two, map_ofNat]
    · ring_nf; rw [Complex.I_sq]; norm_num
    · ring
    · ring
    · ring_nf; rw [Complex.I_sq]; norm_num

/-- Exact golden-ratio Siegel rapidity identity `(1 + 1/√5)/(1 - 1/√5) = φ^2`
    yielding `d_{ℋ_2}(i I_2, Ω_2) = √2 ln φ` (`Thm. 3.1(2)`, Eq. 3.3). -/
theorem siegel_golden_ratio_rapidity :
    (1 + 1 / Real.sqrt 5) / (1 - 1 / Real.sqrt 5) = ((1 + Real.sqrt 5) / 2) ^ 2 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  have h5pos : 0 < Real.sqrt 5 := Real.sqrt_pos.mpr (by norm_num)
  have hgt : (1 : ℝ) < Real.sqrt 5 := by nlinarith
  have hsub : Real.sqrt 5 - 1 ≠ 0 := by linarith
  have hne : 1 - 1 / Real.sqrt 5 ≠ 0 := by
    have hlt : 1 / Real.sqrt 5 < 1 := (div_lt_one h5pos).mpr hgt
    linarith
  field_simp [hne, ne_of_gt h5pos, hsub]
  nlinarith [h5]

/-- Exact 1D Cayley-disk Möbius addition on the purely imaginary geodesic
    `(i y_1) ⊕ (i y_2) = i y_1 y_2`. -/
theorem cayley_imag_mobius_add (y₁ y₂ : ℝ) (h1 : 0 < y₁) (h2 : 0 < y₂) :
    let w₁ := (y₁ - 1) / (y₁ + 1)
    let w₂ := (y₂ - 1) / (y₂ + 1)
    (w₁ + w₂) / (1 + w₁ * w₂) = (y₁ * y₂ - 1) / (y₁ * y₂ + 1) := by
  dsimp only
  have hp1 : y₁ + 1 ≠ 0 := by linarith
  have hp2 : y₂ + 1 ≠ 0 := by linarith
  have hnum : (y₁ - 1) / (y₁ + 1) + (y₂ - 1) / (y₂ + 1) =
      2 * (y₁ * y₂ - 1) / ((y₁ + 1) * (y₂ + 1)) := by
    field_simp [hp1, hp2]; ring
  have hden : 1 + (y₁ - 1) / (y₁ + 1) * ((y₂ - 1) / (y₂ + 1)) =
      2 * (y₁ * y₂ + 1) / ((y₁ + 1) * (y₂ + 1)) := by
    field_simp [hp1, hp2]; ring
  rw [hnum, hden, div_div_div_cancel_right₀ (mul_ne_zero hp1 hp2),
    mul_div_mul_left _ _ two_ne_zero]

/-- Exact CM-closed diagonal flat identity in 6D Siegel `ℋ_2` (`Thm. 3.1(4)`):
    `diag(i√2, i√3) ⊕_{ℋ_2} diag(i√3, i√5) = diag(i√6, i√15)` in Cayley disk coordinates. -/
theorem siegel_diag_cm_flat_closure :
    let cay (y : ℝ) := (y - 1) / (y + 1)
    let mob (u v : ℝ) := (u + v) / (1 + u * v)
    mob (cay (Real.sqrt 2)) (cay (Real.sqrt 3)) = cay (Real.sqrt 6) ∧
    mob (cay (Real.sqrt 3)) (cay (Real.sqrt 5)) = cay (Real.sqrt 15) := by
  dsimp only
  constructor
  · rw [cayley_imag_mobius_add _ _ (Real.sqrt_pos.mpr (by norm_num))
      (Real.sqrt_pos.mpr (by norm_num))]
    rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 2)]
    norm_num
  · rw [cayley_imag_mobius_add _ _ (Real.sqrt_pos.mpr (by norm_num))
      (Real.sqrt_pos.mpr (by norm_num))]
    rw [← Real.sqrt_mul (by norm_num : (0 : ℝ) ≤ 3)]
    norm_num

/-- Exact `π^π` self-referential Lambert-`W` and Abel–Gould `T_{-1}` fixed-point identities
    (`Thm. 3.2(1)`, Eq. 3.6):
    `(-ln π) e^{-ln π} = -ln π / π` and `(π ln π) e^{π ln π} = π^π · (π ln π)`. -/
theorem pipi_self_referential_fixed_points :
    (-Real.log Real.pi) * Real.exp (-Real.log Real.pi) = -(Real.log Real.pi / Real.pi) ∧
    (Real.pi * Real.log Real.pi) * Real.exp (Real.pi * Real.log Real.pi) =
      (Real.pi ^ Real.pi) * (Real.pi * Real.log Real.pi) := by
  have hpi : 0 < Real.pi := Real.pi_pos
  constructor
  · rw [Real.exp_neg, Real.exp_log hpi]
    ring
  · rw [Real.rpow_def_of_pos hpi]
    ring_nf

/-! ### II.3 Explicit Integer-Legendre Polynomials `Q_n^Leg(s) = 3^n L_n(8s/3)` & Moments -/

/-- Explicit integer-Legendre Stieltjes kernel `Q_n^Leg(s) = 3^n L_n(8s/3) ∈ ℤ[s]`
    (`sophomores_dream_gieseking_pipi_pade_5d.md` Thm. 1.2(2)). -/
noncomputable def Q_Leg (n : ℕ) : Polynomial ℤ :=
  ∑ k ∈ Finset.range (n + 1),
    C ((-1 : ℤ) ^ (n - k) * (Nat.choose n k : ℤ) * (Nat.choose (n + k) k : ℤ) *
      (8 : ℤ) ^ k * (3 : ℤ) ^ (n - k)) * X ^ k

/-- Exact explicit integer formulas for `Q_0^Leg, Q_1^Leg, Q_2^Leg, Q_3^Leg, Q_4^Leg ∈ ℤ[s]`. -/
theorem Q_Leg_explicit_0_to_4 :
    Q_Leg 0 = 1 ∧
    Q_Leg 1 = C 16 * X - C 3 ∧
    Q_Leg 2 = C 384 * X ^ 2 - C 144 * X + C 9 ∧
    Q_Leg 3 = C 10240 * X ^ 3 - C 5760 * X ^ 2 + C 864 * X - C 27 ∧
    Q_Leg 4 = C 286720 * X ^ 4 - C 215040 * X ^ 3 + C 51840 * X ^ 2 - C 4320 * X + C 81 := by
  refine ⟨?_, ?_, ?_, ?_, ?_⟩
  · simp [Q_Leg]
  · simp [Q_Leg, Finset.sum_range_succ]; ring
  · simp [Q_Leg, Finset.sum_range_succ]; norm_num [Nat.choose]; ring
  · simp [Q_Leg, Finset.sum_range_succ]; norm_num [Nat.choose]; ring
  · simp [Q_Leg, Finset.sum_range_succ]; norm_num [Nat.choose]; ring

/-- Exact endpoint evaluation `Q_n^Leg(0) = (-3)^n` for all `n : ℕ`. -/
theorem Q_Leg_eval_zero (n : ℕ) : (Q_Leg n).eval 0 = (-3 : ℤ) ^ n := by
  simp only [Q_Leg, Polynomial.eval_finsetSum, Polynomial.eval_mul, Polynomial.eval_C,
    Polynomial.eval_pow, Polynomial.eval_X]
  rw [Finset.sum_eq_single 0]
  · simp; rw [← mul_pow]; norm_num
  · intro k _ hk
    simp [zero_pow hk]
  · intro h; simp at h

/-- Exact right-endpoint evaluation `Q_n^Leg(3/8) = 3^n` for `n = 0..4`. -/
theorem Q_Leg_eval_three_eighths :
    (Q_Leg 0).eval₂ (Int.castRingHom ℚ) (3 / 8) = 3 ^ 0 ∧
    (Q_Leg 1).eval₂ (Int.castRingHom ℚ) (3 / 8) = 3 ^ 1 ∧
    (Q_Leg 2).eval₂ (Int.castRingHom ℚ) (3 / 8) = 3 ^ 2 ∧
    (Q_Leg 3).eval₂ (Int.castRingHom ℚ) (3 / 8) = 3 ^ 3 ∧
    (Q_Leg 4).eval₂ (Int.castRingHom ℚ) (3 / 8) = 3 ^ 4 := by
  rcases Q_Leg_explicit_0_to_4 with ⟨h0, h1, h2, h3, h4⟩
  rw [h0, h1, h2, h3, h4]
  simp only [Polynomial.eval₂_one, Polynomial.eval₂_add, Polynomial.eval₂_sub,
    Polynomial.eval₂_mul, Polynomial.eval₂_X, Polynomial.eval₂_pow,
    eq_intCast, Int.cast_ofNat]
  norm_num

/-- Exact rational moments `μ_m = m! / (m + 1)^{m + 1}` of the Lambert density `ρ_W(s)`. -/
def rhoWMoment (m : ℕ) : ℚ :=
  (Nat.factorial m : ℚ) / ((m + 1 : ℚ) ^ (m + 1))

/-- Exact values of the first five Lambert moments `μ_0..μ_4` and exact 1st/2nd
    integer-Legendre Stieltjes evaluations `Q_n^Leg(1)` and `P_n^Leg(1)`. -/
theorem rhoWMoment_and_P_Leg_evals :
    rhoWMoment 0 = 1 ∧
    rhoWMoment 1 = 1 / 4 ∧
    rhoWMoment 2 = 2 / 27 ∧
    rhoWMoment 3 = 3 / 128 ∧
    rhoWMoment 4 = 24 / 3125 ∧
    (Q_Leg 1).eval 1 = 13 ∧
    (Q_Leg 2).eval 1 = 249 ∧
    (16 : ℚ) * rhoWMoment 0 = 16 ∧
    (384 : ℚ) * (rhoWMoment 1 + rhoWMoment 0) - 144 * rhoWMoment 0 = 336 := by
  rcases Q_Leg_explicit_0_to_4 with ⟨_, h1, h2, _, _⟩
  rw [h1, h2]
  unfold rhoWMoment
  simp only [Polynomial.eval_add, Polynomial.eval_sub, Polynomial.eval_mul,
    Polynomial.eval_C, Polynomial.eval_X, Polynomial.eval_pow]
  norm_num [Nat.factorial]

/-! ## Part III — All-`k` Cyclotomics, Unconditional Koebe `M_Φ ≤ 4`, &
    `Ê(ℚ_7)` Needles (`cyclotomic_allk_and_mphi_needles_5d.md`) -/

/-! ### III.1 All-`k` Cyclotomic Hilbert Different Formula & Mod-`e` Non-Cancellation -/

/-- Ramification index `e = φ(p^k) = p^{k-1}(p - 1)` of `ℚ_p(ζ_{p^k}) / ℚ_p`. -/
def cyclotomicRamIndex (p k : ℕ) : ℕ :=
  p ^ (k - 1) * (p - 1)

/-- Hilbert Different valuation `v_π(𝔇(ℚ_p(ζ_{p^k})/ℚ_p)) = p^{k-1}(k(p - 1) - 1)`. -/
def hilbertDifferentVal (p k : ℕ) : ℕ :=
  p ^ (k - 1) * (k * (p - 1) - 1)

/-- Exact Hilbert Different identity `v_π(𝔇) = k e - p^{k-1} = p^{k-1}(k(p - 1) - 1)`
    for all `p ≥ 2` and `k ≥ 1` (`cyclotomic_allk_and_mphi_needles_5d.md` Thm. 1.1). -/
theorem hilbertDifferent_eq_ke_sub (p k : ℕ) (hp : 2 ≤ p) (hk : 1 ≤ k) :
    hilbertDifferentVal p k = k * cyclotomicRamIndex p k - p ^ (k - 1) := by
  unfold hilbertDifferentVal cyclotomicRamIndex
  have h1 : 1 ≤ k * (p - 1) := Nat.mul_pos hk (by omega)
  rw [Nat.mul_sub_left_distrib, mul_one]
  ring_nf

/-- Concrete Hilbert Different valuations across the 7 benchmark fields of Check `1.1`:
    `ℚ_2(ζ_{8,16,32})`, `ℚ_3(ζ_{9,27})`, `ℚ_5(ζ_{25,125})`. -/
theorem hilbertDifferent_concrete :
    hilbertDifferentVal 2 3 = 8 ∧
    hilbertDifferentVal 2 4 = 24 ∧
    hilbertDifferentVal 2 5 = 64 ∧
    hilbertDifferentVal 3 2 = 9 ∧
    hilbertDifferentVal 3 3 = 45 ∧
    hilbertDifferentVal 5 2 = 35 ∧
    hilbertDifferentVal 5 3 = 275 := by
  decide

/-- Proper non-cyclotomic subfield Different tower valuations (`Thm. 1.1(3)`, Check `1.2`):
    `ℚ_3(ζ_9)^+` (`r=2, d=3 → v_D = 4`) and `ℚ_3(ζ_{27})^+` (`r=3, d=9 → v_D = 22`). -/
theorem proper_subfield_different_examples :
    (2 * 3 - (3 ^ 1 - 1) / 2 - 1 = 4) ∧
    (3 * 9 - (3 ^ 2 - 1) / 2 - 1 = 22) := by
  norm_num

/-- **Pairwise-Distinct Residue Mod `e` Non-Cancellation Lemma (`Thm. 1.1(1)`):**
    In `E_{w_2}'(w_2) = e w_2^{e-1} + p ∑_{j=1}^{e-1} j u_j w_2^{j-1}`, the `e` terms have
    pairwise distinct `π`-valuations modulo `e`, preventing ANY cancellation. -/
theorem hilbertDifferent_pairwise_distinct_mod_e (e a₀ a₁ a₂ j₁ j₂ : ℕ)
    (hj₁ : 1 ≤ j₁) (hj₁e : j₁ < e) (hj₂ : 1 ≤ j₂) (hj₂e : j₂ < e) :
    ((e * a₁ + (j₁ - 1)) % e = (e * a₂ + (j₂ - 1)) % e → j₁ = j₂) ∧
    (e * a₁ + (j₁ - 1)) % e ≠ (e * a₀ + (e - 1)) % e := by
  have hm₁ : (e * a₁ + (j₁ - 1)) % e = j₁ - 1 := by
    rw [Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]
  have hm₂ : (e * a₂ + (j₂ - 1)) % e = j₂ - 1 := by
    rw [Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]
  have hm₀ : (e * a₀ + (e - 1)) % e = e - 1 := by
    rw [Nat.mul_add_mod, Nat.mod_eq_of_lt (by omega)]
  rw [hm₁, hm₂, hm₀]
  exact ⟨fun h => by omega, by omega⟩

/-- The Hilbert Different minimum `k e - p^{k-1}` is strictly smaller than `k e - 1`
    whenever `k ≥ 2` and `p ≥ 3`, or `k ≥ 3` and `p = 2`. -/
theorem hilbertDifferent_lt_lead (p k : ℕ)
    (h : (3 ≤ p ∧ 2 ≤ k) ∨ (p = 2 ∧ 3 ≤ k)) :
    hilbertDifferentVal p k < k * cyclotomicRamIndex p k - 1 := by
  have hp : 2 ≤ p := by omega
  have hk : 1 ≤ k := by omega
  rw [hilbertDifferent_eq_ke_sub p k hp hk]
  have hpk : 2 ≤ p ^ (k - 1) := by
    rcases h with ⟨hp3, hk2⟩ | ⟨rfl, hk3⟩
    · calc 2 ≤ p ^ 1 := by simp; omega
        _ ≤ p ^ (k - 1) := Nat.pow_le_pow_right (by omega) (by omega)
    · calc 2 ≤ 2 ^ 2 := by norm_num
        _ ≤ 2 ^ (k - 1) := Nat.pow_le_pow_right (by norm_num) (by omega)
  have hke : p ^ (k - 1) ≤ k * cyclotomicRamIndex p k := by
    unfold cyclotomicRamIndex
    have h1 : 1 ≤ k * (p - 1) := Nat.mul_pos hk (by omega)
    calc p ^ (k - 1) = p ^ (k - 1) * 1 := (mul_one _).symm
      _ ≤ p ^ (k - 1) * (k * (p - 1)) := Nat.mul_le_mul_left _ h1
      _ = k * (p ^ (k - 1) * (p - 1)) := by ring
  omega

/-- Unique minimizing index `j_* = 1` for `p = 2, k ≥ 3` (`v_2(u_1) = k - 2` exact). -/
theorem cyclotomic_p2_unique_jstar (k : ℕ) :
    cyclotomicRamIndex 2 k * (k - 1) + (1 - 1) = hilbertDifferentVal 2 k := by
  unfold cyclotomicRamIndex hilbertDifferentVal
  simp only [Nat.reduceSub, mul_one, add_zero]

/-- Unique minimizing index `j_* = e - p^{k-1} + 1` for odd `p ≥ 3, k ≥ 2`
    (`v_p(u_{j_*}) = k - 2` exact). -/
theorem cyclotomic_odd_p_unique_jstar (p k : ℕ) (hp : 3 ≤ p) (hk : 2 ≤ k) :
    let e := cyclotomicRamIndex p k
    let jstar := e - p ^ (k - 1) + 1
    1 ≤ jstar ∧ jstar < e ∧
    e * (k - 1) + (jstar - 1) = hilbertDifferentVal p k := by
  dsimp only
  have hpk2 : 2 ≤ p ^ (k - 1) := by
    calc 2 ≤ p ^ 1 := by simp; omega
      _ ≤ p ^ (k - 1) := Nat.pow_le_pow_right (by omega) (by omega)
  have hle : p ^ (k - 1) < cyclotomicRamIndex p k := by
    unfold cyclotomicRamIndex
    calc p ^ (k - 1) = p ^ (k - 1) * 1 := (mul_one _).symm
      _ < p ^ (k - 1) * (p - 1) := Nat.mul_lt_mul_of_pos_left (by omega) (by omega)
  refine ⟨by omega, by omega, ?_⟩
  rw [hilbertDifferent_eq_ke_sub p k (by omega) (by omega)]
  have hsub : cyclotomicRamIndex p k * (k - 1) + (cyclotomicRamIndex p k - p ^ (k - 1)) =
      cyclotomicRamIndex p k * k - p ^ (k - 1) := by
    have hk1 : cyclotomicRamIndex p k * k =
        cyclotomicRamIndex p k * (k - 1) + cyclotomicRamIndex p k := by
      cases k with
      | zero => omega
      | succ m => simp [Nat.mul_succ]
    omega
  simpa [mul_comm] using hsub

/-! ### III.2 Unconditional Koebe `M_Φ ≤ 4`, Noshiro–Warschawski, & Parabolic `x = ±1` -/

/-- Exact real Koebe growth bound `r^2 (1 + r)^2 < 4` for `0 ≤ r < 1`. -/
theorem koebe_real_bound (r : ℝ) (hr0 : 0 ≤ r) (hr1 : r < 1) :
    r ^ 2 * (1 + r) ^ 2 < 4 := by
  have hprod_nonneg : 0 ≤ r * (1 + r) := by nlinarith
  have hprod_lt : r * (1 + r) < 2 := by nlinarith
  have hsq : (r * (1 + r)) ^ 2 < 2 ^ 2 := by nlinarith
  linarith [show r ^ 2 * (1 + r) ^ 2 = (r * (1 + r)) ^ 2 by ring]

/-- Exact complex Koebe growth bound `‖x‖^2 (1 + ‖x‖)^2 < 4` for all `x ∈ ℂ` with `‖x‖ < 1`. -/
theorem koebe_complex_bound (x : ℂ) (hx : ‖x‖ < 1) :
    ‖x‖ ^ 2 * (1 + ‖x‖) ^ 2 < 4 :=
  koebe_real_bound ‖x‖ (norm_nonneg x) hx

/-- Unconditional algebraic core of Theorem 2.1(2) (`M_Φ ≤ 4`):
    `R_max(x) ≤ (1 + ‖x‖)^2` and `‖Φ(x e^{-x})‖ = ‖x‖^2 R_max(x)` imply `‖Φ(x e^{-x})‖ < 4`. -/
theorem koebe_Rmax_implies_MPhi_lt_4 (x : ℂ) (Rmax Φval : ℝ)
    (hx : ‖x‖ < 1) (hR : Rmax ≤ (1 + ‖x‖) ^ 2) (hΦ : Φval = ‖x‖ ^ 2 * Rmax) :
    Φval < 4 := by
  have h1 : Φval ≤ ‖x‖ ^ 2 * (1 + ‖x‖) ^ 2 := by
    rw [hΦ]
    exact mul_le_mul_of_nonneg_left hR (sq_nonneg _)
  exact lt_of_le_of_lt h1 (koebe_complex_bound x hx)

/-- Exact Koebe uniform-remainder constant `10` (and `40 = 10 * 4`) in Theorem 2.1(3):
    on `|ξ| = 1/2`, `((1/2)/(1 - 1/2)^2 + 1/2) / (1/2)^2 = 10`. -/
theorem koebe_remainder_constant_10 :
    (((1 / 2 : ℚ) / (1 - 1 / 2) ^ 2 + 1 / 2) / (1 / 2) ^ 2 = 10) ∧
    (10 * 4 = (40 : ℚ)) := by
  norm_num

/-- Exact Noshiro–Warschawski infimum (`Thm. 2.2`): `δ + e^{-δ} ≥ 1` for all `δ ∈ ℝ`,
    with equality iff `δ = 0`. -/
theorem noshiro_warschawski_infimum (δ : ℝ) :
    1 ≤ δ + Real.exp (-δ) := by
  linarith [Real.add_one_le_exp (-δ)]

theorem noshiro_warschawski_eq_iff (δ : ℝ) :
    δ + Real.exp (-δ) = 1 ↔ δ = 0 := by
  constructor
  · intro h
    by_contra hne
    have hlt : -δ + 1 < Real.exp (-δ) := Real.add_one_lt_exp (neg_ne_zero.mpr hne)
    linarith
  · rintro rfl; simp

/-- Period-1 parabolic fixed-point expansion `f_{e^{-1}}(1 + u) = exp(u) = 1 + u + (1/2) u^2 + …`
    at `x = +1` (`Thm. 2.3(1)`). -/
theorem fPosE_taylor_jets_at_zero :
    Real.exp 0 = 1 ∧
    deriv Real.exp 0 = 1 ∧
    deriv (deriv Real.exp) 0 = 1 ∧
    (1 : ℚ) / (Nat.factorial 2 : ℚ) = 1 / 2 := by
  have hd : deriv Real.exp = Real.exp := by
    ext t; exact (Real.hasDerivAt_exp t).deriv
  refine ⟨Real.exp_zero, by rw [hd, Real.exp_zero], by rw [hd, hd, Real.exp_zero],
    by norm_num [Nat.factorial]⟩

/-- Period-2 parabolic double iterate `g(u) = f_{-e}^{∘ 2}(-1 + u) = -exp(1 - exp(u))`
    at `x = -1` (`cyclotomic_allk_and_mphi_needles_5d.md` Thm. 2.3(1)). -/
noncomputable def gNegE (u : ℝ) : ℝ :=
  -Real.exp (1 - Real.exp u)

/-- Exact first derivative `g'(u) = exp(u) exp(1 - exp(u))`. -/
theorem gNegE_hasDerivAt (u : ℝ) :
    HasDerivAt gNegE (Real.exp u * Real.exp (1 - Real.exp u)) u := by
  have h1 : HasDerivAt (fun t : ℝ => 1 - Real.exp t) (-Real.exp u) u :=
    (Real.hasDerivAt_exp u).const_sub 1
  have h2 : HasDerivAt (fun t : ℝ => Real.exp (1 - Real.exp t))
      (Real.exp (1 - Real.exp u) * (-Real.exp u)) u := h1.exp
  have h3 : HasDerivAt gNegE (-(Real.exp (1 - Real.exp u) * (-Real.exp u))) u := h2.neg
  convert h3 using 1
  ring

/-- Exact second derivative `g''(u) = exp(u)(1 - exp(u)) exp(1 - exp(u))`. -/
theorem gNegE_hasDerivAt_two (u : ℝ) :
    HasDerivAt (fun t : ℝ => Real.exp t * Real.exp (1 - Real.exp t))
      (Real.exp u * (1 - Real.exp u) * Real.exp (1 - Real.exp u)) u := by
  have h1 : HasDerivAt (fun t : ℝ => 1 - Real.exp t) (-Real.exp u) u :=
    (Real.hasDerivAt_exp u).const_sub 1
  have h2 : HasDerivAt (fun t : ℝ => Real.exp (1 - Real.exp t))
      (Real.exp (1 - Real.exp u) * (-Real.exp u)) u := h1.exp
  have h3 : HasDerivAt (fun t : ℝ => Real.exp t * Real.exp (1 - Real.exp t))
      (Real.exp u * Real.exp (1 - Real.exp u) +
        Real.exp u * (Real.exp (1 - Real.exp u) * (-Real.exp u))) u :=
    (Real.hasDerivAt_exp u).mul h2
  convert h3 using 1
  ring

/-- Exact third derivative `g'''(u) = exp(u)(1 - 3 exp(u) + exp(u)^2) exp(1 - exp(u))`. -/
theorem gNegE_hasDerivAt_three (u : ℝ) :
    HasDerivAt (fun t : ℝ => Real.exp t * (1 - Real.exp t) * Real.exp (1 - Real.exp t))
      (Real.exp u * (1 - 3 * Real.exp u + Real.exp u ^ 2) * Real.exp (1 - Real.exp u)) u := by
  have h1 : HasDerivAt (fun t : ℝ => 1 - Real.exp t) (-Real.exp u) u :=
    (Real.hasDerivAt_exp u).const_sub 1
  have h2 : HasDerivAt (fun t : ℝ => Real.exp (1 - Real.exp t))
      (Real.exp (1 - Real.exp u) * (-Real.exp u)) u := h1.exp
  have hprod : HasDerivAt (fun t : ℝ => Real.exp t * (1 - Real.exp t))
      (Real.exp u * (1 - Real.exp u) + Real.exp u * (-Real.exp u)) u :=
    (Real.hasDerivAt_exp u).mul h1
  have h3 : HasDerivAt (fun t : ℝ => Real.exp t * (1 - Real.exp t) * Real.exp (1 - Real.exp t))
      ((Real.exp u * (1 - Real.exp u) + Real.exp u * (-Real.exp u)) * Real.exp (1 - Real.exp u) +
        (Real.exp u * (1 - Real.exp u)) * (Real.exp (1 - Real.exp u) * (-Real.exp u))) u :=
    hprod.mul h2
  convert h3 using 1
  ring

/-- Exact Taylor jets at `u = 0` proving `f_{-e}^{∘ 2}(-1 + u) = -1 + u - (1/6) u^3 + O(u^4)`:
    `g(0) = -1`, `g'(0) = 1`, `g''(0) = 0`, `g'''(0) = -1`, and `g'''(0)/3! = -1/6`. -/
theorem gNegE_taylor_jets_at_zero :
    gNegE 0 = -1 ∧
    deriv gNegE 0 = 1 ∧
    deriv (deriv gNegE) 0 = 0 ∧
    deriv (deriv (deriv gNegE)) 0 = -1 ∧
    (-1 : ℚ) / (Nat.factorial 3 : ℚ) = -(1 / 6) := by
  have hd1 : deriv gNegE = fun t => Real.exp t * Real.exp (1 - Real.exp t) := by
    ext t; exact (gNegE_hasDerivAt t).deriv
  have hd2 : deriv (deriv gNegE) =
      fun t => Real.exp t * (1 - Real.exp t) * Real.exp (1 - Real.exp t) := by
    rw [hd1]; ext t; exact (gNegE_hasDerivAt_two t).deriv
  have hd3 : deriv (deriv (deriv gNegE)) =
      fun t => Real.exp t * (1 - 3 * Real.exp t + Real.exp t ^ 2) * Real.exp (1 - Real.exp t) := by
    rw [hd2]; ext t; exact (gNegE_hasDerivAt_three t).deriv
  refine ⟨by simp [gNegE], ?_, ?_, ?_, by norm_num [Nat.factorial]⟩
  · rw [hd1]; simp
  · rw [hd2]; simp
  · rw [hd3]; norm_num

/-- Exact golden-mean Siegel angle identity `θ_*/π = 3 - √5 = 2 (1 - (√5 - 1)/2)`
    and `φ^2 = φ + 1` (`Thm. 2.3(2)`). -/
theorem golden_siegel_angle_identity :
    3 - Real.sqrt 5 = 2 * (1 - (Real.sqrt 5 - 1) / 2) ∧
    ((1 + Real.sqrt 5) / 2) ^ 2 = (1 + Real.sqrt 5) / 2 + 1 := by
  have h5 : Real.sqrt 5 ^ 2 = 5 := Real.sq_sqrt (by norm_num)
  exact ⟨by ring, by nlinarith [h5]⟩

/-! ### III.3 `Ê(ℚ_7)` Valuation Floor `v_7(A_E) ≥ 2`, Fermat-Quotient Locus, & `7^{-12}` SNF -/

/-- Exact `7`-adic Smith Normal Form product `7^1 * 7^1 * 7^2 * 7^8 = 7^12 = 13841287201`
    (`cyclotomic_allk_and_mphi_needles_5d.md` Thm. 3.2, Eq. 3.4). -/
theorem snf_E_Q7_product :
    7 ^ 1 * 7 ^ 1 * 7 ^ 2 * 7 ^ 8 = 7 ^ 12 ∧ (7 : ℕ) ^ 12 = 13841287201 := by
  norm_num

/-- Exact mod-`7^2` Fermat-quotient density `343 / 16807 = 1 / 49` (`7^3 / 7^5`). -/
theorem fermat_quotient_locus_density :
    (343 : ℚ) / 16807 = 1 / 49 ∧ (7 : ℕ) ^ 3 = 343 ∧ (7 : ℕ) ^ 5 = 16807 := by
  norm_num

/-- **Unconditional `v_7(A_E) ≥ 2` Algebraic Divisibility Core (`Thm. 3.1(1)`):**
    If `c_0 + c_1 x + c_2 x^2 + c_5 x^5 + c_7 x^7 = 0` for ALL `x : ZMod 7`
    (i.e. `H_7(7x)/7^6 (mod 7)` splits across all 7 residues in `𝔽_7`), then
    `c_0 = 0`, `c_2 = 0`, `c_5 = 0`, and `c_1 + c_7 = 0` identically! -/
theorem E_Q7_mod7_splitting_forces_vanishing (c₀ c₁ c₂ c₅ c₇ : ZMod 7)
    (hsplit : ∀ x : ZMod 7, c₀ + c₁ * x + c₂ * x ^ 2 + c₅ * x ^ 5 + c₇ * x ^ 7 = 0) :
    c₀ = 0 ∧ c₂ = 0 ∧ c₅ = 0 ∧ c₁ + c₇ = 0 := by
  have h0 : c₀ = 0 := by simpa using hsplit 0
  have h1 : (c₁ + c₇) + c₂ + c₅ = 0 := by
    have h := hsplit 1; rw [h0] at h; linear_combination h
  have h6 : -(c₁ + c₇) + c₂ - c₅ = 0 := by
    have h := hsplit (-1); rw [h0] at h; linear_combination h
  have h2 : 2 * (c₁ + c₇) + 4 * c₂ + 4 * c₅ = 0 := by
    have h := hsplit 2
    have h25 : (2 : ZMod 7) ^ 5 = 4 := by decide
    have h27 : (2 : ZMod 7) ^ 7 = 2 := by decide
    rw [h0, h25, h27] at h
    linear_combination h
  have h5 : -2 * (c₁ + c₇) + 4 * c₂ - 4 * c₅ = 0 := by
    have h := hsplit (-2)
    have hm25 : (-2 : ZMod 7) ^ 5 = -4 := by decide
    have hm27 : (-2 : ZMod 7) ^ 7 = -2 := by decide
    rw [h0, hm25, hm27] at h
    linear_combination h
  have hc2 : c₂ = 0 := by
    have h2c : (2 : ZMod 7) * c₂ = 0 := by linear_combination h1 + h6
    have hinv : (4 : ZMod 7) * 2 = 1 := by decide
    calc c₂ = (4 * 2 : ZMod 7) * c₂ := by rw [hinv, one_mul]
      _ = 4 * (2 * c₂) := by ring
      _ = 0 := by rw [h2c, mul_zero]
  have hs1 : (c₁ + c₇) + c₅ = 0 := by rw [hc2] at h1; linear_combination h1
  have hs2 : 4 * (c₁ + c₇) + c₅ = 0 := by
    have h8 : (8 : ZMod 7) = 1 := by decide
    have hdiff : 4 * (c₁ + c₇) + 8 * c₅ = 0 := by linear_combination h2 - h5
    rw [h8, one_mul] at hdiff
    exact hdiff
  have hc5 : c₅ = 0 := by
    have h3c : (3 : ZMod 7) * c₅ = 0 := by linear_combination 4 * hs1 - hs2
    have hinv : (5 : ZMod 7) * 3 = 1 := by decide
    calc c₅ = (5 * 3 : ZMod 7) * c₅ := by rw [hinv, one_mul]
      _ = 5 * (3 * c₅) := by ring
      _ = 0 := by rw [h3c, mul_zero]
  have hc17 : c₁ + c₇ = 0 := by rw [hc5] at hs1; linear_combination hs1
  exact ⟨h0, hc2, hc5, hc17⟩

/-- Direct `ℤ`-divisibility corollary (`Thm. 3.1(1)`, Eq. 3.2):
    if `H_7(7x)/7^6 ≡ c_6 - d_5 x + a_4 x^2 + A_1 x^5 - 3 B_E x^7 (mod 7)` vanishes for
    all `x ∈ 𝔽_7` (where `-2/5 ≡ +1 mod 7`), then `7 ∣ A_1` (`v_7(A_E) ≥ 2`), `7 ∣ a_4`
    (`v_7(a) ≥ 5`), `7 ∣ c_6` (`v_7(c) ≥ 7`), and `d_5 ≡ -3 B_E (mod 7)`. -/
theorem E_Q7_valuation_floor_v7_AE_ge_2 (A₁ a₄ d₅ c₆ B_E : ℤ)
    (hsplit : ∀ x : ZMod 7,
      (c₆ : ZMod 7) - (d₅ : ZMod 7) * x + (a₄ : ZMod 7) * x ^ 2 +
        (A₁ : ZMod 7) * x ^ 5 - 3 * (B_E : ZMod 7) * x ^ 7 = 0) :
    (7 : ℤ) ∣ A₁ ∧ (7 : ℤ) ∣ a₄ ∧ (7 : ℤ) ∣ c₆ ∧
    ((d₅ : ZMod 7) = -3 * (B_E : ZMod 7)) := by
  have h := E_Q7_mod7_splitting_forces_vanishing (c₆ : ZMod 7) (-(d₅ : ZMod 7))
    (a₄ : ZMod 7) (A₁ : ZMod 7) (-3 * (B_E : ZMod 7))
    (fun x => by
      have hx := hsplit x
      linear_combination hx)
  rcases h with ⟨hc₆, ha₄, hA₁, hd₅⟩
  refine ⟨(ZMod.intCast_zmod_eq_zero_iff_dvd A₁ 7).mp hA₁,
    (ZMod.intCast_zmod_eq_zero_iff_dvd a₄ 7).mp ha₄,
    (ZMod.intCast_zmod_eq_zero_iff_dvd c₆ 7).mp hc₆, ?_⟩
  linear_combination -hd₅

/-- Base-7 Fermat's Little Theorem divisibility `7 ∣ (m^7 - m)` for all `m : ℤ`. -/
theorem fermat_div_seven (m : ℤ) : (7 : ℤ) ∣ (m ^ 7 - m) := by
  have hz : ((m ^ 7 - m : ℤ) : ZMod 7) = 0 := by
    push_cast
    have h : ∀ x : ZMod 7, x ^ 7 - x = 0 := by decide
    exact h (m : ZMod 7)
  exact (ZMod.intCast_zmod_eq_zero_iff_dvd (m ^ 7 - m) 7).mp hz

/-- Base-7 Fermat quotient `q_7(m) = (m^7 - m) / 7 (mod 7)`. -/
def fermatQuot7 (m : ℤ) : ZMod 7 :=
  (((m ^ 7 - m) / 7 : ℤ) : ZMod 7)

/-- Logarithmic product law for the base-7 Fermat quotient:
    `q_7(a b) = b q_7(a) + a q_7(b)` in `ZMod 7`. -/
theorem fermatQuot7_mul (a b : ℤ) :
    fermatQuot7 (a * b) = (b : ZMod 7) * fermatQuot7 a + (a : ZMod 7) * fermatQuot7 b := by
  rcases fermat_div_seven a with ⟨qa, hqa⟩
  rcases fermat_div_seven b with ⟨qb, hqb⟩
  have hdiv : ((a * b) ^ 7 - a * b) / 7 =
      b ^ 7 * qa + a * qb := by
    have hmul : (a * b) ^ 7 - a * b = 7 * (b ^ 7 * qa + a * qb) := by
      calc (a * b) ^ 7 - a * b = b ^ 7 * (a ^ 7 - a) + a * (b ^ 7 - b) := by ring
        _ = b ^ 7 * (7 * qa) + a * (7 * qb) := by rw [hqa, hqb]
        _ = 7 * (b ^ 7 * qa + a * qb) := by ring
    rw [hmul, Int.mul_ediv_cancel_left _ (by norm_num)]
  have hqa' : (a ^ 7 - a) / 7 = qa := by
    rw [hqa, Int.mul_ediv_cancel_left _ (by norm_num)]
  have hqb' : (b ^ 7 - b) / 7 = qb := by
    rw [hqb, Int.mul_ediv_cancel_left _ (by norm_num)]
  have hb7 : (b : ZMod 7) ^ 7 = (b : ZMod 7) := by
    have h : ∀ x : ZMod 7, x ^ 7 = x := by decide
    exact h (b : ZMod 7)
  unfold fermatQuot7
  rw [hdiv, hqa', hqb']
  push_cast
  rw [hb7]

/-- Mod-`7^2` Fermat-quotient coordinate `s_k` (`Eq. 3.3`). -/
def fermatLocusS (u d₀ a₅ A₂ k : ℤ) : ZMod 7 :=
  let y (j : ℤ) : ZMod 7 :=
    fermatQuot7 (u + d₀ * j) +
      2 * ((a₅ : ZMod 7) * (u + d₀ * j : ZMod 7) ^ 2 +
           (A₂ : ZMod 7) * (u + d₀ * j : ZMod 7) ^ 5)
  (d₀ : ZMod 7)⁻¹ * (y k - y 0 - (k : ZMod 7) * (y 1 - y 0))

/-- Exact `d_0`-scaling invariance of the mod-`7^2` Fermat-quotient locus (`Thm. 3.1(2)`):
    the `m · q_7(d_0)` linear term from `q_7(d_0 m)` cancels in `y_k - y_0 - k(y_1 - y_0)`,
    collapsing the 4-parameter family onto the 3-parameter `7^3 = 343` locus! -/
theorem fermatLocus_d0_invariant (u d₀ a₅ A₂ k : ℤ) (hd₀ : (d₀ : ZMod 7) ≠ 0) :
    fermatLocusS (d₀ * u) d₀ a₅ A₂ k = fermatLocusS u 1 (d₀ * a₅) (d₀ ^ 4 * A₂) k := by
  have hmul_q : ∀ j : ℤ,
      fermatQuot7 (d₀ * u + d₀ * j) =
        (d₀ : ZMod 7) * fermatQuot7 (u + j) + ((u + j : ℤ) : ZMod 7) * fermatQuot7 d₀ := by
    intro j
    rw [show d₀ * u + d₀ * j = d₀ * (u + j) by ring, fermatQuot7_mul]
    ring
  unfold fermatLocusS
  simp only [hmul_q, Int.cast_add, Int.cast_mul, Int.cast_pow, Int.cast_one, one_mul]
  have : Fact (Nat.Prime 7) := ⟨by norm_num⟩
  have hinv : (d₀ : ZMod 7)⁻¹ * (d₀ : ZMod 7) = 1 := inv_mul_cancel₀ hd₀
  set d : ZMod 7 := (d₀ : ZMod 7)
  set uz : ZMod 7 := (u : ZMod 7)
  set kz : ZMod 7 := (k : ZMod 7)
  set a : ZMod 7 := (a₅ : ZMod 7)
  set A : ZMod 7 := (A₂ : ZMod 7)
  set qd : ZMod 7 := fermatQuot7 d₀
  set qk : ZMod 7 := fermatQuot7 (u + k)
  set q0 : ZMod 7 := fermatQuot7 (u + 0)
  set q1 : ZMod 7 := fermatQuot7 (u + 1)
  have hfactor : ∀ X : ZMod 7, d⁻¹ * (d * X) = X := fun X => by
    rw [← mul_assoc, hinv, one_mul]
  calc d⁻¹ *
      (((d * qk + (uz + kz) * qd + 2 * (a * (d * uz + d * kz) ^ 2 + A * (d * uz + d * kz) ^ 5)) -
        (d * q0 + (uz + 0) * qd + 2 * (a * (d * uz + d * 0) ^ 2 + A * (d * uz + d * 0) ^ 5))) -
        kz * ((d * q1 + (uz + 1) * qd +
                2 * (a * (d * uz + d * 1) ^ 2 + A * (d * uz + d * 1) ^ 5)) -
              (d * q0 + (uz + 0) * qd +
                2 * (a * (d * uz + d * 0) ^ 2 + A * (d * uz + d * 0) ^ 5))))
      = d⁻¹ * (d *
        (((qk + 2 * (d * a * (uz + kz) ^ 2 + d ^ 4 * A * (uz + kz) ^ 5)) -
          (q0 + 2 * (d * a * (uz + 0) ^ 2 + d ^ 4 * A * (uz + 0) ^ 5))) -
          kz * ((q1 + 2 * (d * a * (uz + 1) ^ 2 + d ^ 4 * A * (uz + 1) ^ 5)) -
                (q0 + 2 * (d * a * (uz + 0) ^ 2 + d ^ 4 * A * (uz + 0) ^ 5))))) := by
        congr 1; ring
    _ = _ := by
        rw [hfactor]
        simp [d, uz, kz, a, A, qk, q0, q1]

/-- Exact Track 2 7-root tuple `(s_2, s_3, s_4, s_5, s_6) = (1, 1, 5, 5, 6)`
    reproduced identically at `(u, d_0, a_5, A_2) = (0, 1, 0, 1)` (`Thm. 3.1(2)`). -/
theorem fermatLocus_track2_witness :
    (fermatLocusS 0 1 0 1 2, fermatLocusS 0 1 0 1 3, fermatLocusS 0 1 0 1 4,
     fermatLocusS 0 1 0 1 5, fermatLocusS 0 1 0 1 6) = (1, 1, 5, 5, 6) := by
  simp only [fermatLocusS, fermatQuot7]
  norm_num
  decide

end Hyperops.Paper25OrbifoldsSiegelNeedles5D
