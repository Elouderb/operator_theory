/-
# 5D Dimensional Collapse `(r, q) → r`, Multi-Rung Corners, Whitney Cusp Dichotomy, Smooth Clocks, and `s < 0` Stirling–Gamma Interior Ranks

Machine-checked formalization of the core theorems from:
- `theorems/rq_collapse_5d.md` (Parts I–III: Thms. I.1, II.2, II.3, III.1, III.3)
- `theorems/measured_growth_6d.md` (Part I: Thms. I.3, I.4)

Main formalized results (100% `sorry`-free, standard Mathlib axioms only):
1. **5D Collapsed Strip Coordinates & Fixed-Phase Embedding Lemma** (`rq_collapse_5d.md` Thm. I.1):
   - `stripCoord`, `stripRung`, `stripCoord_mem_Ico`, `stripRung_add_stripCoord`,
   - `fixedPhase_embedding`, `fixedPhase_embedding_injective`, `fixedPhase_cosets_disjoint`,
   - explicit bijection `collapseMap` / `uncollapseMap` between `ℤ × Ico 0 1` and `ℝ`.
2. **Exact `r = 1` and `r = 3` Corner Tangents & the `r = 3` Left-Identity Obstruction** (`rq_collapse_5d.md` Thms. II.2–II.3):
   - Exact `HasDerivAt` laws for the power-mean generator perturbations `vPerturb`, `uPerturb`,
   - Implicit differentiation lemmas for Strip 1 (`r = 1⁺`), Strip 2 (`r = 3⁻`), and Goodstein
     induction for Strip 3 (`r = 3⁺`),
   - Exact closed forms `L1`, `R1`, `R2`, `L3`, `R3` across all `s ∈ ℝ`,
   - Flagship **`r = 3` Left-Identity Obstruction**: `L3 s 1 b = -(b - 1)` and `R3 s 1 n = 0`,
     hence `L3 s 1 n ≠ R3 s 1 n` for all `s ∈ ℝ` and `n ≥ 2`, and `r3_no_regular_clock_C1`.
3. **Whitney Cusp Conservation Dichotomy** (`rq_collapse_5d.md` Thm. III.1):
   - Second-derivative chain rule `second_deriv_comp` and inflection specialization
     `second_deriv_comp_at_inflection`: `(g ∘ X)''(ω₁) = g''(X(ω₁)) * (X'(ω₁))²` when `X''(ω₁) = 0`,
   - `xi_glued_no_inflection_convex`, `xi_glued_no_inflection_concave`, `xi_glued_conjugacy`,
   - `native_elliptic_inflection`, `cuspCond`, `cuspCond_unique_root`, `cuspCondPower_pos`,
     `cuspGauge_pos`, and abstract fold-defect trichotomy `hasDerivAt_foldDefect`.
4. **Decoupled 6D vs. Collapsed 5D Separation Witness** (`rq_collapse_5d.md` Thm. I.1(3)):
   - Exact Construction A witness showing `H1_strip01 q 2 2 = 4 < H1_int0 q 2 2` for every
     `q ∈ (0, 1)`, hence `decoupled6D_ne_collapsed5D`.
5. **Smooth-Clock `C^{k-1}` Polynomial Transition** (`rq_collapse_5d.md` Thm. III.3):
   - Cubic Hermite smoothstep `clockCubic q = 3 q² - 2 q³` and quintic smoothstep
     `clockQuintic q = 10 q³ - 15 q⁴ + 6 q⁵`: endpoint values, vanishing derivatives,
     strict monotonicity on `[0, 1]`, `C¹` corner elimination (`hasDerivWithinAt_reparam_zero`),
     and the even-`k` second-derivative sign flip.
6. **Exact `s < 0` Stirling / `Γ` Interior Growth-Ruler Ranks** (`measured_growth_6d.md` Thms. I.3–I.4):
   - Exact FTC evaluations of `stirlingOffset (-1) q = log q`,
     `stirlingOffset (-2) q = log (2 √q / (1 + √q))`, and
     `stirlingOffset (-1/2) q = 2 log q - 2 (1 - q)`,
   - Unique interior solutions `qGamma_neg1 = exp (-1)`, `qGamma_neg2 = 1 / (2 e - 1)²`,
     and `qGamma_negHalf = lambertW (exp (1 / 2))`,
   - Exact `s = -1` Box–Cox generator & Strip-2 closed form (`Phi_neg1_BC`, `M_neg1_BC`),
   - Harmonic rank ladder `qGammaHarmonic k = exp (-harmonic k)` with strict antitonicity,
     bounds `0 < qGammaHarmonic (k + 1) < qGammaHarmonic k ≤ exp (-1)`, and Barnes `G` vs.
     hyperfactorial `H` separation.
-/
import Hyperops.ConstructionA
import Mathlib.MeasureTheory.Integral.IntervalIntegral.FundThmCalculus
import Mathlib.Analysis.SpecialFunctions.Pow.Deriv
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.Calculus.MeanValue

namespace Hyperops.Groups.Collapse5D

open Real Set MeasureTheory intervalIntegral Filter Topology

/-! ## Part 1: 5D Collapsed Strip Coordinates & Fixed-Phase Embedding Lemma -/

/-- Fractional strip coordinate `{r} := r - ⌊r⌋ ∈ [0, 1)`. -/
noncomputable def stripCoord (r : ℝ) : ℝ :=
  r - (Int.floor r : ℝ)

/-- Integer operational rung `⌊r⌋ ∈ ℤ`. -/
noncomputable def stripRung (r : ℝ) : ℤ :=
  Int.floor r

/-- The strip coordinate `{r}` lies in `[0, 1)`. -/
theorem stripCoord_mem_Ico (r : ℝ) : 0 ≤ stripCoord r ∧ stripCoord r < 1 := by
  unfold stripCoord
  constructor
  · linarith [Int.floor_le r]
  · linarith [Int.lt_floor_add_one r]

/-- Fundamental Euclidean decomposition `⌊r⌋ + {r} = r`. -/
theorem stripRung_add_stripCoord (r : ℝ) : (stripRung r : ℝ) + stripCoord r = r := by
  unfold stripRung stripCoord
  ring

/-- **Fixed-Phase Embedding Lemma** (`rq_collapse_5d.md` Thm. I.1(2)):
for any discrete rung `n ∈ ℤ` and fixed phase `q₀ ∈ [0, 1)`, setting `r_n = n + q₀`
uniquely recovers both `stripRung r_n = n` and `stripCoord r_n = q₀`. -/
theorem fixedPhase_embedding {n : ℤ} {q₀ : ℝ} (hq0 : 0 ≤ q₀) (hq1 : q₀ < 1) :
    stripRung ((n : ℝ) + q₀) = n ∧ stripCoord ((n : ℝ) + q₀) = q₀ := by
  have hfloor : Int.floor ((n : ℝ) + q₀) = n := by
    rw [Int.floor_eq_iff]
    exact ⟨by linarith, by linarith⟩
  refine ⟨hfloor, ?_⟩
  unfold stripCoord
  rw [hfloor]
  ring

/-- The fixed-phase coset embedding `n ↦ n + q₀` is injective. -/
theorem fixedPhase_embedding_injective (q₀ : ℝ) :
    Function.Injective (fun n : ℤ => (n : ℝ) + q₀) := by
  intro n m h
  have hcast : (n : ℝ) = (m : ℝ) := by linarith
  exact Int.cast_injective hcast

/-- Distinct fixed phases `q₀ ≠ q₁` in `[0, 1)` have disjoint cosets `ℤ + q₀` and `ℤ + q₁`. -/
theorem fixedPhase_cosets_disjoint {q₀ q₁ : ℝ}
    (hq0 : 0 ≤ q₀) (hq0' : q₀ < 1) (hq1 : 0 ≤ q₁) (hq1' : q₁ < 1)
    (hne : q₀ ≠ q₁) (n m : ℤ) :
    (n : ℝ) + q₀ ≠ (m : ℝ) + q₁ := by
  intro heq
  have h0 := (fixedPhase_embedding (n := n) hq0 hq0').2
  have h1 := (fixedPhase_embedding (n := m) hq1 hq1').2
  rw [heq] at h0
  exact hne (h0.symm.trans h1)

/-- Collapse map `(n, q) ↦ n + q` from `ℤ × [0, 1)` to `ℝ`. -/
def collapseMap (p : ℤ × Set.Ico (0 : ℝ) 1) : ℝ :=
  (p.1 : ℝ) + p.2.1

/-- Uncollapse inverse `r ↦ (⌊r⌋, {r})` from `ℝ` to `ℤ × [0, 1)`. -/
noncomputable def uncollapseMap (r : ℝ) : ℤ × Set.Ico (0 : ℝ) 1 :=
  (stripRung r, ⟨stripCoord r, stripCoord_mem_Ico r⟩)

/-- Left inverse: `uncollapseMap (collapseMap (n, q)) = (n, q)`. -/
theorem uncollapse_collapse (p : ℤ × Set.Ico (0 : ℝ) 1) :
    uncollapseMap (collapseMap p) = p := by
  rcases p with ⟨n, ⟨q, hq0, hq1⟩⟩
  have h := fixedPhase_embedding (n := n) hq0 hq1
  apply Prod.ext
  · exact h.1
  · exact Subtype.ext h.2

/-- Right inverse: `collapseMap (uncollapseMap r) = r`. -/
theorem collapse_uncollapse (r : ℝ) : collapseMap (uncollapseMap r) = r :=
  stripRung_add_stripCoord r

/-- Exact strip bijection `ℤ × [0, 1) ≃ ℝ` (`rq_collapse_5d.md` Thm. I.1(1)). -/
theorem collapseMap_bijective : Function.Bijective collapseMap :=
  Function.bijective_iff_has_inverse.mpr ⟨uncollapseMap, uncollapse_collapse, collapse_uncollapse⟩


/-! ## Part 2: Exact `r = 1` and `r = 3` Corner Tangents & `r = 3` Left-Identity Obstruction -/

/-- Canonical Strip-0 base scale `h* = 2 / log 2` so that `exp (x / h*) = (√2)^x`
fixes `2` and `4`. -/
noncomputable def hStar : ℝ := 2 / Real.log 2

lemma hStar_pos : 0 < hStar :=
  div_pos (by norm_num) (Real.log_pos (by norm_num))

lemma hStar_mul_log_two : hStar * Real.log 2 = 2 := by
  unfold hStar
  have hlog : Real.log 2 ≠ 0 := ne_of_gt (Real.log_pos (by norm_num))
  field_simp [hlog]

/-- Exact `q = 0⁺` canonical generator derivative perturbation
`v_s(x) = ∂_q Φ_{s,q}^{can}(x)|_{q=0⁺}` (`rq_collapse_5d.md` §II.2). -/
noncomputable def vPerturb (s x : ℝ) : ℝ :=
  if s = 0 then x - x * Real.log x - 2
  else if s = 1 then Real.log x - x
  else -1 + (x ^ (1 - s) - 1) / (s * (1 - s)) - (x - 1) / s

/-- Exact `q = 1⁻` canonical generator derivative perturbation
`u_s(x) = ∂_q Φ_{s,q}^{can}(x)|_{q=1⁻}` (`rq_collapse_5d.md` §II.2). -/
noncomputable def uPerturb (s x : ℝ) : ℝ :=
  if s = 0 then -1 - (Real.log x) ^ 2 / 2
  else Real.log x / s - (x ^ s - 1) / s ^ 2 - 1

/-- Exact derivative of the `(s, q)` power-mean integrand `q ↦ ((1 - q) + q * t^(-s))^(1/s)`
at `q = 0`. -/
theorem hasDerivAt_powerMeanDeriv_q_zero {s t : ℝ} (hs : s ≠ 0) :
    HasDerivAt (fun q : ℝ => ((1 - q) + q * t ^ (-s)) ^ (1 / s))
      ((t ^ (-s) - 1) / s) 0 := by
  have hlin : HasDerivAt (fun q : ℝ => (1 - q) + q * t ^ (-s)) (t ^ (-s) - 1) 0 := by
    have h1 : HasDerivAt (fun q : ℝ => 1 - q) (-1) 0 :=
      ((hasDerivAt_id (0 : ℝ)).const_sub 1).congr_deriv (by ring)
    have h2 : HasDerivAt (fun q : ℝ => q * t ^ (-s)) (t ^ (-s)) 0 :=
      ((hasDerivAt_id (0 : ℝ)).mul_const (t ^ (-s))).congr_deriv (by ring)
    exact (h1.add h2).congr_deriv (by ring)
  have hval : (1 - (0 : ℝ)) + 0 * t ^ (-s) = 1 := by ring
  have hpow := hlin.rpow_const (p := 1 / s) (Or.inl (by rw [hval]; norm_num))
  refine hpow.congr_deriv ?_
  rw [hval, Real.one_rpow]
  field_simp [hs]

/-- Exact derivative of the `(s, q)` power-mean integrand `q ↦ ((1 - q) + q * t^(-s))^(1/s)`
at `q = 1`. -/
theorem hasDerivAt_powerMeanDeriv_q_one {s t : ℝ} (hs : s ≠ 0) (ht : 0 < t) :
    HasDerivAt (fun q : ℝ => ((1 - q) + q * t ^ (-s)) ^ (1 / s))
      ((t⁻¹ - t ^ (s - 1)) / s) 1 := by
  have hlin : HasDerivAt (fun q : ℝ => (1 - q) + q * t ^ (-s)) (t ^ (-s) - 1) 1 := by
    have h1 : HasDerivAt (fun q : ℝ => 1 - q) (-1) 1 :=
      ((hasDerivAt_id (1 : ℝ)).const_sub 1).congr_deriv (by ring)
    have h2 : HasDerivAt (fun q : ℝ => q * t ^ (-s)) (t ^ (-s)) 1 :=
      ((hasDerivAt_id (1 : ℝ)).mul_const (t ^ (-s))).congr_deriv (by ring)
    exact (h1.add h2).congr_deriv (by ring)
  have hval : (1 - (1 : ℝ)) + 1 * t ^ (-s) = t ^ (-s) := by ring
  have htpos : 0 < t ^ (-s) := Real.rpow_pos_of_pos ht (-s)
  have hpow := hlin.rpow_const (p := 1 / s) (Or.inl (by rw [hval]; exact ne_of_gt htpos))
  refine hpow.congr_deriv ?_
  rw [hval, ← Real.rpow_mul ht.le]
  have hexp : (-s) * (1 / s - 1) = s - 1 := by
    field_simp [hs]
    ring
  rw [hexp]
  have hmul : t ^ (s - 1) * t ^ (-s) = t⁻¹ := by
    rw [← Real.rpow_add ht, show s - 1 + -s = (-1 : ℝ) by ring, Real.rpow_neg_one]
  calc
    (t ^ (-s) - 1) * (1 / s) * t ^ (s - 1)
        = (t ^ (s - 1) * t ^ (-s) - t ^ (s - 1)) / s := by ring
    _ = (t⁻¹ - t ^ (s - 1)) / s := by rw [hmul]

/-- `vPerturb s` is normalized at `x = 1` with `vPerturb s 1 = -1`. -/
theorem vPerturb_one (s : ℝ) : vPerturb s 1 = -1 := by
  unfold vPerturb
  split_ifs
  · norm_num
  · norm_num
  · simp

/-- `uPerturb s` is normalized at `x = 1` with `uPerturb s 1 = -1`. -/
theorem uPerturb_one (s : ℝ) : uPerturb s 1 = -1 := by
  unfold uPerturb
  split_ifs <;> simp

/-- `vPerturb s` is the exact antiderivative of `∂_q Φ'_{s,q}(x)|_{q=0⁺}` for every `s ∈ ℝ`. -/
theorem hasDerivAt_vPerturb {s x : ℝ} (hx : 0 < x) :
    HasDerivAt (vPerturb s) (if s = 0 then -Real.log x else (x ^ (-s) - 1) / s) x := by
  unfold vPerturb
  by_cases hs0 : s = 0
  · subst hs0
    simp only [↓reduceIte]
    have hlog := Real.hasDerivAt_log (ne_of_gt hx)
    have hmul := (hasDerivAt_id' x).mul hlog
    have hsub := (hasDerivAt_id' x).sub hmul
    have hsub2 := hsub.sub_const (2 : ℝ)
    refine hsub2.congr_deriv ?_
    have hxne : x ≠ 0 := ne_of_gt hx
    field_simp [hxne]
    ring
  · simp only [hs0, ↓reduceIte]
    by_cases hs1 : s = 1
    · subst hs1
      simp only [↓reduceIte]
      have h := (Real.hasDerivAt_log (ne_of_gt hx)).sub (hasDerivAt_id' x)
      refine h.congr_deriv ?_
      rw [Real.rpow_neg_one]
      ring
    · simp only [hs1, ↓reduceIte]
      have h1s : 1 - s ≠ 0 := sub_ne_zero.mpr (Ne.symm hs1)
      have hrp : HasDerivAt (fun t : ℝ => t ^ (1 - s)) ((1 - s) * x ^ ((1 - s) - 1)) x :=
        ((hasDerivAt_id' x).rpow_const (p := 1 - s) (Or.inl (ne_of_gt hx))).congr_deriv (by ring)
      have hterm1 : HasDerivAt (fun t : ℝ => -1 + (t ^ (1 - s) - 1) / (s * (1 - s)))
          ((1 - s) * x ^ ((1 - s) - 1) / (s * (1 - s))) x := by
        have hsub := (hrp.sub_const 1).div_const (s * (1 - s))
        exact (hsub.const_add (-1)).congr_deriv (by ring)
      have hterm2 : HasDerivAt (fun t : ℝ => (t - 1) / s) (1 / s) x :=
        (((hasDerivAt_id' x).sub_const 1).div_const s).congr_deriv (by ring)
      refine (hterm1.sub hterm2).congr_deriv ?_
      rw [show (1 - s) - 1 = -s by ring]
      field_simp [hs0, h1s]

/-- `uPerturb s` is the exact antiderivative of `∂_q Φ'_{s,q}(x)|_{q=1⁻}` for every `s ∈ ℝ`. -/
theorem hasDerivAt_uPerturb {s x : ℝ} (hx : 0 < x) :
    HasDerivAt (uPerturb s) (if s = 0 then -Real.log x / x else (x⁻¹ - x ^ (s - 1)) / s) x := by
  unfold uPerturb
  by_cases hs0 : s = 0
  · subst hs0
    simp only [↓reduceIte]
    have hlog := Real.hasDerivAt_log (ne_of_gt hx)
    have hsq := (hlog.pow 2).div_const 2
    have h := hsq.const_sub (-1 : ℝ)
    refine h.congr_deriv ?_
    ring
  · simp only [hs0, ↓reduceIte]
    have h1 := (Real.hasDerivAt_log (ne_of_gt hx)).div_const s
    have h2 := (((hasDerivAt_id' x).rpow_const (p := s) (Or.inl (ne_of_gt hx))).sub_const 1).div_const (s ^ 2)
    have h := (h1.sub h2).sub_const 1
    refine h.congr_deriv ?_
    field_simp [hs0]

/-- Exact Strip-0/1 left tangent `L_s^{(1)}(a, b)` at `r = 1⁻` (`rq_collapse_5d.md` eq. II.5). -/
noncomputable def L1 (s a b : ℝ) : ℝ :=
  if s = 0 then hStar * (a * b / hStar ^ 2 - 1)
  else (hStar / s ^ 2) * (((Real.sqrt 2) ^ (s * a) - 1) * ((Real.sqrt 2) ^ (s * b) - 1) - s ^ 2)

/-- Exact Strip-1 right tangent `R_s^{(1)}(a, b)` at `r = 1⁺` (`rq_collapse_5d.md` eq. II.6). -/
noncomputable def R1 (s a b : ℝ) : ℝ :=
  if s = 0 then (a + b) * Real.log (a + b) - a * Real.log a - b * Real.log b - 2
  else if s = 1 then Real.log (a * b / (a + b))
  else (a ^ (1 - s) + b ^ (1 - s) - (a + b) ^ (1 - s) + s * (s - 2)) / (s * (1 - s))

/-- Exact Strip-2 right tangent `R_s^{(2)}(a, y)` at `r = 2⁺`. -/
noncomputable def R2 (s a y : ℝ) : ℝ :=
  if s = 0 then a * y * Real.log y - 2 * (y - 1)
  else if s = 1 then (y - 1) * Real.log a - Real.log y
  else (a ^ (1 - s) * (y - y ^ (1 - s)) + s * (s - 2) * (y - 1)) / (s * (1 - s))

/-- Exact Strip-2/3 left tangent `L_s^{(3)}(a, b)` at `r = 3⁻` (`rq_collapse_5d.md` eq. II.7). -/
noncomputable def L3 (s a b : ℝ) : ℝ :=
  if s = 0 then a ^ b * (b - 1) * (b * (Real.log a) ^ 2 / 2 - 1)
  else (a ^ b / s ^ 2) * (a ^ (b * s) - b * a ^ s + (b - 1) * (1 - s ^ 2))

/-- Exact Strip-3 right tangent `R_s^{(3)}(a, n)` at `r = 3⁺` (`rq_collapse_5d.md` eq. II.8). -/
noncomputable def R3 (s a : ℝ) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.range n, a ^ (n - 1 - k) * R2 s a (a ^ k)

/-- Exact algebraic reduction `R_s^{(1)}(a, b) = v_s(a) + v_s(b) - v_s(a + b)`. -/
theorem R1_eq_vPerturb {s a b : ℝ} (ha : 0 < a) (hb : 0 < b) :
    R1 s a b = vPerturb s a + vPerturb s b - vPerturb s (a + b) := by
  unfold R1 vPerturb
  by_cases hs0 : s = 0
  · subst hs0
    simp only [↓reduceIte]
    ring
  · simp only [hs0, ↓reduceIte]
    by_cases hs1 : s = 1
    · subst hs1
      simp only [↓reduceIte]
      have hab : 0 < a + b := add_pos ha hb
      rw [Real.log_div (ne_of_gt (mul_pos ha hb)) (ne_of_gt hab),
        Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
      ring
    · simp only [hs1, ↓reduceIte]
      have h1s : 1 - s ≠ 0 := sub_ne_zero.mpr (Ne.symm hs1)
      field_simp [hs0, h1s]
      ring

/-- Exact algebraic reduction `R_s^{(2)}(a, y) = y * v_s(a) - v_s(a * y)`. -/
theorem R2_eq_vPerturb {s a y : ℝ} (ha : 0 < a) (hy : 0 < y) :
    R2 s a y = y * vPerturb s a - vPerturb s (a * y) := by
  unfold R2 vPerturb
  by_cases hs0 : s = 0
  · subst hs0
    simp only [↓reduceIte]
    rw [Real.log_mul (ne_of_gt ha) (ne_of_gt hy)]
    ring
  · simp only [hs0, ↓reduceIte]
    by_cases hs1 : s = 1
    · subst hs1
      simp only [↓reduceIte]
      rw [Real.log_mul (ne_of_gt ha) (ne_of_gt hy)]
      ring
    · simp only [hs1, ↓reduceIte]
      have h1s : 1 - s ≠ 0 := sub_ne_zero.mpr (Ne.symm hs1)
      rw [Real.mul_rpow ha.le hy.le]
      field_simp [hs0, h1s]
      ring

/-- Exact algebraic reduction `L_s^{(3)}(a, b) = a^b * (b * u_s(a) - u_s(a^b))`. -/
theorem L3_eq_uPerturb {s a b : ℝ} (ha : 0 < a) :
    L3 s a b = a ^ b * (b * uPerturb s a - uPerturb s (a ^ b)) := by
  unfold L3 uPerturb
  by_cases hs0 : s = 0
  · subst hs0
    simp only [↓reduceIte]
    rw [Real.log_rpow ha]
    ring
  · simp only [hs0, ↓reduceIte]
    rw [Real.log_rpow ha, ← Real.rpow_mul ha.le]
    field_simp [hs0]
    ring

/-- **Abstract Strip-1 Right Tangent Differentiation Law:**
if `q ↦ y q` satisfies `Φ q (y q) = Φ q a + Φ q b` near `q = 0` with `y 0 = a + b`,
`∂_x Φ(0, a + b) = 1`, and `∂_q Φ(0, x) = v x`, then `y'(0) = v a + v b - v (a + b)`. -/
theorem hasDerivAt_strip1_right_implicit
    {Φ : ℝ → ℝ → ℝ} {y v : ℝ → ℝ} {a b y' : ℝ}
    (heq : ∀ q, Φ q (y q) = Φ q a + Φ q b)
    (hΦa : HasDerivAt (fun q => Φ q a) (v a) 0)
    (hΦb : HasDerivAt (fun q => Φ q b) (v b) 0)
    (hΦy : HasDerivAt (fun q => Φ q (y q)) (v (a + b) + 1 * y') 0) :
    y' = v a + v b - v (a + b) := by
  have hrhs : HasDerivAt (fun q => Φ q a + Φ q b) (v a + v b) 0 := hΦa.add hΦb
  have hlhs : HasDerivAt (fun q => Φ q a + Φ q b) (v (a + b) + 1 * y') 0 := by
    simpa only [heq] using hΦy
  have h := hlhs.unique hrhs
  linarith

/-- **Abstract Strip-2 Left Tangent Differentiation Law (`r = 3⁻`):**
if `q ↦ y q` satisfies `Φ q (y q) = b * Φ q a` with `y 1 = a^b`,
`∂_x Φ(1, a^b) = (a^b)⁻¹`, and `∂_q Φ(1, x) = u x`, then `y'(1) = a^b * (b * u a - u (a^b))`. -/
theorem hasDerivAt_strip2_left_implicit
    {Φ : ℝ → ℝ → ℝ} {y u : ℝ → ℝ} {a b y' : ℝ}
    (ha : 0 < a)
    (heq : ∀ q, Φ q (y q) = b * Φ q a)
    (hΦa : HasDerivAt (fun q => Φ q a) (u a) 1)
    (hΦy : HasDerivAt (fun q => Φ q (y q)) (u (a ^ b) + (a ^ b)⁻¹ * y') 1) :
    y' = a ^ b * (b * u a - u (a ^ b)) := by
  have hrhs : HasDerivAt (fun q => b * Φ q a) (b * u a) 1 := hΦa.const_mul b
  have hlhs : HasDerivAt (fun q => b * Φ q a) (u (a ^ b) + (a ^ b)⁻¹ * y') 1 := by
    simpa only [heq] using hΦy
  have h := hlhs.unique hrhs
  have hab_ne : a ^ b ≠ 0 := ne_of_gt (Real.rpow_pos_of_pos ha b)
  calc
    y' = a ^ b * ((a ^ b)⁻¹ * y') := by field_simp [hab_ne]
    _ = a ^ b * (b * u a - u (a ^ b)) := by congr 1; linarith

/-- **Abstract Strip-3 Goodstein Tangent Induction (`r = 3⁺`):**
differentiating the Goodstein iterate `T (n + 1) q = M q (T n q)` at `q = 0` yields the exact
weighted geometric sum `R3_sum = ∑ k ∈ range n, a^(n - 1 - k) * R2_fn (a^k)`. -/
theorem hasDerivAt_strip3_right_goodstein
    {M : ℝ → ℝ → ℝ} {T : ℕ → ℝ → ℝ} {R2_fn : ℝ → ℝ} {a : ℝ}
    (hT0 : ∀ q, T 0 q = 1)
    (hTsucc : ∀ n q, T (n + 1) q = M q (T n q))
    (hM0 : ∀ y, M 0 y = a * y)
    (hMchain : ∀ (y : ℝ → ℝ) (y' : ℝ),
      HasDerivAt y y' 0 →
      HasDerivAt (fun q => M q (y q)) (R2_fn (y 0) + a * y') 0) :
    ∀ n : ℕ, T n 0 = a ^ n ∧
      HasDerivAt (T n) (∑ k ∈ Finset.range n, a ^ (n - 1 - k) * R2_fn (a ^ k)) 0 := by
  intro n
  induction n with
  | zero =>
    refine ⟨by simp [hT0], ?_⟩
    have hfun0 : T 0 = fun _ => (1 : ℝ) := funext hT0
    rw [hfun0]
    simpa using hasDerivAt_const (0 : ℝ) (1 : ℝ)
  | succ n ih =>
    rcases ih with ⟨hval, hderiv⟩
    have hval' : T (n + 1) 0 = a ^ (n + 1) := by
      rw [hTsucc, hM0, hval, pow_succ']
    refine ⟨hval', ?_⟩
    have hcomp := hMchain (T n) _ hderiv
    rw [hval] at hcomp
    have hfun : T (n + 1) = fun q => M q (T n q) := funext (hTsucc n)
    rw [hfun]
    refine hcomp.congr_deriv ?_
    rw [Finset.sum_range_succ, Finset.mul_sum]
    have hsum : ∑ k ∈ Finset.range n, a * (a ^ (n - 1 - k) * R2_fn (a ^ k)) =
        ∑ k ∈ Finset.range n, a ^ (n - k) * R2_fn (a ^ k) := by
      refine Finset.sum_congr rfl ?_
      intro k hk
      have hkn : k < n := Finset.mem_range.mp hk
      have hexp : n - k = (n - 1 - k) + 1 := by omega
      rw [hexp, pow_succ']
      ring
    simp only [Nat.add_sub_cancel]
    rw [hsum, Nat.sub_self, pow_zero, one_mul, add_comm]

/-- Explicit `HasDerivAt` for Construction A's Strip-1 generator `q ↦ Φ q (y q)` at `q = 0`. -/
theorem hasDerivAt_Phi_comp_zero {y : ℝ → ℝ} {y' : ℝ}
    (hy0 : 0 < y 0) (hy : HasDerivAt y y' 0) :
    HasDerivAt (fun q => Hyperops.Φ q (y q)) (vPerturb 1 (y 0) + 1 * y') 0 := by
  have h1 : HasDerivAt (fun q : ℝ => (1 - q) * y q) ((-1) * y 0 + (1 - 0) * y') 0 :=
    (((hasDerivAt_id (0 : ℝ)).const_sub 1).congr_deriv (by ring)).mul hy
  have hlog : HasDerivAt (fun q : ℝ => Real.log (y q)) ((y 0)⁻¹ * y') 0 :=
    (hy.log (ne_of_gt hy0)).congr_deriv (by ring)
  have h2 : HasDerivAt (fun q : ℝ => q * Real.log (y q)) (1 * Real.log (y 0) + 0 * ((y 0)⁻¹ * y')) 0 :=
    (hasDerivAt_id (0 : ℝ)).mul hlog
  refine (h1.add h2).congr_deriv ?_
  unfold vPerturb
  norm_num
  ring

/-- Explicit `HasDerivAt` for Construction A's Strip-2 generator `q ↦ Φ q (y q)` at `q = 1`. -/
theorem hasDerivAt_Phi_comp_one {y : ℝ → ℝ} {y' : ℝ}
    (hy1 : 0 < y 1) (hy : HasDerivAt y y' 1) :
    HasDerivAt (fun q => Hyperops.Φ q (y q)) (uPerturb 1 (y 1) + (y 1)⁻¹ * y') 1 := by
  have h1 : HasDerivAt (fun q : ℝ => (1 - q) * y q) ((-1) * y 1 + (1 - 1) * y') 1 :=
    (((hasDerivAt_id (1 : ℝ)).const_sub 1).congr_deriv (by ring)).mul hy
  have hlog : HasDerivAt (fun q : ℝ => Real.log (y q)) ((y 1)⁻¹ * y') 1 :=
    (hy.log (ne_of_gt hy1)).congr_deriv (by ring)
  have h2 : HasDerivAt (fun q : ℝ => q * Real.log (y q)) (1 * Real.log (y 1) + 1 * ((y 1)⁻¹ * y')) 1 :=
    (hasDerivAt_id (1 : ℝ)).mul hlog
  refine (h1.add h2).congr_deriv ?_
  unfold uPerturb
  norm_num
  ring

/-- **Exact closed-form `R_s^{(3)}(a, n)` for `s ≠ 0, 1` (`rq_collapse_5d.md` eq. II.8).** -/
theorem R3_closed_general {s a : ℝ} {n : ℕ}
    (hs0 : s ≠ 0) (hs1 : s ≠ 1) (ha : 0 < a) (ha1 : a ≠ 1) :
    R3 s a n =
      (a ^ ((n : ℝ) - s) * ((n : ℝ) - (1 - a ^ (-(n : ℝ) * s)) / (1 - a ^ (-s))) +
        s * (s - 2) * ((n : ℝ) * a ^ (n - 1) - (a ^ n - 1) / (a - 1))) / (s * (1 - s)) := by
  have h1s : 1 - s ≠ 0 := sub_ne_zero.mpr (Ne.symm hs1)
  have ha1_ne : a - 1 ≠ 0 := sub_ne_zero.mpr ha1
  have hane : a ≠ 0 := ne_of_gt ha
  have has_ne : 1 - a ^ (-s) ≠ 0 := by
    intro h
    have heq : a ^ (-s) = 1 := by linarith
    have hlog : Real.log (a ^ (-s)) = 0 := by rw [heq, Real.log_one]
    rw [Real.log_rpow ha] at hlog
    rcases mul_eq_zero.mp hlog with h0 | h0
    · exact hs0 (by linarith)
    · exact ha1 ((Real.log_eq_zero.mp h0).resolve_left hane |>.resolve_right (by linarith))
  cases n with
  | zero =>
    simp [R3]
  | succ m =>
    unfold R3 R2
    simp only [hs0, hs1, ↓reduceIte]
    have hterm : ∀ k ∈ Finset.range (m + 1),
        a ^ (m + 1 - 1 - k) * (a ^ (1 - s) * (a ^ k - (a ^ k) ^ (1 - s)) +
          s * (s - 2) * (a ^ k - 1)) =
        a ^ (((m + 1 : ℕ) : ℝ) - s) * (1 - (a ^ (-s)) ^ k) +
          s * (s - 2) * (a ^ m - a ^ (m - k)) := by
      intro k hk
      have hkm : k ≤ m := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
      have hsub : m + 1 - 1 - k = m - k := by omega
      rw [hsub]
      have hp1 : a ^ (m - k) * a ^ k = a ^ m := by
        rw [← pow_add, Nat.sub_add_cancel hkm]
      have hp2 : a ^ (m - k) * a ^ (1 - s) * a ^ k = a ^ (((m + 1 : ℕ) : ℝ) - s) := by
        calc
          a ^ (m - k) * a ^ (1 - s) * a ^ k = (a ^ (m - k) * a ^ k) * a ^ (1 - s) := by ring
          _ = a ^ m * a ^ (1 - s) := by rw [hp1]
          _ = a ^ (m : ℝ) * a ^ (1 - s) := by rw [Real.rpow_natCast]
          _ = a ^ ((m : ℝ) + (1 - s)) := by rw [← Real.rpow_add ha]
          _ = a ^ (((m + 1 : ℕ) : ℝ) - s) := by push_cast; ring_nf
      have hp3 : a ^ (m - k) * a ^ (1 - s) * (a ^ k) ^ (1 - s) =
          a ^ (((m + 1 : ℕ) : ℝ) - s) * (a ^ (-s)) ^ k := by
        rw [← Real.rpow_natCast a k, ← Real.rpow_mul ha.le, ← Real.rpow_natCast a (m - k),
          ← Real.rpow_add ha, ← Real.rpow_add ha, ← Real.rpow_natCast (a ^ (-s)) k,
          ← Real.rpow_mul ha.le, ← Real.rpow_add ha]
        congr 1
        have hcast : ((m - k : ℕ) : ℝ) = (m : ℝ) - (k : ℝ) := Nat.cast_sub hkm
        rw [hcast]
        push_cast
        ring
      calc
        a ^ (m - k) * (a ^ (1 - s) * (a ^ k - (a ^ k) ^ (1 - s)) + s * (s - 2) * (a ^ k - 1))
            = (a ^ (m - k) * a ^ (1 - s) * a ^ k - a ^ (m - k) * a ^ (1 - s) * (a ^ k) ^ (1 - s)) +
              s * (s - 2) * (a ^ (m - k) * a ^ k - a ^ (m - k)) := by ring
        _ = a ^ (((m + 1 : ℕ) : ℝ) - s) * (1 - (a ^ (-s)) ^ k) +
              s * (s - 2) * (a ^ m - a ^ (m - k)) := by rw [hp1, hp2, hp3]; ring
    rw [Finset.sum_congr rfl (fun k hk => by
      have hmul : a ^ (m + 1 - 1 - k) * ((a ^ (1 - s) * (a ^ k - (a ^ k) ^ (1 - s)) +
          s * (s - 2) * (a ^ k - 1)) / (s * (1 - s))) =
          (a ^ (m + 1 - 1 - k) * (a ^ (1 - s) * (a ^ k - (a ^ k) ^ (1 - s)) +
          s * (s - 2) * (a ^ k - 1))) / (s * (1 - s)) := by ring
      rw [hmul, hterm k hk])]
    rw [← Finset.sum_div]
    congr 1
    rw [Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum]
    have hgeom1 : ∑ k ∈ Finset.range (m + 1), (1 - (a ^ (-s)) ^ k) =
        ((m + 1 : ℕ) : ℝ) - (1 - a ^ (-((m + 1 : ℕ) : ℝ) * s)) / (1 - a ^ (-s)) := by
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul, mul_one]
      congr 1
      have hgs := geom_sum_eq (x := a ^ (-s)) (by intro h; exact has_ne (by linarith)) (m + 1)
      have has_ne' : a ^ (-s) - 1 ≠ 0 := by intro h; exact has_ne (by linarith)
      rw [hgs, ← Real.rpow_natCast (a ^ (-s)) (m + 1), ← Real.rpow_mul ha.le]
      have hexp : (-s) * ((m + 1 : ℕ) : ℝ) = -((m + 1 : ℕ) : ℝ) * s := by ring
      rw [hexp]
      field_simp [has_ne, has_ne']
      ring
    have hgeom2 : ∑ k ∈ Finset.range (m + 1), (a ^ m - a ^ (m - k)) =
        ((m + 1 : ℕ) : ℝ) * a ^ m - (a ^ (m + 1) - 1) / (a - 1) := by
      rw [Finset.sum_sub_distrib, Finset.sum_const, Finset.card_range, nsmul_eq_mul]
      congr 1
      simpa only [Nat.add_sub_cancel] using
        (Finset.sum_range_reflect (fun k => a ^ k) (m + 1)).trans (geom_sum_eq ha1 (m + 1))
    rw [hgeom1, hgeom2]
    simp

/-- **Exact closed-form `R_0^{(3)}(a, n)` at `s = 0` (`rq_collapse_5d.md` eq. II.8).** -/
theorem R3_closed_zero {a : ℝ} {n : ℕ} (ha1 : a ≠ 1) :
    R3 0 a n =
      ((n : ℝ) * ((n : ℝ) - 1) / 2) * a ^ n * Real.log a -
        2 * (n : ℝ) * a ^ (n - 1) + 2 * ((a ^ n - 1) / (a - 1)) := by
  cases n with
  | zero =>
    simp [R3]
  | succ m =>
    unfold R3 R2
    simp only [↓reduceIte]
    have hterm : ∀ k ∈ Finset.range (m + 1),
        a ^ (m + 1 - 1 - k) * (a * a ^ k * Real.log (a ^ k) - 2 * (a ^ k - 1)) =
        (k : ℝ) * (a ^ (m + 1) * Real.log a) - 2 * a ^ m + 2 * a ^ (m - k) := by
      intro k hk
      have hkm : k ≤ m := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
      have hsub : m + 1 - 1 - k = m - k := by omega
      rw [hsub, Real.log_pow]
      have hp1 : a ^ (m - k) * a ^ k = a ^ m := by
        rw [← pow_add, Nat.sub_add_cancel hkm]
      have hp2 : a ^ (m - k) * (a * a ^ k) = a ^ (m + 1) := by
        calc
          a ^ (m - k) * (a * a ^ k) = a * (a ^ (m - k) * a ^ k) := by ring
          _ = a * a ^ m := by rw [hp1]
          _ = a ^ (m + 1) := by rw [pow_succ']
      calc
        a ^ (m - k) * (a * a ^ k * ((k : ℝ) * Real.log a) - 2 * (a ^ k - 1))
            = (k : ℝ) * ((a ^ (m - k) * (a * a ^ k)) * Real.log a) -
                2 * (a ^ (m - k) * a ^ k) + 2 * a ^ (m - k) := by ring
        _ = (k : ℝ) * (a ^ (m + 1) * Real.log a) - 2 * a ^ m + 2 * a ^ (m - k) := by
            rw [hp1, hp2]
    rw [Finset.sum_congr rfl hterm, Finset.sum_add_distrib, Finset.sum_sub_distrib,
      ← Finset.sum_mul, Finset.sum_const, Finset.card_range, nsmul_eq_mul, ← Finset.mul_sum]
    have hsumk : (∑ k ∈ Finset.range (m + 1), (k : ℝ)) =
        ((m + 1 : ℕ) : ℝ) * (((m + 1 : ℕ) : ℝ) - 1) / 2 := by
      have hnat := Finset.sum_range_id (m + 1)
      have hcast : (∑ k ∈ Finset.range (m + 1), (k : ℝ)) =
          ((∑ k ∈ Finset.range (m + 1), k : ℕ) : ℝ) := by simp
      rw [hcast, hnat]
      have heven : 2 ∣ (m + 1) * m := by
        rcases Nat.even_or_odd m with ⟨r, rfl⟩ | ⟨r, rfl⟩
        · exact ⟨(r + r + 1) * r, by ring⟩
        · exact ⟨(r + 1) * (2 * r + 1), by ring⟩
      have hdiv : (((m + 1) * m / 2 : ℕ) : ℝ) = ((m + 1 : ℕ) : ℝ) * (m : ℝ) / 2 := by
        rw [Nat.cast_div heven (by norm_num)]
        push_cast
        ring
      simpa using hdiv
    have hgeom : ∑ k ∈ Finset.range (m + 1), a ^ (m - k) = (a ^ (m + 1) - 1) / (a - 1) := by
      simpa only [Nat.add_sub_cancel] using
        (Finset.sum_range_reflect (fun k => a ^ k) (m + 1)).trans (geom_sum_eq ha1 (m + 1))
    rw [hsumk, hgeom]
    simp
    ring

/-- **Exact `r = 3` Left-Identity Evaluation (`rq_collapse_5d.md` Thm. II.3(1)):**
at `a = 1`, `L_s^{(3)}(1, b) = -(b - 1)` identically for EVERY `s ∈ ℝ` and `b ∈ ℝ`! -/
theorem L3_one (s b : ℝ) : L3 s 1 b = -(b - 1) := by
  unfold L3
  by_cases hs0 : s = 0
  · subst hs0
    simp only [↓reduceIte, Real.one_rpow, Real.log_one]
    ring
  · simp only [hs0, ↓reduceIte, Real.one_rpow]
    field_simp [hs0]
    ring

/-- **Exact `r = 3` Right-Identity Evaluation:**
at `a = 1`, `R_s^{(3)}(1, n) = 0` identically for EVERY `s ∈ ℝ` and `n : ℕ`! -/
theorem R3_one (s : ℝ) (n : ℕ) : R3 s 1 n = 0 := by
  unfold R3 R2
  refine Finset.sum_eq_zero ?_
  intro k _
  rw [one_pow, one_mul]
  split_ifs <;> simp

/-- **FLAGSHIP — The `r = 3` Left-Identity Obstruction (`rq_collapse_5d.md` Thm. II.3(1)):**
at `a = 1`, for EVERY `s ∈ ℝ` and EVERY `n ≥ 2`, `L_s^{(3)}(1, n) = -(n - 1) ≠ 0 = R_s^{(3)}(1, n)`. -/
theorem r3_left_identity_obstruction {s : ℝ} {n : ℕ} (hn : 2 ≤ n) :
    L3 s 1 (n : ℝ) = -((n : ℝ) - 1) ∧ R3 s 1 n = 0 ∧ L3 s 1 (n : ℝ) ≠ R3 s 1 n := by
  have hL : L3 s 1 (n : ℝ) = -((n : ℝ) - 1) := L3_one s (n : ℝ)
  have hR : R3 s 1 n = 0 := R3_one s n
  have hn2 : (2 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
  refine ⟨hL, hR, ?_⟩
  rw [hL, hR]
  linarith

/-- Real-exponent version of the `r = 3` Left-Identity Obstruction for any `b > 1`. -/
theorem r3_left_identity_obstruction_real {s b : ℝ} (hb : 1 < b) :
    L3 s 1 b = -(b - 1) ∧ L3 s 1 b ≠ 0 :=
  ⟨L3_one s b, by rw [L3_one]; linarith⟩

/-- **No Regular-Clock `C¹` Gluing at `r = 3` (`rq_collapse_5d.md` Thm. II.3(1)):**
for every `s ∈ ℝ`, `n ≥ 2`, and `λ ≠ 0`, no clock ratio `(λ, μ)` can satisfy
`λ * L_s^{(3)}(a, n) = μ * R_s^{(3)}(a, n)` for all `a > 0`. -/
theorem r3_no_regular_clock_C1 {s : ℝ} {n : ℕ} (hn : 2 ≤ n) {lam mu : ℝ} (hlam : lam ≠ 0) :
    ¬ (∀ a : ℝ, 0 < a → lam * L3 s a (n : ℝ) = mu * R3 s a n) := by
  intro hall
  have h1 := hall 1 zero_lt_one
  rw [L3_one, R3_one, mul_zero] at h1
  have hn2 : (2 : ℝ) ≤ (n : ℝ) := by exact_mod_cast hn
  have hne : -((n : ℝ) - 1) ≠ 0 := by linarith
  exact hlam ((mul_eq_zero.mp h1).resolve_right hne)

/-- Construction A (`s = 1`) specialization: `L_1^{(3)}(a, b) = a^b (a^b - a b)`. -/
theorem L3_one_slice (a b : ℝ) : L3 1 a b = a ^ b * (a ^ b - a * b) := by
  unfold L3
  simp only [one_ne_zero, ↓reduceIte, mul_one, Real.rpow_one]
  ring

/-- Construction A (`s = 1`) specialization: `R_1^{(3)}(a, 2) = (a - 2) * log a`. -/
theorem R3_one_slice_two (a : ℝ) : R3 1 a 2 = (a - 2) * Real.log a := by
  unfold R3 R2
  simp [Finset.sum_range_succ]
  ring

/-- Construction A (`s = 1`) specialization: `R_1^{(3)}(a, 3) = (2a² - 2a - 3) * log a`. -/
theorem R3_one_slice_three (a : ℝ) : R3 1 a 3 = (2 * a ^ 2 - 2 * a - 3) * Real.log a := by
  unfold R3 R2
  simp [Finset.sum_range_succ, Real.log_pow]
  ring

/-- Exact Construction A values at `(2, 3)`, `(2, 4)`, and `(2, 2)`. -/
theorem corner_values_s1 :
    L3 1 2 3 = 16 ∧ R3 1 2 3 = Real.log 2 ∧ R3 1 2 4 = 6 * Real.log 2 ∧
    L3 1 2 2 = 0 ∧ R3 1 2 2 = 0 ∧ R1 1 2 2 = 0 ∧ L1 1 2 2 = 0 := by
  refine ⟨?_, ?_, ?_, ?_, ?_, ?_, ?_⟩
  · rw [L3_one_slice]; norm_num
  · rw [R3_one_slice_three]; norm_num
  · unfold R3 R2
    simp [Finset.sum_range_succ, Real.log_pow]
    ring
  · rw [L3_one_slice]; norm_num
  · rw [R3_one_slice_two]; norm_num
  · unfold R1; norm_num
  · unfold L1
    simp only [one_ne_zero, ↓reduceIte, one_mul]
    have hsq : (Real.sqrt 2) ^ (2 : ℝ) = 2 := by
      rw [show (2 : ℝ) = ((2 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
      exact Real.sq_sqrt (by norm_num)
    rw [hsq]
    ring

/-- Exact `s = -1` specializations from `rq_collapse_5d.md` §II.2. -/
theorem R1_at_neg1 (a b : ℝ) : R1 (-1) a b = a * b - 3 / 2 := by
  unfold R1
  norm_num
  ring

theorem L3_at_neg1 {a b : ℝ} (ha : 0 < a) : L3 (-1) a b = 1 - b * a ^ (b - 1) := by
  unfold L3
  have h1 : (-1 : ℝ) ≠ 0 := by norm_num
  simp only [h1, ↓reduceIte]
  have hmul1 : a ^ b * a ^ (b * -1) = 1 := by
    rw [← Real.rpow_add ha, show b + b * -1 = 0 by ring, Real.rpow_zero]
  have hmul2 : a ^ b * a ^ (-1 : ℝ) = a ^ (b - 1) := by
    rw [← Real.rpow_add ha]
    rfl
  calc
    a ^ b / (-1) ^ 2 * (a ^ (b * -1) - b * a ^ (-1 : ℝ) + (b - 1) * (1 - (-1) ^ 2))
        = a ^ b * a ^ (b * -1) - b * (a ^ b * a ^ (-1 : ℝ)) := by ring
    _ = 1 - b * a ^ (b - 1) := by rw [hmul1, hmul2]


/-! ## Part 3: Whitney Cusp Conservation Dichotomy (Abstract Calculus Core) -/

/-- **General Second-Derivative Chain Rule:**
for `g ∘ X` where `X` has first derivative `X₁` near `ω₁` with `X₁'(ω₁) = X''`,
and `g` has first derivative `g₁` near `X ω₁` with `g₁'(X ω₁) = g''`, we have
`(g ∘ X)''(ω₁) = g'' * (X')² + g' * X''`. -/
theorem hasDerivAt_comp_second
    {g₁ X X₁ : ℝ → ℝ} {ω₁ X' X'' g' g'' : ℝ}
    (hX : HasDerivAt X X' ω₁)
    (hX₁ : HasDerivAt X₁ X'' ω₁)
    (hg₁ : HasDerivAt g₁ g'' (X ω₁))
    (hX1val : X₁ ω₁ = X')
    (hg1val : g₁ (X ω₁) = g') :
    HasDerivAt (fun u => g₁ (X u) * X₁ u) (g'' * X' ^ 2 + g' * X'') ω₁ := by
  have hcomp : HasDerivAt (fun u => g₁ (X u)) (g'' * X') ω₁ := hg₁.comp ω₁ hX
  have hprod := hcomp.mul hX₁
  refine hprod.congr_deriv ?_
  rw [hX1val, hg1val]
  ring

/-- `deriv`-level Second-Derivative Chain Rule for `g ∘ X`. -/
theorem second_deriv_comp
    {g g₁ X X₁ : ℝ → ℝ} {ω₁ X' X'' g' g'' : ℝ}
    (hX_ev : ∀ᶠ u in 𝓝 ω₁, HasDerivAt X (X₁ u) u)
    (hg_ev : ∀ᶠ y in 𝓝 (X ω₁), HasDerivAt g (g₁ y) y)
    (hX : HasDerivAt X X' ω₁)
    (hX₁ : HasDerivAt X₁ X'' ω₁)
    (hg₁ : HasDerivAt g₁ g'' (X ω₁))
    (hX1val : X₁ ω₁ = X')
    (hg1val : g₁ (X ω₁) = g') :
    deriv (deriv (g ∘ X)) ω₁ = g'' * X' ^ 2 + g' * X'' := by
  have hfirst_ev : ∀ᶠ u in 𝓝 ω₁, deriv (g ∘ X) u = g₁ (X u) * X₁ u := by
    have hg_pull : ∀ᶠ u in 𝓝 ω₁, HasDerivAt g (g₁ (X u)) (X u) :=
      hX.continuousAt.eventually hg_ev
    filter_upwards [hX_ev, hg_pull] with u huX hug
    exact (hug.comp u huX).deriv
  have hsec := hasDerivAt_comp_second hX hX₁ hg₁ hX1val hg1val
  rw [Filter.EventuallyEq.deriv_eq hfirst_ev]
  exact hsec.deriv

/-- **Inflection-Point Second-Derivative Law:**
when `X''(ω₁) = 0`, `(g ∘ X)''(ω₁) = g''(X(ω₁)) * (X'(ω₁))²`. -/
theorem second_deriv_comp_at_inflection
    {g g₁ X X₁ : ℝ → ℝ} {ω₁ X' g' g'' : ℝ}
    (hX_ev : ∀ᶠ u in 𝓝 ω₁, HasDerivAt X (X₁ u) u)
    (hg_ev : ∀ᶠ y in 𝓝 (X ω₁), HasDerivAt g (g₁ y) y)
    (hX : HasDerivAt X X' ω₁)
    (hX₁ : HasDerivAt X₁ 0 ω₁)
    (hg₁ : HasDerivAt g₁ g'' (X ω₁))
    (hX1val : X₁ ω₁ = X')
    (hg1val : g₁ (X ω₁) = g') :
    deriv (deriv (g ∘ X)) ω₁ = g'' * X' ^ 2 := by
  rw [second_deriv_comp hX_ev hg_ev hX hX₁ hg₁ hX1val hg1val]
  ring

/-- **`Ξ`-Glued Cusp Annihilation Corollary (Strictly Convex Generator):**
whenever `g''(X(ω₁)) > 0`, `X'(ω₁) ≠ 0`, and `X''(ω₁) = 0`, we have `(g ∘ X)''(ω₁) > 0`,
so no inflection point or Whitney cusp can occur at `ω₁`. -/
theorem xi_glued_no_inflection_convex
    {g g₁ X X₁ : ℝ → ℝ} {ω₁ X' g' g'' : ℝ}
    (hX_ev : ∀ᶠ u in 𝓝 ω₁, HasDerivAt X (X₁ u) u)
    (hg_ev : ∀ᶠ y in 𝓝 (X ω₁), HasDerivAt g (g₁ y) y)
    (hX : HasDerivAt X X' ω₁)
    (hX₁ : HasDerivAt X₁ 0 ω₁)
    (hg₁ : HasDerivAt g₁ g'' (X ω₁))
    (hX1val : X₁ ω₁ = X')
    (hg1val : g₁ (X ω₁) = g')
    (hg_pos : 0 < g'') (hX_ne : X' ≠ 0) :
    0 < deriv (deriv (g ∘ X)) ω₁ := by
  rw [second_deriv_comp_at_inflection hX_ev hg_ev hX hX₁ hg₁ hX1val hg1val]
  exact mul_pos hg_pos (sq_pos_of_ne_zero hX_ne)

/-- **`Ξ`-Glued Cusp Annihilation Corollary (Strictly Concave Generator `Φ_{s,q}^{can}`):**
whenever `g''(X(ω₁)) < 0`, `X'(ω₁) ≠ 0`, and `X''(ω₁) = 0`, we have `(g ∘ X)''(ω₁) < 0`. -/
theorem xi_glued_no_inflection_concave
    {g g₁ X X₁ : ℝ → ℝ} {ω₁ X' g' g'' : ℝ}
    (hX_ev : ∀ᶠ u in 𝓝 ω₁, HasDerivAt X (X₁ u) u)
    (hg_ev : ∀ᶠ y in 𝓝 (X ω₁), HasDerivAt g (g₁ y) y)
    (hX : HasDerivAt X X' ω₁)
    (hX₁ : HasDerivAt X₁ 0 ω₁)
    (hg₁ : HasDerivAt g₁ g'' (X ω₁))
    (hX1val : X₁ ω₁ = X')
    (hg1val : g₁ (X ω₁) = g')
    (hg_neg : g'' < 0) (hX_ne : X' ≠ 0) :
    deriv (deriv (g ∘ X)) ω₁ < 0 := by
  rw [second_deriv_comp_at_inflection hX_ev hg_ev hX hX₁ hg₁ hX1val hg1val]
  exact mul_neg_of_neg_of_pos hg_neg (sq_pos_of_ne_zero hX_ne)

/-- **Exact `Ξ`-Glued Conjugacy (`rq_collapse_5d.md` eq. III.2):**
the `Ξ`-glued Strip-2 self-map `f_Ξ(x) = X⁻¹(Φ⁻¹(X(x) * Φ(X(a))))` is globally conjugate
via `X` to the rational Strip-2 self-map `f_rat(Y) = Φ⁻¹(Y * Φ(X(a)))`. -/
theorem xi_glued_conjugacy
    {Φ Φ_inv X X_inv : ℝ → ℝ} {a Y : ℝ}
    (hXXinv : ∀ y, X (X_inv y) = y) :
    X (X_inv (Φ_inv (X (X_inv Y) * Φ (X a)))) = Φ_inv (Y * Φ (X a)) := by
  rw [hXXinv, hXXinv]

/-- **Native Elliptic Inflection Survival:**
because `wp'(ω₁) = 0`, the native elliptic generator derivative `Φ'_{ell}(u) = F(wp(u))`
always satisfies `Φ''_{ell}(ω₁) = 0`. -/
theorem native_elliptic_inflection {F wp : ℝ → ℝ} {ω₁ F' : ℝ}
    (hwp : HasDerivAt wp 0 ω₁) (hF : HasDerivAt F F' (wp ω₁)) :
    HasDerivAt (F ∘ wp) 0 ω₁ := by
  simpa using hF.comp ω₁ hwp

/-- Native 5D affine criticality factor `cuspCond q c = (1 - q) + q * c`. -/
def cuspCond (q c : ℝ) : ℝ := (1 - q) + q * c

/-- Native 5D power-mean criticality factor `cuspCondPower s q e₁ = (1 - q) + q * e₁^s`. -/
noncomputable def cuspCondPower (s q e₁ : ℝ) : ℝ := (1 - q) + q * e₁ ^ s

/-- Native 5D collapsed Whitney cusp gauge hypersurface
`C_cusp(s, r; ω₁, e₁) = ω₁ * ((1 - (r - 3)) + (r - 3) * e₁^s)^(1/s)` (`rq_collapse_5d.md` eq. III.3). -/
noncomputable def cuspGauge (s r ω₁ e₁ : ℝ) : ℝ :=
  ω₁ * (cuspCondPower s (r - 3) e₁) ^ (1 / s)

/-- Critical weight `q_cusp(c) = 1 / (1 - c)` where `cuspCond q c = 0` for `c < 0`
(matching `q_max(τ) = 1 / (1 - e₁)` on the rhombic `e₁ < 0` chamber). -/
noncomputable def qCusp (c : ℝ) : ℝ := 1 / (1 - c)

/-- **Existence & Uniqueness of the Critical Weight (`c < 0`):**
when `c < 0`, `qCusp c = 1 / (1 - c)` is the unique real root of `cuspCond q c = 0`,
lies strictly inside `(0, 1)`, and `cuspCond q c > 0 ↔ q < qCusp c`. -/
theorem cuspCond_unique_root {c : ℝ} (hc : c < 0) :
    (0 < qCusp c ∧ qCusp c < 1) ∧
    (∀ q : ℝ, cuspCond q c = 0 ↔ q = qCusp c) ∧
    (∀ q : ℝ, 0 < cuspCond q c ↔ q < qCusp c) := by
  have h1c : 0 < 1 - c := by linarith
  have h1c_ne : 1 - c ≠ 0 := ne_of_gt h1c
  have hmem : 0 < qCusp c ∧ qCusp c < 1 := by
    unfold qCusp
    constructor
    · exact div_pos zero_lt_one h1c
    · rw [div_lt_one h1c]
      linarith
  refine ⟨hmem, ?_, ?_⟩
  · intro q
    unfold cuspCond qCusp
    constructor
    · intro h
      have hlin : q * (1 - c) = 1 := by linarith
      rw [eq_div_iff h1c_ne]
      exact hlin
    · intro h
      rw [h]
      field_simp [h1c_ne]
      ring
  · intro q
    unfold cuspCond qCusp
    rw [lt_div_iff₀ h1c]
    constructor <;> intro h <;> linarith

/-- **Positivity Chamber (`e₁ > 0`):**
for `e₁ > 0`, `cuspCondPower s q e₁ > 0` for all `q ∈ [0, 1]` and `s ∈ ℝ`,
so the collapsed 5D Whitney cusp hypersurface `C_cusp(s, r; ω₁, e₁) > 0` survives
globally across Strip `3 → 4` (`r ∈ [3, 4]`). -/
theorem cuspCondPower_pos {s q e₁ : ℝ} (he₁ : 0 < e₁) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    0 < cuspCondPower s q e₁ := by
  unfold cuspCondPower
  have hp : 0 < e₁ ^ s := Real.rpow_pos_of_pos he₁ s
  rcases eq_or_lt_of_le hq0 with rfl | hqpos
  · simp
  · nlinarith

theorem cuspGauge_pos {s r ω₁ e₁ : ℝ} (hω : 0 < ω₁) (he₁ : 0 < e₁)
    (hr3 : 3 ≤ r) (hr4 : r ≤ 4) :
    0 < cuspGauge s r ω₁ e₁ := by
  unfold cuspGauge
  exact mul_pos hω (Real.rpow_pos_of_pos (cuspCondPower_pos he₁ (by linarith) (by linarith)) (1 / s))

/-- **Abstract Fold-Defect Derivative & Critical Gauge Trichotomy (`suqrab_master_space.md` Thm. II.1):**
for `g_C(x) = Φ_C(x) - x * Φ'(x)`, `g_C'(x) = -x * Φ''(x)` and `g_C(ω₁) = C - ω₁ * Φ'(ω₁)`. -/
theorem hasDerivAt_foldDefect {Φ Φ' : ℝ → ℝ} {x Φ'' : ℝ}
    (hΦ : HasDerivAt Φ (Φ' x) x) (hΦ' : HasDerivAt Φ' Φ'' x) :
    HasDerivAt (fun t => Φ t - t * Φ' t) (-x * Φ'') x := by
  have hmul := (hasDerivAt_id' x).mul hΦ'
  exact (hΦ.sub hmul).congr_deriv (by ring)


/-! ## Part 4: Decoupled 6D vs. Collapsed 5D Separation Witness (`rq_collapse_5d.md` Thm. I.1(3)) -/

/-- Base-`√2` exponential `E(x) = exp (x / h*)`. -/
noncomputable def E_sqrt2 (x : ℝ) : ℝ :=
  Real.exp (x / hStar)

/-- Inverse base-`√2` logarithm `E⁻¹(y) = h* * log y`. -/
noncomputable def E_sqrt2_inv (y : ℝ) : ℝ :=
  hStar * Real.log y

/-- Log-sum-exp at temperature `h*`: `lse_{h*}(u, v) = E⁻¹(E(u) + E(v))`. -/
noncomputable def lse_hStar (u v : ℝ) : ℝ :=
  E_sqrt2_inv (E_sqrt2 u + E_sqrt2 v)

/-- Collapsed 5D Strip `0 → 1` Construction A operator `H_1(q; a, b) = E⁻¹(A_q(E(a), E(b)))`. -/
noncomputable def H1_strip01 (q a b : ℝ) : ℝ :=
  E_sqrt2_inv (Hyperops.A q (E_sqrt2 a) (E_sqrt2 b))

/-- Decoupled 6D transported Bennett operator at `ν = 0`:
`H_{1,q,0}^{int}(a, b) = Φ_q⁻¹(lse_{h*}(Φ_q(a), Φ_q(b)))`. -/
noncomputable def H1_int0 (q a b : ℝ) : ℝ :=
  Hyperops.lambertW (Hyperops.α q * Real.exp (lse_hStar (Hyperops.Φ q a) (Hyperops.Φ q b) / q)) /
    Hyperops.α q

lemma E_sqrt2_two : E_sqrt2 2 = 2 := by
  unfold E_sqrt2 hStar
  have hlog : Real.log 2 ≠ 0 := ne_of_gt (Real.log_pos (by norm_num))
  rw [show (2 : ℝ) / (2 / Real.log 2) = Real.log 2 by field_simp [hlog],
    Real.exp_log (by norm_num)]

lemma E_sqrt2_inv_four : E_sqrt2_inv 4 = 4 := by
  unfold E_sqrt2_inv hStar
  have hlog : Real.log 2 ≠ 0 := ne_of_gt (Real.log_pos (by norm_num))
  have hlog4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ (2 : ℕ) by norm_num, Real.log_pow]
    norm_num
  rw [hlog4]
  field_simp [hlog]
  ring

lemma lse_hStar_diag (u : ℝ) : lse_hStar u u = u + 2 := by
  unfold lse_hStar E_sqrt2_inv E_sqrt2
  have hpos : 0 < Real.exp (u / hStar) := Real.exp_pos _
  rw [show Real.exp (u / hStar) + Real.exp (u / hStar) = 2 * Real.exp (u / hStar) by ring,
    Real.log_mul (by norm_num) (ne_of_gt hpos), Real.log_exp, mul_add, hStar_mul_log_two]
  have hne : hStar ≠ 0 := ne_of_gt hStar_pos
  field_simp [hne]
  ring

/-- On collapsed 5D Strip `0 → 1`, `H_1(q; 2, 2) = 4` for every `q ∈ (0, 1)`. -/
theorem H1_strip01_two_two {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    H1_strip01 q 2 2 = 4 := by
  unfold H1_strip01
  rw [E_sqrt2_two, Hyperops.A_two_two hq hq1, E_sqrt2_inv_four]

/-- On decoupled 6D `(q, ν = 0)`, `H_{1,q,0}^{int}(2, 2) > 4` for EVERY `q ∈ (0, 1)`! -/
theorem H1_int0_two_two_gt_four {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    4 < H1_int0 q 2 2 := by
  have hpos : 0 < H1_int0 q 2 2 := Hyperops.Φ_inv_pos _ hq hq1
  have hΦint : Hyperops.Φ q (H1_int0 q 2 2) = Hyperops.Φ q 2 + 2 := by
    unfold H1_int0
    rw [Hyperops.Φ_inv _ hq hq1, lse_hStar_diag]
  have hlog2_lt : Real.log 2 < 2 := by
    have hle := Real.log_le_sub_one_of_pos (show (0 : ℝ) < 2 by norm_num)
    linarith
  have hlog4 : Real.log 4 = 2 * Real.log 2 := by
    rw [show (4 : ℝ) = 2 ^ (2 : ℕ) by norm_num, Real.log_pow]
    norm_num
  have hΦlt : Hyperops.Φ q 4 < Hyperops.Φ q (H1_int0 q 2 2) := by
    rw [hΦint]
    simp only [Hyperops.Φ, hlog4]
    nlinarith
  by_contra hle
  have hle' : H1_int0 q 2 2 ≤ 4 := not_lt.mp hle
  have hmono := (Hyperops.Φ_strictMonoOn q hq.le hq1.le).monotoneOn
    (Set.mem_Ioi.mpr hpos) (Set.mem_Ioi.mpr (by norm_num)) hle'
  linarith

/-- **Decoupled 6D vs. Collapsed 5D Separation Witness (`rq_collapse_5d.md` Thm. I.1(3)):**
for every `q ∈ (0, 1)`, the decoupled 6D transported Bennett slice at `ν = 0` strictly
disagrees with collapsed 5D Strip `0 → 1` (witnessed explicitly at `(a, b) = (2, 2)`). -/
theorem decoupled6D_ne_collapsed5D {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    H1_int0 q 2 2 ≠ H1_strip01 q 2 2 := by
  rw [H1_strip01_two_two hq hq1]
  exact ne_of_gt (H1_int0_two_two_gt_four hq hq1)

/-- Concrete specialization at `q = 1 / 2`. -/
theorem decoupled6D_ne_collapsed5D_half :
    H1_int0 (1 / 2) 2 2 ≠ H1_strip01 (1 / 2) 2 2 :=
  decoupled6D_ne_collapsed5D (by norm_num) (by norm_num)


/-! ## Part 5: Smooth-Clock `C^{k-1}` Polynomial Transition (`rq_collapse_5d.md` Thm. III.3) -/

/-- Cubic Hermite smoothstep clock `h₁(q) = 3q² - 2q³` (`k = 2`, `C¹` gluing). -/
def clockCubic (q : ℝ) : ℝ := 3 * q ^ 2 - 2 * q ^ 3

/-- Quintic Hermite smoothstep clock `h₂(q) = 10q³ - 15q⁴ + 6q⁵` (`k = 3`, `C²` gluing). -/
def clockQuintic (q : ℝ) : ℝ := 10 * q ^ 3 - 15 * q ^ 4 + 6 * q ^ 5

theorem clockCubic_endpoints : clockCubic 0 = 0 ∧ clockCubic 1 = 1 := by
  unfold clockCubic; norm_num

theorem clockCubic_symm (q : ℝ) : clockCubic (1 - q) = 1 - clockCubic q := by
  unfold clockCubic; ring

theorem hasDerivAt_clockCubic (q : ℝ) :
    HasDerivAt clockCubic (6 * q * (1 - q)) q := by
  unfold clockCubic
  have h1 := ((hasDerivAt_id' q).pow 2).const_mul 3
  have h2 := ((hasDerivAt_id' q).pow 3).const_mul 2
  exact (h1.sub h2).congr_deriv (by ring)

theorem hasDerivAt_clockCubic_endpoints :
    HasDerivAt clockCubic 0 0 ∧ HasDerivAt clockCubic 0 1 := by
  constructor
  · simpa using hasDerivAt_clockCubic 0
  · simpa using hasDerivAt_clockCubic 1

theorem hasDerivAt_clockCubic_second (q : ℝ) :
    HasDerivAt (fun t : ℝ => 6 * t * (1 - t)) (6 - 12 * q) q := by
  have h1 := (hasDerivAt_id' q).const_mul 6
  have h2 : HasDerivAt (fun t : ℝ => 1 - t) (-1) q := (hasDerivAt_id' q).const_sub 1
  exact (h1.mul h2).congr_deriv (by ring)

/-- `clockCubic` is strictly increasing on `[0, 1]`. -/
theorem clockCubic_strictMonoOn : StrictMonoOn clockCubic (Set.Icc 0 1) := by
  refine strictMonoOn_of_deriv_pos (convex_Icc 0 1) ?_ ?_
  · exact (continuous_iff_continuousAt.mpr fun q => (hasDerivAt_clockCubic q).continuousAt).continuousOn
  · intro q hq
    rw [interior_Icc] at hq
    rw [(hasDerivAt_clockCubic q).deriv]
    nlinarith [hq.1, hq.2]

theorem clockCubic_mapsTo : Set.MapsTo clockCubic (Set.Icc 0 1) (Set.Icc 0 1) := by
  intro q hq
  have hmono := clockCubic_strictMonoOn.monotoneOn
  refine ⟨?_, ?_⟩
  · calc
      (0 : ℝ) = clockCubic 0 := clockCubic_endpoints.1.symm
      _ ≤ clockCubic q := hmono (Set.left_mem_Icc.mpr zero_le_one) hq hq.1
  · calc
      clockCubic q ≤ clockCubic 1 := hmono hq (Set.right_mem_Icc.mpr zero_le_one) hq.2
      _ = 1 := clockCubic_endpoints.2

theorem clockQuintic_endpoints : clockQuintic 0 = 0 ∧ clockQuintic 1 = 1 := by
  unfold clockQuintic; norm_num

theorem clockQuintic_symm (q : ℝ) : clockQuintic (1 - q) = 1 - clockQuintic q := by
  unfold clockQuintic; ring

theorem hasDerivAt_clockQuintic (q : ℝ) :
    HasDerivAt clockQuintic (30 * q ^ 2 * (1 - q) ^ 2) q := by
  unfold clockQuintic
  have h1 := ((hasDerivAt_id' q).pow 3).const_mul 10
  have h2 := ((hasDerivAt_id' q).pow 4).const_mul 15
  have h3 := ((hasDerivAt_id' q).pow 5).const_mul 6
  exact ((h1.sub h2).add h3).congr_deriv (by ring)

theorem hasDerivAt_clockQuintic_endpoints :
    HasDerivAt clockQuintic 0 0 ∧ HasDerivAt clockQuintic 0 1 := by
  constructor
  · simpa using hasDerivAt_clockQuintic 0
  · simpa using hasDerivAt_clockQuintic 1

theorem hasDerivAt_clockQuintic_second (q : ℝ) :
    HasDerivAt (fun t : ℝ => 30 * t ^ 2 * (1 - t) ^ 2) (60 * q * (1 - q) * (1 - 2 * q)) q := by
  have h1 : HasDerivAt (fun t : ℝ => 30 * t ^ 2) (60 * q) q :=
    (((hasDerivAt_id' q).pow 2).const_mul 30).congr_deriv (by ring)
  have h2 : HasDerivAt (fun t : ℝ => (1 - t) ^ 2) (2 * (1 - q) ^ (2 - 1) * (-1)) q :=
    ((hasDerivAt_id' q).const_sub 1).pow 2
  exact (h1.mul h2).congr_deriv (by ring)

theorem hasDerivAt_clockQuintic_second_endpoints :
    HasDerivAt (fun t : ℝ => 30 * t ^ 2 * (1 - t) ^ 2) 0 0 ∧
    HasDerivAt (fun t : ℝ => 30 * t ^ 2 * (1 - t) ^ 2) 0 1 := by
  constructor
  · simpa using hasDerivAt_clockQuintic_second 0
  · simpa using hasDerivAt_clockQuintic_second 1

theorem hasDerivAt_clockQuintic_third (q : ℝ) :
    HasDerivAt (fun t : ℝ => 60 * t * (1 - t) * (1 - 2 * t))
      (60 * (1 - 6 * q + 6 * q ^ 2)) q := by
  have h1 : HasDerivAt (fun t : ℝ => 60 * t * (1 - t)) (60 - 120 * q) q := by
    have ha := (hasDerivAt_id' q).const_mul 60
    have hb : HasDerivAt (fun t : ℝ => 1 - t) (-1) q := (hasDerivAt_id' q).const_sub 1
    exact (ha.mul hb).congr_deriv (by ring)
  have h2 : HasDerivAt (fun t : ℝ => 1 - 2 * t) (-2) q :=
    (((hasDerivAt_id' q).const_mul 2).const_sub 1).congr_deriv (by ring)
  exact (h1.mul h2).congr_deriv (by ring)

/-- `clockQuintic` is strictly increasing on `[0, 1]`. -/
theorem clockQuintic_strictMonoOn : StrictMonoOn clockQuintic (Set.Icc 0 1) := by
  refine strictMonoOn_of_deriv_pos (convex_Icc 0 1) ?_ ?_
  · exact (continuous_iff_continuousAt.mpr fun q => (hasDerivAt_clockQuintic q).continuousAt).continuousOn
  · intro q hq
    rw [interior_Icc] at hq
    rw [(hasDerivAt_clockQuintic q).deriv]
    have hqpos : 0 < q ^ 2 := sq_pos_of_pos hq.1
    have h1qpos : 0 < (1 - q) ^ 2 := sq_pos_of_pos (by linarith [hq.2])
    positivity

theorem clockQuintic_mapsTo : Set.MapsTo clockQuintic (Set.Icc 0 1) (Set.Icc 0 1) := by
  intro q hq
  have hmono := clockQuintic_strictMonoOn.monotoneOn
  refine ⟨?_, ?_⟩
  · calc
      (0 : ℝ) = clockQuintic 0 := clockQuintic_endpoints.1.symm
      _ ≤ clockQuintic q := hmono (Set.left_mem_Icc.mpr zero_le_one) hq hq.1
  · calc
      clockQuintic q ≤ clockQuintic 1 := hmono hq (Set.right_mem_Icc.mpr zero_le_one) hq.2
      _ = 1 := clockQuintic_endpoints.2

/-- **`C¹` Corner Elimination (`rq_collapse_5d.md` Thm. III.3(1)):**
reparametrizing any one-sided differentiable branch `H` by a clock `σ` with `σ'(q₀) = 0`
kills the corner slope to `0`, gluing left and right tangents into `C¹` stationarity. -/
theorem hasDerivWithinAt_reparam_zero {H σ : ℝ → ℝ} {s t : Set ℝ} {q₀ d : ℝ}
    (hH : HasDerivWithinAt H d t (σ q₀))
    (hσ : HasDerivWithinAt σ 0 s q₀)
    (hmaps : Set.MapsTo σ s t) :
    HasDerivWithinAt (H ∘ σ) 0 s q₀ := by
  simpa using hH.comp q₀ hσ hmaps

/-- **Even-`k` Second-Derivative Sign-Flip Law (`rq_collapse_5d.md` Thm. III.3(2)):**
under the cubic smoothstep clock `clockCubic`, the second derivative of `H ∘ clockCubic`
equals `+6 * H'(0)` at `q = 0` and `-6 * H'(1)` at `q = 1`. -/
theorem cubic_clock_second_deriv_sign_flip {H₁ : ℝ → ℝ} {R L : ℝ}
    (hH0_val : H₁ 0 = R) (hH1_val : H₁ 1 = L)
    (hH1_0 : DifferentiableAt ℝ H₁ 0) (hH1_1 : DifferentiableAt ℝ H₁ 1) :
    HasDerivAt (fun q => H₁ (clockCubic q) * (6 * q * (1 - q))) (6 * R) 0 ∧
    HasDerivAt (fun q => H₁ (clockCubic q) * (6 * q * (1 - q))) (-6 * L) 1 := by
  constructor
  · have hH0' : HasDerivAt H₁ (deriv H₁ 0) (clockCubic 0) := by
      rw [clockCubic_endpoints.1]
      exact hH1_0.hasDerivAt
    have hcomp : HasDerivAt (fun q => H₁ (clockCubic q)) (deriv H₁ 0 * 0) 0 :=
      hH0'.comp 0 hasDerivAt_clockCubic_endpoints.1
    have hmul := hcomp.mul (hasDerivAt_clockCubic_second 0)
    refine hmul.congr_deriv ?_
    rw [clockCubic_endpoints.1, hH0_val]
    ring
  · have hH1' : HasDerivAt H₁ (deriv H₁ 1) (clockCubic 1) := by
      rw [clockCubic_endpoints.2]
      exact hH1_1.hasDerivAt
    have hcomp : HasDerivAt (fun q => H₁ (clockCubic q)) (deriv H₁ 1 * 0) 1 :=
      hH1'.comp 1 hasDerivAt_clockCubic_endpoints.2
    have hmul := hcomp.mul (hasDerivAt_clockCubic_second 1)
    refine hmul.congr_deriv ?_
    rw [clockCubic_endpoints.2, hH1_val]
    ring


/-! ## Part 6: Exact `s < 0` Stirling / `Γ` Interior Growth-Ruler Ranks (`measured_growth_6d.md`) -/

/-- The `s < 0` Stirling offset constant `C(-r, q) = -(1 / r) ∫_0^{(1-q)/q} (1 - (1+u)^(-1/r)) / u du`
for `s = -r < 0` (`measured_growth_6d.md` eq. I.8). -/
noncomputable def stirlingOffset (s q : ℝ) : ℝ :=
  (1 / s) * ∫ u in (0 : ℝ)..((1 - q) / q), (1 - (1 + u) ^ (1 / s)) / u

/-- Exact `s = -1` Box–Cox generator `Φ_{-1,q}^{BC}(x) = (1/q) * log ((1 - q) + q * x)`. -/
noncomputable def Phi_neg1_BC (q x : ℝ) : ℝ :=
  (1 / q) * Real.log ((1 - q) + q * x)

/-- Exact `s = -1` Strip-2 operation `M_{-1,q}^{BC}(x, b) = (((1 - q) + q * x)^b - (1 - q)) / q`. -/
noncomputable def M_neg1_BC (q x b : ℝ) : ℝ :=
  (((1 - q) + q * x) ^ b - (1 - q)) / q

theorem Phi_neg1_BC_one {q : ℝ} : Phi_neg1_BC q 1 = 0 := by
  unfold Phi_neg1_BC
  simp

theorem hasDerivAt_Phi_neg1_BC {q x : ℝ} (hq : 0 < q) (hpos : 0 < (1 - q) + q * x) :
    HasDerivAt (Phi_neg1_BC q) (((1 - q) + q * x)⁻¹) x := by
  unfold Phi_neg1_BC
  have hlin : HasDerivAt (fun t : ℝ => (1 - q) + q * t) q x := by
    have h := ((hasDerivAt_id x).const_mul q).const_add (1 - q)
    exact h.congr_deriv (by ring)
  have hlog := hlin.log (ne_of_gt hpos)
  refine (hlog.const_mul (1 / q)).congr_deriv ?_
  have hqne : q ≠ 0 := ne_of_gt hq
  field_simp [hqne]

theorem Phi_neg1_BC_M_neg1_BC {q x b : ℝ} (hq : 0 < q) (hpos : 0 < (1 - q) + q * x) :
    Phi_neg1_BC q (M_neg1_BC q x b) = b * Phi_neg1_BC q x := by
  unfold Phi_neg1_BC M_neg1_BC
  have hqne : q ≠ 0 := ne_of_gt hq
  have hsimp : (1 - q) + q * ((((1 - q) + q * x) ^ b - (1 - q)) / q) =
      ((1 - q) + q * x) ^ b := by
    field_simp [hqne]
    ring
  rw [hsimp, Real.log_rpow hpos]
  ring

/-- **Exact `s = -1` Stirling Offset Formula (`measured_growth_6d.md` eq. I.9):**
`stirlingOffset (-1) q = log q` for every `q ∈ (0, 1)`. -/
theorem stirlingOffset_neg1 {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    stirlingOffset (-1) q = Real.log q := by
  unfold stirlingOffset
  have hα : 0 < (1 - q) / q := div_pos (by linarith) hq
  have hcongr : ∫ u in (0 : ℝ)..((1 - q) / q), (1 - (1 + u) ^ (1 / (-1 : ℝ))) / u =
      ∫ u in (0 : ℝ)..((1 - q) / q), (1 : ℝ) / (1 + u) := by
    refine intervalIntegral.integral_congr_ae ?_
    have h0 : ({(0 : ℝ)} : Set ℝ)ᶜ ∈ ae volume := by
      rw [mem_ae_iff, compl_compl]
      exact measure_singleton (0 : ℝ)
    filter_upwards [h0] with u hu hmem
    have hu0 : u ≠ 0 := hu
    rw [Set.uIoc_of_le hα.le] at hmem
    have h1u : 0 < 1 + u := by linarith [hmem.1]
    have h1une : 1 + u ≠ 0 := ne_of_gt h1u
    rw [show (1 : ℝ) / (-1 : ℝ) = -1 by norm_num, Real.rpow_neg_one]
    field_simp [hu0, h1une]
    ring
  rw [hcongr]
  have hderiv : ∀ u ∈ Set.uIcc (0 : ℝ) ((1 - q) / q),
      HasDerivAt (fun t : ℝ => Real.log (1 + t)) (1 / (1 + u)) u := by
    intro u hu
    rw [Set.uIcc_of_le hα.le] at hu
    have h1u : 0 < 1 + u := by linarith [hu.1]
    have hlin : HasDerivAt (fun t : ℝ => 1 + t) 1 u :=
      ((hasDerivAt_id u).const_add 1).congr_deriv (by ring)
    exact (hlin.log (ne_of_gt h1u)).congr_deriv (by ring)
  have hcont : ContinuousOn (fun u : ℝ => (1 : ℝ) / (1 + u)) (Set.uIcc 0 ((1 - q) / q)) := by
    refine continuousOn_const.div (continuousOn_const.add continuousOn_id) ?_
    intro u hu
    rw [Set.uIcc_of_le hα.le] at hu
    linarith [hu.1]
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  have h1α : 1 + (1 - q) / q = q⁻¹ := by
    have hqne : q ≠ 0 := ne_of_gt hq
    field_simp [hqne]
    ring
  rw [h1α, add_zero, Real.log_one, sub_zero, Real.log_inv]
  ring

/-- **Exact `s = -2` Stirling Offset Formula (`measured_growth_6d.md` eq. I.9):**
`stirlingOffset (-2) q = log (2 √q / (1 + √q))` for every `q ∈ (0, 1)`. -/
theorem stirlingOffset_neg2 {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    stirlingOffset (-2) q = Real.log (2 * Real.sqrt q / (1 + Real.sqrt q)) := by
  unfold stirlingOffset
  have hα : 0 < (1 - q) / q := div_pos (by linarith) hq
  have hcongr : ∫ u in (0 : ℝ)..((1 - q) / q), (1 - (1 + u) ^ (1 / (-2 : ℝ))) / u =
      ∫ u in (0 : ℝ)..((1 - q) / q), 1 / (Real.sqrt (1 + u) * (1 + Real.sqrt (1 + u))) := by
    refine intervalIntegral.integral_congr_ae ?_
    have h0 : ({(0 : ℝ)} : Set ℝ)ᶜ ∈ ae volume := by
      rw [mem_ae_iff, compl_compl]
      exact measure_singleton (0 : ℝ)
    filter_upwards [h0] with u hu hmem
    have hu0 : u ≠ 0 := hu
    rw [Set.uIoc_of_le hα.le] at hmem
    have h1u : 0 < 1 + u := by linarith [hmem.1]
    have hsq : 0 < Real.sqrt (1 + u) := Real.sqrt_pos.mpr h1u
    have hsq_sq : Real.sqrt (1 + u) * Real.sqrt (1 + u) = 1 + u := Real.mul_self_sqrt h1u.le
    have hrpow : (1 + u) ^ (1 / (-2 : ℝ)) = (Real.sqrt (1 + u))⁻¹ := by
      rw [show (1 : ℝ) / (-2 : ℝ) = -(1 / 2 : ℝ) by norm_num, Real.rpow_neg h1u.le, Real.sqrt_eq_rpow]
    rw [hrpow]
    have hden1 : Real.sqrt (1 + u) ≠ 0 := ne_of_gt hsq
    have hden2 : 1 + Real.sqrt (1 + u) ≠ 0 := by linarith
    field_simp [hu0, hden1, hden2]
    nlinarith [hsq_sq]
  rw [hcongr]
  have hderiv : ∀ u ∈ Set.uIcc (0 : ℝ) ((1 - q) / q),
      HasDerivAt (fun t : ℝ => 2 * Real.log (1 + Real.sqrt (1 + t)))
        (1 / (Real.sqrt (1 + u) * (1 + Real.sqrt (1 + u)))) u := by
    intro u hu
    rw [Set.uIcc_of_le hα.le] at hu
    have h1u : 0 < 1 + u := by linarith [hu.1]
    have hsq : 0 < Real.sqrt (1 + u) := Real.sqrt_pos.mpr h1u
    have hlin : HasDerivAt (fun t : ℝ => 1 + t) 1 u :=
      ((hasDerivAt_id' u).const_add 1).congr_deriv (by ring)
    have hsqrt : HasDerivAt (fun t : ℝ => Real.sqrt (1 + t)) (1 / (2 * Real.sqrt (1 + u))) u :=
      ((Real.hasDerivAt_sqrt (ne_of_gt h1u)).comp u hlin).congr_deriv (by ring)
    have h1sqrt : HasDerivAt (fun t : ℝ => 1 + Real.sqrt (1 + t))
        (1 / (2 * Real.sqrt (1 + u))) u := hsqrt.const_add 1
    have hlog := h1sqrt.log (by linarith)
    refine (hlog.const_mul 2).congr_deriv ?_
    have hden1 : Real.sqrt (1 + u) ≠ 0 := ne_of_gt hsq
    have hden2 : 1 + Real.sqrt (1 + u) ≠ 0 := by linarith
    field_simp [hden1, hden2]
  have hcont : ContinuousOn (fun u : ℝ => 1 / (Real.sqrt (1 + u) * (1 + Real.sqrt (1 + u))))
      (Set.uIcc 0 ((1 - q) / q)) := by
    refine continuousOn_const.div ?_ ?_
    · have hc : ContinuousOn (fun u : ℝ => Real.sqrt (1 + u)) (Set.uIcc 0 ((1 - q) / q)) :=
        Real.continuous_sqrt.continuousOn.comp (continuousOn_const.add continuousOn_id)
          (fun _ _ => Set.mem_univ _)
      exact hc.mul (continuousOn_const.add hc)
    · intro u hu
      rw [Set.uIcc_of_le hα.le] at hu
      have hsq : 0 < Real.sqrt (1 + u) := Real.sqrt_pos.mpr (by linarith [hu.1])
      exact ne_of_gt (mul_pos hsq (by linarith))
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  have h1α : 1 + (1 - q) / q = q⁻¹ := by
    have hqne : q ≠ 0 := ne_of_gt hq
    field_simp [hqne]
    ring
  rw [h1α, add_zero, Real.sqrt_one, Real.sqrt_inv]
  have hsqq : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq
  have hsqq_ne : Real.sqrt q ≠ 0 := ne_of_gt hsqq
  have hpos_lhs : 0 < 1 + (Real.sqrt q)⁻¹ := by positivity
  have hsimp : (1 : ℝ) / (-2) * (2 * Real.log (1 + (Real.sqrt q)⁻¹) - 2 * Real.log (1 + 1)) =
      Real.log 2 - Real.log (1 + (Real.sqrt q)⁻¹) := by norm_num; ring
  rw [hsimp, ← Real.log_div (by norm_num) (ne_of_gt hpos_lhs)]
  congr 1
  field_simp [hsqq_ne]
  ring

/-- **Exact `s = -1/2` Stirling Offset Formula (`measured_growth_6d.md` eq. I.9):**
`stirlingOffset (-1/2) q = 2 log q - 2 (1 - q)` for every `q ∈ (0, 1)`. -/
theorem stirlingOffset_negHalf {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    stirlingOffset (-(1 / 2)) q = 2 * Real.log q - 2 * (1 - q) := by
  unfold stirlingOffset
  have hα : 0 < (1 - q) / q := div_pos (by linarith) hq
  have hcongr : ∫ u in (0 : ℝ)..((1 - q) / q), (1 - (1 + u) ^ (1 / (-(1 / 2) : ℝ))) / u =
      ∫ u in (0 : ℝ)..((1 - q) / q), (1 / (1 + u) + 1 / (1 + u) ^ 2) := by
    refine intervalIntegral.integral_congr_ae ?_
    have h0 : ({(0 : ℝ)} : Set ℝ)ᶜ ∈ ae volume := by
      rw [mem_ae_iff, compl_compl]
      exact measure_singleton (0 : ℝ)
    filter_upwards [h0] with u hu hmem
    have hu0 : u ≠ 0 := hu
    rw [Set.uIoc_of_le hα.le] at hmem
    have h1u : 0 < 1 + u := by linarith [hmem.1]
    have h1une : 1 + u ≠ 0 := ne_of_gt h1u
    have hrpow : (1 + u) ^ (1 / (-(1 / 2) : ℝ)) = ((1 + u) ^ 2)⁻¹ := by
      rw [show (1 : ℝ) / (-(1 / 2) : ℝ) = -((2 : ℕ) : ℝ) by norm_num,
        Real.rpow_neg h1u.le, Real.rpow_natCast]
    rw [hrpow]
    field_simp [hu0, h1une]
    ring
  rw [hcongr]
  have hderiv : ∀ u ∈ Set.uIcc (0 : ℝ) ((1 - q) / q),
      HasDerivAt (fun t : ℝ => Real.log (1 + t) - (1 + t)⁻¹) (1 / (1 + u) + 1 / (1 + u) ^ 2) u := by
    intro u hu
    rw [Set.uIcc_of_le hα.le] at hu
    have h1u : 0 < 1 + u := by linarith [hu.1]
    have h1une : 1 + u ≠ 0 := ne_of_gt h1u
    have hlin : HasDerivAt (fun t : ℝ => 1 + t) 1 u :=
      ((hasDerivAt_id u).const_add 1).congr_deriv (by ring)
    have h1 := hlin.log h1une
    have h2 := hlin.inv h1une
    exact (h1.sub h2).congr_deriv (by field_simp [h1une]; ring)
  have hcont : ContinuousOn (fun u : ℝ => (1 : ℝ) / (1 + u) + 1 / (1 + u) ^ 2)
      (Set.uIcc 0 ((1 - q) / q)) := by
    have h1 : ContinuousOn (fun u : ℝ => (1 : ℝ) / (1 + u)) (Set.uIcc 0 ((1 - q) / q)) := by
      refine continuousOn_const.div (continuousOn_const.add continuousOn_id) ?_
      intro u hu; rw [Set.uIcc_of_le hα.le] at hu; linarith [hu.1]
    have h2 : ContinuousOn (fun u : ℝ => (1 : ℝ) / (1 + u) ^ 2) (Set.uIcc 0 ((1 - q) / q)) := by
      refine continuousOn_const.div ((continuousOn_const.add continuousOn_id).pow 2) ?_
      intro u hu; rw [Set.uIcc_of_le hα.le] at hu; exact ne_of_gt (sq_pos_of_pos (by linarith [hu.1]))
    exact h1.add h2
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hderiv hcont.intervalIntegrable]
  have h1α : 1 + (1 - q) / q = q⁻¹ := by
    have hqne : q ≠ 0 := ne_of_gt hq
    field_simp [hqne]
    ring
  rw [h1α, add_zero, Real.log_one, inv_one, Real.log_inv, inv_inv]
  ring

/-- Exact `s = -1` Stirling–Gamma interior rank `q_Γ(-1) = e⁻¹`. -/
noncomputable def qGamma_neg1 : ℝ := Real.exp (-1)

/-- Exact `s = -2` Stirling–Gamma interior rank `q_Γ(-2) = 1 / (2e - 1)²`. -/
noncomputable def qGamma_neg2 : ℝ := 1 / (2 * Real.exp 1 - 1) ^ 2

/-- Exact `s = -1/2` Stirling–Gamma interior rank `q_Γ(-1/2) = W₀(√e)`. -/
noncomputable def qGamma_negHalf : ℝ := Hyperops.lambertW (Real.exp (1 / 2))

theorem qGamma_neg1_mem_Ioo : 0 < qGamma_neg1 ∧ qGamma_neg1 < 1 := by
  unfold qGamma_neg1
  exact ⟨Real.exp_pos _, by rw [Real.exp_lt_one_iff]; norm_num⟩

/-- **Exact `s = -1` Gamma Rank Theorem (`measured_growth_6d.md` Thm. I.3(3)):**
`q_Γ(-1) = e⁻¹` is the unique interior rank in `(0, 1)` solving `stirlingOffset (-1) q = -1`. -/
theorem qGamma_neg1_spec :
    stirlingOffset (-1) qGamma_neg1 = -1 ∧
    ∀ q ∈ Set.Ioo (0 : ℝ) 1, stirlingOffset (-1) q = -1 ↔ q = qGamma_neg1 := by
  have hmem := qGamma_neg1_mem_Ioo
  refine ⟨?_, ?_⟩
  · rw [stirlingOffset_neg1 hmem.1 hmem.2]
    unfold qGamma_neg1
    exact Real.log_exp (-1)
  · intro q hq
    rw [stirlingOffset_neg1 hq.1 hq.2]
    unfold qGamma_neg1
    constructor
    · intro h
      rw [← Real.exp_log hq.1, h]
    · intro h
      rw [h, Real.log_exp]

theorem qGamma_neg2_mem_Ioo : 0 < qGamma_neg2 ∧ qGamma_neg2 < 1 := by
  unfold qGamma_neg2
  have he1 : (1 : ℝ) < Real.exp 1 := Real.one_lt_exp_iff.mpr zero_lt_one
  have hden : 1 < 2 * Real.exp 1 - 1 := by linarith
  have hsq : 1 < (2 * Real.exp 1 - 1) ^ 2 := by nlinarith
  exact ⟨div_pos zero_lt_one (by linarith), (div_lt_one (by linarith)).mpr hsq⟩

/-- **Exact `s = -2` Gamma Rank Theorem (`measured_growth_6d.md` Thm. I.3(3)):**
`q_Γ(-2) = 1 / (2e - 1)²` is the unique interior rank in `(0, 1)` solving
`stirlingOffset (-2) q = -1`. -/
theorem qGamma_neg2_spec :
    stirlingOffset (-2) qGamma_neg2 = -1 ∧
    ∀ q ∈ Set.Ioo (0 : ℝ) 1, stirlingOffset (-2) q = -1 ↔ q = qGamma_neg2 := by
  have hmem := qGamma_neg2_mem_Ioo
  have he1 : (1 : ℝ) < Real.exp 1 := Real.one_lt_exp_iff.mpr zero_lt_one
  have h2e : 0 < 2 * Real.exp 1 - 1 := by linarith
  have h2e_ne : 2 * Real.exp 1 - 1 ≠ 0 := ne_of_gt h2e
  have hiff : ∀ q ∈ Set.Ioo (0 : ℝ) 1, stirlingOffset (-2) q = -1 ↔ q = qGamma_neg2 := by
    intro q hq
    rw [stirlingOffset_neg2 hq.1 hq.2]
    have hsq : 0 < Real.sqrt q := Real.sqrt_pos.mpr hq.1
    have hfrac : 0 < 2 * Real.sqrt q / (1 + Real.sqrt q) := div_pos (by linarith) (by linarith)
    constructor
    · intro h
      have hexp : 2 * Real.sqrt q / (1 + Real.sqrt q) = Real.exp (-1) := by
        rw [← Real.exp_log hfrac, h]
      rw [Real.exp_neg, div_eq_iff (by linarith : 1 + Real.sqrt q ≠ 0)] at hexp
      have hmul : (2 * Real.exp 1 - 1) * Real.sqrt q = 1 := by
        have he_ne : Real.exp 1 ≠ 0 := Real.exp_ne_zero 1
        have h1 : (2 * Real.sqrt q) * Real.exp 1 = 1 + Real.sqrt q := by
          calc
            (2 * Real.sqrt q) * Real.exp 1 = (Real.exp 1)⁻¹ * (1 + Real.sqrt q) * Real.exp 1 := by
              rw [hexp]
            _ = 1 + Real.sqrt q := by field_simp [he_ne]
        linarith
      have hsq_eq : Real.sqrt q = 1 / (2 * Real.exp 1 - 1) := by
        rw [eq_div_iff h2e_ne]
        linarith
      calc
        q = (Real.sqrt q) ^ 2 := (Real.sq_sqrt hq.1.le).symm
        _ = (1 / (2 * Real.exp 1 - 1)) ^ 2 := by rw [hsq_eq]
        _ = qGamma_neg2 := by unfold qGamma_neg2; rw [one_div_pow]
    · intro h
      rw [h]
      unfold qGamma_neg2
      have hsq_val : Real.sqrt (1 / (2 * Real.exp 1 - 1) ^ 2) = 1 / (2 * Real.exp 1 - 1) := by
        rw [Real.sqrt_div zero_le_one, Real.sqrt_one, Real.sqrt_sq h2e.le]
      rw [hsq_val]
      have hratio : 2 * (1 / (2 * Real.exp 1 - 1)) / (1 + 1 / (2 * Real.exp 1 - 1)) =
          Real.exp (-1) := by
        rw [Real.exp_neg]
        have he_ne : Real.exp 1 ≠ 0 := Real.exp_ne_zero 1
        field_simp [h2e_ne, he_ne]
        ring
      rw [hratio, Real.log_exp]
  exact ⟨(hiff qGamma_neg2 hmem).mpr rfl, hiff⟩

/-- **Exact `s = -1/2` Gamma Rank Theorem (`measured_growth_6d.md` Thm. I.3(3)):**
`q_Γ(-1/2) = W₀(√e)` lies in `(0, 1)` and satisfies `stirlingOffset (-1/2) q_Γ(-1/2) = -1`. -/
theorem qGamma_negHalf_spec :
    (0 < qGamma_negHalf ∧ qGamma_negHalf < 1) ∧
    stirlingOffset (-(1 / 2)) qGamma_negHalf = -1 := by
  have hpos : 0 < qGamma_negHalf := Hyperops.lambertW_pos (Real.exp_pos (1 / 2))
  have hweq : qGamma_negHalf * Real.exp qGamma_negHalf = Real.exp (1 / 2) :=
    Hyperops.lambertW_spec (Real.exp_pos (1 / 2)).le
  have hlt1 : qGamma_negHalf < 1 := by
    by_contra hge
    have hge' : 1 ≤ qGamma_negHalf := not_lt.mp hge
    have hexp1 : Real.exp (1 / 2) < Real.exp 1 := Real.exp_lt_exp.mpr (by norm_num)
    have h1 : Real.exp 1 ≤ qGamma_negHalf * Real.exp qGamma_negHalf := by
      calc
        Real.exp 1 = 1 * Real.exp 1 := (one_mul _).symm
        _ ≤ qGamma_negHalf * Real.exp qGamma_negHalf :=
          mul_le_mul hge' (Real.exp_le_exp.mpr hge') (Real.exp_pos 1).le (by linarith)
    linarith
  refine ⟨⟨hpos, hlt1⟩, ?_⟩
  rw [stirlingOffset_negHalf hpos hlt1]
  have hlog : Real.log (qGamma_negHalf * Real.exp qGamma_negHalf) = 1 / 2 := by
    rw [hweq, Real.log_exp]
  rw [Real.log_mul (ne_of_gt hpos) (Real.exp_ne_zero _), Real.log_exp] at hlog
  linarith

/-- The `k`-th harmonic number `H_k = ∑_{j=1}^k 1/j` (`Finset.sum`). -/
noncomputable def harmonic (k : ℕ) : ℝ :=
  ∑ j ∈ Finset.range k, (1 : ℝ) / ((j : ℝ) + 1)

theorem harmonic_zero : harmonic 0 = 0 := by simp [harmonic]

theorem harmonic_succ (k : ℕ) : harmonic (k + 1) = harmonic k + 1 / ((k : ℝ) + 1) := by
  simp [harmonic, Finset.sum_range_succ]

theorem harmonic_one : harmonic 1 = 1 := by
  simp [harmonic]

theorem harmonic_two : harmonic 2 = 3 / 2 := by
  simp [harmonic, Finset.sum_range_succ]
  norm_num

theorem harmonic_three : harmonic 3 = 11 / 6 := by
  simp [harmonic, Finset.sum_range_succ]
  norm_num

theorem harmonic_strictMono : StrictMono harmonic :=
  strictMono_nat_of_lt_succ fun k => by
    rw [harmonic_succ]
    have hpos : (0 : ℝ) < 1 / ((k : ℝ) + 1) := by positivity
    linarith

/-- **Harmonic Growth-Ruler Ladder (`measured_growth_6d.md` Thm. I.4):**
`q_{Γ_k}(-1) = exp (-H_k)` assigns exact interior `s = -1` ranks to `Γ`, Barnes `G`,
and all higher multiple gammas `Γ_k`. -/
noncomputable def qGammaHarmonic (k : ℕ) : ℝ :=
  Real.exp (-harmonic k)

theorem qGammaHarmonic_pos (k : ℕ) : 0 < qGammaHarmonic k :=
  Real.exp_pos _

theorem qGammaHarmonic_strictAnti : StrictAnti qGammaHarmonic := by
  intro a b hab
  unfold qGammaHarmonic
  exact Real.exp_lt_exp.mpr (neg_lt_neg (harmonic_strictMono hab))

theorem qGammaHarmonic_one : qGammaHarmonic 1 = Real.exp (-1) := by
  rw [qGammaHarmonic, harmonic_one]

theorem qGammaHarmonic_two : qGammaHarmonic 2 = Real.exp (-(3 / 2)) := by
  rw [qGammaHarmonic, harmonic_two]

theorem qGammaHarmonic_three : qGammaHarmonic 3 = Real.exp (-(11 / 6)) := by
  rw [qGammaHarmonic, harmonic_three]

theorem qGammaHarmonic_lt_one {k : ℕ} (hk : 1 ≤ k) : qGammaHarmonic k < 1 := by
  calc
    qGammaHarmonic k ≤ qGammaHarmonic 1 := qGammaHarmonic_strictAnti.antitone hk
    _ = Real.exp (-1) := qGammaHarmonic_one
    _ < 1 := by rw [Real.exp_lt_one_iff]; norm_num

/-- Exact Stirling–Harmonic equation: `stirlingOffset (-1) (q_{Γ_k}(-1)) = -H_k` for all `k ≥ 1`. -/
theorem stirlingOffset_qGammaHarmonic {k : ℕ} (hk : 1 ≤ k) :
    stirlingOffset (-1) (qGammaHarmonic k) = -harmonic k := by
  rw [stirlingOffset_neg1 (qGammaHarmonic_pos k) (qGammaHarmonic_lt_one hk)]
  exact Real.log_exp (-harmonic k)

/-- **Strict Monotonicity & Upper Bound of the Harmonic Ladder:**
for every `k ≥ 1`, `0 < q_{Γ_{k+1}}(-1) < q_{Γ_k}(-1) ≤ e⁻¹`. -/
theorem qGammaHarmonic_chain {k : ℕ} (hk : 1 ≤ k) :
    0 < qGammaHarmonic (k + 1) ∧
    qGammaHarmonic (k + 1) < qGammaHarmonic k ∧
    qGammaHarmonic k ≤ Real.exp (-1) := by
  refine ⟨qGammaHarmonic_pos (k + 1), qGammaHarmonic_strictAnti (Nat.lt_succ_self k), ?_⟩
  rw [← qGammaHarmonic_one]
  exact qGammaHarmonic_strictAnti.antitone hk

/-- **Barnes `G` vs. Hyperfactorial `H` Separation (`measured_growth_6d.md` Thm. I.4):**
`q_G(-1) = e^(-3/2) < e^(-1/2) = q_H(-1) < 1`. -/
theorem barnes_lt_hyperfactorial :
    qGammaHarmonic 2 < Real.exp (-(1 / 2)) ∧ Real.exp (-(1 / 2)) < 1 := by
  rw [qGammaHarmonic_two]
  exact ⟨Real.exp_lt_exp.mpr (by norm_num), by rw [Real.exp_lt_one_iff]; norm_num⟩

end Hyperops.Groups.Collapse5D
