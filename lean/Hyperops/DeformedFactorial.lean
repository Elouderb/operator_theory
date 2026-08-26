/-
# The deformed factorial `𝔉_q`

Machine-checked fragments of `theorems/deformed_factorial.md` §0–§5.  Throughout
`q ∈ (0,1)`, `α q = (1-q)/q > 0` and `Φ q x = (1-q)·x + q·log x` (`Hyperops.Φ`), with
`Φ q (W z / α q) = q·(log z − log (α q))` (`Hyperops.Φ_lambertW`) the single mechanism
behind every closed form.

`F q x = W(α·Γ(x+1)·e^{α·x(x+1)/2}) / α` is Definition 0.2; `Φ_F` is the defining
identity `Φ_q (𝔉_q x) = (1-q)T(x) + q log Γ(x+1)`, from which everything else follows
by injectivity of `Φ_q` on `(0,∞)`.
-/
import Mathlib
import Hyperops.ConstructionA

namespace Hyperops

open Set Real

/-! ## 1. The closed form (Definition 0.2) -/

/-- `T x = x(x+1)/2`, the triangular-number interpolant. -/
noncomputable def T (x : ℝ) : ℝ := x * (x + 1) / 2

/-- **Definition 0.2.** `𝔉_q(x) = W(α Γ(x+1) e^{α T(x)}) / α`. -/
noncomputable def F (q x : ℝ) : ℝ :=
  lambertW (α q * Real.Gamma (x + 1) * Real.exp (α q * (x * (x + 1) / 2))) / α q

theorem gamma_succ_pos {x : ℝ} (hx : -1 < x) : 0 < Real.Gamma (x + 1) :=
  Real.Gamma_pos_of_pos (by linarith)

theorem F_pos {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) : 0 < F q x :=
  lambertW_div_pos (α_pos hq hq1)
    (mul_pos (mul_pos (α_pos hq hq1) (gamma_succ_pos hx)) (Real.exp_pos _))

/-- **The defining identity.**  `Φ_q(𝔉_q x) = (1-q)·x(x+1)/2 + q·log Γ(x+1)` for `x > -1`. -/
theorem Φ_F {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) :
    Φ q (F q x) = (1 - q) * (x * (x + 1) / 2) + q * Real.log (Real.Gamma (x + 1)) := by
  rw [F, Φ_lambertW_mul hq hq1 (gamma_succ_pos hx)]
  have hqa : q * α q = 1 - q := by
    rw [α]; field_simp
  linear_combination (x * (x + 1) / 2) * hqa

/-! ## 2. The recurrence (R) and the normalization (N) -/

/-- **Prop. 1.2(1), operation level.**  `𝔉_q(x+1) = A_q(𝔉_q x, x+1)` for `x > -1`. -/
theorem F_succ {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) :
    F q (x + 1) = A q (F q x) (x + 1) := by
  have hx1 : (0:ℝ) < x + 1 := by linarith
  have hFx : 0 < F q x := F_pos hq hq1 hx
  refine Φ_injOn q hq.le hq1.le (mem_Ioi.2 (F_pos hq hq1 (by linarith)))
    (mem_Ioi.2 (A_pos hq hq1 hFx hx1)) ?_
  rw [Φ_A hq hq1 hFx hx1, Φ_F hq hq1 (by linarith : (-1:ℝ) < x + 1), Φ_F hq hq1 hx]
  have hΓ : Real.Gamma (x + 1 + 1) = (x + 1) * Real.Gamma (x + 1) :=
    Real.Gamma_add_one (ne_of_gt hx1)
  have hlog : Real.log (Real.Gamma (x + 1 + 1))
      = Real.log (x + 1) + Real.log (Real.Gamma (x + 1)) := by
    rw [hΓ, Real.log_mul (ne_of_gt hx1) (ne_of_gt (gamma_succ_pos hx))]
  rw [hlog, Φ]
  ring

/-- **Prop. 1.2(1), normalization.**  `𝔉_q(0) = e_q`. -/
theorem F_zero {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : F q 0 = e q := by
  refine Φ_injOn q hq.le hq1.le (mem_Ioi.2 (F_pos hq hq1 (by norm_num)))
    (mem_Ioi.2 (e_pos hq hq1)) ?_
  rw [Φ_F hq hq1 (by norm_num), Φ_e hq hq1, zero_add, Real.Gamma_one]
  simp

/-! ## 3. The fold identity and the invariant values `𝔉_q(1) = 1`, `𝔉_q(3) = 6` -/

/-- `Fold_{A_q}(1,…,n)`, with the empty fold `e_q`. -/
noncomputable def fold (q : ℝ) : ℕ → ℝ
  | 0 => e q
  | (n + 1) => A q (fold q n) ((n : ℝ) + 1)

/-- **Prop. 1.2(2).**  `𝔉_q(n) = A_q(⋯A_q(A_q(e_q,1),2)⋯,n)` for every `n : ℕ`. -/
theorem F_nat {q : ℝ} (hq : 0 < q) (hq1 : q < 1) (n : ℕ) : F q n = fold q n := by
  induction n with
  | zero => simpa [fold] using F_zero hq hq1
  | succ n ih =>
      have hn : (-1:ℝ) < (n : ℝ) := by
        have : (0:ℝ) ≤ (n : ℝ) := Nat.cast_nonneg n
        linarith
      push_cast
      rw [F_succ hq hq1 hn, ih]
      rfl

/-- **Prop. 1.2(3).**  `𝔉_q(1) = 1` for every `q ∈ (0,1)`. -/
theorem F_one {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : F q 1 = 1 := by
  refine Φ_injOn q hq.le hq1.le (mem_Ioi.2 (F_pos hq hq1 (by norm_num)))
    (by norm_num) ?_
  rw [Φ_F hq hq1 (by norm_num), Φ]
  norm_num [Real.Gamma_two]

theorem Gamma_four : Real.Gamma 4 = 6 := by
  have h := Real.Gamma_nat_eq_factorial 3
  norm_num [Nat.factorial] at h
  convert h using 2
  norm_num

/-- **Prop. 1.2(3).**  `𝔉_q(3) = 6` for every `q ∈ (0,1)` — the checkpoint §65 coincidence. -/
theorem F_three {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : F q 3 = 6 := by
  have hΓ4 : Real.Gamma 4 = 6 := Gamma_four
  refine Φ_injOn q hq.le hq1.le (mem_Ioi.2 (F_pos hq hq1 (by norm_num)))
    (by norm_num) ?_
  rw [Φ_F hq hq1 (by norm_num), Φ]
  norm_num [hΓ4]

/-! ## 4. The sandwich (Prop. 1.3) -/

/-- **Equation (E).**  `(1-q)(y − T(x)) + q(log y − log Γ(x+1)) = 0` at `y = 𝔉_q x`. -/
theorem F_key {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) :
    (1 - q) * (F q x - T x)
      + q * (Real.log (F q x) - Real.log (Real.Gamma (x + 1))) = 0 := by
  have h := Φ_F hq hq1 hx
  rw [Φ] at h
  simp only [T]
  linarith

/-- **Prop. 1.3, upper half.** -/
theorem F_le_max {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) :
    F q x ≤ max (T x) (Real.Gamma (x + 1)) := by
  by_contra h
  push_neg at h
  have hT : T x < F q x := lt_of_le_of_lt (le_max_left _ _) h
  have hG : Real.Gamma (x + 1) < F q x := lt_of_le_of_lt (le_max_right _ _) h
  have hlog : Real.log (Real.Gamma (x + 1)) < Real.log (F q x) :=
    Real.log_lt_log (gamma_succ_pos hx) hG
  have hk := F_key hq hq1 hx
  nlinarith

/-- **Prop. 1.3, lower half.** -/
theorem min_le_F {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) :
    min (T x) (Real.Gamma (x + 1)) ≤ F q x := by
  by_contra h
  push_neg at h
  have hT : F q x < T x := lt_of_lt_of_le h (min_le_left _ _)
  have hG : F q x < Real.Gamma (x + 1) := lt_of_lt_of_le h (min_le_right _ _)
  have hlog : Real.log (F q x) < Real.log (Real.Gamma (x + 1)) :=
    Real.log_lt_log (F_pos hq hq1 hx) hG
  have hk := F_key hq hq1 hx
  nlinarith

/-- **Prop. 1.3.**  `𝔉_q` lies between the triangular numbers and the factorial. -/
theorem F_sandwich {q x : ℝ} (hq : 0 < q) (hq1 : q < 1) (hx : -1 < x) :
    min (T x) (Real.Gamma (x + 1)) ≤ F q x ∧ F q x ≤ max (T x) (Real.Gamma (x + 1)) :=
  ⟨min_le_F hq hq1 hx, F_le_max hq hq1 hx⟩

/-! ## 5. The rank-invariant set `{x > 0 : Γ(x+1) = T(x)} = {1,3}` (Prop. 1.4) -/

/-- A strictly convex function attains no value three times. -/
theorem StrictConvexOn.not_eq_three {s : Set ℝ} {g : ℝ → ℝ} (hg : StrictConvexOn ℝ s g)
    {x y z c : ℝ} (hx : x ∈ s) (hz : z ∈ s) (hxy : x < y) (hyz : y < z)
    (h1 : g x = c) (h2 : g y = c) (h3 : g z = c) : False := by
  have hzx : (0:ℝ) < z - x := by linarith
  have ha : (0:ℝ) < (z - y) / (z - x) := div_pos (by linarith) hzx
  have hb : (0:ℝ) < (y - x) / (z - x) := div_pos (by linarith) hzx
  have hab : (z - y) / (z - x) + (y - x) / (z - x) = 1 := by
    field_simp; ring
  have hy : ((z - y) / (z - x)) • x + ((y - x) / (z - x)) • z = y := by
    simp only [smul_eq_mul]
    field_simp
    ring
  have key := hg.2 hx hz (by intro h; exact absurd h (by intro he; rw [he] at hxy; linarith))
    ha hb hab
  rw [hy, h1, h3, h2] at key
  simp only [smul_eq_mul] at key
  have hcc : (z - y) / (z - x) * c + (y - x) / (z - x) * c = c := by
    rw [← add_mul, hab, one_mul]
  linarith

/-- `φ(x) = log Γ(x+1) − log x − log(x+1)`. -/
noncomputable def φ (x : ℝ) : ℝ :=
  Real.log (Real.Gamma (x + 1)) - Real.log x - Real.log (x + 1)

/-- `φ` is **strictly** convex on `(0,∞)`: `log ∘ Γ(·+1)` is convex (Mathlib
`Real.convexOn_log_Gamma`) and `−log` is strictly concave-negated. -/
theorem strictConvexOn_φ : StrictConvexOn ℝ (Ioi 0) φ := by
  have hA : ConvexOn ℝ (Ioi 0) (fun x : ℝ => Real.log (Real.Gamma (x + 1))) := by
    refine ⟨convex_Ioi 0, ?_⟩
    intro x hx y hy a b ha hb hab
    have hx1 : x + 1 ∈ Ioi (0:ℝ) := by simp only [mem_Ioi] at hx ⊢; linarith
    have hy1 : y + 1 ∈ Ioi (0:ℝ) := by simp only [mem_Ioi] at hy ⊢; linarith
    have key := Real.convexOn_log_Gamma.2 hx1 hy1 ha hb hab
    simp only [Function.comp_apply, smul_eq_mul] at key ⊢
    have hcomb : a * (x + 1) + b * (y + 1) = a * x + b * y + 1 := by
      linear_combination hab
    rwa [hcomb] at key
  have hC : ConvexOn ℝ (Ioi 0) (fun x : ℝ => -Real.log (x + 1)) := by
    refine ⟨convex_Ioi 0, ?_⟩
    intro x hx y hy a b ha hb hab
    have hx1 : x + 1 ∈ Ioi (0:ℝ) := by simp only [mem_Ioi] at hx ⊢; linarith
    have hy1 : y + 1 ∈ Ioi (0:ℝ) := by simp only [mem_Ioi] at hy ⊢; linarith
    have key := strictConcaveOn_log_Ioi.concaveOn.2 hx1 hy1 ha hb hab
    simp only [smul_eq_mul] at key ⊢
    have hcomb : a * (x + 1) + b * (y + 1) = a * x + b * y + 1 := by
      linear_combination hab
    rw [hcomb] at key
    linarith
  have hB : StrictConvexOn ℝ (Ioi 0) (fun x : ℝ => -Real.log x) := by
    refine ⟨convex_Ioi 0, ?_⟩
    intro x hx y hy hxy a b ha hb hab
    have key := strictConcaveOn_log_Ioi.2 hx hy hxy ha hb hab
    simp only [smul_eq_mul] at key ⊢
    linarith
  have heq : φ = fun x : ℝ =>
      (Real.log (Real.Gamma (x + 1)) + -Real.log x) + -Real.log (x + 1) := by
    funext x; simp only [φ]; ring
  rw [heq]
  exact (hA.add_strictConvexOn hB).add_convexOn hC

theorem φ_eq_iff {x : ℝ} (hx : 0 < x) :
    φ x = -Real.log 2 ↔ Real.Gamma (x + 1) = x * (x + 1) / 2 := by
  have hG : 0 < Real.Gamma (x + 1) := gamma_succ_pos (by linarith)
  have hT : 0 < x * (x + 1) / 2 := by nlinarith
  have hsplit : Real.log (x * (x + 1) / 2)
      = Real.log x + Real.log (x + 1) - Real.log 2 := by
    rw [Real.log_div (by nlinarith) (by norm_num),
      Real.log_mul (ne_of_gt hx) (by linarith)]
  constructor
  · intro h
    refine Real.log_injOn_pos (mem_Ioi.2 hG) (mem_Ioi.2 hT) ?_
    simp only [φ] at h
    rw [hsplit]; linarith
  · intro h
    simp only [φ, h, hsplit]
    ring

theorem φ_one : φ 1 = -Real.log 2 :=
  (φ_eq_iff (by norm_num)).2 (by norm_num [Real.Gamma_two])

theorem φ_three : φ 3 = -Real.log 2 :=
  (φ_eq_iff (by norm_num)).2 (by norm_num [Gamma_four])

/-- **Prop. 1.4 (rank-invariant set).**  For `x > 0`, `Γ(x+1) = x(x+1)/2` iff `x ∈ {1,3}`. -/
theorem invariant_set {x : ℝ} (hx : 0 < x) :
    Real.Gamma (x + 1) = x * (x + 1) / 2 ↔ x = 1 ∨ x = 3 := by
  constructor
  · intro h
    by_contra hc
    push_neg at hc
    obtain ⟨hne1, hne3⟩ := hc
    have hφx : φ x = -Real.log 2 := (φ_eq_iff hx).2 h
    have m1 : (1:ℝ) ∈ Ioi (0:ℝ) := by norm_num
    have m3 : (3:ℝ) ∈ Ioi (0:ℝ) := by norm_num
    have mx : x ∈ Ioi (0:ℝ) := mem_Ioi.2 hx
    rcases lt_trichotomy x 1 with hlt | heq | hgt
    · exact StrictConvexOn.not_eq_three strictConvexOn_φ mx m3 hlt (by norm_num) hφx φ_one φ_three
    · exact hne1 heq
    · rcases lt_trichotomy x 3 with hlt3 | heq3 | hgt3
      · exact StrictConvexOn.not_eq_three strictConvexOn_φ m1 m3 hgt hlt3 φ_one hφx φ_three
      · exact hne3 heq3
      · exact StrictConvexOn.not_eq_three strictConvexOn_φ m1 mx (by norm_num) hgt3
          φ_one φ_three hφx
  · rintro (rfl | rfl)
    · norm_num [Real.Gamma_two]
    · norm_num [Gamma_four]


/-! ## 6. Proposition G: order-1 (`Φ_q`-)convexity does **not** select -/

/-- The generator coordinate `f_q(x) = (1-q)·x(x-1)/2 + q·log Γ(x)` (Definition 0.3). -/
noncomputable def fgen (q x : ℝ) : ℝ :=
  (1 - q) * (x * (x - 1) / 2) + q * Real.log (Real.Gamma x)

/-- The `1`-periodic wobble `p_ε(x) = ε(cos 2πx − 1)`, vanishing at every integer. -/
noncomputable def wob (ε x : ℝ) : ℝ := ε * (Real.cos (2 * π * x) - 1)

/-- The impostor `F_ε = f_q + p_ε` of Proposition G. -/
noncomputable def Fimp (q ε x : ℝ) : ℝ := fgen q x + wob ε x

/-- The non-`Γ` part of `F_ε`, convex by its second derivative. -/
noncomputable def gpart (q ε x : ℝ) : ℝ :=
  (1 - q) * (x * (x - 1) / 2) + ε * (Real.cos (2 * π * x) - 1)

noncomputable def gpart' (q ε x : ℝ) : ℝ :=
  (1 - q) * (x - 1 / 2) - ε * (2 * π) * Real.sin (2 * π * x)

noncomputable def gpart'' (q ε x : ℝ) : ℝ :=
  (1 - q) - ε * (2 * π) ^ 2 * Real.cos (2 * π * x)

theorem hasDerivAt_lin (x : ℝ) : HasDerivAt (fun y : ℝ => 2 * π * y) (2 * π) x := by
  simpa using (hasDerivAt_id x).const_mul (2 * π)

theorem hasDerivAt_gpart (q ε x : ℝ) : HasDerivAt (gpart q ε) (gpart' q ε x) x := by
  have hpoly : HasDerivAt (fun y : ℝ => (1 - q) * (y * (y - 1) / 2))
      ((1 - q) * (x - 1 / 2)) x := by
    have h2 : HasDerivAt (fun y : ℝ => y * (y - 1) / 2) ((1 * (x - 1) + x * 1) / 2) x :=
      ((hasDerivAt_id x).mul ((hasDerivAt_id x).sub_const 1)).div_const 2
    have h1 : HasDerivAt (fun y : ℝ => y * (y - 1) / 2) (x - 1 / 2) x := by
      convert h2 using 1; ring
    exact h1.const_mul (1 - q)
  have hcos : HasDerivAt (fun y : ℝ => Real.cos (2 * π * y))
      (-Real.sin (2 * π * x) * (2 * π)) x :=
    (Real.hasDerivAt_cos (2 * π * x)).comp x (hasDerivAt_lin x)
  have h := hpoly.add ((hcos.sub_const 1).const_mul ε)
  have hval : gpart' q ε x
      = (1 - q) * (x - 1 / 2) + ε * (-Real.sin (2 * π * x) * (2 * π)) := by
    rw [gpart']; ring
  rw [hval]
  exact h

theorem hasDerivAt_gpart' (q ε x : ℝ) : HasDerivAt (gpart' q ε) (gpart'' q ε x) x := by
  have hpoly : HasDerivAt (fun y : ℝ => (1 - q) * (y - 1 / 2)) (1 - q) x := by
    have h1 : HasDerivAt (fun y : ℝ => y - 1 / 2) 1 x := (hasDerivAt_id x).sub_const (1 / 2)
    have h := h1.const_mul (1 - q)
    rw [mul_one] at h
    exact h
  have hsin : HasDerivAt (fun y : ℝ => Real.sin (2 * π * y))
      (Real.cos (2 * π * x) * (2 * π)) x :=
    (Real.hasDerivAt_sin (2 * π * x)).comp x (hasDerivAt_lin x)
  have h := hpoly.sub (hsin.const_mul (ε * (2 * π)))
  have hval : gpart'' q ε x
      = (1 - q) - ε * (2 * π) * (Real.cos (2 * π * x) * (2 * π)) := by
    rw [gpart'']; ring
  rw [hval]
  exact h

theorem deriv_gpart (q ε : ℝ) : deriv (gpart q ε) = gpart' q ε :=
  funext fun x => (hasDerivAt_gpart q ε x).deriv

/-- `g'' = (1-q) − 4π²ε cos 2πx ≥ (1-q) − 4π²ε ≥ 0` on the admissible window. -/
theorem gpart_convexOn {q ε : ℝ} (hε : 0 ≤ ε) (hw : ε ≤ (1 - q) / (4 * π ^ 2)) :
    ConvexOn ℝ univ (gpart q ε) := by
  have hπ : (0:ℝ) < π := Real.pi_pos
  refine convexOn_univ_of_deriv2_nonneg
    (fun x => (hasDerivAt_gpart q ε x).differentiableAt) ?_ ?_
  · rw [deriv_gpart]
    exact fun x => (hasDerivAt_gpart' q ε x).differentiableAt
  · intro x
    have h2 : (deriv^[2] (gpart q ε)) x = gpart'' q ε x := by
      simp only [Function.iterate_succ, Function.iterate_zero, Function.comp_apply, id_eq]
      rw [deriv_gpart]
      exact (hasDerivAt_gpart' q ε x).deriv
    rw [h2, gpart'']
    have hc : Real.cos (2 * π * x) ≤ 1 := Real.cos_le_one _
    have hcoef : (0:ℝ) ≤ ε * (2 * π) ^ 2 := by positivity
    have hbound : ε * (2 * π) ^ 2 ≤ 1 - q := by
      have h4 : (0:ℝ) < 4 * π ^ 2 := by positivity
      have h5 : ε * (4 * π ^ 2) ≤ 1 - q := (le_div_iff₀ h4).1 hw
      have h6 : ε * (2 * π) ^ 2 = ε * (4 * π ^ 2) := by ring
      linarith
    nlinarith [mul_le_mul_of_nonneg_left hc hcoef]

/-- **Prop. G(3).**  `F_ε` is convex on `(0,∞)` for `0 ≤ ε ≤ (1-q)/4π²`. -/
theorem Fimp_convexOn {q ε : ℝ} (hq : 0 ≤ q) (hε : 0 ≤ ε)
    (hw : ε ≤ (1 - q) / (4 * π ^ 2)) : ConvexOn ℝ (Ioi 0) (Fimp q ε) := by
  have hΓ : ConvexOn ℝ (Ioi 0) (fun x : ℝ => q * Real.log (Real.Gamma x)) := by
    simpa [Function.comp, smul_eq_mul] using (Real.convexOn_log_Gamma.smul hq)
  have hg : ConvexOn ℝ (Ioi 0) (gpart q ε) :=
    (gpart_convexOn hε hw).subset (subset_univ _) (convex_Ioi 0)
  have heq : Fimp q ε = fun x : ℝ => q * Real.log (Real.Gamma x) + gpart q ε x := by
    funext x; simp only [Fimp, fgen, wob, gpart]; ring
  rw [heq]
  exact hΓ.add hg

/-- **Prop. G(1), Krull's equation.**  `F_ε(x+1) − F_ε(x) = Φ_q(x)` for `x > 0`. -/
theorem Fimp_succ_sub {q ε x : ℝ} (hx : 0 < x) :
    Fimp q ε (x + 1) - Fimp q ε x = Φ q x := by
  have hΓ : 0 < Real.Gamma x := Real.Gamma_pos_of_pos hx
  have hg : Real.Gamma (x + 1) = x * Real.Gamma x := Real.Gamma_add_one (ne_of_gt hx)
  have hlog : Real.log (Real.Gamma (x + 1)) = Real.log x + Real.log (Real.Gamma x) := by
    rw [hg, Real.log_mul (ne_of_gt hx) (ne_of_gt hΓ)]
  have hcos : Real.cos (2 * π * (x + 1)) = Real.cos (2 * π * x) := by
    have : 2 * π * (x + 1) = 2 * π * x + 2 * π := by ring
    rw [this, Real.cos_add_two_pi]
  simp only [Fimp, fgen, wob, Φ, hlog, hcos]
  ring

/-- **Prop. G(1), normalization.**  `F_ε(1) = 0`. -/
theorem Fimp_one {q ε : ℝ} : Fimp q ε 1 = 0 := by
  have hcos : Real.cos (2 * π * 1) = 1 := by rw [mul_one]; exact Real.cos_two_pi
  simp only [Fimp, fgen, wob, hcos]
  norm_num [Real.Gamma_one]

/-- **Prop. G(5).**  `F_ε ≠ f_q` for `ε ≠ 0`: they differ at `x = 1/2`, where `p_ε = −2ε`. -/
theorem Fimp_ne {q ε : ℝ} (hε : ε ≠ 0) : Fimp q ε ≠ fgen q := by
  intro h
  have h2 := congrFun h (1 / 2 : ℝ)
  have hcos : Real.cos (2 * π * (1 / 2)) = -1 := by
    have : 2 * π * (1 / 2) = π := by ring
    rw [this]; exact Real.cos_pi
  simp only [Fimp, wob, hcos] at h2
  have : ε * (-1 - 1) = 0 := by linarith
  exact hε (by linarith)


/-! ## 7. The abstract Krull-uniqueness argument (Prop. H.3, `C²` form)

The three lemmas below are pure statements about real functions, with `U` in the role of
`u''` (the second derivative of the particular solution), `P` in the role of `p'' = (v-u)''`
(the second derivative of the periodic defect) and `U + P` in the role of `v''`.  No Gamma
function, no `Φ_q`: this is the *argument*, isolated. -/

section AbstractKrull

/-- **H.3(a′).**  A `1`-periodic `P` plus a `U` that strictly decreases across one period
cannot be nondecreasing on that period: `2`-convexity on an interval of length `1` is
impossible. -/
theorem not_monotoneOn_of_periodic_add {P U : ℝ → ℝ} (hP : Function.Periodic P 1) {c : ℝ}
    (hU : U (c + 1) < U c) (hV : MonotoneOn (fun z => U z + P z) (Icc c (c + 1))) : False := by
  have hc : c ≤ c + 1 := by linarith
  have h := hV (left_mem_Icc.2 hc) (right_mem_Icc.2 hc) hc
  simp only at h
  rw [hP c] at h
  linarith

/-- **H.3(b′), one-sided form.** -/
theorem sub_le_of_antitoneOn {P U : ℝ → ℝ} (hP : Function.Periodic P 1) {T x y : ℝ}
    (hU : AntitoneOn U (Icc T (T + 1)))
    (hV : AntitoneOn (fun z => U z + P z) (Icc T (T + 1)))
    (hx : x ∈ Icc T (T + 1)) (hy : y ∈ Icc T (T + 1)) (hxy : x ≤ y) :
    |P x - P y| ≤ U T - U (T + 1) := by
  have hc : T ≤ T + 1 := by linarith
  have hTm : T ∈ Icc T (T + 1) := left_mem_Icc.2 hc
  have hT1m : T + 1 ∈ Icc T (T + 1) := right_mem_Icc.2 hc
  have hUx : U x ≤ U T := hU hTm hx hx.1
  have hUy : U (T + 1) ≤ U y := hU hy hT1m hy.2
  have hUyx : U y ≤ U x := hU hx hy hxy
  -- `P y - P x ≤ U x - U y ≤ U T - U (T+1)`
  have h1 : P y - P x ≤ U T - U (T + 1) := by
    have := hV hx hy hxy
    simp only at this
    linarith
  -- `P x - P y = (P x - P T) + (P (T+1) - P y) ≤ (U T - U x) + (U y - U (T+1))`
  have h2 : P x - P y ≤ U T - U (T + 1) := by
    have hA := hV hTm hx hx.1
    have hB := hV hy hT1m hy.2
    have hPT : P (T + 1) = P T := hP T
    simp only at hA hB
    linarith
  rw [abs_le]
  constructor <;> linarith

/-- **H.3(b′).**  Oscillation bound on a full period, both orders. -/
theorem abs_sub_le_of_antitoneOn {P U : ℝ → ℝ} (hP : Function.Periodic P 1) {T x y : ℝ}
    (hU : AntitoneOn U (Icc T (T + 1)))
    (hV : AntitoneOn (fun z => U z + P z) (Icc T (T + 1)))
    (hx : x ∈ Icc T (T + 1)) (hy : y ∈ Icc T (T + 1)) :
    |P x - P y| ≤ U T - U (T + 1) := by
  rcases le_total x y with h | h
  · exact sub_le_of_antitoneOn hP hU hV hx hy h
  · rw [abs_sub_comm]
    exact sub_le_of_antitoneOn hP hU hV hy hx h

/-- Every real is congruent mod `1` to a point of `[T, T+1]`. -/
theorem exists_mem_Icc_periodic {P : ℝ → ℝ} (hP : Function.Periodic P 1) (T a : ℝ) :
    ∃ z ∈ Icc T (T + 1), P z = P a := by
  refine ⟨a + (⌈T - a⌉ : ℤ), ⟨?_, ?_⟩, ?_⟩
  · have := Int.le_ceil (T - a); linarith
  · have := Int.ceil_lt_add_one (T - a); linarith
  · have h := (hP.int_mul ⌈T - a⌉) a
    rw [mul_one] at h
    exact h

/-- **The abstract argument, Prop. H.3(c′).**  If the periodic defect's second derivative
`P` sits on top of a `U` that is strictly decreasing on every period beyond `B`, whose
period decrement `U T − U(T+1)` tends to `0`, and if `U + P` is eventually monotone, then
`P` is constant. -/
theorem krull_defect_const {P U : ℝ → ℝ} {B : ℝ}
    (hP : Function.Periodic P 1)
    (hUanti : ∀ T, B ≤ T → StrictAntiOn U (Icc T (T + 1)))
    (hUlim : Filter.Tendsto (fun T => U T - U (T + 1)) Filter.atTop (nhds 0))
    (hV : ∃ C, MonotoneOn (fun z => U z + P z) (Ici C) ∨
               AntitoneOn (fun z => U z + P z) (Ici C)) :
    ∀ a b, P a = P b := by
  obtain ⟨C, hmono | hanti⟩ := hV
  · -- eventual `2`-convexity is impossible outright
    exact absurd hmono (fun hm => by
      set c := max B C with hc
      have hsub : Icc c (c + 1) ⊆ Ici C := by
        intro z hz
        exact mem_Ici.2 (le_trans (le_max_right B C) hz.1)
      have hU := hUanti c (le_max_left B C)
      have hlt : U (c + 1) < U c :=
        hU (left_mem_Icc.2 (by linarith)) (right_mem_Icc.2 (by linarith)) (by linarith)
      exact not_monotoneOn_of_periodic_add hP hlt (hm.mono hsub))
  · intro a b
    have key : ∀ T, max B C ≤ T → |P a - P b| ≤ U T - U (T + 1) := by
      intro T hT
      have hBT : B ≤ T := le_trans (le_max_left B C) hT
      have hCT : C ≤ T := le_trans (le_max_right B C) hT
      have hsub : Icc T (T + 1) ⊆ Ici C := fun z hz => mem_Ici.2 (le_trans hCT hz.1)
      obtain ⟨za, hza, hPa⟩ := exists_mem_Icc_periodic hP T a
      obtain ⟨zb, hzb, hPb⟩ := exists_mem_Icc_periodic hP T b
      rw [← hPa, ← hPb]
      exact abs_sub_le_of_antitoneOn hP (hUanti T hBT).antitoneOn (hanti.mono hsub) hza hzb
    have hnonneg : |P a - P b| ≤ 0 := by
      refine ge_of_tendsto hUlim ?_
      filter_upwards [Filter.eventually_ge_atTop (max B C)] with T hT using key T hT
    have : P a - P b = 0 := by
      have := abs_nonneg (P a - P b)
      have h0 : |P a - P b| = 0 := le_antisymm hnonneg this
      exact abs_eq_zero.1 h0
    linarith

/-- A `1`-periodic function has `1`-periodic derivative. -/
theorem periodic_deriv {p : ℝ → ℝ} (hp : Function.Periodic p 1) :
    Function.Periodic (deriv p) 1 := by
  intro x
  have hfun : (fun y : ℝ => p (y + 1)) = p := funext hp
  have h := deriv_comp_add_const (f := p) (a := (1:ℝ)) (x := x)
  rw [hfun] at h
  exact h.symm

/-- From `p'' ≡ const`, `p` `1`-periodic and `p 1 = 0` to `p ≡ 0`. -/
theorem eq_zero_of_deriv2_const {p : ℝ → ℝ} (hd : Differentiable ℝ p)
    (hd2 : Differentiable ℝ (deriv p)) (hp : Function.Periodic p 1)
    (hconst : ∀ x y, deriv (deriv p) x = deriv (deriv p) y) (h1 : p 1 = 0) :
    ∀ x, p x = 0 := by
  set c := deriv (deriv p) 0 with hcdef
  have hc : ∀ x, deriv (deriv p) x = c := fun x => hconst x 0
  -- `deriv p x = deriv p 0 + c * x`
  have hlin : ∀ x, deriv p x = deriv p 0 + c * x := by
    have hg : ∀ x : ℝ, deriv (fun y : ℝ => deriv p y - c * y) x = 0 := by
      intro x
      have h : HasDerivAt (fun y : ℝ => deriv p y - c * y) (deriv (deriv p) x - c * 1) x :=
        (hd2 x).hasDerivAt.sub ((hasDerivAt_id x).const_mul c)
      rw [h.deriv, hc x]
      ring
    have hgd : Differentiable ℝ (fun y : ℝ => deriv p y - c * y) :=
      fun x => (hd2 x).sub ((differentiable_id x).const_mul c)
    have := is_const_of_deriv_eq_zero hgd hg
    intro x
    have hx := this x 0
    simp only [mul_zero, sub_zero] at hx
    linarith
  -- periodicity of `deriv p` forces `c = 0`
  have hc0 : c = 0 := by
    have hper := periodic_deriv hp 0
    rw [zero_add] at hper
    have := hlin 1
    rw [hper] at this
    linarith
  -- so `deriv p` is constant, `p` is affine, and periodicity forces the slope to vanish
  set k := deriv p 0 with hkdef
  have hderiv : ∀ x, deriv p x = k := by
    intro x; rw [hlin x, hc0]; ring
  have haff : ∀ x, p x = p 0 + k * x := by
    have hg : ∀ x : ℝ, deriv (fun y : ℝ => p y - k * y) x = 0 := by
      intro x
      have h : HasDerivAt (fun y : ℝ => p y - k * y) (deriv p x - k * 1) x :=
        (hd x).hasDerivAt.sub ((hasDerivAt_id x).const_mul k)
      rw [h.deriv, hderiv x]
      ring
    have hgd : Differentiable ℝ (fun y : ℝ => p y - k * y) :=
      fun x => (hd x).sub ((differentiable_id x).const_mul k)
    have := is_const_of_deriv_eq_zero hgd hg
    intro x
    have hx := this x 0
    simp only [mul_zero, sub_zero] at hx
    linarith
  have hk0 : k = 0 := by
    have hper := hp 0
    rw [zero_add] at hper
    have := haff 1
    rw [hper] at this
    linarith
  have hp0 : p 0 = 0 := by
    have hper := hp 0
    rw [zero_add] at hper
    rw [← hper]; exact h1
  intro x
  rw [haff x, hk0, hp0]
  ring

/-- **Prop. H.3(c′), abstract form — the Krull-uniqueness argument, certified.**

`u` is the particular solution of Krull's equation, `p` the `1`-periodic defect of a second
solution `v = u + p`.  If `u''` is strictly decreasing on every unit interval beyond `B`
with period decrement `u''(T) − u''(T+1) → 0`, and `v''` is eventually monotone (i.e. `v` is
eventually `2`-convex **or** eventually `2`-concave), then `p ≡ 0`, i.e. `v = u`. -/
theorem krull_unique {u p : ℝ → ℝ} {B : ℝ}
    (hu : Differentiable ℝ u) (hu' : Differentiable ℝ (deriv u))
    (hpd : Differentiable ℝ p) (hpd' : Differentiable ℝ (deriv p))
    (hper : Function.Periodic p 1) (hp1 : p 1 = 0)
    (hUanti : ∀ T, B ≤ T → StrictAntiOn (deriv (deriv u)) (Icc T (T + 1)))
    (hUlim : Filter.Tendsto (fun T => deriv (deriv u) T - deriv (deriv u) (T + 1))
      Filter.atTop (nhds 0))
    (hV : ∃ C, MonotoneOn (deriv (deriv (fun z => u z + p z))) (Ici C) ∨
               AntitoneOn (deriv (deriv (fun z => u z + p z))) (Ici C)) :
    ∀ x, p x = 0 := by
  have h1 : deriv (fun z => u z + p z) = fun z => deriv u z + deriv p z :=
    funext fun x => deriv_add (hu x) (hpd x)
  have h2 : deriv (deriv (fun z => u z + p z)) = fun z => deriv (deriv u) z + deriv (deriv p) z := by
    rw [h1]
    exact funext fun x => deriv_add (hu' x) (hpd' x)
  rw [h2] at hV
  have hPper : Function.Periodic (deriv (deriv p)) 1 := periodic_deriv (periodic_deriv hper)
  have hconst := krull_defect_const hPper hUanti hUlim hV
  exact eq_zero_of_deriv2_const hpd hpd' hper hconst hp1

/-! ### Non-vacuity of the hypothesis bundle

`krull_unique` would be worthless if its hypotheses were contradictory.  They are not:
`u(x) = e^{-x}` has `u'' = e^{-x}` strictly decreasing with period decrement
`e^{-T} - e^{-(T+1)} → 0`, and `p ≡ 0` satisfies the rest. -/

noncomputable def uwit : ℝ → ℝ := fun x => Real.exp (-x)

theorem hasDerivAt_uwit (x : ℝ) : HasDerivAt uwit (-Real.exp (-x)) x := by
  change HasDerivAt (fun y : ℝ => Real.exp (-y)) (-Real.exp (-x)) x
  have h : HasDerivAt (fun y : ℝ => Real.exp (-y)) (Real.exp (-x) * -1) x :=
    (Real.hasDerivAt_exp (-x)).comp x ((hasDerivAt_id x).neg)
  have hv : (-Real.exp (-x)) = Real.exp (-x) * -1 := by ring
  rw [hv]
  exact h

theorem deriv_uwit : deriv uwit = fun x => -Real.exp (-x) :=
  funext fun x => (hasDerivAt_uwit x).deriv

theorem hasDerivAt_neg_exp (x : ℝ) :
    HasDerivAt (fun y : ℝ => -Real.exp (-y)) (Real.exp (-x)) x := by
  have h : HasDerivAt (fun y : ℝ => Real.exp (-y)) (Real.exp (-x) * -1) x :=
    (Real.hasDerivAt_exp (-x)).comp x ((hasDerivAt_id x).neg)
  have h2 : HasDerivAt (fun y : ℝ => -(Real.exp (-y))) (-(Real.exp (-x) * -1)) x := h.neg
  have hv : Real.exp (-x) = -(Real.exp (-x) * -1) := by ring
  rw [hv]
  exact h2

theorem deriv2_uwit : deriv (deriv uwit) = fun x => Real.exp (-x) := by
  rw [deriv_uwit]
  exact funext fun x => (hasDerivAt_neg_exp x).deriv

/-- **The hypothesis bundle of `krull_unique` is satisfiable.** -/
theorem krull_unique_hypotheses_satisfiable :
    ∃ (u p : ℝ → ℝ) (B : ℝ),
      Differentiable ℝ u ∧ Differentiable ℝ (deriv u) ∧
      Differentiable ℝ p ∧ Differentiable ℝ (deriv p) ∧
      Function.Periodic p 1 ∧ p 1 = 0 ∧
      (∀ T, B ≤ T → StrictAntiOn (deriv (deriv u)) (Icc T (T + 1))) ∧
      Filter.Tendsto (fun T => deriv (deriv u) T - deriv (deriv u) (T + 1))
        Filter.atTop (nhds 0) ∧
      (∃ C, MonotoneOn (deriv (deriv (fun z => u z + p z))) (Ici C) ∨
            AntitoneOn (deriv (deriv (fun z => u z + p z))) (Ici C)) := by
  refine ⟨uwit, fun _ => 0, 0, fun x => (hasDerivAt_uwit x).differentiableAt, ?_,
    fun x => (differentiable_const (0:ℝ)) x, ?_, fun _ => rfl, rfl, ?_, ?_, ?_⟩
  · rw [deriv_uwit]; exact fun x => (hasDerivAt_neg_exp x).differentiableAt
  · simp only [deriv_const']; exact fun x => (differentiable_const (0:ℝ)) x
  · intro T _ x _ y _ hxy
    rw [deriv2_uwit]
    exact Real.exp_lt_exp.2 (by linarith)
  · rw [deriv2_uwit]
    have h1 : Filter.Tendsto (fun T : ℝ => Real.exp (-T)) Filter.atTop (nhds 0) :=
      Real.tendsto_exp_neg_atTop_nhds_zero
    have h2 : Filter.Tendsto (fun T : ℝ => Real.exp (-(T + 1))) Filter.atTop (nhds 0) :=
      h1.comp (Filter.tendsto_atTop_add_const_right _ 1 Filter.tendsto_id)
    simpa using h1.sub h2
  · refine ⟨0, Or.inr ?_⟩
    have hfun : (fun z : ℝ => uwit z + 0) = uwit := funext fun z => add_zero _
    rw [hfun, deriv2_uwit]
    intro x _ y _ hxy
    exact (Real.exp_le_exp.2 (by linarith))


end AbstractKrull

end Hyperops
