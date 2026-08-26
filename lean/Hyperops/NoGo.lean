/-
# Theorem 1 of `theorems/no_go.md`: multiplication is stationary

The two tangent forms of hypothesis (T) are

  `L u a b = a * b * (u a + u b - u (a * b))`   (left / addition-strip tangent)
  `R v a b = b * v a - v (a * b)`               (right / multiplication-strip tangent)

on `(0,∞)²`.  The main result `tangent_vanishes` (Theorem 1, §3) says that if
`λ · L_u = μ · R_v` pointwise on `(0,∞)²` then *both sides vanish identically*.  The proof
is pure substitution and case analysis: **no regularity assumption on `u` or `v` is used**,
and nothing relates the left and right paths.

Also formalized: Lemma 2.5(1) and the equational half of Lemma 2.5(2) (kernels of the
tangent maps), Lemma 2.4's gauge invariance `L_{u + C ln} = L_u`, `R_{v + D·id} = R_v`,
and the continuous case of the logarithmic Cauchy equation.
-/
import Mathlib

namespace Hyperops

open Real

/-- Left (addition-strip) tangent form: `L u a b = ab · (u a + u b - u (ab))`. -/
def L (u : ℝ → ℝ) (a b : ℝ) : ℝ := a * b * (u a + u b - u (a * b))

/-- Right (multiplication-strip) tangent form: `R v a b = b · v a - v (ab)`. -/
def R (v : ℝ → ℝ) (a b : ℝ) : ℝ := b * v a - v (a * b)

/-! ### Basic evaluations used by the substitution argument -/

@[simp] theorem L_apply_one_right (u : ℝ → ℝ) (a : ℝ) : L u a 1 = a * u 1 := by
  simp [L]

@[simp] theorem R_apply_one_right (v : ℝ → ℝ) (a : ℝ) : R v a 1 = 0 := by
  simp [R]

@[simp] theorem L_apply_one_left (u : ℝ → ℝ) (b : ℝ) : L u 1 b = b * u 1 := by
  simp [L]

@[simp] theorem R_apply_one_left (v : ℝ → ℝ) (b : ℝ) : R v 1 b = b * v 1 - v b := by
  simp [R]

/-! ### N1 — Theorem 1 (stationarity at multiplication) -/

/-- **Theorem 1 (§3 of `theorems/no_go.md`).**  If the two one-sided tangents agree up to
the clock speeds `λ, μ` — i.e. `λ · L_u = μ · R_v` pointwise on `(0,∞)²` — then both
scaled tangents vanish identically.  Pure algebra: no regularity on `u`, `v`. -/
theorem tangent_vanishes (u v : ℝ → ℝ) (lam mu : ℝ)
    (h : ∀ a b : ℝ, 0 < a → 0 < b → lam * L u a b = mu * R v a b) :
    ∀ a b : ℝ, 0 < a → 0 < b → lam * L u a b = 0 ∧ mu * R v a b = 0 := by
  -- Step 1 (`b = 1`): `L u a 1 = a · u 1` and `R v a 1 = 0`, so `λ · u 1 = 0`.
  have step1 : lam * u 1 = 0 := by
    have h2 := h 2 1 (by norm_num) (by norm_num)
    rw [L_apply_one_right, R_apply_one_right] at h2
    -- `lam * (2 * u 1) = mu * 0`
    linarith [h2]
  -- Step 2 (`a = 1`): `L u 1 b = b · u 1 = 0`, so `μ · (b · v 1 - v b) = 0` for `b > 0`.
  have step2 : ∀ b : ℝ, 0 < b → mu * (b * v 1 - v b) = 0 := by
    intro b hb
    have hb1 := h 1 b (by norm_num) hb
    rw [L_apply_one_left, R_apply_one_left] at hb1
    have : lam * (b * u 1) = 0 := by
      have : lam * (b * u 1) = b * (lam * u 1) := by ring
      rw [this, step1, mul_zero]
    linarith [hb1, this]
  intro a b ha hb
  by_cases hmu : mu = 0
  · -- `μ = 0` kills the right-hand side, and then `h` kills the left-hand side.
    have hR : mu * R v a b = 0 := by rw [hmu, zero_mul]
    exact ⟨(h a b ha hb).trans hR, hR⟩
  · -- `μ ≠ 0` forces `v b = b · v 1`, i.e. `v` is linear, hence `R v ≡ 0`.
    have hv : ∀ x : ℝ, 0 < x → v x = x * v 1 := by
      intro x hx
      have := step2 x hx
      have hx0 : x * v 1 - v x = 0 := by
        rcases mul_eq_zero.mp this with h' | h'
        · exact absurd h' hmu
        · exact h'
      linarith
    have hR : mu * R v a b = 0 := by
      have hab : (0 : ℝ) < a * b := mul_pos ha hb
      rw [R, hv a ha, hv (a * b) hab]
      ring
    exact ⟨(h a b ha hb).trans hR, hR⟩

/-! ### N2 — Lemma 2.5(1): the kernel of `v ↦ R_v` -/

/-- **Lemma 2.5(1).**  `R_v ≡ 0` on `(0,∞)²` iff `v` is linear on `(0,∞)`.
No regularity assumption on `v` is needed. -/
theorem R_eq_zero_iff (v : ℝ → ℝ) :
    (∀ a b : ℝ, 0 < a → 0 < b → R v a b = 0) ↔ ∃ D : ℝ, ∀ x : ℝ, 0 < x → v x = D * x := by
  constructor
  · intro hR
    refine ⟨v 1, fun x hx => ?_⟩
    have := hR 1 x (by norm_num) hx
    rw [R_apply_one_left] at this
    linarith
  · rintro ⟨D, hD⟩ a b ha hb
    rw [R, hD a ha, hD (a * b) (mul_pos ha hb)]
    ring

/-! ### N3 — Lemma 2.5(2), the equational half: the kernel of `u ↦ L_u` -/

/-- **Lemma 2.5(2), first half.**  `L_u ≡ 0` on `(0,∞)²` iff `u` satisfies the logarithmic
Cauchy equation `u (ab) = u a + u b` there.  (Because `ab ≠ 0` on `(0,∞)²`.) -/
theorem L_eq_zero_iff (u : ℝ → ℝ) :
    (∀ a b : ℝ, 0 < a → 0 < b → L u a b = 0)
      ↔ (∀ a b : ℝ, 0 < a → 0 < b → u (a * b) = u a + u b) := by
  constructor
  · intro hL a b ha hb
    have hab : a * b ≠ 0 := ne_of_gt (mul_pos ha hb)
    have := hL a b ha hb
    rw [L] at this
    rcases mul_eq_zero.mp this with h' | h'
    · exact absurd h' hab
    · linarith
  · intro hu a b ha hb
    rw [L, hu a b ha hb]
    ring

/-! ### N4 — Lemma 2.4: gauge invariance of the tangent maps -/

/-- **Lemma 2.4 (gauge invariance, left).**  Adding `C · ln` to `u` — the infinitesimal
generator-rescaling at the `t = 1` endpoint — does not change `L_u`. -/
theorem L_add_log (u : ℝ → ℝ) (C : ℝ) (a b : ℝ) (ha : 0 < a) (hb : 0 < b) :
    L (fun x => u x + C * Real.log x) a b = L u a b := by
  simp only [L]
  rw [Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
  ring

/-- **Lemma 2.4 (gauge invariance, right).**  Adding `D · id` to `v` — the infinitesimal
generator-rescaling at the `t = 0` endpoint — does not change `R_v`. -/
theorem R_add_id (v : ℝ → ℝ) (D : ℝ) (a b : ℝ) :
    R (fun x => v x + D * x) a b = R v a b := by
  simp only [R]; ring

/-- `L_{ln} ≡ 0`: `ln` is in the kernel of the left tangent map (Corollary 2.6). -/
theorem L_log (a b : ℝ) (ha : 0 < a) (hb : 0 < b) : L Real.log a b = 0 := by
  simp only [L]
  rw [Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
  ring

/-- `R_{id} ≡ 0`: `id` is in the kernel of the right tangent map (Corollary 2.6). -/
theorem R_id (a b : ℝ) : R (fun x => x) a b = 0 := by simp only [R]; ring

/-! ### N5 — Lemma 2.5(2), the regularity half: continuity forces `u = C · ln` -/

/-- **Cauchy's equation, continuous case.**  A continuous additive `w : ℝ → ℝ` is linear.
Obtained from Mathlib's `map_real_smul`: a continuous additive map between real vector
spaces is `ℝ`-linear. -/
theorem additive_continuous_linear (w : ℝ → ℝ) (hw : Continuous w)
    (hadd : ∀ s r : ℝ, w (s + r) = w s + w r) :
    ∀ s : ℝ, w s = s * w 1 := by
  have hw0 : w 0 = 0 := by
    have := hadd 0 0
    simp at this
    linarith
  let f : ℝ →+ ℝ := AddMonoidHom.mk' w (fun s r => hadd s r)
  have hfc : Continuous (f : ℝ → ℝ) := hw
  intro s
  have := map_real_smul f hfc s (1 : ℝ)
  simpa [f, smul_eq_mul] using this

/-- **Lemma 2.5(2), second half.**  If `u` is continuous on `(0,∞)` and satisfies the
logarithmic Cauchy equation there, then `u x = u e · ln x`; i.e. `ker (u ↦ L_u) = ℝ · ln`
under continuity.  (Without a regularity hypothesis this is false, by Hamel bases.) -/
theorem log_of_continuous (u : ℝ → ℝ) (hc : ContinuousOn u (Set.Ioi 0))
    (hu : ∀ a b : ℝ, 0 < a → 0 < b → u (a * b) = u a + u b) :
    ∀ x : ℝ, 0 < x → u x = u (Real.exp 1) * Real.log x := by
  set w : ℝ → ℝ := fun s => u (Real.exp s) with hwdef
  have hwc : Continuous w := by
    have : ContinuousOn (u ∘ Real.exp) Set.univ :=
      hc.comp Real.continuous_exp.continuousOn (fun s _ => Real.exp_pos s)
    exact continuousOn_univ.mp this
  have hwadd : ∀ s r : ℝ, w (s + r) = w s + w r := by
    intro s r
    simp only [hwdef, Real.exp_add]
    exact hu _ _ (Real.exp_pos s) (Real.exp_pos r)
  have hlin := additive_continuous_linear w hwc hwadd
  intro x hx
  have hxe : Real.exp (Real.log x) = x := Real.exp_log hx
  have := hlin (Real.log x)
  simp only [hwdef, hxe] at this
  rw [this]
  ring

/-- **Corollary 2.6 (left kernel under continuity).**  For `u` continuous on `(0,∞)`,
`L_u ≡ 0` iff `u` is a real multiple of `ln`. -/
theorem L_eq_zero_iff_log (u : ℝ → ℝ) (hc : ContinuousOn u (Set.Ioi 0)) :
    (∀ a b : ℝ, 0 < a → 0 < b → L u a b = 0)
      ↔ ∃ C : ℝ, ∀ x : ℝ, 0 < x → u x = C * Real.log x := by
  constructor
  · intro hL
    exact ⟨u (Real.exp 1), log_of_continuous u hc ((L_eq_zero_iff u).mp hL)⟩
  · rintro ⟨C, hC⟩
    refine (L_eq_zero_iff u).mpr (fun a b ha hb => ?_)
    rw [hC a ha, hC b hb, hC (a * b) (mul_pos ha hb),
      Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
    ring

end Hyperops
