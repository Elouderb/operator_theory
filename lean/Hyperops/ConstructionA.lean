/-
# Construction A: the Lambert-`W` closed forms

Machine-checked versions of `continuous_hyperoperation_framework_checkpoint.md`
§17 (inversion of `Φ_q`), §18 (`A_q`), §19–§21 (`M_q` and the hyperoperation recurrence),
§29 (neutral element `e_q`) and §37 (upper real fixed-point boundary `a₊(q)`).

Throughout `q ∈ (0,1)` and `α q = (1-q)/q > 0`, so that

  `Φ_q x = q · (α x + log x)`  and  `Φ_q⁻¹ s = W(α e^{s/q}) / α`.

Every closed form in this file is an instance of the single lemma `lambertW_div_inv`:
if `z > 0`, `a > 0` and `x = W(z)/a`, then `a·x + log x = log z − log a`.
Positivity hypotheses are genuine: `Φ_q` is only defined (as a real number of interest)
on `(0,∞)`, and `lambertW` here is the principal branch on `[0,∞)` only.
-/
import Hyperops.LambertW
import Hyperops.Degeneracy

namespace Hyperops

open Set

/-! ### The deformation parameter `α = (1-q)/q` -/

/-- `α q = (1-q)/q`; positive exactly on the open interval `q ∈ (0,1)`. -/
noncomputable def α (q : ℝ) : ℝ := (1 - q) / q

theorem α_pos {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : 0 < α q := div_pos (by linarith) hq

/-- §17: `Φ_q x = q (α x + log x)` for `q > 0`. -/
theorem Φ_eq_mul (q x : ℝ) (hq : 0 < q) : Φ q x = q * (α q * x + Real.log x) := by
  simp only [Φ, α]
  field_simp

/-! ### (a) Strict monotonicity of `Φ_q` on `(0,∞)` and the inverse formula -/

/-- `Φ_q = (1-q)·x + q·log x` is strictly increasing on `(0,∞)` for every `q ∈ [0,1]`:
both summands are monotone with nonnegative coefficients, and the coefficients
`(1-q)` and `q` are never both zero. -/
theorem Φ_strictMonoOn (q : ℝ) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) :
    StrictMonoOn (Φ q) (Set.Ioi 0) := by
  intro x hx y _ hxy
  have hx0 : (0 : ℝ) < x := Set.mem_Ioi.mp hx
  simp only [Φ]
  rcases eq_or_lt_of_le hq0 with h | h
  · rw [← h]
    simp only [sub_zero, one_mul, zero_mul, add_zero]
    exact hxy
  · have hlog : Real.log x < Real.log y := Real.log_lt_log hx0 hxy
    have h1 : (1 - q) * x ≤ (1 - q) * y := mul_le_mul_of_nonneg_left hxy.le (by linarith)
    have h2 : q * Real.log x < q * Real.log y := mul_lt_mul_of_pos_left hlog h
    linarith

theorem Φ_injOn (q : ℝ) (hq0 : 0 ≤ q) (hq1 : q ≤ 1) : Set.InjOn (Φ q) (Set.Ioi 0) :=
  (Φ_strictMonoOn q hq0 hq1).injOn

/-- **The mechanism behind every closed form below.**  With `x = W(z)/a` (`a, z > 0`),
`a·x + log x = log z − log a`, because `W(z)·e^{W(z)} = z` gives `log W(z) + W(z) = log z`. -/
theorem lambertW_div_inv {a z : ℝ} (ha : 0 < a) (hz : 0 < z) :
    a * (lambertW z / a) + Real.log (lambertW z / a) = Real.log z - Real.log a := by
  have hy : 0 < lambertW z := lambertW_pos hz
  have hspec : lambertW z * Real.exp (lambertW z) = z := lambertW_spec hz.le
  have h1 : a * (lambertW z / a) = lambertW z := by field_simp
  have h2 : Real.log (lambertW z / a) = Real.log (lambertW z) - Real.log a :=
    Real.log_div (ne_of_gt hy) (ne_of_gt ha)
  have h3 : Real.log z = Real.log (lambertW z) + lambertW z := by
    have hlm : Real.log (lambertW z * Real.exp (lambertW z))
        = Real.log (lambertW z) + lambertW z := by
      rw [Real.log_mul (ne_of_gt hy) (Real.exp_ne_zero _), Real.log_exp]
    rw [← hlm, hspec]
  rw [h1, h2, h3]
  ring

theorem lambertW_div_pos {a z : ℝ} (ha : 0 < a) (hz : 0 < z) : 0 < lambertW z / a :=
  div_pos (lambertW_pos hz) ha

/-- `Φ_q` evaluated at `W(z)/α`. -/
theorem Φ_lambertW {q z : ℝ} (hq : 0 < q) (hq1 : q < 1) (hz : 0 < z) :
    Φ q (lambertW z / α q) = q * (Real.log z - Real.log (α q)) := by
  rw [Φ_eq_mul q _ hq, lambertW_div_inv (α_pos hq hq1) hz]

/-- The shape in which all of §18, §20, §29, §37 occur: `z = α · u · e^{α v}` with `u > 0`. -/
theorem Φ_lambertW_mul {q u v : ℝ} (hq : 0 < q) (hq1 : q < 1) (hu : 0 < u) :
    Φ q (lambertW (α q * u * Real.exp (α q * v)) / α q) = q * (Real.log u + α q * v) := by
  have hα := α_pos hq hq1
  have hz : 0 < α q * u * Real.exp (α q * v) := mul_pos (mul_pos hα hu) (Real.exp_pos _)
  rw [Φ_lambertW hq hq1 hz,
    Real.log_mul (ne_of_gt (mul_pos hα hu)) (Real.exp_ne_zero _),
    Real.log_mul (ne_of_gt hα) (ne_of_gt hu), Real.log_exp]
  ring

/-- **§17 (Lambert-W inversion of `Φ_q`).**  `Φ_q⁻¹(s) = W(α e^{s/q})/α`. -/
theorem Φ_inv {q : ℝ} (s : ℝ) (hq : 0 < q) (hq1 : q < 1) :
    Φ q (lambertW (α q * Real.exp (s / q)) / α q) = s := by
  have hα := α_pos hq hq1
  have hz : 0 < α q * Real.exp (s / q) := mul_pos hα (Real.exp_pos _)
  have hq0 : q ≠ 0 := ne_of_gt hq
  rw [Φ_lambertW hq hq1 hz, Real.log_mul (ne_of_gt hα) (Real.exp_ne_zero _), Real.log_exp]
  field_simp
  ring

theorem Φ_inv_pos {q : ℝ} (s : ℝ) (hq : 0 < q) (hq1 : q < 1) :
    0 < lambertW (α q * Real.exp (s / q)) / α q :=
  lambertW_div_pos (α_pos hq hq1) (mul_pos (α_pos hq hq1) (Real.exp_pos _))

/-! ### (b) `A_q` — the addition-to-multiplication operation (§18, §29) -/

/-- **§18.**  `A_q(a,b) = W(α a b e^{α(a+b)}) / α`. -/
noncomputable def A (q a b : ℝ) : ℝ :=
  lambertW (α q * (a * b) * Real.exp (α q * (a + b))) / α q

theorem A_pos {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    0 < A q a b :=
  lambertW_div_pos (α_pos hq hq1)
    (mul_pos (mul_pos (α_pos hq hq1) (mul_pos ha hb)) (Real.exp_pos _))

/-- **§16/§18.**  `A_q` is conjugated addition: `Φ_q (A_q(a,b)) = Φ_q a + Φ_q b`. -/
theorem Φ_A {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) (hb : 0 < b) :
    Φ q (A q a b) = Φ q a + Φ q b := by
  rw [A, Φ_lambertW_mul hq hq1 (mul_pos ha hb), Real.log_mul (ne_of_gt ha) (ne_of_gt hb)]
  simp only [Φ, α]
  field_simp
  ring

theorem A_comm (q a b : ℝ) : A q a b = A q b a := by
  unfold A
  rw [mul_comm a b, add_comm a b]

theorem A_assoc {q a b c : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (ha : 0 < a) (hb : 0 < b) (hc : 0 < c) :
    A q (A q a b) c = A q a (A q b c) := by
  have hab := A_pos hq hq1 ha hb
  have hbc := A_pos hq hq1 hb hc
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (A_pos hq hq1 hab hc))
    (Set.mem_Ioi.mpr (A_pos hq hq1 ha hbc)) ?_
  rw [Φ_A hq hq1 hab hc, Φ_A hq hq1 ha hbc, Φ_A hq hq1 ha hb, Φ_A hq hq1 hb hc]
  ring

/-- **`2 [r] 2 = 4` at the operation level** (§22.1 / `Degeneracy.two_two_four_first`). -/
theorem A_two_two {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : A q 2 2 = 4 := by
  refine Φ_injOn q hq.le hq1.le
    (Set.mem_Ioi.mpr (A_pos hq hq1 (by norm_num) (by norm_num)))
    (Set.mem_Ioi.mpr (by norm_num)) ?_
  rw [Φ_A hq hq1 (by norm_num) (by norm_num)]
  exact two_two_four_first q

/-- **§29.**  The neutral element `e_q = W(α)/α`. -/
noncomputable def e (q : ℝ) : ℝ := lambertW (α q) / α q

theorem e_pos {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : 0 < e q :=
  lambertW_div_pos (α_pos hq hq1) (α_pos hq hq1)

theorem Φ_e {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : Φ q (e q) = 0 := by
  rw [e, Φ_lambertW hq hq1 (α_pos hq hq1)]
  ring

theorem A_e {q a : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) : A q a (e q) = a := by
  refine Φ_injOn q hq.le hq1.le
    (Set.mem_Ioi.mpr (A_pos hq hq1 ha (e_pos hq hq1))) (Set.mem_Ioi.mpr ha) ?_
  rw [Φ_A hq hq1 ha (e_pos hq hq1), Φ_e hq hq1, add_zero]

/-! ### (c) `M_q` — the multiplication-to-exponentiation operation (§20, §21) -/

/-- **§20.**  `M_q(a,b) = W(α a^b e^{α a b}) / α` (`a ^ b` is `Real.rpow`). -/
noncomputable def M (q a b : ℝ) : ℝ :=
  lambertW (α q * a ^ b * Real.exp (α q * (a * b))) / α q

theorem M_pos {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) : 0 < M q a b :=
  lambertW_div_pos (α_pos hq hq1)
    (mul_pos (mul_pos (α_pos hq hq1) (Real.rpow_pos_of_pos ha b)) (Real.exp_pos _))

/-- **§19/§20.**  `M_q` is the scalar action: `Φ_q (M_q(a,b)) = b · Φ_q a`. -/
theorem Φ_M {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    Φ q (M q a b) = b * Φ q a := by
  rw [M, Φ_lambertW_mul hq hq1 (Real.rpow_pos_of_pos ha b), Real.log_rpow ha]
  simp only [Φ, α]
  field_simp
  ring

theorem M_one {q a : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) : M q a 1 = a := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (M_pos hq hq1 ha)) (Set.mem_Ioi.mpr ha) ?_
  rw [Φ_M hq hq1 ha, one_mul]

/-- **§21 (hyperoperation recurrence).**  `M_q(a, b+1) = A_q(a, M_q(a,b))`. -/
theorem M_succ {q a b : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    M q a (b + 1) = A q a (M q a b) := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (M_pos hq hq1 ha))
    (Set.mem_Ioi.mpr (A_pos hq hq1 ha (M_pos hq hq1 ha))) ?_
  rw [Φ_M hq hq1 ha, Φ_A hq hq1 ha (M_pos hq hq1 ha), Φ_M hq hq1 ha]
  ring

/-- `2 [r] 2 = 4` on the second strip (`Degeneracy.two_two_four_second`). -/
theorem M_two_two {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : M q 2 2 = 4 := by
  refine Φ_injOn q hq.le hq1.le (Set.mem_Ioi.mpr (M_pos hq hq1 (by norm_num)))
    (Set.mem_Ioi.mpr (by norm_num)) ?_
  rw [Φ_M hq hq1 (by norm_num)]
  exact two_two_four_second q

/-! ### (d) §37 — the upper real fixed-point boundary -/

/-- **§37.**  `a₊(q) = W(α e^{α + 1/e}) / α`. -/
noncomputable def a_plus (q : ℝ) : ℝ :=
  lambertW (α q * Real.exp (α q + Real.exp (-1))) / α q

theorem a_plus_pos {q : ℝ} (hq : 0 < q) (hq1 : q < 1) : 0 < a_plus q :=
  lambertW_div_pos (α_pos hq hq1) (mul_pos (α_pos hq hq1) (Real.exp_pos _))

/-- **§37.**  `C_q(a₊) = 1/e`, where `C_q(a) = α(a-1) + log a`. -/
theorem C_a_plus {q : ℝ} (hq : 0 < q) (hq1 : q < 1) :
    α q * (a_plus q - 1) + Real.log (a_plus q) = Real.exp (-1) := by
  have hα := α_pos hq hq1
  have hz : 0 < α q * Real.exp (α q + Real.exp (-1)) := mul_pos hα (Real.exp_pos _)
  have key := lambertW_div_inv hα hz
  rw [Real.log_mul (ne_of_gt hα) (Real.exp_ne_zero _), Real.log_exp] at key
  simp only [a_plus]
  set x := lambertW (α q * Real.exp (α q + Real.exp (-1))) / α q with hxdef
  have hsplit : α q * (x - 1) + Real.log x = (α q * x + Real.log x) - α q := by ring
  rw [hsplit, key]
  ring

end Hyperops
