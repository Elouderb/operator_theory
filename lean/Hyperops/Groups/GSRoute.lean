/-
# The unconditional (Gelfond–Schneider / Baker / Roy) route for Construction A

Informal source: `D:\claudes_corner\notes\opgroups2\gs_route.md`.

Deep theorems enter only as explicit `Prop` hypotheses (never `axiom`s):

* `StrongSix`  : Roy's strong six exponentials theorem (D. Roy, J. Number Theory 41 (1992)):
  if `x₁,x₂,x₃` and `y₁,y₂` are each linearly independent over `ℚ̄`, some `xᵢyⱼ ∉ ℒ̃`,
  where `ℒ̃` = `ℚ̄`-span of `1` and all logarithms of algebraic numbers (`InLt`);
* `HermiteLindemann`, `BakerTwoLogs` from `Hyperops.Groups.Transcendence`.

Results:

* `no_three_in_Vt`      : (core) for `t ∉ ℚ̄`, no three `ℚ̄`-independent `λ ∈ ℒ̃` have `t·λ ∈ ℒ̃`;
* `lnsig_M`             : σ-chart linearisation `ln σ_q(M_q(a,t)) = t · ln σ_q(a)`;
* `M_three_bases`       : `t ∉ ℚ̄` ⇒ one of `M_q(aᵢ,t)` (`i = 1,2,3`) is transcendental;
* `M_three_bases_all`   : the same for every real `t ≠ 1` (algebraic `t` via Baker);
* `M_two_bases`         : `t ∈ ℒ̃ ∖ ℚ̄` ⇒ one of `M_q(a,t), M_q(b,t)` is transcendental;
* `pi_inLt`, `M_two_bases_pi` : instance `t = π`;
* `pi_tower_three`      : one of `π^π`, `π^(π^π)`, `M_q(a, log π)` is transcendental;
* `consecutive_heights` : `y`, `M_q(a,y)` both algebraic ⇒ `y ∈ ℚ`, `M = y·a`, `log M = y·log a`;
* `qminus_unique`       : at most one algebraic base `a ≠ 1` has algebraic `q₋(a)`;
* `quad_three_roots`, `slice_prime_core` : the algebraic core of the rational-slice theorem
  (a monic-quadratic ratio constant at three points is trivial).
-/
import Hyperops.Groups.Transcendence

namespace Hyperops.Groups.GSRoute

open Hyperops Real Hyperops.Groups.Transcendence

/-! ### Definitions -/

/-- `z ∈ ℒ̃`: a `ℚ̄`-linear combination of `1` and logarithms of algebraic numbers. -/
def InLt (z : ℂ) : Prop :=
  ∃ (n : ℕ) (b0 : ℂ) (b l : Fin n → ℂ), IsAlgebraic ℚ b0 ∧ (∀ i, IsAlgebraic ℚ (b i)) ∧
    (∀ i, IsAlgebraic ℚ (Complex.exp (l i))) ∧ z = b0 + ∑ i, b i * l i

/-- Linear independence over the algebraic numbers. -/
def AlgIndep {n : ℕ} (v : Fin n → ℂ) : Prop :=
  ∀ c : Fin n → ℂ, (∀ i, IsAlgebraic ℚ (c i)) → ∑ i, c i * v i = 0 → ∀ i, c i = 0

/-- Roy's strong six exponentials theorem (1992), as a hypothesis. -/
def StrongSix : Prop :=
  ∀ (x : Fin 3 → ℂ) (y : Fin 2 → ℂ), AlgIndep x → AlgIndep y → ∃ i j, ¬ InLt (x i * y j)

/-- The σ-chart logarithm `ln σ_q(y) = α y + log y` (so `Φ_q = q · lnσ`). -/
noncomputable def lnσ (q y : ℝ) : ℝ := α q * y + Real.log y

/-! ### Complex algebraic closure helpers -/

theorem calg_mul {x y : ℂ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x * y) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.mul hy

theorem calg_add {x y : ℂ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x + y) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.add hy

theorem calg_neg {x : ℂ} (hx : IsAlgebraic ℚ x) : IsAlgebraic ℚ (-x) := by
  rw [isAlgebraic_iff_isIntegral] at *; exact hx.neg

theorem calg_div {x y : ℂ} (hx : IsAlgebraic ℚ x) (hy : IsAlgebraic ℚ y) :
    IsAlgebraic ℚ (x / y) := by
  rw [div_eq_mul_inv]; exact calg_mul hx hy.inv

theorem calg_one : IsAlgebraic ℚ (1 : ℂ) := isAlgebraic_one

theorem calg_I : IsAlgebraic ℚ Complex.I :=
  (Complex.isIntegral_I ℚ).isAlgebraic

theorem calg_ofReal {y : ℝ} (h : IsAlgebraic ℚ y) : IsAlgebraic ℚ (y : ℂ) :=
  (isAlgebraic_algebraMap_iff (A := ℂ) RCLike.ofReal_injective).mpr h

theorem ofReal_alg_iff {y : ℝ} : IsAlgebraic ℚ (y : ℂ) ↔ IsAlgebraic ℚ y :=
  isAlgebraic_algebraMap_iff (A := ℂ) RCLike.ofReal_injective

/-! ### ℒ̃ membership -/

theorem inLt_single {b0 b l : ℂ} (hb0 : IsAlgebraic ℚ b0) (hb : IsAlgebraic ℚ b)
    (hl : IsAlgebraic ℚ (Complex.exp l)) : InLt (b0 + b * l) :=
  ⟨1, b0, fun _ => b, fun _ => l, hb0, fun _ => hb, fun _ => hl, by simp⟩

theorem inLt_alg {b0 : ℂ} (hb0 : IsAlgebraic ℚ b0) : InLt b0 :=
  ⟨0, b0, Fin.elim0, Fin.elim0, hb0, fun i => i.elim0, fun i => i.elim0, by simp⟩

/-- The real logarithm of a positive algebraic real lies in `ℒ̃` (with an algebraic coefficient). -/
theorem inLt_log {b0 b : ℂ} {y : ℝ} (hb0 : IsAlgebraic ℚ b0) (hb : IsAlgebraic ℚ b)
    (hy : 0 < y) (hya : IsAlgebraic ℚ y) : InLt (b0 + b * (Real.log y : ℂ)) := by
  refine inLt_single hb0 hb ?_
  rw [← Complex.ofReal_exp, Real.exp_log hy]
  exact calg_ofReal hya

/-- `ln σ_q(y) ∈ ℒ̃` for algebraic `q`, `y > 0`. -/
theorem inLt_lnsig {q y : ℝ} (hqa : IsAlgebraic ℚ q) (hy : 0 < y) (hya : IsAlgebraic ℚ y) :
    InLt ((lnσ q y : ℝ) : ℂ) := by
  have h := inLt_log (b0 := ((α q * y : ℝ) : ℂ)) (b := 1)
    (calg_ofReal (alg_mul (alg_α hqa) hya)) calg_one hy hya
  simpa [lnσ] using h

/-- `π ∈ ℒ̃`: `π = (−i) · log(−1)` with `log(−1) = iπ`. -/
theorem pi_inLt : InLt (Real.pi : ℂ) := by
  have h := inLt_single (b0 := 0) (b := -Complex.I) (l := (Real.pi : ℂ) * Complex.I)
    isAlgebraic_zero (calg_neg calg_I) (by rw [Complex.exp_pi_mul_I]; exact calg_neg calg_one)
  have e : (0 : ℂ) + -Complex.I * ((Real.pi : ℂ) * Complex.I) = (Real.pi : ℂ) := by
    ring_nf; rw [Complex.I_sq]; ring
  rwa [e] at h

/-! ### The core consequence of Roy's theorem -/

theorem algIndep_one_t {t : ℂ} (ht : Transcendental ℚ t) : AlgIndep ![1, t] := by
  intro c hc hsum
  simp only [Fin.sum_univ_two, Matrix.cons_val_zero, Matrix.cons_val_one, mul_one] at hsum
  have h1 : c 1 = 0 := by
    by_contra h1
    apply ht
    have : t = -(c 0) / c 1 := by field_simp; linear_combination hsum
    rw [this]; exact calg_div (calg_neg (hc 0)) (hc 1)
  have h0 : c 0 = 0 := by rw [h1, zero_mul, add_zero] at hsum; exact hsum
  intro i; fin_cases i
  · exact h0
  · exact h1

/-- **Core.** For `t ∉ ℚ̄` there are no three `ℚ̄`-independent `λ ∈ ℒ̃` with `t·λ ∈ ℒ̃`
(i.e. `dim_ℚ̄ {λ ∈ ℒ̃ : tλ ∈ ℒ̃} ≤ 2`). -/
theorem no_three_in_Vt (hR : StrongSix) {t : ℂ} (ht : Transcendental ℚ t) (x : Fin 3 → ℂ)
    (hx : AlgIndep x) (h1 : ∀ i, InLt (x i)) (h2 : ∀ i, InLt (x i * t)) : False := by
  obtain ⟨i, j, hij⟩ := hR x ![1, t] hx (algIndep_one_t ht)
  fin_cases j
  · apply hij; simpa using h1 i
  · apply hij; simpa using h2 i

/-! ### The σ-chart -/

theorem lnsig_M {q a t : ℝ} (hq : 0 < q) (hq1 : q < 1) (ha : 0 < a) :
    lnσ q (M q a t) = t * lnσ q a := by
  have h := Φ_M hq hq1 ha (b := t)
  have hαq : α q * q = 1 - q := by simp only [α]; field_simp
  have e : ∀ y, q * lnσ q y = Φ q y := by
    intro y; simp only [lnσ, Φ]; rw [← hαq]; ring
  have key : q * lnσ q (M q a t) = q * (t * lnσ q a) := by
    rw [e, h, ← e]; ring
  exact mul_left_cancel₀ hq.ne' key

theorem inLt_lnsig_M {q a t : ℝ} (hq : 0 < q) (hq1 : q < 1) (hqa : IsAlgebraic ℚ q)
    (ha : 0 < a) (hMa : IsAlgebraic ℚ (M q a t)) :
    InLt (((lnσ q a : ℝ) : ℂ) * (t : ℂ)) := by
  have h := inLt_lnsig hqa (M_pos hq hq1 ha (b := t)) hMa
  rw [lnsig_M hq hq1 ha] at h
  simpa [mul_comm] using h

/-! ### Framework disjunctions -/

/-- **Three bases.** If `t ∉ ℚ̄` and `ln σ_q(a₁), ln σ_q(a₂), ln σ_q(a₃)` are `ℚ̄`-independent
(Baker: true when `a₁,a₂,a₃` are multiplicatively independent), then one of `M_q(aᵢ, t)` is
transcendental. -/
theorem M_three_bases (hR : StrongSix) {q t : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) (ht : Transcendental ℚ (t : ℂ)) (a : Fin 3 → ℝ)
    (hpos : ∀ i, 0 < a i) (halg : ∀ i, IsAlgebraic ℚ (a i))
    (hind : AlgIndep (fun i => ((lnσ q (a i) : ℝ) : ℂ))) :
    ∃ i, Transcendental ℚ (M q (a i) t) := by
  by_contra h
  push Not at h
  have h' : ∀ i, IsAlgebraic ℚ (M q (a i) t) := fun i => by
    have := h i; unfold Transcendental at this; exact not_not.mp this
  exact no_three_in_Vt hR ht _ hind (fun i => inLt_lnsig hqa (hpos i) (halg i))
    (fun i => inLt_lnsig_M hq hq1 hqa (hpos i) (h' i))

/-- Algebraic scalars (Baker): two distinct bases cannot both give algebraic `M_q(a,t)`
when `t ≠ 1`. -/
theorem M_two_bases_alg (hHL : HermiteLindemann) (hB : BakerTwoLogs) {q t a b : ℝ}
    (hq : 0 < q) (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (hta : IsAlgebraic ℚ t) (ht1 : t ≠ 1)
    (ha : 0 < a) (hb : 0 < b) (haa : IsAlgebraic ℚ a) (hba : IsAlgebraic ℚ b) (hab : a ≠ b)
    (hMa : IsAlgebraic ℚ (M q a t)) (hMb : IsAlgebraic ℚ (M q b t)) : False := by
  obtain ⟨ha1, ha2, -⟩ := M_algebraic hHL hB hq hq1 hqa ha haa hta hMa
  obtain ⟨hb1, hb2, -⟩ := M_algebraic hHL hB hq hq1 hqa hb hba hta hMb
  have hMpa := M_pos hq hq1 ha (b := t)
  have hMpb := M_pos hq hq1 hb (b := t)
  have ht0 : t ≠ 0 := by
    intro h0; rw [ha1, h0, zero_mul] at hMpa; exact lt_irrefl _ hMpa
  rw [ha1, Real.log_mul ht0 ha.ne'] at ha2
  rw [hb1, Real.log_mul ht0 hb.ne'] at hb2
  have : (t - 1) * (Real.log a - Real.log b) = 0 := by linarith
  rcases mul_eq_zero.mp this with h | h
  · exact ht1 (by linarith)
  · exact hab (Real.log_injOn_pos (Set.mem_Ioi.mpr ha) (Set.mem_Ioi.mpr hb) (by linarith))

/-- **Three bases, every real scalar `t ≠ 1`** (Roy for `t ∉ ℚ̄`, Baker for `t ∈ ℚ̄`). -/
theorem M_three_bases_all (hR : StrongSix) (hHL : HermiteLindemann) (hB : BakerTwoLogs)
    {q t : ℝ} (hq : 0 < q) (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ht1 : t ≠ 1)
    (a : Fin 3 → ℝ) (hpos : ∀ i, 0 < a i) (halg : ∀ i, IsAlgebraic ℚ (a i))
    (hdist : a 0 ≠ a 1)
    (hind : AlgIndep (fun i => ((lnσ q (a i) : ℝ) : ℂ))) :
    ∃ i, Transcendental ℚ (M q (a i) t) := by
  by_cases hta : IsAlgebraic ℚ t
  · by_contra h
    push Not at h
    have h' : ∀ i, IsAlgebraic ℚ (M q (a i) t) := fun i => by
      have := h i; unfold Transcendental at this; exact not_not.mp this
    exact M_two_bases_alg hHL hB hq hq1 hqa hta ht1 (hpos 0) (hpos 1) (halg 0) (halg 1) hdist
      (h' 0) (h' 1)
  · exact M_three_bases hR hq hq1 hqa (fun h => hta (ofReal_alg_iff.mp h)) a hpos halg hind

/-- **Two bases, `t ∈ ℒ̃ ∖ ℚ̄`.** With `1, ln σ_q(a), ln σ_q(b)` `ℚ̄`-independent (Baker: true for
multiplicatively independent `a, b`), one of `M_q(a,t), M_q(b,t)` is transcendental. -/
theorem M_two_bases (hR : StrongSix) {q t a b : ℝ} (hq : 0 < q) (hq1 : q < 1)
    (hqa : IsAlgebraic ℚ q) (htL : InLt (t : ℂ)) (ht : Transcendental ℚ (t : ℂ))
    (ha : 0 < a) (hb : 0 < b) (haa : IsAlgebraic ℚ a) (hba : IsAlgebraic ℚ b)
    (hind : AlgIndep ![1, ((lnσ q a : ℝ) : ℂ), ((lnσ q b : ℝ) : ℂ)]) :
    Transcendental ℚ (M q a t) ∨ Transcendental ℚ (M q b t) := by
  by_contra h
  push Not at h
  obtain ⟨h1, h2⟩ := h
  unfold Transcendental at h1 h2
  rw [not_not] at h1 h2
  refine no_three_in_Vt hR ht _ hind ?_ ?_
  · intro i; fin_cases i
    · exact inLt_alg calg_one
    · exact inLt_lnsig hqa ha haa
    · exact inLt_lnsig hqa hb hba
  · intro i; fin_cases i
    · simpa using htL
    · exact inLt_lnsig_M hq hq1 hqa ha h1
    · exact inLt_lnsig_M hq hq1 hqa hb h2

/-- Instance `t = π` (transcendence of `π`, Lindemann 1882, is not in Mathlib: a hypothesis). -/
theorem M_two_bases_pi (hR : StrongSix) (hπ : Transcendental ℚ (Real.pi : ℂ)) {q a b : ℝ}
    (hq : 0 < q) (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (hb : 0 < b)
    (haa : IsAlgebraic ℚ a) (hba : IsAlgebraic ℚ b)
    (hind : AlgIndep ![1, ((lnσ q a : ℝ) : ℂ), ((lnσ q b : ℝ) : ℂ)]) :
    Transcendental ℚ (M q a Real.pi) ∨ Transcendental ℚ (M q b Real.pi) :=
  M_two_bases hR hq hq1 hqa pi_inLt hπ ha hb haa hba hind

/-! ### A new three-term π-tower disjunction -/

/-- **π tower.** At least one of `π^π`, `π^(π^π)`, `M_q(a, log π)` is transcendental.
Hypothesis `hx`: `1, π, ln σ_q(a)` are `ℚ̄`-independent (Baker, for algebraic `a ≠ 1`). -/
theorem pi_tower_three (hR : StrongSix) (hHL : HermiteLindemann) {q a : ℝ} (hq : 0 < q)
    (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a)
    (hx : AlgIndep ![1, (Real.pi : ℂ), ((lnσ q a : ℝ) : ℂ)]) :
    ¬ (IsAlgebraic ℚ (Real.pi ^ Real.pi) ∧ IsAlgebraic ℚ (Real.pi ^ (Real.pi ^ Real.pi)) ∧
        IsAlgebraic ℚ (M q a (Real.log Real.pi))) := by
  rintro ⟨hA, hB, hM⟩
  set A := Real.pi ^ Real.pi with hAdef
  set B := Real.pi ^ A with hBdef
  set L := Real.log Real.pi with hLdef
  have hA0 : 0 < A := Real.rpow_pos_of_pos Real.pi_pos _
  have hB0 : 0 < B := Real.rpow_pos_of_pos Real.pi_pos _
  have hlogA : Real.log A = Real.pi * L := Real.log_rpow Real.pi_pos _
  have hlogB : Real.log B = A * L := Real.log_rpow Real.pi_pos _
  have hL0 : 0 < L := Real.log_pos (by linarith [Real.pi_gt_three])
  -- L is not algebraic (else `B = exp(A L)` is transcendental by Hermite–Lindemann)
  have hLt : Transcendental ℚ (L : ℂ) := by
    intro hLa
    have hLa' : IsAlgebraic ℚ L := ofReal_alg_iff.mp hLa
    have hB1 : B ≠ 1 := by
      intro h1; rw [h1, Real.log_one] at hlogB
      exact (mul_pos hA0 hL0).ne' hlogB.symm
    exact log_transcendental hHL hB0 hB hB1 (hlogB ▸ alg_mul hA hLa')
  have hAc : IsAlgebraic ℚ (A : ℂ) := calg_ofReal hA
  have hA0c : (A : ℂ) ≠ 0 := by exact_mod_cast hA0.ne'
  refine no_three_in_Vt hR hLt _ hx ?_ ?_
  · intro i; fin_cases i
    · exact inLt_alg calg_one
    · simpa using pi_inLt
    · exact inLt_lnsig hqa ha haa
  · intro i; fin_cases i
    · -- 1 · L = (1/A) · log B
      have h := inLt_log (b0 := 0) (b := 1 / (A : ℂ)) isAlgebraic_zero
        (calg_div calg_one hAc) hB0 hB
      have e : (0 : ℂ) + 1 / (A : ℂ) * (Real.log B : ℂ) = (1 : ℂ) * (L : ℂ) := by
        rw [hlogB]; push_cast; field_simp; ring
      rw [e] at h; simpa using h
    · -- π · L = log A
      have h := inLt_log (b0 := 0) (b := 1) isAlgebraic_zero calg_one hA0 hA
      have e : (0 : ℂ) + 1 * (Real.log A : ℂ) = (Real.pi : ℂ) * (L : ℂ) := by
        rw [hlogA]; push_cast; ring
      rw [e] at h; simpa using h
    · simpa using inLt_lnsig_M hq hq1 hqa ha hM

/-! ### Tetration strip: consecutive heights (Baker) -/

/-- **Consecutive heights.** If a height value `y` and the next one `M_q(a,y)` are both algebraic
(`a ≠ 1`), then `y ∈ ℚ`, `M_q(a,y) = y·a` and `log M_q(a,y) = y · log a` (i.e. `a^(y-1) = y`). -/
theorem consecutive_heights (hHL : HermiteLindemann) (hB : BakerTwoLogs) {q a y : ℝ}
    (hq : 0 < q) (hq1 : q < 1) (hqa : IsAlgebraic ℚ q) (ha : 0 < a) (haa : IsAlgebraic ℚ a)
    (ha1 : a ≠ 1) (hy : IsAlgebraic ℚ y) (hMy : IsAlgebraic ℚ (M q a y)) :
    (∃ r : ℚ, y = r) ∧ M q a y = y * a ∧ Real.log (M q a y) = y * Real.log a := by
  obtain ⟨h1, h2, h3⟩ := M_algebraic hHL hB hq hq1 hqa ha haa hy hMy
  exact ⟨h3 ha1, h1, h2⟩

/-! ### The parabolic curve `q₋`: at most one algebraic exceptional base (Hermite–Lindemann) -/

theorem qminus_unique (hHL : HermiteLindemann) {a b : ℝ} (ha : 0 < a) (hb : 0 < b)
    (haa : IsAlgebraic ℚ a) (hba : IsAlgebraic ℚ b) (ha1 : a ≠ 1) (hb1 : b ≠ 1)
    (hqa : IsAlgebraic ℚ ((a - 1) / (a - 1 + Real.exp (-1) - Real.log a)))
    (hqb : IsAlgebraic ℚ ((b - 1) / (b - 1 + Real.exp (-1) - Real.log b))) : a = b := by
  have Ea := (qminus_algebraic_iff ha haa ha1).mp hqa
  have Eb := (qminus_algebraic_iff hb hba hb1).mp hqb
  have hd : IsAlgebraic ℚ (Real.log (b / a)) := by
    rw [Real.log_div hb.ne' ha.ne']
    have := alg_sub Ea Eb
    have e : Real.exp (-1) - Real.log a - (Real.exp (-1) - Real.log b) =
        Real.log b - Real.log a := by ring
    rwa [e] at this
  have h1 := eq_one_of_log_alg hHL (div_pos hb ha) (alg_div hba haa) hd
  field_simp at h1
  linarith

/-! ### Algebraic core of the rational-slice theorem -/

/-- A polynomial `A t² + B t + C` with three distinct roots is zero. -/
theorem quad_three_roots {A B C r₁ r₂ r₃ : ℂ} (h12 : r₁ ≠ r₂) (h13 : r₁ ≠ r₃) (h23 : r₂ ≠ r₃)
    (e1 : A * r₁ ^ 2 + B * r₁ + C = 0) (e2 : A * r₂ ^ 2 + B * r₂ + C = 0)
    (e3 : A * r₃ ^ 2 + B * r₃ + C = 0) : A = 0 ∧ B = 0 ∧ C = 0 := by
  have s12 : (r₁ - r₂) * (A * (r₁ + r₂) + B) = 0 := by linear_combination e1 - e2
  have s13 : (r₁ - r₃) * (A * (r₁ + r₃) + B) = 0 := by linear_combination e1 - e3
  have t12 := (mul_eq_zero.mp s12).resolve_left (sub_ne_zero.mpr h12)
  have t13 := (mul_eq_zero.mp s13).resolve_left (sub_ne_zero.mpr h13)
  have hA' : A * (r₂ - r₃) = 0 := by linear_combination t12 - t13
  have hA := (mul_eq_zero.mp hA').resolve_right (sub_ne_zero.mpr h23)
  have hB : B = 0 := by rw [hA] at t12; simpa using t12
  have hC : C = 0 := by rw [hA, hB] at e1; simpa using e1
  exact ⟨hA, hB, hC⟩

/-- **Rational slices, prime case (algebraic core).** Let `P(t) = (t − z_c)(t − z₁)` and
`Q(t) = (t − z_x)(t − z_y)`. Baker's theorem reduces "the law output is algebraic" on a slice
`s = ∓p/b` (`p ≥ 3` prime) to: `P/Q` takes one value `κ` on a coset of `μ_p`. Three distinct
points already force `P = Q`, i.e. `{z_c, z₁} = {z_x, z_y}` (the identity case). -/
theorem slice_prime_core {zc z1 zx zy κ r₁ r₂ r₃ : ℂ} (h12 : r₁ ≠ r₂) (h13 : r₁ ≠ r₃)
    (h23 : r₂ ≠ r₃)
    (e1 : (r₁ - zc) * (r₁ - z1) = κ * ((r₁ - zx) * (r₁ - zy)))
    (e2 : (r₂ - zc) * (r₂ - z1) = κ * ((r₂ - zx) * (r₂ - zy)))
    (e3 : (r₃ - zc) * (r₃ - z1) = κ * ((r₃ - zx) * (r₃ - zy))) :
    zc + z1 = zx + zy ∧ zc * z1 = zx * zy := by
  obtain ⟨hA, hB, hC⟩ := quad_three_roots (A := 1 - κ) (B := κ * (zx + zy) - (zc + z1))
    (C := zc * z1 - κ * (zx * zy)) h12 h13 h23
    (by linear_combination e1) (by linear_combination e2) (by linear_combination e3)
  have hκ : κ = 1 := by linear_combination -hA
  subst hκ
  exact ⟨by linear_combination -hB, by linear_combination hC⟩

end Hyperops.Groups.GSRoute
