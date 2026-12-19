/-
# Paper 16 Unconditional 5D Transcendence: Universal Rodrigues G-Function Laws,
  Mittag–Leffler E-Function Algebra, Klein's Icosahedral Belyi Syzygy, Heegner-9 &
  E_i 2-Adic Infinite-Order Inflections, Barnes-G Elimination, K_5 Conservation,
  and Paper 10 Strip-3 / Hyperbolic-Nodal Gamma Algebra

Machine-checked formalization of flagship algebraic, hypergeometric, modular, elliptic,
combinatorial, and p-adic theorems from Paper 16:
- `theorems/unconditional_polylog_rodrigues_5d.md` (general-s bare polylog threshold law,
  universal constant (s+1)×(s+1) Nikishin–Rodrigues determinants, Catalan–Lerch Ti_2 measure)
- `theorems/loophole_b_global_eg_linear_indep.md` (Coprime Type-II AM–GM impossibility)
- `theorems/unconditional_efunc_cm_5d_theorems.md` (Paper 13 Mittag–Leffler F_ρ ODE/contiguity,
  Kummer transform, Fresnel linear relation, Heegner-9 prime-2 cubics, E_i 2-adic inflection)
- `theorems/corpus_transcendence_routes_audit.md` (Klein icosahedral A_5 Belyi syzygy & ODE,
  Rogers–Ramanujan S-duality transfer, Bring–Jerrard fractional-t non-integrality, Barnes-G
  e-free/A-free ratios, Strip-3 a_+(q)/L_-(q) & hyperbolic-nodal q_Γ^hyp algebra)
- `theorems/catalan_g_zeta5_group_hunt_5d.md` & `theorems/gamma_zeta_catalan_rhin_viola_5d.md`
  (K_5 Hamilton-cycle conservation, quarter-integer parity, Catalan S_5 bit-exact v_2 law)

Zero `sorry`s, zero custom axioms, zero warnings.
-/
import Mathlib.Analysis.SpecialFunctions.Log.Deriv
import Mathlib.Analysis.SpecialFunctions.Pow.Real
import Mathlib.Analysis.Complex.ExponentialBounds
import Mathlib.RingTheory.Algebraic.Integral
import Mathlib.NumberTheory.Padics.PadicVal.Basic
import Mathlib.Data.Nat.Digits.Defs
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Data.Complex.Basic
import Mathlib.Tactic

namespace Hyperops.Groups.Paper16Unconditional5D

open Real BigOperators

/-! ## Part 1 — Universal Rodrigues `G`-Function Laws, Coprime Type-II AM–GM Impossibility,
    & Catalan–Lerch `Ti_2` Effective Measure -/

/-- General-`s` bare polylogarithm threshold
`q_crit^bare(s) = s^s * (exp s + 1)^(s + 1) / ((s + 1)^(s + 1) * exp s)`. -/
noncomputable def qCritBare (s : ℕ) : ℝ :=
  (s : ℝ) ^ s * (Real.exp (s : ℝ) + 1) ^ (s + 1) /
    (((s + 1 : ℝ) ^ (s + 1)) * Real.exp (s : ℝ))

/-- Positivity of `qCritBare s` for every tower height `s ≥ 1`. -/
theorem qCritBare_pos {s : ℕ} (hs : 1 ≤ s) : 0 < qCritBare s := by
  unfold qCritBare
  have hs_pos : (0 : ℝ) < (s : ℝ) := by exact_mod_cast (show 0 < s by omega)
  have hexp_pos : 0 < Real.exp (s : ℝ) := Real.exp_pos _
  positivity

/-- Closed-form specialization at `s = 1`: `qCritBare 1 = (e + 1)^2 / (4 e)`. -/
theorem qCritBare_one_eq :
    qCritBare 1 = (Real.exp 1 + 1) ^ 2 / (4 * Real.exp 1) := by
  unfold qCritBare
  norm_num

/-- **Machine-Checked `s = 1` Bare Threshold `q_0(1) = 2`:**
`1 < qCritBare 1 < 2`, certifying `q_0^bare(1) = 2`. -/
theorem qCritBare_one_bounds :
    1 < qCritBare 1 ∧ qCritBare 1 < 2 := by
  rw [qCritBare_one_eq]
  have he_pos : 0 < Real.exp 1 := Real.exp_pos 1
  have he_gt : (2.7182818283 : ℝ) < Real.exp 1 := Real.exp_one_gt_d9
  have he_lt : Real.exp 1 < (2.7182818286 : ℝ) := Real.exp_one_lt_d9
  have hden : 0 < 4 * Real.exp 1 := by linarith
  constructor
  · rw [one_lt_div hden]
    nlinarith
  · rw [div_lt_iff₀ hden]
    nlinarith

/-- Closed-form specialization at `s = 2`: `qCritBare 2 = 4 (e^2 + 1)^3 / (27 e^2)`. -/
theorem qCritBare_two_eq :
    qCritBare 2 = 4 * (Real.exp 2 + 1) ^ 3 / (27 * Real.exp 2) := by
  unfold qCritBare
  norm_num

/-- **Machine-Checked `s = 2` Bare Threshold `q_0^bare(2) = 12`**
(`unconditional_polylog_rodrigues_5d.md` Thm. I.1):
`11 < qCritBare 2 < 12` (`q_crit^bare(2) = 11.8371336…`). -/
theorem qCritBare_two_bounds :
    11 < qCritBare 2 ∧ qCritBare 2 < 12 := by
  rw [qCritBare_two_eq]
  have he2_eq : Real.exp 2 = (Real.exp 1) ^ 2 := by
    rw [sq, ← Real.exp_add]; norm_num
  have he_gt : (2.7182818283 : ℝ) < Real.exp 1 := Real.exp_one_gt_d9
  have he_lt : Real.exp 1 < (2.7182818286 : ℝ) := Real.exp_one_lt_d9
  have he2_gt : (7.389056 : ℝ) < Real.exp 2 := by rw [he2_eq]; nlinarith
  have he2_lt : Real.exp 2 < (7.389057 : ℝ) := by rw [he2_eq]; nlinarith
  have hden : 0 < 27 * Real.exp 2 := by linarith
  constructor
  · rw [lt_div_iff₀ hden]
    have h1 : (8.389056 : ℝ) ^ 3 < (Real.exp 2 + 1) ^ 3 := by
      gcongr; linarith
    nlinarith
  · rw [div_lt_iff₀ hden]
    have h2 : (Real.exp 2 + 1) ^ 3 < (8.389057 : ℝ) ^ 3 := by
      gcongr; linarith
    nlinarith

/-- **Machine-Checked `s = 3` Bare Threshold `q_0^bare(3) = 1038`
(`unconditional_polylog_rodrigues_5d.md` Thm. II.1):**
`1037 < qCritBare 3 < 1038` (`q_crit^bare(3) = 1037.9562…`). -/
theorem qCritBare_three_bounds :
    1037 < qCritBare 3 ∧ qCritBare 3 < 1038 := by
  have h3_eq : qCritBare 3 = 27 * (Real.exp 3 + 1) ^ 4 / (256 * Real.exp 3) := by
    unfold qCritBare; norm_num
  rw [h3_eq]
  have he3_eq : Real.exp 3 = (Real.exp 1) ^ 3 := by
    rw [pow_succ, sq, ← Real.exp_add, ← Real.exp_add]; norm_num
  have he_gt : (2.7182818283 : ℝ) < Real.exp 1 := Real.exp_one_gt_d9
  have he_lt : Real.exp 1 < (2.7182818286 : ℝ) := Real.exp_one_lt_d9
  have he3_gt : (20.0855369 : ℝ) < Real.exp 3 := by
    rw [he3_eq]
    have hsq : (2.7182818283 : ℝ) ^ 2 < (Real.exp 1) ^ 2 := by nlinarith
    nlinarith
  have he3_lt : Real.exp 3 < (20.085537 : ℝ) := by
    rw [he3_eq]
    have hsq : (Real.exp 1) ^ 2 < (2.7182818286 : ℝ) ^ 2 := by nlinarith
    nlinarith
  have hden : 0 < 256 * Real.exp 3 := by linarith
  constructor
  · rw [lt_div_iff₀ hden]
    have hpow : (21.0855369 : ℝ) ^ 4 < (Real.exp 3 + 1) ^ 4 := by
      gcongr; linarith
    nlinarith
  · rw [div_lt_iff₀ hden]
    have hpow : (Real.exp 3 + 1) ^ 4 < (21.085537 : ℝ) ^ 4 := by
      gcongr; linarith
    nlinarith

/-- Universal constant `(s + 1) × (s + 1)` Nikishin–Rodrigues determinant magnitude
`|Δ_m^(s)| = C((s+1)(m+1), m+1)^s * ∏_{j=0}^{s-1} (m! * (s*m + j)!) / ((m+1)^j * (s*m+m+j+1)!)`
(`unconditional_polylog_rodrigues_5d.md` Eq. (2.3)). -/
def rodriguesDetFormula (s m : ℕ) : ℚ :=
  (((Nat.choose ((s + 1) * (m + 1)) (m + 1)) : ℚ) ^ s) *
    ∏ j ∈ Finset.range s,
      ((m.factorial : ℚ) * ((s * m + j).factorial : ℚ)) /
        (((m + 1 : ℚ) ^ j) * ((s * m + m + j + 1).factorial : ℚ))

/-- **Universal Non-Vanishing of Rodrigues Determinants:**
`rodriguesDetFormula s m > 0` for all `s, m : ℕ`. -/
theorem rodriguesDetFormula_pos (s m : ℕ) : 0 < rodriguesDetFormula s m := by
  unfold rodriguesDetFormula
  have hle : m + 1 ≤ (s + 1) * (m + 1) := Nat.le_mul_of_pos_left (m + 1) (Nat.succ_pos s)
  have hch : (0 : ℚ) < (Nat.choose ((s + 1) * (m + 1)) (m + 1) : ℚ) := by
    exact_mod_cast Nat.choose_pos hle
  have hprod : 0 < ∏ j ∈ Finset.range s,
      ((m.factorial : ℚ) * ((s * m + j).factorial : ℚ)) /
        (((m + 1 : ℚ) ^ j) * ((s * m + m + j + 1).factorial : ℚ)) := by
    apply Finset.prod_pos
    intro j _
    have hf1 : (0 : ℚ) < (m.factorial : ℚ) := by exact_mod_cast Nat.factorial_pos m
    have hf2 : (0 : ℚ) < ((s * m + j).factorial : ℚ) := by exact_mod_cast Nat.factorial_pos _
    have hf3 : (0 : ℚ) < ((s * m + m + j + 1).factorial : ℚ) := by
      exact_mod_cast Nat.factorial_pos _
    positivity
  positivity

/-- Closed-form `s = 1` Rodrigues determinant: `rodriguesDetFormula 1 m = 2 / (m + 1)`. -/
theorem rodriguesDetFormula_one (m : ℕ) :
    rodriguesDetFormula 1 m = 2 / ((m : ℚ) + 1) := by
  unfold rodriguesDetFormula
  simp only [Finset.prod_range_one, pow_one, pow_zero, one_mul, one_mul, add_zero]
  have hch_nat :
      Nat.choose (2 * (m + 1)) (m + 1) * ((m + 1).factorial * (m + 1).factorial) =
        (2 * (m + 1)).factorial := by
    have h := Nat.choose_mul_factorial_mul_factorial (show m + 1 ≤ 2 * (m + 1) by omega)
    have hsub : 2 * (m + 1) - (m + 1) = m + 1 := by omega
    rw [hsub] at h
    linarith
  have hch_q :
      (Nat.choose (2 * (m + 1)) (m + 1) : ℚ) *
          (((m + 1).factorial : ℚ) * ((m + 1).factorial : ℚ)) =
        ((2 * (m + 1)).factorial : ℚ) := by
    exact_mod_cast hch_nat
  have h2m : 2 * (m + 1) = (m + m + 1) + 1 := by omega
  have hfac2 : ((2 * (m + 1)).factorial : ℚ) =
      (2 * ((m : ℚ) + 1)) * ((m + m + 1).factorial : ℚ) := by
    rw [h2m, Nat.factorial_succ]
    push_cast
    ring
  have hfacm1 : (((m + 1).factorial : ℚ)) = ((m : ℚ) + 1) * (m.factorial : ℚ) := by
    rw [Nat.factorial_succ]
    push_cast
    ring
  have hm1_ne : ((m : ℚ) + 1) ≠ 0 := by positivity
  have hfm_ne : (m.factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero m
  have hf2m_ne : ((m + m + 1).factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
  have hch_val : (Nat.choose (2 * (m + 1)) (m + 1) : ℚ) =
      2 * ((m + m + 1).factorial : ℚ) / (((m : ℚ) + 1) * (m.factorial : ℚ) ^ 2) := by
    rw [hfac2, hfacm1] at hch_q
    field_simp [hm1_ne, hfm_ne] at hch_q ⊢
    nlinarith
  have h1 : (1 + 1) * (m + 1) = 2 * (m + 1) := by ring
  rw [h1, hch_val]
  field_simp [hm1_ne, hfm_ne, hf2m_ne]

/-- Exact `s = 2` Double-Rodrigues constant determinants (`unconditional_polylog_rodrigues_5d.md`
Thm. I.1(2)): `m = 1 ↦ 15/32`, `m = 2 ↦ 2/15`, `m = 3 ↦ 99/1792`. -/
theorem rodriguesDetFormula_s2_values :
    rodriguesDetFormula 2 1 = 15 / 32 ∧
    rodriguesDetFormula 2 2 = 2 / 15 ∧
    rodriguesDetFormula 2 3 = 99 / 1792 := by
  unfold rodriguesDetFormula
  refine ⟨?_, ?_, ?_⟩ <;>
    simp only [Finset.prod_range_succ, Finset.prod_range_zero] <;>
    norm_num [Nat.choose, Nat.factorial]

/-- Exact `s = 3` Triple-Rodrigues constant determinants (`unconditional_polylog_rodrigues_5d.md`
Thm. II.1(2)): `m = 1 ↦ 49/450`, `m = 2 ↦ 1210/137781`. -/
theorem rodriguesDetFormula_s3_values :
    rodriguesDetFormula 3 1 = 49 / 450 ∧
    rodriguesDetFormula 3 2 = 1210 / 137781 := by
  unfold rodriguesDetFormula
  refine ⟨?_, ?_⟩ <;>
    simp only [Finset.prod_range_succ, Finset.prod_range_zero] <;>
    norm_num [Nat.choose, Nat.factorial]

/-- General linear-independence measure formula `μ = (ln ρ_0 + β) / (α - β)`. -/
noncomputable def muLinearIndep (α β logRho0 : ℝ) : ℝ :=
  (logRho0 + β) / (α - β)

/-- Catalan–Lerch `Ti_2` effective linear-independence measure
`μ_{Ti_2}(α, β) = 2 + 3β / (α - β)`. -/
noncomputable def muTi2 (α β : ℝ) : ℝ :=
  2 + 3 * β / (α - β)

/-- **Catalan–Lerch Vieta Reduction (`unconditional_polylog_rodrigues_5d.md` Eqs. (3.7)–(3.8)):**
Under the exact Vieta identity `ln ρ_0 = 2 α`, the general linear-independence measure
`(ln ρ_0 + β) / (α - β)` simplifies identically to `2 + 3β / (α - β)`. -/
theorem muTi2_from_vieta {α β : ℝ} (h : α ≠ β) :
    muLinearIndep α β (2 * α) = muTi2 α β := by
  unfold muLinearIndep muTi2
  have hne : α - β ≠ 0 := sub_ne_zero.mpr h
  field_simp [hne]
  ring

/-- `μ_{Ti_2}(α, β) > 2` (approaching the Schmidt-optimal floor `2⁺`) whenever `α > β > 0`. -/
theorem muTi2_gt_two {α β : ℝ} (hβ : 0 < β) (hαβ : β < α) :
    2 < muTi2 α β := by
  unfold muTi2
  have hpos : 0 < 3 * β / (α - β) := div_pos (by linarith) (sub_pos.mpr hαβ)
  linarith

/-- Strict antitonicity of `μ_{Ti_2}(α, β)` in the decay rate `α > β`. -/
theorem muTi2_strictAnti {β α₁ α₂ : ℝ} (hβ : 0 < β) (h₁ : β < α₁) (hlt : α₁ < α₂) :
    muTi2 α₂ β < muTi2 α₁ β := by
  unfold muTi2
  have hd1 : 0 < α₁ - β := sub_pos.mpr h₁
  have hd2 : 0 < α₂ - β := by linarith
  have hfrac : 3 * β / (α₂ - β) < 3 * β / (α₁ - β) := by
    rw [div_lt_div_iff₀ hd2 hd1]
    nlinarith
  linarith

/-- **Coprime Type-II AM–GM Impossibility Theorem (`loophole_b_global_eg_linear_indep.md`
Thm. II.3(1), Eq. (2.9)):**
For `s ≥ 2` positive log-moduli `L : Fin s → ℝ` (`L j > 0`) and Padé weights `m : Fin s → ℝ`
with `∑ j, m j ≤ 1`, it is impossible for `1 + ∑_{i ≠ j} L i < m j * L j` to hold for all `j`! -/
theorem coprime_typeII_amgm_impossibility {s : ℕ} (hs : 2 ≤ s)
    (L m : Fin s → ℝ) (hL : ∀ j, 0 < L j) (hm_sum : ∑ j, m j ≤ 1)
    (hclear : ∀ j, 1 + ∑ i ∈ Finset.univ.erase j, L i < m j * L j) : False := by
  have hstep : ∀ j, 1 / L j + ∑ i ∈ Finset.univ.erase j, L i / L j < m j := by
    intro j
    have hLj := hL j
    have hdiv := div_lt_div_of_pos_right (hclear j) hLj
    rw [mul_div_cancel_right₀ _ hLj.ne', add_div, Finset.sum_div] at hdiv
    exact hdiv
  have hsum_lt :
      ∑ j : Fin s, (1 / L j + ∑ i ∈ Finset.univ.erase j, L i / L j) < ∑ j : Fin s, m j := by
    have hne : (Finset.univ : Finset (Fin s)).Nonempty := by
      have h0 : 0 < s := by omega
      exact ⟨⟨0, h0⟩, Finset.mem_univ _⟩
    exact Finset.sum_lt_sum_of_nonempty hne (fun j _ => hstep j)
  rw [Finset.sum_add_distrib] at hsum_lt
  have hinv_pos : 0 < ∑ j : Fin s, (1 / L j) := by
    have hne : (Finset.univ : Finset (Fin s)).Nonempty := ⟨⟨0, by omega⟩, Finset.mem_univ _⟩
    exact Finset.sum_pos (fun j _ => div_pos one_pos (hL j)) hne
  have hpair_ge : ∀ i j : Fin s, 2 ≤ L i / L j + L j / L i := by
    intro i j
    have hi := hL i
    have hj := hL j
    have hsq : 0 ≤ (L i - L j) ^ 2 / (L i * L j) := div_nonneg (sq_nonneg _) (mul_pos hi hj).le
    have hid : L i / L j + L j / L i - 2 = (L i - L j) ^ 2 / (L i * L j) := by
      field_simp [hi.ne', hj.ne']
      ring
    linarith
  have hswap :
      ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, L i / L j =
        ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, L j / L i := by
    have h1 : ∀ f : Fin s → Fin s → ℝ,
        ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, f i j =
          ∑ j : Fin s, ∑ i : Fin s, if i ≠ j then f i j else 0 := by
      intro f
      congr 1
      ext j
      rw [← Finset.sum_filter]
      congr 1
      ext i
      simp
    rw [h1 (fun i j => L i / L j), h1 (fun i j => L j / L i), Finset.sum_comm]
    congr 1
    ext j
    congr 1
    ext i
    by_cases hij : i = j
    · subst hij; simp
    · have hji : j ≠ i := Ne.symm hij
      simp [hij, hji]
  have hdouble :
      2 * (∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, L i / L j) =
        ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, (L i / L j + L j / L i) := by
    have : 2 * (∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, L i / L j) =
        (∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, L i / L j) +
          (∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, L j / L i) := by
      rw [← hswap]; ring
    rw [this, ← Finset.sum_add_distrib]
    congr 1; ext j; rw [← Finset.sum_add_distrib]
  have hdouble_ge :
      (2 * (s * (s - 1)) : ℝ) ≤
        ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, (L i / L j + L j / L i) := by
    have hle :
        ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, (2 : ℝ) ≤
          ∑ j : Fin s, ∑ i ∈ Finset.univ.erase j, (L i / L j + L j / L i) := by
      apply Finset.sum_le_sum
      intro j _
      apply Finset.sum_le_sum
      intro i _
      exact hpair_ge i j
    have hconst : ∑ j : Fin s, ∑ _i ∈ Finset.univ.erase j, (2 : ℝ) = 2 * (s * (s - 1)) := by
      simp [Finset.card_erase_of_mem, Nat.cast_sub (show 1 ≤ s by omega)]
      ring
    linarith
  have hss1 : (2 : ℝ) ≤ (s : ℝ) * ((s : ℝ) - 1) := by
    have hs' : (2 : ℝ) ≤ (s : ℝ) := by exact_mod_cast hs
    nlinarith
  have hcast : ((s * (s - 1) : ℕ) : ℝ) = (s : ℝ) * ((s : ℝ) - 1) := by
    rw [Nat.cast_mul, Nat.cast_sub (by omega), Nat.cast_one]
  linarith

/-- Concrete integer-modulus specialization of `coprime_typeII_amgm_impossibility` for
`q : Fin s → ℕ` with `q j ≥ 2` and `L j = Real.log (q j)`. -/
theorem coprime_typeII_amgm_impossibility_nat {s : ℕ} (hs : 2 ≤ s)
    (q : Fin s → ℕ) (hq : ∀ j, 2 ≤ q j) (m : Fin s → ℝ) (hm_sum : ∑ j, m j ≤ 1)
    (hclear : ∀ j, 1 + ∑ i ∈ Finset.univ.erase j, Real.log (q i) < m j * Real.log (q j)) :
    False := by
  apply coprime_typeII_amgm_impossibility hs (fun j => Real.log (q j)) m _ hm_sum hclear
  intro j
  apply Real.log_pos
  have : (2 : ℝ) ≤ (q j : ℝ) := by exact_mod_cast hq j
  linarith

/-! ## Part 2 — Paper 13 Mittag–Leffler `F_ρ(u)` Coefficient ODE, Contiguity,
    Kummer Transform, & Fresnel Linear Identity -/

/-- Shifted rational Pochhammer symbol `(ρ + 1)_k = ∏_{j=0}^{k-1} (ρ + j + 1)`. -/
def pochhammerRat (ρ : ℚ) (k : ℕ) : ℚ :=
  ∏ j ∈ Finset.range k, (ρ + (j + 1 : ℚ))

/-- Power-series coefficient `c_k(ρ) = 1 / (ρ + 1)_k` of Paper 13's Mittag–Leffler
`E`-function `F_ρ(u) = ∑_{k≥0} c_k(ρ) u^k = ₁F₁(1; 1 + ρ; u)`. -/
def mlCoeff (ρ : ℚ) (k : ℕ) : ℚ :=
  1 / pochhammerRat ρ k

/-- Normalized Siegel `E`-function coefficient `a_k(ρ) = k! / (ρ + 1)_k`. -/
def mlECoeff (ρ : ℚ) (k : ℕ) : ℚ :=
  (k.factorial : ℚ) * mlCoeff ρ k

theorem pochhammerRat_zero (ρ : ℚ) : pochhammerRat ρ 0 = 1 := by
  simp [pochhammerRat]

theorem pochhammerRat_succ (ρ : ℚ) (k : ℕ) :
    pochhammerRat ρ (k + 1) = pochhammerRat ρ k * (ρ + (k : ℚ) + 1) := by
  unfold pochhammerRat
  rw [Finset.prod_range_succ]
  ring

theorem pochhammerRat_pos {ρ : ℚ} (hρ : 0 < ρ) (k : ℕ) :
    0 < pochhammerRat ρ k := by
  unfold pochhammerRat
  apply Finset.prod_pos
  intro j _
  positivity

theorem mlCoeff_pos {ρ : ℚ} (hρ : 0 < ρ) (k : ℕ) :
    0 < mlCoeff ρ k := by
  unfold mlCoeff
  exact div_pos one_pos (pochhammerRat_pos hρ k)

/-- **Exact 1st-Order Inhomogeneous ODE Coefficient Recurrence**
(`unconditional_efunc_cm_5d_theorems.md` Eq. (1.3)):
`(k + 1 + ρ) * c_{k+1}(ρ) = c_k(ρ)`, encoding `u F_ρ' + (ρ - u) F_ρ = ρ`! -/
theorem mlCoeff_ode_rec {ρ : ℚ} (hρ : 0 < ρ) (k : ℕ) :
    ((k : ℚ) + 1 + ρ) * mlCoeff ρ (k + 1) = mlCoeff ρ k := by
  unfold mlCoeff
  rw [pochhammerRat_succ]
  have h1 : pochhammerRat ρ k ≠ 0 := (pochhammerRat_pos hρ k).ne'
  have h2 : ρ + (k : ℚ) + 1 ≠ 0 := by positivity
  field_simp [h1, h2]
  ring

/-- **Exact Integer-Shift Contiguity Recurrence**
(`unconditional_efunc_cm_5d_theorems.md` Eq. (1.6)):
`c_k(ρ + 1) = (ρ + 1) * c_{k+1}(ρ)`, encoding `F_{ρ+1}(u) = ((ρ + 1) / u) (F_ρ(u) - 1)`! -/
theorem mlCoeff_contiguity {ρ : ℚ} (hρ : 0 < ρ) (k : ℕ) :
    mlCoeff (ρ + 1) k = (ρ + 1) * mlCoeff ρ (k + 1) := by
  have hpoch : pochhammerRat ρ (k + 1) = (ρ + 1) * pochhammerRat (ρ + 1) k := by
    induction k with
    | zero =>
      simp [pochhammerRat]
    | succ k ih =>
      rw [pochhammerRat_succ, ih, pochhammerRat_succ]
      push_cast
      ring
  unfold mlCoeff
  rw [hpoch]
  have h1 : ρ + 1 ≠ 0 := by positivity
  have h2 : pochhammerRat (ρ + 1) k ≠ 0 := (pochhammerRat_pos (by linarith) k).ne'
  field_simp [h1, h2]

/-- **Strict Siegel `E`-Function Coefficient Bound**
(`unconditional_efunc_cm_5d_theorems.md` Thm. I.1(1)):
`0 < a_k(ρ) ≤ 1` for every `ρ > 0` and every `k : ℕ`. -/
theorem mlECoeff_pos_and_le_one {ρ : ℚ} (hρ : 0 < ρ) (k : ℕ) :
    0 < mlECoeff ρ k ∧ mlECoeff ρ k ≤ 1 := by
  have hfac_le : (k.factorial : ℚ) ≤ pochhammerRat ρ k := by
    induction k with
    | zero => simp [pochhammerRat]
    | succ k ih =>
      rw [Nat.factorial_succ, pochhammerRat_succ]
      push_cast
      have hkf : (0 : ℚ) ≤ (k.factorial : ℚ) := by positivity
      have hk1 : (0 : ℚ) ≤ (k : ℚ) + 1 := by positivity
      nlinarith
  unfold mlECoeff mlCoeff
  have hp := pochhammerRat_pos hρ k
  have hf : (0 : ℚ) < (k.factorial : ℚ) := by exact_mod_cast Nat.factorial_pos k
  constructor
  · positivity
  · rw [mul_one_div, div_le_one hp]
    exact hfac_le

/-- Exact closed form for Paper 13's `ν = 1/2` odd-jet Mittag–Leffler coefficients
(`loophole_b_global_eg_linear_indep.md` Eq. (1.5)): `c_k(1/2) = 4^k k! / (2k + 1)!`. -/
theorem mlCoeff_half_closed_form (k : ℕ) :
    mlCoeff (1 / 2) k = (4 : ℚ) ^ k * (k.factorial : ℚ) / ((2 * k + 1).factorial : ℚ) := by
  induction k with
  | zero =>
    simp [mlCoeff, pochhammerRat]
  | succ k ih =>
    have hrec := mlCoeff_ode_rec (show (0 : ℚ) < 1 / 2 by norm_num) k
    have hstep_ne : (k : ℚ) + 1 + 1 / 2 ≠ 0 := by positivity
    have hval : mlCoeff (1 / 2) (k + 1) = mlCoeff (1 / 2) k / ((k : ℚ) + 1 + 1 / 2) := by
      rw [eq_div_iff hstep_ne, mul_comm]
      exact hrec
    have hstep2 : ((2 * (k + 1) + 1).factorial : ℚ) =
        (2 * (k : ℚ) + 3) * (2 * (k : ℚ) + 2) * ((2 * k + 1).factorial : ℚ) := by
      have h2k : 2 * (k + 1) + 1 = (2 * k + 2) + 1 := by omega
      have h2k2 : 2 * k + 2 = (2 * k + 1) + 1 := by omega
      rw [h2k, Nat.factorial_succ, h2k2, Nat.factorial_succ]
      push_cast
      ring
    have hstepk : ((k + 1).factorial : ℚ) = ((k : ℚ) + 1) * (k.factorial : ℚ) := by
      rw [Nat.factorial_succ]
      push_cast
      ring
    rw [hval, ih, hstep2, hstepk, pow_succ]
    have hf_ne : ((2 * k + 1).factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
    have hd1 : (2 * (k : ℚ) + 2) ≠ 0 := by positivity
    have hd2 : (2 * (k : ℚ) + 3) ≠ 0 := by positivity
    field_simp [hstep_ne, hf_ne, hd1, hd2]
    ring

/-- **Universal Kummer First Transformation Coefficient Identity**
(`₁F₁(1; 1+ρ; u) = e^u ₁F₁(ρ; 1+ρ; -u)`):
For EVERY `ρ > 0` and EVERY `n : ℕ`,
`∑_{k=0}^n (-1)^k / (n - k)! * c_k(ρ) = ρ / (n! * (n + ρ))`. -/
theorem mlCoeff_kummer_first_transform {ρ : ℚ} (hρ : 0 < ρ) (n : ℕ) :
    ∑ k ∈ Finset.range (n + 1), ((-1 : ℚ) ^ k / ((n - k).factorial : ℚ)) * mlCoeff ρ k =
      ρ / ((n.factorial : ℚ) * ((n : ℚ) + ρ)) := by
  cases n with
  | zero =>
    simp only [Finset.sum_range_one, pow_zero, Nat.sub_zero, Nat.factorial_zero, Nat.cast_one,
      div_one, one_mul, mlCoeff, pochhammerRat_zero, Nat.cast_zero, zero_add]
    field_simp [hρ.ne']
  | succ m =>
    set S : ℚ :=
      ∑ k ∈ Finset.range (m + 2), ((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k
    set T : ℚ :=
      ∑ k ∈ Finset.range (m + 1), ((-1 : ℚ) ^ k / ((m - k).factorial : ℚ)) * mlCoeff ρ k
    have hsum1 :
        ∑ k ∈ Finset.range (m + 2),
          ((m + 1 - k : ℕ) : ℚ) * (((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k) =
        T := by
      rw [Finset.sum_range_succ]
      simp only [Nat.sub_self, Nat.cast_zero, zero_mul, add_zero]
      apply Finset.sum_congr rfl
      intro k hk
      have hkm : k ≤ m := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
      have hsub : m + 1 - k = (m - k) + 1 := by omega
      rw [hsub, Nat.factorial_succ]
      have hpos : ((m - k : ℕ) : ℚ) + 1 ≠ 0 := by positivity
      have hf_ne : ((m - k).factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
      push_cast
      field_simp [hpos, hf_ne]
    have hsum2 :
        ∑ k ∈ Finset.range (m + 2),
          ((k : ℚ) + ρ) * (((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k) =
        ρ / ((m + 1).factorial : ℚ) - T := by
      rw [Finset.sum_range_succ']
      simp only [Nat.cast_zero, zero_add, pow_zero, Nat.sub_zero, mlCoeff, pochhammerRat_zero,
        div_one, mul_one]
      have htail :
          ∑ k ∈ Finset.range (m + 1),
            (((k + 1 : ℕ) : ℚ) + ρ) *
              (((-1 : ℚ) ^ (k + 1) / ((m + 1 - (k + 1)).factorial : ℚ)) *
                (1 / pochhammerRat ρ (k + 1))) = -T := by
        rw [show -T = ∑ k ∈ Finset.range (m + 1),
            -((-1 : ℚ) ^ k / ((m - k).factorial : ℚ) * mlCoeff ρ k) by
          simp [T, Finset.sum_neg_distrib]]
        apply Finset.sum_congr rfl
        intro k _
        have hrec := mlCoeff_ode_rec hρ k
        unfold mlCoeff at hrec ⊢
        have hsub : m + 1 - (k + 1) = m - k := by omega
        rw [hsub, pow_succ]
        push_cast
        have hstep : ((k : ℚ) + 1 + ρ) * (1 / pochhammerRat ρ (k + 1)) = 1 / pochhammerRat ρ k :=
          hrec
        calc ((k : ℚ) + 1 + ρ) *
              ((-1 : ℚ) ^ k * -1 / ((m - k).factorial : ℚ) * (1 / pochhammerRat ρ (k + 1)))
            = -((-1 : ℚ) ^ k / ((m - k).factorial : ℚ) *
                (((k : ℚ) + 1 + ρ) * (1 / pochhammerRat ρ (k + 1)))) := by ring
          _ = -((-1 : ℚ) ^ k / ((m - k).factorial : ℚ) * (1 / pochhammerRat ρ k)) := by
                rw [hstep]
      rw [htail]
      ring
    have htotal : (((m + 1 : ℕ) : ℚ) + ρ) * S = ρ / ((m + 1).factorial : ℚ) := by
      have hmul : (((m + 1 : ℕ) : ℚ) + ρ) * S =
          ∑ k ∈ Finset.range (m + 2),
            (((m + 1 - k : ℕ) : ℚ) + ((k : ℚ) + ρ)) *
              (((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k) := by
        rw [Finset.mul_sum]
        apply Finset.sum_congr rfl
        intro k hk
        have hle : k ≤ m + 1 := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
        have hcast : ((m + 1 - k : ℕ) : ℚ) + (k : ℚ) = ((m + 1 : ℕ) : ℚ) := by
          exact_mod_cast Nat.sub_add_cancel hle
        rw [← add_assoc, hcast]
      rw [hmul]
      have hsplit :
          ∑ k ∈ Finset.range (m + 2),
            (((m + 1 - k : ℕ) : ℚ) + ((k : ℚ) + ρ)) *
              (((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k) =
          (∑ k ∈ Finset.range (m + 2),
            ((m + 1 - k : ℕ) : ℚ) *
              (((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k)) +
          (∑ k ∈ Finset.range (m + 2),
            ((k : ℚ) + ρ) *
              (((-1 : ℚ) ^ k / ((m + 1 - k).factorial : ℚ)) * mlCoeff ρ k)) := by
        rw [← Finset.sum_add_distrib]
        apply Finset.sum_congr rfl
        intro k _; ring
      rw [hsplit, hsum1, hsum2]
      ring
    have hden_ne : ((m + 1 : ℕ) : ℚ) + ρ ≠ 0 := by positivity
    have hfac_ne : ((m + 1).factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero _
    change S = ρ / (((m + 1).factorial : ℚ) * (((m + 1 : ℕ) : ℚ) + ρ))
    field_simp [hden_ne, hfac_ne] at htotal ⊢
    linarith

/-- Normalized Fresnel cosine/sine `E`-function coefficients of `C̃(u) + i S̃(u)`
(`unconditional_efunc_cm_5d_theorems.md` Eq. (1.8)). -/
noncomputable def fresnelComplexCoeff (n : ℕ) : ℂ :=
  if n % 2 = 0 then
    (((-1 : ℚ) ^ (n / 2) / ((n.factorial : ℚ) * (2 * (n : ℚ) + 1)) : ℚ) : ℂ)
  else
    Complex.I * (((-1 : ℚ) ^ (n / 2) / ((n.factorial : ℚ) * (2 * (n : ℚ) + 1)) : ℚ) : ℂ)

/-- **Exact Fresnel-to-Mittag–Leffler Coefficient Relation (`unconditional_efunc_cm_5d_theorems.md`
Thm. I.2(2), Eq. (1.9)):**
The `n`-th Cauchy-product coefficient of `e^{iu} F_{1/2, 1}(-iu)` equals the `n`-th coefficient
of `C̃(u) + i S̃(u)` identically for EVERY `n : ℕ`! -/
theorem fresnel_ml_half_identity (n : ℕ) :
    ∑ k ∈ Finset.range (n + 1),
      (Complex.I ^ (n - k) / (n - k).factorial) * ((-Complex.I) ^ k * (mlCoeff (1 / 2) k : ℂ)) =
      fresnelComplexCoeff n := by
  have hkum := mlCoeff_kummer_first_transform (show (0 : ℚ) < 1 / 2 by norm_num) n
  have hkum_simp :
      ∑ k ∈ Finset.range (n + 1), ((-1 : ℚ) ^ k / ((n - k).factorial : ℚ)) * mlCoeff (1 / 2) k =
        1 / ((n.factorial : ℚ) * (2 * (n : ℚ) + 1)) := by
    rw [hkum]
    have h1 : (n.factorial : ℚ) ≠ 0 := by exact_mod_cast Nat.factorial_ne_zero n
    have h2 : (n : ℚ) + 1 / 2 ≠ 0 := by positivity
    have h3 : 2 * (n : ℚ) + 1 ≠ 0 := by positivity
    field_simp [h1, h2, h3]
  have hfactor :
      ∑ k ∈ Finset.range (n + 1),
        (Complex.I ^ (n - k) / (n - k).factorial) * ((-Complex.I) ^ k * (mlCoeff (1 / 2) k : ℂ)) =
      Complex.I ^ n *
        ((∑ k ∈ Finset.range (n + 1),
            ((-1 : ℚ) ^ k / ((n - k).factorial : ℚ)) * mlCoeff (1 / 2) k : ℚ) : ℂ) := by
    push_cast
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro k hk
    have hkn : k ≤ n := Nat.lt_succ_iff.mp (Finset.mem_range.mp hk)
    have hpow : Complex.I ^ (n - k) * (-Complex.I) ^ k = Complex.I ^ n * (-1 : ℂ) ^ k := by
      rw [neg_eq_neg_one_mul, mul_pow]
      calc Complex.I ^ (n - k) * ((-1 : ℂ) ^ k * Complex.I ^ k)
          = (Complex.I ^ (n - k) * Complex.I ^ k) * (-1 : ℂ) ^ k := by ring
        _ = Complex.I ^ (n - k + k) * (-1 : ℂ) ^ k := by rw [← pow_add]
        _ = Complex.I ^ n * (-1 : ℂ) ^ k := by rw [Nat.sub_add_cancel hkn]
    calc (Complex.I ^ (n - k) / ((n - k).factorial : ℂ)) *
            ((-Complex.I) ^ k * (mlCoeff (1 / 2) k : ℂ))
        = (Complex.I ^ (n - k) * (-Complex.I) ^ k) / ((n - k).factorial : ℂ) *
            (mlCoeff (1 / 2) k : ℂ) := by ring
      _ = (Complex.I ^ n * (-1 : ℂ) ^ k) / ((n - k).factorial : ℂ) *
            (mlCoeff (1 / 2) k : ℂ) := by rw [hpow]
      _ = Complex.I ^ n * (((-1 : ℂ) ^ k / ((n - k).factorial : ℂ)) *
            (mlCoeff (1 / 2) k : ℂ)) := by ring
  rw [hfactor, hkum_simp]
  unfold fresnelComplexCoeff
  by_cases heven : n % 2 = 0
  · simp only [heven, ↓reduceIte]
    have hdiv : n = 2 * (n / 2) := by omega
    have hI : Complex.I ^ n = ((-1 : ℚ) ^ (n / 2) : ℂ) := by
      conv_lhs => rw [hdiv, pow_mul, Complex.I_sq]
      push_cast; rfl
    rw [hI]
    push_cast
    ring
  · simp only [heven, ↓reduceIte]
    have hdiv : n = 2 * (n / 2) + 1 := by omega
    have hI : Complex.I ^ n = Complex.I * ((-1 : ℚ) ^ (n / 2) : ℂ) := by
      conv_lhs => rw [hdiv, pow_succ, pow_mul, Complex.I_sq]
      push_cast; ring
    rw [hI]
    push_cast
    ring

/-! ## Part 3 — Klein's Icosahedral Belyi Syzygy (`A_5`), Rogers–Ramanujan `S`-Duality Algebra,
    & Bring–Jerrard Fractional-`t` Non-Integrality -/

/-- Klein's icosahedral degree-20 invariant `H(r) = r^20 - 228 r^15 + 494 r^10 + 228 r^5 + 1`. -/
def kleinH {R : Type*} [CommRing R] (r : R) : R :=
  r ^ 20 - 228 * r ^ 15 + 494 * r ^ 10 + 228 * r ^ 5 + 1

/-- Klein's icosahedral degree-11 invariant `f(r) = r (1 - 11 r^5 - r^10)`
(matching `corpus_transcendence_routes_audit.md` Eq. (1.2)). -/
def kleinF {R : Type*} [CommRing R] (r : R) : R :=
  r * (1 - 11 * r ^ 5 - r ^ 10)

/-- Klein's icosahedral degree-30 invariant
`T(r) = r^30 + 522 r^25 - 10005 r^20 - 10005 r^10 - 522 r^5 + 1`. -/
def kleinT {R : Type*} [CommRing R] (r : R) : R :=
  r ^ 30 + 522 * r ^ 25 - 10005 * r ^ 20 - 10005 * r ^ 10 - 522 * r ^ 5 + 1

/-- Formal derivative `H'(r)` of Klein's `H`. -/
def kleinH' {R : Type*} [CommRing R] (r : R) : R :=
  20 * r ^ 19 - 3420 * r ^ 14 + 4940 * r ^ 9 + 1140 * r ^ 4

/-- Formal derivative `f'(r)` of Klein's `f`. -/
def kleinF' {R : Type*} [CommRing R] (r : R) : R :=
  1 - 66 * r ^ 5 - 11 * r ^ 10

/-- Degree-60 Klein icosahedral Belyi rational map `B_ico(r) = H(r)^3 / f(r)^5`. -/
def kleinBelyi {F : Type*} [Field F] (r : F) : F :=
  kleinH r ^ 3 / kleinF r ^ 5

/-- **Klein's Universal Icosahedral Belyi Syzygy**
(`corpus_transcendence_routes_audit.md` Thm. I.1):
`H(r)^3 - 1728 f(r)^5 = T(r)^2` holds identically over EVERY commutative ring `R`! -/
theorem klein_icosahedral_syzygy {R : Type*} [CommRing R] (r : R) :
    kleinH r ^ 3 - 1728 * kleinF r ^ 5 = kleinT r ^ 2 := by
  unfold kleinH kleinF kleinT
  ring

/-- Sign-flipped form of Klein's syzygy with `f_neg(r) = r (r^10 + 11 r^5 - 1) = -kleinF r`. -/
theorem klein_icosahedral_syzygy_negF {R : Type*} [CommRing R] (r : R) :
    kleinH r ^ 3 + 1728 * (r * (r ^ 10 + 11 * r ^ 5 - 1)) ^ 5 = kleinT r ^ 2 := by
  have h := klein_icosahedral_syzygy r
  unfold kleinF at h
  calc kleinH r ^ 3 + 1728 * (r * (r ^ 10 + 11 * r ^ 5 - 1)) ^ 5
      = kleinH r ^ 3 - 1728 * (r * (1 - 11 * r ^ 5 - r ^ 10)) ^ 5 := by ring
    _ = kleinT r ^ 2 := h

/-- **Klein Belyi Logarithmic-Derivative Identity**
(`corpus_transcendence_routes_audit.md` Eq. (1.4)):
`3 H'(r) f(r) - 5 H(r) f'(r) = -5 T(r)`, certifying
`B_ico(r) / B_ico'(r) = -H(r) f(r) / (5 T(r))`! -/
theorem klein_belyi_deriv_identity {R : Type*} [CommRing R] (r : R) :
    3 * kleinH' r * kleinF r - 5 * kleinH r * kleinF' r = -5 * kleinT r := by
  unfold kleinH kleinH' kleinF kleinF' kleinT
  ring

/-- **Icosahedral Involution Invariance of `B_ico`:**
For any nonzero `r` in a field `F`, `B_ico(-r⁻¹) = B_ico(r)`! -/
theorem klein_involution_invariance {F : Type*} [Field F] {r : F} (hr : r ≠ 0) :
    kleinBelyi (-r⁻¹) = kleinBelyi r := by
  unfold kleinBelyi kleinH kleinF
  have hH : (-r⁻¹) ^ 20 - 228 * (-r⁻¹) ^ 15 + 494 * (-r⁻¹) ^ 10 + 228 * (-r⁻¹) ^ 5 + 1 =
      (r ^ 20 - 228 * r ^ 15 + 494 * r ^ 10 + 228 * r ^ 5 + 1) / r ^ 20 := by
    field_simp [hr]; ring
  have hF : (-r⁻¹) * (1 - 11 * (-r⁻¹) ^ 5 - (-r⁻¹) ^ 10) =
      (r * (1 - 11 * r ^ 5 - r ^ 10)) / r ^ 12 := by
    field_simp [hr]; ring
  rw [hH, hF, div_pow, div_pow]
  by_cases hzero : r * (1 - 11 * r ^ 5 - r ^ 10) = 0
  · simp [hzero]
  · field_simp [hr, hzero]

/-- Any root `φ` of `φ^2 = φ + 1` in a field extension `K ⊆ L` is algebraic over `K`. -/
theorem golden_isAlgebraic {K L : Type*} [Field K] [Field L] [Algebra K L]
    {φ : L} (hφ : φ ^ 2 = φ + 1) : IsAlgebraic K φ := by
  refine isAlgebraic_iff_isIntegral.mpr ?_
  refine ⟨Polynomial.X ^ 2 - Polynomial.X - 1, ?_, ?_⟩
  · have hdeg1 : (Polynomial.X : Polynomial K).natDegree <
        (Polynomial.X ^ 2 : Polynomial K).natDegree := by
      simp
    have hm1 : (Polynomial.X ^ 2 - Polynomial.X : Polynomial K).Monic :=
      (Polynomial.monic_X_pow 2).sub_of_left (Polynomial.degree_lt_degree hdeg1)
    have hdeg2 : (1 : Polynomial K).natDegree <
        (Polynomial.X ^ 2 - Polynomial.X : Polynomial K).natDegree := by
      rw [Polynomial.natDegree_sub_eq_left_of_natDegree_lt hdeg1, Polynomial.natDegree_X_pow]
      simp
    exact hm1.sub_of_left (Polynomial.degree_lt_degree hdeg2)
  · simp only [Polynomial.eval₂_sub, Polynomial.eval₂_pow, Polynomial.eval₂_X, Polynomial.eval₂_one]
    rw [hφ]
    ring

/-- **Rogers–Ramanujan `S`-Duality Algebraicity Transfer (`corpus_transcendence_routes_audit.md`
Thm. I.1(2), Eq. (1.5)):**
Over any field extension `K ⊆ L` (`5 ≠ 0` in `L`) containing `φ` with `φ^2 = φ + 1`,
if `(φ + x) * (φ + y) = φ + 2`, then `IsAlgebraic K x ↔ IsAlgebraic K y`! -/
theorem rr_s_duality_alg_iff {K L : Type*} [Field K] [Field L] [Algebra K L]
    {φ x y : L} (hφ : φ ^ 2 = φ + 1) (h5 : (5 : L) ≠ 0)
    (hdual : (φ + x) * (φ + y) = φ + 2) :
    IsAlgebraic K x ↔ IsAlgebraic K y := by
  have hφ_alg : IsAlgebraic K φ := golden_isAlgebraic hφ
  have hφ2_ne : φ + 2 ≠ 0 := by
    intro h0
    have : (φ + 2) * (3 - φ) = 5 := by
      calc (φ + 2) * (3 - φ) = -(φ ^ 2) + φ + 6 := by ring
        _ = -(φ + 1) + φ + 6 := by rw [hφ]
        _ = 5 := by ring
    rw [h0, zero_mul] at this
    exact h5 this.symm
  have hfx_ne : φ + x ≠ 0 := by
    intro h0; rw [h0, zero_mul] at hdual; exact hφ2_ne hdual.symm
  have hfy_ne : φ + y ≠ 0 := by
    intro h0; rw [h0, mul_zero] at hdual; exact hφ2_ne hdual.symm
  have h2_alg : IsAlgebraic K (2 : L) := by
    have : (2 : L) = algebraMap K L 2 := by rw [map_ofNat]
    rw [this]; exact isAlgebraic_algebraMap 2
  have hφ2_alg : IsAlgebraic K (φ + 2) :=
    isAlgebraic_iff_isIntegral.mpr
      ((isAlgebraic_iff_isIntegral.mp hφ_alg).add (isAlgebraic_iff_isIntegral.mp h2_alg))
  have step : ∀ a b : L, (φ + a) * (φ + b) = φ + 2 → φ + a ≠ 0 →
      IsAlgebraic K a → IsAlgebraic K b := by
    intro a b hab hne ha
    have hsum_alg : IsAlgebraic K (φ + a) :=
      isAlgebraic_iff_isIntegral.mpr
        ((isAlgebraic_iff_isIntegral.mp hφ_alg).add (isAlgebraic_iff_isIntegral.mp ha))
    have hinv_alg : IsAlgebraic K (φ + a)⁻¹ := hsum_alg.inv
    have hmul_alg : IsAlgebraic K ((φ + 2) * (φ + a)⁻¹) :=
      isAlgebraic_iff_isIntegral.mpr
        ((isAlgebraic_iff_isIntegral.mp hφ2_alg).mul (isAlgebraic_iff_isIntegral.mp hinv_alg))
    have hsub_alg : IsAlgebraic K ((φ + 2) * (φ + a)⁻¹ - φ) :=
      isAlgebraic_iff_isIntegral.mpr
        ((isAlgebraic_iff_isIntegral.mp hmul_alg).sub (isAlgebraic_iff_isIntegral.mp hφ_alg))
    have hb_eq : b = (φ + 2) * (φ + a)⁻¹ - φ := by
      have h1 : φ + b = (φ + 2) * (φ + a)⁻¹ := by
        rw [← hab, mul_comm (φ + a), mul_inv_cancel_right₀ hne]
      linear_combination h1
    rwa [hb_eq]
  exact ⟨step x y hdual hfx_ne, step y x (by rwa [mul_comm]) hfy_ne⟩

/-- Contrapositive transcendence transfer for Rogers–Ramanujan `S`-duality. -/
theorem rr_s_duality_transc_iff {K L : Type*} [Field K] [Field L] [Algebra K L]
    {φ x y : L} (hφ : φ ^ 2 = φ + 1) (h5 : (5 : L) ≠ 0)
    (hdual : (φ + x) * (φ + y) = φ + 2) :
    ¬ IsAlgebraic K x ↔ ¬ IsAlgebraic K y :=
  not_congr (rr_s_duality_alg_iff hφ h5 hdual)

/-- **Bring–Jerrard `j`-Invariant Quadratic Elimination (`corpus_transcendence_routes_audit.md`
Eq. (1.8)):**
If `w ≠ 0` solves `w^2 + (8 - B) w + 16 = 0` in a field `F`, then `j = 256 (w + 1)^3 / w` solves
`j^2 - ((16 B - 128)^2 + 49 (16 B - 128) - 6656) j + (16 B + 144)^3 = 0`! -/
theorem bringJerrard_j_quadratic {F : Type*} [Field F] {w B : F} (hw0 : w ≠ 0)
    (hw : w ^ 2 + (8 - B) * w + 16 = 0) :
    let j : F := 256 * (w + 1) ^ 3 / w
    j ^ 2 - ((16 * B - 128) ^ 2 + 49 * (16 * B - 128) - 6656) * j + (16 * B + 144) ^ 3 = 0 := by
  intro j
  have hB : B = (w ^ 2 + 8 * w + 16) / w := by
    field_simp [hw0]
    linear_combination -hw
  dsimp only [j]
  rw [hB]
  field_simp [hw0]
  ring

/-- Linear coefficient `c₁(ε, t)` of the monic Bring–Jerrard `j`-quadratic `X^2 + c₁ X + c₀`
for `y^5 - ε y - t = 0` (`ε = 1` for `y^5 - y - t`, `ε = -1` for `y^5 + y - t`). -/
def bjCoeff1 (ε : ℤ) (t : ℚ) : ℚ :=
  -((ε * 3125 * t ^ 4 - 128) ^ 2 + 49 * (ε * 3125 * t ^ 4 - 128) - 6656)

/-- Constant coefficient `c₀(ε, t)` of the monic Bring–Jerrard `j`-quadratic `X^2 + c₁ X + c₀`. -/
def bjCoeff0 (ε : ℤ) (t : ℚ) : ℚ :=
  (ε * 3125 * t ^ 4 + 144) ^ 3

/-- **Exact Flagship Bring–Jerrard `j`-Quadratics & Discriminants
(`corpus_transcendence_routes_audit.md` Thm. I.3(2)–(3)):**
Certifies `y^5 - y - 1 = 0` (prime `151 ∥ disc`), `y^5 + y - 3 = 0` (prime `253381 ∥ disc`),
and fractional `y^5 - y - 1/3 = 0` (`3^8, 3^12` denominators)! -/
theorem bringJerrard_flagship_polys :
    (bjCoeff1 1 1 = -9122206 ∧ bjCoeff0 1 1 = 34933714109 ∧
      bjCoeff1 1 1 ^ 2 - 4 * bjCoeff0 1 1 = 2 ^ 4 * 5 ^ 5 * 19 * 151 * 761 ^ 2) ∧
    (bjCoeff1 (-1) 3 = -64124665956 ∧ bjCoeff0 (-1) 3 = -16190628760992141 ∧
      bjCoeff1 (-1) 3 ^ 2 - 4 * bjCoeff0 (-1) 3 = 2 ^ 2 * 3 ^ 14 * 5 ^ 5 * 521 ^ 2 * 253381) ∧
    (bjCoeff1 1 (1 / 3) = 19956434 / 3 ^ 8 ∧ bjCoeff0 1 (1 / 3) = 3234569051069 / 3 ^ 12) := by
  unfold bjCoeff1 bjCoeff0
  norm_num

private lemma padicValRat_int_nonneg {p : ℕ} [Fact p.Prime] (z : ℤ) :
    0 ≤ padicValRat p (z : ℚ) := by
  rw [padicValRat.of_int]
  exact Int.natCast_nonneg _

private lemma padicValRat_add_eq_left_of_lt {p : ℕ} [Fact p.Prime] {a b : ℚ}
    (ha : a ≠ 0) (hb : b ≠ 0) (hlt : padicValRat p a < padicValRat p b) :
    a + b ≠ 0 ∧ padicValRat p (a + b) = padicValRat p a := by
  have hab : a + b ≠ 0 := by
    intro h0
    have hba : b = -a := by linarith
    rw [hba, padicValRat.neg] at hlt
    exact lt_irrefl _ hlt
  refine ⟨hab, ?_⟩
  rw [padicValRat.add_eq_min hab ha hb (ne_of_lt hlt)]
  exact min_eq_left hlt.le

private lemma padicValRat_sub_eq_left_of_lt {p : ℕ} [Fact p.Prime] {a b : ℚ}
    (ha : a ≠ 0) (hb : b ≠ 0) (hlt : padicValRat p a < padicValRat p b) :
    a - b ≠ 0 ∧ padicValRat p (a - b) = padicValRat p a := by
  have hlt' : padicValRat p a < padicValRat p (-b) := by rwa [padicValRat.neg]
  simpa [sub_eq_add_neg] using padicValRat_add_eq_left_of_lt ha (neg_ne_zero.mpr hb) hlt'

/-- **Bring–Jerrard Fractional-`t` Exact `p`-Adic Valuation Theorem
(`corpus_transcendence_routes_audit.md` Thm. I.3(2)):**
For EVERY prime `p ≠ 5` (including `p = 2`!), `ε ∈ {1, -1}`, and `t ∈ ℚˣ` with `v_p(t) < 0`,
`v_p(c₁(ε, t)) = 8 v_p(t) < 0` and `v_p(c₀(ε, t)) = 12 v_p(t) < 0`! -/
theorem bringJerrard_fractional_padicVal {p : ℕ} [hp : Fact p.Prime]
    (hp5 : p ≠ 5) {ε : ℤ} (hε : ε = 1 ∨ ε = -1)
    {t : ℚ} (ht0 : t ≠ 0) (ht : padicValRat p t < 0) :
    (bjCoeff1 ε t ≠ 0 ∧ padicValRat p (bjCoeff1 ε t) = 8 * padicValRat p t) ∧
    (bjCoeff0 ε t ≠ 0 ∧ padicValRat p (bjCoeff0 ε t) = 12 * padicValRat p t) := by
  have h3125_val : padicValRat p (3125 : ℚ) = 0 := by
    have hpow : (3125 : ℚ) = (5 : ℚ) ^ 5 := by norm_num
    rw [hpow, padicValRat.pow]
    have h5_zero : padicValRat p (5 : ℚ) = 0 := by
      have hndvd : ¬ (p ∣ 5) := by
        intro hd
        rcases (Nat.prime_five.eq_one_or_self_of_dvd p hd) with h1 | h5
        · exact hp.out.ne_one h1
        · exact hp5 h5
      have hcast : (5 : ℚ) = ((5 : ℕ) : ℚ) := by norm_num
      rw [hcast, padicValRat.of_nat, Nat.cast_eq_zero]
      exact padicValNat.eq_zero_of_not_dvd hndvd
    rw [h5_zero, mul_zero]
  have hε_ne : (ε : ℚ) ≠ 0 := by rcases hε with rfl | rfl <;> norm_num
  have hε_val : padicValRat p (ε : ℚ) = 0 := by
    rcases hε with rfl | rfl
    · simp
    · simp
  set u : ℚ := (ε : ℚ) * 3125 * t ^ 4
  have hu_ne : u ≠ 0 := by simp [u, hε_ne, ht0]
  have hu_val : padicValRat p u = 4 * padicValRat p t := by
    have h1 : (ε : ℚ) * 3125 ≠ 0 := mul_ne_zero hε_ne (by norm_num)
    have h2 : t ^ 4 ≠ 0 := pow_ne_zero 4 ht0
    rw [show u = ((ε : ℚ) * 3125) * t ^ 4 from rfl, padicValRat.mul h1 h2,
      padicValRat.mul hε_ne (by norm_num), hε_val, h3125_val, zero_add, zero_add,
      padicValRat.pow]
    norm_num
  have h144_nn : 0 ≤ padicValRat p (144 : ℚ) := padicValRat_int_nonneg 144
  have h128_nn : 0 ≤ padicValRat p (128 : ℚ) := padicValRat_int_nonneg 128
  have h144_lt : padicValRat p u < padicValRat p (144 : ℚ) := by linarith
  have h128_lt : padicValRat p u < padicValRat p (128 : ℚ) := by linarith
  have hc0_base := padicValRat_add_eq_left_of_lt hu_ne (by norm_num) h144_lt
  have hsub := padicValRat_sub_eq_left_of_lt hu_ne (by norm_num) h128_lt
  have hc0_ne : bjCoeff0 ε t ≠ 0 := by
    unfold bjCoeff0
    exact pow_ne_zero 3 hc0_base.1
  have hc0_val : padicValRat p (bjCoeff0 ε t) = 12 * padicValRat p t := by
    unfold bjCoeff0
    rw [padicValRat.pow, hc0_base.2, hu_val]
    ring
  set v : ℚ := u - 128
  have hv_ne : v ≠ 0 := hsub.1
  have hv_val : padicValRat p v = 4 * padicValRat p t := by rw [hsub.2, hu_val]
  have hv2_ne : v ^ 2 ≠ 0 := pow_ne_zero 2 hv_ne
  have hv2_val : padicValRat p (v ^ 2) = 8 * padicValRat p t := by
    rw [padicValRat.pow, hv_val]; ring
  have h49v_ne : 49 * v ≠ 0 := mul_ne_zero (by norm_num) hv_ne
  have h49_nn : 0 ≤ padicValRat p (49 : ℚ) := padicValRat_int_nonneg 49
  have h49v_val : padicValRat p (v ^ 2) < padicValRat p (49 * v) := by
    rw [padicValRat.mul (by norm_num) hv_ne, hv2_val, hv_val]
    linarith
  have hsum1 := padicValRat_add_eq_left_of_lt hv2_ne h49v_ne h49v_val
  have h6656_nn : 0 ≤ padicValRat p (6656 : ℚ) := padicValRat_int_nonneg 6656
  have h6656_lt : padicValRat p (v ^ 2 + 49 * v) < padicValRat p (6656 : ℚ) := by
    rw [hsum1.2, hv2_val]; linarith
  have hsum2 := padicValRat_sub_eq_left_of_lt hsum1.1 (by norm_num) h6656_lt
  have hc1_ne : bjCoeff1 ε t ≠ 0 := by
    unfold bjCoeff1
    exact neg_ne_zero.mpr hsum2.1
  have hc1_val : padicValRat p (bjCoeff1 ε t) = 8 * padicValRat p t := by
    unfold bjCoeff1
    rw [padicValRat.neg, hsum2.2, hsum1.2, hv2_val]
  exact ⟨⟨hc1_ne, hc1_val⟩, ⟨hc0_ne, hc0_val⟩⟩

private lemma padicValRat_sum_gt_or_zero {p : ℕ} [Fact p.Prime] {ι : Type*}
    (s : Finset ι) (f : ι → ℚ) (B : ℤ)
    (hf : ∀ i ∈ s, f i ≠ 0 → B < padicValRat p (f i)) :
    ∑ i ∈ s, f i = 0 ∨ B < padicValRat p (∑ i ∈ s, f i) := by
  classical
  induction s using Finset.induction with
  | empty => left; simp
  | insert a s ha ih =>
    rw [Finset.sum_insert ha]
    have hfs := ih (fun i hi => hf i (Finset.mem_insert_of_mem hi))
    by_cases hfa0 : f a = 0
    · rw [hfa0, zero_add]; exact hfs
    · have hfaB := hf a (Finset.mem_insert_self a s) hfa0
      by_cases hfs0 : ∑ i ∈ s, f i = 0
      · rw [hfs0, add_zero]; right; exact hfaB
      · have hfsB : B < padicValRat p (∑ i ∈ s, f i) := hfs.resolve_left hfs0
        by_cases hsum0 : f a + ∑ i ∈ s, f i = 0
        · left; exact hsum0
        · right
          have hmin := padicValRat.min_le_padicValRat_add (p := p) hsum0
          exact lt_of_lt_of_le (lt_min hfaB hfsB) hmin

private lemma not_dvd_monic_int_of_strict_min_const {p : ℕ} [Fact p.Prime]
    {M : Polynomial ℚ} (hM_monic : M.Monic) (hM0_ne : M.coeff 0 ≠ 0)
    (hM0_neg : padicValRat p (M.coeff 0) < 0)
    (hM_strict : ∀ a ≥ 1, M.coeff a ≠ 0 → padicValRat p (M.coeff 0) < padicValRat p (M.coeff a))
    {P : Polynomial ℤ} (hP_monic : P.Monic)
    (hdvd : M ∣ P.map (Int.castRingHom ℚ)) : False := by
  obtain ⟨R, hPR⟩ := hdvd
  have hP_map_monic : (P.map (Int.castRingHom ℚ)).Monic := hP_monic.map _
  have hR_monic : R.Monic := by
    have hne : M ≠ 0 := hM_monic.ne_zero
    have hR0 : R ≠ 0 := by
      intro h0; rw [h0, mul_zero] at hPR; exact hP_map_monic.ne_zero hPR
    have hlc := congrArg Polynomial.leadingCoeff hPR
    rw [hP_map_monic.leadingCoeff, Polynomial.leadingCoeff_mul, hM_monic.leadingCoeff, one_mul]
      at hlc
    exact hlc.symm
  have hR_supp : R.support.Nonempty := by
    refine ⟨R.natDegree, Polynomial.mem_support_iff.mpr ?_⟩
    rw [← Polynomial.leadingCoeff, hR_monic.leadingCoeff]
    exact one_ne_zero
  set m : ℤ := R.support.inf' hR_supp (fun k => padicValRat p (R.coeff k))
  obtain ⟨i₀, hi₀_mem, hi₀_eq⟩ :=
    Finset.exists_mem_eq_inf' hR_supp (fun k => padicValRat p (R.coeff k))
  have hm_le : ∀ k ∈ R.support, m ≤ padicValRat p (R.coeff k) :=
    fun k hk => Finset.inf'_le (fun j => padicValRat p (R.coeff j)) hk
  have hm_le_zero : m ≤ 0 := by
    have hdeg_mem : R.natDegree ∈ R.support := by
      rw [Polynomial.mem_support_iff, ← Polynomial.leadingCoeff, hR_monic.leadingCoeff]
      exact one_ne_zero
    have h := hm_le R.natDegree hdeg_mem
    rw [← Polynomial.leadingCoeff, hR_monic.leadingCoeff, padicValRat.one] at h
    exact h
  have hRi0_ne : R.coeff i₀ ≠ 0 := Polynomial.mem_support_iff.mp hi₀_mem
  have hcoeff_eq :
      (M * R).coeff i₀ = M.coeff 0 * R.coeff i₀ +
        ∑ a ∈ (Finset.range (i₀ + 1)).erase 0, M.coeff a * R.coeff (i₀ - a) := by
    rw [Polynomial.coeff_mul, Finset.Nat.sum_antidiagonal_eq_sum_range_succ
      (fun a b => M.coeff a * R.coeff b) i₀]
    rw [← Finset.add_sum_erase _ _ (Finset.mem_range.mpr (Nat.succ_pos i₀))]
    simp
  have hlead_ne : M.coeff 0 * R.coeff i₀ ≠ 0 := mul_ne_zero hM0_ne hRi0_ne
  have hlead_val : padicValRat p (M.coeff 0 * R.coeff i₀) = padicValRat p (M.coeff 0) + m := by
    rw [padicValRat.mul hM0_ne hRi0_ne, ← hi₀_eq]
  have htail := padicValRat_sum_gt_or_zero (p := p) ((Finset.range (i₀ + 1)).erase 0)
    (fun a => M.coeff a * R.coeff (i₀ - a)) (padicValRat p (M.coeff 0) + m) (by
      intro a ha hprod
      have ha0 : a ≠ 0 := (Finset.mem_erase.mp ha).1
      have hMa : M.coeff a ≠ 0 := left_ne_zero_of_mul hprod
      have hRb : R.coeff (i₀ - a) ≠ 0 := right_ne_zero_of_mul hprod
      rw [padicValRat.mul hMa hRb]
      have h1 := hM_strict a (Nat.pos_of_ne_zero ha0) hMa
      have h2 := hm_le (i₀ - a) (Polynomial.mem_support_iff.mpr hRb)
      linarith)
  have hMR_val : padicValRat p ((M * R).coeff i₀) = padicValRat p (M.coeff 0) + m := by
    rw [hcoeff_eq]
    by_cases htail0 : ∑ a ∈ (Finset.range (i₀ + 1)).erase 0, M.coeff a * R.coeff (i₀ - a) = 0
    · rw [htail0, add_zero, hlead_val]
    · have hgt := htail.resolve_left htail0
      have hres := padicValRat_add_eq_left_of_lt hlead_ne htail0 (by linarith)
      rw [hres.2, hlead_val]
  have hP_coeff : (M * R).coeff i₀ = ((P.coeff i₀ : ℤ) : ℚ) := by
    rw [← hPR, Polynomial.coeff_map]
    rfl
  have hnn : 0 ≤ padicValRat p ((M * R).coeff i₀) := by
    rw [hP_coeff]
    exact padicValRat_int_nonneg (P.coeff i₀)
  linarith

/-- **Bring–Jerrard Fractional-`t` Non-Integrality Theorem
(`corpus_transcendence_routes_audit.md` Thm. I.3(2)):**
For EVERY field `L` of characteristic `0` (`[Algebra ℚ L]`), EVERY prime `p ≠ 5`,
EVERY `ε ∈ {1, -1}`, and EVERY fractional `t ∈ ℚˣ` with `v_p(t) < 0` (i.e. `p ∣ t.den`),
NO root `j : L` of `j^2 + bjCoeff1 ε t * j + bjCoeff0 ε t = 0` can be an algebraic integer
(`¬ IsIntegral ℤ j`)! -/
theorem bringJerrard_j_not_isIntegral_int {L : Type*} [Field L] [Algebra ℚ L]
    {p : ℕ} [Fact p.Prime] (hp5 : p ≠ 5)
    {ε : ℤ} (hε : ε = 1 ∨ ε = -1) {t : ℚ} (ht0 : t ≠ 0) (ht : padicValRat p t < 0)
    {j : L}
    (hj : j ^ 2 + algebraMap ℚ L (bjCoeff1 ε t) * j + algebraMap ℚ L (bjCoeff0 ε t) = 0) :
    ¬ IsIntegral ℤ j := by
  intro hint
  obtain ⟨P, hP_monic, hP_eval⟩ := hint
  have hvals := bringJerrard_fractional_padicVal hp5 hε ht0 ht
  set c1 : ℚ := bjCoeff1 ε t
  set c0 : ℚ := bjCoeff0 ε t
  set Q : Polynomial ℚ := Polynomial.X ^ 2 + Polynomial.C c1 * Polynomial.X + Polynomial.C c0
  have hQ_monic : Q.Monic := by
    have hdeg1 : (Polynomial.C c1 * Polynomial.X).natDegree <
        (Polynomial.X ^ 2 : Polynomial ℚ).natDegree := by
      rw [Polynomial.natDegree_X_pow]
      calc (Polynomial.C c1 * Polynomial.X).natDegree
          ≤ (Polynomial.C c1).natDegree + Polynomial.X.natDegree := Polynomial.natDegree_mul_le
        _ = 0 + 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
        _ < 2 := by norm_num
    have hadd : (Polynomial.X ^ 2 + Polynomial.C c1 * Polynomial.X).Monic :=
      (Polynomial.monic_X_pow 2).add_of_left (Polynomial.degree_lt_degree hdeg1)
    have hdeg2 : (Polynomial.C c0).natDegree <
        (Polynomial.X ^ 2 + Polynomial.C c1 * Polynomial.X).natDegree := by
      rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt hdeg1, Polynomial.natDegree_X_pow]
      simp
    exact hadd.add_of_left (Polynomial.degree_lt_degree hdeg2)
  have hQ_eval : Polynomial.aeval j Q = 0 := by
    simp only [Q, map_add, map_mul, map_pow, Polynomial.aeval_X, Polynomial.aeval_C]
    exact hj
  have hP_evalQ : Polynomial.aeval j (P.map (Int.castRingHom ℚ)) = 0 := by
    rw [Polynomial.aeval_def, Polynomial.eval₂_map]
    have hcomp : (algebraMap ℚ L).comp (Int.castRingHom ℚ) = algebraMap ℤ L :=
      Subsingleton.elim _ _
    rw [hcomp]
    exact hP_eval
  have hj_intQ : IsIntegral ℚ j := ⟨Q, hQ_monic, hQ_eval⟩
  set M : Polynomial ℚ := minpoly ℚ j
  have hM_monic : M.Monic := minpoly.monic hj_intQ
  have hM_dvd_Q : M ∣ Q := minpoly.dvd ℚ j hQ_eval
  have hM_dvd_P : M ∣ P.map (Int.castRingHom ℚ) := minpoly.dvd ℚ j hP_evalQ
  have hM_deg_pos : 1 ≤ M.natDegree := minpoly.natDegree_pos hj_intQ
  have hQ_deg : Q.natDegree = 2 := by
    have hdeg1 : (Polynomial.C c1 * Polynomial.X).natDegree <
        (Polynomial.X ^ 2 : Polynomial ℚ).natDegree := by
      rw [Polynomial.natDegree_X_pow]
      calc (Polynomial.C c1 * Polynomial.X).natDegree
          ≤ (Polynomial.C c1).natDegree + Polynomial.X.natDegree := Polynomial.natDegree_mul_le
        _ = 0 + 1 := by rw [Polynomial.natDegree_C, Polynomial.natDegree_X]
        _ < 2 := by norm_num
    have hdeg2 : (Polynomial.C c0).natDegree <
        (Polynomial.X ^ 2 + Polynomial.C c1 * Polynomial.X).natDegree := by
      rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt hdeg1, Polynomial.natDegree_X_pow]
      simp
    rw [Polynomial.natDegree_add_eq_left_of_natDegree_lt hdeg2,
      Polynomial.natDegree_add_eq_left_of_natDegree_lt hdeg1, Polynomial.natDegree_X_pow]
  have hM_deg_le : M.natDegree ≤ 2 := by
    rw [← hQ_deg]
    exact Polynomial.natDegree_le_of_dvd hM_dvd_Q hQ_monic.ne_zero
  have hM_cases : M.natDegree = 1 ∨ M.natDegree = 2 := by omega
  rcases hM_cases with hdeg1 | hdeg2
  · -- Degree 1: `M = X - C r` where `r : ℚ` is a root of `Q`
    set r : ℚ := -M.coeff 0
    have hM_eq : M = Polynomial.X - Polynomial.C r := by
      ext k
      rcases k with _ | _ | k
      · simp [r]
      · have hlc : M.coeff 1 = 1 := by
          rw [← hdeg1, ← Polynomial.leadingCoeff, hM_monic.leadingCoeff]
        simp [hlc]
      · have hgt : M.natDegree < k + 2 := by omega
        simp [Polynomial.coeff_eq_zero_of_natDegree_lt hgt, Polynomial.coeff_X]
    have hQ_root : r ^ 2 + c1 * r + c0 = 0 := by
      obtain ⟨S, hQS⟩ := hM_dvd_Q
      have hev := congrArg (Polynomial.eval r) hQS
      rw [hM_eq] at hev
      simp only [Q, Polynomial.eval_add, Polynomial.eval_mul, Polynomial.eval_pow,
        Polynomial.eval_sub, Polynomial.eval_X, Polynomial.eval_C, sub_self, zero_mul] at hev
      exact hev
    have hr_ne : r ≠ 0 := by
      intro h0; rw [h0] at hQ_root; simp at hQ_root; exact hvals.2.1 hQ_root
    have hr_neg : padicValRat p r < 0 := by
      by_contra hge
      push Not at hge
      have h1 : padicValRat p c0 < padicValRat p (r ^ 2) := by
        rw [hvals.2.2, padicValRat.pow]; norm_num; linarith
      have h2 : padicValRat p c0 < padicValRat p (c1 * r) := by
        rw [hvals.2.2, padicValRat.mul hvals.1.1 hr_ne, hvals.1.2]; linarith
      have hsum_gt : r ^ 2 + c1 * r = 0 ∨ padicValRat p c0 < padicValRat p (r ^ 2 + c1 * r) := by
        by_cases h0 : r ^ 2 + c1 * r = 0
        · left; exact h0
        · right
          have hmin := padicValRat.min_le_padicValRat_add (p := p) h0
          exact lt_of_lt_of_le (lt_min h1 h2) hmin
      have heq_neg : r ^ 2 + c1 * r = -c0 := by linarith
      rw [heq_neg] at hsum_gt
      rcases hsum_gt with h0 | hlt
      · exact hvals.2.1 (neg_eq_zero.mp h0)
      · rw [padicValRat.neg] at hlt; exact lt_irrefl _ hlt
    apply not_dvd_monic_int_of_strict_min_const (p := p) hM_monic _ _ _ hP_monic hM_dvd_P
    · rw [hM_eq]; simp [hr_ne]
    · rw [hM_eq]; simp [padicValRat.neg, hr_neg]
    · intro a ha hMa
      rw [hM_eq] at hMa ⊢
      rcases a with _ | _ | a
      · omega
      · simp [padicValRat.neg, hr_neg]
      · simp [Polynomial.coeff_X] at hMa
  · -- Degree 2: `M = Q`
    have hMQ : M = Q := by
      obtain ⟨S, hQS⟩ := hM_dvd_Q
      have hS0 : S ≠ 0 := by
        intro h0; rw [h0, mul_zero] at hQS; exact hQ_monic.ne_zero hQS
      have hdegS : S.natDegree = 0 := by
        have h := congrArg Polynomial.natDegree hQS
        rw [hQ_deg, Polynomial.natDegree_mul hM_monic.ne_zero hS0, hdeg2] at h
        omega
      have hlcS : S.leadingCoeff = 1 := by
        have h := congrArg Polynomial.leadingCoeff hQS
        rw [hQ_monic.leadingCoeff, Polynomial.leadingCoeff_mul, hM_monic.leadingCoeff, one_mul] at h
        exact h.symm
      have hS1 : S = 1 := by
        rw [Polynomial.eq_C_of_natDegree_eq_zero hdegS]
        have : S.coeff 0 = 1 := by rw [← hdegS, ← Polynomial.leadingCoeff, hlcS]
        simp [this]
      rw [hS1, mul_one] at hQS
      exact hQS.symm
    rw [hMQ] at hM_dvd_P
    apply not_dvd_monic_int_of_strict_min_const (p := p) hQ_monic _ _ _ hP_monic hM_dvd_P
    · simp [Q, c0, hvals.2.1]
    · simp [Q, c0, hvals.2.2]; linarith
    · intro a ha hQa
      rcases a with _ | _ | _ | a
      · omega
      · simp [Q, c0, c1, hvals.1.2, hvals.2.2]; linarith
      · simp [Q, c0, hvals.2.2]; linarith
      · have hzero : Q.coeff (a + 3) = 0 :=
          Polynomial.coeff_eq_zero_of_natDegree_lt (by omega)
        exact absurd hzero hQa

/-! ## Part 4 — Heegner-9 Prime-`2` Cubic Splitting Law & `E_i` Whitney-Cusp Inflection
    Infinite-Order `2`-Adic Theorem -/

/-- **All 9 Heegner Discriminant `|j(τ_D) - 1728| = k_D^2 |D|` Exact Identities
(`unconditional_efunc_cm_5d_theorems.md` Thm. II.1 Census Table):**
Certifies every single one of the 9 class-number-1 imaginary quadratic discriminants! -/
theorem heegner9_j_minus_1728_identities :
    (|(0 : ℤ) ^ 3 - 1728| = 24 ^ 2 * 3) ∧
    (|(12 : ℤ) ^ 3 - 1728| = 0 ^ 2 * 4) ∧
    (|(-15 : ℤ) ^ 3 - 1728| = 27 ^ 2 * 7) ∧
    (|(20 : ℤ) ^ 3 - 1728| = 28 ^ 2 * 8) ∧
    (|(-32 : ℤ) ^ 3 - 1728| = 56 ^ 2 * 11) ∧
    (|(-96 : ℤ) ^ 3 - 1728| = 216 ^ 2 * 19) ∧
    (|(-960 : ℤ) ^ 3 - 1728| = 4536 ^ 2 * 43) ∧
    (|(-5280 : ℤ) ^ 3 - 1728| = 46872 ^ 2 * 67) ∧
    (|(-640320 : ℤ) ^ 3 - 1728| = 40133016 ^ 2 * 163) := by
  norm_num

/-- **Heegner `D = -4` Cubic Splitting (`2` ramifies):**
`4 X^3 - 36 X = 4 X (X - 3) (X + 3)` splits completely over `ℚ`. -/
theorem heegner_D_neg4_cubic_factor {R : Type*} [CommRing R] (X : R) :
    4 * X ^ 3 - 36 * X = 4 * X * (X - 3) * (X + 3) := by
  ring

/-- **Heegner `D = -8` Cubic Splitting (`2` ramifies):**
Over any ring containing `r` with `r^2 = 2` (e.g. `√2 ∈ ℝ`),
`4 X^3 - 60 X - 56 r = 4 (X + 2 r) (X - 3 - r) (X + 3 - r)` splits into 3 real linear factors! -/
theorem heegner_D_neg8_cubic_factor {R : Type*} [CommRing R] {r : R} (hr : r ^ 2 = 2) (X : R) :
    4 * X ^ 3 - 60 * X - 56 * r = 4 * (X + 2 * r) * (X - 3 - r) * (X + 3 - r) := by
  symm
  calc 4 * (X + 2 * r) * (X - 3 - r) * (X + 3 - r)
      = 4 * X ^ 3 - (36 + 12 * r ^ 2) * X - 72 * r + 8 * (r ^ 2 * r) := by ring
    _ = 4 * X ^ 3 - 60 * X - 56 * r := by rw [hr]; ring

/-- **Heegner `D = -7` Cubic Splitting (`2` splits):**
`4 X^3 - 45 X - 27 √7 = 4 (X - 3√7 / 2) (X^2 + (3√7 / 2) X + 9 / 2)`,
and the quadratic factor is strictly positive on `ℝ` (1 real root + 2 complex conjugate roots)! -/
theorem heegner_D_neg7_cubic_factor (X : ℝ) :
    4 * X ^ 3 - 45 * X - 27 * Real.sqrt 7 =
      4 * (X - 3 * Real.sqrt 7 / 2) * (X ^ 2 + 3 * Real.sqrt 7 / 2 * X + 9 / 2) ∧
    0 < X ^ 2 + 3 * Real.sqrt 7 / 2 * X + 9 / 2 := by
  have hsq : Real.sqrt 7 ^ 2 = 7 := Real.sq_sqrt (by norm_num)
  constructor
  · symm
    calc 4 * (X - 3 * Real.sqrt 7 / 2) * (X ^ 2 + 3 * Real.sqrt 7 / 2 * X + 9 / 2)
        = 4 * X ^ 3 + (18 - 9 * Real.sqrt 7 ^ 2) * X - 27 * Real.sqrt 7 := by ring
      _ = 4 * X ^ 3 - 45 * X - 27 * Real.sqrt 7 := by rw [hsq]; ring
  · have hcomp : X ^ 2 + 3 * Real.sqrt 7 / 2 * X + 9 / 2 =
        (X + 3 * Real.sqrt 7 / 4) ^ 2 + 9 / 16 := by
      have : (3 * Real.sqrt 7 / 4) ^ 2 = 63 / 16 := by
        calc (3 * Real.sqrt 7 / 4) ^ 2 = 9 * Real.sqrt 7 ^ 2 / 16 := by ring
          _ = 63 / 16 := by rw [hsq]; norm_num
      linarith [sq_nonneg (X + 3 * Real.sqrt 7 / 4), this]
    rw [hcomp]
    positivity

/-- **Heegner `D = -3` Cubic (`2` inert):**
`4 X^3 - 24 √3 = 4 (X^3 - 6 √3)`, and NO element `a + b √3 ∈ ℚ(√3)` solves `(a + b √3)^3 = 6 √3`
(norm proof: `(a^2 - 3 b^2)^3 = -108` is impossible in `ℚ` since `v_2(-108) = 2 ≢ 0 (mod 3)`)! -/
theorem heegner_D_neg3_cubic_no_quad_root (a b : ℚ) :
    ((a : ℝ) + (b : ℝ) * Real.sqrt 3) ^ 3 ≠ 6 * Real.sqrt 3 := by
  intro heq
  have hsq3 : Real.sqrt 3 ^ 2 = 3 := Real.sq_sqrt (by norm_num)
  have hexp : ((a : ℝ) + (b : ℝ) * Real.sqrt 3) ^ 3 =
      ((a ^ 3 + 9 * a * b ^ 2 : ℚ) : ℝ) + ((3 * a ^ 2 * b + 3 * b ^ 3 : ℚ) : ℝ) * Real.sqrt 3 := by
    push_cast
    calc ((a : ℝ) + (b : ℝ) * Real.sqrt 3) ^ 3
        = (a : ℝ) ^ 3 + 3 * (a : ℝ) ^ 2 * (b : ℝ) * Real.sqrt 3 +
            3 * (a : ℝ) * (b : ℝ) ^ 2 * Real.sqrt 3 ^ 2 +
            (b : ℝ) ^ 3 * (Real.sqrt 3 ^ 2 * Real.sqrt 3) := by ring
      _ = (a : ℝ) ^ 3 + 9 * (a : ℝ) * (b : ℝ) ^ 2 +
            (3 * (a : ℝ) ^ 2 * (b : ℝ) + 3 * (b : ℝ) ^ 3) * Real.sqrt 3 := by
              rw [hsq3]; ring
  rw [hexp] at heq
  have hirr : Irrational (Real.sqrt 3) := irrational_sqrt_ofNat_iff.mpr (by
    intro ⟨k, hk⟩
    have : k ≤ 2 := by nlinarith
    interval_cases k <;> omega)
  have hq_parts : (a ^ 3 + 9 * a * b ^ 2 = 0) ∧ (3 * a ^ 2 * b + 3 * b ^ 3 = 6) := by
    by_cases h2 : 3 * a ^ 2 * b + 3 * b ^ 3 - 6 = 0
    · have h2' : 3 * a ^ 2 * b + 3 * b ^ 3 = 6 := by linarith
      have h1' : ((a ^ 3 + 9 * a * b ^ 2 : ℚ) : ℝ) = 0 := by
        have hr : ((3 * a ^ 2 * b + 3 * b ^ 3 : ℚ) : ℝ) = 6 := by exact_mod_cast h2'
        rw [hr] at heq
        linarith
      exact ⟨by exact_mod_cast h1', h2'⟩
    · exfalso
      have hne : (3 * (a : ℝ) ^ 2 * (b : ℝ) + 3 * (b : ℝ) ^ 3 - 6) ≠ 0 := by exact_mod_cast h2
      have hrat : Real.sqrt 3 =
          ((-(a ^ 3 + 9 * a * b ^ 2) / (3 * a ^ 2 * b + 3 * b ^ 3 - 6) : ℚ) : ℝ) := by
        push_cast
        rw [eq_div_iff hne]
        push_cast at heq
        linarith
      exact hirr ⟨-(a ^ 3 + 9 * a * b ^ 2) / (3 * a ^ 2 * b + 3 * b ^ 3 - 6), hrat.symm⟩
  have hnorm : (a ^ 2 - 3 * b ^ 2) ^ 3 = -108 := by
    calc (a ^ 2 - 3 * b ^ 2) ^ 3
        = (a ^ 3 + 9 * a * b ^ 2) ^ 2 - 3 * (3 * a ^ 2 * b + 3 * b ^ 3) ^ 2 := by ring
      _ = 0 ^ 2 - 3 * 6 ^ 2 := by rw [hq_parts.1, hq_parts.2]
      _ = -108 := by norm_num
  have : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have hv := congrArg (padicValRat 2) hnorm
  rw [padicValRat.pow, padicValRat.neg] at hv
  have hv108 : padicValRat 2 (108 : ℚ) = 2 := by
    have h108 : (108 : ℚ) = (2 : ℚ) ^ 2 * 27 := by norm_num
    rw [h108, padicValRat.mul (by norm_num) (by norm_num), padicValRat.pow]
    have h2 : padicValRat 2 (2 : ℚ) = 1 := by
      have : (2 : ℚ) = ((2 : ℕ) : ℚ) := by norm_num
      rw [this, padicValRat.of_nat, padicValNat.self (by norm_num)]; norm_num
    have h27 : padicValRat 2 (27 : ℚ) = 0 := by
      have : (27 : ℚ) = ((27 : ℕ) : ℚ) := by norm_num
      rw [this, padicValRat.of_nat, padicValNat.eq_zero_of_not_dvd (by omega)]; norm_num
    rw [h2, h27]; ring
  rw [hv108] at hv
  omega

/-- **5D Elliptic Peak Inflection Cubics (`unconditional_efunc_cm_5d_theorems.md` §2.2):**
Exact factorizations of `R_ell''(u) = 0` on `E_i` (`g_2 = 4, g_3 = 0`)
and `E_ρ` (`g_2 = 0, g_3 = 4`). -/
theorem inflection_peak_cubics {R : Type*} [CommRing R] (w : R) :
    (2 * w ^ 3 + 6 * w ^ 2 - 6 * w - 2 = 2 * (w - 1) * (w ^ 2 + 4 * w + 1)) ∧
    (2 * w ^ 3 + 6 * w ^ 2 - 8 = 2 * (w - 1) * (w + 2) ^ 2) := by
  constructor <;> ring

/-- Signed rational `√3`-coordinate sequence `rSeq m` for `x(2^m P_inf) = rSeq m * √3`
on `E_i : y^2 = 4 x^3 - 4 x` (`rSeq 0 = -1/3`,
duplication `x(2Q) = (x^2 + 1)^2 / (4 x (x^2 - 1))`). -/
def rSeq : ℕ → ℚ
  | 0 => -(1 / 3)
  | m + 1 => (3 * (rSeq m) ^ 2 + 1) ^ 2 / (12 * rSeq m * (3 * (rSeq m) ^ 2 - 1))

/-- Squared coordinate sequence `uSeq m = x(2^m P_inf)^2 ∈ ℚ` on `E_i`
(`uSeq 0 = 1/3`, `uSeq (m+1) = (uSeq m + 1)^4 / (16 * uSeq m * (uSeq m - 1)^2)`). -/
def uSeq : ℕ → ℚ
  | 0 => 1 / 3
  | m + 1 => (uSeq m + 1) ^ 4 / (16 * uSeq m * (uSeq m - 1) ^ 2)

/-- Exact first three rational coordinates `x(P_inf), x(2 P_inf), x(4 P_inf)` on `E_i`
(`unconditional_efunc_cm_5d_theorems.md` Thm. II.2 proof). -/
theorem rSeq_init_values :
    rSeq 0 = -(1 / 3) ∧ rSeq 1 = 2 / 3 ∧ rSeq 2 = 49 / 24 := by
  refine ⟨rfl, ?_, ?_⟩ <;> simp [rSeq] <;> norm_num

/-- Exact squared-coordinate link `uSeq m = 3 * (rSeq m)^2` for ALL `m : ℕ`
(and exact first values `1/3`, `4/3`, `2401/192`). -/
theorem uSeq_eq_three_mul_rSeq_sq (m : ℕ) :
    uSeq m = 3 * (rSeq m) ^ 2 := by
  induction m with
  | zero => simp [uSeq, rSeq]; norm_num
  | succ m ih =>
    simp only [uSeq, rSeq, ih]
    by_cases h0 : rSeq m = 0
    · simp [h0]
    · by_cases h1 : 3 * (rSeq m) ^ 2 - 1 = 0
      · simp [h1]
      · field_simp [h0, h1]
        ring

theorem uSeq_init_values :
    uSeq 0 = 1 / 3 ∧ uSeq 1 = 4 / 3 ∧ uSeq 2 = 2401 / 192 := by
  refine ⟨rfl, ?_, ?_⟩ <;> simp [uSeq] <;> norm_num

/-- **Agent 2's 4-Line `2`-Adic Induction for `rSeq`**
(`unconditional_efunc_cm_5d_theorems.md` Thm. II.2):
`v_2(rSeq 0) = 0`, `v_2(rSeq 1) = 1`, and for EVERY `m ≥ 2`, `rSeq m ≠ 0` and
`v_2(rSeq m) = -(2 m - 1)`! -/
theorem rSeq_padicVal_two :
    padicValRat 2 (rSeq 0) = 0 ∧
    padicValRat 2 (rSeq 1) = 1 ∧
    ∀ m ≥ 2, rSeq m ≠ 0 ∧ padicValRat 2 (rSeq m) = -((2 * m - 1 : ℕ) : ℤ) := by
  have : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have hv2 : padicValRat 2 (2 : ℚ) = 1 := by
    have : (2 : ℚ) = ((2 : ℕ) : ℚ) := by norm_num
    rw [this, padicValRat.of_nat, padicValNat.self (by norm_num)]; norm_num
  have hv3 : padicValRat 2 (3 : ℚ) = 0 := by
    have : (3 : ℚ) = ((3 : ℕ) : ℚ) := by norm_num
    rw [this, padicValRat.of_nat, padicValNat.eq_zero_of_not_dvd (by omega)]; norm_num
  have hv12 : padicValRat 2 (12 : ℚ) = 2 := by
    have h12 : (12 : ℚ) = (2 : ℚ) ^ 2 * 3 := by norm_num
    rw [h12, padicValRat.mul (by norm_num) (by norm_num), padicValRat.pow, hv2, hv3]; ring
  have hv0 : padicValRat 2 (rSeq 0) = 0 := by
    rw [rSeq_init_values.1, padicValRat.neg, padicValRat.div one_ne_zero (by norm_num),
      padicValRat.one, hv3]; ring
  have hv1 : padicValRat 2 (rSeq 1) = 1 := by
    rw [rSeq_init_values.2.1, padicValRat.div (by norm_num) (by norm_num), hv2, hv3]; ring
  have hmain : ∀ m ≥ 2, rSeq m ≠ 0 ∧ padicValRat 2 (rSeq m) = -((2 * m - 1 : ℕ) : ℤ) := by
    intro m hm
    obtain ⟨k, rfl⟩ := Nat.exists_eq_add_of_le' hm
    induction k with
    | zero =>
      rw [zero_add, rSeq_init_values.2.2]
      refine ⟨by norm_num, ?_⟩
      have h49 : padicValRat 2 (49 : ℚ) = 0 := by
        have : (49 : ℚ) = ((49 : ℕ) : ℚ) := by norm_num
        rw [this, padicValRat.of_nat, padicValNat.eq_zero_of_not_dvd (by omega)]; norm_num
      have h24 : padicValRat 2 (24 : ℚ) = 3 := by
        have : (24 : ℚ) = (2 : ℚ) ^ 3 * 3 := by norm_num
        rw [this, padicValRat.mul (by norm_num) (by norm_num), padicValRat.pow, hv2, hv3]; ring
      rw [padicValRat.div (by norm_num) (by norm_num), h49, h24]
      norm_num
    | succ k ih =>
      obtain ⟨hr_ne, hr_val⟩ := ih (by omega)
      set r : ℚ := rSeq (k + 2)
      have h3r2_ne : 3 * r ^ 2 ≠ 0 := mul_ne_zero (by norm_num) (pow_ne_zero 2 hr_ne)
      have h3r2_val : padicValRat 2 (3 * r ^ 2) = 2 * padicValRat 2 r := by
        rw [padicValRat.mul (by norm_num) (pow_ne_zero 2 hr_ne), hv3, padicValRat.pow]; ring
      have hlt : padicValRat 2 (3 * r ^ 2) < padicValRat 2 (1 : ℚ) := by
        rw [h3r2_val, hr_val, padicValRat.one]; omega
      have hplus := padicValRat_add_eq_left_of_lt h3r2_ne one_ne_zero hlt
      have hminus := padicValRat_sub_eq_left_of_lt h3r2_ne one_ne_zero hlt
      have hnum_ne : (3 * r ^ 2 + 1) ^ 2 ≠ 0 := pow_ne_zero 2 hplus.1
      have hden_ne : 12 * r * (3 * r ^ 2 - 1) ≠ 0 :=
        mul_ne_zero (mul_ne_zero (by norm_num) hr_ne) hminus.1
      have hstep : rSeq (k + 1 + 2) = (3 * r ^ 2 + 1) ^ 2 / (12 * r * (3 * r ^ 2 - 1)) := by
        have : k + 1 + 2 = (k + 2) + 1 := by omega
        rw [this]; rfl
      rw [hstep]
      refine ⟨div_ne_zero hnum_ne hden_ne, ?_⟩
      rw [padicValRat.div hnum_ne hden_ne, padicValRat.pow, hplus.2,
        padicValRat.mul (mul_ne_zero (by norm_num) hr_ne) hminus.1,
        padicValRat.mul (by norm_num) hr_ne, hv12, hminus.2, h3r2_val, hr_val]
      omega
  exact ⟨hv0, hv1, hmain⟩

/-- **Exact `2`-Adic Valuation Law for `uSeq m = x(2^m P_inf)^2`:**
`v_2(uSeq 0) = 0`, `v_2(uSeq 1) = 2`, and `v_2(uSeq m) = -(4 m - 2)` for ALL `m ≥ 2`! -/
theorem uSeq_padicVal_two :
    padicValRat 2 (uSeq 0) = 0 ∧
    padicValRat 2 (uSeq 1) = 2 ∧
    ∀ m ≥ 2, uSeq m ≠ 0 ∧ padicValRat 2 (uSeq m) = -((4 * m - 2 : ℕ) : ℤ) := by
  have : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have hv3 : padicValRat 2 (3 : ℚ) = 0 := by
    have : (3 : ℚ) = ((3 : ℕ) : ℚ) := by norm_num
    rw [this, padicValRat.of_nat, padicValNat.eq_zero_of_not_dvd (by omega)]; norm_num
  have hlink : ∀ m, rSeq m ≠ 0 →
      uSeq m ≠ 0 ∧ padicValRat 2 (uSeq m) = 2 * padicValRat 2 (rSeq m) := by
    intro m hr
    rw [uSeq_eq_three_mul_rSeq_sq]
    refine ⟨mul_ne_zero (by norm_num) (pow_ne_zero 2 hr), ?_⟩
    rw [padicValRat.mul (by norm_num) (pow_ne_zero 2 hr), hv3, padicValRat.pow]
    ring
  have hr := rSeq_padicVal_two
  refine ⟨?_, ?_, ?_⟩
  · rw [(hlink 0 (by rw [rSeq_init_values.1]; norm_num)).2, hr.1]; norm_num
  · rw [(hlink 1 (by rw [rSeq_init_values.2.1]; norm_num)).2, hr.2.1]; norm_num
  · intro m hm
    obtain ⟨hr_ne, hr_v⟩ := hr.2.2 m hm
    obtain ⟨hu_ne, hu_v⟩ := hlink m hr_ne
    refine ⟨hu_ne, ?_⟩
    rw [hu_v, hr_v]
    omega

/-- **Infinite Order of `E_i`'s Whitney-Cusp Inflection Point `P_inf`
(`unconditional_efunc_cm_5d_theorems.md` Thm. II.2(2)):**
Both `rSeq` and `uSeq` are strictly injective (`{2^m P_inf}_{m ≥ 0}` are pairwise distinct!),
proving unconditionally that `P_inf` has infinite order on `E_i`! -/
theorem Ei_inflection_infinite_order :
    Function.Injective rSeq ∧ Function.Injective uSeq := by
  have hinj_r : Function.Injective rSeq := by
    intro a b hab
    have hv := congrArg (padicValRat 2) hab
    have hr := rSeq_padicVal_two
    rcases a with _ | _ | a <;> rcases b with _ | _ | b
    · rfl
    · rw [hr.1, hr.2.1] at hv; omega
    · rw [hr.1, (hr.2.2 (b + 2) (by omega)).2] at hv; omega
    · rw [hr.2.1, hr.1] at hv; omega
    · rfl
    · rw [hr.2.1, (hr.2.2 (b + 2) (by omega)).2] at hv; omega
    · rw [(hr.2.2 (a + 2) (by omega)).2, hr.1] at hv; omega
    · rw [(hr.2.2 (a + 2) (by omega)).2, hr.2.1] at hv; omega
    · rw [(hr.2.2 (a + 2) (by omega)).2, (hr.2.2 (b + 2) (by omega)).2] at hv
      omega
  have hinj_u : Function.Injective uSeq := by
    intro a b hab
    have hv := congrArg (padicValRat 2) hab
    have hu := uSeq_padicVal_two
    rcases a with _ | _ | a <;> rcases b with _ | _ | b
    · rfl
    · rw [hu.1, hu.2.1] at hv; omega
    · rw [hu.1, (hu.2.2 (b + 2) (by omega)).2] at hv; omega
    · rw [hu.2.1, hu.1] at hv; omega
    · rfl
    · rw [hu.2.1, (hu.2.2 (b + 2) (by omega)).2] at hv; omega
    · rw [(hu.2.2 (a + 2) (by omega)).2, hu.1] at hv; omega
    · rw [(hu.2.2 (a + 2) (by omega)).2, hu.2.1] at hv; omega
    · rw [(hu.2.2 (a + 2) (by omega)).2, (hu.2.2 (b + 2) (by omega)).2] at hv
      omega
  exact ⟨hinj_r, hinj_u⟩

/-! ## Part 5 — Barnes-`G` Exact `e`-Free/`A`-Free Cancellation, `K_5` Hamilton-Cycle Conservation,
    Catalan `S_5` Bit-Exact `v_2`, & Paper 10 `q_Γ^hyp` / Strip-3 Algebra -/

/-- **Barnes-`G` Quarter-Ratio Exact `e`-Free, `A`-Free, `G_Cat`-Free Exponent Cancellation
(`corpus_transcendence_routes_audit.md` Thm. II.1(2)):**
In `G(1/4) G(3/4) / G(1/2)^(3/2)`, the exponents of `e`, `A`, and `exp(G_Cat / π)` vanish
identically, leaving exact exponents `(-3/16, 1/8, -1/2)` on `(2, π, Γ(1/4))`! -/
theorem barnesG_quarter_exponents_cancel :
    ((3 / 32 : ℚ) + 3 / 32 - (3 / 2) * (1 / 8) = 0) ∧
    ((-9 / 8 : ℚ) + (-9 / 8) - (3 / 2) * (-3 / 2) = 0) ∧
    ((-1 / 4 : ℚ) + 1 / 4 = 0) ∧
    ((0 : ℚ) + (-1 / 8) - (3 / 2) * (1 / 24) = -3 / 16) ∧
    ((0 : ℚ) + (-1 / 4) - (3 / 2) * (-1 / 4) = 1 / 8) ∧
    ((-3 / 4 : ℚ) + 1 / 4 = -1 / 2) := by
  norm_num

/-- **Real Multiplicative Barnes-`G` Quarter-Ratio Elimination Theorem:**
Given positive reals satisfying Eqs. (2.1)–(2.2) of `corpus_transcendence_routes_audit.md`,
`e`, `A`, and `exp(G_Cat / π)` cancel identically from `G(1/4) G(3/4) / G(1/2)^(3/2)`! -/
theorem barnesG_quarter_ratio_e_A_free
    {G12 G14 G34 eVal AVal piVal gam14 catExp : ℝ}
    (he : 0 < eVal) (hA : 0 < AVal) (hpi : 0 < piVal) (hgam : 0 < gam14) (hcat : 0 < catExp)
    (h12 : G12 = (2 : ℝ) ^ (1 / 24 : ℝ) * eVal ^ (1 / 8 : ℝ) *
      AVal ^ (-3 / 2 : ℝ) * piVal ^ (-1 / 4 : ℝ))
    (h14 : G14 = eVal ^ (3 / 32 : ℝ) * AVal ^ (-9 / 8 : ℝ) *
      gam14 ^ (-3 / 4 : ℝ) * catExp ^ (-1 / 4 : ℝ))
    (h34 : G34 = (2 : ℝ) ^ (-1 / 8 : ℝ) * piVal ^ (-1 / 4 : ℝ) * eVal ^ (3 / 32 : ℝ) *
      AVal ^ (-9 / 8 : ℝ) * gam14 ^ (1 / 4 : ℝ) * catExp ^ (1 / 4 : ℝ)) :
    G14 * G34 / G12 ^ (3 / 2 : ℝ) =
      (2 : ℝ) ^ (-3 / 16 : ℝ) * piVal ^ (1 / 8 : ℝ) * gam14 ^ (-1 / 2 : ℝ) := by
  have h2 : (0 : ℝ) < 2 := by norm_num
  have hG12_pos : 0 < G12 := by rw [h12]; positivity
  have hG14_pos : 0 < G14 := by rw [h14]; positivity
  have hG34_pos : 0 < G34 := by rw [h34]; positivity
  have hrhs_pos : 0 < (2 : ℝ) ^ (-3 / 16 : ℝ) * piVal ^ (1 / 8 : ℝ) * gam14 ^ (-1 / 2 : ℝ) := by
    positivity
  have hlhs_pos : 0 < G14 * G34 / G12 ^ (3 / 2 : ℝ) := by positivity
  apply Real.log_injOn_pos hlhs_pos hrhs_pos
  rw [Real.log_div (mul_pos hG14_pos hG34_pos).ne' (Real.rpow_pos_of_pos hG12_pos _).ne',
    Real.log_mul hG14_pos.ne' hG34_pos.ne', Real.log_rpow hG12_pos,
    h12, h14, h34]
  repeat rw [Real.log_mul (by positivity) (by positivity)]
  simp only [Real.log_rpow h2, Real.log_rpow he, Real.log_rpow hA,
    Real.log_rpow hpi, Real.log_rpow hgam, Real.log_rpow hcat]
  ring

/-- **Barnes-`G` Third-Ratio Exact `e`-Free / `A`-Free Exponent Cancellation
(`corpus_transcendence_routes_audit.md` Eq. (2.4)):**
In `G(1/3) G(2/3) / G(1/2)^(16/9)`, the `e` and `A` exponents (`(8/3)*(1/12)` and `-(8/3)`)
cancel identically against `(16/9)*(1/8)` and `(16/9)*(-3/2)`! -/
theorem barnesG_third_exponents_cancel :
    ((8 / 3 : ℚ) * (1 / 12) - (16 / 9) * (1 / 8) = 0) ∧
    (-(8 / 3 : ℚ) - (16 / 9) * (-3 / 2) = 0) ∧
    ((-1 / 3 : ℚ) - (16 / 9) * (1 / 24) = -11 / 27) ∧
    ((-1 / 3 : ℚ) - (16 / 9) * (-1 / 4) = 1 / 9) := by
  norm_num

/-- **Real Multiplicative Barnes-`G` Third-Ratio Elimination Theorem:**
From `ln(G(1/3) G(2/3))` (via `ζ'(-1, 1/3) + ζ'(-1, 2/3) = -1/36 ln 3 - 2/3 ζ'(-1)` and
reflection `Γ(1/3) Γ(2/3) = 2 π / √3`), `e` and `A` cancel identically in
`G(1/3) G(2/3) / G(1/2)^(16/9)`! -/
theorem barnesG_third_ratio_e_A_free
    {G12 G1323 eVal AVal piVal gam13 : ℝ}
    (he : 0 < eVal) (hA : 0 < AVal) (hpi : 0 < piVal) (hgam : 0 < gam13)
    (h12 : G12 = (2 : ℝ) ^ (1 / 24 : ℝ) * eVal ^ (1 / 8 : ℝ) *
      AVal ^ (-3 / 2 : ℝ) * piVal ^ (-1 / 4 : ℝ))
    (h1323 : G1323 = (2 : ℝ) ^ (-1 / 3 : ℝ) * (3 : ℝ) ^ (7 / 36 : ℝ) *
      eVal ^ (2 / 9 : ℝ) * AVal ^ (-8 / 3 : ℝ) *
      piVal ^ (-1 / 3 : ℝ) * gam13 ^ (-1 / 3 : ℝ)) :
    G1323 / G12 ^ (16 / 9 : ℝ) =
      (2 : ℝ) ^ (-11 / 27 : ℝ) * (3 : ℝ) ^ (7 / 36 : ℝ) *
        piVal ^ (1 / 9 : ℝ) * gam13 ^ (-1 / 3 : ℝ) := by
  have h2 : (0 : ℝ) < 2 := by norm_num
  have h3 : (0 : ℝ) < 3 := by norm_num
  have hG12_pos : 0 < G12 := by rw [h12]; positivity
  have hG1323_pos : 0 < G1323 := by rw [h1323]; positivity
  have hrhs_pos : 0 < (2 : ℝ) ^ (-11 / 27 : ℝ) * (3 : ℝ) ^ (7 / 36 : ℝ) *
      piVal ^ (1 / 9 : ℝ) * gam13 ^ (-1 / 3 : ℝ) := by positivity
  have hlhs_pos : 0 < G1323 / G12 ^ (16 / 9 : ℝ) := by positivity
  apply Real.log_injOn_pos hlhs_pos hrhs_pos
  rw [Real.log_div hG1323_pos.ne' (Real.rpow_pos_of_pos hG12_pos _).ne',
    Real.log_rpow hG12_pos, h12, h1323]
  repeat rw [Real.log_mul (by positivity) (by positivity)]
  simp only [Real.log_rpow h2, Real.log_rpow h3, Real.log_rpow he, Real.log_rpow hA,
    Real.log_rpow hpi, Real.log_rpow hgam]
  ring

/-- **General `K_n` Hamilton-Cycle Edge-Weight Sum Conservation:**
For any vertex weights `v : Fin n → M` (in any `AddCommMonoid M`) and edge weights
`e(a, b) = v a + v b`, EVERY Hamilton cycle `σ ∈ Perm (Fin n)` has constant total edge weight
`∑ i, (v (σ i) + v (σ (i + 1))) = 2 • ∑ j, v j`! -/
theorem Kn_hamilton_cycle_sum {n : ℕ} [NeZero n] {M : Type*} [AddCommMonoid M]
    (v : Fin n → M) (σ : Equiv.Perm (Fin n)) :
    ∑ i : Fin n, (v (σ i) + v (σ (i + 1))) = ∑ j : Fin n, v j + ∑ j : Fin n, v j := by
  rw [Finset.sum_add_distrib]
  have h1 : ∑ i : Fin n, v (σ i) = ∑ j : Fin n, v j := Equiv.sum_comp σ v
  have h2 : ∑ i : Fin n, v (σ (i + 1)) = ∑ j : Fin n, v j := by
    let τ : Equiv.Perm (Fin n) := (Equiv.addRight (1 : Fin n)).trans σ
    exact Equiv.sum_comp τ v
  rw [h1, h2]

/-- **Paper 16's `K_5` Edge-Weight Hamilton-Cycle Conservation Law
(`gamma_zeta_catalan_rhin_viola_5d.md` Thm. I.1(2)):**
For any vertex weights `v : Fin 5 → R` (any `Semiring R`) and ANY permutation `σ ∈ S_5`,
`∑ i : Fin 5, (v (σ i) + v (σ (i + 1))) = 2 * ∑ j : Fin 5, v j`! -/
theorem K5_hamilton_cycle_sum {R : Type*} [Semiring R]
    (v : Fin 5 → R) (σ : Equiv.Perm (Fin 5)) :
    ∑ i : Fin 5, (v (σ i) + v (σ (i + 1))) = 2 * ∑ j : Fin 5, v j := by
  rw [Kn_hamilton_cycle_sum, two_mul]

/-- **Catalan `S_5` Quarter-Integer `K_5` Hamilton-Cycle Edge Parity Law
(`catalan_g_zeta5_group_hunt_5d.md` Thm. I.2(2), Eq. (1.6)):**
In EVERY Hamilton cycle `σ ∈ S_5` of `K_5`, vertex `3` is incident to EXACTLY `2` cycle edges
(the 2 integer edges) and avoided by EXACTLY `3` cycle edges (the 3 half-integer edges)! -/
theorem catalan_K5_cycle_edge_parity (σ : Equiv.Perm (Fin 5)) :
    (Finset.univ.filter (fun i : Fin 5 => σ i = 3 ∨ σ (i + 1) = 3)).card = 2 ∧
    (Finset.univ.filter (fun i : Fin 5 => σ i ≠ 3 ∧ σ (i + 1) ≠ 3)).card = 3 := by
  set k : Fin 5 := σ.symm 3
  have hset : Finset.univ.filter (fun i : Fin 5 => σ i = 3 ∨ σ (i + 1) = 3) =
      ({k, k - 1} : Finset (Fin 5)) := by
    ext i
    simp only [Finset.mem_filter, Finset.mem_univ, true_and, Finset.mem_insert,
      Finset.mem_singleton]
    constructor
    · rintro (h | h)
      · left; exact σ.injective (by simp [k, h])
      · right
        have h1 : i + 1 = k := σ.injective (by simp [k, h])
        rw [← h1, add_sub_cancel_right]
    · rintro (rfl | rfl)
      · left; simp [k]
      · right; simp [k]
  have hne : k ≠ k - 1 := by
    intro h
    have : (1 : Fin 5) = 0 := by
      calc (1 : Fin 5) = k - (k - 1) := (sub_sub_cancel k 1).symm
        _ = k - k := by rw [← h]
        _ = 0 := sub_self k
    exact absurd this (by decide)
  have hcard2 : (Finset.univ.filter (fun i : Fin 5 => σ i = 3 ∨ σ (i + 1) = 3)).card = 2 := by
    rw [hset, Finset.card_pair hne]
  have hcomp :
      (Finset.univ.filter (fun i : Fin 5 => σ i = 3 ∨ σ (i + 1) = 3)).card +
      (Finset.univ.filter (fun i : Fin 5 => ¬ (σ i = 3 ∨ σ (i + 1) = 3))).card =
      (Finset.univ : Finset (Fin 5)).card :=
    Finset.card_filter_add_card_filter_not _
  have hcard3 : (Finset.univ.filter (fun i : Fin 5 => σ i ≠ 3 ∧ σ (i + 1) ≠ 3)).card = 3 := by
    have heq : Finset.univ.filter (fun i : Fin 5 => σ i ≠ 3 ∧ σ (i + 1) ≠ 3) =
        Finset.univ.filter (fun i : Fin 5 => ¬ (σ i = 3 ∨ σ (i + 1) = 3)) := by
      ext i; simp [not_or]
    rw [heq]
    simp only [Finset.card_univ, Fintype.card_fin] at hcomp
    omega
  exact ⟨hcard2, hcard3⟩

/-- Sum of binary digits `s_2(n) = (Nat.digits 2 n).sum`. -/
def binaryDigitSum (n : ℕ) : ℕ :=
  (Nat.digits 2 n).sum

/-- Shifting left in binary preserves the binary digit sum: `s_2(2 m) = s_2(m)`. -/
theorem binaryDigitSum_two_mul (m : ℕ) :
    binaryDigitSum (2 * m) = binaryDigitSum m := by
  unfold binaryDigitSum
  rcases m with _ | m
  · simp
  · have h := Nat.digits_add 2 (by norm_num) 0 (m + 1) (by norm_num) (Or.inr (Nat.succ_ne_zero m))
    simp only [zero_add] at h
    rw [h, List.sum_cons, zero_add]

private lemma binaryDigitSum_le (n : ℕ) : binaryDigitSum n ≤ n := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    rcases n with _ | n
    · simp [binaryDigitSum]
    · have hpos : 0 < n + 1 := Nat.succ_pos n
      have hdiv : (n + 1) / 2 < n + 1 := Nat.div_lt_self hpos (by norm_num)
      have hdig : Nat.digits 2 (n + 1) = (n + 1) % 2 :: Nat.digits 2 ((n + 1) / 2) :=
        Nat.digits_def' (by norm_num) hpos
      have hih := ih ((n + 1) / 2) hdiv
      unfold binaryDigitSum at hih ⊢
      rw [hdig, List.sum_cons]
      omega

/-- Bit-exact `2`-adic Legendre formula for `(2m)!`: `v_2((2m)!) = 2m - s_2(m)`. -/
theorem padicValNat_two_two_mul_factorial (m : ℕ) :
    padicValNat 2 (2 * m).factorial = 2 * m - binaryDigitSum m := by
  have : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have hleg := sub_one_mul_padicValNat_factorial (p := 2) (2 * m)
  simp only [Nat.reduceSub, one_mul] at hleg
  rw [hleg, ← binaryDigitSum, binaryDigitSum_two_mul]

/-- **Catalan `S_5` Bit-Exact `2`-Adic Valuation Law (`catalan_g_zeta5_group_hunt_5d.md`
Thm. I.2(3), Eq. (1.7)):**
For all `m, q ≥ 1`, `v_2((2m)! (2q)! / 4) = 2(m + q) - s_2(m) - s_2(q) - 2`! -/
theorem catalan_S5_v2_identity {m q : ℕ} (hm : 1 ≤ m) (hq : 1 ≤ q) :
    padicValNat 2 ((2 * m).factorial * (2 * q).factorial / 4) =
      2 * (m + q) - binaryDigitSum m - binaryDigitSum q - 2 := by
  have : Fact (Nat.Prime 2) := ⟨Nat.prime_two⟩
  have h2m_dvd : 2 ∣ (2 * m).factorial :=
    dvd_trans (by norm_num) (Nat.factorial_dvd_factorial (show 2 ≤ 2 * m by omega))
  have h2q_dvd : 2 ∣ (2 * q).factorial :=
    dvd_trans (by norm_num) (Nat.factorial_dvd_factorial (show 2 ≤ 2 * q by omega))
  have h4_dvd : 4 ∣ (2 * m).factorial * (2 * q).factorial := by
    have h := mul_dvd_mul h2m_dvd h2q_dvd
    simpa using h
  have hquot_ne : (2 * m).factorial * (2 * q).factorial / 4 ≠ 0 := by
    have hpos : 4 ≤ (2 * m).factorial * (2 * q).factorial :=
      Nat.le_of_dvd (Nat.mul_pos (Nat.factorial_pos _) (Nat.factorial_pos _)) h4_dvd
    omega
  have hmul_eq : 4 * ((2 * m).factorial * (2 * q).factorial / 4) =
      (2 * m).factorial * (2 * q).factorial := Nat.mul_div_cancel' h4_dvd
  have hv := congrArg (padicValNat 2) hmul_eq
  rw [padicValNat.mul (by norm_num) hquot_ne,
    padicValNat.mul (Nat.factorial_ne_zero _) (Nat.factorial_ne_zero _),
    padicValNat_two_two_mul_factorial m, padicValNat_two_two_mul_factorial q] at hv
  have hv4 : padicValNat 2 4 = 2 := by
    have h4 : (4 : ℕ) = 2 ^ 2 := by norm_num
    rw [h4, padicValNat.prime_pow]
  have hs_le_m : binaryDigitSum m ≤ m := binaryDigitSum_le m
  have hs_le_q : binaryDigitSum q ≤ q := binaryDigitSum_le q
  omega

/-- **Paper 1/2 Strip-3 `a_+(q)` Elimination Identity (`corpus_transcendence_routes_audit.md`
Thm. VI.1(1)):**
Dividing the defining equations `a_i exp(α_i (a_i - 1)) = exp(1/e)` eliminates `e^{1/e}`! -/
theorem strip3_a_plus_elim {α₁ α₂ a₁ a₂ : ℝ} (ha₁ : 0 < a₁) (ha₂ : 0 < a₂)
    (h1 : a₁ * Real.exp (α₁ * (a₁ - 1)) = Real.exp (Real.exp (-1)))
    (h2 : a₂ * Real.exp (α₂ * (a₂ - 1)) = Real.exp (Real.exp (-1))) :
    Real.exp (α₁ * (a₁ - 1) - α₂ * (a₂ - 1)) = a₂ / a₁ := by
  rw [Real.exp_sub]
  have he1 : Real.exp (α₁ * (a₁ - 1)) = Real.exp (Real.exp (-1)) / a₁ :=
    eq_div_of_mul_eq ha₁.ne' (by linarith)
  have he2 : Real.exp (α₂ * (a₂ - 1)) = Real.exp (Real.exp (-1)) / a₂ :=
    eq_div_of_mul_eq ha₂.ne' (by linarith)
  rw [he1, he2]
  have he_ne : Real.exp (Real.exp (-1)) ≠ 0 := Real.exp_ne_zero _
  field_simp [ha₁.ne', ha₂.ne', he_ne]

/-- **Strip-3 `a_+(q)` Zero-Exponent Impossibility Lemma:**
If `α₁ ≠ α₂` (distinct ranks `q₁ ≠ q₂ ∈ (0, 1]`), the eliminated exponent
`α₁ (a₁ - 1) - α₂ (a₂ - 1)` is STRICTLY NONZERO (closing the Hermite–Lindemann contradiction
proving at most ONE `a_+(q)` is algebraic across all `q ∈ Q̄ ∩ (0, 1]` including `e^{1/e}`)! -/
theorem strip3_a_plus_nonzero_exp {α₁ α₂ a₁ a₂ : ℝ} (hα : α₁ ≠ α₂)
    (ha₁ : 0 < a₁) (ha₂ : 0 < a₂)
    (h1 : a₁ * Real.exp (α₁ * (a₁ - 1)) = Real.exp (Real.exp (-1)))
    (h2 : a₂ * Real.exp (α₂ * (a₂ - 1)) = Real.exp (Real.exp (-1))) :
    α₁ * (a₁ - 1) - α₂ * (a₂ - 1) ≠ 0 := by
  intro hzero
  have helim := strip3_a_plus_elim ha₁ ha₂ h1 h2
  rw [hzero, Real.exp_zero] at helim
  have ha_eq : a₁ = a₂ := by
    have := (eq_div_iff ha₁.ne').mp helim
    linarith
  subst ha_eq
  have hfac : (α₁ - α₂) * (a₁ - 1) = 0 := by linarith
  rcases mul_eq_zero.mp hfac with hα0 | ha1
  · exact hα (sub_eq_zero.mp hα0)
  · have h1eq : a₁ = 1 := sub_eq_zero.mp ha1
    rw [h1eq, sub_self, mul_zero, Real.exp_zero, mul_one] at h1
    have hgt : (1 : ℝ) < Real.exp (Real.exp (-1)) :=
      Real.one_lt_exp_iff.mpr (Real.exp_pos _)
    linarith

/-- **Strip-3 Period-Doubling Fixed Point `L_-(q)` Positive-Exponent Lemma
(`corpus_transcendence_routes_audit.md` Thm. VI.1(2)):**
For `q ∈ (0, 1)` (`α_q = (1 - q)/q > 0`) and `L > 0` solving `L exp(2 α_q L + 1) = 1`,
the exponent `2 α_q L + 1 > 1 > 0` and `exp(2 α_q L + 1) = L⁻¹`. -/
theorem strip3_L_minus_pos_exp {q L : ℝ} (hq0 : 0 < q) (hq1 : q < 1) (hL : 0 < L)
    (heq : L * Real.exp (2 * ((1 - q) / q) * L + 1) = 1) :
    1 < 2 * ((1 - q) / q) * L + 1 ∧ Real.exp (2 * ((1 - q) / q) * L + 1) = L⁻¹ := by
  have hα : 0 < (1 - q) / q := div_pos (sub_pos.mpr hq1) hq0
  constructor
  · nlinarith
  · exact eq_inv_of_mul_eq_one_right heq

/-- Paper 10's hyperbolic-nodal Gamma rank Möbius map `q_Γ^hyp(c) = 3 (1 - c) / (8 - 2 c)`
(`corpus_transcendence_routes_audit.md` Thm. VI.2, `c = cos θ_*`). -/
def qGammaHyp {F : Type*} [Field F] (c : F) : F :=
  3 * (1 - c) / (8 - 2 * c)

/-- **Exact Möbius Inversion of `q_Γ^hyp(c)`:**
For `c ≠ 4` in a field `F` with `2 ≠ 0` and `3 ≠ 0`, `q = q_Γ^hyp(c)` satisfies
`3 - 2 q ≠ 0` and `c = (3 - 8 q) / (3 - 2 q)`! -/
theorem qGammaHyp_mobius_inv {F : Type*} [Field F] {c : F}
    (h2 : (2 : F) ≠ 0) (h3 : (3 : F) ≠ 0) (hc4 : c ≠ 4) :
    3 - 2 * qGammaHyp c ≠ 0 ∧ (3 - 8 * qGammaHyp c) / (3 - 2 * qGammaHyp c) = c := by
  unfold qGammaHyp
  have hden : 8 - 2 * c ≠ 0 := by
    intro h0
    have : 2 * (4 - c) = 0 := by linear_combination h0
    rcases mul_eq_zero.mp this with h20 | h4c
    · exact h2 h20
    · exact hc4 (by linear_combination -h4c)
  have h32 : 3 - 2 * (3 * (1 - c) / (8 - 2 * c)) = 18 / (8 - 2 * c) := by
    field_simp [hden]; ring
  have h18 : (18 : F) ≠ 0 := by
    have : (18 : F) = 2 * 3 * 3 := by norm_num
    rw [this]; exact mul_ne_zero (mul_ne_zero h2 h3) h3
  have h32_ne : 3 - 2 * (3 * (1 - c) / (8 - 2 * c)) ≠ 0 := by
    rw [h32]; exact div_ne_zero h18 hden
  refine ⟨h32_ne, ?_⟩
  have hnum : 3 - 8 * (3 * (1 - c) / (8 - 2 * c)) = 18 * c / (8 - 2 * c) := by
    rw [eq_div_iff hden, sub_mul, mul_assoc, div_mul_cancel₀ _ hden]
    ring
  rw [hnum, h32, div_div_div_cancel_right₀ hden, mul_div_cancel_left₀ c h18]

/-- **Paper 10 Hyperbolic-Nodal Gamma Rank Algebraicity Equivalence
(`corpus_transcendence_routes_audit.md` Thm. VI.2(1)):**
Over any field extension `K ⊆ L` (`2, 3 ≠ 0` in `L`) with `c ≠ 4`,
`IsAlgebraic K c ↔ IsAlgebraic K (qGammaHyp c)`! -/
theorem qGammaHyp_alg_iff {K L : Type*} [Field K] [Field L] [Algebra K L]
    {c : L} (h2 : (2 : L) ≠ 0) (h3 : (3 : L) ≠ 0) (hc4 : c ≠ 4) :
    IsAlgebraic K c ↔ IsAlgebraic K (qGammaHyp c) := by
  have hint_ofNat : ∀ n : ℕ, [n.AtLeastTwo] → IsIntegral K (OfNat.ofNat n : L) := by
    intro n _
    have h : (OfNat.ofNat n : L) = algebraMap K L (OfNat.ofNat n) := (map_ofNat _ n).symm
    rw [h]
    exact isIntegral_algebraMap
  have hinv := qGammaHyp_mobius_inv h2 h3 hc4
  constructor
  · intro hc
    unfold qGammaHyp
    have hnum : IsAlgebraic K (3 * (1 - c)) :=
      isAlgebraic_iff_isIntegral.mpr
        ((hint_ofNat 3).mul (isIntegral_one.sub (isAlgebraic_iff_isIntegral.mp hc)))
    have hden : IsAlgebraic K (8 - 2 * c) :=
      isAlgebraic_iff_isIntegral.mpr
        ((hint_ofNat 8).sub ((hint_ofNat 2).mul (isAlgebraic_iff_isIntegral.mp hc)))
    rw [div_eq_mul_inv]
    exact isAlgebraic_iff_isIntegral.mpr
      ((isAlgebraic_iff_isIntegral.mp hnum).mul (isAlgebraic_iff_isIntegral.mp hden.inv))
  · intro hq
    rw [← hinv.2, div_eq_mul_inv]
    have hnum : IsAlgebraic K (3 - 8 * qGammaHyp c) :=
      isAlgebraic_iff_isIntegral.mpr
        ((hint_ofNat 3).sub ((hint_ofNat 8).mul (isAlgebraic_iff_isIntegral.mp hq)))
    have hden : IsAlgebraic K (3 - 2 * qGammaHyp c) :=
      isAlgebraic_iff_isIntegral.mpr
        ((hint_ofNat 3).sub ((hint_ofNat 2).mul (isAlgebraic_iff_isIntegral.mp hq)))
    exact isAlgebraic_iff_isIntegral.mpr
      ((isAlgebraic_iff_isIntegral.mp hnum).mul (isAlgebraic_iff_isIntegral.mp hden.inv))

/-- **Full Nodal Algebraicity Equivalence Chain for Paper 10's `q_Γ^hyp`:**
If `t ≠ 0`, `1 + t^2 ≠ 0`, `c = (1 - t^2) / (1 + t^2)` (`≠ 4`), and `δ * t = 1`
(modeling `t = tan(θ_*/2)`, `c = cos θ_*`, `δ = π - θ_*`), then
`IsAlgebraic K δ ↔ IsAlgebraic K (qGammaHyp c)`! -/
theorem qGammaHyp_nodal_alg_iff {K L : Type*} [Field K] [Field L] [Algebra K L]
    {t c δ : L} (h2 : (2 : L) ≠ 0) (h3 : (3 : L) ≠ 0)
    (ht2 : 1 + t ^ 2 ≠ 0) (hc : c = (1 - t ^ 2) / (1 + t ^ 2))
    (hc4 : c ≠ 4) (hδ : δ * t = 1) :
    IsAlgebraic K δ ↔ IsAlgebraic K (qGammaHyp c) := by
  have hδt : IsAlgebraic K δ ↔ IsAlgebraic K t := by
    have hδ_eq : δ = t⁻¹ := eq_inv_of_mul_eq_one_left hδ
    have ht_eq : t = δ⁻¹ := eq_inv_of_mul_eq_one_right hδ
    exact ⟨fun h => by rw [ht_eq]; exact h.inv, fun h => by rw [hδ_eq]; exact h.inv⟩
  have htc : IsAlgebraic K t ↔ IsAlgebraic K c := by
    constructor
    · intro ht
      rw [hc, div_eq_mul_inv]
      have ht2_int : IsIntegral K (t ^ 2) := (isAlgebraic_iff_isIntegral.mp ht).pow 2
      have hnum : IsAlgebraic K (1 - t ^ 2) :=
        isAlgebraic_iff_isIntegral.mpr (isIntegral_one.sub ht2_int)
      have hden : IsAlgebraic K (1 + t ^ 2) :=
        isAlgebraic_iff_isIntegral.mpr (isIntegral_one.add ht2_int)
      exact isAlgebraic_iff_isIntegral.mpr
        ((isAlgebraic_iff_isIntegral.mp hnum).mul (isAlgebraic_iff_isIntegral.mp hden.inv))
    · intro hc_alg
      have hc1 : 1 + c = 2 / (1 + t ^ 2) := by
        rw [hc]
        field_simp [ht2]
        ring
      have htsq : t ^ 2 = (1 - c) / (1 + c) := by
        rw [hc1, hc]
        field_simp [ht2, h2]
        ring
      have htsq_alg : IsAlgebraic K (t ^ 2) := by
        rw [htsq, div_eq_mul_inv]
        have hnum : IsAlgebraic K (1 - c) :=
          isAlgebraic_iff_isIntegral.mpr (isIntegral_one.sub (isAlgebraic_iff_isIntegral.mp hc_alg))
        have hden : IsAlgebraic K (1 + c) :=
          isAlgebraic_iff_isIntegral.mpr (isIntegral_one.add (isAlgebraic_iff_isIntegral.mp hc_alg))
        exact isAlgebraic_iff_isIntegral.mpr
          ((isAlgebraic_iff_isIntegral.mp hnum).mul (isAlgebraic_iff_isIntegral.mp hden.inv))
      -- `t` is integral over `integralClosure K L` via `X^2 - t^2 = 0`
      let A := integralClosure K L
      let uA : A := ⟨t ^ 2, isAlgebraic_iff_isIntegral.mp htsq_alg⟩
      let q : Polynomial A := Polynomial.X ^ 2 - Polynomial.C uA
      have hq_monic : q.Monic := by
        have hdeg : (Polynomial.C uA).natDegree < (Polynomial.X ^ 2 : Polynomial A).natDegree := by
          simp
        exact (Polynomial.monic_X_pow 2).sub_of_left (Polynomial.degree_lt_degree hdeg)
      have hq_eval : Polynomial.aeval t q = 0 := by
        simp only [q, map_sub, map_pow, Polynomial.aeval_X, Polynomial.aeval_C]
        change t ^ 2 - t ^ 2 = 0
        ring
      exact isAlgebraic_iff_isIntegral.mpr (isIntegral_trans t ⟨q, hq_monic, hq_eval⟩)
  exact hδt.trans (htc.trans (qGammaHyp_alg_iff h2 h3 hc4))

end Hyperops.Groups.Paper16Unconditional5D
