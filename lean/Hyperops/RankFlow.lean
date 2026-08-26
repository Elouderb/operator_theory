/-
# Theorem 2 of `theorems/no_go.md`: no-go for rank flows

A *rank flow* is a one-parameter group `S : ℝ → E → E` on a real normed space `E` of binary
operations, whose orbit through the addition-like generator `H₁` passes through multiplication
`H₂ = S 1 H₁` at time `1` and exponentiation `H₃ = S 1 H₂` at time `2`.  Theorem 2 says that,
once the orbit is a generator-strip rank curve — so that Theorem 1 (`Hyperops.tangent_vanishes`)
applies to its tangent at `H₂` — the hypotheses are contradictory.

The chain formalized here (`no_rank_flow`) is:

1. `RankFlow.orbit_hasDerivAt` (Lemma 5.5): the group law turns the germ at `0` into a
   derivative at every time, `γ' t = X (γ t)` for `γ t = S t H₁`.
2. `RankFlow.X_H₂_eq_zero` (Theorem 1 + separation of points): the tangent hypothesis (F5)
   plus `tangent_vanishes` force every point evaluation of `X H₂` to vanish, hence `X H₂ = 0`.
3. `eq_zero_of_locally_lipschitz` / `RankFlow.S_H₂_eq` (Lemma 5.8): Grönwall on a first-exit
   interval upgrades `X H₂ = 0` to `S t H₂ = H₂` for all `t ≥ 0`.
4. Hence `H₃ = S 1 H₂ = H₂`, contradicting `ev 2 3 H₃ = 2 ^ (3:ℝ) = 8 ≠ 6 = ev 2 3 H₂`
   (Lemma 5.6).

**Scope.** (F4) of `no_go.md` is an Osgood condition; here it is replaced by the stronger
Lipschitz bound `‖X P - X H₂‖ ≤ K ‖P - H₂‖` (`RankFlow.lip`), which is the case
`ω ρ = K ρ` of Osgood and is what Mathlib's Grönwall machinery consumes directly.  Note that
the difference form is essential to keep step 2 non-vacuous: the literal reading of (F4),
`‖X P‖ ≤ ω (‖P - H₂‖)` with `ω 0 = 0`, applied at `P = H₂` already gives `X H₂ = 0` without
any appeal to Theorem 1.  Hypothesis
(F5) is taken as an assumption (`RankFlow.tangent`) rather than derived from the strip
structure of §4; `tangent_of_strips` below shows how it follows from a two-sided derivative
together with the two one-sided strip tangents.
-/
import Hyperops.NoGo

namespace Hyperops

open Set Filter Real
open scoped Topology

/-! ### A local-Lipschitz uniqueness lemma at an equilibrium -/

/-- **Lemma 5.8, Lipschitz form.**  If `f : ℝ → E` is everywhere differentiable with
`f 0 = 0` and `‖f' t‖ ≤ K ‖f t‖ ` *whenever* `‖f t‖ < δ`, then `f` vanishes on `[0, ∞)`.

Only a local hypothesis is available, so the proof is a first-exit argument: let `c` be the
infimum of the times `≥ 0` at which `f` is nonzero; continuity gives `f c = 0` and `‖f‖ < δ`
on a right neighbourhood `[c, c + e]` of `c`, where Grönwall
(`eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right`) forces `f = 0`, contradicting the
definition of `c`. -/
theorem eq_zero_of_locally_lipschitz {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    {f g : ℝ → E} {δ K : ℝ} (hδ : 0 < δ)
    (hderiv : ∀ t : ℝ, HasDerivAt f (g t) t)
    (hbound : ∀ t : ℝ, ‖f t‖ < δ → ‖g t‖ ≤ K * ‖f t‖)
    (h0 : f 0 = 0) : ∀ t : ℝ, 0 ≤ t → f t = 0 := by
  have hcont : Continuous f := continuous_iff_continuousAt.2 fun t => (hderiv t).continuousAt
  -- Grönwall on any interval on which the Lipschitz bound is available.
  have key : ∀ c e : ℝ, f c = 0 → (∀ x ∈ Icc c (c + e), ‖f x‖ < δ) →
      ∀ x ∈ Icc c (c + e), f x = 0 := by
    intro c e hc hlt
    exact eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right (f' := g) (K := K)
      hcont.continuousOn (fun x _ => (hderiv x).hasDerivWithinAt) hc
      (fun x hx => hbound x (hlt x (Ico_subset_Icc_self hx)))
  by_contra hcon
  push Not at hcon
  obtain ⟨t₀, ht₀, hne⟩ := hcon
  set B : Set ℝ := {t : ℝ | 0 ≤ t ∧ f t ≠ 0} with hB
  have hBne : B.Nonempty := ⟨t₀, ht₀, hne⟩
  have hBbdd : BddBelow B := ⟨0, fun x hx => hx.1⟩
  set c := sInf B with hcdef
  have hc0 : 0 ≤ c := le_csInf hBne fun x hx => hx.1
  -- `f` vanishes strictly below `c`.
  have hbelow : ∀ x, 0 ≤ x → x < c → f x = 0 := by
    intro x hx hxc
    by_contra h
    exact absurd (csInf_le hBbdd (show x ∈ B from ⟨hx, h⟩)) (not_le.2 hxc)
  -- ... and at `c`, by continuity.
  have hfc : f c = 0 := by
    rcases eq_or_lt_of_le hc0 with h | h
    · rw [← h]; exact h0
    · have hclosed : IsClosed {x : ℝ | f x = 0} := isClosed_eq hcont continuous_const
      have hmem : c ∈ closure (Ico (0 : ℝ) c) := by
        rw [closure_Ico (ne_of_lt h)]; exact right_mem_Icc.2 h.le
      exact hclosed.closure_subset_iff.2 (fun x hx => hbelow x hx.1 hx.2) hmem
  -- A right neighbourhood of `c` on which the Lipschitz bound applies.
  have hnc : Tendsto (fun x => ‖f x‖) (𝓝 c) (𝓝 ‖f c‖) := (hcont.norm).continuousAt
  have hev : ∀ᶠ x in 𝓝 c, ‖f x‖ < δ :=
    hnc.eventually_lt_const (by rw [hfc, norm_zero]; exact hδ)
  obtain ⟨e, he, hee⟩ := Metric.eventually_nhds_iff.1 hev
  have hlt : ∀ x ∈ Icc c (c + e / 2), ‖f x‖ < δ := by
    intro x hx
    refine hee (?_ : dist x c < e)
    rw [Real.dist_eq, abs_of_nonneg (by linarith [hx.1])]
    linarith [hx.2]
  have hzero := key c (e / 2) hfc hlt
  -- but `c` is the infimum of the nonvanishing times, so some such time lies in `[c, c + e/2]`.
  obtain ⟨b, hbB, hblt⟩ := exists_lt_of_csInf_lt hBne (show sInf B < c + e / 2 by
    rw [← hcdef]; linarith)
  exact hbB.2 (hzero b ⟨csInf_le hBbdd hbB, hblt.le⟩)

/-! ### Rank flows (Definitions 5.1–5.3) -/

/-- **Definition 5.3 (rank flow), formalized.**  `E` stands for the Banach space `E_w` of
`no_go.md` §5.1; the affine structure is folded into `E` itself, so the operations `H₁ H₂ H₃`
are points of `E` and `ev a b` is the (continuous, linear) evaluation at `(a, b)`.

The fields are, in order: the evaluation family and its separation property (Remark 1.6);
the three hyperoperations with their values at `(a, b)` for `a, b > 0` (Lemma 5.6); the flow
and (F1), (F2); the generator field and (F3) *along the orbit*; (F4-Lip), the Lipschitz
strengthening of the Osgood condition (F4); and (F5), the tangent hypothesis supplied by
Theorem 1's setting. -/
structure RankFlow (E : Type*) [NormedAddCommGroup E] [NormedSpace ℝ E] where
  /-- The family of point evaluations `f ↦ f a b`, continuous and linear on `E`. -/
  ev : ℝ → ℝ → (E →L[ℝ] ℝ)
  /-- Evaluations separate points (Remark 1.6: this is why `E_w` and not `C(K)`). -/
  sep : ∀ P : E, (∀ a b : ℝ, 0 < a → 0 < b → ev a b P = 0) → P = 0
  /-- Addition, `H₁`. -/
  H₁ : E
  /-- Multiplication, `H₂`. -/
  H₂ : E
  /-- Exponentiation, `H₃`. -/
  H₃ : E
  /-- `H₂ a b = a * b`. -/
  ev_H₂ : ∀ a b : ℝ, 0 < a → 0 < b → ev a b H₂ = a * b
  /-- `H₃ a b = a ^ b` (real power). -/
  ev_H₃ : ∀ a b : ℝ, 0 < a → 0 < b → ev a b H₃ = a ^ b
  /-- The flow. -/
  S : ℝ → E → E
  /-- (F1a) `S 0 = id`. -/
  S_zero : ∀ P, S 0 P = P
  /-- (F1b) the group law. -/
  S_add : ∀ s t P, S (s + t) P = S s (S t P)
  /-- (F2a) the orbit reaches multiplication at time `1`. -/
  S_one_H₁ : S 1 H₁ = H₂
  /-- (F2b) and exponentiation at time `2`. -/
  S_one_H₂ : S 1 H₂ = H₃
  /-- The generator field. -/
  X : E → E
  /-- (F3) `X` is the velocity of the flow at every point of the orbit. -/
  hasDerivAt_S : ∀ t : ℝ, HasDerivAt (fun s => S s (S t H₁)) (X (S t H₁)) 0
  /-- (F4-Lip) `X` is Lipschitz at `H₂` along the orbit: the `ω ρ = K ρ` case of the Osgood
  condition (F4), stated as a bound on `X P - X H₂` rather than on `X P`.  The difference
  form matters: `‖X P‖ ≤ ω ‖P - H₂‖` with `ω 0 = 0` already forces `X H₂ = 0` (take
  `P = H₂`), which would make hypothesis (F5) — and with it Theorem 1 — idle. -/
  lip : ∃ δ K : ℝ, 0 < δ ∧ 0 < K ∧
    ∀ t : ℝ, ‖S t H₁ - H₂‖ < δ → ‖X (S t H₁) - X H₂‖ ≤ K * ‖S t H₁ - H₂‖
  /-- (F5) the orbit's tangent at `H₂` is simultaneously a left (addition-strip) and a right
  (multiplication-strip) generator tangent — hypothesis (T)+(★) of §3. -/
  tangent : ∃ (u v : ℝ → ℝ) (lam mu : ℝ), ∀ a b : ℝ, 0 < a → 0 < b →
      ev a b (X H₂) = lam * L u a b ∧ ev a b (X H₂) = mu * R v a b

namespace RankFlow

variable {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E] (F : RankFlow E)

/-- **Lemma 5.5.**  The orbit `γ t = S t H₁` solves `γ' = X ∘ γ`.  The group law turns the
germ at time `0` supplied by (F3) into a derivative at every time. -/
theorem orbit_hasDerivAt (t : ℝ) :
    HasDerivAt (fun r => F.S r F.H₁) (F.X (F.S t F.H₁)) t := by
  have hfun : (fun s : ℝ => F.S (s + t) F.H₁) = fun s : ℝ => F.S s (F.S t F.H₁) :=
    funext fun s => F.S_add s t F.H₁
  have h0 : HasDerivAt (fun s : ℝ => F.S (s + t) F.H₁) (F.X (F.S t F.H₁)) (t - t) := by
    rw [hfun, sub_self]; exact F.hasDerivAt_S t
  simpa using HasDerivAt.comp_sub_const t t h0

/-- **Theorem 1 applied at the junction.**  (F5) together with `tangent_vanishes` says every
point evaluation of `X H₂` vanishes; separation of points then gives `X H₂ = 0`. -/
theorem X_H₂_eq_zero : F.X F.H₂ = 0 := by
  obtain ⟨u, v, lam, mu, htan⟩ := F.tangent
  have hlr : ∀ a b : ℝ, 0 < a → 0 < b → lam * L u a b = mu * R v a b := fun a b ha hb => by
    rw [← (htan a b ha hb).1, ← (htan a b ha hb).2]
  have hvan := tangent_vanishes u v lam mu hlr
  exact F.sep _ fun a b ha hb => by rw [(htan a b ha hb).1, (hvan a b ha hb).1]

/-- **Lemma 5.8.**  Once `X H₂ = 0`, the Lipschitz bound (F4-Lip) makes `H₂` a genuine
equilibrium of the flow: `S t H₂ = H₂` for all `t ≥ 0`.  (Remark 5.4: `t ≥ 0` is all that is
needed, and by Remark 5.7 some such hypothesis is unavoidable — continuity of `X` alone does
not suffice.) -/
theorem S_H₂_eq (t : ℝ) (ht : 0 ≤ t) : F.S t F.H₂ = F.H₂ := by
  obtain ⟨δ, K, hδ, _, hlip⟩ := F.lip
  -- Theorem 1 removes the `X H₂` term from (F4-Lip).
  have hlip' : ∀ s : ℝ, ‖F.S (s + 1) F.H₁ - F.H₂‖ < δ →
      ‖F.X (F.S (s + 1) F.H₁)‖ ≤ K * ‖F.S (s + 1) F.H₁ - F.H₂‖ := by
    intro s hs
    have := hlip (s + 1) hs
    rwa [F.X_H₂_eq_zero, sub_zero] at this
  have hzero : ∀ s : ℝ, 0 ≤ s → F.S (s + 1) F.H₁ - F.H₂ = 0 := by
    refine eq_zero_of_locally_lipschitz (K := K) hδ
      (fun s => ((F.orbit_hasDerivAt (s + 1)).comp_add_const s 1).sub_const F.H₂)
      hlip' ?_
    rw [zero_add, F.S_one_H₁, sub_self]
  have h1 : F.S (t + 1) F.H₁ = F.H₂ := sub_eq_zero.1 (hzero t ht)
  calc F.S t F.H₂ = F.S t (F.S 1 F.H₁) := by rw [F.S_one_H₁]
    _ = F.S (t + 1) F.H₁ := (F.S_add t 1 F.H₁).symm
    _ = F.H₂ := h1

/-- **Lemma 5.6.**  `H₃ ≠ H₂`, witnessed at `(a, b) = (2, 3)`: `2 ^ 3 = 8 ≠ 6 = 2 * 3`. -/
theorem H₃_ne_H₂ : F.H₃ ≠ F.H₂ := by
  intro h
  have h8 : F.ev 2 3 F.H₃ = 8 := by
    rw [F.ev_H₃ 2 3 (by norm_num) (by norm_num),
      show (3 : ℝ) = ((3 : ℕ) : ℝ) by norm_num, Real.rpow_natCast]
    norm_num
  rw [h, F.ev_H₂ 2 3 (by norm_num) (by norm_num)] at h8
  norm_num at h8

/-- **Theorem 2 (`theorems/no_go.md` §5.3): no-go for rank flows.**  A rank flow whose orbit
is a generator-strip rank curve — in the sense that its tangent at the junction satisfies
(F5) — cannot exist: the hypotheses are contradictory. -/
theorem no_rank_flow (F : RankFlow E) : False := by
  refine F.H₃_ne_H₂ ?_
  rw [← F.S_one_H₂, F.S_H₂_eq 1 zero_le_one]

end RankFlow

/-! ### (F5) from the two one-sided strip tangents

Hypothesis (F5) of `RankFlow` is an assumption about the point evaluations of `X H₂`.  The
following lemma is the bridge from the shape in which §4 actually delivers the data: the
orbit is differentiable in `E` at the junction, and *separately*, on each strip, the real
function `t ↦ (γ t)(a, b)` has a one-sided derivative there — the left one of the form
`lam * L u a b` (Definition 4.4 / Proposition 4.5 on the addition strip), the right one of
the form `mu * R v a b` (on the multiplication strip).  Because `ev a b` is a *continuous
linear* functional, the `E`-derivative `D` maps to a genuine two-sided derivative of that
real function, and one-sided derivatives at a point of `ℝ` are unique
(`uniqueDiffWithinAt_Iic`, `uniqueDiffWithinAt_Ici`); so both one-sided values must equal
`ev a b D`.  Applied to `γ = fun t => S t H₁` and `D = X H₂` this produces exactly the
`tangent` field of `RankFlow`. -/
theorem tangent_of_strips {E : Type*} [NormedAddCommGroup E] [NormedSpace ℝ E]
    (ev : ℝ → ℝ → (E →L[ℝ] ℝ)) (γ : ℝ → E) (D : E) (u v : ℝ → ℝ) (lam mu : ℝ)
    (hγ : HasDerivAt γ D 1)
    (hleft : ∀ a b : ℝ, 0 < a → 0 < b →
      HasDerivWithinAt (fun t => ev a b (γ t)) (lam * L u a b) (Iic 1) 1)
    (hright : ∀ a b : ℝ, 0 < a → 0 < b →
      HasDerivWithinAt (fun t => ev a b (γ t)) (mu * R v a b) (Ici 1) 1) :
    ∀ a b : ℝ, 0 < a → 0 < b →
      ev a b D = lam * L u a b ∧ ev a b D = mu * R v a b := by
  intro a b ha hb
  have hcomp : HasDerivAt (fun t => ev a b (γ t)) (ev a b D) 1 := by
    simpa [Function.comp_def] using (ev a b).hasFDerivAt.comp_hasDerivAt 1 hγ
  exact ⟨(uniqueDiffWithinAt_Iic 1).eq_deriv _ hcomp.hasDerivWithinAt (hleft a b ha hb),
    (uniqueDiffWithinAt_Ici 1).eq_deriv _ hcomp.hasDerivWithinAt (hright a b ha hb)⟩

end Hyperops
