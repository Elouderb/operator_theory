# Lean formalization status

Mapping: informal theorem → Lean declaration → status. Package `Hyperops`, Mathlib `v4.34.0-rc2`.

## Part B

Files: `Hyperops/Degeneracy.lean`, `Hyperops/NoGo.lean`.
Checked with `lake env lean Hyperops/<File>.lean` (clean) and `#print axioms` on every
theorem below: all depend only on `propext, Classical.choice, Quot.sound` — **no `sorry`**.

### Endpoint degeneracy (checkpoint §22.1) — `Hyperops/Degeneracy.lean`

`Φ q x = (1 - q) * x + q * Real.log x` (`Hyperops.Φ`, `noncomputable`).

| Informal statement | Lean declaration | Status |
|---|---|---|
| `Φ_0 = id`, `Φ_1 = ln` (strip endpoints) | `Hyperops.Φ_zero`, `Hyperops.Φ_one` | ✅ |
| `Φ_q` is the affine combination `(1-q)·id + q·ln` | `Hyperops.Φ_eq_affine_combination` | ✅ |
| **D4** endpoint-degeneracy preservation, additive form: `f a + f b = f c` and `g a + g b = g c` ⟹ same for `(1-q)f + qg` | `Hyperops.degenerate_of_affine_combination` | ✅ |
| **D4′** same for the multiplicative-strip relation `b·f a = f c` | `Hyperops.degenerate_of_affine_combination_smul` | ✅ |
| **D1** first strip: `a+b = c = ab`, `a,b > 0` ⟹ `Φ_q a + Φ_q b = Φ_q c` for all `q` | `Hyperops.first_strip_degenerate` | ✅ |
| **D2** second strip: `ab = c = a^b` (rpow), `a > 0` ⟹ `b · Φ_q a = Φ_q c` for all `q` | `Hyperops.second_strip_degenerate` | ✅ |
| `ln 4 = 2 ln 2` | `Hyperops.log_four` | ✅ |
| **D3a** `Φ_q 2 + Φ_q 2 = Φ_q 4` for all `q` | `Hyperops.two_two_four_first` | ✅ |
| **D3b** `2 · Φ_q 2 = Φ_q 4` for all `q` | `Hyperops.two_two_four_second` | ✅ |
| **D3** both endpoints (the `2[r]2 = 4` invariant) | `Hyperops.two_two_four` | ✅ |

**Added hypotheses:** none beyond the informal statements. D2 does not need `0 < b`
(`Real.log_rpow` only requires `0 < a`), so it is stated without it — a *weaker*
hypothesis set than the informal lemma, not a stronger one.

**Scope note (what D1/D2 do and do not say).** The Lean statements are the *generator-level*
relations `Φ_q a + Φ_q b = Φ_q c` and `b · Φ_q a = Φ_q c`. The informal conclusions
`A_q(a,b) = c` and `M_q(a,b) = c` follow by applying `Φ_q⁻¹`, which is not formalized here
(it would require the invertibility of `Φ_q` on `(0,∞)`, i.e. Part A's territory).
*Update:* this gap is now closed — `Hyperops/ConstructionA.lean` proves `Φ_injOn` and the
operation-level `A_two_two : A q 2 2 = 4`, `M_two_two : M q 2 2 = 4` for `q ∈ (0,1)`.

### No-go Theorem 1 and the tangent kernels (`theorems/no_go.md` §2–§3) — `Hyperops/NoGo.lean`

`L u a b = a * b * (u a + u b - u (a*b))`, `R v a b = b * v a - v (a*b)` (`Hyperops.L`, `Hyperops.R`).

| Informal statement | Lean declaration | Status |
|---|---|---|
| `L u a 1 = a·u 1`, `R v a 1 = 0`, `L u 1 b = b·u 1`, `R v 1 b = b·v 1 − v b` (Step 1/2 evaluations) | `Hyperops.L_apply_one_right`, `R_apply_one_right`, `L_apply_one_left`, `R_apply_one_left` | ✅ |
| **N1 = Theorem 1 (§3)** `λ·L_u = μ·R_v` pointwise on `(0,∞)²` ⟹ both vanish identically | `Hyperops.tangent_vanishes` | ✅ |
| **N2 = Lemma 2.5(1)** `R_v ≡ 0` ⟺ `∃ D, v x = D·x` on `(0,∞)` | `Hyperops.R_eq_zero_iff` | ✅ |
| **N3 = Lemma 2.5(2), first half** `L_u ≡ 0` ⟺ `u(ab) = u a + u b` on `(0,∞)` | `Hyperops.L_eq_zero_iff` | ✅ |
| **N4 = Lemma 2.4** `L_{u + C·ln} = L_u` on `(0,∞)²` | `Hyperops.L_add_log` | ✅ |
| **N4 = Lemma 2.4** `R_{v + D·id} = R_v` | `Hyperops.R_add_id` | ✅ |
| **Cor. 2.6** `ln ∈ ker L`, `id ∈ ker R` | `Hyperops.L_log`, `Hyperops.R_id` | ✅ |
| **N5** Cauchy: `w` continuous + additive on `ℝ` ⟹ `w s = s·w 1` | `Hyperops.additive_continuous_linear` | ✅ |
| **N5 = Lemma 2.5(2), second half** `u` continuous on `(0,∞)` + `u(ab)=u a+u b` ⟹ `u x = u(e)·ln x` | `Hyperops.log_of_continuous` | ✅ |
| **Cor. 2.6** under continuity, `L_u ≡ 0` ⟺ `∃ C, u x = C·ln x` | `Hyperops.L_eq_zero_iff_log` | ✅ |

**Added hypotheses:**

* **N1 `tangent_vanishes` — none.** The informal Theorem 1 is stated for a rank curve
  differentiable at `r = 2`; that hypothesis is exactly what produces `(★)`
  `λ·L_u = μ·R_v`, which is taken as the Lean hypothesis `h`. Everything downstream is
  pure algebra plus a case split on `μ = 0`, with no regularity on `u` or `v`, matching
  the paper's claim. Note the paper's `(★)` is the `λ = μ = 1` case; the Lean statement is
  the more general clock-speed form the card asks for, and it is genuinely more general:
  with `λ = μ = 0` it is vacuously true, and with `λ, μ ≠ 0` it gives the paper's result.
* **N1 Step 1 detail:** the informal proof concludes `u 1 = 0` from `a·u 1 = 0` for all
  `a > 0`. With a clock speed `λ` present the correct conclusion is `λ·u 1 = 0` (the Lean
  `step1`), obtained by instantiating at `a = 2`; `u 1 = 0` itself need not hold when
  `λ = 0`. The rest of the argument only ever uses `λ·u 1 = 0`, so nothing is lost.
* **N5 `log_of_continuous`:** continuity is stated as `ContinuousOn u (Set.Ioi 0)`, the
  literal reading of "continuous on `(0,∞)`". The paper's Lemma 2.5(2) lists weaker
  sufficient conditions (continuity at a point, measurability, local boundedness,
  monotonicity, Baire property); only the continuity case is formalized. The constant is
  identified concretely as `C = u (exp 1)`, i.e. `u e`, rather than left existential.
  Mathlib input: `map_real_smul` (`Mathlib/Topology/Instances/RealVectorSpace.lean`) — a
  continuous additive map of real vector spaces is `ℝ`-linear.

**Not formalized (out of Part B scope):** the passage from a rank curve `H_r` to
hypothesis (T) (Corollary 2.2), Remark 3.2's Construction-A counterexample, and the
non-continuous cases of Lemma 2.5(2) (Hamel bases).

## Part A — wobble selection (`Hyperops/Wobble.lean`)

Source: `theorems/wobble_selection.md` §1 (Lemma 1.1, Theorem A) and §4 (Theorem D.3).
All declarations below compile with **no `sorry`** (`lake env lean Hyperops/Wobble.lean`);
`#print axioms` reports only `propext, Classical.choice, Quot.sound` for each headline
result.

| Informal statement | Lean declaration | Status |
|---|---|---|
| Theorem D.3 — `p(a,2b)=2p(a,b)` + bounded ⟹ `p≡0` | `Hyperops.doubling_bounded_zero` | proved |
| (iteration step `p(2^k b)=2^k p b`) | `Hyperops.doubling_pow` | proved |
| Lemma 1.1 — 1-periodic + convex on an interval of length > 1 ⟹ constant | `Hyperops.periodic_convexOn_const` | proved |
| Theorem A(1), wobble form — `F b = b·Φa + p b` convex on length > 1 ⟹ `p ≡ 0` | `Hyperops.wobble_eq_zero_of_convexOn` | proved |
| Theorem A(1), `F` form — `F b = b·Φa` | `Hyperops.theoremA_selection` | proved |
| Theorem A(1), concave case | `Hyperops.theoremA_selection_concave` | proved |
| Sharpness: length exactly 1 (closed) does **not** suffice | `Hyperops.exists_nonzero_wobble_convexOn_Icc` | proved |

Supporting lemmas (general convexity facts, proved here because Mathlib has no direct
equivalent): `Hyperops.ConvexOn.le_of_flat_chord` (a convex function is bounded above by
the common endpoint value on a flat chord) and `Hyperops.ConvexOn.eq_of_three_eq` (equal
values at three points force constancy in between). `Hyperops.concaveOn_mul_const` and
`Hyperops.fractWobble*` are auxiliary.

### Hypotheses added for the formalization

**None.**  The Lean statements match the informal ones as given in the delegation brief:

* `doubling_bounded_zero` takes boundedness as `∃ M, ∀ b, |p b| ≤ M` and the doubling law
  `∀ b, p (2*b) = 2 * p b` — exactly the hypotheses of Theorem D.3 in wobble coordinates.
* `periodic_convexOn_const` uses the *open* interval `Set.Ioo c (c+ℓ)` with `1 < ℓ`.  This
  matches the informal proof, which explicitly restricts to the interior of `J`
  (convexity on `J` implies convexity on its interior), so the open-interval form is the
  general one.
* Theorem A is stated for a fixed base: `Φa : ℝ` is the constant `Φ(a)` and
  `p : ℝ → ℝ` is `p(a, ·)`.  No injectivity or continuity of the generator is used.

### Proof notes

Lemma 1.1 is proved **without** derivatives: instead of "the right derivative exists and
is nondecreasing", the Lean proof uses `ConvexOn.slope_mono_adjacent` only.  The key
step picks `δ := min ((ℓ-1)/4) (1/2)` so that `c+δ`, `c+2δ`, `c+δ+1`, `c+1+2δ` all lie in
the interval, derives `p(c+δ) = p(c+2δ) = p(c+δ+1)` from periodicity plus two slope
inequalities, and then applies `ConvexOn.eq_of_three_eq` to get constancy on an interval
of length 1; periodicity (via `⌈c+δ-y⌉` and `Function.Periodic.int_mul`) spreads it to
`ℝ`.  Full write-up: `lean/notes_wobble.md`.

## Theorem 4 — part 1

Source: `theorems/characterization.md` §5 (Thm 3 mechanism) and §6 (Thm 4).
Files: `Hyperops/Char/Interfaces.lean` (shared, lead-owned), `Hyperops/Char/Strip2.lean`,
`Hyperops/Char/Transport.lean`, `Hyperops/Char/Main.lean`. Namespace `Hyperops.Char`.
Each file checks clean with `lake env lean Hyperops/Char/<File>.lean`.

**`Strip2.lean` and `Transport.lean` contain no `sorry`**; `#print axioms` on every
theorem in them reports only `propext, Classical.choice, Quot.sound`.

| Informal statement | Lean declaration | Status |
|---|---|---|
| Thm 3 mechanism: (F2) ⟹ `Φ x / ln x` constant on level sets of `x / ln x` (`a = x`, `b = y/x`) | `Hyperops.Char.level_set_of_L2` | ✅ |
| every `v > e` has a partner `x₁ ∈ (1,e)` with `x₁/ln x₁ = v` (IVT) | `Hyperops.Char.exists_small_partner` | ✅ |
| those partners crowd towards `1` as `v → ∞` | `Hyperops.Char.small_partner_near_one` | ✅ |
| `ln x / x → 0`, `x / ln x → ∞` (`x → ∞`) | `Hyperops.Char.tendsto_log_div_self_atTop`, `tendsto_self_div_log_atTop` | ✅ |
| `w(t) = t e^{-t}`, `w(ln x) = ln x / x`, `w'(0) = 1` | `Hyperops.Char.wfun`, `wfun_log`, `hasDerivAt_wfun`, `analyticAt_wfun` | ✅ |
| §6 Step 2: `w` has an **analytic local inverse** `τ` at `0` with `τ 0 = 0`, `τ(w t) = t` near `0` | `Hyperops.Char.analytic_local_inverse_wfun` | ✅ |
| §6 Step 2: `F` analytic at `0` with `F 0 = 0` factors as `F t = t · K t`, `K` analytic | `Hyperops.Char.exists_factor` | ✅ |
| **Lemma A** (§6 Steps 1–2): analytic at `1` + (F2) ⟹ `Φ x = Φ(1)·x + ln x · g(ln x / x)` for `x ≥ X₀` and for `x ∈ (1, 1+δ)`, `g` analytic at `0` | `Hyperops.Char.transport` | ✅ |
| **Theorem 4** (§6): (F1) + (F2) + real-analytic on `(0,∞)` ⟹ `∃ A B, Φ x = A x + B ln x` on `(0,∞)` | `Hyperops.Char.theorem4` | ✅ unconditional (Lemma R closed; lead-verified full rebuild, standard axioms only) |

`theorem4` is fully assembled and compiles; after Lemma R closed and a full rebuild,
`#print axioms Hyperops.Char.theorem4` reports `[propext, Classical.choice, Quot.sound]`
(lead-verified). No open links remain. Lemma R is proved in `Hyperops/Char/Residual.lean`
(part 2 below), whose statement is

```
theorem residual_ne_zero (g g₁ : ℝ → ℝ) (K : ℕ) (hK : 1 ≤ K) (h : ℝ) (hh : h ≠ 0)
    (hg₁ : AnalyticAt ℝ g₁ 0) (hg₁0 : g₁ 0 = h)
    (hfac : ∀ᶠ w in nhds (0 : ℝ), g w = w ^ K * g₁ w) :
    ∀ᶠ x in Filter.atTop,
      Psi g x + Psi g (x / (x - 1)) - Psi g (x ^ 2 / (x - 1)) ≠ 0
```

Once that closes, `theorem4` is unconditional with no further change to part 1.

### Hypotheses added for the formalization (part 1)

**None beyond the informal statements**, with two deliberate restatements:

* `transport` records the shape `Φ x = Φ 1 · x + ln x · g(ln x / x)` (`Psi g`) instead of the
  Laurent series (6.1). This is equivalent and is what §6 Steps 3–5 actually consume; the
  coefficients `h_k` of (6.1) are the Taylor coefficients of `g` at `0`.
* `theorem4` assumes real-analyticity on all of `(0,∞)` (`AnalyticOnNhd ℝ Φ (Set.Ioi 0)`),
  i.e. the second sentence of the informal Theorem 4. The weaker "neighbourhood of
  `[1,∞)`" version giving the identity only on `[1,∞)` is not separately formalized.

### Proof notes (part 1)

* §6 Step 4's induction on `k` is replaced by a single order-of-vanishing argument:
  `AnalyticAt.exists_eventuallyEq_pow_smul_nonzero_iff` (valid over any nontrivially normed
  field, so over `ℝ`) splits into `g̃ ≡ 0` near `0` (identity theorem on the preconnected set
  `(0,∞)`, via `AnalyticOnNhd.eqOn_zero_of_preconnected_of_eventuallyEq_zero`) and
  `g̃ w = w^K · g₁(w)` with `K ≥ 1`, `g₁(0) ≠ 0`, which Lemma R contradicts at the locus point
  `a = x`, `b = x/(x-1)`, `c = x²/(x-1)` of `Hyperops.Char.locus_point`.
* The analytic local inverse of `w(t) = t e^{-t}` (the Lambert-`W` step of §6 Step 2) is
  Mathlib's `AnalyticAt.analyticAt_localInverse` together with
  `HasStrictDerivAt.eventually_left_inverse`; no Lambert `W` is needed.
* The factorization `F t = t · K t` uses `dslope`:
  `HasFPowerSeriesAt.has_fpower_series_dslope_fslope` and `sub_smul_dslope_of_zero`.
* Transport from `x` near `1` to `x` large uses only `level_set_of_L2` plus the identity
  `ln x₁ / x₁ = ln x / x` on a common level set of `x / ln x` — the inverse `τ` is never
  evaluated at large `x`.

## Theorem 4 — part 2 (Lemma R) — `Hyperops/Char/Residual.lean`

**Certified, `sorry`-free.** `#print axioms Hyperops.Char.residual_ne_zero` reports
`[propext, Classical.choice, Quot.sound]`. This closes the last open link of the Theorem 4
chain recorded in "Theorem 4 — part 1" above (that section's "modulo `residual_ne_zero`"
caveat and its `sorryAx` line are now stale; `Hyperops/Char/` contains no `sorry`).

| Informal statement (`theorems/characterization.md` §6 Step 4) | Lean declaration | Status |
|---|---|---|
| residual `Φ̃(a)+Φ̃(b)−Φ̃(c) ≠ 0` eventually, for `a = x`, `b = x/(x−1)`, `c = x²/(x−1)` | `Hyperops.Char.residual_ne_zero` | ✅ |
| quantitative core in the `σ = log x` variable | `Hyperops.Char.resG_residual_ne_zero` | ✅ |
| `Psi g u = resG g₁ K (log u)` where the factorization applies | `Hyperops.Char.psi_eq_resG` | ✅ |
| `(resG g₁ K)' σ = σ^{K+1} e^{−Kσ} · resD g₁ K σ` | `Hyperops.Char.hasDerivAt_resG` | ✅ |
| `resD g₁ K σ → −(K·h)` as `σ → ∞` | `Hyperops.Char.resD_tendsto` | ✅ |

### Hypotheses added for the formalization (part 2)

None. `residual_ne_zero` is proved with exactly the statement fixed in
`Hyperops/Char/Interfaces.lean` (all of `hK`, `hh`, `hg₁`, `hg₁0`, `hfac` are used, and no
extra hypothesis is introduced).

### Proof notes (part 2)

* Change of variable `σ = log u`. With `resV σ = σ e^{−σ}` and
  `resG g₁ K σ = σ^{K+1} e^{−Kσ} g₁ (resV σ)` one has `Psi g u = resG g₁ K (log u)` whenever
  `|resV (log u)| < ε` (`psi_eq_resG`). Since `x²/(x−1) = x · (x/(x−1))`, the three
  logarithms are `s`, `η`, `s + η` with `s = log x`, `η = log (x/(x−1))`, so the residual is
  exactly `resG s + resG η − resG (s+η)` — no separate expansion of `log c` is needed.
* `η` is squeezed by `Real.log_le_sub_one_of_pos` applied to `x/(x−1)` and to `(x−1)/x`:
  `e^{−s} = 1/x ≤ η ≤ 1/(x−1) ≤ 2/x = 2 e^{−s}` for `x ≥ 2`.
* §6 Step 4's integral `∫_a^c Φ̃′` is replaced by the mean value theorem
  (`exists_hasDerivAt_eq_slope`) on `[s, s+η]`: `resG s − resG (s+η) = −η · resG′ ξ`. Because
  `resD → −(K·h)` uniformly past a threshold, the unspecified `ξ` costs nothing — only the
  crude bounds `s ≤ ξ ≤ s+1` are used. This avoids any second-derivative estimate.
* The proof only needs the leading term to dominate, not the exact limit `K·h`:
  `|resG s − resG (s+η)| ≥ e^{−s} s^{K+1} e^{−Ks} e^{−K} · (K|h|/2)` while
  `|resG η| ≤ 2^{K+1}(|h|+1) · e^{−s} e^{−Ks}`, and `s^{K+1} → ∞` closes the gap
  (`res_threshold`). Bounding `|g₁|` by `|h|+1` near `0` uses only `ContinuousAt`.
* Numerical sanity check of the sign and of the `K·h` limit (K = 1,2,3; x up to 1e32):
  `scratch/residual_numerics.txt`.

## Theorem 2 (rank-flow no-go) — `Hyperops/RankFlow.lean`

Informal source: `theorems/no_go.md` §5 (Definitions 5.1–5.3, Lemmas 5.5, 5.6, 5.8,
Theorem 2). Checked with `lake env lean Hyperops/RankFlow.lean` (clean, no warnings) and
`lake build Hyperops.RankFlow`. **No `sorry`.** `#print axioms` on every declaration below:
`[propext, Classical.choice, Quot.sound]` — standard axioms only.

The setting is a real normed space `E` (playing the role of `E_w` of Definition 5.1, with the
affine structure of `𝒜 = H₂ + E_w` folded into `E`), a family of continuous linear point
evaluations `ev : ℝ → ℝ → (E →L[ℝ] ℝ)` that separates points (Remark 1.6), and the bundled
hypothesis record `Hyperops.RankFlow E`.

| Informal statement | Lean declaration | Status |
|---|---|---|
| Definitions 5.1–5.3 + (F1)–(F5), bundled | `Hyperops.RankFlow` (structure) | ✅ |
| Lemma 5.8, Lipschitz form: `f 0 = 0`, `f' = g`, `‖g t‖ ≤ K‖f t‖` while `‖f t‖ < δ` ⟹ `f ≡ 0` on `[0,∞)` | `Hyperops.eq_zero_of_locally_lipschitz` | ✅ |
| Lemma 5.5: the orbit solves `γ' = X ∘ γ` | `Hyperops.RankFlow.orbit_hasDerivAt` | ✅ |
| Theorem 1 at the junction: (F5) ⟹ `X H₂ = 0` | `Hyperops.RankFlow.X_H₂_eq_zero` | ✅ |
| Lemma 5.8 applied: `X H₂ = 0` + (F4-Lip) ⟹ `S t H₂ = H₂` for `t ≥ 0` | `Hyperops.RankFlow.S_H₂_eq` | ✅ |
| Lemma 5.6: `H₃ ≠ H₂` (witness `2 ^ 3 = 8 ≠ 6 = 2 · 3`) | `Hyperops.RankFlow.H₃_ne_H₂` | ✅ |
| **Theorem 2**: no rank flow exists — the hypotheses are contradictory | `Hyperops.RankFlow.no_rank_flow : ∀ (F : RankFlow E), False` | ✅ |
| Stretch: (F5) from an `E`-derivative plus the two one-sided strip tangents | `Hyperops.tangent_of_strips` | ✅ |

Mathlib inputs: `eq_zero_of_abs_deriv_le_mul_abs_self_of_eq_zero_right`
(`Mathlib/Analysis/ODE/Gronwall.lean`, i.e. Grönwall with `δ = ε = 0`),
`HasDerivAt.comp_sub_const` / `comp_add_const` (`Deriv/Shift.lean`),
`uniqueDiffWithinAt_Iic` / `uniqueDiffWithinAt_Ici`, `UniqueDiffWithinAt.eq_deriv`,
`ContinuousLinearMap.hasFDerivAt`, `Real.rpow_natCast`.

### Added / changed hypotheses (scope notes)

* **(F4) Osgood → Lipschitz.** The informal (F4) is an Osgood modulus `ω` with
  `∫_0 dρ/ω = ∞`; the Lean field `RankFlow.lip` is the special case `ω ρ = K ρ`, i.e.
  `∃ δ K > 0, ∀ P on the orbit, ‖P − H₂‖ < δ → ‖X P − X H₂‖ ≤ K‖P − H₂‖`. This is the
  hypothesis `no_go.md` itself singles out as the typical case ("(F4) holds whenever `X` is
  Lipschitz near `H₂` … in particular whenever `X` is `C¹`", Remark 5.11), and it is what
  Mathlib's Grönwall machinery consumes directly. The genuinely-Osgood case (a modulus that
  is not Lipschitz, e.g. `ω ρ = 3ρ^{2/3}` fails the integral test, but `ω ρ = ρ|ln ρ|` does
  not) is **not** formalized; that would need an Osgood comparison lemma, which Mathlib does
  not currently have.
* **(F4) restated in difference form — a correction to the informal statement.** `no_go.md`
  writes (F4) as `‖X(P)‖ ≤ ω(‖P − H₂‖)`. As literally stated this is *self-defeating*:
  `H₂ = 𝒮₁(H₁) ∈ 𝒪_orb` and `‖H₂ − H₂‖ = 0 < δ`, so (F4) instantiated at `P = H₂` already
  gives `‖X(H₂)‖ ≤ ω(0) = 0`. Under (F4)-as-written, `X(H₂) = 0` is free and Theorem 2's
  appeal to Theorem 1 — hence hypothesis (F5) and the whole strip analysis — is idle. The
  Lean field therefore bounds `‖X P − X H₂‖`, which is the honest reading of "`X` is
  Lipschitz near `H₂`" and does **not** force `X H₂ = 0`. With it, `X_H₂_eq_zero` (i.e.
  `tangent_vanishes`) is genuinely load-bearing in `no_rank_flow`. **Recommendation for the
  paper:** restate (F4) as `‖X(P) − X(H₂)‖ ≤ ω(‖P − H₂‖)`.
* **(F5) is a hypothesis, not a derivation.** The field `RankFlow.tangent` asserts
  `∃ u v λ μ, ∀ a,b > 0, ev a b (X H₂) = λ · L u a b = μ · R v a b` — hypothesis (T)+(★) of
  §3, which §§2 and 4 derive from the generator-strip structure ((F5-i)/(F5-ii)). That
  derivation (Corollary 2.2, Corollary 3.3, Propositions 4.5/4.6) is not formalized. The
  stretch lemma `tangent_of_strips` closes the last step of it: if `γ` is differentiable at
  the junction `t = 1` with derivative `D ∈ E`, and for each `(a, b)` the real function
  `t ↦ (γ t)(a,b)` has left derivative `λ · L u a b` and right derivative `μ · R v a b`
  there (as `HasDerivWithinAt … (Iic 1) 1` / `(Ici 1) 1`), then `ev a b D` equals both.
  Continuity and linearity of `ev a b` turn the `E`-derivative into a two-sided real
  derivative; uniqueness of one-sided derivatives on `ℝ` does the rest.
* **(F1) only used for `s, t ≥ 0`, and the conclusion is one-sided.** `S_H₂_eq` proves
  `S t H₂ = H₂` for `t ≥ 0` only, which is all Theorem 2 needs (Remark 5.4). The field
  `S_zero` is recorded for fidelity to (F1) but is not used in the proof; nor is
  invertibility of the flow. So the Lean theorem covers *semigroups* verbatim, provided (F3)
  is read with a two-sided derivative at `0` (`hasDerivAt_S`), which is the one place a
  two-sided limit is genuinely used.
* **(F3) is stated on the orbit only**, as in the informal text: `hasDerivAt_S` quantifies
  over `S t H₁`, not over all of `𝒪`. `orbit_hasDerivAt` recovers the derivative at every
  time from the group law alone.
* **The weight `w` and the Banach space `E_w`** are not constructed. `E` is an arbitrary real
  normed space and the two properties actually used — continuity/linearity of evaluations and
  separation of points — are hypotheses (`ev`, `sep`). Completeness is never needed:
  Grönwall's inequality is a comparison argument, not an existence theorem. Remark 5.11's
  point (the model space must consist of functions on all of `X × X`, cf. Example 1.7) is
  therefore inherited from `sep` being quantified over *all* `a, b > 0`.
* **Lemma 5.6's second half not formalized:** only `H₃(2,3) = 8 ≠ 6 = H₂(2,3)` is used. The
  statement that the coincidence set `{a^b = ab}` has empty interior is not needed for the
  contradiction and is omitted.
* **Corollary 5.10 (the same contradiction at rank 3)** is not formalized.

---

## Lambert W / Construction A

Files: `Hyperops/LambertW.lean`, `Hyperops/ConstructionA.lean`.
Checked with `lake env lean Hyperops/<File>.lean` (clean) and `lake build Hyperops.LambertW
Hyperops.ConstructionA` (green). `#print axioms` on `lambertW_spec`, `eq_lambertW`,
`lambertW_strictMonoOn`, `Φ_strictMonoOn`, `Φ_inv`, `Φ_A`, `A_assoc`, `A_two_two`, `A_e`,
`Φ_M`, `M_succ`, `M_two_two`, `C_a_plus`: every one depends only on
`propext, Classical.choice, Quot.sound` — **no `sorry`**.

Numerical reference: `../verify_construction_A.py` (`A_cf`, `M_cf`, `e_q`, `a_plus`, `C`);
the Lean definitions are literally those formulas.

### The Lambert `W` principal branch on `[0,∞)` — `Hyperops/LambertW.lean`

Mathlib (at this pin) has no Lambert `W`, so the branch is constructed from scratch:
`wexp y = y·eʸ` is continuous and strictly increasing on `[0,∞)` with `wexp 0 = 0` and
`wexp y ≥ y → ∞`, so the IVT on `[0,x]` gives a unique preimage of every `x ≥ 0`.

| Informal statement | Lean declaration | Status |
|---|---|---|
| `y ↦ y eʸ` | `Hyperops.wexp` | ✅ |
| `y eʸ` continuous | `Hyperops.wexp_continuous` | ✅ |
| `y eʸ` strictly increasing on `[0,∞)`, hence injective | `Hyperops.wexp_strictMonoOn`, `Hyperops.wexp_injOn` | ✅ |
| `y ≤ y eʸ` for `y ≥ 0`; `y eʸ → ∞` | `Hyperops.le_wexp`, `Hyperops.wexp_tendsto_atTop` | ✅ |
| `∀ x ≥ 0, ∃ y ≥ 0, y eʸ = x` (IVT on `[0,x]`) | `Hyperops.exists_wexp_eq` | ✅ |
| `∀ x ≥ 0, ∃! y ≥ 0, y eʸ = x` | `Hyperops.exists_unique_wexp` | ✅ |
| `W₀` on `[0,∞)` (junk value `0` for `x < 0`) | `Hyperops.lambertW` | ✅ |
| `0 ≤ W(x)` for `x ≥ 0` | `Hyperops.lambertW_nonneg` | ✅ |
| **`W(x)·e^{W(x)} = x`** for `x ≥ 0` | `Hyperops.lambertW_spec` (`lambertW_wexp`) | ✅ |
| uniqueness: `y ≥ 0`, `y eʸ = x` ⟹ `y = W(x)` | `Hyperops.eq_lambertW` | ✅ |
| `W(y eʸ) = y` for `y ≥ 0` | `Hyperops.lambertW_exp_mul` | ✅ |
| `W(0) = 0`; `W(x) > 0` for `x > 0` | `Hyperops.lambertW_zero`, `Hyperops.lambertW_pos` | ✅ |
| `W` strictly increasing on `[0,∞)` | `Hyperops.lambertW_strictMonoOn` | ✅ |
| `Ω = W(1) > 0` (numerically `0.5671432904…`) | `Hyperops.lambertW_one_pos` | ✅ |

### Construction A closed forms (checkpoint §17–§21, §29, §37) — `Hyperops/ConstructionA.lean`

`α q = (1-q)/q` (`Hyperops.α`), standing hypotheses `0 < q`, `q < 1`.

| Informal statement | Lean declaration | Status |
|---|---|---|
| `α q > 0` on `q ∈ (0,1)` | `Hyperops.α_pos` | ✅ |
| §17 `Φ_q x = q(α x + ln x)` | `Hyperops.Φ_eq_mul` | ✅ |
| `Φ_q` strictly increasing on `(0,∞)` for `q ∈ [0,1]`, hence injective | `Hyperops.Φ_strictMonoOn`, `Hyperops.Φ_injOn` | ✅ |
| mechanism: `x = W(z)/a` ⟹ `a x + ln x = ln z − ln a` | `Hyperops.lambertW_div_inv` | ✅ |
| `Φ_q(W(z)/α) = q(ln z − ln α)`; `z = α u e^{αv}` case | `Hyperops.Φ_lambertW`, `Hyperops.Φ_lambertW_mul` | ✅ |
| **§17** `Φ_q(Φ_q⁻¹ s) = s` with `Φ_q⁻¹ s = W(α e^{s/q})/α`, and `Φ_q⁻¹ s > 0` | `Hyperops.Φ_inv`, `Hyperops.Φ_inv_pos` | ✅ |
| **§18** `A_q(a,b) = W(α ab e^{α(a+b)})/α`; `A_q(a,b) > 0` | `Hyperops.A`, `Hyperops.A_pos` | ✅ |
| **§16/§18** `Φ_q(A_q(a,b)) = Φ_q a + Φ_q b` | `Hyperops.Φ_A` | ✅ |
| `A_q` commutative; associative on `(0,∞)` | `Hyperops.A_comm`, `Hyperops.A_assoc` | ✅ |
| `A_q(2,2) = 4` (operation level, from D3a) | `Hyperops.A_two_two` | ✅ |
| **§29** `e_q = W(α)/α`, `e_q > 0`, `Φ_q(e_q) = 0`, `A_q(a, e_q) = a` | `Hyperops.e`, `e_pos`, `Φ_e`, `A_e` | ✅ |
| **§20** `M_q(a,b) = W(α a^b e^{α ab})/α` (rpow); `M_q(a,b) > 0` | `Hyperops.M`, `Hyperops.M_pos` | ✅ |
| **§19/§20** `Φ_q(M_q(a,b)) = b · Φ_q a` | `Hyperops.Φ_M` | ✅ |
| `M_q(a,1) = a` | `Hyperops.M_one` | ✅ |
| **§21** recurrence `M_q(a,b+1) = A_q(a, M_q(a,b))` | `Hyperops.M_succ` | ✅ |
| `M_q(2,2) = 4` (from D3b) | `Hyperops.M_two_two` | ✅ |
| **§37** `a₊(q) = W(α e^{α+1/e})/α`, positive | `Hyperops.a_plus`, `Hyperops.a_plus_pos` | ✅ |
| **§37** `C_q(a₊) = 1/e`, i.e. `α(a₊−1) + ln a₊ = e^{−1}` | `Hyperops.C_a_plus` | ✅ |

### Hypotheses added for the formalization (scope notes)

* **Branch restriction.** `lambertW` is *only* the principal branch `W₀` restricted to
  `[0,∞)`; it is defined by `Classical.choose` with junk value `0` for `x < 0`, and every
  lemma about it carries `0 ≤ x` or `0 < x`. `W₀` on `[−1/e, 0)` and the branch `W₋₁` are
  **not** constructed. Consequently the negative-argument fixed-point formula of §36
  (`L = e^{−W(−C)}`, which needs `W` on `[−1/e,0)`) is **not formalized** — it requires the
  other branch and is left as future work.
* **`q ∈ (0,1)` open.** Every Construction-A theorem assumes `0 < q` *and* `q < 1`, because
  `α q = (1−q)/q` needs `q ≠ 0` to exist and `q ≠ 1` to be nonzero (the closed forms divide
  by `α`). The endpoints are exactly where the `W`-closed forms degenerate; the endpoint
  operations `A_0 = +`, `A_1 = ×` and the `q → 1` limit `a₊(1) = e^{1/e}` are **not**
  formalized as limits. `Φ_strictMonoOn` / `Φ_injOn` are the only statements proved on the
  closed interval `q ∈ [0,1]`.
* **Positivity of arguments.** `A_q`, `M_q` and their laws are stated for `a, b > 0`
  (`M_q` needs only `a > 0`; `b` is unrestricted, since `a^b` is `Real.rpow`). This matches
  the domain `(0,∞)` on which `Φ_q` is real-valued and injective.
* **Surjectivity of `Φ_q` is not stated abstractly.** Instead of proving `Φ_q : (0,∞) → ℝ`
  onto, the file proves the *explicit* inverse `Φ_inv` (§17), which is strictly stronger for
  the purposes here and is what all the closed forms are derived from.
* **`A_q` associativity/commutativity are proved, not assumed.** `A_comm` is definitional
  (the defining expression is symmetric); `A_assoc`, `A_e`, `A_two_two`, `M_one`, `M_succ`,
  `M_two_two` all go through `Φ_injOn` on `(0,∞)` — i.e. they are genuine operation-level
  statements, not generator-level ones. This closes the gap flagged in the Part B scope note
  above ("`A_q(a,b) = c` … would require the invertibility of `Φ_q` on `(0,∞)`").

### Proof notes

* Everything reduces to one lemma, `lambertW_div_inv`: for `a, z > 0` and `x = W(z)/a`,
  `a x + ln x = ln z − ln a`. Proof: `W(z) e^{W(z)} = z` gives `ln W(z) + W(z) = ln z`, and
  `a·(W(z)/a) = W(z)`, `ln(W(z)/a) = ln W(z) − ln a`. Each closed form (`Φ_inv`, `Φ_A`,
  `Φ_M`, `Φ_e`, `C_a_plus`) is that identity with a specific `z`, plus `Φ_q x = q(αx+ln x)`.
* `Φ_strictMonoOn` avoids derivatives: for `0 < x < y` and `q ∈ [0,1]`, `(1−q)x ≤ (1−q)y`
  and `q ln x < q ln y` when `q > 0`, with the `q = 0` case handled separately — the
  coefficients `(1−q)` and `q` are never both zero.
* `A_two_two` / `M_two_two` are the operation-level `2[r]2 = 4`: they feed
  `Degeneracy.two_two_four_first` / `two_two_four_second` through `Φ_injOn`.
