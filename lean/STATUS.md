# Lean formalization status

Mapping: informal theorem → Lean declaration → status. Package `Hyperops`, Mathlib `v4.34.0-rc2`.

## Summary (generated 2026-08-26)

Counts are `grep`-level over `lean/Hyperops/**/*.lean`: `#thm/lem` = lines matching
`^(theorem|lemma)`, `#def` = lines matching `^(noncomputable )?def`, `sorry` = whole-word
occurrences. The axiom column records what `#print axioms` reports for that file's headline
declarations, as documented in the per-file sections below. **The per-file sections are
authoritative**; this table is a navigation aid only and does not restate any hypothesis.

| File | Informal source | #thm/lem | #def | `sorry` | Axioms |
|---|---|---:|---:|---:|---|
| `Hyperops/Basic.lean` | — (package stub) | 0 | 1 | 0 | — |
| `Hyperops/Char/Interfaces.lean` | `theorems/characterization.md` §5–§6 (shared interfaces) | 10 | 3 | 0 | standard |
| `Hyperops/Char/Main.lean` | `theorems/characterization.md` §6 (Theorem 4) | 1 | 0 | 0 | standard |
| `Hyperops/Char/Residual.lean` | `theorems/characterization.md` §6 (Lemma R) | 10 | 3 | 0 | standard |
| `Hyperops/Char/Strip2.lean` | `theorems/characterization.md` §5 (Thm 3 mechanism) | 5 | 0 | 0 | standard |
| `Hyperops/Char/Transport.lean` | `theorems/characterization.md` §5–§6 (transport step) | 8 | 1 | 0 | standard |
| `Hyperops/ConstructionA.lean` | checkpoint §17–§21, §29, §37 | 25 | 5 | 0 | standard |
| `Hyperops/DeformedFactorial.lean` | `theorems/deformed_factorial.md` §0–§5 | 41 | 11 | 0 | standard |
| `Hyperops/Degeneracy.lean` | checkpoint §22.1 (endpoint degeneracy) | 9 | 1 | 0 | standard |
| `Hyperops/Inverse.lean` | `theorems/inverse_structure.md` | 16 | 3 | 0 | standard |
| `Hyperops/LambertW.lean` | Lambert `W` principal branch on `[0,∞)` | 17 | 2 | 0 | standard |
| `Hyperops/NoGo.lean` | `theorems/no_go.md` §2–§3 | 10 | 2 | 0 | standard |
| `Hyperops/RankFlow.lean` | `theorems/no_go.md` §5 (Theorem 2) | 7 | 1 | 0 | standard |
| `Hyperops/Wobble.lean` | `theorems/wobble_selection.md` §1, §4 | 14 | 1 | 0 | standard |
| `Hyperops/Groups/Transport.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §1 (transport of structure) | 8 | 1 | 0 | standard |
| `Hyperops/Groups/QuandlePath.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §1 (quandle path) | 12 | 8 | 0 | standard |
| `Hyperops/Groups/HomGmGa.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §1 (Hom(G_m, G_a)) | 2 | 0 | 0 | standard |
| `Hyperops/Groups/DeqBoxplus.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §4 (dequantization ⊞) | 13 | 2 | 0 | standard |
| `Hyperops/Groups/BoxplusSpectral.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §4 (⊞ spectral theory) | 15 | 2 | 0 | standard |
| `Hyperops/Groups/EllipticChar.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §2 (elliptic pencil) | 5 | 1 | 0 | standard |
| `Hyperops/Groups/EllipticStrip2.lean` | `GROUPS_ELLIPTIC_FINDINGS.md` §6 (strip-2 rigidity lemmas) | 10 | 0 | 0 | standard |
| `Hyperops.lean` | — (root import module) | 0 | 0 | 0 | — |
| **total** | | **238** | **48** | **0** | no `axiom` declarations anywhere |

"standard" = `#print axioms` returns `[propext, Classical.choice, Quot.sound]`.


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

---

## Deformed factorial

File: `Hyperops/DeformedFactorial.lean` (imports `Hyperops.ConstructionA` and `Mathlib`).
Informal source: `theorems/deformed_factorial.md` §0–§5.
Checked with `lake env lean Hyperops/DeformedFactorial.lean` (clean) and `lake build`
(green). `#print axioms` on every theorem below: `[propext, Classical.choice, Quot.sound]`
only — **no `sorry` anywhere in the file**.

Notation: `T x = x(x+1)/2`; `F q x = W(α·Γ(x+1)·e^{α·T(x)})/α` is `𝔉_q` of Definition 0.2;
`fgen q x = (1-q)x(x-1)/2 + q ln Γ(x)` is the generator coordinate `f_q` of Definition 0.3.

### §0–§1.1 Closed form, recurrence, fold, invariant values

| Informal statement | Lean declaration | Status |
|---|---|---|
| **Def. 0.2** `𝔉_q(x) = W(α Γ(x+1) e^{αT(x)})/α`; `T` | `Hyperops.F`, `Hyperops.T` | ✅ |
| `Γ(x+1) > 0` for `x > −1` | `Hyperops.gamma_succ_pos` | ✅ |
| `𝔉_q(x) > 0` | `Hyperops.F_pos` | ✅ |
| **Def. 0.2** `Φ_q(𝔉_q x) = (1−q)T(x) + q ln Γ(x+1)` | `Hyperops.Φ_F` | ✅ |
| **Prop. 1.2(1)** (R): `𝔉_q(x+1) = A_q(𝔉_q x, x+1)` | `Hyperops.F_succ` | ✅ |
| **Prop. 1.2(1)** (N): `𝔉_q(0) = e_q` | `Hyperops.F_zero` | ✅ |
| **Prop. 1.2(2)** fold `Fold_{A_q}(1,…,n)`; `𝔉_q(n) = Fold(n)` | `Hyperops.fold`, `Hyperops.F_nat` | ✅ |
| **Prop. 1.2(3)** `𝔉_q(1) = 1` | `Hyperops.F_one` | ✅ |
| `Γ(4) = 6` | `Hyperops.Gamma_four` | ✅ |
| **Prop. 1.2(3)** `𝔉_q(3) = 6` for every `q ∈ (0,1)` | `Hyperops.F_three` | ✅ |

### §1.2 Sandwich and the rank-invariant set

| Informal statement | Lean declaration | Status |
|---|---|---|
| **(E)** `(1−q)(y−T) + q(ln y − ln Γ(x+1)) = 0` at `y = 𝔉_q x` | `Hyperops.F_key` | ✅ |
| **Prop. 1.3** `𝔉_q ≤ max(T, Γ(·+1))` | `Hyperops.F_le_max` | ✅ |
| **Prop. 1.3** `min(T, Γ(·+1)) ≤ 𝔉_q` | `Hyperops.min_le_F` | ✅ |
| **Prop. 1.3** both halves | `Hyperops.F_sandwich` | ✅ |
| a strictly convex function attains no value three times | `Hyperops.StrictConvexOn.not_eq_three` | ✅ |
| `φ(x) = ln Γ(x+1) − ln x − ln(x+1)` strictly convex on `(0,∞)` | `Hyperops.φ`, `Hyperops.strictConvexOn_φ` | ✅ |
| `Γ(x+1) = T(x) ⟺ φ(x) = −ln 2`; `φ(1) = φ(3) = −ln 2` | `Hyperops.φ_eq_iff`, `φ_one`, `φ_three` | ✅ |
| **Prop. 1.4** `{x > 0 : Γ(x+1) = x(x+1)/2} = {1,3}` | `Hyperops.invariant_set` | ✅ |

### §4 Proposition G — order 1 does not select

| Informal statement | Lean declaration | Status |
|---|---|---|
| `f_q`, `p_ε(x) = ε(cos 2πx − 1)`, `F_ε = f_q + p_ε` | `Hyperops.fgen`, `wob`, `Fimp` | ✅ |
| the non-`Γ` part `g` and its first two derivatives | `Hyperops.gpart`, `gpart'`, `gpart''`, `hasDerivAt_gpart`, `hasDerivAt_gpart'`, `deriv_gpart` | ✅ |
| `g'' = (1−q) − 4π²ε cos 2πx ≥ 0` ⟹ `g` convex on `ℝ` | `Hyperops.gpart_convexOn` | ✅ |
| **G(3)** `F_ε` convex on `(0,∞)` for `0 ≤ ε ≤ (1−q)/4π²` (axiom C₁) | `Hyperops.Fimp_convexOn` | ✅ |
| **G(1)** Krull's equation `F_ε(x+1) − F_ε(x) = Φ_q(x)`, `x > 0` | `Hyperops.Fimp_succ_sub` | ✅ |
| **G(1)** normalization `F_ε(1) = 0` | `Hyperops.Fimp_one` | ✅ |
| **G(5)** `F_ε ≠ f_q` (they differ at `x = 1/2`) | `Hyperops.Fimp_ne` | ✅ |

### §5 Proposition H.3 — the Krull-uniqueness ARGUMENT, abstract

Section `AbstractKrull`: pure statements about real functions. `U` plays the role of `u''`
(second derivative of the particular solution), `P` of `p'' = (v−u)''`, `U + P` of `v''`.

| Informal statement | Lean declaration | Status |
|---|---|---|
| **H.3(a′)** `U` strictly decreasing across a period + `P` periodic ⟹ `U+P` not nondecreasing there (2-convexity on length 1 impossible) | `Hyperops.not_monotoneOn_of_periodic_add` | ✅ |
| **H.3(b′)** oscillation bound `\|P x − P y\| ≤ U T − U(T+1)` on `[T,T+1]` | `Hyperops.sub_le_of_antitoneOn`, `Hyperops.abs_sub_le_of_antitoneOn` | ✅ |
| every real is congruent mod 1 to a point of `[T,T+1]` | `Hyperops.exists_mem_Icc_periodic` | ✅ |
| **H.3(c′) core** `P` periodic + `U` strictly anti on every period `≥ B` + `U T − U(T+1) → 0` + `U+P` eventually monotone ⟹ `P` constant | `Hyperops.krull_defect_const` | ✅ |
| a 1-periodic function has 1-periodic derivative | `Hyperops.periodic_deriv` | ✅ |
| `p'' ≡ const` + `p` 1-periodic + `p(1) = 0` ⟹ `p ≡ 0` | `Hyperops.eq_zero_of_deriv2_const` | ✅ |
| **H.3(c′)** full statement about `u`, `p`, `v = u + p` | `Hyperops.krull_unique` | ✅ |
| the hypothesis bundle of `krull_unique` is satisfiable (`u = e^{−x}`, `p ≡ 0`) | `Hyperops.krull_unique_hypotheses_satisfiable` (with `uwit`, `deriv_uwit`, `deriv2_uwit`) | ✅ |

### Not formalized, and why

* **Theorem F (§3) — the Marichal–Zenaïdi engine.** Cited, not proved, in the informal file;
  higher-order convexity (`𝒟^p`, `𝒦^p`, divided differences of order `p+1`) has no Mathlib
  counterpart. Out of scope for this card.
* **The instantiation of `krull_unique` at `u = f_q` is BLOCKED on Mathlib.** It needs
  `ψ' > 0` and `ψ'' < 0` (equivalently: `f_q'' = (1−q) + qψ'` strictly decreasing, with
  period decrement `f_q''(T) − f_q''(T+1) = q/T²·(1+o(1)) → 0`). **Mathlib has no real
  digamma, no polygamma, no trigamma.** The only thing present is
  `Complex.digamma := logDeriv Gamma` in
  `Mathlib/Analysis/SpecialFunctions/Gamma/Digamma.lean`, with `digamma_zero`,
  `digamma_one`, `digamma_one_half`, `digamma_apply_add_one`, `meromorphic_digamma` — no
  real restriction, no derivative sign, no series representation. So `krull_unique` is
  certified as the abstract argument only; its instantiation **awaits polygamma facts in
  Mathlib** (or a from-scratch development of `ψ'(x) = Σ_{n≥0}(x+n)^{−2}`, which is a card
  of its own). This is recorded here rather than papered over: the argument is certified,
  the application to `𝔉_q` is not.
* **Prop. 1.4's informal proof route is likewise unavailable** (it differentiates twice and
  uses `ψ'(x+1) > 0`). The Lean proof of `invariant_set` therefore takes a different,
  derivative-free route to the same statement: `φ` is strictly convex because
  `Real.convexOn_log_Gamma` (Mathlib's Bohr–Mollerup file) gives convexity of
  `x ↦ ln Γ(x+1)` and `strictConcaveOn_log_Ioi` gives **strict** convexity of `−ln x`;
  a strictly convex function attains no value three times. Statement identical, proof
  independent of the trigamma function.
* **Prop. G(2), G(4), G(6)** (integer data, monotonicity on `[1,∞)`, third-derivative sign
  change) are not formalized: (2) needs `F_nat` restated for `F_ε` — routine but not asked
  for; (4) and (6) need `ψ(2) > 0` and `ψ'' < 0`, i.e. the same missing polygamma facts.
  G(1), G(3), G(5) — the three that make "order 1 does not select" a theorem — are certified.
* **Prop. H, H.4, §6 (Stirling), §7 (fork lemmas)** are out of this card's scope.

### Hypotheses added for the formalization (scope notes)

* **`x > −1` throughout.** `F_pos`, `Φ_F`, `F_succ`, `F_key`, `F_sandwich` all carry
  `hx : -1 < x`. This is not a weakening: `Γ(x+1) > 0` is needed for the principal branch
  `W` on `[0,∞)` to be applied to a positive argument, and `(-1,∞)` is exactly the domain
  the informal Definition 0.2 states.
* **`q ∈ (0,1)` open**, as everywhere in `ConstructionA.lean` (`α q = (1−q)/q`).
* **`Fimp_convexOn` assumes `0 ≤ q` and `0 ≤ ε ≤ (1−q)/4π²`** — the closed window of Remark
  G.2, which the informal file notes is admissible (`ε = (1−q)/4π²` still gives `F'' > 0`
  because `ψ' > 0`; the Lean proof only needs `F'' ≥ 0`, which holds at the endpoint
  unconditionally). `Fimp_ne` assumes `ε ≠ 0`, weaker than the informal `ε > 0`.
* **`krull_unique` uses twice-differentiability, not `C²`.** The hypotheses are
  `Differentiable ℝ u`, `Differentiable ℝ (deriv u)` (and the same for `p`) — weaker than
  `C²`, so the theorem is stronger. "Eventually 2-convex or 2-concave" is rendered as
  `∃ C, MonotoneOn v'' (Ici C) ∨ AntitoneOn v'' (Ici C)`, the literal `C²` reading of
  Definition 0.4. "`u''` eventually strictly decreasing" is
  `∀ T ≥ B, StrictAntiOn u'' (Icc T (T+1))`, and "`u''(x) − u''(x+1) → 0`" is a `Tendsto …
  atTop (nhds 0)`. The conclusion is `∀ x, p x = 0` on **all** of `ℝ` (the periodic
  extension of Lemma 5.1 is built into the hypothesis that `p` is periodic on `ℝ`).
* **`Function.Periodic p 1` is a hypothesis, not derived.** Lemma 5.1 (the defect of two
  solutions of Krull's equation is 1-periodic and extends to `ℝ`) is trivial in the
  direction needed and is folded into the statement; the extension step is what the
  `ℝ`-valued periodicity hypothesis encodes.

### Proof notes

* `Φ_F` is one application of `ConstructionA.Φ_lambertW_mul` with `u := Γ(x+1)`,
  `v := T x`, plus `q · α q = 1 − q`. Everything in §1 then goes through `Φ_injOn` on
  `(0,∞)`: `F_succ` from `Φ_A` + `Real.Gamma_add_one`, `F_zero` from `Φ_e` +
  `Real.Gamma_one`, `F_one`/`F_three` from `Real.Gamma_two` / `Real.Gamma_nat_eq_factorial`.
* The sandwich is the sign argument on (E) verbatim: if `y > max(T,Γ)` then both summands of
  (E) are `> 0` (using `Real.log_lt_log`), contradicting (E) `= 0`; symmetrically below.
* `gpart_convexOn` uses `convexOn_univ_of_deriv2_nonneg`; the two derivative computations are
  explicit `HasDerivAt` chains (`Real.hasDerivAt_cos`/`_sin` composed with `y ↦ 2πy`), and
  `deriv^[2]` is unfolded by `Function.iterate_succ`. `Fimp_convexOn` then adds
  `q • (log ∘ Γ)` via `ConvexOn.smul` on `Real.convexOn_log_Gamma` and `ConvexOn.add`.
* `krull_defect_const` splits on the two branches of "eventually monotone". The monotone
  branch dies immediately (H.3 a′). In the antitone branch the oscillation bound holds on
  every `[T,T+1]` with `T ≥ max B C`; `exists_mem_Icc_periodic` (built from `Int.ceil` and
  `Function.Periodic.int_mul`) transports arbitrary reals into that window, and
  `ge_of_tendsto` against `hUlim` forces `|P a − P b| ≤ 0`.
* `eq_zero_of_deriv2_const` uses `is_const_of_deriv_eq_zero` twice: once on
  `y ↦ p'(y) − c·y` to get `p'` affine (periodicity of `p'`, via `periodic_deriv` and
  `deriv_comp_add_const`, then forces `c = 0`), once on `y ↦ p(y) − k·y` to get `p` affine
  (periodicity forces `k = 0`); `p(1) = 0` fixes the constant.

---

## Inverse structure (`Hyperops/Inverse.lean`)

Machine-checked core of `theorems/inverse_structure.md` (card `be34ac36`).
File: `Hyperops/Inverse.lean` (imports `Hyperops.ConstructionA` only). Standing
hypotheses `0 < q`, `q < 1` and positivity of the carrier arguments, as everywhere in
`ConstructionA.lean`.

| Informal statement | Lean declaration | Status |
|---|---|---|
| `Φ_q⁻¹` as a function, `Φ_q(Φ_q⁻¹ s) = s`, `Φ_q⁻¹ s > 0` | `Hyperops.Φinv`, `Φ_Φinv`, `Φinv_pos` | ✅ |
| two positive reals with equal `Φ_q` are equal (`Φ_injOn` packaged) | `Hyperops.eq_of_Φ_eq` | ✅ |
| **Thm 1.1** group inverse `ι_q b = Φ_q⁻¹(−Φ_q b)`, positive, `Φ_q(ι_q b) = −Φ_q b` | `Hyperops.ι`, `ι_pos`, `Φ_ι` | ✅ |
| **Thm 1.1** `A_q(a, ι_q a) = e_q` — every element has an inverse | `Hyperops.A_ι` | ✅ |
| **Thm 1.1 in full**: `(X, A_q)` abelian group for `q ∈ (0,1)` — `A_ι` here plus `A_comm`, `A_assoc`, `A_e` in `ConstructionA.lean` | (composite) | ✅ |
| **Thm 1.2** `ι_q b = M_q(b, −1)` | `Hyperops.ι_eq_M_neg_one` | ✅ |
| **Def 1.3** `S_q(a,b) = Φ_q⁻¹(Φ_q a − Φ_q b)`, positive, `Φ_q(S_q(a,b)) = Φ_q a − Φ_q b` | `Hyperops.S`, `S_pos`, `Φ_S` | ✅ |
| **Thm 2.4 (the user's pattern at `n = 1+q`)** `S_q(a,b) = A_q(a, M_q(b,−1))` | `Hyperops.S_eq_A_M_neg_one` | ✅ |
| **Thm 2.1(1)** `S_q(A_q(a,b), b) = a` and `A_q(S_q(a,b), b) = a` | `Hyperops.S_A_cancel`, `A_S_cancel` | ✅ |
| **Thm 3.2(1)** identity profile at rank `1+q`: `S_q(a,a) = e_q` | `Hyperops.S_self_eq_e` | ✅ |
| **Thm 2.1(4)** scalar action `M_q(M_q(a,s),t) = M_q(a, s·t)` | `Hyperops.M_scalar_action` | ✅ |
| **Thm 2.1(2)** first-slot cancellation `M_q(M_q(a,b), b⁻¹) = a` (`b ≠ 0`) | `Hyperops.M_M_inv_cancel` | ✅ |
| **Cor 2.2 / Rem 2.8** `M_q(a,0) = e_q` — `m_0` is the constant map, the non-invertible scalar; classical `a^0 = 1` | `Hyperops.M_zero` | ✅ |

`lake build` green; **no `sorry`**. `#print axioms` on every theorem above returns
`[propext, Classical.choice, Quot.sound]` only.

### Scope notes

* **`M_zero` is Corollary 2.2, not Theorem 2.6(3).** `M q a 0 = e q` says `m_0 ≡ e_q` is the
  constant map (Cor. 2.2 / Rem. 2.8 of the note). Theorem 2.6(3) — `M_q(1,·)` is a bijection
  for `q < 1` and collapses to the constant `1` at `q = 1` — is a different statement and is
  **not** formalized. (Corrected after referee round 1, defect W2.)
* **Second-slot inverse not formalized.** `y ⊘_R a = Φ_q y / Φ_q a` (Prop. 2.3(2) of the
  note) needs the side condition `Φ_q a ≠ 0`, i.e. `a ≠ e_q`, and the non-existence
  results built on it (Thm 2.7) are statements about *all* functions `β`, i.e. second-order
  — deliberately left informal.
* **Nothing from the third strip.** `T_q`, the Koenigs function `ψ_a`, Theorem 2.5
  (`T_q(b,−1) = (1−q)/Φ_q b`), and all of §4 (non-commutation, no exponent law) require the
  Koenigs linearization, which is not part of this development. `M_zero` is the one
  rank-`(2+q)` fact that carries the §2 punchline into Lean.
* **`q ∈ (0,1)` open**, as in `ConstructionA.lean`; the endpoint statements of Thm 1.4
  (`S_q → max(a−b,0)` as `q → 0`, `S_1 = a/b`) are limits and are not formalized.
* `M_M_inv_cancel` is derived from `M_scalar_action` + `M_one`, not proved separately —
  which is the note's point that the "root" at rank `2+q` is a fractional scalar.
