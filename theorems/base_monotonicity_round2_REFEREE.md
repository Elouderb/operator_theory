# Referee report — `theorems/base_monotonicity_round2.md`

**Card** b30a65cb. **Referee** opus-referee-basemono2, 2026-08-26. Adversarial pass, targeting the
computer-assisted claims. Reviewed: the round-2 file (499 lines), `tests/certify_base_monotonicity.py`,
`tests/test_base_monotonicity_round2.py`, against `theorems/base_monotonicity.md` §2–§4,
`theorems/super_root_path.md` §2, `theorems/DEFINITIONS.md` §7.4. The theorem file was **not** edited.

**Headline.** The mathematics of §1–§2 survives: Prop. 1.1, Cor. 1.2, Lemma 1.3(1)(2), Thm. 1.4, Cor. 1.5,
Lemma 1.6, Prop. 1.8 and Thm. 2.1 are all correct, and I re-derived and independently re-verified the five
that carry weight. The certificate is real: every number in the §3.2/§3.3/§3.4 tables reproduced **exactly**,
the arb enclosures contain an independently computed `D`, and the rigorous tail bound of Prop. 3.1 survives a
stress test at truncation index `n = 2`. Thm. 3.2 is a genuine *region* certificate, not point checks.

**One headline is broken.** **Thm. 3.4 (the classical case, `q = 1`) does not follow from its certificate.**
Prop. 2.6 of `super_root_path.md` gives `R(h) = ∫₀ʰ D·E dτ` — the integral starts at `τ = 0`, i.e. at `y = 1`.
The `q = 1` certificate only covers `y ∈ [1.05, L)`, so it controls `∫_{h♭}^h` and says nothing about
`∫_0^{h♭}`. The correct consequence is `R(h) > R(h♭)·E(h♭,h)`, which is vacuous without a sign for `R(h♭)`.
The boxed conclusion "`∂_a T_1(a,h) > 0` for every `h ≥ h♭`" is therefore **not proved**. Thm. 3.3 (`q < 1`)
is unaffected — there the fundamental domain starts at `y = 1 = T_q(a,0)` exactly, so the whole forward orbit
is covered.

Six further fixes, none fatal, are listed in §4.

---

## 1. What I ran

All at `ctx.prec = 400` with `.venv/bin/python` (python-flint 0.9.0, mpmath).

| run | result |
|---|---|
| `certify_orbit` at `(q,L) = (0.9,1.2), (0.7,1.3), (0.5,1.2), (0.9,1.6)` | **exact** reproduction of `a`, `λ`, boxes, depth and certified `min D` in the §3.3 table (31/31, 31/31, 15/15, 91/91 boxes; depths 4,4,3,6; `min D` 0.91796, 0.75486, 0.70274, 0.70959) |
| `certify_orbit` at `q=1`, `L = 2.0` (`a=√2`) and `L = 1.5`, `y_start = 1.05` | **exact**: 211/211 and 75/75 boxes, depth 8/8 and 6/6, `min D` 0.70945 and 0.80148 |
| `certify_Qbracket(0.05,1,1.05,2.71)` | **exact**: 38 677 boxes, depth 23, min box bound `1.045e-7`, 0.9 s |
| `certify_Qbracket(0.005,1,1.002,2.7182, max_depth=41, budget=5e6)` | **exact**: **2 320 067 boxes, depth 41, min box bound 6.0486e-12**, 57.5 s (doc says 66 s) |
| independent mpmath re-derivations (`scratch/ref_bm2_num.py`) | Lemma 1.6, Prop. 1.1, Thm. 1.4, Thm. 2.1 all confirmed — see §2 |
| independent cross-check of the arb enclosures (`scratch/ref_bm2_cross.py`) | at 7 points `(q,L,y₀)` incl. `q=1`, the arb ball contains a `D` computed by a *completely separate* route (mpmath central difference of `v_τ` in `τ`, own `Φ_q⁻¹` via `mpmath.lambertw`, own Koenigs limit) |
| tail-bound stress at `n = 2,3,5,8,12,20` | enclosures are nested and **always** contain the true `D`; radius degrades gracefully (`inf`, 1e2, 14, 4.3, 1.6, 0.33 at `q=0.5,L=1.6`) — the Prop. 3.1(4) tail is a real bound, not a fudge |
| early-loop-break probe at `ctx.prec = 53` | the `for k in range(n)` loop **does** exit early (`used = 158 < n = 200`); see finding F2 |

Scripts: `scratch/ref_bm2_run1.py`, `ref_bm2_run2.py`, `ref_bm2_run3.py`, `ref_bm2_num.py`,
`ref_bm2_cross.py`, `ref_bm2_break.py`.

---

## 2. Per-claim verdicts

### Prop. 1.1 (Koenigs-free `v`, `v'`) — line 34 — **HOLDS**
Re-derived. `v = lnλ·lim uₙ/Πₙ` follows from `ψ = lim λ⁻ⁿuₙ`, `ψ' = lim λ⁻ⁿΠₙ`, `v = lnλ·ψ/ψ'` with the
`λ⁻ⁿ` cancelling; the telescoping `rₙ = uₙ/Πₙ`, `r₀ = s−s*` is correct, and `1+θₙ = Q'(ξₙ)/Q'(sₙ) ∈ (1, λ/Q'(sₙ)]`
is exactly the MVT `u_{n+1} = Q(sₙ)−Q(s*) = Q'(ξₙ)uₙ` plus `Q'` increasing with `Q'(s*) = λ`. For `v'`:
`δ = Σ_j (Q''/Q')(s_j)·v(s_j)` (Def. 3.2 of the parent) and Julia `v(s_j) = v(s)Π_j` factor `v(s)` out, giving
`δ = vρ` and `v' = lnλ − vρ`. The `ε` identity reconciles with Def. 3.2 exactly:
`−v'(H) = ℓ + Q'vρ(H)` and `D*(Q'−1)+ℓ = D*(Q'−λ)` since `−D*+ℓ = −λD*`. ✓

*Numerically (independent implementation, mp.dps = 90, `n` adapted to `λ`):* at `(q,L) = (0.5,1.6), (0.9,1.2),
(0.3,2.4), (1,2.0)` the `v` from the product limit satisfies Julia's equation `v(H(s)) = Q'(s)v(s)` to
rel. `1.8e-45 … 1.1e-42`, and `lnλ − vρ` matches `d/ds` of `v` to rel. `1.8e-50 … 4.6e-49`.
**Caveat on convergence:** the file says the `ρ`-series converges "geometrically with ratio → λ" — true, but the
*computation* of `v` from `uₙ/Πₙ` is catastrophically cancelling at fixed precision; my first run at dps = 60
with a fixed `n = 200` produced `v = −2.4e50` at `(0.9,1.2)`. This is a numerics warning only, and §3.1's
"Implementation note" is exactly about it.

### Cor. 1.2 (two-sided bounds on `v`) — line 62 — **HOLDS**
`∏(1+θₙ) ∈ [1, ∏λ/Q'(sₙ)]` is immediate from Prop. 1.1; `lnλ·(s−s*) = ℓ(s*−s)`. The remark that the lower
bound also follows from Thm. 2.6 checks out (`∫_s^{s*} v' < lnλ(s*−s)` and `v(s*) = 0`). ✓

### Lemma 1.3 (`ε ≥ 0` exactly critical) — line 74 — **HOLDS (1)(2); (3) HOLDS WITH FIX**
(1)(2) re-derived and correct. The equivalence is Def. 3.2 rewritten (`ε ≥ 0 ⟺ −v'(H(s)) ≥ D*(1−Q'(s))`) plus
`Q'(Θ(x)) = e^{−∫_x^{x+1}φ}`, which follows from `Θ' = v∘Θ` so that `ν' = (ln v∘Θ)' = v'∘Θ = −φ`. `Ψ(ℓ) = ℓ`,
`Ψ'(ℓ) = λD* = κ = ℓ/(e^ℓ−1)`, and `κ > λ ⟺ ℓ > 1−e^{−ℓ}` (true for all `ℓ > 0`) are all correct. The concavity
step is used in the right direction: `Ψ(φ(x)) ≤ ℓ + κθ(x)`, so `θ(x+1) ≥ κθ(x)` is genuinely sufficient.

**(3) is over-claimed as written.** "No bound on `ε` can be obtained from the *first-order* data alone" is
asserted on the strength of the *failure of one sufficient condition*, which proves nothing about all possible
first-order arguments; and the witness offered (`φ ≡ ℓ`) does not satisfy the stated data `φ > ℓ`. It is,
however, **rescuable and in fact sharper**: take `θ(x) = Ce^{−μx}` (so `φ = ℓ+θ > ℓ`, decreasing, `→ ℓ`).
To first order in `C`, `ε ≥ 0 ⟺ θ(x+1) ≥ κ∫_x^{x+1}θ ⟺ μ/(e^μ−1) ≥ ℓ/(e^ℓ−1) ⟺ μ ≤ ℓ`
(since `t ↦ t/(e^t−1)` is strictly decreasing). Any `μ > ℓ` therefore gives a first-order-admissible profile with
`ε < 0`, and the true profile has `μ = ℓ` **exactly** — the boundary. *Fix:* replace the current part (3) with
this one-parameter counter-profile; it upgrades the claim from rhetoric to a proof and states the criticality
in its sharpest form (`ε`'s sign is decided at the second order in the decay rate, not the first).

### Thm. 1.4 (`ε''(s*)`) — line 108 — **HOLDS**
Re-derived: `c₂ = a₂c₁/(λ(λ−1)) = a₂D*/λ` and `c₃ = 2ℓ(a₃ − a₂²/λ)/(λ(1−λ)(1+λ))` from matching
`v(H) = H'v` at orders `z²,z³`; then `ε'' (s*) = D*Q''' − λ²v''' − Q''v''` collapses to
`D*/(1+λ)·[Q'''(1−λ) + Q''²(2λ−1)/λ]`. ✓

*Numerically (independent):* the closed form matches a second numerical derivative of
`ε(s) = D*(Q'(s)−1) − v'(H(s))` at `s*` to **rel. `1.0e-24 … 1.4e-24`** at
`(q,L) = (0.5,1.6), (0.9,1.2), (0.3,2.4), (1,2.0), (0.7,1.9)` — `λ` from 0.279 to 0.981, both including `q = 1`.

### Cor. 1.5 (`q = 1`: `𝒬 = λ²`) — line 121 — **HOLDS**, but its parenthetical is wrong
`Q'' = Q''' = ln y` at `q = 1` (verified from Lemma 1.6's own formulas: `g = 1`, `N = 1/y`, `m = y ln y`,
`m' = 1+ln y`), so `𝒬 = λ(1−λ) + λ(2λ−1) = λ²`. Numerically `ε''(s*) = 0.338934190845` at `L = 2`, matching
`λ²D*/(1+λ)` to 12 digits. ✓
**BROKEN parenthetical (line 126):** "*(The neighbourhood is non-effective as stated; §3 makes it effective on
the certified window.)*" — §3 does **not**. §3.2 certifies only the *sign* of `𝒬`, which still yields a
non-effective punctured neighbourhood; §3.3/§3.4 certify `D ≥ 0.7`, never `ε` and never a radius. Nothing in the
file produces an effective neighbourhood for `ε > 0`. Delete the second clause.

### Lemma 1.6 (closed form for `Q'''`) — line 137 — **HOLDS**
Re-derived (`m = Φ/Φ'`, `m' = 1 − ΦΦ''/Φ'² = 1 + qΦ/g²`, `Φ'g − (1−q)Φ = qN`, `N' = −g/y²`).
*Numerically (independent — `mpmath.diff` of `Q(s) = ln Φ_q⁻¹(e^s)`, not of the file's own `Q''`):* `Q'`, `Q''`,
`Q'''` agree to rel. `≤ 3.0e-60` at `(q,y) = (0.5,1.3), (0.9,1.7), (0.3,2.2), (1,1.9)`. This is a *stronger*
check than group R1a of the test file, which differentiates the file's own `Q''`. ✓

### Rem. 1.7 — line 154 — **HOLDS** (conditional, and stated as such)

### Prop. 1.8 (the bridge) — line 163 — **HOLDS**
This is the load-bearing step and it is correct. In the invariant `D/v` the one-term transport
`D(H(s)) = Q'(s)D(s) − v'(H(s))` together with Julia `v(s_{k+1}) = Q'(s_k)v(s_k)` gives the *exact* telescoping
`D(s_n)/v(s_n) = D(s)/v(s) + Σ_{k=1}^n (−v'(s_k))/v(s_k)`, i.e. the file's displayed formula. Every summand is
positive (`−v' > ℓ > 0` by Thm. 2.6, `v > 0` on the upper half), so `D(s) ≥ 0` gives
`D(s_n) ≥ v(s_n)·(−v'(s_n))/v(s_n) = −v'(s_n) > ℓ` for `n ≥ 1`, keeping only the last term.

**The referee's two specific worries are both answered:**
* *Does the sign propagate through `Q' < 1`?* Yes — because the transport is run in `D/v`, where `Q'` cancels
  identically. No hypothesis on the size of `Q'` is used anywhere, only `Q' > 0` and `v > 0`.
* *Is `y ∈ [1,a]` the right fundamental domain?* Yes. `s₀ = ln Φ_q(1) = ln(1−q)` and
  `H(s₀) = ln 1 + τ = ln Φ_q(a)`, i.e. `[s₀,H(s₀)] ↔ y ∈ [1,a]`; `H` is continuous and strictly increasing with
  `H(s) > s` on `[s₀,s*)`, so `⋃_{k≥0} H^k([s₀,H(s₀)]) = [s₀,s*)`, and at `s*` itself `D(s*) = D* = ℓ/(1−λ) > ℓ`
  (Lemma 3.1). So `D ≥ min(c,ℓ)` on **all** of `𝒪₊ = [s₀,s*]`, endpoints included. ✓
* The remark that the sum `→ D*` is right: `v(s_n)Σ_{k≤n} ℓ/v(s_k) → ℓ/(1−λ) = D*`.

`certify_orbit` implements exactly this domain: `lo0 = arb(1)`, `a_hi = Φ_q⁻¹(1·Φ_q(a))` rounded **up**, so
`[1,a]` is covered with both endpoints inside the first box.

### Thm. 2.1 (`D = −v·ℬ_∞`) — line 233 — **HOLDS**
*Numerically (independent):* against a central difference `∂_τ v_τ(s)` computed with my own `v_τ`,
`L(τ)` inversion and `Φ_q⁻¹`, the formula agrees to rel. `1.3e-33 … 3.5e-12` at five `(q,L,s−s*)` including
`q = 1` and a point far down the orbit (`s−s* = −1.6`). The residual is the truncation of the limit in *both*
sides, as the file says. ✓

**"The same gap" claim (line 224–232) — fair.** `A' = −D/v²` (Prop. 2.8) makes Lemma R2 literally
`∂_s∂_τα < 0 ⟺ D > 0` on `𝒪₊`; calling it "the same gap in the Abel chart" is accurate, not a hedge. The
literature paragraph is appropriately negative and claims no citation. The arXiv:2503.13378 evidence that
monotone parameter dependence *fails* for `f_a(x) = x(1−ax+x²)` is used correctly (as a reason the lemma cannot
be soft), and is flagged as not verified at source — honest.

---

## 3. The certificate (`tests/certify_base_monotonicity.py`) — rigour audit

### 3.1 What is rigorous, and I confirmed it

* **Arb-only value path.** `PHI`, `dPHI`, `Qderivs`, `Cert.__init__`, `Qbracket`, `u_of`, `step`, `enclose` use
  `arb` throughout; every constant enters as `arb(0)`, `arb(1)` or an exact integer coerced against an `arb`.
  Python `float` appears **only** in control flow — the loop-break test, the `γ_n > 0 / p_n > 0` guard, the
  choice of `n` in `n_for`, the accept test `float(lb) >= c`, and the split-direction choice in
  `certify_Qbracket`. None of these can widen a ball or turn a false enclosure into a true one, and each errs
  conservatively (a tiny positive lower bound rounding to `0.0` causes *more* bisection, never acceptance; a
  negative arf never rounds to a positive double).
* **`Φ_q⁻¹` is rigorously enclosed, on the right branch.** `y = W(c·e^{u/q})/c`, `c = (1−q)/q`, verified
  algebraically (`q ln y + (1−q)y = u`). The argument `c·e^{u/q}` is **positive** on the whole domain
  (`Φ_q(y) ≥ Φ_q(1) = 1−q > 0` for `y ≥ 1`), so the principal branch is the unique real one; `arb.lambertw`
  defaults to `branch = 0` (confirmed from its signature) and is Arb's certified ball implementation — not a
  bare Newton step and not an uncertified float root-find. Round-trip `Φ_q(Φ_q⁻¹(u)) = u` holds to the ball
  radius (`≤ 8e-120` at 400 bits) at 12 `(q,y)` pairs.
* **The `PHIinv` monotone-hull trick is sound.** `Φ_q⁻¹` is strictly increasing in `u`, so the hull of the two
  endpoint enclosures contains the image of the whole `u`-interval — and this remains true when `q` is itself a
  ball, since each endpoint evaluation already encloses over all `q` in the ball. The docstring's claim that
  arb's ball `lambertw` inflates the radius ~50% per call is a real effect and the fix is legitimate.
* **The regularised recursions are algebraically correct.** I re-derived both. With `Ê_k = E_k − kσ_∞`,
  `Ŝ_k = S_k − kσ_∞`, `E_{k+1} = (p_k/w_k)E_k + ṡ*Q''(ζ_k)/w_k` and `S_{k+1}−S_k = Q''(s_k)d_k/p_k` give
  **exactly** the two displayed recursions of §3.1, including `Ŝ` numerator
  `= λd_k(Q''(s_k)−Q''(s*)) + Q''(s*)(λd_k − ṡ*p_k)` `= λd_k·dQ2 + Q''(s*)(λe_k − ṡ*(p_k−λ))`. The code matches
  line for line, with `hS` updated *before* `e,d` advance — correct ordering. `ℬ_n = Ŝ_n − Ê_n − C` with
  `C = Q''(s*)ṡ*/(λ lnλ) = λ̇/(λ lnλ)` is the right cancellation, and `Ê₀ = −ṡ*/u₀` is right.
* **The mean-value enclosures are all valid and intersected in the safe order.** `w_k = p_k − Q''(ξ)u_k/2`
  (Taylor of `u_{k+1} = Q(s_k)−Q(s*)` about `s_k`, `u_k < 0` so `w > p`), `p_k − λ = Q''(ζ_k)u_k`,
  `Q'''` over the hull for `Q''(s_k) − Q''(s*)`, `θ_k = (w_k−p_k)/p_k ∈ (0, λ/p_k − 1]`. In **every** call of
  `isect(a,b)` the first argument is already a valid enclosure, so the `except: return a` fallback cannot make
  the result unsound (see F3 for why it should still be removed).
* **The tail is Prop. 3.1(4) verbatim**, with `1/(1−λ)` replaced by `1/lower(1−λ)`, `M₂ = sup|Q''|` and
  `M₃ = sup|Q'''|` over `hull(y_used, L)` (which *is* `[s_used, s*]`), `p_n = lower(Q'(y_used))`, and
  `γ_n` computed with `lam_lo` — all in the conservative direction. It is added as
  `arb(0, |tail|_upper)`, i.e. as a symmetric ball, which is correct. The `prodv`/`tv` split
  (`∏_{k<used}` explicit, `∏_{k≥used} ∈ [1, exp(M₂|u|/(p_n(1−λ)))]`) is Prop. 3.1(5) verbatim.
* **The bisection is sound and cannot silently accept.** A box is retired only when its ball's lower bound
  clears the threshold; otherwise it is split; on `max_depth`/`budget` exhaustion the driver returns
  `False`, and the test file's `ok(good, ...)` raises. `if lb == lb` guards NaN. `γ_n ≤ 0` or `p_n ≤ 0` returns
  `arb(0, inf)`, which forces further bisection rather than acceptance.
* **`D ≥ 0.7` really is established on the closed interval including both endpoints.** The initial box is
  `hull(arb(1), a_hi)` with `a_hi` the rounded-**up** upper bound of `Φ_q⁻¹(Φ_q(a))`, and every split keeps the
  union of the closed sub-boxes equal to the parent. Nothing is left out at `y = 1` or `y = a`.

### 3.2 Independent validation (the real test of the certificate)

Reproducing the script against itself proves only determinism. I therefore recomputed `D` by a **disjoint
route** — mpmath at dps = 80, my own `Φ_q⁻¹` (`mpmath.lambertw`), my own `L(τ)` inversion, my own Koenigs
limit `v_τ = lnλ·(s_n − s*)/Π_n`, and a central difference in `τ` at step `1e-30` — and asked whether the
script's ball contains it:

| `(q,L,y₀)` | independent `D` | arb enclosure | contains |
|---|---|---|---|
| (0.5, 1.6, 1.05) | 1.391147343600918484676 | `[1.391147343601 ± 3.5e-13]` | ✔ |
| (0.9, 1.2, 1.00) | 3.613659236319216428319 | `[3.61365923631921643 ± 7.9e-18]` | ✔ |
| (0.7, 1.3, 1.10) | 1.623943729194347788510 | `[1.62394372919435 ± 3.0e-15]` | ✔ |
| (0.5, 1.2, 1.00) | 1.420576859692319906308 | `[1.42057685969232 ± 3.8e-15]` | ✔ |
| (1.0, 2.0, 1.05) | 8.249332547449346531603 | `[8.24933254745 ± 5.1e-12]` | ✔ |
| (1.0, 2.0, 1.30) | 2.135753343641536950621 | `[2.135753343641 ± 7.6e-13]` | ✔ |
| (0.3, 1.2, 1.02) | 1.187381407910620689586 | `[1.1873814079106 ± 3.0e-14]` | ✔ |

And the tail bound survives being pushed to `n = 2`: the enclosures are nested and every one of them contains
the true `D` (`q=0.5,L=1.6,y₀=1.05`: radii `inf, 1e2, 14, 4.3, 1.6, 0.33` at `n = 2,3,5,8,12,20`). A bogus tail
would show up here first. **I could not break it.**

### Thm. 3.2 (`𝒬 > 0` on `[0.005,1]×[1.002,2.7182]`) — line 331 — **HOLDS. This is a genuine region result.**
`certify_Qbracket` bisects *parameter* boxes and evaluates `𝒬` on the ball `(hull(q₀,q₁), hull(L₀,L₁))`; since
every arb operation encloses, the resulting ball contains `{𝒬(q,L) : (q,L) ∈ box}`. This is **not** a grid of
point checks. Reproduced exactly: **2 320 067 boxes, max depth 41, min box-level lower bound
`6.0486492e-12`**, 57.5 s. The honest framing of the excluded corner `(q,L) → (1,1)` (a genuine zero of `𝒬`,
`𝒬 = (ln L)²` at `q = 1`) and of the open end `L ↑ e` is correct and well stated.
*Reproducibility gap:* the shipped defaults are `max_depth=24, budget=200000`; the quoted run needs
`max_depth=41, budget≥2.4e6`. State the call.

### Thm. 3.3 (15 deformed bases) — line 353 — **HOLDS**
The chain is: certificate `D ≥ 0.7` on `y ∈ [1,a]` ⟶ Prop. 1.8 ⟶ `D ≥ min(0.7, ℓ) > 0` on all of
`𝒪₊ = [s₀,s*]` ⟶ `super_root_path.md` Prop. 2.6 ⟶ `R(h) = ∫₀ʰ D·E dτ > 0` for every `h > 0`. Each link checks
out, and crucially the fundamental domain **starts at `y = 1 = T_q(a,0)`**, which is exactly where Prop. 2.6's
integral starts. Four rows re-run byte-identically. The `λ` range 0.28–0.98 is as claimed.

### Thm. 3.4 (`q = 1`, four classical bases) — line 393 — **BROKEN as stated**
The certificate itself is fine and reproduces exactly (`a = √2`: 211 boxes, depth 8, `min D ≥ 0.70945`). What
fails is the **inference to `∂_a T_1`**. Prop. 2.6 of `super_root_path.md` is
`R(h) = ∫₀ʰ D(T(τ))E(τ,h) dτ`, with the integral anchored at `τ = 0` (`R(0) = 0`, `T(0) = 1`). The `q = 1`
certificate covers only `y ∈ [1.05, L)`, i.e. `τ ≥ h♭`. Splitting,
`R(h) = R(h♭)·E(h♭,h) + ∫_{h♭}^h D·E dτ`, the certificate bounds only the second term. Hence what is proved is
`R(h) > R(h♭)·E(h♭,h)` for `h > h♭` — **vacuous without a sign for `R(h♭)`**, and `R(h♭)` depends precisely on
`D` over `y ∈ (1,1.05)`, the piece §3.4(iv) itself says is uncertified.
`super_root_path.md` Prop. 2.4(2) does not rescue it either: it gives `R(h)≥0 ⇒ R(h+1)>0`, i.e. integer steps
from a *known* non-negative value, which is what is missing.

**Fix (choose one, both honest):**
1. Restate Thm. 3.4 with its true content: *"`D ≥ min(0.7, −lnλ) > 0` on the sub-orbit `y ∈ [1.05, L)` at these
   four classical bases"* — a statement about `D` only, with the `∂_a T_1` conclusion moved to a corollary
   **conditional** on `D ≥ 0` (equivalently `R(h♭) ≥ 0`) on the initial segment `y ∈ (1,1.05]`; or
2. keep the `∂_a T_1` conclusion but tag it **[PROVED (computer-assisted), modulo `D ≥ 0` on `y ∈ (1,1.05]`]`**
   and say so in the boxed line, not only three pages later in §3.4(iv).

Either way the §4 summary bullet ("*and at the 4 classical bases … for all `h ≥ h♭`*") must be corrected, and
the test-file line `R3d` ("*so `d_a T_1(a,h) > 0` for every `h ≥ h_flat`*") must be corrected with it.

---

## 4. Code findings (`tests/certify_base_monotonicity.py`)

**F1 — the Thm. 3.4 inference gap.** See §3 above. It is a *theorem-file* fix, not a code fix; the code is
right, the sentence it licenses is not. Also correct the `R3d` line of `test_base_monotonicity_round2.py:163`.

**F2 — latent unsoundness: the tail uses `n`, but the state is at `used`** (`certify_base_monotonicity.py:110`
and `:143`). The truncation loop `for k in range(n)` can exit early via
`if not float(u.abs_lower()) > 0: break`, leaving `self.n_used = used < n`. Every other tail input (`u`, `e`,
`p_n`, `M₂`, `M₃`, `γ_n`) is then correctly taken at index `used` — but
`aE = arb((hE + n * self.sinf).abs_upper())` still uses `n`, so it is not `|E_used|`. **I confirmed the early
exit is reachable**: at `ctx.prec = 53`, `(q,L,y₀) = (0.5,1.6,1.05)`, `n = 200` gives `used = 158`. It happens
to stay *conservative* on the upper half only by accident — `σ_∞ = Q''(s*)ṡ*/λ > 0` and `E_k > 0` there, so
overshooting the index inflates `aE` and widens the tail. That accident does not survive a sign change in
`Q''` or `σ_∞` (e.g. the lower half of §3.4(iii), which the file says the formulas hold on).
*Fix:* `aE = arb((hE + used * self.sinf).abs_upper())`, or better, raise instead of breaking — an early exit
means the working precision is too low for the requested `n`, and silently accepting a shorter recursion is
exactly the kind of thing a certificate must not do.

**F3 — `isect` swallows `arb.intersection`'s "empty intersection"** (`:66`). Two enclosures of the *same*
quantity being disjoint is proof of a bug (or of an invalid mean-value form), and the code responds by
returning the first argument and continuing. I checked all eight call sites: the first argument is always an
independently valid enclosure, so **no unsoundness follows today** — but the guard destroys the only signal
that would reveal a future error in one of the mean-value identities. *Fix:* `raise` (or count and report),
never silently continue.

**F4 — the module never sets its own precision** (`certify_base_monotonicity.py` has no `ctx.prec`). §3 of the
theorem file says "working precision 400 bits unless stated", but that comes only from
`test_base_monotonicity_round2.py:24`. Anyone running `certify_base_monotonicity` standalone gets python-flint's
default 53 bits, where (F2) the recursion truncates early and the enclosures are `~1e-4` wide instead of
`~1e-19`. Results stay *rigorous*, but the published table is not reproducible from the module alone.
*Fix:* set `ctx.prec = 400` at import, or take `prec` as an argument and record it in the returned tuple.

**F5 — real (currently latent) soundness bug in `certify_orbit`'s domain construction** (`:177`):
```python
a_hi = arb(PHIinv(arb(q.lower()), arb((lo0 * ce.Pha).upper()), one).upper())
```
`Φ_q(y) = y + q(ln y − y)` is **decreasing** in `q` for `y > 1`, so `Φ_q⁻¹(u)` is **increasing** in `q`, and
taking `q.lower()` returns the *smallest* base in the box, not the largest. For an exact `q` — every shipped
row — this is harmless. For a `q`-box it silently under-covers the fundamental domain: at
`q ∈ [0.4,0.6]`, `L = 1.6` the coded `a_hi = 1.18217924` against a true supremum of `1.41739616`, i.e.
**0.235 of the domain is never examined** and `certify_orbit` would still return `True`. Since §3.4(i) names a
`(q,L)`-region certificate as the concrete next step, this must be fixed *before* that work, not after.
*Fix:* `arb(q.upper())`.

**F6 — reproducibility of the published tables.**
* The `n` column of §3.3/§3.4 corresponds to `digits=10` (`λⁿ ≈ 1e-10`, as the caption says), but `n_for`'s
  shipped default is `digits=14`. Re-running the shipped default gives `n = 35, 60, 79, 63` where the table says
  `28, 45, 59, 48` — with **identical** boxes, depth and `min D`, so nothing is wrong, but the table is not
  reproducible from the defaults. State `digits=10` (or change the default).
* Thm. 3.2's quoted run needs `max_depth=41, budget≥2.4e6`; the shipped defaults are `24` and `200000`. State
  the call.
* State `ctx.prec = 400` in the theorem file's §3 *and* in the module (F4).

**F7 — cosmetic:** the accept test is `float(lb) >= c` (`:191`). `float()` of an `arf` rounds to nearest, so a
true lower bound up to half an ulp below the double `0.7` is accepted as `≥ 0.7`. Irrelevant at the `1e-17`
scale against a claim that only needs `D > 0`, but a certificate should compare exactly (`lb >= arf(c)`).

**F8 — §3.4(i)'s measured radii do not reproduce, and "linear in `r`" is slightly overstated.** At
`q = 0.5, L = 1.8, y₀ = 1.05` I get radii `0.71, 0.40, 0.23, 0.13` at `r = 1.3e-3, 6.6e-4, 3.3e-4, 1.7e-4`
against the file's `0.54, 0.31, 0.17, 0.099`; the ratio `rad/r` drifts `543 → 779` rather than staying
constant, so the growth is *sub*-linear in `r`, not linear. The parameter-direction figures **do** reproduce
(`rad/η = 4.1e4` at `η = 1e-4`, `2.9e4` at `η = 1e-3`, against the file's `3.3e4`/`2.9e4`), and the `η = 0`
entry differs only because of the `digits` default (F6). *Fix:* re-measure and quote the run parameters, and
say "roughly proportional to `r`".

### The §3.4 failure analysis itself — **HOLDS**
The diagnosis is correct and honestly stated. `s* = ln Φ_q(L)` acquires an irreducible absolute uncertainty
`O(η)` from a parameter box, while `|u_k| ≍ λᵏ → 0`, so the *relative* width of `u_k` grows like `ηλ^{-k}` —
and `Ê` divides by `u`, which is where the blow-up enters. The `≳10¹²` box estimate is the right order
(`area ≈ 1.7`, `η ≲ 1e-6` ⟹ `≈2.5e11`). The proposed remedy (a centred form / Taylor model carrying
`∂_{(q,L)}` so the `s*` uncertainty cancels to first order) is the right one. **"No region certified" is stated
plainly and repeatedly** — §3.4(i), §4 open point 5. No complaint.

### Label audit
* Only three claims carry **[PROVED (computer-assisted)]** — Thms. 3.2, 3.3, 3.4 — and each has a re-runnable
  driver. Precision is stated in the file but not enforced in the module (F4); the driver arguments are not
  stated (F6).
* **Nothing region-wide is claimed from point certificates.** Thm. 3.2 is the only region claim and is a real
  region certificate. Thms. 3.3/3.4 are explicitly per-base tables, and §3.4(i)/§4(5) say so twice.
* The **[NUMERICAL]** tags at lines 185, 429, 494 are correctly placed. *Minor:* §1.4 quotes
  `min 𝒬 = 2.0e-5` on a `20×99` grid while the test output `R1c` quotes `min 5.058e-04` on 190 points — two
  different runs; say which is which.
* **Phrasing that will be misread.** The title *"closing (M)"* — (M↑) is not closed and §4 says so. §3.3's
  "**closed at each of these bases**" and §4's bold "**(O1) closed** — … at the 15 deformed bases" put the word
  *closed* in bold and the restriction outside it. Any downstream quotation will drop the qualifier.
  *Fix:* title → "*progress on (M)*"; and always write the qualifier inside the emphasis, e.g.
  "**(O1) closed at 15 explicit bases — not as a region**".

---

## 5. Verdict table

| Claim | line | Verdict |
|---|---|---|
| Prop. 1.1 Koenigs-free `v`, `v'` | 34 | **HOLDS** (re-derived + independent numerics to 1e-42/1e-49) |
| Cor. 1.2 two-sided bounds on `v` | 62 | **HOLDS** |
| Lemma 1.3(1)(2) criticality, `κ > λ` | 74 | **HOLDS** (re-derived) |
| Lemma 1.3(3) "no first-order argument can work" | 92 | **HOLDS WITH FIX** — replace the rhetoric with the counter-profile `θ = Ce^{−μx}`, `μ > ℓ` |
| Thm. 1.4 `ε''(s*) = D*/(1+λ)·𝒬` | 108 | **HOLDS** (re-derived + independent numerics, rel. 1e-24 at 5 `(q,L)`) |
| Cor. 1.5 `𝒬 = λ²` at `q = 1` | 121 | **HOLDS**; its parenthetical "§3 makes it effective" is **BROKEN** — delete |
| Lemma 1.6 closed form for `Q'''` | 137 | **HOLDS** (independent numerics, rel. ≤ 3e-60) |
| Rem. 1.7 minimum of `Ξ` at the orbit start | 154 | **HOLDS** (conditional, stated as such) |
| **Prop. 1.8 the bridge to `min(c, −lnλ)`** | 163 | **HOLDS** — the `D/v` telescoping is exact, `Q'` cancels, `[1,a]` is the right fundamental domain, endpoints covered |
| Thm. 2.1 `D = −v·ℬ_∞` | 233 | **HOLDS** (independent numerics, rel. 1e-33…1e-12 at 5 points) |
| "R2 is the same gap" + literature | 224, 245 | **HOLDS** — fair, and appropriately claims no citation |
| Prop. 3.1 explicit tails | 285 | **HOLDS** — code matches the statement term-for-term; survives stress at `n = 2` |
| **Thm. 3.2 `𝒬 > 0` on `[0.005,1]×[1.002,2.7182]`** | 320 | **HOLDS** — genuine region certificate, reproduced exactly (2 320 067 boxes, depth 41, min 6.05e-12) |
| **Thm. 3.3 (O1) at 15 deformed bases** | 339 | **HOLDS** — 4 rows reproduced byte-identically; the domain starts at `y = 1 = T_q(a,0)`, so Prop. 2.6 applies |
| **Thm. 3.4 (O1) at 4 classical bases for `h ≥ h♭`** | 371 | **BROKEN** — the certificate is fine, the inference is not: `R(h) = ∫₀ʰ D·E` starts at `τ = 0`, uncovered on `y ∈ (1,1.05)` |
| §3.4(i) parameter-box failure analysis | 384 | **HOLDS** (diagnosis correct, "no region certified" stated plainly); numbers need re-measuring (F8) |
| §3.4(ii)–(iv) window ends, `q = 1` | 405 | **HOLDS** — correctly identifies `s₀ = ln(1−q) → −∞` as *the* reason `q = 1` needs a threshold |
| Label discipline | passim | **HOLDS WITH FIX** — see F4/F6 and the phrasing fixes |

## 6. Must-fix list, in priority order

1. **Thm. 3.4 and its §4 summary bullet and the `R3d` test line** — remove or condition the `∂_a T_1(a,h) > 0`
   conclusion. The certificate proves a statement about `D` on `[1.05, L)`, nothing about `R`. (§3, F1)
2. **`aE` must use `used`, not `n`** — and the early `break` should raise. (F2)
3. **`a_hi` must use `q.upper()`** — a silent under-covering of the fundamental domain for any `q`-box, i.e. a
   trap sitting directly on the file's own stated next step. (F5)
4. **Set/assert `ctx.prec` inside `certify_base_monotonicity.py`**, and state the driver arguments
   (`digits=10`, `max_depth=41`, `budget`) next to the tables. (F4, F6)
5. **Delete Cor. 1.5's "§3 makes it effective on the certified window"** — nothing in the file makes the
   `ε > 0` neighbourhood effective. (§2)
6. **Replace Lemma 1.3(3)** with the `θ = Ce^{−μx}`, `μ > ℓ` counter-profile — it is a genuine proof and a
   sharper statement than what is there. (§2)
7. **`isect` must not swallow "empty intersection"**. (F3)
8. **Phrasing**: retitle away from "closing (M)"; keep the per-base restriction inside the bold. (§4)
9. Minor: re-measure §3.4(i); reconcile the two `min 𝒬` numerics; exact `arf` comparison in the accept test.

## 7. What is citable, and how to phrase it in `RESULTS.md`

**Citable as [PROVED] (analytic, referee-verified here):**
> Koenigs-free orbit representations for the Julia field and its derivative on the forward orbit
> (`v = lnλ·(s−s*)∏(1+θₙ)`, `v' = lnλ − vρ`), the exact criticality of the defect inequality `ε ≥ 0` on the
> geometric profile, the closed form `ε''(s*) = D*/(1+λ)·[Q'''(s*)(1−λ) + Q''(s*)²(2λ−1)/λ]` with
> `𝒬 = λ² > 0` for every classical base, a closed form for `Q'''`, and the fundamental-domain reduction
> `D ≥ c` on `[1,a]` ⟹ `D ≥ min(c, −lnλ) > 0` on the whole forward orbit.

**Citable as [PROVED (computer-assisted)] — with the scope inside the sentence:**
> *(i)* `ε''(s*) > 0` — hence `ε > 0` on a punctured neighbourhood of the fixed point — **on the parameter
> region** `(q,L) ∈ [0.005,1] × [1.002, 2.7182]`, by interval bisection in `(q,L)` (python-flint `arb`,
> 400 bits, 2 320 067 boxes, depth 41). This is the file's only region-wide certificate and it is genuine.
>
> *(ii)* `∂_a T_q(a,h) > 0` for **every real `h > 0`** at **15 explicit deformed bases**
> (`q ∈ {0.1,0.3,0.5,0.7,0.9}`, `λ` from 0.28 to 0.98) — obtained from a certified `D ≥ 0.7` on the full
> fundamental domain `y ∈ [1,a]` plus the Prop. 1.8 propagation. **Fifteen points, not a region**: the
> parameter direction is not certified anywhere.

**Citable at `q = 1` only in this reduced form (until must-fix 1 is done):**
> At the four classical bases `a ∈ {1.1641, 1.3104, √2, 1.4402}`, `D ≥ min(0.7, −lnλ) > 0` on the sub-orbit
> `y ∈ [1.05, L)`. Base-monotonicity at those bases follows **conditionally on** `D ≥ 0` over the remaining
> initial segment `y ∈ (1, 1.05]`, which is not certified.

**Must NOT be written:** "(M) closed", "(O1) closed" without "at 15 explicit bases", "base-monotonicity proved
for the classical bases", or any region-wide reading of Thms. 3.3/3.4. `RESULTS.md` should also keep
(M↑) in general, (R1a), (R1b)/(B3), Lemma R2 and the lower half (M↓) listed as **open** — the round-2 file
does this correctly in its own §4 and that framing should be carried over verbatim.
