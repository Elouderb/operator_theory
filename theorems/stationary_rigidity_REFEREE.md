# Referee report — `theorems/stationary_rigidity.md`

**Card:** a6e81b6d · **Referee:** opus-referee-rigidity · **Date:** 2026-08-26
· **Target:** `theorems/stationary_rigidity.md` (697 lines), adversarial pass, priority on
**Theorem 3.3** (the headline counterexample).
· **Context read:** `rank_velocity.md` §0 (Rem. 0.1–0.2), §1–§2; `characterization.md` §1–§2, §4, §6.
· **Numerics:** `scratch/ref_rig_common.py`, `scratch/ref_rig_1.py`, `scratch/ref_rig_2b.py`,
`scratch/ref_rig_3.py`, `scratch/ref_rig_4.py` (mpmath, 20–30 dps). *Independent* of
`tests/test_stationary_rigidity.py` — every constant was recomputed from scratch.

## Verdict in one line

**Theorem 3.3 STANDS as a proved counterexample.** I attacked it on every axis named in the brief
and could not break it; two of its three hypotheses ((E∞), (E0)) close *exactly*, in closed form,
with enormous margin, and the third (strict concavity) holds with the stated ε by a bound that is
in fact **more conservative than necessary**. The rigidity conjecture (R) ⟹ pencil is **FALSE**.
Everything found below is cosmetic or a scope/wording fix; nothing invalidates a boxed claim.

---

## 1. Theorem 3.3 — the counterexample (L364–L414)

### (a) Do (F1)/(F2) ever sample the bump support? — **HOLDS**

Observation 3.1 (L358–L362). Re-verified, *including the branch the brief flags*:

* **(F1)**, `characterization.md` L63: arguments are `a>1`, `a/(a-1)>1`, `a²/(a-1)≥4`. All `>1`.
* **(F2) upper branch** (`b>1`, the only branch `characterization.md` L76 states): arguments
  `b^{1/(b-1)}∈(1,e)` and `b^{b/(b-1)}>e`. All `>1`.
* **(F2) lower branch** (`b<1`, `a=b^{1/(b-1)}∈(e,∞)` — `rank_velocity.md` Rem. 0.1): the two
  arguments of Φ are `a` and `ab`. Here
  `ab = b^{1/(b-1)}·b = b^{b/(b-1)} = exp( (b/(b-1))·ln b )`, and for `b∈(0,1)` **both** factors
  `b/(b-1)` and `ln b` are negative, so the exponent is **positive** and `ab>1`. As `b→0⁺`,
  `b ln b/(b-1) → 0`, so `ab→1⁺` — it approaches 1 but never reaches it, and never enters
  `[0.2,0.8]`. As `b→1⁻`, `ab→e`. So the lower branch samples Φ on `(1,e]∪(e,∞)` only.
  **The bump on `[0.2,0.8]` is invisible to every branch of both loci.** ✓

*(Note `b` itself is never an argument of Φ in (F2) — only `a` and `a^b=ab` are — which is why
`b<1` causes no trouble.)*

### (b) Strictly increasing / the ε bound — **HOLDS (bound is conservative)**

Recomputed at 30 dps from scratch (`ref_rig_1.py`, `ref_rig_2b.py`), Θ_B = exp(1−1/(1−((x−.5)/.3)²)):

| quantity | file (L372) | recomputed | verdict |
|---|---|---|---|
| ‖Θ_B‖∞ | 1 | 1.000000000 | ✓ |
| ‖Θ_B′‖∞ | 7.2345 | 7.234523440 (at x=0.72794) | ✓ |
| ‖Θ_B″‖∞ | 234.064 | **234.0653566** (at x=0.231461) | ✓ to 5 s.f.; file's 4th decimal is 1e−3 low |
| ε_max | 6.33·10⁻⁴ | 6.330230913·10⁻⁴ | ✓ |

*Monotonicity (proof step (a), L379–L383).* On `K=[0.2,0.8]`, `(1−q)+q/x ≥ (1−q)+1.25q = 1+0.25q ≥ 1`
✓; so `Φ_t′ ≥ 1 − ε‖Θ′‖/4 > 0` needs only `ε < 4/‖Θ′‖`, while the theorem demands the stronger
`ε < 1/‖Θ′‖`. Numerically at ε = 6.33·10⁻⁴ (i.e. *at* the stated ceiling), `min Φ_t′` over
x∈[0.15,0.9]∪[1,100] is 0.9500 / 0.7502 / 0.5005 / 0.2507 / 0.0509 at t = .05/.25/.5/.75/.95 — i.e.
`min Φ_t′ ≈ 1−t`, the unperturbed value; the bump is nowhere near breaking monotonicity. ✓

*The Wronskian bound (proof step (b), L385–L394).* I re-derived the expansion — the λμ cancellation
is right, and `u′Φ_q″ − u″Φ_q′ = −q/x³ + q/x² + (1−q)/x² + q/x³ = 1/x²` ✓. The four sup bounds on K
(`|u′|≤4, |u″|≤25, Φ_q′≤5, |Φ_q″|≤25`) are each attained-or-exceeded correctly. But the assembled
bound is **loose**: with `|λ|≤ε/4`, `|μ|≤ε`,
```
(ε/4)(4‖Θ″‖+25‖Θ′‖) + ε(25‖Θ′‖+5‖Θ″‖) = ε(6‖Θ″‖ + 31.25‖Θ′‖),
```
not `ε(9‖Θ″‖+50‖Θ′‖)` as printed at L393. The printed constant is *larger*, so the stated ε_max is
**smaller than needed** — the theorem is true as stated, just not sharp. (True ceiling from this
argument: 25/16 / (6·234.065+31.25·7.2345) = 1.0489·10⁻³, 66 % larger.)
**Optional fix, L393:** replace `9‖Θ″‖+50‖Θ′‖` by `6‖Θ″‖+31.25‖Θ′‖` (and ε_max by 1.048·10⁻³),
or leave as a deliberately safe over-estimate — but then say so, because as printed the arithmetic
does not follow from the preceding line.

*Numerical confirmation.* At ε = 6.33·10⁻⁴, `min W_t` over x ∈ [0.15,0.9] ∪ [1,1000] equals
`9.98·10⁻⁷ = 1/1001²` for every t ∈ {.05,.25,.5,.75,.95}: the minimum is the far-field `1/x²`, and
the bump region never dips below it. Strict concavity of w_t is real, not marginal. ✓

### (c) Φ_0 = id, Φ_1 = ln, non-pencil — **HOLDS**, one wording fix

`λ(0)=λ(1)=0` gives `Φ_0=x`, `Φ_1=ln x` ✓. Non-pencil (L383): if `Φ_t = αx+β ln x` then
`λΘ = (α−(1−t))x + (β−t)ln x`; the left side vanishes identically on `(0,0.2)` and `{x,ln x}` is
linearly independent on any interval, so `α=1−t, β=t` and `λΘ≡0`, contradiction. ✓ (The file's
one-liner "Θ vanishes on an interval and no non-zero element of span{x,ln x} does" is the same
argument, correct.)

> **FIX (L369, minor).** "*is, for every t ∈ [0,1], a strictly increasing C^∞ generator
> (0,∞) → ℝ*" is **false at t=0**: `Φ_0 = id` has image `(0,∞)`, not `ℝ` (the file knows this —
> Remark 2.7, L323). At `t=1`, `Φ_1=ln` is onto ✓. Restrict the "onto ℝ" claim to `t ∈ (0,1)`,
> which is all the boxed conclusion needs.

### (d)/(e) The two end conditions — **HOLD, and much more strongly than the file claims**

I re-derived both in closed form and they collapse completely. Writing
`E_±(Φ_t(x)) = G_±(x) = u_t(x) − κ_± Φ_t(x)` with `λ=εt(1−t)`, `μ=ε(1−2t)`:

```
κ₊ = −1/(1−t) :  G₊(x) = ln x /(1−t) + ε(1−t)·Θ(x)          [since μ + λ/(1−t) = ε(1−t)]
κ₋ = +1/t     :  G₋(x) = −x/t        − ε t ·Θ(x)            [since μ − λ/t     = −εt  ]
```
The file's (e) (L404–L410) matches mine exactly (`qμ−λ = −εq²` ✓). Its (d) (L399–L402) is right but
only checks the single point `x=1`; the closed form above is stronger and shows what really happens:

* **(E∞)** `G₊(1)=0` exactly (`Θ(1)=0`), `G₊>0` on `(1,∞)` exactly (`Θ≡0` there), and `G₊<0` on
  `(0,1)` **iff** `ε(1−t)²·Θ(x) < −ln x` on `[0.2,0.8]`. Computed threshold:
  `max Θ_B(x)/(−ln x) = 1.732086` at `x = 0.61125`, so (E∞) needs only
  **`ε(1−t)² < 0.5773`** — a factor **912** of headroom over ε_max = 6.33·10⁻⁴. So `σ* = Φ_t(1)` ✓.
* **(E0)** `G₋(x) = −x/t − εtΘ(x) < 0` for all `x>0` since `Θ≥0`; and even **without** `Θ≥0` it
  needs only `ε t² < min x/|Θ(x)| = 0.4526` — headroom **715**. Limit at `0⁺` is `0⁻` ✓, so
  `σ** = −∞` ✓.

*The brief's worry — "for a or b in the bump support, u_t(a) does see Θ, so why is the zero set
unchanged?" — is answered exactly here:* the bump **does** perturb `F_t` on those slices, but
`F_t(·,σ)` stays strictly monotone (concavity) and `E₊(σ)`/`E₋(σ)` keep their signs by a factor of
~10³, so no slice can be pushed back across zero. Nothing is hidden.

### (f) Independent zero-set scan — **CONFIRMS the boxed claim**

`scratch/ref_rig_3.py`, 25 dps, ε = 6.33·10⁻⁴ (i.e. **at** the stated ceiling), Φ_t⁻¹ by Lambert-W
plus 120-step bisection inside `[0.1,0.9]`. For each `t ∈ {0.25, 0.5, 0.75}` and each of 22 σ-slices
`b ∈ {0.05, 0.15, 0.21, 0.3, 0.4, 0.5, 0.6, 0.7, 0.79, 0.85, 0.95, 0.999, 1.001, 1.05, 1.2, 1.5, 2,
2.5, 3, 4, 6, 9}` — deliberately including **seven b inside the bump support** — I scanned `a` on a
901-point logarithmic grid over `(0.005, 300)` (which also sweeps `a` through the bump) and
bisected every sign change to 90 bits:

| t | zeros found | **off-L₁** |
|---|---|---|
| 0.25 | 9 | **0** |
| 0.50 | 9 | **0** |
| 0.75 | 9 | **0** |

Nine, not ten, because for `b = 1.001` the L₁ partner `a = 1001` lies outside the scan window. So:
**exactly one zero per slice for `b > 1`, at the L₁ point; no zero at all for `b ≤ 1`.** `N_t` on
L₁ vanishes to ≤ 2·10⁻²⁵ at 25 dps. `Z_t = L₁` reproduced independently of the project's test file.

### (g) How sharp is ε? — the theorem is ~20× conservative

`ref_rig_4.py`: `min_x W_t` stays at the far-field value for ε up to 4·10⁻³ at every t; the first
`W_t < 0` I could produce is at **ε ≈ 0.02, t = 0.25** (`min W = −0.5658`), and ε = 8·10⁻³ already
dents it (`min W = 0.788` at t = 0.25). So the true obstruction is concavity, not the end
conditions, and the stated ε_max = 6.33·10⁻⁴ has roughly a factor 20 of numerical slack (and 1.66
of *provable* slack — see (b)). No effect on validity.

### Verdict on Theorem 3.3

**HOLDS — a genuine, proved counterexample.** (a)–(e) all check out; the only defects are the
`t=0` onto-ℝ wording (L369) and the loose-but-valid Wronskian constant (L393).
**The rigidity conjecture (R) ⟹ pencil is FALSE, and Theorem 6.1's "hence FALSE" stands.**

---

## 2. §1–§2: the reduction and the monotone-ratio criterion

| claim | verdict |
|---|---|
| **Thm. 1.1** (L100) general-path velocity, both strips | **HOLDS.** Standard C¹ IFT; `∂_yΨ₁ = Φ_t′(y) > 0`, unique zero, `∂_t y = −∂_tΨ₁/∂_yΨ₁`. Nothing about Construction A used ✓ |
| **Prop. 1.3** (L114) preservation ⟺ Φ_t ∈ S₁ ⟹ u_t ∈ S₁ ⟹ L₁ ⊆ Z_t | **HOLDS.** Differentiating (F1) in t on the t-independent set L₁ is legitimate ✓ |
| **Thm. 1.5** (L149) `N_t(a,b) = F_t(Φ_t(a),Φ_t(b))`, the Cauchy defect | **HOLDS.** One-line substitution; verified against `rank_velocity.md` (V1) via Rem. 1.7 (`w_q(s) = (s−ψ(s))/q`, `F_q = (y−a−b)/q`), which I re-derived and confirmed ✓ |
| **Rem. 1.6** (L172) degenerate cases | **HOLDS WITH FIX.** For `w = κs+β` the defect is `F ≡ +β`, **not** `−β` as printed (L176). Sign typo only — the conclusion (never vanishes) is unaffected. |
| **Lem. 2.0** (L190) three equivalent forms | **HOLDS.** `ω′ = −W/(Φ′)²`, `w″ = −W/(Φ′)³` ✓ |
| **Thm. 2.1** (L203) at most one zero per slice; two graphs | **HOLDS.** (1) `κ₊ < w′ < κ₋` pointwise ✓; (2) `h′(s)=w′(s)−w′(s+σ)` ✓; (3) MVT limits ✓, and `E₋(σ)<E₋(0)=w(0)<0` for σ>0 makes the lower test automatic ✓; (4) monotone `E_±` ⟹ intervals ✓ |
| **Lem. 2.3** (L250) `Φ(1) = lim Φ′` for (F1)-solutions | **HOLDS.** `Φ(a) = Φ(b+a)−Φ(b) = a·Φ′(ξ_a)`, `ξ_a ∈ (b,b+a)`, `a→1⁺ ⟹ b→∞`. **`Φ′→λ` is an explicit hypothesis, not derived** (the brief's question) — correctly so, and Cor. 2.5 carries it forward as hypothesis (c) of Thm. 6.1 ✓ |
| **Thm. 2.4** (L266) `Z_t = L₁ ⟺ (E∞) ∧ (E0)` | **HOLDS.** `Γ_t` is a graph over `σ ∈ (Φ_t(1),∞)` because `b ↦ Φ_t(b)` is an increasing bijection `(1,∞)→(Φ_t(1),∞)` ✓; `Φ_t(1)>0` puts it in the σ>0 half ✓; at-most-one-per-slice identifies it ✓; the leftover slices are `σ ∈ (σ*,Φ_t(1)] ∪ (−∞,σ**)` ✓ |
| **Cor. 2.5** (L292) (E∞) automatic | **HOLDS.** Lemma 2.3 applied to **both** `Φ_t` and `u_t` (legal: `u_t ∈ S₁` by Prop. 1.3) ✓ |
| **Cor. 2.6** (L302) Construction A | **HOLDS.** Recomputed: `ω_q = (1−x)/((1−q)x+q)`, `ω_q′ = −1/((1−q)x+q)²`, `W_q = 1/x²`, `E₊ = ln x/(1−q)`, `E₋ = −x/q`. All match. *(L307 writes "vanishes iff q ln x = 0"; the expression is `ln x/(1−q)`, so read "iff ln x = 0" — cosmetic.)* |

**No hole found in the criterion.** The chain Thm. 1.5 → Lem. 2.0 → Thm. 2.1 → Thm. 2.4 is tight, and
the Wronskian condition is exactly the right hypothesis (Lem. 2.0(iii) ⟺ (i) ⟺ (ii)).

---

## 3. §3.3 Family I — reproduced independently

Two things had to be checked: that the extra zeros are *real* and that they are *off* L₁.
Rebuilding Θ_A from scratch (`scratch/ref_rig_5.py`: seed `φ(x)=e·exp(−1/(1−4(x−3)²))`,
`α(x)=(x+√(x²−4x))/2`, `Θ_A = φ∘α^{∘k}` on generation k), at 30 dps:

* (F1) for Θ_A at a = 2.7, 3.2, 5, 11: residual ≤ **1.3·10⁻³⁰** ✓
* velocity vanishes at the L₁ point (a,b) = (11, 1.1): `|N_t| ≤ 1.6·10⁻³⁰` for t = .35/.45/.55 ✓
* **the file's first extra zero, t = 0.35, b = 1.1, a = 4.78632048243** (L470): I get
  `N = 5.08·10⁻¹²` there (consistent with an 11-digit quotation) and a **genuine sign change**:

  | a | 4.76632 | 4.78132 | **4.78632048243** | 4.79132 | 4.80632 |
  |---|---|---|---|---|---|
  | N_t | −0.02489 | −0.00630 | ≈0 | +0.00632 | +0.02516 |

  `(a−1)(b−1) = 0.37863`, so `|(a−1)(b−1)−1| = 0.6214` — matches the file's table exactly. **Off L₁.** ✓

The amplitude formula is right too: `A(t) = 2πε_A(1−t)²cos 2πt` gives −0.1404 / −0.1627 / −0.1089 at
t = .35/.45/.55, **all three table entries reproduced by hand** (L468–L471). Rem. 3.6's
`A = ε(1−t)²(1−2t)` for the default weight, vanishing at t=½, also checks out.
Admissibility: `ε_A = 0.09 < 1/(M‖φ′‖) = 1/10.845 = 0.09221` and `|λ_A(t)| ≤ ε_A(1−t)` ✓
(`characterization.md` Cor. 1.2's sharp condition), and `‖φ′‖ = 4.34071` is consistent with my
`‖Θ_B′‖`: both bumps are `f((x−c)/hw)` with `‖f′‖ = 2.170357`, so `2.170357/0.5 = 4.34071` ✓.

> **Note on the counts (L468–L471).** "98 / 102 / 76 zeros" is *grid-resolution dependent* — Θ_A′
> oscillates over infinitely many generations, so a finer scan finds more. That is harmless: every
> detected sign change is a genuine zero by IVT, so the summary-table phrasing "**≥ 75** extra
> stationary points per slice" is a valid lower bound, and the **[NUMERICAL]** tag is correct.
> Prop. 3.7 is the right proved statement; **Prop. 3.5 HOLDS** (I re-derived the sensitivity
> `∂_θ[(−1+μθ)/((1−q)+λθ)]|₀ = ((1−q)μ+λ)/(1−q)² = A(t)/(1−t)²` ✓).

---

## 4. §4 Strip 2

### Lemma 4.2 (L488) — **HOLDS**, and it really does defuse `rank_velocity.md` Rem. 0.2

Re-derived. Take `b>1`, `a=b^{1/(b−1)}`, `c=ab=b^{b/(b−1)}`. Then `b′:=1/b ∈ (0,1)` and
`b′^{1/(b′−1)} = (1/b)^{b/(1−b)} = b^{b/(b−1)} = c`, so `(c,1/b)` is on the **lower** half ✓, and its
own product is `c·(1/b) = ab/b = a` ✓ (equivalently `c^{1/b} = a`, the form printed). Its
locus-preservation condition `(1/b)Φ(c) = Φ(a)` is (F2) at `b` ✓. Since `b ↦ 1/b` is a bijection
`(1,∞)→(0,1)`, the two halves carry **identical** information; `{b=1}` is vacuous. ✓
**So the wide `L₂^full` is not a stronger hypothesis on Φ — only a wider conclusion set.** The
parenthetical at L495 is accurate, and it is the right resolution of Rem. 0.2 (which was about the
*conclusion* of `rank_velocity.md` Thm. 2.1, a set equality, and remains as stated there).
*(Note `b` itself is never an argument of Φ, which is why `b<1` is harmless.)*

### Lemma 4.3 (L500) — **HOLDS**. `Φ′→λ ⟹ Φ(x)=λx+o(x)`, then `Φ(a)=Φ(c)/b = λ(c/b)+o(c)/b → λ` ✓.

### Theorem 4.4 (L505) — **HOLDS WITH FIX** (an off-by-one at the cusp)

The mechanism is right and I re-derived all of it: `g(b)=w(bs)/b`, `Λ = b[w(s)−g(b)]`,
`g′(b)=T(bs)/b²`, `T′=r w″`, `T(0⁺)=−w(0)>0`, `g(0⁺)=−∞`, `g(∞)=κ_± s`; unimodality; two roots iff
`E_±(s)>0` ✓. The three cases s>0 / s<0 / s=0 are each correct.

> **FIX (L507–L510).** "*for every `s≠0` the slice contains `b=1` and **at most one** other point, and
> it contains exactly one other point iff `E₊(s)>0`*" is **false at the single value `s=r*`**
> (`a=e`): there `b*=r*/s=1`, so `g` peaks *at* `b=1` and the "other" root **coincides** with it —
> the slice is `{1}` even though `E₊(r*)>0`. Say "at most one other point, counted with
> multiplicity" or add "and `s ≠ r*`". The **Exactness** conclusion is unaffected, because
> `L₂^full ∩ {a=e} = {b=1}` too (`e^{b−1}=b` has `b=1` as its unique, double root), and the file
> already flags the cusp two lines later (L529).

### Corollary 4.5 (L533) — **HOLDS** as a statement about the two *exactness* hypotheses.

### Corollary 4.6 (L541) — **HOLDS, and should be upgraded from [NUMERICAL] to [PROVED]**

The file marks "`T>0` on `(−∞,0)`" as *numerical to 30 dps*. It is a two-line identity. With
`ψ=Φ_q⁻¹`, `w_q=(s−ψ)/q`, `ψ′=ψ/((1−q)ψ+q)`:
```
T(r) = (ψ − rψ′)/q = ψ·[(1−q)ψ + q − r] / (q·[(1−q)ψ+q]) = ψ·(1 − ln ψ) / ((1−q)ψ + q),
```
using `r = (1−q)ψ + q ln ψ`. Hence **`T(r) > 0 ⟺ ψ < e ⟺ r < Φ_q(e)`, exactly** — which
simultaneously proves `T>0` on `(−∞,0)`, `T>0` on `(0,Φ_q(e))`, the sign change, and `r* = Φ_q(e)`.
Verified to 30 dps against the direct evaluation at q = .25/.5/.75 (`ref_rig_6.py`).
*This also removes a real numerical fragility:* at `q=0.25, r=−30` the direct 30-dps evaluation of
`r w′−w` returns **exactly 0.0** (catastrophic cancellation) while the true value is `3.71·10⁻⁵⁰`.
The project test's "`min T on [−30,0) = 1.0e-49`" is therefore at the edge of its own precision;
the closed form makes the check exact. **Recommend replacing group 7's `T>0` check with the
closed form, and relabelling Cor. 4.6 [PROVED].**

---

## 5. §5 Readings A/B/C — **HOLDS EXCEPT one self-contradictory sentence**

I read `characterization.md` Thm. 4 (L350) and its proof. Where analyticity is consumed:
Step 1 needs analyticity **on (1,∞)** (to get `h` analytic via Thm. 3); Step 2 needs analyticity
**at `x=1`** in the *complex* sense (`F(t)=Φ(e^t)` holomorphic on `|t|<τ`) to produce the Laurent
expansion, which is then transported to `x→∞` through the level sets of `x/ln x`; Step 5 needs
analyticity on `(0,∞)` only for the final extension below 1. The file's parenthetical description of
Theorem 4's hypotheses (L578, L595) is **accurate**.

Consistency check I ran: Family II's `Φ_t` **is** real-analytic on a neighbourhood of `[1,∞)` (it
equals `Φ_q` on `(0.8,∞)`) and satisfies (F1)+(F2) — so Theorem 4 applies and concludes
`Φ_t = Ax+B ln x` on `[1,∞)`, which is **true** (`A=1−t`, `B=t`). **No contradiction**: Theorem 3.3
lives entirely in the region Theorem 4's second clause needs analyticity to reach. ✓

> **FIX (L593–L599).** The paragraph headed "**What (R) *does* replace, cleanly, is the second
> strip**" asserts the opposite of its own third sentence ("*upgrading … does **not** buy the second
> strip*"). Both cannot stand. What Cor. 4.5 proves is only: *given that both loci are preserved and
> `w_t` is concave, the strip-2 **exactness** hypothesis is redundant once the strip-1 one is
> imposed.* It does **not** show that (R) on strip 1 implies (F2) — and it cannot, because Theorem 4
> consumes (F2) through Theorem 3's structure `Φ = ln x·h(x/ln x)`, which no zero-set hypothesis
> supplies. Retitle to "**(R) makes the second-strip exactness hypothesis redundant**" and the rest
> of the paragraph is correct as written.

The remainder of §5 — "(R) is strictly weaker than analyticity", the (i)/(ii)/(iii) split, and
"under (R) alone Reading A remains false, for the same reason" — is **honest and correct**.

---

## 6. §6 — Theorems 6.1 and 6.2

### Theorem 6.1 (L604) — **HOLDS WITH FIX**

The equivalence is exactly Thm. 2.4 + Cor. 2.5 (hypothesis (c) supplies `Φ_t(1)=λ_Φ>0` and
(E∞)) ✓. Two gaps:

> **FIX 1 (L611).** The right-hand side needs "`κ₋(t) < ∞` **and** `lim ≤ 0`". Hypothesis (a)
> (`W_t>0`) makes `ω_t` strictly decreasing, so `κ₋ = lim_{x→0⁺}ω_t ∈ (−∞,+∞]` exists — but it may
> be `+∞`, in which case `E₋ ≡ +∞` on `σ<0` and `Z_t ⊋ L₁`. Thm. 2.4 states the finiteness
> requirement (L272); Thm. 6.1 drops it.
> **FIX 2 (L604).** Same `Φ_0 = id` / "generators `X → ℝ`" wording issue as Thm. 3.3 (Rem. 2.7).

### Theorem 6.2 (L617) — **HOLDS**; the decay rates *are* proved upstream

* **Decay claims check out.** `z = 1−2/x`, `dz/dx = 2/x²`; `Θ′ = D′(z)·2/x²`,
  `Θ″ = D″(z)·4/x⁴ − D′(z)·4/x³` ✓ (chain rule re-derived). `characterization.md` **Cor. 2.2**
  (finite odd data ⟹ `Σ|c_n|n^p < ∞` for every p ⟹ `D ∈ C^∞(D̄)`) gives `D′, D″` **bounded on the
  closed disc**, so `|Θ′| ≤ C₁x⁻²`, `|Θ″| ≤ C₂x⁻³` on `[1,∞)` ✓. **The rates are proved there, not
  assumed here.**
* **Wronskian bound.** Correct as an inequality, but L626 writes "`|u′|,|u″|,Φ_t′,|Φ_t″| ≤ 1`".
  It must be **`Φ_q′, |Φ_q″|`** — the cross terms in the expansion of `W_t` involve the *unperturbed*
  `Φ_q` (the λμ terms cancel), and `Φ_t′ = Φ_q′ + λΘ′` can exceed 1. With `Φ_q′=(1−t)+t/x ≤ 1` and
  `|Φ_q″| = t/x² ≤ 1` on `[1,∞)`, the printed `W_t ≥ 1/x² − 2ε(|Θ′|+|Θ″|)` is right. **Typo only.**
* **Two silent steps** worth a line each: (i) `Φ_t′ > 0` on `[1,∞)` — true, since
  `Φ_t′ ≥ ((1−t)x²+tx−εC₁)/x² ≥ (1−εC₁)/x² > 0` given `εC₁ < ½`; (ii) `Θ ∉ span{x,ln x}` — true,
  because in disc coordinates `x = 2/(1−z)` has odd data `(2,2,2,…)` and `ln x` has `(1,⅓,⅕,…)`, so
  `Ax+B ln x` has odd data `(2A+B, 2A+B/3, …)`, which is finitely supported only if `A=B=0`.
* **Scope.** As written the family has no `λ(0)=λ(1)=0`, so it is *not* a path from `id` to `ln`, and
  at `t=1` it degenerates (`Φ_t(1)=0`, `κ₊=−∞`). **Add `λ(0)=λ(1)=0` and restrict to `t∈(0,1)`.**

### **(O1) is not really open — I believe it closes immediately** ⟵ *the one substantive addition*

L666–L670 calls the extension of Θ to `(0,1]` **[OPEN]**, saying "the obstacle is only that the
extension must match Θ to infinite order at `x=1`". But **`characterization.md` Cor. 2.3 already
performs exactly that extension** (Whitney–Seeley on `Φ_⋆`, then a cutoff `χ ≡ 0` on `(0,½]`,
`χ ≡ 1` on `[¾,∞)`), and this file's own header cites Cor. 2.3. Take that construction with the
constant normalised to **zero** (`Θ_⋆ := χ·Ψ`, so `Θ_⋆ ≡ 0` on `(0,½]`, `Θ_⋆|_{[1,∞)} = Φ_⋆`,
`‖Θ_⋆‖_∞, ‖Θ_⋆′‖_∞, ‖Θ_⋆″‖_∞ < ∞`), and keep Thm. 3.3's weight `λ(t)=εt(1−t)`. Then for ε small:

1. **`W_t > 0` on `(0,½]`**: `Θ_⋆′=Θ_⋆″=0` there, so `W_t = 1/x² > 0` ✓.
2. **`W_t > 0` on `[½,1]`**: `1/x² ≥ 1`, `|u′| ≤ 1`, `|u″| ≤ 4`, `Φ_q′ ≤ 2`, `|Φ_q″| ≤ 4`, so the
   perturbation is `≤ ε(2.15‖Θ_⋆″‖ + 4.6‖Θ_⋆′‖)`, `< 1` for ε small ✓.
3. **`W_t > 0` on `[1,∞)`**: Thm. 6.2's own bound ✓.
4. **`w_t(0)<0`**: `u_t = ln x − x + μΘ_⋆ ≤ −1 + ε‖Θ_⋆‖_∞ < 0` ✓.
5. **(E∞)**: `Θ_⋆(1) = Φ_⋆(1) = lim Φ_⋆′ = 0` by Lemma 2.3 (`Θ′ = O(x⁻²) → 0`), so
   `Φ_t(1)=1−t>0`, `u_t(1)=−1`, `κ₊=−1/(1−t)` ✓.
6. **(E0)**: `Θ_⋆ ≡ 0` near 0 ⟹ `κ₋ = 1/t` and
   `G₋(x) = −x/t + (μ−λ/t)Θ_⋆(x) = −x/t − εtΘ_⋆(x)`, whose limit at `0⁺` is **exactly 0** ✓
   (this is where normalising the constant to zero is used; with `Θ_⋆ ≡ c₀ > 0` on `(0,½]` the limit
   is `−2εt(1−t)c₀ < 0`, also fine — only `c₀ < 0` would need care).

Theorem 2.4 then gives `Z_t = L₁` on **all** of `X²` for a family that is real-analytic on `(1,∞)`.
**That would upgrade Thm. 6.2 from `[1,∞)²` to the full plane and close (O1)** — i.e. the
counterexample to (R) need not be a compactly-supported bump at all; it can be a Reading-B
counterexample. The only non-explicit ingredient is `‖Θ_⋆′‖, ‖Θ_⋆″‖` on `[½,1]`, which
Whitney–Seeley supplies as *some* finite constants — enough for "ε small", which is all that is
claimed. **I recommend the author check this and, if it survives, promote (O1) to a theorem.**

---

## 7. Labels, provenance, and the test file

* **57/57 checks pass** (`.venv/bin/python tests/test_stationary_rigidity.py`), groups 1–7 exactly as
  described in §6.4 ✓. Family I's `137/400`, `98/97`, `102/101`, `76/75` all reproduce, and my
  from-scratch rebuild of Θ_A independently confirms the flagship zero (§3 above).
* **One test to harden:** group 7's "`T > 0` on `r<0`" reports `min T = 1.0·10⁻⁴⁹` at `t=0.25`; at
  `r=−30` a direct 30-dps evaluation of `r w′ − w` returns **exactly 0.0** by cancellation. Use the
  closed form `T = ψ(1−ln ψ)/((1−q)ψ+q)` (§4 above) — it is exact and turns the check into a proof.
* Provenance line (L4–L8) checks out: Readings A/B/C are `characterization.md` §0 L29–L33 ✓;
  Prop. 2.5 L277 ✓; Cor. 1.2 L144 ✓; Cor. 2.2 L236 ✓; Cor. 2.3 L262 ✓; Thm. 4 L350 ✓.
* Summary-table labels (L644–L663) are consistent with the body, **except** Cor. 4.6, whose body
  carries "(numerically to 30 dps)" while the table says **[PROVED]** — resolved by §4 above
  (it *is* provable; make the body match).
* `rank_velocity.md` Rem. 0.2's `L₂` widening is handled correctly throughout (Lemma 4.2), and the
  §0 definition of `L₂^full` (L60) matches `rank_velocity.md` L80 ✓.

---

## 8. Must-fix list

| # | Where | Severity | Fix |
|---|---|---|---|
| 1 | L593 §5 heading | **must fix — logical contradiction** | "What (R) *does* replace … is the second strip" contradicts "does **not** buy the second strip" three lines below. Retitle: "**(R) makes the second-strip *exactness* hypothesis redundant**". |
| 2 | L507–L510 Thm. 4.4 | **must fix — false as stated at one point** | "exactly one other point iff `E₊(s)>0`" fails at `s=r*` (`a=e`), where the other root *is* `b=1`. Add "counted with multiplicity" or "and `s≠r*`". |
| 3 | L611 Thm. 6.1 | must fix | RHS must include `κ₋(t) < ∞`. |
| 4 | L626 Thm. 6.2 | must fix (typo) | `Φ_t′, |Φ_t″|` → `Φ_q′, |Φ_q″|`. |
| 5 | L393 Thm. 3.3(b) | should fix | The assembled constant is `6‖Θ″‖+31.25‖Θ′‖`, not `9‖Θ″‖+50‖Θ′‖`; as printed the arithmetic does not follow from the line above (though the resulting ε_max is *safe*). |
| 6 | L369, L604 | should fix | "generator `(0,∞)→ℝ` for every `t∈[0,1]`" is false at `t=0`; restrict to `t∈(0,1)` (cf. Rem. 2.7). |
| 7 | L176 Rem. 1.6 | cosmetic | `F_t ≡ −β` → `F_t ≡ +β`. |
| 8 | L307 Cor. 2.6 | cosmetic | "vanishes iff `q ln x = 0`" — the expression is `ln x/(1−q)`; write "iff `ln x = 0`". |
| 9 | L372 | cosmetic | `‖Θ_B″‖_∞ = 234.064` → `234.0654` (30-dps max at `x = 0.231461`). |
| 10 | L541 Cor. 4.6 | improvement | Replace the numerical `T>0` claim by the exact `T = ψ(1−ln ψ)/((1−q)ψ+q)`; relabel fully **[PROVED]**. |
| 11 | L617–L634 Thm. 6.2 | improvement | Add `λ(0)=λ(1)=0`, restrict to `t∈(0,1)`, and add the two one-line justifications (`Φ_t′>0`; `Θ ∉ span`). |
| 12 | L666 (O1) | improvement | Very likely **not open** — see §6 above. Check and promote. |

None of 1–12 touches a boxed conclusion.

---

## 9. Verdict

**Theorem 3.3 stands as a PROVED counterexample.** Its five components were attacked separately and
all survive: the loci never sample `(0,1]` (including the `b<1` branch the brief singled out); the
`ε`-bound is valid and conservative; strict concavity holds with ~20× numerical slack; and the two
end conditions close *in closed form* with ~10³× slack — `(E∞): G₊(x)=ln x/(1−t)+ε(1−t)Θ(x)` and
`(E0): G₋(x)=−x/t−εtΘ(x)`. An independent 22-slice × 901-point × 3-value-of-t scan at 25 dps found
**exactly one zero per slice for `b>1` (the `L₁` point) and none for `b≤1`** — zero off-`L₁` zeros.
Family I independently reproduces its off-`L₁` zero at 30 dps with a genuine sign change.

**The rigidity conjecture is FALSE**, and the file's headline verdict, Theorem 6.1, and the
§5 analysis of Readings A/B/C are sound. The document is in good shape; the twelve items above are
corrections and improvements, and item 12 is a strengthening the author should chase.
