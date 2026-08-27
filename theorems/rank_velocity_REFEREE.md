# Adversarial referee report — `theorems/rank_velocity.md`

**Referee:** opus-referee-velocity · **Card:** c749c6f2 · **Date:** 2026-08-26
**Mandate:** try to break the results. Independent re-derivation + high-precision numerics.
**Scratch:** `scratch/ref_vel_1.py`, `ref_vel_2.py`, `ref_vel_3.py`, `ref_vel_4.py` (mpmath, 30–40 dps).
**Nothing in `theorems/rank_velocity.md` was edited.**

---

## Verdict up front

| Claim | Status |
|---|---|
| (V1), (V2) closed forms (Thms 1.2, 1.3) | **HOLDS** — re-derived; matches `mp.diff` to `1.8e-38` over 115 samples |
| Prop. 1.6 endpoint reductions to `L_u`, `R_v` | **HOLDS** — factor conventions match `no_go.md` L171/L174/L973 exactly |
| Rem. 1.7 removable singularities | **HOLDS** |
| **Theorem 2.1** (zero set = `L_i`, q-independent) | **HOLDS** — proof is correct and complete; **citable as PROVED** |
| Theorem 4.1 (sign q-independent) | **HOLDS** — 57 600-sample scan, 0 mismatches |
| Cor. 4.2 / 4.3 (monotone, strict sandwich) | **HOLDS** |
| Cor. 4.4 (four shapes) | **HOLDS** — all 11 table rows recomputed, all correct |
| **Lemma 2.5** (`L1 ∩ L2 = {(2,2)}`) | **HOLDS** — every step of the `g`/`φ` calculus re-derived; **citable as PROVED** |
| Cor. 2.3 (`2[r]2 = 4`, C¹ at the corner) | **HOLDS** |
| §0 branch decomposition of `L_2` | **BROKEN** — a whole branch missing, **and** the cited `characterization.md` `L₂` is strictly smaller (Thm 2.1 false under *that* reading) |
| Obs. 5.0 (`a₊(q) < e^{1/e} < 2`) | **HOLDS** |
| Thm. 5.2 (V3) + Rem. 5.3 cohomological eqn | **HOLDS** |
| Prop. 5.4 (V3′) and Rem. 5.5 (`∂_qL`) | **HOLDS** — recursion re-derived and matched against Koenigs `T` |
| §6 Thms 6.2, 6.3 | **HOLDS** |
| Thm. 6.4 rational inverse, `PQ<0`, `0/0` | **HOLDS** — citation to `inverse_structure.md` §5.6 is verbatim-accurate |
| §5.5 sign structure of `∂_qT` | **HOLDS WITH FIX** — case list not exhaustive over the domain (`h<0` missing) |
| §5.5 enumeration of integer-`h` branches of `L_3` | **BROKEN** — infinitely many branches omitted (conclusion survives) |
| Label honesty `[PROVED]/[NUMERICAL]/[OPEN]` | **HOLDS WITH FIX** (three items, §8 below) |

**Theorem 2.1 and Lemma 2.5 can both be cited as PROVED.** I could not break either; every
step was re-derived independently and every numerical probe agreed.

The two genuine errors found are both in **restated/enumerated side material**, not in any
theorem's proof: §0's branch decomposition of `L_2`, and §5.5's list of integer-`h` members of
`L_3`. Neither propagates into Thm 2.1, Lemma 2.5, or any [PROVED] item — but both are
false as written and must be corrected.

---

## 1. The closed forms (V1), (V2) — **HOLDS**

### 1.1 Independent re-derivation

I did not read the file's proof before deriving. From `Φ_q(y) = Φ_q(a) + Φ_q(b)` with
`Φ_q = (1-q)·id + q·ln` (affine in `q`), split the identity into its `id`-part and its `ln`-part:

    (1-q)·[y - (a+b)]  =  q·[ln(ab) - ln y]                    (†)

Implicit differentiation of `Ψ(q,y) = Φ_q(y) - Φ_q(a) - Φ_q(b)` gives `y' = -∂_qΨ/∂_yΨ` with
`∂_yΨ = Φ_q'(y) > 0` and `∂_qΨ = u(y) - u(a) - u(b)`, `u = ln - id`. Hence the numerator is
`u(a)+u(b)-u(y) = [ln a + ln b - ln y] - [a+b-y] = P₁ + S₁` with `S₁ = y-(a+b)`, `P₁ = ln(ab/y)`.
By (†), `S₁ = (q/(1-q))P₁`, so `P₁+S₁ = S₁/q = P₁/(1-q)`. Divide by `Φ_q'(y)`:

    ∂_q A_q = S₁/(q Φ_q'(y)) = P₁/((1-q) Φ_q'(y)).

Identical for `M_q` with `(a+b, ab) → (ab, a^b)`. **Matches the file exactly**, including
`Φ_q'(y) = (1-q) + q/y`. Theorem 1.2/1.3 statements, proofs, and the boxed formulas are correct.

### 1.2 Numerics (`scratch/ref_vel_1.py`, mp.dps = 40)

23 pairs `(a,b)` (including `a<1`, `b<1`, `a=1`, `b=1`, `(2,2)`, extreme ratios) × `q ∈ {0.05,
0.25, 0.5, 0.75, 0.95}` = **115 samples**, against `mpmath.diff`:

    max |numdiff - V1_S|  = 1.77e-38          max |V1_S - V1_P| = 1.77e-38
    max |numdiff - V2_S|  = 3.54e-38          max |V2_S - V2_P| = 3.54e-38

Far beyond the requested `1e-12`. The two shapes of each formula are exactly equivalent.

### 1.3 Removable singularities and Remark 1.7 — **HOLDS**

The `S`-form carries `1/q`, the `P`-form carries `1/(1-q)`; by (†) the numerator vanishes to
matching order at the corresponding endpoint, so each is a genuine removable singularity and the
*other* form is regular there. The file's practical rule (`S`-form for `q ≥ ½`, `P`-form for
`q ≤ ½`) is the right one. No objection.

### 1.4 Prop. 1.6 endpoint reductions — **HOLDS**, factor conventions verified

I checked the conventions **character by character** against `no_go.md`:

* `no_go.md` L171: `L_u(a,b) := ab·[u(a)+u(b)-u(ab)]`  — identical to `rank_velocity.md` §0.
* `no_go.md` L174: `R_v(a,b) := b·v(a) - v(ab)`        — identical.
* `no_go.md` L973 (raw clock `λ=μ=1`): `L(a,b) = ab(ab-a-b)`, `R(a,b) = (b-1)ln a - ln b`.

Re-derived: with `u = v = ln - id`,
`L_u = ab[(ln a - a)+(ln b - b)-(ln ab - ab)] = ab(ab-a-b)` ✔ (the `ln` terms cancel exactly);
`R_v = b(ln a - a) - (ln ab - ab) = (b-1)ln a - ln b` ✔ (the `ab` terms cancel exactly).
The `ab·[...]` prefactor on `L_u` and its **absence** on `R_v` is exactly what the limits produce:
`q Φ_q'(y) → 1/y` as `q→1` with `y→ab` gives the `ab` factor on strip 1; on strip 2 the `q→0`
limit has `(1-q)Φ_q'(y) → 1`, i.e. **no** prefactor. The asymmetry is real, not a typo, and the
file gets it right.

Numerically at `(2,3)`, `(0.5,4)`, `(3,0.5)` with `q = 1e-12` / `1 - 1e-12`, all four limits agree
with the closed forms to 10 significant digits (`ref_vel_1.py` output). In particular
`R_v(2,3) = 0.2876820725` reproduces Prop. 3.1's quoted `0.2876820…`.

---

## 2. Theorem 2.1 — **HOLDS. Citable as PROVED.**

### 2.1 The sign bookkeeping, re-derived from scratch

Using the referee-brief's own naming (`P = a+b-y`, `S = ln(ab/y)`) the identity is
`(1-q)P + qS = 0`... but note the file uses the *opposite* naming: `S₁ = y-(a+b)` (the `id`-part)
and `P₁ = ln(ab/y)` (the `ln`-part), with `(1-q)S₁ = qP₁`. **These are the same relation**
(`P_brief = -S₁_file`, `S_brief = P₁_file`), and §6.4 of the file uses the brief's naming. I
checked both conventions and the file is internally consistent — §1 uses `(S₁,P₁)` and §6 uses
`(P,Q) = (-S₁, P₁)`; the note "*In §1's notation `P = -S_i` and `Q = P_i`*" (line 683) is correct
and explicitly flags the swap. **No sign error anywhere.**

The key question the brief raises — *can `P = 0` with `S ≠ 0`?* — is settled by the identity, and
the file's answer is right: with `q ∈ (0,1)` both `q > 0` and `1-q > 0`, so `(1-q)S₁ = qP₁` forces
`S₁ = 0 ⟺ P₁ = 0`. There is no room for one to vanish alone. Then

    S₁ = 0  ⟹  y = a+b
    P₁ = 0  ⟹  y = ab
    together ⟹ a+b = ab, i.e. (a,b) ∈ L₁.

Conversely if `a+b = ab`, setting `y₀ := ab = a+b` gives `Φ_q(y₀) = (1-q)(a+b) + q ln(ab) =
Φ_q(a)+Φ_q(b)`, so by the *uniqueness* in Lemma 1.1, `A_q(a,b) = y₀` for **every** `q`, hence
`∂_q A_q = 0`. Strip 2 is verbatim the same with `y₀ := ab = a^b` and
`Φ_q(y₀) = (1-q)ab + q·b ln a = b Φ_q(a)`.

Both directions are airtight. The `(⊇)` direction needs only injectivity of `Φ_q` — no calculus
at all. The `(⊆)` direction needs (V1)/(V2), i.e. Theorem 1.2/1.3, which hold. `Φ_q'(y) > 0` is
Lemma 0.1 of `deformed_factorial.md` and is used correctly.

**One thing I checked and could not break:** the argument nowhere assumes `a,b > 1`, `a ≠ 1`,
`b ≠ 1`, or `y` in any restricted range. `Φ_q: (0,∞) → ℝ` is a bijection for every `q ∈ (0,1)`
(Lemma 0.1), so `A_q, M_q` are total on `X²` and the proof is uniform over the whole quadrant.
Boundary cases `a=1`, `b=1`, `a=b=1` were checked separately and behave as claimed
(`(1,1) ∈ L₂ ∖ L₁`; `{b=1} ⊂ L₂`; `L₁ ∩ ({a=1} ∪ {b=1}) = ∅`).

### 2.2 Numerics

`scratch/ref_vel_2.py`: grid `(a,b) ∈ {0.125, 0.25, …, 10.0}²` (80×80) × `q ∈ {0.1,…,0.9}`
= **57 600 samples**, `mp.dps = 30`:

    sign ∂_qA_q  vs  sign(ab-a-b) :  0 mismatches / 57600
    sign ∂_qM_q  vs  sign(a^b-ab) :  0 mismatches / 57600

`scratch/ref_vel_5.py`: extreme-range scan `a,b ∈ {2^-8, …, 2^8}` × `q ∈ {0.01, 0.5, 0.99}`
= **867 samples**, 0 failures. The file's own committed grid (`(0,10)²`) does not reach ratios
like `2^-8 : 2^8`; this extends its coverage by ~5 orders of magnitude in each argument with no
counterexample.

### 2.3 Corollary 2.3 — **HOLDS**

`max |2[r]2 - 4|` over `r = 1+q, 2+q`, `q ∈ {0.1,…,0.9}`: **3.9e-31** (i.e. exactly 4).
`L_u(2,2) = 4(4-4) = 0` and `R_v(2,2) = ln2 - ln2 = 0`, so both one-sided tangents at `r=2`
vanish and the curve is `C¹` (constant) across the corner. Claim verified.

---

## 3. Lemma 2.5 — **HOLDS. Citable as PROVED.**

I re-derived every step of the calculus argument; all of it is correct.

* `L₁` forces `(a-1)(b-1)=1`, hence `a>1` and `b = a/(a-1)`, hence `ab = a²/(a-1)`. ✔
  In particular **`L₁ ⊂ (1,∞)²`**, so the brief's worry about `a` or `b` in `(0,1]` is void
  *for the intersection*: no point of `L₁` has a coordinate `≤ 1`. ✔
* `a^b = ab` on `L₁`, logged: `(a/(a-1))·ln a = 2 ln a - ln(a-1)`. With `t = a-1`:
  `((1+t)/t - 2)·ln(1+t) + ln t = 0`, and `(1+t)/t - 2 = 1/t - 1`, giving the file's
  `g(t) = (1/t - 1)ln(1+t) + ln t`. ✔ `g(1) = 0·ln2 + 0 = 0`. ✔
* `g'(t) = -ln(1+t)/t² + (1-t)/(t(1+t)) + 1/t`, and `(1-t)/(t(1+t)) + 1/t = 2/(t(1+t))`, so
  `g'(t) = [2t - (1+t)ln(1+t)] / (t²(1+t))` — the file's `φ(t)/(t²(1+t))`. ✔
* `φ(0)=0`, `φ'(t) = 2 - [ln(1+t)+1] = 1 - ln(1+t)`. ✔ Positive on `(0,e-1)`, negative after;
  `φ(e-1) = 2(e-1) - e = e-2 > 0`; `φ → -∞`. Unique zero `t* > e-1`. ✔
* Hence `g ↑` on `(0,t*)`, `g ↓` on `(t*,∞)`; `g(0⁺) = 1 + ln t → -∞`. Since `1 < e-1 < t*`,
  the increasing branch crosses zero exactly once, at `t=1`. ✔
* Decreasing branch: `g(t) = ln(1+t)/t - ln(1+1/t)` (identity verified) `= (ln t - 1)/t +
  O(t⁻²) → 0⁺`, and `g` decreases *to* that limit, so `g > 0` on `(t*,∞)`. ✔

So `t = 1`, i.e. `a = b = 2`, is the only zero. **Nothing to fix.**

**Adversarial numerics** (`ref_vel_2.py`): I traced `h(a) := a^{a/(a-1)} - a²/(a-1)` along the
whole of `L₁` from `a = 1.0001` to `a = 2000` (step `2e-4` below `a=2`, geometric ×1.0005 above)
and bisected every sign change. **Exactly one root, `a = 2.0000000000000000000`.** Values:
`h(1.0001) = -9999.3`, `h(1.5) = -1.125`, `h(3) = +0.696`, `h(100) = +3.75`, `h(1e6) = +12.8` —
one crossing, consistent with `g ↑ then ↓ with limit 0⁺`. No symmetric second solution: the
symmetry `L₁ ∋ (a,b) ⟺ (b,a)` maps the branch to itself and `a=2` is its own image.

---

## 4. Corollaries 4.1 – 4.4 — **HOLDS**

* **Thm 4.1.** The three-case argument is valid. Re-derived: `sign S₁ = sign(y-(a+b))`,
  `sign P₁ = sign(ab-y)`, and `sign S₁ = sign P₁` by (†). If `ab > a+b` and `y ≤ a+b` then
  `S₁ ≤ 0 ⟹ P₁ ≤ 0 ⟹ y ≥ ab > a+b ≥ y`, absurd. ✔ 57 600 + 867 numerical samples, 0 failures.
* **Cor 4.2.** "A derivative of one strict sign at every point of an open interval" is enough
  for strict monotonicity (mean value theorem). No uniform bound needed. ✔
* **Cor 4.3.** Strict sandwich falls out of the same contradiction; the bijection statement is
  Cor 4.2 + Prop 1.6 + IVT. ✔ (`q ↦ A_q` continuous on `(0,1)`, limits `a+b` and `ab`.)
* **Cor 4.4.** All **11 rows** of the shape table recomputed at 30 dps (`ref_vel_4.py`).
  Every `a+b`, `ab`, `a^b`, `(σ₁,σ₂)` and shape label is **correct**, including the `(0,-)` and
  `(0,+)` degenerate rows and the Λ witness `(1.2, 7)`: `a+b = 8.2 < ab = 8.4`, `a^b = 3.5832 <
  8.4`, i.e. `(+,-)` ⇒ Λ. ✔ All four shapes ↗ ↘ V Λ genuinely occur.

  *Presentational nit only:* the Λ case is the **one shape with no row in the table** — it lives
  in the italic sentence underneath. Promoting `(1.2, 7)` into the table would make "all four
  regimes occur" self-evident from the table.

---

## 5. Third strip (§5) — **HOLDS**, with one scope fix and one broken enumeration

### 5.1 Observation 5.0 (`a₊(q) < e^{1/e} < 2`) — **HOLDS (PROVED)**

Checked against `third_strip.md` directly:

* L26: `C(q,a) = α_q(a-1) + ln a`; L27: `a_plus(q) = W(α e^{α + 1/e})/α`; L72: "`C_q(0⁺) = -∞`
  and `C_q(a₊(q)) = 1/e`". So the characterization the file uses is exactly `third_strip.md`'s.
* Cor. 1.4 (L88): `a₋(q) < e_q < 1 < a₊(q)` — so `a₊ > 1` is available, as the file claims.
* Hence `α_q(a₊-1) > 0` and `ln a₊ = 1/e - α_q(a₊-1) < 1/e`, i.e. `a₊ < e^{1/e}`. **Correct,
  and strictly sharper than `third_strip.md`'s own `a₊ < e` (L571).**

Numerics (`ref_vel_3.py`): `a₊(0.5) = 1.19213425165`, `a₊(0.999) = 1.44402589164`,
`a₊(0.99999) = 1.44466143708 < e^{1/e} = 1.444667861`; `C_q(a₊) = 0.36787944 = 1/e` at every `q`
tested. Monotone increasing in `q` toward `e^{1/e}`, as stated. ✔

### 5.2 Theorem 5.2 (V3) and the cohomological equation — **HOLDS**

The derivation is a correct chain rule on `ψ_{q,a}(T_q(a,h)) = λ^h ψ_{q,a}(1)`, with the
substitution `hλ^{h-1}(∂_qλ)ψ(1) = h(∂_qλ/λ)ψ(y)` legitimate because `λ^h ψ(1) = ψ(y)` by
definition and `λ > 0` on regime (A). Gauge invariance re-checked: under `ψ ↦ c(q)ψ`,
`∂_qψ̃ = c'ψ + c∂_qψ`, so the numerator picks up exactly `c'(λ^hψ(1) - ψ(y)) = 0`. ✔
(`λ` is the multiplier and is gauge-independent, as required.)

Eq. (5.1): differentiating `ψ(f(y)) = λψ(y)` in `q` at fixed `y` gives
`(∂_qψ)(f(y)) + ψ'(f(y))∂_qf(y) = (∂_qλ)ψ(y) + λ(∂_qψ)(y)`, i.e. the file's equation. ✔
The inhomogeneity does contain `∂_q f_{q,a}(y) = ∂_qM_q(a,y) = (f(y)-ay)/(qΦ_q'(f(y)))`, which
is (V2) with `b = y` — the "strip 3 is driven by strip 2" reading is correct. ✔

### 5.3 Prop. 5.4 (V3′) and Rem. 5.5 (`∂_qL`) — **HOLDS (PROVED)**

Re-derived: `∂_bM_q(a,b) = Φ_q(a)/Φ_q'(M_q(a,b))` from `Φ_q(M_q) = bΦ_q(a)`; total derivative
`D_{n+1} = (∂_qM_q)(a,y_n) + (∂_bM_q)(a,y_n)D_n` — both slots `q`-dependent, correctly handled.
`D_0 = D_1 = 0` because `T_q(a,0)=1`, `T_q(a,1)=a` for all `q`. ✔

`∂_qL`: from `ln L/L = C_q(a) = α_q(a-1) + ln a` with `α_q = 1/q - 1`, `dα/dq = -1/q²`, and
`d/dL[ln L/L] = (1-ln L)/L²`, so `(1-ln L)/L² · ∂_qL = -(a-1)/q²` ⟹ the file's formula. ✔
`L ∈ (0,e)` is `third_strip.md` Prop. 1.3(i) (L74: `a ↦ L` is a bijection `(0,a₊) → (0,e)`),
so `1 - ln L > 0` and `sign ∂_qL = sign(1-a)`. ✔

**Numerics (`ref_vel_3.py`), against the real Koenigs harness `tests/test_third_strip.py`:**

| `(q,a)` | `D₂` | `D₃` | `D₄` | max err vs central diff of Koenigs `T` |
|---|---|---|---|---|
| `(0.5, 0.8)` | `0.18790856746` | `0.27948082805` | `0.31283560284` | `3.1e-17` |
| `(0.5, 1.15)` | `-0.14894658886` | `-0.3645674627` | `-0.60547511021` | `1.7e-17` |
| `(0.4, 0.5)` | `0.42797370799` | `0.44171430763` | `0.4420456581` | `8.4e-17` |

**Every digit the file quotes is reproduced.** `D₆₀₀` vs the closed form `∂_qL`:
`|D₆₀₀ - ∂_qL| ≤ 7.5e-30` at four `(q,a)`; `sign ∂_qL = sign(1-a)` in all cases. ✔
Row `q=0.4, a=0.58402` of the §5.5 table also reproduces exactly
(`-0.37943, -0.34056, -0.17452, +0.24979, +0.42657` vs the file's `-0.3794, -0.3406, -0.1745,
+0.2498, +0.4266`). The numerics in §5 are honest.

### 5.4 §5.5 sign structure — **HOLDS WITH FIX** (the case list is not exhaustive)

The displayed formula reads

    sign ∂_qT_q(a,h) = { 0            , h ∈ {0,1} or a = 1
                       { sign(a-1)    , 0 < h < 1
                       { sign(1-a)    , h > 1

but **no `h`-range is declared**, and by `third_strip.md` Prop. 2.5 the domain of `T_q(a,·)` is
`(h_min, ∞)` with `h_min < 0` (for `1 < a < a₊`) — i.e. **negative `h` is in scope and is not
covered by any of the three cases.** I probed it (`ref_vel_5.py`, `ref_vel_6.py`), central
differences at `h = 1e-7`:

| `(q,a)` | `sign(1-a)` | `h=-2` | `h=-1` | `h=-0.5` | `h=-0.1` | `h=0.5` | `h=1.5` | `h=3` |
|---|---|---|---|---|---|---|---|---|
| `(0.4, 0.58402)` | `+` | `+` | `+` | `+` | `+` | `-` | `+` | `+` |
| `(0.4, 1.08458)` | `-` | `-` | `-` | `-` | `-` | `+` | `-` | `-` |
| `(0.5, 0.81714)` | `+` | `+` | `+` | `+` | `+` | `-` | `+` | `+` |
| `(0.6, 1.17647)` | `-` | `-` | `-` | `-` | `-` | `+` | `-` | `-` |
| `(0.5, 1.00464)` | `-` | `-` | `-` | `-` | `-` | `+` | `-` | `-` |

**Fix:** the third case should read `h < 0 or h > 1` (equivalently: `sign(a-1)` on `(0,1)` and
`sign(1-a)` on `dom ∖ [0,1]`). This does **not** add stationary points, so the claimed stationary
set `{h=0} ∪ {h=1} ∪ {a=1}` survives — it is strengthened, since a whole extra region of the
domain was silently unexamined and turns out to contain no zero. But as written the case list is
incomplete and a reader cannot tell whether `h<0` was checked. **[NUMERICAL]** label is still right.

### 5.5 §5.5's enumeration of the integer-`h` members of `L₃` — **BROKEN** (conclusion survives)

The file writes: *"`L₃ = {(a,h) : a[3]h = a[4]h} = {a^h = T(a,h)}`, whose members with `h` integral
are `h=0` (1=1), `h=1` (a=a), `a=1` (1=1), and `h=2` with `a² = a^a`, i.e. `a=2`."*

`a[3]h = a^h` and `a[4]h = a↑↑h = a^{a↑↑(h-1)}`, so for `a ≠ 1` the condition is
`h = a↑↑(h-1)` — an equation with a solution **for every integer `h ≥ 2`**, not just `h = 2`:

| `h` | `a` with `a↑↑(h-1) = h` | `a[3]h = a[4]h` | `a > e^{1/e}`? |
|---|---|---|---|
| 2 | `2.0` | `4.0` | yes |
| 3 | `1.82545502292483` | `6.082938291` | yes |
| 4 | `1.7221919127724` | `8.796829651` | yes |
| 5 | `1.65539090231657` | `12.43090709` | yes |

(`ref_vel_7.py`.) So the enumeration is **false as written** — it omits an infinite family.

**The conclusion is nevertheless safe, and gets a clean proof.** For integer `h ≥ 2`,
`a↑↑(h-1) = h` needs `a > 1`, and if `a ≤ e^{1/e}` then `a↑↑n` converges to a limit `≤ e < 3`
for every `n`, so `a↑↑(h-1) = h ≥ 3` is impossible; `h = 2` gives `a = 2` directly. Hence
**every** integer-`h` branch of `L₃` has `a > e^{1/e} > a₊(q)` (Obs. 5.0) and is invisible in
regime (A) — exactly the file's punchline, but now covering all branches rather than one.

**Fix:** replace the enumeration with "`h = a↑↑(h-1)`, which for every integer `h ≥ 2` has a
unique root `a_h > e^{1/e} > a₊(q)` (`a₂ = 2`, `a₃ = 1.8255…`, `a₄ = 1.7222…`, `a_h ↓ e^{1/e}`);
all of them lie outside regime (A)."

*Notational nit in the same sentence:* `T` is used for `a[4]` (tetration, the `q=1` endpoint of
strip 3) two lines after `T_q` was defined as the rank-`(3+q)` family. Write `a↑↑h` for the
rank-4 operation to avoid the collision.

### 5.6 A stronger pattern the file misses (suggestion, not a defect)

The §5.5 sign structure is really an instance of the **same** law as Theorem 4.1. Writing the
strip-`k` velocity as (value − its `q=0` endpoint):

    sign ∂_q(a[k+q]b) = sign( a[k+q]b − a[k]b )

is exactly `sign S₁` for `k=1` and `sign S₂` for `k=2` — i.e. Theorem 4.1 restated. I tested the
`k=3` case directly: **`sign ∂_qT_q(a,h) = sign(T_q(a,h) − a^h)` on regime (A)** —
`ref_vel_7.py`, 4 values of `q` × 5 values of `a` (spread across `(e_q, a₊)`) × 8 heights
`h ∈ {-1.5, -0.7, 0.2, 0.6, 0.9, 1.3, 2.2, 4.0}` = **160 samples, 0 mismatches**.

This is a sharper and more structural [NUMERICAL] statement than "sign(a-1)/sign(1-a)", it covers
`h<0` automatically, and it makes §7.2 open questions 1 and 4 the *same* question. Worth stating.

---

## 6. §6 rank inverse — **HOLDS**

* **Thm 6.2(1).** Existence/uniqueness/domain is a correct repackaging of Cor. 4.2 + Cor. 4.3 +
  Prop. 1.6 + IVT. The homeomorphism onto the *closed* interval uses the endpoint limits, which
  exist. ✔
* **Thm 6.2(2).** Re-derived: `∂_qF₁ = u(n)-u(a)-u(b) = -(P₁+S₁) = -(n-(a+b))/q`, nonzero iff
  `(a,b) ∉ L₁` (Thm 2.1) — this is exactly where the IFT hypothesis bites, and the file says so.
  `∂_nρ₁ = -∂_nF₁/∂_qF₁ = qΦ_q'(n)/(n-(a+b))` ✔ — the reciprocal of (V1) at `y=n`, as required.
* **Thm 6.3.** Correct; the trichotomy (point / full strip / empty) is right.
* **Thm 6.4, formula.** The citation is **verbatim-accurate**: `inverse_structure.md` §5.6
  Rem. 5.5 states `q = P/(P-Q)` with `(P,Q) = (a+b-y, ln(ab/y))` resp. `(ba-y, b ln a - ln y)`,
  identical to `rank_velocity.md` line 676. Re-derived: `(1-q)P + qQ = 0 ⟹ P = q(P-Q) ⟹
  q = P/(P-Q)`, and `1-q = -Q/(P-Q)`. ✔
* **Thm 6.4(2), `PQ < 0`.** `q(1-q) = -PQ/(P-Q)² > 0 ⟺ PQ < 0`; and `PQ<0` makes `P-Q` share
  the sign of `P`, so both `q>0` and `1-q>0`. `PQ<0` ⟺ `a+b-y` and `ln(ab/y)` have opposite
  strict signs ⟺ `y` strictly between `a+b` and `ab`. **The algebraic re-proof of the domain is
  valid**, and genuinely uses no monotonicity or IVT. ✔
* **Is `Φ_q` a bijection `(0,∞) → ℝ` for every `q ∈ (0,1)`?** Yes — `Φ_q' = (1-q)+q/x > 0` on
  `X`, `Φ_q(0⁺) = -∞`, `Φ_q(∞) = +∞`, all three requiring `0 < q < 1`. So the "no second branch"
  argument is sound **exactly on `(0,1)`**.

**Numerics (`ref_vel_4.py`, `ref_vel_5.py`).** 48 round-trips (6 pairs × 4 values of `q` × both
strips): recover `q` and re-evaluate `A_q`/`M_q`, **0 failures at `1e-25`**; `PQ<0` held at every
in-sandwich point. Outside the sandwich, at `(a,b)=(2,3)` (sandwich `(5,6)`):

| `y` | `P` | `Q` | `q = P/(P-Q)` | in `(0,1)`? | `PQ<0`? |
|---|---|---|---|---|---|
| `4.0` | `+1.0` | `+0.406` | `1.682` | no | no |
| `4.9` | `+0.1` | `+0.203` | `-0.975` | no | no |
| **`5.5`** | `-0.5` | `+0.087` | **`0.8518`** | **yes** | **yes** |
| `6.5` | `-1.5` | `-0.080` | `1.056` | no | no |
| `20.0` | `-15.0` | `-1.204` | `1.087` | no | no |
| `0.5` | `+4.5` | `+2.485` | `2.233` | no | no |

So the `PQ<0` criterion is exactly sharp on this family. ✔

**Wording fix (minor, §6.4 item 1, line ~690).** *"So the rational `q` always gives back `y`"* is
true only for admissible `q`, and the admissibility is item **2**, not item 1. I confirmed the
subtlety is real: at `y = 6.5` the rational `q = 1.0564` still satisfies
`Φ_q(y) - Φ_q(a) - Φ_q(b) = -9.9e-32` — the *identity* holds, it is `q ∉ (0,1)` (hence
`Φ_q` not a bijection `X → ℝ`, `α_q < 0`) that disqualifies it, not a branch choice. Suggest:
*"So whenever `PQ<0` (item 2), the rational `q` lies in `(0,1)`, where `Φ_q` is a bijection, and
therefore returns `y` — no branch condition to impose."* One sentence, no change of content.

---

## 7. §0's branch decomposition of `L₂` — **BROKEN**, and it clashes with `characterization.md`

§0 asserts, as an **equality**:

    L₂ := {(a,b) ∈ X² : a^b = ab} = {a^{b-1} = b} = { (b^{1/(b-1)}, b) : b > 1 } ∪ {a=1} ∪ {b=1}

and the parenthetical adds *"The principal branch `a = b^{1/(b-1)}`, `b>1`, has `a ∈ (1,e)`."*

The first equality is fine (`a>0`, so divide by `a`). **The second equality is false.** The
curve `b ↦ b^{1/(b-1)}` is defined and solves `a^b = ab` for **all** `b > 0`, `b ≠ 1` — the
restriction to `b>1` throws away the entire `b ∈ (0,1)` half, where `1/(b-1) < 0` and
`a = b^{1/(b-1)} ∈ (e, ∞)`:

| `b` | `a = b^{1/(b-1)}` | `a^b - ab` |
|---|---|---|
| `0.2` | `7.47674390611` | `0.0` |
| `0.5` | `4.0` | `0.0` |
| `0.8` | `3.0517578125` | `0.0` |
| `0.95` | `2.78950981752` | `0.0` |

(`ref_vel_2.py`.) The cleanest witness is **`(a,b) = (4, ½)`: `a^b = 4^{1/2} = 2` and
`ab = 4·½ = 2`.** It is in `L₂`, and it is in none of the three sets the file lists.

**Consequences.** The *definition* `L₂ = {a^b = ab}` is what Theorem 2.1, Theorem 4.1, and all of
§6 actually use, and they are all correct. So **nothing downstream breaks**. But:

* the enumeration is quoted as if exhaustive and it is not;
* the "`a ∈ (1,e)`" range claim is only the `b>1` half — the full curve has `a ∈ (1,∞) ∖ {e}`
  with `a → e` on both sides of `b = 1`;
* **there is a genuine cross-file definitional clash.** `characterization.md` L72 *defines*

      L₂ = {(a,b) : a^{b-1} = b, b > 1} = { (b^{1/(b-1)}, b) : b > 1 }

  — i.e. `b > 1` is part of the **definition** there (and L85 correspondingly asserts
  "`L₂` lives in `a ∈ (1,e)`"). `rank_velocity.md` §0 cites `characterization.md` §1 as its
  source but silently uses the **larger** set `{a^b = ab}`. With the larger set Theorem 2.1 is
  true; **with `characterization.md`'s set Theorem 2.1 would be FALSE**, because
  `M_q(4, ½) = 2` for every `q` (verified: `|M_q(4,½) - 2| ≤ 2e-31` at `q = 0.1, 0.5, 0.9`,
  velocity `≤ 5.3e-31`) yet `(4, ½)` has `b < 1` and is excluded there.

  This is the sharpest thing I found: a reader who imports `L₂` from `characterization.md`, as
  §0 invites, gets a false theorem. Theorem 2.1 must say **explicitly** that `L₂` means
  `{a^b = ab}` on all of `X²`, wider than `characterization.md`'s.

**Fix:** `L₂ = {(b^{1/(b-1)}, b) : b > 0, b ≠ 1} ∪ {b = 1} ∪ {(1,1)}`, with `a = b^{1/(b-1)}`
ranging over `(1,e)` for `b>1` and over `(e,∞)` for `0<b<1`. **Lemma 2.5 is unaffected**: its
proof parametrizes `L₁` (which forces `b = a/(a-1) > 1`) and imposes `a^b = ab` directly, never
using the branch list — I verified this line by line, and the missing branch has `b<1`, hence
cannot meet `L₁ ⊂ (1,∞)²` at all.

---

## 8. Label audit — **HOLDS WITH FIX** (3 items)

Items 1–11 and 13–15 of the §7.1 table are correctly labelled; I re-derived or numerically
confirmed all of them. Item 7 is correctly **[CITED]** and `no_go.md` Theorem 1 is genuinely not
reproved. Item 12's split label is honest. §7.2's four open questions are all genuinely open and
none is misrepresented as settled.

Three label/scope fixes:

1. **Item 12 / §5.5** — the sign claim needs its `h`-range stated; as written the three cases do
   not exhaust the domain (§5.4 above). Not a false label, a missing hypothesis.
2. **§5.5's `L₃` enumeration** carries no label at all, sits inside a **[NUMERICAL]** block, and
   is false (§5.5 above). It should be labelled and corrected.
3. **§0's `L₂` decomposition** likewise carries no label (it is presented as restated convention)
   and is false (§7 above).

Everything the file calls **[PROVED]** survived the attack. Two labels are, if anything,
*understated*: Obs. 5.0 is sharper than `third_strip.md`'s own bound, and the §5.5 sign claim
generalizes to `sign ∂_qT = sign(T - a^h)` (160/160 samples), which is the strip-3 instance of
Theorem 4.1 and would be a better [NUMERICAL] statement.

---

## 9. Must-fix list

| # | Severity | Location | Fix |
|---|---|---|---|
| 1 | **must fix** | §0 + Thm 2.1, `L₂` | Two problems. (a) The branch list is not exhaustive: `(4, ½) ∈ L₂` (`4^{1/2} = 2 = 4·½`) is in none of the three listed sets; use `b > 0, b ≠ 1`. (b) `characterization.md` L72 *defines* `L₂` with `b>1` built in, so the citation imports a **strictly smaller** set — under which **Theorem 2.1 is false** (`M_q(4,½) ≡ 2`, velocity `≡ 0`, `b<1`). State in §0 and in Thm 2.1 that `L₂ := {a^b = ab}` on all of `X²`, and flag the widening. |
| 2 | **must fix** | §5.5, integer-`h` members of `L₃` | `h=2, a=2` is not the only one: `h = a↑↑(h-1)` has a root `a_h > e^{1/e}` for every integer `h ≥ 2` (`1.8255`, `1.7222`, `1.6554`, …). Conclusion survives — state the general argument (`a ≤ e^{1/e} ⟹ a↑↑n ≤ e < 3`). |
| 3 | **should fix** | §5.5, sign display | Declare the `h`-range; the third case is `h<0 or h>1`, not `h>1` (verified: `h<0` gives `sign(1-a)`). |
| 4 | **should fix** | §5.5, same sentence | `T` is used for `a[4]` two lines after `T_q` means rank `3+q`. Use `a↑↑h`. |
| 5 | **nice to have** | §6.4 item 1 | "the rational `q` always gives back `y`" — add "whenever `PQ<0`, i.e. `q ∈ (0,1)`, where `Φ_q` is a bijection". The identity itself holds even at inadmissible `q` (verified numerically), so the qualifier matters. |
| 6 | **nice to have** | Cor. 4.4 table | Add the Λ row `(1.2, 7)` so the table exhibits all four shapes. |
| 7 | **nice to have** | §5.5 / §7.2 | State the unified law `sign ∂_q(a[k+q]b) = sign(a[k+q]b − a[k]b)`; verified 160/160 for `k=3`. Merges open questions 1 and 4. |

**Nothing on this list touches Theorem 1.2, 1.3, Prop. 1.6, Theorem 2.1, Lemma 2.5, Cor. 2.3,
Theorem 4.1, Cor. 4.2–4.4, Obs. 5.0, Thm. 5.2, Prop. 5.4, Rem. 5.5, or Theorems 6.2–6.4.**

---

## 10. Final verdict — what is citable as PROVED

**Citable as PROVED (I attacked each and failed to break it):**

* **Theorem 1.2 (V1), Theorem 1.3 (V2)** — independently re-derived; `1.8e-38` agreement,
  115 samples. Both shapes exactly equivalent.
* **Proposition 1.6** — endpoint reductions; factor conventions match `no_go.md` L171/L174/L973
  exactly, including the asymmetric `ab` prefactor.
* **Theorem 2.1** — ✅ **yes, citable as PROVED.** The `(⊇)` direction needs only injectivity of
  `Φ_q`; the `(⊆)` direction is forced by `(1-q)S₁ = qP₁` with `q, 1-q > 0`, which rules out
  `P=0, S≠0` and vice versa. `P = S = 0 ⟺ y = a+b = ab ⟺ (a,b) ∈ L₁`, and identically on strip
  2. Zero set genuinely `q`-independent. 58 467 numerical samples, 0 counterexamples.
* **Lemma 2.5** — ✅ **yes, citable as PROVED.** Every step of the `g`/`φ` calculus verified;
  the decreasing-branch argument (`g ↓ to 0⁺`) is the delicate one and it is correct. A
  brute-force trace of `L₁` from `a=1.0001` to `a=2000` finds exactly one root, `a=2`.
* **Corollary 2.3**, **Theorem 4.1**, **Corollaries 4.2, 4.3, 4.4**.
* **Observation 5.0**, **Prop. 5.1**, **Theorem 5.2**, **Prop. 5.4**, **Remark 5.5**.
* **Theorems 6.2, 6.3, 6.4** (formula correctly cited from `inverse_structure.md` §5.6).

**Not citable as stated (fix first):** §0's branch decomposition of `L₂` — and, more seriously,
**Theorem 2.1's strip-2 half must state which `L₂` it means**: it is true for `{a^b = ab}` on all
of `X²` and false for `characterization.md`'s `L₂` (which has `b>1` in the definition). Also
§5.5's enumeration of the integer-`h` members of `L₃`, and §5.5's sign display without an
`h`-range.

**Overall.** The mathematical core of the file is sound and unusually well-checked; the two
errors I found are both in *enumerations of side sets* — the same failure mode twice (assuming a
one-sided parametrization of a curve is the whole curve). The [PROVED] labels are honest and, in
two places, understated. Theorem 2.1 and Lemma 2.5 stand.
