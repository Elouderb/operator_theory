# Adversarial referee report — `characterization_entire.md`

**Referee:** opus-referee-entire · **Card:** 1994e191 · **Date:** 2026-08-26
**Scope:** attempt to break Theorem C, Theorem E, and the secondary claims.
**Scripts:** `scratch/ref_entire_1.py` … `ref_entire_6.py` (all run with `.venv/bin/python`).

**Bottom line up front.** I could not break Theorem C or Theorem E. Both proofs are
correct as written, up to (i) one missing analytic-continuation sentence in Theorem E's
proof and (ii) a handful of small statement-level imprecisions. Every attack listed in
the brief was tried and failed. Details below, then a must-fix list.

---

## 1. The Taylor system (E_k) — independent re-derivation

**Verdict: HOLDS (exactly).** `scratch/ref_entire_1.py`, `ref_entire_2.py`.

I re-derived (F1)'s Taylor system from scratch, without using the file's closed form for
`[x^k]p_n`:

* Set `a,b = (x ± sqrt(x²−4x))/2`, the roots of `z²−xz+x`. sympy confirms
  `a+b = x`, `ab = x`, `b − a/(a−1) = 0`, `a²/(a−1) − x = 0`. So the substitution
  `x = a²/(a−1)` really does turn (F1) into `Φ(a)+Φ(b) = Φ(x)` with `a,b` the two roots —
  the file's Lemma 1.1 reduction is algebraically exact, not a reparametrisation fudge.
* `p_n` from the recursion `p_n = x(p_{n−1} − p_{n−2})` agrees with `a^n+b^n` (radical form)
  for `n ≤ 8`.
* Expanding `Σ_n c_n (p_n − x^n)` symbolically to `n ≤ 40` and extracting `[x^k]`:
  `k · [x^k] = Σ_{m=1}^{k} (−1)^m (k+m) C(k,m) c_{k+m}` **exactly for k = 1 … 20**
  (the brief asked for k ≤ 8). `[x^0] = c_0`.
  First rows: `−2c₂`, `−3c₃+2c₄`, `−4c₄+5c₅−2c₆`, `−5c₅+9c₆−7c₇+2c₈`.

So (E_k) at line 62 is correct, and the `Σ_{m≥2}` in the brief's form is finite
(`C(k,m)=0` for `m>k`) — it runs `m = 2 … k`, i.e. involves `c_{k+2},…,c_{2k}` only.
Also verified: the "equivalently `(Δ^k d)(k) = (−1)^k d_k`, `d_n = n c_n`" reformulation in
scorecard row A is an identity, not an approximation
(`(Δ^k d)(k) = (−1)^k Σ_{i=0}^{k}(−1)^i C(k,i) d_{k+i}`, and the `i≥1` part is exactly `k·E_k`).

## 2. Proposition 1.2 (free data) and Proposition 2.1 (polynomials)

**Verdict: HOLDS.** `scratch/ref_entire_3.py`.

Exact rank over ℚ of the truncated system {c₀=0, E₁ … E_{⌊N/2⌋}} in unknowns c₀…c_N:
`dim = ⌈N/2⌉` for **every** N = 2 … 30 — matches the file. Forward solution from
`{c₁ free, c₃=1, other odd = 0}` in exact rationals reproduces
`c₂=0, c₄=3/2, c₆=−3, c₈=27/2, c₁₀=−99, …` with **all** E_k residuals exactly 0 for k ≤ 20.
The solvability step (coefficient of the top unknown `c_{2k}` is `(−1)^k 2k ≠ 0`) is correct.

*One cosmetic caveat:* an rref pivot search returns free columns `{1, N/2+2, …, N}`, not
`{1,3,5,…}`. That is just column-ordering in Gaussian elimination — the file's
parametrisation by the odd coefficients is a genuine (and verified) bijection, since the
forward solve never divides by zero. No fix needed, but the file's "bijection" should be
read as "one valid choice of free data", which is how it is stated.

Prop. 2.1 (only polynomial solution is `Ax`) is a one-line leading-coefficient argument and
is correct: `deg q_n = n−1` with leading coefficient `−n`, confirmed symbolically.

---

## 3. Theorem C (line 100 ff.) — **VERDICT: HOLDS**

I attacked every step named in the brief. All of them survive.

**3.1 Is the majorant run in the right direction?** Yes, and the file is explicit about it
(Remark 1, line 133: "(3.2) is a **backward** (smoothing) recursion"). (E_k) solves for the
*lowest* index `c_{k+1}` in terms of *higher* ones `c_{k+2},…,c_{2k}`, so the natural
Gronwall direction is `low ← high`. The final move is

  `S_{K₀+1} := sup_{n≥K₀+1} A_n`,  and `A_{k+1} ≤ θ_k S_{k+2} ≤ θ S_{K₀+2} ≤ θ S_{K₀+1}` for all `k ≥ K₀`,
  so taking sup over `k ≥ K₀` gives `S_{K₀+1} ≤ θ S_{K₀+1}`.

This is legitimate **only because `S_{K₀+1} < ∞` is known a priori**, and it is: that is exactly
what the exponential-type hypothesis buys. **No circularity.** The hypothesis is not used to
bound any individual `c_n` from the recursion; it is used once, to know the weighted sup is finite,
so that `S ≤ θS` with `θ<1` can be cancelled. If `M = ∞` the argument collapses — and indeed it
must, because divergent formal solutions exist (§6.2).

**3.2 Is `M = sup_n |c_n| n!/τ^n < ∞` correct from "type σ < τ"?** Yes. The standard identity is
`limsup_n (n!|c_n|)^{1/n} = σ` (Stirling + `σ = limsup_n n|c_n|^{1/n}/e`), so for any `τ > σ`,
`|c_n| n!/τ^n → 0`. The `ε` handling (choose `σ < τ < τ*`) is correct and is the only place the
hypothesis enters.

**3.3 Are (3.2), (I1), (I2), (3.3) right?** Re-derived from scratch:
`A_{k+1} = |c_{k+1}|(k+1)!/τ^{k+1}` and `(k+1)!/(k(k+1)) = (k−1)! = k!/k` gives exactly (3.2).
`scratch/ref_entire_4b.py` verifies **in exact rational arithmetic** for all `1 ≤ m ≤ k ≤ 199`:
* (I1) `C(k,m)k!/(k+m)! = (1/m!)∏_{i=0}^{m−1}(k−i)/(k+1+i)` — identity holds exactly, and the
  bound `< 1/m!` is strict in every case.
* `Σ_{m≥2}(1+m/k)τ^{m−1}/m! = (e^τ−1−τ)/τ + (e^τ−1)/k = θ_k(τ)` — correct;
  `θ_k` is decreasing in `k`, which is what licenses `θ_k ≤ θ_{K₀}` for `k ≥ K₀`.

**3.4 Is `τ*` the constant the inequality actually produces?** Yes.
`g(τ)=1 ⟺ e^τ = 1+2τ`; `scratch/ref_entire_4.py` gives
`τ* = 1.256431208626169677…`, matching the file's `1.25643120862617` to all printed digits.
The crude variant `2(e^τ−1−τ)=τ` gives `0.7626885609…`, matching the file's `0.7626885`.
The quoted `K₀` values are right: `θ_k(1.1)<1` needs `k > 11.2574` → `K₀=12`;
`θ_k(1.25)<1` needs `k > 322.348` → `K₀=323`. (`θ₁₂(1.1)=0.98898`.)

**3.5 Attempted breaks that failed.**
* *"The sum `Σ_{m≥2}` is infinite but `C(k,m)=0` for `m>k`"* — the file writes `Σ_{m=2}^{k}` in
  (3.1) and extends to `m=∞` only when passing to the majorant `θ_k`, where extending a sum of
  positive terms is legal. Fine.
* *"`S_{k+2}` might not dominate `A_{k+m}` for all m"* — it does, by definition of `sup`, since
  `k+m ≥ k+2`.
* *"Sign cancellation is discarded, so the constant could be wrong"* — it is discarded, and the
  file says so; that only makes `τ*` non-sharp (Remark 2), not wrong.
* *"Polynomial conclusion doesn't finish"* — Prop. 2.1 does, and is correct.

**Residual imprecisions in Theorem C (not errors):**
* Line 100: "Then `M := sup_n |c_n| n!/τ^n < ∞`" is asserted without citing the
  type↔coefficient dictionary. One sentence would close it for a reader.
* Line 118: the parenthetical `(e.g. K₀=12 for τ=1.1, K₀=323 for τ=1.25)` is correct but should
  say these are `θ_{K₀}(τ)<1`, which it implicitly does.

## 4. Theorem E (line 191 ff.) — **VERDICT: HOLDS WITH ONE FIX**

**4.1 The algebra.** (5.1) `b_n = 2^{n+1} Σ_{m≥n} (−1)^{m−n} C(m,n) b_{2m}` re-derived: with
`G(y)=Σ b_{2m}y^m` the equation is `2G(y) = D((1+y)/2)`, i.e. `D(t) = 2G(2t−1)`, and
`[t^n](2t−1)^m = (−1)^{m−n}C(m,n)2^n`. Correct.
(5.2) re-derived: `Σ_{m≥n}C(m,n)x^m = x^n/(1−x)^{n+1}` at `x=ρ'^{−2}` gives
`|b_n| ≤ 2^{n+1}S_{2n}ρ'^2/(ρ'^2−1)^{n+1}`, hence `κ_n = (2ρ'/(ρ'²−1))^n · 2ρ'²/(ρ'²−1)`. Correct,
and `2ρ'/(ρ'²−1) < 1 ⟺ ρ' > 1+√2`. Correct. The closing move `A_n ≤ κ_n S_{2n} ≤ κ_{n₀}S_{n₀}`
for `n ≥ n₀` uses `2n ≥ n₀` and `κ` decreasing — both fine, and `S_{n₀} ≤ C < ∞` from Cauchy.
Degree argument (`deg D(ζ(z)) = 2N > N`) and `2b₀=b₀` are correct.

**4.2 [MUST FIX] The missing analytic-continuation sentence.**
Line 207–210: "`the equation reads 2G(y)=D((1+y)/2)`, i.e. `D(t)=2G(2t−1)`; extracting `[t^n]`".
The hypothesis is that the functional equation holds **near `z=0`**, i.e. for `y = z²` near `0`,
i.e. for `t` near `1/2`. The Taylor extraction is performed at **`t = 0`, i.e. `y = −1`** — a point
the hypothesis says nothing about. The step is *true* but needs justification:
`G` is holomorphic on `|y| < ρ'²` (and `ρ'² > 5.82 > 1`), `y ↦ D((1+y)/2)` is holomorphic on
`|y+1| < 2ρ`; both discs contain the segment `[−1,0]`, which is connected, so the identity
propagates from `y≈0` to `y=−1` by the identity theorem. **Insert this sentence** — without it the
entire force of the proof (index doubling seen at `t=0`) is unjustified.

**4.3 Consistency with compactness.** `spec = {0,2}` is fine: for a compact operator on an
infinite-dimensional Banach space `σ(T) = {0} ∪ (σ_p(T)\{0})`, so `{0,2}` is exactly what a
"2 ⊕ quasinilpotent" operator gives. The eigenvalue-2 eigenvector is the constants
(`L_q 1 = Σ_{q(w)=u} 1 = 2`), and it is **not** a solution of the fixed-point equation, since
`D ≡ b₀` forces `2b₀ = b₀`, i.e. `b₀ = 0`. The file says this. No contradiction.

**4.4 Compactness threshold and the disc-form change of variables — both correct.**
Inverse branches `w = ±√(u−1/4)` map `D(0,R)` into `D(0,√(R+1/4))`, and
`√(R+1/4) < R ⟺ R² − R − 1/4 > 0 ⟺ R > (1+√2)/2`. Matches `characterization.md` §7.5.
The change of variables against Prop. 1(4) of `characterization.md` checks out symbolically:
`D(z) = Φ(2/(1−z))`, `a = 2/(1−z) ⇒ a/(a−1) = 2/(1+z) ⇒ D(−z)`, and `a²/(a−1) = 4/(1−z²) = D(ζ(z))`
with `ζ(z) = (1+z²)/2`; then `z = 2w`, `ζ(2w) = 2q(w)`, `q(w) = w²+1/4`, so `L_q D̃ = D̃`. The
radius bookkeeping `ρ = 2R > 1+√2` in the corollary is consistent.
Note also that the theorem is stated with the equation holding only **near `z=0`**, which is the
right (weakest) hypothesis — `ζ` maps no disc `D(0,ρ)` into itself, since `(1+ρ²)/2 ≥ ρ` always.

**4.5 [MUST FIX, minor] The numerical "verification" of Theorem E is structurally vacuous.**
`scratch/entire_transfer.py` builds `M_{k,2i} = 2C(i,k)(−¼)^{i−k}R^{k−2i}`, which is supported on
`n ≥ 2k` **for every R**, hence triangular with diagonal `(2,0,0,…)` **for every R** — so a
truncated spectrum `{2,0,…,0}` is a tautology of the basis, not evidence for the theorem.
I confirmed this by running it at `R = 1.15 < (1+√2)/2`, where the theorem's hypothesis fails:
spectrum still `{2,0,…,0}`, `min|λ−1| = 1`. As an independent cross-check I also built the operator
by a **completely different discretization** (FFT Taylor extraction on `|u| = 0.95R`, evaluating at
both preimages) — `scratch/ref_entire_5.py` — for `R ∈ {1.25, 2.0}` and `N ∈ {40,80}`:
eigenvalues `{2, 0…}` with `min|λ−1| ∈ [0.9988, 0.99998]` in every case. So the theorem's
conclusion is confirmed independently, but the file should not present `entire_transfer.py` as
evidence; the proof is the evidence.

---

## 5. Proposition D (line 145 ff.) — **VERDICT: HOLDS**

Both parts are genuinely proved, contrary to the brief's worry that "O(|x|) on the real axis"
might be asserted.
* Part (2): `x²−4x` has both zeros in `|x| ≤ 4`, so `√(x²−4x) = x(1−4/x)^{1/2}` is single-valued on
  `|x|>4`; `β(∞)=1`; `Φ∘β` is holomorphic at `∞` with value `Φ(1)`. Correct.
* Part (1), `x ≥ 4`: `β ∈ (1,2]`, so `α = x − β ∈ [x−2, x−1)`, giving descent to `(0,4)` in
  `≤ ⌈x⌉` steps. Correct.
* Part (1), `x < 0`: I verified the arithmetic. `C(a) − a = a/(a−1) = ι(a)`, and for `a<0`,
  `ι(a) = 1/(1−1/a) ∈ (0,1)` with `ι(a) ≥ 1/2` once `a ≤ −1` (`ι(−1)=1/2`, increasing to 1).
  So the `C`-orbit moves right by `≥ 1/2` per step and reaches `(−1,0)` in `≤ 2X+1` steps.
  Correct. Also correct that (F1) may be used at `a<0`: for entire `Φ` the identity
  `Σ c_n q_n = 0` is an identity of entire functions, so (F1) holds for all `a ≠ 1`.
* The stated constant `C = max{max_{[−1,4]}|Φ|, 2 max_{[0,2]}|Φ|}` is a valid (loose) envelope for
  the two bounds derived (`⌈x⌉ ≤ 1+|x|`, `2X+1 ≤ 2(1+|x|)`). Fine.

**Nit:** §7 (R2) refers to "Proposition D.1" and "Proposition D.2", but Prop. D has parts
*(1)* and *(2)*, not sub-propositions. Also "Proposition D.1 gives `h(0)=h(π)=0`" should be
`h(0), h(π) ≤ 0` (linear growth gives an upper bound on the indicator, not equality; `≤ 0` is
all (R2) needs). Cosmetic.

---

## 6. The numerics (§6.1–§6.3)

### 6.1 Formal solution space — reproduced, **HOLDS** (see §2 above).

### 6.2 Gevrey claim F — **BROKEN AS STATED; the correction makes it much stronger**

`scratch/ref_entire_6*.py`, `ref_entire_10.py` (exact rationals to n = 204).

First, I reproduce the file's table **exactly**: for the `c_5=1` solution `s_100 = 0.3151738`,
for `c_3=1` `s_200 = 0.3167302`, `(1/π − s_n)n = 0.31594` at `n=200` — digit-for-digit the file's
row. So §6.2's computation is right.

But the file's diagnostic `s_n` is a needlessly weak probe, and the conclusion it is used to state,

> line 288: `|c_n| ≍ n! π^{−n}`  (Gevrey-1, radius of convergence 0)

is **false as an `≍` statement**. Normalising directly instead:

| free data | `\|c_n\| π^n · n / n!` at n = 60, 100, 140, 200 |
|---|---|
| `c₃=1`        | 25.5250987297 (all four, 12 digits) |
| `c₅=1`        | 16.0549906347 (all four) |
| `c₃=1, c₅=−1` | 41.5800893644 (= 25.5250987297 + 16.0549906347, exactly) |
| `c₇=1`        | 5.3420514261 (all four) |

i.e. `|c_n| = A · n! · π^{−n} / n · (1 + o(1))` with the `o(1)` already below `10⁻¹²` **at n = 60**,
and `A` a *linear functional of the free data*. So `|c_n|/(n!π^{−n}) → 0` like `1/n`: the boxed
claim should read

> `|c_n| ≍ n! π^{−n} / n`,  equivalently `|c_n|^{1/n}/n → 1/(eπ) = 0.117099…`

(my data: `|c_n|^{1/n}/n = 0.119294` at n=100, `0.117987` at n=200 — converging to `1/(eπ)`).
The Gevrey-1 / radius-0 conclusion is unaffected; only the power of `n` is wrong. And the evidence
is far stronger than "constant to 1% over a factor 5 in n": it is 12 digits stable from n = 60.
**Recommendation: replace the `s_n` table by the direct normalisation.**

Signed data show the leading coefficient alternates with period 4 in `n`
(`+` for `n ≡ 0`, `−` for `n ≡ 2` mod 4), i.e. the Borel singularities are at **`±iπ`**, not on the
real axis — worth stating, since the file only says "nearest singularity at distance π".

### 6.2b A falsification test the file says has not been done — **I ran it, and it does not fail**

`scratch/ref_entire_11.py`, `ref_entire_13.py`. Because `A` is linear in the free data, it can be
**cancelled**. Choosing the free odd coefficients to annihilate the top `p` levels:

| levels killed | free data used | resulting Borel radius |
|---|---|---|
| 0 | `c₃=1` | `1.000 π` |
| 1 | `c₃=1, c₅=1.5899` | `3.000 π` |
| 2 | `c₃=1, c₅=2.9636, c₇=4.1286` | `5.000 π` |
| 3 | `c₃=1, c₅=1.6941, c₇=0.1596, c₉=−0.8732` | `7.000 π` |

(measured as the geometric decay rate of `|c_n|π^n n/n!` over `n = 60 … 180`; the ratios come out
as `(2p+1)` to 4 significant figures). So the Borel singularities sit at `±(2j+1)iπ`, and each
additional free odd coefficient — with **O(1)** magnitude, not blowing up — pushes the nearest
singularity out by `2π`. This is precisely the mechanism by which a non-generic entire solution
could exist, and it means §6.2's sentence "*strong* evidence that a generic free-parameter choice
never gives an entire function" is doing less work than it appears: the *generic* choice is
irrelevant, and the tuned choices behave well as far as I pushed them. The file's own caveat
("not a proof, because the free parameters are infinitely many") is exactly right and should be
promoted from a caveat to the headline of §6.2. This does **not** contradict Theorem C, which is a
proof and stands.

### 6.3 Lemma 6.1 and the descent kernel — criterion **HOLDS**, table **REPRODUCED**,
### but "decreases in M throughout" is **BROKEN**

**Lemma 6.1 is genuinely proved,** and its label ("criterion PROVED, limit NUMERICAL") is correct.
The downward induction is well-founded: `E_k` gives `c_{k+1}` from `c_{k+2},…,c_{2k}`; for `k=M−1`
those are `c_{M+1},…,c_{2M−2}`, all inside the window, and each later step only needs indices
already produced. The Cauchy estimate `|c_n| ≤ C_ε(τ+ε)^n/n!` with `C_ε` independent of `M` is
correct, so `Λ_j(M,·) → 0 ⇒ c_j = 0`. No overstatement.

I reimplemented the descent independently (`scratch/ref_entire_7.py`, `ref_entire_8.py`, exact
fixed-point big-integer arithmetic, `P = 900–3000` fractional bits; `P=900` vs `P=2400` agree to
all printed digits at `M=300`). Results **match the file exactly**:

| M | τ=4 | τ=6 | τ=2π | τ=6.6 | τ=7 |
|---|---|---|---|---|---|
| 100 (mine) | 0.679049 | 1.036388 | 1.087857 | 1.145693 | 1.219099 |
| 100 (file)  | 0.679049 | 1.03639 | 1.08786 | 1.14569 | 1.21910 |
| 300 (mine) | 0.650728 | 0.981688 | 1.028836 | 1.081667 | — |
| 360 (mine) | 0.645715 | 0.973273 | 1.019999 | 1.072373 | — |
| 360 (file)  | 0.645715 | 0.973273 | 1.02000 | 1.07237 | — |

`Λ₂ ≡ 0` exactly at every `M` — confirmed.

**The break.** Line ~312: "*`f_3(M,τ)` decreases in `M` throughout*." My fixed-point implementation
is ~200× faster than the file's (`M=500` in 39 s versus the file's "~1 h" for `M=360`), so I could
fill in the gaps. At `τ = 2π`:

| M | 340 | 360 | 380 | 400 | 420 | 440 | 460 | 480 | 500 | 600 |
|---|---|---|---|---|---|---|---|---|---|---|
| f₃ | 1.021858 | **1.019999** | **1.020996** | **1.021083** | 1.020652 | 1.019962 | 1.019132 | 1.018212 | 1.017213 | 1.012348 |

`f_3` **increases** from `M=360` to `M=400` (verified at `P=3000`, so not a precision artefact).
The sequence carries a small oscillation (amplitude ~10⁻³) on top of the decreasing trend, and the
file's grid `{100,140,180,240,300,360}` happens to miss it. This also explains the anomalous
`(300,360)` extrapolation `0.976` that the file itself flags as inconsistent — `M=360` sits at a
local minimum.

**The good news for claim G.** With the extra data the `1/M` extrapolation of `f_3(∞,τ)` is
*tighter* than the file's ±3 %:
`τ=6`: `(400,500) → 0.9570` vs `6/2π = 0.95493`;
`τ=6.6`: `(400,500) → 1.0518` vs `6.6/2π = 1.05042`;
`τ=2π`: `(400,500) → 1.0017`, `(500,600) → 0.9880`, `(300,400) → 0.9978`.
So `f_j(∞,τ) = τ/2π` is well supported (≈0.5 % at τ=6, 6.6), and the `2π` threshold survives.
Also confirmed: `f_j` at `M=140`, `τ=2π` for `j = 3,4,5,8,12` is `1.0565, 1.0596, 1.0640, 1.0583,
1.0389` — agreement to **2** significant figures, not 3.

---

## 7. Label audit

| Row / statement | Label in file | Referee verdict |
|---|---|---|
| A — Taylor system, `(Δ^k d)(k)=(−1)^k d_k`, free data | **[PROVED]** | correct; re-derived independently to `k=20` |
| B — only polynomial solution is `Ax` | **[PROVED]** | correct |
| C — type `< τ*` ⇒ `Ax` | **[PROVED]** | correct; add one sentence for `M<∞` |
| D — `O(\|x\|)` on ℝ; `Φ∘β` holomorphic at `∞` | **[PROVED]** | correct |
| E — `spec L_q = {0,2}`, eigenvalue-1 eigenspace `{0}` | **[PROVED]** | correct **after** the analytic-continuation fix (§4.2) |
| F — `\|c_n\| ≍ n! π^{−n}` | **[NUMERICAL]** | label right, **statement wrong**: `≍ n!π^{−n}/n` |
| G — descent threshold `τ_c ≈ 2π` | **[NUMERICAL]** | label right; supporting monotonicity claim false; extrapolation now tighter |
| H — order 1 type `≥ τ*`, order `>1` | **[OPEN]** | correct |
| Lemma 6.1 | "criterion PROVED, limit NUMERICAL" | correct; per-step gain claim **not** overstated |
| §7 (R1)/(R2)/(R3) | **[OPEN]** | correct; (R2)'s trig-convexity step is sound (arcs of length π/2 < π, endpoints ≤ 0) |

**No numerical fact is described as proved.** The labelling discipline in this file is good. The
two label-adjacent nits are (a) §3 Remark 2 and the closing line of §6.3 state "the true per-step
gain is `τ/2π`" as fact — it is [NUMERICAL] G and should say so at both points; (b) §1's
"*Verification*" and §3's "*both verified exactly for `1≤m≤k≤119`*" attach numerics to statements
that are already proved inline, which can read as if the numerics were load-bearing. They are not:
(I1) is proved by the displayed product formula.

---

## 8. Must-fix list

1. **[Theorem E, line ~207] Insert the analytic-continuation sentence.** The identity
   `2G(y) = D((1+y)/2)` is hypothesised near `y=0`; the Taylor extraction happens at `y=−1`.
   Justify with: `G` holomorphic on `|y|<ρ'²` (`ρ'²>5.82`), `y↦D((1+y)/2)` holomorphic on
   `|y+1|<2ρ`, both contain the connected set `[−1,0]`, identity theorem. **Without this the
   proof of Theorem E has a hole.** (The theorem is still true.)
2. **[§6.2, line 288] Fix the boxed Gevrey statement** to `|c_n| ≍ n!π^{−n}/n`, and replace the
   `s_n` table with the direct normalisation `|c_n|π^n n/n!` (12 digits stable from n=60,
   constants 25.5250987297 / 16.0549906347 / 5.3420514261 for `c₃/c₅/c₇ = 1`). Note that the
   file's own second row `≈0.317` is converging to `1/π = 0.31831`, which *is* the missing `1/n`.
3. **[§6.3, line ~312] Delete or correct "`f_3(M,τ)` decreases in `M` throughout".** It is false:
   `f_3(2π, M) = 1.019999, 1.020996, 1.021083` at `M = 360, 380, 400`. Recommend replacing the
   `(300,360)` extrapolation row with `(400,500)` / `(500,600)`, which give `1.0017` / `0.9880`
   at `τ=2π` and `0.9570` / — at `τ=6` (vs `6/2π = 0.95493`).
4. **[§3, line 100] One sentence for `M<∞`:** "since `limsup_n (n!|c_n|)^{1/n} = σ` for entire
   `Φ` of exponential type `σ`, and `τ>σ`."
5. **[§5, "Verification"] Soften the transfer-operator numerics.** The matrix is triangular by
   construction for *every* `R`, so `spec = {2,0,…,0}` is a tautology of the basis; it holds even
   at `R = 1.15 < (1+√2)/2` where the hypothesis fails. State it as a bookkeeping check, or cite an
   independent discretization (an FFT-collocation build gives `min|λ−1| ≈ 1` at `R=1.25, 2.0`).
6. **[§6.3, line ~316] Fix the garbled sentence** "`f_j(M,τ)` is the same to 3 digits to 2–3
   significant digits" and weaken "3 digits" to **2** significant figures (`j=12` differs from
   `j=3` by 1.6 % at `M=140`).
7. **[§7 (R2)] Cosmetic:** "Proposition D.1/D.2" → "Proposition D(1)/D(2)"; and
   "`h(0)=h(π)=0`" → "`h(0), h(π) ≤ 0`".
8. **[§6.2, recommended addition]** Record the cancellation experiment of §6.2b above: the Borel
   singularities are at `±(2j+1)iπ`, and `p` tuned free odd coefficients (all `O(1)`) push the
   nearest one to `(2p+1)π`. This is the falsification test the file says has not been carried out;
   it does not produce a counterexample, but it shows the §6.2 evidence bears only on *generic*
   data, and it is the concrete shape any counterexample would have.

---

## 9. Overall verdict

**Theorem C can be cited as PROVED**, subject to must-fix item 4 (a one-sentence citation of the
type↔coefficient dictionary, which is standard). I re-derived the recursion `(E_k)` from the
functional equation independently and it matches exactly for `k = 1…20`; I re-derived (3.2), (I1),
(I2) and `θ_k(τ)` and they are correct; I verified `τ*`, the crude constant `0.7626885609`, and the
quoted `K₀` values exactly. The argument is **not** circular — the exponential-type hypothesis is
used exactly once, to know that the weighted supremum `S` is finite before cancelling `S ≤ θS`, and
the recursion's "wrong direction" (low index from high) is precisely what makes a supremum-based
Gronwall legitimate rather than a problem. The constant `τ*` is genuinely what the majorant
produces and the file is candid that it is not sharp.

**Theorem E can be cited as PROVED only after must-fix item 1.** As written, the single step that
carries the whole proof — evaluating the coefficient identity at `t=0`, i.e. `y=−1` — is performed
outside the region where the hypothesis places the functional equation. The gap is fillable in one
line and the theorem is true; but a referee reading only the file cannot verify it, and I would not
sign off on the current text. Everything else in §5 (the identity (5.1), the closed form (5.2), the
threshold `ρ>1+√2`, the compactness geometry, the degree argument, the `λ≠0` extension, the
consistency of `spec = {0,2}` with compactness, and the change of variables against
`characterization.md` Prop. 1(4)) I checked and it is correct.

Of the secondary claims: A, B, D and Lemma 6.1 hold as stated; the truncated-system rank is
`⌈N/2⌉` for every `N ≤ 30` as claimed; claim F is correctly *labelled* but wrong by a factor `n`
(and the corrected version is dramatically better supported than the file's own version); claim G's
`2π` survives and is in fact better supported by my extended data, but the monotonicity assertion
used to argue for it is false. Nothing in the file is dishonestly labelled — no numerical fact is
presented as proved — and the "still open in general" framing of the header is accurate.
