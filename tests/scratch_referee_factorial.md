# Adversarial referee report — `theorems/deformed_factorial.md`

Referee pass, 2026-08-25. Scratch working notes; verdicts consolidated in the final message.
Python: `/home/ethos/Math/operator_theory/.venv/bin/python tests/scratch_referee_factorial.py`.

## Item 1 — Definitions, normalization, domains

- `Φ_q:(0,∞)→ℝ` bijection (Lemma 0.1): `Φ_q'=(1-q)+q/x>0`, limits `∓∞`. **OK.**
  Inverse `Φ_q^{-1}(s)=W(αe^{s/q})/α`: from `s=(1-q)x+q ln x` ⟹ `e^{s/q}=x e^{αx}` ⟹
  `αe^{s/q}=(αx)e^{αx}`, principal branch since `αx>0`. **OK.**
- `𝔉_q(x)=Φ_q^{-1}[G_q(x)]` needs only `Γ(x+1)>0`, i.e. `x>-1`. `Φ_q^{-1}` is onto `(0,∞)`,
  so `𝔉_q>0` on `(-1,∞)` automatically. **CONFIRMED.**
- (R) `𝔉(x+1)=A_q(𝔉(x),x+1)` for `x>-1`: `A_q(a,b)` requires `a,b>0`; here `a=𝔉(x)>0` and
  `b=x+1>0` exactly on `x>-1`. Hypotheses of `A_q` are met on the whole stated range.
  **CONFIRMED.**
- Def 0.3 shift: `f(x):=Φ_q(𝔉(x-1))` on `(0,∞)`; `f_q(x)=G_q(x-1)=(1-q)x(x-1)/2+q lnΓ(x)`,
  consistent with `T(x-1)=x(x-1)/2`, `Γ((x-1)+1)=Γ(x)`. **OK.**
- `𝔉(0)=e_q ⟺ f(1)=Φ_q(𝔉(0))=Φ_q(e_q)=0`. **CONFIRMED.**
- Lemma 1.1 transport: `f(x+2)=Φ_q(𝔉(x+1))=Φ_q(𝔉(x))+Φ_q(x+1)=f(x+1)+Φ_q(x+1)`; as `x`
  ranges over `(-1,∞)`, `y=x+1` ranges over `(0,∞)`, giving `Δf=Φ_q` on `(0,∞)` and
  conversely. Regularity transfer by real-analytic diffeomorphism. **CONFIRMED.**
- **MINOR (notation).** Theorem F and Prop. G(3)–(4) speak of `Φ_q∘𝔉` on `(-1,∞)` while the
  axiom table (Def. 0.5) is stated for `f=Φ_q∘𝔉(·-1)` on `(0,∞)`. The two differ by a unit
  shift; harmless for *eventual* convexity, and (C_1) "convex on `(0,∞)`" matches "`Φ_q∘𝔉`
  convex on `(-1,∞)`" exactly. But the file never says so. One sentence in §0 fixes it.

## Item 6 — Prop. 1.3 (sandwich) and Prop. 1.4 (rank-invariant set)

- Relation (E) `(1-q)(y-T)+q(ln y-lnΓ(x+1))=0` is just `Φ_q(y)=G_q(x)` rearranged;
  it is affine in `q` at fixed `(x,y)`. **OK.**
- Prop. 1.3 proof: sign argument needs only `y>0`, `Γ(x+1)>0`, `1-q>0`, `q>0`. It does
  **not** need `T>0`, so it is valid on all of `(-1,∞)` including where `T≤0`.
  Equality case handled correctly (one term vanishes, the other is strictly signed).
  **CONFIRMED.**
- Prop. 1.4 (⇐): `T=Γ=:c>0` ⟹ `y=c` solves (E); `Φ_q` injective ⟹ unique. **OK.**
- Prop. 1.4 (⇒): rewriting (E) as `(y-T)+q[(ln y-lnΓ)-(y-T)]=0`, affine in `q`, vanishing on
  an interval ⟹ both coefficients vanish ⟹ `y=T` and `ln y=lnΓ`. **CONFIRMED.**
  Domain: this direction never uses `ln T`, so it is legitimate on `(-1,∞)`; the exclusion of
  `(-1,0]` via `T≤0<y` is correct.
- `φ(x)=lnΓ(x+1)-ln x-ln(x+1)+ln2 = lnΓ(x+1)-ln T(x)` needs `x>0` — and the file does state
  `(0,∞)`. `φ''=ψ'(x+1)+x^{-2}+(x+1)^{-2}>0`: each term computed correctly
  (`d²/dx²[-ln x]=+1/x²`, `d²/dx²[-ln(x+1)]=+1/(x+1)²`). **CONFIRMED.**
  Strict convexity ⟹ ≤2 zeros; `φ(1)=φ(3)=0` ⟹ exactly `{1,3}`, `φ<0` on `(1,3)`, `φ>0` on
  `(0,1)∪(3,∞)`. **CONFIRMED.** (Numerics below, group R6.)

## Item 7 — Fork lemmas §7

- Prop. 7.1: `B_q=M_q ⟺ Φ_q(a)Φ_q(b)=bΦ_q(a) ⟺ Φ_q(a)(Φ_q(b)-b)=0`. `Φ_q(b)=b ⟺
  q(ln b-b)=0 ⟺ ln b=b` (uses `q>0`), impossible since `min_{b>0}(b-ln b)=1`. So the
  agreement set is exactly `{e_q}×(0,∞)`, value `e_q`. The file says exactly this,
  including that `b=1` is *not* an exception. **CONFIRMED.**
  `q=0` case (`B_0=M_0=·`) and `q>0` separation at `a=1` (`Φ_q(1)=1-q≠0`). **OK.**
- Prop. 7.2: `Φ(M(M(a,b),c))=cbΦ(a)`; `Φ(M(a,M(b,c)))=M(b,c)Φ(a)=Φ^{-1}(cΦ(b))Φ(a)`.
  Injectivity ⟹ `Φ` has at most one zero ⟹ some `a` with `Φ(a)≠0`; divide ⟹
  `Φ^{-1}(cΦ(b))=cb` ⟹ `Φ(bc)=cΦ(b)` ⟹ (`b=1`) `Φ=Φ(1)·id`. **CONFIRMED.**
  Domain handling is correct: the standing hypothesis "`bΦ(a)∈I` throughout" is exactly what
  makes `Φ^{-1}(cΦ(b))` legal, and applying `Φ` to `Φ^{-1}(cΦ(b))=cb` is legal because
  `cb∈(0,∞)=dom Φ`.
  **MINOR:** `k=Φ(1)≠0` is asserted; it follows from injectivity + `Φ(c)=cΦ(1)` (if
  `Φ(1)=0` then `Φ≡0`). One clause.
- Prop. 7.4: transport of the term test through the homeomorphism `Φ_q`. **CONFIRMED**, and
  the file itself says it "has no content beyond a change of variables". Honest.

## Item 2 — Theorem F and the Marichal–Zenaïdi citation

**Transcription check.** `arXiv:2207.12694` (ar5iv HTML) Theorem 1.4 was retrieved and reads:
integer `p≥0`; `g:ℝ₊→ℝ` such that **`n ↦ Δ^p g(n)` converges to zero** (a *sequence*
hypothesis, exactly as the file states — not `Δ^p g(x)→0` for real `x`); `f:ℝ₊→ℝ`
**eventually `p`-convex OR eventually `p`-concave** with `Δf=g`; conclusion "f is uniquely
determined (up to an additive constant) by g through `f(x)=f(1)+lim_n f_n^p[g](x)`, `x>0`,
and the convergence is uniform on any bounded subset of `ℝ₊`", with
`f_n^p[g](x)=Σ_{k=1}^{n-1}g(k) − Σ_{k=0}^{n-1}g(x+k) + Σ_{j=1}^p C(x,j) Δ^{j-1}g(n)`.
The file's formula, hypotheses and conclusion **all match**. No regularity on `f`. **CONFIRMED.**
- **MINOR (labelling).** The block is introduced as "Verbatim:" but is lightly re-ordered:
  "uniformly on bounded subsets" is moved inline and the source's "`, x>0,`" is dropped. Either
  reproduce the sentence exactly or drop the word "Verbatim".

**Hypothesis-by-hypothesis (the §3.2 table).**
- `g=Φ_q:(0,∞)→ℝ`, finite. **OK.**
- `Δ²Φ_q(n)=q ln(1−(n+1)^{-2})→0`, `|·|≤q/(n(n+2))≤q/n²`: `Δ²Φ_q(x)=q ln(x(x+2)/(x+1)²)`
  (the linear part telescopes away), and `|ln(1−t)|≤t/(1−t)` at `t=(n+1)^{-2}` gives exactly
  `q/((n+1)²−1)=q/(n(n+2))`. **CONFIRMED.**
- `f=Φ_q∘𝔉(·−1):ℝ₊→ℝ` real-valued because `Φ_q` is **onto** `ℝ` — correctly noted; this is
  where `Φ_q`'s surjectivity (not just injectivity) is used. `Δf=Φ_q` by Lemma 1.1. **OK.**
- Existence: `f_q` with `Δf_q=Φ_q`, `f_q(1)=q lnΓ(1)=0`. **OK.**
- `f_q'''=qψ''<0` ⟹ globally 2-concave (Def. 0.4, `u∈C^{p+1}` ⟹ `p`-convex iff `u^{(p+1)}≥0`).
  **CONFIRMED**; also `f_q''=(1-q)+qψ'>0` strictly convex. **CONFIRMED.**
- Subtraction argument: Thm 1.4 applied to both `f` and `f_q` gives the same limit, so
  `f−f_q ≡ f(1)−f_q(1) = 0`. **Logically clean.** Note the argument needs Thm 1.4 to apply to
  `f_q` as well, which it does (2-concave). **CONFIRMED.**
- Deformed Gauss limit: `j=1` term `x Φ_q(n)`, `j=2` term `x(x−1)/2·ΔΦ_q(n)`. Transcription
  of `C(x,1)`, `C(x,2)` correct. **Verified numerically** (group R2: `|f²_4000[Φ_q](x)−f_q(x)|
  ≲ 2.5e−7` for `q∈{0.1,0.25,0.5,0.9}`, `x∈{0.7,2.5,4.1}`, decreasing in `n`). **CONFIRMED.**
- Remark 3.4: `f¹_n−f²_n = −C(x,2)Δg(n) → −(1-q)x(x−1)/2`, so `lim f¹_n = q lnΓ(x)`, which
  solves `Δu=q ln x ≠ Φ_q`. **Verified numerically** (R2, second column). **CONFIRMED.**
- **UNCLEAR (low risk).** Lemma 2.2(3) invokes "[MZ-tutorial] Theorem 1.6 (`g` 2-convex ⟹ `f`
  2-concave)" as a *sign rule*. The retrieved summary of Thm 1.6 describes it as an
  **existence** statement (`g` eventually `p`-convex/concave + the asymptotic condition ⟹ a
  unique eventually `p`-convex/concave solution), and I could not confirm the parenthetical
  flip verbatim. The flip is consistent with the two reference cases (`g=ln` 1-concave /
  `lnΓ` 1-convex; `g=Φ_q` 2-convex / `f_q` 2-concave) and nothing in the file depends on it —
  `f_q'''<0` is computed directly. Either verify the parenthetical or soften it to
  "consistent with".

**Verdict Theorem F: CONFIRMED** (modulo the CITED engine, which transcribes correctly).

## Item 3 — Proposition G

- `p_ε=ε(cos2πx−1)` is 1-periodic, vanishes at every integer, `p_ε(1)=0`. **OK**, so (R), (N)
  and the integer data are untouched. **CONFIRMED.**
- (3) `F''=(1-q)+qψ'(x)−4π²ε cos2πx > (1-q)−4π²ε > 0` for `ε<(1-q)/4π²`, using `ψ'>0`.
  **CONFIRMED** — the stated window is *sufficient*.
  **Sharpness, checked numerically (R3).** The admissible set is in fact the **closed**
  window `0<ε≤(1-q)/4π²`: at `ε=(1-q)/4π²` one still has `F''=(1-q)(1−cos2πx)+qψ'(x)>0`
  everywhere (min over `(0,50)` = `+2.51e−4` at `q=1/2`), while for `ε=1.001·(1-q)/4π²`,
  `F''(2000)<0`. So `4π²` is the exact threshold constant for this profile and the endpoint
  is admissible. The file's strict `<` is safe; "sharp" is fair but the endpoint case should
  be acknowledged in one clause (Remark G.2 currently only hedges "optimal for the profile
  `cos2πx` only").
- (4) The proof shows `F'>0` on `[2,∞)`; the statement says "`Φ_q∘𝔉_ε` strictly increasing on
  `[1,∞)`", which in `𝔉`-coordinates *is* `F'>0` on `[2,∞)`. **Consistent** — the unit shift
  saves it. (Note `f_q'(1)=(1-q)/2−qγ<0` for `q>1/(1+2γ)≈0.4641`, so a statement about `F` on
  `[1,∞)` would have been **false**; the file is right only because of the shift. Worth one
  clarifying word, see the Item-1 MINOR.)
- (5) `p_ε(3/2)=−2ε≠0`, `Φ_q^{-1}` injective. **OK.**
- **(6) FLAWED (small, repairable in one clause).** The proof asserts
  `F'''(T+1/4) > 0 > F'''(T+3/4)`, using `sin(2π(T+1/4))=1` and `sin(2π(T+3/4))=−1`. That
  holds **only when `T∈ℤ`**; for general real `T`, `sin(2π(T+1/4))=cos(2πT)`, which can be
  `0` or negative. Numerically (group R7, `q=1/4`, `ε=(1-q)/8π²`, `T_min=1.3257`):
  `T=20`: `F'''(T+1/4)=+2.36`, `F'''(T+3/4)=−2.36` — claim holds;
  `T=20.5`: `F'''(T+1/4)=−2.36`, `F'''(T+3/4)=+2.36` — **claim as literally written fails**;
  `T=20.75`: both values are `−5.9e−4` and `−5.7e−4` — **both negative**;
  `T=1.339`: `−1.43` and `+1.16` — order reversed.
  In every one of those cases the *conclusion* (a sign change somewhere in `[T,T+1]`) is still
  true. **Fix:** `[T,T+1]` is a full period of `sin2πx`, so it contains points `x_±` with
  `sin2πx_± = ±1`; there `F'''(x_+) = −δ(x_+)+8π³ε > 0` (since `δ(x_+) ≤ δ(T) < 8π³ε`) and
  `F'''(x_−) = −δ(x_−)−8π³ε < 0`. Replace the two evaluation points by `x_±`. Claim (6) is
  then **CONFIRMED**.
- Corollary G.1 ("`p=0` fails"): the *statement* is that the impostor also satisfies (C₀)
  (eventually nondecreasing) while differing from `𝔉_q`, so (C₀) does not select. Proof =
  G(4). **CONFIRMED.** (Independently, MZ's `p=0` *hypothesis* also fails, since
  `Δ⁰Φ_q(n)=Φ_q(n)→∞`; the file makes this point in Lemma 2.1(3).)
- Remark G.2 numeric: `q=0.4`, `ε=(1-q)/8π²` ⟹ `min_{(0,100)}F'' = 0.304020`. **CONFIRMED.**

## Item 4 — Proposition H, H.3, H.4

- Lemma 5.1 (periodic defect, `C^k` extension to `ℝ`, `p(1)=0`). **CONFIRMED.**
- H(a): `f'''≥0` on `J`, `|J|>1` ⟹ pick `[c,c+1]⊆J` ⟹ `p'''=f'''+δ ≥ δ > 0` ⟹
  `p''(c+1)−p''(c)=∫p'''>0`, contradicting 1-periodicity of `p''`. **CONFIRMED.**
  (The referee's proposed "`p'''` mean-zero ⟹ `p'''≡0`" route is not needed; the file's
  argument is shorter and equally rigorous.)
- H(b): `p'''≤δ≤δ(T)=:d` on `[T,T+1]`, `∫_T^{T+1}p'''=0` by periodicity. Both one-sided
  estimates are correct, including the split `∫_T^x+∫_y^{T+1}=−∫_x^y` with
  `(x−T)+(T+1−y)=1−(y−x)≤1`. Hence `osc_{[T,T+1]}p''≤d`, extended to `ℝ` by periodicity
  (`[T,T+1]` is a full period). `d=δ(T)≤q/(T−1)²` for `T>1` from Lemma 2.2(4).
  **CONFIRMED.** Lemma 2.2(4)'s two integral comparisons `Σ(x+n)^{-3} ≥ ∫_x^∞ t^{-3}` and
  (for `x>1`) `≤ ∫_{x-1}^∞ t^{-3}` are correct and verified numerically (R5).
- H(c): eventual 2-convexity excluded by (a); eventual 2-concavity + `T→∞` ⟹ `osc p''=0` ⟹
  `p''≡c`; `c=∫_0^1 p''=p'(1)−p'(0)=0`; `p` affine + 1-periodic ⟹ constant; `p(1)=0` ⟹
  `p≡0`. **CONFIRMED.**
- H.3(a'): `f_q''` **strictly** decreasing (Lemma 2.2(5): exact decrement `q/T²`), so `f''`
  nondecreasing on `[c,c+1]` forces `p''` strictly increasing there, contradicting
  `p''(c)=p''(c+1)`. This is genuinely sharper than H(a) (closed length-1 intervals included)
  and needs only `C²`. **CONFIRMED.**
- H.3(b'): both chains verified, including the use of `p''(T)=p''(T+1)` and the monotonicity
  of `f_q''` at both ends; constant `f_q''(T)−f_q''(T+1)=q(ψ'(T)−ψ'(T+1))=q/T²` is **exact**
  (R5: `dec − q/T² < 5e−41` at every `T` tested). **CONFIRMED.**
- H.4: `ε_T=q/(8π³(T+1)²)`; on `[T,T+1]`, `δ(x) ≥ q/x² ≥ q/(T+1)² = 8π³ε_T`, hence
  `f'''(x) = −δ(x)+8π³ε_T sin2πx ≤ 0`. **CONFIRMED numerically** (R5:
  `max_{[T,T+1]} f''' < 0` at `q∈{0.25,0.9}`, `T∈{0.5,1,2.3,10,100}`; e.g. `q=0.25,T=10`:
  `max f''' = −5.55e−4`). `osc_ℝ p'' = 8π²ε_T = q/(π(T+1)²)` **exact** (R5 matches to
  displayed precision). Sharpness ratio `(q/T²)/(q/π(T+1)²) = π(T+1)²/T² → π`. **CONFIRMED.**
  Note `T>0` suffices for H.4 (only `δ≥q/x²` is used), whereas H(b) needs `T>1`; the file is
  consistent about this.
- Remark H.1 ("only the concave branch is realized; (C₂) may be replaced by (S)") — correct,
  and correctly restricted to `C³`. **CONFIRMED.**
- Remark H.5's contrast with `wobble_selection.md` Thm A(1) is accurate: there the particular
  solution is `Φ`-affine (`F_a(b)=bΦ(a)`), so a periodic defect convex on one interval of
  length `>1` is already forced to vanish; here `f_q''` decreases at the exact rate `q/T²`
  per period, and H.4 shows that rate is what defeats any single bounded window.
  **CONFIRMED** against `theorems/wobble_selection.md` §1 Theorem A(1)–(3).

## Item 5 — Theorem S (deformed Stirling)

- Binet normalization: the file uses `lnΓ(x+1)=(x+1/2)ln x − x + ½ln2π + μ(x)` with
  `0<μ(x)<1/(12x)`. That is Binet **for `Γ(x)`** shifted by `lnΓ(x+1)=ln x+lnΓ(x)`, so the
  remainder is `μ(x)` (argument `x`, not `x+1`) — correctly done, and the bound `0<μ<1/12x`
  is the standard one for `Γ(x)`, `x>0`. **CONFIRMED** (R4 checks `0<μ(x)<1/(12x)` at every
  tested `x`).
- (1) Exact form: from `Φ_q(y)=G_q(x)`, `y=T(x)+κ[lnΓ(x+1)−ln y]`; substituting Binet and
  `ln y = 2ln x − ln2 + L`, and `½ln2π+ln2 = ½ln8π`, gives `y = 𝔖_q(x)+κ(μ−L)`, i.e.
  `R=κ[μ(x)−ln(2𝔉_q(x)/x²)]`. **CONFIRMED** — R4 reports `|R − κ(μ−L)| ≤ 4e−33` at all
  `(q,x)` tested (pure round-off at 40 dps).
- (2) Two-sided bound, `x≥3`. Upper: needs `y≥T(x)`, which comes from Prop. 1.4
  (`Γ(x+1)≥T(x)` on `[3,∞)`) + Prop. 1.3 — correctly cited; then `u=2y/x²−1 ≥ 1/x`,
  `L≥ln(1+1/x)≥1/x−1/2x²`, `μ<1/12x`. Lower: `ln y ≥ ln T ≥ 2ln x−ln2`, the auxiliary
  inequality `−(3/2)ln x − x + ½ln8π + 1/(12x) < 0` for `x≥3` (at `x=3` its value is
  `−3.01`), `u ≤ (1+2κ ln x)/x`, `L≤u`, `μ>0`. Every step checks out.
  **CONFIRMED numerically:** the bound `lo ≤ R ≤ hi < 0` holds at
  `x ∈ {3,10,20,100,200,1000,2000,20000}` for `q ∈ {0.1,0.25,0.5,0.9}` — 32/32.
  Tightest case is the *upper* bound at `x=3`, `q=0.1`: `R=−2.8889e−2` vs `hi=−2.7778e−2`
  (only ~4% slack), so `x≥3` is close to the edge of validity — worth a remark, but correct.
- (3) Asymptotics: re-derived independently.
  `u = (1−2κ)/x + 2κ ln x/x + O(ln x/x²)`, `L=u+O(ln²x/x²)`, `μ=1/12x+O(x^{-3})` give
  `R = −2κ²ln x/x − κ(11/12−2κ)/x + O(ln²x/x²)`. **CONFIRMED**, and numerically: at `q=1/4`
  (`κ=1/3`) the file's quoted values `R=−3.39e−2, −6.21e−3, −8.84e−4, −1.142e−4` at
  `x=20,200,2000,20000` reproduce **exactly** (`−3.386381e−2, −6.207584e−3, −8.844558e−4,
  −1.141780e−4`), and the (3)-predictions `−3.75e−2, −6.30e−3, −8.86e−4, −1.142e−4`
  reproduce as `−3.7453e−2, −6.3037e−3, −8.8621e−4, −1.1421e−4`. **All quoted numerics are
  accurate.**
- (4) Non-uniformity in `q`: honest and correct (at `q=0.9`, `κ=9`, `R(3)=−2.34`, and the
  `O(·)` terms swamp the leading ones until `x` is large — the (3)-prediction at `x=3` is
  `−8.08` vs true `−2.34`). Worth one sentence saying at which `x` (3) becomes useful.

## Item 8 — Labels, honesty, citations, tests

- `tests/test_deformed_factorial.py` **re-run: 15/15 groups pass** (mpmath 30 dps). Group
  labels match the propositions they claim to cover. Header's "15 groups, all passing" is
  accurate.
- Header novelty statement vs `research/prior_art_round2.md` §A.3: matches on all three
  points — architecture = Suyari/Niven–Suyari; phenomenon "order 1 fails / order 2 selects"
  = Moak 1980 + MZ Rem. 10.3; object (`𝔉_q`, `Φ_q`, triangular↔factorial) = not found.
  Nothing in the file claims the order-2 phenomenon as new; §8's "What is *not* claimed"
  repeats it. **This is exemplary and should be preserved verbatim.**
- **MUST-FIX (honesty, no math impact).** Remark G.3 is tagged **[CITED]**, whose legend
  reads "reduced to a named, **verified** external theorem, **quoted verbatim**". The MZ
  Remark 10.3 half *is* quoted verbatim; the **Moak 1980 half is not**: it is stated flatly
  ("Moak proved that log-convexity … no longer forces `f=Γ_q`, and that `D³ln f≤0` (or
  `D²ln f≥ln q`) restores uniqueness"), while `prior_art_round2.md` explicitly records
  "*publisher/secondary summary; full text not retrieved — **verify before submission***".
  The file must carry that caveat or downgrade the tag.
- **MINOR (dangling cross-reference).** "see §9.5" (header) and "the architecture is Suyari's
  (§9.5)" (§8) point at a subsection that does not exist — §9 is a flat numbered list 1–5.
  Write "§9 item 5".
- **MINOR.** Remark 3.2 calls `f_q` "literally their convex combination" of the two
  catalogued examples; the coefficients are `(1−q)/2` and `q`, which sum to `(1+q)/2 ≠ 1`.
  It is a **linear** combination (the header already says "linear combination"). Also worth
  checking: MZ §12.7's class is `𝒦_n` with `g_n=n x^{n-1}`; for `n=2` that is `g=2x`,
  `Σg = B₂(x)−B₂(1) = x²−x`, least order `p=2` — the file's parenthetical is right.
- **MINOR (overreach).** Cor. 7.3 says `A^Φ` "is associative and commutative for **every**
  generator (Lemma 0.1)". For a generator onto a proper open interval `I⊊ℝ`
  (`wobble_selection.md` Def. 0.1 allows this), `Φ(a)+Φ(b)` need not lie in `I`, so `A^Φ` is
  not everywhere defined. Prop. 7.2 is careful about exactly this ("such that `M^Φ` is
  defined for all `a,b>0`"); Cor. 7.3 should carry the same proviso, or say "for every
  generator with `I=ℝ`".
- **MINOR (proof gap, one line).** Prop. 1.5(3) is tagged **[PROVED]** but the proof
  establishes only `ln y ≤ lnΓ(x+1)+T(x)/κ → −∞`; the asserted asymptotic
  `𝔉_q(x) ∼ Γ(x+1)e^{T(x)/κ}` is not proved. It follows in one line by bootstrapping:
  `y ≤ Γ e^{T/κ}` ⟹ `y/κ → 0` (as `T<0`) ⟹ `ln y = lnΓ + T/κ − y/κ = lnΓ + T/κ + o(1)`.
  Verified numerically to full precision (R8: `q=10⁻³`, `x=−1/2`, `𝔉_q=1.037651e−54` vs
  `Γ(1/2)e^{T/κ}=1.037651e−54`). Add the line, or tag the `∼` as [NUMERICAL].
- **MINOR.** Prop. 1.2(4)'s parenthetical ("for `q` near 1, `𝔉_q` inherits `Γ`'s interior
  minimum near `x=0.4616`") understates the situation: `G_q'` has an interior zero for
  **every** `q∈(0,1)`, only its location moves — R8 finds it at `x=−0.0538` (`q=0.4`),
  `+0.0296` (`q=0.5`), `+0.3665` (`q=0.9`), `+0.4517` (`q=0.99`). The restriction to
  `[1,∞)` is therefore necessary for all `q`, not just `q≈1`. Rephrase.
- **MINOR (window endpoint).** The header and §8 call `ε<(1−q)/4π²` "the sharp window".
  R3 shows `ε=(1−q)/4π²` is itself admissible (`F''=(1−q)(1−cos2πx)+qψ'(x)>0`), while
  `ε>(1−q)/4π²` fails for large `x`. So the exact admissible set for this profile is
  `(0,(1−q)/4π²]`. The statement as written is true (sufficient) and the threshold constant
  is right; just note the endpoint.

## Bottom line

No mathematical error that changes a conclusion. One genuinely wrong proof step
(Prop. G(6)'s evaluation points), repairable in one clause without touching the statement;
one honesty/label overreach (Remark G.3's unverified Moak half tagged [CITED]); one
one-line proof gap (Prop. 1.5(3)); the rest is cross-reference and phrasing hygiene.
Recommendation: **minor revision**.
