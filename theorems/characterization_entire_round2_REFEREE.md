# Referee report — `theorems/characterization_entire_round2.md`

*Adversarial referee pass, card `74dd10b4`, author `opus-referee-entire2`, 2026-08-26.
Verdicts: **HOLDS** / **HOLDS WITH FIX** / **BROKEN**. Line numbers are of the reviewed file.
All checks written from the statements; scripts `scratch/ref_e2_*.py`.*

## Summary table

| Item | Lines | Verdict |
|---|---|---|
| Prop 1.1 (algebraic identity, `λ(s)`, resolvent) | 39–62 | **HOLDS** |
| §1.1 surrounding prose ("source of 2π", "no fixed vector below 2π") | 64–79 | **HOLDS WITH FIX** (label: heuristic, not [PROVED]) |
| Theorem J (majorant no-go) | 88–113 | **HOLDS WITH FIX** (statement under-specified; witness verified) |
| §1.3 certified table `f_3(M,t)` | 122–137 | **HOLDS** (independently reproduced, all digits) |
| §1.3 profile constant 933 (as stated for the 8 tabulated `M`) | 142–146 | HOLDS |
| Scorecard L / §1.4 "933 for every `M ≤ 600`" | 24, 178 | **BROKEN** (counterexample `M=215`: `1012.77`) |
| "certified" for the profile column | 122–146 | **BROKEN as a word** (`float()` discards the ball radius) |
| §1.3 "below `10^{-8}` by `n−M≈25`" | 145 | **HOLDS WITH FIX** (false at the quoted `M=201`) |
| Sign alternation, period 2 | 147–149 | **HOLDS** |
| Theorem K (conditional) | 155–170 | **HOLDS** |
| θ₁ = 2.33112237041442 contraction ceiling | 76, 199 | **HOLDS** |

---

## 1. Proposition 1.1 — **HOLDS**

Verified exactly over ℚ for all `2 ≤ m < n ≤ 200` (`scratch/ref_e2_1b.py`, 0 mismatches):

* `κ_{n,m} n!/(n−1+m)! = (−1)^m C(k,m)(k−1)!/(k+m−1)!` with `k=n−1` — the proof's first step (l. 61);
* this equals round‑1 (I1) `= C(k,m)k!/(k+m)!` times exactly `(k+m)/k = 1+m/k` (l. 61–62) — confirmed;
* the boxed product form `(−1)^m/m! (1+m/k) ∏_{i=0}^{m−1}(k−i)/(k+1+i)` — confirmed.

Also confirmed (`ref_e2_1.py`, mpmath dps 40): `λ(s)=1 ⇔ e^{−s}=1 ⇔ s∈2πiℤ∖{0}` (`λ(0)=0`, so the
exclusion of 0 is right); `1−λ(s)=(1−e^{−s})/s`, poles of `s/(1−e^{−s})` exactly `2πiℤ∖{0}`;
`|λ(−u)| = g(u) = (e^u−1−u)/u`; `|λ(iθ)|² = 1 − 2sinθ/θ + (2−2cosθ)/θ²` (5 sample θ, exact match);
`θ₁ = 2.33112237041442261` root of `θ sinθ + cosθ = 1`, `|λ(iθ₁)|=1`, `|λ|<1` on `(0,θ₁)`,
`|λ|>1` on `(θ₁,2π)`; `τ* = 1.25643120862616968` (so the file's 15‑digit `…62617` is correctly
rounded), `g(τ*)=1`, `g(2π)=84.06698902` (file: 84.07); `θ₁/τ* = 1.8554` (file: "1.86×"). ✓

**Fix (definitional, must-fix-lite).** "*Consequently the limiting descent operator `T_∞` is the
shift-invariant operator with symbol `λ`*" (l. 55) uses an object that is never defined. It should
be: in the variable `a_n := n! c_n`, (1.1) reads `a_n = Σ_m κ_{n,m} n!/(n−1+m)! a_{n−1+m}`, and
`(T_∞ a)_n := Σ_{m≥2} ((−1)^m/m!) a_{n−1+m}` is genuinely constant-coefficient, with
`T_∞(s^·)_n = λ(s)s^n`. One line, and it makes "shift-invariant" a theorem rather than a slogan.
(Also: the row sum is over `m ≤ n−1` only; the missing tail is super-exponentially small, worth a
half-sentence since the proof's dominated-convergence appeal is to the infinite sum.)

## 2. §1.1 prose after the proof — **HOLDS WITH FIX (labelling)**

The section header is `[PROVED]` (l. 37) and the proposition is; the three paragraphs at l. 64–79
are not, and are not separately labelled:

* "*its coefficient kernel grows like `n!(2π)^{−n}` — precisely the profile measured in §1.3*"
  (l. 69–70). This conflates the coefficient sequence of the symbol `s/(1−e^{−s})` with the
  elimination kernel `K^{(M)}_{3,n}` of Lemma 6.1, and it is `T`, not `T_∞`, that produces the
  latter. The numerics of §1.3 support it; nothing here proves it. Mark **[HEURISTIC]**.
* "*below type `2π` there is none*" (l. 72) — true for pure exponential modes, which is all that is
  proved; as a statement about fixed vectors of `T_∞` it is exactly the [OPEN] functional-analytic
  step conceded at l. 197–198. Restrict the sentence to modes.
* "*This is the source of the constant `2π`*" (l. 64) is an interpretation. Scorecard M's
  "*is now explained*" (l. 26) is defensible only in that reading; the honest form is
  "the same constant `2π` appears independently as `dist(0,{λ=1})`", which is what l. 65–67 proves.

---

## 3. Theorem J (no-go for majorants), l. 88–113 — **HOLDS WITH FIX**

### 3.1 The logic is sound
The proof is the correct shape for a no-go: it exhibits a non-zero object satisfying every
constraint the method class is allowed to use, so no deduction from those constraints alone can
force `c ≡ 0`. Checked in detail:

* `R_n(ρ) → g(ρ)` is genuinely implied by Prop 1.1 with the stated domination: the terms are
  `A_m ρ^{m−1}` with `A_m = C(k,m)(k−1)!/(k+m−1)! = (1/m!)(1+m/k)∏(k−i)/(k+1+i) ≤ 2ρ^{m−1}/m!`
  (using `m ≤ k`), so dominated convergence applies term-by-term to `g(ρ)=(e^ρ−1−ρ)/ρ`. Verified
  numerically (`ref_e2_6.py`): `R_n ↑ g(ρ)` monotonically for `ρ=1.3, 2, 2π, τ*`.
* The witness `b_n = 1_{n≥n₀} ρⁿ/n!` satisfies (i): for `n ≥ n₀` every right-hand index `n−1+m ≥ n+1
  ≥ n₀`, so `Σ_m|κ_{n,m}|b_{n−1+m} = b_n R_n(ρ) ≥ b_n`; for `n < n₀`, `0 ≤ RHS`. ✓ (Note the strict
  inequality `n−1+m > n` is what makes the truncation legitimate — worth stating.)
* "*it satisfies every finite iterate*" (l. 105) is correct and worth one clause of proof: `|κ|` has
  non-negative entries, so `b ≤ |κ|b ⟹ |κ|b ≤ |κ|²b ⟹ b ≤ |κ|^p b` for every `p`.
* (ii) holds with `C=1` since `ρ ≤ σ`; `Σ b_n x^n` is entire of type exactly `ρ` and has `b_0 = 0`.
* `τ*` is exactly the boundary: `g(τ*) = 1` (`e^τ = 1+2τ` ⇔ `(e^τ−1−τ)/τ = 1` ✓), and at `ρ = τ*`
  the correct `R_n` increases to 1 without reaching it (`R_50 = 0.9171`, `R_200 = 0.9783`,
  `R_399 = 0.9890`) — so the witness construction fails exactly at `τ*`, as claimed. ✓
* **Honesty**: the statement claims only that no argument *of that shape* can conclude `c ≡ 0`
  (l. 95, l. 108–109). It does **not** claim no proof exists. ✓ Correct framing.

### 3.2 MUST-FIX 1 — Corollary (b), l. 110–112, is **false as written**
> "(b) In particular `‖T^p‖_{ℓ^∞_w} ≥ g(σ)^p` for every exponential weight"

`T` here is the **signed** descent operator (round‑1 (R1) says "compute `‖T^p‖`"). On `ℓ^∞_w` the
operator norm is `sup_n w_n^{-1} Σ_m |(T^p)_{n,m}| w_m`, and `|(T^p)_{n,m}| ≤ (|T|^p)_{n,m}` with
massive strict inequality — this is precisely the cancellation Corollary (c) invokes two lines
later. With `w_n = (2π)^n/n!` and `p ≈ M`, the row-`3` quantity is `Λ_3(M,2π) ≈ 1.0123^M`
(certified, §1.3), *not* `84.07^M`. So (b) contradicts (c). **Fix:** state (b) for the majorant
operator `|T|`, and prove it (`(|T|w)_n = R_n(ρ)w_n` with `sup_n R_n = g(ρ)`, so
`‖|T|^p‖_{ℓ^∞_w} ≥ g(ρ)^p` in the limit `n→∞`). For `p = 1` the claim as written is true
(`‖T‖_{ℓ^∞_w} = ‖|T|‖`); for `p ≥ 2` it is not.

### 3.3 MUST-FIX 2 — the measured `n₀` values (l. 96–98) are **wrong**
> "`n₀ = 38, 5, 3` for `ρ = 1.3, 2, 2π`"

`scratch/entire2_checks.py`'s `R(n,rho)` **applies the factor `(1+m/k)` twice**: its `a` recursion
already produces `A_m = |κ_{n,m}| n!/(n−1+m)!` exactly (`a₂ = (k−1)/(2(k+1)) = A₂` ✓), and then each
term is multiplied by `(k+m)/k` again. Recomputing from the paper's definition
(`ref_e2_6.py`, mpmath dps 30):

| `ρ` | file's `n₀` | correct `n₀` | `g(ρ)` |
|---|---|---|---|
| 1.3 | 38 | **87** | 1.0533051 |
| 2 | 5 | **8** | 2.194528 |
| 2π | 3 | **3** | 84.066989 |

`R_n ↑ g(ρ)` and the `ρ=τ*` boundary statement survive; only the three quoted integers are wrong.
Theorem J itself is unaffected (it needs only `R_n → g(ρ) > 1`).

### 3.4 Fix 3 — the class "majorant argument" is under-specified
"*any positive weights, any Banach norm built from `(|c_n|)_n`*" (l. 93–94) is doing no work: the
proof establishes the sharper and cleaner statement *"the constraint set (i)+(ii) has a non-zero
non-negative solution"*, from which norm-independence is automatic. Recommend restating the
theorem as: *"(i)+(ii) do not imply `c=0`; hence no deduction using only (i)+(ii) — in particular
no bound of the form `‖ |T|^p ‖_w < 1` — can prove it."* As written a reader can fairly ask what
counts as "built from"; the fix removes the ambiguity at no cost.

---

## 4. §1.3 certified computation — reproduced, with two labelling breaks

### 4.1 The table (l. 126–137) — **HOLDS, independently reproduced**
`scratch/ref_e2_2.py` rebuilds the kernel from `(E_k)` directly (solving `(E_{n−1})` for `c_n`;
`n(n−1)c_n = Σ_{m=2}^{n−1}(−1)^m(n−1+m)C(n−1,m)c_{n−1+m}` — this *is* (1.1), verified), in
`fractions.Fraction`, and encloses `Λ_3(M,t)^{1/M}` with `python-flint` arb at `ctx.prec = 600`.
Every row of the file's table reproduces to every printed digit, including `argmax n−M`:

```
M= 40 f4=[0.7448583893 +/- 1.7e-12] f2pi=[1.219349709 +/- 1.5e-10] max r<=618.748 at n-M=4
M= 80 f4=[0.6783891432 +/- 2.9e-11] f2pi=[1.087391621 +/- 3.1e-10] max r<=138.469 at n-M=2
M=160 f4=[0.6627603452 +/- 2.4e-12] f2pi=[1.054680648 +/- 1.4e-10] max r<=932.281 at n-M=5
M=240 f4=[0.6523765038] f2pi=[1.034744153]  662.934 (5)   M=320 0.6493671355 1.025834899 651.271 (4)
M=400 f4=[0.6462447783] f2pi=[1.021083355]  748.675 (5)   M=500 0.6450439761 1.017212879 898.606 (5)
M=600 f4=[0.6420749599] f2pi=[1.012347942]  268.217 (7)   [kernel 11.5 s at M=600, matches "12 s"]
```
Also confirmed: sign alternation is **strictly period 2 over the whole support** at `M=100, 201, 215`
(l. 147–149 ✓); the `M=201` profile `40.6, 229.0, 531.6, 804.9, 919.6, 849.7, 661.1, 444.6, 263.3,
139.2, 66.4, 28.8` matches the file's quoted list exactly (l. 146). The support is in fact
`[M+1, 2M−2]`, not `[M+1,2M]` (l. 34, l. 156) — harmless, the window contains it.

### 4.2 MUST-FIX 3 — **BROKEN**: the constant 933 does not hold "for every `M ≤ 600`"
Scorecard L (l. 24) says "`r^{(M)}(n) ≤ 933` for every `M ≤ 600`"; §1.4 (l. 178) says §1.3
"certifies at every `M ≤ 600` with the explicit constant 933". §1.3 itself (l. 142–143) makes the
honest, restricted claim — *for the eight tabulated `M`* — and that restricted claim is true
(max `932.281` at `M=160`, margin `0.7`).

Scanning **every** `M` from 4 to 220 (`ref_e2_3.py`, arb prec 200, rigorous upper bounds) finds
**17 values of `M` with `max_n r^{(M)}(n) > 933`**, the largest being

> `M = 215`, `n − M = 5`: `r = 1012.766…` — a certified counterexample to the stated bound.

Probing higher windows (`ref_e2_4.py`): `1040.70` at `M = 274`, `1065.46` at `M = 355`. The peak is
still creeping upward at the top of the tested range, so `sup_{M≤600}` is **≥ 1065**, not 933, and
the eight tabulated `M` happen to miss the local maxima (which sit on odd `M` near `n−M=5`).

**Consequences.** (a) Scorecard L and l. 178 must be corrected. (b) The honest statement is
"`r^{(M)}(n) ≤ 1100` for all `M ≤ 220` and for the sampled `M ≤ 600`" — the constant must be
re-derived from a full scan, and any headline constant should carry the range it was scanned over.
(c) This does **not** damage the evidence for (K): the growth is slow (932 → 1013 → 1041 → 1065
across `M ≈ 160 → 355`) and looks like it is saturating. But it does mean the file's presentation
("no trend in `M`", l. 143) is contradicted by a fuller scan: there *is* a slow upward trend in the
envelope, which is exactly the thing (K) needs ruled out. This should be said.

### 4.3 MUST-FIX 4 — **BROKEN as a word**: the profile column is not certified
`scratch/entire2_t1c.py` computes the profile maximum as
`r = float(arb(...)*tp**n/arb(factorial(n)))` — `float()` of an arb ball **takes the midpoint and
discards the radius**. So the `max_n r(n)` column and the "933" claim are floating-point readings
of enclosures, not enclosures. The numerical damage is nil (radii ≈ 1e−6), but §1.3's sentence
"*Every printed enclosure below is a proved enclosure*" (l. 124) is then not true of that column,
and "**Certified** profile bound" (scorecard L, l. 24) is not earned. **Fix:** use `r.upper()` (as
`ref_e2_2.py` does) and print the upper bound; then the word "certified" is honest.
Note also that the `max_n r` and `argmax` columns are printed without `±`, unlike the `f_3` columns.

### 4.4 Fix 5 — "below `10^{-8}` by `n−M ≈ 25`" (l. 146) is `M`-dependent and false at `M = 201`
Measured: `r(n−M=25) = 2.8·10^{-8}` at `M=100` but `9.3·10^{-7}` at `M=201` and `9.7·10^{-7}` at
`M=215` — i.e. false at the very `M` whose profile is quoted in the same sentence. (`10^{-8}` is
reached near `n−M ≈ 28` there.) Replace by "below `10^{-6}` by `n−M = 25`".

---

## 5. Theorem K (conditional), l. 155–170 — **HOLDS**

The proof is correct and, notably, needs **no** limit interchange and no dominated convergence: for
each fixed `M` it is a finite estimate, `|c_j| ≤ Σ_{n=M+1}^{2M}|K^{(M)}_{j,n}||c_n| ≤ C C_j
Σ_{n>M}(t/2π)^n = C C_j (t/2π)^{M+1}/(1−t/2π)`, and only then `M → ∞` on a quantity that is a bound
on the *fixed* number `|c_j|`. So the referee's suspicion (interchange of `M→∞` with the sum) is
unfounded — there is nothing to interchange. Checked: `t ∈ (σ,2π)` gives `|c_n| ≤ C tⁿ/n!` (standard
type characterisation, needs `t > σ` strictly ✓, which the choice provides); Lemma 6.1 is a finite
elimination valid for any solution of `(E_k)` ✓; `c_0 = 0` from round 1 ✓; the geometric sum needs
`t < 2π` ✓.

* **Uniformity is a stated hypothesis, not smuggled in.** (K) is displayed with "*for all `M ≥ j`*"
  (l. 157) and the theorem is labelled "(conditional)" in its own header and `[PROVED]` only for
  "the implication" in scorecard L. ✓ The label is honest.
* The weakening "`liminf_M Λ_j(M,t) = 0` suffices verbatim" (l. 169) is correct.
* Minor: "*(K) needs to be verified only for `n−M ≲ 25`, the rest being negligible*" (l. 170) is not
  a reduction — "negligible" for the tail still requires a uniform-in-`M` tail bound, which is part
  of (K). Phrase as heuristic.
* Minor: `C_j` is allowed to depend on `j` in (K), and the proof only ever uses one `j` at a time. ✓

---

## 6. §2 (T2) — mostly **HOLDS**, one false proposition

### 6.1 §2.1, l. 226–246 — **HOLDS**
`ι(x) = 1/(1−1/x) = 1 + 1/x + 1/x² + …` ✓ and `C(x) = x²/(x−1) = x + 1 + 1/(x−1)` **exactly** ✓
(so "`+O(|y|^{-1})`" is honest and even explicit). Reproduced numerically (`ref_e2_8.py`, dps 30):
`y = 1000` gives `ι = 0.999999 − 0.001i`, `C − x − 1 = −9.99999·10^{-7} − 0.000999999i` — the file's
numbers exactly. (2.1) follows since `Φ` entire ⇒ locally Lipschitz at 1. Note (F1) is stated for
`x>1`; the extension to `x = iy` is by analytic continuation on `ℂ∖{1}` — worth one clause.

### 6.2 Proposition 2.1, l. 250–259 — **HOLDS**
`Ψ = Φ/(x+i)` is holomorphic on `Im x ≥ 0` (the zero is at `−i` ✓), `|Ψ| ≤ 2C` on `ℝ` (since
`|x+i| ≥ max(1,|x|) ≥ (1+|x|)/2` ✓), `h_Φ = h_Ψ` ✓, and `σ|sinθ|` is the support function of
`i[−σ,σ]` ✓. The half-plane P–L indicator theorem is correctly invoked and correctly `[CITED]`.

**Fix 6 (sign slip, l. 258).** "*`e^{iσx}` has `h(θ) = σ sin⁺θ`*" is wrong:
`|e^{iσx}| = e^{−σ Im x}`, so `h(θ) = −σ sinθ` (numerically `h(π/2) = −σ`, `h(−π/2) = +σ`). The
sharpness example should be `cos(σx)`, which is bounded on `ℝ`, of type `σ`, and has
`h(θ) = σ|sinθ|` — sharp at **both** `±π/2`, which is what the sentence needs.

### 6.3 §2.3 orbit drift, l. 265–277 — **HOLDS WITH FIX (labelled [PROVED], is a sketch)**
`Im(−1/x) = Im x/|x|²` ✓; `α(x) = x − 1 − 1/x − 2/x² − …` ✓ (from `α = x − 1 − 1/(α−1)`).
The measured drifts reproduce **exactly** (`ref_e2_8.py`, exact `α` by fixed-point iteration):
`1.934, 1.783, 1.862` (`y=1`); `1.253, 1.561, 1.610` (`y=20`); `0.466, 1.384, 1.565` (`y=100`),
matching l. 272–273 and the "`→ π/2`" remark. But the displayed estimate is **circular as written**:
the numerator of `Σ_k y/((X−k)²+y²)` is `Im x_k`, i.e. the quantity being bounded, replaced by `y`.
It needs a one-line bootstrap ("as long as `|Im x_k − y| ≤ 1`, the drift increment is
`≤ (y+1)/((X−k)²+y²)`; the total is `< π + O(1/y) `, which closes the bootstrap for `y` large").
Also, `π + O(1/y) > 3`, so the very next sentence "*every orbit meeting the strip
`{|Im x − y| < 3}` stays in it*" (l. 269–271) does not follow from the stated bound — use half-width
`4`, or state the sharper `π/2` drift the numerics show.

### 6.4 MUST-FIX 5 — Proposition 2.2 (l. 281–288) is **FALSE as stated**
> "`h_{Φ₀}(π/2) = h_{Φ₀}(−π/2) = 2π`" for `Φ₀(x) = e^{2πix}`

`|e^{2πix}| = e^{−2π Im x}`, so `h_{Φ₀}(π/2) = −2π` and `h_{Φ₀}(−π/2) = +2π` (verified numerically).
The other three properties do hold: entire ✓, type `2π` ✓, `|Φ₀| ≡ 1` on `ℝ` ✓, and the exact
cocycle `Φ₀(x) − Φ₀(x−1) = e^{2πix}(1 − e^{−2πi}) = 0` ✓.

**Fix:** take `Φ₀(x) = cos(2πx)`. Entire, type `2π`, `|Φ₀| ≤ 1` on `ℝ` (so it satisfies the
*conclusion* of D(1)), `Φ₀(x) − Φ₀(x−1) ≡ 0` exactly, and `h(±π/2) = 2π` at **both** directions
(verified: `6.2797` at `r = 200`, → `2π`). With that substitution the obstruction stands.

**Is it a legitimate obstruction to (R2)?** *Yes, for the stated input class, but the file should say
what is being weakened.* `Φ₀` does **not** satisfy the real hypothesis (2.1): (2.1) has increment
`Φ(1) + O(1/y)` under the *non-translation* map `C`, whereas `Φ₀`'s increment under the *exact*
translation is `0`. So (c) "a bounded increment along `x ↦ x−1`" is a genuine weakening of (2.1) on
two counts (exact translation instead of `C`; increment `0` instead of `Φ(1)`). The file is aware —
l. 289–304 says exactly this ("*The true map is `α(x)=x−1−x^{-1}−…`*", "*The entire content of (R2)
is therefore the `x^{-1}` term in `α`*") — but the *proposition* claims more than it proves.
Recommended restatement: "*no argument that uses only (a),(b) and the **translation** model of (2.1)
can prove …*", and note explicitly that the model is a strict weakening. As it stands, "*no argument
whose inputs are (a),(b),(c)*" invites the reading "(R2) is obstructed", which it is not.

### 6.5 §2.2 "Sectors give nothing more" (l. 260–263) — assertion, not proof
One sentence dismisses all sector-wise P–L. It is plausible but unargued, and sits inside a
`[PROVED]` subsection. Mark `[HEURISTIC]` or supply the argument.

---

## 7. §3 (T3)

### 7.1 §3.1 The dictionary, l. 320–352 — **HOLDS** (checked line by line)
* `x = 2/(1−z)` ⇒ `z = 1 − 2/x`; then `−z ↦ x' = 2/(1+z) = x/(x−1) = ι(x)` ✓.
* `ζ(z) = (1+z²)/2` ⇒ `x' = 4/(1−z²) = (2/(1−z))(2/(1+z)) = x·ι(x) = x²/(x−1) = C(x)` ✓.
* In `t = 1/x`: `1/ι(x) = 1 − 1/x = 1 − t` ✓ and `1/C(x) = 1/x − 1/x² = t − t²` ✓.
* `f(u) = u − u²/2` with `u = 2t`: `f(2t) = 2(t − t²)` ✓ — so `f` **is** `C` in `u = 2t`, "the
  factor 2" ✓.
* `e^{−4πik/u} = e^{−2πikx}` since `u = 2/x` ✓. The "no factor 2" claim is correct.
* `α(u) = 2/u + ln u + h` `= x + ln(2/x) + h = x − ln x + ln 2 + h` ✓.
* `2Φ₊ = Φ∘C` from (F1) with `ι` an involution ✓; `ι'(x) = −(x−1)^{-2}`, fixed points `x = 0, 2`,
  multiplier `−1` at both ✓ (§3.2).
The parity remark of §3.2 is explicitly `[NUMERICAL]/[OPEN]` and the argument explicitly "**Heuristic
for the parity** (not a proof)" — ✓ honest labelling.

### 7.2 MUST-FIX 6 — **Theorem 3.1 (l. 400–418) is BROKEN as written** (the `⟸` direction)
The `⇒` direction is trivial and correct. The `⟸` direction contains a step that **contradicts the
companion file it cites**.

The step (l. 410–411): "*sends `α = x − ln x + ln2 + o(1)` to `α − 2πi`*" under the loop
`x ↦ xe^{2πi}`. This requires the **analytic** Fatou coordinate `α` to be single-valued-up-to-`−2πi`
on a full punctured neighbourhood of `x = ∞`. `reading_c_round2.md` S2.3 (l. 73 of that file)
states and proves the exact opposite:

> "*`S(B₀) = 0` iff … `α = 2/u + ln u + h` is an analytic Fatou coordinate on a full punctured
> neighbourhood of `0`, iff `f` is analytically conjugate to its formal normal form, i.e. its
> Écalle–Voronin horn maps are linear. For `f ≅ (v ↦ v+v²)` **this is false**.*"

`f(u) = u − u²/2` is exactly that germ (`u = −2v` conjugates it to `v ↦ v+v²`, the cauliflower
`z²+1/4`; S2.3). So the analytic `α` used in the proof **does not exist**; only the *formal*
`α̂ = x − ln x + ln 2 + Σ` has the clean `−2πi` monodromy, and it is divergent (1-summable), the two
lateral sums differing by exactly the Stokes/horn data. The monodromy of the true Fatou coordinate
around a parabolic point **is** the Écalle–Voronin invariant — so the parenthetical claim at l. 415,
"*No Écalle–Voronin classification is needed*", is precisely backwards: the E–V monodromy is what
the step silently uses.

Two further domain problems in the same paragraph:
1. **`Λ` is asserted on a full punctured neighbourhood; S1.3 supplies it on the attracting side
   only.** `reading_c_round2` S1.3 gives `Λ` `1`-periodic and holomorphic on `{Re α > A}`, hence in
   `q` on `ℂ*`, from the split `𝒟_R = 𝒟_att + Λ∘α` **on `P_θ`** — and S1.1 carries an explicit
   *"Warning that governs everything below"* that `P_θ` "contains **no** part of `P_rep`". Entirety
   does extend `𝒟_R` to `P_att` (and to `P_rep`), but the file must say so, and on `P_rep` the split
   is by a *different* pair `(Λ_rep, α_rep)`. Going around the loop one necessarily passes through
   `P_rep`; the two representations are related by the horn maps, not by `α ↦ α − 2πi`.
2. **`S(B_R) = 0` does not help here.** It says the *linear* cocycle `B_R` is an analytic
   coboundary; `reading_c_round2` S2.3 is explicit that this "does not *formally* imply anything
   about" `f`'s own class ("a different object"). So one cannot upgrade `S(B_R)=0` into
   normalisability of `f`, which is what the monodromy step needs.

**What survives.** The *mechanism* is right and worth keeping as motivation: for the model germ
(`α` analytic, `q ↦ qe^{4π²}`) the argument does force `B = 0` and `Λ ≡ a₀`, and then
`Φ − Ax − a₀ = E(2/x) → 0` is entire and vanishes at `∞`, hence `≡ 0` — that last step is clean ✓.
What is missing is exactly the gluing across the repelling side, i.e. an Écalle–Voronin rigidity
input — which is precisely what round‑1 §7(R3) said was missing. So the claim that Theorem 3.1
*replaces* (R3) is not established; at present (R3) has been *relocated*, not removed.

**Required relabelling.** Theorem 3.1: `[PROVED]` → `[OPEN]` for `⟸` (or `[PROVED, conditional on
f being analytically normalisable]`, which `reading_c_round2` S2.3 shows is false, so: `[OPEN]`).
Scorecard **P** (l. 30) `[PROVED]` → mixed; the sub-claims **(C0)/(C1a) proved and implied by
(C1b)** (l. 421–427) fall with it, as does "*unlike Reading C, where they are independent*".

### 7.3 (C2), l. 434–440 — **HOLDS** (and is independent of the broken step)
"`R` analytic at `z=1`" ⇒ `Φ = Ax + B ln x + (holo. at ∞)`; `Φ` entire ⇒ single-valued ⇒ `B = 0`;
`Φ − Ax` is entire and bounded near `∞` hence bounded, hence constant; `Φ(0) = c₀ = 0` kills the
constant. ✓ Correct, elementary, and correctly labelled `[PROVED]`.

### 7.4 §3.5 Conjecture E — labelling
"*By Theorem 3.1 this is equivalent to §7.4*" (l. 452) inherits the break: with Theorem 3.1
downgraded, Conjecture E is *sufficient* for §7.4 but the *equivalence* is unproved.
Remark 3 cites Dudko–Sauzin arXiv:1307.8093 / 1307.8095 with journal data attached to the first;
**not verified in this pass** — the two C. R. notes should be checked against which one carries
*C. R. Acad. Sci. Paris* **352** (2014) 255–261.

---

## 8. Scorecard vs text — consistency audit

| Row | Problem |
|---|---|
| **I** (l. 22) | Fine, but `T_∞` is undefined in the text (§1 fix above). |
| **J** (l. 23) | "*have norm `≥ g(σ)^p`*" repeats the false Corollary (b) — same fix (majorant operator `|T|`, `p ≥ 2`). |
| **K** (l. 24) | "*certified enclosures for `M ≤ 600`*" — only 8 values of `M` were computed. Say "for `M ∈ {40,…,600}`". |
| **L** (l. 24) | "`≤ 933` for every `M ≤ 600`" — **false** (`M=215` gives `1012.77`); also "certified" is not earned for that column. |
| **M** (l. 26) | "*by J this is exactly the ceiling of the method class*" ✓ (with the (b) fix). "*explained*" is interpretation, not proof. |
| **N** (l. 27) | `[PROVED] (that P–L is exhausted)` ✓ once Prop 2.2's `h(±π/2)` slip is fixed; "Sectors give nothing more" is unargued. |
| **O** (l. 28) | ✓ consistent with §3.1/§3.2 and verified. |
| **P** (l. 30) | `[PROVED]` — **must be downgraded**; see 7.2. |

---

## 9. Must-fix list (in severity order)

1. **Theorem 3.1 `⟸` (l. 400–418)** — the monodromy step assumes an analytic Fatou coordinate on a
   full punctured neighbourhood of `x=∞`, which `reading_c_round2` S2.3 *proves does not exist* for
   this germ. Downgrade to `[OPEN]`; retract "No Écalle–Voronin classification is needed"; fix
   scorecard **P** and §3.4's (C0)/(C1a) claim.
2. **Scorecard L / §1.4 (l. 24, 178)** — "`r ≤ 933` for every `M ≤ 600`" is false; certified
   counterexample `M = 215`, `r = 1012.77`; `sup_{M≤600} ≥ 1065` (`M = 355`). Rescan and restate,
   and drop "no trend in `M`" (there is a slow upward trend in the envelope).
3. **Proposition 2.2 (l. 283)** — `h_{e^{2πix}}(π/2) = −2π`, not `+2π`. Replace `Φ₀` by `cos(2πx)`;
   also state that (c) is a strict weakening of (2.1).
4. **Corollary J(b) (l. 110–112)** — false for the signed `T` and `p ≥ 2`; it contradicts J(c).
   Restate for the majorant operator `|T|`.
5. **`n₀ = 38, 5, 3` (l. 97–98)** — the check script double-applies `(1+m/k)`. Correct values
   `87, 8, 3`.
6. **"certified" for the profile column (§1.3)** — `float(arb)` discards the radius; use `.upper()`.
7. **Minor:** define `T_∞`; label l. 64–79 heuristic; `e^{iσx}` sign (l. 258); the drift bootstrap
   and the "strip of half-width 3" (l. 265–271); "`10^{-8}` by `n−M≈25`" (l. 146); kernel support is
   `[M+1, 2M−2]`; "(K) only for `n−M ≲ 25`" is not a reduction (l. 170).

---

## 10. Verdict — what is citable as PROVED

**Citable now, unconditionally:**
* **Proposition 1.1** and everything in Statement **I** — the exact identity, `λ(s) = (e^{−s}−1+s)/s`,
  `λ = 1` exactly on `2πiℤ∖{0}`, resolvent `s/(1−e^{−s})` with poles exactly there, `|λ(−u)| = g(u)`,
  the `|λ(iθ)|` formula and `θ₁ = 2.33112237041442`. (Add the one-line definition of `T_∞`.)
* **Theorem J** — as a no-go for deductions using only (i)+(ii); the witness is verified and `τ*` is
  exactly the boundary. Corollary (b) must be repaired; (a) and (c) stand.
* **Theorem K** — a correct conditional theorem; the uniform bound (K) is an explicit hypothesis and
  is labelled as such. No interchange-of-limits issue exists.
* **§1.3's table** — independently reproduced digit-for-digit at eight values of `M ≤ 600` from an
  exact-rational kernel with rigorous arb enclosures. Citable as `[PROVED (computer-assisted)]`
  **for those `M`**, with the profile column recomputed via `.upper()`.
* **Proposition 2.1** (`h(θ) ≤ σ|sinθ|`, conjugate indicator diagram in `i[−σ,σ]`) and the exact
  identities of §2.1 / §3.1 (the whole dictionary, including "no factor 2").
* **(C2) for entire `Φ`** (§3.4, l. 434–440).

**Not citable as proved:**
* **Theorem 3.1** (`Φ = Ax ⟺ S(B_R) = 0`) — the `⟸` direction, hence scorecard **P**, hence the
  claims that (C0)/(C1a) is proved for entire `Φ` and that (C1a),(C1b) cease to be independent.
  The `⇒` direction and the reduction of the problem *to* the parabolic point remain fine.
* **The profile bound with the constant 933** in the "for every `M ≤ 600`" form.
* The prose claims that `2π` is *explained* / that `T_∞` has no fixed vector below type `2π`
  (heuristic; the honest statement is the coincidence of three independently computed `2π`'s).
* **Proposition 2.2** in its current form (fixable; the obstruction itself survives the fix).

The document's overall labelling discipline is good — `[OPEN]` is used where it should be in §1.4,
§2.5 and §3.2/3.5 — and the two genuinely new mathematical contributions (Prop 1.1 + Theorem J, and
the exact dictionary of §3.1) are solid. The two failures are a numerical bound stated over a range
that was not scanned, and one headline theorem whose key step is refuted by its own companion file.
