# Adversarial referee report — `deformed_hierarchy.md` and `deformed_factorial.md` §1.6 / §7.6

**Referee:** opus-referee-hier · **Date:** 2026-08-26 · **Cards:** e7b9c425, fad58917
**Scope:** `theorems/deformed_hierarchy.md` (all of it) and `theorems/deformed_factorial.md`
Prop. 1.6, Remark 7.6. Theorem files were **not** edited. Scratch scripts:
`scratch/ref_hier_{1..6}.py`; all numerics with `.venv/bin/python`, mpmath 30–40 dps.

**Verdict legend:** HOLDS / HOLDS WITH FIX / BROKEN.

---

## Part 0. Independent numerical re-derivations performed

| # | Object re-derived from scratch by the referee | Result |
|---|---|---|
| 1 | `ref_hier_1.py` — sympy, $k\le4$: $P_k=\binom{x+k}{k+1}$ equals the product form; $\Delta P_k=P_{k-1}(\cdot+1)$; $\Delta^{k+1}P_k\equiv1$; $\Delta^{k+2}P_k\equiv0$; $\mathcal P_k^{(k+1)}\equiv1$, $\mathcal P_k^{(k+2)}\equiv0$; $P_k(0)=0$ | all exact |
| 2 | `ref_hier_2.py` — mpmath 40 dps: $L_k(n)=\sum_{j\le n}L_{k-1}(j)$ for $k\le4$, $n\le7$; $L_k(0)=0$; $\Delta L_k(x)=L_{k-1}(x+1)$ at **non-integer** $x\in\{-0.4,0.5,1.7,4.3,9.75\}$; $\lambda_1(x)=(x-1)\ln\Gamma(x)-\ln G(x)$; $L_2=\ln G(\cdot+2)$ | all $\le10^{-38}$ |
| 3 | `ref_hier_3.py` — Sign Lemma series vs. numerically differentiated $\ell_k$, $k\le3$, $j\in\{k+1,k+2,k+3\}$, $x\in\{0.5,2,10\}$; signs; $x\,\ell_k^{(k+1)}(x)\to1$ | rel. err. $\le10^{-31}$ |
| 4 | `ref_hier_4.py` — Krull residual $\Delta f_k-g_k$ and $f_k(1)=0$ for $k\le3$; **deformed Gauss limit at $p=k+1$**, $k=2$, $q=0.5$, $n=50/200/800$ | conv. $O(n^{-2})$ to $f_2$ |
| 5 | `ref_hier_4.py` — the same limit run at the **wrong** $p=k=2$ | converges to $f_2+\binom x{3}(1-q)$, i.e. the level-$k$ analogue of Remark 3.4 — **not** to $f_2$ |

The Gauss-limit check at $k=2$ is the strongest single confirmation of Theorem A: it verifies
simultaneously the transport, the normalization, the closed form of $L_2$, the index $p=k+1$,
and the fact that $p=k$ gives a *different* (convergent!) answer.

---

## Part 1 — `theorems/deformed_hierarchy.md`

### 1. Definitions, indexing, the unit shift, the $k=1$ degeneration

**§0 Def. 0.1–0.3, transport, (R$_k$)/(K$_k$) — HOLDS.**
Re-derived independently. Applying $\Phi_q$ to (R$_k$) gives
$\Phi_q(\mathfrak F(x+1))=\Phi_q(\mathfrak F(x))+G^{[k-1]}(x+1)$ for $x>-1$; with
$f=\Phi_q\circ\mathfrak F(\cdot-1)$ and $u=x+1$ this is $\Delta f(u)=G^{[k-1]}(u)$ on $u>0$ —
exactly (K$_k$), on exactly the right domain. (N) gives $f(1)=\Phi_q(\mathfrak F(0))=\Phi_q(e_q)=0$.
The unit shift is used consistently: $f_k(x)=G^{[k]}(x-1)$, $\mathcal P_k(x)=\binom{x+k-1}{k+1}$,
$\ell_k(x)=L_k(x-1)$. Every derivative statement about $f_k$ on $(0,\infty)$ therefore *is* a
statement about $\Phi_q\circ\mathfrak F^{[k]}_q$ on $(-1,\infty)$ — so Theorem A's "globally"
and Theorem B(3)'s "globally" are genuinely global on the full domain. No shift error found.

**The "one correction to the card" — HOLDS, and it is the right correction.** $\Delta^{k+1}
G^{[k]}\to1-q\ne0$ (Lemma 1.1 with $k\mapsto k+1$), so $\Delta f=G^{[k]}$ needs $p=k+2$; the
level-indexed statement $\Delta f_k=G^{[k-1]}$, least order $k+1$, is the consistent one.

**$k=1$ degeneration — HOLDS exactly.** $g_1=G^{[0]}=\Phi_q$; $f_1=(1-q)\binom x2+q\ln\Gamma(x)
=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)=f_q$ (Def. 0.3 of `deformed_factorial.md`), same
normalization $f(1)=0$; Theorem A's Gauss limit at $p=2$ expands to Theorem F's display term for
term ($\binom x1=x$, $\binom x2=\frac{x(x-1)}2$); Cor. 2.4 at $k=1$ is Lemma 2.2(2),(3),(4)
there; Prop. C is Prop. H; Prop. C.1 is Prop. H.4(i); Thm. B is Prop. G. **Consistency check passes.**

**Lemma 0.4 — HOLDS.** Verified symbolically for $k\le4$ (`ref_hier_1.py`): closed form,
$\Delta P_k=P_{k-1}(\cdot+1)$, $\Delta^{k+1}P_k\equiv1$, $\Delta^{k+2}P_k\equiv0$,
$\mathcal P_k^{(k+1)}\equiv1$, $\mathcal P_k^{(k+2)}\equiv0$, $P_k(0)=0$. Pascal-rule proof is correct.
Also verified numerically: $\mathfrak F^{[k]}_q(0)=e_q$, $\mathfrak F^{[k]}_q(1)=1$, and the fold
identity $\Phi_q(\mathfrak F^{[k]}_q(n))=\sum_{j\le n}\Phi_q(\mathfrak F^{[k-1]}_q(j))$ for
$k=2,3$, $n\le7$, $q\in\{0.25,0.9\}$ to $10^{-24}$.

### 2. The log half: $\lambda$-family, $L_k$, the Pascal kernel identity

**Lemma 0.6(1),(2),(3) — HOLDS.** I re-derived (3): $\partial_x^j\zeta(s,x)=(-1)^j(s)_j
\zeta(s+j,x)$; differentiating in $s$ and setting $s=-m$ with $j\ge m+1$, the factor $(s+m)$ in
$(s)_j$ kills the second term and
$\frac{d}{ds}(s)_j\big|_{-m}=\prod_{i\ne m}(i-m)=(-1)^mm!(j-m-1)!$, giving the boxed formula.
The file is right that $j=m+1$ is genuinely excluded (there the surviving factor multiplies the
pole $\zeta(1,x)$, so the "$0\cdot\infty$" is not resolvable that way) and right to say the
formula "fails" rather than to extend it.

**Theorem 0.7 (the closed form and the Pascal kernel proof) — HOLDS.** The delicate step is the
"expansion run backwards": $L_{k-1}(x+1)=\sum_mc_{k-1,m}(x+1)\lambda_m(x+2)
=\sum_mc_{k-1,m}(x+1)\lambda_m(x+1)+\ln(x+1)\,Q_{k-1}(x+1,x+1)$, and $Q_{k-1}(y,y)=1$. I checked
this identity symbolically and it is exactly what the proof asserts; the two $\ln(x+1)$ terms do
cancel. Kernel identity $(*)$ is Pascal at $y=x-t+k-1$ and $Q_{k-1}(x+1,t)=\binom{x-t+k-1}{k-2}$ ✓.
Numerically (`ref_hier_2.py`, 40 dps): $L_k(n)=\sum_{j\le n}L_{k-1}(j)$ and $L_k(0)=0$ for
$k\le4$, $n\le7$ (err $\le2\cdot10^{-38}$); **$\Delta L_k(x)=L_{k-1}(x+1)$ at non-integer
$x\in\{-0.4,0.5,1.7,4.3,9.75\}$ for $k\le4$** (err $<10^{-30}$) — this is the test that would
catch a wrong $c_{k,m}$, and it passes.

**Lemma 0.6(4) (Lerch–Barnes) — HOLDS numerically to 40 digits** at $x\in\{0.5,1,2.3,7.1\}$, and
$L_2=\ln G(\cdot+2)$ likewise. The **[CITED-unverified]** label is appropriate and the claim
that nothing depends on it is correct (I traced its use: only naming $\ell_2$ and the $q=1$ test).

### 3. The Sign Lemma (§2)

**Lemma 2.3 — HOLDS.** I re-derived it two ways.
*(i) The file's route.* (a) decay: the Leibniz bound $r\le\deg c_{k,m}\le k-1-m$ forces
$j-r\ge m+2$, so Lemma 0.6(3) applies to every surviving term and each product is $O(x^{k-j})
=O(x^{-1})$ — correct, and it is exactly why $j\ge k+1$ is the natural threshold.
(b) telescoping (T) is then legitimate. (c) the induction inserts the level-$(k-1)$ formula
(needed for $j\ge k$, and $j\ge k+1>k$ ✓), reindexes $N=n+M$ under absolute convergence, and
closes with hockey-stick $\sum_{M=0}^{N-1}\binom M{k-2}=\binom N{k-1}$. **All steps check.**
*(ii) Independent route.* $\binom N{k-1}$ is a degree-$(k-1)$ polynomial in $N=(x+N)-x$, so
$$\sum_{N\ge0}\binom N{k-1}(x+N)^{-j}=\sum_{r=0}^{k-1}a_r(x)\,\zeta(j-r,x),$$
a *finite* combination of Hurwitz zetas with $j-r\ge j-k+1\ge2$. I evaluated this and compared
against numerically differentiated $\ell_k$ (`ref_hier_3.py`, `ref_hier_7.py`): $k\le3$,
$j\in\{k+1,k+2,k+3\}$, $x\in\{0.5,2,10\}$ — **relative error $\le1.1\cdot10^{-31}$ in all 27
cases**, signs $(-1)^{k+j+1}$ all correct, and $x\,\ell_k^{(k+1)}(x)\to1$ confirmed at $x=100$
for $k\le4$.

**"Is $\ell_k^{(k+1)}>0$ on ALL of $(0,\infty)$, not just eventually?" — YES, and the file's
claim is safe.** The series has termwise nonnegative summands for every $x>0$: for $k=1$ the
$N=0$ term is $x^{-j}>0$; for $k\ge2$ the terms $N\ge k-1$ are strictly positive and none is
negative. So positivity is *pointwise on the whole half-line*, with no domain restriction and no
appeal to asymptotics. Confirmed numerically down to $x=10^{-3}$ for $k\le4$. This is the single
strongest structural fact in the paper and it survives.

**HOLDS WITH FIX — Corollary 2.2 misapplies Lemma 2.1 (one extra logarithm).** Lemma 2.1 is
stated for $|w(x)|\le Cx^a\ln(ex)$, but the induction in Cor. 2.2 feeds it
$w=\ell_{k-1}^{(i)}(\cdot+1)=O(x^{k-1-i}\ln^2(ex))$ — a $\ln^2$, not a $\ln$. The conclusion is
unaffected; the proof of Lemma 2.1 works verbatim for $\ln^s(ex)$, any $s\ge0$.
***Fix (one line, §2, Lemma 2.1):*** replace "$|w(x)|\le Cx^a\ln(ex)$ … $|u(x)|\le
C'x^{a+1}\ln(ex)$ (for $a=-1$, $\le C'\ln(ex)^2$)" by "$|w(x)|\le Cx^a\ln^s(ex)$, $s\ge0$ …
$|u(x)|\le C'x^{a+1}\ln^s(ex)$ (for $a=-1$, $\le C'\ln^{s+1}(ex)$)".

**Minor, editorial (no mathematical effect).**
- Lemma 0.6(3): the *statement* claims $O(x^{m+1-j}\ln^2(ex))$ for $j\le m+1$, the *proof*
  claims the stronger $O(x^{m+1-j}\ln x)$; make them agree.
- Lemma 0.6(3): the comparison $\zeta(r,x)\le\int_{x-1}^\infty t^{-r}dt$ needs $x>1$; harmless
  since only $x\to\infty$ is used, but say so.
- Lemma 0.6(3)'s proof forward-references Lemma 2.1 (§2). Not circular (Lemma 2.1 is
  self-contained and Lemma 2.3's proof does not use Cor. 2.2 — the file says so, correctly), but
  a reader will trip; move Lemma 2.1 into §0 or flag the forward reference.
- Lemma 2.3(d)'s "$B(k,j-k)$ by dominated convergence (the summand is monotone in $N$ beyond
  $N\approx k$, so the Riemann sum converges)" is the loosest paragraph in the file. It is
  *true* (numerics confirm the constant $(j-k-1)!/(j-1)!$), but the finite-Hurwitz identity
  above gives it by inspection: the $r=k-1$ term dominates and $\zeta(j-k+1,x)\sim
  x^{k-j}/(j-k)$. ***Recommended replacement*** — it also makes §2 citation-free of DCT.

### 4. Theorem A (§3)

**HOLDS, modulo the CITED Marichal–Zenaïdi Theorem 1.4.** I checked every row of the hypothesis
table against the *verbatim* quote in `deformed_factorial.md` §3.1, at $p=k+1$:

| MZ asks (verbatim) | supplied at level $k$ | verdict |
|---|---|---|
| "$g:\mathbb R_+\to\mathbb R$" | $g_k=(1-q)P_{k-1}+qL_{k-1}$, finite real-analytic on $(0,\infty)$; for $k\ge2$ it even extends continuously to $0$ | ✔ (same $\mathbb R_+=(0,\infty)$ reading as Theorem F, where $g=\Phi_q$ is unbounded at $0$) |
| "$n\mapsto\Delta^pg(n)$ converges to zero", $p=k+1$ | $\Delta^{k+1}g_k(n)=q\ln(1-(n+k)^{-2})$, $|\cdot|\le q/n^2$ | ✔ Lemma 1.1, re-derived and numerically checked |
| "$f:\mathbb R_+\to\mathbb R$ … satisfying $\Delta f=g$" | transport of (R$_k$); $f$ real-valued since $\Phi_q$ is onto $\mathbb R$ | ✔ |
| "eventually $p$-convex **or** eventually $p$-concave" | the selection axiom, $p=k+1$ | ✔ (hypothesis) |
| *(applied a second time to the exhibited solution)* | $f_k^{(k+2)}=q\ell_k^{(k+2)}<0$ globally | ✔ Cor. 2.4 |
| normalization to pin the additive constant | $f(1)=0=f_k(1)$ from (N) and $L_k(0)=P_k(0)=0$ | ✔ |
| domain of the conclusion | "uniformly on bounded subsets" of $\mathbb R_+$ | ✔ as stated |

**No regularity is smuggled in**: the argument uses $C^{k+2}$ facts only about the *exhibited*
$f_k$, never about the competitor $f$. Correct.

**"Globally $\Phi_q$-$(k+1)$-concave and globally $k$-convex" — HOLDS**, and matches the Sign
Lemma signs: $f_k^{(k+1)}=(1-q)+q\ell_k^{(k+1)}>1-q>0$ ($k$-convex) and
$f_k^{(k+2)}=q\ell_k^{(k+2)}<0$ ($(k+1)$-concave), with the sign pattern $(+,-)$ at *every*
level because $(-1)^{k+j+1}$ at $j=k+1,k+2$ is $(+,-)$ independently of $k$. Verified.

**Deformed Gauss limit at $p=k+1$, $k=2$, $q=0.5$ — CONFIRMED NUMERICALLY** (`ref_hier_4.py`):
at $x=0.5,1.5,2.75$ the limit converges to $f_2(x)$ with error $\approx7\cdot10^{-6},
5\cdot10^{-7},3\cdot10^{-8}$ at $n=50,200,800$ (i.e. $O(n^{-2})$).

**MISSING (recommended addition, not an error): the level-$k$ analogue of Remark 3.4.** Running
the same limit at the *wrong* order $p=k$ **converges** — to $f_k+\binom x{k+1}(1-q)$, since
$f^{p}_n-f^{p+1}_n=-\binom x{p+1}\Delta^pg_k(n)\to-\binom x{k+1}(1-q)$. Numerically at $k=2$,
$x=1.5$, $q=0.5$: the $p=2$ limit is $0.16057\ldots=f_2(1.5)+0.03125$, versus
$f_2(1.5)=0.129324\ldots$ — a convergent, real-analytic, **wrong** answer that is *not* a
solution of (K$_2$). `deformed_factorial.md` flags this trap at $k=1$ and says "this belongs in
the abstract"; the hierarchy file should carry the same remark, because at higher $k$ the trap is
easier to fall into (the naive reader will use MZ at $p=\deg$ of the log half).

### 5. Theorem B (§4) — the impostor and the window

**B(1),(2),(5) — HOLD.** $p_\varepsilon$ is $1$-periodic with $p_\varepsilon(1)=0$, so
$\Delta F=\Delta f_k=g_k$, $F(1)=0$, and $F(n+1)=f_k(n+1)$ at integers; $\Phi_q^{-1}$ injective.
Verified numerically (Krull residual $\le3\cdot10^{-30}$, $k\le3$; integer agreement exact).

**B(3) (global $k$-convexity, endpoint admissible) — HOLDS, and the endpoint really is the edge.**
$(p_\varepsilon)^{(k+1)}(x)=\varepsilon(2\pi)^{k+1}\cos(2\pi x+\tfrac{(k+1)\pi}2)\ge
-\varepsilon(2\pi)^{k+1}\ge-(1-q)$, so $F^{(k+1)}\ge q\,\ell_k^{(k+1)}>0$ by the Sign Lemma.
Numerically (`ref_hier_7.py`, $q=0.5$, grid of step $1/40$ on $(0,20]$ plus $x=100,1000$):

| $k$ | $\varepsilon=\varepsilon^{\max}_k$ | $1.5\,\varepsilon^{\max}_k$ | $2\,\varepsilon^{\max}_k$ |
|---|---|---|---|
| 1 | $\min F''=+0.0256$ (at $x=20$) | $-0.2244$ **violation** | $-0.4744$ **violation** |
| 2 | $\min F'''=+0.0253$ (at $x=19.75$) | $-0.2247$ **violation** | $-0.4747$ **violation** |
| 3 | $\min F^{(4)}=+0.0250$ (at $x=19.5$) | $-0.2250$ **violation** | $-0.4750$ **violation** |

At the endpoint the minimum over each period is exactly $q\,\ell_k^{(k+1)}(x)\approx q/x\downarrow0$
— so $(1-q)/(2\pi)^{k+1}$ is not merely sufficient but **exactly** the supremum for the profile
$\cos2\pi x$, and any $\varepsilon>\varepsilon^{\max}_k$ fails for all large $x$. The file's
wording ("sufficient, not necessary; $(2\pi)^{k+1}$ optimal for this profile only") is correct
and appropriately modest. The "$2\pi\ge1$" worry in the referee brief is a non-issue: the bound
used is $\ge-\varepsilon(2\pi)^{k+1}$ at the *same* order $k+1$, not a comparison across orders.

**B(4) (eventual $j$-convexity for all $j\le k$) — HOLDS, but the file should say louder that
it is only EVENTUAL for $j<k$.** The proof is right: for $j<k$,
$F^{(j+1)}=(1-q)\mathcal P_k^{(j+1)}+q\ell_k^{(j+1)}+O(\varepsilon(2\pi)^{j+1})$ with
$\mathcal P_k^{(j+1)}$ of exact degree $k-j\ge1$, positive leading coefficient $1/(k-j)!$, and
$\ell_k^{(j+1)}=o(\mathcal P_k^{(j+1)})$ by Cor. 2.2 (legitimate: $j+1\le k$, inside Cor. 2.2's
range). So the polynomial term $\to+\infty$ and dominates.
**But at $k\ge2$ the impostor is genuinely NOT globally $j$-convex for $j<k$.** At $k=2$,
$q=0.5$, $\varepsilon=\varepsilon^{\max}_2$ (`ref_hier_8.py`):
$F'(0.3)=-0.0388$, $F'(0.6)=-0.0386$ (so not globally nondecreasing) and
$F''(0.1)=-0.655$, $F''(0.3)=-0.240$ (so not globally convex), while $F'(1)=+0.0875$,
$F''(0.6)=+0.185$ and both grow thereafter. The reason is structural: at $k=1$,
$\mathcal P_1''\equiv1$ and $\ell_1''=\psi'>0$, so Prop. G(3) gets *global* convexity for free;
at $k\ge2$, $\mathcal P_k^{(j+1)}$ is a polynomial that is small near $0$ and $\ell_k^{(j+1)}$
is negative near $0$. Nothing in the file is wrong — B(4) says "eventually" — but Cor. B.1 and
the abstract must not be paraphrased as "the impostor satisfies the literal Bohr–Mollerup axiom
at every lower order", which is the natural over-reading of the $k=1$ analogy.
***Fix:*** add one sentence to Remark B.2 recording that globality is special to $j=k$ (and to
$k=1$), with the $k=2$ sample values above.

**B(6) — HOLDS.** The chain $\binom N{k-1}\le(x+N)^{k-1}/(k-1)!$, $\delta_k\le qk(k+1)\zeta(3,x)
\le qk(k+1)/(2(x-1)^2)$, and the threshold $T>1+\sqrt{k(k+1)q/(2\varepsilon(2\pi)^{k+2})}$ all
check algebraically. At $k=2$, $q=0.5$, $\varepsilon=\varepsilon^{\max}_2$ the stated threshold
is $T=1.6910$; numerically $F^{(k+2)}$ changes sign on $[T,T+1]$ for every $T$ tested
($1.5,2,1.691,2.691,10$) — the bound is conservative, as intended.

**Corollary B.1 — HOLDS** for $q\in(0,1)$: *every* $j\le k$ is excluded by B(4)+(5), and $j=k+1$
works by Theorem A. This is a genuine "least selecting order" statement, not a partial one.

### 6. Theorems D and E (§5) — the endpoints and the order shift

**Theorem D(a) ($q=1$, order $k$ selects) — HOLDS, modulo CITED.** $\Delta^kL_{k-1}(x)=
\ln(1+\frac1{x+k-1})\to0$ (Thm 0.7); $\Delta\ell_k=L_{k-1}$, $\ell_k(1)=0$; $\ell_k^{(k+1)}>0$
globally (Sign Lemma) so $\ell_k$ is globally $k$-convex. MZ at $p=k$ then applies to both.

**Theorem D(b) / Theorem E at $q=1$ — HOLDS WITH FIX. This is the one real logical gap.**
$p^{\min}(k,1)=k$ requires that eventual $j$-convexity-or-concavity fails for **every** $j\le
k-1$; D(b) only exhibits the impostor's eventual **$(k-1)$**-convexity. Eventual $(k-1)$-convexity
does *not* imply eventual $j$-convexity for $j<k-1$, so as written the minimality at $q=1$ is
established only for $k\le2$. (Contrast $q\in(0,1)$, where B(4) does cover all $j\le k$.)
***Fix (three lines, §5.1).*** Prove $\ell_k^{(i)}(x)\to+\infty$ for every $1\le i\le k$, by the
same telescoping the file already uses at $i=k$:
> *Induction on $k$. Base $k=1$, $i=1$: $\ell_1'=\psi\to+\infty$. Step: $\Delta\ell_k^{(i)}(x)
> =\ell_{k-1}^{(i)}(x+1)$. If $i\le k-1$ the induction hypothesis gives $\ell_{k-1}^{(i)}\to
> +\infty$, and a function whose unit difference tends to $+\infty$ tends to $+\infty$ (sum the
> difference along $x_1+n$). If $i=k$, the Sign Lemma at level $k-1$, order $j=k\ge(k-1)+1$ gives
> $\ell_{k-1}^{(k)}(x)\ge c_k/x$ for large $x$, so $\ell_k^{(k)}(x)\ge c_k'\ln x\to\infty$ —
> which is the file's existing argument.*

Then $\ell_k^{(j+1)}+O(\varepsilon(2\pi)^{j+1})>0$ eventually for every $j\le k-1$, so the same
$\varepsilon$-impostor kills every order $\le k-1$ and $p^{\min}(k,1)=k$ follows.
Verified numerically (`ref_hier_9.py`): at $k=2$, $\ell_2^{(1)}$ runs $0.265\to1412$ and
$\ell_2^{(2)}$ runs $0.713\to5.70$ over $x=2\to300$; at $k=3$ all of $\ell_3^{(1)},\ell_3^{(2)},
\ell_3^{(3)}$ increase to $1.9\cdot10^5$, $1415$, $5.71$. So the fix is a fix, not a repair —
**no stated result is false**, only under-proved.

**§5.2 ($q=0$) — HOLDS WITH FIX (one word).** "Theorem B applies verbatim" is not quite verbatim:
at $q=0$ the chain in B(3) ends at $F^{(k+1)}\ge q\,\ell_k^{(k+1)}=0$, i.e. **non-strict**
$k$-convexity. That is still $k$-convexity, so Cor. B.1 and $p^{\min}(k,0)=k+1$ survive intact;
but the sentence should read "with $\ge$ in place of $>$ in B(3)". The file is already honest
that Prop. C degenerates at $q=0$ ($\delta_k\equiv0$).

**Theorem E — HOLDS once D(b) is patched.** No circularity: A gives $\le k+1$; B.1 gives $>k$
for $q\in(0,1)$; §5.2 for $q=0$; D for $q=1$. A and B are logically independent (A uses MZ +
Cor. 2.4; B uses only Cor. 2.4 + the Sign Lemma), so "least" is not self-referential.
**Labels:** D and E carry "[PROVED, modulo the CITED Marichal–Zenaïdi theorem]" ✔; Remark D.1
(Vignéras, MZ book chapter, Rassias–Trif attribution of the *classical* order) carries
"[CITED-unverified]" ✔ and explicitly says nothing rests on it ✔. Remark 0.8 likewise ✔.

### 7. Propositions C and C.1 (§3.2)

**Prop. C — HOLDS.** Structurally identical to Prop. H of `deformed_factorial.md` with
$(p,f_q,\delta)\mapsto(\pi,f_k,\delta_k)$ and $2\mapsto k+1$. Each step re-checked:
(a) $\pi^{(k+2)}=f^{(k+2)}+\delta_k\ge\delta_k>0$ on $[c,c+1]$ contradicts periodicity of
$\pi^{(k+1)}$; (b) the split $\int_T^x+\int_y^{T+1}$ argument is correct and the "full period"
extension to $\mathbb R$ is legitimate; (c) $T\to\infty$ with $\delta_k\to0$ (Cor. 2.4) gives
$\pi^{(k+1)}\equiv c$, then $c=\pi^{(k)}(1)-\pi^{(k)}(0)=0$, so $\pi$ is a polynomial of degree
$\le k$; $1$-periodic $\Rightarrow$ constant $\Rightarrow$ $=\pi(1)=0$. The regularity bookkeeping
($f\in C^{k+2}$, $\pi\in C^{k+2}$, Lemma 3.2 at $r=k+2$) is consistent.
*Improvement (optional):* C(b) states only $\operatorname{osc}\le\delta_k(T)$; the explicit
$\delta_k(T)\le qk(k+1)/(2(T-1)^2)$ is already proved inside Theorem B(6) and would make C(b) as
quantitative as H(b)/H.3(b′).

**Prop. C.1 — HOLDS.** With $\varepsilon_T=\delta_k(T+1)/(2\pi)^{k+2}$ and $\delta_k$ decreasing,
$f^{(k+2)}(x)=-\delta_k(x)+\varepsilon_T(2\pi)^{k+2}\cos(2\pi x+\frac{(k+2)\pi}2)
\le-\delta_k(T+1)+\varepsilon_T(2\pi)^{k+2}=0$ on $[T,T+1]$ ✔. The $k=1$ consistency claim also
checks: $\delta_1(T+1)=2q\zeta(3,T+1)\ge q/(T+1)^2$ (integral comparison), so C.1's $\varepsilon_T$
is at least H.4's $q/(8\pi^3(T+1)^2)$ — C.1 is a (slightly) stronger counterexample.
*Nitpick:* the parenthetical "recovers Proposition H.4" recovers only **H.4(i)** (one window
never selects). H.4(**ii**), the sharpness of the oscillation constant
($\operatorname{osc}_{\mathbb R}p''=8\pi^2\varepsilon_T$, matching H(b) up to $\pi(T+1)^2/T^2$),
has no level-$k$ counterpart here: C.1 does not compute $\operatorname{osc}\pi^{(k+1)}$. Say so,
or add the one-liner $\operatorname{osc}_{\mathbb R}\pi^{(k+1)}=2\varepsilon_T(2\pi)^{k+1}
=2\delta_k(T+1)/(2\pi)$, which pairs with C(b) exactly as H.4(ii) pairs with H(b).

### 8. §6, labels, provenance

**Prop. 6.1 — HOLDS.** The affine-in-$q$ argument transports verbatim; $P_k(1)=1$, $L_k(1)=0$
give $\mathfrak F^{[k]}_q(1)=\Phi_q^{-1}(1-q)=1$ ✔ (numerically exact for $k=2,3$, three $q$'s).
**Prop. 6.2 — HOLDS.** I re-derived $\lambda_1'=-\zeta(0,x)+\zeta'(0,x)=x-\frac12+\ln\Gamma(x)
-\frac12\ln2\pi$, hence $\lambda_1''=1+\psi$ and $\ell_2''=\psi+x\psi'-1$; the closed form for
$L_2''$ matches numerical differentiation to 12 digits. The convexity split ($x\ge1$ via
$\psi(x+1)\ge1-\gamma$; $0<x<1$ via $\psi(x+1)\ge-\gamma$ and $1/x^2>1$) is correct; numerically
$\min_{(0.005,20]}\varphi_2''=1.530>0$. Roots: $\varphi_2(1)=0$, $\varphi_2(2)=-\ln2$,
$\varphi_2(3)=\ln1.2$ ✔, and `findroot` gives $x_2^\star=2.8836480845686710301$ — matching the
file's 18 digits. $\mathfrak F^{[2]}_q(x_2^\star)=9.11538967469307$ for $q=0.25,0.5,0.9$ ✔.
**§6.3 table — every entry reproduced exactly** (`ref_hier_11.py`). **§6.4** $x_3^\star=
2.81705908509870138$ ✔; I also get $x_4^\star=2.7724279466\ldots$, still decreasing — consistent
with Open Question 2 (and the sequence is *not* obviously heading for $e=2.718\ldots$; the
decrements are $0.1164,0.0666,0.0446$, i.e. slowly decaying, so a limit near $2.6$–$2.7$ is as
plausible as $e$; the file is right to leave it OPEN and right not to guess).

**Labels/provenance — HOLDS.** Audit result: no NUMERICAL claim is presented as proved. The three
[CITED-unverified] items (Lemma 0.6(4), Remark 0.8, Remark D.1) each carry an explicit "used
nowhere / nothing rests on it", and I verified by tracing that this is true — the Barnes/Vignéras
identifications are used only for *naming*. The classical hierarchy is attributed (Barnes,
Vignéras 1979, Rassias–Trif 2007, MZ book) and the novelty paragraph correctly concedes that
"order $p$ fails, order $p+1$ selects" is precedented (Moak 1980 / MZ Remark 10.3) — with the
Moak caveat inherited from `deformed_factorial.md` Remark G.3 (**still unverified at source;
this remains a submission blocker for the *citation*, not for the mathematics**).
*One presentation risk for paper 2:* the two files both use the labels "Definition 0.4",
"Lemma 1.1", "Lemma 2.1", "Prop. 6.1"; every cross-reference I checked is file-qualified, but
a merge into `paper2/sections/` must renumber or the collisions become silent errors.

---

## Part 2 — `deformed_factorial.md` Prop. 1.6 and Remark 7.6

### 9. Proposition 1.6 (monotonicity in $q$)

**(1) Regularity and (M) — HOLDS.** Re-derived independently: with
$\Psi(q,y)=\Phi_q(y)-G_q(x)=(1-q)(y-T)+q(\ln y-\ln\Gamma)$, $\partial_q\Psi=-(y-T)+(\ln y-\ln\Gamma)
=-u+v$ and $\partial_y\Psi=(1-q)+q/y=\Phi_q'(y)$, so $dy/dq=(u-v)/\Phi_q'(y)$; then
$(1-q)u+qv=0$ gives $u-v=u/q=-v/(1-q)$, i.e. both boxed forms of (M). Exact, not asymptotic.
**Implicit-function hypotheses are complete and correctly stated**: $\Psi$ is real-analytic on
$(0,1)\times(0,\infty)$ (a genuine hypothesis — $\ln y$ needs $y>0$, which the codomain supplies);
$\partial_y\Psi>0$ *everywhere*, not just at the point, which is what lets the local analytic
branches be glued; and the global uniqueness of the zero (from $\Phi_q(\cdot)-G_q(x)$ being a
strictly increasing bijection onto $\mathbb R$, Lemma 0.1) is exactly the ingredient that
identifies $\hat y=y$. Nothing is missing. Numerically (`ref_hier_10.py`): $dy/dq$ by
`mp.diff` versus both boxed forms agrees to 12 significant digits at
$x\in\{-0.5,0,0.5,1,2,3,4.7\}\times q\in\{0.2,0.5,0.85\}$ — including the two invariant points
$x=1,3$ where all three vanish.

**(2) Sign trichotomy, including $x\in(-1,0]$ — HOLDS.** The argument correctly refuses to use
sign-definiteness of $h(y)=(y-T)-(\ln y-\ln\Gamma)$ (which is false — the "one delicate point"
paragraph is exactly right) and instead reads the sign off (E). The $(-1,0]$ clause is handled
properly: there $T(x)\le0<y$ forces $u>0$ hence $dy/dq>0$, while the *reason* differs from the
$(0,\infty)$ case (the lower barrier is $0$, not $T$) — the file says so. Signs confirmed
numerically at $x=-0.5$ ($+$), $0$ ($+$), $0.5$ ($+$), $2$ ($-$), $4.7$ ($+$), $1,3$ ($0$).

**(3) Bijection onto the stated ranges — HOLDS.** Continuous $+$ strictly monotone on the open
interval $(0,1)$ $\Rightarrow$ bijection onto the open interval between the one-sided endpoint
limits, which exist by monotonicity. The limits are supplied with the required one-sidedness by
Prop. 1.5: 1.5(1) is a $q\to1^-$ statement with an explicit rate $\kappa^{-1}|\Gamma-T|$;
1.5(2) is $q\to0^+$ on compacts of $(0,\infty)$ **plus** the separate value at $x=0$
($e_q\to0=T(0)$); 1.5(3) is the $q\to0^+$ statement on $(-1,0)$ giving $0$, *not* $T<0$ — which
is precisely why the third range starts at $0$. The case list
$(-1,0]\cup(0,1)\cup\{1\}\cup(1,3)\cup\{3\}\cup(3,\infty)$ is exhaustive. Numerically at
$q=10^{-8}$/$1-10^{-10}$: $x=0.5\to0.375000009$ vs $T=0.375$ and $0.886227$ vs $\Gamma$;
$x=2\to3.0$ vs $T$ and $2.0$ vs $\Gamma$; $x=-0.5\to1.9\cdot10^{-5428681}$ (i.e. $\to0$) and
$1.7724539$ vs $\Gamma(0.5)$ ✔ — the $(-1,0)$ caveat is real and correctly stated.
*Only nitpick:* "$q\mapsto\mathfrak F_q(x)$ is a real-analytic strictly monotone bijection" is
proved for fixed $x$; joint real-analyticity in $(q,x)$ follows from the same $\Psi$ (now
analytic in $(q,y,x)$ on $(0,1)\times(0,\infty)\times(-1,\infty)$) and would be worth one
sentence, since §9's open question asks about joint convexity.

### 10. Remark 7.6

**(a) Term test / moving identity — HOLDS.** The reduction to $\sum\Phi_q(t_n)$ is Prop. 7.4;
the trichotomy $t_n\to0$ / $t_n\to L\ne e_q$ / $t_n\to\infty$ is exhaustive for the purposes used.
The linearization $\Phi_q(e_q(1+\varepsilon))=e_q\Phi_q'(e_q)\varepsilon+O(\varepsilon^2)$ is
correct, and the proviso "$\sum\varepsilon_n^2<\infty$" for equivalence with $\sum\varepsilon_n$
is honestly stated rather than glossed — good.

**(b) The growth sandwich — HOLDS; the $n\ge3$ restriction is NECESSARY and exactly right.**
Re-derivation: (E) at $x=n$ gives $(1-q)(\mathfrak F_q(n)-T(n))=q(\ln n!-\ln\mathfrak F_q(n))$;
the upper bound needs $\ln\mathfrak F_q(n)\ge0$, i.e. $\mathfrak F_q(n)\ge1$, true for $n\ge1$ by
the Prop. 1.3 sandwich ($\min(T(n),n!)\ge1$). The lower bound $\mathfrak F_q(n)\ge T(n)$ needs
$n!\ge T(n)$, which holds at $n=1$ (equality), **fails at $n=2$** ($2!=2<3=T(2)$), and holds for
$n\ge3$. Numerically (`ref_hier_10.py`), scanning $n=1..40$ for $q\in\{0.25,0.5,0.9,0.99\}$: the
two-sided bound holds at every $n$ **except $n=2$**, where $\mathfrak F_q(2)-T(2)$ is
$-0.121,-0.300,-0.811,-0.980$ respectively. So "$n\ge3$" is not a convenience — it is sharp.
(The bound is also true at $n=1$; if a tidier statement is wanted, "$n=1$ or $n\ge3$".)
$\mathfrak F_q(n)^{1/n}\to1$ confirmed: at $q=0.5$, $n=10/10^2/10^3/10^4$ gives
$1.520,1.0898,1.01322,1.001775$; at $q=0.9$ essentially the same. $\ln\mathfrak F_q(n)=2\ln n+O(1)$ ✔.
*Nitpick:* "$n^2/2\le\mathfrak F_q(n)\le n^2$ for all large $n$" hides a $q$-dependence (it needs
$\tfrac12+\kappa\ln n\le\tfrac n2$); write "$n\ge n_0(q)$". The conclusion is unaffected because
$\mathfrak F_q(n)^{1/n}\to1$ only needs the two-sided polynomial bound eventually.

**(c) Naive deformed exponential diverges everywhere — HOLDS.** $\ln t_n=n\ln x-2\ln n+O(1)$
$\to+\infty$ ($x>1$), $\to-\infty$ ($0<x\le1$, with $t_n\asymp2/n^2$ at $x=1$); in neither case
$t_n\to e_q$, so (a) applies. The set of convergence is empty. Correct, and the $x\le0$ exclusion
is properly flagged (terms leave $(0,\infty)$; the fold is undefined, not divergent).

**(d) Fold-zeta — HOLDS.** Same mechanism; the observation that "nothing about $\zeta$ is used"
is the right level of generality.

**(e) Radius exactly $1$ — HOLDS.** $R=1/\limsup\mathfrak F_q(n)^{-1/n}=\lim\mathfrak F_q(n)^{1/n}=1$
by (7.6.1), for every $q\in(0,1)$; jumps to $\infty$ only at $q=1$ where $\mathfrak F_1(n)=n!$.
*Nitpick:* the parenthetical "(and at $q=0$)" is true for the tail but the series as written
starts at $n=0$, and $\mathfrak F_0(0)=T(0)=0$ makes that term undefined; at $q\in(0,1)$ there is
no problem ($\mathfrak F_q(0)=e_q>0$). Start the $q=0$ aside at $n=1$.

---

## Must-fix list (ordered by severity)

1. **[REAL GAP — §5.1/§5.3]** Theorem D(b) proves only that order $k-1$ fails at $q=1$; Theorem E's
   $p^{\min}(k,1)=k$ needs every $j\le k-1$ to fail. Insert the induction
   "$\ell_k^{(i)}\to+\infty$ for $1\le i\le k$" (text supplied in §6 above). Without it, $q=1$
   minimality is proved only for $k\le2$. *No stated result is false.*
2. **[REAL GAP, trivial — §2]** Cor. 2.2 applies Lemma 2.1 to a $\ln^2$ bound while Lemma 2.1 is
   stated for a single $\ln$. Restate Lemma 2.1 with $\ln^s(ex)$, $s\ge0$.
3. **[WORDING — §5.2]** "Theorem B applies verbatim" at $q=0$: B(3) degenerates to $F^{(k+1)}\ge0$.
   Add "with $\ge$ in place of $>$". (Conclusion unaffected.)
4. **[OMISSION — §3]** Add the level-$k$ analogue of `deformed_factorial.md` Remark 3.4: the MZ
   limit at the wrong order $p=k$ **converges**, to $f_k+\binom x{k+1}(1-q)$ — verified
   numerically at $k=2$. This is the trap that most endangers a reader at higher levels.
5. **[OVER-READING RISK — §4]** State explicitly in Remark B.2 that for $j<k$ the impostor is only
   *eventually* $j$-convex, with the $k=2$ counter-samples ($F'(0.3)<0$, $F''(0.1)<0$ at the
   endpoint $\varepsilon$); globality is special to $j=k$ (and to $k=1$, where Prop. G(3),(4) do
   give global convexity and global monotonicity on $[2,\infty)$).
6. **[RIGOUR POLISH — §2]** Replace Lemma 2.3(d)'s dominated-convergence/Riemann-sum sentence by
   the finite Hurwitz identity $\sum_N\binom N{k-1}(x+N)^{-j}=\sum_{r<k}a_r(x)\zeta(j-r,x)$, from
   which both the asymptotics and the monotone decrease follow by inspection.
7. **[PRESENTATION — §3.2]** Prop. C.1 recovers only H.4(i); either say so or add
   $\operatorname{osc}_{\mathbb R}\pi^{(k+1)}=2\delta_k(T+1)/(2\pi)$ to get the H.4(ii) analogue.
   Optionally quantify C(b) with $\delta_k(T)\le qk(k+1)/(2(T-1)^2)$ (already proved in B(6)).
8. **[EDITORIAL — §0.5]** Lemma 0.6(3): make statement and proof agree on $\ln$ vs $\ln^2$; note
   that $\zeta(r,x)\le\int_{x-1}^\infty$ needs $x>1$; flag the forward reference to Lemma 2.1.
9. **[EDITORIAL — `deformed_factorial.md` §7.6]** "for all large $n$" $\to$ "$n\ge n_0(q)$" in
   (b); start the $q=0$ aside of (e) at $n=1$.
10. **[EXTERNAL, inherited]** The Moak (1980) attribution in Remark G.3 is still a
    publisher/secondary summary. Blocker for the *citation* in paper 2, not for any theorem here.
11. **[MERGE HYGIENE]** Both files use "Definition 0.4 / Lemma 1.1 / Lemma 2.1 / Prop. 6.1";
    renumber on merge into `paper2/sections/`.

---

## Verdict

**`theorems/deformed_hierarchy.md` — sound; ready for paper 2 after fixes 1–5.**
I attacked the definitions, the two closed forms, the Sign Lemma, the MZ hypothesis table at
$p=k+1$, the impostor window at its endpoint and above it, and every numerical claim in §6, and
**found no false statement**. What can be cited as PROVED, unconditionally: Lemma 0.4 (polynomial
half), Theorem 0.7 (the $L_k$ closed form and its difference calculus — the Pascal-kernel proof
is correct including the delicate backward expansion), Lemma 1.1 (the exact order count and the
deficiency $1-q$), **Lemma 2.3 the Sign Lemma** (with the strict global positivity
$\ell_k^{(k+1)}>0$ on *all* of $(0,\infty)$, which is the load-bearing new fact), Corollary 2.4,
Proposition C, Proposition C.1, Theorem B and Corollary B.1 (for $q\in[0,1)$), Propositions 6.1
and 6.2 (the count; $x_2^\star$ remains NUMERICAL). Citable as PROVED-modulo-CITED: Theorems A,
D(a), E — all resting on the single verbatim Marichal–Zenaïdi Theorem 1.4, whose hypotheses I
verified line by line at $p=k+1$ and at $p=k$. The one genuine logical gap is fix 1 ($q=1$
minimality for $k\ge3$), and it is repaired by three lines the file already almost contains; fix
2 is a one-line restatement. Novelty framing is honest: the engine is cited, the phenomenon is
conceded to be precedented, and what is claimed as new (the deformed ladder, the uniform
order-shift, the Sign Lemma, the $(1-q)(2\pi)^{-(k+1)}$ window) is exactly what is proved here.

**`theorems/deformed_factorial.md` Prop. 1.6 and Remark 7.6 — sound; ready as they stand.**
Proposition 1.6 is the cleanest argument in either file: (M) is an exact identity re-derived
independently and confirmed to 12 digits across $21$ $(x,q)$ pairs; the implicit-function
hypotheses are complete (real-analyticity of $\Psi$, $\partial_y\Psi>0$ everywhere, global
uniqueness of the zero); the sign trichotomy is correct on all of $(-1,\infty)$ including the
$(-1,0]$ clause where the barrier changes from $T$ to $0$; and the bijection statement (3) is
exactly matched to the one-sided limits proved in Prop. 1.5(1),(2),(3), with the $(-1,0)$ caveat
doing real work. All of 1.6(1),(2),(3) may be cited as PROVED. Remark 7.6 likewise: (b)'s
two-sided bound, the $n\ge3$ restriction (sharp — $n=2$ is the unique failure, confirmed
numerically for four values of $q$), $\mathfrak F_q(n)^{1/n}\to1$, the everywhere-divergence of
the fold exponential and fold zeta, and the radius-exactly-$1$ claim all hold; only two cosmetic
$q$-uniformity/indexing nitpicks (fix 9). Both are paper-2 ready.

---

## Addendum — independent cross-check of the Theorem B window (`ref_hier_5.py`)

The window numbers in §5 above were computed from the Sign-Lemma series. A slower, **fully
independent** run (`scratch/ref_hier_5.py`, direct `mpmath` numerical differentiation of
$F=f_k+\varepsilon(\cos2\pi x-1)$ built from the $\lambda$-closed form, no series used) returns
the *same* values to every printed digit:

| $k$ | $\min_{(0,20]}F^{(k+1)}$ at $\varepsilon^{\max}_k$ | at $1.5\,\varepsilon^{\max}_k$ |
|---|---|---|
| 1 | $+0.025635411$ (x=20) | $-0.22436459$ **violation** |
| 2 | $+0.025305655$ (x=19.75) | $-0.22469434$ **violation** |
| 3 | $+0.024984408$ (x=19.5) | $-0.22501559$ **violation** |

So Theorem B(3) and the admissibility of the endpoint do **not** rest on the Sign Lemma being
correct: they are confirmed by a computation that never invokes it.

**Two additions to must-fix item 5, from the same run.** The lower-order derivatives of the
impostor at $\varepsilon=\varepsilon^{\max}_k$, $q=0.5$:

- $k=2$: $F'(0.2)=-0.0048$, $F'(0.5)=-0.0522$; $F''(0.2)=-0.4424$. ($F'(20)=120.3$, $F''(20)=11.4$.)
- $k=3$: $F'(0.2)=-0.0188$, $F'(0.5)=-0.0227$; $F''(0.2)=-0.0762$; $F'''$ negative nowhere sampled.
- **$k=1$: $F'(0.2)=-2.87$, $F'(0.5)=-0.982$, $F'(1.0)=-0.0386$.** This is a direct numerical
  confirmation that the warning in `deformed_factorial.md` **Definition 0.5** is *necessary*, not
  pedantic: Prop. G(4)'s "strictly increasing on $[1,\infty)$" is a statement about
  $\Phi_q\circ\mathfrak F_\varepsilon$ (i.e. $F'>0$ on $[2,\infty)$) and is **false** if read about
  $F$ on $[1,\infty)$ — $F'(1)<0$ here. The unit-shift caveat is load-bearing exactly where the
  file says it is, and the hierarchy file inherits it correctly (Theorem B(4) claims only
  *eventual* $j$-convexity for $j\le k$, never monotonicity on $[1,\infty)$).
