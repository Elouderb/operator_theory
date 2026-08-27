# Adversarial referee report — `theorems/window_sharpness.md`

*Card `1aa82d06`. Referee `opus-referee-window`, 2026-08-26/27. Independent re-derivation from the
statements; the LP machinery of `tests/test_window_sharpness.py` was used only for cross-checks.
Scratch: `scratch/ref_win_1.py` … `scratch/ref_win_5.py`. No edit was made to the theorem file.*

**Headline.** The mathematical core survives. Lemma 2.2 (both directions), Theorem 3.3(a)(b)(c),
Proposition 3.4, Proposition 3.5, Corollary 3.7 with every closed form and every table entry,
Corollary 5.1, Lemma 6.1 and Theorem 6.2 are all correct as stated, and I could not break any of
them. What I did break, or found needing repair, is a short list of **five defects**, none fatal:

* **D1 (genuine error, twice).** Rem. 2.3 and §5.1: *"the [finite-range] window … blows up as
  $B\downarrow0$"* is **false for every $k\ge2$**. $\ell_k^{(k+1)}(0^+)$ is **finite** for $k\ge2$
  (the $N=0$ term of the Sign-Lemma series carries $\binom0{k-1}=0$); e.g.
  $\ell_2^{(3)}(0^+)=2\zeta(2)=3.2898681\ldots$, $\ell_3^{(4)}(0^+)=3\zeta(3)/1=\ldots$ (below).
  Only at $k=1$ does it blow up ($\ell_1^{(2)}=\psi'\sim x^{-2}$).
* **D2 (numerical, §5.2).** The five $F''$ values and $w^{\star\prime\prime}(0.1)$ are each off by
  a constant $\approx4.2\cdot10^{-5}$. The $F'$ row and $f_2''(0.1)=-0.59021$ are correct.
* **D3 (proof gap, Thm. 3.3(a) uniqueness).** The one-line justification of "max and min of $K_r$
  are each attained at a single point" cites only the **odd** Bernoulli zero count, which covers
  $r$ even $\ge4$; $r$ odd needs the **even** count ($B_{2m}$ has exactly two zeros in $[0,1]$),
  and $r=2$ is a separate one-liner. Provable, but as written the general-$k$ uniqueness rests on
  numerics for $r\le7$ only.
* **D4 (missing attribution, Lem. 2.1).** "$k$-convex $\Rightarrow F\in C^{k-1}$ and $F^{(k-1)}$
  convex" is **Popoviciu's regularity theorem**, cited nowhere. It is the load-bearing step of
  the whole file (it is what licenses the passage to the measure category).
* **D5 (class caveats).** Thm. 6.2 says "the supremum is attained" without naming the class (it is
  attained among Lipschitz $p$, not in the real-analytic class of Thm. 4.1 — Rem. 6.4(i) says so
  later, but the theorem statement should); and Lem. 6.1's sandwich silently needs $m>0$ **and**
  $M>0$, which fails in the $e_q<a<1$ regime where `third_strip_order.md` Rem. 3.6 has $m<0$.

Everything else below is HOLDS.

---
## 1. Lemma 2.1 and Lemma 2.2 (the Reduction Lemma) — **HOLDS WITH FIX**

### 1.1 Lemma 2.1 — HOLDS WITH FIX (D4: missing citation)

The chain "$k$-convex $\Rightarrow F^{(k-1)}$ exists and is convex $\Rightarrow F^{(k)}$
nondecreasing where defined $\Rightarrow dF^{(k)}=\mu_F\ge0$" is correct, but the **first arrow is
not elementary and is not in `deformed_factorial.md` Def. 0.4**. Def. 0.4 there gives only the
*converse-direction* equivalences under $C^p$/$C^{p+1}$ regularity ("For $u\in C^p$ … iff
$u^{(p)}$ is nondecreasing"); it says nothing about automatic regularity. The needed statement is
**Popoviciu's regularity theorem**: an $n$-convex function on an *open* interval (all divided
differences of order $n$ nonnegative) is of class $C^{n-2}$ there, and $u^{(n-2)}$ is convex.
With $n=k+1$ this is exactly "$F\in C^{k-1}$ and $F^{(k-1)}$ convex".

*Fix.* Add the citation (T. Popoviciu, *Les fonctions convexes*, Hermann 1944; or
Kuczma, *An Introduction to the Theory of Functional Equations and Inequalities*, 2nd ed.,
Ch. 15, Thm. 15.8.4 / Roberts–Varberg Ch. VIII) and label the step **[CITED]**. Everything in
§§2–5 rests on it: it is what licenses replacing "$k$-convex" by "$F^{(k+1)}\ge0$ as a measure"
and hence the whole simplex argument. Without it, Lem. 2.1 is at best **[PROVED for $F\in C^{k+1}$]**.
Openness matters: the interval is $(0,\infty)$, so this is fine — but note the *eventual* axiom in
Lem. 2.2(2) is stated on the **closed** half-line $[B,\infty)$; use $(B,\infty)$ or $(B',\infty)$
with $B'<B$, which costs nothing.

### 1.2 Lemma 2.2(1) — sufficiency — **HOLDS**

`c_k` verified: `deformed_hierarchy.md` Lem. 0.4 gives $\mathcal P_k(x)=\binom{x+k-1}{k+1}$, a
degree-$(k+1)$ polynomial with leading coefficient $1/(k+1)!$, so $\mathcal P_k^{(k+1)}\equiv1$
for **every** $k$; hence $A=(1-q)c_k=1-q$ with $c_k\equiv1$. ✔ (window_sharpness's
$\mathcal P_k$ agrees with `deformed_hierarchy.md` — no off-by-one.)

The Sign Lemma (`deformed_hierarchy.md` Lem. 2.3) gives $\ell_k^{(k+1)}>0$ **on all of
$(0,\infty)$**, strictly, for every $k\ge1$ and every $x>0$ — not merely $\ge0$, and with no
domain restriction. So $\nu_w\ge-(1-q)dx\Rightarrow\mu_F\ge q\ell_k^{(k+1)}dx>0$. ✔
Both the Lebesgue-decomposition restatement ($\nu_w^{\mathrm s}\ge0$ and
$\operatorname{ess\,inf}\nu_w^{\mathrm{ac}}\ge-A$) and the "$\ge$" as measures are equivalent. ✔

### 1.3 Lemma 2.2(2) — necessity — **HOLDS** (the limit argument *is* rigorous)

I attacked this hardest; it survives. The proof never takes a limit *of measures*: it fixes one
Borel $S\subseteq[0,1)$, uses $\nu_w(S+n)=\nu_w(S)$ (exact, by periodicity of the measure), bounds
the a.c. part by the **deterministic** scalar $\bigl[(1-q)+q\ell_k^{(k+1)}(n)\bigr]|S|$ using that
$\ell_k^{(k+1)}$ is strictly decreasing (Sign Lemma), and lets $n\to\infty$ in a scalar inequality.
No dominated convergence, no weak-$*$ limit, no smoothness of $w$ is involved. The conclusion
"$\nu_w(S)\ge-(1-q)|S|$ for every Borel $S\subseteq[0,1)$" is literally the definition of
$\nu_w+(1-q)dx\ge0$ as a measure. ✔ The "eventual $=$ global" claim in (3) is immediate from the
same proof (only $n>B$ is used). ✔ Note that monotonicity of $\ell_k^{(k+1)}$ is not even needed —
$\sup_{[n,n+1]}\ell_k^{(k+1)}\to0$ suffices — so the step is robust.

### 1.4 Class question: does $\mathcal R=\mathrm{BV}^k$ match Prop. G / Thm. B? — **HOLDS**

Prop. G and Thm. B are stated for the *specific* real-analytic profile $\varepsilon(\cos2\pi x-1)$
and never impose a regularity class on competing $w$; the *axioms* (Def. 0.4, Def. 0.5 of
`deformed_factorial.md`) are divided-difference statements with no smoothness attached. So
$\mathrm{BV}^k$ is legitimate, and Prop. 3.5 supplies $C^\infty$ profiles with the same
supremum — meaning the headline "beats the cosine by $\pi^2/4$" is *not* an artefact of leaving
the smooth category. ✔ I checked the one place where roughness could bite: Prop. 4.1(5) needs
$\Phi_q\circ\mathfrak F_{w^\star_1}$ to be neither eventually 2-convex nor 2-concave, and the
"$F'$ jumps" argument is correct precisely because a 2-convex function on an open interval is
$C^1$ (Popoviciu again, $n=3$) — so D4's citation is load-bearing here too.

### 1.5 **D1 — Remark 2.3 and §5.1 contain a false clause. BROKEN (minor).**

> Rem. 2.3 / §5.1: "*the window grows by the factor $1+q\ell_k^{(k+1)}(B)/(1-q)$ — which blows up
> as $B\downarrow0$*".

$\ell_k^{(k+1)}(0^+)$ is **finite for every $k\ge2$**. From the Sign Lemma series
$\ell_k^{(k+1)}(x)=k!\sum_{N\ge0}\binom N{k-1}(x+N)^{-(k+1)}$, the only term that could blow up as
$x\downarrow0$ is $N=0$, whose coefficient is $\binom0{k-1}=0$ unless $k=1$. Hence

| $k$ | $\ell_k^{(k+1)}(0^+)$ | verified numerically at $x=10^{-3}$ |
|---|---|---|
| 1 | $+\infty$ ($\psi'\sim x^{-2}$) | $1.000002\cdot10^{6}$ |
| 2 | $2\zeta(2)=3.2898681\ldots$ | $3.2826688$ |
| 3 | $3(\zeta(2)-\zeta(3))=1.3286315\ldots$ | $1.3271960$ |
| 4 | finite ($\approx0.8135$) | $0.8130608$ |

(`scratch/ref_win_3b.py`.) *Fix:* replace "blows up as $B\downarrow0$" by "is bounded by
$1+q\,\ell_k^{(k+1)}(0^+)/(1-q)$, finite for $k\ge2$ and infinite only at $k=1$", in **both**
Rem. 2.3 and §5.1. Nothing else changes: the *conclusion* of Rem. 2.3/§5.1 — that the finite range
never binds and the sup is governed by the constraint at infinity — is untouched, since it only
uses $\ell_k^{(k+1)}>0$ and $\to0$.

---

## 2. Theorem 3.3 — the three sharp constants

### 2.1 (a) $\sup\operatorname{osc}w=(1-q)\Omega_{k+1}/(k+1)!$ — **HOLDS** (value); **HOLDS WITH FIX** (uniqueness)

*Value.* The LP-over-a-simplex argument is correct and, in my judgement, airtight. The
substitution $\rho=\nu_w+A\,dx$ turns the constraint into "$\rho\ge0$, $\rho(\mathbb T)=A$", the
objective $w(x)-w(y)=\int[K_r(x-t)-K_r(y-t)]d\rho$ is linear in $\rho$, and
$\le\operatorname{osc}(K_r)\cdot A$ is immediate; the Dirac attains it. I re-derived this from the
statement of $\mathrm P_r(A)$ without reading the file's proof and got the same thing. The
translation-to-oscillation reduction (Rem. 1.2) is also correct: with $w(1)=0$ the value $0$ lies
in the range of $w$, so $\|w\|_\infty\le\operatorname{osc}w$ always, and placing $\operatorname{argmin}w$
at an integer gives equality — hence $\sup\|w\|_\infty=\sup\operatorname{osc}w$ exactly. ✔

*This is a genuine one-sided (not Favard) problem and the answer is the classical one.* Independent
sanity check: I wrote my own LP **from the statement** (grid values $w_0,\dots,w_{N-1}$, cyclic
$(k+1)$-st differences $\ge-Ah^{k+1}$, maximize $w_d-w_0$ over all offsets $d$; `scratch/ref_win_4.py`,
scipy HiGHS) and reproduced the file's group-4 table to every printed digit:

| $k$ | $q$ | sharp | my LP $N{=}100$ | my LP $N{=}200$ | rel. err. | argmax/$N$ |
|---|---|---|---|---|---|---|
| 1 | 0.25 | 0.09375000 | 0.09375000 | 0.09375000 | $1.4\cdot10^{-14}$ | 0.500 |
| 1 | 0.50 | 0.06250000 | 0.06250000 | 0.06250000 | $2.3\cdot10^{-14}$ | 0.500 |
| 2 | 0.25 | 0.01202813 | 0.01203056 | 0.01202918 | $8.7\cdot10^{-5}$ | 0.575 |
| 2 | 0.50 | 0.00801875 | 0.00802038 | 0.00801945 | $8.7\cdot10^{-5}$ | 0.575 |
| 2 | 0.90 | 0.00160375 | 0.00160407 | 0.00160389 | $8.7\cdot10^{-5}$ | 0.575 |

and the $k=2$ offset $\to1/\sqrt3=0.5773503$, the exact separation of the two critical points of
$B_3$ at $(3\mp\sqrt3)/6$ (sympy, exact: $|c_1-c_2|=1/\sqrt3$). ✔

**D3 — the uniqueness clause.** The parenthesis
> "*since $\max$ and $\min$ of $K_r$ on the circle are each attained at a single point (classical
> zero count for Bernoulli polynomials: $B_{2m+1}$ vanishes on $[0,1]$ exactly at $0,\frac12,1$ for
> $m\ge1$, and $B'_{2m}=2mB_{2m-1}$; verified numerically for $r\le7$)*"

is **incomplete as an argument**. Written out, $B_r'=rB_{r-1}$, so the critical points of $B_r$ on
the circle are the zeros of $B_{r-1}$ in $[0,1)$, and there are two regimes:
* $r$ **even** $\ge4$: $B_{r-1}$ is odd-index $\ge3$, zeros exactly $\{0,\tfrac12,1\}$ — the quoted
  fact; two circle points. ✔
* $r$ **odd** $\ge3$: $B_{r-1}$ is even-index, and one needs the *other* classical count —
  **$B_{2m}$ has exactly two zeros in $(0,1)$** ($m\ge1$) — which the file does **not** quote; the
  endpoints are not critical since $B_r'(0)=rB_{r-1}\ne0$.
* $r=2$: $B_1(x)=x-\tfrac12$ has the single zero $\tfrac12$, and $0\equiv1$ is a corner of $K_2$
  which is a strict extremum — a separate one-liner.

*Fix:* quote both zero counts (standard; e.g. Lehmer, *Amer. Math. Monthly* 47 (1940) 533–538, or
NIST DLMF 24.4 / Nörlund) and label the uniqueness clause **[CITED]** rather than **[PROVED]**;
handle $r=2$ separately. As written, the "attained **exactly** by the Bernoulli monospline" claim
is proved only for $r\le7$ (the numerical check), while the **value** is proved for all $k$.
My sympy run confirms both counts for $r\le8$ (`scratch/ref_win_1.py`).

### 2.2 (b) $\sup2|\widehat w(1)|=2(1-q)/(2\pi)^{k+1}$ — **HOLDS**

Independently: $\widehat{\nu_w}(1)=\widehat\rho(1)$ (the $-A\,dx$ part has zero first Fourier
coefficient), $\widehat w(1)=\widehat\rho(1)/(2\pi i)^{k+1}$, and $|\widehat\rho(1)|
=|\int e^{-2\pi it}d\rho|\le\rho(\mathbb T)=A$ with equality iff $\rho$ is a point mass. Hence
$2|\widehat w(1)|\le2A/(2\pi)^{k+1}$. ✔ The referee-prompt's alternative route
($|\widehat{w^{(r)}}(1)|\le\frac12\int|w^{(r)}|$) is *weaker*: it gives $2|\widehat w(1)|\le
\mathrm{TV}(\nu_w)/(2\pi)^r\le2A/(2\pi)^r$ by Thm. 3.3(c) — same constant, but only via (c), and
with a wrong equality analysis (that bound is sharp only for the *two*-atom $\pm$ measure, which
is not admissible here). The file's route is the right one. ✔

Sharpness cross-check, independent of the file: I solved the truncated-Fourier LP myself
(maximize $a_1$ over $\rho=A+\sum_{n\le M}(a_n\cos+b_n\sin)\ge0$ on a 2000-point grid,
`scratch/ref_win_5.py`) and got the **Fejér** value $\frac{2A}{(2\pi)^r}\cos\frac\pi{M+2}$ to
$\le9\cdot10^{-7}$ relative at $M=4,8,16,32$, $k=1,2$, rising to $2A/(2\pi)^r$. ✔ And
$\varepsilon^{\max}_k/\sup=0.500000$ to machine precision at every tested $(k,q)$ — the "exactly
$\tfrac12$ at every $k$ and every $q$" claim is exact and trivially so, since both sides carry the
same factor $(1-q)/(2\pi)^{k+1}$. ✔

### 2.3 (c) $\sup\|w^{(k+1)}\|_\infty=+\infty$, $\sup\mathrm{TV}=2(1-q)$ — **HOLDS**

The $\mu$-family is admissible ($\nu_\mu\ge-A$, mean zero) and $\|\nu_\mu\|_\infty\to\infty$. ✔
The TV computation: $\int_0^1|-A+\rho'_{\mathrm{ac}}|+s\le A+a+s=2A$ with equality iff
$\rho_{\mathrm{ac}}=0$ — correct, since $|\rho'-A|=A+\rho'$ forces $\min(A,\rho')=0$ a.e. and
$A>0$. ✔ Note "attained **exactly** by the $w$ with $w^{(k+1)}=-(1-q)$ a.e." describes a *class*
(any singular $\rho$ of mass $A$, e.g. several Diracs or a Cantor measure), not the monospline
alone; the file's "(so by $w^\star$, and *not* by the cosine)" is consistent with that reading but
could be misread as uniqueness. Cosmetic.

### 2.4 Proposition 3.4 (elementary $k=1$) — **HOLDS**

The chord proof is correct and self-contained. Two details I checked: (i) the identity
"linear interpolant of $t^2$ at $a,b$ minus $x^2$ $=(x-a)(b-x)$" is right; (ii) the equality
analysis needs $x_M-a=b-x_M=\tfrac12$ **and** $v$ affine on $[a,b]$, both correctly demanded.
$\Omega_2=B_2(0)-B_2(\tfrac12)=\tfrac16+\tfrac1{12}=\tfrac14$, $\Omega_2/2!=\tfrac18$. ✔
Consistency of the two forms of the extremal: $-\tfrac A2\operatorname{dist}(x,\mathbb Z)^2
=\tfrac A2\{x+\tfrac12\}(1-\{x+\tfrac12\})-\tfrac A8$, a translate plus a constant. ✔

### 2.5 Proposition 3.5 ($\mu$-family, sup not attained in $C^{k+1}$) — **HOLDS**

$\rho_\mu\to A\delta_0$ weak-$*$ and $K_r$ continuous for $r\ge2$ give uniform convergence. ✔
Strictness in $C^{k+1}$ follows from the equality analysis of (a) (a Dirac is not a.c.) — but note
this inherits **D3**: for $r>7$ the equality analysis is only numerically supported. The weaker
statement "not attained in $C^{k+1}$" can be had unconditionally without the uniqueness clause:
if $\nu_w\in L^\infty$ with $\nu_w\ge-A$ and $\int\nu_w=0$, then $\rho$ is a.c. and
$|\widehat\rho(1)|<A$ strictly, so already **(b)** is not attained; for **(a)** one can argue
$\operatorname{osc}(K_r*\rho)<A\operatorname{osc}K_r$ whenever $\rho$ is a.c., since
$K_r(x-\cdot)$ is not $\rho$-a.e. equal to $\max K_r$. *Suggested fix:* state it that way and
decouple Prop. 3.5 from the Bernoulli zero count.

---

## 3. Corollary 3.7, the table, and the cosine ratios — **ALL HOLD**

Recomputed **exactly** in sympy (`scratch/ref_win_1.py`), $\Omega_r$ by solving $B_r'=0$
symbolically, not by grid scan:

| $r$ | $\Omega_r$ exact | closed form claimed | agrees |
|---|---|---|---|
| 1 | $1$ | — | — |
| 2 | $1/4$ | $|B_2|(2-2^{-1})$ | ✔ |
| 3 | $\sqrt3/18$ | $\sqrt3/18$ | ✔ |
| 4 | $1/16$ | $|B_4|(2-2^{-3})$ | ✔ |
| 5 | $\frac{\sqrt{15-2\sqrt{30}}(\sqrt{15}+5\sqrt2)}{450}=0.04891638$ | — | — |
| 6 | $3/64$ | $|B_6|(2-2^{-5})$ | ✔ |
| 7 | $0.05213023$ (closed radical form) | — | — |
| 8 | $17/256$ | $|B_8|(2-2^{-7})$ | ✔ |

* $W_k/(1-q)$: $k{=}1$ $\tfrac18$ ✔ · $k{=}2$ $\sqrt3/108=0.0160375075$ ✔ · $k{=}3$ $\tfrac1{384}$ ✔ ·
  $k{=}4$ $0.000407636514$ ✔ (file 0.000407636) · $k{=}5$ $\tfrac1{15360}$ ✔.
* Odd-$k$ formula $\frac{2\zeta(k+1)(2-2^{-k})}{(2\pi)^{k+1}}$: verified **symbolically identical**
  to $\Omega_{k+1}/(k+1)!$ at $k=1,3,5,7$. ✔
* Ratios (cosine osc $/$ sharp) $=1/[\zeta(k+1)(2-2^{-k})]$ for $k$ odd: $4/\pi^2$, $48/\pi^4$,
  $480/\pi^6$ verified symbolically. ✔ Full list, exact where available:
  $k{=}1$ $4/\pi^2=0.4052847$; $k{=}2$ $\mathbf{9\sqrt3/\pi^3}=0.5027517$; $k{=}3$ $48/\pi^4=0.4927671$;
  $k{=}4$ $0.5010229$; $k{=}5$ $480/\pi^6=0.4992775$; $k{=}6$ $0.5001633$; $k{=}7$
  $80640/(17\pi^8)=0.4999224$. Every entry of the file's table matches to all printed digits, and
  the quoted percentages $50.28,\,49.28,\,50.10,\,49.93$ are correct roundings. ✔
  *(Minor addition the file could make: the $k=2$ ratio has the closed form $9\sqrt3/\pi^3$, and
  $k=7$ is $80640/(17\pi^8)$; the file leaves the even-$k$ entries purely numerical.)*
* **Why it alternates about $\tfrac12$, proved (the file only observes it).** For $k$ odd,
  $\zeta(r)(2-2^{1-r})=2\zeta(r)(1-2^{-r})=2\lambda(r)$ with $\lambda(r)=\sum_{n\ \mathrm{odd}}n^{-r}>1$,
  so the ratio $=1/(2\lambda(r))<\tfrac12$ **strictly, for every odd $k$** — no numerics needed.
  The file should add this line; it upgrades half the alternation claim from NUMERICAL to PROVED.
* $\Omega_{k+1}/(k+1)!\to4/(2\pi)^{k+1}$: correct as an **asymptotic equivalence** ($\sim$, both
  sides $\to0$); the arrow "$\to$" is a typo. The Fourier display in §3.5 is correct up to the
  harmless phase sign ($+\tfrac{(k+1)\pi}2$ vs the direct computation's $-\tfrac{(k+1)\pi}2$, i.e.
  $x\mapsto-x$, which does not change an oscillation). ✔

**"Is the cosine within 5% of optimal?" — No, correctly answered.** ✔

---

## 4. §4 — Proposition 4.1 (sharp Prop. G) — **HOLDS**

Cross-checked against `deformed_factorial.md` §4 line by line.

1. (R),(N) and integer data: verbatim Prop. G(1)(2), and Prop. G's own proof already says "*every*
   1-periodic $p$ with $p(1)=0$ leaves the integer data intact". ✔
2. $f_1=f_q$: `deformed_hierarchy.md` gives $\mathcal P_1(x)=\binom x2=\frac{x(x-1)}2$ and
   $\ell_1=\ln\Gamma$, so $f_1=(1-q)\frac{x(x-1)}2+q\ln\Gamma$ $=f_q$. ✔ Lemma 2.2 at $k=1$ then
   reads $w''\ge-(1-q)$, and Prop. G(3)'s computation $F''=(1-q)+q\psi'-4\pi^2\varepsilon\cos2\pi x$
   is its special case. ✔ Unit shift handled correctly ($\Phi_q\circ\mathfrak F_w=F(\cdot+1)$ on
   $(-1,\infty)$ $\iff$ $F$ on $(0,\infty)$). ✔
3. $\|w\|_\infty\le(1-q)/8$ with the periodic parabola: verified, including the placement
   ($w^\star_1\le0$, $w^\star_1(n)=0$, $\min=-\tfrac{1-q}8$ at half-integers, $w^{\star\prime}_1$
   jumps **up** by $1-q$ at half-integers and is *smooth at the integers*). ✔ The displayed
   $F''=q\psi'(x)dx+(1-q)\sum_n\delta_{n+1/2}$ is right. ✔
4. (C$_0$): $|w^{\star\prime}_1|\le(1-q)/2$ and $f_q'(x)\ge\tfrac32(1-q)+q\psi(2)$ for $x\ge2$, so
   $F'>0$ on $[2,\infty)$ — which is what Prop. G(4)'s "increasing on $[1,\infty)$" means under the
   unit-shift convention flagged at `deformed_factorial.md` Def. 0.5. ✔ **I checked the trap:**
   $F'(1)=f_q'(1)=\tfrac{1-q}2-q\gamma<0$ for $q>1/(1+2\gamma)$, so the claim would be *false* if
   read on $[1,\infty)$ for $F$ — the file gets the convention right.
5. Not eventually 2-convex/2-concave: correct, and the reason given (a 2-convex function on an
   open interval is $C^1$) is Popoviciu at $n=3$ — again **D4**. The $C^\infty$ fallback via
   Prop. 3.5 is correctly stated. ✔

**Corollary 4.2** — HOLDS. $p_{\varepsilon}^{(k+1)}$ has minimum $-\varepsilon(2\pi)^{k+1}$
(exactly, at a point of every period), so by Lem. 2.2 the cosine family's exact admissible set is
$\varepsilon\le(1-q)/(2\pi)^{k+1}$, matching Rem. G.2's "the endpoint is admissible". ✔
$\pi^2/4=2.4674011$. ✔

---

## 5. §5 — the finite range and the low-order failure

### 5.1 §5.1 — **HOLDS** except for the D1 clause (see §1.5 above).

### 5.2 Corollary 5.1 — **HOLDS**

$w^{(j)}=K_{k+1-j}*\rho+\mathrm{const}$ and the Thm. 3.3(a) argument at order $r-j$ give
$\operatorname{osc}w^{(j)}\le A\Omega_{r-j}/(r-j)!$; $\int_0^1w^{(j)}=0$ for $j\ge1$ then gives
$\max w^{(j)}\le\operatorname{osc}w^{(j)}$. ✔ At $j=k$: $\Omega_1=\operatorname{osc}B_1=1$, so
$\operatorname{osc}w^{(k)}\le1-q$, attained by the monospline. ✔

**The inequality direction is right, and I checked the measure-theoretic fine print.** For
$w\in\mathrm{BV}^k$ with $k=2$: $w''$ is BV, hence bounded, hence $w'$ is Lipschitz and $dw'=w''dx$
is *absolutely continuous*. So $F''=(f_2''+w'')\,dx$ with no singular part, and $F$ convex on an
interval $\iff f_2''+w''\ge0$ a.e. there. With $f_2''(0.1)=-0.5902125$ and $\max w''\le\tfrac12$,
$F''\le-0.0902125<0$ on a neighbourhood of $0.1$ by continuity of $f_2''$. ✔ **The conclusion
"no admissible profile can make $F$ convex on $(0,\infty)$" is correct.**

**$f_2''(0.1)$ verified independently.** From `deformed_hierarchy.md`: $\mathcal P_2(x)=\binom{x+1}3
=\frac{(x+1)x(x-1)}6$ (so $\mathcal P_2''(x)=x$) and $\ell_2(x)=L_2(x-1)=\ln G(x+1)$ (equivalently
$\ln\Gamma(x)+\ln G(x)$; both forms agree to 30 digits). At $q=\tfrac12$:
$$f_2''(0.1)=-0.590212512665900457\ldots\quad\text{(mpmath, 30 dps)},\qquad f_2''(0.1)+A=-0.0902125\ldots$$
matching the file's $-0.59021$ and "$\le-0.09$". ✔

### 5.3 **D2 — §5.2's $F''$ row is wrong in the 5th decimal. HOLDS WITH FIX.**

The $F'$ row is right; the $F''$ row and $w^{\star\prime\prime}(0.1)$ are each off by a **constant**
$3.74\cdot10^{-5}$, and I traced the cause exactly.

`tests/test_window_sharpness.py` `monospline()` / `monospline_deriv()` locate $\{-t_0\}
=\operatorname{argmin}B_r$ by a **grid scan with $n=4000$**:
```
vs = [(mp.bernpoly(r, mp.mpf(i)/n), mp.mpf(i)/n) for i in range(n)]
s_ext = min(vs)[1]
```
For $r=3$ this returns $s_{\mathrm{ext}}=0.78875$ instead of $(3+\sqrt3)/6=0.7886751346$ — an error
of $7.49\cdot10^{-5}$ in the knot. Since $w^{\star\prime\prime}(x)=-A\bigl(\{x-t_0\}-\tfrac12\bigr)$
is *linear* in the knot, this shifts $w^{\star\prime\prime}$ by a constant $-A\cdot7.49\cdot10^{-5}
=-3.74\cdot10^{-5}$ everywhere, and $w^{\star\prime}$ by $-1.46\cdot10^{-5}$ at $x=0.1$.

| | file §5.2 | correct (exact knot $(3-\sqrt3)/6$) | grid knot 0.78875 reproduces file? |
|---|---|---|---|
| $w^{\star\prime\prime}(0.1)$ | $-0.19438$ | $-0.1943376$ | $-0.1943750$ ✔ |
| $F''(0.1)$ | $-0.78459$ | $-0.7845501$ | $-0.7845875$ ✔ |
| $F''(0.2)$ | $-0.66216$ | $-0.6621198$ | $-0.6621572$ ✔ |
| $F''(0.3)$ | $-0.05883$ | $-0.0587950$ | $-0.0588324$ ✔ |
| $F''(0.5)$ | $+0.10757$ | $+0.1076080$ | $+0.1075706$ ✔ |
| $F''(1)$ | $+0.38948$ | $+0.3895216$ | $+0.3894842$ ✔ |
| $F'(0.1)$ | $+0.04050$ | $+0.0405144$ | $+0.0404999$ ✔ |

Everything else in §5.2 ($F'(0.2)=-0.03165$, $F'(0.3)=-0.04819$, $F'(0.5)=-0.04256$,
$F'(0.8)=+0.01900$, $F'(1)=+0.08752$, $\|w^\star\|_\infty=0.0080188$, knot $=0.211325$) is correct
to the digits printed. *Fix:* set the knot to the exact $(3\pm\sqrt3)/6$ in the two test helpers
(`mp.findroot` on $B_{r-1}$, or the closed form for $r=3$) and reprint the $F''$ row. **No sign
and no conclusion changes** — the whole point of §5.2 is that these are negative, and they are
negative by $\sim10^{-1}$, not $10^{-5}$.

Collateral: `Omega(r, n=40000)` is likewise a grid scan; its $O(h^2)\approx10^{-9}$ error is inside
the test tolerances ($10^{-8}$), but it is the reason `test_bernoulli_constants` needs a $10^{-8}$
slack at $r=3$ where $10^{-12}$ would otherwise be available. Cheap to fix at the same time.

---

## 6. §6 — the third strip

### 6.1 Lemma 6.1 — **HOLDS WITH FIX (D5)**

Checked against `third_strip_order.md` (2.3), $T''(h)=\eta(T)[u'^2\eta'(T)+u'']$, and
$\sigma=\operatorname{sign}\eta(T)$ constant along the orbit: $\sigma T''=|\eta(T)|\,Q$ with
$Q=u''+\eta'(T)u'^2$, so $\sigma T''\ge0\iff Q\ge0$. ✔ Matches Thm. 4.1(3)'s own reduction
verbatim. The regime labels are right: $1<a<a_+(q)$ has $\eta<0$ hence $\sigma=-1$ hence *concave*;
$e_q<a<1$ has $\eta>0$, $\sigma=+1$, *convex* (Thm. 3.1 / Prop. 3.5 of that file). ✔
$(e^{cu})''=ce^{cu}(u''+cu'^2)$ ✔, so for $c>0$: $Q\ge0\iff e^{cu}$ convex ✔, and
$v(h+1)=\lambda^cv(h)$ ✔.

**D5a.** The sandwich "$e^{mu}$ convex $\Rightarrow Q\ge0\Rightarrow e^{Mu}$ convex" silently needs
**$m>0$ and $M>0$**. The middle implication $Q\ge0\Rightarrow u''+Mu'^2\ge0$ is fine for any
$M\ge\eta'$, but converting it to "$e^{Mu}$ convex" divides by $M$; and "$e^{mu}$ convex
$\Rightarrow u''+mu'^2\ge0$" reverses if $m<0$. `third_strip_order.md` Rem. 3.6 exhibits $m<0$ at
$(q,a)=(0.99,0.999)$, so this is not hypothetical. *Fix:* add "$0<m\le\eta'\le M$" to Lem. 6.1.

### 6.2 Theorem 6.2 — **HOLDS WITH FIX (D5b: name the class)**

I re-derived the whole thing:
* $v=e^{cu}>0$ convex with $v(h+1)=\mu v(h)$, $\mu=e^{-s}<1$, forces $v\downarrow0$, hence
  $v(h)=\int_h^\infty(t-h)d\sigma_v$ with $\sigma_v(E+1)=\mu\sigma_v(E)$. ✔ Converse ✔.
* $V=v\mu^{-h}$ is 1-periodic, linear in $\sigma_0$ with kernel
  $\varphi_h(t)=\mu^{-h}\sum_{t+n>h}\mu^n(t+n-h)>0$. ✔
* **The mediant step is valid.** For the *actual* argmax $h_1$ and argmin $h_2$ of $V$,
  $\frac{\int\varphi_{h_1}d\sigma_0}{\int\varphi_{h_2}d\sigma_0}\le\sup_t\frac{\varphi_{h_1}(t)}{\varphi_{h_2}(t)}
  =\sup_t\frac{V_{\delta_t}(h_1)}{V_{\delta_t}(h_2)}\le\sup_t\frac{\max V_{\delta_t}}{\min V_{\delta_t}}$,
  and translation invariance makes the last quantity $t$-independent. ✔ This is a *quasiconvexity*
  argument, not the simplex/LP argument of §3 — a different and correct proof.
* $\sigma_0=\delta_0$: $v(h)=\sum_{n\ge1}\mu^n(n-h)=\frac{\mu}{(1-\mu)^2}-h\frac\mu{1-\mu}$ ✔;
  $\ln V=\mathrm{const}+\ln(\beta^{-1}-h)+sh$ strictly concave ✔; $h^*=\beta^{-1}-1/s$ ✔;
  $\Delta(s)=\ln\frac\beta s+\frac s\beta-1$ ✔ exactly as displayed.
* $h^*\in(\tfrac12,1)$ ✔: $h^*<1\iff s<e^s-1$; $h^*>\tfrac12$ by monotonicity, and numerically
  $h^*=0.50083,\,0.52081,\,0.58198,\,0.65652,\,0.80678$ at $s=0.01,0.25,1,2,5$.
* $\Delta(s)=s^2/8+O(s^3)$ ✔ (sympy series; and $\Delta(s)/s^2=0.124999998,\,0.1249999999,\,0.125$
  at $s=10^{-3},10^{-4},10^{-5}$). Hence $\sup\|p\|_\infty\to c\ell^2/8$, which is Prop. 3.4 with
  $A=c\ell^2$ — and the linearisation $p''\ge-c\ell^2$ of $Q\ge0$ is right. ✔

**Independent extremality test** (the one thing the file's own test suite does *not* check — see
§8): I evaluated $\ln(\max V/\min V)$ for 40 random multi-atom $\sigma_0$ (2–4 atoms, random
weights) and for a 60-point uniform $\sigma_0$, at $s=0.25,0.5,1,2,4$. **Every** value was
$<\Delta(s)$, and the single Dirac reproduced $\Delta(s)$ to $10^{-8}$:

| $s$ | $\Delta(s)$ | worst random multi-atom | uniform $\sigma_0$ |
|---|---|---|---|
| 0.25 | 0.00780573 | 0.00770454 | 0.00025253 |
| 1.00 | 0.12330156 | 0.12250355 | 0.01568921 |
| 4.00 | 1.66984963 | 1.58197707 | 0.73829000 |

✔ Thm. 6.2's extremality survives an attack it had not previously been subjected to.

**D5b.** "*the supremum is attained*" — attained among **Lipschitz** $p$ (one kink per period), not
in the real-analytic class in which `third_strip_order.md` Thm. 4.1 lives. Rem. 6.4(i) says so
*afterwards*; the theorem statement should say it, exactly as Thm. 3.3 does ("yes in
$\mathrm{BV}^k$; no in $C^{k+1}$"). Also: the class must be shown translation-invariant for
"$\sup\|p\|_\infty=\sup\operatorname{osc}p$" — it is ($v(\cdot+\tau)$ times a constant is again
positive convex with the same $\mu$), but the file asserts it without the one-line check.

### 6.3 Corollary 6.3 — **HOLDS**

$\frac{2\varepsilon_*}{\Delta(s)/c}\big|_{c=m}=\frac{s^2}{2\pi\Delta(s)\sqrt{\pi^2+s^2}}$ ✔ from
`third_strip_order.md`'s $\varepsilon_*=m\ell^2/(4\pi\sqrt{\pi^2+m^2\ell^2})$. Recomputed:
$0.4052832,\ 0.4051358,\ 0.4043581,\ 0.4016341,\ 0.3915116,\ 0.3602758$ at
$s=0.01,0.1,0.25,0.5,1,2$ — **every digit matches** the file. ✔ Limit $4/\pi^2$ ✔ and monotone
decreasing in $s$ over the tested range ✔.

### 6.4 Remark 6.4(ii) — **HOLDS**

Thm. 4.1's proof does discard $m\,p_\varepsilon'^2\ge0$ ("*dropping $m\,p_\varepsilon'^2\ge0$*",
verbatim in `third_strip_order.md` §4), so $\varepsilon_*$ is a lower bound for the true cosine
window; and the exact condition is
$\min_\theta\{-4\pi^2\varepsilon\cos\theta+m(\ell-2\pi\varepsilon\sin\theta)^2\}\ge0$, i.e.
$Q=p''+m(\ell+p')^2$ with $p'=-2\pi\varepsilon\sin\theta$, $p''=-4\pi^2\varepsilon\cos\theta$. ✔
The remark's characterisation is exactly right, and "slightly larger" is correct.

---

## 7. Remark 3.8 — Favard constants and citation quality — **HOLDS WITH FIX**

**The mathematics is right.** I computed $K_r$ from the defining series in sympy and got
$K_0=1$, $K_1=\pi/2$, $K_2=\pi^2/8$ (as a polylog, $=1.23370055$), $K_3=\pi^3/24$,
$K_4=5\pi^4/384$ ($=1.26834754$) — all as the file states. The one-sided constants
$\tfrac12(2\pi)^r\Omega_r/r!$ come out $\pi,\ \pi^2/4,\ \sqrt3\pi^3/27,\ \pi^4/48$
(the file's $(2\pi)^4/768=\pi^4/48$ ✔), and the four ratios are **exactly**
$$2,\qquad 2,\qquad \tfrac{8\sqrt3}9=1.5396007,\qquad \tfrac85=1.6 ,$$
symbolically confirmed (`scratch/ref_win_6.py`). So "the tempting *one-sided $=2\times$ two-sided*
identity is true only at $r=1,2$ and false thereafter" is **correct**. ✔

I also checked the normalisation statement "$\tfrac12(2\pi)^r\operatorname{osc}w\le
K_r\|w^{(r)}\|_\infty$ for 1-periodic $w$" directly at $r=1$ (triangle wave, $\operatorname{osc}=A/2$,
$\tfrac12\cdot2\pi\cdot\tfrac A2=\tfrac{\pi A}2=K_1A$) and $r=2$ (Euler spline of quadratics,
$\operatorname{osc}=A/16$, $\tfrac12\cdot4\pi^2\cdot\tfrac A{16}=\tfrac{\pi^2A}8=K_2A$). ✔

**Citation.** Wikipedia is acceptable *here* — but only because of how narrowly the file uses it:
Rem. 3.8 is a comparison remark, the file says explicitly "*we claim no relation*", "*the proof of
Thm. 3.3 … does not use any cited constant*", and the primary sources are honestly downgraded to
**[CITED-unverified]**. Nothing PROVED depends on it. Still, two improvements are cheap:
1. **Drop the dependence entirely.** $K_1,\dots,K_4$ are *derivable in two lines* from the stated
   series ($\lambda(4)=\pi^4/96\Rightarrow K_3=\pi^3/24$; $\beta(5)=5\pi^5/1536\Rightarrow
   K_4=5\pi^4/384$), which is what my check did. Relabel the *values* **[PROVED from the series]**
   and keep the citation for the **attribution** and for Favard's *extremal theorem*
   $E_0(W^r_\infty)=K_r$ — that theorem, not the constant, is the only genuinely cited object.
2. **Recommended primary source to read at source:** Korneichuk, *Exact Constants in Approximation
   Theory*, CUP 1991, Ch. 3 (Favard's problem, Euler splines) and Ch. 5 (monosplines / one-sided
   problems) — the file already lists it; a single verified theorem number would convert the
   "classical folklore" hedge about the Bernoulli-monospline extremal into a real citation.
   Secondary: Zhensykbaev / Ligun on one-sided approximation by splines; Schoenberg,
   *Cardinal Spline Interpolation* (CBMS 12, 1973) for the Euler-spline/monospline dichotomy.
3. **A free addition:** the ratio one-sided$/K_r\to\pi/2=1.5707963$ as $r\to\infty$ (since
   $\tfrac12(2\pi)^r\Omega_r/r!\to2$ and $K_r\to4/\pi$), which explains why $r=3,4$ sit near $1.54,
   1.6$ and why $r=1,2$ giving exactly $2$ is the anomaly, not the rule. Worth one line.

---

## 8. §7 / `tests/test_window_sharpness.py` — are the checks independent? — **MOSTLY YES**

I ran the suite: **9/9 groups pass**, and its printed §5.2 numbers are byte-identical to the file's
(which is how D2 was localised).

| group | independent of the claimed constants? | comment |
|---|---|---|
| 1 $\Omega_r$, $W_k$, ratios | **yes** | $\Omega_r$ by grid scan of `bernpoly`, then compared to closed forms. Grid error $\sim10^{-9}$ forces the $10^{-8}$ slack at $r=3$; use `findroot` on $B_{r-1}$ instead. |
| 2 unique extrema | **yes**, weakly | asserts the near-argmax indices cluster (`spread < n//50`); adequate, but $r\le7$ only — the general-$k$ claim (D3) is not tested and cannot be. |
| 3 reduction lemma | **yes** | the $1.05\,w^\star$ probe (admissible at $x=0.05$, inadmissible at $x=1000$) is a genuine, well-designed test of Lem. 2.2's asymmetry. |
| 4 grid LP | **yes** — the strongest check in the file | constraint matrix built from cyclic $(k+1)$-differences only; nothing Bernoulli enters. I reimplemented it from scratch and reproduced every digit. |
| 5 Fourier LP | **yes** | LP value vs Fejér vs $2A/(2\pi)^r$ — a real two-way check. My independent LP agrees. |
| 6 third strip | **NO — this is the gap** | `brute` scans **only the single-kink family**, i.e. it verifies that $\Delta(s)$ is the oscillation *of the claimed extremal*, never that no other $\sigma_0$ beats it. The file's own table admits this ("*against a brute-force scan of the single-kink family*"), but the effect is that Thm. 6.2's **extremality** had no numerical support at all. **Fix: add a multi-atom / random-$\sigma_0$ test** (I wrote one — `scratch/ref_win_5.py` — and it passes). |
| 7 Favard | **yes** | $K_r$ from the series *and* from the Euler spline; ratios $2,2,1.5396007,1.6$ reproduced. |
| 8 §5.2 values | **no (sign-only)** | asserts only signs, so it is blind to D2. Add value assertions at $10^{-6}$ once the knot is exact. |
| 9 $\mu$-family | **yes** | FFT-based; reaches $0.9799$ (k=1) and $0.9994$ (k=2) of the sharp value. |

Two further test-hygiene notes: `monospline`/`monospline_deriv` recompute a 4000-point scan on
**every call** (slow and inexact — the source of D2); and `ell_deriv(2,x)=2(\zeta(2,x)-x\zeta(3,x))$
is correct (it is the Sign-Lemma series $2\sum_{N\ge1}N(x+N)^{-3}$ resummed) and is, incidentally,
the cleanest way to *see* D1: as $x\downarrow0$ the $x^{-2}$ poles cancel and the limit is
$2\zeta(2)$.

---

## 9. Smaller items (all cosmetic, none affecting correctness)

* **Rem. 1.2 forward-references Lem. 2.2.** "the class is invariant under $w\mapsto w(\cdot+\tau)
  -w(\tau)$ — a translate plus an additive constant, neither of which changes $w^{(k+1)}$" is true,
  but *only because* admissibility has been reduced to a condition on $w^{(k+1)}$ alone; $f_k$ is
  not periodic, so translating $w$ genuinely changes $F$. Add "(by Lem. 2.2(3), below)".
* **Lem. 2.2(2)** should say $k$-convex on $(B,\infty)$ (open) to match Lem. 2.1, which needs an
  open interval for the Popoviciu step. Costless.
* **Prop. 3.5's display** covers only $W_k$; the same class-independence holds for $\widehat W_k$
  (the $\mu$-family has $|\widehat{\rho_\mu}(1)|\to A$) and could be stated.
* **Thm. 3.3(c)**: "attained exactly by the $w$ with $w^{(k+1)}=-(1-q)$ a.e." is a *class* of
  extremals (any singular $\rho$ of mass $A$), not just $w^\star$; phrase it as such.
* **§3.5** "$\Omega_{k+1}/(k+1)!\to4/(2\pi)^{k+1}$" should be "$\sim$".
* **§3.5 / Cor. 3.7** could give the missing closed forms $9\sqrt3/\pi^3$ ($k=2$) and
  $80640/(17\pi^8)$ ($k=7$), and the two-line proof that the odd-$k$ ratio is
  $1/(2\lambda(k+1))<\tfrac12$ **strictly** (§3 above), which upgrades half of the "alternating
  about $\tfrac12$" claim from NUMERICAL to PROVED.
* **Group 4 table**: the "LP argmax/$N$" column reports $0.575$; at $N=100$ my run gives $0.570$ and
  at $N=200$, $0.575$. Label the column $N=200$.
* **Thm. 6.2's expansion is better than advertised.** The file writes $\Delta(s)=\frac{s^2}8+O(s^3)$;
  the sympy expansion is
  $$\Delta(s)=\frac{s^2}8-\frac{s^4}{576}+O(s^5),$$
  i.e. **the $s^3$ term vanishes**, so $\Delta(s)=\frac{s^2}8+O(s^4)$ and — since the next
  coefficient is negative — $\Delta(s)<s^2/8$ for all $s>0$, which is exactly the inequality
  `test_third_strip_model` already asserts (`assert _Delta(s) < s*s/8`) without justification.
  Free upgrade: state $O(s^4)$ and the strict one-sided bound. (`scratch/ref_win_3.py`.)

---

## 10. Verdict

### 10.1 Per-claim table

| claim | verdict | line / §|
|---|---|---|
| Lem. 2.1 (measure form of the axiom) | **HOLDS WITH FIX** — cite Popoviciu (D4) | §2 |
| Lem. 2.2(1) sufficiency; $c_k\equiv1$; $\ell_k^{(k+1)}>0$ on all of $(0,\infty)$ | **HOLDS** | §2 |
| Lem. 2.2(2) necessity from infinity (measure-valued $w^{(k+1)}$) | **HOLDS** — the limit argument is rigorous | §2 |
| Lem. 2.2(3) eventual $=$ global; class $\mathrm{BV}^k$ matches Prop. G / Thm. B | **HOLDS** | §2 |
| Rem. 2.3 / §5.1 "window blows up as $B\downarrow0$" | **BROKEN** for all $k\ge2$ (D1) | Rem. 2.3, §5.1 |
| Thm. 3.3(a) **value** $(1-q)\Omega_{k+1}/(k+1)!$ | **HOLDS** | §3.2 |
| Thm. 3.3(a) **uniqueness** of the monospline | **HOLDS WITH FIX** — needs both Bernoulli zero counts; PROVED only $r\le7$ (D3) | §3.2 |
| Thm. 3.3(b) $2(1-q)/(2\pi)^{k+1}$, $=2\varepsilon^{\max}_k$ | **HOLDS** | §3.2 |
| Thm. 3.3(c) $+\infty$; $\mathrm{TV}\le2(1-q)$ | **HOLDS** | §3.2 |
| Prop. 3.4 ($k=1$, parabola arc, $A/8$) | **HOLDS** | §3.3 |
| Prop. 3.5 ($\mu$-family; not attained in $C^{k+1}$) | **HOLDS** (can be decoupled from D3) | §3.4 |
| Cor. 3.7 closed forms, table, $4/\pi^2$, $48/\pi^4$, $480/\pi^6$, $\to\tfrac12$, $\sqrt3/108$, $1/\sqrt3$ | **HOLDS** — every entry reproduced exactly | §3.5 |
| "exactly $\tfrac12$ in fundamental amplitude at every $k$, every $q$" | **HOLDS** | §3.5 |
| Rem. 3.8 Favard constants and ratios $2,2,\tfrac{8\sqrt3}9,\tfrac85$ | **HOLDS**; citation acceptable but improvable | §3.6 |
| Prop. 4.1 (sharp Prop. G), incl. the $[1,\infty)$/$[2,\infty)$ unit shift | **HOLDS** | §4 |
| Cor. 4.2 ($4/\pi^2$, $\pi^2/4$ deeper; cosine window exact) | **HOLDS** | §4 |
| §5.2 $F'$ row, $f_2''(0.1)=-0.59021$, $\|w^\star\|_\infty$, knot | **HOLDS** | §5.2 |
| §5.2 $F''$ row and $w^{\star\prime\prime}(0.1)$ | **HOLDS WITH FIX** — off by $3.74\cdot10^{-5}$ (D2) | §5.2 |
| Cor. 5.1 ($\operatorname{osc}w^{(j)}$ bound; no profile repairs low order) | **HOLDS** — inequality direction and measure fine print both correct | §5 |
| Lem. 6.1 ($Q\ge0\iff e^{cu}$ convex; sandwich) | **HOLDS WITH FIX** — sandwich needs $0<m\le\eta'\le M$ (D5a) | §6 |
| Thm. 6.2 ($\Delta(s)$, one-kink extremal, $h^*$, $s^2/8$) | **HOLDS** — extremality independently stress-tested; name the class (D5b) | §6 |
| Cor. 6.3 (third-strip ratios $\to4/\pi^2$) | **HOLDS** — all six digits reproduced | §6 |
| Rem. 6.4 (open items; $\varepsilon_*$ not the sharp cosine window) | **HOLDS** | §6 |
| test suite independence | **HOLDS** except group 6 (extremality untested) | §7 |

### 10.2 Must-fix list (in priority order)

1. **D1** — delete/replace the "blows up as $B\downarrow0$" clause in **Rem. 2.3 and §5.1**. It is
   false for every $k\ge2$; $\ell_k^{(k+1)}(0^+)=2\zeta(2),\ 3(\zeta(2)-\zeta(3)),\ \ldots$ finite.
   *(The only outright false statement I found.)*
2. **D4** — cite **Popoviciu's regularity theorem** in Lem. 2.1 and relabel that step **[CITED]**.
   It is the hinge of the whole file (and is reused in Prop. 4.1(5)).
3. **D2** — fix the knot in `monospline` / `monospline_deriv` (exact $(3\pm\sqrt3)/6$, or
   `findroot` on $B_{r-1}$) and reprint §5.2's $F''$ row; add value assertions to group 8.
4. **D3** — quote *both* classical Bernoulli zero counts in Thm. 3.3(a)'s uniqueness clause,
   handle $r=2$ separately, and mark the clause **[CITED]** (the value stays **[PROVED]**).
5. **D5** — add "$0<m\le\eta'\le M$" to Lem. 6.1; state the attainment class in Thm. 6.2.
6. Add a **multi-atom $\sigma_0$** test to group 6 (Thm. 6.2's extremality is otherwise untested).
7. The cosmetic list in §9 (forward reference in Rem. 1.2; open interval in Lem. 2.2(2); "$\sim$"
   in §3.5; the free closed forms and the $1/(2\lambda(r))<\tfrac12$ proof; the $\pi/2$ limit).

### 10.3 What is citable as PROVED, after the fixes

Unconditionally, for all $k\ge1$ and $q\in(0,1)$:

* **Lem. 2.2 (Reduction).** $F=f_k+w$ is $k$-convex on $(0,\infty)$ $\iff$ $w^{(k+1)}\ge-(1-q)$ as a
  measure; eventual $=$ global; no finite-range side condition. *(Modulo the CITED Popoviciu
  regularity theorem, exactly as Thm. A there is "PROVED modulo the CITED Marichal–Zenaïdi theorem".)*
* **Thm. 3.3(a) value:** $\displaystyle\sup\|w\|_\infty=\sup\operatorname{osc}w=(1-q)\frac{\Omega_{k+1}}{(k+1)!}$,
  attained by the Bernoulli monospline. **(b):** $\sup2|\widehat w(1)|=2(1-q)/(2\pi)^{k+1}
  =2\varepsilon^{\max}_k$, attained iff $\rho$ is a Dirac. **(c):** $\sup\|w^{(k+1)}\|_\infty=+\infty$,
  $\sup\mathrm{TV}=2(1-q)$.
* **Uniqueness** of the monospline in (a): PROVED for $2\le r\le7$ as written; PROVED for all $r$
  once the two Bernoulli zero counts are cited.
* **Prop. 3.4, Prop. 3.5, Cor. 3.7** and the entire ratio table, including "the cosine achieves
  $4/\pi^2$ at $k=1$, alternates about $\tfrac12$, and is **never** within $5\%$ of optimal", and
  "exactly $\tfrac12$ in fundamental amplitude at every $k$ and every $q$".
* **Prop. 4.1 / Cor. 4.2** — the sharp form of Prop. G, with $w^\star_1=-\tfrac{1-q}2
  \operatorname{dist}(x,\mathbb Z)^2$ and the factor $\pi^2/4=2.4674$.
* **Cor. 5.1** — $\operatorname{osc}w^{(j)}\le(1-q)\Omega_{k+1-j}/(k+1-j)!$, and (at $k=2$, $q=\tfrac12$,
  with the **[NUMERICAL]** constant $f_2''(0.1)=-0.5902125$) **no admissible profile makes $F$
  convex on $(0,\infty)$**.
* **Lem. 6.1** (with $0<m\le\eta'\le M$) and **Thm. 6.2 + Cor. 6.3** for the constant-$\eta'$ model,
  including $\Delta(s)=s^2/8+O(s^3)$ and the third-strip ratio $\to4/\pi^2$.

**Not citable as proved:** anything about the third strip with genuinely non-constant $\eta'$
(correctly **[OPEN]** in Rem. 6.4), the "$\mu$-family increases monotonically" claim in Prop. 3.5
(correctly flagged as tested-range-only), and — as written — the general-$k$ uniqueness of the
monospline.

**Bottom line.** I could not break Lem. 2.2, Thm. 3.3, Prop. 3.4, Cor. 3.7, Cor. 5.1, Thm. 6.2 or
Cor. 6.3. One clause is outright false (D1), one numerical row is wrong in the 5th decimal (D2),
one citation is missing (D4), and two statements need a hypothesis or a source added (D3, D5).
After those five repairs the file is, in my judgement, correct and citable as it stands.
