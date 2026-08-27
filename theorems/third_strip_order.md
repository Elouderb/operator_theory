# The third strip in its natural coordinates: no finite selecting order

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** 4561ae2f  **Date:** 2026-08-26 (revised after referee round 1)
**Referee round 1 (2026-08-26).** `theorems/third_strip_order_REFEREE.md`, verdict: *the spine is sound and the
headline claim survives intact in both halves of the regime; **BROKEN** were the identification of $m=\inf\eta'$
with $\ln\kappa/\ln\lambda$ and the consequent global convexity for $e_q<a<1$ (report §5), the word "strictly"
in Cor. 2.3(1) (§3), the word "nonvanishing" in Rem. 5.3 (§7), and the "sharp within a factor $4$" phrasing, which
was measured on the wrong part of the domain and is in fact sharp within $5\%$ (§10).* All six must-fix items are
incorporated below; the counterexample at $(q,a)=(0.99,0.999)$ has been reproduced independently (Rem. 3.6).
**Status.** §1 (defect, and the coincidence of the two natural coordinates) **PROVED**. §2 (generator and transport
identity) **PROVED**. §3: strict concavity of $T_q$ on its whole domain for $1<a<a_+(q)$ **PROVED**; convexity for
$e_q<a<1$ **PROVED on a half-line $[B,\infty)$** and **FALSE in general on $\mathbb R$** (Rem. 3.6); the correct
asymptotics of $\eta'$ is log-periodic (Prop. 3.4(2), NUMERICAL). §4 (order-$1$ impostor with an explicit amplitude
window) **PROVED** for $1<a<a_+(q)$; for $e_q<a<1$ **CONDITIONAL on $m=\inf\eta'>0$**, which holds at every pair
tested with $q\le0.9$ and **fails** at $(0.99,0.999)$. §5 (no finite order selects, in either natural coordinate)
**PROVED**. §6–§7 (Krull/Marichal–Zenaïdi placement; comparison with the deformed factorial; $q\to1$) are discussion
of proved statements. **Sources.** `theorems/third_strip.md` §0–§3, §7.1, §10 (regime map, Koenigs coordinate,
Theorem 3.1); `theorems/wobble_selection.md` §1 (Lemma 1.1, Theorem A); `theorems/deformed_factorial.md` §2, §4–§5
(Def. 0.4, Lemma 2.1, Props. G, H). **Numerics.** `tests/test_third_strip_order.py` (mpmath, 25 dps), reusing the
`Koenigs` harness of `tests/test_third_strip.py`. **Tags** as in `no_go.md`.
**Provenance.** Koenigs/Schröder linearization and the generator equation $V\circ f=f'\cdot V$ are classical; the
$p$-convexity vocabulary is Marichal–Zenaïdi's; *the questions asked here, the transport identity (2.3), the sign
theorems of §3, the impostor window of §4 and the no-finite-order theorem of §5 are new in this project.*

---

## 0. Standing hypotheses and notation

Throughout, $q\in(0,1)$ and $a$ lies in the **attracting regime (A)** of `third_strip.md` Cor. 1.4,
$$e_q<a<a_+(q),\qquad a\neq1 ,$$
so that $f:=f_{q,a}=\Phi_q^{-1}(\,\cdot\,\Phi_q(a))$ is strictly increasing and strictly convex on $X=\mathbb R_{>0}$
(Lemma 1.1 there), the principal fixed point $L$ has multiplier $\lambda=f'(L)\in(0,1)$, $J$ is its immediate basin,
and $\psi:J\to\psi(J)$ is the Koenigs function: real-analytic, strictly increasing, $\psi(L)=0$, $\psi'(L)=1$,
$$\psi\circ f=\lambda\,\psi. \tag{S}$$
We write
$$\ell:=\ln\lambda<0,\qquad \sigma:=\operatorname{sign}\psi(1)=\operatorname{sign}(1-L)\in\{\pm1\},\qquad
\boxed{\ \eta:=\frac{\psi}{\psi'}\ }$$
on $J$. Note $\eta(L)=0$, $\eta>0$ on $J\cap(L,\infty)$, $\eta<0$ on $J\cap(0,L)$, and $\eta$ is real-analytic.
A **third-strip continuation** is as in (R3) of `third_strip.md`: $T:I\to X$ continuous with $I+1\subseteq I$,
$0\in I$, $T(h+1)=f(T(h))$, $T(0)=1$; we always assume in addition $T(I)\subseteq J\setminus\{L\}$, the hypothesis
under which `third_strip.md` Theorem 3.1 operates. $T_q(a,h)=\psi^{-1}(\lambda^h\psi(1))$ is the regular (Koenigs)
solution of Definition 2.4 there, defined on $\mathbb R$ if $a<1$ and on $(h_{\min},\infty)$ if $a>1$ (Prop. 2.5).

**The two natural coordinates.** $(\mathrm{i})\ h\mapsto T(h)$ — "raw" convexity; $(\mathrm{ii})\ h\mapsto\Phi_q(T(h))$
— the transcription of the $\Phi_q$-convexity axiom of `wobble_selection.md` and `deformed_factorial.md`. The
**Koenigs coordinate** is $u(h):=\ln|\psi(T(h))|$, in which Theorem 3.1 of `third_strip.md` selects.

**$p$-convexity** is Def. 0.4 of `deformed_factorial.md`: for $u\in C^{p+1}$, $p$-convex $\iff u^{(p+1)}\ge0$;
$0$-convex $=$ nondecreasing, $1$-convex $=$ convex; *eventually* $p$-convex $=$ $p$-convex on some $[B,\infty)$.

---

## 1. The defect, and why the two natural coordinates are one

**Lemma 1.1 (the periodic defect; PROVED — this is `third_strip.md` Thm. 3.1(1), restated additively).**
Let $T$ be a third-strip continuation with values in $J\setminus\{L\}$. Then there is a unique $1$-periodic
$p:\mathbb R\to\mathbb R$ with $p(0)=0$ such that
$$\psi\bigl(T(h)\bigr)=\lambda^{h}e^{p(h)}\psi(1),\qquad\text{equivalently}\qquad
u(h)=\ln|\psi(T(h))|=\ell h+\ln|\psi(1)|+p(h) \tag{1.1}$$
on $I$, and $\operatorname{sign}\psi(T(h))\equiv\sigma$. Conversely every $1$-periodic $p$ with $p(0)=0$ and
$\lambda^he^{p(h)}\psi(1)\in\psi(J)$ on $I$ defines a third-strip continuation
$T_{[p]}(h):=\psi^{-1}(\lambda^he^{p(h)}\psi(1))$, which is real-analytic if $p$ is. $T_{[0]}=T_q(a,\cdot)$.

*Proof.* Verbatim `third_strip.md` Thm. 3.1(1): $w=\psi\circ T$ satisfies $w(h+1)=\lambda w(h)$ by (S) and (R3), is
continuous and nonvanishing on the interval $I$, hence of constant sign $\sigma=\operatorname{sign}w(0)$; $\lambda>0$
makes $\lambda^{-h}w(h)$ $1$-periodic and positive-or-negative throughout, so its logarithm modulus is
$\ln|\psi(1)|+p(h)$ with $p$ $1$-periodic, $p(0)=0$. $\square$

This is the exact rank-$3$ analogue of "the defect is $1$-periodic" (`wobble_selection.md` §0, `deformed_factorial.md`
Lemma 5.1): **in the Koenigs coordinate the ambiguity of the third strip is precisely a $1$-periodic additive wobble.**

**Lemma 1.2 (the two natural coordinates differ by a unit shift; PROVED).** Let $T$ be *any* solution of (R3) on $I$.
Then for every $h$ with $h-1\in I$,
$$\Phi_q\bigl(T(h)\bigr)=\Phi_q(a)\,T(h-1). \tag{1.2}$$
Since $\Phi_q(a)>0$ in regime (A), for every $k\ge0$ and every interval $J'$ with $J'-1\subseteq I$,
$$\bigl(\Phi_q\circ T\bigr)^{(k)}(h)=\Phi_q(a)\,T^{(k)}(h-1),$$
so $\Phi_q\circ T$ is $p$-convex (resp. $p$-concave) on $J'$ **iff** $T$ is $p$-convex (resp. $p$-concave) on $J'-1$.

*Proof.* $\Phi_q(f(y))=y\Phi_q(a)$ is the definition of $f$; put $y=T(h-1)$ and use (R3). Differentiate $k$ times in
$h$; $\Phi_q(a)>0$ because $a>e_q$. $\square$

**Remark 1.2a (the leftmost unit interval, $a>1$; PROVED).** $I+1\subseteq I$ does **not** give $I-1\subseteq I$, so for
$1<a<a_+(q)$, where the domain is $(h_{\min},\infty)$, Lemma 1.2 transports information only on
$(h_{\min}+1,\infty)$. On $(h_{\min},h_{\min}+1]$ argue directly instead: since $\Phi_q''<0<\Phi_q'$,
$$(\Phi_q\circ T)''=\Phi_q''(T)\,T'^2+\Phi_q'(T)\,T''\le\Phi_q'(T)\,T'' ,$$
so $T''<0\Rightarrow(\Phi_q\circ T)''<0$ there. This is what licenses "on the whole domain" in Theorem 3.1 and in
Theorem 4.1(3) below. The *converse* composition is not free — $\Phi_q$ being concave, $T$ convex does **not** give
$\Phi_q\circ T$ convex pointwise — which is exactly where Lemma 1.2 and its unit shift do real work.

**Corollary 1.3 (PROVED).** Every **shift-invariant** question of this file — one phrased on the whole domain, or
"eventually", or "on some interval of length $>1$" — has the same answer in coordinate (i) and in coordinate (ii):
raw $p$-convexity and $\Phi_q$-$p$-convexity are the same axiom, translated by one unit. In particular an impostor for
one is an impostor for the other, and no separate analysis of $\Phi_q\circ T$ is needed. This is a rank-$3$ peculiarity:
at rank $2$ the generator coordinate $\Phi$ is the *linearizing* coordinate (`wobble_selection.md` Thm. A), whereas at
rank $3$ it is the *height-shifted raw* coordinate, and the linearizing coordinate is $\ln|\psi|$ instead.
(Shift-invariance is needed: an axiom pinned to a *named* interval does move — Hooshmand's "$T'$ monotone on
$(-1,0)$" of `third_strip.md` §7.1 becomes an axiom on $(0,1)$ in the other coordinate. No result below rests on
a named interval.)

---

## 2. The generator, and the transport identity

**Proposition 2.1 (the regular strip is an autonomous flow; PROVED).** On its domain,
$$T_q'(a,h)=\ell\,\eta\bigl(T_q(a,h)\bigr),\qquad\text{i.e. }T_q(a,\cdot)\text{ is the flow of the vector field }
V:=\ell\,\eta=\ln\lambda\cdot\frac{\psi}{\psi'}\ \text{ on }J, \tag{2.1}$$
and consequently
$$T_q''(a,h)=\ell^2\,\eta(T_q)\,\eta'(T_q)=(VV')\bigl(T_q\bigr)=\tfrac12\bigl(V^2\bigr)'\bigl(T_q\bigr). \tag{2.2}$$
Moreover $V$ is the infinitesimal generator of $f$: $V\circ f=f'\cdot V$ on $J$, equivalently $\eta\circ f=f'\cdot\eta$.

*Proof.* Differentiate $\psi(T_q(h))=\lambda^h\psi(1)$: $\psi'(T_q)T_q'=\ell\lambda^h\psi(1)=\ell\,\psi(T_q)$, which is
(2.1); $\psi'>0$ on $J$ (Prop. 2.3(ii) of `third_strip.md`) makes the division legitimate. Then
$T_q''=\ell\,\eta'(T_q)T_q'=\ell^2\eta\eta'$ at $T_q$. For the generator equation differentiate (S):
$\psi'(f(y))f'(y)=\lambda\psi'(y)$, so
$\eta(f(y))=\psi(f(y))/\psi'(f(y))=\lambda\psi(y)\cdot f'(y)/(\lambda\psi'(y))=f'(y)\eta(y)$. $\square$

*(Interpretation. $T_q$ is not merely "the analytic solution": it is the time-$h$ map of a **vector field** on $J$,
so all of its higher $h$-derivatives are determined pointwise by the phase point $y=T_q(h)$ alone. §5 exploits this:
the signs of $T_q^{(k)}$ are rigid, hence robust under perturbation — which is exactly why no convexity order selects.)*

**Proposition 2.2 (transport identity; PROVED).** Let $T=T_{[p]}$ be a $C^2$ third-strip continuation with defect $p$
as in Lemma 1.1 and Koenigs coordinate $u$ of (1.1). Then on $I$,
$$T'(h)=u'(h)\,\eta\bigl(T(h)\bigr),\qquad
\boxed{\ T''(h)=\eta\bigl(T(h)\bigr)\,\Bigl[\,u'(h)^2\,\eta'\bigl(T(h)\bigr)+u''(h)\,\Bigr]\ } \tag{2.3}$$
with $u'=\ell+p'$ and $u''=p''$. The same identity, shifted by one unit and multiplied by $\Phi_q(a)>0$, computes
$(\Phi_q\circ T)''$ (Lemma 1.2).

*Proof.* Differentiate $\psi(T(h))=\sigma e^{u(h)}$: $\psi'(T)T'=u'\sigma e^{u}=u'\psi(T)$, giving
$T'=u'\eta(T)$; differentiate again, $T''=u''\eta(T)+u'\eta'(T)T'=u''\eta(T)+u'^2\eta'(T)\eta(T)$. $\square$

**Corollary 2.3 (the implication is one-way; PROVED).** Fix a $C^2$ continuation $T$ and an interval $J'\subseteq I$
on which $\eta'(T)>0$ (by Theorem 3.1 this holds always for $1<a<a_+(q)$; for $e_q<a<1$ it holds on a half-line
$[B,\infty)$ by Prop. 3.2(2), but **not always** — Rem. 3.6).

1. If $u$ is convex on $J'$ (i.e. $u''\ge0$) then $\sigma\,T''\ge0$ on $J'$ — $T$ is convex if $a<1$, concave if
   $a>1$ — with **strict** inequality at every $h$ where $u'(h)\neq0$ or $u''(h)>0$, and strictly throughout as soon
   as $|J'|\ge1$. So *Koenigs convexity $\Rightarrow$ natural convexity/concavity*.
2. The converse fails quantitatively, and the size of the failure is visible in (2.3): $T''$ has the sign of
   $\sigma$ as soon as
   $$u''(h)>-u'(h)^2\,\eta'\bigl(T(h)\bigr), \tag{2.4}$$
   i.e. $u$ may be *concave* by as much as $u'^2\eta'(T)>0$ and still leave $T$ convex (resp. concave). **That strictly
   positive slack is the impostor window of §4**, and it is the whole content of the difference between the two axioms.

*Proof.* (1) $\eta(T)$ has the constant sign $\sigma$ (Lemma 1.1: $\operatorname{sign}\psi(T)\equiv\sigma$ and
$\psi'>0$), and $u'^2\eta'(T)\ge0$ with equality only where $u'=0$; adding $u''\ge0$ gives the sign and the pointwise
strictness. If $|J'|\ge1$: $u'\equiv0$ on a sub-interval of length $1$ would force $p'\equiv-\ell\neq0$ there,
contradicting $\int_0^1p'=p(1)-p(0)=0$ for the $1$-periodic $p$; without that hypothesis $T$ *can* be affine on a
short sub-interval. **(Referee §3: the earlier "$\{u'=0\}$ has empty interior" step was a non sequitur —
$\int_0^1p'=0$ forbids $p'\equiv-\ell$ only on an interval of length $1$, and there are $1$-periodic $p$ making $T$
affine on $[0,\tfrac1{10}]$. Nothing downstream used it: Thm. 4.1 proves strictness directly from $Q>0$.)**
(2) is (2.3) read as an inequality. $\square$

**Remark 2.4 (why (2.4) has slack, in one sentence).** In the Koenigs coordinate the canonical solution is *affine*, so
convexity there is a hypothesis with zero margin; in the natural coordinate the canonical solution is *exponential*
($T-L\asymp\sigma e^{u}$ near $L$), and a strictly convex function of an affine function has margin proportional to the
square of the slope — here $\ell^2$. Everything below is a quantification of that sentence.

---

## 3. Convexity of $T_q$ itself in the natural coordinates

By (2.2), $\operatorname{sign}T_q''=\operatorname{sign}\bigl(\eta\eta'\bigr)$ at the phase point, and
$\operatorname{sign}\eta=\sigma$ along the whole orbit; so **everything reduces to the sign of $\eta'$ on the relevant
component of $J\setminus\{L\}$.** The key tool is the exact telescoping supplied by the generator equation.

**Lemma 3.0 (telescoping for $\eta'$; PROVED).** For $y\in J\setminus\{L\}$ put $y_n=f^{\circ n}(y)$. Then
$$\eta'(y_{n+1})-\eta'(y_n)=\frac{f''(y_n)}{f'(y_n)}\,\eta(y_n)=:\delta_n(y),\qquad
\eta'(y)=1-\sum_{n\ge0}\delta_n(y), \tag{3.1}$$
the series converging (its partial sums telescope to $\eta'(y_N)-\eta'(y)$ and $y_N\to L$, $\eta'(L)=1$).
Each $\delta_n$ has the constant sign $\sigma$, because $f'>0$, $f''>0$ (Lemma 1.1 of `third_strip.md`) and
$\operatorname{sign}\eta(y_n)=\operatorname{sign}\eta(y)$.

*Proof.* Differentiate $\eta(f(y))=f'(y)\eta(y)$: $\eta'(f(y))f'(y)=f''(y)\eta(y)+f'(y)\eta'(y)$; divide by $f'>0$.
$\eta'(L)=(\psi'^2-\psi\psi'')/\psi'^2$ at $L$ equals $1$ since $\psi(L)=0$, $\psi'(L)=1$ and $\psi''(L)$ is finite
($\psi$ real-analytic on $J$). $y_N\to L$ because $y\in J$, the immediate basin (`third_strip.md` Lemma 2.1). $\square$

**Theorem 3.1 (the case $1<a<a_+(q)$: $T_q$ is strictly concave on its whole domain; PROVED).** Let $1<a<a_+(q)$. Then
$$\eta'(y)\ \ge\ 1+\frac{f''(y)}{f'(y)}\,|\eta(y)|\ >\ 1\qquad\text{for all }y\in(0,L),$$
and the range of $T_q(a,\cdot)$ is exactly $(0,L)$; hence by (2.2)
$$T_q''(a,h)=\ell^2\,\eta\,\eta'<0\quad\text{on all of }(h_{\min},\infty),$$
i.e. $h\mapsto T_q(a,h)$ is **strictly concave on its entire domain**, and so — by Lemma 1.2 — is
$h\mapsto\Phi_q(T_q(a,h))$.

*Proof.* Here $\sigma=-1$: $\psi(1)<0$ (Prop. 2.3(v) of `third_strip.md`), so $\psi(T_q)=\lambda^h\psi(1)<0$ and
$T_q<L$ throughout, with $T_q\downarrow0$ as $h\downarrow h_{\min}$ and $T_q\uparrow L$ as $h\to\infty$ (Prop. 2.5(4));
by continuity the range is $(0,L)$. For $y\in(0,L)$: $\eta(y)<0$, so every $\delta_n(y)<0$ in (3.1), whence
$\eta'(y)=1-\sum_{n\ge0}\delta_n\ge1-\delta_0=1+|\delta_0|>1$. Then $\eta<0$, $\eta'>1>0$ give $\eta\eta'<0$. $\square$

This **upgrades to PROVED** the NUMERICAL claim of `third_strip.md` §7.1 ("$T_q$ concave at $(0.5,1.15)$"), globally
and for every $(q,a)$ with $a>1$ in regime (A).

**Proposition 3.2 (the case $e_q<a<1$; PROVED as stated).** Let $e_q<a<1$, so $\sigma=+1$, $L<1$ and the range of
$T_q(a,\cdot)$ is exactly $(L,\infty)$ (Prop. 2.5(3) of `third_strip.md`). Then:

1. $\eta>0$ and $\eta'(y)\le1-\delta_0(y)<1$ on $(L,\infty)$ — the reverse of Theorem 3.1;
2. $\eta'(L)=1$, so $\eta'>0$ on some $(L,L+\rho)$ and, since $T_q(a,h)\downarrow L$, there is $B\in\mathbb R$ with
   $$T_q''(a,h)>0\quad\text{for all }h\ge B:$$
   $T_q(a,\cdot)$ is **strictly convex on a half-line** (hence eventually convex, and eventually
   $\Phi_q$-convex by Lemma 1.2);
3. $T_q(a,\cdot)$ is convex on **all** of $\mathbb R$ **iff** $m:=\inf_{y>L}\eta'(y)\ge0$, and strictly convex iff
   $\eta'>0$ on $(L,\infty)$. **This can fail**: $m<0$ at $(q,a)=(0.99,0.999)$ (Rem. 3.6), so unlike Theorem 3.1
   there is no global statement here — only the half-line (2).

*Proof.* (1) $\psi(1)>0$ gives $\psi(T_q)>0$, $T_q>L$; then $\delta_n>0$ in (3.1). (2) continuity of $\eta'$ at $L$ and
$T_q\to L$; then (2.2). (3) is (2.2) with $\eta>0$. $\square$

**Lemma 3.3 (convexity propagates forward, concavity backward; PROVED).** For *any* $C^2$ solution $T$ of (R3),
$$T''(h+1)=f''(T(h))\,T'(h)^2+f'(T(h))\,T''(h),$$
and $f''>0$, $f'>0$; hence $T''(h)\ge0\Rightarrow T''(h+1)>0$ (strictly, unless $T'(h)=0$), and
$T''(h)<0\Rightarrow T''(h-1)<0$. In particular the set $\{T''<0\}$ is closed under $h\mapsto h-1$, and a solution that
is concave somewhere is concave along the whole backward integer orbit of that point.

*Proof.* Differentiate (R3) twice. $\square$

**Proposition 3.4 (the behaviour at $y=\infty$ for $a<1$).** Let $e_q<a<1$ and $\kappa:=\Phi_q(a)/(1-q)$.

1. **[PROVED]** $0<f'(y)<\kappa<1$ for all $y>0$; consequently $|\eta(f(y))|<\kappa|\eta(y)|$, and
   $\eta(y)\to+\infty$ as $y\to\infty$.
2. **[PROVED]** $\eta'$ is **strictly decreasing along every backward orbit** $y_{-n}=f^{-n}(y)$, and converges along
   it, the increments $\delta_{-n}$ decaying geometrically (like $\kappa^{n}$).
3. **[NUMERICAL]** The limit **depends on the orbit**: $\eta'$ is asymptotically periodic in $\ln y$ with period
   $|\ln\kappa|$,
   $$\eta'(y)=R(\ln y)+o(1)\qquad(y\to\infty),\qquad R\ \ |\ln\kappa|\text{-periodic, in general non-constant},$$
   so **$\lim_{y\to\infty}\eta'(y)$ does not exist**. What $\ln\kappa/\ln\lambda$ is, is the **mean** of $R$
   (confirmed to $10$ digits at every pair tested); consequently
   $$m=\inf_{y>L}\eta'=\min R\ <\ \frac{\ln\kappa}{\ln\lambda}\qquad\text{whenever the wobble is non-trivial,}$$
   and **$m$ can be negative** (Rem. 3.6). Whether $m>0$ — equivalently whether $T_q(a,\cdot)$ is convex on all of
   $\mathbb R$ — is **OPEN**, and depends on $(q,a)$: it holds at every pair tested with $q\le0.9$ and fails at
   $(0.99,0.999)$.

*Proof of (1).* $f'(y)=\Phi_q(a)/\Phi_q'(f(y))$ and $\Phi_q'(x)=(1-q)+q/x>1-q$ give $f'<\kappa$; $\kappa<1$ because
$\Phi_q(a)<\Phi_q(1)=1-q$ for $a<1$, and $\kappa>0$ because $a>e_q$. Then $\eta\circ f=f'\eta$ (Prop. 2.1) gives
$\eta(f^{-n}y_0)>\kappa^{-n}\eta(y_0)$ along one backward orbit; to pass from the orbit to the continuum, fix $y_0>L$,
let $c:=\min_{[y_0,f^{-1}y_0]}\eta>0$ (compactness, $\eta>0$ on $(L,\infty)$), and note every $y\ge y_0$ lies in some
$[f^{-n}y_0,f^{-(n+1)}y_0)$, where $\eta(y)=\eta(f^{n}y)\big/(f^{n})'(y)>\kappa^{-n}c\to\infty$.
*(2)* is Lemma 3.0 read backwards: $\eta'(f^{-1}z)=\eta'(z)-(f''/f')(f^{-1}z)\,\eta(f^{-1}z)$ with $\eta>0$, $f''>0$,
$f'>0$, so $\eta'$ strictly decreases; the increments are summable by (3.1). $\square$

**Remark 3.5 (why the limit does not exist, and what is really open).** Rem. 3.5 of the first version asserted that
$\psi$ is regularly varying at $\infty$, $\psi(y)\sim Cy^{\gamma}$ with $\gamma=\ln\lambda/\ln\kappa$, and called
that "the missing ingredient". **It is false.** The expansion $f(y)=\kappa y-\frac q{1-q}\ln y+O(1)$ has a linearizer
at infinity $\varsigma(y)=y+A\ln y+B+o(1)$, $A=\frac{q/(1-q)}{1-\kappa}$, with $\varsigma\circ f=\kappa\varsigma$;
then $\Psi:=\psi\circ\varsigma^{-1}$ satisfies $\Psi(\kappa w)=\lambda\Psi(w)$, whose **general** solution is
$$\Psi(w)=w^{\gamma}\,\Pi(\ln w),\qquad \kappa^{\gamma}=\lambda,\qquad \Pi\ \ |\ln\kappa|\text{-periodic}.$$
Regular variation is precisely the assertion $\Pi\equiv\mathrm{const}$, and it fails: $\psi$ carries a Koenigs wobble
at infinity — the very phenomenon this file documents in $h$ — so $\eta=\psi/\psi'$ inherits a log-periodic profile
and $\eta'$ oscillates. The genuinely open questions are therefore about the **amplitude** of $\Pi$: characterise
$\{(q,a):\min R>0\}$, and prove $\operatorname{mean}R=\ln\kappa/\ln\lambda$ (Q1 of §10). The amplitude grows with
$q$: relative amplitude $<10^{-14}$ at $(0.25,0.9)$, $3.7\cdot10^{-5}$ at $(0.5,0.8)$, $2.4\cdot10^{-3}$ at
$(0.75,0.9)$, $4.5\cdot10^{-2}$ at $(0.9,0.95)$, $1.25$ at $(0.99,0.999)$.

**Remark 3.6 (the counterexample; NUMERICAL, reproduced independently).** At $(q,a)=(0.99,0.999)$ — in regime (A),
since $e_q=0.990049<a<1$ — one has $L=0.99899093$, $\lambda=0.00899051$, $\kappa=0.89995047$ and
$\ln\kappa/\ln\lambda=0.022373691$. Over one period of $\ln y$ near $y\approx10^{8}$ the asymptotic profile has
$$\min R=-0.004872,\qquad \max R=+0.051206,\qquad \operatorname{mean}R=0.02237485\approx\frac{\ln\kappa}{\ln\lambda},$$
and concretely $\eta'(6686.7)=-7.3916\cdot10^{-4}<0$. Through (2.2) with $\eta>0$ this makes $T_q''$ change sign at
large negative $h$:

| $h$ | $-1.939$ | $-4.061$ | $-8.845$ | $-10.685$ | $-172.815$ |
|---|---|---|---|---|---|
| $T_q(a,h)$ | $10$ | $10^{3}$ | $6686.7$ | $10^{4}$ | $5.4\cdot10^{11}$ |
| $T_q''(a,h)$ | $+177.0$ | $+138.6$ | $\mathbf{-5.635}$ | $+143.4$ | $\mathbf{-7.63\cdot10^{8}}$ |

**So $T_q(a,\cdot)$ is *not* convex on $\mathbb R$ for $e_q<a<1$**; Prop. 3.2(2) — convexity on a half-line
$[B,\infty)$ — is the correct and provable statement. *(Method: the series-free evaluation of $\eta,\eta',\psi$ at an
arbitrary $y>L$ by forward orbit to $L$ plus the exact telescoping (3.1), started from $\eta(L+x)=x+O(x^2)$,
$\eta'(L+x)=1+O(x)$ at $x=10^{-45}$, mpmath at 60 dps; this reproduces the referee's `ref_s3o_12`/`ref_s3o_13`
values to the digits quoted and uses no Schröder series at all. Test group 4b.)*

**Numerics (`tests/test_third_strip_order.py`, groups 1–3).** The identities (2.1), (2.2), (2.3), (1.2) and
$\eta\circ f=f'\eta$ hold to $10^{-20}$ at every $(q,a,h)$ tested. Signs, at eight $(q,a)$ pairs:
$T_q''>0$ and $(\Phi_q\circ T_q)''>0$ throughout for $a\in\{0.72,0.8,0.9\}$ (with $q\in\{0.25,0.5,0.75\}$),
$T_q''<0$ and $(\Phi_q\circ T_q)''<0$ throughout for $a\in\{1.05,1.15,1.18,1.2\}$ — the grid being $h\in[-2,5]$,
so for $a<1$ this is a statement about that window and **not** about all of $\mathbb R$ (Rem. 3.6). At $y=L+2000$,
$\eta'$ sits within the wobble band around the mean $\ln\kappa/\ln\lambda$ ($q=0.5$, $a=0.8$: $\eta'=0.390522$ vs
mean $0.390067$, band $\pm1.5\cdot10^{-5}$; $q=0.75$, $a=0.9$: $0.267778$ vs $0.266640$, band $\pm6.3\cdot10^{-4}$)
— agreement with the *mean*, not convergence to a limit. $\eta'>1$ on $(0,L)$ for every $a>1$ tested, as Theorem 3.1
requires.

---

## 4. Order $1$ in the natural coordinate fails, with an explicit window

Write $m$ for the infimum of $\eta'$ over the range of the strip:
$$m=m(q,a):=\inf\{\eta'(y):y\in(L,\infty)\}\ (a<1),\qquad m:=\inf\{\eta'(y):y\in(0,L)\}\ (a>1).$$
By Theorem 3.1, $m\ge1$ **[PROVED]** when $1<a<a_+(q)$ — so everything in this section is unconditional there.
When $e_q<a<1$, $m$ is **not** $\ln\kappa/\ln\lambda$: by Prop. 3.4(3) that value is the *mean* of the asymptotic
profile and $m=\min R$ is strictly smaller, possibly negative (Rem. 3.6). Everything below in the case $a<1$ is
therefore **conditional on $m>0$**, over the (non-empty, numerically verified, **uncharacterised**) sub-region of
regime (A) where that holds; $\varepsilon_*$ is strictly increasing in $m$
($\frac{d}{dm}\frac m{\sqrt{\pi^2+m^2\ell^2}}=\frac{\pi^2}{(\pi^2+m^2\ell^2)^{3/2}}>0$), so **any** positive lower
bound for $\inf\eta'$ may be substituted and gives a valid, smaller window.

**Theorem 4.1 (the analytic impostor; PROVED unconditionally for $1<a<a_+(q)$, where $m\ge1$; for $e_q<a<1$ PROVED
under the hypothesis $m>0$, which is known to fail at $(0.99,0.999)$).** Assume $m:=\inf\eta'>0$ over the component
of $J\setminus\{L\}$ containing the range of $T_q$, and put
$$p_\varepsilon(h):=\varepsilon\bigl(\cos2\pi h-1\bigr),\qquad
T_\varepsilon:=T_{[p_\varepsilon]}=\psi^{-1}\bigl(\lambda^he^{p_\varepsilon(h)}\psi(1)\bigr),\qquad
\boxed{\ 0<\varepsilon\le\varepsilon_*(q,a):=\frac{m\,\ell^{2}}{4\pi\sqrt{\pi^{2}+m^{2}\ell^{2}}}\ }$$
($\ell=\ln\lambda$). Then:

1. $T_\varepsilon$ is a **real-analytic** third-strip continuation: $T_\varepsilon(h+1)=M_q(a,T_\varepsilon(h))$,
   $T_\varepsilon(0)=1$, $T_\varepsilon(1)=a$; its domain contains that of $T_q(a,\cdot)$.
2. $T_\varepsilon(n)=T_q(a,n)$ for every integer $n$ in the domain: **the discrete data cannot see the difference**.
3. $T_\varepsilon$ is convex on its whole domain if $e_q<a<1$, concave on its whole domain if $1<a<a_+(q)$ — strictly
   if $\varepsilon<\varepsilon_*$ — and, by Lemma 1.2, so is $\Phi_q\circ T_\varepsilon$.
4. $T_\varepsilon\neq T_q(a,\cdot)$, since $p_\varepsilon(\tfrac12)=-2\varepsilon\neq0$.
5. Hence: **plain convexity (for $a<1$) resp. concavity (for $a>1$) of $h\mapsto T(a,h)$, or of
   $h\mapsto\Phi_q(T(a,h))$, on any interval — indeed on the whole domain — does not select $T_q$.** There is a
   continuum of counterexamples $\{T_\varepsilon\}_{0<\varepsilon\le\varepsilon_*}$. *(For $1<a<a_+(q)$ this is
   unconditional. For $e_q<a<1$ it is conditional on $m>0$; where $m\le0$ the construction is vacuous —
   $\varepsilon_*\le0$ — but so is the axiom it attacks, since $T_q$ itself is then not convex on $\mathbb R$
   (Rem. 3.6), and order-$1$ selection fails for the more elementary reason that the canonical solution does not
   satisfy the axiom. Either way no convexity axiom on the whole domain selects $T_q$; and the *eventual* axiom on
   $[B,\infty)$ is killed unconditionally by Theorem 5.1 with $k=1$.)*

*Proof.* (1) Lemma 1.1 (converse half); $p_\varepsilon$ is entire and $\psi^{-1}$ is real-analytic on $\psi(J)$
(Prop. 2.3 of `third_strip.md`), and $p_\varepsilon(0)=0$. Domain: $p_\varepsilon\le0$, so
$|\lambda^he^{p_\varepsilon}\psi(1)|\le\lambda^h|\psi(1)|$, and the domain constraint of Prop. 2.5(4) is an upper bound
on that modulus; for $a<1$ the domain is $\mathbb R$ anyway. (2) $p_\varepsilon(n)=0$. (4) injectivity of $\psi^{-1}$.

(3) By (2.3) and $\operatorname{sign}\eta(T_\varepsilon)=\sigma$ it suffices that
$Q(h):=p_\varepsilon''(h)+\bigl(\ell+p_\varepsilon'(h)\bigr)^2\eta'\bigl(T_\varepsilon(h)\bigr)\ge0$.
The range of $T_\varepsilon$ lies in the same component of $J\setminus\{L\}$ as that of $T_q$ (Lemma 1.1: the sign of
$\psi\circ T$ is $\sigma$), so $\eta'(T_\varepsilon)\ge m>0$ there. With $\theta=2\pi h$,
$p_\varepsilon'=-2\pi\varepsilon\sin\theta$ and $p_\varepsilon''=-4\pi^2\varepsilon\cos\theta$, so, dropping
$m\,p_\varepsilon'^2\ge0$,
$$Q\ \ge\ m\ell^2+2m\ell\,p_\varepsilon'-4\pi^2\varepsilon\cos\theta
\ =\ m\ell^2-4\pi^2\varepsilon\cos\theta-4\pi m\ell\varepsilon\sin\theta\ \ \ge\
m\ell^2-4\pi\varepsilon\sqrt{\pi^2+m^2\ell^2},$$
the last step because $A\cos\theta+B\sin\theta\le\sqrt{A^2+B^2}$ with $A=4\pi^2\varepsilon$,
$B=4\pi m\ell\varepsilon$. This is $\ge0$ exactly for $\varepsilon\le\varepsilon_*$, with equality attainable only at
isolated phases; for $\varepsilon<\varepsilon_*$ it is $>0$ and (2.3) gives $\sigma T''>0$ strictly. $\square$

**Corollary 4.2 (simplified window; PROVED).** If $m|\ell|\le\pi\sqrt3$ — i.e. $|\ln\kappa|\le\pi\sqrt3$ for $a<1$,
$|\ln\lambda|\le\pi\sqrt3$ for $a>1$, which covers every $(q,a)$ of practical interest — then
$\sqrt{\pi^2+m^2\ell^2}\le2\pi$ and the window contains
$$0<\varepsilon\le\frac{m\,(\ln\lambda)^2}{8\pi^{2}} .$$

**Corollary 4.3 (the window closes exactly at the parabolic boundary; PROVED).** As $a\uparrow a_+(q)$ one has
$\lambda\uparrow1$, so $\ell\to0$ and $\varepsilon_*\sim m\ell^2/(4\pi^2)\to0$: the impostor family shrinks to nothing
precisely at $a=a_+(q)$, where $\lambda=1$, the Koenigs coordinate ceases to exist (Theorem 2.2 needs
$0<|\lambda|<1$), and the raw coordinate is the only one available — the regime of Kuczma 1965 (`third_strip.md`
Rem. 3.4). **The order-$1$ failure in the natural coordinate is measured by $|\ln\lambda|^2$, i.e. by the distance from
parabolicity.** This is the rank-$3$ analogue of Remark G.2 of `deformed_factorial.md` ("the window is the
deformation"), with $|\ln\lambda|$ in the role of $1-q$: there the window closed as $q\to1$ where the classical theorem
returns, here it closes as $\lambda\to1$ where the parabolic theorem takes over.

**Remark 4.4 (what this adds to `third_strip.md` §7.1).** Prop. 7.1(3) there already gives a *non-smooth* impostor for
$e_q<a<1$: $T_{\mathrm{lin}}$ is convex on $[0,\infty)$ and $\neq T_q$. Theorem 4.1 adds three things.
(a) **The $a>1$ half.** Prop. 7.1(4) shows only that $T_{\mathrm{lin}}$ is *not* an impostor there; whether concavity
selects for $1<a<a_+(q)$ was left open. It does not: Theorem 4.1 is PROVED outright in that half (where $m\ge1$ is a
theorem), and the impostors are real-analytic.
(b) **Regularity is no help.** $T_\varepsilon$ is real-analytic, so *"real-analytic $+$ convex/concave"* does not select
$T_q$ either — the escape route left open by the failure of $T_{\mathrm{lin}}$ to be $C^1$ is closed.
(c) **A quantitative window**, with the scaling of Cor. 4.3.

**Remark 4.4a (honesty about $m$; referee §6.3, §11).** The window is only as good as the lower bound used for
$\inf\eta'$. For $a>1$ the bound $m\ge1$ is Theorem 3.1 and the statement is unconditional. For $a<1$ the value
$\ln\kappa/\ln\lambda$ **over-estimates** $\inf\eta'$ (Prop. 3.4(3)); at the four $a<1$ pairs of §8 the
over-estimate is $\le2.4\cdot10^{-3}$ relative, which is why the tabulated $\varepsilon_*$ still work there — but
that is luck, not proof, and the tabulated values must be read as *upper estimates* of the licensed window. Where a
rigorous window is wanted for $a<1$, substitute any proved positive lower bound for $\inf\eta'$; $\varepsilon_*$ is
increasing in $m$, so the substitution is safe.

**Remark 4.5 (contrast with Theorem 3.1 of `third_strip.md`).** In the Koenigs coordinate, convexity on *one bounded
interval of length $>1$* already selects. In the natural coordinate, convexity on the *whole domain* does not. The gap
between the two axioms is exactly the slack $u'^2\eta'(T)$ of (2.4), and Theorem 4.1 shows the slack is genuinely
exploitable rather than an artefact of the estimate.

---

## 5. No finite order selects in the natural coordinate

Theorem 4.1 kills order $1$. Order $0$ (monotonicity) is killed by the same family, since $T_\varepsilon'=u'\eta(T)$
has the constant sign $-\sigma$ as soon as $2\pi\varepsilon<|\ell|$. The next question is MZ's: does some higher
$p$-convexity restore selection, as it does for the deformed factorial (Theorem F there, $p=2$)? **It does not, at any
order.** The reason is structural: near $L$ the canonical solution is a *pure exponential* in $h$, so all its
derivatives are nonvanishing with rigid signs, and every sign condition therefore holds on an open set of defects.

**Theorem 5.1 (no finite selecting order; PROVED).** Fix $q\in(0,1)$ and $a$ in regime (A), $a\neq1$, and let
$k\ge0$ be an integer. Then there exist $B_k\in\mathbb R$ and $\varepsilon_k>0$ such that for every
$0<\varepsilon<\varepsilon_k$ the solution $T_\varepsilon$ of Theorem 4.1 satisfies
$$\operatorname{sign}T_\varepsilon^{(k+1)}(h)=\sigma\cdot\operatorname{sign}\bigl(\ell^{\,k+1}\bigr)
=\sigma\,(-1)^{k+1}\qquad\text{for all }h\ge B_k,$$
the same constant sign as $T_q^{(k+1)}$; hence $T_\varepsilon$ is eventually $k$-convex or eventually $k$-concave,
exactly as $T_q$ is, while $T_\varepsilon\neq T_q$. The same holds for $\Phi_q\circ T_\varepsilon$ (Lemma 1.2).
**Consequently no axiom of the form "$T$ (or $\Phi_q\circ T$) is eventually $k$-convex or eventually $k$-concave"
selects $T_q$, for any $k\ge0$: in the natural coordinates the least selecting order does not exist.**

*Proof.* Let $G=\psi^{-1}$, real-analytic near $0$ with $G(0)=L$, $G'(0)=1$: $G(w)=L+\sum_{j\ge1}g_jw^j$ on $|w|<r$,
$g_1=1$. Write $u(h)=\ell h+c+p_\varepsilon(h)$ with $c=\ln|\psi(1)|$; since $p_\varepsilon\le0$ we have
$0<e^{u(h)}\le e^{\ell h+c}$, so for $h\ge B$ with $e^{\ell B+c}\le r/2$ the expansion
$$T_\varepsilon(h)-L=\sum_{j\ge1}g_j\sigma^je^{ju(h)}$$
converges together with all its $h$-derivatives, uniformly on $[B,\infty)$ and uniformly in $\varepsilon\in(0,1]$.
By Faà di Bruno, $\dfrac{d^{k+1}}{dh^{k+1}}e^{ju}=e^{ju}\,\mathcal B_{k+1}\bigl(ju',ju'',\dots,ju^{(k+1)}\bigr)$ with
$\mathcal B_{k+1}$ the complete Bell polynomial, whose only term not containing a factor $u^{(i)}$, $i\ge2$, is
$(ju')^{k+1}$. Here $u'=\ell+p_\varepsilon'$ and $u^{(i)}=p_\varepsilon^{(i)}$ for $i\ge2$, with
$|p_\varepsilon^{(i)}|\le(2\pi)^i\varepsilon$; hence
$$\mathcal B_{k+1}\bigl(ju',\dots\bigr)=(j\ell)^{k+1}+\varepsilon\,R_{j,k}(\varepsilon),\qquad
|R_{j,k}(\varepsilon)|\le C_k\,j^{k+1}\quad(0<\varepsilon\le1),$$
for a constant $C_k$ depending only on $k$ and $\ell$. Therefore
$$T_\varepsilon^{(k+1)}(h)=\sigma e^{u(h)}\Bigl[\ell^{k+1}+\varepsilon R_{1,k}
+\underbrace{\sum_{j\ge2}g_j\sigma^{j-1}e^{(j-1)u(h)}\bigl((j\ell)^{k+1}+\varepsilon R_{j,k}\bigr)}_{=:E(h)}\Bigr],$$
and $|E(h)|\le e^{u(h)}\sum_{j\ge2}|g_j|(r/2)^{j-2}\bigl(|j\ell|^{k+1}+C_kj^{k+1}\bigr)=:e^{u(h)}D_k<\infty$
(the series converges because $\sum|g_j|\rho^j$ has radius $r$, and multiplying by the polynomial factor $j^{k+1}$
does not change the radius). Choose $B_k\ge B$ with $e^{\ell B_k+c}D_k\le|\ell|^{k+1}/4$ and then
$\varepsilon_k\le\min\{1,|\ell|^{k+1}/(4C_k)\}$; for $h\ge B_k$ and $\varepsilon<\varepsilon_k$ the bracket lies within
$|\ell|^{k+1}/2$ of $\ell^{k+1}$, so it has the sign of $\ell^{k+1}$ and $e^{u}>0$ gives the claim. Taking
$\varepsilon=0$ gives the statement for $T_q$ itself. $\square$

**Corollary 5.2 (regularity does not help either; PROVED).** Each $T_\varepsilon$ is real-analytic on its domain, so
*"real-analytic solution of (R3) which is eventually $k$-convex or $k$-concave"* still does not select $T_q$, for any
$k$. Nor does it help to demand the sign pattern of *all* orders simultaneously on a fixed half-line: fixing
$B$ and requiring $\operatorname{sign}T^{(k+1)}=\sigma(-1)^{k+1}$ on $[B,\infty)$ for all $k\le K$ is satisfied by
$T_\varepsilon$ for $\varepsilon<\min_{k\le K}\varepsilon_k$ once $B\ge\max_{k\le K}B_k$. Only the limit $K=\infty$
with a *uniform* $\varepsilon$-threshold could bite, and Theorem 5.1 gives no such uniformity — see Q3 of §10.
(Numerically the thresholds shrink geometrically, §8 group 7, which makes $\bigcap_k(0,\varepsilon_k)=\emptyset$
plausible; but those windows are measured **for the single profile $\cos2\pi h$**, whereas Q3 quantifies over all
defects, where no geometric decay has been shown.)

**Remark 5.3 (why: rigidity destroys selection).** In every Bohr–Mollerup-type theorem the canonical solution sits at
the *boundary* of the convexity condition being imposed: $\Delta^pg(n)\to0$ (`deformed_factorial.md` Lemma 2.1) is
exactly the statement that the $p$-th order margin degenerates, and it is the degeneracy that pins the periodic defect.
Here the opposite holds. By Prop. 2.1 the regular strip is the flow of a vector field, so $T_q^{(k+1)}=W_k(T_q)$ is a
fixed function of the phase point, $W_k=(V\,d/dy)^kV$ — **but not a nonvanishing one**: already
$W_1=\ell^2\eta\eta'$ vanishes wherever $\eta'=0$, which does happen for $e_q<a<1$ (Rem. 3.6). What the proof of
Theorem 5.1 actually uses, and all it needs, is the **local** statement at the fixed point:
$T_q^{(k+1)}(h)\sim\sigma\ell^{k+1}e^{u(h)}$ as $h\to+\infty$, nonvanishing there with the rigid sign
$\sigma(-1)^{k+1}$. On that half-line the $k$-convexity condition is satisfied with **room to spare** at every order,
and the room is an open neighbourhood in the defect. Selection can only be recovered in a coordinate where
$T_q$ is *affine* — the Koenigs coordinate, where the margin is exactly zero. That is the content of Theorem 3.1 of
`third_strip.md`, and §6 places it in Marichal–Zenaïdi's scheme.

---

## 6. Where Krull and Marichal–Zenaïdi apply, and what "order" means here

**6.1 The natural coordinate has no order.** Krull's theory, Bohr–Mollerup's theorem and Marichal–Zenaïdi's
$p$-convexity machinery all concern the **linear** difference equation
$$\Delta F=g,\qquad F(x+1)-F(x)=g(x),$$
and the MZ *degree* of the problem is the least integer $p\ge0$ with $\Delta^pg(n)\to0$ (`deformed_factorial.md`
Lemma 2.1(3) and Def. 0.4; MZ theorem numbers as cited there, not re-verified here). The height recurrence
$$T(h+1)=f_{q,a}\bigl(T(h)\bigr)$$
is **not of this form**: it is nonlinear and has no inhomogeneity, so there is no $g$ whose differences could be taken
and **no MZ order is defined at all** in the natural coordinate. The $k$-convexity axioms of §4–§5 are legitimate
axioms, but they are not MZ orders, and Theorem 5.1 says none of them selects.

**6.2 The Koenigs coordinate turns it into a degree-$1$ Krull problem.** Theorem 3.1(1) of `third_strip.md`
(= Lemma 1.1 here) is exactly the linearization: with $u=\ln|\psi\circ T|$,
$$\Delta u=\ell=\ln\lambda\qquad\text{(a constant)} .$$
This *is* Krull's equation, with inhomogeneity $g\equiv\ln\lambda$. Its degree: $\Delta^0g\equiv\ln\lambda\neq0$, so
$p=0$ fails; $\Delta^1g\equiv0$, so $p=1$ holds. **The MZ degree of the third strip is $1$.** Accordingly the
selecting axiom is $1$-convexity — ordinary convexity — of $u$, which is precisely Theorem 3.1(2)–(3) of
`third_strip.md`; and the canonical solution is not merely convex but **affine**, the hallmark of a constant
inhomogeneity (`wobble_selection.md` Rem. A.2 makes the same observation at rank $2$, where the inhomogeneity is the
constant $\Phi(a)$).

**Proposition 6.1 (order $1$ is least, in the Koenigs coordinate; PROVED).** Order $0$ fails there too: for
$0<\varepsilon<|\ell|/2\pi$ the defect $p_\varepsilon$ of Theorem 4.1 gives $u'=\ell-2\pi\varepsilon\sin2\pi h<0$
throughout, so $u$ is strictly decreasing (i.e. $0$-concave) and $T_\varepsilon\neq T_q$. Combined with Theorem 3.1
of `third_strip.md`, **the least selecting order in the Koenigs coordinate is exactly $1$**, and one bounded interval
of length $>1$ suffices — better than the "eventual" hypotheses MZ's scheme normally requires.

**6.3 Order is coordinate-dependent, and here catastrophically so.** MZ orders are invariant under *affine* changes of
the dependent variable, not under the map
$$u\ \longmapsto\ T=\psi^{-1}\bigl(\sigma e^{u}\bigr)$$
that connects the two coordinates. Summarising §§3–6:

| coordinate | equation | least selecting order |
|---|---|---|
| Koenigs $u=\ln\lvert\psi\circ T\rvert$ | $\Delta u=\ln\lambda$ (linear, constant inhomogeneity) | $1$ **[PROVED]** |
| natural $T$, equivalently $\Phi_q\circ T$ (Lemma 1.2) | $T(h+1)=f_{q,a}(T(h))$ (nonlinear) | none exists **[PROVED, Thm. 5.1]** |

Coordinate-freeness is recovered as in `third_strip.md` Cor. 3.2: the Koenigs Abel function
$\alpha=\ln|\psi|/\ln\lambda$ is attached to $f_{q,a}$ canonically up to an additive constant, so "order $1$ in the
Koenigs coordinate" is a statement about $f_{q,a}$ and not about a chart chosen by hand.

---

## 7. Comparison with the deformed factorial, and the $q\to1$ limit

**7.1 "The order shifts by one under deformation" is a rank-$\le2$ phenomenon.** For the deformed factorial the
generator coordinate is fixed in advance ($\Phi_q$) and the deformation enters the *inhomogeneity* of an equation that
was already linear: $\Delta g(n)\to1-q\neq0$ for $q<1$ against $\Delta g(n)\to0$ at $q=1$, so the least selecting order
moves $1\mapsto2$ (`deformed_factorial.md` Lemma 2.1(3), Thm. F, Cor. G.1). At rank $3$ the equation is **nonlinear**;
the deformation is absorbed entirely into $f_{q,a}$ and hence into $\psi$, and the linearized inhomogeneity is the
constant $\ln\lambda(q,a)$ **for every $q$**. So:

> **The order does not shift under deformation at rank $3$. It is $1$ in the Koenigs coordinate for every
> $q\in(0,1)$ — and at $q=1$ as well. What the deformation moves is $\lambda$, hence the impostor window
> $\varepsilon_*\asymp m(\ln\lambda)^2/4\pi^2$ (Cor. 4.3) and the *geometry* (convex for $a<1$, concave for $a>1$,
> Theorem 3.1 and Prop. 3.2; and the splitting of the Hooshmand regime, `third_strip.md` Prop. 7.1(4)) — not the
> order.**

The two files therefore answer the card's question in opposite ways, and the contrast is the point: at ranks $\le2$
the deformation costs one order in a fixed coordinate; at rank $3$ it costs *the coordinate itself*. The right slogan
for rank $3$ is **"order $1$ in the coordinate the dynamics supplies"**, and §5 shows there is no fallback: no order
whatsoever works in the coordinate the algebra supplies.

**7.2 The $q\to1$ endpoint (Szekeres): the same defect, with no deformation at all.** Everything in §§2–5 uses only
that $f$ is real-analytic, strictly increasing and strictly convex on an interval, with an attracting fixed point $L$
of multiplier $\lambda\in(0,1)$ and $1\in J\setminus\{L\}$. At $q=1$ and $1<a<e^{1/e}$ the map $f_{1,a}(y)=a^y$
satisfies all of these, with $L\in(1,e)$, $\lambda=L\ln a=\ln L\in(0,1)$, $\sigma=-1$ (`third_strip.md` §4). Hence,
**[PROVED at $q=1$]**:
1. Szekeres's regular tetration $h\mapsto{}^ha$ is **strictly concave on its whole domain** (Theorem 3.1, whose proof
   uses only $f''>0$, $f'>0$ and $\eta<0$);
2. it admits real-analytic **concave** impostors $\psi^{-1}(\lambda^he^{\varepsilon(\cos2\pi h-1)}\psi(1))$ for
   $0<\varepsilon\le(\ln\lambda)^2/\bigl(4\pi\sqrt{\pi^2+(\ln\lambda)^2}\bigr)$, agreeing with it at all integers
   (Theorem 4.1 with $m\ge1$);
3. no eventual $k$-convexity/$k$-concavity axiom in the natural coordinate characterises it, for any $k$ (Thm. 5.1).

So the Szekeres limit of `third_strip.md` §4 **carries no raw-convexity uniqueness theorem with it**: the classical
object has exactly the same defect as its deformations, and the $q\to1$ limit says nothing new about selection — a
negative but clean answer. It is consistent with the fact that uniqueness statements for regular tetration in the
literature are formulated either in an Abel/Koenigs coordinate or by complex-analytic conditions (Kneser-type), never
by real convexity of ${}^ha$ in $h$; **that observation is a consistency remark, not a citation — no source was
checked for it here.**

**7.3 One place the deformation does bite — and where the theory is weakest.** The whole $e_q<a<1$ half of regime (A)
is *created* by the deformation: at $q=1$ it is empty ($f_{1,a}(y)=a^y$ with $a<1$ is decreasing, the analogue of
regime (B)), so concavity for $a>1$ is what is inherited from Szekeres and convexity for $a<1$ is new. It is exactly
this new half that carries the defect of Prop. 3.4(3): there the second Koenigs coordinate $\kappa=\Phi_q(a)/(1-q)$
enters, $\eta'$ acquires a log-periodic profile of period $|\ln\kappa|$ whose mean is $\ln\kappa/\ln\lambda$, and
$\inf\eta'$ — hence the whole of §4 in that half — is uncontrolled. Note also $m|\ell|=|\ln\kappa|$ *if* one
substitutes the mean for $m$; that identity is a property of the mean, not of the infimum, and must not be used as
though it bounded the window. §7.2's $q=1$ statements are untouched by all of this ($m\ge1$ there, by Theorem 3.1).

---

## 8. Numerical verification

`tests/test_third_strip_order.py` (mpmath, 25 dps — 60 dps in group 4b —, **eleven** groups, all passing), reusing
the `Koenigs` class of
`tests/test_third_strip.py`; $\eta$ is computed from $\psi$ and an analytic $\psi'$
($\psi'(y)=\mathrm{ser}'(f^{\circ n}y-L)\,(f^{\circ n})'(y)\lambda^{-n}$, checked against `mpmath.diff` to $10^{-15}$).

**Groups 1–2.** $\eta\circ f=f'\eta$, $T_q'=\ell\,\eta(T_q)$, $T_q''=\ell^2\eta\eta'$, the transport identity (2.3) for
a perturbed solution, and the unit shift $\Phi_q(T(h))=\Phi_q(a)T(h-1)$ with
$(\Phi_q\circ T)''(h)=\Phi_q(a)T''(h-1)$ — all to $10^{-12}$ or better, for $T_q$ and for $T_\varepsilon$.

**Group 3 (signs of the second derivative, eight $(q,a)$ pairs, on $h\in[-2,5]$).** *This grid is a local window; for
$a<1$ it says nothing about $h\to-\infty$, where the sign can change (Rem. 3.6).* $\sigma T_q''>0$ and
$\sigma\,(\Phi_q\circ T_q)''>0$ at every sampled $h$ of a grid of step $1/6$ across $[-2,5]$ (truncated at
$h_{\min}+\frac14$ when $a>1$): **convex** for $a\in\{0.72,0.8,0.9,0.9\}$, **concave** for
$a\in\{1.05,1.15,1.18,1.2\}$.

**Group 4 ($\eta'$).** $\eta'(L)=1$ to $10^{-12}$; $\eta'\ge1+f''|\eta|/f'>1$ on $(0,L)$ for every $a>1$ tested
(Theorem 3.1); $\eta'<1$ on $(L,\infty)$ and $f'<\kappa<1$ for every $a<1$ (Prop. 3.2(1), 3.4(1)); and at
$y=L+2000$, $\eta'$ agrees with the **mean** $\ln\kappa/\ln\lambda$ of the asymptotic profile to within the measured
wobble band (Prop. 3.4(3)) — not to a limit, which does not exist:

| $(q,a)$ | $(0.5,0.8)$ | $(0.25,0.9)$ | $(0.75,0.9)$ | $(0.5,0.72)$ |
|---|---|---|---|---|
| $\eta'(L+2000)$ | $0.390522$ | $0.281256$ | $0.267778$ | $0.506151$ |
| $\operatorname{mean}R=\ln\kappa/\ln\lambda$ | $0.390067$ | $0.280909$ | $0.266640$ | $0.505771$ |
| relative wobble amplitude | $3.7\cdot10^{-5}$ | $<10^{-14}$ | $2.4\cdot10^{-3}$ | — |

**Group 4b (the counterexample of Rem. 3.6).** Independent, series-free evaluation of $\eta,\eta',\psi$ at arbitrary
$y>L$ (forward orbit to $L$ + the exact telescoping (3.1); 60 dps, started from $\eta(L+x)=x+O(x^2)$ at
$x=10^{-45}$; no Schröder series). At $(q,a)=(0.99,0.999)$: $L=0.99899093$, $\lambda=0.00899051$,
$\kappa=0.89995047$, $\psi(1)=1.009077\cdot10^{-3}$, and

| $y$ | $10$ | $10^3$ | $6686.7$ | $10^4$ | $5.4\cdot10^{11}$ |
|---|---|---|---|---|---|
| $h$ | $-1.93922$ | $-4.06105$ | $-8.84466$ | $-10.68526$ | $-172.81533$ |
| $\eta'(y)$ | $+9.2233\cdot10^{-1}$ | $+3.8313\cdot10^{-2}$ | $\mathbf{-7.3916\cdot10^{-4}}$ | $+1.4892\cdot10^{-2}$ | $\mathbf{-2.8208\cdot10^{-3}}$ |
| $T_q''(h)$ | $+177.04$ | $+138.61$ | $\mathbf{-5.635}$ | $+143.42$ | $\mathbf{-7.626\cdot10^{8}}$ |

and over one period of $\ln y$ at $y\approx10^8$: $\min R=-0.004872$, $\max R=+0.051206$,
$\operatorname{mean}R=0.02237485$ against $\ln\kappa/\ln\lambda=0.02237369$. These reproduce the referee's
`ref_s3o_12`/`ref_s3o_13` values to the digits quoted.

**Group 5 (periodic defect).** For $T_\varepsilon$: the recurrence, $T_\varepsilon(0)=1$, $T_\varepsilon(1)=a$,
$T_\varepsilon(n)=T_q(n)$ for $n=0,1,2,3$, the recovered Koenigs defect equals $\varepsilon(\cos2\pi h-1)$ to
$10^{-15}$ and is $1$-periodic, $p(0)=0$, $p(\frac12)=-2\varepsilon$, and $T_\varepsilon(\frac12)\neq T_q(\frac12)$.

**Group 6 (the window of Theorem 4.1).** Two scans. **(a) The local grid $h\in[-2,5]$:**
$\max_h(-\sigma T_\varepsilon'')$ at $\varepsilon=\varepsilon_*$ and at $4\varepsilon_*$ (negative $=$ the required
sign holds):

| $(q,a)$ | $\lambda$ | $\ell=\ln\lambda$ | $m$ used | $\varepsilon_*$ | at $\varepsilon_*$ | at $4\varepsilon_*$ |
|---|---|---|---|---|---|---|
| $(0.5,0.8)$   | $0.2440$ | $-1.4104$ | $0.3901$ | $1.94\cdot10^{-2}$ | $-2.9\cdot10^{-4}$ | $+4.5$ |
| $(0.25,0.9)$  | $0.5964$ | $-0.5168$ | $0.2809$ | $1.90\cdot10^{-3}$ | $-3.9\cdot10^{-3}$ | $+5.7\cdot10^{-2}$ |
| $(0.75,0.9)$  | $0.1330$ | $-2.0177$ | $0.2666$ | $2.71\cdot10^{-2}$ | $-1.5\cdot10^{-5}$ | $+6.7$ |
| $(0.5,0.72)$  | $0.1566$ | $-1.8542$ | $0.5058$ | $4.22\cdot10^{-2}$ | $-5.7\cdot10^{-5}$ | $+27$ |
| $(0.5,1.15)$  | $0.7901$ | $-0.2356$ | $1$ | $1.40\cdot10^{-3}$ | $-1.3\cdot10^{-3}$ | $+1.3\cdot10^{-1}$ |
| $(0.75,1.2)$  | $0.5630$ | $-0.5745$ | $1$ | $8.23\cdot10^{-3}$ | $-2.1\cdot10^{-4}$ | $+8.4\cdot10^{-1}$ |
| $(0.25,1.05)$ | $0.8477$ | $-0.1652$ | $1$ | $6.9\cdot10^{-4}$ | $-3.9\cdot10^{-4}$ | $+3.6\cdot10^{-2}$ |
| $(0.5,1.18)$  | $0.8950$ | $-0.1110$ | $1$ | $3.1\cdot10^{-4}$ | $-4.8\cdot10^{-3}$ | $+2.4\cdot10^{-2}$ |

For $a<1$ the "$m$ used" column is $\ln\kappa/\ln\lambda$, an **over-estimate** of $\inf\eta'$ by $\le2.4\cdot10^{-3}$
relative at these pairs (Prop. 3.4(3), Rem. 4.4a): these $\varepsilon_*$ are upper estimates of the licensed window.

**(b) The saturation region.** The estimate of Thm. 4.1 is saturated where $\eta'(T_\varepsilon(h))\approx m$, i.e. at
$h\to-\infty$ for $a<1$ ($T\to\infty$) and $h\to+\infty$ for $a>1$ ($T\to L$). The grid $[-2,5]$ reaches the
saturating end only in the $a>1$ rows, so scan (a) measures a *local* threshold for $a<1$. Re-scanning
$\min_hQ(h)$, $Q=p_\varepsilon''+(\ell+p_\varepsilon')^2\eta'(T_\varepsilon)$, over $h\in[-13,-12]$ for $a<1$ and
$h\in[4,5]$ for $a>1$ (step $1/40$):

| $(q,a)$ | $\varepsilon_*$ | at $\varepsilon_*$ | at $1.05\varepsilon_*$ | at $1.2\varepsilon_*$ | at $4\varepsilon_*$ |
|---|---|---|---|---|---|
| $(0.5,0.8)$  | $1.936\cdot10^{-2}$ | $+9.77\cdot10^{-4}$ OK | $-3.78\cdot10^{-2}$ **fails** | $-1.54\cdot10^{-1}$ | $-2.32$ |
| $(0.75,0.9)$ | $2.710\cdot10^{-2}$ | $+1.83\cdot10^{-3}$ OK | $-5.24\cdot10^{-2}$ **fails** | $-2.15\cdot10^{-1}$ | $-3.25$ |
| $(0.5,1.15)$ | $1.402\cdot10^{-3}$ | $+8.22\cdot10^{-3}$ OK | $+5.45\cdot10^{-3}$ OK | $-2.86\cdot10^{-3}$ **fails** | $-1.58\cdot10^{-1}$ |
| $(0.75,1.2)$ | $8.225\cdot10^{-3}$ | $+4.44\cdot10^{-3}$ OK | $-1.21\cdot10^{-2}$ **fails** | $-6.16\cdot10^{-2}$ | $-0.985$ |

**The true threshold lies in $[\varepsilon_*,1.05\,\varepsilon_*]$ at three of the four pairs and in
$[1.05\,\varepsilon_*,1.2\,\varepsilon_*]$ at the fourth: the window of Theorem 4.1 is sharp within $5\%$** — not
within a factor $4$, as the first version concluded from the local grid. This is what the derivation predicts: the
only slack besides $\eta'\ge m$ is the discarded $m\,p_\varepsilon'^2=O(\varepsilon^2)$ term. Pushing the $a<1$ scan
further out ($h\in[-70,-69]$) the margin at $\varepsilon_*$ settles to a positive constant
($5.7\cdot10^{-4}$ at $(0.75,0.9)$, $2.3\cdot10^{-4}$ at $(0.5,0.8)$), because $\eta'(T(h))$ is asymptotically
$1$-periodic in $h$ and phase-locks with $p_\varepsilon$; those margins are *smaller than the $m$ over-estimate at
some pairs*, so scan (b) is evidence, not proof.

**Group 7 (no finite order).** For $k=0,1,2,3$ and four $(q,a)$ pairs, at $h\in\{3,3.25,3.5,3.75,5\}$, derivatives by
`mpmath.diff` (the first version used order-$4$ central differences of step $1/8$, too crude an instrument):
$\operatorname{sign}T_q^{(k+1)}=\sigma(-1)^{k+1}$, and the impostor keeps that sign for
$\varepsilon=\frac14(|\ell|/2\pi)^{k+1}$ while losing it for $4(|\ell|/2\pi)^{k+1}$. **The order-$k$ window scales
like $\bigl(|\ln\lambda|/2\pi\bigr)^{k+1}$** — geometric decay in $k$, which is exactly why Cor. 5.2's "all orders with
a uniform $\varepsilon$" is the only conceivable escape. Example at $(0.5,0.8)$: $(|\ell|/2\pi)^{k+1}=
2.24\cdot10^{-1},\,5.04\cdot10^{-2},\,1.13\cdot10^{-2},\,2.54\cdot10^{-3}$ for $k=0,1,2,3$.

**Group 8 (Koenigs coordinate).** $u$ is affine for $T_q$ ($u''=0$ to $10^{-12}$); for $T_\varepsilon$ with
$\varepsilon<|\ell|/4\pi$, $u'<0$ throughout (order $0$ fails there too, Prop. 6.1) while $u''$ changes sign inside
every unit interval, so Theorem 3.1 of `third_strip.md` correctly rejects it.

**Group 9 ($q=1$, Szekeres).** For $a\in\{1.4,1.44\}$: $L\in(1,e)$, $\lambda=\ln L\in(0,1)$, $\psi(1)<0$; regular
tetration is strictly concave on $[-0.5,4]$; the impostor is concave at $\varepsilon_*$ and not at $4\varepsilon_*$,
and matches $^{\,n}a$ at integers.

**Summary line.** `11/11 test groups passed.`

---

## 9. Summary of what is proved, and under what hypotheses

| statement | tag |
|---|---|
| Lemma 1.1 (periodic defect in the Koenigs coordinate) | **PROVED** (= `third_strip.md` Thm. 3.1(1)) |
| Lemma 1.2 / Cor. 1.3 (the two natural coordinates are one axiom, shifted by $1$) | **PROVED** |
| Prop. 2.1 ($T_q$ is the flow of $V=\ell\psi/\psi'$; $\eta\circ f=f'\eta$) | **PROVED** |
| Prop. 2.2 transport identity $T''=\eta(T)[u'^2\eta'(T)+u'']$ | **PROVED** |
| Cor. 2.3 (Koenigs convexity $\Rightarrow$ natural convexity, one way, with slack) | **PROVED** |
| Lemma 3.0 (telescoping formula for $\eta'$) | **PROVED** |
| **Thm. 3.1**: $\eta'>1$ on $(0,L)$ and $T_q$ **strictly concave on its whole domain**, $1<a<a_+(q)$ | **PROVED** (upgrades `third_strip.md` §7.1) |
| Prop. 3.2: $\eta'<1$ on $(L,\infty)$; $T_q$ strictly convex on a half-line, $e_q<a<1$ | **PROVED** |
| $T_q$ convex on **all** of $\mathbb R$ for $e_q<a<1$; $\eta'\to\ln\kappa/\ln\lambda$ | **FALSE** (Rem. 3.6: $m<0$ at $(0.99,0.999)$; the limit does not exist) |
| Prop. 3.4(2) ($\eta'$ decreases along backward orbits, increments summable) | **PROVED** |
| Prop. 3.4(3) ($\eta'=R(\ln y)+o(1)$, $R$ $|\ln\kappa|$-periodic, $\operatorname{mean}R=\ln\kappa/\ln\lambda$, $m=\min R<\operatorname{mean}R$) | **NUMERICAL** |
| $m=\inf\eta'>0$ for $e_q<a<1$ | **OPEN, and false somewhere in (A)** |
| Lemma 3.3 (convexity propagates forward, concavity backward) | **PROVED** |
| Prop. 3.4(1): $f'<\kappa<1$ and $\eta\to\infty$ for $a<1$ | **PROVED** |
| **Thm. 4.1** (analytic impostor, window $\varepsilon_*=m\ell^2/4\pi\sqrt{\pi^2+m^2\ell^2}$), $1<a<a_+(q)$, $m\ge1$ | **PROVED, unconditional** |
| Thm. 4.1 for $e_q<a<1$ | **CONDITIONAL on $m=\inf\eta'>0$** over an uncharacterised sub-region; the hypothesis fails at $(0.99,0.999)$ |
| Cor. 4.3 (the window closes as $a\uparrow a_+(q)$, like $(\ln\lambda)^2$) | **PROVED** |
| **Thm. 5.1** (no finite selecting order in either natural coordinate) + Cor. 5.2 | **PROVED** |
| Prop. 6.1 (least selecting order in the Koenigs coordinate is exactly $1$) | **PROVED** |
| §7.2 (Szekeres at $q=1$: concave, with impostors, no order) | **PROVED** |
| Rem. 1.2a (leftmost unit interval, $a>1$); Cor. 2.3 without pointwise strictness | **PROVED** |
| the order-$k$ window scales like $(|\ln\lambda|/2\pi)^{k+1}$; $\varepsilon_*$ sharp within $5\%$ in the saturation region | **NUMERICAL** |

**Answers to the card's questions, in one line each.** *Does order-$1$ convexity in (i) or (ii) select?* No, in both
halves of the regime and in both coordinates, which are the same shift-invariant coordinate (Lemma 1.2); the impostors
are real-analytic and the amplitude window is $\varepsilon_*\asymp m(\ln\lambda)^2/4\pi^2$ (Thm. 4.1) —
unconditionally for $1<a<a_+(q)$, and for $e_q<a<1$ wherever $m=\inf\eta'>0$ (elsewhere order $1$ fails even more
cheaply, $T_q$ itself not being convex there, Rem. 3.6). *Least selecting order?* None
exists in the natural coordinate (Thm. 5.1); it is exactly $1$ in the Koenigs coordinate (Prop. 6.1 with
`third_strip.md` Thm. 3.1). *Where does MZ's linear theory fail and what replaces it?* The height recurrence is
nonlinear, so no MZ order is defined; the Koenigs coordinate linearizes it to Krull's equation $\Delta u=\ln\lambda$
of degree $1$ (§6). *Order shift under deformation?* No — that is a rank-$\le2$ phenomenon; at rank $3$ the deformation
is absorbed by the linearizing coordinate and moves only $\lambda$, hence the window and the convex/concave geometry
(§7.1).

---

## 10. Open questions

1. **(Q1, the amplitude of the Koenigs wobble at infinity, $a<1$.)** By Prop. 3.4(3) and Rem. 3.5, $\psi$ is **not**
   regularly varying at $\infty$: $\Psi=\psi\circ\varsigma^{-1}$ solves $\Psi(\kappa w)=\lambda\Psi(w)$, whose
   general solution is $w^{\gamma}\Pi(\ln w)$ with $\Pi$ $|\ln\kappa|$-periodic and non-constant here. Three
   questions, in increasing difficulty: **(a)** prove $\eta'(y)-R(\ln y)\to0$ with $R$ $|\ln\kappa|$-periodic;
   **(b)** prove $\operatorname{mean}R=\ln\kappa/\ln\lambda$ (verified to $10$ digits at every pair tested — a clean
   new conjecture); **(c)** characterise $\{(q,a)\in(\mathrm A):\min R>0\}$, equivalently the sub-region on which
   $T_q(a,\cdot)$ is convex on all of $\mathbb R$ and Theorem 4.1 applies for $a<1$. Numerically the relative
   amplitude of $R$ grows with $q$ and $\min R$ crosses $0$ somewhere between $q=0.9$ and $q=0.99$ (Rem. 3.5, 3.6).
   This replaces the first version's Q1, which asked for a proof of a **false** statement.
2. **(Q2, exact sharpness of the window.)** §8 group 6(b) brackets the true threshold in
   $[\varepsilon_*,1.2\,\varepsilon_*]$, with the margin at $\varepsilon_*$ settling to a positive constant as
   $h\to\mp\infty$. Is $\varepsilon_*$ *exactly* the threshold in that limit — i.e. is the only loss the discarded
   $m\,p_\varepsilon'^2=O(\varepsilon^2)$ term? A closed-form admissible set for the profile $\cos2\pi h$, in the
   style of Rem. G.2 of `deformed_factorial.md`, would settle it; the obstruction is that $\eta'$ varies along the
   orbit (log-periodically, Prop. 3.4(3)), so the worst phase and the worst height interact.
3. **(Q3, the only surviving escape.)** Theorem 5.1 gives, for each $k$, a window $\varepsilon_k$; numerically
   $\varepsilon_k\asymp(|\ln\lambda|/2\pi)^{k+1}$ shrinks geometrically **for the profile $\cos2\pi h$**. Does
   *"$\operatorname{sign}T^{(k+1)}=\sigma(-1)^{k+1}$ on $[B,\infty)$ for every $k$"* — complete monotonicity of
   $\sigma(T-L)$ up to sign — **select** $T_q$? A proof must quantify over *all* defects $p$, where no geometric
   decay has been shown; it would be the first positive selection theorem in the natural coordinate.
4. **(Q4, regime (B) and the parabolic boundary.)** For $a_-(q)<a<e_q$ the multiplier is negative and $T$ has a
   mandatory phase (`third_strip.md` §7.2): the transport identity (2.3) still holds but "convexity" is not the right
   axiom. At $a=a_+(q)$ ($\lambda=1$) Cor. 4.3 says the window closes; does raw convexity actually select there —
   i.e. is there a genuine parabolic selection theorem for $T$ itself, not only for the Abel function as in
   Kuczma 1965? See also Q2 and Q4 of `third_strip.md` §10.
5. **(Q5, Lean.)** Prop. 2.1, Lemma 3.0 and Theorem 3.1 are short and use no complex analysis given a `Koenigs`
   hypothesis bundle; they are a natural companion to the conditional formalization proposed in `third_strip.md` Q6.
