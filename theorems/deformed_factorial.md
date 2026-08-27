# The deformed factorial $\mathfrak F_q$: a higher-order Bohr–Mollerup theorem, and why order one fails

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** bdfa18f8 · **Date:** 2026-08-26 · **Sources:** `research/feasibility_factorial.md`
(card 7009b0b2), `research/prior_art_round2.md` (card 8dfbaf14), checkpoint §64–§70,
`theorems/wobble_selection.md` §1, `paper/NOTATION.md` · **Numerics:**
`tests/test_deformed_factorial.py` (mpmath, 30 digits; 15 groups, all passing) · **Status
legend:** **[PROVED]** = proved in full here; **[CITED]** = reduced to a named, verified
external theorem, quoted verbatim; **[NUMERICAL]** = test file only, labelled as such in the
statement; **[OPEN]**.

**Status.** Theorem F (uniqueness) is **proved** twice: as an application of Marichal–Zenaïdi's
order-$2$ Bohr–Mollerup theorem (Thm 1.4 of [MZ-tutorial], *Aequationes Math.* **98** (2024)
455–481), and by a self-contained $C^2$/$C^3$ argument using no higher-order-convexity
machinery. Proposition G (the literal Bohr–Mollerup analogue is **false** for every $q<1$,
window $\propto1-q$), Proposition H (self-contained uniqueness, quantitative, with its
sharpness), the deformed Stirling formula with an explicit two-sided error bound, the
rank-invariant set $\{1,3\}$ (the memo had only a grid scan) and the two fork lemmas are all
proved here.

**Honesty about novelty — stated here and not buried.** *The uniqueness engine of Theorem F is
not ours*: it is Marichal–Zenaïdi's Theorem 1.4 at order $p=2$, itself a generalization of Krull
(1948/49), itself of Bohr–Mollerup (1922); and the existence half is a linear combination of two
examples catalogued in their book (Remark 3.2). *The phenomenon "order $1$ fails, order $2$
selects" is not ours either*: Moak (1980) proved it for Jackson's $\Gamma_q$ with base $q>1$,
and Marichal–Zenaïdi read his theorem as their $p=2$ case (book, Remark 10.3) — see Remark G.3.
*The architecture "fold a generator-conjugated product, then interpolate it" is not ours*: it is
Suyari's Tsallis $n!_q=1\otimes_q\cdots\otimes_qn$ and the axiomatic $q$-gamma of Niven–Suyari
(2009), for the generator $\ln_q$ — see §9 item 5. What a round-2 prior-art pass did **not**
find anywhere is the object: no source contains $\mathfrak F_q$, the generator
$\Phi_q=(1-q)x+q\ln x$, or a triangular$\leftrightarrow$factorial interpolation.

So what this note adds is (i) that family, its Lambert-$W$ closed form, and the reading of its
recurrence as **Krull's equation with the generator as its own inhomogeneity**, $\Delta
f=\Phi_q$ — which is what makes the *order* $q$-dependent; (ii) an *explicit* $1$-periodic
convex impostor with the window $\varepsilon<(1-q)/4\pi^2$ (sufficient; sharp constant, endpoint
admissible — Rem. G.2), the failure of $p=0$, and hence $p=2$ as the least selecting order
(**Proposition G**); (iii) a self-contained smooth-category proof, quantitative, with its
sharpness and the determination of which half of the dichotomy occurs (**Proposition H**); (iv)
the deformed Stirling formula with an explicit error bound; (v) the rank-invariant set $\{1,3\}$
and the sandwich $\min(T,\Gamma)\le\mathfrak F_q\le\max(T,\Gamma)$; (vi) the two fork lemmas.
Items (ii)–(iii) are the mathematical content; the rest is framing. Read this as *an application
and a sharpening in one worked family*, not as a new uniqueness theorem and not as a new
phenomenon.

---

## 0. Conventions, standing hypotheses, notation

Throughout $q$ is a **fixed** parameter of $(0,1)$; $q=0$ and $q=1$ occur only as limits and are
always flagged. Notation follows `paper/NOTATION.md`; $W$ is the principal Lambert function.

$$\alpha:=\frac{1-q}q,\quad \Phi_q(x):=(1-q)x+q\ln x\ (x>0),\quad
\Phi_q^{-1}(s)=\tfrac1\alpha W\bigl(\alpha e^{s/q}\bigr),\quad e_q:=\Phi_q^{-1}(0)=\tfrac{W(\alpha)}\alpha,$$

$$A_q(a,b):=\Phi_q^{-1}\bigl(\Phi_q(a)+\Phi_q(b)\bigr),\quad
M_q(a,b):=\Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr),\quad
T(x):=\tfrac{x(x+1)}2,\quad \kappa:=\tfrac q{1-q}=\tfrac1\alpha,\quad \psi:=\Gamma'/\Gamma.$$

**Lemma 0.1 (the generator).** **[PROVED]** $\Phi_q$ is a real-analytic, strictly increasing
bijection $(0,\infty)\to\mathbb R$ with $\Phi_q'=(1-q)+q/x>0$, $\Phi_q''=-q/x^2<0$,
$\Phi_q'''=2q/x^3>0$. Its inverse is the stated Lambert expression, and $\Phi_q(e_q)=0$,
$\Phi_q(1)=1-q>0$, so $e_q\in(0,1)$. Consequently $A_q$ is an associative, commutative operation
on $(0,\infty)$ with neutral element $e_q$, and $\Phi_q$ is an isomorphism
$\bigl((0,\infty),A_q\bigr)\to(\mathbb R,+)$.

*Proof.* $\Phi_q'>0$ and $\Phi_q(x)\to\mp\infty$ as $x\to0^+,\infty$ give the bijection. For the
inverse, $s=(1-q)x+q\ln x$ gives $\alpha e^{s/q}=(\alpha x)e^{\alpha x}$, so $\alpha x=W(\alpha
e^{s/q})$ on the principal branch since $\alpha x>0$; $\Phi_q(1)=1-q>0=\Phi_q(e_q)$ gives
$e_q<1$; transporting $(\mathbb R,+)$ gives the rest. $\blacksquare$

**Definition 0.2 (the deformed factorial).** For $x>-1$,

$$\boxed{\ \mathfrak F_q(x):=\Phi_q^{-1}\bigl[G_q(x)\bigr],\qquad
G_q(x):=(1-q)\,T(x)+q\ln\Gamma(x+1)
\ =\ (1-q)\tfrac{x(x+1)}2+q\ln\Gamma(x+1).\ }$$

Equivalently $\mathfrak F_q(x)=\frac1\alpha W\bigl(\alpha\,\Gamma(x+1)e^{\alpha T(x)}\bigr)$,
since $e^{G_q(x)/q}=\Gamma(x+1)e^{\alpha T(x)}$; both make sense wherever $\Gamma(x+1)>0$.

**Definition 0.3 (generator coordinates).** For $\mathfrak F:(-1,\infty)\to(0,\infty)$ put
$f:=\Phi_q\circ\mathfrak F(\cdot-1):(0,\infty)\to\mathbb R$, so $\mathfrak
F(x)=\Phi_q^{-1}(f(x+1))$. We write $f_q(x):=G_q(x-1)=(1-q)\frac{x(x-1)}2+ q\ln\Gamma(x)$ for
the coordinate of $\mathfrak F_q$, and $g:=\Phi_q$ for the inhomogeneity; $\Delta
u(x)=u(x+1)-u(x)$.

**Definition 0.4 (higher-order convexity, after [MZ-tutorial] §2).** For an integer $p\ge0$, $u$
is ***$p$-convex*** on an interval if all its divided differences of order $p+1$ are $\ge0$,
***$p$-concave*** if $-u$ is $p$-convex; so $0$-convex $=$ nondecreasing, $1$-convex $=$ convex.
For $u\in C^p$ on an open interval, $p$-convex **iff $u^{(p)}$ is nondecreasing**; for $u\in
C^{p+1}$, iff $u^{(p+1)}\ge0$. ***Eventually $p$-convex*** $=$ $p$-convex on some $[B,\infty)$;
"$\Phi_q$-$p$-convex" means "$\Phi_q\circ\mathfrak F$ is $p$-convex".

**Definition 0.5 (the candidate selection axioms).** For a solution $\mathfrak F$ of (R) with
coordinate $f=\Phi_q\circ\mathfrak F(\cdot-1)$. **Mind the unit shift, once and for all:** the
axioms below are stated for $f$ on $(0,\infty)$, while Theorem F and Prop. G speak of
$\Phi_q\circ\mathfrak F=f(\cdot+1)$ on $(-1,\infty)$ — immaterial for *eventual* conditions,
exact for global ones, but load-bearing in Prop. G(4), where "increasing on $[1,\infty)$" means
$F'>0$ on $[2,\infty)$ and would be **false** about $f$ on $[1,\infty)$ ($f_q'(1)<0$ for
$q>1/(1+2\gamma)\approx0.4641$).

| tag | axiom |
|---|---|
| **(R)** | *recurrence*: $\mathfrak F(x+1)=A_q\bigl(\mathfrak F(x),x+1\bigr)$ for all $x>-1$ |
| **(N)** | *normalization*: $\mathfrak F(0)=e_q$, equivalently $f(1)=0$ |
| **(C$_0$)** | $f$ is eventually nondecreasing ($0$-convex) |
| **(C$_1$)** | $f$ is convex on $(0,\infty)$ ($\Phi_q$-convexity — the literal Bohr–Mollerup axiom) |
| **(C$_1^{\mathrm{ev}}$)** | $f$ is eventually convex or eventually concave |
| **(C$_2$)** | $f$ is eventually $2$-convex **or** eventually $2$-concave |
| **(C$_2^{[T]}$)** | $f$ is $2$-convex or $2$-concave on the single interval $[T,T+1]$ |
| **(S)** | $f$ is $2$-concave on $(0,\infty)$ (the property $f_q$ actually has) |

Theorem F says (C$_2$) selects; Proposition G that (C$_0$), (C$_1$), (C$_1^{\mathrm{ev}}$) do
**not**; Proposition H.4 that (C$_2^{[T]}$) does **not**, for any single $T$ — in contrast with
`wobble_selection.md` Theorem A(1), where one bounded interval of length $>1$ suffices.

---

## 1. Closed form, the fold, the sandwich, the invariants

### 1.1 The recurrence in generator coordinates

**Lemma 1.1 (transport).** **[PROVED]** Let $\mathfrak F:(-1,\infty)\to(0,\infty)$ and
$f=\Phi_q\circ\mathfrak F(\cdot-1)$. Then $\mathfrak F(x+1)=A_q(\mathfrak F(x),x+1)$ for all
$x>-1$ $\iff$ $\Delta f(x)=\Phi_q(x)$ for all $x>0$; and $\mathfrak F(0)=e_q\iff f(1)=0$; and
$\mathfrak F\in C^k\iff f\in C^k$ for every $k\in\{0,1,\dots,\infty,\omega\}$.

*Proof.* Apply the bijection $\Phi_q$ and use $\Phi_q(A_q(a,b))=\Phi_q(a)+\Phi_q(b)$ (Lemma 0.1;
Lean `Hyperops.Φ_A`): $f(x+2)=\Phi_q(\mathfrak F(x+1))=\Phi_q(\mathfrak F(x))+\Phi_q(x+1)
=f(x+1)+\Phi_q(x+1)$, which as $x$ ranges over $(-1,\infty)$ is $\Delta f(y)=\Phi_q(y)$ for
$y=x+1>0$. The normalization is $\Phi_q(e_q)=0$ (Lean `Hyperops.Φ_e`); regularity transfers
because $\Phi_q$ is a real-analytic diffeomorphism with nonvanishing derivative. $\blacksquare$

So the whole problem is **Krull's difference equation with the generator as its own
inhomogeneity**:

$$\boxed{\ \Delta f=\Phi_q\quad\text{on }(0,\infty),\qquad f(1)=0.\ }\tag{K}$$

At $q=1$ this is $\Delta f=\ln x$, solved convexly by $\ln\Gamma$; at $q=0$ it is $\Delta f=x$,
solved by $x(x-1)/2$. For $0<q<1$ it is a genuine mixture, and §2 shows that the mixture changes
the *order* of the selection problem.

**Proposition 1.2 (the closed form solves (K); folds and special values).** **[PROVED]** (1)
$f_q(x)=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)$ satisfies $\Delta f_q=\Phi_q$, $f_q(1)=0$;
equivalently $\mathfrak F_q$ satisfies (R) and (N). (2) $\mathfrak
F_q(n)=\operatorname{Fold}_{A_q}(1,\dots,n):=A_q(\cdots A_q(A_q(1,2),3)\cdots,n)$ for every
integer $n\ge1$, and the empty fold is $\mathfrak F_q(0)=e_q$. (3) $\mathfrak F_q(1)=1$ and
$\mathfrak F_q(3)=6$, **for every $q\in(0,1)$**. (4) $\mathfrak F_q$ is real-analytic on
$(-1,\infty)$, strictly increasing on $[1,\infty)$, and $\to\infty$.

*Proof.* (1) $\Delta[(1-q)\frac{x(x-1)}2]=(1-q)x$ and
$\Delta[q\ln\Gamma](x)=q\ln\frac{\Gamma(x+1)}{\Gamma(x)}=q\ln x$ sum to $\Phi_q(x)$, and
$f_q(1)=q\ln\Gamma(1)=0$; Lemma 1.1 transports this to (R), (N). (2) $\Phi_q$ carries
$A_q$-folds to sums, so $\Phi_q(\operatorname{Fold}_{A_q}(1,\dots,n))=\sum_{k=1}^n\Phi_q(k)
=(1-q)\frac{n(n+1)}2+q\ln n!=G_q(n)=\Phi_q(\mathfrak F_q(n))$; the empty sum is $0=\Phi_q(e_q)$.
(3) $G_q(1)=(1-q)+q\ln1=\Phi_q(1)$ and $G_q(3)=6(1-q)+q\ln6=\Phi_q(6)$, because
$T(1)=1=\Gamma(2)$, $T(3)=6=\Gamma(4)$. (4) $G_q'(x)=(1-q)(x+\frac12)+q\psi(x+1)$ has both
summands positive for $x\ge1$ ($\psi$ increasing, $\psi(2)=1-\gamma>0$); compose with the
increasing real-analytic $\Phi_q^{-1}$. The restriction to $[1,\infty)$ is necessary for
**every** $q\in(0,1)$, not only $q$ near $1$: $G_q'$ always has an interior zero, only its
location moving ($x=-0.054,\,0.030,\,0.367,\,0.452$ at $q=0.4,\,0.5,\,0.9,\,0.99$, tending to
$\Gamma$'s minimum $0.4616$). $\blacksquare$

### 1.2 The sandwich, and the rank-invariant set

Subtracting $(1-q)T(x)+q\ln\Gamma(x+1)$ from both sides of $\Phi_q(y)=G_q(x)$, with $y=\mathfrak
F_q(x)$, turns the definition into the relation that carries all of §1.2 — note that it is
**affine in $q$**:

$$\boxed{\ (1-q)\bigl(y-T(x)\bigr)+q\bigl(\ln y-\ln\Gamma(x+1)\bigr)=0.\ }\tag{E}$$

**Proposition 1.3 (sandwich).** **[PROVED]** For every $q\in(0,1)$ and every $x>-1$,
$\min(T(x),\Gamma(x+1))\le\mathfrak F_q(x)\le\max(T(x),\Gamma(x+1))$, with equality on either
side only where $T(x)=\Gamma(x+1)$, i.e. only at $x\in\{1,3\}$ (Prop. 1.4). So $T\le\mathfrak
F_q\le\Gamma(\cdot+1)$ on $(0,1)\cup(3,\infty)$, $\Gamma(\cdot+1)\le\mathfrak F_q\le T$ on
$(1,3)$, and $0<\mathfrak F_q<\Gamma(\cdot+1)$ on $(-1,0]$, where $T\le0$.

*Proof.* Write $y=\mathfrak F_q(x)>0$, $T=T(x)$, $\Gamma=\Gamma(x+1)>0$. If $y>\max(T,\Gamma)$
then $y-T>0$ and $\ln y-\ln\Gamma>0$, so the left side of (E) is $>0$ — impossible; if
$y<\min(T,\Gamma)$ both terms are $<0$, again impossible (both steps use $1-q>0$ and $q>0$). If
$y=\max(T,\Gamma)>\min(T,\Gamma)$ then one term of (E) vanishes and the other is $>0$, so
equality forces $T=\Gamma$. For $x\in(-1,0]$, $T(x)\le0<y$. $\blacksquare$

**Proposition 1.4 (rank-invariant set).** **[PROVED — upgraded from the memo's grid scan]** Fix
$x>-1$. Then $q\mapsto\mathfrak F_q(x)$ is constant on $(0,1)$ $\iff T(x)=\Gamma(x+1) \iff
x\in\{1,3\}$, and then $\mathfrak F_q(x)=T(x)=\Gamma(x+1)$ ($=1$ at $x=1$, $=6$ at $x=3$).
Moreover $\Gamma(x+1)<T(x)$ exactly on $(1,3)$, and $\Gamma(x+1)>T(x)$ exactly on
$(0,1)\cup(3,\infty)$.

*Proof.* ($\Leftarrow$) If $T(x)=\Gamma(x+1)=:c>0$ then $y=c$ solves (E) for every $q$, and (E)
has at most one solution since $\Phi_q$ is injective. ($\Rightarrow$) If $\mathfrak F_q(x)=y$
for all $q$ with $y$ independent of $q$, rewrite (E) as $(y-T)+q[(\ln y-\ln\Gamma)-(y-T)]=0$:
affine in $q$ and vanishing on $(0,1)$, hence identically; its value at $q=0$ gives $y=T$ and
then its slope gives $\ln y=\ln\Gamma$, so $T=\Gamma(x+1)$. (Impossible for $x\in(-1,0]$, where
$T(x)\le0<y$: no invariant points there.) For the root count, $T$ and $\Gamma(x+1)$ are positive
on $(0,\infty)$, so $T=\Gamma(x+1)\iff\varphi(x)=0$ for $\varphi(x):=\ln\Gamma(x+1)-\ln
x-\ln(x+1)+\ln2$; differentiating twice,

$$\varphi''(x)=\psi'(x+1)+\frac1{x^2}+\frac1{(x+1)^2}\ >\ 0\qquad(x>0),$$

because the trigamma function $\psi'(x+1)=\sum_{n\ge1}(x+n)^{-2}$ is positive. So $\varphi$ is
**strictly convex** on $(0,\infty)$ and has **at most two zeros** there; it has the two zeros
$\varphi(1)=\ln\Gamma(2)-\ln1=0$ and $\varphi(3)=\ln6-\ln6=0$. Hence the zero set is exactly
$\{1,3\}$, and by strict convexity $\varphi<0$ on $(1,3)$, $\varphi>0$ elsewhere on
$(0,\infty)$. $\blacksquare$

Props. 1.3 and 1.4 are the precise sense in which $\mathfrak F_q$ *interpolates* triangular and
factorial — a pointwise order relation holding for every $q$ at once — and the strict convexity
of $\varphi$ turns the memo's grid scan on $(0,20]$ into a proof valid on all of $(0,\infty)$:
the coincidence $\mathfrak F_q(3)=6$ of checkpoint §65 is one of *exactly* two.

**Proposition 1.5 (endpoint degenerations).** **[PROVED]** With $\kappa=q/(1-q)$: (1) as
$q\to1^-$ ($\kappa\to\infty$), $\mathfrak F_q\to\Gamma(\cdot+1)$ uniformly on compact subsets of
$(-1,\infty)$, with $|\ln\mathfrak F_q(x)-\ln\Gamma(x+1)|\le\kappa^{-1}|\Gamma(x+1)-T(x)|$; (2)
as $q\to0^+$, $\mathfrak F_q\to T$ uniformly on compact subsets of $(0,\infty)$, with
$|\mathfrak F_q(x)-T(x)|\le\kappa|\ln T(x)-\ln\Gamma(x+1)|+o(\kappa)$, and $\mathfrak
F_q(0)=e_q\to0=T(0)$; (3) **caveat on $(-1,0)$:** there $T(x)<0$ and $\mathfrak F_q(x)\to0$, not
$T(x)$ — indeed $\mathfrak F_q(x)\sim\Gamma(x+1)e^{T(x)/\kappa}$, exponentially small in
$1/\kappa$. The $q\to0$ degeneration is about $[0,\infty)$ only.

*Proof.* By Prop. 1.3, $\mathfrak F_q(x)$ lies between $T(x)$ and $\Gamma(x+1)$, hence is
bounded above on a compact $K\subset(-1,\infty)$ by $\max_K\max(T,\Gamma)$ and, for
$K\subset(0,\infty)$, below by $\min_K\min(T,\Gamma)>0$, uniformly in $q$. (1) (E) reads $\ln
y-\ln\Gamma(x+1)=-\kappa^{-1}(y-T(x))$ with $|y-T|\le|\Gamma-T|$; let $\kappa\to\infty$. (2) (E)
reads $y-T(x)=-\kappa(\ln y-\ln\Gamma(x+1))$, whose second factor is bounded on $K$ uniformly in
$q$; so $y\to T$ uniformly, and resubstituting $y=T+O(\kappa)$ gives the first-order form. At
$x=0$, $e_q=W(\alpha)/\alpha\to0$ as $\alpha\to\infty$. (3) (E) gives $\ln
y=\ln\Gamma(x+1)+\kappa^{-1}(T(x)-y)$ with $T(x)<0<y<\Gamma(x+1)$, so $\ln
y\le\ln\Gamma(x+1)+T(x)/\kappa\to-\infty$. Bootstrapping once, $y\le\Gamma(x+1)e^{T(x)/\kappa}$
forces $y\to0$, hence $y/\kappa\to0$, so $\ln y=\ln\Gamma(x+1)+T(x)/\kappa-y/\kappa
=\ln\Gamma(x+1)+T(x)/\kappa+o(1)$: the asserted $\sim$. $\blacksquare$

**Proposition 1.6 (monotonicity in $q$).** **[PROVED]** Fix $x>-1$ and abbreviate $T:=T(x)$,
$\Gamma:=\Gamma(x+1)>0$, $y(q):=\mathfrak F_q(x)>0$.

**(1) Regularity and an exact derivative.** $q\mapsto y(q)$ is real-analytic on $(0,1)$, and for
every $q\in(0,1)$

$$\boxed{\ \frac{d}{dq}\mathfrak F_q(x)\ =\ \frac{y-T(x)}{q\,\Phi_q'(y)}\ =\
\frac{\ln\Gamma(x+1)-\ln y}{(1-q)\,\Phi_q'(y)},\qquad
\Phi_q'(y)=(1-q)+\frac qy>0.\ }\tag{M}$$

**(2) Sign.** $\operatorname{sign}\frac{d}{dq}\mathfrak F_q(x)=\operatorname{sign}\bigl(\Gamma(x+1)-T(x)\bigr)$,
the same for all $q\in(0,1)$. Hence $q\mapsto\mathfrak F_q(x)$ is **strictly increasing** on
$(0,1)$ for $x\in(-1,1)\cup(3,\infty)$, **strictly decreasing** for $x\in(1,3)$, and **constant**
for $x\in\{1,3\}$ (values $1$ and $6$, Prop. 1.4).

**(3) Range; the sandwich is sharp.** $q\mapsto\mathfrak F_q(x)$ is a real-analytic strictly
monotone bijection of $(0,1)$ onto

$$\bigl(T(x),\Gamma(x+1)\bigr)\ \ \bigl(x\in(0,1)\cup(3,\infty)\bigr),\qquad
\bigl(\Gamma(x+1),T(x)\bigr)\ \ \bigl(x\in(1,3)\bigr),\qquad
\bigl(0,\Gamma(x+1)\bigr)\ \ \bigl(x\in(-1,0]\bigr),$$

the endpoints being exactly the limits of Prop. 1.5 (including its $(-1,0)$ caveat). In
particular the barriers of Prop. 1.3 are attained only in the limit but are otherwise sharp, and
for $x\notin\{1,3\}$ the single value $\mathfrak F_q(x)$ determines $q$.

*Proof.* **(1)** Put $\Psi(q,y):=(1-q)(y-T)+q(\ln y-\ln\Gamma)=\Phi_q(y)-G_q(x)$, real-analytic
on $(0,1)\times(0,\infty)$. Identity (E) says $\Psi(q,y(q))=0$, and for each fixed $q$ the map
$\Psi(q,\cdot)=\Phi_q(\cdot)-G_q(x)$ is a strictly increasing bijection onto $\mathbb R$ (Lemma
0.1), so $y(q)$ is its **unique** zero. Moreover

$$\partial_y\Psi(q,y)=(1-q)+\frac qy=\Phi_q'(y)>0\qquad\text{on }(0,1)\times(0,\infty),$$

so the analytic implicit function theorem applies at every $(q_0,y(q_0))$: it yields a
real-analytic $\hat y$ on a neighbourhood of $q_0$ with $\Psi(q,\hat y(q))\equiv0$ and $\hat
y(q_0)=y(q_0)$, and by the uniqueness of the zero, $\hat y=y$ there. Hence $y$ is real-analytic
on $(0,1)$ and, with $\partial_q\Psi=-(y-T)+(\ln y-\ln\Gamma)$,

$$\frac{dy}{dq}=-\frac{\partial_q\Psi}{\partial_y\Psi}
=\frac{(y-T)-(\ln y-\ln\Gamma)}{\Phi_q'(y)} .\tag{M$_0$}$$

The numerator collapses. Write $u:=y-T$, $v:=\ln y-\ln\Gamma$; identity (E) is exactly
$(1-q)u+qv=0$, i.e. $v=-\frac{1-q}qu$ and $u=-\frac q{1-q}v$. Substituting either way,

$$u-v=u+\frac{1-q}qu=\frac uq,\qquad\text{and}\qquad u-v=-\frac q{1-q}v-v=-\frac v{1-q},$$

which turns (M$_0$) into the two boxed forms of (M). They are exact identities, not asymptotics,
and (E) is used twice: once to define $y$, once to simplify the numerator.

**(2)** Since $q$, $1-q$ and $\Phi_q'(y)$ are all $>0$, (M) gives
$\operatorname{sign}\frac{dy}{dq}=\operatorname{sign}(y-T)=\operatorname{sign}(\ln\Gamma-\ln y)$
— the two agree because $(1-q)u=-qv$ forces $\operatorname{sign}u=-\operatorname{sign}v$ (which
*is* the weak half of Prop. 1.3). Now read off $\operatorname{sign}(y-T)$:

* $\Gamma>T$, i.e. $x\in(0,1)\cup(3,\infty)$ (Prop. 1.4): Prop. 1.3 gives $T<y<\Gamma$ strictly
  (equality would force $T=\Gamma$), so $y-T>0$ and $dy/dq>0$.
* $\Gamma<T$, i.e. $x\in(1,3)$: Prop. 1.3 gives $\Gamma<y<T$ strictly, so $y-T<0$, $dy/dq<0$.
* $\Gamma=T$, i.e. $x\in\{1,3\}$: then $y=T=\Gamma$ (Prop. 1.4), so $u=v=0$ and $dy/dq\equiv0$.
* $x\in(-1,0]$: here $T(x)\le0<y$, so $y-T>0$ and $dy/dq>0$. This is the $(-1,0]$ clause of
  Prop. 1.3, whose lower barrier is $0$ and not $T$; the conclusion still reads
  $\operatorname{sign}(\Gamma-T)=+1$ because $T\le0<\Gamma$ there, so the statement of (2) is
  uniform even though the reason is not. (Consistently, $x\in(-1,0]$ carries no rank-invariant
  point, Prop. 1.4.)

A derivative that is $>0$ (resp. $<0$) at **every** point of the interval $(0,1)$ makes $y$
strictly increasing (resp. strictly decreasing) on $(0,1)$; no uniform bound is needed.

**(3)** A continuous strictly monotone function on $(0,1)$ is a bijection onto the open interval
between its one-sided limits at the endpoints, which exist in $[-\infty,\infty]$ by monotonicity
and are computed in Prop. 1.5: $\lim_{q\to1^-}y=\Gamma(x+1)$ for every $x>-1$ by 1.5(1);
$\lim_{q\to0^+}y=T(x)$ for $x>0$ by 1.5(2), $\lim_{q\to0^+}\mathfrak F_q(0)=\lim_{q\to0^+}e_q=0=T(0)$,
and $\lim_{q\to0^+}y=0$ for $x\in(-1,0)$ by 1.5(3) — *not* $T(x)<0$, which is why the third
interval of (3) begins at $0$. Injectivity off $\{1,3\}$ is strict monotonicity. $\blacksquare$

**The one delicate point.** The numerator of (M$_0$) is *not* sign-definite in a free variable:
$h(y):=(y-T)-(\ln y-\ln\Gamma)$ is strictly convex on $(0,\infty)$ with its minimum at $y=1$ and
takes both signs there. Its sign is forced only because (E) pins $y$ — and once (E) is used the
numerator is literally $(y-T)/q$. So Prop. 1.6 is a corollary of identity (E) together with the
Prop. 1.3 sandwich (and Prop. 1.4 for the trichotomy of $\operatorname{sign}(\Gamma-T)$); it
imports nothing else — no asymptotics, no Lambert estimates, no convexity in $q$.

**Consistency check at $x=0$, independent of the above.** $\mathfrak
F_q(0)=e_q=W(\alpha)/\alpha$; writing $u=W(\alpha)$, so $\alpha=ue^u$, gives the closed form
$e_q=e^{-W(\alpha)}$. Since $W$ is increasing and $\alpha=(1-q)/q$ is decreasing in $q$, $e_q$
is strictly increasing in $q$, from $0$ ($q\to0^+$) through $\Omega=W(1)=0.5671\ldots$
($q=\tfrac12$) to $1$ ($q\to1^-$) — exactly case (2)/(3) at $x=0$, obtained without (M).

*(Prop. 1.6 answers the monotonicity half of Open Question 2, §9; joint convexity in $(q,x)$
remains open.)*

---

## 2. Why the order is two, and not one

**Lemma 2.1 (the inhomogeneity).** **[PROVED]** For $q\in(0,1)$, $x>0$, $n\ge1$: (1)
$g'=(1-q)+q/x>0$, $g''=-q/x^2<0$, $g'''=2q/x^3>0$, so $g=\Phi_q$ is $0$-convex, $1$-**concave**
and $2$-convex on all of $(0,\infty)$; (2) $g(n)\to\infty$, $\ \Delta
g(n)=(1-q)+q\ln(1+\frac1n)\to1-q\neq0$, and
$\Delta^2g(n)=q\ln\frac{n(n+2)}{(n+1)^2}=q\ln\bigl(1-\frac1{(n+1)^2}\bigr)\to0$ with
$|\Delta^2g(n)|\le\frac q{n(n+2)}\le\frac q{n^2}$; (3) hence $p=2$ is the **least** integer
$p\ge0$ with $\Delta^pg(n)\to0$, for every $q\in(0,1)$; at $q=1$ (where $g=\ln$) the least such
$p$ is $1$.

*Proof.* (1) is differentiation, and the sign of $g^{(p+1)}$ gives $p$-convexity by Definition
0.4. (2) $\Delta g(x)=(1-q)+q\ln\frac{x+1}x$ and $\Delta^2g(x)=q\ln\frac{x(x+2)}{(x+1)^2}$
directly; for the bound use $|\ln(1-t)|\le\frac t{1-t}$ at $t=(n+1)^{-2}$, giving
$|\Delta^2g(n)|\le\frac q{(n+1)^2-1}=\frac q{n(n+2)}$. (3) $p=0$ fails as $g\to\infty$; $p=1$
fails as $1-q\neq0$; $p=2$ holds. At $q=1$, $\Delta g(n)=\ln(1+1/n)\to0$. $\blacksquare$

**The mechanism in one line.** The classical Krull/Bohr–Mollerup hypothesis $\Delta g(n)\to0$
**fails for every $q<1$** and holds only at $q=1$, while $\Delta^2g(n)\to0$ holds for every $q$.
The deficiency $1-q$ is the linear part of the generator, and §4 turns it into a
*counterexample* to order-$1$ selection with admissible amplitude proportional to that same
$1-q$. (That "$\Delta g\to c\neq0$ forces $p=2$" is itself a known phenomenon: Remark G.3.)

**Lemma 2.2 (the closed-form solution).** **[PROVED]** On $(0,\infty)$: (1)
$f_q'(x)=(1-q)(x-\frac12)+q\psi(x)$; (2) $f_q''(x)=(1-q)+q\psi'(x)>0$: $f_q$ is **strictly
convex**; (3) $f_q'''(x)=q\psi''(x)<0$: $f_q$ is **$2$-concave on all of $(0,\infty)$**, in
accordance with the sign pattern of [MZ-tutorial] Theorem 1.6 — the reading "$g$ $2$-convex
$\Rightarrow f$ $2$-concave" is *consistent with* that theorem, not quoted from it, and nothing
below depends on it, $f_q'''<0$ being computed directly; (4)
$\delta(x):=-f_q'''(x)=-q\psi''(x)=2q\sum_{n\ge0}(x+n)^{-3}$ is positive, strictly decreasing,
$\to0$, with $\ q/x^2\le\delta(x)$ for $x>0$ and $\delta(x)\le q/(x-1)^2$ for $x>1$; (5) the
**exact** period decrement $f_q''(x)-f_q''(x+1)=q(\psi'(x)-\psi'(x+1))=q/x^2$.

*Proof.* (1)–(3): differentiate $f_q(x)=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)$ and use
$\psi'(x)=\sum_{n\ge0}(x+n)^{-2}>0$, $\psi''(x)=-2\sum_{n\ge0}(x+n)^{-3}<0$. (4) Each term
$(x+n)^{-3}$ is positive and strictly decreasing in $x$; since $t\mapsto t^{-3}$ decreases,
$\sum_{n\ge0}(x+n)^{-3}\ge\int_x^\infty t^{-3}dt=\frac1{2x^2}$ and, for $x>1$,
$\le\int_{x-1}^\infty t^{-3}dt=\frac1{2(x-1)^2}$. (5) $\psi'(x+1)=\psi'(x)-x^{-2}$, from
$\psi(x+1)=\psi(x)+1/x$. $\blacksquare$

---

## 3. Theorem F: the deformed Bohr–Mollerup theorem

### 3.1 The cited engine

**Theorem 3.1 (Marichal–Zenaïdi, uniqueness).** **[CITED]** *[MZ-tutorial], Theorem 1.4* (J.-L.
Marichal, N. Zenaïdi, *A generalization of Bohr–Mollerup's theorem for higher order convex
functions: a tutorial*, arXiv:2207.12694; published as *Aequationes Math.* **98** (2024)
455–481, doi:10.1007/s00010-023-00968-9; proofs in the same authors' book, *Developments in
Mathematics* **70**, Springer 2022, open access, arXiv:2009.14742). Verbatim:

> Let $p\ge0$ be an integer and let $g:\mathbb R_+\to\mathbb R$ have the property that the
> sequence $n\mapsto\Delta^pg(n)$ converges to zero. Suppose that $f:\mathbb R_+\to\mathbb R$
> is an eventually $p$-convex or eventually $p$-concave function satisfying $\Delta f=g$.
> Then $f$ is uniquely determined (up to an additive constant) by $g$ through
> $f(x)=f(1)+\lim_{n\to\infty}f^p_n[g](x)$, uniformly on bounded subsets, where
> $$f^p_n[g](x)=\sum_{k=1}^{n-1}g(k)-\sum_{k=0}^{n-1}g(x+k)+\sum_{j=1}^{p}\binom xj\Delta^{j-1}g(n).$$

Their $p=1$ case is Krull (1948/49) and, with $g=\ln$, Bohr–Mollerup and Gauss' limit; $p=0$ is
John (1939). **No regularity whatever is assumed of $f$.**

### 3.2 The theorem

**Theorem F (deformed Bohr–Mollerup).** **[PROVED, modulo the CITED Theorem 3.1]** Let
$q\in(0,1)$. Among all $\mathfrak F:(-1,\infty)\to(0,\infty)$ satisfying
$$\textbf{(R)}\quad\mathfrak F(x+1)=A_q\bigl(\mathfrak F(x),x+1\bigr)\ (x>-1),
\qquad\textbf{(N)}\quad\mathfrak F(0)=e_q,$$
there is **exactly one** for which $\Phi_q\circ\mathfrak F$ is eventually $2$-convex or
eventually $2$-concave, namely
$$\mathfrak F_q(x)=\Phi_q^{-1}\Bigl[(1-q)\tfrac{x(x+1)}2+q\ln\Gamma(x+1)\Bigr]
=\frac1\alpha W\bigl(\alpha\,\Gamma(x+1)e^{\alpha x(x+1)/2}\bigr),$$
and it is in fact globally $\Phi_q$-$2$-concave and globally $\Phi_q$-convex. Moreover the
**deformed Gauss limit** holds, uniformly on bounded subsets of $(0,\infty)$:
$$\Phi_q\bigl(\mathfrak F_q(x-1)\bigr)=f_q(x)=\lim_{n\to\infty}\Bigl[\sum_{k=1}^{n-1}\Phi_q(k)
-\sum_{k=0}^{n-1}\Phi_q(x+k)+x\Phi_q(n)+\tfrac{x(x-1)}2\bigl(\Phi_q(n+1)-\Phi_q(n)\bigr)\Bigr].$$
No continuity, measurability, monotonicity or growth hypothesis is imposed on $\mathfrak F$: the
selection axiom is (C$_2$) alone.

*Proof.* Let $\mathfrak F$ satisfy (R), (N) and put $f:=\Phi_q\circ\mathfrak F(\cdot-1)$, a
function $(0,\infty)\to\mathbb R$ (real-valued because $\Phi_q$ is onto $\mathbb R$). The
hypotheses of Theorem 3.1 with $p=2$, $g=\Phi_q$ hold line by line:

| Theorem 3.1 asks | here | reference |
|---|---|---|
| $g:\mathbb R_+\to\mathbb R$ | $g=\Phi_q$, finite on $(0,\infty)$ | Lemma 0.1 |
| $\Delta^pg(n)\to0$ with $p=2$ | $\Delta^2\Phi_q(n)=q\ln(1-(n+1)^{-2})\to0$, $|\cdot|\le q/n^2$ | Lemma 2.1(2) |
| $f:\mathbb R_+\to\mathbb R$ with $\Delta f=g$ | $\Delta f=\Phi_q$ | Lemma 1.1, from (R) |
| $f$ eventually $2$-convex **or** $2$-concave | this is the selection axiom (C$_2$) | hypothesis |
| a solution exists at all | $f_q$, with $\Delta f_q=\Phi_q$, $f_q(1)=0$ | Prop. 1.2(1) |
| the exhibited solution satisfies the axiom | $f_q'''=q\psi''<0$: globally $2$-concave | Lemma 2.2(3) |

Theorem 3.1 applies to **both** $f$ and $f_q$ and yields $f(x)=f(1)+\lim_nf^2_n[\Phi_q](x)$ and
$f_q(x)=f_q(1)+\lim_nf^2_n[\Phi_q](x)$; subtracting, $f-f_q\equiv f(1)-f_q(1)$, and (N) with
Prop. 1.2(1) gives $f(1)=0=f_q(1)$. So $f=f_q$ and, applying $\Phi_q^{-1}$, $\mathfrak
F=\mathfrak F_q$. Existence needs no appeal to [MZ-tutorial] Theorem 1.6: the closed form *is*
the solution and Lemma 2.2 verifies the axiom for it. The Gauss limit is the displayed formula
with $f=f_q$, $f_q(1)=0$, $\binom x1=x$, $\binom x2=\frac{x(x-1)}2$; global $\Phi_q$-convexity
is Lemma 2.2(2). $\blacksquare$

**Remark 3.2 (existence is a linear combination of two catalogued examples).** In the
Marichal–Zenaïdi book, $g=\ln x$ with $p=1$ (§10.1, $\Sigma g=\ln\Gamma$) and $g=2x$ with $p=2$
(§12.7, $\Sigma g=x^2-x$) are worked examples; $\Delta,\Sigma$ being linear, our $f_q$ is
literally their *linear* combination, coefficients $(1-q)/2$ and $q$ (summing to $(1+q)/2$, so
not a convex combination); the existence half of Theorem F is a one-line remark.

**Corollary 3.3 (the two endpoints).** **[PROVED]** At $q=1$ ($\Phi_1=\ln$, $A_1=$ product,
$e_1=1$) the recurrence is $\mathfrak F(x+1)=(x+1)\mathfrak F(x)$, $\mathfrak F(0)=1$, and Lemma
2.1(3) drops the least selecting order to $p=1$: Theorem 3.1 with $p=1$, $g=\ln$ is exactly
**Bohr–Mollerup**, and $\mathfrak F_1=\Gamma(\cdot+1)$. At $q=0$ ($\Phi_0=\mathrm{id}$, $A_0=+$,
$e_0=0$) it is $\mathfrak F(x+1)=\mathfrak F(x)+x+1$ with $\mathfrak F_0=T$. Theorem F
interpolates these, at the price of raising the order to $2$.

**Remark 3.4 (the $p=1$ limit converges — to the wrong function).** **[PROVED]** A reader who
reaches for Krull's classical theorem, or Gauss' limit, gets an answer; it is simply not an
answer to this question. Since $f^1_n[g](x)-f^2_n[g](x)=-\binom x2\Delta
g(n)\to-(1-q)\frac{x(x-1)}2$, Theorem F gives
$\lim_nf^1_n[\Phi_q](x)=f_q(x)-(1-q)\frac{x(x-1)}2=q\ln\Gamma(x)$: the limit exists, is
real-analytic, and is **not a solution of (K)**, because $\Delta(q\ln\Gamma)=q\ln x\neq\Phi_q$
for every $q<1$. No contradiction with Theorem 3.1, whose $p=1$ hypothesis fails here (Lemma
2.1(2)) — but a trap: the classical limit sees only the $\ln\Gamma$ half of the deformation and
discards the triangular half. This belongs in the abstract. *(Numerics: group 6.)*

---

## 4. Proposition G: order $1$ genuinely fails, with an explicit window

Could one select with plain $\Phi_q$-convexity, the literal transcription of Bohr–Mollerup?
**No**, and not subtly: there is an explicit one-parameter family of impostors, whose size is
exactly the deficiency $1-q$ of Lemma 2.1(2).

**Proposition G (the convex impostor).** **[PROVED]** Let $q\in(0,1)$,
$$0<\varepsilon<\frac{1-q}{4\pi^2},\quad p_\varepsilon(x):=\varepsilon(\cos2\pi x-1),\quad
\mathfrak F_\varepsilon:=\Phi_q^{-1}\bigl[f_q(\cdot+1)+p_\varepsilon(\cdot+1)\bigr]\ \text{on }(-1,\infty).$$
Then: (1) $\mathfrak F_\varepsilon$ satisfies **(R)** and **(N)**; (2) $\mathfrak
F_\varepsilon(n)=\mathfrak F_q(n)=\operatorname{Fold}_{A_q}(1,\dots,n)$ for every integer
$n\ge0$ — the discrete data cannot see the difference; (3) $\Phi_q\circ\mathfrak F_\varepsilon$
is **strictly convex on all of $(-1,\infty)$**, i.e. axiom (C$_1$) holds, a fortiori
(C$_1^{\mathrm{ev}}$); (4) it is strictly increasing on $[1,\infty)$, so axiom (C$_0$) holds
too; (5) yet $\mathfrak F_\varepsilon\neq\mathfrak F_q$, since
$p_\varepsilon(\frac32)=-2\varepsilon$; (6) and, as Theorem F requires, $\Phi_q\circ\mathfrak
F_\varepsilon$ is neither eventually $2$-convex nor eventually $2$-concave: its third derivative
changes sign in every $[T,T+1]$ with $T>1+\sqrt{q/(8\pi^3\varepsilon)}$.

*Proof.* Write $F:=f_q+p_\varepsilon$, so $\mathfrak F_\varepsilon=\Phi_q^{-1}(F(\cdot+1))$. (1)
$p_\varepsilon$ is $1$-periodic, so $\Delta F=\Delta f_q=\Phi_q$, and
$F(1)=f_q(1)+\varepsilon(\cos2\pi-1)=0$; Lemma 1.1 gives (R), (N). (2) $p_\varepsilon$ vanishes
at every integer, so $F(n+1)=f_q(n+1)$; apply $\Phi_q^{-1}$ and Prop. 1.2(2). (Indeed *every*
$1$-periodic $p$ with $p(1)=0$ leaves the integer data intact — the exact analogue of the wobble
of `wobble_selection.md` §0.) (3) $F''(x)=(1-q)+q\psi'(x)-4\pi^2\varepsilon\cos2\pi
x>(1-q)-4\pi^2\varepsilon>0$ by $\psi'>0$ (Lemma 2.2(2)). (4)
$F'(x)=(1-q)(x-\frac12)+q\psi(x)-2\pi\varepsilon\sin2\pi x$, and for $x\ge2$,
$(1-q)(x-\frac12)\ge\frac32(1-q)$, $q\psi(x)\ge q\psi(2)>0$,
$2\pi\varepsilon<\frac{1-q}{2\pi}<\frac32(1-q)$, so $F'>0$ on $[2,\infty)$. (5)
$p_\varepsilon(\frac32)=-2\varepsilon\neq0$ and $\Phi_q^{-1}$ is injective. (6)
$F'''(x)=-\delta(x)+8\pi^3\varepsilon\sin2\pi x$ with $0<\delta(x)\le q/(x-1)^2$ (Lemma 2.2(4));
if $T>1+\sqrt{q/(8\pi^3\varepsilon)}$ then $\delta(T)<8\pi^3\varepsilon$. Now $[T,T+1]$ is a
full period of $\sin2\pi x$, so it contains points $x_\pm$ with $\sin2\pi x_\pm=\pm1$, and
$\delta$ is decreasing (Lemma 2.2(4)), whence
$F'''(x_+)\ge-\delta(T)+8\pi^3\varepsilon>0>-\delta(x_-)-8\pi^3\varepsilon=F'''(x_-)$. A
function whose third derivative changes sign in every unit interval beyond a point is $2$-convex
on no such interval and $2$-concave on none. $\blacksquare$

**Corollary G.1 (what fails, precisely).** **[PROVED]** For every $q\in(0,1)$ the literal
Bohr–Mollerup analogue — *"$\mathfrak F_q$ is the unique $\Phi_q$-convex solution of (R),(N)"* —
is **false**, with a continuum of counterexamples $\{\mathfrak
F_\varepsilon\}_{0<\varepsilon<(1-q)/4\pi^2}$; order $0$ fails as well by G(4); hence, order $2$
succeeding (Theorem F), **$p=2$ is the least selecting order** — a statement about the object,
not about the method.

**Remark G.2 (the window is the deformation).** The amplitude $\varepsilon<(1-q)/4\pi^2$ is
proportional to $1-q$ and closes as $q\to1^-$, where $f_1''=\psi'$ decays to $0$: at $q=1$ every
nonzero periodic perturbation destroys convexity somewhere and the classical theorem returns.
That same $1-q$ is the limit of $\Delta g(n)$ (Lemma 2.1(2)): the failure of the hypothesis and
the failure of the conclusion are quantitatively the *same* failure. The window is *sufficient*,
not necessary; $4\pi^2$ is optimal for the profile $\cos2\pi x$ only; and its endpoint is
admissible, since $\varepsilon=(1-q)/4\pi^2$ still gives $F''=(1-q)(1-\cos2\pi x)+q\psi'>0$, so
the exact admissible set for this profile is $\bigl(0,(1-q)/4\pi^2\bigr]$. What is sharp is Cor.
G.1. *(Numerics: group 7; at $q=0.4$, $\varepsilon=(1-q)/8\pi^2$, $\min_{(0,100)}F''=0.304$.)*

**Remark G.3 (prior art: the phenomenon is precedented, the witness is not).** **[CITED]** "Order $1$ does not
select, an order-$2$ condition does" is **not** new here. For Jackson's $\Gamma_q$ with base
$q>1$, Moak [moak1980] (*The $q$-gamma function for $q>1$*, Aequationes Math. **20** (1980)
278–285, doi:10.1007/BF02190519), Theorems 1 and 2, characterized $\Gamma_q$ by the recurrence,
$f(1)=1$ and either $D^3\ln f\le0$ or $D^2\ln f\ge\ln q$ — conditions strictly stronger than the
log-convexity that suffices for $0<q<1$ (Askey);
Marichal–Zenaïdi read this as their $p=2$ theorem (book, Remark 10.3), noting $\Delta
g_q(x)\to\ln q\neq0$ — structurally our $\Delta\Phi_q(n)\to1-q\neq0$. Rassias–Trif (J. Math.
Anal. Appl. **331** (2007) 1440–1451) is the $p=2$ multiplicative case for Barnes' $G$.
**Caveat, from `research/prior_art_round2.md` and `literature/citation_verification.md` §3:** the
Moak content above is quoted from El-Guindy–Mansour, arXiv:1309.4585, p. 2, which cites Moak by
theorem number — the full text was *not* retrieved and should still be checked at source before
submission;
only the Marichal–Zenaïdi Remark 10.3 half is verbatim there. Proposition G therefore adds not
the phenomenon but: a new family exhibiting it, an *explicit* $1$-periodic convex impostor with
the window $\varepsilon<(1-q)/4\pi^2$, the failure of $p=0$, and $p=2$ as the least selecting
order. Note also that our $q$ is a *deformation* parameter, unrelated to the *base* $q$ of
Jackson's $\Gamma_q$ (for which $\deg g_q=0$ when $0<q<1$, so Askey's analogue is Krull's $p=1$
case); the clash of letters must be flagged in the paper.

---

## 5. Proposition H: a self-contained proof, and what a bounded interval can and cannot do

In the smooth category the citation of §3.1 can be dropped: the proof below is elementary,
quantitative, and says *which* half of the dichotomy occurs.

**Lemma 5.1 (the defect is periodic).** **[PROVED]** Let $k\in\{0,1,\dots,\infty\}$ and let
$f\in C^k((0,\infty))$ satisfy $\Delta f=\Phi_q$. Then $p:=f-f_q$ is $1$-periodic on
$(0,\infty)$ and extends uniquely to a $1$-periodic $p\in C^k(\mathbb R)$, with every $p^{(j)}$,
$j\le k$, again $1$-periodic; and $f(1)=0$ gives $p(1)=0$.

*Proof.* $\Delta p=\Phi_q-\Phi_q=0$ (Prop. 1.2(1)), i.e. $p(x+1)=p(x)$ for $x>0$. Put
$p(x):=p(x+n)$ for $x\le0$ and any integer $n$ with $x+n>0$: independent of $n$ by periodicity,
and near each point a translate of $p|_{(0,\infty)}$, hence $C^k$. Differentiating $p(x+1)=p(x)$
gives the periodicity of $p^{(j)}$; and $p(1)=f(1)-f_q(1)=0$. $\blacksquare$

**Proposition H (self-contained uniqueness in $C^3$).** **[PROVED — no citation used]** Let
$q\in(0,1)$ and let $f\in C^3((0,\infty))$ satisfy $\Delta f=\Phi_q$ and $f(1)=0$. Put
$p:=f-f_q$ and $\delta:=-q\psi''>0$ (Lemma 2.2(4)). Then: **(a)** $f$ is $2$-convex on **no**
interval $J\subseteq(0,\infty)$ with $|J|>1$; **(b)** if $f$ is $2$-concave on some
$[T,T+1]\subset(1,\infty)$ then $\operatorname{osc}_{\mathbb R}p'':=\sup_{\mathbb
R}p''-\inf_{\mathbb R}p''\le\delta(T)\le q/(T-1)^2$; **(c)** if $f$ is eventually $2$-convex
**or** eventually $2$-concave then $f=f_q$, equivalently $\mathfrak F=\Phi_q^{-1}(f(\cdot+1))$
equals $\mathfrak F_q$.

*Proof.* By Lemma 5.1, $p\in C^3(\mathbb R)$ is $1$-periodic with $p(1)=0$, and
$p'''=f'''-f_q'''=f'''+\delta$ on $(0,\infty)$. For $C^3$ functions, $2$-convex on an interval
means $f'''\ge0$ there, $2$-concave means $f'''\le0$ (Definition 0.4).

**(a)** Suppose $f'''\ge0$ on $J$, $|J|>1$. Pick $[c,c+1]\subseteq J$. Then
$p'''=f'''+\delta\ge\delta>0$ on $[c,c+1]$, so $p''(c+1)-p''(c)=\int_c^{c+1}p'''>0$; but $p''$
is $1$-periodic (Lemma 5.1), so $p''(c+1)=p''(c)$ — a contradiction.

**(b)** Assume $f'''\le0$ on $[T,T+1]$, $T>1$. Then $p'''\le\delta\le\delta(T)=:d$ there,
$\delta$ being decreasing (Lemma 2.2(4)), and periodicity of $p''$ gives
$\int_T^{T+1}p'''=p''(T+1)-p''(T)=0$. For $T\le x\le y\le T+1$,
$$p''(y)-p''(x)=\int_x^yp'''\le d\,(y-x)\le d,$$
and, splitting the vanishing integral as $\int_T^x+\int_x^y+\int_y^{T+1}=0$,
$$p''(x)-p''(y)=-\int_x^yp'''=\int_T^xp'''+\int_y^{T+1}p'''\le d\bigl[(x-T)+(T+1-y)\bigr]\le d.$$
So $|p''(y)-p''(x)|\le d$ on $[T,T+1]$, an interval of full period; since $p''$ is $1$-periodic,
every real is congruent mod $1$ to a point of $[T,T+1]$, whence $\operatorname{osc}_{\mathbb
R}p''\le d=\delta(T)\le q/(T-1)^2$ by Lemma 2.2(4).

**(c)** *Eventual $2$-convexity is impossible:* it means $2$-convexity on some $[B,\infty)$, an
interval of infinite length, which (a) excludes outright. So the hypothesis forces the second
branch, $f$ $2$-concave on some $[B,\infty)$; enlarging $B$, assume $B>1$. *From eventual
$2$-concavity to the identity:* for every $T\ge B$ we have $[T,T+1]\subseteq [B,\infty)$, so (b)
gives $\operatorname{osc}_{\mathbb R}p''\le q/(T-1)^2$. The left side does not depend on $T$;
letting $T\to\infty$ gives $\operatorname{osc}_{\mathbb R}p''=0$, i.e. $p''\equiv c$. Since $p'$
is $1$-periodic and $C^1$, $c=\int_0^1p''=p'(1)-p'(0)=0$. Hence $p''\equiv0$ on $\mathbb R$, so
$p(x)=ax+b$; a $1$-periodic affine function has $a=0$; so $p$ is constant, and the constant is
$p(1)=0$. Thus $p\equiv0$ and $f=f_q$; apply $\Phi_q^{-1}$ (Lemma 1.1) for the statement about
$\mathfrak F$. $\blacksquare$

**Remark H.1 (division of labour; only one half of the dichotomy occurs).** Combining Lemma 1.1
with H(c): *if $\mathfrak F\in C^3$ satisfies (R), (N), (C$_2$) then $\mathfrak F=\mathfrak
F_q$* — with no appeal to Theorem 3.1. Theorem 3.1 buys the same conclusion **with no regularity
at all**, which Proposition H cannot; Proposition H buys the quantitative statement (b) and the
following, which Theorem 3.1 does not: by H(a), *no* $C^3$ solution of (K) is eventually
$2$-convex, so the disjunction in Theorem F is not a genuine alternative here — the selected
solution is globally $2$-**concave** (Lemma 2.2(3)), and (C$_2$) may be replaced by (S).

**Proposition H.3 ($C^2$ refinement, with the exact constant).** **[PROVED]** Proposition H
holds verbatim for $f\in C^2((0,\infty))$, with $2$-convexity read as "$f''$ nondecreasing"
(Definition 0.4), and in the sharper form: **(a$'$)** $f''$ is nondecreasing on no interval of
length $\ge1$ (closed intervals of length exactly $1$ included); **(b$'$)** if $f''$ is
nonincreasing on $[T,T+1]\subset(0,\infty)$ then $\operatorname{osc}_{\mathbb R}p''\le q/T^2$,
the constant being the *exact* period decrement $f_q''(T)-f_q''(T+1)$ of Lemma 2.2(5);
**(c$'$)** eventual $2$-convexity or $2$-concavity forces $f=f_q$.

*Proof.* (a$'$) $p''=f''-f_q''$ with $f_q''$ **strictly** decreasing (Lemma 2.2(3),(5)), so
$f''$ nondecreasing on $[c,c+1]$ makes $p''$ strictly increasing there, whence
$p''(c)<p''(c+1)=p''(c)$, absurd. (b$'$) For $T\le x\le y\le T+1$, $f''(y)\le f''(x)$ and
$f_q''$ decreasing give $p''(y)-p''(x)\le f_q''(x)-f_q''(y)\le f_q''(T)-f_q''(T+1)=q/T^2$; and,
using $p''(T)=p''(T+1)$ and $f_q''(y)\le f_q''(x)$,
$p''(x)-p''(y)=[p''(x)-p''(T)]+[p''(T+1)-p''(y)]\le[f_q''(T)-f_q''(x)]+[f_q''(y)-f_q''(T+1)]\le
q/T^2$. Periodicity extends $\operatorname{osc}_{[T,T+1]}p''\le q/T^2$ to $\mathbb R$. (c$'$) As
in H(c): (a$'$) kills the convex branch; in the concave branch let $T\to\infty$ in (b$'$), then
$p''\equiv c$, $\int_0^1p''=0$ forces $c=0$, and $p$ affine $+$ periodic $+$ $p(1)=0$ gives
$p\equiv0$. $\blacksquare$

**Proposition H.4 (sharpness: one bounded interval never suffices).** **[PROVED]** Let
$q\in(0,1)$, $T>0$, $\varepsilon_T:=q/\bigl(8\pi^3(T+1)^2\bigr)$ and
$f:=f_q+\varepsilon_T(\cos2\pi x-1)$. Then $f\in C^\infty$ solves (K), $f\neq f_q$, and $f$ is
$2$-**concave on $[T,T+1]$**, with $\operatorname{osc}_{\mathbb R}p''=8\pi^2\varepsilon_T
=q/\bigl(\pi(T+1)^2\bigr)$. Consequently (i) the axiom (C$_2^{[T]}$) does **not** select
$\mathfrak F_q$, for any $T$; and (ii) the bound of H(b), H.3(b$'$) cannot be replaced by
anything smaller than $q/\pi(T+1)^2$, so it is sharp up to the factor $\pi(T+1)^2/T^2\to\pi$.

*Proof.* $p=\varepsilon_T(\cos2\pi x-1)$ is $1$-periodic with $p(1)=0$, so $\Delta f=\Phi_q$ and
$f(1)=0$ (as in Prop. G(1)), and $f\neq f_q$ since $p(\frac32)=-2\varepsilon_T\neq0$. On
$[T,T+1]$, using $\delta(x)\ge q/x^2\ge q/(T+1)^2$ (Lemma 2.2(4)),
$f'''(x)=-\delta(x)+8\pi^3\varepsilon_T\sin2\pi x\le-q/(T+1)^2+8\pi^3\varepsilon_T=0$. Finally
$p''=-4\pi^2\varepsilon_T\cos2\pi x$ has range $[-4\pi^2\varepsilon_T,4\pi^2\varepsilon_T]$.
$\blacksquare$

**Remark H.5.** At rank $2$ (`wobble_selection.md` Thm A) the particular solution is
$\Phi$-**affine**, so its second derivative vanishes and one bounded interval of length $>1$
suffices. Here $f_q''$ strictly decreases at the exact rate $q/T^2$ per period (Lemma 2.2(5)),
and Prop. H.4 shows that this rate defeats any single bounded window: the passage to $+\infty$
is **essential, not an artefact.**

---

## 6. A deformed Stirling formula, with an explicit error bound

**Theorem S (deformed Stirling).** **[PROVED]** Let $q\in(0,1)$, $\kappa=q/(1-q)$,
$$\mathfrak S_q(x):=\frac{x(x+1)}2+\kappa\Bigl[\bigl(x-\tfrac32\bigr)\ln x-x+\tfrac12\ln(8\pi)\Bigr],
\qquad R(x):=\mathfrak F_q(x)-\mathfrak S_q(x),$$
and let $\mu(x):=\ln\Gamma(x+1)-(x+\frac12)\ln x+x-\frac12\ln(2\pi)$ be Binet's remainder, so
$0<\mu(x)<\frac1{12x}$ for $x>0$. Then: (1) **(exact)**
$R(x)=\kappa\bigl[\mu(x)-\ln\frac{2\mathfrak F_q(x)}{x^2}\bigr]$ for all $x>0$; (2) **(explicit
two-sided bound)** for all $x\ge3$,
$$-\kappa\,\frac{1+2\kappa\ln x}{x}\ \le\ R(x)\ \le\ -\kappa\Bigl(\frac{11}{12x}-\frac1{2x^2}\Bigr)\ <\ 0,$$
so $|R(x)|\le\kappa(1+2\kappa\ln x)/x=O_q(\ln x/x)$ and the approximation always *overshoots*;
(3) **(asymptotics)** $R(x)=-\frac{2\kappa^2\ln x}x-\frac{\kappa(\frac{11}{12}-2\kappa)}x
+O_q\bigl(\frac{\ln^2x}{x^2}\bigr)$; (4) **(non-uniformity in $q$)** every constant carries a
factor $\kappa$ or $\kappa^2$ and $\kappa\to\infty$ as $q\to1^-$: this expansion and classical
Stirling are different regimes glued at the endpoint, and nothing here is uniform in $q$ up to
$q=1$.

*Proof.* Write $y=\mathfrak F_q(x)$ and $L(x):=\ln\frac{2y}{x^2}=\ln y-2\ln x+\ln2$. (1)
$\Phi_q(y)=G_q(x)$ means $(1-q)y=G_q(x)-q\ln y$, i.e. $y=T(x)+\kappa[\ln\Gamma(x+1)-\ln y]$.
Insert Binet in the form $\ln\Gamma(x+1)=(x+\frac12)\ln x-x+\frac12\ln(2\pi)+\mu(x)$ (from
$\ln\Gamma(x+1)=\ln x+\ln\Gamma(x)$ and the standard Binet expansion) together with $\ln y=2\ln
x-\ln2+L(x)$, and use $\frac12\ln(2\pi)+\ln2=\frac12\ln(8\pi)$: $\ln\Gamma(x+1)-\ln
y=(x-\frac32)\ln x-x+\frac12\ln(8\pi)+\mu(x)-L(x)$, whence $y=\mathfrak S_q(x)+\kappa[\mu-L]$.
(2) Let $x\ge3$. By Prop. 1.4, $\Gamma(x+1)>T(x)$ there, so Prop. 1.3 gives $y\ge T(x)>x^2/2$;
thus $u:=\frac{2y}{x^2}-1\ge\frac1x>0$ and $L=\ln(1+u)$. *Upper bound:*
$L\ge\ln(1+\frac1x)\ge\frac1x-\frac1{2x^2}$ and $\mu<\frac1{12x}$, so
$R=\kappa(\mu-L)\le\kappa(\frac1{12x}-\frac1x+\frac1{2x^2})=-\kappa(\frac{11}{12x}-\frac1{2x^2})<0$
for $x\ge3$. *Lower bound:* from the exact relation with $\ln y\ge\ln T(x)\ge2\ln x-\ln2$ and
$\mu<\frac1{12x}$,
$$y-\frac{x^2}2=\frac x2+\kappa\bigl[\ln\Gamma(x+1)-\ln y\bigr]
\le\frac x2+\kappa\Bigl[\bigl(x-\tfrac32\bigr)\ln x-x+\tfrac12\ln(8\pi)+\tfrac1{12x}\Bigr]
\le\frac x2+\kappa x\ln x,$$
the last step because $-\frac32\ln x-x+\frac12\ln(8\pi)+\frac1{12x}<0$ for $x\ge3$. Dividing by
$x^2/2$ gives $u\le\frac1x+\frac{2\kappa\ln x}x$, and since $\mu>0$, $L\le u$, we get
$R=\kappa(\mu-L)\ge-\kappa u\ge-\kappa\frac{1+2\kappa\ln x}x$. (3) Resubstituting $\mu-L=O(\ln
x/x)$ into that chain turns it into the identity $u=\frac{1-2\kappa}x+\frac{2\kappa\ln
x}x+O(\frac{\ln x}{x^2})$; then $L=u+O(u^2)=u+O(\frac{\ln^2x}{x^2})$ and
$\mu(x)=\frac1{12x}+O(x^{-3})$, so $R=\kappa[\mu-L]$ is as claimed. $\blacksquare$

*Numerics (groups 9 and 13).* At $q=\frac14$ ($\kappa=\frac13$),
$R=-3.39\cdot10^{-2},-6.21\cdot10^{-3},-8.84\cdot10^{-4},-1.142\cdot10^{-4}$ at
$x=20,200,2000,20000$, against $-3.75\cdot10^{-2},-6.30\cdot10^{-3},-8.86\cdot10^{-4},
-1.142\cdot10^{-4}$ from (3); bound (2) holds there and at $q=\frac12,\frac9{10}$.

---

## 7. Two fork lemmas, and the infinite fold

Above the additive strip the ladder forks: the *transported field product*
$B_q(a,b):=\Phi_q^{-1}(\Phi_q(a)\Phi_q(b))$ (checkpoint §30) and the *scalar action*
$M_q(a,b)=\Phi_q^{-1}(b\,\Phi_q(a))$ (`paper/NOTATION.md`) are two candidates for rank $2+q$,
both defined on all of $(0,\infty)^2$ since $\Phi_q$ is onto $\mathbb R$. They are pointwise
almost disjoint, and only one of them can even be associative.

**Proposition 7.1 (Fork Lemma 1: $B_q$ versus $M_q$).** **[PROVED]** Let $q\in(0,1)$. For
$a,b>0$,
$$B_q(a,b)=M_q(a,b)\iff\Phi_q(a)\bigl(\Phi_q(b)-b\bigr)=0\iff\Phi_q(a)=0\iff a=e_q .$$
So the agreement set is exactly $\{e_q\}\times(0,\infty)$, where both take the value $e_q$; for
every $a\neq e_q$ and **every** $b>0$ — $b=1$ included — $B_q(a,b)\neq M_q(a,b)$. And $B_q\equiv
M_q$ on $(0,\infty)^2$ if and only if $q=0$.

*Proof.* $\Phi_q$ is injective, so $B_q(a,b)=M_q(a,b)\iff\Phi_q(a)\Phi_q(b)=b\Phi_q(a)
\iff\Phi_q(a)(\Phi_q(b)-b)=0$. Now $\Phi_q(b)=b$ reads $(1-q)b+q\ln b=b$, i.e. $q(\ln b-b)=0$,
i.e. $\ln b=b$ since $q>0$ — and $\ln b<b$ for every $b>0$, because $b-\ln b$ attains its
minimum $1>0$ at $b=1$. So the second factor never vanishes and equality forces $\Phi_q(a)=0$,
i.e. $a=e_q$ (Lemma 0.1); conversely at $a=e_q$ both sides are $\Phi_q^{-1}(0)=e_q$ for every
$b$. For $q=0$, $\Phi_0=\mathrm{id}$ and $B_0(a,b)=ab=M_0(a,b)$; for $q>0$ they differ, e.g. at
$a=1$. $\blacksquare$

**Proposition 7.2 (Fork Lemma 2: $M^\Phi$ is associative only in the degenerate case).**
**[PROVED]** Let $\Phi:(0,\infty)\to I$ be a generator (a continuous strictly monotone bijection
onto an open interval) such that $M^\Phi(a,b):=\Phi^{-1}(b\,\Phi(a))$ is defined for all
$a,b>0$, i.e. $b\,\Phi(a)\in I$ throughout. Then $M^\Phi$ is associative on $(0,\infty)^3$
**iff** $\Phi=k\cdot\mathrm{id}$ for some $k\neq0$, in which case $M^\Phi(a,b)=ab$ is ordinary
multiplication.

*Proof.* ($\Rightarrow$) $\Phi(M^\Phi(M^\Phi(a,b),c))=c\,\Phi(M^\Phi(a,b))=cb\,\Phi(a)$ and
$\Phi(M^\Phi(a,M^\Phi(b,c)))=M^\Phi(b,c)\Phi(a)=\Phi^{-1}(c\Phi(b))\,\Phi(a)$, so associativity
reads $cb\,\Phi(a)=\Phi^{-1}(c\Phi(b))\,\Phi(a)$ for all $a,b,c>0$. An injective $\Phi$ vanishes
at most once, so some $a$ has $\Phi(a)\neq0$; dividing, $\Phi(bc)=c\,\Phi(b)$ for all $b,c>0$,
and $b=1$ gives $\Phi(c)=c\,\Phi(1)$, i.e. $\Phi=k\,\mathrm{id}$ with $k=\Phi(1)\neq0$.
($\Leftarrow$) $M^\Phi(a,b)=(b\,ka)/k=ab$. $\blacksquare$

**Corollary 7.3 (where the ladder forks).** **[PROVED]** One step *down*,
$A^\Phi(a,b)=\Phi^{-1}(\Phi(a)+\Phi(b))$ is associative and commutative for every generator onto
$I=\mathbb R$ (Lemma 0.1), and for general $I$ under the same everywhere-defined proviso Prop.
7.2 imposes on $M^\Phi$ ($\Phi(a)+\Phi(b)\in I$ throughout). One step *up*, $M^\Phi$ is
associative for **no** generator except $k\cdot\mathrm{id}$, so $M_q$ is non-associative for
every $q\in(0,1)$; `theorems/no_go.md` has no such statement.

**Proposition 7.4 (the infinite fold — generic transport).** **[PROVED; generic]** Let
$(a_n)_{n\ge1}\subset(0,\infty)$ and $F_N:=\operatorname{Fold}_{A_q}(a_1,\dots,a_N)$. Then $F_N$
converges in $(0,\infty)$ **iff** $\sum_n\Phi_q(a_n)$ converges in $\mathbb R$, and then
$\lim_NF_N=\Phi_q^{-1}(\sum_n\Phi_q(a_n))$; a necessary condition is $\Phi_q(a_n)\to0$, i.e.
$a_n\to e_q$. The term test for an infinite $A_q$-fold is convergence of the terms **to the
moving identity**, not to $0$ or $1$.

*Proof.* $\Phi_q(F_N)=\sum_{n\le N}\Phi_q(a_n)$ (Lemma 0.1) and $\Phi_q$ is a homeomorphism
$(0,\infty)\to\mathbb R$; transport the convergence and the classical term test. $\blacksquare$

**This has no content beyond a change of variables** and is included only because it explains
the numerology of checkpoint §68–§69: $e_q=W(\alpha)/\alpha$ moves from $0$ (as $q\to0^+$)
through $\Omega=W(1)=0.567143\ldots$ (at $q=\frac12$) to $1$ (as $q\to1^-$); the same holds for
every generator, with $e_q$ replaced by $\Phi^{-1}(0)$. ---

**Remark 7.5 (the associative candidate is not the successor).** *[PROVED]* Of the two
rank-$(2+q)$ candidates, $B_q(a,b)=\Phi_q^{-1}(\Phi_q(a)\Phi_q(b))$ *is* associative (it is
multiplication on $\Phi_q(0,\infty)$ transported by a bijection), but it fails the rank
recurrence: $B_q(a,b+1)=A_q(a,B_q(a,b))$ reads $\Phi_q(a)\Phi_q(b+1)=\Phi_q(a)(1+\Phi_q(b))$,
i.e. $\Delta\Phi_q\equiv1$, which holds only for $q=0$ ($\Delta\Phi_q(b)=(1-q)+q\ln(1+1/b)$).
The operation with the right recurrence, $M_q$ (Lean `Hyperops.M_succ`), is not associative
by Prop. 7.2. So "nothing associative above $A_q$" is false; the correct statement is that
associativity and the rank recurrence part company one rank above $A_q$. *(Added 2026-08-26
for paper-2 §6, after the referee caught the false sentence.)*

**Remark 7.6 (no fold-series converges: the naive deformed exponential and zeta diverge
everywhere).** **[PROVED]** Let $q\in(0,1)$ and $(t_n)_{n\ge1}\subset(0,\infty)$, and let
$F_N:=\operatorname{Fold}_{A_q}(t_1,\dots,t_N)$.

**(a) The term test bites.** By Prop. 7.4, $F_N$ converges in $(0,\infty)$ **iff**
$\sum_n\Phi_q(t_n)$ converges in $\mathbb R$, which forces $\Phi_q(t_n)\to0$, i.e. $t_n\to e_q$.
Since $e_q\in(0,1)$ is an *interior* point, this is **incompatible with the classical term
test**: if $t_n\to0$ then $\Phi_q(t_n)\to-\infty$, so $\Phi_q(F_N)\to-\infty$ and $F_N\to0$; if
$t_n\to L\in(0,\infty)$ with $L\neq e_q$ then $\Phi_q(t_n)\to\Phi_q(L)\neq0$ and $F_N\to0$ or
$\infty$ according to the sign; if $t_n\to\infty$ then $F_N\to\infty$. A convergent infinite
$A_q$-fold must therefore have the shape $t_n=e_q(1+\varepsilon_n)$ with $\varepsilon_n\to0$: it
is a series *about the moving identity*, not about $0$. Since
$\Phi_q\bigl(e_q(1+\varepsilon)\bigr)=\bigl((1-q)e_q+q\bigr)\varepsilon+O(\varepsilon^2)$ with
$(1-q)e_q+q=e_q\Phi_q'(e_q)>0$, convergence of the fold is equivalent to convergence of
$\sum_n\varepsilon_n$ **whenever $\sum_n\varepsilon_n^2<\infty$** (in particular whenever
$\varepsilon_n=O(n^{-1/2-\delta})$); without that proviso only the convergence of
$\sum_n\Phi_q(t_n)$ itself is asserted.

**(b) $\mathfrak F_q(n)$ is quadratic, not factorial.** For $n\ge1$, $\mathfrak F_q(n)\ge1$, so
(E) at $x=n$ gives $(1-q)(\mathfrak F_q(n)-T(n))=q\bigl(\ln n!-\ln\mathfrak F_q(n)\bigr)\le q\ln n!$,
while Prop. 1.3 gives $\mathfrak F_q(n)\ge T(n)$ for $n\ge3$. The threshold is $3$ **for every
$q\in(0,1)$ at once** — no $n_0(q)$ is needed — because it is decided by $\Gamma$ and $T$ alone:
$\Gamma(n+1)\ge T(n)$ holds exactly for $n\ge3$ among the integers, with $\Gamma(4)=6=T(3)$ and
$\Gamma(n+1)>T(n)$ for $n\ge4$ (Prop. 1.4: $\Gamma(\cdot+1)>T$ on $(3,\infty)$), so the lower
barrier of the sandwich is $T(n)$ there. It is also sharp: $n=2$ is the unique integer failure,
$\Gamma(3)=2<3=T(2)$ forcing $\mathfrak F_q(2)<T(2)$ for every $q$ (the sandwich reverses on
$(1,3)$), while $n=1$ gives $\mathfrak F_q(1)=T(1)=1$. Hence

$$\frac{n(n+1)}2\ \le\ \mathfrak F_q(n)\ \le\ \frac{n(n+1)}2+\kappa\ln n!\qquad(n\ge3),
\qquad\text{so}\qquad \mathfrak F_q(n)^{1/n}\longrightarrow1 ,\tag{7.6.1}$$

the last step because $n^2/2\le\mathfrak F_q(n)\le n^2$ for all large $n$ ($\kappa\ln
n!\le\kappa n\ln n$). Thus $\ln\mathfrak F_q(n)=2\ln n+O(1)$ for every fixed $q\in(0,1)$: the
deformation destroys factorial growth outright, and the $q\to1^-$ degeneration of Prop. 1.5 is
**not** uniform in $x$.

**(c) The naive deformed exponential (Open Q1) diverges for every $x$.** Take
$t_n:=x^n/\mathfrak F_q(n)$, $x>0$ (for $x\le0$ the terms leave $(0,\infty)$ and the fold is
undefined). By (7.6.1), $\ln t_n=n\ln x-2\ln n+O(1)$, which tends to $+\infty$ if $x>1$ and to
$-\infty$ if $0<x\le1$ (at $x=1$, $t_n\asymp2/n^2\to0$). In neither case does $t_n\to e_q$, so
$\sum_n\Phi_q(t_n)$ diverges and the fold diverges — to $\infty$ for $x>1$, to $0$ for
$0<x\le1$ — **for every $x>0$ and every $q\in(0,1)$**. There is no radius of convergence to
compute: the set of convergence is empty.

**(d) The same for any fold-based zeta.** With $t_n:=n^{-s}$ one has $t_n\to0$ ($s>0$),
$t_n\equiv1\neq e_q$ ($s=0$), $t_n\to\infty$ ($s<0$); by (a) the fold diverges for **every**
$s\in\mathbb R$. Nothing about $\zeta$ is used — only that its terms obey the classical term
test, which by (a) is precisely the wrong one. The same verdict applies verbatim to any
fold-Dirichlet or fold-power series with classically convergent terms.

**(e) The *linear* substitute is not entire either.** One may instead put the classical series
inside the generator, $\widetilde E_q(x):=\Phi_q^{-1}\bigl(\sum_{n\ge0}x^n/\mathfrak
F_q(n)\bigr)$. This converges, but by (7.6.1) the inner series has radius of convergence
**exactly $1$ for every $q\in(0,1)$** — and at $q=0$ as well, where $\mathfrak F_0=T$ and
(7.6.1) holds with equality from $n=1$ on ($\kappa=0$) — jumping to $\infty$ only at $q=1$. So no
construction whose coefficients are $1/\mathfrak F_q(n)$ can be entire below $q=1$.

**Verdict for §9.1.** The naive form of Open Question 1 is **answered negatively**: neither the
$A_q$-fold of $x^n/\mathfrak F_q(n)$ (nowhere convergent) nor $\Phi_q^{-1}$ of the classical
series (radius $1$) yields a deformed exponential in the usual sense. What remains open is
whether some *other* construction — not a fold of classically-shaped terms, and not linear in
$1/\mathfrak F_q(n)$ — carries a deformed addition law; see the reformulated §9.1.


## 8. Summary of what is proved, and under what hypotheses

| Statement | Hypotheses used | Status |
|---|---|---|
| **Prop. 1.2**: closed form solves (R),(N); fold identity; $\mathfrak F_q(1)=1$, $\mathfrak F_q(3)=6$ | $q\in(0,1)$; $\Gamma$'s recurrence; nothing else | PROVED |
| **Prop. 1.3**: $\min(T,\Gamma)\le\mathfrak F_q\le\max(T,\Gamma)$ | only $0<q<1$ and the sign structure of (E); no asymptotics | PROVED |
| **Prop. 1.4**: rank-invariant set $=\{1,3\}$ | strict convexity of $\varphi=\ln\Gamma(x+1)-\ln T$ on $(0,\infty)$; its two known zeros | PROVED |
| **Prop. 1.5**: $q\to1^-$ gives $\Gamma(\cdot+1)$, $q\to0^+$ gives $T$ | uniform on compacts of $(-1,\infty)$ resp. $(0,\infty)$; **fails** on $(-1,0)$ for $q\to0$ | PROVED |
| **Prop. 1.6**: $q\mapsto\mathfrak F_q(x)$ strictly $\nearrow$ on $(-1,1)\cup(3,\infty)$, $\searrow$ on $(1,3)$, const on $\{1,3\}$; exact derivative (M) | (E) $+$ Prop. 1.3 sandwich $+$ implicit function theorem ($\partial_y\Phi_q>0$); Prop. 1.5 for the range | PROVED |
| **Lemma 2.1**: $\Delta g(n)\to1-q\neq0$, $\Delta^2g(n)\to0$; least order is $2$ | $q\in(0,1)$ fixed; explicit bound $q/n(n+2)$ | PROVED |
| **Thm F**: (R)+(N)+(C$_2$) $\Rightarrow\mathfrak F=\mathfrak F_q$; deformed Gauss limit | [MZ-tutorial] Thm 1.4 at $p=2$ (CITED), hypotheses checked in §3.2. **No** regularity, monotonicity, measurability or growth assumption on $\mathfrak F$ | PROVED (mod. CITED) |
| **Rem. 3.4**: the $p=1$ limit is $q\ln\Gamma$, not a solution of (K) | $\Delta g(n)\to1-q$; no contradiction with Thm 1.4 | PROVED |
| **Prop. G**: (C$_1$) and (C$_0$) do **not** select | explicit impostor, $0<\varepsilon<(1-q)/4\pi^2$; needs only $\psi'>0$ | PROVED |
| **Cor. G.1**: $p=2$ is the least selecting order | Prop. G $+$ Thm F | PROVED |
| **Rem. G.3**: the phenomenon itself is precedented | Moak 1980 for Jackson's $\Gamma_q$, $q>1$; MZ book Rem. 10.3 reads it as $p=2$ | CITED |
| **Prop. H**: self-contained uniqueness; $\operatorname{osc}p''\le q/(T-1)^2$ | $f\in C^3$; **no citation**. Only the concave branch is ever realized (Rem. H.1) | PROVED |
| **Prop. H.3**: same in $C^2$, with the exact constant $q/T^2$ | $f\in C^2$, $2$-convexity read as "$f''$ monotone"; $f_q''(T)-f_q''(T+1)=q/T^2$ | PROVED |
| **Prop. H.4**: (C$_2^{[T]}$) never selects; H(b) sharp up to $\pi$ | explicit witness, $\varepsilon_T=q/8\pi^3(T+1)^2$ | PROVED |
| **Thm S**: Stirling, $R(x)\in[-\kappa\frac{1+2\kappa\ln x}x,-\kappa(\frac{11}{12x}-\frac1{2x^2})]$ | $x\ge3$; Binet's $0<\mu<1/12x$; Props. 1.3, 1.4. **Not uniform in $q$** | PROVED |
| **Prop. 7.1**: $B_q=M_q$ exactly on $\{e_q\}\times(0,\infty)$ | $q>0$ and $\ln b<b$; no exclusion of $b=1$ | PROVED |
| **Prop. 7.2**: $M^\Phi$ associative $\iff\Phi=k\,\mathrm{id}$ | any generator with $M^\Phi$ everywhere defined | PROVED |
| **Prop. 7.4**: infinite fold converges $\iff\sum\Phi_q(a_n)$ does; $a_n\to e_q$ | generic transport, true for every generator | PROVED (generic) |
| **Rem. 7.6**: every fold-series of classically-shaped terms diverges; the naive $E_q$ of §9.1 diverges for all $x>0$; $\mathfrak F_q(n)^{1/n}\to1$ | Prop. 7.4 $+$ (E) $+$ Prop. 1.3; no Stirling needed | PROVED |

**What is *not* claimed.** Theorem F is [MZ-tutorial] Thm 1.4 applied to one worked family, its
existence half a linear combination of two catalogued examples (Rem. 3.2); Proposition H is an
elementary re-proof, not a strengthening; the *phenomenon* of Proposition G is Moak's (Rem.
G.3); the architecture is Suyari's (§9 item 5). Nothing here shows that some axiom *weaker* than
(C$_2$) fails to select — G rules out only (C$_0$), (C$_1$), (C$_1^{\mathrm{ev}}$) and H.4 only
(C$_2^{[T]}$). The deformed exponential series is now *closed in its naive form* and open only in the
reformulated one (Rem. 7.6, §9.1).

---

## 9. Open questions

1. **A deformed exponential — the naive forms are dead.** The construction proposed here was
   $E_q(x):=\Phi_q^{-1}\bigl(\sum_n\Phi_q(x^n/\mathfrak F_q(n))\bigr)$, i.e. the infinite
   $A_q$-fold of the classical terms. **[ANSWERED NEGATIVELY — Remark 7.6]**: the series
   diverges for *every* $x>0$ and every $q\in(0,1)$ (the set of convergence is empty), because
   the $A_q$ term test demands $t_n\to e_q$ while $\mathfrak F_q(n)$ grows only *quadratically*,
   $\tfrac{n(n+1)}2\le\mathfrak F_q(n)\le\tfrac{n(n+1)}2+\kappa\ln n!$ and $\mathfrak
   F_q(n)^{1/n}\to1$ (Rem. 7.6(b),(c)). The linear substitute
   $\Phi_q^{-1}\bigl(\sum_nx^n/\mathfrak F_q(n)\bigr)$ converges but has radius of convergence
   exactly $1$ for every $q<1$ (Rem. 7.6(e)), and so does the renormalized fold with
   $t_n=e_q(1+x^n/\mathfrak F_q(n))$, whose convergence is that of $\sum_nx^n/\mathfrak F_q(n)$
   by Rem. 7.6(a) — its $\varepsilon_n^2=x^{2n}/\mathfrak F_q(n)^2$ are summable for $|x|\le1$ by
   (7.6.1), so the proviso there holds, while for $|x|>1$ already $\varepsilon_n\not\to0$. The obstruction is structural — the deformation destroys factorial decay of
   the coefficients for every $q<1$, and the $q\to1^-$ limit of Prop. 1.5 is not uniform in $x$
   — not a matter of normalization. Checkpoint §70 deforms nothing: it uses $n!$, not $\mathfrak
   F_q(n)$, and its Cauchy product is classical. *Reformulated question, still* **[OPEN]**: is
   there an $E_q$ built **neither** as a fold of classically-shaped terms **nor** linearly from
   $1/\mathfrak F_q(n)$ — for instance from a rank-$(2+q)$ operation, or from a Krull-type
   functional equation for $E_q$ itself — which satisfies $E_q\to\exp$ as $q\to1^-$ and some
   addition law $E_q(x+y)=\mathcal C_q\bigl(E_q(x),E_q(y)\bigr)$? Any answer must evade
   (7.6.1), so it cannot have $1/\mathfrak F_q(n)$ as its coefficient sequence.
2. **Joint convexity in $(q,x)$ — the monotonicity half is now proved.**
   **(a) Monotonicity in $q$: [PROVED], Proposition 1.6.** For fixed $x$, $q\mapsto\mathfrak
   F_q(x)$ is real-analytic and strictly increasing on $(-1,1)\cup(3,\infty)$, strictly
   decreasing on $(1,3)$, constant on $\{1,3\}$, with the exact derivative (M) and range the
   open interval between the Prop. 1.5 endpoints. This was listed here as a hoped-for
   *consequence* of joint convexity; it turns out to need no convexity at all — only identity
   (E) and the Prop. 1.3 sandwich.
   **(b) Joint convexity: [OPEN].** Is $(q,x)\mapsto\mathfrak F_q(x)$ convex or concave in the
   pair? $G_q$ is affine in $q$ for fixed $x$ (that is (E)), so the question is about
   $\Phi_q^{-1}$, whose $q$-dependence runs through $\alpha$ and the Lambert branch. Nothing in
   this file now depends on the answer; a natural first step is the sign of
   $\partial_q^2\mathfrak F_q(x)$, obtainable by differentiating (M) once more.
3. **An axiom between (C$_2^{[T]}$) and (C$_2$)?** Prop. H.4 kills one bounded interval and
   Theorem F uses a half-line, but the proof of H(c) needs only $2$-concavity on a sequence
   $[T_k,T_k+1]$ with $T_k\to\infty$. Is there a selecting condition *not* of this eventual
   shape (finitely many inflections per period; total positivity; complete monotonicity)? Any
   such must fail for the family of Prop. H.4. **[OPEN]**
4. **Lean scope.** `lean/Hyperops/ConstructionA.lean` certifies $\Phi_q$, $A_q$, $e_q$,
   $\Phi_q^{-1}$. Definition, closed form, recurrence, $\mathfrak F_q(0)=e_q$, $\mathfrak
   F_q(3)=6$: **low** (`Real.Gamma_add_one`, `Gamma_nat_eq_factorial`). Prop. 1.4: plausible,
   needing only $\varphi''>0$ and two evaluations. Prop. G: **medium** ($\psi'>0$). Prop. H:
   **high** — $\psi''<0$ plus the periodic-$C^2$/$C^3$ oscillation argument, Mathlib's higher
   derivatives of $\Gamma$ being the real cost. Theorem 3.1 in general: **out of scope**.
   *Update (2026-08-26, card c8f34f6c):* `lean/Hyperops/DeformedFactorial.lean` now certifies,
   sorry-free on standard axioms, Definition 0.2 (`F`, `Φ_F`), Prop. 1.2 (`F_succ`, `F_zero`,
   `F_nat`, `F_one`, `F_three`), Prop. 1.3 (`F_sandwich`), Prop. 1.4 (`invariant_set`, by a
   derivative-free route through `Real.convexOn_log_Gamma`), Prop. G(1)(3)(5) (`Fimp_succ_sub`,
   `Fimp_convexOn` on the closed window, `Fimp_ne`) and the abstract argument of Prop. H.3
   (`krull_defect_const`, `krull_unique`). **Not** certified: its instantiation at $u=f_q$,
   G(4)(6), and Theorem F — Mathlib has no real digamma/polygamma (only `Complex.digamma`).
   See `lean/STATUS.md` §"Deformed factorial".
5. **Prior art and bibliography.** Round 2 (`research/prior_art_round2.md`) found **no critical
   prior art**: no source contains $\mathfrak F_q$, $\Phi_q$, or a
   triangular$\leftrightarrow$factorial interpolation. Two adjacent lines must be cited and
   distinguished: `suyari2006`/`niven2009` (Tsallis $n!_q=1\otimes_q\cdots\otimes_qn$ and its
   axiomatic $\Gamma_q$ — same architecture, generator $\ln_q$, identity fixed at $1$, endpoints
   $a+b-1$/$ab$, no Krull-type derivation), and `moak1980` with MZ Remark 10.3 (Rem. G.3).
   **Open action (still open, and hard):** obtain Niven–Suyari 2009 and check their third axiom.
   The article is closed access (Elsevier), has no arXiv preprint and no OA copy (Unpaywall:
   none); it requires a ScienceDirect subscription or an interlibrary copy — see
   `literature/citation_verification.md` §4. If the third axiom is
   "$\ln_q\Gamma_q$ is convex", Proposition G says the analogue is false for our family. Add
   `rassias2007` and the MZ book, upgrade `marichal2022` to the journal version, add `krull1949`
   (Math. Nachr. **1** (1948) 365–376; **2** (1949) 251–262 — the pages flagged in
   `wobble_selection.md` §8.6(iii), now confirmed).

---

## 10. Numerical verification

`tests/test_deformed_factorial.py` (mpmath, 30 digits;
`/home/ethos/Math/operator_theory/.venv/bin/python tests/test_deformed_factorial.py`), sixteen
groups, all passing. Groups 1–9 are the source memo's: recurrence, $\mathfrak F_q(0)=e_q$, fold
agreement; $\mathfrak F_q(1)=1$, $\mathfrak F_q(3)=6$, the two-root scan; endpoint
degenerations; $\Delta f_q=\Phi_q$; the order count; the deformed Gauss limit and the wrong
$p=1$ limit; Prop. G's impostor; Prop. H's derivative signs; the Stirling formula. New here:
**10** Prop. 1.3; **11** Prop. 1.4 ($\varphi''>0$, $\varphi<0$ exactly on $(1,3)$); **12** Prop.
1.5(3); **13** Theorem S (two-sided bound; the $-2\kappa^2\ln x/x$ term); **14** Props.
H.3(b$'$)/H.4 ($q/T^2$ exact; the witness is $2$-concave on $[T,T+1]$, $\neq f_q$); **15**
Props. 7.1–7.2 ($B_q=M_q$ only at $a=e_q$; $M_q$ non-associative); **16** Prop. 1.6
(sign of $d\mathfrak F_q(x)/dq$ at $16$ points across the four regimes; the exact derivative
(M) against a central difference to $10^{-8}$; monotone sampling along
$q\in\{0.05,\dots,0.95\}$; constancy at $x\in\{1,3\}$) and Rem. 7.6 (the fold term test,
$\mathfrak F_q(n)^{1/n}\to1$, divergence of the naive $E_q$).
