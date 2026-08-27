# The attracting-regime third strip: Koenigs selection, and the endpoints in $q$

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses $\mathcal L_2=\mathcal L_2^{\mathrm{full}}=\{(a,b)\in X^2:a^b=ab\}$, the **full** zero set (both branches and the line $b=1$).

**Card:** 5a69218c  **Date:** 2026-08-25 **Status.** §1 (regime map) and §2 (Koenigs linearization, basin, exact
$h$-domain) are **PROVED**. §3 (selection) is **PROVED**, by applying Lemma 1.1 of `wobble_selection.md` and repeating
the argument of its Theorem A(2). §4 ($q\to1$) is **PROVED**, including the $O(1-q)$ rate (constant not explicit; its
numerical values are NUMERICAL). §5 ($q\to0$): the expansion of $a_+(q)$ is **PROVED**; $T_q\to a^h$ is **PARTIAL**,
with the missing estimate identified in Remark 5.4. §6 (rank-3 kink): left tangent **PROVED**, right tangent
**NUMERICAL**. §7: the $T_{\mathrm{lin}}$ corner formula and the failure of raw convexity to select are **PROVED**
(strengthening the memo's numerical table); the regime-(B) phase statements are **PROVED**, minimal-winding uniqueness
**PARTIAL**. **Scope:** $a>a_+(q)$ is explicitly *outside* this file (§8). **Sources restated:**
`research/feasibility_third_strip.md`; `research/prior_art_round2.md` Part B (Kuczma/Szekeres/Hooshmand, at source);
`theorems/no_go.md` §1, Cor. 3.6, Rem. 3.7; `theorems/wobble_selection.md` §1 (Lemma 1.1, Theorem A) — applied verbatim;
`paper/sections/bifurcation.tex` (Props. `prop:fixedpoint`, `prop:multiplier`, Thms. `thm:aplus`, `thm:aminus`).
**Numerical support:** `tests/test_third_strip.py` (mpmath, 25–30 dps). **Tags** as in `no_go.md`: **PROVED** (proof in
hand, or a one-line reduction to a cited theorem), **PARTIAL** (proof modulo a stated gap), **NUMERICAL**
(high-precision evidence, no proof), **OPEN**.

---

## 0. Conventions

Throughout $X:=\mathbb R_{>0}$ and $q\in(0,1)$ unless stated otherwise. Notation follows
`paper/NOTATION.md`:
$$\Phi_q(x)=(1-q)x+q\ln x,\qquad \alpha_q=\frac{1-q}{q},\qquad M_q(a,b)=\Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr),$$
and the **third-strip map** is the partial application
$f_{q,a}(y):=M_q(a,y)=\Phi_q^{-1}\bigl(y\,\Phi_q(a)\bigr)$, so $f_{q,a}(1)=a$. A **third-strip
continuation** is a function $T$ on an interval $I\subseteq\mathbb R$ with $I+1\subseteq I$ and $0\in I$,
with values in $X$, satisfying
$$T(h+1)=f_{q,a}\bigl(T(h)\bigr)\quad(h\in I),\qquad T(0)=1 \tag{R3}$$
— hence $T(1)=a$ and $T(n)=f_{q,a}^{\circ n}(1)$ for $n\in\mathbb N$. The rank convention is that of
`no_go.md` §0 ($H_1=+$, $H_2=\times$, $H_3=\wedge$), with $M_q$ at rank $2+q$ and $T_q$ at rank $3+q$.

Fixed-point data (`bifurcation.tex`): $C_q(a)=\alpha_q(a-1)+\ln a$; $L=L(q,a)=e^{-W(-C_q(a))}$ is the *principal* fixed
point of $f_{q,a}$, $\lambda=f_{q,a}'(L)$ its multiplier, $e_q=W(\alpha_q)/\alpha_q$ the moving identity
($\Phi_q(e_q)=0$), and $a_\pm(q)$ the bifurcation curves of Thms. `thm:aplus`, `thm:aminus`. **$\lambda$ is the
multiplier and is unrelated to the clock speeds $\lambda,\mu$ of `no_go.md` §2** (the clash is flagged once in
`NOTATION.md` and once here). $\psi$ always denotes a Koenigs function (Prop. 2.3), $J$ the immediate basin of $L$.

**Standing elementary facts (PROVED).** $\Phi_q'(x)=(1-q)+q/x>0$ and $\Phi_q''(x)=-q/x^2<0$ on $X$, and
$\Phi_q(x)\to\mp\infty$ as $x\to0^+,\infty$. So $\Phi_q$ is a strictly increasing, strictly concave, real-analytic
bijection $X\to\mathbb R$ with real-analytic inverse; $\Phi_q^{-1}$ is strictly increasing and strictly convex; $\Phi_q(1)=1-q$.

---

## 1. The regime map

**Lemma 1.1 (monotonicity and convexity of $f_{q,a}$; PROVED).** Fix $q\in(0,1)$, $a>0$. Then $f_{q,a}$ is
real-analytic on $X$, with $f_{q,a}'(y)=\Phi_q(a)/\Phi_q'(f_{q,a}(y))$, so
$\operatorname{sign}f_{q,a}'=\operatorname{sign}\Phi_q(a)$: $f_{q,a}$ is **strictly increasing** on $X$ if
$a>e_q$, **strictly decreasing** if $a<e_q$, and constant $\equiv e_q$ if $a=e_q$. If $a>e_q$ then
$f_{q,a}$ is also strictly **convex**, and $f_{q,a}(X)=(e_q,\infty)$ with exact inverse
$$f_{q,a}^{-1}(z)=\Phi_q(z)/\Phi_q(a)\qquad(z>e_q). \tag{1.1}$$

*Proof.* Differentiate $\Phi_q(f_{q,a}(y))=y\Phi_q(a)$; $\Phi_q'>0$ gives the sign statement, and $\Phi_q(a)>0\iff
a>e_q$ since $\Phi_q$ increases with unique zero $e_q$. For $a=e_q$, $f\equiv\Phi_q^{-1}(0)=e_q$. Convexity:
$f_{q,a}=\Phi_q^{-1}\circ\ell$ with $\ell(y)=y\Phi_q(a)$ affine increasing and $\Phi_q^{-1}$ strictly convex increasing.
Range: $\{y\Phi_q(a):y>0\}=(0,\infty)$ and $\Phi_q^{-1}((0,\infty))=(e_q,\infty)$; (1.1) is the definition read backwards. $\square$

*(That $\Phi_q(e_q)=0$: $\alpha_qe_q=W(\alpha_q)$ and $W(\alpha_q)e^{W(\alpha_q)}=\alpha_q$ give $\ln e_q=\ln
W(\alpha_q)-\ln\alpha_q=-W(\alpha_q)=-\alpha_qe_q$, i.e. $(1-q)e_q+q\ln e_q=0$.)*

**Proposition 1.2 (sign of the multiplier; PROVED).** At any fixed point $L$,
$\lambda=\Phi_q(a)/\Phi_q'(L)=\Phi_q(L)/(L\Phi_q'(L))$ (Prop. `prop:multiplier`), so $\lambda>0\iff a>e_q$,
$\lambda=0\iff a=e_q$, $\lambda<0\iff a<e_q$. At $a=e_q$ the strip degenerates: $f_{q,e_q}\equiv e_q$, so every solution
of (R3) has $T(h)=e_q$ for $h>0$ and jumps at $h=0$. *Proof:* Lemma 1.1, $\Phi_q'>0$. $\square$

**Proposition 1.3 ($\lambda$ is a strictly increasing bijection in $a$; PROVED).** For fixed $q\in(0,1)$,
$a\mapsto\lambda$ (principal branch) is a strictly increasing bijection $(0,a_+(q))\to(-\infty,1)$. In particular
$\lambda=0$ exactly at $a=e_q$, $\lambda=-1$ exactly at $a=a_-(q)$, $\lambda\to1$ as $a\uparrow a_+(q)$, and $\lambda=1-q$ at $a=1$.

*Proof.* (i) *$a\mapsto L$.* By Prop. `prop:fixedpoint`, $\ln L/L=C_q(a)$, and $C_q'(a)=\alpha_q+1/a>0$ with
$C_q(0^+)=-\infty$ and $C_q(a_+(q))=1/e$; so $C_q:(0,a_+(q))\to(-\infty,1/e)$ is an increasing bijection. $L\mapsto\ln
L/L$ is an increasing bijection $(0,e)\to(-\infty,1/e)$ and the principal branch is $L=e^{-W(-C_q(a))}\in(0,e)$; so
$a\mapsto L$ is an increasing bijection $(0,a_+(q))\to(0,e)$.

(ii) *$L\mapsto\lambda$.* With $\beta=1-q$ and $g(L)=(\beta L+q\ln L)/(\beta L+q)$ one has $\lambda=g(L)$
and
$$g'(L)=\frac{(\beta+q/L)(\beta L+q)-\beta(\beta L+q\ln L)}{(\beta L+q)^2}
=\frac{q\bigl(2\beta+q/L-\beta\ln L\bigr)}{(\beta L+q)^2}.$$
The bracket $B(L)=2\beta+q/L-\beta\ln L$ has $B'(L)=-q/L^2-\beta/L<0$, so $B$ is strictly decreasing, and
$B(e)=\beta+q/e>0$; hence $B>0$ and $g'>0$ on $(0,e]$.

(iii) *Range.* $g(L)\to-\infty$ as $L\to0^+$ (numerator $\to-\infty$, denominator $\to q>0$) and $g(e)=1$. So
$g:(0,e)\to(-\infty,1)$ is an increasing bijection and $\lambda=g(L(a))$ composes two such. The listed values:
$\lambda=0\iff\Phi_q(a)=0$ (Prop. 1.2); $\lambda=\pm1$ at $a_\pm(q)$ by Thms. `thm:aplus`, `thm:aminus`; and at $a=1$,
$\Phi_q(1)=1-q=1\cdot\Phi_q(1)$ gives $L=1$ and $\lambda=\Phi_q(1)/\Phi_q'(1)=1-q$. $\blacksquare$

**Corollary 1.4 (the regimes; PROVED).** With $a_-(q)<e_q<1<a_+(q)$:

| regime | $a$ | $\lambda$ | $f_{q,a}$ near $L$ | treated here |
|---|---|---|---|---|
| **(A)** | $e_q<a<a_+(q)$ | $0<\lambda<1$ | attracting, orientation preserving | §2–§5, §7.1 |
| deg. | $a=e_q$ | $\lambda=0$ | $f$ constant $\equiv e_q$ | Prop. 1.2 only |
| **(B)** | $a_-(q)<a<e_q$ | $-1<\lambda<0$ | attracting, orientation reversing | §7.2 (remark) |
| **(C)** | $a<a_-(q)$ | $\lambda<-1$ | repelling; $f$ decreasing $\Rightarrow f^{\circ2}$ increasing, so no attractor of period $>2$ | out of scope (§8) |
| — | $a=a_+(q)$ | $\lambda=1$ | parabolic, $L=e$ | out of scope (§8) |
| — | $a>a_+(q)$ | — | no real fixed point (Kneser regime) | out of scope (§8) |

Since $\lambda(1)=1-q$, the diagonal $a=1$ sweeps all of $\lambda\in(0,1)$ as $q$ runs over $(0,1)$: a convenient one-parameter test family.

*Numerics.* `tests/test_third_strip.py` group 2: $\lambda$ strictly increasing on a 1499-point grid across
$(a_-(q),a_+(q))$ for $q\in\{0.25,0.5,0.75\}$, with $\lambda(a_\pm)=\pm1$ and $\lambda(e_q)=0$ to $10^{-30}$; group 3
checks the closed form for $g'$ and $B>0$.

---

## 2. Regime (A): the Koenigs coordinate and the definition of $T_q$

Throughout §2, $q\in(0,1)$ and $e_q<a<a_+(q)$, so $\Phi_q(a)>0$, $f:=f_{q,a}$ is strictly increasing and strictly convex
on $X$ (Lemma 1.1), and $0<\lambda<1$ (Prop. 1.3).

### 2.1 Fixed points and the immediate basin

**Lemma 2.1 (the basin; PROVED).** Put $\Delta(y):=\Phi_q(y)-y\Phi_q(a)$ on $X$. Then

1. $\Delta$ is strictly concave, $\Delta(y)\to-\infty$ as $y\to0^+$, and $\Delta(y)=0\iff f(y)=y$,
   $\Delta(y)>0\iff f(y)<y$;
2. if $e_q<a\le1$: $f$ has a **unique** fixed point $L\in(0,1]$, and the immediate basin is $J=X$;
3. if $1<a<a_+(q)$: $f$ has exactly two fixed points, $L\in(1,e)$ attracting ($0<\lambda<1$) and
   $L_2>e$ repelling ($f'(L_2)>1$), and the immediate basin is exactly $J=(0,L_2)$.

In both cases $J$ is an open interval, $L\in J$, $f(J)\subseteq J$, $f|_J$ is strictly increasing, and $\mathbf{1\in J}$
— which is what legitimises Definition 2.4 with **no orbit correction**: $1$ lies in the *immediate* basin, so $\psi(1)$
is defined by (2.1) and $\psi^{-1}$ applies on the segment from $0$ to $\psi(1)$. Case (3) deforms the classical fact
that regular tetration at $a\in(1,e^{1/e})$ lives below the repelling fixed point.

*Proof.* (1) $\Delta''=\Phi_q''=-q/y^2<0$; $\Delta(y)=\Phi_q(y)-\Phi_q(f(y))$ with $\Phi_q$ strictly increasing gives
both sign equivalences and identifies the zeros of $\Delta$ with the fixed points. As $y\to0^+$, $\Phi_q(y)\to-\infty$
while $y\Phi_q(a)\to0$.

(2) Here $0<\Phi_q(a)\le\Phi_q(1)=1-q$, so $\Delta'(y)=(1-q)+q/y-\Phi_q(a)\ge q/y>0$: $\Delta$ is strictly increasing
from $-\infty$ to $+\infty$ (the linear coefficient $1-q-\Phi_q(a)$ is $>0$ if $a<1$; if $a=1$, $\Delta=q\ln y$). So
there is a unique zero $L$, with $f(y)>y$ on $(0,L)$ and $f(y)<y$ on $(L,\infty)$, and $L\le1$ since $\Delta(1)\ge0$. As
$f$ is increasing, every orbit is monotone and bounded on the side of $L$ where it starts, hence converges to a fixed point, hence to $L$.

(3) $C_q(a)\in(0,1/e)$, so by Prop. `prop:fixedpoint` the equation $\ln L/L=C_q(a)$ has exactly the roots
$L=e^{-W(-C_q(a))}\in(1,e)$ and $L_2=e^{-W_{-1}(-C_q(a))}>e$; by (1) these are all the fixed points, and $f(y)>y$ on
$(0,L)$, $f(y)<y$ on $(L,L_2)$, $f(y)>y$ on $(L_2,\infty)$. The multiplier at $L_2$ is $g(L_2)$ with $g$ as in Prop.
1.3(ii), and $g(L)>1\iff q\ln L>q\iff L>e$, so $L_2$ is repelling. $f$ increasing with $f(L_2)=L_2$ gives
$f((0,L_2))\subseteq(0,L_2)$, where the monotone-orbit argument of (2) applies; so $(0,L_2)$ is a connected subset of
the basin containing $L$, i.e. $(0,L_2)\subseteq J$. Conversely $L_2\notin J$, and for $y>L_2$ the orbit increases away
from $L$; so $J=(0,L_2)$. Finally $1\in J$: in (2) $J=X$, in (3) $L_2>e>1$. $\square$ *(Group 4c.)*

### 2.2 The Koenigs function on the basin

**Theorem 2.2 (Koenigs linearization; PROVED, classical).** Let $f$ be holomorphic near a fixed point
$L\in\mathbb C$ with $\lambda=f'(L)$, $0<|\lambda|<1$. Then there is a **unique** $\psi$ holomorphic near
$L$ with $\psi(L)=0$, $\psi'(L)=1$ and
$$\psi\circ f=\lambda\,\psi , \tag{S}$$
namely $\psi=\lim_n\lambda^{-n}(f^{\circ n}-L)$, uniformly near $L$; it is injective on some disc about
$L$ because $\psi'(L)=1\neq0$. *References.* Koenigs, Ann. Sci. Éc. Norm. Sup. (3) **1** (1884), suppl.
3–41; Milnor, *Dynamics in One Complex Variable*, 3rd ed., **Theorem 8.2** (Koenigs Linearization
Theorem) — numbering **to verify at source**; Kuczma–Choczewski–Ger, *Iterative Functional Equations*,
EMA 32, CUP 1990, **Schröder's equation, analytic case** — the Cambridge table of contents is verified
(Ch. 2, pp. 51–95; Ch. 9, Abel, pp. 365–388) but **the text was not accessed**, so no theorem number is
asserted; the memo's "ch. 8–9" and the card's "Theorem 4.6.x" disagree and both are **unverified**.

*The convergence estimate (real form, reused in §4).* Fix $\theta\in(\lambda,\sqrt\lambda)$ (possible as
$0<\lambda<1$). Real-analyticity at $L$ gives $K>0$ and, after shrinking $r$ so that $Kr\le\theta-\lambda$,
$$|f(L+x)-L-\lambda x|\le Kx^2,\qquad |f(L+x)-L|\le\theta|x|\qquad(|x|\le r).$$
With $x_n=f^{\circ n}(L+x)-L$ and $\psi_n(L+x)=\lambda^{-n}x_n$ one gets $|x_n|\le\theta^n|x|$ and
$$\bigl|\psi_{n+1}-\psi_n\bigr|=\lambda^{-(n+1)}\bigl|x_{n+1}-\lambda x_n\bigr|\le\lambda^{-(n+1)}Kx_n^2
\le\frac{K|x|^2}{\lambda}\Bigl(\frac{\theta^2}{\lambda}\Bigr)^{n},$$
a convergent geometric series since $\theta^2<\lambda$. So $\psi_n\to\psi$ uniformly on $[L-r,L+r]$, and
(S) and $\psi(L)=0$ pass to the limit. Keeping $|x|^2$ rather than $r^2$ and summing gives, since
$\psi_1(L+x)=\lambda^{-1}x_1$ and $|x_1-\lambda x|\le Kx^2$,
$$\bigl|\psi(L+x)-x\bigr|\le\frac{K}{\lambda}\Bigl(1-\frac{\theta^2}{\lambda}\Bigr)^{-1}|x|^2 ,$$
so $\psi$ is differentiable at $L$ with **$\psi'(L)=1$**. $\square$

*What the real estimate does and does not give.* It produces a **continuous** solution of (S) on $[L-r,L+r]$ with
$\psi(L)=0$, $\psi'(L)=1$ — nothing more. The theorem's other two claims are holomorphic-category facts, quoted from the
references above: (a) *real-analyticity* (a uniform limit of real-analytic functions need not be real-analytic; it comes
from the Weierstrass argument applied to the holomorphic $\psi_n$, as spelled out in Theorem 4.3); (b) *uniqueness*, by
Taylor coefficients: $\chi=\tilde\psi\circ\psi^{-1}$ satisfies $\chi(\lambda w)=\lambda\chi(w)$, $\chi(0)=0$,
$\chi'(0)=1$, so $a_k\lambda^k=\lambda a_k$ forces $a_k=0$ for $k\ge2$ ($\lambda^{k-1}\neq1$). **Among merely continuous
$\psi$, uniqueness is false**: $\psi\cdot P(\ln|\psi|/\ln\lambda)$ solves (S) for every $1$-periodic $P>0$ — precisely
the wobble of Theorem 3.1(1), a distinction this file cannot blur.

$f_{q,a}$ is real-analytic on $X$ and extends holomorphically to a neighbourhood of $X$ in $\mathbb C$ (compose $\Phi_q$
with the local inverse supplied by $\Phi_q'\neq0$), so Theorem 2.2 applies at $L$.

**Definition/Proposition 2.3 (the Koenigs function on $J$; PROVED).** Let $\psi$ be as in Theorem 2.2,
injective on a disc about $L$ meeting $X$ in $(L-r,L+r)$. For $y\in J$ choose $n$ with
$f^{\circ n}(y)\in(L-r,L+r)$ and set
$$\psi(y):=\lambda^{-n}\psi\bigl(f^{\circ n}(y)\bigr). \tag{2.1}$$
Then (i) (2.1) is independent of the admissible $n$ and extends $\psi$ real-analytically to $J$, still
satisfying (S); (ii) $\psi'>0$ on $J$; (iii) $\psi$ is **strictly increasing and injective on all of $J$**,
with $\psi(L)=0$; (iv) $\psi(J)$ is an **open interval** containing $0$ and $\psi(1)$, hence the closed
segment between them; (v) $\operatorname{sign}\psi(1)=\operatorname{sign}(1-L)$, so $\psi(1)>0$ for
$e_q<a<1$, $\psi(1)<0$ for $1<a<a_+(q)$, and $\psi(1)=0$ iff $a=1$.

*Proof.* (i) Consistency is (S): $\lambda^{-(n+1)}\psi(f^{\circ(n+1)}(y))=\lambda^{-n}\psi(f^{\circ n}(y))$. Each branch
is a composition of real-analytic maps and (S) persists. (ii) $\psi'(y)=\lambda^{-n} \psi'(f^{\circ n}(y))(f^{\circ
n})'(y)$, where $(f^{\circ n})'(y)>0$ because $f'>0$ on $J$ (Lemma 1.1), $\lambda^{-n}>0$, and $\psi'>0$ near $L$ after
shrinking $r$. This step uses precisely that $f$ is **strictly monotone**, i.e. Lemma 1.1 for $a>e_q$. (iii) Positive
derivative on an interval. (iv) The continuous injective image of an open interval is an open interval, and an interval
contains the segment between any two of its points. (v) $\psi$ increases and $\psi(L)=0$; $L<1$, $=1$, $>1$ according as
$a<1$, $=1$, $>1$ (Lemma 2.1). $\square$

**Definition 2.4 (the regular third strip).** For $e_q<a<a_+(q)$ put
$$\boxed{\;T_q(a,h):=\psi^{-1}\bigl(\lambda^{h}\psi(1)\bigr)\;}$$
wherever $\lambda^h\psi(1)\in\psi(J)$; here $\lambda^h=e^{h\ln\lambda}$ is unambiguous because
$\lambda>0$, and $\psi^{-1}$ inverts the increasing bijection $\psi:J\to\psi(J)$ of Prop. 2.3.

### 2.3 The exact $h$-domain

Definition 2.4 is *not* automatically valid for all real $h$: it is for $h\ge0$ always, for all $h\in\mathbb R$ when
$a<1$, and only on a half-line bounded below when $a>1$ — with computable endpoint.

**Proposition 2.5 (domain; PROVED).** Let $e_q<a<a_+(q)$, $a\neq1$, $\psi$ as in Prop. 2.3.

1. **($h\ge0$, always.)** For $h\ge0$ the point $\lambda^h\psi(1)$ lies on the closed segment from $0$ to
   $\psi(1)$, hence in $\psi(J)$ by Prop. 2.3(iv); so $T_q(a,h)$ is defined for every $h\ge0$, and
   $T_q(a,h)\to L$ as $h\to+\infty$.
2. **(Left endpoint of $\psi(J)$.)** $\lim_{y\to0^+}\psi(y)=\lambda^{-1}\psi(e_q)\in(-\infty,0)$ — a
   *finite* limit.
3. **($e_q<a<1$.)** $\psi(J)=\psi(X)=(\lambda^{-1}\psi(e_q),+\infty)$ and $\psi(1)>0$, so
   $\lambda^h\psi(1)$ runs over $(0,\infty)\subset\psi(J)$: $T_q(a,\cdot)$ is defined on **all of
   $\mathbb R$**, with $T_q(a,h)\to+\infty$ as $h\to-\infty$.
4. **($1<a<a_+(q)$.)** $\psi(1)<0$ and the domain is exactly $(h_{\min},\infty)$ with
   $$h_{\min}=h_e-1,\qquad h_e:=\frac{\ln\bigl(\psi(e_q)/\psi(1)\bigr)}{\ln\lambda}<0 ,$$
   so $h_e$ is the unique height with $T_q(a,h_e)=e_q$, and $h_{\min}=h_e-1<-1$. As $h\downarrow h_{\min}$,
   $T_q(a,h)\downarrow0$: the strip leaves $X$ at finite backward height — the analogue of tetration's
   singularity at $h=-2$.

*Proof.* (1) $\lambda^h\in(0,1]$ for $h\ge0$; apply Prop. 2.3(iv), and $\lambda^h\psi(1)\to0=\psi(L)$ with $\psi^{-1}$
continuous.

(2) By Lemma 1.1, $f^{-1}(z)=\Phi_q(z)/\Phi_q(a)$ on $(e_q,\infty)$ and $f^{-1}(z)\to0^+$ as $z\downarrow e_q$. Since
$\psi$ is an increasing homeomorphism $J\to\psi(J)$ and $\psi\circ f^{-1}= \lambda^{-1}\psi$ by (S), letting
$z\downarrow e_q$ gives $\lim_{y\to0^+}\psi(y)=\lambda^{-1}\psi(e_q)$, finite because $e_q\in J$ ($e_q<1\le L_2$ in case
(3); $J=X$ in case (2)) and $\psi$ is analytic on $J$. It is negative because $\Phi_q(L)=L\Phi_q(a)>0=\Phi_q(e_q)$
forces $e_q<L$, and $\psi$ increases through $\psi(L)=0$.

(3) $J=X$ by Lemma 2.1(2). $\sup_X\psi=+\infty$: for $y_0>L$ the backward orbit $y_{-n}=f^{-n}(y_0)$ is defined for all
$n$ (each $y_{-n}>L>e_q$) and strictly increasing (as $f(y)<y$ for $y>L$); it cannot have a finite limit, which would be
a fixed point $>L$; so $y_{-n}\to\infty$ while $\psi(y_{-n})=\lambda^{-n}\psi(y_0)\to+\infty$. With (2),
$\psi(X)=(\lambda^{-1}\psi(e_q),+\infty)$, and $\{\lambda^h\psi(1):h\in\mathbb R\}=(0,\infty)$ lies inside it.

(4) $\psi(J)=(\lambda^{-1}\psi(e_q),\psi(L_2^-))$ with left endpoint from (2), and $\psi(1)<0$. $T_q(a,h)$ is defined
iff $\lambda^h\psi(1)>\lambda^{-1}\psi(e_q)$; both sides being negative this reads
$\lambda^h|\psi(1)|<\lambda^{-1}|\psi(e_q)|$, i.e. $h\ln\lambda<-\ln\lambda+\ln(|\psi(e_q)|/|\psi(1)|)$, and dividing by
$\ln\lambda<0$ reverses it to $h>h_e-1$. Since $e_q<1<L$ and $\psi$ increases, $\psi(e_q)<\psi(1)<0$, so
$\psi(e_q)/\psi(1)>1$ and $h_e<0$; $\lambda^{h_e}\psi(1)=\psi(e_q)$ gives $T_q(a,h_e)=e_q$, and
$\lambda^{h_e-1}\psi(1)=\lambda^{-1}\psi(e_q)=\lim_{y\to0^+}\psi(y)$ gives $T_q(a,h)\downarrow0$; each descent step
$T_q(h-1)=f^{-1}(T_q(h))$ lands back in $J$ because $T_q(h)<L_2=f(L_2)$. The upper end never binds:
$\lambda^h\psi(1)<0<\psi(L_2^-)$. $\blacksquare$

*Numerics (group 4b).* At $(q,a)=(0.5,1.15)$: $L=1.5811636$, $\lambda=0.7900796$, $\psi(1)=-0.4509130$,
$\psi(e_q)=-0.6619640$, $h_e=-1.6294631$, $h_{\min}=-2.6294631$, $T_q(h_e)=e_q$ to $10^{-27}$.

**Proposition 2.6 (basic properties; PROVED).** On the domain of Prop. 2.5, $T_q(a,\cdot)$ (1) solves (R3), hence
$T(1)=a$ and $T(n)=f^{\circ n}(1)$; (2) is real-analytic in $h$, has values in $J$, and $T(h)\to L$ as $h\to+\infty$;
(3) is strictly increasing if $a>1$, strictly decreasing if $e_q<a<1$, and $\equiv1$ if $a=1$.

*Proof.* (1) $\psi(T(h+1))=\lambda^{h+1}\psi(1)=\lambda\psi(T(h))=\psi(f(T(h)))$ by (S), with $f(T(h))\in J$;
injectivity of $\psi$ (Prop. 2.3(iii)) gives $T(h+1)=f(T(h))$, and $T(0)=1$, $T(1)=\psi^{-1}(\psi(f(1)))=a$. (2)
$h\mapsto\lambda^h$ is analytic ($\lambda>0$) and $\psi^{-1}$ is analytic on $\psi(J)$ since $\psi'>0$. (3)
$h\mapsto\lambda^h\psi(1)$ decreases if $\psi(1)>0$ and increases if $\psi(1)<0$; compose with the increasing
$\psi^{-1}$ and use Prop. 2.3(v). At $a=1$, $L=1$ and $\psi(1)=0$. $\square$

---

## 3. The selection theorem

For a third-strip continuation $T$ with values in $J\setminus\{L\}$ write
$$u(h):=\ln\bigl|\psi(T(h))\bigr| \qquad\text{— the \emph{Koenigs coordinate} of }T .$$
The Koenigs (principal) **Abel function** of $f$ is $\alpha:=\ln|\psi|/\ln\lambda$, satisfying
$\alpha\circ f=\alpha+1$ and canonically attached to $f$ by Theorem 2.2 up to an additive constant. This is
where Remark E of `wobble_selection.md` must be amended: at rank $3$ *in the attracting regime* the Abel
function is not a free choice — the local dynamics hands it to us, exactly as the first strip hands us $\Phi$.

**Theorem 3.1 (Koenigs–Bohr–Mollerup; PROVED).** Fix $q\in(0,1)$ and $e_q<a<a_+(q)$ with $a\neq1$; let $J,\psi,\lambda$
be as in §2. Let $I\subseteq\mathbb R$ be an interval with $I+1\subseteq I$ and $0\in I$, and let $T:I\to
J\setminus\{L\}$ be **any** continuous solution of (R3). Then:

1. **(Structure.)** $u(h+1)=u(h)+\ln\lambda$; equivalently $u(h)=h\ln\lambda+\ln|\psi(1)|+p(h)$ with $p$
   $1$-periodic and $p(0)=0$, and $\psi(T(h))=\lambda^he^{p(h)}\psi(1)$ with the sign of $\psi(T(h))$
   constant, equal to that of $\psi(1)$. Conversely every $1$-periodic $p$ with $p(0)=0$ and
   $\lambda^he^{p(h)}\psi(1)\in\psi(J)$ on $I$ defines a solution.
2. **(Selection, length $>1$.)** If $u$ is convex **or** concave on some $J'\subseteq I$ with $|J'|>1$,
   then $p\equiv0$ and $T=T_q(a,\cdot)$.
3. **(Selection, length exactly $1$.)** Likewise if $u$ is convex or concave on a closed
   $[c,c+1]\subseteq I$ **and** differentiable at $c$ or at $c+1$.
4. **(Equivalences.)** $p\equiv0\iff u$ affine $\iff u$ convex on $I$ $\iff u$ concave on $I$ $\iff u$
   convex on some interval of length $>1$ $\iff u$ convex on $[B,\infty)$ for some $B$ (if
   $I\supseteq[B,\infty)$).

*Proof.* (1) Put $w:=\psi\circ T:I\to\psi(J)\setminus\{0\}$. By (S) and (R3),
$w(h+1)=\psi(f(T(h)))=\lambda\psi(T(h))=\lambda w(h)$. $w$ is continuous and never $0$ ($T$ avoids $L$, and on $J$ the
only zero of $\psi$ is $L$), so on the interval $I$ it has constant sign, that of $w(0)=\psi(1)\neq0$ — here $a\neq1$
enters, via Prop. 2.3(v). Since $\lambda>0$, $h\mapsto\lambda^{-h}w(h)$ is $1$-periodic; take $\ln|\cdot|$. Constancy of
the sign then gives $\psi(T(h))=\lambda^he^{p(h)}\psi(1)$. The converse is
$\psi(T(h+1))=\lambda\psi(T(h))=\psi(f(T(h)))$ plus injectivity of $\psi$ on $J$.

(2) $p=u-(\ln\lambda)\,\mathrm{id}-\ln|\psi(1)|$ is a convex (resp. concave) function minus an affine one, hence convex
(resp. concave) on $J'$, and $1$-periodic. (Note $I+1\subseteq I$ with $0\in I$ forces $I\supseteq[0,\infty)$, so $p$
extends uniquely $1$-periodically to $\mathbb R$ — the form the lemma is stated in.) This is **literally the hypothesis
of Lemma 1.1 of `wobble_selection.md`** (with $\Phi(a)$ there replaced by $\ln\lambda$ here): *a $1$-periodic function
convex on an interval of length $>1$ is constant.* Applying it to $p$ or $-p$ makes $p$ constant, and $p(0)=0$ makes it
$0$; then $\psi(T(h))=\lambda^h\psi(1)$ on $I$ and injectivity gives $T=T_q(a,\cdot)$.

(3) This repeats the argument of **Theorem A(2) of `wobble_selection.md`** for $p$; that theorem is stated for a
second-strip continuation ($F_a=\Phi\circ N(a,\cdot)$, $p(a,1)=0$), so it is the same mechanism re-applied, not the same
theorem invoked — only Lemma 1.1 is used verbatim. Explicitly: convexity on $[c,c+1]$ gives $p'_+(c)\le p'_+(x)\le
p'_-(c+1)$ on $(c,c+1)$, periodicity gives $p'_+(c)=p'_+(c+1)$, and differentiability at an endpoint collapses the
sandwich; so $p$ is affine on $[c,c+1]$, $p(c)=p(c+1)$ forces slope $0$, and a $1$-periodic function constant on an
interval of length $1$ is constant. Conclude as in (2). (4) Each condition is a hypothesis of (2) or a consequence of
$p\equiv0$, which makes $u$ affine and hence both convex and concave. $\blacksquare$

**Corollary 3.2 (selection form, for the paper).** *For $q\in(0,1)$, $e_q<a<a_+(q)$, $a\neq1$, the regular (Koenigs)
third strip $T_q(a,\cdot)$ is the unique continuous solution of $T(h+1)=M_q(a,T(h))$, $T(0)=1$ with values in the
immediate basin and $\neq L$ whose Koenigs coordinate $h\mapsto\ln|\psi(T(h))|$ is convex — equivalently concave,
equivalently affine — on some interval of length $>1$.* It is real-analytic in $h$ with $T(1)=a$ (Prop. 2.6).
Coordinate-free: *the Koenigs Abel function is the unique Abel function of $f_{q,a}$, up to an additive constant, with
$\beta\circ\alpha^{-1}$ convex on an interval of length $>1$*, since $\beta\circ\alpha^{-1}=\mathrm{id}+\sigma$ with
$\sigma$ $1$-periodic — reading $\alpha^{-1}$ on one component of $J\setminus\{L\}$ at a time,
$\alpha=\ln|\psi|/\ln\lambda$ being monotone on each side of $L$ separately.

**Remark 3.3 (the excluded base $a=1$ — not cosmetic).** At $a=1$ one has $L=1$, $\psi(1)=0$, and the hypothesis "$T$
has values in $J\setminus\{L\}$ with $T(0)=1$" is **vacuous**. Uniqueness genuinely fails: any continuous $w$ with
$w(h+1)=\lambda w(h)$ and $w(0)=0$ is admissible — e.g. $w(h)=\lambda^h\sin^2(\pi h)$ — and $u=\ln|w|$ is $-\infty$ on
$\mathbb Z$, so no convexity hypothesis can be imposed on it. The canonical solution is still $T\equiv1$, but Theorem
3.1 does **not** select it. This is the rank-$3$ counterpart of Remark 0.4a of `wobble_selection.md` (axiom (M) must
exclude the zeros of $\Phi$), with the degeneracy at $a=1$ rather than at $a=e_q$.

**Remark 3.4 (honest calibration, and the prior art).** Given Lemma 1.1 the proof of Theorem 3.1 is three lines; the
content is not the convexity argument but the assertion that at rank $3$, in the attracting regime, a **canonical
coordinate exists in which the canonical solution is affine**. The adjacent prior art is **Kuczma, *On convex solutions
of Abel's functional equation*, Bull. Acad. Polon. Sci. **13** (1965) 645–648**: for concave $f:(0,r)\to(0,\infty)$ with
$0<f(x)<x$ **and $\lim_{x\to0^+}f(x)/x=1$**, $F\circ f=F+1$ has a convex solution on $(0,r)$, unique up to an additive
constant. That last hypothesis is decisive: **Kuczma's theorem is the PARABOLIC case** — multiplier $1$, *no* Koenigs
coordinate, so the raw coordinate is the only one available and global convexity is the natural axiom. Theorem 3.1 is
the **hyperbolic** case $0<\lambda<1$. **The two regimes are disjoint**, neither implies the other, and it is wrong to
present Theorem 3.1 as "the same conclusion from a shorter interval". Honest claim: *a sharpening in the hyperbolic
regime — convexity on one bounded interval, in a canonically supplied coordinate, and symmetric in convex/concave;
Kuczma covers $\lambda=1$, where our argument has no analogue because $\psi$ does not exist.* Provenance
(`research/prior_art_round2.md` Part B): the 1965 paper is not digitised and was **not obtained at source** (statement
quoted via S. Finch, arXiv:2503.00579v3 (18 Mar 2025), p. 1, verified word-for-word against v3; Finch cites the
statement to [1,2,3] jointly = Kuczma 1965 (MR0199587), Kuczma 1968 pp. 163–174 (MR0228862), KCG 1990 pp. 67,
69–74, 93); the KCG 1990 convex-solution material is **Ch. 2** (pp. 51–95), not an
Abel chapter; **Kuczma 1968, pp. 163–174 could not be accessed.** That page range is *Finch's own citation for the
parabolic statement* ($\lim_{x\to0^+}f(x)/x=1$), alongside Kuczma 1965 and KCG 1990, so it is most likely the book's
treatment of the *same* theorem; no source advertises a hyperbolic version there. **Q4 remains open** — the pages
were not opened. (Independently, MZ, `mzbook2022` §3.3, cite the same book at pp. 114–118 and 118–121 for the
*difference-equation* material, a different part.) See Q4.

*Numerics (group 5).* At $(q,a)\in\{(0.5,0.8),(0.5,1.15),(0.75,1.2)\}$: $u$ affine to $10^{-20}$; for $T_{\mathrm{lin}}$
(§7.1) the defect $p$ is $1$-periodic to $10^{-18}$ with $p(0)=0$, $|p(0.5)|>10^{-4}$ — a solution whose Koenigs
coordinate is **not** convex on any interval of length $>1$.

---

## 4. The endpoint $q\to1$: convergence to the Szekeres regular iterate

**Definition 4.1 (the $q=1$ object).** For $1<a<e^{1/e}$ the map $f_{1,a}(y)=a^y$ has a lower fixed point
$L_1\in(1,e)$ with multiplier $\lambda_1=L_1\ln a\in(0,1)$; it is increasing and its immediate basin
contains $1$. Theorem 2.2 and Prop. 2.3 apply verbatim (they use only real-analyticity, a fixed point with
$0<\lambda<1$, and strict monotonicity on the basin), giving $\psi_1$ and
$$T_1(a,h):=\psi_1^{-1}\bigl(\lambda_1^h\psi_1(1)\bigr),$$
the **Szekeres/Koenigs regular iterate** of $y\mapsto a^y$ at $L_1$ — regular tetration in the sense of
Szekeres, *Regular iteration of real and complex functions*, Acta Math. **100** (1958), 203–258 — read at
source: it gives the *construction* and **no convexity criterion**, so it is cited here for $T_1$ only,
never for selection. Its domain is $(-1,\infty)$, since $f_{1,a}(0)=1=T_1(0)$ gives $T_1(-1)=0$. **This is not Kneser's
tetration**: Kneser's regime is $a>e^{1/e}$, where there is no real fixed point.

**Scope note (honest).** Regime (A) near $q=1$ is $e_q<a<a_+(q)$ with $e_q\to1$ and $a_+(q)\to e^{1/e}$, so the $q\to1$
limit of regime (A) is **$1<a<e^{1/e}$**, *not* Euler's interval $(e^{-e},e^{1/e})$: for $e^{-e}<a<1$ one has
$\lambda_1=L_1\ln a<0$, which is regime (B) (§7.2), where no real solution exists. The card's parenthetical
"$e^{-e}<a<e^{1/e}$" must be read as $1<a<e^{1/e}$.

**Lemma 4.2 (holomorphic dependence on $q$; PROVED).** Fix $a\in(1,e^{1/e})$; regard $q$ as a *complex* parameter, with
the principal logarithm in $\Phi_q$. There are $\delta,\rho>0$ such that on $\mathcal Q:=\{|q-1|\le\delta\}$: (1)
$(q,s)\mapsto\Phi_q^{-1}(s)$ is holomorphic near $(1,L_1\ln a)$, so $F(q,y):=\Phi_q^{-1}(y\Phi_q(a))$ is holomorphic on
$\mathcal Q\times\overline{D(L_1,2\rho)}$ with $F(1,y)=a^y$; (2) there are holomorphic $L(q)$ with $F(q,L(q))=L(q)$,
$L(1)=L_1$, and $\lambda(q)=\partial_yF(q,L(q))$, $\lambda(1)=\lambda_1$; (3) shrinking $\delta$,
$\lambda_*:=\inf_{\mathcal Q}|\lambda|$ and $\lambda^*:=\sup_{\mathcal Q}|\lambda|$ satisfy
$0<\lambda_*\le\lambda^*<\sqrt{\lambda_*}$.

*Proof.* (1) $G(q,s,z)=(1-q)z+q\ln z-s$ has $\partial_zG=(1-q)+q/z=1/L_1\neq0$ at $(1,L_1\ln a,L_1)$; the holomorphic
implicit function theorem gives $z=\Phi_q^{-1}(s)$ locally, with $\Phi_1^{-1}=\exp$, and for $y$ near $L_1$ and
$q\in\mathcal Q$ the argument $y\Phi_q(a)$ stays in that $s$-disc. (2) $H(q,L)=F(q,L)-L$ has
$\partial_LH(1,L_1)=\lambda_1-1\neq0$ as $\lambda_1<1$; apply the implicit function theorem again. (3) $\lambda$ is
continuous with $\lambda(1)=\lambda_1<\sqrt{\lambda_1}$, an open condition. $\square$

**Theorem 4.3 (uniform convergence of the Koenigs functions; PROVED).** There are $r,\delta>0$ such that
$\Psi(q,x):=\psi_q(L(q)+x)$ is **holomorphic in $(q,x)$ on $\{|q-1|\le\delta\}\times\overline{D(0,r)}$**.
Consequently the Schröder coefficients $c_n(q)$ (from $\Psi(q,x)=\sum_{n\ge1}c_n(q)x^n$, $c_1\equiv1$) are
holomorphic in $q$ with $c_n(q)\to c_n(1)$, and
$$\sup_{|x|\le r}\bigl|\psi_q(L(q)+x)-\psi_1(L_1+x)\bigr|=O(|q-1|)\qquad(q\to1).$$

*Proof.* Shrink $\delta$ so that $|L(q)-L_1|\le\rho/2$ on $\mathcal Q$; then
$\overline{D(L(q),R)}\subset\overline{D(L_1,2\rho)}$ for $R:=3\rho/2$, and the sup of the holomorphic
$F(q,\cdot)-L(q)$ over that compact set is a finite $M$, uniformly in $q$. Writing
$F(q,L(q)+x)-L(q)=\sum_{k\ge1}b_k(q)x^k$ with $b_1=\lambda(q)$, *Cauchy's* estimates give $|b_k(q)|\le M/R^k$,
whence for $|x|\le R/2$
$$\bigl|F(q,L(q)+x)-L(q)-\lambda(q)x\bigr|\le\sum_{k\ge2}\frac{M|x|^k}{R^k}\le K|x|^2,\qquad
K:=\frac{2M}{R^2}.$$
Fix $\theta\in(\lambda^*,\sqrt{\lambda_*})$ (Lemma 4.2(3)) and $r:=\min\{R/2,(\theta-\lambda^*)/K\}$. Then
$|F(q,L(q)+x)-L(q)|\le\lambda^*|x|+K|x|^2\le\theta|x|$ on $|x|\le r$, so $\overline{D(0,r)}$ is forward
invariant and $|x_n|\le\theta^n|x|$ for $x_n=F(q,\cdot)^{\circ n}(L(q)+x)-L(q)$. Exactly as in Theorem 2.2,
with $\Psi_n(q,x):=\lambda(q)^{-n}x_n$,
$$\bigl|\Psi_{n+1}(q,x)-\Psi_n(q,x)\bigr|\le\frac{Kr^2}{\lambda_*}\Bigl(\frac{\theta^2}{\lambda_*}\Bigr)^{n},
\qquad \frac{\theta^2}{\lambda_*}<1,$$
so $\Psi_n\to\Psi$ **uniformly in $(q,x)$**. Each $\Psi_n$ is holomorphic in $(q,x)$ (finitely many
compositions, divided by the nonvanishing $\lambda(q)^n$), so by the Weierstrass convergence theorem
$\Psi$ is holomorphic; a Cauchy estimate for $\partial_q\Psi$ on $\{|q-1|\le\delta/2\}$ gives the
$O(|q-1|)$ bound uniformly in $|x|\le r$, and $c_n(q)=\frac1{2\pi i}\oint\Psi(q,x)x^{-n-1}dx$ is
holomorphic in $q$. $\blacksquare$

**Remark 4.4 (the triangular system — the route the feasibility memo proposes).** For the coefficients
alone the conclusion is elementary: comparing $x^n$ in $\Psi(q,B(q,x))=\lambda(q)\Psi(q,x)$, where
$B(q,x)=F(q,L(q)+x)-L(q)$, gives the **triangular** system
$$c_n(q)\bigl(\lambda-\lambda^n\bigr)=\sum_{k=1}^{n-1}c_k(q)\,[B(q,\cdot)^k]_n\qquad(n\ge2),$$
whose right side involves only $c_1,\dots,c_{n-1}$ and $b_2,\dots,b_n$; each $b_k$ is holomorphic in $q$
(Lemma 4.2) and $\lambda-\lambda^n=\lambda(1-\lambda^{n-1})\neq0$ for $0<|\lambda|<1$, so by induction
$c_n$ is holomorphic in $q$ and $c_n(q)\to c_n(1)$. What this does **not** give is a *uniform* bound on the
$c_n$, i.e. a common radius of convergence — which is why the proof of Theorem 4.3 goes through the limit
formula instead. (Near $a_+(q)$, where $\lambda\to1$, the denominators degenerate; everything here is on
compacta of regime (A). Feasibility-memo risk R4.)

**Theorem 4.5 ($q\to1$; PROVED).** Fix $a\in(1,e^{1/e})$. For every compact $[c,d]\subset(-1,\infty)$,
$T_q(a,\cdot)$ is defined on $[c,d]$ for $q$ close enough to $1$ and
$$\sup_{h\in[c,d]}\bigl|T_q(a,h)-T_1(a,h)\bigr|=O(1-q)\qquad(q\to1^-);$$
in particular $T_q\to T_1$ locally uniformly on $(-1,\infty)$. *Sketch, not carried out here:* the same proof with $a$ as a second parameter in
Lemma 4.2 and the Cauchy estimates should give convergence locally uniformly in
$(a,h)\in(1,e^{1/e})\times(-1,\infty)$; that version is **asserted, not proved**.

*Proof.* Let $\sigma(q,\cdot)$ be the local inverse of $\Psi(q,\cdot)$. Since $\Psi(q,0)=0$,
$\partial_x\Psi(q,0)=1$ and $\partial_x\Psi\to\partial_x\Psi(1,\cdot)$ uniformly on $\overline{D(0,r/2)}$
(Cauchy), there is $r'\in(0,r/2]$ with $|\partial_x\Psi(q,x)-1|\le\frac12$ on $\overline{D(0,r')}$ for all
$q\in\mathcal Q$; so each $\Psi(q,\cdot)$ is injective there and its image contains $D(0,r'/4)$. From
$\Psi(1,\sigma(1,w))=w=\Psi(q,\sigma(q,w))$ and $|\partial_x\Psi(1,\cdot)|\ge\frac12$,
$$\tfrac12|\sigma(q,w)-\sigma(1,w)|\le\bigl|\Psi(1,\sigma(q,w))-\Psi(q,\sigma(q,w))\bigr|
\le\sup_{|x|\le r'}|\Psi(1,x)-\Psi(q,x)|=O(|q-1|)$$
uniformly for $|w|\le r'/4$, and $\sigma$ is holomorphic in $q$.

*Step 1 ($\psi_q(1)$).* Choose $N$ with $|f_{1,a}^{\circ N}(1)-L_1|<r/2$ (the real orbit of $1$ converges to $L_1$,
Lemma 2.1). By continuity in $q$ of finitely many compositions, $x_N(q):=F(q,\cdot)^{\circ N}(1) -L(q)$ is holomorphic
with $|x_N(q)|<r$ near $q=1$, so by (2.1) $\psi_q(1)=\lambda(q)^{-N}\Psi(q,x_N(q))$ is holomorphic in $q$ and equals
$\psi_1(1)+O(|q-1|)$.

*Step 2 (large $h$).* Choose $h_0$ with $\lambda^{*\,h_0}\sup_{\mathcal Q}|\psi_q(1)|<r'/4$. For $h\ge h_0$,
$T_q(a,h)=L(q)+\sigma(q,\lambda(q)^h\psi_q(1))$, a composition of maps each holomorphic in $q$ and each $O(|q-1|)$-close
to its $q=1$ value uniformly in $h\ge h_0$ — for $\lambda(q)^h$ use $|\lambda(q)^h-\lambda_1^h|\le
h\theta^{h-1}|\lambda(q)-\lambda_1|$ and $\sup_{h\ge h_0}h\theta^{h-1}<\infty$. For complex $q$, $\lambda(q)^h$ means
$e^{h\operatorname{Log}\lambda(q)}$ with $\lambda(q)$ near $\lambda_1>0$, and the bound is re-run as $\le
h(\lambda^*)^h|\operatorname{Log}\lambda(q)-\operatorname{Log}\lambda_1|$; same conclusion.

*Step 3 (descend by the exact inverse).* Given $[c,d]\subset(-1,\infty)$ pick $m$ with $c+m\ge h_0$ and induct downward
on $j=m,\dots,0$: the case $j=m$ is Step 2. For $j\ge1$ and $h\in[c+j,d+j]$ we have $h>0$, so $T_1(h)>T_1(0)=1$ ($T_1$
increases), and with the inductive hypothesis the values $T_q(h)$ lie in a fixed compact
$K_j\subset(1-\varepsilon,\infty)$ for $q$ near $1$; since $e_q\to1^-$, eventually $\min K_j>e_q$, so Lemma 1.1 allows
$T_q(h-1)=\Phi_q(T_q(h))/\Phi_q(a)$, and $T_q(h-1)\in J$ because $T_q(h)<L_2=f(L_2)$. The map
$(q,z)\mapsto\Phi_q(z)/\Phi_q(a)$ is holomorphic near $\{1\}\times K_j$ (as $\Phi_q(a)\to\ln a\neq0$), hence Lipschitz
there, so the $O(1-q)$ rate propagates to $[c+j-1,d+j-1]$. After $m$ steps we reach $[c,d]$; in particular $T_q$ is
defined there for $q$ near $1$. $\blacksquare$

**Remark 4.6 (what is proved; what is only numerical).** The **rate $O(1-q)$ is proved**; the implied constant is not
made explicit, and the *numerical values* of the limiting slope are **NUMERICAL**: at $h=0.5$,
$T_q-T_1\approx-0.117(1-q)$ for $a=1.2$ and $\approx-0.133(1-q)$ for $a=1.4$ (group 7). Theorem 4.5 also gives more than
convergence: $q\mapsto T_q(a,h)$ extends **holomorphically** across $q=1$ for each fixed $h>-1$, so
$\partial_qT_q(a,h)|_{q=1^-}$ exists — worth recording because the corresponding statement at $q=0$ (§6) is exactly what
is *not* available.

*Numerics (group 7).* $T_1(1)=a$, $T_1(2)=a^a$ to $10^{-20}$ at $a\in\{1.2,1.4\}$; the ratios
$(T_q(0.5)-T_1(0.5))/(1-q)$ agree to $10^{-2}$ over $q\in\{0.99,0.999,0.9999\}$.

---

## 5. The endpoint $q\to0$

**Proposition 5.1 (PROVED).** As $q\to0^+$: $a_+(q)=1+\dfrac{q}{e(1-q)}+O(q^2)$, and $e_q\to0^+$ with
$\alpha_qe_q=\ln(1/e_q)\to\infty$. So regime (A) degenerates to $0<a<1$: every fixed $a\in(0,1)$ lies in (A) for all
small $q$, while every fixed $a>1$ lies **outside** it ($a>a_+(q)$) for all small $q$.

*Proof.* By Thm. `thm:aplus`, $a_+$ is the unique solution of $\alpha(a_+-1)+\ln a_+=1/e$, $\alpha=\alpha_q\to\infty$.
With $\epsilon=a_+-1>0$: $\alpha\epsilon=1/e-\ln(1+\epsilon)\le1/e$, so $0<\epsilon\le1/(e\alpha)\to0$; feeding
$\ln(1+\epsilon)=O(\epsilon)=O(1/\alpha)$ back gives
$\epsilon=\frac1\alpha(\frac1e+O(1/\alpha))=\frac1{e\alpha}+O(\alpha^{-2})$, and $1/\alpha=q/(1-q)$,
$O(\alpha^{-2})=O(q^2)$. (Equivalently expand $a_+=W(\alpha e^{\alpha+1/e})/\alpha$ with $W(z)=\ln z-\ln\ln z+O(\ln\ln
z/\ln z)$; the direct argument is shorter and gives the same $O(q^2)$.) For $e_q$: $\Phi_q(e_q)=0$ reads $\alpha
e_q=-\ln e_q$, and if $e_q\ge c>0$ along a sequence $\alpha\to\infty$ the left side $\to\infty$ while the right is
$\le\ln(1/c)$. Finally $a_+(q)\to1$. $\square$

*Numerics (group 7):* at $q=10^{-3}$, $a_+=1.00036787951$ against $1+q/(e(1-q))=1.00036824769$, a discrepancy
$3.68\cdot10^{-7}$; discrepancy$/q^2$ is $0.37092,\,0.36818,\,0.36791$ at $q=10^{-2},10^{-3},10^{-4}$, so the $O(q^2)$
constant is $1/e$: $a_+(q)=1+\frac{q}{e(1-q)}-\frac{q^2}{e}+O(q^3)$.

**Proposition 5.2 (the $q=0$ data; PROVED).** Fix $a\in(0,1)$. As $q\to0^+$, $L(q)\to0^+$ with $\alpha_qL(q)\to\infty$,
and $\lambda(q)\to a$. *Proof.* $\ln L/L=C_q(a)=\alpha(a-1)+\ln a\to-\infty$, and on $(0,1)$ the increasing map
$L\mapsto\ln L/L$ tends to $-\infty$ only as $L\to0^+$; moreover $\alpha(1-a)L=\ln(1/L)+L\ln(1/a)\to\infty$, so $\alpha
L\to\infty$. Then $\Phi_q'(L)=(1-q)(1+1/(\alpha L))\to1$ and $\Phi_q(a)\to a$, so $\lambda=\Phi_q(a)/\Phi_q'(L)\to a$.
$\square$ At $q=0$ itself: $\Phi_0=\mathrm{id}$, $f_{0,a}(y)=ay$, $L=0$, $\lambda=a$, $\psi=\mathrm{id}$,
$T_0(a,h)=a^h$.

**Proposition 5.3 ($q\to0$; PARTIAL).** For fixed $a\in(0,1)$, $T_q(a,h)\to a^h$ pointwise in $h$; the gap is stated in
Remark 5.4(b). The convergence itself is at present only **NUMERICAL**, at rate $O(q)$, e.g.
$T_q(0.5,0.5)-\sqrt{0.5}=-0.2043\,q+O(q^2)$ on $q\in[0.005,0.2]$ (group 7).

**Remark 5.4 (why §4's proof does not transplant, and the exact missing estimate).** Theorem 4.5 rests on
Lemma 4.2: $L(q)$ stays in a *fixed compact* subset of $X$ and $\partial_z\Phi_q$ stays bounded away from
$0$ there. At $q\to0$ **both fail**: $L(q)\to0$, the boundary of $X$, and $\Phi_q'(x)=(1-q)+q/x$
degenerates near $x=0$; the normalization $\psi_q'(L(q))=1$ is imposed at a point escaping to the
boundary, and the radius $r$ of Theorem 4.3 collapses. Two routes remain, neither carried out here.
* **(a) Uniform Koenigs.** A $q$-uniform Koenigs estimate on a disc about $L(q)$ whose radius does **not** shrink
  with $L(q)$ — e.g. after rescaling $y\mapsto y/L(q)$, conjugating $f_{q,a}$ to $\tilde f_q(v)=f_{q,a}(L(q)v)/L(q)$
  with $\tilde f_q(1)=1$. The natural route; the bounds are not established.
* **(b) Compactness plus selection.** If (i) $\{T_q(a,\cdot)\}_{q\le q_0}$ is equicontinuous and locally uniformly
  bounded on compacta, and (ii) there is a **fixed** interval $J'$ of length $>1$ on which $h\mapsto\ln T_q(a,h)$ is
  convex for all small $q$, then any locally uniform subsequential limit $S$ satisfies $S(h+1)=aS(h)$, $S(0)=1$ with
  $\ln S$ convex on $J'$, and Lemma 1.1 of `wobble_selection.md` — applied in the $q=0$ Koenigs coordinate
  $\psi_0=\mathrm{id}$, where $u=\ln S$ — forces $S(h)=a^h$; a subsequence argument then gives full convergence.
  (ii) holds **numerically** on $J'=[0,2]$ at $a=0.5$ for $q\in\{0.05,0.01\}$ (group 7b) but is **false on all of
  $\mathbb R$**: at $(q,a)=(0.5,0.8)$, $\partial_h^2\ln T_q=-0.091<0$ at $h=-3$. So (ii) must be imposed on a
  *bounded* interval — what Theorem 3.1's length-$>1$ form allows, and what we cannot yet prove uniformly in $q$.

**Scope consequence (state this up front in the paper).** Since regime (A) shrinks to $(0,1)$, the family $T_q$ contains
ordinary exponentiation only for $a<1$. A global $q\to0$ statement — "$T_q$ interpolates $a^h$ for all $a>0$" — is
**false as stated**: for $a>1$ and small $q$, $f_{q,a}$ has no real fixed point and nothing in this file applies. That
would need Kneser-type input. (Memo risk R3.)

---

## 6. Rank-$3$ stationarity: the kink at $r=3$

Rank convention: $r=2+q\mapsto M_q$, $r=3+q\mapsto T_q$; both give $a^b$ at $r=3$ (at $q=1$ and $q=0$ respectively — the
latter for $a<1$ only, by §5).

**Proposition 6.1 (left tangent; PROVED — `no_go.md` Cor. 3.6 and Rem. 3.7, restated).** For Construction
A in its raw parametrization, $u_1(x)=\partial_q\Phi_q(x)|_{q=1}=\ln x-x$, and Cor. 3.6's tangent formula
gives
$$\partial_qM_q(a,b)\big|_{q=1^-}=a^{b}\bigl[b\,u_1(a)-u_1(a^{b})\bigr]=a^{b}\bigl(a^{b}-ab\bigr),$$
**nonzero off the second-strip locus $\mathcal L_2=\{a^b=ab\}$**. Cor. 3.6's *vanishing* conclusion is not
in force: it needs hypothesis (iv), $u_1=C\ln$, which Construction A does not satisfy (Rem. 3.7, "raw
clock"). No conflict — only the tangent formula is used. *(Verified to $10^{-6}$ at four $(a,b)$, group 10.)*

**Right tangent: NUMERICAL.** Richardson extrapolation in $q\in\{4,2,1\}\times10^{-3}$, with $b$ for $h$ and $a<1$ so
that (A) applies (§5):

| $(a,b)$ | $(0.5,0.5)$ | $(0.5,1.5)$ | $(0.8,0.5)$ | $(0.9,2.5)$ | $(0.3,0.7)$ |
|---|---|---|---|---|---|
| left $\partial_qM_q|_{q=1}$ (PROVED) | $+0.3232233$ | $-0.1401650$ | $+0.4422291$ | $-1.1384853$ | $+0.0949328$ |
| right $\partial_qT_q|_{q=0}$ (NUMERICAL) | $-0.203018$ | $+0.448079$ | $-0.038040$ | $+0.213300$ | $-0.425330$ |

**Answer to `no_go.md` Open Question 4: no — but the label matters.** **PROVED** is the left tangent and its
non-vanishing off $\mathcal L_2$. That both one-sided rank-derivatives exist, are finite, and differ with *opposite
signs* at all five points — so that $r\mapsto H_r(a,b)$ has a **kink at $r=3$**, as at $r=2$ — is **NUMERICAL**: the
existence of $\partial_qT_q|_{q=0^+}$ is exactly what §5 leaves open (contrast Remark 4.6, where the corresponding left
derivative at $q=1$ *is* proved to exist).

---

## 7. Two remarks

### 7.1 Raw-coordinate convexity does not select; the Hooshmand contrast

Let $T_{\mathrm{lin}}$ be the "$\mathrm{uxp}$ analogue": $T_{\mathrm{lin}}(h)=1+h(a-1)$ on $[0,1]$, extended by (R3)
upward and by (1.1) downward.

**Proposition 7.1 (PROVED).** Let $e_q<a<a_+(q)$.
1. $f_{q,a}'(1)=\Phi_q(a)/\Phi_q'(a)<1$.
2. $T_{\mathrm{lin}}$ is affine on $[0,1]$ and strictly convex on each $[n,n+1]$ with $n\ge1$; its corner at each integer
   $n\ge1$ is exactly
   $$T_{\mathrm{lin}}'(n^+)-T_{\mathrm{lin}}'(n^-)=(a-1)\,\bigl(f_{q,a}^{\circ(n-1)}\bigr)'(a)\,
   \bigl(f_{q,a}'(1)-1\bigr),$$
   which is $>0$ for $a<1$, $<0$ for $a>1$, and $0$ iff $a=1$. So $T_{\mathrm{lin}}$ is not $C^1$, hence
   not real-analytic, for $a\neq1$.
3. For $e_q<a<1$: $T_{\mathrm{lin}}$ is convex on $[0,\infty)$ and differs from $T_q(a,\cdot)$. **Hence
   plain convexity in $h$ does not select $T_q$** — the rank-$3$ analogue of Prop. `prop:sharpness`(4).
4. For $1<a<a_+(q)$: $T_{\mathrm{lin}}$ is **neither convex nor concave** on any interval containing an
   integer $n\ge1$ in its interior. **So the raw-coordinate Hooshmand theorem has no analogue there:** the
   deformation splits Hooshmand's regime.

*Proof.* (1) $\Phi_q(a)-\Phi_q'(a)=(1-q)(a-1)+q(\ln a-1/a)$ has $a$-derivative $(1-q)+q(1/a+1/a^2)>0$, so it is strictly
increasing in $a$. At $a=a_+(q)$ the fixed point is $L=e$, so $\Phi_q(a_+)=\Phi_q(e)/e=(1-q)+q/e$ while
$\Phi_q'(a_+)=(1-q)+q/a_+$, and $a_+<e$ (if $a_+\ge e$ then $C_q(a_+)\ge\alpha_q(e-1)+1>1/e$, contradicting Thm.
`thm:aplus`). Hence $\Phi_q(a_+)<\Phi_q'(a_+)$ and therefore $\Phi_q(a)<\Phi_q'(a)$ for every $a<a_+(q)$; divide by
$\Phi_q'(a)>0$ and use $f_{q,a}'(1)=\Phi_q(a)/\Phi_q'(f(1))$ with $f(1)=a$. (2) On $[n,n+1]$, $T_{\mathrm{lin}}=f^{\circ
n}\circ\ell$ with $\ell$ affine and $f$ strictly convex increasing (Lemma 1.1), hence $f^{\circ n}$ strictly convex
increasing **for $n\ge1$** ($f^{\circ0}=\mathrm{id}$ gives the affine piece). The one-sided derivatives are $(f^{\circ
n})'(1)(a-1)$ and $(f^{\circ(n-1)})'(a)(a-1)$, and $(f^{\circ n})'(1)=(f^{\circ(n-1)})'(a)f'(1)$; the sign follows from
(1) and $(f^{\circ(n-1)})'>0$. (3) Convex on each $[n,n+1]$ with upward corners is convex on $[0,\infty)$; and
$T_{\mathrm{lin}}\neq T_q$ since $T_q$ is real-analytic (Prop. 2.6). An axiom that $T_{\mathrm{lin}}$ satisfies cannot
single out $T_q$. (4) Downward corners contradict convexity; strict convexity inside contradicts concavity. $\square$

**NUMERICAL complements (groups 6, 6b).** $T_q(a,\cdot)$ is convex on $[-6,10]$ at
$(q,a)\in\{(0.5,0.8),(0.25,0.9),(0.75,0.9)\}$, concave at $(0.5,1.15)$; corners $+0.149,+0.037,+0.009$ and
$-0.047,-0.033,-0.025$ respectively, matching Prop. 7.1(2) to $10^{-10}$. $T_{\mathrm{lin}}$ is **not** convex on
$(-1,0)$ ($T''_{\mathrm{lin}}(-0.7)=-0.078$ at $(0.5,0.8)$). There is in any case no conflict with Kuczma 1965, which is
the *parabolic* regime (Remark 3.4). The live raw-coordinate competitor is **Hooshmand 2006**, whose general-base
theorem ($0<a\neq1$) imposes "$T'$ nondecreasing or nonincreasing on $(-1,0)$" — convex **or** concave on a unit
interval, the same axiom shape as Theorem 3.1(3) — and picks $T_{\mathrm{lin}}$ (*per-base hypotheses unverified at
source*), which is $C^1$ but not real-analytic: **the Hooshmand phenomenon survives the deformation** for $a<1$ and is
destroyed for $a>1$ (Prop. 7.1(4)). Theorem 3.1 and the Hooshmand-type theorem are the same Theorem A read in two
coordinates, selecting two different objects.

### 7.2 Regime (B): mandatory phase, and the $\cos^2$ identification

Let $a_-(q)<a<e_q$, so $\lambda=-\rho$ with $0<\rho<1$ (Prop. 1.3). Here $f=f_{q,a}$ is strictly **decreasing** on $X$
(Lemma 1.1), so still injective; Theorem 2.2 applies (it needs only $0<|\lambda|<1$), and (2.1) with Prop. 2.3 goes
through verbatim up to sign bookkeeping: in $\psi'(y)=\lambda^{-n}\psi'(f^{\circ n}(y))(f^{\circ n})'(y)$ both factors
have sign $(-1)^n$, so $\psi'>0$ and $\psi$ is again increasing and injective on the basin, with $\psi(1)>0$ (here
$L<e_q<1$).

Here $J$ is again the immediate basin of $L$, an interval on which $f$ is injective: $f$ decreasing makes $f^{\circ2}$
increasing, so Lemma 2.1's monotone-orbit argument applies to $f^{\circ2}$ and delivers the basin; $1\in J$ (the forward
orbit of $1$ converges to $L$ — NUMERICAL, group 8), whence $\psi(1)>0$.

**Proposition 7.2 (no real solution; PROVED).** There is **no** continuous $T:I\to J\setminus\{L\}$, on an interval $I$
with $I+1\subseteq I$ as in (R3), with $T(h+1)=f_{q,a}(T(h))$. *Proof.* $w=\psi\circ T$ would be continuous, real and
nonvanishing on the interval $I$, hence of constant sign; but $w(h+1)=\lambda w(h)$ with $\lambda<0$ reverses it.
$\square$ *(Sharper than "no real-analytic flow": no* continuous *one either; cf. checkpoint §43.)*

Take instead the **minimal-winding branch** $\lambda^h:=\rho^he^{i\pi h}$ (the principal branch,
$\operatorname{Log}\lambda=\ln\rho+i\pi$) and $T_q(a,h):=\psi^{-1}(\rho^he^{i\pi h}\psi(1))$.

**Proposition 7.3 (the phase and the $\cos^2$ identification; PROVED *given* (W)).** Here (W) is the
**well-definedness** hypothesis that $\psi^{-1}$ is single-valued along the spiral $h\mapsto\rho^he^{i\pi h}\psi(1)$
— equivalently, that the continuation in $h$ through the explicit inverse (1.1) never meets the logarithmic cut.
(W) is one of the two gaps listed in Prop. 7.4, is **not proved here**, and is verified numerically in group 8;
granted it, the identities below are exact, not numerical. For that branch
$\psi(T_q(a,h))=\rho^he^{i\pi h}\psi(1)$ with $\psi(1)>0$, so
$$\bigl|\psi(T_q(a,h))\bigr|=\rho^h\psi(1),\qquad \arg\psi(T_q(a,h))=\pi h\pmod{2\pi},$$
$T_q(a,\cdot)$ is real at integers with $T(1)=a$, and $Z(h)=e^{i\pi h}$ is the continuous homomorphism
$(\mathbb R,+)\to U(1)$ with $Z(1)=-1$ of minimal winding. Moreover
$$\Bigl|\frac{1+Z(h)}{2}\Bigr|^{2}=\frac{1+\cos\pi h}{2}=\cos^{2}\!\Bigl(\frac{\pi h}{2}\Bigr).$$
*Proof.* The first display is Definition-chasing plus Prop. 2.3 as adapted above; the second is
$|1+e^{i\theta}|^2=2+2\cos\theta$. $\square$
So the checkpoint's $\cos^2$ (§50–§53) and the swap-matrix lift are not heuristics: they are the
**argument of the Koenigs coordinate**, and "minimal winding $\pi$ versus $(2k+1)\pi$" is a genuine
selection question.

**Proposition 7.4 (minimal-winding uniqueness; PARTIAL).** Every solution has $\psi(T(h))=\rho^he^{i\pi h}P(h)\psi(1)$
with $P$ $1$-periodic, $P(0)=1$; the branches $e^{i(2k+1)\pi h}$ are the cases $P=e^{2\pi ikh}$. If $P$ extends to a
$1$-periodic **entire** function bounded on $\mathbb C$ — or, more weakly, $|P(h)|=o(e^{2\pi|\operatorname{Im}h|})$ in
**both** directions (strictly weaker as a *growth* condition, equivalent only as a *selection axiom*: Rem. 0.4 of
`wobble_selection.md`) — then $P\equiv1$, as $\zeta=e^{2\pi ih}$ turns $P$ into a function holomorphic on $\mathbb C^*$
with two removable singularities. **Gap** (identical to the paper's Theorem B): one must show the competitors really are
holomorphic in $h$ on the required region, and that $\psi^{-1}$ is single-valued along the spiral $\rho^he^{i\pi
h}\psi(1)$. *Looks routine;* **not done.** A one-sided bound kills only one family, and the side matters: $|e^{2\pi
ik(x+iy)}|=e^{-2\pi ky}$, so a bound as $\operatorname{Im}h\to+\infty$ — axiom (K$^+$) of `wobble_selection.md`, the
upper half-strip — kills $k<0$, and a bound as $\operatorname{Im}h\to-\infty$ kills $k>0$. Theorem 3.1 has **no**
analogue in (B): $\ln|\psi\circ T|$ is still affine, but convexity of a modulus says nothing about an argument, so
real-variable selection is dead.

*Numerics (group 8), $q=0.5$, $a\in\{0.05,0.2,0.4,0.55\}$:* $T(1)=a$, $T(2)=f(a)$ to $10^{-20}$ (real at integers); the
inverse recurrence through the branch-safe (1.1) holds to $10^{-20}$; $\arg\psi(T(h))=\pi h$,
$|\psi(T(h))|=\rho^h\psi(1)$ exactly ($a=0.2$: $L=0.39039$, $T(0.5)=0.365400+0.310724i$).

---

## 8. Scope: what this file does **not** cover

* **$a>a_+(q)$ (the Kneser regime).** $f_{q,a}$ has **no real fixed point**, so there is no Koenigs
  coordinate and nothing in §§2–7 applies. This is the honest boundary of the "attracting-regime third
  strip", and the paper should be titled and framed around it.
* **$a=a_+(q)$ (parabolic, $\lambda=1$, $L=e$).** A Fatou coordinate $\vartheta$ replaces $\psi$; not
  treated here (cf. paper §3, §9). This is also the regime of Kuczma 1965 (Remark 3.4).
* **$a\le a_-(q)$ (regime (C)).** Below $a_-(q)$ there is an attracting $2$-cycle $\{p,r\}$ with
  $p\Phi_q(p)=r\Phi_q(r)$ (Rem. `prop:period-doubling`), so $f^{\circ2}$ has an attracting fixed point and
  §2 applied to $f^{\circ2}$ makes the **even**-height strip canonical; missing is a canonical half-step
  interpolating a *swap*. A remark, not a theorem. *(NUMERICAL, group 9: at $q=0.5$, $a=0.9\,a_-$ gives
  $\{0.3100984,0.1586672\}$, $\lambda_2=0.95394$.)*
* **$a=e_q$** (degenerate, $f$ constant) and **$a=1$** (Remark 3.3).

---

## 9. Summary of what is proved, and under what hypotheses

| Statement | Status | Hypotheses used |
|---|---|---|
| Lemma 1.1 ($f$ strictly monotone, convex; exact inverse) | PROVED | $q\in(0,1)$; convexity needs $a>e_q$ |
| Prop. 1.2–1.3, Cor. 1.4 (regime map; $\lambda$ increasing onto $(-\infty,1)$) | PROVED | principal branch; $0<a<a_+(q)$ |
| Lemma 2.1 (the basin, and $1\in J$) | PROVED | (A): $e_q<a<a_+(q)$ |
| Thm. 2.2 (Koenigs) | PROVED (classical) | $f$ real-analytic, $0<|\lambda|<1$. Exact theorem numbers in Milnor / KCG **to verify at source** |
| Prop. 2.3 ($\psi$ injective on $J$; $\psi(J)$ an open interval) | PROVED | needs $f$ **injective** on $J$ — Lemma 1.1 |
| Prop. 2.5 (exact $h$-domain; $h_{\min}=h_e-1$) | PROVED | (A), $a\neq1$ |
| Prop. 2.6 ($T_q$ solves (R3); analytic; monotone) | PROVED | (A) |
| **Thm. 3.1** (selection) | PROVED | (A), $a\neq1$; $T$ continuous with values in $J\setminus\{L\}$; convexity/concavity on an interval of length $>1$ (or $=1$ with one-endpoint differentiability). Reduces to Lemma 1.1 / Thm. A of `wobble_selection.md` |
| **Thm. 4.5** ($q\to1$, rate $O(1-q)$) | PROVED | $1<a<e^{1/e}$ fixed; compacta of $(-1,\infty)$; constant not explicit |
| Prop. 5.1 ($a_+(q)$ expansion; $e_q\to0$) | PROVED | $q\to0^+$ |
| Prop. 5.3 ($T_q\to a^h$) | **PARTIAL** | $0<a<1$; missing estimate identified in Rem. 5.4 |
| Prop. 6.1 (left tangent $a^b(a^b-ab)$) | PROVED | `no_go.md` Cor. 3.6 tangent formula only, **not** its vanishing conclusion (Rem. 3.7) |
| Right tangent $\partial_qT_q|_{q=0}$, and the kink at $r=3$ | **NUMERICAL** | Richardson in $q$; existence of the derivative is not proved |
| Prop. 7.1 (kink formula; convexity does not select; no Hooshmand analogue for $a>1$) | PROVED | (A) |
| Convexity/concavity of $T_q$ itself in $h$ | **NUMERICAL** | grids, group 6 |
| Prop. 7.2 (no real solution in (B)); Prop. 7.3 (phase, $\cos^2$) | PROVED | (B): $a_-(q)<a<e_q$ |
| Prop. 7.4 (minimal winding) | **PARTIAL** | needs holomorphy of the competitors and single-valuedness of $\psi^{-1}$ along the spiral |

**In one sentence.** *In the attracting orientation-preserving regime $e_q<a<a_+(q)$ the local dynamics of $f_{q,a}$
supplies a canonical coordinate $\ln|\psi|$ in which the regular third strip is affine, so one bounded interval of
convexity of length $>1$ selects it; the family converges to Szekeres regular tetration as $q\to1$ at rate $O(1-q)$,
degenerates to $0<a<1$ as $q\to0$, and has no counterpart above $a_+(q)$.*

---

## 10. Open questions

> *Update 2026-08-26 (card 4561ae2f, `theorems/third_strip_order.md`, refereed):* in the natural
> coordinates ($h\mapsto T_q(a,h)$ or $\Phi_q\circ T_q$ — equivalent up to a unit shift) **no
> finite convexity order selects** the Koenigs iterate (Thm. 5.1 there: $T_q$ is the flow of
> $V=\ln\lambda\cdot\psi/\psi'$, and every $k$-convexity axiom admits an open set of real-analytic
> impostors, window $\asymp(|\ln\lambda|/2\pi)^{k+1}$); in the Koenigs coordinate the least order is
> exactly $1$ (Theorem 3.1 above is sharp in that sense). The "order shifts by one under
> deformation" phenomenon of the factorial is rank-$\le2$ only. Bonus, PROVED: for $1<a<a_+(q)$,
> $T_q$ is strictly concave on its whole domain (upgrades §7.1's NUMERICAL claim). Caution, from the
> referee round: $\eta'=(\psi/\psi')'$ does **not** converge at infinity — it is asymptotically
> periodic in $\ln y$ with mean $\ln\kappa/\ln\lambda$ — and $T_q(a,\cdot)$ is **not** convex on
> all of $\mathbb R$ for every $e_q<a<1$ (fails at $(q,a)=(0.99,0.999)$).

1. **(Q1, the $q\to0$ gap.)** Prove Prop. 5.3. Either route of Remark 5.4 would do; (a) — a Koenigs
   estimate uniform under $L(q)\to0$, e.g. after the rescaling $y\mapsto y/L(q)$ — looks the more robust,
   and would also yield the right rank-tangent of §6, turning the rank-$3$ kink from NUMERICAL into PROVED.
2. **(Q2, uniformity in $a$ up to $a_+(q)$.)** All $q\to1$ estimates are on compacta of (A); as
   $a\uparrow a_+(q)$ the Schröder denominators $\lambda-\lambda^n$ degenerate. Is there a uniform statement
   up to the parabolic boundary, matched to a Fatou coordinate? (Also where Kuczma 1965 lives — see Q4.)
3. **(Q3, Prop. 7.4.)** Close the holomorphy gap in minimal-winding uniqueness, or find a real-variable
   substitute for regime (B). Theorem 3.1 provably has none.
4. **(Q4, Kuczma 1968 at source.)** Kuczma 1965 is settled (parabolic; Remark 3.4). What is **not**
   settled is whether **Kuczma 1968, pp. 163–174** contains a *hyperbolic* ($0<f'(0)<1$) convex-solution
   theorem; `research/prior_art_round2.md` could not obtain those pages, and neither did the 2026-08-26
   verification pass. Evidence to date points the other way: that page range is Finch's own citation for the
   *parabolic* statement, alongside Kuczma 1965 and KCG 1990, and no source advertises a hyperbolic version
   there (`literature/citation_verification.md` §9). **If one exists it is the real
   competitor for Theorem 3.1** and must be checked before submission.
5. **(Q5, regime (C).)** Is there a canonical odd half-step joining the two branches of the $2$-cycle?
   Checkpoint Candidate 7 calls the swap-matrix derivation "a formal object", and that judgement stands.
6. **(Q6, Lean.)** Koenigs/Schröder existence is not in Mathlib. A *real* Koenigs theorem on an interval via the
   uniform limit $\lambda^{-n}(f^{\circ n}-L)$ — the convergence estimate of Thm. 2.2, which uses no complex analysis,
   though analyticity and uniqueness would still have to be assumed — is a plausible 400–800-line development, and
   Theorem 3.1 *given* $\psi$ is then ~30 lines reusing `Hyperops.periodic_convexOn_const`. **Formalize Theorem 3.1
   conditionally on a `Koenigs` hypothesis bundle, not the existence theorem.**

---

**Bibliography.** `research/prior_art_round2.md` has ready-to-paste entries for `kuczma1965` (Bull. Acad. Polon. Sci.
**13** (1965) 645–648, MR0199587), `szekeres1958` (Acta Math. **100** (1958) 203–258) and `koenigs1884`; none is in
`paper/refs.bib` yet.