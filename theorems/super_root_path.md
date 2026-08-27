# The super-root path: $\mathrm{sroot}_h$ for real height $h\in(0,\infty]$, its endpoints, and non-monotone transcendence

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** 271aca42  **Date:** 2026-08-26 (revised after referee round 1)
**Referee round 1 (2026-08-26).** `theorems/super_root_path_REFEREE.md`, verdict: *all four headline results
survive; four breakages, all in commentary rather than in a headline.* **BROKEN** were Prop. 2.6's "$R<0$ for
$h<0$" parenthetical and its converse (§2, now Rem. 2.6a + a restated necessary condition), Thm. 2.8's
propagation identity (two terms dropped; corrected and re-verified), and Rem. 5.3's $\ell(\infty)=1$ at $q<1$
(now $\le1$, with $=1$ **[OPEN]**). Ten *holds-with-fix* items are incorporated: the $W_0$ branch in Thm. 1.3,
the $t>0$ scope of Thm. 1.2, Lemma 2.3's uniformity presented as proved *here*, the narrowed $h<0$ scope
(Rem. 0.2, Prop. 2.5), the analyticity clause in Prop. 2.6, group 3's coverage, Thm. 3.4's local uniformity,
Rem. 4.7(1)'s conditionality, §5.1's $\lambda\ne0$ proviso, and §6.1's "growth, not shrinking". Every referee
number quoted below was independently reproduced before being quoted.
**Status.** §1 (log coordinates, the nested-$W$ family, $W_\infty$, $y^{1/y}$) **PROVED** (with one
**[CITED]** classical attribution for Euler's tower — record corrected at the Euler Archive
(E489); the Eisenstein lower-endpoint attribution remains **[CITED-unverified]**). §2 (base-monotonicity): $\partial_aM_q>0$ and the
ordering of *integer* iterates **PROVED**; the reduction of the real-$h$ statement to the unit window $h\in(0,1]$
**PROVED**; the failure at $h<0$ **PROVED** at $h=-1$ (explicit counterexample) and at $h=-2,-3,\dots$ for
$q<1$, **[NUMERICAL]** at non-integer $h<0$; the negative result Rem. 2.6a ($D$ is not positive on the whole
basin) **PROVED** at $q=1$; the real-$h$ statement of (A) itself **[NUMERICAL]**. §3 (existence/uniqueness/domain/continuity of $\mathrm{sroot}^{(q)}_h$) **PROVED conditionally on the
monotonicity of §2**. §4 (endpoints $h=1,2,\infty$, the deformed nesting) **PROVED**. §5 (transcendence table,
non-monotonicity, the $0$-th fiber) **PROVED** at $h\in\{0,1,2,\infty\}$, **[OPEN]** at $h=3$. §6 numerics (all 11 test groups pass). §7 summary and the five open points.
**Domain limitation, stated once and in force everywhere.** Everything about *real* $h$ lives on the **attracting
window** $e_q<a<a_+(q)$ of `theorems/third_strip.md` §2, because that is where the Koenigs coordinate exists. That
window is narrow and does **not** contain $a=2$: $a_+(0.2)=1.0741$, $a_+(0.5)=1.1921$, $a_+(0.8)=1.3302$,
$a_+(1)=e^{1/e}=1.4447$ (`theorems/self_root.md` Rem. 5.5, which states in terms this file adopts that *the Koenigs
harness cannot be used at base $a=2$*). Integer-height statements are free of this restriction.
**Sources (cited, not reproved).** `theorems/third_strip.md` §1–§3 (regime map, Lemma 1.1, Prop. 1.3, Lemma 2.1,
Thm. 2.2, Prop./Def. 2.3–2.6, Thm. 3.1); `theorems/third_strip_order.md` §1–§2 (Lemma 1.1, Prop. 2.1 — the strip is an
autonomous flow; **note $\eta'$ is log-periodic, Prop. 3.4(2), so no regular-variation argument is used here**);
`theorems/self_root.md` Prop. 2.2, Thm. 2.3, §2.6, Thm. 5.4, Cor. 6.3, Prop. 6.4, Rem. 5.5;
`theorems/inverse_structure.md` §5.1 (the $\mathcal E(W)$ table), §5.3 (third super-root **[OPEN]**), §5.6
($\mathcal K_3=\mathcal E(W)$, Thm. 5.4; the rational rank-inverse, Rem. 5.5); `theorems/deformed_factorial.md`
Lemma 0.1. **Numerics.** `tests/test_super_root_path.py` (mpmath, 25 dps), reusing the `Koenigs` harness of
`tests/test_third_strip.py`. **Tags** as in `no_go.md`: **[PROVED]**, **[NUMERICAL]**, **[OPEN]**, **[CITED]**.

---

## 0. Conventions and the object

$X:=\mathbb R_{>0}$, $q\in(0,1]$, and (`paper/NOTATION.md`)
$$\Phi_q(x)=(1-q)x+q\ln x,\quad\alpha=\frac{1-q}q,\quad M_q(a,b)=\Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr),\quad
f_{q,a}(y):=M_q(a,y),$$
with $\Phi_1=\ln$, $M_1(a,b)=a^b$, $e_q=W(\alpha)/\alpha$ ($e_1=1$), $a_\pm(q)$ the bifurcation curves,
$L=L(q,a)$ the principal fixed point of $f_{q,a}$ and $\lambda=f_{q,a}'(L)$ its multiplier. $T_q(a,\cdot)$ is the
**regular (Koenigs) third strip** of `third_strip.md` Def. 2.4,
$$T_q(a,h)=\psi_a^{-1}\bigl(\lambda_a^{\,h}\psi_a(1)\bigr),\qquad T_q(a,0)=1,\quad T_q(a,h+1)=f_{q,a}\bigl(T_q(a,h)\bigr),$$
defined for $e_q<a<a_+(q)$ and all $h\ge0$ (Prop. 2.5(1)). At $q=1$, $T_1(a,h)$ is regular tetration and
$T_1(a,n)={}^{n}a$.

**Definition 0.1 (the super-root path).** For $h>0$ and $y$ in the range of $a\mapsto T_q(a,h)$,
$$\boxed{\ \mathrm{sroot}^{(q)}_h(y):=\text{the base }a\in\bigl(e_q,a_+(q)\bigr)\text{ with }T_q(a,h)=y\ }$$
and $\mathrm{sroot}^{(q)}_\infty(y):=$ the base $a$ with $L(q,a)=y$. At $q=1$ and integer $h$ this is the classical
$h$-th super-root: the $a$ with $a\uparrow\uparrow h=y$. We write $\mathrm{sroot}_h:=\mathrm{sroot}^{(1)}_h$.

**Remark 0.2 (why $h>0$).** $T_q(a,0)=1$ for every $a$: the fiber over $y=1$ is the whole window and every other
fiber is empty (§5.4). And for $h<0$ the map $a\mapsto T_q(a,h)$ is *decreasing*, not increasing. What is
**PROVED** is $h=-1$ (Prop. 2.5) and, through Prop. 2.4(2), $h=-2,-3,\dots$ — for $q\in(0,1)$, where those
heights are in the $h$-domain. Non-integer $h<0$ is **[NUMERICAL]** only: $R(-0.25),R(-0.5),R(-0.75)<0$ at
$q\in\{0.5,0.9,1\}$, $a=1.05$ (e.g. $q=0.9$: $-0.581,-1.414,-2.607$).

---

## 1. Log coordinates: the nested-$W$ family, and why the $\infty$-th super-root is elementary

### 1.1 The classical nesting

**Definition 1.1.** $N_0(t):=t$ and $N_n(t):=t\,e^{N_{n-1}(t)}$ for $n\ge1$, so
$N_1(t)=te^t$, $N_2(t)=te^{te^t}$, …: $N_n$ carries **$n$ exponentials**. On $t>0$ each $N_n$ is a strictly
increasing bijection $(0,\infty)\to(0,\infty)$ (induction: a product of positive increasing functions), so
$W_n:=N_n^{-1}$ is well defined there; $W_0=\mathrm{id}$ and $W_1=W$ is Lambert's function.

**Theorem 1.2 (log-coordinate identification; PROVED).** Let $a>0$, $t=\ln a$, $n\ge1$. Then
$$\ln\bigl(a\uparrow\uparrow n\bigr)=N_{n-1}(t),\qquad\text{hence}\qquad
\boxed{\ \mathrm{sroot}_h=\exp\circ\,W_{h-1}\circ\ln\ }\quad(h\in\mathbb N_{\ge1})$$
on the range where $W_{h-1}$ is defined. **Def. 1.1 restricts to $t>0$**, so for finite $h\ge2$ the boxed
identity is a statement about $y>1$ (the $q<1$ rows of the table in §6.1 with $y<1$ are computed in the
$\Phi_q$ form of Thm. 4.5, and the $\log$ form must not be imported there); $y^{1/y}$ at $h=\infty$ needs no
such restriction. In particular $\mathrm{sroot}_1=\mathrm{id}$,
$\mathrm{sroot}_2(y)=e^{W(\ln y)}=\ln y/W(\ln y)$, and $\mathrm{sroot}_3$ inverts $t\,e^{te^t}=\ln y$.

*Proof.* Induction on $n$. $n=1$: $\ln a=t=N_0(t)$. Step:
$\ln(a\uparrow\uparrow(n{+}1))=\ln\bigl(a^{a\uparrow\uparrow n}\bigr)=(a\uparrow\uparrow n)\ln a
=t\exp\bigl(\ln(a\uparrow\uparrow n)\bigr)=t\,e^{N_{n-1}(t)}=N_n(t)$. Inverting
$y=a\uparrow\uparrow h$ then reads $\ln y=N_{h-1}(\ln a)$, i.e. $\ln a=W_{h-1}(\ln y)$. The two special cases are
$W_0=\mathrm{id}$ and $N_1(t)=te^t$; the last is Definition 1.1 at $n=2$ and is exactly the equation of
`inverse_structure.md` §5.3. $\blacksquare$

### 1.2 The infinite nesting inverts *elementarily*

**Theorem 1.3 (the $\infty$-th level; PROVED).** Suppose $N_n(t)\to T$ (finite). Then $T$ solves $T=te^{T}$, so
$$\boxed{\ W_\infty(T)=T\,e^{-T}\ }\qquad\text{and}\qquad
\boxed{\ \mathrm{sroot}_\infty(y)=y^{1/y}\ }$$
on the range of $y\mapsto$ the tower's value. Moreover $N_\infty(t)=-W(-t)$: the *forward* map is the transcendental
one and its inverse is elementary — the reversal that drives §5.

*Proof.* $N_n(t)=te^{N_{n-1}(t)}$; both sides converge, and $s\mapsto te^s$ is continuous, so $T=te^T$, i.e.
$t=Te^{-T}$, which is $W_\infty(T)$ because $N_\infty(t)=T$. For the super-root, put $T=\ln y$ in
Theorem 1.2's inverted form: $\ln a=W_\infty(\ln y)=(\ln y)e^{-\ln y}=(\ln y)/y$, so $a=y^{1/y}$. Finally
$Te^{-T}=t\iff(-T)e^{-T}=-t\iff -T=W_0(-t)$, on the **principal branch**: for $t\in(0,1/e)$ the equation
$(-T)e^{-T}=-t$ has two real roots, and the tower's limit is the one with $T\le1$, i.e. $-T\in[-1,0)$, which is
exactly the range of $W_0$. The other root is the *repelling* fixed point: at $t=0.2$,
$-W_0(-0.2)=0.2591711018$ while $-W_{-1}(-0.2)=2.542641358>1$. $\blacksquare$

**Convergence range [CITED] (Euler half) / [CITED-unverified] (Eisenstein half).** The tower $a\uparrow\uparrow\infty$ converges exactly for
$a\in[e^{-e},e^{1/e}]$, with limit $L\in[1/e,e]$, and $a\mapsto L$ is an increasing bijection between those
intervals; $\mathrm{sroot}_\infty=y^{1/y}$ maps $[1/e,e]$ onto $[e^{-e},e^{1/e}]$. Attribution: L. Euler, *De
formulis exponentialibus replicatis*, Acta Academiae Scientiarum Imperialis Petropolitanae, vol. **1777:I**
(volume year 1777, published 1778), 38–60 (Eneström E489; presented to the St. Petersburg Academy 12 June 1777,
answering a question of Condorcet), for the upper endpoint $e^{1/e}$ and the value $y^{1/y}$; the lower endpoint
$e^{-e}$ is usually credited to Eisenstein (1844), commonly cited as J. Reine Angew. Math. (Crelle) **28** (1844),
49–52. The Euler attribution and record are now verified at the Euler Archive (E489,
`scholarlycommons.pacific.edu/euler-works/489`; see `literature/citation_verification.md` §5); the Eisenstein
volume and pages could not be confirmed, so that lower-endpoint attribution — not the mathematics — remains
**[CITED-unverified]**. The mathematics needed
downstream is *not* taken on trust: on the sub-range $1<a<e^{1/e}$ used in this file it is `third_strip.md`
Lemma 2.1(3) + Prop. 2.5(1) at $q=1$, which is **PROVED** there. (Only the half $a\in(1,e^{1/e})$, i.e. the
orientation-preserving regime (A), is used; $[e^{-e},1)$ is regime (B) and out of scope.)

---

## 2. Base-monotonicity (question A)

Throughout §2, $q\in(0,1]$ and $e_q<a<a_+(q)$, so $\Phi_q(a)>0$, $f=f_{q,a}$ is strictly increasing and convex,
$0<\lambda<1$ (`third_strip.md` Lemma 1.1, Prop. 1.3), and $T_q(a,h)$ is defined for all $h\ge0$ (Prop. 2.5(1)).

**Proposition 2.1 (the base derivative of $M_q$; PROVED).** For $a>0$, $a\ne e_q$, and $x\in\mathbb R$, with
$y=M_q(a,x)$,
$$\boxed{\ \partial_aM_q(a,x)=\frac{x\,\Phi_q'(a)}{\Phi_q'(y)}\ }\qquad\text{so}\qquad
\operatorname{sign}\partial_aM_q(a,x)=\operatorname{sign}x .$$
In particular $a\mapsto f_{q,a}(x)$ is strictly increasing for every $x>0$ — and strictly *decreasing* for $x<0$.

*Proof.* Differentiate $\Phi_q(y)=x\Phi_q(a)$ in $a$ at fixed $x$: $\Phi_q'(y)\partial_ay=x\Phi_q'(a)$, and
$\Phi_q'>0$ on $X$ (`third_strip.md` §0). $\blacksquare$

**Proposition 2.2 (integer heights are strictly ordered; PROVED).** Let $e_q<a<b<a_+(q)$. Then
$f_{q,a}^{\circ n}(1)<f_{q,b}^{\circ n}(1)$ for every $n\ge1$; i.e. $T_q(a,n)<T_q(b,n)$. *No* interpolation,
Koenigs coordinate or attracting regime is used: only $\Phi_q(a),\Phi_q(b)>0$, so the statement holds for all
$a<b$ in $(e_q,\infty)$ — in particular at $a=2$, where the Koenigs harness is unavailable (Rem. 5.5 of
`self_root.md`).

*Proof.* Induction. $n=1$: $f_{q,a}(1)=a<b=f_{q,b}(1)$. Step: all iterates are $>0$, so with
$y_n:=f_{q,b}^{\circ n}(1)>0$,
$$f_{q,a}^{\circ(n+1)}(1)=f_{q,a}\bigl(f_{q,a}^{\circ n}(1)\bigr)<f_{q,a}(y_n)<f_{q,b}(y_n)=f_{q,b}^{\circ(n+1)}(1),$$
the first inequality by the induction hypothesis and $f_{q,a}$ strictly increasing (Lemma 1.1, $a>e_q$), the second
by Prop. 2.1 at $x=y_n>0$. $\blacksquare$

**Lemma 2.3 (analytic dependence on the base; PROVED).** On $\{(a,y):e_q<a<a_+(q),\,y\in J_a\}$ the Koenigs
function $\psi_a(y)$, and hence $L(a),\lambda(a),\psi_a^{-1}$ and $T_q(a,h)$, are real-analytic jointly in all their
arguments.

*Proof.* $L(a)=e^{-W(-C_q(a))}$ and $\lambda(a)=g(L(a))$ are compositions of real-analytic maps
(`third_strip.md` Prop. 1.3). The convergence estimate of `third_strip.md` Thm. 2.2 is stated there for a
**fixed** $f$, with constants $K,\theta,r$ attached to one $a$; the uniformity in $a$ is therefore **proved
here**, not quoted. It is two lines: on a compact $K\subset(e_q,a_+(q))$ the three quantities entering the
estimate — $\lambda(a)$, the bound on $f_{q,a}''$ near $L(a)$, and the radius of the disc of holomorphy — are
continuous in $a$, hence uniformly bounded; so one may fix $\theta_K:=\max_{a\in K}\theta(a)<1$ with
$\theta_K^2<\min_{a\in K}\lambda(a)$ and then $r_K>0$ with $K_{\!*}r_K\le\theta_K-\max_K\lambda$, and the
estimate holds with these constants for every $a\in K$. Consequently $\psi_{a,n}(y)=\lambda_a^{-n}(f_{q,a}^{\circ n}(y)-L_a)\to\psi_a(y)$ **locally
uniformly in $(a,y)$**, complexified. Each $\psi_{a,n}$ is jointly holomorphic; by Weierstrass so is the limit.
$\psi_a'>0$ (Prop. 2.3(ii) there) gives the inverse by the analytic implicit function theorem, and $\lambda>0$
makes $\lambda^h$ analytic in $(a,h)$. $\blacksquare$

**Notation.** $R(h):=\partial_aT_q(a,h)$, $\mu(h):=f_{q,a}'\bigl(T_q(a,h)\bigr)=\Phi_q(a)/\Phi_q'(T_q(a,h+1))>0$,
$\beta(h):=(\partial_af_{q,a})\bigl(T_q(a,h)\bigr)=T_q(a,h)\Phi_q'(a)/\Phi_q'(T_q(a,h+1))>0$ (Prop. 2.1, $T>0$).

**Proposition 2.4 (the transport of $R$, and the reduction to one unit window; PROVED).**
1. $R(0)=0$, and $R(h+1)=\mu(h)R(h)+\beta(h)$ for every $h$ in the domain.
2. Hence $R(h)\ge0\Rightarrow R(h+1)>0$, and $R(h)\le 0\Rightarrow R(h-1)<0$.
3. **Consequently: $R>0$ on $(0,\infty)$ $\iff$ $R>0$ on $(0,1]$.** (And $R(n)>0$ for integer $n\ge1$, with the
   closed form $R(n)=\sum_{k=0}^{n-1}\beta(k)\prod_{j=k+1}^{n-1}\mu(j)>0$ — Prop. 2.2 again, quantitatively.)

*Proof.* (1) $T_q(a,0)=1$ for all $a$; differentiate $T(h+1)=f_{q,a}(T(h))$ in $a$ by the chain rule, legitimate by
Lemma 2.3. (2) Both $\mu,\beta>0$; the second statement is the first read backwards,
$R(h-1)=(R(h)-\beta(h-1))/\mu(h-1)$. (3) ($\Leftarrow$) every $h>1$ is $h_0+n$ with $h_0\in(0,1]$, $n\ge1$; apply (2)
$n$ times. ($\Rightarrow$) trivial. The closed form is the solution of the affine recursion from $R(0)=0$. $\blacksquare$

**Proposition 2.5 (base-monotonicity is FALSE for $h<0$; PROVED).** For $h=-1$,
$$T_q(a,-1)=f_{q,a}^{-1}(1)=\frac{\Phi_q(1)}{\Phi_q(a)}=\frac{1-q}{\Phi_q(a)}\qquad
\bigl(\text{cf. Thm. 2.5 of }\texttt{inverse\_structure.md}\bigr),$$
where the "cf." is deliberate: that theorem is stated for $q\in(0,1)$ and $b\ne1$, whereas the computation above
is valid for every $q\in(0,1]$ and every $a$ in the window (at $a=1$ it gives $T\equiv1$, consistently).
which for $q\in(0,1)$ is **strictly decreasing** in $a$ on $(e_q,a_+(q))$, with
$R(-1)=-(1-q)\Phi_q'(a)/\Phi_q(a)^2<0$ (at $q=1$ it degenerates to the constant ${}^{-1}a=0$, so monotonicity fails
there too, non-strictly — and there $h=-1$ is not an interior point but exactly the **left endpoint**
$h_{\min}$ of the $h$-domain, `third_strip.md` Prop. 2.5(4), since $\lim_{y\to0^+}\psi(y)$ is finite; below it
the Koenigs harness leaves $X$ and returns meaningless values, e.g. $T_1(1.05,-1.5)=-4.09$ and
$T_1(1.05,-2)$ complex). So the
correct statement of (A) is confined to $h>0$; the sign of $R$ flips exactly at the degenerate height $h=0$, where
$R(0)=0$. (At $q=1$ this is the classical $ {}^{-1}a=0$ degeneration, whose $\Phi_q$-regularization is
$(1-q)/\Phi_q(a)\to0$.)

*Proof.* $f_{q,a}^{-1}(z)=\Phi_q(z)/\Phi_q(a)$ (`third_strip.md` (1.1)) at $z=1$; $\Phi_q(1)=1-q>0$ and
$a\mapsto\Phi_q(a)$ is strictly increasing and positive. $\blacksquare$

**Proposition 2.6 (the generator criterion; PROVED).** The regular strip is the autonomous flow
$\partial_hT_q(a,h)=V_a\bigl(T_q(a,h)\bigr)$ of the vector field
$$V_a(y):=\ln\lambda_a\cdot\frac{\psi_a(y)}{\psi_a'(y)}\qquad(\text{`third\_strip\_order.md` Prop. 2.1}),$$
which is the unique **analytic-at-$L$** solution of the **Julia equation**
$V_a\circ f_{q,a}=f_{q,a}'\cdot V_a$ with $V_a'(L)=\ln\lambda_a$. (The regularity clause is not decorative: if
$\alpha_{\mathrm{Ab}}$ is the Abel function and $p$ is $1$-periodic then $V_a\cdot(p\circ\alpha_{\mathrm{Ab}})$
solves the same equation — the wobble of Rem. 4.7(2).) Put $D(y):=\partial_aV_a(y)$. Then, with $E(\tau,h):=\exp\int_\tau^hV_a'(T_q(a,\sigma))\,d\sigma>0$,
$$\boxed{\ R(h)=\int_0^hD\bigl(T_q(a,\tau)\bigr)\,E(\tau,h)\,d\tau\ }$$
Consequently: **if $D>0$ on the *forward* orbit $\{T_q(a,\tau):\tau\ge0\}$ then $R(h)>0$ for every $h>0$.**
Run backwards the same formula would give $R(h)<0$ for $h<0$ — but only under the *extra* hypothesis that $D>0$
on the **backward** orbit $\{T_q(a,\tau):\tau<0\}$, a disjoint set; and that hypothesis is **false** (Rem. 2.6a).
Conversely, $R>0$ for all $h>0$ forces only $R'(0)=D(1)\ge0$ — a **necessary condition, non-strict, at the single
point $y=1$**, not a converse: $T_q(a,0)=1$ for every $a$, so quantifying over $a$ still reaches no other point
of the basin.

*Proof.* $T=\psi^{-1}(\lambda^h\psi(1))$ gives $\partial_hT=(\ln\lambda)\lambda^h\psi(1)/\psi'(T)
=(\ln\lambda)\psi(T)/\psi'(T)=V_a(T)$. Julia: differentiating $\psi\circ f=\lambda\psi$ gives
$\psi'(f)f'=\lambda\psi'$, so $V(f(y))=\ln\lambda\,\lambda\psi(y)f'(y)/(\lambda\psi'(y))=f'(y)V(y)$.
Differentiating $\partial_hT=V_a(T)$ in $a$ (legitimate by Lemma 2.3) gives the linear ODE
$\partial_hR=D(T(h))+V_a'(T(h))R(h)$ with $R(0)=0$ (Prop. 2.4(1)); variation of constants is the boxed formula.
$\blacksquare$

**Remark 2.6a ($D$ is *not* positive on the whole basin; PROVED at $q=1$, NUMERICAL in general — a negative
result constraining (O1)).** At $q=1$ the file's own Prop. 2.5 gives $T_1(a,-1)={}^{-1}a=0$ for **every** $a$,
i.e. $R(-1)=0$ exactly, and $R(0)=0$. If $D$ were $>0$ on the backward orbit, the boxed formula would give
$R(-1)=\int_0^{-1}D\,E\,d\tau<0$ (as $E>0$). Hence $D\circ T$ **changes sign** on $\tau\in(-1,0)$. (The one
analytic caveat is that $h=-1$ is the left endpoint $h_{\min}$ of the $h$-domain at $q=1$, `third_strip.md`
Prop. 2.5(4), so the formula is used up to the boundary; what the tests check is the robust half — that
$a\mapsto T_1(a,-1)$ really is the constant $0$, to $6.2\times10^{-23}$ at $a=1.05,1.15,1.30$.) Directly, and
independently of that caveat, $D$ has a zero and changes sign at every $(q,a)$ examined (group 3b):

| $q$ | $a$ | zero of $D$ | $D$ below it | $D$ above it |
|---|---|---|---|---|
| $1$ | $1.05$ | $y=0.8894656864$ | $D(0.5)=-7.6486$ | $D(1)=+2.2304$ |
| $1$ | $1.10$ | $y=0.8340844586$ | $D(0.5)=-3.2340$ | $D(1)=+1.6716$ |
| $1$ | $1.30$ | $y=0.7176350086$ | $D(0.5)=-0.66522$ | $D(1)=+0.92059$ |
| $0.9$ | $1.05$ | $y=0.7210305797$ | $D(0.5)=-1.4570$ | $D(0.999)=+1.9183$ |
| $0.5$ | $1.05$ | $y=0.3714963620$ | $D(0.25)=-0.22369$ | $D(0.999)=+1.2497$ |

So the target of (O1) must be **$D>0$ on the forward orbit only** ($y$ between $1$ and $L$), not on the basin
$J$. Every zero found lies strictly *below* the forward orbit, which never leaves $[\min(1,L),\max(1,L)]$.

**Proposition 2.7 ($D>0$ at the fixed point; PROVED).** For every $q\in(0,1]$ and $e_q<a<a_+(q)$,
$$D\bigl(L(a)\bigr)=\frac{-\ln\lambda}{1-\lambda}\cdot\bigl(\partial_af_{q,a}\bigr)(L)
=\frac{-\ln\lambda}{1-\lambda}\cdot\frac{L\,\Phi_q'(a)}{\Phi_q'(L)}\;>\;0 ,$$
so $D>0$ on a neighbourhood of $L$; and $\partial_aL(a)=D(L)/(-\ln\lambda)=\partial_af_{q,a}(L)/(1-\lambda)>0$,
recovering `third_strip.md` Prop. 1.3(i) ($a\mapsto L$ increasing) from the generator.

*Proof.* Differentiate the Julia equation $V_a(f_{q,a}(y))=f_{q,a}'(y)V_a(y)$ in $a$ at the **fixed** point
$y=L(a)$ of the *current* $a$ (so $f(L)=L$, $V_a(L)=0$, $V_a'(L)=\ln\lambda$, $f'(L)=\lambda$):
$$D(L)+V_a'(L)\,\partial_af_{q,a}(L)=\bigl(\partial_af_{q,a}'\bigr)(L)\,V_a(L)+f_{q,a}'(L)\,D(L)
\ \Longrightarrow\ D(L)(1-\lambda)=-\ln\lambda\cdot\partial_af_{q,a}(L),$$
and $\ln\lambda<0$, $\lambda<1$, $\partial_af_{q,a}(L)=L\Phi_q'(a)/\Phi_q'(L)>0$ by Prop. 2.1 with $x=L>0$. The
second identity is $\partial_a$ of $V_a(L(a))=0$: $D(L)+V_a'(L)\partial_aL=0$. $\blacksquare$

**Theorem 2.8 (base-monotonicity; NUMERICAL for real $h>0$).** *Claim:* for every $q\in(0,1]$ and every real
$h>0$, $a\mapsto T_q(a,h)$ is strictly increasing on $(e_q,a_+(q))$.
**Status.** **PROVED** for $h\in\mathbb N$ (Prop. 2.2), for $h=\infty$ (Prop. 2.7 / `third_strip.md` Prop. 1.3(i)),
and — given the unit window $h\in(0,1]$ — for all $h>0$ (Prop. 2.4(3)). **NUMERICAL** on $(0,1]$: test group 2 of
`tests/test_super_root_path.py` scans $41$-point grids of $a$ across $[1.02\,e_q,\,0.98\,a_+(q)]$ at
$q\in\{0.5,0.9,1\}$ and $h\in\{0.25,0.5,1.5,2.5,3,7\}$ (3 bases $\times$ 6 heights $\times$ 41 points, all
increments $>0$; smallest observed increment $2.121\times10^{-3}$, at $q=1$, $h=0.25$). Groups 3 and 3b check the
mechanism directly: $D(y)=\partial_aV_a(y)>0$ at sampled $y$ **on the forward orbit**, on both halves of the
window, and $D<0$ strictly below it (Rem. 2.6a). **What is missing for a proof**: the
sign of $D$ *away from* $L$ **on the forward orbit** (Rem. 2.6a rules out asking for more).
Prop. 2.7 gives it at $L$ only. Differentiating the Julia equation
$V_a(f_{q,a}(y))=f_{q,a}'(y)V_a(y)$ in $a$ **at fixed $y$** gives the correct transport of $D$ along the orbit,
$$D\bigl(f(y)\bigr)=f'(y)\,D(y)+\bigl(\partial_af_{q,a}'\bigr)(y)\,V_a(y)
-V_a'\bigl(f(y)\bigr)\cdot\bigl(\partial_af_{q,a}\bigr)(y),\qquad
\bigl(\partial_af_{q,a}\bigr)(y)=\frac{y\,\Phi_q'(a)}{\Phi_q'(f(y))} .$$
(Verified at $q=0.5$, $a=1.05$: at $y=1.1$ the left side is $1.472187582$ and the right side agrees to all
printed digits, with $\partial_af=1.12834$ and $\partial_af'=1.30504$; dropping the last two terms — i.e.
setting $\partial_af\equiv1$, $\partial_af'\equiv0$ — gives $1.389917109$, and is wrong even at $y=1$, where
$\partial_af(1)=1$ but $\partial_af'(1)=1.26146\ne0$: $1.271616547$ against the true $1.354663626$.)
This is an **affine** first-order recursion with the *positive* coefficient $f'>0$, so it runs in **both**
directions; what fails is not the recursion but the propagation of a **sign** — the two inhomogeneous terms
$(\partial_af')V$ and $-V'(f)(\partial_af)$ have no fixed sign, so a positive $D$ at $L$ does not survive being
pulled back through them. Rem. 2.6a shows the pull-back genuinely does turn $D$ negative below the orbit.
**Do not** attempt to close this by a regular-variation argument on $\eta'$: `third_strip_order.md` Prop. 3.4(2)
shows $\eta'$ is **log-periodic**, not convergent.

*Numerics (groups 3 and 3b).* On the **$a>1$ half**: $D(y)>0$ at all $24$ sampled $(q,a,y)$, $q\in\{0.5,0.9,1\}$,
$a\in\{1.05,1.10\}$, $y\in\{1,1.05,1.15,1.25\}$; smallest value $D=1.142$ (at $q=0.5$, $a=1.10$, $y=1$).
On the **$a<1$ half** $e_q<a<1$ (which exists for every $q<1$ and where the forward orbit runs *down* from $1$
to $L(a)<1$), $D>0$ on the whole orbit segment $[L,1]$ as well: $42$ points, three bases per $q$ at
$q\in\{0.5,0.9\}$, with $\min D=1.28803$ at $(q,a)=(0.5,0.891786)$. (Independently, at the referee's bases:
$\min D=1.351$ at $(0.5,0.75)$, $1.284$ at $(0.5,0.85)$, $2.585$ at $(0.5,1.02\,e_q)$, $3.04$–$3.87$ at
$q=0.9$.) So the tested set covers **both** halves
of the window — but only the forward orbit. Group 3b records the complementary negative finding of Rem. 2.6a:
below the orbit $D$ changes sign. Note $V_a$ changes sign at $L$; $D$ changes sign well below it, at a point the
forward orbit never reaches.

---

## 3. Existence, uniqueness, domain, continuity (question B)

**Theorem 3.1 (the fiber of $T_q(\cdot,h)$; PROVED where marked).** Fix $q\in(0,1]$ and $h>0$, and let
$\Theta^-_q(h):=\lim_{a\downarrow e_q}T_q(a,h)$, $\Theta^+_q(h):=\lim_{a\uparrow a_+(q)}T_q(a,h)$ (both exist,
monotonically, by Thm. 2.8).
1. **PROVED for $h\ge1$** (**NUMERICAL** for $0<h<1$): $\Theta^-_q(h)=e_q$.
2. **PROVED:** $\Theta^+_q(h)\le e$, indeed $T_q(a,h)<L(q,a)<e$ for all $a>1$, $h\ge0$; and $\Theta^+_q(1)=a_+(q)$.
3. **Given Thm. 2.8** (and (1), so unconditionally only for $h\ge1$)**:** $a\mapsto T_q(a,h)$ is a strictly
   increasing real-analytic **bijection** $\bigl(e_q,a_+(q)\bigr)\to\bigl(\Theta^-_q(h),\Theta^+_q(h)\bigr)
   =\bigl(e_q,\Theta^+_q(h)\bigr)$.

*Proof.* (1) For $h\ge1$ write $T_q(a,h)=f_{q,a}\bigl(T_q(a,h-1)\bigr)$. For $e_q<a<1$ the map $h\mapsto T_q(a,h)$
decreases from $1$ to $L(a)$ (`third_strip.md` Prop. 2.6(3)), so $T_q(a,h-1)\in[L(a),1]$, and $L(a)\to e_q>0$ as
$a\downarrow e_q$ (Prop. 1.3(i) there); hence for $a$ near $e_q$ the argument lies in the fixed compact
$[e_q/2,1]\subset X$. On that compact $f_{q,a}(y)=\Phi_q^{-1}(y\Phi_q(a))\to\Phi_q^{-1}(0)=e_q$ **uniformly** as
$a\downarrow e_q$, because $\Phi_q(a)\to0$ and $\Phi_q^{-1}$ is continuous. (2) For $1<a<a_+(q)$,
$h\mapsto T_q(a,h)$ increases to $L\in(1,e)$ (Lemma 2.1(3), Prop. 2.6(2)–(3) there), so $T_q(a,h)<L<e$; letting
$a\uparrow a_+$ preserves $\le e$. $\Theta^+_q(1)=\lim a=a_+(q)$. (3) Strict monotonicity is Thm. 2.8, analyticity
is Lemma 2.3, continuity plus the two limits give the image. $\blacksquare$

**Corollary 3.2 (the super-root path; PROVED given Thm. 2.8).** For $h>0$ the equation $T_q(a,h)=y$ has
**exactly one** solution $a=\mathrm{sroot}^{(q)}_h(y)$ in $(e_q,a_+(q))$ when $y\in(e_q,\Theta^+_q(h))$ and **none**
otherwise; $\mathrm{sroot}^{(q)}_h$ is strictly increasing, and
$$(h,y)\longmapsto\mathrm{sroot}^{(q)}_h(y)\ \text{ is real-analytic on }\ \{(h,y):h>0,\ e_q<y<\Theta^+_q(h)\},$$
with $\partial_y\mathrm{sroot}^{(q)}_h(y)=1/\partial_aT_q(a,h)>0$. *Proof.* Thm. 3.1(3) for existence/uniqueness;
the analytic implicit function theorem applied to $F(a,h)=T_q(a,h)-y$, whose $\partial_aF>0$ (Thm. 2.8) and which is
jointly real-analytic (Lemma 2.3), for the rest. $\blacksquare$

**Proposition 3.3 ($T_q\to L$ uniformly on compacts; PROVED).** Let $K\subset(e_q,a_+(q))$ be compact. Then
$$\sup_{a\in K}\bigl|T_q(a,h)-L(q,a)\bigr|\ \le\ C_K\,\lambda_K^{\,h}\xrightarrow[h\to\infty]{}0,
\qquad \lambda_K:=\max_{a\in K}\lambda(a)<1 .$$
*Proof.* $T_q(a,h)-L=\psi_a^{-1}(\lambda^h\psi_a(1))-\psi_a^{-1}(0)$. By Lemma 2.3, $(a,w)\mapsto\psi_a^{-1}(w)$ is
jointly real-analytic on a neighbourhood of $K\times\{0\}$; shrink to $K\times[-\delta,\delta]$ with
$|\partial_w\psi_a^{-1}|\le C_1$ there. $|\psi_a(1)|\le C_2$ on $K$ by continuity and compactness, and
$\lambda(a)\le\lambda_K<1$ (Prop. 1.3 gives $\lambda<1$ on $(e_q,a_+)$, continuous), so
$|\lambda^h\psi_a(1)|\le\delta$ for $h\ge h_0(K)$ and then the bound is $C_1C_2\lambda_K^h$; enlarge $C_K$ to cover
$h<h_0$. $\blacksquare$

**Theorem 3.4 (continuity of the path at $h=\infty$; PROVED given Thm. 2.8).** For every $y$ in the interior of
the range of $a\mapsto L(q,a)$, i.e. $y\in(e_q,e)$,
$$\mathrm{sroot}^{(q)}_h(y)\ \xrightarrow[h\to\infty]{}\ \mathrm{sroot}^{(q)}_\infty(y)=M_q\bigl(y,\tfrac1y\bigr),$$
and the convergence is **locally uniform in $y$**. *Proof.* Write $a_\infty:=M_q(y,1/y)$, which by Thm. 4.3 below is the unique
$a\in(e_q,a_+(q))$ with $L(q,a)=y$. Fix $\varepsilon>0$ small enough that
$K:=[a_\infty-\varepsilon,a_\infty+\varepsilon]\subset(e_q,a_+(q))$. Since $a\mapsto L$ is strictly increasing
(Prop. 1.3(i)), $L(a_\infty-\varepsilon)<y<L(a_\infty+\varepsilon)$, with a strict gap $\eta>0$. By Prop. 3.3 there
is $h_1$ with $\sup_K|T_q(\cdot,h)-L|<\eta$ for $h\ge h_1$, whence
$T_q(a_\infty-\varepsilon,h)<y<T_q(a_\infty+\varepsilon,h)$; strict monotonicity in $a$ (Thm. 2.8) then puts the
unique root $\mathrm{sroot}^{(q)}_h(y)$ inside $K$. $\blacksquare$

*Local uniformity.* For $Y\Subset(e_q,e)$ compact, $\{a_\infty(y):y\in Y\}$ is compact (Thm. 4.3 is a
homeomorphism), so a single $\varepsilon$ works for all $y\in Y$, and
$\eta_Y:=\min_{y\in Y}\min\{y-L(a_\infty(y)-\varepsilon),\,L(a_\infty(y)+\varepsilon)-y\}>0$ by continuity and
compactness; Prop. 3.3's bound is already uniform on the corresponding compact set of bases, so one $h_1$ serves
all of $Y$. $\blacksquare$

*(Without Thm. 2.8 the same argument still gives: **some** solution of $T_q(a,h)=y$ lies within $\varepsilon$ of
$a_\infty$ for all large $h$ — existence and convergence survive; only uniqueness needs monotonicity.)*

---

## 4. The endpoints, and the deformed nesting (question C)

**Proposition 4.1 ($h=1$: the identity; PROVED).** $T_q(a,1)=a$, so $\mathrm{sroot}^{(q)}_1=\mathrm{id}$ on
$(e_q,a_+(q))$. *Proof.* `third_strip.md` Prop. 2.6(1). $\blacksquare$

**Theorem 4.2 ($h=2$: the second-strip self-root; PROVED).** For every $q\in(0,1]$ and every $a>0$,
$$T_q(a,2)=M_q(a,a)=\Phi_q^{-1}\bigl(S_q(a)\bigr),\qquad S_q(a)=a\,\Phi_q(a)=(1-q)a^2+q\,a\ln a,$$
so on the window $\mathrm{sroot}^{(q)}_2$ is exactly the **principal self-root $\rho_{2+q}$** of
`self_root.md` Thm. 2.3 — the solution of $(1-q)a^2+qa\ln a=\Phi_q(y)$, equation (2.4) there:
$$\boxed{\ \mathrm{sroot}^{(q)}_2=\rho_{2+q}\big|_{(e_q,\,\Theta^+_q(2))}\ }$$
and the restriction lands on the **principal** branch because $a_q^\ast<e_q$ (`self_root.md` Prop. 2.2(3)), i.e.
the whole attracting window lies to the right of the fold. At $q=1$ this is $\rho_2(y)=e^{W(\ln y)}$, matching
Theorem 1.2.

*Proof.* $T_q(a,2)=M_q(a,T_q(a,1))=M_q(a,a)$ by the defining recursion — an integer-height identity, valid for
every interpolation and every $a>0$ (this is exactly the mechanism of `self_root.md` Thm. 5.4, which needs no
Koenigs coordinate; hence also $T_q(2,2)=M_q(2,2)=4$, off-window). Then $\Phi_q(M_q(a,a))=a\Phi_q(a)=S_q(a)$ is
Def. 2.1 there, and inverting $T_q(a,2)=y$ is inverting $S_q(a)=\Phi_q(y)$, which is Thm. 2.3 there. $\blacksquare$

**Remark 4.2a (the path is *not* the height-$\tfrac12$ strip).** `self_root.md` Prop. 6.4 proves
$\rho_{2+q}\ne T_q(\cdot,\tfrac12)$ — the deformed power law $M_q(M_q(a,b),c)=M_q(a,bc)$ that makes
$\rho_{1+q}=M_q(\cdot,\tfrac12)$ (Cor. 6.3 there) has **no** analogue one rank up. So the $h$-parameter of this
file and the "root as a fractional power" of one rank down are genuinely different deformations; the super-root
path inverts *height*, not *scalar*.

**Theorem 4.3 ($h=\infty$: the fixed-point endpoint; PROVED).** For $e_q<a<a_+(q)$, $T_q(a,h)\to L(q,a)$
(Prop. 3.3), and $a\mapsto L$ is a strictly increasing real-analytic bijection $(e_q,a_+(q))\to(e_q,e)$ whose
inverse is
$$\boxed{\ \mathrm{sroot}^{(q)}_\infty(y)=M_q\Bigl(y,\frac1y\Bigr)=\Phi_q^{-1}\!\left(\frac{\Phi_q(y)}{y}\right)
=\frac1\alpha W\!\bigl(\alpha\,y^{1/y}e^{\alpha}\bigr),\qquad\alpha=\frac{1-q}q ,\ }$$
the last form placing it in $\mathcal K_3=\mathcal E(W)$ (`inverse_structure.md` §5.1 table and Thm. 5.4). At
$q=1$ ($\alpha\to0$) it degenerates to the classical $\mathrm{sroot}_\infty(y)=y^{1/y}$ of Theorem 1.3.

*Proof.* $L$ is the fixed point: $M_q(a,L)=L$, i.e. $\Phi_q(L)=L\,\Phi_q(a)$, so
$\Phi_q(a)=\tfrac1L\Phi_q(L)$ and $a=\Phi_q^{-1}\bigl(\tfrac1L\Phi_q(L)\bigr)=M_q(L,\tfrac1L)$ by definition of
$M_q$ — i.e. the $h=\infty$ super-root is the **first-slot inverse of $M_q$ at the reciprocal scalar**
(`self_root.md` Prop. 6.2(2)). Bijectivity and $L(e_q)=e_q$, $L(a_+)=e$ are `third_strip.md` Prop. 1.3(i)
(restricted from $(0,a_+)$ to $(e_q,a_+)$). The $W$-form is the table entry
$M_q(a,b)=W\bigl(\alpha a^be^{\alpha ab}\bigr)/\alpha$ at $(a,b)=(y,1/y)$, where $\alpha ab=\alpha$. $\blacksquare$

### 4.4 The deformed nesting: $\ln\rightsquigarrow\Phi_q$, $\exp\rightsquigarrow\Phi_q^{-1}$

**Definition 4.4.** $N^{(q)}_0(\gamma):=\gamma$ and $N^{(q)}_n(\gamma):=\gamma\cdot\Phi_q^{-1}\bigl(N^{(q)}_{n-1}(\gamma)\bigr)$
for $n\ge1$; $W^{(q)}_n:=\bigl(N^{(q)}_n\bigr)^{-1}$. At $q=1$, $\Phi_1^{-1}=\exp$ and this is Definition 1.1.

**Theorem 4.5 (the identification, integer $h$; PROVED).** For every $q\in(0,1]$, every $a>e_q$ and every integer
$h\ge1$, with $\gamma:=\Phi_q(a)>0$,
$$\Phi_q\bigl(T_q(a,h)\bigr)=N^{(q)}_{h-1}(\gamma),\qquad\text{hence}\qquad
\boxed{\ \mathrm{sroot}^{(q)}_h=\Phi_q^{-1}\circ W^{(q)}_{h-1}\circ\Phi_q\ }$$
on the range. The card's guess is therefore **confirmed**, with $\ln\rightsquigarrow\Phi_q$ *and*
$\exp\rightsquigarrow\Phi_q^{-1}$ — the deformation acts on **both** coordinates, not only on the outer one.

*Proof.* $u_h:=\Phi_q(T_q(a,h))$. The recursion $T(h)=M_q(a,T(h-1))$ reads $u_h=\Phi_q(a)\,T(h-1)
=\gamma\,\Phi_q^{-1}(u_{h-1})$, and $u_1=\Phi_q(a)=\gamma=N^{(q)}_0(\gamma)$; induction gives
$u_h=N^{(q)}_{h-1}(\gamma)$. (Base check at $h=0$: $u_0=\Phi_q(1)=1-q$ and
$\gamma\Phi_q^{-1}(1-q)=\gamma\cdot1=\gamma=u_1$ ✓.) Inverting $y=T_q(a,h)$ gives
$\Phi_q(a)=W^{(q)}_{h-1}(\Phi_q(y))$. $\blacksquare$

**Corollary 4.6 (the two endpoints, re-derived from the nesting; PROVED).**
1. $h=2$: $N^{(q)}_1(\gamma)=\gamma\,\Phi_q^{-1}(\gamma)=S_q\bigl(\Phi_q^{-1}(\gamma)\bigr)$, so $W^{(q)}_1$
   inverts $\gamma\mapsto\gamma\Phi_q^{-1}(\gamma)$ and Theorem 4.5 reproduces Theorem 4.2 exactly. At $q=1$,
   $N_1^{(1)}(t)=te^t$ and $W^{(1)}_1=W$.
2. $h=\infty$: if $N^{(q)}_n(\gamma)\to U$ then $U=\gamma\Phi_q^{-1}(U)$, so
   $$\boxed{\ W^{(q)}_\infty(U)=\frac{U}{\Phi_q^{-1}(U)}\ }\qquad\text{and}\qquad
   \mathrm{sroot}^{(q)}_\infty(y)=\Phi_q^{-1}\!\Bigl(\frac{\Phi_q(y)}{y}\Bigr)=M_q\bigl(y,\tfrac1y\bigr),$$
   reproducing Theorem 4.3; at $q=1$, $W^{(1)}_\infty(U)=Ue^{-U}$, Theorem 1.3. The elementarity of $W_\infty$ at
   every $q$ is visible here: dividing by $\Phi_q^{-1}$ is one operation, whereas $N^{(q)}_\infty$ inverts it.

**Remark 4.7 (does the identification persist at intermediate $h$? — the honest answer).** Three separate claims
must be kept apart.
1. **Tautologically yes.** Setting $N^{(q)}_s:=\Phi_q\circ T_q(\cdot,s+1)\circ\Phi_q^{-1}$ for real $s>-1$ defines
   a family satisfying the *same* index recursion $N^{(q)}_s(\gamma)=\gamma\,\Phi_q^{-1}\bigl(N^{(q)}_{s-1}(\gamma)\bigr)$
   (Theorem 4.5's computation never used integrality of $h$ — only $T(h)=M_q(a,T(h-1))$, i.e. (R3)). With
   $W^{(q)}_s:=(N^{(q)}_s)^{-1}$, $\mathrm{sroot}^{(q)}_h=\Phi_q^{-1}\circ W^{(q)}_{h-1}\circ\Phi_q$ holds for all
   real $h>0$. **PROVED given Thm. 2.8** — the *recursion* is unconditional (its verification never uses
   integrality of $h$), but the *inversion* $W^{(q)}_s:=(N^{(q)}_s)^{-1}$ needs $N^{(q)}_s$ injective, which is
   exactly base-monotonicity at height $s+1$, **[NUMERICAL]** for $s+1\in(0,1)$. And it is in any case a
   transport of notation, not new information.
2. **Independently, no.** For non-integer $s$ there is no finite nesting to invert, and the index recursion alone
   does **not** determine $N^{(q)}_s$: by `third_strip.md` Thm. 3.1(1) every $1$-periodic $p$ with $p(0)=0$ gives
   another solution, so "nesting depth $s$" carries no meaning beyond the **Koenigs selection** (affine Koenigs
   coordinate; Thm. 3.1(2)–(4) there). This is already true classically at $q=1$: fractional nesting depth of
   $te^{te^{\cdots}}$ *is* fractional tetration, with all of its selection problem. **PROVED** (it is the wobble).
3. **What is genuinely $h$-independent, and is the useful content.** The conjugating pair $(\Phi_q,\Phi_q^{-1})$
   does not depend on $h$: *deformation and height-interpolation commute*. In the coordinate $u=\Phi_q(y)$ (which
   is $>0$ on the whole forward orbit, since $L>e_q$), the base map is
   $$G_\gamma(u)=\gamma\,P(u),\qquad P:=\Phi_q^{-1}\ \text{fixed},\ \gamma=\Phi_q(a),$$
   a **multiplicative** family; in $s=\ln u$ it is the **translation family** $H_\gamma(s)=\ln\gamma+Q(s)$ with
   $Q:=\ln\circ\Phi_q^{-1}\circ\exp$ fixed. So the whole base-dependence of the third strip — including question
   (A) — is the question of how the regular iterate of a *translation family* moves with the translation
   parameter. (This is the form in which we recommend attacking Thm. 2.8; Prop. 2.7 in these coordinates reads
   $\partial_\gamma$(generator)$\,(s^\ast)=-\ln\lambda/(1-\lambda)>0$.)

---

## 5. Transcendence along the path (question D)

Notation of `inverse_structure.md` §5: $\mathcal E$ = elementary functions (Liouville), $\mathcal E(W)$ its closure
under $W$, $\mathcal K_3=\mathcal E(W)$ (Thm. 5.4 there). $\mathcal E\subsetneq\mathcal E(W)$ is a **theorem**
(Bronstein–Corless–Davenport–Jeffrey 2008: $W$ is not Liouvillian) — **[CITED]**, reference verified there.

### 5.1 The table

| $h$ | $q=1$: $\mathrm{sroot}_h(y)$ | status | $q\in(0,1)$: $\mathrm{sroot}^{(q)}_h(y)$ | status |
|---|---|---|---|---|
| $0$ | not a function: fiber $=\{$all $a\}$ over $y=1$, $\varnothing$ else | **PROVED** (§5.4) | same, fiber $=(e_q,a_+(q))$ | **PROVED** |
| $1$ | $y$ | $\in\mathcal E$, **PROVED** | $y$ | $\in\mathcal E$, **PROVED** |
| $2$ | $e^{W(\ln y)}=\ln y/W(\ln y)$ | $\in\mathcal E(W)\setminus\mathcal E$, **PROVED** | $\rho_{2+q}(y)$: $(1-q)a^2+qa\ln a=\Phi_q(y)$ | **[OPEN]**; *not* $r$-Lambert, *not* generalized-$W$ — **PROVED** ([CITED] `self_root.md` §2.6) |
| $3$ | inverts $t\,e^{te^t}=\ln y$ | **[OPEN]**: not known in $\mathcal E(W)$, not known outside | inverts $N^{(q)}_2$ | **[OPEN]** |
| $\infty$ | $y^{1/y}$ | $\in\mathcal E$, **PROVED** | $M_q(y,1/y)=W(\alpha y^{1/y}e^\alpha)/\alpha$ | $\in\mathcal K_3=\mathcal E(W)$, so $\ell(\infty)\le1$, **PROVED**; $\ell(\infty)=1$ (i.e. $\notin\mathcal E$) expected but **[OPEN]** |

**Proof of the $q=1$, $h=2$ entry.** $\mathrm{sroot}_2=\exp\circ W\circ\ln$ (Thm. 1.2) is in $\mathcal E(W)$; if it
were in $\mathcal E$ then $W=\ln\circ\,\mathrm{sroot}_2\circ\exp$ would be too, contradicting **[CITED]**. $\square$
**Proof of the $q=1$, $h=\infty$ entry.** Theorem 1.3: $y^{1/y}=\exp(\ln y/y)$, elementary. $\square$
**Proof of the $q<1$, $h=\infty$ entry ($\le1$ only).** Theorem 4.3's $W$-form puts it in $\mathcal E(W)$;
the lower half is **[OPEN]** (Rem. 5.3). $\square$
**The $q<1$, $h=2$ entry** is quoted verbatim from `self_root.md` §2.6: (2.4) reduces exactly to
$u\,e^{\,u-\lambda/u}=\alpha$ with $u=\alpha a$ and $\lambda=(1-q)\Phi_q(y)/q^2$, whose multiplier of $e^u$ has
an **essential singularity** at $u=0$ *provided $\lambda\ne0$, i.e. $y\ne e_q$* — a proviso carried over from
the source, and automatic on the domain $y>e_q$ of Cor. 3.2 (though $y\downarrow e_q$ is its left endpoint);
that rules out the $r$-Lambert family and the generalized-$W$ (rational-multiplier) family by inspection
— **PROVED** as a statement about those two families — while membership in $\mathcal E(W)$ is **[OPEN]**.

> *Update (2026-08-27, card 996ea378, `theorems/third_superroot_transcendence.md`, refereed):*
> **Theorem 2.7 there** — for every $n\ge1$, $W_n$ (the inverse of the $n$-fold nesting
> $t\,e^{t e^{\cdots}}$) lies in no Liouvillian extension of $\mathbb C(x)$ with constants
> $\mathbb C$ (one application of Rosenlicht's 1969 Proposition, read at source). Hence the
> $h=3$ row of §5.1 reads **not elementary [PROVED]**, membership in $E(W)$ **[OPEN]**; and in
> §5.2, $\ell(3)\ge1$ is **proved**, with $\ell(3)=1$ realisable only at $W$-depth $\ge2$ or with a
> non-elementary $W$-datum (Cor. 4.3 there). The non-monotonicity claim
> $\ell(1)=0,\ \ell(2)=1,\ \ell(\infty)=0$ at $q=1$ is unaffected; the "drop at $\infty$" now sits
> below a proved floor $\ell(h)\ge1$ for every finite $h\ge2$.


> **Update 2026-08-27 (lead).** $\ell(3)\ge2$ is now **[PROVED, unconditional]** (`W2_in_EW.md` Thm. 3.3: $\mathrm{sroot}_3\notin\mathcal E(W)$); the table in §5.1 should carry that label for $h=3$. Note `W2_in_EW.md` §4.1 corrects an earlier conflation of “$\ell(3)=1$” with “$W$-depth $1$”.

### 5.2 Non-monotonicity — the claim of this file

Grade $\mathrm{sroot}_h$ by $\ell(h):=0$ if it lies in $\mathcal E$, $1$ if in $\mathcal E(W)\setminus\mathcal E$,
$\ge2$ otherwise.

**Theorem 5.2 (transcendence is not monotone in the height; PROVED at $q=1$ for $h\in\{1,2,\infty\}$).**
$$\ell(1)=0,\qquad \ell(2)=1,\qquad \ell(\infty)=0 .$$
Hence $h\mapsto\ell(h)$ is **not** monotone: it strictly rises from $h=1$ to $h=2$ and strictly falls back at
$h=\infty$. $\ell(3)$ is **[OPEN]** (`inverse_structure.md` §5.3), so *how far* it rises in between is unknown.
*Proof.* The three entries of the $q=1$ column of §5.1, each proved there. $\blacksquare$

**Remark 5.3 (what changes at $q<1$, and what does not).** The deformed column reads $\ell(1)=0$,
$\ell(2)\ge1$ (**[OPEN]** whether $=1$), $\ell(\infty)\le1$ (**[OPEN]** whether $=1$). So (i) the floor is
**expected** to rise — at $q<1$ the $h=\infty$ endpoint is *at most* one $W$, and "a single $M_q$ costs one $W$"
(`inverse_structure.md` §5.1) is a **cost heuristic, not a lower bound**. The $q=1$, $h=2$ argument does not
transpose: from $M_q(y,1/y)=W(\alpha y^{1/y}e^\alpha)/\alpha\in\mathcal E$ one cannot extract
$W\in\mathcal E$, because the inner map $y\mapsto\alpha y^{1/y}e^\alpha$ has no elementary inverse (inverting
$y^{1/y}=c$ is itself a $W$-problem). (ii) The *proved* non-monotonicity is a $q=1$ statement — at $q<1$ the fall
from $h=2$ to $h=\infty$ is real only if $\rho_{2+q}\notin\mathcal E(W)$, which is **[OPEN]**. We do not claim
it. Note that even if $\ell(\infty)=0$ at $q<1$, the qualitative shape of §5.2 (a rise, then a fall) survives;
only the *floor* claim depends on this.

### 5.3 Why the drop at $\infty$: the mechanism

 $h=\infty$ is a **fixed-point equation**, and a fixed-point equation
has no nesting depth: $a\uparrow\uparrow\infty=y$ is *literally* $a^y=y$, one exponential, invertible by $\ln$
alone; in the deformation, $M_q(a,y)=y$, one $M_q$, invertible by one first-slot inverse
$a=M_q(y,1/y)$ (`self_root.md` Prop. 6.2(2)). The nested tower's *limit* is cheaper than any of its finite
truncations from $h=2$ on. In the coordinates of §1 this is Theorem 1.3's asymmetry: $N_\infty(t)=-W(-t)$ is
transcendental while its inverse $W_\infty(T)=Te^{-T}$ is elementary. The same phenomenon appears on the *rank*
axis: `inverse_structure.md` Rem. 5.5 shows the rank inverse (solve $a[1{+}q]b=y$ or $a[2{+}q]b=y$ for $q$) is a
**rational** expression $q=P/(P-Q)$ — inverting along a different axis of the same object can be strictly cheaper
than inverting along the height axis.

### 5.4 The $0$-th super-root: a degenerate fiber, and its rank-$(2{+}q)$ shadow

**Proposition 5.4 (PROVED).**
1. $T_q(a,0)=1$ for every $a$ (this is (R3)). So $\mathrm{sroot}^{(q)}_0$ is not a function: its fiber over $y=1$
   is the **whole window** $(e_q,a_+(q))$ and every other fiber is empty. Classically: $a\uparrow\uparrow0=1$.
2. One rank down the same degeneracy reads $M_q(a,0)=\Phi_q^{-1}(0)=e_q$ for every $a$ — the fiber over the
   **moving identity** $e_q$ is everything. At $q=1$, $e_1=1$ and this is exactly $a^0=1$.
3. Both are the $b\to0$ **blow-up of the first-slot inverse**: $M_q(a,b)=y$ has the unique solution
   $a=M_q(y,\tfrac1b)$ *for $b\ne0$* (`self_root.md` Prop. 6.2(2)); as $b\to0$ the exponent $1/b\to\infty$ and the
   inverse ceases to exist, precisely because the forward map has collapsed to a constant. The $0$-th super-root
   is the height-axis instance of the same picture, with $h$ in place of $b$.
4. **[NUMERICAL]** The collapse is visible as $h\downarrow0$: $\Theta^+_q(h)\downarrow1$ while
   $\Theta^-_q(h)=e_q$ stays put, and $\mathrm{sroot}^{(q)}_h(y)\downarrow e_q$ pointwise for each fixed
   $y\in(e_q,1)$ — the graph flattens onto the constant $e_q$ before becoming the vertical fiber at $h=0$. The
   convergence $T_q(a,h)\to1$ as $h\downarrow0$ is **not** uniform in $a$ near $e_q$ (there $\lambda\to0$, i.e. the
   flow is infinitely fast), which is why the range does not shrink to a point.

---

## 6. Numerics (question E)

`tests/test_super_root_path.py`, mpmath at 25 dps, Koenigs series order $20$, reusing the `Koenigs` class of
`tests/test_third_strip.py`; $q=1$ runs through the same code with $\Phi_1=\ln$, $M_1(a,b)=a^b$, so the classical
column is computed by the *same* harness as the deformed ones. Bases are taken on
$[1.02\,e_q,\;0.98\,a_+(q)]$ (at $q=1$, $[1+0.02(a_+-1),\,0.98\,a_+]$); $\mathrm{sroot}$ is a $34$-step bisection
followed by a secant polish, and every returned root is re-substituted.

**The eleven groups.** 1 framework ($T(0)=1$, $T(1)=a$, $T(2)=M_q(a,a)$, $L>e_q$, and ${}^2a$, ${}^3a$ at
$q=1$); 2 base-monotonicity scans; 3 the generator ordering $D>0$ on the forward orbit, on **both** halves of
the window; 3b the sign change of $D$ **below** the orbit (Rem. 2.6a); 4 $\mathrm{sroot}$ recovery at 42
$(q,h,y)$ points;
5 the $h\to\infty$ limit against $M_q(y,1/y)$; 6 $h=2$ against `self_root.md` (2.4); 7 the classical checks
$\mathrm{sroot}_2=\exp(W(\ln y))$ and $\mathrm{sroot}_\infty=y^{1/y}$; 8 the deformed nesting of Thm. 4.5;
9 the $h=-1$ failure of Prop. 2.5; 10 the table.

**Independent classical spot-checks** (no Koenigs harness): $\mathrm{sroot}_2(4)=e^{W(\ln4)}=2$ exactly;
$\mathrm{sroot}_\infty(2)=\sqrt2$ and the tower of $\sqrt2$ has limit $2$; $N_2(\ln a)=\ln\bigl(a^{a^a}\bigr)$ to
$20$ digits at $a=1.2$; $e^{-e}=0.0659880358$, $e^{1/e}=1.4446678610$.

### 6.1 The table: $\mathrm{sroot}^{(q)}_h(y)$

Rows are two values of $y$ per $q$, taken at the $30\%$ and $60\%$ points of the interval
$\bigl(L(q,a_{\mathrm{lo}}),L(q,a_{\mathrm{hi}})\bigr)$; "$-$" means $y$ lies outside the range
$\bigl(e_q,\Theta^+_q(h)\bigr)$ of $T_q(\cdot,h)$. The "$-$" entries sit at *small* $h$ because that domain
**grows** with $h$ — which is *not* part of Thm. 3.1: it is the one-line consequence that $T_q(a,\cdot)$ is
increasing for $a>1$ (`third_strip.md` Prop. 2.6(3)), hence so is its supremum over $a$. Measured at $q=0.5$,
$a=a_+(1-10^{-5})$: $\Theta^+\approx1.05358,\,1.10315,\,1.19212,\,1.26996,\,1.33885,\,1.45580,\,1.90187$ at
$h=0.25,0.5,1,1.5,2,3,10$ (and $\Theta^+_q(1)=a_+(q)$, Thm. 3.1(2)).

| $q$ | window $(e_q,a_+)$ | $y$ | $h=1$ | $h=1.5$ | $h=2$ | $h=3$ | $h=5$ | $h=10$ | $h=\infty$ |
|---|---|---|---|---|---|---|---|---|---|
| $0.5$ | $(0.56714329,\,1.19213425)$ | $0.935304883$ | $0.93530488$ | $0.94872657$ | $0.95512888$ | $0.96077409$ | $0.96384554$ | $0.96455398$ | $0.96456699$ |
| $0.5$ | | $1.296977300$ | $-$ | $-$ | $1.17126309$ | $1.13686496$ | $1.11435475$ | $1.10404981$ | $1.10271703$ |
| $0.9$ | $(0.90439560,\,1.38428182)$ | $1.237263280$ | $1.23726328$ | $1.19572860$ | $1.18025034$ | $1.16987806$ | $1.16639284$ | $1.16605392$ | $1.16605299$ |
| $0.9$ | | $1.553483000$ | $-$ | $-$ | $1.35341350$ | $1.31209057$ | $1.29175453$ | $1.28646185$ | $1.28627194$ |
| $1$ | $(1,\,1.44466786)$ | $1.310679390$ | $1.31067939$ | $1.26038741$ | $1.24313022$ | $1.23254823$ | $1.22949152$ | $1.22926519$ | $1.22926487$ |
| $1$ | | $1.612385300$ | $-$ | $-$ | $1.40497179$ | $1.36609183$ | $1.34869500$ | $1.34493162$ | $1.34484425$ |

(The $y$ column and the entries are printed at the same precision: $\mathrm{sroot}_1=\mathrm{id}$ is *exact*,
and any apparent last-digit discrepancy in an earlier draft was a rounding artefact, not an error — group 4's
accuracy is $10^{-21}$.) Cross-checks visible in the table: the $h=1$ column reproduces $y$ (Prop. 4.1); the $h=2$ entry at $q=1$,
$y=1.3106794$ is $e^{W(\ln y)}=1.24313022$ (Thm. 1.2); the $h=\infty$ entry at $q=1$ is $y^{1/y}=1.22926487$
(Thm. 1.3); $h=10$ already agrees with $h=\infty$ to $6$–$7$ digits, the rate $\lambda^h$ of Prop. 3.3.

**Remark 6.1 (the path is monotone in $h$; PROVED given Thm. 2.8).** For fixed $y>1$ the map
$h\mapsto\mathrm{sroot}^{(q)}_h(y)$ is strictly **decreasing**, and for fixed $y<1$ strictly **increasing** — in
both cases moving from $y$ at $h=1$ to $M_q(y,1/y)$ at $h=\infty$, as the table shows. *Proof.* Say $y>1$, so
$a:=\mathrm{sroot}^{(q)}_h(y)>1$ and $T_q(a,\cdot)$ is strictly increasing (`third_strip.md` Prop. 2.6(3)). For
$h'>h$, $T_q(a,h')>T_q(a,h)=y$; since $T_q(\cdot,h')$ is strictly increasing (Thm. 2.8) and takes the value $y$ at
$\mathrm{sroot}^{(q)}_{h'}(y)$, that root is $<a$. The case $y<1$ reverses both monotonicities. $\blacksquare$
(So "raising the height" and "raising the base" trade off along the path in the sign one expects — and the
*non*-monotonicity of §5.2 is a statement about the *closed forms*, not about the values.)

### 6.2 Test output

```
test_super_root_path.py  (card 271aca42, theorems/super_root_path.md), dps=25
  1  framework: T(0)=1, T(1)=a, T(2)=M_q(a,a), L>e_q, ^2a, ^3a  OK
  2  base-monotonicity: 3 q x 6 h x 41 pts all increasing; min increment 0.002121 at q=1.0 h=0.25
  3  generator ordering D>0 on the forward orbit, BOTH halves: 24 pts with a>1 (min D = 1.14174 at
     q=0.5 a=1.1 y=1.0); 42 pts with e_q<a<1 (min D = 1.28803 at q=0.5 a=0.891786)
  3b Rem 2.6a: D changes sign below the orbit at q=1,a=1.05/1.10/1.30 and q=0.9,0.5 at a=1.05;
     zeros y = 0.8894656864, 0.8340844586, 0.7176350086, 0.7210305797, 0.371496362;
     and T_1(a,-1) = 0 to 6.2e-23 for 3 a  (=> R(-1) = 0, which forces the sign change)
  4  sroot recovery at 42 (q,h,y) points; worst relative error 1.063e-21
  5  h->inf: L(M_q(y,1/y))=y to 4.39e-26; |sroot_150 - M_q(y,1/y)| <= 2.38e-20 (9 y's)
  6  h=2 vs self_root.md (2.4): |S_q(a) - Phi_q(y)| <= 7.509e-24, principal branch
  7  classical q=1: sroot_2 = exp(W(ln y)), sroot_inf = y^(1/y); worst 7.055e-25
  8  deformed nesting: Phi_q(T_q(a,n)) = N_{n-1}^{(q)}(Phi_q(a)), n<=5, worst 2.42e-23; W_inf^{(q)}(U)=U/Phi_q^{-1}(U)
  9  h=-1: T_q(a,-1) = (1-q)/Phi_q(a), strictly DECREASING in a (2 q, 21 pts)
  10 table for h in {1,1.5,2,3,5,10,inf} at q in {0.5,0.9,1}; '---' = y outside the range of T_q(.,h)
ALL GROUPS PASSED (11 groups)
```
*(Re-run in full after referee round 1; every group passes, and the numbers quoted in §2 and §5 are exactly
those printed here.)*

---

## 7. Summary, and what remains open

**Proved here.** Thm. 1.2 ($\mathrm{sroot}_h=\exp\circ W_{h-1}\circ\ln$ for integer $h$, with $N_n$ the $n$-fold
nesting); Thm. 1.3 ($W_\infty(T)=Te^{-T}$, $N_\infty(t)=-W(-t)$, $\mathrm{sroot}_\infty(y)=y^{1/y}$);
Prop. 2.1 ($\partial_aM_q(a,x)=x\Phi_q'(a)/\Phi_q'(y)$); Prop. 2.2 (integer heights strictly ordered, on the whole
of $a>e_q$ — no Koenigs, so it applies at $a=2$); Lemma 2.3 (joint analyticity in the base);
Prop. 2.4 (the transport of $R=\partial_aT_q$ and the **reduction of question (A) to the unit window
$h\in(0,1]$**); Prop. 2.5 (**base-monotonicity is false for $h<0$**, with the explicit $T_q(a,-1)=(1-q)/\Phi_q(a)$);
Prop. 2.6 (the generator criterion $R(h)=\int_0^hD\,E$, so $D=\partial_aV_a>0$ on the **forward** orbit
$\Rightarrow$ (A) for $h>0$); Rem. 2.6a (**$D$ is not positive on the whole basin** — a negative result, proved
at $q=1$ from $R(0)=R(-1)=0$); Prop. 2.7 ($D(L)>0$ in closed form); Thm. 3.1, Cor. 3.2, Prop. 3.3, Thm. 3.4
(domain, uniqueness, analyticity, $h\to\infty$ continuity); Prop. 4.1, Thm. 4.2, Thm. 4.3 (the three endpoints,
with $\mathrm{sroot}^{(q)}_\infty(y)=M_q(y,1/y)=W(\alpha y^{1/y}e^\alpha)/\alpha$); Thm. 4.5 and Cor. 4.6 (**the
deformed nesting**, $\ln\rightsquigarrow\Phi_q$ and $\exp\rightsquigarrow\Phi_q^{-1}$, reducing to $\rho_{2+q}$ at
$h=2$ and to $M_q(y,1/y)$ at $h=\infty$); Thm. 5.2 (**non-monotone transcendence** at $q=1$);
Prop. 5.4 (the $0$-th super-root fiber and its rank-$(2{+}q)$ shadow $M_q(a,0)=e_q$).

**Numerical, not proved.** Thm. 2.8 for real $h\in(0,1)$ (hence for all real $h>0$); $D>0$ away from $L$ *on
the forward orbit*; $\Theta^-_q(h)=e_q$ for $0<h<1$; Prop. 5.4(4); Rem. 0.2 at **non-integer** $h<0$; the sign
change of $D$ at $q<1$ (at $q=1$ it is proved, Rem. 2.6a).

**Open.**
* **(O1)** Prove $D=\partial_aV_a>0$ **on the forward orbit** $\{T_q(a,\tau):\tau\ge0\}$ — a **sufficient**
  condition for Thm. 2.8, not an equivalent one (the only necessary condition Prop. 2.6 yields is the non-strict
  $D(1)\ge0$, at the single point $y=1$). Rem. 2.6a shows the hypothesis *must* be confined to the forward
  orbit: on the basin $J$ it is **false**. Equivalently: show that the regular iterate of the **translation
  family** $H_\gamma=\gamma+Q$ of Rem. 4.7(3) increases in $\gamma$ for every positive time. This closes
  Thm. 2.8 and with it Cor. 3.2, Thm. 3.4, Rem. 4.7(1) and Rem. 6.1. Prop. 2.7 gives $D>0$ at the fixed point;
  the corrected transport identity of Thm. 2.8 is affine with positive coefficient $f'>0$, so it runs in both
  directions — it is the *sign*, not the recursion, that fails to pull back, through the two inhomogeneous
  terms.
* **(O2)** $\ell(3)$: is the third super-root in $\mathcal E(W)$? (`inverse_structure.md` §5.3, and (O1)–(O2)
  there.) Until it is settled, *how high* the path climbs between $h=2$ and $h=\infty$ is unknown.
* **(O3)** Is $\rho_{2+q}\notin\mathcal E(W)$ for $q\in(0,1)$? Only this would make Thm. 5.2's non-monotonicity a
  statement about the deformed column too.
* **(O4)** Identify $\Theta^+_q(h)=\lim_{a\uparrow a_+(q)}T_q(a,h)$ with the **parabolic (Fatou) regular iterate**
  at $a=a_+(q)$, where $\lambda=1$ and Koenigs is unavailable. The limit exists (monotone and bounded by $e$);
  that it *is* the Fatou iterate is not proved here.
* **(O5)** Extend the path below the window. Everything real-$h$ here is confined to $e_q<a<a_+(q)$; the classical
  super-roots at $y$ large (e.g. $\mathrm{sroot}_2(4)=2$) live outside it, where only the integer-height results
  (Prop. 2.2, Thm. 4.2's identity $T_q(a,2)=M_q(a,a)$, and `self_root.md` Thm. 5.4's $T_q(2,2)=4$) apply.
