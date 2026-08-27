# Window sharpness over all profiles: the sharp one-sided periodic extremal problem behind Prop. G, Theorem B and Theorem 4.1

*Card `1aa82d06`. Date 2026-08-26. Definitions and notation: `theorems/DEFINITIONS.md`
(§5–§6 for the hierarchy, the unit shift and the impostor; §7 for the third strip). Provenance
labels **[PROVED] / [NUMERICAL] / [CITED] / [CITED-unverified] / [OPEN]** as in `DEFINITIONS.md` §1.*

*__Referee round 1 (2026-08-27).__ Revised after `theorems/window_sharpness_REFEREE.md`: D1 (the
false "blows up as $B\downarrow0$" clause, Rem. 2.3 and §5.1) corrected; D2 (§5.2's $F''$ row, off
by $3.7\cdot10^{-5}$ through a grid-located knot) recomputed with the exact knot; D4 (Popoviciu's
regularity theorem, the hinge of Lem. 2.1 and Prop. 4.1(5)) cited; D3 (both Bernoulli zero counts
in the uniqueness clause of Thm. 3.3(a)) supplied; D5 ($0<m\le\eta'\le M$ in Lem. 6.1, the
attainment class in Thm. 6.2) added. Upgrades taken: the odd-$k$ ratio $1/(2\lambda(k+1))<\tfrac12$
is now PROVED, the closed forms $9\sqrt3/\pi^3$ and $80640/(17\pi^8)$ are added, the Favard values
are derived from the series, and the one-sided/Favard ratio $\to\pi/2$ is recorded. The core
(Lem. 2.2, Thm. 3.3, Props. 3.4/3.5, Cor. 3.7, Prop. 4.1, Cor. 4.2, Cor. 5.1, Lem. 6.1, Thm. 6.2,
Cor. 6.3) survived unbroken.*

---

## 0. What this file adds, in one paragraph

`deformed_factorial.md` Prop. G, `deformed_hierarchy.md` Thm. B and `third_strip_order.md`
Thm. 4.1 each exhibit **one** periodic impostor profile, $\varepsilon(\cos2\pi x-1)$, and each
proves a window — $\varepsilon\le(1-q)/(2\pi)^{k+1}$ at level $k$ — described there as *"sharp
for this profile, sufficient but not necessary"* (Rems. G.2, B.2). This file solves the
extremal problem over **all** profiles. The answers are:

| question | answer | where |
|---|---|---|
| exact admissibility criterion | $F=f_k+w$ is $k$-convex on $(0,\infty)$ $\iff$ $\operatorname*{ess\,inf}w^{(k+1)}\ge-(1-q)$ — an **iff**, with no finite-range side condition | Lem. 2.2 |
| sharp $\sup\|w\|_\infty$ | $\displaystyle W_k(q)=(1-q)\,\frac{\operatorname{osc}B_{k+1}}{(k+1)!}$; at $k=1$: $\ \boxed{(1-q)/8}$ | Thm. 3.3(a) |
| extremal profile | the **Bernoulli monospline** $-\tfrac{A}{(k+1)!}B_{k+1}(\{x-t_0\})$ — one knot per period, $w^{(k+1)}=-A+A\!\cdot\!\delta$ | Thm. 3.3, Prop. 3.4 |
| sharp first-harmonic amplitude | $2(1-q)/(2\pi)^{k+1}$ — **exactly twice** the cosine window $\varepsilon^{\max}_k$ | Thm. 3.3(b) |
| sharp $\sup\|w^{(k+1)}\|_\infty$ | $+\infty$ (the wrong norm — Rem. 3.6) | Thm. 3.3(c) |
| what fraction of the sup does the cosine achieve? | $\|\cdot\|_\infty$: $4/\pi^2=0.40528\ldots$ at $k=1$, $\to\tfrac12$ as $k\to\infty$; first harmonic: exactly $\tfrac12$ at every $k$ | §3.5 |
| is the sup attained? | **yes** in the divided-difference category ($w\in C^{k-1}$, $w^{(k)}$ of bounded variation — the category the axiom is actually stated in, by Popoviciu); **no** in $C^{k+1}$ or $W^{k+1,\infty}$, where it is a strict supremum | Thm. 3.3, Prop. 3.5 |
| does the finite range ever bind? | **never**, for the order-$k$ axiom (Lem. 2.2). For the *lower* orders $j<k$ the extremal is, exactly like the cosine, only *eventually* $j$-convex — Rem. B.3 is not an artefact of the cosine, and by Cor. 5.1 **no** admissible profile can repair it | §5 |
| third strip | the constraint is *exactly* "$e^{c(\ell h+p(h))}$ convex" when $\eta'\equiv c>0$; solved in closed form (Thm. 6.2, attained among Lipschitz $p$), sandwiched when $0<m\le\eta'\le M$, **[OPEN]** for the true varying $\eta'$ | §6 |

Nothing here changes a single statement of Prop. G, Thm. B or Thm. 4.1: it *upgrades* their
"sufficient, not necessary" caveats to exact statements, and it exhibits profiles beating the
cosine by a factor $\pi^2/4\approx2.47$ (level 1, sup norm) resp. exactly $2$ (any level, first
harmonic).

---

## 1. The extremal problem, exactly formulated

Throughout $q\in(0,1)$ and $k\ge1$ are fixed; $r:=k+1$; $f_k$ is the generator coordinate of
$\mathfrak F^{[k]}_q$ on $(0,\infty)$ (`DEFINITIONS.md` §6), $f_k=(1-q)\mathcal P_k+q\ell_k$ with
$\mathcal P_k(x)=\binom{x+k-1}{k+1}$, so that (Cor. 2.4 of `deformed_hierarchy.md`)

$$f_k^{(k+1)}(x)=(1-q)\,c_k+q\,\ell_k^{(k+1)}(x),\qquad c_k:=\mathcal P_k^{(k+1)}\equiv1,$$

$$\ell_k^{(k+1)}(x)=k!\sum_{N\ge0}\binom N{k-1}(x+N)^{-(k+1)}>0,\qquad
\ell_k^{(k+1)}(x)\sim\frac1x\ \downarrow 0 .$$

**Definition 1.1 (admissible profiles).** Put
$$\boxed{\ A:=(1-q)c_k=1-q\ }$$
and let, for a regularity class $\mathcal R$,
$$\mathcal W_k(q;\mathcal R):=\Bigl\{\,w\in\mathcal R:\ w\ \text{$1$-periodic},\ w(1)=0,\
w\not\equiv0,\ F:=f_k+w\ \text{is $k$-convex on }(0,\infty)\Bigr\}.$$
Three classes are used:
* $\mathcal R=C^{k+1}$ — the class in which Prop. G and Thm. B are stated;
* $\mathcal R=W^{k+1,\infty}$ — $w\in C^k$ with $w^{(k)}$ Lipschitz, $w^{(k+1)}\in L^\infty$;
* $\mathcal R=\mathrm{BV}^{k}$ — $w\in C^{k-1}$ with $w^{(k)}$ of bounded variation on $[0,1]$,
  i.e. the distributional $w^{(k+1)}$ is a signed measure. **This is the natural class**: by
  Definition 0.4 of `deformed_factorial.md`, $k$-convexity is a statement about divided
  differences of order $k+1$, and a continuous $F$ is $k$-convex on an open interval **iff** its
  distributional derivative $F^{(k+1)}$ is a nonnegative measure (equivalently, $F\in C^{k-1}$
  and $F^{(k-1)}$ is convex). No $C^{k+1}$ smoothness is part of the axiom.

**Remark 1.2 (the normalization, and why $\|\cdot\|_\infty$ means oscillation).** The
constraints "$1$-periodic" and "$w(1)=0$" are exactly those used in Prop. G(1)–(2) and Thm.
B(1)–(2): periodicity gives $\Delta F=\Delta f_k$, hence $(\mathrm R_k)$; $w(1)=0$ gives
$F(1)=0$, hence $(\mathrm N)$; and periodicity then forces $w(n)=0$ for **every** integer $n$,
which is what makes the whole discrete hierarchy blind to $w$. No sign condition on $w$ is
imposed (the files' $\cos2\pi x-1$ is $\le0$ only for convenience; nothing in Prop. G or Thm. B
uses it). Consequently — *by Lem. 2.2(3) below, which reduces admissibility to a condition on $w^{(k+1)}$
alone; note $f_k$ is not periodic, so translating $w$ does change $F$* — the class is invariant
under $w\mapsto w(\cdot+\tau)-w(\tau)$ for any $\tau$, a translate plus an additive constant,
neither of which changes $w^{(k+1)}$, and
$$\sup_{\mathcal W_k}\|w\|_\infty=\sup\{\operatorname{osc}w:=\max w-\min w\}$$
over the same class with the normalization dropped: given $w$, translate so that an integer
sits at $\operatorname{argmin}w$. **So "amplitude" here means oscillation over one period**, and
for the file profile $p_\varepsilon=\varepsilon(\cos2\pi x-1)$ it is $\|p_\varepsilon\|_\infty
=\operatorname{osc}p_\varepsilon=2\varepsilon$, as the card records.

**Definition 1.3 (the three sharp windows).** For $\mathcal R\in\{C^{k+1},W^{k+1,\infty},
\mathrm{BV}^k\}$,
$$W_k(q;\mathcal R):=\sup_{w\in\mathcal W_k(q;\mathcal R)}\|w\|_\infty,\qquad
\widehat W_k(q;\mathcal R):=\sup 2|\widehat w(1)|,\qquad
W^{\mathrm{der}}_k(q;\mathcal R):=\sup\|w^{(k+1)}\|_\infty,$$
where $\widehat w(n)=\int_0^1w(x)e^{-2\pi inx}dx$, so that $2|\widehat w(1)|$ is the amplitude of
the fundamental harmonic of $w$ ($=\varepsilon$ for $p_\varepsilon$).

---

## 2. The reduction: the constraint at infinity is the whole constraint

**Lemma 2.1 (measure form of the axiom).** **[PROVED]** Let $w\in\mathrm{BV}^k$ be $1$-periodic
and $F=f_k+w$. Then $F$ is $k$-convex on $(0,\infty)$ if and only if the measure
$$\mu_F:=F^{(k+1)}=\bigl[(1-q)+q\,\ell_k^{(k+1)}(x)\bigr]dx+\nu_w$$
is nonnegative on $(0,\infty)$, where $\nu_w:=w^{(k+1)}$ is the ($1$-periodic) distributional
derivative of $w^{(k)}$.

*Proof.* $f_k\in C^\infty(0,\infty)$, so $F\in C^{k-1}$ and $F^{(k)}=f_k^{(k)}+w^{(k)}$ is of
bounded variation on compacta. The first arrow of the chain is **not** elementary and is **not**
Def. 0.4 of `deformed_factorial.md` (which assumes $C^p$ regularity and only then equates
$p$-convexity with monotone $u^{(p)}$): it is **Popoviciu's regularity theorem** — *an $n$-convex
function on an **open** interval is of class $C^{n-2}$ there, and its $(n-2)$-nd derivative is
convex* — at $n=k+1$, i.e. "$F\in C^{k-1}$ and $F^{(k-1)}$ convex". **[CITED-unverified]**
(T. Popoviciu, *Les fonctions convexes*, Actualités Sci. Ind. 992, Hermann, Paris 1944; textbook
statements: M. Kuczma, *An Introduction to the Theory of Functional Equations and Inequalities*,
2nd ed., Ch. 15; Roberts–Varberg, *Convex Functions*, Ch. VIII. Not read at source in this round —
so labelled unverified, exactly as Thm. A of `deformed_hierarchy.md` is "PROVED modulo the CITED
Marichal–Zenaïdi theorem".) Given it: $F^{(k-1)}$ convex $\iff$ $F^{(k)}$ nondecreasing wherever
defined $\iff$ $dF^{(k)}=\mu_F\ge0$ as a measure. Cor. 2.4 of `deformed_hierarchy.md` supplies the
absolutely continuous part. **Openness is used**, so the axiom is always read on an open interval
below. $\blacksquare$

**This is the hinge of the file.** Popoviciu is what licenses replacing "$k$-convex" by
"$F^{(k+1)}\ge0$ as a measure" and hence the entire simplex argument of §3; it is used again in
Prop. 4.1(5) at $n=3$. Without it, everything below holds only in the class $F\in C^{k+1}$ — where,
by Prop. 3.5, the constants are the same but the extremal is not attained.

**Lemma 2.2 (Reduction Lemma — the constraint at infinity is exactly the constraint).**
**[PROVED]** Let $w$ be $1$-periodic, $w\in\mathrm{BV}^k$, and write $\nu_w=\nu_w^{\mathrm{ac}}
+\nu_w^{\mathrm s}$ for its Lebesgue decomposition on one period. Then, with $A=1-q$:

1. **(Sufficiency, globally.)** If $\nu_w\ge-A\,dx$ on $[0,1)$ — i.e. $\nu_w^{\mathrm s}\ge0$ and
   $\operatorname*{ess\,inf}\nu_w^{\mathrm{ac}}\ge-A$ — then $\mu_F\ge q\,\ell_k^{(k+1)}(x)\,dx>0$
   on **all** of $(0,\infty)$, so $F$ is $k$-convex there, strictly.
2. **(Necessity, from infinity.)** Conversely, if $F$ is $k$-convex on $(0,\infty)$ then
   $\nu_w\ge-A\,dx$ on $[0,1)$.
3. Consequently
   $$\mathcal W_k(q;\mathcal R)=\bigl\{w\in\mathcal R:\ w\ \text{$1$-periodic},\ w(1)=0,\
   w\not\equiv0,\ \nu_w\ge-(1-q)\,dx\bigr\},$$
   and the *eventual* axiom ("$F$ is $k$-convex on some $(B,\infty)$") defines the **same** class.

*Proof.* (1) is immediate from Lemma 2.1 and $\ell_k^{(k+1)}>0$ (Sign Lemma 2.3 of
`deformed_hierarchy.md`) — this is Thm. B(3) with $\varepsilon(\cos2\pi x-1)$ replaced by a
general $w$, and the same "$q\ell_k^{(k+1)}>0$" is what makes the endpoint admissible.

(2) Suppose $F$ is $k$-convex on the **open** half-line $(B,\infty)$ for some $B\ge0$ (openness
is what Lem. 2.1 needs) (this is all that is used, which
proves the last sentence of (3) as well). Fix a Borel set $S\subseteq[0,1)$ and $n\in\mathbb N$
with $n>B$. Periodicity of $\nu_w$ gives, for $S_n:=S+n$,
$$0\le\mu_F(S_n)=\int_{S_n}\bigl[(1-q)+q\,\ell_k^{(k+1)}\bigr]dx+\nu_w(S)
\le (1-q)|S|+q\,\ell_k^{(k+1)}(n)\,|S|+\nu_w(S),$$
using that $\ell_k^{(k+1)}$ is strictly decreasing (Sign Lemma). Let $n\to\infty$: since
$\ell_k^{(k+1)}(n)\to0$ (Sign Lemma: $\ell_k^{(k+1)}\sim1/x$), we obtain
$\nu_w(S)\ge-(1-q)|S|$ for every Borel $S\subseteq[0,1)$, which is exactly $\nu_w\ge-(1-q)dx$.
$\blacksquare$

**Remark 2.3 (what the lemma says, and why the $\ell$-term drops out).** The two halves are not
symmetric, and the asymmetry is the content. The strictly positive term
$q\,\ell_k^{(k+1)}(x)>0$ is a genuine *bonus* — it is what lets the window endpoint be
admissible (Rem. G.2) — but it is a bonus that **decays to zero**, and $w$ is periodic, so the
bonus is unavailable in the limit: a violation $\nu_w(S)<-(1-q)|S|$ on a set $S$ of positive
measure is copied into every period, and past the point where $q\ell_k^{(k+1)}<$ the deficit, it
becomes an actual failure of $k$-convexity. Conversely, on any *bounded* range the bonus is
bounded below by $q\ell_k^{(k+1)}(B)>0$ and does relax the constraint: every $w$ with
$\nu_w\ge-[(1-q)+q\ell_k^{(k+1)}(B)]dx$ keeps $F$ $k$-convex on $(0,B)$, so the admissible set
there is strictly larger and the corresponding window is larger by the factor
$1+q\ell_k^{(k+1)}(B)/(1-q)$ — a factor that is **bounded**, by
$1+q\,\ell_k^{(k+1)}(0^+)/(1-q)$, for every $k\ge2$, and unbounded only at $k=1$: in the
Sign-Lemma series $\ell_k^{(k+1)}(x)=k!\sum_{N\ge0}\binom N{k-1}(x+N)^{-(k+1)}$ the only term that
could blow up as $x\downarrow0$ is $N=0$, whose coefficient $\binom0{k-1}$ vanishes unless $k=1$;
so $\ell_1^{(2)}=\psi'\sim x^{-2}\to\infty$ while
$$\ell_2^{(3)}(0^+)=2\zeta(2)=3.2898681,\quad
\ell_3^{(4)}(0^+)=3\bigl(\zeta(2)-\zeta(3)\bigr)=1.3286315,\quad
\ell_4^{(5)}(0^+)=4\bigl(\zeta(2)-3\zeta(3)+2\zeta(4)\bigr)=0.8136393$$
**[PROVED; numerics group 10]**. **The sup over profiles is
therefore governed exactly by the constraint at infinity, and the finite range never binds**
(§5). This is the precise sense in which "the window is the deformation" (Rems. G.2, B.2): the
budget is $1-q$ and nothing else.

**Remark 2.4 (no lower-order constraint is imposed).** $\mathcal W_k$ encodes the order-$k$
axiom only. Prop. G(4) and Thm. B(4) additionally record *eventual* $j$-convexity for $j<k$;
those are consequences, not hypotheses, and Rem. B.3 already warns they are eventual only. §5
checks that the extremal profile behaves exactly like the cosine in this respect.

---

## 3. The one-sided periodic extremal problem, solved

By Lemma 2.2 everything now reduces to a problem with no $\mathfrak F$ in it:

> **Problem $\mathrm P_r(A)$.** Among $1$-periodic $w$ whose distributional $r$-th derivative
> satisfies $w^{(r)}\ge-A$, maximize (a) $\operatorname{osc}w$, (b) the fundamental amplitude
> $2|\widehat w(1)|$, (c) $\|w^{(r)}\|_\infty$.

Periodicity forces $\int_0^1w^{(r)}=0$; so writing $\nu:=w^{(r)}$ and
$$\rho:=\nu+A\,dx\ \ge0,\qquad \rho\bigl([0,1)\bigr)=A ,$$
the constraint is exactly: *$\rho$ is a nonnegative measure of total mass $A$ on the circle.*
The problem is thus **linear in $\rho$ over a simplex**, and its extreme points are the Dirac
masses. That one sentence is the whole solution; the rest is bookkeeping.

### 3.1 The kernel

**Lemma 3.1 (periodic Green kernel).** **[PROVED]** Let $r\ge1$ and
$$K_r(s):=-\frac{B_r(\{s\})}{r!},\qquad\text{so}\qquad
\widehat{K_r}(n)=\frac1{(2\pi in)^r}\ (n\ne0),\quad\widehat{K_r}(0)=0,$$
$B_r$ the Bernoulli polynomial, $\{s\}$ the fractional part. If $\nu$ is a $1$-periodic measure
with $\nu([0,1))=0$ then $w(x)=\int_0^1K_r(x-t)\,d\nu(t)$ is the unique $1$-periodic solution of
$w^{(r)}=\nu$ with $\int_0^1w=0$; every solution is this one plus a constant.

*Proof.* The Fourier expansion $B_r(\{s\})=-r!\sum_{n\ne0}e^{2\pi ins}/(2\pi in)^r$ (classical;
valid pointwise for $r\ge2$, and in $L^2$ for $r=1$) gives $\widehat{K_r}$; then
$\widehat w(n)=\widehat{K_r}(n)\widehat\nu(n)=\widehat\nu(n)/(2\pi in)^r$ for $n\ne0$ and
$\widehat w(0)=0$, which is exactly $w^{(r)}=\nu$ with mean zero. Uniqueness: the difference of
two solutions has vanishing $r$-th derivative and is periodic, hence constant. $\blacksquare$

**Definition 3.2.** $\ \Omega_r:=\operatorname{osc}_{[0,1]}B_r=\max_{[0,1]}B_r-\min_{[0,1]}B_r$,
so $\operatorname{osc}K_r=\Omega_r/r!$.

### 3.2 The three sharp constants

**Theorem 3.3 (sharp windows over all profiles).** **[PROVED]** Let $k\ge1$, $r=k+1$,
$A=1-q$. Then, with $\mathcal W_k=\mathcal W_k(q;\mathrm{BV}^k)$ of Def. 1.1:

**(a) Sup norm.**
$$\boxed{\ W_k(q)\ :=\ \sup_{w\in\mathcal W_k}\|w\|_\infty\ =\ \sup_{w\in\mathcal W_k}
\operatorname{osc}w\ =\ (1-q)\,\frac{\Omega_{k+1}}{(k+1)!}\ }$$
and the supremum **is attained**, exactly (up to translation by $\mathbb Z$ and the choice of
which extremum of $K_r$ is placed at the integers) by the **Bernoulli monospline**
$$\boxed{\ w^\star(x)=-\frac{1-q}{(k+1)!}\Bigl[B_{k+1}\bigl(\{x-t_0\}\bigr)
-B_{k+1}\bigl(\{-t_0\}\bigr)\Bigr],\qquad
\{-t_0\}=\operatorname*{argmin}_{[0,1)}K_{k+1}\ \text{(or argmax)} }$$
— a polynomial spline of degree $k+1$, of class $C^{k-1}$, with exactly one knot per period, at
which $w^{\star(k)}$ jumps up by $1-q$; between knots $w^{\star(k+1)}\equiv-(1-q)$ identically.

**(b) Fundamental amplitude.**
$$\boxed{\ \widehat W_k(q):=\sup_{w\in\mathcal W_k}2|\widehat w(1)|
=\frac{2(1-q)}{(2\pi)^{k+1}}=2\,\varepsilon^{\max}_k(q)\ }$$
with $\varepsilon^{\max}_k=(1-q)/(2\pi)^{k+1}$ the window of Thm. B; attained exactly by the
same $w^\star$ (any $t_0$).

**(c) Derivative sup norm.** $\ \sup_{w\in\mathcal W_k}\|w^{(k+1)}\|_\infty=+\infty$ in
$W^{k+1,\infty}$ and in $C^{k+1}$; in $\mathrm{BV}^k$ the finite substitute is the total
variation, $\ \sup_{w\in\mathcal W_k}\bigl|w^{(k+1)}\bigr|([0,1))=2(1-q)$, attained exactly on the
**class** of $w$ whose $\rho$ is purely singular, i.e. $w^{(k+1)}=-(1-q)$ a.e. (this includes
$w^\star$, but also every several-Dirac or Cantor $\rho$ of mass $1-q$; it excludes the cosine).

*Proof.* Put $\rho=\nu_w+A\,dx\ge0$, $\rho([0,1))=A$ (Lemma 2.2(3) and $\int_0^1\nu_w=0$). Since
$\int_0^1K_r=\widehat{K_r}(0)=0$, Lemma 3.1 gives, up to an additive constant,
$$w(x)=\int_0^1K_r(x-t)\,d\nu_w(t)=\int_0^1K_r(x-t)\,d\rho(t) .\tag{3.1}$$

(a) For any $x,y$, $\ w(x)-w(y)=\int[K_r(x-t)-K_r(y-t)]d\rho(t)\le\operatorname{osc}(K_r)\,
\rho([0,1))=A\,\Omega_r/r!$, so $\operatorname{osc}w\le A\Omega_r/r!$; by Rem. 1.2 the same bound
holds for $\|w\|_\infty$ after the normalization $w(1)=0$. Taking $\rho=A\delta_{t_0}$ gives
$w=A\,K_r(\cdot-t_0)+\text{const}$, whose oscillation is exactly $A\Omega_r/r!$; choosing $t_0$
so that $\{-t_0\}$ is an extremum point of $K_r$ makes $w(1)=w(0)=\min w$ (resp. $\max w$), so
that $\|w\|_\infty=\operatorname{osc}w$ as well. This $w$ is $w^\star$, and it lies in
$\mathrm{BV}^k$ with $\nu_{w^\star}=-A\,dx+A\delta_{t_0}\ge-A\,dx$: admissible. Equality in the
first display forces the existence of $x,y$ with $K_r(x-t)=\max K_r$ and $K_r(y-t)=\min K_r$ for
$\rho$-a.e. $t$; since $\max$ and $\min$ of $K_r$ on the circle are each attained at a **single**
point (Lem. 3.2$'$ below), this forces $\rho$ to be a single Dirac mass.

(b) $\widehat w(1)=\widehat{K_r}(1)\widehat\rho(1)$ by (3.1), and $|\widehat{K_r}(1)|=(2\pi)^{-r}$,
$|\widehat\rho(1)|=\bigl|\int e^{-2\pi it}d\rho\bigr|\le\rho([0,1))=A$ with equality iff
$e^{-2\pi it}$ is $\rho$-a.e. constant, i.e. iff $\rho$ is a Dirac mass. Hence
$2|\widehat w(1)|\le2A/(2\pi)^r$ with equality exactly for $w^\star$.

(c) Take $\nu_w=-A$ off an interval $I_\mu$ of length $\mu$ and $\nu_w=A(1-\mu)/\mu$ on $I_\mu$:
admissible, in $W^{r,\infty}$, with $\|\nu_w\|_\infty=A(1-\mu)/\mu\to\infty$ as $\mu\to0^+$;
mollifying keeps it in $C^{r}$. For the total variation, write $\rho=\rho_{\mathrm{ac}}
+\rho_{\mathrm s}$ with masses $a+s=A$; then $|\nu_w|([0,1))=\int_0^1|{-A}+\rho'_{\mathrm{ac}}|
+s\le A+a+s=2A$, with equality iff $\rho_{\mathrm{ac}}=0$, i.e. $\nu_w=-A$ a.e. $\blacksquare$

**Lemma 3.2$'$ (unique extrema of $B_r$ on the circle).** **[PROVED modulo the two [CITED-unverified]
Bernoulli zero counts; verified symbolically for $r\le8$]** For every $r\ge2$, $B_r$
attains its maximum and its minimum on $\mathbb R/\mathbb Z$ each at exactly one point, so the
same holds for $K_r=-B_r(\{\cdot\})/r!$. *Proof.* $B_r'=rB_{r-1}$, so the interior critical points
are the zeros of $B_{r-1}$ in $(0,1)$, and $x\equiv0$ must be added (it is a critical point when
$B_{r-1}(0)=0$ and a corner otherwise). Three cases, using the two **classical zero counts**
(Lehmer, *Amer. Math. Monthly* **47** (1940) 533–538; NIST DLMF 24.4; Nörlund) — **[CITED-unverified]**,
not read at source, but verified symbolically for $r\le8$ (numerics group 2):
*(i)* $r=2$: $B_1(x)=x-\tfrac12$ has the single zero $\tfrac12$ (the minimum of $B_2$), and
$x\equiv0$ is a corner with $B_2(0)=\tfrac16>B_2(\tfrac12)$, a strict maximum: two extremal
points, each simple.
*(ii)* $r$ even $\ge4$: $B_{r-1}$ has odd index $\ge3$ and vanishes on $[0,1]$ exactly at
$0,\tfrac12,1$; on the circle that is the two points $0$ and $\tfrac12$, carrying $B_r(0)=B_r$ and
$B_r(\tfrac12)=(2^{1-r}-1)B_r$, distinct.
*(iii)* $r$ odd $\ge3$: $B_{r-1}$ has even index and has **exactly two zeros in $(0,1)$**,
symmetric about $\tfrac12$; $x\equiv0$ is not critical since $B_r'(0)=rB_{r-1}(0)=rB_{r-1}\ne0$.
Again exactly two extremal points, and $B_r(1-x)=-B_r(x)$ makes them a strict max and a strict
min. $\blacksquare$
*(The **value** in Thm. 3.3(a) is PROVED outright for all $k$ and does not use this lemma; only
the word "exactly" in the attainment clause does.)*

### 3.3 Level $k=1$ from scratch: the parabola arc

**Proposition 3.4 ($k=1$, elementary).** **[PROVED]** Let $A>0$ and let $w$ be $1$-periodic and
convex-up-to-$A$, i.e. $w''\ge-A$ in the sense of measures. Then
$\operatorname{osc}w\le A/8$, with equality exactly for the translates of
$$w^\star(x)=\tfrac{A}{2}\,\{x\}\bigl(1-\{x\}\bigr)\qquad
\bigl(=-\tfrac A2\bigl[B_2(\{x\})-B_2(0)\bigr]\bigr),$$
the **arc of the downward parabola of curvature $-A$ through consecutive integers**: $w^\star$ is
$C^0$, piecewise quadratic, $w^{\star\prime\prime}=-A$ off $\mathbb Z$, and $w^{\star\prime}$
jumps up by $A$ at each integer.

*Proof (no kernels).* $v:=w+A(\cdot)^2/2$ is convex on $\mathbb R$, so $v$ lies below its chords:
for $a<x<b$, $\ v(x)\le\frac{b-x}{b-a}v(a)+\frac{x-a}{b-a}v(b)$. Subtracting $Ax^2/2$ and using
that the linear interpolant of $t^2$ at $a,b$ minus $x^2$ equals $(x-a)(b-x)$,
$$w(x)\ \le\ \frac{b-x}{b-a}\,w(a)+\frac{x-a}{b-a}\,w(b)+\frac A2\,(x-a)(b-x),
\qquad a\le x\le b.\tag{3.2}$$
Let $m=\min w$, attained at $x_m$, and $M=\max w$, attained at $x_M\in(x_m,x_m+1)$. Apply (3.2)
with $a=x_m$, $b=x_m+1$ (so $w(a)=w(b)=m$ by periodicity) and $x=x_M$:
$$M\ \le\ m+\tfrac A2(x_M-a)(b-x_M)\ \le\ m+\tfrac A2\cdot\tfrac14 ,$$
since $(x-a)(b-x)\le\frac14$ when $b-a=1$. Hence $\operatorname{osc}w=M-m\le A/8$. Equality
forces $x_M-a=b-x_M=\frac12$ and equality in the convexity chord bound on all of $[a,b]$, i.e.
$v$ affine there, i.e. $w$ the parabola arc of curvature $-A$ through $(a,m)$, $(b,m)$: this is
$w^\star$ shifted. Admissibility of $w^\star$: it is
concave on each $(n,n+1)$ with $w''=-A$ there and a positive jump $A$ of $w'$ at each integer, so
$w''\ge-A$; and $\operatorname{osc}w^\star=w^\star(\tfrac12)-w^\star(0)=A/8$. $\blacksquare$

This is Thm. 3.3(a) at $r=2$: $\Omega_2=\operatorname{osc}B_2=B_2(0)-B_2(\tfrac12)=\tfrac16
+\tfrac1{12}=\tfrac14$, and $\Omega_2/2!=1/8$.

### 3.4 Smooth approximants: the $\mu$-family, and sup versus max

**Proposition 3.5 ($C^\infty$ profiles approaching the extremum).** **[PROVED]** For
$0<\mu<1$ let
$$\nu_\mu:=-A\ \text{on }[\mu,1),\qquad \nu_\mu:=A\frac{1-\mu}\mu\ \text{on }[0,\mu),$$
extended $1$-periodically, and let $w_\mu$ be the periodic solution of $w^{(r)}_\mu=\nu_\mu$
normalized by $w_\mu(1)=0$. Then $w_\mu\in W^{r,\infty}$ is admissible, $\|w_\mu\|_\infty\to
A\Omega_r/r!$ as $\mu\downarrow0$ (strictly from below, and monotonically over the tested range
— numerics group 9), and $\|w^{(r)}_\mu\|_\infty=A(1-\mu)/\mu\to\infty$. Mollifying $\nu_\mu$ inside $[0,\mu)$ gives $C^\infty$ admissible profiles with the
same limit. Consequently
$$W_k(q;C^{k+1})=W_k(q;W^{k+1,\infty})=W_k(q;\mathrm{BV}^k)=(1-q)\frac{\Omega_{k+1}}{(k+1)!},$$
but the value is **attained only in $\mathrm{BV}^k$**: in $C^{k+1}$ (the class of Prop. G and
Thm. B) it is a strict supremum, approached and never reached. The same holds for $\widehat W_k$
(the $\mu$-family has $|\widehat{\rho_\mu}(1)|\to1-q$).

*Non-attainment needs no zero count.* If $w\in C^{k+1}$ (or merely $W^{k+1,\infty}$) then $\rho$
is absolutely continuous, so $|\widehat\rho(1)|<A$ strictly and (b) is already not attained; and
for (a), $K_r(x-\cdot)$ is not $\rho$-a.e. equal to $\max K_r$ (an a.c. measure charges no single
point), so $\operatorname{osc}(K_r*\rho)<A\operatorname{osc}K_r$ strictly. **Prop. 3.5 is therefore
independent of Lem. 3.2$'$**, unlike the word "exactly" in Thm. 3.3(a).

*Proof.* $\nu_\mu\ge-A$ and $\int_0^1\nu_\mu=A(1-\mu)-A(1-\mu)=0$, so $w_\mu$ exists and is
admissible by Lemma 2.2(1); $\rho_\mu=\nu_\mu+A\,dx=\frac A\mu\mathbf 1_{[0,\mu)}dx$ is the
uniform probability measure on $[0,\mu)$ times $A$, and $\rho_\mu\to A\delta_0$ weak-$*$, so
$w_\mu\to w^\star$ uniformly by (3.1) and continuity of $K_r$ off the knot (for $r\ge2$, $K_r$ is
continuous, so the convergence is uniform on the circle). Strictness in $C^{k+1}$: equality in
Thm. 3.3(a) forces $\rho$ to be a Dirac, which is not absolutely continuous. $\blacksquare$

**Remark 3.6 (why $\|w^{(k+1)}\|_\infty$ is the wrong norm — and the card's $\mu$).** The card's
trial family "$w^{(k+1)}=-A$ on measure $1-\mu$, $=A(1-\mu)/\mu$ on measure $\mu$, optimize
$\mu$" is exactly Prop. 3.5, and the optimization is degenerate: the objective is monotone in
$\mu$ and the optimum sits at the boundary $\mu=0$, where the density leaves $L^\infty$ but the
*measure* survives. This also settles Thm. 3.3(c): the supremum of $\|w^{(k+1)}\|_\infty$ over
admissible profiles is $+\infty$, so that quantity carries no information; the finite, sharp
substitutes are $\operatorname{osc}w$, the fundamental amplitude, and the total variation
$|w^{(k+1)}|([0,1))\le2(1-q)$.

### 3.5 Closed forms, and exactly how much the cosine leaves on the table

**Corollary 3.7 (closed forms).** **[PROVED]** With $\Omega_r=\operatorname{osc}_{[0,1]}B_r$:

* **$k$ odd** ($r=k+1$ even): $\ \Omega_r=|B_r|\bigl(2-2^{1-r}\bigr)$ (extrema at $x=0$ and
  $x=\tfrac12$), and since $|B_r|=2\,r!\,\zeta(r)/(2\pi)^r$,
  $$\frac{W_k(q)}{1-q}=\frac{\Omega_{k+1}}{(k+1)!}=\frac{2\,\zeta(k+1)\bigl(2-2^{-k}\bigr)}{(2\pi)^{k+1}} ,
  \qquad \frac{\text{cosine}}{\text{sharp}}=\frac1{\zeta(k+1)\bigl(2-2^{-k}\bigr)} .$$
  In particular $k=1$: $\ W_1=(1-q)/8$, ratio $4/\pi^2$; $k=3$: $\ W_3=(1-q)/384$, ratio
  $48/\pi^4$; $k=5$: $\ W_5=(1-q)/15360$, ratio $480/\pi^6$.
* **$k=2$** ($r=3$): $B_3$ has its extrema at $x=\frac{3\mp\sqrt3}6$, $\Omega_3=\sqrt3/18$, so
  $\ W_2(q)=(1-q)\sqrt3/108=0.0160375\ldots(1-q)$.
* **general $k$**: $\Omega_{k+1}/(k+1)!=\dfrac4{(2\pi)^{k+1}}\ \operatorname*{osc}_{x}
  \Bigl[\tfrac12\sum_{n\ge1}n^{-(k+1)}\cos\bigl(2\pi nx+\tfrac{(k+1)\pi}2\bigr)\Bigr]$, and
  $\Omega_{k+1}/(k+1)!\sim4/(2\pi)^{k+1}$ (an asymptotic equivalence — both sides tend to $0$),
  so the cosine ratio $\to\tfrac12$.
* **the odd-$k$ ratio is $<\tfrac12$ strictly, for every odd $k$** **[PROVED]**: with
  $\lambda(r):=\sum_{n\ \mathrm{odd}}n^{-r}=(1-2^{-r})\zeta(r)$ one has
  $\zeta(r)\bigl(2-2^{1-r}\bigr)=2\lambda(r)$, so
  $$\frac{\text{cosine}}{\text{sharp}}\Big|_{k\ \mathrm{odd}}=\frac1{2\lambda(k+1)}<\frac12
  \qquad\text{since }\lambda(k+1)>1 .$$
  Half of the "alternating about $\tfrac12$" observation is thus a theorem, not numerics; that the
  even-$k$ ratios exceed $\tfrac12$ remains **[NUMERICAL]** (checked for $k\le6$).
* **two more closed forms** **[PROVED]**: $k=2$ gives $\ \dfrac{\text{cosine}}{\text{sharp}}
  =\dfrac{9\sqrt3}{\pi^3}=0.5027517$, and $k=7$ (where $\Omega_8=\tfrac{17}{256}$) gives
  $\ \dfrac{80640}{17\pi^8}=0.4999224$.

**Table (all entries $\times(1-q)$; ratio $=$ cosine value $/$ sharp value).** **[PROVED]/[NUMERICAL]**

| $k$ | cosine $\operatorname{osc}=2\varepsilon^{\max}_k$ | sharp $W_k$ | ratio (sup norm) | sharp fundamental $\widehat W_k$ | ratio (fundamental) |
|---|---|---|---|---|---|
| 1 | $1/(2\pi^2)=0.0506606$ | $1/8=0.125$ | $4/\pi^2=0.4052847$ | $2/(4\pi^2)$ | $1/2$ |
| 2 | $0.00806288$ | $\sqrt3/108=0.01603751$ | $0.5027517$ | $2/(2\pi)^3$ | $1/2$ |
| 3 | $0.00128325$ | $1/384=0.00260417$ | $48/\pi^4=0.4927671$ | $2/(2\pi)^4$ | $1/2$ |
| 4 | $0.000204235$ | $0.000407636$ | $0.5010230$ | $2/(2\pi)^5$ | $1/2$ |
| 5 | $0.0000325050$ | $1/15360=0.0000651042$ | $480/\pi^6=0.4992775$ | $2/(2\pi)^6$ | $1/2$ |

**Answer to the card's question, verbatim.** *In the sup norm the cosine window achieves
$4/\pi^2=40.53\%$ of the sharp window at $k=1$, and $\to50\%$ as $k\to\infty$ (alternating
about $\tfrac12$: $50.28\%,\ 49.28\%,\ 50.10\%,\ 49.93\%$ at $k=2,3,4,5$). In the
fundamental-amplitude norm it achieves exactly $50\%$ at every $k$ and every $q$. It is **not**
within $5\%$ of optimal in any of these norms.* The structural reason is one line: the admissible
set is $\{\rho\ge0,\ \rho(\text{circle})=1-q\}$, and the cosine profile corresponds to
$\rho=(1-q)(1+\cos2\pi x)\,dx$ — a *spread-out* measure, which loses a factor $2$ in
$|\widehat\rho(1)|$ against the optimal Dirac. The cosine spends half its budget keeping
$w^{(k+1)}$ above $-(1-q)$ *on average*; the Bernoulli monospline spends none, sitting at the
floor $-(1-q)$ everywhere except at one knot.

### 3.6 Relation to the classical constants

**Remark 3.8 (Favard / Akhiezer–Krein, and what is and is not cited).**
The *two-sided* problem — maximize $\operatorname{osc}w$ over $1$-periodic $w$ with
$\|w^{(r)}\|_\infty\le A$ — is the classical Favard / Akhiezer–Krein problem, whose extremal is
the **Euler spline** ($w^{(r)}=\pm A$, alternating, equal half-periods) and whose constant is the
Favard constant
$$K_r=\frac4\pi\sum_{j\ge0}\frac{(-1)^{j(r+1)}}{(2j+1)^{r+1}},\qquad K_0=1,\ K_1=\frac\pi2,\
K_2=\frac{\pi^2}8 ,$$
in the normalization $\tfrac12(2\pi)^r\operatorname{osc}w\le K_r\|w^{(r)}\|_\infty$ for
$1$-periodic $w$ (equivalently: the $2\pi$-periodic class $W^r_\infty$ has
$E_0=K_r$).

**The *values* are ours, not a citation** **[PROVED from the series]**: for $r$ odd the sign
$(-1)^{j(r+1)}$ is $+1$ and the sum is $\lambda(r+1)=\sum_{n\ \mathrm{odd}}n^{-(r+1)}$, while for
$r$ even it alternates and the sum is the Dirichlet beta $\beta(r+1)$; with
$\lambda(2)=\pi^2/8$, $\beta(3)=\pi^3/32$, $\lambda(4)=\pi^4/96$, $\beta(5)=5\pi^5/1536$,
$$K_1=\tfrac4\pi\lambda(2)=\tfrac\pi2,\quad K_2=\tfrac4\pi\beta(3)=\tfrac{\pi^2}8,\quad
K_3=\tfrac4\pi\lambda(4)=\tfrac{\pi^3}{24},\quad K_4=\tfrac4\pi\beta(5)=\tfrac{5\pi^4}{384},
\qquad K_r\ \longrightarrow\ \tfrac4\pi ,$$
the limit because both $\lambda(r+1),\beta(r+1)\to1$ (numerics group 7). So nothing here depends on
a web source; what *is* cited is the **attribution** and Favard's **extremal theorem**
($E_0(W^r_\infty)=K_r$, extremal the Euler spline) — the only genuinely cited object.
**[CITED-unverified]** for the primary sources: J. Favard, *Sur les meilleurs procédés d'approximation de certaines classes de
fonctions par des polynômes trigonométriques*, Bull. Sci. Math. **61** (1937) 209–224 and
243–256; N. I. Akhiezer and M. G. Krein (1937/1938); and N. P. Korneichuk, *Exact Constants in
Approximation Theory*, Encyclopedia of Mathematics and its Applications **38**, Cambridge
University Press 1991 (Russian original Nauka, Moscow 1987), Ch. 3 (Favard's problem, Euler
splines) and Ch. 5 (monosplines, one-sided problems) — the book's existence, series and
publication data were confirmed by search (Cambridge Core, Google Books), but **no theorem
number in it was read at source**, so no statement here rests on it. Reading one theorem number
there would convert the "classical folklore" hedge below into a real citation; secondary
pointers: Zhensykbaev and Ligun on one-sided spline approximation, and I. J. Schoenberg,
*Cardinal Spline Interpolation* (CBMS **12**, SIAM 1973) for the Euler-spline/monospline
dichotomy.

The problem solved in §3 is the **one-sided** variant, $w^{(r)}\ge-A$ with no upper bound. Its
extremal is not the Euler spline but the **Bernoulli monospline** — the single-knot perfect
spline — and the constant is $\Omega_r/r!$ rather than a Favard constant. The two are close but
genuinely different; in the $2\pi$-normalization above, our constant is
$\tfrac12(2\pi)^r\Omega_r/r!$, i.e.
$$r=1:\ \pi=2K_1;\quad r=2:\ \tfrac{\pi^2}4=2K_2;\quad
r=3:\ \tfrac{\pi^3\sqrt3}{27}=\tfrac{8\sqrt3}9K_3=1.5396007\,K_3;\quad
r=4:\ \tfrac{(2\pi)^4}{768}=\tfrac85K_4$$
**[PROVED]** (from $\Omega_1=1$, $\Omega_2=\frac14$, $\Omega_3=\frac{\sqrt3}{18}$,
$\Omega_4=\frac1{16}$ and $K_1=\frac\pi2,K_2=\frac{\pi^2}8,K_3=\frac{\pi^3}{24},
K_4=\frac{5\pi^4}{384}$) — so the tempting "one-sided $=2\times$ two-sided" identity is **true
only at $r=1,2$ and false thereafter**; we claim no relation. Indeed the ratio has a limit,
$$\frac{\tfrac12(2\pi)^r\Omega_r/r!}{K_r}\ \longrightarrow\ \frac{2}{4/\pi}=\frac\pi2=1.5707963
\qquad(r\to\infty)$$
**[PROVED]** (numerator $\to2$ by $\Omega_r/r!\sim4/(2\pi)^r$, denominator $\to4/\pi$) — which is
why $r=3,4$ sit at $1.5396$ and $1.6$, and why the exact $2$ at $r=1,2$ is the anomaly rather
than the rule. The proof of Thm. 3.3 is self-contained
(three lines of linear programming over a simplex of measures) and does not use any cited
constant. Provenance: *the classical one-sided extremal problem for periodic functions is not
new; the Bernoulli-monospline extremal is classical folklore (monosplines, Korneichuk Ch. 3–5);
what is new here is the identification of the impostor window of Prop. G / Thm. B with
$\mathrm P_{k+1}(1-q)$, the reduction lemma that makes the identification exact, and the
resulting constants and ratios.*

---

## 4. Level $1$: Proposition G with the sharp constant

**Proposition 4.1 (sharp form of Prop. G, same normalization as `deformed_factorial.md` §4).**
**[PROVED]** Let $q\in(0,1)$, $f_q(x)=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)$, and let $w$ be
$1$-periodic with $w(1)=0$, $w\not\equiv0$. Put $F=f_q+w$ and $\mathfrak
F_w:=\Phi_q^{-1}[F(\cdot+1)]$ on $(-1,\infty)$. Then:

1. $\mathfrak F_w$ satisfies (R) and (N), and $\mathfrak F_w(n)=\mathfrak F_q(n)$ for all
   integers $n\ge0$, for **every** such $w$ (Prop. G(1),(2) verbatim).
2. $\Phi_q\circ\mathfrak F_w$ is convex on $(-1,\infty)$ — axiom (C$_1$) — **iff**
   $w''\ge-(1-q)$ in the sense of measures (Lemma 2.2).
3. Hence $\ \|w\|_\infty\le\dfrac{1-q}8$, and this is **attained**, uniquely up to integer
   translation and sign of the placement, by the **periodic parabola**
   $$\boxed{\ w^\star_1(x)=-\frac{1-q}2\ \operatorname{dist}(x,\mathbb Z)^2
   \ =\ -\frac{1-q}2\min\bigl(\{x\}^2,(1-\{x\})^2\bigr),\qquad
   \min w^\star_1=w^\star_1\bigl(\tfrac12\bigr)=-\frac{1-q}8\ }$$
   ($w^\star_1\le0$ and $w^\star_1(n)=0$, exactly the sign convention of $p_\varepsilon$;
   $w^{\star\prime\prime}_1=-(1-q)$ off $\tfrac12+\mathbb Z$, with an upward jump $1-q$ of
   $w^{\star\prime}_1$ at each half-integer; $F''=q\psi'(x)\,dx+(1-q)\sum_n\delta_{n+1/2}\ge0$).
4. $\mathfrak F_{w^\star_1}$ is also strictly increasing on $[1,\infty)$ — axiom (C$_0$) — since
   $|w^{\star\prime}_1|\le(1-q)/2$ while $f_q'(x)\ge\frac32(1-q)+q\psi(2)$ for $x\ge2$: Prop. G(4)
   survives verbatim.
5. $\Phi_q\circ\mathfrak F_{w^\star_1}$ is neither eventually $2$-convex nor eventually
   $2$-concave, for a reason even cruder than Prop. G(6): a $2$-convex or $2$-concave function on
   an open interval is $C^1$ there — Popoviciu's regularity theorem at $n=3$, cited in Lem. 2.1 —
   and $F'$ has an upward jump of $1-q$ at every half-integer.
   (For the smooth approximants $w_\mu$ of Prop. 3.5 the original argument of Prop. G(6) applies
   unchanged: $w_\mu'''$ takes the values $-(1-q)\cdot$ and $+(1-q)(1-\mu)/\mu\cdot$ times the
   mollifier, so $\varepsilon(2\pi)^3$ is replaced by $(1-q)$ for $\mu\le\frac12$, and
   $F'''=-\delta(x)+w_\mu'''$ changes sign in every unit interval past
   $x=1+\sqrt{q/(1-q)}$.)

**Corollary 4.2 (what Prop. G leaves on the table).** **[PROVED]** At $\varepsilon
=\varepsilon^{\max}_1=(1-q)/4\pi^2$ the file's impostor has
$p_\varepsilon(\tfrac32)=-2\varepsilon=-(1-q)/2\pi^2=-0.0506606\,(1-q)$, whereas the sharp one has
$w^\star_1(\tfrac32)=-(1-q)/8=-0.125\,(1-q)$:
$$\frac{\text{cosine amplitude}}{\text{sharp amplitude}}=\frac{4}{\pi^2}=0.4052847\ldots$$
The sharp impostor is $\pi^2/4=2.4674\ldots$ times deeper. Remarks G.2 and B.2 ("the window is
*sufficient*, not necessary; $4\pi^2$ is optimal for the profile $\cos2\pi x$ only") are thereby
made exact in both directions: **within the cosine family $\varepsilon\le(1-q)/(2\pi)^{k+1}$ is
necessary and sufficient** (Lemma 2.2 applied to $p_\varepsilon$, whose $(k+1)$-st derivative has
minimum $-\varepsilon(2\pi)^{k+1}$), **and over all profiles the sharp constant is
$\Omega_{k+1}/(k+1)!$, not $2/(2\pi)^{k+1}$.**

---

## 5. Does the finite range ever bind? — and what the extremal does at low order

**5.1 For the order-$k$ axiom: never.** **[PROVED]** This is Lemma 2.2(1): admissibility at
infinity implies admissibility on all of $(0,\infty)$, because the correction
$q\,\ell_k^{(k+1)}(x)$ is *positive everywhere*, not merely eventually. So the "global" problem
on $(0,\infty)$, the "eventual" problem on $[B,\infty)$, and the limiting problem
$\mathrm P_{k+1}(1-q)$ all have the **same** admissible set and the same value. There is no
finite-range side condition, and no analogue of the $j<k$ pathology of Rem. B.3 at order $j=k$.
The one place the finite range does anything is the *strict* relaxation on a bounded interval
noted in Rem. 2.3: on $(0,B)$ alone one may take $\nu_w\ge-[(1-q)+q\ell_k^{(k+1)}(B)]$, and the
window grows by the factor $1+q\ell_k^{(k+1)}(B)/(1-q)$, which decreases to $1$ as $B\to\infty$
and, as $B\downarrow0$, increases to $1+q\,\ell_k^{(k+1)}(0^+)/(1-q)$ — **finite for every
$k\ge2$** ($\ell_2^{(3)}(0^+)=2\zeta(2)=3.2898681$, $\ell_3^{(4)}(0^+)=1.3286315$,
$\ell_4^{(5)}(0^+)=0.8136393$) and infinite only at $k=1$, where $\ell_1^{(2)}=\psi'\sim x^{-2}$
(Rem. 2.3). That is the quantitative content of "a bounded interval cannot select"
(Prop. H of `deformed_factorial.md`), not a constraint on our problem.

**5.2 For $j<k$: the extremal is only eventually $j$-convex, exactly like the cosine — and the
blame lies with $f_k$, not with the profile.** **[NUMERICAL]** At $k=2$, $q=\tfrac12$, with
$w^\star$ the Bernoulli monospline (knot at $x\equiv(3-\sqrt3)/6=0.2113249$, $\|w^\star\|_\infty
=(1-q)\sqrt3/108=0.0080188$), $F=f_2+w^\star$ has
$$F'(0.1)=+0.0405144,\ F'(0.2)=-0.0316356,\ F'(0.3)=-0.0482064,\ F'(0.5)=-0.0425728,\
F'(0.8)=+0.0190000,$$
$$F''(0.1)=-0.7845501,\ F''(0.2)=-0.6621198,\ F''(0.3)=-0.0587950,\ F''(0.5)=+0.1076080,$$
with $F'(1)=+0.0875281$, $F''(1)=+0.3895216$ and both increasing thereafter — the same picture as
Rem. B.3 reports for the cosine ($F'(0.2)=-0.0048$, $F''(0.1)=-0.655$, …), with comparable
magnitudes. **So the answer to the card's question is: yes, the extremal profile is also only
*eventually* admissible at the lower orders $j<k$, and Rem. B.3 is not an artefact of the cosine
profile.** Moreover the effect is not caused by the perturbation at all: subtracting
$w^{\star\prime\prime}(0.1)=-0.1943376$ gives $f_2''(0.1)=-0.5902125<0$, i.e. **the canonical
$f_2$ itself is not convex near the origin**. Rem. B.3's structural explanation ($\mathcal
P_k^{(j+1)}$ small near $0$, $\ell_k^{(j+1)}$ negative there) is confirmed: the lower-order
failure belongs to the level-$k$ object — and, by Cor. 5.1 below, **no admissible profile
whatsoever can repair it**.

**Corollary 5.1 (every derivative of an admissible profile is small, and hence the lower-order
failure is unrepairable).** **[PROVED]** For $w\in\mathcal W_k(q)$ and $0\le j\le k$,
$$\operatorname{osc}w^{(j)}\ \le\ (1-q)\,\frac{\Omega_{k+1-j}}{(k+1-j)!},\qquad\text{in
particular}\quad \operatorname{osc}w^{(k)}\le1-q\ \ (\Omega_1=1),$$
and since $\int_0^1w^{(j)}=0$ for $j\ge1$, also $\max w^{(j)}\le(1-q)\Omega_{k+1-j}/(k+1-j)!$.
*Proof:* $w^{(j)}$ is the periodic mean-zero solution of $(w^{(j)})^{(k+1-j)}=\nu_w$, so
$w^{(j)}=K_{k+1-j}*\rho$ up to a constant by Lemma 3.1, and the argument of Thm. 3.3(a) applies
verbatim with $r$ replaced by $r-j$. $\blacksquare$
Consequently at $k=2$, $q=\tfrac12$: $\max w''\le\tfrac12$ for **every** admissible profile,
while $f_2''(0.1)=-0.5902125$, so $F''(0.1)\le-0.0902125<0$ always. (The fine print at $k=2$ is
benign: $w''$ is BV hence bounded, so $dw'=w''dx$ is absolutely continuous and $F''$ carries no
singular part; convexity near $0.1$ is therefore equivalent to $f_2''+w''\ge0$ a.e. there.) **No $1$-periodic profile keeping
$f_2+w$ $2$-convex can also make it convex on all of $(0,\infty)$** — the $j<k$ globality of
Thm. B(4) fails not for the cosine, not for the extremal, but for the whole admissible class.

---

## 6. The third-strip analogue: a nonlinear constraint that linearises exactly

Notation of `third_strip_order.md` §4: $\lambda$ the Koenigs multiplier, $\ell=\ln\lambda$,
$\eta$ the generator of the flow, $u(h)=\ell h+p(h)$ the Koenigs coordinate of the perturbed
continuation $T_{[p]}$, $p$ $1$-periodic with $p(0)=0$, $\sigma=\operatorname{sign}\eta(T)$,
$m=\inf\eta'$ and (new here) $M:=\sup\eta'$ over the relevant component of $J\setminus\{L\}$.

**Lemma 6.1 (the exact criterion, and its linearisation).** **[PROVED]** By the transport
identity (2.3) of `third_strip_order.md`, $T_{[p]}$ has the selecting sign of curvature
($\sigma T''\ge0$: convex for $a<1$, concave for $a>1$) **iff**
$$Q(h):=u''(h)+\eta'\bigl(T_{[p]}(h)\bigr)\,u'(h)^2\ \ge\ 0\qquad(u=\ell\,\cdot+p).$$
If $\eta'\equiv c$ is constant, then, because
$$\bigl(e^{c\,u}\bigr)''=c\,e^{cu}\bigl(u''+c\,u'^2\bigr)=c\,e^{cu}\,Q ,$$
$$\boxed{\ Q\ge0\iff v:=e^{c\,(\ell h+p(h))}\ \text{is convex on }\mathbb R
\iff v>0\ \text{convex with}\ v(h+1)=\mu\,v(h),\ \mu:=\lambda^{c}. }$$
For non-constant $\eta'$, **and only when $0<m\le\eta'\le M$** (both bounds strictly positive:
dividing by $M$ is what turns $u''+Mu'^2\ge0$ into "$e^{Mu}$ convex", and "$e^{mu}$ convex
$\Rightarrow u''+mu'^2\ge0$" reverses if $m<0$ — and $m<0$ does occur, at $(q,a)=(0.99,0.999)$ by
Rem. 3.6 of `third_strip_order.md`), one gets the sandwich: $e^{mu}$ convex $\Rightarrow Q\ge0
\Rightarrow e^{Mu}$ convex. *(The first implication is the sufficient condition
actually used in Thm. 4.1 of that file — but in exact form, not after dropping the cross term.)*

**Theorem 6.2 (the third-strip extremal problem, constant-$\eta'$ model).** **[PROVED]** Fix
$c>0$ and $\ell<0$ (the concave regime $1<a<a_+(q)$; the other regime is the mirror image), put
$$s:=c\,|\ell|=c\,|\ln\lambda|>0,\qquad \mu=e^{-s}\in(0,1).$$
Among $1$-periodic $p$ with $p(0)=0$ and $e^{c(\ell h+p)}$ convex,
$$\boxed{\ \sup\|p\|_\infty=\frac{\Delta(s)}{c},\qquad
\Delta(s):=\ln\frac{1-e^{-s}}{s}+\frac s{1-e^{-s}}-1\ }$$
and the supremum is attained **in the Lipschitz class** — $p$ continuous, piecewise real-analytic,
with one corner per period — and **not** in the real-analytic class in which Thm. 4.1 of
`third_strip_order.md` is stated, exactly as in Thm. 3.3/Prop. 3.5 ($\mathrm{BV}^k$ yes,
$C^{k+1}$ no); smooth admissible profiles approaching the bound are obtained by mollifying
$\sigma_v$ as in Prop. 3.5. The extremum is realised by the profile whose $v=e^{cu}$ is the
**piecewise-linear**
geometric-periodic convex function with one kink per period,
$$v(h)=\frac{\mu}{1-\mu}\Bigl(\frac1{1-\mu}-h\Bigr)\ \ (0\le h\le1),\qquad v(h+1)=\mu v(h),$$
i.e. $\ p(h)=\tfrac1c\ln\bigl[v(h)\mu^{-h}\bigr]+\text{const}$, whose extremum sits at
$h^*=\frac1{1-\mu}-\frac1s\in(\tfrac12,1)$. As $s\to0$, $\Delta(s)=\frac{s^2}8-\frac{s^4}{576}+O(s^5)$ (the cubic term vanishes; referee addendum 2026-08-27, sympy series), so $\Delta(s)<s^2/8$ strictly for all $s>0$ — the bound test group 6 asserts — and
$$\sup\|p\|_\infty\ \longrightarrow\ \frac{c\,\ell^2}8 ,$$
**the level-$1$ constant $A/8$ of Prop. 3.4 with $A=c\,\ell^2$** — as it must be, since for small
$\ell$ and small $p$ the criterion linearises to $p''\ge-c\,\ell^2$.

*Proof.* Write $v''=\sigma_v\ge0$ (a measure). Convexity plus $v(h+1)=\mu v(h)$ with $\mu<1$
forces $v\downarrow0$ at $+\infty$, so $v(h)=\int_h^\infty(t-h)\,d\sigma_v(t)$ and, conversely,
this formula produces a positive convex $v$ with $v(h+1)=\mu v(h)$ for **any** nonnegative
$\sigma_v$ with $\sigma_v(E+1)=\mu\,\sigma_v(E)$ — i.e. for an arbitrary nonzero nonnegative
measure $\sigma_0$ on $[0,1)$, extended by that scaling. Put $V(h):=v(h)\mu^{-h}$, which is
$1$-periodic; then $c\,p=\ln V-\ln V(0)$ and
$$c\cdot\operatorname{osc}p=\ln\frac{\max V}{\min V} .$$
(As in Rem. 1.2, $\sup\|p\|_\infty=\sup\operatorname{osc}p$ because the class is translation
invariant: if $v$ is positive convex with $v(\cdot+1)=\mu v$, so is $v(\cdot+\tau)$ for every
$\tau$, and multiplying $v$ by a positive constant shifts $p$ by a constant — so the extremum of
$p$ may be placed at the integers, where the normalization $p(0)=0$ bites.)
Now $V$ is **linear** in $\sigma_0$: $V(h)=\int_0^1\varphi_h(t)\,d\sigma_0(t)$ with the strictly
positive kernel $\varphi_h(t)=\mu^{-h}\sum_{n\,:\,t+n>h}\mu^n\,(t+n-h)$. Hence, by the mediant
inequality for a ratio of integrals against a nonnegative measure, for any $h_1,h_2$
$$\frac{V(h_1)}{V(h_2)}=\frac{\int\varphi_{h_1}d\sigma_0}{\int\varphi_{h_2}d\sigma_0}
\ \le\ \sup_{t\in[0,1)}\frac{\varphi_{h_1}(t)}{\varphi_{h_2}(t)}
\ \le\ \sup_{t}\ \frac{\max_hV_{\delta_t}(h)}{\min_hV_{\delta_t}(h)} ,$$
with equality for $\sigma_0=\delta_{t}$ at the maximizing $t$ — so the extremal is a single Dirac,
and by translation invariance we may take $t_0=0$. Then
$\sigma_v=\sum_{n\ge0}\mu^n\delta_n$ (plus the tail $n<0$, irrelevant to $v$ on $[0,1]$ up to the
scaling), and for $0\le h\le1$
$$v(h)=\sum_{n\ge1}\mu^n(n-h)=\frac{\mu}{(1-\mu)^2}-h\frac{\mu}{1-\mu} ,$$
the stated piecewise-linear $v$. With $\beta:=1-\mu$ and $s=\ln(1/\mu)$,
$\ln V(h)=\text{const}+\ln(\beta^{-1}-h)+sh$ is strictly concave on $[0,1]$, so $\min V=V(0)=V(1)$
(at the kink) and $\max V=V(h^*)$ with $\beta^{-1}-h^*=1/s$. Hence
$$\ln\frac{\max V}{\min V}=\ln\frac{1/s}{1/\beta}+s\,h^*=\ln\frac\beta s+\frac s\beta-1=\Delta(s),$$
and $\operatorname{osc}p=\Delta(s)/c$; normalising $p(0)=0$ with the kink (resp. $h^*$) at the
integers gives $\|p\|_\infty=\operatorname{osc}p$ with $p\ge0$ (resp. $p\le0$, the sign
convention of Thm. 4.1). The expansion of $\Delta$ is elementary. $\blacksquare$

**Corollary 6.3 (what the cosine achieves in the third strip).** **[PROVED for the model;
NUMERICAL for the ratio]** With $c=m$, Thm. 4.1's window $\varepsilon_*=m\ell^2/
\bigl(4\pi\sqrt{\pi^2+m^2\ell^2}\bigr)$ gives $\operatorname{osc}p_{\varepsilon_*}=2\varepsilon_*$,
so
$$\frac{\text{cosine}}{\text{sharp (model)}}=\frac{s^2}{2\pi\,\Delta(s)\sqrt{\pi^2+s^2}},
\qquad s=m|\ell| ,$$
which $\to4/\pi^2=0.40528\ldots$ as $s\to0$ — **the same $4/\pi^2$ as at level $1$ of the
factorial hierarchy** (Cor. 4.2), and the same near-parabolic limit in which Cor. 4.3 of
`third_strip_order.md` says the window closes like $\ell^2$. Numerically the ratio is
$0.405283,\ 0.405136,\ 0.404358,\ 0.401634,\ 0.391512,\ 0.360276$ at
$s=0.01,\,0.1,\,0.25,\,0.5,\,1,\,2$ (§7, group 6) — decreasing in $s$, so $4/\pi^2$ is the
*best* the cosine ever does in the third strip too.

**Remark 6.4 (what is open).** **[OPEN]** For the true, non-constant $\eta'$ the problem is
*not* the constant-$c$ model: Thm. 6.2 with $c=m$ gives admissible profiles (a valid lower bound
for the sharp window) and with $c=M$ an upper bound, and these coincide only when $\eta'$ is
constant on the range. Two further gaps: (i) the extremal $p$ is only Lipschitz (a kink per
period), so, exactly as in §3.4, the supremum is **not attained in the real-analytic class** in
which Thm. 4.1 is stated — smooth approximants exist by the same mollification as Prop. 3.5;
(ii) the file's $\varepsilon_*$ is itself not the sharp cosine window, since its proof discards
$m\,p'^2\ge0$; the sharp cosine window solves
$\min_\theta\{-4\pi^2\varepsilon\cos\theta+m(\ell-2\pi\varepsilon\sin\theta)^2\}=0$ and is
slightly larger. Both are recorded as open refinements, not corrections.

---

## 7. Numerical verification

`tests/test_window_sharpness.py`, run with `.venv/bin/python`. Eleven top-level groups — the
extremality check 6$'$ runs from inside group 6 — (groups 2, 6$'$ and
10 added in referee round 1; all Bernoulli extrema are now located by bisection on $B_{r-1}$ to
full precision, not by a grid scan — the source of the round-0 error D2).

| # | what is checked | against |
|---|---|---|
| 1 | $\Omega_r=\operatorname{osc}B_r$ and the closed forms $|B_r|(2-2^{1-r})$ ($r$ even), $\sqrt3/18$ ($r=3$); $W_k/(1-q)=\frac18,\frac{\sqrt3}{108},\frac1{384},\ldots$; the cosine ratios $4/\pi^2,\ 48/\pi^4,\ 480/\pi^6$ and their alternating convergence to $\tfrac12$ | Thm. 3.3(a), Cor. 3.7 |
| 2 | **both classical Bernoulli zero counts**: $B_j$ has one zero in $(0,1)$ (at $\tfrac12$) for $j$ odd, and exactly two (symmetric about $\tfrac12$, with $B_j(0)\ne0$) for $j$ even, $1\le j\le8$ | Lem. 3.2$'$ |
| 2$'$ | $\max B_r$ and $\min B_r$ on the circle are each attained at a single point, $2\le r\le7$ | uniqueness in Thm. 3.3(a) |
| 3 | $w^{\star(k+1)}=-(1-q)$ off the knot, $w^\star(\mathbb Z)=0$, $\|w^\star\|_\infty=(1-q)\Omega_{k+1}/(k+1)!$; $F^{(k+1)}>0$ on $(0,\infty)$; and $1.05\,w^\star$ is admissible at $x=0.05$ but **not** at $x=1000$ | Lem. 2.2, §5.1 |
| 4 | discretized LP over grid values ($N=100,200$; cyclic $(k+1)$-st differences $\ge-(1-q)h^{k+1}$; maximize $w_d-w_0$ over all offsets $d$), $k=1,2$, $q\in\{0.25,0.5,0.9\}$ | Thm. 3.3(a) |
| 5 | discretized LP over Fourier modes ($M=4,8,16,32$), maximizing the fundamental amplitude | Thm. 3.3(b) |
| 6 | $\Delta(s)$ against a brute-force scan of the single-kink family; $\Delta(s)=\frac{s^2}8-\frac{s^4}{576}+O(s^5)$; the third-strip cosine ratios | Thm. 6.2, Cor. 6.3 |
| 6$'$ | **extremality**: for $s\in\{0.25,0.5,1,2,4\}$, $40$ random $2$–$4$-atom $\sigma_0$ and a $60$-point uniform $\sigma_0$ all give $\ln(\max V/\min V)$ **strictly below** $\Delta(s)$, while the single Dirac reproduces $\Delta(s)$ to $<5\cdot10^{-11}$ | the Dirac step of Thm. 6.2 |
| 7 | $K_1,\dots,K_4$ **derived from the defining series** via $\lambda(2)=\frac{\pi^2}8$, $\beta(3)=\frac{\pi^3}{32}$, $\lambda(4)=\frac{\pi^4}{96}$, $\beta(5)=\frac{5\pi^5}{1536}$, and independently from the Euler spline; the exact ratios $2,2,\frac{8\sqrt3}9,\frac85$; and one-sided$/K_r=1.5711191,\,1.5708003,\,1.5707964$ at $r=8,12,16\to\pi/2$ | Rem. 3.8 |
| 8 | the $k=2$, $q=\frac12$ values of §5.2 **to $10^{-6}$, not merely their signs**; $f_2''(0.1)=-0.5902125$, $f_2'(0.3)<0$; $f_2''(0.1)+(1-q)<0$ with $\max w^{\star\prime\prime}\le1-q$ | §5.2, Cor. 5.1 |
| 9 | the $\mu$-family oscillation increases to $W_k$ from below | Prop. 3.5 |
| 10 | $\ell_k^{(k+1)}(0^+)=2\zeta(2),\ 3(\zeta(2)-\zeta(3)),\ 4(\zeta(2)-3\zeta(3)+2\zeta(4))$ for $k=2,3,4$ (series $=$ closed form to $10^{-18}$), all finite, while $\zeta(2,10^{-3})>10^6$ at $k=1$ | Rem. 2.3, §5.1 (D1) |

**Group 4, the headline numbers.** **[NUMERICAL]**

| $k$ | $q$ | sharp $(1-q)\Omega_{k+1}/(k+1)!$ | LP, $N=100$ | LP, $N=200$ | rel. err. $N{=}200$ | LP $\operatorname{argmax}/N$ ($N{=}200$) |
|---|---|---|---|---|---|---|
| 1 | 0.25 | 0.09375000 | 0.09375000 | 0.09375000 | $1.8\cdot10^{-15}$ | 0.500 |
| 1 | 0.50 | 0.06250000 | 0.06250000 | 0.06250000 | $2.4\cdot10^{-15}$ | 0.500 |
| 1 | 0.90 | 0.01250000 | 0.01250000 | 0.01250000 | $2.6\cdot10^{-15}$ | 0.500 |
| 2 | 0.25 | 0.01202813 | 0.01203056 | 0.01202918 | $8.7\cdot10^{-5}$ | 0.575 |
| 2 | 0.50 | 0.00801875 | 0.00802038 | 0.00801945 | $8.7\cdot10^{-5}$ | 0.575 |
| 2 | 0.90 | 0.00160375 | 0.00160407 | 0.00160389 | $8.7\cdot10^{-5}$ | 0.575 |

At $k=1$ the LP reproduces $(1-q)/8$ to machine precision (the discrete problem is *exactly* the
continuous one there, the extremal being a quadratic spline on the grid), and the maximizer sits
at offset $\tfrac12$ from the knot, as Prop. 3.4 says. At $k=2$ the LP converges to
$(1-q)\sqrt3/108$ at rate $O(h)$ and the offset converges to $\frac{3+\sqrt3}6-\frac{3-\sqrt3}6
=\frac1{\sqrt3}=0.57735$, the distance between the two extrema of $B_3$ — again as predicted.

**Group 5.** The truncated-Fourier LP has an exact answer of independent interest: with
$\rho=w^{(k+1)}+A\ge0$ a nonnegative trigonometric polynomial of degree $M$ with
$\widehat\rho(0)=A$, Fejér's inequality $|\widehat\rho(1)|\le\widehat\rho(0)\cos\frac\pi{M+2}$ is
attained, so the LP value is
$$2|\widehat w(1)|_{\max,M}=\frac{2(1-q)}{(2\pi)^{k+1}}\cos\frac\pi{M+2}\ \nearrow\
\frac{2(1-q)}{(2\pi)^{k+1}} ,$$
matched by the LP to better than $10^{-5}$ relative at $M=4,8,16,32$ for $k=1,2$ and
$q\in\{0.25,0.5,0.9\}$ **[NUMERICAL]** (Fejér's inequality itself: **[CITED-unverified]**, not
used in any proof above). The cosine window is exactly half the $M\to\infty$ limit, to machine
precision, at every tested $(k,q)$.

---

## 8. Summary of what is proved, and under what hypotheses

| statement | rests on | label |
|---|---|---|
| **Lem. 2.1**: $k$-convexity of $F=f_k+w$ $\iff$ $F^{(k+1)}\ge0$ as a measure | **Popoviciu's regularity theorem** ($n$-convex on an open interval $\Rightarrow C^{n-2}$ with convex $(n-2)$-nd derivative), plus Def. 0.4 of `deformed_factorial.md` | **PROVED modulo [CITED-unverified] Popoviciu** — the hinge of the file (reused in Prop. 4.1(5)); in $C^{k+1}$ it is unconditional |
| **Lem. 3.2$'$**: $\max B_r$, $\min B_r$ each attained at one circle point, $r\ge2$ | $B_r'=rB_{r-1}$ + the two classical Bernoulli zero counts; $r=2$ separately | **[CITED-unverified]** zero counts, verified symbolically for $r\le8$ |
| **Lem. 2.2 (Reduction)**: admissible $\iff\ w^{(k+1)}\ge-(1-q)$; eventual $=$ global | Sign Lemma 2.3 ($\ell_k^{(k+1)}>0$, decreasing, $\sim1/x$) + Cor. 2.4 of `deformed_hierarchy.md` | **PROVED** |
| **Thm. 3.3(a) value**: $\sup\|w\|_\infty=(1-q)\Omega_{k+1}/(k+1)!$ | Lem. 2.2 + Lem. 3.1 + linearity over the simplex of measures | **PROVED**, unconditionally, for all $k$ |
| **Thm. 3.3(a) attainment**: *exactly* by the Bernoulli monospline | equality analysis + Lem. 3.2$'$ | **PROVED given the [CITED] zero counts**; independently verified for $r\le8$ |
| **Thm. 3.3(b)**: $\sup2|\widehat w(1)|=2(1-q)/(2\pi)^{k+1}=2\varepsilon^{\max}_k$ | same | **PROVED** |
| **Thm. 3.3(c)**: $\sup\|w^{(k+1)}\|_\infty=+\infty$; $\sup\mathrm{TV}=2(1-q)$ | the $\mu$-family | **PROVED** |
| **Prop. 3.4**: $k=1$, $\operatorname{osc}\le A/8$, extremal the parabola arc | chord inequality for $w+Ax^2/2$ | **PROVED** (elementary, kernel-free) |
| **Prop. 3.5**: value unchanged in $C^{k+1}$, **not attained** there (also for $\widehat W_k$) | weak-$*$ approximation of $\delta$; non-attainment needs no zero count | **PROVED**, independent of Lem. 3.2$'$ |
| **Cor. 3.7**, the table, the ratios $4/\pi^2$, $48/\pi^4$, $480/\pi^6$, $9\sqrt3/\pi^3$, $80640/(17\pi^8)$ | $|B_{2m}|=2(2m)!\zeta(2m)/(2\pi)^{2m}$; $\Omega_3=\frac{\sqrt3}{18}$, $\Omega_8=\frac{17}{256}$ | **PROVED** |
| **odd-$k$ ratio $=1/(2\lambda(k+1))<\tfrac12$ strictly**; even-$k$ ratios $>\tfrac12$ | $\zeta(r)(2-2^{1-r})=2\lambda(r)$, $\lambda(r)>1$ | **PROVED** (odd $k$); **NUMERICAL** (even $k$, $k\le6$) |
| **§4**: Prop. G sharpened; $w^\star_1=-\frac{1-q}2\operatorname{dist}(x,\mathbb Z)^2$; cosine $=4/\pi^2$ of sharp | Prop. 3.4 + Lem. 2.2 | **PROVED** |
| **§5.1**: the finite range never binds at order $k$ | Lem. 2.2(1) | **PROVED** |
| **§5.2**: the extremal is only *eventually* $j$-convex for $j<k$; the cause is $f_k$ itself | $k=2$, $q=\frac12$ evaluation | **NUMERICAL** |
| **Cor. 5.1**: $\operatorname{osc}w^{(j)}\le(1-q)\Omega_{k+1-j}/(k+1-j)!$; hence at $k=2,q=\frac12$ **no** admissible profile makes $F$ convex on $(0,\infty)$ | Lem. 3.1 + Thm. 3.3(a) at order $r-j$; the value $f_2''(0.1)=-0.5902125$ | **PROVED** (numerical constant) |
| **Lem. 6.1**: $Q\ge0\iff e^{c(\ell h+p)}$ convex, for $\eta'\equiv c>0$; sandwich **only when $0<m\le\eta'\le M$** | transport identity (2.3) of `third_strip_order.md` | **PROVED** ($m<0$ occurs — Rem. 3.6 there — and is excluded) |
| **Thm. 6.2**: $\sup\|p\|_\infty=\Delta(s)/c$, $s=c|\ln\lambda|$; extremal $=$ one-kink geometric-periodic convex $v$, attained **in the Lipschitz class** and not in the real-analytic one | representation $v(h)=\int_h^\infty(t-h)d\sigma_v$; mediant inequality | **PROVED** (constant-$\eta'$ model); extremality stress-tested against multi-atom $\sigma_0$ (group 6$'$) |
| **Cor. 6.3**: third-strip cosine ratio $\to4/\pi^2$ as $\lambda\to1$ | $\Delta(s)=s^2/8-s^4/576+O(s^5)$ | **PROVED** / **NUMERICAL** for the table |
| the third-strip problem with non-constant $\eta'$; the sharp cosine window there | — | **OPEN** (Rem. 6.4) |
| Favard constants $K_1,\dots,K_4$ and $K_r\to4/\pi$; one-sided$/K_r\to\pi/2$ | derived from the defining series ($\lambda(2),\beta(3),\lambda(4),\beta(5)$) — no web source needed | **PROVED** |
| Favard's *extremal theorem* $E_0(W^r_\infty)=K_r$ (Euler spline); Fejér's inequality | attribution only; nothing proved here depends on either | **CITED-unverified** (Favard 1937; Akhiezer–Krein; Korneichuk 1991 Chs. 3, 5) |

### Open questions

1. **[OPEN]** The third strip with genuinely non-constant $\eta'$ (Rem. 6.4). The sandwich
   $\Delta(m|\ell|)/m\le\sup\|p\|_\infty\le\Delta(M|\ell|)/M$ is all we have; the exact problem
   is a one-sided constraint with a *state-dependent* coefficient, $u''+\eta'(T_{[p]})u'^2\ge0$,
   and $T_{[p]}$ depends on $p$ — genuinely nonlinear, no simplex structure.
2. **[OPEN]** Sharp windows for the *simultaneous* axiom "$j$-convex for all $j\le k$ on
   $[B,\infty)$" — by §5.2 this is nonempty only for $B$ past the (level-dependent) point where
   $f_k$ itself becomes $j$-convex, and the sharp constant there is not $\Omega_{k+1}/(k+1)!$.
3. **[OPEN]** The same extremal problem in the $L^p$ norms $1\le p<\infty$: the simplex argument
   gives $\sup\|w\|_p=(1-q)\|K_{k+1}\|_p$ by the same Dirac extremal *only if* $\|\cdot\|_p$ is
   convex along the flow — it is, so this should be routine, but it is not written out here.
4. **[OPEN]** A Lean formalization of Prop. 3.4 ($k=1$) would need only the chord inequality;
   the general case needs Bernoulli polynomials with their oscillation, which Mathlib has in
   part.
5. **[OPEN]** *(referee round 1)* Two citations should be read at source before submission:
   **Popoviciu's regularity theorem** (Lem. 2.1 — the hinge; currently **[CITED-unverified]**) and
   one theorem number in **Korneichuk Ch. 5** for the Bernoulli-monospline extremal, which would
   convert the "classical folklore" hedge of Rem. 3.8 into a real citation. The two classical
   Bernoulli zero counts of Lem. 3.2$'$ (Lehmer 1940 / DLMF 24.4) are in the same position.
6. **[OPEN]** That the *even*-$k$ cosine ratios exceed $\tfrac12$ is still numerical ($k\le6$); the
   odd-$k$ half is now proved ($1/(2\lambda(k+1))<\tfrac12$, §3.5). A uniform proof would need the
   sign of $\Omega_{r}/r!-4/(2\pi)^{r}$ for $r$ odd.
7. **[OPEN]** Whether the constant $\Omega_{k+1}/(k+1)!$ has a role in the $q\to1$ degeneration
   analogous to Rem. G.2: it is $q$-independent, so the whole $q$-dependence of the sharp window
   sits in the factor $1-q$, exactly as for the cosine window. That the *shape* of the extremal
   is $q$-independent while its *size* is proportional to $1-q$ is the cleanest form of "the
   window is the deformation".
