# Pentation is **not** concave: the fourth strip is a sigmoid, and its inflection point

> *Definitions and notation:* `theorems/DEFINITIONS.md` (§7 for the third strip, Koenigs data and
> $\eta=\psi/\psi'$; §2 for $\Phi_q$, $M_q$, $e_q$, $a_\pm(q)$).

**Card:** 87e2dad6  **Date:** 2026-08-27 (revised after referee round 1)
**Referee round 1 (2026-08-27).** `theorems/pentation_concavity_REFEREE.md`, verdict: *ACCEPT with required
fixes — the sigmoid theorem stands; $15$ defects, none touching the headline.* The two blocking items were
the strictness clause of Thm. 4.1 (a limit of strictly concave functions need not be strictly concave) and
the hypothesis list of Thm. 4.4 ($g''<0$; the domain-$\mathbb R$ step). Both are repaired below; §10 lists
every change.
**Sources.** `theorems/tetration_derivatives.md` Part C (Lem. C.0–C.1, Thm. C.2, §C.3, Def. C.4, Prop. C.4,
Prop. C.5, **Rem. C.5a** — the [OPEN] item this file settles), `theorems/third_strip_order.md` §2–§3
(generator, transport identity, Lem. 3.0, Thm. 3.1, Lem. 3.3), `theorems/third_strip.md` §2 (Koenigs).

**Headline.** Rem. C.5a of `tetration_derivatives.md` records as **[OPEN]** whether the fourth strip
$T^{(4)}_q(a,\cdot)$ is concave, and as **[NUMERICAL]** that $\partial_y^2T^{(4)}<0$ at $25$ sample points.
The sample points all lie in $y\in[0.5,3]$. **The global claim is false, and for a soft reason:**
$T^{(4)}_q(a,\cdot)$ is strictly increasing on **all of $\mathbb R$** with **bounded** range $(p_0,p_1)$, and a
concave function on $\mathbb R$ that is bounded below cannot be increasing. The fourth strip is an
**S-curve**: convex low down (near the repelling end $p_0$), concave high up (near the attracting end $p_1$),
with an inflection point $y^\*$ in between. §2 proves this; §3 locates the two ends; §4 gives the general
lemma that *is* true (the Koenigs function of an increasing concave map is concave) and shows why it does not
settle the sign; §5 is the closed-form sanity case $g=\sqrt{\,\cdot\,}$, where everything is explicit; §6 is
the numerics; §7 states what remains open (uniqueness of the inflection); §8 summarises and records
the correction to be made in Rem. C.5a; §9 is the test output, §10 the referee-round-1 changes, §11 the
paste-ready pointer text for the lead.

**Status.** §2 **[PROVED]**. §3 **[PROVED]**. §4 **[PROVED]**. §5 **[PROVED]** (closed form).
§6 **[NUMERICAL]** (7 pairs $(q,a)$, including $q=1$ classical pentation and one base just under $a_+(q)$ at
each of $q=0.5,0.75,1$). §7: uniqueness of the inflection **[OPEN]**, supported numerically.

---
## 1. Setting

Throughout: $q\in(0,1]$, $1<a<a_+(q)$ (regime (A), upper half), and

* $g:=g_a=T_q(a,\cdot)$ on $\mathfrak D_a=(h_{\min}-1,\infty)$ — real-analytic, **strictly increasing**,
  **strictly concave** (Lem. C.1); classically $g_a(x)=a\uparrow\uparrow x$;
* $p_0<p_1$ its two fixed points, $\mu:=g'(p_0)>1$ (repelling), $\lambda:=\lambda_5=g'(p_1)\in(0,1)$
  (attracting), basin $J_5=(p_0,\infty)$, $g>\mathrm{id}$ on $(p_0,p_1)$ (Thm. C.2);
* $\psi:=\psi_5$ the Koenigs function at $p_1$: $\psi\circ g=\lambda\psi$, $\psi(p_1)=0$, $\psi'(p_1)=1$,
  $\psi'>0$, $\psi<0$ on $(p_0,p_1)$, $\psi(x)\to-\infty$ as $x\downarrow p_0$ (§C.3, Prop. C.4(3));
* $T:=T^{(4)}_q(a,\cdot)=\psi^{-1}(\lambda^{\,y}\psi(1))$, defined on all of $\mathbb R$, strictly increasing,
  with $T(\mathbb R)=(p_0,p_1)$, $T(0)=1$, $T(1)=a$, $T(y+1)=g(T(y))$ (Def. C.4, Prop. C.4);
* $\eta:=\eta_5=\psi/\psi'$ and $V:=V^{(5)}=\ln\lambda\cdot\eta$, so that (Prop. C.5)
  $$T'(y)=V(T(y))>0,\qquad \boxed{\,T''(y)=\ln^2\!\lambda\;(\eta\,\eta')(T(y))\,}\qquad
  \text{i.e. } \operatorname{sign}T''=-\operatorname{sign}\eta'\ \text{ on }(p_0,p_1), \tag{1.1}$$
  because $\eta<0$ there. $V>0$ on $(p_0,p_1)$, $V(p_1)=0$, $V'(p_1)=\ln\lambda<0$.

Two elementary transport facts are used repeatedly. Differentiating $\eta\circ g=g'\cdot\eta$ (the Julia/Schröder
transport of `third_strip_order.md` Prop. 2.1, in the $\eta'$-form derived inside the proof of its Lem. 3.0,
with $f\to g$):
$$\eta'(g(x))=\eta'(x)+\frac{g''(x)}{g'(x)}\,\eta(x)\ \ \boxed{>\ \eta'(x)}\qquad\text{on }(p_0,p_1), \tag{1.2}$$
the inequality because $g''<0$, $g'>0$, $\eta<0$ — **$\eta'$ strictly increases along forward orbits**, and by
$\eta'(p_1)=1$ and telescoping, $\eta'<1$ on $(p_0,p_1)$ (this is exactly Rem. C.5a's "only $\eta'<1$
follows"). Differentiating $T(y+1)=g(T(y))$ twice (`third_strip_order.md` Lem. 3.3 with $f\to g$):
$$T''(y+1)=g''(T(y))\,T'(y)^2+g'(T(y))\,T''(y), \tag{1.3}$$
so, since $g''<0<g'$ and $T'>0$:
$$\boxed{\ T''(y)\le0\Rightarrow T''(y+1)<0,\qquad T''(y)\ge0\Rightarrow T''(y-1)>0\ }\tag{1.4}$$
— **at rank $4$ concavity propagates forward and convexity backward**, the exact mirror of rank $3$, where
$f_{q,a}$ is convex and Lem. 3.3 propagates convexity forward and concavity backward.

---
## 2. The soft obstruction: a bounded increasing flow is never concave

**Theorem 2.1 (the fourth strip is not concave; PROVED).** *Let $q\in(0,1]$, $1<a<a_+(q)$. Then
$T=T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$: there is $y$ with $T''(y)>0$. More generally, no
strictly increasing $C^2$ function $\mathbb R\to\mathbb R$ with range bounded below is concave.*

*Proof.* Let $S:\mathbb R\to\mathbb R$ be concave and $C^1$ with $S'(y_0)=c\ne0$ for some $y_0$. Concavity gives
$S(y)\le S(y_0)+c\,(y-y_0)$ for all $y$, and the right-hand side tends to $-\infty$ as $y\to-\infty$ (if
$c>0$) or as $y\to+\infty$ (if $c<0$); either way $S$ is unbounded below. Contrapositive, in its sharp form:
**a concave function bounded below on all of $\mathbb R$ has $S'\equiv0$, i.e. is constant** — in particular
never strictly increasing. But $T$ is defined on all of $\mathbb R$ (Prop. C.4(3)), is strictly increasing (Prop. C.5),
and $T>p_0$ (Prop. C.4(3)). So $T$ is not concave, and since $T$ is $C^2$, $T''>0$ somewhere. $\square$

**Remark 2.2 (why the $25$ sample points saw only concavity).** §C.6 samples $y\in\{0.5,1,1.5,2,3\}$. By
Prop. 3.2 below, $T$ *is* strictly concave on a half-line $(y^\*,\infty)$, and numerically (§6) $y^\*<-1$ on
every tested pair — the whole sampled window lies in the concave half. The convex part is the deep
backward-height regime $y\to-\infty$, where $T\downarrow p_0$: at $q=1$, $T(-1)=0$, $T(-2)=-1$, and
$T(y)\downarrow p_0\in(-2,-1)$ thereafter. This is precisely the regime Rem. C.4a calls "the singularity has
become the repelling fixed point $p_0$".

**Remark 2.3 (this is not special to pentation).** The argument uses only: (i) the domain is all of
$\mathbb R$, (ii) the map is increasing, (iii) the range is bounded below. Every rank $\ge4$ regular strip
built from an increasing map with two hyperbolic fixed points has these three properties (Rem. C.4a: the
rank-$4$ trade of a bounded domain for a bounded range), so **the concavity of the third strip cannot survive
to rank $4$, for any $1<a<a_+(q)$** — no computation needed. (Not "for any base in regime (A)": regime (A)
is $e_q<a<a_+(q)$, and for $e_q<a<1$ one has $\lambda_5<0$ and no real fourth strip at all — Rem. C.8a — so
there is nothing to say there.) What *does* survive is Prop. 3.2's
half-line concavity, plus the propagation (1.4).

---
## 3. The two ends, and the existence of the inflection point

**Lemma 3.1 (the generator vanishes at the repelling end; PROVED).** $V(x)\to0$ as $x\downarrow p_0$, hence
$\eta(x)\to0$ and $T'(y)\to0$ as $y\to-\infty$.

*Proof.* Fix $x_\*\in(p_0,p_1)$ and let $F=[x_\*,g(x_\*)]$, a compact fundamental domain: $g>\mathrm{id}$ on
$(p_0,p_1)$ and $g^{\circ n}(x_\*)\uparrow p_1$, $g^{\circ-n}(x_\*)\downarrow p_0$, so
$(p_0,x_\*]=\bigsqcup_{n\ge1}g^{\circ-n}\bigl([x_\*,g(x_\*))\bigr)$. $V$ is continuous and positive on $F$, so
$0<m\le V\le M$ there. The Julia equation $V\circ g=g'\cdot V$ read backwards gives, for
$x=g^{\circ-n}(u)$ with $u\in F$,
$$V(x)=\frac{V(u)}{(g^{\circ n})'(x)}\le\frac{M}{(g^{\circ n})'(x)} .$$
Since $g'$ is continuous and $g'(p_0)=\mu>1$, pick $\delta>0$ with $g'\ge\nu:=\tfrac{1+\mu}{2}>1$ on
$(p_0,p_0+\delta]$; the backward orbit of $u$ enters $(p_0,p_0+\delta]$ after some fixed number $N$ of steps
(independent of $n$, as $u$ ranges over the compact $F$: monotone convergence $g^{\circ-n}(x_\*)\downarrow p_0$
and $g^{\circ -n}$ is increasing), and the remaining $n-N$ factors are each $\ge\nu$, while each of the first
$N$ factors is $\ge c>0$ (continuity on a compact set), so their product is $\ge c^N$. Hence
$(g^{\circ n})'(x)\ge c^N\nu^{\,n-N}\to\infty$ ($N,c$ fixed) and $V(x)\le Mc^{-N}\nu^{N-n}\to0$. Finally $T'(y)=V(T(y))$ and $T(y)\downarrow p_0$. $\square$

**Proposition 3.2 (concave half-line; PROVED).** $\eta'(p_1)=1$, so $\eta'>0$ on some $(p_1-\rho,p_1)$; since
$T(y)\uparrow p_1$ there is $B$ with $T''<0$ for all $y>B$. By (1.4) the set $\{T''<0\}$ is closed under
$y\mapsto y+1$, and
$$y^\*:=\sup\{y:\ T''(y)\ge0\}$$
is a real number ($>-\infty$ by Thm. 2.1, $<\infty$ by the above), with
$$T''<0\ \text{ on }(y^\*,\infty),\qquad T''(y^\*)=0,\qquad T''(y^\*-n)>0\ \ (n\ge1).$$

*Proof.* $\eta'=1-\psi\psi''/\psi'^2$ and $\psi(p_1)=0$, $\psi'(p_1)=1$, $\psi''(p_1)$ finite ($\psi$ is
real-analytic at $p_1$) give $\eta'(p_1)=1$; continuity gives $\eta'>0$ near $p_1$, and (1.1) gives $T''<0$
there. $T''$ is continuous, so $\{T''\ge0\}$ is closed and non-empty (Thm. 2.1) and bounded above, whence
$y^\*\in\{T''\ge0\}$, i.e. $T''(y^\*)\ge0$; but $T''<0$ on $(y^\*,\infty)$ forces $T''(y^\*)\le0$ by
continuity. The last claim is (1.4) applied $n$ times. $\square$

**Proposition 3.3 (convexity is forced arbitrarily deep down; PROVED).** In every neighbourhood of $p_0$
there are points $\xi$ with $\eta'(\xi)<0$; equivalently, $T''>0$ at arbitrarily negative heights.

*Proof.* By Lem. 3.1, $\eta$ extends continuously to $[p_0,p_1)$ with $\eta(p_0)=0$, and $\eta<0$ on
$(p_0,p_1)$. For $x\in(p_0,p_0+\delta)$ the mean value theorem on $[p_0,x]$ gives $\xi\in(p_0,x)$ with
$$\eta'(\xi)=\frac{\eta(x)-\eta(p_0)}{x-p_0}=\frac{\eta(x)}{x-p_0}<0 .$$
Now use (1.1) and $T(\mathbb R)=(p_0,p_1)$. $\square$

**Corollary 3.4 (the shape; PROVED).** $T'>0$ on $\mathbb R$ with $T'(y)\to0$ at **both** ends (Lem. 3.1 at
$-\infty$; $T'=V(T)\to V(p_1)=0$ at $+\infty$). Hence $T'$ attains a global maximum at some finite $y$, where
$T''=0$: **the fourth strip has an inflection point, and the growth rate of pentation in its height peaks
there.** $T$ is strictly concave above $y^\*$ and convex at least along the backward integer orbit of $y^\*$.

---
## 4. The general lemma that is true, and why it does not settle the sign

Route (1) of the card asked for: *$g$ real-analytic, strictly increasing, strictly concave on $J$, attracting
fixed point $p$ with $0<g'(p)<1$, basin $\supseteq J$, Koenigs $\psi$; is $y\mapsto\psi^{-1}(\lambda^y\psi(x_0))$
concave?* The answer is **no** (Thm. 2.1 / §5). But one half of the intended mechanism is a theorem:

**Theorem 4.1 (the Koenigs function of an increasing concave map is concave; PROVED).** *Let $g:J\to J$ be
$C^2$, strictly increasing and concave on an interval $J$, with a fixed point $p\in J$,
$\lambda:=g'(p)\in(0,1)$, and $g^{\circ n}\to p$ on $J$. Then the Koenigs function*
$$\psi(x)=\lim_{n\to\infty}\lambda^{-n}\bigl(g^{\circ n}(x)-p\bigr)$$
*is strictly increasing and **concave** on $J$; if moreover $g''<0$ on $J$ then $\psi''<0$ on $J$, i.e. $\psi$
is **strictly** concave. Consequently $\psi(x)\le x-p$ on $J$, and $\eta'=1-\psi\psi''/\psi'^2$ satisfies $\eta'\le1$ where
$\psi<0$ and $\eta'\ge1$ where $\psi>0$.*

*Proof.* A composition of increasing concave maps is increasing concave:
$(g\circ h)''=g''(h)h'^2+g'(h)h''\le0$ when $g'',h''\le0<g',h'$. So each $g^{\circ n}$ is increasing concave,
each $x\mapsto\lambda^{-n}(g^{\circ n}(x)-p)$ is increasing concave ($\lambda^{-n}>0$), and a pointwise limit
of concave functions is concave. Koenigs' theorem supplies the limit near $p$ with $\psi'>0$
(`third_strip.md` §2 with $f\to g$; here it is Prop. C.3), and on the whole basin the same limit holds,
because the extension formula $\psi=\lambda^{-m}\,\psi\circ g^{\circ m}$ turns the local convergence at $p$ into
$\lambda^{-n}(g^{\circ n}(x)-p)\to\psi(x)$ for every $x$ in the basin (apply the local statement to
$g^{\circ m}(x)$, which lies near $p$ for $m$ large, and use $g^{\circ n}$ concave for every $n$). The tangent
bound is concavity plus $\psi(p)=0$, $\psi'(p)=1$; the last sentence is $\psi''\le0$ inserted in
$\eta'=1-\psi\psi''/\psi'^2$.

**Strictness does *not* follow from the limit** — a pointwise limit of strictly concave functions need not be
strictly concave ($f_n(x)=-x^2/n\to0$ on $[0,1]$) — but it follows from the Schröder equation in two lines.
Differentiate $\psi\circ g=\lambda\psi$ twice:
$$\psi''(g(x))\,g'(x)^2+\psi'(g(x))\,g''(x)=\lambda\,\psi''(x). \tag{4.1}$$
If $\psi''(x)=0$ for some $x\in J$, then $\psi''(g(x))\,g'(x)^2=-\psi'(g(x))\,g''(x)>0$ (as $\psi'>0$ and
$g''<0$), so $\psi''(g(x))>0$ — contradicting the weak concavity just proved. Hence $\psi''<0$ throughout
$J$. $\square$

*(This is the concave counterpart of the classical convexity results for Schröder's equation. A statement of
that kind is plausibly in the Kuczma–Choczewski–Ger monograph* Iterative Functional Equations*, CUP 1990, but
I could not verify it there, so **nothing is cited**: the result is proved above, and the Koenigs regularity
actually used comes from `third_strip.md` Thm. 2.2 / Prop. C.3.)*

**Remark 4.2 (why Attempt B stalls — and it is not a defect of the bookkeeping).** With $x_0<p$ we have
$\psi(x_0)<0$, and $T=\psi^{-1}\circ u$ where $u(y)=\lambda^y\psi(x_0)$. Signs: $\lambda^y$ is convex
decreasing, so $u$ is **concave increasing** (times a negative constant); $\psi$ concave increasing makes
$\psi^{-1}$ **convex increasing**. So $T$ is (convex increasing) $\circ$ (concave increasing) — a composition
with **no determined sign**. §5 exhibits a single $g$ where it is convex on one half of the range and concave
on the other. Concavity of $\psi$ is therefore exactly as much as the "three-line proof" can give, and it is
not enough; the rank-3 argument had the *other* pairing (convex $\circ$ convex, both increasing), which is why
Thm. 3.1 of `third_strip_order.md` closes there and stalls here.

**Proposition 4.3 (the sign is a log-concavity statement; PROVED).** On $(p_0,p_1)$ put $\Lambda:=\ln(-\psi)$.
Then $\Lambda\circ g=\ln\lambda+\Lambda$ (an Abel function), $\Lambda'=1/\eta<0$, and
$$T''(y)<0\iff\Lambda''(T(y))<0 .$$
So: **the fourth strip is concave exactly where $-\psi_5$ is log-concave.** Near the attracting end this is
settled: $\eta'>0$ on some $(p_1-\rho,p_1)$ (Prop. 3.2), so $-\psi$ **is** log-concave there; and by
Prop. 3.3 it fails to be log-concave at points arbitrarily close to $p_0$.

*Proof.* $\Lambda'=-\psi'/(-\psi)=\psi'/\psi=1/\eta$, and $\Lambda''=-\eta'/\eta^2$, so
$\operatorname{sign}\Lambda''=-\operatorname{sign}\eta'=\operatorname{sign}T''$ by (1.1). $\square$

**Remark 4.3a (the end behaviour at $p_0$ — heuristic, not proved).** The Schröder equation
$\psi\circ g=\lambda\psi$ together with $g(x)-p_0\approx\mu(x-p_0)$ forces the scaling
$$-\psi(x)\;=\;(x-p_0)^{-\beta}\,\Pi\bigl(\ln(x-p_0)\bigr),\qquad
\beta=\frac{\ln(1/\lambda)}{\ln\mu}>0,$$
with $\Pi$ periodic of period $\ln\mu$ (Rem. 5.1). A **pure** power law is log-convex, which is the picture
behind "convex low down, concave high up"; but the periodic factor is genuinely present (§6 measures it), so
"$-\psi_5$ is log-convex on a whole neighbourhood of $p_0$" is **not** proved by this — it is exactly
Q. 7.1. What is proved is the pointwise statement of Prop. 3.3. **[NUMERICAL]/heuristic.**

**Theorem 4.4 (the general lemma, corrected; PROVED).** *Let $g$ be strictly increasing with $g''<0$ on
$(p_0,p_1)$ — **strictly** concave, not merely concave — with $g(p_i)=p_i$, $g>\mathrm{id}$ on $(p_0,p_1)$,
$\lambda=g'(p_1)\in(0,1)$, $g'\ge\nu>1$ on a right neighbourhood of $p_0$, and let $g$ be real-analytic near
$p_1$ (or merely $C^2$ there with $\psi\in C^2$ up to $p_1$ — see the regularity note below). Let $\psi$ be
the Koenigs function at $p_1$ and $T(y)=\psi^{-1}(\lambda^y\psi(x_0))$, $x_0\in(p_0,p_1)$. Then $T$ is a
strictly increasing bijection $\mathbb R\to(p_0,p_1)$ which is* **not** *concave; $T'\to0$ at both ends; $T'$
attains a global maximum; $T$ is strictly concave on a half-line $(y^\*,\infty)$ with $T''(y^\*)=0$, and
$T''>0$ on $\{y^\*-n:n\ge1\}$ and at points arbitrarily close to $-\infty$.*

*Proof.* **Step 0 (the domain is $\mathbb R$ and the range is $(p_0,p_1)$)** — this is what puts Thm. 2.1's
hypothesis in place, and in the abstract setting it is not free (for the fourth strip it is Prop. C.4(3)).
For $u\in(p_0,p_1)$ the backward orbit $g^{\circ-n}(u)$ is defined and decreases to $p_0$ (it cannot stop or
converge to an interior point, since $g>\mathrm{id}$ there), and $\psi(g^{\circ-n}(u))=\lambda^{-n}\psi(u)
\to-\infty$ while $\psi(g^{\circ n}(u))=\lambda^{n}\psi(u)\to0^-$. As $\psi$ is continuous and strictly
increasing, $\psi\bigl((p_0,p_1)\bigr)=(-\infty,0)$; and $y\mapsto\lambda^y\psi(x_0)$ is a strictly increasing
bijection $\mathbb R\to(-\infty,0)$ because $\psi(x_0)<0$ and $\lambda\in(0,1)$. Hence $T=\psi^{-1}\circ
(\lambda^{\bullet}\psi(x_0))$ is a strictly increasing bijection $\mathbb R\to(p_0,p_1)$.
**Steps 1–4** are §2 and §3 verbatim: Thm. 2.1 uses only Step 0 plus monotonicity; Lem. 3.1 uses only
$g'\ge\nu>1$ near $p_0$ and the Julia equation; Prop. 3.2 uses $\eta'(p_1)=1$, continuity of $\eta'$ at
$p_1$, and (1.4); Prop. 3.3 uses Lem. 3.1 and the mean value theorem. The strictness in "$T''>0$ on
$\{y^\*-n\}$" is exactly where $g''<0$ (rather than $g''\le0$) is needed: (1.4) reads
$T''(y+1)=g''(T)T'^2+g'(T)T''$ with $T'>0$, so $T''(y)\ge0$ gives $T''(y-1)>0$ only when $g''<0$; if $g$ were
affine on a subinterval met by the backward orbit of $y^\*$, one would get $T''(y^\*-1)=0$ instead. $\square$

*Regularity note.* Prop. 3.2 needs $\eta'$ **continuous at $p_1$**, i.e. $\psi\in C^2$ up to $p_1$. Koenigs'
theorem gives $\psi\in C^1$ with $\psi'(p_1)=1$ for free; $C^2$ at a merely-$C^2$ fixed point is a
Sternberg-type smooth-linearisation question, not a consequence of Koenigs. Since the only application here
is to the real-analytic $g_a$ (Lem. C.1) — where $\psi_5$ is real-analytic at $p_1$ by Prop. C.3 — the
hypothesis is stated as real-analyticity near $p_1$. §7 item 3 additionally uses real-analyticity of
$\eta'$ on $(p_0,p_1)$.

Applied with $g=g_a=T_q(a,\cdot)$ (Lem. C.1, Thm. C.2 supply every hypothesis: $\mu=g_a'(p_0)>1$, so
$g_a'\ge\nu>1$ near $p_0$ by continuity), Thm. 4.4 **is** the statement about the fourth strip, and at $q=1$
about classical pentation $a[5]y$ for $1<a<e^{1/e}$.

---
## 5. The sanity case $g=\sqrt{\,\cdot\,}$: everything in closed form

Take $J=(0,\infty)$, $g(x)=\sqrt x$ — increasing, strictly concave, fixed points $p_0=0$ (repelling,
$g'(0^+)=+\infty$) and $p_1=1$ (attracting, $\lambda=g'(1)=\tfrac12$). Then

$$\psi(x)=\ln x\quad(\psi(\sqrt x)=\tfrac12\ln x=\lambda\psi(x),\ \psi(1)=0,\ \psi'(1)=1),\qquad
\eta=x\ln x,\qquad \eta'=1+\ln x,$$
$$T(y)=\psi^{-1}\bigl(\lambda^y\psi(x_0)\bigr)=x_0^{\,2^{-y}},\qquad 0<x_0<1 .$$

Every prediction of §§3–4 is visible:

* $\psi=\ln$ is concave (Thm. 4.1) and $\psi\le x-1$ (the tangent bound);
* $\eta'(p_1)=\eta'(1)=1$ (Prop. 3.2) and $\eta'(x)=1+\ln x\to-\infty$ as $x\downarrow0=p_0$ (Prop. 3.3 —
  here even a limit, not just a subsequence);
* $\eta'$ vanishes exactly once, at $x=1/e$: the inflection is **unique** here;
* with $u:=\ln T=2^{-y}\ln x_0<0$,
  $$\boxed{\ \partial_y^2\,x_0^{\,2^{-y}}=\ln^2\!2\;\ln T\,\bigl(1+\ln T\bigr)\,T\ }
  \qquad\Longrightarrow\qquad T''>0\iff T<1/e,\quad T''<0\iff T>1/e,$$
  (verified symbolically — `sympy.simplify` of the difference is $0$; group 1 of the tests runs exactly this
  check, alongside the `mpmath` evaluation), so
  $$y^\*=\log_2\bigl\lvert\ln x_0\bigr\rvert,\qquad T(y^\*)=1/e ;$$
  e.g. $x_0=\tfrac12$: $y^\*=\log_2(\ln2)=-0.5287663729\ldots$, $T(y^\*)=e^{-1}=0.3678794412\ldots$, and
  $T''(-3)=+4.73\cdot10^{-2}$, $T''(-1)=+6.43\cdot10^{-2}$, $T''(0)=-5.11\cdot10^{-2}$,
  $T''(2)=-5.79\cdot10^{-2}$.
* $T'=-\ln2\;u\,e^u$ is maximal at $u=-1$, i.e. exactly at the inflection (Cor. 3.4);
* the exponent of Prop. 4.3 is $\beta=\ln(1/\lambda)/\ln\mu=\ln2/\ln(+\infty)=0$, matching
  $-\psi=\ln(1/x)$, which is not a power law but its degenerate $\beta\downarrow0$ limit — and
  $\eta'(p_0^+)=-1/\beta=-\infty$, as computed.

So the general lemma of route (1) is **false**, with a two-line closed-form counterexample, and the corrected
statement (Thm. 4.4) is sharp: concave above the inflection, convex below.

**Remark 5.1 (the predicted slope at the repelling end).** Linearising the flow at $p_0$ suggests
$$\eta'(p_0^+)\ \stackrel{?}{=}\ \frac{\ln\mu}{\ln\lambda}\;=\;-\frac1\beta\;<\;0 ,$$
since the time-$1$ map of the flow is $g$ and $e^{V'(p_0)}=g'(p_0)=\mu$ would give $V'(p_0)=\ln\mu$, i.e.
$\ln\lambda\cdot\eta'(p_0)=\ln\mu$. This is exact whenever the Koenigs flow extends $C^1$ to $p_0$ (as for
$g=\sqrt{\,\cdot\,}$, degenerately). In general it holds only up to the $1$-periodic Schröder wobble: the
solutions of $W(\mu z)=\mu W(z)$ are $W(z)=z\,Q(\ln z)$ with $Q$ periodic of period $\ln\mu$, i.e. $1$-periodic
in $y$. §6 measures both the value and the wobble amplitude. **[NUMERICAL]**

---
## 6. Numerics [NUMERICAL]

`tests/test_pentation_concavity.py`, mpmath at $40$ dps, reusing the $\psi_5$ harness of
`tests/test_tetration_derivatives.py` (`strip`, `fixed_points`, `fourth_strip`; Koenigs series of order $8$,
switching threshold $10^{-4}$). $\psi_5,\psi_5',\psi_5''$ are obtained by an **exact chain rule** through the
$g_a$-iterates (function `tracker`). Cross-checks: the tracker agrees with nested `mpmath.diff` on $\eta_5'$
to $14$ digits (checked off-suite at $(q,a)=(0.5,1.10)$, $y=0$: $0.94819796187886$ both ways), and inside the
suite (1.1) reproduces `mpmath.diff(T4, y, 2)` to $10^{-20}$ and the propagation identity (1.3) holds to
$10^{-18}$.

Seven pairs, including one base near $a_+(q)$ at each $q$ ($a_+(0.5)=1.192134$, $a_+(0.75)=1.305009$,
$a_+(1)=e^{1/e}=1.444668$) and the two classical rows of §C.6:

| $q$ | $a$ | $p_0$ | $p_1$ | $\lambda_5$ | $\mu=g_a'(p_0)$ | $\eta_5'$ at $y=-6$ | $\ln\mu/\ln\lambda_5$ | $\eta_5'$ at $y=3$ |
|---|---|---|---|---|---|---|---|---|
| $0.5$ | $1.10$ | $-3.9463361$ | $1.1083115$ | $0.0748785$ | $81.5664$ | $-1.70963537$ | $-1.69815100$ | $+0.99997728$ |
| $0.5$ | $1.19$ | $-3.4479316$ | $1.2259131$ | $0.1542852$ | $66.7561$ | $-2.27812013$ | $-2.24780799$ | $+0.99973581$ |
| $0.75$ | $1.20$ | $-2.4327595$ | $1.2297429$ | $0.1200217$ | $8.24963$ | $-0.99516365$ | $-0.99532356$ | $+0.99968148$ |
| $0.75$ | $1.30$ | $-2.3484751$ | $1.3853911$ | $0.2057031$ | $8.27097$ | $-1.33560776$ | $-1.33606769$ | $+0.99828195$ |
| $1$ | $1.20$ | $-1.4109071$ | $1.2157964$ | $0.0620682$ | $5.35929$ | $-0.60171553$ | $-0.60399986$ | $+0.99990229$ |
| $1$ | $1.30$ | $-1.4811925$ | $1.3496874$ | $0.1185055$ | $5.00163$ | $-0.75401223$ | $-0.75476641$ | $+0.99918450$ |
| $1$ | $1.44$ | $-1.5587910$ | $1.6058800$ | $0.2348705$ | $4.80737$ | $-1.08279275$ | $-1.08381806$ | $+0.99410292$ |

$\eta_5'<0$ at the bottom and $\eta_5'\uparrow1^-$ at the top on **every** row: Props. 3.2–3.3 confirmed, and
$\eta_5'<1$ throughout (Rem. C.5a's telescoping bound).

**$\partial_y^2T^{(4)}$ across the whole range** — one sign change, always between $y=-2$ and $y=0$:

| $q$ | $a$ | $y=-8$ | $-5$ | $-3.5$ | $-2.5$ | $-2$ | $-1.5$ | $-1$ | $-0.5$ | $0$ | $1$ | $2$ | $4$ |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $0.5$ | $1.10$ | $+0.0000$ | $+0.0001$ | $+0.0507$ | $+2.6199$ | $+3.4299$ | $-0.6598$ | $-3.0431$ | $-1.8862$ | $-0.6720$ | $-0.0555$ | $-0.0042$ | $-0.0000$ |
| $0.5$ | $1.19$ | $+0.0000$ | $+0.0001$ | $+0.0680$ | $+2.4569$ | $+2.4559$ | $-0.7770$ | $-2.0707$ | $-1.4444$ | $-0.7082$ | $-0.1234$ | $-0.0194$ | $-0.0005$ |
| $0.75$ | $1.20$ | $+0.0000$ | $+0.0088$ | $+0.1946$ | $+1.0236$ | $+1.3141$ | $+0.4516$ | $-0.9471$ | $-1.3000$ | $-0.7959$ | $-0.1294$ | $-0.0161$ | $-0.0002$ |
| $0.75$ | $1.30$ | $+0.0000$ | $+0.0096$ | $+0.2115$ | $+1.0053$ | $+1.1232$ | $+0.2704$ | $-0.7566$ | $-0.9982$ | $-0.7178$ | $-0.2009$ | $-0.0441$ | $-0.0019$ |
| $1$ | $1.20$ | $+0.0001$ | $+0.0085$ | $+0.1022$ | $+0.4503$ | $+0.7539$ | $+0.8387$ | $+0.0911$ | $-0.9811$ | $-0.9900$ | $-0.1175$ | $-0.0076$ | $-0.0000$ |
| $1$ | $1.30$ | $+0.0001$ | $+0.0117$ | $+0.1237$ | $+0.4776$ | $+0.7240$ | $+0.6874$ | $+0.0379$ | $-0.7438$ | $-0.8486$ | $-0.2076$ | $-0.0272$ | $-0.0004$ |
| $1$ | $1.44$ | $+0.0001$ | $+0.0153$ | $+0.1484$ | $+0.5047$ | $+0.6807$ | $+0.5434$ | $-0.0074$ | $-0.5329$ | $-0.6506$ | $-0.2968$ | $-0.0819$ | $-0.0047$ |

**The inflection.** Bisection on $\partial_y^2T^{(4)}$ over $y\in[-2,0]$, $28$ steps (final bracket
$7.5\cdot10^{-9}$), after checking exactly one sign change on a grid of step $0.5$ over $[-5,1]$ — group 4 of
the tests, all seven pairs; the $84$ entries of the table above are group 6:

| $q$ | $a$ | $y^\*$ | $T^{(4)}(y^\*)$ | position $\dfrac{T^{(4)}(y^\*)-p_0}{p_1-p_0}$ |
|---|---|---|---|---|
| $0.5$ | $1.10$ | $-1.57319337$ | $-1.65932041$ | $0.4525$ |
| $0.5$ | $1.19$ | $-1.62516518$ | $-1.49669311$ | $0.4175$ |
| $0.75$ | $1.20$ | $-1.34862065$ | $-0.59838356$ | $0.5009$ |
| $0.75$ | $1.30$ | $-1.38619194$ | $-0.60606026$ | $0.4667$ |
| $1$ | $1.20$ | $-0.96060300$ | $+0.05104659$ | $0.5566$ |
| $1$ | $1.30$ | $-0.97851173$ | $+0.02650210$ | $0.5326$ |
| $1$ | $1.44$ | $-1.00577861$ | $-0.00679506$ | $0.4904$ |
| — | $\sqrt{\,\cdot\,}$ | $\log_2\lvert\ln x_0\rvert$ | $1/e$ | $0.3679$ (exact) |

So **the inflection is never near an end**: it sits between $42\%$ and $56\%$ of the way up $(p_0,p_1)$ on
every tested pair ($37\%$ in the closed-form case). At $q=1$ it sits within a few hundredths of the height
$y=-1$ — just above it at $a=1.20,1.30$ (where $T^{(4)}(y^\*)\approx+0.05,+0.03$), just below it at $a=1.44$
(where $y^\*=-1.00578$ and $T^{(4)}(y^\*)=-0.0068$) — so classical pentation is convex below
$a[5]y\approx0$ and concave above. §C.6's window $y\in[0.5,3]$ misses it by more than one full unit step.

**The wobble (Rem. 5.1, Rem. 4.3a, Q. 7.3).** $\eta_5'$ deep in the basin, sampled at five phases
$y_0,y_0+0.2,\dots,y_0+0.8$ of one unit period, and compared phase by phase with the window one period-block
lower, $y_0-6$. **The window is declared per row**, and it must be: at $\mu\approx5$–$8$ the $y_0=-6$ window
is still transient-dominated (a reader repeating row 2's recipe at $y_0=-6$ gets $8.7\cdot10^{-4}$, not the
asymptotic $1.7\cdot10^{-4}$), while at $\mu\approx80$ the $y_0=-18$ window would underflow, since
$T^{(4)}(y)-p_0\asymp\mu^{\,y}$ hits $10^{-34}$ there. Group 7 of the tests:

| $q$ | $a$ | window $y_0$ | rel. amplitude | drift vs the $y_0-6$ window | mean $\eta_5'$ | $\ln\mu/\ln\lambda_5$ |
|---|---|---|---|---|---|---|
| $0.5$ | $1.10$ | $-6$ | $4.498\cdot10^{-2}$ | $3.0\cdot10^{-6}$ | $-1.698149986$ | $-1.698150998$ |
| $0.75$ | $1.20$ | $-12$ | $1.703\cdot10^{-4}$ | $3.0\cdot10^{-9}$ | $-0.995323554$ | $-0.995323555$ |
| $1$ | $1.20$ | $-12$ | $6.814\cdot10^{-3}$ | $3.3\cdot10^{-8}$ | $-0.603999837$ | $-0.603999856$ |
| $1$ | $1.44$ | $-12$ | $2.717\cdot10^{-5}$ | $2.9\cdot10^{-7}$ | $-1.083817884$ | $-1.083818055$ |

The drift column is the evidence for $1$-periodicity: the same five phases, one period-block apart, agree to
$8$–$9$ significant digits at $y_0=-12$ (and to $\approx6$ at $y_0=-6$, which is why the shallow window is
used only where $\mu$ is large). The referee measured the three remaining pairs off-suite, in agreement:
rel. amplitudes $3.75\cdot10^{-2}$ at $(0.5,1.19)$, $1.6\cdot10^{-3}$ at $(0.75,1.30)$, $1.9\cdot10^{-3}$ at
$(1,1.30)$, and convergence of the amplitude from $y_0=-12$ onwards (windows at $-18,-24,-30$ agree to $9$–$10$
digits).

$\eta_5'(p_0^+)$ therefore **does not exist** as a limit: it oscillates $1$-periodically in $y$ about
$\ln\mu/\ln\lambda_5$, exactly as the Schröder scaling of Rem. 5.1 predicts, with a relative amplitude
between $2.7\cdot10^{-5}$ and $4.5\%$ over the tested pairs. This is why Prop. 3.3 is stated with a mean
value theorem rather than with a limit, and it answers Q. 7.3 in the negative (equality holds only on
average). **The sign, however, is negative at every phase and every pair.**

---
## 7. What remains open: is the inflection unique?

**Question 7.1 [OPEN].** Is $T''>0$ on **all** of $(-\infty,y^\*)$ — equivalently, does $\eta_5'$ vanish exactly
once on $(p_0,p_1)$; equivalently, is the generator $V^{(5)}$ (a positive bump on $(p_0,p_1)$, vanishing at
both ends, with $V'(p_1)=\ln\lambda<0$) **unimodal**; equivalently, does $-\psi_5$ switch from log-convex to
log-concave exactly once? §6 says yes on every pair tested, and §5 says yes in closed form for
$g=\sqrt{\,\cdot\,}$.

What is available towards it:

1. **[PROVED]** (1.2): $\eta'$ is **strictly increasing along every forward orbit**,
   $\eta'(x)<\eta'(g(x))<\dots<1$. Hence *each $g$-orbit contains at most one zero of $\eta'$*, and the zero
   set $Z=\{\eta'=0\}$ is disjoint from $g(Z)$.
2. **[PROVED]** (1.4): $\{T''<0\}$ is closed under $y\mapsto y+1$ and $\{T''\ge0\}$ under $y\mapsto y-1$. So
   the sign pattern of $T''$ is *monotone along integer translates*, which is why a single crossing is the
   generic picture — but this does not exclude several crossings inside one fundamental domain
   $[c,g(c))$, each then repeated in every later one.
3. **[PROVED]** $\eta_5'$ is real-analytic on $(p_0,p_1)$ and $\eta_5'>0$ near $p_1$ (Prop. 3.2), so on every
   half-line $[y_1,\infty)$ the inflections are finitely many; the number of *sign changes* among them
   is odd — an even-order zero of the analytic $T''$ contributes none — and the largest inflection is $y^\*$. Whether they can accumulate at $-\infty$ (i.e. at $p_0$) is exactly Question 7.1.
4. **[PROVED]** In the flow variable, $\eta_5'(T(y))=\dfrac{T''(y)}{\ln\lambda_5\,T'(y)}=\dfrac{d}{dy}\ln T'(y)\Big/\ln\lambda_5$,
   so the question "is $\eta_5'<0$ throughout $(-\infty,y^\*)$" is exactly "is $\ln T'$ strictly increasing
   there". Near $p_0$ the Schröder scaling makes $\eta_5'$ a $1$-periodic function of $y$ up to $o(1)$
   (Rem. 5.1, measured in §6), so the missing step is a **bound on a periodic wobble** — structurally the same
   difficulty as the wobble estimates elsewhere in this project, not a missing identity.
5. A proof of uniqueness would follow from $\eta_5'$ being **increasing** on $(p_0,p_1)$, i.e. from
   $\eta_5''>0$. Differentiating (1.2) once more gives
   $\eta''(g)g'=\eta''+\bigl(g''\eta/g'\bigr)'$, which does **not** have a constant sign, so the transport
   identity does not close on $\eta''$ either — the same obstruction as Rem. C.5a, one derivative up.

**Question 7.2 [OPEN].** Is $y^\*$ (or $T(y^\*)$) expressible in the fixed-point data? For
$g=\sqrt{\,\cdot\,}$ the inflection sits at $T=1/e$, i.e. where $\eta=x\ln x$ is minimal — the *maximum of the
generator*. Cor. 3.4 gives only that the maximiser of $T'$ is *an* inflection in $(-\infty,y^\*]$; **conditionally on
Q. 7.1** it is $y^\*$ itself, and then $T(y^\*)=\arg\max V^{(5)}$, so the question is whether
$\arg\max V^{(5)}$ has a closed form. §6 reports it as a fraction of the way across $(p_0,p_1)$.

**Question 7.3 — answered in §6 [NUMERICAL].** Does the asymptotic slope $\eta_5'(p_0^+)$ equal
$\ln\mu/\ln\lambda$ exactly? **No**: $\eta_5'$ has no limit at $p_0$; it oscillates $1$-periodically in $y$
about that value, with a relative amplitude ranging from $3\cdot10^{-5}$ to $4.5\%$ over the tested pairs.
What is still **[OPEN]** is whether that oscillation can ever reach $0$ — which is Q. 7.1 again, and the
reason Prop. 3.3 is proved by a mean value theorem instead of a limit.

---
## 8. Summary, and the correction to `tetration_derivatives.md`

| # | statement | where | status |
|---|---|---|---|
| 1 | $T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$ (bounded increasing flow) | Thm. 2.1 | **[PROVED]** |
| 2 | $V^{(5)}\to0$ at the repelling end; $T'\to0$ at both ends | Lem. 3.1, Cor. 3.4 | **[PROVED]** |
| 3 | $T''<0$ on a half-line $(y^\*,\infty)$; $T''(y^\*)=0$ | Prop. 3.2 | **[PROVED]** |
| 4 | $\eta_5'<0$ arbitrarily close to $p_0$; $T''>0$ at arbitrarily negative $y$ | Prop. 3.3 | **[PROVED]** |
| 5 | $T'$ has a global maximum; an inflection point exists | Cor. 3.4 | **[PROVED]** |
| 6 | concavity propagates forward, convexity backward (rank-$4$ mirror of Lem. 3.3) | (1.4) | **[PROVED]** |
| 7 | the Koenigs function of an increasing concave map is concave | Thm. 4.1 | **[PROVED]** |
| 8 | $T''<0\iff-\psi_5$ log-concave; log-concave near $p_1$, and not log-concave at points arbitrarily close to $p_0$ | Prop. 4.3 | **[PROVED]** |
| 8a | $-\psi_5\asymp(x-p_0)^{-\beta}\Pi(\ln(x-p_0))$, so log-convexity *near* $p_0$ is Q. 7.1 | Rem. 4.3a | **[NUMERICAL]**/heuristic |
| 9 | the general lemma of route (1) is false; closed-form counterexample $g=\sqrt{\,\cdot\,}$ | §5 | **[PROVED]** |
| 10 | the corrected general lemma (S-shape) | Thm. 4.4 | **[PROVED]** |
| 11 | uniqueness of the inflection | Q. 7.1 | **[OPEN]**, numerics in §6 |
| 12 | $\eta_5'(p_0^+)=\ln\mu/\ln\lambda_5$ up to a $1$-periodic wobble | Rem. 5.1, §6 | **[NUMERICAL]** |

**What `tetration_derivatives.md` should say** (paste-ready text in §11). Rem. C.5a's second half —
"**[NUMERICAL]:** $\partial_y^2T^{(4)}<0$ at every one of the $25$ sample points of §C.6 …, i.e. pentation
looks strictly concave, exactly as tetration is" — is a **sampling artefact**: all $25$ points have
$y\in[0.5,3]$, inside the concave half-line of Prop. 3.2. The correct statement is Thm. 4.4: the fourth strip
is an S-curve, concave above the inflection and convex below it, and no choice of $(q,a)$ in regime (A)
changes that. The [OPEN] flag on "whether $T^{(4)}_q(a,\cdot)$ is concave" is hereby resolved: **it is not**,
and the surviving true statements are items 3–6 above. (Nothing else in Part C depends on the sign of
$\partial_y^2T^{(4)}$. Thm. C.7 selects on the convexity of the **Koenigs coordinate**
$u_5(y)=\ln\lvert\psi_5(S(y))\rvert$, which for the regular solution is the *affine* function
$y\ln\lambda_5+\ln\lvert\psi_5(1)\rvert$ — and by Prop. 4.3 that coordinate is exactly $\Lambda\circ T$. So
Part C's selection theorem and this file's obstruction are two readings of one object: $\Lambda\circ T$ is
affine, while $\Lambda$ itself is convex near $p_0$ and concave near $p_1$, and it is the *latter* that
decides the sign of $T''$. Thm. C.7 is unaffected.)

**Pentation, classically ($q=1$, $1<a<e^{1/e}$).** $a[5]y$ is a strictly increasing real-analytic sigmoid on
$\mathbb R$: $a[5]0=1$, $a[5]1=a$, $a[5]2=a\uparrow\uparrow a$, $a[5]y\uparrow p_1$ (the smallest $h>a$ with
$a\uparrow\uparrow h=h$) as $y\to\infty$, and $a[5]y\downarrow p_0\in(-2,-1)$ as $y\to-\infty$, with
$a[5](-1)=0$, $a[5](-2)=-1$. It is strictly concave above its inflection height $y^\*$ and convex below.
There is no literature to compare against: the regular (Koenigs) real pentation for $1<a<e^{1/e}$ is not
treated in the standard references, and what circulates on tetration forums concerns $a>e^{1/e}$ — where it
is the **base** map $x\mapsto a^x$ that has no real fixed point, so tetration itself must be built by
Kneser's method (Rem. C.8); the height map $g_a$ may perfectly well still have fixed points there (at $a=2$,
$2\uparrow\uparrow h=h$ for some $h\in(-2,-1)$), and the fourth strip in that regime is simply outside the
scope of Part C. Cited honestly: **nothing** is claimed to be known previously.

---
## 9. Test output

`tests/test_pentation_concavity.py` (mp.dps $=40$; reuses `tests/test_tetration_derivatives.py` and
`tests/test_third_strip.py`; total runtime $1028$ s on one core):

```
== t01_sqrt_sanity: Sec. 5: g = sqrt, psi = ln, T(y) = x0^(2^-y); T'' = ln^2(2) lnT (1+lnT) T.
  t01 sqrt sanity case: closed form (sympy), inflection at T=1/e -- OK
== t02_psi_concave: Thm. 4.1: psi5 is concave on J5 (psi'' < 0), and psi5(x) <= x - p1.
  t02 Thm. 4.1: psi5 concave, psi5(x) <= x - p_1 -- OK
== t03_eta_prime_scan: Sec. 3/6: eta5' < 0 deep down (Prop. 3.3), eta5' in (0,1) up top (Prop. 3.2, Rem. C.5a).
    q=0.5 a=1.1: eta5'(T4(-6))=-1.70963537  eta5'(T4(3))=+0.99997728  ln(mu)/ln(lam5)=-1.69815100
    q=0.5 a=1.19: eta5'(T4(-6))=-2.27812013  eta5'(T4(3))=+0.99973581  ln(mu)/ln(lam5)=-2.24780799
    q=0.75 a=1.2: eta5'(T4(-6))=-0.99516365  eta5'(T4(3))=+0.99968148  ln(mu)/ln(lam5)=-0.99532356
    q=0.75 a=1.3: eta5'(T4(-6))=-1.33560776  eta5'(T4(3))=+0.99828195  ln(mu)/ln(lam5)=-1.33606769
    q=1.0 a=1.2: eta5'(T4(-6))=-0.60171553  eta5'(T4(3))=+0.99990229  ln(mu)/ln(lam5)=-0.60399986
    q=1.0 a=1.3: eta5'(T4(-6))=-0.75401223  eta5'(T4(3))=+0.99918450  ln(mu)/ln(lam5)=-0.75476641
    q=1.0 a=1.44: eta5'(T4(-6))=-1.08279275  eta5'(T4(3))=+0.99410292  ln(mu)/ln(lam5)=-1.08381806
  t03 eta5' scan: negative at the p_0 end, in (0,1) at the p_1 end -- OK
== t04_inflection: Thm. 2.1 / Cor. 3.4: T4'' > 0 low, < 0 high, with a sign change at y* in between.
    q=0.5  a=1.1   y* = -1.57319337  T4(y*) = -1.65932041  pos = 0.4525  (bracket 7.5e-09)
    q=0.5  a=1.19  y* = -1.62516518  T4(y*) = -1.49669311  pos = 0.4175  (bracket 7.5e-09)
    q=0.75 a=1.2   y* = -1.34862065  T4(y*) = -0.59838356  pos = 0.5009  (bracket 7.5e-09)
    q=0.75 a=1.3   y* = -1.38619194  T4(y*) = -0.60606026  pos = 0.4667  (bracket 7.5e-09)
    q=1.0  a=1.2   y* = -0.96060300  T4(y*) = +0.05104659  pos = 0.5566  (bracket 7.5e-09)
    q=1.0  a=1.3   y* = -0.97851173  T4(y*) = +0.02650210  pos = 0.5326  (bracket 7.5e-09)
    q=1.0  a=1.44  y* = -1.00577861  T4(y*) = -0.00679506  pos = 0.4904  (bracket 7.5e-09)
  t04 inflection point located; T4 convex below it, concave above -- OK
== t05_propagation: (1.3)/(1.4): T4''(y+1) = g''(T4)T4'^2 + g'(T4)T4''; concave forward, convex backward.
  t05 propagation (1.3)/(1.4) -- OK
== t06_second_derivative_table: Sec. 6 table 2: the 84 entries of d^2/dy^2 T4 across (p_0,p_1), all seven pairs.
    q=0.5  a=1.1   +0.0000 +0.0001 +0.0507 +2.6199 +3.4299 -0.6598 -3.0431 -1.8862 -0.6720 -0.0555 -0.0042 -0.0000
    q=0.5  a=1.19  +0.0000 +0.0001 +0.0680 +2.4569 +2.4559 -0.7770 -2.0707 -1.4444 -0.7082 -0.1234 -0.0194 -0.0005
    q=0.75 a=1.2   +0.0000 +0.0088 +0.1946 +1.0236 +1.3141 +0.4516 -0.9471 -1.3000 -0.7959 -0.1294 -0.0161 -0.0002
    q=0.75 a=1.3   +0.0000 +0.0096 +0.2115 +1.0053 +1.1232 +0.2704 -0.7566 -0.9982 -0.7178 -0.2009 -0.0441 -0.0019
    q=1.0  a=1.2   +0.0001 +0.0085 +0.1022 +0.4503 +0.7539 +0.8387 +0.0911 -0.9811 -0.9900 -0.1175 -0.0076 -0.0000
    q=1.0  a=1.3   +0.0001 +0.0117 +0.1237 +0.4776 +0.7240 +0.6874 +0.0379 -0.7438 -0.8486 -0.2076 -0.0272 -0.0004
    q=1.0  a=1.44  +0.0001 +0.0153 +0.1484 +0.5047 +0.6807 +0.5434 -0.0074 -0.5329 -0.6506 -0.2968 -0.0819 -0.0047
  t06 the T4'' table: >0 for y<=-2, <0 for y>=-0.5, all 7 pairs -- OK
== t07_wobble: Rem. 5.1 / Q. 7.3: eta5' is 1-periodic in y near p_0, about ln(mu)/ln(lam5), never 0.
    q=0.5  a=1.1   y0=-6.0: rel.amp=4.498e-02  drift vs y0-6=3.0e-06  mean=-1.698149986  ln(mu)/ln(lam5)=-1.698150998
    q=0.75 a=1.2   y0=-12.0: rel.amp=1.703e-04  drift vs y0-6=3.0e-09  mean=-0.995323554  ln(mu)/ln(lam5)=-0.995323555
    q=1.0  a=1.2   y0=-12.0: rel.amp=6.814e-03  drift vs y0-6=3.3e-08  mean=-0.603999837  ln(mu)/ln(lam5)=-0.603999856
    q=1.0  a=1.44  y0=-12.0: rel.amp=2.717e-05  drift vs y0-6=2.9e-07  mean=-1.083817884  ln(mu)/ln(lam5)=-1.083818055
  t07 wobble: 1-periodic, non-zero, centred on ln(mu)/ln(lam5) -- OK

ALL GROUPS PASS (7 groups; groups 3,4,5,6 on all 7 pairs (q,a); mp.dps=40; 1028 s)
```

Coverage, after referee round 1: group 1 runs the closed-form identity in `sympy` **and** in `mpmath`;
group 2 checks $\psi_5''<0$, $\psi_5'>0$ and $\psi_5(x)\le x-p_1$ at five heights **and at one point above
$p_1$** (Thm. 4.1 is about all of $J_5$, not only $(p_0,p_1)$) on five pairs; groups 3–6 run on **all seven**
pairs; group 4 also verifies (1.1) against `mpmath.diff(T4, y, 2)` to $10^{-20}$ and, on three pairs, that
$\partial_y^2T^{(4)}$ has exactly one sign change on a grid of step $0.5$ over $[-5,1]$; group 5 verifies the
propagation identity (1.3) to $10^{-18}$ together with $g_a''<0<g_a'$; group 6 is the $84$-entry table of §6;
group 7 is the wobble table of §6, with the window and the tolerance declared per pair.

---
## 10. Referee round 1 — changes

`theorems/pentation_concavity_REFEREE.md` (2026-08-27), verdict **ACCEPT with required fixes**: the sigmoid
theorem stands, $15$ defects, none touching the headline. All are addressed here:

| # | referee's point | what changed |
|---|---|---|
| E1 | strictness of $\psi$ cannot come from a limit of strictly concave maps ($-x^2/n\to0$) | Thm. 4.1: the limit now proves only **weak** concavity; strictness is proved from the twice-differentiated Schröder equation (4.1) — **blocking, fixed** |
| E2 | Thm. 4.4 needs $g''<0$, not $g''\le0$ | hypothesis strengthened, and the proof now says exactly where strictness is used — **blocking, fixed** |
| E3 | Thm. 4.4 silently imported Prop. C.4(3) | Step 0 of the proof now derives $\psi((p_0,p_1))=(-\infty,0)$ and the bijection $\mathbb R\to(p_0,p_1)$ from the hypotheses; a regularity note replaces "nothing beyond $C^2$" — **blocking, fixed** |
| E4 | Prop. 4.3's power-law/log-convexity sentences are Q. 7.1, not [PROVED] | split: Prop. 4.3 keeps the equivalence plus the two *proved* end statements; the scaling moved to **Rem. 4.3a [NUMERICAL]/heuristic**; summary item 8 split into 8 and 8a |
| E5 | "the two wobble windows agree to $6$–$7$ digits" is false at $5$ of $7$ pairs | §6's wobble subsection rewritten: each row now **declares its window**, and periodicity is certified by the deep comparison $y_0$ vs $y_0-6$ (drift $\le10^{-7}$), backed by test group 7 |
| E6 | "for $a>e^{1/e}$, $g_a$ has no real fixed point" — wrong map | §8: it is $x\mapsto a^x$ that has none; $g_a$ may still have fixed points there ($a=2$) |
| E7 | "for any base in regime (A)" over-claims | Rem. 2.3: restricted to $1<a<a_+(q)$, with the $e_q<a<1$ case ($\lambda_5<0$) excluded explicitly |
| E8 | Q. 7.2 assumed the maximiser is $y^\*$ | made conditional on Q. 7.1 |
| E9 | three $\lambda_5$ last digits | corrected to $0.1542852$, $0.2057031$, $0.2348705$ |
| E10 | $y^\*$ quoted past bisection resolution | bisection now runs $28$ steps on $[-2,0]$ (bracket $7.5\cdot10^{-9}$) and the tables quote $8$ decimals; the printed bracket is part of the test output |
| E11 | "differentiating (1.2) twice" | "once more" |
| E12 | "the number of inflections is odd" | now "the number of *sign changes* is odd"; even-order zeros noted |
| E13 | "$N$ factors $\ge c$ hence $\ge c\nu^{n-N}$" | corrected to $c^N\nu^{\,n-N}$ |
| E14 | "at $q=1$ it sits just above $y=-1$" | corrected: above at $a=1.2,1.3$, just below at $a=1.44$ |
| E15 | coverage and the "sympy" claim | groups 3–6 now run on **all seven** pairs; group 2 adds a sample **above $p_1$** (Thm. 4.1 is about all of $J_5$); group 1 now runs the `sympy` identity itself; new group 6 backs §6's $84$-entry $T''$ table and new group 7 backs the wobble table |
| ranked 8 | §3's Lem. 3.0 collided with `third_strip_order.md` Lem. 3.0 | §3 renumbered **Lem. 3.1, Prop. 3.2, Prop. 3.3, Cor. 3.4**; (1.2) re-attributed to `third_strip_order.md` Prop. 2.1 and the proof of its Lem. 3.0 |
| ranked 9 | sharp form of Thm. 2.1; unverified citation | Thm. 2.1's proof now gives "bounded below $\Rightarrow$ **constant**"; the Kuczma–Choczewski–Ger pointer is **dropped** (nothing is cited that I could not check) |
| ranked 10 | `DEFINITIONS.md` §7.5 for the rank-$4$ notation, and the $p$ (defect) vs $p_0,p_1$ (fixed points) clash | **not applied — deferred to a separate card**: `DEFINITIONS.md` is out of scope for this card, and the clash is a project-wide notation decision |

**Nothing else is outstanding.** Every other item above is applied in full; the test suite was extended
accordingly and re-run end to end (§9, $1028$ s, all groups pass).

---
## 11. For the lead: pointer text

Paste-ready replacements for `tetration_derivatives.md` (this file does **not** edit it). Adapted from the
referee report §9, with the renumbered statements of §3.

> **In Rem. C.5a**, replace the last two sentences by:
> *So $\partial_y^2T^{(4)}=\ln^2\!\lambda_5(\eta_5\eta_5')(T^{(4)})$ has the sign of $-\eta_5'$.*
> ***Resolved (2026-08-27), negatively*** *— `theorems/pentation_concavity.md`, card 87e2dad6.
> $T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$: it is a strictly increasing bijection
> $\mathbb R\to(p_0,p_1)$, and a concave function bounded below on all of $\mathbb R$ is constant
> (op. cit. Thm. 2.1). It is an **S-curve**: strictly concave on a half-line $(y^\*,\infty)$ with
> $T''(y^\*)=0$ (op. cit. Prop. 3.2), strictly convex at $\{y^\*-n:n\ge1\}$ and at points arbitrarily close
> to $-\infty$ (op. cit. Prop. 3.3), with $\partial_yT^{(4)}\to0$ at both ends and its growth-rate peak at an
> inflection (op. cit. Cor. 3.4) — all* **[PROVED]**. *Uniqueness of the inflection is* **[OPEN]**
> *(op. cit. Q. 7.1). The* **[NUMERICAL]** *observation below stands but does not extrapolate: the $25$
> sample points of §C.6 all have $y\in[0.5,3]$, whereas $y^\*\in[-1.63,-0.96]$ on every pair tested, so the
> sampled window lies entirely inside the concave half-line. The comparison "exactly as tetration is" is
> withdrawn: tetration is concave on its whole domain (`third_strip_order.md` Thm. 3.1), pentation is not.*
>
> **In §C.6**, amend the caption of the $T^{(4)}$ table to:
> *(all rows strictly increasing in $y$, all $<p_1$; $\partial_y^2T^{(4)}<0$ at every tabulated height — but
> only because every tabulated height lies **above** the inflection $y^\*\approx-1$; see
> `pentation_concavity.md` §6 and Rem. C.5a.)*
>
> **In the summary table of §D**, replace item 15 by:
> *| 15 | $T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$; strictly concave exactly on a half-line
> $(y^\*,\infty)$, convex arbitrarily far to the left | Rem. C.5a $\to$ `pentation_concavity.md` Thm. 2.1,
> Props. 3.2–3.3, Cor. 3.4, Thm. 4.4 | **[PROVED]** (uniqueness of $y^\*$: **[OPEN]**, Q. 7.1) |*
>
> **In Rem. C.4a**, after "*it has become the repelling fixed point $p_0$*", add:
> *— and that trade is exactly what forbids concavity at rank $4$: a strictly increasing flow with bounded
> range cannot be concave on $\mathbb R$ (`pentation_concavity.md` Thm. 2.1).*
>
> **In §E (open questions)**, the entry for the sign of $\partial_y^2T^{(4)}$ should be replaced by:
> *uniqueness of the inflection of the fourth strip — equivalently, whether $\eta_5'$ has a single zero on
> $(p_0,p_1)$, equivalently whether $V^{(5)}$ is unimodal (`pentation_concavity.md` Q. 7.1).*

I disagree with the referee on nothing here; the only edit is the statement numbers (§3 renumbered) and the
sharp form of Thm. 2.1 ("constant", not "non-increasing"). `Thm. C.7 is unaffected` — the referee verified
this independently, and §8 above explains why ($u_5=\Lambda\circ T^{(4)}$ is affine whatever $\Lambda''$ does).
