# Selecting the second-strip continuation: which axioms kill the periodic wobble

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** as a named symbol; axiom (L) quantifies over $\{a^b=ab\}$, i.e. $\mathcal L_2^{\mathrm{full}}$.

**Card:** a884b3a7
**Date:** 2026-08-25 (rev. 2, after adversarial referee report — minor revision:
hypothesis ($\Lambda$) made explicit throughout §3, the local/global split in Prop. C.3(2)
stated, axiom (M) restricted to $\{\Phi\neq0\}$, Prop. B's clause restricted to $a\neq1$,
Hooshmand 2006 added at rank 3, Trappmann–Kouznetsov venue corrected, Szekeres's example
footnoted)
**Status:** Theorem A (Bohr–Mollerup analogue) proved, with the sharp interval length.
Theorem B (Kneser/Liouville analogue) proved, with the sharp growth order, and with a
**correction** to the original lead note of `no_go.md` §9 Q3 (a one-sided half-plane bound
*does* suffice for real wobbles). Proposition C, **for generators in
$\operatorname{span}\{x,\ln x\}$ only**: second-strip locus preservation does **not**
suffice alone, but locus preservation **plus real-analyticity in the base on all of
$(0,\infty)$** does. Proposition D: the *diagonal* instance of the scalar-action law
suffices. Remark E: at the third strip the freedom reappears as Abel-function
non-uniqueness; the additive mechanism of Theorem A does not transfer, and the
unit-interval convexity axiom that *does* apply there (Hooshmand 2006) selects the
non-analytic solution.
**Answers:** `theorems/no_go.md` §9 Open Question 3.
**Sources restated:** `theorems/no_go.md` §1, §3, §7(a), §9; checkpoint §19–§21, §31–§34,
§66, §97, §99.
**Numerical support:** `tests/test_wobble.py` (mpmath, 50 digits; 12 test groups, 63
checks, all pass).

---

## 0. Conventions and standing hypotheses

Throughout $X:=(0,\infty)$.

**Definition 0.1 (generator; the two strips).** As in `no_go.md` Definition 1.1: a
*generator* is a strictly monotone $C^1$ bijection $\Phi:X\to I$ onto an open interval
$I\subseteq\mathbb R$ with $\Phi'\neq0$. It induces

$$A^\Phi(y,z):=\Phi^{-1}\bigl(\Phi(y)+\Phi(z)\bigr),\qquad
M^\Phi(a,b):=\Phi^{-1}\bigl(b\,\Phi(a)\bigr).$$

**Everything below is stated for a single fixed generator $\Phi$**, and $t$ is suppressed.
This costs nothing: to return to the generator-*family* setting of `no_go.md` §7(a) take
$\Phi:=\Phi_t$ and replace the wobble $p$ by $t(1-t)\,p$. That factor is a positive
constant in $(a,b)$ for $t\in(0,1)$ and kills the wobble at $t\in\{0,1\}$, so it preserves
every hypothesis considered here (convexity, concavity, holomorphy, boundedness,
periodicity, monotonicity, locus vanishing) and preserves "$p\not\equiv0$" for
$t\in(0,1)$.

**Definition 0.2 (second-strip continuation; the wobble).** A *second-strip continuation*
is a map $N:X\times X\to X$ with

$$N(a,b+1)=A^\Phi\bigl(a,N(a,b)\bigr)\quad(a,b>0),\qquad N(a,1)=a\quad(a>0). \tag{R}$$

Writing $F_a(b):=\Phi\bigl(N(a,b)\bigr)$, (R) says $F_a(b+1)=F_a(b)+\Phi(a)$, so

$$\boxed{\;\Phi\bigl(N(a,b)\bigr)=b\,\Phi(a)+p(a,b),\qquad
p(a,b+1)=p(a,b),\qquad p(a,1)=0\;} \tag{W}$$

and conversely every such $p$ gives a continuation, **provided** the range condition

* **(D)** $b\,\Phi(a)+p(a,b)\in I$ for all $a,b>0$

holds. For Construction A, $\Phi_q(x)=(1-q)x+q\ln x$ with $q\in(0,1]$, one has
$I=\mathbb R$ and (D) is automatic; this is the case used in all numerics. We call
$p$ the **wobble**; $p\equiv0$ is the **canonical** (scalar-action) continuation
$N=M^\Phi$.

Since $p(a,\cdot)$ is $1$-periodic on $(0,\infty)$ it extends uniquely to a $1$-periodic
function on all of $\mathbb R$ (put $p(a,b):=p(a,b+n)$ for $n$ large); we use that
extension without comment. From $p(a,1)=0$ and periodicity, $p(a,n)=0$ for every
$n\in\mathbb Z$ — so **every** continuation agrees with $M^\Phi$ at every integer height,
which is exactly why the recursion cannot see the wobble.

**Definition 0.3 (the candidate axioms).** For a continuation $N$ with wobble $p$:

| tag | axiom |
|---|---|
| **(S)** | *scalar action*: $N(a,b+b')=A^\Phi\bigl(N(a,b),N(a,b')\bigr)$ for all $b,b'>0$ |
| **(S₂)** | *diagonal scalar action* ("doubling"): $N(a,2b)=A^\Phi\bigl(N(a,b),N(a,b)\bigr)$ |
| **(S′)** | *scalar composition*: $N\bigl(N(a,b),c\bigr)=N(a,bc)$ for all $b,c>0$ |
| **(C)** | *$\Phi$-convexity*: $b\mapsto\Phi(N(a,b))$ is convex on $(0,\infty)$, for each $a$ |
| **(C₁)** | *$\Phi$-convexity on $[1,\infty)$* |
| **(C$_\ell$)** | *$\Phi$-convexity on some interval of length $\ell$* |
| **(J)** | *$\Phi$-midpoint-convexity* (Jensen) on an interval of length $>1$ |
| **(Ñ)** | *plain convexity*: $b\mapsto N(a,b)$ is convex on $(0,\infty)$ |
| **(K)** | *Kneser*: $p(a,\cdot)$ has a $1$-periodic entire extension, bounded on $\bar S:=\{0\le\operatorname{Re}b\le1\}$ |
| **(K$^+$)** | as (K) but bounded only on the **upper** half-strip $\bar S^{+}$ |
| **(G)** | *growth*: $1$-periodic entire extension with $M(y):=\sup_{0\le x\le1}\lvert p(a,x+iy)\rvert$ satisfying $\liminf_{y\to-\infty}M(y)e^{-2\pi\lvert y\rvert}=0$ |
| **(L)** | *second-strip locus preservation*: $N(a,b)=ab$ whenever $a^b=ab$ |
| **(M)** | *monotonicity*: $b\mapsto N(a,b)$ is strictly monotone for every $a$ with $\Phi(a)\neq0$ |
| **(A)** | *real-analyticity in $b$* |
| **(B)** | *boundedness in $b$ on $\mathbb R$* of $p(a,\cdot)$ |

**Remark 0.4a (why (M) must exclude the zeros of $\Phi$).** The restriction in (M) is not
a convenience, it is forced. If $\Phi(a)=0$ then $F_a(b)=p(a,b)$ is $1$-periodic, so
$b\mapsto N(a,b)$ is monotone only if it is **constant** — and then it is not *strictly*
monotone. So an unrestricted (M) is satisfiable by **no** continuation whatever, including
the canonical one. For Construction A, $\Phi_q$ vanishes at the moving identity $e_q$
(checkpoint §29): $e_q=0.3500\ldots,\ 0.5671\ldots,\ 0.7729\ldots$ at
$q=\tfrac14,\tfrac12,\tfrac34$. Note also that on $\{a<e_q\}$, where $\Phi_q(a)<0$,
$b\mapsto N(a,b)$ is strictly *decreasing*: "monotone", never "increasing".
*(Verified: group 11.)*

**Remark 0.4 (a logical caveat, stated once).** Any two axioms that force $p\equiv0$ are
*equivalent as selection axioms*: on the set of solutions of (R) they cut out the same
singleton. So "is (C) weaker than (S)?" is not a question about implications between the
axioms *restricted to solutions*; it is a question about (i) which is easier to verify or
to motivate, (ii) how much side regularity each needs, and (iii) which fails for
near-solutions. The content of §5's diagram is therefore: **which axioms force $p\equiv0$,
which do not, and what the counterexamples are.**

**Remark 0.5 (why (B) is vacuous).** If $p(a,\cdot)$ is continuous then it is $1$-periodic
and continuous, hence bounded, hence (B) holds automatically. More generally *no* growth
condition in the real variable $b$ carries any information about a continuous wobble. The
original lead note of `no_go.md` §9 Q3 said real growth conditions "admit" the
counterexample; the sharper statement is that they are empty.

---

## 1. Theorem A — the Bohr–Mollerup analogue

### 1.1 The mechanism

**Lemma 1.1 (a convex periodic function is constant).**
Let $p:\mathbb R\to\mathbb R$ be $1$-periodic and convex on an interval $J\subseteq\mathbb R$
of length $\lvert J\rvert>1$. Then $p$ is constant.

*Proof.* Convexity on $J$ implies convexity on its interior $(c,c+\ell)$, $\ell=\lvert
J\rvert>1$; restrict to that. On an open interval a convex function has a right derivative
$p'_+$ at every point, and $p'_+$ is nondecreasing.

Fix $x\in(c,c+\ell-1)$; this interval is nonempty because $\ell>1$, and both $x$ and $x+1$
lie in $(c,c+\ell)$. Periodicity gives $p(x+1+h)-p(x+1)=p(x+h)-p(x)$ for all small $h>0$,
hence $p'_+(x+1)=p'_+(x)$. But $p'_+$ is nondecreasing on $[x,x+1]\subset(c,c+\ell)$ and
takes equal values at the two endpoints, so it is **constant** on $[x,x+1]$.

As $x$ ranges over $(c,c+\ell-1)$ the intervals $[x,x+1]$ cover $(c,c+\ell)$ and form an
overlapping chain, so the constants agree: $p'_+\equiv m$ on $(c,c+\ell)$, i.e. $p$ is
affine there, $p(x)=mx+k$. Choosing $x$ with $x,x+1\in(c,c+\ell)$ and using $p(x)=p(x+1)$
gives $m=0$. So $p$ is constant on $(c,c+\ell)$, an interval of length $>1$; every real
number has a translate by an integer inside it, so $p$ is constant on $\mathbb R$. $\blacksquare$

*(A shorter argument covers the case $J=(c,\infty)$: for $c<x<y$ pick $n$ with $x+n>y$;
convexity on $[x,x+n]$ and $p(x+n)=p(x)$ give $p(y)\le p(x)$, so $p$ is nonincreasing, and
a nonincreasing $1$-periodic function is constant. Lemma 1.1 is the bounded-interval
sharpening of that.)*

### 1.2 The theorem

**Theorem A.** Let $N$ be a second-strip continuation with wobble $p$, and fix $a>0$. Put
$F_a(b)=\Phi(N(a,b))=b\Phi(a)+p(a,b)$.

1. **(length $>1$.)** If $F_a$ is convex **or** concave on some interval
   $J\subseteq(0,\infty)$ with $\lvert J\rvert>1$, then $p(a,\cdot)\equiv0$, i.e.
   $N(a,b)=\Phi^{-1}(b\Phi(a))$ for every $b>0$.
2. **(length exactly $1$, with one-point regularity.)** If $F_a$ is convex or concave on a
   closed interval $[c,c+1]\subset(0,\infty)$ **and** $F_a$ is differentiable at $c$ or at
   $c+1$, then $p(a,\cdot)\equiv0$.
3. **(Equivalences.)** For a continuation $N$ the following are equivalent:
   $p(a,\cdot)\equiv0$; $F_a$ is affine; $F_a$ is convex on $(0,\infty)$; $F_a$ is concave
   on $(0,\infty)$; $F_a$ is convex on $[1,\infty)$; $F_a$ is convex on $[B,\infty)$ for
   some $B>0$ ("eventual $\Phi$-convexity"); $F_a$ is convex on **some** interval of length
   $>1$.

*Proof.* (1) $p(a,\cdot)=F_a-\Phi(a)\,\mathrm{id}$ is a convex (resp. concave) function
minus an affine one, hence convex (resp. concave) on $J$, and it is $1$-periodic. Lemma 1.1
(applied to $p$ or to $-p$) makes it constant, and $p(a,1)=0$ makes the constant $0$.

(2) Again $p:=p(a,\cdot)$ is convex on $[c,c+1]$ and $1$-periodic. Suppose $p$ is
differentiable at $c+1$. Convexity on $[c,c+1]$ gives one-sided derivatives with
$p'_+(c)\le p'_+(x)\le p'_-(c+1)$ for every $x\in(c,c+1)$. Periodicity gives
$p'_+(c)=p'_+(c+1)$, and differentiability at $c+1$ gives $p'_+(c+1)=p'_-(c+1)$; hence
$p'_+(c)=p'_-(c+1)$ and the sandwich collapses: $p'_+\equiv p'_+(c)=:m$ on $[c,c+1)$. (In
particular $m$ is finite.) So $p$ is affine on $[c,c+1]$, and $p(c)=p(c+1)$ forces $m=0$;
$p$ is constant on an interval of length $1$, hence — by periodicity — constant on
$\mathbb R$, hence $\equiv p(a,1)=0$. The case "differentiable at $c$" is symmetric, and
the concave case follows by replacing $p$ with $-p$.

(3) Each listed condition either is one of the hypotheses of (1) or is implied by
$p\equiv0$ (which makes $F_a$ affine, hence simultaneously convex and concave everywhere).
$\blacksquare$

**Corollary A.1 (the statement in selection form).**
*The scalar-action continuation $M^\Phi(a,b)=\Phi^{-1}(b\Phi(a))$ is the unique
$\Phi$-convex solution of the hyperoperation recursion (R) — equivalently, the unique
$\Phi$-concave one, equivalently the unique $\Phi$-affine one.* Consequently `no_go.md`
Theorem 1 holds for every $\Phi$-convex continuation, not merely for the scalar-action one
— provided the axiom is imposed **for every $t$** (or at least for $t$ in a set accumulating
at the endpoint under study): Theorem 1's repair needs $\dot p:=\partial_tp_t|_{t=0}\equiv0$,
which follows from $p_t\equiv0$ for such a set of $t$, not from a single $t$.

**Remark A.2 (why this is the exact analogue of Bohr–Mollerup, and where it is easier).**
Bohr–Mollerup, in additive form, selects $\ln\Gamma$ as the unique convex solution (up to an
additive constant) of $\Delta f(x)=\ln x$. Here the inhomogeneity is the **constant**
$\Phi(a)$ rather than $\ln x$, so the canonical solution is $\Phi$-**affine** and not merely
$\Phi$-convex. Convexity is therefore a *strictly weaker* hypothesis than the property the
solution actually has — and it still pins the solution down, exactly as log-convexity pins
down $\Gamma$ even though $\ln\Gamma$ is much more than log-convex. Checkpoint §66
anticipates precisely this ("discrete recursive data generally do not determine a unique
continuous continuation; extra structure is necessary"); Theorem A supplies the extra
structure for the second strip.

The mechanism ("a convex periodic function is constant") is classical folklore. The
constant-inhomogeneity case is also covered by **Krull's** generalization of Bohr–Mollerup
(for $g$ eventually convex/concave with $g(x+1)-g(x)\to0$, the equation $\Delta f=g$ has
exactly one eventually concave/convex solution up to an additive constant); $g\equiv\Phi(a)$
satisfies those hypotheses trivially. Theorem A(1) is sharper than the eventual-convexity
form in that it needs convexity only on **one bounded interval of length $>1$**, and
Theorem A(2) closes the remaining unit-length gap under a single point of differentiability.
*(Krull's theorem as quoted in Marichal–Zenaïdi, "A generalization of Bohr–Mollerup's
theorem for higher order convex functions: a tutorial", arXiv:2207.12694 / Aequat. Math.;
the original Krull papers are 1948–49 — **to verify** the exact volume/pages.)*

**Remark A.3 (hypotheses that are *not* needed).**

* **No sign condition on $\Phi(a)$.** Subtracting the affine function $b\mapsto b\Phi(a)$
  preserves convexity whatever the sign of $\Phi(a)$. This matters: for Construction A,
  $\Phi_q(a)=(1-q)a+q\ln a$ vanishes at the moving identity $e_q\in(0,1)$ and is negative
  below it, which is exactly where the *monotonicity* axiom (M) collapses (Remark 0.4a):
  at $a=e_q$ no continuation is strictly monotone, and below $e_q$ the monotonicity is
  *decreasing*. Convexity does not care.
* **No orientation condition on $\Phi$.** Convex and concave are both admissible, so it is
  irrelevant whether $\Phi$ increases or decreases.
* **No continuity, measurability or growth assumption on $p$.** Convexity on an open
  interval supplies its own regularity.
* **No hypothesis at other values of $a$.** Theorem A is one-$a$-at-a-time.
* **Domain.** Convexity on $[1,\infty)$ suffices (case (C₁)): periodicity propagates the
  conclusion down to $b\in(0,1)$. So one may impose the axiom only where the "height"
  interpretation is most natural.

### 1.3 Sharpness: the constant $1$ cannot be improved

**Proposition A.4 (length $<1$ is not enough — a real-analytic family).**
For $K\in\mathbb N$ and $\varepsilon>0$ put

$$p_K(b):=\varepsilon\bigl(\cos^{2K}(\pi b)-1\bigr).$$

Then $p_K$ is real-analytic and $1$-periodic, $p_K(n)=0$ for every $n\in\mathbb Z$,
$p_K\not\equiv0$, and

$$p_K''(b)\ge0\iff \lvert\sin(\pi b)\rvert\ \ge\ \tfrac1{\sqrt{2K}} ,$$

so $p_K$ is convex exactly on $[\delta_K,\,1-\delta_K]\ (\mathrm{mod}\ 1)$ with
$\delta_K=\tfrac1\pi\arcsin\bigl(1/\sqrt{2K}\bigr)$, an interval of length
$1-2\delta_K\uparrow1$. Hence **for every $\ell<1$ there is a nonzero wobble that is
$\Phi$-convex on an interval of length $\ell$**: take any
$K>\bigl(2\sin^2\bigl(\tfrac{\pi(1-\ell)}2\bigr)\bigr)^{-1}$.

*Proof.* With $g=\cos^{2K}(\pi b)$ one has $(\ln g)'=-2K\pi\tan(\pi b)$ and
$(\ln g)''=-2K\pi^2\sec^2(\pi b)$, so
$g''=g\pi^2\bigl(4K^2\tan^2(\pi b)-2K\sec^2(\pi b)\bigr)$; since $g\ge0$, $g''\ge0$ iff
$2K\sin^2(\pi b)\ge1$. $\blacksquare$

Note the quantifiers: a **single** $K$ gives convexity on one interval, of length
$1-2\delta_K$; it is the **family** $\{p_K\}_{K\in\mathbb N}$, not any fixed member, that
realizes (C$_\ell$) for every $\ell<1$. If moreover $\Phi(a)\neq0$ and
$\varepsilon<\lvert\Phi(a)\rvert/(2K\pi)$, then $F_a$ is also strictly monotone, so each
$p_K$ satisfies (M), (A), (B) and (C$_\ell$) for every $\ell<1-2\delta_K$ simultaneously.
*(Verified: `tests/test_wobble.py` group 3, $\ell$ up to $0.999$ with $K=202\,644$.)*

**Proposition A.5 (length exactly $1$ is not enough without regularity).**
$p(b):=\varepsilon\bigl(\{b\}^2-\{b\}\bigr)$, $\{\cdot\}$ = fractional part, is $1$-periodic,
vanishes at every integer, is **convex on the closed interval $[1,2]$** — a window inside the
domain $(0,\infty)$ of $b$, on which it equals $\varepsilon\bigl((b-1)^2-(b-1)\bigr)$ — and is
not identically $0$. It is continuous but not differentiable at
integers: $p'(1^-)=+\varepsilon$, $p'(1^+)=-\varepsilon$ — exactly the failure that Theorem A(2)
excludes. *(Verified: group 4.)*

**Corollary A.6 (sharp form).** Among hypotheses of the shape "*$F_a$ is convex on some
interval of length $\ell$*", the threshold is $\ell>1$, and it is **not attained**: length
$>1$ forces $p\equiv0$; length $1$ does not; length $<1$ does not. Length exactly $1$ plus
differentiability at one endpoint does. In particular:

* (C) $\Rightarrow$ (C₁) $\Rightarrow$ (C$_{\ell}$) for every $\ell$, and
  (C$_\ell$) $\Rightarrow p\equiv0$ iff $\ell>1$.

**Remark A.7 (the $C^2$ one-liner).** If $p(a,\cdot)$ is $C^2$ then
$\int_0^1p''(a,b)\,db=p'(a,1)-p'(a,0)=0$ by periodicity, so $p''\ge0$ on a full period
forces $p''\equiv0$, hence $p$ affine and periodic, hence $\equiv0$. This is Theorem A(2)
in the smooth category, and it is what the numerics in group 2 check directly.

### 1.4 The Jensen (midpoint) version — and where it genuinely fails

**Proposition A.8 (midpoint convexity is not enough by itself).**
Let $\alpha:\mathbb R\to\mathbb R$ be additive (a solution of the Cauchy equation) with
$\alpha(1)=0$ and $\alpha\not\equiv0$; such $\alpha$ exist (extend a $\mathbb Q$-basis of
$\mathbb R$ containing $1$, send $1\mapsto0$ and some other basis vector to $1$). Then
$\alpha$ is $1$-periodic, $\alpha(n)=0$ for all $n\in\mathbb Z$, and $\alpha$ is
**midpoint-affine**, hence both midpoint-convex and midpoint-concave on all of $\mathbb R$.
If $I=\mathbb R$ (so (D) holds), $p(a,b):=\alpha(b)$ is a legitimate nonzero wobble.
Therefore (J) alone does **not** force $p\equiv0$.

**Proposition A.9 (and what repairs it).** If $F_a$ is midpoint-convex on an interval of
length $>1$ **and** is bounded above on some subinterval of positive length — for which each
of the following is sufficient: it is measurable there, or continuous at a single point, or
locally bounded above at a point — then
$F_a$ is convex there by Bernstein–Doetsch/Sierpiński, and Theorem A(1) gives
$p(a,\cdot)\equiv0$. In particular mere continuity of $b\mapsto N(a,b)$ — which any usable
continuation has — reduces (J) to (C). $\blacksquare$

**Remark A.10 (this caveat is not special to convexity — it also hits (S)).**
The same $\alpha$ is *additive*, so it satisfies the **full scalar-action law** (S)
(Proposition D.1 below) while being $\not\equiv0$. So (S) too needs a regularity
side-condition — `no_go.md` §7(a) says so ("additive $+$ continuous (or measurable, or
monotone)"). Genuine (non-midpoint) convexity needs **no** side condition at all. In that
precise sense Theorem A's hypothesis is *cleaner* than the scalar-action law, not merely
weaker-looking.

### 1.5 Convexity of $N$ itself does **not** suffice

**Proposition B (untransformed convexity is strictly weaker).**
Let $\Phi=\ln$ (so $A^\Phi(y,z)=yz$, $M^\Phi(a,b)=a^b$; this is the $t=1$ end of the second
strip). Put

$$\varepsilon(a):=\frac1{100}\cdot\frac{(\ln a)^2}{1+(\ln a)^2},\qquad
p(a,b):=\varepsilon(a)\sin(2\pi b),\qquad
N(a,b)=a^{b}e^{\varepsilon(a)\sin(2\pi b)} .$$

Then $N$ is a second-strip continuation ($p$ is $1$-periodic in $b$ and $p(a,1)=0$),
$p\not\equiv0$, and **for every $a>0$ the map $b\mapsto N(a,b)$ is convex on all of
$\mathbb R$**, while for every $a\neq1$ the map $b\mapsto\Phi(N(a,b))$ is convex on no
interval of length $>1$. Hence (Ñ) $\not\Rightarrow p\equiv0$.

(The exclusion $a\neq1$ is necessary and harmless: $\varepsilon(1)=0$, so at $a=1$ the wobble
vanishes, $F_1\equiv0$ is affine and $N(1,\cdot)\equiv1$. The counterexample lives at every
other $a$.)

*Proof.* $N=e^{F}$ with $F(b)=bL+\varepsilon\sin(2\pi b)$, $L:=\ln a$, so
$N''=(F''+F'^2)N$ and convexity of $N$ is $F''+F'^2\ge0$, i.e.

$$-4\pi^2\varepsilon\sin(2\pi b)+\bigl(L+2\pi\varepsilon\cos(2\pi b)\bigr)^2\ \ge\ 0 .$$

Provided $2\pi\varepsilon<\lvert L\rvert$ — which the bounds below supply — one has
$\min_\theta(L+2\pi\varepsilon\cos\theta)^2=(\lvert L\rvert-2\pi\varepsilon)^2$, so a
sufficient condition is $(\lvert L\rvert-2\pi\varepsilon)^2\ge4\pi^2\varepsilon$, and the
stated $\varepsilon(a)$ satisfies it: for $\lvert L\rvert\le1$ we have
$2\pi\varepsilon\le0.063\,L^2\le0.063\lvert L\rvert$, so the left side is
$\ge0.87\,L^{2}$ while the right side is $4\pi^2 L^2/(100(1+L^2))\le0.40\,L^2$; for
$\lvert L\rvert>1$ we have $\varepsilon\le1/100$, so the left side is
$\ge(1-0.063)^2=0.87$ while the right side is $\le0.40$. (At $a=1$, $\varepsilon=0$ and
$N(1,\cdot)\equiv1$ is convex.) Meanwhile for $a\neq1$ we have $\varepsilon(a)>0$ and
$F''(b)=-4\pi^2\varepsilon\sin(2\pi b)$ changes sign in every period, so $F$ is convex on no
interval of length $>1$ — consistent with Theorem A, which says no such interval can exist.
$\blacksquare$

The margin is uniform in the scale-free sense: as $a\to1$,
$\min_b\bigl(F''+F'^2\bigr)/(\ln a)^2\to1-4\pi^2/100=0.6052\ldots>0$, so the convexity of
$N(a,\cdot)$ does not degenerate as the wobble amplitude is tapered off.
*(Verified: group 6.)*

*(Verified: group 6, on $\ln a\in[-6,6]$, plus direct second differences of $N$.)*

**Remark B.1 (the general principle, and where (Ñ) *does* work).**
$N=\Phi^{-1}\circ F$. If $\Phi$ is increasing with $\Phi^{-1}$ convex — equivalently $\Phi$
concave increasing, as for $\Phi=\ln$ — then $F$ convex $\Rightarrow$ $N$ convex, so
(C) $\Rightarrow$ (Ñ) and Proposition B shows the implication is strict. At the other end,
$\Phi=\mathrm{id}$ ($t=0$), $N=F$ and (Ñ) $=$ (C). So the answer to "does convexity of $N$
suffice?" is **generator-dependent, and no in the cases that matter**: the nonlinearity of
$\Phi^{-1}$ is exactly the loophole, and $F'^2\ge0$ is what lets it absorb a negative
$F''$. The axiom must be imposed in the generator coordinate.

---

## 2. Theorem B — the Kneser analogue

### 2.1 Getting an entire function out of a strip

**Lemma B.0 (periodic continuation).** Let $q:=p(a,\cdot)$ and suppose there is a function
$P$ holomorphic on the open strip $S^{\circ}=\{0<\operatorname{Re}b<1\}$, continuous on
$\bar S$, with $P=q$ on $(0,1)$ and with the matching condition $P(iy)=P(1+iy)$ for all
$y\in\mathbb R$. Then $g(z):=P(z-n)$ for $n\le\operatorname{Re}z\le n+1$, $n\in\mathbb Z$,
is a well-defined **entire** $1$-periodic function with $g|_{\mathbb R}=q$.

*Proof.* Well-definedness on the lines $\operatorname{Re}z\in\mathbb Z$ is the matching
condition; $g$ is then continuous on $\mathbb C$ and holomorphic off those lines. A
continuous function on a domain that is holomorphic off a line is holomorphic there
(Morera: for a rectangle crossing the line, split it and let the two sub-rectangles close
onto the line; the two line integrals cancel by continuity). $\blacksquare$

If instead one assumes outright that $q$ extends holomorphically and $1$-periodically to a
neighbourhood of $\bar S$, Lemma B.0 is unnecessary. Either hypothesis is what "(K)" means
below.

### 2.2 The theorem

**Theorem B.** Let $N$ be a second-strip continuation, fix $a>0$, and let $g$ be a
$1$-periodic entire extension of $p(a,\cdot)$ (Lemma B.0). Write
$M(y):=\sup_{0\le x\le1}\lvert g(x+iy)\rvert$. Then:

1. **(Liouville form.)** If $g$ is bounded on $\bar S$, then $p(a,\cdot)\equiv0$.
2. **(Half-strip form — for real wobbles.)** If $g$ is bounded on the upper half-strip
   $\bar S^{+}=\{0\le\operatorname{Re}b\le1,\ \operatorname{Im}b\ge0\}$, then
   $p(a,\cdot)\equiv0$. The same holds for the lower half-strip.
3. **(Sharp growth form.)** If $\liminf_{y\to-\infty}M(y)e^{-2\pi\lvert y\rvert}=0$, then
   $p(a,\cdot)\equiv0$. (Equivalently with $y\to+\infty$.)
4. **(Threshold classification.)** If $M(y)=O\bigl(e^{2\pi\lvert y\rvert}\bigr)$, then
   $$p(a,b)=A(a)\bigl(\cos2\pi b-1\bigr)+B(a)\sin 2\pi b$$
   for real $A(a),B(a)$. So the wobbles of minimal exponential type are exactly the
   first-harmonic ones, and `no_go.md` Remark (a)'s $\varepsilon\,a\sin(2\pi b)$ is the
   extremal example.

*Proof.* (1) $\mathbb C=\bigcup_{n\in\mathbb Z}(\bar S+n)$ and $\lvert g\rvert$ is
$1$-periodic, so a bound on $\bar S$ is a bound on $\mathbb C$; Liouville makes $g$
constant and $g(1)=p(a,1)=0$ makes the constant $0$.

(2) $p(a,\cdot)$ is real-valued on $\mathbb R$, so $h(z):=\overline{g(\bar z)}$ is entire
and agrees with $g$ on $\mathbb R$; by the identity theorem $h\equiv g$, i.e.
$\lvert g(\bar z)\rvert=\lvert g(z)\rvert$. A bound on $\bar S^{+}$ is therefore a bound on
$\bar S^{-}$, hence on $\bar S$; apply (1).

(3) Since $g$ is entire and $1$-periodic, $w\mapsto g\bigl(\tfrac{\log w}{2\pi i}\bigr)$ is
a well-defined holomorphic function on $\mathbb C^{\ast}$; its Laurent series gives
$g(z)=\sum_{n\in\mathbb Z}c_ne^{2\pi inz}$, locally uniformly, with

$$c_n=\int_0^1g(x+iy)\,e^{-2\pi i n(x+iy)}\,dx\quad\text{for every }y\in\mathbb R,
\qquad\text{so}\qquad \lvert c_n\rvert\le M(y)\,e^{2\pi n y}.$$

For $n\ge1$ and $y<0$, $e^{2\pi ny}\le e^{2\pi y}=e^{-2\pi\lvert y\rvert}$, so
$\lvert c_n\rvert\le M(y)e^{-2\pi\lvert y\rvert}$; taking the $\liminf$ gives $c_n=0$ for
all $n\ge1$. Reality of $g$ on $\mathbb R$ gives $c_{-n}=\overline{c_n}$ (compare the
expansions of $g$ and $\overline{g(\bar z)}$), hence $c_n=0$ for all $n\neq0$ and
$g\equiv c_0=g(1)=0$.

(4) For $n\ge2$ and $y\to-\infty$, $\lvert c_n\rvert\le Ce^{-2\pi y}e^{2\pi ny}
=Ce^{2\pi(n-1)y}\to0$, so $c_n=0$ for $\lvert n\rvert\ge2$ (using $c_{-n}=\overline{c_n}$).
Thus $g(b)=c_0+2\operatorname{Re}(c_1)\cos2\pi b-2\operatorname{Im}(c_1)\sin2\pi b$ on
$\mathbb R$, and $g(0)=0$ gives $c_0=-2\operatorname{Re}(c_1)$. $\blacksquare$

### 2.3 What does and does not suffice

**Corollary B.1 (boundedness on $\mathbb R$ is useless; boundedness on a strip is not).**
$g(z)=\sin(2\pi z)$ satisfies $\lvert\sin 2\pi(x+iy)\rvert^2=\sin^2(2\pi x)+\sinh^2(2\pi y)$,
so $M(y)=\cosh(2\pi y)$ and $M(y)e^{-2\pi\lvert y\rvert}\to\tfrac12$. It is bounded on
$\mathbb R$, real-analytic, and nonzero — so (B) and (A) fail to select — and it sits
**exactly at the threshold** of Theorem B(3), showing that the $\liminf=0$ hypothesis
cannot be weakened to $O(e^{2\pi\lvert y\rvert})$. *(Verified: group 7.)*

**Correction B.2 (to the original lead note of `no_go.md` §9 Q3 — now corrected there).**
The original lead note asserted that a one-sided half-plane condition does not work, citing
$e^{2\pi ib}$, which is bounded on $\{\operatorname{Im}b\ge0\}$. That function is **not an
admissible wobble**: $p(a,\cdot)$ must be real-valued on $(0,\infty)$ because
$\Phi(N(a,b))$ is real, and $e^{2\pi ib}$ is not (e.g. $e^{2\pi i/4}=i$). By Theorem B(2),
for real wobbles Schwarz reflection converts a half-strip bound into a full-strip bound,
so **the one-sided condition does suffice here**. The correct statement of the negative
result is Corollary B.1: it is boundedness *on the real line* (not on a half-plane) that
fails to select. *(Verified: group 7(e),(f) — every real wobble has equal suprema on
$\operatorname{Im}b=\pm3$.)*

**Remark B.3 (relation to Carlson's theorem).**
Because $p(a,n)=0$ for all $n\in\mathbb N$, one may bypass periodicity and invoke
**Carlson's theorem**: *a function holomorphic on $\{\operatorname{Re}z\ge0\}$, of
exponential type there, of exponential type $<\pi$ on the imaginary axis, and vanishing at
every non-negative integer, vanishes identically* — with $\sin(\pi z)$ the extremal example
showing $\pi$ is sharp. Periodicity **doubles** the admissible type: Theorem B(3) allows
type up to (but not including) $2\pi$, and the extremal example becomes $\sin(2\pi z)$,
which is $1$-periodic whereas Carlson's $\sin(\pi z)$ is not. So in the periodic class the
sharp constant is $2\pi$, not $\pi$.

**Remark B.4 ((K) vs (C): different currencies).** Both force $p\equiv0$, so by Remark 0.4
they are equivalent as selection axioms. They differ in what they demand: (K) presupposes a
holomorphic extension in $b$ (a strong structural assumption, and one that must be checked
against the range condition (D) once $b$ is complex), whereas (C) is a $C^0$, one-variable,
real-domain condition that can be tested on any candidate continuation. For the purposes of
`no_go.md` — where the point is that Theorem 1's hypothesis should be *primitive* — (C) is
the better axiom, and (K) is the classical one inherited from tetration.

---

## 3. Proposition C — second-strip locus preservation

### 3.1 The locus

**Standing hypothesis ($\Lambda$) for the whole of §3.** Every statement in this section
assumes

* **($\Lambda$)** $\Phi(ab)=b\,\Phi(a)$ for every $(a,b)$ with $a^b=ab$,

i.e. that the **canonical** continuation $M^\Phi$ itself preserves the locus. Lemma C.0 shows
that $\Phi=\Phi_q$ satisfies ($\Lambda$) for every $q\in(0,1]$; this is the second-strip half
of checkpoint §22.1/§25, and it is exactly the fact that
$\Phi_q\in\operatorname{span}\{x,\ln x\}$ that produces it (checkpoint §97).

**($\Lambda$) is a genuine restriction, not boilerplate.** For a generator outside
$\operatorname{span}\{x,\ln x\}$ the canonical continuation already fails (L): on the locus,
(L) demands $\Phi(N(a,b))=\Phi(ab)$, i.e. $p(a,b)=\Phi(ab)-b\Phi(a)$, which is $\neq0$ there.
So without ($\Lambda$) the axiom (L) is not merely insufficient — it is **incompatible** with
$p\equiv0$, and both Proposition C.2 and Proposition C.3 are false as stated. Every use of
(L) below, in §5 and in §7, carries ($\Lambda$).

**Lemma C.0.** For Construction A's generator $\Phi_q(x)=(1-q)x+q\ln x$, with
$q\in(0,1]$, and $a,b>0$:

$$\Phi_q(ab)=b\,\Phi_q(a)\iff \ln(ab)=b\ln a\iff a^{b}=ab .$$

Hence the canonical continuation satisfies $M_q(a,b)=ab$ on
$\mathcal L:=\{(a,b):a^b=ab\}$ **for every $q$** — this is the second-strip half of
checkpoint §22.1/§25. *Proof:* $\Phi_q(ab)=(1-q)ab+q\ln(ab)$ and
$b\Phi_q(a)=(1-q)ab+qb\ln a$; subtract, and divide by $q$. $\blacksquare$

The hypothesis $q\neq0$ is needed for the *iff*: at $q=0$, $\Phi_0=\mathrm{id}$ and
$\Phi_0(ab)=ab=b\Phi_0(a)$ holds for **all** $(a,b)$, so the left-hand condition carries no
information. ($\Lambda$) itself still holds at $q=0$, trivially.

**Lemma C.1 (structure of $\mathcal L$).** $\mathcal L=\{b=1\}\cup\{(\ell(b),b):b>0,\
b\neq1\}$ where $\ell(b)=b^{1/(b-1)}$. Moreover:

1. $\ell(b)>1$ for every $b>0$, $b\neq1$; the range of $\ell$ is exactly
   $(1,\infty)\setminus\{e\}$ — it is $(e,\infty)$ on $b\in(0,1)$ and $(1,e)$ on
   $b\in(1,\infty)$, and the value $e$ is the omitted limit $\ell(1^\pm)$.
2. $\ell$ is **strictly decreasing** on each of $(0,1)$ and $(1,\infty)$, with
   $\ell(0^+)=\infty$, $\ell(1^\pm)=e$, $\ell(\infty)=1$.
3. Consequently, for each fixed $b>0$ the sequence $\ell(b+n)$, $n=1,2,3,\dots$ — the index
   starts at $1$, so that $b+n>1$ and $\ell(b+n)$ is defined and lies in $(1,e)$ — is
   strictly decreasing and converges to $1$ **from above**.

*Proof.* For $b\neq1$, $a^{b-1}=b$ has the unique positive solution $\ell(b)$, and
$\ln\ell(b)=\ln b/(b-1)>0$ because numerator and denominator have the same sign. Setting
$\psi(b)=\ln b/(b-1)$, $\psi'(b)=\bigl(1-\tfrac1b-\ln b\bigr)/(b-1)^2$; the numerator
$\eta(b)=1-1/b-\ln b$ has $\eta(1)=0$ and $\eta'(b)=(1-b)/b^2$, so $\eta<0$ for $b\neq1$
and $\psi$ is strictly decreasing, with $\psi\to+\infty$ as $b\to0^+$ and $\psi\to0$ as
$b\to\infty$. $\blacksquare$

*(Verified: group 8 — $\ell(1/2)=4$, $\ell(2)=2$, $\ell(50)=1.0831\ldots$, and
$\ell(0.37+n)\downarrow1$.)*

### 3.2 (L) alone is not enough

**Proposition C.2.** Assume ($\Lambda$). Let $g\in C^\infty(\mathbb R)$ be a nonzero bump
with $\operatorname{supp}g\subset(0,1)$, and put $p(a,b):=\varepsilon\,g(a)\sin(2\pi b)$. Then
$p$ is a wobble ($1$-periodic in $b$, $p(a,1)=0$), it vanishes **identically on
$\mathcal L$** — so $N$ satisfies (L) — it is $C^\infty$ in $(a,b)$, real-analytic and
bounded in $b$, and — for $\varepsilon$ small enough and $\operatorname{supp}g$ inside a
compact subinterval of $\{a:\Phi(a)\neq0\}$ — $N$ satisfies (M): $b\mapsto N(a,b)$ is
strictly monotone for every $a$ with $\Phi(a)\neq0$ (strictly increasing where $\Phi(a)>0$,
strictly decreasing where $\Phi(a)<0$; see Remark 0.4a). Yet $p\not\equiv0$. Hence

$$\textbf{(L)}\ \wedge\ \textbf{(M)}\ \wedge\ \textbf{(A)}\ \wedge\ \textbf{(B)}\ \wedge\ C^\infty \ \not\Rightarrow\ p\equiv0 .$$

*Proof.* By Lemma C.1(1) every point of $\mathcal L$ with $b\neq1$ has $a=\ell(b)>1$, where
$g=0$; and on $\{b=1\}$, $\sin(2\pi b)=0$. So $p=0$ on $\mathcal L$, and by ($\Lambda$) the
resulting $N$ equals $\Phi^{-1}(b\Phi(a))=ab$ there, which is (L). Monotonicity: $\partial_b\Phi(N(a,b))
=\Phi(a)+2\pi\varepsilon g(a)\cos(2\pi b)$, which is bounded away from $0$ once
$2\pi\varepsilon\lVert g\rVert_\infty<\inf_{\operatorname{supp}g}\lvert\Phi(a)\rvert$.
$\blacksquare$

*(Verified: group 8, with $q=\tfrac12$, $\operatorname{supp}g=[0.7,0.95]$,
$\varepsilon=1/50$; $\min_b\partial_b\Phi(N)=0.1717>0$ and $p(0.8,1/4)=0.00706\neq0$.)*

Note the counterexample requested in the card statement —
$p(a,b)=\varepsilon(a-b^{1/(b-1)})\sin(2\pi b)$ — is **not** a valid wobble, because
$b^{1/(b-1)}$ is not $1$-periodic in $b$; Proposition C.2 is the corrected construction.
The correction is not cosmetic: it is exactly the obstruction that powers §3.3.

### 3.3 (L) plus analyticity in the base **is** enough

**Proposition C.3.** Assume ($\Lambda$), and let $N$ satisfy (L).

1. If $p(\cdot,b)$ is continuous at $a=1$ for each fixed $b$, then $p(1,b)=0$ for all $b$.
2. If, for each fixed $b$, $p(\cdot,b)$ is real-analytic on a neighbourhood $U$ of $a=1$,
   then $p(\cdot,b)\equiv0$ **on $U$** — that is the whole of the local conclusion. To get
   $p\equiv0$ on all of $(0,\infty)$, and hence $N=M^\Phi$, one needs $p(\cdot,b)$
   real-analytic on all of $(0,\infty)$ (the identity theorem propagates the vanishing along
   the connected domain of analyticity, and no further). Analyticity near $a=1$ alone gives
   only the local statement.

*Proof.* Fix $b>0$. For each integer $n\ge1$ we have $b+n>1$, so $\ell(b+n)$ is defined and
$(\ell(b+n),b+n)$ lies on $\mathcal L$; by (L) and ($\Lambda$),
$p\bigl(\ell(b+n),b+n\bigr)=0$, and periodicity in the second argument turns this into

$$p\bigl(\ell(b+n),\,b\bigr)=0\qquad\text{for every integer }n\ge1 .$$

By Lemma C.1(3) the points $\ell(b+n)$ are pairwise distinct and converge to $1$ from
above. (1) is then continuity. For (2), the zero set of the real-analytic function
$p(\cdot,b)$ has an accumulation point at $a=1$, which is interior to $(0,\infty)$; the
identity theorem for real-analytic functions on an interval gives $p(\cdot,b)\equiv0$ on
the connected domain of analyticity. $\blacksquare$

**Remark C.4 (what this says).** The obstruction in Proposition C.2 is entirely a
smooth-bump phenomenon: (L) constrains $p$ on a curve that, read through the periodicity in
$b$, becomes a *sequence of constraints accumulating at $a=1$*. A $C^\infty$ wobble can
vanish on that sequence and nowhere else; a real-analytic one cannot. So the axiom triple
**($\Lambda$) $+$ "preserves the second-strip locus" $+$ "real-analytic in the base on all
of $(0,\infty)$"** is a genuinely new selection axiom, and it is a *global-in-$a$,
local-in-$b$* one — complementary to Theorem A (local in $a$, global-ish in $b$) and to
Theorem B (complex-analytic in $b$). The ($\Lambda$) slot is not free: it restricts the
generator to $\operatorname{span}\{x,\ln x\}$, which is exactly the class the
characterization conjecture already singles out.

This dovetails with `no_go.md` §9 Q7 and with checkpoint §96/§97: locus preservation plus
analyticity is already the conjectured characterization of the *generator*; Proposition C.3
says the same pair also pins down the *continuation*. That is a pleasing coincidence and
worth pursuing.

**Remark C.5 (what does *not* repair (L)).** Adding to (L) any of: monotonicity in $b$,
real-analyticity in $b$, $C^\infty$ in $b$, $C^1$ at integer $b$, boundedness — none helps;
Proposition C.2's example has them all. The repair must constrain the **$a$-dependence**.

---

## 4. Proposition D — the algebraic axioms, and how little of (S) is needed

**Proposition D.1 ((S) in wobble coordinates).**
(S) holds iff $p(a,\cdot)$ is **additive** on $(0,\infty)$:
$p(a,b+b')=p(a,b)+p(a,b')$.
*Proof.* $\Phi(A^\Phi(y,z))=\Phi(y)+\Phi(z)$; expand both sides of (S) via (W). $\blacksquare$
Consequently (S) forces $p\equiv0$ **only** in the presence of a regularity condition
(continuity, measurability, monotonicity on an interval, local boundedness, or the Baire
property) — see Proposition A.8/A.10 for the counterexample without one. This is exactly the
statement in `no_go.md` §7(a).

**Proposition D.2 (scalar composition, and its integer instances).**
(S′) holds iff

$$c\,p(a,b)+p\bigl(N(a,b),c\bigr)=p(a,bc)\qquad(b,c>0). \tag{S′*}$$

Restricting (S′) to integer $c=n$ (where $p(\cdot,n)=0$ automatically) reduces it to

$$p(a,nb)=n\,p(a,b)\qquad(b>0,\ n\in\mathbb N). \tag{S′$_{\mathbb N}$}$$

**Theorem D.3 (the diagonal suffices).** Suppose $p(a,\cdot)$ is bounded — automatic if it
is continuous, since it is $1$-periodic — and suppose the single identity

$$N(a,2b)=A^\Phi\bigl(N(a,b),N(a,b)\bigr)\qquad(b>0) \tag{S₂}$$

holds. Then $p(a,\cdot)\equiv0$.

*Proof.* (S₂) is the case $b'=b$ of (S), and in wobble coordinates it reads
$p(a,2b)=2p(a,b)$. Iterating, $p(a,2^kb)=2^kp(a,b)$ for every $k\in\mathbb N$. If
$p(a,b)\neq0$ for some $b$ this contradicts $\sup\lvert p(a,\cdot)\rvert<\infty$.
$\blacksquare$

**Corollary D.4.** `no_go.md` §7(a) says the *full* scalar-action law restores Theorem 1.
In fact its **diagonal instance alone** does, given boundedness (i.e. given continuity in
$b$). Equivalently: the identity $a^{2b}=a^b\cdot a^b$, transported to rank $2+t$, is
already the whole selection axiom; the rest of $a^{b+b'}=a^ba^{b'}$ is redundant.
*(Verified: group 9 — the sine wobble violates $p(a,2b)=2p(a,b)$, and the defect amplifies
past $\sup\lvert p\rvert$ after one doubling.)*

**Remark D.5 (why (S₂) needs boundedness and (C) does not).** Both (S) and (S₂) are
*multiplicative-scaling* conditions on $p$ and are satisfied by the pathological additive
$\alpha$ of Proposition A.8. Convexity, by contrast, carries its own regularity. This is the
sharpest way to say that Theorem A is not merely a weaker sibling of the scalar-action law:
it is a hypothesis of a different kind.

---

## 5. Implication diagram

Write $\mathbf 0$ for the conclusion "$p\equiv0$", i.e. $N=M^\Phi$. All axioms are as in
Definition 0.3, imposed for every $a>0$; "reg." means any one of *continuous / measurable /
locally bounded / monotone on an interval*.

### 5.1 Arrows to $\mathbf 0$

```
 (C)  Φ-convex on (0,∞) ──┐
 (C₁) Φ-convex on [1,∞) ──┤
 (C_ℓ), ℓ > 1           ──┼──► 0        Theorem A(1)   [no side condition]
 Φ-convex on [c,c+1] + differentiable at an endpoint
                        ──┘             Theorem A(2)

 (J) Φ-midpoint-convex on length > 1  + reg. ──► (C_ℓ) ──► 0     Prop. A.9
 (J) alone                                    ──✗              Prop. A.8 (Hamel)

 (K)  holo. + bounded on the closed strip S     ──► 0           Theorem B(1)
 (K⁺) holo. + bounded on a HALF-strip           ──► 0           Theorem B(2)  [uses realness]
 (G)  liminf_{y→−∞} M(y) e^{−2π|y|} = 0         ──► 0           Theorem B(3)  [sharp]
      M(y) = O(e^{2π|y|})                       ──► first harmonic only        Theorem B(4)

 (S)  scalar action        + reg. ──► 0        Prop. D.1 (+ no_go.md §7a)
 (S₂) diagonal only        + bdd. ──► 0        Theorem D.3   [fewer instances than (S)]
 (S′) scalar composition   + bdd. ──► 0        Prop. D.2 + D.3

 (L) + real-analytic in a on ALL of (0,∞)       ──► 0           Prop. C.3(2)   [needs (Λ)]
 (L) + real-analytic in a on a nbhd U of a = 1  ──► p(·,b) ≡ 0 on U only        [needs (Λ)]
 (L) + continuous in a                          ──► p(1,·) = 0 only   Prop. C.3(1)  [needs (Λ)]
```

Here **(Λ)** is the standing hypothesis of §3: $\Phi(ab)=b\Phi(a)$ on the locus, satisfied by
$\Phi_q\in\operatorname{span}\{x,\ln x\}$ and *not* by a general generator. Without it (L)
is incompatible with $p\equiv0$ and the three rows above are vacuous.

### 5.2 Arrows that do **not** exist, with the witnessing counterexample

| non-implication | counterexample | properties it has | test group |
|---|---|---|---|
| (M) $\not\Rightarrow\mathbf 0$ | $p=\varepsilon a\sin2\pi b$, $\varepsilon$ small | monotone, analytic, bounded | 1, 10 |
| (A) $\not\Rightarrow\mathbf 0$ | same | real-analytic in $b$ | 1, 10 |
| (B) $\not\Rightarrow\mathbf 0$ | same | bounded on $\mathbb R$ (vacuous, Rem. 0.5) | 1, 10 |
| (C$_\ell$), $\ell<1$, $\not\Rightarrow\mathbf 0$ | $p_K=\varepsilon(\cos^{2K}\pi b-1)$ | analytic, convex on length $1-2\delta_K$ | 3 |
| (C$_1$) closed, $\not\Rightarrow\mathbf 0$ | $\varepsilon(\{b\}^2-\{b\})$ | convex on $[0,1]$, $C^0$ not $C^1$ | 4 |
| (J) $\not\Rightarrow\mathbf 0$ | additive $\alpha$, $\alpha(1)=0$ | midpoint-affine, satisfies (S) too | — (non-constructive) |
| (S) $\not\Rightarrow\mathbf 0$ | same $\alpha$ | additive, non-measurable | — (non-constructive) |
| (Ñ) $\not\Rightarrow\mathbf 0$ | $a^be^{\varepsilon(a)\sin2\pi b}$, $\Phi=\ln$ | $N(a,\cdot)$ convex on $\mathbb R$, all $a$ | 6 |
| (L) $\not\Rightarrow\mathbf 0$ *(under (Λ))* | $\varepsilon g(a)\sin2\pi b$, $g$ bump in $(0,1)$ | (L)+(M)+(A)+(B)+$C^\infty$ | 8 |
| bounded on $\mathbb R$ $\not\Rightarrow$ (K) | $\sin2\pi b$ | $M(y)=\cosh 2\pi y$ | 7 |
| (G) cannot be relaxed to $O(e^{2\pi\lvert y\rvert})$ | $\sin2\pi b$ | at the threshold, $M(y)e^{-2\pi\lvert y\rvert}\to\frac12$ | 7 |

### 5.3 One-line summary

> Monotonicity, real-analyticity and real growth conditions **all fail** to select the
> scalar-action continuation; the counterexample of `no_go.md` Remark (a) has all three.
> **Convexity in the generator coordinate succeeds**, with no side condition, on any
> interval of length $>1$ — and the scalar-action continuation is in fact
> $\Phi$-*affine*, so convexity is a strictly weaker demand that still pins it down, exactly
> as log-convexity pins down $\Gamma$. Complex-analytically, boundedness on a vertical
> strip — or, for real wobbles, on a single half-strip — succeeds by Liouville, with sharp
> exponential type $2\pi$. Locus preservation alone fails, but locus preservation plus
> real-analyticity in the base (on all of $(0,\infty)$) succeeds — but only for generators in
> $\operatorname{span}\{x,\ln x\}$, where the canonical continuation preserves the locus at
> all. Algebraically, only the *diagonal* of the scalar-action law is needed.

---

## 6. Remark E — the third strip: the freedom propagates

Let $T$ be a third-strip continuation: $T(a,h+1)=N\bigl(a,T(a,h)\bigr)$, $T(a,1)=a$, and
write $f_a:=N(a,\cdot)$, so that $T(a,n)=f_a^{\circ(n-1)}(a)$ for $n\in\mathbb N$. With the
canonical second strip, $f_a(y)=\Phi^{-1}\bigl(y\,\Phi(a)\bigr)$ — checkpoint §34 — which
interpolates $y\mapsto ay$ (at $\Phi=\mathrm{id}$) and $y\mapsto a^{y}$ (at $\Phi=\ln$).

**E.1 The freedom is Abel non-uniqueness, and it does not go away.**
Continuations of $T$ in $h$ correspond to Abel functions of $f_a$: if $\alpha$ is injective
with $\alpha(f_a(y))=\alpha(y)+1$, then $T(a,h)=\alpha^{-1}\bigl(\alpha(a)+h-1\bigr)$ solves
the recursion. Two Abel functions of the same $f_a$ differ by post-composition with a map
commuting with the unit shift, i.e. $\tilde\alpha=(\mathrm{id}+\sigma)\circ\alpha$ with
$\sigma$ $1$-periodic; equivalently

$$\tilde T(a,h)=T\bigl(a,\ h+\sigma_a(h)\bigr),\qquad \sigma_a\ 1\text{-periodic},\
\sigma_a(1)=0,\ \ \sigma_a'>-1 .$$

This is precisely Szekeres's objection to Kneser, quoted verbatim by Trappmann–Kouznetsov:
*"There is certainly no uniqueness attached to the solution; in fact if $g(x)$ is a real
analytic function with period 1 and $g'(x)+1>0$ (e.g. $g(x)=\tfrac12\sin(2\pi x)$) then
$B^*(x)=B(x)+g(B(x))$ is also an analytic Abel function of $e^x$."*

*Footnote on that quotation.* It is verbatim from the source and the **statement** is
correct, but the source's parenthetical **example is not admissible**: for
$g(x)=\tfrac12\sin(2\pi x)$ one has $g'(x)=\pi\cos(2\pi x)$ and
$\min_x\bigl(g'(x)+1\bigr)=1-\pi<0$, violating the quoted hypothesis $g'+1>0$ — and
violating our $\sigma_a'>-1$, which is the same condition. For $g=c\sin(2\pi x)$ the
requirement is $\min(g'+1)=1-2\pi c>0$, i.e. amplitude $c<1/(2\pi)=0.159\ldots$; the source's
$c=\tfrac12$ is more than three times too large. *(Verified: group 12.)*

**So the answer to "does third-strip compatibility constrain $p$?" is no.** For any
$1$-periodic $p$ the third-strip recursion still has solutions; wobbling the second strip
wobbles $f_a$ and hence $T$, but produces no contradiction. The identities that *are*
automatic — $T(a,2)=N(a,a)$, $T(a,3)=N(a,N(a,a))$ — are definitional. The one
"exponent-law-flavoured" identity that does constrain $p$, namely
$N(N(a,b),c)=N(a,bc)$, is a statement about the **second** strip, and it is Proposition D.2
above.

**E.2 Why the two mechanisms of §1 and §2 behave differently at rank 3.**

* At strip 2 the freedom is *additive in a fixed coordinate*: $F_a\mapsto F_a+p$. At strip 3
  it is a *reparametrization of the argument*: $h\mapsto h+\sigma_a(h)$. The two are the
  same $1$-periodic freedom, but only the first is affine in a coordinate that is given in
  advance.
* Theorem A works because the canonical strip-2 solution is $\Phi$-**affine**, and $\Phi$ is
  handed to us by the first strip. At strip 3 the analogous coordinate is the Abel function
  $\alpha$ — the very object being selected — so "$\alpha$-convexity" is circular. Plain
  convexity of $h\mapsto T(a,h)$ is a canonical condition, and §1.5 already shows that plain
  convexity is the wrong currency when the coordinate change is nonlinear. At $\Phi=\ln$,
  where the third strip **is** tetration, the question is nevertheless **not open**:
  **Hooshmand's uniqueness theorem** (E.3 below) is precisely the rank-3 analogue of our
  Theorem A(2) — convexity on a single unit-length window plus one endpoint-derivative
  comparison — and it *does* select a unique continuation. But it selects the piecewise
  "linear approximation" $\mathrm{uxp}$, which is $C^1$ and **not** real-analytic. So the
  honest statement is not "convexity fails to select at rank 3"; it is: **at rank 3 a
  unit-interval convexity axiom selects the non-analytic solution**, which is exactly why the
  analytic normalization there has to be Kneser-type rather than convexity-type. What is open
  here is (i) a real-variable axiom selecting *Kneser's* solution and (ii) the analogue for
  the intermediate generators $\Phi_t$, $0<t<1$.
* Theorem A also relies on the inhomogeneity being **constant** ($\Delta F_a=\Phi(a)$). At
  strip 3 the recursion is not of the form $\Delta(\text{something})=\text{const}$ at all.
* At strip 2 there is a purely **algebraic** selection, the scalar action
  $a^{b+b'}=a^ba^{b'}$ (checkpoint §31, §33) — and by Theorem D.3 only its diagonal is
  needed. At strip 3 tetration satisfies **no exponent law**, so no algebraic selection is
  available. This is the structural reason the classical answer at rank 3 is
  complex-analytic.

**E.3 The classical response, with references (all verified by direct source inspection
except where marked).**

* **Kneser (1950)** constructed a real-analytic solution of $\vartheta(\vartheta(x))=e^x$
  and of related functional equations by passing to the complex domain and using a Riemann
  mapping: H. Kneser, *Reelle analytische Lösungen der Gleichung
  $\vartheta(\vartheta(x))=e^{x}$ und verwandter Funktionalgleichungen*, J. reine angew.
  Math. **187** (1950), 56–67. (The published title uses $\vartheta$, not $\varphi$.)
* **Trappmann–Kouznetsov**, *Uniqueness of holomorphic superlogarithms*, give the following
  criterion (their Theorem 1, quoted): *for each holomorphic $F$ and each **simple initial
  region** $H_I$ of $F$ with $d\in H_I$ there is **at most one** $d\mapsto c$ Abel function
  $h$ that maps $H_I$ biholomorphically onto a region with above- and below-unbounded
  imaginary part.* Their proof runs: the comparison map $\delta=g\circ f^{-1}$ commutes with
  the unit shift, hence continues to an entire function; $\delta$ and its inverse are both
  entire, hence linear; the normalizations force $\delta=\mathrm{id}$. Note the mechanism —
  *entire with entire inverse* — is not Liouville; it is a **different** uniqueness engine
  from Theorem B, and it is the one that survives when the freedom is a reparametrization
  rather than an additive term. **Venue:** this particular article is an *unpublished
  manuscript* (2009), circulated at `eretrandre.org/rb/files/Trappmann2009_82.pdf`; cite it as
  such. Its **published companion** is H. Trappmann and D. Kouznetsov, *Uniqueness of
  holomorphic Abel functions at a complex fixed point pair*, Aequationes Math. **81** (2011),
  65–76 (doi:10.1007/s00010-010-0021-6; preprint arXiv:1006.3981).
* **Hooshmand (2006)** proved the first uniqueness theorem for a *real* tetration, and it is
  a **convexity** theorem — which is why it belongs here and not merely in a bibliography.
  As reported: *if $f:(-2,\infty)\to\mathbb R$ is continuous, satisfies $f(x)=e^{f(x-1)}$ for
  $x>-1$ and $f(0)=1$, and is differentiable and **convex on $(-1,0)$** with
  $f'(0^-)\le f'(0^+)$, then $f=\mathrm{uxp}$* — Hooshmand's "ultra exponential", the
  piecewise linear approximation, which is $C^1$ but not real-analytic. For a general base
  $0<a\neq1$ an earlier theorem of his replaces convexity by "$f'$ is nondecreasing or
  nonincreasing on $(-1,0)$". Reference: M. H. Hooshmand, *Ultra power and ultra exponential
  functions*, Integral Transforms Spec. Funct. **17** (2006), no. 8, 549–558.
  *(Bibliographic data verified. The theorem statement above is verified only against the
  Wikipedia "Tetration" article's rendition of it — the paper itself was not reachable from
  here — so the exact wording of the hypotheses is **to verify** at source.)*
  Structural parallel and structural difference, both worth stating: the **parallel** is
  unit-interval convexity plus a single endpoint-derivative condition, i.e. exactly the shape
  of our Theorem A(2); the **difference** is that at rank 2 that axiom selects the canonical
  *analytic* object $M^\Phi$, whereas at rank 3 the same shape of axiom selects a
  *non-analytic* object. Convexity is therefore not a universally "good" selector — it is a
  good selector precisely when the canonical solution is affine in the available coordinate,
  which is the situation at rank 2 and not at rank 3.
* **Kouznetsov (2009)**, *Solution of $F(z+1)=\exp(F(z))$ in complex $z$-plane*, Math. Comp.
  **78** (2009), no. 267, 1647–1670: constructs the tetration that grows along the real axis
  and approaches the fixed point $L$ as $\operatorname{Im}z\to\pm\infty$, holomorphic on
  $\mathbb C$ minus a cut on $z\le-2$.
* **Paulsen–Cowgill (2017)**, *Solving $F(z+1)=b^{F(z)}$ in the complex plane*, Adv. Comput.
  Math. **43** (2017), 1261–1282: for $b>e^{1/e}$, by comparing other solutions to Kneser's,
  they isolate natural conditions forcing Kneser's solution to be the unique one, answering
  a conjecture of Trappmann and Kouznetsov. (The **exact hypotheses** of their uniqueness
  theorem: **to verify** — the full text was not accessible from here.)

**E.4 Consequence for this project.** Checkpoint §99 lists "Kneser-like normalization" among
the open requirements of a global tetration strip. Theorem A shows that at rank $2+t$ the
requirement is *not* needed: a real-variable convexity axiom does the job, and it does it
without any complex-analytic machinery. At rank $3+t$ the situation genuinely changes, and
Hooshmand's theorem says precisely *how*: a unit-interval convexity axiom is still available
there and still selects uniquely, but what it selects is the non-analytic $\mathrm{uxp}$.
So the Kneser-type normalization is needed at rank $3+t$ not because convexity fails to
select, but because it selects the wrong branch. That is a sharper statement of where the
difficulty of the programme begins than "convexity stops working".

---

## 7. Summary of what is proved, and under what hypotheses

| Statement | Hypotheses used |
|---|---|
| **Theorem A(1)**: $\Phi$-convex (or concave) on an interval of length $>1$ $\Rightarrow p\equiv0$ | (R), (D), convexity on one interval. **No** sign condition on $\Phi(a)$, no continuity, no measurability, no growth condition, nothing at other $a$ |
| **Theorem A(2)**: length exactly $1$, closed | additionally: differentiability of $F_a$ at one endpoint |
| Threshold $\ell>1$ is sharp and not attained | Props. A.4 (real-analytic family, $\ell\uparrow1$), A.5 ($\ell=1$, $C^0$) |
| **Prop. A.8/A.9**: midpoint version | fails without regularity (Hamel); holds with measurability/local boundedness/continuity at a point |
| **Prop. B**: convexity of $N$ itself is **not** enough | explicit $\Phi=\ln$ counterexample, convex for *every* $a>0$ |
| **Theorem B(1)**: bounded on the closed strip $\Rightarrow p\equiv0$ | $1$-periodic entire extension (Lemma B.0), Liouville |
| **Theorem B(2)**: bounded on a **half**-strip $\Rightarrow p\equiv0$ | additionally: $p$ real-valued on $\mathbb R$ (automatic). **Corrects** §9 Q3's lead note |
| **Theorem B(3)**: $\liminf M(y)e^{-2\pi\lvert y\rvert}=0\Rightarrow p\equiv0$; sharp | Fourier/Laurent expansion; extremal $\sin2\pi b$ |
| **Theorem B(4)**: $M(y)=O(e^{2\pi\lvert y\rvert})\Rightarrow$ first harmonic only | same; identifies Remark (a)'s wobble as extremal |
| **Prop. C.2**: (L) alone is **not** enough | **(Λ)**: $\Phi(ab)=b\Phi(a)$ on the locus, i.e. $\Phi\in\operatorname{span}\{x,\ln x\}$; then an explicit $C^\infty$ counterexample, also (M),(A),(B) |
| **Prop. C.3(2)**: (L) + real-analyticity in $a$ **on all of $(0,\infty)$** $\Rightarrow p\equiv0$ | **(Λ)**; Lemma C.1(3) (accumulation $\ell(b+n)\downarrow1$, $n\ge1$) + identity theorem. Analyticity only near $a=1$ gives only $p(\cdot,b)\equiv0$ near $a=1$ |
| **Theorem D.3**: diagonal scalar action + boundedness $\Rightarrow p\equiv0$ | $p(a,2b)=2p(a,b)$ and $\sup\lvert p\rvert<\infty$ |
| **Remark E**: the freedom propagates to strip 3 | Abel non-uniqueness; no exponent law at rank 3; Kneser-type normalization is the classical answer |

**What is *not* claimed.** Nothing here says the wobbled continuations are *unnatural* — only
that convexity, strip-boundedness, locus-preservation-plus-analyticity, or the doubling law
each excludes them. Nothing here settles rank 3. Nothing here weakens `no_go.md` Theorem 1;
it strengthens the class of continuations to which Theorem 1 applies, from "scalar-action"
to "$\Phi$-convex".

---

## 8. Open questions

1. **Is there a real-variable axiom weaker than (C$_{\ell>1}$)?** Convexity on an interval of
   length $>1$ is optimal *within the family "convex on an interval"*. Is there a genuinely
   weaker one-variable condition — e.g. "$F_a'$ has finitely many local extrema per period",
   "$F_a$ has at most one inflection per period", or a total-positivity/complete-monotonicity
   condition — that still forces $p\equiv0$? Any such condition must fail for $p_K$ of
   Proposition A.4 for every $K$, and for $\varepsilon(\{b\}^2-\{b\})$.
2. **Joint convexity.** Does convexity of $(a,b)\mapsto\Phi(N(a,b))$ in the pair, or
   convexity in $a$ alone, force anything? (Convexity in $b$ for a single $a$ already
   suffices, so the question is whether an $a$-only condition can substitute.)
3. **Does (L) + $C^\omega$ in $a$ have a $C^k$ analogue?** Proposition C.3 uses the identity
   theorem. Is there a quasi-analytic class (Denjoy–Carleman) in which the accumulating
   zeros still force $p\equiv0$? Where exactly between $C^\infty$ and $C^\omega$ does the
   bump construction die?
4. **Uniform-in-$t$ statements.** Theorem A is pointwise in $t$ and $a$. For the rank-flow
   application one wants a wobble field $t\mapsto p_t$ with $\dot p_0\not\equiv0$;
   does imposing $\Phi_t$-convexity only for $t$ in a set of positive measure still kill
   $\dot p_0$?
5. **Rank 3.** Convexity *does* select at rank 3 — but the wrong object: Hooshmand's
   unit-interval convexity theorem (§6.3) selects the non-analytic $\mathrm{uxp}$, not
   Kneser's solution. So the open questions are sharper than "is tetration determined by
   convexity?". (i) Is there a **real-variable** axiom at rank 3 selecting *Kneser's*
   solution — a higher-order convexity (Krull/Marichal–Zenaïdi style), or convexity in a
   different coordinate, that excludes $\mathrm{uxp}$? (ii) What is the analogue for the
   intermediate generators $\Phi_t$, $0<t<1$, where
   $f_{t,a}=\Phi_t^{-1}\bigl(\,\cdot\,\Phi_t(a)\bigr)$ is neither multiplication nor
   exponentiation? (iii) Is there an analogue of Theorem D.3 — some *single algebraic
   identity* at rank 3 — replacing the missing exponent law?
6. **Verify the three flagged references.** Marked *to verify* in §6.3 and §1.2:
   (i) the exact hypotheses of the Paulsen–Cowgill uniqueness theorem; (ii) the exact
   wording of Hooshmand's hypotheses at source (the statement used here is taken from a
   secondary rendition); (iii) the volume/pages of Krull's original 1948–49 papers. The
   venue question about Trappmann–Kouznetsov is now **resolved**: the strip-uniqueness note
   is an unpublished 2009 manuscript, and its published companion is Aequationes Math.
   **81** (2011), 65–76.

---

## 9. Numerical verification

`tests/test_wobble.py` (mpmath, 50 digits; run with
`/home/ethos/Math/operator_theory/.venv/bin/python tests/test_wobble.py`). Twelve groups,
63 individual checks, all passing:

1. framework — $\Phi_q$, its Lambert-$W$ inverse (checkpoint §17), and the fact that **every**
   wobble in this file yields a genuine solution of (R) at *real* $b$, with $N(a,1)=a$ and
   $N(a,n)=\Phi^{-1}(n\Phi(a))$;
2. Theorem A in $C^2$ form: $\int_0^1p''=0$, so $p''\ge0$ on a period forces $p''\equiv0$;
3. sharpness below length $1$: $p_K$ convex on lengths $0.5,0.9,0.99,0.999$;
4. sharpness at length exactly $1$: $\varepsilon(\{b\}^2-\{b\})$, including the $C^1$ gap
   $p'(1^-)=+\varepsilon\neq-\varepsilon=p'(1^+)$;
5. the three wobbles of §1.3 and Remark (a) are each non-convex somewhere in **every** window
   of length $1.05$ (a check on those three, not a proof — the proof is Theorem A);
6. Proposition B: $b\mapsto N(a,b)$ convex for all $a$ with $\ln a\in[-6,6]$ while $F_a$ is
   convex on no window of length $1.05$;
7. Theorem B: $y$-independence of the Fourier coefficients, $\lvert c_n\rvert\le M(y)e^{2\pi ny}$,
   $M(y)=\cosh2\pi y$ for $\sin2\pi z$, blow-up of every nonzero wobble on the strip, and
   the realness point behind Correction B.2;
8. Proposition C: locus preservation for every $q$, $\ell(b)>1$, $\ell(b+n)\downarrow1$, and
   the $C^\infty$ counterexample with monotonicity margin $0.1717$;
9. the scalar-action law, its diagonal, and the $2^k$ amplification;
10. the two claims added to `no_go.md`: Remark (a)'s wobble is monotone/analytic/bounded but
    $\Phi$-convex on no window of length $1.05$, while the canonical continuation is
    $\Phi$-affine;
11. Remark 0.4a: $\Phi_q(e_q)=0$ at $e_q=0.3500\ldots,0.5671\ldots,0.7729\ldots$ for
    $q=\tfrac14,\tfrac12,\tfrac34$; $N(e_q,\cdot)$ is constant for the canonical
    continuation and non-monotone for a nonzero wobble; $N(a,\cdot)$ decreases for $a<e_q$;
    and the qualifier needed in `no_go.md` §9 Q3 is $\Phi_t(a)>2\pi\epsilon\,t(1-t)a$, not
    $\Phi_t(a)>0$ (at $q=t=\tfrac12$, $\epsilon=\tfrac1{50}$, $a=0.5728$ the derivative dips
    to $-0.0102$);
12. Remark E.1's footnote: $\min_x(g'+1)=1-\pi<0$ for Szekeres's $g=\tfrac12\sin(2\pi x)$, and
    the admissible amplitude for $c\sin(2\pi x)$ is $c<1/(2\pi)$.
