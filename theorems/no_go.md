# Stationary multiplication and a no-go theorem for rank flows

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** 84b33479
**Date:** 2026-08-25 (rev. 2, after adversarial referee report)
**Status:** Theorem 1 and Theorem 2 proved under explicitly stated hypotheses. Remark (a)
now contains an explicit *counterexample* showing that Theorem 1 genuinely fails without
the scalar-action axiom. The rank-3 two-sided analogue remains open (Remark (b)).
**Sources restated:** `continuous_hyperoperation_framework_checkpoint.md` §15–21, §26–28,
§34, §100; `review_2026-08-25.md` §3.
**Numerical support:** `tests/test_no_go.py` (mpmath, 80 digits; 7/7 test groups pass).

---

## 0. Conventions

Throughout, $X:=(0,\infty)$ and all operations are functions $X\times X\to X$, defined on
**all** of $X\times X$. The rank convention is that of checkpoint §2:

$$H_1(a,b)=a+b,\qquad H_2(a,b)=ab,\qquad H_3(a,b)=a^{b},\qquad H_4(a,b)={}^{b}a .$$

"$C^1$" always means "continuously differentiable"; at an endpoint of a parameter interval
it means the one-sided derivative.

**Re-indexing note.** Checkpoint §100 writes the hoped-for rank semigroup as
$H_r=\mathcal S_r(H_0)$. Here the flow is anchored at addition:
$\gamma(t)=\mathcal S_t(H_1)$ with $r=1+t$, so $\gamma(0)=H_1$, $\gamma(1)=H_2$,
$\gamma(2)=H_3$. The two conventions differ by a shift of the base point only.

Two standing warnings about the setting, both inherited from the checkpoint (cf. review
§4c):

* At $t=0$ the generator $\Phi_0=\mathrm{id}$ maps $X$ onto $(0,\infty)$, not onto
  $\mathbb R$, so $(X,A_0)=(X,+)$ is only a **semigroup**: there is no identity element in
  the domain. The algebraic structure of $(X,A_t)$ jumps at $t=0$.
* Negative reals and $0$ are never in play. Every statement is about $X=(0,\infty)$.

---

## 1. Definitions

### 1.1 Generators, generator families, and the two strips

**Definition 1.1 (generator).**
A *generator* is a strictly monotone $C^1$ bijection $\Phi:X\to I$ onto an open interval
$I\subseteq\mathbb R$, with $\Phi'(x)\neq0$ for every $x\in X$. Two generators
$\Phi,\Theta$ are *gauge-equivalent* if $\Theta=c\Phi$ for some $c\neq0$.

**Definition 1.2 (generator family).**
A *generator family* is a map $\Phi:[0,1]\times X\to\mathbb R$, written $\Phi_t(x)$, with

* **(G1)** each $\Phi_t$ is a generator, onto an interval $I_t$; and
  $\Phi_0=\mathrm{id}_X$ (so $I_0=(0,\infty)$), $\Phi_1=\ln$ (so $I_1=\mathbb R$).

**Definition 1.2 carries no $t$-regularity whatsoever.** Regularity in $t$ is always
imposed separately, as (G3) or (G3$'$) in §2; the phrase "$C^1$ family of generators",
used loosely in checkpoint §27, means "generator family satisfying (G3$'$)" and is not
used informally below.

**Definition 1.3 (the two strips).** For a generator family $\Phi$ put

$$A^{\Phi}_t(a,b):=\Phi_t^{-1}\bigl(\Phi_t(a)+\Phi_t(b)\bigr),
\qquad
M^{\Phi}_t(a,b):=\Phi_t^{-1}\bigl(b\,\Phi_t(a)\bigr).$$

$A^\Phi_t$ is *conjugated addition* (associative and commutative wherever defined),
$M^\Phi_t$ is *conjugated scaling*. Endpoint values:

$$A^\Phi_0=H_1,\quad A^\Phi_1=H_2,\qquad M^\Phi_0=H_2,\quad M^\Phi_1=H_3 .$$

The two strips may use **different** families: the first from $\Phi$, the second from a
possibly unrelated $\Psi$. This costs nothing in the proofs and is recorded because the
checkpoint uses $\Psi=\Phi$ (checkpoint §19), which is a genuine extra assumption — and
one that Corollary 3.4 needs.

Domain hypotheses:

* **(G2)** *(local, at the junction)* for each $(a,b)\in X\times X$ there is $\delta>0$
  with $\Phi_t(a)+\Phi_t(b)\in I_t$ for $t\in[1-\delta,1]$ and $b\Psi_t(a)\in J_t$ for
  $t\in[0,\delta]$ ($J_t$ = range of $\Psi_t$);
* **(G2$'$)** *(global, on the whole strip)* $\Phi_t(a)+\Phi_t(b)\in I_t$ and
  $b\Psi_t(a)\in J_t$ for **all** $t\in[0,1]$ and all $(a,b)\in X\times X$.

(G2) suffices for the tangent computations of §2–§3; (G2$'$) is what Definition 1.8 and
Theorem 2 need, since they refer to the whole rank curve on $[1,3]$. Both hold whenever
$I_t=J_t=\mathbb R$ for $t\in(0,1]$, which is the case for Construction A.

**Remark 1.4 (why $M$ and not something else).**
The hyperoperation recursion $M(a,b+1)=A(a,M(a,b))$, $M(a,1)=a$ determines $M(a,n)$ only
for $n\in\mathbb N$, where it equals $\Phi^{-1}(n\Phi(a))$ (checkpoint §19, §21).
Definition 1.3 takes $\Phi^{-1}(b\Phi(a))$ as *the* continuation in $b$.
**This is an assumption, and Theorem 1 is false without it.** Remark (a) in §7 gives an
explicit counterexample and identifies the axiom (a scalar-action / distributive law) that
singles the continuation out.

### 1.2 Rank curves and tangents

**Definition 1.5 (pointwise differentiability; tangent).**
Let $\mathcal F$ be the set of all functions $X\times X\to\mathbb R$. A curve
$J\ni r\mapsto H_r\in\mathcal F$ is *pointwise differentiable* at $r_0$ if for every
$(a,b)\in X\times X$ the real function $r\mapsto H_r(a,b)$ is differentiable at $r_0$; the
*tangent vector* is $\dot H_{r_0}(a,b):=\partial_rH_r(a,b)|_{r=r_0}$. At an interior point
where the curve is given by different formulas on the two sides, differentiability means:
both one-sided derivatives exist and are equal.

**Remark 1.6 (relation to normed and locally convex settings — corrected).**
Let $E$ be a locally convex topological vector space **of functions defined on all of
$X\times X$** in which every point evaluation $\delta_{a,b}:f\mapsto f(a,b)$ is continuous
and linear — e.g. a weighted sup-norm space $E_w$ (Definition 5.1 below), or
$C(X\times X)$ with the compact-open topology, or a $C^k$ space on $X\times X$. If a curve
$r\mapsto H_r\in E$ is differentiable at $r_0$ *in $E$*, then applying $\delta_{a,b}$ shows
it is pointwise differentiable in the sense of Definition 1.5 and the two tangents agree;
since the $\delta_{a,b}$ separate points, the $E$-tangent vanishes iff the pointwise
tangent does.

**This requires $E$ to consist of functions on all of $X\times X$.** It is *false* for
$E=C(K)$ with $K\subsetneq X\times X$ compact, whose elements are only defined on $K$;
Example 1.7 shows the conclusion of Theorem 1 actually fails in that setting. Consequently
§5 uses a weighted sup norm on all of $X\times X$ and never $C(K)$.

**Example 1.7 (why the domain must contain the slices $X\times\{1\}$ and $\{1\}\times X$).**
Take $K=[1.9,\,3.1]^2$, so that $\{ab:(a,b)\in K\}=[3.61,\,9.61]$ is **disjoint** from
$[1.9,3.1]$. Put $u\equiv1$ and let $v$ be any continuous function with $v(x)=x$ for
$x\le3.2$ and $v(x)=0$ for $x\ge3.6$. Then for $(a,b)\in K$,

$$L_u(a,b)=ab\,[1+1-1]=ab,\qquad R_v(a,b)=b\,v(a)-v(ab)=ba-0=ab,$$

so $L_u=R_v$ on $K$ with $\lambda=\mu=1$ — the matching condition $(\star)$ of Theorem 1
holds on $K$ — yet the common value $ab$ is nowhere zero on $K$. The obstruction lives
entirely **off** $K$: $L_u(2,1)=2\cdot u(1)=2$ while $R_v(2,1)=v(2)-v(2)=0$.
Whether or not this pair $(u,v)$ is realized by actual generator families, it shows that
no argument using only the restriction of $(\star)$ to such a $K$ can conclude that the
tangent vanishes. Theorem 1's Steps 1 and 2 evaluate at $b=1$ and $a=1$, and that is not
negotiable. *(Verified in `tests/test_no_go.py`, test group 6; the numbers above are exact.)*

**Definition 1.8 (rank clock; generator-strip rank curve).**
A *rank clock* is a pair of continuous nondecreasing surjections
$\theta_1,\theta_2:[0,1]\to[0,1]$. Given generator families $\Phi,\Psi$ satisfying (G1),
(G2$'$) and a rank clock, the associated *generator-strip rank curve* on $[1,3]$ is

$$H_r:=\begin{cases} A^{\Phi}_{\theta_1(r-1)}, & r\in[1,2],\\[2pt]
M^{\Psi}_{\theta_2(r-2)}, & r\in[2,3],\end{cases}$$

well defined at $r=2$ because $A^\Phi_1=M^\Psi_0=H_2$, with the right integer values
$H_1,H_2,H_3$. The clock is *regular at the junction* if
$\lambda:=\theta_1'(1^-)$ and $\mu:=\theta_2'(0^+)$ exist and are **finite**
(they may be $0$).

**Definition 1.9 (junction paths — the technically primary object).**
A *left path* is a family $(G_r)_{r\in[2-\delta,2]}$ of generators with $G_2=\ln$; a
*right path* is a family $(\widetilde G_r)_{r\in[2,2+\delta]}$ of generators with
$\widetilde G_2=\mathrm{id}$. They induce

$$H_r:=A^{G_r}\ (r\le2),\qquad H_r:=M^{\widetilde G_r}\ (r\ge2),$$

both giving $H_2=ab$ at $r=2$. A generator-strip rank curve (Definition 1.8) with a clock
regular at the junction induces junction paths via $G_r:=\Phi_{\theta_1(r-1)}$ and
$\widetilde G_r:=\Psi_{\theta_2(r-2)}$. Working with junction paths **absorbs the clock**,
so no clock appears in the hypotheses of §2–§3.

---

## 2. The one-sided tangents

This is the computational heart of checkpoint §27, isolated so that the regularity used is
visible.

**Hypothesis (T).** There are functions $u,v:X\to\mathbb R$ such that for every
$(a,b)\in X\times X$ the one-sided derivatives below exist and equal

$$\boxed{\;
\partial_r H_r(a,b)\big|_{r=2^-}=L_u(a,b):=ab\,\bigl[u(a)+u(b)-u(ab)\bigr]\;}
$$
$$\boxed{\;
\partial_r H_r(a,b)\big|_{r=2^+}=R_v(a,b):=b\,v(a)-v(ab)\;}
$$

**Lemma 2.1 (sufficient conditions for (T)).**
Let $(G_r)$, $(\widetilde G_r)$ be junction paths (Definition 1.9) satisfying (G2) and

* **(G3)** for each $x\in X$ the one-sided derivatives
  $u(x):=\partial_rG_r(x)|_{r=2^-}$ and $v(x):=\partial_r\widetilde G_r(x)|_{r=2^+}$ exist,
  and the corresponding difference quotients converge **uniformly on compact subsets of
  $X$**;
* $r\mapsto H_r(a,b)$ is one-sidedly differentiable at $r=2$ from each side.

Then (T) holds with these $u,v$. Moreover $u$ and $v$ are **continuous** on $X$.

*Proof.* Continuity first: $g_r:=(G_r-\ln)/(r-2)$ is continuous for each $r$ (each $G_r$ is
$C^1$ in $x$) and $g_r\to u$ locally uniformly by (G3); a locally uniform limit of
continuous functions is continuous. Same for $v$.

*Left.* Fix $(a,b)$, put $F(r):=H_r(a,b)=A^{G_r}(a,b)$, so $F(2)=ab$ and
$G_r(F(r))=G_r(a)+G_r(b)$. Subtract the $r=2$ instance $\ln(ab)=\ln a+\ln b$ and divide by
$r-2$:

$$\underbrace{\frac{G_r(F(r))-\ln F(r)}{r-2}}_{(\mathrm i)}
+\underbrace{\frac{\ln F(r)-\ln F(2)}{r-2}}_{(\mathrm{ii})}
=\frac{G_r(a)-\ln a}{r-2}+\frac{G_r(b)-\ln b}{r-2}.$$

The right side tends to $u(a)+u(b)$ as $r\uparrow2$. Term (i) is $g_r(F(r))$; since $F$ is
one-sidedly differentiable at $2$ it is continuous there, so $F(r)\to ab$ and $F(r)$ stays
in a compact neighbourhood $K_0$ of $ab$; then
$|g_r(F(r))-u(ab)|\le\sup_{K_0}|g_r-u|+|u(F(r))-u(ab)|\to0$ by locally uniform convergence
and continuity of $u$. Term (ii): $\ln$ is differentiable at $ab$ and $F(r)-ab=O(r-2)$, so
$(\mathrm{ii})=\frac{1}{ab}\frac{F(r)-F(2)}{r-2}+\frac{o(|F(r)-ab|)}{r-2}\to\frac{F'(2^-)}{ab}$.
Hence $u(ab)+F'(2^-)/(ab)=u(a)+u(b)$, i.e. $F'(2^-)=L_u(a,b)$.

*Right.* Put $G(r):=H_r(a,b)=M^{\widetilde G_r}(a,b)$, $G(2)=ab$,
$\widetilde G_r(G(r))=b\,\widetilde G_r(a)$. Subtract the $r=2$ instance $ab=b\cdot a$
(using $\widetilde G_2=\mathrm{id}$) and divide by $r-2$:

$$\frac{\widetilde G_r(G(r))-G(r)}{r-2}+\frac{G(r)-G(2)}{r-2}
=b\,\frac{\widetilde G_r(a)-a}{r-2}.$$

Letting $r\downarrow2$ exactly as above gives $v(ab)+G'(2^+)=b\,v(a)$, i.e.
$G'(2^+)=R_v(a,b)$. $\blacksquare$

**Corollary 2.2 (the family-plus-clock presentation).**
Let $\Phi,\Psi$ be generator families that are jointly $C^1$ on $[0,1]\times X$
(one-sided in $t$ at the endpoints) — call this **(G3$'$)** — and let the clock be regular
at the junction with $\lambda=\theta_1'(1^-)$, $\mu=\theta_2'(0^+)$ finite. Then the
induced junction paths satisfy (G3) with

$$u=\lambda\,u_1,\qquad v=\mu\,v_0,\qquad
u_1:=\partial_t\Phi_t|_{t=1^-},\quad v_0:=\partial_t\Psi_t|_{t=0^+},$$

so (T) holds with $L_u=\lambda L_{u_1}$ and $R_v=\mu R_{v_0}$ (both maps being linear in
$u$, $v$). Existence of the strip derivatives follows from the implicit function theorem
applied to $\Phi_t(F)-\Phi_t(a)-\Phi_t(b)=0$, whose $F$-derivative $\Phi_t'(F)\neq0$.

**Remark 2.3 (the IFT at an endpoint).**
The implicit function theorem in Corollary 2.2 is applied at $t=1$, an endpoint of the
parameter interval. To keep this literal, extend $\Phi$ to $(1-\delta,1+\delta)\times X$ by
$\Phi_t(x):=\ln x+(t-1)u_1(x)$ for $t>1$; this extension is $C^1$ on a neighbourhood of
$(1,ab)$ and has nonvanishing $x$-derivative there (for $\delta$ small, since
$\partial_x\ln=1/x\neq0$ and the correction is $O(\delta)$ locally uniformly). The standard
IFT then gives a $C^1$ solution $F$ on $(1-\delta,1+\delta)$ whose restriction to
$t\le1$ supplies the one-sided derivative. The same device works at $t=0$. Alternatively,
invoke a one-sided IFT directly. Construction A extends analytically in $t$ and needs no
device.

**Lemma 2.4 (gauge invariance).**
Let $\rho:[0,1]\to(0,\infty)$ be differentiable with $\rho(0)=\rho(1)=1$, and set
$\widetilde\Phi_t:=\rho(t)\Phi_t$ (still a generator family). Then
$A^{\widetilde\Phi}_t=A^{\Phi}_t$ and $M^{\widetilde\Phi}_t=M^{\Phi}_t$ for all $t$, while
$\widetilde u_1=u_1+\rho'(1)\ln$ and $\widetilde v_0=v_0+\rho'(0)\,\mathrm{id}$.
Consequently $L_{\widetilde u_1}=L_{u_1}$ and $R_{\widetilde v_0}=R_{v_0}$.

*Proof.* $(\rho\Phi)^{-1}(\rho\Phi(a)+\rho\Phi(b))=\Phi^{-1}(\Phi(a)+\Phi(b))$ and
$(\rho\Phi)^{-1}(b\rho\Phi(a))=\Phi^{-1}(b\Phi(a))$: the scalar cancels. Differentiating
$\rho(t)\Phi_t(x)$ at $t=1$ ($\Phi_1=\ln$, $\rho(1)=1$) gives $\widetilde u_1$; at $t=0$
($\Phi_0=\mathrm{id}$) gives $\widetilde v_0$. Finally
$L_{\ln}(a,b)=ab[\ln a+\ln b-\ln(ab)]=0$ and $R_{\mathrm{id}}(a,b)=ba-ab=0$, and
$u\mapsto L_u$, $v\mapsto R_v$ are linear. $\blacksquare$

**Lemma 2.5 (kernels of the tangent maps).**

1. $R_v\equiv0\iff v(x)=Dx$ for a constant $D$. **No regularity assumption on $v$ is
   needed.**
2. $L_u\equiv0\iff u(ab)=u(a)+u(b)$ for all $a,b\in X$. If in addition $u$ satisfies any
   one of: continuity at a single point; Lebesgue measurability; boundedness above (or
   below) on a set of positive measure; monotonicity on some interval; the Baire
   property — then $u(x)=C\ln x$. Without such a condition the conclusion is false
   (assuming AC).

*Proof.* (1) ($\Leftarrow$) $R_{Dx}(a,b)=bDa-Dab=0$. ($\Rightarrow$) $a=1$ gives
$0=R_v(1,b)=b\,v(1)-v(b)$. (2) $ab>0$, so $L_u\equiv0$ is the logarithmic Cauchy equation;
$a=e^s$, $b=e^r$, $w(s):=u(e^s)$ turns it into $w(s+r)=w(s)+w(r)$ on $\mathbb R$. The
listed conditions are the classical ones forcing $w(s)=Cs$ (Cauchy 1821, continuity;
Darboux 1875, monotonicity/local boundedness; Fréchet 1913, Sierpiński 1920, Banach 1920,
measurability; Ostrowski 1929, boundedness above on a positive-measure set;
Kestelman/Banach, Baire property — see Aczél, *Lectures on Functional Equations and their
Applications*, §2.1). Hamel (1905) gives discontinuous additive $w$. $\blacksquare$

**Corollary 2.6 (the gauge is exactly the kernel).**
$\ker(v\mapsto R_v)=\mathbb R\cdot\mathrm{id}=\mathbb R\cdot\Phi_0$ unconditionally, and
$\ker(u\mapsto L_u)=\mathbb R\cdot\ln=\mathbb R\cdot\Phi_1$ under any regularity condition
of Lemma 2.5(2). By Lemma 2.4 these are precisely the infinitesimal generator-rescalings.
This is the precise content of "modulo the generator-rescaling gauge" in checkpoint §27.

---

## 3. Theorem 1: multiplication is stationary

**Theorem 1 (stationarity at multiplication).**
Let $r\mapsto H_r$ be a rank curve on $[2-\delta,2+\delta]$ satisfying hypothesis (T) with
functions $u,v$. **If $r\mapsto H_r$ is pointwise differentiable at $r=2$**, then its
tangent vector at $r=2$ is zero:

$$\boxed{\;\partial_r H_r(a,b)\big|_{r=2}=0\qquad\text{for all }(a,b)\in(0,\infty)^2 .\;}$$

No regularity assumption on $u$ or $v$ beyond (T) is used, and no assumption relating the
left and right paths.

*Proof.*
Differentiability at $r=2$ means the two one-sided derivatives agree:

$$L_u(a,b)=R_v(a,b)=:T(a,b)\qquad\text{for all }a,b>0. \tag{$\star$}$$

**Step 1 ($b=1$).** $L_u(a,1)=a[u(a)+u(1)-u(a)]=a\,u(1)$ and
$R_v(a,1)=1\cdot v(a)-v(a)=0$. So $(\star)$ gives $a\,u(1)=0$ for every $a>0$, hence
$u(1)=0$.

**Step 2 ($a=1$).** $L_u(1,b)=b[u(1)+u(b)-u(b)]=b\,u(1)=0$ by Step 1, and
$R_v(1,b)=b\,v(1)-v(b)$. So $(\star)$ gives

$$b\,v(1)-v(b)=0\qquad\text{for all }b>0,$$

i.e. $v(b)=Db$ with $D:=v(1)$.

**Step 3.** Then $R_v(a,b)=b(Da)-D(ab)=0$ for all $a,b>0$, so $T=R_v\equiv0$, and by
$(\star)$ also $L_u\equiv0$. $\blacksquare$

**Remark 3.1 (the structural reason Step 1 works).**
$M^{\widetilde G}(a,1)=\widetilde G^{-1}(1\cdot\widetilde G(a))=a$ for **every** generator
$\widetilde G$. Hence $H_r(a,1)=a$ identically on the whole right strip, for any family,
any continuation of the form $\widetilde G^{-1}(b\widetilde G(a))$, and any clock. So the
right tangent vanishes identically on $X\times\{1\}$ — unconditionally, and even when the
rank speed there is infinite. Step 1 is nothing but this observation read through
$(\star)$. It is the reason the theorem is so robust, and the reason Example 1.7's
restriction to a $K$ missing that slice destroys it.

**Remark 3.2 (what Theorem 1 does *not* say).**
It does **not** say that every generator-strip rank curve is stationary at multiplication.
Construction A traversed in its raw parameter ($\theta_i=\mathrm{id}$, so
$\lambda=\mu=1$) is a jointly-$C^1$ generator family with a $C^1$ clock, and its one-sided
tangents at $r=2$ are

$$L(a,b)=ab(ab-a-b),\qquad R(a,b)=(b-1)\ln a-\ln b,$$

which are unequal (e.g. $6$ vs $0.2876\ldots$ at $(2,3)$). That curve is simply **not
differentiable at $r=2$** — it is the kink of checkpoint §26. Theorem 1 is conditional on
differentiability, and every statement of it below carries that hypothesis explicitly.

**Corollary 3.3 (family-plus-clock form).**
Under (G1), (G2), (G3$'$) and a clock regular at the junction, if the generator-strip rank
curve of Definition 1.8 is pointwise differentiable at $r=2$ then its tangent there is
zero. *(Corollary 2.2 supplies (T); apply Theorem 1.)* In particular the conclusion is
unaffected by (i) any reparametrization of rank that is regular at the junction, (ii)
using different generator families on the two strips, (iii) the generator gauge
$\Phi_t\mapsto\rho(t)\Phi_t$ (Lemma 2.4).

**Corollary 3.4 (structure of the endpoint perturbations).**
In the situation of Theorem 1: $v(x)=Dx$ unconditionally, and $u(ab)=u(a)+u(b)$ for all
$a,b>0$; if $u$ satisfies any regularity condition of Lemma 2.5(2) — automatic under (G3),
by Lemma 2.1 — then $u(x)=C\ln x$. Both endpoint perturbations are therefore pure gauge
(Corollary 2.6): $v=D\,\Phi_0$ and $u=C\,\Phi_1$.

In the family-plus-clock presentation this reads $\mu v_0(x)=Dx$ and $\lambda u_1=C\ln$;
to conclude $v_0(x)=Dx$ and $u_1=C\ln$ one needs $\lambda\neq0$ and $\mu\neq0$.

**Remark 3.5 (the Cauchy step is not needed for the no-go).**
Checkpoint §27 continues from $(\star)$ to $u(ab)=u(a)+u(b)$ and then invokes continuity to
get $u=C\ln$. The proof above shows this is **not needed for Theorem 1**: the right tangent
is killed by Step 1 + Step 2 alone, and $(\star)$ transfers the vanishing to the left. The
Cauchy equation and its regularity hypotheses enter only in Corollary 3.4, and through it
in Corollary 3.6.

**Corollary 3.6 (the rank curve is stationary at $r=3$ from the left).**
Assume: (i) **one and the same** generator family $\Phi_t$ is used for both strips
($\Psi=\Phi$, as in checkpoint §19), with the same $t$-parametrization; (ii) the clock is
regular at the junction with $\lambda\neq0$ and $\mu\neq0$; (iii) the rank curve is
differentiable at $r=2$; (iv) (G3) holds, so that Corollary 3.4 gives $u_1=C\ln$;
(v) $\partial_tM^{\Phi}_t(a,b)|_{t=1^-}$ exists. Then that derivative equals
$a^{b}\bigl[b\,u_1(a)-u_1(a^{b})\bigr]$ (proved below) and therefore

$$\partial_t M^{\Phi}_t(a,b)\big|_{t=1^-}
= a^{b}\bigl[bC\ln a - C\,b\ln a\bigr]=0 .$$

So the second strip is stationary at **both** of its ends. Consequently, if the rank curve
is continued past $r=3$ by *any* construction and is pointwise differentiable at $r=3$ with
a clock regular at that junction, then $\partial_rH_r|_{r=3}=0$ as well.

*Proof of the tangent formula.* With $G(t)=M^\Phi_t(a,b)$, $\Phi_t(G(t))=b\Phi_t(a)$;
subtract the $t=1$ instance $\ln(a^b)=b\ln a$, divide by $t-1$ and let $t\uparrow1$ exactly
as in Lemma 2.1, using $\Phi_1=\ln$, $\Phi_1'(x)=1/x$, $G(1)=a^b$:
$u_1(a^b)+G'(1^-)/a^{b}=b\,u_1(a)$. $\blacksquare$

**Remark 3.7 (when are Corollary 3.6's hypotheses satisfiable? — read this before using it).**
Hypotheses (i) and (ii) together are restrictive, and **none** of the three presentations
of Construction A used elsewhere in this note satisfies both:

* *Raw clock* ($\theta_i=\mathrm{id}$, $\lambda=\mu=1$, $\Psi=\Phi$): here
  $u_1=\ln-\mathrm{id}\neq C\ln$, so the rank curve is not differentiable at $r=2$ and
  (iii) fails. Indeed the rank-3 left tangent is then
  $\partial_tM_t(a,b)|_{t=1^-}=a^b\bigl[b(\ln a-a)-(b\ln a-a^b)\bigr]=a^{b}(a^{b}-ab)$,
  which equals $\mathbf{16}$ at $(a,b)=(2,3)$ — emphatically nonzero.
* *External $\sin^2$ clock* (Construction A with $\theta_i=\sin^2(\pi\cdot/2)$): here
  $\lambda=\mu=0$, so (ii) fails and Corollary 3.4 yields nothing about $u_1$.
* *Definition 4.4's rank-parametrization*: the left path ($G_2=\ln$) and the right path
  ($\widetilde G_2=\mathrm{id}$) are separate objects with different normalizations, so
  there is no single shared family and no shared $u_1$ to transfer to $r=3$.

The hypotheses **are** satisfiable, by absorbing the clock into the family: take
$\Phi_t:=\Phi^{A}_{q(t)}$ with $q(t)=\sin^2(\pi t/2)$ and the identity clock, so
$\lambda=\mu=1$, $\Psi=\Phi$, and $u_1=q'(1)(\ln-\mathrm{id})=0=C\ln$ with $C=0$.
More generally Corollary 3.4 forces $u_1=C\ln=C\,\Phi_1$, an infinitesimal gauge
(Corollary 2.6), and the content of Corollary 3.6 is exactly:

> a pure-gauge $u_1$ moves **neither** strip at $t=1$.

That is a real statement, but its reach is limited to architectures built from a single,
shared, identically-parametrized generator family.

---

## 4. Recovering the generator from the operation

Definition 1.8 presents a rank curve as *(family, clock)*; that decomposition is not
canonical. The next lemmas show the generator is determined by the operation up to gauge,
so the only genuine freedom is the parametrization.

**Lemma 4.1 (uniqueness of the generator, first strip).**
Let $\Phi,\Theta$ be generators with ranges $I,I'$ and
$\Phi^{-1}(\Phi(a)+\Phi(b))=\Theta^{-1}(\Theta(a)+\Theta(b))$ for all $a,b\in X$ where both
sides are defined. Assume $I\in\{\mathbb R,\ (0,\infty),\ (-\infty,0)\}$. Then
$\Theta=c\Phi$ for some $c\neq0$.

*Proof.* $\chi:=\Theta\circ\Phi^{-1}:I\to I'$ is a strictly monotone bijection with
$\chi(s+s')=\chi(s)+\chi(s')$ whenever $s,s',s+s'\in I$. If $I=\mathbb R$ this is Cauchy's
equation on $\mathbb R$, and a monotone solution is $\chi(s)=cs$ (Darboux). If
$I=(0,\infty)$ then $s,s'>0\Rightarrow s+s'\in I$, so $\chi$ is additive on the semigroup
$(0,\infty)$; such a function extends uniquely to an additive function on $\mathbb R$ by
$\chi(0):=0$, $\chi(-s):=-\chi(s)$, and monotonicity again forces linearity. $I=(-\infty,0)$
is symmetric. $\blacksquare$

**Remark 4.2 (why the hypothesis on $I$ is needed).**
For a general interval the relation is a *restricted* Cauchy equation, and two things can
go wrong. (i) It can be vacuous: if $I=(1,2)$ then $s,s'\in I\Rightarrow s+s'\in(2,4)$
misses $I$ entirely, and the lemma is false. (ii) Even when nonvacuous, passing to a global
additive function requires an extension theorem for restricted Cauchy equations
(Aczél–Erdős; Daróczy–Losonczi; see Aczél §2.1.4), not merely Darboux. The hypothesis
$I\in\{\mathbb R,(0,\infty),(-\infty,0)\}$ covers every generator arising from (G1)
($I_t=\mathbb R$ for $t\in(0,1]$, $I_0=(0,\infty)$) and lets us avoid both issues.
Lemma 4.1 is the uniqueness half of Aczél's representation theorem for continuous, strictly
monotone, associative, cancellative operations (cf. checkpoint §16).

**Lemma 4.3 (uniqueness of the generator, second strip — with its domain caveat).**
Let $\Psi$ be a generator with range $J$, $M(a,b)=\Psi^{-1}(b\Psi(a))$, and fix $a_0\in X$
with $\Psi(a_0)\neq0$. Then $h(b):=M(a_0,b)$ is injective with

$$\operatorname{range}(h)=\Psi^{-1}\bigl(J\cap\mathbb R_{>0}\Psi(a_0)\bigr),
\qquad
\Psi(y)=\Psi(a_0)\,h^{-1}(y)\ \ \text{on that range.}$$

So $\Psi$ is determined by $M$ up to a nonzero scalar **only on
$\Psi^{-1}(J\cap\mathbb R_{>0}\Psi(a_0))$**, which is a *proper* subset of $X$ whenever
$\Psi$ takes both signs. For Construction A at $q>0$, $\Phi_q$ vanishes at the neutral
element $e_q\in X$ (checkpoint §29), so for $a_0>e_q$ the range of $h$ is $(e_q,\infty)$,
not $X$.

*Proof.* $\Psi(M(a_0,b))=b\Psi(a_0)$; $\Psi$ is injective and $\Psi(a_0)\neq0$, so $h$ is
injective and $b=h^{-1}(y)$ for $y=M(a_0,b)$, whence $\Psi(y)=\Psi(a_0)h^{-1}(y)$. As $b$
ranges over $X=(0,\infty)$, $b\Psi(a_0)$ ranges over $\mathbb R_{>0}\Psi(a_0)$, intersected
with $J$ for solvability. $\blacksquare$

**Complement 4.3$'$ (a single global scalar).**
If $0\notin J$ then $\operatorname{range}(h)=X$ and Lemma 4.3 already determines $\Psi$ up
to one scalar. If $0\in J$, let $e:=\Psi^{-1}(0)\in X$; it is determined by $M$ alone, as
the unique point with $M(e,b)=e$ for all $b>0$. Choosing $a_0$ with $\Psi(a_0)>0$ and $a_1$
with $\Psi(a_1)<0$, Lemma 4.3 determines $\Psi$ up to a scalar $c_0$ on
$\Psi^{-1}(J\cap(0,\infty))$ and up to a scalar $c_1$ on $\Psi^{-1}(J\cap(-\infty,0))$.
Since $\Psi$ is $C^1$ with $\Psi'(e)\neq0$ (Definition 1.1), a function equal to $c_0\Psi$
above $e$ and $c_1\Psi$ below $e$ has one-sided derivatives $c_0\Psi'(e)$ and $c_1\Psi'(e)$
at $e$; $C^1$-ness forces $c_0=c_1$. Hence $\Psi$ is determined by $M$ up to a single
global nonzero scalar.

**Definition 4.4 (rank-parametrized, junction-normalized paths).**
Fix $a_0>1$. Let $r\mapsto H_r$ be a rank curve on $[1,3]$ such that each $H_r$,
$r\in[1,2]$, is a conjugated addition and each $H_r$, $r\in[2,3]$, is a conjugated scaling.
By Lemmas 4.1, 4.3, 4.3$'$ generators exist and are unique up to a scalar; normalize

$$\Phi^{(r)}(a_0)=\ln a_0\ (r\in[1,2]),\qquad \Psi^{(r)}(a_0)=a_0\ (r\in[2,3]).$$

Then $\Phi^{(2)}=\ln$ and $\Psi^{(2)}=\mathrm{id}$, so $(\Phi^{(r)})_{r\le2}$ is a left path
and $(\Psi^{(r)})_{r\ge2}$ a right path in the sense of Definition 1.9, **with strip
parameter $=r$**.

**These are *not* generator families in the sense of (G1).** The normalization is imposed
at $a_0$ for every $r$, which fixes the junction values but not the far ends: e.g.
$H_1=a+b=A^{\mathrm{id}}$ has generators $c\cdot\mathrm{id}$, and $c\,a_0=\ln a_0$ gives
$\Phi^{(1)}=(\ln a_0/a_0)\,x\neq\mathrm{id}$; similarly $\Psi^{(3)}\neq\ln$. This is
harmless: Lemma 2.1 uses only that each member is a generator and that the *junction*
values are $\ln$ and $\mathrm{id}$.

**Proposition 4.5 (no clock, no reparametrization freedom).**
In the situation of Definition 4.4, suppose
$u:=\partial_r\Phi^{(r)}|_{r=2^-}$ and $v:=\partial_r\Psi^{(r)}|_{r=2^+}$ exist locally
uniformly in $x$. Then hypothesis (T) holds (with strip parameter $=r$, i.e. effectively
$\lambda=\mu=1$), and if $r\mapsto H_r$ is pointwise differentiable at $r=2$ its tangent
there is $0$.

*Proof.* Lemma 2.1 applied to the junction paths $(\Phi^{(r)}),(\Psi^{(r)})$, then
Theorem 1. $\blacksquare$

**Proposition 4.6 (scale-free form: any leading-order profile, in any scale).**
Proposition 4.5 assumes the paths move at rate exactly $O(r-2)$. That is unnecessary.
Write $\Phi^{(r)}=\ln+\eta_r$ and $\Psi^{(r)}=\mathrm{id}+\widetilde\eta_r$, so
$\eta_2=\widetilde\eta_2=0$, and suppose there exist *scales*
$\varepsilon:[2-\delta,2)\to\mathbb R\setminus\{0\}$ and
$\widetilde\varepsilon:(2,2+\delta]\to\mathbb R\setminus\{0\}$ with
$\varepsilon,\widetilde\varepsilon\to0$ and *profiles*

$$\frac{\eta_r}{\varepsilon(r)}\longrightarrow\zeta,
\qquad
\frac{\widetilde\eta_r}{\widetilde\varepsilon(r)}\longrightarrow\xi
\qquad\text{locally uniformly on }X$$

($\zeta\equiv0$ or $\xi\equiv0$ permitted). Then:

1. $\displaystyle\lim_{r\uparrow2}\frac{H_r-H_2}{\varepsilon(r)}=L_\zeta$ and
   $\displaystyle\lim_{r\downarrow2}\frac{H_r-H_2}{\widetilde\varepsilon(r)}=R_\xi$,
   pointwise on $X\times X$.
2. $T(a,1)=0$ for every $a>0$, **unconditionally** (Remark 3.1).
3. If $H_r$ is pointwise differentiable at $r=2$ with tangent $T$, and if
   $\lambda':=\lim_{r\uparrow2}\varepsilon(r)/(r-2)$ and
   $\mu':=\lim_{r\downarrow2}\widetilde\varepsilon(r)/(r-2)$ exist and are **finite**, then
   $T=\lambda'L_\zeta=\mu'R_\xi$ and Steps 1–3 of Theorem 1 run verbatim with
   $(\zeta,\xi,\lambda',\mu')$ in place of $(u,v,\lambda,\mu)$; hence $T\equiv0$.
4. If $|\lambda'|=\infty$ then $L_\zeta\equiv0$; if $|\mu'|=\infty$ then $R_\xi\equiv0$.

*Proof.* (1) Left: $\ln F(r)+\eta_r(F(r))=\ln a+\eta_r(a)+\ln b+\eta_r(b)$ with
$F(r)=H_r(a,b)$, so $\ln F-\ln(ab)=\eta_r(a)+\eta_r(b)-\eta_r(F)$. Dividing by
$\varepsilon(r)$, the right side tends to $\zeta(a)+\zeta(b)-\zeta(ab)$ (using $F\to ab$,
local uniformity, and continuity of $\zeta$ as a locally uniform limit of continuous
functions); hence $\ln F-\ln(ab)=O(\varepsilon)$, so $F-ab=O(\varepsilon)$ and
$(F-ab)/\varepsilon\to ab[\zeta(a)+\zeta(b)-\zeta(ab)]=L_\zeta$. Right: with
$G(r)=H_r(a,b)$, $G+\widetilde\eta_r(G)=ba+b\widetilde\eta_r(a)$, so
$G-ab=b\widetilde\eta_r(a)-\widetilde\eta_r(G)$; divide by $\widetilde\varepsilon$.
(2) Remark 3.1. (3) $T=\lim(H_r-H_2)/(r-2)=\lim[(H_r-H_2)/\varepsilon]\cdot[\varepsilon/(r-2)]
=\lambda'L_\zeta$, similarly $=\mu'R_\xi$; the three steps of Theorem 1 use only the
identity $\lambda'L_\zeta=\mu'R_\xi$ and the algebraic forms of $L,R$.
(4) $(H_r-H_2)/(r-2)=[(H_r-H_2)/\varepsilon]\cdot[\varepsilon/(r-2)]$; the first factor
tends to $L_\zeta(a,b)$ and the second diverges, so a finite limit forces
$L_\zeta(a,b)=0$. $\blacksquare$

**Remark 4.7 (what Proposition 4.6 buys).**
Proposition 4.5 is the case $\varepsilon=\widetilde\varepsilon=r-2$. Proposition 4.6 also
covers paths that move quadratically, or at rate $|r-2|^{3/2}$, or at any other rate — as
long as *some* leading-order profile exists. The only architectures left uncovered are
those with **no leading-order profile in any scale**, e.g. $\eta_r$ whose normalizations
$\eta_r/\|\eta_r\|$ oscillate between two different profiles as $r\uparrow2$. We know of no
such construction and no reason to want one, but we cannot exclude it.

---

## 5. Rank flows

### 5.1 The space

**Definition 5.1 (weight; the Banach space $E_w$; the affine space of operations).**
Define the *reference weight*

$$w(a,b):=\Bigl(1+\sum_{k=1}^{4}\bigl|H_k(a,b)-H_2(a,b)\bigr|\Bigr)^{-1}\in(0,1],$$

and let

$$E_w:=\{f:X\times X\to\mathbb R\ :\ \|f\|_w:=\sup_{X\times X}w\,|f|<\infty\},$$

a Banach space. Point evaluations are continuous ($|f(a,b)|\le\|f\|_w/w(a,b)$) and separate
points, so Remark 1.6 applies to $E_w$. By construction $\|H_k-H_2\|_w\le1$ for
$k=1,2,3,4$, so all four integer hyperoperations lie in the affine space

$$\mathcal A:=H_2+E_w .$$

We require throughout §5 that $\mathcal O\subseteq\mathcal A$, so that $\|P-Q\|_w<\infty$
for all $P,Q\in\mathcal O$ and $\|\cdot\|_w$ is a genuine (finite) norm on differences.

**Remark 5.2 (why not a seminorm on a compact rectangle).**
An earlier draft used $\|f\|_K=\sup_K|f|$ for a compact rectangle $K$. That has two
defects. First, members of $\mathcal O$ need not be bounded on $K$ a priori, so $\|\cdot\|_K$
is an *extended-real* seminorm and $\mathcal O$ carries no linear structure. Second, and
worse, a hypothesis of the form $\|X(P)\|_K\le\omega(\|P-H_2\|_K)$ is a **locality**
assumption as well as a regularity one: it lets the field's behaviour off $K$ be
unconstrained, and by Example 1.7 the conclusion of Theorem 1 is genuinely false when only
$K$-data is available. The weighted norm $\|\cdot\|_w$ sees all of $X\times X$ and removes
both defects.

### 5.2 Rank flows

**Definition 5.3 (rank flow).**
Let $\mathcal O\subseteq\mathcal A$. A *rank flow* on $\mathcal O$ is a family
$(\mathcal S_t)_{t\in\mathbb R}$ of maps $\mathcal S_t:\mathcal O\to\mathcal O$ with:

* **(F1)** $\mathcal S_0=\mathrm{id}$ and $\mathcal S_{s+t}=\mathcal S_s\circ\mathcal S_t$
  for all $s,t\in\mathbb R$ (checkpoint §100);
* **(F2)** $H_1,H_2,H_3\in\mathcal O$ and $\mathcal S_1(H_1)=H_2$, $\mathcal S_1(H_2)=H_3$;
* **(F3)** *(generator field along the orbit)* with
  $\mathcal O_{\mathrm{orb}}:=\{\mathcal S_t(H_1):t\in\mathbb R\}$, for every
  $P\in\mathcal O_{\mathrm{orb}}$ the limit
  $X(P):=\lim_{s\to0}\bigl(\mathcal S_s(P)-P\bigr)/s$ exists in $(E_w,\|\cdot\|_w)$.

$\mathcal O_{\mathrm{orb}}$ is invariant, and $H_2=\mathcal S_1(H_1)$,
$H_3=\mathcal S_2(H_1)$ lie in it, so $X$ is defined at $H_2$ and $H_3$. Since evaluations
are $\|\cdot\|_w$-continuous, (F3) also gives pointwise convergence on all of $X\times X$.

**Remark 5.4 ((F1) is a group; how much of it is used).**
Only $\mathcal S_{s+t}=\mathcal S_s\circ\mathcal S_t$ for $s,t\ge0$ and the two-sided limit
in (F3) are used below. In particular the reversed-flow half of Lemma 5.8's proof is
dispensable: $\varphi\equiv0$ on $[0,\infty)$ already gives $\mathcal S_1(H_2)=H_2$, which
is the contradiction. So Theorem 2 survives verbatim for a *semigroup*
$(\mathcal S_t)_{t\ge0}$ provided (F3) is read as a right-hand derivative. Invertibility is
needed only if one wants the two-sided derivative in (F3).

**Lemma 5.5 (the orbit solves $\dot\gamma=X(\gamma)$).**
Under (F1), (F3), $\gamma(t):=\mathcal S_t(H_1)$ is differentiable at every $t\in\mathbb R$
in $\|\cdot\|_w$ (hence pointwise on $X\times X$) with $\gamma'(t)=X(\gamma(t))$.

*Proof.* $\gamma(t+s)=\mathcal S_s(\gamma(t))$ by (F1), so
$\bigl(\gamma(t+s)-\gamma(t)\bigr)/s=\bigl(\mathcal S_s(P)-P\bigr)/s$ with
$P=\gamma(t)\in\mathcal O_{\mathrm{orb}}$, which converges to $X(P)$ by (F3). $\blacksquare$

**Lemma 5.6 ($H_2$ is not an equilibrium).**
$H_3\neq H_2$: $H_3(2,3)=8\neq6=H_2(2,3)$, so $\|H_3-H_2\|_w\ge2\,w(2,3)>0$. Hence by
(F2), $\mathcal S_1(H_2)=H_3\neq H_2$, i.e. $H_2$ is not a fixed point.
Moreover the coincidence set $Z:=\{(a,b)\in X^2:a^b=ab\}$ has empty interior: $a^b=ab$
$\iff(b-1)\ln a=\ln b$, so $Z=\{b=1\}\cup\{(b^{1/(b-1)},b):b>0,\ b\neq1\}$, a union of two
curves. The choice $(2,3)$ is only for concreteness.

**Remark 5.7 (zero velocity does not imply equilibrium — and the status of this example).**
The implication "$X(P)=0\Rightarrow\mathcal S_t(P)=P$" is **not** valid for merely
continuous generator fields. On $E=\mathbb R$ set $\mathcal S_s(x):=(x^{1/3}+s)^3$. This is
a genuine one-parameter group of homeomorphisms
($\mathcal S_s\circ\mathcal S_t=\mathcal S_{s+t}$, $\mathcal S_0=\mathrm{id}$), with
$X(x)=\frac{d}{ds}\big|_0(x^{1/3}+s)^3=3x^{2/3}$ continuous everywhere; yet $X(0)=0$ while
$\mathcal S_s(0)=s^3\neq0$. Note $\omega(\rho)=3\rho^{2/3}$ has
$\int_0 d\rho/\omega(\rho)<\infty$, i.e. it violates exactly the condition imposed next.

**This example lives in $\mathbb R$, not in a space of binary operations.** It shows the
*implication* is invalid in general; we do **not** claim that such a pathology is realizable
by a rank flow on $\mathcal A$. Whether it is remains Open Question 2, and (F4) is imposed
precisely because we cannot settle that.

* **(F4)** *(Osgood condition at $H_2$)* There exist $\delta>0$ and continuous
  $\omega:[0,\delta)\to[0,\infty)$ with $\omega(0)=0$, $\omega(\rho)>0$ for $\rho>0$ and
  $\int_0^{\delta/2}d\rho/\omega(\rho)=+\infty$, such that
  $\|X(P)-X(H_2)\|_w\le\omega\bigl(\|P-H_2\|_w\bigr)$ for every $P\in\mathcal O_{\mathrm{orb}}$
  with $\|P-H_2\|_w<\delta$.

> **Correction (2026-08-25, found during the Lean formalization `lean/Hyperops/RankFlow.lean`).**
> An earlier revision stated (F4) as $\|X(P)\|_w\le\omega(\|P-H_2\|_w)$. That form is
> self-defeating: $H_2=\mathcal S_1(H_1)$ is itself an orbit point with $\|H_2-H_2\|_w=0<\delta$,
> so it gives $X(H_2)=0$ outright and Theorem 2's appeal to Theorem 1 (and hypothesis (F5))
> becomes idle. The difference form above is the honest "Osgood/Lipschitz *at* $H_2$"
> condition; it does not force $X(H_2)=0$, and Theorem 1 is genuinely load-bearing. In
> Lemma 5.8 the hypothesis $X(H_2)=0$ makes the two forms coincide along the orbit, so its
> proof is unchanged. The Lipschitz case of Theorem 2 is machine-checked in this corrected
> form (`Hyperops.RankFlow.no_rank_flow`).

(F4) holds whenever $X$ is Lipschitz near $H_2$ in $\|\cdot\|_w$ (take $\omega(\rho)=C\rho$),
in particular whenever $X$ is $C^1$ as a map into $E_w$ — i.e. for any $C^1$ flow on a
Banach manifold modelled on $E_w$. It does **not** follow from continuity of $X$ alone.

**Lemma 5.8 (zero velocity $\Rightarrow$ equilibrium, under (F4)).**
Assume (F1), (F3), (F4) and $X(H_2)=0$. Then $\mathcal S_t(H_2)=H_2$ for every
$t\in\mathbb R$.

*Proof.* Let $\eta(t):=\mathcal S_t(H_2)=\gamma(1+t)$; by Lemma 5.5, $\eta$ is
$\|\cdot\|_w$-differentiable with $\eta'(t)=X(\eta(t))$, $\eta(0)=H_2$, $\eta'(0)=0$. Put
$\varphi(t):=\|\eta(t)-H_2\|_w$, so $\varphi(0)=0$ and $\varphi$ is continuous.

Let $\tau:=\sup\{t\ge0:\varphi(s)<\delta/2\ \forall s\in[0,t]\}>0$. On $[0,\tau)$ we have
$\varphi<\delta/2$, hence $\|\eta'(t)\|_w=\|X(\eta(t))\|_w\le\omega(\varphi(t))\le
W:=\max_{[0,\delta/2]}\omega<\infty$ ($\omega$ is continuous on the compact
$[0,\delta/2]\subset[0,\delta)$).

*Local Lipschitzness of $\eta$.* Differentiability alone does **not** imply local
Lipschitzness (consider $x^2\sin(1/x^2)$). What is used is the *bound* $\|\eta'\|_w\le W$
together with the mean value **inequality** for differentiable Banach-space-valued
functions: $\|\eta(t)-\eta(s)\|_w\le W|t-s|$ for $s,t\in[0,\tau)$. Hence $\varphi$ is
$W$-Lipschitz (reverse triangle inequality), therefore absolutely continuous, differentiable
a.e., and $|\varphi'(t)|\le\|\eta'(t)\|_w\le\omega(\varphi(t))$ a.e.

*Osgood comparison.* Suppose $\varphi(t_1)>0$ for some $t_1\in(0,\tau)$. Let
$t_0:=\sup\{t\le t_1:\varphi(t)=0\}$; then $t_0<t_1$, $\varphi(t_0)=0$, $\varphi>0$ on
$(t_0,t_1]$. Fix $\rho_0\in\bigl(0,\varphi(t_1)\bigr)$ — note $\varphi(t_1)<\delta/2$, so
automatically $\rho_0<\delta/2$ and $\Omega(\rho):=\int_{\rho_0}^{\rho}ds/\omega(s)$ is
well defined, $C^1$ and increasing on $(0,\delta/2]$, with $\Omega(\rho)\to-\infty$ as
$\rho\downarrow0$ (the Osgood condition). Then
$\frac{d}{dt}\Omega(\varphi(t))=\varphi'(t)/\omega(\varphi(t))\le1$ a.e. on
$[t_0+\varepsilon,t_1]$, so $\Omega(\varphi(t_1))-\Omega(\varphi(t_0+\varepsilon))\le
t_1-t_0-\varepsilon$. Letting $\varepsilon\downarrow0$ makes the left side $\to+\infty$
while the right side stays $\le t_1-t_0$: contradiction. Hence $\varphi\equiv0$ on
$[0,\tau)$, which forces $\tau=\infty$ (a finite $\tau$ would need $\varphi(\tau)=\delta/2$,
impossible by continuity). So $\varphi\equiv0$ on $[0,\infty)$.

By Remark 5.4 this already suffices. If one wants all $t\in\mathbb R$: apply the same
argument to the reversed flow $t\mapsto\mathcal S_{-t}$, whose generator field is $-X$ and
which satisfies the same (F4); or note that
$\Gamma:=\{t\in\mathbb R:\mathcal S_t(H_2)=H_2\}$ is a subgroup of $(\mathbb R,+)$ by (F1)
containing $[0,\infty)$, hence $\Gamma=\mathbb R$. $\blacksquare$

**Remark 5.9 (a Dini-derivative variant).**
One can avoid the mean value inequality entirely: from
$|\varphi(t+h)-\varphi(t)|\le\|\eta(t+h)-\eta(t)\|_w$ and differentiability of $\eta$ one
gets $D^+\varphi(t)\le\|\eta'(t)\|_w\le\omega(\varphi(t))$ at **every** $t$, and a
continuous function with $D^+\bigl(\Omega\circ\varphi\bigr)\le1$ everywhere satisfies the
same integrated inequality (classical Dini-derivative monotonicity criterion; see Walter,
*Differential and Integral Inequalities*, §I.4). Either route is rigorous.

### 5.3 Theorem 2

**Theorem 2 (no-go for rank flows).**
Let $(\mathcal S_t)$ be a rank flow on $\mathcal O\subseteq\mathcal A$ satisfying
(F1)–(F4). Suppose its orbit $\gamma(t)=\mathcal S_t(H_1)$ coincides, on $t\in[0,2]$ and
under the identification $r=1+t$, with a generator-strip rank curve, in either of the
following senses:

* **(F5-i)** *(family and clock)* there are generator families $\Phi,\Psi$ satisfying (G1),
  (G2$'$), (G3$'$) and a rank clock, regular at the junction, with
  $\gamma(t)=A^{\Phi}_{\theta_1(t)}$ for $t\in[0,1]$ and
  $\gamma(1+t)=M^{\Psi}_{\theta_2(t)}$ for $t\in[0,1]$; **or**
* **(F5-ii)** *(rank-parametrized)* each $\gamma(t)$, $t\in[0,1]$, is a conjugated addition
  and each $\gamma(1+t)$, $t\in[0,1]$, is a conjugated scaling, and the junction-normalized
  paths of Definition 4.4 are one-sidedly differentiable at $r=2$, locally uniformly in
  $x$ (Proposition 4.5); **or** the scale-free version of Proposition 4.6(3).

Then no such flow exists: the hypotheses are contradictory.

*Proof.*
By Lemma 5.5, $\gamma$ is differentiable at $t=1$ with $\gamma'(1)=X(H_2)$; in particular
the curve $r\mapsto\gamma(r-1)$ is pointwise differentiable at $r=2$. Under (F5-i),
Corollary 3.3 applies; under (F5-ii), Proposition 4.5 (or 4.6(3)) applies. Either way

$$X(H_2)(a,b)=\partial_rH_r(a,b)\big|_{r=2}=0\qquad\text{for all }(a,b)\in X\times X,$$

so $\|X(H_2)\|_w=0$. By (F4) and Lemma 5.8, $\mathcal S_t(H_2)=H_2$ for all $t$. Taking
$t=1$ and using (F2), $H_3=\mathcal S_1(H_2)=H_2$ — contradicting Lemma 5.6.
$\blacksquare$

**Corollary 5.10 (the same contradiction at rank 3).**
Suppose in addition that Corollary 3.6's hypotheses hold (see Remark 3.7 for when they can:
one shared, identically-parametrized family; $\lambda,\mu\neq0$; the Cauchy regularity),
that $\mathcal S_1(H_3)=H_4$ with $H_4\in\mathcal O$, and that (F4) also holds at $H_3$. If
the orbit is pointwise differentiable at $t=2$ with a clock regular at that junction, then
by Corollary 3.6 the left tangent at $r=3$ already vanishes, hence $X(H_3)=0$, hence
$\mathcal S_1(H_3)=H_3$ by Lemma 5.8. But $H_4(2,3)={}^{3}2=2^{2^{2}}=16\neq8=H_3(2,3)$.
Contradiction. **No analysis of the third strip is required** — see Remark (b).

**Remark 5.11 (a Banach-manifold version).**
Take $\mathcal O$ an open subset of $\mathcal A$ (or a $C^1$ Banach manifold modelled on
$E_w$) and $(\mathcal S_t)$ a $C^1$ flow with $C^1$ generator vector field $X$. Then (F3)
and (F4) hold automatically ($X$ locally Lipschitz), and Lemma 5.8 is Picard–Lindelöf
uniqueness at an equilibrium. The essential point — and the reason $E_w$ rather than
$C(K)$ — is that Theorem 1's Steps 1 and 2 evaluate at $b=1$ and $a=1$, so the model space
must consist of functions defined on all of $X\times X$ (Remark 1.6, Example 1.7).

---

## 6. Can a reparametrized orbit dodge Theorem 2?

Theorem 1 is a statement about the *parametrized* rank curve; Theorem 2 needs the tangent
in *flow time*. This section makes precise what reparametrization can and cannot do.

**Proposition 6.1 (case analysis in the extended rank speed).**
Work in the family-plus-clock presentation (F5-i) but drop the finiteness of the clock
derivatives; assume only that the one-sided rank speeds
$\lambda,\mu\in[0,+\infty]$ exist in the extended sense, and that (G3$'$) holds so that
$L_{u_1},R_{v_0}$ are defined.

1. If $\lambda=0$ or $\mu=0$, then $X(H_2)=0$ and Theorem 2's contradiction stands.
2. If $\lambda,\mu\in(0,\infty)$: this is Theorem 2 via (F5-i); $X(H_2)=0$.
3. If $\lambda=+\infty$ then $L_{u_1}\equiv0$; if $\mu=+\infty$ then $R_{v_0}\equiv0$. In
   these cases the strip is stationary in its own parameter, but the corresponding
   **one-sided** limit is not determined by first-order data.

*Proof.* (1) If $\mu=0$:
$\gamma'(1^+)=\lim\frac{M_{\theta_2(s)}-ab}{\theta_2(s)}\cdot\frac{\theta_2(s)}{s}
=R_{v_0}\cdot0=0$ (with the convention that the first factor is replaced by its limit when
$\theta_2(s)=0$), and $\gamma'(1)=\gamma'(1^+)=0$. Symmetrically for $\lambda=0$.
(2) Corollary 3.3. (3) As in Proposition 4.6(4): the first factor tends to $L_{u_1}(a,b)$
and the second to $\pm\infty$, so a finite limit forces $L_{u_1}(a,b)=0$. $\blacksquare$

**Example 6.2 (case (3) is real at the level of a (family, clock) pair).**
Take $\Psi_t(x):=(1-t^2)x+t^2\ln x$, a generator family with
$v_0=\partial_t\Psi_t|_{t=0}=0$, hence $R_{v_0}\equiv0$. Traverse it with the singular clock
$\theta_2(s)=\sqrt s$, so $\mu=+\infty$. The composite is $M^{\Psi}_{\sqrt s}=M^{A}_{s}$ —
Construction A's second strip in its raw parameter — whose derivative at $s=0$ is
$R(a,b)=(b-1)\ln a-\ln b\not\equiv0$. A strip with vanishing first-order motion, traversed
infinitely fast, produces a nonzero one-sided tangent: second-order motion of the family is
promoted to first order by the clock.

**Proposition 6.3 (the two conditions are genuinely different — corrected).**
The following two hypotheses are **not** equivalent, and neither implies the other in
general:

* **(C1)** the clock is regular at the junction ($\lambda,\mu$ finite);
* **(C2)** the junction-normalized, rank-parametrized paths of Definition 4.4 are
  one-sidedly differentiable at $r=2$, locally uniformly in $x$.

Example 6.2 satisfies (C2) but not (C1): there $\mu=+\infty$, yet the rank-parametrized
right path is $\Psi^{(2+s)}\propto(1-s)x+s\ln x$, which *is* differentiable at $s=0$.
Conversely (C1) together with (G3$'$) does imply (C2), since then
$\partial_s\Psi_{\theta_2(s)}|_{s=0}=\mu\,v_0$ is finite. So (C2) is the weaker and more
useful hypothesis, and it is the one Proposition 4.5 uses.

> **The honest boxed statement.** *A reparametrized orbit cannot dodge Theorem 2 as long as
> the junction-normalized rank-parametrized paths admit a leading-order profile in some
> scale (Proposition 4.6). This is implied by (C2), which in turn is implied by (C1) plus
> (G3$'$), but is strictly weaker than either.*

**What remains genuinely open.** Proposition 6.1(3) leaves a gap when a rank speed is
infinite *and* no leading-order profile exists in any scale (Remark 4.7). In that gap one
still knows $L_{u_1}\equiv0$ or $R_{v_0}\equiv0$ — the architecture is degenerate at
multiplication either way — but the two-sided tangent is not pinned down. We emphasize
that we exhibit **no** example in which the two-sided tangent is nonzero: Example 6.2
constrains only one side. Building a genuine two-sided example would require matching the
second-order behaviour of one strip against $\lambda L_{u_1}$ on the other, and we leave it
open (Open Question 1). Note also that $T(a,1)=0$ holds regardless (Remark 3.1,
Proposition 4.6(2)), so any such example must have its tangent supported off
$X\times\{1\}\cup\{1\}\times X$.

---

## 7. Remarks

### (a) The second-strip continuation $\Phi^{-1}(b\Phi(a))$ — and a counterexample

The recursion $M(a,b+1)=A(a,M(a,b))$, $M(a,1)=a$ pins down $M(a,n)$ only for
$n\in\mathbb N$. In generator coordinates, a general continuation $N_t$ with the same
integer values satisfies

$$\Phi_t\bigl(N_t(a,b)\bigr)=b\,\Phi_t(a)+p_t(a,b),$$

where the recursion forces $p_t(a,b+1)=p_t(a,b)$ ($p_t(a,\cdot)$ is $1$-periodic) and
$N(a,1)=a$ forces $p_t(a,1)=0$, hence $p_t(a,n)=0$ for all $n\in\mathbb N$ (the second
argument ranges over $b>0$, so $\mathbb N$, not $\mathbb Z$, is the right index set). The
endpoint requirements $N_0(a,b)=ab$, $N_1(a,b)=a^b$ force $p_0\equiv p_1\equiv0$, but they
do **not** force $\dot p:=\partial_tp_t|_{t=0}$ to vanish: $\dot p(a,\cdot)$ is only
constrained to be $1$-periodic and to vanish at positive integers.

Repeating Lemma 2.1 with the extra term gives the general right tangent

$$\boxed{\;\widetilde R(a,b)= b\,v_0(a)-v_0(ab)+\dot p(a,b),\qquad
\dot p(a,\cdot)\ \text{1-periodic},\ \dot p(a,n)=0\ \forall n\in\mathbb N .\;}$$

**Theorem 1 fails.** Step 1 ($b=1$) survives, since $\dot p(a,1)=0$ gives
$\widetilde R(a,1)=0$ (this is Remark 3.1 again: $N_t(a,1)=a$ still holds). Step 2 ($a=1$)
breaks: it now gives $b\,v_0(1)-v_0(b)+\dot p(1,b)=0$, so instead of $v_0(x)=Dx$ we only
get that $v_0$ is linear **plus a $1$-periodic function vanishing at positive integers**.
Then $\widetilde R$ need not vanish.

**An explicit counterexample** (verified to 30 digits in `tests/test_no_go.py`, group 7).
Let $s(x):=\sin(2\pi x)$, let $\epsilon:=1/50$, and set

$$q(t)=3t^2-2t^3,\quad m(t)=\epsilon\,t^2(t-1),\quad n(t)=\epsilon\,t(1-t)^2,$$
$$\Phi_t(x)=(1-q(t))\,x+q(t)\ln x+m(t)\frac{s(x)}{x}+n(t)\,s(x),
\qquad p_t(a,b)=\epsilon\,t(1-t)\,a\,s(b).$$

Then:

* $\Phi$ is a generator family satisfying (G1) and (G3$'$): $\Phi_0=\mathrm{id}$,
  $\Phi_1=\ln$, and $\Phi_t'(x)>0$ for all $t\in[0,1]$, $x>0$ whenever
  $\epsilon<1/(4\pi)$. Indeed, using $1-q=(1-t)^2(1+2t)$, $q=t^2(3-2t)$,
  $|s'|\le2\pi$ and $|(s/x)'|\le4\pi/x$,
  $$\Phi_t'(x)\ \ge\ (1-t)^2\bigl[(1+2t)-2\pi\epsilon t\bigr]
  +\frac{t^2}{x}\bigl[(3-2t)-4\pi\epsilon(1-t)\bigr]\ >\ 0 .$$
  *(Numerically, $\min\Phi_t'=0.17496\ldots$ over the test grid.)*
* $\partial_t\Phi_t|_{t=1}=u_1=\epsilon\,s(x)/x$ and
  $\partial_t\Phi_t|_{t=0}=v_0=\epsilon\,s(x)$ (since $q'(0)=q'(1)=0$, $m'(1)=\epsilon$,
  $m'(0)=0$, $n'(0)=\epsilon$, $n'(1)=0$).
* $p_t(a,\cdot)$ is $1$-periodic, $p_t(a,n)=0$, $p_0=p_1=0$; so $N_t$ has the right
  endpoints and agrees with the hyperoperation recursion at **every** integer height.
* **One family is used for both strips** and the clock is the identity
  ($\lambda=\mu=1$) — so this is not an artefact of allowing $\Psi\neq\Phi$ or of a clock.

Both one-sided tangents then exist and are **equal**:

$$L_{u_1}(a,b)=ab\Bigl[\tfrac{\epsilon s(a)}{a}+\tfrac{\epsilon s(b)}{b}-\tfrac{\epsilon s(ab)}{ab}\Bigr]
=\epsilon\bigl[b\,s(a)+a\,s(b)-s(ab)\bigr],$$
$$\widetilde R(a,b)=b\,\epsilon s(a)-\epsilon s(ab)+\epsilon\,a\,s(b)
=\epsilon\bigl[b\,s(a)+a\,s(b)-s(ab)\bigr]. $$

So the rank curve **is** $C^1$ at $r=2$, with tangent
$T(a,b)=\epsilon[b\,s(a)+a\,s(b)-s(ab)]$, and

$$T(\tfrac12,\tfrac12)=\epsilon\bigl[\tfrac12 s(\tfrac12)+\tfrac12 s(\tfrac12)-s(\tfrac14)\bigr]
=\epsilon[0+0-1]=-\epsilon\neq0 .$$

Consistently with the analysis above, $T(a,1)=T(1,b)=0$ — Steps 1 and 2 survive — and what
fails is Step 3, because $v_0=\epsilon s$ is not of the form $Dx$
($v_0(1/4)=\epsilon\neq0=\tfrac14v_0(1)$).

**What singles out $\Phi^{-1}(b\Phi(a))$.** It is exactly the continuation obeying the
scalar-action / distributive law (checkpoint §31, §33)

$$N_t\bigl(a,\;b+b'\bigr)=A^{\Phi_t}\bigl(N_t(a,b),\,N_t(a,b')\bigr)\qquad(b,b'>0),$$

where $A^{\Phi_t}(y,z)=\Phi_t^{-1}(\Phi_t y+\Phi_t z)$ — the rank-$(2+t)$ form of
$a^{b+c}=a^{b}a^{c}$. In generator coordinates this says precisely that $p_t(a,\cdot)$ is
**additive**; additive $+$ continuous (or measurable, or monotone) forces
$p_t(a,b)=\kappa_t(a)b$, and $p_t(a,1)=0$ then gives $p_t\equiv0$. The counterexample
above breaks this law by a measurable amount: at $t=\tfrac12$, $a=\tfrac74$,
$b=\tfrac12$, $b'=\tfrac34$ the two sides differ by $0.0236\ldots$ (test group 7).

**The wobble is not $\Phi$-convex.** For $t\in(0,1)$ — the only $t$ at which the wobble is
nonzero — the quantity
$\partial_b^2\bigl[b\Phi_t(a)+p_t(a,b)\bigr]=-4\pi^2\epsilon\,t(1-t)\,a\,s(b)$
changes sign inside every period, so $b\mapsto\Phi_t(N_t(a,b))$ is convex on no interval of
length $>1$ (and concave on none either). That is exactly why the counterexample escapes the
Bohr–Mollerup-type selection theorem of `theorems/wobble_selection.md` (Theorem A) — one of
several incomparable real-variable axioms that force $p_t\equiv0$; see §9 Q3.

> Theorem 1 is a theorem about the unique continuation of the hyperoperation recursion
> that satisfies the scalar-action law, together with continuity in $b$. Continuations
> evading it are exactly those that break that law by a $1$-periodic wobble — the classical
> Abel/Schröder non-uniqueness of fractional iteration, appearing one rank earlier than
> usual.

This should be stated up front in any paper: it is the single most attackable hypothesis,
and it is attackable — the counterexample above is explicit and complete.

### (b) Does the argument extend to rank 3?

**Partially — and the part that does extend is the useful part, but its hypotheses are
restrictive.**

*What extends (one-sided).* Under **all** of Corollary 3.6's hypotheses — one shared,
identically-parametrized generator family; $\lambda,\mu\neq0$; differentiability of the
rank curve at $r=2$; and the Cauchy regularity — the rank-2 matching forces $u_1=C\ln$, and
then the left tangent at $r=3$,

$$\partial_tM^{\Phi}_t(a,b)\big|_{t=1^-}=a^{b}\bigl[b\,u_1(a)-u_1(a^{b})\bigr]
=a^{b}\bigl[bC\ln a-C\,b\ln a\bigr]=0,$$

vanishes identically. Hence any $C^1$ continuation of the rank curve past $r=3$ inherits a
zero tangent at $r=3$, and Corollary 5.10 reruns the flow contradiction there using
$H_4\neq H_3$ (${}^{3}2=16\neq8=2^3$). This excludes architectures that use generator
strips only on $[1,3]$.

**Read Remark 3.7 first.** Those hypotheses are *not* satisfied by Construction A in its
raw parameter, where $\partial_tM_t(a,b)|_{t=1^-}=a^b(a^b-ab)=16$ at $(2,3)$; nor by
Construction A with an external $\sin^2$ clock ($\lambda=\mu=0$); nor by the Definition 4.4
rank-parametrization (two separately normalized paths, no shared $u_1$). They *are*
satisfied after absorbing the clock into the family, where $u_1=0$.

*What does not extend (the two-sided, third-strip computation).* The natural right-hand
object is checkpoint §34's

$$T_t(a,h)=f_{t,a}^{\circ h}(1),\qquad f_{t,a}(y)=\Phi_t^{-1}\bigl(y\,\Phi_t(a)\bigr),$$

with $T_0(a,h)=a^{h}$, $T_1(a,h)={}^{h}a$. Three obstructions, in increasing seriousness:

1. **Non-uniqueness of fractional iteration.** $f_{t,a}^{\circ h}$ for $h\notin\mathbb Z$ is
   defined through an Abel function $\alpha_{t,a}$ ($\alpha\circ f=\alpha+1$), unique only
   up to $\alpha\mapsto\alpha+\sigma\circ\alpha$ with $\sigma$ $1$-periodic. Different
   schemes give $T_t$ differing by exactly the periodic-in-$h$ wobble of Remark (a). So
   $\partial_tT_t(a,h)|_{t=0}$ is not determined by the recursion. (The integer values are
   stationary: once $v_0(x)=Dx$ is forced, $\partial_tf_{t,a}|_{t=0}=0$, and by induction
   $\partial_tf_{t,a}^{\circ n}(1)|_{t=0}=0$ for every $n$; so the wobble is the *entire*
   content of the right tangent at non-integer $h$.)
2. **No selection principle.** At rank 2 the wobble was killed by the scalar-action law.
   Its rank-3 analogue would be $T(a,h+h')=M\bigl(T(a,h),T(a,h')\bigr)$. True at $t=0$
   ($a^{h+h'}=a^ha^{h'}$) but **false** at $t=1$: with $a=2$, $h=h'=2$,
   ${}^{4}2=2^{2^{2^{2}}}=65536$ while $M_1({}^{2}2,{}^{2}2)=4^{4}=256$. So the canonical
   continuation that rescued rank 2 has no rank-3 analogue — and Remark (a) shows that
   without such a principle Theorem 1 genuinely fails.
3. **The third strip is not globally defined.** $f_{t,a}$ has a real fixed point only for
   $a\le a_+(t)$ (checkpoint §37, $a_+\to e^{1/e}$), and its multiplier crosses $-1$ at
   $a_-(t)$ (§39, $a_-\to e^{-e}$) with period doubling below. No single Abel function is
   available uniformly in $a$.

Conclusion: the two-sided rank-3 analogue of Theorem 1 is **open**, and in the light of
Remark (a)'s counterexample we now expect it to be *false* without an extra selection
axiom, since the periodic freedom in (1) is not constrained by (2). What survives — and
suffices for the no-go — is the one-sided Corollary 3.6, with its restrictive hypotheses.

### (c) The smooth rank clock of §28 is forced, not optional

For Construction A, $\Phi_q(x)=(1-q)x+q\ln x$ gives $\partial_q\Phi_q(x)=\ln x-x$ for every
$q$, so $u_1=v_0=\ln x-x$ and

$$\boxed{\;L(a,b)=ab\,(ab-a-b),\qquad R(a,b)=(b-1)\ln a-\ln b .\;}$$

Consistency check: $L$ vanishes **exactly** on the invariant locus $(a-1)(b-1)=1$, i.e.
$a+b=ab$, of checkpoint §22, and $R$ vanishes **exactly** on the second-strip locus
$a^{b}=ab$ identified in review §2. Both are verified numerically.

Now suppose $\lambda L=\mu R$ with $(\lambda,\mu)\neq(0,0)$. If $\lambda\neq0$ then
$L=(\mu/\lambda)R$; evaluate at $(a,b)=(3,\tfrac32)$, which lies on $(a-1)(b-1)=1$: $L=0$
while $R=\tfrac12\ln3-\ln\tfrac32=0.143841\ldots\neq0$, forcing $\mu=0$, hence
$L\equiv0$ — false, since $L(2,3)=6$. So $\lambda=0$; then $\mu R\equiv0$ forces $\mu=0$.
Therefore:

> For Construction A, **any** rank clock making the rank curve differentiable at $r=2$ must
> satisfy $\theta_1'(1^-)=\theta_2'(0^+)=0$.

The $\sin^2$ clock $q(t)=\sin^2(\pi t/2)$ of checkpoint §28 is *a* clock with this property;
so is any smoothstep or regularized-beta clock. What is forced is the vanishing of the
endpoint derivatives, not the particular function. And the clock that repairs the §26 kink
is exactly the clock that makes the tangent vanish — i.e. exactly the clock that puts the
construction in conflict with Theorem 2. **The smoothness repair and the no-go are the same
fact seen twice.**

### (d) Numerical illustration

From `tests/test_no_go.py` (mpmath, `mp.dps = 80`; finite differences at step $h=10^{-30}$,
agreeing with the closed forms to $>20$ digits). **7/7 test groups pass.**

*One-sided rank derivatives of Construction A in the raw $q$ clock.*

| $a$ | $b$ | $L=\partial_qA_q\big|_{q\to1^-}$ | $R=\partial_qM_q\big|_{q\to0^+}$ | $L-R$ |
|---|---|---|---|---|
| $2$ | $3$ | $6$ | $0.2876820724517809$ | $5.712317928$ |
| $3/2$ | $5$ | $7.5$ | $0.01242251999855715$ | $7.487577480$ |
| $1/2$ | $7/3$ | $-1.944444444444444$ | $-1.771494101133797$ | $-0.1729503433$ |
| $4$ | $1/3$ | $-4$ | $0.1744160479215159$ | $-4.174416048$ |
| $5$ | $5$ | $375$ | $4.828313737302301$ | $370.1716863$ |

Generically unequal: the kink of checkpoint §26, quantified. (By Remark 3.2 this curve is
therefore *not* differentiable at $r=2$, so Theorem 1 does not apply to it.)

*The $\sin^2$ clock kills both.* With $q(t)=\sin^2(\pi t/2)$ and $(a,b)=(2,3)$:

| step $h$ | left DQ | right DQ |
|---|---|---|
| $10^{-6}$ | $1.4804406601421\times10^{-5}$ | $7.0982706209703\times10^{-7}$ |
| $10^{-8}$ | $1.4804406601634\times10^{-7}$ | $7.0982706209615\times10^{-9}$ |
| $10^{-10}$ | $1.4804406601634\times10^{-9}$ | $7.0982706209615\times10^{-11}$ |
| $10^{-12}$ | $1.4804406601634\times10^{-11}$ | $7.0982706209615\times10^{-13}$ |

Decaying linearly in $h$, matching the predicted $L\pi^2h/4$ and $R\pi^2h/4$ (since
$q(1-h)=1-(\pi h/2)^2+O(h^4)$, $q(h)=(\pi h/2)^2+O(h^4)$) to $8$ digits. Both one-sided
tangents vanish, as Theorem 1 requires.

*Remark (a)'s counterexample (test group 7).* Single generator family, identity clock,
$\epsilon=1/50$; $\min_{t,x}\Phi_t'=0.17496\ldots>0$; the scalar-action law is violated by
$0.0236\ldots$; and both one-sided tangents agree to $30$ digits with
$T(a,b)=\epsilon[b\,s(a)+a\,s(b)-s(ab)]$:

| $a$ | $b$ | left tangent $(r=2^-)$ | right tangent $(r=2^+)$ | $T$ |
|---|---|---|---|---|
| $1/2$ | $1/2$ | $-0.02$ | $-0.02$ | $-\epsilon$ |
| $3/10$ | $7/10$ | $-0.0117632110922113938$ | $-0.0117632110922113938$ | $-0.01176321109$ |
| $3/2$ | $5/2$ | $0.02$ | $0.02$ | $+\epsilon$ |
| $1/4$ | $3$ | $0.08$ | $0.08$ | $0.08$ |
| $4/5$ | $9/5$ | $-0.0568174299010415449$ | $-0.0568174299010415449$ | $-0.05681742990$ |

The curve is $C^1$ at $r=2$ and its tangent is nonzero. Theorem 1 is false without the
scalar-action axiom.

*Independence of the generator family.* The Lemma 2.1 formulas were also verified against
$\Psi_t(x)=(1-t)x+t\ln x+t(1-t)x^{2}$, whose $t$-derivatives $u_1(x)=\ln x-x-x^{2}$ and
$v_0(x)=\ln x-x+x^{2}$ are not in $\operatorname{span}\{x,\ln x\}$; finite differences
reproduce $L_{u_1}$, $R_{v_0}$ to $>20$ digits ($L(2,3)=144$,
$R(2,3)=-23.7123179275482191$).

*Gauge invariance.* With $\rho(t)=1+t(1-t)(2+t)$ ($\rho(0)=\rho(1)=1$, $\rho'(0)=2$,
$\rho'(1)=-3$), the family $\rho(t)\Phi_t$ has different $u_1,v_0$ yet identical
$A_q,M_q,L,R$ — Lemma 2.4.

*Example 1.7.* $u\equiv1$, $v$ as described: $L_u=R_v=ab$ on $[1.9,3.1]^2$, while
$L_u(2,1)=2\neq0=R_v(2,1)$.

---

## 8. Summary of what is proved, and under what hypotheses

| Statement | Hypotheses used |
|---|---|
| Tangent formulas $L_u$, $R_v$ (Lemma 2.1) | junction paths; (G2); (G3) *locally uniform* $r$-differentiability; existence of the one-sided strip derivatives. Implied by (G3$'$) + regular clock (Cor. 2.2). |
| **Theorem 1**: tangent at $r=2$ is zero | (T) **and** pointwise differentiability of the rank curve at $r=2$. **No** regularity for the Cauchy step; no clock (it is absorbed into the junction paths). |
| Family-plus-clock form (Cor. 3.3) | (G1), (G2), (G3$'$), clock regular at the junction, differentiability at $r=2$. |
| $v=Dx$ (Cor. 3.4) | Theorem 1's hypotheses only — unconditional. |
| $u=C\ln x$ (Cor. 3.4) | additionally one of continuity / measurability / local boundedness / monotonicity / Baire property (free under (G3)). To descend to $u_1,v_0$: $\lambda,\mu\neq0$. |
| Zero left tangent at $r=3$ (Cor. 3.6) | additionally $\Psi=\Phi$ with the *same* parametrization, $\lambda,\mu\neq0$, the Cauchy regularity. **See Remark 3.7: restrictive, and not satisfied by raw-clock or external-clock Construction A.** |
| $T(a,1)\equiv0$ (Remark 3.1, Prop. 4.6(2)) | none — it follows from $M(a,1)=a$ for any generator, family, continuation of the form $\widetilde G^{-1}(b\widetilde G(a))$, and clock. |
| Scale-free stationarity (Prop. 4.6) | a leading-order profile in *some* scale on each side, plus finite $\lambda',\mu'$. Strictly weaker than a regular clock. |
| **Theorem 2**: no rank flow | (F1)–(F3), Osgood/Lipschitz (F4), $\mathcal O\subseteq H_2+E_w$, and (F5-i) *or* (F5-ii). |
| Theorem 1 is **false** without the scalar-action axiom | Remark (a): explicit counterexample, one family, identity clock, $C^1$ at $r=2$, tangent $-\epsilon$ at $(1/2,1/2)$. |

**In one sentence** (stated correctly this time):

> *For any generator-strip architecture whose junction paths admit a leading-order profile
> at $r=2$, **if** the rank curve is differentiable at $r=2$ then its tangent there is zero;
> a flow orbit is differentiable everywhere and (under an Osgood condition) stationary only
> at equilibria; multiplication is not an equilibrium because
> $\mathcal S_1(H_2)=H_3\neq H_2$; hence no such architecture is a rank-flow orbit.*

The conditional is essential: Construction A in its raw parameter is a jointly-$C^1$ family
with a $C^1$ clock and is **not** stationary at $r=2$ — it is not differentiable there at
all (Remark 3.2). Repairing the kink with a smooth clock is exactly what forces the tangent
to vanish, which is exactly what creates the conflict with the flow.

Theorem 2 says nothing about whether rank flows exist on other spaces of operations. It
says only which architecture cannot realize one.

---

## 9. Open questions

1. **The scale-free gap.** Proposition 4.6 covers every junction path admitting a
   leading-order profile in some scale. Can one construct a generator-strip rank curve,
   differentiable at $r=2$ with **nonzero** tangent, whose junction paths admit no such
   profile (Remark 4.7)? Any such example must have $T\equiv0$ on
   $X\times\{1\}\cup\{1\}\times X$ (Remark 3.1) and must match second-order data on one
   strip against first-order data on the other. We suspect none exists; we cannot prove it.
2. **(F4).** Is there a structural reason — from the algebra of hyperoperations rather than
   from analysis — why a rank flow's generator field must satisfy an Osgood condition near
   $H_2$? Remark 5.7's $(x^{1/3}+s)^3$ pathology is a counterexample to the *implication* in
   $\mathbb R$; we do not know whether an analogue is realizable by a rank flow on
   $H_2+E_w$. Settling that would either remove (F4) or produce a genuinely surprising flow.
3. **A weaker selection axiom than the scalar-action law.** Remark (a)'s counterexample
   kills Theorem 1 for arbitrary continuations, and the full law
   $N(a,b+b')=A(N(a,b),N(a,b'))$ restores it. Is there a strictly weaker, more primitive
   axiom that also rules out the $1$-periodic wobble — e.g. monotonicity of $b\mapsto
   N_t(a,b)$ for all $t$ (checkpoint Q07), analyticity in $b$, or a growth condition? This
   is now the most valuable question in the file, because it decides how fragile the whole
   result is.

   *Lead note (2026-08-25; superseded and corrected the same day — see
   `theorems/wobble_selection.md`, card a884b3a7, for full proofs, sharp constants and
   numerics).* The three real-variable candidates named above fail, but a fourth
   real-variable candidate — **convexity** — succeeds. In detail:

   * *Monotonicity, real-analyticity and real growth conditions all fail.* The
     counterexample of Remark (a) is already **monotone** in $b$ at every $a$ satisfying
     $\Phi_t(a)>2\pi\epsilon\,t(1-t)\,a$, since
     $\partial_b[b\Phi_t(a)+p_t(a,b)]\ge\Phi_t(a)-2\pi\epsilon\,t(1-t)\,a$. The
     weaker qualifier "$\Phi_t(a)>0$" is **not** enough: at $t=q=\tfrac12$,
     $\epsilon=\tfrac1{50}$, $a=0.5728$ one has $\Phi_t(a)>0$ but
     $\min_b\partial_bF=-0.0102$ (Construction A) resp. $-0.0094$ (Remark (a)'s perturbed
     generator). Note also that $\Phi_t$ vanishes at the moving identity $e_t$ (checkpoint
     §29), where $b\mapsto N_t(a,b)$ is monotone for **no** continuation at all, and is
     *decreasing* below $e_t$; monotonicity is therefore an axiom that can only ever be
     imposed off the zero set of $\Phi_t$. The counterexample is also **real-analytic** in
     $b$ and **bounded** in $b$ — the latter vacuously, since a continuous $1$-periodic
     $p_t(a,\cdot)$ is automatically bounded.
   * *Convexity succeeds* (`wobble_selection.md` Theorem A, a Bohr–Mollerup analogue, as
     checkpoint §66 anticipates). If $b\mapsto\Phi_t(N_t(a,b))$ is convex — or concave — on
     **any** interval of length $>1$, then $p_t(a,\cdot)\equiv0$: $p_t(a,\cdot)$ is then a
     convex $1$-periodic function, hence constant, hence $0$ by $p_t(a,1)=0$. No sign
     condition on $\Phi_t(a)$, no continuity, no measurability and no growth hypothesis are
     needed. The scalar-action continuation is $\Phi_t$-**affine**, so convexity is a
     strictly weaker demand that still pins it down — exactly as log-convexity pins down
     $\Gamma$. The length bound is sharp: $\epsilon(\cos^{2K}(\pi b)-1)$ is a nonzero
     real-analytic wobble convex on an interval of length $1-O(K^{-1/2})$, and
     $\epsilon(\{b\}^2-\{b\})$ is convex on a closed interval of length exactly $1$. Length
     exactly $1$ **suffices when** $\Phi_t\circ N_t(a,\cdot)$ is differentiable at an
     endpoint of that interval (necessity is not claimed).
     Convexity of $N_t(a,\cdot)$ *without* $\Phi_t$ does **not** suffice.
   * *The Kneser-type condition also succeeds, and more cheaply than stated.* Requiring
     $p_t(a,\cdot)$ to extend to a $1$-periodic entire function bounded on the strip
     $\{0\le\operatorname{Re}b\le1\}$ forces $p_t\equiv0$ by Liouville. The claim that a
     one-sided half-plane condition does not work was **wrong**: $e^{2\pi ib}$ is not
     real-valued on $\mathbb R$ and so is not an admissible wobble, and for real wobbles
     Schwarz reflection turns a bound on one half-strip into a bound on the whole strip.
     The sharp form is a growth condition:
     $\liminf_{y\to-\infty}e^{-2\pi|y|}\sup_{0\le x\le1}|p_t(a,x+iy)|=0$
     suffices, the constant $2\pi$ is attained by $\sin(2\pi b)$, and at the threshold
     the only surviving wobbles are the first harmonics — i.e. Remark (a)'s example is
     extremal.
   * *Other axioms settled there.* Second-strip locus preservation alone does **not**
     suffice, but locus preservation together with real-analyticity in $a$ does (the locus
     $a^{b-1}=b$ forces, via periodicity, zeros accumulating at $a=1$). And only the
     **diagonal** $b'=b$ of the scalar-action law is needed:
     $N_t(a,2b)=A_t(N_t(a,b),N_t(a,b))$ plus boundedness already gives $p_t\equiv0$.

   The wobble is precisely the classical non-uniqueness of Abel functions of a translation.
   The Kneser normalization the checkpoint invokes for tetration in §97/§99 is therefore
   **not** needed at rank $2+t$ — convexity does the job there — and becomes genuinely
   necessary only at rank $3+t$, where the freedom reappears as full Abel non-uniqueness and
   no exponent law is available to select (`wobble_selection.md` §6).

4. **Rank 3, two-sided.** Formulate and settle the analogue of Theorem 1 at $r=3$. This
   needs a canonical fractional-iteration scheme for $f_{t,a}$ or a replacement for the
   scalar-action law. Checkpoint §34 and the bifurcation analysis of §37–39 are the inputs.
   In the light of Remark (a) we now expect the two-sided statement to be **false** without
   an extra axiom.
5. **Higher-order matching.** Theorem 1 forces the first derivative to vanish. Does $C^2$
   matching force the second derivative to vanish too (checkpoint Q03)? If every derivative
   is forced, a generator-strip rank curve would be $C^\infty$ but never real-analytic in
   $r$ at integer ranks — a sharper and more quotable statement.
6. **Non-associative first strips.** Theorem 1 uses the conjugated-addition form only
   through Lemma 2.1's algebra, but Lemma 4.1's uniqueness (used in §4 and §6) uses
   associativity. Does an analogous no-go hold for Bennett-type commutative hyperoperations
   (checkpoint §85)?
7. **Relation to the characterization conjecture** (review §2): if locus-preservation plus
   analyticity forces $\Phi_t\in\operatorname{span}\{x,\ln x\}$, then Theorem 1 and the
   characterization together say "there is essentially one conjugacy interpolation
   preserving $2[r]2=4$, and it — like everything in its class — cannot be a rank flow."
   That pairing is the paper.
