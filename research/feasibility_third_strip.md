# Feasibility: the third strip — fractional iteration of $f_{q,a}$, selection in the Koenigs coordinate, and the low-base phase

Card 79bbdf22. Tags: **PROVED** (proof in hand or a one-line reduction to a cited theorem),
**PARTIAL** (proof modulo a stated gap), **OPEN**, **NUMERICAL** (≥25 digits, no proof).
Notation. $q\in(0,1)$, $\alpha_q=(1-q)/q$, $\Phi_q(x)=(1-q)x+q\ln x$, $M_q(a,b)=
\Phi_q^{-1}(b\Phi_q(a))$, $f_{q,a}(y)=M_q(a,y)=\Phi_q^{-1}(y\Phi_q(a))$ (so $f_{q,a}(1)=a$).
Third strip: $T_q(a,h)$ with $T(h+1)=f_{q,a}(T(h))$, $T(0)=1$, hence $T(1)=a$. Endpoints:
$q\to0$: $f(y)=ay$, $T(h)=a^h$; $q\to1$: $f(y)=a^y$, $T(h)={}^h a$.

---

## 1. The regime map

### 1.1 Exact statements

**Fact 1.1 (multiplier, PROVED — paper Prop. `prop:multiplier`).** At a fixed point $L$,
$\lambda=f_{q,a}'(L)=\Phi_q(a)/\Phi_q'(L)=\Phi_q(L)/(L\Phi_q'(L))
=\bigl((1-q)L+q\ln L\bigr)/\bigl((1-q)L+q\bigr)$.

**Proposition 1.2 (sign of $\lambda$; PROVED, new, 2 lines).** $\Phi_q'>0$ on
$\mathbb R_{>0}$, so $\operatorname{sign}\lambda=\operatorname{sign}\Phi_q(a)$. The neutral
element $e_q=W(\alpha_q)/\alpha_q$ is the unique zero of $\Phi_q$. Hence
$$\lambda>0\iff a>e_q,\qquad \lambda=0\iff a=e_q,\qquad \lambda<0\iff a<e_q .$$
At $a=e_q$, $\Phi_q(a)=0$ and $f_{q,e_q}\equiv\Phi_q^{-1}(0)=e_q$ is the **constant** map:
the third strip degenerates ($T(h)=e_q$ for all $h>0$, a jump at $h=0$). *(Proof: $\alpha_q e_q=W(\alpha_q)$ gives $\ln e_q=-\alpha_q e_q$, so $\Phi_q(e_q)=0$.)*

**Proposition 1.3 ($\lambda$ is strictly increasing in $a$; PROVED, new).** On the
principal branch, $a\mapsto\lambda$ is a strictly increasing bijection
$(0,a_+(q))\to(-\infty,1)$.

*Proof.* (i) $C_q'=\alpha_q+1/a>0$, $L\mapsto\ln L/L$ is strictly increasing on $(0,e)$,
and the principal branch is $L=e^{-W(-C_q(a))}\in(0,e)$; so $a\mapsto L$ is strictly
increasing onto $(0,e)$. (ii) With $\beta=1-q$ and $g(L)=(\beta L+q\ln L)/(\beta L+q)$,
$g'(L)=q\bigl(2\beta+q/L-\beta\ln L\bigr)/(\beta L+q)^2$; the bracket is strictly decreasing
with value $\beta+q/e>0$ at $L=e$, so $g'>0$ on $(0,e]$. (iii) $g(L)\to-\infty$ as
$L\to0^+$, $g(e)=1$. $\square$

**Corollary 1.4 (the four regimes; PROVED).** With $a_-(q)<e_q<1<a_+(q)$ (paper Thms.
`thm:aminus`, `thm:aplus`):

| regime | $a$ | $\lambda$ | dynamics of $f_{q,a}$ near $L$ |
|---|---|---|---|
| (A) | $e_q<a<a_+(q)$ | $0<\lambda<1$ | attracting, orientation **preserving** |
| deg. | $a=e_q$ | $\lambda=0$ | $f$ constant $\equiv e_q$ (superattracting/degenerate) |
| (B) | $a_-(q)<a<e_q$ | $-1<\lambda<0$ | attracting, orientation **reversing** |
| (C) | $a<a_-(q)$ | $\lambda<-1$ | repelling fixed point, attracting $2$-cycle |
| — | $a=a_+(q)$ | $\lambda=1$ | parabolic (saddle-node), $L=e$ |

Closed forms: $L=1\iff a=1$, and there $\lambda=1-q$ exactly ($\Phi_q(1)=1-q$,
$\Phi_q'(1)=1$), so the diagonal $a=1$ sweeps all of $\lambda\in(0,1)$ as $q$ runs over
$(0,1)$ — a convenient one-parameter test family.

### 1.2 Numerics (mpmath, 30 dps; `tests/test_third_strip.py`)

$\lambda$ verified strictly increasing on a 1499-point grid across $(a_-(q),a_+(q))$ for
each $q$, with $\lambda(a_\pm)=\pm1$ and $\lambda(e_q)=0$ to $10^{-30}$. Sample ($q=0.5$):
$a=0.286\Rightarrow\lambda=-0.2903$; $0.7836\Rightarrow0.2256$; $1\Rightarrow0.5$.

---

## 2. Regime (A), $0<\lambda<1$: the Koenigs third strip and its selection theorem

### 2.1 Existence and the definition of $T_q$

**Theorem 2.1 (Koenigs; PROVED, classical).** For $f$ holomorphic near a fixed point $L$
with $0<|\lambda|<1$, $\lambda=f'(L)$, there is a unique $\psi$ with $\psi(L)=0$,
$\psi'(L)=1$, $\psi\circ f=\lambda\psi$; it is injective near $L$ and extends to the basin by
$\psi=\lambda^{-n}\psi\circ f^{\circ n}$. *Refs.* Koenigs 1884; Milnor §8 (cited in
`bifurcation.tex`); Kuczma–Choczewski–Ger ch. 8–9. $f_{q,a}$ is real-analytic on
$\mathbb R_{>0}$ and extends holomorphically, so 2.1 applies.

**Lemma 2.2 ($1$ lies in the immediate basin; PROVED, new — this is what legitimises
$T_q(a,h)=\psi^{-1}(\lambda^h\psi(1))$ with no orbit correction).** Let $e_q<a<a_+(q)$, so
$\Phi_q(a)>0$ and $f=f_{q,a}$ is increasing on $\mathbb R_{>0}$. (i) If $a>1$: two real
fixed points, $L\in(1,e)$ attracting and $L_2=e^{-W_{-1}(-C_q(a))}>e$ repelling; $f$
increasing gives immediate basin $(0,L_2)\ni1$. (ii) If $e_q<a<1$: $C_q(a)<0$, a unique
fixed point $L\in(0,1)$, and $\Phi_q^{-1}(s)\sim s/(1-q)$ with $\Phi_q(a)<1-q$ gives
$f(y)<y$ for large $y$; monotonicity makes the basin all of $\mathbb R_{>0}\ni1$. $\square$

Consequently, with $\psi$ the Koenigs function of $f_{q,a}$ at $L$ (injective on the
immediate basin $J$, an interval on which $f$ is an increasing self-map):
$$\boxed{\;T_q(a,h):=\psi^{-1}\bigl(\lambda^{h}\psi(1)\bigr)\;}$$

**Proposition 2.3 (PROVED).** $T_q(a,\cdot)$ satisfies $T(h+1)=f_{q,a}(T(h))$, $T(0)=1$,
$T(1)=a$, is real-analytic and strictly monotone in $h$ (increasing iff $a>1$), takes values
in $J$, and $T(h)\to L$ as $h\to+\infty$. *Proof:* $\psi(T(h+1))=\lambda\psi(T(h))=\psi(f(T(h)))$ and $\psi$ is injective on $J$;
$T(0)=1$; $T(1)=\psi^{-1}(\psi(f(1)))=a$. $\psi'\neq0$ on $J$ ($f$ is a local diffeo there),
so $\psi^{-1}$ is analytic, and $\lambda^h$ is analytic since $\lambda>0$. $\square$

### 2.2 The selection theorem

Write $\alpha:=\ln|\psi|/\ln\lambda$, the **Koenigs (principal) Abel function**:
$\alpha\circ f=\alpha+1$. It is canonically attached to $f$, determined up to an additive
constant by Thm. 2.1. *This is exactly what Remark E of `wobble_selection.md` declares
impossible ("the analogous coordinate is now the Abel function itself, so $\chi$-convexity
is circular"): in the attracting non-parabolic regime the Abel function is **not** a free
choice — the local dynamics hands it to us, as the first strip hands us $\Phi$.*

**Theorem 2.4 (Koenigs–Bohr–Mollerup; PROVED, new).** Fix $q\in(0,1)$ and
$e_q<a<a_+(q)$; let $J$ be the immediate basin, $\psi$ the Koenigs function. Let
$T:\mathbb R\to J\setminus\{L\}$ be **any** continuous solution of $T(h+1)=f_{q,a}(T(h))$
with $T(0)=1$, and put
$$u(h):=\ln\bigl|\psi(T(h))\bigr| \qquad(\text{the \emph{Koenigs coordinate} of }T).$$
1. *(Structure.)* $u(h+1)=u(h)+\ln\lambda$; equivalently $u(h)=h\ln\lambda+\ln|\psi(1)|+p(h)$
 with $p$ $1$-periodic, $p(0)=0$ — and conversely every such $p$ (keeping
 $\lambda^h\psi(1)e^{p(h)}$ in $\psi(J)$) gives a solution.
2. *(Selection.)* If $u$ is convex **or** concave on an interval of length $>1$, then
 $p\equiv0$ and $T=T_q(a,\cdot)$; likewise if $u$ is convex or concave on a closed $[c,c+1]$
 and differentiable at one endpoint.
3. *(Equivalences.)* $p\equiv0\iff u$ affine $\iff u$ convex on $(0,\infty)$ $\iff u$
 concave on $(0,\infty)$ $\iff u$ convex on some interval of length $>1$.

*Proof.* (1) $w:=\psi\circ T$ satisfies $w(h+1)=\lambda w(h)$; $w$ is continuous and
nonvanishing ($T$ avoids $L$), hence of constant sign, so $w(h)\lambda^{-h}$ is $1$-periodic;
take $\ln|\cdot|$. (2)–(4) $p=u-(\ln\lambda)\,\mathrm{id}-\ln|\psi(1)|$ is convex/concave and
$1$-periodic — **literally the hypothesis of Theorem A of `wobble_selection.md`** with
$\Phi(a)$ replaced by $\ln\lambda$ — so Lemma 1.1 and its unit-length refinement apply
unchanged and $p(0)=0$ kills the constant. $\square$

**Selection form (for the paper).**
> *For $e_q<a<a_+(q)$ the regular (Koenigs) iterate $T_q(a,\cdot)$ is the unique solution of
> $T(h+1)=M_q(a,T(h))$, $T(0)=1$, whose Koenigs coordinate $h\mapsto\ln|\psi(T(h))|$ is
> convex — equivalently concave, equivalently affine — on some interval of length $>1$.*

Coordinate-free: *the Koenigs Abel function is the unique one (up to a constant) with
$\beta\circ\alpha^{-1}$ convex on an interval of length $>1$* — since
$\beta\circ\alpha^{-1}=\mathrm{id}+\sigma$, $\sigma$ $1$-periodic (Remark E.1). Note
$f_{q,a}^{-1}(z)=\Phi_q(z)/\Phi_q(a)$ in closed form, so no numerical inversion is needed
(`scratch/strip3.py`).

**Honest calibration.** Given Lemma 1.1 the proof is three lines; the content is that at
rank $3$, **in the attracting regime**, a canonical coordinate exists in which the canonical
solution is affine. Remark E's dichotomy ("convexity is a good selector precisely when the
canonical solution is affine in the available coordinate … at rank $2$ and not at rank $3$")
should be **amended**: it holds at rank $3$ too whenever $f_{q,a}$ has an attracting
non-parabolic fixed point whose basin contains $1$ — all of $a_-(q)<a<a_+(q)$, and at $q=1$
all of Euler's interval. What genuinely fails is the *Kneser* regime $a>a_+(q)$: no real
fixed point, no Koenigs coordinate.

### 2.3 What the RAW coordinate selects instead (the Hooshmand analogue)

Let $T_{\mathrm{lin}}$ be the "$\mathrm{uxp}$ analogue": $T_{\mathrm{lin}}(h)=1+h(a-1)$ on
$[0,1]$, extended by the recursion (downwards by $f^{-1}(z)=\Phi_q(z)/\Phi_q(a)$). $\Phi_q$
is concave increasing, so $f_{q,a}$ is convex increasing and convexity propagates upward.

**NUMERICAL (25 dps, `tests/test_third_strip.py`).**

| $(q,a)$ | $T_{\mathrm{reg}}''$, $h>0$ | $T_{\mathrm{lin}}''$ on $(n,n+1)$ | kink $T_{\mathrm{lin}}'(n^+)-T_{\mathrm{lin}}'(n^-)$, $n=1,2,3$ |
|---|---|---|---|
| $(0.5,0.8)$ | $>0$ convex | $\ge0$ | $+0.149,+0.037,+0.009$ |
| $(0.25,0.9)$ | $>0$ | $\ge0$ | $+0.037,+0.023,+0.014$ |
| $(0.5,1.15)$ | $<0$ concave | $>0$ | $-0.047,-0.033,-0.025$ |

Three readings.
* For $e_q<a<1$ ($T$ decreasing): **both** $T_{\mathrm{reg}}$ and $T_{\mathrm{lin}}$ are
 convex on $[0,\infty)$ — so **plain convexity in $h$ does not select**, the rank-$3$
 analogue of Prop. `prop:sharpness`(4). Hooshmand's endpoint condition
 $T'(0^-)\le T'(0^+)$ then picks $T_{\mathrm{lin}}$, which is $C^1$ and not real-analytic:
 the Hooshmand phenomenon survives the deformation.
* For $1<a<a_+(q)$, $T_{\mathrm{reg}}$ is concave while $T_{\mathrm{lin}}$ has $T''>0$
 inside each $(n,n+1)$ and downward kinks, so it is neither convex nor concave: the
 raw-coordinate Hooshmand theorem has **no** analogue there. The deformation splits
 Hooshmand's regime.
* $T_{\mathrm{lin}}$'s Koenigs defect $p$ is $1$-periodic and non-constant
 ($p(0.5)=p(1.5)=p(2.5)=0.0109$ at $(0.5,1.15)$; $0.2229$ at $(0.5,0.8)$), with
 $u_{\mathrm{lin}}$ concave on $(0,1)$ and an upward corner at each integer — the
 "convex on length $\le1$, not on length $>1$" sharpness picture. **Theorem 2.4 and the
 Hooshmand-type theorem are the same Theorem A in two coordinates, selecting two different
 objects.** That is the cleanest thing this project can say about rank $3$.

### 2.4 Endpoints in $q$

* **$q\to1$ (NUMERICAL, $O(1-q)$).** $T_q(a,h)\to$ the regular iterate of $y\mapsto a^y$ at
 its lower attracting fixed point — Szekeres/Koenigs regular tetration for $1<a<e^{1/e}$.
 At $a=1.2,h=0.5$: $T_{\mathrm{reg}}=1.13626248672713$, $T_{q=0.9999}=1.1362508$, difference
 $\approx-0.117(1-q)$; at $a=1.4$, $\approx-0.133(1-q)$. **This is not Kneser's tetration**
 (Kneser's regime is $a>e^{1/e}$, no real fixed point); the two solve different problems.
* **$q\to0$ (NUMERICAL, $O(q)$).** $a_+(q)=1+\frac{q}{e(1-q)}+O(q^2)$ (at $q=10^{-3}$:
 $1.00036787951$ vs $1.00036824769$) and $e_q\to0$, so (A) degenerates to $0<a<1$ — exactly
 the attracting regime of $f_{0,a}(y)=ay$ ($L=0$, $\lambda=a$, $\psi=\mathrm{id}$, $T=a^h$).
 At $a=0.5,h=0.5$: $T_q-a^{1/2}=-0.2043\,q+O(q^2)$ on $q\in[0.005,0.2]$. So $T_q\to a^h$
 **on the shrinking domain where (A) is defined**: the family contains exponentiation only
 for $a<1$. A global $q\to0$ statement would need Kneser-type input for $a>1$. *State this
 up front; it is a real constraint on the paper.*
* **Domain.** For $e_q<a<1$, $T_q(a,\cdot)$ is defined on all of $\mathbb R$
 ($T\to+\infty$ as $h\to-\infty$); for $1<a<a_+(q)$ the backward orbit leaves
 $\mathbb R_{>0}$ in finite time, so the domain is $(h_{\min},\infty)$ — the analogue of
 tetration's singularity at $h=-2$.

---

## 3. Regime (B), $-1<\lambda<0$: mandatory phase

$f_{q,a}$ reverses orientation at $L$, and no real one-dimensional flow has an
orientation-reversing time-one map (checkpoint §43), so no *real* real-analytic $T$ exists
near $L$. Koenigs (Thm. 2.1) still applies (it needs only $0<|\lambda|<1$); what fails is
only the choice of $\lambda^h$. With $\lambda=-\rho$, $0<\rho<1$, take the **minimal-winding
branch** $\lambda^h:=\rho^he^{i\pi h}$ and set $T_q(a,h):=\psi^{-1}(\rho^he^{i\pi h}\psi(1))$.

**NUMERICAL ($q=0.5$, 25 dps; $a_-(0.5)=0.0048731743<a<e_{0.5}=0.56714329$).** For
$a\in\{0.05,0.2,0.4,0.55\}$: $T(1)=a$, $T(2)=f(a)$ to $10^{-24}$ (real at integers);
$T(h)=f^{-1}(T(h+1))$ to $\le1.4\cdot10^{-25}$; and **exactly**
$\arg\psi(T(h))=\pi h$, $|\psi(T(h))|=\rho^{h}|\psi(1)|$ at $h=0.25,0.5,0.75$. Sample:
$a=0.2$, $\lambda=-0.3957$, $L=0.39039$, $T(0.5)=0.365400+0.310724i$,
$T(1.5)=0.386313-0.125002i$. *(Test-file caution: $f$ itself at complex argument goes
through $W(\alpha e^{s/q})$ and loses the branch — verify the recurrence through the exact
inverse $f^{-1}(z)=\Phi_q(z)/\Phi_q(a)$, which is branch-safe near the positive reals.)*

**Identification of the checkpoint's $\cos^2$ (PROVED, one line).** The lifted phase is
$Z(h)=e^{i\pi h}$, a continuous homomorphism $(\mathbb R,+)\to U(1)$ with $Z(1)=-1$
(checkpoint §50–§53, Parts XV–XVI), and
$\bigl|\tfrac{1+Z(h)}{2}\bigr|^2=\tfrac{1+\cos\pi h}{2}=\cos^2(\pi h/2)$ — the 2007
Tetration-Forum shape. So $\cos^2$ and the swap-matrix lift are not heuristics here: they
are the *argument of the Koenigs coordinate*, and "minimal winding" $\pi$ versus
$(2k+1)\pi$ is a genuine selection question.

**Theorem 3.1 (minimal-winding uniqueness; PARTIAL — transplant of the paper's Theorem B).**
Every solution has $\psi(T(h))=\rho^he^{i\pi h}P(h)\psi(1)$ with $P$ $1$-periodic, $P(0)=1$;
the branches $e^{i(2k+1)\pi h}$ are the cases $P=e^{2\pi ikh}$. If $P$ extends to a
$1$-periodic **entire** function bounded on $\mathbb C$ — equivalently
$|P(h)|=o(e^{2\pi|\operatorname{Im}h|})$ in **both** directions — then $P\equiv1$.
*Proof:* $\zeta=e^{2\pi ih}$ makes $P$ a function $Q$ holomorphic on $\mathbb C^{*}$; the
two-sided bound removes both singularities, so $Q$ is constant. **Gap** (same as the paper's
Theorem B): one must show the competitors really are holomorphic in $h$ on the required
region and that $\psi^{-1}$ is single-valued along the spiral $\rho^he^{i\pi h}\psi(1)$
(which converges to $\psi(L)=0$ as $\operatorname{Re}h\to+\infty$, with explicit pullback by
$f^{-1}$). Looks routine; **not done**. A one-sided version kills only the $k>0$ branches.

**Status.** (B) is the most attractive new content: the deformation turns "low-base
tetration is intrinsically complex" into a theorem about a one-parameter family, the phase
read off the Koenigs coordinate rather than posited. Theorem 2.4 has **no** analogue here —
$u=\ln|\psi\circ T|$ is still affine, but convexity of $\ln|\cdot|$ says nothing about the
argument, so real-variable selection is genuinely dead in (B).

---

## 4. Regime (C), $a<a_-(q)$: the $2$-cycle — half a page, honest

Below $a_-(q)$, $L$ is repelling ($\lambda<-1$) and a stable $2$-cycle $\{p,r\}$ appears
(paper Rem. `prop:period-doubling`; $p\Phi_q(p)=r\Phi_q(r)$). **NUMERICAL** at $q=0.5$
($a_-=0.0048731743$): $a=0.9a_-\Rightarrow\{0.3100984,0.1586672\}$,
$\lambda_2=f'(p)f'(r)=0.95394$; $a=0.5a_-\Rightarrow0.73668$; $a=0.2a_-\Rightarrow0.49834$.
So $f^{\circ2}$ has an attracting fixed point at $p$ with $0<\lambda_2<1$ and Thm. 2.1 gives
a Koenigs $\psi_2$ for $f^{\circ2}$: the **even**-height strip $T(h+2)=f^{\circ2}(T(h))$ is
canonical. Missing is the half-step joining the branches at $p$ and $r$ — an $\mathbb R$-action
interpolating a *swap*. The swap-matrix lift (checkpoint §50–§53, $Z(h)=e^{i\pi h}$,
$Z(1)=-1$) is the obvious device, the same phase as in (B) but attached to the cycle.
**Assessment: a remark, not a theorem.** Provable: canonicity of the even strip,
$\lambda_2$ in closed form, non-existence of a real continuous $T$. Not provable here: a
canonical odd half-step; checkpoint Candidate 7 already calls the swap-matrix derivation "a
formal object", and that judgement stands.

---

## 5. (D) Rank-$3$ stationarity (`no_go.md` Open Q4)

Rank convention $r=2+q\mapsto M_q$, $r=3+q\mapsto T_q$; both give $a^b$ at $r=3$.
**Left tangent (PROVED** — `no_go.md` Cor. 3.6 tangent formula with
$u_1(x)=\partial_t\Phi_t(x)|_{t=1}=\ln x-x$**)**:
$\partial_qM_q(a,b)|_{q=1^-}=a^{b}[b\,u_1(a)-u_1(a^{b})]=a^{b}(a^{b}-ab)$, verified
numerically to $9$ digits at five $(a,b)$. Cor. 3.6's *vanishing* conclusion needs its
hypothesis (iv) $u_1=C\ln$, which Construction A does **not** satisfy — no conflict, and the
left tangent is non-zero off the locus $a^b=ab$. **Right tangent (NUMERICAL,** Richardson in
$q\in\{4,2,1\}\times10^{-3}$**)**:

| $(a,b)$ | $(0.5,0.5)$ | $(0.5,1.5)$ | $(0.8,0.5)$ | $(0.9,2.5)$ | $(0.3,0.7)$ |
|---|---|---|---|---|---|
| left $\partial_qM_q|_{q=1}$ | $+0.3232233$ | $-0.1401650$ | $+0.4422291$ | $-1.1384853$ | $+0.0949328$ |
| right $\partial_qT_q|_{q=0}$ | $-0.203018$ | $+0.448079$ | $-0.038040$ | $+0.213300$ | $-0.425330$ |

**Answer to Open Q4: no.** Both one-sided rank-derivatives exist and are finite but differ,
with *opposite signs* at all five points: the rank curve $r\mapsto H_r(a,b)$ has a **kink at
$r=3$**, exactly as at $r=2$. The Cor. 3.6 mechanism ($\Psi=\Phi$, $\lambda,\mu\neq0$) does
not apply because hypothesis (iv) fails for Construction A. A clean negative result, one
short subsection.

---

## 6. Literature, novelty, Lean

**Verified this session.** Szekeres, *Regular iteration of real and complex functions*,
**Acta Math. 100** (1958), 203–258, doi:10.1007/BF02559539 (the card's "Acta Sci. Math." is
wrong). Koenigs, Ann. Sci. ÉNS (3) **1** (1884), suppl. 3–41. Kuczma–Choczewski–Ger,
*Iterative Functional Equations*, EMA 32, CUP 1990 (ch. 8 Schröder, ch. 9 Abel). Kneser 1950,
Kouznetsov 2009, Paulsen–Cowgill 2017, Trappmann–Kouznetsov 2011 and Hooshmand 2006 were
verified in `wobble_selection.md` §6 (E.3) and are in `refs.bib`.
**Missing from `refs.bib`: `szekeres1958`, `koenigs1884`, `kcg1990`, `kuczma1965`.**

**PRIOR-ART HIT — must be disclosed.** M. Kuczma, *On convex solutions of Abel's functional
equation*, Bull. Acad. Polon. Sci. (1965); also Kuczma 1968 pp. 163–174 and KCG 1990
pp. 67, 69–74, 93. Classical statement: *for $f$ on $(0,r)$ with $f(x)<x$ (suitable
regularity), $F(f(x))=F(x)+1$ has a convex solution $F:(0,r)\to\mathbb R$, unique up to an
additive constant.* Transported here (shift $L$ to $0$, one side) this is a **raw-coordinate**
selection theorem. It is consistent with §2.3: numerically $T_{\mathrm{reg}}$ is convex on
its *whole* domain ($h\in[-6,10]$, $a<1$), so $\alpha_{\mathrm{reg}}$ is the convex Abel
function, whereas $T_{\mathrm{lin}}$ is convex on $[0,\infty)$ but **not** on $(-1,0)$
($T''_{\mathrm{lin}}(-0.7)=-0.078$ at $(0.5,0.8)$) — which is why they do not conflict.
**Positioning:** Theorem 2.4 stands to Kuczma 1965 exactly as Theorem A stands to Krull —
same conclusion, but from convexity on **one bounded interval of length $>1$** in a
*canonical linearizing* coordinate instead of the whole half-basin. A genuine but modest
sharpening; say so explicitly. *(Kuczma's exact hypotheses: **to verify at source**.)*

**Honest novelty.** *New:* the $q$-family $T_q(a,h)$ interpolating $a^h$ and Szekeres
regular tetration with the curves $a_\pm(q)$ organizing it; Prop. 1.3 and the four-regime
$(q,a)$ phase diagram; the (A)/(B) dichotomy — Thm. 2.4 holds throughout (A) and provably
has no analogue in (B), where $\arg\psi(T(h))=\pi h$ makes the phase and the checkpoint's
$\cos^2$ is a one-line consequence (**the best item**); the rank-$3$ kink (§5).
*Sharpening only:* Theorem 2.4. *Not new:* anything about $q=1$ alone.

**Lean.** Koenigs/Schröder existence is **not** in Mathlib (no local linearization of germs).
A *real* Koenigs theorem on an interval via the uniform limit $\lambda^{-n}(f^{\circ n}(y)-L)$
with a telescoping estimate is a plausible 400–800-line development (no complex analysis
needed). Theorem 2.4 *given* $\psi$ is then ~30 lines and reuses
`Hyperops.periodic_convexOn_const` verbatim. **Recommendation: formalize Theorem 2.4
conditionally on a `Koenigs` hypothesis bundle, not the existence theorem.**

---

## 7. Verdict

### GO — as a *narrower* paper than the card imagines.

**GO** for: the $q$-family of regular iterates on regime (A), the phase diagram, the
Koenigs-convexity selection theorem (positioned against Kuczma 1965), the (A)/(B) dichotomy
with the $\cos^2$ identification, and the rank-$3$ kink — a coherent 30–35 pp. paper with
three theorems and a genuinely new object. **NO-GO** for a canonical third strip on all of
$(q,a)$: regime (C) has no canonical odd half-step and $a>a_+(q)$ (Kneser) is untouched.
Title and frame the paper around the *attracting* regime.

**Outline.** §1 family + phase diagram 4 pp; §2 the Koenigs third strip 6 pp; §3 selection
(Thm. 2.4, Kuczma comparison, Hooshmand contrast) 8 pp; §4 endpoints $q\to0,1$ 5 pp;
§5 regime (B) 6 pp; §6 remarks (C), rank-$3$ kink, open problems 3 pp; §7 numerics 3 pp.

**First two theorems to prove.** (1) **Theorem 2.4 as stated** — done; the work is stating
the domain hypotheses cleanly and adding a $q$-uniform version. (2) **$q\to1$ convergence:**
$T_q(a,h)\to T_1(a,h)$ locally uniformly on $\{1<a<e^{1/e}\}\times(h_{\min},\infty)$ with an
$O(1-q)$ rate. Route: $\Phi_q\to\ln$ in $C^\infty_{loc}$ $\Rightarrow$ $L_q\to L_1$,
$\lambda_q\to\lambda_1$ $\Rightarrow$ Schröder coefficients $c_n(q)\to c_n(1)$ with uniform
bounds (denominators $\lambda-\lambda^n$ bounded away from $0$ on compacta of (A))
$\Rightarrow$ $\psi_q\to\psi_1$ uniformly on compacta. Technically substantial, very doable.

**Risks.** (R1) *Novelty erosion by Kuczma 1965* — largest; get the 1965/KCG statements at
source before writing and lead with the family and the (A)/(B) dichotomy, not with the
selection theorem. (R2) *Thm. 3.1's holomorphy gap* — if unclosed, §5 becomes a
numerically-supported discussion. (R3) *The $q\to0$ endpoint is only $a<1$*; "interpolates
exponentiation" is false without that restriction. (R4) *No uniform Schröder bounds near
$a_+(q)$* ($\lambda\to1$) — restrict to compacta. (R5) *Lean:* promise only the conditional
formalization. (R6) *Referee: "regular iteration is classical"* — answer with the family,
the phase diagram and §5, not with §3.

**Cost.** ~4 focused sessions to a complete draft: §§1–3 write-up (material in hand); the
$q\to1$ theorem; regime (B) + literature at source; numerics/figures + Lean stub.

---

**Files.** This memo; `tests/test_third_strip.py` (10 groups, all passing, mpmath 25–30 dps,
run `./.venv/bin/python tests/test_third_strip.py`); `scratch/strip3.py` (exploratory).
