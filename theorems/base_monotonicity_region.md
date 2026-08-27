# Base-monotonicity as a REGION: a Taylor-model certificate for $D\ge c>0$ on $(q,L)$-parameter boxes

> *Definitions and notation:* `theorems/DEFINITIONS.md` (§7.4 for the translation coordinates
> $s=\ln\Phi_q(y)$, $\tau=\ln\Phi_q(a)$, $Q=\ln\circ\Phi_q^{-1}\circ\exp$, $H_\tau=Q+\tau$,
> $\mathcal O_+$, $D=\partial_\tau v_\tau$).

**Card** d67cee32. **Target.** Close §3.4(i) and open point 5 of `theorems/base_monotonicity_round2.md`:
that file certifies $D\ge0.7$ on the fundamental domain **at 15 explicit bases and at no others**,
and diagnoses exactly why a parameter *box* was out of reach — the fixed point $s^*(q,L)$ moves with
the parameter, so a box of half-width $\eta$ gives $u_k=s_k-s^*$ an absolute uncertainty that the
orbit cannot contract, and the enclosure of $D$ degrades like $3\times10^{4}\cdot\eta$. The
prescribed fix was "a Taylor model / centred form that propagates $\partial_{(q,L)}$ of every
intermediate quantity alongside its value". This file carries that out, measures the resulting
$\eta$-scaling, and states the region it certifies.

**Foundation, cited not re-proved.** From `theorems/base_monotonicity.md`: Prop. 2.2 (translation
family), Lemma 2.3 ($Q',Q''$ closed forms), Thm. 2.5, Thm. 2.6, Thm. 4.1. From
`theorems/base_monotonicity_round2.md`: Prop. 1.1 (Koenigs-free $v$), **Prop. 1.8** (the propagation
bridge), **Thm. 2.1** ($D=-v\,\mathcal B_\infty$), **Lemma 1.6** ($Q'''$), **Prop. 3.1** (explicit
truncation tails). From `theorems/super_root_path.md`: Prop. 2.6 ($R(h)=\int_0^hD\,E\,d\tau$).

**Tags** as in the parent files: **[PROVED]**, **[PROVED (computer-assisted)]**, **[NUMERICAL]**,
**[CITED]**, **[OPEN]**.

Scripts: `tests/certify_base_monotonicity_region.py` (the certifier),
`tests/test_base_monotonicity_region.py` (reduced re-run and cross-checks). Both run under
`.venv/bin/python` with python-flint 0.9.0; the certifier fixes `PREC = ctx.prec = 400` at import.

---

## 1. The parametrisation $(q,L)$, and the fixed-point identification

### 1.1 What is the fixed point in the $s$-chart

This is the one place where round 2's conventions must be read carefully, so it is verified here
before anything is computed. With $\Phi_q(y)=(1-q)y+q\ln y$ and

$$s=\ln\Phi_q(y),\qquad \tau=\ln\Phi_q(a),\qquad Q=\ln\circ\,\Phi_q^{-1}\circ\exp,\qquad
H_\tau=Q+\tau$$

(`DEFINITIONS.md` §7.4), one has $Q(s)=\ln y$ for $s=\ln\Phi_q(y)$, so the orbit map in the
$y$-chart is $y\mapsto\Phi_q^{-1}\bigl(y\,\Phi_q(a)\bigr)=f_{q,a}(y)$ and

$$H_\tau(s)=s\iff \ln L+\ln\Phi_q(a)=\ln\Phi_q(L)\iff\boxed{\ \Phi_q(L)=L\,\Phi_q(a)\ }$$

where $L$ is the fixed point in the $y$-chart. Hence

$$\boxed{\ s^*=\ln\Phi_q(L)\ }\qquad\text{and}\qquad \tau=\ln\Phi_q(a)=s^*-\ln L .$$

So **$s^*$ is $\ln\Phi_q(L)$, not $\ln\Phi_q(a)$**: $\ln\Phi_q(a)$ is the *translation parameter*
$\tau$, and the two differ by exactly $\ln L$. This agrees with `DEFINITIONS.md` §7.4 ("the fixed
point is $s^*=\ln\Phi_q(L)$ with $Q'(s^*)=\lambda$") and with round 2 §3 ("$\Phi_q(a)=\Phi_q(L)/L$",
"$\lambda=\Phi_q(L)/g$"). The certificate is run over boxes in $(q,L)$, which removes the implicit
function $a\mapsto L$ from the computation entirely; the base is recovered afterwards by
$a=\Phi_q^{-1}\bigl(\Phi_q(L)/L\bigr)$.

### 1.2 Closed forms

Write $\Phi:=\Phi_q(y)=(1-q)y+q\ln y$, $\Phi_q'(y)=(1-q)+q/y$, and

$$g(y):=y\,\Phi_q'(y)=(1-q)y+q,\qquad N(y):=(1-q)(2-\ln y)+\frac qy,\qquad P(y):=\frac{\Phi}{g}.$$

Then, for $q\in(0,1)$ and $1<L<e$ (the **upper half**, for every $q$ — round 2 §3):

| quantity | closed form in $(q,L,y)$ |
|---|---|
| $Q'(s)$ | $P(y)=\dfrac{(1-q)y+q\ln y}{(1-q)y+q}$ |
| $\lambda=Q'(s^*)$ | $\dfrac{(1-q)L+q\ln L}{(1-q)L+q}$, and $\lambda=1\iff L=e$ |
| $Q''(s)$ | $m\,P'$, $\quad m=\dfrac{y\Phi}{g}$, $\quad P'=\dfrac{qN}{g^{2}}$ |
| $Q'''(s)$ | $m\bigl(m'P'+m\,P''\bigr)$, $\ m'=1+\dfrac{q\Phi}{g^{2}}$, $\ P''=\dfrac{q}{g^{2}}\Bigl(-\dfrac{g}{y^{2}}-\dfrac{2(1-q)N}{g}\Bigr)$ |
| $s^*$ | $\ln\Phi_q(L)$ |
| $\tau$ | $\ln\Phi_q(L)-\ln L$ |
| $a$ | $\Phi_q^{-1}\bigl(\Phi_q(L)/L\bigr)$ |
| $s_0$ | $\ln\Phi_q(1)=\ln(1-q)$ |
| $\ell,\ D^\ast,\ \dot s^*$ | $-\ln\lambda$, $\ \ell/(1-\lambda)$, $\ 1/(1-\lambda)$ |

(the $Q''$, $Q'''$ rows are Lemma 2.3 of `base_monotonicity.md` and Lemma 1.6 of round 2).

The single identity that drives the whole computation is the **orbit step in the $\Delta$-chart**.
Put $\Delta_k:=y_k-L$ and $d_k:=\Phi_q(y_k)-\Phi_q(L)$. Since $\Phi_q(y_{k+1})=y_k\Phi_q(a)$ and
$\Phi_q(L)=L\Phi_q(a)$,

$$\boxed{\ d_{k+1}=\Phi_q(y_{k+1})-\Phi_q(L)=(y_k-L)\,\Phi_q(a)=\Delta_k\,\Phi_q(a)\ }$$

— exact, and free of any subtraction of nearly equal numbers. Everything below is built on it.

---

## 2. The Taylor-model evaluation

### 2.1 What is carried

Fix a box $B=[q_c-\eta_1,q_c+\eta_1]\times[L_c-\eta_2,L_c+\eta_2]\times[y_c-\eta_3,y_c+\eta_3]$ in
the three variables $(q,L,y_0)$ — the parameter box **and** the orbit-start box are treated
alike. Every quantity $X$ of the computation is carried as an **order-1 Taylor model**

$$X(\delta)\ \in\ c_0+g_1\delta_1+g_2\delta_2+g_3\delta_3+r ,\qquad \delta_i\in[-\eta_i,\eta_i],$$

with $c_0,g_i$ narrow `arb` balls evaluated at the box centre and $r$ an `arb` ball that provably
contains the remainder. The arithmetic is the usual one (class `TM` in the certifier):

* $X\pm Y$ componentwise;
* $XY$: $c_0=x_0y_0$, $g_i=x_0y_i+x_iy_0$, and
  $r=L_xL_y+r_x(y_0+L_y+r_y)+r_y(x_0+L_x)$ with $L_x:=\sum_ix_i\delta_i$ (an interval);
* $1/X$: from $\frac1{x_0+d}=\frac1{x_0}-\frac d{x_0^{2}}+\frac{d^{2}}{x_0^{2}(x_0+d)}$ with
  $d\in L_x+r_x$;
* $\ln X$: from $\ln(x_0+d)=\ln x_0+\frac d{x_0}-\frac{d^{2}}{2\xi^{2}}$, $\xi$ in the range of $X$.

Since $c_0,g_i$ are evaluated at a *point*, differences of nearly equal quantities lose nothing at
400 bits; only $r$ — which is $O(\eta^{2})$ — is inflated. The first-order motion of $s^*(q,L)$ is
therefore represented **exactly** by the $g_i$, which is precisely what round 2 §3.4(i) identified
as missing.

### 2.2 The three things that an order-1 Taylor model does *not* fix by itself

A naive Taylor-model port of round 2's `enclose` still fails, for reasons that only showed up when
the remainder was instrumented along the orbit. All three are implemented in `RegCert.enclose`.

**(a) $\Delta_k$ must never be formed as a difference.** $y_{k}\to L$, so $\Delta_k=y_k-L$ is a
difference of nearly equal numbers whose *remainder* would not inherit the geometric decay
$r_k=O(\eta^{2}\lambda^{k})$. Instead $\Delta_{k+1}$ is obtained from $d_{k+1}=\Delta_k\Phi_q(a)$ by
the **implicit** solve

$$(1-q)\Delta_{k+1}+q\ln\Bigl(1+\frac{\Delta_{k+1}}{L}\Bigr)=d_{k+1},$$

linearised at the box centre (thin coefficients, obtained from `lambertw` plus two Newton polishes
in *midpoint* arithmetic) and then closed rigorously: if $\Delta^{\rm lin}$ is the linearisation and
$G(\Delta):=(1-q)\Delta+q\ln(1+\Delta/L)$, then $G(\Delta^{\rm lin})-G(\Delta^{\rm true})=
{\rm res}$ gives, by the mean value theorem in $\Delta$ at fixed $q$,

$$\Delta^{\rm true}=\Delta^{\rm lin}-\frac{{\rm res}}{\Phi_q'(\xi)},\qquad
\xi\in\operatorname{hull}\bigl(L+\Delta^{\rm lin},\,[y_k,L]\bigr),$$

and ${\rm res}$, computed in Taylor-model arithmetic, is $O(\eta^{2}\lambda^{k})$ because the
zeroth- and first-order parts cancel by construction. *(The interval $[y_k,L]$ is admissible because
$f_{q,a}$ maps $[1,L)$ into $[y_k,L)$ monotonically.)*

Two further closed cancellation-free forms are used; both are elementary algebra from §1.2 and
are stated here because they are what makes the certificate work:

$$\boxed{\ Q'(s_k)-\lambda=\frac{q\bigl[(1-q)(1-\ln L)\Delta_k+g(L)\ln(1+\Delta_k/L)\bigr]}
{g(y_k)\,g(L)}\ }$$

(both bracketed terms have the sign of $\Delta_k$ on the upper half, so there is no cancellation),
and, with $x:=\Delta/L$, $t:=\ln(1+x)/x$, $\pi:=(1-q)+qt/L$, $d=\Delta\pi$, $z:=d/\Phi_q(L)$,
$\varsigma:=\ln(1+z)/z$,

$$u_k=s_k-s^*=\ln(1+z_k)=z_k\varsigma_k,\qquad
\frac{Q'(s_k)-\lambda}{u_k}=\frac{\hat p_k\,\Phi_q(L)}{\pi_k\varsigma_k},\qquad
w_k:=\frac{u_{k+1}}{u_k}=\frac{\Phi_q(a)\,\varsigma_{k+1}}{\pi_k\varsigma_k},$$

$$\lambda-w_k=\frac{\Phi_q(a)\bigl[q\,x_k\hat t_k\varsigma_k+g(L)(z_k\hat\varsigma_k-
z_{k+1}\hat\varsigma_{k+1})\bigr]}{g(L)\,\pi_k\varsigma_k},\qquad w_k-p_k=-(\lambda-w_k)-\Delta_k\hat p_k,$$

where $\hat p_k:=q\bigl(N(L)+g(L)x_k\hat t_k/L\bigr)/(g(y_k)g(L))$, $\hat t:=(t-1)/x$ and
$\hat\varsigma:=(\varsigma-1)/z$. In each of these the factor $\Delta_k$ has been cancelled
**symbolically**, so no small quantity is ever obtained by dividing two independently enclosed small
quantities.

**(b) $t$ and $\varsigma$ must be evaluated by their series.** $\hat t$ and $\hat\varsigma$ are
$S(X):=\bigl(\ln(1+X)/X-1\bigr)/X=-\tfrac12+\tfrac X3-\tfrac{X^{2}}4+\cdots$. Evaluated as written,
the remainder of $S$ is $O(\eta^{2}/|X|)$ — the $1/|X|$ undoing exactly what (a) bought. For
$|X|\le\tfrac14$ the certifier therefore evaluates $S$ by its **alternating series** (Horner, $J$
terms chosen from $|X|$, tail bounded by $|X|^{J}/((J+2)(1-|X|))$), which gives a remainder
$O(\eta^{2})$ with no $1/|X|$; for $|X|>\tfrac14$ — only finitely many initial $k$ — the direct form
is used, where no amplification occurs. Without this the (neutrally stable) $\hat E$ recursion
accumulates a relative error $\eta^{2}k^{2}$ per step into $\eta^{2}n^{3}$ overall; **measured**:
at $q=0.7,L=1.5,\eta=10^{-3}$ the radius of $D$ was $2.9\times10^{2}$ with the direct forms and
$1.5\times10^{-2}$ with the series.

**(c) The centre solve must stay thin.** A Newton step performed in *ball* arithmetic doubles the
radius of its input, and along a 200-step orbit that alone multiplied the coefficient radius by
$\approx8$ per step until the coefficients were meaningless (measured: $\Delta_k$'s $c_0$ went from
$-5.05\times10^{-7}\pm5\times10^{-11}$ at $k=120$ to $\pm0.45$ at $k=132$). The coefficients of
$\Delta^{\rm lin}$ are therefore taken as **midpoints**; this costs no rigour, because the
enclosure is supplied entirely by the residual bound of (a).

### 2.3 Truncation and the tails

The truncated limit is Thm. 2.1 of round 2 in the regularised form of its implementation note:
$\hat S_k=S_k-k\sigma_\infty$ and $\hat E_k=E_k-k\sigma_\infty$ are propagated,
$\mathcal B_n=\hat S_n-\hat E_n-\frac{Q''(s^*)\dot s^*}{\lambda\ln\lambda}$, and
$D=-v\,(\mathcal B_n+{\rm tail})$ with $v=\ln\lambda\cdot u_0\prod_{k<n}(1+\theta_k)\cdot tv$. The
tail bounds are **Prop. 3.1** of round 2 verbatim, evaluated in ordinary ball arithmetic on the
interval hulls of the Taylor models (they are $\lesssim10^{-8}$, so an $O(\eta)$ sloppiness there is
irrelevant). The truncation index is $n=\lceil{\rm digits}\cdot\ln10/(-\ln\lambda)\rceil+10$ with
`digits=10`, i.e. $\lambda^{n}\approx10^{-10}$ — the same setting as round 2's tables.

### 2.4 Measured cost in the box width $\eta$

Round 2 §3.4(i) measured its certifier on a $(q,L)$-box of half-width $\eta$ at $q=0.7$, $L=1.5$,
$y_0=[1.05,1.0501]$, `digits=9` (so $n=56$), $\mathrm{prec}=400$: radius $2.66\times10^{-2}$ at
$\eta=0$, $3.35$ at $\eta=10^{-4}$, $28.8$ at $\eta=10^{-3}$ — i.e. radius $\approx3\times10^{4}\eta$,
**linear**. Re-running that protocol here (group G4 of the test file reproduces round 2's three
numbers exactly, so the two certifiers are being compared on the same box):

| $\eta$ | $0$ | $10^{-5}$ | $10^{-4}$ | $10^{-3}$ | $3\times10^{-3}$ | $10^{-2}$ |
|---|---|---|---|---|---|---|
| Taylor model, radius of $D$ | $1.44\times10^{-4}$ | $1.78\times10^{-4}$ | $5.93\times10^{-4}$ | $1.57\times10^{-2}$ | $1.26\times10^{-1}$ | $1.73$ |
| round-2 certifier, radius of $D$ | $2.66\times10^{-2}$ | $6.45\times10^{-1}$ | $3.35$ | $2.88\times10^{1}$ | $7.29\times10^{1}$ | $\infty$ |
| ratio | 185 | 3628 | 5643 | 1837 | 579 | — |

The Taylor-model radius is fitted by

$$\mathrm{rad}(D)\ \approx\ \underbrace{1.4\times10^{-4}}_{\text{truncation, }\lambda^{n}\sim10^{-9}}
\ +\ \underbrace{3.4\,\eta}_{\text{the TRUE range of }D\text{ over the box}}\ +\
\underbrace{1.5\times10^{4}\,\eta^{2}}_{\text{overestimation}} ,$$

so the **overestimation is $O(\eta^{2})$, as targeted**: the excess over $\eta=0$ grows by a factor
$\approx35$ per decade of $\eta$ (quadratic) against $\approx8.6$ for round 2 (linear), and the
linear term $3.4\,\eta$ is not overestimation at all — $|\partial_{(q,L)}D|\approx3.4$ there, so a
box of half-width $\eta$ genuinely contains a range of $D$ of that width. The same fit at other
parameters gives the constant $A$ in $\mathrm{rad}\approx A\eta^{2}$ (measured with $y_0$ thin,
`digits=10`):

| $(q,L)$ | $\lambda$ | $n$ | $A$ | time per box |
|---|---|---|---|---|
| $(0.7,1.15)$ | $0.4238$ | 36 | $8.3\times10^{3}$ | 0.029 s |
| $(0.5,1.4)$ | $0.7235$ | 81 | $8.4\times10^{3}$ | 0.081 s |
| $(0.3,1.7)$ | $0.9055$ | 243 | $3.4\times10^{4}$ | 0.215 s |
| $(0.3,2.0)$ | $0.9458$ | 426 | $1.8\times10^{5}$ | 0.348 s |
| $(0.3,2.2)$ | $0.9655$ | 670 | $7.9\times10^{5}$ | 0.667 s |

$A$ grows roughly like $n^{3/2}$–$n^{2}$, so the admissible box half-width
$\eta\approx\sqrt{(\min D-c)/A}$ shrinks and the cost per unit area grows like $A^{2}$: **this, and
not the parameter direction, is what now limits the region — it is the same $\lambda\to1$ cost
divergence that round 2 §3.4(ii) already identified as an open *end*, not a degeneracy.**

---

## 3. The bridge, with a parameter-dependent fundamental domain

**Proposition 3.1 (region form of Prop. 1.8; PROVED).** Let $B\subset(0,1)\times(1,e)$ be a box and
let $a_{\rm hi}$ satisfy $\sup_{(q,L)\in B}a(q,L)\le a_{\rm hi}<\inf_{(q,L)\in B}L$. If
$D\ge c>0$ at every $(q,L)\in B$ and every $y_0\in[1,a_{\rm hi}]$, then for every $(q,L)\in B$

$$D\ \ge\ \min\bigl(c,\ -\ln\lambda(q,L)\bigr)\ >\ 0\qquad\text{on the whole forward orbit }\mathcal O_+ ,$$

and hence, by Prop. 2.6 of `super_root_path.md`, $\partial_aT_q(a,h)>0$ for every real $h>0$ at the
base $a=a(q,L)$.

*Proof.* For fixed $(q,L)$ the fundamental domain is $y\in[1,f_{q,a}(1)]=[1,a]$, which is contained
in $[1,a_{\rm hi}]$ by hypothesis; and $[1,a_{\rm hi}]\subset[1,L)$, so every $y_0$ examined is in
the orbit interval and $D(y_0)$ is the quantity of Thm. 2.1. Prop. 1.8 of round 2 applies verbatim
at that parameter. Since $q<1$, $s_0=\ln(1-q)$ is finite and the fundamental domain starts at
$y=1=T_q(a,0)$, exactly where Prop. 2.6's integral $R(h)=\int_0^hD\,E\,d\tau$ is anchored, so
nothing is left uncovered below the anchor and $R(h)>0$ for every $h>0$. $\square$

**How $a_{\rm hi}$ is produced, rigorously.** $\Phi_q^{-1}(u)$ is strictly increasing in $u$, and
$\Phi_q(y)=y+q(\ln y-y)$ is strictly *decreasing* in $q$ for $y>1$, so $\Phi_q^{-1}(u)$ is strictly
*increasing* in $q$ (round 2's referee fix F5). Therefore
$a_{\rm hi}:=\Phi_{q_{\max}}^{-1}\bigl(\sup_B\Phi_q(a)\bigr)$, with $\sup_B\Phi_q(a)$ read off the
Taylor model of $\Phi_q(L)/L$, dominates $a(q,L)$ on the whole box. The certifier **checks**
$a_{\rm hi}<\inf_BL$ and refuses the box otherwise; that check is what forces small $L$-boxes near
the diagonal end $L\to1^{+}$, where $L-a=O((L-1)^{2})$ (visible in §4: the strip $L\in[1.02,1.05]$
needed 3718 leaves, six times as many as much larger strips). Group G3 of the test file verifies
both inequalities at sampled parameters.

---

## 4. The certified region

**Theorem 4.1 ($D\ge0.7$ on a REGION; PROVED (computer-assisted)).**
For **every** $q\in[0.3,0.96]$ and **every** $L\in[1.02,1.85]$ — equivalently, for every $q$ in that
range and every base $a$ of the upper half with $1.02\le L(q,a)\le1.85$ —

$$\boxed{\ D\ \ge\ 0.7\ \text{ on the whole fundamental domain }y\in[1,a(q,L)] .\ }$$

Certificate: `tests/certify_base_monotonicity_region.py`, python-flint 0.9.0 at
$\mathrm{prec}=400$ bits, truncation `digits=10` (i.e. $\lambda^{n}\approx10^{-10}$; $n$ ranges from
$26$ to $\approx300$ over the region), adaptive bisection of the $(q,L)$ rectangle with the
Taylor-model evaluation of §2 and an inner adaptive bisection of $y_0\in[1,a_{\rm hi}]$:

| | |
|---|---|
| certified $(q,L)$-leaves | **10 804** |
| Taylor-model box evaluations | **557 683** |
| maximum $y_0$-bisection depth | 12 |
| $\lambda$ range covered | $0.0598$ (at $q=0.96$, $L=1.02$) to $0.9276$ (at $q=0.3$, $L=1.85$) |
| $a$ range covered | $[1.0058294,\,1.1011997]$ at $q=0.3$; $[1.0116893,\,1.2112812]$ at $q=0.6$; $[1.0188054,\,1.3729909]$ at $q=0.96$ |
| wall time | **3 009 s** on 24 worker processes ($\le20.1$ core-hours) |

> **Reproduce** (each line is one foreground run; their union is the rectangle above):
> ```
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.9  1.1   1.4   0.7 12 6  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.9  1.4   1.6   0.7 12 8  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.9  1.6   1.7   0.7 12 6  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.9  1.7   1.75  0.7 12 4  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.9  1.75  1.8   0.7 24 8  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.9  1.05  1.1   0.7 24 4  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.9  0.96 1.05  1.8   0.7 6  24 24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.96 1.02  1.05  0.7 24 4  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.96 1.8   1.825 0.7 24 6  24 10
> .venv/bin/python tests/certify_base_monotonicity_region.py 0.3  0.96 1.825 1.85  0.7 24 6  24 10
> ```
> (arguments: `q0 q1 L0 L1 c nq nL workers digits`; each prints one line per tile and a final
> `RESULT ok=True ...`. All ten returned `ok=True`, with per-run tile counts
> $72,96,72,48,192,96,144,96,144,144$ and leaf counts $1196,1086,729,480,744,581,988,3718,630,652$.)

**Corollary 4.2 (base-monotonicity on a region; PROVED (computer-assisted)).** By Prop. 3.1, for
every $q\in[0.3,0.96]$ and every $L\in[1.02,1.85]$,

$$D\ \ge\ \min\bigl(0.7,\,-\ln\lambda(q,L)\bigr)\ \ge\ 0.075132\ >\ 0\quad\text{on all of }\mathcal O_+ ,$$

the worst case being $\lambda=0.927621$ at $(q,L)=(0.3,1.85)$, and therefore

$$\boxed{\ \partial_aT_q(a,h)>0\ \text{ for every real }h>0,\ \text{ for every }q\in[0.3,0.96]
\text{ and every base }a\text{ with }L(q,a)\in[1.02,1.85].\ }$$

This is **open point (O1) of `super_root_path.md` / (M$\uparrow$) of `base_monotonicity.md` closed on
a two-dimensional region of $(q,a)$**, where round 2 closed it at 15 isolated bases.

**Reduced certificate (what the test file runs).** $q\in[0.50,0.52]$, $L\in[1.30,1.32]$: 2
$(q,L)$-leaves, 53 Taylor-model box evaluations, $y_0$-depth 12, certified $\min D\ge0.70686$, 3.0 s
in a single process. Group G5.

---

## 5. The combined statement, and exactly what is not covered

**Theorem 5.1 (base-monotonicity: the region now available; PROVED / PROVED (computer-assisted)).**
Let $q\in(0,1)$ and let $1<a<a_+(q)$ (the upper half). Then $\partial_aT_q(a,h)>0$ for **every real
$h>0$** in each of the following cases:

1. **[PROVED, non-effective]** $|a-1|<\epsilon_q$ for the $\epsilon_q>0$ of Thm. 4.1 of
   `base_monotonicity.md` — a neighbourhood of the diagonal end, for each fixed $q\in(0,1)$, whose
   size is not made explicit there.
2. **[PROVED (computer-assisted), effective, a region]** $q\in[0.3,0.96]$ and
   $L(q,a)\in[1.02,1.85]$ — Cor. 4.2 above. In $a$: $a\in[1.0058294,1.1011997]$ at $q=0.3$,
   $a\in[1.0116893,1.2112812]$ at $q=0.6$, $a\in[1.0188054,1.3729909]$ at $q=0.96$, and in general
   $a\in\bigl[\Phi_q^{-1}(\Phi_q(1.02)/1.02),\ \Phi_q^{-1}(\Phi_q(1.85)/1.85)\bigr]$, with $a$
   increasing in $L$ for fixed $q$.
3. **[PROVED (computer-assisted), 15 isolated bases]** the 15 pairs of Thm. 3.3 of round 2. Eleven
   of them lie inside the region of (2); the four with $L\in\{2.0,2.2,2.4\}$ at $q\le0.9$ do not,
   and remain isolated points.

Item (2) makes item (1) **effective** on $q\in[0.3,0.96]$: $\epsilon_q$ may be taken at least as
large as $\Phi_q^{-1}(\Phi_q(1.02)/1.02)-1$ (e.g. $5.8\times10^{-3}$ at $q=0.3$), and in fact the
conclusion holds on the whole interval of item (2), not just near $a=1$.

### What is **not** covered, stated exactly

* **The parabolic end $L\in(1.85,\,e)$**, for every $q$. Not a degeneracy in $D$ (round 2 §3.4(ii):
  $D$ tends to a finite positive limit as $\lambda\to1^{-}$) but a **cost** limit: §2.4 measures the
  overestimation constant $A$ in $\mathrm{rad}\approx A\eta^{2}$ growing like $n^{3/2}$–$n^{2}$ with
  the truncation index $n\asymp\ln(\text{tol})/\ln\lambda$, so the admissible box shrinks and the
  cost per unit area grows like $A^{2}$: certifying $L$ up to $2.2$ at $q=0.3$ would need
  $\sim3\times10^{7}$ boxes per unit area at $0.67$ s each. **Not attempted.** This is an open *end*
  of the certified set, in the same sense as round 2's tables.
* **$q\in(0,0.3)$.** Same cost limit: $\lambda\to1$ for *every* $L\in(1,e)$ as $q\downarrow0$
  (round 2 §3.4(ii)), so the whole window becomes parabolic. **Not attempted.**
* **$q\in(0.96,1)$ and $q=1$.** Not attempted here. At $q=1$ the initial point $s_0=\ln(1-q)$ is
  $-\infty$ and the fundamental domain is not compact in the $s$-chart, so the method of this file
  does not apply at all; round 2's Thm. 3.4 / Cor. 3.5 (conditional) is unchanged, and the gap there
  is still an asymptotic lemma for $D$ as $y\to1^{+}$. For $q\in(0.96,1)$ the method does apply and
  the cost is *low* ($\lambda$ is small); the boundary $0.96$ is where this round's budget stopped,
  not where the method stops.
* **The diagonal end $L\in(1,1.02)$.** The method applies, but the check
  $a_{\rm hi}<\inf_BL$ of §3 forces $L$-boxes of width $O((L-1)^{2})$, so the box count diverges as
  $L\to1^{+}$; the corner $L=1$ is not reachable by any finite subdivision. That end is exactly what
  item (1) of Thm. 5.1 covers, non-effectively.
* **The lower half $e_q<a<1$.** Untouched, exactly as in round 2 §3.4(iii): Thm. 2.6's sign is
  reversed and Prop. 1.8 does not apply, so the fundamental-domain reduction is unavailable.
  (M$\downarrow$) is unchanged.
* **Nothing here bears on $\varepsilon\ge0$, on $\Sigma\le\Xi_\infty$, or on Lemma R2.** Open points
  1–4 and 6–7 of round 2 §4 are untouched; only open point 5 ("the uncovered region of §3", whose
  stated fix was "a centred / Taylor-model evaluation, not more computation") is partly closed — the
  method is delivered and measured, and the region it certifies is Thm. 4.1 above.
* **Order 2 was not needed and was not implemented.** The order-1 Taylor model reaches the target
  $\eta^{2}$ overestimation (§2.4); an order-2 model would give $O(\eta^{3})$, but since the natural
  small parameter is $\eta n$ rather than $\eta$, the estimated gain in admissible box width is only
  $\approx1.4\times$ — not worth the $\approx5\times$ cost per box. **Recorded so it is not
  rediscovered.**

### Test output

```
test_base_monotonicity_region.py  (card d67cee32, theorems/base_monotonicity_region.md), arb prec=400
  G1 §1: s* = ln Phi_q(L) with Q(s*)+tau = s* (max |resid| 2.8e-119), lambda = Q'(s*) (0.0e+00), orbit step d' = Delta*Phi_q(a) (3.1e-120), and BOTH closed cancellation-free forms of §2.2(a) verified at 20 (q,L) points -- tau = ln Phi_q(a) = s* - ln L is NOT the fixed point
  G2 §2: TM reproduces the round-2 certifier at thin (q,L,y0) to 6.8e-18 (4 points), and the TM enclosure over the box q=0.5+/-1e-3, L=1.6+/-1e-3, y0=1.08+/-4e-3 (radius 3.225e-02) CONTAINS the independently computed exact D at all 6 tested interior points
  G3 §3: the parameter-dependent fundamental domain is covered -- a_hi >= a(q,L) at all 27 sampled parameters of 3 boxes, and a_hi < inf_box L in each (so [1,a_hi] contains [1,a(q,L)] and stays inside the orbit interval [1,L))
  G4 §2.4 MEASURED eta-scaling (round 2 §3.4(i) protocol, q=0.7, L=1.5, y0=[1.05,1.0501], digits=9, prec=400): radius of the D-enclosure eta=0: TM 1.438e-04 / round-2 2.658e-02, eta=1e-4: TM 5.931e-04 / round-2 3.347e+00, eta=1e-3: TM 1.569e-02 / round-2 2.882e+01 -- excess over eta=0 grows by x35 per decade for the TM (quadratic) against x8.6 for round 2 (linear); 1837x tighter at eta=1e-3
  G5 §4 REDUCED region certificate: D >= 0.7 on the fundamental domain y in [1,a_hi] for EVERY (q,L) in [0.50,0.52]x[1.30,1.32]: 2 (q,L)-leaves, 53 Taylor-model box evaluations, (q,L)-depth 1, y0-depth 12, certified min D >= 0.70686, 3.0s -- hence d_a T_q(a,h) > 0 for every real h > 0 at every base of that box
  G6 §4 cross-check against round 2 Thm 3.3's point certificates (all inside the certified region): the region certifier re-certifies D >= 0.7 on the full fundamental domain at (q,L)=(0.9,1.2) minD>=1.32324 vs round-2 table 0.91796; (q,L)=(0.7,1.3) minD>=0.95113 vs round-2 table 0.75486; (q,L)=(0.5,1.6) minD>=1.12060 vs round-2 table 0.94785
ALL PASS
```
