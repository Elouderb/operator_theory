# Base-monotonicity, round 2: progress on (M) — Koenigs-free formulas, the exact obstruction, and certified bases

> *Definitions and notation:* `theorems/DEFINITIONS.md` (§7.4 for the translation coordinates
> $s=\ln\Phi_q(y)$, $\tau=\ln\Phi_q(a)$, $H_\tau=Q+\tau$, $\mathcal O_+$, $D=\partial_\tau v_\tau$).

**Card** b30a65cb. **Target.** `theorems/base_monotonicity.md` open point **(M)** / `super_root_path.md` **(O1)**:
for $q\in(0,1]$ and $1<a<a_+(q)$ (upper half), prove $D>0$ on the forward orbit $\mathcal O_+=[s_0,s^*]$, hence
$\partial_aT_q(a,h)>0$ for every real $h>0$.

**Referee round 1 (2026-08-27).** Revised after `theorems/base_monotonicity_round2_REFEREE.md`. §1–§2 and
every certificate survived the pass (all table numbers reproduced exactly, and the arb enclosures were checked
against an independently coded $D$ at 7 points). One inference was **broken** and is corrected: Thm. 3.4's
$q=1$ certificate covers $y\in[1.05,L)$ only, while Prop. 2.6 of `super_root_path.md` anchors
$R(h)=\int_0^hD\,E\,d\tau$ at $y=1$, so the base-monotonicity conclusion there is now stated as a
**conditional** corollary (Thm. 3.3, $q<1$, is unaffected — its domain starts at $y=1$ exactly). Also:
Lemma 1.3(3) is replaced by a sharper counter-profile argument, Cor. 1.5's "§3 makes it effective" clause is
withdrawn, and the certifier is fixed in three places (F2 tail index, F5 domain bound for $q$-boxes, F4
precision) — none of which changed a published number. The title no longer says "closing (M)".

**Foundation, cited not re-proved** (all from `theorems/base_monotonicity.md`, referee-verified in
`theorems/base_monotonicity_REFEREE.md`): Prop. 2.2 (translation family), Lemma 2.3 ($Q',Q''$ closed forms,
$Q''>0$ on $\mathcal O_+$), Lemma 2.4 (sign transport), Thm. 2.5 ((2.1) $D(H(s))=Q'(s)D(s)-v'(H(s))$ and
(2.2) $v'(H(s))=v'(s)+\frac{Q''}{Q'}v(s)$), Thm. 2.6 ($v'<\ln\lambda$ for $s<s^*$ when $a>1$), Cor. 2.7,
Prop. 2.8, Lemma 3.1 ($D(s^*)=D^\ast$, $v''(s^*)=Q''(s^*)D^\ast/\lambda$, $D'(s^*)<0$), Def. 3.2
($\varepsilon$, $\delta$), Thm. 3.3 ($D=D^\ast+v(\Xi_\infty-\Sigma)$), Thms. 4.1/4.2.

Throughout: $\ell:=-\ln\lambda>0$, $D^\ast=\ell/(1-\lambda)$, $s_k:=H^{\circ k}(s)$, $u_k:=s_k-s^*$,
$\Pi_k:=\prod_{i=0}^{k-1}Q'(s_i)$ (so $\Pi_0=1$), and $\Theta$ the Abel inverse ($\Theta'=v\circ\Theta$,
$\Theta(x+1)=H(\Theta(x))$). **Upper half** means $q\in(0,1]$, $1<a<a_+(q)$, $s\in\mathcal O_+=[s_0,s^*]$,
where $v>0$ on $[s_0,s^*)$, $Q''>0$, $Q'$ strictly increasing with $Q'<\lambda$ below $s^*$.

**Tags** as in the parent file: **[PROVED]**, **[PROVED (computer-assisted)]**, **[NUMERICAL]**, **[CITED]**,
**[OPEN]**.

---

## 1. Route R1: what the one-sign structure does and does not give

### 1.1 Koenigs-free representations of $v$, $v'$, $\delta$ (the enabling step for R3)

Everything in Thm. 3.3 is built from $v,v'$, which are *defined* through the Koenigs function $\psi$ — an object
given by a limit that is awkward to enclose rigorously. The following proposition removes $\psi$ entirely: on the
forward orbit, $v$ and $v'$ are explicit limits/series in the **orbit data $Q'(s_k),Q''(s_k)$ alone**. This is
what makes the certified computation of §3 possible, and it also sharpens the sign structure.

**Proposition 1.1 (Koenigs-free $v$ and $v'$; PROVED).** Let $q\in(0,1]$, $1<a<a_+(q)$ and $s\in[s_0,s^*)$.
Then, with $u_k,\Pi_k$ as above,
$$\boxed{\;v(s)=\ln\lambda\cdot\lim_{n\to\infty}\frac{u_n}{\Pi_n}
=\ln\lambda\,(s-s^*)\prod_{n\ge0}\bigl(1+\theta_n\bigr),\qquad
\theta_n:=\frac{u_{n+1}}{u_n\,Q'(s_n)}-1\;}$$
with $0<\theta_n\le\dfrac{\lambda}{Q'(s_n)}-1$, the bound decaying geometrically; and
$$\boxed{\;v'(s)=\ln\lambda-v(s)\,\rho(s),\qquad
\rho(s):=\sum_{j\ge0}\frac{Q''(s_j)}{Q'(s_j)}\,\Pi_j\;>0,\;}$$
the series converging geometrically with ratio $\to\lambda$. Consequently $\delta(s)=\ln\lambda-v'(s)=v(s)\rho(s)$,
$$\varepsilon(s)=D^\ast\bigl(Q'(s)-\lambda\bigr)+Q'(s)\,v(s)\,\rho\bigl(H(s)\bigr),$$
and every quantity in Thm. 3.3 ($v$, $v'$, $\delta$, $\varepsilon$, $\Sigma$, $\Xi$, $D$) is a geometrically
convergent expression in $\{Q'(s_k),Q''(s_k)\}_{k\ge0}$, $\lambda$ and $s^*$ — no Koenigs function, no numerical
differentiation.

*Proof.* (i) Koenigs' limit in the $s$-chart is $\psi(s)=\lim_n\lambda^{-n}u_n$ (normalised $\psi'(s^*)=1$), and
$\psi'(s)=\lim_n\lambda^{-n}(H^{\circ n})'(s)=\lim_n\lambda^{-n}\Pi_n$; both limits exist and are locally uniform
(`third_strip.md` Thm. 2.2, transported by Prop. 2.2). Hence
$v=\ln\lambda\,\psi/\psi'=\ln\lambda\lim_n u_n/\Pi_n$, the $\lambda^{-n}$ cancelling. Writing
$r_n:=u_n/\Pi_n$ gives $r_{n+1}/r_n=u_{n+1}/(u_nQ'(s_n))=1+\theta_n$ and $r_0=u_0=s-s^*$, which is the product.
By the mean value theorem $u_{n+1}=Q(s_n)-Q(s^*)=Q'(\xi_n)u_n$ with $\xi_n\in(s_n,s^*)$, so
$1+\theta_n=Q'(\xi_n)/Q'(s_n)\in\bigl(1,\lambda/Q'(s_n)\bigr]$ because $Q'$ is strictly increasing on
$\mathcal O_+$ (Lemma 2.3) and $Q'(s^*)=\lambda$; $\lambda/Q'(s_n)-1\to0$ geometrically since $s_n\to s^*$
geometrically, so the product converges.
(ii) Def. 3.2 gives $\delta(s)=\sum_{j\ge0}\frac{Q''(s_j)}{Q'(s_j)}v(s_j)$ (that identity is (2.2) telescoped,
proved there), and Julia's equation $v(s_{j})=v(s)\Pi_{j}$ (immediate by induction from $v\circ H=Q'\cdot v$)
factors $v(s)$ out. Positivity of $\rho$ is $Q'',Q'>0$. The formula for $\varepsilon$ is Def. 3.2 with
$\delta(H(s))=v(H(s))\rho(H(s))=Q'(s)v(s)\rho(H(s))$. $\square$

**Corollary 1.2 (two-sided elementary bounds on $v$; PROVED).** On the upper half, for $s\in[s_0,s^*)$,
$$\ell\,(s^*-s)\;\le\;v(s)\;\le\;\ell\,(s^*-s)\prod_{n\ge0}\frac{\lambda}{Q'(s_n)} \;=\;\ell\,(s^*-s)\lim_n\frac{\lambda^n}{\Pi_n},$$
both factors computable from the orbit alone. (The lower bound also follows from Thm. 2.6 by integrating
$v'<\ln\lambda$ from $s$ to $s^*$; the upper bound is new and is what §3 uses to keep the enclosure of
$1/v$ narrow.)

### 1.2 The defect inequality is *exactly critical* on the geometric profile

The parent file's open point (B3) is $\varepsilon\ge0$ on the upper-half orbit; Remark 4.3 there says the naive
term-by-term bounds fail because of an exact cancellation. The next lemma says precisely *how* exact.

**Lemma 1.3 (critical form of $\varepsilon\ge0$; PROVED).** On the upper half put
$\phi(x):=-v'(\Theta(x))$, so $\phi>\ell$, $\phi$ is strictly decreasing and $\phi(x)\to\ell$ as $x\to\infty$
(Thm. 2.6 and its proof). Then for every $x$
$$\boxed{\ \varepsilon\bigl(\Theta(x)\bigr)\ \ge\ 0\quad\Longleftrightarrow\quad
\phi(x+1)\ \ge\ D^\ast\Bigl(1-e^{-\int_x^{x+1}\phi(t)\,dt}\Bigr).\ }$$
1. **Equality on the geometric profile.** If $\phi\equiv\ell$ the two sides are *equal* (both $=\ell$), for every
   $\lambda\in(0,1)$. So the inequality has no slack whatsoever on the model profile.
2. **The convexity reading, and why it fails.** $\Psi(u):=D^\ast(1-e^{-u})$ is concave with $\Psi(\ell)=\ell$ and
   $\Psi'(\ell)=\lambda D^\ast=\kappa:=\dfrac\ell{e^\ell-1}\in(0,1)$; since $\phi$ decreases,
   $\int_x^{x+1}\phi\le\phi(x)$, so a **sufficient** condition is
   $\theta(x+1)\ge\kappa\,\theta(x)$ where $\theta:=\phi-\ell=\delta\circ\Theta>0$. But
   $$\kappa>\lambda\quad\text{for every }\lambda\in(0,1)\qquad(\text{i.e. }\ell>1-e^{-\ell}),$$
   whereas $\theta(x+1)/\theta(x)\to\lambda$ as $x\to\infty$ (Prop. 1.1: $\theta=v\cdot\rho$ along the orbit,
   $v(\Theta(x+1))/v(\Theta(x))\to\lambda$ and $\rho\to\rho_\infty:=\frac{Q''(s^*)}{\lambda(1-\lambda)}$). So the
   sufficient condition is **violated for all large $x$**, and the same computation shows the reverse
   ($\theta(x+1)\le\kappa\theta(x)$ eventually): the loss in the two convexity steps is exactly of the size of the
   quantity being bounded.
3. **A first-order-admissible counter-profile (so the criticality is decided at second order).** Take
   $\theta(x)=Ce^{-\mu x}$ with $C>0$, $\mu>0$ — so $\phi=\ell+\theta$ satisfies *every* piece of first-order
   data available here: $\phi>\ell$, $\phi$ strictly decreasing, $\phi(x)\to\ell$. To first order in $C$ the
   criterion above reads $\theta(x+1)\ge\kappa\int_x^{x+1}\theta$, i.e.
   $$e^{-\mu}\ \ge\ \kappa\,\frac{1-e^{-\mu}}{\mu}\quad\Longleftrightarrow\quad
   \frac{\mu}{e^{\mu}-1}\ \ge\ \frac{\ell}{e^{\ell}-1}\quad\Longleftrightarrow\quad \mu\le\ell,$$
   because $t\mapsto t/(e^{t}-1)$ is strictly decreasing on $(0,\infty)$. So **every $\mu>\ell$ gives a
   profile consistent with all the first-order data and with $\varepsilon<0$**, while the true profile has
   $\mu=\ell$ *exactly* (Prop. 1.1: $\theta=v\cdot\rho$ along the orbit, decaying at rate $-\ln\lambda=\ell$).
   The sign of $\varepsilon$ is therefore decided at the **second** order in the decay rate, not the first: no
   argument using only $\phi>\ell$, $\phi\downarrow\ell$, $Q''>0$ and one-signedness of the terms can settle
   (B3), because those data do not separate $\mu=\ell$ from $\mu>\ell$. What does separate them is a
   second-order property of $Q$ at $s^*$ — which is what Thm. 1.4 isolates.
   *(Referee round 1: the previous item asserted this as rhetoric, from the failure of one sufficient
   condition, and offered the witness $\phi\equiv\ell$, which does not satisfy $\phi>\ell$.)*

*Proof.* $\varepsilon(s)\ge0$ reads $-v'(H(s))\ge D^\ast(1-Q'(s))$ (Def. 3.2). Put $s=\Theta(x)$, so
$H(s)=\Theta(x+1)$ and $-v'(H(s))=\phi(x+1)$. Julia's equation $v(H(s))=Q'(s)v(s)$ gives, with
$\nu:=\ln(v\circ\Theta)$ and $\nu'=v'\circ\Theta=-\phi$,
$Q'(\Theta(x))=e^{\nu(x+1)-\nu(x)}=e^{-\int_x^{x+1}\phi}$; substitute. (1): $D^\ast(1-e^{-\ell})=
\frac\ell{1-\lambda}(1-\lambda)=\ell$. (2): $\Psi''<0$ and $\Psi'(\ell)=D^\ast e^{-\ell}=\lambda D^\ast$;
$\kappa=\lambda\ell/(1-\lambda)=\ell/(e^\ell-1)$, and $\kappa/\lambda=\ell e^{\ell}/(e^\ell-1)>1$ because
$\ell>1-e^{-\ell}$ for $\ell>0$. The ratio limit is Prop. 1.1 plus $\Theta(x)\to s^*$. $\square$

### 1.3 The second-order coefficient: a closed form, and the classical case

**Theorem 1.4 (closed form for $\varepsilon''(s^*)$; PROVED).** For $q\in(0,1]$ and $1<a<a_+(q)$,
$$\boxed{\ \varepsilon''(s^*)=\frac{D^\ast}{1+\lambda}\,\mathcal Q,\qquad
\mathcal Q:=Q'''(s^*)\,(1-\lambda)+\frac{Q''(s^*)^2\,(2\lambda-1)}{\lambda}\ }$$
(recall $\varepsilon(s^*)=\varepsilon'(s^*)=0$, Def. 3.2). In particular $\varepsilon>0$ on a punctured
neighbourhood of $s^*$ whenever $\mathcal Q>0$, and $\varepsilon<0$ there if $\mathcal Q<0$.

**Corollary 1.5 (the classical case; PROVED).** At $q=1$, $Q=\exp$, so $Q''(s^*)=Q'''(s^*)=Q'(s^*)=\lambda$ and
$$\mathcal Q=\lambda(1-\lambda)+\lambda(2\lambda-1)=\lambda^{2}>0,\qquad
\varepsilon''(s^*)=\frac{\lambda^{2}D^\ast}{1+\lambda}>0 .$$
Hence **for every classical base $1<a<e^{1/e}$, $\varepsilon>0$ on a punctured neighbourhood of the fixed point**
— open point (B3) of the parent file, proved locally at $s^*$ for all of $q=1$. The neighbourhood is
**non-effective**, and nothing in this file makes it effective: §3.2 certifies only the *sign* of
$\mathcal Q$, which still yields a non-effective punctured neighbourhood, and §3.3/§3.4 certify $D$, never
$\varepsilon$ and never a radius. *(Referee round 1: the previous parenthetical claimed otherwise.)*

*Proof of Thm. 1.4.* Work in $z=s-s^*$ and write $H(s^*+z)=s^*+\lambda z+a_2z^2+a_3z^3+O(z^4)$ with
$a_2=\tfrac12Q''(s^*)$, $a_3=\tfrac16Q'''(s^*)$, and $v(s^*+z)=c_1z+c_2z^2+c_3z^3+O(z^4)$, $c_1=\ln\lambda$.
Matching Julia's equation $v(H)=H'v$ at orders $z^2,z^3$:
$$c_2=\frac{a_2c_1}{\lambda(\lambda-1)}=\frac{a_2D^\ast}{\lambda},\qquad
c_3=\frac{2a_3c_1+2a_2c_2(1-\lambda)}{\lambda(\lambda^{2}-1)}
=\frac{2\ell\bigl(a_3-a_2^{2}/\lambda\bigr)}{\lambda(1-\lambda)(1+\lambda)} .$$
(The first is Lemma 3.1's $v''(s^*)=Q''(s^*)D^\ast/\lambda$.) Differentiating
$\varepsilon=D^\ast(Q'-1)-v'\circ H$ twice and evaluating at $s^*$ (where $H(s^*)=s^*$, $Q'(s^*)=\lambda$):
$$\varepsilon''(s^*)=D^\ast Q'''(s^*)-\lambda^{2}v'''(s^*)-Q''(s^*)v''(s^*)
=6a_3D^\ast-6\lambda^{2}c_3-\frac{4a_2^{2}D^\ast}{\lambda},$$
and $6\lambda^2c_3=\dfrac{12\lambda D^\ast(a_3-a_2^2/\lambda)}{1+\lambda}$ (using $\ell/(1-\lambda)=D^\ast$), so
$$\varepsilon''(s^*)=\frac{D^\ast}{1+\lambda}\Bigl[6a_3(1-\lambda)+\frac{4a_2^{2}(2\lambda-1)}{\lambda}\Bigr]
=\frac{D^\ast}{1+\lambda}\Bigl[Q'''(1-\lambda)+\frac{Q''^{2}(2\lambda-1)}{\lambda}\Bigr]. \qquad\square$$

**Lemma 1.6 (closed form for $Q'''$; PROVED).** With $y=\Phi_q^{-1}(e^s)$, $\Phi=\Phi_q(y)$,
$g:=y\Phi_q'(y)=(1-q)y+q$, $N:=(1-q)(2-\ln y)+q/y$ and $P(y):=\Phi/g$ (so $Q'(s)=P(y)$, and
$\lambda=\Phi_q(L)/\bigl((1-q)L+q\bigr)$ at $s=s^*$):
$$P'=\frac{qN}{g^{2}},\qquad P''=\frac{q}{g^{2}}\Bigl(-\frac{g}{y^{2}}-\frac{2(1-q)N}{g}\Bigr),\qquad
m:=\frac{y\Phi}{g},\qquad m'=1+\frac{q\Phi}{g^{2}},$$
$$\boxed{\ Q''=m\,P',\qquad Q'''=m\bigl(m'P'+m\,P''\bigr).\ }$$
At $q=1$ these give $Q''=Q'''=\ln y$, i.e. $Q=\exp$. *(Verified against numerical differentiation of the
Lemma 2.3 form of $Q''$ to relative $4.3\times10^{-31}$ at 16 points, 4 values of $q$ including $q=1$; group R1a
of the test file.)*

*Proof.* $\frac{d}{ds}=m\frac{d}{dy}$ with $m=\Phi/\Phi_q'=y\Phi/g$ (Lemma 2.3). $Q'=\ln'\circ\ldots=P$, so
$Q''=mP'$ and $Q'''=m(mP')'=m(m'P'+mP'')$. Next $P'=\frac{d}{dy}(\Phi/g)=\frac{\Phi'g-(1-q)\Phi}{g^{2}}$, and
$$\Phi'g-(1-q)\Phi=\Bigl((1-q)+\tfrac qy\Bigr)\bigl((1-q)y+q\bigr)-(1-q)\bigl((1-q)y+q\ln y\bigr)
=q\Bigl[(1-q)(2-\ln y)+\tfrac qy\Bigr]=qN;$$
then $N'=-\Phi'/y=-g/y^{2}$ and $g'=1-q$ give $P''$, and
$\Phi''=-q/y^{2}$ gives $m'=1-\Phi\Phi''/\Phi'^{2}=1+q\Phi/g^{2}$. $\square$

**Remark 1.7 (where the difficulty actually sits).** Combining: if $\varepsilon\ge0$ on $\mathcal O_+$, then
$\Xi(H(s))-\Xi(s)=\varepsilon(s)/v(H(s))\ge0$, so $\Xi$ is *non-decreasing along the orbit* and increases to
$\Xi_\infty>0$. Hence $\Xi$ attains its minimum at the **initial** point of each orbit, and (M$\uparrow$) is
equivalent to $\Xi\ge0$ on one fundamental domain $[s_0,H(s_0)]$ — i.e. on $y\in[1,f_{q,a}(1)]=[1,a]$. So the
hard region is the *start* of the orbit ($y=1$, height $h=0$), not the ends of the base window; §5.1 of the
parent file already showed the window ends are comfortable in the invariant $D$. Note also that $D(s_0)\ge0$ is
*necessary* for (A) (`super_root_path.md` Prop. 2.6, $R(0)=0$), so no proof can avoid that point.

### 1.4 What R1 does **not** give, stated exactly

**Proposition 1.8 (explicit constant in the propagation criterion; PROVED).** On the upper half, if $D(s)\ge0$
at some $s\in\mathcal O_+$ then
$$D(s_n)\;>\;-v'(s_n)\;>\;\ell=-\ln\lambda>0\qquad\text{for every }n\ge1 .$$
More precisely $D(s_n)=\frac{v(s_n)}{v(s)}D(s)+v(s_n)\sum_{k=1}^{n}\frac{-v'(s_k)}{v(s_k)}$, every summand
positive, and the sum tends to $D^\ast$ as $n\to\infty$ (consistently with $D(s^*)=D^\ast$).
Hence **$D\ge c$ on one fundamental domain $[s_0,H(s_0)]$ implies $D\ge\min(c,\ell)$ on all of $\mathcal O_+$** —
this is the reduction used by the certified computation of §3.

*Proof.* Solve (2.1) forward, using $v(s_{k+1})=Q'(s_k)v(s_k)$ to write
$\prod_{j=k}^{n-1}Q'(s_j)=v(s_n)/v(s_k)$; the terms are positive by Thm. 2.6 ($-v'>\ell$) and $v>0$.
$\square$

**[OPEN] (M$\uparrow$) is not closed by R1.** Route R1 delivers: the Koenigs-free representation (Prop. 1.1),
the exact criticality of (B3) on the geometric profile (Lemma 1.3), the second-order coefficient in closed form
with the classical case settled locally (Thm. 1.4, Cor. 1.5), and the localisation of the difficulty at the
*start* of the orbit (Rem. 1.7). It does **not** deliver a bound on $\Sigma$. The obstruction is now precise and
is not a failure of effort: by Lemma 1.3 the inequality $\varepsilon\ge0$ has **zero slack** on the
one-parameter family of profiles that the first-order data admit, so a proof must control the *third* derivative
of $Q$ along the orbit (Thm. 1.4 for the germ at $s^*$; §3 for the rest, by computation). Two concrete
sub-problems remain, both strictly weaker than (M$\uparrow$) and both now fully explicit:

* **(R1a)** Prove $\mathcal Q>0$ on the upper half for all $q\in(0,1)$ — an elementary two-variable inequality in
  $(q,L)$ by Lemma 1.6, with $\lambda=\Phi_q(L)/((1-q)L+q)$. True at $q=1$ ($\mathcal Q=\lambda^2$, Cor. 1.5) and
  on a $20\times99$ grid over the whole window, both halves, with $\min\mathcal Q=2.0\times10^{-5}$ attained at
  the degenerate end $\lambda\to0$ where $\mathcal Q\sim\lambda^{2}\to0$ **[NUMERICAL]**; certified on an
  explicit box in §3. *(The test file's group R1c runs a coarser $10\times19$ grid, whose minimum is
  correspondingly larger, $5.06\times10^{-4}$ — two different grids, not a discrepancy.)*
* **(R1b)** Prove $\varepsilon\ge0$ on the *whole* orbit, not just near $s^*$ — equivalently the sharp form of
  Lemma 1.3 for all $x$, not asymptotically.

---

## 2. Route R2: Abel-function convexity in the translation parameter

### 2.1 The lemma that would close (M), stated exactly

Let $\alpha_\tau$ be the Abel function of $H_\tau=Q+\tau$ ($\alpha_\tau\circ H_\tau=\alpha_\tau+1$) and
$A:=\partial_\tau\alpha_\tau$ at fixed $s$ (defined up to an additive function of $\tau$, which cancels in
everything below). By Prop. 2.8, $A'=-D/v^{2}$, so:

**Lemma R2 (needed; equivalent to (M) on $\mathcal O_+$).** *For $q\in(0,1]$, $1<a<a_+(q)$,*
$$\partial_s\partial_\tau\alpha_\tau(s)<0\qquad\text{for all }s\in\mathcal O_+ ,$$
*i.e. $\alpha_\tau(s)$ is strictly **submodular** in $(s,\tau)$ on the orbit region — equivalently, the family
$\{\alpha_\tau\}$ has strictly decreasing differences in $s$.*

What is already known is the **integer-step** version, and it is free: the cocycle
$A(s)-A(H(s))=1/v(H(s))>0$ (Prop. 2.8) says exactly that $A$ decreases along the *discrete* orbit, with a
prescribed positive decrement. Lemma R2 is the statement that no *wobble* occurs inside a unit step — which is
Prop. 2.8(3) restated: the mean of $\hat\chi=(D/v)\circ\Theta$ over every unit window is prescribed and positive,
the mean over the initial partial window is not. So R2 is not a different problem from (M); it is the same gap
in the Abel chart. Its value is that the Abel chart makes the missing input **explicit and computable**:

**Theorem 2.1 (Koenigs-free orbit formula for $D$; PROVED).** For $q\in(0,1]$, $e_q<a<a_+(q)$ and $s$ in the
basin, with $d_k:=\partial_\tau s_k$ ($d_0=0$, $d_{k+1}=Q'(s_k)d_k+1$), $u_k:=s_k-s^*$,
$\dot s^*=\frac1{1-\lambda}$, $\dot\lambda=Q''(s^*)\dot s^*$,
$$\boxed{\ D(s)=-\,v(s)\,\mathcal B_\infty(s),\qquad
\mathcal B_\infty(s)=\lim_{n\to\infty}\Bigl[\underbrace{\sum_{i=0}^{n-1}\frac{Q''(s_i)\,d_i}{Q'(s_i)}}_{S_n}
-\frac{d_n-\dot s^*}{u_n}-\frac{\dot\lambda}{\lambda\ln\lambda}\Bigr] .\ }$$
In particular, on the upper half ($v>0$): $\;D>0\iff\mathcal B_\infty<0$, and $D\ge D^\ast\iff
\mathcal B_\infty\le-D^\ast/v$. The two divergent pieces $S_n$ and $(d_n-\dot s^*)/u_n$ both grow like
$n\sigma_\infty$, $\sigma_\infty:=\dfrac{Q''(s^*)\dot s^*}{\lambda}$; their difference converges geometrically.

*Proof.* Koenigs' limit gives $\alpha_\tau(s)=\lim_n\bigl[\frac{\ln|u_n|}{\ln\lambda}-n\bigr]$ up to an additive
function of $\tau$ (`third_strip.md` Thm. 2.2 in the $s$-chart; $\psi=\lim\lambda^{-n}u_n$ and
$\alpha=\log_\lambda\psi$). Differentiating in $\tau$ and then in $s$, with
$\partial_su_n=\Pi_n$, $\partial_\tau u_n=d_n-\dot s^*$ and
$\partial_s\partial_\tau u_n=\partial_s d_n=\partial_\tau\Pi_n=\Pi_nS_n$ (the differentiations pass to the limit
because the convergence is locally uniform after complexification — `super_root_path.md` Lemma 2.3 — so
Weierstrass applies),
$$\partial_s\partial_\tau\alpha_\tau(s)=\frac{\Pi_n}{u_n\ln\lambda}\Bigl[S_n-\frac{d_n-\dot s^*}{u_n}
-\frac{\dot\lambda}{\lambda\ln\lambda}\Bigr]+o(1).$$
Since $\partial_s\partial_\tau\alpha=-D/v^{2}$ and $v=\ln\lambda\lim_nu_n/\Pi_n$ (Prop. 1.1), multiplying by
$-v^{2}$ gives $D=-v\,\mathcal B_\infty$. $\square$

*(Numerics: the formula reproduces the harness's central-difference $D$ to relative $10^{-16}$–$10^{-18}$ at
12 points $(q,t,h)$ spanning $q\in\{0.5,0.9,1\}$ and both halves, at the truncation index $n$ where $|u_n|$ is
still above the working-precision floor; group R2 of the test file. It is exact, not asymptotic: the only error
is the truncation of the limit.)*

### 2.2 Literature: verified status

The parent file's §6.2 already reports two searches. A third, aimed specifically at *monotone dependence of the
Abel/Koenigs function on a parameter*, again found **no** such theorem. What the standard sources give is
regularity, not monotonicity: Kuczma–Choczewski–Ger, *Iterative Functional Equations* (CUP 1990), treats
existence, uniqueness and **continuous/analytic dependence on parameters** of solutions of Abel's and
Schröder's equations; Szekeres (1958) constructs the regular iteration and its asymptotic series; Walker (1991)
gives $C^\infty$ super-exponentials. None of these is a statement about the *sign* of $\partial_\tau$ of the
Abel function, and I did not verify any monotone-dependence claim at source. The closest located item is
*Exercises in Iterational Asymptotics III* (arXiv:2503.13378), which studies the Abel function of the family
$f_a(x)=x(1-ax+x^{2})$ and records that its monotone dependence on $a$ **fails** once $a$ is large enough
(minima and maxima in the parameter appear) — evidence that Lemma R2 is *not* a general fact about
one-parameter families and must use the specific structure of $H_\tau=Q+\tau$ (translation, $Q$ convex).

**Status: [OPEN as far as located]** — Lemma R2 is not in the located literature, and no citation is claimed.
The parent file's (B4) is unchanged. What R2 contributes here is Thm. 2.1, which is the computational engine of
§3.

---

## 3. Route R3: certified computation

The script is `tests/certify_base_monotonicity.py` (python-flint 0.9.0, `arb` ball arithmetic). The module
**sets its own working precision** at import, `PREC = ctx.prec = 400` bits, so the tables below reproduce from
the module alone; at python-flint's default 53 bits the truncation recursion of `enclose` exits early and the
enclosures are $\sim10^{-4}$ wide instead of $\sim10^{-19}$ *(referee round 1, F4)*. Every driver argument used
for a table is stated with it, and each table carries the command line that reproduces it. Everything below is an interval enclosure that provably contains the exact
value; every truncated limit carries the explicit tail bound of Prop. 3.1. The test entry point is
`tests/test_base_monotonicity_round2.py`.

**Coordinates for the certificate.** The upper half of the window is **exactly** $L\in(1,e)$, for every
$q\in(0,1]$: with $g:=(1-q)L+q=L\Phi_q'(L)$,
$$\lambda=\frac{\Phi_q(L)}{g}=\frac{(1-q)L+q\ln L}{(1-q)L+q},\qquad
\lambda=1\iff q\ln L=q\iff L=e ,$$
and the base is recovered from the fixed-point equation as $\Phi_q(a)=\Phi_q(L)/L$. So the certificate is run
over boxes in $(q,L)\in(0,1]\times(1,e)$, where the parabolic end is $L\to e^-$ and the diagonal end $a\to1^+$
is $L\to1^+$ (there $\lambda\to1-q$). This removes the implicit function $a\mapsto L$ from the computation
entirely. *(Elementary: $\Phi_q(L)=L\Phi_q(a)$ and $\lambda=\Phi_q(a)/\Phi_q'(L)$, `third_strip.md` Prop. 1.2–1.3.)*

### 3.1 The rigorous truncation bounds

**Proposition 3.1 (explicit tails; PROVED).** Upper half, $s\in\mathcal O_+\setminus\{s^*\}$, $n\ge0$. Write
$p_k=Q'(s_k)$, $u_k=s_k-s^*<0$, $w_k=u_{k+1}/u_k\in(p_k,\lambda)$, $e_k=d_k-\dot s^*$, $E_k=e_k/u_k$,
$M_2=\max_{[s_n,s^*]}Q''>0$, $M_3=\max_{[s_n,s^*]}|Q'''|$, and assume
$\gamma_n:=1-\frac{M_2|u_n|}{\lambda(1-\lambda)}>0$. Then for all $j\ge0$:
1. $\gamma_n\lambda^{j}|u_n|\le|u_{n+j}|\le\lambda^{j}|u_n|$;
2. $|e_{n+j}|\le\lambda^{j}|e_n|+j\lambda^{j-1}M_2|u_n|\dot s^*$;
3. $|E_{n+j}|\le\gamma_n^{-1}\bigl(|E_n|+jM_2\dot s^*/\lambda\bigr)$;
4. $\displaystyle\bigl|\mathcal B_\infty-\mathcal B_n\bigr|\le
   \frac{M_2}{p_n}\Bigl(\frac{|e_n|}{1-\lambda}+\frac{M_2|u_n|\dot s^*}{(1-\lambda)^{2}}\Bigr)
   +\frac{\dot s^*|u_n|}{1-\lambda}\Bigl(\frac{M_3}{p_n}+\frac{M_2^{2}}{p_n^{2}}\Bigr)
   +\frac{M_2|u_n|}{p_n\gamma_n}\Bigl(\frac{|E_n|}{1-\lambda}+\frac{M_2\dot s^*\lambda}{(1-\lambda)^{2}}\Bigr)$;
5. $\displaystyle 1\le\prod_{k\ge n}(1+\theta_k)\le\exp\Bigl(\frac{M_2|u_n|}{p_n(1-\lambda)}\Bigr)$, with
   $\theta_k$ as in Prop. 1.1.

*Proof.* $\lambda-p_k=\int_{s_k}^{s^*}Q''\in(0,M_2|u_k|]$ and $p_k<w_k<\lambda$ give
$|u_{n+j}|=|u_n|\prod_{i=n}^{n+j-1}w_i$ with each $w_i\in[\lambda(1-M_2|u_i|/\lambda),\lambda]$; the lower bound
follows from $\prod(1-x_i)\ge1-\sum x_i$ and $|u_i|\le\lambda^{i-n}|u_n|$. (2) is induction on
$e_{k+1}=p_ke_k+(p_k-\lambda)\dot s^*$; (3) is (2) over (1). For (4), the exact increment is
$$\mathcal B_{k+1}-\mathcal B_k=\frac{Q''(s_k)e_k}{p_k}
+\dot s^*\Bigl[\frac{Q''(s_k)}{p_k}-\frac{Q''(\zeta_k)}{w_k}\Bigr]+E_k\,\frac{w_k-p_k}{w_k},$$
with $\zeta_k\in[s_k,s^*]$ the mean value point of $(p_k-\lambda)/u_k$; bound the three pieces by
$\frac{M_2|e_k|}{p_n}$, $\dot s^*|u_k|\bigl(\frac{M_3}{p_n}+\frac{M_2^2}{p_n^2}\bigr)$ and
$\frac{M_2|E_k||u_k|}{p_n}$, then sum the geometric and $j\lambda^{j}$ series using (1)–(3). (5) is
$\theta_k=\frac{w_k-p_k}{p_k}\in\bigl(0,\frac{M_2|u_k|}{p_n}\bigr]$ and $1+x\le e^{x}$. $\square$

**Implementation note (why the naive evaluation fails, and what is done instead).** $S_n$ and $E_n$ each grow
like $n\sigma_\infty$, $\sigma_\infty=Q''(s^*)\dot s^*/\lambda$, and only their difference converges; likewise
$e_n=d_n-\dot s^*$ is a difference of two $O(1)$ quantities of size $O(n\lambda^{n})$. Evaluating
$\mathcal B_n$ from the definition in ball arithmetic therefore produces enclosures of width
$\sim\lambda^{-n}$ (measured: radius $10^{19}$ at $n=60$). The script instead cancels the divergent part
**symbolically** — it propagates $\hat S_n=S_n-n\sigma_\infty$ and $\hat E_n=E_n-n\sigma_\infty$ by the
recursions
$$\hat S_{k+1}-\hat S_k=\frac{\lambda d_k\bigl(Q''(s_k)-Q''(s^*)\bigr)+Q''(s^*)\bigl(\lambda e_k-\dot s^*(p_k-\lambda)\bigr)}{p_k\lambda},$$
$$\hat E_{k+1}=\frac{p_k}{w_k}\hat E_k+k\sigma_\infty\frac{p_k-w_k}{w_k}
+\frac{\dot s^*}{w_k\lambda}\Bigl[\lambda\bigl(Q''(\zeta_k)-Q''(s^*)\bigr)+Q''(s^*)(\lambda-w_k)\Bigr],$$
$\mathcal B_n=\hat S_n-\hat E_n-\frac{Q''(s^*)\dot s^*}{\lambda\ln\lambda}$, and every small difference is
enclosed both directly and by its mean value form and the two are **intersected**. With that, the enclosure of
$D$ at an exactly given $(q,L,y_0)$ has radius $10^{-6}$–$10^{-3}$ at $n=30$ and $\le10^{-19}$ at $n=120$.
*(Cross-check: the enclosures contain the harness's independent central-difference value of $D$ at all 16
tested points, 3 values of $q$ including $q=1$, both ends of the orbit; group R3a of the test file.)*

### 3.2 Certified: the second-order coefficient is positive on essentially the whole upper half

**Theorem 3.2 ($\varepsilon''(s^*)>0$; PROVED (computer-assisted)).** For every
$$(q,L)\in[0.005,\,1]\times[1.002,\,2.7182]$$
— i.e. every $q\in[0.005,1]$ and every base $a$ of the upper half with $1.002\le L(q,a)\le2.7182$ — the
bracket of Thm. 1.4 satisfies $\mathcal Q>0$, hence $\varepsilon''(s^*)>0$ and $\varepsilon>0$ on a punctured
neighbourhood of $s^*$. Certificate: adaptive bisection of the $(q,L)$ rectangle with `arb` at 400 bits,
**2 320 067 boxes**, maximum depth 41, 71 s; the smallest box-level lower bound for $\mathcal Q$ was
$6.05\times10^{-12}$ (an interval-arithmetic lower bound near the degenerate corner $(q,L)\to(1,1)$, where
$\mathcal Q\sim\lambda^{2}\to0$, not an estimate of the true minimum). A reduced certificate over
$[0.05,1]\times[1.05,2.71]$ runs in 1.1 s with 38 677 boxes (depth 23, min box bound $1.045\times10^{-7}$) and
is what the test file executes.

> **Reproduce** (the shipped defaults are `max_depth=24, budget=200000`, which do *not* suffice — referee
> round 1, F6):
> ```
> certify_Qbracket('0.005', '1', '1.002', '2.7182', max_depth=41, budget=5000000)   # full
> certify_Qbracket('0.05',  '1', '1.05',  '2.71',   max_depth=26, budget=400000)    # reduced
> ```

**What is left out and why.** $L<1.002$ is the diagonal end $a\to1^+$, where $\mathcal Q\to$ a positive limit
for $q<1$ but $\mathcal Q\sim\lambda^{2}\to0$ as $q\to1$ simultaneously — the corner $(q,L)=(1,1)$ is a genuine
zero of $\mathcal Q$ (at $q=1$, $\mathcal Q=\lambda^{2}=(\ln L)^{2}$), so no finite subdivision reaches it; that
end is covered instead by Thm. 4.1 of the parent file for each fixed $q<1$. $L>2.7182$ is the parabolic end
$\lambda\to1^-$; there $\mathcal Q\to Q''(s^*)^{2}>0$, so it is not degenerate, only unbounded work
($L\uparrow e$ is an open end).

### 3.3 Certified: (O1) closed at 15 explicit bases (not as a region), for all real heights

**Theorem 3.3 (base-monotonicity at explicit bases, every real height; PROVED (computer-assisted)).**
For each pair $(q,L)$ in the table — equivalently each base $a=\Phi_q^{-1}\bigl(\Phi_q(L)/L\bigr)$ of the upper
half — one has
$$D\ \ge\ 0.7\ \text{ on the fundamental domain }\ y\in[1,a],\qquad\text{hence}\qquad
D\ \ge\ \min\bigl(0.7,\,-\ln\lambda\bigr)\ >\ 0\ \text{ on all of }\mathcal O_+$$
(Prop. 1.8), and therefore, by Prop. 2.6 of `super_root_path.md`,
$$\boxed{\ \partial_aT_q(a,h)>0\ \text{ for every real }h>0\ \text{ at that base.}\ }$$
Statement (A) — open point (O1) — is thereby **closed at these 15 explicit bases, and at no others: this is a
finite list of bases, not a region** (§3.4(i)). At each of them there is no restriction on $h$.

| $q$ | $L$ | $a$ | $\lambda$ | $n$ | boxes | depth | certified $\min D$ on $[1,a]$ | time |
|---|---|---|---|---|---|---|---|---|
| 0.9 | 1.2 | 1.1454256 | 0.278519 | 28 | 31 | 4 | $\ge0.91796$ | 0.1 s |
| 0.9 | 1.6 | 1.2977919 | 0.550003 | 48 | 91 | 6 | $\ge0.70959$ | 0.5 s |
| 0.9 | 2.0 | 1.3589239 | 0.748939 | 89 | 247 | 8 | $\ge0.70177$ | 2.4 s |
| 0.9 | 2.4 | 1.3805660 | 0.901686 | 232 | 1621 | 10 | $\ge0.70047$ | 41 s |
| 0.7 | 1.3 | 1.1482838 | 0.526289 | 45 | 31 | 4 | $\ge0.75486$ | 0.2 s |
| 0.7 | 1.7 | 1.2352819 | 0.728463 | 82 | 127 | 6 | $\ge0.96411$ | 1.2 s |
| 0.7 | 2.2 | 1.2730110 | 0.891118 | 209 | 607 | 9 | $\ge0.70166$ | 14 s |
| 0.5 | 1.2 | 1.0773916 | 0.628328 | 59 | 15 | 3 | $\ge0.70274$ | 0.1 s |
| 0.5 | 1.6 | 1.1521353 | 0.796155 | 111 | 127 | 6 | $\ge0.94785$ | 1.5 s |
| 0.5 | 2.0 | 1.1805734 | 0.897716 | 223 | 335 | 8 | $\ge0.70113$ | 7.7 s |
| 0.5 | 2.4 | 1.1904485 | 0.963373 | 627 | 2785 | 11 | $\ge0.70013$ | 169 s |
| 0.3 | 1.2 | 1.0458869 | 0.784821 | 105 | 15 | 3 | $\ge0.73230$ | 0.2 s |
| 0.3 | 1.8 | 1.0993538 | 0.920728 | 288 | 255 | 7 | $\ge0.84308$ | 8.6 s |
| 0.3 | 2.4 | 1.1111602 | 0.981132 | 1218 | 4095 | 11 | $\ge0.81970$ | 523 s |
| 0.1 | 1.4 | 1.0240622 | 0.951211 | 470 | 63 | 5 | $\ge0.72987$ | 3.3 s |

$n$ is the truncation index of Thm. 2.1, here $\lambda^{n}\approx10^{-10}$, i.e. **`digits=10`** — *not*
`n_for`'s shipped default `digits=14`, which gives larger $n$ and the same boxes/depth/$\min D$ (referee
round 1, F6). "boxes" is the number of sub-intervals of $[1,a]$ examined by the adaptive bisection, "depth" the
maximum bisection depth. The certified $\lambda$ range is $0.28$–$0.98$: this reaches the parabolic end of the
window ($a_+(q)\leftrightarrow\lambda=1$) as well as the diagonal end.

> **Reproduce** each row (`ctx.prec = 400` from the module):
> ```
> certify_orbit(arb(q), arb(L), 0.7, max_depth=26, digits=10, budget=400000)
> ```

**Theorem 3.4 (the classical case $q=1$: a statement about $D$ only; PROVED (computer-assisted)).**
For $q=1$ the orbit's initial point is $s_0=-\infty$ ($y\to1^{+}$), so the fundamental domain $[1,a]$ is not
compact in $s$ and the certificate is run on $[y_\flat,\,a^{y_\flat}]$ with $y_\flat=1.05$ instead. For each
classical base below,
$$\boxed{\ D\ \ge\ 0.7\ \text{ on }[1.05,\,a^{1.05}],\qquad\text{hence }\ D\ \ge\ \min(0.7,-\ln\lambda)\ >\ 0
\ \text{ on the sub-orbit }y\in[1.05,L).\ }$$
**This is a statement about $D$, and nothing about $\partial_aT_1$ follows from it unconditionally.**

**Corollary 3.5 (conditional base-monotonicity at those bases; CONDITIONAL).** *If* in addition $D\ge0$ on the
uncertified initial segment $y\in(1,1.05]$, then $\partial_aT_1(a,h)>0$ for every real $h>0$ at each of the four
bases.

*Why the conclusion is conditional (referee round 1, must-fix 1).* Prop. 2.6 of `super_root_path.md` is
$R(h)=\int_0^{h}D\bigl(T_1(a,\tau)\bigr)E(\tau,h)\,d\tau$ with the integral **anchored at $\tau=0$**, i.e. at
$y=T_1(a,0)=1$. Writing $h_\flat$ for the height with $T_1(a,h_\flat)=1.05$ and splitting,
$$R(h)=R(h_\flat)\,E(h_\flat,h)+\int_{h_\flat}^{h}D\,E\,d\tau ,$$
the certificate bounds only the second term, so all it yields is $R(h)>R(h_\flat)E(h_\flat,h)$ — **vacuous
without a sign for $R(h_\flat)$**, and $R(h_\flat)$ is governed precisely by $D$ on $y\in(1,1.05)$, the piece
§3.4(iv) states is uncertified. Prop. 2.4(2) there does not rescue it either: it propagates $R\ge0$ forward by
integer steps from an already known non-negative value. The earlier version of this file asserted
$\partial_aT_1(a,h)>0$ for $h\ge h_\flat$; that inference was wrong and is withdrawn.

**Thm. 3.3 is unaffected**, and for a reason worth stating: there $q<1$, so $s_0=\ln(1-q)$ is finite and the
certified fundamental domain is $y\in[1,a]$ with $1=T_q(a,0)$ — exactly the point at which Prop. 2.6's integral
starts. Nothing is left uncovered below the anchor, so $D>0$ on all of $\mathcal O_+$ gives $R(h)>0$ for every
$h>0$ outright.

| $q$ | $L$ | $a$ | $\lambda=\ln L$ | $n$ | boxes | depth | certified $\min D$ on $[1.05,a^{1.05}]$ | time |
|---|---|---|---|---|---|---|---|---|
| 1 | 1.2 | 1.1640841 | 0.182322 | 23 | 33 | 5 | $\ge0.88853$ | 0.1 s |
| 1 | 1.5 | 1.3103707 | 0.405465 | 35 | 75 | 6 | $\ge0.80148$ | 0.2 s |
| 1 | 2.0 | $\sqrt2=1.4142136$ | 0.693147 | 72 | 211 | 8 | $\ge0.70945$ | 1.1 s |
| 1 | 2.4 | 1.4401952 | 0.875469 | 183 | 1291 | 10 | $\ge0.70262$ | 16 s |

(For $q=1$, $a=L^{1/L}$; the last row is within $4.5\times10^{-3}$ of $a_+(1)=e^{1/e}=1.4446679$, and the
third is the classical base $\sqrt2$, whose tower converges to $2$.)

> **Reproduce** each row:
> ```
> certify_orbit(arb(1), arb(L), 0.7, one=True, max_depth=26, digits=10, budget=400000, y_start='1.05')
> ```

### 3.4 What the certificate does **not** give, and exactly why

**(i) No region in $(q,a)$ — the parameter direction is the obstruction, not the orbit direction.**
Holding $(q,L)$ to exact values and taking the orbit start $y_0$ as an *interval* of radius $r$, the enclosure
of $D$ has radius **roughly proportional to $r$, in fact slightly sub-linear**: at $q=0.5$, $L=1.8$,
$y_0=1.05\pm r$, `digits=10` (so $n=154$), $\mathrm{prec}=400$,

| $r$ | $1.3\times10^{-3}$ | $6.6\times10^{-4}$ | $3.3\times10^{-4}$ | $1.7\times10^{-4}$ |
|---|---|---|---|---|
| radius of $D$ | 0.707 | 0.403 | 0.228 | 0.132 |
| radius$/r$ | 543 | 610 | 691 | 779 |

— the ratio drifts upward, so the growth is *sub*-linear in $r$, not linear. *(Referee round 1, F8: the
figures previously quoted here came from a different protocol — the boxes of a bisection of $[1,a_{\mathrm{hi}}]$,
whose centres move — and are replaced by the table above, which fixes the centre.)* This is why the tables of
§3.3 are cheap. Taking instead $(q,L)$ as a box of radius $\eta$ costs a factor $\approx3\times10^{4}$
(measured at $q=0.7$, $L=1.5$, $y_0=[1.05,1.0501]$, `digits=9` so $n=56$: radius $2.66\times10^{-2}$ at
$\eta=0$, $3.35$ at $\eta=10^{-4}$, $28.8$ at $\eta=10^{-3}$, i.e. radius$/\eta=3.3\times10^{4}$ and
$2.9\times10^{4}$). The reason is
structural and worth recording: **the fixed point moves with the parameter.** Every quantity in Thm. 2.1 is
built from $u_k=s_k-s^*$, and a parameter box of width $\eta$ gives $s^*$ an *absolute* uncertainty
$\Theta(\eta)$ that the orbit cannot contract, while $|u_k|\asymp\lambda^{k}\to0$; so the relative width of
$u_k$ grows like $\eta\lambda^{-k}$ and the enclosure degrades geometrically in $k$ — exactly the regime the
tail bound needs $k$ large for. Certifying a two-dimensional $(q,L)$ region at the box width this forces
($\eta\lesssim10^{-6}$) would take $\gtrsim10^{12}$ boxes. **The fix is not more computer time but a change of
method:** a Taylor model / centred form that propagates $\partial_{(q,L)}$ of every intermediate quantity
alongside its value, so that the $s^*$-uncertainty cancels to first order. That is engineering, not
mathematics, and it is the concrete next step for this route.

*(One implementation detail that mattered by two orders of magnitude, recorded so it is not rediscovered:
`arb`'s ball `lambertw` inflates the radius by $\approx50\%$ per call, which compounds along the orbit and
destroys the contraction of the $y$-enclosure. Since $\Phi_q^{-1}$ is strictly increasing, the tight enclosure
of an interval is the hull of the images of its two endpoints; `PHIinv` does that.)*

**(ii) The window ends.** In the invariant $D$ neither end is degenerate — this confirms, now rigorously at
sample points, §5.1 of the parent file:
* **$a\to1^{+}$, i.e. $L\to1^{+}$.** $\lambda\to1-q$, $\mathcal O_+$ shrinks to the single point $\{1\}$ and
  $D\to D^\ast=\frac{-\ln(1-q)}{q}>0$ uniformly: the *conclusion* is easiest here, and Thm. 4.1 of the parent
  file already proves a (non-effective) neighbourhood for each fixed $q<1$. Certified rows reach $L=1.2$.
* **$a\to a_+(q)^{-}$, i.e. $L\to e^{-}$.** $\lambda\to1^{-}$, $D^\ast\to1$, $\Xi_\infty\sim
  \frac{Q''(s^*)}{2(1-\lambda)}\to\infty$ but $D-D^\ast=v\,\Xi$ stays $O(1)$, so $D$ tends to a finite positive
  limit ($\approx1.03$–$1.11$, §5.1 of the parent file). What diverges is only the **cost**: the truncation
  index is $n\asymp\frac{\ln(\text{tol})}{\ln\lambda}\to\infty$ (the table already shows $n=1218$ at
  $\lambda=0.981$, 523 s). So the parabolic end is an *open end of the certified set*, not a degeneracy.
* **$q\to0^{+}$.** Here $\lambda=\frac{(1-q)L+q\ln L}{(1-q)L+q}\to1$ for **every** fixed $L\in(1,e)$: the whole
  upper half becomes parabolic as $q\downarrow0$, so the previous bullet applies uniformly and the cost
  diverges over the entire window. This is why the certified rows stop at $q=0.1$.
* **$q\to1^{-}$ and $q=1$.** The degeneration is different in kind: $s_0=\ln(1-q)\to-\infty$, so the
  fundamental domain $y\in[1,a]$ stays compact in $y$ but its image $[s_0,H(s_0)]$ escapes to $-\infty$ in the
  chart the certificate works in, and at $q=1$ exactly it is unbounded. The evidence is that $D\to+\infty$
  there rather than to $0$: evaluated at $h=0^{+}$, $a\approx1.356$ the harness returns $D\sim10^{27}$
  (a value dominated by $s\to-\infty$, so **[NUMERICAL]** and only indicative), so the conclusion looks
  comfortable; but the compactness the certificate uses is lost, and Thm. 3.4 therefore says nothing about
  $y\in(1,1.05]$. **That segment is exactly the hypothesis of Cor. 3.5**, and it is exactly what Prop. 2.6's
  integral needs, being anchored at $y=1$. Supplying it needs an **asymptotic lemma for $D$ as $y\to1^{+}$**,
  not more computation (the region is not compact in the chart) — the cleanest remaining sub-problem of this
  route, and the *only* thing between Thm. 3.4 and an unconditional statement (A) at those classical bases.

**(iii) The lower half $e_q<a<1$ is untouched** by §3: Thm. 2.6's sign is reversed there and Prop. 1.8 does not
apply, so the fundamental-domain reduction is unavailable. The representation of Prop. 1.1 and the formula of
Thm. 2.1 do hold verbatim on the lower half (they use only $Q',Q''$ and the orbit), and the numerics of group
R2 confirm them there; what is missing is the propagation step. (M$\downarrow$) is unchanged.

---

## 4. Summary: what is proved, on what, by which route

**New and [PROVED] (analytic).**
* **Prop. 1.1 / Cor. 1.2.** Koenigs-free representations: $v(s)=\ln\lambda\,(s-s^*)\prod_{n\ge0}(1+\theta_n)$
  with $\theta_n=\frac{u_{n+1}}{u_nQ'(s_n)}-1\in\bigl(0,\frac{\lambda}{Q'(s_n)}-1\bigr]$, and
  $v'=\ln\lambda-v\rho$ with $\rho=\sum_{j\ge0}\frac{Q''(s_j)}{Q'(s_j)}\Pi_j$. Every object of Thm. 3.3 of the
  parent file is a geometrically convergent expression in the orbit data $Q',Q''$ alone.
* **Lemma 1.3.** $\varepsilon\ge0$ is *exactly critical* on the geometric profile: with $\phi=-v'\circ\Theta$,
  $\varepsilon\ge0\iff\phi(x+1)\ge D^\ast(1-e^{-\int_x^{x+1}\phi})$, an identity when $\phi\equiv-\ln\lambda$;
  and the convexity-sufficient condition $\theta(x+1)\ge\kappa\theta(x)$, $\kappa=\ell/(e^\ell-1)$, is
  *violated* asymptotically because $\kappa>\lambda$. Hence open point (B3) cannot be reached by any
  first-order argument.
* **Thm. 1.4 / Cor. 1.5 / Lemma 1.6.** $\varepsilon''(s^*)=\frac{D^\ast}{1+\lambda}\mathcal Q$ with
  $\mathcal Q=Q'''(s^*)(1-\lambda)+\frac{Q''(s^*)^2(2\lambda-1)}{\lambda}$; closed form for $Q'''$; and at
  $q=1$, $\mathcal Q=\lambda^{2}>0$, so $\varepsilon>0$ near $s^*$ for **every** classical base.
* **Rem. 1.7 / Prop. 1.8.** Under $\varepsilon\ge0$ the minimum of $\Xi$ sits at the *start* of the orbit
  ($y=1$, $h=0$), not at the window ends; and $D\ge c$ on one fundamental domain gives
  $D\ge\min(c,-\ln\lambda)$ on all of $\mathcal O_+$.
* **Thm. 2.1.** $D(s)=-v(s)\,\mathcal B_\infty(s)$ with $\mathcal B_\infty$ an explicit limit in the orbit data
  — the Abel-chart form of route R2, and the engine of §3.
* **Prop. 3.1.** Explicit, provable truncation bounds for all of the above.

**New and [PROVED (computer-assisted)].**
* **Thm. 3.2.** $\mathcal Q>0$, hence $\varepsilon''(s^*)>0$ and $\varepsilon>0$ near $s^*$, on
  $(q,L)\in[0.005,1]\times[1.002,2.7182]$ — essentially the whole upper half of the window
  (2 320 067 arb boxes, depth 41, 71 s).
* **Thm. 3.3.** $D\ge0.7$ on the full fundamental domain $y\in[1,a]$, hence $D>0$ on the whole forward orbit,
  hence **$\partial_aT_q(a,h)>0$ for every real $h>0$** — i.e. **(O1) closed at 15 explicit deformed bases,
  and not as a region** ($q\in\{0.1,0.3,0.5,0.7,0.9\}$, $\lambda$ from $0.28$ to $0.98$). The domain starts at
  $y=1=T_q(a,0)$, which is where Prop. 2.6's integral is anchored, so nothing is left uncovered.
* **Thm. 3.4 (a statement about $D$ only).** At the 4 classical bases $q=1$,
  $a\in\{1.1641,1.3104,\sqrt2,1.4402\}$: $D\ge\min(0.7,-\ln\lambda)>0$ on the sub-orbit $y\in[1.05,L)$.
  Base-monotonicity there is **Cor. 3.5 and is CONDITIONAL** on $D\ge0$ over the uncertified initial segment
  $y\in(1,1.05]$ — Prop. 2.6's integral starts at $y=1$, so the certificate alone does not reach it.
  *(Referee round 1 must-fix 1: the previous bullet claimed this unconditionally for $h\ge h_\flat$.)*

**Still [OPEN], stated exactly.**
1. **(M$\uparrow$) in general** — $\Sigma\le\Xi_\infty$, equivalently $D\ge D^\ast$, for *all* $q\in(0,1]$ and
   $1<a<a_+(q)$. Neither R1 nor R2 closes it; Lemma 1.3 shows why no soft argument can.
2. **(R1a)** $\mathcal Q>0$ analytically for all $q$ (true at $q=1$, certified on the box of Thm. 3.2).
3. **(R1b)/(B3)** $\varepsilon\ge0$ on the *whole* orbit, not only near $s^*$.
4. **Lemma R2** — strict submodularity $\partial_s\partial_\tau\alpha_\tau<0$; not in the located literature,
   and *false* for other one-parameter families (arXiv:2503.13378), so it must use $H_\tau=Q+\tau$ with $Q$
   convex.
5. **The uncovered region of §3**, exactly: everything except the finitely many certified bases. The
   obstruction is the moving fixed point in the parameter direction (§3.4(i)), and the fix is a centred /
   Taylor-model evaluation, not more computation. The ends are not degenerate in $D$; $q\to0^+$ and
   $a\to a_+(q)$ are cost limits ($\lambda\to1$), $a\to1^+$ is covered by Thm. 4.1 of the parent file, and
   $q=1$ needs one asymptotic lemma for $D$ as $y\to1^{+}$ to remove the $h<h_\flat$ restriction.
6. **The lower half** $e_q<a<1$: unchanged, (M$\downarrow$).
7. **The hypothesis of Cor. 3.5** — $D\ge0$ on $y\in(1,1.05]$ at $q=1$. Not certifiable by §3 (the segment is
   $s\in(-\infty,\ln\ln1.05]$, non-compact in the chart); it needs an asymptotic lemma for $D$ as
   $y\to1^{+}$. This is the *only* gap between Thm. 3.4 and unconditional base-monotonicity at the four
   classical bases, and it is the sharpest small target left by this round.

### Test output

```
test_base_monotonicity_round2.py  (card b30a65cb, theorems/base_monotonicity_round2.md), dps=30, arb prec=400
  R1a Lemma 1.6: Q''' closed form vs numerical d/ds of Q'': max rel 4.33e-31 (16 points, 4 q incl. q=1)
  R1b Thm 1.4: eps''(s*) closed form vs central 2nd difference: max rel 6.24e-13 (16 points); at q=1 bracket == lam^2 exactly (Cor. 1.5)
  R1c (R1a, open): bracket Q > 0 at all 190 grid points of the FULL window (both halves); min 5.058e-04 at q=1.0, lam=2.25e-02  [NUMERICAL]
  R2  Thm 2.1: Koenigs-free D = -v*B_inf (n chosen so lam^n ~ 1e-13) vs the harness's central-difference D: max rel 3.71e-13 (12 points, both halves, incl. q=1)
  R3a Prop 3.1: arb enclosures of D contain the harness's D at all 16 points (n=30), and agree with it to 1e-9 at n=120 where the enclosure radius is already <= 1.7e-14 -- the harness's central difference, not the enclosure, is then the limiting error
  R3b Thm 3.2 (reduced): bracket Q > 0 CERTIFIED on q in [0.05,1] x L in [1.05,2.71]: 38677 boxes, depth 23, min box bound 1.05e-07, 1.2s
  R3c Thm 3.3 (reduced): D >= 0.7 CERTIFIED on the whole fundamental domain y in [1,a] at q=0.5, L=1.6 (a=1.1521353, lam=0.796155): 127 boxes, depth 6, certified min D >= 0.94785, 1.4s -- so d_a T_q(a,h) > 0 for EVERY real h > 0 at that base (q<1: the fundamental domain starts at y=1=T_q(a,0), where Prop 2.6's integral is anchored)
  R3d Thm 3.4 (reduced): D >= 0.7 CERTIFIED on [1.05, a^1.05] at q=1, a=sqrt(2) (L=2, lam=ln2): 211 boxes, depth 8, certified min D >= 0.70945, 1.1s -- a statement about D on the sub-orbit y in [1.05,L) ONLY; base-monotonicity at q=1 is Cor 3.5 and is CONDITIONAL on D >= 0 over y in (1,1.05], since Prop 2.6 of super_root_path.md anchors R(h) = int_0^h D*E at y = 1 (referee round 1, must-fix 1)
ALL PASS
```
