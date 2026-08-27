# Base-monotonicity of the Koenigs third strip: the translation-family reduction of (O1)

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses $\mathcal L_2=\mathcal L_2^{\mathrm{full}}=\{(a,b)\in X^2:a^b=ab\}$, the **full** zero set (both branches and the line $b=1$).

**Card** e6778c2d. **Target.** `theorems/super_root_path.md` open point **(O1)**: for $q\in(0,1]$ and
$e_q<a<a_+(q)$, prove $D:=\partial_aV_a>0$ on the **forward** orbit $\{T_q(a,\tau):\tau\ge0\}$, which by
Prop. 2.6 there gives $\partial_aT_q(a,h)>0$ for every real $h>0$ (Thm. 2.8, currently **[NUMERICAL]** on the
unit window).

**Verdict of this file: (O1) is not closed.** What is delivered is (a) the translation-family route
(`super_root_path.md` Rem. 4.7(3)) carried out in full, which replaces the two-term propagation identity of
Thm. 2.8 by a **one-term** one and turns one of the two candidate sufficient conditions into a **theorem** on the
half $a>1$ (Thm. 2.6 below); (b) an **exact renormalised representation** of $D$ along the forward orbit
(Thm. 3.3) that reduces (O1) to a *single* inequality between two explicitly convergent quantities; (c) a proved
sub-window (Thm. 4.1); (d) the precise missing inequality, stated in the invariant quantity $D$, with
a scan out to both ends of the window.

**Referee round 1 (2026-08-27).** Revised after `theorems/base_monotonicity_REFEREE.md`. Changes: Prop. 2.8(1)
was **wrong** (it asserted an equivalence that contradicts `super_root_path.md` Prop. 2.6) and is corrected
below; Thm. 2.6's lower-half clause was over-scoped and is now restricted to $\mathcal O_+$; §5.1's margin
narrative was a sampling artefact and is replaced by the invariant statement in $D$ itself; the harness's
$\Sigma$ truncation was biased and is now adaptive, which improves the reported precisions by eleven digits;
two citations in §6.2 are corrected. The mathematical core (Prop. 2.2, Lemmas 2.3/2.4, Thm. 2.5, Cor. 2.7,
Prop. 2.8's boxes and items (2)–(3), Lemma 3.1, Thm. 3.3, Thms. 4.1/4.2, and Thm. 2.6 on the upper half)
survived the pass unchanged.

**Sources.** Read, not re-derived: `theorems/super_root_path.md` §2 (Props. 2.1, 2.2, 2.4, 2.6, 2.7,
Rem. 2.6a, Thm. 2.8) and §4.4/§4.7; `theorems/third_strip.md` §0–§3 (Lemma 1.1, Props. 1.2, 1.3, 2.3, 2.5,
Thm. 3.1); `theorems/third_strip_order.md` §2 (Prop. 2.1: the generator; $\eta'$ log-periodic, so no
regular-variation shortcut). **Numerics.** `tests/test_base_monotonicity.py` (mpmath, 25 dps; group 2b at 45 dps), reusing the
`Koenigs` harness of `tests/test_third_strip.py` through `tests/test_super_root_path.py`.
**Tags** as in `no_go.md`: **[PROVED]**, **[NUMERICAL]**, **[CITED]**, **[OPEN]**.

---

## 0. Conventions

As in `third_strip.md` §0: $\Phi_q(x)=(1-q)x+q\ln x$ on $X=\mathbb R_{>0}$, $\Phi_1=\ln$;
$f=f_{q,a}=\Phi_q^{-1}(\,\cdot\,\Phi_q(a))$; $e_q<a<a_+(q)$ so $\Phi_q(a)>0$, $f$ increasing and convex,
$L=L(q,a)\in(0,e)$ the principal fixed point, $\lambda=f'(L)\in(0,1)$; $\psi$ the Koenigs function
($\psi\circ f=\lambda\psi$, $\psi(L)=0$, $\psi'>0$ on the basin $J$), $T_q(a,h)=\psi^{-1}(\lambda^h\psi(1))$,
$V_a=\ln\lambda\cdot\psi/\psi'$ the generator (`super_root_path.md` Prop. 2.6), $D=\partial_aV_a$.

**The forward orbit.** $\mathcal O_+:=\{T_q(a,h):h\ge0\}$ is the closed interval with endpoints $1$ and $L$
(Prop. 2.5 of `third_strip.md`; $T_q(a,\cdot)$ is monotone in $h$ because $V_a$ has one sign there). It lies in
$(e_q,e)$: $L<e$ by Prop. 1.3 of `third_strip.md`, and $f(X)=(e_q,\infty)$ by Lemma 1.1 there, while $1>e_q$
for $q<1$ and $1=e_1$. Two halves: $a>1\Rightarrow 1<L$, $\mathcal O_+=[1,L]$, $V_a>0$ on $[1,L)$;
$e_q<a<1\Rightarrow L<1$, $\mathcal O_+=[L,1]$, $V_a<0$ on $(L,1]$. At $q=1$ only the first half exists.

---

## 1. The exact statement, and the reductions taken over

**Statement (A).** For $q\in(0,1]$, real $h>0$: $a\mapsto T_q(a,h)$ is strictly increasing on $(e_q,a_+(q))$.

Reductions **cited, not re-proved** (`super_root_path.md` §2):

1. **Prop. 2.2** — (A) holds for every integer $h\ge1$, for all $a>e_q$ (no Koenigs harness needed).
2. **Prop. 2.4(3)** — with $R(h)=\partial_aT_q(a,h)$: $R>0$ on $(0,\infty)\iff R>0$ on $(0,1]$.
3. **Prop. 2.6** — $R(h)=\int_0^hD(T_q(a,\tau))E(\tau,h)\,d\tau$, $E>0$; hence **$D>0$ on $\mathcal O_+$
   $\Rightarrow$ (A)**. The converse fails: the only necessary condition extracted is $D(1)\ge0$.
4. **Prop. 2.7** — $D(L)=\dfrac{-\ln\lambda}{1-\lambda}\cdot\dfrac{L\,\Phi_q'(a)}{\Phi_q'(L)}>0$.
5. **Rem. 2.6a** — $D$ changes sign strictly **below** $\mathcal O_+$, so (O1) *must* be confined to the forward
   orbit; and $h<0$ is genuinely excluded.
6. **Thm. 2.8** — the corrected propagation identity
   $D(f(y))=f'(y)D(y)+(\partial_af')(y)V_a(y)-V_a'(f(y))(\partial_af)(y)$: affine with positive coefficient
   $f'$, so it runs both ways, but neither inhomogeneous term has a fixed sign.

Everything below is about item 6: replacing that identity by one in which **only one inhomogeneous term
survives, with a computable sign**.

---

## 2. Route (1): the translation family, carried out

### 2.1 The coordinates

**Definition 2.1 (the coordinates).** For $y>e_q$ put $u:=\Phi_q(y)>0$ and $s:=\ln u=\ln\Phi_q(y)$; for $a>e_q$ put
$$\tau:=\ln\Phi_q(a),\qquad Q:=\ln\circ\Phi_q^{-1}\circ\exp .$$
$\tau$ is a strictly increasing real-analytic bijection $(e_q,\infty)\to\mathbb R$, and $s$ likewise on
$(e_q,\infty)$; both are **independent of the other variable**.

**Proposition 2.2 (the family is a pure translation family; PROVED).** In the coordinate $s$,
$$\boxed{\ f_{q,a}\ \text{ becomes }\ H_\tau(s)=Q(s)+\tau\ },\qquad
\partial_\tau H_\tau\equiv1,\qquad \partial_\tau H_\tau'\equiv0 ,$$
with $Q$ **independent of $a$**. The initial point of the strip is $\tau$-independent:
$s_0:=\ln\Phi_q(1)=\ln(1-q)$ for $q<1$ (and $s_0=-\infty$ at $q=1$, where the orbit is
$(-\infty,s^*]$). The fixed point is $s^*=\ln\Phi_q(L)$, $Q'(s^*)=\lambda$. At $q=1$, $Q=\exp$ exactly, so
the classical family is $H_\tau(s)=e^s+\tau$ with $\tau=\ln\ln a\in(-\infty,-1)$.

*Proof.* $\Phi_q(f(y))=y\Phi_q(a)$, i.e. $e^{H}=\Phi_q^{-1}(e^s)e^{\tau}$, i.e. $H=\ln\Phi_q^{-1}(e^s)+\tau$.
$\Phi_q(1)=1-q$; $\Phi_1=\ln$ gives $Q(s)=\ln\exp(e^s)=e^s$ and $\tau=\ln\ln a$, with $\ln a<1/e$ on the
window. $\square$

**Lemma 2.3 (closed forms for $Q',Q''$, and $Q''>0$ on the orbit; PROVED).** With $y=\Phi_q^{-1}(e^s)$,
$$Q'(s)=\frac{\Phi_q(y)}{y\,\Phi_q'(y)},\qquad
Q''(s)=\frac{\Phi_q(y)}{\Phi_q'(y)}\cdot\frac{q\bigl[(1-q)(2-\ln y)+q/y\bigr]}{y^{2}\Phi_q'(y)^{2}} .$$
Hence $Q'>0$ and — since $\Phi_q(y)>0$ for $y>e_q$ and $\mathcal O_+\subset(e_q,e)$ —
$$\boxed{\ Q''>0\ \text{ on }\ \{y>e_q:\ \ln y<2+\tfrac{q}{(1-q)y}\}\supset\mathcal O_+\ }$$
so $Q$ is strictly convex there and $Q'$ is strictly increasing; in particular $Q'(s)<\lambda$ for
$s<s^*$ and $Q'(s)>\lambda$ for $s>s^*$. At $q=1$ this reads $Q'=Q''=e^s=\ln y$.

*Proof.* $\frac{ds}{dy}=\Phi_q'/\Phi_q$ and $\frac{dy}{ds}=\Phi_q/\Phi_q'$. $Q'(s)=\frac{d}{ds}\ln y
=\frac1y\frac{dy}{ds}=\frac{\Phi_q(y)}{y\Phi_q'(y)}$ (this is Prop. 1.2 of `third_strip.md` at $y=L$:
$Q'(s^*)=\Phi_q(L)/(L\Phi_q'(L))=\lambda$). Then $Q''=\frac{d}{dy}\bigl[\Phi_q/(y\Phi_q')\bigr]\cdot\frac{dy}{ds}$,
and with $\Phi=\Phi_q$, $y\Phi'=(1-q)y+q$, $-y\Phi''=q/y$,
$$\frac{d}{dy}\frac{\Phi}{y\Phi'}=\frac{\Phi'(y\Phi'-\Phi)-y\Phi\Phi''}{y^2\Phi'^2}
=\frac{q\Phi'(1-\ln y)+q\Phi/y}{y^2\Phi'^2}
=\frac{q\bigl[(1-q)(2-\ln y)+q/y\bigr]}{y^2\Phi'^2},$$
using $y\Phi'-\Phi=q(1-\ln y)$ and $\Phi'(1-\ln y)+\Phi/y=(1-q)(2-\ln y)+q/y$. On $\mathcal O_+$, $y<e$ gives
$2-\ln y>1>0$. $\square$

**Lemma 2.4 (transport of signs between the coordinates; PROVED).** Let $v_\tau(s)$ be the generator of the
regular flow of $H_\tau$. Then $v_\tau(s)=V_a(y)\,\Phi_q'(y)/\Phi_q(y)$ and, at fixed $s$,
$$\partial_\tau v_\tau(s)=\frac{\Phi_q'(y)}{\Phi_q(y)}\cdot\frac{\Phi_q(a)}{\Phi_q'(a)}\cdot\partial_aV_a(y),$$
both prefactors being positive on the orbit. So **$D:=\partial_\tau v_\tau$ has the same sign as
$\partial_aV_a$**, and (O1) is: $D>0$ on the forward orbit in the $s$-coordinate.
**Notation warning (two overloads, both sign-preserving).** From here on $D$ means
$\partial_\tau v_\tau$, not the $\partial_aV_a$ of §0; and in Prop. 2.8 $R$ means $\partial_\tau\sigma(h)$,
not the $\partial_aT_q(a,h)$ of §1. By the display above the two pairs differ by strictly positive factors, so
every sign statement transfers verbatim; but a reader checking Lemma 3.1 against `super_root_path.md` Prop. 2.7
will find the two expressions differ by $L\Phi_q(a)/\Phi_q(L)$, which is $1$ *only* by the fixed-point equation
$\Phi_q(L)=L\Phi_q(a)$ (see the cross-check in Lemma 3.1). Also $v>0$ on $\mathcal O_+$
below $s^*$, $v<0$ above, $v(s^*)=0$, $v'(s^*)=\ln\lambda<0$.

*Proof.* Generators transform as vector fields under the $a$-independent change $s=\ln\Phi_q(y)$; the chain
rule and $\frac{da}{d\tau}=\Phi_q(a)/\Phi_q'(a)>0$ give the second display. The signs of $V_a=\ln\lambda\,\psi/\psi'$
follow from $\psi'>0$, $\psi(L)=0$ (`third_strip.md` Prop. 2.3). $\square$

### 2.2 The one-term propagation identity, and what it buys

**Theorem 2.5 (single-term transport; PROVED).** For every $s$ in the range of the coordinate, i.e. every
$y>e_q$ in the basin (for $e_q<a\le1$ the basin is all of $X$ and the $s$-chart covers only its part above
$e_q$ — everything used below lies on $\mathcal O_+$, well inside), with $H=H_\tau$,
$$\boxed{\ D\bigl(H(s)\bigr)=Q'(s)\,D(s)\;-\;v'\bigl(H(s)\bigr)\ }\tag{2.1}$$
and, independently of $D$,
$$\boxed{\ v'\bigl(H(s)\bigr)=v'(s)+\frac{Q''(s)}{Q'(s)}\,v(s)\ }\tag{2.2}$$

*Proof.* Julia's equation for the regular flow of $H$ is $v\circ H=H'\cdot v$ (`super_root_path.md` Prop. 2.6,
transported by Lemma 2.4). Differentiate it in $\tau$ at fixed $s$, using $\partial_\tau H\equiv1$ and
$\partial_\tau H'\equiv0$ (Prop. 2.2):
$D(H(s))+v'(H(s))\cdot1=H'(s)D(s)+0\cdot v(s)$, which is (2.1) with $H'=Q'$. Differentiating the same Julia
equation in $s$ gives $v'(H)H'=H''v+H'v'$, i.e. (2.2). $\square$

*Comparison with Thm. 2.8 of `super_root_path.md`.* That identity carries two inhomogeneous terms,
$(\partial_af')V_a$ and $-V_a'(f)(\partial_af)$, "neither of fixed sign". In the translation coordinate the
**first vanishes identically** ($\partial_\tau H'\equiv0$) and the second is normalised to $-v'(H(s))$
($\partial_\tau H\equiv1$). This is the whole gain of route (1), and it is exactly the statement that the
$q$-deformation and the height-interpolation commute (Rem. 4.7(3)). To be precise about the mechanism: the
term does not *vanish* in the $y$-coordinate, it is **reparametrised away** — $Q$ carries all the
$y$-dependence of the family and $\tau$ none, so $\partial_\tau H'\equiv0$ identically.

**Why route (2) — running the recursion *down* from $L$ — cannot work.** Read (2.1) backwards:
$D(s)=\bigl[D(H(s))+v'(H(s))\bigr]/Q'(s)$. On the upper half $v'(H(s))<\ln\lambda<0$ (Thm. 2.6), so knowing
$D(H(s))>0$ gives only $D(s)>v'(H(s))/Q'(s)<0$: no information. The recursion is affine with positive
coefficient and therefore runs in both directions, but the *sign* propagates only forwards. Cor. 2.7 is the
forward statement and must not be misread as an answer to route (2).

*(Numerics, group 2 of the test file, at 25 dps: (2.2) holds to $9\times10^{-23}$ and (2.1) to
$1.5\times10^{-15}$; at 45 dps (group 2b) they hold to $6.2\times10^{-44}$ and $4.6\times10^{-30}$, and
Thm. 3.3 to $2.3\times10^{-23}$. The
central difference used for $D$ is **not** the bottleneck — it is stable to $16$ printed digits across steps
$10^{-6},10^{-8},10^{-10},10^{-14}$ — the working precision is.)*

**Theorem 2.6 ($v'<\ln\lambda<0$ on the whole forward orbit when $a>1$; PROVED).** Let $q\in(0,1]$ and
$1<a<a_+(q)$, so $\mathcal O_+=[1,L]$ and $v>0$ on it below $s^*$. Then
$$v'(s)<\ln\lambda<0\qquad\text{for every }s<s^*\text{ in the basin,}$$
in particular on all of $\mathcal O_+\setminus\{L\}$; and $v$ is strictly decreasing there, so
$h\mapsto v(\sigma(h))$ is strictly decreasing from $v(s_0)$ to $0$. For $e_q<a<1$ the same argument gives the
**reverse** inequality $v'(s)>\ln\lambda$ **on $\mathcal O_+=[L,1]$** (and, more generally, wherever $Q''>0$,
i.e. $\ln y<2+\frac q{(1-q)y}$), and $v'$ is then genuinely positive for $a$ near $e_q$ (numerics below) —
the two halves are not symmetric.

**Domain caveat on the lower half (referee round 1).** For $e_q<a\le1$ the basin is all of $X$
(`third_strip.md` Lemma 2.1(2)), so $\{s>s^*\}$ reaches arbitrarily large $y$, where Lemma 2.3's sign
condition **fails**: $Q''$ changes sign at $y^*=8.3314$ ($q=0.5$), $y^*=7.4993$ ($q=0.1$), $y^*=14.032$
($q=0.9$) — the root of $(1-q)(2-\ln y)+q/y=0$. Beyond $y^*$ the monotonicity-of-$v'$ step is unavailable and
the theorem is **not** claimed. On $\mathcal O_+$ itself $y\le1<e$, so $Q''>0$ and the proof applies. No
violation of the *conclusion* $v'>\ln\lambda$ was found off the orbit out to $y=10^{12}$ (referee round 1,
`scratch/ref_bm_*.py`) — **[NUMERICAL]** beyond $\mathcal O_+$, **[PROVED]** on it.

*Proof.* On the upper half the domain is automatically safe: $\{s<s^*\}$ is $y\in(e_q,L)$ with $L<e$, so
$\ln y<1<2$ and Lemma 2.3 gives $Q''>0$ throughout — no extra hypothesis. By Lemma 2.4 $v>0$ for $s<s^*$; so (2.2) gives
$v'(H(s))>v'(s)$: $v'$ is strictly increasing along the forward orbit. Every $s<s^*$ in the basin has
$H^{\circ n}(s)\uparrow s^*$ ($H$ increasing, $s^*$ attracting), and $v'$ is continuous with $v'(s^*)=\ln\lambda$,
so $v'(s)<\lim_nv'(H^{\circ n}(s))=\ln\lambda$. For $s>s^*$, $v<0$ reverses the inequality in (2.2). $\square$

**Corollary 2.7 (the forward-propagation criterion; PROVED).** For $1<a<a_+(q)$: if $D\ge0$ at some point $s$ of
$\mathcal O_+$ then $D>-\ln\lambda>0$ at $H(s)$, and hence at every $H^{\circ n}(s)$, $n\ge1$. Consequently
$$D\ge0\ \text{on one fundamental domain }[\,s_0,H(s_0)\,]\ \Longrightarrow\ D>0\ \text{on all of }\mathcal O_+ .$$
*Proof.* (2.1) with $-v'(H(s))>-\ln\lambda>0$ (Thm. 2.6) and $Q'>0$. Every point of $\mathcal O_+$ beyond
$H(s_0)$ is $H^{\circ n}$ of a point of the fundamental domain. $\square$

This is the exact analogue, for $D$, of the unit-window reduction Prop. 2.4(3) — and it is **not** a way around
it: it moves the difficulty to the same one unit window. What follows does better than that.

### 2.3 The monotone-dependence question for the Abel coordinate, stated exactly

This is the form the card asks for: *how does the Abel/Koenigs coordinate of a translation family move with the
translation parameter?* Let $\alpha_\tau$ be the Abel function of $H_\tau$ ($\alpha_\tau\circ H_\tau=\alpha_\tau+1$;
$\alpha_\tau=\ln|\psi_\tau|/\ln\lambda$ in the Koenigs normalisation $\psi'(L)=1$), and put
$A(s):=\partial_\tau\alpha_\tau(s)$ at fixed $s$ (well defined up to an additive function of $\tau$ alone, which
cancels below).

**Proposition 2.8 (the Abel cocycle and the exact criterion; PROVED).**
$$\boxed{\ A(s)-A\bigl(H(s)\bigr)=\frac1{v(H(s))}\ },\qquad
A'=-\frac{D}{v^{2}},\qquad
\boxed{\ R(h)=v\bigl(\sigma(h)\bigr)\,\bigl[A(s_0)-A(\sigma(h))\bigr]\ }$$
where $\sigma(h)$ is the orbit and $s_0=\sigma(0)$ is base-independent (Prop. 2.2). Consequently:

1. **(A) at base $a$, for all real $h>0$, is *equivalent* to: $A(\sigma(h))<A(s_0)$ for every $h>0$ when
   $a>1$ (and $A(\sigma(h))>A(s_0)$ when $a<1$)** — i.e. $A\circ\sigma$ stays strictly on one side of its
   initial value. That is what the third box says, and it *is* an equivalence.
   **It is not the same as $A\circ\sigma$ being strictly monotone.** Since
   $\frac{d}{dh}A(\sigma(h))=A'v=-D/v$, strict monotonicity of $A\circ\sigma$ is exactly $D>0$ on
   $\mathcal O_+$, which is **sufficient but not necessary** for (A) — `super_root_path.md` Prop. 2.6, quoted
   in §1 item 3 ("the converse fails"). *(Referee round 1: the previous version of this item asserted the
   monotone form as the equivalence and called it stronger than the $D>0$ criterion; both were backwards.)*
   The useful content is the split: the *identity* is an equivalence, the *sign of $D$* is the convenient
   sufficient reading of it.
2. **Integer heights are free:** $A(s)-A(H^{\circ n}(s))=\sum_{k=1}^{n}1/v_k$, a sum of terms all of the sign of
   $v$, so $R(n)>0$ — `super_root_path.md` Prop. 2.2 in one line.
3. **The unit-window normalisation.** In the Abel coordinate $x$, with $\hat\chi=(D/v)\circ\Theta$ and
   $\Lambda=1/(v\circ\Theta)$, the cocycle is exactly $\int_x^{x+1}\hat\chi=\Lambda(x+1)$: **the mean of $\hat\chi$
   over every unit window is prescribed and has the right sign.** What is not prescribed is the mean over the
   *initial partial* window $[x_0,x_0+h]$, $h\in(0,1)$ — that, and only that, is the gap. (This is the exact
   analytic form of the wobble: adding a $1$-periodic function of mean zero to $\hat\chi$ preserves every
   constraint the functional equation imposes.)

*Proof.* Differentiate $\alpha_\tau(Q(s)+\tau)=\alpha_\tau(s)+1$ in $\tau$ at fixed $s$, using
$\partial_\tau H\equiv1$ and $\alpha_\tau'=1/v_\tau$. $A'=\partial_s\partial_\tau\alpha=\partial_\tau(1/v)=-D/v^2$.
For the third box, differentiate $\alpha_\tau(\sigma(h))=\alpha_\tau(s_0)+h$ in $\tau$ (legitimate by Lemma 2.3
of `super_root_path.md`) and use $\alpha'=1/v$ and $\partial_\tau s_0=0$. (2) is the cocycle telescoped. (3) is
(1) integrated over a unit window in $x$, $\Theta'=v\circ\Theta$. $\square$

*(Numerics: group 8 of the test file verifies the third box of Prop. 2.8 at $3$ values of $q$ and at least
$5$ bases each — those with $0.12<\lambda<0.93$, outside which $\partial_a\alpha_a$ is too ill-conditioned to
differentiate numerically — on both halves of the window; it also records that $A\circ\sigma$ is in fact
strictly *monotone* at every sampled orbit (the stronger $D>0$ reading, which implies but is not implied by
the equivalence in (1)), and that $\partial_a\psi_a(y)\ne0$ at every sampled point.)*

---

## 3. The exact renormalised representation of $D$ on the forward orbit

Write $\sigma(h):=\ln\Phi_q(T_q(a,h))$ for the orbit in the $s$-coordinate, $s_k:=H^{\circ k}(s)$,
$v_k:=v(s_k)$, and
$$D^\ast:=\frac{-\ln\lambda}{1-\lambda}>0 .$$

**Lemma 3.1 (the fixed-point constants; PROVED).**
$$D(s^*)=D^\ast,\qquad v''(s^*)=\frac{Q''(s^*)\,D^\ast}{\lambda},\qquad
\boxed{\ D'(s^*)=\frac{Q''(s^*)\,\bigl(1-\lambda+\ln\lambda\bigr)}{\lambda\,(1-\lambda)^{2}}\;<\;0\ }$$
(the sign because $1-\lambda+\ln\lambda<0$ for $\lambda\in(0,1)$ and $Q''(s^*)>0$, Lemma 2.3). Hence $D$ is
strictly decreasing through the fixed point: $D>D^\ast$ just below $s^*$ and $D<D^\ast$ just above.

*Proof.* $D(s^*)=D^\ast$ is (2.1) at $s=s^*$ ($v(s^*)=0$, $v'(s^*)=\ln\lambda$, $Q'(s^*)=\lambda$), i.e.
Prop. 2.7 of `super_root_path.md` in these coordinates. Differentiating (2.1) at $s=s^*$ makes the $D'$ terms
cancel and leaves $0=Q''(s^*)D^\ast-\lambda v''(s^*)$. For $D'(s^*)$, expand $v_\tau$ at $s^*(\tau)$ as
$v=\ln\lambda\,(s-s^*)+b_2(s-s^*)^2+\cdots$; the classical Schröder relation for the generator of
$H(s^*+z)=s^*+\lambda z+a_2z^2+\cdots$ gives $b_2=a_2D^\ast/\lambda$ with $a_2=Q''(s^*)/2$, and
$\partial_\tau$ at fixed $s$ gives $D'(s^*)=\dot\lambda/\lambda-2b_2\dot s^*$, where
$\dot s^*=1/(1-\lambda)$ (from $s^*=Q(s^*)+\tau$) and $\dot\lambda=Q''(s^*)\dot s^*$. Substituting and using
$1-D^\ast=(1-\lambda+\ln\lambda)/(1-\lambda)$ gives the box. $\square$

**Cross-check against `super_root_path.md` Prop. 2.7 (PROVED; referee round 1).** The two expressions for the
value at the fixed point are *not* literally the same object (Lemma 2.4's overload), and it is worth seeing
them agree. Prop. 2.7 gives $\partial_aV_a(L)=\frac{-\ln\lambda}{1-\lambda}\cdot\frac{L\Phi_q'(a)}{\Phi_q'(L)}$;
pushing it through Lemma 2.4,
$$D(s^*)=\frac{\Phi_q'(L)}{\Phi_q(L)}\cdot\frac{\Phi_q(a)}{\Phi_q'(a)}\cdot
\frac{-\ln\lambda}{1-\lambda}\cdot\frac{L\Phi_q'(a)}{\Phi_q'(L)}
=\frac{-\ln\lambda}{1-\lambda}\cdot\frac{L\,\Phi_q(a)}{\Phi_q(L)}=D^\ast,$$
the last step **only** because $\Phi_q(L)=L\Phi_q(a)$ is the fixed-point equation. So the two derivations of
the fixed-point value are genuinely independent and agree.

**Definition 3.2 (the defect $\varepsilon$; the series identity for $\delta$ is PROVED).** $\displaystyle\varepsilon(s):=D^\ast\bigl(Q'(s)-1\bigr)-v'\bigl(H(s)\bigr)
=D^\ast\bigl(Q'(s)-\lambda\bigr)+\delta\bigl(H(s)\bigr)$, where
$\displaystyle\delta(t):=\ln\lambda-v'(t)=\sum_{j\ge0}\frac{Q''(t_j)}{Q'(t_j)}\,v(t_j)$
(the series converges geometrically; it is (2.2) telescoped, and $\delta>0$ below $s^*$, $<0$ above).
$\varepsilon$ vanishes to **second** order at $s^*$: $\varepsilon(s^*)=\varepsilon'(s^*)=0$ (the first because
$D^\ast(\lambda-1)=\ln\lambda$ exactly, the second by $v''(s^*)=Q''(s^*)D^\ast/\lambda$). **Convention:**
$\Sigma(s^*):=0$ and $\Xi(s^*):=\Xi_\infty$, so that Thm. 3.3 and (M) below are well posed at $s=s^*$, where
the defining quotient is $0/0$.

**Theorem 3.3 (exact representation; PROVED).** For every $s$ in the basin, $s\neq s^*$,
$$\boxed{\ D(s)=D^\ast+v(s)\,\Xi(s),\qquad
\Xi(s)=\Xi_\infty-\Sigma(s),\quad
\Xi_\infty=\frac{D'(s^*)}{\ln\lambda},\quad
\Sigma(s)=\sum_{k\ge1}\frac{\varepsilon(s_{k-1})}{v_k}\ }$$
the series converging geometrically with ratio $\lambda$ (numerator $O(\lambda^{2k})$, denominator
$\Theta(\lambda^{k})$), so a truncation after $N$ terms costs $O(\lambda^N)$ — which is why the harness must
choose $N$ adaptively (referee round 1: a fixed $N=45$ is not enough near $a_+(q)$, and since
$\varepsilon\ge0$, $v>0$ on the upper half **every dropped term is positive**, so truncation systematically
*under*-estimates $\Sigma$), and
$$\Xi_\infty=\frac{Q''(s^*)\,(1-\lambda+\ln\lambda)}{\lambda\,(1-\lambda)^{2}\,\ln\lambda}\;>\;0 .$$

*Proof.* Put $\chi:=D/v$. Dividing (2.1) by $v(H(s))=Q'(s)v(s)$ gives
$\chi(H(s))-\chi(s)=-\dfrac{v'}{v}(H(s))$. In the Abel coordinate $x$ ($\alpha\circ H=\alpha+1$,
$\Theta:=\alpha^{-1}$, $\Theta'=v\circ\Theta$) write $\hat\chi(x)=\chi(\Theta(x))$ and
$\Lambda(x)=1/v(\Theta(x))$, so that $\Lambda'=-(v'/v)\circ\Theta$ and the relation is
$\hat\chi(x+1)-\hat\chi(x)=\Lambda'(x+1)$. Set $\Xi:=\hat\chi-D^\ast\Lambda=(D\circ\Theta-D^\ast)/(v\circ\Theta)$.
Then
$$\Xi(x+k)-\Xi(x+k-1)=\Lambda'(x+k)-D^\ast\bigl[\Lambda(x+k)-\Lambda(x+k-1)\bigr]
=\frac{\varepsilon(\Theta(x+k-1))}{v(\Theta(x+k))},$$
using $\Lambda(x+k)/\Lambda(x+k-1)=1/Q'(\Theta(x+k-1))$ (Julia) and Definition 3.2. As $x\to\infty$,
$\Theta\to s^*$ and $\Xi\to D'(s^*)/\ln\lambda$ by Lemma 3.1 (L'Hôpital: numerator and denominator both vanish
simply). Summing the increments from $x$ to $\infty$ gives $\Xi(x)=\Xi_\infty-\Sigma$, and
$D=D^\ast+v\,\Xi$ is the definition of $\Xi$ read backwards. Convergence: $\varepsilon$ has a double zero at
$s^*$ and $s_k-s^*=\Theta(\lambda^k)$. $\square$

*(Numerics: Thm. 3.3 reproduces a finite-difference $D$ to 9–10 significant digits at 14 points
$(q,a,s)$ spanning both halves and $q=1$; group 4 of the test file.)*

---

## 4. What is proved

**Theorem 4.1 (a genuine sub-window: base-monotonicity near the diagonal $a=1$; PROVED).** Fix $q\in(0,1)$.
There is $\epsilon_q>0$ such that for every $a$ with $|a-1|<\epsilon_q$ (necessarily inside $(e_q,a_+(q))$),
$$\partial_aV_a>0\ \text{ on the whole forward orbit }\mathcal O_+(a),\qquad\text{hence}\qquad
\partial_aT_q(a,h)>0\ \ \text{for every real }h>0 .$$

*Proof.* By Lemma 2.3 of `super_root_path.md`, $(a,y)\mapsto\psi_a(y)$ — hence $V_a$, hence
$\partial_aV_a$ — is real-analytic, in particular continuous, on
$\Omega=\{(a,y):e_q<a<a_+(q),\,y\in J_a\}$, and $\Omega$ is open. At $a=1$ one has $\Phi_q(1)=1-q=1\cdot\Phi_q(1)$,
so $L(1)=1$ and $\lambda(1)=1-q$ (`third_strip.md` Prop. 1.3); the forward orbit degenerates to the single point
$\{1\}=\{L(1)\}$, and Prop. 2.7 of `super_root_path.md` gives
$$\partial_aV_a(y)\big|_{(a,y)=(1,1)}=D(L)\big|_{a=1}=\frac{-\ln(1-q)}{q}\cdot\frac{1\cdot\Phi_q'(1)}{\Phi_q'(1)}
=\frac{-\ln(1-q)}{q}>0 .$$
By continuity there are $\rho,\epsilon>0$ with $\partial_aV_a(y)>0$ on
$N=\{|a-1|<\epsilon\}\times\{|y-1|<\rho\}\subset\Omega$. The map $a\mapsto L(a)$ is continuous with $L(1)=1$
(`third_strip.md` Prop. 1.3(i)), and $\mathcal O_+(a)$ is the closed interval with endpoints $1$ and $L(a)$
(§0); so choose $\epsilon_q\le\epsilon$ with $|L(a)-1|<\rho$ whenever $|a-1|<\epsilon_q$. Then
$\mathcal O_+(a)\subset(1-\rho,1+\rho)$ and $\partial_aV_a>0$ on it. Prop. 2.6 of `super_root_path.md` converts
this into $R(h)>0$ for all $h>0$. $\square$

**Remarks on Thm. 4.1 (referee round 1).**
1. **$a=1$ is an ordinary hyperbolic base, not a degenerate one.** For $q\in(0,1)$, $e_q<1<a_+(q)$,
   $\Phi_q(1)=1-q>0$, $L(1)=1$ and $\lambda(1)=\Phi_q(1)/\Phi_q'(1)=1-q\in(0,1)$: regime (A) throughout. What
   degenerates at $a=1$ is only the **orbit**, $\mathcal O_+(1)=\{1\}=\{L(1)\}$ — a single point — not the
   dynamics.
2. **"for all real $h>0$" needs no uniformity argument.** $\mathcal O_+(a)$ is *closed* (it contains its limit
   point $L(a)$) and sits inside the fixed open box $N$, so $\inf_{\mathcal O_+}\partial_aV_a>0$ by continuity
   on a compact set; the $h\to\infty$ end is the easiest point, not the hardest.
3. **$\epsilon_q$ is non-effective, and collapses as $q\uparrow1$.** The proof is a bare
   compactness/continuity argument, so it yields no modulus — an effective version would need precisely the
   kind of bound that (M) is missing. And $\epsilon_q$ is *not* uniform in $q$: as $q\uparrow1$ the point
   $a=1$ becomes $e_1$, where $\lambda\to0$ and $D^\ast\to\infty$, so Thm. 4.1 is a family of sub-windows
   shrinking to nothing in the classical limit. (Numerically the sign of $D$ survives across the *whole*
   window at every $q$ sampled — §5.1 — but that is [NUMERICAL], not this theorem.)

**Theorem 4.2 (the upper half reduces to one scalar inequality; PROVED).** Let $q\in(0,1]$ and
$1<a<a_+(q)$, so $v>0$ on $\mathcal O_+\setminus\{L\}$. Then, with the notation of Thm. 3.3,
$$D\ \ge\ D^\ast>0\ \text{ on }\mathcal O_+\quad\Longleftrightarrow\quad \Xi\ge0\ \text{ on }\mathcal O_+
\quad\Longleftrightarrow\quad \Sigma(s)\ \le\ \Xi_\infty\ \ \text{for all }s\in\mathcal O_+ ,$$
— this last is (M$\uparrow$) of §5 — and any one of them implies statement (A) at that $a$, for every real
$h>0$. Moreover
$$D>0\ \text{ on }\mathcal O_+\quad\Longleftrightarrow\quad
\Sigma(s)<\Xi_\infty+\frac{D^\ast}{v(s)}\ \ \text{for all }s\in\mathcal O_+ ,$$
which is strictly weaker. On the lower half $e_q<a<1$ (where $v<0$) the criterion reverses to
$$D>0\ \text{ on }\mathcal O_+\quad\Longleftrightarrow\quad
|v(s)|\,\bigl(\Xi_\infty-\Sigma(s)\bigr)\ <\ D^\ast\ \ \text{for all }s\in\mathcal O_+ ,$$
which is (M$\downarrow$). (Throughout, $\Sigma(s^*):=0$, $\Xi(s^*):=\Xi_\infty$ — Def. 3.2.)

*Proof.* Immediate from $D=D^\ast+v\Xi$ (Thm. 3.3), the sign of $v$ (Lemma 2.4), $\Xi_\infty>0$, and
Prop. 2.6 of `super_root_path.md`. $\square$

**Remark 4.3 (why this is a real reduction, and where it still stops; PROVED statements, informal reading).** $\Xi_\infty$ is a *closed-form
elementary function of $\lambda$ and $Q''(s^*)$* (Lemma 3.1, Lemma 2.3) — no Koenigs function enters it — and
$\Sigma$ is a geometrically convergent series whose terms are built from $Q',Q'',v,v'$ at orbit points, so it
can be evaluated with rigorous truncation error rather than sampled. What is still missing is a *bound* on
$\Sigma$: its terms $\varepsilon(s_{k-1})/v_k$ are $O(\lambda^k)$ only because $\varepsilon$ has a **double**
zero at $s^*$, i.e. because of an exact cancellation between $D^\ast(Q'-\lambda)<0$ and $\delta(H(s))>0$ inside
Definition 3.2 (both are $\Theta(\lambda^{k})$ separately). Bounding the two pieces separately makes the sum
diverge; $\varepsilon$ measures the *second-order* departure of the orbit from the linear model
$H(s)=s^*+\lambda(s-s^*)$, for which $\varepsilon\equiv0$, $\Sigma\equiv0$, $D\equiv D^\ast$. That is the exact
technical gap.

---

## 5. The missing inequality, and what a proof should target

**Missing inequality (M) — [OPEN].** *For $q\in(0,1]$ and $e_q<a<a_+(q)$, there is $c>0$ with*
$$\boxed{\ D(s)\ \ge\ c\ >\ 0\qquad\text{for every }s\in\mathcal O_+\ }\tag{M}$$
*(equivalently, by Lemma 2.4, $\partial_aV_a>0$ on the forward orbit — which is (O1) itself).* Through the
exact representation of Thm. 3.3, $D=D^\ast+v\,(\Xi_\infty-\Sigma)$, this is a statement about the single
scalar $\Sigma(s)=\sum_{k\ge1}\varepsilon(H^{\circ(k-1)}s)/v(H^{\circ k}s)$ (Def. 3.2, $\Sigma(s^*):=0$), with
$\Xi_\infty=\frac{Q''(s^*)(1-\lambda+\ln\lambda)}{\lambda(1-\lambda)^2\ln\lambda}>0$ and
$D^\ast=\frac{-\ln\lambda}{1-\lambda}$ both in closed form. Two convenient **sufficient** forms:

* **(M$\uparrow$)** upper half $1<a<a_+(q)$: $\ \Sigma(s)\le\Xi_\infty$ on $\mathcal O_+$, which gives the
  stronger $D\ge D^\ast>0$;
* **(M$\downarrow$)** lower half $e_q<a<1$: $\ |v(s)|\,(\Xi_\infty-\Sigma(s))<D^\ast$ on $\mathcal O_+$, which
  gives $D>0$.

By Thm. 4.2 either implies statement (A) for all real $h>0$ at that base. By Prop. 2.4(3) of
`super_root_path.md` it is enough to have (M$\uparrow$) on **one fundamental domain** $[s_0,H(s_0)]$
*provided* $\varepsilon\ge0$ on $\mathcal O_+$ (which makes $\Xi$ non-decreasing along the discrete orbit);
$\varepsilon\ge0$ is itself **[NUMERICAL]** (group 6, and B3 of §7). Note that (M$\downarrow$) cannot be
attacked by Cor. 2.7 at all: Thm. 2.6 gives $v'>\ln\lambda$ there, and numerically $v'>0$ near $a=e_q$, so the
inhomogeneous term of (2.1) has the **wrong sign** on that half.

**Why (M) is stated in $D$ and not in a ratio (referee round 1).** The normalised quantities
$\Xi/\Xi_\infty=1-\Sigma/\Xi_\infty$ (upper) and $D/D^\ast$ (lower) both **tend to $0$ at the respective ends
of the window, for normalisation reasons alone**, while $D$ itself does not:
* as $\lambda\uparrow1$ ($a\uparrow a_+(q)$), $1-\lambda+\ln\lambda=-\tfrac12(1-\lambda)^2+O((1-\lambda)^3)$
  gives $\Xi_\infty\sim\dfrac{Q''(s^*)}{2(1-\lambda)}\to\infty$, whereas $D-D^\ast=v\,\Xi$ stays $O(1)$; so
  $\Xi/\Xi_\infty\to0$ **linearly in $1-\lambda$** (measured slope $\approx1.84$ at $h=\tfrac12$, $\approx1.3$
  at the worst orbit point of the scan, $q=1$);
* as $a\downarrow e_q$, $D^\ast=\frac{-\ln\lambda}{1-\lambda}\to\infty$ while $\min_{\mathcal O_+}D$ tends to a
  positive constant, so $D/D^\ast\sim\min D/|\ln\lambda|\to0$ logarithmically.

So a proof should target $D$ (or $D-D^\ast$), not a ratio: **§5.1 shows $\min_{\mathcal O_+}D\approx0.87$–$1.2$
uniformly out to both ends**, and in that invariant the two ends are the *comfortable* part of the window.

**What would close (M$\uparrow$).** A bound $\varepsilon(s)\le c\,(s^*-s)^2$ with $c$ small enough relative to
$\Xi_\infty$; equivalently, a second-order comparison of the orbit with its linearisation at $s^*$, for which
$\varepsilon\equiv0$, $\Sigma\equiv0$, $D\equiv D^\ast$. Remark 4.3 explains why the naive term-by-term bounds
fail. Do **not** attempt a regular-variation argument on the Koenigs data: `third_strip_order.md` Prop. 3.4(2)
shows the relevant $\eta'$ is log-periodic, not convergent.

### 5.1 Extended scan to both window ends (NUMERICAL)

$\Xi$ computed as $(D-D^\ast)/v$ (no truncation), $D$ by central differences in $\tau$; bases at fractions $t$
of $(e_q,a_+(q))$; orbit heights $h\in\{0,0.05,0.25,0.5,1,2,4,8\}$ ($h=0$ dropped at $q=1$); dps 25, and the
figures below are unchanged at dps 30. Columns are the worst value over the heights.

| $q$ | $t$ | $a$ | $\lambda$ | $\Xi/\Xi_\infty$ (upper) | $D/D^\ast$ (lower) | $\min D$ |
|---|---|---|---|---|---|---|
| 0.5 | $10^{-6}$ | 0.56714392 | $6.25\times10^{-7}$ | — | **0.0606** | 0.8657 |
| 0.5 | 0.001 | 0.56776828 | 0.000625 | — | 0.118 | 0.8714 |
| 0.5 | 0.5 | 0.87963877 | 0.33771 | — | 0.8057 | 1.3206 |
| 0.5 | 0.999 | 1.1915093 | 0.97809 | 0.1479 | — | 1.0830 |
| 0.5 | 0.99999 | 1.192128 | 0.99787 | **0.01625** | — | 1.0822 |
| 0.9 | $10^{-6}$ | 0.90439608 | $4.80\times10^{-7}$ | — | 0.0657 | 0.9561 |
| 0.9 | 0.5 | 1.1443387 | 0.27700 | 0.8665 | — | 1.7756 |
| 0.9 | 0.99999 | 1.384277 | 0.99642 | 0.00658 | — | 1.1068 |
| 1 | $10^{-6}$ | 1.0000004 | $4.45\times10^{-7}$ | 1.0000 | — | 14.626 |
| 1 | 0.5 | 1.2223339 | 0.26051 | 0.8053 | — | 1.8190 |
| 1 | 0.999 | 1.4442232 | 0.95964 | 0.05166 | — | 1.1141 |
| 1 | 0.99999 | 1.4446634 | 0.99591 | **0.00527** | — | 1.1127 |
| 0.1 | $10^{-6}$ | 0.18655823 | $8.50\times10^{-7}$ | — | **0.0646** | 0.9022 |
| 0.1 | 0.99999 | 1.0368457 | 0.99915 | 0.05398 | — | 1.0339 |

**Reading.** The two ratios fall to $0$ at the ends, as the asymptotics above predict — the earlier version of
this file quoted "worst margins $0.191$ / $0.177$" from a scan that stopped at $t\in[0.01,0.99]$, and glossed
them as bounded away from $0$; **both statements were sampling artefacts and are withdrawn.** The invariant
quantity is well behaved: over this extended scan
$$\min_{\mathcal O_+}D\ \in\ [\,0.866,\ 14.6\,],\qquad\text{worst }0.8657\ (q=0.5,\ a\downarrow e_q),$$
and on the upper half $D\ge D^\ast$ throughout, with $D/D^\ast\in[1.03,1.11]$ at the parabolic end
$t=1-10^{-5}$ (worst orbit point; $D^\ast\to1$ there). So (O1) is in no numerical danger at either end; what
is missing is a *bound*, and the quantity to bound is $D$.

*(Group 6 of the test file runs the same scan on a coarser grid inside the window, additionally checks
$\varepsilon\ge0$ and $D>0$ pointwise, and cross-checks $\Xi_\infty-\Sigma$ against $(D-D^\ast)/v$; group 6b
is the table above, at the two extreme fractions $t=10^{-6}$ and $t=1-10^{-5}$ for four values of $q$
including $q=0.1$.)*

---

## 6. The classical case $q=1$

**6.1 What the argument here gives at $q=1$ [PROVED].** The classical window $1<a<e^{1/e}$ lies **entirely in
the upper half** $a>1$ ($e_1=1$), and $Q=\exp$ exactly (Prop. 2.2), so $Q'=Q''=e^s=\ln y$ and
$Q''(s^*)=Q'(s^*)=\lambda=\ln L$, where $L=a^L$ is the lower fixed point. Hence, for regular (Koenigs)
tetration:

* the base family is $H_\tau(s)=e^s+\tau$, $\tau=\ln\ln a\in(-\infty,-1)$, acting on $s=\ln\ln y$, and
  $\partial_aT_1(a,h)>0$ for all real $h>0$ **iff** the regular iterates of $s\mapsto e^s+\tau$ increase in
  $\tau$ for every positive time;
* $v'(s)<\ln\lambda<0$ on the whole forward orbit (Thm. 2.6) — so the *hypothesis* of the propagation
  criterion Cor. 2.7 holds unconditionally in the classical case; its base case on one fundamental domain is
  still needed, and at $q=1$ that domain is the unbounded $s$-interval $(-\infty,\ln\ln a]$ ($y\in(1,a]$);
* $D(s^*)=\dfrac{-\ln\lambda}{1-\lambda}$, $\;D'(s^*)=\dfrac{1-\lambda+\ln\lambda}{(1-\lambda)^2}<0$,
  $\;\Xi_\infty=\dfrac{1-\lambda+\ln\lambda}{(1-\lambda)^{2}\ln\lambda}>0$ — all elementary in $\lambda=\ln L$;
* (M$\uparrow$) becomes: $\Sigma(s)\le\dfrac{1-\lambda+\ln\lambda}{(1-\lambda)^{2}\ln\lambda}$ on $[1,L]$.

So the argument **covers the classical case exactly as far as it covers the deformed one** — it reduces it to
(M), and no further. Thm. 4.1 (the proved sub-window) does *not* transfer to $q=1$: its diagonal point $a=1$ is
the endpoint $e_1$ there, where $\lambda\to0$ and $D^\ast\to\infty$; and by Remark 3 after Thm. 4.1 the
sub-window shrinks to nothing *continuously* as $q\uparrow1$, so the classical case is not merely uncovered
but is the limit in which that theorem is weakest. (Numerically it is the opposite: at $q=1$ the whole window
is comfortable, $\min_{\mathcal O_+}D\ge1.11$ at the parabolic end and $\to\infty$ as $a\downarrow1$ —
§5.1.)

**6.2 What is in the literature [CITED, with a caveat].** Two searches (see the source list below) located, for
$1<b<e^{1/e}$: the regular/Koenigs construction and its uniqueness theory (Szekeres 1958 for regular iteration
of real functions; Kuczma–Choczewski–Ger, *Iterative Functional Equations*, CUP 1990, ch. on regular iteration,
for the general theory and for dependence of the Abel/Schröder function on parameters); Walker's
infinitely-differentiable super-exponentials (Math. Comp. 57 (1991) 723–733); Hooshmand's *uxp* and its
convexity-based uniqueness (Integral Transforms Spec. Funct. 17 (2006) 549–558) — the contrast with raw-coordinate
convexity is already recorded in `third_strip.md` §7.1; the Kouznetsov–Trappmann uniqueness criterion for
holomorphic super-logarithms and their survey *5+ methods for real analytic tetration* (2010); the two regular
super-exponentials at $b=e^{1/e}$ (Trappmann–Kouznetsov, arXiv:1105.4735); and, for the **complementary** regime, Paulsen–Cowgill,
*Solving $F(z+1)=b^{F(z)}$ in the complex plane*, Adv. Comput. Math. 43 (2017) 1261–1282, whose scope is
**$b>e^{1/e}$** (real bases *outside* the Shell–Thron region): it gives conditions forcing Kneser's solution to
be the unique one, answering a Trappmann–Kouznetsov conjecture, plus a $10^{-50}$-accurate numerical method.
Paulsen, *Tetration for complex bases*, Adv. Comput. Math. (2019), extends those uniqueness conditions to
complex $b$ by continuing Kneser's solution in $b$, and does treat bases inside the Shell–Thron region — with
the explicit proviso that $b$ is **not on the boundary** of that region. What these two establish is
analyticity in $z$ together with continuation **in $b$**; that is weaker than "holomorphic dependence of the
tetrational on the base", and the previous version of this file over-claimed it as holding "across the
Shell–Thron boundary" (referee round 1).

**Honest status.** Dependence on the base is treated in that literature as a *regularity* question
(continuity/holomorphy), which is what `super_root_path.md` Lemma 2.3 also gives here. I did **not** locate a
statement, let alone a proof, of *strict monotonicity in the base at fixed non-integer real height* for regular
tetration on $1<b<e^{1/e}$. That is a statement about two searches, not a proof of absence: the claim
"$b\mapsto{}^{h}b$ is increasing" is folklore-obvious for integer $h$ (it is `super_root_path.md` Prop. 2.2) and
may well appear as an unproved aside in the tetration-forum literature. **[OPEN as far as located]**, and this
file does not close it either.

**Sources.** (Descriptions corrected in referee round 1; scopes as stated in the abstracts.)
[Trappmann–Kouznetsov, *Uniqueness of holomorphic superlogarithms*](http://eretrandre.org/rb/files/Trappmann2009_82.pdf) ·
[Trappmann–Kouznetsov, *5+ methods for real analytic tetration*](https://www.semanticscholar.org/paper/5+-methods-for-real-analytic-tetration-Trappmann-Kouznetsov/fd21ac0be8deaa126a45849935bacd4cef2b7144) ·
[Trappmann–Kouznetsov, *Computation of the two regular super-exponentials to base $\exp(1/e)$*](https://arxiv.org/pdf/1105.4735) ·
[Paulsen–Cowgill, *Solving $F(z+1)=b^{F(z)}$ in the complex plane*](https://link.springer.com/article/10.1007/s10444-017-9524-1) ·
[Paulsen, *Tetration for complex bases*](https://www.researchgate.net/publication/325532999_Tetration_for_complex_bases) ·
[*Exploring tetration in the complex plane*](https://arch.astate.edu/cgi/viewcontent.cgi?article=1561&context=all-etd)

---

## 7. Summary, and what remains open

**Proved here.**
* **Prop. 2.2 / Lemma 2.3.** The base family is the translation family $H_\tau=Q+\tau$ in $s=\ln\Phi_q(y)$,
  $\tau=\ln\Phi_q(a)$, with $Q=\ln\circ\Phi_q^{-1}\circ\exp$ fixed ($Q=\exp$ at $q=1$) and the starting point
  $s_0=\ln(1-q)$ **independent of the base**; closed forms $Q'=\Phi_q(y)/(y\Phi_q'(y))$,
  $Q''=\frac{\Phi_q}{\Phi_q'}\cdot\frac{q[(1-q)(2-\ln y)+q/y]}{y^2\Phi_q'^2}$, and $Q''>0$ on the forward orbit.
* **Thm. 2.5.** The **one-term** propagation identity $D(H(s))=Q'(s)D(s)-v'(H(s))$ — Thm. 2.8 of
  `super_root_path.md` with the first inhomogeneous term identically zero and the second normalised — plus
  $v'(H(s))=v'(s)+\frac{Q''}{Q'}v(s)$.
* **Thm. 2.6.** $v'<\ln\lambda<0$ for every $s<s^*$ in the basin whenever $a>1$ (the domain is automatically
  inside $\{Q''>0\}$ because $L<e$); and, **on $\mathcal O_+$ only**, $v'>\ln\lambda$ — sometimes $>0$ — when
  $a<1$. This settles the sign of the surviving inhomogeneous term on the upper half, and shows the problem is
  genuinely one-sided. It also explains why route (2) fails (§2.2).
* **Cor. 2.7.** On the upper half, $D\ge0$ on one fundamental domain $\Rightarrow$ $D>0$ on the whole forward
  orbit.
* **Prop. 2.8.** The Abel cocycle $A(s)-A(H(s))=1/v(H(s))$, $A'=-D/v^2$, and the identity
  $R(h)=v(\sigma(h))[A(s_0)-A(\sigma(h))]$, whence (A) $\iff$ $A\circ\sigma$ stays strictly on one side of
  $A(s_0)$ — an equivalence; strict *monotonicity* of $A\circ\sigma$ is the strictly stronger $D>0$, which is
  sufficient but not necessary. Integer heights fall out in one line; the unit-window mean of $D/v$ is
  prescribed by the cocycle, the *initial partial* window is not.
* **Lemma 3.1.** $D(s^*)=D^\ast=\frac{-\ln\lambda}{1-\lambda}$ (independently equal to Prop. 2.7 of
  `super_root_path.md` pushed through Lemma 2.4 — the two differ by $L\Phi_q(a)/\Phi_q(L)$, which is $1$ by the
  fixed-point equation: a genuine cross-check),
  $v''(s^*)=Q''(s^*)D^\ast/\lambda$, and the new $D'(s^*)=\frac{Q''(s^*)(1-\lambda+\ln\lambda)}{\lambda(1-\lambda)^2}<0$.
* **Thm. 3.3.** The exact renormalised representation $D=D^\ast+v\cdot(\Xi_\infty-\Sigma)$ with $\Xi_\infty$
  elementary and $\Sigma$ geometrically convergent.
* **Thm. 4.1.** For each $q\in(0,1)$ there is $\epsilon_q>0$ with base-monotonicity for all real $h>0$ on
  $|a-1|<\epsilon_q$ — the sharpest *unconditional* statement in this file; $\epsilon_q$ is non-effective and
  collapses as $q\uparrow1$.
* **Thm. 4.2.** The reduction of (O1) to the single inequality (M), with the two sufficient forms
  (M$\uparrow$) / (M$\downarrow$).

**Numerical, not proved.** (M) itself — over the extended scan of §5.1, out to $t=10^{-6}$ and $t=1-10^{-5}$,
$\min_{\mathcal O_+}D\ge0.866$ and $D\ge D^\ast$ throughout the upper half; the normalised ratios
$\Xi/\Xi_\infty$ and $D/D^\ast$ do fall to $0$ at the two window ends, but for normalisation reasons only
(§5). $\varepsilon\ge0$ on the upper-half orbit (group 6: $\min\varepsilon>0$ at every sampled point, the
smallness reflecting the double zero at $s^*$). $D>0$ at every sampled orbit point and $R(h)>0$ for
$h\in(0,1]$ (group 7). $v'>\ln\lambda$ off $\mathcal O_+$ on the lower half, out to $y=10^{12}$
(referee round 1) — the *conclusion* of Thm. 2.6's lower-half clause survives well beyond where its *proof*
reaches. The size of $\epsilon_q$ in Thm. 4.1 (numerically the whole window, not a small neighbourhood).

**Cited.** §6.2: uniqueness of Kneser's solution and continuation in the base for $b>e^{1/e}$
(Paulsen–Cowgill 2017) and for complex $b$ off the Shell–Thron boundary (Paulsen 2019), regular
iteration and parameter dependence (Szekeres 1958; Kuczma–Choczewski–Ger 1990), uniqueness criteria
(Trappmann–Kouznetsov 2010; Walker 1991; Hooshmand 2006).

**Open.**
* **(B1)** = (M$\uparrow$). Prove $\Sigma\le\Xi_\infty$ on the forward orbit for $1<a<a_+(q)$. This closes
  (O1) and Thm. 2.8 of `super_root_path.md` on the upper half, including the entire classical case $q=1$.
* **(B2)** = (M$\downarrow$). The lower half $e_q<a<1$, where the propagation criterion has the wrong sign and
  the binding point is $y=1$ rather than $y=L$. A closed form or a lower bound for $D$ at $y=1$ would settle it.
* **(B3)** Is $\varepsilon\ge0$ on the upper-half forward orbit? (No counterexample at any sampled point,
  down to $\varepsilon\sim10^{-26}$ near $s^*$.) It is the second-order departure of $H$ from
  its linearisation at $s^*$; proving it would reduce (M$\uparrow$) to one fundamental domain.
* **(B5)** *(new, referee round 1)* Does $v'>\ln\lambda$ hold on the lower half **off** $\mathcal O_+$, where
  $Q''<0$ ($y>y^*\approx8.33$ at $q=0.5$)? Numerically yes out to $y=10^{12}$; the proof of Thm. 2.6 does not
  reach there. Not needed for (O1), but it would tidy the statement.
* **(B4)** Is base-monotonicity of regular tetration at non-integer real height stated anywhere in the
  classical literature? (§6.2: not located.)

### Test output

(the per-base tables of groups 6 and 6b are elided here; group 6b's is §5.1)

```
test_base_monotonicity.py  (card e6778c2d, theorems/base_monotonicity.md), dps=25
  1  Prop 2.2 / Lemma 2.3: H_tau = Q+tau, Q'=Phi/(yPhi'), Q''>0 closed form, Q=exp at q=1  (36 points, 3 q x 3 a)
  2  Thm 2.5 at 25 dps: (2.1) one-term transport max resid 1.5e-15 (limited by the working precision, not by the difference quotient -- see group 2b); (2.2) v' identity max resid 9.09e-23  (27 points)
  2b at 45 dps: (2.1) resid <= 4.56e-30, (2.2) <= 6.22e-44, Thm 3.3 rel <= 2.32e-23 (3 points); the central difference for D agrees to rel. 5.38e-15 across steps 1e-6..1e-14, so it is NOT the bottleneck
  3  Thm 2.6: a>1 half v'-ln(lam) < 0 everywhere (max -5.89); a<1 half v'-ln(lam) > 0 everywhere (max 4.67), with v' itself POSITIVE at 1 sampled points -- the propagation criterion is genuinely one-sided
  4  Lemma 3.1: rel. errors  D(s*)=D* 1.81e-17 | v''(s*)=Q''(s*)D*/lam 4.59e-25 | D'(s*) closed form 2.23e-17, and D'(s*)<0 in all 12 cases
  5  Thm 3.3 exact representation vs central-difference D: max rel. error 6.77e-13 (33 points, 3 q x 4 a, both halves; adaptive Sigma -- the old fixed 45-term truncation, not the difference quotient, was the 1e-8 bottleneck)
  6  (M): min D over the in-window scan 0.90361 (D > 0 at every point); worst ratio upper 0.15616, lower 0.17695; min eps on the upper half 2.637e-16 (>=0 is open point (B3)); Xi_inf - Sigma vs (D-D*)/v agree to 3.13e-13
  6b window ends (t = 1e-6, 1-1e-5, 4 values of q): min D = 0.865725 -- bounded away from 0 -- while the normalised ratio falls to 0.005268.  The ratios degenerate, the invariant D does not.
  7  D > 0 at every sampled forward-orbit point (min 0.98993); R(h)=d_a T_q(a,h) > 0 at 48 (q,a,h) with h in (0,1] (min 0.11817)
  8  Prop 2.8: R(h) = V(T)[d_a alpha(1) - d_a alpha(T)] to max rel. error 3.76e-7 at 95 points (3 q x >=5 a with 0.12<lam<0.93, both halves; d_a alpha is ill-conditioned outside that range); the STRONGER strict monotonicity of d_a alpha_a along the orbit holds in all 76 consecutive pairs; d_a psi_a nonzero at 95 points
ALL GROUPS PASSED (10 groups)
```
