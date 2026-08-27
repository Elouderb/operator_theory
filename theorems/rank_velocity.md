# Rank velocity on the two strips: closed forms, and "the degeneracy loci are exactly the stationary sets of the rank flow"

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses $\mathcal L_2=\mathcal L_2^{\mathrm{full}}=\{(a,b)\in X^2:a^b=ab\}$, the **full** zero set (both branches and the line $b=1$).

**Card:** c749c6f2 · **Date:** 2026-08-26 · **Sources restated (not reproved):**
`theorems/no_go.md` §2 (hypothesis (T), the tangent maps $L_u,R_v$, Lemma 2.5), §3 (Theorem 1,
Remarks 3.2 and 3.7), `theorems/characterization.md` §1 (the loci $\mathcal L_1,\mathcal L_2$
— **but see Remark 0.2: this file uses a strictly wider $\mathcal L_2$**),
`theorems/deformed_factorial.md` §0 (Construction A) and Prop. 1.6 (the implicit-differentiation
template, and the lesson: *substitute the defining identity before any sign analysis*),
`theorems/third_strip.md` §§1–2 (regime (A), the Koenigs coordinate, Def. 2.4),
`theorems/inverse_structure.md` §5.6 (the rational rank inverse $q=P/(P-Q)$ — **cited, not
re-derived**), `paper/NOTATION.md`.
· **Numerics:** `tests/test_rank_velocity.py` (mpmath, 25–40 dps; 10 groups, all passing).
· **Referee round 1 (2026-08-26):** `theorems/rank_velocity_REFEREE.md` (opus-referee-velocity) —
Theorems 1.2/1.3, Prop. 1.6, **Theorem 2.1**, **Lemma 2.5**, Cor. 2.3, Thm. 4.1, Cors. 4.2–4.4,
Obs. 5.0, Prop. 5.1, Thm. 5.2, Prop. 5.4, Rem. 5.5 and Thms. 6.2–6.4 all **survived**; Theorem 2.1
and Lemma 2.5 are **citable as PROVED**. Two errors found, both in *enumerations of side sets*, both
fixed here: §0's branch decomposition of $\mathcal L_2$ (Rem. 0.1, and the cross-file clash
Rem. 0.2) and §5.5's integer-$h$ members of $\mathcal L_3$ (Lemma 5.6). Three scope fixes: the
$h$-range of the §5.5 sign display (now exhaustive, incl. $h<0$), the $T$/$T_q$ name clash (rank $4$
is now written $a\!\uparrow\!\uparrow\!h$), and the $PQ<0$ qualifier in Thm. 6.4(1). One addition:
the unified sign law §5.7. · **Status legend** as in `no_go.md`: **[PROVED]** = proof in hand, or a one-line reduction to a
cited theorem; **[NUMERICAL]** = high-precision evidence, no proof; **[OPEN]**.

**Status in one paragraph.** The two rank velocities have *elementary closed forms* — Theorems 1.2
and 1.3, each in two exactly equivalent shapes — obtained by the analytic implicit function theorem
plus the numerator collapse of Prop. 1.6. Their endpoint limits are the no-go kernels $L_u$, $R_v$ at
$u=v=\ln-\mathrm{id}$ (Prop. 1.6), so the whole of `no_go.md` §2–§3 is the $q\to0,1$ boundary of this
one-parameter picture. **The main new statement, Theorem 2.1, is PROVED, not merely numerical**: for
every $q\in(0,1)$ the zero set of the rank velocity on strip $i$ is *exactly* the degeneracy locus
$\mathcal L_i$ — the loci are precisely the stationary points of the rank flow, and this is the
structural reason $2[r]2=4$ for all $r\in[1,3]$ (Cor. 2.3). Two corollaries come free: the velocity's
sign is $\operatorname{sign}(ab-a-b)$ on strip 1 and $\operatorname{sign}(a^b-ab)$ on strip 2,
**independent of $q$** (Theorem 4.1), whence strict monotonicity of $r\mapsto a[r]b$ on each open
strip off the locus (Cor. 4.2), and each strip's value is sandwiched strictly between its two
endpoint values (Cor. 4.3). The third strip (§5) is genuinely different: the velocity formula is
proved (Theorem 5.2) but involves $\partial_q$ of the Koenigs function, which is *not* elementary;
only the integer heights collapse (Prop. 5.4, **PROVED**), and the values are **[NUMERICAL]**. §6
inverts the picture: the **rank inverse** $\rho(a,b,n)$ — the $r$ with $a[r]b=n$ — exists, is unique,
and is real-analytic exactly off the loci, and its singular set is *precisely* $\mathcal L_i$
(Theorems 6.2, 6.3). Because $\Phi_q$ is affine in $q$, $\rho$ even has a **rational closed form**
$q=P/(P-Q)$ (Theorem 6.4, formula cited from `theorems/inverse_structure.md` §5.6), which makes the
domain criterion algebraic ($PQ<0$, equivalent to the sandwich), shows there is no branch condition
to impose, and displays the degenerate fiber as literal $0/0$. So Theorem 2.1 is equivalent to:
*the rank inverse is $0/0$ exactly on the degeneracy loci.*

**Provenance.** The kernels $L_u,R_v$, the corner at $r=2$, and the loci are **known in-project**
(`no_go.md`, `characterization.md`). What is new here: the closed forms at intermediate $q$
(§1), the stationary-set characterization (§2), the $q$-independence of the velocity sign and the
resulting monotonicity (§4), the third-strip velocity formula (§5), and the rank inverse (§6).

---

## 0. Conventions

Throughout $X:=(0,\infty)$ and $q\in(0,1)$; $q=0$ and $q=1$ occur only as limits and are always
flagged. Construction A, in the notation of `deformed_factorial.md` §0:

$$\Phi_q(x):=(1-q)x+q\ln x,\qquad
\Phi_q'(x)=(1-q)+\frac qx>0,\qquad
\Phi_q^{-1}(s)=\frac1\alpha W(\alpha e^{s/q}),\quad \alpha:=\frac{1-q}q,$$

$$A_q(a,b):=\Phi_q^{-1}\bigl(\Phi_q(a)+\Phi_q(b)\bigr),\qquad
M_q(a,b):=\Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr).$$

By Lemma 0.1 of `deformed_factorial.md`, $\Phi_q$ is a real-analytic strictly increasing bijection
$X\to\mathbb R$; hence $A_q$ and $M_q$ are defined for **all** $(a,b)\in X\times X$, with no domain
restriction. The **rank convention** is that of `no_go.md` §0 ($H_1=+$, $H_2=\times$, $H_3=\wedge$):

$$a[1+q]b:=A_q(a,b)\quad(\text{strip 1}),\qquad a[2+q]b:=M_q(a,b)\quad(\text{strip 2}),$$

so that $\partial_r=\partial_q$ on each open strip; $T_q$ sits at rank $3+q$ (§5). The endpoints are
$A_0=a+b$, $A_1=M_0=ab$, $M_1=a^b$ (all limits, `deformed_factorial.md` Prop. 1.5 style).

**The endpoint perturbation.** The single function driving everything is

$$\boxed{\ u(x):=\partial_q\Phi_q(x)=\ln x-x\ }\qquad(\text{independent of }q),$$

which is exactly the $u_1=v_0=\ln-\mathrm{id}$ of `no_go.md` Rem. 3.7 (raw clock, $\lambda=\mu=1$).
That $\Phi_q$ is *affine in $q$* is what makes every formula below elementary; it is the one special
feature of Construction A used here.

**The degeneracy loci.** *Read this definition carefully: the second locus used here is **wider**
than the one `characterization.md` §1 defines, and Theorem 2.1 is false for the narrower one
(Remark 0.2).* Both are defined as **full zero sets in the open positive quadrant**:

$$\mathcal L_1:=\{(a,b)\in X^2:\ a+b=ab\}=\{(a-1)(b-1)=1\}\subset(1,\infty)^2,$$
$$\boxed{\ \mathcal L_2:=\{(a,b)\in X^2:\ a^b=ab\}\ \text{ — the \textbf{entire} zero set of }a^b-ab\text{ on }X^2.\ }$$

**Remark 0.1 (branch decomposition of $\mathcal L_2$; corrected).** Dividing by $a>0$, $a^b=ab$ is
$a^{\,b-1}=b$, so for $b\ne1$ the solutions are $a=b^{1/(b-1)}$ — for **every** $b>0$ with $b\ne1$,
not only $b>1$:

$$\mathcal L_2=\bigl\{(b^{1/(b-1)},b):b>0,\ b\ne1\bigr\}\ \cup\ \{b=1\}\ \cup\ \{(1,1)\},$$

and the exponent $1/(b-1)$ changes sign at $b=1$, so the curve has **two** halves:
$a=b^{1/(b-1)}\in(1,e)$ for $b>1$, and $a=b^{1/(b-1)}\in(e,\infty)$ for $0<b<1$, with $a\to e$ from
both sides. The cleanest witness of the lower half is

$$\boxed{\ (a,b)=(4,\tfrac12):\qquad a^b=4^{1/2}=2=4\cdot\tfrac12=ab.\ }$$

Sample points on the lower half (verified to $0$ at 30 dps): $b=0.2\Rightarrow a=7.47674390611$;
$b=0.5\Rightarrow a=4$; $b=0.8\Rightarrow a=3.0517578125$; $b=0.95\Rightarrow a=2.78950981752$.
*(The remaining branches: $b=1$ gives $a^1=a\cdot1$ for every $a$, a full line in $\mathcal L_2$;
$a=1$ gives $1=b$, contributing only the point $(1,1)$.)* $(2,2)$ lies on **both** loci:
$2+2=2\cdot2=2^2=4$.

**Remark 0.2 (a genuine cross-file discrepancy — flagged for the lead, `characterization.md`
NOT edited).** `characterization.md` §1 L72 *defines*

$$\mathcal L_2^{\mathrm{char}}:=\{(a,b):a^{\,b-1}=b,\ b>1\}=\bigl\{(b^{1/(b-1)},b):b>1\bigr\}$$

with $b>1$ **built into the definition** (and L85 accordingly says "$\mathcal L_2$ lives in
$a\in(1,e)$"). That is the **upper half only**: $\mathcal L_2^{\mathrm{char}}\subsetneq\mathcal L_2$.
The restriction is harmless *there* — `characterization.md`'s functional equation (F2) and its
$b=e^\mu$, $\mu>0$ parametrization (L307) only ever need one half of the curve, and its
locus-preservation statements are about $M_\Phi$ mapping that half into itself. But it is **not**
harmless here: Theorem 2.1 asserts an **equality of sets**, and

$$M_q(4,\tfrac12)=2\quad\text{for every }q\ (\text{checked: }|M_q(4,\tfrac12)-2|\le2\cdot10^{-31}
\text{ at }q=0.1,0.5,0.9),\qquad \partial_qM_q(4,\tfrac12)\equiv0,$$

so $(4,\tfrac12)$ is a stationary point with $b<1$. **Under $\mathcal L_2^{\mathrm{char}}$
Theorem 2.1 would be FALSE**; under $\mathcal L_2$ as defined above it is true. Every occurrence of
$\mathcal L_2$ in this file means the full zero set. A reader importing the symbol from
`characterization.md` must widen it first. *(Lemma 2.5 is unaffected either way: it parametrizes
$\mathcal L_1$, which forces $b=a/(a-1)>1$, so it never meets the lower half.)*

**The no-go tangent maps** (`no_go.md` §2, quoted, not reproved):

$$L_u(a,b):=ab\bigl[u(a)+u(b)-u(ab)\bigr],\qquad R_v(a,b):=b\,v(a)-v(ab).$$

---

## 1. The two closed forms

### 1.1 Regularity

**Lemma 1.1 (real-analyticity in $q$; PROVED).** Fix $(a,b)\in X^2$. Both
$q\mapsto A_q(a,b)$ and $q\mapsto M_q(a,b)$ are real-analytic on $(0,1)$, and their values are the
*unique* solutions of the respective defining identities.

*Proof.* This is Prop. 1.6(1) of `deformed_factorial.md` with a different inhomogeneity; we repeat
the three lines because the inhomogeneity now depends on $q$ too. Put

$$\Psi_1(q,y):=\Phi_q(y)-\Phi_q(a)-\Phi_q(b),\qquad \Psi_2(q,y):=\Phi_q(y)-b\,\Phi_q(a),$$

both real-analytic on $(0,1)\times X$ (each is a polynomial in $q$ with coefficients real-analytic in
$y$). For fixed $q$, $\Psi_i(q,\cdot)=\Phi_q(\cdot)-c_i$ is a strictly increasing bijection onto
$\mathbb R$ (Lemma 0.1 of `deformed_factorial.md`), so it has exactly one zero, namely $y=A_q(a,b)$
resp. $y=M_q(a,b)$. Moreover

$$\partial_y\Psi_i(q,y)=\Phi_q'(y)=(1-q)+\frac qy>0\qquad\text{everywhere on }(0,1)\times X,$$

so the **analytic** implicit function theorem applies at every point $(q_0,y(q_0))$: it produces a
real-analytic $\hat y$ near $q_0$ with $\Psi_i(q,\hat y(q))\equiv0$ and $\hat y(q_0)=y(q_0)$, and by
uniqueness of the zero $\hat y=y$ near $q_0$. Hence $y$ is real-analytic on all of $(0,1)$, and

$$\frac{dy}{dq}=-\frac{\partial_q\Psi_i}{\partial_y\Psi_i}. \tag{1.1}$$

Since $\partial_q\Phi_q(x)=\ln x-x=u(x)$,

$$\partial_q\Psi_1(q,y)=u(y)-u(a)-u(b),\qquad \partial_q\Psi_2(q,y)=u(y)-b\,u(a). \tag{1.2}$$
$\blacksquare$

*(No endpoint device of the kind in `no_go.md` Rem. 2.3 is needed: Construction A is affine — hence
entire — in $q$, and the IFT is applied at interior points only. The endpoints enter in §1.3 as
limits of the formula, never as a place where the IFT is invoked.)*

Substituting (1.2) into (1.1) already gives the lead's sketched forms

$$\partial_qA_q(a,b)=\frac{u(a)+u(b)-u(y)}{\Phi_q'(y)}\ \Bigl(y=A_q(a,b)\Bigr),\qquad
\partial_qM_q(a,b)=\frac{b\,u(a)-u(y)}{\Phi_q'(y)}\ \Bigl(y=M_q(a,b)\Bigr).\tag{1.3}$$

These are correct but **useless for sign analysis**: the numerator is a difference of transcendental
terms evaluated at the unknown $y$. The lesson of Prop. 1.6 is to substitute the defining identity
*into the numerator* first. That is what §1.2 does, and the numerator collapses completely.

### 1.2 The collapse

**Theorem 1.2 (first-strip velocity; PROVED).** Fix $(a,b)\in X^2$, $q\in(0,1)$, and let
$y:=A_q(a,b)$. Write

$$S_1:=y-(a+b),\qquad P_1:=\ln(ab)-\ln y=\ln\frac{ab}{y}.$$

Then $(1-q)S_1=q\,P_1$, and

$$\boxed{\ \partial_q A_q(a,b)\ =\ \frac{y-(a+b)}{q\,\Phi_q'(y)}\ =\ \frac{\ln\bigl(ab/y\bigr)}{(1-q)\,\Phi_q'(y)},
\qquad \Phi_q'(y)=(1-q)+\frac qy>0.\ }\tag{V1}$$

Both expressions are **exact identities**, not asymptotics, and the defining identity is used twice:
once to define $y$, once to collapse the numerator.

*Proof.* The defining identity $\Phi_q(y)=\Phi_q(a)+\Phi_q(b)$ reads
$(1-q)y+q\ln y=(1-q)(a+b)+q\ln(ab)$, i.e.

$$(1-q)\bigl[y-(a+b)\bigr]=q\bigl[\ln(ab)-\ln y\bigr],\qquad\text{that is}\qquad (1-q)S_1=q\,P_1. \tag{1.4}$$

Now expand the numerator of (1.3) with $u=\ln-\mathrm{id}$:

$$u(a)+u(b)-u(y)=\bigl[\ln a+\ln b-\ln y\bigr]-\bigl[a+b-y\bigr]=P_1+S_1 .$$

By (1.4), $S_1=\frac q{1-q}P_1$ and $P_1=\frac{1-q}qS_1$, so

$$P_1+S_1=S_1+\frac{1-q}qS_1=\frac{S_1}q,\qquad\text{and equally}\qquad
P_1+S_1=P_1+\frac q{1-q}P_1=\frac{P_1}{1-q}.$$

Dividing by $\Phi_q'(y)>0$ gives the two boxed forms. $\blacksquare$

**Theorem 1.3 (second-strip velocity; PROVED).** Fix $(a,b)\in X^2$, $q\in(0,1)$, and let
$y:=M_q(a,b)$. Write

$$S_2:=y-ab,\qquad P_2:=b\ln a-\ln y=\ln\frac{a^b}{y}.$$

Then $(1-q)S_2=q\,P_2$, and

$$\boxed{\ \partial_q M_q(a,b)\ =\ \frac{y-ab}{q\,\Phi_q'(y)}\ =\ \frac{b\ln a-\ln y}{(1-q)\,\Phi_q'(y)}
\ =\ \frac{\ln\bigl(a^b/y\bigr)}{(1-q)\,\Phi_q'(y)}.\ }\tag{V2}$$

*Proof.* Identical in shape. $\Phi_q(y)=b\Phi_q(a)$ reads
$(1-q)y+q\ln y=b(1-q)a+qb\ln a$, i.e.

$$(1-q)\bigl[y-ab\bigr]=q\bigl[b\ln a-\ln y\bigr],\qquad\text{that is}\qquad (1-q)S_2=q\,P_2.\tag{1.5}$$

The numerator of the second formula in (1.3) is

$$b\,u(a)-u(y)=b(\ln a-a)-(\ln y-y)=\bigl[b\ln a-\ln y\bigr]-\bigl[ab-y\bigr]=P_2+S_2,$$

and (1.5) gives $P_2+S_2=S_2/q=P_2/(1-q)$ exactly as before. $\blacksquare$

**Remark 1.4 (why this is the same theorem twice).** Strips 1 and 2 are the two ways of transporting
a fixed operation on $\mathbb R$ through $\Phi_q$: addition $s\mapsto s+\Phi_q(b)$ and dilation
$s\mapsto b\,s$. In both cases the defining identity has the form
$\Phi_q(y)=\Lambda\bigl(\Phi_q(a),\Phi_q(b)\bigr)$ with $\Lambda$ **independent of $q$** and
$\mathbb R$-homogeneous of degree 1 in the sense that it is additive-or-linear in each slot; writing
$\Phi_q=(1-q)\,\mathrm{id}+q\ln$ and using linearity of $\Lambda$ separates the identity into its
"$\mathrm{id}$-part" $S$ and its "$\ln$-part" $P$ with $(1-q)S=qP$, while
$u=\ln-\mathrm{id}$ makes the numerator $P+S$. Hence one proof, two instances. The same two lines
give the third-strip *integer* heights (Prop. 5.4) but **not** the non-integer ones, because there
$\Lambda$ is the $h$-fold iterate, which is not linear.

**Remark 1.5 (relation to `deformed_factorial.md` Prop. 1.6).** (M) there is the same identity with
$\Lambda$ replaced by the constant $G_q(x)=(1-q)T(x)+q\ln\Gamma(x+1)$, whose "$\mathrm{id}$-part" is
$T(x)$ and "$\ln$-part" is $\ln\Gamma(x+1)$: (M) reads $\frac{y-T}{q\Phi_q'(y)}=\frac{\ln\Gamma-\ln
y}{(1-q)\Phi_q'(y)}$, i.e. (V1)–(V2) with $(a+b,ab)$ / $(ab,a^b)$ replaced by $(T,\Gamma)$. The
three results are one lemma: *the $q$-velocity is (answer $-$ its $q\!=\!0$ target) over
$q\Phi_q'$, equivalently (log of its $q\!=\!1$ target $-$ log answer) over $(1-q)\Phi_q'$.*

### 1.3 The endpoints are the no-go kernels

**Proposition 1.6 (endpoint reductions; PROVED).** Fix $(a,b)\in X^2$. Then

$$\lim_{q\to0^+}\partial_qA_q(a,b)=\ln\frac{ab}{a+b},\qquad
\lim_{q\to1^-}\partial_qA_q(a,b)=ab\,(ab-a-b)=L_u(a,b),$$
$$\lim_{q\to0^+}\partial_qM_q(a,b)=(b-1)\ln a-\ln b=R_v(a,b),\qquad
\lim_{q\to1^-}\partial_qM_q(a,b)=a^b\,(a^b-ab),$$

with $u=v=\ln-\mathrm{id}$ throughout. The four right-hand sides are, in order: the $r\to1^+$ tangent
of strip 1; the $r\to2^-$ tangent $L_u$ of `no_go.md` §2 (its value at the raw clock, Rem. 3.2); the
$r\to2^+$ tangent $R_v$ of `no_go.md` §2 (likewise); and the $r\to3^-$ tangent of `no_go.md`
Rem. 3.7, first bullet.

*Proof.* $A_q(a,b)\to a+b$ and $M_q(a,b)\to ab$ as $q\to0^+$, and $A_q(a,b)\to ab$,
$M_q(a,b)\to a^b$ as $q\to1^-$ (continuity of $(q,y)\mapsto\Phi_q(y)$ up to the closed parameter
interval together with strict monotonicity in $y$; equivalently the $q\to0,1$ limits of Construction
A). Also $\Phi_q'(y)\to1$ as $q\to0$ and $\Phi_q'(y)\to1/y$ as $q\to1$, uniformly for $y$ in compacta
of $X$.

*Strip 1, $q\to0$:* use the $P_1$ form; $P_1\to\ln(ab)-\ln(a+b)$ and $(1-q)\Phi_q'(y)\to1$.
*Strip 1, $q\to1$:* use the $S_1$ form; $S_1\to ab-(a+b)$ and $q\Phi_q'(y)\to1/(ab)$, giving
$ab(ab-a-b)$. That this is $L_u$: $L_u(a,b)=ab[(\ln a-a)+(\ln b-b)-(\ln(ab)-ab)]=ab(ab-a-b)$.
*Strip 2, $q\to0$:* use the $P_2$ form; $P_2\to b\ln a-\ln(ab)=(b-1)\ln a-\ln b$ and the denominator
$\to1$. That this is $R_v$: $R_v(a,b)=b(\ln a-a)-(\ln(ab)-ab)=(b-1)\ln a-\ln b$.
*Strip 2, $q\to1$:* use the $S_2$ form; $S_2\to a^b-ab$ and $q\Phi_q'(y)\to a^{-b}$, giving
$a^b(a^b-ab)$. $\blacksquare$

**Remark 1.7 (each formula degenerates at exactly one end — use the other).** The $S$-form has $q$ in
its denominator and the $P$-form has $1-q$; each is a $0/0$ at the corresponding endpoint. The
identity $(1-q)S=qP$ is precisely the statement that the two removable singularities cancel. This is
also the practical rule for numerics: evaluate with the $S$-form for $q\ge\frac12$ and the $P$-form
for $q\le\frac12$ (group 2 of `tests/test_rank_velocity.py` checks that they agree to $10^{-38}$ in
between).

---

## 2. The stationary set is exactly the degeneracy locus

The question the card poses is whether $\mathcal L_i$ is the *entire* zero set of the velocity for
every $q\in(0,1)$, not merely contained in it. It is, and the proof is two lines once (V1)–(V2) are
in hand — the numerics of §2.3 were run first and only confirm it.

**Theorem 2.1 (stationary set $=$ degeneracy locus; PROVED).** For every $q\in(0,1)$:

$$\boxed{\ \bigl\{(a,b)\in X^2:\ \partial_qA_q(a,b)=0\bigr\}=\mathcal L_1=\{a+b=ab\},\ }$$
$$\boxed{\ \bigl\{(a,b)\in X^2:\ \partial_qM_q(a,b)=0\bigr\}=\mathcal L_2=\{a^b=ab\}\ \ \textbf{(the full zero set, \S0)}.\ }$$

**The strip-2 statement is about $\mathcal L_2$ of §0, the entire zero set of $a^b-ab$ on $X^2$ —
not about `characterization.md`'s $\mathcal L_2^{\mathrm{char}}$, which has $b>1$ in its definition
and for which the theorem is FALSE** (Remark 0.2; witness $(4,\tfrac12)$, where $\partial_qM_q\equiv0$
but $b<1$). No restriction $a>1$, $b>1$, $a\ne1$, $b\ne1$ is used anywhere in the proof: $\Phi_q$ is
a bijection $X\to\mathbb R$ for every $q\in(0,1)$, so $A_q,M_q$ are total on $X^2$ and the argument
is uniform over the whole open quadrant.

Moreover on $\mathcal L_i$ the value is *constant in $q$*: $A_q(a,b)=ab=a+b$ on $\mathcal L_1$ and
$M_q(a,b)=ab=a^b$ on $\mathcal L_2$, for every $q\in[0,1]$. **The zero set does not depend on $q$.**

*Proof.* **Strip 1.** ($\supseteq$, with the constancy.) Let $a+b=ab$ and put $y_0:=ab=a+b$. Then

$$\Phi_q(y_0)=(1-q)y_0+q\ln y_0=(1-q)(a+b)+q\ln(ab)=\Phi_q(a)+\Phi_q(b),$$

so by the uniqueness in Lemma 1.1, $A_q(a,b)=y_0$ for **every** $q$ — the value is constant, hence
$\partial_qA_q(a,b)=0$. (This is degeneracy preservation, `characterization.md` §1, re-derived in
one line; it gives $\mathcal L_1\subseteq\{\partial_q=0\}$.)

($\subseteq$.) Suppose $\partial_qA_q(a,b)=0$ at some $q\in(0,1)$. Since $\Phi_q'(y)>0$ and
$q,1-q>0$, (V1) forces $S_1=0$ **and** $P_1=0$ — the two are equivalent by (1.4), so either one
suffices, but we get both. $S_1=0$ says $y=a+b$; $P_1=0$ says $y=ab$. Hence $a+b=y=ab$, i.e.
$(a,b)\in\mathcal L_1$.

**Strip 2.** ($\supseteq$.) Let $a^b=ab$ and put $y_0:=ab=a^b$. Then

$$\Phi_q(y_0)=(1-q)ab+q\ln(a^b)=(1-q)ab+qb\ln a=b\bigl[(1-q)a+q\ln a\bigr]=b\,\Phi_q(a),$$

so $M_q(a,b)=y_0$ for every $q$, and the velocity vanishes.

($\subseteq$.) If $\partial_qM_q(a,b)=0$ then by (V2) $S_2=0$ and $P_2=0$, i.e. $y=ab$ and $y=a^b$,
so $a^b=ab$. $\blacksquare$

**Remark 2.2 (what makes the converse work — and it is not soft).** The inclusion
$\mathcal L_i\subseteq\{\partial_q=0\}$ is formal: it follows from degeneracy preservation alone, for
*any* family preserving the loci — and `characterization.md` §2 exhibits families that preserve
$\mathcal L_1$ without being Construction A. The **reverse** inclusion is where the collapse of §1.2
is indispensable. Read from (1.3) the numerator is $u(a)+u(b)-u(y)$, a transcendental expression in
which $y$ is only implicitly known; there is no evident reason for its zero set to be a single curve,
and it is *not* sign-definite as a function of three free variables $(a,b,y)$. It is the substitution
of the defining identity — the Prop. 1.6 lesson, applied here — that turns it into $P_1+S_1$ with
$(1-q)S_1=qP_1$, i.e. into a **positive multiple of a single quantity**, after which the zero set is
forced. Concretely: off $\mathcal L_1$ the numerator $S_1/q$ is never zero, so the velocity is
**sign-definite off $\mathcal L_1$** — which is exactly what §4 exploits. *(The card's hinted test —
"see whether the numerator becomes sign-definite off $\mathcal L_1$" — comes out affirmative.)*

**Corollary 2.3 ($2[r]2=4$, structurally; PROVED).** $(2,2)\in\mathcal L_1\cap\mathcal L_2$ since
$2+2=2\cdot2=2^2=4$. By Theorem 2.1 the rank velocity vanishes at $(2,2)$ on **both** strips, for
every $q\in(0,1)$, and the value is constant there. Hence

$$2[r]2=4\qquad\text{for all }r\in[1,3],$$

with the two strips joined continuously at $r=2$ (both give $4$). *So $2[r]2=4$ is not a coincidence
of the two endpoints: $(2,2)$ is a **stationary point of the rank flow**, and the constancy is the
statement that the flow does not move it.* Note also that the $r=2$ corner (§3) is invisible at
$(2,2)$: both one-sided tangents vanish there, $L_u(2,2)=4(4-4)=0$ and $R_v(2,2)=\ln2-\ln2=0$, so
$r\mapsto2[r]2$ is not merely continuous but $C^1$ (indeed constant) across the junction. It is, by
Theorem 2.1, the **only** pair with that property on both strips simultaneously:
$\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ (Lemma 2.5).

**Lemma 2.5 ($\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$; PROVED).** *Proof.* $\mathcal L_1$ forces
$a>1$ and $b=\frac a{a-1}$, so $ab=\frac{a^2}{a-1}$; the extra branches $\{b=1\}$, $\{(1,1)\}$ of
$\mathcal L_2$ miss $\mathcal L_1$ ($a+1=a$ and $1+1=1$ are both false). Requiring $a^b=ab$ and
taking logs gives $\frac a{a-1}\ln a=2\ln a-\ln(a-1)$. Put $t:=a-1>0$ and

$$g(t):=\Bigl(\tfrac1t-1\Bigr)\ln(1+t)+\ln t,\qquad\text{so the condition is }g(t)=0 .$$

Then $g(1)=0$ (i.e. $a=2$), and

$$g'(t)=\frac2{t(1+t)}-\frac{\ln(1+t)}{t^2}
=\frac{\varphi(t)}{t^2(1+t)},\qquad \varphi(t):=2t-(1+t)\ln(1+t).$$

$\varphi(0)=0$, $\varphi'(t)=1-\ln(1+t)$ is $>0$ on $(0,e-1)$ and $<0$ after, with
$\varphi(e-1)=e-2>0$ and $\varphi(t)\to-\infty$; so $\varphi$ has a unique zero $t^*>e-1$, and $g$ is
strictly increasing on $(0,t^*)$, strictly decreasing on $(t^*,\infty)$. Since $g(0^+)=-\infty$ and
$g(1)=0$ with $1<e-1<t^*$, the increasing branch crosses zero exactly once, at $t=1$. On the
decreasing branch $g>0$ throughout, because $g(t)=\frac{\ln(1+t)}t-\ln\bigl(1+\tfrac1t\bigr)
=\frac{\ln t-1}t+O(t^{-2})\to0^{+}$ and $g$ decreases to that limit from above. Hence $t=1$ is the
only zero: $a=b=2$. $\blacksquare$ *(Verified numerically to $10^{-25}$ in group 4.)*

**Remark 2.6 (the line $b=1$, and `no_go.md` Rem. 3.1).** $\{b=1\}\subset\mathcal L_2$, and indeed
$M_q(a,1)=\Phi_q^{-1}(\Phi_q(a))=a$ for every generator and every $q$ — so the second-strip velocity
vanishes identically on that line. This is exactly the structural observation of `no_go.md`
Rem. 3.1 ("$M^{\widetilde G}(a,1)=a$ for **every** generator"), which is the engine of Step 1 of its
Theorem 1. Theorem 2.1 says that line is not special: it is one branch of $\mathcal L_2$, on equal
footing with $a=b^{1/(b-1)}$. Strip 1 has **no** analogue: $A_q(a,b)=a$ forces $\Phi_q(b)=0$, i.e.
$b=e_q$, which *moves with $q$*. Fixing $b$ at that number and applying (V1) with $y=a$ gives
$S_1=a-(a+e_q)=-e_q\ne0$, so

$$\partial_qA_q(a,e_q)=\frac{-e_q}{q\,\Phi_q'(a)}<0\qquad\text{— never zero.}$$

The neutral element of $A_q$ is itself $q$-dependent, and that is exactly why the $b=1$ line has no
first-strip counterpart. (Consistent with `no_go.md` Rem. 3.1: the unconditional slice
$H_r(a,1)=a$ exists only on the *right* strip.)

**Corollary 2.4 (the flow picture; PROVED).** Regard $r\mapsto(a[r]b)$ as the flow of the
non-autonomous scalar field $V_1(q,y):=\frac{y-(a+b)}{q\Phi_q'(y)}$ on strip 1 (resp. $V_2$ on strip
2). Theorem 2.1 says: *the fixed points of the flow, in the parameter $(a,b)$, are exactly
$\mathcal L_i$.* The rank flow is therefore a **deformation retract-free** motion: every non-degenerate
pair strictly moves, and the degenerate ones never move.

### 2.3 Numerical confirmation (group 3 of `tests/test_rank_velocity.py`)

Independent of the proof, the card's scan was run first, and a reduced version is committed as
group 3. Grid $(a,b)\in(0,10)^2$ at cell midpoints, $q\in\{0.1,\dots,0.9\}$, mpmath at 25 dps:

| strip | test | exploratory $60\times60$ | committed $40\times40$ |
|---|---|---|---|
| 1 | $\operatorname{sign}\partial_qA_q\ \overset?=\ \operatorname{sign}(ab-a-b)$ | **0 / 32400** | **0 / 14400** |
| 2 | $\operatorname{sign}\partial_qM_q\ \overset?=\ \operatorname{sign}(a^b-ab)$ | **0 / 32400** | **0 / 14400** |

Zero-curve tracing (group 4; bisection on a bracket $[\tfrac12b_0,3b_0]$ resp. $[\tfrac12a_0,2a_0]$
straddling the locus, so only a sign change — not the locus value — is assumed; the exploratory run
used Newton from a deliberately displaced start, $1.3\times$ resp. $1.15\times$ the locus value, and
agreed):

| $q$ | strip 1: root in $b$ at $a=1.2,1.5,2,3,8$ vs $b=\tfrac a{a-1}$ | strip 2: root in $a$ at $b=1.5,2,3,5$ vs $a=b^{1/(b-1)}$ |
|---|---|---|
| $0.1$ | agree to $\le5\cdot10^{-39}$ | agree to $\le5\cdot10^{-39}$ |
| $0.5$ | agree to $\le5\cdot10^{-39}$ | agree to $\le5\cdot10^{-39}$ |
| $0.9$ | agree to $\le5\cdot10^{-39}$ | agree to $\le5\cdot10^{-39}$ |

The traced curves are **numerically identical across $q$** — as Theorem 2.1 requires, the zero set is
$q$-independent. No spurious zero branch was found anywhere on the grid.

---

## 3. The corner at $r=2$, in velocity language

Nothing here is new; this section only *restates* `no_go.md` §2–§3 as the boundary behaviour of
(V1)–(V2). **Theorem 1 of `no_go.md` is cited, not reproved.**

**Proposition 3.1 (the mismatch; PROVED — restatement of `no_go.md` Rem. 3.2).** For Construction A in
its raw parametrization ($r=1+q$ then $r=2+q$, identity clock, $\lambda=\mu=1$), Prop. 1.6 gives the
two one-sided rank tangents at $r=2$:

$$\partial_r\bigl(a[r]b\bigr)\big|_{r=2^-}=L_u(a,b)=ab(ab-a-b),\qquad
\partial_r\bigl(a[r]b\bigr)\big|_{r=2^+}=R_v(a,b)=(b-1)\ln a-\ln b,$$

with $u=v=\ln-\mathrm{id}$. At $(a,b)=(2,3)$ these are $6$ and $0.2876820\ldots$ — unequal, so
$r\mapsto a[r]b$ is **not** differentiable at $r=2$. This is the kink of checkpoint §26 and
`no_go.md` Rem. 3.2, now read as: *the two strips arrive at multiplication with different speeds.*

**Proposition 3.2 (the corner closes exactly on the loci; PROVED).** By Prop. 1.6 and Theorem 2.1,
$L_u(a,b)=0\iff(a,b)\in\mathcal L_1$ and $R_v(a,b)=0\iff(a,b)\in\mathcal L_2$. Hence the one-sided
tangents at $r=2$ **agree** exactly on

$$\{L_u=R_v\}\supseteq\mathcal L_1\cap\mathcal L_2=\{(2,2)\}\quad(\text{Lemma 2.5, both sides }0),$$

and $r\mapsto a[r]b$ is differentiable at $r=2$ at a given $(a,b)$ iff $L_u(a,b)=R_v(a,b)$ there.
*(The set $\{L_u=R_v\}$ is larger than $\{(2,2)\}$ — it is a curve through $(2,2)$ where two nonzero
speeds happen to coincide, plus $\{(2,2)\}$ where both vanish; only at $(2,2)$ do both **vanish**,
which is the case relevant to Theorem 1.)*

**Corollary 3.3 (the no-go, restated; CITED — `no_go.md` Theorem 1).** `no_go.md` Theorem 1 states:
*if a rank curve satisfying hypothesis (T) is pointwise differentiable at $r=2$, then its tangent
there is zero at every $(a,b)$*. Translated into the present language: **a rank flow cannot pass
through multiplication at nonzero speed while being differentiable there.** Construction A escapes
the conclusion the only way available — by having a corner (Prop. 3.1), since its velocities
$ab(ab-a-b)$ and $(b-1)\ln a-\ln b$ are not identically zero. `no_go.md` Rem. 3.2 says exactly this.
We do **not** reprove Theorem 1 here; Steps 1–3 of its proof are in `no_go.md` §3, and the Lean
formalization is `lean/Hyperops/NoGo.lean` (`Hyperops.L`, `Hyperops.R`).

**Remark 3.4 (why velocity language sharpens the corner).** The pair $(L_u,R_v)$ was previously a
pair of one-sided limits attached to the single point $r=2$. Formulas (V1)–(V2) exhibit them as the
**boundary values of one $q$-analytic velocity field per strip**, whose zero set is $q$-independent
(Theorem 2.1). So the corner at $r=2$ is not a local accident: the whole of strip 1 flows with the
sign of $ab-a-b$ and the whole of strip 2 with the sign of $a^b-ab$ (Theorem 4.1), and the corner is
the fact that at $r=2$ these two *global* sign fields differ. E.g. at $(3,\tfrac12)$: $ab-a-b<0$ but
$a^b-ab>0$, so $r\mapsto3[r]\tfrac12$ **decreases** on all of $(1,2)$ and **increases** on all of
$(2,3)$ — a V, with the corner at the bottom (Cor. 4.4).

---

## 4. Sign structure and monotonicity in $r$

**Theorem 4.1 (the sign is $q$-independent; PROVED).** For every $q\in(0,1)$ and $(a,b)\in X^2$:

$$\boxed{\ \operatorname{sign}\partial_qA_q(a,b)=\operatorname{sign}\bigl(ab-(a+b)\bigr),\qquad
\operatorname{sign}\partial_qM_q(a,b)=\operatorname{sign}\bigl(a^b-ab\bigr).\ }$$

*Proof.* Strip 1. By (V1), $\operatorname{sign}\partial_qA_q=\operatorname{sign}S_1=\operatorname{sign}P_1$
(the two agree because $(1-q)S_1=qP_1$ with $q,1-q>0$). Now $S_1=y-(a+b)$ and
$P_1=\ln(ab)-\ln y$, so $\operatorname{sign}S_1=\operatorname{sign}(y-(a+b))$ and
$\operatorname{sign}P_1=\operatorname{sign}(ab-y)$. Suppose $ab>a+b$. If $y\le a+b$ then $S_1\le0$,
hence $P_1\le0$, hence $y\ge ab>a+b\ge y$ — contradiction. So $y>a+b$, i.e. $S_1>0$. Symmetrically
if $ab<a+b$ then $y<a+b$ and $S_1<0$. If $ab=a+b$ then $S_1=0$ by Theorem 2.1. Strip 2 is identical
with $(a+b,ab)$ replaced by $(ab,a^b)$: $\operatorname{sign}S_2=\operatorname{sign}(y-ab)$,
$\operatorname{sign}P_2=\operatorname{sign}(a^b-y)$, and the same three-case argument applies.
$\blacksquare$

**Corollary 4.2 (strict monotonicity in $r$ on each strip; PROVED).** Fix $(a,b)\in X^2$.

* On strip 1 ($r\in(1,2)$, $r=1+q$): $r\mapsto a[r]b$ is **strictly increasing** if $ab>a+b$,
  **strictly decreasing** if $ab<a+b$, and **constant $=ab=a+b$** if $(a,b)\in\mathcal L_1$.
* On strip 2 ($r\in(2,3)$, $r=2+q$): $r\mapsto a[r]b$ is **strictly increasing** if $a^b>ab$,
  **strictly decreasing** if $a^b<ab$, and **constant $=ab=a^b$** if $(a,b)\in\mathcal L_2$.

*Proof.* A derivative of one strict sign at *every* point of the open interval; no uniform bound is
needed (same remark as `deformed_factorial.md` Prop. 1.6(2)). $\blacksquare$

**Corollary 4.3 (the sandwich, strict; PROVED).** For $q\in(0,1)$, $A_q(a,b)$ lies **strictly**
between $a+b$ and $ab$ (in whichever order), and $M_q(a,b)$ **strictly** between $ab$ and $a^b$,
unless the pair is on the corresponding locus, in which case all three coincide. Moreover
$q\mapsto A_q(a,b)$ is a real-analytic strictly monotone bijection of $(0,1)$ onto the open interval
with endpoints $a+b$ and $ab$; likewise for $M_q$ onto the interval with endpoints $ab$ and $a^b$.

*Proof.* The strict betweenness is the contradiction argument inside Theorem 4.1 ($ab>a+b\Rightarrow
a+b<y<ab$, and symmetrically). The bijection statement is Cor. 4.2 plus Prop. 1.6's endpoint limits
and the intermediate value theorem, exactly as in `deformed_factorial.md` Prop. 1.6(3).
$\blacksquare$

**Corollary 4.4 (global shape on $[1,3]$; four regimes; PROVED).** Put
$\sigma_1:=\operatorname{sign}(ab-a-b)$ and $\sigma_2:=\operatorname{sign}(a^b-ab)$. Then
$r\mapsto a[r]b$ on $[1,3]$ is: monotone increasing if $(\sigma_1,\sigma_2)=(+,+)$; monotone
decreasing if $(-,-)$; **V-shaped** (down then up, minimum $ab$ at $r=2$) if $(-,+)$; **$\Lambda$-shaped**
(up then down, maximum $ab$ at $r=2$) if $(+,-)$; and degenerate (constant on the relevant strip) when
a $\sigma_i=0$. All four regimes occur:

| $(a,b)$ | $a+b$ | $ab$ | $a^b$ | $(\sigma_1,\sigma_2)$ | shape |
|---|---|---|---|---|---|
| $(3,4)$ | $7$ | $12$ | $81$ | $(+,+)$ | increasing |
| $(0.5,0.5)$ | $1$ | $0.25$ | $0.7071$ | $(-,+)$ | **V** |
| $(3,0.5)$ | $3.5$ | $1.5$ | $1.7321$ | $(-,+)$ | **V** |
| $(4,1.2)$ | $5.2$ | $4.8$ | $5.2780$ | $(-,+)$ | **V** |
| $(1.5,3)$ | $4.5$ | $4.5$ | $3.375$ | $(0,-)$ | flat then down |
| $(3,1.5)$ | $4.5$ | $4.5$ | $5.196$ | $(0,+)$ | flat then up |
| $(0.3,5)$ | $5.3$ | $1.5$ | $0.00243$ | $(-,-)$ | decreasing |
| $(6,1.1)$ | $7.1$ | $6.6$ | $7.178$ | $(-,+)$ | **V** |
| $(2.5,2.5)$ | $5$ | $6.25$ | $9.882$ | $(+,+)$ | increasing |
| $(10,0.4)$ | $10.4$ | $4$ | $2.512$ | $(-,-)$ | decreasing |
| $\mathbf{(1.2,7)}$ | $8.2$ | $8.4$ | $3.5832$ | $\mathbf{(+,-)}$ | $\boldsymbol\Lambda$ |

*A $\Lambda$ needs $ab>a+b$ and $a^b<ab$, i.e. $(a-1)(b-1)>1$ and $a^{b-1}<b$; the last row is such a
witness. All four shapes are now visible in the table itself. Verified in group 5.* In particular
**$r\mapsto a[r]b$ is in general not globally monotone on $[1,3]$**, even though it is strictly
monotone on each open strip — the corner at $r=2$ (§3) can reverse the direction.

---

## 5. The third strip: $\partial_qT_q(a,h)$

Scope as in `theorems/third_strip.md`: **regime (A)** only, $e_q<a<a_+(q)$, where $f_{q,a}(y)=M_q(a,y)$
has an attracting principal fixed point $L$ with multiplier $\lambda=f_{q,a}'(L)\in(0,1)$, a Koenigs
function $\psi=\psi_{q,a}$ with $\psi\circ f=\lambda\psi$, $\psi(L)=0$, $\psi'(L)=1$, and

$$T_q(a,h):=\psi^{-1}\bigl(\lambda^h\psi(1)\bigr)\qquad(\text{`third\_strip.md` Def. 2.4}),$$

at rank $3+q$.

**Observation 5.0 ($a_+(q)<e^{1/e}<2$ always; PROVED).** By `third_strip.md` Prop. 1.3(i), $a_+(q)$ is
determined by $C_q(a_+)=1/e$ where $C_q(a)=\alpha_q(a-1)+\ln a$ and $\alpha_q=(1-q)/q>0$. Since
$a_+>1$ (Prop. 1.3), the term $\alpha_q(a_+-1)$ is $>0$, so $\ln a_+<1/e$, i.e.

$$a_+(q)<e^{1/e}=1.44466\ldots<2\qquad\text{for every }q\in(0,1)$$

(numerically $a_+(0.5)=1.192134$, $a_+(0.999)=1.444026$, increasing in $q$ to the limit $e^{1/e}$ —
the tetration bifurcation point, as it must be since $\alpha_q\to0$). **So regime (A) never contains
$a=2$** — nor any other nontrivial integer-$h$ branch of $\mathcal L_3$ (Lemma 5.6); §5.5 returns to
what that costs us.

**Prop. 5.1 (joint real-analyticity; PROVED).** On $\{(q,a):q\in(0,1),\ e_q<a<a_+(q)\}$ the maps
$(q,a)\mapsto L,\lambda$ are real-analytic, and $(q,a,y)\mapsto\psi_{q,a}(y)$ is real-analytic on
$\{y\in J_{q,a}\}$; hence so is $(q,a,h)\mapsto T_q(a,h)$ on the domain of `third_strip.md` Prop. 2.5.

*Proof.* $L=e^{-W(-C_q(a))}$ with $C_q(a)=\alpha_q(a-1)+\ln a$ and $-C_q(a)\in(-\infty,1/e)$ on
regime (A) (`third_strip.md` Prop. 1.3(i)), where $W$ is real-analytic; $\lambda=\Phi_q(L)/(L\Phi_q'(L))$
is then real-analytic, with $\lambda\in(0,1)$. For $\psi$: the Schröder coefficients $c_n$ of
`third_strip.md`/`tests/test_third_strip.py` solve $c_n(\lambda-\lambda^n)=\sum_{k<n}c_k[F^k]_n$ with
$F(x)=f(L+x)-L$; each $c_n$ is a rational function of $(\lambda,\{[F^k]_j\}_{j\le n})$ with
denominator $\lambda-\lambda^n\ne0$ ($0<\lambda<1$), hence real-analytic in $(q,a)$, and the series
$\sum c_nx^n$ converges on a disc whose radius is locally uniform in $(q,a)$ (Koenigs' theorem with
the standard majorant, applied on a compact parameter neighbourhood). So $\psi$ is jointly analytic
near $L$; the extension $\psi(y)=\lambda^{-n}\psi(f^{\circ n}(y))$ of `third_strip.md` Prop. 2.3 is a
finite composition of jointly analytic maps with $n$ locally constant, hence jointly analytic on $J$.
Finally $\psi'>0$ on $J$ (Prop. 2.3(ii)) lets the analytic IFT invert, and $\lambda^h=e^{h\ln\lambda}$
is analytic since $\lambda>0$. $\blacksquare$

**Theorem 5.2 (third-strip velocity, Koenigs form; PROVED).** On regime (A), with $y:=T_q(a,h)$,

$$\boxed{\ \partial_qT_q(a,h)\ =\ \frac{h\,\dfrac{\partial_q\lambda}{\lambda}\,\psi(y)\ +\ \lambda^h\,(\partial_q\psi)(1)\ -\ (\partial_q\psi)(y)}{\psi'(y)}\ }\tag{V3}$$

where $\partial_q\psi$ means the $q$-derivative of $\psi_{q,a}$ at a *fixed* argument. The right-hand
side is invariant under the Koenigs gauge $\psi\mapsto c(q)\psi$ ($c>0$), as it must be.

*Proof.* Differentiate $\psi_{q,a}(T_q(a,h))=\lambda(q)^h\,\psi_{q,a}(1)$ in $q$:

$$(\partial_q\psi)(y)+\psi'(y)\,\partial_qT=h\lambda^{h-1}(\partial_q\lambda)\,\psi(1)+\lambda^h(\partial_q\psi)(1),$$

and substitute $\lambda^h\psi(1)=\psi(y)$ into the first right-hand term, i.e.
$h\lambda^{h-1}(\partial_q\lambda)\psi(1)=h\frac{\partial_q\lambda}\lambda\psi(y)$. Divide by
$\psi'(y)>0$. Regularity is Prop. 5.1. *Gauge:* under $\psi\mapsto c\psi$ the numerator becomes
$c\cdot(\text{numerator})+c'\bigl(\lambda^h\psi(1)-\psi(y)\bigr)=c\cdot(\text{numerator})$ and the
denominator $c\,\psi'(y)$. $\blacksquare$

**Remark 5.3 (this is a formula, not a closed form — [NUMERICAL] in practice).** Compare (V1)–(V2):
there the "coordinate" is $\Phi_q$, elementary, with $\partial_q\Phi_q=u=\ln-\mathrm{id}$ elementary,
and the numerator collapsed. Here the coordinate is $\psi_{q,a}$, defined only as a limit, and
$\partial_q\psi$ is **not** elementary: it is the solution of the linear cohomological equation
obtained by differentiating $\psi\circ f=\lambda\psi$,

$$(\partial_q\psi)(f(y))-\lambda\,(\partial_q\psi)(y)=(\partial_q\lambda)\,\psi(y)-\psi'(f(y))\,\partial_qf_{q,a}(y),
\qquad \partial_qf_{q,a}(y)=\partial_qM_q(a,y)=\frac{f(y)-ay}{q\,\Phi_q'(f(y))},\tag{5.1}$$

— note the inhomogeneity is exactly the **second-strip velocity (V2)**, which is the precise sense in
which strip 3 is driven by strip 2. (5.1) has a unique solution with the normalization
$(\partial_q\psi)(L)+\psi'(L)\partial_qL=0$ forced by $\psi(L)=0$, but no elementary one. Accordingly
§5.5 reports values as **[NUMERICAL]**. The **integer heights are the exception**:

**Proposition 5.4 (integer heights: an exact elementary recursion; PROVED).** On regime (A), for
$n\in\mathbb N_0$ put $y_n:=T_q(a,n)=f_{q,a}^{\circ n}(1)$ and $D_n:=\partial_qT_q(a,n)$. Then

$$\boxed{\ D_0=D_1=0,\qquad
D_{n+1}\ =\ \underbrace{\frac{y_{n+1}-a\,y_n}{q\,\Phi_q'(y_{n+1})}}_{=\ \partial_qM_q(a,y_n)\ \text{by (V2)}}
\ +\ \frac{\Phi_q(a)}{\Phi_q'(y_{n+1})}\ D_n\ ,\qquad y_{n+1}=M_q(a,y_n).\ }\tag{V3$'$}$$

Every term is elementary; no Koenigs function appears.

*Proof.* $T_q(a,0)=1$ and $T_q(a,1)=a$ for every $q$ (`third_strip.md` Prop. 2.6(1)), so $D_0=D_1=0$.
For the step, $y_{n+1}=M_q(a,y_n)$ with **both** slots $q$-dependent; the chain rule gives
$D_{n+1}=(\partial_qM_q)(a,y_n)+(\partial_bM_q)(a,y_n)\,D_n$. The first term is (V2) at $b=y_n$,
i.e. $\frac{y_{n+1}-ay_n}{q\Phi_q'(y_{n+1})}$. For the second, differentiate
$\Phi_q(M_q(a,b))=b\Phi_q(a)$ in $b$: $\Phi_q'(y_{n+1})\,\partial_bM_q=\Phi_q(a)$, i.e.
$\partial_bM_q(a,y_n)=\Phi_q(a)/\Phi_q'(y_{n+1})$ — which is `third_strip.md` Lemma 1.1's
$f_{q,a}'(y_n)$. $\blacksquare$

*(Numerically confirmed against central differences of the Koenigs $T$, group 6: at $(q,a)=(0.5,0.8)$,
$D_2=0.1879085675$, $D_3=0.2794808281$, $D_4=0.3128356028$; at $(0.5,1.15)$, $D_2=-0.1489465889$,
$D_3=-0.3645674627$, $D_4=-0.6054751102$; at $(0.4,0.5)$, $D_2=0.4279737080$, $D_3=0.4417143076$,
$D_4=0.4420456581$. Agreement $8.4\cdot10^{-17}$, limited by the $10^{-8}$ difference quotient on the
Koenigs $T$, not by (V3$'$). Group 6 also runs (V3$'$) to $n=2000$ and matches $\partial_qL$ of
Rem. 5.5 to $10^{-15}$ — the convergence is geometric at rate $\lambda$, so $n\gtrsim150$ is needed.)*

**Remark 5.5 (the $\Phi_q(a)/\Phi_q'$ factor is the stability of the recursion).** In regime (A)
$\prod_{k}\Phi_q(a)/\Phi_q'(y_k)=(f^{\circ n})'(1)\to0$ geometrically like $\lambda^n$, so $D_n$
converges: $D_n\to\partial_qL$, the velocity of the fixed point, which *is* elementary. From
$\ln L/L=C_q(a)=\alpha_q(a-1)+\ln a$ and $\alpha_q=(1-q)/q$: differentiating,
$\frac{1-\ln L}{L^2}\partial_qL=-\frac{a-1}{q^2}$, so

$$\partial_qL=-\frac{(a-1)L^2}{q^2\,(1-\ln L)},\qquad L\in(0,e)\ \Rightarrow\ 1-\ln L>0,$$

whence $\operatorname{sign}\partial_qL=\operatorname{sign}(1-a)$ — matching the $h\to\infty$ column
of the scan in §5.5. **[PROVED]**

### 5.5 Numerics ([NUMERICAL]; group 7)

Central differences ($10^{-8}$) of the Koenigs $T$ of `tests/test_third_strip.py`, mp.dps $=30$.
Regime (A) points, $a$ placed at fractions $0.15,0.4,0.7,0.9$ of $(e_q,a_+(q))$:

| $q$ | $a$ | $h=0.25$ | $0.5$ | $0.75$ | $1.5$ | $2.5$ |
|---|---|---|---|---|---|---|
| $0.4$ | $0.58402$ | $-0.3794$ | $-0.3406$ | $-0.1745$ | $+0.2498$ | $+0.4266$ |
| $0.4$ | $0.95109$ | $-0.00927$ | $-0.01116$ | $-0.00756$ | $+0.02238$ | $+0.07614$ |
| $0.4$ | $1.08458$ | $+0.01162$ | $+0.01456$ | $+0.01029$ | $-0.03464$ | $-0.13993$ |
| $0.5$ | $0.81714$ | $-0.06774$ | $-0.07259$ | $-0.04391$ | $+0.09490$ | $+0.22839$ |
| $0.5$ | $1.12964$ | $+0.01925$ | $+0.02387$ | $+0.01669$ | $-0.05481$ | $-0.21559$ |
| $0.6$ | $0.73678$ | $-0.25857$ | $-0.22659$ | $-0.11376$ | $+0.15559$ | $+0.25778$ |
| $0.6$ | $1.17647$ | $+0.02874$ | $+0.03525$ | $+0.02441$ | $-0.07826$ | $-0.30043$ |

**Observed structure ([NUMERICAL]; group 7 samples $11$ parameter pairs $(q,a)$ at $9$ heights each
— $99$ samples, **including two negative heights** — with no exception).** *The $h$-range is the
**whole** domain of `third_strip.md` Prop. 2.5: all of $\mathbb R$ when $e_q<a<1$, and $(h_{\min},\infty)$
with $h_{\min}<-1$ when $1<a<a_+(q)$. The three cases below are exhaustive on it.*

$$\operatorname{sign}\partial_qT_q(a,h)=
\begin{cases}
0,& h\in\{0,1\}\ \text{or}\ a=1,\\
\operatorname{sign}(a-1),& 0<h<1,\\
\operatorname{sign}(1-a),& h<0\ \textbf{ or }\ h>1.
\end{cases}$$

**The $h<0$ half was checked and behaves like $h>1$, not like $(0,1)$** — so the negative heights add
**no** new stationary points and the claim is strengthened, not weakened. Reproduced at
$h\in\{-2,-1,-\tfrac12,-\tfrac1{10}\}$:

| $(q,a)$ | $\operatorname{sign}(1-a)$ | $h=-2$ | $-1$ | $-0.5$ | $-0.1$ | $0.5$ | $1.5$ | $3$ |
|---|---|---|---|---|---|---|---|---|
| $(0.4,\ 0.58402)$ | $+$ | $+$ | $+$ | $+$ | $+$ | $-$ | $+$ | $+$ |
| $(0.4,\ 1.08458)$ | $-$ | $-$ | $-$ | $-$ | $-$ | $+$ | $-$ | $-$ |
| $(0.5,\ 0.81714)$ | $+$ | $+$ | $+$ | $+$ | $+$ | $-$ | $+$ | $+$ |
| $(0.6,\ 1.17647)$ | $-$ | $-$ | $-$ | $-$ | $-$ | $+$ | $-$ | $-$ |
| $(0.5,\ 1.00464)$ | $-$ | $-$ | $-$ | $-$ | $-$ | $+$ | $-$ | $-$ |

So on the third strip the stationary set is $\{h=0\}\cup\{h=1\}\cup\{a=1\}$ — and **this is again a
degeneracy locus**. The next locus in the chain is

$$\mathcal L_3:=\{(a,h):a[3]h=a[4]h\}=\{(a,h):a^h=a\!\uparrow\!\uparrow\! h\},$$

where $a\!\uparrow\!\uparrow\!h$ denotes **tetration**, the rank-$4$ operation — *not* $T_q$, which is
the rank-$(3+q)$ family of Def. 2.4 and is written $T_q$ throughout.

**Lemma 5.6 (the integer-$h$ members of $\mathcal L_3$, and why regime (A) sees none of them;
PROVED).** For $a\ne1$ and integer $h\ge2$, $a^h=a\!\uparrow\!\uparrow\!h=a^{\,a\uparrow\uparrow(h-1)}$
holds iff

$$\boxed{\ a\!\uparrow\!\uparrow\!(h-1)=h\ }$$

which has a root $a_h>1$ for **every** integer $h\ge2$ — not only $h=2$. Reproduced at 30 dps:

| $h$ | $a_h$ with $a\!\uparrow\!\uparrow\!(h-1)=h$ | $a_h^{\,h}=a_h\!\uparrow\!\uparrow\!h$ | $a_h>e^{1/e}$? |
|---|---|---|---|
| $2$ | $2$ | $4$ | yes |
| $3$ | $1.82545502292483$ | $6.082938291$ | yes |
| $4$ | $1.7221919127724$ | $8.796829651$ | yes |
| $5$ | $1.65539090231657$ | $12.43090709$ | yes |

*(with $a_h\downarrow e^{1/e}=1.44466786\ldots$).* **Every one of them lies outside regime (A).**
*Proof.* $a\!\uparrow\!\uparrow\!(h-1)=h\ge2>1$ forces $a>1$. If $1<a\le e^{1/e}$ then the tower
$a\!\uparrow\!\uparrow\!n$ is increasing and bounded above by the least fixed point of $a^x$, which is
$\le e$ (attained only at $a=e^{1/e}$); so $a\!\uparrow\!\uparrow\!n\le e<3$ for every $n$, and
$a\!\uparrow\!\uparrow\!(h-1)=h$ is impossible for $h\ge3$. For $h=2$ the equation is $a=2>e^{1/e}$
directly. Hence $a_h>e^{1/e}$ for every $h\ge2$, and by **Observation 5.0** $e^{1/e}>a_+(q)$ for
every $q\in(0,1)$. $\blacksquare$

Together with the trivial members $h=0$ ($1=1$), $h=1$ ($a=a$) and $a=1$ ($1=1$) — all three of
which *are* visible in regime (A) and are exactly the observed stationary set — this says: **the
pattern of Theorem 2.1 appears to persist to strip 3, and the entire nontrivial part of
$\mathcal L_3$ is invisible in regime (A)** because it sits above $e^{1/e}>a_+(q)$. Proving
"$\{\partial_qT_q=0\}=\mathcal L_3\cap\text{regime (A)}$" would require sign-definiteness of the
numerator of (V3), i.e. control of $\partial_q\psi$ — **[OPEN]**, see §7.2.

### 5.7 The unified sign law (referee-suggested; covers $h<0$ automatically)

The §5.5 case list and Theorem 4.1 are the **same** statement, once each strip's velocity is written
against **its own left endpoint**. Write $a[k]b$ for the rank-$k$ operation ($k=1,2,3,4$: $+$,
$\times$, $\wedge$, $\uparrow\uparrow$) and $a[k+q]b$ for the deformed strip between ranks $k$ and
$k+1$ ($A_q$, $M_q$, $T_q$ for $k=1,2,3$).

**Sign law.**
$$\boxed{\ \operatorname{sign}\ \partial_q\bigl(a[k+q]b\bigr)\ =\ \operatorname{sign}\bigl(a[k+q]b-a[k]b\bigr)
\ =\ \operatorname{sign}\bigl(a[k{+}1]b-a[k+q]b\bigr).\ }$$

*In words: **every strip moves away from its rank-$k$ endpoint and toward its rank-$(k{+}1)$
endpoint**, at every interior $q$, and the value is always strictly between the two.*

* **$k=1,2$: [PROVED]** — this is literally Theorem 1.2/1.3 plus Theorem 4.1. The $S$-form
  numerators are $S_1=y-(a+b)=y-a[1]b$ and $S_2=y-ab=y-a[2]b$, and the $P$-form numerators are
  $\ln(a[k{+}1]b/y)$; both are divided by something positive, and $(1-q)S=qP$ makes the two signs
  agree. The second equality is Cor. 4.3's strict sandwich.
* **$k=3$: [NUMERICAL]** — $\operatorname{sign}\partial_qT_q(a,h)=\operatorname{sign}\bigl(T_q(a,h)-a^h\bigr)$
  on regime (A). Verified at **$160$ samples** — $4$ values of $q$ $\times$ $5$ values of $a$ spread
  across $(e_q,a_+(q))$ $\times$ $8$ heights $h\in\{-1.5,-0.7,0.2,0.6,0.9,1.3,2.2,4.0\}$ —
  **$160/160$ agree, $0$ mismatches** (group 9; independently reproduced here before quoting).

**Why this is the better statement.** (i) It **covers $h<0$ automatically** — no case split on the
sign of $h$ is needed, and the $\{h<0\text{ or }h>1\}$ / $(0,1)$ dichotomy of §5.5 is a *consequence*
(for $h\in(0,1)$ the strip has not yet passed $a^h$; outside $[0,1]$ it has). (ii) Its zero set is
$\{a[k+q]b=a[k]b\}$, which by the sandwich equals $\{a[k]b=a[k{+}1]b\}=\mathcal L_k$ — so the law
**contains Theorem 2.1** for $k=1,2$ and is exactly the [OPEN] strip-3 statement for $k=3$.
(iii) It makes §7.2's open questions 1 and 4 a **single** question (see §7.2).

**Two things that *are* proved about the sign.** $D_0=D_1=0$ and the $h\to\infty$ sign
$\operatorname{sign}(1-a)$ (Rem. 5.5); and at $h=2$, (V3$'$) gives $D_2=\partial_qM_q(a,a)$, whose
sign is $\operatorname{sign}(a^a-a^2)=\operatorname{sign}\bigl((a-2)\ln a\bigr)=\operatorname{sign}(1-a)$
on regime (A) (where $1\neq a<a_+<2$) by **Theorem 4.1** — so the $h>1$ column is proved at $h=2$ and
at $h=\infty$, and is numerical in between. **[PROVED at $h\in\{0,1,2,\infty\}$, NUMERICAL elsewhere.]**

---

## 6. The rank inverse $\rho(a,b,n)$

**Definition 6.1.** $\rho_i(a,b,n):=$ the rank $r$ in strip $i$ with $a[r]b=n$ ($i=1$: $r\in[1,2]$;
$i=2$: $r\in[2,3]$). Write $I_1(a,b)$ for the closed interval with endpoints $a+b$ and $ab$, and
$I_2(a,b)$ for the one with endpoints $ab$ and $a^b$.

**Theorem 6.2 (existence, uniqueness, domain, analyticity; PROVED).** Fix $(a,b)\in X^2$ and
$i\in\{1,2\}$, and suppose $(a,b)\notin\mathcal L_i$.

1. **(Existence/uniqueness/domain.)** $\rho_i(a,b,n)$ exists **iff** $n\in I_i(a,b)$, and is then
   **unique**; $\rho_i(a,b,\cdot):I_i(a,b)\to[i,i+1]$ is a strictly monotone homeomorphism, increasing
   iff the velocity is positive (Theorem 4.1), with the endpoints matched: $\rho_1(a,b,a+b)=1$,
   $\rho_1(a,b,ab)=2=\rho_2(a,b,ab)$, $\rho_2(a,b,a^b)=3$.
2. **(Regularity and its derivative.)** $\rho_i$ is real-analytic on the open set
   $\Omega_i:=\{(a,b,n):(a,b)\notin\mathcal L_i,\ n\in\operatorname{int}I_i(a,b)\}$, with (writing
   $q=\rho_i-i$)
   $$\partial_n\rho_1=\frac{q\,\Phi_q'(n)}{n-(a+b)}=\frac{(1-q)\,\Phi_q'(n)}{\ln(ab/n)},\qquad
     \partial_n\rho_2=\frac{q\,\Phi_q'(n)}{n-ab}=\frac{(1-q)\,\Phi_q'(n)}{\ln(a^b/n)}$$
   — the reciprocals of (V1), (V2) evaluated at $y=n$, as the inverse function theorem demands.

*Proof.* (1) is Cor. 4.3: off $\mathcal L_i$ the velocity has one strict sign (Theorem 4.1), so
$q\mapsto a[i+q]b$ is a strictly monotone real-analytic bijection of $(0,1)$ onto
$\operatorname{int}I_i$, extending to a homeomorphism of the closed intervals by Prop. 1.6's endpoint
limits; invert it. (2) Apply the analytic IFT to
$F_1(q,a,b,n):=\Phi_q(n)-\Phi_q(a)-\Phi_q(b)$, resp. $F_2:=\Phi_q(n)-b\Phi_q(a)$, which are
real-analytic and vanish exactly at $q=\rho_i-i$. At such a point $n$ *is* the $y$ of §1, so by the
collapse of Theorems 1.2–1.3, $\partial_qF_1=u(n)-u(a)-u(b)=-(P_1+S_1)=-\frac{n-(a+b)}q$ and
$\partial_qF_2=u(n)-b\,u(a)=-\frac{n-ab}q$, **nonzero precisely because $(a,b)\notin\mathcal L_i$
(Theorem 2.1)**. Hence the IFT applies in the variable $q$ jointly in $(a,b,n)$, giving analyticity,
and $\partial_n\rho_i=-\partial_nF_i/\partial_qF_i$ with $\partial_nF_i=\Phi_q'(n)$ gives the stated
formulas. $\blacksquare$

**Theorem 6.3 (the singular set of $\rho$ is exactly the degeneracy locus; PROVED).** For
$(a,b)\in\mathcal L_i$ the map $\rho_i(a,b,\cdot)$ **fails to be a function** in the strongest way: by
Theorem 2.1, $a[r]b\equiv c$ on the whole strip, where $c=ab$ $(=a+b$ if $i=1$, $=a^b$ if $i=2)$, so

$$\{r\in[i,i+1]:a[r]b=n\}=\begin{cases}[i,i+1]&(n=c)\ \text{— a \textbf{full fiber}},\\ \varnothing&(n\ne c).\end{cases}$$

Conversely, by Theorem 6.2 the fiber is a single point for every admissible $n$ whenever
$(a,b)\notin\mathcal L_i$. So $\mathcal L_i$ is precisely the set where $\rho_i$ degenerates, and it
is also precisely where $\partial_qF_i$ vanishes — the IFT's hypothesis fails exactly on the
degeneracy locus, and nowhere else. At $(2,2)$ both strips degenerate: $\{r\in[1,3]:2[r]2=n\}$ is all
of $[1,3]$ for $n=4$ and empty otherwise (Cor. 2.3). *(Group 8 recovers $r$ from $(a,b,a[r]b)$ at
$36$ points — $6$ pairs $\times\ 3$ values of $q\ \times$ both strips — and checks the $(2,2,4)$
collapse.)*

**Theorem 6.4 (the rational closed form, and a sharp domain criterion; PROVED — formula CITED from
`theorems/inverse_structure.md` §5.6).** Because $\Phi_q$ is **affine in $q$**, each defining
identity is *linear* in $q$. Writing, on strip 1 resp. strip 2,

$$P:=a+b-y,\quad Q:=\ln\frac{ab}y\qquad\text{resp.}\qquad P:=ab-y,\quad Q:=b\ln a-\ln y,$$

the identity is exactly $(1-q)P+qQ=0$, whence `inverse_structure.md` §5.6's

$$\boxed{\ q=\frac P{P-Q},\qquad \rho_i(a,b,y)=i+\frac P{P-Q}\ }\qquad(P\ne Q).\tag{6.1}$$

*(In §1's notation $P=-S_i$ and $Q=P_i$, so (6.1) is (1.4)/(1.5) solved for $q$; we do not re-derive
it.)* Three consequences, which **sharpen Theorem 6.2 and answer the sufficiency question**:

1. **No branch condition; necessary *and* sufficient — *given admissibility*.** The identity is
   linear in $q$, so (6.1) is its *unique* real solution when $P\ne Q$, and conversely any such $q$
   satisfies it. **Whenever $PQ<0$ (item 2), that $q$ lies in $(0,1)$**, where $\Phi_q$ is a genuine
   bijection $X\to\mathbb R$ (Lemma 0.1 of `deformed_factorial.md`, which needs $0<q<1$ for all three
   of $\Phi_q'>0$, $\Phi_q(0^+)=-\infty$, $\Phi_q(\infty)=+\infty$); then
   $\Phi_q(y)=\Phi_q(a)+\Phi_q(b)$ forces $y=\Phi_q^{-1}(\Phi_q(a)+\Phi_q(b))=A_q(a,b)$ — there is
   **no second branch to exclude**, and sign-definiteness of the velocity is *not* needed for
   sufficiency (it was only used in Theorem 6.2(1) to get monotonicity, which (6.1) makes redundant).
   *The qualifier is not decoration.* The **identity** $(1-q)P+qQ=0$ continues to hold at inadmissible
   $q$: at $(a,b)=(2,3)$ and $y=6.5$ (outside the sandwich $(5,6)$) the rational value is
   $q=1.056\ldots$, and $\Phi_q(y)-\Phi_q(a)-\Phi_q(b)=-9.9\cdot10^{-32}$ — the equation is satisfied,
   yet $q\notin(0,1)$ so $\alpha_q<0$ and $\Phi_q$ is not a bijection $X\to\mathbb R$. What
   disqualifies such a $q$ is admissibility, **not** a branch choice.
2. **The domain is $PQ<0$, and that is the sandwich.** $q=\frac P{P-Q}$ and $1-q=\frac{-Q}{P-Q}$, so
   $q\in(0,1)\iff PQ<0$, i.e. $a+b-y$ and $\ln(ab/y)$ have **opposite** strict signs, i.e.
   $y$ lies strictly between $a+b$ and $ab$ (resp. between $ab$ and $a^b$). This re-proves
   $\operatorname{int}I_i$ as the exact domain of Theorem 6.2(1) **algebraically**, with no
   monotonicity or intermediate-value argument. The endpoints match: $P=0\Rightarrow q=0$
   ($y=a+b$, $r=1$), $Q=0\Rightarrow q=1$ ($y=ab$, $r=2$).
3. **The degenerate fiber is literally $0/0$.** On $\mathcal L_i$ with $y$ the common value,
   $P=Q=0$ and (6.1) reads $0/0$ — every $q$ solves $(1-q)\cdot0+q\cdot0=0$: the full fiber of
   Theorem 6.3. If instead $P=Q\ne0$ the equation reads $P=0$, false: the fiber is **empty**. So the
   trichotomy *unique point / full strip / empty* is visible in a single rational expression, and
   $\{P=Q=0\}=\mathcal L_i\times\{y=c\}$ is precisely the indeterminacy set. **Theorem 2.1 is thus
   equivalent to: the rank inverse is $0/0$ exactly on the degeneracy loci.**

*(Group 8 checks (6.1) against the bisection root at all $36$ points and confirms the $0/0$ and
empty-fiber cases at $(2,2)$.)*

**Remark 6.5 ($\rho$ across the junction is not single-valued).** $\rho_1$ and $\rho_2$ agree at
$n=ab$ ($r=2$) but their domains $I_1,I_2$ overlap whenever the shape is V or $\Lambda$ (Cor. 4.4):
e.g. at $(3,\tfrac12)$, $I_1=[1.5,3.5]$ and $I_2=[1.5,1.732]$, so every $n\in(1.5,1.732)$ has **two**
ranks in $[1,3]$, one per strip. A global rank inverse on $[1,3]$ exists exactly in the monotone cases
$(\sigma_1,\sigma_2)\in\{(+,+),(-,-)\}$.

---

## 7. Summary, open questions, and Lean feasibility

### 7.1 Summary table

| # | Statement | Where | Status |
|---|---|---|---|
| 1 | $q\mapsto A_q(a,b),M_q(a,b)$ real-analytic on $(0,1)$; unique solutions | Lem. 1.1 | **[PROVED]** |
| 2 | $\partial_qA_q=\dfrac{y-(a+b)}{q\Phi_q'(y)}=\dfrac{\ln(ab/y)}{(1-q)\Phi_q'(y)}$, $y=A_q(a,b)$ | Thm. 1.2 (V1) | **[PROVED]** |
| 3 | $\partial_qM_q=\dfrac{y-ab}{q\Phi_q'(y)}=\dfrac{\ln(a^b/y)}{(1-q)\Phi_q'(y)}$, $y=M_q(a,b)$ | Thm. 1.3 (V2) | **[PROVED]** |
| 4 | Endpoints: $\ln\frac{ab}{a+b}$; $ab(ab-a-b)=L_u$; $(b-1)\ln a-\ln b=R_v$; $a^b(a^b-ab)$ | Prop. 1.6 | **[PROVED]** |
| 5 | $\{\partial_qA_q=0\}=\mathcal L_1$ and $\{\partial_qM_q=0\}=\mathcal L_2$ (the **full** zero set of $a^b-ab$, §0 — *not* `characterization.md`'s $b>1$ version, for which it is false: Rem. 0.2), every $q\in(0,1)$; zero set $q$-independent | **Thm. 2.1** | **[PROVED]** (referee-confirmed) |
| 6 | $\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$; hence $2[r]2=4$ on $[1,3]$, $C^1$ (constant) at $r=2$ | Lem. 2.5, Cor. 2.3 | **[PROVED]** |
| 7 | $L_u,R_v$ unequal in general $\Rightarrow$ kink at $r=2$; no-go = "cannot pass $\times$ at nonzero speed and be differentiable" | Prop. 3.1–Cor. 3.3 | **[CITED]** (`no_go.md` Thm. 1) |
| 8 | $\operatorname{sign}\partial_qA_q=\operatorname{sign}(ab-a-b)$, $\operatorname{sign}\partial_qM_q=\operatorname{sign}(a^b-ab)$ — **$q$-independent** | Thm. 4.1 | **[PROVED]** |
| 9 | Strict monotonicity in $r$ per strip; strict sandwich; four global shapes ($\nearrow$, $\searrow$, V, $\Lambda$) | Cor. 4.2–4.4 | **[PROVED]** |
| 10 | $\partial_qT_q(a,h)$ Koenigs formula (V3), gauge-invariant; $\psi$ jointly analytic | Prop. 5.1, Thm. 5.2 | **[PROVED]** |
| 11 | Integer-height recursion (V3$'$), elementary; $D_0=D_1=0$; $D_n\to\partial_qL=-\frac{(a-1)L^2}{q^2(1-\ln L)}$ | Prop. 5.4, Rem. 5.5 | **[PROVED]** |
| 12 | Third-strip sign on the **whole** domain of Prop. 2.5: $0$ at $h\in\{0,1\}$ / $a=1$; $\operatorname{sign}(a-1)$ on $(0,1)$; $\operatorname{sign}(1-a)$ for $h<0$ **or** $h>1$ | §5.5 | **[PROVED]** at $h\in\{0,1,2,\infty\}$; **[NUMERICAL]** else |
| 12a | Integer-$h$ members of $\mathcal L_3$ are the roots of $a\!\uparrow\!\uparrow\!(h-1)=h$ — one for **every** integer $h\ge2$ ($2$, $1.8255$, $1.7222$, $1.6554$, …), **all** with $a>e^{1/e}>a_+(q)$, hence all outside regime (A) | Lem. 5.6 | **[PROVED]** |
| 12b | Unified sign law $\operatorname{sign}\partial_q(a[k+q]b)=\operatorname{sign}(a[k+q]b-a[k]b)$ — every strip moves from its rank-$k$ endpoint toward its rank-$(k{+}1)$ endpoint | §5.7 | **[PROVED]** $k=1,2$; **[NUMERICAL]** $k=3$ |
| 13 | Rank inverse $\rho_i$: existence, uniqueness, domain $I_i$, real-analyticity, $\partial_n\rho_i=1/(\text{velocity})$ | Thm. 6.2 | **[PROVED]** |
| 14 | Singular set of $\rho_i$ $=\mathcal L_i$ exactly (full fiber there, single point off it) | Thm. 6.3 | **[PROVED]** |
| 15 | Rational closed form $\rho_i=i+\frac P{P-Q}$; domain $\iff PQ<0$ $\iff$ the sandwich; **no branch condition**; degenerate fiber $=$ the $0/0$ locus $\{P=Q=0\}=\mathcal L_i$ | Thm. 6.4 | **[PROVED]**; formula **[CITED]** (`inverse_structure.md` §5.6) |

### 7.2 Open questions

1. **[OPEN] The unified sign law for $k\ge3$ — this now subsumes what used to be questions 1 and 4.**
   Does
   $$\operatorname{sign}\ \partial_q\bigl(a[k+q]b\bigr)=\operatorname{sign}\bigl(a[k+q]b-a[k]b\bigr)$$
   hold for every $k$? It is **[PROVED]** for $k=1,2$ (§5.7) and **[NUMERICAL]** for $k=3$. Its zero
   set is $\mathcal L_k=\{a[k]b=a[k{+}1]b\}$, so an affirmative answer is simultaneously
   *"$\{\partial_qT_q=0\}=\mathcal L_3\cap\text{regime (A)}$"* (the old question 1) and *"the pattern
   $\mathcal L_k=\{\partial_q(a[k+q]b)=0\}$ persists to all $k$"* (the old question 4). **The
   obstruction is the same in both:** the numerator of (V3) is not visibly sign-definite, because —
   unlike $\Phi_q$ — the coordinate $\psi_{q,a}$ has no affine-in-$q$ decomposition, so the §1.2
   collapse has no analogue. A plausible route: solve (5.1) by the telescoping series
   $\partial_q\psi=\sum_{k\ge0}\lambda^{-k-1}[\cdots]$ and show every term carries the sign of the
   strip-2 velocity $\partial_qM_q(a,f^{\circ k}(y))$, which by Theorem 4.1 is
   $\operatorname{sign}(a^{f^{\circ k}(y)}-af^{\circ k}(y))$ — constant in $k$ on regime (A)? Not
   checked.
2. **[OPEN] Beyond regime (A).** $a>a_+(q)$ is outside `third_strip.md` by its §8, and by Lemma 5.6
   **every** nontrivial integer-$h$ branch of $\mathcal L_3$ lives there ($a_h>e^{1/e}>a_+(q)$ for all
   $h\ge2$), so the *only interesting* test of question 1 is currently out of scope.
   Does a $T_q$ exist at $a=2$ (no attracting real fixed point) for which $2[3+q]2$ is still
   $q$-independent? Note $2[3]2=4=2[2]2$, so $(2,2)$ *should* be stationary on strip 3 too, which
   would extend Cor. 2.3 to $r\in[1,4]$.
3. **[OPEN] Is Theorem 2.1 a characterization of Construction A?** `characterization.md` §2 exhibits
   non-Construction-A families preserving $\mathcal L_1$; for those, $\mathcal L_1\subseteq\{\partial_t=0\}$
   still holds. Is the *equality* $\{\partial_t=0\}=\mathcal L_1$ for all $t$ enough to force
   $\Phi_t\in\operatorname{span}\{x,\ln x\}$, i.e. Construction A up to gauge? That would upgrade
   `characterization.md` Cor. 4.2 from a locus-preservation hypothesis to a *stationary-set* one.
4. **[OPEN] Higher strips, constructively.** *(The sign/zero-set half of this question has been
   merged into question 1.)* What remains is the **construction**: formula (V3$'$) is the $n=1$ case of
   a general "velocity of an iterate" recursion, and for $k\ge4$ one needs a rank-$(k+q)$ family at all
   — each strip is built by Koenigs linearization of the previous one, so the domain shrinks
   (Obs. 5.0 already costs strip 3 the whole of $a\ge e^{1/e}$). Is there a construction whose
   regime survives to every $k$, and on which question 1 can even be posed?

### 7.3 Lean feasibility note (record only; **no Lean written for this card**)

Target file `lean/Hyperops/ConstructionA.lean` (kernels `Hyperops.L`, `Hyperops.R` already live in
`lean/Hyperops/NoGo.lean`).

* **Cheap.** `Phi q x = (1-q)*x + q*Real.log x`; `Phi_deriv_pos`; strict mono; the two *defining*
  identities $(1-q)S_i=qP_i$ (Eqs. (1.4)–(1.5)) — pure `ring`/`field_simp` after `Real.log_mul`,
  `Real.log_rpow`. **A day.**
* **Moderate.** Theorem 2.1 **given** the velocity formula: it is `S = 0 ∧ P = 0 → a+b = a*b` plus the
  converse one-liner ($\Phi_q(ab)=\Phi_q(a)+\Phi_q(b)$ when $ab=a+b$) using injectivity of $\Phi_q$.
  This needs **no analysis at all** — the converse direction and Lemma 2.5 are the only real content,
  and Lemma 2.5 needs `Real.add_pow_le`-style calculus lemmas for $\varphi(t)=2t-(1+t)\log(1+t)$.
  **Recommended first Lean target: state Theorem 2.1 in the "constant value" form** ($A_q(a,b)=ab$ for
  all $q$ iff $a+b=ab$), which avoids derivatives entirely.
* **Expensive.** `HasDerivAt (fun q => A q a b) ((y-(a+b))/(q*Phi' q y)) q`. Mathlib has
  `ImplicitFunctionData`/`HasStrictDerivAt.implicitFunction`, but instantiating it needs $A_q$ as a
  *definable* function; the cleanest route is to **define** $A_q$ via `Real.lambertW`
  ($\Phi_q^{-1}(s)=W(\alpha e^{s/q})/\alpha$) and differentiate that — but Mathlib's Lambert $W$ API is
  thin (`Real.lambertW` exists; a `HasDerivAt` lemma for it does not, as of the pinned toolchain).
  Alternative: define $A_q$ as `Function.invFun (Phi q) ∘ …` and prove `HasDerivAt` by hand from
  strict monotonicity + `StrictMono.hasDerivAt_inv`-style arguments. **Estimate: 1–2 weeks**, and the
  payoff is small relative to the constant-value form above. **Recommendation: formalize items 5, 6
  and 14 of §7.1 in their derivative-free formulations; leave (V1)–(V2) as `sorry`-free statements
  only if the Lambert-$W$ derivative lands in Mathlib.**
