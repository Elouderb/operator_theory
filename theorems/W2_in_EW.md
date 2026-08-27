# Is $W_2\in\mathcal E(W)$? The last rung: what a $W$-step does to Rosenlicht's configuration

> *Definitions and notation:* `theorems/DEFINITIONS.md`. $\mathcal E$, $\mathcal E(W)$, the $W$-step and
> the $W$-depth are Definition 3.1 of `theorems/third_superroot_transcendence.md` (= `inverse_structure.md`
> §5); the ambient-field convention is Convention 1.0 of `theorems/tower_integrals.md` §1, and the ascent
> device is Lemma 1.4a there. $\mathcal L_2$ is **not** used in this file.

**Card:** a6e801c7 · **Date:** 2026-08-27 · **Author:** opus-w2ew ·
**Sources read at source in this file:** M. Rosenlicht, *On the explicit solvability of certain
transcendental equations*, Publ. Math. IHÉS **36** (1969), 15–22 (Numdam `PMIHES_1969__36__15_0.pdf`,
retrieved and text-extracted 2026-08-27) — the **Theorem** (p. 18), the **Proposition** (p. 21) **and
its proof** (p. 21), all quoted verbatim below. · **Scratch/verification:** `scratch/w2_in_ew_w2check*.py`
(sympy: the coefficient systems of $(\spadesuit)$ used in Thm 2.8) and `scratch/w2_in_ew_asym.py`
(mpmath 40 dps: Prop. 2.4). · **Status legend:** DEFINITIONS.md §1. ·
**Referee round 1 (2026-08-27):** `theorems/W2_in_EW_REFEREE.md` — verdict *accept after revision*, no
false theorem found, and one **major upgrade**: Theorem 3.3 is **unconditional** (referee §F.2, adopted
below with credit). All ten ranked fixes are applied and itemised in §6.

**Standing conventions.** $\mathcal M$ is the fixed differential field of germs of Convention 1.0
(one connected region, constants exactly $\mathbb C$), $'=d/dx$, $x'=1$. All fields below are
differential subfields of $\mathcal M$ containing $\mathbb C(x)$, so *every* field named has constant
field $\mathbb C$ and $\overline{F}$ means algebraic closure inside $\mathcal M$.
$y:=W_2(x)$, $u:=e^{y}$, $s:=ye^{y}$, $v:=e^{s}=x/y$; thus
$$\boxed{\;ye^{y}=s,\qquad ye^{s}=x,\qquad e^{y}=s/y,\qquad e^{s}=x/y\;}$$
and (Prop. 2.2, Cor. 2.3 of `third_superroot_transcendence.md`)
$$y'=\frac{y}{x\,(1+s+sy)},\qquad s'=\frac{s(1+y)}{x\,(1+s+sy)},\qquad s=\ln x-\ln y .$$

## 0. The verdict table of this file

| # | statement | status |
|---|---|---|
| **1.4** | every step of a $W$-elementary tower supplies a Rosenlicht exponential pair; a $W$-step $\theta$ with datum $g$ supplies $(y_\ast,z_\ast)=(g/\theta,\ \theta)$ | **[PROVED]** |
| **1.5** | a $W$-elementary tower is a Liouvillian extension of the field at its **last** $W$-step, and of nothing smaller in general: the blocks alternate | **[PROVED]** |
| **1.7** | the **naive** (pair-wise) relaxation of (H1) is **false**: the $W$-pair satisfies (H0),(H2),(H3) of Rosenlicht's Proposition over $F$ and the conclusion fails. A *count*-based extension is **not** excluded — §3.3 supplies one | **[PROVED]**, with that qualifier |
| **2.2** | *(descent to the datum field, $W$-depth 1)* if $W_2$ is algebraic over $F(\theta)$, $F$ elementary, $\theta=W(g)$, $g\in F$, then $W_2$ is already algebraic over $\mathbb C(x)\langle g\rangle(\theta)$ | **[PROVED]** |
| **2.3** | $W_2$ is **not** algebraic over $F\bigl(W(h)\bigr)$ for **any** elementary $F$ and any $h\in\mathbb C(x)$ (strengthens Cor. 4.4, which had $F=\mathbb C(x)$) | **[PROVED]** |
| **3.3.2** | the same for **any** elementary datum $g\in F^{\times}$ — settling what `third_superroot_transcendence.md` Rem. 3.7.1 calls *"the smallest open case"* | **[PROVED]** |
| **2.5** | *(order drop)* $W_2\in\mathcal E(W)$ forces $e^{W_2}$ to be **algebraic over $F(W_2)$**, $F$ = the field below the last $W$-step; i.e. the differential order of $W_2$ drops from $2$ to $\le1$ | **[PROVED]** |
| **2.7** | the functional equation $(\spadesuit)$ for $G$ when $e^{W_2}=G(W_2)$, $G\in F(Y)$: $q\le p+1$ and $G(0)\in\mathbb C$; "$\ln x\in F$" **only in the two leading branches**, the degenerate cascade **[OPEN]** | **[PROVED]** as qualified |
| **2.8** | $e^{W_2}$ is not a **Möbius** function of $W_2$ over any such $F$ | **[PROVED]** |
| **3.3** | **$W_2\notin\mathcal E(W)$**, hence $\ell(3)\ge2$ — **absolute** Ax applied to the tower's *own* exponential pairs (Lemma 1.4) together with the two $W_2$-pairs, plus Thm 2.8 | **[PROVED, unconditional]** |
| **3.2** | Lemma AX-rel (relative Ax–Schanuel) — **no longer used**, kept only as a remark on the route not needed | **[OPEN]**, unnecessary |
| — | absolute Ax 1971 | **[CITED at a secondary source]**: Kirby, `arXiv:0708.1352`, Thm 1.1 |

---

## 1. (R1) Folding a $W$-step into Rosenlicht's configuration

### 1.1 The two theorems of Rosenlicht 1969, at source

**Theorem (Rosenlicht 1969, p. 18, verbatim) [CITED].**

> "**Theorem.** — Let $k\subset K$ be differential fields of characteristic zero having the same field
> of constants, with $k$ algebraically closed in $K$ and $K$ a finite algebraic extension of $k(t)$,
> $t\in K$ being transcendental over $k$ and such that either $t'\in k$ or $t'/t\in k$. Suppose that
> $c_1,\dots,c_n$ are constants of $k$ that are linearly independent over the rational numbers
> $\mathbb Q$, that $u_1,\dots,u_n$ are nonzero elements of $K$ and that $v\in K$. Then if
> $$\sum_{i=1}^{n}c_i\frac{u_i'}{u_i}+v'\in k$$
> we have $u_1'/u_1,\dots,u_n'/u_n,v'\in k$; furthermore, in the case $t'\in k$ we have
> $u_1,\dots,u_n\in k$ and $v=ct+d$ where $c$ is a constant of $k$ and $d\in k$, while in the case
> $t'/t\in k$ we have $v\in k$ and there exist integers $\nu_0,\nu_1,\dots,\nu_n$, with $\nu_0$
> nonzero, such that $u_i^{\nu_0}t^{\nu_i}\in k$, $i=1,\dots,n$."

**Proposition (Rosenlicht 1969, p. 21, verbatim) [CITED]** — restated here only for reference; it is
already quoted in `third_superroot_transcendence.md` §2.4. Hypotheses, labelled as there:
(H0) $k$ a differential field of characteristic $0$; (H1) $y_1,\dots,y_n,z_1,\dots,z_n$ lie in a
**liouvillian** extension field of $k$ having the same subfield of constants as $k$;
(H2) $y_i'/y_i=z_i'$; (H3) $k(y_\ast,z_\ast)$ is algebraic over each of $k(y_\ast)$ and $k(z_\ast)$.
Conclusion: all $y_i,z_i$ are algebraic over $k$.

**The proof of the Proposition (Rosenlicht 1969, p. 21, verbatim) [CITED, read at source].**

> "For suppose that $y_1,\dots,y_n$, $z_1,\dots,z_n$ are elements of the liouvillian extension
> field $K$ of $k$, where $K$ and $k$ have the same field of constants. Then we have a chain of
> differential fields $k\subset K_0\subset K_1\subset\dots\subset K_\nu=K$ such that $K_0$ is
> algebraic over $k$ and for each $i=1,\dots,\nu$, the field $K_i$ is either algebraic over
> $K_{i-1}$ or algebraic over $K_{i-1}(t)$, for some $t\in K_i$ such that either $t'$ or $t'/t$ is
> in $K_{i-1}$. Replacing each $K_i$ by its algebraic closure in $K$, we may assume that each field
> $K_{i-1}$ is algebraically closed in $K_i$. Replacing $k$ by $K_0$, if necessary, we may assume
> that $k=K_0$. Eliminating repetitions in the chain $K_0\subset K_1\subset\dots\subset K_\nu$, we
> may assume that each $K_i$ is transcendental over $K_{i-1}$. […] Using induction on $\nu$, we are
> reduced to proving the proposition in the special case that the liouvillian extension field $K$ of
> $k$ which contains $y_1,\dots,y_n,z_1,\dots,z_n$ satisfies the conditions on the extension field
> $K$ of the theorem, and in this case we have to show that $y_1,\dots,y_n,z_1,\dots,z_n\in k$. If
> in the statement of the theorem the hypothesis $t'\in k$ holds, then the theorem implies that
> $y_1,\dots,y_n\in k$, while if the alternate hypothesis $t'/t\in k$ holds, then we get
> $z_1,\dots,z_n\in k$. Since $k(y_1,\dots,y_n,z_1,\dots,z_n)$ is algebraic over both
> $k(y_1,\dots,y_n)$ and $k(z_1,\dots,z_n)$ and one of these latter fields is $k$, we get each $y_i$
> and each $z_i$ algebraic over $k$, hence in $k$. Thus the proposition."

**Reading 1.1.1 (exactly where (H1) is consumed) [PROVED, by inspection of the quoted proof].**
(H1) is used **twice, structurally**, and nowhere decoratively:

1. *To produce the chain.* "Then we have a chain of differential fields $k\subset K_0\subset\dots$ …
   such that … either $t'$ or $t'/t$ is in $K_{i-1}$." The definition of *liouvillian* is the only
   input; the chain is the definition unwound. A $W$-elementary tower has no such chain (Rem. 3.3(ii)
   of `third_superroot_transcendence.md`: for a $W$-step, $\theta'\notin F$ **and** $\theta'/\theta\notin F$).
2. *To invoke the Theorem at each link.* The Theorem of p. 18 has "either $t'\in k$ or $t'/t\in k$"
   in its hypotheses, and its two conclusions are the two halves of the dichotomy. It is a
   **residue/valuation** theorem (its proof runs over the $k$-places $P$ of $K$ and treats separately
   the poles of $t$ and, when $t'/t\in k$, the zeros of $t$). There is no third branch, and no branch
   for $\theta'=c\theta/(1+\theta)$.

So (H1) is not a regularity hypothesis that a cleverer argument might drop: it *is* the induction.

### 1.2 The configuration of a tower with one $W$-step, written out

Let $F$ be a differential field, $\mathbb C(x)\subseteq F\subseteq\mathcal M$, let $g\in F^{\times}$
and let $\theta$ be a $W$-step over $F$ with datum $g$ (Def. 3.1(d)):
$$\theta'=\frac{\theta\,g'}{g\,(1+\theta)}=\frac{c\,\theta}{1+\theta},\qquad c:=\frac{g'}{g}\in F .$$
By Proposition 3.2, $e^{\theta}=g/\theta\in F(\theta)$ — realised inside $\mathcal M$, so no constants
are added. Write the $W$-step in additive form: since $\ln\theta+\theta=\ln g$ up to a constant,
$$\boxed{\ \frac{\theta'}{\theta}+\theta'=\frac{g'}{g}\ }$$
which is Def. 3.1(d) cleared of denominators, and is the differential shadow of $\theta e^\theta=g$.

Now suppose $W_2=y$ lies in a $W$-elementary tower $G$ over $\mathbb C(x)$ whose **only** $W$-step is
$\theta$, with $F$ the (elementary) field just below it. The complete Rosenlicht-style configuration
available over the base $F$ is:

| $i$ | $z_i$ (additive slot) | $y_i$ (multiplicative slot) | check $y_i'/y_i=z_i'$ |
|---|---|---|---|
| $0$ | $\theta$ | $g/\theta=e^{\theta}$ | $(g/\theta)'/(g/\theta)=g'/g-\theta'/\theta=\theta'$ by $(\ast)$ |
| $1$ | $y=W_2$ | $u=e^{y}=s/y$ | $u'/u=y'$ |
| $2$ | $s=ye^{y}$ | $v=e^{s}=x/y$ | $v'/v=1/x-y'/y=s'$ (Prop. 2.2) |

**Lemma 1.4 (every step of a $W$-elementary tower is an exponential pair) [PROVED].** Let $\theta_i$
be a step of a $W$-elementary tower over $F_{i-1}$ with datum $g_i$. Put
$$(z,y_\ast):=\begin{cases}(g_i,\ \theta_i)&\text{exponential step }\theta_i'/\theta_i=g_i',\\
(\theta_i,\ g_i)&\text{logarithmic step }\theta_i'=g_i'/g_i,\\
(\theta_i,\ g_i/\theta_i)&\text{$W$-step, by Prop. 3.2},\\ \text{---}&\text{algebraic step.}\end{cases}$$
Then in each non-algebraic case $y_\ast'/y_\ast=z'$ and both members lie in $F_{i-1}(\theta_i)$.

*Proof.* Exponential and logarithmic: immediate. $W$-step: $e^{\theta_i}=g_i/\theta_i$ by Prop. 3.2,
and $(g_i/\theta_i)'/(g_i/\theta_i)=g_i'/g_i-\theta_i'/\theta_i=\theta_i'$ by the boxed identity. Both
$\theta_i$ and $g_i/\theta_i$ lie in $F_{i-1}(\theta_i)$ since $g_i\in F_{i-1}$. $\blacksquare$

So the answer to the question in the card is **yes**: *$(z,y_\ast)=(\theta,\,g/\theta)$ **is** a valid
exponential pair over $F$, and both of its members lie in $F(\theta)$.* Moreover its hypothesis (H3) is
satisfied in the strongest possible way:
$$F(z)=F(\theta),\qquad F(y_\ast)=F(g/\theta)=F(\theta)\ \ (\text{as }g\in F^{\times}),\qquad
F(y_\ast,z)=F(\theta),$$
**all three fields are equal.** Hypotheses (H0), (H2), (H3) hold for the single-pair configuration
$\{(g/\theta,\theta)\}$ over $k=F$. Only (H1) is in doubt.

### 1.3 The structure of a $W$-elementary tower: alternating blocks

**Lemma 1.5 (block structure) [PROVED].** Let $G=\mathbb C(x)(\theta_1,\dots,\theta_m)$ be a
$W$-elementary tower with $W$-steps at $i_1<\dots<i_d$. Put $k_0:=\mathbb C(x)$ and
$$A_j:=F_{i_j-1},\qquad k_j:=F_{i_j}=A_j(\theta_{i_j})\quad(j=1,\dots,d),\qquad A_{d+1}:=G .$$
Then $A_j$ is a **Liouvillian** (indeed elementary) extension of $k_{j-1}$ for every $j=1,\dots,d+1$,
each with constant field $\mathbb C$, and
$$\mathbb C(x)=k_0\ \subseteq\ \underbrace{A_1}_{\text{Liouv.}}\ \subseteq\ \underbrace{k_1=A_1(\theta_{i_1})}_{W\text{-step}}
\ \subseteq\ \underbrace{A_2}_{\text{Liouv.}}\ \subseteq\ \cdots\ \subseteq\ k_d\ \subseteq\ \underbrace{A_{d+1}=G}_{\text{Liouv.}} .$$
*Proof.* Between $i_{j-1}$ and $i_j$ every step is algebraic, exponential or logarithmic, i.e. one of
Rosenlicht's three types over the field immediately below it (a logarithm $\theta'=g'/g$ is an
antiderivative step). Constants: all fields lie in $\mathcal M$. $\blacksquare$

**Remark 1.6.** Proposition 3.7 is exactly "apply the Proposition with $k=k_d$, using the Liouvillian
top block $A_{d+1}$". Lemma 1.5 says that is the *only* place the Proposition can be applied without
further input: the $d$ $W$-steps are $d$ walls, and Rosenlicht's induction on the chain cannot cross
one, because crossing one is precisely what the p.-18 Theorem has no branch for (Reading 1.1.1).

### 1.4 The R1 no-go: (H1) cannot be relaxed to admit $W$-steps

**Theorem 1.7 (R1, negative — the *naive* relaxation only) [PROVED].** *The **pair-wise** relaxation of
Rosenlicht's Proposition — weaken (H1) from "liouvillian extension of $k$" to "$W$-elementary tower over
$k$", leave (H0),(H2),(H3) and the conclusion unchanged — is **false**. Explicitly: take
$k:=\mathbb C(x)$, $n=1$, $g:=x$, $\theta:=W(x)$ and*
$$z_1:=\theta,\qquad y_1:=x/\theta=e^{\theta}.$$
*Then (H0) holds; (H2) holds ($y_1'/y_1=z_1'$, $y_1\ne0$); (H3) holds in the strongest form
$k(y_1)=k(z_1)=k(y_1,z_1)=\mathbb C(x,\theta)$; the elements lie in the $W$-elementary tower
$\mathbb C(x)(\theta)$ over $k$, which has constant field $\mathbb C$. But the conclusion —
"$y_1,z_1$ algebraic over $k$" — is **false**: $\theta=W$ is transcendental over $\mathbb C(x)$.*

*Proof.* (H0) is trivial. (H2): $\theta'=\theta/(x(1+\theta))$ (Def. 3.1(d) with $g=x$, $g'/g=1/x$),
and $(x/\theta)'/(x/\theta)=1/x-\theta'/\theta=1/x-1/(x(1+\theta))=\theta/(x(1+\theta))=\theta'$. ✔
(H3): $g=x\in k$, so $k(y_1)=k(x/\theta)=k(\theta)=k(z_1)$. ✔ Constants: $\mathbb C(x,\theta)\subseteq
\mathcal M$. ✔ Transcendence: $x=\theta e^{\theta}$ with $\theta,e^{\theta}$ algebraically independent
over $\mathbb C$ (Thm 2.1 with $n=1$), so $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,\theta)=2$ and
$\theta\notin\overline{\mathbb C(x)}$. $\blacksquare$

**Corollary 1.8 (what R1 costs and what it buys) [PROVED].**
1. The route "fold each $W$-step into the exponential configuration and rerun the 1969 argument
   *verbatim* over the enlarged tower" **cannot** be made to work: it is not that a hypothesis is hard to
   verify, it is that the resulting statement is false, with $W$ itself as the counterexample. Any correct
   extension of the Proposition to $W$-towers must therefore use a hypothesis that the single pair
   $(g/\theta,\theta)$ violates — e.g. a *count* of pairs, or a bound on $\operatorname{trdeg}$.
   **This is exactly what Theorem 3.3 below does**, and it succeeds: the negative result of Theorem 1.7 is
   about the pair-wise relaxation, **not** about count-based extensions, and it must not be read as saying
   that no Rosenlicht-style theorem covers $W$-towers. *(Referee round 1, defect §B/§I: the round-0
   wording "hypothesis (H1) is load-bearing and cannot be relaxed" dropped that qualification.)*
2. What survives is Lemma 1.4 plus Lemma 1.5: the $W$-pair is genuine, and it makes the sub-tower
   $F(\theta)$ into a field over which the Proposition **can** be applied. That is Prop. 3.7, and §2
   shows it can be pushed further than Prop. 3.7 does.
3. The suggestion that "$k(g,\theta)=k(g,\theta,e^{\theta})$ makes $\theta$ a log-type element of
   $e^{\theta}$" is *true as an identity* ($\theta=\ln(g/\theta)$ up to $2\pi i\mathbb Z$) and
   *useless as a tower step*: a logarithmic step requires $\theta'=w'/w$ for $w$ in the field **below**,
   and here $w=g/\theta$ involves $\theta$. The circularity is not removable — that is exactly what
   Theorem 1.7 measures.

---

## 2. (R2) The $W$-depth-$1$ case, and how far it goes

Throughout §2, $y=W_2$, $u=e^{y}$, $s=ye^{y}$, $v=e^{s}=x/y$ as in the standing conventions, and $F$ is
a differential field with $\mathbb C(x)\subseteq F\subseteq\mathcal M$ (constants $\mathbb C$).

### 2.1 Two descent lemmas

**Lemma 2.1 (sandwich descent) [PROVED].** Let $F_0\subseteq F$ be differential fields with
$\mathbb C(x)\subseteq F_0$, such that $F$ is a **Liouvillian** extension of $F_0$. Let $g\in F_0^{\times}$
and let $\theta$ be a $W$-step over $F_0$ (hence over $F$) with datum $g$. If $W_2$ is algebraic over
$F(\theta)$, then $W_2$ is algebraic over $F_0(\theta)$.

*Proof.* $k:=F_0(\theta)$ is a differential field: $\theta'=\theta g'/(g(1+\theta))$ and $g,g'\in F_0$.
Write $F=F_0(\eta_1,\dots,\eta_p)$ with each $\eta_i$ algebraic over, or an antiderivative or
exponential of an element of, $F_0(\eta_1,\dots,\eta_{i-1})$. The *same* relation exhibits $\eta_i$ as a
Liouvillian step over $k(\eta_1,\dots,\eta_{i-1})$ (this is Lemma 1.4a of `tower_integrals.md`, ascent,
applied with $K=k$), so $F(\theta)\subseteq k(\eta_1,\dots,\eta_p)$ is a Liouvillian extension of $k$
with constants $\mathbb C$ (all fields sit in $\mathcal M$; Convention 1.0). Now put
$$L':=F(\theta)(y,u)\subseteq\mathcal M ,$$
a **finitely generated** liouvillian extension of $k$: $\eta_1,\dots,\eta_p$ are liouvillian steps, $y$ is
one algebraic step ($y\in\overline{F(\theta)}$ by hypothesis) and $u=e^{y}$ is one exponential step
($u'/u=y'$). Constants are $\mathbb C$, and $y,\ s=yu,\ u,\ v=x/y$ all lie in $L'$. *(Referee round 1,
fix 6: round 0 used $\overline{F(\theta)}(u)$, which is not finitely generated, whereas Rosenlicht's
liouvillian extensions are $k(t_1,\dots,t_\nu)$.)* Apply Rosenlicht's Proposition over $k$ with the two
pairs $(y_1,z_1)=(u,y)$, $(y_2,z_2)=(v,s)$:
(H0) ✔; (H1) ✔ by the previous sentence; (H2) $u'/u=y'$ and $v'/v=1/x-y'/y=s'$ (Prop. 2.2) ✔;
(H3) $x\in\mathbb C(x)\subseteq k$, so
$$k(z_1,z_2)=k(y,s)\ni u=s/y,\quad k(y_1,y_2)=k(u,x/y)\ni y=x/v,\ s=yu,$$
and both equal $k(y,u)=k(y_\ast,z_\ast)$ ✔. Conclusion: $y$ is algebraic over $k=F_0(\theta)$.
$\blacksquare$

**Theorem 2.2 (descent to the datum field, $W$-depth $1$) [PROVED].** Let $F$ be **elementary** over
$\mathbb C(x)$, $g\in F^{\times}$, $\theta$ a $W$-step over $F$ with datum $g$, and suppose $W_2$ is
algebraic over $F(\theta)$. Then $W_2$ is algebraic over $\mathbb C(x)\langle g\rangle(\theta)$, where
$\mathbb C(x)\langle g\rangle=\mathbb C(x)(g,g',g'',\dots)$ is the differential field generated by the
**datum alone**.

*Proof.* Put $F_0:=\mathbb C(x)\langle g\rangle\subseteq F$ (a differential field containing
$\mathbb C(x)$, with constants $\mathbb C$), and note $g\in F_0^{\times}$, so $\theta$ is a $W$-step over
$F_0$. $F$ is elementary over $\mathbb C(x)$, hence (ascent again) $F\subseteq F_0(\eta_1,\dots,\eta_p)$
is contained in an elementary — a fortiori Liouvillian — extension of $F_0$. Lemma 2.1 applies.
$\blacksquare$

**Remark 2.2.1.** Theorem 2.2 is the first statement in this circle that *removes* the ambient
elementary field entirely: however elaborate the elementary tower $F$ is, only the differential field
generated by the single datum $g$ can matter. Note it does **not** iterate to $W$-depth $\ge2$: for
$d\ge2$ the block $A_d$ of Lemma 1.5 is Liouvillian over $k_{d-1}=A_{d-1}(\theta_{i_{d-1}})$, not over
$\mathbb C(x)$, so the sandwich collapses only down to $k_{d-1}\langle g\rangle(\theta_{i_d})$.

**Theorem 2.3 (rational datum, arbitrary elementary field) [PROVED].** *Let $F$ be any elementary
extension of $\mathbb C(x)$ and let $h\in\mathbb C(x)$. Then $W_2$ is **not** algebraic over
$F\bigl(W(h)\bigr)$.*

*Proof.* If $h\in\mathbb C$ then $\theta:=W(h)\in\mathbb C$ and $F(\theta)=F$ is elementary, so $W_2$
algebraic over it would give $W_2\in\mathcal E$, contradicting Cor. 2.8. So $h$ is nonconstant, and $\mathbb C(x)\langle h\rangle\subseteq\mathbb C(x)$ — the inclusion is all
that is needed, and it is immediate since $\mathbb C(x)$ is a differential field containing $h$. By
Theorem 2.2, $W_2$ would be algebraic over
$\mathbb C(x)(\theta)$, i.e. $W_2=A\bigl(x,W(h)\bigr)$ with $A$ algebraic in both arguments — excluded by
Corollary 4.4 of `third_superroot_transcendence.md`. $\blacksquare$

This strictly strengthens Cor. 4.4, which assumed $F=\mathbb C(x)$: the elementary field around the
$W$-step is now **free**, and only the datum is constrained.

### 2.2 Growth at $+\infty$: why the asymptotic route does not separate at depth 1

**Proposition 2.4 (asymptotics) [PROVED; numerics below].** As $x\to+\infty$ along $\mathbb R$,
$$s=W_2(x)e^{W_2(x)}=\ln x-\ln W_2(x),\qquad W_2(x)=W\bigl(\ln x-\ln W_2(x)\bigr),$$
$$W_2(x)=\ln\ln x-\ln\ln\ln x+o(1),\qquad
W_2(x)-W(\ln x)=-\frac{\ln\ln\ln x}{\ln x}\bigl(1+o(1)\bigr).$$
*Proof.* The first line is Cor. 2.3 and Prop. 3.5. Since $W(z)=\ln z-\ln\ln z+o(1)$, applying it at
$z=\ln x-\ln W_2$ with $\ln W_2=O(\ln\ln\ln x)=o(\ln x)$ gives the third display. For the fourth, $W$ is
differentiable with $W'(z)=W(z)/(z(1+W(z)))\sim1/z$, and
$W_2-W(\ln x)=W(\ln x-\ln W_2)-W(\ln x)=-\ln W_2\cdot W'(\xi)$ for some $\xi$ between, with
$\ln W_2\sim\ln\ln\ln x$ and $W'(\xi)\sim1/\ln x$. $\blacksquare$

**Corollary 2.4.1 (the honest negative) [PROVED].** Growth at $+\infty$ **cannot** be used, by itself,
to separate $W_2$ from $\mathcal E(W)$ at $W$-depth $1$: $W(\ln x)$ is a $W$-depth-$1$ germ with
$W(\ln x)\sim W_2(x)\sim\ln\ln x$, and by Prop. 2.4 the two agree to *all* orders of the leading
$\ln\ln x$ scale, differing first at order $\ln\ln\ln x/\ln x$. Writing $L=\ln x$, $LL=\ln\ln x$,
$LLL=\ln\ln\ln x$, the referee (round 1, §G) supplied the next-order factor, which we adopt:
$$W_2=LL-LLL+\frac{LLL}{LL}-\frac{LLL}{L}+\cdots,\qquad W(\ln x)=LL-LLL+\frac{LLL}{LL}+\cdots,$$
$$\boxed{\ W_2(x)-W(\ln x)=-\frac{LLL}{L}\Bigl(1-\frac{2}{LL}+O(LL^{-2})\Bigr).\ }$$ The separation must therefore come from
the finer structure of the transseries (item (3) of Problem 3.6), not from a rate. What Theorem 2.3
already shows is that the *obvious* candidate $W(\ln x)$ (datum $h=\ln x$, which is not rational, so
Thm 2.3 does not apply directly) is at least not reachable by rational data.

*(Sanity numerics, `mpmath` 40 dps, $y$ obtained as the fixed point $y=W(\ln x-\ln y)$ and verified by
$|ye^{ye^{y}}/x-1|<7\times10^{-38}$ at every point below:*

| $x$ | $W_2(x)$ | $\ln\ln x$ | $W(\ln x)$ | $W_2-W(\ln x)$ | $-\ln\ln\ln x/\ln x$ | ratio |
|---|---|---|---|---|---|---|
| $10^{6}$ | $1.923268589$ | $2.6257919$ | $1.955265781$ | $-0.0319972$ | $-0.0698767$ | $0.458$ |
| $10^{12}$ | $2.40787497$ | $3.3189391$ | $2.430742379$ | $-0.0228674$ | $-0.0434166$ | $0.527$ |
| $10^{40}$ | $3.312208494$ | $4.5229119$ | $3.322265092$ | $-0.0100566$ | $-0.0163855$ | $0.614$ |
| $10^{200}$ | $4.602442272$ | $6.1323498$ | $4.605170186$ | $-0.00272791$ | $-0.00393813$ | $0.693$ |
| $10^{10^{4}}$ | $7.968754471$ | — | $7.968834563$ | $-8.00924\cdot10^{-5}$ | $-1.00192\cdot10^{-4}$ | $0.7994$ |
| $10^{10^{6}}$ | $12.15204449$ | — | $12.15204549$ | $-1.00218\cdot10^{-6}$ | $-1.16582\cdot10^{-6}$ | $0.8596$ |

*The last two rows are the referee's (round 1, §G; `scratch/w2_in_ew_referee_asym.py`, 60 dps, residual
$<10^{-54}$), and the ratio there tracks $1-2/LL=0.8009,\ 0.8635$ to three digits — confirming the boxed
factor above. The convergence is $O(1/\ln\ln x)$-slow, so this remains a **consistency check only**, not
evidence.)*

### 2.3 The order drop, and the functional equation it forces

**Theorem 2.5 (order drop) [PROVED].** *Let $G$ be a $W$-elementary tower over $\mathbb C(x)$ with
$W_2\in G$, let $\theta$ be its last $W$-step and $F$ the field immediately below it (so $G$'s datum is
$g\in F^{\times}$, and $F$ is itself a $W$-elementary tower of strictly smaller $W$-depth). Then either*
1. *$W_2$ is algebraic over $F$ — the $W$-depth was not really attained — or*
2. *$\operatorname{trdeg}_F F(W_2)=1$ and $\;e^{W_2}$ **is algebraic over $F(W_2)$**.*

*In particular, in case 2 the differential order of $W_2$ over $F$ is $\le1$, whereas over
$\mathbb C(x)$ it is exactly $2$ (Thm 2.5 of `third_superroot_transcendence.md`).*

*Proof.* $F(\theta)$ is a differential field ($\theta'=\theta g'/(g(1+\theta))\in F(\theta)$) with
$\operatorname{trdeg}_F F(\theta)\le1$, and $W_2$ is algebraic over $F(\theta)$ by Proposition 3.7
(applied with the Liouvillian top block $A_{d+1}$ of Lemma 1.5). Hence the differential field
$F\langle y\rangle$, $y:=W_2$, satisfies $F\langle y\rangle\subseteq\overline{F(\theta)}$ and
$\operatorname{trdeg}_F F\langle y\rangle\le1$. On $x>0$ we have $y,y',1+y\ne0$, and solving
$y'=y/\bigl(x(1+s+sy)\bigr)$, $s=yu$, for $u$ (this is the computation in the proof of Thm 2.5 there):
$$\boxed{\;s=\frac{y-xy'}{xy'(1+y)},\qquad u=e^{y}=\frac{y-xy'}{xy'\,y\,(1+y)}\;}\in\mathbb C(x,y,y')\subseteq F\langle y\rangle .$$
If $y\notin\overline F$ then $\operatorname{trdeg}_FF(y)=1=\operatorname{trdeg}_FF\langle y\rangle$, so
every element of $F\langle y\rangle$ — in particular $u$ — is algebraic over $F(y)$. $\blacksquare$

**Definition 2.6 (the crux).** Call **(E1)** the statement
> **(E1)** *$e^{W_2}$ is algebraic over $F(W_2)$, for some differential field $F$ with
> $\mathbb C(x)\subseteq F\subseteq\mathcal M$, constants $\mathbb C$, and $W_2\notin\overline F$.*

Theorem 2.5 says: **$W_2\in\mathcal E(W)$ $\Rightarrow$ (E1) holds with $F$ a $W$-elementary tower of
strictly smaller $W$-depth** (or $W_2$ descends one $W$-step for free). Refuting (E1) for all such $F$
would refute $W_2\in\mathcal E(W)$ by induction on the $W$-depth, the base case $d=0$ being Cor. 2.8.
*(Theorem 3.3 does not go that way: it refutes the membership without ever refuting (E1) in general, by
counting exponential pairs. But (E1) is what makes the count bite — it is what supplies
$\operatorname{trdeg}_{\mathbb C}K=\operatorname{trdeg}_{\mathbb C}F+1$ — and the Möbius sub-case of (E1),
Theorem 2.8, is used verbatim.)*

**The rational sub-case of (E1).** Suppose $e^{y}=G(y)$ with $G\in F(Y)$ (degree $1$ over $F(y)$).
Differentiating $e^y=G(y)$ gives $y'\bigl(G(y)-G_Y(y)\bigr)=G^{D}(y)$, where $G^{D}$ is $G$ with its
coefficients differentiated and $G_Y=\partial G/\partial Y$; and $s=ye^{y}=yG(y)$ turns Prop. 2.2 into
$y'=y/\bigl(x(1+Y(1+Y)G)|_{Y=y}\bigr)$. Since $y$ is transcendental over $F$, eliminating $y'$ gives an
**identity in $F(Y)$**:
$$\boxed{\;x\bigl(1+Y(1+Y)G\bigr)\,G^{D}\;=\;Y\,\bigl(G-G_Y\bigr)\;}\tag{$\spadesuit$}$$

**Proposition 2.7 (what $(\spadesuit)$ forces) [PROVED].** Write $G=P/Q$ with $P,Q\in F[Y]$ coprime,
$Q$ monic, $p=\deg P$, $q=\deg Q$, $a_p:=$ leading coefficient of $P$. Then $(\spadesuit)$ is equivalent to
$$x\bigl(Q+Y(1+Y)P\bigr)\bigl(P^{D}Q-PQ^{D}\bigr)=Y\,Q\,\bigl(PQ-P_YQ+PQ_Y\bigr),\tag{$\spadesuit\spadesuit$}$$
and it implies
1. $q\le p+1$;
2. if $G$ is regular at $Y=0$ then $G(0)\in\mathbb C$ (put $Y=0$ in $(\spadesuit)$: $G^{D}(0)=0$);
3. if $a_p'\ne0$ then $q=p+1$ **and** $a_p'=1/x$, i.e. $a_p=\ln x+\mathrm{const}$ and $\ln x\in F$;
4. if $a_p'=0$ then **either** $p=q$ and $\bigl(a_{p-1}-a_pb_{q-1}\bigr)'=1/x$ (so $\ln x\in F$), where
   $b_{q-1}$ is the sub-leading coefficient of $Q$, **or** that combination also vanishes, in which case
   $p\ge q+1$ and the same analysis repeats one coefficient lower. **The cascade is not carried out
   here**, so items (1) and (2) are unconditional while "$\ln x\in F$" is established only in the two
   leading branches (3) and (4)-first-alternative. *(Referee round 1, defect §E: round 0's verdict rows
   claimed "$\ln x\in F$" outright.)* Nothing downstream uses it — Theorem 3.3 needs only Theorem 2.8.

*Proof.* $(\spadesuit\spadesuit)$: clear denominators, using $G^{D}=(P^{D}Q-PQ^{D})/Q^{2}$,
$G-G_Y=(PQ-P_YQ+PQ_Y)/Q^{2}$, $1+Y(1+Y)G=(Q+Y(1+Y)P)/Q$. The right side of
$(\spadesuit\spadesuit)$ has degree **exactly** $p+2q+1$ with leading coefficient $a_p\ne0$
($\deg P_YQ=\deg PQ_Y=p+q-1<p+q=\deg PQ$). On the left, $Q$ monic makes $\deg Q^{D}\le q-1$, so
$\deg(P^{D}Q-PQ^{D})\le p+q$ with $Y^{p+q}$-coefficient $a_p'$; and
$\deg\bigl(Q+Y(1+Y)P\bigr)=\max(q,p+2)$. If $q\ge p+2$ the left side has degree
$\le q+p+q=p+2q<p+2q+1$ — impossible; hence (1). Given (1), $\deg(Q+Y(1+Y)P)=p+2$ with leading
coefficient $a_p$, so the left side has degree $\le(p+2)+(p+q)=2p+q+2$ with top coefficient
$x\,a_p\,a_p'$. If $a_p'\ne0$ this is an equality, and matching degrees and top coefficients with the
right side gives $2p+q+2=p+2q+1$ and $x a_pa_p'=a_p$, which is (3). If $a_p'=0$, the
$Y^{p+q-1}$-coefficient of $P^{D}Q-PQ^{D}$ is $a_{p-1}'-a_pb_{q-1}'$ and the same matching gives
$2p+q+1=p+2q+1$ and $x a_p(a_{p-1}'-a_pb_{q-1}')=a_p$, which is (4) ($a_p\in\mathbb C$ lets the
derivative be collected). (2) is the substitution $Y=0$ in $(\spadesuit)$, legitimate when $Q(0)\ne0$.
$\blacksquare$

**Theorem 2.8 (the Möbius case of (E1) is impossible) [PROVED; every branch verified with `sympy`].**
*There is no differential field $F$ as in Definition 2.6 and no $G=\dfrac{aY+b}{cY+d}\in F(Y)$
($ad-bc\ne0$) with $e^{W_2}=G(W_2)$. Equivalently: $e^{W_2}$ is not a Möbius function of $W_2$ with
coefficients in any such $F$ — in particular $e^{W_2}\ne\alpha/W_2+\beta$ and $e^{W_2}\ne\alpha W_2+\beta$.
Degenerate case, for use in Theorem 3.3: if $ad-bc=0$ then $G$ is constant, and $e^{W_2}\in\mathbb C$ forces
$0=(e^{y})'=e^{y}y'$, hence $y'=0$ and $W_2\in\mathbb C$ — false. So the conclusion holds for **every**
$G$ with numerator and denominator of degree $\le1$, degenerate or not.*

*Proof.* Expand $(\spadesuit)$ for $G=(aY+b)/(cY+d)$ and equate the coefficients of the numerator
polynomial in $Y$ (legitimate: $y$ is transcendental over $F$). Normalise by scaling numerator and
denominator.

*Case $c=0$, so $G=aY+b$ after scaling $d=1$.* The coefficients of $Y^{4},\dots,Y^{0}$ are
$$xaa',\quad x(aa'+ab'+ba'),\quad xab'+xba'+xbb'-a,\quad xbb'+xa'+a-b,\quad xb' .$$
The last gives $b'=0$; the first gives $a=0$ or $a'=0$. If $a=0$ the list collapses to $(-b,0)$, so
$b=0$ and $G\equiv0$, impossible ($G=e^{y}\ne0$). If $a'=0$ the list collapses to $(-a,\,a-b,\,0)$, so
$a=0$ — the same contradiction.

*Case $c\ne0$, scaled to $c=1$, $G=(aY+b)/(Y+d)$.* The $Y^{5}$- and $Y^{0}$-coefficients are
$$xaa'=0,\qquad xd\,(db'-bd')=0 .$$
 • *$a=0$.* Here $b\ne0$ (else $G\equiv0$, impossible as $G=e^{y}$). The $Y^{3}$-coefficient is
 $b(xb'-1)$, so $b'=1/x$. If $d=0$ then $G=b/Y$ and, **recomputing the degenerate identity directly**
 (setting $d\equiv0$ in the generic coefficient list is not legitimate — its two lowest coefficients then
 vanish identically), $(\spadesuit)\cdot Y$ reads $xb'(1+b+bY)=bY+b$: the $Y^{1}$ relation gives $b'=1/x$
 and the **$Y^{0}$-coefficient** is then $1$ — contradiction. *(Referee round 1, fix 7: round 0 wrote
 "$Y^{1}$-coefficient".)* If $d\ne0$ then $db'=bd'$, i.e.
 $d=\lambda b$ with $\lambda\in\mathbb C$, and the $Y^{2}$-coefficient becomes $1-2\lambda b^{2}$; with
 $\lambda$ constant and $b=\ln x+\mathrm{const}$ nonconstant this cannot vanish.
 • *$a\ne0$, hence $a'=0$, $a\in\mathbb C^{\times}$.* If $d=0$ then $G=a+b/Y$ and the degenerate identity,
 again recomputed directly, is $xb'\bigl(1+b+(a+b)Y+aY^{2}\bigr)=aY^{2}+bY+b$: the $Y^{2}$ relation gives
 $xb'a=a$, i.e. $b'=1/x$, and the $Y^{1}$ relation then gives $a+b=b$, i.e. $a=0$ — contradiction.
 If $d\ne0$ then $db'=bd'$, i.e. $b=\mu d$ with $\mu\in\mathbb C$; the $Y^{4}$-coefficient is
 $-a\bigl(x(a-\mu)d'+1\bigr)$, so $d'=\dfrac{1}{x(\mu-a)}$ (in particular $\mu\ne a$ and $d$ is
 nonconstant), and the $Y^{3}$-coefficient then reduces to $-a(2d-1)$, forcing $d=\tfrac12$ —
 contradicting $d'\ne0$. $\blacksquare$

**Remark 2.8.1.** Theorem 2.8 contains, as the special case $G=\alpha/Y+\beta$, the statement that no
$\mathbb Q$- (or $\mathbb C$-) linear relation $m_1W_2+m_2\,W_2e^{W_2}\in F$ can hold with $m_2\ne0$;
this is exactly the "exceptional case" that the relative Ax–Schanuel lemma of §3 has to leave open, so
Theorems 2.8 and 3.3 are complementary, not overlapping.

---

## 3. (R3) Literature, the general statement, and the exact remaining gap

### 3.1 What the literature does and does not contain (searches of 2026-08-27)

**Read at source in this file.** Rosenlicht 1969 — the **Theorem** (p. 18), the **Proposition** (p. 21)
and **its proof** (p. 21), all quoted verbatim in §1.1 from the Numdam PDF. **[CITED]** This is new
relative to `third_superroot_transcendence.md` §2.4, which quoted the statements but not the proof; the
proof is what Reading 1.1.1 and Theorem 1.7 rest on.

**Records verified, content not read here.**
* M. Rosenlicht, *On Liouville's theory of elementary functions*, **Pacific J. Math. 65** (1976), no. 2,
  485–492 (Project Euclid `pjm/1102866806`; MSP `pjm/1976/65-2/p19`). Record verified 2026-08-27. Its
  abstract advertises "simplified demonstrations of Liouville's basic results on elementary integration
  … and elementary solution of transcendental equations, together with their generalizations", via
  $k$-derivations $D:K\to M$. So it is the *same* Liouvillian/elementary universe, re-proved more
  cleanly; nothing in the record indicates a step type beyond (a)–(c). **[CITED-unverified]**
* M. F. Singer, *Liouvillian first integrals of differential equations*, **Trans. Amer. Math. Soc. 333**
  (1992), 673–688. Record verified; content **[CITED-unverified]**. As `third_superroot_transcendence.md`
  §3.3 already records, this is a Darboux-type normal form for *integrating factors of planar polynomial
  vector fields*, and the relevant vector field here **is** Liouvillian-integrable (its first integrals
  $se^{-y}/y$, $xe^{-s}/y$ are exhibited there), so the criterion returns "integrable" and decides
  nothing about compositional inversion. **This route is confirmed dead** for the present question.
* M. Rosenlicht and M. F. Singer, *On elementary, generalized elementary, and Liouvillian extension
  fields* (1977) — generalized-elementary towers, still types (a)–(c). **[CITED-unverified]**
* M. Bronstein, R. M. Corless, J. H. Davenport, D. J. Jeffrey (2008) — the $n=1$ case; already reproved
  from Rosenlicht in `third_superroot_transcendence.md` Thm 2.7. Record verified, content not read here:
  **[CITED-unverified]**. *(Referee round 1, fix 9: round 0 tagged this **[CITED]**, contradicting its own
  "record verified, content not read".)*
* J. Ax, *On Schanuel's conjectures*, **Ann. of Math. (2) 93** (1971), 252–268 — used via Kirby,
  `arXiv:0708.1352`, Thm 1.1; see §3.2. **[CITED at a secondary source]**
* J. Kirby, *The theory of the exponential differential equations of semiabelian varieties*,
  `arXiv:0708.1352`, **Theorem 1.1** — read at source by the referee (round 1, §F.1) and quoted verbatim
  in §3.2. **[CITED at a secondary source]** (secondary *for Ax*; the Kirby statement itself was read).
* *Lead, not followed here:* "Liouvillian solutions of first-order non-linear differential equations",
  `arXiv:1512.03615` — first-order ADEs over Liouvillian base fields is exactly the shape that statement
  (E1) has after Theorem 2.5. Round 0 flagged this as the most promising unexamined source; after
  Theorem 3.3 it is no longer needed for the main question, and would bear only on (E1) in general and on
  Theorem 3.4(iii). **[OPEN lead, no longer on the critical path]**

**Negative finding — a search log, not a proof [OPEN].** *(Referee round 1, fix 9: a literature search
cannot carry a [PROVED] label; round 0's "[PROVED by exhaustion of the searches performed]" is withdrawn.)*
Repeated searches for
"Lambert $W$" together with "differential field", "transcendence", "structure theorem", "tower" return
only the BCDJ circle (i.e. *$W$ is not Liouvillian*) and general Liouvillian-integrability material.
**No source was found that treats adjunction of solutions of $\theta'=\theta g'/(g(1+\theta))$**, i.e.
a step of type (d). This confirms, at a second date and with a wider net, the finding already recorded
in `third_superroot_transcendence.md` §3.3.

### 3.2 Absolute Ax, and the relative lemma that turned out to be unnecessary

**Theorem AX (Ax 1971) [CITED at a secondary source].** *Quoted from J. Kirby,* The theory of the
exponential differential equations of semiabelian varieties, `arXiv:0708.1352`, **Theorem 1.1**, which
quotes Ax 1971 (read at source by the referee, round 1, §F.1):

> "Let $F$ be a field of characteristic zero, $D$ a derivation, $C$ the constant subfield. Suppose
> $n\ge1$ and $x_1,y_1,\dots,x_n,y_n\in F$ are such that $Dx_i=Dy_i/y_i$ for each $i$, and the $Dx_i$ are
> $\mathbb Q$-linearly independent. Then $\operatorname{td}(x_1,y_1,\dots,x_n,y_n/C)\ge n+1$."

Here "$Dx_i$ $\mathbb Q$-linearly independent" $\iff$ "$x_1,\dots,x_n$ $\mathbb Q$-linearly independent
modulo $C$". *Primary source J. Ax,* On Schanuel's conjectures, *Ann. of Math. (2) **93** (1971), 252–268,
remains unread here; hence the label.* We use only the **contrapositive**: *if
$\operatorname{trdeg}_CC(x_\ast,y_\ast)\le n$ then some nontrivial integer combination $\sum m_ix_i$ lies
in $C$* (and then $\prod y_i^{m_i}\in C^{\times}$, since its logarithmic derivative is $\sum m_ix_i'=0$).

**Remark 3.2.1 (the route not needed).** Round 0 of this file reduced everything to a *relative*
Ax–Schanuel statement — "**Lemma AX-rel**: $k\subseteq K$ with the same constants, $y_i'/y_i=z_i'$,
$\operatorname{trdeg}_kk(y_1,y_2,z_1,z_2)\le1\Rightarrow$ some $m_1z_1+m_2z_2\in k$" — which was **[OPEN]**:
not located in the literature, not proved. **It is not needed.** The referee's observation (round 1, §F.2)
is that this file's own Lemma 1.4 makes the ambient tower not merely a base field but a *supply of
exponential pairs*, so the count can be run against the **absolute** constants $\mathbb C$ instead. Two
notes kept from round 0, both still correct and worth recording: the relative statement with conclusion
"$\ge n+1$" is genuinely **false** ($k=\mathbb C(x)$, $z_1=W$, $y_1=x/W$: $\operatorname{trdeg}_k=1=n$),
and absolute Ax applied *only* to the two $W_2$-pairs is satisfied with equality
($\operatorname{trdeg}_{\mathbb C}\mathbb C(y,s,u,v)=3=n+1$) and yields nothing — which is why the extra
pairs from the tower are the whole point. AX-rel in general remains **[OPEN]**; in the case actually
needed ($k$ a $W$-elementary tower) it is a theorem, by the same count.

### 3.3 The general theorem, unconditionally

**Theorem 3.3 [PROVED, unconditional].** *$W_2\notin\mathcal E(W)$. Equivalently, the third super-root
$\mathrm{sroot}_3=\exp\circ W_2\circ\ln$ lies in no $W$-elementary tower over $\mathbb C(x)$, at any finite
$W$-depth. Hence $\ell(3)\ge2$.*

*(Proof due to the referee, round 1, §F.2; reproduced here with the one degenerate branch of step (4)
supplied. It uses only Lemma 1.4, Prop. 3.7, Theorem 2.5, Theorem 2.8 and Theorem AX.)*

*Proof.* Suppose $W_2\in\mathcal E(W)$. Among all $W$-elementary towers $G$ over $\mathbb C(x)$ with
$W_2\in\overline G$, choose one for which the number $N$ of **non-algebraic** steps — those declared of
type (b), (c) or (d) in Def. 3.1 — is minimal. (Such a tower exists, and $N\in\mathbb Z_{\ge0}$, so a
minimum is attained. Replacing $G$ by $G(W_2)$, an algebraic step, we may and do assume $W_2\in G$
without changing $N$; Prop. 3.7 then applies to $G$.)

*(0) There is a $W$-step, and its last occurrence is transcendental.* If $G$ has no $W$-step it is
elementary and $W_2\in\overline G\subseteq\mathcal E$, contradicting Cor. 2.8. Let $\theta$ be the last
$W$-step, $F$ the field immediately below it, $g\in F^{\times}$ its datum. If $\theta$ were algebraic over
$F$ then $\overline{F(\theta)}=\overline F$, and Prop. 3.7 would give $W_2\in\overline F$; but $F$ is
itself a $W$-elementary tower over $\mathbb C(x)$ omitting $\theta$ and everything above it, so
$N(F)<N$ — contradicting minimality. So $\theta$ is transcendental over $F$, and by Prop. 3.7
$W_2\in\overline{F(\theta)}$.

*(1) Order drop.* By Theorem 2.5, either $W_2\in\overline F$ — again contradicting minimality, $F$ being a
shorter tower — or $y:=W_2\notin\overline F$, $\operatorname{trdeg}_FF(y)=1$ and $u:=e^{y}$ is algebraic
over $F(y)$. Assume the latter and put $K:=F(y,u)$, a differential field with constants $\mathbb C$
(Prop. 2.2: $y'\in\mathbb C(x,y,u)$, $u'=uy'$), so that
$\operatorname{trdeg}_{\mathbb C}K=\operatorname{trdeg}_{\mathbb C}F+1$.

*(2) The pair list.* Let $\theta_1,\dots,\theta_{r'}$ be the non-algebraic steps of $F$, with data
$g_1,\dots,g_{r'}$, and let $r$ be the number of them that actually raise transcendence degree, so
$\operatorname{trdeg}_{\mathbb C}F=1+r$ and $r\le r'$ (algebraic steps raise nothing). By **Lemma 1.4**
each supplies an exponential pair with both members in $F$,
$$(z_i,y_i)=\begin{cases}(g_i,\ \theta_i)&\text{exponential step},\\
(\theta_i,\ g_i)&\text{logarithmic step},\\
(\theta_i,\ g_i/\theta_i)&W\text{-step},\end{cases}\qquad y_i\ne0,\qquad y_i'/y_i=z_i' .$$
Append the two $W_2$-pairs $(z_{r'+1},y_{r'+1})=(y,\,u)$ and $(z_{r'+2},y_{r'+2})=(s,\,v)=(yu,\ x/y)$,
whose members lie in $K$ and are nonzero on $x>0$. Put $n:=r'+2$.

*(3) The count.* All $2n$ elements lie in $K$, so
$$\operatorname{trdeg}_{\mathbb C}\mathbb C(z_1,\dots,z_n,y_1,\dots,y_n)\;\le\;
\operatorname{trdeg}_{\mathbb C}K\;=\;(1+r)+1\;=\;r+2\;\le\;r'+2\;=\;n\;<\;n+1 .$$
By Theorem AX (contrapositive) the $z_i$ are $\mathbb Q$-linearly **dependent** modulo $\mathbb C$: there
are integers $m_1,\dots,m_n$, not all zero, with $\sum_im_iz_i=c\in\mathbb C$, and consequently
$\prod_iy_i^{m_i}=c_0\in\mathbb C^{\times}$.

*(4) Case B: $m_{r'+1}\ne0$ or $m_{r'+2}\ne0$.* Since $z_1,\dots,z_{r'}\in F$ and $\mathbb C\subseteq F$,
$$m_{r'+1}\,y+m_{r'+2}\,s\;=\;a\in F .$$
If $m_{r'+2}=0$ then $y=a/m_{r'+1}\in F$, contradicting $y\notin\overline F$. So $m_{r'+2}\ne0$ and
$$e^{y}=u=\frac{s}{y}=\frac{-m_{r'+1}\,y+a}{m_{r'+2}\,y}=G(y),\qquad
G(Y)=\frac{-m_{r'+1}Y+a}{m_{r'+2}Y}\in F(Y).$$
This is a quotient of two polynomials of degree $\le1$ over $F$, with determinant $-a\,m_{r'+2}$: if
$a\ne0$ it is a genuine Möbius function of $y$ over $F$, excluded by **Theorem 2.8**; if $a=0$ it is the
constant $-m_{r'+1}/m_{r'+2}\in\mathbb Q$, excluded by the degenerate clause of Theorem 2.8 (a constant
$e^{y}$ forces $y'=0$). Either way, contradiction.

*(5) Case A: $m_{r'+1}=m_{r'+2}=0$.* Let $j$ be the largest index with $m_j\ne0$; then $1\le j\le r'$. All
$z_i,y_i$ with $i<j$ lie in $F_{j-1}$, the tower field immediately below step $\theta_j$ (for an
exponential step $z_i=g_i\in F_{i-1}$ and $y_i=\theta_i\in F_i$; for a logarithmic or $W$-step
$z_i=\theta_i\in F_i$ and $y_i\in F_i$; and $F_i\subseteq F_{j-1}$ for $i<j$).
 * If $\theta_j$ is a **logarithmic or a $W$-step**, then $z_j=\theta_j$ and
   $m_j\theta_j=c-\sum_{i<j}m_iz_i\in F_{j-1}$, so $\theta_j\in F_{j-1}$ and $F_j=F_{j-1}$: **delete** the
   step from the generator list. Every field of the tower is unchanged, so every later datum still lies
   where it must.
 * If $\theta_j$ is an **exponential step**, then $y_j=\theta_j$ and
   $\theta_j^{\,m_j}=c_0\cdot\prod_{i<j}y_i^{-m_i}\in F_{j-1}$ (the exponents of $y_{r'+1},y_{r'+2}$ and of
   every $y_i$ with $i>j$ are zero), so $\theta_j$ is **algebraic** over $F_{j-1}$: replace the step by an
   algebraic step.
In both cases we obtain a $W$-elementary tower with the same fields — hence still with
$W_2\in\overline{\ \cdot\ }$ — and with $N-1$ non-algebraic steps, contradicting minimality.

Both cases being contradictory, no such $G$ exists: $W_2\notin\mathcal E(W)$. $\blacksquare$

**Remark 3.3.1 (why this does not prove too much).** Two checks, both from the referee's §F.2 and both
re-verified here. (i) *Applied to $W$ itself*, which **is** in $\mathcal E(W)$: $W$ supplies only **one**
exponential pair $(W,\ x/W)$ — its own exponential $e^{W}=x/W$ already lies in $\mathbb C(x,W)$, so there is
no second one — whence $n=r'+1$ and the count gives $\operatorname{trdeg}\le r+2\le n+1$: no contradiction.
The entire force of the argument is that $W_2$ carries **two** exponentials, $e^{W_2}$ and
$e^{W_2e^{W_2}}=x/W_2$, inside a $\operatorname{trdeg}$-$1$ extension of $F$ (Theorem 2.5). (ii) *Applied to
a redundant tower* ($\theta_1=\ln x$, $\theta_2=\ln x^{2}$): step (5) finds $2z_1-z_2=0$ and deletes
$\theta_2$, rather than manufacturing a contradiction.

**Remark 3.3.2 (the ingredients, and where each is used).** Lemma 1.4 supplies the tower pairs; Prop. 3.7
puts $W_2$ over the last $W$-step; Theorem 2.5 converts that into the $\operatorname{trdeg}$-$1$ statement
that makes the count bite; Theorem AX produces the relation; Theorem 2.8 kills the only branch of the
relation that touches $W_2$. Theorems 2.2 and 2.3 and Prop. 2.7 are **not** used — they are now
independent depth-$1$ statements, superseded in strength by Corollary 3.3.2 but not by method.

**Corollary 3.3.2 (any elementary datum; the "smallest open case" is closed) [PROVED].** *$W_2$ is not
algebraic over $F\bigl(W(g)\bigr)$ for any elementary $F$ and any $g\in F^{\times}$; equivalently
$W_2\ne A\bigl(x,W(g)\bigr)$ for $A$ algebraic in both arguments and $g$ elementary.*

*Proof.* $F(W(g))$ is a $W$-elementary tower over $\mathbb C(x)$, so its algebraic closure lies in
$\mathcal E(W)$; apply Theorem 3.3. $\blacksquare$

This closes what `third_superroot_transcendence.md` Rem. 3.7.1 and §4.3 call **"the smallest open case"** —
$A(x,W(h))$ with $h$ elementary but not rational — which Cor. 4.3 (only $W\circ g$) and Cor. 4.4 (only
$h$ rational, only $F=\mathbb C(x)$) there could not reach, and which Theorem 2.3 above reached only for
rational $h$. *(Pointer for the lead: `third_superroot_transcendence.md` Rem. 3.7.1, §4.3 Cor. 4.3/4.4 and
§5.3 item 2 should be updated; that file is **not** edited from here.)*

**Theorem 3.4 (general $n$) [PROVED, conditional on two ingredients].** *For every $n\ge2$,
$W_n\notin\mathcal E(W)$, provided (ii) $\mathbb C(x)\langle W_n\rangle=\mathbb C(x,W_n,E_1,\dots,E_{n-1})$
— the expected exact-order statement, `third_superroot_transcendence.md` Rem. 4.2, **[OPEN]** for $n\ge3$
and **[PROVED]** for $n=2$ — and (iii) the analogue of Theorem 2.8 for $W_n$. (Round 0's ingredient (i),
Lemma AX-rel, has dropped out.)*

*Proof sketch (the only steps that differ from Thm 3.3).* Lemma 1.5, Prop. 3.7 and the minimality descent
are already uniform in $n$. Theorem 2.5's proof used, for $n=2$, that $E_1=e^{y}\in\mathbb C(x,y,y')$; for
general $n$ that role is played by (ii), which puts every $E_i$ in
$\mathbb C(x)\langle y\rangle\subseteq F\langle y\rangle$, hence algebraic over $F(y)$, so
$\operatorname{trdeg}_{\mathbb C}K=\operatorname{trdeg}_{\mathbb C}F+1$ still holds with
$K:=F(y,E_1,\dots,E_{n-1})$. Appending the $n$ pairs $(N_{i-1}(y),\,E_i)$, $i=1,\dots,n$ (note
$N_{n-1}(y)=\ln x-\ln y$ and $E_n=x/y\in\mathbb C(x,y)$ for every $n$) gives $n_{\text{tot}}=r'+n$ pairs
against $\operatorname{trdeg}\le r+2\le r'+2\le n_{\text{tot}}$ whenever $n\ge2$, so Theorem AX again
forces a relation; Case A is unchanged, and Case B yields $\sum_{i}m_i\,yE_{i-1}\in F$, which (iii) must
exclude. $\blacksquare$

## 4. Consequences

### 4.1 For `super_root_path.md` §5 (the grading $\ell$)

Recall $\mathrm{sroot}_h=\exp\circ W_{h-1}\circ\ln$ with $\exp,\ln\in\mathcal E$ invertible in
$\mathcal E$, so $\mathrm{sroot}_h\in\mathcal E(W)\iff W_{h-1}\in\mathcal E(W)$. There $\ell(h)=0,1,\ge2$
according as $\mathrm{sroot}_h\in\mathcal E$, $\in\mathcal E(W)\setminus\mathcal E$, or neither — note this
is a statement about membership at **any** $W$-depth, not about depth $1$.

* **[PROVED]** $\boxed{\ell(3)\ge2}$, unconditionally (Theorem 3.3): $\mathrm{sroot}_3$ is neither
  elementary nor in $\mathcal E(W)$. The entry "$\ell(3)$ is **[OPEN]**" at `super_root_path.md` §5.2 —
  which is what that file actually says — should become "$\ell(3)\ge2$ **[PROVED]**". *(Referee round 1,
  fix 3: round 0 mis-quoted that entry as already narrowed to $\ell(3)\in\{1\}\cup\{\ge2\}$.)*
* **[PROVED]** $\mathrm{sroot}_3$ is not $\exp\circ W\circ g\circ\ln$ for **any** elementary $g$, and more
  generally $W_2$ is not algebraic over $F(W(g))$ for any elementary $F$ and any elementary datum
  $g\in F^{\times}$ (Cor. 3.3.2) — the strongest depth-$1$ statement, and now a corollary of the
  all-depths theorem rather than a separate result.
* **[PROVED]** *(depth-$1$ structure, kept because it is proved by a different and reusable method)* if
  $\mathrm{sroot}_3$ were in $\mathcal E(W)$ **at $W$-depth $1$** — a strictly stronger hypothesis than
  $\ell(3)=1$ — then the witnessing $W$-step would have a non-rational datum $g$ (Theorem 2.3), and the
  surrounding elementary field would be irrelevant, only $\mathbb C(x)\langle g\rangle$ mattering
  (Theorem 2.2). *(Referee round 1, fix 3: round 0 wrote "$\ell(3)=1$ — i.e. $\mathrm{sroot}_3\in
  \mathcal E(W)$ at $W$-depth 1", conflating the two.)*
* **[PROVED]** *(structure, now vacuous but not wrong)* Theorems 2.5 and 2.8 say that any hypothetical
  membership would force the differential order of $W_2$ to drop from $2$ to $\le1$ over the field below
  the last $W$-step, and would force $e^{W_2}$ to be algebraic-but-not-Möbius over $F(W_2)$. Theorem 3.3
  shows no such $F$ exists.
* **[PROVED, conditional]** $\ell(h)\ge2$ for every finite $h\ge4$ under the two remaining ingredients of
  Theorem 3.4.

### 4.2 For `inverse_structure.md` §5 (the $\mathcal K_r$ ladder, $\mathcal K_4$ vs $\mathcal K_3$)

By Theorem 5.5 there, $\mathcal K_r=\mathcal E(W)$ for **every** $r\in(1,3]$; the class does not
stratify inside $(1,3]$. The two open questions of Remark 5.6 are **(O1)** is the third super-root in
$\mathcal K_4$? and **(O2)** is $\mathcal K_4=\mathcal K_3(\{\psi_a,\psi_a^{-1}\})$?

1. **[PROVED, unconditional] $\mathrm{sroot}_3\notin\mathcal K_3$, and (O1) $\Rightarrow
   \mathcal K_3\subsetneq\mathcal K_4$.** Since $\mathcal K_3=\mathcal E(W)$ and Theorem 3.3 gives
   $\mathrm{sroot}_3\notin\mathcal E(W)$, an affirmative answer to (O1) separates the two classes
   outright; contrapositively, if $\mathcal K_4=\mathcal K_3$ then (O1) is answered **no**. Before
   Theorem 3.3 these were logically independent open questions.
2. **[PROVED, unconditional]** The §5.3 wish-list there is now **fully discharged for this conclusion**:
   item (1) by Def. 3.1 and Prop. 3.2; item (4) by Thm 2.7; **item (2)**, "a structure theorem for such
   towers … a normal form controlling which new $W$-monomials can occur", by the combination Lemma 1.4 +
   Prop. 3.7 + Thm 2.5 + Theorem AX + Thm 2.8 that constitutes Theorem 3.3 — the "normal form" turns out
   to be a *counting* statement, not a monomial classification; and **item (3)**, the Hardy-field /
   transseries closure, is **not needed at all**. Cor. 2.4.1 explains why the asymptotic route was hard
   and why abandoning it was right: at depth $1$ the competitor $W(\ln x)$ matches $W_2$ to all orders on
   the leading scale, separating only at $-\frac{\ln\ln\ln x}{\ln x}\bigl(1-\frac{2}{\ln\ln x}+\cdots\bigr)$.
3. **[PROVED, unconditional]** The §5.3 closing sentence there — "the ladder is proved to rise once
   ($\mathcal E\subsetneq\mathcal E(W)$) and is not proved to rise again" — should now read: ***the ladder
   is proved to rise twice***: $\mathcal E\subsetneq\mathcal E(W)$ and $\mathrm{sroot}_3\notin\mathcal E(W)$,
   so whatever class contains the third super-root strictly contains $\mathcal E(W)=\mathcal K_3$.
   *(Pointers for the lead, files **not** edited from here: `inverse_structure.md` §5.3 (headline, wish-list
   items (2),(3), closing sentence) and §5.6 Rem. 5.6 (O1); `super_root_path.md` §5.1, §5.2;
   `third_superroot_transcendence.md` §0 verdict table, Rem. 3.7.1, Problem 3.6, §4.3, §4.4, §5.2 rung (C),
   §5.3 items 1–2.)*


## 5. Summary: the ladder of results, and what remains

| label | statement | status |
|---|---|---|
| **1.4** | the $W$-step supplies the exponential pair $(g/\theta,\theta)$; (H0),(H2),(H3) all hold over $F$ — **the key to §3.3** | **[PROVED]** |
| **1.5** | $W$-elementary towers $=$ Liouvillian blocks separated by single $W$-steps | **[PROVED]** |
| **1.7** | the **naive (pair-wise)** relaxation of (H1) is false, with $\theta=W(x)$ over $k=\mathbb C(x)$ as counterexample; a **count-based** extension is not excluded, and §3.3 gives one | **[PROVED]** as qualified |
| **2.1** | sandwich descent past a Liouvillian block below a $W$-step | **[PROVED]** |
| **2.2** | at $W$-depth $1$, only $\mathbb C(x)\langle g\rangle$ matters, not the ambient elementary field | **[PROVED]** |
| **2.3** | $W_2\notin\overline{F(W(h))}$ for every elementary $F$, every $h\in\mathbb C(x)$ | **[PROVED]** (superseded in strength by Cor. 3.3.2, not in method) |
| **2.4/2.4.1** | $W_2=\ln\ln x-\ln\ln\ln x+o(1)$; $W_2-W(\ln x)=-\frac{LLL}{L}(1-\frac2{LL}+\cdots)$; growth alone cannot separate at depth $1$ | **[PROVED]** |
| **2.5** | order drop: $W_2\in\mathcal E(W)\Rightarrow e^{W_2}$ algebraic over $F(W_2)$, $F$ below the last $W$-step | **[PROVED]** |
| **2.7** | $(\spadesuit)$: $q\le p+1$, $G(0)\in\mathbb C$ **[PROVED]**; "$\ln x\in F$" in the two leading branches only, the degenerate cascade **[OPEN]** and unused | **[PROVED]** as qualified |
| **2.8** | $e^{W_2}$ is not a Möbius (or constant) function of $W_2$ over any such $F$ | **[PROVED]** |
| **3.3** | **$W_2\notin\mathcal E(W)$; $\ell(3)\ge2$; $\mathrm{sroot}_3\notin\mathcal K_3$** | **[PROVED, unconditional]** |
| **3.3.2** | $W_2\notin\overline{F(W(g))}$ for every elementary $F$ and every elementary $g$ — the "smallest open case" of `third_superroot_transcendence.md` Rem. 3.7.1 | **[PROVED]** |
| **3.4** | $W_n\notin\mathcal E(W)$, $n\ge3$ | conditional on **two** ingredients (exact order; a Möbius analogue) |
| **AX** | absolute Ax 1971, via Kirby `arXiv:0708.1352` Thm 1.1 | **[CITED at a secondary source]** |
| **AX-rel** | relative Ax–Schanuel | **[OPEN]** and **unnecessary** |

### 5.1 What remains

The main question of the card — *is $W_2\in\mathcal E(W)$?* — is **answered: no, unconditionally.** What
is left is smaller and clearly labelled.

1. **$W_n$ for $n\ge3$** (Theorem 3.4): needs (ii) the exact-order statement
   $\mathbb C(x)\langle W_n\rangle=\mathbb C(x,W_n,E_1,\dots,E_{n-1})$ — `third_superroot_transcendence.md`
   Rem. 4.2, an elimination computation, likely mechanisable — and (iii) a Möbius-exclusion analogue of
   Theorem 2.8, i.e. the analysis of $(\spadesuit)$ for $W_n$. Both are concrete and finite.
2. **The degenerate cascade of $(\spadesuit)$** (Prop. 2.7 item (4)): would upgrade "$\ln x\in F$" from
   two branches to all. Nothing depends on it; it is a loose end, not a gap.
3. **Lemma AX-rel in general** (§3.2, Rem. 3.2.1): still not located and still unproved, but no longer on
   any critical path. In the case this file needed — $k$ a $W$-elementary tower — it is a theorem, by the
   count of §3.3.
4. **Bibliographic**: read Ax 1971 Theorem 3 at source, to upgrade **[CITED at a secondary source]** to
   **[CITED]**. Purely a label; the statement was read at Kirby Thm 1.1 and is correct.

Round 0's ranked attack list is superseded: its route 1 (read Ax) survives only as item 4 above, and its
route 2 (finish $(\spadesuit\spadesuit)$ beyond Möbius) is **not needed at all** — only the Möbius branch
ever arises, because the relation produced in §3.3 step (4) is linear by construction.

### 5.2 What is *not* claimed

Theorem 3.3 is unconditional, but it rests on Theorem AX, whose primary source (Ax 1971) has **not** been
read here — only Kirby's Thm 1.1, which quotes it. No claim is made about definability of $W$ in
$\mathbb R_{\mathrm{an,exp}}$, about Hardy-field closure, or about the content of Ax 1971, Rosenlicht 1976,
Singer 1992, Bronstein et al. 2008 or Rosenlicht–Singer 1977 beyond their bibliographic records — those are
all **[CITED-unverified]**. The only primary source read in full here is Rosenlicht 1969, quoted verbatim.
No claim is made for $W_n$, $n\ge3$, beyond the conditional Theorem 3.4. The §3.1 literature finding is a
search log, not a theorem.

---

## 6. Referee round 1 — changes

Report: `theorems/W2_in_EW_REFEREE.md` (441 lines), verdict *accept after revision*; **no false theorem
found**, and no counterexample to any claim. The referee independently re-derived $(\spadesuit)$, re-ran
every branch of Theorem 2.8 in `sympy` from its own coefficient list, re-read Rosenlicht 1969 at source
against the transcriptions in §1.1, read Kirby `arXiv:0708.1352` Thm 1.1, and reproduced the Prop. 2.4
numerics at 60 dps. Its ten ranked fixes, and what was done:

1. **[MAJOR — adopted] Theorem 3.3 is unconditional.** The referee's §F.2 feeds this file's own Lemma 1.4
   pairs into **absolute** Ax alongside the two $W_2$-pairs, making $n=r'+2$ exceed
   $\operatorname{trdeg}_{\mathbb C}K=r+2$; the forced $\mathbb Q$-relation either produces the Möbius
   equation killed by Thm 2.8 or shortens the tower against minimality. §3.3 rewritten with the proof in
   full, credited to the referee. **One gap supplied here:** step (4)'s map is degenerate when $a=0$
   (then $G$ is constant), which Thm 2.8's $ad-bc\ne0$ hypothesis does not cover; the degenerate clause was
   added to Thm 2.8 ($e^{W_2}\in\mathbb C\Rightarrow W_2'=0$) and step (4) now splits on $a$. Verified
   independently: the count, the minimality descent in both branches of step (5), and both sanity checks
   (the argument correctly fails for $W$, which supplies only one pair, and correctly deletes a redundant
   $\ln x^{2}$ step rather than manufacturing a contradiction).
2. **[adopted] Corollary 3.3.2** — $W_2\notin\overline{F(W(g))}$ for arbitrary elementary $F$ *and
   arbitrary elementary datum $g$ — added, closing what `third_superroot_transcendence.md` Rem. 3.7.1
   calls "the smallest open case". Pointers for the lead listed in §4.2 item 3; that file is not edited.
3. **[fixed] §4.1 bullet 2** conflated $\ell(3)=1$ with $W$-depth $1$; the depth-$1$ hypothesis is strictly
   stronger. Rewritten, and the mis-quotation of `super_root_path.md` §5.2 (which reads simply
   "$\ell(3)$ is **[OPEN]**") corrected.
4. **[fixed] Prop. 2.7 item (4)** — the degenerate cascade is not carried out, so "$\ln x\in F$" holds only
   in the two leading branches. Qualified in the statement and in both verdict tables (§0, §5); flagged in
   §5.1 item 2 as a loose end that nothing depends on.
5. **[fixed] Theorem 1.7** — restated as refuting the **naive (pair-wise)** relaxation of (H1) only, with
   the verdict rows in §0 and §5 qualified and Cor. 1.8(1) now pointing forward to §3.3, which supplies
   exactly the count-based extension that Thm 1.7 does *not* exclude.
6. **[fixed] Lemma 2.1** — $L'$ is now the finitely generated $F(\theta)(y,u)$, not $\overline{F(\theta)}(u)$,
   matching Rosenlicht's $k(t_1,\dots,t_\nu)$.
7. **[fixed] Theorem 2.8, $d=0$ sub-cases** — it is now said explicitly that these coefficients come from a
   *direct recomputation of the degenerate identity* (specialising the generic-$d$ list is illegitimate,
   as its two lowest coefficients vanish identically), and "$Y^{1}$-coefficient is $1$" corrected to
   "$Y^{0}$-coefficient".
8. **[fixed] Theorem 2.3's proof** — "$\mathbb C(x)\langle h\rangle=\mathbb C(x)$" replaced by the
   inclusion $\subseteq$, which is all the argument uses and is immediate.
9. **[fixed] Labels** — Bronstein et al. 2008 lowered to **[CITED-unverified]** (matching this file's own
   "record verified, content not read"); the §3.1 literature finding relabelled a **search log [OPEN]**,
   not [PROVED]; absolute Ax raised to **[CITED at a secondary source]** with Kirby `arXiv:0708.1352`
   Thm 1.1 quoted verbatim in §3.2. AX-rel demoted to Remark 3.2.1, **[OPEN]** and unnecessary.
10. **[adopted] Cor. 2.4.1** — the referee's next-order factor $\bigl(1-\tfrac{2}{\ln\ln x}\bigr)$ recorded
    and boxed, and its two extra numeric rows ($\log_{10}x=10^{4},10^{6}$, where the ratio tracks
    $1-2/LL$ to three digits) appended to the table.

**Not changed, deliberately.** Theorems 2.2, 2.3 and Prop. 2.7 are kept although Cor. 3.3.2 is stronger:
they are proved by a different method (sandwich descent + Rosenlicht's Proposition; the functional
equation $(\spadesuit)$), they are the source of Theorem 2.8 on which §3.3 depends, and Rem. 3.3.2 records
which of them §3.3 actually uses. Section §1's negative result (Thm 1.7) is kept for the same reason: it
is what forced the search for a count-based argument in the first place.
