# Transcendence of the third super-root: $W_2$ against $\mathcal E$, the Liouvillian class, and $\mathcal E(W)$

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card 996ea378. — Referee round 1 (2026-08-27): rungs (A) and (B) closed.**

Companion to `inverse_structure.md` §5 (the transcendence ladder, $\mathcal E(W)$,
$\mathcal K_r$) and `super_root_path.md` §1, §5 ($N_n$, $W_n$, the grading $\ell$). Nothing in those
files is edited; this file only *adds* to their **[OPEN]** entries.

## 0. Objects, conventions, and the verdict table

Throughout, $\mathbb C$ is the constant field, all differential fields have characteristic $0$ and
field of constants $\mathbb C$, and $D=\,'$ denotes $d/dt$ or $d/dx$ as indicated. "Germ" means germ
of a (possibly multivalued) analytic function; all field-theoretic statements below take place in a
fixed differential field $\mathcal M$ of germs at a point of some fixed domain on which every
function named is analytic, and $\overline{F}$ denotes algebraic closure **inside $\mathcal M$**.

**Definition 0.1 (the nesting; `super_root_path.md` Def. 1.1).** $N_0(t)=t$, $N_n(t)=t\,e^{N_{n-1}(t)}$.
So $N_1(t)=te^t$, $N_2(t)=te^{te^t}$. On $t>0$ each $N_n:(0,\infty)\to(0,\infty)$ is an increasing
bijection; $W_n:=N_n^{-1}$, $W_1=W$ (Lambert), and $\mathrm{sroot}_{n+1}=\exp\circ W_n\circ\ln$.

**Definition 0.2 (exponential coordinates).** For a fixed germ $y$ put
$$E_1:=e^{y},\qquad E_{i}:=e^{\,y E_{i-1}}\ (i\ge2),\qquad\text{so } E_i=e^{N_{i-1}(y)},\quad N_i(y)=yE_i .$$

**Definition 0.3 (classes).** $\mathcal E$ = elementary functions (Liouville): the union of all
differential field extensions of $\mathbb C(x)$ built by finitely many algebraic, exponential
($\theta'/\theta=g'$) and logarithmic ($\theta'=g'/g$) steps, closed under composition. *Liouvillian*
allows the same steps but with $\theta'=g$ in place of $\theta=\log g$ — i.e. arbitrary integrals; so
$\mathcal E\subseteq\mathcal L$ (Liouvillian) — exactly Rosenlicht's notion, quoted verbatim in §2.4
and used in Theorem 2.7. $\mathcal E(W)$ is defined precisely in §3.

**Verdict table (this file).**

| claim | status |
|---|---|
| **$W_n$ lies in no Liouvillian extension of $\mathbb C(x)$, every $n\ge1$** | **[PROVED]** (Thm 2.7), via Rosenlicht 1969 **[CITED, read at source]** |
| **$W_2\notin\mathcal E$; $N_2$ is not a Ritt chain; $\ell(3)\ne0$** | **[PROVED]** (Cor. 2.8, Cor. 2.9) |
| Ritt reduction: $W_n\in\mathcal E\iff N_n$ is a Ritt chain | **[PROVED]** (Thm 1.5), Ritt **[CITED]** |
| a Ritt chain of length $n$ satisfies an *autonomous* ADE of order $\le n+1$ | **[PROVED]** (Thm 1.6) |
| $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_n\rangle=n+1$; $N_n\notin\mathfrak C_{n-1}$ | **[PROVED] for $n\le2$** (Thm 1.7, Cor. 1.8); **[OPEN]** for $n\ge3$ |
| $N_1\notin\mathfrak C_1$, and $N_n\notin\mathfrak C_1$ via a $\log$ last step | **[PROVED]** (Thm 1.9, Thm 1.9$'$), Kolchin–Ostrowski **[CITED]** |
| $t,e^{t},e^{te^{t}},\dots,e^{N_{n-1}(t)}$ algebraically independent over $\mathbb C$ | **[PROVED]** (Thm 2.1) |
| exact first-order system for $y=W_n(x)$ over $\mathbb C(x,y,E_1,\dots,E_{n-1})$ | **[PROVED]** (Prop. 2.2) |
| $W_n$ ($n\ge2$) satisfies **no** first-order algebraic ODE over $\mathbb C(x)$ | **[PROVED]** (Thm 2.4) |
| $W_2$ has differential order exactly $2$ over $\mathbb C(x)$ | **[PROVED]** (Thm 2.5) |
| $\mathcal E(W)$ as a differential-field tower | **Definition 3.1** |
| $W_2$ is not $W$ of an elementary function | **[PROVED]** (Thm 3.4 + Cor. 2.8) |
| only the $W$-steps of a tower can carry $W_n$: $W_n$ is algebraic over the field at the last $W$-step | **[PROVED]** (Prop. 3.7) |
| $W_2\notin\mathcal E(W)$ | **[OPEN]** — reduced to Problem 3.6, sharpened by Prop. 3.7 |
| everything above is uniform in $n$ | **[PROVED]** where marked (§4) |

---

## 1. (A) The Ritt route: $W_n$ elementary $\iff$ $N_n$ is a chain

### 1.1 Ritt chains

**Definition 1.1 (chain).** A germ $F$ is a **Ritt chain of length $n$** if
$$F=A_0\circ\gamma_1\circ A_1\circ\gamma_2\circ\cdots\circ\gamma_n\circ A_n$$
where each $A_i$ is an algebraic function of **one** variable (i.e. $A_i(z)$ satisfies
$P_i(z,A_i(z))=0$ for a nonzero $P_i\in\mathbb C[z,Z]$) and each $\gamma_i\in\{\exp,\log\}$. Write
$\mathfrak C_n$ for the chains of length $\le n$ and $\mathfrak C=\bigcup_n\mathfrak C_n$. A chain of
length $0$ is an algebraic function.

The point of the definition is what it *forbids*: every stage is **unary**. $t\mapsto t\,e^{t}$ is
built from $t$ and $e^{t}$ by a *binary* operation (multiplication) and is therefore elementary but
not, on its face, a chain.

**Theorem 1.2 (Ritt 1925) [CITED — read at source].** *Let $f$ be an elementary function of one complex
variable, analytic and injective on a domain $D$, whose compositional inverse $f^{-1}$ is again
elementary. Then $f\in\mathfrak C$: on $D$, $f=A_0\circ\gamma_1\circ\cdots\circ\gamma_n\circ A_n$ with
each $A_i$ algebraic of one variable and each $\gamma_i\in\{\exp,\log\}$.*

**Citation discipline (revised, referee round 1).** J. F. Ritt, *Elementary functions and their
inverses*, **Trans. Amer. Math. Soc. 27** (1925), no. 1, 68–90 — **free full text at the AMS**
(`S0002-9947-1925-1501299-9.pdf`), retrieved and read. Verbatim, p. 68:

> "We prove that if $F(z)$ and its inverse are both elementary, there exist $n$ functions
> $\varphi_1(z),\varphi_2(z),\dots,\varphi_n(z)$, where each $\varphi(z)$ with an odd index is
> algebraic, and each $\varphi(z)$ with an even index is either $e^z$ or $\log z$, such that
> $F(z)=\varphi_n(\varphi_{n-1}(\cdots\varphi_1(z)))$."

and the general theorem of which this is a corollary, §23, p. 89:

> "**Theorem.** Given a function $\varphi(z)$ of order $m$, if a function $\psi(z)$ of order $n>0$
> exists such that $\psi[\varphi(z)]$ is at most of order $m+n-2$, then $\varphi(z)$ is an algebraic
> function of a monomial of order $m$."

Ritt's normal form — strictly alternating algebraic / $\{\exp,\log\}$ with an algebraic innermost
factor — is the special case of Definition 1.1 obtained by taking some $A_i=\mathrm{id}$, so
Definition 1.1 is a faithful (indeed slightly more permissive) rendering. Ritt imposes **no
injectivity hypothesis**: he works with multivalued analytic function elements, and the operative
hypothesis is only that an elementary $\psi$ with $\psi[\varphi(z)]$ of order $0$ exists. Theorem 1.2
as stated above is therefore *weaker* than Ritt's (it carries an extra hypothesis) and is safe to use.
Label upgraded to **[CITED]**.

Everything in §§1.2–1.6 marked **[PROVED]** is proved here from Definition 1.1 alone and does **not**
depend on Theorem 1.2; only the *reduction* Theorem 1.5 uses it, and only in one direction.

### 1.2 Chains are closed under inverse and under conjugation

**Lemma 1.3 [PROVED].** $\mathfrak C_n$ is closed under compositional inverse, and $\mathfrak C$ is
closed under composition. Moreover $F\in\mathfrak C_n\iff \log\circ F\circ\exp\in\mathfrak C_{n+2}$.

*Proof.* If $F=A_0\circ\gamma_1\circ\cdots\circ\gamma_n\circ A_n$ then, on a domain where every
factor is injective, $F^{-1}=A_n^{-1}\circ\gamma_n^{-1}\circ\cdots\circ\gamma_1^{-1}\circ A_0^{-1}$;
the inverse of an algebraic function of one variable is algebraic ($P(z,Z)=0$ read the other way),
and $\exp^{-1}=\log$, $\log^{-1}=\exp$, so the result is a chain of the same length. Composition of
two chains is a chain of the sum of the lengths (insert $A=\mathrm{id}$ to join them). The last claim
is the special case $F\mapsto\log\circ F\circ\exp$ of composition, together with the fact that
$\log,\exp$ are chains of length $1$. $\blacksquare$

**Corollary 1.4 [PROVED].** With $P_0(t)=t$, $P_n(t):=\ln N_n(e^{t})$ one has $P_n=t+e^{P_{n-1}}$
(so $P_1=t+e^{t}$), and $N_n\in\mathfrak C\iff P_n\in\mathfrak C\iff W_n\in\mathfrak C\iff
P_n^{-1}\in\mathfrak C$.

*Proof.* $N_n(e^t)=e^t e^{N_{n-1}(e^t)}=e^{\,t+N_{n-1}(e^t)}$ and $N_{n-1}(e^t)=e^{P_{n-1}(t)}$ by
induction ($n=1$: $N_0(e^t)=e^t=e^{P_0}$), so $P_n=t+e^{P_{n-1}}$. The equivalences are Lemma 1.3.
$\blacksquare$

### 1.3 The reduction

**Theorem 1.5 (reduction) [PROVED, given Thm 1.2].** For every $n\ge1$:
$$W_n\in\mathcal E\iff N_n\in\mathfrak C\iff W_n\in\mathfrak C .$$

*Proof.* $N_n$ is elementary, $N_n'>0$ on $(0,\infty)$, and $N_n$ is analytic and injective on a
complex domain meeting $(0,\infty)$ (an $x$-neighbourhood of any $t_0>0$, since $N_n'(t_0)\ne0$); Ritt in
fact needs no injectivity hypothesis at all (§1.1). If $W_n=N_n^{-1}\in\mathcal E$, Theorem 1.2
applied to $f=N_n$ gives $N_n\in\mathfrak C$. If $N_n\in\mathfrak C$ then $W_n\in\mathfrak C$ by
Lemma 1.3, and every chain is elementary (algebraic, $\exp$, $\log$ and composition are all
elementary operations), so $W_n\in\mathcal E$. $\blacksquare$

So the whole of (A) is the single question: **is $N_n$ a chain?** The rest of §1 attacks it directly.

### 1.4 A chain invariant: autonomous differential order

Write $\mathbb C\langle F\rangle:=\mathbb C(F,F',F'',\dots)$ for the differential field generated by
$F$ over the constants (no independent variable adjoined).

**Theorem 1.6 (chain length bounds autonomous order) [PROVED].** If $F\in\mathfrak C_n$ then
$$\operatorname{trdeg}_{\mathbb C}\mathbb C\langle F\rangle\ \le\ n+1 ,$$
equivalently $F$ satisfies a nontrivial **autonomous** algebraic differential equation
$Q(F,F',\dots,F^{(n+1)})=0$, $Q\in\mathbb C[X_0,\dots,X_{n+1}]\setminus\{0\}$.

*Proof.* Write the chain innermost-first: $v_0:=t$ and, for $1\le i\le n$,
$$a_i:=A_{n-i+1}(v_{i-1})\in\overline{\mathbb C(v_{i-1})},\qquad v_i:=\gamma_{n-i+1}(a_i),$$
so that $F=A_0(v_n)$. Put $L_i:=\overline{\mathbb C(t,v_1,\dots,v_i)}$ (algebraic closure inside
$\mathcal M$), $L_0=\overline{\mathbb C(t)}$.

*Each $L_i$ is closed under $D$.* Induction. $L_0$ is: $Dt=1$, and if $\alpha$ is algebraic over a
$D$-closed field $K$ with minimal polynomial $P$, then $D\alpha=-P^{D}(\alpha)/P_{Z}(\alpha)\in
K(\alpha)$, so algebraic closures of $D$-closed fields are $D$-closed. Assume $L_{i-1}$ is $D$-closed.
Then $a_i\in\overline{\mathbb C(v_{i-1})}\subseteq L_{i-1}$, so $Da_i\in L_{i-1}$, and
$$Dv_i=v_i\,Da_i\ (\gamma=\exp),\qquad Dv_i=Da_i/a_i\ (\gamma=\log)$$
lies in $L_{i-1}(v_i)\subseteq L_i$. Hence $D(L_{i-1}(v_i))\subseteq L_{i-1}(v_i)$ and, by the
displayed remark, $L_i=\overline{L_{i-1}(v_i)}$ is $D$-closed.

*Transcendence degree.* $L_i=\overline{L_{i-1}(v_i)}$ adds at most one generator, so
$\operatorname{trdeg}_{\mathbb C}L_n\le 1+n$.

*Conclusion.* $F=A_0(v_n)\in L_n$ and $L_n$ is $D$-closed, so $\mathbb C\langle F\rangle\subseteq L_n$
and $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle F\rangle\le n+1$. Then the $n+2$ elements
$F,F',\dots,F^{(n+1)}$ are algebraically dependent over $\mathbb C$. $\blacksquare$

**Remark 1.6.1.** The bound is attained at $n=1$: $F=\log t$ is a chain of length $1$ and
$\mathbb C\langle\log t\rangle=\mathbb C(\log t,\,1/t)=\mathbb C(t,\log t)$ has transcendence degree
$2=n+1$. It need not be attained ($F=e^{e^{t}}$ has length $2$ but
$\mathbb C\langle F\rangle=\mathbb C(F,e^{t})$ of transcendence degree $2$). Note that the inequality
points the *wrong way* for an outright non-membership proof: it forbids **short** chains only.

**Theorem 1.7 (autonomous order of the nestings) [PROVED for $n\le2$; upper bound for all $n$].**
With $E_i=e^{N_{i-1}(t)}$ as in Def. 0.2,
$$\mathbb C\langle N_n\rangle\subseteq \mathbb C(t,E_1,\dots,E_n),\qquad\text{so}\qquad
\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_n\rangle\le n+1,$$
with **equality for $n=1$ and $n=2$**: $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_1\rangle=2$
and $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_2\rangle=3$.

*Proof.* *Upper bound.* $M_n:=\mathbb C(t,E_1,\dots,E_n)$ is $D$-closed: $Dt=1$ and
$DE_i=E_i\,N_{i-1}'$ where $N_k'=E_k(1+tN_{k-1}')$, $N_0'=1$, so $N_{i-1}'\in\mathbb
C[t,E_1,\dots,E_{i-1}]$ by induction; and $N_n=tE_n\in M_n$. Its transcendence degree is $\le n+1$.

*$n=1$.* $N_1=te^t$, $N_1'=(1+t)e^t$, $N_1''=(2+t)e^t$, so $N_1''-N_1'=e^t\in\mathbb C\langle
N_1\rangle$ and then $t=N_1/e^t\in\mathbb C\langle N_1\rangle$. Hence $\mathbb C\langle
N_1\rangle=\mathbb C(t,e^t)$, of transcendence degree $2$ by Theorem 2.1.

*$n=2$.* Let $K=\mathbb C\langle N_2\rangle$ and $h:=N_2'/N_2=1/t+N_1'=1/t+(1+t)e^t\in K$. Then
$h'=-1/t^2+(2+t)e^t\in K$, and eliminating $e^t$ between the two,
$$\bigl(h'+t^{-2}\bigr)(1+t)=\bigl(h-t^{-1}\bigr)(2+t)\quad\Longleftrightarrow\quad
t^3(h'-h)+t^2(h'-2h+1)+3t+1=0 .$$
The right-hand polynomial in $t$ over $\mathbb C(h,h')$ has **constant term $1\ne0$**, hence is not the
zero polynomial whatever $h,h'$ are. Hence $t$ is
algebraic over $\mathbb C(h,h')\subseteq K$, so $t\in\overline K$; then
$e^t=(h-t^{-1})/(1+t)\in\overline K$ and $E_2=N_2/t\in\overline K$. So $\overline K\supseteq
\overline{\mathbb C(t,e^t,E_2)}$, of transcendence degree $3$ by Theorem 2.1, and the upper bound
gives equality. $\blacksquare$

**Corollary 1.8 [PROVED].** $N_1\notin\mathfrak C_0$ and $N_2\notin\mathfrak C_1$: $N_1$ is not
algebraic, and $N_2$ is not $A_0\circ\gamma\circ A_1$ for any algebraic $A_0,A_1$ and
$\gamma\in\{\exp,\log\}$. Equivalently, any chain representing $N_2$ has length $\ge2$, and any chain
representing $W_2$ has length $\ge2$.

*Proof.* Theorem 1.6 with $n=0,1$ against Theorem 1.7; Lemma 1.3 for the $W_2$ statement.
$\blacksquare$

### 1.5 Ruling out length-one chains for $N_1$ (the classical case), by Kolchin–Ostrowski

Theorem 1.6 cannot see $N_1\notin\mathfrak C_1$ (a length-$1$ chain is allowed autonomous order $2$,
and $N_1$ has exactly $2$). The following independent argument closes that case.

**Theorem KO (Kolchin–Ostrowski) [CITED — read at source].** Verbatim, V. Ravi Srinivasan,
*Extensions by antiderivatives, exponentials of integrals and by iterated logarithms*,
arXiv:0811.3004, Theorem 2.3:

> "(Kolchin-Ostrowski) Let $E\supset F$ be a NNC differential field extension and let
> $x_1,\dots,x_n\in E$, $e_1,\dots,e_m\in E\setminus\{0\}$ be such that $x_i'\in F$ for each $i$ and
> $e_j'/e_j\in F$ for each $j$. Then either $x_1,\dots,x_n,e_1,\dots,e_m$ are algebraically independent
> over $F$ or there exist $(c_1,\dots,c_n)\in C^n\setminus\{0\}$ such that $\sum c_ix_i\in F$ or there
> exist $(r_1,\dots,r_m)\in\mathbb Z^m\setminus\{0\}$ such that $\prod e_j^{r_j}\in F$."

("NNC" = no new constants = the same field of constants.) Classical attribution: Ostrowski for
antiderivatives, generalised by E. R. Kolchin, *Algebraic groups and algebraic dependence*, Amer. J.
Math. **90** (1968), 1151–1164; further proofs by Ax and by Rosenlicht. Used only in Thms 1.9, 1.9$'$.

**Lemma 1.8b [PROVED].** If $h$ is algebraic over $\mathbb C(t)$ and $e^{h}$ is algebraic over
$\mathbb C(t)$, then $h\in\mathbb C$.

*Proof.* This is Rosenlicht's own argument, **[CITED]** verbatim from Publ. Math. IHÉS **36** (1969),
p. 22: "*it is easily proved by looking at the residues of the exact differential $dv=du/u$ at the
various places of the field $\mathbb C(x,u,v)$. For any place $P$, $0=\mathrm{res}_P\,dv=
\mathrm{res}_P\,du/u=\mathrm{ord}_P\,u$. Therefore $u$ has no zeros or poles, hence is constant.
Hence also $v$ is constant.*" In our notation: $g:=e^{h}$ and $h$ are both algebraic over
$\mathbb C(t)$, so $\mathbb C(t)(h,g)$ is a **finite** extension of $\mathbb C(t)$ and is the function
field of a compact Riemann surface $X$; $g,h$ are meromorphic on $X$ and $dh=dg/g$ as **differentials**
on $X$. At every place $P$ of $X$, $dh$ is exact, so $\mathrm{res}_P\,dh=0$; and
$\mathrm{res}_P\,(dg/g)=\mathrm{ord}_P\,g$. Hence $\mathrm{ord}_P\,g=0$ for every $P$, so $g$ is a
nonvanishing holomorphic function on the compact surface $X$, hence constant; then $dh=0$ and
$h\in\mathbb C$. $\blacksquare$

**Theorem 1.9 [PROVED, modulo Theorem KO].** $N_1(t)=te^{t}\notin\mathfrak C_1$.

*Proof.* Suppose $N_1=A_0\circ\gamma\circ A_1$, $A_0,A_1$ algebraic, $\gamma\in\{\exp,\log\}$. Put
$a:=A_1(t)\in F:=\overline{\mathbb C(t)}$ and $\theta:=\gamma(a)$, so $N_1=A_0(\theta)$. $\theta$ is
nonconstant (else $N_1$ is constant). Since $N_1$ is algebraic over $\mathbb C(\theta)$ and both are
nonconstant, $\operatorname{trdeg}_{\mathbb C}\mathbb C(\theta,N_1)=1$, so $\theta$ is algebraic over
$\mathbb C(N_1)$ as well; hence
$$\overline{\mathbb C(\theta)}=\overline{\mathbb C(N_1)}\subseteq\overline{\mathbb C(t,e^{t})}
=\overline{F(u)},\qquad u:=e^{t}. \tag{1.1}$$

*Case $\gamma=\log$.* Then $\theta=\log a$ has $\theta'=a'/a\in F$, and by (1.1) $\theta$ is algebraic
over $F(u)$, i.e. $\theta$ and $u$ are algebraically dependent over $F$. Theorem KO (with $r=s=1$,
$u_1=u$, $u_1'/u_1=1\in F$, $v_1=\theta$) gives either $u^{m}=e^{mt}\in F$ for some $m\ne0$ — impossible
by Lemma 1.8b applied to $h=mt$, which is nonconstant — or $c\theta\in F$ for some $c\in\mathbb
C^{\times}$, i.e. $\theta\in F=\overline{\mathbb C(t)}$. In the latter case (1.1) gives
$N_1=te^t\in\overline{\mathbb C(\theta)}\subseteq\overline{\mathbb C(t)}$, hence
$e^{t}=N_1/t$ algebraic over $\mathbb C(t)$, contradicting Theorem 2.1.

*Case $\gamma=\exp$.* Then $\theta=e^{a}$ with $\theta'/\theta=a'\in F$, and by (1.1) $\theta,u$ are
algebraically dependent over $F$. Theorem KO (with $r=2$, $u_1=u$, $u_2=\theta$, $s=0$) gives integers
$(m_1,m_2)\ne(0,0)$ with $u^{m_1}\theta^{m_2}=e^{m_1t+m_2a}\in F$. Since $m_1t+m_2a$ is algebraic over
$\mathbb C(t)$, Lemma 1.8b forces $m_1t+m_2a\in\mathbb C$. If $m_2=0$ this says $m_1t\in\mathbb C$ with
$m_1\ne0$, false. So $m_2\ne0$ and $a=rt+c$ with $r=-m_1/m_2\in\mathbb Q$, $c\in\mathbb C$. Then
$\theta=e^{c}(e^{t})^{r}$; $r\ne0$ since $\theta$ is nonconstant, and writing $r=p/q$ gives
$(\theta e^{-c})^{q}=u^{p}$, so $\overline{\mathbb C(\theta)}=\overline{\mathbb C(u)}$. Now (1.1)
gives $te^{t}\in\overline{\mathbb C(e^{t})}$, hence $t\in\overline{\mathbb C(e^{t})}$ and
$\operatorname{trdeg}_{\mathbb C}\mathbb C(t,e^t)=1$, contradicting Theorem 2.1. $\blacksquare$

**Theorem 1.9$'$ (uniform in $n$, $\log$ last step) [PROVED].** For every $n\ge1$, $N_n$ is not of the
form $A_0\circ\log\circ A_1$ with $A_0,A_1$ algebraic. (Referee's observation, written out here.)

*Proof.* Suppose $N_n=A_0(\theta)$ with $\theta=\log a$, $a=A_1(t)\in\overline{\mathbb C(t)}$. As in
(1.1), $\overline{\mathbb C(\theta)}=\overline{\mathbb C(N_n)}$. Take as base
$$F_{n-1}:=\overline{\mathbb C(t,E_1,\dots,E_{n-1})}\qquad(F_0=\overline{\mathbb C(t)}).$$
Then $\theta'=a'/a\in\overline{\mathbb C(t)}\subseteq F_{n-1}$ (an "$x_i$" of Theorem KO), and
$E_n\ne0$ with $E_n'/E_n=N_{n-1}'\in\mathbb C[t,E_1,\dots,E_{n-2}]\subseteq F_{n-1}$ (an "$e_j$").
Since $N_n=tE_n\in\overline{\mathbb C(\theta)}$, $E_n$ is algebraic over $F_{n-1}(\theta)$, so
$\theta,E_n$ are algebraically dependent over $F_{n-1}$. Theorem KO gives either $E_n^{m}\in F_{n-1}$
for some $m\ne0$ — then $E_n$ is algebraic over $\mathbb C(t,E_1,\dots,E_{n-1})$, contradicting
Theorem 2.1 — or $c\theta\in F_{n-1}$ for some $c\in\mathbb C^{\times}$, whence
$\overline{\mathbb C(\theta)}\subseteq F_{n-1}$, so $N_n=tE_n\in F_{n-1}$ and $E_n=N_n/t\in F_{n-1}$
— the same contradiction. $\blacksquare$

**Remark 1.9.1.** The $\gamma=\exp$ half does **not** close this way: Lemma 1.8b is a statement about
$\overline{\mathbb C(t)}$ and has no analogue over $F_{n-1}$. So Theorem 1.9$'$ is a partial (though
uniform) strengthening; the complete length-$1$ exclusion is proved only for $n\le2$ (Thm 1.9,
Cor. 1.8) — and is in any case now subsumed by Theorem 1.10.

### 1.6 Verdict for (A), and exactly where it stops

**Theorem 1.10 [PROVED].** For every $n\ge1$, $N_n\notin\mathfrak C$: $N_n$ is not a Ritt chain of any
length. Equivalently, $W_n\notin\mathcal E$ — in particular **$W_2\notin\mathcal E$**, and the third
super-root is not elementary.

*Proof.* Theorem 2.7 below proves, from Rosenlicht's Proposition **[CITED, read at source]**, that
$W_n$ lies in no Liouvillian extension of $\mathbb C(x)$ with constant field $\mathbb C$; since
$\mathcal E\subseteq\mathcal L$ (Def. 0.3), $W_n\notin\mathcal E$. Theorem 1.5 (Ritt **[CITED]**)
converts this into $N_n\notin\mathfrak C$. $\blacksquare$

**Honest accounting.** Theorem 1.10 is *not* an independent Ritt-side proof: it reads the Ritt
reduction backwards from the differential-algebraic theorem of §2. What §§1.4–1.5 prove
**independently of any transcendence input about $W_n$** is:

* Theorem 1.6 — the autonomous-order bound on chain length (a genuinely new invariant);
* $N_1\notin\mathfrak C_0$, $N_2\notin\mathfrak C_1$ (Cor. 1.8) and $N_1\notin\mathfrak C_1$ (Thm 1.9);
* $N_n\notin\mathfrak C_1$ *via a $\log$ last step*, for every $n$ (Thm 1.9$'$).

**What remains a matter of technique, not of truth.** A *Ritt-side* proof of $N_n\notin\mathfrak C$ —
one that never leaves the compositional picture — is still not available for chains of length $\ge2$:
Theorem 1.6 runs the wrong way (it forbids only short chains), and the Kolchin–Ostrowski argument
needs the intermediate field $\overline{\mathbb C(\theta)}$ to sit inside an explicitly known
elementary field, which happens only at the last step of a chain. That is now a question about
*methods of proof*, not an open mathematical question: the conclusion itself is Theorem 1.10.


---

## 2. (B) The differential equations of $W_2$, and why the Rosenlicht/BCDJ route does not transfer

### 2.1 Monomial dominance and algebraic independence

Fix $n\ge1$ and work with germs at $t\to+\infty$ along $\mathbb R$; put $E_0:=1$ and $E_i=e^{N_{i-1}(t)}$,
so $E_i=e^{\,tE_{i-1}}$ and $N_i(t)=tE_i$. For $t>1$ all $E_i>1$ and $N_0<N_1<\cdots$ (since
$te^{s}>s$ for $t>1$, $s>0$).

**Lemma 2.0 (dominance) [PROVED].** For integer exponent vectors $a=(a_0,\dots,a_n)\ne b$ with all
$a_i,b_i\ge0$, let $j:=\max\{i:a_i\ne b_i\}$ and suppose $a_j>b_j$. Then
$$\frac{t^{a_0}E_1^{a_1}\cdots E_n^{a_n}}{t^{b_0}E_1^{b_1}\cdots E_n^{b_n}}\longrightarrow\infty
\qquad(t\to+\infty).$$

*Proof.* Set $N_{-1}:=0$, so that $N_{j-1}(t)=te^{N_{j-2}(t)}$ holds for $j\ge1$ (at $j=1$ it reads
$N_0=t=te^{0}$). The ratio is $t^{c_0}E_1^{c_1}\cdots E_j^{c_j}$ with $c_j=a_j-b_j\ge1$ and
$c_i\in\mathbb Z$ for $1\le i<j$. Its logarithm is $c_jN_{j-1}(t)+\sum_{1\le i<j}c_iN_{i-1}(t)+c_0\ln t$.
For $j=0$ this is $c_0\ln t\to+\infty$. For $j\ge1$ the leading term is $c_jN_{j-1}(t)=c_jte^{N_{j-2}(t)}$
with $c_j\ge1$, while every other term is bounded in absolute value by $C\,N_{j-2}(t)+|c_0|\ln t$ for a
constant $C$ (at $j=1$ this bound is just $|c_0|\ln t$, since the sum is empty and $N_{-1}=0$); and
$te^{N_{j-2}(t)}/\bigl(C\,N_{j-2}(t)+|c_0|\ln t\bigr)\to\infty$. $\blacksquare$

**Theorem 2.1 (algebraic independence) [PROVED].** For every $n\ge1$ the germs
$t,\;e^{t},\;e^{te^{t}},\;\dots,\;e^{N_{n-1}(t)}$ — i.e. $t,E_1,\dots,E_n$ — are algebraically
independent over $\mathbb C$. Consequently $\operatorname{trdeg}_{\mathbb C}\mathbb
C(t,E_1,\dots,E_n)=n+1$, and the same holds with $t$ replaced by any germ $y$ tending to $+\infty$
that is asymptotic to a strictly increasing real branch (in particular $y=W_2(x)$ as $x\to+\infty$,
after the change of variable $x=N_n(y)$).

*Proof.* Let $P\in\mathbb C[T,U_1,\dots,U_n]$, $P\ne0$, and let $\mu$ be the monomial of $P$ maximal
for the order of Lemma 2.0 (a total order on exponent vectors: compare the highest index at which
they differ), with coefficient $c\ne0$. By Lemma 2.0 every other monomial of $P$, evaluated at
$(t,E_1,\dots,E_n)$, is $o(\mu(t,E_1,\dots,E_n))$; there are finitely many, so
$P(t,E_1,\dots,E_n)=c\,\mu(t,E_1,\dots,E_n)(1+o(1))\ne0$ for all large $t$. Hence $P$ does not vanish
identically. The last sentence is the same computation performed in the variable $y$. $\blacksquare$

**Remark 2.1.1.** Theorem 2.1 is the differential-Schanuel statement of J. Ax, *On Schanuel's
conjectures*, Ann. of Math. (2) **93** (1971), 252–268, specialised to $y_1=t$, $y_2=te^t,\dots$ (which
are $\mathbb Q$-linearly independent modulo constants). The proof above is elementary and
self-contained, so **no citation is used**; Ax is mentioned only for orientation.

### 2.2 The exact first-order system

**Proposition 2.2 (the system) [PROVED; verified numerically to 40 dps].** Let $y=W_n(x)$ on
$x>0$, and let $E_i=E_i(y)$ be as in Def. 0.2 (so $E_n=x/y$). Define
$$R_0:=1,\qquad R_j:=1+y\,E_{j-1}R_{j-1}\quad(j\ge1),$$
so $R_1=1+y$, $R_2=1+yE_1(1+y)$, $R_3=1+yE_2\bigl(1+yE_1(1+y)\bigr)$, …. Then
$$E_i'=E_i\,y'\,E_{i-1}R_{i-1}\ (i\ge1),\qquad\boxed{\ y'=\frac1{E_nR_n}=\frac{y}{x\,R_n}\ }$$
In particular, for $n=2$, with $u:=E_1=e^{y}$ and $v:=E_2=e^{ye^{y}}=x/y$:
$$\boxed{\;x=yv,\qquad u=e^{y},\qquad v=e^{yu},\qquad
y'=\frac{y}{x\bigl(1+yu+y^2u\bigr)},\qquad u'=uy'=\frac{yu}{x\bigl(1+yu+y^2u\bigr)}\;}$$
a **rational** first-order system in the two dependent variables $(y,u)$ over $\mathbb C(x)$, together
with the elimination relation $u'/u=y'$ (i.e. $u=e^y$).

*Proof.* $E_i=e^{yE_{i-1}}$ gives $E_i'=E_i(y'E_{i-1}+yE_{i-1}')$. Induction: $E_1'=E_1y'$ (as
$E_0=1$), $=E_1y'E_0R_0$; and if $E_{i-1}'=E_{i-1}y'E_{i-2}R_{i-2}$ then
$E_i'=E_i y'E_{i-1}\bigl(1+yE_{i-2}R_{i-2}\bigr)=E_iy'E_{i-1}R_{i-1}$. Differentiating $x=yE_n$ in $x$,
$$1=y'E_n+yE_n'=y'E_n+yE_ny'E_{n-1}R_{n-1}=y'E_n\bigl(1+yE_{n-1}R_{n-1}\bigr)=y'E_nR_n. \qquad\blacksquare$$

**Corollary 2.3 (two-logarithm form) [PROVED].** For $n=2$, $ye^{y}=\ln x-\ln y$ and hence
$$y'=\frac{y}{x\Bigl[\,1+(\ln x-\ln y)(1+y)\,\Bigr]},\qquad y=W_2(x).$$
*Proof.* $x=ye^{ye^y}\Rightarrow\ln x=\ln y+ye^y$; substitute $yu=ye^y=\ln x-\ln y$ into Prop. 2.2.
$\square$ (Both forms checked numerically at $x=7.3$: $y=0.87896150679644166618$, finite-difference
$y'$ agrees with the formula to $40$ digits.)

### 2.3 $W_n$ satisfies no first-order algebraic ODE over $\mathbb C(x)$

**Theorem 2.4 [PROVED].** Let $n\ge2$ and $y=W_n$. There is **no** nonzero polynomial
$P\in\mathbb C[X,Y,Y_1]$ with $P(x,y,y')\equiv0$. Equivalently: $y'$ is transcendental over
$\mathbb C(x,y)$, and $W_n$ is not a solution of any first-order algebraic — a fortiori any
first-order rational — differential equation over $\mathbb C(x)$.

*Proof.* Suppose $P\ne0$ and $P(x,y,y')\equiv0$. If $P$ does not involve $Y_1$ then $P(x,y)\equiv0$;
but $x=yE_n$ and $y,E_n$ are algebraically independent (Thm 2.1), so
$\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=\operatorname{trdeg}_{\mathbb C}\mathbb C(y,E_n)=2$
and $x,y$ satisfy no algebraic relation — contradiction. So $P$ involves $Y_1$ and $y'$ is algebraic
over $\mathbb C(x,y)=\mathbb C(y,E_n)$.

By Prop. 2.2, $R_n=y/(xy')$, so $R_n$ is algebraic over $\mathbb C(y,E_n)$, and therefore so is
$$yE_{n-1}R_{n-1}=R_n-1 .$$
Now $R_{n-1}\in\mathbb Z[y,E_1,\dots,E_{n-2}]$ (immediate induction from $R_j=1+yE_{j-1}R_{j-1}$),
so $yE_{n-1}R_{n-1}$ is a polynomial in $y,E_1,\dots,E_{n-1}$ which has **degree exactly $1$ in
$E_{n-1}$** and is therefore nonconstant in the variables $E_1,\dots,E_{n-1}$ (here $n\ge2$ is used:
for $n=1$ one gets $R_1-1=y$, which *is* in $\mathbb C(y,E_1)$ — the Lambert case). By Theorem 2.1 the
elements $E_1,\dots,E_{n-1}$ are algebraically independent over $\mathbb C(y,E_n)$, so a nonconstant
polynomial in them is transcendental over $\mathbb C(y,E_n)$. Contradiction. $\blacksquare$

**Theorem 2.5 (exact order for $W_2$) [PROVED; verified numerically].** $y=W_2$ satisfies the
second-order algebraic differential equation over $\mathbb C(x)$
$$\boxed{\;x^{2}\bigl(y^{2}+3y+1\bigr)(y')^{3}\;-\;x\,y^{2}(y+2)(y')^{2}\;-\;x\,y^{2}(y+1)\,y''\;-\;y^{2}(y+1)\,y'\;=\;0\;}$$
and no first-order one; its differential order over $\mathbb C(x)$ is therefore exactly $2$.

*Proof.* On $x>0$ one has $x,y,y',1+y$ all nonzero ($y>0$ and $y'>0$ there), so from Prop. 2.2
$u=e^{y}$ satisfies $u=(y-xy')/\bigl(xy'y(1+y)\bigr)$; substituting this into $u'=uy'$ and clearing
those denominators gives the displayed polynomial identity (computed with `sympy`; verified
numerically at $x=2,\,7.3,\,15$ to $40$ dps, residual $<4\times10^{-43}$). The order is not $0$:
$y\notin\overline{\mathbb C(x)}$ because $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=2$ (Thm 2.1,
via $x=yE_2$). The order is not $1$ by Theorem 2.4. Hence it is exactly $2$. $\blacksquare$

### 2.4 Rosenlicht's Proposition, read at source

**Retraction (referee round 1).** The first version of this file asserted, as an "observation", that
*every* Rosenlicht-type tool takes a first-order algebraic ODE as its input, and concluded from
Theorem 2.4 that the route was unavailable for $W_2$. **That assertion was false**, and it was made
about a paper this file had not read — exactly what its own citation discipline forbids. Rosenlicht's
tool takes an **algebraic configuration of exponential/logarithm pairs** as input; it has no
differential-equation hypothesis at all. The claim, and the theorem built on it ("Thm 2.6: the BCDJ
route cannot be run for $W_2$"), are withdrawn. Rosenlicht 1969 is freely readable on Numdam
(`PMIHES_1969__36__15_0.pdf`) and has now been retrieved and read; §2.5 uses it to **close** rung (B).

**Definition (Rosenlicht 1969, p. 21, verbatim) [CITED].**

> "Recall that a liouvillian extension of a differential field $k$ is a differential field $K$ of the
> type $K=k(t_1,t_2,\dots,t_\nu)$, where for each $i=1,2,\dots,\nu$, either $t_i'\in k(t_1,\dots,t_{i-1})$,
> or $t_i'/t_i\in k(t_1,\dots,t_{i-1})$, or $t_i$ is algebraic over $k(t_1,\dots,t_{i-1})$. In other words,
> a liouvillian extension of a differential field is an extension field obtainable by a repeated
> adjunction of antiderivatives, exponentials, and algebraic elements."

**Proposition (Rosenlicht 1969, p. 21, verbatim) [CITED].**

> "**Proposition.** — Let $k$ be a differential field of characteristic zero and let
> $y_1,y_2,\dots,y_n$, $z_1,z_2,\dots,z_n$ be elements of a liouvillian extension field of $k$ having
> the same subfield of constants as $k$. Suppose that
> $$\frac{y_i'}{y_i}=z_i',\qquad i=1,\dots,n,$$
> and that $k(y_1,\dots,y_n,z_1,\dots,z_n)$ is algebraic over each of its subfields
> $k(y_1,\dots,y_n)$ and $k(z_1,\dots,z_n)$. Then $y_1,\dots,y_n,z_1,\dots,z_n$ are all algebraic
> over $k$."

*(Source: M. Rosenlicht, "On the explicit solvability of certain transcendental equations", Publ.
Math. IHÉS **36** (1969), 15–22; retrieved from Numdam and text-extracted 2026-08-27. The relation
$y_i'/y_i=z_i'$ is "$y_i=e^{z_i}$": $y$ occupies the multiplicative slot, $z$ the additive slot, as
the proof on the same page makes explicit. Implicit in $y_i'/y_i$ is $y_i\ne0$.)*

Rosenlicht's own first application, p. 22, is exactly the Lambert equation: he lists
$$y\,e^{y}=x\qquad\text{and}\qquad y-a\sin y=x\ (a\in\mathbb C,\ a\ne0)$$
among the "transcendental equations connecting variables $x$ and $y$ that have no solution in any
field of meromorphic functions of $x$ that is a liouvillian extension of $\mathbb C(x)$". So the $n=1$
case of the Proposition **is** the Lambert-$W$ result, and (2.1) plays no role in it. What BCDJ 2008
add is the exposition and the Wright-$\omega$ variant; the Proposition alone suffices, and it is what
we use.

### 2.5 $W_n$ is not Liouvillian, for every $n\ge1$

**Theorem 2.7 [PROVED].** *For every $n\ge1$, $W_n$ lies in no Liouvillian extension of
$\mathbb C(x)$ having $\mathbb C$ as its field of constants. In particular $W_2$ — and hence the
third super-root $\mathrm{sroot}_3=\exp\circ W_2\circ\ln$ — is **not Liouvillian**.*

*Proof.* Work in $\mathcal M$, whose constants are $\mathbb C$. Put $k:=\mathbb C(x)$,
$y:=W_n(x)$, and (Def. 0.2, $E_0=1$, $E_n=x/y$)
$$z_i:=N_{i-1}(y)=y\,E_{i-1},\qquad y_i:=E_i=e^{\,N_{i-1}(y)}\qquad(i=1,\dots,n),$$
so $z_1=y$ and $y_n=E_n=x/y$. Suppose, for contradiction, that $y$ lies in a Liouvillian extension
$L$ of $k$ with constant field $\mathbb C$. We check the four hypotheses of the Proposition.

*(H0) $k$ is a differential field of characteristic zero.* $k=\mathbb C(x)$. ✔

*(H1) The $y_i,z_i$ lie in a Liouvillian extension of $k$ with the same constants.* Set
$L':=L(E_1,E_2,\dots,E_n)\subseteq\mathcal M$. Each adjunction is an exponential step in Rosenlicht's
sense: $z_1=y\in L$ and $E_1'/E_1=z_1'\in L$; inductively $z_i=yE_{i-1}\in L(E_1,\dots,E_{i-1})$ and
$E_i'/E_i=z_i'\in L(E_1,\dots,E_{i-1})$. So $L'$ is a Liouvillian extension of $k$ (a finite chain of
adjunctions of antiderivatives, exponentials and algebraic elements — first those of $L$, then the
$E_i$), and $L'\subseteq\mathcal M$ has constant field $\mathbb C$. All $z_i,y_i\in L'$. ✔

*(H2) $y_i'/y_i=z_i'$, with $y_i\ne0$.* $y_i=e^{z_i}$ by construction, so $y_i$ is a nonvanishing
exponential and $y_i'/y_i=z_i'$. ✔

*(H3) $k(y_*,z_*)$ is algebraic over each of $k(y_*)$ and $k(z_*)$.* All three fields are **equal**:
$$k(z_1,\dots,z_n)=\mathbb C\bigl(x,\ y,\ yE_1,\ \dots,\ yE_{n-1}\bigr)=\mathbb C(x,y,E_1,\dots,E_{n-1})\ni E_n=\tfrac{x}{y},$$
(using $y\ne0$ on $x>0$), and
$$k(y_1,\dots,y_n)=\mathbb C(x,E_1,\dots,E_n)\ni y=\tfrac{x}{E_n},$$
so each equals $\mathbb C(x,y,E_1,\dots,E_n)$, as does $k(y_*,z_*)$. A field is algebraic over
itself. ✔

The Proposition therefore applies and gives: $z_1=y=W_n$ is **algebraic over $\mathbb C(x)$**. But
$x=yE_n$ with $y,E_n$ algebraically independent over $\mathbb C$ (Theorem 2.1), so
$\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=2$ and $y$ is transcendental over $\mathbb C(x)$ —
a contradiction. Hence no such $L$ exists. $\blacksquare$

**Remark 2.7.1 (the $n=1$ and $n=2$ cases in full).** $n=1$: $z_1=W$, $y_1=e^{W}=x/W$, and
$k(z_1)=k(y_1)=\mathbb C(x,W)$ — this is Rosenlicht's own example, and the BCDJ theorem. $n=2$:
$z_1=y$, $y_1=e^{y}$, $z_2=ye^{y}$, $y_2=e^{ye^{y}}=x/y$; then
$k(z_1,z_2)=\mathbb C(x,y,ye^{y})=\mathbb C(x,y,e^{y})$ and
$k(y_1,y_2)=\mathbb C(x,e^{y},x/y)=\mathbb C(x,y,e^{y})$ — identical, as required.

**Corollary 2.8 [PROVED].** $W_n\notin\mathcal E$ for every $n\ge1$; in particular
$W_2\notin\mathcal E$ and $\mathcal E\subsetneq\mathcal E(W)$ is re-proved from source.
*Proof.* $\mathcal E\subseteq\mathcal L$ (Def. 0.3) and Theorem 2.7. $\square$

**Corollary 2.9 [PROVED].** For every $n\ge1$, $N_n$ is not a Ritt chain (Thm 1.10); and for every
finite $h\ge2$, $\mathrm{sroot}_h\notin\mathcal E$, i.e. $\ell(h)\ne0$ in the grading of
`super_root_path.md` §5.2. In particular $\boxed{\ell(3)\ge1}$.
*Proof.* Corollary 2.8 with Theorem 1.5; and $\mathrm{sroot}_h=\exp\circ W_{h-1}\circ\ln$ with
$\exp,\ln\in\mathcal E$ invertible in $\mathcal E$, so $\mathrm{sroot}_h\in\mathcal E\iff
W_{h-1}\in\mathcal E$. $\square$

**Remark 2.10 (what Theorems 2.4 and 2.5 are now for).** They are no longer an obstruction — they are
structure. Theorem 2.4 says the differential-algebraic *shape* of $W_n$ is genuinely different from
that of $W$: $W$ solves a first-order rational ODE over $\mathbb C(x)$ and $W_n$ ($n\ge2$) solves no
first-order algebraic ODE at all, needing one exponential of the unknown before its equation becomes
first-order and rational (Prop. 2.2). Theorem 2.5 pins the order of $W_2$ at exactly $2$. Neither
fact is needed for Theorem 2.7 — Rosenlicht's Proposition does not look at differential equations —
but together they explain why $W_2$ is not merely "another $W$": *the Liouvillian obstruction is
uniform in $n$, while the differential order is not.*

**Still open after §2.** Rung (C): $\mathcal E(W)$ is **not** a Liouvillian extension of
$\mathbb C(x)$ (a $W$-step is not one of Rosenlicht's three step types — Rem. 3.3(ii)), so
Theorem 2.7 says nothing about $W_2\in\mathcal E(W)$. What the Proposition *does* give inside a
$W$-elementary tower is Proposition 3.7 below.

---

## 3. (C) $\mathcal E(W)$ as a differential-field tower, and what a proof of $W_2\notin\mathcal E(W)$ needs

### 3.1 The definition

**Definition 3.1 ($W$-elementary tower; $\mathcal E(W)$).** Let $F\subseteq G$ be differential fields of
characteristic $0$ with the **same** field of constants $\mathbb C$. Call $G$ a **$W$-elementary tower
over $F$** if $G=F(\theta_1,\dots,\theta_m)$ and, writing $F_0=F$, $F_i=F_{i-1}(\theta_i)$, each step
is one of:

* **(a) algebraic** — $\theta_i$ is algebraic over $F_{i-1}$;
* **(b) exponential** — $\theta_i\ne0$ and $\theta_i'/\theta_i=g'$ for some $g\in F_{i-1}$;
* **(c) logarithmic** — $\theta_i'=g'/g$ for some $g\in F_{i-1}^{\times}$;
* **(d) $W$-step** — there is $g\in F_{i-1}^{\times}$ with $\theta_i\notin\{0,-1\}$ and
  $$\boxed{\;\theta_i'=\frac{\theta_i\,g'}{g\,(1+\theta_i)}\;}\qquad\text{equivalently}\qquad
  g\,(1+\theta_i)\,\theta_i'=\theta_i\,g' .$$

$\mathcal E(W)$ is the class of germs lying in some $W$-elementary tower over $\mathbb C(x)$ inside
$\mathcal M$; $\mathcal E$ is the sub-class using only (a),(b),(c). The **$W$-depth** of an element is
the least number of $W$-steps in such a tower containing it. (This is the differential-algebraic
rendering of `inverse_structure.md` §5's "$\mathcal E$ closed under composition with $W$"; item (1)
of the wish-list in §5.3 there.)

**Proposition 3.2 (a $W$-step really adjoins $W(g)$, and supplies its own exponential) [PROVED].**
Let $\theta$ be a $W$-step over $F$ with datum $g$, and let $E\ne0$ satisfy $E'=E\theta'$
(i.e. "$E=e^{\theta}$") **in a differential extension of $F(\theta)$ whose field of constants is still
$\mathbb C$** — for instance $E=e^{\theta}\in\mathcal M$ when the tower is realised by germs, which is
the only case used below. Then $\theta E/g$ is a constant; so after normalising the constant,
$\theta e^{\theta}=g$, and
$$e^{\theta}=g/\theta\in F(\theta) .$$

*Proof.* $(\theta E)'=\theta'E+\theta E\theta'=E\theta'(1+\theta)
=E\cdot\dfrac{\theta g'}{g(1+\theta)}\cdot(1+\theta)=\dfrac{\theta E\,g'}{g}$, hence
$\bigl(\theta E/g\bigr)'=\dfrac{(\theta E)'g-\theta E g'}{g^{2}}=0$, and by hypothesis the constants
of the extension are $\mathbb C$, so $\theta E/g\in\mathbb C^{\times}$. $\blacksquare$

**Remark 3.3.** (i) Proposition 3.2 shows the definition is *self-contained*: inside $\mathcal M$ one
need not adjoin $e^{\theta}$ separately, since $e^{\theta}=g/\theta$ already lies in $F(\theta)$.
Whether an *abstract* $W$-step can be performed without enlarging the constants is a separate
question, not settled by Prop. 3.2 and not used here; it is part of what Problem 3.6 must handle.
Throughout §§3–4 every tower is realised inside $\mathcal M$, whose constants are $\mathbb C$.
(ii) A $W$-step is **not a Liouvillian step**: Rosenlicht's three step types are $\theta'\in F$,
$\theta'/\theta\in F$, and $\theta$ algebraic over $F$ (§2.4),
whereas here $\theta'/\theta=g'/(g(1+\theta))\notin F$ because of the $\theta$ in the denominator, and
$\theta'\notin F$, and $\theta$ is transcendental over $F$ whenever $g$ is nonconstant. Together with
Corollary 2.8, $\mathcal E\subsetneq\mathcal E(W)$ and $\mathcal E(W)\not\subseteq\mathcal L$ — so
Theorem 2.7 does **not** apply to $\mathcal E(W)$, which is why rung (C) survives.
(iii) Every step (a)–(d) has the shape $\theta_i'=R_i(\theta_i)$ with $R_i\in F_{i-1}(T)$ rational (for
(a), take the derivative formula of the minimal polynomial). Call such a tower a **Rosenlicht–Singer
tower**. $\mathcal E(W)$ is a very restricted sub-class: only the one extra rational shape
$T g'/(g(1+T))$ is allowed.

### 3.2 What can be proved now

**Theorem 3.4 (single-$W$ reduction) [PROVED].** Suppose $g$ is a germ on $(0,\infty)$ with
$W_2(x)=W\bigl(g(x)\bigr)$ (principal branches). Then necessarily
$$g(x)=W_2(x)\,e^{W_2(x)}=\ln x-\ln W_2(x),$$
and $g\in\mathcal E\iff W_2\in\mathcal E$. Since $W_2\notin\mathcal E$ (Cor. 2.8), this is now
unconditional: **$W_2$ is not $W$ of an elementary function.** The same holds for $W_n$ and $W_{n-1}$
(Thm 4.1(4)).

*Proof.* Put $y=W_2(x)$, so $x=ye^{ye^{y}}$ and hence $e^{ye^{y}}=x/y$, i.e. $ye^{y}=\ln x-\ln y$. If
$y=W(g)$ then $g=ye^{y}=\ln x-\ln y$, which is the first display. If $y\in\mathcal E$ then
$g=\ln x-\ln y\in\mathcal E$. Conversely if $g\in\mathcal E$ then, from $x=ye^{g}$,
$y=xe^{-g}\in\mathcal E$. $\blacksquare$

**Remark 3.4.1 (why the same trick gives nothing for $\mathcal E(W)$).** The proof of Theorem 3.4 is
purely field-theoretic and applies verbatim with $\mathcal E$ replaced by $\mathcal E(W)$; it then
reads $g\in\mathcal E(W)\iff W_2\in\mathcal E(W)$, which is a tautology. The reduction has content
only against a class *not* containing $W_2$ by construction. This is exactly the circularity noted in
`super_root_path.md` Rem. 5.3 for the deformed column.

**Proposition 3.5 (the exact fixed-point relation) [PROVED].** For $x>1$,
$$W_2(x)=W\bigl(\ln x-\ln W_2(x)\bigr),\qquad\text{and}\qquad W_2(x)\sim W(\ln x)\quad(x\to\infty).$$
Formally, iterating, $W_2=W\bigl(L-\ln W(L-\ln W(L-\cdots))\bigr)$ with $L=\ln x$: an **infinite**
$W$-nesting, whereas every element of $\mathcal E(W)$ has finite $W$-depth by Definition 3.1.

*Proof.* The identity is $ye^{y}=\ln x-\ln y$ from Theorem 3.4 read as $y=W(\ln x-\ln y)$. For the
asymptotics: $y\to\infty$ and $ye^{y}=\ln x-\ln y$ give $y=W(\ln x-\ln y)$ with
$\ln y=O(\ln\ln\ln x)=o(\ln x)$, and $W$ is increasing with $W(z(1+o(1)))=W(z)(1+o(1))$ since
$W(z)\sim\ln z$. $\blacksquare$

**This is a heuristic, not a proof** — an infinite formal nesting does not by itself preclude a
different finite-depth representation (compare `super_root_path.md` §5.3, where the $h=\infty$ tower
*is* cheaper than its truncations). Turning Prop. 3.5 into a theorem is exactly Problem 3.6.

### 3.3 The structure theorem that is missing

Rosenlicht's Proposition is not powerless inside a $W$-elementary tower: it can be applied over a
*larger base*. This yields the following normal-form statement, which is new here and is the sharpest
constraint we have on how $\mathcal E(W)$ could possibly contain $W_n$.

**Proposition 3.7 (only the $W$-steps can carry $W_n$) [PROVED].** Let $G=\mathbb C(x)(\theta_1,\dots,
\theta_m)\subseteq\mathcal M$ be a $W$-elementary tower (Def. 3.1) containing $W_n$, and let
$i_1<\dots<i_d$ be the positions of its $W$-steps ($d\ge0$). Then
$$W_n\ \text{is algebraic over}\ F_{i_d}=\mathbb C(x)(\theta_1,\dots,\theta_{i_d}),$$
the sub-tower up to and including the **last** $W$-step. (For $d=0$ read $F_{i_0}=\mathbb C(x)$.)
Consequently: (i) no step *after* the last $W$-step contributes anything to $W_n$; and (ii) taking
$d=0$ recovers $W_n\notin\mathcal E$ (Cor. 2.8) — a tower with no $W$-step would make $W_n$ algebraic
over $\mathbb C(x)$, contradicting Theorem 2.1.

*Proof.* Put $k:=F_{i_d}$, a differential field with constants $\mathbb C$ (it lies in $\mathcal M$).
Every step of $G$ after position $i_d$ is algebraic, exponential or logarithmic, i.e. one of
Rosenlicht's three types (a logarithm $\theta'=g'/g$ is an antiderivative step), so $G$ is a
Liouvillian extension of $k$ in Rosenlicht's sense, with the same constants. With
$y:=W_n\in G$, adjoin $E_1,\dots,E_n$ as in the proof of Theorem 2.7: $G':=G(E_1,\dots,E_n)\subseteq
\mathcal M$ is again a Liouvillian extension of $k$ with constants $\mathbb C$. Take
$z_i:=N_{i-1}(y)$, $y_i:=E_i$; hypotheses (H2) and (H3) are verified exactly as in Theorem 2.7, with
$k$ in place of $\mathbb C(x)$ — note $x\in\mathbb C(x)\subseteq k$, so the three fields
$k(z_*),k(y_*),k(y_*,z_*)$ all equal $k(y,E_1,\dots,E_n)$ as before. Rosenlicht's Proposition gives
$y$ algebraic over $k$. $\blacksquare$


> **Update 2026-08-27 (lead).** The question below is now settled: `W2_in_EW.md` Theorem 3.3 proves $W_2\notin\mathcal E(W)$ **unconditionally** (minimal-tower count against absolute Ax, with the Möbius branch killed by its Thm. 2.8), and its Cor. 3.3.2 closes the “smallest open case” for **any** elementary $F$ and any elementary datum $g$. Problem 3.6 is no longer needed for this conclusion; Cor. 4.3/4.4 below are superseded in strength (not in method). The verdict row of §0 and the summary in §5 should be read with this update.

**Remark 3.7.1.** Proposition 3.7 reduces Problem 3.6 to towers *ending* in a $W$-step, and in
particular reduces the $W$-depth-$1$ case to: *is $W_2$ algebraic over $F(\theta)$, where $F$ is an
elementary field and $\theta=W(g)$ with $g\in F$?* Corollary 4.3 excludes the sub-shape
$W_2=W\circ g$ and Corollary 4.4 excludes $W_2=A(x,W(h))$ with $h$ rational; the general depth-$1$
case is open (§5.3, item 3). Proposition 3.7 does **not** iterate: the data $g_i$ of the earlier
$W$-steps live in the Liouvillian pieces between them, so those pieces cannot be discarded in turn.


**Problem 3.6 (what (C) needs) [OPEN].** *Let $\mathbb C(x)=F_0\subset F_1\subset\dots\subset F_m$ be a
$W$-elementary tower (Def. 3.1) with constants $\mathbb C$. Establish a Liouville/Rosenlicht-type
normal form for the elements of $F_m$: a statement of the form "if $f\in F_m$ satisfies a given
algebraic differential equation over $\mathbb C(x)$, then $f$ lies in a tower of $W$-depth $\le d$ with
$d$ explicit, and the $W$-data $g_i$ are constrained to (an explicit finite list)". Apply it to the
order-$2$ equation of Theorem 2.5.*

The three sub-ingredients, in the language of `inverse_structure.md` §5.3 items (1)–(4):

* item (1) — **done here**: Definition 3.1 and Prop. 3.2 give the differential-algebraic definition of
  $\mathcal E(W)$, including the fact that a $W$-step is closed under taking $e^{\theta}$.
* item (2) — **missing**: the normal form. What exists in the literature (bibliographic records
  verified 2026-08-26 unless marked): Rosenlicht, Publ. Math. IHÉS **36** (1969), 15–22, and Pacific
  J. Math. **65** (1976), 485–492 — elementary/Liouvillian towers only, types (a)–(c); M. Rosenlicht
  and M. F. Singer, *On elementary, generalized elementary, and Liouvillian extension fields*, in
  *Contributions to Algebra (a collection of papers dedicated to Ellis Kolchin)*, Academic Press,
  New York, 1977, 329–342 **[CITED]** (record verified 2026-08-26; content not read) — extends to
  *generalized elementary* towers (algebraic + exp/log of algebraic combinations), still not (d);
  M. J. Prelle and M. F. Singer, *Elementary first integrals of differential equations*, Trans. Amer.
  Math. Soc. **279** (1983), no. 1, 215–229; M. F. Singer, *Liouvillian first integrals of differential
  equations*, Trans. Amer. Math. Soc. **333** (1992), no. 2, 673–688 — these give Darboux-type normal
  forms for *integrating factors* of planar polynomial systems (Singer 1992 proves Liouvillian
  integrability $\Leftrightarrow$ Darboux integrability in the plane). **None of them covers towers
  with a step of type (d)**. They also answer a different question: the vector field
  $y'=y/(x(1+s(1+y)))$, $s'=s(1+y)/(x(1+s(1+y)))$ with $s=ye^{y}$ *does* admit the Liouvillian first
  integrals $se^{-y}/y$ and $xe^{-s}/y$, so a Prelle–Singer/Singer criterion returns "integrable" —
  the forward map $N_n$ is elementary, after all. The difficulty is compositional **inversion**,
  which first-integral theory does not see. We found **no** result in the literature treating adjunction
  of solutions of $\theta'=\theta g'/(g(1+\theta))$.
* item (3) — **missing**: a Hardy-field/transseries closure statement. Precisely: build the Hardy
  field $\mathbb L_W$ generated by the log-exp germs together with $W\circ(\cdot)$, show every
  $\mathcal E(W)$-germ at $+\infty$ lies in it with a well-defined finite $W$-depth, and show the
  fixed-point equation $y=W(L-\ln y)$ of Prop. 3.5 has no solution of finite depth. A model-theoretic
  variant (o-minimal expansion of $\mathbb R_{\mathrm{an,exp}}$ by $W$, and its Hardy field / LE-series
  embedding) would do the same job; we make **no** claim about definability of $W$ in
  $\mathbb R_{\mathrm{an,exp}}$, having verified nothing on that point.

**Verdict for (C): $W_2\notin\mathcal E(W)$ is [OPEN]**, now reduced to Problem 3.6 with item (1)
discharged (Def. 3.1, Prop. 3.2), with the tower normal form Prop. 3.7, and with the unconditional
partial results Theorem 3.4, Corollary 4.3 and Corollary 4.4. This is the **only** rung of the ladder
that remains open.

---

## 4. (D) General $n$, and consequences for `super_root_path.md` §5 and $\mathcal K_4$

### 4.1 What is uniform in $n$

**Theorem 4.1 (uniform statements) [PROVED].** For every $n\ge1$, statement 0 holds; for every
$n\ge2$, statements 1–4 hold:

0. $W_n$ is **not Liouvillian**, hence not elementary; $N_n$ is not a Ritt chain; $\ell(n+1)\ne0$
   (Thm 2.7, Cor. 2.8, Cor. 2.9). The proof is one application of Rosenlicht's Proposition with $n$
   exponential pairs, and is uniform in $n$ with no case analysis.
1. $t,e^{t},e^{te^{t}},\dots,e^{N_{n-1}(t)}$ are algebraically independent over $\mathbb C$ (Thm 2.1).
2. $y=W_n$ satisfies the first-order rational system $y'=y/(x R_n)$, $R_j=1+yE_{j-1}R_{j-1}$ of
   Prop. 2.2, over $\mathbb C(x,y,E_1,\dots,E_{n-1})$ — and **no** first-order algebraic ODE over
   $\mathbb C(x)$ (Thm 2.4). This is a structural difference from $W_1$, not an obstruction to
   Theorem 2.7 (Rem. 2.10).
3. Any Ritt chain representing $N_2$ or $W_2$ has length $\ge2$ (Cor. 1.8). For $n\ge3$ the same
   conclusion needs $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_n\rangle\ge3$, which is
   expected but is **[OPEN]** here (Rem. 4.2); only $N_n\notin\mathfrak C_0$ is immediate.
4. $W_n(x)=W_{n-1}\bigl(\ln x-\ln W_n(x)\bigr)$, and if $W_n=W_{n-1}\circ g$ then
   $g=\ln x-\ln W_n$ and $g\in\mathcal E\iff W_n\in\mathcal E$ (proof of Thm 3.4 verbatim, using
   $x=ye^{N_{n-1}(y)}$, $N_{n-1}(y)=\ln x-\ln y$, $y=xe^{-g}$).

**Remark 4.2 (what is *not* yet uniform).** The exact autonomous order
$\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_n\rangle=n+1$ (Thm 1.7) is proved here only for
$n\le2$; the upper bound $\le n+1$ holds for all $n$. The expected value $n+1$ would give
"$N_n\notin\mathfrak C_{n-1}$", i.e. an $n$-dependent chain-length floor. Likewise the exact
differential order of $W_n$ over $\mathbb C(x)$ is proved to be $2$ for $n=2$ and $\ge2$ for all
$n\ge2$; the expected value is $n$. Both are **[OPEN]** for $n\ge3$ and both reduce to elimination
computations of the kind performed in Theorem 1.7.

### 4.2 The table

| $n$ | $N_n(t)$ | 1st-order ADE for $W_n$ over $\mathbb C(x)$ | diff. order of $W_n$ | chain length for $N_n$ | $W_n\in\mathcal E$? | $W_n\in\mathcal E(W)$? |
|---|---|---|---|---|---|---|
| $0$ | $t$ | — | $0$ | $0$ | yes ($=\mathrm{id}$) | yes |
| $1$ | $te^{t}$ | **yes**: $y'=\dfrac{y}{x(1+y)}$ | $1$ **[PROVED]** | no chain of any length **[PROVED]** (Thm 1.10); $\notin\mathfrak C_1$ also **[PROVED]** directly (Thm 1.9) | **NO** **[PROVED]** (Cor. 2.8; = BCDJ **[CITED]**) | yes ($=W$) |
| $2$ | $te^{te^{t}}$ | **NO** **[PROVED]** (Thm 2.4) | $2$ **[PROVED]** (Thm 2.5) | no chain of any length **[PROVED]** (Thm 1.10); $\notin\mathfrak C_1$ also **[PROVED]** directly (Cor. 1.8) | **NO** **[PROVED]** (Cor. 2.8) | **[OPEN]** (§3.3) |
| $n\ge3$ | $te^{N_{n-1}(t)}$ | **NO** **[PROVED]** | $\ge2$ **[PROVED]**; $=n$ **[OPEN]** | no chain of any length **[PROVED]** (Thm 1.10); *directly*: $\ge1$ **[PROVED]**, $\ge2$ **[OPEN]** ($\log$ last step **[PROVED]**, Thm 1.9$'$) | **NO** **[PROVED]** (Cor. 2.8) | **[OPEN]** |
| $\infty$ | $-W(-t)$ | — | — | — | inverse $W_\infty(T)=Te^{-T}$ is elementary **[PROVED]** in `super_root_path.md` Thm 1.3 | yes |

### 4.3 Consequences for `super_root_path.md` §5 (the grading $\ell$)

Recall $\mathrm{sroot}_{h}=\exp\circ W_{h-1}\circ\ln$ (Thm. 1.2 there) and $\ell(h)=0,1,\ge2$ according
as $\mathrm{sroot}_h\in\mathcal E$, $\in\mathcal E(W)\setminus\mathcal E$, or neither. Since $\exp$ and
$\ln$ are elementary *and* invertible with elementary inverses,
$$\mathrm{sroot}_h\in\mathcal E\iff W_{h-1}\in\mathcal E,\qquad
\mathrm{sroot}_h\in\mathcal E(W)\iff W_{h-1}\in\mathcal E(W).$$
So everything above transfers verbatim to $\ell(3)$. Three consequences, all new relative to §5 there:

**Corollary 4.2b ($\ell(3)\ge1$) [PROVED].** $\mathrm{sroot}_3\notin\mathcal E$, i.e. $\ell(3)\ge1$;
and $\ell(h)\ge1$ for every finite $h\ge2$. (Corollary 2.9.) The `super_root_path.md` §5.1 row
"$h=3$: **[OPEN]**, not known in $\mathcal E(W)$, not known outside" should be updated to "**not
elementary [PROVED]**; membership in $\mathcal E(W)$ **[OPEN]**", and §5.2's $\ell(3)$ **[OPEN]**
narrowed to $\ell(3)\in\{1\}\cup\{\ge2\}$ with $\ell(3)\ge1$ proved. *(That file is not edited from
here; this is the statement to propagate.)*


> **Update 2026-08-27 (lead).** Superseded in strength by `W2_in_EW.md` Thm. 3.3 / Cor. 3.3.2 ($W_2$ not algebraic over $F(W(g))$ for any elementary $F$, $g$).

**Corollary 4.3 (the cheap route to $\ell(3)=1$ is provably unavailable) [PROVED].** There is **no**
elementary $g$ with $W_2=W\circ g$ — equivalently, no elementary $g$ with
$\mathrm{sroot}_3=\exp\circ W\circ g\circ\ln$.

*Proof.* Theorem 3.4 gives $g\in\mathcal E\iff W_2\in\mathcal E$, and $W_2\notin\mathcal E$ by
Corollary 2.8. $\blacksquare$

This is the exact point at which $h=3$ differs from $h=2$. For $h=2$ the identity
$\mathrm{sroot}_2(y)=e^{W(\ln y)}$ *is* "one $W$ of an elementary argument", which is what makes
$\ell(2)=1$ provable from $W\notin\mathcal E$. Corollary 4.3 says that pattern **cannot repeat** at
$h=3$: if $\ell(3)=1$, the witnessing tower cannot be $W\circ(\text{elementary})$. Combined with
Corollary 4.4 (which excludes $A(x,W(h))$ for $h$ rational) and Proposition 3.7 (which shows only the
$W$-steps matter), the surviving $W$-depth-$1$ shape is $W_2$ algebraic over $F(W(g))$ with $F$
elementary and $g\in F$ non-rational — the smallest open case (§5.3, item 3). We do **not** claim
that excluding depth $1$ would settle $\ell(3)$: depths $\ge2$ would remain.

**Corollary 4.4 (a proved structural separation between $h=2$ and $h=3$) [PROVED].** $W_1$ satisfies a
first-order rational ODE over $\mathbb C(x)$ and $W_2$ satisfies none; the differential orders over
$\mathbb C(x)$ are $1$ and $2$ respectively. In particular $W_2$ is **not** obtainable from $W_1$ by
any construction that preserves "satisfies a first-order algebraic ODE over $\mathbb C(x)$" — e.g.
$W_2\ne A(x,W_1(h(x)))$ for $A$ algebraic in both arguments and $h\in\mathbb C(x)$.

*Proof.* Theorems 2.4 and 2.5 give the first part. For the second, suppose $y=W_2=A(x,\theta)$ with
$A$ algebraic in both arguments and $\theta=W(h)$, $h\in\mathbb C(x)$. If $h$ is constant then so is
$\theta$ and $y=A(x,\theta)$ is algebraic over $\mathbb C(x)$, contradicting
$\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=2$; so $h$ is nonconstant, and in particular
$h\ne0$ (needed for $\theta'=\theta h'/(h(1+\theta))$ to be defined). (i) $\theta$ is
transcendental over $\mathbb C(x)$: otherwise $\theta$ is algebraic and so is $e^{\theta}=h/\theta$,
whence $\theta\in\mathbb C$ by Lemma 1.8b — false. (ii) $\mathbb C(x,\theta)$ is a differential field:
$\theta'=\theta h'/(h(1+\theta))\in\mathbb C(x,\theta)$. (iii) $y$ is algebraic over
$\mathbb C(x,\theta)$, so $y'\in\overline{\mathbb C(x,\theta)}$. (iv) $x,y$ are algebraically
independent (proof of Thm 2.4), so $\operatorname{trdeg}_{\mathbb C}\mathbb C(x,y)=2=
\operatorname{trdeg}_{\mathbb C}\mathbb C(x,\theta)$, and $\mathbb C(x,y)\subseteq
\overline{\mathbb C(x,\theta)}$ forces $\overline{\mathbb C(x,\theta)}$ to be algebraic over
$\mathbb C(x,y)$ (additivity of transcendence degree). Hence $y'$ is algebraic over $\mathbb C(x,y)$,
contradicting Theorem 2.4. $\blacksquare$

Note the strength and the limit of Corollary 4.4: it kills $W$-depth $1$ with a **rational** datum
outright and unconditionally, whereas Corollary 4.3 kills $W$-depth $1$ with an *elementary* datum
only in the shape $W\circ g$. Between them, the surviving depth-$1$ shapes are
$A\bigl(x,W(h)\bigr)$ with $h$ elementary but not rational and $A$ genuinely bivariate — the smallest
open case.

### 4.4 Consequences for $\mathcal K_4$ (`inverse_structure.md` §5.4, §5.6)

$\mathcal K_r=\mathcal E(W)$ for non-integer $r\in(1,3]$ (Thm 5.4 there), and rank $3$/$4$ adjoin the
Koenigs function $\psi_a$ and the Abel function $\alpha_{\mathrm{Ab}}$. What §§1–3 add:

1. **`inverse_structure.md` §5.3's four ingredients: (1) and (4) are now discharged.** Item (1), a
   differential-algebraic definition of $\mathcal E(W)$, is Definition 3.1 with Proposition 3.2. Item
   (4), "a check that the *composition* closure does not accidentally produce it, which is the step
   Bronstein et al. handle for $W$ itself by Rosenlicht's theorem", is Theorem 2.7: the same
   Rosenlicht Proposition handles $W_n$ for every $n$, with $n$ exponential pairs instead of one.
   Consequently **§5.3's headline [OPEN] must be split**: "the third super-root is not elementary" is
   now **[PROVED]**, and only "is it in $\mathcal E(W)$?" remains open, needing items (2)–(3) — i.e.
   Problem 3.6, now sharpened by Proposition 3.7. The memo's closing line, "the ladder is proved to
   rise once and is not proved to rise again", stands as written, but the reason has changed: it is no
   longer that we cannot prove $W_2\notin\mathcal E$; it is that $\mathcal E(W)$ is not a Liouvillian
   class and Rosenlicht's Proposition does not reach it.
2. **A structural invariant along the height axis, blind to the rank axis.** Every object in the
   $\mathcal E(W)$ table of `inverse_structure.md` §5.1 satisfies a *first-order rational* ODE over
   $\mathbb C$ of the relevant variable, because in each row the $W$-datum $g$ has logarithmic
   derivative $g'/g$ rational in that variable (verified row by row by the referee) — whence
   $u=W(g)$ obeys $u'=u\,(g'/g)/(1+u)$, rational in $(x,u)$. It is **not** enough for $g$ merely to be
   elementary: that would give a first-order equation over a *larger* field, not over $\mathbb C(x)$.
   $W_2$, by contrast, has order exactly $2$ (Thm 2.5). This invariant does **not** separate
   $\mathcal E(W)$ from $\mathcal E$ (both contain elements of every order), so it grades the $W_n$,
   not the classes — a caution against reading "cost" off the order.
3. **No claim is made about $\psi_a$ or $\alpha_{\mathrm{Ab}}$ here.** In particular we do *not* assert
   that Koenigs/Abel functions are non-differentially-algebraic; that would be the natural way to
   separate $\mathcal K_4$ from $\mathcal K_3$ and it is **[OPEN]** and out of this card's scope.
4. **The $q<1$ column is untouched.** Every argument above uses $N_n(t)=te^{N_{n-1}(t)}$ with the
   genuine exponential; the deformed nesting $N^{(q)}_n$ of `super_root_path.md` §4.4 replaces
   $\exp$ by $\Phi_q^{-1}$ and Theorem 2.1's dominance lemma would have to be redone. **[OPEN]**

---


> **Update 2026-08-27 (lead).** Rung (C) of the ladder is closed: $W_2\notin\mathcal E(W)$ [PROVED, unconditional] — `W2_in_EW.md` Thm. 3.3; hence $\ell(3)\ge2$ and “(O1) $\Rightarrow\mathcal K_3\subsetneq\mathcal K_4$” hold unconditionally. Absolute Ax is [CITED at a secondary source] there (Kirby arXiv:0708.1352 Thm. 1.1); Ax 1971 primary unread.

## 5. Summary: the ladder, and the open problems

### 5.1 What is proved here (citations only where marked)

**The headline, from Rosenlicht 1969 read at source:**

* **Thm 2.7 [PROVED].** For every $n\ge1$, $W_n$ lies in **no Liouvillian extension of
  $\mathbb C(x)$** with constants $\mathbb C$. Hence (Cor. 2.8) $W_n\notin\mathcal E$; hence
  (Cor. 2.9, Thm 1.10) $N_n$ is **not a Ritt chain**, and $\ell(h)\ne0$ for every finite $h\ge2$ —
  in particular the third super-root is **not elementary** and $\ell(3)\ge1$.
* **Prop. 3.7 [PROVED].** In any $W$-elementary tower containing $W_n$, $W_n$ is algebraic over the
  field at the **last $W$-step**: the Liouvillian steps after it contribute nothing.

**Supporting structure, proved from scratch:**

* **Thm 1.6.** A Ritt chain of length $n$ satisfies an autonomous ADE of order $\le n+1$ (new
  invariant; it bounds chains from below, so it forbids only *short* chains).
* **Thm 1.7 / Cor. 1.8.** $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_1\rangle=2$,
  $\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_2\rangle=3$; hence $N_2\notin\mathfrak C_1$
  directly. (For $n\ge3$ the value $n+1$ is **[OPEN]**.)
* **Thm 1.9 / Thm 1.9$'$.** $N_1\notin\mathfrak C_1$; and $N_n\notin\mathfrak C_1$ via a $\log$ last
  step for every $n$ — both via Kolchin–Ostrowski **[CITED]** and Lemma 1.8b (Rosenlicht's residue
  argument, **[CITED]** p. 22).
* **Lemma 2.0 / Thm 2.1.** $t,e^{t},e^{te^{t}},\dots,e^{N_{n-1}(t)}$ algebraically independent over
  $\mathbb C$, by elementary dominance — no appeal to Ax.
* **Prop. 2.2 / Cor. 2.3.** The exact first-order system for $W_n$; for $n=2$,
  $y'=y/\bigl(x(1+ye^{y}+y^{2}e^{y})\bigr)$ and $ye^{y}=\ln x-\ln y$ (checked to 40 dps here, 80 dps
  by the referee).
* **Thm 2.4.** For every $n\ge2$, $W_n$ satisfies **no** first-order algebraic ODE over $\mathbb C(x)$.
* **Thm 2.5.** $W_2$ has differential order exactly $2$, with an explicit ADE (verified numerically).
* **Def. 3.1 / Prop. 3.2.** $\mathcal E(W)$ as a differential-field tower with $W$-step
  $\theta'=\theta g'/(g(1+\theta))$; inside $\mathcal M$ such a step supplies $e^{\theta}=g/\theta$ free.
* **Thm 3.4 / Cor. 4.3.** $W_2$ is **not** $W$ of an elementary function (unconditional, given
  Cor. 2.8): the mechanism that gives $\ell(2)=1$ does not repeat at $h=3$.
* **Cor. 4.4.** $W_2\ne A\bigl(x,W(h(x))\bigr)$ for $A$ algebraic and $h$ rational — unconditional.

### 5.2 The ladder

| rung | statement | verdict |
|---|---|---|
| (A) | $W_2\notin\mathcal E$; $N_2$ is not a Ritt chain | **[PROVED]** (Cor. 2.8 + Thm 1.5; Ritt **[CITED]**) |
| (A$'$) | $W\notin\mathcal E$ | **[PROVED]** here (Cor. 2.8, $n=1$); agrees with BCDJ **[CITED]** |
| (B) | $W_n$ is not Liouvillian, **every** $n\ge1$ | **[PROVED]** (Thm 2.7; Rosenlicht 1969 **[CITED, read at source]**) |
| (C) | $W_2\notin\mathcal E(W)$ | **[OPEN]** — the only open rung; reduced to Problem 3.6, sharpened by Prop. 3.7, with depth-$1$ shapes largely excluded (Cor. 4.3, 4.4) |
| (D) | uniformity in $n$ | Thm 4.1 items 0, 1, 2, 4 hold for all $n$ in range **[PROVED]**; the $n$-dependent floors (order $=n$, chain length $\ge n$) are **[OPEN]** (Rem. 4.2) |

**Retraction of round 1's one-line summary.** The first version of this file concluded: *"The third
super-root is **not** harder than the second for a reason anyone has proved."* **That is false and is
withdrawn.** It rested on a claim about Rosenlicht's theorem made without reading it (§2.4). The
correct summary is the opposite:

> **The single theorem that makes $\mathcal E\subsetneq\mathcal E(W)$ a theorem also settles every
> $W_n$ at once.** Rosenlicht's Proposition takes $n$ exponential/logarithm pairs, and the nesting
> $N_n(t)=te^{N_{n-1}(t)}$ hands it exactly $n$ of them, with all three fields coinciding. So the
> whole finite-height super-root tower is non-elementary, indeed non-Liouvillian, for one uniform
> reason. What is genuinely harder at $h=3$ is something else: $\mathcal E(W)$ is not a Liouvillian
> class, so nothing in Liouville–Rosenlicht theory decides membership in it — and the extra
> differential order of $W_2$ (Thm 2.5) shows the difference is real, not notational.

### 5.3 Open problems, in the order we would attack them

1. **Problem 3.6** — a Rosenlicht/Singer-type normal form for $W$-elementary towers. This is now the
   *whole* of what is open. Proposition 3.7 reduces it to towers ending in a $W$-step.
2. **The residual $W$-depth-$1$ case**: is $W_2$ algebraic over $F(W(g))$ with $F$ elementary,
   $g\in F$ non-rational? Corollary 4.3 kills $W\circ g$, Corollary 4.4 kills rational $g$.
3. **$\operatorname{trdeg}_{\mathbb C}\mathbb C\langle N_n\rangle=n+1$ and $\operatorname{ord}W_n=n$**
   for $n\ge3$ (Rem. 4.2) — elimination computations, likely mechanisable; they would give an
   $n$-graded refinement of the (now uniform) non-elementarity.
4. **A Ritt-side proof** of $N_n\notin\mathfrak C$ that never leaves the compositional picture
   (§1.6). The conclusion is no longer in doubt; only the method is missing.
5. **A Hardy-field closure statement for $\mathbb L_W$** (§3.3 item (3)) — would settle Problem 3.6
   by the transseries route, and would make Prop. 3.5's infinite $W$-nesting a proof.
6. **The deformed column** $N^{(q)}_n$ (§4.4 item 4): Theorem 2.1's dominance lemma and the
   exponential pairs of Theorem 2.7 both have to be redone with $\Phi_q^{-1}$ in place of $\exp$.

### 5.4 References and citation status

**Read at source in the course of this file (round 1 revision):**

* M. Rosenlicht, *On the explicit solvability of certain transcendental equations*, Publ. Math. IHÉS
  **36** (1969), 15–22. Numdam `PMIHES_1969__36__15_0.pdf`, retrieved and text-extracted 2026-08-27.
  The Proposition (p. 21) and the definition of *liouvillian extension* (p. 21) are quoted verbatim in
  §2.4; the residue argument (p. 22) is quoted in Lemma 1.8b; $ye^{y}=x$ appears there as Rosenlicht's
  own example. **[CITED]**
* J. F. Ritt, *Elementary functions and their inverses*, Trans. Amer. Math. Soc. **27** (1925), no. 1,
  68–90. Free AMS full text, read; p. 68 and §23 p. 89 quoted verbatim in §1.1. Ritt imposes no
  injectivity hypothesis. **[CITED]**
* V. Ravi Srinivasan, *Extensions by antiderivatives, exponentials of integrals and by iterated
  logarithms*, arXiv:0811.3004, Theorem 2.3 — the Kolchin–Ostrowski theorem, quoted verbatim in §1.5.
  **[CITED]** (classical attribution: Ostrowski; E. R. Kolchin, Amer. J. Math. **90** (1968),
  1151–1164; further proofs by Ax and Rosenlicht.)

**Bibliographic records verified, statements not read here:**

* M. Bronstein, R. M. Corless, J. H. Davenport, D. J. Jeffrey, *Algebraic properties of the Lambert
  $W$ function from a result of Rosenlicht and of Liouville*, Integral Transforms Spec. Funct. **19**
  (2008), no. 10, 709–712, doi:`10.1080/10652460802332342`. Its result is the $n=1$ case of
  Theorem 2.7 and is now **independently reproved** here from Rosenlicht. **[CITED]**
* M. Rosenlicht, Pacific J. Math. **24** (1968), 153–161; Pacific J. Math. **65** (1976), 485–492,
  doi:`10.2140/pjm.1976.65.485`. Not used.
* M. J. Prelle, M. F. Singer, Trans. Amer. Math. Soc. **279** (1983), no. 1, 215–229; M. F. Singer,
  *Liouvillian first integrals of differential equations*, Trans. Amer. Math. Soc. **333** (1992),
  no. 2, 673–688. Records verified; content **[CITED-unverified]**. Listed in §3.3 as the nearest
  existing normal-form theory (Darboux-type, for planar first integrals) — it does not cover $W$-steps.
* J. Ax, Ann. of Math. (2) **93** (1971), 252–268 — mentioned for orientation only (Rem. 2.1.1);
  Theorem 2.1 is proved from scratch.
* M. Rosenlicht, M. F. Singer, *On elementary, generalized elementary, and Liouvillian extension
  fields*, in *Contributions to Algebra*, Academic Press (1977), 329–342. **[CITED-unverified]**;
  record verified 2026-08-26 (`literature/citation_verification.md` §14.4, P16); content not read.

*Round 1 correction: the earlier disclaimer that "no source PDF in this session yielded
machine-readable text" was accurate for the session in which it was written but wrong as a claim
about the sources. Ritt 1925, Rosenlicht 1969 and the Kolchin–Ostrowski statement are all freely
available and machine-readable, and have now been read.*
