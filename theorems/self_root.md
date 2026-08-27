# Self-roots $a[r]a=n$ across the strips: closed forms, the multiplicative-strip special function, and *2 is the unique universal self-root of 4*

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not** the degeneracy locus here — Def. 5.0's $\mathcal L_1,\mathcal L_2$ are the universal-self-root loci in $(a,n)$-coordinates (DEFINITIONS.md §3.3).

**Card:** 13cfdf65 · **Date:** 2026-08-26 · **Sources:** `theorems/deformed_factorial.md` §0
(Construction A, $\Phi_q^{-1}$ via $W$) and Prop. 1.6 (the implicit-function template),
`theorems/third_strip.md` / `tests/test_third_strip.py` (Koenigs harness), `lean/STATUS.md`
(`Φ_inv`, `Φ_M`, `M_succ`, `A_two_two`, `M_two_two`) · **Numerics:** `tests/test_self_root.py`
(mpmath, 30 digits; 12 groups, all passing) · **Referee round 1 (2026-08-26):**
`theorems/self_root_REFEREE.md` — no result broken; eight editorial must-fixes applied below
(##1–8 flagged in place), none altering a theorem statement · **Status legend:** **[PROVED]** = proved in full
here; **[CITED]** = attributed to a named external source; **[NUMERICAL]** = test file only,
labelled as such in the statement; **[OPEN]**.

**Status in one paragraph.** On the *additive* strip the self-root is elementary and explicit:
$\rho_{1+q}(n)=\Phi_q^{-1}\bigl(\tfrac12\Phi_q(n)\bigr)=M_q(n,\tfrac12)$, a Lambert-$W$ closed
form, a bijection of $(0,\infty)$ (Thm. 1.1). On the *multiplicative* strip everything changes:
$a\mapsto a[2{+}q]a$ is **not** injective, its generating function $S_q(a)=a\Phi_q(a)$ is
strictly convex with a closed-form minimiser $a_q^\ast=W(2\alpha/e)/(2\alpha)$, and the exact
domain of the principal self-root is $[n_q^{\min},\infty)$ with $n_q^{\min}=\Phi_q^{-1}\bigl(S_q(a_q^\ast)\bigr)>0$
increasing from $0$ to $e^{-1/e}$ (Thm. 2.3). *This kills the "$n\to0^+$" asymptotic requested
in the card:* for fixed $q\in(0,1)$ there is no $n\to0^+$ regime at all, and the honest
substitutes are a square-root fold at $n\downarrow n_q^{\min}$ and the second branch's decay as
$n\uparrow e_q$ (Thm. 4.2). The defining equation $(1-q)a^2+qa\ln a=\Phi_q(n)$ reduces *exactly*
to $u\,e^{\,u-\lambda/u}=\alpha$; for $\lambda\ne0$ that is **not** an instance of the $r$-Lambert
defining equation and **not** of the rational-multiplier generalized $W$, so we record
non-membership **of the equation** in those two named classes as a fact, note the single fibre
$n=e_q$ ($\lambda=0$) where it degenerates to $u e^u=\alpha$ and the self-root *is*
$W$-expressible, and leave the function-level question **[OPEN]** — we do **not** claim a
non-expressibility theorem (§2.6). Monotonicity in $q$ on both strips is proved by the Prop.-1.6 template, with the
numerator collapsing to $(2a-n)/q$ resp. $(a^2-n)/q$ after the defining identity is substituted
(§3). The headline theorem — $a[r]a=n$ for **all** $r\in[1,3]$ iff $(a,n)=(2,4)$ — is proved in
§5, together with the observation that it survives to $r\in[1,4]$ and beyond, that its
sufficiency half is already formalized (`A_two_two`, `M_two_two`), and that the third-strip half
is *not* a numerical statement at all.

**Honesty about novelty.** $\rho_1=n/2$, $\rho_2=\sqrt n$, $\rho_3=e^{W(\ln n)}$ and the fact
that $a^a=n$ is solvable only for $n\ge e^{-1/e}$ are classical (the last is the $x^x$ minimum,
Euler). $2[r]2=4$ for all integer $r\ge1$ is folklore and predates this project. What is new here
is the *deformed* content: the identity $\rho_{1+q}=M_q(\cdot,\tfrac12)$, the closed-form
critical point $a_q^\ast$ and the exact domain $n_q^{\min}(q)$, the two exact derivative
formulas, the $q$-monotonicity trichotomy with $n=4$ (strip 1) and $n\in\{1,4\}$ (strip 2) as the
invariant fibres, and the reduction $u e^{u-\lambda/u}=\alpha$.

---

## 0. Conventions and the problem

Notation is that of `theorems/deformed_factorial.md` §0, which we use without further comment.
Throughout $q\in(0,1)$ is fixed; $q=0,1$ occur only as limits and are always flagged.

$$\alpha:=\frac{1-q}q,\qquad \kappa:=\frac q{1-q}=\frac1\alpha,\qquad
\Phi_q(x):=(1-q)x+q\ln x\ \ (x>0),\qquad \Phi_q^{-1}(s)=\tfrac1\alpha W\bigl(\alpha e^{s/q}\bigr),$$

$$A_q(a,b):=\Phi_q^{-1}\bigl(\Phi_q(a)+\Phi_q(b)\bigr),\qquad
M_q(a,b):=\Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr),\qquad e_q:=\Phi_q^{-1}(0)=\frac{W(\alpha)}\alpha\in(0,1).$$

**Lemma 0.1 (generator).** **[PROVED]** (= Lemma 0.1 of `deformed_factorial.md`, quoted, not
reproved.) $\Phi_q$ is a real-analytic strictly increasing bijection $(0,\infty)\to\mathbb R$
with $\Phi_q'(x)=(1-q)+q/x>0$ and $\Phi_q''(x)=-q/x^2<0$. $\blacksquare$

**Definition 0.2 (the three strips).** For $r\in[1,4]$ write $a[r]b$ for the Construction-A rank-$r$
operation:

| strip | rank | operation | $q\to0^+$ | $q\to1^-$ |
|---|---|---|---|---|
| **1** | $r=1+q$ | $a[1{+}q]b:=A_q(a,b)=\Phi_q^{-1}(\Phi_q a+\Phi_q b)$ | $a+b$ | $ab$ |
| **2** | $r=2+q$ | $a[2{+}q]b:=M_q(a,b)=\Phi_q^{-1}(b\,\Phi_q a)$ | $ab$ | $a^b$ |
| **3** | $r=3+q$ | $a[3{+}q]h:=T_q(a,h)$, $T_q(a,0)=1$, $T_q(a,h{+}1)=M_q\bigl(a,T_q(a,h)\bigr)$ | $a^b$ | ${}^h a$ |

(For strip 3 the second argument is a *height*; $T_q(a,1)=M_q(a,1)=a$.)

**Definition 0.3 (self-root).** $\rho_r(n)$ is a positive solution $a$ of $a[r]a=n$. Classically
$\rho_1(n)=n/2$, $\rho_2(n)=\sqrt n$, $\rho_3(n)=e^{W(\ln n)}=\ln n/W(\ln n)$.

Note at once the *structural asymmetry* that organises this note. On strip 1 the diagonal is a
**special value of the second argument**,
$$A_q(a,a)=\Phi_q^{-1}\bigl(2\Phi_q(a)\bigr)=M_q(a,2),\tag{0.1}$$
so inverting it is inverting an operation of the *next* strip at a fixed scalar. On strip 2 the
diagonal is $M_q(a,a)=\Phi_q^{-1}\bigl(a\Phi_q(a)\bigr)$, in which $a$ occurs in **both** slots;
neither partial inverse of $M_q$ (Prop. 6.2) reaches it. Everything hard below is a consequence
of (0.1) failing one rank up.

---

## 1. The first strip: $\rho_{1+q}=M_q(\cdot,\tfrac12)$

**Theorem 1.1 (existence, uniqueness, closed form, domain).** **[PROVED]** Fix $q\in(0,1)$.

**(1)** $D_q:a\mapsto A_q(a,a)$ is a real-analytic, strictly increasing bijection
$(0,\infty)\to(0,\infty)$, with $D_q'(a)=2\Phi_q'(a)/\Phi_q'(D_q(a))>0$.

**(2)** Consequently $a[1{+}q]a=n$ has, for **every** $n\in(0,\infty)$, exactly one solution
$a=\rho_{1+q}(n)\in(0,\infty)$, and
$$\boxed{\ \rho_{1+q}(n)=\Phi_q^{-1}\Bigl(\tfrac12\Phi_q(n)\Bigr)=M_q\bigl(n,\tfrac12\bigr)
=\frac1\alpha\,W\Bigl(\alpha\sqrt n\,e^{\alpha n/2}\Bigr),\qquad\alpha=\frac{1-q}q.\ }\tag{1.1}$$

**(3)** $\rho_{1+q}$ is a real-analytic strictly increasing bijection $(0,\infty)\to(0,\infty)$
with $\rho_{1+q}'(n)=\Phi_q'(n)/\bigl(2\Phi_q'(\rho_{1+q}(n))\bigr)>0$, and
$\rho_{1+q}\bigl(A_q(a,a)\bigr)=a$.

**(4) Endpoints.** $\rho_{1+q}(n)\to n/2$ as $q\to0^+$ and $\to\sqrt n$ as $q\to1^-$, for each
fixed $n>0$; both are the classical $\rho_1,\rho_2$.

*Proof.* **(1)** $D_q=\Phi_q^{-1}\circ(2\Phi_q)$ is a composition of real-analytic strictly
increasing bijections $(0,\infty)\to\mathbb R\to\mathbb R\to(0,\infty)$ (Lemma 0.1); the
derivative formula is the chain rule. **(2)** $D_q(a)=n\iff2\Phi_q(a)=\Phi_q(n)\iff
a=\Phi_q^{-1}(\tfrac12\Phi_q(n))$, unique because $\Phi_q$ is injective. The middle expression
in (1.1) is $M_q(n,b)$ at $b=\tfrac12$ by definition. For the Lambert form, put
$s=\tfrac12\Phi_q(n)$; then $s/q=\tfrac{\alpha n}2+\tfrac12\ln n$, so
$\alpha e^{s/q}=\alpha\sqrt n\,e^{\alpha n/2}$ and $\Phi_q^{-1}(s)=W(\alpha e^{s/q})/\alpha$.
**(3)** is the inverse-function theorem applied to (1). **(4)** $\Phi_q\to\mathrm{id}$ as
$q\to0^+$ and $\Phi_q/q\to\ln$ as $q\to1^-$, uniformly on compacts of $(0,\infty)$; in the
second case the factor $q$ cancels between $\Phi_q$ and $\Phi_q^{-1}$, giving
$\exp(\tfrac12\ln n)$. $\blacksquare$

**Remark 1.2 (why this is the deformed midpoint).** $\Phi_q$ is an isomorphism
$\bigl((0,\infty),A_q\bigr)\to(\mathbb R,+)$, so $\rho_{1+q}(n)$ is literally the $\Phi_q$-mean
$\Phi_q^{-1}\bigl(\tfrac{\Phi_q(n)+\Phi_q(n)}2\bigr)$ of $n$ with itself — a *quasi-arithmetic
mean* in the sense of Kolmogorov–Nagumo–de Finetti with generator $\Phi_q$ **[CITED]**. What is
special is not the mean but the generator: $\Phi_q$ interpolates $\mathrm{id}$ and $\ln$, so the
same formula reads "halve" at $q=0$ and "square-root" at $q=1$.

**Proposition 1.3 (the sandwich, and the invariant fibre $n=4$).** **[PROVED]** For every
$q\in(0,1)$ and $n>0$, with $a:=\rho_{1+q}(n)$:
$$h(a):=2\Phi_q(a)-\Phi_q(n)\quad\text{satisfies}\quad
h(n/2)=q\ln\frac n4,\qquad h(\sqrt n)=(1-q)\sqrt n\,\bigl(2-\sqrt n\bigr).$$
Hence, $h$ being strictly increasing with the unique zero $a$,
$$n>4\Rightarrow\sqrt n<a<\tfrac n2,\qquad n<4\Rightarrow\tfrac n2<a<\sqrt n,\qquad
n=4\Rightarrow a=2\ \text{ for every }q .$$

*Proof.* $h(n/2)=2\bigl[(1-q)\tfrac n2+q\ln\tfrac n2\bigr]-(1-q)n-q\ln n=q\bigl(2\ln\tfrac
n2-\ln n\bigr)=q\ln\tfrac n4$. And $h(\sqrt n)=2(1-q)\sqrt n+q\ln n-(1-q)n-q\ln n
=(1-q)\sqrt n(2-\sqrt n)$. For $n>4$ both $\ln\frac n4>0$ and $2-\sqrt n<0$, so $h(n/2)>0>h(\sqrt
n)$ and the zero lies strictly between; $n<4$ reverses both signs; $n=4$ makes both vanish, and
$h(2)=0$ identifies the zero as $a=2$. $\blacksquare$

**Corollary 1.4 (asymptotics on strip 1).** **[PROVED]** For fixed $q\in(0,1)$, as $n\to\infty$
$$\rho_{1+q}(n)=\frac n2-\frac\kappa2\ln n+\kappa\ln2+o(1),\qquad \kappa=\frac q{1-q},$$
and as $n\to0^+$
$$\rho_{1+q}(n)=\sqrt n\;e^{\frac\alpha2 n-\alpha\rho_{1+q}(n)}=\sqrt n\bigl(1-\alpha\sqrt
n+O(n)\bigr).$$

*Proof.* The defining identity is $(1-q)a+q\ln a=\tfrac12(1-q)n+\tfrac q2\ln n$, i.e.
$$a=\frac n2+\frac\kappa2\ln n-\kappa\ln a\qquad\text{and}\qquad
\ln a=\tfrac12\ln n+\tfrac\alpha2n-\alpha a,\tag{1.2}$$
the two forms obtained by solving for the linear resp. the logarithmic term. As $n\to\infty$,
Prop. 1.3 gives $\sqrt n<a<n/2$, so $\ln a=\ln n-\ln2+o(1)$; substituting in the first form of
(1.2) gives the stated expansion. As $n\to0^+$, Prop. 1.3 gives $n/2<a<\sqrt n\to0$;
exponentiating the second form of (1.2) gives the exact identity, and $e^{\frac\alpha2n-\alpha
a}=1-\alpha a+O(n)=1-\alpha\sqrt n+O(n)$ by the same sandwich. $\blacksquare$

*(Both statements are checked at 30 digits in test group 3.)*

---

## 2. The second strip: a fold, an exact domain, and a new transcendental equation

**Definition 2.1.** $S_q(a):=a\,\Phi_q(a)=(1-q)a^2+q\,a\ln a$ on $(0,\infty)$, so that
$$a[2{+}q]a=M_q(a,a)=\Phi_q^{-1}\bigl(S_q(a)\bigr),\qquad\text{and}\qquad
a[2{+}q]a=n\iff S_q(a)=\Phi_q(n).\tag{2.1}$$

**Proposition 2.2 (the shape of $S_q$).** **[PROVED]** Fix $q\in(0,1)$.

**(1)** $S_q$ is real-analytic and **strictly convex**: $S_q'(a)=2(1-q)a+q\ln a+q$ and
$S_q''(a)=2(1-q)+q/a>0$.

**(2)** $S_q(0^+)=0$, $S_q(+\infty)=+\infty$, and $S_q(a)<0\iff a<e_q$, $S_q(a)=0\iff a=e_q$.

**(3)** $S_q$ has a unique critical point, a strict global minimum, at
$$\boxed{\ a_q^\ast=\frac{W\!\bigl(2\alpha/e\bigr)}{2\alpha}\in\Bigl(0,\tfrac1e\Bigr),
\qquad\text{characterised by}\qquad \ln a_q^\ast=-1-2\alpha a_q^\ast,\ }\tag{2.2}$$
with $a_q^\ast<e_q$, and the minimum value is
$$\boxed{\ m_q:=S_q(a_q^\ast)=-a_q^\ast\bigl((1-q)a_q^\ast+q\bigr)=-\,(a_q^\ast)^2\,\Phi_q'(a_q^\ast)\ <0 .\ }\tag{2.3}$$
$S_q$ is strictly decreasing on $(0,a_q^\ast]$ from $0$ to $m_q$ and strictly increasing on
$[a_q^\ast,\infty)$ from $m_q$ to $+\infty$.

**(4) Endpoints.** $a_q^\ast\to0$ and $m_q\to0^-$ as $q\to0^+$; $a_q^\ast\to1/e$ and
$m_q\to-1/e$ as $q\to1^-$ — the classical minimum of $a\ln a$.

*Proof.* **(1)** $S_q'=\Phi_q+a\Phi_q'=(1-q)a+q\ln a+(1-q)a+q$; differentiate again. **(2)**
$(1-q)a^2\to0$ and $qa\ln a\to0$ as $a\to0^+$; $\operatorname{sign}S_q(a)=\operatorname{sign}\Phi_q(a)$
since $a>0$, and $\Phi_q$ is increasing with $\Phi_q(e_q)=0$. **(3)** $S_q'(a)=0$ reads
$2\alpha a+\ln a=-1$ after division by $q$; exponentiating, $a\,e^{2\alpha a}=e^{-1}$, i.e.
$(2\alpha a)e^{2\alpha a}=2\alpha/e$, whence $2\alpha a=W(2\alpha/e)$ on the principal branch
($2\alpha a>0$, argument $>0$). Strict convexity makes this critical point the unique global
minimum. Since $W(x)<x$ for $x>0$, $a_q^\ast<(2\alpha/e)/(2\alpha)=1/e$. Substituting
$q\ln a_q^\ast=-q-2(1-q)a_q^\ast$ into $S_q$:
$$S_q(a_q^\ast)=(1-q)(a_q^\ast)^2+a_q^\ast\bigl(-q-2(1-q)a_q^\ast\bigr)
=-(1-q)(a_q^\ast)^2-q\,a_q^\ast,$$
which is (2.3); it is $<0$, so $a_q^\ast<e_q$ by (2). **(4)** As $q\to1^-$, $\alpha\to0$ and
$W(x)\sim x$, so $a_q^\ast\to1/e$ and $m_q\to-1/e$. As $q\to0^+$, $\alpha\to\infty$ and
$W(2\alpha/e)\sim\ln(2\alpha)$, so $a_q^\ast\sim\ln(2\alpha)/(2\alpha)\to0$ and hence $m_q\to0^-$
by (2.3). $\blacksquare$

**Theorem 2.3 (existence, multiplicity, exact domain).** **[PROVED]** Fix $q\in(0,1)$ and set
$$\boxed{\ n_q^{\min}:=\Phi_q^{-1}(m_q)\in(0,e_q).\ }$$
The equation $a[2{+}q]a=n$ in $a>0$ has

| $n$ | number of solutions | where |
|---|---|---|
| $n<n_q^{\min}$ | **none** | — |
| $n=n_q^{\min}$ | one (double) | $a=a_q^\ast$ |
| $n_q^{\min}<n<e_q$ | **two** | $\rho^-_{2+q}(n)\in(0,a_q^\ast)$ and $\rho_{2+q}(n)\in(a_q^\ast,e_q)$ |
| $n\ge e_q$ | one | $\rho_{2+q}(n)\in[e_q,\infty)$ |

Accordingly the **principal self-root** $\rho_{2+q}$ — the branch with $a\ge a_q^\ast$ — has exact
domain $[n_q^{\min},\infty)$ and is a real-analytic (on the open part) strictly increasing
bijection $[n_q^{\min},\infty)\to[a_q^\ast,\infty)$ with
$$\rho_{2+q}'(n)=\frac{\Phi_q'(n)}{S_q'\bigl(\rho_{2+q}(n)\bigr)}>0\qquad(n>n_q^{\min}).$$
The **secondary branch** $\rho^-_{2+q}$ is a strictly *decreasing* bijection
$(n_q^{\min},e_q)\to(0,a_q^\ast)$, which extends continuously to $[n_q^{\min},e_q)$ with
$\rho^-_{2+q}(n_q^{\min})=a_q^\ast$ (##8).

*Proof.* By (2.1) the solutions of $a[2{+}q]a=n$ are exactly the solutions of
$S_q(a)=\Phi_q(n)$, and $\Phi_q(n)$ runs over all of $\mathbb R$ as $n$ runs over $(0,\infty)$.
Prop. 2.2(3) describes $S_q$ as a strictly decreasing bijection $(0,a_q^\ast]\to[m_q,0)$
followed by a strictly increasing bijection $[a_q^\ast,\infty)\to[m_q,\infty)$; the value $0$ is
attained only at $a=e_q$ and is *not* attained on $(0,a_q^\ast)$ (it is the missing endpoint of
$[m_q,0)$). Counting preimages of $c=\Phi_q(n)$ under these two monotone pieces, and translating
$c<m_q$, $c=m_q$, $m_q<c<0$, $c\ge0$ into $n<n_q^{\min}$, $n=n_q^{\min}$,
$n_q^{\min}<n<e_q$, $n\ge e_q$ (legitimate since $\Phi_q$ is an increasing bijection and
$\Phi_q(e_q)=0$), gives the table; the double root at $c=m_q$ is double because $S_q'(a_q^\ast)=0$
and $S_q''(a_q^\ast)>0$. The derivative formula is the inverse-function theorem applied to
$S_q\circ\rho_{2+q}=\Phi_q$, legitimate since $S_q'>0$ on $(a_q^\ast,\infty)$ and $<0$ on
$(0,a_q^\ast)$. $\blacksquare$

**Corollary 2.4 (the domain shrinks with $q$).** **[PROVED]** $q\mapsto n_q^{\min}$ is
real-analytic and **strictly increasing** on $(0,1)$, with
$$\frac{d\,n_q^{\min}}{dq}=\frac{(1+\alpha)\bigl(n_q^{\min}-(a_q^\ast)^2\bigr)}{\Phi_q'(n_q^{\min})}>0,
\qquad n_q^{\min}\xrightarrow[q\to0^+]{}0,\qquad n_q^{\min}\xrightarrow[q\to1^-]{}e^{-1/e}=0.6922\ldots$$
In particular: *for each fixed $n>0$ the self-root $\rho_{2+q}(n)$ exists for all $q\in(0,1)$ iff
$n\ge e^{-1/e}$*, and for $n<e^{-1/e}$ it exists exactly for $q$ below the unique threshold
$q_\ast(n)$ solving $n_q^{\min}=n$.

*Proof.* Write $N:=n_q^{\min}$, $A:=a_q^\ast$. $N$ is the unique zero of
$\Psi(q,N):=\Phi_q(N)-S_q(A(q))$, and $\partial_N\Psi=\Phi_q'(N)>0$, so the analytic implicit
function theorem gives analyticity and $dN/dq=-\partial_q\Psi/\Phi_q'(N)$. Because
$\partial_aS_q(A)=0$, the envelope theorem gives $\frac d{dq}S_q(A(q))=(\partial_qS_q)(A)
=A(\ln A-A)$, while $\partial_q\Phi_q(N)=\ln N-N$; hence
$-\partial_q\Psi=A(\ln A-A)-(\ln N-N)$. Now substitute the two defining identities. From (2.2),
$\ln A=-1-2\alpha A$, so $A(\ln A-A)=-A\bigl(1+(1+2\alpha)A\bigr)$. From
$\Phi_q(N)=m_q=-(1-q)A^2-qA$, dividing by $q$: $\ln N=-\alpha A^2-A-\alpha N$, so
$\ln N-N=-\alpha A^2-A-(1+\alpha)N$. Subtracting,
$$-\partial_q\Psi=-A-(1+2\alpha)A^2+\alpha A^2+A+(1+\alpha)N=(1+\alpha)\bigl(N-A^2\bigr),$$
which is the stated formula. Positivity: $N>A^2$ iff $\Phi_q(A^2)<\Phi_q(N)=m_q$, and using
$q\ln A=-q-2(1-q)A$ twice,
$$\Phi_q(A^2)-m_q=(1-q)A^2+2q\ln A+(1-q)A^2+qA=2(1-q)A^2-A(4-5q)-2q .$$
Since $0<A<1/e$ (Prop. 2.2(3)), $2(1-q)A^2<2A^2<\tfrac2eA$, so it suffices that
$A\bigl(\tfrac2e-4+5q\bigr)\le2q$: for $q\le\frac{4-2/e}5=0.6528\ldots$ the left side is $\le0$,
and otherwise $A<1/e$ gives $A(5q-4+\tfrac2e)<\tfrac1e(1+\tfrac2e)=0.6386\ldots<2q$. The limits
follow from Prop. 2.2(4): $0<n_q^{\min}<e_q=W(\alpha)/\alpha\to0$ as $q\to0^+$, and
$\Phi_q^{-1}(s)\to e^{s}$ as $q\to1^-$ with $s=m_q\to-1/e$. Strict monotonicity plus the limits
give the threshold statement. $\blacksquare$

**Remark 2.5 (the classical endpoints, recovered).** At $q=1$ this is exactly the classical
statement that $a^a=n$ is solvable iff $n\ge e^{-1/e}$, with a double root at $a=1/e$ and two
roots for $e^{-1/e}<n<1$; at $q=0$ the fold degenerates ($n_0^{\min}=0$) and $a^2=n$ is uniquely
solvable on all of $(0,\infty)$. **Cor. 2.4 says the fold turns on continuously and monotonically
as soon as $q>0$** — the second strip is *never* uniformly invertible except in the limit.

### 2.6 Is the second-strip self-root a Lambert-type function? An honest verdict

**The equation.** By (2.1) the self-root on strip 2 is the solution of
$$\boxed{\ (1-q)a^2+q\,a\ln a=\Phi_q(n)=(1-q)n+q\ln n\ }\tag{2.4}$$
which interpolates $a^2=n$ ($q=0$) and $a\ln a=\ln n$, i.e. $a^a=n$ ($q=1$). Both endpoints are
Lambert-solvable — trivially at $q=0$, and at $q=1$ by $a=e^{W(\ln n)}=\ln n/W(\ln n)$.

**Proposition 2.6.1 (exact reduction).** **[PROVED]** Put $u:=\alpha a$ and
$\lambda:=\dfrac{\alpha}{q}\Phi_q(n)=\dfrac{(1-q)\Phi_q(n)}{q^2}$. Then (2.4) is *equivalent* to
$$\boxed{\ u\,e^{\,u-\lambda/u}=\alpha\ }\qquad\Bigl(\text{equivalently } u\,e^u=\alpha\,e^{\lambda/u},
\ \text{ i.e. } u=W\bigl(\alpha e^{\lambda/u}\bigr)\Bigr).\tag{2.5}$$

*Proof.* Dividing (2.4) by $qa>0$ gives $\alpha a+\ln a=\Phi_q(n)/(qa)$. Add $\ln\alpha$:
$u+\ln u=\ln\alpha+\alpha\Phi_q(n)/(qu)=\ln\alpha+\lambda/u$. Exponentiate. Every step is
reversible on $a>0$. $\blacksquare$

**The verdict.** **[CITED]** + **[OPEN]**. Two named generalizations of $W$ are on the table.

1. **The $r$-Lambert function $W_r$** of Mező–Baricz, *On the generalization of the Lambert $W$
   function*, Trans. Amer. Math. Soc. **369** (2017) 7917–7934, doi:10.1090/tran/6911: the
   inverse of $x\mapsto x e^x+rx$, i.e. the solver of $xe^x+rx=t$. **[CITED]** (volume, year
   and page range confirmed against the AMS DOI record.)
2. **The generalized Lambert function** $W(t_1,\dots,t_n;s_1,\dots,s_m;a)$ of Mező–Keady and
   Scott–Mann–Martinez, the solver of
   $e^x\prod_i(x-t_i)\big/\prod_j(x-s_j)=a$ — a *rational* multiplier of $e^x$; see Mező–Keady,
   *Some physical applications of generalized Lambert functions*, Eur. J. Phys. **37** (2016)
   065802, doi:10.1088/0143-0807/37/6/065802 (arXiv:1505.01555) — **[CITED]**, title, authors,
   journal, volume and arXiv id confirmed at the DOI record — and Scott–Mann–Martinez (2006),
   for which no journal record is supplied here and none was checked **[CITED-unverified]**.
3. A third, unrelated deformation exists — the **Lambert–Tsallis** $W_q$, solving
   $W_q\exp_q(W_q)=z$ with the Tsallis $q$-exponential $\exp_q(z)=[1+(1-q)z]^{1/(1-q)}$ (da
   Silva et al., *Physica A* **525** (2019) 164–170). It deforms the *exponential*; (2.5)
   deforms the *exponent*. **[CITED-unverified]**

**What can be said with certainty.** **[PROVED]** *Equation* (2.5) is **not an instance of the
defining equations of families (1) or (2)** — provided $\lambda\ne0$. In both of those families
the multiplier of $e^x$ is a polynomial or rational function of $x$, whereas (2.5) multiplies
$e^u$ by $e^{-\lambda/u}$, which for $\lambda\ne0$ has an **essential singularity at $u=0$**; a
rational function has at worst a pole there, no member of family (2) has an essential singularity
at a finite point, and family (1) is a polynomial perturbation. That is settled by inspection.

**The one fibre where it is $W$-expressible (##4).** **[PROVED]** $\lambda=\frac{(1-q)}{q^2}\Phi_q(n)$
vanishes **exactly at $n=e_q$**, and there (2.5) degenerates to the plain Lambert equation
$u\,e^u=\alpha$, with root $u=W(\alpha)$, i.e. $a=W(\alpha)/\alpha=e_q$. So
$\rho_{2+q}(e_q)=e_q$ is $W$-expressible — as it must be, $e_q$ being the neutral element
($S_q(e_q)=e_q\Phi_q(e_q)=0=\Phi_q(e_q)$). One fibre does not make the *function*
$W$-expressible, but the essential-singularity argument above is valid only off it.

**Scope of that claim (##5).** What is settled negatively is a statement about **the equation**,
not about **the function**: a function can satisfy several inequivalent equations, and nothing
here rules out a change of variable carrying $\rho_{2+q}$ into one of those families. The
function-level claim is left to the **[OPEN]** paragraph below, which is where it belongs.

**What cannot.** We do **not** claim that no closed form exists. "Expressible in Lambert-type
special functions" is not a closed, well-defined class, and a differential-Galois / Liouvillian
non-expressibility theorem for (2.5) is not attempted here. The honest statement is:

> **[OPEN]** For $q\in(0,1)$ the self-root $\rho_{2+q}$ is a genuinely two-parameter
> transcendental function, reducing to $W$ at $q\in\{0,1\}$ and, for each fixed $q$, on the
> single fibre $n=e_q$; *equation* (2.5) is not an instance of the $r$-Lambert or
> rational-multiplier generalized-$W$ defining equations (proved above), and we know of no named
> special function that solves it. Whether one exists — and whether some change of variable
> carries $\rho_{2+q}$ into one of those families after all, and whether $\rho_{2+q}$ is
> Liouvillian over $\mathbb{C}(n,q)$ with $W$ adjoined — are open.

**Remark 2.6.2 (a working series, not a closed form).** **[PROVED]** For $n$ in a neighbourhood
of $4$, $q\mapsto\rho_{2+q}(n)$ and $n\mapsto\rho_{2+q}(n)$ are real-analytic (Thm. 2.3, Thm.
3.2) and can be expanded around the fixed point $(a,n)=(2,4)$: with $n=4+\epsilon$,
$$\rho_{2+q}(4+\epsilon)=2+\frac{\Phi_q'(4)}{S_q'(2)}\,\epsilon+O(\epsilon^2)
=2+\frac{(1-q)+q/4}{4(1-q)+q\ln2+q}\,\epsilon+O(\epsilon^2),$$
whose $q\to0^+$ limit is $2+\tfrac14\epsilon$ (the derivative of $\sqrt n$ at $4$) and whose
$q\to1^-$ limit is $2+\dfrac{\epsilon}{4(1+\ln2)}$ (the derivative of $e^{W(\ln n)}$ at $4$).
This is an expansion, not a closed form.

---

## 3. Regularity and monotonicity in $q$

The template is Prop. 1.6 of `deformed_factorial.md`: apply the analytic implicit function theorem
to the *defining identity*, then **substitute that identity back into the numerator before doing
any sign analysis**. In both strips the numerator collapses from a non-sign-definite expression
to a multiple of a difference of two barriers.

**Theorem 3.1 (strip 1).** **[PROVED]** Fix $n>0$ and put $a(q):=\rho_{1+q}(n)$.

**(1)** $q\mapsto a(q)$ is real-analytic on $(0,1)$ and
$$\boxed{\ \frac{d}{dq}\rho_{1+q}(n)=\frac{2a-n}{2q\,\Phi_q'(a)}
=\frac{\ln\bigl(n/a^2\bigr)}{2(1-q)\,\Phi_q'(a)},\qquad \Phi_q'(a)=(1-q)+\frac qa>0 .\ }\tag{3.1}$$

**(2)** $\operatorname{sign}\frac{d}{dq}\rho_{1+q}(n)=\operatorname{sign}(4-n)$, the same for all
$q\in(0,1)$. So $q\mapsto\rho_{1+q}(n)$ is strictly increasing for $n<4$, strictly decreasing for
$n>4$, and **constant $\equiv2$ for $n=4$**.

**(3)** Its range is $\bigl(\tfrac n2,\sqrt n\bigr)$ for $n<4$ and $\bigl(\sqrt n,\tfrac n2\bigr)$
for $n>4$; the barriers of Prop. 1.3 are attained only in the limits $q\to0^+,1^-$. For
$n\ne4$ the single value $\rho_{1+q}(n)$ determines $q$.

*Proof.* **(1)** $\Psi(q,a):=2\Phi_q(a)-\Phi_q(n)$ is real-analytic on $(0,1)\times(0,\infty)$,
$\Psi(q,a(q))\equiv0$, and $\partial_a\Psi=2\Phi_q'(a)>0$ with $\Psi(q,\cdot)$ a bijection onto
$\mathbb R$, so $a(q)$ is its unique zero and the analytic IFT gives analyticity plus
$$\frac{da}{dq}=-\frac{\partial_q\Psi}{\partial_a\Psi}
=\frac{2(a-\ln a)-(n-\ln n)}{2\Phi_q'(a)}=:\frac{N}{2\Phi_q'(a)} .$$
Now substitute. The identity is $2(1-q)a+2q\ln a=(1-q)n+q\ln n$, i.e.
$$(1-q)(2a-n)=q(\ln n-2\ln a).\tag{3.2}$$
Writing $N=(2a-n)-(2\ln a-\ln n)$ and eliminating the logarithmic part by (3.2),
$N=(2a-n)+\frac{1-q}q(2a-n)=\frac{2a-n}q$; eliminating the linear part instead,
$N=\frac q{1-q}(\ln n-2\ln a)+(\ln n-2\ln a)=\frac{\ln n-2\ln a}{1-q}$. These give the two forms
of (3.1); (3.2) also shows the two numerators always have the same sign.

**(2)** By Prop. 1.3, $n>4\Rightarrow a<n/2\Rightarrow2a-n<0$; $n<4\Rightarrow a>n/2\Rightarrow2a-n>0$;
$n=4\Rightarrow a=2\Rightarrow2a-n=0$. Since $q,1-q,\Phi_q'(a)>0$, (3.1) transfers the sign. A
derivative of one sign at every point of $(0,1)$ gives strict monotonicity there.

**(3)** A continuous strictly monotone function on $(0,1)$ is a bijection onto the open interval
between its endpoint limits, computed in Thm. 1.1(4). $\blacksquare$

**The one delicate point (as in Prop. 1.6).** $N=2(a-\ln a)-(n-\ln n)$ is *not* sign-definite in
a free variable $a$: $a\mapsto a-\ln a$ is strictly convex with a minimum at $a=1$. Its sign is
forced only because the defining identity pins $a$ — and once (3.2) is used the numerator is
literally $(2a-n)/q$. Nothing else is imported: no asymptotics, no Lambert estimates.

**Theorem 3.2 (strip 2, principal branch).** **[PROVED]** Fix $n>0$ and let
$Q(n):=\{q\in(0,1):n>n_q^{\min}\}$, an interval $(0,1)$ if $n\ge e^{-1/e}$ and $(0,q_\ast(n))$
otherwise (Cor. 2.4; note $n_q^{\min}<e^{-1/e}$ strictly for every $q<1$). Put $a(q):=\rho_{2+q}(n)$ for $q\in Q(n)$.

**(1)** $q\mapsto a(q)$ is real-analytic on $Q(n)$ and
$$\boxed{\ \frac{d}{dq}\rho_{2+q}(n)=\frac{a^2-n}{q\,S_q'(a)}=\frac{\ln n-a\ln a}{(1-q)\,S_q'(a)},
\qquad S_q'(a)=2(1-q)a+q\ln a+q>0 .\ }\tag{3.3}$$

**(2)** With $a_1(n)$ the principal solution of $a\ln a=\ln n$ (i.e. $a^a=n$, $a\ge1/e$;
$a_1(n)=e^{W(\ln n)}$, defined for $n\ge e^{-1/e}$), $\operatorname{sign}\frac{d}{dq}\rho_{2+q}(n)
=\operatorname{sign}\bigl(\ln n\cdot(2-\sqrt n)\bigr)$ for every $q\in Q(n)$; explicitly

| $n$ | $q\mapsto\rho_{2+q}(n)$ | sandwich |
|---|---|---|
| $n>4$ | strictly **decreasing** | $a_1(n)<\rho_{2+q}(n)<\sqrt n$ |
| $1<n<4$ | strictly **increasing** | $\sqrt n<\rho_{2+q}(n)<a_1(n)$ |
| $n=1$ | **constant $\equiv1$** | $\sqrt1=a_1(1)=1$ |
| $n=4$ | **constant $\equiv2$** | $\sqrt4=a_1(4)=2$ |
| $e^{-1/e}\le n<1$ | strictly **decreasing** | $a_1(n)<\rho_{2+q}(n)<\sqrt n$ |
| $0<n<e^{-1/e}$ | strictly **decreasing** on $(0,q_\ast(n))$ | $a^\ast_{q_\ast(n)}<\rho_{2+q}(n)<\sqrt n$ |

**(3)** The range of $q\mapsto\rho_{2+q}(n)$ is exactly the open interval named in the sandwich
column, and for $n\notin\{1,4\}$ the value determines $q$. At $q=q_\ast(n)$ (the fold) the IFT
fails — $S_q'(a)=0$ there — and $\frac{d}{dq}\rho_{2+q}(n)\to-\infty$.

*Proof.* **(1)** $\Psi(q,a):=S_q(a)-\Phi_q(n)$ is real-analytic, $\partial_a\Psi=S_q'(a)>0$ on the
principal branch $a>a_q^\ast$ (Prop. 2.2(3)), and $\Psi(q,\cdot)$ is a strictly increasing
bijection $(a_q^\ast,\infty)\to(m_q-\Phi_q(n),\infty)$ with $a(q)$ its unique zero (Thm. 2.3);
the analytic IFT applies and
$$\frac{da}{dq}=-\frac{\partial_q\Psi}{\partial_a\Psi}=\frac{a^2-a\ln a-n+\ln n}{S_q'(a)}=:\frac{N}{S_q'(a)} .$$
The defining identity is $(1-q)a^2+qa\ln a=(1-q)n+q\ln n$, i.e.
$$(1-q)(a^2-n)=q(\ln n-a\ln a).\tag{3.4}$$
$N=(a^2-n)+(\ln n-a\ln a)$; eliminating the logarithmic part by (3.4) gives
$N=(a^2-n)\bigl(1+\tfrac{1-q}q\bigr)=(a^2-n)/q$, eliminating the linear part gives
$N=(\ln n-a\ln a)/(1-q)$. Hence (3.3), and (3.4) shows the two numerators agree in sign.

**(2)** Evaluate $\Psi$ at the two candidate barriers:
$$\Psi(q,\sqrt n)=(1-q)n+q\sqrt n\cdot\tfrac12\ln n-(1-q)n-q\ln n=\frac q2\,\ln n\,(\sqrt n-2),$$
$$\Psi(q,a_1)=(1-q)a_1^2+q\,a_1\ln a_1-(1-q)n-q\ln n=(1-q)\bigl(a_1^2-n\bigr),$$
the second because $a_1\ln a_1=\ln n$ exactly. Since $\Psi(q,\cdot)$ is strictly increasing on the
principal branch with unique zero $a$, $\Psi(q,b)>0\Rightarrow a<b$ and $\Psi(q,b)<0\Rightarrow a>b$
(for $b>a_q^\ast$). Both barriers do exceed $a_q^\ast$ wherever defined: $a_1\ge1/e>a_q^\ast$ by
Prop. 2.2(3), and $\sqrt n\ge\sqrt{n_q^{\min}}>a_q^\ast$ by the inequality
$n_q^{\min}>(a_q^\ast)^2$ established inside the proof of Cor. 2.4 — this is exactly what makes
the $\sqrt n$ barrier usable down to the fold, including for $n<e^{-1/e}$. Moreover, on $t\ge1/e$ the map
$t\mapsto t\ln t$ is strictly increasing, so for $n\ge e^{-1/e}$
$$\sqrt n>a_1\iff\sqrt n\ln\sqrt n>a_1\ln a_1=\ln n\iff\ln n\,(\sqrt n-2)>0,$$
i.e. the two barrier tests are *equivalent*, and the sandwiches of the table follow, together with
$\operatorname{sign}(a^2-n)=\operatorname{sign}(a-\sqrt n)=-\operatorname{sign}\bigl(\ln n(\sqrt
n-2)\bigr)$; (3.3) transfers this to $da/dq$. For $n<e^{-1/e}$ only the $\sqrt n$ barrier exists;
$\ln n<0$ and $\sqrt n<2$ give $\Psi(q,\sqrt n)>0$, so $a<\sqrt n$ and $da/dq<0$. At $n=4$ and
$n=1$ both barriers vanish simultaneously and $a\equiv2$ resp. $a\equiv1$ (direct check:
$S_q(2)=2\Phi_q(2)=\Phi_q(4)$ and $S_q(1)=\Phi_q(1)$).

**(3)** Monotone + continuous on an interval; the endpoint limits are $\sqrt n$ as $q\to0^+$ and
$a_1(n)$ as $q\to1^-$ (Thm. 2.3 with $\Phi_q\to\mathrm{id}$, resp. $\Phi_q/q\to\ln$), or
$a^\ast_{q_\ast(n)}$ at the fold. The blow-up is $S_q'(a)\to S_{q_\ast}'(a^\ast_{q_\ast})=0^+$ in
(3.3) with a numerator $a^2-n<0$ bounded away from $0$. $\blacksquare$

**Remark 3.3 (the invariant fibres).** Strip 1 has the single $q$-invariant fibre $n=4$
($a\equiv2$); strip 2 has two, $n=1$ ($a\equiv1$) and $n=4$ ($a\equiv2$). The reason is
$\Phi_q$-linear: $2\Phi_q(2)=\Phi_q(4)$ and $1\cdot\Phi_q(1)=\Phi_q(1)$ hold **identically in
$q$**, and these are the only such coincidences. This is the exact analogue of the rank-invariant
set $\{1,3\}$ of $\mathfrak F_q$ (`deformed_factorial.md` Prop. 1.4).

---

## 4. Asymptotics of $\rho_{2+q}$

**Theorem 4.1 (large $n$).** **[PROVED]** Fix $q\in(0,1)$, $\kappa=q/(1-q)$, $L:=\ln n$. As
$n\to\infty$,
$$\boxed{\ \rho_{2+q}(n)=\sqrt n-\frac\kappa4\ln n+O\!\Bigl(\frac{(\ln n)^2}{\sqrt n}\Bigr).\ }\tag{4.1}$$
In particular $\rho_{2+q}(n)/\sqrt n\to1$: the second strip's self-root is a square root to leading
order for every $q<1$, with a *logarithmic* $q$-dependent correction; only at $q=1$ ($\kappa=\infty$)
does the answer change order, to $e^{W(\ln n)}$.

*Proof.* Divide (2.4) by $1-q$: with $a=\rho_{2+q}(n)$,
$$a^2+\kappa\,a\ln a=n+\kappa L.\tag{4.2}$$
By Thm. 3.2, $0<a<\sqrt n$ for $n>4$, and $t\mapsto t\ln t$ increases on $[1/e,\infty)$, so
$a\ln a\le\sqrt n\ln\sqrt n=\tfrac12\sqrt n\,L$ once $a\ge1/e$ (true for large $n$). Hence
$a^2\ge n+\kappa L-\tfrac\kappa2\sqrt n L\ge n-\tfrac\kappa2\sqrt nL$, so for $n$ large
$$a\ \ge\ \sqrt n\sqrt{1-\tfrac\kappa2L/\sqrt n}\ \ge\ \sqrt n-\tfrac\kappa2L .$$
Thus $\delta:=a-\sqrt n$ satisfies $-\tfrac\kappa2L\le\delta\le0$, i.e. $\delta=O(L)$. Now expand:
$\ln a=\tfrac L2+\ln(1+\delta/\sqrt n)=\tfrac L2+\delta/\sqrt n+O(\delta^2/n)$, so
$$a\ln a=(\sqrt n+\delta)\Bigl(\tfrac L2+\tfrac\delta{\sqrt n}+O\bigl(\tfrac{\delta^2}n\bigr)\Bigr)
=\tfrac12\sqrt n\,L+\delta\bigl(\tfrac L2+1\bigr)+O\Bigl(\tfrac{\delta^2}{\sqrt n}\Bigr),$$
and $a^2=n+2\sqrt n\,\delta+\delta^2$. Substituting into (4.2),
$$2\sqrt n\,\delta+\tfrac\kappa2\sqrt n\,L=\kappa L-\delta^2-\kappa\delta\bigl(\tfrac L2+1\bigr)
+O\Bigl(\tfrac{\delta^2}{\sqrt n}\Bigr)=O(L^2),$$
using $\delta=O(L)$ on the right. Dividing by $2\sqrt n$ gives $\delta=-\tfrac\kappa4L+O(L^2/\sqrt n)$.
$\blacksquare$

**The error order is sharp.** **[NUMERICAL]** The $O$ in (4.1) is attained, not an over-estimate:
writing $\mathrm{res}_2(n):=\rho_{2+q}(n)-\bigl(\sqrt n-\tfrac\kappa4L\bigr)$, the ratio
$\mathrm{res}_2/(L^2/\sqrt n)$ stays bounded and tends to $\kappa^2/32>0$ — slowly, because
Refinement 4.1$'$ predicts it equals $\tfrac{\kappa^2}{32}+\tfrac\kappa2(1+\tfrac\kappa4)/L$.
Reproduced here at $70$ digits: at $q=0.3$ ($\kappa^2/32=0.00573980$) the ratio is $0.01217943$
at $n=10^{16}$ and $0.00941959$ at $n=10^{28}$, against the predicted $0.01217943$ resp.
$0.00941959$; at $q=0.6$ ($\kappa^2/32=0.0703125$), $0.098304$ at $n=10^{16}$. The convergence to
$\kappa^2/32$ is $O(1/\ln n)$, which is why it is invisible at moderate $n$.

**Refinement 4.1$'$.** **[NUMERICAL]** Iterating the same substitution one step (now with
$\delta=-\tfrac\kappa4L+O(L^2/\sqrt n)$ on the right) gives
$$\rho_{2+q}(n)=\sqrt n-\frac\kappa4L+\frac1{\sqrt n}\Bigl[\frac{\kappa^2}{32}L^2+\frac\kappa2\Bigl(1+\frac\kappa4\Bigr)L\Bigr]
+O\Bigl(\frac{(\ln n)^3}n\Bigr),$$
verified at $30$–$60$ digits for $q\in\{0.3,0.6\}$ and $n\in\{10^6,10^{10},10^{16},10^{24}\}$
(test group 6): the residual after the three displayed terms falls like $n^{-1}$ up to
logarithms, e.g. $-3.6\cdot10^{-22}$ at $q=0.6$, $n=10^{24}$. The whole statement is labelled
**[NUMERICAL]** because only the two-term (4.1) is proved above — the label is deliberately
conservative: the derivation is the *same* substitution iterated once more, and referee round 1
confirmed the coefficients independently to $6$ significant digits at $n=10^{16}$, so an upgrade
to **[PROVED]** costs two extra lines of bookkeeping (the $\varepsilon^2$ and the
$O(\delta^2/\sqrt n)$ terms). We leave it as is rather than assert an error order we have not
written out.

**Theorem 4.2 (small $n$ — and why the requested regime is empty).** **[PROVED]** Fix
$q\in(0,1)$.

**(0)** *There is no $n\to0^+$ asymptotic.* By Thm. 2.3 the domain of $\rho_{2+q}$ is
$[n_q^{\min},\infty)$ with $n_q^{\min}>0$; the equation $a[2{+}q]a=n$ has **no** positive solution
at all for $n<n_q^{\min}$. This is not a defect of the branch chosen: it is the fold. The two
honest substitutes are (1) and (2).

**(1) The fold (square-root branch point).** As $n\downarrow n_q^{\min}$,
$$\rho^{\pm}_{2+q}(n)=a_q^\ast\pm\sqrt{\frac{2\,\Phi_q'(n_q^{\min})}{S_q''(a_q^\ast)}}\;
\sqrt{\,n-n_q^{\min}\,}\;\bigl(1+O\bigl(\sqrt{n-n_q^{\min}}\bigr)\bigr),
\qquad S_q''(a_q^\ast)=2(1-q)+\frac q{a_q^\ast},$$
the $+$ sign for the principal branch and the $-$ sign for the secondary one; the two branches
merge at $a_q^\ast$ with infinite slope.

**(2) The genuine small-root regime is the secondary branch.** As $n\uparrow e_q$ (so that
$z:=\Phi_q(n)/q\uparrow0^-$),
$$\rho^-_{2+q}(n)=e^{W_{-1}(z)}\bigl(1+O(z)\bigr)=\frac z{W_{-1}(z)}\bigl(1+O(z)\bigr)\longrightarrow0^+,$$
with $W_{-1}$ the lower real branch of $W$; equivalently $\rho^-_{2+q}(n)\sim
\dfrac{\Phi_q(n)/q}{\ln\bigl(-\Phi_q(n)/q\bigr)}$ up to $\ln\ln$ corrections.

**(3) The classical limit is a double limit.** For fixed $n>0$ the classical
$\rho_2(n)=\sqrt n$ is recovered as $q\to0^+$ (Thm. 3.2), and $n_q^{\min}\to0$ then (Cor. 2.4);
the two limits $n\to0^+$ and $q\to0^+$ do **not** commute.

*Proof.* **(0)** is Thm. 2.3. **(1)** Write $c=\Phi_q(n)$, $c_0=m_q=\Phi_q(n_q^{\min})$. Taylor
with $S_q'(a_q^\ast)=0$: $S_q(a)-m_q=\tfrac12S_q''(a_q^\ast)(a-a_q^\ast)^2+O(|a-a_q^\ast|^3)$, and
$c-c_0=\Phi_q'(n_q^{\min})(n-n_q^{\min})+O((n-n_q^{\min})^2)$. Equating and solving the quadratic
gives the two signed roots. **(2)** On the secondary branch $a\to0^+$, and
$S_q(a)=q\,a\ln a\,(1+\tfrac{(1-q)a}{q\ln a})=q\,a\ln a\,(1+O(a/\ln a))$; so $a\ln a=z(1+O(a))$
with $z=c/q\to0^-$. Setting $a=e^w$ ($w\to-\infty$) turns this into $we^w=z(1+O(a))$, whose
solution on the branch $w\le-1$ is $w=W_{-1}\bigl(z(1+O(a))\bigr)$, and $e^{W_{-1}(z)}=z/W_{-1}(z)$
by $W_{-1}(z)e^{W_{-1}(z)}=z$. **(3)** is Thm. 3.2 plus Cor. 2.4. $\blacksquare$

*(All three are checked at 30–60 digits in test group 7; the ratio in (1) reaches $1$ to at least $8$
significant digits at $n-n_q^{\min}=10^{-18}$, and in (2) to full precision at
$e_q-n=10^{-10}$. Referee round 1 reproduced both independently at $40$–$60$ digits.)*

---

## 5. The universal self-root theorem

**Definition 5.0.** For a strip $S\in\{1,2\}$ let $\mathcal L_S:=\{(a,n)\in(0,\infty)^2:\ a[r]a=n
\text{ for every rank }r\text{ of strip }S\}$ (endpoints $q=0,1$ included as limits).

**Theorem 5.1 (2 is the unique universal self-root, and its $n$ is 4).** **[PROVED]** For
$a,n\in(0,\infty)$,
$$\boxed{\ \bigl(a[r]a=n\ \text{ for every } r\in[1,3]\bigr)\iff(a,n)=(2,4).\ }$$
Moreover $\mathcal L_1=\{(2,4)\}$, $\mathcal L_2=\{(1,1),(2,4)\}$, and
$\mathcal L_1\cap\mathcal L_2=\{(2,4)\}$ — the theorem is the statement that this intersection is
a single point, and the point is the diagonal one.

*Proof.* **($\Leftarrow$).** The whole content is the identity, valid for every $q\in[0,1]$,
$$2\,\Phi_q(2)=2\bigl[2(1-q)+q\ln2\bigr]=4(1-q)+q\ln4=\Phi_q(4).\tag{5.1}$$
Applying $\Phi_q^{-1}$: $A_q(2,2)=\Phi_q^{-1}\bigl(2\Phi_q(2)\bigr)=4$ and
$M_q(2,2)=\Phi_q^{-1}\bigl(2\Phi_q(2)\bigr)=4$ — *the same computation twice*, because
$A_q(a,a)=M_q(a,2)$ by (0.1). Hence $2[r]2=4$ for every $r\in[1,3]$; the three integer ranks
$2+2=2\cdot2=2^2=4$ are the special cases $q\in\{0,1\}$.

**($\Rightarrow$).** Two ranks already suffice, and no deformation is needed: $r=1$ gives
$a+a=n$ and $r=2$ gives $a\cdot a=n$, so $2a=a^2$ with $a>0$, whence $a=2$ and $n=4$.

**The sets.** $(a,n)\in\mathcal L_1$ forces $\rho_{1+q}(n)=a$ for all $q$ — note
$\rho_{1+q}$ is the *only* solution (Thm. 1.1), so no branch question arises — i.e. $q\mapsto
\rho_{1+q}(n)$ is constant, which by Thm. 3.1(2) happens iff $n=4$, and then $a=2$.

For $\mathcal L_2$ one must be careful (##3): Def. 5.0 admits *any* positive solution, while
Thm. 3.2 describes only the **principal** branch $a\ge a_q^\ast$, so "constant in $q$" cannot be
fed straight into Thm. 3.2(2). Two independent one-line repairs are available, and we take the
first.

* *Endpoints only.* $(a,n)\in\mathcal L_2$ contains the ranks $r=2$ and $r=3$, giving $a^2=n$
  and $a^a=n$; hence $a\ln a=2\ln a$, i.e. $\ln a\,(a-2)=0$, i.e. $a\in\{1,2\}$ and
  $n=a^2\in\{1,4\}$. Both do lie in $\mathcal L_2$, by (5.1) and by $S_q(1)=\Phi_q(1)$. No
  branch analysis is used at all.
* *Or stay interior.* $n=a^2$ together with $n_q^{\min}>(a_q^\ast)^2$ (proved inside Cor. 2.4)
  shows $a<a_q^\ast\Rightarrow n<n_q^{\min}\Rightarrow$ no solution; so $a\ge a_q^\ast$
  automatically and Thm. 3.2(2) *does* apply, giving $n\in\{1,4\}$ as before.

Intersecting removes $(1,1)$, since $1+1=2\ne1$. $\blacksquare$

**Remark 5.2 (the hypothesis is enormously overdetermined — and that is the point).** The
implication ($\Rightarrow$) uses only $r\in\{1,2\}$; ($\Leftarrow$) needs the full continuum, and
gets it from the single linear identity (5.1). So the theorem is *not* "a hard uniqueness result";
it is the observation that the rigidity of the diagonal ($\mathcal L_1$ a point already) coexists
with the *robustness* of $(2,4)$ under the entire deformation. The interesting half is
($\Leftarrow$), and its content is that $\Phi_q$-linearity of $\{2,4\}$ is $q$-free.

**Corollary 5.3 (already formalized).** **[CITED]** The sufficiency half is machine-checked:
`lean/STATUS.md` records `Hyperops.A_two_two : A q 2 2 = 4` and `Hyperops.M_two_two : M q 2 2 = 4`
for $q\in(0,1)$ in `Hyperops/ConstructionA.lean`, with `#print axioms` showing only
`propext, Classical.choice, Quot.sound` — no `sorry`.

**Theorem 5.4 (the third strip, and why it is *not* a numerical statement).** **[PROVED]** Let
$q\in(0,1)$ and let $T_q(a,\cdot)$ be **any** function satisfying the strip-3 defining data
$$T_q(a,1)=a,\qquad T_q(a,h+1)=M_q\bigl(a,T_q(a,h)\bigr).$$
Then $T_q(2,2)=M_q(2,2)=4$. Consequently $2[r]2=4$ for every $r\in[1,4]$, and Thm. 5.1 holds
verbatim with $[1,3]$ replaced by $[1,4]$.

*Proof.* $T_q(2,2)=T_q(2,1+1)=M_q\bigl(2,T_q(2,1)\bigr)=M_q(2,2)=4$ by (5.1). No interpolation,
no Koenigs linearization, no uniqueness of the height-interpolation is used: $h=2$ is one integer
step from $h=1$. The extension of Thm. 5.1 is immediate, since ($\Rightarrow$) already only used
$r\in\{1,2\}$. $\blacksquare$

**Remark 5.5 (honest caveat about the numerics).** The Koenigs harness of
`tests/test_third_strip.py` linearizes $f_{q,a}=M_q(a,\cdot)$ at its **attracting** fixed point,
which exists only for $a<a_+(q)$; numerically $a_+(0.2)=1.0741$, $a_+(0.5)=1.1921$,
$a_+(0.8)=1.3302$, so **$a=2$ lies far outside the attracting regime** and the Koenigs series
diverges there (it returns magnitudes $\sim10^{33708}$ at $q=0.2$). Reporting "$T_q(2,2)=4$
verified by the Koenigs harness" would be false. What the tests do instead (group 9) is: (i)
verify $T_q(2,2)=4$ to $10^{-30}$ through the *recursion* $M_q(2,M_q(2,1))$ and through the
independent `T_lin` interpolation; (ii) verify, for $a$ inside $(1,a_+(q))$ where Koenigs is
valid, that $T_q(a,1)=a$ and $T_q(a,2)=M_q(a,a)$ to $10^{-25}$ relative, i.e. that the harness reproduces
the recursion that Thm. 5.4 uses; and (iii) tabulate the genuine strip-3 self-root
$T_q(a,a)$ there. The identity $2[r]2=4$ is **[PROVED]**, not **[NUMERICAL]**.

---

## 6. Root $=$ the next rank at scalar $\tfrac12$, and the two partial inverses of $M_q$

**Proposition 6.1 (the deformed power law).** **[PROVED]** For $a>0$ and $b,c\in\mathbb R$,
$$M_q\bigl(M_q(a,b),c\bigr)=M_q(a,bc),\qquad M_q(a,1)=a,\qquad A_q(a,a)=M_q(a,2).$$
*Proof.* $M_q(M_q(a,b),c)=\Phi_q^{-1}\bigl(c\,\Phi_q(M_q(a,b))\bigr)=\Phi_q^{-1}\bigl(cb\,\Phi_q(a)\bigr)$;
the other two are $b=1$ and $\Phi_q(a)+\Phi_q(a)=2\Phi_q(a)$. $\blacksquare$

(Note this is an *exact* law of exponents even though $M_q$ is not associative as a binary
operation — `deformed_factorial.md` Prop. 7.2. Associativity would be $M_q(a,M_q(b,c))$; the law
above is the other bracketing, which is exactly the one $\Phi_q$ linearizes.)

**Proposition 6.2 (the two partial inverses).** **[PROVED]** Let $y=M_q(a,b)$.

**(1) Second slot ("deformed logarithm"):** if $\Phi_q(a)\ne0$, i.e. $a\ne e_q$, then
$b=\dfrac{\Phi_q(y)}{\Phi_q(a)}$ — *not* of the form $M_q(\cdot,\cdot)$.

**(2) First slot ("deformed root"):** if $b\ne0$ then $a=\Phi_q^{-1}\bigl(\Phi_q(y)/b\bigr)
=M_q\bigl(y,\tfrac1b\bigr)$ — the operation inverts itself in its first slot, by Prop. 6.1.

*Proof.* Immediate from $\Phi_q(y)=b\Phi_q(a)$ and Lemma 0.1. $\blacksquare$

**Corollary 6.3 (root $=$ fractional "power", one rank down).** **[PROVED]**
$$\rho_{1+q}(n)=M_q\bigl(n,\tfrac12\bigr):$$
*the self-root of the rank-$(1{+}q)$ operation is the rank-$(2{+}q)$ operation evaluated at the
scalar $\tfrac12$.* Indeed $A_q(a,a)=M_q(a,2)$ (Prop. 6.1), so inverting the diagonal of strip 1
is inverting $M_q(\cdot,2)$ in its *first* slot, which Prop. 6.2(2) does with $1/b=\tfrac12$.

The classical shadows are $\rho_1(n)=n\cdot\tfrac12$ (rank 2 at $\tfrac12$) and
$\rho_2(n)=n^{1/2}$ (rank 3 at $\tfrac12$); Cor. 6.3 says this is not a coincidence of the two
endpoints but an identity along the whole first strip.

**Proposition 6.4 (the general shape, and exactly where it breaks).** **[PROVED]** For both
strips carrying a defined next rank (##6 — there is no rank-$4$ operation in this note, so the
strip-3 instance $T_q(a,a)=\text{“}P_q(a,2)\text{”}$ has no defined right-hand side) the diagonal
is the *next* rank at the constant $2$:
$$A_q(a,a)=M_q(a,2)\quad\text{(0.1)},\qquad M_q(a,a)=T_q(a,2)\quad\text{(by }T_q(a,2)=M_q(a,T_q(a,1))\text{)},$$
the deformed form of the classical $a[r]a=a[r{+}1]2$. So in both strips the self-root is the
inverse of $x\mapsto x[r{+}1]2$ **in its first slot**. The difference is what that inverse is:

* **Strip 1.** $M_q$ satisfies the power law $M_q(M_q(a,b),c)=M_q(a,bc)$ (Prop. 6.1), so its
  first-slot inverse at $b=2$ is $M_q(\cdot,\tfrac12)$ — the *same* operation at the reciprocal
  scalar. Hence Cor. 6.3.
* **Strip 2.** $T_q$ satisfies **no** such law: $T_q(T_q(a,b),c)\ne T_q(a,bc)$ in general (already
  classically, $({}^b a)^{\!\uparrow\uparrow c}\ne{}^{bc}a$), so there is no *general* mechanism
  producing a "root $=$ fractional height" law, and nothing here identifies the first-slot
  inverse of $T_q(\cdot,2)$ with $T_q(\cdot,\tfrac12)$. What replaces it is (2.4).

**This is the structural reason strip 2 needs a new transcendental function (§2.6) and strip 1
does not.** Note also the accounting: Prop. 6.2 gives $M_q$ two partial inverses, the second-slot
one $b=\Phi_q(y)/\Phi_q(a)$ (a deformed logarithm, *not* itself an $M_q$) and the first-slot one
$a=M_q(y,1/b)$ (a deformed root, itself an $M_q$). The self-root lies on the diagonal $a=b$,
transverse to both foliations, and is reached by neither.

**Claim 6.5 ($\rho_{2+q}\ne T_q(\cdot,\tfrac12)$).** **[NUMERICAL]** (##1, ##2) *For
$q\in(0,1)$, and for the Koenigs interpolation of $T_q$ on the attracting window $n\in(1,a_+(q))$
where it is defined,* $\rho_{2+q}(n)\ne T_q(n,\tfrac12)$.

Three cautions, all of which the label reflects.

1. **It is not a corollary of Prop. 6.4.** Absence of the *general* law
   $T_q(T_q(a,b),c)=T_q(a,bc)$ does **not** imply failure of the *particular* identity
   $T_q\bigl(T_q(n,\tfrac12),2\bigr)=n$; that inference would be a non sequitur. The evidence is
   numerical (test group 10), so the claim is labelled **[NUMERICAL]**, while the power-law
   contrast of Prop. 6.4 stays **[PROVED]**.
2. **It is false at $q=0$.** There $\rho_2(n)=\sqrt n=n^{1/2}$ *is* the rank-$3$ operation at
   $\tfrac12$ — Cor. 6.3's own "classical shadows" say so. The claim is therefore asserted only
   on the open strip $q\in(0,1)$; read Cor. 6.3's "not a coincidence of the two endpoints" as
   being about strip 1 alone.
3. **$T_q(n,\tfrac12)$ is not defined without choosing a height interpolation**, and this note's
   only construction (Koenigs) exists solely for $n<a_+(q)$. So the claim is
   interpolation-dependent and locally scoped, by construction.

*(Test group 10, $q\in\{0.2,0.5,0.8\}$, $n$ inside $(1,a_+(q))$: the two disagree already in the
**second** decimal, and the gap grows with $q$ — at $q=0.8$, $n=1.2642$: $\rho_{2+q}(n)=1.184028$
versus $T_q(n,\tfrac12)=1.152956$, a gap of $0.03107$ (##7; both values recomputed here at $40$
digits, and the two must be quoted at the *same* $n$ — at the unrounded window midpoint
$n=1.26416011$ the self-root is $1.18400461$).)*

---

## 7. The third strip

**Definition 7.1.** The strip-3 self-root problem is *height $=$ base*: solve $T_q(a,a)=n$. At
$q=0$ this is $a^a=n$ (rank 3) and at $q=1$ it is ${}^a a=n$ (rank 4), so $\rho_{3+q}$
interpolates $e^{W(\ln n)}$ and the "self-tetration root".

**What is proved.** Theorem 5.4: $T_q(2,2)=4$ for every $q$ and every height-interpolation
obeying the defining recursion — an *integer-height* statement needing no analytic continuation.
This is the only strip-3 statement in this note with the label **[PROVED]**.

**What is numerical, and in which regime.** **[NUMERICAL]** The Koenigs (Schröder) linearization
of `tests/test_third_strip.py` builds $T_q(a,\cdot)$ from the attracting fixed point $L$ of
$f_{q,a}=M_q(a,\cdot)$, available only for $a<a_+(q)$; the window is narrow:

| $q$ | $e_q$ | $a_+(q)$ | $a=1{+}0.5(a_+{-}1)$ | $T_q(a,a)$ |
|---|---|---|---|---|
| $0.2$ | $0.30054$ | $1.074099$ | $1.03705$ | $1.038305136$ |
| $0.5$ | $0.56714$ | $1.192134$ | $1.09607$ | $1.103134272$ |
| $0.8$ | $0.81555$ | $1.330200$ | $1.16510$ | $1.180693897$ |

Within the window, $T_q(a,1)=a$ and $T_q(a,2)=M_q(a,a)$ hold to $10^{-25}$ relative (group 9), $a\mapsto
T_q(a,a)$ is strictly increasing, and $T_q(a,a)>a$ with the gap growing in $q$. **Outside** it —
in particular at $a=2$ — the Koenigs series diverges (Rem. 5.5), so no Koenigs-based statement
about $T_q(2,2)$ is made or needed.

**[OPEN]** Existence, uniqueness and the domain of $\rho_{3+q}$ on all of $(0,\infty)$ require a
strip-3 interpolation defined beyond $a_+(q)$ (the selection question of
`theorems/third_strip.md`); nothing here settles it. What can be said is that the *analogue of
the fold* must be at least as bad as on strip 2, since $T_q(a,2)=M_q(a,a)$ already folds.

---

## 8. Summary and open questions

| statement | content | label |
|---|---|---|
| **Thm. 1.1** | $\rho_{1+q}(n)=\Phi_q^{-1}(\tfrac12\Phi_q(n))=M_q(n,\tfrac12)=\tfrac1\alpha W(\alpha\sqrt n\,e^{\alpha n/2})$; bijection $(0,\infty)\to(0,\infty)$ | PROVED |
| **Prop. 1.3** | $\sqrt n<\rho_{1+q}(n)<n/2$ for $n>4$, reversed for $n<4$, $=2$ at $n=4$ | PROVED |
| **Cor. 1.4** | $\rho_{1+q}(n)=\tfrac n2-\tfrac\kappa2\ln n+\kappa\ln2+o(1)$; $=\sqrt n(1-\alpha\sqrt n+O(n))$ at $0^+$ | PROVED |
| **Prop. 2.2** | $S_q=a\Phi_q(a)$ strictly convex; $a_q^\ast=W(2\alpha/e)/(2\alpha)\in(0,1/e)$; $m_q=-(a_q^\ast)^2\Phi_q'(a_q^\ast)$ | PROVED |
| **Thm. 2.3** | exact domain $[n_q^{\min},\infty)$, $n_q^{\min}=\Phi_q^{-1}(m_q)$; $0/1/2$ solutions per the table | PROVED |
| **Cor. 2.4** | $dn_q^{\min}/dq=(1{+}\alpha)(n_q^{\min}-(a_q^\ast)^2)/\Phi_q'(n_q^{\min})>0$; $0\nearrow e^{-1/e}$ | PROVED |
| **Prop. 2.6.1** | (2.4) $\iff u\,e^{u-\lambda/u}=\alpha$, $u=\alpha a$, $\lambda=(1-q)\Phi_q(n)/q^2$ | PROVED |
| **§2.6 verdict** | *equation* (2.5) is not an $r$-Lambert / rational-multiplier generalized-$W$ defining equation (essential singularity at $u=0$, valid for $\lambda\ne0$) | PROVED + CITED |
| **§2.6, ##4** | $\lambda=0$ exactly at $n=e_q$; there (2.5) degenerates to $ue^u=\alpha$ and $\rho_{2+q}(e_q)=e_q$ is $W$-expressible | PROVED |
| **§2.6 verdict** | whether *any* named closed form exists | **OPEN** |
| **Thm. 3.1** | $\frac d{dq}\rho_{1+q}(n)=\frac{2a-n}{2q\Phi_q'(a)}=\frac{\ln(n/a^2)}{2(1-q)\Phi_q'(a)}$; sign $=\operatorname{sign}(4-n)$ | PROVED |
| **Thm. 3.2** | $\frac d{dq}\rho_{2+q}(n)=\frac{a^2-n}{qS_q'(a)}=\frac{\ln n-a\ln a}{(1-q)S_q'(a)}$; sandwich between $\sqrt n$ and $e^{W(\ln n)}$ | PROVED |
| **Rem. 3.3** | invariant fibres: $\{4\}$ on strip 1, $\{1,4\}$ on strip 2 | PROVED |
| **Thm. 4.1** | $\rho_{2+q}(n)=\sqrt n-\tfrac\kappa4\ln n+O((\ln n)^2/\sqrt n)$ | PROVED |
| **Ref. 4.1$'$** | next two terms $\bigl[\tfrac{\kappa^2}{32}L^2+\tfrac\kappa2(1{+}\tfrac\kappa4)L\bigr]/\sqrt n$ | NUMERICAL |
| **Thm. 4.2** | no $n\to0^+$ regime; square-root fold at $n_q^{\min}$; $\rho^-\sim e^{W_{-1}(\Phi_q(n)/q)}$ | PROVED |
| **Thm. 5.1** | $a[r]a=n\ \forall r\in[1,3]\iff(a,n)=(2,4)$; $\mathcal L_1\cap\mathcal L_2=\{(2,4)\}$ | PROVED |
| **Cor. 5.3** | sufficiency machine-checked (`A_two_two`, `M_two_two`) | CITED |
| **Thm. 5.4** | $T_q(2,2)=4$ for *every* interpolation obeying the recursion; extends Thm. 5.1 to $[1,4]$ | PROVED |
| **Cor. 6.3 / Prop. 6.4** | $\rho_{1+q}=M_q(\cdot,\tfrac12)$ because $M_q$ has the power law $M_q(M_q(a,b),c)=M_q(a,bc)$; $T_q$ has no such law | PROVED |
| **Claim 6.5** | $\rho_{2+q}(n)\ne T_q(n,\tfrac12)$, for $q\in(0,1)$ and the Koenigs $T_q$ on $(1,a_+(q))$ — *not* a corollary of Prop. 6.4, and false at $q=0$ | NUMERICAL |
| **§7** | strip-3 self-root inside the attracting window only | NUMERICAL / OPEN |

### Open questions

1. **[OPEN]** Is (2.5) solvable by a named special function? Is $\rho_{2+q}$ Liouvillian over
   $\mathbb C(n,q)$ with $W$ adjoined? A negative answer would need a differential-Galois
   argument that we have not attempted; §2.6 only rules out two specific families.
2. **[OPEN]** Joint regularity: is $(q,n)\mapsto\rho_{2+q}(n)$ real-analytic on
   $\{(q,n):n>n_q^{\min}\}$ jointly (the IFT gives it locally in each variable and, since
   $\Psi$ is jointly analytic with $\partial_a\Psi\ne0$, jointly — but the *boundary* behaviour
   at the fold curve $n=n_q^{\min}(q)$, where the two branches meet, is only described to leading
   order here). Is the fold curve the only singularity?
3. **[OPEN]** Convexity: is $n\mapsto\rho_{2+q}(n)$ concave on $[n_q^{\min},\infty)$ for every
   $q$? (Numerically yes on the principal branch away from the fold; not proved. Compare Open
   Question 2 of `deformed_factorial.md`, joint convexity in $(q,x)$.)
4. **[OPEN]** Strip 3: existence/uniqueness/domain of $\rho_{3+q}$ once a strip-3 interpolation
   is selected beyond $a_+(q)$; and whether the invariant fibre set is again $\{1,4\}$ or grows.
5. **[OPEN]** Is $\{(2,4)\}$ characterised by a *deformation-free* principle? Thm. 5.1's
   sufficiency reduces to the single identity $2\Phi_q(2)=\Phi_q(4)$, i.e. to
   $\Phi_q(4)/\Phi_q(2)\equiv2$; the analogous question for a general generator $g$ replacing
   $\Phi_q$ is: for which $g$ does $g(a^2)=a\,g(a)$ hold at some $a\ne1$? (Here $a=2$ works for
   the whole family $\Phi_q$ because it works for both $\mathrm{id}$ and $\ln$.)

---

*Numerics: `tests/test_self_root.py`, mpmath at 30 digits (60 where indicated), 12 groups.
Run: `.venv/bin/python tests/test_self_root.py`.*
