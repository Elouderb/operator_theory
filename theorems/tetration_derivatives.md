# Derivatives of tetration and pentation in the Koenigs framework

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Card:** d5b36f1a  **Date:** 2026-08-26 (revised 2026-08-27 after referee round 1)
**Referee round 1 (2026-08-27).** `theorems/tetration_derivatives_REFEREE.md`, verdict: *Part C survives —
Thm. C.2 and Def./Prop. C.4 citable as **PROVED**, every number of §C.6 reproduced on an independent 50-dps
harness; Part A survives intact; **BROKEN** was the classical-base row of the B.2.2 table together with the
two "$19$ bases" counts derived from it (B-1), which reinstated a claim `base_monotonicity_round2.md` had
itself retracted.* All must-fix items are incorporated below: **B-1** (§B.2.2 row → **[CONDITIONAL]** citing
Cor. 3.5, counts → $15$ deformed $+\,4$ conditional, and a new paragraph explaining why the "$h\ge h_\flat$"
weakening is invalid), **C-1** ($h_{\min}\le-1$ with equality iff $q=1$), **C-2** (new Lem. C.0: $f_{q,a}$ is a
bijection $\mathbb R\to X$, so its inverse is $\Phi_q/\Phi_q(a)$ on all of $X$), **C-3** (the $q=1$
justification, §C.0 preamble), **A-1** (new Thm. A.3(4)–(5): the tower-degree bound $\deg_{t_k}P_{n,m}\le m$
and the corrected $1+O(1/\ln x)$ asymptotic), plus C-4, the $\lambda_5$ digit at $(0.75,1.20)$, and the basin
clause of Thm. C.2. The **[CITED-unverified]** label on Cor. A.2.1 stands: the referee re-tested oeis.org
independently and also got HTTP 403.
**Status.** **Part A** (integer heights, base derivative): the tower recursion, the structure theorem for
$t_n^{(m)}$ and the deformed integer-height recursion (A4) are **[PROVED]** here; the Bell-polynomial closed
form for $(x^x)^{(n)}$ is **[PROVED]** here (derived, sympy-checked); its attribution to Lehmer–Comtet /
OEIS A005727 is **[CITED-unverified]** (oeis.org returned HTTP 403; Comtet not accessed). **Part B** is a
**collection** of results proved elsewhere in `theorems/` — nothing is reproved; every statement carries its
source and its original label, and the positivity status of $\partial_aT_q$ is reported exactly as it stands
(**[PROVED]** on four sub-cases, **[PROVED (computer-assisted)]** at $15$ explicit deformed bases,
**[CONDITIONAL]** at the $4$ classical bases, **[OPEN]** in general, **FALSE** for $h<0$). **Part C** (the fourth strip / pentation) is **new**: the fixed-point structure of the
height map $g_a$, the verification of the Koenigs hypotheses, the definition of $T^{(4)}_q$ and the transfer
of the selection theorem are **[PROVED]** here; the numerics table is **[NUMERICAL]**.
**Sources.** `theorems/third_strip.md` §1–§3 (Lem. 1.1, Lem. 2.1, Thm. 2.2, Prop. 2.3, Def. 2.4, Prop. 2.5,
Prop. 2.6, Thm. 3.1); `theorems/third_strip_order.md` §2 (Prop. 2.1), §3 (Thm. 3.1, Lem. 3.3), §5 (Thm. 5.1);
`theorems/base_monotonicity.md` §2–§4; `theorems/base_monotonicity_round2.md` §3; `theorems/super_root_path.md`
§2 (Props. 2.1, 2.2, 2.5, 2.6, 2.7, Thm. 2.8); `theorems/rank_velocity.md` §5 (V3$'$);
`theorems/wobble_selection.md` §1 (Lem. 1.1); `theorems/DEFINITIONS.md` §2, §5, §7.
**Numerics.** `tests/test_tetration_derivatives.py` (mpmath 30 dps + sympy), reusing and extending one level
the `Koenigs` harness of `tests/test_third_strip.py`. **Tags** as in `no_go.md` / `DEFINITIONS.md` §1.
**Provenance.** The tower recursion (A1), Faà di Bruno/Bell, Koenigs–Schröder linearization and the Julia
equation are **classical**; the Lehmer–Comtet numbers are Comtet's. *The structure theorem A.3 with its exact
$\ln x$-degree, the deformed integer-height recursion (A4), and the whole of Part C — the fixed-point analysis
of the height map, the fourth strip $T^{(4)}_q$ and the transferred selection theorem — are new in this
project.* Kneser/non-attracting bases ($a>a_+(q)$) are out of scope throughout.

---

## 0. Standing conventions

$X:=(0,\infty)$; $q\in(0,1]$ fixed; $\Phi_q(x)=(1-q)x+q\ln x$, $e_q=\Phi_q^{-1}(0)$,
$M_q(a,b)=\Phi_q^{-1}(b\,\Phi_q(a))$, $f=f_{q,a}:=M_q(a,\cdot)$ (DEFINITIONS §2, §7.1). Regime (A) means
$e_q<a<a_+(q)$: then $\Phi_q(a)>0$, $f$ is strictly increasing and strictly convex on $X$, the principal fixed
point $L$ is attracting with multiplier $\lambda=f'(L)\in(0,1)$, $J$ is its immediate basin and $1\in J$
(`third_strip.md` Lem. 1.1, Cor. 1.4, Lem. 2.1). $\psi=\psi_{q,a}$ is the Koenigs function of $f$ at $L$
($\psi(L)=0$, $\psi'(L)=1$, $\psi\circ f=\lambda\psi$), $\eta=\psi/\psi'$, $\ell=\ln\lambda<0$,
$V_a=\ell\,\eta$, and
$$T_q(a,h)=\psi^{-1}\bigl(\lambda^h\psi(1)\bigr)\qquad(\text{`third\_strip.md` Def. 2.4}),$$
with $T_q(a,0)=1$, $T_q(a,1)=a$, $T_q(a,h+1)=f(T_q(a,h))$, $h$-domain $(h_{\min},\infty)$ for $1<a<a_+(q)$ and
all of $\mathbb R$ for $e_q<a<1$ (`third_strip.md` Prop. 2.5). $\sigma=\operatorname{sign}\psi(1)$.
At $q=1$, $T_1(a,h)$ is regular tetration $a\uparrow\uparrow h$ and $a_+(1)=e^{1/e}$.

For Part A the classical tower is
$$t_0(x):=1,\qquad t_{n+1}(x):=x^{t_n(x)}\quad(x>0),\qquad\text{so }t_n(x)=x\uparrow\uparrow n=T_1(x,n),$$
and we abbreviate $\ell_x:=\ln x$, $u:=1/x$ (no clash: $\ell=\ln\lambda$ carries no subscript).

---
## Part A — integer heights: the base derivative

### A.1 The tower recursion

**Proposition A.1 (the base-derivative recursion for integer towers; PROVED).** For $x>0$ and $n\ge1$,
$$\ln t_n=t_{n-1}\ln x,\qquad\text{hence}\qquad
\boxed{\ t_n'=t_n\Bigl(t_{n-1}'\,\ln x+\frac{t_{n-1}}{x}\Bigr)\ },\qquad t_0'=0 . \tag{A1}$$
Equivalently, with $L_n:=t_n'/t_n=(\ln t_n)'$: $L_n=L_{n-1}t_{n-1}\ln x+t_{n-1}/x$ and $L_1=1/x$.
All $t_n$ are strictly positive and real-analytic on $X$, so (A1) determines $t_n'$ from $t_{n-1},t_{n-1}'$
by finitely many field operations. The first three instances are
$$t_1'=1,\qquad t_2'=x^x(\ln x+1),\qquad t_3'=x^{x^x}x^x\Bigl(\ln^2x+\ln x+\tfrac1x\Bigr).$$

*Proof.* $t_n=x^{t_{n-1}}=e^{t_{n-1}\ln x}$ with $t_{n-1}>0$ and $x>0$, so $\ln t_n=t_{n-1}\ln x$ is an identity
of real-analytic functions on $X$. Differentiate: $t_n'/t_n=t_{n-1}'\ln x+t_{n-1}/x$. Multiply by $t_n>0$.
Positivity and analyticity are immediate by induction from $t_n=e^{t_{n-1}\ln x}$. For the instances: $t_1=x$
gives $t_1'=t_1(0\cdot\ln x+1/x)=1$; $t_2'=t_2(1\cdot\ln x+x/x)=x^x(\ln x+1)$; $t_3'=t_3(t_2'\ln x+t_2/x)
=t_3t_2(\ln^2x+\ln x+1/x)$. $\square$

*(Remark. (A1) is the $q=1$ specialisation of the deformed recursion (A4) of §A.5 — see the check there. It is
also the statement that the classical tower is the orbit of $y\mapsto x^y$, whose derivative in the base is
$\partial_x(x^y)=x^{y-1}y$ and in the height variable $\partial_y(x^y)=x^y\ln x$: (A1) is the chain rule
$t_n'=\partial_x(x^{t_{n-1}})+\partial_y(x^{t_{n-1}})\,t_{n-1}'$.)*

### A.2 The $n$-th derivative of $x^x$

**Proposition A.2 (Bell-polynomial closed form for $(x^x)^{(n)}$; PROVED here, sympy-checked).**
Let $g(x)=x\ln x$, so $x^x=e^{g}$, $g'=\ln x+1$ and
$$g^{(j)}(x)=(-1)^{j}\,(j-2)!\;x^{-(j-1)}\qquad(j\ge2). \tag{A2a}$$
Then, with $\mathcal B_n$ the **complete Bell polynomial**,
$$\boxed{\ \frac{d^n}{dx^n}x^x=x^x\,\mathcal B_n\bigl(g',g'',\dots,g^{(n)}\bigr)\ }\tag{A2}$$
$$=\;x^x\sum_{k=0}^{n}\binom nk(\ln x+1)^k\,c_{n-k}(x),\qquad
c_j(x):=(-1)^j\sum_{r\ge1}d_{j,r}\,x^{\,r-j},\ \ c_0:=1,\ c_1:=0, \tag{A2b}$$
where $d_{j,r}:=\sum\prod_{i=1}^r(j_i-2)!$, the sum over set partitions of $\{1,\dots,j\}$ into exactly $r$
blocks of sizes $j_1,\dots,j_r$, **all of size $\ge2$**. Explicitly
$c_2=x^{-1}$, $c_3=-x^{-2}$, $c_4=3x^{-2}+2x^{-3}$, $c_5=-(10x^{-3}+6x^{-4})$, and
$$ (x^x)'=x^x(\ell_x+1),\qquad (x^x)''=x^x\bigl[(\ell_x+1)^2+u\bigr],\qquad
(x^x)'''=x^x\bigl[(\ell_x+1)^3+3(\ell_x+1)u-u^2\bigr],$$
$$(x^x)^{(4)}=x^x\bigl[(\ell_x+1)^4+6(\ell_x+1)^2u-(4\ell_x+1)u^2+2u^3\bigr].$$

*Proof.* (A2) is Faà di Bruno in its exponential form: for $y=e^{g}$ one has $y'=g'y$ and, by induction,
$y^{(n)}=y\,\mathcal B_n(g',\dots,g^{(n)})$, because $\mathcal B_{n+1}=\sum_k\binom nk\mathcal B_{n-k}\,g^{(k+1)}$
is exactly the recursion produced by differentiating $y\mathcal B_n$ once. (A2a): $g'=\ln x+1$, $g''=1/x$, and
$g^{(j)}=(1/x)^{(j-2)}=(-1)^{j-2}(j-2)!x^{-(j-1)}$ for $j\ge2$.
(A2b): the complete Bell polynomial is the sum over **all** set partitions of $\{1,\dots,n\}$ of
$\prod_{\text{blocks }B}g^{(|B|)}$. Split each partition into its singleton blocks and its blocks of size
$\ge2$: choosing the $k$ singletons in $\binom nk$ ways contributes $(g')^k=(\ln x+1)^k$, and the remaining
$n-k$ elements are partitioned into blocks of size $\ge2$, contributing, by (A2a),
$\prod_i(-1)^{j_i}(j_i-2)!\,x^{-(j_i-1)}=(-1)^{n-k}x^{\,r-(n-k)}\prod_i(j_i-2)!$ for a partition into $r$
blocks (using $\sum_ij_i=n-k$). Summing over $r$ and over the partitions gives $c_{n-k}$. $\square$

**Corollary A.2.1 (the Lehmer–Comtet numbers; the identity PROVED here, the attribution CITED-unverified).**
$$a_n:=\frac{d^n}{dx^n}x^x\Big|_{x=1}=\mathcal B_n\bigl(1,1,-1,2,-6,24,\dots\bigr)
=\sum_{k=0}^n\binom nk(-1)^{n-k}\sum_{r\ge1}d_{n-k,r},$$
giving $a_0,\dots,a_{11}=1,\,1,\,2,\,3,\,8,\,10,\,54,\,-42,\,944,\,-5112,\,47160,\,-419760$ (sympy-verified
against $\left.\partial_x^n x^x\right|_{x=1}$ for $n\le11$, and (A2) itself verified symbolically for $n\le8$).
This is **OEIS A005727**, the *Lehmer–Comtet numbers* (row sums of the triangle **A008296**, said to be printed
in L. Comtet, *Advanced Combinatorics*, Reidel 1974, p. 139, table at the foot of the page; e.g.f.
$(1+x)^{1+x}$). **Label: [CITED-unverified].** `oeis.org` returned HTTP 403 to this session and Comtet's book
was not accessed; the bibliographic data above comes from secondary web sources only and is **not
load-bearing** — Prop. A.2 and the value list are proved and machine-checked here independently. Note in
particular that the sequence is **signed** ($a_7=-42$, $a_9=-5112$): a common misquotation drops the signs.

---
### A.3 The structure theorem for $t_n^{(m)}$

Write $\ell_x=\ln x$, $u=1/x$ and, for $n\ge2$,
$$R_n:=\mathbb Z\bigl[\ell_x,\;u,\;t_2,t_3,\dots,t_{n-1}\bigr]\subset C^\omega(X)
\qquad(R_2=\mathbb Z[\ell_x,u]),$$
and let $\deg_\ell$ be the degree in the single variable $\ell_x$ (so $\deg_\ell t_k=\deg_\ell u=0$) and
$\deg_{t_k}$ the degree in $t_k$. **No positive power of $x$ occurs**: $u=1/x$ is a generator but $x$ is not —
see (1) below.

**Theorem A.3 (structure of the higher base derivatives of a tower; PROVED).** Let $n\ge2$ and $m\ge1$. Then:

1. **(Differential ring, with no positive powers of $x$.)** $R_n$ is closed under $d/dx$, with
   $\ell_x'=u$, $u'=-u^2$ and $t_k'=t_kP_{k,1}$ for $2\le k\le n-1$. In particular every $P_{n,m}$ is a
   $\mathbb Z$-polynomial in $\ell_x$, $u$ and $t_2,\dots,t_{n-1}$ **only**.
2. **(Normal form.)** There is a **unique** $P_{n,m}\in R_n$ with
   $$\boxed{\ t_n^{(m)}=t_n\,P_{n,m}\ },\qquad P_{n,m+1}=P_{n,m}'+P_{n,1}P_{n,m},\qquad
   P_{n,1}=t_{n-1}\bigl(\ell_x P_{n-1,1}+u\bigr),\ P_{2,1}=\ell_x+1 .\tag{A3}$$
   Equivalently $P_{n,m}=\mathcal B_m\bigl(L_n,L_n',\dots,L_n^{(m-1)}\bigr)$ with $L_n=P_{n,1}=t_n'/t_n$.
3. **(Exact $\ln x$-degree and leading coefficient.)**
   $$\deg_\ell P_{n,m}=m\,(n-1),\qquad\text{with }\ \ell_x\text{-leading coefficient }\ (t_2t_3\cdots t_{n-1})^m
   \ \ (>0),$$
   the empty product being $1$ at $n=2$.
4. **(Tower-degree bound — referee round 1, A-1.)** $\deg_{t_k}P_{n,m}\le m$ for every $k$ with
   $2\le k\le n-1$. *(The referee's suggested strengthening — that
   $\deg_{t_k}=m$ for all $k$ at once happens **only** in the $\ell_x$-leading monomial — is **false**, and
   the test suite falsifies it: at $n=3$, $m=1$ the monomial $t_2\ell_x$ of $P_{3,1}=t_2(\ell_x^2+\ell_x+u)$
   already has $\deg_{t_2}=1=m$. Nothing below needs it: (5) uses only the bound $\deg_{t_k}\le m$ together
   with $\deg_\ell\le m(n-1)-1$ off the leading monomial.)*
5. **(Asymptotics — the corrected form of the sentence flagged as A-1.)** Consequently, writing
   $\Lambda_{n,m}:=(t_2\cdots t_{n-1})^m\ell_x^{m(n-1)}$, there is a constant $C_{n,m}$ (the sum of the
   absolute values of the coefficients of $P_{n,m}-\Lambda_{n,m}$) with
   $$\Bigl\lvert\frac{P_{n,m}}{\Lambda_{n,m}}-1\Bigr\rvert\le\frac{C_{n,m}}{\ln x}\qquad(x\ge e),$$
   hence $t_n^{(m)}=t_n\,(t_2\cdots t_{n-1})^m\,(\ln x)^{m(n-1)}\bigl(1+O(1/\ln x)\bigr)$ as $x\to\infty$,
   and in particular $t_n^{(m)}>0$ for all large $x$. *(The $\ln x$-degree alone does **not** give this: the
   coefficients of $P_{n,m}$ are unbounded functions of $x$, so a monomial of lower $\ell_x$-degree could a
   priori swamp the leading one. It is (4) together with (1) — $\deg_{t_k}\le m$ and no positive power of
   $x$ — that rules this out.)*
6. **(No cancellation.)** All the leading coefficients in (3) are products of the strictly positive functions
   $t_k$, so the degree statement is exact, not an upper bound.

*Proof.* (1) $\ell_x'=1/x=u$ and $u'=-1/x^2=-u^2$ are immediate, and $t_k'=t_kP_{k,1}$ with
$P_{k,1}\in R_k\subseteq R_n$ is (A1) together with (2) at $(k,1)$, proved by induction on $k$ below. Since
$d/dx$ is a derivation and sends each generator into $R_n$, it maps $R_n$ into $R_n$. That $x$ itself is not
needed is the base case $P_{2,1}=\ell_x+1$ of (2): the only place $t_1=x$ could enter is through
$t_1u=xu=1$.

(2) Existence and the recursion: $t_n^{(1)}=t_n P_{n,1}$ with $P_{n,1}=t_{n-1}'\ell_x+t_{n-1}u
=t_{n-1}(\ell_xP_{n-1,1}+u)\in R_n$ by (A1) and induction on $n$ (base $n=2$: $P_{2,1}=t_1'\ell_x+t_1u
=\ell_x+1$, using $t_1=x$, $t_1'=1$, $xu=1$). Given $t_n^{(m)}=t_nP_{n,m}$, differentiate:
$t_n^{(m+1)}=t_n'P_{n,m}+t_nP_{n,m}'=t_n(P_{n,1}P_{n,m}+P_{n,m}')$, and $P_{n,m}'\in R_n$ by (1).
Uniqueness is division by $t_n>0$. The Bell form is (A2) applied to $t_n=e^{\ln t_n}$ with
$(\ln t_n)'=L_n=P_{n,1}$.

(3) Throughout write the derivation as
$$G'=\partial_{\ell_x}G\cdot u+\partial_uG\cdot(-u^2)+\sum_{k=2}^{n-1}\partial_{t_k}G\cdot t_kP_{k,1}.
\tag{A3$'$}$$
First the key degree lemma: **for $G\in R_n$, $\deg_\ell(G')\le\deg_\ell(G)+(n-2)$** (and
$\deg_\ell(G')\le\deg_\ell(G)-1$ when $n=2$). Indeed in (A3$'$) the first term lowers $\deg_\ell$ by $1$, the
second leaves it unchanged, and the $k$-th raises it by $\deg_\ell P_{k,1}=k-1\le n-2$ (induction on $n$, see
the next paragraph).

Now $\deg_\ell P_{n,1}=n-1$ with leading coefficient $t_2\cdots t_{n-1}$: from
$P_{n,1}=t_{n-1}\ell_xP_{n-1,1}+t_{n-1}u$ the first summand has $\deg_\ell=1+(n-2)=n-1$ and leading
coefficient $t_{n-1}\cdot(t_2\cdots t_{n-2})$ by induction, while the second has $\deg_\ell=0<n-1$ (for
$n\ge2$; at $n=2$ read $P_{2,1}=\ell_x+1$ directly).

Finally induct on $m$. $\deg_\ell(P_{n,1}P_{n,m})=(n-1)+m(n-1)=(m+1)(n-1)$ with leading coefficient
$(t_2\cdots t_{n-1})^{m+1}$, a product of positive functions, hence non-zero; and by the degree lemma
$\deg_\ell(P_{n,m}')\le m(n-1)+(n-2)<(m+1)(n-1)$. So the sum $P_{n,m+1}$ has exactly the stated degree and
leading coefficient.

(4) Induct on $n$, then on $m$. For $m=1$: $P_{n,1}=t_{n-1}(\ell_xP_{n-1,1}+u)$, and by the induction on $n$
every $\deg_{t_k}P_{n-1,1}\le1$ ($k\le n-2$), while $t_{n-1}$ contributes $\deg_{t_{n-1}}=1$ and
$P_{n-1,1}\in R_{n-1}$ contains no $t_{n-1}$; so $\deg_{t_k}P_{n,1}\le1$ for every $k$ (base $n=2$:
$P_{2,1}=\ell_x+1$ has no $t$'s at all). For the step, **$\deg_{t_k}(G')\le\deg_{t_k}(G)+1$ for every
$G\in R_n$ and every $k$**: in (A3$'$) the first two terms do not change any $\deg_{t_k}$, and in the $j$-th
summand $\partial_{t_j}G\cdot t_jP_{j,1}$ the factor $\partial_{t_j}$ followed by multiplication by $t_j$
leaves $\deg_{t_j}$ unchanged and no other $\deg_{t_k}$ increased, while $P_{j,1}\in R_j$ has
$\deg_{t_k}P_{j,1}\le1$ for $k<j$ and $\deg_{t_k}P_{j,1}=0$ for $k\ge j$. Hence
$\deg_{t_k}(P_{n,m}')\le m+1$, and $\deg_{t_k}(P_{n,1}P_{n,m})\le1+m$, so
$\deg_{t_k}P_{n,m+1}\le m+1$, which is the claim.

(5) For $x\ge e$ one has $\ell_x\ge1$, $u\in(0,1]$ and $t_k>1$ ($k\ge2$). Every monomial of
$P_{n,m}-\Lambda_{n,m}$ is $c\,\ell_x^{i}u^{j}\prod_kt_k^{e_k}$ with $j\ge0$, $e_k\le m$ by (4), and
$i\le m(n-1)-1$ by (3) — the last because the $\ell_x$-leading coefficient of $P_{n,m}$ is exactly the single
monomial $(t_2\cdots t_{n-1})^m$. Dividing by $\Lambda_{n,m}=(t_2\cdots t_{n-1})^m\ell_x^{m(n-1)}$ gives
$$\Bigl\lvert c\,\ell_x^{\,i-m(n-1)}u^{j}\prod_kt_k^{\,e_k-m}\Bigr\rvert\le\lvert c\rvert\,\ell_x^{-1},$$
since $u^j\le1$, $t_k^{e_k-m}\le1$ (exponent $\le0$, base $>1$) and $\ell_x^{i-m(n-1)}\le\ell_x^{-1}$
(exponent $\le-1$, base $\ge1$). Summing over the monomials gives the bound with $C_{n,m}$ the sum of the
$\lvert c\rvert$; and $\Lambda_{n,m}>0$, $t_n>0$ give the positivity. **This is where (1)'s "no positive power
of $x$" is used**: a factor $x^{j}$ with $j>0$ would not be bounded by $1$ and the estimate would fail.

(6) is the positivity used in (3). $\square$

### A.4 The case $n=3$, $m\le3$, explicitly (sympy-checked)

With $\ell_x=\ln x$, $u=1/x$, $t_2=x^x$, $t_3=x^{x^x}$ and $\pi:=\ell_x^2+\ell_x+u$ (so $P_{3,1}=t_2\pi$):
$$t_3'=t_3\,t_2\,\pi ,$$
$$t_3''=t_3\,t_2\Bigl[t_2\,\pi^2+\bigl(\ell_x^3+2\ell_x^2+\ell_x+3\ell_xu+2u-u^2\bigr)\Bigr],$$
$$t_3'''=t_3\,t_2\Bigl[t_2^2\,\pi^3
+3t_2\bigl(\ell_x^5+3\ell_x^4+3\ell_x^3+4\ell_x^3u+7\ell_x^2u+\ell_x^2-\ell_x^2u^2+3\ell_xu+2\ell_xu^2
+2u^2-u^3\bigr)$$
$$\qquad\qquad+\bigl(\ell_x^4+3\ell_x^3+3\ell_x^2+6\ell_x^2u+\ell_x+9\ell_xu-4\ell_xu^2+3u+2u^3\bigr)\Bigr].$$
Degrees $\deg_\ell=2,4,6=m(n-1)$ with leading coefficients $t_2,t_2^2,t_2^3=(t_2\cdots t_{n-1})^m$, exactly as
Theorem A.3(3) predicts. All three identities, and the degree/leading-coefficient claims, are verified
symbolically against `sympy.diff` in `tests/test_tetration_derivatives.py` (group 2).

Second summand of $t_3''$ in closed form: $(\ell_x+1)\pi+2\ell_xu+u-u^2$; note $\pi'=2\ell_xu+u-u^2$ and
$t_2'/t_2=\ell_x+1$, which is (A3) read off directly.

---
### A.5 The deformed integer-height recursion for $\partial_aT_q(a,n)$

**Proposition A.5 (integer heights: an exact elementary $a$-recursion; PROVED).** Let $q\in(0,1]$, $a>e_q$
(regime (A) is not needed), and put $y_n:=T_q(a,n)=f_{q,a}^{\circ n}(1)$, $A_n:=\partial_ay_n$. From the
defining relation $\Phi_q(T(n+1))=T(n)\,\Phi_q(a)$ one gets
$$\boxed{\ A_0=0,\qquad A_{n+1}
=\underbrace{\frac{y_n\,\Phi_q'(a)}{\Phi_q'(y_{n+1})}}_{=\ \partial_aM_q(a,y_n)}
\;+\;\underbrace{\frac{\Phi_q(a)}{\Phi_q'(y_{n+1})}}_{=\ f_{q,a}'(y_n)}\,A_n\ },
\qquad y_{n+1}=M_q(a,y_n). \tag{A4}$$
In particular $A_1=1$ (consistent with $T_q(a,1)=a$), and:

1. **(Positivity, hence base-monotonicity at integer heights.)** For $a>e_q$ all of $y_n,\Phi_q'(a),
   \Phi_q'(y_{n+1}),\Phi_q(a)$ are $>0$, so $A_n>0$ for every $n\ge1$ by induction from $A_1=1$. This
   **reproves** `super_root_path.md` Prop. 2.2 ($a\mapsto T_q(a,n)$ strictly increasing), now with the
   derivative itself, and with the same hypotheses ($\Phi_q(a)>0$ only).
2. **(Stability and the limit.)** In regime (A), $\prod_{k\le n}f_{q,a}'(y_k)=(f^{\circ n})'(1)\to0$
   geometrically at rate $\lambda$, so (A4) is a contraction and
   $$A_n\longrightarrow\partial_aL=\frac{\partial_af_{q,a}(L)}{1-\lambda}=\frac{L\,\Phi_q'(a)}{(1-\lambda)\,
   \Phi_q'(L)}>0 ,$$
   the fixed-point velocity of `super_root_path.md` Prop. 2.7 — the $a$-analogue of `rank_velocity.md`
   Rem. 5.5.
3. **(Classical specialisation.)** At $q=1$, $\Phi_1=\ln$, $\Phi_1'(x)=1/x$, so (A4) reads
   $A_{n+1}=y_{n+1}\bigl(y_n/a+A_n\ln a\bigr)$ — which is **exactly (A1)** with $x=a$, $t_n=y_n$,
   $t_n'=A_n$. So Prop. A.1 and Prop. A.5 are one statement at two values of $q$.

*Proof.* $y_{n+1}=M_q(a,y_n)$ means $\Phi_q(y_{n+1})=y_n\Phi_q(a)$. Both slots depend on $a$; differentiating
in $a$ at fixed $n$ gives $\Phi_q'(y_{n+1})A_{n+1}=A_n\Phi_q(a)+y_n\Phi_q'(a)$, and $\Phi_q'>0$ on $X$
permits the division. The identification of the two coefficients is `super_root_path.md` Prop. 2.1
($\partial_aM_q(a,x)=x\Phi_q'(a)/\Phi_q'(y)$ with $y=M_q(a,x)$) and `third_strip.md` Lem. 1.1
($f_{q,a}'(y)=\Phi_q(a)/\Phi_q'(f(y))$). $A_0=0$ because $T_q(a,0)=1$ for every $a$; then
$A_1=1\cdot\Phi_q'(a)/\Phi_q'(a)=1$. (1) is the induction just described. (2): (A4) is the affine recursion
$A_{n+1}=b_n+c_nA_n$ with $c_n=f'(y_n)\in(0,1)$ eventually and $\prod c_k\to0$; $y_n\to L$, $b_n\to
L\Phi_q'(a)/\Phi_q'(L)$ and $c_n\to\lambda$, so $A_n\to b_\infty/(1-\lambda)$, which is Prop. 2.7's
$\partial_aL$. (3) is substitution. $\square$

**Remark A.5a (the two velocity recursions are siblings).** (A4) and `rank_velocity.md` (V3$'$)
$$D_0=D_1=0,\qquad D_{n+1}=\frac{y_{n+1}-a\,y_n}{q\,\Phi_q'(y_{n+1})}+\frac{\Phi_q(a)}{\Phi_q'(y_{n+1})}\,D_n
\qquad(D_n=\partial_qT_q(a,n))$$
have the **same** homogeneous part $f'(y_n)=\Phi_q(a)/\Phi_q'(y_{n+1})$ — the linearisation of the strip
recursion — and differ only in the inhomogeneity, which is in each case the second-strip velocity in the
corresponding parameter: $\partial_aM_q(a,y_n)$ for (A4), $\partial_qM_q(a,y_n)$ for (V3$'$). The signs differ
sharply: the (A4) inhomogeneity is **positive throughout regime (A)**, giving Prop. A.5(1) for free, whereas
the (V3$'$) inhomogeneity changes sign with $y_{n+1}-ay_n$ (`rank_velocity.md` Rem. 5.5), which is why
$q$-monotonicity has no such one-line proof. *Both recursions are elementary: no Koenigs function appears.*
Numerically checked against central differences of the Koenigs $T_q$ in group 4 of the tests.

---
## Part B — real heights: the two derivatives, collected

*Nothing in Part B is proved here.* Every statement is quoted from the file named beside it, with the label it
carries there. The point of the section is the **contrast**: in $h$ the derivative is a closed form in
$(\psi,\lambda)$ and all orders are rigid; in $a$ there is no closed form, only an integral representation
whose integrand's sign is the open problem.

### B.1 The height derivative **is** the flow field

**B.1.1 [PROVED, CITED: `third_strip_order.md` Prop. 2.1; `super_root_path.md` Prop. 2.6].** On its domain,
$$\partial_hT_q(a,h)=V_a\bigl(T_q(a,h)\bigr),\qquad
V_a=\ell\,\eta=\ln\lambda\cdot\frac{\psi_a}{\psi_a'}\quad\text{on }J,$$
so $T_q(a,\cdot)$ is the **flow** of an autonomous vector field on $J$: all its $h$-derivatives are functions
of the phase point $y=T_q(a,h)$ alone. $V_a$ is the unique solution of the **Julia equation**
$V_a\circ f=f'\cdot V_a$ that is analytic at $L$ with $V_a'(L)=\ln\lambda$; the regularity clause is not
decorative — $V_a\cdot(p\circ\alpha_{\mathrm{Ab}})$ solves the same equation for every $1$-periodic $p$.
$\operatorname{sign}V_a=\sigma$ on $\mathcal O_+\setminus\{L\}$: $V_a>0$ on $(0,L)$ when $a>1$, $V_a<0$ on
$(L,\infty)$ when $a<1$.

**B.1.2 Higher height derivatives [PROVED, CITED: `third_strip_order.md` (2.2), Thm. 5.1].** By induction from
B.1.1,
$$\partial_h^{\,k}T_q(a,h)=\Bigl[\bigl(V_a\tfrac{d}{dy}\bigr)^{k-1}V_a\Bigr]\bigl(T_q(a,h)\bigr)\qquad(k\ge1),$$
in particular $\partial_h^2T_q=(V_aV_a')(T_q)=\tfrac12(V_a^2)'(T_q)=\ell^2(\eta\eta')(T_q)$. The signs are
**rigid**: $\operatorname{sign}\partial_h^{k+1}T_q=\sigma(-1)^{k+1}$ on a half-line $[B_k,\infty)$ for every
$k\ge0$ (`third_strip_order.md` Thm. 5.1). For $1<a<a_+(q)$ the second-order statement is global:
$\eta'>1$ on $(0,L)$ and hence $\partial_h^2T_q<0$ on the **whole** domain — $T_q(a,\cdot)$ is strictly
concave everywhere (`third_strip_order.md` Thm. 3.1). For $e_q<a<1$ only the half-line survives; global
convexity is equivalent to $\inf_{y>L}\eta'\ge0$ and is **[OPEN]**, false at $(q,a)=(0.99,0.999)$
(`third_strip_order.md` Prop. 3.2(3), Rem. 3.6).

**B.1.3 The classical linear recursion at $q=1$ [PROVED, CITED: `third_strip.md` Prop. 2.6(1) + chain rule].**
Since $a\uparrow\uparrow(x+1)=\exp\bigl(\ln a\cdot a\uparrow\uparrow x\bigr)$,
$$\boxed{\ \bigl(a\uparrow\uparrow(x+1)\bigr)'=\ln a\cdot\bigl(a\uparrow\uparrow(x+1)\bigr)\cdot
\bigl(a\uparrow\uparrow x\bigr)'\ }$$
— a **linear** recursion for the derivative, whose multiplier $\ln a\cdot a\uparrow\uparrow(x+1)=
f_{1,a}'(a\uparrow\uparrow x)$ is the same $f'$ that appears in (A4) and (V3$'$). Consequently the derivative
of *any* $C^1$ continuation is determined on all of its domain by its values on a single unit interval, and
conversely: this is the derivative form of the structure statement `third_strip.md` Thm. 3.1(1).

**B.1.4 The periodic freedom [PROVED, CITED: `third_strip.md` Thm. 3.1(1) = `third_strip_order.md` Lem. 1.1;
`wobble_selection.md` §1; `DEFINITIONS.md` §5, §7.3].** Every continuous solution of (R3) with values in
$J\setminus\{L\}$ has $\psi(T(h))=\lambda^he^{p(h)}\psi(1)$ with $p$ $1$-periodic, $p(0)=0$; conversely every
such $p$ gives a solution $T_{[p]}$, and $T_{[0]}=T_q(a,\cdot)$. In the Koenigs coordinate
$u=\ln|\psi\circ T|$ the ambiguity is a $1$-periodic **additive wobble**, exactly as at rank $2$
(`DEFINITIONS.md` §5). The transport identity is
$$T'=u'\,\eta(T),\qquad T''=\eta(T)\bigl[u'^2\eta'(T)+u''\bigr],\qquad u'=\ell+p',\ u''=p''$$
(`third_strip_order.md` Prop. 2.2), so the flow formula B.1.1 is the special case $p\equiv0$. Selection:
convexity (equivalently concavity, equivalently affineness) of $u$ on an interval of length $>1$ forces
$p\equiv0$ (`third_strip.md` Thm. 3.1(2)–(4)); **no** finite-order convexity in the *natural* coordinate does
(`third_strip_order.md` Thm. 5.1, Cor. 5.2).

### B.2 The base derivative is a $D$-integral, and its positivity is only partly proved

**B.2.1 The representation [PROVED, CITED: `super_root_path.md` Prop. 2.6].** With $R(h):=\partial_aT_q(a,h)$,
$D:=\partial_aV_a$ and $E(\tau,h):=\exp\int_\tau^hV_a'(T_q(a,\sigma))\,d\sigma>0$,
$$\boxed{\ R(h)=\int_0^hD\bigl(T_q(a,\tau)\bigr)\,E(\tau,h)\,d\tau\ }$$
— variation of constants for $\partial_hR=D(T)+V_a'(T)R$, $R(0)=0$. Hence **$D>0$ on the forward orbit
$\mathcal O_+$ $\Rightarrow$ $R(h)>0$ for all $h>0$**. There is **no closed form** for $R$: $D=\partial_a V_a$
requires $\partial_a\psi_a$, which solves an inhomogeneous Schröder equation with no elementary solution
(the exact analogue of `rank_velocity.md` (5.1) in the $q$-direction). Exact renormalised representation of
$D$ on $\mathcal O_+$: `base_monotonicity.md` Thm. 3.3; a Koenigs-free orbit formula: `base_monotonicity_
round2.md` Thm. 2.1.

**B.2.2 Positivity: the exact status.**

| statement | status | source |
|---|---|---|
| $\partial_aT_q(a,n)>0$, all integer $n\ge1$, all $a>e_q$ | **[PROVED]** | `super_root_path.md` Prop. 2.2; §A.5(1) above |
| $\partial_aL>0$ (the $h=\infty$ end), and $D(L)>0$ | **[PROVED]** | `super_root_path.md` Prop. 2.7 |
| $\partial_aT_q(a,h)>0$ for all real $h>0$, for $\lvert a-1\rvert<\epsilon_q$ | **[PROVED]** (non-effective $\epsilon_q$; collapses as $q\uparrow1$) | `base_monotonicity.md` Thm. 4.1 |
| $\partial_aT_q(a,h)>0$ for all real $h>0$ at $15$ explicit $(q,L)$ pairs, $\lambda\in[0.28,0.98]$ | **[PROVED (computer-assisted)]** | `base_monotonicity_round2.md` Thm. 3.2, 3.3 |
| $D\ge0.7$ on $y\in[1.05,a^{1.05}]$ at $4$ classical bases $q=1$; base-monotonicity there is **conditional** on $D\ge0$ over the uncertified $y\in(1,1.05]$ | $D$-certificate **[PROVED (computer-assisted)]**; the base-monotonicity conclusion **[CONDITIONAL]** | `base_monotonicity_round2.md` Thm. 3.4 ($D$), **Cor. 3.5** (the conditional conclusion) |
| the unit window $h\in(0,1]$ suffices for all $h>0$ | **[PROVED]** | `super_root_path.md` Prop. 2.4(3) |
| $\partial_aT_q(a,h)>0$ for **all** $(q,a)$ in regime (A) and all real $h>0$ | **[OPEN]** — [NUMERICAL] on wide grids | `super_root_path.md` Thm. 2.8 (statement (O1)) |
| $\partial_aT_q(a,h)>0$ for $h<0$ | **FALSE** ($R(-1)=0$ at $q=1$; $D$ changes sign below $\mathcal O_+$) | `super_root_path.md` Prop. 2.5, Rem. 2.6a |

The exact gap is the sign of $D$ *away from $L$ but on the forward orbit*; `super_root_path.md` Rem. 2.6a
shows one may **not** ask for $D>0$ on the whole basin, since every zero of $D$ found lies strictly below
$\mathcal O_+$.

**Why the classical row is [CONDITIONAL] and not a theorem "for $h\ge h_\flat$" (referee round 1, B-1).** At
$q=1$ the orbit's initial point is $s_0=-\infty$ ($y\to1^+$), so the certificate of
`base_monotonicity_round2.md` Thm. 3.4 runs on $[1.05,a^{1.05}]$ and leaves the segment $y\in(1,1.05]$
uncertified. It is tempting to conclude base-monotonicity for the heights $h\ge h_\flat$ with
$T_1(a,h_\flat)=1.05$. **That inference is invalid, and `base_monotonicity_round2.md` withdrew it as its own
round-1 must-fix 1:** the representation B.2.1 is anchored at $\tau=0$, i.e. at $y=T_1(a,0)=1$, so splitting
gives
$$R(h)=R(h_\flat)\,E(h_\flat,h)+\int_{h_\flat}^{h}D\,E\,d\tau ,$$
of which the certificate bounds only the second term — vacuous without a sign for $R(h_\flat)$, and
$R(h_\flat)$ is governed by exactly the uncertified $D$ on $(1,1.05]$. Hence Thm. 3.4 there is *a statement
about $D$ only*, and base-monotonicity at those four bases is **Cor. 3.5, [CONDITIONAL]**. This file reports
it that way.

### B.3 Summary table: the two derivatives at rank $3+q$

| | height derivative $\partial_hT_q$ | base derivative $\partial_aT_q$ |
|---|---|---|
| closed form in $(\psi_a,\lambda)$? | **yes**: $=\ln\lambda\cdot\psi_a(T)/\psi_a'(T)$ | **no**: only $\int_0^hD(T)E\,d\tau$, and $D=\partial_aV_a$ needs $\partial_a\psi_a$ |
| autonomous / pointwise? | **yes** — flow of $V_a$; all orders $=(V_a\partial_y)^{k-1}V_a$ at the phase point | **no** — a non-local integral along the orbit |
| sign, real heights | $\sigma$ on the whole domain (**[PROVED]**), $\partial_h^{k+1}$ has sign $\sigma(-1)^{k+1}$ eventually (**[PROVED]**) | $>0$: **[PROVED]** at integer $h$, at $h=\infty$, near $a=1$, and (computer-assisted) at **15** explicit bases (plus $4$ classical bases **conditionally**); **[OPEN]** in general |
| sign, $h<0$ | unchanged ($V_a$ has one sign on $J\setminus\{L\}$) | **FALSE**: $R(-1)=0$ at $q=1$ |
| integer heights | recursion $T'(n+1)=f'(T(n))T'(n)$ (B.1.3) | recursion (A4), elementary, positive |
| freedom under (R3) alone | $u'=\ell+p'$, any $1$-periodic $p$ | inherited from the same $p$ (differentiate $T_{[p]}$ in $a$) |
| what selects the regular one | Koenigs convexity, `third_strip.md` Thm. 3.1 — and *no* finite natural-coordinate order, Thm. 5.1 | (same selection; base-monotonicity is a *property*, not a selection axiom) |

---
## Part C — the fourth strip: pentation as the Koenigs iterate of the height map

Throughout Part C, $q\in(0,1]$ and $\boxed{1<a<a_+(q)}$ — regime (A), upper half. Then $\sigma=-1$,
$\psi(1)<0$, $T_q(a,\cdot)$ is strictly increasing with range $(0,L)$ and domain $(h_{\min},\infty)$, and it
is **strictly concave on its whole domain** (`third_strip.md` Prop. 2.5(4), Prop. 2.6(3);
`third_strip_order.md` Thm. 3.1).

**The left endpoint, at both ends of the $q$-range (referee round 1, C-1).**
$$\boxed{\ h_{\min}=h_e-1\le-1,\qquad\text{with equality \textbf{iff} }q=1 .\ }$$
`third_strip.md` Prop. 2.5(4) derives $h_e<0$ from $\psi(e_q)<\psi(1)<0$, i.e. from $e_q<1<L$ — an inequality
that is strict only for $q<1$. At $q=1$ one has $e_1=1$ exactly, so $\psi(e_1)=\psi(1)$, $h_e=\ln1/\ln\lambda=0$
and $h_{\min}=-1$: the classical domain $h>-1$ of $a\uparrow\uparrow h$, with $a\uparrow\uparrow(-1)=0$.
Prop. 2.5(4)'s conclusion survives verbatim in both cases, and **everything in Part C uses only
$h_{\min}<0$**, which holds throughout. At $q=1$ also $a_+(1)=e^{1/e}$ and $T_1(a,h)=a\uparrow\uparrow h$.

**Standing hypothesis $q\in(0,1]$ versus the sources' $q\in(0,1)$ (referee round 1, C-3).**
`third_strip.md` §0 and `third_strip_order.md` §0 fix $q\in(0,1)$ as a standing convention. Every statement
quoted below (Lem. 1.1, Lem. 2.1, Thm. 2.2, Prop. 2.3, Props. 2.5–2.6, Thm. 3.1 of `third_strip.md`;
Lem. 3.0, Thm. 3.1, Lem. 3.3, Prop. 2.1 of `third_strip_order.md`) depends on $q$ **only** through
$\Phi_q'>0$, $\Phi_q''<0$ and "$\Phi_q$ is a real-analytic bijection $X\to\mathbb R$" — all of which hold at
$q=1$ with $\Phi_1=\ln$, $\Phi_1'=1/x>0$, $\Phi_1''=-1/x^2<0$. So each proof goes through verbatim at $q=1$,
and the extension of the standing hypothesis to $q\in(0,1]$ is legitimate. **The only degeneration is
$e_1=1$**, whence $h_e=0$ and $h_{\min}=-1$ rather than $h_{\min}<-1$ — which is exactly C-1 above.

### C.1 The height map $g_a$, and its analytic extension one step to the left

**Definition C.1 (the height map).** $g_a(x):=T_q(a,x)$ — the third strip read as a function of the
**height**, with the base frozen. Classically $g_a(x)=a\uparrow\uparrow x$.

**Lemma C.0 (the map $f_{q,a}$ off the carrier; PROVED — referee round 1, C-2).** `third_strip.md` Lem. 1.1
and `DEFINITIONS.md` §7.1 record $f_{q,a}^{-1}(z)=\Phi_q(z)/\Phi_q(a)$ **only for $z>e_q$**, because there
$f_{q,a}$ is read as a self-map of the carrier $X$, with $f_{q,a}(X)=(e_q,\infty)$. But the *formula*
$f_{q,a}(y)=\Phi_q^{-1}\bigl(y\,\Phi_q(a)\bigr)$ makes sense for **every real $y$** — the second slot of $M_q$
is a real scalar, not a carrier point (`DEFINITIONS.md` §2, slot types) — and for $\Phi_q(a)>0$ it defines a
real-analytic, strictly increasing **bijection**
$$f_{q,a}:\mathbb R\longrightarrow X,\qquad\text{with inverse } f_{q,a}^{-1}(z)=\frac{\Phi_q(z)}{\Phi_q(a)}
\ \ \text{on \textbf{all} of }X,$$
because $\Phi_q:X\to\mathbb R$ is a real-analytic increasing bijection (`DEFINITIONS.md` §2) and
multiplication by $\Phi_q(a)>0$ is one of $\mathbb R$. It is *that* inverse — defined on all of $X$, not only
on $(e_q,\infty)$ — that (C1) below uses; and it is exactly why $\mathfrak D_a$ stops at $h_{\min}-1$, since
one further backward step would require $\Phi_q$ at an argument $\le0$. Consequently the strip recursion
$$g_a(x+1)=f_{q,a}\bigl(g_a(x)\bigr)$$
holds on **all** of $\mathfrak D_a$, including where $g_a\le0$ — the form in which Prop. C.4(4) and Thm. C.7
use it. $\square$

**Lemma C.1 (extension, monotonicity, concavity; PROVED).** The identity
$$g_a(x)=\frac{\Phi_q\bigl(g_a(x+1)\bigr)}{\Phi_q(a)}=f_{q,a}^{-1}\bigl(g_a(x+1)\bigr) \tag{C1}$$
holds on $(h_{\min},\infty)$ — it is (R3) solved backwards, with $f_{q,a}^{-1}$ read as in Lem. C.0, i.e. on
all of $X$ — and its right-hand side is defined and real-analytic on $(h_{\min}-1,\infty)$. Define $g_a$ on $\mathfrak D_a:=(h_{\min}-1,\infty)$ by (C1). Then
$g_a$ is real-analytic, **strictly increasing** and **strictly concave** on all of $\mathfrak D_a$, with
$$g_a(h_{\min})=0,\qquad g_a(x)\downarrow-\infty\ (x\downarrow h_{\min}-1),\qquad
g_a(x)\uparrow L\ (x\to+\infty),$$
$$g_a(0)=1,\quad g_a(1)=a,\quad g_a(\mathfrak D_a)=(-\infty,L).$$
On $(h_{\min},\infty)$ the values are in $(0,L)$; on $(h_{\min}-1,h_{\min}]$ they are in $(-\infty,0]$ —
**outside the carrier $X$**, which is why the third strip stops at $h_{\min}$ but the height *map* need not.

*Proof.* (C1) on $(h_{\min},\infty)$: divide $\Phi_q(T(h+1))=T(h)\Phi_q(a)$ (`third_strip.md` Prop. 2.6(1)) by
$\Phi_q(a)>0$, which is Lem. C.0's inverse formula. For $x\in(h_{\min}-1,h_{\min}]$ the argument $g_a(x+1)$ lies in
$(0,e_q]\subset X$, where $\Phi_q$ is real-analytic; so the right-hand side of (C1) is real-analytic there and
the two definitions agree on the overlap — the extension is *the* real-analytic continuation.
Monotonicity and concavity on $(h_{\min},\infty)$ are `third_strip.md` Prop. 2.6(3) and
`third_strip_order.md` Thm. 3.1. On the new piece, differentiating (C1) twice,
$$g_a'(x)=\frac{\Phi_q'(g_a(x{+}1))\,g_a'(x{+}1)}{\Phi_q(a)}>0,\qquad
g_a''(x)=\frac{\Phi_q''(g_a(x{+}1))\,g_a'(x{+}1)^2+\Phi_q'(g_a(x{+}1))\,g_a''(x{+}1)}{\Phi_q(a)}<0,$$
since $\Phi_q'>0$, $\Phi_q''<0$, $\Phi_q(a)>0$ (`DEFINITIONS.md` §2) and $g_a'(x+1)>0>g_a''(x+1)$. (This is
`third_strip_order.md` Lem. 3.3 — "concavity propagates backward" — applied to the strip.)
Endpoints: $g_a(h_e)=e_q$ (`third_strip.md` Prop. 2.5(4)) and $\Phi_q(e_q)=0$ give $g_a(h_{\min})=0$; as
$x\downarrow h_{\min}-1$, $g_a(x+1)\downarrow0$, so $\Phi_q(g_a(x+1))\to-\infty$. $\square$

*(At $q=1$ this is the familiar $a\uparrow\uparrow x=\log_a\bigl(a\uparrow\uparrow(x+1)\bigr)$ on $(-2,-1]$,
with $a\uparrow\uparrow(-1)=0$ and $a\uparrow\uparrow x\to-\infty$ as $x\downarrow-2$.)*

### C.2 The fixed-point structure of $g_a$

**Theorem C.2 (two fixed points, one attracting, one repelling; PROVED).** Let $1<a<a_+(q)$ and let $g_a$ be
as in Lemma C.1. Then $g_a$ has **exactly two** fixed points in $\mathfrak D_a$,
$$p_0\in(h_{\min}-1,\;h_{\min})\qquad\text{and}\qquad p_1\in(a,\;L),$$
with $g_a(x)>x$ on $(p_0,p_1)$ and $g_a(x)<x$ off $[p_0,p_1]$, and
$$\boxed{\ 0<\lambda_5:=g_a'(p_1)<1\ }\qquad\text{(attracting)},\qquad g_a'(p_0)>1\ \text{(repelling)}.$$
Moreover the immediate basin of $p_1$ is exactly $J_5=(p_0,\infty)$, and $1\in J_5$ with $1<p_1$.
At $q=1$: $h_{\min}=-1$, so $p_0\in(-2,-1)$ — the classical statement, with $a\uparrow\uparrow x\to-\infty$ as
$x\downarrow-2$ and $a\uparrow\uparrow(-1)=0$.

*Proof.* Put $\varphi:=g_a-\mathrm{id}$ on $\mathfrak D_a$: real-analytic, and **strictly concave** (a strictly
concave function minus an affine one), by Lemma C.1. Its boundary and interior values:
$$\varphi(x)\to-\infty\ (x\downarrow h_{\min}-1);\qquad \varphi(h_{\min})=0-h_{\min}=|h_{\min}|>0;$$
$$\varphi(1)=a-1>0;\qquad \varphi(x)=g_a(x)-x<L-x\to-\infty\ (x\to+\infty),$$
using $h_{\min}\le-1<0$ and $g_a<L$. A strictly concave function that is negative at both ends of an interval
and positive somewhere inside has **exactly two** zeros $p_0<p_1$, is $>0$ strictly between them and $<0$
outside; and $\varphi>0$ at $h_{\min}$ and at $1$ places $p_0<h_{\min}<0<1<p_1$. Refining:
$\varphi(a)=T_q(a,a)-T_q(a,1)>0$ because $T_q(a,\cdot)$ is strictly increasing and $a>1$, so $p_1>a$; and
$p_1=g_a(p_1)\in(0,L)$ forces $p_1<L$. Likewise $\varphi(h_{\min})>0$ with $\varphi\to-\infty$ at
$h_{\min}-1$ gives $p_0\in(h_{\min}-1,h_{\min})$.

*Multipliers.* $\varphi'$ is strictly decreasing, so $\varphi'(p_0)\ge0\ge\varphi'(p_1)$. Both are strict:
if $\varphi'(p_1)=0$ then $p_1$ maximises the concave $\varphi$ and $\varphi(p_1)=0$ would force
$\varphi\le0$ everywhere, contradicting $\varphi(1)>0$; symmetrically at $p_0$. Hence
$g_a'(p_1)=1+\varphi'(p_1)<1$ and $g_a'(p_0)=1+\varphi'(p_0)>1$. Positivity $\lambda_5>0$ is
$g_a'>0$ (Lemma C.1) — equivalently, by C.2.1 below, $\lambda_5=V_a(p_1)>0$ since $V_a>0$ on $(0,L)$ for
$a>1$ (`base_monotonicity.md` §0).

*Basin.* $g_a$ is increasing with $g_a(p_0)=p_0$, $g_a(p_1)=p_1$, so it maps $(p_0,p_1)$ into itself; there
$\varphi>0$, so orbits increase and, being bounded by $p_1$, converge to a fixed point, necessarily $p_1$.
On $(p_1,\infty)$, $g_a$ maps into $(p_1,L)$ and $\varphi<0$, so orbits decrease to $p_1$. For $x<p_0$,
$\varphi<0$ and $g_a(x)<g_a(p_0)=p_0$: the orbit strictly decreases away from $p_0$ and leaves
$\mathfrak D_a$ through $h_{\min}-1$ in finitely many steps: it cannot converge to a point of
$\mathfrak D_a$, having no fixed point below $p_0$, and it cannot converge to the endpoint $h_{\min}-1$
either, since $x_n\downarrow h_{\min}-1$ would give $x_{n+1}=g_a(x_n)\to-\infty$ by Lem. C.1, contradicting
$x_{n+1}\to h_{\min}-1$. Hence $J_5=(p_0,\infty)$, an open interval containing $p_1$ and $1$. $\square$

**Corollary C.2.1 (closed form for the pentation multiplier; PROVED).** With $V_a=\ln\lambda\cdot\psi_a/\psi_a'$
the third-strip generator (B.1.1),
$$\boxed{\ \lambda_5=V_a(p_1)=\ln\lambda\cdot\frac{\psi_a(p_1)}{\psi_a'(p_1)}\ },\qquad
g_a''(p_1)=(V_aV_a')(p_1)=\lambda_5\,V_a'(p_1),$$
and more generally $g_a^{(k)}(p_1)=\bigl[(V_a\,d/dy)^{k-1}V_a\bigr](p_1)$ — the whole Taylor expansion of the
height map at its fixed point is read off the third-strip flow field. *Proof.* $g_a'=\partial_hT_q(a,\cdot)
=V_a(g_a)$ (B.1.1) and $g_a(p_1)=p_1$; then B.1.2. $\square$ *(Verified to $20$ significant digits against
`mpmath.diff` at all five $(q,a)$ pairs of §C.6, group 6 of the tests.)*

---
### C.3 The Koenigs hypotheses at $p_1$: which are verified

**Proposition C.3 (the fourth-strip Koenigs function; PROVED).** `third_strip.md` Thm. 2.2 applies to $g_a$ at
$p_1$, and `third_strip.md` Prop. 2.3 transfers verbatim to $J_5$. Hypothesis by hypothesis:

| hypothesis of Thm. 2.2 / Prop. 2.3 | for $f_{q,a}$ at $L$ (rank $3$) | for $g_a$ at $p_1$ (rank $4$) | status |
|---|---|---|---|
| map holomorphic near the fixed point | $f_{q,a}$ real-analytic on $X$ | $g_a=T_q(a,\cdot)$ real-analytic on $\mathfrak D_a$ (`third_strip.md` Prop. 2.6(2) + Lem. C.1), hence extends holomorphically to a complex neighbourhood of $p_1$ | **[PROVED]** |
| fixed point exists | Lem. 2.1 | Thm. C.2 | **[PROVED]** |
| $0<\lvert\lambda\rvert<1$ | Prop. 1.3 | $0<\lambda_5<1$, Thm. C.2 | **[PROVED]** |
| map strictly increasing on the basin (for $\psi'>0$, Prop. 2.3(ii)) | Lem. 1.1 | $g_a'>0$ on $\mathfrak D_a$, Lem. C.1 | **[PROVED]** |
| immediate basin is an open interval containing the base point | $1\in J$, Lem. 2.1 | $1\in J_5=(p_0,\infty)$, Thm. C.2 | **[PROVED]** |
| base point is **not** the fixed point ($\psi(1)\neq0$) | needs $a\neq1$ (Rem. 3.3) | automatic: $p_1>a>1$ | **[PROVED]**, *and needing no non-degeneracy hypothesis on $a$* |

Hence there is a unique $\psi_5$ holomorphic near $p_1$ with
$$\psi_5(p_1)=0,\qquad \psi_5'(p_1)=1,\qquad \psi_5\circ g_a=\lambda_5\,\psi_5, \tag{S5}$$
namely $\psi_5=\lim_n\lambda_5^{-n}(g_a^{\circ n}-p_1)$; it extends by $\psi_5(y)=\lambda_5^{-n}
\psi_5(g_a^{\circ n}(y))$ to a strictly increasing real-analytic bijection $J_5\to\psi_5(J_5)$ with
$\psi_5'>0$, and
$$\psi_5(J_5)=\bigl(-\infty,\ \lambda_5^{-1}\psi_5(L)\bigr),\qquad \psi_5(1)<0 .$$

*Proof.* The table is the hypothesis check; the construction is `third_strip.md` Thm. 2.2 + Prop. 2.3 with
$(f,L,\lambda,J)$ replaced by $(g_a,p_1,\lambda_5,J_5)$ — every step of those proofs uses only the six
properties tabulated. For the range: $\psi_5(1)<0$ since $\psi_5$ increases and $1<p_1$; for the left end,
take $y\in(p_0,p_1)$ and its backward orbit $y_{-n}=g_a^{-n}(y)\downarrow p_0$ (well defined since $g_a$ is an
increasing bijection $(p_0,p_1)\to(g_a(p_0^+),p_1)$ containing $y$ for large $n$); then
$\psi_5(y_{-n})=\lambda_5^{-n}\psi_5(y)\to-\infty$. For the right end, $g_a(x)\uparrow L$ as $x\to\infty$ with
$L\in J_5$, so $\psi_5(x)=\lambda_5^{-1}\psi_5(g_a(x))\uparrow\lambda_5^{-1}\psi_5(L)$, finite. $\square$

*(No step of Part C is [NUMERICAL]: unlike the $q\to1$ endpoint analysis of `third_strip.md` §4, the transfer
needs no new estimate. What **is** [NUMERICAL] is only the table of §C.6 — the actual values of
$p_0,p_1,\lambda_5,T^{(4)}$ — and the concavity remark C.5a.)*

### C.4 The fourth strip

**Definition C.4 (the regular fourth strip).** For $q\in(0,1]$ and $1<a<a_+(q)$,
$$\boxed{\ T^{(4)}_q(a,y):=\psi_5^{-1}\bigl(\lambda_5^{\,y}\,\psi_5(1)\bigr)\ }
\qquad\Bigl(=\psi_5^{-1}\bigl(\lambda_5^{\,y-1}\psi_5(a)\bigr)\Bigr),$$
$\lambda_5^y=e^{y\ln\lambda_5}$ being unambiguous since $\lambda_5>0$. We set $a[4{+}q]y:=T^{(4)}_q(a,y)$;
at $q=1$ this is **pentation**, $a[5]y$.

**Proposition C.4 (normalisation, recurrence, domain, range; PROVED).**

1. $T^{(4)}_q(a,0)=1$ and $\ \boxed{T^{(4)}_q(a,1)=a}$, and
   $\ \boxed{T^{(4)}_q(a,y+1)=g_a\bigl(T^{(4)}_q(a,y)\bigr)}$ for all $y$.
2. Consequently $T^{(4)}_q(a,n)=g_a^{\circ n}(1)$ for $n\in\mathbb N_0$, and in particular
   $$T^{(4)}_q(a,2)=g_a(a)=T_q(a,a)\ \ \bigl(=a\uparrow\uparrow a\text{ at }q=1\bigr)=a[5]2 ,$$
   the **fold identity** $a[n]2=a[n-1]a$ at $n=5$.
3. $T^{(4)}_q(a,\cdot)$ is defined on **all of $\mathbb R$**, is real-analytic and strictly increasing, and
   $$\operatorname{range}=(p_0,p_1),\qquad T^{(4)}_q(a,y)\uparrow p_1\ (y\to+\infty),\qquad
   T^{(4)}_q(a,y)\downarrow p_0\ (y\to-\infty).$$
4. Rank consistency: $T^{(4)}_q(a,\cdot)$ solves (R4) $\;S(y+1)=T_q(a,S(y))$, $S(0)=1$ — the rank-$4$ analogue
   of (R3), with $M_q$ replaced by $T_q$.

*Proof.* (1) $\lambda_5^0\psi_5(1)=\psi_5(1)$ gives $T^{(4)}(a,0)=1$; then
$\psi_5(T^{(4)}(y+1))=\lambda_5^{y+1}\psi_5(1)=\lambda_5\psi_5(T^{(4)}(y))=\psi_5(g_a(T^{(4)}(y)))$ by (S5),
and $\psi_5$ is injective on $J_5$ (Prop. C.3); $T^{(4)}(a,1)=g_a(1)=T_q(a,1)=a$. (2) Iterate, and
$g_a(a)=T_q(a,a)$ by Definition C.1. (3) $\psi_5(1)<0$ and $\lambda_5\in(0,1)$ give
$\{\lambda_5^y\psi_5(1):y\in\mathbb R\}=(-\infty,0)$, which lies inside
$\psi_5(J_5)=(-\infty,\lambda_5^{-1}\psi_5(L))$ because $\psi_5(L)>0$. So the definition never leaves the
range of $\psi_5$: **the domain is all of $\mathbb R$.** $y\mapsto\lambda_5^y\psi_5(1)$ is analytic and
increasing (as $\psi_5(1)<0$), and $\psi_5^{-1}$ is analytic and increasing on $\psi_5(J_5)$; the limits
follow from $\lambda_5^y\psi_5(1)\to0=\psi_5(p_1)$ and $\to-\infty$. (4) is (1) rewritten. $\square$

> *(2026-08-27: the domain/range trade below is exactly what forbids concavity at rank 4 — a strictly increasing
> flow with bounded range cannot be concave on $\mathbb R$, `pentation_concavity.md` Thm. 2.1.)*

**Remark C.4a (the domain/range trade at rank $4$).** The third strip has a **bounded domain**
$(h_{\min},\infty)$ and an unbounded-below range that exits the carrier at finite backward height; the fourth
strip has an **unbounded domain** $\mathbb R$ and a **bounded range** $(p_0,p_1)$. The singularity has not
disappeared — it has become the repelling fixed point $p_0$, approached only as $y\to-\infty$. This is the
structural signature of iterating a map with *two* fixed points instead of one: $p_1$ and $p_0$ are the two
ends of the fourth strip.

---
### C.5 The height derivative of the fourth strip

**Proposition C.5 (the fourth strip is an autonomous flow; PROVED).** On $\mathbb R$,
$$\boxed{\ \partial_yT^{(4)}_q(a,y)=V^{(5)}\bigl(T^{(4)}_q(a,y)\bigr),\qquad
V^{(5)}:=\ln\lambda_5\cdot\frac{\psi_5}{\psi_5'}\ \text{ on }J_5,}$$
and $\partial_y^{\,k}T^{(4)}=\bigl[(V^{(5)}d/dy)^{k-1}V^{(5)}\bigr](T^{(4)})$; $V^{(5)}$ is the unique
solution of the Julia equation $V^{(5)}\circ g_a=g_a'\cdot V^{(5)}$ analytic at $p_1$ with
$(V^{(5)})'(p_1)=\ln\lambda_5$. Since $\ln\lambda_5<0$, $\psi_5<0$ on $(p_0,p_1)$ and $\psi_5'>0$, we get
$V^{(5)}>0$ on $(p_0,p_1)$ and hence $\partial_yT^{(4)}>0$ — the analytic proof that pentation increases in
its height. *Proof.* Verbatim `third_strip_order.md` Prop. 2.1 with $(\psi,\lambda,f,J)\to
(\psi_5,\lambda_5,g_a,J_5)$: differentiate $\psi_5(T^{(4)}(y))=\lambda_5^y\psi_5(1)$ and divide by
$\psi_5'>0$. $\square$

> **Resolved 2026-08-27, negatively** (`pentation_concavity.md`, card 87e2dad6). $T^{(4)}_q(a,\cdot)$ is **not**
> concave on $\mathbb R$: it is a strictly increasing bijection $\mathbb R\to(p_0,p_1)$, and a concave function
> bounded below on all of $\mathbb R$ is constant (op. cit. Thm. 2.1). It is an S-curve: strictly concave on a
> half-line $(y^*,\infty)$ with $T''(y^*)=0$ (Prop. 3.2), strictly convex at $\{y^*-n:n\ge1\}$ and at points
> arbitrarily close to $-\infty$ (Prop. 3.3), $\partial_yT^{(4)}\to0$ at both ends, growth-rate peak at an
> inflection (Cor. 3.4) — all [PROVED]. Uniqueness of the inflection is [OPEN] (Q. 7.1). The [NUMERICAL]
> observation in the remark below stands but does not extrapolate: the 25 sample points of §C.6 all have
> $y\in[0.5,3]$, whereas $y^*\in[-1.63,-0.96]$ on every pair tested. The comparison "exactly as tetration is"
> is withdrawn: tetration is concave on its whole domain (`third_strip_order.md` Thm. 3.1), pentation is not.

**Remark C.5a (the second derivative: the sign machinery *flips*, and gives nothing — [OPEN]/[NUMERICAL]).**
At rank $3$ the sign of $T_q''$ was settled by the telescoping Lem. 3.0 of `third_strip_order.md`,
$\eta'(y)=1-\sum_{n\ge0}\frac{f''(y_n)}{f'(y_n)}\eta(y_n)$, whose summands had a **constant** sign because
$f_{q,a}$ is **convex** ($f''>0$). The rank-$4$ map $g_a$ is **concave** ($g_a''<0$, Lem. C.1), so with
$\eta_5=\psi_5/\psi_5'$ the same telescoping reads
$$\eta_5'(y)=1-\sum_{n\ge0}\frac{g_a''(y_n)}{g_a'(y_n)}\,\eta_5(y_n),\qquad y_n=g_a^{\circ n}(y),$$
and on $(p_0,p_1)$ one has $\eta_5<0$, $g_a''<0$, $g_a'>0$, so every summand is **positive** and only
$\eta_5'<1$ follows — the reverse of Thm. 3.1 there, and no sign. So
$$\partial_y^2T^{(4)}=\ln^2\!\lambda_5\,(\eta_5\eta_5')(T^{(4)})$$
has the sign of $-\eta_5'$, and *whether $T^{(4)}_q(a,\cdot)$ is concave is* **[OPEN]**. **[NUMERICAL]:**
$\partial_y^2T^{(4)}<0$ at every one of the $25$ sample points of §C.6 (5 pairs $\times$ 5 heights), i.e.
pentation looks strictly concave, exactly as tetration is; group 7 of the tests.

> *(2026-08-27: in the $T^{(4)}$ table below, $\partial_y^2T^{(4)}<0$ at every tabulated height only because every
> tabulated height lies **above** the inflection $y^*\approx-1$; see `pentation_concavity.md` §6.)*

### C.6 Numerics [NUMERICAL]

`tests/test_tetration_derivatives.py` groups 5–7, mpmath at $40$ dps, $\psi_5$ built by the Koenigs harness of
`tests/test_third_strip.py` applied to $g_a$ at $p_1$ (Schröder series of order $8$, switching threshold
$10^{-4}$, $g_a^{-1}(z)=\ln(\psi_a(z)/\psi_a(1))/\ln\lambda$ on $(0,L)$ and $g_a^{-1}(z)=g_a^{-1}(f_{q,a}(z))-1$
below).

**The requested grid, corrected.** The card asks for $a\in\{1.2,1.3\}$ at $q\in\{0.5,1\}$. But
$a_+(0.5)=1.19213425165\ldots$, so **both $1.2$ and $1.3$ lie outside regime (A) at $q=0.5$** (there
$C_q(a)>1/e$ and $f_{q,a}$ has *no real fixed point*: the deformed Kneser regime, out of scope). The table
therefore keeps $a\in\{1.2,1.3\}$ at $q=1$ (where $a_+(1)=e^{1/e}=1.4446679$), substitutes
$a\in\{1.10,1.15\}$ at $q=0.5$, and adds $q=0.75$ (where $a_+(0.75)=1.30500885$) at the requested $a=1.2$.

| $q$ | $a$ | $L$ | $\lambda$ | $h_{\min}$ | $p_0$ | $p_1$ | $\lambda_5$ | $g_a'(p_0)$ |
|---|---|---|---|---|---|---|---|---|
| $0.5$ | $1.10$ | $1.285368681$ | $0.6722828932$ | $-2.95662568$ | $-3.946336149$ | $1.10831154706$ | $0.07487851912$ | $81.566413$ |
| $0.5$ | $1.15$ | $1.581163612$ | $0.7900795758$ | $-2.62946310$ | $-3.618300496$ | $1.17060805498$ | $0.11728255320$ | $69.704476$ |
| $0.75$ | $1.20$ | $1.426406668$ | $0.5629582280$ | $-1.63078835$ | $-2.432759504$ | $1.22974288124$ | $0.12002167672$ | $8.2496309$ |
| $1$ | $1.20$ | $1.257734541$ | $0.2293121196$ | $-1$ | $-1.410907118$ | $1.21579636925$ | $0.06206815205$ | $5.3592876$ |
| $1$ | $1.30$ | $1.470988960$ | $0.3859349366$ | $-1$ | $-1.481192521$ | $1.34968736271$ | $0.11850547560$ | $5.0016250$ |

Every row confirms Thm. C.2: $a<p_1<L$, $h_{\min}-1<p_0<h_{\min}$ (classically $p_0\in(-2,-1)$),
$0<\lambda_5<1$, $g_a'(p_0)>1$. $\lambda_5=V_a(p_1)$ (Cor. C.2.1) agrees with `mpmath.diff` to $\ge20$ digits.

$T^{(4)}_q(a,y)$ (all rows strictly increasing in $y$, all $<p_1$, all with $\partial_y^2T^{(4)}<0$):

| $q$ | $a$ | $y=0.5$ | $y=1$ | $y=1.5$ | $y=2$ | $y=3$ |
|---|---|---|---|---|---|---|
| $0.5$ | $1.10$ | $1.078099273004$ | $1.1$ | $1.1060338372132$ | $1.1076880250135$ | $1.1082648521011$ |
| $0.5$ | $1.15$ | $1.110889283911$ | $1.15$ | $1.1635319532651$ | $1.1681825502048$ | $1.1703234676135$ |
| $0.75$ | $1.20$ | $1.145611638402$ | $1.2$ | $1.2193647477108$ | $1.2261384844346$ | $1.2293097704521$ |
| $1$ | $1.20$ | $1.154659025968$ | $1.2$ | $1.2118237528992$ | $1.2148043086103$ | $1.2157347484254$ |
| $1$ | $1.30$ | $1.212546163935$ | $1.3$ | $1.3322628945023$ | $1.3436499710149$ | $1.3489697300501$ |

**Checks (worst case over the five heights, per row).**

| $q$ | $a$ | $\lvert T^{(4)}(y{+}1)-g_a(T^{(4)}(y))\rvert$ | $\bigl\lvert\partial_yT^{(4)}-\ln\lambda_5\,\psi_5(T^{(4)})/\psi_5'(T^{(4)})\bigr\rvert$ | $\lvert T^{(4)}(a,2)-g_a(a)\rvert$ |
|---|---|---|---|---|
| $0.5$ | $1.10$ | $4.4\cdot10^{-39}$ | $1.7\cdot10^{-35}$ | $6.5\cdot10^{-38}$ |
| $0.5$ | $1.15$ | $7.4\cdot10^{-39}$ | $1.8\cdot10^{-35}$ | $2.3\cdot10^{-37}$ |
| $0.75$ | $1.20$ | $1.2\cdot10^{-38}$ | $3.6\cdot10^{-35}$ | $2.6\cdot10^{-37}$ |
| $1$ | $1.20$ | $9.2\cdot10^{-40}$ | $6.8\cdot10^{-36}$ | $5.4\cdot10^{-39}$ |
| $1$ | $1.30$ | $1.7\cdot10^{-39}$ | $1.8\cdot10^{-35}$ | $6.6\cdot10^{-38}$ |

(The derivative column is limited by `mpmath.diff` on $T^{(4)}$ and on $\psi_5$, not by the construction.)
Also checked: $T^{(4)}(a,1)=a$ to $<2\cdot10^{-36}$ on every row.

---
### C.7 The selection theorem transfers verbatim

**Theorem C.7 (Koenigs–Bohr–Mollerup at rank $4$; PROVED).** Fix $q\in(0,1]$ and $1<a<a_+(q)$; let
$J_5,\psi_5,\lambda_5,p_1$ be as in §C.2–C.3. Let $I\subseteq\mathbb R$ be an interval with $I+1\subseteq I$
and $0\in I$, and let $S:I\to J_5\setminus\{p_1\}$ be **any** continuous solution of
$$S(y+1)=g_a\bigl(S(y)\bigr)\quad(y\in I),\qquad S(0)=1. \tag{R4}$$
Write $u_5(y):=\ln\lvert\psi_5(S(y))\rvert$. Then:

1. **(Structure.)** $u_5(y+1)=u_5(y)+\ln\lambda_5$; equivalently $\psi_5(S(y))=\lambda_5^ye^{p(y)}\psi_5(1)$
   with $p$ $1$-periodic, $p(0)=0$, and $\operatorname{sign}\psi_5(S)\equiv-1$. Conversely every such $p$ with
   $\lambda_5^ye^{p(y)}\psi_5(1)\in\psi_5(J_5)$ defines a solution — and at rank $4$ that proviso is
   **automatic**, since the left-hand side is always negative and $(-\infty,0)\subset\psi_5(J_5)$
   (Prop. C.3). So the rank-$4$ wobble family is unconstrained on all of $\mathbb R$, unlike rank $3$, where
   the domain condition binds at $h_{\min}$.
2. **(Selection, length $>1$.)** If $u_5$ is convex **or** concave on some $J'\subseteq I$ with $|J'|>1$, then
   $p\equiv0$ and $S=T^{(4)}_q(a,\cdot)$.
3. **(Selection, length exactly $1$.)** Likewise on a closed $[c,c+1]\subseteq I$ if $u_5$ is in addition
   differentiable at $c$ or at $c+1$.
4. **(Equivalences.)** $p\equiv0\iff u_5$ affine $\iff$ convex on $I$ $\iff$ concave on $I$ $\iff$ convex on
   some interval of length $>1$ $\iff$ convex on $[B,\infty)$.

**Corollary C.7.1 (selection form).** *For $q\in(0,1]$ and $1<a<a_+(q)$, the regular fourth strip
$T^{(4)}_q(a,\cdot)$ is the unique continuous solution of (R4) with values in the immediate basin $J_5$ and
$\neq p_1$ whose Koenigs coordinate $y\mapsto\ln\lvert\psi_5(S(y))\rvert$ is convex — equivalently concave,
equivalently affine — on some interval of length $>1$.* It is real-analytic with $T^{(4)}(a,1)=a$.

*Proof.* The proof of `third_strip.md` Thm. 3.1 is reproduced with $(f,L,\lambda,\psi,J,a)$ replaced by
$(g_a,p_1,\lambda_5,\psi_5,J_5,\ \cdot\ )$. It uses exactly five inputs, and all five are established above:
(i) $\psi_5\circ g_a=\lambda_5\psi_5$ — (S5), Prop. C.3; (ii) $\psi_5$ strictly increasing and injective on
$J_5$ with its **only** zero at $p_1$ — Prop. C.3; (iii) $\lambda_5>0$, so that $y\mapsto\lambda_5^{-y}w(y)$
is $1$-periodic and $\ln|\cdot|$ may be taken — Thm. C.2; (iv) $\psi_5(1)\neq0$, i.e. the base point is not
the fixed point — here **automatic**, since $p_1>a>1$ (Thm. C.2), so no non-degeneracy hypothesis on the base
is needed, whereas at rank $3$ the base $a=1$ has to be excluded by hand (`third_strip.md` Rem. 3.3). *(This
is a simplification of the hypothesis list, not of the window: Part C already assumes $1<a<a_+(q)$, so $a=1$
is outside its scope regardless.)*; (v) `wobble_selection.md` Lem. 1.1 — *a $1$-periodic function
convex on an interval of length $>1$ is constant* — an external lemma about periodic functions, with no
dependence on the strip. $\square$

**Remark C.7a (what is genuinely new, and what is not).** (i) The mechanism is not new: it is Koenigs
linearization plus Lem. 1.1, applied one level up. (ii) What *is* new is that the level-up is **legitimate**:
Thm. C.2 shows the height map $g_a$ of the *third* strip is itself a map of the kind the third-strip theory
takes as input — analytic, increasing, with an attracting fixed point of positive multiplier and a marked
point in the immediate basin. So the construction is **self-propagating**: writing $g^{(4)}_a(y)
:=T^{(4)}_q(a,y)$ one may ask the same questions at rank $5$. (iii) The **hypothesis list** shortens on the way up:
the non-degeneracy condition that rank $3$ must impose by hand (exclude $a=1$, `third_strip.md` Rem. 3.3) is
automatic at rank $4$, because the marked point $1$ is separated from $p_1$ by $a$ (item (iv) of the proof).
*This is a simplification of the hypotheses, not an enlargement of the window* — Part C assumes
$1<a<a_+(q)$ throughout, so $a=1$ is out of scope either way (referee round 1, C-4). The same is true of the
domain proviso in C.7(1), which binds at rank $3$ and is vacuous at rank $4$. (iv) One tool *degrades*: the convexity of $f_{q,a}$ that
drove `third_strip_order.md` §3 becomes the **concavity** of $g_a$, and the sign of $\partial_y^2T^{(4)}$
becomes [OPEN] (Rem. C.5a). *(2026-08-27: resolved negatively — not concave; the open question is now uniqueness of the inflection of the fourth strip, equivalently whether $\eta_5'$ has a single zero on $(p_0,p_1)$ / $V^{(5)}$ is unimodal, `pentation_concavity.md` Q. 7.1.)*

### C.8 $2[5]2=4$, and the regime

**Remark C.8 (the fold identity, and why base $2$ is out of scope).** The fold pattern $a[n]2=a[n-1]a$
(`DEFINITIONS.md` §2 rank convention) gives, at $n=5$, $a[5]2=a[4]a=a\uparrow\uparrow a$, which Prop. C.4(2)
reproduces inside the framework as $T^{(4)}_q(a,2)=g_a(a)=T_q(a,a)$. At $a=2$,
$$2[5]2=2[4]2=2\uparrow\uparrow2=2^2=4 ,$$
one instance of the base-$2$ collapse $2[r]2=4$ that holds at **every** rank $r$ (it is $2+2=2\cdot2=2^2=
{}^22=4$). **This identity is not a statement about $T^{(4)}_q$.** For every $q\in(0,1]$,
$$\boxed{\ a_+(q)<2\ }\qquad\text{[PROVED]},$$
because $C_q(a)=\alpha_q(a-1)+\ln a$ is strictly increasing in $a$ ($\partial_aC_q=\alpha_q+1/a>0$,
$\alpha_q=(1-q)/q\ge0$), $C_q(a_+(q))=1/e$ by definition (`DEFINITIONS.md` §7.1), and
$C_q(2)=\alpha_q+\ln2\ge\ln2=0.693\ldots>1/e=0.367\ldots$; numerically
$a_+(0.25)=1.09298805$, $a_+(0.5)=1.19213425$, $a_+(0.75)=1.30500885$, $a_+(1)=e^{1/e}=1.4446679$.
So $a=2$ lies **outside regime (A)** at every $q$: $f_{q,2}$ has no real fixed
point, there is no $\lambda$, no $\psi$, no $T_q(2,\cdot)$ — hence no height map $g_2$, no $p_1$, and no
fourth strip at base $2$. The tower $2\uparrow\uparrow n$ diverges, and so would any height map built on it.
The identity $2[5]2=4$ therefore holds **only** as an integer-height identity, evaluated by the recursion
$a[n]2=a[n-1]a$ — exactly as `super_root_path.md` Prop. 2.2 holds at $a=2$ "where the Koenigs harness is
unavailable". Everything else in Part C requires $1<a<a_+(q)$, i.e. a base close enough to $1$ that the
tower converges.

**Remark C.8a (the other half of the window, $e_q<a<1$: out of scope).** There $T_q(a,\cdot)$ is strictly
**decreasing** on all of $\mathbb R$ with range $(L,\infty)$, so $g_a$ is a decreasing map of $\mathbb R$ onto
$(L,\infty)$; $\varphi=g_a-\mathrm{id}$ is strictly decreasing, so there is exactly **one** fixed point $p_1$,
and $\lambda_5=g_a'(p_1)=V_a(p_1)<0$. That is the rank-$4$ analogue of regime (B) — orientation-reversing —
where `third_strip.md` §7.2 shows *no real continuous solution* exists unless a mandatory phase is admitted.
Whether $|\lambda_5|<1$ there, and what the correct complex/$\cos^2$ substitute is, is **[OPEN]** and not
treated here.

---

## D. Summary of what is proved, and under what hypotheses

| # | statement | where | label |
|---|---|---|---|
| 1 | $t_n'=t_n(t_{n-1}'\ln x+t_{n-1}/x)$ | Prop. A.1 | **[PROVED]** |
| 2 | $(x^x)^{(n)}=x^x\mathcal B_n(g',\dots,g^{(n)})$, $g=x\ln x$, with the explicit partition form (A2b) | Prop. A.2 | **[PROVED]** (sympy-checked $n\le8$) |
| 3 | those values at $x=1$ are the Lehmer–Comtet numbers / OEIS A005727, Comtet p. 139 | Cor. A.2.1 | **[CITED-unverified]** (oeis.org HTTP 403; Comtet not accessed) — *not load-bearing* |
| 4 | $t_n^{(m)}=t_nP_{n,m}$, $P_{n,m}\in\mathbb Z[\ln x,1/x,t_2,\dots,t_{n-1}]$ (no positive power of $x$), $\deg_{\ln x}P_{n,m}=m(n-1)$ exactly with leading coeff. $(t_2\cdots t_{n-1})^m$, and $\deg_{t_k}P_{n,m}\le m$ | Thm. A.3(1)–(4) | **[PROVED]** |
| 4a | $t_n^{(m)}=t_n(t_2\cdots t_{n-1})^m(\ln x)^{m(n-1)}(1+O(1/\ln x))$, with explicit constant | Thm. A.3(5) | **[PROVED]** (corrected in round 1, A-1) |
| 5 | explicit $t_3',t_3'',t_3'''$ | §A.4 | **[PROVED]** (sympy-checked) |
| 6 | $A_{n+1}=y_n\Phi_q'(a)/\Phi_q'(y_{n+1})+f'(y_n)A_n$, $A_0=0$; $A_n>0$; $A_n\to\partial_aL$; $=$ (A1) at $q=1$ | Prop. A.5 | **[PROVED]** |
| 7 | height derivative $=$ flow field; higher orders; wobble; $q=1$ linear recursion | §B.1 | **[PROVED]**, all **cited** |
| 8 | base derivative $=\int_0^hD\,E$; positivity proved on four sub-cases, computer-assisted at **15** bases ($4$ classical bases **conditional**), **[OPEN]** in general, **false** for $h<0$ | §B.2 | as tabulated, all **cited** |
| 8a | $f_{q,a}:\mathbb R\to X$ is a real-analytic increasing bijection with inverse $\Phi_q/\Phi_q(a)$ on all of $X$; $g_a(x+1)=f_{q,a}(g_a(x))$ on all of $\mathfrak D_a$ | Lem. C.0 | **[PROVED]** (added in round 1, C-2) |
| 8b | $h_{\min}\le-1$, with equality iff $q=1$; Part C's sources extend from $q\in(0,1)$ to $q\in(0,1]$ | §C.0 preamble | **[PROVED]** (added in round 1, C-1/C-3) |
| 9 | $g_a$ extends real-analytically to $(h_{\min}-1,\infty)$, strictly increasing and strictly concave | Lem. C.1 | **[PROVED]** |
| 10 | $g_a$ has exactly two fixed points: $p_1\in(a,L)$ with $0<\lambda_5<1$, $p_0\in(h_{\min}-1,h_{\min})$ with $g_a'(p_0)>1$; $J_5=(p_0,\infty)$ | Thm. C.2 | **[PROVED]** |
| 11 | $\lambda_5=V_a(p_1)=\ln\lambda\cdot\psi_a(p_1)/\psi_a'(p_1)$; $g_a^{(k)}(p_1)=[(V_a\partial)^{k-1}V_a](p_1)$ | Cor. C.2.1 | **[PROVED]** |
| 12 | all six Koenigs hypotheses hold for $(g_a,p_1)$; $\psi_5$ exists, is increasing on $J_5$, $\psi_5(J_5)=(-\infty,\lambda_5^{-1}\psi_5(L))$ | Prop. C.3 | **[PROVED]** (none [NUMERICAL]) |
| 13 | $T^{(4)}_q(a,y)=\psi_5^{-1}(\lambda_5^y\psi_5(1))$: $T^{(4)}(a,0)=1$, $T^{(4)}(a,1)=a$, $T^{(4)}(a,y+1)=g_a(T^{(4)}(a,y))$, $T^{(4)}(a,2)=T_q(a,a)$; domain $\mathbb R$, range $(p_0,p_1)$ | Def. C.4, Prop. C.4 | **[PROVED]** |
| 14 | $\partial_yT^{(4)}=\ln\lambda_5\cdot\psi_5(T^{(4)})/\psi_5'(T^{(4)})>0$; all orders $(V^{(5)}\partial)^{k-1}V^{(5)}$ | Prop. C.5 | **[PROVED]** |
| 15 | $T^{(4)}_q(a,\cdot)$ is **not** concave on $\mathbb R$; strictly concave exactly on a half-line $(y^*,\infty)$, convex arbitrarily far to the left | Rem. C.5a $\to$ `pentation_concavity.md` Thm. 2.1, Props. 3.2–3.3, Cor. 3.4, Thm. 4.4 | **[PROVED]** (uniqueness of $y^*$: **[OPEN]**, Q. 7.1) |
| 16 | selection: Koenigs-convexity on an interval of length $>1$ picks $T^{(4)}$; no non-degeneracy hypothesis on $a$ is needed, and the wobble proviso is automatic | Thm. C.7, Cor. C.7.1 | **[PROVED]** |
| 17 | numerics: $p_0,p_1,\lambda_5,T^{(4)}$, recurrence and derivative residuals $\le4\cdot10^{-35}$ | §C.6 | **[NUMERICAL]** |
| 18 | $2[5]2=4$ as the fold identity; base $2$ outside regime (A) at every $q$ | Rem. C.8 | **[PROVED]** (both halves) |
| 19 | the case $e_q<a<1$ at rank $4$ ($\lambda_5<0$) | Rem. C.8a | **[OPEN]**, out of scope |

## E. Open questions

1. **Concavity of the fourth strip.** Is $\partial_y^2T^{(4)}_q(a,\cdot)<0$ on $\mathbb R$? Equivalently
   $\eta_5'>0$ on $(p_0,p_1)$. Rem. C.5a shows the rank-$3$ telescoping gives the wrong sign; a different
   argument is needed. [NUMERICAL] evidence: yes, at all 25 sample points.
2. **Does no finite order select at rank $4$ either?** `third_strip_order.md` Thm. 5.1 rests on the pure
   exponential behaviour near the attracting fixed point, which $T^{(4)}$ shares near $p_1$; the proof should
   transfer. Not carried out here.
3. **Base-monotonicity at rank $4$.** Is $a\mapsto T^{(4)}_q(a,y)$ increasing? Note $\partial_ap_1$ and
   $\partial_a\lambda_5$ are computable from Cor. C.2.1 by implicit differentiation, so the rank-$4$ analogue
   of `super_root_path.md` Prop. 2.7 (the fixed-point end) should be within reach even though the rank-$3$
   statement (O1) is still open in general.
4. **Rank $4+q$ and beyond.** Rem. C.7a(ii): the construction is self-propagating. Does the tower of strips
   $T^{(r)}$ built this way agree with any of the interpolations of `deformed_hierarchy.md`?

---

## F. Numerical verification

`tests/test_tetration_derivatives.py` (mpmath at $40$ dps + sympy; reuses the `Koenigs` harness and the
regime data of `tests/test_third_strip.py`; $63$ s). Groups:

1. **Prop. A.1** — $t_n'=t_n(t_{n-1}'\ln x+t_{n-1}/x)$ against `mpmath.diff` at $n\le5$,
   $x\in\{0.7,1.05,1.3,2\}$, plus the explicit $t_2',t_3'$.
2. **Prop. A.2 / Cor. A.2.1** — (A2a) symbolically at $j\le11$; the complete-Bell form (A2) against
   `sympy.diff` at $n\le8$; the partition form (A2b) at $n\le5$; the twelve Lehmer–Comtet values.
3. **Thm. A.3 / §A.4** — $P_{n,m}$ built in the differential ring by (A3) for $2\le n\le4$, $m\le4$,
   checked symbolically against $t_n^{(m)}/t_n$ ($m\le3$), with $\deg_{\ln x}=m(n-1)$ and leading coefficient
   $(t_2\cdots t_{n-1})^m$; **A.3(1)** — the generators of every $P_{n,m}$ lie in $\{\ell_x,u\}\cup\{t_k\}$,
   no positive power of $x$; **A.3(4)** — $\deg_{t_k}P_{n,m}\le m$ per generator, and the counterexample
   $t_2\ell_x\subset P_{3,1}$ to the equality strengthening; **A.3(5)** — the bound
   $\lvert P_{n,m}/\Lambda_{n,m}-1\rvert\le C_{n,m}/\ln x$ at $x=3,10,100$; the closed forms for
   $P_{3,1},P_{3,2}$ and the $P_{3,3}$ leading coefficient.
4. **Prop. A.5** — (A4) against central differences ($\varepsilon=10^{-12}$) of the Koenigs $T_q(a,n)$ for
   $n\le6$ at all five $(q,a)$ pairs, positivity of every $A_n$, and $A_n\to\partial_aL$ to $10^{-20}$
   relative after $400$ steps.
5. **B.1.1** — $\partial_hT_q(a,h)=V_a(T_q(a,h))$ at $h\in\{-0.5,0,0.25,0.5,1,1.7,3\}$ for all five pairs
   ($35$ points, agreement $<10^{-28}$ relative).
6. **Thm. C.2 / Cor. C.2.1** — $g_a(p_i)=p_i$, $a<p_1<L$, $h_{\min}-1<p_0<h_{\min}$ (and $p_0\in(-2,-1)$,
   $h_{\min}=-1$ at $q=1$), $0<\lambda_5<1$, $\lambda_5=V_a(p_1)$ to $10^{-25}$, $g_a'(p_0)>1$,
   $g_a(h_{\min})=0$.
7. **Def. C.4 / Props. C.4, C.5** — $T^{(4)}(a,0)=1$, $T^{(4)}(a,1)=a$, $T^{(4)}(a,2)=g_a(a)=T_q(a,a)$, the
   recurrence and the flow formula at $y\in\{0.5,1,1.5,2,3\}$ (all residuals $<10^{-28}$), strict increase,
   range inside $(p_0,p_1)$, and $\partial_y^2T^{(4)}<0$ at all $25$ points ([NUMERICAL], Rem. C.5a).
8. **Referee round 1 (C-1, C-2)** — $h_{\min}\le-1$ at all five pairs, with equality **exactly** at $q=1$
   (and $e_1=1$, $e_q<1$ for $q<1$); $f_{q,a}(y)\in X$ and $\Phi_q(f_{q,a}(y))/\Phi_q(a)=y$ at
   $y\in\{-3.5,-1,-0.2,0,0.5,2.5\}$, i.e. the inverse of Lem. C.0 on all of $X$; the recursion
   $g_a(x+1)=f_{q,a}(g_a(x))$ at four points **below** $h_{\min}$, where $g_a\le0$; and the corrected
   $\lambda_5=0.120021676722192577\ldots$ at $(q,a)=(0.75,1.20)$.

### Test output

```
OK   t01_tower_recursion  --  Prop. A.1: t_n' = t_n (t_{n-1}' ln x + t_{n-1}/x) against mpmath.diff, n<=5.
OK   t02_xx_nth_derivative  --  Prop. A.2 / Cor. A.2.1: Bell form for (x^x)^(n), n<=8, and A005727 for n<=11.
OK   t03_structure_theorem  --  Thm. A.3(1)-(5): t_n^(m)=t_n P_{n,m}, deg_l=m(n-1), lead, deg_{t_k}<=m, no x^{+}.
OK   t04_deformed_a_recursion  --  Prop. A.5: (A4) vs central differences of the Koenigs T_q(a,n); limit = d_a L.
OK   t05_flow_formula  --  B.1.1: d/dh T_q(a,h) = V_a(T_q(a,h)) at 7 heights per pair (cited, checked).
OK   t06_pentation_fixed_points  --  Thm. C.2 + Cor. C.2.1: a<p_1<L, h_min-1<p_0<h_min, 0<lam_5<1, lam_5=V_a(p_1).
OK   t07_fourth_strip  --  Def. C.4 / Props. C.4, C.5: T4(0)=1, T4(1)=a, T4(y+1)=g(T4(y)), flow, T4''<0.
OK   t08_round1_fixes  --  Round 1: C-1 (h_min<=-1, = iff q=1) and C-2 (f_{q,a}: R->X bijective, recursion on D_a).

8/8 test groups passed.
```
