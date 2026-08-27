# Complex rank on the first two strips: branch points, the principal domain $D(a,b)$, the monodromy dichotomy, and the corner-free points

> *Definitions and notation:* `theorems/DEFINITIONS.md` — this file uses $\mathcal L_2=\mathcal L_2^{\mathrm{full}}=\{(a,b)\in X^2:a^b=ab\}$, the **full** zero set (both branches and the line $b=1$).

**Card:** 97c1d019 · **Date:** 2026-08-26 · **Author:** opus-complexrank-thm
**Proves:** the candidate statement (a)–(d) of `research/feasibility_complex_rank.md` §7 (card 946b86ef, verdict GO).
**Sources.** `research/feasibility_complex_rank.md` (all; T1–T9, the two recorded corrections in its §0, and the
numerics of its §§2–5), `theorems/characterization.md` §1 (the loci $\mathcal L_1,\mathcal L_2$),
`theorems/no_go.md` §2–§3 (hypothesis (T), the tangent maps $L_u,R_v$, Theorem 1, Rem. 3.1–3.2),
`theorems/rank_velocity.md` §1 (one-sided derivatives — **cited, not reproved**), §2 (Lemma 2.5:
$\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$), §3 (the corner in velocity language),
`theorems/self_root.md` §5 (a *different* $\mathcal L_1\cap\mathcal L_2$, in $(a,n)$-coordinates — see Rem. 5.9),
Corless–Gonnet–Hare–Jeffrey–Knuth, *On the Lambert $W$ function*, Adv. Comput. Math. **5** (1996) 329–359
(`paper/refs.bib`: `corless1996`).
**Numerics.** `tests/test_complex_rank.py` (mpmath at `mp.dps = 30`, 8 groups, all passing); memo scripts
`scratch/complex_rank_{domain,monodromy,corner,figures}.py` and referee scripts `scratch/ref_cr_*.py`
reused, not duplicated. Every referee number quoted below was reproduced independently before being
quoted.
**Referee round 1 (2026-08-26).** `theorems/complex_rank_REFEREE.md` (452 lines, `scratch/ref_cr_*.py`):
headline results (Thm. 4.4, Thm. 5.6) and sharpenings (S1)–(S3) survive. This revision applies its nine
must-fixes — one broken auxiliary bound (Thm. 2.8(1)), one too-narrow imported definition (§1's
$\mathcal L_2$, propagating to four places), two wrong numerals, one over-broad "in particular"
(Thm. 4.5(3)), one circular connectivity step and one mis-described $z=0$ action (Thm. 2.8(3)), and two
label slips — and adds the referee's algebraic reduction of the second $C^2$ branch (§5.4).

**Labels.** **[PROVED]** = proof in hand (or a one-line reduction to a cited theorem) · **[NUMERICAL]** =
high-precision evidence, no proof · **[CITED]** = quoted from another file/paper, not reproved · **[OPEN]**.

---

## 0. Status in one paragraph, and three sharpenings of the memo

Everything the memo asked for is proved, and in three places the memo's statement had to be **sharpened**
before it was true. Those three are the mathematically interesting part of this file, so they come first.

**(S1) Rank $r=1$ is not a wall for the function; it is a wall for the *surface*.** The memo's T7 says
"$q=0$ is a non-isolated singularity (essential singularity of $z(q)$); rank $r=1$ is a genuine wall".
The essential singularity is a property of the Lambert *argument* $z_A(q)=\alpha p\,e^{\alpha s}$, not of
$A_q(a,b)$. In fact (Thm. 2.6) **$q\mapsto A_q(a,b)$ is analytic in a disc about $q=0$**, with an explicit
radius, and a small loop about $q=0$ returns the value to $10^{-32}$ — even though the Lambert index of
the value swings $0\to-6\to-1\to+6\to0$ around that loop, never returning to $0$ in mid-loop (Rem. 2.7). What *is* true, and is what "wall"
should mean, is Thm. 2.8: the branch points $q_k$ accumulate at $0$, so $0$ is a **non-isolated singular
point of the complete analytic function**; no punctured disc about $0$ carries a covering; the monodromy
group is infinite. It is **not** a natural boundary in the strict sense (Cor. 2.9).

**(S2) $D(a,b)$ is the domain of a *labelling*, not of a function.** On $\mathcal L_1$ the constant $C$
solves the defining identity for **every** complex $q$ (Prop. 3.1), so the analytic germ $q\mapsto A_q(a,b)$
is the constant $C$, entire. $D(a,b)$ is the exact set on which the *principal-branch formula*
$W_0(z_A)/\alpha$ still selects that solution. Hence "$2[r]2=4$ fails for $r>7/3$" means: at $q^\*=4/3$ the
value $4$ crosses the critical point $-1/\alpha$ of $\Phi_q$ and is thereafter selected by $W_{-1}$, not
$W_0$ (Thm. 3.5, Rem. 3.6). Both readings are stated; only one of them is about a function.

**(S3) The corner-free set is a curve, not a point.** The memo's T8 and the card say the two one-sided
$r$-derivatives at $r=2$ "agree iff $(a,b)\in\mathcal L_1\cap\mathcal L_2$". **False**: they agree on the
curve $\Gamma=\{L_u=R_v\}$, which strictly contains $\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ — this is
exactly the parenthetical of `rank_velocity.md` Prop. 3.2, here made explicit (Thm. 5.4, with its two components tabulated). What is true only at $(2,2)$ is that both derivatives **vanish** — which is the statement
that meets `no_go.md` Theorem 1 (Cor. 5.10). Beyond that, §5.3 is new: closed forms for the two one-sided
*second* derivatives, and the fact that the corner is $C^2$ at **exactly two** points of $(0,\infty)^2$
(point count **[PROVED (computer-assisted)]** — certified in §5.4′, Thm. 5.6g; see also Thm. 5.5 and §5.4), namely $(2,2)$ and
$(a_2,b_2)=(0.3632487581858842\ldots,\ 1.2964448947266986\ldots)$, and $C^3$ (indeed $C^\omega$) at
$(2,2)$ only — the last by the closed form $c_3=\tfrac{4(p-1)^5(2p+1)}{3p^2}\ne0=d_3$ on the second
$C^2$ branch (Thm. 5.6), so it needs no numerical input.

Nothing else in the memo needed repair; its own two recorded corrections (its §0(i): the loop about $q^\*$
for $(2,2)$ does **not** change branch; its §0(ii): $M_q$ has **no** $q^2\ln q$ term at $q=0$) are used as
stated and are re-derived here only where a proof was owed (Lem. 4.3 and Thm. 4.4 for the first,
Rem. 5.2 for the second).

---

## 1. Setting

Throughout $a,b>0$ are fixed real operands and

$$s:=a+b,\qquad p:=ab,\qquad \Phi_q(x)=(1-q)x+q\ln x,\qquad \alpha=\alpha(q)=\frac{1-q}{q}.$$

**Definition 1.1 (the two operations).** On the first strip, rank $r=1+q$, $A_q(a,b)$ is the solution $y$ of

$$\Phi_q(y)=\Phi_q(a)+\Phi_q(b)\iff \alpha y+\ln y=\alpha s+\ln p; \tag{$\mathrm{E}_A$}$$

on the second strip, rank $r=2+q$, $M_q(a,b)$ is the solution $y$ of

$$\Phi_q(y)=b\,\Phi_q(a)\iff \alpha y+\ln y=\alpha\,ab+\ln a^{\,b}. \tag{$\mathrm{E}_M$}$$

For $q\in(0,1)$, $\Phi_q$ is a strictly increasing bijection $(0,\infty)\to\mathbb R$, so each has a unique
positive solution (`rank_velocity.md` Lem. 1.1, **[CITED]**), and exponentiating $(\mathrm E_A)$,

$$ (\alpha y)e^{\alpha y}=z_A(q):=\alpha\,p\,e^{\alpha s},\qquad
A_q(a,b)=\frac{W\bigl(z_A(q)\bigr)}{\alpha},\qquad
M_q(a,b)=\frac{W\bigl(z_M(q)\bigr)}{\alpha},\ \ z_M(q):=\alpha\,a^{b}e^{\alpha ab}. \tag{1.1}$$

**Definition 1.2 (the germ, and the complete analytic function).** $\mathbf A=\mathbf A_{a,b}$ denotes the
germ at $q=\tfrac12$ of the real-analytic function $q\mapsto A_q(a,b)$ of $(0,1)$, together with its
complete analytic continuation in $q\in\mathbb C$ (a Riemann surface $\mathcal S_A\to\mathbb C$ in the sense
of Weierstrass); $\mathbf M$ likewise from $(\mathrm E_M)$. *A point is a singularity of $\mathbf A$* means:
some germ of $\mathbf A$ fails to continue there. This is the object about which "branch point", "monodromy"
and "wall" are statements; the *formula* $W_0(z_A)/\alpha$ is a **labelling** of one sheet of it, and §3
explains that the two are not interchangeable.

**Definition 1.3 (the loci).** $\mathcal L_1:=\{(a,b)\in(0,\infty)^2:\ (a-1)(b-1)=1\}$
(`characterization.md` §1), on which $a+b=ab=:C\ge4$ and necessarily $a,b>1$, $b=\tfrac a{a-1}$; and

$$\boxed{\ \mathcal L_2:=\{(a,b)\in(0,\infty)^2:\ a^{b}=ab\}\ }$$

— the **full** zero set, which is also exactly $\{R_v=0\}$ for the second-strip tangent map
$R_v(a,b)=(b-1)\ln a-\ln b$ of `no_go.md` §2 (§5.2 below).

*Warning (referee round 1, fix 2).* `characterization.md` §1 writes $\mathcal L_2$ for the **narrower** set
$\{a^{b-1}=b,\ b>1\}$, and `rank_velocity.md` Rem. 0.2 flags this exact import as a cross-file discrepancy:
"a reader importing the symbol from `characterization.md` must widen it first." The zero set of $a^b-ab$
also has a $b<1$ branch — e.g. $(4,\tfrac12)$ ($a^b=ab=2$), $(3.0517578125,\,0.8)$ ($=2.44140625$),
$(2.78950981752\ldots,\,0.95)$ ($=2.65003432664\ldots$), $(7.47674390611\ldots,\,0.2)$
($=1.49534878122\ldots$) — besides the branch $a=b^{1/(b-1)}$, $b>1$, and the line $b=1$ (where $a^1=a\cdot1$
for every $a$, and $M_q(a,1)=a$ for every generator and every $q$: `rank_velocity.md` Rem. 2.6,
`no_go.md` Rem. 3.1). Every $M$-side "iff" below is stated for the **full** set and is false for the narrow
one; the witnesses are checked in `tests/test_complex_rank.py` group 6. All of $\mathcal L_2$ is disjoint
from $\mathcal L_1$ except at $(2,2)$ (Thm. 5.7), since $\mathcal L_1$ forces $b=\tfrac a{a-1}>1$.

**Lemma 1.4 (the $u$-substitution; memo §1.1) [PROVED].** With $u:=\alpha s$ one has
$z_A=\tfrac ps\,u\,e^{u}$, and with $u:=\alpha ab$ one has $z_M=\tfrac{a^b}{ab}\,u\,e^{u}$. Hence
$z_A(q)=ue^u$ identically iff $p=s$ iff $(a,b)\in\mathcal L_1$, and $z_M(q)=ue^u$ identically iff
$a^b=ab$ iff $(a,b)\in\mathcal L_2$ — *with $\mathcal L_2$ the full zero set of Def. 1.3; the second "iff"
is false for the narrow $\{a^{b-1}=b,\ b>1\}$, e.g. at $(4,\tfrac12)$, where $a^b=ab=2$.* *Proof.* $\alpha p e^{\alpha s}=\tfrac ps\,(\alpha s)e^{\alpha s}$. $\square$

Because $(\mathrm E_A)$, $(\mathrm E_M)$ differ only in the constant on the right, **every statement below
about $\mathbf A$ has a verbatim $\mathbf M$-analogue under**

$$s\longmapsto ab,\qquad p\longmapsto a^{b},\qquad \mathcal L_1\longmapsto\mathcal L_2 . \tag{1.2}$$

We prove the $A$-statements and record the $M$-ones as corollaries.

---

## 2. (a) Branch points, their accumulation, and what "rank 1 is a wall" means

### 2.1 The branch-point formula

**Theorem 2.1 (branch points of the Lambert argument) [PROVED].** *Let $a,b>0$. Then*

1. *$z_A$ is holomorphic on $\mathbb C\setminus\{0\}$, has an essential singularity at $q=0$, and has
   exactly one zero, a simple zero at $q=1$;*
2. *$z_A(q)=-1/e$ **iff** $q=q_k$ for some $k\in\mathbb Z$, where*
   $$\boxed{\ q_k=q_k(a,b)=\frac{s}{\,s+W_k\!\bigl(-\tfrac{s}{ep}\bigr)\,},\qquad k\in\mathbb Z\ } \tag{BP-A}$$
   *and the $q_k$ are pairwise distinct, finite, and lie in $\mathbb C\setminus\{0,1\}$.*

*Proof.* (1) $\alpha(q)=(1-q)/q$ is holomorphic on $\mathbb C\setminus\{0\}$ with a simple pole at $0$ and a
simple zero at $1$; $e^{\alpha s}$ never vanishes and $p\neq0$, so $z_A=\alpha pe^{\alpha s}$ vanishes only
where $\alpha$ does, simply, at $q=1$. At $q=0$, $\alpha\sim1/q$ and $e^{\alpha s}$ has an essential
singularity (it is unbounded on $q\in(0,\varepsilon)$ and tends to $0$ on $q\in(-\varepsilon,0)$), so $z_A$
does too.

(2) Put $u=\alpha s$. By Lem. 1.4, $z_A=-1/e\iff \tfrac ps ue^u=-\tfrac1e\iff ue^{u}=-\tfrac{s}{ep}=:\zeta$.
The solution set of $ue^u=\zeta$ for $\zeta\ne0$ is *exactly* $\{W_k(\zeta):k\in\mathbb Z\}$, and these are
pairwise distinct — this is the defining property of the branches of $W$ (Corless et al. 1996 §4)
**[CITED]**. Here $\zeta=-\tfrac1e\bigl(\tfrac1a+\tfrac1b\bigr)\ne0$. Undoing $u=\alpha s$ and
$q=1/(1+\alpha)=s/(s+u)$ gives (BP-A) and injectivity of $k\mapsto q_k$ (a Möbius map is injective).

*Finiteness.* $q_k=\infty$ would need $W_k(\zeta)=-s$, i.e. $-se^{-s}=-s/(ep)$, i.e. $p=e^{\,s-1}$. But
$\ln a\le a-1$ and $\ln b\le b-1$ with equality only at $1$, so $\ln p\le s-2<s-1$: impossible for all
$a,b>0$. *Non-vanishing.* $q_k=0$ would need $W_k(\zeta)=\infty$. *$q_k\ne1$.* $q_k=1$ needs
$W_k(\zeta)=0$, i.e. $\zeta=0$. $\blacksquare$

**Corollary 2.2 ($M$) [PROVED].** By (1.2), $z_M(q)=-1/e$ iff
$$q=q^M_k=\frac{ab}{\,ab+W_k\!\bigl(-\tfrac{ab}{e\,a^{b}}\bigr)\,},\qquad k\in\mathbb Z, \tag{BP-M}$$
the $q^M_k$ being pairwise distinct and $\ne0,1$ by the same argument. Finiteness needs
$W_k\bigl(-\tfrac{ab}{ea^b}\bigr)\ne-ab$, i.e. $a^{b}\ne e^{\,ab-1}$, i.e. $b\ln a\ne ab-1$.

**Remark 2.3 (one genuine $M$-exception) [PROVED].** Since $\ln a\le a-1$, $b\ln a-ab+1\le1-b$, so
$b\ln a=ab-1$ is **impossible for $b>1$** and forces $a=1$ when $b=1$. For $b<1$ it does have solutions
(e.g. $b=\tfrac12$: $\ln a=a-2$, $a=0.15859\ldots$ or $a=3.14619\ldots$), and there exactly one $M$-branch
point escapes to $q=\infty$; this exceptional set meets $\mathcal L_2$ only at $(1,1)$ (where $ab=a^b=1$ and
$e^{ab-1}=1$). The $A$-side has **no** such exception, by the proof of Thm. 2.1. *(Referee round 1, fix 2: the
previous version excused this by "$\mathcal L_2$ lives in $b>1$", which is false for the full locus of
Def. 1.3 — the $b<\tfrac12$ region contains points of $\mathcal L_2$. The conclusion survives on its own
terms: the exceptional set meets $\mathcal L_2$ only where $ab=a^b=e^{ab-1}$, i.e. $ab=1$, i.e.
$(a,b)=(1,1)$, so no statement of §4 is affected.)*

**Proposition 2.4 (the real branch points; memo §3) [PROVED].** $-\tfrac s{ep}=-\tfrac1e(\tfrac1a+\tfrac1b)$,
so $-\tfrac s{ep}\ge-\tfrac1e\iff\tfrac1a+\tfrac1b\le1\iff(a-1)(b-1)\ge1$. Hence: on $\mathcal L_1$ the
argument is exactly $-1/e$, $W_0=W_{-1}=-1$, and $q_0=q_{-1}=q^\*:=\dfrac{s}{s-1}=\dfrac{C}{C-1}$ (a
**double** point); strictly inside the degeneracy region there are two distinct real $q_0<q_{-1}$, both
$>1$ (positivity needs $W_{-1}(\zeta)>-s$, which is exactly the strict inequality $p<e^{\,s-1}$ proved in
Thm. 2.1 — otherwise $q_{-1}$ would be negative); outside it *all* $q_k$ are non-real. All other $q_k$ ($k\ne0,-1$) come in conjugate pairs. That the
same inequality $(a-1)(b-1)\ge1$ which defines $\mathcal L_1$ in `characterization.md` §1 reappears here as
"the $W$-argument is on the real branch-cut side" is the first sign of the dichotomy of §4.

### 2.2 Accumulation at $q=0$

**Theorem 2.5 (accumulation rate) [PROVED; the $W_k$ asymptotic is CITED, the rate is confirmed NUMERICALLY].** *As $|k|\to\infty$,*

$$W_k(\zeta)=2\pi ik+\ln\zeta-\ln(2\pi ik)+o(1),\qquad\text{hence}\qquad
q_k=\frac{s}{2\pi i k}\Bigl(1+O\bigl(\tfrac{\ln|k|}{|k|}\bigr)\Bigr),\qquad
\boxed{\ |q_k|\sim\frac{s}{2\pi|k|}\ },$$

*and $\arg q_k\to\mp\pi/2$. In particular $q_k\to0$: the branch points accumulate at $q=0$, and only there
(the $q_k$ have no other finite accumulation point).*

*Proof.* The asymptotic form of $W_k$ is Corless et al. 1996 eq. (4.20) **[CITED]** (quoted in the
authors' corrected form; the published equation carries a typographical error — see
`literature/citation_verification.md` §7):
$W_k(\zeta)=L_1+2\pi ik-L_2+o(1)$ with $L_1=\ln\zeta$, $L_2=\ln(L_1+2\pi ik)$; for fixed $\zeta\ne0$ and
$|k|\to\infty$ this is $2\pi ik-\ln(2\pi ik)+\ln\zeta+o(1)=2\pi ik\bigl(1+O(\ln|k|/|k|)\bigr)$. Substituting
into (BP-A), $q_k=s/(s+W_k)=s/\bigl(2\pi ik(1+O(\ln|k|/|k|))\bigr)$, whence the boxed rate and
$\arg q_k=\arg(1/(ik))+o(1)\to\mp\pi/2$. Since $q_k\to0$ as $|k|\to\infty$, for every $\varepsilon>0$
only finitely many $q_k$ lie outside $D(0,\varepsilon)$; a set with that property has no accumulation point
other than $0$. $\blacksquare$

Measured for $(a,b)=(2,2)$, $s=4$ (memo §3.2; re-run in `tests/test_complex_rank.py` group 2):

| $k$ | 1 | 2 | 5 | 10 | 50 | 200 |
|---|---|---|---|---|---|---|
| $\lvert q_k\rvert$ | 0.532133 | 0.288120 | 0.121749 | 0.062176 | 0.012669 | 0.003179 |
| $s/(2\pi k)$ | 0.636620 | 0.318310 | 0.127324 | 0.063662 | 0.012732 | 0.003183 |
| ratio | 0.8359 | 0.9051 | 0.9562 | 0.9767 | 0.99503 | 0.998745 |

### 2.3 What the accumulation does **not** say

**Theorem 2.6 ($q=0$ is a regular point of the germ) [PROVED].** *Fix $a,b>0$ and put $w:=q/(1-q)=1/\alpha$
(a Möbius map with $w(0)=0$, $w'(0)=1$). Set $\delta:=s/2$ and $\displaystyle
M:=\Bigl|\ln\frac ps\Bigr|+\ln2$. Then for*

$$|w|\ \le\ r_0(a,b):=\min\Bigl\{\frac{\delta}{M},\ \frac{s}{4}\Bigr\}$$

*the equation $(\mathrm E_A)$, written as the fixed-point equation*

$$y=T_w(y):=s+w\,\ln\frac py, \tag{2.1}$$

*has a unique solution $y=y(w)$ in the disc $\overline D(s,\delta)$, that solution is holomorphic in $w$
there, and $y(0)=s$. Consequently $q\mapsto A_q(a,b)$ **extends holomorphically to a neighbourhood of
$q=0$**, with value $a+b$ there.*

*Proof.* Dividing $(\mathrm E_A)$ by $\alpha$ gives $y+w\ln y=s+w\ln p$, i.e. (2.1). On
$K:=\overline D(s,\delta)$ we have $|y-s|\le s/2$, so $\tfrac s2\le|y|\le\tfrac{3s}2$ and $y$ stays in the
right half-plane; the principal $\ln$ is holomorphic there and
$\bigl|\ln(p/y)\bigr|\le\bigl|\ln(p/s)\bigr|+\bigl|\ln(s/y)\bigr|\le M$: writing $y=s(1+t)$ with $|t|\le\tfrac12$,
$|\ln(s/y)|=|\ln(1+t)|\le\sum_{n\ge1}\tfrac{|t|^n}n=-\ln(1-|t|)\le\ln2$. Then
$|T_w(y)-s|=|w|\,|\ln(p/y)|\le|w|M\le\delta$, so $T_w:K\to K$; and
$|T_w'(y)|=|w|/|y|\le2|w|/s\le\tfrac12$, so $T_w$ is a contraction on $K$. Banach gives a unique fixed
point $y(w)\in K$, and $y(w)=\lim_nT_w^{\,n}(s)$ is a locally uniform limit of functions holomorphic in $w$,
hence holomorphic. $y(0)=s$ is immediate. Finally, *why the fixed point is the operation*: for real $w>0$, $T_w$ maps
$K\cap\mathbb R=[\tfrac s2,\tfrac{3s}2]$ into itself (the estimates above are real there), so by uniqueness
the fixed point $y(w)$ is real and positive; being a positive solution of $(\mathrm E_A)$ it *is*
$A_q(a,b)$, which is the unique positive solution for $q\in(0,1)$ (Def. 1.1). Hence $y\circ w$ is the
holomorphic extension of the germ. $\blacksquare$

*(The constant is not sharp and is not claimed to be; `tests/test_complex_rank.py` group 3 certifies the
conclusion directly, by continuation around loops $|q|=\rho$, rather than through $r_0$.)*

**Remark 2.7 (why the Lambert form hides this) [NUMERICAL + PROVED].** The extension of Thm. 2.6 is *not*
$W_0(z_A)/\alpha$ off the real axis: along $|q|=0.15$, $(a,b)=(2,3)$, the branch index $k$ for which
$y=W_k(z_A)/\alpha$ runs

$$0,\ -3,\ -5,\ -6,\ -5,\ -3,\ -1,\ 3,\ 5,\ 6,\ 5,\ 3$$

over twelve equally spaced arguments (group 3; corrected in referee round 1 — three entries of the
previous list were wrong, and the correction *strengthens* the point: the index never returns to $0$ in
mid-loop). The winning index is unambiguous: its residual is $\sim10^{-41}$ and the runner-up's is $O(1)$. The reason is quantitative: $\operatorname{Im}(\alpha y)\approx\operatorname{Im}(\alpha s)$ is of
size $s/|q|$, and $W_k$ has $\operatorname{Im}W_k\in\bigl((2k-1)\pi,(2k+1)\pi\bigr)$, so
$k\approx\operatorname{Im}(\alpha s)/2\pi\to\infty$. **A single Lambert branch cannot represent the germ near
$q=0$; the germ is nevertheless holomorphic there.** This is sharpening (S1) and corrects the reading of the
memo's T7. Loop test (group 3): six loops, $(a,b)\in\{(2,3),(2,2),(1.5,4),(0.7,0.4),(5,\tfrac54)\}$ with
$\rho\in[0.05,0.15]$; continuing $y$ once around $|q|=\rho$ in $400$ steps returns the start value with
$\max|\Delta|=2.33\cdot10^{-32}$ at 30 dps.

**Theorem 2.8 (the wall, correctly stated) [PROVED].** *Let $a,b>0$.*

1. *(**corrected in referee round 1**) If $|w_k|\le r_0(a,b)$ — in particular if
   $|q_k|\le\min\{r_0(a,b)/2,\ \tfrac12\}$, since then $|w_k|=|q_k|/|1-q_k|\le2|q_k|$ — then $q_k$ lies in
   the disc of Thm. 2.6, where the germ of Thm. 2.6 is holomorphic; so $q_k$ is **not** a singularity of
   that germ, and the branch point at $q_k$ lies on another sheet of $\mathcal S_A$. Since $q_k\to0$
   (Thm. 2.5) and $w(0)=0$ with $w$ continuous, all but finitely many $k$ qualify.*
2. *$q=0$ is a **non-isolated singular point of the complete analytic function** $\mathbf A$: every punctured
   disc $0<|q|<\varepsilon$ contains infinitely many branch points $q_k$, so the projection
   $\mathcal S_A\to\mathbb C$ is a branched — never an unbranched — covering over any such disc. (Note this
   is compatible with Thm. 2.6: the **principal sheet** does extend across $0$; what fails is that the
   *whole surface* never becomes an honest covering near $0$, no matter how small the disc.)*
3. *The monodromy group of $\mathbf A$ is infinite.*

*Proof.* (1) is Thm. 2.6 directly: the germ there is holomorphic on $\{|w|\le r_0\}$, and a point of
holomorphy is not a singularity. (2) is Thm. 2.5 plus the fact that each $q_k$ with $k\ne0,-1$ is a genuine
branch point of $\mathbf A$ — for such $k$, $z_A'(q_k)\ne0$ by Lem. 4.3, so Thm. 4.4 gives a transposition
there — together with the connectivity established in (3). (3) Two generators. **(i) Connectivity, via the
cut.** By Thm. 3.3 the principal-branch formula fails exactly where $z_A$ meets $(-\infty,-1/e]$, and
crossing that cut continues $W_0$ into $W_{\mp1}$ (Corless et al. 1996 §4: the curve separating $W_1$ from
$W_{-1}$ is $(-\infty,-1]$ in $W$-space, and $W_0$ borders both across the cut) **[CITED]**. Since
$z_A(q)$ does meet the cut — e.g. at any real $q$ between two consecutive real branch points, where
$z_A<-1/e$ (Prop. 2.4) — the sheets $W_{\pm1}(z_A)/\alpha$ belong to $\mathbf A$. **(ii) The $z=0$ shift.**
$z_A$ has a simple zero at $q=1$ (part (1) of Thm. 2.1), so a loop about $q=1$ that encircles no $q_k$ maps
to a single loop about $z=0$; $z=0$ is the logarithmic branch point of $W$, and its monodromy is the
**shift by one step along the chain**

$$\cdots\ \longleftrightarrow\ W_{-2}\ \longleftrightarrow\ W_{-1}\ \longleftrightarrow\ W_{1}
\ \longleftrightarrow\ W_{2}\ \longleftrightarrow\ \cdots,\qquad W_0\ \text{\bf fixed},$$

(Corless et al. 1996 §4; note $W_0(0)=0$ is regular, so the principal sheet is **not** moved — which is why
(ii) cannot by itself start the chain, and (i) is needed) **[CITED]**. The chain is infinite and the shift
has infinite order, so the monodromy group is infinite. $\blacksquare$

*Measured (group 3): at $(a,b)=(2,3)$ the radius $|q-1|=0.05$ isolates $q=1$ (the nearest branch point is
$q_0=1.113850447$), and the loop fixes $k=0$ while shifting every other sheet one step along the chain
above; $|q-1|=0.20$ encircles $q_0$ as well and gives a composite, not the $z=0$ generator.*

**Corollary 2.9 (not a natural boundary) [PROVED].** $q=0$ is *not* a natural boundary of $\mathbf A$ in the
strict sense: a natural boundary is a curve across which **no** branch continues, whereas here the principal
germ continues holomorphically *through* $q=0$ (Thm. 2.6), and $\{0\}$ is a single point, not a curve. The
correct statement is Thm. 2.8(2): $0$ is an accumulation point of branch points, hence a non-isolated
singularity of the complete analytic function and a point at which the Riemann surface, not the value, breaks
down. *Rank $r=1$ is a wall for the surface, a regular point for the operation.*

---

## 3. (b) The principal domain $D(a,b)$, the Möbius picture, and $2[r]2=4$

Throughout §3, $(a,b)\in\mathcal L_1$ and $C:=a+b=ab\ge4$; by Lem. 1.4, $z_A(q)=ue^u$ with $u=C\alpha(q)$,
and the Möbius map $u\mapsto q=\dfrac{C}{C+u}$ (inverse $u=C\tfrac{1-q}q$) carries the $u$-plane to the
$q$-plane, $u=0\mapsto q=1$, $u=+\infty\mapsto q=0$, $u=-1\mapsto q=\dfrac C{C-1}$.

**Proposition 3.1 (the germ is the constant $C$) [PROVED].** *For $(a,b)\in\mathcal L_1$ and **every**
$q\in\mathbb C\setminus\{0\}$, $y=C$ solves $(\mathrm E_A)$; consequently the germ $\mathbf A_{a,b}$ of
Def. 1.2 is the constant function $C$, which is entire in $q$, and $\mathbf A_{a,b}$ has **no** branch point
at all on that sheet.*

*(Prop. 3.1 says nothing about the other sheets: by Thm. 2.8, even on $\mathcal L_1$ the complete function
$\mathbf A_{a,b}$ has infinitely many genuine branch points $q_k$, $k\ne0,-1$, accumulating at $q=0$. What
is special about $\mathcal L_1$ is only the sheet through $(0,1)$ and its collision at $q^\*$.)*

*Proof.* $(\mathrm E_A)$ reads $\alpha y+\ln y=\alpha s+\ln p=\alpha C+\ln C$, satisfied by $y=C$. On
$(0,1)$ the solution is unique and positive, so $A_q(a,b)=C$ there; the analytic continuation of a constant
is that constant. $\blacksquare$ (This is the complex-$q$ face of `characterization.md` §1: the identity
$\Phi_q(C)=\Phi_q(a)+\Phi_q(b)$ is **linear in $\Phi_q$**, and $\Phi_q$ is *affine in $q$*, so the identity
is affine in $q$ and holds for all complex $q$ once it holds for two values — memo §1, Lean
`Hyperops.two_two_four`.)

**Definition 3.2.** $D(a,b):=\{q\in\mathbb C\setminus\{0\}:\ W_0(z_A(q))/\alpha(q)=A_q(a,b)\}^{\circ}_{(0,1)}$,
the connected component containing $(0,1)$ of the set where the **principal-branch formula** represents the
germ. Equivalently (Thm. 3.3) the component of $\{q:z_A(q)\notin(-\infty,-1/e]\}$ containing $(0,1)$.

**Theorem 3.3 ($D$ is a Möbius image of the principal Lambert region) [PROVED].** *Let
$\mathcal R_0:=\operatorname{ran}W_0=\bigl\{w:\ |\Im w|<\pi,\ \Re w>-\Im w\cot\Im w\bigr\}$ (the last
condition read as $\Re w>-1$ at $\Im w=0$) — Corless et al. 1996 §4 and Fig. 4 **[CITED]**. Then for
$(a,b)\in\mathcal L_1$*

$$\boxed{\ D(a,b)=\Bigl\{q\in\mathbb C:\ \frac{C(1-q)}{q}\in\mathcal R_0\Bigr\}
=\frac{C}{C+\mathcal R_0}\ }\qquad\text{and}\qquad A_q(a,b)\equiv C\ \text{ on }D(a,b),$$

*a simply connected domain; and $D(a,b)$ is maximal, i.e. the principal formula fails on $\partial D$ and
immediately beyond.*

*Proof.* $W_0$ is a bijection $\mathbb C\setminus(-\infty,-1/e]\to\mathcal R_0$ with $W_0(we^w)=w$ exactly
for $w\in\mathcal R_0$ (Corless et al. §4) **[CITED]**. So $W_0(z_A)/\alpha=W_0(ue^u)/\alpha=u/\alpha=C$
iff $u=C\alpha\in\mathcal R_0$. $\mathcal R_0$ is open, connected and simply connected, and Möbius maps
preserve all three; $(0,1)\ni q\Rightarrow u=C\alpha>0\subset\mathcal R_0$. On $\partial D$, $u\in\partial
\mathcal R_0$, so $z_A=ue^u\in(-\infty,-1/e]$ — the cut of $W_0$, across which $W_0$ is discontinuous. Since
the $\mathcal R_k$ tile $\mathbb C$, the components of $\{q:z_A(q)\notin(-\infty,-1/e]\}$ are precisely the
Möbius images of the $\mathcal R_k$, and $D$ is the one meeting $(0,1)$. $\blacksquare$

**Theorem 3.4 (shape: cusp, tip, inscribed disc) [PROVED; extent NUMERICAL].** *With
$\eta\in(-\pi,\pi)$ parametrising $\partial\mathcal R_0$ by $u(\eta)=-\eta\cot\eta+i\eta$:*

$$\partial D(a,b)=\Bigl\{\,q(\eta)=\frac{C}{\,C-\eta\cot\eta+i\eta\,}\ :\ \eta\in(-\pi,\pi)\Bigr\}.$$

1. *(**tip**) $\eta\to0$: $u\to-1$, $q\to q^\*=\dfrac C{C-1}$, the double branch point of Prop. 2.4.*
2. *(**cusp**) $\eta\to\pm\pi$: $-\eta\cot\eta\to+\infty$, so $q\to0$ tangentially to $\mathbb R_{>0}$ from
   both sides — a cusp at $q=0$ of exterior angle $0$.*
3. *(**inscribed disc**) $\mathcal R_0\subset\{\Re u>-1\}$ (because $-\eta\cot\eta\ge-1$ on $(-\pi,\pi)$),
   so $\Re(C+u)>C-1$ and $q=C/(C+u)$ lies in the open disc
   $\bigl|q-\tfrac{C}{2(C-1)}\bigr|<\tfrac{C}{2(C-1)}$, whose diameter is exactly the segment $[0,q^\*]$;
   $\partial D$ meets that circle only at $q=0$ and $q=q^\*$.*
4. *(**real trace**) $D(a,b)\cap\mathbb R=(0,q^\*)=\bigl(0,\tfrac{C}{C-1}\bigr)$, i.e. rank
   $r=1+q\in\bigl(1,\ 1+\tfrac{C}{C-1}\bigr)$.*

*Proof.* (1)–(3) are the displayed computations; for (3), $u\mapsto C/(C+u)$ maps the half-plane
$\{\Re u>-1\}$ onto that disc (a Möbius image of a half-plane, determined by the three boundary points
$u=-1\mapsto q^\*$, $u=-1\pm i\infty\mapsto0$). (4) $q$ real and in $D$ iff $u=C\alpha$ real and in
$\mathcal R_0\cap\mathbb R=(-1,\infty)$; $u>-1\iff C(1-q)/q>-1\iff q<C/(C-1)$ for $q>0$, and $q<0$ gives
$u<-C\le-4<-1$. $\blacksquare$ *Extent for $C=4$ (memo §2.3, group 4): $\max|\Im q|=0.3486094$ at
$\Re q\approx0.9560$; $\max\Re q=4/3$; the deviation from the disc centre is $\le2/3$ with equality only at the
two contact points.*

**Theorem 3.5 ($2[r]2=4$; the precise statement) [PROVED].** *Let $(a,b)=(2,2)$, so $C=4$, $q^\*=4/3$.*

1. *(**as a labelled operation**) $D(2,2)=\{q:4(1-q)/q\in\mathcal R_0\}$ and
   $W_0\bigl(z_A(q)\bigr)/\alpha(q)=4$ exactly on $D(2,2)$; its real trace is $q\in(0,4/3)$, i.e.*
   $$\boxed{\ 2[r]2=4\quad\text{for every real rank }r=1+q\in\bigl(1,\tfrac73\bigr),\ }$$
   *and for real $r>7/3$ the principal branch no longer returns $4$: e.g.
$A_{1.5}(2,2)=2.182420066242999\ldots$ (corrected in referee round 1; the previous $2.18239$ was a
transcription slip — its residual in $(\mathrm E_A)$ is $-3.8\cdot10^{-6}$, against $1.3\cdot10^{-16}$ for
the true value), while $W_{-1}(z_A(3/2))/\alpha(3/2)=4$ exactly.*
2. *(**as an analytic germ**) the continuation $\mathbf A_{2,2}$ is the constant $4$ on all of $\mathbb C$
   (Prop. 3.1); the failure in (1) at $r=7/3$ is a failure of the **labelling** $W_0$, not of the value.
   At $q^\*$ the value $4$ crosses the critical point $-1/\alpha(q)$ of $\Phi_q$ and is thereafter selected
   by $W_{-1}$: indeed $\Phi_{3/2}(4)=-2+\tfrac32\ln4=0.0794415\ldots=2\Phi_{3/2}(2)$, and
   $-1/\alpha(3/2)=3<4$.*
3. *(**strip-1 only**) Statement (1)–(2) concerns the first-strip operation $A_q$ at rank $1+q$, continued
   **past its own strip endpoint** $r=2$ into $r\in(2,7/3)$. It is **not** a statement about the
   second-strip operation $M_q$ at rank $2+q$. The two agree at $(2,2)$ only because
   $(2,2)\in\mathcal L_1\cap\mathcal L_2$ makes $z_M=z_A$ (Lem. 1.4), and then $M_q(2,2)\equiv4$ as well —
   a separate application of Prop. 3.1 under (1.2). For $(a,b)\ne(2,2)$ the two continuations are genuinely
   different functions of $r$ near $2$ (§5).*

*Proof.* (1) is Thms. 3.3–3.4 at $C=4$; the numerical value is memo §2.3 (group 4). (2) is Prop. 3.1 plus
Prop. 2.4 ($-1/\alpha(q^\*)=C$); the arithmetic is the display. (3) is Lem. 1.4 and §5. $\blacksquare$

**Remark 3.6 (what "the identity dies at $r=7/3$" means) [PROVED].** For $q>1$, $\Phi_q$ has an interior
maximum at $x^\*=-1/\alpha=q/(q-1)$ and is **not injective** on $(0,\infty)$, so "$A_q$" requires a branch
choice; $W_0$ selects the root **below** $x^\*$ and $W_{-1}$ the root above. On $\mathcal L_1$, $C<x^\*$ iff
$q<C/(C-1)=q^\*$. So the transition at $q^\*$ is exactly the moment the degenerate value stops being the
smaller root. This is memo T6, and it is the only sense in which $2[r]2=4$ "fails" — sharpening (S2).
**[NUMERICAL]** (memo §2.3): $509$ random $q\in D(2,2)$ give $\max|A_q(2,2)-4|=5.4\cdot10^{-30}$ at 30 dps;
six control points outside give errors $0.88$–$4.67$.

**Remark 3.7 (off the locus) [OPEN].** If $p\ne s$ then $z_A=(p/s)ue^u\ne ue^u$, the germ is non-constant,
its principal domain is still the component of $\{q:z_A(q)\notin(-\infty,-1/e]\}$ meeting $(0,1)$, but that
component is not a Möbius image of $\mathcal R_0$ and has no closed form (memo §2.4). Not pursued.

---

## 4. (c) The monodromy dichotomy

### 4.1 The local normal form of $W$ at $-1/e$

**Lemma 4.1 (fold normal form) [PROVED; equivalent to Corless et al. 1996 eq. (4.22)].** *Let
$g(w):=we^{w}$. Then $g'(-1)=0$ and $g''(-1)=e^{-1}\ne0$, so there is a function $\chi$, holomorphic and
injective on a neighbourhood of $w=-1$, with $\chi(-1)=0$, $\chi'(-1)=(2e)^{-1/2}$ and*

$$g(w)+\tfrac1e=\chi(w)^2 .$$

*Consequently, with $\psi:=\chi^{-1}$ (holomorphic near $0$, $\psi(0)=-1$, $\psi'(0)=\sqrt{2e}$), the two
branches of $W$ near $z=-1/e$ are*

$$W(z)=\psi\bigl(\pm\sqrt{z+\tfrac1e}\bigr),\qquad
W_0\ \leftrightarrow\ +\sqrt{\ },\quad W_{-1}\ \leftrightarrow\ -\sqrt{\ }\quad(z\in(-1/e,0)),$$

*and in the normalisation of Corless et al., with $\sigma_{\mathrm C}:=\pm\sqrt{2(ez+1)}=\sqrt{2e}\,\sigma$
(their $p$),*
$$W=-1+\sigma_{\mathrm C}-\tfrac13\sigma_{\mathrm C}^2+\tfrac{11}{72}\sigma_{\mathrm C}^3-\cdots,
\qquad\text{convergent for }|\sigma_{\mathrm C}|<\sqrt2\ \ (\text{i.e. }|z+\tfrac1e|<\tfrac1e),$$
*which fixes $\psi'(0)=\sqrt{2e}$ and is the exact reason the hypothesis of Thm. 4.5 reads
$|z_A+\tfrac1e|<\tfrac1e$.*

*Proof.* $g'(w)=(1+w)e^w$, $g''(w)=(2+w)e^w$, so $-1$ is a *simple* critical point. Hence
$g(w)+1/e=\tfrac{e^{-1}}2(w+1)^2\bigl(1+h(w)\bigr)$ with $h$ holomorphic, $h(-1)=0$; take
$\chi(w):=(w+1)\sqrt{e^{-1}(1+h(w))/2}$ with the branch of the square root equal to $(2e)^{-1/2}$ at
$w=-1$. Then $\chi$ is holomorphic, $\chi(-1)=0$, $\chi'(-1)=(2e)^{-1/2}\ne0$, so $\chi$ is injective near
$-1$ and $\psi=\chi^{-1}$ exists. Since $W$ inverts $g$, $W(z)=\psi(\sigma)$ where $\sigma^2=z+1/e$; the two
square roots give the two local branches, which are $W_0,W_{-1}$ because those are the two real solutions of
$we^w=z$ for $z\in(-1/e,0)$, with $W_0>-1>W_{-1}$ and $\psi$ increasing. Explicitly, putting $w=-1+v$ in
$we^w=z$ gives $(v-1)e^{v}=ez$, i.e. $2(ez+1)=v^2\bigl(1+\tfrac23v+\tfrac14v^2+\cdots\bigr)$, which is the
Corless normalisation; its radius in $\sigma_{\mathrm C}$ is set by the distance to the next branch point of $W$,
namely $z=0$, i.e. $\sigma_{\mathrm C}^2=2$. $\blacksquare$

**Corollary 4.2 (the elementary monodromy) [PROVED].** A small loop in $z$ around $-1/e$ sends
$\sqrt{z+1/e}\mapsto-\sqrt{z+1/e}$, hence exchanges $W_0\leftrightarrow W_{-1}$: the local monodromy of $W$
at $-1/e$ is the **transposition** of those two branches, and it is of order exactly $2$.

### 4.2 The critical-point criterion

**Lemma 4.3 (memo T4) [PROVED].** *For $a,b>0$,*

$$\frac{\partial z_A}{\partial\alpha}=p\,e^{\alpha s}\bigl(1+\alpha s\bigr)=0\iff\alpha=-\frac1s,
\qquad\text{and at }\alpha=-\tfrac1s:\quad z_A=-\frac{p}{e\,s}.$$

*Hence $z_A$ has a critical point **at a branch point** ($z_A=-1/e$) iff $p=s$, i.e. iff
$(a,b)\in\mathcal L_1$; and then that branch point is $q^\*=\dfrac{s}{s-1}=\dfrac{C}{C-1}$, at which
$z_A+\tfrac1e$ has a zero of order **exactly $2$**. Off $\mathcal L_1$ every $q_k$ is a **simple** zero of
$z_A+\tfrac1e$. Under (1.2): $\partial_\alpha z_M=a^be^{\alpha ab}(1+\alpha ab)=0$ at $\alpha=-1/(ab)$,
where $z_M=-a^b/(e\,ab)$, which is $-1/e$ iff $a^b=ab$ iff $(a,b)\in\mathcal L_2$ — again the **full** locus of Def. 1.3 — at
$q^{M\*}=\dfrac{ab}{ab-1}$.*

*Proof.* The displayed derivative is immediate; $\alpha=-1/s$ gives $z_A=-\tfrac ps e^{-1}$, equal to $-1/e$
iff $p=s$. Since $q\mapsto\alpha(q)$ is a Möbius map, $\alpha'(q)=-1/q^2\ne0$ on $\mathbb C\setminus\{0\}$,
so $z_A'(q)=0\iff\partial_\alpha z_A=0$. *Order exactly $2$:* on $\mathcal L_1$, $z_A=ue^u$ with $u=C\alpha$
(Lem. 1.4), and $\tfrac{d^2}{du^2}(ue^u)\big|_{u=-1}=(2+u)e^u\big|_{u=-1}=e^{-1}\ne0$; $u\mapsto q$ is a
biholomorphism near $u=-1$. *Off $\mathcal L_1$:* $z_A'(q_k)=0$ would force $\alpha(q_k)=-1/s$ and then
$z_A(q_k)=-p/(es)\ne-1/e$, contradicting $z_A(q_k)=-1/e$. $\blacksquare$

*Measured $|dz_A/dq|$ at the branch points (memo §4.3, re-run in group 5):* on $\mathcal L_1$ —
$(2,2)$: $1.3\cdot10^{-13}$; $(3,1.5)$: $1.6\cdot10^{-13}$; $(5,1.25)$: $1.5\cdot10^{-13}$ (numerically
zero at working precision); off $\mathcal L_1$ — $(2,3)$: $1.418$ and $0.332$; $(2,5)$: $3.853$ and
$0.661$; $(1.5,4)$: $0.894$ and $0.350$.

### 4.3 The dichotomy

**Theorem 4.4 (local monodromy dichotomy) [PROVED].** *Let $a,b>0$ and let $q_\bullet$ be a branch point,
i.e. $z_A(q_\bullet)=-1/e$. Consider the two germs of solutions of $(\mathrm E_A)$ that collide at
$q_\bullet$, namely $y_\pm=\psi\bigl(\pm\sqrt{z_A(q)+\tfrac1e}\bigr)/\alpha(q)$ with $\psi$ from Lem. 4.1.
Write $m$ for the order of the zero of $z_A+\tfrac1e$ at $q_\bullet$. Then:*

* *(**$m=1$**, i.e. $q_\bullet$ a **simple** zero — every $q_k$ when $(a,b)\notin\mathcal L_1$, and every
  $q_k$ with $k\ne0,-1$ when $(a,b)\in\mathcal L_1$) $\sqrt{z_A+\tfrac1e}=\sqrt{\kappa_1(q-q_\bullet)}\,(1+O(q-q_\bullet))$ is a
  genuine two-valued square root in $q$, so the monodromy of a small loop about $q_\bullet$ is the
  **transposition** $W_0\leftrightarrow W_{-1}$, of order $2$. The two colliding solutions form a single
  $2$-sheeted germ with a square-root singularity: $y_\pm(q)=y(q_\bullet)\pm c\sqrt{q-q_\bullet}+O(q-q_\bullet)$,
  $c=\psi'(0)\sqrt{\kappa_1}/\alpha(q_\bullet)\ne0$.*
* *(**$m=2$**, i.e. $q_\bullet$ a **double** zero — this happens **only** for $(a,b)\in\mathcal L_1$ and
  only at $q_\bullet=q^\*=q_0=q_{-1}$, by Lem. 4.3) $\sqrt{z_A+\tfrac1e}=\pm(q-q^\*)\sqrt{\kappa_2}\,(1+O(q-q^\*))$
  is **single-valued**, so a small $q$-loop about $q^\*$ winds **twice** about $-1/e$ in the $z$-plane, the
  transposition of Cor. 4.2 is applied twice, and the monodromy is **trivial**. Locally the two solutions
  are two *distinct single-valued holomorphic germs* meeting in value at $q^\*$: the constant $y\equiv C$
  of Prop. 3.1 and its reflection $y_-=\psi(-\sqrt{\ })/\alpha$, glued $C^0$ but not $C^1$ as a "principal
  value".*

*Together with Lem. 4.3: the monodromy of $\mathbf A_{a,b}$ about the branch point(s) $q_0,q_{-1}$ — the
only ones that can be non-simple, and the only ones that are real when they are — is trivial **iff**
$(a,b)\in\mathcal L_1$; every $q_k$ with $k\ne0,-1$ is simple and carries the transposition, on or off the
locus. Under (1.2) the same holds for $\mathbf M_{a,b}$ with $\mathcal L_2$ and
$q^{M\*}=ab/(ab-1)$.*

*Proof.* By Lem. 4.1, near $q_\bullet$ the two colliding solutions are $\psi(\pm\sigma)/\alpha$ with
$\sigma^2=z_A(q)+1/e$ — legitimate as soon as $|z_A(q)+1/e|<1/e$, which holds on a neighbourhood of
$q_\bullet$ by continuity. Write $z_A(q)+\tfrac1e=\kappa_m(q-q_\bullet)^m(1+O(q-q_\bullet))$, $\kappa_m\ne0$; $m$ is
$1$ or $2$ by Lem. 4.3 (and no higher, since the order-$2$ case has $\tfrac{d^2}{du^2}(ue^u)\ne0$ there).
For $m=1$, $\sigma$ is a two-valued square root and the loop $q_\bullet+\varepsilon e^{i\theta}$,
$\theta:0\to2\pi$, sends $\sigma\to-\sigma$, i.e. swaps the branches; $\alpha$ is holomorphic and non-zero
at $q_\bullet$ (Thm. 2.1(2)), so the swap is inherited by $y_\pm$. For $m=2$, $\sigma=\pm(q-q^\*)\sqrt{\kappa_2}(1+\cdots)$
is a holomorphic function of $q$ up to the constant sign, so each of $\psi(\pm\sigma)/\alpha$ is a
single-valued holomorphic germ at $q^\*$; the loop returns each to itself. In the $z$-plane the image of the
$q$-loop is $z_A(q_\bullet+\varepsilon e^{i\theta})+\tfrac1e\approx\kappa_2\varepsilon^2e^{2i\theta}$, which
winds twice about $0$ — this is the "double winding". The identification of $y_+$ with the constant $C$ on
$\mathcal L_1$ is Prop. 3.1. $\blacksquare$

**Theorem 4.5 (winding-number form; the global statement) [PROVED].** *Let $\Omega\subseteq\mathbb C$ be a
simply connected domain with $0,1\notin\Omega$ and $|z_A(q)+\tfrac1e|<\tfrac1e$ for all $q\in\Omega$. Put
$B:=\{q\in\Omega:z_A(q)=-1/e\}$ (a finite or discrete set). Then on $\Omega\setminus B$ the two colliding
solutions are $\psi(\pm\sigma)/\alpha$ with $\sigma^2=z_A+\tfrac1e$, and for any loop
$\gamma\subset\Omega\setminus B$*

$$\text{monodromy of }\gamma\ \text{on }\{y_+,y_-\}=\bigl(W_0\,W_{-1}\bigr)^{\,N(\gamma)},\qquad
N(\gamma)=\sum_{q_\bullet\in B}\operatorname{ord}_{q_\bullet}\!\bigl(z_A+\tfrac1e\bigr)\cdot n(\gamma,q_\bullet)
=n\bigl(z_A\circ\gamma,\,-\tfrac1e\bigr),$$

*so the monodromy is **trivial iff $N(\gamma)$ is even**. In particular, for loops inside such an $\Omega$:*

1. *a loop about a single simple branch point ($N=1$) **swaps**;*
2. *a loop about the double branch point on $\mathcal L_1$ ($N=2$) **returns**.*

**Remark 4.5a (the "loop about both" case; corrected in referee round 1) [PROVED where $\Omega$ exists;
otherwise NUMERICAL].** A previous item (3) asserted that a loop about **both** simple branch points of a
pair ($N=2$) returns, as a corollary of Thm. 4.5. That is **not** a corollary in general: a simply
connected $\Omega\ni\gamma$ enclosing both $q_0,q_{-1}$ contains the segment $[q_0,q_{-1}]$, so an
admissible $\Omega$ exists **only if** $\max_{[q_0,q_{-1}]}|z_A+\tfrac1e|<1/e$. Measured (group 5):

| $(a,b)$ | $q_0$ | $q_{-1}$ | $\max_{[q_0,q_{-1}]}\lvert z_A+\tfrac1e\rvert$ | admissible $\Omega$? |
|---|---|---|---|---|
| $(2,3)$ | 1.113850447 | 1.529542813 | 0.0735756 | yes |
| $(2,5)$ | 1.056522941 | 1.427799022 | 0.157662 | yes |
| $(1.5,4)$ | 1.131388329 | 1.367164605 | 0.0334435 | yes |
| $(1.7,4.1)$ | 1.096319362 | 1.426619311 | 0.0742099 | yes |
| $\mathbf{(10,10)}$ | **1.003999843** | **1.249555498** | $\mathbf{1.4715109}>1/e$ | **no** |

So at $(10,10)$ Thm. 4.5 says nothing about such a loop. The conclusion is nevertheless true there
**[NUMERICAL]**: the referee's rectangle $[1.0015,1.35]\times[-0.05,0.05]$, which excludes $q=1$, returns
with $|\Delta|=2.4\cdot10^{-30}$ and measured winding $n(z_A\circ\gamma,-\tfrac1e)=2$; reproduced here
(group 5) with the circle on the same real span, $|q-1.175750|=0.174250$, which likewise contains
$q_0,q_{-1}$ and excludes $q=1$. The right general
hypothesis is not the $\tfrac1e$-disc but simply that **$\gamma$ does not enclose $q=1$** (equivalently
$n(z_A\circ\gamma,0)=0$), which is what keeps the pair $\{W_0,W_{-1}\}$ invariant — it holds in all five
rows. Proving Thm. 4.5 under that weaker hypothesis is **[OPEN]** (§6.1).

*Proof.* $\sigma$ is single-valued on $\Omega\setminus B$ iff every branch of $\sqrt{z_A+1/e}$ is, iff the
divisor of zeros enclosed by $\gamma$ has even total multiplicity; and by the argument principle that total
is the winding number $n(z_A\circ\gamma,-1/e)$ (all zeros of $z_A+1/e$ in $\Omega$ lie in $B$, and $z_A$ is
holomorphic and $\ne\infty$ on $\Omega$ since $0\notin\Omega$). $\Omega$ simply connected makes $N(\gamma)$
depend only on the homology class. $\psi$ is single-valued and $\alpha$ is holomorphic and non-vanishing on
$\Omega$ ($1\notin\Omega$). $\blacksquare$

**Corollary 4.6 ($M$-analogue) [PROVED; widened in referee round 1].** Under (1.2): the monodromy of
$\mathbf M_{a,b}$ about $q^{M\*}=\dfrac{ab}{ab-1}$ is trivial **iff** $a^{b}=ab$, i.e. iff
$(a,b)\in\mathcal L_2$ **in the full sense of Def. 1.3**; off $\mathcal L_2$ each of the two branch points
$q^M_0,q^M_{-1}$ carries the transposition $W_0\leftrightarrow W_{-1}$. Thms. 4.4, 4.5 hold verbatim with
$z_M$, $\mathcal L_2$. On $\mathcal L_2$, $\mathbf M_{a,b}\equiv ab=a^b$ is constant and entire (Prop. 3.1
under (1.2)).

*This is where the widened definition earns its keep.* Stated with `characterization.md`'s narrow
$\mathcal L_2=\{a^{b-1}=b,\ b>1\}$ the "iff" is **false**: at $(4,\tfrac12)$ one has $a^b=ab=2$,
$q^{M\*}=2$, $\partial_\alpha z_M=0$ there, and the loop $|q-q^{M\*}|=0.10$ **returns**
($|\Delta|=2.8\cdot10^{-32}$, group 6) — trivial monodromy at a point outside the narrow set. Likewise
$(7.47674390611\ldots,\,0.2)$: $a^b=ab=1.49534878122\ldots$, $q^{M\*}=3.018779571\ldots$,
$|\Delta|=7.5\cdot10^{-33}$. With Def. 1.3 the dichotomy is an exact iff on the whole quadrant, so
Cor. 4.6 is now **sharper**, not merely repaired.

**Numerical confirmation [NUMERICAL]** (memo §4.2; re-run in `tests/test_complex_rank.py` groups 5–6, branch
tracking by nearest-value continuation with $N=900$–$3000$ steps, 30 dps; loop radii are stated per row,
and are chosen to keep $q=1$ outside — see Rem. 4.8 on why that matters):

| loop | verdict | $|\Delta|$ |
|---|---|---|
| $\mathbf A(2,2)\in\mathcal L_1$, $|q-\tfrac43|=0.10$, 1 turn | **RETURNS** | $2.3\cdot10^{-16}$ |
| $\mathbf A(2,2)$, $|q-\tfrac43|=0.10$, 2 turns; and $|q-\tfrac43|=0.30$ | **RETURNS** | — |
| $\mathbf A(3,\tfrac32),\ \mathbf A(5,\tfrac54),\ \mathbf A(1.2,6)\in\mathcal L_1$ about $q^\*$ | **RETURNS** | $<10^{-14}$ |
| $\mathbf A(2,3)$ about $q_0=1.113850$ (simple), $\rho=0.08$ | **SWAPS** $W_0\!\leftrightarrow\!W_{-1}$ | $5.490927-3.47447i\to5.490927+3.47447i$ |
| $\mathbf A(2,3)$ about $q_{-1}=1.529543$ (simple), $\rho=0.08$ | **SWAPS** | $1.75705\to3.779871$ |
| $\mathbf A(2,3)$ about **both** | **RETURNS** | — |
| $\mathbf A(10,10)$ about **both**, rectangle $[1.0015,1.35]\times[\pm0.05]$ (no admissible $\Omega$; Rem. 4.5a) | **RETURNS** | $2.4\cdot10^{-30}$ |
| $\mathbf A(2,5)$, $\mathbf A(1.5,4)$, $\mathbf A(1.7,4.1)$ about each simple $q_k$ | **SWAPS** (each) | — |
| $\mathbf M(2,2)$, $|q-\tfrac43|=0.10$ | **RETURNS** (identical to $A$) | — |
| $\mathbf M(4^{1/3},4)\in\mathcal L_2$ about $q^{M\*}=1.186930$ | **RETURNS** | $<10^{-14}$ |
| $\mathbf M(4,\tfrac12)\in\mathcal L_2$ (**$b<1$ branch**) about $q^{M\*}=2$ | **RETURNS** | $2.8\cdot10^{-32}$ |
| $\mathbf M(7.47674390611,0.2)\in\mathcal L_2$ (**$b<1$**) about $q^{M\*}=3.018779571$ | **RETURNS** | $7.5\cdot10^{-33}$ |
| $\mathbf M(2,3)$, $\mathbf M(2,5)$, $\mathbf M(1.7,4.1)$, $\mathbf M(1.5,4)\notin\mathcal L_2$, each simple $q^M_k$ | **SWAPS** (each) | — |

*A labelling caveat used in the tests (and only there): the transposition of Thm. 4.4 exchanges the two
sheets that meet at $-1/e$, but which mpmath **index** the second sheet carries depends on the side of the
cut, since $W_{-1}(\bar z)=\overline{W_1(z)}$ across $(-\infty,-1/e]$. So a branch point in the lower
half-plane reads as $W_0\leftrightarrow W_1$ and its conjugate as $W_0\leftrightarrow W_{-1}$; both are the
same transposition of the same two sheets. Groups 5–6 therefore test the **value** — that the loop lands on
some other Lambert sheet over the same $q$, to $10^{-20}$ — not the index. Observed for
$\mathbf M(1.5,4)$, whose branch points are the conjugate pair $1.1585472\mp0.1308226i$
($-ab/(ea^b)=-0.43598<-1/e$, Prop. 2.4 under (1.2)).*

**Remark 4.7 (the slogan) [PROVED].** *Rank-monodromy is invisible exactly where the hyperoperation is
degenerate.* Two independent proofs of the same fact are now on the table: the *dynamical* one
(Lem. 4.3 + Thm. 4.4 — the branch point is a critical point of the $W$-argument, so the covering is doubly
branched and the $\sqrt{\ }$ cancels) and the *structural* one (Prop. 3.1 — the germ is a constant, and
constants have no monodromy). They are the same statement seen from the two sides of Lem. 1.4.

**Remark 4.8 (the non-principal sheets and $q=1$) [PROVED / OPEN; corrected in referee round 1].** $z_A$
has a simple zero at $q=1$ (Thm. 2.1(1)), and $z=0$ is the *logarithmic* branch point of $W_k$ for
$k\ne0$; so $q=1$ is a logarithmic branch point of $\mathbf A$ on every non-principal sheet, and a
**regular point of the principal one** ($W_0(0)=0$; see also Thm. 5.1).

*The action is a chain shift, not the map $W_k\mapsto W_{k\mp1}$.* A previous version wrote "continuation
of $W_k$ once around $z=0$ sends $W_k\mapsto W_{k\mp1}$ for $k\ge1$ resp. $k\le-1$", which is not a
permutation ($+1\mapsto0$ and $-1\mapsto0$ collide, and $W_0$ is not in the image). The correct
description (Corless et al. 1996 §4: the curve separating $W_1$ from $W_{-1}$ is $(-\infty,-1]$, so the
branches are linked in the order $\cdots,W_{-2},W_{-1},W_1,W_2,\cdots$) is: **one loop about $z=0$ shifts
by one step along that chain, and fixes $W_0$.** The chain is infinite, so the shift has infinite order —
this is what Thm. 2.8(3)(ii) uses, and it is also why (ii) alone cannot reach the principal sheet.

*Measurement and its radius (group 3).* At $(a,b)=(2,3)$ the nearest branch point is $q_0=1.113850447$, so
$|q-1|=0.05$ **isolates $q=1$** while $|q-1|=0.20$ does not — the file's earlier quotation of a $|q-1|=0.20$
loop was measuring a composite of the $z=0$ generator with the transposition at $q_0$, not the generator.
On the isolating radius the principal sheet is fixed, and I verify directly that the induced $z$-contour
has winding number **exactly $1$** about $z=0$ ($1.0000000$ at $|q-1|=0.05$ and at $0.02$), so a single
$q$-loop realises exactly one application of the $z=0$ generator.

*One unresolved numeral* **[NUMERICAL, disputed]**. The **size** of the shift is not settled between two
independent measurements: the referee's tracker (continuing $W=\alpha y$ by Newton, $8000$ steps) reports a
**one**-step chain shift ($-1\mapsto+1$, $+1\mapsto+2$, $-2\mapsto-1$, …), which is what the classical cut
structure predicts and is therefore the value adopted above; this file's nearest-labelled-sheet tracker
reports a **two**-step shift ($-1\mapsto+2$, $+1\mapsto+3$, $-2\mapsto+1$), stably under refinement
($N=4000$ and $N=16000$ agree). The likely cause is that near $z=0$ the non-principal $W_k$ diverge
logarithmically and a nearest-value rule can lock onto the wrong sheet. Both agree on the two facts used
here — $W_0$ is fixed, and the orbits on the chain are infinite — so Thm. 2.8(3) is unaffected either way.
Resolving the step size is a small **[OPEN]** item (§6.1).

Computing the full monodromy group is **[OPEN]** and, as the memo argues, is a restatement of the branch
structure of $W$ transported through a Möbius map rather than new hyperoperation content.

---

## 5. (d) The corner at $r=2$

### 5.1 Both germs are analytic there; the $\alpha=\infty$ is apparent

**Theorem 5.1 (analyticity at the corner) [PROVED].** *Fix $a,b>0$ and set $p=ab$, $s=a+b$. Define, on
$\mathbb C\times\{\Re y>0\}$, the jointly holomorphic functions*

$$F(q,y):=(1-q)(y-s)+q\,\ln\tfrac yp,\qquad G(q,y):=(1-q)(y-p)+q\bigl(\ln y-b\ln a\bigr),$$

*so that $F(q,y)=\Phi_q(y)-\Phi_q(a)-\Phi_q(b)$ and $G(q,y)=\Phi_q(y)-b\Phi_q(a)$: these are $q$ times the
$\alpha$-forms $(\mathrm E_A)$, $(\mathrm E_M)$ of Def. 1.1, and it is exactly that factor of $q$ which
removes the pole of $\alpha$ at $q=0$ and makes $q=1$ ($\alpha=0$) an ordinary point. Then $F(1,p)=0$, $G(0,p)=0$, and*

$$\partial_yF(1,p)=\tfrac1p\ne0,\qquad \partial_yG(0,p)=1\ne0 .$$

*Hence the analytic implicit function theorem yields unique holomorphic $y_A$ near $q=1$ and $y_M$ near
$q=0$ with $y_A(1)=y_M(0)=p=ab$, and these are the germs $\mathbf A_{a,b}$, $\mathbf M_{a,b}$. In particular:
$q\mapsto A_q(a,b)$ is holomorphic at $q=1$ (rank $2$ from below) and $q\mapsto M_q(a,b)$ is holomorphic at
$q=0$ (rank $2$ from above). The apparent singularities $\alpha=0$ resp. $\alpha=\infty$ of the Lambert form
(1.1) are removable.*

*Proof.* $\partial_yF=\partial_yG=(1-q)+q/y$, evaluated at $(1,p)$ and $(0,p)$. Joint holomorphy is clear
($\ln$ principal, $y$ in the right half-plane). Uniqueness of the zero near $y=p$ plus uniqueness of the
positive solution on $(0,1)$ (Def. 1.1) identifies $y_A,y_M$ with the germs. $\blacksquare$

**Remark 5.2 (the $q\ln q$ that cancels — memo §0(ii)) [PROVED].** In the Lambert form
$M_q=W(z_M)/\alpha$, $z_M=\alpha a^be^{\alpha ab}$ with $\alpha\to\infty$ as $q\to0^+$. The large-argument
expansion $W(z)=L_1-L_2+L_2/L_1+\cdots$, $L_1=\ln z$, $L_2=\ln L_1$, gives
$L_1=\alpha ab+\ln\alpha+b\ln a$ and $L_2=\ln\alpha+\ln(ab)+O(1/\alpha)$, so

$$\frac{W(z_M)}{\alpha}=ab+\frac{\ \overbrace{\ln\alpha}^{\text{from }L_1}-\overbrace{\ln\alpha}^{\text{from }L_2}
+\,b\ln a-\ln(ab)\ }{\alpha}+O\bigl(\alpha^{-2}\ln\alpha\bigr)=ab+\frac{b\ln a-\ln(ab)}{\alpha}+\cdots .$$

**The two $\ln\alpha=\ln\frac{1-q}q$ terms cancel**, which is why the $q^2\ln q$ term that the naive
expansion suggests is absent — as Thm. 5.1 predicts, and as the memo's `complex_rank_corner.py` confirms
($M''(q)\to0.4795$ finite for $(a,b)=(2,3)$; matched exactly by (5.2) below). This is the memo's recorded
correction §0(ii), now with the cancellation exhibited.

### 5.2 The one-sided derivatives, and the second-order coefficients

**Theorem 5.3 (Taylor coefficients at the corner) [PROVED].** *Write $\varepsilon:=q-1$ on strip 1 and $q$
on strip 2, and*
$$y_A=p+c_1\varepsilon+c_2\varepsilon^2+c_3\varepsilon^3+\cdots,\qquad
y_M=p+d_1q+d_2q^2+d_3q^3+\cdots .$$
*Then, with $\lambda:=b\ln a-\ln p$,*

$$c_1=p\,(p-s)=ab(ab-a-b),\qquad d_1=\lambda=b\ln a-\ln(ab)=(b-1)\ln a-\ln b, \tag{5.1}$$
$$c_2=c_1(p-1)+\frac{c_1^2}{2p},\qquad\qquad d_2=\frac{\lambda(p-1)}{p}, \tag{5.2}$$
$$c_3=c_2(p-1)+\frac{c_1c_2}{p}-\frac{c_1^3}{3p^2}+\frac{c_1^2}{2p},\qquad
d_3=\frac{\lambda}{2p^2}\bigl(2(p-1)^2+\lambda\bigr). \tag{5.3}$$

*Since $r=1+q$ on strip 1 and $r=2+q$ on strip 2, $\partial_r^{\,n}(a[r]b)|_{r=2^\mp}=n!\,c_n$ resp.
$n!\,d_n$. In particular*

$$\boxed{\ \partial_rA\big|_{r=2^-}=ab(ab-a-b)=L_u(a,b),\qquad
\partial_rM\big|_{r=2^+}=(b-1)\ln a-\ln b=R_v(a,b)\ }$$

*— the one-sided tangents of `no_go.md` §2 at $u=v=\ln-\operatorname{id}$, **[CITED]** from
`rank_velocity.md` Prop. 3.1, not reproved.*

*Proof.* Substitute the ansatz into $F=0$ resp. $G=0$ of Thm. 5.1 and expand
$\ln(1+\delta)=\delta-\tfrac{\delta^2}2+\tfrac{\delta^3}3$. For $F$: $-\varepsilon(y-s)+(1+\varepsilon)\ln(y/p)=0$
gives at order $\varepsilon$: $-(p-s)+c_1/p=0$; at order $\varepsilon^2$:
$-c_1+\bigl[\tfrac{c_2}p-\tfrac{c_1^2}{2p^2}\bigr]+\tfrac{c_1}p=0$; at order $\varepsilon^3$:
$-c_2+\bigl[\tfrac{c_3}p-\tfrac{c_1c_2}{p^2}+\tfrac{c_1^3}{3p^3}\bigr]+\bigl[\tfrac{c_2}p-\tfrac{c_1^2}{2p^2}\bigr]=0$.
For $G$: $(1-q)(y-p)+q(\ln y-b\ln a)=0$ gives at order $q$: $d_1-\lambda=0$; at $q^2$:
$(d_2-d_1)+\tfrac{d_1}p=0$; at $q^3$: $(d_3-d_2)+\tfrac{d_2}p-\tfrac{d_1^2}{2p^2}=0$, whence
$d_3=d_2\tfrac{p-1}p+\tfrac{\lambda^2}{2p^2}=\tfrac{\lambda(p-1)^2}{p^2}+\tfrac{\lambda^2}{2p^2}$, which is
(5.3). Solving each triangular system gives (5.1)–(5.3). $\blacksquare$

*Check (group 7):* $(2,3)$: $c_1=6$, $2c_2=66$, $d_1=0.2876820725$, $2d_2=0.4794701208$ — the last matching
the memo's measured $M''\to0.4795$. $(1.7,4.1)$: $2c_2=106.910739$, $2d_2=0.4007876067$.

### 5.3 Corner-free points: $C^1$ is a curve, $C^2$ is two points, $C^\omega$ is one

**Theorem 5.4 ($C^1$: the corner-free curve $\Gamma$) [PROVED; components NUMERICAL].** *$r\mapsto a[r]b$ is
differentiable at $r=2$ iff*
$$\Gamma:\qquad L_u(a,b)=R_v(a,b)\quad\Longleftrightarrow\quad ab(ab-a-b)=(b-1)\ln a-\ln b .$$
*$\Gamma$ is a real-analytic **variety** in $(0,\infty)^2$ containing $(2,2)$ — a curve wherever
$\nabla(L_u-R_v)\ne0$, which holds at $(2,2)$ ($\partial_a(L_u-R_v)=3.5$) but is not argued in general — and it **strictly contains**
$\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$. Numerically $\Gamma$ has exactly two connected components in
$(0,60]^2$:*

| $a$ | 0.1 | 0.2 | 0.3 | 0.45 | 0.47 | 0.4725–1.02 | 1.025 | 1.2 | 1.5 | **2** | 3 | 6 | 20 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| $b\in\Gamma$ | 1.03232, 25.8814 | 1.09125, 10.2466 | 1.19122, 5.75660 | 1.62021, 2.69916 | 1.88015, 2.22465 | *none* | 38.2182 | 5.30601 | 2.86184 | **2** | 1.51660 | 1.20500 | 1.05290 |

*(the small-$a$ component is a closed lens contained in $a\lesssim0.4725$, whose two branches merge in a
fold there; the large-$a$ component is an unbounded branch appearing at $a\gtrsim1.02$, passing through
$(2,2)$, with $b\downarrow1$ as $a\to\infty$ and $b\to\infty$ as $a\downarrow1$. Both components lie off
$\mathcal L_1$ except at $(2,2)$.)* **[NUMERICAL]** for
the component count; the defining equation and the "strictly contains" are **[PROVED]**.

*Proof of "strictly contains".* $(1.5,\,2.861835089\ldots)\in\Gamma$ with $L_u=R_v=-0.2965\ldots\ne0$, so it
is in $\Gamma$ and not in $\mathcal L_1$ (where $L_u=0$). This is exactly the parenthetical of
`rank_velocity.md` Prop. 3.2 — sharpening (S3). $\blacksquare$

**Theorem 5.5 ($C^2$: exactly two points) [PROVED (computer-assisted)] — the point count is certified in §5.4′ (Thm. 5.6g).** *$r\mapsto a[r]b$ is
twice differentiable at $r=2$ iff $c_1=d_1$ and $c_2=d_2$, iff*

$$L_u=R_v=\lambda\quad\text{and}\quad \lambda\bigl(2(p-1)^2+\lambda\bigr)=0 .$$

*Hence either $\lambda=0$ — which with $c_1=\lambda=0$ forces $p=s$ **and** $a^b=ab$, i.e.
$(a,b)\in\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ — or $\lambda=-2(p-1)^2$ together with $c_1=\lambda$. The second
kind has **exactly one** solution — proved in §5.4′ (Lem. 5.6c–5.6e + Prop. 5.6f, certificate: group 9);
the original global grid scan of $(0,60]^2$ (group 7) locates it:*

$$\boxed{\ (a_2,b_2)=\bigl(0.363248758185884\ldots,\ 1.2964448947267\ldots\bigr),\quad
L_u=R_v=-0.5598259013\ldots,\quad p=0.4709319981\ldots\ }$$

*So the corner is $C^2$ at exactly two points of $(0,\infty)^2$: $(2,2)$ and $(a_2,b_2)$.*

*Proof of the criterion.* Substituting $c_1=\lambda$ into $c_2=d_2$ from (5.2):
$\lambda(p-1)+\tfrac{\lambda^2}{2p}=\tfrac{\lambda(p-1)}p$, i.e.
$\lambda\bigl[(p-1)\bigl(1-\tfrac1p\bigr)+\tfrac{\lambda}{2p}\bigr]=0$, i.e.
$\tfrac{\lambda}{2p}\bigl[2(p-1)^2+\lambda\bigr]=0$. If $\lambda=0$ then $c_1=0$, i.e. $p(p-s)=0$, i.e.
$p=s$ ($\mathcal L_1$), and $\lambda=0$ is $b\ln a=\ln(ab)$, i.e. $a^b=ab$ ($\mathcal L_2$); the
intersection is $\{(2,2)\}$ by Thm. 5.7. $\blacksquare$

**Theorem 5.6 ($C^3$, hence $C^\omega$: only $(2,2)$) [PROVED].** *$r\mapsto a[r]b$ is three times
differentiable at $r=2$ **iff** $(a,b)=(2,2)$, and then it is $C^\omega$ (indeed constant $\equiv4$). More
precisely, suppose $c_1=d_1$ and $c_2=d_2$. By Thm. 5.5 either $\lambda=0$, giving $(a,b)=(2,2)$ and
$c_n=d_n=0$ for all $n$ (Prop. 3.1: both germs are the constant $4$), or $\lambda=-2(p-1)^2$, and then,
writing $v:=p-1$ and substituting $c_1=\lambda=-2v^2$, $c_2=\lambda v/p=-2v^3/p$ into (5.3),*

$$\boxed{\ d_3=\frac{\lambda}{2p^2}\bigl(2v^2+\lambda\bigr)=0,\qquad
c_3=-\frac{2v^4}{p}+\frac{4v^5}{p^2}+\frac{8v^6}{3p^2}+\frac{2v^4}{p}
=\frac{4v^5(2p+1)}{3p^2}\ }$$

*and $c_3=0$ would force $v=0$ (i.e. $p=1$, whence $\lambda=-2v^2=0$, the excluded case) or $p=-\tfrac12<0$
(impossible for $p=ab>0$). So $c_3\ne0=d_3$ on the whole second branch: **no point of it is $C^3$**, whatever
the number of such points may be — the uniqueness of $(a_2,b_2)$ (Thm. 5.5) is not needed here. Hence*

$$\text{$r\mapsto a[r]b$ is $C^3$ at $r=2$}\iff\text{it is $C^\omega$ at $r=2$}\iff(a,b)=(2,2).$$

*Verified (group 7): at $(a_2,b_2)$, $p=0.4709319981\ldots$, the closed form gives
$c_3=-0.483947919104458\ldots$, matching the germ's Cauchy–Taylor coefficient to $2.5\cdot10^{-31}$, and
$d_3=0$ exactly.* $\blacksquare$

**Theorem 5.7 ($\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$) [CITED — `rank_velocity.md` Lem. 2.5].** *In
$(a,b)$-coordinates, $\{a+b=ab\}\cap\{a^b=ab\}=\{(2,2)\}$.* *Proof (cited, one line of setup):*
$\mathcal L_1$ forces $a>1$, $b=\tfrac a{a-1}$; the branches $\{b=1\}$, $\{(1,1)\}$ of $\mathcal L_2$ miss
$\mathcal L_1$; imposing $a^b=ab$ and putting $t=a-1$ reduces to $g(t)=(\tfrac1t-1)\ln(1+t)+\ln t=0$, whose
only positive zero is $t=1$ by the monotonicity analysis of `rank_velocity.md` Lem. 2.5. $\blacksquare$
*Verified independently here to $10^{-25}$ (group 8): $g$ is strictly increasing on $(0,t^\*)$, strictly
decreasing after, $g(1)=0$, $g>0$ on the decreasing branch, $g<0$ on $(0,1)$.*

**Remark 5.8 (solving $a+b=ab=a^b$ directly).** The system in the card's phrasing is
$a+b=ab$ **and** $ab=a^b$: the first gives $\tfrac1a+\tfrac1b=1$ (so $a,b>1$), the second $b\ln a=\ln a+\ln b$,
i.e. $(b-1)\ln a=\ln b$; substituting $b-1=\tfrac1{a-1}$ turns this into $\tfrac{\ln a}{a-1}=\ln\tfrac a{a-1}$,
which is $g(a-1)=0$ above. Its unique positive root is $a=2$, $b=2$, $C=4$ — one point, not a curve.

**Remark 5.9 (a different $\mathcal L_1\cap\mathcal L_2$).** `theorems/self_root.md` §5 also writes
"$\mathcal L_1\cap\mathcal L_2$" and gets $\{(2,4)\}$. That is a **different intersection in different
coordinates**: there $\mathcal L_S=\{(a,n):a[r]a=n\ \forall r\in S\}$ lives in $(a,n)$-space (operand,
*value*), and $(2,4)$ means $a=2$, $n=2[r]2=4$. Here $\mathcal L_1,\mathcal L_2\subset(0,\infty)^2$ are sets
of *operand pairs* $(a,b)$ and the intersection is $(2,2)$. The two statements are the same fact read in
$(a,n)$ resp. $(a,b)$ coordinates; no contradiction. **[PROVED]**

### 5.4 The second $C^2$ branch is algebraic (referee round 1)

**Proposition 5.6a (algebraic reduction of the second branch) [PROVED].** *The first $C^2$ equation
$L_u=-2(p-1)^2$ is **algebraic**: with $p=ab$, $s=a+b$,*

$$p(p-s)=-2(p-1)^2\iff\boxed{\ 3p^2-ps-4p+2=0\ }\iff b^2\bigl(3a^2-a\bigr)-b\bigl(a^2+4a\bigr)+2=0,$$

*a **quadratic in $b$** for each fixed $a\ne0,\tfrac13$, with the two explicit roots*

$$b_\pm(a)=\frac{(a^2+4a)\pm\sqrt{(a^2+4a)^2-8(3a^2-a)}}{2(3a^2-a)} .$$

*Hence the second $C^2$ branch is cut out by **one** transcendental equation in **one** variable along two
explicit algebraic branches:*

$$h_\pm(a):=\bigl(b_\pm(a)-1\bigr)\ln a-\ln b_\pm(a)+2\bigl(a\,b_\pm(a)-1\bigr)^2=0 .$$

*Proof.* Thm. 5.5's second branch is the pair of conditions $L_u=R_v=\lambda$ **and**
$\lambda=-2(p-1)^2$; eliminating $\lambda$ gives the two equivalent conditions $L_u=-2(p-1)^2$ (algebraic)
and $R_v=-2(p-1)^2$ (transcendental). For the first: $p(p-s)+2(p-1)^2=p^2-ps+2p^2-4p+2=3p^2-ps-4p+2$;
substituting $p=ab$, $s=a+b$ and collecting in $b$, $3a^2b^2-a^2b-ab^2-4ab+2=b^2(3a^2-a)-b(a^2+4a)+2$,
whose roots are $b_\pm(a)$. For the second: $R_v+2(p-1)^2=h_\pm(a)$ once $b=b_\pm(a)$. $\blacksquare$

**Corollary 5.6b (evidence for "exactly two") [NUMERICAL; superseded by §5.4′, Thm. 5.6g, which proves it].** *Scanning $a\in[10^{-8},10^{8}]$ on $8001$
log-spaced points (group 7): branch $b_-$ has **exactly one** sign change of $h_-$, refining to*

$$a_2=0.363248758185884207\ldots,\qquad b_2=b_-(a_2)=1.29644489472669865\ldots,$$

*and branch $b_+$ (real and positive only for $a\gtrsim0.3342$) has **none**, with $h_+>0$ throughout
(e.g. $h_+=473.4$ at $a=a_2$, $85.97$ at $a=0.4$, $1.31$ at $a=1$, $2.00$ at $a=2$).*

**What would make this a proof** — carried out in §5.4′ below. One needs: (i) $h_+>0$ on its whole domain, and (ii) $h_-$ has exactly
one zero. Both are one-variable statements about explicit elementary functions, of exactly the kind
`rank_velocity.md` Lem. 2.5 already carries out for $g(t)=(\tfrac1t-1)\ln(1+t)+\ln t$ (monotone up, then
monotone down, unique crossing). This is a strictly better route than the grid scan of $(0,60]^2$ that
Thm. 5.5 currently rests on, and it is the recommended way to close the first **[OPEN]** item of §6.1.
*(Due to the referee; reproduced here independently.)*

### 5.4′ The count **is** two: a certified one-variable analysis (closes §6.1's first [OPEN])

Throughout, $p=ab$, $s=a+b$, and — by Prop. 5.6a — the second $C^2$ branch is
$\{L_u=-2(p-1)^2\}\cap\{R_v=-2(p-1)^2\}$, the first condition being the quadratic
$Q_a(b):=a(3a-1)\,b^2-a(a+4)\,b+2=0$.

**Lemma 5.6c (the two algebraic branches, rationalised) [PROVED].** *Put*
$$P(a):=a^3+8a^2-8a+8,\qquad \Delta(a):=a\,P(a)=\bigl(a^2+4a\bigr)^2-8\bigl(3a^2-a\bigr).$$
*Then for every $a>0$:*

1. **$P(a)\ge6$ and $\Delta(a)>0$.** *The identity $P(a)-8\bigl(1-a+a^2\bigr)=a^3$ gives, for every $a\ge0$,*
   $$P(a)=a^3+8\Bigl(\bigl(a-\tfrac12\bigr)^2+\tfrac34\Bigr)\ \ge\ 6 .$$ *Hence $\Delta>0$ on $(0,\infty)$: **the discriminant never vanishes and the two branches never meet.***
2. **The branch $b_-$ is regular everywhere** (it is the smaller root only for $a>\tfrac13$; for $a<\tfrac13$ it is the larger, and the only positive, root). *Rationalising the numerator,*
$$b_-(a)=\frac{(a^2+4a)-\sqrt{\Delta(a)}}{2a(3a-1)}=\boxed{\ \frac{4}{a^2+4a+\sqrt{a\,(a^3+8a^2-8a+8)}}\ }$$
   *— manifestly real-analytic and **positive on all of $(0,\infty)$**, with no exception at $a=\tfrac13$ (there $Q_a$ degenerates to the linear $-\tfrac{13}9b+2$, whose single root $b=\tfrac{18}{13}$ is exactly $b_-(\tfrac13)$).*
3. **The upper branch is positive exactly on $(\tfrac13,\infty)$.** *$b_+(a)=\dfrac{(a^2+4a)+\sqrt{\Delta(a)}}{2a(3a-1)}$. For $a>\tfrac13$ the quadratic has $A_2=a(3a-1)>0$, product of roots $2/A_2>0$ and sum $(a+4)/(3a-1)>0$, so $0<b_-<b_+$. For $a<\tfrac13$ the product is $<0$: one root is negative, and since $\Delta>(a^2+4a)^2$ there, it is the "$+$" root — so $b_+(a)<0$ and only $b_-$ survives in the open quadrant. At $a=\tfrac13$, $b_+$ is not defined (degree drop).*
4. **Useful two-sided bounds.** *$\sqrt{\Delta}\le a^2+4a\iff a\ge\tfrac13$ (it reduces to $8a\le24a^2$), and $\sqrt\Delta\ge a^2$ always (it reduces to $8a(a^2-a+1)\ge0$), so*
$$a\ge\tfrac13:\quad \frac{2}{a^2+4a}\ \le\ b_-(a)\ \le\ \frac{2}{a^2+2a};\qquad
0<a\le\tfrac45:\quad b_-(a)\ \ge\ \frac{4}{a^2+4a+2\sqrt{2a}},\quad b_-(a)\le\sqrt{\frac{2}{a(1-a)}}\,,$$
   *the last two from $P\le8$ ($\iff a^2+8a\le8$, true for $a\le\tfrac45$) resp. $P\ge8(1-a)$ ($\iff a^3+8a^2\ge0$, always). Also $b_+(a)\ge\dfrac{a+4}{2(3a-1)}$ for $a>\tfrac13$ (drop $\sqrt\Delta\ge0$).* $\blacksquare$

**Definition 5.6d.** *The remaining (transcendental) condition, restricted to each branch, is the single-variable function of Prop. 5.6a — equivalently $R_v-L_u$, i.e. the defining function of $\Gamma$ (Thm. 5.4) —*
$$\boxed{\ g_\pm(a):=\bigl(b_\pm(a)-1\bigr)\ln a-\ln b_\pm(a)+2\bigl(a\,b_\pm(a)-1\bigr)^2\ },\qquad
\operatorname{dom}g_-=(0,\infty),\quad \operatorname{dom}g_+=\bigl(\tfrac13,\infty\bigr).$$
*Both are real-analytic on their (open) domains: $\Delta>0$ and $b_\pm>0$ there, and $a>0$. No further points need be excluded. In particular $a=1$ is **not** degenerate ($g_-(1)=\ln2+\tfrac12>0$, $g_+(1)=2-\ln2>0$), and the two points where $b_\pm=1$ — namely $b_-(\tfrac12)=1$ and $b_+(2)=1$, the two roots of $Q_a(1)=2a^2-5a+2=(2a-1)(a-2)$ — are **not** roots of $g_\pm$: there $\lambda=(b-1)\ln a-\ln b=0$ while the branch requires $\lambda=-2(p-1)^2$, which equals $-\tfrac12$ resp. $-2$; indeed $g_-(\tfrac12)=\tfrac12$, $g_+(2)=2$. (This is the only place where the two alternatives of Thm. 5.5, $\lambda=0$ and $\lambda=-2(p-1)^2$, could have collided; they do not, because $p\ne1$ at both points.)*

**Lemma 5.6e (the four tails, with explicit thresholds) [PROVED].**
$$\textbf{(T1)}\ \ g_-(a)\le-\tfrac{237}{100}<0\ \ \text{on }(0,\tfrac18];\qquad
\textbf{(T2)}\ \ g_-(a)\ \ge\ \ln\tfrac a2\ \ge\ \ln\tfrac32>0\ \ \text{on }[3,\infty);$$
$$\textbf{(T3)}\ \ g_+(a)\ \ge\ \tfrac{4}{5}>0\ \ \text{on }(\tfrac13,\tfrac25];\qquad
\textbf{(T4)}\ \ g_+(a)\ \ge\ 2\bigl(\tfrac a3-1\bigr)^2-\ln a\ \ge\ 2-\ln6>\tfrac15\ \ \text{on }[6,\infty).$$

*Proof.* **(T1)** For $a\le\tfrac18$: Lem. 5.6c(4) gives $b_-(a)\ge4/(a^2+4a+2\sqrt{2a})$, whose right side is decreasing, so $b_-\ge4/(\tfrac1{64}+\tfrac12+1)=\tfrac{256}{97}$ and $b_--1\ge\tfrac{159}{97}$; also $\ln a\le-\ln8$, so $(b_--1)\ln a\le-\tfrac{159}{97}\ln 8<-3.40856$. Next $-\ln b_-\le-\ln\tfrac{256}{97}<-0.97046$. Finally $p=ab_-\le\sqrt{2a/(1-a)}\le\sqrt{2/7}<1$, so $0<(p-1)^2<1$ and $2(p-1)^2<2$. Summing, $g_-<-3.40856-0.97046+2<-2.379<-2.37$. (Referee round 2 corrected the rounding: the chain delivers $-2.379$, not $-2.38$; only $g_-<0$ is used downstream.)
**(T2)** For $a\ge3$: $b_-\le 2/(a^2+2a)\le\tfrac2{15}<1$, so $(b_--1)\ln a\ge-\ln a$ (as $b_->0$, $\ln a>0$) and $-\ln b_-\ge\ln\frac{a^2+2a}2\ge\ln\frac{a^2}2$; with $2(p-1)^2\ge0$, $g_-\ge\ln\frac{a^2}{2}-\ln a=\ln\frac a2$.
**(T3)** For $\tfrac13<a\le\tfrac25$: $b_+\ge\frac{a+4}{2(3a-1)}\ge\frac{4.4}{2\cdot0.2}=11$ (the bound is decreasing in $a$). Since $a\ge\tfrac13$, $\ln a\ge-\ln3$ and $p-1\ge\tfrac b3-1>0$, so with $b:=b_+\ge11$,
$g_+\ \ge\ \varphi(b):=2\bigl(\tfrac b3-1\bigr)^2-(b-1)\ln3-\ln b$. Now $\varphi(11)=\tfrac{128}9-10\ln3-\ln11>0.838$ and $\varphi'(b)=\tfrac49(b-3)-\ln3-\tfrac1b\ge\tfrac{32}9-\ln3-\tfrac1{11}>2.3>0$ for $b\ge11$, so $\varphi>0.838$ there.
**(T4)** For $a\ge6$: $Q_a(1)=2a^2-5a+2=(2a-1)(a-2)>0$ and $Q_a(\tfrac13)=2-\tfrac{13a}9<0$, so (with $A_2>0$) $\tfrac13$ separates the roots and $1$ lies outside: $b_-<\tfrac13<b_+<1$. Hence $(b_+-1)\ln a\ge-\ln a$, $-\ln b_+>0$, and $p=ab_+>\tfrac a3\ge2$, giving $g_+\ge2(\tfrac a3-1)^2-\ln a$; that expression is $2-\ln6>0.208$ at $a=6$ and has derivative $\tfrac43(\tfrac a3-1)-\tfrac1a>0$ for $a\ge6$. $\blacksquare$

**Proposition 5.6f (the compact middles) [PROVED (computer-assisted)].** *Let $W:=[\tfrac9{25},\tfrac{37}{100}]=[0.36,0.37]$. With `arb` ball arithmetic at $256$ bits (python-flint 0.9.0) and adaptive bisection to depth $\le45$, `scratch/complex_rank_c2_certificate.py` certifies:*

| claim | region | intervals | max depth |
|---|---|---|---|
| $g_+>0$ | $[\tfrac25,6]$ | 57 | 8 |
| $g_-<0$ | $[\tfrac18,0.36]$ | 8 | 6 |
| $g_->0$ | $[0.37,3]$ | 12 | 9 |

*plus, on the root window $W$, the **monotonicity certificate** $g_-'\big|_W\subseteq[4.47,5.53]$, so $g_-'>0$ on all of $W$, together with $g_-(0.36)=-0.0168102\ldots<0<0.0339254\ldots=g_-(0.37)$. Total: $77$ certified intervals, runtime $0.01$ s. Each leaf is a ball evaluation of the closed forms of Lem. 5.6c–5.6d (and, for $g_-'$, of $b_-'=-4E'/E^2$, $E=a^2+4a+\sqrt\Delta$, $E'=2a+4+\frac{4a^3+24a^2-16a+8}{2\sqrt\Delta}$) on an exact dyadic/rational interval; a ball not containing $0$ certifies the sign on the whole interval. Bisecting $W$ $110$ times against certified midpoint signs gives*
$$\boxed{\ a_2\in0.363248758185884206674568137902407\,50\pm6.2\cdot10^{-36},\qquad
b_2=b_-(a_2)\in1.296444894726698647286682101072310\,6\pm4.5\cdot10^{-35}\ }$$
*and $p_2=a_2b_2\in0.4709319980659026638207337267363781\pm1.8\cdot10^{-35}$ — $34$ certified digits, well past the $20$ requested.*

**Theorem 5.6g ($C^2$ at exactly two points) [PROVED (computer-assisted)].** *$r\mapsto a[r]b$ is twice differentiable at $r=2$ at **exactly two** points of $(0,\infty)^2$, namely $(2,2)$ and $(a_2,b_2)$ of Prop. 5.6f.*

*Proof.* By Thm. 5.5 the $C^2$ locus is $\{\lambda=0,\ c_1=0\}\ \sqcup\ \{\lambda=-2(p-1)^2,\ c_1=\lambda\}$.

*First alternative.* $\lambda=0$ and $c_1=\lambda=0$ read $a^b=ab$ and $p=s$, i.e. $(a,b)\in\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ by Thm. 5.7 = `rank_velocity.md` Lem. 2.5 (**[CITED]**, re-verified in group 8). So this alternative contributes exactly the point $(2,2)$, and $2[r]2\equiv4$ is there even $C^\omega$ (Thm. 5.6).

*Second alternative.* $c_1=-2(p-1)^2$ is $Q_a(b)=0$ (Prop. 5.6a). For $a>0$, $b>0$ its solution set is exactly the graph of $b_-$ over $(0,\infty)$ together with the graph of $b_+$ over $(\tfrac13,\infty)$ — Lem. 5.6c(2),(3), including the degenerate $a=\tfrac13$, where $b_-(\tfrac13)=\tfrac{18}{13}$ is the only root. The residual condition $\lambda=-2(p-1)^2$ is $g_\pm(a)=0$. By Lem. 5.6e(T3),(T4) and Prop. 5.6f, $g_+>0$ on $(\tfrac13,\tfrac25]\cup[\tfrac25,6]\cup[6,\infty)=\operatorname{dom}g_+$: **no root on $b_+$**. By (T1) $g_-<0$ on $(0,\tfrac18]$, by Prop. 5.6f $g_-<0$ on $[\tfrac18,0.36]$ and $g_->0$ on $[0.37,3]$, by (T2) $g_->0$ on $[3,\infty)$; and on the remaining window $W=[0.36,0.37]$, $g_-'>0$ throughout, so $g_-$ is strictly increasing there and its certified sign change gives **exactly one** root $a_2\in W$. Hence the second alternative contributes exactly the point $(a_2,b_2)=(a_2,b_-(a_2))$.

*The two alternatives are disjoint.* $Q_2(2)=2\cdot5\cdot2^2-2\cdot6\cdot2+2=18\ne0$, so $(2,2)$ is not on the algebraic branch; conversely $\lambda=-2(p_2-1)^2=-0.5598\ldots\ne0$ at $(a_2,b_2)$. And the two algebraic branches are themselves disjoint by Lem. 5.6c(1) ($\Delta>0$, so $b_-<b_+$ wherever both are positive), so no point is counted twice. Total: two points. $\blacksquare$

**Remark 5.6h.** *This supersedes Cor. 5.6b's log-scan and closes the first **[OPEN]** item of §6.1. What remains **[NUMERICAL]** in §5 is only the **component count** of $\Gamma$ in Thm. 5.4 (two components in $(0,60]^2$), which is a statement about the full curve $\Gamma$, not about the $C^2$ points. Reproduce with `.venv/bin/python scratch/complex_rank_c2_certificate.py [prec] [maxdepth]` (defaults $256$, $45$); test group 9 of `tests/test_complex_rank.py` re-runs a reduced certificate ($128$ bits, depth $\le28$, $60$ bisections).*


---

### 5.5 Reconciliation with `no_go.md` Theorem 1, and no analytic bypass

**Corollary 5.10 (where Theorem 1's conclusion is realised) [PROVED, given `no_go.md` Thm. 1 CITED].**
`no_go.md` Theorem 1 says: *a rank curve satisfying hypothesis (T) that is pointwise differentiable at
$r=2$ **for every $(a,b)$** has tangent $\equiv0$ there.* Construction A satisfies (T) with
$u=v=\ln-\operatorname{id}$ (`rank_velocity.md` §1.3, `no_go.md` §2), and its tangents $L_u,R_v$ are **not**
identically zero. Theorem 1 therefore forces $\Gamma\ne(0,\infty)^2$ — which Thm. 5.4 confirms and
quantifies: $\Gamma$ is a curve. Pointwise:

$$\underbrace{\{L_u=R_v\}}_{\Gamma,\ C^1\text{ at }r=2}\ \supsetneq\
\underbrace{\{L_u=R_v=0\}}_{\text{Theorem 1's conclusion}}
=\underbrace{\{L_u=0\}}_{\mathcal L_1}\cap\underbrace{\{R_v=0\}}_{\mathcal L_2}
=\mathcal L_1\cap\mathcal L_2=\{(2,2)\}.$$

*(With Def. 1.3's widened $\mathcal L_2$ this is now an exact identification of both factors:
$\{R_v=0\}$ **is** $\mathcal L_2$, not merely a superset of it. Under the narrow reading the middle
equality happened to survive only because $L_u=0$ already forces $a,b>1$ — an accident, now removed.)*

*So the corner-free points of Construction A are the curve $\Gamma$, and the points where **Theorem 1's
conclusion is realised** — differentiable **with zero tangent** — are exactly $\mathcal L_1\cap\mathcal L_2
=\{(2,2)\}$.* Construction A escapes Theorem 1 the only way available (`no_go.md` Rem. 3.2,
`rank_velocity.md` Cor. 3.3): by having a corner at all but one point of any curve transverse to $\Gamma$.
The extra $C^2$ point $(a_2,b_2)$ of Thm. 5.5 is *not* a counterexample to anything: there both tangents are
non-zero and equal ($-0.5598\ldots$), and the third derivatives already disagree — by Thm. 5.6 this is forced
on the whole branch, since $c_3=\tfrac{4(p-1)^5(2p+1)}{3p^2}$ cannot vanish there.

**Theorem 5.11 (no analytic bypass of the corner) [PROVED].** *Let $(a,b)\ne(2,2)$. Then no function
holomorphic on a connected neighbourhood of $r=2$ in $\mathbb C$ restricts to $r\mapsto A_{r-1}(a,b)$ for
$r<2$ and to $r\mapsto M_{r-2}(a,b)$ for $r>2$; and no complex path from the strip-1 side to the strip-2
side produces one.*

*Proof.* By Thm. 5.1 both one-sided objects are germs of holomorphic functions at $r=2$ with the same value
$ab$. If some holomorphic $h$ near $r=2$ restricted to both, then $h$ would agree with $y_A(r-1)$ on a real
interval, hence (identity theorem) as germs; likewise with $y_M(r-2)$; so the two germs coincide, so
$c_n=d_n$ for all $n$; in particular $n\le3$, so by Thm. 5.6 (which needs no numerical input)
$(a,b)=(2,2)$ — contradiction. Complex paths do not help: analytic
continuation along any path issuing from the strip-1 germ produces a branch of $\mathbf A_{a,b}$, i.e. a
$W_k(z_A)/\alpha$, and the monodromy of §4 only permutes those branches; it never produces $\mathbf M$.
Moreover only $k=0$ is finite at the corner, since $z_A(1)=0$ (Thm. 2.1(1)) and $W_k(0)=\infty$ for
$k\ne0$ — so no non-principal branch can even be attached at $r=2$. $\blacksquare$

**Corollary 5.12 (the rank axis) [PROVED (computer-assisted); the $C^2$ point count is certified in
§5.4′, Thm. 5.6g].** The rank axis of Construction A is not one analytic curve
through $r=2$; it is a chain of analytic arcs, one per strip (Thm. 5.1 and `rank_velocity.md` Lem. 1.1),
glued $C^0$ always, $C^1$ exactly on $\Gamma$, $C^2$ at exactly $(2,2)$ and $(a_2,b_2)$, and $C^\omega$
exactly at $(2,2)$. In particular the corner is not an artefact of the parametrisation
$r=1+q\,/\,2+q$. A reparametrisation ("clock") $r=\kappa(q)$ with $\kappa'\ne0$ divides each one-sided
$r$-derivative by $\kappa'(2^\mp)$, so it multiplies the ratio $L_u/R_v$ by the single constant
$\kappa'(2^+)/\kappa'(2^-)$ — the same constant for **every** $(a,b)$. Since $L_u/R_v$ is not constant on
$(0,\infty)^2$ ($20.856\ldots$ at $(2,3)$ versus $34.856\ldots$ at $(1.7,4.1)$), no clock makes the two
tangents agree everywhere, which is `no_go.md` Thm. 1 again from the parametrisation side (cf. `no_go.md`
§6 and `rank_velocity.md` Rem. 3.4). **[PROVED]**

---

## 6. Summary

| # | Statement | Label |
|---|---|---|
| Thm. 2.1 | $z_A(q)=-\tfrac1e\iff q=q_k=\dfrac{s}{s+W_k(-s/(ep))}$; distinct, finite, $\ne0,1$; $z_A$ has a simple zero at $q=1$ and an essential singularity at $q=0$ | **[PROVED]** |
| Cor. 2.2, Rem. 2.3 | $M$-analogue $q^M_k=\dfrac{ab}{ab+W_k(-ab/(ea^b))}$; one exceptional family $a^b=e^{ab-1}$, only for $b<1$, disjoint from $\mathcal L_2\setminus\{(1,1)\}$ | **[PROVED]** |
| Prop. 2.4 | argument $\ge-1/e\iff(a-1)(b-1)\ge1$; double point on $\mathcal L_1$, two real points inside, none real outside | **[PROVED]** |
| Thm. 2.5 | $|q_k|\sim s/(2\pi|k|)$, $\arg q_k\to\mp\pi/2$; $0$ is the only finite accumulation point | **[PROVED]** ($W_k$ asymptotic **[CITED]**, rate confirmed **[NUMERICAL]**) |
| **Thm. 2.6** | **$q\mapsto A_q(a,b)$ is holomorphic in a disc about $q=0$**, explicit radius $r_0\le s/4$; rank $1$ is a *regular point of the operation* | **[PROVED]** (sharpens memo T7) |
| Rem. 2.7 | no single Lambert branch represents the germ near $q=0$; index runs $0,-3,-5,-6,-5,-3,-1,3,5,6,5,3$ on $|q|=0.15$, never returning to $0$ mid-loop | **[NUMERICAL]** + **[PROVED]** |
| Thm. 2.8, Cor. 2.9 | (1) restated in $w$ (referee fix: the old $q$-form fails at $(10,10)$); $0$ is a **non-isolated singular point of the complete analytic function**; no punctured-disc covering; infinite monodromy group (connectivity via the cut, then the $z=0$ **chain shift** fixing $W_0$); **not** a natural boundary in the strict sense | **[PROVED]** |
| Prop. 3.1 | on $\mathcal L_1$, $\mathbf A_{a,b}\equiv C$ is entire in $q$ (the identity is affine in $q$) | **[PROVED]** |
| Thm. 3.3–3.4 | $D(a,b)=\{q:C(1-q)/q\in\mathcal R_0\}$, Möbius image of the principal Lambert region; cusp at $q=0$, tip at $q^\*=\tfrac C{C-1}$, inscribed in $|q-\tfrac C{2(C-1)}|<\tfrac C{2(C-1)}$; real trace $(0,q^\*)$ | **[PROVED]** (extent **[NUMERICAL]**) |
| **Thm. 3.5** | $2[r]2=4$ for all real $r\in(1,\tfrac73)$ — continuation of $A_q$ past $r=2$, **not** $M_q$; and $\equiv4$ as a germ for all $q$, the $r=7/3$ transition being $W_0\to W_{-1}$ | **[PROVED]** (sharpens memo T2) |
| Lem. 4.1–4.3 | fold normal form of $W$ at $-1/e$; $\partial_\alpha z_A=0\iff\alpha=-1/s$, and $z_A=-1/e$ there $\iff p=s\iff(a,b)\in\mathcal L_1$ | **[PROVED]** / **[CITED]** |
| Rem. 4.5a | "loop about both returns" holds where an admissible $\Omega$ exists (fails at $(10,10)$); true there anyway by measurement | **[PROVED]** / **[NUMERICAL]** |
| **Thm. 4.4–4.5, Cor. 4.6** | **monodromy about $q_0,q_{-1}$ trivial $\iff$ on the locus** ($\mathcal L_2$ in the **full** sense — witnesses $(4,\tfrac12)$, $(7.4767\ldots,0.2)$): $m=2$ (double winding, $\sqrt{\ }$ cancels, two single-valued germs) on $\mathcal L_1$; $m=1$ transposition $W_0\leftrightarrow W_{-1}$ off it; general loop trivial iff $n(z_A\circ\gamma,-\tfrac1e)$ even; same with $\mathcal L_2$ for $M$ | **[PROVED]** |
| Thm. 5.1, Rem. 5.2 | $A$ holomorphic at $q=1$, $M$ at $q=0$; the $\ln\alpha$ terms cancel, no $q^2\ln q$ | **[PROVED]** |
| Thm. 5.3 | $c_1=ab(ab-a-b)$, $d_1=(b-1)\ln a-\ln b$, and closed forms for $c_2,d_2,c_3,d_3$ | **[PROVED]** ($c_1,d_1$ **[CITED]**) |
| **Thm. 5.4** | $C^1$ at $r=2$ $\iff(a,b)\in\Gamma=\{L_u=R_v\}$, a curve **strictly containing** $\{(2,2)\}$ | **[PROVED]** (components **[NUMERICAL]**) |
| **Thm. 5.5, Thm. 5.6g** | $C^2$ at exactly $(2,2)$ and $(a_2,b_2)=(0.363248758185884\ldots,1.296444894726699\ldots)$ | criterion **[PROVED]**, point count **[PROVED (computer-assisted)]** (§5.4′) |
| **Prop. 5.6a, §5.4′** | the second $C^2$ branch is the algebraic curve $3p^2-ps-4p+2=0$, a quadratic in $b$; "exactly two" reduces to one 1-variable equation on two explicit branches $g_\pm$, whose tails are handled analytically and whose compact middles are certified with `arb` balls | reduction **[PROVED]**, count **[PROVED (computer-assisted)]** |
| **Thm. 5.6** | $C^3\iff C^\omega\iff(a,b)=(2,2)$; on the second $C^2$ branch $c_3=\tfrac{4(p-1)^5(2p+1)}{3p^2}\ne0=d_3$ | **[PROVED]** (no numerical input) |
| Thm. 5.7, Rem. 5.9 | $\mathcal L_1\cap\mathcal L_2=\{(2,2)\}$ in $(a,b)$-coordinates; `self_root.md`'s $\{(2,4)\}$ is the same fact in $(a,n)$-coordinates | **[CITED]** / **[PROVED]** |
| Cor. 5.10 | corner-free $=\Gamma$; **Theorem 1's conclusion realised** $=\{L_u=R_v=0\}=\mathcal L_1\cap\mathcal L_2$ | **[PROVED]** |
| Thm. 5.11–5.12 | no holomorphic bypass of $r=2$ off $(2,2)$; the rank axis is a $C^0$ chain of analytic arcs | **[PROVED]** (Cor. 5.12's $C^2$ count inherits **[PROVED (computer-assisted)]**, §5.4′) |

### 6.0 Map to the memo's T1–T9

| memo | here | change |
|---|---|---|
| T1 (domain on $\mathcal L_1$) | Thm. 3.3 | reframed: $D$ is the domain of the **labelling**; the germ is entire (Prop. 3.1) — **(S2)** |
| T2 ($D(2,2)$, real trace) | Thm. 3.4–3.5, Rem. 3.6 | as stated, with the $r>7/3$ clause made precise — **(S2)** |
| T3 (branch-point formulas) | Thm. 2.1, Cor. 2.2 | as stated; distinctness/finiteness proved; one $M$-exception found (Rem. 2.3) |
| T4 (critical point $\iff$ locus) | Lem. 4.3 | as stated, with the order-$2$ claim proved |
| T5 (dichotomy) | Thm. 4.4–4.5, Cor. 4.6 | promoted from **[NUMERICAL]** to **[PROVED]** (normal form + winding number) |
| T6 ($q^\*$ is where $C$ meets the critical point) | Prop. 2.4, Rem. 3.6 | as stated |
| T7 (wall at $r=1$) | Thm. 2.5, 2.6, 2.8, Cor. 2.9 | **corrected**: the germ is analytic at $q=0$; the wall is on the surface — **(S1)**; Thm. 2.8(1) re-stated in $w$ after referee round 1 |
| T8 (corner, both germs analytic) | Thm. 5.1, Rem. 5.2, Thm. 5.3 | as stated, extended to orders $2$ and $3$ |
| T9 (no bypass) | Thm. 5.11 | as stated; "agree iff $\mathcal L_1\cap\mathcal L_2$" **corrected** to $\Gamma$ — **(S3)** |

**Referee round 1 changes (2026-08-26).** Fixes 1–9 of `complex_rank_REFEREE.md` §8, all applied:
(1) Thm. 2.8(1) re-stated in $w$ — the old $q$-form is false at $(10,10)$, now a regression test;
(2) $\mathcal L_2$ widened to $\{a^b=ab\}$ in Def. 1.3, propagated to Lem. 1.4, Rem. 2.3, Lem. 4.3 and
Cor. 4.6 (which becomes an exact iff on the quadrant); (3) $A_{1.5}(2,2)$ numeral; (4) Rem. 2.7's index
list and §0 (S1)'s swing; (5) Thm. 4.5 item (3) split off as Rem. 4.5a with its real hypothesis;
(6) Thm. 2.8(3)(i) re-routed through the cut (the old argument was circular); (7) the $z=0$ action
re-described as a chain shift fixing $W_0$, with the step size flagged as disputed; (8) Cor. 5.12 and
§0 (S3) labels; (9) the cosmetic debts (Thm. 2.6's last sentence, Prop. 2.4's positivity clause,
Thm. 5.4's "variety", the monodromy table's $\rho$). Plus the referee's bonus: §5.4.

### 6.1 Open

* **[OPEN]** The full monodromy group of $\mathbf A$ (Rem. 4.8) — believed to be the branch structure of $W$
  transported through a Möbius map, with no extra hyperoperation content.
* **[OPEN]** The exact radius of holomorphy of the germ at $q=0$ (Thm. 2.6 gives a lower bound only), and
  the location of the nearest genuine singularity of that germ.
* **[OPEN]** Off-locus $D(a,b)$ in closed form (Rem. 3.7) — probably does not exist.
* **[CLOSED — §5.4′]** ~~A *proof* that $(a_2,b_2)$ is the only non-$(2,2)$ solution of
  $\{L_u=R_v,\ \lambda=-2(p-1)^2\}$~~ — done in §5.4′ (Thm. 5.6g) **[PROVED (computer-assisted)]**:
  $g_+>0$ on all of $(\tfrac13,\infty)$ and $g_-$ has exactly one zero, by analytic tails
  (Lem. 5.6e) plus a $256$-bit `arb` certificate on the two compact middles (Prop. 5.6f, group 9).
* **[OPEN]** The two-component structure of $\Gamma$ (Thm. 5.4) — *the only remaining numerical input in
  §5; Thms. 5.6, 5.6g and 5.11 do **not** depend on it.*
* **[OPEN]** Thm. 4.5 under the weaker hypothesis "$\gamma$ does not enclose $q=1$" instead of
  $|z_A+\tfrac1e|<1/e$ on $\Omega$ — this would make Rem. 4.5a's "loop about both returns" unconditional
  (it currently fails to have an admissible $\Omega$ at $(10,10)$, though the conclusion holds there).
* **[OPEN]** The step size of the $z=0$ chain shift at $q=1$ (Rem. 4.8): the classical cut structure and
  the referee's Newton tracker say one step, this file's nearest-sheet tracker says two. Only the
  *infiniteness* of the orbit is used anywhere, so nothing downstream depends on it.
* **[OPEN]** Whether $\Gamma$ is everywhere a smooth curve ($\nabla(L_u-R_v)\ne0$ on $\Gamma$); checked
  only at $(2,2)$ (Thm. 5.4).
* **Lean:** none attempted. `lean/Hyperops/LambertW.lean` is real-only; Mathlib has no complex $W$. The
  affine-in-$q$ facts (Prop. 3.1's engine) *are* already Lean-side (`Hyperops.Φ_eq_affine_combination`,
  `Hyperops.two_two_four`), which is the only part of this file within reach.

### 6.2 Reproduction

```
.venv/bin/python tests/test_complex_rank.py         # all 9 groups   (~30 min; groups 5-6 dominate)
.venv/bin/python scratch/complex_rank_c2_certificate.py  # sec. 5.4' certificate (0.01 s)
.venv/bin/python scratch/complex_rank_domain.py     # memo sec. 2-3  (~40 s)
.venv/bin/python scratch/complex_rank_monodromy.py  # memo sec. 4     (~6 min)
.venv/bin/python scratch/complex_rank_corner.py     # memo sec. 5     (~30 s)
```
