# Feasibility: the third strip beyond the parabolic boundary $a_+(q)$

**Card:** e22b8247 **Date:** 2026-08-27 **Author:** opus-parabolic
**Scripts:** `scratch/parabolic_fixedpoints.py`, `scratch/parabolic_branch.py`,
`scratch/parabolic_branch2.py`, `scratch/parabolic_fatou.py`, `scratch/parabolic_limit.py`,
`scratch/parabolic_figs.py`. **Figures:** `research/figures/parabolic_*.png`.
**Reads:** `theorems/third_strip.md` §1–3, §8, §10; `theorems/third_strip_order.md` §0–§3;
`theorems/reading_c_round2.md` S1–S2; `paper/sections/bifurcation.tex`.
**Labels:** **[PROVED]** (proof in hand here or one-line reduction to a cited theorem),
**[NUMERICAL]** (high-precision evidence, no proof), **[CITED]** (literature, verified where stated),
**[OPEN]**.

> **Revised after referee round 1** (`research/feasibility_parabolic_REFEREE.md`, 2026-08-27). Every
> correction is itemised in §8. The verdict and the GO region are unchanged; the *derivation* of the
> region, the machinery split, and five numerical/logical claims are not.

**Verdict (details in §6): GO, restricted to $r(q,a)<1$ — necessarily so, since $r<1\iff f_0(L)=L$ for
the principal branch $f_0$ (§1.5), and $r>1$ makes the boundary condition (K3) unsatisfiable.** For
$q>q_c=0.434015050$ this holds at every $a>a_+(q)$, but never with a uniform margin: $r\uparrow1$ as
$a\to\infty$ for every $q$. Headline findings: the fixed points and multipliers of $M_q(a,\cdot)$ are
*explicit*, and on the principal branch coincide with the classical ones for effective base $e^{C_q(a)}$
**exactly when $r<1$** (§1.2, §1.5); $M_q(a,\cdot)$ is **not entire** for $q<1$, and although the cut
plane is connected, the analytic continuation of $f|_{\mathbb R}$ loses the fixed pair once $r>1$ — a
genuinely new **branch obstruction** with no classical counterpart (§1.4–§1.5); the parabolic boundary
carries a new modulus $\beta=\frac13+\frac43\alpha_qe$ (§3.1); and the **boundary-limit half** of
`third_strip.md`'s Q2 is answered numerically with a clean $O(a_+-a)$ rate (§3.3) — the
uniformity-in-$a$ half of Q2 is untouched. Base $2$ is in the Kneser regime for *every* $q$, so the
project's $2[r]2=4$ at rank $3+q$ currently has no continuation to be true of (§5).

---

## 1. The map in closed form, its fixed points, and where it is not holomorphic

### 1.1 A $W$-form for $f_{q,a}$ itself [PROVED]

$\Phi_q(x)=(1-q)x+q\log x$, $\alpha=\alpha_q=(1-q)/q$. Solving $\Phi_q(x)=w$ gives
$x e^{\alpha x}=e^{w/q}$, i.e. $\alpha x e^{\alpha x}=\alpha e^{w/q}$, so

$$\boxed{\ \Phi_q^{-1}(w)=\frac{1}{\alpha}\,W\!\bigl(\alpha e^{w/q}\bigr),\qquad
f_{q,a}(y)=M_q(a,y)=\frac{1}{\alpha}\,W\!\bigl(\alpha e^{c y}\bigr),\quad c:=\frac{\Phi_q(a)}{q}=C_q(a)+\alpha .\ }
\tag{1.1}$$

Here $C_q(a)=\alpha(a-1)+\ln a$ is the project's fixed-point datum (`bifurcation.tex`). As $q\to1^-$,
$\alpha\to0$ and $\alpha^{-1}W(\alpha e^{cy})\to e^{y\ln a}=a^y$: (1.1) degenerates to the classical base map.
**Not new here.** `DEFINITIONS.md` §2 already boxes $\Phi_q^{-1}(s)=\alpha^{-1}W(\alpha e^{s/q})$ and
$M_q(a,b)=\alpha^{-1}W(\alpha a^be^{\alpha ab})$, and $\alpha a^ye^{\alpha ay}=\alpha e^{cy}$ with
$c=\alpha a+\ln a=\Phi_q(a)/q$, so (1.1) **is** that identity, restated in the form used below. What is
new is the use made of it in (1.2)–(1.4): $f_{q,a}$ read as "Lambert $W$ of an exponential" has a
completely explicit complex-analytic anatomy.

### 1.2 The fixed-point equation is the *classical* one with $\ln a$ replaced by $C_q(a)$ [PROVED]

$\Phi_q(y)=y\Phi_q(a)$ $\iff$ $q\log y=y(qc-(1-q))$ $\iff$

$$\boxed{\ \log y=C_q(a)\,y\ }\qquad\text{equivalently}\qquad y=e^{C_q(a)y},
\tag{1.2}$$

so **the solutions of the fixed-point equation for $f_{q,a}$ are exactly the fixed points of the
classical exponential map $y\mapsto a_{\rm eff}^{\,y}$ with effective base $a_{\rm eff}=e^{C_q(a)}$**.
Writing $C=C_q(a)$, the solution of (1.2) with the **principal** $\operatorname{Log}$ is
$$L:=L_0=e^{-W_0(-C)}=-\frac{W_0(-C)}{C},$$
which is legitimate because $\operatorname{Im}W_0(-C)\in(0,\pi)$ for $C>1/e$, so $\arg L\in(-\pi,0)$;
this is what §1.5 uses. The further points $L_k=e^{-W_k(-C)}$, $k\ne0$, solve a **branch** of
$\log y=Cy$, not (1.2) itself, and are recorded only because §1.5 must rule them out.
**Caveat (referee B6):** "the fixed points of $f_{q,a}$" in the display above means the roots of the
*equation*. Whether $L$ is a fixed point of the **principal branch** $f_0$ of $f_{q,a}$ is a separate
question, settled in §1.5: it is, exactly when $r(q,a)<1$.
The whole bifurcation diagram in $a$ is the classical one pulled back by the increasing bijection
$a\mapsto a_{\rm eff}=e^{C_q(a)}$: $a=a_+(q)\iff C_q=1/e\iff a_{\rm eff}=e^{1/e}$, and
$a>a_+(q)\iff a_{\rm eff}>e^{1/e}$, where $W_0(-C)$ and $W_{-1}(-C)=\overline{W_0(-C)}$ leave $\mathbb R$
as a conjugate pair. At $q=1$, $C_1(a)=\ln a$ and $L_0=-W(-\ln a)/\ln a$ is the classical formula —
reproduced to $2\cdot10^{-31}$ in `scratch/parabolic_fixedpoints.py` (group 1a).

**The multipliers do *not* transport.** $\lambda=f_{q,a}'(L)=\Phi_q(a)/\Phi_q'(L)$ gives
$$\boxed{\ \lambda=\frac{L\,(qC_q(a)+1-q)}{(1-q)L+q}\ }\tag{1.3}$$
against the classical $\lambda_{\rm cl}=C\,L$; they agree at $q=1$ and at $L=e$, $C=1/e$ ($\lambda=1$),
and nowhere else in general ($a=1$: $\lambda=1-q$, $\lambda_{\rm cl}=0$). So (1.2)–(1.3) say:
*the deformation moves the fixed points only through the scalar $C_q(a)$, but genuinely deforms the
local dynamics at them.* (1.3) is checked against a numerical derivative of the principal branch of
(1.1) to $\le10^{-19}$ at every table entry below.

### 1.3 Fixed-point table [NUMERICAL, from PROVED closed forms]

$a_+(0.5)=1.19213425165$, $a_+(1)=e^{1/e}=1.44466786101$. $L=L_0$; $L_{-1}=\bar L_0$ **exactly**
(verified to $0$ at 30 dps at every row), so the fixed points are a **conjugate pair**, as classically.

| $q$ | $a$ | $C_q(a)$ | $L=L_0$ | $\lambda$ | $\lvert\lambda\rvert$ |
|---|---|---|---|---|---|
| 0.5 | $a_++0.01=1.202134$ | 0.3862328 | $2.504987-0.805727i$ | $1.010581-0.086355i$ | **1.014264** |
| 0.5 | 1.5 | 0.9054651 | $0.427659-1.409443i$ | $1.229557-0.667284i$ | **1.398956** |
| 0.5 | 2 | 1.693147 | $-0.031576-0.947415i$ | $1.272175-1.390145i$ | **1.884392** |
| 0.5 | $e$ | 2.718282 | $-0.145305-0.657838i$ | $0.986293-2.102744i$ | **2.322564** |
| 1 | $a_++0.01=1.454668$ | 0.3747776 | $2.635189-0.513791i$ | $0.987610-0.192557i$ | **1.006207** |
| 1 | 1.5 | 0.4054651 | $2.306009-1.081989i$ | $0.935006-0.438709i$ | **1.032813** |
| 1 | 2 | 0.6931472 | $0.824679-1.567432i$ | $0.571624-1.086461i$ | **1.227661** |
| 1 | $e$ | 1 | $0.318132-1.337236i$ | $0.318132-1.337236i$ | **1.374557** |

**Both fixed points are repelling ($|\lambda|>1$) and $\lambda\notin\mathbb R$** at every sampled
$a>a_+(q)$, for both $q$. This is the structural prerequisite for a Kneser-type construction: the
conjugate pair is *repelling*, so the natural object is the **inverse** Schröder/Abel function
(equivalently: the attracting Koenigs coordinate of $f^{-1}$, which is entire and explicit, see §2.3).
$|\lambda|\to1^+$ as $a\downarrow a_+(q)$, at the parabolic rate $|\lambda|-1\asymp\sqrt{a-a_+}$
(§3.3). At $q=1$, $a=e$ the multiplier equals the fixed point ($\lambda_{\rm cl}=L\ln e=L$) — the
classical coincidence, reproduced.

**Deformation effect [NUMERICAL].** At fixed $a$, lowering $q$ *increases* $|\lambda|$ sharply
($q=1\to0.5$ at $a=2$: $1.2277\to1.8844$) and rotates $L$ into the **left** half-plane
($\operatorname{Re}L<0$ already at $q=0.5$, $a=2$, whereas at $q=1$ the crossing
$\operatorname{Re}L=0$ happens only near $a\approx6$: $L=0.2298-1.2664i$ at $a=3$,
$-0.1192-0.7506i$ at $a=10$). Lowering $q$ therefore *accelerates* the classical drift of the
fixed pair towards the negative real axis; this is what will collide with the branch cuts of §1.4.

### 1.4 Where $f_{q,a}$ fails to be holomorphic: $f$ is **not entire** for $q<1$ [PROVED]

From (1.1), the only singularity source is the branch point of $W$ at $-1/e$ (and its cut
$(-\infty,-1/e]$). Since $y\mapsto\alpha e^{cy}$ is entire and non-vanishing, and $c=\Phi_q(a)/q>0$ is
real for $a>e_q$:

$$\alpha e^{cy}\in(-\infty,-1/e]\iff \operatorname{Im}(cy)\in\pi(2\mathbb Z+1)\ \text{ and }\
\operatorname{Re}(cy)\ge-1-\ln\alpha .$$

So the principal branch of $f_{q,a}$ is holomorphic exactly on $\mathbb C$ minus the **family of
horizontal half-lines**
$$\boxed{\ R_k=\Bigl\{y:\ \operatorname{Im}y=\frac{(2k+1)\pi}{c},\ \operatorname{Re}y\ge
\frac{-1-\ln\alpha}{c}\Bigr\},\qquad k\in\mathbb Z .\ }\tag{1.4}$$
These are the images under $w\mapsto w/\Phi_q(a)$ of the **critical values of $\Phi_q$**: $\Phi_q'(x)=0$
at the single critical point $x_c=-1/\alpha=-q/(1-q)$, with critical values
$w_k=\Phi_q(x_c)=q(-1-\ln\alpha)+i\,q\pi(2k+1)$ — a vertical arithmetic progression of spacing $2\pi q$,
symmetric about $\mathbb R$. **At $q=1$: $\alpha\to0^+$, so $(-1-\ln\alpha)/c\to+\infty$ and every $R_k$
recedes to $+\infty$ — recovering "$a^y$ is entire".** For $q<1$ the deformed base map is **not
entire**.

**But the cut plane is connected [PROVED; referee B1].** The $R_k$ are parallel horizontal half-lines
all opening to $+\infty$ from the *finite* left endpoint $x_0:=(-1-\ln\alpha)/c$, so any two points of
$\mathbb C\setminus\bigcup_kR_k$ are joined by "go left past $x_0$, then vertically, then right":
the complement has exactly **one** component, and on $\widehat{\mathbb C}$ the set
$\bigcup_kR_k\cup\{\infty\}$ is compact and connected, so that component is **simply connected**.
Hence $f_{q,a}|_{\mathbb R_{>0}}$ has a *single-valued* analytic continuation $f_0$ to the whole cut
plane — the principal-$W$ branch of (1.1). **Any statement of the form "$L$ is in the component of
$\mathbb R$" is therefore vacuous**, and the earlier draft's use of it (old (K4), old §6.1(1)) has been
removed. What is *not* vacuous is the maximal cut-free **strip** about $\mathbb R$,
$$S_0:=\{y:|\operatorname{Im}y|<\pi/c\},$$
because $f_0$ ceases to agree with the naive $W_0$-formula's fixed-point bookkeeping once one leaves it.

**The obstruction parameter.** Set
$$r(q,a):=\frac{|\operatorname{Im}L|}{\pi/c}=\frac{|c\operatorname{Im}L|}{\pi}
=\frac{|\arg L|}{\pi}\Bigl(1+\frac{\alpha}{C_q(a)}\Bigr)
\qquad(\text{using }\arg L=C_q(a)\operatorname{Im}L\text{ from }(1.2)),$$
so $r<1\iff L\in S_0$. `scratch/parabolic_branch2.py`:

| $q\backslash a$ | 1.2 | 1.5 | 2 | 3 | 5 | 10 | 100 |
|---|---|---|---|---|---|---|---|
| 0.05 | 3.510 | 1.986 | 1.418 | 1.121 | 0.973 | 0.896 | 0.868 |
| 0.1 | 2.945 | 1.777 | 1.310 | 1.059 | 0.933 | 0.869 | 0.854 |
| 0.2 | 2.142 | 1.479 | 1.154 | 0.972 | 0.878 | 0.832 | 0.837 |
| 0.3 | 1.510 | 1.242 | 1.029 | 0.900 | 0.834 | 0.804 | 0.824 |
| 0.5 | 0.319 | 0.855 | 0.812 | 0.772 | 0.752 | 0.750 | 0.799 |
| 0.7 | — | 0.534 | 0.617 | 0.646 | 0.667 | 0.691 | 0.769 |
| 0.9 | — | 0.262 | 0.434 | 0.514 | 0.565 | 0.610 | 0.714 |
| 0.99 | — | 0.152 | 0.354 | 0.450 | 0.510 | 0.557 | 0.639 |

(— = $a\le a_+(q)$.) Three facts (`scratch/parabolic_qc.py`, 40 dps):

1. **Critical $q_c$ [NUMERICAL].** Solving $\{r=1,\ \partial_ar=0\}$ jointly:
   $$q_c=0.434015050462,\qquad a_{\rm argmax}=1.35232034 .$$
   $\max_{a>a_+(q)}r<1$ for $q>q_c$, $>1$ for $q<q_c$ ($\max_ar=1.0657,1.0374,1.0104,0.9848$ at
   $q=0.41,0.42,0.43,0.44$). *(Referee B5: the first draft's $q_c=0.43401368$ leaves an interior maximum
   $r=1.0000035>1$.)*
2. **$\sup_ar=1$ for every $q$ — the good region never has a uniform margin [NUMERICAL; referee B10].**
   $r\uparrow1$ as $a\to\infty$, $q$-independently: at $q=0.5$ and $q=0.9$ alike,
   $r=0.9528$ at $a=10^{10}$, $0.99557$ at $a=10^{100}$, $0.999564$ at $a=10^{1000}$. So the strip $S_0$
   *pinches* onto the fixed pair as $a\to\infty$, and any quantitative Kneser estimate ((N2) of §6.2)
   degenerates in that limit. **"$r<1$ for every $a$" must always be read with "margin $1-r\to0$".**
3. **$q_*(a)>0$ for *every* base [PROVED limit + NUMERICAL thresholds; referee B4].** As $q\to0^+$,
   $C_q(a)\to\infty$ and $c/C\to a/(a-1)$ while $|\arg L|\uparrow\pi$, so
   $$\lim_{q\to0^+}r(q,a)=\frac{a}{a-1}>1\qquad\text{for every finite }a>1 .$$
   Hence the obstruction exists at **every** base, below a threshold $q_*(a)>0$ decaying like
   $\sim\mathrm{const}/a$ — the first draft's "no root at all for $a\gtrsim6$" was wrong.

   | $a$ | 1.5 | 2 | $e$ | 3 | 5 | 6 | 10 | 100 |
   |---|---|---|---|---|---|---|---|---|
   | $q_*(a)$ | 0.41997269 | 0.32465607 | 0.20257560 | 0.16434299 | 0.02728494 | 0.00995648 | $1.6345\cdot10^{-4}$ | $<10^{-12}$ |
   | $\lim_{q\to0}r$ | 3.0000 | 2.0000 | 1.5820 | 1.5000 | 1.2500 | 1.2000 | 1.1111 | 1.0101 |

   (Checks: $r(10^{-6},6)=1.11468$, $r(10^{-10},6)=1.14712$; $r(10^{-6},100)=0.95007$,
   $r(10^{-10},100)=0.97055$.)

### 1.5 What $r<1$ actually means: $r<1\iff f_0(L)=L$ [PROVED]

This replaces the first draft's "sheet/component" language, which §1.4 has just shown to be vacuous.

**Proposition 1.5.** *Let $a>a_+(q)$, $C=C_q(a)$, $L=e^{-W_0(-C)}$, $c=C+\alpha$, and let $f_0$ be the
single-valued continuation of $f_{q,a}|_{\mathbb R_{>0}}$ to the cut plane (principal $W$). Then*
$$\alpha L\,e^{\alpha L}=\alpha e^{cL},\qquad\text{and}\qquad
\boxed{\ f_0(L)=L\iff |c\operatorname{Im}L|<\pi\iff r(q,a)<1 .\ }$$

*Proof.* (1.2) gives $L=e^{CL}$, so $e^{cL}=e^{(C+\alpha)L}=L\,e^{\alpha L}$ and hence
$w:=\alpha L$ satisfies $we^{w}=u:=\alpha e^{cL}$; thus $w=W_k(u)$ for exactly one branch $k$, and
$f_0(L)=W_0(u)/\alpha=L$ iff $k=0$. The range of $W_0$ is the region bounded by the curve
$\{-\eta\cot\eta+i\eta:|\eta|<\pi\}$; parametrising $w=\eta(i-\cot\eta)$ gives $\arg w=\pi-\eta$ for
$\eta\in(0,\pi)$, so on that curve $\arg w+\operatorname{Im}w=\pm\pi$, and the range of $W_0$ is exactly
$\{w:|\arg w+\operatorname{Im}w|<\pi\}$. Since $\alpha>0$, $\arg w=\arg L$, and taking imaginary parts in
$\operatorname{Log}L=CL$ gives $\arg L=C\operatorname{Im}L$; hence
$$\arg w+\operatorname{Im}w=\arg L+\alpha\operatorname{Im}L=(C+\alpha)\operatorname{Im}L=c\operatorname{Im}L,$$
whose modulus is $\pi r$. $\square$ *(The two identities are verified to $\le2\cdot10^{-30}$ at
$(q,a)=(.5,2),(.1,2),(.05,1.2),(.9,10)$ in `scratch/parabolic_qc.py`.)*

**Corollary 1.6 (the branch index; [NUMERICAL]).** When $r>1$ the branch that does fix $L$ is
$W_k$ with $k=-\lfloor(r+1)/2\rfloor$ (for $\operatorname{Im}L<0$) — so it is $W_{-1}$ only while
$1<r<3$, and $W_{-2}$ once $r>3$. Verified: $q=0.05$, $a=1.2$ ($r=3.510$) $\Rightarrow k=-2$, residual
$3\cdot10^{-42}$; $q=0.1$, $a=1.5$ ($r=1.777$), $q=0.1,0.2,0.3$, $a=2$ $\Rightarrow k=-1$.
*(Referee B3: the first draft said "$W_{-1}$" unconditionally.)*

**Corollary 1.7 (the sharpened no-go; [NUMERICAL]).** When $r>1$, $f_0$ appears to have **no** fixed
point at all: none of $L_{-4},\dots,L_4$ is fixed by $f_0$ (all residuals $>10^{-1}$ at
$(q,a)=(.05,1.2),(.1,1.5),(.1,2),(.2,2),(.3,2)$), and the referee's independent argument-principle
sweep of the strip box returns a count indistinguishable from $0$. This upgrades the first draft's
[OPEN] "could another $L_k$ substitute?" to **[NUMERICAL: no]**.

**Proposition 1.8 (the asymmetry, in its correct form; [PROVED for the identity]).** The
principal-branch **inverse** $g_0(z):=\Phi_q(z)/\Phi_q(a)$ (principal $\operatorname{Log}$) satisfies
$g_0(L)=L$ for **every** $(q,a)$ with $a>a_+(q)$ — $r>1$ included: $g_0(L)=L\iff\Phi_q(L)=L\Phi_q(a)$,
which is (1.2), and $\operatorname{Log}L$ is principal by §1.2. *(Residuals $\le3\cdot10^{-42}$ at eight
pairs spanning $r=0.61$ to $r=3.51$.)* **This does not remove the branch problem, it relocates it**
(referee B7): a $T$ built from the attracting Koenigs coordinate of $g_0$ at $L$ satisfies
$T(h)=g_0(T(h+1))$, and that is the recursion $T(h+1)=f_0(T(h))$ **only where $f_0\circ g_0=\mathrm{id}$,
i.e. only where the orbit stays in $S_0$**. So the correct slogan is:
> $r>1\iff f_0(L)\ne L$: the analytic continuation of $f|_{\mathbb R}$ over the (simply connected) cut
> plane fails to fix $L$, although its inverse $g_0$ always does. The failure is
> $f_0\circ g_0\ne\mathrm{id}$ along the orbit, not "$L$ is unreachable".

---

## 2. The Kneser-type construction: what it is, what is generic, what the deformation breaks

### 2.1 The Kneser-type construction, step by step [CITED / CITED-unverified]

*Source record verified:* H. Kneser, *Reelle analytische Lösungen der Gleichung $\varphi(\varphi(x))=e^x$
und verwandter Funktionalgleichungen*, J. reine angew. Math. (Crelle) **187** (1949), 56–67.
D. Kouznetsov, *Solution of $F(z+1)=\exp(F(z))$ in complex $z$-plane*, Math. Comp. **78** (2009), no. 267,
1647–1670 (AMS DOI `S0025-5718-09-02188-7`). W. Paulsen, S. Cowgill, *Solving $F(z+1)=b^{F(z)}$ in the
complex plane*, Adv. Comput. Math. **43** (2017), 1261–1282, DOI `10.1007/s10444-017-9524-1`.
H. Trappmann, D. Kouznetsov, *Computation of the two regular super-exponentials to base $\exp(1/e)$*,
arXiv:1105.4735 [math.CA]. **Bibliographic records verified by search; full texts were not accessed in
this pass, so no theorem numbers are asserted and the paraphrases below are marked as such.**

**Attribution, corrected (referee L1).** Kneser 1949 treats $\varphi\circ\varphi=\exp$, i.e. **base
$e$**; the extension of his construction to general $b>e^{1/e}$ is the later literature's, and at
publisher level it is Paulsen–Cowgill 2017 who state that they carry it out for general $b$. Below,
"Kneser's five steps" names the *method* (base $e$); the general-$b$ version is attributed to
Paulsen–Cowgill. **[CITED-unverified]** throughout: no full text was accessed.

For $b>e^{1/e}$ the map $E(y)=b^y$ has no real fixed point; the primary fixed points are a conjugate pair
$L,\bar L$, both **repelling** ($|\lambda|>1$, $\lambda=L\ln b$). The five steps:

1. **Schröder/Koenigs at the repelling fixed point.** $|\lambda|>1$ and $\lambda\notin\mathbb R$, so
   Koenigs applies to $E^{-1}$ (which is attracting at $L$): there is $\psi$ holomorphic near $L$,
   $\psi(L)=0$, $\psi'(L)=1$, $\psi\circ E=\lambda\psi$. Put
   $\mathcal A:=\dfrac{\log\psi}{\log\lambda}$ — an **Abel function**, $\mathcal A\circ E=\mathcal A+1$,
   holomorphic on a punctured neighbourhood/sector at $L$ and extendable by
   $\mathcal A=\mathcal A\circ E^{\circ n}-n$ (equivalently, work on a petal-like sector where $\log\psi$ has
   a single-valued branch). Its inverse $\sigma:=\mathcal A^{-1}$ solves
   $\sigma(z+1)=E(\sigma(z))=b^{\sigma(z)}$ — a *complex* tetration, but one that is **not real on
   $\mathbb R$**.
2. **The image of the real line.** Follow $\gamma:=\mathcal A(\mathbb R_{>0})$ — more precisely the image of
   the real axis (or of the curve $\{\sigma\in\mathbb R\}$) in the Abel coordinate. Because $\lambda\notin\mathbb R$,
   $\gamma$ is a *spiralling* curve; together with its conjugate it bounds a region $\Omega$ in the
   $z$-plane, invariant (up to the shift) under $z\mapsto z+1$.
3. **The Riemann map.** Let $\rho:\mathbb H\to\Omega$ (upper half-plane onto the region above $\gamma$)
   be a Riemann map normalised so that it commutes with $z\mapsto z+1$ at infinity
   ($\rho(z+1)=\rho(z)+1$ asymptotically, achieved by conjugating with $z\mapsto e^{2\pi iz}$ and mapping
   a disc). This is the one genuinely non-explicit step, and the one the numerical literature
   (Kouznetsov 2009; Paulsen–Cowgill 2017) is about. *(The first draft named specific methods —
   "Kouznetsov's integral equation", "Paulsen–Cowgill's node iteration". Referee L3: no accessed record
   supports the method names; dropped.)*
4. **Composition.** $F:=\sigma\circ\rho$ still satisfies $F(z+1)=b^{F(z)}$ (both $\sigma$ and the shift
   are preserved), and now $\rho$ has straightened the image of the real line, so $F$ maps
   $\mathbb R$ into $\mathbb R$.
5. **Schwarz reflection + normalisation.** Reflect across $\mathbb R$ to get $F$ on a full neighbourhood
   of $\mathbb R$ with $\overline{F(\bar z)}=F(z)$; shift $z$ so $F(0)=1$. Result: a real-analytic
   $F$ on $(-2,\infty)$, holomorphic on $\mathbb C\setminus(-\infty,-2]$, with
   $F(z)\to L$ as $\operatorname{Im}z\to+\infty$ and $\to\bar L$ as $\operatorname{Im}z\to-\infty$.

**Uniqueness.** That Paulsen–Cowgill 2017 "find natural conditions which force Kneser's solution to be
the unique solution", answering a conjecture of Trappmann and Kouznetsov, is **[CITED, confirmed at
publisher level]**. The *hypothesis list* — holomorphy on $\mathbb C\setminus(-\infty,-2]$ together with
the limits $F\to L,\bar L$ at $\pm i\infty$, as in Kouznetsov 2009's normalisation — is
**[CITED-unverified verbatim]** and must be read at source before any theorem quotes it. **The
operative principle is "holomorphy on a half-plane/strip plus a prescribed limit at $i\infty$", not any
real convexity.** *(This is the fact §4 has to deform.)*

### 2.2 What is generic, and what is not [PROVED / OPEN]

Steps 1–5 use only:

| step | hypothesis on the map $g$ | generic? |
|---|---|---|
| 1 | $g$ holomorphic near a fixed point $L\notin\mathbb R$, $\lambda=g'(L)$, $\vert\lambda\vert\ne1$, $\lambda\notin\mathbb R$ | **yes** — Koenigs, any such germ |
| 1' | conjugate symmetry $\overline{g(\bar y)}=g(\bar y)$ so $\bar L$ is also fixed with $\bar\lambda$ | **yes**, whenever $g$ is real on a real interval |
| 2 | the single-valued continuation $g_0$ of $g|_{\mathbb R}$ actually **fixes** $L$, and $g_0$ is injective along a region joining $\mathbb R$ to $L$ | **NOT automatic** (Prop. 1.5) |
| 3 | the region $\Omega$ is simply connected and its boundary behaves at $\pm\infty$ | **generic but delicate** |
| 4 | nothing new | yes |
| 5 | $g$ real-analytic on a real interval | **yes** |

So the construction is a *germ-plus-global-connectivity* theorem, not an "exponential" theorem. **Steps 1,
1', 4, 5 transfer verbatim to $f_{q,a}$** (§1.3: the fixed points are a conjugate pair with
$|\lambda|>1$, $\lambda\notin\mathbb R$, and $f_{q,a}$ is real on $\mathbb R_{>0}$). What the deformation
adds is exactly a **step-2 hazard**:

* **$f_{q,a}$ is not entire (§1.4).** The horizontal half-line cuts $R_k$ sit at
  $|\operatorname{Im}y|=\pi/c,3\pi/c,\dots$. This is the deformed analogue of nothing classical: $b^y$ is
  entire, so Kneser never has to check step 2 — the whole plane is available.
* **The branch obstruction.** Where $r(q,a)>1$, the single-valued $f_0$ **does not fix $L$** at all
  (Prop. 1.5): the Koenigs germ at $L$ is a germ of $W_k$-branch dynamics with $k=-\lfloor(r+1)/2\rfloor\ne0$
  (Cor. 1.6). Kneser's step 2 then has **no** analogue — its analogue lives on the Riemann surface of
  $\Phi_q^{-1}$, and the resulting $F$ would not solve $T(h+1)=M_q(a,T(h))$ for the real $M_q$ at all.
  **[PROVED that $f_0(L)\ne L$; NUMERICAL that no other $L_k$ is fixed by $f_0$ either (Cor. 1.7).]**
  *(Note this is not "$L$ is in another component" — §1.4 shows there is only one. It is a failure of
  $f_0\circ g_0=\mathrm{id}$ at $L$.)*
* **No interior critical points [PROVED].** From (1.1), $W'(u)=W/(u(1+W))$ gives
  $$f_{q,a}'(y)=\frac{c\,f_{q,a}(y)}{1+\alpha f_{q,a}(y)}\qquad\Bigl(=\frac{\Phi_q(a)}{\Phi_q'(f_{q,a}(y))}\Bigr),$$
  which never vanishes ($W=0$ only at $u=0$, unattained) and blows up exactly where $\alpha f=-1$, i.e.
  $W=-1$: **on the cuts $R_k$ and nowhere else**. So $f_{q,a}$ is a local biholomorphism on the cut plane
  and the failure of step 2 is purely about **which $W$-branch the continuation lands on**, not about
  critical points in the interior. (Contrast $b^y$, which has no critical points either — here the
  deformation costs a boundary, not a critical point.)

### 2.3 The forward/backward asymmetry — real, but it does not remove the obstruction

$g_0(z)=f_{q,a}^{-1}(z)=\bigl((1-q)z+q\operatorname{Log}z\bigr)/\Phi_q(a)$ is **elementary, with a single
logarithmic branch point at $z=0$** — exactly like $\log_b$ classically — and by Prop. 1.8 it fixes $L$
for *every* $(q,a)$, including $r>1$. Since the fixed pair is *repelling* for $f$, every construction is
naturally run on $g_0$, and the attracting Koenigs coordinate at $L$ for $g_0$ always exists.
*(Caveat: the principal cut of $\operatorname{Log}$ runs along $(-\infty,0]$ and, for $q=0.5$, $a\ge2$,
$\operatorname{Re}L<0$; one continues $\Phi_q$ across $(-\infty,0)$ — a branch choice, not a singularity.)*

**But the first draft's conclusion from this — "the deformation costs nothing on $f^{-1}$; the $W$-cuts
are a problem for forward iteration only" — does not follow (referee B7).** A $T$ built from that Koenigs
coordinate satisfies $T(h)=g_0(T(h+1))$, which is the required recursion $T(h+1)=f_0(T(h))$ **only where
$f_0\circ g_0=\mathrm{id}$, i.e. only where the orbit stays in $S_0$**. The branch information is moved,
not removed. What survives is a genuine and useful asymmetry — the backward map is elementary and
unconditionally fixes $L$ — and it is why the verdict in §6 is not "no-go" on the region $r<1$; it is not
a licence to ignore the cuts.

---

## 3. The parabolic boundary $a=a_+(q)$

### 3.1 The double fixed point and the exact jet [PROVED]

At $a=a_+(q)$: $C_q(a_+)=1/e$, the two real fixed points merge at $L=e$, $\lambda=1$. Here the **exact
inverse** is elementary, and gives the whole jet in closed form. Writing $c=\Phi_q(a_+)/q=\tfrac1e+\alpha$
and using $\Phi_q(e)=q(1+\alpha e)=qce$:
$$f_{q,a_+}^{-1}(e+u)=\frac{\Phi_q(e+u)}{\Phi_q(a_+)}
= e+\frac{1}{c}\Bigl[\Bigl(\alpha+\tfrac1e\Bigr)u+\sum_{n\ge2}\frac{(-1)^{n-1}u^n}{n\,e^n}\Bigr]
= e+u+\frac1c\sum_{n\ge2}\frac{(-1)^{n-1}}{n\,e^n}u^n .$$
Inverting the series:
$$\boxed{\ f_{q,a_+}(e+z)=e+z+a_2z^2+a_3z^3+\cdots,\qquad
a_2=\frac{1}{2ce^2}>0,\qquad a_3=\frac{1}{2c^2e^4}-\frac{1}{3ce^3}\ }\tag{3.1}$$
and the **formal (résidu itératif) invariant**
$$\boxed{\ \beta:=1-\frac{a_3}{a_2^{2}}=-1+\tfrac43ce=\tfrac13+\tfrac43\,\alpha_q\,e\ }\tag{3.2}$$
— at $q=1$, $\beta=1/3$, the classical value for $y\mapsto(e^{1/e})^y=e^{y/e}$ at $y=e$. **$\beta$ is the
first genuinely new modulus of the deformation at the parabolic boundary**, and it diverges as $q\to0$:

| $q$ | $a_+(q)$ | $c=\frac1e+\alpha_q$ | $a_2$ | $a_3$ | $\beta$ |
|---|---|---|---|---|---|
| 0.25 | 1.09298805 | 3.36787944 | 0.02009206 | $-0.00412026$ | **11.2064606** |
| 0.5 | 1.19213425 | 1.36787944 | 0.04946901 | $-0.00723806$ | **3.9577091** |
| 0.75 | 1.30500885 | 0.70121278 | 0.09650087 | $-0.00504229$ | **1.5414586** |
| 0.9 | 1.38428182 | 0.47899055 | 0.14127135 | $+0.00526797$ | **0.7360418** |
| 1 | 1.44466786 | 0.36787944 | 0.18393972 | $+0.02255588$ | **0.3333333** |

Each row is checked against `mpmath.taylor` of the actual map to $\le10^{-31}$
(`scratch/parabolic_fatou.py`; the referee re-derived (3.1)–(3.2) symbolically in $q$ and matched every
row to $\le10^{-37}$).

**Convention line (referee D).** The standard *résidu itératif* is
$\mathrm{r\acute esit}(f)=\tfrac{\mathrm{mult}(f)}2-\mathrm{index}(f)$ with
$\mathrm{index}(f)=\operatorname{Res}_0\frac{dz}{z-f(z)}=a_3/a_2^2$; for a double fixed point
$\mathrm{mult}=2$, so $\mathrm{r\acute esit}=1-a_3/a_2^2=\beta$. A reader who computes "the residue"
directly gets $\mathrm{index}|_{q=1}=2/3$; the $\beta|_{q=1}=1/3$ above **is** the literature value.

**$a_3$ vanishes exactly at [PROVED]** $c=\frac3{2e}\iff\alpha=\frac1{2e}$, i.e.
$$q^\dagger=\frac{2e}{1+2e}=0.844637596503\ldots$$
— a deformation feature with no classical analogue. *(The first draft said "near $q\approx0.85$".)*

### 3.2 Fatou coordinate: leading terms [PROVED jet; classical package, imported from Milnor §10]

$a_2>0$ makes the **attracting petal** the one on the side $z<0$ ($y<e$) and the repelling petal $z>0$.
Since $\Delta(y)=\Phi_q(y)-y\Phi_q(a_+)$ is strictly concave with a double zero at $e$, $f(y)>y$ for all
$y\ne e$: orbits below $e$ increase to $e$ and orbits above $e$ escape — so **$1$ lies in the attracting
petal's basin** and there is no orbit correction to make, exactly as in `third_strip.md` Lemma 2.1.
In the coordinate $\omega:=-1/(a_2z)=-2ce^2/z$ (the deformed analogue of `reading_c_round2.md` S1.1's
$\omega=2/u$; there $a_2=-\frac12$, $\beta=1$) the map becomes $\omega\mapsto\omega+1+\beta/\omega+O(\omega^{-2})$
and the **attracting Fatou coordinate** is
$$\boxed{\ \vartheta(z)=-\frac{1}{a_2z}+\beta\ln(-z)+\gamma z+O(z^2)\ =\ \omega-\beta\ln\omega+\text{const}+o(1),\qquad
\vartheta\circ f=\vartheta+1 .\ }\tag{3.3}$$
This has the same *shape* as `reading_c_round2.md` S1.1 ($\alpha(u)=\frac2u+\ln u+h(u)$, i.e.
$(a_2,\beta)=(-\frac12,1)$).

**Correction (referee B9): S1–S5 do *not* transfer verbatim, and this memo's first draft over-credited
them.** That file's germ is the **exact rational model** $f(u)=u-\frac{u^2}2$, $\omega=2/u$,
$F(\omega)=\frac{\omega^2}{\omega-1}=\omega+1+\frac1{\omega-1}$ *exactly*, and its proofs use exact
identities of that model — $\operatorname{Re}F(\omega)>\operatorname{Re}\omega+1$ on
$\{\operatorname{Re}\omega>1\}$; $\operatorname{Im}\omega_{n+1}=\operatorname{Im}\omega_n(1-|\omega_n-1|^{-2})$
with its telescoping drift product; the *half-plane* petal $P_\theta\subset\mathbb D$; $f^{-n}(u)\in(u_*,0)$.
For a germ that is only $\omega\mapsto\omega+1+\beta/\omega+O(\omega^{-2})$ each of these becomes an
estimate with an error term and a smallness threshold. Moreover S1–S5 are statements about the
Reading-C cocycle $\mathcal B_R$ and hypothesis (RC), which have **no counterpart** here. What §3.2
actually needs is the *classical* petal/Fatou package (Milnor §10) — imported like any other classical
input. What the project genuinely owns is **fluency**: it has already carried a parabolic germ,
its petals, orbit sums and Stokes data through a full argument once.
At $q=0.5$ the fitted $\gamma=-0.0540951$ ([NUMERICAL], from $\vartheta\circ f-\vartheta=1$ at $z=-10^{-4}$).

**The parabolic third strip.** $T_{a_+}(h):=\vartheta^{-1}\bigl(\vartheta(1)+h\bigr)$ solves (R3) with
$T(0)=1$; it is real-analytic and increasing on its domain, with $T_{a_+}(h)\uparrow e$ as $h\to+\infty$
(no longer geometrically — like $2ce^2/h$). Computed at $q=0.5$ (30 dps,
$n=6000$ orbit steps, Newton inversion; validated by $T(0)-1=-2\cdot10^{-24}$ and
$T(1)-a_+=-1.4\cdot10^{-12}$):

| $h$ | 0.5 | 1 | 1.5 | 2 | 3 |
|---|---|---|---|---|---|
| $T_{a_+(0.5)}(h)$ | 1.1031543481 | 1.1921342516 ($=a_+$) | 1.2699805600 | 1.3388699767 | 1.4558338715 |

*Independently confirmed:* the referee rebuilt $\vartheta$ from an **order-9 Fatou series** (Taylor of the
germ to order 11, $t=1/\omega$, $\vartheta(t)=\frac1t+\beta\ln t+\sum_{k\le8}e_kt^k$ solved order by order,
residual $\le2\cdot10^{-48}$) and reproduced **all ten printed digits** of every entry, with
$T_{a_+(0.5)}(1.5)=1.2699805599806154242$ ($T(0)-1=-2\cdot10^{-45}$, $T(1)-a_+=8\cdot10^{-29}$) versus
this memo's two-term-plus-$\gamma$ accuracy of $\sim10^{-12}$. Bonus value:
$T_{a_+(1)}(1.5)=1.5880085877572180004$, the classical parabolic tetration at base $e^{1/e}$.

### 3.3 The **boundary-limit half** of `third_strip.md` §10 Q2 [NUMERICAL, strong]

**Scope correction (referee B8).** Q2 as written asks whether there is a *uniform* statement in $a$ up to
$a_+(q)$, matched to a Fatou coordinate — a uniformity question about §4's $q\to1$ theorem. What is shown
below is the neighbouring, weaker statement: at **fixed** $q$ (two values), the boundary limit exists and
has a clean rate. **The uniformity-in-$a$ half of Q2 is untouched**, and the first draft's "Q2 is answered
affirmatively" / "the naive fear behind Q2 is unfounded" overclaimed twice.

*Does $T_q(a,h)$ converge as $a\uparrow a_+(q)$ at fixed $h$, and to the parabolic tetration?*
**Yes, and the convergence is exactly first order in $a_+-a$.** Using the regular-iteration form
$T_q(a,h)=\lim_n f^{-n}\bigl(L+\lambda^h(f^{\circ n}(1)-L)\bigr)$ (exact $f^{-1}=\Phi_q/\Phi_q(a)$;
$n$ chosen so $\lambda^n\approx10^{-20}$ at 45 dps), against the independently computed
$T_{a_+}$ of §3.2, at $h=1.5$ (`scratch/parabolic_limit2.py`):

| $\varepsilon=a_+-a$ | $q=0.5$: $\lambda$ | $T_q(a,1.5)-T_{a_+}(1.5)$ | ratio | $q=1$: $\lambda$ | $T-T_{a_+}$ | ratio |
|---|---|---|---|---|---|---|
| $10^{-2}$ | 0.9054935 | $-1.508633\cdot10^{-2}$ | — | 0.8172425 | $-1.630707\cdot10^{-2}$ | — |
| $10^{-3}$ | 0.9720815 | $-1.513596\cdot10^{-3}$ | 9.967 | 0.9398651 | $-1.637365\cdot10^{-3}$ | 9.959 |
| $10^{-4}$ | 0.9913910 | $-1.514091\cdot10^{-4}$ | 9.997 | 0.9807251 | $-1.638029\cdot10^{-4}$ | 9.996 |
| $10^{-5}$ | 0.9973003 | $-1.514141\cdot10^{-5}$ | 10.000 | 0.9938780 | $-1.638066\cdot10^{-5}$ | 10.000 |
| $10^{-6}$ | 0.9991486 | $-1.514145\cdot10^{-6}$ | 10.000 | 0.9980614 | $-1.637776\cdot10^{-6}$ | 10.002 |

So $T_q(a,h)=T_{a_+}(h)-K_q(h)\,(a_+-a)+O((a_+-a)^2)$: **the Koenigs family extends to the parabolic
boundary as a $C^1$ (numerically: real-analytic) family, and the boundary value is the Fatou tetration.**
The Schröder denominators $\lambda-\lambda^n$ do degenerate, but only in the *construction*, not in the
answer. The same holds at $q=1$, i.e. this is a statement about regular iteration in general, not about
the deformation.

**Corrected constants (referee C).** With the order-9 Fatou $T_{a_+}$ the ratios approach $10$
*monotonically* and the constants are
$$K_{0.5}(1.5)=1.5141462,\qquad K_1(1.5)=1.6381060 .$$
The first draft's $K_1(1.5)=1.63807$ is wrong from the 5th digit, and its $q=1$ ratio $10.002$ at
$\varepsilon=10^{-6}$ was an artefact of a $10^{-12}$-accurate $T_{a_+}$, not a real deviation. The
referee's extended run adds $\varepsilon=10^{-7}$: $-1.5141462\cdot10^{-7}$ ($q=0.5$),
$-1.6381060\cdot10^{-7}$ ($q=1$), ratios $10.0000$. Also reproduced: $(1-\lambda)/\sqrt{a_+-a}\to0.8514$
at $q=0.5$, confirming §1.3's $\asymp\sqrt{\,\cdot\,}$ remark.
**Figure:** `research/figures/parabolic_limit.png`.
**Figure:** `research/figures/parabolic_fixedpoints.png` (fixed-point locus and $|\lambda|$; note the
locus $\{e^{-W_0(-C)}:C>1/e\}$ is **the same curve for every $q$** — only the speed in $a$ differs,
a direct corollary of (1.2)).

*Caveat.* This is [NUMERICAL]. A proof is a standard-looking but non-trivial "continuity of regular
iteration at a parabolic parameter" statement; the natural route is Shishikura-type parabolic implosion
control of $\lambda\to1$, and the *right* statement is probably about the Fatou coordinate
$\vartheta_a\to\vartheta_{a_+}$ locally uniformly, from which the display above follows. **[OPEN]**

---

## 4. Selection: what replaces Koenigs convexity beyond $a_+(q)$

**What is lost [PROVED].** `third_strip.md` Theorem 3.1 selects $T_q$ by convexity of the *Koenigs
coordinate* $u=\ln|\psi\circ T|$, and Prop. 2.3 builds $\psi$ from a **real attracting** fixed point $L$
in a real immediate basin $J\ni1$. For $a>a_+(q)$ there is no real fixed point, no $J$, no real $\psi$,
hence **no Koenigs coordinate and no statement to convexify**. Worse, `third_strip_order.md` Thm 5.1
already shows that in the *natural* coordinates no finite convexity order selects even inside regime (A);
so a real-variable selection principle beyond $a_+$ is not merely missing, it is the wrong kind of object.
This is `third_strip.md` Q3 in its most acute form.

**What the literature uses instead [CITED, paraphrase].** The classical selection at $b>e^{1/e}$ is
**holomorphy plus a boundary value**, not convexity: Kneser's $F$ is holomorphic on
$\mathbb C\setminus(-\infty,-2]$ with $F(z)\to L$ as $\operatorname{Im}z\to+\infty$ and
$\overline{F(\bar z)}=F(z)$; Kouznetsov 2009 identifies it numerically by exactly these properties and
Paulsen–Cowgill 2017 prove that conditions of this type force uniqueness (answering a
Trappmann–Kouznetsov conjecture). *Full texts not accessed in this pass; the exact hypothesis list is
[CITED, unverified verbatim] and must be checked at source before any theorem statement quotes it.*

**Deformed analogue — proposed [OPEN, but concrete].** Because $M_q(a,\cdot)$ is *not* entire (§1.4), the
deformed condition must constrain the **image** as well as the domain. Proposed selection package:

> **(K1) Domain.** $T:\mathbb C\setminus(-\infty,h_{\min}]\to\mathbb C$ holomorphic, $T(h+1)=M_q(a,T(h))$,
> $T(0)=1$, with $h_{\min}$ the finite left endpoint of `third_strip.md` Prop. 2.5(4) continued past $a_+$.
> **(K2) Reality.** $\overline{T(\bar h)}=T(h)$, so $T$ is real on $(h_{\min},\infty)$.
> **(K3) Boundary value.** $T(h)\to L=e^{-W_0(-C_q(a))}$ as $\operatorname{Im}h\to+\infty$
> (hence $\to\bar L$ as $\operatorname{Im}h\to-\infty$), uniformly on vertical strips of width $1$.
> **(K4) Image normalisation — NEW, and now the honest form.** The Abel/Riemann-map region pulls back
> into the cut-free strip: $T\bigl(\{\operatorname{Im}h>0\}\bigr)\subseteq S_0=\{|\operatorname{Im}y|<\pi/c\}$,
> so that $f_0\circ g_0=\mathrm{id}$ all along the orbit and (K1)'s recursion is the one satisfied by the
> single-valued $f_0$.

**What changed here (referee B1, B2).** The first draft stated (K4) as "$T(\{\operatorname{Im}h>0\})$ lies
in the connected component of $\mathbb C\setminus\bigcup_kR_k$ containing $\mathbb R_{>0}$ and $L$", and
called it "the whole novelty of the selection problem". §1.4 shows that complement has **one** component,
so that condition was **vacuous**; and the draft's "[PROVED] (K3)+(K4) are contradictory when $r>1$" was
**false as stated** — under the strip reading it needs the unstated hypothesis $\operatorname{Re}L\ge x_0$,
which fails on a non-empty set (the referee found 509 of 9078 sampled $r>1$ points with
$\operatorname{Re}L<x_0$; extreme case $q=0.005$, $a\approx1.02183$, $r=28.73$,
$\operatorname{Re}L-x_0=-0.139$, where (K3) and the strip clause are perfectly compatible).

**The intended conclusion is nevertheless true, by a shorter argument that does not use (K4) at all
[PROVED].** If $T$ solves $T(h+1)=f_0(T(h))$ for the single-valued $f_0$ and $T(h)\to L$ as
$\operatorname{Im}h\to+\infty$ (that is (K1)+(K3)), then letting $\operatorname{Im}h\to+\infty$ in the
recursion and using continuity of $f_0$ at $L$ forces $f_0(L)=L$. By **Proposition 1.5** that holds iff
$r(q,a)<1$. Hence

$$\boxed{\ \textbf{(K1)+(K3) alone are unsatisfiable whenever }r(q,a)\ge1 ;\ }$$

and by **Corollary 1.7** no other $L_k$ can substitute for $L$ in (K3). So

$$\textbf{the selection problem is solvable at all only where }r(q,a)<1 ,$$

now for a correct reason. (K4) is *not* needed for this; it survives only as the useful image
normalisation above — which is exactly (N2) of §6.2, stated as a hypothesis rather than proved.

**Two things that do *not* work, recorded so they are not tried again.**
1. *Complex Koenigs convexity.* $\ln|\psi\circ T|$ still makes sense with the complex $\psi$ at $L$, but
   $\lambda\notin\mathbb R_{>0}$ makes $\lambda^h$ multivalued and the "$1$-periodic wobble" of Thm 3.1(1)
   becomes a $\frac{2\pi i}{\log\lambda}$-periodic wobble in the complex plane; a real convexity hypothesis
   no longer even constrains it. *(This is why Kneser needs the Riemann map: the naive Schröder solution
   $\sigma=\mathcal A^{-1}$ is a perfectly good complex solution that is simply not real.)*
2. *Vector-field/generator selection.* In regime (A), `third_strip_order.md` (2.1) makes $T_q$ the flow of
   $V=\ln\lambda\cdot\psi/\psi'$ — an *iterative-root* object. **The Kneser solution is not the flow of any
   holomorphic vector field** (the Riemann-map step is not a time-$h$ map), so the generator characterisation
   does not survive the boundary at all. Any claim that the deformed strip is "the flow of $V$" is false
   for $a>a_+(q)$.

---

## 5. Base 2: what $T_q(2,2)=4$ would require

**Fact 1 [PROVED].** $\Phi_q(a^2)-a\Phi_q(a)=q\ln a\,(2-a)$, so
$$M_q(a,a)=a^2\iff a\in\{1,2\}\qquad\text{for every }q\in(0,1).$$
$a=2$ is the **unique** base $>1$ at which the rank-$(2+q)$ operation folds onto squaring — the deformed
form of $2[r]2=4$.

**Correction, which *strengthens* the fact (referee B11(i)).** The first draft said the statement
"degenerates at $q=1$". It does not: the same expression $q\ln a\,(2-a)$ is valid for **all**
$q\in(0,1]$, and at $q=1$, $M_1(a,a)=a^a$ with $a^a=a^2\iff a\ln a=2\ln a\iff\ln a\,(2-a)=0$ — *the same
two solutions*. So the fold identity singles out $a=2$ **uniformly across the whole rank strip, classical
exponentiation included**. The genuine degeneracy is at the *other* endpoint: $\Phi_0=\mathrm{id}$,
$M_0(a,b)=ab$, so $M_0(a,a)=a^2$ for **every** $a$. Read: *for every $q\in(0,1]$; degenerate only in the
limit $q\to0^+$.* (Checked: $M_{0.5}(1.9,1.9)-1.9^2=-0.0502$, $M_{0.5}(2,2)-4=-4\cdot10^{-31}$,
$M_{0.5}(2.1,2.1)-2.1^2=+0.0606$.)

**Fact 2 [PROVED].** *Every* solution of (R3) at $a=2$ satisfies $T(2)=4$: $T(1)=f_{q,2}(1)=M_q(2,1)=2$
and $T(2)=f_{q,2}(2)=M_q(2,2)=4$. **So $T_q(2,2)=4$ costs nothing extra — it is forced by the fold
identity together with the recursion, for any continuation whatsoever.**

**Fact 3 [PROVED] — and this is the point.** $a_+(q)$ is strictly increasing in $q$ with
$\sup_qa_+(q)=a_+(1)=e^{1/e}=1.4447<2$. Hence
$$\textbf{base }2\textbf{ lies in the Kneser regime }a>a_+(q)\textbf{ for \emph{every} }q\in(0,1].$$
Numerically: $a_+(0.05)=1.0184$, $a_+(0.5)=1.1921$, $a_+(0.99)=1.4383$.

**Consequence.** As matters stand, `third_strip.md` **defines no $T_q(2,\cdot)$ at all**, so the project's
signature identity $2[r]2=4$ is, at rank $3+q$, *vacuously true of an empty set of continuations*. The
content of "$T_q(2,2)=4$" is therefore entirely in **existence + canonicity**:

* **existence** at $a=2$ $\Rightarrow$ the deformed Kneser theorem of §6, and $r(q,2)<1$, which §1.4's
  table says holds **exactly for $q>q_*(2)=0.32465607$** and fails below ($r(0.3,2)=1.029$,
  $r(0.2,2)=1.154$, $r(0.1,2)=1.310$, and $r\to2$ as $q\to0$). By §1.4(3) the obstruction exists at
  **every** base below a threshold $q_*(a)>0$ decaying like $\sim$const$/a$ — not, as the first draft
  said, only in a "small-$q$, small-$a$ corner" with "no root for $a\gtrsim6$". It is still true that the
  obstruction is *worst* there, and that this is the corner adjacent to the $q\to0$ limit
  `third_strip.md` §5 already flags as hardest;
* **canonicity**: the integer values $1,2,4,4^{?}\dots$ are forced, so the identity discriminates
  *nothing* between continuations. What $2[r]2=4$ can be made to say at rank $3+q$ is a statement about
  the *selected* $T_q(2,\cdot)$ at non-integer heights — e.g. that $h\mapsto T_q(2,h)$ interpolating
  $(0,1),(1,2),(2,4)$ is the Kneser-selected one, and how $T_q(2,\tfrac12)$ moves with $q$.
  **[OPEN, and worth a separate card once §6 lands.]**

---

## 6. Verdict

### 6.1 GO — restricted, and split into three cards

**GO** for a theorem card, in the region $\{(q,a):a>a_+(q),\ r(q,a)<1\}$ — and that region is now
*forced*, not chosen: by §4, (K1)+(K3) are unsatisfiable when $r\ge1$, so $r<1$ is **necessary**. The four
load-bearing facts are established here and are strong: the fixed points are *explicit* (1.2), the
multipliers are *explicit* (1.3), the obstruction is *explicit, computable and characterised*
($r<1\iff f_0(L)=L$, Prop. 1.5), and the parabolic boundary is *not* a barrier from below (§3.3).
Nothing in the deformation touches steps 1, 1′, 4, 5 of §2.1. **Caveat carried forward (§1.4(2)):**
$\sup_ar=1$ for every $q$, so the region is never uniformly comfortable and (N2) must be proved with a
margin that degenerates as $a\to\infty$.

**Candidate Theorem (Deformed Kneser third strip).** *Fix $q\in(0,1]$ and $a>a_+(q)$ with $r(q,a)<1$.
Put $C=C_q(a)$, $L=e^{-W_0(-C)}$, $\lambda=L(qC+1-q)/((1-q)L+q)$, $c=C+\alpha_q$. Then:*
1. *(§1, PROVED here) The single-valued continuation $f_0$ of $M_q(a,\cdot)|_{\mathbb R_{>0}}$ to the
   simply connected cut plane $\mathbb C\setminus\bigcup_kR_k$ is holomorphic and locally injective, and
   fixes $L$ and $\bar L$ — the latter exactly because $r(q,a)<1$ (Prop. 1.5) — with
   $\lambda\notin\mathbb R$, $|\lambda|>1$.* (The first draft's clause "…which contains $\mathbb R_{>0}$,
   $L$, $\bar L$ in one component" was empty: there is only one component, always.)
2. *(TO PROVE) There is a unique $T_q(a,\cdot)$ satisfying (K1)–(K3) of §4 — with (K4) as the image
   normalisation under which the construction is carried out (= (N2)). By §4, $r(q,a)<1$ is not just a
   convenience: (K1)+(K3) are unsatisfiable without it.*
3. *(TO PROVE) $T_q(a,\cdot)$ is real-analytic and strictly increasing on $(h_{\min},\infty)$,
   $T_q(a,0)=1$, $T_q(a,1)=a$, and — at $a=2$ — $T_q(2,2)=4$ (§5, PROVED).*
4. *(TO PROVE) $(q,a)\mapsto T_q(a,h)$ is real-analytic, and $T_q(a,\cdot)\to$ Kneser's classical
   tetration as $q\to1^-$.*

Item 4's $q\to1$ half is the safest: by §1.4 the cuts $R_k$ recede to $+\infty$ as $q\to1^-$, so the
deformed construction converges to the classical one by a continuity-of-Riemann-map argument — the same
shape as `third_strip.md` §4's $q\to1$ theorem, one rank up.

### 6.2 Machinery split

| ingredient | status | source |
|---|---|---|
| Koenigs at a repelling fixed point, $\lambda\notin\mathbb R$ | **classical, import** | Koenigs 1884; Milnor **§8** |
| Abel function $\mathcal A=\log\psi/\log\lambda$, $\sigma=\mathcal A^{-1}$ | **classical, import** | Kneser 1949 (base $e$), step 1 |
| Riemann map commuting with $z\mapsto z+1$; boundary behaviour | **classical, import** (delicate) | Kneser 1949 step 3; general $b$: Paulsen–Cowgill 2017 |
| Schwarz reflection, normalisation $T(0)=1$ | **classical, import** | Kneser 1949 steps 4–5 |
| uniqueness from holomorphy + limit at $i\infty$ | **classical, adapt** | Paulsen–Cowgill 2017 |
| parabolic petals, Fatou coordinate, horn maps | **classical, import** | Milnor **§10** (*not* owned; see §3.2) |
| prior experience carrying a parabolic germ through a full argument | **project fluency, not reusable statements** | `reading_c_round2.md` S1–S5 |
| closed forms (1.1)–(1.3), (3.1)–(3.2) | **PROVED here** (1.1 restates `DEFINITIONS.md` §2) | this memo |
| **(N1)** cut geometry $R_k$, the parameter $r(q,a)$, and $r<1\iff f_0(L)=L$ | **NEW, done** | §1.4–§1.5 — *no classical analogue* |
| **(N2)** invariance: the Abel/Riemann-map region pulls back into $S_0$, with a margin that survives $1-r\to0$ | **NEW, the real work** | §4 (K4) |
| **(N3)** selection package (K1)–(K3) and its uniqueness proof | **NEW** | §4 |
| **(N4)** continuity at the parabolic boundary from **above** ($a\downarrow a_+$) | **NEW, hard** | §6.3 |
| **(N5)** $q\to1$ degeneration to classical Kneser | **NEW, easy-ish** | §6.1(4) |

**Honest weight (referee B9, revised down from the first draft's 70/30):** ~55–60% classical import,
~40–45% genuinely new. The revision is entirely the parabolic row: `reading_c_round2.md` S1–S5 are exact
identities for the rational germ $u-\frac{u^2}2$ and statements about the Reading-C cocycle, so they are
*experience*, not reusable lemmas; the petal/Fatou package must be imported from Milnor §10 like any
other classical input. **(N2) remains the only step that can sink the theorem**, and it now has a second
obstruction to clear — the $a\to\infty$ pinch of §1.4(2). (N1) is done.

### 6.3 What is *not* GO

* **The full region $a>a_+(q)$ — now a genuine NO-GO, not merely open.** For $q<q_*(a)$ (e.g.
  $q<0.32465607$ at $a=2$; and by §1.4(3) such a threshold exists at **every** base) we have $r>1$, hence
  $f_0(L)\ne L$ (Prop. 1.5), hence **(K1)+(K3) have no solution at all** (§4) — no reference to (K4)
  needed. Corollary 1.7 says no other $L_k$ substitutes. So below $q_*(a)$ the verdict is a **no-go for
  the (K1)–(K3) package**, upgrading the first draft's [OPEN]. What remains open is whether some
  *different* package — a tetration valued on the Riemann surface of $\Phi_q^{-1}$, or normalised at a
  fixed point of a different branch — is meaningful there. **[OPEN]** This is still the single most
  interesting new question the memo produces, and it is a *deformation phenomenon*, not a technicality.
  Note also the branch index is $W_{-1}$ only for $1<r<3$ and $W_{-2}$ beyond (Cor. 1.6).
* **Continuity at $a\downarrow a_+(q)$.** §3.3 proves nothing about the Kneser side. Approaching a
  parabolic parameter *from the side where the fixed points are complex* is exactly parabolic implosion,
  where discontinuity is the norm. Trappmann–Kouznetsov's title supports only that **two** regular
  super-exponentials exist at $b=e^{1/e}$; the inference that the limit may be *neither* of them, or may
  fail to exist, is **this memo's editorial judgement, not the source's** (referee L5).
  **Do not assert $\lim_{a\downarrow a_+}T_q(a,\cdot)=T_{a_+}$ without proof.** [OPEN]
* **Any real-variable selection.** Dead (§4). Do not attempt a convexity axiom beyond $a_+$.
* **Lean.** Out of reach: Riemann mapping is not in Mathlib in usable form.

### 6.4 Recommended next cards

1. **Card A (structure, low risk) — narrowed scope (referee B11(ii)).** `third_strip.md` §8 has four
   bullets. Only the **second** (parabolic, "$a=a_+(q)$ … a Fatou coordinate $\vartheta$ replaces $\psi$;
   not treated here") is genuinely dischargeable today: §3.1's jet is [PROVED], §3.2's Fatou coordinate
   is classical, and $T_{a_+}(h):=\vartheta^{-1}(\vartheta(1)+h)$ is canonical (independent of
   $\vartheta$'s additive normalisation). The **first** bullet ($a>a_+$) must keep "out of scope" until
   Card B lands — §1 describes the *map* $f_{q,a}$, not the continuation $T_q$, and §5 says the strip
   defines no $T_q(2,\cdot)$ there; what §1–§1.5 earn is an added **structure paragraph inside** that
   bullet (fixed points, multipliers, $R_k$, $r<1\iff f_0(L)=L$). §5's base-2 facts are statements about
   $M_q$, not about the strip, and belong elsewhere (they do not bear on §8 at all).
2. **Card B (the Kneser theorem).** Items 2–4 of §6.1, with (N2) as the gate. **Prerequisite, now
   hardened:** read Kneser 1949 and Paulsen–Cowgill 2017 **at source** — referee L1 shows the first
   draft's picture of who proved what for general $b$ was already off, so the card should not be opened
   before that reading.
3. **Card C — re-scoped (referee B8).** Not "Q2, now cheap". Prove the **boundary limit**
   $\vartheta_a\to\vartheta_{a_+}$ locally uniformly as $a\uparrow a_+$, which yields §3.3. Q2's actual
   content — *uniformity in $a$* for the $q\to1$ estimates of `third_strip.md` §4 — is a separate and
   harder question that this memo does not touch.

---

## 7. Reproduction

```
.venv/bin/python scratch/parabolic_fixedpoints.py   # §1.2-1.3 tables, q=1 sanity check
.venv/bin/python scratch/parabolic_branch.py        # §1.4 cut geometry
.venv/bin/python scratch/parabolic_branch2.py       # §1.4 r(q,a) table
.venv/bin/python scratch/parabolic_qc.py            # §1.4 q_*(a), q_c, sup_a r; §1.5-1.8 Prop/Cors
.venv/bin/python scratch/parabolic_fatou.py         # §3.1 jet + beta table (vs mpmath.taylor)
.venv/bin/python scratch/parabolic_limit.py         # §3.2 T_{a_+}(h), §3.3 first pass
.venv/bin/python scratch/parabolic_limit2.py        # §3.3 convergence rate, q=0.5 and q=1
.venv/bin/python scratch/parabolic_base2.py         # §5 base-2 facts
.venv/bin/python scratch/parabolic_figs.py          # research/figures/parabolic_fixedpoints.png
.venv/bin/python scratch/parabolic_figs2.py         # research/figures/parabolic_limit.png
```

All computations at 25–45 dps (mpmath). Nothing in `theorems/`, `paper*/` or `lean/` was modified.

---

## 8. Referee round 1 — changes

Referee report: `research/feasibility_parabolic_REFEREE.md` (referee-parabolic, 2026-08-27). Every
closed form and every numerical table in §1–§5 was independently reproduced there; the verdict and the
GO region survive. Below, each numbered item is the referee's tag.

**Wrong — fixed.**

| # | what was wrong | where fixed |
|---|---|---|
| **B1** | $\mathbb C\setminus\bigcup_kR_k$ was called multi-component; it is **connected** (parallel half-lines with finite left endpoints) and simply connected in $\widehat{\mathbb C}$. Old (K4)'s "component" clause and §6.1(1)'s "one component" clause were therefore vacuous. | §1.4 (new connectivity paragraph, $S_0$ introduced), §4 (K4) rewritten, §6.1(1) rewritten, §2.2 table row 2 |
| **B2** | §4's "[PROVED] (K3)+(K4) contradictory when $r>1$" was **false** — needs the unstated $\operatorname{Re}L\ge x_0$, which fails (e.g. $q=0.005$, $a\approx1.0218$). | §4: replaced by the (K4)-free argument $T\to L\Rightarrow f_0(L)=L$, which fails iff $r>1$ |
| **B3** | "the branch is $W_{-1}$" stated unconditionally; it is $W_{-2}$ once $r>3$. | new Cor. 1.6, $k=-\lfloor(r+1)/2\rfloor$; §6.3 |
| **B4** | "no root for $a\gtrsim6$; $r<1$ for every $q$" was **false**: $r\to a/(a-1)>1$ as $q\to0$ at every base, so $q_*(a)>0$ always; $q_*(6)=0.00995648$. | §1.4(3) with the limit and a corrected threshold table incl. $a=6,10,100$; §5 bullet rewritten |
| **B5** | $q_c=0.43401368$ leaves an interior max $r=1.0000035$. | recomputed jointly with $\partial_ar=0$: $q_c=0.434015050462$, $a_{\rm argmax}=1.35232034$ — §1.4(1), executive summary, §6 |
| **B11(i)** | "$M_q(a,a)=a^2\iff a\in\{1,2\}$ … degenerates at $q=1$" — no degeneracy at $q=1$ (same two roots); the degeneracy is at $q=0$. | §5 Fact 1, now *strengthened*: uniform over $q\in(0,1]$, degenerate only as $q\to0^+$ |
| **L1** | the general-$b$ Kneser construction attributed to Kneser 1949 (base $e$ only). | §2.1 attribution paragraph; §6.2 table rows |
| **L4** | "Milnor §8" cited for machinery that is parabolic. | §6.2: §8 for Koenigs, **§10** for petals/Fatou |

**Overstated — reworded.**

| # | overstatement | where |
|---|---|---|
| **B0** | (1.1) billed as new; it restates `DEFINITIONS.md` §2. | §1.1 "Not new here" |
| **B6** | §1.2's headline stated unconditionally; true for the *equation*, not for the principal branch when $r>1$. Also "$L_k$, $k\in\mathbb Z$" solve a *branch* of (1.2), not (1.2). | §1.2 rewritten with the caveat and the $\operatorname{Im}W_0\in(0,\pi)$ remark |
| **B7** | "the deformation costs nothing on $f^{-1}$" — the load-bearing sentence. The asymmetry is real (and stronger: $g_0$ fixes $L$ for **every** $(q,a)$, new Prop. 1.8) but the conclusion does not follow: the recursion holds only where $f_0\circ g_0=\mathrm{id}$. | §2.3 retitled and rewritten; Prop. 1.8 added in §1.5 |
| **B8** | "Q2 answered affirmatively". Q2 asks for **uniformity in $a$**; what is shown is the boundary limit at fixed $q$. | §3.3 retitled + scope-correction paragraph; §6.4 Card C re-scoped |
| **B9** | `reading_c_round2.md` S1–S5 "transfer verbatim" — they are exact identities for $u-\frac{u^2}2$ and statements about the Reading-C cocycle. This inflated the machinery split. | §3.2 correction paragraph; §6.2 table + weight revised **70/30 → 55–60 / 40–45** |
| **B10** | the GO region read as comfortable; in fact $\sup_ar=1$ for every $q$ and the strip pinches as $a\to\infty$. | §1.4(2); executive summary; §6.1 caveat; (N2) in §6.2 |
| **B11(ii)** | "§8's out-of-scope could be replaced today" — only the **parabolic** bullet is dischargeable. | §6.4 Card A narrowed |
| **L3** | named numerical methods ("integral equation", "node iteration") unsupported by any accessed record. | §2.1 step 3, dropped |
| **L5** | the "may be neither candidate" warning presented as the source's. | §6.3, marked as this memo's judgement |

**Upgrades adopted from the referee.**

* **Prop. 1.5** ($r<1\iff f_0(L)=L$, with the $\arg w+\operatorname{Im}w$ characterisation of $W_0$'s
  range) — turns the memo's central numerical observation into a proof, and re-derives the GO region.
* **Cor. 1.7**: when $r>1$, no $L_k$ ($|k|\le4$) is fixed by $f_0$ and an argument-principle sweep finds
  none — the first draft's [OPEN] becomes [NUMERICAL: no], and §6.3 becomes a **no-go** for (K1)–(K3).
* **Prop. 1.8**: $g_0(L)=L$ unconditionally.
* **§3.1**: résidu-itératif convention line ($\mathrm{index}=2/3$ vs $\beta=1/3$ at $q=1$) and the closed
  form $q^\dagger=\frac{2e}{1+2e}=0.844637596503$ for $a_3=0$.
* **§3.2–§3.3**: the referee's order-9 Fatou series reproduced $T_{a_+}$ to all ten printed digits
  independently ($T_{a_+(0.5)}(1.5)=1.2699805599806154242$); corrected $K_1(1.5)=1.6381060$ and
  $T_{a_+(1)}(1.5)=1.5880085877572180004$; the $10.002$ ratio was a precision artefact.
* **`scratch/parabolic_qc.py`** rewritten so every quoted threshold, $q_c$, $\sup_ar$ probe, branch index
  and residual in §1.4–§1.5 regenerates.

**Unchanged.** The verdict (**GO** on $\{a>a_+(q),\ r(q,a)<1\}$); all closed forms (1.1)–(1.4),
(3.1)–(3.2); the fixed-point and $\beta$ tables; §3.2–§3.3's numbers to the digits printed; §5 Facts 1–3;
the "full texts not accessed" disclaimer on all four literature items.
