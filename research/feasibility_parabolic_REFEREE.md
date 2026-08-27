# Referee report — `research/feasibility_parabolic.md`

**Card:** e22b8247 · **Referee:** referee-parabolic (adversarial; complex dynamics / special functions)
**Date:** 2026-08-27 · **Target:** `research/feasibility_parabolic.md` (527 lines, §1–§7)
**Method:** every closed form re-derived from `DEFINITIONS.md` §2/§7 without reading the author's
scripts first; every numerical table recomputed at 30–50 dps with independently written code
(`sympy` for the jet, an order-9 Fatou series for the parabolic tetration); two web checks on the
literature. Scratch code lives in the session scratchpad, not in the repo.

**Bottom line.** The mathematical core is sound and reproduces exactly. The verdict **GO on
`{a>a₊(q) : r(q,a)<1}` stands**, but it stands for a *different reason* than the memo gives, three
numerical/logical claims are wrong, and two "already owned machinery" claims are overreach that
inflate the feasibility estimate. Details and a ranked fix list below.

---

## A. What I reproduced, independently and exactly

| memo item | verdict |
|---|---|
| (1.1) $\Phi_q^{-1}(w)=\alpha^{-1}W(\alpha e^{w/q})$, $f_{q,a}(y)=\alpha^{-1}W(\alpha e^{cy})$, $c=\Phi_q(a)/q=C_q(a)+\alpha$ | **correct** (see B0 on novelty) |
| (1.2) fixed-point equation $\operatorname{Log}y=C_q(a)\,y$ | **correct**; re-derived from $\Phi_q(y)=y\Phi_q(a)$ |
| (1.3) $\lambda=L(qC+1-q)/((1-q)L+q)$ | **correct**; $=\Phi_q(a)/\Phi_q'(L)$ identically, and matches a numerical derivative of the principal branch to $\le5\cdot10^{-41}$ at $(q,a)=(.5,1.5),(.5,2),(.9,3)$ |
| §1.3 fixed-point table, all 8 rows | **reproduced** to every printed digit (using exact $a_+(q)+10^{-2}$; the $a$-column prints a rounded label, which is fine but will not regenerate the row) |
| $q=1$ check $L=-W(-\ln a)/\ln a$, $\lambda_{\rm cl}=L\ln a$ | **reproduced**; at $a=e$ the coincidence $\lambda=L$ holds |
| (1.4) cuts $R_k$: $\operatorname{Im}y=(2k+1)\pi/c$, $\operatorname{Re}y\ge(-1-\ln\alpha)/c$ | **correct**; re-derived from $\Phi_q'(x)=0$ at $x_c=-1/\alpha$, critical values $w_k=q(-1-\ln\alpha)+iq\pi(2k+1)$ |
| $f'=cf/(1+\alpha f)$, no interior critical points | **correct** |
| §1.4 $r(q,a)$ table (8×7) | **every entry reproduced** to the printed digits |
| $q_*(1.5),q_*(2),q_*(e),q_*(3),q_*(5)$ | **reproduced**: $0.4199727,\,0.3246561,\,0.2025756,\,0.1643430,\,0.0272849$ |
| large-$a$: $r=0.9528,0.9848,0.9956$ at $a=10^{10},10^{30},10^{100}$, $q$-independent | **reproduced** |
| (3.1)–(3.2) $a_2=\frac1{2ce^2}$, $a_3=\frac1{2c^2e^4}-\frac1{3ce^3}$, $\beta=1-\frac{a_3}{a_2^2}=\frac13+\frac43\alpha_qe$ | **verified symbolically** (sympy, exact in $q$); $\beta|_{q=1}=1/3$ |
| §3.1 $\beta$-table (5 rows) | **reproduced**; each $a_2,a_3$ agrees with `mpmath.taylor` of the true germ to $\le10^{-37}$ |
| §3.2 $T_{a_+(0.5)}(h)$ at $h=0.5,1,1.5,2,3$ | **reproduced to all 10 printed digits** by a *different* method (order-9 Fatou series, §C below) |
| §3.3 rate: ratio $\to10.000$ per decade, both $q$ | **reproduced and improved** (§C) |
| §5 Fact 1 $\Phi_q(a^2)-a\Phi_q(a)=q\ln a\,(2-a)$ | **correct** |
| §5 Fact 2 ($T(2)=4$ forced), Fact 3 ($\sup_qa_+=e^{1/e}<2$) | **correct** |

Nothing in the closed-form algebra is wrong. The memo is unusually reproducible.

---

## B. Claims that are wrong, or overstated

### B0. (1.1) is not new to this memo — it is already in `DEFINITIONS.md` §2 [presentation]
`DEFINITIONS.md` §2 already boxes $\Phi_q^{-1}(s)=\frac1\alpha W(\alpha e^{s/q})$ and
$M_q(a,b)=\frac1\alpha W(\alpha a^be^{\alpha ab})$; since $\alpha a^ye^{\alpha ay}=\alpha e^{cy}$ with
$c=\alpha a+\ln a=\Phi_q(a)/q$, (1.1) *is* that identity. Calling it "the single most useful formula
in this memo" is fine rhetorically; labelling it a new [PROVED] result is not. Cite §2 and keep the
credit for the *consequences* (1.2)–(1.4), which are genuinely new.

### B1. $\mathbb C\setminus\bigcup_kR_k$ is **connected** — so (K4) as literally written is vacuous [WRONG]
The $R_k$ are parallel horizontal half-lines, all opening to $+\infty$, with **finite** left
endpoints at $\operatorname{Re}y=x_0:=(-1-\ln\alpha)/c$. Any two points of the complement are joined
by "go left past $x_0$, then vertically, then right". So the complement has exactly **one**
component (and on $\widehat{\mathbb C}$, $\bigcup R_k\cup\{\infty\}$ is compact and connected, so
that component is even simply connected — which is why the principal branch is a single-valued
analytic continuation of $f|_{\mathbb R}$ over the whole cut plane). Consequences:

* §1.4's "$r<1\iff$ the fixed pair lies in the **same cut-free strip** as $\mathbb R$" is **right**
  (strip $|\operatorname{Im}y|<\pi/c$); the accompanying "on the principal sheet /
  same component" gloss is **wrong**.
* **(K4)** — "$T(\{\operatorname{Im}h>0\})$ lies in the connected component of
  $\mathbb C\setminus\bigcup R_k$ containing $\mathbb R_{>0}$ and $L$" — constrains nothing. Its
  "i.e." clause ($|\operatorname{Im}T|<\pi/c$ where $\operatorname{Re}T\ge x_0$) is a **strictly
  stronger, inequivalent** condition. The two halves of (K4) must be separated; only the second is
  usable, and it is an *imposed normalisation*, not a consequence of the recursion.
* §6.1 Theorem item 1's "…which contains $\mathbb R_{>0}$, $L$ and $\bar L$ in one component" is
  true for **every** $(q,a)$, $r>1$ included. As a hypothesis it is empty.

### B2. §4's "[PROVED, given the definitions] (K3)+(K4) become contradictory when $r>1$" is **false as stated** [WRONG]
Under the literal (K4) it is vacuous (B1). Under the strip reading it needs the unstated extra
hypothesis $\operatorname{Re}L\ge x_0$, and **that hypothesis fails on a non-empty set**. Scanning
$q\in(0,1)$, $a>a_+(q)$ (9078 samples with $r>1$), **509 have $\operatorname{Re}L_0<x_0$** — the
fixed pair sits strictly to the *left* of every cut endpoint, where the strip clause imposes
nothing. Extreme case $q=0.005$, $a\approx1.02183$: $r=28.73$, $\operatorname{Re}L_0-x_0=-0.139$.
There (K3) and (K4) are perfectly compatible.

**The intended conclusion is nevertheless true, by a shorter and correct argument that does not use
(K4) at all:** if $T$ solves $T(h+1)=f_0(T(h))$ for the principal branch $f_0$ and
$T(h)\to L$ as $\operatorname{Im}h\to+\infty$, then continuity of $f_0$ at $L$ forces $f_0(L)=L$.
And $f_0(L)\ne L$ exactly when $r>1$ (verified below). So **(K3) alone is already unsatisfiable when
$r>1$**; (K4) is redundant for this purpose and should be deleted or re-motivated.

### B3. The sheet index is not always $W_{-1}$ [WRONG, minor]
Card comment and §6.3 say "the pair is fixed by $W_{-1}$, not $W_0$". True only for $1<r<3$. At
$q=0.05$, $a=1.2$ ($r=3.510$) the branch is $W_{-2}$ ($|f_{-2}(L)-L|<10^{-41}$, $|f_{-1}(L)-L|=0.264$).
Empirical rule (Im $L<0$): $k=-\lfloor(r+1)/2\rfloor$. State it that way or say "a non-principal branch".

### B4. "no root at all for $a\gtrsim6$ (then $r<1$ for **every** $q$)" is **false** [WRONG, consequential]
As $q\to0^+$: $C_q(a)=\alpha(a-1)+\ln a\to\infty$, $c=C+\alpha$, so $c/C\to a/(a-1)$; and
$|\arg L_0|\uparrow\pi$ as $C\to\infty$. Hence
$$\lim_{q\to0^+}r(q,a)=\frac{a}{a-1}>1\qquad\text{for every finite }a>1 .$$
So $q_*(a)>0$ for **every** base. Checks: $q_*(6)=0.0099565$ (the memo says no root exists);
$r(10^{-6},6)=1.1147$, $r(10^{-10},6)=1.1471$; $r(10^{-6},100)=0.95007$, $r(10^{-10},100)=0.97055$,
limit $1.0101$. §5's "the sheet obstruction bites precisely in the small-$q$, small-$a$ corner" must
become "for every base, below a threshold $q_*(a)>0$ that decreases like $\sim$const$/a$".

### B5. $q_c$ is wrong in the 7th digit [WRONG, minor]
Memo: $q_c=0.43401368$ (8 digits quoted). Solving $\{r(q,a)=1,\ \partial_ar(q,a)=0\}$ at 40 dps:
$$\boxed{q_c=0.43401505046,\qquad a_{\rm argmax}=1.35232034 } .$$
At the memo's value the interior maximum is $r=1.0000035>1$. The memo's own bracketing row
($q=0.43\Rightarrow1.01043$, $q=0.44\Rightarrow0.98485$ — both reproduced) is consistent with mine.
Also reproduced: interior $\max_ar=1.09560$ at $a=1.30811$ for $q=0.4$ (memo "$\approx1.31$").

### B6. §1.2's headline needs the sheet qualifier [OVERSTATED]
"**The fixed points of $f_{q,a}$ are exactly the fixed points of $y\mapsto a_{\rm eff}^y$**" is true
for the *multivalued* equation $\log y=C_q(a)y$ and false for the principal branch precisely when
$r>1$ — which §1.4 then says. §1.2, the abstract and §6.1(1) state it unconditionally. Two further
precisions: (i) $L_0=e^{-W_0(-C)}$ *always* solves the equation with the **principal** $\operatorname{Log}$
(because $\operatorname{Im}W_0(-C)\in(0,\pi)$ for $C>1/e$) — worth saying, it is what makes B7 work;
(ii) "$L_k=e^{-W_k(-C)},k\in\mathbb Z$" solves a *branch* of the equation, not $\operatorname{Log}y=Cy$;
drop the unqualified "$k\in\mathbb Z$".

### B7. §2.3 "the $W$-cuts are a problem for forward iteration only … the deformation costs nothing" [OVERSTATED — and this is the load-bearing sentence of the GO verdict]
New fact, which I verified and which the memo does not state: the principal-branch **inverse**
$g_0(z)=\Phi_q(z)/\Phi_q(a)$ (principal $\operatorname{Log}$) fixes $L_0$ for **every** $(q,a)$,
$r>1$ included — residual $\le6\cdot10^{-32}$ at $(q,a)=(.05,1.2),(.1,1.5),(.1,2),(.2,2),(.3,2),(.5,2),(.5,10^6),(.9,10)$,
i.e. at $r=3.51,1.78,1.31,1.15,1.03,0.81,0.92,0.61$. So the asymmetry the memo asserts is real and
*stronger* than claimed. But that is exactly why the conclusion drawn from it does not follow: a $T$
built from the attracting Koenigs coordinate of $g_0$ at $L_0$ satisfies $T(h)=g_0(T(h+1))$ and
satisfies the (R3) recursion $T(h+1)=f_0(T(h))$ **only where $f_0\circ g_0=\mathrm{id}$**, i.e. only
where the orbit stays in the strip $|\operatorname{Im}y|<\pi/c$. The branch information is moved, not
removed. Correct formulation of the obstruction:
> $r>1$ $\iff$ $f_0(L)\ne L$ $\iff$ the analytic continuation of $f|_{\mathbb R}$ over the (simply
> connected) cut plane fails to fix $L$, although $g_0$ does. The failure is $f_0\circ g_0\ne\mathrm{id}$
> along the orbit, not "$L$ is unreachable".

Supporting evidence for the strong form: when $r>1$ I found **no fixed point of $f_0$ at all** — none
among $L_{-4},\dots,L_4$ at $(q,a)=(.1,2),(.2,2),(.3,2),(.05,1.2),(.1,1.5)$ (all residuals $>10^{-2}$),
and an argument-principle sweep of the strip box returns a count indistinguishable from $0$. This
upgrades the memo's §6.3 [OPEN] ("could another $L_k$ on the principal sheet replace it?") to
**[NUMERICAL: no]** and makes the no-go below $q_*(a)$ sharper than the memo claims.

### B8. "Q2 of `third_strip.md` §10 is answered affirmatively" [OVERSTATED]
Q2 as written asks: *"All $q\to1$ estimates are on compacta of (A); as $a\uparrow a_+(q)$ the
Schröder denominators degenerate. Is there a **uniform statement** up to the parabolic boundary,
matched to a Fatou coordinate?"* — it is a uniformity question about §4's $q\to1$ theorem. The memo
answers a neighbouring question (existence and rate of the boundary limit at **fixed** $q$, at two
values of $q$), numerically. That is a real and welcome result, but it is not Q2, and "answered
affirmatively" plus "the naive fear behind Q2 is unfounded" overclaims twice. §6.4 Card C ("Q2, now
cheap") inherits the error. Recommended wording: "answers the boundary-limit half of Q2
numerically; the uniformity-in-$a$ half of Q2 is untouched."

### B9. `reading_c_round2.md` S1–S5 does **not** transfer verbatim [OVERSTATED — largest machinery error]
§3.2 says S1.1–S1.5 "transfer to $f_{q,a_+}$ with no change of argument — only the constants move",
and §6.2 books them as "already in the project", which is what produces the "$\approx70\%$ already
owned" split. Reading S1 at source: that file's germ is the **exact rational model**
$f(u)=u-\frac{u^2}{2}$, $\omega=2/u$, $F(\omega)=\frac{\omega^2}{\omega-1}=\omega+1+\frac1{\omega-1}$
*exactly*. Its proofs use, verbatim and exactly:
$\operatorname{Re}F(\omega)>\operatorname{Re}\omega+1$ on $\{\operatorname{Re}\omega>1\}$;
$\operatorname{Im}\omega_{n+1}=\operatorname{Im}\omega_n(1-|\omega_n-1|^{-2})$ and its telescoping
drift product $c\ge\frac{\theta-2}{\theta-1}$; the *half-plane* petal
$P_\theta=\{\operatorname{Re}\omega>\theta\}\subset\mathbb D$; and $f^{-n}(u)\in(u_*,0)$ for the
polynomial (S1.5). None of these survives for a germ that is only
$\omega\mapsto\omega+1+\beta/\omega+O(\omega^{-2})$ — each becomes an estimate with an error term and
a smallness threshold. Worse, S1–S5 are statements about the Reading-C cocycle $\mathcal B_R$ and
hypothesis (RC), objects with no counterpart in the tetration problem: what §3.2 actually needs is
the *classical* petal/Fatou package (Milnor §10), not S1–S5. Keep the sentence "the project has
already handled a parabolic germ, so the team is fluent" — delete "transfers verbatim", and re-weight
§6.2 accordingly (see D).

### B10. The $\sup_ar=1$ pinch is buried [OVERSTATED headline]
For **every** $q$, $r(q,a)\uparrow1$ as $a\to\infty$ ($q$-independently: $0.99557$ at $a=10^{100}$,
$0.999564$ at $a=10^{1000}$ for both $q=0.5$ and $q=0.9$). So the GO region is *never* uniformly
good: the strip $|\operatorname{Im}y|<\pi/c$ pinches onto the fixed pair as $a\to\infty$, and any
quantitative Kneser estimate (region $\Omega$, Riemann map, (N2)) degenerates in that limit. The
memo records the numbers honestly in §1.4 but the verdict line ("GO … for $q>q_c$, where it holds
for every $a>a_+(q)$") reads as if the region were comfortable. Say "$r<1$ with margin
$1-r\to0$ as $a\to\infty$".

### B11. The two "flag to Ethan" claims

**(i) "$M_q(a,a)=a^2$ iff $a\in\{1,2\}$ for every $q<1$; at $q=1$ the uniqueness statement
degenerates." — the identity is right; the degeneracy claim is FALSE, and the degeneracy is at
$q=0$.**
Three lines: $\Phi_q(a^2)-a\Phi_q(a)=q\ln a\,(2-a)$ for **all** $q\in(0,1]$ (at $q=1$, $\Phi_1=\ln$
and $\ln a^2-a\ln a=\ln a\,(2-a)$ — the *same* expression). Its zero set on $a>0$ is $\{1,2\}$ for
every $q\in(0,1]$. Concretely at $q=1$: $M_1(a,a)=a^a$ and $a^a=a^2\iff a\ln a=2\ln a\iff\ln a(2-a)=0
\iff a\in\{1,2\}$ — *exactly the same two solutions, not a degeneracy*. What the memo's parenthetical
("the identity $\ln a^2=2\ln a$ is universal") describes is not the condition being solved. The
genuine degeneracy is at the **other** endpoint: $\Phi_0=\mathrm{id}$, $M_0(a,b)=ab$, so
$M_0(a,a)=a^2$ for **every** $a$. **Fix:** "for every $q\in(0,1]$; degenerate only in the limit
$q\to0^+$." This *strengthens* the memo's Fact 1 — the fold identity $2[r]2=4$ singles out $a=2$
uniformly across the whole rank strip including classical exponentiation.

**(ii) "`third_strip.md` §8's out-of-scope could be replaced today by §1/§3.1/§5." — OVERREACH.**
§8 has four bullets. Only the **second** (parabolic, "$a=a_+(q)$ … a Fatou coordinate $\vartheta$
replaces $\psi$; not treated here") is genuinely discharged: §3.1's jet is [PROVED], §3.2's Fatou
coordinate is classical, and $T_{a_+}(h):=\vartheta^{-1}(\vartheta(1)+h)$ is canonical (independent
of $\vartheta$'s additive normalisation). The **first** bullet ($a>a_+$) is *not*: §1 describes the
map $f_{q,a}$, not the continuation $T_q$, and the memo's own §5 says the third strip "defines no
$T_q(2,\cdot)$ at all" there — "out of scope" must stay until Card B lands; what §1 earns is an
added *structure* paragraph inside the bullet, not its deletion. Bullets three ($a\le a_-$) and four
($a=e_q$, $a=1$) are untouched by the memo. §5's base-2 facts are statements about $M_q$, not about
the strip, and do not bear on §8 at all. **Fix Card A's scope line accordingly.**

---

## C. Independent recomputation of the parabolic-limit numerics (§3.2–§3.3)

I did **not** reuse the author's $T_{a_+}$. `scratch/parabolic_limit2.py` computes it from a
*two-term* Fatou coordinate $\tilde\vartheta(z)=-\frac1{a_2z}+\beta\ln(-z)+\gamma z$ with a single
$\gamma$ Newton-fitted at one point $z_0=-10^{-4}$, evaluated at $z_n=f^{\circ n}(1)-e$ with
$n=8000$, i.e. $|z_n|\approx2.5\cdot10^{-3}$ — which is why its self-check is only
$T(1)-a_+=-1.4\cdot10^{-12}$.

I rebuilt it from scratch: Taylor of $f(e+z)-e$ to order 11; change to $t=1/\omega=-a_2z$;
$G(t)=tP(t)$ with $P$ from the Taylor coefficients; solve
$\vartheta(t)=\frac1t+\beta\ln t+\sum_{k\ge1}e_kt^k$ against $\vartheta(G(t))-\vartheta(t)=1$ order
by order for $e_1,\dots,e_8$ (residual $\le2\cdot10^{-48}$), then $T(h)=f^{-n}(e+z_*)$ with
$\vartheta(z_*)=\vartheta(z_n)+h$.

* **Verdict: the memo's $T_{a_+}$ is correct and genuinely independent of Koenigs** (it is a Fatou
  computation, not a $\lambda\to1$ limit in disguise).
* Its accuracy is ~$10^{-12}$; mine is $T(0)-1=-2\cdot10^{-45}$, $T(1)-a_+=8\cdot10^{-29}$ at
  $n=4000$ and stable to 20 digits between $n=400$ and $n=4000$.
* §3.2's table is right to all 10 printed digits:
  $T_{a_+(0.5)}(1.5)=1.2699805599806154242$. Bonus value: $T_{a_+(1)}(1.5)=1.5880085877572180004$
  (the classical parabolic tetration at base $e^{1/e}$).
* §3.3 reproduces and **improves**:

| $\varepsilon=a_+-a$ | $q=0.5$: $T-T_{a_+}$ | ratio | $q=1$: $T-T_{a_+}$ | ratio |
|---|---|---|---|---|
| $10^{-2}$ | $-1.5086334\cdot10^{-2}$ | — | $-1.6307068\cdot10^{-2}$ | — |
| $10^{-3}$ | $-1.5135958\cdot10^{-3}$ | 9.96721 | $-1.6373652\cdot10^{-3}$ | 9.95933 |
| $10^{-4}$ | $-1.5140912\cdot10^{-4}$ | 9.99673 | $-1.6380320\cdot10^{-4}$ | 9.99593 |
| $10^{-5}$ | $-1.5141408\cdot10^{-5}$ | 9.99967 | $-1.6380987\cdot10^{-5}$ | 9.99959 |
| $10^{-6}$ | $-1.5141457\cdot10^{-6}$ | 9.99997 | $-1.6381053\cdot10^{-6}$ | 9.99996 |
| $10^{-7}$ | $-1.5141462\cdot10^{-7}$ | 10.0000 | $-1.6381060\cdot10^{-7}$ | 10.0000 |

The ratios converge to $10$ **monotonically**; the memo's $q=1$ row showing $10.002$ at
$\varepsilon=10^{-6}$ is an artefact of its $10^{-12}$-accurate $T_{a_+}$, not a real deviation.
Corrected constants: $K_{0.5}(1.5)=1.5141462$ (memo $1.514145$, fine), $K_1(1.5)=1.6381060$
(memo $1.63807$ — wrong from the 5th digit). Also reproduced: $(1-\lambda)/\sqrt{a_+-a}\to0.8514$ at
$q=0.5$, confirming §1.3's $\asymp\sqrt{\,\cdot\,}$ remark.

**Caveat that survives.** This is one-sided ($a\uparrow a_+$) and [NUMERICAL]. It says nothing about
$a\downarrow a_+$, as the memo correctly insists in §6.3.

---

## D. The parabolic jet and $\beta$ — checked against the literature convention

Symbolic (sympy, exact in $q$): $f_{q,a_+}^{-1}(e+u)=e+u+\frac1c\sum_{n\ge2}\frac{(-1)^{n-1}}{ne^n}u^n$;
inverting, $a_2=\frac1{2ce^2}$, $a_3=\frac1{2c^2e^4}-\frac1{3ce^3}$,
$\beta=1-\frac{a_3}{a_2^2}=-1+\frac43ce=\frac13+\frac43\alpha_qe$ — **all three identities exact**,
and every row of the §3.1 table matches `mpmath.taylor` of the true germ to $\le10^{-37}$.

**Classical value, checked.** For $E(y)=e^{y/e}$ at $y=e$: $E(e+z)=e+z+\frac{z^2}{2e}+\frac{z^3}{6e^2}$,
so $a_2=\frac1{2e}$, $a_3=\frac1{6e^2}$, $1-a_3/a_2^2=1/3$. The standard *résidu itératif* is
$\mathrm{r\acute esit}(f)=\frac{\mathrm{mult}(f)}2-\mathrm{index}(f)$ with
$\mathrm{index}(f)=\operatorname{Res}_0\frac{dz}{z-f(z)}=a_3/a_2^2$; for a double fixed point
$\mathrm{mult}=2$, so $\mathrm{r\acute esit}=1-a_3/a_2^2=\beta$. **So $\beta|_{q=1}=1/3$ *is* the
literature value.** *Add the convention line to §3.1*: a reader who computes "the residue" directly
gets $\mathrm{index}=2/3$, and the memo currently gives no way to tell $1/3$ from $2/3$.

**Free improvement.** $a_3$ vanishes exactly at $c=\frac3{2e}\iff\alpha=\frac1{2e}\iff$
$$q^\dagger=\frac{2e}{1+2e}=0.844637596503\ldots$$
Replace §3.1's "changes sign near $q\approx0.85$" with this closed form.

---

## E. What the GO condition $r(q,a)<1$ actually guarantees

$r=\frac{|\operatorname{Im}L|}{\pi/c}=\frac{|\arg L|}{\pi}\bigl(1+\frac\alpha C\bigr)$ (using
$\arg L=C\operatorname{Im}L$ from (1.2)) — the closed form is correct.

* **It does not** say $L$ is in "the component of $\mathbb R$": there is only one component (B1).
* **It does** say $L$ lies in the maximal horizontal cut-free strip $S_0=\{|\operatorname{Im}y|<\pi/c\}$
  about $\mathbb R$.
* **What it is really equivalent to** is $f_0(L)=L$: with $u=\alpha e^{cL}$ one has
  $\alpha Le^{\alpha L}=u$, so $\alpha L=W_k(u)$ for exactly one $k$, and the unwound argument of $u$
  is $\operatorname{Im}(cL)$, so the branch index changes exactly as $|\operatorname{Im}(cL)|$ crosses
  $\pi,3\pi,\dots$, i.e. as $r$ crosses $1,3,\dots$. My grid over $q\in\{0.05,\dots,0.9\}$,
  $a\in\{1.2,\dots,10^6\}$ confirms this with no exception: $|f_0(L)-L|<10^{-40}$ exactly when $r<1$,
  and $>10^{-2}$ otherwise. *This is provable, not merely numerical*, and should replace the
  numerical statement in §1.4.
* **Therefore** the correct chain is: $r<1\Rightarrow f_0(L)=L\Rightarrow$ (K3) is at least
  *consistent*; $r>1\Rightarrow f_0(L)\ne L\Rightarrow$ (K3) is impossible for any solution of the
  principal-branch recursion — with **no reference to (K4)**. And since (B7) finds no principal-sheet
  fixed point at all when $r>1$, no substitute $L_k$ rescues (K3) either.

So the memo's GO **region** is right; its **derivation** of that region is not, and (K4) — advertised
as "the whole novelty of the selection problem here" — is doing none of the work it is credited with.
A replacement (K4) that *would* earn its keep: *the Abel/Riemann-map region pulls back into $S_0$*,
i.e. the memo's own (N2), stated as a hypothesis on the image rather than on components.

---

## F. Literature: statements that exceed a verified bibliographic record

Records themselves check out (Kneser, Crelle **187** (1949) 56–67; Kouznetsov, Math. Comp. **78**
(2009) no. 267, 1647–1670; Paulsen–Cowgill, Adv. Comput. Math. **43** (2017) 1261–1282, DOI
`10.1007/s10444-017-9524-1`; Trappmann–Kouznetsov arXiv:1105.4735).

| # | memo location | claim attributed | mark |
|---|---|---|---|
| L1 | §2.1 "Kneser's five steps", §6.2 rows "Kneser 1949 step 1 / step 3 / steps 4–5" | the 5-step construction, **for general $b>e^{1/e}$**, attributed to Kneser 1949 | **misattributed scope.** Kneser 1949 treats $\varphi\circ\varphi=\exp$, i.e. base $e$. The publisher-level description of Paulsen–Cowgill 2017 is that *they* extended Kneser's construction to $b>e^{1/e}$. Reassign the general-$b$ construction; keep Kneser for base $e$. |
| L2 | §2.1/§4 uniqueness paraphrase | "Paulsen–Cowgill 2017 prove conditions of this type force uniqueness, answering a Trappmann–Kouznetsov conjecture" | **supported** — I confirmed at publisher level ("natural conditions are found which force Kneser's solution to be the unique solution … answers a conjecture posed by Trappmann and Kouznetsov"). The memo hedged more than necessary. The **hypothesis list** (holomorphy on $\mathbb C\setminus(-\infty,-2]$ + limits at $\pm i\infty$) is still unverified verbatim — keep that flag. |
| L3 | §2.1 "Kouznetsov's integral equation; Paulsen–Cowgill's node iteration" | specific numerical methods | **[CITED, unverified]** — no record supports the method names. Either verify or drop. |
| L4 | §6.2 "Koenigs 1884; Milnor §8" | Milnor chapter for the machinery used | **wrong chapter for half of it.** Milnor §8 is the (geometrically) attracting/repelling Koenigs chapter — right for §2's repelling germ. The **parabolic** material used in §3.2 is Milnor **§10** (which `reading_c_round2.md` S1.1 itself cites). Add §10. |
| L5 | §6.3 "Trappmann–Kouznetsov's two regular super-exponentials … are a warning that the limit may be *neither* of the natural candidates" | the *inference* | **memo's own inference**, not the source's. The title supports "two regular super-exponentials exist at $b=e^{1/e}$"; the warning is editorial. Mark it as the memo's judgement. |
| L6 | §2.1 step 5 "$F$ holomorphic on $\mathbb C\setminus(-\infty,-2]$, $F\to L,\bar L$ at $\pm i\infty$" | Kouznetsov's normalisation | **[CITED, unverified verbatim]**, as the memo already says. Fine. |

No other place in the memo attributes a mathematical statement to a source beyond what a record
supports. The memo's own honesty note ("full texts NOT accessed") is accurate and should stay.

---

## G. Verdict

### (a) Wrong / overstated, ranked by consequence

**Wrong (must fix before any theorem card):**
1. **B2** — §4's "[PROVED] (K3)+(K4) contradictory below $q_c$" is not proved; counterexample family
   $q\approx0.005$, $a\approx1.0218$ ($\operatorname{Re}L<x_0$). Replace by the (K4)-free argument.
2. **B1** — $\mathbb C\setminus\bigcup R_k$ is connected (and simply connected in $\widehat{\mathbb C}$);
   (K4) as literally written is vacuous, and §6.1 Theorem item 1's "one component" clause is empty.
3. **B4** — "no root for $a\gtrsim6$" is false; $r\to a/(a-1)>1$ as $q\to0$ at every base, so
   $q_*(a)>0$ always ($q_*(6)=0.00996$).
4. **B11(i)** — the $q=1$ "degeneracy" of $M_q(a,a)=a^2\iff a\in\{1,2\}$ does not exist; the
   degeneracy is at $q=0$. (Fixing this *strengthens* §5.)
5. **B5** — $q_c=0.43401505$, not $0.43401368$.
6. **L1, L4** — misattributed scope (general-$b$ construction) and wrong Milnor chapter.
7. **B3** — non-principal branch is $W_{-2}$ once $r>3$, not always $W_{-1}$.

**Overstated (fix the wording; the mathematics survives):**
8. **B9** — `reading_c_round2` S1–S5 does *not* transfer verbatim; its bounds are exact-rational-germ
   identities. This inflates §6.2's "$\approx70\%$ already owned".
9. **B8** — Q2 is not answered; the boundary-limit half is answered numerically.
10. **B7** — "the deformation costs nothing on $f^{-1}$" is the load-bearing sentence of the GO
    verdict and is not sound as stated (though the underlying asymmetry is real and stronger than
    claimed).
11. **B11(ii)** — only §8's *parabolic* bullet is discharged today, not "§8's out-of-scope".
12. **B10** — $\sup_ar=1$ for every $q$; the GO region pinches as $a\to\infty$.
13. **B6, B0** — §1.2's unconditional headline; (1.1)'s novelty (already in `DEFINITIONS.md` §2).

### (b) Does the GO verdict stand, and on which region?

**Yes — GO stands, on exactly the region the memo names, $\{(q,a):a>a_+(q),\ r(q,a)<1\}$**, but:

* the region must be *derived* from "$r<1\iff f_0(L)=L$, which (K3) forces" (§E), not from (K4);
* stated positively, $r<1$ is **necessary** for any continuation satisfying (K1)–(K3), and (B7)'s
  scan says no other principal-sheet fixed point can substitute — so below $q_*(a)$ the verdict is a
  genuine **NO-GO for the (K1)–(K3) package**, stronger than the memo's [OPEN];
* the description "$q>q_c=0.434$, where it holds for every $a>a_+(q)$" is correct with the corrected
  $q_c=0.4340151$, but should carry the caveats that (i) $1-r\to0$ as $a\to\infty$ for every $q$, and
  (ii) for $q<q_c$ the good set is still large — it is $\{a>a_*(q)\}$, not empty;
* the honest machinery split is **not** 70/30. With B9 applied, the "already owned" row collapses to
  "the project has prior experience with one parabolic germ"; the parabolic package must be imported
  from Milnor §10 like any other classical input. My estimate: ~55–60% classical import, ~40–45% new,
  with (N2) still the only step that can sink it — and (N2) now has a second, sharper obstruction to
  clear (the $a\to\infty$ pinch, B10).

### (c) Ranked fix list

1. Rewrite §4's obstruction argument: delete (K4)'s "component" clause, prove
   $r<1\iff f_0(L)=L$ (short: unwound argument of $\alpha e^{cL}$), and derive the no-go from (K3)
   alone. Restate a useful (K4) as "the pulled-back region lies in $S_0$" (= (N2)).
2. Fix B4 (the $q\to0$ limit $r\to a/(a-1)$) and B5 ($q_c$), and re-run §5's threshold discussion:
   the obstruction exists at every base.
3. Fix B11(i) — say "for every $q\in(0,1]$, degenerate only as $q\to0^+$"; this is a *stronger* Fact 1
   and should be promoted.
4. Downgrade the `reading_c_round2` transfer claim (B9) and re-do §6.2's percentages; add Milnor §10.
5. Re-word §3.3's headline (B8) and Card C's "now cheap".
6. Re-word §2.3 (B7); add the new fact that $g_0$ fixes $L_0$ unconditionally — it is a real result
   and belongs in §1, not as an aside in §2.3.
7. Narrow Card A's scope to §8's parabolic bullet (B11(ii)); add §1 as a structure paragraph inside
   the $a>a_+$ bullet without deleting "out of scope".
8. Add the résidu-itératif convention line and the closed form $q^\dagger=2e/(1+2e)$ for $a_3=0$ (§D).
9. Correct $K_1(1.5)=1.6381060$ and note that the $10.002$ ratio was a precision artefact; consider
   adopting the order-9 Fatou series so $T_{a_+}$ carries 25+ digits instead of 12.
10. Fix the literature marks L1/L3/L4/L5; keep the (correct) "full texts not accessed" disclaimer.

**Recommendation to the lead.** Open the theorem card, but on the corrected statement. Card A is
publishable after fixes 1–3 and 7. Card B (the deformed Kneser theorem) should not be opened until
Kneser 1949 and Paulsen–Cowgill 2017 are read at source, because L1 shows the memo's picture of who
proved what for general $b$ is already off. Card C should be re-scoped to "the boundary limit
$\vartheta_a\to\vartheta_{a_+}$", not to "Q2".
