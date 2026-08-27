# Referee report — `theorems/super_root_path.md` (card 271aca42)

**Referee:** opus-referee-sroot · **Date:** 2026-08-26 · **Mode:** adversarial (try to break the results).
**Scope:** the 527-line file in full, read against `third_strip.md` §1–§3, `self_root.md` §2 / Thm 5.4 /
Prop 6.2–6.4 / Rem 5.5, `inverse_structure.md` §5 + Thm 2.5.
**Numerics:** independent, in `scratch/ref_srp_1..8.py` (mpmath, 25–30 dps). Only the `Koenigs` class of
`tests/test_third_strip.py` is reused; every identity checked was re-coded from the *statement* in the file,
not from `tests/test_super_root_path.py`.
**The theorem file was not edited. The card's status was not changed.**

---

## 0. Verdict at a glance

| # | Claim | Line(s) | Verdict |
|---|---|---|---|
| 1 | Rem 0.2 "for $h<0$ the map $a\mapsto T_q(a,h)$ is decreasing" | 44–45 | **HOLDS WITH FIX** — proved only at $h\in\{-1,-2,\dots\}$, $q<1$; false non-strictly at $q=1$, $h=-1$ |
| 2 | Def 1.1 / Thm 1.2 indexing ($N_0=\mathrm{id}$, $N_1=te^t$, $W_1=W$, $h{=}2\leftrightarrow W_1$) | 53–69 | **HOLDS** (verified to $10^{-31}$) |
| 3 | Thm 1.3: $T=te^T$, $W_\infty(T)=Te^{-T}$, $N_\infty(t)=-W(-t)$, $\mathrm{sroot}_\infty=y^{1/y}$ | 73–82 | **HOLDS WITH FIX** — branch of $W$ unstated |
| 4 | Euler/Eisenstein range **[CITED-unverified]**; "only the used half is re-derived" | 84–93 | **HOLDS** |
| 5 | Prop 2.1 $\partial_aM_q=x\Phi_q'(a)/\Phi_q'(y)$ | 102–109 | **HOLDS** |
| 6 | Prop 2.2 integer heights strictly ordered, no Koenigs needed | 111–121 | **HOLDS** |
| 7 | Lemma 2.3 joint real-analyticity in $(a,y,h)$ | 123–135 | **HOLDS WITH FIX** — the uniformity in $a$ is an *extension* of `third_strip.md` Thm 2.2, not its statement |
| 8 | Prop 2.4 transport of $R$; **reduction $R>0$ on $(0,\infty)\iff$ on $(0,1]$** | 139–148 | **HOLDS** |
| 9 | Prop 2.5 $T_q(a,-1)=(1-q)/\Phi_q(a)$ decreasing; failure at $h<0$ | 150–161 | **HOLDS WITH FIX** — the $q=1$ clause is a *boundary* value of the $h$-domain |
| 10 | Prop 2.6 flow + Julia eq. + boxed $R(h)=\int_0^hD\,E$, and the **forward** half of the criterion | 163–178 | **HOLDS** (variational eq. verified numerically) |
| 11 | Prop 2.6 uniqueness of $V_a$ solving the Julia equation | 166–168 | **HOLDS WITH FIX** — needs "analytic at $L$"; 1-periodic multipliers otherwise |
| 12 | Prop 2.6 parenthetical "**and $R(h)<0$ for $h<0$, matching Prop. 2.5 exactly**" | 169–170 | **BROKEN** |
| 13 | Prop 2.6 converse "$D>0$ is implied by $R>0$ for all $h>0$ and all $a$" | 170–171 | **BROKEN** (over-claim) |
| 14 | Prop 2.7 $D(L)>0$ in closed form; $\partial_aL=\partial_af(L)/(1-\lambda)$ | 180–191 | **HOLDS** (exact to 10 digits) |
| 15 | Thm 2.8 "the Julia equation propagates it forward, $D(f(y))=f'(y)D(y)-V_a'(f(y))$" | 201–202 | **BROKEN** — two terms dropped; numerically false |
| 16 | Thm 2.8 status labels; scope of the group-3 numerics | 193–210 | **HOLDS WITH FIX** — group 3 samples only $a>1$, $y\ge1$ |
| 17 | Thm 3.1 $\Theta^\pm$, bijection onto $(e_q,\Theta^+_q(h))$ | 214–230 | **HOLDS** (numerics support the $[NUMERICAL]$ $h<1$ case, rate $\varepsilon^{h}$) |
| 18 | Cor 3.2 existence/uniqueness/analyticity of $\mathrm{sroot}^{(q)}_h$ | 232–238 | **HOLDS** given Thm 2.8 |
| 19 | Prop 3.3 $\sup_K|T-L|\le C_K\lambda_K^h$, $\lambda_K=\max_K\lambda<1$ | 240–248 | **HOLDS** (inherits #7) |
| 20 | Thm 3.4 $\mathrm{sroot}_h\to M_q(y,1/y)$ — is uniformity used honestly? | 250–264 | **HOLDS WITH FIX** — pointwise proof is sound (a squeeze, not an upgrade); "locally uniformly in $y$" is asserted |
| 21 | Prop 4.1 / Thm 4.2 $h=2$ $=\rho_{2+q}$, principal branch via $a^\ast_q<e_q$ | 268–283 | **HOLDS** ($a^\ast_q<e_q$ re-verified at 6 values of $q$) |
| 22 | Thm 4.3 $\mathrm{sroot}^{(q)}_\infty=M_q(y,1/y)=W(\alpha y^{1/y}e^\alpha)/\alpha$ | 291–304 | **HOLDS** (re-derived + verified) |
| 23 | Thm 4.5 / Cor 4.6 deformed nesting, base case, both endpoint reductions | 308–332 | **HOLDS** (verified $n\le6$, 3 values of $q$) |
| 24 | Rem 4.7(1) "**PROVED**" tautological transport | 336–341 | **HOLDS WITH FIX** — needs "given Thm 2.8" (the inverse $W^{(q)}_s$ must exist) |
| 25 | Rem 4.7(2)–(3) selection problem / translation family | 342–356 | **HOLDS** |
| 26 | §5.1 table, $q=1$ column; $\mathcal E\subsetneq\mathcal E(W)$ **[CITED]** | 364–381 | **HOLDS** (citation genuinely verified in `inverse_structure.md` L601–614) |
| 27 | §5.1 $q<1$, $h=2$ entry: not $r$-Lambert, not generalized-$W$ | 370, 378–381 | **HOLDS WITH FIX** — quoted without the source's `$\lambda\ne0$` proviso |
| 28 | Thm 5.2 $\ell(1)=0,\ \ell(2)=1,\ \ell(\infty)=0$; non-monotone | 385–393 | **HOLDS** ($\ell$ is well defined as a 3-valued grade) |
| 29 | Rem 5.3 "the deformed column reads … $\ell(\infty)=1$" | 394–398 | **BROKEN** — contradicts the file's own **[OPEN]** in the same table |
| 30 | Prop 5.4 $0$-th fiber; $M_q(a,0)=e_q$; $b\to0$ blow-up of the first-slot inverse | 414–429 | **HOLDS** |
| 31 | §6.1 "the shrinking of the domain proved in Thm. 3.1" | 452–454 | **HOLDS WITH FIX** — the domain *grows*; growth is not in Thm 3.1 |
| 32 | §6.1 table: $h=1$ column vs the $y$ column | 456–464 | **HOLDS WITH FIX** — presentational (8 s.f. vs 9 s.f. makes $h{=}1$ look wrong) |
| 33 | Rem 6.1 $h\mapsto\mathrm{sroot}^{(q)}_h(y)$ monotone | 469–476 | **HOLDS** given Thm 2.8 |
| 34 | §7 "Proved here" / "Numerical, not proved" / (O1)–(O4) | 499–527 | **HOLDS WITH FIX** — (O1) needs restating (see §2.4) |

---

## 1. Breakages (must fix)

### B1 — Prop. 2.6, L169–170: "*(and $R(h)<0$ for $h<0$, matching Prop. 2.5 exactly)*" — **BROKEN**

The stated hypothesis is "$D>0$ **on the orbit $\{T_q(a,\tau):\tau\ge0\}$**". The conclusion for $h<0$
is $R(h)=\int_0^h D(T(\tau))E(\tau,h)\,d\tau<0$, which needs $D>0$ on the **backward** orbit
$\{T_q(a,\tau):\tau<0\}$ — a set disjoint from the hypothesis. So the parenthetical does not follow.

Worse, the missing hypothesis is **false**, and demonstrably so at $q=1$, where the file's own Prop. 2.5
says $T_1(a,-1)={}^{-1}a=0$ is *constant*, i.e. $R(-1)=0$ **exactly**. With $E>0$ and $D$ continuous,
$\int_0^{-1}D\,E\,d\tau=0$ **forces $D$ to change sign** on $\tau\in(-1,0)$. It does
(`scratch/ref_srp_8.py`, $q=1$):

| $a$ | zero of $D$ on $(0,1)$ | $D(0.5)$ | $D(1)$ |
|---|---|---|---|
| $1.05$ | $y=0.8894656864$ | $-7.6486$ | $+2.2304$ |
| $1.10$ | $y=0.8340844586$ | $-3.2341$ | $+1.6716$ |
| $1.30$ | $y=0.7176350086$ | $-0.6652$ | $+0.9206$ |

and the same sign change occurs at $q=0.9$ (near $y\approx0.7$) and $q=0.5$ (near $y\approx0.35$)
(`scratch/ref_srp_2.py`). So "matching Prop. 2.5 exactly" is **wrong at $q=1$** (strict $<0$ vs. the
actual $=0$) and unjustified for $q<1$ (where the conclusion happens to be true, but not for this reason).

**Fix.** Delete the parenthetical, or replace it by: *"The same formula run backwards gives $R(h)<0$ for
$h<0$ **provided $D>0$ on the backward orbit as well** — an extra hypothesis, and one that fails: at
$q=1$, $R(-1)=0$ (Prop. 2.5) forces $D$ to change sign on $\tau\in(-1,0)$, numerically at
$y\approx0.889$ for $a=1.05$."* This is worth keeping as a *positive* result: it is an unconditional,
non-numerical proof that $D$ is **not** positive on the whole basin, which sharpens (O1).

### B2 — Prop. 2.6, L170–171: the converse — **BROKEN (over-claim)**

> "Conversely $D>0$ is implied by $R>0$ for all $h>0$ *and all* $a$, by differentiating $R$ at $h=0$:
> $R'(0)=D(1)$."

$R'(0)=D(1)$ is correct ($R(0)=0$, so the $V_a'(T)R$ term drops). But $R>0$ on $h>0$ with $R(0)=0$ gives
only $R'(0)\ge0$, i.e. $D_a(1)\ge0$ — **non-strict**, and **only at the single point $y=1$**. Quantifying
over $a$ does not help: the initial condition $T_q(a,0)=1$ is the *same* point for every $a$, so
$\{(a,y):y=1\}$ is all one reaches; no orbit point $T_q(a,\tau)$, $\tau>0$, is ever of the form $1$.
So the sentence claims an equivalence that is not there. (Cf. B1: $D>0$ on the full orbit is in fact
false in the backward direction, so no such converse can hold.)

**Fix.** "Conversely, $R>0$ for all $h>0$ forces $R'(0)=D(1)\ge0$ — a necessary condition at the single
point $y=1$, not a converse."

### B3 — Thm. 2.8, L201–202: the propagation formula — **BROKEN**

> "the Julia equation propagates it forward ($D(f(y))=f'(y)D(y)-V_a'(f(y))$)"

Differentiating $V_a(f_{q,a}(y))=f_{q,a}'(y)V_a(y)$ in $a$ **at fixed $y$** gives

$$D(f(y))=f'(y)D(y)+\bigl(\partial_af_{q,a}'\bigr)(y)\,V_a(y)-V_a'(f(y))\cdot\bigl(\partial_af_{q,a}\bigr)(y).$$

The file drops the term $(\partial_af')V$ and silently replaces $(\partial_af)(y)=y\Phi_q'(a)/\Phi_q'(f(y))$
by $1$. That substitution is legitimate **only at $y=1$** (where $f(1)=a$). Numerically at $q=0.5$,
$a=1.05$ (`scratch/ref_srp_4a.py`):

| $y$ | $D(f(y))$ (true) | file's RHS | corrected RHS |
|---|---|---|---|
| $1.0$ | $1.354663626$ | $1.271616547$ | $1.354663626$ |
| $1.1$ | $1.472187582$ | $1.389917109$ | $1.472187582$ |

(at $y=1.1$: $\partial_af=1.12834\ne1$, $\partial_af'=1.30504\ne0$.)

This matters beyond typography: the correct relation is a **first-order linear recursion along the orbit
with positive coefficient $f'>0$**, so it propagates in *both* directions; what fails backwards is the
preservation of a *sign*, because of the two inhomogeneous terms. The file's stated reason ("propagates
forward but not backward") is therefore also misdescribed.

**Fix.** Print the correct identity, and restate the obstruction as: *the recursion is affine, so a
positive $D$ at $L$ does not survive being pulled back through the inhomogeneity.*

### B4 — Rem. 5.3, L394–396: "$\ell(\infty)=1$" for $q<1$ — **BROKEN (internal contradiction)**

Rem. 5.3 states the deformed column "reads $\ell(1)=0$, $\ell(2)\ge1$ (**[OPEN]** whether $=1$),
$\ell(\infty)=1$", and concludes "(i) the **floor rises**". But $\ell(\infty)=1$ means
$M_q(y,1/y)\in\mathcal E(W)\setminus\mathcal E$, and the file's own §5.1 table (L372) tags precisely the
$\notin\mathcal E$ half as "**expected but [OPEN]**". Only $\ell(\infty)\le1$ is proved.

Nor is the supporting reason a proof: "a single $M_q$ costs one $W$" is a *cost* heuristic. The natural
attempt fails: from $M_q(y,1/y)=W(\alpha\,y^{1/y}e^\alpha)/\alpha\in\mathcal E$ one cannot extract
$W\in\mathcal E$, because the inner map $y\mapsto\alpha y^{1/y}e^\alpha$ has no elementary inverse
(inverting $y^{1/y}=c$ is itself a $W$-problem) — so the §5.1 $q=1$, $h=2$ argument does not transpose.

**Fix.** Write $\ell(\infty)\le1$, with $=1$ **[OPEN]**, and downgrade "(i) the floor rises" to
"the floor is *expected* to rise". Note that if $\ell(\infty)=0$ at $q<1$ the qualitative conclusion of
§5.2 (a rise then a fall) would survive anyway; only the *floor* claim depends on this.

---

## 2. Holds with fix

### F1 — Thm. 1.3, L82: the branch of $W$ is unstated
"$Te^{-T}=t\iff(-T)e^{-T}=-t\iff-T=W(-t)$" needs **$W=W_0$**: for $t\in(0,1/e)$ the equation
$(-T)e^{-T}=-t$ has two real solutions, and the tower's limit is the one with $T\le1$
($-T\in[-1,0)$, the $W_0$ range). The other branch is spurious: at $t=0.2$, $-W_{-1}(-0.2)=2.5426>1$,
which is the *repelling* fixed point, not $\lim{}^na$ (`scratch/ref_srp_1.py`). Add "principal branch,
legitimate because $T\le1$ on the convergence range".
Also worth one clause: Def. 1.1 restricts to $t>0$, so the boxed $\mathrm{sroot}_h=\exp\circ W_{h-1}\circ\ln$
of Thm. 1.2 is a statement about $y>1$; $y^{1/y}$ at $h=\infty$ needs no such restriction, but $W_{h-1}$
for finite $h\ge2$ does. (The file's own table §6.1 evaluates $\mathrm{sroot}^{(q)}_h$ at $y<1$ — legitimate,
since those rows are $q<1$ where the $\Phi_q$ form is used, but the reader should not import the $\log$
form there.)

### F2 — Lemma 2.3, L128–133: the uniformity is an extension, not a quotation
`third_strip.md` Thm. 2.2's "convergence estimate (real form)" is stated for a **fixed** $f$ ($K,\theta,r$
attached to one $a$). The file's "may be chosen uniformly for $a$ in a compact subinterval … (all the
quantities entering them are continuous in $a$ there)" is a correct but *new* argument. Since Prop. 3.3 and
Thm. 3.4 both rest on it, label it as proved *here* (a two-line lemma) rather than as a quotation, and spell
out that $\lambda(a)$, the disc radius, and the second-derivative bound are continuous, so
$\theta_K:=\max_K\theta(a)<1$ and $\theta_K^2<\min_K\lambda$ can be arranged on a compact $K$.

### F3 — Prop. 2.5 / Rem. 0.2: the $h<0$ statements are narrower than written
* `inverse_structure.md` Thm. 2.5, cited as the source, is stated for **$q\in(0,1)$ and $b\ne1$**. The
  file's Prop. 2.5 extends it to $q=1$ and to $a=1$. Both extensions are fine ($a=1$ gives $T\equiv1$
  consistently), but the "$=$ Thm. 2.5 of `inverse_structure.md`" equality sign is broader than the source.
* At $q=1$, $T_1(a,-1)=0\notin X$: by `third_strip.md` Prop. 2.5(2), $\lim_{y\to0^+}\psi(y)=\lambda^{-1}\psi(1)$,
  so **$h=-1$ is exactly the left endpoint $h_{\min}$ of the $h$-domain** at $q=1$, not an interior point.
  The clause "at $q=1$ it degenerates to the constant ${}^{-1}a=0$, so monotonicity fails there too,
  non-strictly" should say so; numerically $T_1(a,-1.5)$ and $T_1(a,-2)$ are out of domain and the harness
  returns garbage there ($R(-1.5)=+15.1$, $R(-2)$ complex — `scratch/ref_srp_8.py`).
* Rem. 0.2 (L45) says flatly "for $h<0$ the map $a\mapsto T_q(a,h)$ is *decreasing*". What is **proved** is
  $h=-1$ (Prop. 2.5) and, via Prop. 2.4(2), $h=-2,-3,\dots$ (for $q<1$, where those heights are in domain).
  Non-integer $h<0$ is only **numerical**: $R(-0.25),R(-0.5),R(-0.75)<0$ at $q\in\{0.5,0.9,1\}$
  (`scratch/ref_srp_8.py`), never proved. Tag it.

### F4 — Prop. 2.6, L166–168: uniqueness of $V_a$ needs a regularity clause
"the **unique** solution of the Julia equation $V\circ f=f'\cdot V$ with $V'(L)=\ln\lambda$" is false
without "analytic (or continuous) at $L$": if $\alpha$ is the Abel function and $p$ is $1$-periodic then
$V\cdot(p\circ\alpha)$ also solves $V\circ f=f'V$. This is the same wobble the file rightly stresses in
Rem. 4.7(2), so the omission is conspicuous. One word ("the unique **analytic-at-$L$** solution") fixes it.

### F5 — Thm. 2.8, L206–210: the numerics do not cover the mechanism's full range
Test group 3 samples $a\in\{1.05,1.10\}$ and $y\in\{1,1.05,1.15,1.25\}$ only — i.e. only bases $>1$ and only
orbit points $\ge1$. Two blind spots:
* the **$a<1$ half of the window** ($e_q<a<1$, which exists for every $q<1$ and *is* scanned by group 2),
  where the forward orbit from $y=1$ runs **down** to $L(a)<1$. I checked it: $D>0$ there too
  ($q=0.5$: $\min D=1.41$ at $a=0.85$, $1.63$ at $a=0.75$, $8.92$ at $a=1.02e_q$; $q=0.9$: $\min D=2.65$–$4.49$)
  — `scratch/ref_srp_3.py`. **The claim survives**, but the file should say the tested set covers both halves.
* $D$'s sign **below** the forward orbit, where it is negative (B1). Group 3's headline "$D>0$ at 24 sampled
  $(q,a,y)$" reads as evidence about $D$ in general; it is evidence about $D$ on $[1,L)$ only.
Recommend: extend group 3 to $a<1$ and record the *negative* values below the orbit as a deliberate finding.

### F6 — Thm. 3.4, L250–253: "locally uniformly in $y$" is asserted
The proof is a clean squeeze and does **not** commit the error of upgrading a pointwise limit of $T$ to a
limit of the inverse: it uses Prop. 3.3's *uniform-on-$K$* bound plus strict monotonicity of $L$ to trap the
root in $K$. Good. But the proof fixes one $y$; "locally uniformly in $y$" needs one more sentence
(for $Y\Subset(e_q,e)$ compact, $\{a_\infty(y):y\in Y\}$ is compact, and
$\eta_Y=\min_{y\in Y}\min\{y-L(a_\infty-\varepsilon),\,L(a_\infty+\varepsilon)-y\}>0$ by continuity).

### F7 — Rem. 4.7(1), L336–341: "**PROVED**" should be "**PROVED given Thm. 2.8**"
$W^{(q)}_s:=(N^{(q)}_s)^{-1}$ exists only if $N^{(q)}_s$ is injective, i.e. only if
$\gamma\mapsto\Phi_q(T_q(\Phi_q^{-1}(\gamma),s+1))$ is injective — which is exactly base-monotonicity at
height $s+1$, **[NUMERICAL]** for $s+1\in(0,1)$. The recursion itself (verified: it is the same computation
with no integrality used) is unconditional; the *inversion* is not.

### F8 — §5.1 L370 / L378–381: the $\lambda\ne0$ proviso is dropped
`self_root.md` §2.6's exclusion of the $r$-Lambert and generalized-$W$ families is **[PROVED] provided
$\lambda=(1-q)\Phi_q(n)/q^2\ne0$**, i.e. $n\ne e_q$. On the file's domain $y>e_q$ this always holds, so the
entry is correct — but the proviso should be carried over, since $y\downarrow e_q$ is the left endpoint of
the very range in Cor. 3.2.

### F9 — §6.1 L452–454: "the shrinking of the domain"
The domain of $\mathrm{sroot}^{(q)}_h$ is $(e_q,\Theta^+_q(h))$ and $\Theta^+_q(h)$ **grows** with $h$
(measured: $q=0.5$, $a=a_+(1-10^{-5})$: $T=1.0536,\,1.1031,\,1.1921,\,1.2700,\,1.3388,\,1.4558,\,1.9019$ at
$h=0.25,0.5,1,1.5,2,3,10$ — `scratch/ref_srp_6.py`). The "$-$" entries appear at *small* $h$ because the
domain is *smaller* there. "Shrinking" is the wrong word, and the growth of $\Theta^+_q$ is **not** part of
Thm. 3.1 — it needs the one-line remark that $T_q(a,\cdot)$ is increasing for $a>1$ (`third_strip.md`
Prop. 2.6(3)), hence so is the limit.

### F10 — §6.1 table, L456–464: the $h=1$ column looks wrong but is not
$y$ is printed to 8 significant figures and the entries to 9, so at $q=0.9$ the reader sees
$y=1.23726330$ against $\mathrm{sroot}_1(y)=1.23726328$ (and at $q=1$, $1.31067940$ vs $1.31067939$),
suggesting a $2\times10^{-8}$ error in a table whose group-4 accuracy is $10^{-21}$. In fact both are the
same number ($1.237263280\ldots$) at different roundings, and $\mathrm{sroot}_1=\mathrm{id}$ is exact.
Print both columns at the same precision.

---

## 3. What I tried to break and could not (independent confirmations)

**§1 — the log coordinate.** Indexing is internally consistent and correct: $N_0=\mathrm{id}$,
$N_1(t)=te^t$ (so $W_1=W$, and $h=2\leftrightarrow W_1$, $h=1\leftrightarrow W_0=\mathrm{id}$),
$N_n$ carries $n$ exponentials. $\ln({}^na)-N_{n-1}(\ln a)=0$ to $10^{-31}$ at $a=1.1,1.2,1.35$, $n\le4$.
$N_\infty(t)=-W_0(-t)$ to 12 digits at $t=0.05,0.2$; $Te^{-T}-t=0$; $T\le1$ throughout.
$\mathrm{sroot}_\infty(y)=y^{1/y}$: towers of $y^{1/y}$ return $y$ to $10^{-31}$ at $y=1.2,2$.
$\mathrm{sroot}_2(4)=e^{W(\ln4)}=2$ exactly. Range: $y^{1/y}$ is increasing on $(0,e]$ (derivative
$(1-\ln y)/y^2>0$), $ (1/e)^{e}=e^{-e}=0.0659880358$, $e^{1/e}=1.4446678610$ — so the $[1/e,e]\to[e^{-e},e^{1/e}]$
bijection is elementary and re-derivable; the **[CITED-unverified]** tag is used honestly, and the half
actually used downstream ($a\in(1,e^{1/e})$, regime (A)) really is re-derived from `third_strip.md`.

**§2 core.** Prop. 2.1 is one line of implicit differentiation and correct. Prop. 2.2's induction is valid
and genuinely Koenigs-free (it uses only $\Phi_q(a),\Phi_q(b)>0$ and monotonicity of $f$) — the claim that
it therefore applies at $a=2$, where `self_root.md` Rem. 5.5 says the Koenigs harness diverges
($\sim10^{33708}$), is correct and is the right thing to stress. Prop. 2.4's affine transport and the
**reduction to the unit window** are correct, including the closed form
$R(n)=\sum\beta\prod\mu$; my numerics give $R(1)=1.0$ exactly at every tested $(q,a)$, as they must
($T(a,1)=a$). Prop. 2.6's variational equation $\partial_hR=D(T(h))+V_a'(T(h))R(h)$ verified to
$10^{-6}$–$10^{-7}$ (finite-difference limited) at four $(q,a,h)$; the boxed integral is then textbook
variation of constants. Prop. 2.7 verified **exactly** (10 digits) at three $(q,a)$: both
$D(L)=\frac{-\ln\lambda}{1-\lambda}\partial_af(L)$ and $\partial_aL=\partial_af(L)/(1-\lambda)$.
The derivation is legitimate (differentiate the Julia identity in $a$ at fixed $y$, *then* evaluate at
$y=L(a_0)$) and it does **not** silently drop the $\partial_a\ln\lambda$ term — $D:=\partial_aV_a$ is by
definition the full parameter derivative of $V_a(y)=\ln\lambda_a\cdot\psi_a(y)/\psi_a'(y)$, so
$\partial_a\ln\lambda$ is inside it. I checked this is what the numerics compute too.

**§3.** $\Theta^-_q(h)=e_q$: the **[NUMERICAL]** $0<h<1$ case is well supported and the rate is visible —
with $a=e_q(1+\varepsilon)$, $T_q(a,h)-e_q\propto\varepsilon^{h}$ (at $q=0.5$, $h=0.25$:
$0.121,0.067,0.038,0.0119$ for $\varepsilon=10^{-2},10^{-3},10^{-4},10^{-6}$ — ratio $0.562=10^{-0.25}$ per
decade). That is a *provable* statement ($\lambda\to0$ as $a\downarrow e_q$), so this **[NUMERICAL]** item
looks closable. $\Theta^+_q(1)=a_+(q)$ and $\Theta^+_q(h)<e$ confirmed. Prop. 3.3's $\lambda_K$ is exactly
$\max_{a\in K}\lambda(a)$ and $<1$ by `third_strip.md` Prop. 1.3 ($\lambda\uparrow1$ only at $a_+$); the table's
"$h=10$ agrees with $h=\infty$ to 6–7 digits" is consistent with $\lambda^{10}$ at those bases.
**Thm. 3.4 does not commit the feared error**: it is a squeeze using the uniform bound, not an upgrade of a
pointwise limit.

**§4.** All verified numerically and re-derived by hand.
$L(a_+(q))=e$ for **every** $q$ (check: $\lambda=1\Rightarrow q\ln L=q\Rightarrow L=e$) — computed to 12
digits at $q=0.2,0.5,0.8,0.9$; $\Phi_q(e_q)=0$ to $5\times10^{-32}$; so $a\mapsto L$ really is a bijection
$(e_q,a_+)\to(e_q,e)$ and Thm. 4.3's inversion is on the right branch and domain.
$M_q(a,b)=W(\alpha a^be^{\alpha ab})/\alpha$ re-derived from $\Phi_q^{-1}(z)=W(\alpha e^{z/q})/\alpha$; at
$(y,1/y)$, $\alpha ab=\alpha$; $L(M_q(y,1/y))=y$ to $10^{-25}$ at $q=0.4,0.7,1$ and $y=1.2,1.8$.
$a^\ast_q<e_q$ (the fold of $S_q$) re-verified at $q=0.1,0.3,0.5,0.8,0.99,1$ — e.g. $a^\ast_{0.5}=0.2315<0.5671$,
$a^\ast_1=1/e<1$ — so Thm. 4.2's "principal branch" claim is right.
Thm. 4.5: $\Phi_q(T_q(a,n))=N^{(q)}_{n-1}(\Phi_q(a))$ to $1.3\times10^{-26}$ for $n=1..6$ at $q=0.4,0.7,1$.
The base case is right and the "$\gamma$" is unambiguously $\Phi_q(a)$ (not $\Phi_q(y)$):
$u_1=\Phi_q(a)=\gamma=N^{(q)}_0(\gamma)$, and the $h=0$ consistency check
$\gamma\Phi_q^{-1}(1-q)=\gamma\cdot1$ works because $\Phi_q(1)=1-q$ and $\Phi_q^{-1}(1-q)=1$ (verified).
Cor. 4.6 reduces to $\rho_{2+q}$ at $h=2$ and to $M_q(y,1/y)$ at $h=\infty$ exactly as claimed; the
fixed-point inversion $M_q(a,L)=L\iff\Phi_q(L)=L\Phi_q(a)\iff a=M_q(L,1/L)$ is `self_root.md` Prop. 6.2(2)
with $b=1/L\ne0$, on the correct branch ($\Phi_q^{-1}$ is a genuine bijection, Lemma 0.1 of
`deformed_factorial.md`).

**§5.** $\ell$ **is** well defined as a three-valued grade on $\{\mathcal E,\ \mathcal E(W)\setminus\mathcal E,
\ \text{rest}\}$, and Thm. 5.2 uses only the values $0$ and $1$, so no finer invariant is needed.
$\ell(2)=1$ does require $W\notin\mathcal E$, and that citation is real: Bronstein–Corless–Davenport–Jeffrey,
*Integral Transforms and Special Functions* **19** (2008) 709–712, doi:10.1080/10652460802332342, recorded as
**verified 2026-08-26** at `inverse_structure.md` L601–614 — so the file's "[CITED], reference verified there"
is accurate, not a pass-through of an unverified claim. The composition step
($W=\ln\circ\,\mathrm{sroot}_2\circ\exp$) is the same one used in `inverse_structure.md` and is sound for the
Liouvillian class. $h=3$ is correctly labelled **[OPEN]**: `inverse_structure.md` §5.3 states the equation
$te^{te^t}=\ln y$ and explicitly declines to conjecture — which matches Thm. 1.2's $\mathrm{sroot}_3$ exactly.
Prop. 5.4 (the $0$-th fiber, $M_q(a,0)=\Phi_q^{-1}(0)=e_q$, and both as the $b\to0$ blow-up of
`self_root.md` Prop. 6.2(2)) is correct; the fiber statements are immediate from $T_q(a,0)=1$.

**§6.** Rem. 6.1's proof is valid and the $y>1\Rightarrow a>1$ step (needed to apply `third_strip.md`
Prop. 2.6(3)) is available: $a=1$ gives $L=1$ and $T_q(1,\cdot)\equiv1$, and $e_q<a<1$ gives
$T_q(a,h)\in[L(a),1]$, so $y>1$ forces $a>1$. The reversal for $y<1$ is symmetric. It is correctly tagged
"PROVED given Thm. 2.8" (and inherits the $h\in(0,1)$ conditionality).

---

## 4. Must-fix list (in priority order)

1. **[B3] L201–202** — replace the false propagation identity by
   $D(f(y))=f'(y)D(y)+(\partial_af')(y)V_a(y)-V_a'(f(y))(\partial_af)(y)$, and restate the obstruction
   (the recursion is affine and invertible in both directions; it is the *sign*, not the recursion, that
   does not pull back).
2. **[B1] L169–170** — delete or rewrite the "$R(h)<0$ for $h<0$" parenthetical. Then *promote* the
   corrected statement: **$D>0$ fails on the backward orbit**, unconditionally at $q=1$ (because
   $R(-1)=0$ there), numerically at $q=0.9,0.5$. This is a new, citable negative result and it constrains
   (O1).
3. **[B4] L394–396** — $\ell(\infty)\le1$ with $=1$ **[OPEN]**; soften "the floor rises".
4. **[B2] L170–171** — remove "Conversely $D>0$ is implied by…"; keep only "$R'(0)=D(1)\ge0$ is necessary".
5. **[F7 / §7 (O1)] L336, L516–519** — (O1)'s "**equivalently**" is wrong for the same reason as B2:
   $D>0$ on the orbit is **sufficient** for Thm. 2.8, not equivalent to it. Say "sufficient". And
   Rem. 4.7(1)'s "**PROVED**" needs "given Thm. 2.8".
6. **[F3] L44–45, L150–161** — restrict Rem. 0.2 to what is proved ($h=-1$, and $h=-2,-3,\dots$ by
   Prop. 2.4(2), for $q<1$); tag non-integer $h<0$ **[NUMERICAL]**; note $h=-1$ is the domain endpoint at
   $q=1$; note that `inverse_structure.md` Thm. 2.5 excludes $q=1$ and $b=1$.
7. **[F4] L166–168** — "the unique **analytic-at-$L$** solution of the Julia equation".
8. **[F2] L128–133** — present the compact-uniformity of the Koenigs estimate as proved *here*.
9. **[F6] L253** — one sentence for "locally uniformly in $y$".
10. **[F1] L82** — name the principal branch $W_0$ and its justification $T\le1$.
11. **[F9] L452–454** — "growth", not "shrinking"; add the one-line reason and stop attributing it to
    Thm. 3.1.
12. **[F5] L206–210 + `tests/test_super_root_path.py` group 3** — extend the $D>0$ scan to $a<1$
    (it passes: $\min D\approx1.41$ at $q=0.5$, $a=0.85$), and record the negative $D$ values below the orbit.
13. **[F8] L370, L378–381** — carry over the `$\lambda\ne0$` proviso. **[F10] L456–464** — equalize the print precision.
14. **§7 bookkeeping** — add to "Numerical, not proved": Rem. 0.2 at non-integer $h<0$; the local uniformity
    in Thm. 3.4; and strike "the observed sign flip at $h=0$" from Prop. 2.6's entry in the "Proved here"
    list (that is B1).

---

## 5. Are the labels honest?

**Yes, with the four exceptions above.** In particular:
* The **[NUMERICAL]** tag on Thm. 2.8 for real $h>0$ is honest and correctly scoped: the file does *not*
  claim the unit window, and it says exactly what is missing ("the sign of $D$ away from $L$"). The warning
  not to attempt a regular-variation argument (because `third_strip_order.md` Prop. 3.4(2) shows $\eta'$ is
  log-periodic) is a real and useful piece of self-discipline.
* The **"proved reductions"** really are proved. Prop. 2.4(3) ($R>0$ on $(0,\infty)\iff$ on $(0,1]$) is a
  correct, complete, three-line argument; Prop. 2.2 (integer heights) is correct and Koenigs-free;
  Prop. 2.5 ($h=-1$) is correct for $q<1$; Prop. 2.7 ($D(L)>0$) is correct and exact. None of these is a
  numerical result wearing a proof label.
* **Conditional labels are used consistently**: Cor. 3.2, Thm. 3.4 and Rem. 6.1 all carry "PROVED given
  Thm. 2.8", and §3 flags which parts of Thm. 3.1 are unconditional ($h\ge1$).
* **[CITED-unverified]** at L84–93 is used correctly: the *attribution* is untrusted, the *mathematics* is
  re-derived on the half that is used. I re-derived that half independently and it holds.

---

## 6. Verdict: what is citable as PROVED

**Citable without qualification** (I verified each, by re-derivation and/or 25–30 dps numerics):
Thm. 1.2 (with the $t>0$ caveat), Thm. 1.3 (with the $W_0$ branch named), Prop. 2.1, Prop. 2.2,
Prop. 2.4 (all three parts, incl. the unit-window reduction), Prop. 2.5 at $h=-1$ for $q\in(0,1)$,
Prop. 2.6's flow/Julia/variational content and the **forward** half of the criterion, Prop. 2.7,
Thm. 3.1(1) for $h\ge1$ and 3.1(2), Prop. 3.3 (given F2), Prop. 4.1, Thm. 4.2, Thm. 4.3, Thm. 4.5,
Cor. 4.6, Rem. 4.7(2)–(3), Thm. 5.2 at $q=1$, Prop. 5.4(1)–(3).

**Citable as conditional on Thm. 2.8** (correctly so labelled in the file): Thm. 3.1(3), Cor. 3.2,
Thm. 3.4, Rem. 6.1, and — after F7 — Rem. 4.7(1).

**Not citable as written:** the $h<0$ half of Prop. 2.6's criterion (B1); its converse (B2); the
propagation identity in Thm. 2.8's discussion (B3); $\ell(\infty)=1$ at $q<1$ (B4); Rem. 0.2 at
non-integer $h<0$ (F3); "locally uniformly in $y$" in Thm. 3.4 (F6).

**Net assessment.** The file's four headline results — the log-coordinate identification and the
$\infty$-level elementarity (§1), the deformed nesting $\Phi_q\rightsquigarrow\ln$,
$\Phi_q^{-1}\rightsquigarrow\exp$ with its two endpoint reductions (§4), the reduction of base-monotonicity
to a unit window plus the $h<0$ counterexample (§2), and the non-monotone transcendence at $q=1$ (§5) —
**all survive**. The four breakages are localized: three are in the *commentary around* the generator
criterion (Prop. 2.6's parenthetical and converse, and Thm. 2.8's propagation formula), and one is a single
over-stated grade in Rem. 5.3. None of them is load-bearing for a headline result, and B1 converts into a
new negative result worth keeping.

**Scratch files:** `scratch/ref_srp_1.py` (§1), `ref_srp_2.py`/`ref_srp_3.py` (sign of $D$),
`ref_srp_4a.py` (propagation identity), `ref_srp_5.py` (§4), `ref_srp_6.py` ($\Theta^\pm$),
`ref_srp_7.py` (variational eq., Prop. 2.7), `ref_srp_8.py` ($h<0$, $D$'s zero).
