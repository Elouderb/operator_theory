# Canonical definitions and notation

*Card 9458edd4, workstream A1. Date 2026-08-26.*

This file is the **single source of truth for definitions and notation** across `theorems/`.
It restates definitions only — never theorems. Every entry cites the file and section it comes
from; if this file and the originating file ever disagree, **the originating file wins** and this
file is the bug. Provenance of *results* lives in `RESULTS.md`, open problems in `OPEN.md`.

Each theorem file carries a one-line pointer to this file under its header, stating which
$\mathcal L_2$ convention that file uses (§3.3).

**Contents.** 1 provenance labels · 2 Construction A core objects · 3 generators, families and
the degeneracy loci (**3.3 = the $\mathcal L_2$ resolution and per-file table**) · 4 tangent
kernels and rank flows · 5 second-strip continuations, the wobble, the selection axioms ·
6 the deformed factorial, the unit shift, the hierarchy · 7 the third strip (regimes, Koenigs,
defect, coordinates) · 8 rank inverse, inverse structure, self-roots · 9 super-root objects ·
10 Reading C and entire solutions · 11 **notation translation table** · 12 reserved letters and
known clashes.

---

## 1. Provenance label legend

Used uniformly in `theorems/*.md` (wording from `deformed_factorial.md` header, `no_go.md`
header, `inverse_structure.md` header, `rank_velocity.md` header).

| label | meaning |
|---|---|
| **[PROVED]** | proved in full in the file, or a one-line reduction to a cited, verified theorem |
| **[PROVED (computer-assisted)]** | proof depends on an interval/certified numerical computation carried out in `tests/` (e.g. `characterization_entire_round2.md` §1.3) |
| **[CITED]** | reduced to a named **external** theorem that has been read at source and quoted verbatim in the repository |
| **[CITED-unverified]** | attributed to a source that could **not** be opened; bibliographic data from secondary literature. Never load-bearing where it appears |
| **[NUMERICAL]** | high-precision evidence only (mpmath/sympy, typically 30 dps), no proof; always flagged in the statement |
| **[PARTIAL]** | part of the statement proved, with the exact missing estimate identified |
| **[HEURISTIC]** | non-rigorous motivating prose, explicitly fenced off |
| **[OPEN]** | not proved either way here |

Referee reports (`theorems/*_REFEREE.md`) use a separate verdict legend: **HOLDS / HOLDS WITH FIX
/ BROKEN** (`no_go.md` header, `wobble_selection.md` header).

---

## 2. Construction A: the core objects

*Source: `deformed_factorial.md` §0; `rank_velocity.md` §0; `inverse_structure.md` §0;
`self_root.md` §0; `third_strip.md` §0; `paper/NOTATION.md`.*

Throughout $X:=(0,\infty)=\mathbb R_{>0}$. The parameter $q$ is **fixed** in $(0,1)$ unless said
otherwise; $q=0$ and $q=1$ occur only as limits and are always flagged.

$$\Phi_q(x):=(1-q)x+q\ln x\quad(x>0),\qquad
\alpha:=\frac{1-q}{q},\qquad \kappa:=\frac{q}{1-q}=\frac1\alpha .$$

`third_strip.md` and `super_root_path.md` write $\alpha_q$ for $\alpha$. $\Phi_0=\mathrm{id}$,
$\Phi_1=\ln$.

**Generator facts (`deformed_factorial.md` Lemma 0.1, [PROVED]; quoted verbatim by
`self_root.md` Lem. 0.1, `inverse_structure.md` §0, `rank_velocity.md` §0, `third_strip.md` §0).**
$\Phi_q$ is a real-analytic, strictly increasing, strictly **concave** bijection
$X\to\mathbb R$, with
$$\Phi_q'(x)=(1-q)+\frac qx>0,\qquad \Phi_q''(x)=-\frac q{x^2}<0,\qquad \Phi_q'''(x)=\frac{2q}{x^3}>0,
\qquad \Phi_q(1)=1-q .$$

**Inverse, Lambert form.** $W$ is always the **principal** Lambert branch $W_0$ (real, on
$[-1/e,\infty)$); the non-principal branch $W_{-1}$ appears only where named explicitly
(`super_root_path.md` Thm. 1.3, `complex_rank.md` §4).
$$\boxed{\ \Phi_q^{-1}(s)=\frac1\alpha\,W\!\bigl(\alpha e^{s/q}\bigr)\ }\qquad(q\in(0,1)).$$

**Moving identity.** $\displaystyle e_q:=\Phi_q^{-1}(0)=\frac{W(\alpha)}\alpha=e^{-W(\alpha)}
\in(0,1)$; $e_1=1$. It is the neutral element of $A_q$ and the unique zero of $\Phi_q$.

**The two strip operations.**
$$A_q(a,b):=\Phi_q^{-1}\bigl(\Phi_q(a)+\Phi_q(b)\bigr)
=\frac1\alpha W\bigl(\alpha\,ab\,e^{\alpha(a+b)}\bigr),$$
$$M_q(a,b):=\Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr)
=\frac1\alpha W\bigl(\alpha\,a^{b}e^{\alpha ab}\bigr).$$

**Rank convention** (`no_go.md` §0, adopted repo-wide): $H_1(a,b)=a+b$, $H_2=ab$, $H_3=a^b$,
$H_4={}^b a$. Strips:
$$a[1{+}q]b:=A_q(a,b),\qquad a[2{+}q]b:=M_q(a,b),\qquad a[3{+}q]h:=T_q(a,h)\ (\S7),$$
with endpoints $A_0=H_1$, $A_1=M_0=H_2$, $M_1=H_3$. So $\partial_r=\partial_q$ on each open
strip. The checkpoint's $H_r=\mathcal S_r(H_0)$ indexing differs by a shift of base point only
(`no_go.md` §0 re-indexing note). **Never** use $t$ for the Construction-A strip parameter
(`paper/NOTATION.md`); $t$ is reserved for a general generator family $\Phi_t$.

**Gauge.** $\Phi\mapsto c\Phi$, $c\ne0$, leaves both $A_\Phi$ and $M_\Phi$ unchanged
(`characterization.md` §1, `stationary_rigidity.md` §0).

**Slot types (`inverse_structure.md` §0, standing warning).** In $A_q(a,b)$ **both** arguments
are carrier points of $X$. In $M_q(a,b)$ the first is a carrier point and the second a **real
scalar** ($b\in\mathbb R$ arbitrary; $M_q(a,b)>0$ always). In $T_q(a,h)$ the first is a carrier
point and the second a **real height**. Most rank-dependent pathology is this type change.

**Semigroup caveat (`no_go.md` §0).** At $q=0$, $\Phi_0=\mathrm{id}$ maps $X$ onto $(0,\infty)$,
not onto $\mathbb R$: $(X,A_0)=(X,+)$ is only a semigroup, with no identity in the domain. The
algebraic structure of $(X,A_t)$ jumps at $t=0$. Negative reals and $0$ are never in play.

**Other standing symbols.** $\psi:=\Gamma'/\Gamma$ (digamma) in `deformed_factorial.md` §0 and
`paper2/NOTATION.md` — **but** $\psi$ is the **Koenigs function** in `third_strip.md`,
`third_strip_order.md`, `base_monotonicity.md`, `inverse_structure.md` §0 and
`super_root_path.md` (§12). $T(x):=x(x+1)/2$ (triangular polynomial) in `deformed_factorial.md`
§0 — **but** $T$, $T_q$ is the third strip elsewhere (§12).

---

## 3. Generators, generator families, and the degeneracy loci

### 3.1 Generators and families

*Source: `no_go.md` §1.1 (Defs. 1.1–1.9); `characterization.md` §1; `wobble_selection.md` Def. 0.1;
`stationary_rigidity.md` §0.*

* **Generator** — `no_go.md` Def. 1.1 / `wobble_selection.md` Def. 0.1: a strictly monotone
  $C^1$ bijection $\Phi:X\to I$ onto an **open interval** $I\subseteq\mathbb R$, with
  $\Phi'\ne0$ everywhere. `characterization.md` §1 uses the weaker "continuous and strictly
  monotone". `stationary_rigidity.md` §0 uses the stronger "$C^2$, strictly increasing bijection
  $X\to\mathbb R$" (surjectivity onto **all** of $\mathbb R$ is load-bearing there).
* **Induced operations.** $A_\Phi(a,b)=\Phi^{-1}(\Phi(a)+\Phi(b))$ (conjugated addition;
  associative, commutative), $M_\Phi(a,b)=\Phi^{-1}(b\Phi(a))$ (conjugated scaling).
* **Generator family** — `no_go.md` Def. 1.2: $\Phi:[0,1]\times X\to\mathbb R$, $(t,x)\mapsto
  \Phi_t(x)$, with **(G1)** each $\Phi_t$ a generator onto $I_t$, $\Phi_0=\mathrm{id}_X$,
  $\Phi_1=\ln$. Def. 1.2 carries **no** $t$-regularity; that is imposed separately as (G3)/(G3′).
* **Domain hypotheses** — `no_go.md` §1.1: **(G2)** local at the junction; **(G2′)** global on
  the whole strip ($\Phi_t(a)+\Phi_t(b)\in I_t$ and $b\Psi_t(a)\in J_t$ for all $t$, all $(a,b)$).
  Both hold whenever $I_t=J_t=\mathbb R$ on $(0,1]$, hence for Construction A.
* **Two families allowed.** The first strip may use $\Phi$ and the second an unrelated $\Psi$
  (`no_go.md` Def. 1.3). The checkpoint's $\Psi=\Phi$ is a genuine extra assumption.
* **Rank clock** — `no_go.md` Def. 1.8: a pair of continuous nondecreasing surjections
  $\theta_1,\theta_2:[0,1]\to[0,1]$; the induced **generator-strip rank curve** on $[1,3]$ is
  $H_r=A^\Phi_{\theta_1(r-1)}$ on $[1,2]$ and $M^\Psi_{\theta_2(r-2)}$ on $[2,3]$. The clock is
  *regular at the junction* if $\lambda:=\theta_1'(1^-)$ and $\mu:=\theta_2'(0^+)$ exist and are
  finite. **This $\lambda,\mu$ are clock speeds and are unrelated to the Koenigs multiplier
  $\lambda$ of §7** — the clash is flagged in `third_strip.md` §0 and `paper/NOTATION.md`.
* **Junction paths** — `no_go.md` Def. 1.9 (the technically primary object): a *left path*
  $(G_r)_{r\le2}$ with $G_2=\ln$ and a *right path* $(\widetilde G_r)_{r\ge2}$ with
  $\widetilde G_2=\mathrm{id}$, giving $H_r=A^{G_r}$ ($r\le2$), $H_r=M^{\widetilde G_r}$
  ($r\ge2$). Junction paths **absorb the clock**, so no clock appears in `no_go.md` §2–§3.
* **Pointwise differentiability / tangent** — `no_go.md` Def. 1.5: $r\mapsto H_r$ is pointwise
  differentiable at $r_0$ if $r\mapsto H_r(a,b)$ is, for every $(a,b)\in X\times X$; the tangent
  is $\dot H_{r_0}(a,b)=\partial_rH_r(a,b)|_{r_0}$. At an interior point with different formulas
  on the two sides, this means both one-sided derivatives exist **and agree**. The ambient space
  must consist of functions on **all** of $X\times X$ (`no_go.md` Rem. 1.6, Ex. 1.7).
* **Path** (rigidity setting) — `stationary_rigidity.md` §0: $(\Phi_t)_{t\in[0,1]}$, $C^1$ in $t$
  pointwise and $C^2$ in $x$, with $u_t:=\partial_t\Phi_t$ again $C^2$ in $x$ and
  $\partial_t\Phi_t'=u_t'$; $\Phi_0\in\mathbb R^\times\cdot\mathrm{id}$,
  $\Phi_1\in\mathbb R^\times\cdot\ln$. Write $A_t:=A_{\Phi_t}$, $M_t:=M_{\Phi_t}$.

### 3.2 The loci and the functional equations

*Source: `characterization.md` §1 (F1), (F2); `rank_velocity.md` §0 Rem. 0.1–0.2;
`complex_rank.md` Def. 1.3; `stationary_rigidity.md` §0; `base_monotonicity.md` §0.*

**First-strip degeneracy locus** — unambiguous, one convention repo-wide:
$$\mathcal L_1:=\{(a,b)\in X^2:\ a+b=ab\}=\{(a-1)(b-1)=1\}\subset(1,\infty)^2 .$$
On it $b=\tfrac a{a-1}$, $\tfrac1a+\tfrac1b=1$, and $a+b=ab=\tfrac{a^2}{a-1}=:C(a)\ge4$.

**Second-strip degeneracy locus — two conventions.**
$$\boxed{\ \mathcal L_2^{\mathrm{full}}:=\{(a,b)\in X^2:\ a^{b}=ab\}\ }\qquad\text{(the \emph{entire} zero set of }a^b-ab\text{ on }X^2),$$
$$\boxed{\ \mathcal L_2^{+}:=\{(a,b):\ a^{\,b-1}=b,\ b>1\}=\bigl\{(b^{1/(b-1)},b):b>1\bigr\}\ }\qquad(a\in(1,e)).$$

**Branch decomposition of $\mathcal L_2^{\mathrm{full}}$** (`rank_velocity.md` Rem. 0.1):
dividing by $a>0$, $a^b=ab$ is $a^{b-1}=b$, so for $b\ne1$ the solutions are $a=b^{1/(b-1)}$ for
**every** $b>0$, $b\ne1$ — and the exponent changes sign at $b=1$, so the curve has **two**
halves. Hence
$$\mathcal L_2^{\mathrm{full}}=\bigl\{(b^{1/(b-1)},b):b>0,\ b\ne1\bigr\}\ \cup\ \{b=1\}\ \cup\ \{(1,1)\},$$
with $a\in(1,e)$ on the upper half ($b>1$) and $a\in(e,\infty)$ on the lower half ($0<b<1$),
$a\to e$ from both sides. Canonical lower-half witness: $(a,b)=(4,\tfrac12)$, where
$a^b=4^{1/2}=2=4\cdot\tfrac12=ab$. Further witnesses (30 dps, `rank_velocity.md` Rem. 0.1,
`complex_rank.md` §1): $b=0.2\Rightarrow a=7.47674390611$; $b=0.8\Rightarrow a=3.0517578125$;
$b=0.95\Rightarrow a=2.78950981752$. The line $b=1$ is in $\mathcal L_2^{\mathrm{full}}$ because
$a^1=a\cdot1$ for all $a$. $(2,2)$ lies on **both** loci; indeed
$\mathcal L_1\cap\mathcal L_2^{\mathrm{full}}=\{(2,2)\}$, since $\mathcal L_1$ forces $b>1$.

So $\mathcal L_2^{+}\subsetneq\mathcal L_2^{\mathrm{full}}$: $\mathcal L_2^{+}$ is the upper half
only, with $b>1$ built into the definition.

**The locus-preservation functional equations** (`characterization.md` §1; restated verbatim in
`stationary_rigidity.md` §0). Both are **linear** in $\Phi$, so their solution sets
$\mathcal S_1,\mathcal S_2$ are real vector spaces containing $\operatorname{span}\{x,\ln x\}$:
$$\text{(F1)}\quad \Phi(a)+\Phi\Bigl(\tfrac a{a-1}\Bigr)=\Phi\Bigl(\tfrac{a^2}{a-1}\Bigr)\ \ (a>1),
\qquad
\text{(F2)}\quad b\,\Phi\bigl(b^{1/(b-1)}\bigr)=\Phi\bigl(b^{\,b/(b-1)}\bigr)\ \ (b>1).$$
In the card parametrisation $a=1+s$, $b=1+1/s$, $g(s)=\Phi(1+s)$, (F1) reads
$g(s)+g(1/s)=g(1+s+1/s)$. Both make sense for arbitrary $\Phi$ (no injectivity needed) and
specialise to statements about $A_\Phi,M_\Phi$ when $\Phi$ is a generator.

**Domain note (`characterization.md` §1).** $\mathcal L_1$ lives entirely in $a,b>1$, $c\ge4$;
$\mathcal L_2^{+}$ in $a\in(1,e)$, $c\in(e,\infty)$. *Neither functional equation constrains
$\Phi$ on $(0,1]$ at all.* Anything forcing $\Phi$ there does so through a regularity hypothesis
(analytic continuation), never through the equation.

### 3.3 Which file uses which $\mathcal L_2$ — the resolution

The discrepancy was found and flagged by `rank_velocity.md` Rem. 0.2 and re-flagged by
`complex_rank.md` §1 (Warning, referee round 1 fix 2). **It is a genuine mathematical
difference, not a typo:** `rank_velocity.md` Thm. 2.1 asserts an *equality of sets* and is
**false** for $\mathcal L_2^{+}$, because $M_q(4,\tfrac12)=2$ for every $q$ and
$\partial_qM_q(4,\tfrac12)\equiv0$ — a stationary point with $b<1$. Conversely the restriction
is harmless in `characterization.md`, whose (F2) and $b=e^\mu$, $\mu>0$ parametrisation only ever
need one half of the curve, and whose locus-preservation statements are about $M_\Phi$ mapping
that half into itself. (`stationary_rigidity.md` Lemma 4.2 [PROVED] shows the two halves impose
the *same* conditions on $\Phi$: (F2) for $b>1$ $\iff$ $M_\Phi$ preserves the whole of
$\mathcal L_2^{\mathrm{full}}$ — so the *solution spaces* coincide even though the *sets* do not.)

**Rule going forward:** unqualified $\mathcal L_2$ means $\mathcal L_2^{\mathrm{full}}$, matching
both papers (`paper/NOTATION.md`: `\lociB` $=\{(a,b)\in\mathbb R_{>0}^2:a^b=ab\}$). A reader
importing the symbol from `characterization.md` **must widen it first**.

| file | convention | where stated |
|---|---|---|
| `characterization.md` | **$\mathcal L_2^{+}$** (b>1 built in) | §1, "Second-strip degeneracy locus" |
| `rank_velocity.md` | **$\mathcal L_2^{\mathrm{full}}$** | §0 boxed def. + Rem. 0.1–0.2 |
| `complex_rank.md` | **$\mathcal L_2^{\mathrm{full}}$** | Def. 1.3 + Warning |
| `stationary_rigidity.md` | **$\mathcal L_2^{\mathrm{full}}$** (written $\mathcal L_2^{\mathrm{full}}$) | §0; Lem. 4.2 |
| `base_monotonicity.md` | **$\mathcal L_2^{\mathrm{full}}$** (written $\mathcal L_2^{\mathrm{full}}$) | §0 |
| `third_strip.md` | **$\mathcal L_2^{\mathrm{full}}$** (single mention, §6) | §6 |
| `self_root.md` | **neither** — $\mathcal L_1,\mathcal L_2$ there are the *universal self-root* loci in $(a,n)$-coordinates | Def. 5.0 |
| `no_go.md`, `wobble_selection.md`, `deformed_factorial.md`, `deformed_hierarchy.md`, `third_strip_order.md`, `inverse_structure.md`, `super_root_path.md`, `third_superroot_transcendence.md`, `characterization_entire*.md`, `reading_c*.md` | **not used** (the locus condition appears, if at all, only as axiom (L) or via (F1)/(F2)) | — |

**`self_root.md` Def. 5.0 (a different object, same letters).** For a strip $S\in\{1,2\}$,
$$\mathcal L_S:=\{(a,n)\in(0,\infty)^2:\ a[r]a=n\ \text{for every rank }r\text{ of strip }S\}$$
(endpoints $q=0,1$ included as limits). These live in $(a,n)$-coordinates, not $(a,b)$, and are
*point sets*: $\mathcal L_1=\{(2,4)\}$, $\mathcal L_2=\{(1,1),(2,4)\}$. `complex_rank.md` §0
flags this as "a *different* $\mathcal L_1\cap\mathcal L_2$" (its Rem. 5.9).

---

### 3.4 Higher loci (added 2026-08-27; source `higher_strip_locus.md` §0, §C.1)

$\mathcal L_k:=\{(a,b):a[k]b=a[k{+}1]b\}$. Beyond $\mathcal L_1,\mathcal L_2$ of §3.2:
$\mathcal L_3=\{a^h=a\!\uparrow\!\uparrow\!h\}$ (`rank_velocity.md` §5.5) and
$\mathcal L_4=\{a\!\uparrow\!\uparrow\!y=a[5]y\}$ (`higher_strip_locus.md` §B.0), with $\uparrow\uparrow$
= regular tetration $=T_1(a,\cdot)$ and $a[5]\cdot=T^{(4)}_1(a,\cdot)$ = regular pentation. Real heights
require $1<a\le e^{1/e}$; on $0<a<1$ each $\mathcal L_k$, $k\ge3$, means its integer-height slice. Known
members inside the respective admissible windows: only the trivial ones ($b\in\{0,1\}$, $a=1$) for
$k=3,4$ (`higher_strip_locus.md` Thm. A.7, §B.1); the nontrivial branches all lie above
$e^{1/e}>a_+(q)$, in particular $(2,2)\in\mathcal L_3\cap\mathcal L_4$ is outside every window.

## 4. Tangent kernels, hypothesis (T), and rank flows

*Source: `no_go.md` §2–§3, §5; `rank_velocity.md` §0, §1.3; `complex_rank.md` §5.2;
`stationary_rigidity.md` §1.*

**Hypothesis (T)** — `no_go.md` §2. There are functions $u,v:X\to\mathbb R$ such that for every
$(a,b)\in X\times X$ the one-sided derivatives exist and equal
$$\partial_rH_r(a,b)\big|_{r=2^-}=L_u(a,b),\qquad \partial_rH_r(a,b)\big|_{r=2^+}=R_v(a,b).$$

**The tangent kernels** (quoted verbatim by `rank_velocity.md` §0, `complex_rank.md`,
`stationary_rigidity.md`; the Lean names are `Hyperops.L`, `Hyperops.R`):
$$\boxed{\ L_u(a,b):=ab\bigl[u(a)+u(b)-u(ab)\bigr],\qquad R_v(a,b):=b\,v(a)-v(ab).\ }$$
Sufficient conditions for (T) are `no_go.md` Lemma 2.1 ((G3) + one-sided differentiability),
which also forces $u,v$ **continuous**.

**The matching condition** $(\star)$ — `no_go.md` §3: $L_u(a,b)=R_v(a,b)$ for all $a,b>0$; this
is exactly what differentiability of $r\mapsto H_r$ at $r=2$ means. The curve
$\Gamma:=\{L_u=R_v\}$ **strictly contains** $\mathcal L_1\cap\mathcal L_2^{\mathrm{full}}=\{(2,2)\}$
(`complex_rank.md` §0, correcting the memo).

**The endpoint perturbation for Construction A** — `rank_velocity.md` §0:
$$\boxed{\ u(x):=\partial_q\Phi_q(x)=\ln x-x\ }\qquad\text{(independent of }q),$$
which is the $u_1=v_0=\ln-\mathrm{id}$ of `no_go.md` Rem. 3.7 (raw clock, $\lambda=\mu=1$). That
$\Phi_q$ is *affine in $q$* is the one special feature of Construction A used there. With this
$v=u$, $R_v(a,b)=(b-1)\ln a-\ln b$ (`complex_rank.md` §1, §5.2), whose zero set is exactly
$\mathcal L_2^{\mathrm{full}}$.

---

## 5. Second-strip continuations, the wobble, and the selection axioms

*Source: `wobble_selection.md` §0 (Defs. 0.1–0.3, Rems. 0.4a, 0.4, 0.5); `no_go.md` §7(a).*

**Second-strip continuation** (`wobble_selection.md` Def. 0.2). A map $N:X\times X\to X$ with
$$N(a,b+1)=A^\Phi\bigl(a,N(a,b)\bigr)\ (a,b>0),\qquad N(a,1)=a\ (a>0). \tag{R}$$
Writing $F_a(b):=\Phi(N(a,b))$, (R) says $F_a(b+1)=F_a(b)+\Phi(a)$, hence
$$\boxed{\ \Phi\bigl(N(a,b)\bigr)=b\,\Phi(a)+p(a,b),\qquad p(a,b+1)=p(a,b),\qquad p(a,1)=0\ }\tag{W}$$
and conversely, **provided** the range condition **(D)** $b\Phi(a)+p(a,b)\in I$ holds for all
$a,b>0$. For Construction A, $I=\mathbb R$ and (D) is automatic.

**The wobble** $p$ (`wobble_selection.md` Def. 0.2). $p\equiv0$ is the **canonical**
(scalar-action) continuation $N=M^\Phi$. Since $p(a,\cdot)$ is $1$-periodic on $(0,\infty)$ it
extends uniquely to a $1$-periodic function on $\mathbb R$; with $p(a,1)=0$ this gives
$p(a,n)=0$ for every $n\in\mathbb Z$ — **every** continuation agrees with $M^\Phi$ at every
integer height, which is why the recursion cannot see the wobble.

**Single generator, not a family.** `wobble_selection.md` fixes one $\Phi$ and suppresses $t$;
to return to the family setting of `no_go.md` §7(a), take $\Phi:=\Phi_t$ and replace $p$ by
$t(1-t)p$ — a positive constant in $(a,b)$ for $t\in(0,1)$, killing the wobble at $t\in\{0,1\}$.

**Candidate axioms** (`wobble_selection.md` Def. 0.3), for a continuation $N$ with wobble $p$:

| tag | axiom |
|---|---|
| **(S)** | *scalar action*: $N(a,b+b')=A^\Phi(N(a,b),N(a,b'))$ for all $b,b'>0$ |
| **(S₂)** | *diagonal scalar action* (doubling): $N(a,2b)=A^\Phi(N(a,b),N(a,b))$ |
| **(S′)** | *scalar composition*: $N(N(a,b),c)=N(a,bc)$ |
| **(C)** | *$\Phi$-convexity*: $b\mapsto\Phi(N(a,b))$ convex on $(0,\infty)$, each $a$ |
| **(C₁)** | $\Phi$-convexity on $[1,\infty)$ |
| **(C$_\ell$)** | $\Phi$-convexity on some interval of length $\ell$ |
| **(J)** | $\Phi$-midpoint (Jensen) convexity on an interval of length $>1$ |
| **(Ñ)** | *plain convexity*: $b\mapsto N(a,b)$ convex on $(0,\infty)$ |
| **(K)** | *Kneser*: $p(a,\cdot)$ has a $1$-periodic **entire** extension, bounded on $\bar S=\{0\le\operatorname{Re}b\le1\}$ |
| **(K$^+$)** | as (K), bounded only on the **upper** half-strip $\bar S^{+}$ |
| **(G)** | *growth*: $1$-periodic entire extension with $M(y):=\sup_{0\le x\le1}|p(a,x+iy)|$ and $\liminf_{y\to-\infty}M(y)e^{-2\pi|y|}=0$ |
| **(L)** | *second-strip locus preservation*: $N(a,b)=ab$ whenever $a^b=ab$ |
| **(M)** | *monotonicity*: $b\mapsto N(a,b)$ strictly monotone for every $a$ with $\Phi(a)\neq0$ |
| **(A)** | real-analyticity in $b$ |
| **(B)** | boundedness in $b$ on $\mathbb R$ of $p(a,\cdot)$ |

Two conventions attached to that table, both load-bearing:

* **(M) must exclude the zeros of $\Phi$** (`wobble_selection.md` Rem. 0.4a). If $\Phi(a)=0$ then
  $F_a=p(a,\cdot)$ is $1$-periodic, so monotone only if constant, hence never *strictly*
  monotone: unrestricted (M) is satisfiable by **no** continuation, canonical one included. For
  Construction A, $\Phi_q$ vanishes at $e_q$. On $\{a<e_q\}$, $\Phi_q(a)<0$ and
  $b\mapsto N(a,b)$ is strictly **decreasing** — say "monotone", never "increasing".
* **(B) is vacuous** (`wobble_selection.md` Rem. 0.5): a continuous $1$-periodic $p$ is bounded
  automatically. No growth condition in the *real* variable $b$ carries information.

**Logical caveat, stated once** (`wobble_selection.md` Rem. 0.4). Any two axioms that force
$p\equiv0$ are *equivalent as selection axioms* — on the solution set of (R) they cut out the
same singleton. Comparisons between them are about ease of verification, side regularity needed,
and behaviour on near-solutions.

---

## 6. The deformed factorial, the unit shift, and the hierarchy

*Source: `deformed_factorial.md` §0 (Defs. 0.2–0.5); `deformed_hierarchy.md` §0 (Defs. 0.1–0.3,
0.5, Lem. 0.4, Thm. 0.7, Rem. 0.8); `paper2/NOTATION.md`.*

### 6.1 The deformed factorial

$T(x):=\dfrac{x(x+1)}2$ is the **triangular polynomial** (`deformed_factorial.md` §0; paper 2
writes it $\tau$, macro `\Tri`, because $T$ is reserved there for the interval endpoint of
$[T,T+1]$; the Lean name is `Hyperops.T`).

**Definition 0.2 (`deformed_factorial.md`).** For $x>-1$,
$$\boxed{\ \mathfrak F_q(x):=\Phi_q^{-1}\bigl[G_q(x)\bigr],\qquad
G_q(x):=(1-q)T(x)+q\ln\Gamma(x+1)\ }$$
equivalently $\mathfrak F_q(x)=\frac1\alpha W\bigl(\alpha\,\Gamma(x+1)e^{\alpha T(x)}\bigr)$;
both make sense wherever $\Gamma(x+1)>0$.

**Definition 0.3 (generator coordinates — the unit shift).** For
$\mathfrak F:(-1,\infty)\to(0,\infty)$ put
$$f:=\Phi_q\circ\mathfrak F(\cdot-1):(0,\infty)\to\mathbb R,\qquad\text{so}\qquad
\mathfrak F(x)=\Phi_q^{-1}\bigl(f(x+1)\bigr).$$
The coordinate of $\mathfrak F_q$ is $f_q(x):=G_q(x-1)=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)$; the
inhomogeneity is $g:=\Phi_q$; and $\Delta u(x):=u(x+1)-u(x)$. In this coordinate the recurrence
becomes **Krull's equation (K)**: $\Delta f=\Phi_q$ on $(0,\infty)$, $f(1)=0$.

> **Mind the unit shift, once and for all** (`deformed_factorial.md` Def. 0.5, repeated as
> `deformed_hierarchy.md` Def. 0.3 and as a "state it prominently" rule in `paper2/NOTATION.md`).
> The axioms are stated for $f$ on $(0,\infty)$, while Theorem F and Prop. G speak of
> $\Phi_q\circ\mathfrak F=f(\cdot+1)$ on $(-1,\infty)$. Immaterial for *eventual* conditions,
> exact for global ones, but **load-bearing in Prop. G(4)**, where "increasing on $[1,\infty)$"
> means $F'>0$ on $[2,\infty)$ and would be **false** about $f$ on $[1,\infty)$ (since
> $f_q'(1)<0$ for $q>1/(1+2\gamma)\approx0.4641$).

**Definition 0.4 (higher-order convexity, after Marichal–Zenaïdi).** For an integer $p\ge0$, $u$
is **$p$-convex** on an interval if all divided differences of order $p+1$ are $\ge0$;
**$p$-concave** if $-u$ is $p$-convex. So $0$-convex $=$ nondecreasing, $1$-convex $=$ convex.
For $u\in C^p$ on an open interval: $p$-convex **iff $u^{(p)}$ is nondecreasing**; for
$u\in C^{p+1}$: iff $u^{(p+1)}\ge0$. **Eventually $p$-convex** $=$ $p$-convex on some
$[B,\infty)$. "$\Phi_q$-$p$-convex" means "$\Phi_q\circ\mathfrak F$ is $p$-convex".

**Definition 0.5 (the candidate selection axioms).** For a solution $\mathfrak F$ of (R) with
coordinate $f=\Phi_q\circ\mathfrak F(\cdot-1)$:

| tag | axiom |
|---|---|
| **(R)** | *recurrence*: $\mathfrak F(x+1)=A_q(\mathfrak F(x),x+1)$ for all $x>-1$ |
| **(N)** | *normalization*: $\mathfrak F(0)=e_q$, equivalently $f(1)=0$ |
| **(C$_0$)** | $f$ eventually nondecreasing ($0$-convex) |
| **(C$_1$)** | $f$ convex on $(0,\infty)$ — the literal Bohr–Mollerup axiom |
| **(C$_1^{\mathrm{ev}}$)** | $f$ eventually convex or eventually concave |
| **(C$_2$)** | $f$ eventually $2$-convex **or** eventually $2$-concave |
| **(C$_2^{[T]}$)** | $f$ $2$-convex or $2$-concave on the single interval $[T,T+1]$ |
| **(S)** | $f$ $2$-concave on $(0,\infty)$ — the property $f_q$ actually has |

**The impostor** (`deformed_factorial.md` Prop. G): for $0<\varepsilon<\frac{1-q}{4\pi^2}$,
$$p_\varepsilon(x):=\varepsilon(\cos2\pi x-1),\qquad
\mathfrak F_\varepsilon:=\Phi_q^{-1}\bigl[f_q(\cdot+1)+p_\varepsilon(\cdot+1)\bigr]
\ \text{on }(-1,\infty).$$
**Paper 2 writes this $\mathfrak G_\varepsilon$** (macro `\Gimp`) and calls the periodic defect
$w$, not $p$ — `p` is reserved there for the order of convexity (`paper2/NOTATION.md`).

### 6.2 The hierarchy

**Definition 0.1 (`deformed_hierarchy.md`).** $\mathfrak F^{[0]}_q(x):=x$ on $(-1,\infty)$ (the
identity level) and, for $k\ge1$ and integers $n\ge1$,
$$\mathfrak F^{[k]}_q(n):=\operatorname{Fold}_{A_q}\bigl(\mathfrak F^{[k-1]}_q(1),\dots,
\mathfrak F^{[k-1]}_q(n)\bigr),\qquad \mathfrak F^{[k]}_q(0):=e_q\ \text{(empty fold)} .$$
So $\mathfrak F^{[1]}_q=\mathfrak F_q$ and $\mathfrak F^{[2]}_q$ is the deformed
superfactorial. In generator coordinates $G^{[k]}:=\Phi_q\circ\mathfrak F^{[k]}_q$ (with
$G^{[0]}=\Phi_q$) this is $G^{[k]}(n)=\sum_{j\le n}G^{[k-1]}(j)$, and
$$(\mathrm R_k)\quad \mathfrak F^{[k]}_q(x+1)=A_q\bigl(\mathfrak F^{[k]}_q(x),\ \mathfrak F^{[k-1]}_q(x+1)\bigr),
\qquad (\mathrm N)\quad \mathfrak F^{[k]}_q(0)=e_q .$$

**Definition 0.2 (the two halves).** The interpolant is *defined* by splitting the generator
coordinate and iterating each half separately:
$$\boxed{\ G^{[k]}(x)=(1-q)P_k(x)+q\,L_k(x),\qquad P_0(x)=x,\quad L_0(x)=\ln x,\ }$$
$$P_k(n)=\sum_{j\le n}P_{k-1}(j),\qquad L_k(n)=\sum_{j\le n}L_{k-1}(j)\quad(n\in\mathbb N),$$
so $\mathfrak F^{[k]}_q=\Phi_q^{-1}\circ G^{[k]}=\frac1\alpha W(\alpha e^{L_k}e^{\alpha P_k})$ is
real-analytic on $(-1,\infty)$, not merely a sequence. At $q=0$ it degenerates to $P_k$ (iterated
triangular numbers), at $q=1$ to $e^{L_k}$ (the Barnes/multiple-gamma hierarchy).

**Definition 0.3 (Krull's equation at level $k$; the unit shift again).** The coordinate of a
solution of $(\mathrm R_k)$ is $f:=\Phi_q\circ\mathfrak F(\cdot-1)$, so $f_k(x):=G^{[k]}(x-1)$,
and $(\mathrm R_k),(\mathrm N)$ become
$$\boxed{\ (\mathrm K_k)\qquad \Delta f=G^{[k-1]}\ \text{ on }(0,\infty),\qquad f(1)=0.\ }$$
Write $f_k=(1-q)\mathcal P_k+q\,\ell_k$ with $\mathcal P_k(x):=P_k(x-1)$, $\ell_k(x):=L_k(x-1)$.
Paper 2 additionally writes $\delta_k:=-f_k^{(k+2)}>0$ and the impostor window
$\varepsilon^{\max}_k(q)=(1-q)(2\pi)^{-(k+1)}$ (`paper2/NOTATION.md`).

**The polynomial half** (`deformed_hierarchy.md` Lem. 0.4): $P_k(x)=\binom{x+k}{k+1}$,
$\mathcal P_k(x)=\binom{x+k-1}{k+1}$ — degree $k+1$, leading coefficient $1/(k+1)!$, $P_k(0)=0$,
$P_1=T$ the triangular numbers. **Never write $\tau$/`\Tri` at a level $>1$** (`paper2/NOTATION.md`).

**The log half** (`deformed_hierarchy.md` Def. 0.5, Thm. 0.7). For integers $m\ge0$,
$$\lambda_m(x):=\zeta'(-m,x)-\zeta'(-m)\qquad(\zeta(s,x)=\text{Hurwitz zeta},\ {}'=\partial_s),$$
the principal indefinite sum of $x^m\ln x$: $\Delta\lambda_m(x)=x^m\ln x$, $\lambda_m(1)=0$, and
$\lambda_0=\ln\Gamma$ (Lerch). With
$Q_k(x,t):=\binom{x-t+k-1}{k-1}=\sum_{m=0}^{k-1}c_{k,m}(x)t^m$ (so $Q_1\equiv1$ and $c_{k,m}$ is
a polynomial of degree $\le k-1-m$),
$$\boxed{\ L_k(x):=\sum_{m=0}^{k-1}c_{k,m}(x)\,\lambda_m(x+1)\ }\qquad(x>-1),$$
real-analytic on $(-1,\infty)$, with $\Delta L_k(x)=L_{k-1}(x+1)$ and $L_k(0)=0$. Explicitly
$L_1(x)=\ln\Gamma(x+1)$ and $L_2(x)=(x+1)\lambda_0(x+1)-\lambda_1(x+1)=\ln G(x+2)$ ($G$ = Barnes'
$G$; that identification is **[CITED + NUMERICAL] (`mzbook2022` eq. (10.12))**, and nothing depends on it).
Correspondingly $\ell_1=\ln\Gamma$ and $\ell_2(x)=x\lambda_0(x)-\lambda_1(x)=\ln G(x+1)$.
The identification of $e^{L_k}$ with the Barnes/Vignéras multiple gamma functions past $k=2$ is
**[CITED]** and used nowhere (`deformed_hierarchy.md` Rem. 0.8).

**The level-$k$ impostor** (`deformed_hierarchy.md` Thm. B): for
$0<\varepsilon\le\frac{1-q}{(2\pi)^{k+1}}$, same $p_\varepsilon(x)=\varepsilon(\cos2\pi x-1)$ and
$\mathfrak F_\varepsilon=\Phi_q^{-1}[f_k(\cdot+1)+p_\varepsilon(\cdot+1)]$. Paper 2 writes it
$\mathfrak G^{[k]}_\varepsilon$ (macro `\Gimpk`).

---

## 7. The third strip: regimes, Koenigs, defect, coordinates

*Source: `third_strip.md` §0–§2 (Cor. 1.4, Thm. 2.2, Prop. 2.3, Def. 2.4, Prop. 2.5);
`third_strip_order.md` §0–§1 (Lems. 1.1–1.2, Cor. 1.3); `base_monotonicity.md` §0, §2.1;
`inverse_structure.md` §0; `super_root_path.md` §0.*

### 7.1 The base map and its fixed-point data

**Third-strip (base) map.** The partial application
$$f_{q,a}(y):=M_q(a,y)=\Phi_q^{-1}\bigl(y\,\Phi_q(a)\bigr),\qquad f_{q,a}(1)=a .$$
Written $f_a$ or simply $f$ where $q,a$ are fixed. By `third_strip.md` Lem. 1.1,
$\operatorname{sign}f_{q,a}'=\operatorname{sign}\Phi_q(a)$: strictly **increasing** if $a>e_q$,
strictly **decreasing** if $a<e_q$, constant $\equiv e_q$ if $a=e_q$; for $a>e_q$ it is also
strictly **convex**, with $f_{q,a}(X)=(e_q,\infty)$ and exact inverse
$$f_{q,a}^{-1}(z)=\Phi_q(z)/\Phi_q(a)\qquad(z>e_q).$$

**Third-strip continuation (R3)** (`third_strip.md` §0; `third_strip_order.md` §0). A function
$T$ on an interval $I\subseteq\mathbb R$ with $I+1\subseteq I$ and $0\in I$, values in $X$, with
$$T(h+1)=f_{q,a}\bigl(T(h)\bigr)\ (h\in I),\qquad T(0)=1, \tag{R3}$$
hence $T(1)=a$ and $T(n)=f_{q,a}^{\circ n}(1)$. `third_strip_order.md` additionally assumes
$T(I)\subseteq J\setminus\{L\}$ throughout.

**Fixed-point data** (`third_strip.md` §0, from `bifurcation.tex`):
$$C_q(a)=\alpha_q(a-1)+\ln a,\qquad L=L(q,a)=e^{-W(-C_q(a))}\ \text{(principal fixed point)},
\qquad \lambda=f_{q,a}'(L)\ \text{(multiplier)},$$
with $\lambda=\Phi_q(a)/\Phi_q'(L)=\Phi_q(L)/(L\Phi_q'(L))$; $J$ = the **immediate basin** of
$L$; $a_\pm(q)$ = the bifurcation curves ($\lambda=\pm1$), $a_-(q)<e_q<1<a_+(q)$. $a_+$ is the
unique solution of $\alpha_q(a_+-1)+\ln a_+=1/e$, with
$a_+(q)=1+\frac{q}{e(1-q)}+O(q^2)$ as $q\to0^+$ (`third_strip.md` Prop. 5.1). $\lambda=1-q$ at
$a=1$, so the diagonal $a=1$ sweeps all of $\lambda\in(0,1)$ as $q$ runs over $(0,1)$.

> **$\lambda$ here is the Koenigs multiplier**, unrelated to the clock speeds $\lambda,\mu$ of
> `no_go.md` §2 (flagged in `third_strip.md` §0 and `paper/NOTATION.md`).

**The regime map** (`third_strip.md` Cor. 1.4), with $a_-(q)<e_q<1<a_+(q)$:

| regime | range of $a$ | $\lambda$ | behaviour of $f_{q,a}$ near $L$ | scope |
|---|---|---|---|---|
| **(A)** | $e_q<a<a_+(q)$ | $0<\lambda<1$ | attracting, orientation preserving | the regime treated throughout |
| degenerate | $a=e_q$ | $\lambda=0$ | $f\equiv e_q$ | Prop. 1.2 only |
| **(B)** | $a_-(q)<a<e_q$ | $-1<\lambda<0$ | attracting, orientation reversing | remark only (`third_strip.md` §7.2) |
| **(C)** | $a<a_-(q)$ | $\lambda<-1$ | repelling | out of scope |
| — | $a=a_+(q)$ | $\lambda=1$ | parabolic, $L=e$ | out of scope |
| — | $a>a_+(q)$ | — | no real fixed point (Kneser regime) | out of scope |

"**The window**" / "**regime (A)**" always means $e_q<a<a_+(q)$ (usually with $a\ne1$).

### 7.2 The Koenigs coordinate and $T_q$

**Koenigs function $\psi$** (`third_strip.md` Thm. 2.2, classical; Prop. 2.3 for the real
statement). For $0<|\lambda|<1$ the **unique** $\psi$ holomorphic near $L$ with
$$\psi(L)=0,\qquad \psi'(L)=1,\qquad \psi\circ f=\lambda\,\psi, \tag{S}$$
namely $\psi=\lim_n\lambda^{-n}(f^{\circ n}-L)$. On $J$ it is real-analytic, strictly increasing,
and a bijection $J\to\psi(J)$. **Normalisation $\psi'(L)=1$ is what pins $\psi$ down**; the
letter $\psi$ means the Koenigs function everywhere in the third-strip files (never digamma
there).

**Definition 2.4 (`third_strip.md`) — the regular third strip.** For $e_q<a<a_+(q)$,
$$\boxed{\ T_q(a,h):=\psi^{-1}\bigl(\lambda^{h}\psi(1)\bigr)\ }$$
wherever $\lambda^h\psi(1)\in\psi(J)$; $\lambda^h=e^{h\ln\lambda}$ is unambiguous because
$\lambda>0$ in regime (A). It satisfies $T_q(a,0)=1$, $T_q(a,1)=a$,
$T_q(a,h+1)=f_a(T_q(a,h))$, and sits at rank $3+q$: $a[3{+}q]h:=T_q(a,h)$. Note $1$ lies in the
*immediate* basin, so **no orbit correction** is needed in the definition.

**The exact $h$-domain** (`third_strip.md` Prop. 2.5), for $a\ne1$:

1. $h\ge0$ always; $T_q(a,h)\to L$ as $h\to+\infty$.
2. $\lim_{y\to0^+}\psi(y)=\lambda^{-1}\psi(e_q)\in(-\infty,0)$ — a **finite** limit.
3. $e_q<a<1$: $\psi(1)>0$ and $T_q(a,\cdot)$ is defined on **all of $\mathbb R$**, with
   $T_q(a,h)\to+\infty$ as $h\to-\infty$.
4. $1<a<a_+(q)$: $\psi(1)<0$ and the domain is exactly $(h_{\min},\infty)$ with
   $$h_{\min}=h_e-1,\qquad h_e:=\frac{\ln\bigl(\psi(e_q)/\psi(1)\bigr)}{\ln\lambda}<0,$$
   $h_e$ the unique height with $T_q(a,h_e)=e_q$; as $h\downarrow h_{\min}$, $T_q(a,h)\downarrow0$.

At $q=1$, $T_1(a,h)$ is regular tetration and $T_1(a,n)={}^na$ (`super_root_path.md` §0).

### 7.3 The defect and the natural coordinates

*Source: `third_strip_order.md` §0–§1.*

$$\ell:=\ln\lambda<0,\qquad \sigma:=\operatorname{sign}\psi(1)=\operatorname{sign}(1-L)\in\{\pm1\},
\qquad \boxed{\ \eta:=\frac{\psi}{\psi'}\ }\ \text{on }J,$$
with $\eta(L)=0$, $\eta>0$ on $J\cap(L,\infty)$, $\eta<0$ on $J\cap(0,L)$, $\eta$ real-analytic.

**The Koenigs coordinate** is $u(h):=\ln|\psi(T(h))|$. **The periodic defect**
(`third_strip_order.md` Lem. 1.1, an additive restatement of `third_strip.md` Thm. 3.1(1)): for a
continuation $T$ with values in $J\setminus\{L\}$ there is a unique $1$-periodic
$p:\mathbb R\to\mathbb R$ with $p(0)=0$ and
$$\psi\bigl(T(h)\bigr)=\lambda^he^{p(h)}\psi(1),\qquad\text{i.e.}\qquad
u(h)=\ell h+\ln|\psi(1)|+p(h),$$
and $\operatorname{sign}\psi(T(h))\equiv\sigma$. Conversely every such $p$ gives
$T_{[p]}(h):=\psi^{-1}(\lambda^he^{p(h)}\psi(1))$, with $T_{[0]}=T_q(a,\cdot)$. **So the letter
$p$ is the $1$-periodic defect at rank 3 exactly as it is the wobble at rank 2** (§5), and in the
Koenigs coordinate the third-strip ambiguity is precisely a $1$-periodic *additive* wobble.
`inverse_structure.md` §0 refers to the log-periodic $\eta'$ of `third_strip_order.md` §0–§3.

**The two natural coordinates** (`third_strip_order.md` §0, Lem. 1.2, Cor. 1.3):
(i) $h\mapsto T(h)$ — "raw"; (ii) $h\mapsto\Phi_q(T(h))$ — the transcription of the
$\Phi_q$-convexity axiom. They **differ by a unit shift**: $\Phi_q(T(h))=\Phi_q(a)\,T(h-1)$, so
$(\Phi_q\circ T)^{(k)}(h)=\Phi_q(a)T^{(k)}(h-1)$ and every *shift-invariant* question has the
same answer in both. At rank 2 the generator coordinate $\Phi$ is the **linearizing** coordinate;
at rank 3 it is the **height-shifted raw** coordinate, and the linearizing coordinate is
$\ln|\psi|$ instead. (Shift-invariance is needed: an axiom pinned to a *named* interval does
move.)

### 7.4 The translation coordinates (base-monotonicity)

*Source: `base_monotonicity.md` §0, Defs. 2.1, Prop. 2.2, Lem. 2.3.*

$$V_a:=\ln\lambda\cdot\frac{\psi}{\psi'}\ \ (\text{the \emph{generator} of the strip; }
\text{`super\_root\_path.md` Prop. 2.6}),\qquad D:=\partial_aV_a,$$
$$\mathcal O_+:=\{T_q(a,h):h\ge0\}\ \ (\text{the \textbf{forward orbit}}),$$
the closed interval with endpoints $1$ and $L$, contained in $(e_q,e)$: for $a>1$,
$\mathcal O_+=[1,L]$ with $V_a>0$ on $[1,L)$; for $e_q<a<1$, $\mathcal O_+=[L,1]$ with $V_a<0$ on
$(L,1]$. At $q=1$ only the first half exists.

**Definition 2.1 (the coordinates).** For $y>e_q$ put $u:=\Phi_q(y)>0$ and $s:=\ln u$; for
$a>e_q$ put
$$\tau:=\ln\Phi_q(a),\qquad Q:=\ln\circ\,\Phi_q^{-1}\circ\exp .$$
Both $\tau$ and $s$ are strictly increasing real-analytic bijections $(e_q,\infty)\to\mathbb R$,
each independent of the other variable. In the coordinate $s$ the family becomes a **pure
translation family** (`base_monotonicity.md` Prop. 2.2):
$$\boxed{\ H_\tau(s)=Q(s)+\tau\ },\qquad \partial_\tau H_\tau\equiv1,\qquad
\partial_\tau H_\tau'\equiv0,$$
with $Q$ **independent of $a$**. The initial point is $\tau$-independent:
$s_0:=\ln\Phi_q(1)=\ln(1-q)$ for $q<1$ (and $s_0=-\infty$ at $q=1$). The fixed point is
$s^*=\ln\Phi_q(L)$ with $Q'(s^*)=\lambda$. At $q=1$, $Q=\exp$ exactly, so the classical family is
$H_\tau(s)=e^s+\tau$ with $\tau=\ln\ln a\in(-\infty,-1)$.

---

### 7.5 Window and strip coordinates (added 2026-08-27; source `higher_strip_locus.md` §0, §C.1)

$\mathcal W:=\{(q,a):q\in(0,1],\ e_q<a<a_+(q)\}$ (regime (A) as a plane set; calligraphic
$\mathcal W$ ≠ Lambert $W$); $\mathcal I_q:=(e_q,a_+(q))$; $Q(a):=\{q:(q,a)\in\mathcal W\}$ — at fixed
$a\ne1$ this interval reaches at most one classical endpoint (`higher_strip_locus.md` Thm. A.1);
$\mathcal W_k$ = the admissible window of strip $k$ ($\mathcal W_1=\mathcal W_2=X^2$,
$\mathcal W_3=\mathcal W$, $\mathcal W_4=\{q\in(0,1],\,1<a<a_+(q)\}$). On $\mathcal W$:
$\Upsilon(z):=V_a(z)/z=\ln\lambda\cdot\eta(z)/z$ (strictly decreasing on $(0,L)$ for $1<a<a_+(q)$,
`higher_strip_locus.md` Lem. A.4 = corollary of `third_strip_order.md` Thm. 3.1), $\Omega:=\ln|\Upsilon|$,
$\kappa(w):=\Phi_q(w)/(w\Phi_q'(w))$ (so $\Upsilon\circ f=\kappa(f)\Upsilon$ and $\kappa(L)=\lambda$), and
$\mathsf A_q(y):=\int_1^y dt/V_q(t)=\alpha(y)-\alpha(1)$ the Abel function of `third_strip.md` §2.4
normalised at $1$. The fourth strip (rank $4+q$, `tetration_derivatives.md` Part C) is
$T^{(4)}_q(a,y)=\psi_5^{-1}(\lambda_5^y\psi_5(1))$, the Koenigs iterate of the height map
$g_a=T_q(a,\cdot)$ at its attracting fixed point $p_1$; it is a strictly increasing bijection
$\mathbb R\to(p_0,p_1)$ and is **not** concave (`pentation_concavity.md` Thm. 2.1).

## 8. Rank velocity, the rank inverse, and inverse structure

### 8.1 The rank inverse

*Source: `rank_velocity.md` §6 (Def. 6.1).*

$$\rho_i(a,b,n):=\text{the rank }r\text{ in strip }i\text{ with }a[r]b=n
\qquad(i=1:\ r\in[1,2];\ \ i=2:\ r\in[2,3]),$$
with $I_1(a,b)$ the closed interval with endpoints $a+b$ and $ab$, and $I_2(a,b)$ the one with
endpoints $ab$ and $a^b$. Its natural domain is
$\Omega_i=\{(a,b,n):(a,b)\notin\mathcal L_i,\ n\in\operatorname{int}I_i(a,b)\}$, and one writes
$q=\rho_i-i$. *(Do not confuse with $\rho_r(n)$, the **self-root** of `self_root.md` Def. 0.3 —
§8.3.)*

### 8.2 Inverses and negative ranks

*Source: `inverse_structure.md` §0–§2, §5.1, §5.6.*

$$\iota_q(b):=\Phi_q^{-1}(-\Phi_q b)=\frac{W\bigl(\alpha b^{-1}e^{-\alpha b}\bigr)}\alpha
\qquad(\text{the }A_q\text{-inverse; }\iota_1(b)=1/b),$$
$$S_q(a,b):=A_q\bigl(a,\iota_q(b)\bigr)=\Phi_q^{-1}\bigl(\Phi_q a-\Phi_q b\bigr)
=\frac{W\bigl(\alpha\tfrac ab e^{\alpha(a-b)}\bigr)}\alpha
\qquad(\textbf{deformed subtraction};\ a[-(1{+}q)]b:=S_q(a,b)),$$
a real-analytic map $X\times X\to X$ (`inverse_structure.md` Def. 1.3). **Warning:** $S_q$ means
something else entirely in `self_root.md` (§8.3, §12).

Negative-rank slots of the second strip (`inverse_structure.md` §2.2, §5.1):
$$a\oslash_{\!L}b:=M_q(a,1/b),\qquad a\oslash_{\!R}b:=\Phi_q(a)/\Phi_q(b),$$
both at rank $-(2+q)$; $\oslash_R$ is elementary. Also $\iota_q(b)=M_q(b,-1)=b[2{+}q](-1)$.

**Transcendence classes** (`inverse_structure.md` §5, §5.6; `third_superroot_transcendence.md`
Def. 0.3, Def. 3.1):

* $\mathcal E$ — the **elementary** functions in Liouville's sense: rational operations, $\exp$,
  $\log$, algebraic elements, and composition. Differential-algebraically
  (`third_superroot_transcendence.md` Def. 0.3): the union of all differential field extensions
  of $\mathbb C(x)$ built by finitely many algebraic / exponential ($\theta'/\theta=g'$) /
  logarithmic ($\theta'=g'/g$) steps, closed under composition.
* $\mathcal L$ — **Liouvillian**: the same steps but with $\theta'=g$ in place of
  $\theta=\log g$ (arbitrary integrals); $\mathcal E\subseteq\mathcal L$, Rosenlicht's notion.
* $\mathcal E(W)$ — informally, the closure of $\mathcal E$ under composition with the Lambert
  function $W$ (`inverse_structure.md` §5). **Precisely**
  (`third_superroot_transcendence.md` Def. 3.1): the class of germs lying in some
  **$W$-elementary tower** $G=F(\theta_1,\dots,\theta_m)$ over $F=\mathbb C(x)$, where each step
  is (a) algebraic, (b) exponential, (c) logarithmic, or **(d) a $W$-step** — there is
  $g\in F_{i-1}^\times$ with $\theta_i\notin\{0,-1\}$ and
  $$\boxed{\ \theta_i'=\frac{\theta_i\,g'}{g\,(1+\theta_i)}\ }\qquad\text{equivalently}\qquad
  g(1+\theta_i)\theta_i'=\theta_i g' .$$
  The **$W$-depth** of an element is the least number of $W$-steps in such a tower containing it.
  A $W$-step really adjoins $W(g)$ and supplies its own exponential: $e^\theta=g/\theta\in
  F(\theta)$ (Prop. 3.2 there). Constants: all differential fields have characteristic $0$ and
  constant field $\mathbb C$; $\overline F$ means algebraic closure **inside** the ambient field
  $\mathcal M$ of germs.
* $\mathcal K_r$ — `inverse_structure.md` §5.6. $\mathcal K^{(n)}_r$ is the smallest class of
  partial functions $U\subseteq\mathbb R^n\to\mathbb R$ containing the $n$-variable elementary
  functions $\mathcal E^{(n)}$ and closed under (i) composition and (ii): if
  $a,b\in\mathcal K^{(n)}_r$ and $s\in\mathcal E^{(n)}$ with $s(U)\subseteq[1,r]$, then
  $x\mapsto a(x)[s(x)]b(x)$ belongs, **on the subdomain where the slot conditions of §2 hold** —
  $a(x)>0$ *and* $b(x)>0$ where $s(x)\in[1,2]$; $a(x)>0$ with $b(x)\in\mathbb R$ unrestricted
  where $s(x)\in(2,3]$. Then $\mathcal K_r:=\bigcup_n\mathcal K^{(n)}_r$. No excision of $[0,1)$
  is needed, since $[1,r]\cap[0,1)=\varnothing$.

### 8.3 Self-roots

*Source: `self_root.md` §0 (Def. 0.3), §2 (Defs. 2.1, Prop. 2.2).*

**Self-root.** $\rho_r(n)$ is a positive solution $a$ of $a[r]a=n$. Classically
$\rho_1(n)=n/2$, $\rho_2(n)=\sqrt n$, $\rho_3(n)=e^{W(\ln n)}=\ln n/W(\ln n)$. The structural
asymmetry organising the file: $A_q(a,a)=\Phi_q^{-1}(2\Phi_q a)=M_q(a,2)$ — on strip 1 the
diagonal is a special value of the *second* argument, whereas $M_q(a,a)=\Phi_q^{-1}(a\Phi_q a)$
has $a$ in both slots.

**The second-strip generating function** (`self_root.md` Def. 2.1) — *a different $S_q$*:
$$S_q(a):=a\,\Phi_q(a)=(1-q)a^2+q\,a\ln a\quad\text{on }(0,\infty),\qquad
a[2{+}q]a=\Phi_q^{-1}\bigl(S_q(a)\bigr),$$
so $a[2{+}q]a=n\iff S_q(a)=\Phi_q(n)$. It is real-analytic and strictly convex, with a unique
critical point (a strict global minimum) at
$$a_q^\ast=\frac{W(2\alpha/e)}{2\alpha}\in\bigl(0,\tfrac1e\bigr),\qquad
\ln a_q^\ast=-1-2\alpha a_q^\ast,\qquad a_q^\ast<e_q,$$
with minimum value $m_q:=S_q(a_q^\ast)=-(a_q^\ast)^2\Phi_q'(a_q^\ast)<0$. The **principal**
branch is $a\ge a_q^\ast$, and the domain of the principal self-root is
$[n_q^{\min},\infty)$ with $n_q^{\min}=\Phi_q^{-1}(S_q(a_q^\ast))>0$.

---

## 9. Super-root objects

*Source: `super_root_path.md` §0 (Def. 0.1, Rem. 0.2), §1 (Defs. 1.1, Thms. 1.2–1.3), §5;
`third_superroot_transcendence.md` Defs. 0.1–0.2; `inverse_structure.md` §5.3.*

**The nesting** (`super_root_path.md` Def. 1.1 = `third_superroot_transcendence.md` Def. 0.1):
$$N_0(t):=t,\qquad N_n(t):=t\,e^{N_{n-1}(t)}\ (n\ge1),$$
so $N_1(t)=te^t$, $N_2(t)=te^{te^t}$: **$N_n$ carries $n$ exponentials**. On $t>0$ each $N_n$ is
a strictly increasing bijection $(0,\infty)\to(0,\infty)$, so
$$W_n:=N_n^{-1}\quad\text{on }(0,\infty),\qquad W_0=\mathrm{id},\qquad W_1=W\ \text{(Lambert)} .$$
**Def. 1.1 restricts to $t>0$** — for finite $h\ge2$ the log-coordinate identity below is a
statement about $y>1$, and must not be imported to $y<1$ (use the $\Phi_q$ form instead).

**Exponential coordinates** (`third_superroot_transcendence.md` Def. 0.2): for a germ $y$,
$E_1:=e^y$ and $E_i:=e^{yE_{i-1}}$ ($i\ge2$), so $E_i=e^{N_{i-1}(y)}$ and $N_i(y)=yE_i$.

**The super-root path** (`super_root_path.md` Def. 0.1). For $h>0$ and $y$ in the range of
$a\mapsto T_q(a,h)$,
$$\boxed{\ \mathrm{sroot}^{(q)}_h(y):=\text{the base }a\in\bigl(e_q,a_+(q)\bigr)\text{ with }T_q(a,h)=y\ }$$
and $\mathrm{sroot}^{(q)}_\infty(y):=$ the base $a$ with $L(q,a)=y$. We write
$\mathrm{sroot}_h:=\mathrm{sroot}^{(1)}_h$; at $q=1$ and integer $h$ this is the classical $h$-th
super-root ($a\uparrow\uparrow h=y$), and
$\mathrm{sroot}_h=\exp\circ\,W_{h-1}\circ\ln$ (`super_root_path.md` Thm. 1.2), equivalently
$\mathrm{sroot}_{n+1}=\exp\circ W_n\circ\ln$.

**Why $h>0$** (`super_root_path.md` Rem. 0.2): $T_q(a,0)=1$ for every $a$, so the fiber over
$y=1$ is the whole window and every other fiber is empty; and for $h<0$ the map
$a\mapsto T_q(a,h)$ is *decreasing*, not increasing.

**At $h=\infty$** (`super_root_path.md` Thm. 1.3): $W_\infty(T)=Te^{-T}$ and
$\mathrm{sroot}_\infty(y)=y^{1/y}$; $N_\infty(t)=-W(-t)$ on the **principal** branch (the tower's
limit is the root with $T\le1$; the other root, via $W_{-1}$, is the repelling fixed point).

**The grading $\ell$** (`super_root_path.md` §5): the transcendence level assigned to each rung
of the ladder ($\ell=0$ for $\mathcal E$, higher for $\mathcal E(W)$ and beyond); the file's
headline is that $h\mapsto\ell(h)$ is **non-monotone**, dropping at $h=\infty$ because the
*forward* map $N_\infty$ is the transcendental one and its inverse is elementary.
`third_superroot_transcendence.md` §4.3 revises the $\ell$-table.

**Chains and the differential-order invariant** (`third_superroot_transcendence.md` §1):
$\mathfrak C_n$ denotes the class of Ritt chains of length $\le n$ (§1.1), and the chain
invariant used is the **autonomous differential order** (§1.4). $\mathcal E(W)$ appears there in
its tower form (§8.2 above).

---

## 10. Reading C and entire solutions

*Source: `reading_c_part1.md` §0; `reading_c.md` standing setup; `reading_c_round2.md` notation
paragraph; `characterization_entire.md` §1; `characterization_entire_round2.md` §1.*

**Disc form.** $\mathbb D=\{|z|<1\}$, $\zeta(z)=\dfrac{1+z^2}2$, and
$$\textbf{(E)}\qquad D(z)+D(-z)=D\bigl(\zeta(z)\bigr),\qquad
D:\mathbb D\to\mathbb C\ \text{holomorphic, real on }(-1,1).$$
By `characterization.md` Prop. 1, (E) is the disc form of (F1) under $z=1-\frac2a$,
$a=\frac2{1-z}$, i.e. $D(z)=\Phi(2/(1-z))$; this Möbius map carries $\mathbb D$ onto
$H=\{\operatorname{Re}a>1\}$, $(-1,1)$ onto $(1,\infty)$, $-1\mapsto1$, $1\mapsto\infty$,
$z\in(-\infty,-1)\leftrightarrow a\in(0,1)$, $z\in(1,\infty)\leftrightarrow a\in(-\infty,0)$, and
conjugates $z\mapsto-z$ to $a\mapsto\frac a{a-1}$ and $\zeta$ to $a\mapsto\frac{a^2}{a-1}$.
$z=1$ is a **parabolic** fixed point of $\zeta$ ($\zeta(z)-z=\frac{(1-z)^2}2$, $\zeta'(1)=1$).

**The span members and the cocycle.** $D_1=\dfrac2{1-z}$, $D_2=\ln\dfrac2{1-z}$;
$G:=D\circ\zeta-D$ (so $G=D(-\,\cdot\,)$ by (E)); $H:=\widehat D(-\,\cdot\,)$. These symbols
agree across `reading_c.md`, `reading_c_part1.md` and `reading_c_numerics.md`.

**(RC), the Reading C hypothesis** (`reading_c_part1.md` §0). There is a domain
$\Omega\subseteq\mathbb C$ with $\mathbb D\cup(-\infty,-1]\subset\Omega$ and a holomorphic
$\widehat D:\Omega\to\mathbb C$ with $\widehat D|_{\mathbb D}=D$. Equivalently:
$\Phi(a)=D(1-\tfrac2a)$ is real-analytic on **all** of $(0,\infty)$, not merely on $(1,\infty)$.
*Normalisation:* one may and does take $\Omega$ conjugation-symmetric and $\widehat D$ real on
$\Omega\cap\mathbb R$.

**Parabolic coordinates and the Fatou coordinate — a deliberate cross-file split**
(`reading_c_part1.md` §0 notation note):

| file | parabolic coordinate | Fatou coordinate |
|---|---|---|
| `reading_c.md`, `reading_c_numerics.md`, `reading_c_round2.md` | $u=1-z$ | $\alpha$, with $\alpha\circ f=\alpha+1$, $\alpha(u)=\frac2u+\ln u+h(u)$, extended to $\mathbb D$ and **even** |
| `reading_c_part1.md` | $\eta=1-z$ (Rem. 2.2) | none used ($\alpha,\beta$ are interval endpoints in $(1,\infty)$, Lemma 2 only) |
| paper 1 | $u=1-z$ | $\vartheta$ (macro `\fatou`), never $\alpha$ (which is $\alq$) and never $\varphi$ (Naudts) |

`reading_c_round2.md` further fixes $f(u)=u-\frac{u^2}2$ exactly, $\omega=2/u$,
$F(\omega)=\frac{\omega^2}{\omega-1}=\omega+1+\frac1{\omega-1}$ exactly, and
$$R:=D-g_0D_1-(2g_1-g_0)D_2,\quad g_0=D(-1),\ g_1=D'(-1),\qquad
\mathcal D_R(u):=R(1-u),\quad \mathcal B_R(u):=R(-1+u).$$
The $1$-periodic defect attached to the Fatou coordinate is $\Lambda$ in paper 1, and the
standing hypothesis of paper 1 §5 is written **(H)**, not $(\Lambda)$ (`paper/NOTATION.md`).

**Entire solutions.** `characterization_entire.md` §1: $p_n(x)=a^n+b^n$ where $a,b$ are the roots
of $z^2-xz+x$ (so $a+b=ab=x$ — exactly the degeneracy locus), $q_n:=p_n-x^n$, and for entire
$\Phi(x)=\sum_nc_nx^n$ the family (F1) is equivalent to the single identity $\sum_nc_nq_n=0$,
i.e.
$$\boxed{\ c_0=0;\qquad (E_k)\ \ \sum_{m=1}^{k}(-1)^m(k+m)\binom km c_{k+m}=0\quad(k\ge1).\ }$$
`characterization_entire_round2.md` §1 writes the same system in **descent** form
$c_n=\sum_{m=2}^{n-1}\kappa_{n,m}c_{n-1+m}$ with
$\kappa_{n,m}=\frac{(-1)^m(n-1+m)\binom{n-1}m}{(n-1)n}$, normalises $a_n:=n!\,c_n$, defines the
shift-invariant limit operator $(T_\infty a)_n=\sum_{m\ge2}\frac{(-1)^m}{m!}a_{n-1+m}$, the
**descent symbol**
$$\lambda(s)=\sum_{m\ge2}\frac{(-1)^ms^{m-1}}{m!}=\frac{e^{-s}-1+s}{s},$$
whose $\lambda(s)=1$ locus is $2\pi i\mathbb Z\setminus\{0\}$ (nearest at distance $2\pi$), the
descent kernel $K^{(M)}_{j,n}$ with $\Lambda_j(M,t)=\sum_n|K^{(M)}_{j,n}|t^n/n!$, and the
**majorant threshold** $\tau^\ast=1.25643120862617\ldots$ (the exact ceiling of the
majorant-descent method class, §1.2). *(Note: $\lambda$ here is the descent symbol — a third
meaning of the letter; see §12.)*

---

## 11. Notation translation table

Theorem files ↔ paper 1 (`paper/NOTATION.md`) ↔ paper 2 (`paper2/NOTATION.md`) ↔ Lean
(`lean/STATUS.md`, package `Hyperops`). "—" = not present in that artefact. Paper 2 inherits
every paper-1 macro.

| object | theorem files | paper 1 | paper 2 | Lean |
|---|---|---|---|---|
| generator | $\Phi_q(x)=(1-q)x+q\ln x$ | `\Phiq` | `\Phiq` | `Hyperops.Φ` |
| $\Phi_q^{-1}$ | $\frac1\alpha W(\alpha e^{s/q})$ | same | same | `Hyperops.Φ_inv` |
| deformation parameter | $\alpha=(1-q)/q$ (also $\alpha_q$) | `\alq` | `\alq` | `α` (local) |
| its reciprocal | $\kappa=q/(1-q)$ | — | `\kappa` (defined **once**, in `sec:prelim`) | — |
| Lambert $W$ (principal) | $W$ | `\W` | `\W` | `Hyperops.lambertW` (only $W_0$ on $[0,\infty)$; $W_{-1}$ **not** constructed) |
| $y\mapsto ye^y$ | — | — | — | `Hyperops.wexp` |
| omega constant $W(1)$ | — | `\Om` | `\Om` | `Hyperops.lambertW_one_pos` |
| Wright omega | — | `\wright` = $\omega$ | — | — |
| moving identity | $e_q$ | `\eq` | `\eq` | `Hyperops.e` |
| strip 1 / strip 2 | $A_q$, $M_q$ | `\Aq`, `\Mq` | `\Aq`, `\Mq` | `Hyperops.A`, `Hyperops.M` |
| strip 3 | $T_q(a,h)$ | `\Tq` | — | — (not formalized) |
| loci | $\mathcal L_1$; $\mathcal L_2^{\mathrm{full}}$ / $\mathcal L_2^{+}$ (§3.3) | `\lociA`, `\lociB` (= **full**) | inherited | predicates `L1`, `L2`; `Hyperops.Char.level_set_of_L2` |
| tangent kernels | $L_u$, $R_v$ | `\Ltan`, `\Rtan` | — | `Hyperops.L`, `Hyperops.R` |
| **triangular polynomial** | $T(x)=x(x+1)/2$ | — | **$\tau$** (macro `\Tri`; `T` reserved for the endpoint of $[T,T+1]$) | `Hyperops.T` |
| **the periodic defect / wobble** | $p(a,b)$ (rank 2), $p(h)$ (rank 3) | $p(a,b)$ | **$w$** (`p` reserved for the order of convexity) | `Hyperops.wob`, `fractWobble*` |
| **the impostor** | $\mathfrak F_\varepsilon$; $\mathfrak F_\varepsilon$ at level $k$ | — | **$\mathfrak G_\varepsilon$** (`\Gimp`), **$\mathfrak G^{[k]}_\varepsilon$** (`\Gimpk`) | `Hyperops.Fimp` |
| deformed factorial | $\mathfrak F_q$ | — | `\Fq` | `Hyperops.F` |
| hierarchy level $k$ | $\mathfrak F^{[k]}_q$ | — | `\Fhier{k}` | — |
| generator coordinate | $f=\Phi_q\circ\mathfrak F(\cdot-1)$, $f_q$, $f_k$ | — | `f`, `f_k` (unit shift stated once) | `Hyperops.fgen` |
| polynomial half | $P_k$, $\mathcal P_k$ | — | `P_k` (**$P_1=\tau$**; never `\Tri` above level 1) | — |
| log half | $L_k$, $\ell_k$, $\lambda_m$ | — | same | — |
| deformed subtraction | $S_q(a,b)$ (`inverse_structure.md`) | — | — | `Hyperops.S` |
| bifurcation curves | $a_\pm(q)$ | `\aplus`, `\aminus` | — | `Hyperops.a_plus` |
| **Fatou coordinate** (Reading C) | **$\alpha$** in `reading_c*.md` | **$\vartheta$** (`\fatou`) — never $\alpha$, never $\varphi$ | — | — |
| parabolic coordinate | $u=1-z$ (`reading_c.md`); $\eta=1-z$ (`reading_c_part1.md`) | $u=1-z$ | — | — |
| $\zeta$-map of the disc | $\zeta(z)=(1+z^2)/2$ | `\zeta` | — | — |
| $1$-periodic defect of the Fatou coordinate | (unnamed) | $\Lambda$ | — | — |
| Naudts deformation function | — | $\varphi$ | — | — |
| the $\chi$ of the (F2) transport | (inside `characterization.md` §6) | $\chi(y)=\Phi(e^y)/y$ | $\chi(x)=\ln\Gamma(x+1)-\ln x-\ln(x+1)+\ln2$ (a **different** $\chi$, `sec:prop`) | `Hyperops.Char.wfun` etc. |
| Hamel-additive solution | — | $\eta$ (§5) — never $\alpha$ | — | — |
| digamma | $\psi$ (`deformed_factorial.md` only) | — | $\psi$, $\psi'$, $\psi''$ | — |
| Koenigs function | $\psi$ (third-strip files) | $\psi$ | — | — |
| the invariant | $2[r]2=4$ | `$2\,[r]\,2 = 4$` | — | `Hyperops.two_two_four`, `A_two_two`, `M_two_two` |

Paper-1 further reserves: $\nu(t)$ for the Grönwall norm in §4 ($\rho$ there is the generator
gauge); $\eta$ in §4 for the orbit curve $t\mapsto\mathcal S_t(H_2)$; the standing hypothesis of
§5 is **(H)**, not $(\Lambda)$.

---

## 12. Reserved letters and known clashes

Every entry below is a *deliberate* collision recorded in the source files, not an error. Read the
governing file's §0 before importing a symbol.

| letter | meaning A | meaning B | further |
|---|---|---|---|
| $\mathcal L_2$ | $\mathcal L_2^{\mathrm{full}}=\{a^b=ab\}$ (most files, both papers) | $\mathcal L_2^{+}=\{a^{b-1}=b,b>1\}$ (`characterization.md` §1) | in `self_root.md` Def. 5.0 an entirely different set in $(a,n)$-coordinates. Table in §3.3 |
| $\lambda$ | Koenigs multiplier $f'(L)$ (third-strip files) | clock speed $\theta_1'(1^-)$ (`no_go.md` §1.8, §2) | descent symbol $\lambda(s)$ (`characterization_entire_round2.md` §1.1); $\lambda_m$ = the Hurwitz-zeta family (`deformed_hierarchy.md` Def. 0.5) |
| $\psi$ | Koenigs function (`third_strip.md`, `third_strip_order.md`, `base_monotonicity.md`, `inverse_structure.md`, `super_root_path.md`, paper 1) | digamma $\Gamma'/\Gamma$ (`deformed_factorial.md` §0, paper 2) | — |
| $T$ | triangular polynomial $x(x+1)/2$ (`deformed_factorial.md` §0) | third strip $T_q(a,h)$, and a generic continuation $T$ | also the endpoint of $[T,T+1]$ in axiom (C$_2^{[T]}$) — which is why paper 2 renames the polynomial $\tau$ |
| $S_q$ | deformed subtraction $\Phi_q^{-1}(\Phi_qa-\Phi_qb)$ (`inverse_structure.md` Def. 1.3, Lean `Hyperops.S`) | the self-root generating function $a\Phi_q(a)$ (`self_root.md` Def. 2.1) | — |
| $\rho$ | rank inverse $\rho_i(a,b,n)$ (`rank_velocity.md` Def. 6.1) | self-root $\rho_r(n)$ (`self_root.md` Def. 0.3) | generator gauge in paper 1 §4 |
| $p$ | the $1$-periodic wobble/defect (rank 2 and rank 3) | the **order** of $p$-convexity (`deformed_factorial.md` Def. 0.4) | paper 2 resolves by writing the defect $w$; `rank_velocity.md` also uses $p=ab$ locally |
| $\alpha$ | $(1-q)/q$ (Construction A, paper-wide) | the Fatou coordinate in `reading_c.md`, `reading_c_numerics.md`, `reading_c_round2.md` | interval endpoints in `reading_c_part1.md` Lemma 2; paper 1 forces $\vartheta$ for the Fatou coordinate |
| $\eta$ | $\psi/\psi'$ (`third_strip_order.md` §0) | parabolic coordinate $1-z$ (`reading_c_part1.md` Rem. 2.2) | Hamel-additive solution in paper 1 §5; the orbit curve in paper 1 §4 |
| $u$ | the endpoint perturbation $\ln x-x$ (`no_go.md` §2, `rank_velocity.md` §0) | the Koenigs coordinate $\ln|\psi(T(h))|$ (`third_strip_order.md` §0) | the parabolic coordinate $1-z$ (`reading_c.md`); $\ln\Phi_q(y)$'s argument in `base_monotonicity.md` Def. 2.1 |
| $L$ | the tangent kernel $L_u$ (`no_go.md` §2) | the principal fixed point $L(q,a)$ (third-strip files) | the iterated log-gamma $L_k$ (`deformed_hierarchy.md` §0.6); the Liouvillian class $\mathcal L$ |
| $\mathcal E$, $\mathcal E(W)$, $\mathcal K_r$ | one meaning each (§8.2) | — | but $\mathcal E$ also appears as an integrating kernel $E(\tau,h)$ in `super_root_path.md` Prop. 2.6 and as $E_i$ in `third_superroot_transcendence.md` Def. 0.2 |
| $t$ | generator-family parameter (`no_go.md`, `stationary_rigidity.md`) | the log coordinate $\ln a$ (`super_root_path.md` §1) | **never** the Construction-A strip parameter (`paper/NOTATION.md`) |
| $q$ | the Construction-A parameter | also $q_n=p_n-x^n$ in `characterization_entire.md` §1, and $Q_k(x,t)$ in `deformed_hierarchy.md` Thm. 0.7 | and $Q=\ln\circ\Phi_q^{-1}\circ\exp$ in `base_monotonicity.md` Def. 2.1 |

**Added 2026-08-27.** $\Lambda$ is `pencil.md`'s $q$-independent combinator in
$\Phi(c)=\Lambda(\Phi(a),\Phi(b))$; it is **not** the Abel function, which is $\alpha$ (`third_strip.md`
§2.4) / $\mathsf A_q$ (`higher_strip_locus.md`). Also $e_q=e^{-W(\alpha_q)}=W(\alpha_q)/\alpha_q$ —
§2 and `third_strip.md` write the same number two ways. $\mathcal W$ (window, §7.5) vs $W$ (Lambert).
