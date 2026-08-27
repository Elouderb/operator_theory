# The locus story one rank up: the third-strip stationary set, and the fourth-strip locus $\mathcal L_4$

*Definitions, notation and provenance labels are those of `theorems/DEFINITIONS.md`
(§2 Construction A; §7 the third strip: $f_{q,a}$, $L$, $\lambda$, $\psi$, $T_q$, the defect
$\eta=\psi/\psi'$, $V_a=\ln\lambda\cdot\eta$, regime (A); §3 for $\mathcal L_1,\mathcal L_2$
**only** — $\mathcal L_3$ is defined in `rank_velocity.md` §5.5, not in `DEFINITIONS.md`, and
$\mathcal L_4$ is new here). Read `DEFINITIONS.md` first; §0 below fixes the objects this file
needs that live nowhere central yet, and §C hands the lead a paste-ready block for
`DEFINITIONS.md` (this file does not edit it).*

**Referee round 1 (2026-08-27).** `theorems/higher_strip_locus_REFEREE.md`, verdict *ACCEPT WITH
REVISIONS*, no false theorem, every numeric reproduced. All of R1–R12 are addressed; see §C.2
"Referee round 1 — changes".

**Card.** `dd1180f1`. **Tests.** `tests/test_higher_strip_locus.py` (groups 1–7), reusing the
harnesses of `tests/test_third_strip.py` (Koenigs), `tests/test_rank_velocity.py` (groups 6/7/9)
and `tests/test_tetration_derivatives.py` (`strip`, `fixed_points`, `fourth_strip`, $\psi_5$).

**Status summary.**

| statement | domain | label |
|---|---|---|
| A.1 window geometry: at fixed $a\ne1$ the admissible $q$-interval reaches **at most one** classical endpoint | all of regime (A) | **[PROVED]** |
| A.1′ $T_q(a,h)\to a^h$ as $q\to0^+$ ($0<a<1$) | — | **[PARTIAL]**, quoted from `third_strip.md` Prop. 5.3 |
| A.2 the $q=0$ data: $\psi_0=\mathrm{id}$, $T_0(a,h)=a^h$ | $q=0$ (an *extension*, $0\notin\mathcal W$) | **[PROVED]**, `third_strip.md` Prop. 5.2 |
| A.3 the base-locus lemma of `pencil.md` **fails** without linearity in the parameter | — | **[PROVED]** (explicit Koenigs counterexample) |
| A.4 $\Upsilon_{q,a}(z):=V_{q,a}(z)/z$ is strictly decreasing on $(0,L)$ | $1<a<a_+(q)$, $q\in(0,1]$ | **[PROVED]** — a corollary of `third_strip_order.md` Thm. 3.1 |
| A.4b the cocycle $\Upsilon\circ f=\kappa(f)\,\Upsilon$, $\kappa=\Phi_q/(w\Phi_q')$, $\kappa'>0$ on $(0,e^2)$ | regime (A), $q\in(0,1]$ | **[PROVED]**, new |
| A.6 $\operatorname{sign}\bigl(T_q(a,h)-a^h\bigr)$ = the §5.5 pattern, **every** $h$ in the domain | $1<a<a_+(q)$, $q\in(0,1]$ | **[PROVED]** |
| A.6′ same | $e_q<a<1$ | **[NUMERICAL]** |
| A.5′ the lower-window hump bound: $\eta(z)/z$ crosses $\ln a/\ln\lambda$ once on $(L,\infty)$ | $e_q<a<1$ | **[OPEN]** (would give A.6′) |
| A.7 $\mathcal L_3\cap$ regime (A) $=\{h=0\}\cup\{h=1\}\cup\{a=1\}$ | regime (A); $h\in\mathbb R$ for $a>1$, $h\in\mathbb Z$ for $a<1$ | **[PROVED]** |
| A.8 $\operatorname{sign}\partial_qT_q(a,n)=\operatorname{sign}(T_q(a,n)-a^n)$ | all of regime (A), $q\in(0,1)$, $n\in\mathbb N_0$ | **[PROVED]** |
| A.9 the $D$-representation $\partial_qT=V_q(y)\int_1^y\partial_qV_q/V_q^2$ | regime (A) | **[PROVED]** |
| A.9′ same sign law at real $h$, **given** (A.10) | $1<a<a_+(q)$ | **[PROVED]** (conditional); unconditionally **[NUMERICAL]** |
| A.10 $\partial_q\Upsilon_q$ has a single sign change $+\to-$ on $(0,L)$ | $1<a<a_+(q)$ | **[OPEN]** |
| A.11(1) stationary set $=\mathcal L_3\cap(\mathcal I_q\times\mathbb N_0)$ | regime (A) $\times\mathbb N_0$, $q\in(0,1)$ | **[PROVED]** |
| A.11(2) same at real $h$, right-hand side $\mathcal L_3\cap\{1<a<a_+(q)\}$ | upper window only | **[PROVED]** given (A.10); else **[NUMERICAL]** |
| B.1–B.4 the fourth strip, $\mathcal L_4$, the $k=4$ sign law | $1<a<a_+(q)$ | **[NUMERICAL]** |
| B.5 the general conjecture | every rank | **[OPEN]** |

---

## 0. Objects this file needs that are not yet central

*None of these edits `DEFINITIONS.md`; §C.1 supplies the paste-ready block for the lead.*

**The window.** $\ \mathcal W:=\{(q,a):q\in(0,1],\ e_q<a<a_+(q)\}$ — regime (A) of
`DEFINITIONS.md` §7.1, viewed as a subset of the $(q,a)$ plane. For fixed $q$ write
$\mathcal I_q:=(e_q,a_+(q))$ for the admissible base interval, and for fixed $a$ write
$Q(a):=\{q:(q,a)\in\mathcal W\}$. *(Glyph note: the calligraphic $\mathcal W$ is the window; the
upright $W$ one line away in $e_q=e^{-W(\alpha_q)}$ is the Lambert function. Also
$e^{-W(\alpha)}=W(\alpha)/\alpha$ since $We^W=\alpha$, so `DEFINITIONS.md` §2 and
`third_strip.md` write the same number two ways.)*

**The strip windows in general.** $\mathcal W_1=\mathcal W_2=X^2$ (strips 1 and 2 are defined on
all of $X^2$); $\mathcal W_3=\mathcal W$; $\mathcal W_4=\{(q,a):q\in(0,1],\ 1<a<a_+(q)\}$
(`tetration_derivatives.md` Part C's standing hypothesis). $\mathcal W_k$ for $k\ge5$ is not
constructed; Conjecture B.6 quantifies over whatever window the rank-$k$ strip is built on.

**The loci.** $\mathcal L_1,\mathcal L_2$ are `DEFINITIONS.md` §3.2. Beyond that,
$$\mathcal L_3:=\{(a,h):a[3]h=a[4]h\}=\{a^h=a\!\uparrow\!\uparrow\!h\}\quad
(\text{`rank\_velocity.md` §5.5}),\qquad
\boxed{\ \mathcal L_4:=\{(a,y):a[4]y=a[5]y\}\ }\ \text{(new, §B.0)},$$
with $a\!\uparrow\!\uparrow\!\cdot$ = **regular** tetration $=T_1(a,\cdot)$ and $a[5]\cdot$ =
regular pentation $=T^{(4)}_1(a,\cdot)$. Real heights need $1<a\le e^{1/e}$; for $0<a<1$ only
integer heights exist (the regular iteration of $a^x$ has multiplier $<0$ there, regime (B)), so
$\mathcal L_3$ on $\{a<1\}$ always means its integer-height slice. Generally
$\mathcal L_k:=\{a[k]b=a[k{+}1]b\}$.

**New symbols introduced here** (all for $(q,a)\in\mathcal W$):
$$\Upsilon(z):=\frac{V_{q,a}(z)}{z}=\frac{\ln\lambda\cdot\eta(z)}{z},\qquad
\Omega:=\ln|\Upsilon|,\qquad
\kappa(w):=\frac{\Phi_q(w)}{w\,\Phi_q'(w)},\qquad
\mathsf A_q(y):=\int_1^y\frac{dt}{V_q(t)} .$$
$\mathsf A_q$ is the **Abel function** of `third_strip.md` §2.4 normalised at $1$:
$\alpha=\ln|\psi|/\ln\lambda$ satisfies $\alpha\circ f=\alpha+1$ and
$\mathsf A_q=\alpha-\alpha(1)$, so $\mathsf A_q(T_q(a,h))=h$. **The letter $\Lambda$ is *not*
used for it** — in §A.1 $\Lambda$ is `pencil.md`'s $q$-independent combinator in
$\Phi(c)=\Lambda(\Phi(a),\Phi(b))$, and that is its only use in this file.

---

## Part A — the third strip

### A.0 What "the endpoints of the third strip" actually are

`rank_velocity.md` §5.7 writes the third strip as the family $a[3{+}q]h=T_q(a,h)$ interpolating
$a[3]h=a^h$ and $a[4]h=a\!\uparrow\!\uparrow\!h$. That is correct as a statement about the
*two-parameter* family, and **misleading as a statement about a fixed base**, which is what a
base-locus argument needs. The reason is the shape of regime (A).

Recall (`DEFINITIONS.md` §7.1) that $T_q(a,\cdot)$ is defined exactly on
$$\mathcal W:=\{(q,a):q\in(0,1],\ e_q<a<a_+(q)\},$$
with $e_q=e^{-W(\alpha)}$ strictly increasing from $e_{0^+}=0$ to $e_1=1$, and $a_+(q)$ strictly
increasing from $a_+(0^+)=1$ to $a_+(1)=e^{1/e}$ (`third_strip.md` Prop. 5.1, Obs. 5.0).

**Theorem A.1 (window geometry; PROVED).** Fix $a\ne1$ and let $Q(a):=\{q:(q,a)\in\mathcal W\}$.

1. If $0<a<1$ then $Q(a)=(0,q^*(a))$, where $q^*(a)$ is the unique $q$ with $e_q=a$. The left end
   $q\to0^+$ is the one at which the classical rank-3 operation sits (Prop. A.2 and
   Remark A.1′ — the *convergence* $T_q(a,h)\to a^h$ is **not** part of this theorem). The right
   end is **not** tetration: as $q\uparrow q^*(a)$ one has
   $a\downarrow e_q$, $\lambda\to0$, and $f_{q,a}\to$ the constant map $e_q$ (the degenerate row
   of the regime table); $q=1$ is never reached.
2. If $1<a<e^{1/e}$ then $Q(a)=(q_-(a),1]$, where $q_-(a)$ is the unique $q$ with $a_+(q)=a$. The
   right end $q=1$ **is** the classical rank-4 endpoint, regular tetration. The left end is
   **not** exponentiation: as $q\downarrow q_-(a)$ one has $\lambda\uparrow1$ and $L\to e$ — the
   parabolic boundary, where the Koenigs construction degenerates and the natural limit is the
   *parabolic* (Fatou-coordinate) iterate of $f_{q_-,a}$. In particular $T_q(a,h)\not\to a^h$:
   Theorem A.6 forces $T_q(a,h)<a^h$ for every $q\in(q_-(a),1]$ and every $h\notin[0,1]$, so the
   limit satisfies $\le$, and numerically (group 1) the gap does not close at all.
3. If $a\ge e^{1/e}$ then $Q(a)=\varnothing$. If $a=1$ then $Q(1)=(0,1)$ and $T_q(1,h)\equiv1$.

*Proof.* $Q(a)=\{q:e_q<a\}\cap\{q:a<a_+(q)\}$; both $e_\cdot$ and $a_+$ are continuous and
strictly increasing, with the stated limits, so each set is an interval and the two descriptions
follow by the intermediate value theorem, using $e_q<1<a_+(q)$ for $q\in(0,1)$: for $a<1$ the
second condition is vacuous and the first cuts at $q^*(a)$; for $a>1$ the first is vacuous and
the second cuts at $q_-(a)$; $a\ge e^{1/e}\ge a_+(q)$ kills the second everywhere. The
$\lambda,L$ limits are the boundary rows of the regime table (`DEFINITIONS.md` §7.1) together
with $\lambda=1\Leftrightarrow a=a_+$, $L=e$ and $\lambda=0\Leftrightarrow a=e_q$. For $a=1$:
$f_{q,1}(1)=\Phi_q^{-1}(\Phi_q(1))=1$, so $L=1$, $\psi(1)=0$ and $T_q(1,h)=\psi^{-1}(0)=1$.
$\blacksquare$

*(Group 1 confirms all of this numerically, including the quantitative statement in (2): at
$a=1.2$ and $h\in\{0.5,2\}$, $|T_q(a,h)-a^h|\ge1.2\cdot10^{-2}$ for every
$q\in\{q_-+10^{-2},q_-+10^{-3},q_-+10^{-4}\}$, i.e. the gap does not close. Referee-reproduced
values: $q^*(0.5)=0.4190598$, $q^*(0.8)=0.7819040$, $q^*(0.95)=0.9487730$;
$q_-(1.05)=0.1354686$, $q_-(1.2)=0.5187289$, $q_-(1.4)=0.9271982$, with
$\lambda=0.99979,0.99943,0.99869$ at $q_-+10^{-6}$.)*

**Remark A.1′ (the $q\to0^+$ convergence is [PARTIAL], and it is quoted, not proved here).** For
fixed $a\in(0,1)$, `third_strip.md` **Prop. 5.3** states $T_q(a,h)\to a^h$ pointwise in $h$ and
labels it **PARTIAL**: the convergence is at present only **NUMERICAL**, at rate $O(q)$
(e.g. $T_q(0.5,0.5)-\sqrt{0.5}=-0.2043\,q+O(q^2)$ on $q\in[0.005,0.2]$). Its Rem. 5.4 identifies
the exact missing estimate — the §4 compactness proof does not transplant because $L(q)\to0$
leaves every fixed compact of $X$ and the Koenigs normalisation $\psi_q'(L(q))=1$ is imposed at an
escaping point. **Nothing in this file's [PROVED] statements uses Prop. 5.3**; where the
$q\to0^+$ anchor is needed (Thm. A.11(3)) the argument is run at integer heights only, where it
is elementary and self-contained.

**Proposition A.2 (the $q=0$ data; PROVED — `third_strip.md` Prop. 5.2, final sentence).** At
$q=0$, $\Phi_0=\mathrm{id}$, so $f_{0,a}(y)=ay$ is linear with fixed point $L=0$, multiplier
$\lambda=a$, $\psi_0=\mathrm{id}$ and
$$T_0(a,h)=\psi_0^{-1}\bigl(a^h\psi_0(1)\bigr)=a^h\qquad(0<a<1,\ h\in\mathbb R).$$
This is quoted verbatim from `third_strip.md` Prop. 5.2 (whose main clause also proves
$L(q)\to0^+$ and $\lambda(q)\to a$ as $q\to0^+$). *The only addition here* is the uniqueness of
$\psi_0$: $\psi_n(z)=f_{0,a}^{\circ n}(z)/a^n\equiv z$, so the Koenigs limit is $\mathrm{id}$ on
the nose, and $\psi(0)=0$, $\psi'(0)=1$, $\psi\circ f=a\psi$ has no other solution. $\blacksquare$

**Caveat on reading Prop. A.2 (referee R3).** $0\notin Q(a)$: the window $\mathcal W$ is open at
$q=0$, so $T_0$ is a value of the *extension* of Definition 2.4 to $q=0$, legitimate because
$f_{0,a}$ still has an attracting fixed point with $\lambda=a\in(0,1)$ — **not** a member of the
family. So "the $q=0$ endpoint is exponentiation exactly" is a statement about the extension; the
*limit* statement, which is what a base-locus argument would actually need, is the hard one and is
Remark A.1′'s **[PARTIAL]**.

**So the "agreement set of the endpoint operations" of the third strip must be read with care.**
Two readings, and they happen to coincide:

* **classical reading** (the one `rank_velocity.md` §5.5 uses):
  $$\mathcal L_3:=\{(a,h):a[3]h=a[4]h\}=\{(a,h):a^h=a\!\uparrow\!\uparrow\!h\},$$
  with $a\!\uparrow\!\uparrow\!h$ = **regular tetration** $=T_1(a,h)$, which for non-integer $h$
  exists (in the reals) only for $1<a\le e^{1/e}$; for $0<a<1$ only the integer heights
  $a\!\uparrow\!\uparrow\!n$ are defined, the regular iteration there having $\lambda<0$
  (regime (B)).
* **intrinsic reading** (the endpoints of $Q(a)$ that the strip actually reaches): for $a>1$ the
  pair (parabolic iterate at $q_-$, tetration at $q=1$); for $a<1$ the pair
  ($a^h$ at $q=0$, the degenerate constant $E(a,h)=e_{q^*(a)}=a$ for $h>0$ at $q=q^*$).
  Its agreement set on $a<1$ is $\{a^h=a\}\cup\{h=0\}=\{h=0\}\cup\{h=1\}$ — the same trivial set.

**Definition (agreement set of the strip).** $\operatorname{Agr}_3:=\mathcal L_3\cap$ regime (A),
in the classical reading, extended to $0<a<1$ by "integer heights only". Theorem A.7 computes it:
$\operatorname{Agr}_3=\{h=0\}\cup\{h=1\}\cup\{a=1\}$.

### A.1 Why the pencil argument cannot be imported

`pencil.md` proves, for a **pencil** $(\Phi_t)_{t\in[0,1]}$, the exact identity
$\mathcal Z_t=\operatorname{Agr}$ at **every** $t$ (Thm. 3.1), the inclusion
$\operatorname{Agr}\subseteq\mathcal Z_t$ being the *base-locus lemma* (Lem. 1.1/1.2) and the
reverse being the two-defect identity (Thm. 2.5). Both directions turn on the **same** structural
fact, isolated in `pencil.md` Rem. 1.3: the defining relation
$$\Phi(c)=\Lambda\bigl(\Phi(a),\Phi(b)\bigr)\qquad\text{is \textbf{linear in }}\Phi
\ \text{for fixed }(a,b),$$
so that $\Phi\mapsto\Phi(c)-\Lambda(\Phi(a),\Phi(b))$ is a linear functional vanishing at
$\Phi_0,\Phi_1$, hence on the whole affine line — and (Thm. 3.1) two independent members of a
$2$-plane determine it, so stationarity at **one** $t$ propagates to all. Every hypothesis is
doing the same work: **the family must be affine in the parameter, through a $q$-independent
$\Lambda$.**

The third strip is not, and `rank_velocity.md` Rem. 1.4 already says why: for $T_q$ the map
$\Lambda$ is the **$h$-fold iterate**, which is not linear. Concretely, $q$ enters $T_q$ through
$\Phi_q$, then through $L$ and $\lambda$, then through the Koenigs function $\psi_{q,a}$, which
is defined only as a limit. So the implication

> (endpoint agreement at $(a,h)$) $\Longrightarrow$ ($\partial_qT_q(a,h)=0$ for all $q$)

has no *a priori* reason to hold, and in fact:

**Proposition A.3 (the base-locus lemma fails for Koenigs families; PROVED).** There is a
one-parameter family of Koenigs iterates whose two endpoint operations agree **identically**,
and whose velocity is nonzero at every interior parameter except one. Take
$$f_s(y):=\lambda(s)\,y,\qquad \lambda(s):=\tfrac12+\tfrac15 s(1-s)\in(0,1),\ s\in[0,1].$$
Each $f_s$ is a linear map with attracting fixed point $0$, Koenigs function $\psi=\mathrm{id}$,
and third-strip-type iterate $\mathcal T_s(h)=\lambda(s)^h$. Then
$\mathcal T_0(h)=\mathcal T_1(h)=2^{-h}$ for **every** $h$ — the endpoints agree everywhere —
while
$$\partial_s\mathcal T_s(h)=h\,\lambda(s)^{h-1}\lambda'(s),\qquad \lambda'(s)=\tfrac15(1-2s),$$
which vanishes only at $s=\tfrac12$ (or $h=0$). *Proof.* Direct computation. $\blacksquare$

So endpoint agreement gives **Rolle**, not stationarity: some interior parameter is stationary,
not all of them.

**Scope of Prop. A.3 (referee R12).** The family above is a *toy*: it is not of Construction-A
shape, and its multiplier $\lambda(s)$ is non-monotone in the parameter **by construction**,
whereas the true $\lambda(q,a)$ is monotone (`third_strip.md` Prop. 1.3). So Prop. A.3 refutes the
**general** implication $\operatorname{Agr}\subseteq\mathcal Z_s$ for Koenigs families, and that
is all it does. It leaves open the sharper question — *does monotonicity of $q\mapsto\lambda$
rescue some base-locus argument on strip 3?* — which this file does not settle. What it does
establish is that no argument can be **purely** endpoint-theoretic; the route taken below is
instead a statement about the Koenigs flow, supplied by the next two subsections.

**What *does* survive.** `pencil.md` Prop. 1.4 — $\operatorname{Agr}=\bigcap_t\mathcal Z_t$ —
needs no linearity, only $C^1$-dependence on the parameter and the fact that the endpoints are
limits of the family. On the lower window of strip 3 that hypothesis is met (Prop. A.2), and the
analogue is Theorem A.11(3). **The part that fails is exactly the collapse of the intersection to
a single $q$** — the specifically projective step of `pencil.md` Thm. 3.1.

*(Conversely, the reason the trivial points of $\operatorname{Agr}_3$ **are** stationary on
strip 3 is not a locus argument either: it is the normalisation. $T_q(a,0)=1$ and $T_q(a,1)=a$
hold for every $q$ by `third_strip.md` Prop. 2.6(1), and $T_q(1,h)\equiv1$ by Theorem A.1(3). The
content of the stationary-set theorem is entirely in the **converse** inclusion.)*

### A.2 The monotonicity lemma: $\Upsilon=V_{q,a}(z)/z$ is strictly decreasing

Throughout the rest of Part A, $q\in(0,1]$ and $(q,a)\in\mathcal W$; write $f:=f_{q,a}$, $L:=L(q,a)$,
$\lambda:=f'(L)\in(0,1)$, $\psi:=\psi_{q,a}$ and
$$V(z):=\ln\lambda\cdot\frac{\psi(z)}{\psi'(z)}\qquad(\text{`base\_monotonicity.md` §0; }V=V_a),
\qquad \boxed{\ \Upsilon(z):=\frac{V(z)}{z}\ }$$

**Lemma A.4a ($T_q$ is the flow of $V$; PROVED — restatement).** $\partial_hT_q(a,h)=
V\bigl(T_q(a,h)\bigr)$ and $V\circ f=f'\cdot V$, with $V(L)=0$, $V'(L)=\ln\lambda<0$.
*Proof.* `third_strip_order.md` Prop. 2.1 (quoted as `tetration_derivatives.md` Prop. C.5) gives
the flow statement. For the equivariance, differentiate $\psi\circ f=\lambda\psi$:
$\psi'(f)f'=\lambda\psi'$, so $\dfrac{\psi(f)}{\psi'(f)}=\dfrac{\lambda\psi}{\lambda\psi'/f'}
=f'\dfrac\psi{\psi'}$. $\blacksquare$

**Lemma A.4 (the key lemma; PROVED — a corollary of `third_strip_order.md` Thm. 3.1).** Let
$q\in(0,1]$ and $1<a<a_+(q)$. Then $\Upsilon>0$ on $(0,L)$ and
$$\boxed{\ \Upsilon'(z)<0\quad\text{for every }z\in(0,L)\ }$$
i.e. $z\mapsto V(z)/z$ is strictly decreasing there.

*Proof.* `third_strip_order.md` Lemma 3.0 + **Theorem 3.1** (both **[PROVED]**; stated for
$q\in(0,1)$ and extended to $q=1$ by its §7.2, "$m\ge1$ there, by Theorem 3.1") give, for
$1<a<a_+(q)$ and every $y\in(0,L)$,
$$\eta(y)<0\qquad\text{and}\qquad \eta'(y)\ \ge\ 1+\frac{f''(y)}{f'(y)}\,|\eta(y)|\ >\ 1 .$$
By `DEFINITIONS.md` §7.3–§7.4, $V=\ell\eta$ with $\ell=\ln\lambda<0$, so $\Upsilon=\ell\eta/z>0$
and
$$\Upsilon'(z)=\ell\,\frac{\eta'(z)\,z-\eta(z)}{z^{2}},\qquad
\eta'>1>0,\ \eta<0,\ z>0\ \Longrightarrow\ \eta'z-\eta>0\ \Longrightarrow\ \Upsilon'(z)<0 .
\qquad\blacksquare$$

*(So the lemma is not new mathematics: it is `third_strip_order.md`'s strict concavity of $T_q$,
read in the coordinate $V/z$. What is new is the **use** — §A.3 turns exactly this monotonicity
into the sandwich half of the sign law. Group 2 checks it directly; the referee re-verified
$\eta<0$, $\eta'\in(1.001,3.19)$, $\eta'z-\eta\in(1.38,3.79)$ at $(q,a)=(0.5,1.12),(0.9,1.3),(1,1.4)$.)*

**Remark A.4b (a second, self-contained proof: the multiplicative cocycle; PROVED, new).** The
following is independent of `third_strip_order.md` and is kept because $\kappa$ is a genuinely new
object and (A.1) is the natural home for the $\partial_q$ linearisation (A.10) of §A.5. With
$$\kappa(w):=\frac{\Phi_q(w)}{w\,\Phi_q'(w)}=\frac{(1-q)w+q\ln w}{(1-q)w+q}\qquad
(\kappa(w)=\ln w\ \text{at }q=1),$$
one has $\Upsilon(f(z))=\kappa\bigl(f(z)\bigr)\,\Upsilon(z)$ and $\kappa(L)=\lambda$, together with
$$\kappa(w)>0\iff w>e_q,\qquad \kappa(w)<1\iff w<e,\qquad
\kappa'(w)=\frac{q\bigl[\tfrac qw+(1-q)(2-\ln w)\bigr]}{\bigl[(1-q)w+q\bigr]^2}>0\ \text{ on }(0,e^2).$$
*Proof of the cocycle and the signs.* $\Phi_q(f(z))=z\Phi_q(a)$ gives
$f'(z)=\Phi_q(a)/\Phi_q'(f(z))=\Phi_q(f(z))/\bigl(z\,\Phi_q'(f(z))\bigr)$, so
$zf'(z)/f(z)=\kappa(f(z))$; divide $V(f)=f'V$ by $f(z)$:
$$\Upsilon(f(z))=\frac{f'(z)\,V(z)}{f(z)}=\frac{zf'(z)}{f(z)}\,\Upsilon(z)=\kappa(f(z))\,\Upsilon(z).$$
$\kappa(L)=\Phi_q(L)/(L\Phi_q'(L))=\lambda$ is `DEFINITIONS.md` §7.1; $\operatorname{sign}\kappa
=\operatorname{sign}\Phi_q$, zero exactly at $e_q$; $\kappa<1\iff q\ln w<q\iff w<e$. For $\kappa'$,
with $D:=(1-q)w+q$,
$$D^2\kappa'(w)=\Phi_q'(w)D-(1-q)\Phi_q(w)=\frac{D^2}w-(1-q)^2w-q(1-q)\ln w
=q\Bigl[\frac qw+(1-q)(2-\ln w)\Bigr],$$
positive whenever $\ln w<2$, i.e. on $(0,e^2)$ — **strictly more than the $(0,e)$ actually needed**
(referee R11(iii)); at $q=1$, $\kappa=\ln$, $\kappa'=1/w>0$.
*Proof of Lemma A.4 from it.* On $(0,L)$ one has $\Upsilon>0$, $1<L<e$, $(0,L)\subseteq J$, and $f$
is strictly increasing with $f((0,L))=(e_q,L)\subset(0,L)$ and $f(z)>z$ there — the fixed-point
equation $\Phi_q(y)=y\Phi_q(a)$ reads $q\ln y=(\Phi_q(a)-(1-q))y$ with positive right-hand slope,
so it has at most two roots, namely $L$ and a second one $>e$ (`tests/test_third_strip.py`
group 4c); none lies in $(0,L)$, and $f(0^+)=e_q>0$ fixes the sign — hence $f^{\circ n}(z)\uparrow L$.
Put $\Omega:=\ln\Upsilon$; the cocycle reads $\Omega(f(z))=\ln\kappa(f(z))+\Omega(z)$, and
differentiating in $z$ and rearranging,
$$\boxed{\ \Omega'(z)=f'(z)\Bigl[\Omega'\bigl(f(z)\bigr)-\frac{\kappa'}{\kappa}\bigl(f(z)\bigr)\Bigr]\ }
\tag{A.1}$$
with $f(z)\in(e_q,L)\subset(e_q,e^2)$, where $\kappa>0$ and $\kappa'>0$; so
$$\Omega'\bigl(f(z)\bigr)\le0\ \Longrightarrow\ \Omega'(z)<0. \tag{A.2}$$
As $z\uparrow L$, $\Upsilon\to0^+$ and $\Upsilon'(L)=V'(L)/L=\ln\lambda/L<0$, so
$\Omega'\to-\infty$ and $\Omega'<0$ on some $(L-\delta,L)$; given $z\in(0,L)$ pick $n$ with
$f^{\circ n}(z)\in(L-\delta,L)$ and apply (A.2) $n$ times. $\square$

**Remark A.5 (the lower window $e_q<a<1$: the lemma is FALSE, the one-sided form survives).** This
too is a known phenomenon, not a fresh discovery. `third_strip_order.md` **Prop. 3.2(1)** gives
$\eta>0$ and $\eta'\le1-\delta_0<1$ on $(L,\infty)$ — the exact reverse of Thm. 3.1 — and
**Prop. 3.2(3) + Rem. 3.6** record that $\eta'$ can even be **negative** there ($m<0$ at
$(q,a)=(0.99,0.999)$). In $\Upsilon$-language: $\Upsilon=\ell\eta/z<0$ and $\Upsilon'=\ell(\eta'z-\eta)/z^2$
has no fixed sign, so **$\Upsilon$ is not monotone** — group 2 sees it decrease from
$\Upsilon(L)=0$, reach a minimum, and rise again. (Identity (A.1) also fails to close: with
$\Omega=\ln|\Upsilon|$ one has $\Omega'=\Upsilon'/\Upsilon$ of the sign **opposite** to $\Upsilon'$,
so (A.2) now concludes $\Upsilon'>0$; and the base step gives $\Omega'\to+\infty$ at $L$, so (A.2)
has no valid starting point either.)

What Theorem A.6′ actually needs is only the **one-sided** statement $\{\Upsilon>\ln a\}=(L,t_*)$.
Since $\Upsilon>\ln a\iff\eta(z)/z<\ln a/\ln\lambda$, that is exactly
$$\textbf{(A.5}'\textbf{)}\qquad z\mapsto\frac{\eta(z)}{z}\ \text{crosses the constant }
\frac{\ln a}{\ln\lambda}\ \text{exactly once on }(L,\infty),$$
and **both endpoint values are proved**: $\eta(L)/L=0$, and $\eta(z)/z\to
\ln\bigl(\Phi_q(a)/(1-q)\bigr)/\ln\lambda$ as $z\to\infty$, because $f(z)\sim\frac{\Phi_q(a)}{1-q}z$
there and
$$\frac{\Phi_q(a)}{1-q}<a\iff(1-q)a+q\ln a<(1-q)a\iff q\ln a<0\iff a<1,$$
so the asymptotic value of $\Upsilon$ lies **strictly below** $\ln a$ and the graph cannot cross
back. The missing piece is a bound on the hump between the two ends; by Prop. 3.2(3)/Rem. 3.6 it
**cannot** come from a sign condition on $\eta'$ and must be a genuine integral or asymptotic
estimate. **[OPEN]**; the sign law itself is verified numerically at 60 samples (group 3).

### A.3 The sandwich half of the $k=3$ sign law

**Theorem A.6 (PROVED).** Let $q\in(0,1]$ and $1<a<a_+(q)$, and let $h$ range over the domain
$(h_{\min},\infty)$ of `third_strip.md` Prop. 2.5(4). Then
$$\boxed{\ \operatorname{sign}\bigl(T_q(a,h)-a^h\bigr)=
\begin{cases}0,&h\in\{0,1\},\\ +1,&0<h<1,\\ -1,&h\in(h_{\min},0)\cup(1,\infty).\end{cases}\ }$$
Equivalently $\operatorname{sign}(T_q(a,h)-a^h)=\operatorname{sign}(a-1)$ on $(0,1)$ and
$\operatorname{sign}(1-a)$ off $[0,1]$ — the §5.5 pattern of `rank_velocity.md`.

*Proof.* Both $T_q(a,\cdot)$ and $h\mapsto a^h$ are integral curves through $y=1$ at $h=0$ of
autonomous fields on $(0,\infty)$: $\dot y=V(y)$ (Lemma A.4a) and $\dot y=y\ln a$. Both are
strictly increasing ($V>0$ on $(0,L)$, $\ln a>0$), $T_q(a,\cdot)$ with range $(0,L)$ and
$a^{(\cdot)}$ with range $(0,\infty)$. Define on $(0,L)$ the two Abel functions and their
difference
$$\mathsf A(y):=\int_1^y\frac{dt}{V(t)},\qquad \mathsf A_0(y):=\int_1^y\frac{dt}{t\ln a}=\frac{\ln y}{\ln a},
\qquad \Psi:=\mathsf A-\mathsf A_0 ,$$
the first being the Abel function of §0 ($\mathsf A=\alpha-\alpha(1)$ with $\alpha=\ln|\psi|/\ln\lambda$
of `third_strip.md` §2.4), the second the Abel function of $\dot y=y\ln a$.
By construction $T_q(a,h)=y\iff\mathsf A(y)=h$ and $a^h=y\iff\mathsf A_0(y)=h$.

*Step 1 — two forced zeros.* $\Psi(1)=0$, and $\Psi(a)=\mathsf A(a)-1=0$ because $T_q(a,1)=a$.

*Step 2 — $\Psi$ is strictly decreasing then strictly increasing.* On $(0,L)$,
$$\Psi'(y)=\frac1{V(y)}-\frac1{y\ln a}=\frac{y\ln a-V(y)}{V(y)\cdot y\ln a},$$
whose denominator is $>0$; and $y\ln a-V(y)=-y\bigl(\Upsilon(y)-\ln a\bigr)$, so
$\operatorname{sign}\Psi'=-\operatorname{sign}\bigl(\Upsilon-\ln a\bigr)$. By **Lemma A.4**,
$\Upsilon$ is strictly decreasing on $(0,L)$, so $\{\Upsilon>\ln a\}$ is an initial interval
$(0,t_*)$ and $\{\Upsilon<\ln a\}=(t_*,L)$, with $t_*$ existing and lying in $(1,a)$ by Rolle
applied to Step 1. Hence $\Psi'<0$ on $(0,t_*)$ and $\Psi'>0$ on $(t_*,L)$.

*Step 3 — the sign of $\Psi$.* A function that strictly decreases then strictly increases and
vanishes at $1<a$ is $<0$ strictly between them and $>0$ outside: $\Psi<0$ on $(1,a)$, $\Psi>0$
on $(0,1)\cup(a,L)$.

*Step 4 — transfer.* Fix $h$ in the domain. If $a^h<L$ then, $\mathsf A$ being strictly increasing,
$$T_q(a,h)>a^h\iff \mathsf A\bigl(T_q(a,h)\bigr)>\mathsf A(a^h)\iff h>\Psi(a^h)+\mathsf A_0(a^h)=\Psi(a^h)+h
\iff\Psi(a^h)<0 .$$
Now $a^h\in(1,a)\iff h\in(0,1)$, giving $T_q>a^h$; $a^h\in(a,L)\iff h\in\bigl(1,\tfrac{\ln L}{\ln a}\bigr)$,
giving $T_q<a^h$; $a^h\in(0,1)\iff h<0$, giving $T_q<a^h$. If $a^h\ge L$ (i.e.
$h\ge\ln L/\ln a>1$) then $T_q(a,h)<L\le a^h$ directly. The cases $h=0,1$ are the normalisation.
$\blacksquare$

**Corollary A.6.1 (a classical statement, $q=1$; PROVED).** For $1<a<e^{1/e}$ and $h>-1$,
$$a\!\uparrow\!\uparrow\!h>a^h\ \text{ on }(0,1),\qquad a\!\uparrow\!\uparrow\!h<a^h\ \text{ on }
(-1,0)\cup(1,\infty),\qquad a\!\uparrow\!\uparrow\!h=a^h\ \text{ iff }h\in\{0,1\},$$
with $\uparrow\uparrow$ = regular (Koenigs) tetration. *Proof.* Theorem A.6 at $q=1$, where
$\Phi_1=\ln$, $a_+(1)=e^{1/e}$, $h_{\min}=-1$ (`tetration_derivatives.md` Part C, C-1) and
$T_1(a,\cdot)=a\!\uparrow\!\uparrow\!(\cdot)$. $\blacksquare$

**Theorem A.6′ ($e_q<a<1$; NUMERICAL).** The same statement with the signs exchanged
($\operatorname{sign}(a-1)=-1$ on $(0,1)$, $\operatorname{sign}(1-a)=+1$ off $[0,1]$), on the full
domain $h\in\mathbb R$. **Only Step 2 is missing** — Remark A.5's hump bound (A.5′) — but Step 4
does *not* go through verbatim, and the reversal is worth spelling out (referee R8). On the lower
window $V<0$ on $(L,\infty)$, so $\mathsf A$ is strictly **de**creasing (as are both curves in $h$),
while $\operatorname{sign}\Psi'=-\operatorname{sign}(\Upsilon-\ln a)$ is unchanged because
$V\cdot y\ln a>0$ still. Hence the transfer **flips**:
$$T_q(a,h)>a^h\iff\mathsf A\bigl(T_q(a,h)\bigr)<\mathsf A(a^h)\iff\Psi(a^h)>0,$$
and the boundary case reads "$a^h\le L\Rightarrow T_q(a,h)>L\ge a^h$" (not "$a^h\ge L$"). Steps 1
and 3 are unchanged: $\Psi(1)=\Psi(a)=0$, and with the single crossing assumed $\Psi<0$ strictly
between $a$ and $1$ and $>0$ outside. Combining, one gets exactly
$\operatorname{sign}(T_q-a^h)=\operatorname{sign}(a-1)$ on $(0,1)$ and $\operatorname{sign}(1-a)$
off $[0,1]$. Verified at 60 samples (group 3), no exception.

### A.4 The agreement set, and the stationary set at integer heights

**Theorem A.7 ($\mathcal L_3$ inside the window; PROVED).**
$$\boxed{\ \mathcal L_3\cap\text{regime (A)}=\{(a,0)\}\cup\{(a,1)\}\cup\{(1,h)\}
=\operatorname{Agr}_3\ }\qquad
\begin{array}{l}h\in\mathbb R\ \text{for }a>1,\\ h\in\mathbb Z\ \text{for }a<1\end{array}$$
(the domain split is forced: regular tetration has no real heights for $a<1$ — §0.)
*Proof.* $\supseteq$: $a^0=1=a\!\uparrow\!\uparrow\!0$, $a^1=a=a\!\uparrow\!\uparrow\!1$,
$1^h=1=1\!\uparrow\!\uparrow\!h$. $\subseteq$, three cases.
(i) $1<a<a_+(q)\le e^{1/e}$ and $h$ real: Corollary A.6.1 says $a^h\ne a\!\uparrow\!\uparrow\!h$
for $h\in(-1,\infty)\setminus\{0,1\}$, and $a\!\uparrow\!\uparrow\!h$ is undefined (in $X$) for
$h\le-1$.
(ii) $e_q<a<1$: only the integer heights of $\mathcal L_3$ exist. For $n\ge2$,
$a^n=a\!\uparrow\!\uparrow\!n$ iff $a\!\uparrow\!\uparrow\!(n-1)=n$ (`rank_velocity.md`
Lem. 5.6); but for $0<a<1$ one has $a\!\uparrow\!\uparrow\!k\in(0,1)$ for all $k\ge1$ (induction:
$a\!\uparrow\!\uparrow\!1=a<1$ and $a^x<1$ for $x>0$), so it can never equal $n\ge2$. $n=0,1$ are
the trivial members; $n\le-1$ leaves $X$.
(iii) $a=1$: everything agrees, and $(1,h)$ is listed.
Finally the **nontrivial** members $\{(a_n,n):a\!\uparrow\!\uparrow\!(n-1)=n\}$ of $\mathcal L_3$
all satisfy $a_n>e^{1/e}>a_+(q)$ (`rank_velocity.md` Lem. 5.6 + Obs. 5.0), so none is in regime
(A) — re-verified numerically in group 4 for $n=2,\dots,5$. $\blacksquare$

**Theorem A.8 (the $k=3$ sign law at integer heights; PROVED, all of regime (A), $q\in(0,1)$
— at $q=1$ the $q$-derivative is one-sided and the statement is not asserted).** For every
$q\in(0,1)$, every $a$ with $e_q<a<a_+(q)$, and every $n\in\mathbb N_0$, writing
$y_n=T_q(a,n)=f^{\circ n}(1)$ and $D_n=\partial_qT_q(a,n)$:
$$\operatorname{sign}D_n=\operatorname{sign}\bigl(y_n-a^n\bigr)=
\begin{cases}0,&n\in\{0,1\}\ \text{or}\ a=1,\\ \operatorname{sign}(1-a),&n\ge2.\end{cases}$$

*Proof.* $n=0,1$ and $a=1$: Theorem A.1(3) and the normalisation. Let $a\ne1$, $n\ge2$.

*(1) The elementary inequality.* For $1<a<a_+(q)<e^{1/e}$ and $b\in(1,e]$: $a^{b-1}\le
e^{(b-1)/e}<b$, because $\varphi(b):=b-e^{(b-1)/e}$ has $\varphi(1)=0$ and
$\varphi'(b)=1-\tfrac1ee^{(b-1)/e}>0$ for $b<e+1$. Hence $a^b<ab$ on $(1,e]$. For
$e_q<a<1$ and $b\in[L,1)$: $a^{b-1}>1>b$, hence $a^b>ab$.

*(2) The orbit.* In regime (A) $f$ is strictly increasing (`third_strip.md` Lem. 1.1). For
$a>1$: $\mathcal O_+=[1,L]$ with $1<L<e$, so $y_n\in(1,L]\subset(1,e)$ for $n\ge1$. For $a<1$:
$\mathcal O_+=[L,1]$ and $y_n\in[L,1)$ for $n\ge1$ (`DEFINITIONS.md` §7.4).

*(3) $\operatorname{sign}(y_n-a^n)$.* By `rank_velocity.md` Cor. 4.3, $y_{n}=M_q(a,y_{n-1})$ lies
strictly between $a\,y_{n-1}$ and $a^{\,y_{n-1}}$. By (1)–(2), for $a>1$ the smaller of the two is
$a^{y_{n-1}}$, so $y_n<a\,y_{n-1}$; with $y_1=a$, induction gives $y_n<a^n$ for $n\ge2$. For
$a<1$ the inequality reverses: $y_n>a\,y_{n-1}$ and $y_n>a^n$.

*(4) $\operatorname{sign}D_n$.* By (V3′) (`rank_velocity.md` Prop. 5.4),
$D_{n+1}=\partial_qM_q(a,y_n)+f'(y_n)\,D_n$ with $f'(y_n)=\Phi_q(a)/\Phi_q'(y_{n+1})>0$. By
`rank_velocity.md` Thm. 4.1, $\operatorname{sign}\partial_qM_q(a,y)=\operatorname{sign}(a^y-ay)$,
which by (1)–(2) is $\operatorname{sign}(1-a)$ for every $y\in\mathcal O_+\setminus\{1\}$. Since
$D_1=0$, $D_2=\partial_qM_q(a,a)$ has sign $\operatorname{sign}(1-a)$; and if $D_n$ has that sign,
so does $D_{n+1}$, being the sum of a term of that sign and a positive multiple of $D_n$.
$\blacksquare$

*(Group 4 reproduces (3) and (4) at 66 integer-height samples across six $(q,a)$ in both halves
of the window, and cross-checks $D_2$ against a central difference of the Koenigs $T$.)*

### A.5 The derivative half at real heights: the exact reduction, and the gap

**Proposition A.9 (the $D$-representation of the third-strip velocity; PROVED).** On regime (A),
with $y:=T_q(a,h)$ and $\mathsf A_q(y)=\int_1^y dt/V_q(t)$ the Abel function of §0 (so $\mathsf A_q(T_q(a,h))=h$),
$$\boxed{\ \partial_qT_q(a,h)=-V_q(y)\,\bigl(\partial_q\mathsf A_q\bigr)(y)
=V_q(y)\int_1^{\,y}\frac{\partial_qV_q(t)}{V_q(t)^2}\,dt
=V_q(y)\int_1^{\,y}\frac{\partial_q\Upsilon_q(t)}{t\,\Upsilon_q(t)^2}\,dt\ }\tag{V3$''$}$$
where $\partial_q$ acts at a *fixed* argument. *Proof.* Differentiate $\mathsf A_q(T_q(a,h))=h$ in
$q$: $(\partial_q\mathsf A_q)(y)+\mathsf A_q'(y)\partial_qT=0$ with $\mathsf A_q'=1/V_q$; then
$\partial_q\mathsf A_q(y)=\int_1^y\partial_q(1/V_q)=-\int_1^y\partial_qV_q/V_q^2$, and
$V=z\Upsilon$ gives the third form. Regularity is `rank_velocity.md` Prop. 5.1. $\blacksquare$

This is the exact analogue, for the *parameter* direction, of the representation used in
`base_monotonicity.md` for $\partial_a$: everything is an integral **along the orbit** of an
elementary weight times the velocity of the strip's generator $V$. Two consequences:

* it is **gauge-invariant** and free of $\psi$ (compare (V3), whose numerator needs
  $\partial_q\psi$), and it makes the two forced zeros explicit: $\mathcal J(y):=
  \int_1^y\partial_q\Upsilon_q/(t\Upsilon_q^2)$ satisfies $\mathcal J(1)=\mathcal J(a)=0$
  (the second because $T_q(a,1)=a$ for all $q$);
* since $V_q(y)>0$ for $a>1$ (resp. $<0$ for $a<1$) on the orbit,
  $\operatorname{sign}\partial_qT_q(a,h)=\operatorname{sign}V_q(y)\cdot\operatorname{sign}\mathcal J(y)$.

**Theorem A.9′ (the reduction; PROVED).** Let $q\in(0,1)$, $1<a<a_+(q)$. If
$$\textbf{(A.10)}\qquad z\mapsto\partial_q\Upsilon_q(z)\ \text{has a single sign change on }(0,L),
\ \text{from}\ +\ \text{to}\ -,$$
then the unified sign law holds at $k=3$ on the whole domain:
$\operatorname{sign}\partial_qT_q(a,h)=\operatorname{sign}\bigl(T_q(a,h)-a^h\bigr)$ for every $h$.

*Proof.* $\mathcal J'(z)=\partial_q\Upsilon_q(z)/(z\Upsilon_q(z)^2)$ has the sign of
$\partial_q\Upsilon_q$. Under (A.10), $\mathcal J$ strictly increases then strictly decreases;
with the forced zeros $\mathcal J(1)=\mathcal J(a)=0$ and $1<a$ this forces $\mathcal J>0$ on
$(1,a)$ and $\mathcal J<0$ on $(0,1)\cup(a,L)$. Since $V_q>0$, Prop. A.9 turns this into
$\operatorname{sign}\partial_qT_q(a,h)=+1$ for $T_q(a,h)\in(1,a)$, i.e. $h\in(0,1)$, and $-1$
for $h<0$ or $h>1$. That is exactly the pattern of Theorem A.6. $\blacksquare$

**So the whole open problem is (A.10) — a statement about one elementary-looking function.**
Note the perfect parallel: Theorem A.6 needed "$\Upsilon_q$ is monotone in $z$" (Lemma A.4,
proved); Theorem A.9′ needs "$\partial_q\Upsilon_q$ has one sign change in $z$" — the
linearisation in $q$ of the same shape statement. For the record, the transcription of the
cohomological equation (5.1) of `rank_velocity.md` into this language: with $W:=\partial_qV_q$ and
$g:=\partial_qf_{q,a}=\frac{f(y)-ay}{q\Phi_q'(f(y))}$ (the **second-strip** velocity (V2)),
differentiating $V\circ f=f'\cdot V$ gives the linear equation
$$W\bigl(f(z)\bigr)-f'(z)W(z)=\bigl(\partial_qf\bigr)'(z)\,V(z)-V'\bigl(f(z)\bigr)\,g(z),
\qquad W(L)=-\ln\lambda\cdot\partial_qL=\frac{\ln\lambda\,(a-1)L^2}{q^2(1-\ln L)},\tag{A.3}$$
the last value from `rank_velocity.md` Rem. 5.5. The pullback trick of Remark A.4b does **not**
close on (A.3): the analogue of (A.1) for $\partial_q\Omega'$ carries a term in $\Omega''$, whose
sign is not known. A better-placed attack, via the term-by-term $q$-derivative of
`third_strip_order.md` Lemma 3.0's telescoping series for $\eta'$, is recorded in §C.0(i).
**[OPEN]**

**[NUMERICAL] status of A.9.** Group 5: $63$ real-height samples ($8$ $(q,a)$ pairs spanning both
halves of the window $\times$ $8$ heights including two negative ones), $0$ mismatches, on top of
the $160/160$ of `rank_velocity.md` §5.7. Group 5 also verifies (A.10) directly on a 29-point
grid of $(0,L)$ at three upper-window parameters: exactly one sign flip, $+$ then $-$.

### A.6 The stationary-set theorem

**Theorem A.11 (PROVED where stated).** Fix $q\in(0,1)$ and recall
$\mathcal I_q=(e_q,a_+(q))$ from §0.

1. **(integer heights, unconditional)**
   $$\bigl\{(a,n)\in\mathcal I_q\times\mathbb N_0:\ \partial_qT_q(a,n)=0\bigr\}
   =\mathcal L_3\cap\bigl(\mathcal I_q\times\mathbb N_0\bigr)
   =\{n=0\}\cup\{n=1\}\cup\{a=1\}.$$
   *Proof.* Theorem A.8 for the left equality, Theorem A.7 for the right one. $\blacksquare$
2. **(real heights, upper window only, conditional)** If (A.10) holds on the upper window, then
   for $1<a<a_+(q)$ and all real $h$ in the domain,
   $$\bigl\{(a,h)\in(1,a_+(q))\times\mathbb R:\ \partial_qT_q(a,h)=0\bigr\}
   =\mathcal L_3\cap\bigl\{1<a<a_+(q)\bigr\}=\{h=0\}\cup\{h=1\},$$
   by Theorem A.9′ + Theorem A.6 + Theorem A.7. **Both sides are restricted to the upper
   window** (referee R5): over all of regime (A) the right-hand side would pick up the lower
   window and the line $a=1$, where neither (A.10) nor A.6′ is available. **[NUMERICAL]** as it
   stands.
3. **(constancy, lower window)** For $e_q<a<1$, the analogue of `pencil.md` Prop. 1.4
   ($\operatorname{Agr}=\bigcap_q\mathcal Z_q$) holds:
   $$\{(a,n):\ q\mapsto T_q(a,n)\ \text{is constant on }(0,q^*(a))\}=\{n=0\}\cup\{n=1\}
   \qquad(n\in\mathbb N_0),\quad\textbf{[PROVED]},$$
   and the same with $n$ replaced by real $h$, **[NUMERICAL]**.
   *Proof of the integer clause (self-contained; referee R4).* Constancy on $(0,q^*(a))$ gives
   $T_q(a,n)=\lim_{p\to0^+}T_p(a,n)$, and at **integer** heights that limit is elementary — no
   Koenigs uniformity, hence no appeal to the [PARTIAL] Prop. 5.3. Indeed
   $\Phi_p(x)=x+p(\ln x-x)\to x$ and $\Phi_p^{-1}(u)\to u$, both locally uniformly on
   $(0,\infty)$; so $f_{p,a}(y)=\Phi_p^{-1}(y\Phi_p(a))\to ay=f_{0,a}(y)$ locally uniformly, and
   $T_p(a,n)=f_{p,a}^{\circ n}(1)\to f_{0,a}^{\circ n}(1)=a^n$ by $n$-fold composition of locally
   uniformly convergent continuous maps. Hence constancy forces $T_q(a,n)=a^n$, which by
   Theorem A.8(3) fails for every $n\ge2$. $\blacksquare$
   *Why the real-height clause has **two** gaps, not one:* it needs both the missing A.6′
   (Remark A.5's hump bound) **and** the missing $q\to0^+$ anchor at non-integer $h$
   (Remark A.1′). For $a>1$ there is no anchor at either end at all — Theorem A.1(2) — which is
   another way to see why the pencil argument has no substitute here.

**Summary of Part A.** The pattern of `rank_velocity.md` Thm. 2.1 persists to strip 3, but it
cannot be obtained the way `pencil.md` obtains it: no purely endpoint-theoretic argument can work
(Prop. A.3, with the scope caveat there). The route used instead is the monotonicity of the
strip's *generator-to-identity ratio* $\Upsilon=V/z$ along the orbit — which is **not new**: it is
`third_strip_order.md` Thm. 3.1 ($\eta<0$, $\eta'>1$ on $(0,L)$, i.e. the strict concavity of
$T_q$) rewritten in the coordinate $V/z$ (Lemma A.4). What this file contributes is the **use** of
that known monotonicity — the Abel-function comparison of §A.3, which converts it into the
sandwich half of the sign law on the upper window — together with the cocycle $\kappa$
(Remark A.4b), the $D$-representation (V3″), and the reduction of the remaining derivative half to
the single shape statement (A.10).

---

## Part B — the fourth strip and $\mathcal L_4$

### B.0 What the fourth strip is, and what its endpoints are

`tetration_derivatives.md` Part C constructs, for $q\in(0,1]$ and $1<a<a_+(q)$:
the **height map** $g_a(x)=T_q(a,x)$ extended to $\mathfrak D_a=(h_{\min}-1,\infty)$ (Lem. C.1);
its two fixed points $p_0<h_{\min}<0<1<a<p_1<L$ with $\lambda_5:=g_a'(p_1)\in(0,1)$ (Thm. C.2);
its Koenigs function $\psi_5$ on $J_5=(p_0,\infty)$ (Prop. C.3); and
$$\boxed{\ T^{(4)}_q(a,y):=\psi_5^{-1}\bigl(\lambda_5^{\,y}\psi_5(1)\bigr)\ }\qquad
T^{(4)}_q(a,0)=1,\quad T^{(4)}_q(a,1)=a,\quad T^{(4)}_q(a,y+1)=g_a\bigl(T^{(4)}_q(a,y)\bigr),$$
with $T^{(4)}_1(a,y)=a[5]y$ = **pentation** (Def. C.4, Prop. C.4).

**Its rank is $4+q$, and its endpoint operations are tetration and pentation.** Indeed $g_a$ sits
at rank $3+q$, so its regular iterate sits at rank $(3+q)+1$; at $q=1$, $g_a=a\!\uparrow\!\uparrow\!\cdot$
and $T^{(4)}_1=a[5]\cdot$; and formally at $q=0$, $g_a=a^{(\cdot)}$ (Prop. A.2) whose Koenigs
iterate **is** regular tetration, so $T^{(4)}_0=a[4]\cdot=a\!\uparrow\!\uparrow\!\cdot$
(*formally*: for $a>1$ the parameter $q=0$ is outside the window, exactly as in
Theorem A.1(2) — the identification is of the *operation*, not of a limit taken at fixed $a$).
So
$$a[4{+}q]y:=T^{(4)}_q(a,y),\qquad a[4]y=a\!\uparrow\!\uparrow\!y,\qquad a[5]y=T^{(4)}_1(a,y).$$
As on strip 3, the $q\to0^+$ endpoint is **not reachable at fixed $a>1$**: the window
$1<a<a_+(q)$ is the same one, so the admissible $q$-interval is again $(q_-(a),1]$
(Theorem A.1(2)). Part C's standing hypothesis $1<a<a_+(q)$ is therefore not a restriction one
can lift — regime (A) upper half is the whole of the fourth strip's domain.

**Definition B.1 (the fourth-strip agreement set).**
$$\boxed{\ \mathcal L_4:=\{(a,y):\ a[4]y=a[5]y\}=\{(a,y):\ a\!\uparrow\!\uparrow\!y=T^{(4)}_1(a,y)\}\ }$$
— exactly the pattern $\mathcal L_k=\{a[k]b=a[k{+}1]b\}$ of $\mathcal L_1,\mathcal L_2,\mathcal L_3$.

### B.1 Where $\mathcal L_4$ was found

**Observation B.2 (the trivial members).** $(a,0)$ and $(a,1)$ for every admissible $a$, since
both operations are normalised by $a[k]0=1$, $a[k]1=a$; and $(1,y)$ degenerately.

**Observation B.3 (the $y=2$ branch, and the $(2,2)$ remark; PROVED — two separate claims).** At
$y=2$,
$$a[4]2=a\!\uparrow\!\uparrow\!2=a^a,\qquad a[5]2=a\!\uparrow\!\uparrow\!a$$
(the second by `tetration_derivatives.md` Prop. C.4(2): $T^{(4)}(a,2)=g_a(a)=T_q(a,a)$). The two
claims must be kept apart, because the domains do not overlap (referee R9).

1. **Inside the window the branch is empty.** For $1<a\le e^{1/e}$ regular tetration exists and is
   strictly increasing in the height, and $a<e^{1/e}<2$, so
   $a[5]2=a\!\uparrow\!\uparrow\!a<a\!\uparrow\!\uparrow\!2=a[4]2$ strictly: **no**
   $(a,2)\in\mathcal L_4$ with $a$ in any window. (Group 6 checks $a\!\uparrow\!\uparrow\!a<
   a\!\uparrow\!\uparrow\!2$ at $a=1.05,1.2,1.3,1.42$.)
2. **At $a=2$ the identity does hold, by the fold, on integer heights.** Regular tetration does not
   exist at base $2>e^{1/e}$, so the statement is one about the integer tower only:
   $$2[4]2=2\!\uparrow\!\uparrow\!2=2^2=4,\qquad 2[5]2=2\!\uparrow\!\uparrow\!2=4 .$$
   $(2,2)$ therefore lies on $\mathcal L_1$, $\mathcal L_2$, $\mathcal L_3$ *and* $\mathcal L_4$,
   for the same reason each time ($2+2=2\cdot2=2^2={}^22=2[5]2=4$).

**But $a=2$ is outside every window**: $a_+(q)<e^{1/e}=1.4447<2$ for every $q$
(`rank_velocity.md` Obs. 5.0). This is the exact repetition of Lemma 5.6 one rank up — the whole
nontrivial part of $\mathcal L_4$ that we can exhibit is again invisible to the strip. *(The
naive one-line version "$(a,2)\in\mathcal L_4$ iff $a=2$" is vacuous precisely where its proof is
valid, which is why the two claims are separated.)*

**[NUMERICAL] B.4 (a scan, not a classification; group 6).** Two different sets are scanned, and
only the first is $\mathcal L_4$:
$$q=1:\quad \bigl\{T^{(4)}_1(a,y)=a\!\uparrow\!\uparrow\!y\bigr\}\cap\mathcal W_4=\mathcal L_4\cap\mathcal W_4,
\qquad
q=0.5:\quad \bigl\{T^{(4)}_q(a,y)=a[4]y\bigr\}\cap\mathcal W_4\ \text{(the \emph{deformed} agreement set)}.$$
Scanning $45$ heights $y\in(-0.9,6)$ at $a\in\{1.15,1.2,1.3,1.42\}$ — $176$ samples — every one of
them returned $\{y=0\}\cup\{y=1\}$ and nothing else, with
$\bigl|T^{(4)}-a\!\uparrow\!\uparrow\!y\bigr|>10^{-12}$ off those heights and the sign pattern
$$\operatorname{sign}\bigl(T^{(4)}_q(a,y)-a\!\uparrow\!\uparrow\!y\bigr)=+1\ \text{on}\ (0,1),
\qquad -1\ \text{off}\ [0,1].$$
**This is a scan on a grid, not a proof that $\mathcal L_4$ has no further branch** at some
$y\notin\{0,1,2\}$ inside the window; §B.1's heading is to be read as *where $\mathcal L_4$ was
found*, not *where it is*. Representative fourth-strip data (30 dps): $(q,a)=(0.5,1.15)$:
$p_1=1.170608$, $\lambda_5=0.1172826$; $(1,1.2)$: $p_1=1.215796$, $\lambda_5=0.06206815$;
$(1,1.3)$: $p_1=1.349687$, $\lambda_5=0.1185055$; $(1,1.42)$: $p_1=1.561435$,
$\lambda_5=0.2142685$.

### B.2 The $k=4$ sign law

**[NUMERICAL] B.5 (group 7).**
$$\operatorname{sign}\partial_qT^{(4)}_q(a,y)=\operatorname{sign}\bigl(T^{(4)}_q(a,y)-a\!\uparrow\!\uparrow\!y\bigr)
=\operatorname{sign}\bigl(a[5]y-T^{(4)}_q(a,y)\bigr).$$
Verified at $50$ samples: $5$ parameter pairs
$(q,a)\in\{(0.5,1.10),(0.5,1.15),(0.7,1.20),(0.8,1.25),(0.9,1.30)\}$ $\times$ $8$ heights
$y\in\{-0.5,0.2,0.5,0.8,1.3,2.0,3.0,5.0\}$ (one negative), plus the two normalised heights
$y\in\{0,1\}$ per pair, where $|\partial_qT^{(4)}|<10^{-15}$. **$50/50$ agree, $0$ mismatches**;
the smallest $|\partial_qT^{(4)}|$ observed away from $\{0,1\}$ is $2.9\cdot10^{-3}$, comfortably
above the $10^{-10}$ decision threshold. Each evaluation is a Koenigs-of-Koenigs computation
(Schröder series for $\psi_{q,a}$, then for $\psi_5$ built on $g_a=T_q(a,\cdot)$), and
$\partial_q$ is a central difference in $q$ with step $10^{-5}$, so each sample rebuilds the whole
tower twice; the group costs a few minutes.

### B.3 The conjecture

**Conjecture B.6 (the locus chain; OPEN).** For every $k\ge1$, let $a[k{+}q]b$ denote the
deformed strip between ranks $k$ and $k{+}1$ ($A_q$, $M_q$, $T_q$, $T^{(4)}_q$ for
$k=1,2,3,4$), defined on its admissible window $\mathcal W_k$ (§0: $\mathcal W_1=\mathcal W_2=X^2$,
$\mathcal W_3=\mathcal W$, $\mathcal W_4=\{q\in(0,1],1<a<a_+(q)\}$; for $k\ge5$ the strip is not
yet constructed and $\mathcal W_k$ is whatever window its construction supplies). Then on
$\mathcal W_k$
$$\boxed{\ \operatorname{sign}\partial_q\bigl(a[k{+}q]b\bigr)=\operatorname{sign}\bigl(a[k{+}q]b-a[k]b\bigr)
=\operatorname{sign}\bigl(a[k{+}1]b-a[k{+}q]b\bigr),\ }$$
so that $a[k{+}q]b$ is strictly monotone in $q$ and strictly sandwiched between its two endpoint
operations, and consequently
$$\bigl\{\partial_q\bigl(a[k{+}q]b\bigr)=0\bigr\}=\mathcal L_k\cap\mathcal W_k,
\qquad \mathcal L_k:=\{a[k]b=a[k{+}1]b\}.$$
*The stationary set of the rank velocity on strip $k$ is the agreement set of its endpoint
operations, intersected with the regime where the strip is defined.*

Status: $k=1,2$ **[PROVED]** (`rank_velocity.md` Thms. 1.2/1.3, 2.1, 4.1); $k=3$ sandwich half
**[PROVED]** on the upper window (Thm. A.6), derivative half **[PROVED]** at integer heights
(Thm. A.8) and reduced to (A.10) elsewhere; $k=4$ **[NUMERICAL]** (B.5); $k\ge5$ untested.

**A structural regularity worth recording.** At ranks $1$ and $2$ the strips are defined on all
of $X^2$, so the **whole** of $\mathcal L_1,\mathcal L_2$ is visible and `rank_velocity.md`
Thm. 2.1 is an equality of genuinely nontrivial curves. From rank $3$ up the window
$e_q<a<a_+(q)$ intervenes and the nontrivial part of $\mathcal L_k$ is *invisible* to the strip:
$\mathcal L_3$'s nontrivial branches start at $a_2=2$ and decrease to $e^{1/e}$, all above
$a_+(q)$; $\mathcal L_4$'s $y=2$ branch is again $a=2$, again above $a_+(q)$. Each time the
obstruction is the same inequality $a_+(q)<e^{1/e}<2$ (`rank_velocity.md` Obs. 5.0), and $(2,2)$ — the point where all four loci
meet — sits just outside every window. So from rank
3 upwards the equality "stationary set $=$ agreement set" is, inside the admissible window,
an equality of *trivial* sets — its content is entirely the **absence** of further stationary
points, which is what Theorems A.6/A.8 supply and what (A.10) would complete.

---

## C. Open routes, notation hand-off, and the referee round

### C.0 Two concrete attacks on the [OPEN] items (referee §5)

**(i) (A.10) in $\eta$-coordinates.** Since $\Upsilon=\ell\eta/z$ with $\ell=\ln\lambda$,
$$\partial_q\Upsilon=\frac{(\partial_q\ell)\,\eta+\ell\,\partial_q\eta}{z},$$
so (A.10) is a single-crossing statement about $\partial_q(\eta/z)$ against
$-(\partial_q\ell/\ell)(\eta/z)$. `third_strip_order.md` **Lemma 3.0** supplies the exact
telescoping $\eta'=1-\sum_{n\ge0}\delta_n$, $\delta_n=(f''/f')(y_n)\,\eta(y_n)$, in which **every
term is elementary in $(q,a)$ and sign-definite**, and which is differentiable in $q$ term by term
on compacts of $(0,L)$. That is a better-placed attack than the cohomological equation (A.3),
which §A.5 reports does not close (the $\Omega''$ term). **[OPEN]**

**(ii) The lower-window hump bound** is (A.5′) of Remark A.5: a single crossing of $\eta(z)/z$
with $\ln a/\ln\lambda$ on $(L,\infty)$, both endpoint values already proved. By
`third_strip_order.md` Prop. 3.2(3) + Rem. 3.6 ($m<0$ at $(q,a)=(0.99,0.999)$) the bound
**cannot** come from a sign condition on $\eta'$ and must be a genuine integral or asymptotic
estimate. **[OPEN]**

### C.1 Paste-ready block for `DEFINITIONS.md` (for the lead — this file does not edit it)

> **§3.4 — higher loci.** $\mathcal L_k:=\{(a,b):a[k]b=a[k{+}1]b\}$. Beyond $\mathcal L_1,
> \mathcal L_2$ of §3.2: $\mathcal L_3=\{a^h=a\!\uparrow\!\uparrow\!h\}$
> (`rank_velocity.md` §5.5) and $\mathcal L_4=\{a\!\uparrow\!\uparrow\!y=a[5]y\}$
> (`higher_strip_locus.md` §B.0), with $\uparrow\uparrow$ = regular tetration $=T_1(a,\cdot)$ and
> $a[5]\cdot=T^{(4)}_1(a,\cdot)$ = regular pentation. Real heights require $1<a\le e^{1/e}$; on
> $0<a<1$ each $\mathcal L_k$, $k\ge3$, means its integer-height slice. Known members inside the
> respective admissible windows: only the trivial ones ($b\in\{0,1\}$, $a=1$) for $k=3,4$; the
> nontrivial branches all lie above $e^{1/e}>a_+(q)$.
>
> **§7.5 — window and strip coordinates.** $\mathcal W:=\{(q,a):q\in(0,1],\ e_q<a<a_+(q)\}$
> (regime (A) as a plane set; calligraphic $\mathcal W$ ≠ Lambert $W$); $\mathcal I_q:=(e_q,a_+(q))$;
> $Q(a):=\{q:(q,a)\in\mathcal W\}$; $\mathcal W_k$ = the admissible window of strip $k$
> ($\mathcal W_1=\mathcal W_2=X^2$, $\mathcal W_3=\mathcal W$,
> $\mathcal W_4=\{q\in(0,1],1<a<a_+(q)\}$). On $\mathcal W$:
> $\Upsilon(z):=V_a(z)/z=\ln\lambda\cdot\eta(z)/z$, $\Omega:=\ln|\Upsilon|$,
> $\kappa(w):=\Phi_q(w)/(w\Phi_q'(w))$ (so $\Upsilon\circ f=\kappa(f)\Upsilon$ and
> $\kappa(L)=\lambda$), and $\mathsf A_q(y):=\int_1^y dt/V_q(t)=\alpha(y)-\alpha(1)$ the Abel
> function of `third_strip.md` §2.4 normalised at $1$.
>
> **§12 clash table — add:** $\Lambda$ is `pencil.md`'s $q$-independent combinator in
> $\Phi(c)=\Lambda(\Phi(a),\Phi(b))$; it is **not** the Abel function, which is $\alpha$ /
> $\mathsf A_q$. Also $e_q=e^{-W(\alpha_q)}=W(\alpha_q)/\alpha_q$ — `DEFINITIONS.md` §2 and
> `third_strip.md` write the same number two ways.

### C.2 Referee round 1 — changes

`theorems/higher_strip_locus_REFEREE.md` (2026-08-27), *ACCEPT WITH REVISIONS*; no theorem
retracted, no numeric changed, **no test edited** — every change below is textual, so the Test
summary transcript stands as run.

| item | change |
|---|---|
| **R1** | Lemma A.4's proof is now the three-line $\eta$ argument from `third_strip_order.md` Lemma 3.0 + Thm. 3.1 (with its §7.2 for $q=1$), cited. The cocycle/pullback machinery is demoted to **Remark A.4b** (kept: $\kappa$ is new and (A.1) hosts (A.10)). The novelty framing in §A.2 and in the Part-A summary is removed: what is new is the *use*, not the monotonicity. |
| **R1** | Remark A.5 now cites Prop. 3.2(1)/(3) + Rem. 3.6 as the known obstruction, and states the missing piece as **(A.5′)** with its two proved endpoint values. |
| **R2** | Theorem A.1 no longer asserts $T_q(a,h)\to a^h$; that clause is **Remark A.1′**, quoted as `third_strip.md` Prop. 5.3 **[PARTIAL]**. Status table row split. |
| **R3** | Prop. A.2 attributed to `third_strip.md` Prop. 5.2; only the $\psi_0$-uniqueness is claimed as added; a caveat records that $q=0\notin\mathcal W$, so $T_0$ belongs to an *extension*, and that the limit statement (not the value) is the hard one. |
| **R4** | Thm. A.11(3)'s integer clause now carries the self-contained $f_{p,a}\to f_{0,a}$ locally-uniform argument (no Koenigs uniformity, no Prop. 5.3); the real-height clause is stated as having **two** gaps. |
| **R5** | Thm. A.11(2) restricted to $\{1<a<a_+(q)\}$ on both sides; status table likewise. |
| **R6** | A.7's box carries the domain qualifier $h\in\mathbb R$ for $a>1$, $h\in\mathbb Z$ for $a<1$. |
| **R7** | New **§0** defines $\mathcal L_3$, $\mathcal L_4$, $\mathcal W$, $\mathcal I_q$, $\mathcal W_k$, $\Upsilon$, $\Omega$, $\kappa$, $\mathsf A_q$; the header pointer no longer claims `DEFINITIONS.md` §3 defines $\mathcal L_3$. The Abel function is renamed $\mathsf A_q$ (was $\Lambda$) and related to `third_strip.md` §2.4's $\alpha$; $\Lambda$ now means only `pencil.md`'s combinator. Glyph notes for $\mathcal W$ vs $W$ and for the two forms of $e_q$. |
| **R8** | Thm. A.6′ no longer claims "Steps 1, 3, 4 verbatim": the transfer reversal ($\mathsf A$ decreasing, $\Psi(a^h)>0$, boundary case $a^h\le L$) is written out. |
| **R9** | Obs. B.3 split into (1) the branch is empty inside the window, (2) the integer fold identity at $a=2$; the vacuous joining equivalence is gone. |
| **R10** | B.4 displays the $q=1$ and $q=0.5$ sets separately and states that $\mathcal L_4$ is only *located* by a grid scan; §B.1 retitled "Where $\mathcal L_4$ was found". |
| **R11** | $\mathcal O_+=[1,L]$ with $y_n\in(1,L]\subset(1,e)$; A.8's $q\in(0,1)$ carried into the status table; $\kappa'>0$ stated on $(0,e^2)$. |
| **R12** | Prop. A.3 scoped: toy family, non-monotone $\lambda$ by construction, refutes only the general implication; the sharper monotone-$\lambda$ question is left open, and the blanket "any proof must…" is withdrawn. |
| **§5** | Both suggested attacks added as §C.0. |

## Test summary

`tests/test_higher_strip_locus.py`, run with `.venv/bin/python`, mp.dps $=30$. **The referee
round changed no test** — every revision above is textual — so the transcript below stands as run
and was independently re-run by the referee (7/7, byte-identical group lines).

| group | what it certifies |
|---|---|
| 1 | window geometry (Thm. A.1), $T_q\to a^h$ as $q\to0^+$ for $a<1$, no such limit at $q_-(a)$ for $a>1$, and the Prop. A.3 counterexample |
| 2 | Lemma A.4 ($\Upsilon$ strictly decreasing) and Remark A.4b's ingredients ($\kappa>0$, $\kappa'>0$), and Remark A.5 in the lower window |
| 3 | Theorem A.6 / A.6′: $\operatorname{sign}(T_q(a,h)-a^h)$, both halves of the window, $q=1$ included |
| 4 | Theorem A.7 ($\mathcal L_3\cap$ regime (A)) and Theorem A.8 (integer heights, (V3′)) |
| 5 | Theorem A.9 numerics and the reduction (A.10) |
| 6 | Part B: $T^{(4)}_q$, $\mathcal L_4$, the $(2,2)$ / fold remark |
| 7 | Part B: the $k=4$ sign law |

**Run of 2026-08-27** (`.venv/bin/python tests/test_higher_strip_locus.py`, 5 m 01 s wall):

```
group 1: 30 window-geometry checks; a<1: |T_q - a^h| -> 0 (worst 0.000545 at q=1e-4); a>1:
         |T_q - a^h| >= 0.0122 at the parabolic end q -> q_-(a)+; the Prop A.3 counterexample
         has equal endpoints and nonzero velocity off s=1/2
group 2: Upsilon strictly decreasing on (0,L) at 6 upper-window points (228 consecutive
         comparisons, kappa>0 and kappa'>0 throughout); lower window: 3/3 samples show Upsilon
         NON-monotone yet Upsilon<ln a past t_*, asymptote ln(Phi_q(a)/(1-q))<ln a confirmed
group 3: sign(T_q(a,h) - a^h) matches the theorem at 109 upper-window samples (PROVED region,
         incl. q=1 i.e. a^h vs a^^h) and 60 lower-window samples (NUMERICAL), 0 mismatches
group 4: 236 (a,h) scans confirm L_3 cap regime(A) is exactly {h=0,1,a=1}; the 4 nontrivial
         branches a_2..a_5 = 2.0, 1.825455, 1.7221919, 1.6553909 all exceed e^{1/e};
         66 integer-height samples confirm sign D_n = sign(y_n - a^n) = sign(1-a), n>=2
group 5: sign d_qT = sign(T - a^h) at 63 real-height samples, 0 mismatches; the reduction
         "d_q Upsilon single-crossing (+ -> -)" verified at 3 (q,a) on a 29-point grid of (0,L)
group 6: 176 (q,a,y) scans give L_4 cap window = {y=0} u {y=1} with sign(T4 - a^^y) = + on (0,1),
         - off [0,1]; the y=2 branch of L_4 is a=2 (2^^2 = 4 = 2[5]2), and 2 > e^{1/e} > a_+(q)
         for every q, so it is outside the window; (p_1, lam_5) = (0.5,1.15): 1.170608, 0.1172826;
         (1,1.2): 1.215796, 0.06206815; (1,1.3): 1.349687, 0.1185055; (1,1.42): 1.561435, 0.2142685
group 7: 50 fourth-strip samples (5 (q,a) x 8 heights + 2 stationary heights each),
         sign d_q T4 = sign(T4 - a^^y) with 0 mismatches; smallest |d_q T4| seen = 0.002909

higher_strip_locus: 7/7 groups passed, 0 failures
```
