# Referee report — `theorems/higher_strip_locus.md`

**Card** `dd1180f1`. **Referee** `referee-locus3`, 2026-08-27. **Under review:** 573 lines,
Parts A (third strip) and B (fourth strip), plus `tests/test_higher_strip_locus.py` (434 lines)
and the one-line `tests/run_all.py` registration.

**Verdict: ACCEPT WITH REVISIONS.** I found **no false theorem**. Every statement carrying a
**[PROVED]** label is, as a mathematical assertion about its stated objects, true, and I
re-derived each proof line by line. What the file has instead are **four defects of labelling,
attribution and domain**, one of them serious enough that the paper's headline ("a new key
lemma") is not sustainable in its present form:

| # | severity | defect |
|---|---|---|
| **R1** | **major** | **Lemma A.4 — the "key lemma" — is a three-line corollary of `third_strip_order.md` Thm. 3.1, which the file never cites.** The cocycle/pullback machinery (A.4a, A.4b, (A.1), (A.2)) is correct but redundant. |
| **R2** | **major** | Thm. A.1 is labelled **[PROVED]** but its statement (1) asserts $T_q(a,h)\to a^h$ as $q\to0^+$, which is `third_strip.md` Prop. 5.3, explicitly **PARTIAL/NUMERICAL** there. The proof supplied proves only the $Q(a)$ description and the $\lambda,L$ boundary rows. |
| **R3** | medium | Prop. A.2 restates `third_strip.md` Prop. 5.2's final sentence verbatim, uncited, and is billed as new. |
| **R4** | medium | Thm. A.11(3)'s **[PROVED]** integer-height clause silently uses continuity of $q\mapsto T_q$ at $q=0^+$ (i.e. R2). It *is* elementary at integer heights — but that argument is not in the file. |
| **R5** | medium | Thm. A.11(2): hypothesis and left side live on $1<a<a_+(q)$; the right side is written $\mathcal L_3\cap$ regime (A), which includes the lower window and $a=1$. |
| R6–R12 | minor | see §4. |

Everything numerical reproduces. The suite runs **7/7 groups, 0 failures** in ~5 min with
`.venv/bin/python`, output identical to the run logged in the file. `tests/run_all.py` carries
exactly one added line (`"test_higher_strip_locus.py",  # 301 s` in `SLOW`) — confirmed by
`git diff`; no other theorem file, `paper*/` or `lean/` is touched.

---

## 1. R1 (major) — the key lemma is already in the repository

`theorems/third_strip_order.md` Lemma 3.0 + Theorem 3.1 (both **[PROVED]**; $q\in(0,1)$, and
$q=1$ by its §7.2, "$m\ge1$ there, by Theorem 3.1") give, for $1<a<a_+(q)$,
$$\eta(y)<0\quad\text{and}\quad \eta'(y)\ \ge\ 1+\frac{f''}{f'}|\eta|\ >\ 1\qquad\text{on }(0,L),
\qquad \eta:=\psi/\psi' .$$
The reviewed file's $\Upsilon$ is *literally* $\ell\eta/z$ with $\ell=\ln\lambda<0$
(`DEFINITIONS.md` §7.3–§7.4: $V_a=\ell\eta$). Hence
$$\Upsilon'(z)=\ell\,\frac{\eta'(z)\,z-\eta(z)}{z^{2}},\qquad
\eta'>1>0,\ \eta<0,\ z>0\ \Longrightarrow\ \eta'z-\eta>0\ \Longrightarrow\ \Upsilon'(z)<0 .$$
That is **all** of Lemma A.4, on exactly the stated domain $q\in(0,1]$, $1<a<a_+(q)$.
Numerically re-verified (my `scratch/ref_hsl_6.py`, 25 dps) at $(q,a)=(0.5,1.12),(0.9,1.3),(1,1.4)$
on $z/L\in\{10^{-3},0.05,0.2,0.5,0.8,0.95,0.999\}$: $\eta<0$, $\eta'\in(1.001,3.19)$,
$\eta'z-\eta\in(1.38,3.79)$ throughout.

This does **not** invalidate anything. Lemmas A.4a/A.4b are correct and independently
checkable — I verified the algebra of A.4b in full ($zf'(z)/f(z)=\kappa(f(z))$ from
$\Phi_q(f(z))=z\Phi_q(a)$; $\kappa(L)=\Phi_q(L)/(L\Phi_q'(L))=\lambda$ is `DEFINITIONS.md` §7.1;
and $D^2\kappa'=q[q/w+(1-q)(2-\ln w)]$, so in fact $\kappa'>0$ on $(0,e^2)$, **stronger** than the
$(0,e)$ claimed). Numerically $\kappa'>0$ at 199 grid points of $(0.025,4.975)$ for
$q\in\{0.2,0.5,0.9,1\}$. And the pullback (A.1)–(A.2) with the base step $\Omega'\to-\infty$ at $L$
is a valid argument. But the file must (i) cite `third_strip_order.md` Thm. 3.1 and give the
three-line proof as *the* proof, (ii) demote the cocycle argument to a remark (it is still worth
keeping: $\kappa$ is a genuinely new object and (A.1) is the natural home for the $\partial_q$
linearisation (A.10)), and (iii) drop the framing "That single lemma delivers the entire sandwich
half" / "a completely different reason" in the Part A summary, which currently reads as a novelty
claim over a result the repository already had.

**The same correction improves Remark A.5.** The lower-window failure is not a fresh discovery
either: `third_strip_order.md` Prop. 3.2(1) gives $\eta>0$, $\eta'<1$ on $(L,\infty)$, and
Prop. 3.2(3) + Rem. 3.6 record that $\eta'$ can be **negative** there ($m<0$ at
$(q,a)=(0.99,0.999)$). That is the exact known obstruction; Remark A.5 rediscovers it in the
$\Omega$-language. Moreover the "hump bound" that Remark A.5 leaves **[OPEN]** has a clean
$\eta$-form worth stating: since $\Upsilon>\ln a\iff \eta(z)/z<\ln a/\ln\lambda$, the missing
statement is exactly
$$\textbf{(A.5$'$)}\qquad z\mapsto \eta(z)/z\ \text{crosses the constant}\ \ln a/\ln\lambda\ \text{exactly once on }(L,\infty),$$
with the two proved endpoint values $\eta(L)/L=0$ and $\eta(z)/z\to\ln\!\bigl(\Phi_q(a)/(1-q)\bigr)/\ln\lambda$.

---

## 2. R2–R5 (labelling and domains)

**R2 — Theorem A.1 is [PROVED] only after amputation.** The proof given establishes:
$Q(a)=(0,q^*(a))$ for $a<1$, $(q_-(a),1]$ for $1<a<e^{1/e}$, $\varnothing$ for $a\ge e^{1/e}$,
$(0,1)$ for $a=1$; plus $\lambda\to0$, $f\to\mathrm{const}$ at $q\uparrow q^*$ and $\lambda\uparrow1$,
$L\to e$ at $q\downarrow q_-$. All of that is correct (I confirmed it numerically:
$q^*(0.5)=0.4190598$, $q^*(0.8)=0.7819040$, $q^*(0.95)=0.9487730$, each with $e_{q^*}=a$ to
$10^{-25}$ and $a_+(q^*)>1>a$ so the second constraint is indeed vacuous; $q_-(1.05)=0.1354686$,
$q_-(1.2)=0.5187289$, $q_-(1.4)=0.9271982$, with $\lambda=0.99979,0.99943,0.99869$ at
$q_-+10^{-6}$ — the **left end is parabolic, exactly as claimed**).

What is *not* proved is the clause inside statement (1): "*The left end $q\to0^+$ **is** the
classical rank-3 endpoint: $T_q(a,h)\to a^h$*". That is `third_strip.md` **Prop. 5.3, labelled
PARTIAL**, whose Rem. 5.4 spells out that both available routes (uniform Koenigs; compactness +
selection) are *not carried out*, because $L(q)\to0$ leaves every fixed compact and the
normalisation $\psi_q'(L(q))=1$ is imposed at an escaping point. **Fix:** split A.1 into
A.1 (window geometry, [PROVED], as proved) and a Remark quoting Prop. 5.3 as **[PARTIAL]**; the
status table row must not say [PROVED] for the convergence.

**R3 — Proposition A.2 is not new.** `third_strip.md` Prop. 5.2 ends: "*At $q=0$ itself:
$\Phi_0=\mathrm{id}$, $f_{0,a}(y)=ay$, $L=0$, $\lambda=a$, $\psi=\mathrm{id}$, $T_0(a,h)=a^h$.*"
That is Prop. A.2, word for word. The added value in the reviewed file is only the uniqueness
remark for $\psi_0$ and the "on the nose, not merely in a limit" reading. On that reading I also
enter a caveat: the file's own window is $\mathcal W=\{q\in(0,1],\dots\}$ and A.1(1) gives
$Q(a)=(0,q^*(a))$, **open at $0$** — so $T_0$ is a value of an *extension* of the construction to
$q=0$, not a member of the family. The extension is legitimate (at $q=0$, $f_{0,a}(y)=ay$ has
$\lambda=a\in(0,1)$, $\psi_n(z)=f^{\circ n}(z)/a^n\equiv z$, so the Koenigs limit is $\mathrm{id}$
on the nose) but the rhetorical contrast is upside-down: the *limit* statement is the hard one
(R2), and it is the one the file needs.

**R4 — Theorem A.11(3).** Its proof opens "*Constancy forces $T_q(a,h)=T_0(a,h)=a^h$ (Prop. A.2)*".
Constancy on $(0,q^*(a))$ gives $\lim_{q\to0^+}T_q(a,h)=T_q(a,h)$; identifying that limit with
$T_0(a,h)$ is precisely Prop. 5.3, i.e. R2. So as written the **[PROVED]** integer-height clause
rests on a **[PARTIAL]** input. It is repairable *at integer heights only*, and easily:
$T_q(a,n)=f_{q,a}^{\circ n}(1)$, and $\Phi_q(x)=x+q(\ln x-x)\to x$ locally uniformly on $(0,\infty)$
with $\Phi_q^{-1}(u)\to u$, so $f_{q,a}\to f_{0,a}$ and $T_q(a,n)\to a^n$ by $n$-fold composition —
no Koenigs uniformity needed. **Write that argument down**; then A.11(3)'s integer clause is
genuinely [PROVED]. Its real-height clause is [NUMERICAL] for **two** independent reasons (the
missing A.6′ *and* the missing anchor), not one as the file implies.

**R5 — Theorem A.11(2) mixes domains.** The hypothesis is (A.10) "on the upper window", the
displayed left-hand set is quantified over "$1<a<a_+(q)$ and all real $h$", and the right-hand
side is written $\mathcal L_3\cap$ regime (A) — which contains the lower window $e_q<a<1$ (where
neither (A.10) nor A.6′ is proved) and the line $a=1$. As stated the identity is therefore false
as an equality of sets over regime (A) under the stated hypothesis alone; it is true over
$\{1<a<a_+(q)\}$, where both sides equal $\{h=0\}\cup\{h=1\}$. Same correction in the status table.

---

## 3. What survives, with exact domains

Everything below I checked in full and hold to be correct.

* **Lem. A.4b (cocycle).** $\Upsilon(f(z))=\kappa(f(z))\Upsilon(z)$, $\kappa=\Phi_q/(w\Phi_q')$,
  $\kappa(L)=\lambda$, $\kappa>0\iff w>e_q$, $\kappa<1\iff w<e$, $\kappa'>0$ on $(0,e^2)$.
  New, correct, and worth keeping. **[PROVED]**, $q\in(0,1]$.
* **Lem. A.4.** $\Upsilon=V/z$ strictly decreasing on $(0,L)$, $q\in(0,1]$, $1<a<a_+(q)$.
  **[PROVED]** — but see R1 for the proof that should be given. Verified at
  $(q,a)=(0.3,1.02),(0.5,1.12),(0.7,1.2),(0.9,1.3),(1,1.4)$ on a 17-point grid of $(0,L)$ reaching
  $z=10^{-6}L$: strictly decreasing and positive every time, with $t_*\in(1,a)$ ($1.0105,1.0628,
  1.1060,1.1610,1.2109$).
* **Thm. A.6 (sandwich half).** The Abel-function argument is correct: $\Psi:=\Lambda-\Lambda_0$
  has forced zeros at $y=1,a$ (from $T_q(a,1)=a$), $\operatorname{sign}\Psi'=-\operatorname{sign}
  (\Upsilon-\ln a)$, Lemma A.4 makes $\Psi$ decrease-then-increase, Rolle puts $t_*\in(1,a)\subset(0,L)$
  (legitimate because $a<L$ on the upper window), and the transfer step is exact. Holds for
  **every** $q\in(0,1]$, **every** $1<a<a_+(q)$, **every** $h\in(h_{\min},\infty)$. **[PROVED].**
* **Cor. A.6.1** ($q=1$): for $1<a<e^{1/e}$, $a\!\uparrow\!\uparrow\!h>a^h$ on $(0,1)$, $<$ on
  $(-1,0)\cup(1,\infty)$, $=$ only at $h\in\{0,1\}$. This is a genuinely new classical statement
  and it is correct. Independently reproduced at $a=1.3$ (30 dps):
  $a\!\uparrow\!\uparrow\!h-a^h=-0.6155,-0.2160$ at $h=-0.9,-0.5$; $+0.03992,+0.04921,+0.03440$ at
  $h=0.25,0.5,0.75$; $-0.1160,-0.7507,-6.687$ at $h=1.5,3,8$. The domain caveat $h>-1$ is right
  ($h_{\min}=h_e-1$ and $h_e=0$ at $q=1$ because $e_1=1=T_1(a,0)$).
* **Thm. A.7.** Correct **and unconditional on both halves of the window** — case (ii) uses
  `rank_velocity.md` Lem. 5.6 plus $a\!\uparrow\!\uparrow\!k\in(0,1)$ for $0<a<1$, *not* A.6′, so
  there is no circularity with the lower window's [NUMERICAL] status. Good.
* **Thm. A.8.** The elementary chain is right: $a^{b-1}\le e^{(b-1)/e}<b$ on $(1,e]$ via
  $\varphi'(b)=1-e^{(b-1)/e}/e>0$ for $b<e+1$; Cor. 4.3's sandwich then gives $y_n<a\,y_{n-1}$ and
  $y_n<a^n$; and (V3$'$) $D_{n+1}=\partial_qM_q(a,y_n)+f'(y_n)D_n$ with `rank_velocity.md` Thm. 4.1
  closes the induction from $D_1=0$. **[PROVED]** for $q\in(0,1)$ (the file's own quantifier; the
  status table omits it), all of regime (A), all $n\in\mathbb N_0$.
* **Prop. A.9 / (V3$''$).** The derivation is correct and the representation is new and useful.
  I checked it against central differences at $(q,a)=(0.7,1.2)$, $\delta_q=10^{-5}$, 20-panel
  Simpson: $h=0.5$ rel. err $1.4\cdot10^{-7}$; $h=2$, $5.0\cdot10^{-5}$; $h=-0.5$, $5.0\cdot10^{-8}$;
  $h=0.9$, $8.9\cdot10^{-6}$.
* **Thm. A.9$'$.** The reduction is valid: $\mathcal J'=\partial_q\Upsilon/(z\Upsilon^2)$, (A.10)
  makes $\mathcal J$ rise-then-fall between the forced zeros $\mathcal J(1)=\mathcal J(a)=0$, and
  $V_q>0$ transfers the sign. It is close to a tautology, but it *is* a real reduction: a
  two-variable sign law in $(a,h)$ becomes a one-variable shape statement in $z$. (A.10) itself
  I confirmed independently at $(0.7,1.2)$ on a 39-point grid of $(0,L)$: exactly one flip, $+\to-$,
  at $z_*=1.1559\in(1,a)$.
* **Part B.** $\mathcal L_4$'s definition matches the $\mathcal L_k$ pattern; the harness uses
  `TS.regular_tetration(a)` for $a[4]y$ (classical tetration, $q$-independent), which is the right
  reading. I re-ran the $k=4$ sign law with my own $\psi_5$ central differences at
  $(q,a,y)=(0.5,1.15,0.5)$, $(0.7,1.2,2)$, $(0.9,1.3,-0.5)$: all three of
  $\operatorname{sign}\partial_qT^{(4)}$, $\operatorname{sign}(T^{(4)}-a\!\uparrow\!\uparrow\!y)$,
  $\operatorname{sign}(a[5]y-T^{(4)})$ agree in every case ($+,-,-$ respectively;
  $\partial_qT^{(4)}=+0.01086,-0.03417,-0.14145$). **[NUMERICAL]**, correctly labelled.

---

## 4. Minor points (R6–R12)

**R6 — A.7's box hides a domain split.** The file's own Definition of $\operatorname{Agr}_3$ says
$\mathcal L_3\cap$ regime (A) is taken "*extended to $0<a<1$ by integer heights only*", because
regular tetration does not exist in the reals for $a<1$ (multiplier $p\ln a<0$, regime (B)). The
boxed equality in A.7 does not carry that qualifier and reads as a statement about real $h$ on all
of regime (A). Put "$h\in\mathbb R$ for $a>1$, $h\in\mathbb Z$ for $a<1$" in the box.

**R7 — notation.** (i) $\Lambda$ is used twice in the same file with different meanings: in §A.1
for `pencil.md`'s $q$-independent combinator in $\Phi(c)=\Lambda(\Phi(a),\Phi(b))$, and in A.6 for
the Abel function $\int_1^y dt/V$. Rename one. (ii) The Abel function already has a repo name:
`third_strip.md` §2.4's $\alpha=\ln|\psi|/\ln\lambda$, with $\Lambda_q=\alpha-\alpha(1)$; say so.
(iii) The header points at `DEFINITIONS.md` §3 for "the loci", but §3.2 defines only
$\mathcal L_1$ and $\mathcal L_2^{\mathrm{full}}/\mathcal L_2^{+}$ — $\mathcal L_3$ lives in
`rank_velocity.md` §5.5. Cite that, and propose $\mathcal L_4$, $\mathcal W$, $\mathcal W_k$,
$\Upsilon$, $\Omega$, $\kappa$ for addition to `DEFINITIONS.md` §3/§7 (and $\Lambda$ for §12's
clash table). (iv) $\mathcal W$ (window) sits one line from Lambert $W$ in "$e_q=e^{-W(\alpha)}$";
harmless but worth a glyph note. (v) $e_q=e^{-W(\alpha_q)}$ and `third_strip.md`'s
$e_q=W(\alpha_q)/\alpha_q$ are the same number ($We^W=\alpha$) — fine, but say so once.
(vi) $\mathcal W_k$ in Conjecture B.6 is used for general $k$ without ever being defined.

**R8 — A.6′ "verbatim" is wrong.** In the lower window $V<0$ on $(L,\infty)$, so $\Lambda$ is
strictly **de**creasing and Step 4's transfer flips: $T_q(a,h)>a^h\iff\Lambda(T)<\Lambda(a^h)
\iff\Psi(a^h)>0$ (not $<0$), and the boundary case is "$a^h\le L\Rightarrow T_q>L\ge a^h$" rather
than "$a^h\ge L$". I redid it: with the single crossing assumed, the conclusion the file states is
correct ($\operatorname{sign}=\operatorname{sign}(a-1)$ on $(0,1)$, $\operatorname{sign}(1-a)$ off
$[0,1]$; spot-checked at $(q,a)=(0.4,0.58402)$ and $(0.5,0.81714)$, $h\in\{-2,-0.5,0.5,1.5,3\}$,
signs $+,+,-,+,+$ both times). But "Steps 1, 3 and 4 go through verbatim" is not true as written —
Step 4 needs the reversal spelled out.

**R9 — Obs. B.3 has a vacuous equivalence.** "*$(a,2)\in\mathcal L_4$ iff $a\!\uparrow\!\uparrow\!a
=a\!\uparrow\!\uparrow\!2$, i.e. — tetration being strictly increasing in the height — iff $a=2$*"
uses strict monotonicity of *regular* tetration, which exists only for $1<a\le e^{1/e}<2$; on that
domain the conclusion "$a=2$" is unattainable, so the equivalence is vacuous exactly where its
proof is valid, and the file then switches to the integer tower at $a=2$. Split into two claims:
(i) on $1<a\le e^{1/e}$ the $y=2$ branch is **empty**, since $a<2$ gives $a[5]2=a\!\uparrow\!\uparrow\!a
<a\!\uparrow\!\uparrow\!2=a[4]2$; (ii) at $a=2$ the integer identity $2\!\uparrow\!\uparrow\!2=4=2[5]2$
holds by the fold, outside every window. Both are true; only the joining sentence is defective.

**R10 — B.4's display over-quantifies.** The displayed set
$\{T^{(4)}_q(a,y)=a\!\uparrow\!\uparrow\!y\}\cap$ window is $\mathcal L_4$ **only at $q=1$**; at
$q=0.5$ it is the deformed agreement set. The prose says this, the display does not. Also
$\mathcal L_4$ is only ever *located*, never shown to have no further branches at
$y\notin\{0,1,2\}$ — the 176 scans are a scan, and the section heading "Where $\mathcal L_4$ is"
should say so.

**R11 — small slips.** (i) A.8(2) writes $\mathcal O_+=[1,L]\subset(1,e]$; $[1,L]\not\subset(1,e]$.
The fact used is $y_n\in(1,L]$ for $n\ge1$, which is fine. (ii) A.8 is stated for $q\in(0,1)$ but
the status table says "all of regime (A)" with no $q<1$ caveat ($\partial_q$ is one-sided at
$q=1$). (iii) The proof of A.4 asserts "$\kappa'>0$ on $(0,e)$" where its own computation gives
$(0,e^2)$ — take the stronger form, it costs nothing and leaves room at the parabolic end.

**R12 — Prop. A.3 is valid but should be scoped.** $f_s(y)=\lambda(s)y$ with
$\lambda(s)=\tfrac12+\tfrac15s(1-s)$ does refute $\operatorname{Agr}\subseteq\mathcal Z_s$ for
general Koenigs families ($\operatorname{Agr}$ is everything, $\mathcal Z_s=\{h=0\}$ for
$s\ne\tfrac12$), so the "Rolle, not stationarity" reading is right. But it is a toy family, not of
Construction-A shape, and its $\lambda$ is *non-monotone in the parameter by construction*, whereas
the real $\lambda(q,a)$ is monotone (`third_strip.md` Prop. 1.3). So it refutes the general
implication and leaves open the sharper question — "does monotonicity of $q\mapsto\lambda$ rescue
a base-locus argument?" — which the file's blanket "**Any** proof of the strip-3 statement must
therefore be an argument about the Koenigs flow itself" asserts without proof. One sentence fixes it.

---

## 5. Two suggestions for the [OPEN] items

1. **(A.10) in $\eta$-coordinates.** By R1, $\Upsilon=\ell\eta/z$, so
   $\partial_q\Upsilon=(\partial_q\ell)\eta/z+\ell\,\partial_q(\eta)/z$, and the single-crossing
   statement is one about $\partial_q(\eta/z)$ relative to $-(\partial_q\ell/\ell)(\eta/z)$.
   `third_strip_order.md` Lemma 3.0 gives the *exact telescoping* $\eta'=1-\sum_{n\ge0}\delta_n$
   with $\delta_n=(f''/f')(y_n)\eta(y_n)$, every term elementary in $(q,a)$ and sign-definite; that
   series is differentiable in $q$ term by term on compacts of $(0,L)$. This is a concrete attack on
   (A.10) that the file does not attempt, and it is strictly better placed than (A.3), which the
   file itself reports does not close (the $\Omega''$ term).
2. **The lower-window hump bound** is (A.5$'$) of §1 above: a single crossing of $\eta(z)/z$ with
   $\ln a/\ln\lambda$ on $(L,\infty)$, with both endpoint values already proved. Cite
   `third_strip_order.md` Prop. 3.2(3) and Rem. 3.6 ($m<0$ at $(0.99,0.999)$) as the known
   obstruction — it tells you the bound cannot come from $\eta'>0$ and must be a genuine
   integral/asymptotic estimate.

---

## 6. Tests, reproduction, and hygiene

* Suite rerun once, foreground, `timeout 900`: **7/7 groups, 0 failures**, ~5 min, byte-identical
  group lines to the run transcribed in the file's Test-summary section. No stale claim.
* `tests/run_all.py`: `git diff` shows **one** added line, the `SLOW` entry `# 301 s`. Correct
  placement; nothing else in the file changed.
* New files are `theorems/higher_strip_locus.md` and `tests/test_higher_strip_locus.py` only
  (both untracked); no existing theorem file, `paper*/` or `lean/` was modified.
* My own scripts: `scratch/ref_hsl_1.py` (window geometry, $\kappa'$), `ref_hsl_2.py` ($\Upsilon$
  monotone, $t_*$), `ref_hsl_3.py` (Cor. A.6.1, lower window), `ref_hsl_4.py` ((V3$''$), (A.10)),
  `ref_hsl_5.py` ($k=4$ sign law), `ref_hsl_6.py` ($\eta$, $\eta'$, R1).

## 7. Ranked fix list

1. **R1.** Cite `third_strip_order.md` Thm. 3.1; make the three-line $\eta$ argument the proof of
   Lemma A.4; demote A.4a/A.4b/(A.1)/(A.2) to a remark; remove the novelty framing in §A.2 and in
   the Part-A summary. Same for Remark A.5 (cite Prop. 3.2(3), Rem. 3.6) and add (A.5$'$).
2. **R2.** Split Theorem A.1; the $T_q\to a^h$ clause becomes a quoted **[PARTIAL]** (Prop. 5.3),
   not part of a [PROVED] theorem. Fix the status table.
3. **R4.** Write the elementary $f_{q,a}\to f_{0,a}$ argument into A.11(3) so its integer-height
   clause is self-contained; state that the real-height clause has *two* gaps.
4. **R5.** Restrict A.11(2)'s right-hand side to $\{1<a<a_+(q)\}$ (both in the theorem and the table).
5. **R3.** Attribute Prop. A.2 to `third_strip.md` Prop. 5.2; keep only the $\psi_0$-uniqueness
   remark as new; drop or invert the "on the nose, not merely in a limit" framing.
6. **R8, R9.** Fix the "verbatim" claim in A.6′ and split the Obs. B.3 equivalence.
7. **R6, R10, R11.** Domain qualifier in A.7's box; scope B.4's display to $q=1$ and label the
   scan as a scan; the three small slips.
8. **R7.** Notation: rename one $\Lambda$; relate $\Lambda_q$ to `third_strip.md` §2.4's $\alpha$;
   correct the `DEFINITIONS.md` §3 pointer for $\mathcal L_3$; define $\mathcal W_k$; propose the
   new symbols for `DEFINITIONS.md`.
9. **R12.** One sentence scoping Prop. A.3.
10. **§5.** Optional: add the two suggested attacks as labelled open routes.

*None of items 1–10 requires retracting a theorem or rerunning the suite except for cosmetic
regeneration of the transcript.*
