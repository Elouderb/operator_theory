# Referee report (round 2, adversarial): `complex_rank.md` §5.4′ and its certificate

**Referee:** `opus-referee-c2` (card 8e19ac50).  **Date:** 2026-08-26.
**Target:** `theorems/complex_rank.md` §5.4′ (Lem. 5.6c, Def. 5.6d, Lem. 5.6e, Prop. 5.6f, Thm. 5.6g,
Rem. 5.6h), `scratch/complex_rank_c2_certificate.py`, `tests/test_complex_rank.py` group 9, and the
label edits in `complex_rank.md`, `RESULTS.md`, `OPEN.md`.
**Method:** independent re-derivation of every algebraic step by hand; independent numerics with
`mpmath` at 40–60 dps (dense scans, numerical differentiation) and with `python-flint arb` balls;
re-run of the certificate and of test group 9 (both backends); `git diff` audit of the theorem file.
**Nothing in the theorem file was edited by this referee.**

## Verdict in one line

The mathematics is **sound and the count is right**; there is **one genuine defect** — the numerical
constant in Lemma 5.6e (T1) is not delivered by its own proof (arithmetic rounded the wrong way) —
and a handful of cosmetic/rigor nits. With the (T1) constant repaired, **"exactly two $C^2$ points"
is citable as PROVED (computer-assisted)**.

---

## 1. The branch algebra (Prop. 5.6a, Lem. 5.6c) — **HOLDS**

| claim | check | status |
|---|---|---|
| $Q_a(b)=a(3a-1)b^2-a(a+4)b+2$ equals $b^2(3a^2-a)-b(a^2+4a)+2$ | identical after factoring | HOLDS |
| $p(p-s)=-2(p-1)^2\iff 3p^2-ps-4p+2=0$ | $p^2-ps+2p^2-4p+2$ ✓ | HOLDS |
| $\Delta=(a^2+4a)^2-8(3a^2-a)=a^4+8a^3-8a^2+8a=a\,P(a)$ | expanded by hand ✓ | HOLDS |
| $P(a)-8(1-a+a^2)=a^3$; $P=a^3+8\bigl((a-\tfrac12)^2+\tfrac34\bigr)\ge6$ | $8(a^2-a+1)=8(a-\tfrac12)^2+6$ ✓; $\min=6+\tfrac18\cdot\ldots$ at $a=\tfrac12$, $P(\tfrac12)=6.125$ | HOLDS |
| $b_-=\dfrac{(a^2+4a)-\sqrt\Delta}{2a(3a-1)}=\dfrac{4}{a^2+4a+\sqrt\Delta}$ | numerator rationalises to $(a^2+4a)^2-\Delta=8a(3a-1)$ ✓ | HOLDS |
| $b_-(1/3)=18/13$ (degree drop) | $\sqrt{\Delta(1/3)}=13/9$, $b_-=4/(26/9)=18/13$ ✓; $Q_{1/3}=-\tfrac{13}9b+2$ ✓ | HOLDS |
| $b_+>0$ exactly on $(\tfrac13,\infty)$; $b_+<0$ for $a<\tfrac13$ | product $2/(a(3a-1))<0$ and $\sqrt\Delta>a^2+4a$ there ⟹ the "+" root is the negative one ✓ | HOLDS |
| $\sqrt\Delta\le a^2+4a\iff a\ge\tfrac13$; $\sqrt\Delta\ge a^2$ always | reduce to $8a\le24a^2$ and $8a(a^2-a+1)\ge0$ ✓ | HOLDS |
| $\tfrac2{a^2+4a}\le b_-\le\tfrac2{a^2+2a}$ ($a\ge\tfrac13$); $b_-\ge\tfrac4{a^2+4a+2\sqrt{2a}}$ and $b_-\le\sqrt{\tfrac2{a(1-a)}}$ ($a\le\tfrac45$) | all four re-derived; verified numerically on a 4000-point grid $a\in[0.003,12]$ (no violation) | HOLDS |
| $b_+\ge\frac{a+4}{2(3a-1)}$ on $(\tfrac13,\infty)$ | drop $\sqrt\Delta\ge0$ ✓ | HOLDS |

Cross-check: for $a\in\{0.05,0.2,\tfrac13,0.34,0.5,1,2,7,50\}$ the rationalised $b_-$ and the raw
quotient agree to $10^{-54}$ and both satisfy $Q_a(b)=0$ to $10^{-60}$; $b_-(\tfrac12)=1$, $b_+(2)=1$,
$b_-(1)=\tfrac12$, $b_+(1)=2$ — all as Def. 5.6d asserts, and $g_-(1)=\ln2+\tfrac12$, $g_+(1)=2-\ln2$,
$g_-(\tfrac12)=\tfrac12$, $g_+(2)=2$ confirmed.

**Cosmetic nit (not a defect).** Lem. 5.6c(2) calls $b_-$ "the lower branch"; for $a<\tfrac13$ it is the
*larger* root (the other root is negative). The statement proved is still correct; suggest "the
rationalised branch" or a parenthetical.

## 2. Is $g_\pm$ exactly the residual $\Gamma$/$C^2$ condition? — **HOLDS**

Re-derived from §5.2–5.3 without looking at §5.4′: $c_1=p(p-s)=L_u$, $d_1=\lambda=(b-1)\ln a-\ln b=R_v$,
$c_2=c_1(p-1)+\tfrac{c_1^2}{2p}$, $d_2=\tfrac{\lambda(p-1)}p$. Then $c_1=d_1$ and $c_2=d_2$ give
$\lambda\bigl[(p-1)(1-\tfrac1p)+\tfrac\lambda{2p}\bigr]=\tfrac{\lambda}{2p}\bigl[2(p-1)^2+\lambda\bigr]=0$
(using $p>0$) — exactly Thm. 5.5, no dropped factor. On the second alternative the two conditions are
$L_u=-2(p-1)^2$ (algebraic, $Q_a(b)=0$) **and** $\lambda=-2(p-1)^2$; the latter is
$(b-1)\ln a-\ln b+2(ab-1)^2=0$, i.e. $g_\pm=0$ **with the sign convention as printed**. The pair
$\{L_u=-2(p-1)^2,\ \lambda=-2(p-1)^2\}$ is equivalent to $\{L_u=R_v,\ \lambda=-2(p-1)^2\}$, so nothing is
lost or gained. Def. 5.6d's "$g_\pm$ is also $R_v-L_u$ restricted to the branch" is correct **on the
branch** (where $L_u=-2(p-1)^2$), which is how it is used.

Also verified: at $(a_2,b_2)$, $L_u=R_v=-2(p-1)^2=-0.55982590134107604531$ to 20 digits (matches the
boxed value of Thm. 5.5), $p_2=0.4709319980659026638207337$, and Thm. 5.6's
$c_3=\tfrac{4v^5(2p+1)}{3p^2}=-0.48394791910445768727$ (matches). $Q_2(2)=18$ (matches).

## 3. Lemma 5.6e — the four hand thresholds

### (T1) $g_-\le-\tfrac{119}{50}$ on $(0,\tfrac18]$ — **BROKEN AS WRITTEN (statement true, proof short by $8.5\cdot10^{-4}$)** — must fix

Every structural step is right:

* $b_-\ge 4/(a^2+4a+2\sqrt{2a})$ needs $P\le8\iff a^2+8a\le8$, true for $a\le\tfrac45$ (root $\sqrt{24}-4=0.8990$) ✓;
  the right side is decreasing, so on $(0,\tfrac18]$ it is minimised at $a=\tfrac18$:
  $4/(\tfrac1{64}+\tfrac12+1)=\tfrac{256}{97}=2.639175\ldots$ ✓, $b_--1\ge\tfrac{159}{97}=1.6391752\ldots$ ✓.
* $\ln a\le-\ln8$ and $b_--1>0$ ⟹ $(b_--1)\ln a\le-\tfrac{159}{97}\ln 8$ ✓.
* $-\ln b_-\le-\ln\tfrac{256}{97}=-0.9704664\ldots$ ✓.
* $p=ab_-\le\sqrt{2a/(1-a)}\le\sqrt{2/7}<1$ (from $P\ge8(1-a)$) ✓, so $0<(p-1)^2<1$, $2(p-1)^2<2$ ✓.

The arithmetic is where it fails. **Two separate slips, one fatal:**

1. *(recoverable)* the printed intermediate "$(b_--1)\ln a\le-1.6391\ln 8<-3.4085$" is **false**:
   $1.6391\ln8=3.4084126\ldots$, i.e. $-3.4084126>-3.4085$. Truncating $\tfrac{159}{97}$ to $1.6391$
   throws away exactly enough. Keeping the fraction repairs it:
   $\tfrac{159}{97}\ln8=3.40856912\ldots$, so $(b_--1)\ln a<-3.4085$ ✓.
2. *(fatal to the stated constant)* the final sum is
   $$-\tfrac{159}{97}\ln8-\ln\tfrac{256}{97}+2=-3.40856912-0.97046647+2=\boxed{-2.37903559\ldots}$$
   which is **$>-2.38=-\tfrac{119}{50}$**. The proof therefore does **not** establish
   $g_-\le-\tfrac{119}{50}$. (Even the text's own rounded numbers give $-3.4085-0.9704+2=-2.3789$,
   and "$-2.3789<-2.38$" is false as printed.) Note the author's own card log (comment 282) says
   "$\le-2.379$" — the write-up rounded it the wrong way to $-2.38$.

**The statement is nonetheless true**: a 20 000-point log scan of $(10^{-12},\tfrac18]$ at 50 dps gives
$\sup g_-=g_-(\tfrac18)=-3.76350189748\ldots$ and $g_-\to-\infty$ as $a\to0^+$ (indeed
$b_-\sim\sqrt{2/a}$, $p\sim\sqrt{2a}\to0$, so $g_-\sim\sqrt{2/a}\,\ln a$). Only the *proof's* constant
is wrong.

**Fix (choose one):**
* **(preferred, minimal)** state **(T1)** as $g_-(a)\le-\tfrac{237}{100}<0$ on $(0,\tfrac18]$ and end the
  proof with "$-\tfrac{159}{97}\ln8-\ln\tfrac{256}{97}+2<-2.379<-2.37$". Downstream (Thm. 5.6g) only the
  **sign** is used, so nothing else changes.
* or keep $-\tfrac{119}{50}$ and split the range (e.g. $a\le\tfrac1{100}$ where $(b_--1)\ln a<-30$, and
  $[\tfrac1{100},\tfrac18]$ where $p\ge\tfrac{a\cdot 4}{a^2+4a+2\sqrt{2a}}$ gives a usable lower bound on
  $p$ and hence $2(p-1)^2\le2(1-p)^2<2-0.3$). More work, no benefit.
* Also repair the intermediate "$-1.6391\ln8$" to "$-\tfrac{159}{97}\ln8$" either way.

### (T2) $g_-\ge\ln\tfrac a2\ge\ln\tfrac32$ on $[3,\infty)$ — **HOLDS**
$b_-\le\tfrac2{a^2+2a}\le\tfrac2{15}<1$ (needs $a\ge\tfrac13$ ✓); $b_->0$, $\ln a>0$ ⟹
$(b_--1)\ln a\ge-\ln a$; $-\ln b_-\ge\ln\tfrac{a^2+2a}2\ge\ln\tfrac{a^2}2$; $2(p-1)^2\ge0$. Sum
$=\ln\tfrac{a^2}{2a}=\ln\tfrac a2$ ✓. Endpoint $a=3$ included, $\ln\tfrac32>0$ ✓. Scan on $[3,10^8]$:
$\min=2.147$ at $a=3$, no sign change ✓.

### (T3) $g_+\ge\tfrac45$ on $(\tfrac13,\tfrac25]$ — **HOLDS**
$\frac{a+4}{2(3a-1)}$ is decreasing ($\frac{d}{da}\frac{a+4}{3a-1}=\frac{-13}{(3a-1)^2}$) so $\ge11$ at
$a=\tfrac25$ ✓ (endpoint attained, hence $b_+\ge11$ on the closed right end). $\ln a\ge-\ln3$,
$b_+-1>0$, $ab_+-1\ge\tfrac{b_+}3-1>0$ (squaring is monotone here) ⟹ $g_+\ge\varphi(b_+)$ with
$\varphi(b)=2(\tfrac b3-1)^2-(b-1)\ln3-\ln b$. $\varphi(11)=\tfrac{128}9-10\ln3-\ln11=0.8382045\ldots>0.838$ ✓
(tight but true); $\varphi'(b)=\tfrac49(b-3)-\ln3-\tfrac1b$, $\varphi'(11)=2.36603\ldots>2.3$ ✓ and
$\varphi'$ increasing ⟹ $\varphi\ge0.838>\tfrac45$ on $[11,\infty)$ ✓. Independent check: on
$(\tfrac13+10^{-14},0.4]$, $\min g_+=85.97$ at $a=0.4$ — the bound is very lossy but valid.

### (T4) $g_+\ge2(\tfrac a3-1)^2-\ln a\ge2-\ln6>\tfrac15$ on $[6,\infty)$ — **HOLDS**
$Q_a(1)=2a^2-5a+2=(2a-1)(a-2)>0$ ✓ and $Q_a(\tfrac13)=2-\tfrac{13a}9<0$ for $a>\tfrac{18}{13}$ ✓, so with
$A_2>0$: $b_-<\tfrac13<b_+$, and $Q_a(1)>0$ with $1>\tfrac13$ forces $b_+<1$ ✓. Then $(b_+-1)\ln a>-\ln a$,
$-\ln b_+>0$, $p>\tfrac a3\ge2$ ⟹ the bound ✓. $2-\ln6=0.20824>0.2$ ✓; derivative
$\tfrac43(\tfrac a3-1)-\tfrac1a>0$ at $a\ge6$ and increasing ✓. Scan on $[6,10^8]$: $\min=10.52$ ✓.

**Coverage is complete**: $\operatorname{dom}g_-=(0,\tfrac18]\cup[\tfrac18,0.36]\cup W\cup[0.37,3]\cup[3,\infty)$
and $\operatorname{dom}g_+=(\tfrac13,\tfrac25]\cup[\tfrac25,6]\cup[6,\infty)$ — no gap, endpoints shared
(closed on both sides), no half-open hole at $a=\tfrac13$ (excluded from $\operatorname{dom}g_+$
legitimately: $b_+$ does not exist there, and the degenerate root is $b_-(\tfrac13)$, covered).

## 4. The certificate (`scratch/complex_rank_c2_certificate.py`, Prop. 5.6f) — **HOLDS**

**Re-ran it** (`.venv/bin/python scratch/complex_rank_c2_certificate.py`, 0.01 s). Output reproduces the
§5.4′ table *exactly*: `g+ on [2/5,6]` 57 intervals / depth 8; `g- on [1/8,0.36]` 8 / 6;
`g- on [0.37,3]` 12 / 9; total 77; $g_-(0.36)=-0.016810218\ldots$, $g_-(0.37)=+0.033925450\ldots$;
$a_2\in[\ldots]\pm6.18\mathrm e{-36}$ (paper says $6.2\mathrm e{-36}$ — rounded outward ✓),
$b_2\pm4.44\mathrm e{-35}$ (paper $4.5$ ✓), $p_2\pm1.77\mathrm e{-35}$ (paper $1.8$ ✓).

**Rigor audit — no float leak found.**
* Interval endpoints are `fractions.Fraction` → `fmpq` → `arb` (`pt`), exact; `ball(lo,hi)=pt(lo).union(pt(hi))`
  is a true enclosure of $[lo,hi]$. Bisection midpoints `(l+h)/2` are exact rationals. Every constant is a
  Python `int` or `arb(4)` — no decimal literal, no `float`, anywhere on the computational path
  (`float(...)` occurs only inside `print`/error strings).
* $\sqrt\Delta$ is built as `(a*P(a)).sqrt()` on a ball — arb's `sqrt` is rigorous and the ball
  $a\cdot P(a)$ is bounded away from $0$ on every region used, so no spurious wide result.
* The sign predicates `positive/negative` are `x.lower()>0` / `x.upper()<0` on arb. Verified they are
  rigorous: for the straddling ball `arb(0,1)` both return `False` (checked directly).
* `certify_nonzero` **raises** at `MAXDEP` instead of accepting; leaves are counted only when the sign is
  certified. There is no silent-accept path.
* `bisect_root` asserts certified signs at both ends before bisecting and only ever replaces an endpoint
  with a midpoint of certified sign ⟹ the final $[lo,hi]$ rigorously brackets a root; uniqueness comes
  from the separate $g_-'>0$ certificate. Width $7.7\cdot10^{-36}\approx0.01/2^{110}$ ✓ consistent with
  "110 bisections".

**Monotonicity certificate on $W=[0.36,0.37]$ — HOLDS, and the paper's interval is honest.**
I re-derived $b_-'=-4E'/E^2$, $E=a^2+4a+\sqrt\Delta$, $E'=2a+4+\frac{D'}{2\sqrt\Delta}$ with
$D'=P+aP'=4a^3+24a^2-16a+8$ (matches the text and `dP` in the code), and
$g_-'=b_-'\ln a+\frac{b_--1}{a}-\frac{b_-'}{b_-}+4(ab_--1)(b_-+ab_-')$ (matches `dg_minus`). Checked
against `mpmath.diff` at $a\in\{0.2,0.36,a_2,0.37,1,2.5\}$: agreement to all 25 printed digits.
The arb enclosure at 256 bits is $g_-'|_W\subseteq[4.6403502,5.5228703]$; the printed ball is
`[5e+0 +/- 0.523]`, so the paper's "$\subseteq[4.47,5.53]$" is a valid (if slightly coarse) reading —
I verified `lower > 4.47` and `upper < 5.53` directly. The **true** range on $W$ is $[4.9272,5.2243]$.
Positivity on all of $W$ is certified in one ball; combined with the certified endpoint signs, $g_-$ has
exactly one zero in $W$ ✓.

**Hunt for a missed sign change — none found.** Independent `mpmath` scans at 50 dps, 20 000 points each
(the certificate was *not* used):

| region | min | max | sign changes |
|---|---|---|---|
| $g_-$, $(10^{-12},\tfrac18]$ log-spaced | $-3.9\cdot10^{7}$ | $-3.7635$ | none |
| $g_-$, $[\tfrac18,0.36]$ | $-3.7635$ | $-0.0168102$ | none |
| $g_-$, $[0.36,0.37]$ | $-0.0168102$ | $+0.0339255$ | **one**, at $0.363249$ |
| $g_-$, $[0.37,3]$ | $+0.0339255$ | $+2.1474$ | none |
| $g_-$, $[3,10^8]$ log | $+2.1474$ | $+19.73$ | none |
| $g_+$, $(\tfrac13+10^{-14},0.4]$ | $+85.97$ | $+1.0\cdot10^{28}$ | none |
| $g_+$, $[\tfrac25,6]$ | $+1.29709$ (at $a=1.0629$) | $+85.97$ | none |
| $g_+$, $[6,10^8]$ log | $+10.52$ | $+2.2\cdot10^{15}$ | none |

The two places a root could plausibly hide — $g_+$ as $a\downarrow\tfrac13$ (where $b_+\uparrow\infty$)
and $g_-$ in $(\tfrac18,0.36)$ — are both far from zero ($10^{28}$ and $\le-0.0168$ respectively). The
smallest positive margin anywhere on $\operatorname{dom}g_+$ is $1.297$ at $a\approx1.063$, which is why
the $[\tfrac25,6]$ certification needs only depth 8.

## 5. The conclusion (Thm. 5.6g) — **HOLDS**

* Split into $\{\lambda=0,c_1=0\}\sqcup\{\lambda=-2(p-1)^2,c_1=\lambda\}$: exhaustive by Thm. 5.5 ✓.
* First alternative $\Rightarrow p=s$ and $a^b=ab$ $\Rightarrow\{(2,2)\}$ by Thm. 5.7 = `rank_velocity.md`
  Lem. 2.5 **[CITED]**, re-verified by group 8. ✓
* Solution set of $Q_a(b)=0$ in the open quadrant $=\operatorname{graph}(b_-)|_{(0,\infty)}\cup
  \operatorname{graph}(b_+)|_{(\tfrac13,\infty)}$, including the $a=\tfrac13$ degree drop ✓ (Lem. 5.6c(2),(3)).
* Disjointness: $Q_2(2)=2\cdot5\cdot4-2\cdot6\cdot2+2=18\ne0$ ✓ (verified), so $(2,2)$ is not on the
  algebraic branch; and $\lambda=-0.5598\ne0$ at $(a_2,b_2)$ ✓. The branches themselves never meet since
  $\Delta>0$ everywhere ✓. A cleaner one-line alternative that also works: $\lambda=0$ and
  $\lambda=-2(p-1)^2$ together force $p=1$, and $p=4$ at $(2,2)$, $p=0.4709$ at $(a_2,b_2)$.
* Therefore exactly $1+1=2$ points ✓. **No circularity**: Thm. 5.6 ($C^3\iff C^\omega\iff(2,2)$) is
  independent of the count, as §5.4′ itself notes.

## 6. Test group 9 and the label edits

**Group 9 runs and passes**, `.venv/bin/python tests/test_complex_rank.py t09`:
`PASS group 9 [python-flint arb, 128 bits]: … 57+8+12 intervals (max depth 9); a2 in
[0.3632487581858842066659, 0.3632487581858842066746], b2 in [1.296444894726698647284,
1.296444894726698647313]`. I also **forced the `mpmath.iv` fallback** by blocking the `flint` import:
it passes too (`37+7+9` intervals, depth 8) — so the claimed fallback is real, not decorative, and two
independent interval backends agree on the enclosure. Group 9 is honest about what it re-runs
(a *reduced* certificate: 128 bits, depth ≤28, 60 bisections) and Rem. 5.6h says so.

Nits in group 9 (none affect validity):
* the "(T1)" spot-check certifies only $[10^{-3},\tfrac18]$, "(T2)" only $[3,10^3]$, "(T4)" only
  $[6,10^3]$ — the unbounded/near-zero parts of the tails are **purely analytic** and therefore rest on
  Lem. 5.6e alone. Since (T1)'s printed constant is wrong (§3 above), that repair is load-bearing for
  the region $(0,10^{-3})$, which nothing else covers.
* `_lo/_hi` go through `arb.str(28, radius=False)`, i.e. round-to-nearest decimal, not outward rounding.
  Here it is harmless (the rounding error $\sim10^{-29}$ is $10^{8}$ times smaller than the $8.7\cdot10^{-21}$
  enclosure width, and a narrowed interval makes the assertion *stricter*), but it is a rigor smell if
  anyone later tightens the bisection count.
* pre-existing driver artifact, not this agent's: running a single group still prints
  "9/9 groups passed", because `main()` reports `len(GROUPS)-len(fails)` regardless of the filter. The
  card's END claim "9/9 groups passed (~35 min)" is therefore **not independently verifiable from the
  printed string** — I verified groups 7–9's subject matter by other means but did not re-run the ~35 min
  suite. Recommend fixing the driver to count only the groups it actually ran.

**Label edits — consistent and honest.** `git diff` of `theorems/complex_rank.md` shows 11 hunks:
§0 (S3) point count → `[PROVED (computer-assisted)]` with a §5.4′ pointer; Thm. 5.5 header and the
sentence that used to say "a global grid scan … finds"; Cor. 5.6b marked "superseded by §5.4′";
"What would make this a proof" → "…— carried out in §5.4′ below"; the 64-line §5.4′ insert; Cor. 5.12;
two §6.0 map rows (Thm. 5.5/5.6g and Prop. 5.6a/§5.4′) plus the Thm. 5.11–5.12 row; §6.1's first
`[OPEN]` → `[CLOSED — §5.4′]` with the two-component question of $\Gamma$ split out as the sole
remaining `[OPEN]`; §6.2 reproduction lines ("all 9 groups", new certificate line). **No statement was
weakened, strengthened, or silently altered**; the retained `[NUMERICAL]` on Thm. 5.4's component count
is correct and is explicitly the only one left in §5.
`RESULTS.md` rows 498/500/505 and `OPEN.md` §6.14 (lines 345–353) carry the same labels and the same
enclosure digits — consistent. (Both files are untracked in git, so they show no diff; I read them.)

**Out-of-scope edits: none attributable to this agent.** The theorem-file diff contains two hunks
unrelated to §5.4′ — the `theorems/DEFINITIONS.md` notation pointer at the top, and the Corless et al.
eq. (4.20) "corrected form / typographical error" note in §2.2. Both reference files
(`theorems/DEFINITIONS.md`, `literature/citation_verification.md`) whose mtimes (19:26, 19:10) precede
this card's work window (20:45–20:53), and neither is claimed in the card log. Conclusion: pre-existing
working-tree changes from earlier cards, **not** scope creep here. (Attribution is by mtime + card log,
not by git, since the working tree is dirty; flagging for the lead's awareness only.)

---

## Must-fix list

1. **[MUST FIX — Lem. 5.6e (T1), `complex_rank.md` line 875 (statement) and line 880 (proof)]**
   The stated constant $-\tfrac{119}{50}$ is not delivered: the chain yields $-2.379036$, and the printed
   intermediate $-1.6391\ln8<-3.4085$ is itself false. Replace the statement's $-\tfrac{119}{50}$ by
   $-\tfrac{237}{100}$ and the proof's last line by
   "$g_-<-\tfrac{159}{97}\ln8-\ln\tfrac{256}{97}+2<-2.379<-2.37$", also replacing "$-1.6391\ln8$" by
   "$-\tfrac{159}{97}\ln8$". Nothing downstream changes (Thm. 5.6g uses only $g_-<0$).
2. **[SHOULD FIX — Lem. 5.6c(2), line 860]** "the lower branch" is the *larger* root for $a<\tfrac13$;
   reword to "the rationalised branch $b_-$" or add "(for $a<\tfrac13$ it is the only positive root)".
3. **[SHOULD FIX — test driver, `tests/test_complex_rank.py` `main()`]** report the number of groups
   *actually run*, so a filtered run cannot print "9/9 groups passed".
4. **[NICE TO HAVE — Prop. 5.6f]** state the derivative enclosure as the certificate actually computes
   it, $g_-'|_W\subseteq[4.64,5.53]$, rather than the coarser $[4.47,5.53]$ read off the printed ball;
   and mention that the certificate's own guarantee is $\min_W g_-'\ge4.64$.
5. **[NICE TO HAVE — group 9]** use outward rounding (or compare arb-to-arb) instead of
   `arb.str(28, radius=False)` when converting the enclosure endpoints to `mpf`.

## Verdict

**"The corner is $C^2$ at exactly two points of $(0,\infty)^2$, $(2,2)$ and $(a_2,b_2)$" is citable as
PROVED (computer-assisted)** — after must-fix #1, which is a one-line constant change and does not
touch the logic. Specifically:

* the reduction to one variable on two explicit algebraic branches is **fully analytic and correct**;
* the four tails are **correct analytic arguments**; (T2)(T3)(T4) are verified as printed, (T1) is a
  true statement with an off-by-$8.5\cdot10^{-4}$ constant in its own proof;
* the compact middles and the root window are covered by a **genuinely rigorous** arb-ball certificate
  with no float leak, no silent-accept path, complete region coverage, and a monotonicity certificate
  that I re-derived symbolically and re-verified;
* independent high-precision scans and an independent interval backend (`mpmath.iv`) find **no**
  additional sign change anywhere on either domain;
* the labels in `complex_rank.md`, `RESULTS.md` and `OPEN.md` match what was actually proved, and the
  one remaining `[NUMERICAL]` claim in §5 (the component count of $\Gamma$) is correctly retained.

*Referee note:* I did **not** re-run the full ~35 min suite; groups 7–9's subject matter was checked by
independent computation instead.
