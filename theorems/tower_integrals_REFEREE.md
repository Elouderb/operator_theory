# Adversarial referee report — `theorems/tower_integrals.md`

**Referee:** opus-referee-integrals · **Card:** 64c03129 · **Date:** 2026-08-26 ·
**Target:** `theorems/tower_integrals.md` (646 lines), read in full; context read:
`third_superroot_transcendence.md` §2, `inverse_structure.md` §5, `self_root.md` §3,
`third_strip.md` §2. Scratch: `scratch/ref_ti_1.py` … `ref_ti_7.py`
(`.venv/bin/python`, mpmath). The theorem file was **not** edited.

**Headline.** Nothing is BROKEN. Theorem 1.10 is essentially correct but has **one genuine
logical gap** (the descent from "elementary over $\mathbb C(x)$" to "elementary over $K_N$",
never stated) and **one invalid justification** inside Lemma 1.5 at $j=1$. Every numeric
claim I re-derived independently reproduced to all printed digits. Details below.

---

## A. Verified numerics (all independent re-derivations, not reruns of the test file)

| Claim | file value | my value | verdict |
|---|---|---|---|
| $\int_0^1x^x$ (§2.1) | 0.783430510712134407059264386527 | identical, tanh–sinh 60 dps | ✔ |
| $\int_0^1x^{-x}$ (§2.1) | 1.29128599706266354040728259060 | identical (…2590 5956) | ✔ |
| Thm 2.3 series (Stirling, $k\le90,M\le220$, exact $S_2$) | 0.573121567043619582758830285084 | series **and** tanh–sinh **and** Gauss agree to 42 digits: …285083855703851221 | ✔ |
| Thm 2.3 row sizes $0.5,\,6.35\!\cdot\!10^{-2},\,8.53\!\cdot\!10^{-3},\,9.58\!\cdot\!10^{-4},\dots,4.0\!\cdot\!10^{-104}$ | — | reproduced exactly, incl. $|{\rm row}_{60}|=4.01\cdot10^{-104}$ | ✔ |
| §2.5 triple series ($n=4$) | 0.731339779891570998493721841652 | triple series = 0.7313397798915709984937218416521334 = quadrature | ✔ |
| Prop 2.2 bound $1-d_k\le k(k+1)2^{-(k+2)}$ | — | holds $k=1..9$ (e.g. $k=1$: $0.2166\le0.25$) | ✔ |
| Deformed table $q=0.25,0.5,0.75$ | 0.502925562475024156773510924072 / 0.608067918487909970346892663176 / 0.697897002735965618732791083841 | all 30 digits reproduced (tanh–sinh **and** Gauss) | ✔ |
| $D(1^-)=0.78343051071213440705926438652698$ | — | matches $\int_0^1x^x$ to 32 digits | ✔ |
| Prop 1.14 $\alpha M_q(x,x)=W(\alpha x^xe^{\alpha x^2})$ | — | agrees to 40 dps at 9 $(q,x)$ points (root-solve of $\Phi_q(m)=x\Phi_q(x)$ vs $W$) | ✔ |
| Thm 2.6 both boxed $\partial_q$ forms | — | match numerical differentiation to ≥40 digits at all 10 $(x,q)$; signs match $\operatorname{sign}((x-2)\ln x)$ | ✔ |
| O4 list, $n=2..7$ | 0.783430…, 0.573121…, 0.731339…, 0.597577…, 0.710658…, 0.608823… | all reproduced (tanh–sinh, 45 dps) | ✔ |
| §3.3 column **(C)** $q=1,a=1.3$ | $L,\lambda,\psi(1)$, $R\approx3.004$, $\int_0^{1,2,5}$, excess | all reproduced to every printed digit; $\int$ closed-form vs **independent** $T=f^{-n}(L+\lambda^{n+\tau}\psi(1))$ quadrature agree to $5\cdot10^{-52}$ | ✔ |

Note on the (C) column: my $\psi(1)$ from the limit $\lambda^{-n}(f^{\circ n}(1)-L)$ at
$n=200$, 260 dps, is $-0.42735676308831342667774893$ — the file's
$-0.4273567630883134266777489$ exactly. A naive 90-dps evaluation of that limit loses
~9 digits to cancellation; anyone re-checking must raise the precision, not the iteration count.

---

## B. Part A — the non-elementarity chain

### B.0 Thm 1.1 / Lem 1.2 (Rosenlicht 1972) — **quotation VERIFIED at source** ✔

I retrieved the paper (URL below) and text-extracted pp. 966–970. Every quoted string matches:

* **THEOREM, p. 968** (OCR, journal p. 968): *"Let F be a differential field of characteristic zero
  and a ∈ F. If the equation y'=a has a solution in some elementary differential extension field of F
  having the same subfield of constants, then there are constants c_1, ..., c_n ∈ F and elements
  u_1, ..., u_n, v ∈ F such that"* — **verbatim identical** to §1.1, including the (mildly unusual)
  "constants $c_1,\dots,c_n\in F$" rather than "in the constant field". The display really is dropped
  by `pdftotext` (it is an image in the scan), exactly as the file's parenthetical says.
* **LEMMA, pp. 966–967** — verbatim, and it really does straddle the 966/967 page break at
  "…$(at^n)'=ht^n$, for some nonzero | h ∈ F, and furthermore,…", matching the file's "pp. 966–967".
* **elementary extension, p. 968** — verbatim.
* **p. 970**: §6 opens there ("An elementary function is a meromorphic function on some region…"),
  and the sentence the file quotes, *"Since Σc_iu_i'/u_i ∈ F, we have f t = (b_1' + b_1g')t"*, plus
  *"Therefore ∫e^{z²}dz and ∫(e^z/z)dz are not elementary"*, are both on journal p. 970. ✔
* Supporting Rosenlicht's own comment (p. 968, immediately after the THEOREM), which **justifies the
  file's $\mathcal M(\Omega)$ framing** and is worth quoting in §1.1: *"in the case of greatest
  interest, in which our fields are fields of meromorphic functions on some subregion of R or C, the
  condition that F and its elementary extension field have the same constants will be automatically
  satisfied as long as C ⊂ F"*.
* **Citation fix (minor).** §5 gives only the directory `cs.ru.nl/~freek/courses/mfocs-2012/risch/`;
  that path 403s and the bare `rosenlicht.pdf` 404s. The working file is
  `https://www.cs.ru.nl/~freek/courses/mfocs-2012/risch/Integration%20in%20Finite%20Terms--Maxwell%20Rosenlicht.pdf`.
  Record the full filename so the next referee can reproduce the extraction.

**Verdict: HOLDS.** [CITED] is earned.

### B.1 Cor 1.3, Prop 1.4 — **HOLD** ✔

Checked line by line. Cor 1.3: in the $t'\in F$ case $\deg p'=e-1\ge0$ and $p'\ne0$ (if $p'=0$ with
$\deg p=1$ then $p$ is a constant, forcing $t\in F$); in the $t'/t$ case Lemma 1.2's "multiple of
$f$ only if $f$ is a monomial" plus monic-irreducible gives $p=t$, excluded. The valuation step
$y=c/p^m\Rightarrow v_p(y')=-(m+1)$ is correct ($F[t]_{(p)}$ is closed under $'$).
Prop 1.4: the factorisation of the $u_i$, the pole-order balance ($v_p(v')\le-2$ vs
$v_p(\sum c_iu_i'/u_i)\ge-1$ vs $v_p(ft)\ge0$), the elimination of irreducible $u_i$, and the
extraction of the $t^1$ coefficient are all correct. No gap found.

### B.2 Lemma 1.5 — **HOLDS WITH FIX** (one invalid justification) ⚠

The order is genuinely total (lex from the top index), the dominance conclusion is correct, and the
bound "all remaining terms $\le C(E_{j-2}\ell+\ln x+\ln\ell)$" is right because $E_0<E_1<\cdots$ for
large $x$, so $\sum_{i\le j-1}|c_i|E_{i-1}\ell\le CE_{j-2}\ell$.

**The defect (line 118 area, "*Proof.*" of Lemma 1.5):** the closing justification reads *"since
$E_{j-1}=e^{E_{j-2}\ell}$, the ratio $E_{j-1}\ell/(CE_{j-2}\ell+C\ln x+C\ln\ell)\to\infty$"*. With the
file's own convention $E_{-1}:=0$, at $j=1$ this asserts $E_0=e^{0}=1$, which is **false**
($E_0=x$). The conclusion at $j=1$ is nonetheless true — the ratio is
$x\ell/(C\ln x+C\ln\ell)\to\infty$ — but the stated reason does not apply.
**Fix:** split the $j=1$ case out: "for $j=1$ the ratio is $x\ell/(C\ln x+C\ln\ell)\to\infty$
directly; for $j\ge2$ use $E_{j-1}=e^{E_{j-2}\ell}$."

### B.3 Thm 1.6 — **HOLDS** (the dominance argument *is* sufficient) ✔

I specifically attacked the "is dominance enough for algebraic independence over $\mathbb C$?"
question. It is: for a nonzero $P\in\mathbb C[\ell,x,E_1,\dots,E_n]$ with finitely many monomials, the
order of Lemma 1.5 is a **total** order on $\mathbb Z^{n+2}$, so the monomial set has a unique
maximum $\mu$; then $P=c\mu\bigl(1+\sum_{b}(c_b/c)(\mu_b/\mu)\bigr)$ with every ratio $\to0$ and the
sum finite, so $|P|\ge|c|\mu/2>0$ for large real $x$. Complex coefficients are harmless (each $\mu_a$
is a positive real function on $(e,\infty)$). This is genuinely stronger than "independence w.r.t. one
monomial ordering", because the ordering is total and the estimate is on the *values*.
Cosmetic: $k_n$ and $K_n$ are ill-defined at $n=0$ ($E_{-1}$ appears in the list); harmless, since only
$N\ge1$ is used.

### B.4 Lemma 1.7 — **HOLDS** ✔

$\eta_n'=(E_{n-1}\ell)'=E_{n-1}\eta_{n-1}'\ell+E_{n-1}/x=\gamma_{n-1}E_{n-1}$ with
$\gamma_k=\eta_k'\ell+1/x$ — re-derived, exact. $\gamma_1=(\ell+1)\ell+1/x\ne0$; the induction
"$\gamma_k=\gamma_{k-1}E_{k-1}\ell+1/x$ is degree $1$ in $E_{k-1}$ with leading coefficient
$\gamma_{k-1}\ell\ne0$" is correct and uses Thm 1.6 legitimately. Constant field $\mathbb C$ by
connectedness of $\Omega$ ✔ (and now also backed by Rosenlicht's own p.-968 remark, B.0).

### B.5 Thm 1.8 ($n=2$, done by hand independently) — **HOLDS** ✔

I re-derived it without the file. $F=\mathbb C(x,\ell)$, $t=x^x$, $t'/t=\ell+1$, so Prop. 1.4 gives
$a'+(\ell+1)a=1$ over $\mathbb C(x,\ell)$. Since $\ell'=1/x\in\mathbb C(x)$, $\ell$ is a *logarithmic*
monomial, so the two exhaustive cases are (i) $a\in\mathbb C(x)[\ell]$ and (ii) $a$ has a pole at some
monic irreducible $p\in\mathbb C(x)[\ell]$ — and here $p=\ell$ **is allowed**, which is why the
logarithmic case needs no Laurent part. (i) $\deg_\ell a'\le d$ but $\deg_\ell((\ell+1)a)=d+1$ with
leading coefficient $c_d\ne0$, so the sum has degree $d+1\ge1\ne0=\deg_\ell 1$. (ii) Cor. 1.3 gives
$v_p(a')=-(m+1)\le-2$ while $v_p((\ell+1)a)\ge-m$, so $v_p(\text{LHS})=-(m+1)\ne0$. Matches the file
exactly, including the aside that $\ell$ is transcendental over $\mathbb C(x)$ (residue argument). ✔

### B.6 Thm 1.10 (main) — **HOLDS WITH FIX**; one real gap, must-fix ⚠⚠

**The mathematics of the reduction is correct.** With $s=E_{N-1}$, $\beta_-=\eta_{N-1}'$,
$\gamma=\gamma_{N-1}$, equation (1.3) $a'+\gamma sa=1$ over $k_{N-1}(s)$:

* *Case 1* ($a=\sum_{j=p}^{d}a_js^j$): $\deg_s a'\le d$, $\deg_s(\gamma sa)=d+1$ exactly, so the
  $s^{d+1}$ coefficient forces $\gamma a_d=0$ unless $d+1=0$; hence $d=-1$, $p\le-1$, and the $s^p$
  coefficient gives $a_p'+p\beta_-a_p=0$, i.e. $(a_ps^p)'=0$, contradicting Lemma 1.2's "**nonzero**
  $h$" (which itself uses the same-constants hypothesis: $(a_ps^p)'=0$ would make $a_ps^p$ a constant,
  hence in $k_{N-1}$, contradicting transcendence of $s$). **Verified, including the degenerate
  sub-case $p=d=-1$** (then the $s^{-1}$ coefficient does the work), and the consistency check
  $\gamma a_{-1}=1$ at $s^0$, which is *not* a contradiction — the contradiction genuinely comes only
  from the bottom coefficient. Correct as written.
* *Case 2*: verbatim-correct.

**The gap.** Theorem 1.10 is *stated* as: "there is no elementary differential extension of
$\mathbb C(x)$ with constant field $\mathbb C$ containing a $y$ with $y'=x\uparrow\uparrow n$". But
Prop. 1.4's hypothesis — the only thing the proof uses — is "$ft$ has an elementary antiderivative
**over $F(t)=K_N$**". **Nothing in the file connects the two.** The file's front-matter convention
("some elementary differential extension of $\mathbb C(x,\dots)$") papers over exactly this step with
an ellipsis. The same gap is inherited by Thm 1.8, Cor 1.12, Cor 1.13 and Prop 1.15.

*This is fixable in three lines and should be added as a lemma, because it is the load-bearing step of
the headline theorem:*

> **Lemma (ascent).** Let $L$ be an elementary differential extension of $\mathbb C(x)$ with constant
> field $\mathbb C$, all fields realised inside a differential field of germs (Rosenlicht §6). If
> $y\in L$ has $y'=E_N$, then $L':=K_N\cdot L=K_N(t_1,\dots,t_M)$ (the $t_i$ the elementary generators
> of $L$ over $\mathbb C(x)$) is an elementary extension of $K_N$ containing $y$, and its constant
> field is still $\mathbb C$: each step is algebraic (constants stay algebraic over $\mathbb C$, which
> is algebraically closed) or a transcendental exp/log step (constants unchanged). Hence Theorem 1.1
> applies over $K_N$ and Prop. 1.4 may be used.

Note the two hypotheses the lemma actually consumes and that the file never mentions: **(a)
$\mathbb C$ algebraically closed** (for the algebraic steps) and **(b)** a common ambient differential
field for $L$ and $K_N$. (b) is free under Rosenlicht's own §6 convention ("an elementary function is
a meromorphic function on some region … contained in an elementary extension field of $\mathbb C(z)$")
— which is one more reason to quote that sentence in §1.1.

**Verdict: HOLDS WITH FIX.** After the ascent lemma, Theorem 1.10 is fully proved and citable.
Without it, the proof establishes the (slightly weaker, still interesting) statement "no elementary
extension **of $K_n$**".

### B.7 Cor 1.12 / Cor 1.13 — **HOLD** (with two cosmetic slips) ✔

* Cor 1.12: correct. The $s^{d+1}$ comparison forces $d=-1$ for **every** $d\ne-1$ (the parenthetical
  only argues the $d\ge0$ branch; $d\le-2$ works identically) — worth one word.
  "let $f\in k_{N-1}^\times$ be **free of $E_{N-1}$**" is redundant: $k_{N-1}=\mathbb
  C(x,\ell,E_1,\dots,E_{N-2})$ contains no $E_{N-1}$ by construction.
* Cor 1.13: verified in both directions.
  – $x^{-x}$: $t=E_1^{-1}$, $t'/t=-(\ell+1)$, equation $a'-(\ell+1)a=1$; both cases go through. ✔
  – $x^x\ln x$: $a'+(\ell+1)a=\ell$. Degree forces $d=0$, $a=c_0\in\mathbb C(x)$; the $\ell^1$
  coefficient gives $c_0=1$, the $\ell^0$ coefficient demands $c_0'+c_0=0$ but $c_0'+c_0=1$. ✔
  (The file compresses this to "gives $c_0=1$ and then $c_0'+c_0=1\ne0$"; spelling out that the
  $\ell^0$ coefficient must **vanish** would remove the ambiguity.)
  – $\int x^x(\ln x+1)dx=x^x$ ✔ trivially, and Remark 1.13a's inference is valid by linearity. ✔
* Notation clash: in Thm 1.10 the letter $p$ is the Laurent lower index in Case 1 **and** the monic
  irreducible in Case 2. Rename one.

### B.8 §1.5 (deformed) — **HOLDS**, and the [OPEN] verdict is honest ✔

* $M_q(x,x)=\Phi_q^{-1}(x\Phi_q(x))$ and $\Phi_q^{-1}(t)=W(\alpha e^{t/q})/\alpha$ give
  $x\Phi_q(x)/q=\alpha x^2+x\ln x$, so $e^{t/q}=e^{\alpha x^2}x^x$ — **confirmed** symbolically and
  numerically (9 $(q,x)$ points, 40 dps, root-solving $\Phi_q(m)=x\Phi_q(x)$ against $W$: agreement
  $\le2.3\cdot10^{-41}$).
* The $W$-step identity $\theta'=\theta g'/(g(1+\theta))$ is exactly Def. 3.1(d) of
  `third_superroot_transcendence.md` (I checked that definition), $\theta>0\notin\{0,-1\}$ ✔, and
  $F=\mathbb C(x,\ell,E_1,P)$ is a log-step + two exp-steps over $\mathbb C(x)$ with constants
  $\mathbb C$ ✔. So **$W$-depth $\le1$ HOLDS**.
  Pedantic: Prop. 3.2's normalisation is $\theta e^\theta=g$, whereas here $\theta e^\theta=\alpha g$;
  the datum is really $\alpha g$. Immaterial — only $g'/g$ enters, and $(\alpha g)'/(\alpha g)=g'/g$.
* Prop. 1.15 and the [OPEN] status: the stated obstruction is real and correctly diagnosed —
  $F[\theta]$ is not $'$-closed (only $F[\theta,(1+\theta)^{-1}]$ is) and $R\mid R'$ leads to the
  *consistent* condition $r_0=Cg^ee^{r_{e-1}}$, not to an absurdity. I could not break the claim that
  Lemma 1.2 is unavailable. Remark 1.16's endpoint argument ($q\to1$: not elementary; $q\to0$:
  $x^3/3$) is correct and does show no soft degeneration argument can settle the interior.
  **Do not upgrade (O1).**

---

## C. Part B — the sophomore's dream at every height

### C.1 Thm 2.1 — **HOLDS** ✔
Term-by-term integration is justified ($|x\ell|\le1/e$ on $(0,1]$, uniform convergence), (2.1) is
correct, and the collapse $(\pm1)^k(-1)^kk!/(k!(k+1)^{k+1})$ is right. Values reproduced to 32 digits.
Attribution is honestly marked **[CITED-unverified]** and is not load-bearing. ✔

### C.2 Prop 2.2 (divergence) — **HOLDS**; one numeric-presentation fix ⚠
* $a_{k,j}=(-1)^{k+j}k^j(k+j)!/(k!j!(j+1)^{k+j+1})$: re-derived from
  $x^{x^x}=\sum_k x^{kx}\ell^k/k!$ and $x^{kx}=\sum_j(kx\ell)^j/j!$ — **exact match**, and
  $a_{k,0}=(-1)^k$ ✔.
* $c_k=(-1)^kd_k$ with $d_k=\mathbb E[e^{-kTe^{-T}}]$, $T\sim\Gamma(k+1,1)$, and
  $1-d_k\le\mathbb E[kTe^{-T}]=k(k+1)/2^{k+2}$: re-derived, and **verified numerically for
  $k=1..9$** (tanh–sinh, 60 dps). E.g. $k=1$: $1-d_1=0.21657\le0.25$ ✔.
* **Fix (presentation).** The list "*Numerically $|c_k|=0.706,0.722,0.770,0.825,0.874,0.913,0.942,
  \dots$*" is **$k=2,\dots,8$**, not $k=1,\dots$ — the file never says so, and a reader who assumes
  $k=1$ will think the list contradicts the very bound proved one line above ($d_1\ge0.75$). My values:
  $d_1=0.7834305107$, $d_2=0.7069465473$, $d_3=0.7215947693$, $d_4=0.7704683454$,
  $d_5=0.8252613811$, $d_6=0.8741251856$, $d_7=0.9131449568$, $d_8=0.9421607522$, $d_9=0.9626260869$.
  State the starting index.
* **Bonus (worth a remark, not a defect).** $d_1=\int_0^1x^x|\ln x|dx=\int_0^1x^xdx$ exactly —
  the same $\sum(-1)^{n+1}n^{-n}$ falls out — which is a cute cross-check of §2.1 the file misses.
* "Neither iterated order works" is correct: the fixed-$j{=}0$ family diverges ($\sum(-1)^k$) and the
  fixed-$k$ family has $c_k\not\to0$. Minor: the word "row" is used for both families.

### C.3 Thm 2.3 (height 3) — **HOLDS**, fully verified ✔✔
* $\sum_{m_i\ge1,\sum m_i=M}\prod1/m_i!=[z^M](e^z-1)^k=k!S_2(M,k)/M!$ — **standard convention**
  (EGF of surjections; $S_2$ = Stirling numbers of the **second** kind, $S_2(0,0)=1$,
  $S_2(M,0)=0$ for $M\ge1$). The file's convention is the standard one and is used consistently.
* $\int_0^1x\,u^k/k!\,dx=\sum_{M\ge k}\frac{S_2(M,k)}{M!}(-1)^{M+k}\frac{(M+k)!}{(M+2)^{M+k+1}}$:
  re-derived from (2.1) with $m=M+1$, $p=M+k$ — matches the boxed formula exactly. ✔
* Absolute convergence: the $\bar u(x)=|\ell|(e^{x|\ell|}-1)$ / Tonelli argument is correct
  ($\bar u\ge|u|$, bounded, $\sum|{\rm terms}|=\int_0^1xe^{\bar u}dx<\infty$). ✔
* **Numerics (my own, exact integer $S_2$, $k\le90$, $M\le220$, 80 dps):**
  series $=0.573121567043619582758830285083855703851221$, tanh–sinh and Gauss–Legendre identical to
  42 digits. The file's 30-digit value rounds correctly. Row magnitudes reproduce exactly, including
  $|{\rm row}_{60}|=4.01\cdot10^{-104}$. ✔
* $\|u\|_\infty=0.4763332870\ldots$ confirmed (max over a $2000$-point grid: $0.47633329$). ✔

### C.4 Lemma 2.4 / Prop 2.5 / the $n=4$ triple series — **HOLD** ✔
* The induction with $\sup x|\ell|=1/e$, $\sup x\ell^2=4/e^2$, $|e^y-1|\le|y|e^{|y|}$ is correct;
  $C_2=e^{1/e}$, $C_3=e^{4C_2/e^2}$, … and the claimed bounds $|w_n|\le C_{n-1}/e$ (even),
  $\le4C_{n-1}/e^2$ (odd) hold with room: numerically $\sup|w_2|=1/e$ (tight), $\sup|w_3|=0.4763$
  (bound $0.782$), $\sup|w_4|=0.5222$ (bound $0.804$), $\sup|w_5|=0.7140$ (bound $2.64$). ✔
* $\varepsilon=(1-(-1)^n)/2$ matches $t_n=e^{w_n}$ (even) / $xe^{w_n}$ (odd). ✔
* The $n=4$ triple series: I re-derived it from $w_4=x\ell e^u$, $e^{ku}=\sum_rk^ru^r/r!$ and
  $u^r=\sum_M r!S_2(M,r)x^M\ell^{M+r}/M!$ — **matches the displayed formula term for term**, and
  summing it ($k\le70$, $r\le60$, $M\le150$, 60 dps) gives
  $0.7313397798915709984937218416521334$, equal to my independent tanh–sinh quadrature. ✔

### C.5 Thm 2.6 / Cor 2.7 (deformation) — **HOLD WITH ONE FIX** ⚠
* Both boxed forms of $\partial_qM_q(x,x)$ re-derived independently from
  $\Psi(q,m)=\Phi_q(m)-x\Phi_q(x)$, $\partial_q\Phi_q(y)=\ln y-y$, and the elimination via
  $(1-q)(m-x^2)=q(x\ln x-\ln m)$. **Verified numerically at all 10 $(x,q)$ points to $\ge40$ digits**
  in *both* forms.
* The sign chain is exactly right and I re-derived it: $\xi(y)=\alpha y+\ln y$ strictly increasing,
  $\xi(m)=\alpha x^2+x\ln x$, $\xi(x^2)=\alpha x^2+2\ln x\Rightarrow\xi(m)-\xi(x^2)=(x-2)\ln x$;
  $\xi(m)-\xi(x^x)=\alpha(x^2-x^x)$ and $\operatorname{sign}(x^2-x^x)=-\operatorname{sign}((x-2)\ln x)$.
  On $(0,1)$: $x-2<0$, $\ln x<0$, product $>0$ — **confirmed**, so $D$ is strictly increasing. ✔
  $\xi'\ge\alpha$ gives $|m-x^2|\le q|(x-2)\ln x|/(1-q)$ ✔.
* **Fix (Cor 2.7, $D(1^-)$).** The proof says "*the same sandwich plus $M_q\uparrow x^x$ gives
  $D(1^-)$ by monotone convergence*". The sandwich gives only $M_q\le x^x$; monotone convergence then
  yields **some** limit $\le\int_0^1x^x$. The identification of the limit as $x^x$ is not proved.
  One line fixes it: on $(0,1)$ we have $m,x^x\in(0,1]$, so $\xi'\ge\alpha+1$ and
  $|m-x^x|\le\alpha|x^2-x^x|/(\alpha+1)\le\alpha|x^2-x^x|\to0$ as $\alpha\to0^+$ ($q\to1^-$).
  ($D(0^+)=1/3$ is fine as written — the $q/(1-q)$ bound plus dominated convergence.)
* **Numerics.** The table is correct to all 30 printed digits at $q=0.25,0.5,0.75$ (my own tanh–sinh
  *and* Gauss–Legendre, 45 dps, via $M_q=W(\alpha x^xe^{\alpha x^2})/\alpha$), and
  $D(1^-)=0.78343051071213440705926438652698$ matches $\int_0^1x^x$ to 32 digits. ✔
* O4's list for $n=2..7$ reproduced exactly. The even/odd split claim is presented as expectation,
  not theorem — appropriately hedged. ✔

---

## D. Part C — Koenigs coordinate

### D.1 Thm 3.1 — **HOLDS WITH FIX** (vacuous justification) ⚠
The substitution itself is correct ($u'=\ln\lambda\cdot u$, $u$ never $0$, monotone, $\psi^{-1}$
continuous on the image). But the parenthetical justifying that the segment lies in $\psi(J)$ —
"*(Prop. 2.3(iv): $\psi(J)$ is an interval containing $0$ and $\psi(1)$, and
$|\lambda^h\psi(1)|\le\max(|\psi(1)|,|\lambda^h\psi(1)|)$)*" — is **a tautology and proves nothing**;
for $h<0$ the segment extends *beyond* $\psi(1)$, away from $0$. The correct argument:
$\lambda^h\psi(1)\in\psi(J)$ **is** the hypothesis "$h$ in the domain of $T_q(a,\cdot)$"
(`third_strip.md` Prop. 2.5), and $\psi(J)$ is an interval containing $0$, $\psi(1)$ and
$\lambda^h\psi(1)$, hence the whole segment. Replace the parenthetical.

### D.2 Prop 3.3 (Rouché bound) — **HOLDS WITH FIX** ⚠
The Rouché chain is correct: $\rho=\min(r,1/2K^\ast)\Rightarrow K^\ast\rho^2\le\rho/2<\rho-|v|\le|w-v|$
on $|w|=\rho$ for $|v|<\rho/2$; strict inequality also excludes boundary zeros; one zero each, so
$\varphi$ is holomorphic on $|v|<\rho/2$ and $R\ge\rho/2=\frac12\min(r,1/2K^\ast)$. ✔
I also confirmed $K^\ast=\frac K\lambda(1-\frac{\theta^2}\lambda)^{-1}$ against `third_strip.md` §2.2
(the geometric sum $\sum(\theta^2/\lambda)^n$) — **it is exactly that file's constant**. ✔
**Fix:** "…$|f(L+w)-L-\lambda w|\le K|w|^2$ …, which hold on the complex disc by holomorphy" is an
overstatement — `third_strip.md` fixes $K,r$ by *real*-analyticity on $[L-r,L+r]$, and a real
quadratic Taylor bound does not automatically hold on the complex disc of the same radius. Say
instead: "after shrinking $r$ so that $f$ is holomorphic on $|w|\le r$ and the Taylor remainder bound
$|f(L+w)-L-\lambda w|\le K|w|^2$ holds there (possible since $f$ extends holomorphically near $L$,
`third_strip.md` §2.2)". Then $|f(L+w)-L|\le(\lambda+Kr)|w|\le\theta|w|$ follows, as claimed.

### D.3 Thm 3.4 + §3.2 recursion — **HOLD**, numerics fully reproduced ✔✔
The recursion $c_M=(\lambda^M-\lambda)^{-1}\sum_{k\ge2}f_k[u^M](\sum c_mu^m)^k$ is exactly what
$\varphi(\lambda u)=f(\varphi(u))$ gives, is triangular, and is well posed ($\lambda^M\ne\lambda$).
The term-by-term integration of $\varphi(u)/u$ on the ray-segment $[u_0,u_h]$ is legitimate, and
$L\ln(u_h/u_0)/\ln\lambda=Lh$ ✔; the $h\to\infty$ total-excess form and the sign $1/\ln\lambda=-1/|\ln\lambda|$ ✔.

**Independent reproduction of column (C)** ($q=1$, $a=13/10$, `scratch/ref_ti_7.py`): I implemented
the recursion from scratch ($f_k=L(\ln a)^k/k!$, $N=70$), took $\psi(1)$ from the *limit* at 260 dps,
and built a **third, independent** $T$ via $T(\tau)=f^{\circ-n}(L+\lambda^{n+\tau}\psi(1))$ ($n=120$),
which uses neither the $c_m$ nor the closed form. Results:

| | file | mine |
|---|---|---|
| $L$ | 1.470988960090154267887675 | 1.4709889600901542678876745 ✔ |
| $\lambda$ | 0.385934936553852874625955 | identical ✔ |
| $\psi(1)$ | $-0.4273567630883134266777489$ | $-0.42735676308831342667774893$ ✔ |
| $|c_{60}|^{-1/60}$ | $\approx3.004$ | $3.00409$ ✔ |
| $\int_0^1,\int_0^2,\int_0^5$ | as printed | closed form **and** independent quadrature agree with the file to every printed digit; closed-vs-quad diff $\le5.6\cdot10^{-52}$ ✔ |
| total excess | $-0.4709193856642029910791018$ | identical ✔ |

Sanity: $T(0)-1=1.2\cdot10^{-60}$, $T(1)-a=3.3\cdot10^{-85}$ from the series. Sign of the excess
$=\operatorname{sign}\psi(1)=\operatorname{sign}(1-L)$ ✔.
**Reproduction warning worth recording in §3.3:** evaluating $\psi(1)=\lim\lambda^{-n}(f^{\circ n}(1)-L)$
at 90 dps with $n=200$ silently loses ~9 digits to cancellation ($\lambda^{200}\approx10^{-83}$).
The working precision must exceed $n\log_{10}(1/\lambda)$ plus the digits wanted; the file's stated
recipe ("iterated until $|f^{\circ n}(1)-L|<10^{-30}$") does not by itself say this.

### D.4 Remark 3.5 / (O2) — **HOLDS**, correctly *not* claimed ✔
"We do not claim a non-elementarity theorem" is the right call; the obstruction is the same as (O1).

---

## E. Labels, citations, tests

* **Status labels.** All [PROVED] labels are defensible modulo the fixes above; no result is
  mislabelled as PROVED when it is open. The two [OPEN] verdicts (§1.5, Remark 3.5) are honest and
  their obstructions are correctly identified. [CITED] for Rosenlicht is now **verified at source by
  me, independently** (B.0). [CITED-unverified] is used correctly for Bernoulli/Borwein–Bailey–
  Girgensohn, Marchisotto–Zakeri and Koenigs/Milnor, and none of them is load-bearing.
* **Test-file independence.** `tests/test_tower_integrals.py` is **not circular** on the points that
  matter: t04/t05 compare the Stirling series against *two* quadratures (`quad2` Gauss–Legendre and
  `quadTS` tanh–sinh) before comparing to the hard-coded 30-digit string; t08 rebuilds the Koenigs
  data from the recursion and checks $T(0)=1$, $T(1)=a$ and quadrature. Independently of the test
  file, **I re-derived every numeric claim from scratch and all of them reproduced** (§A).
  One residual: the hard-coded digit strings are the only guard on the last digits, so a future
  regression in the quadrature *and* the series would still have to beat those strings — acceptable.
* **Cross-file consistency.** Def. 3.1(d) ($W$-step), Prop. 2.3(iv)(v), Prop. 2.5, the $K^\ast$
  constant and Thm 2.2 of `third_strip.md`, and the `self_root.md` §3 implicit-function template are
  all used as they are actually stated in those files. No misquotation found.

---

## F. Must-fix list (ordered)

1. **[blocking for the headline claim]** §1.4, Thm 1.10 (and 1.8, 1.12, 1.13, 1.15): add the **ascent
   lemma** taking "elementary over $\mathbb C(x)$" to "elementary over $K_N$ with constants
   $\mathbb C$", noting the two ingredients (algebraically closed constants; a common ambient
   differential field of germs, per Rosenlicht §6). Quote Rosenlicht's p.-968 remark on meromorphic
   fields in §1.1 to license (b). — *B.6*
2. §1.2, Lemma 1.5 proof: the ratio justification "$E_{j-1}=e^{E_{j-2}\ell}$" is **false at $j=1$**
   under the convention $E_{-1}:=0$; split off $j=1$. — *B.2*
3. §2.5, Cor. 2.7: prove $M_q\to x^x$ as $q\to1^-$ (use $\xi'\ge\alpha+1$ on $(0,1]$:
   $|m-x^x|\le\alpha|x^2-x^x|$); the sandwich alone does not identify the limit. — *C.5*
4. §3.2, Prop. 3.3: replace "hold on the complex disc by holomorphy" with "after shrinking $r$…". — *D.2*
5. §3.1, Thm 3.1: replace the vacuous parenthetical with "$\lambda^h\psi(1)\in\psi(J)$ is the
   hypothesis (Prop. 2.5), and $\psi(J)$ is an interval containing $0$". — *D.1*
6. §2.2: say that the numeric list $0.706,0.722,\dots$ starts at **$k=2$** ($d_0=1$,
   $d_1=0.7834305107=\int_0^1x^xdx$). — *C.2*
7. §5: record the exact Rosenlicht PDF filename (the bare directory 403s). — *B.0*
8. Cosmetic: the double use of $p$ in Thm 1.10; $k_0/K_0$ undefined in Thm 1.6; the redundant "free of
   $E_{N-1}$" in Cor. 1.12; the $d\le-2$ branch in Cor. 1.12; the compressed
   "$c_0'+c_0=1\ne0$" in Cor. 1.13; the datum $\alpha g$ vs $g$ in Prop. 1.14; "row" used for two
   different families in Prop. 2.2.

---

## G. Verdict — what is citable as PROVED

* **Theorem 1.10 (no power tower has an elementary antiderivative, all $n\ge2$)** — **citable as
  PROVED once must-fix 1 is in.** The Liouville quotation is verified at source, the reduction to
  $a'+\eta_n'a=1$ is correct, and the degree/pole argument is airtight (I re-checked $n=2$ by hand and
  the general Laurent case including its degenerate sub-case). As literally written today, what is
  proved is the statement relative to $K_n$; the $\mathbb C(x)$-relative statement in the theorem's
  own wording needs the three-line ascent lemma.
* **Theorem 2.3 (the $n=3$ series) — citable as PROVED, unconditionally.** Proof correct (standard
  $S_2$ convention, Tonelli justification valid), and the value is confirmed to **42 digits** by three
  mutually independent methods (my exact-$S_2$ series, tanh–sinh, Gauss–Legendre).
* Also unconditionally citable: **Thm 1.6, Lem. 1.7, Cor. 1.3, Prop. 1.4, Thm 1.8, Cor. 1.12/1.13**
  (all modulo must-fix 1 where they assert $\mathbb C(x)$-relative non-elementarity, and must-fix 2
  for Lemma 1.5's $j=1$ line), **Prop. 1.14** ($W$-depth $\le1$), **Thm 2.1**, **Prop. 2.2**,
  **Lem. 2.4 / Prop. 2.5** including the $n=4$ triple series, **Thm 2.6**, **Thm 3.1, Prop. 3.3,
  Thm 3.4** (with must-fixes 4–5), and **Cor. 2.7** (with must-fix 3).
* **Not citable / correctly open:** (O1) $\int M_q(x,x)dx$, (O2) $\int_0^hT_q$, (O3), (O4). Do not
  upgrade; the stated obstructions are genuine.
* **Nothing in the file is BROKEN.** No numeric value is wrong; no theorem is false as far as I could
  push it.
