# Entire solutions of the one-strip equation, round 2

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

*Companion to `theorems/characterization_entire.md` (round 1) and `theorems/reading_c_round2.md`.
Card `74dd10b4`, author `opus-entire2`, 2026-08-26.*

*__Referee round 1__ (2026-08-27, `characterization_entire_round2_REFEREE.md`): Proposition 1.1,
Theorem J (Corollary (b) repaired below), Theorem K as a conditional theorem, §1.3's table at the
eight computed $M$, Proposition 2.1, the §3.1 dictionary and (C2) all hold and were reproduced
independently. **Two things were broken and are corrected here.** (1) The uniform profile constant
"$933$ for every $M\le600$" is **false** — the eight tabulated $M$ missed the local maxima; a full
scan is now reported in §1.3. (2) **Theorem 3.1's $\Leftarrow$ direction is withdrawn**: its
monodromy step needs an *analytic* Fatou coordinate on a full punctured neighbourhood of $x=\infty$,
which `reading_c_round2.md` S2.3 (l. 73 there) proves does not exist for this germ. Theorem 3.1 now
states the forward implication only; the converse is $\textbf{[OPEN]}$ and is exactly (C1b). Also
fixed: Corollary J(b) (signed $T$ vs the majorant $|T|$), the $n_0$ values (script bug), the
indicator sign in Propositions 2.1/2.2, and the word "certified" for the profile column.*

Three independent sub-results on

$$\Phi(x)+\Phi\!\Big(\tfrac{x}{x-1}\Big)=\Phi\!\Big(\tfrac{x^{2}}{x-1}\Big)\qquad(x>1),
\tag{F1}$$

equivalently $\Phi=\Phi\circ\alpha+\Phi\circ\beta$ on $|x|>4$, equivalently the Taylor system
$$c_0=0,\qquad (E_k)\ \ \sum_{m=1}^{k}(-1)^m(k+m)\binom km c_{k+m}=0\quad(k\ge1).$$

**Labels.** **[PROVED]**, **[PROVED (computer-assisted)]** (rigorous enclosure, script + precision
named), **[NUMERICAL]**, **[OPEN]**, **[CITED]**.

## Scorecard (round 2)

| # | Statement | Label |
|---|-----------|-------|
| I | In the variable $a_n=n!\,c_n$ the descent (1.1) has the constant-coefficient limit $(T_\infty a)_n=\sum_{m\ge2}\frac{(-1)^m}{m!}a_{n-1+m}$, with **symbol** $\lambda(s)=\dfrac{e^{-s}-1+s}{s}$ acting on the modes $\Phi=e^{sx}$; $\lambda(s)=1$ **exactly** on $2\pi i\mathbb Z\setminus\{0\}$, and the resolvent symbol is $\dfrac1{1-\lambda(s)}=\dfrac{s}{1-e^{-s}}$, whose poles are exactly $2\pi i\mathbb Z\setminus\{0\}$. | **[PROVED]** |
| J | **No-go.** The constraint pair (i) triangle inequality on (1.1) or any of its iterates, (ii) the type-$\sigma$ a priori bound, has a non-zero non-negative solution whenever $\sigma>\tau^\*=1.2564\ldots$; so no deduction using only (i)+(ii) — in particular no bound $\||T|^{p}\|_{w}<1$ for the **majorant** operator $|T|$ — can prove $c\equiv0$. Route (R1) of round 1 §7 is impossible in that form. | **[PROVED]** |
| K | The round-1 table of $f_3(M,\tau)=\Lambda_3(M,\tau)^{1/M}$ is reproduced from an **exact rational** kernel with **arb** ball arithmetic: certified enclosures at $M\in\{40,80,160,240,320,400,500,600\}$, all digits of round 1 confirmed, and independently reproduced by the referee. | **[PROVED (computer-assisted)]** |
| L | Certified profile scan (§1.3): $r^{(M)}(n):=|K^{(M)}_{3,n}|(2\pi)^n/n!\le1098.1711$ for all $464$ scanned $M\le599$ (every $M\le400$, every third above; sup attained at $M=587$, $n-M=5$), with a **slowly rising envelope** — $706\to847\to\cdots\to1098$ across the range, so the first draft's "$\le933$, no trend" is **false**. Signs alternate in $n$; the profile is a bell peaking at $n-M\approx4$–$7$. Conditional theorem: **if** $\sup_{M}\max_n r^{(M)}(n)<\infty$ then every entire solution of exponential type $<2\pi$ is $Ax$ — but the scan shows the envelope is *not* flat, which is exactly what (K) must rule out. | **[PROVED (computer-assisted)]** (the scan) + **[PROVED]** (the implication) + **[OPEN]** ((K) itself) |
| M | Certified unconditional threshold: still $\tau_c=\tau^\*=1.25643120862617\ldots$ — and by J this is **exactly** the ceiling of the method class, not an artefact of a crude estimate. The extrapolated $2\pi$ remains **[NUMERICAL]**; what *is* proved is that the same constant $2\pi$ arises independently as $\operatorname{dist}(0,\{s:\lambda(s)=1\})$ (Prop. 1.1) and as the first Stokes frequency (§3.1) — a coincidence of three computations, not yet an explanation. | **[PROVED]** / **[NUMERICAL]** |
| N | (T2) At $x=iy$, (F1) says only that a horizontal increment is bounded; P–L in the half-planes returns exactly $h(\theta)\le\sigma|\sin\theta|$ (sharp, witness $\cos(\sigma x)$); no orbit of $C$ joins $\mathbb R$ to $i\mathbb R$; and $\cos(2\pi x)$ satisfies type + real-axis bound + the **exact-translation** increment yet has $h(\pm\pi/2)=2\pi$. So the *translation model* of (R2) is obstructed and the whole content of (R2) is the $x^{-1}$ term in $\alpha$. | **[PROVED]** (each item) / **[OPEN]** (the estimate) |
| O | (T3) Exact dictionary: $x=2/(1-z)=2/u$, so $(E)\equiv$(F1), $F\equiv C$, and in $t=1/x$ the two maps are exactly $\iota:t\mapsto1-t$ and $C:t\mapsto t-t^{2}$. The "factor $2$" is $u=2/x$: `reading_c_round2`'s Stokes kernel $e^{-4\pi ik/u}$ **is** $e^{-2\pi ikx}$ — the $2\pi$ of I, N and §6.3 are one constant. The $\pi$ of §6.2 is a *different* local structure (Borel plane at $x=0$); odd multiples there, even multiples ($2\pi k$) here. | **[PROVED]** (dictionary) / **[NUMERICAL]** (the parity pattern) |
| P | **(T3)** For entire $\Phi$: $\Phi=Ax\Rightarrow\mathcal S(\mathcal B_R)=0$ **[PROVED, trivial]**; the converse $\mathcal S(\mathcal B_R)=0\Rightarrow\Phi=Ax$ is **[OPEN]** — it is exactly (C1b) plus an Écalle–Voronin gluing across the repelling side, and round 1's monodromy argument for it is **withdrawn** (see the referee note). **(C2) is [PROVED]** for entire $\Phi$ (analytic at $x=\infty$ + single-valued + Liouville $\Rightarrow Ax$), independently of that step. | **[PROVED]** ($\Rightarrow$, (C2)) / **[OPEN]** ($\Leftarrow$) |

---

# 1. (T1) The descent symbol, a no-go for majorants, and what a certificate of $2\pi$ needs

Throughout, (3.1) of round 1 is written in the "descent" form used by
`scratch/entire_descent_fast.py`: for $n\ge2$,

$$c_n=\sum_{m=2}^{n-1}\kappa_{n,m}\,c_{n-1+m},\qquad
\kappa_{n,m}=\frac{(-1)^m(n-1+m)\binom{n-1}{m}}{(n-1)n}. \tag{1.1}$$

Every index on the right exceeds $n$, so (1.1) may be iterated indefinitely; eliminating
$n=j,j+1,\dots,M$ in that order gives Lemma 6.1's kernel $c_j=\sum_{n=M+1}^{2M}K^{(M)}_{j,n}c_n$ and
$\Lambda_j(M,t)=\sum_n|K^{(M)}_{j,n}|t^n/n!$. (The support is in fact $[M+1,2M-2]$; the window
$[M+1,2M]$ contains it.) It is convenient to normalise: put $a_n:=n!\,c_n$, so that (1.1) reads
$$a_n=\sum_{m=2}^{n-1}\kappa_{n,m}\frac{n!}{(n-1+m)!}\,a_{n-1+m},\qquad\text{and}\qquad
(T_\infty a)_n:=\sum_{m\ge2}\frac{(-1)^m}{m!}\,a_{n-1+m}
\tag{1.2}$$
defines the **constant-coefficient** (shift-invariant) limit of that recursion.

## 1.1 The symbol $\lambda(s)$ and where $2\pi$ comes from **[PROVED]** (Prop. 1.1) **/ [HEURISTIC]** (the prose after it)

> **Proposition 1.1.** Write $k=n-1$. Then, exactly,
> $$\kappa_{n,m}\frac{n!}{(n-1+m)!}=\frac{(-1)^m}{m!}\Big(1+\frac mk\Big)\prod_{i=0}^{m-1}\frac{k-i}{k+1+i}
> \ \xrightarrow[\ n\to\infty\ ]{}\ \frac{(-1)^m}{m!}\qquad(m\ \text{fixed}),$$
> uniformly enough that for every $s$ the sequence $c_n=s^n/n!$ (i.e. $\Phi=e^{sx}$) satisfies
> $$\sum_{m\ge2}\kappa_{n,m}\frac{s^{\,n-1+m}}{(n-1+m)!}\ =\ \big(\lambda(s)+O(n^{-1})\big)\frac{s^n}{n!},
> \qquad \boxed{\ \lambda(s)=\sum_{m\ge2}\frac{(-1)^ms^{m-1}}{m!}=\frac{e^{-s}-1+s}{s}.\ }$$
> So the coefficients of (1.2) are the $n\to\infty$ limits of those of (1.1), and $T_\infty$ acts on
> the pure modes $a_n=s^n$ by $T_\infty(s^{\,\cdot})_n=\lambda(s)s^{n}$; moreover
> $$\lambda(s)=1\iff e^{-s}=1\iff s\in2\pi i\mathbb Z\setminus\{0\},\qquad
> \frac1{1-\lambda(s)}=\frac{s}{1-e^{-s}},$$
> a meromorphic function whose poles are **exactly** $2\pi i\mathbb Z\setminus\{0\}$, the nearest at
> distance $2\pi$ from the origin.

*Proof.* Direct computation: $\kappa_{n,m}n!/(n-1+m)!=(-1)^m\binom km(k-1)!/(k+m-1)!$, which is
round 1's (I1) times $(1+m/k)$ (identity verified exactly over $\mathbb Q$ for
$2\le m<n\le59$, `scratch/entire2_checks.py`; the referee reproduced it to $n\le200$). The product is
$<1$ and equals $1+O(m^{2}/k)$, so each row is dominated by $(1+m/k)|s|^{m-1}/m!\le2|s|^{m-1}/m!$
(using $m\le k$) and dominated convergence applies term by term. The row of (1.1) runs only to
$m=n-1$, whereas (1.2) runs to $m=\infty$; the missing tail is $\le\sum_{m\ge n}2|s|^{m-1}/m!$,
super-exponentially small in $n$. The formula for $\lambda$ is the exponential series with the
$m=0,1$ terms removed; $1-\lambda(s)=(s-e^{-s}+1-s)/s=(1-e^{-s})/s$. $\square$

**Where the constant $2\pi$ comes from — [HEURISTIC].** Round 1 found the descent's per-step gain
to be $\tau/2\pi$ **[NUMERICAL]**; Proposition 1.1 exhibits the *same* constant, independently, as
$\operatorname{dist}\big(0,\{\lambda=1\}\big)=\operatorname{dist}\big(0,\operatorname{poles}\tfrac{s}{1-e^{-s}}\big)$.
That the two agree is so far a coincidence of two computations, not a proof: the resolvent
$(\mathrm{Id}-T_\infty)^{-1}$ has symbol $s/(1-e^{-s})$, whose coefficient kernel grows like
$n!\,(2\pi)^{-n}$, and §1.3 measures the same growth for the **elimination** kernel
$K^{(M)}_{3,n}$ — but the latter is produced by $T$, not by $T_\infty$, and no argument here
connects them. Likewise, "the mode $e^{2\pi ix}$ ($s=2\pi i$, type exactly $2\pi$) is the first
non-trivial fixed one, and below type $2\pi$ there is none" is proved **for pure exponential
modes** only; the corresponding statement about fixed *vectors* of $T_\infty$ in a function space is
the open functional-analytic step of §1.4(2). Two immediate cross-checks:

* on the **negative real axis**, $|\lambda(-u)|=\dfrac{e^{u}-1-u}{u}=g(u)$ — the round-1 majorant
  constant. So the direction that defeats the majorant is $\Phi=e^{-ux}$, which
  **Proposition D excludes** (it violates $|\Phi(x)|=O(|x|)$ as $x\to-\infty$);
* on the **imaginary axis** $s=i\theta$,
  $|\lambda(i\theta)|^2=1-\dfrac{2\sin\theta}{\theta}+\dfrac{2-2\cos\theta}{\theta^{2}}$, so
  $|\lambda(i\theta)|=1$ exactly at $\theta\in2\pi\mathbb Z$ and at
  $\theta_1=2.33112237041442\ldots$ (root of $\theta\sin\theta+\cos\theta=1$); $|\lambda|<1$ on
  $(0,\theta_1)$ and $|\lambda|>1$ on $(\theta_1,2\pi)$.

(`scratch/entire2_symbol.py`, mpmath dps 30.)

## 1.2 No-go: majorant descent cannot pass $\tau^\*$ **[PROVED]**

Round 1 §7 (R1) proposed: "compute $\|T^{p}\|$ rigorously for one moderate $p$ and check
$\|T^p\|<1$". That is **impossible** for $\tau>\tau^\*$, and so is every variant of it.

> **Theorem J (no-go).** Let $\sigma>\tau^\*$ and consider the two constraints
> (i) $|c_n|\le\sum_{m}|\kappa_{n,m}|\,|c_{n-1+m}|$ — the triangle inequality applied to (1.1), or
> to any finite iterate of it — and
> (ii) the a priori bound $|c_n|\le C\sigma^{n}/n!$ of exponential type $\sigma$.
> **(i)+(ii) has a non-zero non-negative solution.** Hence no deduction using only (i)+(ii) can
> conclude $c\equiv0$; in particular no bound of the form $\big\||T|^{p}\big\|_{w}<1$ for the
> **majorant** operator $|T|$ (any positive weight $w$) can prove it.

*Proof.* Fix $\rho$ with $\tau^\*<\rho\le\sigma$ and put
$R_n(\rho)=\sum_{m=2}^{n-1}|\kappa_{n,m}|\rho^{m-1}n!/(n-1+m)!$. By Proposition 1.1 and dominated
convergence $R_n(\rho)\to g(\rho)=(e^{\rho}-1-\rho)/\rho>g(\tau^\*)=1$, so there is $n_0$ with
$R_n(\rho)\ge1$ for all $n\ge n_0$. (Measured, `scratch/entire2_checks.py`: $R_n$ is increasing in
$n$ and $n_0=87,\,8,\,3$ for $\rho=1.3,\,2,\,2\pi$; at $\rho=\tau^\*$, $R_n\uparrow1$ and never
reaches it — $R_{50}=0.9171$, $R_{200}=0.9783$, $R_{400}=0.9891$ — the boundary case. *Referee round
1: the earlier values $38,5,3$ came from a script that applied the factor $(1+m/k)$ twice; Theorem J
needs only $R_n\to g(\rho)>1$ and is unaffected.*) Define the **non-negative, non-zero** sequence
$$b_n=0\ (n<n_0),\qquad b_n=\rho^{n}/n!\ (n\ge n_0).$$
For $n\ge n_0$ every index $n-1+m$ occurring on the right of (1.1) is $\ge n_0$, so
$\sum_m|\kappa_{n,m}|b_{n-1+m}=b_nR_n(\rho)\ge b_n$; for $n<n_0$ the inequality $b_n=0\le\sum(\cdot)$
is trivial (the strict increase $n-1+m>n$ is what makes the truncation at $n_0$ legitimate). Hence
$b$ satisfies (i); it satisfies every finite iterate as well, because $|\kappa|$ has non-negative
entries, so $b\le|\kappa|b$ gives $|\kappa|b\le|\kappa|^{2}b$ and hence $b\le|\kappa|^{p}b$ for
every $p$. It satisfies (ii) because $\rho\le\sigma$. So
$b\not\equiv0$ is consistent with (i)+(ii): no argument using only (i)+(ii) can force $c\equiv0$. $\square$

**Corollaries.** (a) $\tau^\*$ is not a defect of the round-1 estimate: it is the *exact ceiling* of
the entire majorant family, including all weighted spaces $\ell^\infty_w$ and all iterates of the
majorant operator. (b) For the **majorant** operator $|T|$ and the weight $w_n=\sigma^{n}/n!$ one has
$(|T|w)_n=R_n(\sigma)w_n$ with $R_n(\sigma)\uparrow\sup_nR_n(\sigma)=g(\sigma)$, hence
$(|T|^{p}w)_n/w_n\ge\big(\inf_{k\ge n}R_k(\sigma)\big)^{p}\to g(\sigma)^{p}$ as $n\to\infty$ and
$\big\||T|^{p}\big\|_{\ell^\infty_w}\ge g(\sigma)^{p}\to\infty$ for $\sigma>\tau^\*$.
*This is false for the **signed** $T$ when $p\ge2$* — there it would contradict (c): the certified
$\Lambda_3(M,2\pi)\approx1.0123^{M}$ of §1.3 is a row of $T^{M}$ in exactly that weight, and
$1.0123\ll84.07$. Round 1 §7 (R1) asked for $\|T^{p}\|<1$ for the signed $T$; Theorem J refutes the
*method* (only (i)+(ii) are available to it), not that particular norm inequality. (c) **Any certified $\tau_c>\tau^\*$ must use the signs**, i.e. must
run the row-wise descent of Lemma 6.1 (fixed $j$, $M\to\infty$), where the cancellation lives:
at $\tau=2\pi$ the majorant grows like $g(2\pi)^M=84.07^{\,M}$ while $\Lambda_3(M,2\pi)$ decays.

## 1.3 Certified numerics **[PROVED (computer-assisted)]**

Round 1's §6.3 table was computed in mpmath floating point. It is now recomputed with **no floating
point in the kernel**: `scratch/entire2_t1.py` builds $K^{(M)}_{j,\cdot}$ in **exact rational
arithmetic** (`fractions.Fraction`; (1.1) has rational coefficients, so the kernel is an exactly
defined rational vector), and only the final weighted sum uses **arb ball arithmetic**
(`python-flint` 0.9.0, `ctx.prec = 600`, i.e. $\approx180$ digits, with rigorous enclosures).
Every printed enclosure below is a *proved* enclosure of an exactly defined rational quantity, and
the profile column reports arb **upper endpoints** (`.upper()`). *(Referee round 1: the profile
column previously printed `float(ball)`, which takes the midpoint and discards the radius; the
numerical values are unchanged to the digits shown, but only now is the word "certified" earned.)*

| $M$ | $f_3(M,4)=\Lambda_3(M,4)^{1/M}$ | $f_3(M,2\pi)$ | $\max_n r^{(M)}(n)\le$ | argmax $n-M$ |
|---|---|---|---|---|
| 40  | $[0.744858389\pm3.0\cdot10^{-10}]$ | $[1.21934971\pm8.5\cdot10^{-10}]$ | 618.7478 | 4 |
| 80  | $[0.678389143\pm1.7\cdot10^{-10}]$ | $[1.08739162\pm7.0\cdot10^{-10}]$ | 138.4694 | 2 |
| 160 | $[0.662760345\pm2.0\cdot10^{-10}]$ | $[1.05468065\pm2.1\cdot10^{-9}]$ | 932.2809 | 5 |
| 240 | $[0.652376504\pm2.3\cdot10^{-10}]$ | $[1.03474415\pm3.2\cdot10^{-9}]$ | 662.9343 | 5 |
| 320 | $[0.649367136\pm5.0\cdot10^{-10}]$ | $[1.02583490\pm6.3\cdot10^{-10}]$ | 651.2705 | 4 |
| 400 | $[0.646244778\pm3.2\cdot10^{-10}]$ | $[1.02108335\pm4.9\cdot10^{-9}]$ | 748.6747 | 5 |
| 500 | $[0.645043976\pm1.3\cdot10^{-10}]$ | $[1.01721288\pm1.4\cdot10^{-9}]$ | 898.6056 | 5 |
| 600 | $[0.642074960\pm7.3\cdot10^{-11}]$ | $[1.01234794\pm1.9\cdot10^{-9}]$ | 268.2172 | 7 |

Here $r^{(M)}(n):=|K^{(M)}_{3,n}|\,(2\pi)^{n}/n!$. Every digit of the round-1 table
($0.646245,\ 1.021083$ at $M=400$; $0.642075,\ 1.012348$ at $M=600$; $\ldots$) is confirmed, so
**round 1 §6.3 is upgraded from [NUMERICAL] to a certified computation**; only the extrapolation
$M\to\infty$ remains [NUMERICAL]. (Run time: $12$ s at $M=600$ — the exact-rational descent is
$\sim60\times$ faster than round 1's `entire_descent_grid.py`.)

Two new certified facts about the kernel itself (`scratch/entire2_t1b.py`, `entire2_t1c.py`,
`entire2_t1d.py`):

* **Profile — full scan.** `scratch/entire2_scan.py` computes $\max_n r^{(M)}(n)$ for **every**
  $M\in[4,400]$ and every third $M\in[401,599]$ (464 values of $M$; kernel exact over $\mathbb Q$,
  bound = arb `.upper()`, `ctx.prec = 200`). Results:
  $$\boxed{\ \max_{n}r^{(M)}(n)\ \le\ 1098.1711\ \text{ for all }464\text{ scanned }M\le599;
  \ \text{the scan maximum is at }M=587,\ n-M=5.\ }$$
  **There is a slow upward trend in the envelope**, and 94 of the 464 scanned $M$ exceed $933$:

  | $M$-block | 0–50 | 50–100 | 100–150 | 150–200 | 200–250 | 250–300 | 300–350 | 350–400 | 400–450 | 450–500 | 500–550 | 550–600 |
  |---|---|---|---|---|---|---|---|---|---|---|---|---|
  | block max $\le$ | 706.0 | 847.3 | 931.3 | 976.3 | 1012.8 | 1042.1 | 1060.3 | 1065.5 | 1075.4 | 1083.1 | 996.4 | **1098.2** |
  | at $M=$ | 49 | 98 | 131 | 168 | 215 | 276 | 349 | 355 | 446 | 458 | 545 | 587 |

  (every block maximum has $n-M=5$; the largest sit at odd $M$, which is why the eight tabulated
  $M$ above — all even, all multiples of $20$ — missed them.) The increments between consecutive
  block maxima shrink ($141,84,45,36,29,18,5,10,8,\ldots$), so the data are consistent with slow
  saturation, but **they do not establish boundedness**, and boundedness is exactly (K).
  *Referee round 1: the first draft asserted "$r^{(M)}(n)\le933$ for every $M\le600$, no trend in
  $M$" on the strength of eight sampled $M$; both halves are false — $M=215$ gives $1012.7661$.*
  The profile is a bell in $n-M$ peaking at $n-M=4$–$7$ and falling off super-exponentially
  ($r=40.6,229,532,805,920,850,661,445,263,139,66,29$ for $n-M=1..12$ at $M=201$); it is below
  $10^{-6}$ by $n-M=25$ ($9.3\cdot10^{-7}$ at $M=201$, $9.7\cdot10^{-7}$ at $M=215$, but already
  $2.8\cdot10^{-8}$ at $M=100$ — the decay point is $M$-dependent, and $10^{-8}$ is reached near
  $n-M=28$).
* **Signs.** $\operatorname{sgn}K^{(M)}_{3,n}$ alternates with period $2$ in $n$ across the whole
  support (checked at $M=100,201$ here and at $M=100,201,215$ by the referee), i.e.
  $K^{(M)}_{3,n}=(-1)^{n}|K^{(M)}_{3,n}|$ up to a global sign.

So, empirically, $K^{(M)}_{3,n}\approx(-1)^n\,\varrho_M(n-M)\,n!\,(2\pi)^{-n}$ with a profile
$\varrho_M$ of roughly $M$-independent *shape* but **slowly rising height** — the same $n!(2\pi)^{-n}$
growth as the coefficients of the resolvent symbol $s/(1-e^{-s})$ of Proposition 1.1 **[HEURISTIC:
the elimination kernel is produced by $T$, not by $T_\infty$, and nothing here connects the two]**.

## 1.4 The conditional theorem, and the certified threshold

> **Theorem K (conditional).** Suppose that for each $j\ge2$ there is $C_j<\infty$ with
> $$|K^{(M)}_{j,n}|\ \le\ C_j\,\frac{n!}{(2\pi)^{n}}\qquad\text{for all }M\ge j,\ M+1\le n\le2M.
> \tag{K}$$
> Then every entire solution of (F1) of exponential type $\sigma<2\pi$ is $\Phi(x)=Ax$.

*Proof.* Pick $t\in(\sigma,2\pi)$; type $\sigma$ gives $C$ with $|c_n|\le C\,t^{n}/n!$ for all $n$.
Fix $j\ge2$. By Lemma 6.1 and (K), for every $M\ge j$
$$|c_j|\le\sum_{n=M+1}^{2M}|K^{(M)}_{j,n}||c_n|\le C\,C_j\sum_{n>M}\Big(\frac t{2\pi}\Big)^{n}
=C\,C_j\frac{(t/2\pi)^{M+1}}{1-t/2\pi}\xrightarrow[M\to\infty]{}0 .$$
Hence $c_j=0$ for every $j\ge2$; with $c_0=0$ (round 1 §1) this gives $\Phi=c_1x$. $\square$

Note there is **no interchange of limits**: for each fixed $M$ the display is a finite estimate on
the fixed number $|c_j|$, and only then does $M\to\infty$. Only a one-sided, *uniform in $M$* bound
is needed; the weaker hypothesis $\liminf_M\Lambda_j(M,t)=0$ for each fixed $j$ suffices verbatim.
The bell profile of §1.3 suggests **[HEURISTIC]** that the content of (K) sits at $n-M\lesssim25$;
this is not a reduction, since "negligible" for the tail is itself a uniform-in-$M$ statement.

> **Certified threshold (T1 verdict).** The largest **unconditionally certified**
> $\tau_c$ remains
> $$\tau_c=\tau^\*=1.25643120862617\ldots\quad(\text{root of }e^{\tau}=1+2\tau),$$
> and Theorem J shows this is *sharp for the whole method class*, not an artefact. The value
> $2\pi$ stays **[NUMERICAL]**: Proposition 1.1 produces the same constant *independently* as
> $\operatorname{dist}(0,\{\lambda=1\})$, and Theorem K reduces it to the single uniform estimate
> (K) — which the full scan of §1.3 does **not** support with a flat constant: the envelope of
> $\max_nr^{(M)}(n)$ rises slowly across the scanned range. (K) is therefore **[OPEN]** in a
> sharper way than the first draft of this file suggested.

**Exactly what a full certificate needs.** Three routes, all now precisely stated.

1. **(K) itself** — a uniform-in-$M$ bound on the elimination kernel. A finite computation cannot
   supply it (it is a statement about all $M$), and by Theorem J no majorant recursion in $M$ can
   either: passing from $M$ to $M+1$ multiplies the majorant profile by up to
   $g(2\pi)=84.07$. The full scan of §1.3 makes the target concrete: what must be ruled out is that
   the slowly rising envelope of $\max_nr^{(M)}(n)$ keeps rising without bound. What is needed is an asymptotic analysis of the elimination as $M\to\infty$,
   i.e. of the coefficients of $(\mathrm{Id}-T)^{-1}$, whose symbol is $s/(1-e^{-s})$: a
   Borel/Euler–Maclaurin (Bernoulli-type, $|B_{2n}|\sim2(2n)!(2\pi)^{-2n}$) analysis of the
   *exact* kernel, with the $O(m^{2}/n)$ corrections to Proposition 1.1 controlled.
2. **(R1$'$) The Pólya-space route — the sharp one.** Proposition D gives $|\Phi(x)|\le C(1+|x|)$ on
   $\mathbb R$; with exponential type $\sigma$, Phragmén–Lindelöf in each half-plane gives
   $|\Phi(x)|\le C(1+|x|)e^{\sigma|\operatorname{Im}x|}$, i.e. the conjugate indicator diagram of
   $\Phi$ is contained in the segment $i[-\sigma,\sigma]$ (**[PROVED]**, Proposition 2.1 in §2.2). By Pólya's
   representation $\Phi(x)=\int_{i[-\sigma,\sigma]}e^{xs}\,d\mu(s)$ for a hyperfunction $\mu$ of
   finite order, and $c_nn!=\int s^n d\mu$. On such modes the descent acts by multiplication by
   $\lambda(s)$, and (1.1) becomes $(1-\lambda(s))\mu=0$ plus an $O(1/n)$ correction. Since
   $1-\lambda(s)=(1-e^{-s})/s$ vanishes on $i[-\sigma,\sigma]$ **only if** $\sigma\ge2\pi$, this is
   the exact mechanism of the $2\pi$ threshold, and it explains why $\Phi=Ax$ survives ($\mu=A\delta_0'$,
   killed by neither factor since $\lambda(0)=0$). *What is missing:* a Banach space of
   hyperfunctions on $i[-\sigma,\sigma]$ on which the $O(1/n)$ remainder is compact/small, turning
   "multiplication by a non-vanishing symbol" into an invertibility statement. **[OPEN]**
   Note that a *norm* version of this route cannot reach $2\pi$: $\sup_{|\theta|\le\sigma}|\lambda(i\theta)|<1$
   only for $\sigma<\theta_1=2.3311\ldots$, so a contraction argument on the Pólya space would certify
   $\tau_c=\theta_1$ ($1.86\times\tau^\*$) and no more; reaching $2\pi$ requires a genuine
   *spectral* (non-vanishing) argument, not a contraction.
3. **(R3)** of round 1 (Écalle–Voronin rigidity at $x=\infty$) is unchanged; §3.4 sharpens *where*
   it is needed (the gluing across the repelling petal that Theorem 3.1's converse would require)
   but does not remove it.

---

# 2. (T2) The order-$1$ reduction $\log|\Phi(iy)|=o(|y|)$

Round 1 §7 (R2): if every entire solution of (F1) of exponential type satisfies
$\log|\Phi(iy)|=o(|y|)$, then $h(\pm\pi/2)\le0$; together with $h(0),h(\pi)\le0$ (Proposition D(1))
and trigonometric convexity on the four arcs of length $\pi/2$, $h\le0$ everywhere, so $\Phi$ has
minimal type and Theorem C applies — closing **all** of order $\le1$.

**Verdict: not proved. The obstruction is identified exactly, and it is the same object as in §1.**

## 2.1 (F1) at $x=iy$, and at the two companion points **[PROVED]**

With $\iota(x)=x/(x-1)$ and $C(x)=x^{2}/(x-1)$, (F1) is $\Phi(x)+\Phi(\iota(x))=\Phi(C(x))$. At
$x=iy$, $|y|\to\infty$:

$$\iota(iy)=\frac{1}{1-(iy)^{-1}}=1+\frac1{iy}+\frac1{(iy)^2}+\cdots\ \longrightarrow\ 1,
\qquad
C(iy)=iy+1+\frac{1}{iy-1}=iy+1+O(|y|^{-1}).$$

((F1) is stated for $x>1$; both sides are holomorphic on $\mathbb C\setminus\{1\}$ for entire $\Phi$,
so the identity extends to $x=iy$ by analytic continuation — round 1 Lemma 1.1. The expansion of
$\iota$ is exact, and $C(x)=x+1+\frac1{x-1}$ is an identity, so the $O(|y|^{-1})$ is explicit.
Checked: $y=1000$ gives $\iota=0.999999-0.001000i$, $C-x-1=-10^{-6}-0.001i$;
`scratch/entire2_t2.py`, dps 30.) So on the imaginary axis (F1) says exactly

$$\boxed{\ \Phi\big(iy+1+O(|y|^{-1})\big)-\Phi(iy)\ =\ \Phi\big(\iota(iy)\big)\ =\ \Phi(1)+O(|y|^{-1}).\ }
\tag{2.1}$$

i.e. **a bounded horizontal increment, and nothing else.** This is Proposition D(2)
($\Phi-\Phi\circ\alpha=\Phi\circ\beta$, $\beta(\infty)=1$) read on the imaginary axis; the equation
carries no vertical information whatsoever.

## 2.2 What Phragmén–Lindelöf gives, and that it is sharp **[PROVED]**

> **Proposition 2.1.** Let $\Phi$ be an entire solution of (F1) of exponential type $\sigma$. Then
> its indicator satisfies $h(\theta)\le\sigma|\sin\theta|$; equivalently
> $|\Phi(x)|\le C_\varepsilon(1+|x|)e^{(\sigma+\varepsilon)|\operatorname{Im}x|}$, and the conjugate
> indicator diagram of $\Phi$ is contained in the segment $i[-\sigma,\sigma]$.

*Proof.* $\Psi(x):=\Phi(x)/(x+i)$ is holomorphic on $\{\operatorname{Im}x\ge0\}$, of exponential
type $\le\sigma$ there, and $|\Psi|\le2C$ on $\mathbb R$ by Proposition D(1). The
Phragmén–Lindelöf principle for the indicator in a half-plane **[CITED]** (Levin, *Distribution of
Zeros of Entire Functions*, Ch. I §21–22; Boas, *Entire Functions*, Thm. 6.2.4) gives
$h_\Psi(\theta)\le\sigma\sin\theta$ on $[0,\pi]$; $h_\Phi=h_\Psi$ since $1/(x+i)$ has indicator $0$.
Repeat on the lower half-plane. The last clause is the standard description of the conjugate
indicator diagram as the convex set with support function $h$. $\square$

This is **sharp for the hypotheses used**: $\cos(\sigma x)$ is bounded on $\mathbb R$, of type
$\sigma$, and has $h(\theta)=\sigma|\sin\theta|$ — sharp at *both* $\pm\pi/2$. *(Referee round 1:
the earlier witness $e^{i\sigma x}$ has $h(\theta)=-\sigma\sin\theta$, so it is sharp at $-\pi/2$
only; $\cos$ is the right one.)* So P–L in the half-planes returns exactly the trivial
$h(\pm\pi/2)\le\sigma$; it cannot on its own produce $h(\pm\pi/2)\le0$, and **all** further
information must come from (F1) itself, i.e. from (2.1).

*Sectors give nothing more* **[HEURISTIC]**. Splitting $\{\operatorname{Im}x>0\}$ into sectors and applying P–L
sector-by-sector needs boundary data on the internal rays, which we do not have; and the only rays
on which Proposition D gives data are $\theta=0,\pi$, the boundary of the half-planes already used.
This is an argument by inspection of the available data, not a theorem.

## 2.3 The dynamical obstruction: no orbit connects $\mathbb R$ to $i\mathbb R$ **[PROVED]**

$C$ has a parabolic fixed point at $\infty$: $C(x)=x+1+x^{-1}+O(x^{-2})$, and its inverse branch
$\alpha(x)=x-1-x^{-1}-2x^{-2}-\cdots$ is holomorphic on $|x|>4$. Since
$\operatorname{Im}(-1/x)=\operatorname{Im}(x)/|x|^{2}$, the backward orbit $x_{k+1}=\alpha(x_k)$
started at $x_0=X+iy$ ($X,y>0$) satisfies $\operatorname{Re}x_k=X-k+O(\log)$ and

$$\big|\operatorname{Im}x_k-y\big|\ \le\ \sum_{k}\frac{y+4}{(X-k)^2+y^{2}}+O(y^{-1})\ \le\ \pi+O(y^{-1}),$$

a **bounded** total drift. *(The estimate is a bootstrap, not a direct sum: the increment at step
$k$ is $\operatorname{Im}x_k/|x_k|^{2}+O(|x_k|^{-2})$, and* as long as *$|\operatorname{Im}x_k-y|\le4$
it is $\le(y+4)/((X-k)^{2}+y^{2})$, whose total is $<\pi+O(1/y)<4$ — which closes the bootstrap for
$y$ large. Referee round 1: the earlier one-line version used $\operatorname{Im}x_k\le y$, the very
quantity being bounded.)* Measured (`scratch/entire2_t2.py`): the total drift from $X+iy$ until
$\operatorname{Re}\le0$ is $1.93,1.78,1.86$ for $y=1$ and $X=50,500,5000$; $1.25,1.56,1.61$ for
$y=20$; $0.47,1.38,1.56$ for $y=100$ — always $<2$, and $\to\pi/2$ as $X\to\infty$ with $y$ large.

**Consequence.** Orbits of $C$ are horizontal to bounded error: every orbit meeting the strip
$\{|\operatorname{Im}x-y|<4\}$ stays in it (half-width $4>\pi$; the numerics below show the true
drift is $\to\pi/2$), and the real axis is a union of orbits. Hence
*no orbit joins $\mathbb R$ to $i\mathbb R$ at height $y$ for $|y|\ge4$*, and (2.1) transports
Proposition D's real-axis bound only along $\mathbb R$. What (F1) **does** give is the opposite
implication: iterating (2.1) rightwards,
$$|\Phi(X+iy)|\ \le\ |\Phi(iy')|+C(1+X),\qquad |y'-y|\le\pi+O(y^{-1}),$$
so $\log|\Phi(iy)|=o(|y|)$ would automatically propagate to the whole right half-plane. The
imaginary axis is the *source*, not a consequence.

## 2.4 The method obstruction: $\cos(2\pi x)$, and the same $2\pi$ as in §1 **[PROVED]**

> **Proposition 2.2 (what a P–L / increment argument cannot do).** Let
> $\Phi_0(x)=\cos(2\pi x)$. Then $\Phi_0$ is entire of exponential type $2\pi$; $|\Phi_0|\le1$ on
> $\mathbb R$ (so it satisfies the conclusion of Proposition D(1)); and it satisfies the
> **translation** cocycle identity $\Phi_0(x)-\Phi_0(x-1)\equiv0$ exactly. Yet
> $h_{\Phi_0}(\pi/2)=h_{\Phi_0}(-\pi/2)=2\pi$ (measured $6.2797$ at $r=200$, `scratch/entire2_t2b.py`).
>
> Hence no argument whose inputs are (a) exponential type, (b) the real-axis bound of
> Proposition D(1), and (c) a bounded increment along the **exact translation** $x\mapsto x-1$ can
> prove $\log|\Phi(iy)|=o(|y|)$.

*(Referee round 1: the earlier witness $e^{2\pi ix}$ is wrong — $|e^{2\pi ix}|=e^{-2\pi\operatorname{Im}x}$,
so $h(\pi/2)=-2\pi$ and $h(-\pi/2)=+2\pi$; $\cos(2\pi x)$ is sharp in both directions.)*

**What (c) weakens.** (c) is a **strict** weakening of the true hypothesis (2.1), on two counts:
(2.1) has the increment $\Phi(1)+O(|y|^{-1})$, not $0$, and it is taken along $C$, not along the
exact translation. Proposition 2.2 therefore obstructs *the translation model of* (R2), not (R2)
itself — which is precisely the point: it isolates what the model throws away.

More sharply: for the *exact* translation $T(x)=x-1$ the cocycle equation $\Psi-\Psi\circ T=G$ has an
infinite-dimensional space of entire solutions — add any $1$-periodic entire function, and
$\operatorname{span}\{e^{2\pi ikx}\}_{k\in\mathbb Z}$ realises **every** type in $2\pi\mathbb N$,
the smallest non-zero one being $2\pi$. The true map is $\alpha(x)=x-1-x^{-1}-\cdots$, whose
**formal** Fatou coordinate is $\widehat u(x)=x-\ln x+c+\cdots$; the $\ln x$ multiplies the first
harmonic $e^{2\pi i\widehat u}$ by $e^{4\pi^{2}}$ on a loop around $\infty$ **[HEURISTIC — see
3.4.1: $\widehat u$ diverges, and the monodromy of the *true* Fatou coordinate is the
Écalle–Voronin data, not this factor]**. **The entire content of (R2) is therefore the $x^{-1}$
term in $\alpha$**, which is invisible to any Phragmén–Lindelöf or increment estimate.

> **Coherence with §1 [PROVED for modes].** $\lambda(s)=1\iff e^{-s}=1\iff e^{s(x-1)}=e^{sx}$: the
> exponential modes fixed by the Taylor-side limit operator $T_\infty$ of §1 are **exactly** the
> $1$-periodic exponentials $e^{2\pi ikx}$ — exactly the exponential elements of the kernel of the
> translation cocycle at $x=\infty$. That the $2\pi$ of §1.4 and the obstruction of Proposition 2.2
> are the *same* phenomenon seen at $x=0$ and $x=\infty$ is an interpretation of this coincidence,
> not a theorem.

## 2.5 What would close (R2)

Any proof must use $\alpha\ne T$ quantitatively. Two shapes:

* **(R2a)** Show that $\Psi:=$ (a putative solution of type $\sigma\in(0,2\pi]$ with $h(\pi/2)=\sigma$)
  forces, via (2.1) iterated along a full loop $\arg x:0\to2\pi$ at $|x|=R$, the monodromy factor
  $e^{2\pi\sigma}\ne1$ — i.e. transport the argument of §7 (R3) of round 1 from the formal Fatou
  coordinate to an $L^\infty$ estimate on a circle. This is a *global* (loop) argument, so it
  escapes Proposition 2.2. **[OPEN]**
* **(R2b)** A Carlson-type theorem on the finite-difference form $(\Delta^kd)(k)=(-1)^kd_k$,
  $d_n=nc_n$ (round 1 §1). Carlson's theorem needs type $<\pi$ *on the imaginary axis* — exactly the
  quantity to be estimated — so it is circular unless a different interpolant is used.
  **[OPEN, unexplored]**

---

# 3. (T3) The resurgent dictionary and a conjecture

## 3.1 The variable dictionary **[PROVED]** — and where the factor $2$ lives

`reading_c_round2.md` works with $z\in\mathbb D$, $u=1-z$, $\omega=2/u$, $f(u)=u-\frac{u^2}2$,
$F(\omega)=\frac{\omega^2}{\omega-1}$; `characterization_entire.md` works with $x$ and
$C(x)=\frac{x^{2}}{x-1}$, $\iota(x)=\frac x{x-1}$. The two are **the same objects**:

$$\boxed{\ x=\omega=\frac{2}{1-z}=\frac2u,\qquad t:=\frac1x=\frac u2 .\ }$$

Indeed $z\mapsto-z$ becomes $x\mapsto\frac2{1+z}=\iota(x)$, and $\zeta(z)=\frac{1+z^{2}}2$ becomes
$x\mapsto x\cdot\iota(x)=\frac{x^2}{x-1}=C(x)$; so $(E)$ [$D(z)+D(-z)=D(\zeta z)$] **is** (F1) with
$D(z)=\Phi(x)$, and $F=C$ literally. Three special points:

| $z$ | $u$ | $x$ | $t=1/x$ | rôle |
|---|---|---|---|---|
| $1$ | $0$ | $\infty$ | $0$ | parabolic fixed point of $C$; Fatou coordinate; Stokes data |
| $-1$ | $2$ | $1$ | $1$ | where the cocycle germ $\mathcal B_R$ lives |
| $\infty$ | $\infty$ | $0$ | $\infty$ | where the Taylor system $(E_k)$ and $c_n$ live |

In the chart $t=1/x$ **both maps are exact and elementary**:
$$\boxed{\ \iota:\ t\mapsto 1-t\quad(\text{an affine involution}),\qquad C:\ t\mapsto t-t^{2}.\ }$$
$f(u)=u-\frac{u^{2}}2$ is $C$ read in $u=2t$ — this **is** the factor $2$. Concretely
`reading_c_round2.md` S2.1's Borel kernel $e^{-4\pi ik/u}$ is
$$e^{-4\pi ik/u}=e^{-2\pi ikx}, $$
so **the Stokes frequencies of the parabolic cocycle are $2\pi ik$ in the variable $x$, i.e. $4\pi ik$
in $u$**; and $\alpha(u)=\frac2u+\ln u+h=x-\ln x+\ln2+o(1)$ is exactly round 1 §7.3's Fatou
coordinate. So $2\pi$ in `characterization_entire.md` and $2\pi ik$ in `reading_c_round2.md` are
the *same* constant in the *same* variable — no factor $2$ separates them.
Moreover, by §1.1 these are the same $2\pi$ once more: $\lambda(s)=1\iff e^{s(x-1)}=e^{sx}\iff
s\in2\pi i\mathbb Z$.

## 3.2 Where the $\pi$ of §6.2 sits **[NUMERICAL / OPEN]**

Round 1 §6.2/6.2b measure the *Taylor* series at $x=0$ ($t=\infty$, the third point of the table):
$|c_n|\asymp A\,n!\pi^{-n}/n=A(n-1)!\pi^{-n}$, signs of period $4$, Borel singularities at $\pm i\pi$,
pushed to $\pm i(2p+1)\pi$ by tuning $p$ free odd coefficients. This is a **different local
structure from the parabolic one** — it is the Borel plane conjugate to $x$ *at $x=0$*, not the
Fatou/Stokes plane at $x=\infty$ — so the two constants are not related by a change of variable.
What is true, and worth recording, is the **parity pattern**:

$$\underbrace{\pm i(2p+1)\pi}_{\text{Taylor side, }x=0,\ \text{odd multiples}}\qquad\text{vs.}\qquad
\underbrace{2\pi ik=\pm i(2p)\pi}_{\text{Stokes side, }x=\infty,\ \text{even multiples}}$$

both lie in $i\pi\mathbb Z$, and the two halves are exactly complementary. **Heuristic for the
parity** (not a proof): $\iota$ is an *involution* with multiplier $-1$ at each of its two fixed
points $x=0$ and $x=2$ ($\iota'(x)=-(x-1)^{-2}$), and (F1) reads $2\Phi_{+}=\Phi\circ C$ where
$\Phi_\pm$ are the $\iota$-(anti)invariant parts. So $\Phi_+$ is determined and $\Phi_-$ is free —
this *is* Proposition 1.2's "$c_{2k}$ determined, odd $c$ free", and it is `reading_c.md` P4's
"the free datum is the odd part" ($z\mapsto-z$ **is** $\iota$). A multiplier $-1$ halves the natural
frequency lattice $2\pi i\mathbb Z\to i\pi\mathbb Z$, with the anti-invariant (free) sector carrying
the odd half. **[OPEN]** Making this exact — deriving $|c_n|\asymp A(n-1)!\pi^{-n}$ from the germ
$t\mapsto1-t$, $t\mapsto t-t^2$ at $t=\infty$ — is a clean, self-contained question.

## 3.3 The correspondence of free data **[PROVED]**

| `characterization_entire.md` | `reading_c*.md` |
|---|---|
| $\Phi$ entire, $(F1)$ | $D=\Phi\circ(2/(1-\cdot))$, holomorphic on $\mathbb C\setminus\{1\}$, $D(\infty)=0$, solving $(E)$ |
| known solutions $\Phi_{\rm id}=x$, $\Phi_{\ln}=\ln x$ | $D_1,D_2$ |
| $R:=\Phi-Ax-B\ln x$, $A,B$ fixed by $\mathcal B_R=O(u^{2})$ | $R=D-g_0D_1-(2g_1-g_0)D_2$ |
| $\Phi\circ\iota$ at $x=\infty$ | $\mathcal B_R(u)=R(-1+u)$, the cocycle germ at $z=-1$ |
| $\Phi-\Phi\circ\alpha=\Phi\circ\beta$ (Prop. D(2)) | $\mathcal D_R\circ f-\mathcal D_R=\mathcal B_R$ |
| free data $c_1$ and all odd $c_{2j+1}$ (Prop. 1.2) | the free **odd part** $O$ of $D$ (P4) |
| even $c_{2k}$ determined | even part $=\frac12R\circ\zeta$ determined |
| Fatou coordinate $u(x)=x-\ln x+c+o(1)$ (§7.3) | $\alpha(u)=\frac2u+\ln u+h(u)$ |
| $\Lambda$-freedom: $1$-periodic functions of $u(x)$ | $\Lambda\in\mathcal O(\mathbb C^{*})$, $L=\Lambda\circ\alpha$ — **on the attracting petal only** (S1.1's warning: $P_\theta$ meets no part of $P_{\rm rep}$) |

## 3.4 What (C0), (C1b), (C2) become for **entire** $\Phi$

The entire hypothesis is *much* stronger than Reading C's (holomorphic on $\mathbb D$, ray-analytic):
$\Phi$ is single-valued on a **full punctured neighbourhood of the parabolic point** $x=\infty$. It
is tempting to conclude that this supplies the gluing round 1 §7 (R3) said was missing. **It does
not**, and the first draft of this file claimed otherwise; that claim is withdrawn here (3.4.1).

> **Theorem 3.1 (forward direction) — [PROVED].** Let $\Phi$ be an entire solution of (F1),
> $R=\Phi-Ax-B\ln x$ normalised so that $\mathcal B_R=O(u^{2})$, and let $\mathcal S$ be the Stokes
> obstruction of `reading_c_round2.md` S2.1 for the cocycle $\mathcal B_R$ at $x=\infty$. Then
> $$\Phi(x)=Ax\ \Longrightarrow\ \mathcal S(\mathcal B_R)=0 .$$
> **The converse $\mathcal S(\mathcal B_R)=0\Rightarrow\Phi=Ax$ is [OPEN]**; it is exactly (C1b)
> together with a gluing across the repelling petal.

*Proof.* $\Phi=Ax$ gives $R\equiv0$, hence $\mathcal B_R\equiv0$ and $\mathcal S(\mathcal B_R)=0$
by linearity of $\mathcal S$. $\square$

### 3.4.1 Why the converse does **not** follow from entirety alone **[withdrawn claim]**

The first draft of this file argued: $\mathcal S(\mathcal B_R)=0$ makes $\mathcal D_{\rm att}=\mathcal D_{\rm rep}
=\mathcal E$ convergent (S3.1), so $\Lambda\circ\alpha=\Phi-Ax-B\ln x-\mathcal E(2/x)$; then the loop
$x\mapsto xe^{2\pi i}$ sends $\alpha=x-\ln x+\ln2+o(1)$ to $\alpha-2\pi i$, i.e. $q\mapsto qe^{4\pi^2}$,
giving $\Lambda(qe^{4\pi^{2}})=\Lambda(q)-2\pi iB$, hence $B=0$ and $\Lambda\equiv a_0$, hence
$\Phi=Ax$. **The monodromy step is invalid.** It requires the *analytic* Fatou coordinate $\alpha$ to
be defined, with that monodromy, on a full punctured neighbourhood of $x=\infty$; and
`reading_c_round2.md` S2.3 (line 73 there) proves precisely that this fails for **this** germ:

> "$\mathcal S(\mathcal B_0)=0$ iff … $\alpha=\frac2u+\ln u+h$ is an analytic Fatou coordinate on a
> full punctured neighbourhood of $0$, iff $f$ is analytically conjugate to its formal normal form,
> i.e. its Écalle–Voronin horn maps are linear. For $f\cong(v\mapsto v+v^{2})$ **this is false**."

Only the *formal* $\widehat\alpha=x-\ln x+\ln2+\sum$ has the clean $-2\pi i$ monodromy, and it is
divergent ($1$-summable); the two lateral Borel sums differ by exactly the Stokes/horn data. **The
monodromy of the true Fatou coordinate around a parabolic point *is* the Écalle–Voronin invariant**,
so the previous parenthetical "no Écalle–Voronin classification is needed" was exactly backwards:
the E–V data is what the step silently used. Two further gaps in the same argument:

1. `reading_c_round2.md` S1.3 supplies $\Lambda$ from the split $\mathcal D_R=\mathcal D_{\rm att}
   +\Lambda\circ\alpha$ **on the attracting petal $P_\theta$ only**, and S1.1's standing warning is
   that $P_\theta$ "contains **no** part of $P_{\rm rep}$". Any loop around $\infty$ must cross the
   repelling side, where the split uses a *different* pair $(\Lambda_{\rm rep},\alpha_{\rm rep})$;
   the two representations are related by the horn maps, not by $\alpha\mapsto\alpha-2\pi i$.
2. $\mathcal S(\mathcal B_R)=0$ says the **linear** cocycle $\mathcal B_R$ is an analytic coboundary.
   S2.3 is explicit that this "does not *formally* imply anything about" the germ $f$'s own class
   ("a different object"), so it cannot be upgraded into normalisability of $f$.

**What survives, and is worth keeping as motivation.** For the *model* germ (an analytic $\alpha$,
$q\mapsto qe^{4\pi^{2}}$) the computation above does force $B=0$ and $\Lambda\equiv a_0$, and then the
last step is clean and unconditional: $\Phi(x)=Ax+a_0+\mathcal E(2/x)$ near $\infty$ makes $\Phi-Ax$
a bounded entire function, hence constant, and $c_0=0$ kills it. So the converse is missing exactly
one input — an Écalle–Voronin rigidity statement gluing the two petals — which is what round 1
§7 (R3) already identified. **(R3) has been relocated to a sharper place, not removed.**

Consequently, in the entire setting:

* **(C0) / (C1a)** ["$\Lambda\equiv$ const"] — **[OPEN]**. The first draft's claim that entirety proves it,
  and that it is implied by (C1b), rested on the withdrawn monodromy step; with that step gone,
  nothing here decides it, and the independence of (C1a) and (C1b) established for Reading C
  (`reading_c_round2.md` Q5; `reading_c_numerics.md` §4 exhibits "(C1a) holds, (C1b) fails") is not
  known to break for entire $\Phi$ either. What *is* true is that a non-constant $\Lambda$ would
  contribute $e^{2\pi ik\alpha}\approx e^{2\pi ikx}x^{-2\pi ik}$ — multi-valued and of type
  $2\pi|k|$ — so entirety is a genuine constraint on it; turning that into a proof is the open step.
* **(C1b)** [$\mathcal S(\mathcal B_R)=0$] — **[OPEN]**; by Theorem 3.1 it is *necessary* for
  $\Phi=Ax$, and it is the main remaining obstruction, but the equivalence with §7.4 claimed in
  round 1 is **not** established (3.4.1). It is the vanishing of a countable family of linear functionals: the
  Fourier–Borel transform of the cocycle $\mathcal B_R=R\circ\iota$ at the frequencies $2\pi ik$, i.e.
  (S2.1 rewritten in the $x$-chart via $u=2/x$)
  $$a^{\pm}_k=-\int_\gamma R\big(\iota(x)\big)\,e^{-2\pi ikx}\,x^{\,2\pi ik}\,e^{-2\pi ikh}\,\alpha'(x)\,dx ,$$
  $\gamma$ a bi-infinite $C$-orbit path through the overlap sector $V^{\pm}$ at $x=\infty$.
* **(C2)** ["analytic at both $\pm1$ $\Rightarrow$ $R\equiv0$"] — **[PROVED]** in the entire setting,
  and trivially so: "$R$ analytic at $z=1$" means $\Phi(x)=Ax+B\ln x+(\text{holomorphic at }x=\infty)$;
  single-valuedness of the entire $\Phi$ forces $B=0$, and then $\Phi-Ax$ is bounded near $\infty$
  and entire, hence constant, so $\Phi=Ax$ ($c_0=0$). (`reading_c.md` P13 proves the analogue by a
  maximum-principle iteration; round 1 Prop. 2.1 is the polynomial version.) So (C2) is **not**
  where the difficulty lies for entire solutions.

## 3.5 The conjecture

> **Conjecture E (resurgent form of `characterization.md` §7.4).**
> *For every entire solution $\Phi$ of (F1) the Stokes data of its parabolic cocycle at $x=\infty$
> vanish at every frequency $2\pi ik$, $k\ne0$ — equivalently all alien derivatives
> $\Delta_{2\pi ik}\widehat{\mathcal D}$ of the formal solution at $x=\infty$ vanish; and, together
> with an Écalle–Voronin rigidity statement gluing the two petals, this forces $\Phi(x)=Ax$.*

By Theorem 3.1 the vanishing is **necessary**. It is **not** known to be sufficient: the round-1
claim of equivalence with §7.4 rested on the monodromy step withdrawn in 3.4.1, so Conjecture E as
stated is a conjecture about the Stokes data *plus* a conjectured gluing. Three remarks.

1. **It is a statement about which cocycles the global object produces**, exactly as
   `reading_c_round2.md` S3.6/Q7 concluded: $\mathcal S\not\equiv0$ on ray-analytic cocycles, so no
   local theorem can give it. The extra input available here and *not* in Reading C is entirety —
   which, so far, buys (C2) (§3.4) and nothing more that is proved. What is left must come from the
   interaction of the two ends: the Taylor system at $x=0$ (§6.2b's tuning) and the Stokes data at
   $x=\infty$.
2. **The two ends are linked by §1.** The descent symbol $\lambda(s)=(e^{-s}-1+s)/s$ is computed from
   the Taylor system at $x=0$, yet $\lambda(s)=1$ exactly at the Stokes frequencies $s=2\pi ik$ of
   the parabolic point at $x=\infty$, and the descent kernel decays at the rate $\tau/2\pi$ set by
   the nearest of them. A proof of Conjecture E along these lines would run: entirety of type
   $<2\pi$ $\Rightarrow$ (K) of §1.4 $\Rightarrow$ $c_j=0$; and type $\ge2\pi$ is exactly where the
   first Stokes frequency becomes available.
3. **Resurgence input [CITED].** Dudko–Sauzin (*The resurgent character of the Fatou coordinates of
   a simple parabolic germ*, C. R. Math. Acad. Sci. Paris **352** (2014) 255–261, arXiv:1307.8093 —
journal data as given in `reading_c_round2.md`, which also records that arXiv:1307.8095 carries
*no* journal reference) give
   $2\pi i\mathbb Z$-resurgence and $1$-summability of the formal Fatou coordinate of a simple
   parabolic germ — here $t\mapsto t-t^{2}$, i.e. $u\mapsto u-\frac{u^2}2$, i.e. $C$ at $x=\infty$;
   and *On the resurgent approach to Écalle–Voronin's invariants* (arXiv:1307.8095) supplies the
   method for the invariants. As `reading_c_round2.md` notes, the extension to a general **linear**
   cocycle is standard but not stated there.

## 3.6 Reproduction

```
cd /home/ethos/Math/operator_theory
.venv/bin/pip install python-flint          # arb ball arithmetic (0.9.0)
.venv/bin/python scratch/entire2_symbol.py  # lambda(s), theta_1, tau*, g(2pi)            (§1.1)
.venv/bin/python scratch/entire2_checks.py  # Prop 1.1 identity over Q; R_n -> g(rho)      (§1.1-1.2)
.venv/bin/python scratch/entire2_t1.py      # certified Lambda_3(M,t), M<=140            (§1.3)
.venv/bin/python scratch/entire2_t1b.py     # kernel profile r(n)                        (§1.3)
.venv/bin/python scratch/entire2_t1c.py     # certified table + max profile, M<=600 (12s) (§1.3)
.venv/bin/python scratch/entire2_t1d.py     # sign pattern of K_{3,n}                      (§1.3)
.venv/bin/python scratch/entire2_scan.py 4 400 1   # FULL profile scan, certified upper bnds (§1.3)
.venv/bin/python scratch/entire2_scan.py 401 600 3 # ... continued, step 3                   (§1.3)
.venv/bin/python scratch/entire2_scan_summary.py   # envelope table + true sup of the scan   (§1.3)
.venv/bin/python scratch/entire2_t2.py      # (F1) at x=iy; backward-orbit drift           (§2)
.venv/bin/python scratch/entire2_t2b.py     # indicators of e^{2 pi i x} and cos(2 pi x)   (§2.4)
```
