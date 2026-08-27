# Reading C — numerical evidence

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

*Card 035e899b, numerical sub-task. Scripts:* `tests/test_reading_c_numerics.py` *(parts 1–3),*
`tests/test_reading_c_numerics2.py` *(parts 4–5); run the first with* `--full` *(24/24 checks pass,
~10 min).* For $D$ holomorphic on $\mathbb D$ obeying (E), $D(z)+D(-z)=D(\zeta(z))$ with
$\zeta(z)=\frac{1+z^{2}}2$, put $G(z):=D(\zeta(z))-D(z)=D(-z)$. The span members $D_1=\frac2{1-z}$
and $D_2=\ln\frac2{1-z}$ have $G$ analytic at $z=+1$ (i.e. $D$ analytic at $z=-1$); can a non-span
solution?

## 0. Method

Every bounded solution with odd part $P$ is given in closed form by

$$(\mathrm{CF})\qquad D(z)=P(z)+\sum_{j\ge1}2^{-j}P\bigl(\zeta^{\circ j}(z)\bigr),$$

($\zeta$ is even, so every term after the first is even and the odd part is $P$; (E) holds
termwise). It converges locally uniformly on $\mathbb D$, and geometrically *uniformly on
$\overline{\mathbb D}$ only when $P$ is bounded there* — true for the $P=z,z^{3}$ used here, false
in general ($D_1$ has $O_1(z)=\frac{2z}{1-z^{2}}$, unbounded on $\overline{\mathbb D}$). This
replaces the Taylor system $(\star)$ of Theorem 2 by a fast orbit sum and is the engine for
everything below. Checks (part 1 of the script): it reproduces the published $c_0,\dots,c_8$ of the
$y=e_1$ solution to $4\cdot10^{-11}$ (their printed precision), satisfies $(\star)$ for $m\le30$ to
$8\cdot10^{-68}$ and (E) to $3\cdot10^{-67}$, and agrees with the Neumann solver of
`tests/test_characterization.py`. Three tools follow: **coefficients** $c_n$, $n\le2000$, at 80 dps
by DFT of $(\mathrm{CF})$ on $|z|=1$, $M=4096$ nodes (aliasing $<10^{-80}$; even
$c_{2000}\approx8\cdot10^{-49}$ keeps $\ge30$ digits); **Taylor jets** $d_k$ at any $z_0\in\mathbb D$,
by iterating the truncated series $S\mapsto(1+S^{2})/2$ and summing $(\mathrm{CF})$ — each term is
bounded by the disc, so nothing cancels; and a **radius estimator**, least squares
$\ln|d_k|=A+Bk+C\sqrt k+E\ln k$, $R=e^{-B}$, calibrated in §1. Data: odd parts $P=z$ ($y=e_1$) and
$P=z^{3}$ ($y=e_3$), both entire, so Prop. 2.5(iv) applies: $D$ is analytic at $+1$ iff it is at
$-1$.

## 1. Continuation across $z=-1$: Taylor radius at $z_0=-1+\delta$

$K=140$ jet coefficients at 60 dps, fit window $k\in[46,140]$; $e_1$ and $e_3$ give identical radii
to all digits shown (see §5). Calibration of the estimator: $R=1.000398$ for the $e_1$ solution at
$z_0=0$ (true value 1).

| $\delta$ | $R$ ($e_1$, $e_3$) | $R/\delta$ | control $D_2$ | exact $2-\delta$ |
|---|---|---|---|---|
| 0.20 | 0.1999288 | 0.9996 | 1.800000 | 1.80 |
| 0.10 | 0.0998073 | 0.9981 | 1.900000 | 1.90 |
| 0.05 | 0.0497079 | 0.9942 | 1.950000 | 1.95 |
| 0.02 | 0.0196486 | 0.9824 | 1.980000 | 1.98 |
| 0.01 | 0.0097195 | 0.9720 | 1.990000 | 1.99 |

$R(\delta)=\delta$ to within 3 % (the drift at $\delta=0.01$ is finite-$K$ bias, not a gap): the
expansion at $-1+\delta$ reaches exactly as far as $z=-1$ and no further, while the control $D_2$
keeps $R=2-\delta$. **This is a calibration, not new evidence**: for $e_1$, Prop. 2.5 already forces
$\delta\le R\le\delta$ (singular at $-1$, nothing else singular in $\overline{\mathbb D}$), so the
table tests the method against a known answer; the new content is the verdict for $e_3$ and the
mixed-sign combinations of §5.

## 2. Coefficient asymptotics — the constant in Prop. 2.5(ii)

Fitting $\ln c_n=A+B\sqrt n+C\ln n$ (even $n$; identical $B,C$ for $e_1,e_3$) gives
$(B,C)=(-2.353761,-1.1228)$ on $200\le n\le1400$ (rms $1.4\cdot10^{-4}$), $(-2.354276,-1.1151)$ on
$[600,2000]$, $(-2.354388,-1.1130)$ on $[1000,2000]$ (rms $2.2\cdot10^{-6}$):
$B\to-2\sqrt{2\ln2}=-2.3548200\ldots$, explaining the "drifting constants" of Prop. 2.5(ii) — the
two-parameter fit $a-b\sqrt n$ absorbs a $\log$ correction. The exponent $C$ is **fitted only**:
$C=-1.10\pm0.02$ over these windows (adding a $1/\sqrt n$ term stabilises it at $-1.097$). Heuristic
source of $B$: $\zeta$ is the offspring p.g.f. of a *critical binary branching process*, so
$c_n=\sum_j2^{-j}\mathbb P(X_j=n)$ with $\mathbb P(X_j=n)\approx\frac4{j^{2}}e^{-2n/j}$, and the
saddle $j^{*}=\sqrt{2n/\ln2}$ gives $c_n\approx e^{-2\sqrt{2n\ln 2}}$. The same heuristic predicts
the prefactor $n^{-3/4}$ (Laplace: $\frac4{j^{*2}}\sqrt{2\pi/\varphi''}\propto n^{-1}n^{1/4}$),
which does **not** match the fitted $n^{-1.10}$: the $\sqrt n$ rate is explained, the power is not.

## 3. Fatou coordinate

*Notation.* This $\alpha$ is the Fatou coordinate of reading_c.md L1.4 (reading_c_part1.md uses no Fatou coordinate; its $\alpha,\beta$ are real interval endpoints),
$\alpha(u)=\frac2u+c_1\ln u+h(u)$ with $c_1=+1$; the $c_n$ here are Taylor coefficients of $D$, the
$\hat c_h$ Fourier coefficients of $F$ — neither is that $c_1$.

In $u=1-z$ the map is $u\mapsto u-u^{2}/2$; solving $\alpha(u-u^{2}/2)=\alpha(u)+1$ order by order
forces the $\ln$ term and gives $\alpha(u)=\frac2u+\ln u+\frac14u +\frac1{12}u^{2}+\frac{13}{288}u^{3}+\cdots$.
Evaluated as $\alpha(u)=\tilde\alpha(u_n)-n$ with $n=400$ steps, $\alpha(\zeta)=\alpha+1$ holds to
$10^{-35}$, stable in $n$ to 30 digits. With $F(\alpha):=D(z(\alpha))$ (so
$F(\alpha+1)-F(\alpha)=G(z(\alpha))$, verified to $10^{-30}$):

| $\alpha$ | $D_1$ | $D_2$ | $F_{e_1}$ | $\Delta F_{e_1}$ | $F_{e_3}$ | $\Delta F_{e_3}$ |
|---|---|---|---|---|---|---|
| 10 | 11.7231 | 2.46156 | 1.68400550 | 0.0252126 | 1.19517774 | 0.0540967 |
| 14 | 16.0500 | 2.77571 | 1.76470067 | 0.0139215 | 1.37431983 | 0.0326857 |

The span members grow ($F_1\sim\alpha$, $F_2\sim\ln\alpha$); the new solutions are **bounded**,
$F\to D(1)=2$, with $\Delta F=O(\alpha^{-2})$. First Fourier coefficient $|\hat c_1|$ of $F$ over
one period $[\beta,\beta+1]$ (16 nodes):

| $\beta$ | $D_1$ | $D_2$ | $e_1$ | $e_3$ |
|---|---|---|---|---|
| 20 | 1.677e-01 | 7.328e-03 | 1.182e-03 | 2.972e-03 |
| 40 | 1.640e-01 | 3.767e-03 | 3.312e-04 | 9.061e-04 |
| 80 | 1.621e-01 | 1.925e-03 | 8.936e-05 | 2.556e-04 |
| 160 | 1.612e-01 | 9.775e-04 | 2.343e-05 | 6.861e-05 |

Every entry equals $|F'(\beta)|/2\pi$ to a few percent ($\to1/2\pi$ for $D_1$, $\sim1/2\pi\beta$ for
$D_2$, $\sim4/2\pi\beta^{2}$ for $e_1,e_3$: ratios per doubling $3.57,3.71,3.81\to4$), and $|\hat c_2|/|\hat c_1|=0.51$
throughout, as for a smooth ramp. So **no 1-periodic component is visible above the smooth trend** —
with the caveat that a parabolic Fatou coordinate's periodic part is $O(e^{-2\pi\beta})$ ($10^{-55}$
at $\beta=20$), far below this resolution.

## 4. The singularity at $z=+1$ is not of span type

Solving $D(1-u)=A/u+B\ln(1/u)+C$ on triples $u=10^{-i},10^{-i-1},10^{-i-2}$ (rows $i=1,5$; the
intermediate rows interpolate monotonically):

| $i$ | $A$ ($e_1$) | $B$ ($e_1$) | $C$ ($e_1$) | $A$ ($e_3$) | $B$ ($e_3$) | $C$ ($e_3$) |
|---|---|---|---|---|---|---|
| 1 | $-1.89\cdot10^{-4}$ | $8.16\cdot10^{-2}$ | 1.6230690 | $-5.03\cdot10^{-4}$ | $2.20\cdot10^{-1}$ | 0.9799344 |
| 5 | $-2.00\cdot10^{-12}$ | $8.60\cdot10^{-6}$ | 1.9998812 | $-6.00\cdot10^{-12}$ | $2.58\cdot10^{-5}$ | 1.9996436 |

$A,B=O(u)\to0$, $C\to D(1)=2$: **no pole, no logarithm.** What is left is smooth and of one sign,
$2-D(1-u)=2P'(1)u+O(u^{2})$ ($2u$ for $e_1$, $6u$ for $e_3$; residuals $-0.999u^{2}$ resp.
$-8.99u^{2}$, monotone, no oscillation down to $u=10^{-7}$). The one-sided Taylor coefficients
$g_k=D^{(k)}(1)/k!=\sum_n\binom nk c_n$ (positive terms, cancellation-free) are finite for every $k$
— $D\in C^\infty(\overline{\mathbb D})$, Cor. 2.2 — while $g_k^{1/k}$ grows *linearly*:
$g_2=1.0000$, $g_8^{1/8}=1.9800$, $g_{14}^{1/14}=3.3985$, $g_{38}^{1/38}=9.4524$, slope $0.2535$
against the branching-saddle prediction $1/(2e\ln2)=0.2654$. So the Taylor series *at* $z=1$ has
radius $0$; and since $(g_k/k!)^{1/k}$ stays bounded (rising slowly through $0.60$ at $k=24$ to
$0.72$ at $k=44$), i.e. $g_k\approx k!\,q^{k}$, the divergence is **Gevrey-1**, matching
reading_c.md L5.6 — invisible to any finite-order pole/log fit.

## 5. Do linear combinations cancel the singularity?

Prop. 2.5 uses Pringsheim, which needs $c_n\ge0$, so a combination $D_{e_1}-\lambda D_{e_3}$ is not
covered. Numerically the coefficient ratio is constant to $2\cdot10^{-34}$ (our precision floor)
over $n=1000,\dots,2000$: $c_n(e_1)/c_n(e_3)=\lambda= 0.09295565690643877031269675\ldots$, so the
two carry the *same* leading singular germ at $z=\pm1$ up to amplitude — which is why §1 returns
identical radii. But the difference $c_n(e_1)-\lambda c_n(e_3)$ does **not** decay geometrically:
$\ln|\cdot|$ is fitted by $\approx-5.4\sqrt n$ (max residual $4.24$, from sign changes) against
$16.92$ for a geometric model, and it changes sign at $n=66,76,86,98,110,122,136,150,\dots$ — zeros
equally spaced in $\sqrt n$ with gap $0.588\approx\pi/5.34$, i.e. a second, oscillatory mode $\sim e^{-b_2\sqrt n}\cos(\omega\sqrt n+\varphi)$,
$b_2\approx5.4$, $\omega\approx5.34$. Sub-exponential decay means the radius is still exactly $1$:
**the combination is still singular at $\pm1$.**

## What the numerics indicate

1. For the odd data $e_1$ and $e_3$ the solution is singular at $z=-1$ (Taylor radius at $-1+\delta$
   equal to $\delta$), so $G$ is singular at $z=+1$: neither continues across. For $e_1$ this is
   forced by Prop. 2.5 and only calibrates the method; $e_3$ is new.
2. The singularity is of a new type — bounded, $C^\infty$ up to the boundary, no pole and no
   logarithm, $c_n\asymp n^{-1.10\pm0.02}e^{-2\sqrt{2\ln2\,n}}$ (power fitted, not explained;
   Gevrey-1 at $z=1$) — so it cannot be cancelled against the span members, whose singularity at
   $z=1$ is a pole resp. a logarithm.
3. Linear combinations do not help: the leading singular amplitudes are proportional with one
   constant $\lambda=0.0929556569\ldots$, but subtracting it leaves a second, oscillatory
   sub-exponential mode; the radius stays $1$.
4. In the Fatou coordinate these solutions are bounded with $\Delta F\to0$ like $\alpha^{-2}$,
   against $\alpha$ and $\ln\alpha$ for the span; no 1-periodic component is detectable above the
   smooth trend (a genuine one would be $O(e^{-2\pi\alpha})$, below this test's resolution).

None of this is a proof: item 1 is the numerical input isolated by Prop. 2.5(ii), and items 2–4
sharpen it.
