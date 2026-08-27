# Entire solutions of the one-strip degeneracy equation

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

*Companion to `characterization.md` §7, items 4 and 5. Card `1994e191`.*

*__Referee round 1__ (2026-08-26, `characterization_entire_REFEREE.md`): Theorem C holds as stated;
Theorem E holds after the analytic-continuation step now inserted in §5; Claim F was wrong by one
power of $n$ and is corrected below; Claim G's supporting monotonicity statement was false and is
corrected; a falsification test the first draft said had not been run has now been run (§6.2b) and
produced no counterexample. All referee scripts were reproduced independently.*

**Question (characterization.md §7.4).** Is $\Phi(x)=Ax$ the only **entire** solution of the
first-strip degeneracy equation

$$\Phi(a)+\Phi(b)=\Phi(ab)\quad\text{whenever }a+b=ab,
\qquad\text{i.e.}\qquad
\Phi(x)+\Phi\!\Big(\tfrac{x}{x-1}\Big)=\Phi\!\Big(\tfrac{x^{2}}{x-1}\Big)\ \ (x>1)?
\tag{F1}$$

**Status after this note: still open in general, but reduced to a sharp growth question, and
closed below an explicit growth threshold.** Everything below is labelled
**[PROVED]** (complete proof given here), **[NUMERICAL]** (high-precision evidence, script named),
or **[OPEN]**.

## 0. Scorecard

| # | Statement | Label |
|---|-----------|-------|
| A | The Taylor system of (F1) at $x=0$ is $c_0=0$ and, for $k\ge1$, $\sum_{m=1}^{k}(-1)^m(k+m)\binom{k}{m}c_{k+m}=0$; equivalently $(\Delta^k d)(k)=(-1)^k d_k$ with $d_n=nc_n$. The free coefficients are exactly $c_1$ and **all** odd $c_{2j+1}$; $c_0=c_2=0$ and every even $c_{2k}$ is determined. | **[PROVED]** |
| B | The only **polynomial** solution is $\Phi=Ax$. | **[PROVED]** |
| C | **Main.** Every entire solution of exponential type $<\tau^\*=1.25643120862617\ldots$ (the positive root of $e^{\tau}=1+2\tau$) is $\Phi=Ax$. In particular every entire solution of order $<1$, and every entire solution of order $1$ and minimal type, is $Ax$. | **[PROVED]** |
| D | Every entire solution satisfies $\Phi(x)=O(|x|)$ on the **whole** real axis, and $\Phi-\Phi\circ\alpha$ extends holomorphically to $x=\infty$ with value $\Phi(1)$. | **[PROVED]** |
| E | (§7.5) For every $R>\frac{1+\sqrt2}{2}$ the eigenvalue-$1$ eigenspace of the unweighted transfer operator $\mathcal L_q$ of $q(w)=w^2+\frac14$ on $D(0,R)$ is $\{0\}$; indeed $\operatorname{spec}\mathcal L_q=\{2,0\}$ and $1$ lies in the resolvent set. Equivalently: a function holomorphic on $D(0,\rho)$, $\rho>1+\sqrt2$, solving $D(z)+D(-z)=D\big(\frac{1+z^2}{2}\big)$ vanishes identically. | **[PROVED]** |
| F | The formal solutions with a non-zero free odd coefficient are **divergent**: $|c_n|\asymp A\,n!\,\pi^{-n}/n$, where $A$ is a *linear functional of the free odd data*; equivalently $|c_n|^{1/n}/n\to1/(e\pi)$. Gevrey-$1$, radius of convergence $0$; signs have period $4$, so the leading Borel singularities are at $\pm i\pi$. | **[NUMERICAL]** |
| F$'$ | Because $A$ is linear it can be **cancelled**: tuning $p$ free odd coefficients (all $O(1)$) moves the nearest Borel singularity to $\pm(2p+1)i\pi$. Tested for $p\le3$; no entire solution produced, but F bears only on *generic* free data. | **[NUMERICAL]** |
| G | The descent-kernel criterion of §6 forces $c_j=0$ for all $j\ge2$ for every entire solution of exponential type $<\tau_c$, with $\tau_c=2\pi$ to within $\approx1\%$ ($M\le600$). So: conjecturally no entire solution of exponential type $<2\pi$ other than $Ax$ — a factor $5$ beyond what Theorem C proves. $f_3(M,\tau)$ is *not* monotone in $M$; see §6.3. | **[NUMERICAL]** |
| H | Entire solutions of order $1$ and type $\ge\tau^\*$, or of order $>1$. | **[OPEN]** |

**One-line summary.** The obstruction is *not* algebraic and *not* the transfer operator: the formal
Taylor system is genuinely under-determined (one free odd coefficient in every degree) and the
transfer-operator eigenspace is trivial for a trivial reason. The whole question is a growth
question, and the growth argument closes it for exponential type below an explicit constant. The
generic formal solution is divergent (F), but §6.2b shows that divergence can be tuned away level by
level, so F is *not* evidence against a finely tuned entire solution — only Theorem C is.

---

## 1. The Taylor system at $x=0$ **[PROVED]**

Let $p_n(x)=a^n+b^n$ where $a,b$ are the two roots of $z^2-xz+x$ (so $a+b=ab=x$: exactly the
degeneracy locus, `characterization.md` Lemma 1.1). Then $p_0=2$, $p_1=x$,
$p_n=x(p_{n-1}-p_{n-2})$, and

$$p_n(x)=\sum_{j=0}^{\lfloor n/2\rfloor}(-1)^j\frac{n}{n-j}\binom{n-j}{j}x^{\,n-j},
\qquad\text{so}\qquad [x^k]p_n=(-1)^{n-k}\frac nk\binom{k}{n-k}\ \ (\tfrac n2\le k\le n).$$

**Lemma 1.1.** If $\Phi(x)=\sum_{n\ge0}c_nx^n$ is entire, the family of identities (F1) for $x\ge4$
is equivalent to the single identity of entire functions $\sum_n c_n\,q_n(x)=0$, $q_n:=p_n-x^n$.

*Proof.* On $|x|\le R$ the roots satisfy $|a|,|b|\le 2R$ when $2R\ge1$ (from $|z|^2\le|x||z|+|x|$),
so $|p_n(x)|\le2(2R)^n$ and $\sum_n c_np_n$ converges locally uniformly, defining the entire
function $x\mapsto\Phi(a)+\Phi(b)$. By Lemma 1.1 of `characterization.md`, (F1) for $a>1$ is the
same family as $\Phi(x)=\Phi(\alpha(x))+\Phi(\beta(x))$ for $x\ge4$, i.e. $\sum_nc_nq_n=0$ on
$[4,\infty)$, hence identically. $\square$

Since $\deg q_n=n-1$ with leading coefficient $-n$, $\operatorname{ord}q_n=\lceil n/2\rceil$ and
$q_0=1$, $q_1=0$, comparing coefficients of $x^k$ gives

$$\boxed{\;c_0=0;\qquad (E_k)\ \ \sum_{m=1}^{k}(-1)^m(k+m)\binom{k}{m}\,c_{k+m}=0\quad (k\ge1).\;}$$

Equivalently, writing $d_n=nc_n$, $(E_k)$ says $(\Delta^kd)(k)=(-1)^kd_k$ where $\Delta$ is the
forward difference — a "self-referential Newton-series" system. The first three are
$-2c_2=0$, $-3c_3+2c_4=0$, $-4c_4+5c_5-2c_6=0$, matching `characterization.md` §7.4.

*Verification.* `scratch/entire_system.py` checks $(E_k)$ against a symbolic expansion of
$\sum_nc_n(p_n-x^n)$ for $k=0,\dots,12$ (all $c_n$ symbolic, $n\le24$): exact match.

**Proposition 1.2 (free-coefficient structure).** $(E_k)$ involves only $c_{k+1},\dots,c_{2k}$, and
the coefficient of the top unknown $c_{2k}$ is $(-1)^k2k\ne0$. Hence $c_{2k}$ is determined by
$c_{k+1},\dots,c_{2k-1}$, and the map
$$\{\text{formal solutions}\}\longrightarrow(c_1,c_3,c_5,\dots)$$
is a linear **bijection**: the free data are $c_1$ and *all* odd coefficients; $c_0=0$ and $c_2=0$
(from $E_1$), and every $c_{2k}$ is forced. The space of solutions of $E_1,\dots,E_{\lfloor N/2\rfloor}$
truncated at degree $N$ has dimension $\lceil N/2\rceil$.

So the formal problem is *massively* under-determined: one new free parameter in every odd degree.
Any proof must be analytic.

## 2. Polynomial solutions **[PROVED]**

**Proposition 2.1.** The only polynomial solutions of (F1) are $\Phi(x)=Ax$.

*Proof.* Let $\Phi=\sum_{n\le N}c_nx^n$ solve (F1) with $N\ge2$ and $c_N\ne0$. In
$\sum_{n\le N}c_nq_n=0$ only $q_N$ has degree $N-1$ (all others have degree $\le N-2$), and its
leading coefficient is $-N$; so $-Nc_N=0$, a contradiction. Hence $c_n=0$ for $n\ge2$, and $c_0=0$. $\square$

*(The same one-line argument in the variable $u=s+1/s$, $s=a-1$, reads: $2T_n(u/2)-(1+u)^n$ has
degree $n-1$ with leading coefficient $-n$.)*

---

## 3. Main theorem: no entire solutions of small exponential type **[PROVED]**

Let $\tau^\*$ be the positive root of $e^{\tau}=1+2\tau$, i.e. of
$g(\tau):=\dfrac{e^{\tau}-1-\tau}{\tau}=\sum_{m\ge2}\dfrac{\tau^{m-1}}{m!}=1$. Numerically
$$\tau^\*=1.25643120862617\ldots$$
($g$ is a power series with positive coefficients, hence strictly increasing on $(0,\infty)$.)

> **Theorem C.** Let $\Phi$ be entire of exponential type $\sigma<\tau^\*$ and satisfy (F1). Then
> $\Phi(x)=Ax$ for some constant $A$.
>
> In particular this covers every entire $\Phi$ of order $<1$, and every entire $\Phi$ of order $1$
> and minimal type.

*Proof.* Fix $\tau$ with $\sigma<\tau<\tau^\*$; then $M:=\sup_n|c_n|\,n!/\tau^{n}<\infty$. (This is the only
place the hypothesis is used, and it is the standard type$\leftrightarrow$coefficient dictionary: an
entire function of exponential type $\sigma$ has $\sigma=\limsup_n n|c_n|^{1/n}/e=\limsup_n(n!\,|c_n|)^{1/n}$
by Stirling, so $|c_n|\,n!/\tau^{n}\to0$ for every $\tau>\sigma$.) Put
$A_n:=|c_n|\,n!/\tau^{n}\le M$.

In $(E_k)$ the $m=1$ term is $-(k+1)\binom k1c_{k+1}=-k(k+1)c_{k+1}$, so for $k\ge1$

$$k(k+1)\,c_{k+1}=\sum_{m=2}^{k}(-1)^m(k+m)\binom km\,c_{k+m}. \tag{3.1}$$

(For $k=1$ the right side is empty: $c_2=0$.) Multiply (3.1) by $(k+1)!/\big(k(k+1)\tau^{k+1}\big)$ and
use the triangle inequality:

$$A_{k+1}\ \le\ \sum_{m=2}^{k}\frac{k+m}{k}\cdot\frac{\binom km\,k!}{(k+m)!}\cdot\tau^{m-1}A_{k+m}.
\tag{3.2}$$

Two elementary facts (both verified exactly for $1\le m\le k\le119$ in `scratch/entire_proof_checks.py`):

$$\text{(I1)}\quad \frac{\binom km k!}{(k+m)!}=\frac1{m!}\prod_{i=0}^{m-1}\frac{k-i}{k+1+i}<\frac1{m!},
\qquad\qquad \text{(I2)}\quad \frac{k+m}{k}=1+\frac mk .$$

Hence, with $S_j:=\sup_{n\ge j}A_n$,

$$A_{k+1}\ \le\ \Big(\sum_{m\ge2}\Big(1+\frac mk\Big)\frac{\tau^{m-1}}{m!}\Big)\,S_{k+2}
\;=\;\theta_k(\tau)\,S_{k+2},\qquad
\theta_k(\tau)=\frac{e^{\tau}-1-\tau}{\tau}+\frac{e^{\tau}-1}{k}. \tag{3.3}$$

Since $g(\tau)<g(\tau^\*)=1$, choose $K_0$ with $\theta:=\theta_{K_0}(\tau)<1$ (e.g. $K_0=12$ for
$\tau=1.1$, $K_0=323$ for $\tau=1.25$; the required $K_0$ blows up as $\tau\uparrow\tau^\*$).
For every $k\ge K_0$, (3.3) gives $A_{k+1}\le\theta\,S_{k+2}\le\theta\,S_{K_0+1}$. Taking the
supremum over $k\ge K_0$ yields $S_{K_0+1}\le\theta\,S_{K_0+1}$ with $S_{K_0+1}\le M<\infty$, hence
$S_{K_0+1}=0$: $c_n=0$ for all $n>K_0$. So $\Phi$ is a polynomial, and Proposition 2.1 finishes. $\square$

**Remarks.**

1. *Where the constant comes from.* (3.2) is a **backward** (smoothing) recursion: $c_{k+1}$ is
   expressed through *higher*-index coefficients, and the per-step gain in the weighted norm
   $A_n=|c_n|n!/\tau^{n}$ is $g(\tau)+O(1/k)$. The threshold is exactly $g(\tau)=1$. A cruder
   bound $\frac{k+m}k\le2$ (valid since $m\le k$) gives the weaker constant $0.7626885\ldots$
   (root of $2(e^\tau-1-\tau)=\tau$).
2. *Sharpness of the method, not of the result.* (3.2) discards all sign cancellation. §6 measures
   the same descent **with** cancellation and finds an effective per-step gain of $\tau/2\pi$
   **[NUMERICAL]**, i.e.
   the same scheme should reach exponential type $2\pi$ — see [NUMERICAL] G.
3. The theorem is empty for $\Phi=\ln x$ and for the counterexamples of `characterization.md`
   Thm. 2, which are not entire; and it is consistent with Thm. 1 there, whose solutions are free
   on $(0,4)$ and generically nowhere analytic.

---

## 4. Unconditional structure of an entire solution **[PROVED]**

> **Proposition D.** Let $\Phi$ be an entire solution of (F1). Then
> 1. $|\Phi(x)|\le C(1+|x|)$ for **all** real $x$ (both directions), with
>    $C=\max\{\max_{[-1,4]}|\Phi|,\,2\max_{[0,2]}|\Phi|\}$;
> 2. writing $\alpha(x),\beta(x)$ for the two roots of $z^2-xz+x$, which for $|x|>4$ are
>    single-valued and holomorphic with
>    $\alpha(x)=x-1-\frac1x-\frac2{x^2}-\cdots,\ \beta(x)=1+\frac1x+\frac2{x^2}+\cdots$,
>    the function $\Phi-\Phi\circ\alpha=\Phi\circ\beta$ extends **holomorphically to $x=\infty$**,
>    with value $\Phi(1)$.

*Proof.* (2) The discriminant $x^2-4x$ has both zeros in $|x|\le4$, so $\sqrt{x^2-4x}=x(1-4/x)^{1/2}$
is single-valued on $|x|>4$; expanding gives the stated series, so $\beta$ is holomorphic at
$\infty$ with $\beta(\infty)=1$, and $\Phi\circ\beta$ is holomorphic at $\infty$ with value $\Phi(1)$.
By Lemma 1.1 the identity $\Phi=\Phi\circ\alpha+\Phi\circ\beta$ holds on $|x|>4$.

(1) For $x\ge4$: $\beta(x)\in(1,2]$ and $\alpha(x)<x-1$ (Lemma 1.1 of `characterization.md`), so
iterating $x\mapsto\alpha(x)$ reaches $(0,4)$ in at most $\lceil x\rceil$ steps and
$|\Phi(x)|\le\max_{[0,4]}|\Phi|+\lceil x\rceil\max_{[1,2]}|\Phi|$.
For $x<0$: the roots are real, one in $(0,1)$ and the other $<x$. Writing $C(a)=a^2/(a-1)$ and
$\iota(a)=a/(a-1)$, for $a<0$ one has $C(a)\in(a,0)$, $\iota(a)=C(a)-a\in(0,1)$ and
$\iota(a)\ge\frac12$ once $a\le-1$; and (F1) reads $\Phi(a)=\Phi(C(a))-\Phi(\iota(a))$. Hence the
$C$-orbit of $a=-X<-1$ reaches $(-1,0)$ in at most $2X+1$ steps, giving
$|\Phi(-X)|\le\max_{[-1,0]}|\Phi|+(2X+1)\max_{[0,1]}|\Phi|$. $\square$

**Why this is not yet enough.** $\Phi$ grows at most linearly along the real axis — but $\sin$ does
too. The equation propagates *horizontally*: the orbits of $C$ satisfy $x_{n+1}=x_n+1+O(1/x_n)$ and
their imaginary parts drift by only $O(\log n)$, so (F1) gives linear growth along each such orbit
and **no** control in the imaginary direction. This is precisely the parabolic fixed point of $C$ at
$x=\infty$. The heuristic for why no extra entire solution should exist: the Fatou coordinate of $C$
at $\infty$ is $u(x)=x-\ln x+c+o(1)$ (note $u=\Phi_{\mathrm{id}}-\Phi_{\ln}$, `characterization.md`
§7.3), so the solutions of the homogeneous cocycle equation $\Psi=\Psi\circ\alpha$ are $1$-periodic
functions of $u$; a non-constant one, e.g. $e^{2\pi iu(x)}=e^{2\pi ix}x^{-2\pi i}$, is multiplied by
$e^{4\pi^2}\neq1$ on a loop around $\infty$ and so is **not single-valued** — hence not entire.
Making this into a proof requires the analytic (Écalle–Voronin) classification, which
`reading_c_round2.md` shows is exactly the hard part; it is not done here.

---

## 5. The transfer operator on a disc: the eigenspace is $\{0\}$ **[PROVED]**

`characterization.md` §7.5 notes that (F1) is equivalent (Prop. 1(4) there) to $\widetilde D$ being a
fixed point of the unweighted transfer operator $\mathcal L_q$ of $q(w)=w^2+\frac14$, that
$\mathcal L_q$ is compact on $D(0,R)$ for $R>\frac{1+\sqrt2}{2}$, and asks what the eigenvalue-$1$
multiplicity is. **It is zero**, and elementarily so.

> **Theorem E.** Let $\rho>1+\sqrt2$ and let $D$ be holomorphic on $D(0,\rho)$ with
> $D(z)+D(-z)=D\big(\frac{1+z^{2}}{2}\big)$ near $z=0$. Then $D\equiv0$.
>
> Equivalently, with $\widetilde D(w)=D(2w)$ and $R=\rho/2>\frac{1+\sqrt2}{2}$: on
> $H^{\infty}(D(0,R))$ the compact operator $\mathcal L_q$ has point spectrum exactly $\{2\}$
> (eigenvectors: the constants) and $\operatorname{spec}\mathcal L_q=\{0,2\}$; in particular
> $\mathcal L_q-\mathrm{Id}$ is **invertible**, so the eigenvalue-$1$ eigenspace is $\{0\}$ for every
> such $R$.

*Proof.* Fix $\rho'\in(1+\sqrt2,\rho)$ and $C$ with $|b_n|\le C\rho'^{-n}$, where $D=\sum b_nz^n$.
With $y=z^2$ and $G(y):=\sum_m b_{2m}y^m$ the equation reads $2G(y)=D\big(\frac{1+y}{2}\big)$, i.e.
$D(t)=2G(2t-1)$.

*Analytic continuation (the step that makes the index doubling legitimate).* The hypothesis places
the identity near $z=0$, i.e. for $y=z^2$ near $0$, i.e. for $t$ near $\tfrac12$; but the Taylor
extraction below is performed at $t=0$, i.e. $y=-1$. This is licit: $|b_{2m}|\le C\rho'^{-2m}$ makes
$G$ holomorphic on $|y|<\rho'^{2}$ (and $\rho'^{2}>(1+\sqrt2)^2=5.828>1$), while
$y\mapsto D\big(\frac{1+y}{2}\big)$ is holomorphic on $|y+1|<2\rho$; both discs contain the connected
segment $[-1,0]$, on which the two holomorphic functions agree near $y=0$, so by the identity
theorem they agree on a neighbourhood of $[-1,0]$, in particular at $y=-1$ ($t=0$). Extracting
$[t^n]$ there,

$$b_n=2^{\,n+1}\sum_{m\ge n}(-1)^{m-n}\binom mn\,b_{2m}\qquad(n\ge0). \tag{5.1}$$

Note that (5.1) expresses $b_n$ through coefficients of index $\ge2n$ — an **index-doubling**
descent, far stronger than (3.1). Put $A_n=|b_n|\rho'^{\,n}\le C$ and $S_j=\sup_{i\ge j}A_i$. Using
$\sum_{m\ge n}\binom mn x^{m}=\dfrac{x^{n}}{(1-x)^{n+1}}$ with $x=\rho'^{-2}<1$,

$$A_n\le\kappa_n\,S_{2n},\qquad
\kappa_n=\Big(\frac{2\rho'}{\rho'^{2}-1}\Big)^{\!n}\cdot\frac{2\rho'^{2}}{\rho'^{2}-1}. \tag{5.2}$$

Now $\dfrac{2\rho'}{\rho'^{2}-1}<1\iff\rho'^{2}-2\rho'-1>0\iff\rho'>1+\sqrt2$, so $\kappa_n\to0$
geometrically; pick $n_0$ with $\kappa_{n}<1$ for $n\ge n_0$. For $n\ge n_0$, $2n\ge n_0$, so
$A_n\le\kappa_{n_0}S_{n_0}$, whence $S_{n_0}\le\kappa_{n_0}S_{n_0}$ and $S_{n_0}=0$: $D$ is a
polynomial of degree $<n_0$. If $\deg D=N\ge1$ then the right-hand side $D\big(\frac{1+z^2}{2}\big)$
has degree $2N>N\ge\deg\big(D(z)+D(-z)\big)$ — impossible; so $D\equiv b_0$ and $2b_0=b_0$. $\square$

The same computation with $\mathcal L_qf=\lambda f$, $\lambda\ne0$, replaces $\kappa_n$ by
$\kappa_n/|\lambda|$, which still tends to $0$; so every non-zero eigenvalue has a polynomial
eigenfunction, forcing degree $0$ and $\lambda=2$. Compactness of $\mathcal L_q$ on
$H^\infty(D(0,R))$ holds because both inverse branches of $q$ map $D(0,R)$ into
$D\big(0,\sqrt{R+\frac14}\big)\Subset D(0,R)$ exactly when $R>\frac{1+\sqrt2}{2}$; the Fredholm
alternative then upgrades "$1$ is not an eigenvalue" to "$1$ is in the resolvent set".

*Verification.* The proof is the evidence; the numerics are only a cross-check, and one of them is
weaker than it looks. `scratch/entire_transfer.py` builds $\mathcal L_q$ from the exact binomial
formula $M_{k,2i}=2\binom ik(-\tfrac14)^{i-k}R^{k-2i}$ $(i\ge k)$; that matrix is supported on
$n\ge2k$ **for every $R$**, hence triangular with diagonal $(2,0,0,\dots)$, so its truncated spectrum
$\{2,0,\dots,0\}$ is a tautology of the basis — it comes out the same at $R=1.15<\frac{1+\sqrt2}{2}$,
where the hypothesis fails (confirmed in `scratch/entire_transfer_fft.py`). A genuinely independent
discretisation is therefore used instead: `scratch/entire_transfer_fft.py` evaluates
$(\mathcal L_q\phi_k)(u)=\phi_k(w)+\phi_k(-w)$, $w=\sqrt{u-\tfrac14}$, at $4N$ collocation points on
$|u|=0.95R$ and reads the matrix off by FFT — no triangularity is built in. Result: largest
eigenvalue $2.000000$, second $\le1.2\times10^{-3}$, and

| | $R=1.25,N=40$ | $R=1.25,N=80$ | $R=2,N=40$ | $R=2,N=80$ |
|---|---|---|---|---|
| $\min\lvert\lambda-1\rvert$ | 0.999633 | 0.998889 | 0.999983 | 0.999982 |

`scratch/entire_proof_checks.py` verifies the summation identity and the closed form (5.2).

**Consequence for `characterization.md` §7.5.** A disc containing the parabolic point $w=\frac12$
is the *wrong* space: both genuine solutions $\frac2{1-z}$ and $\ln\frac2{1-z}$ are singular there,
and Theorem E says nothing else survives. The hoped-for "clean multiplicity-$2$ statement" must be
formulated on petal-adapted (Écalle–Voronin) spaces, not on $H^\infty(D(0,R))$. **This route
therefore does not decide the entire-solution question**: an entire $\Phi$ gives
$D(z)=\Phi\big(\frac2{1-z}\big)$, holomorphic on $\mathbb C\setminus\{1\}$ and at $z=\infty$ with
$D(\infty)=\Phi(0)=0$ — but with an essential singularity at $z=1$, at distance $1<1+\sqrt2$ from
the origin. Theorem E is sharp enough to exclude a disc of radius $>1+\sqrt2$ and no more.

---

## 6. Numerics

All scripts run with `/home/ethos/Math/operator_theory/.venv/bin/python`; `mpmath` precision is
stated per computation and every reported digit was reproduced at doubled precision.

### 6.1 The formal solution space **[NUMERICAL, confirming Prop. 1.2]**

`scratch/entire_system.py` solves $(E_k)$ exactly (`fractions.Fraction`) from the free data. For
every trial (`{c_3=1}`, `{c_5=1}`, `{c_3=1,c_5=-1}`) all equations $E_k$, $2k\le N=160$, hold with
residual exactly $0$. Truncated at degree $N$ the solution space has dimension $\lceil N/2\rceil$
(one new free parameter per odd degree), so *no* dimension count can settle the question.

### 6.2 The formal solutions are divergent: $|c_n|\asymp A\,n!\,\pi^{-n}/n$ **[NUMERICAL]**

*(Corrected at referee round 1: the first draft omitted the factor $1/n$.)*

Normalise directly (`scratch/entire_gevrey3.py`, exact rationals to $n=210$, then `mpmath`):
the **signed** quantity $c_n\,\pi^{n}\,n/n!$ is constant to $12$ digits already at $n=60$.

| free data | $c_n\,\pi^{n}\,n/n!$ at $n=60,100,140,200$ |
|---|---|
| $c_3=1$ | $+25.5250987297$ (all four) |
| $c_5=1$ | $-16.0549906347$ (all four) |
| $c_7=1$ | $+5.3420514261$ (all four) |
| $c_3=1,c_5=-1$ | $+41.5800893644=25.5250987297+16.0549906347$ (exactly) |

So

$$\boxed{\ |c_n|\ \asymp\ A\,n!\,\pi^{-n}/n,\qquad\text{equivalently}\quad
\frac{|c_n|^{1/n}}{n}\longrightarrow\frac1{e\pi}=0.117099663\ldots\ }$$

(measured $0.11929$ at $n=100$, $0.11799$ at $n=200$), with **$A$ a linear functional of the free
odd data**. Gevrey-$1$, radius of convergence $0$, unchanged. The signs of $c_n$ have period $4$ in
$n$ (`+ - + -` on the even indices), so the leading Borel singularities are at $\pm i\pi$, not on the
real axis — matching the $2\pi i\mathbb Z$-resurgence of the parabolic Fatou coordinate cited in
`reading_c_round2.md` §"Still open" (Dudko–Sauzin), seen from $x=0$.

*(The first draft's diagnostic $s_n=\sqrt{|c_{n+2}/c_n|/((n+1)(n+2))}$, `scratch/entire_gevrey2.py`,
is reproduced exactly; its second row "$(1/\pi-s_n)n\approx0.317$" was in fact converging to
$1/\pi=0.31831$ — that residual **is** the missing $1/n$.)*

### 6.2b The leading constant can be cancelled — the falsification test, run **[NUMERICAL]**

Because $A$ is *linear* in the free odd data, it can be annihilated, and so can the next levels.
`scratch/entire_cancel.py` solves exactly over $\mathbb Q$ for the free coefficients that kill
$c_n$ at $p$ large indices, then measures the geometric decay rate of $|c_n|\pi^{n}n/n!$ over
$n=60\ldots180$:

| levels killed | free data $(c_3,c_5,c_7,c_9)$ | measured Borel radius $/\pi$ |
|---|---|---|
| $p=0$ | $1$ | 1.0 |
| $p=1$ | $1,\ 1.5899$ | 3.0 |
| $p=2$ | $1,\ 2.9636,\ 4.1286$ | 5.0 |
| $p=3$ | $1,\ 1.6941,\ 0.1596,\ -0.8732$ | 7.00035 |

So the Borel singularities sit at $\pm(2j+1)i\pi$, and each tuned free odd coefficient — of size
$O(1)$, not blowing up — pushes the nearest one out by $2\pi$. **This is the falsification test that
§7 of the first draft said had never been carried out. It has now been carried out for $p\le3$ and
it produced no counterexample** (every tuned series is still divergent). But it does show that
§6.2's evidence bears only on *generic* free data: the divergence of the generic solution is not
evidence against a finely tuned entire one, and any counterexample would have exactly this shape —
a free-data sequence tuned to push all Borel singularities to infinity. Whether the tuning can be
continued to $p=\infty$ with $O(1)$ coefficients is exactly the open question, and Theorem C says it
cannot be done below exponential type $\tau^\*$.

### 6.3 A sharp computable criterion: the descent kernel **[criterion PROVED, limit NUMERICAL]**

> **Lemma 6.1.** Fix $M\ge2$. Running (3.1) for $k=M-1,M-2,\dots,1$ expresses each $c_j$,
> $2\le j\le M$, as a linear functional of the "window"
> $c_{M+1},\dots,c_{2M}$: $c_j=\sum_{n=M+1}^{2M}K^{(M)}_{j,n}c_n$. Consequently, if $\Phi$ is an
> entire solution of exponential type $\le\tau$ then for every $\varepsilon>0$
> $$|c_j|\ \le\ C_\varepsilon\;\Lambda_j(M,\tau+\varepsilon),\qquad
> \Lambda_j(M,t):=\sum_{n=M+1}^{2M}\big|K^{(M)}_{j,n}\big|\,\frac{t^{n}}{n!},$$
> with $C_\varepsilon$ independent of $M$. Hence $\Lambda_j(M,t)\to0$ as $M\to\infty$ forces $c_j=0$.

*Proof.* $c_{k+1}$ needs $c_{k+2},\dots,c_{2k}$; for $k=M-1$ these lie in the window, and downward
induction supplies the rest. Entirety of type $\le\tau$ gives $|c_n|\le C_\varepsilon(\tau+\varepsilon)^n/n!$. $\square$

Unlike (3.2) this keeps **all** sign cancellation, so it measures the effective per-step gain.
Two independent implementations agree to every printed digit: `scratch/entire_descent.py`
(propagates the $M$ window rows forward, $O(M^3)$, `mpmath` dps $120$–$300$) and
`scratch/entire_descent_fast.py` (eliminates the lowest index of the dual functional $e_j$ one step
at a time, $O(M^2)$, dps $200$–$500$; identical at $M=100$ and $M=360$, and stable between
dps $200/400$ and $300/500$). The grid below is from the fast implementation
(`scratch/entire_descent_grid.py`); $f_3(M,\tau):=\Lambda_3(M,\tau)^{1/M}$.

| $M$ | $\tau=4$ | $\tau=6$ | $\tau=2\pi$ | $\tau=6.6$ | $\tau=7$ |
|---|---|---|---|---|---|
| 100 | 0.679049 | 1.036388 | 1.087857 | 1.145693 | 1.219099 |
| 140 | 0.661298 | 1.006860 | 1.056482 | 1.112193 | 1.182824 |
| 180 | 0.660243 | 0.999731 | 1.048274 | 1.102722 | 1.171679 |
| 240 | 0.652377 | 0.986979 | 1.034744 | 1.088294 | 1.156075 |
| 300 | 0.650728 | 0.981688 | 1.028836 | 1.081667 | 1.148499 |
| 340 | 0.647650 | 0.975286 | 1.021858 | 1.074016 | 1.139954 |
| 360 | 0.645715 | 0.973273 | **1.019999** | 1.072373 | 1.138645 |
| 380 | 0.645775 | 0.974229 | **1.020996** | 1.073389 | 1.139651 |
| 400 | 0.646245 | 0.974388 | **1.021083** | 1.073392 | 1.139537 |
| 440 | 0.646176 | 0.973419 | 1.019962 | 1.072092 | 1.138002 |
| 500 | 0.645044 | 0.970902 | 1.017213 | 1.069074 | 1.134630 |
| 600 | 0.642075 | 0.966247 | 1.012348 | 1.063979 | 1.129247 |
| extrapolation $(300,400)$ | 0.6328 | 0.9525 | 0.9978 | 1.0486 | 1.1127 |
| extrapolation $(400,500)$ | 0.6402 | 0.9570 | 1.0017 | 1.0518 | 1.1150 |
| extrapolation $(500,600)$ | 0.6272 | 0.9430 | 0.9880 | 1.0385 | 1.1023 |
| $\tau/2\pi$ | 0.63662 | 0.95493 | **1** | 1.05042 | 1.11408 |

**$f_3(M,\tau)$ is *not* monotone in $M$** (a first-draft claim, corrected at referee round 1): it
*increases* from $M=360$ to $M=400$ at every $\tau$ in the table — bold-faced above, and stable
between dps $200$ and $500$, so not a precision artefact. A small oscillation of amplitude
$\sim10^{-3}$ rides on the decreasing trend; the first draft's coarse grid
$\{100,140,180,240,300,360\}$ landed on a local minimum at $M=360$, which is what made its
$(300,360)$ extrapolation ($0.976$ at $\tau=2\pi$) look anomalous. What the data do support is the
*value* of the limit: the $1/M$ extrapolations from the three widely spaced pairs above give, at
$\tau=6$ and $\tau=6.6$, $0.9525/0.9570/0.9430$ (vs $6/2\pi=0.95493$) and
$1.0486/1.0518/1.0385$ (vs $6.6/2\pi=1.05042$) — agreement to $\approx1\%$ — and at $\tau=2\pi$
they straddle $1$: $0.9978,\ 1.0017,\ 0.9880$. Two further checks: $\Lambda_2\equiv0$ **exactly** at
every $M$ (as it must be, since $E_1$ forces $c_2=0$ independently of the tail), and $f_j(140,2\pi)$
agrees to **2** significant figures across $j$: $1.0565,\ 1.0595,\ 1.0640,\ 1.0583,\ 1.0389$ for
$j=3,4,5,8,12$ (it only falls away once $j$ is a fixed fraction of $M$). Therefore:

$$\textbf{[NUMERICAL] } f_j(\infty,\tau)\approx\frac{\tau}{2\pi}\ \Longrightarrow\
\text{no entire solution of exponential type}<2\pi\text{ other than }Ax$$

(to $\approx1\%$; the data are equally consistent with a threshold a percent or two either side of
$2\pi$, and firmly exclude anything below $\approx6$).

The proved threshold $\tau^\*=1.2564$ of Theorem C is exactly what one loses by replacing the
signed descent by its majorant: $g(\tau)=1$ at $\tau^\*$, whereas the effective per-step gain is
$\tau/2\pi$ **[NUMERICAL]**, i.e. $\tau^\*/2\pi=0.200$ — matching the observed $f_3\approx0.207$ at
$\tau=\tau^\*$, $M=100$.

---

## 7. What remains open, and what would close it

**[OPEN]** Entire solutions of order $1$ with type $\ge\tau^\*$, and entire solutions of order $>1$.
Theorem C plus Proposition 2.1 leave exactly this gap; §6.3 says the gap should be
$[2\pi,\infty)$ in type, plus all of order $>1$.

Three concrete routes, in increasing order of difficulty and of payoff.

**(R1) Make §6.3 rigorous — reaches exponential type $<2\pi$.** Let $T$ be the descent step
$(c_n)_{n>k+1}\mapsto c_{k+1}$ of (3.1), acting on the weighted space
$\ell^\infty_\tau=\{c:\ \|c\|=\sup_n|c_n|n!/\tau^n<\infty\}$. Theorem C is the statement
$\|T\|\le g(\tau)<1$. The numerics say $\limsup_p\|T^{p}\|^{1/p}=\tau/2\pi$, so it suffices to
compute $\|T^{p}\|$ rigorously for one moderate $p$ (interval arithmetic on a finite block, plus an
explicit tail bound from (3.2) for the discarded indices) and check $\|T^{p}\|<1$. This is a
finite, well-conditioned certificate; it would replace $\tau^\*=1.2564$ by any constant $<2\pi$.
It does **not** settle the question.

**(R2) Reduce to the imaginary axis — would settle all of order $\le1$.** Let $\Phi$ be an entire
solution of exponential type with indicator $h(\theta)$. Proposition D(1) gives $h(0),h(\pi)\le0$.
*Claim:* if in addition $h(\pi/2)\le0$ and $h(-\pi/2)\le0$, then trigonometric convexity of $h$ on
each of the four arcs $[0,\frac\pi2],[\frac\pi2,\pi],[\pi,\frac{3\pi}2],[\frac{3\pi}2,2\pi]$ (each
of length $<\pi$, endpoints $\le0$) forces $h\le0$ everywhere, i.e. $\Phi$ has minimal exponential
type, and Theorem C applies. So:

> **The whole exponential-type case reduces to one estimate:**
> *every entire solution of (F1) of exponential type satisfies $\log|\Phi(iy)|=o(|y|)$ as
> $|y|\to\infty$.*

Proposition D(2) is the natural starting point but is not enough by itself: (F1) propagates
*horizontally* (orbits $x_{n+1}=x_n+1+O(1/x_n)$ with imaginary drift $O(\log n)$), so it controls
$\Phi$ on each horizontal line in terms of its value near the imaginary axis and gives no direct
bound *along* that axis. Some extra input — a Phragmén–Lindelöf argument in a horizontal strip
using $\Phi-\Phi\circ\alpha=\Phi\circ\beta=O(1)$, or a Carlson-type theorem applied to the
finite-difference form $(\Delta^kd)(k)=(-1)^kd_k$ of §1 — is needed.

**(R3) Parabolic rigidity at $x=\infty$ — would settle everything.** By Proposition D(2) an entire
solution satisfies the cocycle equation $\Phi-\Phi\circ\alpha=G$ with $G$ holomorphic at $\infty$,
$\alpha(x)=x-1-\frac1x-\cdots$ a parabolic germ at $\infty$ with non-zero iterative residue (Fatou
coordinate $u=x-\ln x+c+o(1)$, which is $\Phi_{\mathrm{id}}-\Phi_{\ln}$). Solutions differ by
$\alpha$-invariant functions, i.e. $1$-periodic functions of $u$; because $u$ contains $\ln x$, a
non-constant such function is multiplied by $e^{4\pi^2}$ (for the first harmonic) on a loop around
$\infty$ and cannot be single-valued there. What is missing is a rigidity theorem for the cocycle in
a **full punctured neighbourhood of $\infty$** rather than in the Leau–Fatou petals — exactly the
gap that `reading_c_round2.md` (Q7, C1b) identifies for the neighbouring problem; the classical
local theory computes the obstruction on petals and does not, by itself, glue them. If proved it
would also give the two-dimensionality asked for in `characterization.md` §7.5 in the correct
(Écalle–Voronin) setting.

**Honest caveat.** The numerics of §6.3 cannot distinguish between "the descent method saturates at
$\tau=2\pi$" and "there really is an entire solution of exponential type $\ge2\pi$". The $2\pi$
(and the $\pi$ of §6.2) are exactly the constants the resurgence picture predicts for the
obstruction, which we read as evidence for the former. The targeted search is §6.2b, and it has now
been run: the leading constant $A$ is linear in the free odd data and can be cancelled, and $p$
tuned $O(1)$ free coefficients push the nearest Borel singularity to $(2p+1)\pi$ — the exact shape a
counterexample would have. For $p\le3$ it produces no entire solution (every tuned series remains
divergent), but the experiment has not been pushed far enough to be evidence *against* one, and it
does show that §6.2's divergence result speaks only about generic free data. **Continuing this
tuning to $p\to\infty$ and testing whether the coefficients stay $O(1)$ is the single cheapest next
experiment**, and it is the natural falsification test for both (R1) and the $2\pi$ threshold.

---

## 8. Reproduction

```
cd /home/ethos/Math/operator_theory
.venv/bin/python scratch/entire_system.py        # symbolic verification of (E_k), k<=12
.venv/bin/python scratch/entire_growth.py        # |c_n|^(1/n) for three free-parameter choices
.venv/bin/python scratch/entire_gevrey2.py       # first-draft s_n diagnostic (exact rationals, n<=500)
.venv/bin/python scratch/entire_gevrey3.py       # CORRECTED normalisation |c_n| pi^n n/n!, signs (6.2)
.venv/bin/python scratch/entire_cancel.py        # cancellation / Borel radius (2p+1)pi  (6.2b)
.venv/bin/python scratch/entire_proof_checks.py  # tau*, and every inequality (I1),(I2),(5.2)
.venv/bin/python scratch/entire_transfer.py      # spectrum of L_q on D(0,R): {2,0,...,0}
.venv/bin/python scratch/entire_descent.py       # descent kernel, f_3(M,tau), M<=100
.venv/bin/python scratch/entire_threshold.py     # f_j(M,tau) near tau=2pi, M<=140, j-dependence
.venv/bin/python scratch/entire_bigM.py          # precision control + M=180,240
.venv/bin/python scratch/entire_bigM2.py         # M=300,360   (slow: ~1h)
.venv/bin/python scratch/entire_descent_fast.py  # O(M^2) dual descent, cross-checked vs the above
.venv/bin/python scratch/entire_descent_grid.py  # the 6.3 table, M<=600  (~4 min)
.venv/bin/python scratch/entire_transfer_fft.py  # independent FFT-collocation build of L_q  (5)
```

`scratch/entire_system.py` also exports `solve_forward(N, free)` and `residuals(c, N)` for reuse.

## 9. Relation to `characterization.md`

* §7.4 ("Is $\Phi=Ax$ the only entire solution?") — **not settled**; settled below exponential type
  $\tau^\*=1.2564\ldots$ (Theorem C), and conjecturally below $2\pi$ (§6.3). The formal system is
  confirmed to be under-determined with one free parameter per odd degree (Prop. 1.2), so the
  question is purely analytic. §6.2b identifies the exact shape any counterexample must have: free
  odd data tuned so that the Borel singularities at $\pm(2j+1)i\pi$ are pushed to infinity.
* §7.5 (transfer operator) — **settled, negatively**: the eigenvalue-$1$ eigenspace on $D(0,R)$,
  $R>\frac{1+\sqrt2}2$, is $\{0\}$ and $\operatorname{spec}\mathcal L_q=\{0,2\}$ (Theorem E). The
  compact-operator route cannot see the two known solutions and cannot decide §7.4.
* §7.3 (parabolic normal form) — reinforced: (R3) above is the same programme, and Proposition D(2)
  supplies its hypothesis ($G$ holomorphic at $\infty$) for entire $\Phi$ unconditionally.
* Nothing here touches Reading C (§7.1), which concerns real-analyticity on $(0,\infty)$, a strictly
  weaker hypothesis than entirety.
