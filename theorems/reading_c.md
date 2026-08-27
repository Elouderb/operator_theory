# Reading C, core theory: the parabolic point, the even/odd reduction, and what analyticity at $z=-1$ actually forces

> *Definitions and notation:* `theorems/DEFINITIONS.md` — $\mathcal L_2$ is **not used** in this file.

**Companion files.** `theorems/reading_c_part1.md` (rigorous equivalence "$D$ analytic at $-1$ $\iff$ $G:=D\circ\zeta-D$ continues across $+1$", and the reduction to a statement at the parabolic point) and `theorems/reading_c_numerics.md` (numerics on the Theorem-2 solutions). This file is the structural/dynamical core and does not repeat either. Source facts used: `theorems/characterization.md` §2 (Prop 1), §4 (Thm 2, Cor 2.2, Prop 2.5).

**Standing setup.** $\mathbb D=\{|z|<1\}$, $\zeta(z)=\frac{1+z^2}{2}$, and
$$(E)\qquad D(z)+D(-z)=D(\zeta(z)),\qquad D\ \text{holomorphic on }\mathbb D,\ \text{real on }(-1,1).$$
By Prop 1, $D(z)=\Phi\!\left(\frac{2}{1-z}\right)$ with $z=-1\leftrightarrow x=1$, $z=1\leftrightarrow x=\infty$, $z\in(-\infty,-1)\leftrightarrow x\in(0,1)$.

**Reading C, (RC).** In addition, $D$ extends holomorphically to a neighbourhood of $z=-1$ and along $(-\infty,-1)$.

**Notation note (cross-file).** In this file $\alpha$ **always** denotes the Fatou coordinate of the parabolic germ at $z=1$; this clashes with $\alpha$ = logistic variable in `characterization.md` Prop 1(2) and with $\alpha$ = left interval endpoint in `reading_c_part1.md` Lemma 2(3). Likewise $c_1$ here (L1.4) is the coefficient of $\ln u$ in $\alpha$, whereas $c_n$ in `characterization.md` and in `reading_c_numerics.md` are Taylor coefficients of $D$, and $c_k$ in `reading_c_numerics.md` §3 are Fourier coefficients. The Möbius variable is written $x=2/(1-z)$ here and $a$ in `reading_c_part1.md`; the Fourier coefficients of `reading_c_numerics.md` §3 are its $\hat c_h$. In L1.4/L3.3 the half-plane bound is called $A$, to keep $R$ free for the remainder function of L5.2 onwards. **(RC)** always denotes the Reading-C *hypothesis* and **(RC-span)** the *conclusion* $D\in\operatorname{span}\{D_1,D_2\}$. The definition $G:=D\circ\zeta-D$ and the normalisation $h(0)=0$ agree across all three files.

**Span.** $D_1(z)=\dfrac{2}{1-z}$ ($=x$), $D_2(z)=\ln\dfrac{2}{1-z}$ ($=\ln x$). Both solve $(E)$:
$\frac{2}{1-z}+\frac{2}{1+z}=\frac{4}{1-z^2}=\frac{2}{1-\zeta(z)}$ and $\ln\frac2{1-z}+\ln\frac2{1+z}=\ln\frac{4}{1-z^2}=\ln\frac{2}{1-\zeta(z)}$.

---

## L1. Parabolic normal form and the Fatou coordinate — **PROVED**

**L1.1 (global dynamics).** $\zeta:\mathbb D\to\mathbb D$ is holomorphic with $|\zeta(z)-\tfrac12|=\tfrac{|z|^2}{2}<\tfrac12$, so $\zeta(\mathbb D)\subset D(\tfrac12,\tfrac12)\subset\mathbb D$. Its only fixed point is the boundary point $z=1$ (from $z^2-2z+1=0$), so $\zeta$ has no interior fixed point and by the **Denjoy–Wolff theorem** $\zeta^{\,n}\to 1$ locally uniformly on $\mathbb D$. Thus $\mathbb D$ lies in the parabolic basin of $z=1$, and $\zeta$ is *forward-invariant* on $\mathbb D$: preservation propagates one way only (§2 of `characterization.md`).

**L1.2 (normal form).** Put $u=1-z$, so $z\in(-1,1)\iff u\in(0,2)$ and $z=-1\iff u=2$. Then
$$1-\zeta(z)=\tfrac12\left(1-z^2\right)=\tfrac12 u(2-u)=u-\tfrac{u^2}{2}=:f(u),\qquad f(u)=u-\tfrac{u^2}{2}\ \text{exactly (no higher terms).}$$
$f$ is a parabolic germ at $u=0$ with multiplier $1$; the **attracting direction** is $u>0$ (i.e. $z\in(-1,1)$, $x>1$) and the **repelling direction** is $u<0$ (i.e. $z>1$, $x<0$ after the Möbius map — see L5). The interval $(0,2)$ lies in the attracting petal.

**L1.3 (two exact identities).** Directly from $f$, with no expansion:
$$\frac{2}{f(u)}-\frac{2}{u}=\frac2u\left(\frac{1}{1-u/2}-1\right)=\frac{1}{1-u/2}=\frac{2}{2-u},\qquad
\ln\frac{2}{f(u)}-\ln\frac{2}{u}=-\ln\!\left(1-\tfrac u2\right)=\ln\frac{2}{2-u}. \tag{L1.3}$$
Since $2-u=1+z$, these are exactly $D_1\circ\zeta-D_1=D_1\circ(-\mathrm{id})$ and $D_2\circ\zeta-D_2=D_2\circ(-\mathrm{id})$, i.e. $(E)$ for the span. They are the normalisation anchors for everything below.

**L1.4 (Fatou coordinate, Leau–Fatou).** $\frac1{f(u)}=\frac1{u(1-u/2)}=\frac1u+\frac12+\frac u4+\cdots$, so $\frac2{f(u)}=\frac2u+1+\frac u2+\cdots$. Seek $\alpha(u)=\frac2u+c_1\ln u+h(u)$ with $h$ analytic at $0$, $h(0)=0$, solving $\alpha(f(u))=\alpha(u)+1$:
$$\underbrace{\tfrac2{f}-\tfrac2u}_{1+\frac u2+O(u^2)}+\underbrace{c_1\ln\tfrac{f(u)}{u}}_{c_1\ln(1-u/2)=-\frac{c_1u}{2}+O(u^2)}+\underbrace{h(f)-h(u)}_{O(u^2)}=1
\ \Longrightarrow\ \boxed{c_1=+1}.$$
So $\alpha(u)=\dfrac2u+\ln u+h(u)$ with $h$ given by a formal power series solvable order by order ($h(f)-h(u)=-\frac{u^2}{2}h'(u)+O(u^3)$ has leading order $u^2$, so each coefficient of $h$ is determined). **Validity:** by Leau–Fatou, on an attracting petal $P$ (a domain with $0\in\partial P$, tangent to the attracting direction, $f(P)\subset P$, $f^{\,n}\to0$ on $P$) there is a holomorphic $\alpha:P\to\mathbb C$, unique up to an additive constant, with $\alpha\circ f=\alpha+1$, $\alpha$ injective on $P$, $\alpha(P)\supset$ a right half-plane $\{\operatorname{Re}\alpha>A\}$, and $\alpha(u)-\frac2u-\ln u=O(1)$ with an asymptotic expansion in $u$ and $u\ln u$ as $u\to0$ in $P$. We normalise $\alpha$ real on $(0,2)$ (possible: $f$ is real).

**L1.5 (orbit rate).** $\frac1{u_{n+1}}=\frac1{u_n}+\frac12+O(u_n)$ gives $\frac{2}{u_n}=n+\ln n+C+o(1)$, i.e. $u_n=\frac2n\left(1-\frac{\ln n}{n}+\cdots\right)$; equivalently $\alpha(u_n)=\alpha(u_0)+n$. Numerically (40 digits, $z_0=0.3$): $D_1(\zeta^N z_0)-N=4.7046,\,6.7176,\,8.9683$ at $N=10,10^2,10^3$ — increments $2.01,2.25$ against $\ln 10=2.303$, matching $N+\ln N+C+o(1)$.

**L1.6 (extension of $\alpha$ to $\mathbb D$, and its parity).** For $z\in\mathbb D$ set $\alpha(z):=\alpha(1-\zeta^{\,n}(z))-n$ for any $n$ large enough that $\zeta^{\,n}(z)$ lies in the petal (well defined by $\alpha\circ f=\alpha+1$, holomorphic on $\mathbb D$ by L1.1). Since $\zeta(-z)=\zeta(z)$,
$$\boxed{\alpha(-z)=\alpha(z)\quad\text{for all }z\in\mathbb D:}\qquad \text{the extended Fatou coordinate is even.}$$
This single fact governs L3 and is the reason the naive "Fatou coordinate + $1$-periodic function" ansatz fails here. (It also shows $\alpha$ is **not** injective on $\mathbb D$, although it is injective on the petal.)

---

## L2. The even/odd reduction: $(E)$ is a linear functional equation with the odd part as free datum — **PROVED**

Write $D=E+O$, $E(z)=\frac{D(z)+D(-z)}{2}$ (even), $O(z)=\frac{D(z)-D(-z)}{2}$ (odd); both are holomorphic on $\mathbb D$ and real on $(-1,1)$ when $D$ is.

**Lemma L2.1.** For $D$ holomorphic on $\mathbb D$, the following are equivalent:
$$(E)\iff D\circ\zeta=2E\iff \boxed{\,D=\tfrac12\,D\circ\zeta+O\,}\tag{L2.1}$$
*Proof.* $D(z)+D(-z)=2E(z)$ identically, so $(E)$ says exactly $D(\zeta(z))=2E(z)$. Adding $O$ to both sides of $E=\frac12 D\circ\zeta$ gives the boxed form; conversely, $\frac12 D\circ\zeta$ is even (as $\zeta$ is even) and $O$ is odd, so the boxed form splits into $E=\frac12 D\circ\zeta$ and $\mathrm{odd}(D)=O$. $\square$

**Interpretation.** $(E)$ imposes **no** condition on the odd part of $D$ and determines the even part as the $\zeta$-pullback $\frac12 D\circ\zeta$. This is the conceptual content of Theorem 2 of `characterization.md` ("the odd Taylor coefficients are free, the even ones are then uniquely determined"): $(\star)$ is (L2.1) read on coefficients, and Step 3–4 there is precisely the statement that the linear map $E\mapsto\frac12 D\circ\zeta$ has an invertible "$2I-K$" on $\ell^\infty$. The transfer-operator form (Prop 1(4)) is the same identity: $\mathcal L_\zeta D=D(z)+D(-z)=D\circ\zeta$.

**Warning (what L2.1 does *not* say).** $O$ is free only as a *formal/coefficient* datum. Given an arbitrary odd holomorphic $O$ on $\mathbb D$, the existence of a holomorphic solution $D$ of (L2.1) is a convergence question (L4), and Reading C is a condition tying $O$'s behaviour at $z=\pm1$ to the parabolic dynamics (L5).

**Span in this language.** $O_1:=\mathrm{odd}(D_1)=\dfrac{2z}{1-z^2}$, $O_2:=\mathrm{odd}(D_2)=\tfrac12\ln\dfrac{1+z}{1-z}=\operatorname{artanh}z$.

---

## L3. The difference equation at the parabolic point, and why the "$1$-periodic freedom" is **not** free — **PROVED**

**L3.1 (the cocycle is $D$ itself).** Define $G:=D\circ\zeta-D$. By $(E)$, $G(z)=D(-z)$: the cocycle of the functional equation is the reflection of $D$. Hence, trivially,
$$G\ \text{analytic at }z=1\iff D\ \text{analytic at }z=-1,$$
which is the equivalence proved carefully (with domains) in `reading_c_part1.md`. Also $G(1)=D(-1)$; and $\zeta$ is a **local biholomorphism at $z=-1$** ($\zeta'(z)=z$, $\zeta'(-1)=-1\neq0$), so it maps a neighbourhood of $-1$ biholomorphically onto a neighbourhood of $+1$ — a fact used repeatedly below.

**L3.2 (difference equation on the petal).** On the attracting petal, put $\widetilde D(\alpha):=D\bigl(z(\alpha)\bigr)$, $z(\alpha)=1-u(\alpha)$. Then $(E)$ reads
$$\widetilde D(\alpha+1)-\widetilde D(\alpha)=g(\alpha):=G\bigl(z(\alpha)\bigr).\tag{L3.2}$$
Under Reading C, $G$ is analytic at $1$, so $g(\alpha)=\sum_{k\ge0}g_k\,u(\alpha)^k$ with $u(\alpha)=\frac2\alpha-\frac{2\ln\alpha}{\alpha^{2}}\cdot\!\left(1+o(1)\right)+\cdots$ (invert L1.4): an asymptotic expansion in $\alpha^{-1}$ and $\alpha^{-1}\ln\alpha$. A particular solution is obtained termwise from $\Delta\alpha=1$, $\Delta\ln\alpha=\alpha^{-1}+O(\alpha^{-2})$, $\Delta\alpha^{-k}=-k\alpha^{-k-1}+\cdots$:
$$\widetilde D_p(\alpha)=g_0\,\alpha+2g_1\ln\alpha+O\!\left(\tfrac{\ln^2\alpha}{\alpha}\right).\tag{L3.3}$$
Since $\alpha=\frac2u+\ln u+O(1)=D_1-D_2+O(1)$ and $\ln\alpha=\ln\frac2u+o(1)=D_2+o(1)$ near $z=1$, **the leading asymptotics of any Reading-C solution at the parabolic point lies in $\operatorname{span}\{D_1,D_2\}$**, with
$$g_0=G(1)=D(-1)\ \text{the coefficient of }D_1 .$$
Check against the span: $D_1$ has $G=D_1(-z)=\frac2{1+z}$, $g_0=1$, and indeed $D_1(\zeta^N z)=N+\ln N+C+o(1)$ (L1.5). $D_2$ has $G=D_2(-z)=\ln\frac2{1+z}$, $g_0=\ln 1=0$, $2g_1$: $G=\ln\frac{2}{2-u}=\frac u2+O(u^2)$ so $g_1=\frac12$, giving $\ln\alpha$ with coefficient $1$; and numerically $D_2(\zeta^Nz_0)=2.688,\,4.670,\,6.917$ at $N=10,10^2,10^3$ (increments $1.98,2.25$ vs $\ln10=2.303$). ✓

**L3.3 (the trap: additive $1$-periodic functions are forbidden).** The general solution of (L3.2) on the petal is $\widetilde D_p+\Pi$ with $\Pi$ $1$-periodic and holomorphic on $\alpha(P)\supset\{\operatorname{Re}\alpha>A\}$. It is tempting to conclude that $(E)$ admits the freedom $D\rightsquigarrow D+\Pi\circ\alpha$. **This is false**, and the reason is L1.6. Let $D$ solve $(E)$ and put $D^\sharp=D+\Pi\circ\alpha$. Then
$$D^\sharp(\zeta z)-D^\sharp(z)=\bigl[D(\zeta z)-D(z)\bigr]+\bigl[\Pi(\alpha+1)-\Pi(\alpha)\bigr]=G(z),\qquad
D^\sharp(-z)=D(-z)+\Pi(\alpha(-z))=G(z)+\Pi(\alpha(z)),$$
because $\alpha(-z)=\alpha(z)$. So $D^\sharp$ solves $(E)$ **iff $\Pi\circ\alpha\equiv0$**. Equivalently: $(E)$ is *not* a difference equation along $\zeta$-orbits alone; it also evaluates $D$ at $-z$, and $-z$ lies in the **same** $\alpha$-fibre as $z$. A corollary of the same computation: no solution of $(E)$ except an even one can be a function of $\alpha$ alone — if $D=F\circ\alpha$ then $D$ is even and $(E)$ degenerates to $D\circ\zeta=2D$.

**L3.4 (the true homogeneous freedom is multiplicative).** By L2.1, two solutions of $(E)$ with the same odd part differ by $T$ with
$$T\ \text{holomorphic on }\mathbb D,\qquad T\circ\zeta=2T. \tag{L3.4}$$
Such a $T$ is automatically even (the left side is), and then $D+T$ solves $(E)$: $T\circ\zeta-T=2T-T=T=T\circ(-\mathrm{id})$. ✓ On a simply connected subdomain of the petal on which $T\neq0$, $\beta:=\log T/\log 2$ satisfies $\beta\circ f=\beta+1$, so $\beta-\alpha$ is $f$-invariant, hence $\beta=\alpha+P(\alpha)$ with $P$ $1$-periodic, i.e.
$$T=2^{\alpha}\,Q(\alpha),\qquad Q=2^{P}\ \ 1\text{-periodic}.$$
A concrete non-zero example on all of $\mathbb D$: $T_\star(z)=2^{\alpha(z)}=e^{\alpha(z)\log2}$, holomorphic on $\mathbb D$ (L1.6), real on $(-1,1)$, even, with $T_\star\circ\zeta=2T_\star$. Hence **the solution set of $(E)$ with no growth hypothesis is strictly larger than the $\ell^\infty$-classified space of Theorem 2**; the extra solutions are exactly the $2^\alpha$-type ones, which grow like $\exp\!\bigl(\tfrac{2\log2}{1-x}\bigr)$ as $x\to1^-$. Theorem 2's boundedness of coefficients (or Cor. 2.2's $C^\infty(\overline{\mathbb D})$) excludes them; so, as L4 shows, does Reading C.

---

## L4. Rigidity and the explicit representation $D=\sum 2^{-n}O\circ\zeta^{\,n}$ — **PROVED**

Throughout L4, $D$ solves $(E)$, $O=\mathrm{odd}(D)$, and $P_\delta:=\{u:|u-\delta|<\delta\}$ (a disc tangent to $u=0$ in the attracting direction $u>0$) is the standard attracting petal for $f(u)=u-\frac{u^2}{2}$. We use the Leau–Fatou fact that **every orbit in the basin eventually enters $P_\delta$** and converges to $0$ tangentially to $u>0$; combined with L1.1 this applies to every $z\in\mathbb D$.

**Lemma L4.1 (iterated form).** For every $N\ge1$ and $z\in\mathbb D$,
$$D(z)=\sum_{n=0}^{N-1}2^{-n}\,O\bigl(\zeta^{\,n}(z)\bigr)\;+\;2^{-N}D\bigl(\zeta^{\,N}(z)\bigr).\tag{L4.1}$$
*Proof.* $N=1$ is (L2.1). If it holds for $N$, substitute $D\circ\zeta^{\,N}=\frac12 D\circ\zeta^{\,N+1}+O\circ\zeta^{\,N}$. $\square$

**Lemma L4.2 (orbit growth under Reading C).** Assume $D$ is analytic at $z=-1$, and set $g_0:=D(-1)$. Then, locally uniformly on $\mathbb D$,
$$D\bigl(\zeta^{\,N}(z)\bigr)=g_0\,N+O(\log N),\qquad O\bigl(\zeta^{\,N}(z)\bigr)=\tfrac{g_0}{2}\,N+O(\log N).$$
*Proof.* By L3.1, $G(y)=D(-y)$ is analytic at $y=1$ with $G(1)=D(-1)=g_0$, so there are $\rho,C>0$ with $|G(y)-g_0|\le C|1-y|$ for $|1-y|<\rho$. Telescoping $(E)$: $D(\zeta^{\,N}z)=D(z)+\sum_{n<N}G(\zeta^{\,n}z)$. By L1.5, $|1-\zeta^{\,n}(z)|\le C'/n$ for $n\ge n_0(K)$, $z\in K, K\subset\mathbb D\ \text{compact}$, so the sum is $Ng_0+O(\sum_{n\le N}1/n)=Ng_0+O(\log N)$. The second statement follows from $O=D-\frac12D\circ\zeta$. $\square$

**Theorem L4.3 (representation).** If $D$ solves $(E)$ and is analytic at $z=-1$ (Reading C, first half), then $2^{-N}D\circ\zeta^{\,N}\to0$ locally uniformly and
$$\boxed{\,D(z)=\sum_{n\ge0}2^{-n}\,O\bigl(\zeta^{\,n}(z)\bigr),\qquad z\in\mathbb D,\ \ O=\mathrm{odd}(D),}\tag{L4.3}$$
the series converging locally uniformly on $\mathbb D$. In particular **a Reading-C solution is uniquely determined by its odd part.**
*Proof.* Immediate from L4.1 + L4.2. Uniqueness: if $D,D'$ are two such with the same odd part, (L4.3) gives $D=D'$. $\square$

**Numerical verification (40 digits, `scratch/t2_checks.py`).** With $O_1=\frac{2z}{1-z^2}$ and $O_2=\operatorname{artanh}z$, the truncated sums $\sum_{n<200}2^{-n}O_i(\zeta^{\,n}z)$ reproduce $D_1,D_2$ to $\le10^{-39}$ at $z=0.3,\,-0.45,\,0.81,\,-0.9$ and $z=0.2+0.5i$. ✓

**Lemma L4.4 (rigidity: the multiplicative freedom dies at $z=-1$).** Let $T$ be holomorphic on $\mathbb D$ with $T\circ\zeta=2T$ (L3.4). If $T$ is **bounded on $U\cap\mathbb D$ for some neighbourhood $U$ of $z=-1$**, then $T\equiv0$.
*Proof.* (Corrected in review; the first version's "truncated sector" step was false, since $P_\delta=D(\delta,\delta)$ is tangent to the imaginary axis and lies in no sector of half-angle $<\frac\pi2$.) Write $z=-1+s$, so $|z|<1\iff|s-1|<1\iff\operatorname{Re}\frac2s>1$; hence $U\cap\mathbb D\supset\{|s|<r_0\}\cap\{\operatorname{Re}\frac2s>1\}\supset P_{\delta_0}$ (in the $s$-variable) for $\delta_0<\min(r_0/2,\tfrac12)$, because $P_{\delta}=\{|s-\delta|<\delta\}=\{\operatorname{Re}\frac1s>\frac1{2\delta}\}$. Also $1-\zeta(-1+s)=s-\frac{s^2}{2}=f(s)$, so $\zeta$ carries $\{z=-1+s\}$ to $\{w=1-f(s)\}$: in the $u$-coordinate at $+1$, $\zeta(U\cap\mathbb D)\supset f(P_{\delta_0})$. In the coordinate $\omega=2/u$ the germ is $\omega\mapsto\omega+1+O(1/\omega)$ and $P_\delta=\{\operatorname{Re}\omega>1/\delta\}$, so $f(P_{\delta_0})\supset P_{\delta_1}$ with $1/\delta_1=1/\delta_0+2$. (Exactly: $F(\omega)=\omega+1+\frac1{\omega-1}$, and on $\operatorname{Re}\omega=a$ the extra term has real part in $(0,\frac1{a-1}]$, so the inclusion holds **iff** $a=1/\delta_0\ge2$ — hence $\delta_0\le\frac12$; for $a<2$ it fails, $F$ having minimum $F(2)=4$ on $\mathbb R$.) On $P_{\delta_1}$ (in $u$) we get $|T|\le2M$, $M:=\sup_{U\cap\mathbb D}|T|$, from $T(\zeta z)=2T(z)$. Now fix $z\in\mathbb D$: by Leau–Fatou the orbit enters $P_{\delta_1}$ for all $n\ge n_1(z)$, so $|T(z)|=2^{-n}|T(\zeta^{\,n}z)|\le2^{-n}\cdot2M\to0$. $\square$

**Corollary L4.5.** $T_\star=2^{\alpha}$ (L3.4) is **not** analytic at $z=-1$ — indeed $|T_\star(x)|=2^{\alpha(x)}\to\infty$ as $x\to-1^+$, since $\alpha(x)=\alpha(-x)\to+\infty$. More generally $T=2^\alpha Q(\alpha)$ with $Q\not\equiv0$ is unbounded near $z=-1$: on $(-1,1)$, $\alpha$ is real and $\to+\infty$ at both ends, while $Q$ restricted to $\mathbb R$ is a bounded continuous $1$-periodic function (its Fourier–Laurent series in $q=e^{2\pi i\alpha}$ converges on $|q|=1$), not identically $0$.

> **Consequence.** Reading C removes *all* of the homogeneous freedom of L3.4 and *all* of the additive periodic freedom of L3.3. Everything now sits in the single free datum $O$, subject to the analyticity requirements at $z=\pm1$ that (L4.3) transmits from $O$ to $D$. This is the reduction that L5 analyses.

---

## L5. The crux: what Reading C becomes for the odd part $O$

**L5.1 (exact reformulation of Reading C) — PROVED.** In the $u=1-z$ coordinate write $\mathcal D(u):=D(1-u)$ and $\mathcal B(u):=D(-1+u)=G(1-u)$. Then $(E)$ is
$$\mathcal D\bigl(f(u)\bigr)-\mathcal D(u)=\mathcal B(u),\qquad f(u)=u-\tfrac{u^2}{2}.\tag{L5.1}$$
The two halves of Reading C say exactly:
$$D\ \text{analytic at }z=-1\iff\mathcal B\ \text{analytic at }u=0;\qquad
D\ \text{continues along }(-\infty,-1)\iff \mathcal B\ \text{analytic on a neighbourhood of }(-\infty,0].$$
Since $u<0$ **is the repelling axis** of $f$ (L1.2), Reading C is precisely: *the cocycle of the difference equation is analytic at the parabolic point and along the whole closed repelling axis.* (In the $x$-variable $z\in(-\infty,-1)\leftrightarrow x\in(0,1)$: Reading C is real-analyticity of $\Phi$ on all of $(0,\infty)$, not on $x<0$; the repelling axis enters only through the reflection $y\mapsto-y$.)

**L5.2 (span subtraction) — PROVED.** Let $\mathcal B(u)=g_0+g_1u+O(u^2)$, i.e. $g_0=D(-1)$, $g_1=D'(-1)$ (well defined by Reading C). Set $\lambda_1:=g_0$, $\lambda_2:=2g_1-g_0$ and
$$R:=D-\lambda_1D_1-\lambda_2D_2 .$$
Then $R$ solves $(E)$, satisfies Reading C, and $R(-1)=R'(-1)=0$, i.e. $\mathcal B_R(u)=O(u^2)$. *Proof.* Elementary: $D_1(-1)=1$, $D_2(-1)=0$, $D_1'(-1)=D_2'(-1)=\frac12$, so $R(-1)=g_0-\lambda_1=0$ and $R'(-1)=g_1-\frac{\lambda_1+\lambda_2}{2}=g_1-g_1=0$. $\square$ Conversely, an element of $\operatorname{span}\{D_1,D_2\}$ with $R(-1)=R'(-1)=0$ is $0$, so
$$\textbf{(RC-span)}\quad\text{every }D\text{ satisfying (RC) lies in }\operatorname{span}\{D_1,D_2\}\iff\textbf{every such }R\textbf{ vanishes identically.}$$
(Throughout, **(RC)** is the *hypothesis* on $D$ and **(RC-span)** the *conclusion* to be decided; revision 2 used the phrase "Reading C" for both.)
Hence $|R(-1+s)|\le C_R|s|^2$ on a disc $B(-1,r)$, $r<1$ — the only input the next lemma needs.

**L5.3 (backward iteration: $R$ is bounded on bounded-$\operatorname{Im}\alpha$ sub-petals) — PROVED** *(repair supplied in review; it replaces a circular argument in revision 1, which deduced boundedness of $R$ from boundedness of $O_R=\frac12(R(z)-R(-z))$ near $+1$ — an equivalent statement. Constants corrected in round 2.)*
Work in $\omega:=2/u$. **Dictionary** (exact, from $|u|^2=4/|\omega|^2$ and $2\operatorname{Re}u=4\operatorname{Re}\omega/|\omega|^{2}$):
$$1-|w|^{2}=\frac{4(\operatorname{Re}\omega-1)}{|\omega|^{2}},\qquad \mathbb D\ \text{near}\ z=1=\{\operatorname{Re}\omega>1\},\qquad D(\tfrac12,\tfrac12)=\{\operatorname{Re}\omega>2\},\qquad P_\delta=\{\operatorname{Re}\omega>\tfrac1\delta\},$$
and the germ is **exactly** $F(\omega):=\dfrac{2}{f(u)}=\omega+1+\dfrac{1}{\omega-1}$. (Revision 2 had this dictionary off by a factor $2$ — "$\{\operatorname{Re}\omega>\frac12\}$", "$\{\operatorname{Re}\omega>1\}$", "$1-|w|^2=(2\operatorname{Re}\omega-1)/|\omega|^2$" — which made $K$ touch $\partial\mathbb D$ at $\theta=2$; the corrected identity is verified to $42$ digits in `scratch/t2_checks.py`.) Fix $\theta\ge\max(12,\,6/r)$, $M>0$, and put
$$\Omega_{\theta,M}:=\{\operatorname{Re}\omega>\theta,\ |\operatorname{Im}\omega|\le M\},\qquad K_{\theta,M}:=\{\theta-2\le\operatorname{Re}\omega\le\theta,\ |\operatorname{Im}\omega|\le 2M\}.$$
$K_{\theta,M}$ is a **compact subset of $\mathbb D$**: by the dictionary its distance to $\partial\mathbb D$ is $\ge\frac{2(\theta-3)}{\theta^{2}+4M^{2}}>0$.
**Claim.** $\displaystyle\sup_{\Omega_{\theta,M}}|R|\ \le\ \underbrace{C_R\Bigl(\tfrac{16}{\theta^{2}}+\tfrac{8}{\theta}\Bigr)}_{\text{uniform in }M}\ +\ \max_{K_{\theta,M}}|R|\ <\ \infty .$
*Proof.* Let $w\in\Omega_{\theta,M}$, $\omega_0=2/(1-w)$, and backward-iterate with the branch $\zeta^{-1}(w)=\sqrt{2w-1}$ near $+1$: $w_k:=\zeta^{-k}(w)$, $u_k=1-w_k$, $\omega_k=2/u_k$, so $F(\omega_k)=\omega_{k-1}$. The branch keeps $w_k\in\mathbb D$ as long as $w_{k-1}\in D(\frac12,\frac12)$, i.e. $\operatorname{Re}\omega_{k-1}>2$, which holds while $\operatorname{Re}\omega_{k-1}\ge\theta-2$. From $F$, two **exact** identities:
$$\operatorname{Re}\omega_k=\operatorname{Re}\omega_{k-1}-1-\operatorname{Re}\tfrac1{\omega_k-1},\qquad \operatorname{Im}\omega_{k-1}=\operatorname{Im}\omega_k\Bigl(1-\tfrac{1}{|\omega_k-1|^{2}}\Bigr).$$
Since $\operatorname{Re}\frac1{\omega_k-1}>0$ on $\operatorname{Re}\omega_k>1$, the numbers $\operatorname{Re}\omega_k$ **strictly decrease with gaps $\ge1$** (so no logarithmic correction is needed anywhere; revision 2's "drop exactly $1$, $O(\log)$ absorbed into $\theta$" was both false and illegitimate). Let $N$ be the first index with $\operatorname{Re}\omega_N\le\theta$. Also $|u_N|\le2|u_{N-1}|\le4/\theta$ (solve $u-\frac{u^2}2=u_{N-1}$ with $|u|\le1$), so $|\omega_N-1|\ge\frac\theta2-1\ge2$ and the last gap is $\le1+\frac12$; hence $\operatorname{Re}\omega_{N-j}\ge\theta-2+j$ for all $j\ge0$ and $w_N\in K_{\theta,M}$ once the $\operatorname{Im}$-drift below is accounted for.
*Im-drift.* $|\operatorname{Im}\omega_k|=|\operatorname{Im}\omega_{k-1}|\bigl(1-|\omega_k-1|^{-2}\bigr)^{-1}\le|\operatorname{Im}\omega_{k-1}|e^{2|\omega_k-1|^{-2}}$, and $|\omega_k-1|\ge\operatorname{Re}\omega_k-1\ge\theta-3+j$, so
$$|\operatorname{Im}\omega_N|\le M\exp\Bigl(2\sum_{j\ge0}(\theta-3+j)^{-2}\Bigr)\le M\,e^{2[(\theta-3)^{-2}+(\theta-3)^{-1}]}\le2M\quad(\theta\ge12),$$
**uniformly in $\operatorname{Re}\omega_0$** — this replaces revision 2's unjustified "enlarge $M$ to $2M$", whose $\sum|\omega_k|^{-1}=O(\log)$ diverges. (Referee numerics: drift factors $1.19,\,1.097,\,1.010,\,1.0002$ for $\operatorname{Im}\omega_0=1,10,10^2,10^3$ from $\operatorname{Re}\omega_0=200$.)
*Telescoping.* $(E)$ at $z=w_k$ (note $\zeta(w_k)=w_{k-1}$) gives $R(w_{k-1})=R(w_k)+R(-w_k)$, hence $R(w)=R(w_N)+\sum_{k=1}^{N}R(-w_k)$. Each $-w_k=-1+u_k$ has $|u_k|=2/|\omega_k|\le2/\operatorname{Re}\omega_k\le2/(\theta-2)\le r$, so $|R(-w_k)|\le C_R|u_k|^{2}\le4C_R(\operatorname{Re}\omega_k)^{-2}$ and
$$\sum_{k=1}^{N}|R(-w_k)|\ \le\ 4C_R\sum_{j\ge0}(\theta-2+j)^{-2}\ \le\ 4C_R\bigl[(\theta-2)^{-2}+(\theta-2)^{-1}\bigr]\ \le\ C_R\Bigl(\tfrac{16}{\theta^{2}}+\tfrac8\theta\Bigr).\qquad\square$$
*(Numerical check, `scratch/t2_checks.py`: for $D_1,D_2$ at $w=0.999$ and $w=0.99+0.005i$ with $N=12$, $D(w)-D(w_N)-\sum_{k\le N}D(-w_k)$ is $<10^{-35}$; the measured backward drop of $\operatorname{Re}\omega$ is $1+O(1/\operatorname{Re}\omega)$ — e.g. $1.0005$, $1.005$ — never exactly $1$.)*
In particular $R$ is bounded on the **real** petal $(1-2/\theta,1)$ and on every $\Omega_{\theta,M}$; the bound is uniform in $M$ except through $\max_{K_{\theta,M}}|R|$.

**L5.4 (the crux: the forced singular part of $O$, bounded form) — PARTIAL.** With $g_0=D(-1)$, $g_1=D'(-1)$ and $s=1+z$,
$$\boxed{\;O(z)=-\frac{g_0}{s}-\Bigl(\frac{g_0}{2}-g_1\Bigr)\ln s+O(1)\quad\text{as }s\to0\text{ inside }\mathbb D\text{ with }|\operatorname{Im}(2/s)|\ \text{bounded.}\;}\tag{L5.4}$$
*Proof.* $O-\lambda_1O_1-\lambda_2O_2=O_R=R-\frac12R\circ\zeta$, which is bounded on the stated regions by L5.3; and $O_1=\frac{2z}{(1-z)(1+z)}=-\frac1s+O(1)$, $O_2=\operatorname{artanh}z=\frac12\ln s+O(1)$ near $z=-1$, with $\lambda_1=g_0$, $\lambda_2=2g_1-g_0$. $\square$
**Check on the span.** $D_1$: $\mathcal B=\frac2{2-u}$, $(g_0,g_1)=(1,\frac12)$, prediction $O_1\sim-\frac1s$ ✓. $D_2$: $\mathcal B=\ln\frac2{2-u}$, $(g_0,g_1)=(0,\frac12)$, prediction $O_2\sim+\frac12\ln s$ ✓.
> **Retraction.** Revision 1 stated (L5.4) with "$+$ analytic at $s=0$" and labelled it PROVED, deriving it from L3.3. That is invalid: L3.3 determines $\widetilde D$ on the petal only modulo a $1$-periodic $\Pi$, which is bounded on the real $\alpha$-axis but of size $e^{2\pi|\operatorname{Im}\alpha|}\sim e^{\pm4\pi i/s}$ off it, so it does not control the germ at $s=0$. Moreover the analytic version *is* gap (C1): via $D(-z)=D(z)-2O(z)$ it says exactly that $R$ extends holomorphically across the parabolic point.

**L5.5 (a Liouville constraint) — PROVED modulo (C0).** Telescoping $(E)$ forward, $|R(-\zeta^{\,n}z)|\le C_R|1-\zeta^{\,n}z|^2=O(n^{-2})$ by L5.2 and L1.5, so
$$L:=R+\sum_{n\ge0}R\circ(-\zeta^{\,n})$$
converges locally uniformly on $\mathbb D$, is holomorphic and $\zeta$-invariant, and equals $\Lambda\circ\alpha$ on the petal with $\Lambda$ $1$-periodic, holomorphic on $\alpha(P_\delta)\supset\{\operatorname{Re}\alpha>A_0\}$ — i.e. holomorphic in $q=e^{2\pi i\alpha}$ on all of $\mathbb C^{*}$. **If** $L$ is bounded on the whole petal (equivalently, by L5.3, if the $\max_{K_{\theta,M}}|R|$ term stays bounded as $M\to\infty$: gap **(C0)**), then $\Lambda$ is bounded on $\mathbb C^{*}$, hence constant, and
$$R(z)+\sum_{n\ge0}R\bigl(-\zeta^{\,n}(z)\bigr)\equiv c,\qquad c=\lim_{u\to0^{+}}R(1-u).$$
Without (C0), L5.3 gives this only on each strip $|\operatorname{Im}\alpha|\le M$, where $\Lambda$ bounded on an annulus around $|q|=1$ yields nothing.

**L5.6 (what is left) — CONJECTURE.** Three gaps separate the above from $R\equiv0$.

* **(C0) Off-axis boundedness.** $R$ is bounded on the "shallow" part of the petal, $\{\operatorname{Re}(2/u)\asymp\theta,\ |\operatorname{Im}(2/u)|\to\infty\}$ — points approaching $z=1$ at distance $\asymp M^{-2}$ from $\partial\mathbb D$. Equivalently the compact-set term in L5.3 is bounded in $M$. This is the *same* phenomenon as the retraction above: the periodic part is invisible on the real axis and grows like $e^{2\pi|\operatorname{Im}\alpha|}$ off it. (C0) is what upgrades L5.4 and L5.5 from "on bounded-$\operatorname{Im}\alpha$ sub-petals" to "on a full neighbourhood". That the exit points really do escape to $z=1$ is not an artefact of the proof: by L5.3's two exact identities $|\operatorname{Im}\omega|$ is non-decreasing backwards with total drift $1+O(1/\theta)$, and $\operatorname{Re}\omega$ falls by $\ge1$ per step with the branch dying at $\operatorname{Re}\omega=2$, so *every* backward orbit of height $M$ exits through $\{2<\operatorname{Re}\omega\le\theta,\ |\operatorname{Im}\omega|\asymp M\}$, i.e. at $|z-1|\asymp2/M$ and $1-|z|\asymp2(\theta-1)/M^{2}$. No choice of exit criterion sends it into a fixed compact set.
  * **(C0$'$) — the legitimate cheapening.** Liouville does not need (C0) in full: if $|L|\le Ce^{2\pi\varepsilon|\operatorname{Im}\alpha|}$ on the petal for some $\varepsilon<1$, then $|\Lambda(q)|\le C(|q|^{\varepsilon}+|q|^{-\varepsilon})$ and every Laurent coefficient $a_n$, $|n|\ge1$, vanishes ($|a_n|\le C\varrho^{\varepsilon\mp n}$, let $\varrho\to\infty$ or $0$), so $\Lambda$ is constant. Thus **$R=o(e^{2\pi|\operatorname{Im}\alpha|})$ on the petal suffices** in place of (C0). It is still not available a priori — the enemy is exactly $\Lambda(q)=e^{q}$-type behaviour.
* **(C1) Crossing the parabolic point.** $R$ extends holomorphically across $z=1$; equivalently (via $D(-z)=D(z)-2O(z)$) the analytic version of (L5.4) holds. Two further formulations are natural. **[Round-2 update: (a) is now PROVED — `reading_c_round2.md` S2.1/S3.1: $\ker\mathcal S=\{$analytic coboundaries$\}$, so convergence of $\widehat{\mathcal D}$ $\iff\mathcal S(\mathcal B_R)=0$, and (C1) $\iff$ (C0) $\wedge\ \mathcal S(\mathcal B_R)=0$ (S2.2). (b) is given a precise meaning there too: $\Lambda^{\pm}$ *is* the horn-map data of the linear equation.]** As printed in revision 3 their equivalence to (C1) was conjectural: (a) the unique formal solution $\widehat{\mathcal D}\in u\mathbb C[[u]]$ of $\mathcal D\circ f-\mathcal D=\mathcal B_R$ converges — uniqueness holds because $\mathcal D\mapsto\mathcal D\circ f-\mathcal D$ is a triangular bijection $u\mathbb C[[u]]\to u^{2}\mathbb C[[u]]$, $a_ku^{k}\mapsto-\frac k2a_ku^{k+1}+\cdots$, but the identification of $\widehat{\mathcal D}$ with an asymptotic expansion of $R$ is not established; (b) the Écalle–Voronin horn maps of $\zeta$ at $z=1$ fix the attracting/repelling lifts of $R$ — this is stated only as a pointer to the standard framework, and is not given a precise meaning in this file. Generic Gevrey-1 divergence of $\widehat{\mathcal D}$ is what would produce a Reading-C counterexample.
* **(C2) Rigidity for solutions analytic at both $\pm1$.** If (C1) holds, $R$ is holomorphic on $\mathbb D\cup\{|z-1|<\varepsilon\}\cup\{|z+1|<\varepsilon\}$ and solves $(E)$. Must $R\equiv0$? Partial evidence: (i) if $R$ is *entire* then $R\equiv0$: with $M(\rho)=\max_{|z|=\rho}|R|$, the circle $|z|=\rho$ maps under $\zeta$ onto $|w-\frac12|=\frac{\rho^2}{2}$, whose disc contains $|w|\le\frac{\rho^2-1}{2}$, so by the maximum principle and $R\circ\zeta=2E$, $M\!\left(\frac{\rho^2-1}{2}\right)\le2M(\rho)$; started at any $\rho_0>1+\sqrt2$ (so that $\frac{\rho_0^2-1}{2}>\rho_0$; at $\rho_0=2$ the iteration *decreases*) this gives $\log\rho_n\asymp2^{\,n}$ and $M(\rho_n)\le2^{\,n}M(\rho_0)$, i.e. $M(\rho)=O(\log\rho)$, so $R$ is constant by Cauchy's estimate, and then $2c=c$; (ii) a $1$-periodic $\Pi$ with $\Pi(\alpha)\to0$ as $\alpha\to+\infty$ along $\mathbb R$ is $\equiv0$; (iii) $\mathcal D_R\equiv\text{const}$ forces $\mathcal B_R\equiv0$, i.e. $R\equiv0$ near $z=-1$, hence $R\equiv0$. The missing step is a bound on the Taylor coefficients of $R$ at $z=1$; the only one available, $M(\frac{1+\rho^2}{2})\le2M(\rho)$, permits $\exp\frac{c}{1-\rho}$ — exactly the $2^{\alpha}$ scale of L3.4, hence too weak.

**Where the ray hypothesis is used.** The second half of Reading C (continuation along $(-\infty,-1)$, equivalently analyticity of $\mathcal B$ along the closed repelling axis $u\le0$) is used **nowhere** in L1–L5 except in the restatement L5.1. Everything proved above uses only analyticity at the single point $z=-1$. Any proof of (C0)/(C1) must therefore draw its strength from the ray — which is also why (C1) is the natural place for it to enter. **[Round-2 retraction, for (C0) only: `reading_c_round2.md` S1.3/S3.3 give $R=\mathcal D_{\rm att}+\Lambda\circ\alpha$ with $\Lambda$ cancelling out of $\mathcal B_R$, so every object the ray controls is $\Lambda$-blind, while (C0) $\iff\Lambda$ const is *global* on $\mathbb D$ (and holds under tempered boundary growth, S4.2). The ray's only established use is the repelling-side solution on $(1,\infty)$ (S1.5). For (C1b) the sentence stands.]**

---

## L6. Status: what is proved, what is not

### Proved here (unconditionally)

| # | Statement | Where |
|---|---|---|
| P1 | $\zeta(\mathbb D)\subset D(\frac12,\frac12)$, $z=1$ is the only fixed point, and $\zeta^{\,n}\to1$ locally uniformly on $\mathbb D$ (Denjoy–Wolff): $\mathbb D$ is contained in the parabolic basin. | L1.1 |
| P2 | $u=1-z$ gives the **exact** normal form $f(u)=u-\frac{u^2}{2}$; the Fatou coordinate is $\alpha(u)=\frac2u+\ln u+h(u)$, $h$ analytic, i.e. $c_1=+1$; $\frac{2}{u_n}=n+\ln n+C+o(1)$. | L1.2–L1.5 |
| P3 | The extension of $\alpha$ to the basin satisfies $\alpha(-z)=\alpha(z)$: **the Fatou coordinate is even**. | L1.6 |
| P4 | $(E)\iff D\circ\zeta=2\,\mathrm{even}(D)\iff D=\frac12D\circ\zeta+O$, $O=\mathrm{odd}(D)$. This is Theorem 2's "odd coefficients are free" in closed form. | L2.1 |
| P5 | **Additive $1$-periodic freedom is forbidden:** $D+\Pi\circ\alpha$ solves $(E)$ iff $\Pi\circ\alpha\equiv0$. No non-even solution is a function of $\alpha$. | L3.3 |
| P6 | The true homogeneous freedom is multiplicative: $T\circ\zeta=2T$, $T=2^{\alpha}Q(\alpha)$; $T_\star=2^{\alpha}$ is a genuine non-zero holomorphic, real-on-$(-1,1)$ example, so the unrestricted solution set of $(E)$ is strictly larger than the $\ell^{\infty}$ space of Theorem 2. | L3.4 |
| P7 | **Rigidity.** $T$ holomorphic on $\mathbb D$, $T\circ\zeta=2T$, $T$ bounded near $z=-1$ $\Rightarrow T\equiv0$. Reading C therefore kills the entire homogeneous freedom. | L4.4–L4.5 |
| P8 | **Representation.** Under Reading C, $D(z)=\sum_{n\ge0}2^{-n}O(\zeta^{\,n}(z))$ on $\mathbb D$, locally uniformly; a Reading-C solution is determined by its odd part. Verified to $10^{-39}$ for $D_1,D_2$. | L4.1–L4.3 |
| P9 | Under Reading C, $D(\zeta^{\,N}z)=D(-1)\,N+O(\log N)$; the coefficient of $D_1$ in the parabolic asymptotics is $D(-1)$ and that of $D_2$ is $2D'(-1)-D(-1)$. | L4.2, L3.3 |
| P10 | **Span subtraction.** $R:=D-g_0D_1-(2g_1-g_0)D_2$, $(g_0,g_1)=(D(-1),D'(-1))$, solves $(E)$, satisfies Reading C, and has $R(-1)=R'(-1)=0$; and Reading C $\iff$ every such $R$ vanishes. | L5.2 |
| P11 | **Boundedness by backward iteration** (repair supplied in review). $|R(-1+s)|\le C_R|s|^2$ propagates backwards along $\zeta^{-1}$ to give $\sup|R|\le C_R(\frac{16}{\theta^2}+\frac8\theta)+\max_{K}|R|$ on every sub-petal $\{\operatorname{Re}\frac2u>\theta,\ |\operatorname{Im}\frac2u|\le M\}$, $\theta\ge\max(12,6/r)$, $K=\{\theta-2\le\operatorname{Re}\frac2u\le\theta,|\operatorname{Im}\frac2u|\le2M\}$ compact in $\mathbb D$. Hence the **leading parabolic asymptotics of every Reading-C solution is $g_0\alpha+2g_1\ln\alpha+O(1)$**, i.e. lies in $\operatorname{span}\{D_1,D_2\}$, and $O(z)=-\frac{g_0}{s}-(\frac{g_0}2-g_1)\ln s+O(1)$ at $z=-1$ — **on bounded-$\operatorname{Im}\alpha$ sub-petals**. The analytic-germ version is *not* proved (it is (C1)). | L5.3–L5.4 |
| P12 | Modulo (C0): $R+\sum_{n\ge0}R\circ(-\zeta^{\,n})$ is a bounded $\zeta$-invariant holomorphic function, hence **constant** $=\lim_{u\to0^+}R(1-u)$ (Liouville in $q=e^{2\pi i\alpha}$ on $\mathbb C^{*}$). **Unconditionally $L$ is only *bounded* on each strip $|\operatorname{Im}\alpha|\le M$ — not constant**: a $1$-periodic $\Lambda$ is bounded on every annulus without being constant. | L5.5 |
| P13 | There is no non-zero *entire* solution of $(E)$ (iteration started at $\rho_0>1+\sqrt2$). | L5.6 (C2)(i) |

### Not proved (the three remaining gaps)

* **(C0)** $R$ is bounded on the shallow part of the petal ($\operatorname{Re}(2/u)\asymp\theta$, $|\operatorname{Im}(2/u)|\to\infty$), equivalently the compact-set term of P11 is bounded in $M$. It suffices to have the weaker **(C0$'$)**: $R=o(e^{2\pi|\operatorname{Im}\alpha|})$ on the petal. Needed to upgrade P11/P12 from sub-petals to a full neighbourhood. Same phenomenon as the retraction in L5.4: the periodic part is invisible on the real $\alpha$-axis and of size $e^{2\pi|\operatorname{Im}\alpha|}$ off it.
* **(C1)** $R$ extends holomorphically across $z=1$ (equivalently, the analytic-germ form of (L5.4)). The reformulations via convergence of $\widehat{\mathcal D}$ and via Écalle–Voronin horn maps are conjectural pointers, not proved equivalences.
* **(C2)** A solution of $(E)$ holomorphic on $\mathbb D$ and analytic at both $z=\pm1$ vanishes identically. True for entire solutions; open in general.

**(C1)+(C2) is a *sufficient* pair for (RC-span).** (C1) is also **necessary**: if (RC-span) holds then $R\equiv0$, which is trivially holomorphic across $z=1$. It is **(C2) alone that is not known to be necessary**, because it quantifies over the larger class "solutions of $(E)$ analytic at $z=\pm1$", with no ray hypothesis — and $(E)$ gives no propagation of a continuation onto $(-\infty,-1)$.

### Honest final statement

> **Reading C is not decided here.** What is decided is its exact shape. Every solution of $(E)$ analytic at $z=-1$ is *uniquely* reconstructed from its odd part by $D=\sum_{n\ge0}2^{-n}O\circ\zeta^{\,n}$ (P8). Its behaviour at the parabolic point is $g_0\alpha+2g_1\ln\alpha+O(1)$ with $g_0=D(-1)$, $g_1=D'(-1)$, and since $\alpha=D_1-D_2+O(1)$, $\ln\alpha=D_2+o(1)$, the leading behaviour is *always* in $\operatorname{span}\{D_1,D_2\}$ — **proved** on the real petal and on every bounded-$\operatorname{Im}\alpha$ sub-petal (P9, P11), by backward iteration from the second-order vanishing at $z=-1$. The corresponding *analytic-germ* statement — that the remainder $R$ is holomorphic across $z=1$, equivalently that $O$ has an analytic remainder at $z=-1$ — is **not** proved; it is gap (C1), and revision 1's claim to the contrary is retracted in L5.4.
>
> All of the "soft" freedom one might expect is nevertheless **eliminated**: the additive $1$-periodic functions of the Fatou coordinate (P5), by $(E)$ itself, because $\alpha$ is even (P3); and the multiplicative $2^{\alpha}$ homogeneous solutions (P6–P7), by analyticity at $z=-1$. What survives is precisely the *off-axis* part of the periodic freedom, which is invisible on $(-1,1)$ and of size $e^{2\pi|\operatorname{Im}\alpha|}$ elsewhere: it is the common source of gaps (C0) and (C1).
>
> So (RC-span) follows from the pair **(C1)+(C2)**, of which (C1) is necessary and (C2) is not known to be — whether a solution whose parabolic cocycle vanishes to second order and is analytic along the repelling axis must vanish. This is a resurgence question about the germ $u\mapsto u-\frac{u^2}{2}$, not a coefficient question. **[Round-2 correction: the germ's resurgence is now computed and is *non-trivial already for the Fatou cocycle* ($\mathcal S(\mathcal B_0)\ne0$, `reading_c_round2.md` S2.3), so this phrasing is too narrow: what remains open is which cocycles the *disc* produces.]** Two honest caveats: the ray half of Reading C is used nowhere in L1–L5 except the restatement L5.1, so any proof must extract new strength from it **[Round-2: retracted for (C0); see the bracket in L5.6 and `reading_c_round2.md` S4.1/Q11]**; and while the Theorem-2 counterexamples are singular at $z=\pm1$ (Prop 2.5) — consistent with a positive answer — that is evidence, not proof.

*Scripts:* `scratch/t2_checks.py` (40-digit verification of P8, of the L1.5/L3.3 growth constants, of the L5.3 backward telescoping, and of the L5.3 $\omega$-dictionary).

> **Round 2 (2026-08-25), `theorems/reading_c_round2.md`.** Supersedes L5.3/P11 by a uniform petal bound ($R=\mathcal D_{\rm att}+\Lambda\circ\alpha$ with $\mathcal D_{\rm att}$ the forward orbit sum, bounded on **all** of $\{\operatorname{Re}\frac2u>\theta\}$), proves **(C0) $\iff$ $\Lambda$ const** and **(C1) $\iff$ (C0) $\wedge$ $\mathcal S(\mathcal B_R)=0$** with $\mathcal S$ the bi-infinite-orbit-sum Stokes obstruction, proves (C0) under tempered boundary growth, and **proves** $\mathcal S\not\equiv0$ on the class of ray-analytic cocycles (witness: the Fatou cocycle $\mathcal B_0$) — so the ray half of (RC), read as a condition on the cocycle alone, does not force $\mathcal S=0$; whether a *realisable* $\mathcal B_R$ can have $\mathcal S\ne0$ is open (those witnesses are excluded by P13).
