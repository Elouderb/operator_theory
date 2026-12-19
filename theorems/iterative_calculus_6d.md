# Iterative Calculus on the 6D Master Space $(s, u, q, r, a, b)$

**Date:** 2026-12-12  
**Status:** Complete, self-contained iterative calculus theory (all-order derivatives $\partial^m$ and iterated antiderivatives $I^m$) across all coordinates of the 6-dimensional master space $\mathcal{M}_6(\tau) = \{(s, u, q, r, a, b)\}$ and its rational degeneration, synthesizing Paper 6 ([`tetration_iterated_calculus.md`](./tetration_iterated_calculus.md)), the 6D master space ([`suqrab_master_space.md`](./suqrab_master_space.md)), the 5D elliptic integration geometry ([`suqab_geometry.md`](./suqab_geometry.md)), and the rational integration theory ([`sqr_geometry_integration.md`](./sqr_geometry_integration.md)).  
**Verification Script:** [`scratch/verify_iterative_calculus_6d.py`](../scratch/verify_iterative_calculus_6d.py) (**171/171 checks passing** in **27.72 s** at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 30-digit `mpmath` verification).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure analytic/algebraic argument.
- **`[PROVED (computer-assisted)]`** — proof uses an exact symbolic identity mechanically verified in `SymPy`.
- **`[NUMERICAL]`** — numerically verified in `mpmath` (`scratch/verify_iterative_calculus_6d.py`, precision stated explicitly).
- **`[NULL]`** — conjectured/expected property fails rigorously (exact obstruction proved).
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Master Theorem Index

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **Universal Polynomiality & Reciprocal-Stirling Closed Form of $\Psi^{(m)}_{1,q}(y)$** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` | Anchored at $y_0 = 0$ on rational Construction A ($s=1$), EVERY higher potential $\Psi^{(m)}_{1,q}(y)$ is a pure degree-$(m+1)$ polynomial divisible by $y$ (**zero logarithms!**) with exact closed coefficients $c_{m,k}(q) = (1-q)^{k-1} q^{m+1-k} a_{m,k}$, $a_{m,k} = \frac{1}{(k-1)!}\sum_{j=1}^k \frac{(-1)^{j-1}\binom{k-1}{j-1}}{j^{m-k+2}} = \frac{1}{k!}h_{m+1-k}(1, \frac{1}{2}, \dots, \frac{1}{k})$ and exact bivariate GF $G_q(y, z) = e^{z(1-q)y} y^{qz}\int_0^y e^{-z(1-q)t} t^{-qz}\,dt$. Closed all-order towers are also proved at $s = 0$ (monomials) and $s = -1$ (affine + degree-$m$ log-polynomials). |
| **I · Thm. I.2** | **Exact $m$-Fold Iterated Antiderivatives on Strips 1 & 2, 1D Volumes & $2^m$-Corner Hypercube Law** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` (30–32 digits) | For **every** generator $\Phi$ (rational or elliptic, any gauge), $I_{b_0}^m[M_\Phi(a, \cdot)](b) = \Phi(a)^{-m}\Psi^{(m)}_\Phi(M_\Phi(a, b)) - \sum_{j=0}^{m-1}\Phi(a)^{-(m-j)}\Psi^{(m-j)}_\Phi(M_\Phi(a, b_0))\frac{(b-b_0)^j}{j!}$ (with **all boundary terms vanishing identically** when anchored at $y_0 = e_\Phi$!). At rational $s = 1$, $I_0^m[M_q(a,\cdot)](b)$ is **purely elementary** (zero Lambert-$W$ integrals!), reducing $V_M^{(m)}(1, q)$ to a 1D Lambert-$W$-free integral with exact $q = 1$ value $\frac{1}{(m-1)!}\bigl(2^{m-1}\ln 2 - \sum_{k=1}^{m-1}\frac{2^{m-1-k}}{k}\bigr)$. Strip 1 obeys an exact $I_{\Phi, b_0}^m[A_\Phi]$ identity and a $2^m$-corner hypercube volume law. |
| **I · Thm. I.3** | **Elliptic Higher Potential Tower $\Psi^{(m),\mathrm{ell}}_{s,q;\tau}$, Symmetric-Box Conservation & Iterated Elliptic Sophomore's Dream** | `[PROVED]` + `[NUMERICAL]` (29–32 digits) | Exact Cauchy representation $\Psi^{(m),\mathrm{ell}}_{u_0}(u) = \frac{1}{(m-1)!}\int_{u_0}^u (\Phi(u)-\Phi(t))^{m-1}t\Phi'(t)\,dt$, exact $s=1$ decomposition of $\Psi^{(1),\mathrm{ell}}$ ($u\zeta - \ln\sigma$) and $\Psi^{(2),\mathrm{ell}}$ (isolating $S_1 = \int\ln\sigma$ via an exponentially convergent Clausen/$\operatorname{Li}_2$ $q_\tau$-series and $Z_2 = \int\zeta^2$), universal all-order center-gauge conservation $\int_{\omega_1-\delta}^{\omega_1+\delta} I_0^m[M^{\mathrm{ctr}}]\,da = 2\delta\omega_1\frac{b^m}{m!}$, and exact $m \to \infty$ decay limit $\lim_{m\to\infty} m!\,I^{m,\mathrm{ell,ctr}}(s, q; \tau) = (\Phi^{\mathrm{ctr}})^{-1}(-q^{1/s}) < \omega_1$ ($s > 0$) vs. $\omega_1$ ($s \le 0, q < 1$) contrasting rational $m!\,I^m[x^x](1) \to 1$. |
| **II · Thm. II.1** | **Iterated $V_{s,q}^{\mathrm{ell}}$-Derivatives & Bell/Faà-di-Bruno Calculus on $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (21–31 digits) | Proves $\partial_b^m M^{\mathrm{ell}}_{s,q;\tau}(a,b) = \Phi(a)^m (V^{\mathrm{ell}})^m(y)$ and exact factorized Bell-product formula for $\partial_a^{m_1}\partial_b^{m_2} A^{\mathrm{ell}}_{s,q;\tau}(a,b)$. Derives the Bell inversion formula $Q_m = \Phi'^{2m-1}(V^{\mathrm{ell}})^m(u) = \sum_{k=1}^{m-1}(-1)^k (\Phi')^{m-1-k} B_{m+k-1, k}(0, \Phi'', \dots, \Phi^{(m)})$, explicit Weierstrass polynomials $Q_1, \dots, Q_4$ at $s = 1$, exact pole order $3(m-1)$ as $u \to 0^+$ ($Q_m \sim m! q^{(m-1)/s} u^{-3(m-1)}$ for $s > 0$), and exact critical-point scaling $Q_m \sim C_m (u - u_*)^{(m-1)(1-s)/s}$ at $\wp(u_*)^s = -c_q^{-1}$ (finite $(-1)^{m-1}(2m-3)!!\alpha^{m-1}$ at $s = 1$). |
| **III · Thm. III.1** | **Elliptic Julia-Flow Derivatives, Bell Shift Recursion & Dual Branch Sign Law for $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` (31–33 digits) | Establishes the elliptic Julia vector field $J_{s,q;a}(x) = \kappa(x)/\kappa'(x)$, autonomous flow $T^{(m)}(y) = (\ln\lambda)^m (J_{s,q;a}\partial_x)^m(x)|_{x=T(y)}$, exact elliptic Bell shift recursion $T^{(m)}(y+1) = \sum_{k=1}^m \Phi_C(a)^k (V^{\mathrm{ell}})^k(T(y+1)) B_{m,k}(T'(y), \dots)$ (degenerating to Paper 6's Kneser Bell shift at rational $s=q=1$), and dual opposite-sign pattern $(+,-,+,-)$ on the lower concave branch vs. $(-,+,-,+)$ on the upper convex branch. |
| **III · Thm. III.2** | **Iterated Height Antiderivatives $I_{y_0}^m[T_{s,q;\tau}^{\mathrm{ell}}]$ & Fractional Extensions** | `[PROVED]` + `[NUMERICAL]` (30–32 digits) | Exact exponentially convergent Koenigs series $I_{y_0}^m[T](y) = \frac{L}{m!}(y-y_0)^m + P_{m-1}(y) + \sum_{k\ge 1}\frac{c_k u_0^k}{(k\ln\lambda)^m}\lambda^{ky}$, plus exact Mittag-Leffler Riemann–Liouville $I_{y_0}^\alpha$ and Weyl excess $W_+^\alpha$ series. |
| **III · Thm. III.3** | **Exact Saddle-Node ($1/2 - m$) & Whitney Cusp ($1/3 - m$) Derivative Blowup Laws** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` (to $10^{-5}$–$10^{-11}$ rel.) | Proves exact Puiseux derivative blowup $\partial_a^m L_\pm(a) \sim \pm\sigma^m K_{\mathrm{fold}}\frac{(-1)^{m-1}(2m-3)!!}{2^m}|a - a_{\mathrm{fold}}|^{1/2 - m}$ at both saddle-node folds ($a_{\mathrm{low}}, a_{\mathrm{high}}$) and exact cubic-root blowup $\partial_a^m L(a) \sim K_{\mathrm{cusp}}(\prod_{j=0}^{m-1}(\frac{1}{3}-j))\operatorname{sgn}(a-a_{\mathrm{cusp}})^{m-1}|a-a_{\mathrm{cusp}}|^{1/3 - m}$ at the Whitney cusp $(a_{\mathrm{cusp}}, C_{\mathrm{cusp}})$, with exact leading constants $K_{\mathrm{fold}}, K_{\mathrm{cusp}}$ and multiplier exponents $1 - \lambda \sim |a-a_{\mathrm{fold}}|^{1/2}$ vs. $|a-a_{\mathrm{cusp}}|^{2/3}$. |
| **IV · Thm. IV.1** | **All-Order Bernoulli-Cumulant / Taylor-Remainder Identity for $\partial_s^m \ln F_{s,q}(e^\theta)$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (29–33 digits) | Generalizes `suqrab_master_space.md` Thm. IV.1 (KL-divergence) to ALL $m \ge 1$: $\partial_s^m \ln F_{s,q}(e^\theta) = \frac{(-1)^m m!}{s^{m+1}}\sum_{j=0}^m \frac{(-s\theta)^j}{j!}K_q^{(j)}(s\theta) = \frac{1}{s^{m+1}}\int_0^{s\theta} t^m K_q^{(m+1)}(t)\,dt = \int_0^\theta u^m K_q^{(m+1)}(su)\,du$ (singularity-free at $s=0$, giving $\frac{\theta^{m+1}}{m+1}\kappa_{m+1}(\mathrm{Bern}(q))$!), with exact all-order parity dualities under $(q \leftrightarrow 1-q, s \leftrightarrow -s)$ and $(\theta \leftrightarrow -\theta, s \leftrightarrow -s)$, and global concavity-flip $-\operatorname{sgn}(s)$ at $m=2, q=\frac{1}{2}$. |
| **IV · Thm. IV.2** | **$m$-Fold Cauchy & Beta-Weighted Stolarsky Averages, Universal Geometric Collapse & Reflection Uniqueness** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (30–31 digits) | Evaluates $S^{(m)}_s(w)$ in exact rational/binomial form and $\mathcal{B}_{a,b}(s; w) = {}_2F_1(-1/s, a; a+b; 1 - w^s)$, proving universal weight-swap duality $\mathcal{B}_{a,b}(s; w) = w\,\mathcal{B}_{b,a}(s; w^{-1})$ and **universal geometric collapse** $\mathcal{B}_{a,b}(-\frac{1}{a+b}; w) \equiv w^{\frac{a}{a+b}} = \Phi'_{0, \frac{a}{a+b}}(w)$ for ALL $a, b > 0$ (shifting the elliptic phase boundary to $s = -\frac{1}{2b}$). Proves rigorously (`[NULL]`) that global reflection duality $\mathcal{B}_{a,b}(s;w)\mathcal{B}_{b,a}(s';w) \equiv w$ holds **if and only if** $(a, b) = (1, 1)$ (breaking at $O((\ln w)^3)$ for $a \neq b$ and at $O((\ln w)^4)$ for $a = b \neq 1$). |

---

## 0. Standing Notation and Conventions

We maintain complete notational consistency with [`tetration_iterated_calculus.md`](./tetration_iterated_calculus.md), [`suqrab_master_space.md`](./suqrab_master_space.md), [`suqab_geometry.md`](./suqab_geometry.md), and [`sqr_geometry_integration.md`](./sqr_geometry_integration.md):
- **Iterated antiderivatives:** For any locally integrable $\varphi$ on an interval containing $x_0$ and $x$,
  $$I_{x_0}^m[\varphi](x) := \frac{1}{(m-1)!}\int_{x_0}^x (x - t)^{m-1}\,\varphi(t)\,dt \quad (m \in \mathbb{Z}_{\ge 1}), \qquad I_{x_0}^\alpha[\varphi](x) := \frac{1}{\Gamma(\alpha)}\int_{x_0}^x (x - t)^{\alpha-1}\,\varphi(t)\,dt \quad (\alpha > 0),$$
  with $I^m := I_0^m$.
- **Bell polynomials:** Partial exponential Bell polynomials $B_{m,k}(z_1, \dots, z_{m-k+1})$ ($B_{0,0} = 1$, $B_{m,0} = 0$ for $m \ge 1$) and complete exponential Bell polynomials $B_m(z_1, \dots, z_m) = \sum_{k=1}^m B_{m,k}(z_1, \dots, z_{m-k+1})$.
- **Rational $(s, q)$ surface:** $\Phi'_{s,q}(y) = ((1-q) + q y^{-s})^{1/s}$ ($s \neq 0$), $\Phi'_{0,q}(y) = y^{-q}$ on $(0, \infty)$; at $s = 1$ (Construction A), $\Phi_{1,q}(y) = \Phi_q(y) = (1-q)y + q\ln y$ with moving identity $e_q = \frac{q}{1-q} W_0\!\left(\frac{1-q}{q}\right) \in (0, 1)$, Strip 1 $A_q(a, b) = \Phi_q^{-1}(\Phi_q(a)+\Phi_q(b))$, Strip 2 $M_q(a, b) = \Phi_q^{-1}(b\,\Phi_q(a))$.
- **Elliptic $(s, u, q)$ surface & 6D fiber $\mathcal{M}_6(\tau)$:** Real-invariant lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\omega_1 > 0$, $\tau = \omega_3/\omega_1 \in \mathbb{H}$, $q_\tau = e^{2\pi i\tau}$), real identity branch $I = (0, 2\omega_1)$, positivity chamber $e_1 = \wp(\omega_1) > 0$, generator derivative $\Phi'_{s,q;\tau}(u) = F_{s,q}(\wp(u;\tau))$ where $F_{s,q}(w) = ((1-q) + q w^s)^{1/s}$ ($s \neq 0$) and $F_{0,q}(w) = w^q$. The 1-parameter gauge family is $\Phi_C(u) = \Phi^{\mathrm{ctr}}_{s,q;\tau}(u) + C$ with center-gauge ($C = 0$, $e_0 = \omega_1$), $s = 1$ origin-gauge ($\Phi^{\mathrm{orig}}_{1,q;\tau}(u) = (1-q)u - q\zeta(u)$), and compact $0^+$-gauge ($C = L_{s,q;\tau} < \infty$).

---

## Part I — The Higher Potential Tower $\Psi^{(m)}_{s,q}$ & Exact $m$-Fold Iterated Antiderivatives on Strips 1 & 2

### I.1 Universal Higher Potential Tower and Exact Rational All-Order Closed Forms

Let $\Phi : I \to J$ be any $C^\infty$ strictly increasing generator with $\Phi' > 0$ on an open interval $I$, and fix an anchor $y_0 \in \overline{I}$ (for which the integrals below converge). Define recursively the **higher potential tower** $\Psi^{(m)}_{\Phi,\,y_0}$ ($m \ge 0$) by
$$\Psi^{(0)}_{\Phi,\,y_0}(y) := y, \qquad \Psi^{(m)}_{\Phi,\,y_0}(y) := \int_{y_0}^y \Psi^{(m-1)}_{\Phi,\,y_0}(t)\,\Phi'(t)\,dt \qquad (m \ge 1). \tag{I.1}$$
Thus $\Psi^{(1)} = \Psi$ recovers the first potential of [`sqr_geometry_integration.md`](./sqr_geometry_integration.md) Thm. III.1 and [`suqab_geometry.md`](./suqab_geometry.md) Thm. III.2, and $\Psi^{(2)} = \Omega$ recovers the second potential of [`sqr_geometry_integration.md`](./sqr_geometry_integration.md) Thm. V.1 and [`suqab_geometry.md`](./suqab_geometry.md) Thm. III.3.

**Lemma I.0 (Rectified derivative & single-integral Cauchy representation of $\Psi^{(m)}$; `[PROVED]`).**
*In the rectified coordinate $w = \Phi(y) \in J$, set $\widetilde{\Psi}^{(m)}(w) := \Psi^{(m)}_{\Phi,\,y_0}(\Phi^{-1}(w))$. Then for every integer $m \ge 1$:*
1. $\frac{d^j}{dw^j}\widetilde{\Psi}^{(m)}(w) = \widetilde{\Psi}^{(m-j)}(w)$ for all $0 \le j \le m$; in particular $\frac{d^m}{dw^m}\widetilde{\Psi}^{(m)}(w) = \Phi^{-1}(w)$ and $\frac{d^j}{dw^j}\widetilde{\Psi}^{(m)}(\Phi(y_0)) = 0$ for all $0 \le j \le m - 1$.
2. *($\Phi$-Cauchy representation)* For every $y \in I$,
   $$\boxed{\;\Psi^{(m)}_{\Phi,\,y_0}(y) = \frac{1}{(m - 1)!}\int_{y_0}^y \bigl(\Phi(y) - \Phi(t)\bigr)^{m-1}\,t\,\Phi'(t)\,dt.\;} \tag{I.2}$$
3. *(Anchor-shift identity)* Changing the anchor from $y_0$ to any other basepoint $y_1 \in \overline{I}$ shifts $\Psi^{(m)}$ by an exact degree-$(m-1)$ polynomial in $\Phi(y) - \Phi(y_1)$:
   $$\Psi^{(m)}_{\Phi,\,y_1}(y) = \Psi^{(m)}_{\Phi,\,y_0}(y) - \sum_{j=0}^{m-1} \Psi^{(m-j)}_{\Phi,\,y_0}(y_1)\,\frac{\bigl(\Phi(y) - \Phi(y_1)\bigr)^j}{j!}. \tag{I.3}$$

*Proof.* (1) By the chain rule, $\frac{d}{dw}\widetilde{\Psi}^{(m)}(w) = (\Psi^{(m)})'(y)/\Phi'(y) = \Psi^{(m-1)}(y) = \widetilde{\Psi}^{(m-1)}(w)$; induction gives $\frac{d^j}{dw^j}\widetilde{\Psi}^{(m)} = \widetilde{\Psi}^{(m-j)}$, and $\Psi^{(r)}_{\Phi, y_0}(y_0) = 0$ for all $r \ge 1$ gives the vanishing initial derivatives at $w_0 = \Phi(y_0)$. (2) By Cauchy's iterated-integral formula in $w$, $\widetilde{\Psi}^{(m)}(w) = \frac{1}{(m-1)!}\int_{w_0}^w (w - \xi)^{m-1}\Phi^{-1}(\xi)\,d\xi$; substituting $\xi = \Phi(t)$, $d\xi = \Phi'(t)\,dt$ gives (I.2). (3) Both sides have identical $m$-th $w$-derivative $\Phi^{-1}(w)$ and vanish along with their first $m-1$ $w$-derivatives at $w_1 = \Phi(y_1)$. $\blacksquare$

---

On the rational $(s, q)$ surface, all three canonical algebraic slices $s \in \{1, 0, -1\}$ integrate in **exact closed form to ALL orders $m \ge 1$**, with Construction A ($s = 1$) exhibiting a remarkable **logarithm-free polynomial tower** governed by reciprocal-alphabet Stirling / complete homogeneous symmetric polynomials:

**Theorem I.1 (Universal polynomiality at $s = 1$, exact closed-form tower across $s \in \{1, 0, -1\}$, & bivariate generating function; `[PROVED]` + `[PROVED (computer-assisted)]`).**
1. **Universal polynomiality & exact closed coefficients at $s = 1$ (Construction A):** *With $\Phi'_{1,q}(t) = (1-q) + q/t$ and anchor $y_0 = 0$, for **every** integer $m \ge 0$, $\Psi^{(m)}_{1,q}(y)$ is a pure polynomial in $y$ of exact degree $m + 1$ divisible by $y$ (**zero logarithms!**):*
   $$\boxed{\;\Psi^{(m)}_{1,q}(y) = \sum_{k=1}^{m+1} c_{m,k}(q)\,y^k, \qquad c_{m,k}(q) = (1 - q)^{k-1}\,q^{m+1-k}\,a_{m,k},\;} \tag{I.4}$$
   *where the purely combinatorial rational coefficients $a_{m,k} \in \mathbb{Q}_{>0}$ satisfy the weighted Pascal-type recurrence $a_{0,1} = 1$, $k\,a_{m,k} = a_{m-1, k-1} + a_{m-1, k}$ ($1 \le k \le m + 1$, $a_{m,0} = a_{m, m+2} = 0$) and admit the **exact closed-form representations**:*
   $$\boxed{\;a_{m,k} = \frac{1}{(k - 1)!}\sum_{j=1}^k \frac{(-1)^{j-1}\binom{k - 1}{j - 1}}{j^{m - k + 2}} = \frac{1}{k!}\,h_{m+1-k}\!\left(1,\, \frac{1}{2},\, \dots,\, \frac{1}{k}\right) = \frac{1}{k!}\sum_{1 \le i_1 \le \cdots \le i_{m+1-k} \le k} \frac{1}{i_1 i_2 \cdots i_{m+1-k}},\;} \tag{I.5}$$
   *where $h_r$ is the complete homogeneous symmetric polynomial of degree $r$ (the exact reciprocal-alphabet analogue of the Stirling numbers of the second kind $S_2(m+1, k) = h_{m+1-k}(1, 2, \dots, k)$). Distinguished diagonals:*
   $$a_{m, 1} = 1, \qquad a_{m, 2} = 1 - \frac{1}{2^{m+1}}, \qquad a_{m, m} = \frac{H_m}{m!}, \qquad a_{m, m+1} = \frac{1}{(m + 1)!}.$$
   *Explicit polynomials for $m = 0, 1, 2, 3$:*
   $$\begin{aligned}
   \Psi^{(0)}_{1,q}(y) &= y, \\
   \Psi^{(1)}_{1,q}(y) &= q y + \frac{1 - q}{2}\,y^2, \\
   \Psi^{(2)}_{1,q}(y) &= q^2 y + \frac{3}{4}q(1 - q)\,y^2 + \frac{(1 - q)^2}{6}\,y^3 \quad (= \Omega_{1,q}(y)), \\
   \Psi^{(3)}_{1,q}(y) &= q^3 y + \frac{7}{8}q^2(1 - q)\,y^2 + \frac{11}{36}q(1 - q)^2\,y^3 + \frac{(1 - q)^3}{24}\,y^4.
   \end{aligned} \tag{I.6}$$
2. **Exact bivariate generating function of the $s = 1$ tower:** *For all $y > 0$ and $|z| < 1/q$ ($\operatorname{Re}(qz) < 1$),*
   $$\boxed{\;G_q(y, z) := \sum_{m=0}^\infty \Psi^{(m)}_{1,q}(y)\,z^m = e^{z(1-q)y}\,y^{qz}\int_0^y e^{-z(1-q)t}\,t^{-qz}\,dt = \sum_{k=1}^\infty \frac{(1 - q)^{k-1}\,z^{k-1}}{\prod_{j=1}^k (j - qz)}\,y^k.\;} \tag{I.7}$$
3. **Exact all-order towers at $s = 0$ and $s = -1$:**
   - **At $s = 0$** ($\Phi'_{0,q}(y) = y^{-q}$, anchor $y_0 = 0$, $q \in [0, 1)$): *pure monomial tower,*
     $$\Psi^{(m)}_{0,q}(y) = \frac{y^{1 + m(1-q)}}{\prod_{j=1}^m \bigl(1 + j(1 - q)\bigr)} \qquad (m \ge 0). \tag{I.8}$$
   - **At $s = -1$** ($\Phi'_{-1,q}(y) = \frac{1}{(1-q) + qy}$, anchor $y_0 = 1$, $w := (1-q) + qy$, $q \in (0, 1]$): *affine plus degree-$m$ log-polynomial tower,*
     $$\Psi^{(m)}_{-1,q;\,y_0=1}(y) = \frac{w - 1}{q^{m+1}} - \frac{1}{q^{m+1}}\sum_{j=1}^{m-1} \frac{(\ln w)^j}{j!} - \frac{1 - q}{q^{m+1}}\,\frac{(\ln w)^m}{m!} \qquad (m \ge 1). \tag{I.9}$$

*Proof.*
(1) Induct on $m \ge 0$. For $m = 0$, $\Psi^{(0)}_{1,q}(y) = y$ has $c_{0,1} = 1$, $a_{0,1} = 1$. Assuming $\Psi^{(m-1)}_{1,q}(t) = \sum_{j=1}^m c_{m-1, j}(q)\,t^j$, multiplying by $(1-q) + q/t$ yields a polynomial with **no $t^{-1}$ term** (since $j \ge 1 \implies j - 1 \ge 0$!), so integrating from $0$ to $y$ produces zero logarithms and gives
$$\Psi^{(m)}_{1,q}(y) = \sum_{j=1}^m c_{m-1, j}(q)\left(\frac{1-q}{j+1}\,y^{j+1} + \frac{q}{j}\,y^j\right) = \sum_{k=1}^{m+1}\left(\frac{1-q}{k}c_{m-1,k-1}(q) + \frac{q}{k}c_{m-1,k}(q)\right)y^k.$$
Setting $c_{m,k}(q) = (1-q)^{k-1} q^{m+1-k} a_{m,k}$ cancels all factors of $q$ and $(1-q)$ identically, leaving $k a_{m,k} = a_{m-1, k-1} + a_{m-1, k}$. Define the ordinary generating function $A_k(z) := \sum_{m=k-1}^\infty a_{m,k}\,z^m$. Multiplying the recurrence by $z^m$ and summing over $m \ge 1$ gives $(1-z)A_1(z) = 1$ and $(k-z)A_k(z) = z A_{k-1}(z)$ for $k \ge 2$, whence
$$A_k(z) = \frac{z^{k-1}}{\prod_{j=1}^k (j - z)} = \frac{z^{k-1}}{k!\prod_{j=1}^k (1 - z/j)}.$$
Expanding $\prod_{j=1}^k (1 - z/j)^{-1} = \sum_{r=0}^\infty h_r(1, \frac{1}{2}, \dots, \frac{1}{k})\,z^r$ gives the second identity in (I.5). Decomposing $\prod_{j=1}^k (j - z)^{-1} = \sum_{j=1}^k \frac{r_j}{j - z}$ with residues $r_j = \prod_{i \neq j}(i - j)^{-1} = \frac{(-1)^{j-1}}{(k-1)!}\binom{k-1}{j-1}$ and expanding $(j-z)^{-1} = \sum_{n=0}^\infty z^n/j^{n+1}$ extracts $[z^m] A_k(z) = \frac{1}{(k-1)!}\sum_{j=1}^k (-1)^{j-1}\binom{k-1}{j-1} j^{-(m-k+2)}$, proving (I.5).

(2) Differentiating $G_q(y, z) = \sum_{m=0}^\infty \Psi^{(m)}_{1,q}(y) z^m$ in $y$ gives the linear ODE $\partial_y G_q = 1 + z\Phi'_{1,q}(y) G_q$ with $G_q(0, z) = 0$. The integrating factor $e^{-z\Phi_{1,q}(y)} = e^{-z(1-q)y} y^{-qz}$ solves this uniquely as the integral in (I.7) for $\operatorname{Re}(qz) < 1$. Substituting $t = y u$ ($u \in [0, 1]$), expanding $e^{z(1-q)y(1-u)}$ in powers of $y$, and evaluating $\int_0^1 (1-u)^n u^{-qz}\,du = \frac{n!\,\Gamma(1-qz)}{\Gamma(n+2-qz)} = \frac{n!}{\prod_{j=1}^{n+1}(j - qz)}$ yields the series in (I.7).

(3) Both (I.8) and (I.9) follow immediately by differentiating in $y$ and checking the boundary values $\Psi^{(m)}_{0,q}(0) = 0$ and $\Psi^{(m)}_{-1,q;\,y_0=1}(1) = 0$. All symbolic identities (I.4)–(I.9) are additionally verified in `SymPy` for $m \le 6$ in `scratch/verify_iterative_calculus_6d.py` (Group 1). $\blacksquare$

---

### I.2 Exact $m$-Fold Iterated Antiderivatives on Strips 1 & 2, 1D Volumes & $2^m$-Corner Hypercube Law

**Theorem I.2 (Universal $m$-fold iterated antiderivatives on Strips 1 & 2, 1D Lambert-$W$-free volumes, & $2^m$-corner hypercube formula; `[PROVED]`, `[NUMERICAL]` to 30–32 digits).**
*Let $\Phi : I \to J$ be any $C^\infty$ strictly increasing generator (rational or elliptic, in any additive gauge) with neutral element $e_\Phi := \Phi^{-1}(0) \in I$ (when $0 \in J$), and let $\Psi^{(m)}_\Phi := \Psi^{(m)}_{\Phi,\,y_0}$ be its higher potential tower anchored at any $y_0 \in \overline{I}$.*
1. **Universal $m$-fold Strip-2 $b$-antiderivative (`[PROVED]`):** *For every integer $m \ge 1$, every $a \in I$ with $\Phi(a) \neq 0$, and every $b_0, b$ such that $M_\Phi(a, \beta) = \Phi^{-1}(\beta\,\Phi(a)) \in I$ on the segment between $b_0$ and $b$:*
   $$\boxed{\;I_{b_0}^m\bigl[M_\Phi(a, \cdot)\bigr](b) = \frac{\Psi^{(m)}_\Phi\bigl(M_\Phi(a, b)\bigr)}{\Phi(a)^m} - \sum_{j=0}^{m-1} \frac{\Psi^{(m-j)}_\Phi\bigl(M_\Phi(a, b_0)\bigr)}{\Phi(a)^{m-j}}\,\frac{(b - b_0)^j}{j!}.\;} \tag{I.10}$$
   *In particular, anchoring the integral at $b_0 = 0$ (where $M_\Phi(a, 0) = e_\Phi$):*
   $$I_0^m\bigl[M_\Phi(a, \cdot)\bigr](b) = \frac{\Psi^{(m)}_\Phi\bigl(M_\Phi(a, b)\bigr)}{\Phi(a)^m} - \sum_{j=0}^{m-1} \frac{\Psi^{(m-j)}_\Phi(e_\Phi)}{\Phi(a)^{m-j}}\,\frac{b^j}{j!}, \tag{I.11}$$
   *with exact removable L'Hôpital limit $e_\Phi\frac{b^m}{m!}$ at $a = e_\Phi$. Moreover, if the potential tower itself is anchored at the neutral element ($y_0 = e_\Phi$), **every boundary term vanishes identically**:*
   $$\boxed{\;I_0^m\bigl[M_\Phi(a, \cdot)\bigr](b) = \frac{\Psi^{(m)}_{\Phi,\,e_\Phi}\bigl(M_\Phi(a, b)\bigr)}{\Phi(a)^m} \qquad (\text{zero boundary terms!}).\;} \tag{I.12}$$
2. **Exact elementarity at rational $s = 1$ & 1D Lambert-$W$-free $m$-fold unit-square volume (`[PROVED]`):**
   *For Construction A ($s = 1$, $y_0 = 0$), **every** $m$-fold iterated $b$-antiderivative $I_0^m[M_q(a, \cdot)](b)$ is **explicitly elementary** — a rational function of $\Phi_q(a)$ and a degree-$(m+1)$ polynomial in $M_q(a, b)$ and $b$ with **zero Lambert $W$ integrals**. Integrating (I.11) at $b = 1$ ($M_q(a, 1) = a$) over $a \in (0, 1]$ reduces the $m$-fold iterated Strip-2 unit-square volume to a single **Lambert-$W$-free** 1D integral:*
   $$\boxed{\;V_M^{(m)}(1, q) := \int_0^1 I_0^m\bigl[M_q(a, \cdot)\bigr](1)\,da = \int_0^1 \left[\frac{\Psi^{(m)}_{1,q}(a)}{\Phi_q(a)^m} - \sum_{j=0}^{m-1}\frac{\Psi^{(m-j)}_{1,q}(e_q)}{\Phi_q(a)^{m-j}\,j!}\right] da,\;} \tag{I.13}$$
   *connecting the exact elementary endpoints*
   $$V_M^{(m)}(1, 0^+) = \frac{1}{2(m + 1)!}, \qquad V_M^{(m)}(1, 1^-) = \frac{1}{(m - 1)!}\left(2^{m-1}\ln 2 - \sum_{k=1}^{m-1} \frac{2^{m-1-k}}{k}\right) \qquad (m \ge 1). \tag{I.14}$$
3. **Exact $m$-fold $\Phi'$-weighted Strip-1 antiderivative & $2^m$-corner hypercube law (`[PROVED]`):**
   *Define the $\Phi'$-weighted integral operator $(I_{\Phi, b_0} f)(b) := \int_{b_0}^b f(t)\,\Phi'(t)\,dt$, so $I_{\Phi, b_0}^m[f](b) = \frac{1}{(m-1)!}\int_{b_0}^b (\Phi(b) - \Phi(t))^{m-1} f(t)\Phi'(t)\,dt$. Then for Strip 1 $A_\Phi(a, b) = \Phi^{-1}(\Phi(a) + \Phi(b))$:*
   $$\boxed{\;I_{\Phi, b_0}^m\bigl[A_\Phi(a, \cdot)\bigr](b) = \Psi^{(m)}_\Phi\bigl(A_\Phi(a, b)\bigr) - \sum_{j=0}^{m-1} \Psi^{(m-j)}_\Phi\bigl(A_\Phi(a, b_0)\bigr)\,\frac{\bigl(\Phi(b) - \Phi(b_0)\bigr)^j}{j!}.\;} \tag{I.15}$$
   *More generally, for the $m$-ary Strip-1 sum $A_\Phi(a_1, \dots, a_m) := \Phi^{-1}(\sum_{i=1}^m \Phi(a_i))$ on any admissible hyperrectangle $\prod_{i=1}^m [a_i^{(0)}, a_i^{(1)}]$:*
   $$\boxed{\;\int_{a_1^{(0)}}^{a_1^{(1)}}\!\!\cdots\int_{a_m^{(0)}}^{a_m^{(1)}} A_\Phi(a_1, \dots, a_m)\,d\Phi(a_1)\cdots d\Phi(a_m) = \sum_{\varepsilon \in \{0, 1\}^m} (-1)^{m - |\varepsilon|}\,\Psi^{(m)}_\Phi\!\Bigl(A_\Phi\bigl(a_1^{(\varepsilon_1)}, \dots, a_m^{(\varepsilon_m)}\bigr)\Bigr),\;} \tag{I.16}$$
   *generalizing the $m = 2$ four-corner $\Omega$-Potential Theorem (`sqr_geometry_integration.md` Thm. V.1, `suqab_geometry.md` Thm. III.3) to all dimensions $m \ge 1$.*

*Proof.*
(1) Put $G_m(b) := \Phi(a)^{-m}\widetilde{\Psi}^{(m)}(b\,\Phi(a)) = \Phi(a)^{-m}\Psi^{(m)}_\Phi(M_\Phi(a, b))$. By Lemma I.0(1), for every $0 \le j \le m$:
$$\frac{\partial^j}{\partial b^j} G_m(b) = \Phi(a)^{j - m}\,(\widetilde{\Psi}^{(m)})^{(j)}\bigl(b\,\Phi(a)\bigr) = \frac{\Psi^{(m-j)}_\Phi\bigl(M_\Phi(a, b)\bigr)}{\Phi(a)^{m-j}}.$$
Thus $\partial_b^m G_m(b) = \Psi^{(0)}_\Phi(M_\Phi(a, b)) = M_\Phi(a, b)$. Subtracting the $(m-1)$-th Taylor polynomial of $G_m$ at $b_0$ preserves the $m$-th derivative while making the function and its first $m-1$ derivatives vanish at $b = b_0$, which uniquely characterizes $I_{b_0}^m[M_\Phi(a, \cdot)](b)$ and proves (I.10). Setting $b_0 = 0$ gives (I.11); anchoring $\Psi^{(m)}$ at $y_0 = e_\Phi$ makes $\Psi^{(m-j)}_{\Phi, e_\Phi}(e_\Phi) = 0$ for every $0 \le j \le m - 1$, yielding (I.12) (consistent with (I.3)).

(2) Integrating (I.11) at $b = 1$ over $a \in (0, 1]$ (justified by boundedness $0 < M_q \le 1$ on $(0, 1]^2$) yields (I.13). At $q = 0$, $M_0(a, b) = ab$ gives $\frac{1}{(m-1)!}\int_0^1\int_0^1 (1-b)^{m-1} ab\,db\,da = \frac{1}{2(m+1)!}$. At $q = 1$, $M_1(a, b) = a^b$ gives $V_M^{(m)}(1, 1) = \frac{1}{(m-1)!}\int_0^1 \frac{(1-b)^{m-1}}{b+1}\,db = \frac{J_m}{(m-1)!}$, where $J_1 = \ln 2$ and $J_m = \int_0^1 \frac{(2 - (b+1))(1-b)^{m-2}}{b+1}\,db = 2 J_{m-1} - \frac{1}{m-1}$; unrolling yields (I.14).

(3) Setting $v = \Phi(b)$, $v_0 = \Phi(b_0)$, and $H_m(v) := \widetilde{\Psi}^{(m)}(\Phi(a) + v)$, Lemma I.0(1) gives $\partial_v^j H_m(v) = \Psi^{(m-j)}_\Phi(A_\Phi(a, b))$, proving (I.15) identically to (1). For (I.16), $\partial_{v_1}\cdots\partial_{v_m}\widetilde{\Psi}^{(m)}(v_1 + \cdots + v_m) = (\widetilde{\Psi}^{(m)})^{(m)}(v_1+\cdots+v_m) = \Phi^{-1}(v_1+\cdots+v_m) = A_\Phi(a_1,\dots,a_m)$; applying the Fundamental Theorem of Calculus iteratively in $v_1, \dots, v_m$ yields the alternating $2^m$-corner sum (I.16). $\blacksquare$

**Numerical Verification (`[NUMERICAL]` in `scratch/verify_iterative_calculus_6d.py`, Group 1):**
- Exact $m$-fold $b$-antiderivative (I.11) matches 36-point Gauss–Legendre Cauchy quadrature to **$4.93 \times 10^{-32}$–$3.36 \times 10^{-30}$** across $m = 1, 2, 3, 4$ at $(q = 0.4, a = 1.7, b = 1.3)$ and $(q = 0.6, a = 0.5, b = 1.0)$.
- Strip-1 weighted identity (I.15) passes for $m = 1, 2, 3$ to **$9.86 \times 10^{-32}$–$3.94 \times 10^{-31}$**; 3D $2^3$-corner hypercube formula (I.16) passes to **$6.85 \times 10^{-19}$**.
- Exact 1D Lambert-$W$-free $m$-fold Strip-2 unit-square volumes $V_M^{(m)}(1, q)$ ($q = 0.5$ matches 2D quadrature to $1.9 \times 10^{-14}$–$1.5 \times 10^{-13}$; $q = 1$ exact closed form (I.14) matches to $\le 1.97 \times 10^{-31}$):

| Order $m$ | $V_M^{(m)}(1, 0^+) = \frac{1}{2(m+1)!}$ | $V_M^{(m)}(1, \frac{1}{2})$ (20 digits, 1D formula (I.13)) | $V_M^{(m)}(1, 1^-)$ (exact (I.14)) |
|---|---|---|---|
| $m = 1$ | $\frac{1}{4} = 0.25$ | $0.51714275447759999394$ | $\ln 2 \approx 0.6931471805599453$ |
| $m = 2$ | $\frac{1}{12} \approx 0.0833333$ | $0.26389267356636053974$ | $2\ln 2 - 1 \approx 0.3862943611198906$ |
| $m = 3$ | $\frac{1}{48} \approx 0.0208333$ | $0.08912497909542158549$ | $2\ln 2 - \frac{5}{4} \approx 0.1362943611198906$ |
| $m = 4$ | $\frac{1}{240} \approx 0.0041667$ | $0.02248476208524376236$ | $\frac{4}{3}\ln 2 - \frac{8}{9} \approx 0.0353073518577049$ |

---

### I.3 Elliptic Higher Potential Tower $\Psi^{(m),\mathrm{ell}}_{s,q;\tau}$, Symmetric-Box Conservation & Iterated Elliptic Sophomore's Dream

Lifting (I.1)–(I.12) onto the elliptic $(s, u, q)$ surface yields exact all-order Strip-2 antiderivatives with a sharp **parity & conservation structure** in center-gauge and a **new asymptotic $m$-decay law** for the Iterated Elliptic Sophomore's Dream:

**Theorem I.3 (Elliptic higher potential tower, $s = 1$ irreducible transcendents, all-order box conservation, & Iterated Elliptic Sophomore's Dream; `[PROVED]`, `[NUMERICAL]` to 29–32 digits).**
*Let $\Lambda$ be a smooth real lattice with $e_1 > 0$, $(s, q) \in \mathbb{R} \times [0, 1]$, and $\Psi^{(m),\mathrm{ell}}_{s,q;\tau;\,u_0}(u)$ the elliptic potential tower (I.1) with Cauchy form (I.2).*
1. **Exact $m$-fold elliptic Strip-2 antiderivative (`[PROVED]`):** *In ANY gauge $\Phi_C$, Theorem I.2(1) gives (I.10)–(I.11) verbatim for $M^{\mathrm{ell}}_{s,q;\tau}(a, b)$. In **center-gauge** ($C = 0$, $e_0 = \omega_1$), anchoring at $u_0 = \omega_1$ eliminates all boundary terms:*
   $$I_0^m\bigl[M^{\mathrm{ctr}}_{s,q;\,\tau}(a, \cdot)\bigr](b) = \frac{\Psi^{(m),\mathrm{ell,ctr}}_{s,q;\,\tau}\bigl(M^{\mathrm{ctr}}_{s,q;\,\tau}(a, b)\bigr)}{\Phi^{\mathrm{ctr}}_{s,q;\,\tau}(a)^m} = \omega_1\,\frac{b^m}{m!} + \frac{\widehat{\Psi}^{(m),\mathrm{ctr}}_{s,q;\,\tau}\bigl(M^{\mathrm{ctr}}_{s,q;\,\tau}(a, b)\bigr)}{\Phi^{\mathrm{ctr}}_{s,q;\,\tau}(a)^m}, \tag{I.17}$$
   *where $\widehat{\Psi}^{(0),\mathrm{ctr}}(u) := u - \omega_1$, $\widehat{\Psi}^{(m),\mathrm{ctr}}(u) := \int_{\omega_1}^u \widehat{\Psi}^{(m-1),\mathrm{ctr}}(t)\Phi'(t)\,dt$ obeys the alternating reflection parity $\widehat{\Psi}^{(m),\mathrm{ctr}}(2\omega_1 - u) = (-1)^{m+1}\widehat{\Psi}^{(m),\mathrm{ctr}}(u)$.*
2. **Universal all-order symmetric-box conservation (`[PROVED]`):** *Because $\widehat{\Psi}^{(m),\mathrm{ctr}}(M^{\mathrm{ctr}}(a, b))/\Phi^{\mathrm{ctr}}(a)^m$ is **strictly odd** in $a - \omega_1$ for every $m \ge 1$, every symmetric strip $[\omega_1 - \delta, \omega_1 + \delta] \subset I$ obeys the $(s, q, \tau)$-invariant conservation law*
   $$\boxed{\;\int_{\omega_1 - \delta}^{\omega_1 + \delta} I_0^m\bigl[M^{\mathrm{ctr}}_{s,q;\,\tau}(a, \cdot)\bigr](b)\,da = 2\delta\,\omega_1\,\frac{b^m}{m!} \qquad (\forall m \ge 1,\; \forall (s, q, \tau)).\;} \tag{I.18}$$
3. **Explicit $s = 1$ decompositions for $m = 1, 2$ and exact Clausen/$\operatorname{Li}_2$ $q_\tau$-series for $\int\ln\sigma$ (`[PROVED]`):**
   *With unanchored first potential $\Psi^{(1),\mathrm{ell}}_{1,q;\tau}(u) = \frac{1-q}{2}u^2 - q\bigl(u\zeta(u;\tau) - \ln\sigma(u;\tau)\bigr)$ and $C_1 := \Psi^{(1),\mathrm{ell}}_{1,q;\tau}(\omega_1)$, the $\omega_1$-anchored second potential isolates **exactly two irreducible elliptic transcendents** $S_1(u) := \int_{\omega_1}^u \ln\sigma(t;\tau)\,dt$ and $Z_2(u) := \int_{\omega_1}^u \zeta(t;\tau)^2\,dt$ (the cross term $u\ln\sigma$ cancels identically!):*
   $$\Psi^{(2),\mathrm{ell}}_{1,q;\,\tau;\,\omega_1}(u) = \left[\frac{(1-q)^2}{6}t^3 - \frac{q(1-q)}{2}t^2\zeta(t) + q^2\left(\frac{1}{2}t\zeta(t)^2 - \zeta(t)\ln\sigma(t)\right)\right]_{\omega_1}^u + q(1-q)\,S_1(u) + \frac{q^2}{2}\,Z_2(u) - C_1\,\Phi^{\mathrm{ctr}}_{1,q;\,\tau}(u). \tag{I.19}$$
   *Moreover, $S_1(u)$ admits the exact exponentially convergent $q_\tau$-series (on $u \in I$, with Clausen function $\operatorname{Cl}_2(\theta) := \operatorname{Im}\operatorname{Li}_2(e^{i\theta})$):*
   $$S_1(u) = \left[t\ln\frac{2\omega_1}{\pi} + \frac{\eta_1}{6\omega_1}t^3 - \frac{\ln 2}{2}t^2 - \frac{\omega_1}{\pi}\operatorname{Cl}_2\!\left(\frac{\pi t}{\omega_1}\right) - 2t\sum_{n=1}^\infty \ln(1 - q_\tau^n) - \frac{2\omega_1}{\pi}\sum_{n=1}^\infty \operatorname{Im}\operatorname{Li}_2\!\left(q_\tau^n e^{i\pi t/\omega_1}\right)\right]_{\omega_1}^u. \tag{I.20}$$
4. **Iterated Elliptic Sophomore's Dream & exact $m$-decay dichotomy (`[PROVED]` + `[NUMERICAL]`):**
   *Define $I^{m,\mathrm{ell,ctr}}(s, q; \tau) := \frac{1}{(m-1)!}\int_0^{\omega_1} (1 - x/\omega_1)^{m-1} M^{\mathrm{ctr}}_{s,q;\tau}(x, x/\omega_1)\,\frac{dx}{\omega_1}$ (anchored at $x = 0$, evaluated at $1$). Then:*
   - *At $q = 0$:* $I^{m,\mathrm{ell,ctr}}(s, 0; \tau) = \omega_1\,\frac{m^2 + 2m + 2}{(m + 2)!}$ for all $m \ge 1$.
   - *Sharp asymptotic $m$-decay as $m \to \infty$ (contrasting rational $m!\,I^m[x^x](1) \to \lim_{x\to 0^+} x^x = 1$):*
     $$\boxed{\;\lim_{m \to \infty} m!\,I^{m,\mathrm{ell,ctr}}(s, q; \tau) = \lim_{x \to 0^+} M^{\mathrm{ctr}}_{s,q;\,\tau}\!\left(x, \frac{x}{\omega_1}\right) = \begin{cases} (\Phi^{\mathrm{ctr}}_{s,q;\,\tau})^{-1}\!\left(-\dfrac{q^{1/s}}{\omega_1}\right) \in (0, \omega_1), & s > 0 \text{ (or } q = 1\text{)}, \\[8pt] \omega_1, & s \le 0,\; q \in [0, 1). \end{cases}\;} \tag{I.21}$$
   *Thus, unlike rational $x^x$ (where $x\ln x \to 0$ drives $m!\,I^m[x^x](1) \to 1$), on the elliptic curve in the non-compact $s > 0$ phase the $x^{-1}$ pole of $\Phi^{\mathrm{ctr}}$ cancels the linear factor $x$ in $x\,\Phi^{\mathrm{ctr}}(x) \to -q^{1/s}$, suppressing the asymptotic $m$-decay strictly below $\omega_1$!*

*Proof.*
(1)–(2) By induction on $m \ge 0$, $\Psi^{(m),\mathrm{ell,ctr}}(u) = \widehat{\Psi}^{(m),\mathrm{ctr}}(u) + \omega_1\frac{\Phi^{\mathrm{ctr}}(u)^m}{m!}$ since $\Psi^{(0)}(u) = (u - \omega_1) + \omega_1$ and $\int_{\omega_1}^u \frac{\Phi^{\mathrm{ctr}}(t)^{m-1}}{(m-1)!}\Phi'(t)\,dt = \frac{\Phi^{\mathrm{ctr}}(u)^m}{m!}$. Since $\Phi'$ is even about $\omega_1$ and $u - \omega_1$ is odd, induction gives $\widehat{\Psi}^{(m),\mathrm{ctr}}(2\omega_1 - u) = (-1)^{m+1}\widehat{\Psi}^{(m),\mathrm{ctr}}(u)$. Because $M^{\mathrm{ctr}}(2\omega_1 - a, b) = 2\omega_1 - M^{\mathrm{ctr}}(a, b)$ and $\Phi^{\mathrm{ctr}}(2\omega_1 - a) = -\Phi^{\mathrm{ctr}}(a)$, the ratio $\widehat{\Psi}^{(m),\mathrm{ctr}}(M^{\mathrm{ctr}}(a, b))/\Phi^{\mathrm{ctr}}(a)^m$ transforms by $(-1)^{m+1}/(-1)^m = -1$, so its integral over $[\omega_1 - \delta, \omega_1 + \delta]$ vanishes identically, proving (I.18).
(3) Equation (I.19) follows from `suqab_geometry.md` eq. (3.18) and the anchor-shift identity (I.3). Taking the logarithm of the Weierstrass $\sigma$ infinite product $\sigma(t) = \frac{2\omega_1}{\pi} e^{\eta_1 t^2/(2\omega_1)}\sin\frac{\pi t}{2\omega_1}\prod_{n=1}^\infty \frac{1 - 2q_\tau^n\cos(\pi t/\omega_1) + q_\tau^{2n}}{(1-q_\tau^n)^2}$ and integrating term-by-term using $\int \ln\sin\theta\,d\theta = -\theta\ln 2 - \frac{1}{2}\operatorname{Cl}_2(2\theta)$ and $\frac{d}{dt}\operatorname{Im}\operatorname{Li}_2(q_\tau^n e^{i\pi t/\omega_1}) = -\frac{\pi}{2\omega_1}\ln(1 - 2q_\tau^n\cos(\pi t/\omega_1) + q_\tau^{2n})$ yields (I.20).
(4) Since $m\int_0^1 (1-v)^{m-1} f(v)\,dv \to f(0^+)$ as $m \to \infty$ for every bounded continuous $f$ on $(0, 1]$ with a finite right limit $f(0^+)$, computing $\lim_{x \to 0^+} \frac{x}{\omega_1}\Phi^{\mathrm{ctr}}_{s,q;\tau}(x)$ from the origin asymptotics of `elliptic_suq_surface.md` Thm. 2.2 gives $-q^{1/s}/\omega_1$ for $s > 0$ (and $-1/\omega_1$ for $q = 1$), whereas for $s < 0$ ($\Phi^{\mathrm{ctr}}(0^+) = -L > -\infty$) and $s = 0, q \in [0, 1)$ ($x\Phi^{\mathrm{ctr}}(x) = O(x^{\min(1, 2-2q)}|\ln x|) \to 0$) the limit is $0 = \Phi^{\mathrm{ctr}}(\omega_1)$, proving (I.21). $\blacksquare$

**Numerical Verification (`[NUMERICAL]` in `scratch/verify_iterative_calculus_6d.py`, Group 2, on $\tau = 1.4i, \omega_1 = 1$, $e_1 \approx 1.6509$):**
- $S_1(u)$ series (I.20), $\Psi^{(1),\mathrm{ell}}_{1,q}$, and $\Psi^{(2),\mathrm{ell}}_{1,q}$ decomposition (I.19) match quadrature to **$1.60 \times 10^{-31}$–$3.58 \times 10^{-31}$**.
- Elliptic $m$-fold Strip-2 antiderivative (I.17) passes in center-gauge (zero boundary terms) to **$1.23 \times 10^{-32}$–$1.97 \times 10^{-31}$** ($m = 1, 2, 3$) and in origin-gauge (with boundary terms) to **$2.96 \times 10^{-31}$–$1.36 \times 10^{-30}$** ($m = 1, 2, 3$).
- Symmetric-box conservation (I.18) holds for $m = 1, 2, 3$ to **$4.93 \times 10^{-32}$–$2.96 \times 10^{-31}$**.
- **Iterated Elliptic Sophomore's Dream vs. Rational $I^m[x^x](1)$** ($\tau = 1.4i, \omega_1 = 1$):

| Order $m$ | Rational $I^m[x^x](1)$ ($m!\cdot I^m$) | Elliptic $I^{m,\mathrm{ell,ctr}}(1, 0.5; 1.4i)$ ($m!\cdot I^m$) | Elliptic $I^{m,\mathrm{ell,ctr}}(1, 1; 1.4i)$ ($m!\cdot I^m$) |
|---|---|---|---|
| $m = 1$ | $0.7834305107121344$ ($0.78343$) | $0.7463503986318781$ ($0.74635$) | $0.7143373089988037$ ($0.71434$) |
| $m = 2$ | $0.3803960662906176$ ($0.76079$) | $0.3468774012963035$ ($0.69375$) | $0.3216517734420255$ ($0.64330$) |
| $m = 3$ | $0.1277396170344046$ ($0.76644$) | $0.1125746119497844$ ($0.67545$) | $0.1021902320099886$ ($0.61314$) |
| **$m \to \infty$ limit of $m!\,I^m$** | **$1.00000000000000$** | **$0.65749330067706$** | **$0.54248533024164$** |

---

## Part II — Iterated $V_{s,q}^{\mathrm{ell}}$-Derivatives & Bell/Faà-di-Bruno Calculus on Strips 1 & 2

Let $V_{s,q;\tau}^{\mathrm{ell}} := \frac{1}{\Phi'_{s,q;\tau}(u)}\frac{d}{du}$ be the elliptic translation Killing vector field (`elliptic_suq_surface.md` §5, `suqab_geometry.md` Thm. IV.1), so $(V_{s,q;\tau}^{\mathrm{ell}})^m(u) = (\Phi_{s,q;\tau}^{-1})^{(m)}(\Phi_{s,q;\tau}(u))$. Define the **Bell-polynomial coefficient functions**
$$Q_m(u; s, q, \tau) := \Phi'_{s,q;\,\tau}(u)^{2m - 1}\,\bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^m(u) \qquad (m \ge 1). \tag{II.1}$$

**Theorem II.1 (Exact all-order partial derivatives on $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$, Bell inversion structure of $Q_m$, & exact singularity orders; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to 21–31 digits).**
1. **Exact Strip-2 and Strip-1 partial derivatives (`[PROVED]`):** *On $\mathcal{H}^{(2)}$ ($y = M_{s,q;\tau}^{\mathrm{ell}}(a, b)$) and $\mathcal{H}^{(1)}$ ($y = A_{s,q;\tau}^{\mathrm{ell}}(a, b)$), for all integers $m, m_1, m_2 \ge 0$:*
   $$\boxed{\;\partial_b^m M_{s,q;\,\tau}^{\mathrm{ell}}(a, b) = \Phi_{s,q;\,\tau}(a)^m\,\bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^m(y), \qquad \partial_a^m M_{s,q;\,\tau}^{\mathrm{ell}}(a, b) = \sum_{k=1}^m b^k\,\bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^k(y)\,B_{m,k}\!\bigl(\Phi'(a), \dots, \Phi^{(m-k+1)}(a)\bigr),\;} \tag{II.2}$$
   $$\boxed{\;\partial_a^{m_1}\partial_b^{m_2} A_{s,q;\,\tau}^{\mathrm{ell}}(a, b) = \sum_{k_1=0}^{m_1}\sum_{k_2=0}^{m_2} \bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^{k_1+k_2}(y)\,B_{m_1, k_1}\!\bigl(\Phi'(a), \dots\bigr)\,B_{m_2, k_2}\!\bigl(\Phi'(b), \dots\bigr).\;} \tag{II.3}$$
2. **Exact linear differential recurrence & Bell inversion closed form of $Q_m$ (`[PROVED]` + `[PROVED (computer-assisted)]`):** *The polynomials $Q_m$ satisfy*
   $$Q_1 = 1, \qquad Q_{m+1} = \Phi'\,Q_m' - (2m - 1)\,\Phi''\,Q_m \qquad (m \ge 1), \tag{II.4}$$
   *with explicit Bell-polynomial closed form for every $m \ge 2$:*
   $$\boxed{\;Q_m = \sum_{k=1}^{m-1} (-1)^k\,(\Phi')^{m-1-k}\,B_{m+k-1,\,k}\!\bigl(0,\, \Phi'',\, \Phi''',\, \dots,\, \Phi^{(m)}\bigr).\;} \tag{II.5}$$
   *Explicitly for $m = 1, 2, 3, 4$:*
   $$\begin{aligned}
   Q_1 &= 1, \qquad Q_2 = -\Phi'', \qquad Q_3 = 3(\Phi'')^2 - \Phi'\Phi''', \\
   Q_4 &= -15(\Phi'')^3 + 10\Phi'\Phi''\Phi''' - (\Phi')^2\Phi^{(4)}.
   \end{aligned} \tag{II.6}$$
3. **Explicit elliptic Weierstrass polynomials at $s = 1$ (`[PROVED (computer-assisted)]`):** *At $s = 1$ ($\Phi'_{1,q}(u) = (1-q) + q\wp(u)$), $Q_m(u; 1, q, \tau)$ is a single-valued meromorphic elliptic function on $E_\tau$ of exact parity $(-1)^{m-1}$ with its sole pole at $u = 0 \pmod{\Lambda}$ of exact order $3(m - 1)$:*
   $$\begin{aligned}
   Q_1 &= 1, \qquad Q_2 = -q\,\wp', \\
   Q_3 &= q^2\left(6\wp^3 - \frac{5}{2}g_2\wp - 3g_3\right) - q(1-q)\left(6\wp^2 - \frac{g_2}{2}\right), \\
   Q_4 &= q\,\wp'\Bigl[q^2\bigl(-12\wp^3 + 10g_2\wp + 15g_3\bigr) + q(1-q)\bigl(36\wp^2 - 5g_2\bigr) - 12(1-q)^2\wp\Bigr].
   \end{aligned} \tag{II.7}$$
4. **Exact singularity orders of $Q_m$ and $(V^{\mathrm{ell}})^m$ at $u \to 0^+$ and at critical points $\wp(u_*)^s = -c_q^{-1}$ (`[PROVED]`):**
   - **Lattice pole $u \to 0^+$ ($q \in (0, 1]$):**
     - *Non-compact $s > 0$:*
       $$\boxed{\;Q_m(u; s, q, \tau) \sim m!\,q^{(m-1)/s}\,u^{-3(m-1)}, \qquad \bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^m(u) \sim m!\,q^{-m/s}\,u^{m+1}.\;} \tag{II.8}$$
     - *Log-boundary $s = 0$:* $Q_m(u; 0, q, \tau) \sim \left[\prod_{j=1}^{m-1}(1 + j(2q-1))\right] u^{-(m-1)(2q+1)}$ and $(V_{0,q}^{\mathrm{ell}})^m(u) \sim \left[\prod_{j=1}^{m-1}(1 + j(2q-1))\right] u^{m(2q-1)+1}$.
     - *Compact $s < 0$, $q \in (0, 1)$:* $\Phi'(0^+) = (1-q)^{1/s} > 0$ is finite; $Q_m$ is $C^\infty$ at $0$ when $s \in \mathbb{Z}_{<0}$, while for non-integer $s < 0$ with $m > 2|s| + 1$, $Q_m(u) = O(u^{2|s| - m + 1})$.
   - **Generic complex critical points $\wp(u_*)^s = -\frac{1-q}{q}$ ($\wp'(u_*) \neq 0$, $s \neq 0$):** *Putting $\alpha_* := s q\,\wp(u_*)^{s-1}\wp'(u_*) \neq 0$, as $u \to u_*$:*
     $$\boxed{\;Q_m(u; s, q, \tau) \sim \left[\prod_{j=1}^{m-1}\left(1 - j\frac{s + 1}{s}\right)\right] \alpha_*^{(m-1)/s}\,(u - u_*)^{(m-1)(1-s)/s},\;} \tag{II.9}$$
     *and $(V_{s,q;\tau}^{\mathrm{ell}})^m(u) = O\bigl((u - u_*)^{1 - m(1 + 1/s)}\bigr)$. In particular, at $s = 1$ the exponent $(m-1)(1-s)/s$ vanishes identically and $Q_m(u_*)$ approaches the **exact finite nonzero limit** $(-1)^{m-1}(2m - 3)!!\,\alpha_*^{m-1}$, while at $s = -1$ the product is $+1$ and $Q_m(u) \sim \alpha_*^{1-m}(u - u_*)^{-2(m-1)}$.*

*Proof.*
(1) Writing $y = \Phi^{-1}(w)$, $\partial_b^m \Phi^{-1}(b\Phi(a)) = \Phi(a)^m (\Phi^{-1})^{(m)}(b\Phi(a)) = \Phi(a)^m (V^{\mathrm{ell}})^m(y)$; applying Faà di Bruno to $a \mapsto \Phi^{-1}(b\Phi(a))$ gives the second identity of (II.2). For Strip 1, applying Faà di Bruno in $a$ and then in $b$ to $\Phi^{-1}(\Phi(a)+\Phi(b))$ yields the decoupled double sum (II.3).
(2) Differentiating $(V^{\mathrm{ell}})^m = Q_m (\Phi')^{-(2m-1)}$ via $V^{\mathrm{ell}} = (\Phi')^{-1}\partial_u$ gives (II.4). Formula (II.5) is Lagrange–Comtet's Bell inversion formula for $(\Phi^{-1})^{(m)} \circ \Phi = Q_m/(\Phi')^{2m-1}$, verified symbolically against (II.4) in `SymPy` up to $m = 5$ in `scratch/verify_iterative_calculus_6d.py` (Group 3).
(3) Substituting $\Phi'_{1,q} = (1-q) + q\wp$, $\Phi^{(k)}_{1,q} = q\wp^{(k-1)}$ ($k \ge 2$) and reducing via the Weierstrass ODEs $(\wp')^2 = 4\wp^3 - g_2\wp - g_3$, $\wp'' = 6\wp^2 - \frac{g_2}{2}$, $\wp''' = 12\wp\wp'$ in `SymPy` yields (II.7).
(4) Near $u \to 0^+$ for $s > 0$, $\Phi'(u) \sim c u^{-2}$ ($c = q^{1/s}$), so $\Phi(u) \sim -c/u$ and $\Phi^{-1}(w) \sim -c/w$, whose $m$-th derivative is $m!\,c(-w)^{-(m+1)} \sim m!\,c^{-m} u^{m+1}$; multiplying by $(\Phi')^{2m-1} \sim c^{2m-1} u^{-4m+2}$ gives (II.8). The $s = 0$ and $s < 0$ asymptotics follow identically from $\Phi'(u) \sim u^{-2q}$ and $\Phi'(u) = (1-q)^{1/s}(1 + \frac{q}{1-q}u^{2|s|} + \cdots)^{1/s}$. Near a generic critical point $u_*$ ($Z(u) = \alpha_*(u - u_*) + O((u - u_*)^2)$), $\Phi'(u) \sim A\varepsilon^{1/s}$ ($A = \alpha_*^{1/s}$, $\varepsilon = u - u_*$); substituting $Q_m \sim c_m A^{m-1}\varepsilon^{(m-1)(1/s - 1)}$ into the recurrence (II.4) gives $c_{m+1} = c_m[(m-1)(1/s - 1) - (2m-1)/s] = c_m[1 - m(1 + 1/s)]$, proving (II.9) by induction on $m \ge 1$ (valid for all $s \neq 0$, including $s = -1$!). $\blacksquare$

**Numerical Verification (`[NUMERICAL]` in `scratch/verify_iterative_calculus_6d.py`, Group 3):**
- $\partial_b^m M^{\mathrm{ell}}_{1,q}$ matches 32-point complex Cauchy derivatives for $m = 1, 2, 3, 4$ to **$5.92 \times 10^{-31}$–$1.03 \times 10^{-24}$**; Strip-1 Bell-product mixed partials $\partial_a^2, \partial_a\partial_b, \partial_a^2\partial_b, \partial_a^2\partial_b^2$ match 2D Cauchy integrals to **$5.94 \times 10^{-23}$–$1.13 \times 10^{-21}$**.
- $Q_m(u \to 0^+)$ matches (II.8) at $u = 10^{-4}$ to relative error $\le 4.5 \times 10^{-8}$ ($m = 1..4$); critical-point limit (II.9) at $s = 1$ ($\tau = i, q = 0.4, u_* = t_* + \omega_3$ with $\wp(u_*) = -1.5$) matches $(-1)^{m-1}(2m-3)!!\alpha_*^{m-1}$ at $\varepsilon = 10^{-6}$ to relative error $\le 8.6 \times 10^{-6}$ ($m = 2, 3, 4$).

---

## Part III — Iterated Calculus of Elliptic Tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$ & Whitney Cusp Derivative Blowup

Work on any attracting regime of the Strip-2 self-map $f_a(x) := M_{s,q;\tau}^{\mathrm{ell}}(a, x) = \Phi_C^{-1}(x\,\Phi_C(a))$ in the non-compact $\mathbb{R}$-phase (or the attracting compact-phase window of `suqrab_master_space.md` Thm. II.5). Let $L \in I$ be a hyperbolic attracting fixed point with multiplier $\lambda := f_a'(L) = \Phi_C(a)/\Phi'(L) \in (0, 1)$, immediate attracting basin $J \subseteq I$, and Koenigs linearizer $\kappa : J \to \kappa(J)$ (denoted $\psi$ in `suqrab_master_space.md` Thm. II.4) solving $\kappa(f_a(x)) = \lambda\,\kappa(x)$, $\kappa(L) = 0$, $\kappa'(L) = 1$. For any seed $x_0 \in J$, continuous-height elliptic tetration is $T(y) := T_{s,q;\tau}^{\mathrm{ell}}(a, y; x_0) = \kappa^{-1}(\lambda^y\,\kappa(x_0))$, satisfying $T(y + 1) = f_a(T(y))$ and $T(0) = x_0$.

### III.1 Elliptic Julia Vector Field, Bell Shift Recursion & Dual Branch Sign Law

**Theorem III.1 (Elliptic Julia-flow derivatives, exact elliptic Bell shift recursion, & dual branch sign law; `[PROVED]`, `[NUMERICAL]` to 31–33 digits).**
*Define the **elliptic Julia vector field** $J_{s,q;a}(x) := \frac{\kappa(x)}{\kappa'(x)}$ on $J$.*
1. **Elliptic Julia functional equation & product formula (`[PROVED]`):** *For every $x \in J$ and integer $n \ge 0$,*
   $$J_{s,q;a}\bigl(f_a(x)\bigr) = f_a'(x)\,J_{s,q;a}(x) = \frac{\Phi_C(a)}{\Phi'_{s,q;\,\tau}\bigl(f_a(x)\bigr)}\,J_{s,q;a}(x), \qquad T'(y + n) = T'(y)\,\Phi_C(a)^n \prod_{k=1}^n \frac{1}{\Phi'_{s,q;\,\tau}\bigl(T(y + k)\bigr)}. \tag{III.1}$$
2. **Autonomous Julia-flow higher derivatives (`[PROVED]`):** *For every integer $m \ge 1$ and every $y$ in the domain of $T$,*
   $$\boxed{\;T'(y) = (\ln\lambda)\,J_{s,q;a}\bigl(T(y)\bigr), \qquad T^{(m)}(y) = (\ln\lambda)^m\,\bigl(J_{s,q;a}\,\partial_x\bigr)^m(x)\Big|_{x = T(y)}.\;} \tag{III.2}$$
3. **Exact elliptic Bell-polynomial shift recursion (`[PROVED]`):** *For every integer $m \ge 1$,*
   $$\boxed{\;T^{(m)}(y + 1) = \sum_{k=1}^m \Phi_C(a)^k\,\bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^k\bigl(T(y + 1)\bigr)\,B_{m,k}\!\bigl(T'(y),\, T''(y),\, \dots,\, T^{(m-k+1)}(y)\bigr).\;} \tag{III.3}$$
   *In the rational $s = q = 1$ limit ($\Phi(u) = \ln u$, $(V)^k(u) \equiv u$), (III.3) collapses directly to Paper 6's exponential Bell shift recursion $T^{(m)}(y+1) = T(y+1)\,B_m((\ln a)T'(y), \dots, (\ln a)T^{(m)}(y))$ (`tetration_iterated_calculus.md` Thm. 1.3(1)). Explicitly for $m = 1, 2, 3, 4$ with $\alpha := \Phi_C(a)$ and $V_k := (V_{s,q;\tau}^{\mathrm{ell}})^k(T(y+1))$:*
   $$\begin{aligned}
   T'(y + 1) &= \alpha V_1\,T'(y), \\
   T''(y + 1) &= \alpha V_1\,T''(y) + \alpha^2 V_2\,(T'(y))^2, \\
   T'''(y + 1) &= \alpha V_1\,T'''(y) + 3\alpha^2 V_2\,T'(y)T''(y) + \alpha^3 V_3\,(T'(y))^3, \\
   T^{(4)}(y + 1) &= \alpha V_1\,T^{(4)}(y) + \alpha^2 V_2\bigl(4T'(y)T'''(y) + 3(T''(y))^2\bigr) + 6\alpha^3 V_3\,(T'(y))^2 T''(y) + \alpha^4 V_4\,(T'(y))^4.
   \end{aligned} \tag{III.4}$$
4. **Dual opposite-sign pattern across the bistable hysteresis window (`[PROVED]` + `[NUMERICAL]`):** *In the supercritical bistable regime $C > C_{\mathrm{cusp}}$ with $a \in (a_{\mathrm{low}}, a_{\mathrm{high}})$:*
   - *For $m = 1, 2$ globally on the entire height domain (`suqrab_master_space.md` Thm. II.4(3)), and for **every** $m \ge 1$ asymptotically as $y \to +\infty$ ($T^{(m)}(y) \sim (\ln\lambda)^m\,\kappa(x_0)\,\lambda^y$ with $\ln\lambda < 0$):*
     $$\operatorname{sgn}\bigl(T^{(m)}(y)\bigr) = \begin{cases} (-1)^{m-1} \; (+, -, +, -, \dots) & \text{on the lower concave branch } (x_0 \in (e_C, x_1(a)),\; x_1 < \omega_1), \\ (-1)^{m} \;\;\;\; (-, +, -, +, \dots) & \text{on the upper convex branch } (x_0 \in (x_3(a), 2\omega_1),\; x_3 > \omega_1). \end{cases} \tag{III.5}$$

*Proof.*
(1)–(2) Differentiating $\kappa(f_a(x)) = \lambda\kappa(x)$ gives $\kappa'(f_a(x)) f_a'(x) = \lambda\kappa'(x)$; dividing $\kappa(f_a(x)) = \lambda\kappa(x)$ by this gives $J_{s,q;a}(f_a(x)) = f_a'(x) J_{s,q;a}(x)$, and $f_a'(x) = \Phi_C(a)/\Phi'(f_a(x))$ gives (III.1). Differentiating $\kappa(T(y)) = \lambda^y \kappa(x_0)$ yields $T'(y) = (\ln\lambda)\kappa(T(y))/\kappa'(T(y)) = (\ln\lambda) J_{s,q;a}(T(y))$; induction on $m$ via the chain rule yields (III.2).
(3) Apply Faà di Bruno's formula to $T(y+1) = f_a(T(y))$ and substitute $f_a^{(k)}(T(y)) = \Phi_C(a)^k (V_{s,q;\tau}^{\mathrm{ell}})^k(f_a(T(y)))$ from Theorem II.1(1) (eq. (II.2)).
(4) On the lower branch $x_0 < x_1$, $\kappa(x_0) < 0$, whereas on the upper branch $x_0 > x_3$, $\kappa(x_0) > 0$. Since $\varphi(u) = \kappa^{-1}(u) = L + u + O(u^2)$, differentiating $T(y) = \varphi(\kappa(x_0)\lambda^y)$ $m$ times gives $T^{(m)}(y) = (\ln\lambda)^m \kappa(x_0) \lambda^y (1 + O(\lambda^y))$, yielding the exact opposite signs (III.5) for all $m \ge 1$ and large $y$ (and globally for $m = 1, 2$ by `suqrab_master_space.md` Thm. II.4(3)). $\blacksquare$

---

### III.2 Iterated Height Antiderivatives $I_{y_0}^m[T_{s,q;\tau}^{\mathrm{ell}}(a, \cdot)]$ & Exact Asymptotics

**Theorem III.2 (Exact Koenigs series for $I_{y_0}^m[T_{s,q;\tau}^{\mathrm{ell}}]$, fractional integrals, & large-height asymptotics; `[PROVED]`, `[NUMERICAL]` to 30–32 digits).**
*Let $\varphi(u) := \kappa^{-1}(u) = L + \sum_{k=1}^\infty c_k u^k$ ($c_1 = 1$, convergence radius $R > 0$) be the inverse Koenigs series around $L$ (determined recursively via $\Phi_C(\varphi(\lambda u)) = \Phi_C(a)\,\varphi(u)$), set $u_0 := \kappa(x_0)$, and fix $y_0$ such that $|u_0|\lambda^{y_0} < R$. Then for every $y \ge y_0$:*
1. **Exact $m$-fold iterated height antiderivative ($m \in \mathbb{Z}_{\ge 1}$):**
   $$\boxed{\;I_{y_0}^m\bigl[T(a, \cdot)\bigr](y) = \frac{L}{m!}(y - y_0)^m + \sum_{k=1}^\infty \frac{c_k\,u_0^k}{(k\ln\lambda)^m}\,\lambda^{ky} + P_{m-1}(y),\;} \tag{III.6}$$
   *where $P_{m-1}(y) := -\sum_{j=0}^{m-1} \frac{(y - y_0)^j}{j!}\left(\sum_{k=1}^\infty \frac{c_k u_0^k \lambda^{k y_0}}{(k\ln\lambda)^{m-j}}\right)$ is a degree-$(m-1)$ polynomial in $y$, yielding the sharp exponential large-height asymptotic*
   $$I_{y_0}^m\bigl[T(a, \cdot)\bigr](y) = \frac{L}{m!}(y - y_0)^m + P_{m-1}(y) + \frac{u_0}{(\ln\lambda)^m}\,\lambda^y + O(\lambda^{2y}) \qquad (y \to +\infty). \tag{III.7}$$
2. **Exact Riemann–Liouville ($\alpha > 0$) and Weyl excess ($\operatorname{Re}\alpha > 0$) fractional height integrals:**
   $$I_{y_0}^\alpha\bigl[T(a, \cdot)\bigr](y) = \frac{L(y - y_0)^\alpha}{\Gamma(\alpha + 1)} + (y - y_0)^\alpha \sum_{k=1}^\infty c_k u_0^k \lambda^{k y_0} E_{1, \alpha+1}\!\bigl(k(y - y_0)\ln\lambda\bigr), \tag{III.8}$$
   $$W_+^\alpha\bigl[T(a, \cdot) - L\bigr](y) := \frac{1}{\Gamma(\alpha)}\int_y^\infty (t - y)^{\alpha-1}\bigl(T(a, t) - L\bigr)\,dt = \sum_{k=1}^\infty \frac{c_k u_0^k}{(k|\ln\lambda|)^\alpha}\,\lambda^{ky}. \tag{III.9}$$

*Proof.* Identical to [`tetration_iterated_calculus.md`](./tetration_iterated_calculus.md) Theorem 1.4: absolute and uniform convergence of $T(y) = L + \sum_{k=1}^\infty c_k u_0^k \lambda^{ky}$ on $[y_0, Y]$ justifies Fubini–Tonelli term-by-term integration against $(y - t)^{\alpha-1}/\Gamma(\alpha)$ and $(t - y)^{\alpha-1}/\Gamma(\alpha)$, with $z^m E_{1, m+1}(z) = e^z - \sum_{j=0}^{m-1} z^j/j!$ specializing (III.8) to (III.6). $\blacksquare$

**Numerical Verification (`[NUMERICAL]` in `scratch/verify_iterative_calculus_6d.py`, Group 4, on $\tau = i, \omega_1 = 1, s = 1, q = 0.5, C = 1.5\,C_{\mathrm{cusp}}$):**
Bistable window $(a_{\mathrm{low}}, a_{\mathrm{high}}) = (0.89689845732,\, 1.24839036421)$; at midpoint $a_{\mathrm{bi}} = 1.07264441077$, the three fixed points are $x_1 = 0.380594692589 < x_2 = 0.869881722098 < x_3 = 1.6933543594$. Using 50-term inverse Koenigs series ($|c_{50} u_0^{50}| \le 3.75 \times 10^{-58}$):

| Bistable Branch | $T'(0.6)$ | $T''(0.6)$ | $T'''(0.6)$ | $T^{(4)}(0.6)$ | Max Bell-Shift Err ($m = 1..4$) | Max $I_0^m[T](1.5)$ Err ($m = 1..3$) |
|---|---|---|---|---|---|---|
| **Lower concave** ($x_0 < x_1$) | $+0.0120885002$ | $-0.0082813763$ | $+0.0061525243$ | $-0.0052046886$ | $1.16 \times 10^{-33}$ | $2.96 \times 10^{-31}$ |
| **Upper convex** ($x_0 > x_3$) | $-0.0165681407$ | $+0.0175750605$ | $-0.0195908231$ | $+0.0238050708$ | $6.16 \times 10^{-33}$ | $7.89 \times 10^{-31}$ |

*(The Abel equation holds to $0.0$–$3.94 \times 10^{-31}$, the Julia functional equation $J(f_a(x)) = f_a'(x) J(x)$ holds to $0.0$–$5.39 \times 10^{-33}$, and the exact opposite sign patterns $(+, -, +, -)$ vs. $(-, +, -, +)$ are verified cleanly!)*

---

### III.3 Exact Derivative Blowup Scaling at Saddle-Node Folds & the Whitney Cusp

Recall from [`suqrab_master_space.md`](./suqrab_master_space.md) Theorem II.1 that fixed points $L(a)$ of $f_a$ satisfy $Q_C(L(a)) = \Phi_C(a)$ where $Q_C(x) = \Phi_C(x)/x$, $Q_C'(x) = -g_C(x)/x^2$, and $g_C'(x) = -x\Phi''(x)$.

**Theorem III.3 (Exact all-order derivative blowup exponents & leading constants at Saddle-Node Folds and the Whitney Cusp; `[PROVED]`, `[NUMERICAL]` to $10^{-5}$–$10^{-11}$ rel.).**
1. **Saddle-node fold blowup ($C > C_{\mathrm{cusp}}$, exponent $\frac{1}{2} - m$):** *Let $x_* \in \{x_*^-, x_*^+\}$ be either saddle-node fold with critical base $a_{\mathrm{fold}} = \Phi_C^{-1}(\Phi'(x_*)) \in \{a_{\mathrm{high}}, a_{\mathrm{low}}\}$, and let $\sigma := \operatorname{sgn}(a - a_{\mathrm{fold}}) \in \{-1, +1\}$ point into the bistable side ($\sigma = -1$ at $a_{\mathrm{high}}$, $\sigma = +1$ at $a_{\mathrm{low}}$). Then the two colliding fixed-point sheets $L_\pm(a)$ admit convergent Puiseux expansions in $\varepsilon^{1/2} := |a - a_{\mathrm{fold}}|^{1/2}$ with exact leading constant*
   $$K_{\mathrm{fold}} := \sqrt{\frac{2\,x_*\,\Phi'(a_{\mathrm{fold}})}{|\Phi''(x_*)|}} > 0, \qquad L_\pm(a) = x_* \pm K_{\mathrm{fold}}\,\varepsilon^{1/2} + d_2\,\varepsilon + O(\varepsilon^{3/2}), \tag{III.10}$$
   *and for **every** integer $m \ge 1$:*
   $$\boxed{\;\partial_a^m L_\pm(a) = \pm\,\sigma^m\,K_{\mathrm{fold}}\,\frac{(-1)^{m-1}(2m - 3)!!}{2^m}\,|a - a_{\mathrm{fold}}|^{1/2 - m}\Bigl(1 + O\bigl(\varepsilon^{\delta_m}\bigr)\Bigr),\;} \tag{III.11}$$
   *where $(-1)!! := 1$, $\delta_1 = \frac{1}{2}$, and $\delta_m = 1$ for all $m \ge 2$ (because the linear term $d_2\varepsilon$ has zero $m$-th derivative for $m \ge 2$!). The multiplier approaches $1$ with exact square-root scaling $1 - \lambda_\pm(a) \sim \sqrt{\frac{2 x_* |\Phi''(x_*)|\Phi'(a_{\mathrm{fold}})}{\Phi'(x_*)^2}}\,|a - a_{\mathrm{fold}}|^{1/2}$.*
2. **Whitney cusp blowup ($C = C_{\mathrm{cusp}} = \omega_1\Phi'(\omega_1)$, exponent $\frac{1}{3} - m$):** *At the codimension-2 cusp base $a_{\mathrm{cusp}} = \Phi_{C_{\mathrm{cusp}}}^{-1}(\Phi'(\omega_1))$ ($a_{\mathrm{cusp}} = \omega_1$ when $\omega_1 = 1$), $Q'_{C_{\mathrm{cusp}}}(\omega_1) = Q''_{C_{\mathrm{cusp}}}(\omega_1) = 0$ while $Q'''_{C_{\mathrm{cusp}}}(\omega_1) = \Phi'''(\omega_1)/\omega_1 > 0$. The unique real fixed point $L(a)$ admits a two-sided convergent Puiseux expansion in $(a - a_{\mathrm{cusp}})^{1/3}$ with exact leading constant*
   $$K_{\mathrm{cusp}} := \left(\frac{6\,\omega_1\,\Phi'(a_{\mathrm{cusp}})}{\Phi'''(\omega_1)}\right)^{1/3} > 0, \qquad L(a) - \omega_1 = K_{\mathrm{cusp}}\,(a - a_{\mathrm{cusp}})^{1/3} + O\bigl(|a - a_{\mathrm{cusp}}|^{2/3}\bigr), \tag{III.12}$$
   *and for **every** integer $m \ge 1$:*
   $$\boxed{\;\partial_a^m L(a) = K_{\mathrm{cusp}}\,\left[\prod_{j=0}^{m-1}\left(\frac{1}{3} - j\right)\right]\,\operatorname{sgn}(a - a_{\mathrm{cusp}})^{m-1}\,|a - a_{\mathrm{cusp}}|^{1/3 - m}\Bigl(1 + O\bigl(|a - a_{\mathrm{cusp}}|^{1/3}\bigr)\Bigr).\;} \tag{III.13}$$
   *In particular, $L'(a) \sim \frac{1}{3} K_{\mathrm{cusp}} |a - a_{\mathrm{cusp}}|^{-2/3} > 0$ on both sides, $L''(a) \sim -\frac{2}{9} K_{\mathrm{cusp}}\operatorname{sgn}(a - a_{\mathrm{cusp}})|a - a_{\mathrm{cusp}}|^{-5/3}$ flips sign across the vertical cusp inflection, and the multiplier approaches $1$ with exact two-thirds scaling $1 - \lambda(a) \sim \frac{1}{2\Phi'(\omega_1)}\bigl(36\omega_1^2 \Phi'''(\omega_1)\Phi'(a_{\mathrm{cusp}})^2\bigr)^{1/3}|a - a_{\mathrm{cusp}}|^{2/3}$.*

*Proof.*
(1) At $x_* \in \{x_*^-, x_*^+\}$, $g_C(x_*) = 0$ gives $Q'_C(x_*) = 0$ and $Q''_C(x_*) = -g'_C(x_*)/x_*^2 = \Phi''(x_*)/x_* \neq 0$ (negative at $x_*^- < \omega_1$, positive at $x_*^+ > \omega_1$). Expanding the analytic implicit equation $Q_C(L) - Q_C(x_*) = \Phi_C(a) - \Phi_C(a_{\mathrm{fold}})$ gives
$$\frac{\Phi''(x_*)}{2 x_*}(L - x_*)^2\bigl(1 + O(L - x_*)\bigr) = \Phi'(a_{\mathrm{fold}})(a - a_{\mathrm{fold}})\bigl(1 + O(a - a_{\mathrm{fold}})\bigr).$$
Taking the real analytic square root on the bistable side ($\operatorname{sgn}(a - a_{\mathrm{fold}}) = \sigma = \operatorname{sgn}(\Phi''(x_*))$) gives $L_\pm(a) - x_* = \pm K_{\mathrm{fold}}\varepsilon^{1/2} + d_2\varepsilon + \cdots$ by the holomorphic inverse function theorem in $\varepsilon^{1/2}$. Differentiating termwise $m$ times with $\frac{d}{da} = \sigma\frac{d}{d\varepsilon}$ yields (III.11) (noting $\frac{d^m}{d\varepsilon^m}(d_2\varepsilon) = 0$ for $m \ge 2$, upgrading the relative remainder from $O(\varepsilon^{1/2})$ to $O(\varepsilon)$!).
(2) At $C = C_{\mathrm{cusp}}$ and $x = \omega_1$, $g(\omega_1) = 0$, $g'(\omega_1) = -\omega_1\Phi''(\omega_1) = 0$, and $g''(\omega_1) = -\omega_1\Phi'''(\omega_1) < 0$ (since $\Phi'''(\omega_1) = F'_{s,q}(e_1)\wp''(\omega_1) = \frac{1}{2}F'_{s,q}(e_1)(12e_1^2 - g_2) > 0$ on every smooth real curve). Hence $Q'(\omega_1) = Q''(\omega_1) = 0$ and $Q'''(\omega_1) = \Phi'''(\omega_1)/\omega_1 > 0$. Expanding $Q(L) - Q(\omega_1) = \Phi(a) - \Phi(a_{\mathrm{cusp}})$ gives $\frac{\Phi'''(\omega_1)}{6\omega_1}(L - \omega_1)^3(1 + O(L-\omega_1)) = \Phi'(a_{\mathrm{cusp}})(a - a_{\mathrm{cusp}})(1 + O(a - a_{\mathrm{cusp}}))$; taking the real analytic cube root gives (III.12), and termwise differentiation yields (III.13). Finally, substituting (III.10) and (III.12) into $1 - \lambda(a) = \frac{L Q'_C(L)}{\Phi'(L)}$ yields the exact $1/2$ and $2/3$ multiplier scaling laws. $\blacksquare$

**Numerical Verification (`[NUMERICAL]` in `scratch/verify_iterative_calculus_6d.py`, Group 4, $\tau = i, \omega_1 = 1, s = 1, q = 0.5$):**
Using exact analytical implicit derivatives $\partial_a^m L = \partial_a^m[Q_C^{-1}(\Phi_C(a))]$:
- **Saddle-node fold** at $a = a_{\mathrm{high}} - 10^{-10}$: relative error $|\partial_a^m L / \text{pred} - 1|$ equals **$1.97 \times 10^{-5}$** ($m = 1$, matching $O(\varepsilon^{1/2})$), jumping sharply to **$2.16 \times 10^{-10}$** ($m = 2$) and **$7.21 \times 10^{-11}$** ($m = 3$), directly confirming the $\delta_m = 1$ remainder upgrade for $m \ge 2$!
- **Whitney cusp** at $a = a_{\mathrm{cusp}} + 10^{-12}$: relative error equals **$3.71 \times 10^{-5}$** ($L - \omega_1$), **$7.42 \times 10^{-5}$** ($m = 1$), **$3.71 \times 10^{-5}$** ($m = 2$), and **$2.97 \times 10^{-5}$** ($m = 3$), matching $O(\varepsilon^{1/3}) \sim 10^{-4}$ across all orders!

---

## Part IV — Iterated Parameter Calculus ($\partial_s^m, I_q^m$) on the 6D Surface

### IV.1 All-Order Bernoulli-Cumulant / Taylor-Remainder Law for $\partial_s^m \ln F_{s,q}(e^\theta)$

Write $w = e^\theta > 0$ ($\theta = \ln w$; on $E_\tau$, $\theta = \ln\wp(u;\tau)$) and let
$$K_q(t) := \ln\bigl((1 - q) + q e^t\bigr) \qquad (q \in (0, 1),\; t \in \mathbb{R}) \tag{IV.1}$$
be the **cumulant-generating function (CGF)** of the Bernoulli distribution $\mathrm{Bern}(q)$, so that $\ln F_{s,q}(e^\theta) = \frac{1}{s} K_q(s\theta)$ for $s \neq 0$ (and $\ln F_{0,q}(e^\theta) = q\theta = \theta K_q'(0)$). Note that $K_q^{(n)}(t) = \kappa_n(\mathrm{Bern}(p(t)))$ is the $n$-th cumulant of the exponentially tilted Bernoulli law $p(t) := \frac{q e^t}{(1-q) + q e^t}$, explicitly $K_q''(t) = p(t)(1-p(t))$ (variance / Fisher information), $K_q'''(t) = p(t)(1-p(t))(1 - 2p(t))$ (skewness), $K_q^{(4)}(t) = p(t)(1-p(t))(1 - 6p(t) + 6p(t)^2)$ (excess kurtosis).

**Theorem IV.1 (All-order Bernoulli-CGF Taylor-remainder identity, singularity-free integral, cumulant limits, & parity dualities; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to 29–33 digits).**
*For every $q \in (0, 1)$, $\theta \in \mathbb{R}$, and integer $m \ge 1$:*
1. **Exact all-order Taylor-remainder & integral representations (`[PROVED]`):** *For every $s \neq 0$,*
   $$\boxed{\;\partial_s^m \ln F_{s,q}(e^\theta) = \frac{(-1)^m\,m!}{s^{m+1}}\sum_{j=0}^m \frac{(-s\theta)^j}{j!}\,K_q^{(j)}(s\theta) = \frac{1}{s^{m+1}}\int_0^{s\theta} t^m\,K_q^{(m+1)}(t)\,dt = \int_0^\theta u^m\,K_q^{(m+1)}(s u)\,du.\;} \tag{IV.2}$$
   *(Note the exact sign $+1/s^{m+1}$ on the $t$-integral and inclusion of $j = 0$ in the Taylor expansion of $K_q(0) = 0$ around $s\theta$!)*
   *The final integral $\int_0^\theta u^m K_q^{(m+1)}(su)\,du$ is **completely singularity-free at $s = 0$**, holding for ALL $s \in \mathbb{R}$ and yielding the exact $s = 0$ **Bernoulli-cumulant limit**:*
   $$\left.\partial_s^m \ln F_{s,q}(e^\theta)\right|_{s = 0} = \frac{\theta^{m+1}}{m + 1}\,\kappa_{m+1}\bigl(\mathrm{Bern}(q)\bigr). \tag{IV.3}$$
   *At $m = 1$, (IV.2) recovers `suqrab_master_space.md` Theorem IV.1: $\partial_s \ln F_{s,q}(e^\theta) = \frac{1}{s^2}\bigl(s\theta K_q'(s\theta) - K_q(s\theta)\bigr) = \frac{1}{s^2} D_{\mathrm{KL}}(\mathrm{Bern}(p(s\theta))\|\mathrm{Bern}(q)) = \int_0^\theta u\,p(su)(1 - p(su))\,du \ge 0$. For $F_{s,q}(e^\theta)$ itself, $\partial_s^m F_{s,q}(e^\theta) = F_{s,q}(e^\theta)\,B_m(L_1, \dots, L_m)$ with $L_r := \partial_s^r \ln F_{s,q}(e^\theta)$.*
2. **Exact all-order parameter parity dualities (`[PROVED]`):** *For EVERY $m \ge 1$, $s \in \mathbb{R}$, $q \in (0, 1)$, and $\theta \in \mathbb{R}$,*
   $$\boxed{\;\partial_s^m \ln F_{s,\,1-q}(e^\theta) = (-1)^{m-1}\,\partial_s^m \ln F_{-s,\,q}(e^\theta), \qquad \partial_s^m \ln F_{s,\,q}(e^{-\theta}) = (-1)^{m-1}\,\partial_s^m \ln F_{-s,\,q}(e^\theta).\;} \tag{IV.4}$$
3. **Exact sign & concavity-flip laws (`[PROVED]`):**
   - *$m = 1$ (global positivity):* $\partial_s \ln F_{s,q}(e^\theta) > 0$ strictly for all $\theta \neq 0$, $s \in \mathbb{R}$, $q \in (0, 1)$.
   - *$q = \frac{1}{2}$ (symmetric slice):* $\ln F_{s, 1/2}(e^\theta) = \frac{\theta}{2} + \frac{1}{s}\ln\cosh\frac{s\theta}{2}$, so for EVERY $m \ge 1$, $\partial_s^m \ln F_{s, 1/2}(e^\theta)$ is **even in $\theta$** and has **exact parity $(-1)^{m-1}$ in $s$**. In particular, at $m = 2$,
     $$\partial_s^2 \ln F_{s,\,1/2}(e^\theta) = -\frac{1}{4}\int_0^\theta u^2\,\operatorname{sech}^2\!\left(\frac{su}{2}\right)\tanh\!\left(\frac{su}{2}\right) du$$
     has **strict global sign $-\operatorname{sgn}(s)$** for all $\theta \neq 0, s \neq 0$ (strictly concave in $s$ on $s > 0$, strictly convex on $s < 0$, universal inflection at $s = 0$).

*Proof.*
(1) Applying Leibniz's rule to $\frac{1}{s} K_q(s\theta)$ gives
$$\partial_s^m\!\left(\frac{1}{s}K_q(s\theta)\right) = \sum_{j=0}^m \binom{m}{j}\frac{(-1)^{m-j}(m-j)!}{s^{m-j+1}}\,\theta^j K_q^{(j)}(s\theta) = \frac{(-1)^m m!}{s^{m+1}}\sum_{j=0}^m \frac{(-s\theta)^j}{j!}K_q^{(j)}(s\theta).$$
Now expand $K_q(0) = 0$ by Taylor's theorem with integral remainder around the basepoint $t_0 = s\theta$:
$$0 = K_q(0) = \sum_{j=0}^m \frac{(-s\theta)^j}{j!}K_q^{(j)}(s\theta) + \frac{1}{m!}\int_{s\theta}^0 (-t)^m K_q^{(m+1)}(t)\,dt = \sum_{j=0}^m \frac{(-s\theta)^j}{j!}K_q^{(j)}(s\theta) - \frac{(-1)^m}{m!}\int_0^{s\theta} t^m K_q^{(m+1)}(t)\,dt.$$
Solving for the sum and multiplying by $(-1)^m m! / s^{m+1}$ (using $(-1)^{2m} = +1$) proves the middle identity of (IV.2). Substituting $t = s u$ cancels $s^{m+1}$ identically and yields $\int_0^\theta u^m K_q^{(m+1)}(su)\,du$ (smooth across $s = 0$, giving (IV.3)).
(2) Observe $K_{1-q}(-t) = \ln(q + (1-q)e^{-t}) = -t + K_q(t)$, so $\ln F_{s, 1-q}(e^\theta) = \theta - \ln F_{-s, q}(e^\theta)$, and $\ln F_{s, q}(e^{-\theta}) = -\ln F_{-s, q}(e^\theta)$. Differentiating $m \ge 1$ times in $s$ (the $\theta$ constant vanishes) produces $(-1)^{m-1}$ on the right-hand side in both cases, proving (IV.4).
(3) Immediate from $K_q'' > 0$, $K_{1/2}(t) = \frac{t}{2} + \ln\cosh\frac{t}{2}$, and $K_{1/2}'''(t) = -\frac{1}{4}\operatorname{sech}^2(t/2)\tanh(t/2)$ (which satisfies $u^2 K_{1/2}'''(su)\,du$ having constant sign $-\operatorname{sgn}(s)$ for both $\theta > 0$ and $\theta < 0$!). All identities (IV.2)–(IV.4) are verified symbolically in `SymPy` for $m = 1, \dots, 5$ and numerically in `mpmath` to **$6.16 \times 10^{-33}$–$2.27 \times 10^{-29}$** in `scratch/verify_iterative_calculus_6d.py` (Group 5). $\blacksquare$

---

### IV.2 Iterated Rank Averaging ($m$-Fold Stolarsky Means), Beta Averages, Universal Geometric Collapse & Higher Reflection Uniqueness

For $w > 0$ (representing $\wp(u;\tau)$ on $E_\tau$, or $x^{-1}$ on the rational surface), define the **normalized $m$-fold Cauchy rank average** ($m \in \mathbb{Z}_{\ge 1}$) and the general **Beta-weighted rank average** ($a, b > 0$):
$$S^{(m)}_s(w) := m!\,I_0^m\bigl[q \mapsto F_{s,q}(w)\bigr](1) = m\int_0^1 (1 - q)^{m-1}\,F_{s,q}(w)\,dq, \tag{IV.5}$$
$$\mathcal{B}_{a, b}(s; w) := \frac{1}{B(a, b)}\int_0^1 q^{a-1}(1 - q)^{b-1}\,F_{s,q}(w)\,dq, \tag{IV.6}$$
so $S^{(m)}_s(w) = \mathcal{B}_{1, m}(s; w)$ and $S^{(1)}_s(w) = \mathcal{B}_{1, 1}(s; w) = E_{s+1, s}(1, w)$ is the Stolarsky mean (`sqr_geometry_integration.md` Thm. II.1, `suqab_geometry.md` Thm. II.1).

**Theorem IV.2 (Exact closed forms for $S^{(m)}_s$ and $\mathcal{B}_{a,b}$, universal geometric collapse, shifted elliptic phase boundary, & uniqueness of $m = 1$ reflection duality; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`, `[NUMERICAL]` to 30–31 digits).**
1. **Exact closed forms (`[PROVED]`):** *For all $w > 0$ ($w \neq 1$), $a, b > 0$, and $m \in \mathbb{Z}_{\ge 1}$:*
   - **Gauss / Kummer hypergeometric form:**
     $$\mathcal{B}_{a, b}(s; w) = \begin{cases} {}_2F_1\!\left(-\dfrac{1}{s},\, a;\, a + b;\, 1 - w^s\right), & s \neq 0, \\[8pt] {}_1F_1(a;\, a + b;\, \ln w), & s = 0. \end{cases} \tag{IV.7}$$
   - **Exact rational-binomial closed form of the $m$-fold Cauchy average $S^{(m)}_s(w)$:** *For $s \notin \{0, -1, -\frac{1}{2}, \dots, -\frac{1}{m}\}$,*
     $$\boxed{\;S^{(m)}_s(w) = \frac{m!\,s^m}{\prod_{\ell=1}^m (1 + \ell s)}\,\frac{w^{ms + 1}}{(w^s - 1)^m} - \sum_{j=1}^m \frac{m!}{(m - j)!}\,\frac{s^j}{\prod_{\ell=1}^j (1 + \ell s)}\,\frac{1}{(w^s - 1)^j},\;} \tag{IV.8}$$
     *and at $s = 0$, $S^{(m)}_0(w) = \frac{m!}{(\ln w)^m}\left(w - \sum_{k=0}^{m-1}\frac{(\ln w)^k}{k!}\right)$.*
2. **Universal weight-swap duality & universal geometric collapse (`[PROVED]`):** *For **EVERY** $a, b > 0$ and $w > 0$:*
   - *(Weight-swap inversion)* $\mathcal{B}_{a, b}(s; w) = w\,\mathcal{B}_{b, a}(s; w^{-1})$ for all $s \in \mathbb{R}$ (in particular $w\,S^{(m)}_s(w^{-1}) = \mathcal{B}_{m, 1}(s; w)$).
   - *(Two-slice universal generator collapse)* At $s = +1$ and at the **reflection midpoint** $s = -\frac{1}{a+b}$, $\mathcal{B}_{a, b}(s; w)$ collapses **identically** to the fixed-$q$ generator at $q = \frac{a}{a+b}$:
     $$\boxed{\;\mathcal{B}_{a, b}(+1;\, w) = \frac{b + a w}{a + b} = \Phi'_{1,\,\frac{a}{a+b}}(w), \qquad \mathcal{B}_{a, b}\!\left(-\frac{1}{a + b};\, w\right) = w^{\frac{a}{a + b}} = \Phi'_{0,\,\frac{a}{a+b}}(w).\;} \tag{IV.9}$$
     *In particular, $S^{(m)}_{-\frac{1}{m+1}}(w) = w^{\frac{1}{m+1}}$, and at the single slice $s = -\frac{1}{a+b}$ the reflection product holds identically: $\mathcal{B}_{a,b}(-\frac{1}{a+b}; w)\,\mathcal{B}_{b,a}(-\frac{1}{a+b}; w) = w$.*
   - *(Shifted elliptic phase boundary)* On $E_\tau$ ($w = \wp(u;\tau)$), $\int_0^{\omega_1} \mathcal{B}_{a,b}(s; \wp(u))\,du < \infty$ (**compact $\mathbb{S}^1$-phase**) **if and only if $s < -\frac{1}{2b}$** (independent of $a$; for $S^{(m)}_s$, $s < -\frac{1}{2m}$, placing the geometric collapse $S^{(m)}_{-1/(m+1)} = \wp^{1/(m+1)}$ strictly inside the compact phase for every $m \ge 2$!).
3. **Sharp Uniqueness & Higher-Order Reflection Obstruction (`[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`):**
   *Fix $a, b > 0$. Expanding $e^{-t}\,\mathcal{B}_{a, b}(s; e^t)\,\mathcal{B}_{b, a}(s'; e^t)$ around $t = \ln w = 0$ shows that the $O(t^2)$ term vanishes identically **if and only if** $s' = -\frac{2}{a + b} - s$, and with this unique candidate dual exponent:*
   $$\begin{aligned}
   e^{-t}\,\mathcal{B}_{a, b}(s; e^t)\,\mathcal{B}_{b, a}\!\left(-\frac{2}{a+b} - s;\, e^t\right) &= 1 - \frac{ab\,(a - b)\,\bigl((a + b)s + 1\bigr)}{3(a + b)^3(a + b + 1)(a + b + 2)}\,t^3 + O(t^4), \\
   \text{and for } a = b:\qquad e^{-t}\,\mathcal{B}_{a, a}(s; e^t)\,\mathcal{B}_{a, a}\!\left(-\frac{1}{a} - s;\, e^t\right) &= 1 - \frac{(a - 1)(2as + 1)^2}{96\,a\,(2a + 1)^2(2a + 3)}\,t^4 + O(t^6).
   \end{aligned} \tag{IV.10}$$
   *Consequently (`[NULL]` for all $(a, b) \neq (1, 1)$): the exact global reflection duality $\mathcal{B}_{a, b}(s; w)\,\mathcal{B}_{b, a}(s'; w) \equiv w$ holds identically in $w > 0$ for $s \neq -\frac{1}{a+b}$ **IF AND ONLY IF $(a, b) = (1, 1)$** (the uniform $m = 1$ Stolarsky mean with $s' = -1 - s$)!*
   - *For every $m$-fold Cauchy average $S^{(m)}_s = \mathcal{B}_{1, m}$ with $m \ge 2$, exact reflection duality fails already at **$O((\ln w)^3)$**.*
   - *For every symmetric Beta average $\mathcal{B}_{a, a}$ with $a \neq 1$, exact reflection duality survives through $O((\ln w)^3)$ (all odd powers vanish by $w \leftrightarrow w^{-1}$ symmetry) and fails sharply at **$O((\ln w)^4)$** (strictly positive defect for $0 < a < 1$, strictly negative defect for $a > 1$).*

*Proof.*
(1) Writing $F_{s,q}(w) = (1 - q(1 - w^s))^{1/s}$ in (IV.6) is Euler's integral representation of ${}_2F_1(-1/s, a; a+b; 1 - w^s)$ (and Kummer's integral for ${}_1F_1(a; a+b; \ln w)$ at $s = 0$), proving (IV.7). For (IV.8), substituting $v = (1-q) + q w^s$ in (IV.5) gives $S^{(m)}_s(w) = \frac{m}{(w^s - 1)^m} J_{m, 1/s}$, where $J_{m, \alpha} := \int_1^X (X - v)^{m-1} v^\alpha\,dv$ ($X := w^s$). Integrating by parts once gives $J_{m, \alpha} = -\frac{(X - 1)^{m-1}}{\alpha + 1} + \frac{m - 1}{\alpha + 1} J_{m-1, \alpha+1}$; unrolling $m$ times and dividing by $(X - 1)^m / m$ yields (IV.8).
(2) Substituting $q \mapsto 1 - q$ in (IV.6) yields $\mathcal{B}_{a, b}(s; w) = w\,\mathcal{B}_{b, a}(s; w^{-1})$. At $s = +1$, $F_{1,q}(w) = 1 - q + qw$ integrates directly to $\frac{b + aw}{a+b}$. At $s = -\frac{1}{a+b}$, setting $\lambda := w^{-\frac{1}{a+b}}$ and substituting $u := \frac{q\lambda}{(1-q) + q\lambda} \in [0, 1]$ ($du = \frac{\lambda\,dq}{((1-q)+q\lambda)^2}$) transforms the integral into $\frac{\lambda^{-a}}{B(a,b)}\int_0^1 u^{a-1}(1-u)^{b-1}\,du = \lambda^{-a} = w^{\frac{a}{a+b}}$ (equivalently ${}_2F_1(a+b, a; a+b; 1 - \lambda) = \lambda^{-a}$), proving (IV.9). For the elliptic phase boundary ($w = \wp(u) \sim u^{-2}$ as $u \to 0^+$): $s > 0$ gives $\sim C u^{-2}$ (non-integrable); $s < -1/b$ gives finite $\frac{B(a, b - 1/|s|)}{B(a, b)}$ (integrable); $s = -1/b$ gives $O(\ln(1/u))$ (integrable); and $-1/b < s < 0$ scales via $1 - q = w^{-|s|} x$ as $C w^{1 - b|s|} \sim C u^{-2(1 - b|s|)}$, which is integrable at $0^+$ iff $2(1 - b|s|) < 1 \iff s < -\frac{1}{2b}$.
(3) Expanding $F_{s,q}(e^t) = \exp\bigl(\sum_{n=1}^4 \frac{\kappa_n(q)}{n!} s^{n-1} t^n + O(t^5)\bigr)$, taking Beta$(a, b)$ expectations term-by-term, and forming the Cauchy product $e^{-t}\mathcal{B}_{a,b}(s; e^t)\mathcal{B}_{b,a}(s'; e^t) \pmod{t^5}$ in `SymPy` (`scratch/verify_iterative_calculus_6d.py`, Group 5) yields $[t^1] = 0$, $[t^2] = \frac{ab}{2(a+b)(a+b+1)}\bigl(\frac{2}{a+b} + s + s'\bigr)$, forcing $s' = -\frac{2}{a+b} - s$, and subsequently yields both exact formulas in (IV.10). For $s \neq -\frac{1}{a+b}$ (i.e. $(a+b)s + 1 \neq 0$), $[t^3] = 0 \iff a = b$, and when $a = b$, $[t^4] = 0 \iff a = 1$, proving exact uniqueness of $(a, b) = (1, 1)$. $\blacksquare$

**Numerical Verification (`[NUMERICAL]` in `scratch/verify_iterative_calculus_6d.py`, Group 5, at $w = 2.7, s = 0.6$):**
- Closed form (IV.8) matches direct quadrature and ${}_2F_1(-1/s, 1; m+1; 1 - w^s)$ for $m = 1, 2, 3, 4$ to **$1.97 \times 10^{-31}$–$1.78 \times 10^{-30}$**.
- Universal geometric collapse $\mathcal{B}_{a,b}(-\frac{1}{a+b}; w) = w^{\frac{a}{a+b}}$ and weight-swap duality $\mathcal{B}_{a,b}(s; w) = w\,\mathcal{B}_{b,a}(s; w^{-1})$ pass across $(a, b) \in \{(1, 2), (1, 3), (2, 3), (2, 2)\}$ to **$0.0$–$3.94 \times 10^{-31}$**.
- Explicit reflection defects confirm `[NULL]`: $|\mathcal{B}_{1,2}(0.6; 2.7)\,\mathcal{B}_{2,1}(-\frac{2}{3}-0.6; 2.7) - 2.7| = 9.5663333 \times 10^{-3} > 0$, and $|\mathcal{B}_{2,2}(0.6; 2.7)\,\mathcal{B}_{2,2}(-\frac{1}{2}-0.6; 2.7) - 2.7| = 8.306384 \times 10^{-4} > 0$.

---

## Part V — Open Problems (`[OPEN]`)

1. **Differential-field transcendence of $\Psi^{(m),\mathrm{ell}}_{1,q;\tau}$ for $m \ge 2$ (`[OPEN]`):** Theorem I.3(3) shows that $\Psi^{(1),\mathrm{ell}}_{1,q;\tau}$ lies in the Weierstrass field $\mathbb{C}(u, \zeta, \ln\sigma)$ whereas $\Psi^{(2),\mathrm{ell}}_{1,q;\tau}$ introduces the two primitives $S_1(u) = \int \ln\sigma(u)\,du$ and $Z_2(u) = \int \zeta(u)^2\,du$. Prove via differential Galois theory (Picard–Vessiot / Kolchin) that $S_1, Z_2 \notin \mathcal{E}(u, \wp, \zeta, \sigma)$ and determine the exact transcendence degree growth of $\mathbb{C}(u, \wp, \zeta, \sigma, \Psi^{(2),\mathrm{ell}}, \dots, \Psi^{(m),\mathrm{ell}})$ as $m \to \infty$ (i.e., how many genuinely new elliptic iterated-integral transcendents enter at each rung $m$).
2. **Global complete monotonicity of bistable elliptic tetration derivatives (`[OPEN]`):** Theorem III.1(4) proves the exact opposite sign pattern $(+, -)$ vs. $(-, +)$ globally for $m = 1, 2$ and $(-1)^{m-1}$ vs. $(-1)^m$ asymptotically for all $m \ge 1$ as $y \to +\infty$, and Group 4 verifies $(-1)^{m-1}$ vs. $(-1)^m$ for $m = 1, 2, 3, 4$ at $y = 0.6$. Is $y \mapsto T'_{s,q;\tau}^{\mathrm{ell}}(a, y; x_0)$ **completely monotone** on $[0, \infty)$ on the entire lower branch $x_0 \in (e_C, x_1)$ (and $-T'$ completely monotone on the entire upper branch $x_0 \in (x_3, 2\omega_1)$), or can higher derivatives $T^{(m)}$ ($m \ge 3$) change sign near the separatrix $x_2(a)$?
3. **Iterated elliptic tetration transcendence beyond Liouvillian–Weierstrass fields (`[OPEN]`):** Paper 6 (`tetration_iterated_calculus.md` Thm. 1.6) proves that Kneser's $e\uparrow\uparrow x$ and all its $f^{(m)}, I^m[f]$ transcend every Liouvillian Hardy field via super-iterated-exponential growth. In contrast, elliptic tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$ is **bounded** ($T(y) \to L \in I$) so growth bounds do not apply! Prove (via Hölder-style / difference-differential Galois obstruction on the Schröder equation $\kappa(f_a(x)) = \lambda\kappa(x)$) that $T_{s,q;\tau}^{\mathrm{ell}}(a, y)$ and its iterated height antiderivatives $I^m[T]$ are hypertranscendental over $\mathbb{C}(y, \wp, \zeta, \sigma)$.
4. **Exact $q$-dependence and $m$-fold volume monotonicity of $V_M^{(m)}(1, q)$ (`[OPEN]`):** Theorem I.2(2) evaluates $V_M^{(m)}(1, q)$ as a 1D Lambert-$W$-free integral connecting $\frac{1}{2(m+1)!}$ ($q = 0$) to $\frac{1}{(m-1)!}(2^{m-1}\ln 2 - \sum_{k=1}^{m-1} 2^{m-1-k}/k)$ ($q = 1$). Prove that $q \mapsto V_M^{(m)}(1, q)$ is strictly increasing on $[0, 1]$ for every $m \ge 1$, and determine whether the 3D iterated strip volume $\int_0^1 V_M^{(m)}(1, q)\,dq$ admits a closed form or asymptotic expansion as $m \to \infty$.

---

## Appendix: Verification Summary (`scratch/verify_iterative_calculus_6d.py`)

All quantitative and symbolic claims were verified in a single deterministic run of [`scratch/verify_iterative_calculus_6d.py`](../scratch/verify_iterative_calculus_6d.py) (`SymPy` + 30-digit `mpmath`, capped at $\le 4$ CPU threads, total runtime **27.72 s**, **171/171 checks PASS**, exit code `0`):
- **Group 1 (60 checks — Part I.1 & I.2):** Exact `SymPy` proofs of $\Psi^{(m)}_{1,q}$ ($m = 1..6$), reciprocal-Stirling $h_{m+1-k}(1, \dots, 1/k)/k!$, bivariate GF $G_q(y, z)$ ($z^0..z^5$), $s = 0$ monomial tower, and $s = -1$ log-polynomial tower ($m = 1..5$); 30-digit `mpmath` checks of $I_0^m[M_q]$ ($m = 1..4$, err $\le 3.36 \times 10^{-30}$), 1D Lambert-$W$-free $V_M^{(m)}(1, 0.5)$ ($m = 1..4$, err $\le 1.45 \times 10^{-13}$ vs. 2D quadrature), exact $V_M^{(m)}(1, 1)$ (err $\le 1.97 \times 10^{-31}$), Strip-1 $I_{\Phi, b_0}^m[A_{1,q}]$ (err $\le 3.94 \times 10^{-31}$), and 3D $2^3$-corner hypercube formula (err $6.85 \times 10^{-19}$).
- **Group 2 (17 checks — Part I.3):** Elliptic $S_1(u) = \int\ln\sigma$ Clausen/$\operatorname{Li}_2$ series ($3.58 \times 10^{-31}$), $\Psi^{(1),\mathrm{ell}}_{1,q}$ ($1.97 \times 10^{-31}$), $\Psi^{(2),\mathrm{ell}}_{1,q}$ decomposition ($1.60 \times 10^{-31}$), center-gauge zero-boundary $I_0^m[M^{\mathrm{ctr}}]$ ($\le 1.97 \times 10^{-31}$), origin-gauge $I_0^m[M^{\mathrm{orig}}]$ ($\le 1.36 \times 10^{-30}$), all-order symmetric-box conservation $m = 1..3$ ($\le 2.96 \times 10^{-31}$), and Iterated Elliptic Sophomore's Dream $m = 1, 2, 3$ + exact $q = 0$ & asymptotic $m!\,I^m$ comparison.
- **Group 3 (20 checks — Part II):** Exact `SymPy` proofs of $Q_m$ recurrence vs. Bell inversion ($m = 2..5$) and explicit elliptic $s = 1$ Weierstrass polynomials $Q_1..Q_4$; `mpmath` verification of $\partial_b^m M^{\mathrm{ell}}$ ($m = 1..4$, err $\le 1.03 \times 10^{-24}$), Strip-1 Bell-product mixed partials (err $\le 1.13 \times 10^{-21}$), $u \to 0^+$ pole asymptotics (rel. err $\le 4.5 \times 10^{-8}$), and critical-point $u \to u_*$ finite limits at $s = 1$ (rel. err $\le 8.6 \times 10^{-6}$).
- **Group 4 (29 checks — Part III):** Koenigs elliptic tetration on BOTH bistable branches (50-term series truncation $\le 3.75 \times 10^{-58}$), Abel equation ($\le 3.94 \times 10^{-31}$), elliptic Bell shift recursion $m = 1..4$ ($\le 6.16 \times 10^{-33}$), Julia functional equation ($\le 5.39 \times 10^{-33}$), opposite sign patterns $(+,-,+,-)$ vs. $(-,+,-,+)$, $I_0^m[T]$ ($m = 1..3$, err $\le 7.89 \times 10^{-31}$), saddle-node $1/2 - m$ blowup ($m = 1..3$, rel. err $1.97 \times 10^{-5}, 2.16 \times 10^{-10}, 7.21 \times 10^{-11}$), and Whitney cusp $1/3 - m$ blowup ($m = 0..3$, rel. err $\le 7.42 \times 10^{-5}$).
- **Group 5 (45 checks — Part IV):** Exact `SymPy` proofs of all-order Bernoulli-CGF Taylor-remainder identity + both parameter parity dualities ($m = 1..5$) and Beta-Stolarsky $t^1..t^4$ reflection uniqueness/obstruction; 30-digit `mpmath` checks of singularity-free integral $\int_0^\theta u^m K_q^{(m+1)}(su)\,du$ ($\le 2.27 \times 10^{-29}$), $s = 0$ cumulant limit ($\le 2.47 \times 10^{-32}$), $S^{(m)}_s(w)$ closed form & ${}_2F_1$ ($m = 1..4$, err $\le 1.78 \times 10^{-30}$), universal geometric collapse $\mathcal{B}_{a,b}(-\frac{1}{a+b}; w) = w^{\frac{a}{a+b}}$ & weight-swap duality ($\le 3.94 \times 10^{-31}$), and strictly nonzero reflection defects for $(1, 2)$ and $(2, 2)$.
