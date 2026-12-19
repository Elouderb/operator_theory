# 6D Differential Constructions on the Elliptic Master Space $(s, u, q, r, a, b)$: Rank-Dropping Exterior Calculus, Integrable PDEs, Finite-Gap Schwarzian Schrödinger Operators, and $b$-Symplectic / 5D Contact Geometry

**Date:** 2026-12-12  
**Status:** Complete, self-contained differential-geometric, PDE, spectral-operator, and Poisson/contact theory built directly on the 6-dimensional elliptic master space $\mathcal{M}_6(\tau) = \{(s, u, q, r, a, b)\}$ and its 7D modular bundle $\mathcal{M}_7 \to \mathcal{M}_{1,1}$, extending Paper 4's rank-$q$ calculus ([`paper4/sections/calculus.tex`](../paper4/sections/calculus.tex)), the 6D master bundle ([`suqrab_master_space.md`](./suqrab_master_space.md)), the 6D Lie algebroid and CM conic quotients ([`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md)), and the elliptic Lamé operator ([`weyl_operator_rank.md`](./weyl_operator_rank.md)).  
**Verification Script:** [`scratch/verify_differential_constructions_6d.py`](../scratch/verify_differential_constructions_6d.py) (**58/58** checks passing in **7.98 s** at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 25–37 digit `mpmath` modular & spectral verifications).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure hand.
- **`[PROVED (computer-assisted)]`** — proof uses an exact symbolic identity verified in `SymPy`.
- **`[NUMERICAL]`** — verified numerically in `mpmath` / spectral discretization (precision stated explicitly).
- **`[NULL]`** — conjectured/naive form fails rigorously (exact obstruction proved), or reduces to a pure gauge/exactness identity.
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| **Thm. I.1** | **Dual 6D Elliptic Rank-Dropping Calculus ($\delta_{s,q;\tau}^{\mathrm{ell}}$ & $D_{s,q;\tau}^{\mathrm{ell}}$), Rank-Raising Integrals & $\mathbb{S}^1$-Quantization** | `[PROVED]` + `[NUMERICAL]` | Lifts Paper 4's Maurer–Cartan derivative $\delta_q f = (\Phi_q\circ f)'$ and rectified differential operator $D_q = (\Phi_q')^{-1}\partial_x$ to the entire 6D elliptic surface: exact Strip-1 rank drop, Strip-2 deformed Leibniz rule, and $\mathbb{R}$-phase vs. compact $\mathbb{S}^1$-phase Stokes zero-mean / degree-$d$ period quantization ($2d L_{s,q;\tau}$). |
| **Thm. I.2** | **Parameter Commutators, Cartan Structure Equations & 3D Covariant Exterior Differential $d^{\mathcal{A}}_k$** | `[PROVED]` + `[PROVED (computer-assisted)]` | Proves $[D_{s,q}^{\mathrm{ell}}, \partial_\alpha] = \mathcal{A}_\alpha D_{s,q}^{\mathrm{ell}}$, the Cartan structure equation $d\omega = \mathcal{A}\wedge\omega$, exact curvature $d\mathcal{A} = -\Omega_{\mathrm{Lie}}$, horizontal flatness $d_B\mathcal{A} = 0$, covariant intertwining $\nabla^{(1)}\circ D_{s,q}^{\mathrm{ell}} = D_{s,q}^{\mathrm{ell}}\circ d_B$, and exact curvature square $(d^{\mathcal{A}}_k)^2 = -k\,\Omega_{\mathrm{Lie}}\wedge$. |
| **Thm. II.1** | **Universal Strip-1 & Strip-2 Nonlinear PDEs (Arrow–Pratt, Blaschke 3-Web, Abel-Web, Monge–Ampère & Parameter-Free Strip-2 PDE)** | `[PROVED]` | Every Strip-1 law satisfies $u_{ab} = \kappa_{s,q;\tau}(u)u_a u_b$ with $\kappa = -p_{s,q}(\wp)\wp'/\wp$ and the 3rd-order parameter-free Blaschke 3-web ($\partial_a\partial_b\ln(u_a/u_b)=0$) and Abel-web ($d(\frac{u_{ab}}{u_a u_b})\wedge du = 0$) PDEs; every Strip-2 law satisfies $u_{ab} = \frac{u_a}{b} + \kappa(u)u_a u_b$ and the 2nd-order parameter-free PDE $b(u_a u_{bb}-u_b u_{ab})+u_a u_b = 0$. |
| **Thm. II.2** | **Exact $2\times 2$ $\mathfrak{sl}_2(\mathbb{R})$ Spectral-Parameter Zero-Curvature Lax Triple & Virasoro/KdV Coadjoint Flow** | `[PROVED]` + `[PROVED (computer-assisted)]` | Constructs $(L_u(\lambda), L_s(\lambda), L_q(\lambda)) \in \mathfrak{sl}_2(\mathbb{R})$ obeying $\partial_\mu L_\nu - \partial_\nu L_\mu - [L_\mu, L_\nu] = 0$ identically for all $\lambda \in \mathbb{C}$, encoding the Virasoro/KdV coadjoint flow $\partial_\alpha V_{\mathrm{eff}} = -\frac{1}{2}Z_\alpha''' + 2V_{\mathrm{eff}}Z_\alpha' + V_{\mathrm{eff}}'Z_\alpha$ and pulling back flatly to any graph $u = U(s,q)$ (including $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$). |
| **Thm. II.3** | **Exact Weierstrass Modular Heat PDEs, $q$-Deformed Modular Burgers PDE & $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}$ on $\mathcal{M}_7$** | `[PROVED]` + `[NUMERICAL]` (28–37 digits) | Derives the exact modular heat equations for $\partial_\tau\zeta, \partial_\tau\wp$ at fixed $\omega_1$, shows $\Phi_{1,q;\tau}^{\mathrm{orig}}$ obeys an exact Cole–Hopf $q$-deformed viscous Burgers PDE in $(u, \tau)$, and computes the exact modular flow $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}(a,b)$ verified to $2.6\times 10^{-29}$. |
| **Thm. III.1** | **Pullback Laplace–Beltrami, Schwarzian Schrödinger Potential $V_{\mathrm{eff}} = -\frac{1}{2}S(\Phi)$ & Darboux/SUSY Factorization** | `[PROVED]` + `[NUMERICAL]` | Establishes $H_{\mathrm{eff}} = (\Phi')^{3/2}(-\Delta_{s,q;\tau})(\Phi')^{1/2} = -\partial_u^2 + V_{\mathrm{eff}} = A^\dagger A$ with superpotential $W = -\frac{1}{2}\Phi''/\Phi' = \frac{1}{2}\kappa_{s,q;\tau}$, exact SUSY partner $H_+ = AA^\dagger = -\partial_u^2 + W^2 - W'$ (acting as $q \mapsto -q$ on $s = 0$), and strict compact $\mathbb{S}^1$-phase isospectrality (verified to $9.4\times 10^{-12}$). |
| **Thm. III.2** | **Master Formula for $V_{\mathrm{eff}}(u; s, q, \tau)$, $s = -\frac{1}{2}$ Linearity & Finite-Gap Lamé / Darboux–Treibich–Verdier Classification** (Flagship) | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (35 digits) | Proves the master formula $V_{\mathrm{eff}} = (2s+1)p(p-1)\wp - \frac{p(p+1-2s(1-p))g_2}{4\wp} - \frac{p(p+2-2s(1-p))g_3}{4\wp^2}$ and classifies exact finite-gap reductions: **1-gap Lamé** $2\wp(u+\omega_k)+e_k$ on $s=+1$ at ALL 2-torsion walls $\alpha=-e_k$ (including Paper 4's $q_{\max}(\tau)$!) for EVERY $E_\tau$; **2-term DTV** $q(q-1)\wp(u)+q(q+1)\wp(u+\omega_2)$ on $s=0, j=1728$ (finite-gap $\forall q\in\mathbb{Z}$; 1-gap Lamé at $q=\pm 1$); **2-gap Lamé** $6\wp(u)$ at $(s,q)=(0,-2), j=0$ with Darboux partner **3-isogenous 1-gap Lamé** $2\wp_{\Lambda'}(u) = -6\wp(i\sqrt{3}u)$ at $(0,+2)$ (Eisenstein $\mathfrak{sl}_2$ island E3!); **1-gap Lamé** $2\wp(u+\omega_2)-e_k$ on $s=-1$ at $j=1728$ 2-torsion walls; and **2-isogenous $\ell=\frac{1}{2}$ Brioschi–Halphen** $\frac{3}{4}(\wp(u+\omega_1)+\wp(u+\omega_3))$ at ambient CM $(s,q_*)=(2, \frac{4}{4-g_2}), j=1728$. |
| **Thm. IV.1** | **Strip-1 Symplectic/Poisson vs. Strip-2 Folded-Symplectic $\varpi^{(2)}$ & Smooth $b$-Poisson / Log-Symplectic Structures $\Pi_b^{(2)}, \Pi_{bb}^{(2)}$** | `[PROVED]` + `[NULL]` | Separates rigorously the folded-symplectic pullback $\varpi^{(2)} = \Phi(a)\,d\Phi(a)\wedge db$ (whose formal inverse is singular on $Z_{\mathrm{id}}$, `[NULL]` as a smooth Poisson bivector) from the genuine smooth Guillemin–Miranda–Pires $b$-Poisson bivector $\Pi_b^{(2)} = S_{s,q}(a)\wedge\partial_b$ (Weinstein modular field $\mathcal{X}_{\mathrm{mod}} = \pm\partial_b$ tangent to $Z_{\mathrm{id}}$) and normal-crossing log-symplectomorphism $\sigma_2^*\omega_{bb}^{(2)} = \omega_{bb}^{(2)}$. |
| **Thm. IV.2** | **3D Legendre Contact Form $\alpha_{\mathrm{Leg}}$ & 5D Vertical Contact Forms $\alpha_5^{(1)}, \alpha_5^{(2)}$, Exact Martinet Locus, Cramer Reeb Field & Legendrian $\widetilde{\mathcal{L}}_k$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | Proves the total differential $dF^{(1)} = \omega(u)-\omega(a)-\omega(b)-\Delta_q\Phi\,dq-\Delta_s\Phi\,ds$ is exact ($d^2 F^{(1)}\equiv 0$, NOT contact, `[NULL]`), whereas its vertical truncation $\alpha_5^{(1)} = \omega(u)-\omega(a)-\omega(b)$ IS a genuine 5D contact form on $F_5(\tau)\setminus\Sigma_{\mathrm{Martinet}}$ with exact Martinet locus $\{\wp(u)=\wp(a)\}\cup\{\wp(u)=\wp(b)\}\cup\{\wp(a)=\wp(b)\}$ (from strict convexity $\frac{d^2\mathcal{A}_s}{d\mathcal{A}_q^2} > 0$), purely vertical Cramer Reeb field $R_5^{(1)}$, and 2D Legendrian submanifolds given by all fixed-$(s,q)$ graphs AND the lifted degeneracy loci $\widetilde{\mathcal{L}}_1, \widetilde{\mathcal{L}}_2$. |

---

## 0. Standing Conventions and Cross-References

We adhere strictly to the unified notation of [`suqrab_master_space.md`](./suqrab_master_space.md) §0, [`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md) §0, and [`paper4/sections/calculus.tex`](../paper4/sections/calculus.tex):
- $E_\tau = \mathbb{C}/\Lambda$ is a smooth real elliptic curve with lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\omega_1 > 0$, $\tau = \omega_3/\omega_1 \in \mathbb{H}$, $\omega_2 = \omega_1 + \omega_3$), Weierstrass invariants $(g_2, g_3)$, discriminant $\Delta = g_2^3 - 27g_3^2 \neq 0$, 2-torsion values $e_k = \wp(\omega_k)$ ($f(w) := 4w^3 - g_2 w - g_3 = 4\prod_{k=1}^3(w - e_k)$), quasi-periods $\eta_k = \zeta(\omega_k)$, real identity branch $I := (0, 2\omega_1)$, and identity oval $E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z}$.
- On the positivity locus $I_0 = \{u \in I : \wp(u;\tau) > 0\}$ (which equals all of $I$ whenever $e_1 > 0$), the elliptic $(s, u, q)$ generator derivative, canonical 1-form, and translation vector field are
  $$\Phi'_{s,q;\,\tau}(u) := F_{s,q}\bigl(\wp(u;\tau)\bigr) = \begin{cases} \bigl((1-q) + q\,\wp(u;\tau)^s\bigr)^{1/s}, & s \neq 0, \\ \wp(u;\tau)^q, & s = 0, \end{cases} \tag{0.1}$$
  $$\omega_{s,q;\,\tau} := \Phi'_{s,q;\,\tau}(u)\,du, \qquad V_{s,q;\,\tau}^{\mathrm{ell}} := \frac{1}{\Phi'_{s,q;\,\tau}(u)}\,\partial_u, \qquad S_{s,q;\,\tau}^{\mathrm{ell}} := \frac{\Phi_{s,q;\,\tau}(u)}{\Phi'_{s,q;\,\tau}(u)}\,\partial_u. \tag{0.2}$$
- Write $Z := (1-q) + q\wp(u)^s$ and $p_{s,q}(w) := \frac{q w^s}{(1-q) + q w^s} \in (0, 1)$ (the tilted Bernoulli probability of [`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md) Thm. II.1). The Atiyah–Cartan exponential-family connection 1-form on the parameter base $B = \mathbb{R}_s \times (0, 1)_q$ is $\mathcal{A} = d_B \ln\Phi'_{s,q;\tau}(u) = \mathcal{A}_s\,ds + \mathcal{A}_q\,dq$, with
  $$\mathcal{A}_s(s, q, u) = \frac{D_{\mathrm{KL}}\!\bigl(\mathrm{Bern}(p_{s,q}(\wp))\,\|\,\mathrm{Bern}(q)\bigr)}{s^2}, \qquad \mathcal{A}_q(s, q, u) = \frac{\wp(u)^s - 1}{s\bigl((1-q) + q\wp(u)^s\bigr)}, \tag{0.3}$$
  and rank-$1$ vertical-horizontal curvature 2-form
  $$\Omega_{\mathrm{Lie}} := p_{s,q}(\wp)\bigl(1 - p_{s,q}(\wp)\bigr)\,\frac{\wp'(u)}{\wp(u)}\left(\ln\wp(u)\,ds + \frac{dq}{q(1-q)}\right) \wedge du. \tag{0.4}$$
- Antiderivatives $\Phi_{s,q;\tau}(u) = \int_{u_0}^u \Phi'_{s,q;\tau}(t)\,dt + C$ follow the unified 1-parameter gauge family of [`suqrab_master_space.md`](./suqrab_master_space.md) §0 (center-gauge $u_0 = \omega_1, C = 0$; $s = 1$ origin-gauge $\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = (1-q)u - q\zeta(u;\tau)$; compact-phase $0^+$-gauge $u_0 = 0, C = 0$ with half-period $L_{s,q;\tau} = \int_0^{\omega_1}\Phi'_{s,q;\tau}(t)\,dt < \infty$). The Strip-1 and Strip-2 incidence hypersurfaces inside the 5D fixed-strip space $F_5(\tau) := \{(s, u, q, a, b)\} \subset \mathcal{M}_6(\tau)$ are $\mathcal{H}^{(1)} = \{\Phi_{s,q}(u) = \Phi_{s,q}(a) + \Phi_{s,q}(b)\}$ and $\mathcal{H}^{(2)} = \{\Phi_{s,q}(u) = b\,\Phi_{s,q}(a)\}$.

---

## Part I — 6D Rank-Dropping Exterior Calculus & Parameter-Deformation Commutators

Paper 4 ([`paper4/sections/calculus.tex`](../paper4/sections/calculus.tex)) introduces two canonically paired differential operators from $\Phi_q$: the nonlinear **Maurer–Cartan rank-dropping derivative** $\delta_q f(x) := (\Phi_q \circ f)'(x)$ (Theorem `thm:rank-calc`) and the linear **rectified (warped-Fourier) differential operator** $D_q := (\Phi_q'(x))^{-1}\frac{d}{dx}$ (Remark `rem:hilbert-deficiency`). Lifting both to the 6D elliptic master space $\mathcal{M}_6(\tau)$ produces a complete non-Newtonian & Cartan exterior calculus.

### I.1 Dual 6D Elliptic Rank-Dropping Calculus & Rank-Raising Integrals

**Definition I.1 (6D elliptic rank-dropping derivatives and rank-raising integrals).**
Fix $(s, q, \tau)$ in either the non-compact $\mathbb{R}$-phase ($s > 0$ or $s = 0, q \in [\frac{1}{2}, 1]$; carrier $I$) or the compact $\mathbb{S}^1$-phase ($s < 0$ or $s = 0, q \in [0, \frac{1}{2})$; carrier $E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z}$ with $0^+$-gauge $\widetilde{\Phi}_{s,q;\tau}$ extended quasi-periodically via $\widetilde{\Phi}(u + 2\omega_1) = \widetilde{\Phi}(u) + 2L_{s,q;\tau}$).
1. **Elliptic Maurer–Cartan rank-dropping derivative** (lifting `calculus.tex` Thm. `thm:rank-calc`): for a differentiable map $f : J \to I$ (or $J \to E_\tau(\mathbb{R})^\circ$),
   $$\delta_{s,q;\,\tau}^{\mathrm{ell}}[f](x) := \bigl(\Phi_{s,q;\,\tau} \circ f\bigr)'(x) = \Phi'_{s,q;\,\tau}\bigl(f(x)\bigr)\,f'(x) = F_{s,q}\!\bigl(\wp(f(x);\tau)\bigr)\,f'(x), \tag{I.1}$$
   with exact inverse **rank-raising Maurer–Cartan integral** (for continuous $g : J \to \mathbb{R}$, basepoint $(x_0, y_0)$):
   $$\mathcal{I}_{s,q;\,\tau}^{\mathrm{MC}}[g](x; x_0, y_0) := \Phi_{s,q;\,\tau}^{-1}\!\left(\Phi_{s,q;\,\tau}(y_0) + \int_{x_0}^x g(t)\,dt\right). \tag{I.2}$$
2. **Rectified elliptic differential operator** (lifting `calculus.tex` Rem. `rem:hilbert-deficiency`): for a differentiable scalar observable $F : I \to \mathbb{R}$,
   $$D_{s,q;\,\tau}^{\mathrm{ell}}[F](u) := \frac{1}{\Phi'_{s,q;\,\tau}(u)}\,\frac{\partial F}{\partial u}(u) = V_{s,q;\,\tau}^{\mathrm{ell}}[F](u), \tag{I.3}$$
   with exact inverse **Haar-measure integral**
   $$I_{s,q;\,\tau}^{\mathrm{ell}}[F](u; u_0) := \int_{u_0}^u F(t)\,\Phi'_{s,q;\,\tau}(t)\,dt = \int_{u_0}^u F(t)\,\omega_{s,q;\,\tau}. \tag{I.4}$$
3. **$\Phi$-conjugated (non-Newtonian) derivative** on maps $f : I \to I$: whenever $\delta_{s,q;\tau}^{\mathrm{ell}}[f](u)/\Phi'_{s,q;\tau}(u)$ lies in $\operatorname{im}(\Phi_{s,q;\tau})$,
   $$\mathcal{D}_{s,q;\,\tau}^{\mathrm{ell}}[f](u) := \Phi_{s,q;\,\tau}^{-1}\!\Bigl(D_{s,q;\,\tau}^{\mathrm{ell}}[\Phi_{s,q;\,\tau}\circ f](u)\Bigr) = \Phi_{s,q;\,\tau}^{-1}\!\left(\frac{\Phi'_{s,q;\,\tau}(f(u))}{\Phi'_{s,q;\,\tau}(u)}\,f'(u)\right). \tag{I.5}$$

**Theorem I.1 (Rank drop, deformed Leibniz & chain rules, and $\mathbb{R}$ vs. $\mathbb{S}^1$ inversion obstructions; `[PROVED]`, compact check `[NUMERICAL]` to 25 digits).**
1. **Strip-1 rank drop & Strip-2 deformed Leibniz rule (`[PROVED]`):** *For differentiable $f, g : J \to I$ and $k : J \to \mathbb{R}$:*
   - *(Strip 1 $\to +$):* *If $h = A_{s,q;\tau}^{\mathrm{ell}}(f, g)$ (i.e. $\Phi\circ h = \Phi\circ f + \Phi\circ g$), then*
     $$\delta_{s,q;\,\tau}^{\mathrm{ell}}[h](x) = \delta_{s,q;\,\tau}^{\mathrm{ell}}[f](x) + \delta_{s,q;\,\tau}^{\mathrm{ell}}[g](x). \tag{I.6}$$
   - *(Strip 2 $\to$ Leibniz):* *If $m = M_{s,q;\tau}^{\mathrm{ell}}(f, k)$ (i.e. $\Phi\circ m = k\cdot(\Phi\circ f)$), then*
     $$\delta_{s,q;\,\tau}^{\mathrm{ell}}[m](x) = k'(x)\,\Phi_{s,q;\,\tau}\bigl(f(x)\bigr) + k(x)\,\delta_{s,q;\,\tau}^{\mathrm{ell}}[f](x). \tag{I.7}$$
   - *(Strip 2 $\to$ Strip 1 $\to$ constants in $\Phi$-coordinates):* *$D_{s,q;\tau}^{\mathrm{ell}}\bigl[\Phi_{s,q;\tau}(u)^n\bigr] = n\,\Phi_{s,q;\tau}(u)^{n-1}$ for all $n \ge 0$; in particular, for any fixed $a, b$,*
     $$\delta_{s,q;\,\tau}^{\mathrm{ell}}\bigl[x \mapsto M_{s,q;\,\tau}^{\mathrm{ell}}(a, x)\bigr](x) \equiv \Phi_{s,q;\,\tau}(a), \qquad D_{s,q;\,\tau}^{\mathrm{ell}}\bigl[\Phi\circ M_{s,q;\,\tau}^{\mathrm{ell}}(\cdot, b)\bigr] \equiv b, \qquad \mathcal{D}_{s,q;\,\tau}^{\mathrm{ell}}\bigl[u \mapsto M_{s,q;\,\tau}^{\mathrm{ell}}(u, b)\bigr] \equiv \Phi^{-1}(b).$$
   - *(Chain rules):* *For $f : J_1 \to I$ and $\gamma : J_0 \to J_1$, $\delta_{s,q;\tau}^{\mathrm{ell}}[f\circ\gamma](x) = \delta_{s,q;\tau}^{\mathrm{ell}}[f](\gamma(x))\,\gamma'(x)$; and for $F : I \to \mathbb{R}$ and $g : I \to I$, $D_{s,q;\tau}^{\mathrm{ell}}[F \circ g](u) = \bigl(D_{s,q;\tau}^{\mathrm{ell}}[F]\bigr)(g(u))\,\frac{\delta_{s,q;\tau}^{\mathrm{ell}}[g](u)}{\Phi'_{s,q;\tau}(u)}$.*
2. **Exact fundamental theorem & non-compact vs. compact $\mathbb{S}^1$-phase obstructions (`[PROVED]`):**
   - *In the **non-compact $\mathbb{R}$-phase**, $\Phi : I \xrightarrow{\sim} \mathbb{R}$ is a global bijection, so $\mathcal{I}_{s,q;\tau}^{\mathrm{MC}}$ is globally defined for every $g \in C^0(J, \mathbb{R})$ with $\delta_{s,q;\tau}^{\mathrm{ell}}\circ\mathcal{I}_{s,q;\tau}^{\mathrm{MC}} = \mathrm{id}$, and $D_{s,q;\tau}^{\mathrm{ell}}\circ I_{s,q;\tau}^{\mathrm{ell}} = \mathrm{id}$ on $C^0(I, \mathbb{R})$.*
   - *In the **compact $\mathbb{S}^1$-phase** ($s < 0$, where $\omega_{s,q;\tau}$ is smooth and nowhere-vanishing on $E_\tau(\mathbb{R})^\circ$ with finite period $\Pi_A = 2L_{s,q;\tau} = \oint_{E_\tau(\mathbb{R})^\circ}\omega_{s,q;\tau} < \infty$):*
     1. *(Quantized Maurer–Cartan periods):* *For any smooth circle map $f : E_\tau(\mathbb{R})^\circ \to E_\tau(\mathbb{R})^\circ$ of topological degree $d \in \mathbb{Z}$, $\delta_{s,q;\tau}^{\mathrm{ell}}[f]$ is a well-defined smooth $2\omega_1$-periodic function with quantized period*
        $$\int_0^{2\omega_1} \delta_{s,q;\,\tau}^{\mathrm{ell}}[f](x)\,dx = 2d\,L_{s,q;\,\tau} = d\,\Pi_A(s, q;\,\tau). \tag{I.8}$$
        *Conversely, $\mathcal{I}_{s,q;\tau}^{\mathrm{MC}}[g]$ descends to a well-defined smooth circle map $E_\tau(\mathbb{R})^\circ \to E_\tau(\mathbb{R})^\circ$ of degree $d$ **if and only if** $\int_0^{2\omega_1} g(t)\,dt \in 2L_{s,q;\tau}\mathbb{Z}$.*
     2. *(Stokes zero-mean obstruction for $D_{s,q;\tau}^{\mathrm{ell}}$):* *For every $F \in C^\infty(E_\tau(\mathbb{R})^\circ)$, $\oint_{E_\tau(\mathbb{R})^\circ} (D_{s,q;\tau}^{\mathrm{ell}} F)\,\omega_{s,q;\tau} = 0$. Consequently, $I_{s,q;\tau}^{\mathrm{ell}}[G]$ is single-valued on $E_\tau(\mathbb{R})^\circ$ **if and only if** $G$ has zero $\omega_{s,q;\tau}$-mean: $\oint_{E_\tau(\mathbb{R})^\circ} G\,\omega_{s,q;\tau} = 0$.*

*Proof.*
(1) Equations (I.6)–(I.7) follow immediately from differentiating $\Phi\circ h = \Phi\circ f + \Phi\circ g$ and $\Phi\circ m = k\cdot(\Phi\circ f)$ (verified in `verify_differential_constructions_6d.py`, Checks `I.01–I.02`). The $\Phi$-power rule is $D_{s,q}^{\mathrm{ell}}[\Phi^n] = (\Phi')^{-1}(n\Phi^{n-1}\Phi') = n\Phi^{n-1}$, and both chain rules follow from the ordinary chain rule after multiplying and dividing by $\Phi'(g(u))$.

(2) In the non-compact phase, $\Phi^{-1}$ is defined on all of $\mathbb{R}$, making (I.2) global. In the compact phase ($s < 0$), lifting $f : \mathbb{R}/2\omega_1\mathbb{Z} \to \mathbb{R}/2\omega_1\mathbb{Z}$ to $\tilde{f} : \mathbb{R} \to \mathbb{R}$ with $\tilde{f}(x + 2\omega_1) = \tilde{f}(x) + 2d\omega_1$ gives $\widetilde{\Phi}(\tilde{f}(x + 2\omega_1)) = \widetilde{\Phi}(\tilde{f}(x)) + 2d L_{s,q;\tau}$, so $\delta_{s,q;\tau}^{\mathrm{ell}}[f] = (\widetilde{\Phi}\circ\tilde{f})'$ is $2\omega_1$-periodic and integrates over $[0, 2\omega_1]$ to $2d L_{s,q;\tau}$. Finally, $(D_{s,q;\tau}^{\mathrm{ell}} F)\,\omega_{s,q;\tau} = F'(u)\,du = dF$, whose integral over the closed circle $E_\tau(\mathbb{R})^\circ$ vanishes identically by Stokes' theorem. $\blacksquare$

*(Numerical verification `I.11`: at $\tau = i, \omega_1 = 1, s = -1, q = \frac{1}{2}$, $2L = 3.243866840\ldots$; for the degree-$1$ diffeomorphism $f(u) = u + 0.15\sin(\pi u)$, $\int_0^2 \delta_{-1,1/2}^{\mathrm{ell}}[f]\,du = 2L$ to error $0.0$ at 25 dps, and the Stokes integral vanishes to $< 10^{-24}$.)*

---

### I.2 Parameter-Deformation Commutators, Cartan Structure Equations & Covariant Exterior Differential

On the 3D generator bundle $P_3 := B \times I_0 \to B$ ($B = \mathbb{R}_s \times (0, 1)_q$), the coframe $\{ds, dq, \omega\}$ ($\omega := \omega_{s,q;\tau} = \Phi'_{s,q;\tau}(u)\,du$) is globally dual to the frame $\{\partial_s, \partial_q, D_{s,q;\tau}^{\mathrm{ell}}\}$.

**Theorem I.2 (Exact operator commutators, Cartan structure equations, and 3D covariant exterior differential; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $\mathcal{A} = \mathcal{A}_s\,ds + \mathcal{A}_q\,dq = d_B\ln\Phi'_{s,q;\tau}(u)$ be the exponential-family connection 1-form (0.3) and $\Omega_{\mathrm{Lie}}$ be the rank-$1$ curvature 2-form (0.4) of [`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md) Thm. II.1.*
1. **Exact operator commutators on $C^\infty(P_3)$:** *For every smooth $f(s, q, u)$ and every $(s, q) \in \mathbb{R} \times (0, 1)$ (including the smooth $s \to 0$ limits $\mathcal{A}_s(0, q, u) = \frac{1}{2}q(1-q)(\ln\wp)^2$, $\mathcal{A}_q(0, q, u) = \ln\wp$):*
   $$\bigl[D_{s,q;\,\tau}^{\mathrm{ell}},\, \partial_s\bigr] f = \mathcal{A}_s(s, q, u)\,D_{s,q;\,\tau}^{\mathrm{ell}} f, \qquad \bigl[D_{s,q;\,\tau}^{\mathrm{ell}},\, \partial_q\bigr] f = \mathcal{A}_q(s, q, u)\,D_{s,q;\,\tau}^{\mathrm{ell}} f. \tag{I.9}$$
   *Equivalently, with horizontal differential $d_B = ds\,\partial_s + dq\,\partial_q$ and horizontal covariant derivative $\nabla^{(k)} := d_B + k\,\mathcal{A}\wedge$ on weight-$k$ vertical densities (where $\omega$ has weight $+1$ and $D_{s,q;\tau}^{\mathrm{ell}}$ has weight $-1$):*
   $$\bigl[D_{s,q;\,\tau}^{\mathrm{ell}},\, d_B\bigr] = \mathcal{A}\,D_{s,q;\,\tau}^{\mathrm{ell}} \quad\Longleftrightarrow\quad \nabla^{(1)} \circ D_{s,q;\,\tau}^{\mathrm{ell}} = D_{s,q;\,\tau}^{\mathrm{ell}} \circ d_B. \tag{I.10}$$
2. **Cartan structure equations on $P_3$:** *In the adapted coframe $\{ds, dq, \omega\}$, the exterior differential $d = d_B + \omega\wedge D_{s,q;\tau}^{\mathrm{ell}}$ obeys:*
   $$d\omega = \mathcal{A} \wedge \omega, \qquad d_B\mathcal{A} = 0, \qquad d\mathcal{A} = -\Omega_{\mathrm{Lie}}, \tag{I.11}$$
   *with the Bianchi identity $0 = d^2\omega = (-\Omega_{\mathrm{Lie}})\wedge\omega - \mathcal{A}\wedge(\mathcal{A}\wedge\omega) = 0$ holding identically because $\Omega_{\mathrm{Lie}}\wedge\omega = 0$.*
3. **3D covariant exterior differential $d^{\mathcal{A}}_k$ and exact curvature square:** *For any weight $k \in \mathbb{R}$, define the **deformed 3D covariant exterior differential** on $\Omega^\bullet(P_3)$ by*
   $$d^{\mathcal{A}}_k := d + k\,\mathcal{A}\wedge = \nabla^{(k)} + \omega\wedge D_{s,q;\,\tau}^{\mathrm{ell}}. \tag{I.12}$$
   *Then:*
   - *Restricted to horizontal parameter directions (fixed $u$), $(\nabla^{(k)})^2 = k\,(d_B\mathcal{A})\wedge = 0$ is **flat** (matching Frobenius integrability $[\widehat{\partial}_s, \widehat{\partial}_q] = 0$ of [`suqrab_master_space.md`](./suqrab_master_space.md) Thm. IV.2).*
   - *On the full 3D bundle $P_3$ (coupling $(s, q)$ and $u$), $(d^{\mathcal{A}}_k)^2$ is **strictly controlled by the rank-$1$ curvature $\Omega_{\mathrm{Lie}}$**:*
     $$\bigl(d^{\mathcal{A}}_k\bigr)^2(\eta) = k\,(d\mathcal{A})\wedge\eta = -k\,\Omega_{\mathrm{Lie}}\wedge\eta \qquad \bigl(\forall\,\eta \in \Omega^\bullet(P_3)\bigr). \tag{I.13}$$
   - *In particular, for a scalar function $f(s, q, u)$ ($0$-form), $(d^{\mathcal{A}}_k)^2 f = 0$ holds identically on an open set **if and only if** $k = 0$ or $f \equiv 0$, and $(d^{\mathcal{A}}_k)^2 f$ degenerates precisely on the half-period wall $\{u = \omega_1\}$ ($\wp'(u) = 0$, where $\Omega_{\mathrm{Lie}} = 0$).*

*Proof.*
(1) Since $D_{s,q}^{\mathrm{ell}} = e^{-\psi}\partial_u$ with $\psi = \ln\Phi'_{s,q;\tau}(u)$, applying $[e^{-\psi}\partial_u, \partial_\alpha]f = e^{-\psi}\partial_u\partial_\alpha f - \partial_\alpha(e^{-\psi}\partial_u f) = (\partial_\alpha\psi) e^{-\psi}\partial_u f = \mathcal{A}_\alpha D_{s,q}^{\mathrm{ell}} f$ proves (I.9), and adding over $\alpha \in \{s, q\}$ gives (I.10).
(2) $d\omega = d(e^\psi du) = (d_B\psi)\wedge(e^\psi du) = \mathcal{A}\wedge\omega$. Since $\mathcal{A} = d_B\psi$, $d_B\mathcal{A} = d_B^2\psi = 0$, while the full exterior derivative is $d\mathcal{A} = \partial_u\mathcal{A}_s\,du\wedge ds + \partial_u\mathcal{A}_q\,du\wedge dq = -(\partial_u\mathcal{A}_s\,ds + \partial_u\mathcal{A}_q\,dq)\wedge du = -\Omega_{\mathrm{Lie}}$ (matching (0.4), where $\partial_u\mathcal{A}_s = p(1-p)\frac{\wp'}{\wp}\ln\wp$ and $\partial_u\mathcal{A}_q = \frac{p(1-p)}{q(1-q)}\frac{\wp'}{\wp}$).
(3) For any $p$-form $\eta \in \Omega^p(P_3)$,
$$(d^{\mathcal{A}}_k)^2\eta = (d + k\mathcal{A}\wedge)(d\eta + k\mathcal{A}\wedge\eta) = d^2\eta + k\,d\mathcal{A}\wedge\eta - k\,\mathcal{A}\wedge d\eta + k\,\mathcal{A}\wedge d\eta + k^2\,\mathcal{A}\wedge\mathcal{A}\wedge\eta = k\,(d\mathcal{A})\wedge\eta = -k\,\Omega_{\mathrm{Lie}}\wedge\eta.$$
(All identities (I.9)–(I.13) and $s \to 0$ limits are verified symbolically in `verify_differential_constructions_6d.py`, Checks `I.03–I.10`.) $\blacksquare$

---

## Part II — Exact Nonlinear PDEs, Spectral-Parameter Lax Triple & Modular Heat Hierarchy

We now derive the exact nonlinear PDEs obeyed by the 5D incidence hypersurface $\mathcal{H} \subset \mathcal{M}_6(\tau)$ across Strip 1, Strip 2, the $(s, q)$ deformation plane, and the modular direction $\tau$ of $\mathcal{M}_7 \to \mathcal{M}_{1,1}$.

### II.1 Universal Transport, Arrow–Pratt, Blaschke 3-Web, Abel-Web & Strip-2 Parameter-Free PDEs

Define the **elliptic Arrow–Pratt curvature** of $\Phi_{s,q;\tau}$:
$$\kappa_{s,q;\,\tau}(u) := -\frac{\Phi''_{s,q;\,\tau}(u)}{\Phi'_{s,q;\,\tau}(u)} = -\partial_u \ln F_{s,q}\bigl(\wp(u;\tau)\bigr) = -p_{s,q}\bigl(\wp(u;\tau)\bigr)\,\frac{\wp'(u;\tau)}{\wp(u;\tau)} = -\frac{q\,\wp(u)^{s-1}\,\wp'(u)}{(1-q) + q\,\wp(u)^s}. \tag{II.1}$$
Because $\wp'(u) < 0$ on $(0, \omega_1)$, $\wp'(\omega_1) = 0$, and $\wp'(u) > 0$ on $(\omega_1, 2\omega_1)$, $\kappa_{s,q;\tau}(u)$ is strictly positive on $(0, \omega_1)$, vanishes uniquely at $u = \omega_1$, and is strictly negative on $(\omega_1, 2\omega_1)$.

**Theorem II.1 (Universal Strip-1 and Strip-2 PDEs on $\mathcal{H}^{(1)}$ and $\mathcal{H}^{(2)}$; `[PROVED]`).**
*Fix $(s, q, \tau)$ with $\Phi'_{s,q;\tau} > 0$, and denote $Z_\alpha(x) := \frac{\partial_\alpha\Phi_{s,q;\tau}(x)}{\Phi'_{s,q;\tau}(x)}$ ($\alpha \in \{s, q\}$).*
1. **Strip 1 ($u(s, q, a, b) = A_{s,q;\tau}^{\mathrm{ell}}(a, b)$, $\Phi(u) = \Phi(a) + \Phi(b)$):**
   - *(1st-order linear transport):*
     $$\Phi'_{s,q;\,\tau}(b)\,u_a - \Phi'_{s,q;\,\tau}(a)\,u_b = 0 \qquad \bigl(\text{i.e., } (V_a - V_b) u = 0\bigr). \tag{II.2}$$
   - *(2nd-order Arrow–Pratt / Liouville-type PDE & sign flip at $u = \omega_1$):*
     $$u_{ab} = \kappa_{s,q;\,\tau}(u)\,u_a u_b, \qquad \frac{u_{aa}}{u_a} - \frac{u_{ab}}{u_b} = -\kappa_{s,q;\,\tau}(a), \qquad \frac{u_{bb}}{u_b} - \frac{u_{ab}}{u_a} = -\kappa_{s,q;\,\tau}(b). \tag{II.3}$$
     *In particular, $A_{s,q;\tau}^{\mathrm{ell}}$ is **strictly supermodular** ($u_{ab} > 0$) on $\{A(a, b) < \omega_1\}$, has **zero mixed Hessian** along the inflection locus $\{A(a, b) = \omega_1\}$, and is **strictly submodular** ($u_{ab} < 0$) on $\{A(a, b) > \omega_1\}$.*
   - *(Exact parameter-free 3rd-order Blaschke hexagonal 3-web & Abel-web PDEs):* *Eliminating $\Phi_{s,q;\tau}$ completely, EVERY Strip-1 operation across the entire 7D bundle $\mathcal{M}_7$ satisfies BOTH equivalent parameter-free 3rd-order PDEs:*
     $$\frac{\partial^2}{\partial a\,\partial b}\ln\!\left(\frac{u_a}{u_b}\right) = 0 \qquad\text{(Blaschke flat 3-web curvature } K_{\mathrm{web}} = 0\text{)}, \tag{II.4}$$
     $$u_b\,\frac{\partial}{\partial a}\!\left(\frac{u_{ab}}{u_a u_b}\right) - u_a\,\frac{\partial}{\partial b}\!\left(\frac{u_{ab}}{u_a u_b}\right) = 0 \qquad\text{(Abel-web condition } d\!\left(\tfrac{u_{ab}}{u_a u_b}\right)\wedge du = 0\text{)}. \tag{II.5}$$
     *Conversely, any $C^3$ function $u(a, b)$ with $u_a u_b \neq 0$ solving (II.4) (or equivalently (II.5)) is locally of the form $H(u) = F(a) + G(b)$ (Blaschke–Thomsen theorem); imposing commutativity $u(a, b) = u(b, a)$ and a neutral element $u(a, e) = a$ uniquely forces $u(a, b) = \Phi^{-1}(\Phi(a) + \Phi(b))$.*
   - *(Exact Monge–Ampère determinant):*
     $$u_{aa} u_{bb} - u_{ab}^2 = u_a u_b\Bigl[\kappa(a)\kappa(b) - \kappa(u)\bigl(\kappa(a)u_b + \kappa(b)u_a\bigr)\Bigr]. \tag{II.6}$$
2. **Strip 2 ($u(s, q, a, b) = M_{s,q;\tau}^{\mathrm{ell}}(a, b)$, $\Phi(u) = b\,\Phi(a)$):**
   - *(1st-order autonomous scaling ODE & Euler-homogeneity transport PDE):*
     $$b\,u_b = \frac{\Phi_{s,q;\,\tau}(u)}{\Phi'_{s,q;\,\tau}(u)} =: \sigma_{s,q;\,\tau}(u), \qquad \Phi_{s,q;\,\tau}(a)\,u_a - b\,\Phi'_{s,q;\,\tau}(a)\,u_b = 0. \tag{II.7}$$
   - *(2nd-order mixed PDE — exact $1/b$ shift relative to Strip 1):*
     $$u_{ab} = \frac{u_a}{b} + \kappa_{s,q;\,\tau}(u)\,u_a u_b. \tag{II.8}$$
   - *(Exact parameter-free 2nd-order PDE eliminating $\Phi_{s,q;\tau}$ completely!):* *In contrast to Strip 1 (where eliminating $\Phi$ requires 3rd order), EVERY Strip-2 operation across all of $\mathcal{M}_7$ satisfies the **2nd-order** parameter-free PDE*
     $$b\bigl(u_a u_{bb} - u_b u_{ab}\bigr) + u_a u_b = 0 \quad\Longleftrightarrow\quad \frac{\partial}{\partial b}\!\left(\frac{b\,u_b}{u_a}\right) = 0 \quad\Longleftrightarrow\quad \det\!\begin{pmatrix} v_a & v_t \\ v_{at} & v_{tt} \end{pmatrix} = 0 \;\;(t = \ln b,\ v(a,t)=u(a,e^t)). \tag{II.9}$$
3. **Exact $(s, q)$ quasilinear Lax-transport PDEs on $\mathcal{H}^{(1)}$ and $\mathcal{H}^{(2)}$:** *For $\alpha \in \{s, q\}$,*
   $$u_\alpha - Z_\alpha(a)\,u_a - Z_\alpha(b)\,u_b = -Z_\alpha(u) \quad\text{on }\mathcal{H}^{(1)}, \qquad u_\alpha - Z_\alpha(a)\,u_a = -Z_\alpha(u) \quad\text{on }\mathcal{H}^{(2)}. \tag{II.10}$$

*Proof.*
(1) From $\Phi(u) = \Phi(a) + \Phi(b)$, $u_a = \Phi'(a)/\Phi'(u)$ and $u_b = \Phi'(b)/\Phi'(u)$, giving (II.2) and $\ln(u_a/u_b) = \ln\Phi'(a) - \ln\Phi'(b)$, whose mixed partial $\partial_a\partial_b$ vanishes identically (II.4). Differentiating $u_a = \Phi'(a)/\Phi'(u)$ in $b$ yields $u_{ab} = -\frac{\Phi'(a)\Phi''(u)}{\Phi'(u)^2}u_b = \kappa(u) u_a u_b$; since $u_{ab}/(u_a u_b) = \kappa(u)$ depends solely on $u$, $d(\frac{u_{ab}}{u_a u_b})\wedge du = 0$ gives (II.5). Differentiating $u_a$ in $a$ gives $u_{aa} = \frac{\Phi''(a)}{\Phi'(u)} + \kappa(u)u_a^2 = -\kappa(a)u_a + \kappa(u)u_a^2$, yielding the rest of (II.3) and (II.6). For the converse of (II.5): $K := u_{ab}/(u_a u_b) = \kappa(u) \implies \partial_b\ln u_a = \kappa(u) u_b = \partial_b\psi(u)$ (with $\psi' = \kappa$), so $e^{-\psi(u)} u_a = f(a)$, hence $H(u) = F(a) + G(b)$ where $H' = e^{-\psi}$, $F' = f$.

(2) From $\Phi(u) = b\Phi(a)$, $u_a = b\Phi'(a)/\Phi'(u)$ and $u_b = \Phi(a)/\Phi'(u) = \Phi(u)/(b\Phi'(u))$, giving (II.7). Differentiating $u_a$ in $b$ yields $u_{ab} = \frac{\Phi'(a)}{\Phi'(u)} - \frac{b\Phi'(a)\Phi''(u)}{\Phi'(u)^2}u_b = \frac{u_a}{b} + \kappa(u)u_a u_b$ (II.8). Since $\frac{b u_b}{u_a} = \frac{\Phi(a)}{\Phi'(a)}$ is independent of $b$, taking $\partial_b$ proves (II.9) identically.

(3) Immediate from [`suqrab_master_space.md`](./suqrab_master_space.md) Thm. IV.1 eqs. (IV.3)–(IV.4) upon substituting $\partial_\alpha\Phi(x) = Z_\alpha(x)\Phi'(x)$ and $u_a = \Phi'(a)/\Phi'(u)$ (resp. $b\Phi'(a)/\Phi'(u)$). (All identities (II.1)–(II.9) are verified symbolically in `verify_differential_constructions_6d.py`, Checks `II.01–II.08`.) $\blacksquare$

---

### II.2 Exact $2 \times 2$ $\mathfrak{sl}_2(\mathbb{R})$ Spectral-Parameter Zero-Curvature Lax Triple

We now prove that the $(s, q, u)$ generator geometry — and its pullback onto $\mathcal{H}^{(1)}, \mathcal{H}^{(2)}$ — carries an exact **$2 \times 2$ $\mathfrak{sl}_2(\mathbb{R})$ spectral-parameter zero-curvature Lax representation** directly linking the Lax velocity $Z_\alpha = \partial_\alpha\Phi/\Phi'$, the connection $\mathcal{A}_\alpha$, and the Schwarzian Schrödinger potential $V_{\mathrm{eff}} = -\frac{1}{2}S(\Phi)$ of Part III.

**Theorem II.2 (Exact $\mathfrak{sl}_2(\mathbb{R})$ spectral-parameter zero-curvature Lax triple & Virasoro/KdV coadjoint flow; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $\Phi(s, q, u) := \Phi_{s,q;\tau}(u)$ with $\Phi' = \partial_u\Phi > 0$, Lax velocities $Z_\alpha := \partial_\alpha\Phi/\Phi'$ ($\alpha \in \{s, q\}$), and Schwarzian potential $V_{\mathrm{eff}} := -\frac{1}{2}S(\Phi) = \frac{3}{4}(\Phi''/\Phi')^2 - \frac{1}{2}\Phi'''/\Phi'$. For every spectral parameter $\lambda \in \mathbb{C}$, define the three traceless $\mathfrak{sl}_2(\mathbb{R})$ Lax matrices:*
$$L_u(\lambda) := \begin{pmatrix} 0 & 1 \\ V_{\mathrm{eff}} + \lambda(\Phi')^2 & 0 \end{pmatrix}, \qquad L_\alpha(\lambda) := \begin{pmatrix} -\frac{1}{2} Z_\alpha' & Z_\alpha \\ Z_\alpha\bigl(V_{\mathrm{eff}} + \lambda(\Phi')^2\bigr) - \frac{1}{2} Z_\alpha'' & \frac{1}{2} Z_\alpha' \end{pmatrix} \qquad (\alpha \in \{s, q\}). \tag{II.11}$$
1. **Exact spectral-parameter fundamental frame:** *The unimodular fundamental matrix ($\det M_\lambda \equiv 1$)*
   $$M_\lambda(s, q, u) := \begin{pmatrix} (\Phi')^{-1/2} & 0 \\ -\frac{1}{2}(\Phi')^{-3/2}\Phi'' & (\Phi')^{1/2} \end{pmatrix}\exp\!\left(\Phi(s, q, u)\begin{pmatrix} 0 & 1 \\ \lambda & 0 \end{pmatrix}\right) \in \mathrm{SL}_2(\mathbb{C}) \tag{II.12}$$
   *satisfies the simultaneous linear system $\partial_u M_\lambda = L_u(\lambda) M_\lambda$, $\partial_s M_\lambda = L_s(\lambda) M_\lambda$, $\partial_q M_\lambda = L_q(\lambda) M_\lambda$ identically for all $\lambda \in \mathbb{C}$.*
2. **Exact triple zero-curvature system (all $\lambda \in \mathbb{C}$):** *Setting $\mathcal{L}_\mu(\lambda) := -L_\mu(\lambda)$ (so $(\partial_\mu + \mathcal{L}_\mu(\lambda)) M_\lambda = 0$), ALL THREE compatibility conditions hold identically:*
   $$\partial_\mu L_\nu(\lambda) - \partial_\nu L_\mu(\lambda) - \bigl[L_\mu(\lambda),\, L_\nu(\lambda)\bigr] = 0 \quad\Longleftrightarrow\quad \partial_\mu \mathcal{L}_\nu(\lambda) - \partial_\nu \mathcal{L}_\mu(\lambda) + \bigl[\mathcal{L}_\mu(\lambda),\, \mathcal{L}_\nu(\lambda)\bigr] = 0 \tag{II.13}$$
   *for every pair $(\mu, \nu) \in \{(s, u), (q, u), (s, q)\}$.*
3. **Virasoro / KdV coadjoint evolution of $V_{\mathrm{eff}}$:** *Extracting the $\lambda^0$ and $\lambda^1$ coefficients of the $(2, 1)$ entry of $\partial_\alpha L_u(\lambda) - \partial_u L_\alpha(\lambda) - [L_\alpha(\lambda), L_u(\lambda)] = 0$ yields BOTH:*
   - *at $\lambda^1$:* $\partial_\alpha\ln\Phi' = Z_\alpha' + \frac{\Phi''}{\Phi'}Z_\alpha = \mathcal{A}_\alpha$ (the exact connection identity);
   - *at $\lambda^0$:* *the exact **3rd-order KdV / Virasoro coadjoint operator** evolution of $V_{\mathrm{eff}}(u; s, q, \tau)$:*
     $$\partial_\alpha V_{\mathrm{eff}} = -\frac{1}{2}\,Z_\alpha''' + 2 V_{\mathrm{eff}}\,Z_\alpha' + V_{\mathrm{eff}}'\,Z_\alpha = \mathcal{D}_{\mathrm{KdV}}[Z_\alpha] \qquad (\alpha \in \{s, q\}). \tag{II.14}$$
4. **Universal pulled-back $(s, q)$ zero-curvature on $\mathcal{H}^{(1)}$ and $\mathcal{H}^{(2)}$:** *For ANY smooth graph $u = U(s, q)$ (in particular $U(s, q) = A_{s,q;\tau}^{\mathrm{ell}}(a_0, b_0)$ on $\mathcal{H}^{(1)}$ or $M_{s,q;\tau}^{\mathrm{ell}}(a_0, b_0)$ on $\mathcal{H}^{(2)}$), the pulled-back Lax matrices $\widetilde{L}_\alpha(\lambda) := \bigl(L_\alpha(\lambda) + U_\alpha\,L_u(\lambda)\bigr)\big|_{u = U(s,q)}$ ($\alpha \in \{s, q\}$) satisfy the exact $(s, q)$ zero-curvature equation*
   $$\partial_s \widetilde{L}_q(\lambda) - \partial_q \widetilde{L}_s(\lambda) - \bigl[\widetilde{L}_s(\lambda),\, \widetilde{L}_q(\lambda)\bigr] = 0 \qquad (\forall\,\lambda \in \mathbb{C}). \tag{II.15}$$

*Proof.*
(1) Write $G := \begin{pmatrix} (\Phi')^{-1/2} & 0 \\ -\frac{1}{2}(\Phi')^{-3/2}\Phi'' & (\Phi')^{1/2} \end{pmatrix} \in \mathrm{SL}_2(\mathbb{R})$ and $E_\lambda(\Phi) := \exp(\Phi J_\lambda)$ with $J_\lambda = \begin{pmatrix} 0 & 1 \\ \lambda & 0 \end{pmatrix}$. Direct differentiation gives $(\partial_u G + \Phi' G J_\lambda) G^{-1} = L_u(\lambda)$, and for $\alpha \in \{s, q\}$, using $\partial_\alpha\Phi = Z_\alpha \Phi'$ and $\partial_\alpha\ln\Phi' = Z_\alpha' + \frac{\Phi''}{\Phi'}Z_\alpha$, direct computation gives $(\partial_\alpha G + (\partial_\alpha\Phi) G J_\lambda) G^{-1} = L_\alpha(\lambda)$.
(2)–(3) Since $L_\mu(\lambda) = (\partial_\mu M_\lambda) M_\lambda^{-1}$, equality of mixed partials $\partial_\mu\partial_\nu M_\lambda = \partial_\nu\partial_\mu M_\lambda$ immediately implies (II.13); expanding the $(2, 1)$ entry of the $(\alpha, u)$ zero-curvature equation in powers of $\lambda$ gives (II.14) (verified directly in `SymPy` for arbitrary $\Phi(s, q, u)$ and symbolic $\lambda$ without using $M_\lambda$, Checks `II.09–II.12`).
(4) With total derivatives $D_\alpha := \partial_\alpha + U_\alpha\partial_u$, algebraic expansion gives the exact decomposition
$$D_s\widetilde{L}_q - D_q\widetilde{L}_s - [\widetilde{L}_s, \widetilde{L}_q] = (\partial_s L_q - \partial_q L_s - [L_s, L_q]) + U_q(\partial_s L_u - \partial_u L_s - [L_s, L_u]) - U_s(\partial_q L_u - \partial_u L_q - [L_q, L_u]) \equiv 0$$
(verified symbolically in Check `II.13`). $\blacksquare$

*Epistemic note on gauge structure:* Notice that the factorization $M_\lambda = G\,E_\lambda(\Phi)$ reveals transparently why (II.13) holds for every smooth family $\Phi(s, q, u)$: the Liouville gauge matrix $G$ rectifies the spatial Schrödinger operator $-\partial_u^2 + V_{\mathrm{eff}} + \lambda(\Phi')^2$ to the constant-coefficient system $\partial_v^2 - \lambda$ in $v = \Phi(s, q, u)$, so $(L_s, L_q)$ acts as an exact Virasoro/diffeomorphism gauge flow on the coadjoint orbit of $V_{\mathrm{eff}} = -\frac{1}{2}S(\Phi)$. Moreover, on $\mathcal{H}^{(1)}$, the rectified monodromy factor satisfies the exact group homomorphism $E_\lambda(\Phi(A_{s,q}(a,b))) = E_\lambda(\Phi(a))\,E_\lambda(\Phi(b))$.

---

### II.3 Exact Weierstrass Modular Heat PDE, $q$-Deformed Modular Burgers PDE & $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}$ on $\mathcal{M}_7$

On the 7D modular bundle $\mathcal{M}_7 \to \mathcal{M}_{1,1}$, fix the real half-period $\omega_1 > 0$ and vary $\tau = \omega_3/\omega_1 \in \mathbb{H}$ (so $\Lambda = 2\omega_1(\mathbb{Z} + \tau\mathbb{Z})$).

**Theorem II.3 (Exact Weierstrass modular heat PDEs, $q$-Burgers PDE for $\Phi_{1,q;\tau}^{\mathrm{orig}}$, and modular flow $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}$; `[PROVED]`, `[NUMERICAL]` to 28–37 digits).**
*For fixed $\omega_1 > 0$, $\tau \in \mathbb{H}$, and $u \in \mathbb{C} \setminus \Lambda$:*
1. **Exact Weierstrass modular heat equations:**
   $$\frac{i\pi}{\omega_1^2}\,\partial_\tau \zeta(u;\tau) = -\wp'(u;\tau) - 2\left(\zeta(u;\tau) - \frac{\eta_1}{\omega_1}u\right)\wp(u;\tau) - 2\frac{\eta_1}{\omega_1}\,\zeta(u;\tau) + \frac{g_2(\tau)}{6}\,u, \tag{II.16}$$
   $$\frac{i\pi}{\omega_1^2}\,\partial_\tau \wp(u;\tau) = 2\left(\zeta(u;\tau) - \frac{\eta_1}{\omega_1}u\right)\wp'(u;\tau) + 4\,\wp(u;\tau)^2 - 4\frac{\eta_1}{\omega_1}\,\wp(u;\tau) - \frac{2}{3}\,g_2(\tau). \tag{II.17}$$
   *(With Ramanujan's modular ODE $\frac{i\pi}{\omega_1^2}\frac{\partial_\tau\eta_1}{\omega_1} = \frac{g_2}{6} - 2\frac{\eta_1^2}{\omega_1^2}$, equivalent to $\frac{1}{2\pi i}\partial_\tau E_2 = \frac{E_2^2 - E_4}{12}$.)*
2. **Exact $q$-deformed modular viscous Burgers PDE for $\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = (1-q)u - q\zeta(u;\tau)$:** *For every $q \in (0, 1]$, $\Phi(u, \tau) := \Phi_{1,q;\tau}^{\mathrm{orig}}(u)$ satisfies the closed nonlinear parabolic PDE*
   $$\frac{i\pi}{\omega_1^2}\,\partial_\tau \Phi = \Phi'' + \frac{2}{q}\left((1-q)u - \Phi - q\frac{\eta_1}{\omega_1}u\right)\bigl(\Phi' - (1-q)\bigr) + 2\frac{\eta_1}{\omega_1}\bigl((1-q)u - \Phi\bigr) - \frac{q\,g_2(\tau)}{6}\,u. \tag{II.18}$$
   *At $q = 1$ ($\Phi = -\zeta$), (II.18) reduces to the **exact modular viscous Burgers equation with quasi-modular drift** (the Cole–Hopf image of the Jacobi heat equation $\frac{i\pi}{\omega_1^2}\partial_\tau\theta_1 = \partial_u^2\theta_1$):*
   $$\frac{i\pi}{\omega_1^2}\,\partial_\tau \Phi = \Phi'' - 2\Phi\Phi' - 2\frac{\eta_1}{\omega_1}\bigl(u\Phi' + \Phi\bigr) - \frac{g_2(\tau)}{6}\,u. \tag{II.19}$$
3. **Exact modular evolution on $\mathcal{M}_7$ for general $(s, q)$ and Strip 1 at $s = 1$:** *For arbitrary $(s, q)$,*
   $$\frac{i\pi}{\omega_1^2}\,\partial_\tau \Phi'_{s,q;\,\tau}(u) = F'_{s,q}\bigl(\wp(u;\tau)\bigr)\left[2\left(\zeta(u) - \frac{\eta_1}{\omega_1}u\right)\wp'(u) + 4\wp(u)^2 - 4\frac{\eta_1}{\omega_1}\wp(u) - \frac{2}{3}g_2(\tau)\right], \tag{II.20}$$
   *and on the $s = 1$ origin-gauge Strip-1 hypersurface $u = A_{1,q;\tau}^{\mathrm{ell}}(a, b)$:*
   $$\partial_\tau A_{1,q;\,\tau}^{\mathrm{ell}}(a, b) = \frac{\partial_\tau\Phi_{1,q;\,\tau}^{\mathrm{orig}}(a) + \partial_\tau\Phi_{1,q;\,\tau}^{\mathrm{orig}}(b) - \partial_\tau\Phi_{1,q;\,\tau}^{\mathrm{orig}}(u)}{(1 - q) + q\,\wp(u;\tau)}, \tag{II.21}$$
   *where $\partial_\tau\Phi_{1,q;\tau}^{\mathrm{orig}}(x) = -q\,\partial_\tau\zeta(x;\tau)$ is evaluated in closed algebraic form via (II.16).*

*Proof.*
Let $q_{\mathrm{jac}} = e^{i\pi\tau}$ and $z = \frac{\pi u}{2\omega_1}$. Since $\theta_1(z|\tau) = 2\sum_{n\ge 0}(-1)^n q_{\mathrm{jac}}^{(n+1/2)^2}\sin((2n+1)z)$, termwise differentiation gives $\partial_\tau\theta_1(z|\tau) = -\frac{i\pi}{4}\partial_z^2\theta_1(z|\tau) = \frac{\omega_1^2}{i\pi}\partial_u^2\theta_1(\frac{\pi u}{2\omega_1}|\tau)$. Setting $h(u, \tau) := \ln\theta_1(\frac{\pi u}{2\omega_1}|\tau)$ gives $\frac{i\pi}{\omega_1^2}\partial_\tau h = h_{uu} + h_u^2$, hence
$$\frac{i\pi}{\omega_1^2}\,\partial_\tau h_u = h_{uuu} + 2 h_u h_{uu}.$$
By the Weierstrass–Jacobi identity $\zeta(u) = \frac{\eta_1}{\omega_1}u + h_u$, we have $h_u = \zeta(u) - \frac{\eta_1}{\omega_1}u$, $h_{uu} = -\wp(u) - \frac{\eta_1}{\omega_1}$, and $h_{uuu} = -\wp'(u)$. Substituting yields
$$\frac{i\pi}{\omega_1^2}\,\partial_\tau\left(\zeta(u) - \frac{\eta_1}{\omega_1}u\right) = -\wp'(u) - 2\left(\zeta(u) - \frac{\eta_1}{\omega_1}u\right)\left(\wp(u) + \frac{\eta_1}{\omega_1}\right).$$
Expanding both sides as $u \to 0$ using $\zeta(u) = u^{-1} - \frac{g_2}{60}u^3 + O(u^5)$, $\wp(u) = u^{-2} + \frac{g_2}{20}u^2 + O(u^4)$, and $\wp'(u) = -2u^{-3} + \frac{g_2}{10}u + O(u^3)$ cancels all singular terms and matches the $O(u)$ coefficient as $-\frac{i\pi}{\omega_1^2}\frac{\partial_\tau\eta_1}{\omega_1} = \frac{2\eta_1^2}{\omega_1^2} - \frac{g_2}{6}$. Adding $\frac{i\pi}{\omega_1^2}\frac{\partial_\tau\eta_1}{\omega_1}u$ cancels the $\eta_1^2 u$ term identically and proves (II.16). Taking $-\partial_u$ of (II.16) and substituting $\wp'' = 6\wp^2 - \frac{g_2}{2}$ proves (II.17). Substituting $q\wp'' = \Phi'''$, $q\wp' = \Phi''$, $q\wp = \Phi' - (1-q)$, $q\zeta = (1-q)u - \Phi$ into $\partial_\tau\Phi = -q\partial_\tau\zeta$ gives (II.18)–(II.19); (II.20)–(II.21) follow immediately by the chain rule and implicit differentiation of $\Phi(u) = \Phi(a) + \Phi(b)$. $\blacksquare$

*Numerical verification (`verify_differential_constructions_6d.py`, Checks `II.14–II.17`, 35-digit `mpmath`):*
- On rectangular $\tau = 1.3i$ ($\omega_1 = 1$, $u = 0.65$) and rhombic $\tau = \frac{1}{2} + 0.9i$ ($\omega_1 = 1.2$, $u = 0.72$): (II.16) holds to **$8.82\times 10^{-37}$** and **$2.76\times 10^{-28}$**, (II.17) to **$2.51\times 10^{-28}$** and **$3.37\times 10^{-28}$**, and (II.18) to **$2.88\times 10^{-37}$** and **$1.03\times 10^{-36}$**.
- At $\tau = 1.3i$, $q = 0.45$, $(a, b) = (0.6, 0.85)$: the analytical modular velocity $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}(a, b)$ in (II.21) matches 4th-order central differences in $\tau$ to **$2.60 \times 10^{-29}$**.

---

## Part III — 6D Sturm–Liouville, Darboux & Schwarzian Schrödinger Operators (Flagship)

### III.1 Pullback Laplace–Beltrami Operator, Schwarzian Potential & Darboux / SUSY Factorization

On the real branch $I = (0, 2\omega_1)$ (or $E_\tau(\mathbb{R})^\circ$ in the compact phase), the canonical 1D pullback metric $g_{s,q;\tau} := (\Phi'_{s,q;\tau}(u))^2\,du^2$ has volume density $d\mu_{s,q;\tau} = \Phi'_{s,q;\tau}(u)\,du = \omega_{s,q;\tau}$ and exact Laplace–Beltrami operator
$$\Delta_{s,q;\,\tau} := \frac{1}{\Phi'_{s,q;\,\tau}(u)}\,\partial_u\!\left(\frac{1}{\Phi'_{s,q;\,\tau}(u)}\,\partial_u\right) = \bigl(D_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^2 = \bigl(V_{s,q;\,\tau}^{\mathrm{ell}}\bigr)^2. \tag{III.1}$$
Recall the **Schwarzian derivative** $S(\Phi) := \frac{\Phi'''}{\Phi'} - \frac{3}{2}\left(\frac{\Phi''}{\Phi'}\right)^2$.

**Theorem III.1 (Liouville intertwining, Schwarzian Schrödinger potential, and exact Darboux / SUSY factorization; `[PROVED]`, compact $\mathbb{S}^1$ isospectrality `[NUMERICAL]` to $10^{-11}$).**
*Fix $(s, q, \tau)$ with $\Phi' := \Phi'_{s,q;\tau}(u) > 0$, and define the **superpotential** and **effective Schwarzian potential**:*
$$W_{s,q;\,\tau}(u) := -\frac{1}{2}\,\frac{\Phi''_{s,q;\,\tau}(u)}{\Phi'_{s,q;\,\tau}(u)} = \frac{1}{2}\,\kappa_{s,q;\,\tau}(u) = -\frac{1}{2}\,p_{s,q}\bigl(\wp(u;\tau)\bigr)\,\frac{\wp'(u;\tau)}{\wp(u;\tau)}, \tag{III.2}$$
$$V_{\mathrm{eff}}(u; s, q, \tau) := -\frac{1}{2}\,S(\Phi_{s,q;\,\tau})(u) = \frac{3}{4}\left(\frac{\Phi''}{\Phi'}\right)^2 - \frac{1}{2}\frac{\Phi'''}{\Phi'} = W_{s,q;\,\tau}(u)^2 + W'_{s,q;\,\tau}(u). \tag{III.3}$$
1. **Exact Liouville intertwining with $-\Delta_{s,q;\tau}$:** *Under $\phi(u) = (\Phi'(u))^{1/2}\psi(u)$, the flat-measure Euclidean Schrödinger operator $H_{\mathrm{eff}} := -\partial_u^2 + V_{\mathrm{eff}}(u; s, q, \tau)$ on $L^2(I, du)$ satisfies the exact operator intertwining identity*
   $$H_{\mathrm{eff}} = (\Phi')^{3/2} \circ \bigl(-\Delta_{s,q;\,\tau}\bigr) \circ (\Phi')^{1/2}, \tag{III.4}$$
   *transforming the Sturm–Liouville eigenvalue problem $-\Delta_{s,q;\tau}\phi = \lambda\phi$ identically into the weighted Schrödinger equation*
   $$\Bigl(-\partial_u^2 + V_{\mathrm{eff}}(u; s, q, \tau)\Bigr)\psi = \lambda\,\bigl(\Phi'_{s,q;\,\tau}(u)\bigr)^2\,\psi. \tag{III.5}$$
2. **Exact Darboux / supersymmetric factorization:** *With first-order ladder operators on $L^2(I, du)$*
   $$A := \partial_u - W_{s,q;\,\tau}(u) = (\Phi')^{-1/2}\partial_u(\Phi')^{1/2}, \qquad A^\dagger := -\partial_u - W_{s,q;\,\tau}(u) = -(\Phi')^{1/2}\partial_u(\Phi')^{-1/2}, \tag{III.6}$$
   *the Hamiltonian $H_{\mathrm{eff}}$ and its **Darboux / SUSY partner** $H_+ := A A^\dagger$ factorize exactly as*
   $$H_{\mathrm{eff}} = A^\dagger A = -\partial_u^2 + W^2 + W', \qquad H_+ = A A^\dagger = -\partial_u^2 + V_+(u; s, q, \tau), \tag{III.7}$$
   *where*
   $$V_+(u; s, q, \tau) := W^2 - W' = \frac{1}{2}\frac{\Phi'''}{\Phi'} - \frac{1}{4}\left(\frac{\Phi''}{\Phi'}\right)^2 = V_{\mathrm{eff}}\!\left(u;\, (\Phi')^{-1}\right) \tag{III.8}$$
   *is the Schwarzian potential of the **inverse-density** generator $\widetilde{\Phi}' := 1/\Phi'$. In particular:*
   - *On the $s = 0$ slice ($\Phi'_{0,q} = \wp^q$), $W_{0,q} = -W_{0,-q}$, so the **Darboux / SUSY involution acts identically as the reflection $q \mapsto -q$**:*
     $$V_+(u; 0, q, \tau) = V_{\mathrm{eff}}(u; 0, -q, \tau) \qquad (\forall\,q \in \mathbb{R}). \tag{III.9}$$
   - *Both operators are positive semi-definite ($H_{\mathrm{eff}} \ge 0$, $H_+ \ge 0$) with explicit zero-energy modes $\psi_-^{(0)} = (\Phi')^{-1/2} \in \ker A$ and $\psi_+^{(0)} = (\Phi')^{+1/2} \in \ker A^\dagger$ (together with the second linearly independent zero-mode $\psi_-^{(1)} = (\Phi')^{-1/2}\Phi$ of $H_{\mathrm{eff}}$).*
   - *In the **compact $\mathbb{S}^1$-phase ($s < 0$)**, BOTH $\psi_-^{(0)} = (\Phi')^{-1/2}$ and $\psi_+^{(0)} = (\Phi')^{+1/2}$ are smooth, strictly positive, $2\omega_1$-periodic normalizable ground states on $L^2(E_\tau(\mathbb{R})^\circ, du)$ (unbroken supersymmetry with Witten index $\Delta_W = 0$), and $A, A^\dagger$ intertwine $H_{\mathrm{eff}}$ and $H_+$ **strictly isospectrally** on the entire discrete spectrum $\sigma(H_{\mathrm{eff}}) = \sigma(H_+) = \{0 = E_0 < E_1 \le E_2 \le \cdots\}$!*

*Proof.*
(1) Setting $\phi = (\Phi')^{1/2}\psi$, direct differentiation yields $\frac{\phi'}{\Phi'} = (\Phi')^{-1/2}\psi' + \frac{1}{2}(\Phi')^{-3/2}\Phi''\psi$, and differentiating again cancels the $\psi'$-terms identically:
$$\left(\frac{\phi'}{\Phi'}\right)' = (\Phi')^{-1/2}\left[\psi'' + \left(\frac{1}{2}\frac{\Phi'''}{\Phi'} - \frac{3}{4}\left(\frac{\Phi''}{\Phi'}\right)^2\right)\psi\right] = -(\Phi')^{-1/2} H_{\mathrm{eff}}\psi.$$
Multiplying by $-(\Phi')^{1/2}$ gives (III.4)–(III.5).
(2) Direct expansion gives $(-\partial_u - W)(\partial_u - W) = -\partial_u^2 + W^2 + W'$ and $(\partial_u - W)(-\partial_u - W) = -\partial_u^2 + W^2 - W'$; substituting $W = -\frac{1}{2}\Phi''/\Phi'$ gives $W^2 + W' = \frac{1}{4}(\Phi''/\Phi')^2 - \frac{1}{2}\frac{\Phi'''}{\Phi'} + \frac{1}{2}(\Phi''/\Phi')^2 = V_{\mathrm{eff}}$. Replacing $\Phi' \mapsto (\Phi')^{-1}$ flips $W \mapsto -W$ and hence $W^2 + W' \mapsto W^2 - W'$, proving (III.8) and (III.9). For $s < 0$ and $q \in (0, 1)$, $\Phi'_{s,q;\tau}$ is smooth, strictly positive, and $2\omega_1$-periodic on $\mathbb{R}$, so $A, A^\dagger$ preserve $H^1(E_\tau(\mathbb{R})^\circ)$, $\psi_\pm^{(0)} \in C^\infty(E_\tau(\mathbb{R})^\circ)$ satisfy $A\psi_-^{(0)} = 0$ and $A^\dagger\psi_+^{(0)} = 0$, and for every $E > 0$, $\psi \mapsto E^{-1/2} A\psi$ is a unitary bijection between $\ker(H_{\mathrm{eff}} - E)$ and $\ker(H_+ - E)$ (with inverse $E^{-1/2}A^\dagger$). (All algebraic identities verified in Checks `III.01–III.03, III.05`; compact-phase periodic isospectrality verified via $160$-mode Fourier spectral diagonalization at $s = -1, q = \frac{1}{2}, \tau = i$ in Check `III.13`: $E_0^- = -8.88\times 10^{-12}$, $E_0^+ = -6.24\times 10^{-12}$, $\max_{0 \le k \le 11}|E_k^- - E_k^+| = 9.35\times 10^{-12}$.) $\blacksquare$

---

### III.2 Master Formula for $V_{\mathrm{eff}}(u; s, q, \tau)$ and Complete Finite-Gap Lamé / Darboux–Treibich–Verdier Classification

Evaluating $V_{\mathrm{eff}}(u; s, q, \tau) = W^2 + W'$ via the Weierstrass ODEs $\wp'^2 = 4\wp^3 - g_2\wp - g_3$ and $\wp'' = 6\wp^2 - \frac{g_2}{2}$ reveals an extraordinarily clean **master formula** governed by the exponential-family probability $p_{s,q}(\wp)$, together with a rich hierarchy of exact **classical finite-gap Lamé and Darboux–Treibich–Verdier (DTV) Schrödinger potentials** occurring precisely at the 2-torsion walls and CM loci ($j = 1728$ and $j = 0$)!

**Theorem III.2 (Master Schwarzian potential formula, $s = -\frac{1}{2}$ linearity, and exact finite-gap Lamé / DTV classification; `[PROVED]` + `[PROVED (computer-assisted)]`, Eisenstein 3-isogeny `[NUMERICAL]` to 35 digits).**
1. **Universal Master Formula for ALL $(s, q, \tau)$ (`[PROVED]` + Check `III.06`):** *Set $p := p_{s,q}(\wp(u)) = \frac{q\wp(u)^s}{(1-q) + q\wp(u)^s}$ (with $p \equiv q$ at $s = 0$). For every $(s, q) \in \mathbb{R}^2$ and every smooth elliptic curve $(g_2, g_3)$:*
   $$V_{\mathrm{eff}}(u; s, q, \tau) = (2s + 1)\,p(p - 1)\,\wp(u) - \frac{p\bigl(p + 1 - 2s(1 - p)\bigr)\,g_2}{4\,\wp(u)} - \frac{p\bigl(p + 2 - 2s(1 - p)\bigr)\,g_3}{4\,\wp(u)^2}. \tag{III.10}$$
   - ***Exact $s = -\frac{1}{2}$ quadratic cancellation (`[PROVED]` + Check `III.09c`):*** *Along the line $s = -\frac{1}{2}$, BOTH the $\wp(u)$ term AND every $p^2$-term cancel identically across all $(q, g_2, g_3)$, leaving the purely $p$-linear potential*
     $$V_{\mathrm{eff}}\!\left(u;\, -\tfrac{1}{2}, q, \tau\right) = -p_{-1/2, q}(\wp(u))\left(\frac{g_2}{2\,\wp(u)} + \frac{3\,g_3}{4\,\wp(u)^2}\right)$$
     *(which reduces on $j = 1728$ ($g_3 = 0$) to $2 p_{-1/2, q}(\wp(u))\,\wp(u + \omega_2)$, and in the cuspidal limit $g_2 = g_3 = 0$ vanishes identically: $S(\Phi_{s,q;\mathrm{cusp}})(u) = 2(2s+1)p(1-p)u^{-2}$ flips sign exactly at $s = -\frac{1}{2}$).*
2. **Exact $s = 0$ slice ($\Phi'_{0,q} = \wp^q$, $p \equiv q$) & CM Finite-Gap Reductions (`[PROVED]` + Checks `III.04, III.11–III.12`):**
   $$V_{\mathrm{eff}}(u; 0, q, \tau) = q(q - 1)\,\wp(u) - \frac{q(q + 1)\,g_2}{4\,\wp(u)} - \frac{q(q + 2)\,g_3}{4\,\wp(u)^2}. \tag{III.11}$$
   - ***Generic curves ($g_2 g_3 \neq 0$):*** *Reduces to a classical Lamé potential solely at the trivial free-particle point $q = 0$ ($V_{\mathrm{eff}} \equiv 0$).*
   - ***Lemniscatic / rotated-square CM locus ($j = 1728$, $g_3 = 0$, $e_2 = 0$):*** *By the half-period shift identity $-\frac{g_2}{4\wp(u)} = \wp(u + \omega_2)$, for EVERY $q \in \mathbb{R}$, $V_{\mathrm{eff}}$ is an **exact 2-pole Darboux–Treibich–Verdier potential**:*
     $$V_{\mathrm{eff}}(u; 0, q, \tau_{j=1728}) = q(q - 1)\,\wp(u) + q(q + 1)\,\wp(u + \omega_2). \tag{III.12}$$
     *Consequently, **EVERY integer $q = n \in \mathbb{Z}$ yields an algebraically integrable finite-gap DTV Schrödinger operator** $(\ell_0, \ell_2) = (|n|-\frac{1+\operatorname{sgn} n}{2},\; |n|-\frac{1-\operatorname{sgn} n}{2})$! In particular:*
     - **$q = -1$:** $V_{\mathrm{eff}} = 2\,\wp(u)$ — **exact classical 1-gap Lamé potential!**
     - **$q = +1$:** $V_{\mathrm{eff}} = 2\,\wp(u + \omega_2)$ — **exact shifted 1-gap Lamé potential** (the Darboux partner of $q = -1$ via (III.9)!).
     - *The three lemniscatic CM $\mathfrak{sl}_2(\mathbb{R})$ islands $\mathrm{L1} = \{-\frac{1}{2}, \frac{1}{2}\}, \mathrm{L2} = \{-\frac{3}{2}, \frac{1}{2}\}, \mathrm{L3} = \{-\frac{1}{2}, \frac{3}{2}\}$ give half-integer DTV potentials ($\ell \in \mathbb{Z} + \frac{1}{2}$): e.g. $q = \pm\frac{1}{2}$ gives $-\frac{1}{4}\wp(u) + \frac{3}{4}\wp(u+\omega_2)$ and $\frac{3}{4}\wp(u) - \frac{1}{4}\wp(u+\omega_2)$.*
   - ***Eisenstein CM locus ($j = 0$, $g_2 = 0$, $g_3 \neq 0$, zeros $Z = \{\pm u_0\}$ with $u_0 = \frac{2\omega_1 + 2\omega_3}{3}$):*** *By the exact addition identity $-\frac{g_3}{\wp(u)^2} = \wp(u - u_0) + \wp(u + u_0)$ (verified to $2.72\times 10^{-35}$), for EVERY $q \in \mathbb{R}$, $V_{\mathrm{eff}}$ is an **exact 3-pole elliptic Calogero–Moser / Krichever elliptic soliton potential** at the $\mathbb{Z}_3$-fixed kernel $E_\tau[1-\omega] = \{0, +u_0, -u_0\}$:*
     $$V_{\mathrm{eff}}(u; 0, q, \tau_{j=0}) = q(q - 1)\,\wp(u) + \frac{q(q + 2)}{4}\Bigl(\wp(u - u_0) + \wp(u + u_0)\Bigr). \tag{III.13}$$
     *Consequently, **EVERY even integer $q = 2k \in 2\mathbb{Z}$ yields exact integer triangular couplings** $\ell_0(\ell_0+1) = 2k(2k-1)$ and $\ell_\pm(\ell_\pm+1) = k(k+1)$! In particular:*
     - **$q = -2$:** $V_{\mathrm{eff}}(u; 0, -2, \tau_{j=0}) = 6\,\wp(u) = 2\cdot 3\,\wp(u)$ — **exact classical 2-gap Lamé potential!**
     - **$q = +2$ (Eisenstein CM $\mathfrak{sl}_2(\mathbb{R})$ island $\mathrm{E3} = \{-1, 2\}$!):** *By (III.9), $q = +2$ is the exact Darboux partner of the 2-gap Lamé potential $6\wp(u)$ (via the zero-mode $\psi_0 = \wp(u)$ solving $\wp'' = 6\wp^2$ at $g_2 = 0$!), AND equals the **exact 3-isogenous 1-gap Lamé potential** on $\Lambda' = \Lambda + u_0\mathbb{Z} = \Lambda/\sqrt{-3}$:*
       $$V_{\mathrm{eff}}(u; 0, 2, \tau_{j=0}) = 2\bigl(\wp(u) + \wp(u - u_0) + \wp(u + u_0)\bigr) = 2\,\wp_{\Lambda'}(u) = -6\,\wp\!\bigl(i\sqrt{3}\,u;\,\omega\bigr) \tag{III.14}$$
       *(verified to $8.54 \times 10^{-35}$ in Check `III.12`!).*
3. **Exact $s = +1$ slice ($\alpha = \frac{1-q}{q}$) — Universal 1-Gap Lamé at ALL 2-Torsion Walls (`[PROVED]` + Checks `III.07–III.08`):**
   *For EVERY smooth elliptic curve $E_\tau$ (NO CM required!) and every $q \neq 0$:*
   $$V_{\mathrm{eff}}(u; 1, q, \tau) = -3\alpha + \frac{f'(-\alpha)}{2\,(\wp(u) + \alpha)} + \frac{3\,f(-\alpha)}{4\,(\wp(u) + \alpha)^2}. \tag{III.15}$$
   *At EVERY 2-torsion wall $\alpha = -e_k$ ($q = q_k^{(+1)}(\tau) := \frac{1}{1 - e_k}$, where $f(e_k) = 0$ — in particular at **Paper 4's exact bijection boundary $q = q_{\max}(\tau) = \frac{1}{1 - e_1}$**!), the double pole $(\wp + \alpha)^{-2}$ vanishes identically and $V_{\mathrm{eff}}$ collapses to the **EXACT SHIFTED 1-GAP LAMÉ POTENTIAL**:*
   $$V_{\mathrm{eff}}\!\left(u;\, 1,\, \frac{1}{1 - e_k},\, \tau\right) = 2\,\wp(u + \omega_k) + e_k \qquad (\forall\,\tau \in \mathbb{H},\; k \in \{1, 2, 3\}). \tag{III.16}$$
4. **Exact $s = -1$ slice ($\beta = \frac{q}{1-q}$) — Pole Cancellation at ALL 2-Torsion Walls & $j = 1728$ 1-Gap Lamé (`[PROVED]` + Checks `III.09, III.09a–III.09b`):**
   *For EVERY smooth elliptic curve $E_\tau$ and $q \neq 1$:*
   $$V_{\mathrm{eff}}(u; -1, q, \tau) = \beta - \frac{\beta g_2 - g_3}{2\beta\,\wp(u)} - \frac{3 g_3}{4\,\wp(u)^2} + \frac{f(-\beta)}{2\beta\,(\wp(u) + \beta)} - \frac{f(-\beta)}{4\,(\wp(u) + \beta)^2}. \tag{III.17}$$
   *At EVERY 2-torsion wall $\beta = -e_k$ ($q = q_k^{(-1)}(\tau) = \frac{-e_k}{1 - e_k}$, where $f(e_k) = 0$), **BOTH** $(\wp - e_k)$-poles cancel identically, leaving*
   $$V_{\mathrm{eff}}\!\left(u;\, -1,\, \frac{-e_k}{1 - e_k},\, \tau\right) = -e_k - \frac{2 e_k^2}{\wp(u)} - \frac{3 g_3}{4\,\wp(u)^2}, \tag{III.18}$$
   *which on $j = 1728$ ($g_3 = 0$, $e_2 = 0, e_3 = -e_1$) collapses to the **EXACT SHIFTED 1-GAP LAMÉ POTENTIAL** $2\,\wp(u + \omega_2) - e_k$ ($k \in \{1, 3\}$)!*
5. **Ambient CM Island $s = 2, q_* = \frac{4}{4 - g_2}$ at $j = 1728$ (`[PROVED]` + Check `III.10`):**
   *At the elementary lemniscatic point $(s, q_*) = (2, \frac{4}{4 - g_2})$ of [`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md) Thm. III.3 (where $\Phi_{2, q_*}(u) = -\sqrt{q_*\wp(u)}$), $V_{\mathrm{eff}}$ collapses to the **exact 2-pole half-integer ($\ell = \frac{1}{2}$, Brioschi–Halphen) DTV potential**:*
   $$V_{\mathrm{eff}}\!\left(u;\, 2,\, \frac{4}{4 - g_2},\, \tau_{j=1728}\right) = \frac{3}{4}\,\wp(u + \omega_1) + \frac{3}{4}\,\wp(u + \omega_3), \tag{III.19}$$
   *whose zero modes are algebraic in $\wp$: $\psi_1 = (\wp'/\sqrt{\wp})^{-1/2}$ and $\psi_2 = \sqrt{\wp}\,(\wp'/\sqrt{\wp})^{-1/2}$.*

*Proof.*
(1) From $W = -\frac{1}{2}p\frac{\wp'}{\wp}$ and $p' = s\,p(1 - p)\frac{\wp'}{\wp}$, we have
$$W^2 + W' = \left(\frac{p^2}{4} - \frac{s}{2}p(1-p) + \frac{p}{2}\right)\frac{\wp'^2}{\wp^2} - \frac{p}{2}\frac{\wp''}{\wp}.$$
Substituting $\wp'^2 = 4\wp^3 - g_2\wp - g_3$ and $\wp'' = 6\wp^2 - \frac{g_2}{2}$ and collecting powers $\wp^1, \wp^{-1}, \wp^{-2}$ yields (III.10) identically (Check `III.06`). Setting $s = -\frac{1}{2}$ makes $2s + 1 = 0$, $p + 1 - 2s(1-p) = 2$, and $p + 2 - 2s(1-p) = 3$ (Check `III.09c`).

(2) Setting $s = 0, p = q$ in (III.10) gives (III.11). At $g_3 = 0$ ($e_2 = 0$, $e_1 e_3 = -g_2/4$), the Weierstrass half-period shift $\wp(u + \omega_2) = e_2 + \frac{(e_2 - e_1)(e_2 - e_3)}{\wp(u) - e_2} = -\frac{g_2}{4\wp(u)}$ proves (III.12). At $g_2 = 0$, $\wp(\pm u_0) = 0$ and $\wp'(\pm u_0)^2 = -g_3$; by the addition theorem $\wp(u \pm u_0) = -\wp(u) + \frac{1}{4}(\frac{\wp'(u) \mp \wp'(u_0)}{\wp(u)})^2$, summing gives $\wp(u+u_0) + \wp(u-u_0) = -2\wp(u) + \frac{1}{2}\frac{4\wp(u)^3 - 2g_3}{\wp(u)^2} = -\frac{g_3}{\wp(u)^2}$, proving (III.13). At $q = 2$, $2(\wp(u) + \wp(u - u_0) + \wp(u + u_0))$ sums $\wp$ over the index-$3$ coset representatives of $\Lambda' = \Lambda/\sqrt{-3}$ (and vanishes as $u \to 0$ up to $2u^{-2}$, with zero constant term because $\sum_{\pm}\wp(\pm u_0) = 0$), hence equals $2\wp_{\Lambda'}(u) = 2(\sqrt{-3})^2\wp(\sqrt{-3}\,u) = -6\wp(i\sqrt{3}\,u;\omega)$, proving (III.14).

(3)–(5) Setting $s = +1$ (with $p = \wp/(\wp+\alpha)$), $s = -1$ (with $p = \beta/(\wp+\beta)$), and $s = 2, q_* = 4/(4-g_2)$ at $g_3 = 0$ into (III.10) and expanding in partial fractions yields (III.15), (III.17), and (III.19) (Checks `III.07–III.10`). At $\alpha = -e_k$ in (III.15), $f(e_k) = 0$ and $f'(e_k) = 4(e_k - e_i)(e_k - e_j)$ give $\frac{f'(e_k)}{2(\wp - e_k)} = 2(\wp(u + \omega_k) - e_k)$, proving (III.16). At $\beta = -e_k$ in (III.17), $f(e_k) = 0 \implies \beta g_2 - g_3 = 4\beta^3 = -4e_k^3$, so $\frac{\beta g_2 - g_3}{2\beta} = 2e_k^2$, proving (III.18). $\blacksquare$

#### Table III.1 — Atlas of Exact Finite-Gap / Lamé / DTV Reductions of $V_{\mathrm{eff}}(u; s, q, \tau)$

| Slice / Locus | Moduli $\tau$ | Parameter $q$ | Exact Potential $V_{\mathrm{eff}}(u; s, q, \tau)$ | Spectral / Integrability Class |
|---|---|---|---|---|
| $s = +1$ (2-torsion walls) | **ANY** smooth $E_\tau$ | $q_k = \frac{1}{1 - e_k}$ (incl. $q_{\max}(\tau)$!) | $2\,\wp(u + \omega_k) + e_k$ | **Exact shifted 1-gap Lamé** |
| $s = 0$ | $j = 1728$ ($g_3 = 0$) | $q = -1$ | $2\,\wp(u)$ | **Exact classical 1-gap Lamé** |
| $s = 0$ | $j = 1728$ ($g_3 = 0$) | $q = +1$ | $2\,\wp(u + \omega_2)$ | **Exact shifted 1-gap Lamé** (Darboux partner of $q=-1$) |
| $s = 0$ | $j = 1728$ ($g_3 = 0$) | **ANY** $q = n \in \mathbb{Z}$ | $n(n-1)\wp(u) + n(n+1)\wp(u+\omega_2)$ | **Exact finite-gap 2-pole DTV** |
| $s = 0$ | $j = 0$ ($g_2 = 0$) | $q = -2$ | $6\,\wp(u)$ | **Exact classical 2-gap Lamé** |
| $s = 0$ (**island E3!**) | $j = 0$ ($g_2 = 0$) | $q = +2$ | $2(\wp(u) + \wp(u-u_0) + \wp(u+u_0)) = -6\wp(i\sqrt{3}\,u)$ | **Exact 3-isogenous 1-gap Lamé** (Darboux partner of $6\wp$) |
| $s = 0$ | $j = 0$ ($g_2 = 0$) | **ANY** $q = 2k \in 2\mathbb{Z}$ | $2k(2k-1)\wp(u) + k(k+1)(\wp(u-u_0) + \wp(u+u_0))$ | **Exact integer-coupling 3-pole elliptic CM / finite-gap** |
| $s = -1$ (2-torsion walls) | $j = 1728$ ($g_3 = 0$) | $q_k = \frac{-e_k}{1 - e_k}$ ($k=1,3$) | $2\,\wp(u + \omega_2) - e_k$ | **Exact shifted 1-gap Lamé** |
| $s = +2$ (ambient CM) | $j = 1728$ ($g_3 = 0$) | $q_* = \frac{4}{4 - g_2}$ | $\frac{3}{4}\wp(u + \omega_1) + \frac{3}{4}\wp(u + \omega_3)$ | **Exact $\ell = \frac{1}{2}$ Brioschi–Halphen 2-pole DTV** |

---

## Part IV — Symplectic, Folded-Symplectic, Log-Symplectic ($b$-Poisson) & 3D/5D Contact Geometry on $\mathcal{M}_6(\tau)$

### IV.1 Symplectic Strip 1 vs. Folded-Symplectic & Smooth $b$-Symplectic (Log-Poisson) Strip 2

At fixed $(s, q, \tau)$, [`suqrab_master_space.md`](./suqrab_master_space.md) Thm. IV.3 established that the Strip-1 shear $\sigma_1(a, b) = (a, A_{s,q}(a, b))$ preserves the symplectic 2-form $\varpi^{(1)} = d\Phi(a)\wedge d\Phi(b)$, whereas the Strip-2 shear $\sigma_2(a, b) = (a, M_{s,q}(a, b))$ pulls back $d\Phi(a)\wedge d\Phi(u)$ to the degenerate exact 2-form $\varpi^{(2)} = \Phi(a)\,d\Phi(a)\wedge db$. We now make the Poisson, folded-symplectic, and Guillemin–Miranda–Pires $b$-symplectic (log-symplectic) geometry across the $r = 2$ seam completely rigorous.

**Theorem IV.1 (Strip-1 Poisson geometry vs. Strip-2 folded-symplectic & genuine smooth $b$-Poisson / log-symplectic geometry; `[PROVED]` + `[NULL]` for singular inverse).**
*Fix $(s, q, \tau)$ with $\Phi' := \Phi'_{s,q;\tau} > 0$, and let $Z_{\mathrm{id}} := \{a = e_\Phi\} = \{\Phi(a) = 0\} \subset I \times \mathbb{R}$ be the codimension-$1$ identity wall.*
1. **Strip 1 ($r = 1$) — Global symplectic & Poisson structure (`[PROVED]`):** *The dual bivector to $\varpi^{(1)} = \Phi'(a)\Phi'(b)\,da\wedge db$ is the globally non-degenerate Poisson bivector*
   $$\Pi^{(1)} := \frac{1}{\Phi'(a)\Phi'(b)}\,\partial_a \wedge \partial_b = V_{s,q}^{\mathrm{ell}}(a) \wedge V_{s,q}^{\mathrm{ell}}(b), \qquad \{f, g\}_1 := \frac{f_a g_b - f_b g_a}{\Phi'(a)\Phi'(b)}. \tag{IV.1}$$
   *The shear $\sigma_1$ is an exact symplectomorphism ($\sigma_1^*\varpi^{(1)} = \varpi^{(1)}$), and the Strip-1 Hamiltonian $H_1(a, b) := \Phi(a) + \Phi(b) = \Phi(A_{s,q}(a, b))$ generates the exact Hamiltonian vector field*
   $$X_{H_1} := \{\cdot, H_1\}_1 = V_{s,q}^{\mathrm{ell}}(a) - V_{s,q}^{\mathrm{ell}}(b), \qquad \iota_{X_{H_1}}\varpi^{(1)} = dH_1, \tag{IV.2}$$
   *whose trajectories are the level curves $A_{s,q;\tau}^{\mathrm{ell}}(a, b) = \text{const}$.*
2. **Strip 2 ($r = 2$) — Folded-symplectic pullback $\varpi^{(2)}$ vs. singular inverse (`[PROVED]` + `[NULL]`):**
   - *The pullback 2-form $\varpi^{(2)} := \sigma_2^*(d\Phi(a)\wedge d\Phi(u)) = \Phi(a)\Phi'(a)\,da\wedge db = d(\frac{1}{2}\Phi(a)^2\,db)$ is a **genuine Martinet / Cannas da Silva–Guillemin–Woodward folded-symplectic form** on $I \times \mathbb{R}$ with folding hypersurface $Z_{\mathrm{id}}$, because $d\varpi^{(2)} = 0$ and the coefficient $\Phi(a)\Phi'(a)$ crosses zero **transversely** along $Z_{\mathrm{id}}$:*
     $$\left.\frac{\partial}{\partial a}\bigl(\Phi(a)\Phi'(a)\bigr)\right|_{a = e_\Phi} = \bigl(\Phi'(e_\Phi)\bigr)^2 > 0. \tag{IV.3}$$
   - ***Sharp Poisson distinction (`[NULL]` for smooth Poisson dual of $\varpi^{(2)}$):*** *Because $\varpi^{(2)}$ vanishes linearly on $Z_{\mathrm{id}}$, its literal inverse bivector $\Pi_{\mathrm{sing}}^{(2)} := \frac{1}{\Phi(a)\Phi'(a)}\partial_a\wedge\partial_b$ has a **simple pole along $Z_{\mathrm{id}}$** — it is a meromorphic ($b$-tangent) bivector, **NOT** a smooth Poisson bivector across $Z_{\mathrm{id}}$!*
3. **Genuine smooth Guillemin–Miranda–Pires $b$-Poisson (log-Poisson) & normal-crossing log-symplectic structures on Strip 2 (`[PROVED]`):** *Using the canonical Strip-2 Lie-algebroid scaling fields $S_{s,q}(a) = \frac{\Phi(a)}{\Phi'(a)}\partial_a$ and $D_b = b\partial_b$ of [`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md) Thm. II.2(2):*
   - *(Smooth $b$-Poisson structure with wall $Z_{\mathrm{id}}$):* *The bivector*
     $$\Pi_b^{(2)} := S_{s,q}^{\mathrm{ell}}(a) \wedge \partial_b = \frac{\Phi(a)}{\Phi'(a)}\,\partial_a \wedge \partial_b, \qquad \{f, g\}_b := \frac{\Phi(a)}{\Phi'(a)}\bigl(f_a g_b - f_b g_a\bigr) \tag{IV.4}$$
     *is a **genuine smooth $b$-Poisson (log-Poisson) structure** on $I \times \mathbb{R}$ vanishing transversely along $Z_{\mathrm{id}}$, dual to the exact **$b$-symplectic (log-symplectic) $b$-2-form** $\omega_b^{(2)} := \frac{d\Phi(a)}{\Phi(a)}\wedge db = d\ln|\Phi(a)|\wedge db$ (related to the folded form by $\varpi^{(2)} = \Phi(a)^2\,\omega_b^{(2)}$). With respect to the canonical Haar volume form $\Omega_0 := \Phi'(a)\,da\wedge db$, its **Weinstein modular vector field** $\mathcal{X}_{\mathrm{mod}}(f) := \operatorname{div}_{\Omega_0}(X_f^{\Pi_b})$ (with $X_f^{\Pi_b} = \{f, \cdot\}_b$) equals*
     $$\mathcal{X}_{\mathrm{mod}}(\Pi_b^{(2)}, \Omega_0) = -\partial_b, \tag{IV.5}$$
     *which is **everywhere tangent to the identity wall $Z_{\mathrm{id}} = \{a = e_\Phi\}$** (confirming Guillemin–Miranda–Pires's theorem that the modular vector field of a $b$-Poisson structure is tangent to its critical hypersurface and induces the canonical cosymplectic/foliated structure on $Z_{\mathrm{id}}$).*
   - *(Normal-crossing log-symplectomorphism for $\sigma_2$):* *The commuting scaling bivector*
     $$\Pi_{bb}^{(2)} := S_{s,q}^{\mathrm{ell}}(a) \wedge D_b = \frac{b\,\Phi(a)}{\Phi'(a)}\,\partial_a \wedge \partial_b, \qquad \omega_{bb}^{(2)} := \frac{d\Phi(a)}{\Phi(a)} \wedge \frac{db}{b}, \tag{IV.6}$$
     *is a smooth normal-crossing log-Poisson structure with critical walls $Z_{\mathrm{id}} \cup \{b = 0\}$, for which the Strip-2 shear $\sigma_2(a, b) = (a, M_{s,q}(a, b))$ is an **EXACT log-symplectomorphism**:*
     $$\sigma_2^*\!\left(\frac{d\Phi(a)}{\Phi(a)} \wedge \frac{d\Phi(u)}{\Phi(u)}\right) = \frac{d\Phi(a)}{\Phi(a)} \wedge \left(\frac{d\Phi(a)}{\Phi(a)} + \frac{db}{b}\right) = \omega_{bb}^{(2)}, \tag{IV.7}$$
     *and the logarithmic Strip-2 Hamiltonian $H_2(a, b) := \ln|\Phi(M_{s,q}(a, b))| = \ln|\Phi(a)| + \ln|b|$ generates the exact Hamiltonian flow $\{\cdot, H_2\}_{bb} = S_{s,q}^{\mathrm{ell}}(a) - D_b$ tangent to the level curves $M_{s,q}(a, b) = \text{const}$.*

*Proof.*
All 2D bivectors automatically satisfy the Jacobi identity (verified explicitly in `SymPy` in Checks `IV.01, IV.04, IV.06` together with Hamiltonian flows `IV.02, IV.06`). For (2), $\partial_a(\Phi\Phi') = (\Phi')^2 + \Phi\Phi''$ equals $(\Phi'(e_\Phi))^2 > 0$ on $Z_{\mathrm{id}} = \{\Phi(a) = 0\}$ (Check `IV.03`). For (3), in the rectified coordinates $(A, b) = (\Phi(a), b)$, $\Omega_0 = dA\wedge db$, $\Pi_b^{(2)} = A\,\partial_A\wedge\partial_b$, and $X_f^{\Pi_b} = A(f_A\partial_b - f_b\partial_A)$; its $\Omega_0$-divergence is $\partial_A(-A f_b) + \partial_b(A f_A) = -f_b$ (Check `IV.05`), proving (IV.5). Equation (IV.7) follows immediately from $d\ln|\Phi(u)| = d\ln|\Phi(a)| + d\ln|b|$ and $\frac{d\Phi(a)}{\Phi(a)}\wedge\frac{d\Phi(a)}{\Phi(a)} = 0$. $\blacksquare$

---

### IV.2 3D Legendre Contact Structure & Genuine 5D Contact / Legendrian Geometry on $F_5(\tau)$

Let $F_5(\tau) := \{(s, u, q, a, b)\}$ ($\dim F_5 = 5 = 2(2) + 1$) be the 5-dimensional fixed-strip ambient space inside $\mathcal{M}_6(\tau)$. First, we flag an essential exactness obstruction:

> **Exactness Obstruction (`[NULL]` for the full total differential as a contact form):** On $F_5(\tau)$, the 1-form including the parameter variations,
> $$\alpha_{\mathrm{tot}}^{(1)} := \Phi'_{s,q}(u)\,du - \Phi'_{s,q}(a)\,da - \Phi'_{s,q}(b)\,db - \Delta_q^{(1)}\Phi\,dq - \Delta_s^{(1)}\Phi\,ds,$$
> equals the **exact exterior derivative** $dF^{(1)}$ of $F^{(1)}(s, u, q, a, b) := \Phi_{s,q}(u) - \Phi_{s,q}(a) - \Phi_{s,q}(b)$ (and similarly $\alpha_{\mathrm{tot}}^{(2)} = dF^{(2)}$ on Strip 2). Consequently, $d\alpha_{\mathrm{tot}}^{(k)} \equiv 0$ identically: $\ker\alpha_{\mathrm{tot}}^{(k)}$ is a **Frobenius-integrable codimension-$1$ foliation** (whose zero leaf is $\mathcal{H}^{(k)}$), **NOT** a contact distribution!

Dropping the horizontal parameter differentials instead yields the **canonical vertical/fiber 1-forms** $\alpha_5^{(1)}, \alpha_5^{(2)}$ on $F_5(\tau)$ — which ARE **genuine, maximally non-integrable 5D contact 1-forms** driven directly by the exponential-family connection $\mathcal{A}$!

**Theorem IV.2 (3D Legendre contact geometry, genuine 5D contact forms $\alpha_5^{(1)}, \alpha_5^{(2)}$, exact Martinet degeneracy locus, Cramer Reeb field & 2D Legendrian submanifolds; `[PROVED]` + `[PROVED (computer-assisted)]`).**
1. **3D Strip-2 Legendre contact structure (`[PROVED]` + Check `IV.07`):** *At fixed $(s, q, \tau)$, the 3D Strip-2 carrier $(u, a, b) \in I \times I \times \mathbb{R}$ carries the globally non-degenerate contact 1-form*
   $$\alpha_{\mathrm{Leg}} := d\Phi_{s,q;\,\tau}(u) - b\,d\Phi_{s,q;\,\tau}(a) = \Phi'_{s,q;\,\tau}(u)\,du - b\,\Phi'_{s,q;\,\tau}(a)\,da, \tag{IV.8}$$
   *with nowhere-vanishing contact volume $\alpha_{\mathrm{Leg}}\wedge d\alpha_{\mathrm{Leg}} = \Phi'(u)\Phi'(a)\,du\wedge da\wedge db > 0$ and **Reeb vector field identically equal to the elliptic translation field** $R_{\mathrm{Leg}} = V_{s,q;\tau}^{\mathrm{ell}}(u)$. In rectified coordinates $(U, A, b) = (\Phi(u), \Phi(a), b)$, $\alpha_{\mathrm{Leg}} = dU - b\,dA$ identifies the Strip-2 scalar multiplier $b = \partial U / \partial A$ with the canonical $1$-jet Legendre momentum; every constant-$b$ Strip-2 curve $\{b = b_0, u = M_{s,q}(a, b_0)\}$ AND the identity wall $\{a = u = e_\Phi\}$ are exact 1D Legendrian curves.*
2. **Genuine 5D Strip-1 contact form $\alpha_5^{(1)}$ & exact Martinet degeneracy locus (`[PROVED]` + Checks `IV.08–IV.10`):** *On the 5D ambient space $F_5(\tau) = \{(s, u, q, a, b)\}$ (with $u, a, b \in I_0$, $q \in (0, 1)$), define the vertical Strip-1 1-form*
   $$\alpha_5^{(1)} := \omega(u) - \omega(a) - \omega(b) = \Phi'_{s,q;\,\tau}(u)\,du - \Phi'_{s,q;\,\tau}(a)\,da - \Phi'_{s,q;\,\tau}(b)\,db. \tag{IV.9}$$
   *Then:*
   - *(Exact 5D contact volume):* *Using $d\omega(x) = \mathcal{A}(x)\wedge\omega(x)$ from Theorem I.2(2),*
     $$\alpha_5^{(1)} \wedge \bigl(d\alpha_5^{(1)}\bigr)^2 = -2\,\mathcal{J}(s, q;\, u, a, b)\,\Phi'(u)\Phi'(a)\Phi'(b)\,ds \wedge dq \wedge du \wedge da \wedge db, \tag{IV.10}$$
     *where $\mathcal{J}$ is the exact $3 \times 3$ Atiyah–Cartan connection determinant:*
     $$\mathcal{J}(s, q;\, u, a, b) := \det\!\begin{pmatrix} 1 & 1 & 1 \\ \mathcal{A}_s(s, q, u) & \mathcal{A}_s(s, q, a) & \mathcal{A}_s(s, q, b) \\ \mathcal{A}_q(s, q, u) & \mathcal{A}_q(s, q, a) & \mathcal{A}_q(s, q, b) \end{pmatrix}. \tag{IV.11}$$
   - *(Exact Martinet degeneracy locus from strict convexity of the exponential-family curve):* *On $w = \wp(x) \in (0, \infty)$, the plane curve $w \mapsto (\mathcal{A}_q(w), \mathcal{A}_s(w))$ has strictly positive speed $\frac{d\mathcal{A}_q}{dw} = \frac{w^{s-1}}{Z^2} > 0$, slope $\frac{d\mathcal{A}_s}{d\mathcal{A}_q} = q(1-q)\ln w$, and **strictly positive curvature***
     $$\frac{d^2\mathcal{A}_s}{d\mathcal{A}_q^2} = \frac{q(1-q)\,Z^2}{w^s} > 0 \qquad (\forall\,w > 0,\; s \in \mathbb{R},\; q \in (0, 1)). \tag{IV.12}$$
     *Consequently, three points on this strictly convex curve are collinear iff at least two coincide, proving that $\alpha_5^{(1)}$ is a **genuine 5D contact 1-form** on $F_5(\tau) \setminus \Sigma_{\mathrm{Martinet}}^{(1)}$, where the exact Martinet degeneracy locus is*
     $$\Sigma_{\mathrm{Martinet}}^{(1)} = \bigl\{\mathcal{J} = 0\bigr\} = \bigl\{\wp(u) = \wp(a)\bigr\} \cup \bigl\{\wp(u) = \wp(b)\bigr\} \cup \bigl\{\wp(a) = \wp(b)\bigr\}. \tag{IV.13}$$
   - *(Exact purely vertical Cramer Reeb vector field):* *Away from $\Sigma_{\mathrm{Martinet}}^{(1)}$, the unique Reeb vector field $R_5^{(1)}$ ($\alpha_5^{(1)}(R_5^{(1)}) = 1$, $\iota_{R_5^{(1)}}d\alpha_5^{(1)} = 0$) is **strictly vertical** (zero $\partial_s, \partial_q$ components) and given in closed form by*
     $$R_5^{(1)} = \frac{1}{\mathcal{J}}\Bigl[\det\bigl(\mathcal{A}(a), \mathcal{A}(b)\bigr)\,V_{s,q}(u) - \det\bigl(\mathcal{A}(b), \mathcal{A}(u)\bigr)\,V_{s,q}(a) - \det\bigl(\mathcal{A}(u), \mathcal{A}(a)\bigr)\,V_{s,q}(b)\Bigr], \tag{IV.14}$$
     *where $\det(\mathcal{A}(x), \mathcal{A}(y)) := \mathcal{A}_s(x)\mathcal{A}_q(y) - \mathcal{A}_q(x)\mathcal{A}_s(y)$.*
   - *(2D Legendrian submanifolds inside $\mathcal{H}^{(1)}$):* *Restricting $\alpha_5^{(1)}$ to the 4D hypersurface $\mathcal{H}^{(1)}$ yields $\alpha_5^{(1)}\big|_{\mathcal{H}^{(1)}} = \Delta_q^{(1)}\Phi\,dq + \Delta_s^{(1)}\Phi\,ds$. Therefore:*
     1. *Every fixed-$(s, q)$ Strip-1 operational graph $\Gamma_{s_0, q_0}^{(1)} := \{s = s_0,\, q = q_0,\, u = A_{s_0, q_0;\tau}^{\mathrm{ell}}(a, b)\}$ (dimension $2$) is an **exact 2D Legendrian submanifold** of $(F_5(\tau)\setminus\Sigma_{\mathrm{Martinet}}^{(1)},\, \alpha_5^{(1)})$.*
     2. *Every 1-parameter family of $q$-invariant pairs $(a, b(a)) \in \mathcal{L}_1(s_0; \tau)$ at fixed $s = s_0$ (where $\Delta_q^{(1)}\Phi = 0$, e.g. Paper 4's elliptic $2[r]2 = 4$ degeneracy locus at $s_0 = 1$) lifts to a **transverse 2D Legendrian submanifold** $\widetilde{\mathcal{L}}_1(s_0; \tau) := \{(s_0, A(a, b(a)), q, a, b(a))\} \subset \mathcal{H}^{(1)}$ cutting transversely across the $q$-foliation!*
3. **Genuine 5D Strip-2 contact form $\alpha_5^{(2)}$ (`[PROVED]` + Check `IV.11`):** *On $F_5(\tau)$, the vertical Strip-2 1-form $\alpha_5^{(2)} := \omega(u) - b\,\omega(a) - \Phi_{s,q}(a)\,db$ satisfies $d\alpha_5^{(2)} = \mathcal{A}(u)\wedge\omega(u) - b\,\mathcal{A}(a)\wedge\omega(a) - (\partial_s\Phi(a)\,ds + \partial_q\Phi(a)\,dq)\wedge db$ (the $db\wedge\omega(a)$ terms cancel identically!) and has exact 5D contact volume*
   $$\alpha_5^{(2)} \wedge \bigl(d\alpha_5^{(2)}\bigr)^2 = -2\,b\,\mathcal{J}_2(s, q;\, u, a)\,\Phi'(u)\Phi'(a)\,ds \wedge dq \wedge du \wedge da \wedge db, \quad \mathcal{J}_2 := \det\!\begin{pmatrix} 1 & 1 & \Phi(a) \\ \mathcal{A}_s(u) & \mathcal{A}_s(a) & \partial_s\Phi(a) \\ \mathcal{A}_q(u) & \mathcal{A}_q(a) & \partial_q\Phi(a) \end{pmatrix}. \tag{IV.15}$$
   *Thus $\alpha_5^{(2)}$ is a genuine 5D contact form away from $\{b = 0\} \cup \{\mathcal{J}_2 = 0\}$, and on $\mathcal{H}^{(2)}$ (where $\alpha_5^{(2)}|_{\mathcal{H}^{(2)}} = \Delta_q^{(2)}\Phi\,dq + \Delta_s^{(2)}\Phi\,ds$), BOTH every fixed-$(s, q)$ Strip-2 graph $\Gamma_{s_0, q_0}^{(2)}$ AND the lifted Strip-2 degeneracy locus $\widetilde{\mathcal{L}}_2(s_0; \tau)$ (where $\Delta_q^{(2)}\Phi = 0$, including the identity wall $a = e_\Phi$) are **exact 2D Legendrian submanifolds**!*

*Proof.*
(1) Immediate from $d\alpha_{\mathrm{Leg}} = -db\wedge\Phi'(a)\,da = \Phi'(a)\,da\wedge db$.
(2) Direct exterior algebra using $d\omega(x) = (\mathcal{A}_s(x)ds + \mathcal{A}_q(x)dq)\wedge\omega(x)$ yields (IV.10)–(IV.11) (verified by full 120-permutation exterior evaluation in `SymPy`, Check `IV.08`). Computing $d\mathcal{A}_q/dw = w^{s-1}/Z^2 > 0$ and $d\mathcal{A}_s/dw = q(1-q)w^{s-1}\ln w / Z^2$ gives slope $q(1-q)\ln w$, whose derivative with respect to $\mathcal{A}_q$ is $\frac{q(1-q)/w}{w^{s-1}/Z^2} = q(1-q)Z^2 w^{-s} > 0$ (Check `IV.10`). By strict convexity of the graph $y = f(x)$, $\det\begin{pmatrix} 1 & 1 & 1 \\ f(x_1) & f(x_2) & f(x_3) \\ x_1 & x_2 & x_3 \end{pmatrix} = 0$ iff two of $x_1, x_2, x_3$ coincide; injectivity of $w \mapsto \mathcal{A}_q(w)$ gives (IV.13). For (IV.14), expanding $R_5^{(1)}$ in $\{\partial_s, \partial_q, V(u), V(a), V(b)\}$ shows that $\iota_R d\alpha_5^{(1)} = 0$ forces $r_s = r_q = 0$ (as $(\mathcal{A}_s, \mathcal{A}_q)$ spans $\mathbb{R}^2$ whenever $\mathcal{J} \neq 0$) and solves the $3\times 3$ Cramer system for $(r_u, r_a, r_b)$ (verified directly in Check `IV.09`). Since $dF^{(1)} = \alpha_5^{(1)} - \Delta_q^{(1)}\Phi\,dq - \Delta_s^{(1)}\Phi\,ds$ vanishes on $T\mathcal{H}^{(1)}$, restricting $\alpha_5^{(1)}$ to $\mathcal{H}^{(1)}$ leaves $\Delta_q^{(1)}\Phi\,dq + \Delta_s^{(1)}\Phi\,ds$, immediately giving both 2D Legendrian families.
(3) In $d\alpha_5^{(2)}$, $d(-b\,\omega(a)) = -db\wedge\omega(a) - b\mathcal{A}(a)\wedge\omega(a)$ and $d(-\Phi(a)db) = -\omega(a)\wedge db - (d_B\Phi(a))\wedge db$; since $-db\wedge\omega(a) - \omega(a)\wedge db = 0$, full exterior multiplication yields (IV.15) (verified in Check `IV.11`), and the Legendrian statements follow from $dF^{(2)} = 0$ on $T\mathcal{H}^{(2)}$. $\blacksquare$

---

## Part V — Open Problems `[OPEN]`

1. **Exhaustive Finite-Gap Classification on the Full $(s, q, \tau)$ Surface (`[OPEN]`):** Theorem III.2 discovers four distinct exact finite-gap Lamé / DTV families inside $V_{\mathrm{eff}}(u; s, q, \tau)$ — on $s = +1$ (all $E_\tau$, 2-torsion walls), $s = 0$ ($j = 1728$ for all $q \in \mathbb{Z}$, $j = 0$ for all $q \in 2\mathbb{Z}$), $s = -1$ ($j = 1728$, 2-torsion walls), and $s = 2$ ($j = 1728$, $q_* = \frac{4}{4-g_2}$). Are there ANY other points $(s, q, \tau)$ (for example at rational $s \in \mathbb{Q} \setminus \{0, \pm 1, 2\}$ or higher CM discriminants) where $V_{\mathrm{eff}}(u; s, q, \tau)$ is an algebraically integrable / finite-gap elliptic Schrödinger potential?
2. **Modular Covariance & Cohomology of the 5D Contact Structure $(\alpha_5^{(1)}, \Sigma_{\mathrm{Martinet}}^{(1)})$ (`[OPEN]`):** Under $\mathrm{SL}_2(\mathbb{Z})$ acting on $\mathcal{M}_7 \to \mathcal{M}_{1,1}$ via the Möbius rank flow $c_{\gamma\cdot_s q} = (c\tau+d)^{2s} c_q$ ([`suqrab_master_space.md`](./suqrab_master_space.md) Thm. I.1), $\omega(x)$ scales conformally by $\kappa = (c\tau+d)^{-1}((1-q) + q(c\tau+d)^{2s})^{1/s}$, preserving the contact hyperplane distribution $\ker\alpha_5^{(1)}$ and the Martinet locus $\Sigma_{\mathrm{Martinet}}^{(1)}$. What is the contact-topology type (tight vs. overtwisted, Legendrian isotopy invariants of $\widetilde{\mathcal{L}}_1$) of $(F_5(\tau)\setminus\Sigma_{\mathrm{Martinet}}^{(1)}, \ker\alpha_5^{(1)})$ in the compact $\mathbb{S}^1$-phase?
3. **Global Spectral Theory of the Weighted Schwarzian Problem $-\psi'' + V_{\mathrm{eff}}\psi = \lambda(\Phi')^2\psi$ Across the $s = \frac{1}{2}$ and $s = -\frac{1}{2}$ Thresholds (`[OPEN]`):** Theorem III.1 establishes strict SUSY isospectrality of $H_{\mathrm{eff}} = A^\dagger A$ and $H_+ = A A^\dagger$ on $L^2(E_\tau(\mathbb{R})^\circ)$ throughout the smooth compact phase $s < 0$. In the non-compact $\mathbb{R}$-phase ($s > 0$), $p = p_{s,q}(\wp(u)) \to 1$ as $u \to 0^+$ with $1 - p \sim \frac{1-q}{q} u^{2s}$, so Theorem III.2(1) gives $V_{\mathrm{eff}}(u) \sim -(2s+1)\frac{1-q}{q} u^{2s - 2}$ near $u = 0, 2\omega_1$: the potential is regular for $s \ge 1$, integrably singular for $\frac{1}{2} < s < 1$, and non-integrably singular for $0 < s \le \frac{1}{2}$. Does the self-adjointness / deficiency-index transition of $H_{\mathrm{eff}}$ on $L^2(I, du)$ at $s = \frac{1}{2}$ mirror the dynamical period-doubling critical line $s = \frac{1}{2}$ of [`suqrab_master_space.md`](./suqrab_master_space.md) Thm. II.3?
4. **Isomonodromic / Painlevé-VI Reduction of the Modular Flow $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}$ (`[OPEN]`):** Combining Theorem II.2 (the $\mathfrak{sl}_2$ spectral-parameter Lax triple in $(s, q, u)$) with Theorem II.3 (the exact Weierstrass modular heat / $q$-Burgers PDE in $(u, \tau)$), can the $\tau$-deformation of the $s = 1$ Lax pair $(L_u(\lambda), L_\tau(\lambda))$ be written as an elliptic Painlevé-VI / Fuchsian isomonodromic deformation system with apparent singularities at $\wp(u) = -\alpha_q$?

---

## Appendix: Verification Summary (`scratch/verify_differential_constructions_6d.py`)

All **58** exact symbolic (`SymPy`) and high-precision (`mpmath` + Fourier spectral) checks were executed in a single deterministic run of [`scratch/verify_differential_constructions_6d.py`](../scratch/verify_differential_constructions_6d.py) (strictly $\le 4$ CPU threads, wall-clock time **7.98 s**, **58/58 PASS**):
- **Group 1 — Part I (11 checks, `I.01–I.11`):** Exact symbolic proofs of Strip-1 Maurer–Cartan rank drop, Strip-2 deformed Leibniz rule, $[D_{s,q}^{\mathrm{ell}}, \partial_s] = \mathcal{A}_s D_{s,q}^{\mathrm{ell}}$, $[D_{s,q}^{\mathrm{ell}}, \partial_q] = \mathcal{A}_q D_{s,q}^{\mathrm{ell}}$, smooth $s \to 0$ limits, Cartan structure $d\omega = \mathcal{A}\wedge\omega$, horizontal flatness $d_B\mathcal{A} = 0$, curvature $d\mathcal{A} = -\Omega_{\mathrm{Lie}}$, $(d^{\mathcal{A}}_k)^2 f = -k\,\Omega_{\mathrm{Lie}} f$, and covariant intertwining $\nabla^{(1)}\circ D_{s,q}^{\mathrm{ell}} = D_{s,q}^{\mathrm{ell}}\circ d_B$; compact $\mathbb{S}^1$-phase degree-$1$ quantization ($2L = 3.243866840$, err $= 0.0$) and Stokes zero-mean at 25 dps.
- **Group 2 — Part II (20 checks, `II.01–II.17`):** Exact symbolic proofs of Strip-1 linear transport, Arrow–Pratt PDE $u_{ab} = \kappa_{s,q}(u)u_a u_b$ with $\kappa = -p_{s,q}(\wp)\wp'/\wp$, Blaschke 3-web PDE $\partial_a\partial_b\ln(u_a/u_b) = 0$, Abel-web PDE, Monge–Ampère determinant, Strip-2 mixed PDE $u_{ab} = \frac{u_a}{b} + \kappa(u)u_a u_b$, Strip-2 parameter-free 2nd-order PDE $b(u_a u_{bb} - u_b u_{ab}) + u_a u_b = 0$, all three $\mathfrak{sl}_2(\mathbb{R})$ spectral-parameter zero-curvature equations for $(L_u(\lambda), L_s(\lambda), L_q(\lambda))$, Virasoro/KdV coadjoint evolution $\partial_s V_{\mathrm{eff}} = \mathcal{D}_{\mathrm{KdV}}[Z_s]$, and universal pullback zero-curvature on any graph $u = U(s, q)$; 35-digit `mpmath` verification of $\partial_\tau\zeta$ ($8.8\times 10^{-37}$, $2.8\times 10^{-28}$), $\partial_\tau\wp$ ($2.5\times 10^{-28}$, $3.4\times 10^{-28}$), $q$-Burgers modular PDE ($2.9\times 10^{-37}$, $1.0\times 10^{-36}$), and $\partial_\tau A_{1,q;\tau}^{\mathrm{ell}}(a, b)$ ($2.6\times 10^{-29}$).
- **Group 3 — Part III (16 checks, `III.01–III.13`):** Exact symbolic proofs of Liouville intertwining $H_{\mathrm{eff}} = (\Phi')^{3/2}(-\Delta_{s,q})(\Phi')^{1/2}$, Darboux factorization $H_{\mathrm{eff}} = A^\dagger A$, SUSY partner $H_+ = AA^\dagger$ and $q \mapsto -q$ reflection on $s = 0$, Master Formula (III.10) for all $(s, q, \tau)$, $s = -\frac{1}{2}$ exact $p^2$-cancellation, $s = 0$, $s = +1$ (1-gap Lamé $2\wp(u+\omega_k)+e_k$ at all 2-torsion walls for any $E_\tau$), $s = -1$ (general formula, 2-torsion pole cancellation, and 1-gap Lamé $2\wp(u+\omega_2)-e_k$ at $j = 1728$), and ambient CM $s = 2, q_* = \frac{4}{4-g_2}$ ($\frac{3}{4}(\wp(u+\omega_1)+\wp(u+\omega_3))$); 35-digit `mpmath` verification of the Eisenstein $\mathbb{Z}_3$-shift identity ($2.7\times 10^{-35}$) and 3-isogeny $V_{\mathrm{eff}}(0, 2, \omega) = -6\wp(i\sqrt{3}\,u)$ ($8.5\times 10^{-35}$); 160-mode spectral verification of compact $\mathbb{S}^1$-phase SUSY isospectrality at $s = -1, q = \frac{1}{2}, \tau = i$ ($\max|E_k^- - E_k^+| = 9.35\times 10^{-12}$).
- **Group 4 — Part IV (11 checks, `IV.01–IV.11`):** Exact symbolic proofs of Strip-1 Poisson Jacobi identity and Hamiltonian flow $V_a - V_b$, Strip-2 folded-symplectic transversality $(\Phi'(e_\Phi))^2 > 0$, smooth $b$-Poisson $\Pi_b^{(2)}$ Jacobi identity and Weinstein modular field $\mathcal{X}_{\mathrm{mod}} = -\partial_b$ tangent to $Z_{\mathrm{id}}$, normal-crossing log-Poisson $\Pi_{bb}^{(2)}$ Jacobi and flow $S_a - D_b$, 3D Strip-2 Legendre contact form $\alpha_{\mathrm{Leg}}$, exact 5D contact volumes for $\alpha_5^{(1)}$ and $\alpha_5^{(2)}$ (with exact sign $-2$), exact purely vertical Cramer Reeb vector field $R_5^{(1)}$, and strict convexity $\frac{d^2\mathcal{A}_s}{d\mathcal{A}_q^2} = q(1-q)Z^2 w^{-s} > 0$ proving the exact Martinet locus $\Sigma_{\mathrm{Martinet}}^{(1)}$.
