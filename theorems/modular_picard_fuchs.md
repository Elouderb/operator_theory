# Modular Forms, Quasi-Modular Cusp Loci, Picard–Fuchs ODEs & Hecke Action on the 7D Elliptic Master Bundle

**Date:** 2026-12-12  
**Author:** Modular Forms & Picard–Fuchs ODEs Researcher  
**Scope:** Self-contained modular-forms, differential-algebraic, and Hecke-correspondence theory on the 7D modular bundle $\mathcal{M}_7 \to \mathcal{M}_{1,1}$ unifying the elliptic $(s, u, q)$ generator surface ([`elliptic_suq_surface.md`](./elliptic_suq_surface.md)), the 6D master space & rhombic cusp modulus ([`suqrab_master_space.md`](./suqrab_master_space.md)), and the 4D complex-rank / Legendre-circle geometry ([`suqr_geometry.md`](./suqr_geometry.md)).  
**Verification Script:** [`scratch/verify_modular_picard_fuchs.py`](../scratch/verify_modular_picard_fuchs.py) (43/43 checks passing in $23.85\,\mathrm{s}$ at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 40–60 digit `mpmath` verification).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — complete analytic proof given in this document.
- **`[PROVED (computer-assisted)]`** — proof incorporates an exact symbolic identity verified in `SymPy` (or rigorous argument-principle winding computation in `mpmath`).
- **`[NUMERICAL]`** — numerically verified in `mpmath` (precision stated explicitly).
- **`[NULL]`** — expected property fails rigorously (exact obstruction proved).
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Theorem Index

| Part / Thm. | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **Thm. I.1** | **Exact Quasi-Modular Cusp Forms $F_k(\tau)$ & $\Gamma_0(2)$ Law** | `[PROVED]` + `[NUMERICAL]` ($10^{-50}$) | $\frac{12\omega_1}{\pi^2}(\eta_1 + \omega_1 e_1) = E_2(\tau) + \vartheta_3^4 + \vartheta_4^4 = 4E_2(2\tau) - E_2(\tau)$, with partner branches $F_2 = E_2(\frac{\tau+1}{2}) - E_2(\tau)$ and $F_3 = E_2(\frac{\tau}{2}) - E_2(\tau)$; $F_1$ is weight-$2$, depth-$1$ quasi-modular for $\Gamma_0(2)$ with the exact same anomaly $\frac{6c(c\tau+d)}{\pi i}$ as $E_2$. |
| **Thm. I.2** | **FLAGSHIP: Symmetrized Cusp Polynomial $P(\tau) = E_2^3 - 3E_4 E_2 + 2E_6 = 72\,D^2 E_2$ & Global Zero Locus** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` ($10^{-50}$) | The 3-branch cusp product is identically $P(\tau) = F_1 F_2 F_3 = E_2^3 - 3E_4 E_2 + 2E_6 = 72\,D^2 E_2(\tau) = -\frac{18}{\pi^2}E_2''(\tau) = -1728\sum_{n\ge 1} n^2\sigma_1(n) q_\tau^n$. Thus the 3-branch cusp locus $\mathcal{Z}_{\mathrm{cusp}} \subset \mathbb{H}$ is **precisely the inflection locus of $E_2(\tau)$** (not $\mathrm{SL}_2(\mathbb{Z})$-invariant, owing to depth-3 anomaly). $P(\tau)$ has **ZERO finite zeros in the fundamental domain $\mathcal{F}$**, and its **unique highest-$\operatorname{Im}\tau$ finite zero in $\mathbb{H}/\mathbb{Z}$** is the rhombic cusp modulus $\tau_{\mathrm{cusp}} = \frac{1}{2} + i T_{\mathrm{cusp}}$ ($T_{\mathrm{cusp}} \approx 0.354730$), mapping onto $|\tau| = 1$ in $\mathcal{F}$ with $j(\tau_{\mathrm{cusp}}) \approx 243.797315$. |
| **Thm. II.1** | **Exact Picard–Fuchs ODEs for $\Pi_A(-1, q; \tau)$ and $J(c)$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` ($10^{-45}$–$10^{-50}$) | $J(c) = \int_0^{2\omega_1}\frac{du}{\wp(u)+c}$ satisfies the exact 1st-order inhomogeneous ODE $P_3(c)J' + \frac{1}{2}P_3'(c)J = 4(\eta_\gamma - c\omega_\gamma)$ and minimal 4-singularity 3rd-order Fuchsian ODE $P_3 J''' + \frac{5}{2}P_3' J'' + 2P_3'' J' + \frac{1}{2}P_3''' J = 0$ (Fuchs sum $= 6$). In $q$, $\Pi_\gamma(-1, q; \tau)$ satisfies $qU\Pi' + (\frac{1}{2}qU'-U)\Pi = (1-q)(2g_3(1-q)-g_2 q)\omega_\gamma - 4q^2\eta_\gamma$ ($U = (1-q)Q_3$) and a 7-singularity 3rd-order Fuchsian ODE (Fuchs sum $= 15$) with non-logarithmic exponents $\{-\frac{1}{2}, 0, 1\}$ at $q = 1$ and each 2-torsion wall $q_k$, plus apparent singularities at $q = 0$ ($\{0,1,2\}$) and $q_{\mathrm{app}} = \frac{4g_3}{g_2+4g_3}$ ($\{0,1,3\}$). |
| **Thm. II.2** | **FLAGSHIP: Bielliptic Companion $E'_\tau$, Logistic Belyi Map, Gauss Quadratic PF Pullback & Non-Isogeny** | `[PROVED]` + `[NUMERICAL]` ($10^{-49}$–$10^{-53}$) | Setting $x := 1728/j(E_\tau)$ and $x' := 1728/j(E'_\tau)$, the companion law $j' = \frac{j^2}{4(j-1728)}$ is **identically the $r = 4$ logistic Belyi map $x' = 4x(1-x)$**. By Gauss's quadratic transformation, ${}_2F_1(\frac{1}{12},\frac{5}{12};1;x') = {}_2F_1(\frac{1}{6},\frac{5}{6};1;x)$, giving the exact 2nd-order hypergeometric Picard–Fuchs ODE $x(1-x)\Omega'' + (1-2x)\Omega' - \frac{5}{36}\Omega = 0$ and $|\omega_3(E'_\tau)| = \frac{\pi}{\sqrt{g_2}}\,{}_2F_1(\frac{1}{6},\frac{5}{6};1;\frac{1728}{j})$ (since $g_3(E'_\tau) < 0$ near $i\infty$). Moreover, $E'_\tau$ is **generically NON-ISOGENOUS to $E_\tau$** (`[NULL]` for modularity/isogeny), with $\tau_{\mathcal{F}}(E'_\tau) = \tau - \frac{i\ln 4}{2\pi} + O(q_\tau)$, self-isomorphic uniquely at $j \in \{0, 2304\}$ and Lemniscatic ($j' = 1728$) at $j = 3456$. |
| **Thm. II.3** | **Maass–Shimura & Serre Differential Geometry of the Legendre Circle $(G_2^*, R)$** | `[PROVED]` + `[NUMERICAL]` ($10^{-50}$–$0.0$) | On $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$, $G_2^*(\tau) = \frac{\pi^2}{3}\widehat{E}_2(\tau)$ and $R(\tau) = \frac{\pi}{\operatorname{Im}\tau}$ obey $\partial_{\bar\tau} G_2^* = \partial_\tau R = \frac{i}{2\pi}R^2$, $\partial_{\bar\tau}(G_2^* + R) = 0$ (holomorphy of the rightmost point $2\eta_1$), $L_2(G_2^*) = \pi$, $\Delta_2(G_2^*) = 0$ (harmonic Maass form), and the modular operator triangle $D_\tau - \delta_k = \frac{k}{4\pi^2}R$, $\delta_k - \partial_k = \frac{k}{4\pi^2}G_2^*$. Raising twice yields the weight-$6$ almost-holomorphic cusp form $\widehat{P}(\tau) = 72\,\delta_4\delta_2(\widehat{E}_2) = \prod_{k=1}^3(\widehat{E}_2 + X_k)$, vanishing identically at $\tau = i$ ($G_2^*(i) + e_2(i) = 0$). |
| **Thm. III.1** | **Hecke Correspondences $T_p$: Exact Closure at $s = +1$ vs. Universal Obstruction for $s \neq 1$** | `[PROVED]` + `[NULL]` + `[NUMERICAL]` ($10^{-49}$–$10^{-60}$) | Via the exact Weierstrass $p$-isogeny sum $\sum_{j=0}^p \wp(u;\widetilde{\Lambda}_j) = p\wp(u;\Lambda) + p^2\wp(pu;\Lambda)$, the geometric Hecke trace $T_p^{\mathrm{geo}}$ **preserves the $s = +1$ universal vector extension $E^\natural$ in $H^1_{\mathrm{dR}}(E_\Lambda)$ and on all periods**, inducing the exact Möbius rank flow $c_{T_p\cdot q} = p\,c_q$ (dual sublattice $c \mapsto p^{-1}c$) modulo the explicit $\Lambda$-periodic coboundary $-q\,d(p\zeta(pu) - p^2\zeta(u))$. Conversely, for $s = -1$ (and every $s \neq 1$), $T_p^{\mathrm{geo}}$ **fails closure** (`[NULL]`): poles explode to a degree-$2p(p+1)$ Hecke divisor $D_p(q)$, and period closure is obstructed by the exact Hecke eigenvalue mismatch $\frac{3(p-1)^2}{4} > 0$ (plus non-modularity of the $c^{-5/2}$ term). |
| **Thm. IV.1** | **$\Gamma(2)$ Modular Geometry, Cocycle Equivariance & Trajectories of 2-Torsion Walls $q_k(\tau)$** | `[PROVED]` + `[NUMERICAL]` ($10^{-50}$–$10^{-51}$) | The three 2-torsion walls $q_k(\tau) = \frac{-e_k}{1-e_k}$ form an $\mathrm{SL}_2(\mathbb{Z})$-equivariant 3-sheeted cover under the $s = -1$ cocycle ($\gamma\cdot_{-1} q_k(\gamma\tau) = q_{\sigma_\gamma(k)}(\tau)$, fixed sheetwise by $\Gamma(2)$), with strict weight-$0$ $\Gamma(2)$ cross-ratio $\operatorname{CR}(1, q_3; q_1, q_2) = \lambda(\tau)$ and wall ratios in $\mathbb{Q}(\lambda)$. Tracks complete trajectories, pole moduli ($T_2^* \approx 0.73863$, $T_1^* \approx 0.65234$ in $\omega_1 = 1$ gauge), cusp limits, rotated-square circle $|q_{2,3}-\frac{1}{2}| = \frac{1}{2}$, and exact rhombic complementarity $q_1(\tau) + q_{\max}(\tau) = 1$. |

---

## 0. Standing Conventions & Modular Normalizations

We retain the unified notation of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) §0, [`suqrab_master_space.md`](./suqrab_master_space.md) §0, and [`suqr_geometry.md`](./suqr_geometry.md) §0:
- A lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z} \subset \mathbb{C}$ with $\tau := \omega_3/\omega_1 \in \mathbb{H} := \{\operatorname{Im} z > 0\}$ has modular nome $q_\tau := e^{2\pi i\tau}$, Jacobi nome $q_{\mathrm{jac}} := e^{\pi i\tau}$ ($q_\tau = q_{\mathrm{jac}}^2$), and third half-period $\omega_2 := \omega_1 + \omega_3$. Two canonical gauges are used:
  - **Normalized modular gauge ($\Lambda_\tau := \mathbb{Z} + \tau\mathbb{Z}$):** $2\omega_1 = 1$ ($\omega_1 = \frac{1}{2}$), $2\omega_3 = \tau$ ($\omega_3 = \frac{\tau}{2}$), $\operatorname{Area}(\Lambda_\tau) = \operatorname{Im}\tau =: y > 0$.
  - **Unit half-period gauge ($\omega_1 = 1$):** $\Lambda = 2\mathbb{Z} + 2\tau\mathbb{Z}$, $\operatorname{Area}(\Lambda) = 4y$.
- The classical Eisenstein series ($D := q_\tau\frac{d}{dq_\tau} = \frac{1}{2\pi i}\frac{d}{d\tau}$) and Jacobi theta constants $\vartheta_2(\tau) = \sum_{n\in\mathbb{Z}} q_{\mathrm{jac}}^{(n+1/2)^2}$, $\vartheta_3(\tau) = \sum_{n\in\mathbb{Z}} q_{\mathrm{jac}}^{n^2}$, $\vartheta_4(\tau) = \sum_{n\in\mathbb{Z}} (-1)^n q_{\mathrm{jac}}^{n^2}$ satisfy $\vartheta_3^4 = \vartheta_2^4 + \vartheta_4^4$, modular lambda function $\lambda(\tau) := \frac{e_2 - e_3}{e_1 - e_3} = \frac{\vartheta_2^4}{\vartheta_3^4}$, and:
  $$E_2(\tau) = 1 - 24\sum_{n=1}^\infty \sigma_1(n) q_\tau^n, \qquad E_4(\tau) = \frac{\vartheta_2^8 + \vartheta_3^8 + \vartheta_4^8}{2}, \qquad E_6(\tau) = \frac{(\vartheta_2^4 + \vartheta_3^4)(\vartheta_3^4 + \vartheta_4^4)(\vartheta_4^4 - \vartheta_2^4)}{2},$$
  $$j(\tau) = 1728\,\frac{E_4(\tau)^3}{E_4(\tau)^3 - E_6(\tau)^2} = 1728\,\frac{g_2^3}{\Delta} \qquad \bigl(\Delta := g_2^3 - 27 g_3^2\bigr).$$
- For any lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$, the Weierstrass invariants $(e_1, e_2, e_3, g_2, g_3, \eta_1, \eta_3)$ are given in terms of $\tau = \omega_3/\omega_1$ and $\omega_1$ by:
  $$\eta_1 = \frac{\pi^2}{12\omega_1}\,E_2(\tau), \qquad e_k = \frac{\pi^2}{12\omega_1^2}\,X_k(\tau), \qquad g_2 = \frac{\pi^4}{12\omega_1^4}\,E_4(\tau), \qquad g_3 = \frac{\pi^6}{216\omega_1^6}\,E_6(\tau), \tag{0.1}$$
  where the three weight-$2$ $\Gamma(2)$ root forms $X_k(\tau) := \frac{12\omega_1^2}{\pi^2} e_k$ are explicitly:
  $$X_1(\tau) = \vartheta_3(\tau)^4 + \vartheta_4(\tau)^4, \qquad X_2(\tau) = \vartheta_2(\tau)^4 - \vartheta_4(\tau)^4, \qquad X_3(\tau) = -\bigl(\vartheta_2(\tau)^4 + \vartheta_3(\tau)^4\bigr). \tag{0.2}$$
- Ramanujan's differential identities read:
  $$D E_2 = \frac{E_2^2 - E_4}{12}, \qquad D E_4 = \frac{E_2 E_4 - E_6}{3}, \qquad D E_6 = \frac{E_2 E_6 - E_4^2}{2}. \tag{0.3}$$
- Standard $\mathrm{SL}_2(\mathbb{Z})$ fundamental domain: $\mathcal{F} := \bigl\{\tau \in \mathbb{H} : |\operatorname{Re}\tau| \le \frac{1}{2},\; |\tau| \ge 1\bigr\}$.

---

## Part I — Full Quasi-Modular Locus of the Cusp Equation $\eta_1 + \omega_1 e_1 = 0$ in $\mathbb{H}$

In [`suqrab_master_space.md`](./suqrab_master_space.md) Theorem II.2, the origin-gauge elliptic Shell–Thron cusp catastrophe at $s = 1$ was governed by the single modular invariant $\eta_1 + \omega_1 e_1 = 0$, which admits a unique rhombic root $\tau_{\mathrm{cusp}} = \frac{1}{2} + i T_{\mathrm{cusp}}$ ($T_{\mathrm{cusp}} \approx 0.354730$). We now lift this equation to the entire upper half-plane $\mathbb{H}$ and uncover its exact quasi-modular and Ramanujan-differential structure.

### I.1 Exact Quasi-Modular Formulation & $\Gamma_0(2)$ Transformation Law

Note carefully by homogeneity (weight $+1$ for $\eta_1$ and $\omega_1 e_1$, weight $-1$ for $\omega_1$) that the scale-invariant weight-$2$ quasi-modular normalization of $\eta_1 + \omega_1 e_1$ carries the prefactor $\frac{12\omega_1}{\pi^2}$ (not $\frac{12\omega_1^2}{\pi^2}$, which corresponds to $\eta_1/\omega_1 + e_1$). Define the three branch cusp forms on $\mathbb{H}$:
$$F_k(\tau) := \frac{12\omega_1}{\pi^2}\bigl(\eta_1(\tau) + \omega_1(\tau) e_k(\tau)\bigr) = E_2(\tau) + X_k(\tau) \qquad (k = 1, 2, 3), \tag{I.1}$$
with $F_{\mathrm{cusp}}(\tau) := F_1(\tau)$.

**Theorem I.1 (Exact $E_2$-splitting of the three cusp branches and $\Gamma_0(2)$ quasi-modularity; `[PROVED]`, `[NUMERICAL]` to $10^{-50}$).**
*For every $\tau \in \mathbb{H}$:*
1. **Exact $E_2$-difference identities:**
   $$\begin{aligned}
   F_1(\tau) &= E_2(\tau) + \vartheta_3(\tau)^4 + \vartheta_4(\tau)^4 = 4 E_2(2\tau) - E_2(\tau) = 3\left[1 + 8\sum_{n=1}^{\infty} \frac{(-1)^{n-1}\,n\,q_\tau^n}{1 - q_\tau^n}\right], \\
   F_2(\tau) &= E_2(\tau) + \vartheta_2(\tau)^4 - \vartheta_4(\tau)^4 = E_2\!\left(\frac{\tau + 1}{2}\right) - E_2(\tau), \\
   F_3(\tau) &= E_2(\tau) - \vartheta_2(\tau)^4 - \vartheta_3(\tau)^4 = E_2\!\left(\frac{\tau}{2}\right) - E_2(\tau).
   \end{aligned} \tag{I.2}$$
   *In particular, $F_1 + F_2 + F_3 = 3 E_2(\tau)$ recovers the weight-$2$ Hecke relation $4E_2(2\tau) + E_2(\frac{\tau}{2}) + E_2(\frac{\tau+1}{2}) = 6 E_2(\tau)$.*
2. **$\Gamma_0(2)$ and $\mathrm{SL}_2(\mathbb{Z})$ quasi-modular transformation laws:**
   - *For every $\gamma = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \Gamma_0(2)$ ($2 \mid c$), $F_1$ is a **weight-$2$, depth-$1$ quasi-modular form for $\Gamma_0(2)$** carrying the exact same modular anomaly as $E_2$:*
     $$F_1\!\left(\frac{a\tau + b}{c\tau + d}\right) = (c\tau + d)^2\,F_1(\tau) + \frac{6c(c\tau + d)}{\pi i}. \tag{I.3}$$
   - *For every $\gamma \in \Gamma(2)$, each $F_k$ ($k = 1, 2, 3$) individually satisfies (I.3). Under the full $\mathrm{SL}_2(\mathbb{Z})$ generators $T(\tau) = \tau + 1$ and $S(\tau) = -1/\tau$:*
     $$T: (F_1, F_2, F_3)(\tau + 1) = (F_1, F_3, F_2)(\tau), \qquad S: F_k(-1/\tau) = \tau^2\,F_{\sigma_S(k)}(\tau) + \frac{6\tau}{\pi i}, \tag{I.4}$$
     *where $\sigma_S = (1\;3)$ swaps $1 \leftrightarrow 3$ and fixes $2$.*

*Proof.*
(1) From [`suqrab_master_space.md`](./suqrab_master_space.md) (II.7) and (0.1), $\frac{12\omega_1}{\pi^2}(\eta_1 + \omega_1 e_1) = 3 + 24\sum_{n=1}^\infty \frac{(-1)^{n-1} n q_\tau^n}{1 - q_\tau^n}$. Splitting into all $n$ minus twice even $n = 2m$:
$$\sum_{n=1}^\infty \frac{(-1)^{n-1} n q_\tau^n}{1 - q_\tau^n} = \sum_{n=1}^\infty \frac{n q_\tau^n}{1 - q_\tau^n} - 2\sum_{m=1}^\infty \frac{2m\,q_\tau^{2m}}{1 - q_\tau^{2m}} = \frac{1 - E_2(\tau)}{24} - 4\,\frac{1 - E_2(2\tau)}{24},$$
giving $F_1(\tau) = 3 + (1 - E_2(\tau)) - 4(1 - E_2(2\tau)) = 4 E_2(2\tau) - E_2(\tau)$ and simultaneously $X_1(\tau) = \vartheta_3^4 + \vartheta_4^4 = 4E_2(2\tau) - 2E_2(\tau)$.
Applying $S : \tau \mapsto -1/\tau$, the classical theta laws $\vartheta_3(-1/\tau)^4 = -\tau^2\vartheta_3(\tau)^4$ and $\vartheta_4(-1/\tau)^4 = -\tau^2\vartheta_2(\tau)^4$ give $X_1(-1/\tau) = -\tau^2(\vartheta_3^4 + \vartheta_2^4) = \tau^2 X_3(\tau)$. On the other hand, using $E_2(-1/z) = z^2 E_2(z) + \frac{6z}{\pi i}$ at $z = \tau/2$ and $z = \tau$:
$$X_1(-1/\tau) = 4E_2(-2/\tau) - 2E_2(-1/\tau) = 4\left(\frac{\tau^2}{4}E_2(\tau/2) + \frac{3\tau}{\pi i}\right) - 2\left(\tau^2 E_2(\tau) + \frac{6\tau}{\pi i}\right) = \tau^2\bigl(E_2(\tau/2) - 2E_2(\tau)\bigr).$$
Dividing by $\tau^2$ gives $X_3(\tau) = E_2(\tau/2) - 2E_2(\tau)$, hence $F_3(\tau) = E_2(\tau) + X_3(\tau) = E_2(\tau/2) - E_2(\tau)$. Finally, shifting $\tau \mapsto \tau + 1$ swaps $\vartheta_3 \leftrightarrow \vartheta_4$ and multiplies $\vartheta_2^4 \mapsto -\vartheta_2^4$, sending $X_3(\tau + 1) = -(-\vartheta_2^4 + \vartheta_4^4) = \vartheta_2^4 - \vartheta_4^4 = X_2(\tau)$, so $F_2(\tau) = F_3(\tau + 1) = E_2(\frac{\tau+1}{2}) - E_2(\tau)$.

(2) Since $X_1(\tau) = 2(2E_2(2\tau) - E_2(\tau)) \in M_2(\Gamma_0(2))$ is a genuine holomorphic modular form of weight $2$ for $\Gamma_0(2)$ (its $S$-anomalies cancel identically for $c = 2c'$: $2\cdot\frac{6c'}{\pi i} - \frac{6(2c')}{\pi i} = 0$), $F_1 = E_2 + X_1$ inherits the exact transformation anomaly of $E_2$, proving (I.3). Similarly $X_1, X_2, X_3 \in M_2(\Gamma(2))$ are permuted by $\mathrm{SL}_2(\mathbb{Z})/\Gamma(2) \cong S_3$ via $T \mapsto (2\;3)$ and $S \mapsto (1\;3)$, yielding (I.4). $\blacksquare$

---

### I.2 Flagship Theorem: The Symmetrized Cusp Polynomial $P(\tau) = 72\,D^2 E_2(\tau)$ and Global Zero Locus

Multiplying the three branches $F_1, F_2, F_3$ removes the $\Gamma(2)$ level structure and produces an $\mathrm{SL}_2(\mathbb{Z})$ quasi-modular form of weight $6$ and depth $3$:
$$P(\tau) := F_1(\tau)\,F_2(\tau)\,F_3(\tau) = \prod_{k=1}^{3}\bigl(E_2(\tau) + X_k(\tau)\bigr). \tag{I.5}$$
Its zero locus $\mathcal{Z}_{\mathrm{cusp}} := \{\tau \in \mathbb{H} : P(\tau) = 0\} = \bigcup_{k=1}^3 \{\eta_1 + \omega_1 e_k = 0\}$ is the complete 3-branch cusp locus in $\mathbb{H}$.

**Theorem I.2 (Exact Ramanujan inflection identity and global zero locus of $\mathcal{Z}_{\mathrm{cusp}}$; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to $10^{-50}$).**
1. **Exact polynomial and Ramanujan differential identity (`[PROVED]`):** *For all $\tau \in \mathbb{H}$,*
   $$P(\tau) = E_2(\tau)^3 - 3 E_4(\tau) E_2(\tau) + 2 E_6(\tau) = 72\,D^2 E_2(\tau) = -\frac{18}{\pi^2}\,\frac{d^2 E_2}{d\tau^2}(\tau) = -1728\sum_{n=1}^{\infty} n^2 \sigma_1(n)\,q_\tau^n. \tag{I.6}$$
   *Consequently, the full 3-branch elliptic cusp locus $\mathcal{Z}_{\mathrm{cusp}}$ is **identically the inflection locus of the weight-$2$ quasi-modular Eisenstein series $E_2(\tau)$** (equivalently the zeros of $D^3\ln\Delta(\tau) = 0$):*
   $$\bigl(\eta_1 + \omega_1 e_1\bigr)\bigl(\eta_1 + \omega_1 e_2\bigr)\bigl(\eta_1 + \omega_1 e_3\bigr) = 0 \quad \Longleftrightarrow \quad \frac{d^2 E_2}{d\tau^2}(\tau) = 0.$$
2. **Depth-3 $\mathrm{SL}_2(\mathbb{Z})$ transformation & non-invariance of $\mathcal{Z}_{\mathrm{cusp}}$ (`[PROVED]` + `[NULL]` for $\mathrm{SL}_2(\mathbb{Z})$-invariance of zeros):** *$P(\tau + 1) = P(\tau)$, while under $S : \tau \mapsto -1/\tau$,*
   $$P(-1/\tau) = \tau^6 P(\tau) + 3\tau^5\left(\frac{6}{\pi i}\right)\bigl(E_2(\tau)^2 - E_4(\tau)\bigr) + 3\tau^4\left(\frac{6}{\pi i}\right)^2 E_2(\tau) + \tau^3\left(\frac{6}{\pi i}\right)^3. \tag{I.7}$$
   *Because the depth-$3$ anomaly terms do not vanish on $\mathcal{Z}_{\mathrm{cusp}}$, the zero locus $\mathcal{Z}_{\mathrm{cusp}} \subset \mathbb{H}$ is **$\mathbb{Z}$-periodic ($T$-invariant) but NOT $\mathrm{SL}_2(\mathbb{Z})$-invariant** (reflecting that $\eta_1 + \omega_1 e_k = 0$ depends on the chosen primitive $A$-period $\omega_1$).*
3. **Global zero structure in $\mathcal{F}$ and $\mathbb{H}/\mathbb{Z}$ (`[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to 45 digits):**
   - *On the entire imaginary axis $\tau = iT$ ($T > 0$): $P(iT) = -1728\sum_{n\ge 1} n^2\sigma_1(n)e^{-2\pi n T} < 0$ strictly (zero roots).*
   - *On the entire rhombic axis $\tau = \frac{1}{2} + iT$ ($T > 0$): $F_2 F_3 = |F_2|^2 > 0$ strictly (as $e_3 = \bar e_2 \notin \mathbb{R}$ and $E_2 \in \mathbb{R}$), so $P(\frac{1}{2} + iT) = 0 \iff F_1(\frac{1}{2} + iT) = 0 \iff T = T_{\mathrm{cusp}}$, giving a **unique root**:*
     $$T_{\mathrm{cusp}} = 0.354729892522431290272862168444794710497962185\ldots$$
   - *Inside the entire standard fundamental domain $\mathcal{F}$: $P(\tau)$ has **ZERO finite zeros** (its only zero in $\overline{\mathcal{F}}$ is the simple zero at the cusp $i\infty$; verified by exact tail domination for $\operatorname{Im}\tau \ge 2.5$ and argument-principle winding number $N_{\mathcal{F}}(P) = 0$ to $7.7 \times 10^{-26}$ with $\min_{\partial\mathcal{F}}|P| > 2.6 \times 10^{-4}$).*
   - *Inside the entire half-plane $\{\operatorname{Im}\tau > T_{\mathrm{cusp}}\}$: $P(\tau)$ has **ZERO finite zeros** ($N_{[0,1]\times[0.356, 2.5]}(P) = 0$, $N_{[0,1]\times[0.350, 2.5]}(P) = 1$, $N_{[0,1]\times[0.350, 2.5]}(F_1) = 1$, $N_{[0,1]\times[0.350, 2.5]}(F_2 F_3) = 0$). Thus **$\tau_{\mathrm{cusp}} = \frac{1}{2} + i T_{\mathrm{cusp}} \pmod{\mathbb{Z}}$ is the unique highest-imaginary-part finite zero of $E_2''(\tau)$ in $\mathbb{H}/\mathbb{Z}$**!*
   - *Under $\gamma = TS = \begin{pmatrix} 1 & -1 \\ 1 & 0 \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$, $\tau_{\mathrm{cusp}}$ maps onto the **unit-circle boundary arc $|\tau| = 1$** of $\mathcal{F}$ at*
     $$\tau_{\mathrm{cusp}}^{\mathcal{F}} := 1 - \frac{1}{\tau_{\mathrm{cusp}}} = \frac{T_{\mathrm{cusp}}^2 - \frac{1}{4}}{T_{\mathrm{cusp}}^2 + \frac{1}{4}} + i\,\frac{T_{\mathrm{cusp}}}{T_{\mathrm{cusp}}^2 + \frac{1}{4}} = -0.330377069988545320653050709317\ldots + 0.94384903010268746411181527369\ldots i,$$
     *with exact $j$-invariant*
     $$j(\tau_{\mathrm{cusp}}) = j(\tau_{\mathrm{cusp}}^{\mathcal{F}}) = 243.797314897837969891817255037907505185592954\ldots \in (0, 1728). \tag{I.8}$$

*Proof.*
(1) From $4(x-e_1)(x-e_2)(x-e_3) = 4x^3 - g_2 x - g_3$ and (0.1), the normalized roots $X_k = \frac{12\omega_1^2}{\pi^2} e_k$ satisfy
$$X_1 + X_2 + X_3 = 0, \qquad X_1 X_2 + X_2 X_3 + X_3 X_1 = -\left(\frac{12\omega_1^2}{\pi^2}\right)^2\frac{g_2}{4} = -3 E_4(\tau), \qquad X_1 X_2 X_3 = \left(\frac{12\omega_1^2}{\pi^2}\right)^3\frac{g_3}{4} = 2 E_6(\tau).$$
Expanding $\prod_{k=1}^3(E_2 + X_k)$ yields $E_2^3 - 3E_4 E_2 + 2E_6$. Differentiating $D E_2 = \frac{E_2^2 - E_4}{12}$ via Ramanujan's identities (0.3) gives
$$D^2 E_2 = \frac{1}{12}\bigl(2E_2 D E_2 - D E_4\bigr) = \frac{1}{12}\left(\frac{E_2(E_2^2 - E_4)}{6} - \frac{E_2 E_4 - E_6}{3}\right) = \frac{E_2^3 - 3E_4 E_2 + 2E_6}{72} = \frac{P(\tau)}{72}.$$
Using $D = \frac{1}{2\pi i}\frac{d}{d\tau}$ and $E_2 = 1 - 24\sum_{n\ge 1}\sigma_1(n) q_\tau^n$ immediately gives $P(\tau) = -\frac{18}{\pi^2} E_2''(\tau) = -1728\sum_{n\ge 1} n^2\sigma_1(n) q_\tau^n$.

(2) By (I.4), $\tau^{-6}P(-1/\tau) = \prod_{k=1}^3(F_k + \xi)$ with $\xi := \frac{6}{\pi i\tau}$. Using $\sum F_k = 3E_2$ and $\sum_{j<k} F_j F_k = 3E_2^2 + \sum_{j<k} X_j X_k = 3(E_2^2 - E_4)$ gives (I.7) (equivalently obtained by differentiating $E_2(-1/\tau) = \tau^2 E_2(\tau) + \frac{6\tau}{\pi i}$ twice in $\tau$).

(3) On $\tau = iT$, $q_\tau = e^{-2\pi T} > 0 \implies P(iT) < 0$. On $\tau = \frac{1}{2} + iT$, $E_2 \in \mathbb{R}$ and $X_3 = \overline{X_2} \notin \mathbb{R}$, so $F_2 F_3 = |E_2 + X_2|^2 > 0$, reducing $P = 0$ to $F_1 = 0$, whose unique root $T_{\mathrm{cusp}}$ was proved in [`suqrab_master_space.md`](./suqrab_master_space.md) Theorem II.2(3). For $\operatorname{Im}\tau \ge 2.5$, $|q_\tau| \le e^{-5\pi} < 1.51 \times 10^{-7}$, and $\sigma_1(n) \le n^2$ gives $\sum_{n\ge 2} n^2\sigma_1(n)|q_\tau|^{n-1} \le \sum_{n\ge 2} n^4 (1.51\times 10^{-7})^{n-1} < 3\times 10^{-6} < 1$, so $P(\tau) = -1728 q_\tau(1 + \sum_{n\ge 2} n^2\sigma_1(n)q_\tau^{n-1}) \neq 0$ for all $\operatorname{Im}\tau \ge 2.5$. On the compact domains $\mathcal{F} \cap \{\operatorname{Im}\tau \le 2.5\}$, $[0, 1]\times[0.356, 2.5]$, and $[0, 1]\times[0.350, 2.5]$, `verify_modular_picard_fuchs.py` (Check I.4) evaluates the exact argument-principle winding integrals (bounded away from zero on all boundaries) to $0$, $0$, and $1$ respectively. Finally, $|1 - \frac{1}{1/2 + iT}| = |\frac{-1/2 + iT}{1/2 + iT}| = 1$ for every $T > 0$, and $T_{\mathrm{cusp}} \in (\frac{1}{2\sqrt{3}}, \frac{1}{2})$ places $\operatorname{Re}(\tau_{\mathrm{cusp}}^{\mathcal{F}}) \in (-\frac{1}{2}, 0)$ on the left unit-circle boundary arc of $\mathcal{F}$, where $g_2 < 0$ and $\Delta < 0 \implies j \in (0, 1728)$. $\blacksquare$

---

## Part II — Exact Picard–Fuchs Differential Equations on $\mathcal{M}_7$

### II.1 Exact Picard–Fuchs ODEs in $c = c_q$ and $q$ for the $s = -1$ 3rd-Kind Period $\Pi_A(-1, q; \tau)$

Fix a smooth lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\Delta \neq 0$). Recall from [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) §1.1 that for $s = -1$, $c := c_q = \frac{q}{1-q}$, and any homology cycle $\gamma \in H_1(E_\tau \setminus \{\pm p\}; \mathbb{Z})$ (where $\wp(p) = -c$, with periods $\omega_\gamma := \frac{1}{2}\oint_\gamma du$, $\eta_\gamma := -\frac{1}{2}\oint_\gamma \wp(u)\,du$, so $\omega_{\gamma_A} = \omega_1, \eta_{\gamma_A} = \eta_1$ and $\omega_{\gamma_{\mathrm{res}}} = \eta_{\gamma_{\mathrm{res}}} = 0$):
$$\Pi_\gamma(-1, q; \tau) = \oint_\gamma \frac{\wp(u)}{(1-q)\wp(u) + q}\,du = \frac{2\omega_\gamma - c\,J_\gamma(c)}{1 - q}, \qquad J_\gamma(c) := \oint_\gamma \frac{du}{\wp(u) + c}. \tag{II.1}$$
Set
$$P_3(c) := f(-c) = -4c^3 + g_2 c - g_3 = -4\prod_{k=1}^3(c + e_k), \tag{II.2}$$
$$Q_3(q) := (1 - q)^3 P_3\!\left(\frac{q}{1 - q}\right) = -4q^3 + g_2 q(1 - q)^2 - g_3(1 - q)^3 = -4\prod_{k=1}^3\bigl((1 - e_k)q + e_k\bigr), \tag{II.3}$$
and $U(q) := (1 - q)\,Q_3(q)$. The roots of $Q_3(q) = 0$ are **precisely the three 2-torsion walls** $q_k = \frac{-e_k}{1 - e_k}$ ($k = 1, 2, 3$).

**Theorem II.1 (Exact 1st-order inhomogeneous and 3rd-order Fuchsian Picard–Fuchs ODEs at $s = -1$; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to $10^{-45}$–$10^{-50}$).**
*For every smooth elliptic curve $E_\tau$ ($\Delta \neq 0$) and every cycle $\gamma \in H_1(E_\tau \setminus \{\pm p\}; \mathbb{Z})$:*
1. **Exact 1st-order inhomogeneous and minimal 3rd-order Fuchsian ODE in $c = c_q$ (`[PROVED]`):** *$J_\gamma(c)$ satisfies*
   $$P_3(c)\,J_\gamma'(c) + \frac{1}{2} P_3'(c)\,J_\gamma(c) = \sqrt{P_3(c)}\,\frac{d}{dc}\!\Bigl(\sqrt{P_3(c)}\,J_\gamma(c)\Bigr) = 4\bigl(\eta_\gamma - c\,\omega_\gamma\bigr), \tag{II.4}$$
   *and the 3-dimensional period space $\operatorname{span}_{\mathbb{C}}\{J_A, J_B, J_{\mathrm{res}}\}$ is the exact solution space of the **minimal 4-singularity 3rd-order Fuchsian Picard–Fuchs ODE**:*
   $$P_3(c)\,J'''(c) + \frac{5}{2} P_3'(c)\,J''(c) + 2 P_3''(c)\,J'(c) + \frac{1}{2} P_3'''(c)\,J(c) = 0 \tag{II.5}$$
   *(with $P_3''' \equiv -24$). Its complete Riemann $P$-scheme has **zero apparent singularities** and satisfies Fuchs's relation $\sum \rho = \frac{3\cdot 2}{2}(4 - 2) = 6$:*
   $$P_J\left\{\begin{matrix} -e_1 & -e_2 & -e_3 & \infty \\ \hline -\frac{1}{2} & -\frac{1}{2} & -\frac{1}{2} & 1 \\ 0 & 0 & 0 & \frac{3}{2} \\ 1 & 1 & 1 & 2 \end{matrix}\; ;\; c\right\}, \tag{II.6}$$
   *with **zero logarithms** at all four singular points ($J_A, J_B$ are holomorphic across every 2-torsion wall $c = -e_k$, while $J_{\mathrm{res}} = \frac{2\pi i}{\sqrt{P_3(c)}}$ carries the pure algebraic exponent $-\frac{1}{2}$).*

2. **Exact 1st-order inhomogeneous and 3rd-order Fuchsian ODE directly in $q$ (`[PROVED]` + `[PROVED (computer-assisted)]`):** *$\Pi_\gamma(q) := \Pi_\gamma(-1, q; \tau)$ satisfies the exact 1st-order inhomogeneous ODE*
   $$q\,U(q)\,\Pi_\gamma'(q) + \left(\frac{1}{2} q\,U'(q) - U(q)\right)\Pi_\gamma(q) = (1 - q)\bigl(2 g_3(1 - q) - g_2 q\bigr)\,\omega_\gamma - 4 q^2\,\eta_\gamma, \tag{II.7}$$
   *equivalently $\frac{d}{dq}\!\left(\frac{\sqrt{U(q)}}{q}\,\Pi_\gamma(q)\right) = \frac{(1-q)(2g_3(1-q) - g_2 q)\omega_\gamma - 4q^2\eta_\gamma}{q^2\sqrt{U(q)}}$. Eliminating $(\omega_\gamma, \eta_\gamma)$ produces the exact **3rd-order homogeneous Fuchsian Picard–Fuchs ODE** $\sum_{j=0}^3 c_j(q)\Pi^{(j)}(q) = 0$ whose leading coefficient is*
   $$c_3(q) = 2\,q^3(1 - q)\bigl((g_2 + 4g_3)q - 4g_3\bigr)\,Q_3(q). \tag{II.8}$$
   *Its complete Riemann $P$-scheme on $\mathbb{P}^1_q$ (for generic $g_2 g_3 \neq 0$, $g_2 + 4g_3 \neq 0$, $g_2 + g_3 \neq 4$) has $7$ regular singular points — the $4$ genuine singularities $\{q_1, q_2, q_3, 1\}$ plus $3$ apparent/coordinate singularities $\{0, q_{\mathrm{app}}, \infty\}$ where $q_{\mathrm{app}} := \frac{4g_3}{g_2 + 4g_3}$ ($c_{\mathrm{app}} = \frac{4g_3}{g_2}$) — satisfying Fuchs's relation $\sum\rho = \frac{3\cdot 2}{2}(7 - 2) = 15$:*
   $$P_\Pi\left\{\begin{matrix} q_1 & q_2 & q_3 & 1 & 0 & q_{\mathrm{app}} & \infty \\ \hline -\frac{1}{2} & -\frac{1}{2} & -\frac{1}{2} & -\frac{1}{2} & 0 & 0 & 1 \\ 0 & 0 & 0 & 0 & 1 & 1 & 2 \\ 1 & 1 & 1 & 1 & 2 & 3 & 3 \end{matrix}\; ;\; q\right\}, \tag{II.9}$$
   *with exact residue solution $\Pi_{\mathrm{res}}(q) = -\frac{2\pi i\,q}{\sqrt{(1 - q)Q_3(q)}}$ and **zero logarithms** everywhere on $\mathbb{P}^1_q$.*

*Proof.*
(1) Put $x := \wp(u)$ and $y := x + c$. Expanding $\wp'' = 6(y-c)^2 - \frac{g_2}{2} = 6y^2 - 12cy - \frac{1}{2}P_3'(c)$ and $\wp'^2 = 4(y-c)^3 - g_2(y-c) - g_3 = 4y^3 - 12cy^2 - P_3'(c)y + P_3(c)$ yields the exact de Rham reduction identity on $E_\tau \setminus \{\pm p, O\}$:
$$\frac{d}{du}\!\left(\frac{\wp'(u)}{\wp(u) + c}\right) = \frac{\wp''(u)}{\wp(u) + c} - \frac{\wp'(u)^2}{(\wp(u) + c)^2} = 2\wp(u) + 2c + \frac{P_3'(c)}{2(\wp(u) + c)} - \frac{P_3(c)}{(\wp(u) + c)^2}. \tag{II.10}$$
Since $\frac{\wp'}{\wp+c}$ is single-valued meromorphic on $E_\tau$, its integral around any closed cycle $\gamma \in H_1(E_\tau \setminus \{\pm p, O\})$ vanishes identically. Substituting $\oint_\gamma du = 2\omega_\gamma$, $\oint_\gamma \wp\,du = -2\eta_\gamma$, and $J_\gamma'(c) = -\oint_\gamma \frac{du}{(\wp+c)^2}$ yields (II.4). Applying $\frac{d^2}{dc^2}$ kills the linear RHS $4(\eta_\gamma - c\omega_\gamma)$ and gives (II.5).

At any simple root $c_0 = -e_k$ of $P_3(c)$, the indicial equation of (II.5) is $\rho(\rho-1)(\rho-2) + \frac{5}{2}\rho(\rho-1) = \rho(\rho-1)(\rho + \frac{1}{2}) = 0 \implies \rho \in \{-\frac{1}{2}, 0, 1\}$. Because $\sqrt{P_3(c)} J_\gamma(c) = \int \frac{4(\eta_\gamma - c\omega_\gamma)}{\sqrt{P_3(c)}}\,dc$ expands in odd powers of $\sqrt{c - c_0}$ near $c_0$, dividing by $\sqrt{P_3(c)}$ produces a purely holomorphic power series in $(c - c_0)$ with zero logarithm. At $c = \infty$, substituting $J \sim c^{-\mu}$ into (II.5) gives $-4(-\mu)(-\mu-1)(-\mu-2) - 30(-\mu)(-\mu-1) - 48(-\mu) - 12 = 2(\mu - 1)(\mu - 2)(2\mu - 3) = 0 \implies \mu \in \{1, \frac{3}{2}, 2\}$, matching the exact asymptotic expansion $J_\gamma(c) = \frac{2\omega_\gamma}{c} + \frac{2\eta_\gamma}{c^2} + O(c^{-3})$ ($\mu = 1, 2$) and $J_{\mathrm{res}} \sim c^{-3/2}$ ($\mu = \frac{3}{2}$). Since $\omega_1\eta_3 - \omega_3\eta_1 = -\frac{i\pi}{2} \neq 0$, $\{J_A, J_B, J_{\mathrm{res}}\}$ are linearly independent and span all solutions of (II.5).

(2) Substituting $J_\gamma(c) = \frac{2\omega_\gamma - y_\gamma(c)}{c}$ with $y_\gamma(c) = (1-q)\Pi_\gamma(q)$ into (II.4) cancels the $c^3\omega_\gamma$ terms identically ($-2(-4c^3) + c(-12c^2) + 4c^3 = 0$), yielding
$$c\,P_3(c)\,y_\gamma'(c) + \left(\frac{1}{2} c\,P_3'(c) - P_3(c)\right) y_\gamma(c) = (2g_3 - g_2 c)\,\omega_\gamma - 4c^2\,\eta_\gamma.$$
Changing variables to $q$ via $c = \frac{q}{1-q}$, $\frac{d}{dc} = (1-q)^2\frac{d}{dq}$, and $U(q) = (1-q)^4 P_3(c)$ directly yields (II.7) (verified in `SymPy`, Check II.1b). Dividing (II.7) by $-4q^2$, differentiating to kill $\eta_\gamma$, dividing by $\frac{d}{dq}\!\left(\frac{(1-q)(2g_3(1-q) - g_2 q)}{-4q^2}\right) = \frac{(g_2 + 4g_3)q - 4g_3}{4q^3}$, and differentiating once more kills $\omega_\gamma$, producing the 3rd-order operator with leading coefficient (II.8) and introducing the apparent singularity at $q_{\mathrm{app}} = \frac{4g_3}{g_2 + 4g_3}$. Exact `SymPy` polynomial verification (`verify_modular_picard_fuchs.py`, Checks II.1c, II.1h) confirms $\Pi_{\mathrm{res}} = q/\sqrt{U}$ is annihilated identically and computes every indicial polynomial in (II.9) (in particular $Q_3 \mid (2c_2 - 5c_3')$, giving $\{-\frac{1}{2}, 0, 1\}$ at every $q_k$). $\blacksquare$

*Numerical verification (`verify_modular_picard_fuchs.py`, Checks II.1d–g):* At $\tau = 1.4i$, $c = 2.0$ ($q = \frac{2}{3}$), the 1st-order ODE (II.4), 3rd-order $c$-ODE (II.5), and 3rd-order $q$-ODE (II.8) vanish on $\Pi_A(-1, q; \tau)$ to residuals $6.0 \times 10^{-50}$, $9.6 \times 10^{-46}$, and $6.7 \times 10^{-45}$, respectively.

---

### II.2 Flagship Theorem: The Bielliptic Companion $E'_\tau$, Logistic Belyi Map, Gauss Quadratic Picard–Fuchs ODE & Non-Isogeny

In [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) Theorem 1.2(2), the critical Box–Cox differentials $\omega_{0, \pm 1/2; \tau} = \wp(u)^{\pm 1/2}\,du$ descend from the bielliptic genus-$2$ curve $C_{0, 1/2} : y^2 = 4z^6 - g_2 z^2 - g_3$ to the companion elliptic curve $E'_\tau : Y^2 = x(4x^3 - g_2 x - g_3)$ with exact invariants
$$g_2(E'_\tau) = \frac{g_2^2}{12}, \qquad g_3(E'_\tau) = \frac{g_2^3 - 54 g_3^2}{216}, \qquad \Delta(E'_\tau) = \frac{g_3^2\,\Delta(E_\tau)}{16}, \qquad j(E'_\tau) = \frac{j(E_\tau)^2}{4\bigl(j(E_\tau) - 1728\bigr)}. \tag{II.11}$$
We now resolve the modular nature, exact Picard–Fuchs ODE, and period map of $E'_\tau$.

**Theorem II.2 (Logistic Belyi law, Gauss quadratic Picard–Fuchs ODE, and generic non-isogeny of $E'_\tau$; `[PROVED]` + `[NULL]` for isogeny, `[NUMERICAL]` to $10^{-49}$–$10^{-53}$).**
*Define the inverse $j$-coordinates $x := \frac{1728}{j(E_\tau)} = \frac{\Delta(E_\tau)}{g_2(E_\tau)^3}$ and $x' := \frac{1728}{j(E'_\tau)} = \frac{\Delta(E'_\tau)}{g_2(E'_\tau)^3}$. Then:*

1. **Exact Logistic Belyi Map (`[PROVED]`):** *The rational companion map $\phi(j) = \frac{j^2}{4(j - 1728)}$ is **identically the $r = 4$ logistic / Chebyshev map***
   $$x' = 4 x (1 - x), \tag{II.12}$$
   *a degree-$2$ Belyi cover $\mathbb{P}^1_x \to \mathbb{P}^1_{x'}$ ramified strictly over $x' \in \{1, \infty\}$ ($j' \in \{1728, 0\}$, with double preimages $j = 3456$ and $j = 0$) and unramified over $x' = 0$ ($j' = \infty$, with simple preimages $j = \infty$ and $j = 1728$).*

2. **Exact Gauss Hypergeometric Picard–Fuchs ODE of $E'_\tau$ in $x = 1728/j$ (`[PROVED]`):** *The normalized period $\Omega(E'_\tau) := \frac{\omega(E'_\tau)}{\pi}\bigl(12 g_2(E'_\tau)\bigr)^{1/4} = \frac{\omega(E'_\tau)}{\pi}\,g_2(E_\tau)^{1/2}$ satisfies Gauss's quadratic hypergeometric identity (valid on $|x| < \frac{1}{2}$, i.e. $|j| > 3456$):*
   $${}_2F_1\!\left(\frac{1}{12},\; \frac{5}{12};\; 1;\; \frac{1728}{j(E'_\tau)}\right) = {}_2F_1\!\left(\frac{1}{12},\; \frac{5}{12};\; 1;\; 4x(1 - x)\right) = {}_2F_1\!\left(\frac{1}{6},\; \frac{5}{6};\; 1;\; \frac{1728}{j(E_\tau)}\right), \tag{II.13}$$
   *and therefore every period $\Omega'(x)$ of $E'_\tau$ (multiplied by $g_2(E_\tau)^{1/2}/\pi$) solves the exact **2nd-order hypergeometric Picard–Fuchs ODE** in $x = 1728/j(E_\tau)$:*
   $$x(1 - x)\,\frac{d^2\Omega'}{dx^2} + (1 - 2x)\,\frac{d\Omega'}{dx} - \frac{5}{36}\,\Omega' = 0, \tag{II.14}$$
   *with Riemann $P$-scheme $\{0, 0\}$ at $x = 0$ ($j = \infty$, cusp), $\{0, 0\}$ at $x = 1$ ($j = 1728$, logarithmic nodal degeneration $\Delta(E'_\tau) = 0$), and $\{\frac{1}{6}, \frac{5}{6}\}$ at $x = \infty$ ($j = 0$, Eisenstein), and full projective monodromy group $\mathrm{PSL}_2(\mathbb{Z})$.*
   *Moreover, on rectangular lattices $\tau = iT$ ($T > T_{3456} \approx 1.25355$, where $j > 3456$), $g_3(E'_\tau) = \frac{g_2^3 - 54g_3^2}{216} < 0$ is **strictly negative**! Consequently, the short (holomorphic) half-period of $E'_\tau$ is the **imaginary** half-period:*
   $$\bigl|\omega_3(E'_\tau)\bigr| = \frac{\pi}{\sqrt{g_2(E_\tau)}}\,{}_2F_1\!\left(\frac{1}{6},\; \frac{5}{6};\; 1;\; \frac{1728}{j(E_\tau)}\right), \qquad \tau_{\mathcal{F}}(E'_\tau) = -\frac{1}{\tau_{\mathrm{real}}(E'_\tau)} = i\,\frac{\omega_1(E'_\tau)}{|\omega_3(E'_\tau)|}. \tag{II.15}$$

3. **Generic Non-Isogeny Theorem (`[PROVED]` + `[NULL]` for isogeny):** *For generic $\tau \in \mathbb{H}$, **$E'_\tau$ is NOT isogenous to $E_\tau$** (in particular, $\operatorname{Jac}(C_{0, 1/2}) \sim E_\tau \times E'_\tau$ is a split abelian surface with generically non-isogenous elliptic factors, and $\tau \mapsto \tau(E'_\tau)$ is NOT a $\mathrm{GL}_2^+(\mathbb{Q})$ modular correspondence). As $\operatorname{Im}\tau \to +\infty$, the fundamental-domain modulus $\tau_{\mathcal{F}}(E'_\tau)$ satisfies the **transcendental imaginary-shift asymptotic***
   $$q_{\tau_{\mathcal{F}}(E'_\tau)} = 4\,q_\tau + O(q_\tau^2) \quad \Longleftrightarrow \quad \tau_{\mathcal{F}}(E'_\tau) = \tau - \frac{i\ln 4}{2\pi} + O(q_\tau) \qquad \left(\frac{\ln 4}{2\pi} \approx 0.22063560015\ldots \notin \mathbb{Q}\right). \tag{II.16}$$
   *The special isolated fibers where $E'_\tau$ becomes isomorphic to $E_\tau$ or Lemniscatic are:*
   - **$E'_\tau \cong_{\mathbb{C}} E_\tau$ ($j' = j$):** *uniquely at $j = 0$ (Eisenstein) and $j = 2304$ ($\tau = i \cdot 1.153990582240249782396094\ldots$, non-CM!).*
   - **$E'_\tau$ Lemniscatic ($j' = 1728$, $g_3(E'_\tau) = 0$):** *uniquely at $j = 3456$ ($\tau = i \cdot 1.253552212972070976884072\ldots$).*

*Proof.*
(1) Substituting $j = 1728/x$ into $\phi(j) = \frac{j^2}{4(j-1728)}$ gives $x' = \frac{1728}{j'} = \frac{4\cdot 1728(1728/x - 1728)}{(1728/x)^2} = 4x(1-x)$. Its critical points are $x = \frac{1}{2}$ ($j = 3456 \mapsto j' = 1728$) and $x = \infty$ ($j = 0 \mapsto j' = 0$), while $x' = 0$ has simple roots $x = 0$ ($j = \infty$) and $x = 1$ ($j = 1728$).

(2) For any elliptic curve $E$, $g_2 = \frac{\pi^4}{12\omega_1^4}E_4(\tau)$ and the classical hypergeometric identity $E_4(\tau)^{1/4} = {}_2F_1(\frac{1}{12}, \frac{5}{12}; 1; \frac{1728}{j(\tau)})$ give $\frac{\omega(E)}{\pi}(12 g_2(E))^{1/4} = {}_2F_1(\frac{1}{12}, \frac{5}{12}; 1; x)$ for the holomorphic period at the cusp $x = 0$. For $E'_\tau$, $(12 g_2(E'_\tau))^{1/4} = (g_2(E_\tau)^2)^{1/4} = g_2(E_\tau)^{1/2}$. Now Gauss's quadratic transformation states ${}_2F_1(\alpha, \beta; \alpha + \beta + \frac{1}{2}; 4x(1-x)) = {}_2F_1(2\alpha, 2\beta; \alpha + \beta + \frac{1}{2}; x)$ on $|x| < \frac{1}{2}$. Setting $(\alpha, \beta) = (\frac{1}{12}, \frac{5}{12})$ satisfies $\alpha + \beta + \frac{1}{2} = 1$ identically, proving (II.13) and its defining Gauss hypergeometric ODE (II.14) with $a = \frac{1}{6}, b = \frac{5}{6}, c = 1$ ($a+b+1 = 2$, $ab = \frac{5}{36}$). Under pullback of $\mathrm{PSL}_2(\mathbb{Z})$ by $x' = 4x(1-x)$, the local monodromy around $j' = 1728$ ($S$, order $2$) squares to $I$ (smooth at $x = \frac{1}{2}$), the monodromy around $j' = 0$ ($ST$, order $3$) squares to $(ST)^2$ (still order $3$), and the two unramified preimages $x = 0, 1$ of $j' = \infty$ carry parabolic monodromies $T$ and $S T S^{-1}$, which generate all of $\mathrm{PSL}_2(\mathbb{Z})$ (since $T(S T S^{-1})T = S$). Finally, as $\tau = iT \to i\infty$, $E_4 \to 1$ and $E_6 \to 1$, so $g_2^3 - 54g_3^2 = \frac{\pi^{12}}{1728\omega_1^{12}}(E_4^3 - 2E_6^2) \to -\frac{\pi^{12}}{1728\omega_1^{12}} < 0$; hence $g_3(E'_\tau) < 0$ for all $j > 3456$, placing $\tau_{\mathrm{real}}(E'_\tau) \in i(0, 1)$ so the holomorphic period near $i\infty$ is $|\omega_3(E'_\tau)|$ and $\tau_{\mathcal{F}}(E'_\tau) = -1/\tau_{\mathrm{real}}(E'_\tau)$, proving (II.15).

(3) Every $N$-isogeny ($N \ge 2$) cuts out an irreducible symmetric curve $\Phi_N(j, j') = 0$ of bidegree $(\psi(N), \psi(N))$ with $\psi(N) \ge 3$, whereas $j' = \frac{j^2}{4(j-1728)}$ has bidegree $(2, 1)$ in $(j, j')$; hence the curve $\{j' = \phi(j)\} \subset \mathcal{M}_{1,1} \times \mathcal{M}_{1,1}$ cannot lie inside any Hecke correspondence $\Phi_N = 0$ (and intersects each $\Phi_N = 0$ in only finitely many points!). Independently, as $\operatorname{Im}\tau \to \infty$, $j(\tau) = q_\tau^{-1} + 744 + O(q_\tau)$ gives $j' = \frac{j^2}{4(j-1728)} = \frac{1}{4} q_\tau^{-1} + O(1)$, forcing $q_{\tau_{\mathcal{F}}(E'_\tau)} = 4 q_\tau(1 + O(q_\tau))$ and (II.16). Solving $\phi(j) = j$ yields $j(3j - 6912) = 0 \implies j \in \{0, 2304\}$. $\blacksquare$

*Numerical verification (`verify_modular_picard_fuchs.py`, Checks II.2a–d):* At $\tau = 2i$, (II.12)–(II.13) hold to $4.2 \times 10^{-53}$, (II.15) matches AGM quadrature of $|\omega_3(E'_{2i})|$ to $5.3 \times 10^{-51}$, $\tau_{\mathcal{F}}(E'_{2i}) = 1.77908448315458048\ldots i$ matches $j$-inversion to $2.4 \times 10^{-49}$, $\Phi_2(j(2i), j(E'_{2i})) = 4.20 \times 10^{20} \neq 0$, and $(\tau_{\mathcal{F}}(E'_\tau) - \tau) + \frac{i\ln 4}{2\pi}$ decays exponentially: $-2.80 \times 10^{-4} i$ ($\tau = 2i$), $-5.22 \times 10^{-7} i$ ($\tau = 3i$), $-9.76 \times 10^{-10} i$ ($\tau = 4i$).

---

### II.3 Maass–Shimura & Serre Differential Equations for the Legendre-Circle Center $G_2^*(\tau)$ and Radius $R(\tau)$

Work in the normalized modular gauge $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$ ($\omega_1 = \frac{1}{2}$, $\operatorname{Area}(\Lambda_\tau) = y := \operatorname{Im}\tau > 0$). By [`suqr_geometry.md`](./suqr_geometry.md) §0 & §2.2, the $s = 1$ Legendre circle $\mathcal{C}_{\Lambda_\tau} = \{\alpha \in \mathbb{C} : |\alpha - G_2^*(\tau)| = R(\tau)\}$ has exact center and radius:
$$G_2^*(\tau) = \frac{\pi^2}{3}\,\widehat{E}_2(\tau) = \frac{\pi^2}{3}\left(E_2(\tau) - \frac{3}{\pi y}\right), \qquad R(\tau) = \frac{\pi}{y} = \frac{2\pi i}{\tau - \bar\tau}, \tag{II.17}$$
transforming under $\gamma = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ with bi-weights $(2, 0)$ and $(1, 1)$:
$$G_2^*(\gamma\tau) = (c\tau + d)^2 G_2^*(\tau), \qquad R(\gamma\tau) = |c\tau + d|^2 R(\tau).$$
Recall the three fundamental modular differential operators acting on weight-$k$ forms:
$$D_\tau := \frac{1}{2\pi i}\frac{\partial}{\partial\tau}, \qquad \delta_k := D_\tau - \frac{k}{4\pi y} \quad (\text{Maass–Shimura raising}), \qquad \partial_k := D_\tau - \frac{k}{12}E_2 \quad (\text{holomorphic Serre}),$$
together with the Maass lowering operator $L_k := -2i y^2\partial_{\bar\tau}$, raising operator $R_k := 2i\partial_\tau + \frac{k}{y}$, and weight-$k$ Maass Laplacian $\Delta_k := -R_{k-2} L_k = -4y^2\partial_\tau\partial_{\bar\tau} + 2iky\partial_{\bar\tau}$.

**Theorem II.3 (Differential-modular architecture of the Legendre circle and the almost-holomorphic cusp form $\widehat{P}$; `[PROVED]`, `[NUMERICAL]` to $10^{-50}$–$0.0$).**
1. **Cauchy–Riemann / Riccati coupling & holomorphy of the rightmost point:**
   $$\frac{\partial G_2^*}{\partial\bar\tau} = \frac{\partial R}{\partial\tau} = -\frac{\partial R}{\partial\bar\tau} = \frac{i}{2\pi}\,R(\tau)^2, \qquad \frac{\partial}{\partial\bar\tau}\Bigl(G_2^*(\tau) + R(\tau)\Bigr) = 0. \tag{II.18}$$
   *Geometrically, the rightmost point of the Legendre circle is $G_2^*(\tau) + R(\tau) = \frac{\pi^2}{3} E_2(\tau) = 2\eta_1(\Lambda_\tau)$ (holomorphic in $\tau$, corresponding to the $A$-cycle direction $\theta = 0$).*
2. **Harmonic Maass law:** *$G_2^*(\tau)$ is a **weight-$2$ harmonic Maass form** with constant shadow $\pi$, while $R(\tau)$ is a weight-$0$ eigenfunction of the hyperbolic Laplacian $\Delta_0 = -4y^2\partial_\tau\partial_{\bar\tau}$:*
   $$L_2\bigl(G_2^*(\tau)\bigr) = \pi, \qquad \Delta_2\bigl(G_2^*(\tau)\bigr) = 0, \qquad \Delta_0\bigl(R(\tau)\bigr) = -2 R(\tau). \tag{II.19}$$
3. **Exact modular operator triangle:** *On weight-$k$ forms, the pairwise differences among $(D_\tau, \delta_k, \partial_k)$ are controlled identically by the Legendre radius, center, and rightmost point:*
   $$D_\tau - \delta_k = \frac{k}{4\pi^2}\,R(\tau), \qquad \delta_k - \partial_k = \frac{k}{4\pi^2}\,G_2^*(\tau), \qquad D_\tau - \partial_k = \frac{k}{4\pi^2}\bigl(G_2^*(\tau) + R(\tau)\bigr) = \frac{k}{12}\,E_2(\tau). \tag{II.20}$$
4. **Maass–Shimura raising & almost-holomorphic cusp form $\widehat{P}(\tau)$:** *Raising $\widehat{E}_2$ via $\delta_2$ and $\delta_4\delta_2$ replaces $E_2 \mapsto \widehat{E}_2$ identically in Ramanujan's differential identities:*
   $$\delta_2\bigl(\widehat{E}_2\bigr) = \frac{\widehat{E}_2^2 - E_4}{12} \;\Longleftrightarrow\; \delta_2(G_2^*) = \frac{1}{4\pi^2}\!\left((G_2^*)^2 - \frac{g_2(\Lambda_\tau)}{12}\right), \tag{II.21}$$
   $$72\,\delta_4\delta_2\bigl(\widehat{E}_2\bigr) = \widehat{P}(\tau) := \widehat{E}_2(\tau)^3 - 3 E_4(\tau)\widehat{E}_2(\tau) + 2 E_6(\tau) = \prod_{k=1}^{3}\bigl(\widehat{E}_2(\tau) + X_k(\tau)\bigr). \tag{II.22}$$
   *Unlike the quasi-modular $P(\tau)$, $\widehat{P}(\tau)$ is a **strictly $\mathrm{SL}_2(\mathbb{Z})$-invariant almost-holomorphic modular form of weight $6$** ($\widehat{P}(\gamma\tau) = (c\tau+d)^6\widehat{P}(\tau)$), whose zero locus $\widehat{P}(\tau) = 0$ characterizes lattices where a $2$-torsion wall $-e_k$ lands at the exact **center** $G_2^*(\Lambda)$ of the Legendre circle! In particular, $\widehat{P}(i) = 0$ identically (since $G_2^*(i) = e_2(i) = 0$).*

*Proof.*
Using $\partial_\tau y = -\frac{i}{2}$ and $\partial_{\bar\tau} y = +\frac{i}{2}$: $\partial_{\bar\tau} G_2^* = \partial_{\bar\tau}(-\pi/y) = \frac{\pi}{y^2}(\frac{i}{2}) = \frac{i}{2\pi} R^2$, $\partial_\tau R = -\frac{\pi}{y^2}(-\frac{i}{2}) = \frac{i}{2\pi} R^2$, and $\partial_{\bar\tau} R = -\frac{i}{2\pi} R^2$, proving (II.18). Then $L_2(G_2^*) = -2i y^2(\frac{i\pi}{2y^2}) = \pi$ (constant), so $\Delta_2(G_2^*) = -R_0 L_2(G_2^*) = -2i\partial_\tau(\pi) = 0$, while $\Delta_0(\pi y^{-1}) = -y^2\partial_y^2(\pi y^{-1}) = -2\pi y^{-1}$, proving (II.19). Equation (II.20) is immediate from the definitions of $D_\tau, \delta_k, \partial_k$ and (II.17). For (II.21), $\delta_2(\widehat{E}_2) = (D_\tau - \frac{1}{2\pi y})(E_2 - \frac{3}{\pi y}) = \frac{E_2^2 - E_4}{12} - \frac{3}{4\pi^2 y^2} - \frac{E_2}{2\pi y} + \frac{3}{2\pi^2 y^2} = \frac{1}{12}((E_2 - \frac{3}{\pi y})^2 - E_4) = \frac{\widehat{E}_2^2 - E_4}{12}$, and multiplying by $\frac{\pi^2}{3}$ using $g_2(\Lambda_\tau) = \frac{4\pi^4}{3} E_4$ yields the $G_2^*$ form. Applying $\delta_4$ using $\delta_4(E_4) = \partial_4(E_4) + \frac{1}{3}\widehat{E}_2 E_4 = \frac{\widehat{E}_2 E_4 - E_6}{3}$ yields $72\delta_4\delta_2(\widehat{E}_2) = \widehat{E}_2^3 - 3E_4\widehat{E}_2 + 2E_6 = \prod_{k=1}^3(\widehat{E}_2 + X_k)$. Strict modularity of $\widehat{P}$ follows from modularity of $\widehat{E}_2, E_4, E_6$, and at $\tau = i$, $E_2(i) = \frac{3}{\pi} \implies \widehat{E}_2(i) = 0$ and $E_6(i) = 0 \implies \widehat{P}(i) = 0$. $\blacksquare$

*(Note: Sampling $\widehat{P}$ along the boundary of $\mathcal{F}$ in `verify_modular_picard_fuchs.py` shows $\widehat{P}(iT) > 0$ on $T > 1$ — decaying monotonically to $0$ as $T \to \infty$ — and $|\widehat{P}(e^{i\theta})|$ increases strictly from $0$ at $\theta = \frac{\pi}{2}$ to $5.7631$ at $\theta = \frac{\pi}{3}$, supporting $\tau = i$ as the unique finite zero of $\widehat{P}$ in $\mathcal{F}$.)*

---

## Part III — Hecke Correspondences $T_p$ on the 7D Bundle $\mathcal{M}_7 \to \mathcal{M}_{1,1}$

For any lattice $\Lambda \subset \mathbb{C}$ and prime $p$, let $C_0, \dots, C_p \subset E_\Lambda[p]$ be the $p + 1$ cyclic subgroups of order $p$, with corresponding **index-$p$ superlattices** $\widetilde{\Lambda}_j := \Lambda + C_j \supset \Lambda$ and degree-$p$ cyclic $p$-isogenies $\phi_j : E_\Lambda \to E_{\widetilde{\Lambda}_j}$ ($\phi_j(u) = u \pmod{\widetilde{\Lambda}_j}$). For $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$, these are explicitly $\widetilde{\Lambda}_\infty = \frac{1}{p}\Lambda_{p\tau}$ and $\widetilde{\Lambda}_k = \Lambda_{(\tau+k)/p}$ ($k = 0, \dots, p - 1$). Define the **geometric Hecke trace** on the $(s, u, q)$ differential family by pullback along all $p + 1$ cyclic $p$-isogenies:
$$\bigl(T_p^{\mathrm{geo}}\,\omega_{s, q}\bigr)_\Lambda(u) := \sum_{j=0}^{p} \phi_j^*\,\omega_{s, q;\,\widetilde{\Lambda}_j}(u) = \left(\sum_{j=0}^{p} \Phi'_{s, q;\,\widetilde{\Lambda}_j}(u)\right)du. \tag{III.1}$$
(Equivalently, summing over index-$p$ sublattices $\Lambda_j := p\,\widetilde{\Lambda}_j \subset \Lambda$ via $\Lambda \mapsto p\Lambda$ rescales $u \mapsto pu$ and sends $p \leftrightarrow p^{-1}$ in the rank flow below.)

**Theorem III.1 (Exact Hecke closure & Möbius rank flow at $s = +1$ vs. universal obstruction for $s \neq 1$; `[PROVED]` + `[NULL]`, `[NUMERICAL]` to $10^{-49}$–$10^{-60}$).**
*Let $\Lambda \subset \mathbb{C}$ be a smooth lattice and $p$ any prime.*

1. **Exact Weierstrass $p$-isogeny trace identity (`[PROVED]`):** *For all $u \notin \frac{1}{p}\Lambda$,*
   $$\sum_{j=0}^{p} \wp(u;\, \widetilde{\Lambda}_j) = p\,\wp(u;\, \Lambda) + p^2\,\wp(p u;\, \Lambda), \qquad \sum_{P \in E_\Lambda[p] \setminus \{O\}} \wp(P;\, \Lambda) = 0. \tag{III.2}$$

2. **Exact cohomological & period Hecke closure on the $s = +1$ pencil $E^\natural$ (`[PROVED]`):** *At $s = +1$, the geometric Hecke trace decomposes into an exact $s = +1$ differential on $E_\Lambda$ plus a strictly $\Lambda$-periodic meromorphic coboundary:*
   $$\bigl(T_p^{\mathrm{geo}}\,\omega_{1, q}\bigr)_\Lambda(u) = (p + 1)\bigl((1 - q) + p\,q\bigr)\,\omega_{1,\, T_p\cdot q;\,\Lambda}(u) - q\,d\Bigl(p\,\zeta(pu; \Lambda) - p^2\,\zeta(u; \Lambda)\Bigr), \tag{III.3}$$
   *where $h_p(u) := p\zeta(pu; \Lambda) - p^2\zeta(u; \Lambda)$ is **strictly $\Lambda$-periodic** ($h_p(u + \omega) = h_p(u)$ for all $\omega \in \Lambda$) and $T_p$ induces the **exact Möbius rank flow***
   $$T_p \cdot q := \frac{p\,q}{(1 - q) + p\,q} \quad \Longleftrightarrow \quad c_{T_p\cdot q} = p\,c_q \qquad \left(\text{dual sublattice: } c_{T_p^{\mathrm{sub}}\cdot q} = p^{-1}\,c_q\right). \tag{III.4}$$
   *Consequently, in de Rham cohomology $H^1_{\mathrm{dR}}(E_\Lambda)$ and on **ALL periods** ($\gamma = A, B$), the $s = +1$ universal vector extension $E^\natural$ is **strictly closed under every Hecke correspondence $T_p$**:*
   $$\Pi_\gamma\bigl(T_p^{\mathrm{geo}}\,\omega_{1, q;\,\Lambda}\bigr) = (p + 1)\bigl((1 - q) + p\,q\bigr)\,\Pi_\gamma\bigl(1,\, T_p\cdot q;\,\Lambda\bigr). \tag{III.5}$$

3. **General $s$-period Hecke formula (`[PROVED]`):** *On $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$, for every $s \neq 0$ (and $s = 0$ with prefactor $p^{2q}$, $q^{(p)} = q$), the $A$-period of $T_p^{\mathrm{geo}}\omega_{s,q}$ obeys*
   $$\Pi_A\bigl(T_p^{\mathrm{geo}}\,\omega_{s, q;\,\tau}\bigr) = \bigl((1 - q) + q p^{2s}\bigr)^{1/s}\,\Pi_A\bigl(s,\, q^{(p)};\, p\tau\bigr) + \sum_{k=0}^{p-1} \Pi_A\!\left(s,\, q;\, \frac{\tau + k}{p}\right), \qquad c_{q^{(p)}} := p^{2s} c_q. \tag{III.6}$$

4. **Universal Hecke Non-Closure Obstruction for $s = -1$ and $s \neq 1$ (`[PROVED]` + `[NULL]`):**
   - *At $s = -1$, $(T_p^{\mathrm{geo}}\omega_{-1, q})_\Lambda$ is a 3rd-kind differential on $E_\Lambda$ whose simple poles explode from degree $2$ ($\pm p$) to the **Hecke divisor** $D_p(q) := \sum_{j=0}^p \phi_j^*([\tilde p_j] + [-\tilde p_j])$ of degree $2p(p + 1)$, escaping $J_{\tau, [p]+[-p]}$ into a higher-rank generalized Jacobian.*
   - *Even on the scalar $A$-period $\Pi_A(-1, q; \tau)$ alone, **NO rescaling $(A, \mu)$ can write $\Pi_A(T_p^{\mathrm{geo}}\omega_{-1, q;\tau}) = A\,\Pi_A(-1, q'; \tau)$** (with $c_{q'} = \mu c_q$)! Explicitly, as $c = c_q \to \infty$, $(1-q)\Pi_A(-1, q; \Lambda_\tau) = \frac{\pi}{\sqrt{c}} - \frac{2\eta_1}{c} - \frac{g_2}{12 c^2} + \frac{\pi g_2}{8 c^{5/2}} + O(c^{-3})$, and applying (III.6) yields*
     $$(1 - q)\,\Pi_A\bigl(T_p^{\mathrm{geo}}\,\omega_{-1, q;\,\tau}\bigr) = 2p\,\frac{\pi}{\sqrt{c}} - p(p + 1)\,\frac{2\eta_1(\tau)}{c} - p(1 + p^3)\,\frac{g_2(\tau)}{12 c^2} + \frac{\pi\bigl(p^5 g_2(p\tau) + \sum_{k=0}^{p-1} g_2(\frac{\tau+k}{p})\bigr)}{8 c^{5/2}} + O(c^{-3}). \tag{III.7}$$
     *Matching the $c^{-1/2}$ and $c^{-1}$ terms forces $A/\sqrt{\mu} = 2p$ and $A/\mu = p(p+1) \implies \mu^{-1} = \frac{(p+1)^2}{4}$, predicting a $c^{-2}$ multiplier of $p(p+1)\cdot\frac{(p+1)^2}{4}$, whereas the true weight-$4$ Hecke eigenvalue $T_p(E_4) = (1 + p^3)E_4$ yields $p(1 + p^3)$ — a strictly positive **universal obstruction** for every prime $p \ge 2$:*
     $$\frac{p(1 + p^3)}{p(p + 1)} - \frac{(p + 1)^2}{4} = \bigl(p^2 - p + 1\bigr) - \frac{(p + 1)^2}{4} = \frac{3(p - 1)^2}{4} > 0. \tag{III.8}$$
     *Furthermore, the $c^{-5/2}$ coefficient $p^5 g_2(p\tau) + \sum_{k=0}^{p-1} g_2(\frac{\tau+k}{p})$ is **not even a modular form of weight $4$ for $\mathrm{SL}_2(\mathbb{Z})$** (its $q_\tau^0$ coefficient is $p^5 + p \neq p(1 + p^3)$).*
   - *For every $s \in (-1, 1)$, the Complete Bernstein / Picard mixture ([`elliptic_suq_surface.md`](./elliptic_suq_surface.md) Thm. 4.1) maps every 3rd-kind Picard component into the degree-$2p(p+1)$ Hecke divisor $D_p(\lambda)$, and for $|s| > 1$ the branch divisor multiplies by $p(p+1)$. Thus **$s = +1$ is the unique slice of the elliptic $(s, u, q)$ surface whose cohomology and period space are closed under all Hecke operators $T_p$**.*

*Proof.*
(1) For each cyclic subgroup $C_j = \widetilde{\Lambda}_j/\Lambda$, $\wp(u; \widetilde{\Lambda}_j)$ and $\wp(u; \Lambda) + \sum_{P \in C_j\setminus\{O\}}(\wp(u+P;\Lambda) - \wp(P;\Lambda))$ are both $\widetilde{\Lambda}_j$-periodic with identical principal parts $(u+P)^{-2}$ and Laurent expansion $u^{-2} + 0 + O(u^2)$ at $u = 0$ (since $C_j = -C_j$ and $\wp'$ is odd), hence equal by Liouville's theorem. Since every $P \in E_\Lambda[p]\setminus\{O\}$ lies in a unique $C_j$, summing over $j = 0, \dots, p$ gives
$$\sum_{j=0}^p \wp(u;\widetilde{\Lambda}_j) = (p+1)\wp(u;\Lambda) + \sum_{P \in E_\Lambda[p]\setminus\{O\}}\bigl(\wp(u+P;\Lambda) - \wp(P;\Lambda)\bigr).$$
Meanwhile $\wp(u; \frac{1}{p}\Lambda) = p^2\wp(pu; \Lambda)$ has the same poles and principal parts as $\sum_{P \in E_\Lambda[p]} \wp(u+P; \Lambda)$ and zero constant term at $u = 0$, so $\sum_{P\neq O}(\wp(u+P) - \wp(P)) = p^2\wp(pu) - \wp(u) - S_p(\Lambda)$ where $S_p(\Lambda) := \sum_{P \in E_\Lambda[p]\setminus\{O\}} \wp(P; \Lambda)$. Now $S_p(\Lambda_\tau)$ is a holomorphic modular form of weight $2$ for full $\mathrm{SL}_2(\mathbb{Z})$ (bounded at the cusp since $\sum_{a=1}^{p-1}(\csc^2(\frac{\pi a}{p}) - \frac{1}{3}) - \frac{p^2-p}{3} = \frac{p^2-1}{3} - \frac{p^2-1}{3} = 0$); because $M_2(\mathrm{SL}_2(\mathbb{Z})) = \{0\}$, $S_p(\Lambda) \equiv 0$, proving (III.2).

(2) Under $u \mapsto u + 2\omega_k$, $h_p(u + 2\omega_k) = p(\zeta(pu) + 2p\eta_k) - p^2(\zeta(u) + 2\eta_k) = h_p(u)$, so $h_p$ is strictly $\Lambda$-periodic. Its derivative is $-h_p'(u) = p^2\wp(pu) - p^2\wp(u)$, whence $p\wp(u) + p^2\wp(pu) = p(p+1)\wp(u) - h_p'(u)$. Substituting into (III.1) at $s = +1$ gives $(p+1)(1-q) + qp(p+1)\wp(u) - q h_p'(u) = (p+1)((1-q) + pq)\bigl((1 - T_p\cdot q) + (T_p\cdot q)\wp(u)\bigr) - q h_p'(u)$, proving (III.3)–(III.5).

(3) For $j = \infty$, $\wp(u; \frac{1}{p}\Lambda_{p\tau}) = p^2\wp(pu; \Lambda_{p\tau})$, so $\Phi'_{s,q;\widetilde{\Lambda}_\infty}(u) = ((1-q) + qp^{2s})^{1/s}\Phi'_{s, q^{(p)}; p\tau}(pu)$. Integrating over $u \in [0, 1]$ ($v = pu \in [0, p]$ covers $p$ full $A$-periods of $\Lambda_{p\tau}$, and $du = dv/p$ cancels $p$) gives the first term of (III.6); the $k = 0, \dots, p-1$ superlattices $\Lambda_{(\tau+k)/p}$ have the same $A$-period $[0, 1]$, yielding the remaining $p$ terms.

(4) Expanding (II.4) in powers of $c^{-1}$ on $\Lambda_\tau$ ($\omega_1 = \frac{1}{2}$) yields $J_A(c) = \frac{1}{c} - \frac{\pi}{c^{3/2}} + \frac{2\eta_1}{c^2} + \frac{g_2}{12 c^3} - \frac{\pi g_2}{8 c^{7/2}} + \frac{3g_2\eta_1 - g_3}{10 c^4} + O(c^{-9/2})$, hence $(1-q)\Pi_A(-1, q; \Lambda_\tau) = 1 - c J_A(c) = \frac{\pi}{\sqrt{c}} - \frac{2\eta_1}{c} - \frac{g_2}{12 c^2} + \frac{\pi g_2}{8 c^{5/2}} + O(c^{-3})$. Applying (III.6) at $s = -1$ (so the $j = \infty$ term evaluates $(1-q)\Pi_A$ at $(c/p^2, p\tau)$) multiplies the four leading coefficients by:
- $c^{-1/2}$: $p + p = 2p$;
- $c^{-1}$: $p^2\eta_1(p\tau) + \sum_{k=0}^{p-1}\eta_1(\frac{\tau+k}{p}) = p(p+1)\eta_1(\tau)$ (via $T_p E_2 = (p+1)E_2$);
- $c^{-2}$: $p^4 g_2(p\tau) + \sum_{k=0}^{p-1} g_2(\frac{\tau+k}{p}) = p(1 + p^3)g_2(\tau)$ (via $T_p E_4 = (1 + p^3)E_4$);
- $c^{-5/2}$: $p^5 g_2(p\tau) + \sum_{k=0}^{p-1} g_2(\frac{\tau+k}{p})$,
proving (III.7) and the exact algebraic obstruction (III.8). $\blacksquare$

*Numerical verification (`verify_modular_picard_fuchs.py`, Checks III.2a–c, III.3a–c, III.4a–d):* Both $p = 2$ and $p = 3$ satisfy (III.2), (III.3), $\Lambda$-periodicity of $h_p$, and (III.5) on both $A$- and $B$-periods to **$1.1 \times 10^{-50}$–$4.8 \times 10^{-49}$**. At $s = -1$, (III.6) matches direct quadrature to **$3.9 \times 10^{-60}$**, and the eigenvalue mismatch (III.8) is verified at $c = 10^6$ for both $p = 2$ ($18$ vs. $27/2$, gap $4.5 = 6\cdot\frac{3}{4}$) and $p = 3$ ($84$ vs. $48$, gap $36 = 12\cdot 3$).

---

## Part IV — Modular Behavior of the 2-Torsion Walls $q_k(\tau)$ & Critical Locus Map

Recall from [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) Theorem 1.1 that on the $s = -1$ slice, the three 2-torsion walls $q_k(\tau) := \frac{-e_k(\tau)}{1 - e_k(\tau)}$ ($c_{q_k} = -e_k$, $k = 1, 2, 3$) separate the compact $\mathrm{SO}(2)$ and split $\mathbb{G}_m(\mathbb{R})$ real phases and mark the degenerations $J_{\tau, [p]+[-p]} \to E^\natural_{\omega_k}$.

**Theorem IV.1 ($\Gamma(2)$ modular geometry, $\mathrm{SL}_2(\mathbb{Z})$-equivariance, and global trajectories of $q_k(\tau)$; `[PROVED]`, `[NUMERICAL]` to $10^{-50}$–$10^{-51}$).**
*Fix either canonical lattice gauge $\kappa := \frac{\pi^2}{12\omega_1^2}$ ($\kappa = \frac{\pi^2}{3}$ on $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$; $\kappa = \frac{\pi^2}{12}$ on $\omega_1 = 1$), so $e_k(\tau) = \kappa\,X_k(\tau)$.*

1. **Exact $\Gamma(2)$ theta / modular-lambda formulas & scale-invariant ratios (`[PROVED]`):** *With $\lambda(\tau) = \frac{\vartheta_2(\tau)^4}{\vartheta_3(\tau)^4} \in \mathbb{C} \setminus \{0, 1\}$,*
   $$q_1(\tau) = \frac{-\kappa\vartheta_3^4(2 - \lambda)}{1 - \kappa\vartheta_3^4(2 - \lambda)}, \qquad q_2(\tau) = \frac{-\kappa\vartheta_3^4(2\lambda - 1)}{1 - \kappa\vartheta_3^4(2\lambda - 1)}, \qquad q_3(\tau) = \frac{\kappa\vartheta_3^4(1 + \lambda)}{1 + \kappa\vartheta_3^4(1 + \lambda)}. \tag{IV.1}$$
   *Although each $q_k(\tau)$ mixes weight-$2$ $e_k$ with weight-$0$ $1$, their cross-ratio with $q = 1$ and their odds ratios $c_{q_j}/c_{q_k}$ are **strict weight-$0$ modular functions for $\Gamma(2)$** independent of gauge $\kappa$:*
   $$\operatorname{CR}(1, q_3;\, q_1, q_2) = \frac{c_{q_2} - c_{q_3}}{c_{q_1} - c_{q_3}} = \lambda(\tau), \qquad \frac{c_{q_2}(\tau)}{c_{q_3}(\tau)} = \frac{1 - 2\lambda(\tau)}{1 + \lambda(\tau)}, \qquad \frac{c_{q_1}(\tau)}{c_{q_3}(\tau)} = \frac{\lambda(\tau) - 2}{1 + \lambda(\tau)}. \tag{IV.2}$$

2. **Exact $\mathrm{SL}_2(\mathbb{Z})$ cocycle equivariance (`[PROVED]`):** *In $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$ gauge, under the $s = -1$ modular Möbius action $\gamma\cdot_{-1} q := \frac{q(c\tau+d)^{-2}}{(1-q) + q(c\tau+d)^{-2}}$ ([`elliptic_suq_surface.md`](./elliptic_suq_surface.md) Thm. 6.1), the 3-sheeted 2-torsion wall divisor $\{q_1(\tau), q_2(\tau), q_3(\tau)\} \subset \mathcal{M}_7$ is **strictly $\mathrm{SL}_2(\mathbb{Z})$-equivariant**:*
   $$\gamma\cdot_{-1} q_k(\gamma\tau) = q_{\sigma_\gamma(k)}(\tau) \qquad \bigl(\forall \gamma \in \mathrm{SL}_2(\mathbb{Z}),\;\; \sigma_\gamma \in S_3 \cong \mathrm{SL}_2(\mathbb{Z})/\Gamma(2)\bigr), \tag{IV.3}$$
   *and each individual sheet $q_k(\tau)$ is **strictly $\Gamma(2)$-equivariant** ($\sigma_\gamma = \mathrm{id}$ for all $\gamma \in \Gamma(2)$, while $T$ swaps $q_2 \leftrightarrow q_3$ and $S$ swaps $q_1 \leftrightarrow q_3$).*

3. **Complete real trajectories, poles, cusp limits, and rhombic complementarity (`[PROVED]`):**
   - **Rectangular trajectory $\tau = iT$ ($T \in (0, \infty)$):** *Here $q_1, q_2, q_3 \in \widehat{\mathbb{R}}_q$ and $\lambda(iT)$ decreases strictly from $1^-$ to $0^+$:*
     - *As $T \to +\infty$ ($\tau \to i\infty$, trigonometric nodal cusp):*
       $$q_1(iT) \to \frac{-2\kappa}{1 - 2\kappa} > 1, \qquad q_2(iT),\; q_3(iT) \to \frac{\kappa}{1 + \kappa} \in (0, 1), \qquad q_3(iT) - q_2(iT) \sim \frac{48\kappa}{(1 + \kappa)^2}\,e^{-\pi T}.$$
       *(In $\omega_1 = 1$ gauge: $\frac{\kappa}{1+\kappa} = \frac{\pi^2}{12 + \pi^2} \approx 0.45129$, matching Theorem 3.2(1) of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md).)*
     - *At $T = 1$ (Lemniscatic $\tau = i$, $\lambda = \frac{1}{2}$):* $e_2 = 0 \implies q_2(i) = 0$; $q_3(i) = \frac{e_1(i)}{1 + e_1(i)} \in (0, 1)$.
     - *Pole of $q_2$ at $T = T_2^* \in (0, 1)$:* Because $e_2(iT)$ increases from $0$ (at $T = 1$) to $+\infty$ (as $T \to 0^+$), $e_2(iT_2^*) = 1$ occurs at a unique modulus ($T_2^* = 0.73863365660480057608\ldots$ in $\omega_1 = 1$ gauge), where $q_2(iT)$ passes through $\infty \in \widehat{\mathbb{C}}_q$ from $(-\infty, 0)$ into $(1, \infty)$.
     - *As $T \to 0^+$ ($\tau \to 0$, hyperbolic nodal cusp):* $e_1, e_2 \sim +\kappa/T^2 \to +\infty$ and $e_3 \sim -2\kappa/T^2 \to -\infty$, so **all three walls converge to $q = 1$**: $q_1(iT) \to 1^+$, $q_2(iT) \to 1^+$, $q_3(iT) \to 1^-$.
   - **Rhombic trajectory $\tau = \frac{1}{2} + iT$ ($T \in (0, \infty)$):** *Here $q_1 \in \widehat{\mathbb{R}}_q$, while $q_2 = \overline{q_3} \in \mathbb{C} \setminus \mathbb{R}$:*
     - *As $T \to +\infty$:* $q_1 \to \frac{-2\kappa}{1-2\kappa}$ and $q_2, q_3 \to \frac{\kappa}{1+\kappa}$ from conjugate half-planes.
     - *Pole of $q_1$ at $T = T_1^* > \frac{1}{2}$:* $e_1(\frac{1}{2} + iT_1^*) = 1$ ($T_1^* = 0.65233532852525348034\ldots$ in $\omega_1 = 1$ gauge), where $q_1$ passes through $\infty$ into $(-\infty, 0)$.
     - *At $T = \frac{1}{2}$ (rotated square $\tau = \frac{1+i}{2}$, $e_1 = 0$, $e_2 = -e_3 \in i\mathbb{R}^\times$):* $q_1(\frac{1+i}{2}) = 0$, while $q_2, q_3$ lie identically on the **critical circle $|q - \frac{1}{2}| = \frac{1}{2}$**!
     - *Non-positivity chamber $T \in (0, \frac{1}{2})$ ($e_1 < 0$):* $q_1(\frac{1}{2} + iT) \in (0, 1)$ enters the physical weight interval and satisfies the **exact complementarity law** with Paper 4's $s = 1$ bijectivity wall $q_{\max}(\tau) = \frac{1}{1 - e_1(\tau)}$:
       $$q_1(\tau) + q_{\max}(\tau) = \frac{-e_1(\tau)}{1 - e_1(\tau)} + \frac{1}{1 - e_1(\tau)} \equiv 1. \tag{IV.4}$$
       *(At the rhombic cusp modulus $\tau_{\mathrm{cusp}}$ in $\omega_1 = 1$ gauge: $q_1(\tau_{\mathrm{cusp}}) = 0.70082200974316163664\ldots$, $q_{\max}(\tau_{\mathrm{cusp}}) = 0.29917799025683836336\ldots$.)*
     - *As $T \to 0^+$:* By the rhombic involution $e_1(\frac{1}{2} + iT) = -(2T)^{-2} e_1(\frac{1}{2} + \frac{i}{4T}) \sim -\frac{\kappa}{2T^2} \to -\infty$ and $e_{2,3} \sim +\frac{\kappa}{4T^2} \to +\infty$, **all three walls again converge to $q = 1$**: $q_1 \to 1^-$ and $q_2, q_3 \to 1$.

*Proof.*
(1) Substituting $\vartheta_2^4 = \lambda\vartheta_3^4$ and $\vartheta_4^4 = (1-\lambda)\vartheta_3^4$ into (0.2) gives $X_1 = \vartheta_3^4(2-\lambda)$, $X_2 = \vartheta_3^4(2\lambda-1)$, $X_3 = -\vartheta_3^4(1+\lambda)$, yielding (IV.1). Since $q \mapsto c_q = \frac{q}{1-q}$ is a Möbius transformation mapping $(1, q_3, q_1, q_2) \mapsto (\infty, -e_3, -e_1, -e_2)$, it preserves cross-ratios, yielding $\operatorname{CR}(1, q_3; q_1, q_2) = \frac{e_2 - e_3}{e_1 - e_3} = \lambda(\tau)$ and the ratios (IV.2).

(2) For $\gamma = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ acting on $\Lambda_\tau$, $e_k(\gamma\tau) = (c\tau+d)^2 e_{\sigma_\gamma(k)}(\tau)$. Hence the odds parameter of $\gamma\cdot_{-1} q_k(\gamma\tau)$ is $(c\tau+d)^{-2} c_{q_k(\gamma\tau)} = (c\tau+d)^{-2}(-e_k(\gamma\tau)) = -e_{\sigma_\gamma(k)}(\tau) = c_{q_{\sigma_\gamma(k)}(\tau)}$, proving (IV.3).

(3) Immediate from $q_k = \frac{-e_k}{1 - e_k}$, the $S$-involution $e_k(iT) = -T^{-2} e_{\sigma_S(k)}(i/T)$, the rhombic involution (2.1) of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md), the identity $\left|\frac{\mp ir}{1 \mp ir} - \frac{1}{2}\right| = \frac{1}{2}\left|\frac{-1 \mp ir}{1 \mp ir}\right| = \frac{1}{2}$ for $r \in \mathbb{R}$, and direct addition in (IV.4). $\blacksquare$

---

## Part V — Open Problems Identified

1. **Exact Global Zero Distribution of $P(\tau) = 72 D^2 E_2(\tau)$ Below $\operatorname{Im}\tau = T_{\mathrm{cusp}}$ (`[OPEN]`):** Theorem I.2 proves that $P(\tau) = 0$ has zero finite zeros in $\mathcal{F}$ and that $\tau_{\mathrm{cusp}} = \frac{1}{2} + i T_{\mathrm{cusp}}$ is its unique highest-imaginary-part zero in $\mathbb{H}/\mathbb{Z}$. What is the full tree/fractal distribution of the infinitely many lower zeros of $F_1, F_2, F_3$ accumulating on $\mathbb{R} = \partial\mathbb{H}$ as $\operatorname{Im}\tau \to 0^+$, and how does it compare with the El Basraoui–Sebbar / Wood–Young zero distribution of $E_2$ and $E_2'$?
2. **Global Uniqueness Proof for $\widehat{P}(\tau) = 0$ on $\mathcal{F}$ (`[OPEN]`):** Theorem II.3 proves $\widehat{P}(i) = 0$, and numerical boundary checks show $\widehat{P} \neq 0$ along $\partial\mathcal{F} \setminus \{i, i\infty\}$. Does $\tau = i$ ($j = 1728$) give the **unique** $\mathrm{SL}_2(\mathbb{Z})$-orbit in $\mathbb{H}$ where a $2$-torsion wall $-e_k$ coincides with the Legendre-circle center $G_2^*(\Lambda)$?
3. **2-Variable Picard–Fuchs System in $(q, \tau)$ for $\Pi_A(-1, q; \tau)$ (`[OPEN]`):** Theorem II.1 establishes the exact 3rd-order Fuchsian ODE in $q$ at fixed $\tau$. What is the explicit coupled Gauss–Manin flat connection $\nabla = d - A_q(q, \tau)\,dq - A_\tau(q, \tau)\,d\tau$ on the rank-$3$ relative cohomology bundle $H^1_{\mathrm{dR}}(E_\tau \setminus \{\pm p\})$ over the universal elliptic curve?
4. **Humbert / Arithmetic Intersection Points of $j' = \frac{j^2}{4(j-1728)}$ with $\Phi_N(j, j') = 0$ (`[OPEN]`):** Theorem II.2 proves $E'_\tau$ is generically non-isogenous to $E_\tau$ and identifies all $1$-isogeny points ($j \in \{0, 2304\}$). Which discrete moduli $\tau$ solve $\Phi_N(j(\tau), \phi(j(\tau))) = 0$ for $N = 2, 3, \dots$ (giving split genus-$2$ Jacobians $\operatorname{Jac}(C_{0,1/2}) \sim E_\tau \times E'_\tau$ with an extra $N$-isogeny between the two factors)?

---

## Appendix — Verification Summary (`scratch/verify_modular_picard_fuchs.py`)

Single deterministic batched run under a strict 4-CPU-thread cap (`43 PASSED, 0 FAILED` in $23.85\,\mathrm{s}$, 50 working digits in `mpmath` + exact `SymPy`):
- **Part I (11 checks):** Exact identities for $F_1, F_2, F_3$, $\eta_1 + \omega_1 e_1$, $P = F_1 F_2 F_3 = E_2^3 - 3E_4 E_2 + 2E_6 = 72 D^2 E_2$ to **$5.3 \times 10^{-51}$–$9.3 \times 10^{-50}$**; $\Gamma_0(2)$ law for $F_1$ to **$1.1 \times 10^{-49}$** and depth-$3$ $S$-law for $P$ to **$6.8 \times 10^{-50}$**; 45-digit $T_{\mathrm{cusp}}$ & $j(\tau_{\mathrm{cusp}})$ (`res = 5.5e-51`); argument-principle winding counts $N_{\mathcal{F}}(P) = 0$, $N_{[0,1]\times[0.356,2.5]}(P) = 0$, $N_{[0,1]\times[0.350,2.5]}(P) = 1$, $N_{[0,1]\times[0.350,2.5]}(F_1) = 1$, $N_{[0,1]\times[0.350,2.5]}(F_2 F_3) = 0$ (all exact to $10^{-26}$).
- **Part II.1 (8 checks):** Exact `SymPy` proofs of (II.4), (II.5), (II.7), (II.8), residue solutions $1/\sqrt{P_3}$ and $q/\sqrt{U}$, and exact indicial polynomials at all $7$ singular points (including $Q_3 \mid (2c_2 - 5c_3')$); 45–50 digit spectral Cauchy-derivative verification of all three ODEs on $\Pi_A(-1, q; \tau)$ at $\tau = 1.4i$ (`res = 6.0e-50, 9.6e-46, 6.7e-45`).
- **Part II.2 (4 checks):** Logistic map $x' = 4x(1-x)$ & Gauss quadratic identity (II.13) to **$4.2 \times 10^{-53}$**; exact period formula (II.15) for $|\omega_3(E'_{2i})|$ to **$5.3 \times 10^{-51}$**; $\tau_{\mathcal{F}}(E'_{2i})$ vs. $j$-inversion to **$2.4 \times 10^{-49}$**; $\Phi_2$ non-isogeny check ($\Phi_2(j(2i), j(4i))$ rel. err. $4.7 \times 10^{-44}$ vs. $\Phi_2(j(2i), j(E'_{2i})) = 4.20 \times 10^{20}$); exponential decay of $(\tau_{\mathcal{F}}' - \tau) + \frac{i\ln 4}{2\pi}$ across $\tau = 2i, 3i, 4i, \frac{1}{2} + 2i$.
- **Part II.3 (5 checks):** Cauchy–Riemann / Riccati laws (II.18) to **$0.0$**; harmonic Maass laws (II.19) to **$1.1 \times 10^{-50}$**; Maass–Shimura raising (II.21)–(II.22) and modularity of $\widehat{P}$ to **$3.0 \times 10^{-51}$–$1.7 \times 10^{-50}$**; $\widehat{P}(i) = 0$ to **$5.8 \times 10^{-51}$**.
- **Part III (10 checks):** Pointwise $p$-isogeny $\wp$-sum (III.2), exact $s = +1$ coboundary (III.3), $\Lambda$-periodicity of $h_p$, and $A$- & $B$-period Hecke closure (III.5) for $p = 2, 3$ to **$1.1 \times 10^{-50}$–$4.8 \times 10^{-49}$**; exact $s = -1$ $T_2$ period formula (III.6) to **$3.9 \times 10^{-60}$**; large-$c$ asymptotic & Hecke eigenvalue obstruction (III.8) verified for both $p = 2$ and $p = 3$.
- **Part IV (5 checks):** Cross-ratio $\lambda(\tau)$ and wall ratios (IV.2) to **$6.3 \times 10^{-51}$**; $\Gamma(2)$ cocycle equivariance and $S$-permutation (IV.3) to **$2.9 \times 10^{-50}$** and **$1.3 \times 10^{-51}$**; rhombic complementarity (IV.4) and rotated-square circle $|q_{2,3} - \frac{1}{2}| = \frac{1}{2}$ to **$2.2 \times 10^{-51}$**; rectangular cusp limits as $T \to \infty$ and $T \to 0^+$.
