# The Elliptic $(s, u, q)$ Power-Mean Generator Surface

**Date:** 2026-12-12  
**Status:** Self-contained mathematical investigation and high-precision verification of the unified elliptic $(s, u, q)$ power-mean generator surface, reconciling Paper 4's rational $(s, q)$ surface (`paper4/sections/surface.tex`, `paper4/sections/lie.tex`) and elliptic pencil (`paper4/sections/elliptic.tex`).  
**Verification Script:** [`scratch/verify_elliptic_suq.py`](../scratch/verify_elliptic_suq.py) (90+ checks across all six fronts: 18–45 digit `mpmath` verification + exact `SymPy` symbolic identities; all passing).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure hand.
- **`[PROVED (computer-assisted)]`** — proof uses an exact symbolic identity verified in `SymPy`.
- **`[NUMERICAL]`** — numerically verified in `mpmath` (precision stated explicitly).
- **`[NULL]`** — conjectured/expected property fails rigorously (obstruction proved), or reduces to pure gauge/relabelling.
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §0 | Definition of $\Phi'_{s,q;\tau}(u) = ((1-q) + q\wp(u;\tau)^s)^{1/s}$, notation reconciliation with Paper 4, variants $\Psi'_{s,q;\tau}$ and $\Phi'_{s,q;\tau,c}$ | Def. | Reconciles `elliptic.tex` (where $s$ was the rank weight) with `surface.tex` (where $s$ is the duality exponent and $q \in [0,1]$ is the rank weight). |
| §1.1 | Exact closed form for $s = -1$ via Weierstrass $\sigma$-functions, 3 real phases (compact $\mathrm{SO}(2)$ / split $\mathbb{G}_m$), 2-torsion walls ($p = \omega_2, \omega_3$), and exact $A$-period $\Pi_A(-1,q;\tau)$ | `[PROVED]` + `[NUMERICAL]` (38–42 digits) | $s = -1$ realizes Rosenlicht's generalized Jacobian $J_{\tau,[p]+[-p]}$ ($\mathbb{G}_m$-extension of $E_\tau$), degenerating to translated $E^\natural_{\omega_k}$ ($\mathbb{G}_a$-extension) at $-c_q \in \{e_2, e_3\}$. |
| §1.2 | Exact elliptic Box–Cox ($s = 0$) closed forms at $q = 0, 1, -1, \pm\frac{1}{2}$ and quartic-to-cubic reduction $E'_\tau$ with $j(E'_\tau) = \frac{j(E_\tau)^2}{4(j(E_\tau)-1728)}$ | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (40 digits) | $q = \pm\frac{1}{2}$ lift to the bielliptic genus-2 cover $y^2 = 4z^6 - g_2 z^2 - g_3$ and descend to $E'_\tau$ (1st kind at $q=-\frac{1}{2}$, 3rd kind at $q=+\frac{1}{2}$), degenerating to elementary $\operatorname{arccosh}/\arcsin$ at $j=1728$ ($q=\pm\frac{1}{2}$) and $j=0$ ($q=+\frac{1}{2}$). |
| §1.3 | Algebraic group logarithm & meromorphicity rigidity across $(s, q) \in \mathbb{R} \times (0, 1)$ | `[PROVED]` | $\omega_{s,q;\tau}$ is single-valued meromorphic on $E_\tau$ **iff $s \in \{1, -1\}$** ($E^\natural$ and $J_{\tau,p}$). Even on unramified covers, the only additional unramified points are elementary $\sqrt{\wp}$ degenerations at $g_3 = 0$ (including rotated-square $s = \pm 2$). |
| §2.1 | Positivity theorem on rectangular ($\Delta > 0$) and rhombic ($\Delta < 0$) lattices via exact rhombic involution $g_3(\frac{1}{2}+iT) = -(2T)^{-6}g_3(\frac{1}{2}+\frac{i}{4T})$ | `[PROVED]` + `[NUMERICAL]` (37–41 digits) | Rectangular: $e_1 > 0$ ALWAYS. Rhombic: $e_1 > 0 \iff g_3 > 0 \iff \operatorname{Im}\tau > \frac{1}{2}$; $e_1 = 0 \iff \tau = \frac{1+i}{2}$; $e_1 < 0 \iff \operatorname{Im}\tau < \frac{1}{2}$. |
| §2.2–2.3 | Endpoint asymptotics, bijection phase diagram ($\mathbb{R}$-group vs. compact $\mathbb{S}^1$-group phase), sharp $s = 0, q = \frac{1}{2}$ transition, and complex monodromy | `[PROVED]` | Global bijection $\Phi_{s,q;\tau}(I) = \mathbb{R}$ iff $s > 0$ or ($s = 0, q \ge \frac{1}{2}$). For $s < 0$ or ($s = 0, q < \frac{1}{2}$), $\Phi_{s,q;\tau}$ has bounded range $(-L, L)$ and induces a global circle diffeomorphism $E(\mathbb{R})^\circ \xrightarrow{\sim} \mathbb{R}/2L\mathbb{Z}$. |
| §3 | Cuspidal & trigonometric/hyperbolic nodal degenerations; exact recovery of Paper 4's nodal law at the 2-torsion wall | `[PROVED]` + `[NUMERICAL]` (18–32 digits) | Cuspidal limit of $\Phi'_{s,q;\tau}$ lands on Paper 4's ambient incomplete-beta hyperbola $\tilde{s}\beta = -1$ ($\tilde{s}=2s$), with $s=-1 \to \mathrm{SO}(2)$ $\arctan$; $\Psi'_{s,q;\tau}$ lands identically on Paper 4's $\beta = 0$ surface. Hyperbolic nodal 2-torsion wall $c_q = \frac{\pi^2}{6\omega_3'^2}$ reproduces Paper 4's `eq:nodal-law` $\ln z + \frac{cz}{1+z}$ identically. |
| §4.1 | Complete Bernstein / Stieltjes positive Picard-mixture theorem on $|s| \le 1$ (explicit density $\rho_{s,q}(\lambda)$) and $\mathbb{H}_+$ obstruction for $|s| > 1$ | `[PROVED]` + `[NUMERICAL]` (22–41 digits) | $F_{s,q}(w) = ((1-q)+qw^s)^{1/s}$ is a Complete Bernstein Function iff $|s| \le 1$. Every $\Phi_{s,q;\tau}$ on $|s| \le 1$ is a canonical positive mixture of 1st-kind ($u$), 2nd-kind ($-\zeta(u)$), and 3rd-kind Picard ($\Psi_{\tau,\lambda}(u)$) abelian integrals. |
| §4.2 | Induced elliptic arithmetic: strict subadditivity in the compact phase and disjointness of positivity and elliptic $2[r]2 = 4$ chambers | `[PROVED]` + `[NULL]` | Single-point $a \oplus a = 2a$ is pure gauge (`[NULL]`). In the compact phase with $\tilde\Phi(0^+) = 0$, $\tilde\Phi(2a) < 2\tilde\Phi(a)$ strictly on $(0, \omega_1)$. Moreover, $\wp''(a)=0 \implies \wp(2a) = -2\wp(a) \le 0$, so Paper 4's elliptic $2[r]2=4$ locus never lies inside $\wp > 0$. |
| §5 | Global pairwise Lie classification across the entire elliptic $(s, u, q)$ surface, $s = -1$ Lie-infiniteness, and the 6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands on extended $s = 0$ | `[PROVED]` + `[PROVED (computer-assisted)]` | On $\mathbb{R} \times [0,1]$, **ZERO** finite-dimensional pairwise Lie closures exist for ANY smooth elliptic curve (even on $s=-1$ and $\{V_0^{\mathrm{ell}}, V_1^{\mathrm{ell}}\}$!). On extended $s = 0$ ($q, q' \in \mathbb{R}$), generic $j \notin \{0,1728\}$ has ZERO closures, while $j = 1728$ and $j = 0$ each possess **EXACTLY THREE** $\mathfrak{sl}_2(\mathbb{R})$ pairs! |
| §6 | $\mathrm{SL}_2(\mathbb{Z})$ modular Möbius covariance and Eisenstein ($j=0$) / Lemniscatic ($j=1728$) CM laws | `[PROVED]` + `[NUMERICAL]` (38–45 digits) | $\gamma \in \mathrm{SL}_2(\mathbb{Z})$ induces $c_{\gamma\cdot_s q} = (c\tau+d)^{2s} c_q$. Lemniscatic: $\mathbb{Z}_4$-invariance for $s \in 2\mathbb{Z}$, involution $\iota(q) = \frac{-q}{1-2q}$ for odd $s$. Eisenstein: $\mathbb{Z}_6$-invariance for $s \in 3\mathbb{Z}$, order-3 complex Möbius twist $\sigma_s(q) = \frac{q\omega^s}{(1-q)+q\omega^s}$ for $3 \nmid s$, and $\mathbb{Z}_3$-orbit product $s = 1 \to s = 3$. |

---

## 0. Standing Conventions & Notation Reconciliation with Paper 4

### 0.1 Notation Reconciliation
In Paper 4, two section-local notations were used:
- In `paper4/sections/elliptic.tex`, the elliptic pencil parameter was written $s$, giving $\Phi_s(u) = (1-s)u - s\zeta(u)$.
- In `paper4/sections/surface.tex` and `paper4/sections/lie.tex`, $s \in \mathbb{R}$ denotes the **power-mean form/field duality exponent** and $q \in [0, 1]$ denotes the **rank weight**, giving the rational $(s, q)$ surface $\Phi'^{\mathrm{rat}}_{s,q}(x) = ((1-q) + q x^{-s})^{1/s}$ ($s \neq 0$) and $\Phi'^{\mathrm{rat}}_{0,q}(x) = x^{-q}$.

Throughout this document, we adopt the unified convention of `surface.tex` and `lie.tex`:
- $s \in \mathbb{R}$ is the **power-mean duality exponent**;
- $q \in [0, 1]$ is the **rank weight**, with odds parameter $c_q := \frac{q}{1-q} \in (0, \infty)$ for $q \in (0, 1)$ (so $\alpha_q = (1-q)/q = c_q^{-1}$);
- $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z} \subset \mathbb{C}$ is a lattice with half-periods $\omega_1 > 0$, $\omega_3 \in \mathbb{H} := \{\operatorname{Im} z > 0\}$, modular parameter $\tau := \omega_3 / \omega_1 \in \mathbb{H}$, and third half-period $\omega_2 := \omega_1 + \omega_3$ (so $\omega_2 \equiv -\omega_1 - \omega_3 \pmod{\Lambda}$);
- $E_\tau := \mathbb{C}/\Lambda$ is the associated smooth elliptic curve with Weierstrass functions $\wp, \zeta, \sigma$ satisfying $\zeta' = -\wp$, $\sigma'/\sigma = \zeta$, and
  $$\wp'(u)^2 = f(\wp(u)), \qquad f(x) := 4x^3 - g_2 x - g_3 = 4(x - e_1)(x - e_2)(x - e_3),$$
  where $e_k := \wp(\omega_k)$, $e_1 + e_2 + e_3 = 0$, $\Delta := g_2^3 - 27g_3^2 \neq 0$, $j := 1728 g_2^3/\Delta$, and $\eta_k := \zeta(\omega_k)$ satisfying Legendre's relation $\eta_1\omega_3 - \eta_3\omega_1 = \frac{i\pi}{2}$.

For a lattice invariant under complex conjugation ($\bar\Lambda = \Lambda$, so $g_2, g_3 \in \mathbb{R}$), $I := (0, 2\omega_1)$ denotes the **real identity branch** (the open interval inside the identity oval $E_\tau(\mathbb{R})^\circ \setminus \{O\}$), and $I_{\mathrm{half}} := (0, \omega_1)$ is its fundamental half-interval, on which $\wp$ decreases strictly from $+\infty$ to $e_{\min} := e_1 = \wp(\omega_1)$ (the largest real root of $f(x) = 0$) and $\wp'(u) = -\sqrt{f(\wp(u))} < 0$. We denote the positivity locus by $I_0 := \{u \in I : \wp(u) > 0\}$.

### 0.2 Definition of the Elliptic $(s, u, q)$ Power-Mean Generator Surface

**Definition 0.1 (Elliptic $(s, u, q)$ surface and variants).**
Let $F_{s,q} : (0, \infty) \to (0, \infty)$ be the weighted power mean of $1$ and $w$ of order $s$ with weights $(1-q, q)$:
$$F_{s,q}(w) := \begin{cases} \bigl((1-q) + q w^s\bigr)^{1/s}, & s \neq 0, \\ w^q, & s = 0, \end{cases} \qquad (s \in \mathbb{R},\; q \in [0, 1]).$$
On $I_0 = \{u \in (0, 2\omega_1) : \wp(u;\tau) > 0\}$, the **elliptic $(s, u, q)$ generator derivative**, **invariant $1$-form**, and **translation vector field** are defined by
$$\Phi'_{s,q;\,\tau}(u) := F_{s,q}\bigl(\wp(u;\tau)\bigr) = \begin{cases} \bigl((1-q) + q\,\wp(u;\tau)^s\bigr)^{1/s}, & s \neq 0, \\ \wp(u;\tau)^q, & s = 0, \end{cases} \tag{0.1}$$
$$\omega_{s,q;\,\tau} := \Phi'_{s,q;\,\tau}(u)\,du, \qquad V_{s,q;\,\tau}^{\mathrm{ell}} := \frac{1}{\Phi'_{s,q;\,\tau}(u)}\,\partial_u. \tag{0.2}$$
At the universal boundary weights $q = 0$ and $q = 1$, every slice recovers:
$$\Phi'_{s,0;\,\tau}(u) = 1 \quad (V_0^{\mathrm{ell}} = \partial_u), \qquad \Phi'_{s,1;\,\tau}(u) = \wp(u;\tau) \quad \bigl(V_1^{\mathrm{ell}} = \wp(u;\tau)^{-1}\partial_u\bigr).$$
We also track two natural structural variants:
1. **Half-exponent variant** (exact cuspidal match to Paper 4's $\beta = 0$ rational surface, §3):
   $$\Psi'_{s,q;\,\tau}(u) := \bigl((1-q) + q\,\wp(u;\tau)^{s/2}\bigr)^{1/s} \quad (s \neq 0), \qquad \Psi'_{0,q;\,\tau}(u) := \wp(u;\tau)^{q/2}.$$
2. **Shifted variant** (positivity restoration on rhombic lattices with $e_1 \le 0$, §2):
   $$\Phi'_{s,q;\,\tau, c}(u) := F_{s,q}\bigl(\wp(u;\tau) - c\bigr) \qquad (c < e_1).$$

Notice immediately the exact algebraic relation to Paper 4's rational $(s, q)$ surface:
$$\Phi'_{s,q;\,\tau}(u) = \Phi'^{\mathrm{rat}}_{s,q}\!\left(\frac{1}{\wp(u;\tau)}\right) \qquad (\forall u \in I_0). \tag{0.3}$$

---

## 1. Unification of the Three Kinds of Elliptic Integrals & Algebraic Group Extensions

### 1.1 The $s = 1$ ($\mathbb{G}_a$) and $s = -1$ ($\mathbb{G}_m$) Slices: Exact Closed Forms, Real Phases, and 2-Torsion Walls

**At $s = 1$:** $\Phi'_{1,q;\tau}(u) = (1-q) + q\,\wp(u;\tau)$ integrates to
$$\Phi_{1,q;\,\tau}(u) = (1-q)u - q\,\zeta(u;\tau) + C,$$
recovering Paper 4's elliptic pencil (`paper4/sections/elliptic.tex`, eq. (28)). Here $\omega_{1,q;\tau}$ is a meromorphic differential of the **2nd kind** on $E_\tau$ (unique double pole at $O$, zero residue), realizing the logarithm of a one-parameter pullback in the universal vector extension $0 \to \mathbb{G}_a \to E^\natural \to E_\tau \to 0$.

**At $s = -1$:** Writing $c_q := q/(1-q) > 0$ for $q \in (0, 1)$, we have the exact partial-fraction decomposition
$$\Phi'_{-1,q;\,\tau}(u) = \frac{\wp(u)}{(1-q)\wp(u) + q} = \frac{1}{1-q}\left(1 - \frac{c_q}{\wp(u) + c_q}\right). \tag{1.1}$$

**Theorem 1.1 ($s = -1$ Rosenlicht/Picard closed form, real phase transitions, 2-torsion walls, and exact $A$-period; `[PROVED]`, `[NUMERICAL]` to 38–42 digits).**
*Let $\Lambda$ be a real lattice with $e_1 > 0$, let $q \in (0, 1)$, $c_q := q/(1-q) > 0$, and normalize $\Phi_{-1,q;\tau}(0) = 0$. Let $p = p(q, \tau) \in \mathbb{C}/\Lambda$ satisfy $\wp(p;\tau) = -c_q$.*

1. **(Generic closed form, $-c_q \notin \{e_2, e_3\}$):** *Whenever $\wp'(p) \neq 0$, the differential $\omega_{-1,q;\tau}$ is a meromorphic differential of the **3rd kind** on $E_\tau$ with simple poles at $\pm p$ and residues $\mp \frac{c_q}{(1-q)\wp'(p)}$, realizing a line-pullback logarithm of Rosenlicht's generalized Jacobian $J_{\tau,[p]+[-p]} := \operatorname{Pic}(E_\tau, [p]+[-p])$ (a $\mathbb{G}_m$-extension of $E_\tau$). On $I = (0, 2\omega_1)$,*
   $$\Phi_{-1,q;\,\tau}(u) = \left(\frac{1}{1-q} - \frac{2c_q\,\zeta(p)}{(1-q)\wp'(p)}\right)u - \frac{c_q}{(1-q)\wp'(p)}\,\ln\frac{\sigma(p - u)}{\sigma(p + u)}, \tag{1.2}$$
   *where the logarithm is taken as the continuous branch vanishing at $u = 0$.*

2. **(2-torsion wall degeneration, $-c_q = e_k$ for $k \in \{2, 3\}$):** *At the critical weights $q_k := \frac{-e_k}{1 - e_k} \in (0, 1)$ (whenever $e_k < 0$ is real), the two simple poles $\pm p$ collide at the $2$-torsion point $p = \omega_k$ ($\wp'(\omega_k) = 0$), forming a double pole with zero residue. The $\mathbb{G}_m$-extension $J_{\tau,[p]+[-p]}$ degenerates to the translated **2nd-kind universal vector extension** $E^\natural_{\omega_k}$ (a $\mathbb{G}_a$-extension), and (1.2) degenerates smoothly to*
   $$\Phi_{-1,q_k;\,\tau}(u) = (1 - e_k)\left(1 - \frac{e_k^2}{(e_k - e_i)(e_k - e_j)}\right)u - \frac{e_k(1 - e_k)}{(e_k - e_i)(e_k - e_j)}\bigl(\zeta(u + \omega_k) - \eta_k\bigr), \tag{1.3}$$
   *where $\{i, j, k\} = \{1, 2, 3\}$.*

3. **(Real torus phase diagram on $q \in (0, 1)$):**
   - *On a **rectangular lattice** ($\Delta > 0$, $\tau = iT$, $e_1 > e_2 > e_3$, $e_1 > 0 > e_3$, where $\operatorname{sgn}(e_2) = \operatorname{sgn}(1 - T)$):*
     - **Phase A** ($-c_q < e_3$, i.e. $q \in (q_3, 1)$, always nonempty): $p = iy_0 \in (0, \omega_3)$ is purely imaginary, $\bar p = -p$, $\wp'(p) \in i\mathbb{R}_{<0}$, $|\sigma(p-u)/\sigma(p+u)| = 1$. The real divisor $[p]+[-p]$ is non-split and $J_{\tau,[p]+[-p]}(\mathbb{R})$ has **compact torus kernel $\mathrm{SO}(2) \cong \mathbb{S}^1$** (elliptic $\arctan$-type).
     - **Wall $q = q_3$** ($p = \omega_3$): **parabolic $\mathbb{G}_a$-extension** $E^\natural_{\omega_3}$.
     - **Phase B** ($e_3 < -c_q < \min(0, e_2)$, i.e. $q \in (q_2^+, q_3)$ where $q_2^+ := \max(0, q_2)$): $p = x_0 + \omega_3$ ($x_0 \in (0, \omega_1)$) lies on the non-identity real oval $E_\tau(\mathbb{R})^\circ_-$, $\bar p \equiv p \pmod{\Lambda}$, $\wp'(p) \in \mathbb{R}_{>0}$, and $e^{2\eta_3 u}\sigma(p-u)/\sigma(p+u) \in \mathbb{R}_{>0}$. The real divisor $[p]+[-p]$ is split and $J_{\tau,[p]+[-p]}(\mathbb{R})$ has **split torus kernel $\mathbb{G}_m(\mathbb{R}) = \mathbb{R}^\times$** (hyperbolic $\ln$-type).
     - **Wall $q = q_2$** (present iff $T > 1$, i.e. $e_2 < 0 \iff g_3 > 0$, $p = \omega_2$): **parabolic $\mathbb{G}_a$-extension** $E^\natural_{\omega_2}$.
     - **Phase C** ($e_2 < -c_q < 0$, i.e. $q \in (0, q_2)$, present iff $T > 1$): $p = \omega_1 + iy_0$ ($y_0 \in (0, \omega_3')$) lies on the vertical edge, $\bar p \equiv -p \pmod{\Lambda}$, $\wp'(p) \in i\mathbb{R}_{>0}$, returning to the **compact torus kernel $\mathrm{SO}(2)$**.
   - *On a **rhombic lattice** with $g_3 > 0$ ($\Delta < 0$, $e_1 > 0$, $e_2, e_3 \notin \mathbb{R}$): $p = iy_0$ remains purely imaginary for ALL $q \in (0, 1)$, so every $q \in (0, 1)$ lies in the single non-split **compact $\mathrm{SO}(2)$ phase** with zero $2$-torsion walls.*

4. **(Exact $A$-period formula):** *Choosing $p = p(q,\tau)$ continuously along the quarter-rectangle boundary $[0,\omega_3] \cup [\omega_3,\omega_2] \cup [\omega_2,\omega_1)$ (or along $(0, i\omega_3')$ in the rhombic case), the full real $A$-period $\Pi_A(-1,q;\tau) := \int_0^{2\omega_1} \Phi'_{-1,q;\tau}(u)\,du > 0$ is given uniformly across all generic phases A, B, C by*
   $$\Pi_A(-1, q;\,\tau) = \frac{2\omega_1}{1-q} - \frac{c_q}{(1-q)\wp'(p)}\Bigl(4\omega_1\zeta(p) - 4\eta_1 p + 2\pi i\Bigr), \tag{1.4}$$
   *with smooth limit at the $2$-torsion wall $q = q_k$:*
   $$\Pi_A(-1, q_k;\,\tau) = 2(1 - e_k)\left[\left(1 - \frac{e_k^2}{(e_k-e_i)(e_k-e_j)}\right)\omega_1 - \frac{e_k}{(e_k-e_i)(e_k-e_j)}\,\eta_1\right]. \tag{1.5}$$

*Proof.*
(1) Recall the classical Weierstrass third-kind identity
$$\frac{\wp'(p)}{\wp(u) - \wp(p)} = \zeta(u - p) - \zeta(u + p) + 2\zeta(p).$$
Indeed, the right-hand side is elliptic in $u$ (the $2\eta_k$ shifts cancel), has simple poles only at $u \equiv \pm p \pmod{\Lambda}$ with residues $\pm 1$ matching the left-hand side, and both sides vanish at $u = 0$ (since $\zeta$ is odd); hence they agree identically by Liouville's theorem. Since $\frac{d}{du}\ln\frac{\sigma(p-u)}{\sigma(p+u)} = -\zeta(p-u) - \zeta(p+u) = \zeta(u-p) - \zeta(u+p)$ and $\frac{\sigma(p-0)}{\sigma(p+0)} = 1$, integrating (1.1) with $\wp(p) = -c_q$ yields (1.2). Because $\omega_{-1,q;\tau}$ has simple poles at $\pm p$ with opposite nonzero residues and is regular elsewhere on $E_\tau$, it is a canonical differential of the third kind for the divisor $D = [p] + [-p]$, whose integral parametrizes the $\mathbb{G}_m$-fibre of Rosenlicht's generalized Jacobian $J_{\tau,D}$.

(2) By the Weierstrass half-period shift identity, $\wp(u + \omega_k) - e_k = \frac{(e_k - e_i)(e_k - e_j)}{\wp(u) - e_k}$. Substituting $\frac{1}{\wp(u) - e_k} = \frac{\wp(u+\omega_k) - e_k}{(e_k-e_i)(e_k-e_j)}$ into (1.1) at $c_{q_k} = -e_k$, $1/(1-q_k) = 1 - e_k$, and integrating $-\wp(u+\omega_k) = \zeta'(u+\omega_k)$ with normalization $\Phi(0) = 0$ gives (1.3).

(3) On a rectangular lattice ($\omega_1 > 0$, $\omega_3 = i\omega_3'$), $\wp$ maps the four edges of the quarter-rectangle $[0,\omega_1]\times[0,\omega_3]$ bijectively onto the four real intervals $(\infty, e_1)$, $(e_1, e_2)$, $(e_2, e_3)$, $(e_3, -\infty)$. As $-c_q$ varies over $(-\infty, 0)$, the preimage $p$ traverses the three segments described in Phases A, B, C, hitting $\omega_3$ at $-c_q = e_3$ and (when $e_2 < 0$) $\omega_2$ at $-c_q = e_2$. Reality of (1.2) follows in each phase: in Phase A, $\bar p = -p$ gives $\overline{\sigma(p-u)/\sigma(p+u)} = \sigma(-p-u)/\sigma(-p+u) = \sigma(p+u)/\sigma(p-u)$, so $\ln\frac{\sigma(p-u)}{\sigma(p+u)} \in i\mathbb{R}$, cancelling $\wp'(p) \in i\mathbb{R}$; in Phase B, $\bar p = p - 2\omega_3$ and $\sigma(z - 2\omega_3) = -e^{-2\eta_3(z-\omega_3)}\sigma(z)$ yield $\overline{e^{2\eta_3 u}\sigma(p-u)/\sigma(p+u)} = e^{2\eta_3 u}\sigma(p-u)/\sigma(p+u) \in \mathbb{R}_{>0}$ and $\zeta(p) - \eta_3 \in \mathbb{R}$, matching $\wp'(p) \in \mathbb{R}_{>0}$; in Phase C, $\bar p = -p + 2\omega_1$ yields $\overline{e^{-2\eta_1 u}\sigma(p-u)/\sigma(p+u)} = (e^{-2\eta_1 u}\sigma(p-u)/\sigma(p+u))^{-1}$, matching $\wp'(p) \in i\mathbb{R}_{>0}$. In the rhombic case ($g_3 > 0$, $e_1 > 0$), $2i\omega_3' = 2\omega_3 - 2\omega_1 \in \Lambda$ and $i\omega_3' \equiv \omega_1 \pmod{\Lambda}$, so $\wp(it)$ increases strictly from $-\infty$ to $e_1 > 0$ on $t \in (0, \omega_3')$, placing $p \in (0, i\omega_3')$ for all $q \in (0, 1)$.

(4) Under $u \mapsto u + 2\omega_1$, the quasi-periodicity identities $\sigma(z \pm 2\omega_1) = -e^{\pm 2\eta_1(z \pm \omega_1)}\sigma(z)$ give
$$\frac{\sigma(p - (u + 2\omega_1))}{\sigma(p + (u + 2\omega_1))} = e^{-4\eta_1 p}\,\frac{\sigma(p - u)}{\sigma(p + u)}.$$
Hence $\int_0^{2\omega_1} \frac{du}{\wp(u) - \wp(p)} = \frac{1}{\wp'(p)}(4\omega_1\zeta(p) - 4\eta_1 p + 2\pi i n)$ for an integer $n$ constant along any path of $p$ disjoint from $[0, 2\omega_1]$. Evaluating the asymptotic limit $p = i\varepsilon \to 0^+$ ($\varepsilon > 0$): on one hand $\int_0^{2\omega_1}\frac{du}{\wp(u) + \varepsilon^{-2}} = 2\omega_1\varepsilon^2 - \pi\varepsilon^3 + O(\varepsilon^4)$ (since near $u = 0$ and $2\omega_1$, $\int_0^{\omega_1}(\varepsilon^2 - \frac{\varepsilon^4}{u^2+\varepsilon^2})du = \omega_1\varepsilon^2 - \frac{\pi}{2}\varepsilon^3 + O(\varepsilon^4)$); on the other hand $\zeta(i\varepsilon) = -i\varepsilon^{-1} + O(\varepsilon^3)$ and $\wp'(i\varepsilon) = -2/(i\varepsilon)^3 = -2i\varepsilon^{-3} + O(\varepsilon)$, so
$$\frac{4\omega_1(-i\varepsilon^{-1}) + 2\pi i n + O(\varepsilon)}{-2i\varepsilon^{-3}} = 2\omega_1\varepsilon^2 - \pi n \varepsilon^3 + O(\varepsilon^4),$$
forcing $n = +1$. (In Phase B, Legendre's relation gives $\operatorname{Im}(4\omega_1\zeta(p) - 4\eta_1 p) = 4(\omega_1\eta_3 - \eta_1\omega_3) = -2\pi i$, which $+2\pi i$ cancels identically to zero!) Substituting into (1.1) proves (1.4); evaluating (1.3) at $u = 2\omega_1$ using $\zeta(2\omega_1 + \omega_k) - \zeta(\omega_k) = 2\eta_1$ yields (1.5). $\blacksquare$

*Numerical check (`verify_elliptic_suq.py`, Front 1):* At $\tau = 1.4i$ ($\omega_1 = 1$, $e_1 \approx 1.6509$, $e_2 \approx -0.5825$, $e_3 \approx -1.0684$, $q_2 \approx 0.3681$, $q_3 \approx 0.5165$), (1.2), (1.3), (1.4), and (1.5) match 40-digit numerical quadrature to errors $\le 2.3 \times 10^{-38}$ across Phases A, B, C and both 2-torsion walls (and to $3.5 \times 10^{-41}$ on the rhombic lattice $\tau = 0.5 + 0.8i$).

---

### 1.2 The Elliptic Box–Cox Slice ($s = 0$): Exact Reductions at $q = 0, 1, -1, \pm\frac{1}{2}$

On the $s = 0$ slice, $\Phi'_{0,q;\tau}(u) = \wp(u;\tau)^q$, interpolating between 1st-kind ($q = 0$: $\Phi_{0,0}(u) = u$) and 2nd-kind ($q = 1$: $\Phi_{0,1}(u) = -\zeta(u)$).

**Theorem 1.2 (Exact elliptic Box–Cox integrals at $q = -1$ and $q = \pm\frac{1}{2}$; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to 40 digits).**
*Let $E_\tau$ be a smooth real elliptic curve with invariants $(g_2, g_3)$ and $j = j(E_\tau)$.*

1. **($q = -1$, $\int \frac{du}{\wp(u)}$):**
   - *If $g_3 \neq 0$, let $p_0 \in \mathbb{C}/\Lambda$ satisfy $\wp(p_0) = 0$ (so $\wp'(p_0) = \pm\sqrt{-g_3} \neq 0$). Then*
     $$\int \frac{du}{\wp(u)} = \frac{1}{\wp'(p_0)}\left[\ln\frac{\sigma(p_0 - u)}{\sigma(p_0 + u)} + 2\zeta(p_0)\,u\right] + C \qquad (\text{3rd-kind on } E_\tau).$$
   - *If $g_3 = 0$ ($j = 1728$, $e_k = 0$ for the zero root $\omega_k$), then $\frac{1}{\wp(u)} = -\frac{4}{g_2}\wp(u + \omega_k)$, so*
     $$\int \frac{du}{\wp(u)} = \frac{4}{g_2}\,\zeta(u + \omega_k) + C \qquad (\text{2nd-kind on } E_\tau).$$

2. **($q = \pm\frac{1}{2}$, generic $g_3 \neq 0$, bielliptic genus-2 cover and exact reduction to $E'_\tau$):**
   *Setting $z = \sqrt{\wp(u)}$, the differentials $\omega_{0,\pm 1/2;\tau} = \wp(u)^{\pm 1/2}\,du$ lift to the smooth **bielliptic genus-$2$ hyperelliptic curve***
   $$C_{0,1/2} : y^2 = 4z^6 - g_2 z^2 - g_3 \qquad \bigl(\operatorname{Jac}(C_{0,1/2}) \sim E_\tau \times E'_\tau\bigr),$$
   *and descend under the involution $(z, y) \mapsto (-z, -y)$ to the **elliptic curve** $E'_\tau : Y^2 = x(4x^3 - g_2 x - g_3)$ (genus $1$, branched at $\{0, e_1, e_2, e_3\}$). Under the birational Weierstrass map*
   $$X := -\frac{g_3}{4\wp(u)} - \frac{g_2}{12}, \qquad \frac{du}{\sqrt{\wp(u)}} = -\operatorname{sgn}(g_3)\,\frac{dX}{\sqrt{4X^3 - g_2(E'_\tau)X - g_3(E'_\tau)}}, \tag{1.6}$$
   *the Weierstrass invariants, discriminant, and $j$-invariant of $E'_\tau$ are exactly:*
   $$g_2(E'_\tau) = \frac{g_2^2}{12}, \qquad g_3(E'_\tau) = \frac{g_2^3 - 54g_3^2}{216}, \qquad \Delta(E'_\tau) = \frac{g_3^2\,\Delta(E_\tau)}{16}, \qquad j(E'_\tau) = \frac{j(E_\tau)^2}{4\bigl(j(E_\tau) - 1728\bigr)}. \tag{1.7}$$
   *Consequently, for $g_3 \neq 0$, $\Phi_{0,-1/2;\tau}(u) = \int \frac{du}{\sqrt{\wp(u)}}$ is a **pure 1st-kind elliptic integral** on $E'_\tau$, while $\Phi_{0,1/2;\tau}(u) = \int \sqrt{\wp(u)}\,du$ is a **3rd-kind elliptic integral** on $E'_\tau$ (with simple poles at $\wp_{E'_\tau}(p') = -g_2/12$).*

3. **(Elementary CM degenerations of $q = \pm\frac{1}{2}$):**
   - *At $j = 1728$ ($g_3 = 0$), $\Delta(E'_\tau) = 0$ (genus $0$!), and BOTH $q = \pm\frac{1}{2}$ become elementary on $(0, \omega_1)$:*
     - *Lemniscatic ($g_2 = 4e_1^2 > 0$, $\tau = i$):*
       $$\Phi_{0,1/2;\,i}(u) = -\frac{1}{2}\operatorname{arccosh}\!\left(\frac{\wp(u;i)}{e_1}\right) + C, \qquad \Phi_{0,-1/2;\,i}(u) = \frac{1}{2e_1}\arcsin\!\left(\frac{e_1}{\wp(u;i)}\right) + C.$$
     - *Rotated square ($g_2 < 0$, $\tau = \frac{1+i}{2}$):* $\Phi_{0,1/2}(u) = -\frac{1}{2}\operatorname{arcsinh}\!\left(\frac{2\wp(u)}{\sqrt{|g_2|}}\right) + C$.
   - *At $j = 0$ ($g_2 = 0$, $g_3 \neq 0$, Eisenstein), $j(E'_\tau) = 0$ ($E'_\tau \cong_{\mathbb{C}} E_\tau$), so $q = -\frac{1}{2}$ stays 1st-kind elliptic, **whereas $q = +\frac{1}{2}$ descends by $\mathbb{Z}_3$-symmetry $x \mapsto \omega x$ to genus $0$ ($t = \wp^{3/2}$) and becomes elementary!*** *On $(0, \omega_1)$:*
     $$\Phi_{0,1/2;\,\mathrm{Eis}}(u) = \begin{cases} -\frac{1}{3}\operatorname{arccosh}\!\left(\frac{2\wp(u)^{3/2}}{\sqrt{g_3}}\right) + C & (g_3 > 0), \\[6pt] -\frac{1}{3}\operatorname{arcsinh}\!\left(\frac{2\wp(u)^{3/2}}{\sqrt{|g_3|}}\right) + C & (g_3 < 0,\; \wp(u) > 0). \end{cases}$$

*Proof.*
(1) Follows directly from Theorem 1.1(1)–(2) with $c_q \to 0$ (i.e. $p \to p_0$ where $\wp(p_0) = 0$, using $(e_k - e_i)(e_k - e_j) = -g_2/4$ when $e_k = 0$).

(2) Putting $x = \wp(u) = z^2$ ($dx = 2z\,dz$, $\wp'(u) = -y$ on $(0, \omega_1)$ where $y = \sqrt{4x^3 - g_2 x - g_3} > 0$) gives $du = -dx/y = -2z\,dz/y$, so $\wp^{-1/2}\,du = -2\,dz/y$ and $\wp^{1/2}\,du = -2z^2\,dz/y$. Both are invariant under $\sigma_2(z, y) = (-z, -y)$ whose quotient is $E'_\tau : Y^2 = x(4x^3 - g_2 x - g_3)$ ($Y = zy$). Setting $t = 1/x = -4X/g_3 - g_2/(3g_3)$ transforms $-g_3 t^3 - g_2 t^2 + 4$ identically into $(16/g_3^2)(4X^3 - g_2(E'_\tau)X - g_3(E'_\tau))$ (verified symbolically in `verify_elliptic_suq.py`), yielding (1.6) and (1.7), while $\sqrt{\wp}\,du = x\frac{du}{\sqrt{\wp}} = \frac{-g_3}{4(X + g_2/12)}\frac{du}{\sqrt{\wp}}$ has simple poles at $X = -g_2/12$ ($t = 0$, where $W = \pm 2 \neq 0$).

(3) At $g_3 = 0$, $4x^3 - g_2 x = x(4x^2 - g_2)$, so $\sqrt{x}\,dx/\sqrt{x(4x^2-g_2)} = dx/\sqrt{4x^2 - g_2}$ and $dx/\sqrt{x^2(4x^2-g_2)} = dx/(x\sqrt{4x^2-g_2})$, integrating directly to $\operatorname{arccosh}/\operatorname{arcsinh}$ and $\arcsin$. At $g_2 = 0$, $t = x^{3/2}$ gives $dt = \frac{3}{2}\sqrt{x}\,dx$, so $-\frac{\sqrt{x}\,dx}{\sqrt{4x^3 - g_3}} = -\frac{2}{3}\frac{dt}{\sqrt{4t^2 - g_3}}$, integrating to $-\frac{1}{3}\operatorname{arccosh}(2t/\sqrt{g_3})$ (for $g_3 > 0$) or $-\frac{1}{3}\operatorname{arcsinh}(2t/\sqrt{|g_3|})$ (for $g_3 < 0$). $\blacksquare$

---

### 1.3 Algebraic Group Logarithm Rigidity Across All $(s, q)$

**Theorem 1.3 (Meromorphicity & algebraic group extension rigidity on $E_\tau$; `[PROVED]`).**
*Let $E_\tau$ be a smooth elliptic curve ($\Delta \neq 0$) and let $q \in (0, 1)$, $s \in \mathbb{R}$.*
1. *The differential $\omega_{s,q;\tau} = \Phi'_{s,q;\tau}(u)\,du$ is a **single-valued meromorphic $1$-form on $E_\tau$** if and only if $s \in \{1, -1\}$ (recovering exclusively the $\mathbb{G}_a$-extension $E^\natural$ at $s = 1$ and the $\mathbb{G}_m$-extension $J_{\tau,[p]+[-p]}$ / degenerated $E^\natural_{\omega_k}$ at $s = -1$).*
2. *Even allowing pullbacks to **finite unramified covers** $\widetilde{E}_\tau \to E_\tau$, $\omega_{s,q;\tau}$ is unramified on $E_\tau$ (has zero local branch points on $E_\tau$) for $q \in (0, 1)$ **if and only if** either:*
   - *$s \in \{1, -1\}$ (single-valued on $E_\tau$ itself); or*
   - *$g_3 = 0$ ($j = 1728$) and $(s, q)$ is one of the isolated elementary-degeneration points:*
     - *$s = 0$, $q = \frac{1}{2}$ (integrating to $\operatorname{arccosh}/\operatorname{arcsinh}$ of $\wp$, Theorem 1.2(3)), or*
     - *$g_2 < 0$ (rotated square), $s = 2$, $q = \frac{4}{4 + |g_2|}$ (where $\Phi_{2,q}(u) = -\sqrt{q\wp(u)} + C$, exact differential of a rational function on a $2$-isogenous cover $\widetilde{E}_\tau$), or $s = -2$, $q = \frac{4}{4 + |g_2|}$ (elementary rational integral $-\frac{4}{\sqrt{1-q}}\int \frac{t^2\,dt}{4t^4 + |g_2|}$ in $t = \sqrt{\wp(u)}$).*
   *In particular, NO parameter $s \notin \{-1, 1\}$ with $q \in (0, 1)$ produces a non-trivial algebraic group extension of $E_\tau$.*

*Proof.*
- **Case $s = 0$:** Near $u = 0$, $\wp(u)^q \sim u^{-2q}$ has local monodromy $e^{-4\pi i q}$, forcing $2q \in \mathbb{Z}$, hence $q = \frac{1}{2}$ (since $q \in (0, 1)$). If $g_3 \neq 0$, $\wp$ has two simple zeros $\pm p_0$, where $\sqrt{\wp}$ has local monodromy $-1$ (ramified!). If $g_3 = 0$, $\wp$ has a double zero at $\omega_k$ and double pole at $0$, so $\sqrt{\wp}$ has no local branch points, **but** $\sqrt{\wp}$ cannot be single-valued on $E_\tau$: if it were, its divisor $[\omega_k] - [0]$ would give a degree-$1$ meromorphic function $E_\tau \to \mathbb{P}^1$, impossible for genus $1$ (explicitly, $\sqrt{\wp}$ is anti-periodic along a period of $\Lambda$, hence lives on a $2$-isogenous cover $\widetilde{E}_\tau$).
- **Case $s \notin \mathbb{Z}$:** Near $u = 0$, $\wp(u)^s \sim u^{-2s}$ has local monodromy $e^{-4\pi i s}$; this is trivial iff $2s \in \mathbb{Z}$. For $s = k + \frac{1}{2}$ ($k \in \mathbb{Z}$), $\wp^s = \wp^k\sqrt{\wp}$ is locally branched at $\wp^{-1}(0)$ when $g_3 \neq 0$; when $g_3 = 0$, $\sqrt{\wp}$ flips sign around a lattice period, sending $(1-q) + q\wp^s \mapsto (1-q) - q\wp^s$ (not single-valued!), and at any root of $(1-q) + q\wp^s = 0$ (which has $|2s| = |2k+1|$ roots, generically simple), raising to $1/s = 2/(2k+1)$ still yields nontrivial monodromy when $|2k+1| \ge 3$ (and at $s = \pm 1/2$, $\Phi'_{1/2,q} = ((1-q)+q\sqrt{\wp})^2$ has the cross term $2q(1-q)\sqrt{\wp}$ which is anti-periodic, while $\Phi'_{-1/2,q} = \wp / ((1-q)\sqrt{\wp} + q)^2$ is likewise not invariant under $\sqrt{\wp} \mapsto -\sqrt{\wp}$!).
- **Case $s \in \mathbb{Z}$, $|s| \ge 2$:** Set $h(u) := (1-q) + q\wp(u)^s$. Its zeros occur where $\wp(u) = \lambda_j$, where $\lambda_1, \dots, \lambda_{|s|} \in \mathbb{C}^\times$ are the $|s|$ distinct roots of $\lambda^s = -(1-q)/q < 0$. If any $\lambda_j \notin \{e_1, e_2, e_3\}$, then at $u_0 \in \wp^{-1}(\lambda_j)$ we have $\wp'(u_0) \neq 0$, so $h$ has a **simple zero** at $u_0$, and $h(u)^{1/s}$ has a local branch point of order $|s| \ge 2$! Since $|\{e_1, e_2, e_3\}| = 3$, this immediately eliminates all $|s| \ge 4$, and leaves only two special configurations where $\{\lambda_1, \dots, \lambda_{|s|}\} \subseteq \{e_1, e_2, e_3\}$:
  - $|s| = 3$: $\{\lambda_1, \lambda_2, \lambda_3\} = \{e_1, e_2, e_3\}$ occurs iff $g_2 = 0, g_3 < 0$ and $(1-q)/q = (|g_3|/4)^{\pm 1}$. Then $h(u)$ equals $q\wp'(u)^2/4$ (for $s = 3$) or $(1-q)\wp'(u)^2/(4\wp(u)^3)$ (for $s = -3$), which vanishes to exact order $2$ at each $\omega_k$; since $3 \nmid 2$, $h(u)^{\pm 1/3}$ still has a cube-root branch point at $\omega_k$!
  - $|s| = 2$: $\{\lambda_1, \lambda_2\} = \{+i\rho, -i\rho\} \subset \{e_1, e_2, e_3\}$ (with $e_1 + e_2 + e_3 = 0$) occurs iff $g_3 = 0, g_2 < 0$ ($\tau = \frac{1+i}{2}$) and $(1-q)/q = (|g_2|/4)^{\pm 1}$. Then $\wp^2 + |g_2|/4 = \wp'^2/(4\wp)$, giving $\Phi'_{2,q}(u) = -\sqrt{q}\wp'(u)/(2\sqrt{\wp(u)}) = \frac{d}{du}(-\sqrt{q\wp(u)})$ and $\Phi'_{-2,q}(u)\,du = -\frac{4}{\sqrt{1-q}}\frac{t^2\,dt}{4t^4 + |g_2|}$ ($t = \sqrt{\wp}$). Both are locally unramified on $E_\tau$ yet **anti-periodic** on $E_\tau$ (single-valued only on a $2$-isogenous cover $\widetilde{E}_\tau$, where they are pulled back from $\mathbb{P}^1$ via $t = \sqrt{\wp}$ rather than defining a non-trivial algebraic group extension of $E_\tau$). $\blacksquare$

---

## 2. Positivity, Bijection Phase Diagram, Asymptotics & Monodromy

### 2.1 Positivity on Rectangular and Rhombic Lattices

**Theorem 2.1 (Exact positivity chamber of $\wp$ on real lattices; `[PROVED]`, `[NUMERICAL]` to 37–41 digits).**
*Let $\Lambda$ be a smooth real lattice ($\bar\Lambda = \Lambda$, $\Delta \neq 0$) with least positive real period $2\omega_1 > 0$ and real minimum $e_1 = \wp(\omega_1) = \min_{u \in (0, 2\omega_1)} \wp(u)$.*
1. **Rectangular lattices ($\Delta > 0$, $\tau = iT$, $T > 0$):** *$e_1 > 0$ ALWAYS (and $e_3 < 0$, while $\operatorname{sgn}(e_2) = -\operatorname{sgn}(g_3) = \operatorname{sgn}(1 - T)$). Hence $\wp(u) \ge e_1 > 0$ on ALL of $I = (0, 2\omega_1)$.*
2. **Rhombic lattices ($\Delta < 0$, $\tau = \frac{1}{2} + iT$, $T > 0$):** *Writing $\Lambda_T := \mathbb{Z} + (\frac{1}{2} + iT)\mathbb{Z}$, the exact lattice involution*
   $$i\,\Lambda_T = (2T)\,\Lambda_{1/(4T)} \tag{2.1}$$
   *forces the exact modular reflection laws*
   $$g_2\!\left(\tfrac{1}{2} + iT\right) = (2T)^{-4}\,g_2\!\left(\tfrac{1}{2} + \tfrac{i}{4T}\right), \qquad g_3\!\left(\tfrac{1}{2} + iT\right) = -(2T)^{-6}\,g_3\!\left(\tfrac{1}{2} + \tfrac{i}{4T}\right). \tag{2.2}$$
   *Moreover, $\operatorname{sgn}(e_1) = \operatorname{sgn}(g_3)$, giving the sharp trichotomy:*
   - *$T > \frac{1}{2} \iff g_3 > 0 \iff e_1 > 0$: $\wp(u) \ge e_1 > 0$ on ALL of $I = (0, 2\omega_1)$.*
   - *$T = \frac{1}{2} \iff g_3 = 0, g_2 < 0 \iff e_1 = 0$ (rotated square): $\wp(u) > 0$ on $I \setminus \{\omega_1\}$, with a double zero at $\omega_1$.*
   - *$0 < T < \frac{1}{2} \iff g_3 < 0 \iff e_1 < 0$: $\wp(u) > 0$ only on $(0, u_*) \cup (2\omega_1 - u_*, 2\omega_1)$, where $u_* \in (0, \omega_1)$ is the unique zero of $\wp$ on $(0, \omega_1)$. (The shifted generator $\Phi'_{s,q;\tau,c}$ restores positivity on all of $I$ for any $c < e_1$.)*

*Proof.*
(1) Since $e_1 > e_2 > e_3$ are real and $e_1 + e_2 + e_3 = 0$, we have $3e_1 > e_1 + e_2 + e_3 = 0 > 3e_3$, so $e_1 > 0 > e_3$. Under $\tau \mapsto -1/\tau$, $g_3(i/T) = (iT)^6 g_3(iT) = -T^6 g_3(iT)$, so $g_3(i) = 0$; since $g_3(iT) \to \frac{1}{27}(\frac{\pi}{2\omega_1})^6 \cdot 8 > 0$ as $T \to \infty$ (from $e_1 \to \frac{\pi^2}{6\omega_1^2}, e_2, e_3 \to -\frac{\pi^2}{12\omega_1^2}$) and $g_3$ has a unique zero on $i\mathbb{R}_{>0}$ (at $j = 1728$), $\operatorname{sgn}(g_3) = \operatorname{sgn}(T - 1) = -\operatorname{sgn}(e_2)$.

(2) In $i\Lambda_T = i\mathbb{Z} + (-T + \frac{i}{2})\mathbb{Z}$, the two vectors $v_1 := i - 2(-T + \frac{i}{2}) = 2T$ and $v_2 := i - (-T + \frac{i}{2}) = T + \frac{i}{2} = 2T(\frac{1}{2} + \frac{i}{4T})$ are related to the basis $\{i, -T + \frac{i}{2}\}$ by $\begin{pmatrix} 1 & -2 \\ 1 & -1 \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$, proving (2.1). By homogeneity of $g_2, g_3$ (weights $4$ and $6$): $g_2(i\Lambda_T) = i^{-4}g_2(\Lambda_T) = g_2(\Lambda_T) = (2T)^{-4}g_2(\Lambda_{1/(4T)})$ and $g_3(i\Lambda_T) = i^{-6}g_3(\Lambda_T) = -g_3(\Lambda_T) = (2T)^{-6}g_3(\Lambda_{1/(4T)})$, proving (2.2). Since $e_2, e_3$ are complex conjugates ($e_3 = \bar e_2$), $g_3 = 4e_1 |e_2|^2$ gives $\operatorname{sgn}(e_1) = \operatorname{sgn}(g_3)$. At $T = \frac{1}{2}$, (2.2) forces $g_3(\frac{1+i}{2}) = 0$; as $T \to \infty$, $e_1 \to \frac{\pi^2}{6\omega_1^2} > 0$, and $j = 1728$ occurs uniquely at $T = \frac{1}{2}$ on $\operatorname{Re}\tau = \frac{1}{2}$, yielding the trichotomy. $\blacksquare$

---

### 2.2 Endpoint Asymptotics & Bijection Phase Diagram

Assume $e_1 > 0$ (so $\Phi'_{s,q;\tau}(u) > 0$ is real-analytic and even about $\omega_1$ on $I = (0, 2\omega_1)$). Normalize $\Phi_{s,q;\tau}(\omega_1) = 0$ (so $\Phi_{s,q;\tau}(2\omega_1 - u) = -\Phi_{s,q;\tau}(u)$ is odd about $\omega_1$), and define the half-period integral
$$L_{s,q;\,\tau} := \int_0^{\omega_1} \Phi'_{s,q;\,\tau}(u)\,du \in (0, \infty], \qquad \Phi_{s,q;\,\tau}(I) = (-L_{s,q;\,\tau},\, +L_{s,q;\,\tau}).$$

**Theorem 2.2 (Endpoint asymptotics and global bijection phase diagram; `[PROVED]`).**
*Let $\Lambda$ be a real lattice with $e_1 > 0$ and let $(s, q) \in \mathbb{R} \times (0, 1)$.*

1. **Midpoint asymptotic ($u = \omega_1 - \delta \to \omega_1^-$):** *With $M_s(e_1) := F_{s,q}(e_1) > 0$ and $f'(e_1) = 12e_1^2 - g_2 > 0$,*
   $$\Phi'_{s,q;\,\tau}(\omega_1 - \delta) = M_s(e_1)\left[1 + \frac{q e_1^{s-1}}{(1-q) + q e_1^s}\,\frac{f'(e_1)}{4}\,\delta^2 + O(\delta^4)\right] \qquad (\text{with } \tfrac{q}{e_1}\tfrac{f'(e_1)}{4}\delta^2 \text{ at } s = 0).$$

2. **Origin asymptotic ($u \to 0^+$) and exact phase diagram:**
   - **Non-compact $\mathbb{R}$-group phase ($L_{s,q;\tau} = +\infty$, $\Phi_{s,q;\tau} : I \xrightarrow{\sim} \mathbb{R}$ global bijection):**
     - **$s > 0$, all $q \in (0, 1)$:** $\Phi'_{s,q;\tau}(u) = q^{1/s} u^{-2}\bigl(1 + \frac{1-q}{sq}u^{2s} + O(u^{\min(4,4s)})\bigr)$, giving
       $$\Phi_{s,q;\,\tau}(u) = -\frac{q^{1/s}}{u} + \begin{cases} O(u^{2s-1}), & 0 < s < \frac{1}{2}, \\ 2q(1-q)\ln u + O(1), & s = \frac{1}{2}, \\ C_{s,q;\tau} + O(u^{\min(1, 2s-1)}), & s > \frac{1}{2}. \end{cases}$$
     - **$s = 0$, $q \in (\frac{1}{2}, 1]$:** $\Phi'_{0,q;\tau}(u) = u^{-2q}(1 + O(u^4)) \implies \Phi_{0,q;\tau}(u) = -\frac{u^{1-2q}}{2q-1} + C + O(u^{5-2q}) \to -\infty$.
     - **$s = 0$, $q = \frac{1}{2}$ (sharp critical line):** $\Phi'_{0,1/2;\tau}(u) = u^{-1}(1 + O(u^4)) \implies \Phi_{0,1/2;\tau}(u) = \ln u + C + O(u^4) \to -\infty$.
   - **Compact $\mathbb{S}^1$-group phase ($L_{s,q;\tau} < \infty$, bounded range $(-L_{s,q;\tau}, +L_{s,q;\tau})$):**
     - **$s = 0$, $q \in [0, \frac{1}{2})$:** $\Phi'_{0,q;\tau}(u) = u^{-2q}(1 + O(u^4))$ is integrable at $0^+$, with $\Phi_{0,q;\tau}(u) = -L_{0,q;\tau} + \frac{u^{1-2q}}{1-2q} + O(u^{5-2q})$.
     - **$s < 0$, all $q \in (0, 1)$ ($r := -s > 0$):** $\Phi'_{s,q;\tau}(u) = (1-q)^{-1/r}\bigl(1 - \frac{q}{r(1-q)}u^{2r} + O(u^{\min(4r, 2r+4)})\bigr)$ extends continuously to $[0, 2\omega_1]$ with finite positive boundary value $(1-q)^{1/s}$.
   *In the compact phase, $\Phi_{s,q;\tau}$ descends modulo periods to a **global diffeomorphism of circles***
   $$\overline{\Phi}_{s,q;\,\tau} : E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z} \xrightarrow{\;\sim\;} \mathbb{R}/\Pi_A(s,q;\tau)\mathbb{Z} \cong \mathbb{S}^1, \qquad \Pi_A(s,q;\tau) := 2 L_{s,q;\tau} \in (0, \infty).$$

*Proof.* Immediate from $\wp(u) = u^{-2} + \frac{g_2}{20}u^2 + O(u^4)$ as $u \to 0^+$, $\wp(\omega_1 - \delta) = e_1 + \frac{f'(e_1)}{4}\delta^2 + O(\delta^4)$ as $\delta \to 0$, and term-by-term integration; for $L_{s,q;\tau} < \infty$, $2\omega_1$-periodicity and positivity of $\Phi'_{s,q;\tau}$ imply $\Phi_{s,q;\tau}(u + 2\omega_1) = \Phi_{s,q;\tau}(u) + 2L_{s,q;\tau}$. $\blacksquare$

#### Comparison with Paper 4's Rational $(s, q)$ Phase Diagram

| Regime ($q \in (0, 1)$) | Rational $(s, q)$ surface on $(0, \infty)$ | Elliptic $(s, u, q)$ surface on $I = (0, 2\omega_1)$ ($e_1 > 0$) |
|---|---|---|
| $s > 0$ | $\Phi(\mathbb{R}_{>0}) = (-\infty, +\infty) = \mathbb{R}$ (global $\mathbb{R}$-group) | $\Phi(I) = (-\infty, +\infty) = \mathbb{R}$ (global $\mathbb{R}$-group; pole $u^{-2}$ vs. $x^{-1}$) |
| $s = 0$, $q \in [\frac{1}{2}, 1)$ | $\Phi(\mathbb{R}_{>0}) = (A, +\infty)$ (semi-infinite semigroup) | $\Phi(I) = (-\infty, +\infty) = \mathbb{R}$ (**shifted transition $q = 1 \to q = \frac{1}{2}$!**) |
| $s = 0$, $q \in (0, \frac{1}{2})$ | $\Phi(\mathbb{R}_{>0}) = (A, +\infty)$ (semi-infinite semigroup) | $\Phi(I) = (-L, +L)$ bounded (**compact $\mathbb{S}^1$-group** on $E(\mathbb{R})^\circ$) |
| $s < 0$ | $\Phi(\mathbb{R}_{>0}) = (A, +\infty)$ (semi-infinite semigroup) | $\Phi(I) = (-L, +L)$ bounded (**compact $\mathbb{S}^1$-group** on $E(\mathbb{R})^\circ$) |

---

### 2.3 Complex Monodromy and Ramified Cover Structure

**Proposition 2.3 (Branch divisor and Riemann–Hurwitz structure of $\omega_{s,q;\tau}$; `[PROVED]`).**
*Let $q \in (0, 1)$ and $s = m/n \in \mathbb{Q} \setminus \{0\}$ in lowest terms ($n \ge 1$, $\gcd(m, n) = 1$). On $E_\tau$, $\omega_{s,q;\tau}$ becomes a single-valued meromorphic $1$-form on a finite Galois branched cover $C_{s,q;\tau} \to E_\tau$ whose local branching over $E_\tau$ consists of:*
1. *At $u = 0$: ramification index $n/\gcd(2, n)$ (coming from $\wp(u)^{1/n} \sim u^{-2/n}$).*
2. *At $\wp^{-1}(0)$: if $g_3 \neq 0$, two points $\pm p_0$ each of ramification index $n$; if $g_3 = 0$, one $2$-torsion point $\omega_k$ of ramification index $n/\gcd(2, n)$.*
3. *At the zeros of $(1-q) + q\wp(u)^s = 0$: generically $2|m|$ distinct points $u_j \in E_\tau$ where $\wp(u_j) = \lambda_j$ ($\lambda_j^s = -(1-q)/q$), each of ramification index $|m|$ (reduced to $|m|/\gcd(2, |m|)$ if $\lambda_j \in \{e_1, e_2, e_3\}$).*

*In particular, for $s \in \mathbb{Z} \setminus \{0\}$ ($n = 1$) and generic $q \in (0, 1)$, $C_{s,q;\tau} \to E_\tau$ is a cyclic $|s|$-fold cover branched at $2|s|$ simple points, with Riemann–Hurwitz genus*
$$g(C_{s,q;\,\tau}) = 1 + |s|(|s| - 1) \qquad \bigl(g = 1 \text{ at } |s|=1;\; g = 3 \text{ at } |s|=2;\; g = 7 \text{ at } |s|=3\bigr).$$
*For $s \in \mathbb{R} \setminus \mathbb{Q}$, $\omega_{s,q;\tau}$ has infinite-order monodromy around $u = 0$, $\wp^{-1}(0)$, and the branch locus $(1-q) + q\wp^s = 0$.*

*Proof.* For $n = 1$ and generic $q$ (so none of the $|s|$ roots $\lambda_j$ lies in $\{e_1, e_2, e_3\}$), each $\lambda_j$ has $2$ distinct preimages on $E_\tau$, giving $2|s|$ branch points of full ramification index $|s|$. Riemann–Hurwitz gives $2g - 2 = |s|(2\cdot 1 - 2) + 2|s|(|s| - 1) = 2|s|(|s| - 1)$, hence $g = 1 + |s|(|s|-1)$. The general rational case follows from local Puiseux exponents of $w = \wp^{1/n}$ and $((1-q) + qw^m)^{n/m}$. $\blacksquare$

---

## 3. Cuspidal and Nodal Degenerations onto the Rational Surface

**Theorem 3.1 (Cuspidal degeneration onto Paper 4's ambient incomplete-beta moduli space; `[PROVED]`, `[NUMERICAL]` to 18 digits).**
*As $\min_{\lambda \in \Lambda \setminus \{0\}} |\lambda| \to \infty$ (the cuspidal limit $g_2, g_3 \to 0$, where $\wp(u;\Lambda) \to u^{-2}$ uniformly on compacta of $\mathbb{C} \setminus \{0\}$):*
1. *The elliptic $(s, u, q)$ differential converges to*
   $$\Phi'_{s,q;\,\tau}(u)\,du \longrightarrow \Phi'_{s,q;\,\mathrm{cusp}}(u)\,du := \begin{cases} \bigl((1-q) + q u^{-2s}\bigr)^{1/s}\,du, & s \neq 0, \\ u^{-2q}\,du, & s = 0. \end{cases} \tag{3.1}$$
   *In Paper 4's three-parameter ambient incomplete-beta family $\Phi'_{\tilde s, \beta, q}(x) = ((1-q) + q x^{-\tilde s})^{1/\tilde s - \beta}$ (`paper4/sections/surface.tex`, Theorem `thm:ambient-beta`), (3.1) lands NOT on the $\beta = 0$ cusp edge, but on the **hyperbola $\tilde s \beta = -1$** with $(\tilde s, \beta) = (2s, -\frac{1}{2s})$ (because at $q = 1$, $\wp(u) \to u^{-2}$ is the parallel-sum differential rather than $u^{-1}$).*
   - *At $s = 1$: $\Phi_{1,q;\mathrm{cusp}}(u) = (1-q)u - q/u$ (cuspidal $\mathbb{G}_a \times \mathbb{G}_a$).*
   - *At $s = 0$: $\Phi'_{0,q;\mathrm{cusp}}(u) = u^{-2q} = \Phi'^{\mathrm{rat}}_{0, 2q}(u)$ (rational Box–Cox at **doubled rank $2q$**, directly explaining the $q = \frac{1}{2}$ phase transition of Theorem 2.2).*
   - *At $s = -1$: $\Phi'_{-1,q;\mathrm{cusp}}(u) = \frac{1}{(1-q) + q u^2}$, integrating to*
     $$\Phi_{-1,q;\,\mathrm{cusp}}(u) = \frac{1}{\sqrt{q(1-q)}}\arctan\!\left(\sqrt{\frac{q}{1-q}}\,u\right),$$
     *which is precisely the **elliptic ($\Delta_V < 0$, $\mathrm{SO}(2)$) $\mathfrak{sl}_2(\mathbb{R})$ branch** of Paper 4 (`paper4/sections/lie.tex` §1.2, tangent addition $F_{0,-1}$).*
2. *By contrast, the **half-exponent variant** $\Psi'_{s,q;\tau}(u) = ((1-q) + q\wp(u)^{s/2})^{1/s}$ converges identically to Paper 4's $\beta = 0$ rational $(s, q)$ generator surface:*
   $$\Psi'_{s,q;\,\tau}(u)\,du \longrightarrow \bigl((1-q) + q u^{-s}\bigr)^{1/s}\,du = \Phi'^{\mathrm{rat}}_{s,q}(u)\,du \qquad (\forall (s, q) \in \mathbb{R} \times [0, 1]),$$
   *at the price of living on the genus-$2$ bielliptic cover $C_{0,1/2}$ rather than $E_\tau$ (Theorem 1.3).*

*Proof.* Immediate from $\wp(u;\Lambda) = u^{-2} + O(\sum' |\lambda|^{-4} u^2) \to u^{-2}$ and comparing exponents in $((1-q) + q u^{-2s})^{1/s} = ((1-q) + q u^{-\tilde s})^{1/\tilde s - \beta}$ ($\tilde s = 2s$, $1/\tilde s - \beta = 2/\tilde s \iff \beta = -1/\tilde s$). $\blacksquare$

**Theorem 3.2 (Trigonometric & hyperbolic nodal limits and exact recovery of Paper 4's split-nodal law; `[PROVED]`, `[NUMERICAL]` to 32 digits).**
1. **Trigonometric nodal limit ($\omega_3 = i\omega_3' \to i\infty$ at fixed $\omega_1 > 0$):** *$\wp(u;\tau) \to a(\csc^2\theta - \frac{1}{3})$ with $a := \frac{\pi^2}{4\omega_1^2}$ and $\theta := \frac{\pi u}{2\omega_1} \in (0, \pi)$. Both $e_2, e_3 \to -\frac{a}{3}$, so the split-torus Phase B interval $(q_2, q_3)$ collapses to the single point $q_* = \frac{a/3}{1 + a/3}$, and for all $q \in (0, 1)$,*
   $$\Phi'_{-1,q;\,\mathrm{trig}}(u) = \frac{a(\csc^2\theta - \frac{1}{3})}{(1-q)a(\csc^2\theta - \frac{1}{3}) + q} = \frac{1}{1-q}\left(1 - \frac{c_q\sin^2\theta}{a\cos^2\theta + (c_q + \frac{2}{3}a)\sin^2\theta}\right)$$
   *integrates smoothly in elementary $\arctan(\sqrt{\cdot}\tan\theta)$ form (reducing to $\frac{\theta}{2a} - \frac{\sin 2\theta}{4a}$ at $q = q_*$).*
2. **Hyperbolic nodal limit ($\omega_1 \to +\infty$ at fixed $\omega_3 = i\omega_3'$):** *$\wp(u;\tau) \to b(\operatorname{csch}^2 y + \frac{1}{3})$ with $b := \frac{\pi^2}{4\omega_3'^2}$ and $y := \frac{\pi u}{2\omega_3'} \in (0, \infty)$, where $e_1, e_2 \to +\frac{b}{3} > 0$ and $e_3 \to -\frac{2b}{3} < 0$. Setting $t := \tanh y \in (0, 1)$,*
   $$\Phi'_{-1,q;\,\mathrm{hyp}}(u)\,du = \frac{2\omega_3'}{\pi(1-q)}\left[dy - \frac{c_q\,t^2\,dt}{(1-t^2)\bigl(b + (c_q - \frac{2}{3}b)t^2\bigr)}\right],$$
   *preserving the exact $2$-torsion phase transition at $c_q = \frac{2b}{3} = -e_3^{\mathrm{hyp}}$: compact $\mathrm{SO}(2)$ ($\arctan$) for $c_q > \frac{2b}{3}$ vs. split $\mathbb{G}_m$ ($\operatorname{arctanh}/\ln$) for $c_q < \frac{2b}{3}$.*
3. **Exact recovery of Paper 4's nodal law (`paper4/sections/elliptic.tex`, eq. (404)):** *At the hyperbolic $2$-torsion wall $c_q = \frac{2b}{3} = \frac{\pi^2}{6\omega_3'^2}$ ($q = q_3^{\mathrm{hyp}} := \frac{2b/3}{1 + 2b/3}$), the $s = -1$ integral evaluates in the nodal multiplicative coordinate $z := e^{-2y} = e^{-\pi u/\omega_3'} \in (0, 1)$ to*
   $$\Phi_{-1,q_3^{\mathrm{hyp}};\,\mathrm{hyp}}(u) = \frac{2\omega_3'}{\pi(1 - q_3^{\mathrm{hyp}})}\left[-\frac{1}{6}\ln z + \frac{2}{3} - \frac{4}{3}\frac{z}{1 + z}\right], \tag{3.2}$$
   *which is identically of Paper 4's nodal form $C_1 \ln z + \frac{C_2 z}{1 - \varepsilon z} + C_0$ (with $\varepsilon = -1$), yielding Construction A ($\ln x + \alpha x$) upon rescaling $z \mapsto \varepsilon z$ as $\varepsilon \to 0$.*

*Proof.* The standard Fourier expansions of $\wp$ yield the trigonometric and hyperbolic limits ($\csc^2 z = z^{-2} + \frac{1}{3} + O(z^2)$, $\operatorname{csch}^2 z = z^{-2} - \frac{1}{3} + O(z^2)$). For (2), substituting $t = \tanh y$ ($dt = (1-t^2)dy$, $\sinh^2 y = t^2/(1-t^2)$) gives $\frac{dy}{b\operatorname{csch}^2 y + c_q + b/3} = \frac{t^2 dt}{(1-t^2)(b + (c_q - 2b/3)t^2)}$. At $c_q = 2b/3$, $\int_0^y \frac{2b/3}{b\operatorname{csch}^2\xi + b}\,d\xi = \frac{2}{3}\int_0^{\tanh y}\left(\frac{1}{1-t^2} - 1\right)dt = \frac{2}{3}(y - \tanh y)$. Substituting $y = -\frac{1}{2}\ln z$ and $\tanh y = \frac{1 - z}{1 + z} = 1 - \frac{2z}{1 + z}$ gives $y - \frac{2}{3}(y - \tanh y) = \frac{1}{3}y + \frac{2}{3}\tanh y = -\frac{1}{6}\ln z + \frac{2}{3} - \frac{4}{3}\frac{z}{1+z}$, proving (3.2). $\blacksquare$

---

## 4. Complete Bernstein / Stieltjes Picard-Mixture Representation & Induced Arithmetic

### 4.1 Complete Bernstein / Stieltjes Representation on $|s| \le 1$

**Theorem 4.1 (Elliptic Stieltjes / Picard positive mixture representation; `[PROVED]`, `[NUMERICAL]` to 22–41 digits).**
*Let $q \in (0, 1)$ and $F_{s,q}(w) := ((1-q) + qw^s)^{1/s}$ ($s \neq 0$), $F_{0,q}(w) := w^q$ for $w > 0$.*
1. **Sharp operator-monotone / CBF characterization:** *$F_{s,q}$ is a **Complete Bernstein Function** (equivalently, extends holomorphically to $\mathbb{C} \setminus (-\infty, 0]$ and preserves the upper half-plane $\mathbb{H}_+ = \{\operatorname{Im} w > 0\}$) **if and only if $|s| \le 1$**.*
   - *For $|s| > 1$, $F_{s,q}$ develops an explicit branch point strictly inside $\mathbb{H}_+$ at $w_* = \left(\frac{1-q}{q}\right)^{1/s} e^{i\pi/s}$ (for $s > 1$) or a branch-point pole at $w_* = \left(\frac{q}{1-q}\right)^{-1/s} e^{-i\pi/s}$ (for $s < -1$), so NO positive Stieltjes/Picard mixture representation exists.*
2. **Exact spectral density on $(-1, 1)$:** *For every $s \in [-1, 1]$ and every $w > 0$,*
   $$F_{s,q}(w) = a_{s,q} + b_{s,q}\,w + \int_0^\infty \frac{w}{w + \lambda}\,\rho_{s,q}(\lambda)\,d\lambda, \tag{4.1}$$
   *where the boundary atoms $(a_{s,q}, b_{s,q})$ and strictly positive spectral density $\rho_{s,q}(\lambda) > 0$ are given explicitly by:*
   - *$s = 1$: $a_{1,q} = 1 - q$, $b_{1,q} = q$, $\rho_{1,q} \equiv 0$.*
   - *$s \in (0, 1)$: $a_{s,q} = (1-q)^{1/s} > 0$, $b_{s,q} = q^{1/s} > 0$, and*
     $$\rho_{s,q}(\lambda) = \frac{1}{\pi\lambda}\,R_{s,q}(\lambda)^{1/s}\,\sin\!\left(\frac{\theta_{s,q}(\lambda)}{s}\right), \tag{4.2}$$
     *where $R_{s,q}(\lambda) := \sqrt{(1-q)^2 + 2q(1-q)\lambda^s\cos(\pi s) + q^2\lambda^{2s}}$ and $\theta_{s,q}(\lambda) := \operatorname{atan2}\!\bigl(q\lambda^s\sin(\pi s),\, (1-q) + q\lambda^s\cos(\pi s)\bigr) \in (0, \pi s)$. (At $s = \frac{1}{2}$, this simplifies to $\rho_{1/2,q}(\lambda) = \frac{2q(1-q)}{\pi\sqrt{\lambda}}$.)*
   - *$s = 0$: $a_{0,q} = b_{0,q} = 0$, and $\rho_{0,q}(\lambda) = \frac{\sin(\pi q)}{\pi}\,\lambda^{q-1}$.*
   - *$s \in (-1, 0)$ ($r := -s \in (0, 1)$): $a_{s,q} = b_{s,q} = 0$, and*
     $$\rho_{-r,q}(\lambda) = \frac{1}{\pi}\,\widetilde{R}_{r,q}(\lambda)^{-1/r}\,\sin\!\left(\frac{\phi_{r,q}(\lambda)}{r}\right), \tag{4.3}$$
     *where $\widetilde{R}_{r,q}(\lambda) := \sqrt{q^2 + 2q(1-q)\lambda^r\cos(\pi r) + (1-q)^2\lambda^{2r}}$ and $\phi_{r,q}(\lambda) := \operatorname{atan2}\!\bigl((1-q)\lambda^r\sin(\pi r),\, q + (1-q)\lambda^r\cos(\pi r)\bigr) \in (0, \pi r)$. (At $s = -\frac{1}{2}$, $\rho_{-1/2,q}(\lambda) = \frac{2q(1-q)\sqrt{\lambda}}{\pi(q^2 + (1-q)^2\lambda)^2}$.)*
   - *$s = -1$: $a_{-1,q} = b_{-1,q} = 0$, and $\rho_{-1,q}(\lambda)\,d\lambda = \frac{1}{1-q}\,\delta_{c_q}(d\lambda)$.*
3. **Canonical abelian-integral mixture theorem:** *On any real lattice with $e_1 > 0$, for every $s \in [-1, 1]$, $q \in (0, 1)$, and $u \in (0, 2\omega_1)$,*
   $$\Phi'_{s,q;\,\tau}(u) = a_{s,q} + b_{s,q}\,\wp(u;\tau) + \int_0^\infty \frac{\wp(u;\tau)}{\wp(u;\tau) + \lambda}\,\rho_{s,q}(\lambda)\,d\lambda = \mathbb{E}_{B \sim \nu_{s,q}}\!\bigl[\Phi'_{-1,B;\,\tau}(u)\bigr], \tag{4.4}$$
   *and integrating from $\omega_1$ to $u$ via Fubini–Tonelli yields the exact **positive continuous mixture of 1st-, 2nd-, and 3rd-kind Picard abelian integrals**:*
   $$\Phi_{s,q;\,\tau}(u) - \Phi_{s,q;\,\tau}(\omega_1) = a_{s,q}(u - \omega_1) - b_{s,q}\bigl(\zeta(u;\tau) - \eta_1\bigr) + \int_0^\infty \Psi_{\tau,\lambda}(u)\,\rho_{s,q}(\lambda)\,d\lambda, \tag{4.5}$$
   *where $\Psi_{\tau,\lambda}(u) := \int_{\omega_1}^u \frac{\wp(t;\tau)}{\wp(t;\tau) + \lambda}\,dt = (1-B)\bigl(\Phi_{-1,B;\tau}(u) - \Phi_{-1,B;\tau}(\omega_1)\bigr)$ ($B = \frac{\lambda}{1+\lambda}$) is the canonical 3rd-kind Picard integral of $J_{\tau, p(\lambda)}$ ($\wp(p(\lambda)) = -\lambda$), and $\nu_{s,q}$ is the exact probability measure of Paper 4 Theorem `thm:mixture-rep` ($\lambda = B/(1-B)$).*

*Proof.*
(1) For $w = \rho e^{i\theta} \in \mathbb{H}_+$ ($\theta \in (0, \pi)$):
- If $s = 0$, $\arg(w^q) = q\theta \in (0, \pi)$.
- If $s \in (0, 1)$, $\arg(w^s) = s\theta \in (0, s\pi) \subset (0, \pi)$, so the positive convex combination $(1-q) + qw^s$ has argument $\psi \in (0, s\theta)$; hence $\arg F_{s,q}(w) = \psi/s \in (0, \theta) \subset (0, \pi)$.
- If $s = -r \in (-1, 0)$, $F_{-r,q}(w) = w((1-q)w^r + q)^{-1/r}$, where $\phi := \arg((1-q)w^r + q) \in (0, r\theta)$, hence $\arg F_{-r,q}(w) = \theta - \phi/r \in (0, \theta) \subset (0, \pi)$.
- The endpoints $s = \pm 1$ are immediate ($F_{1,q}(w) = (1-q) + qw$, $F_{-1,q}(w) = \frac{w}{(1-q)w + q}$).
Conversely, if $s > 1$, then at $w_* = (\frac{1-q}{q})^{1/s} e^{i\pi/s} \in \mathbb{H}_+$ we have $(1-q) + q w_*^s = 0$, creating a branch point in $\mathbb{H}_+$; similarly for $s = -r < -1$ at $w_* = (\frac{q}{1-q})^{1/r} e^{i\pi/r} \in \mathbb{H}_+$, $(1-q)w_*^r + q = 0$ creates a branch-point pole in $\mathbb{H}_+$. Since every CBF is holomorphic and non-vanishing on $\mathbb{H}_+$, no CBF/Stieltjes representation exists for $|s| > 1$.

(2) By the Stieltjes representation theorem for Complete Bernstein Functions, $F_{s,q}(w) = a_{s,q} + b_{s,q}w + \int_{(0,\infty)} \frac{w}{w+\lambda}\,d\mu_{s,q}(\lambda)$ with $a_{s,q} = \lim_{w\to 0^+} F_{s,q}(w)$, $b_{s,q} = \lim_{w\to\infty} F_{s,q}(w)/w$, and Stieltjes–Perron inversion $\rho_{s,q}(\lambda) = \frac{1}{\pi\lambda}\lim_{\varepsilon\to 0^+} \operatorname{Im} F_{s,q}(-\lambda + i\varepsilon)$. Evaluating the boundary value at $w = \lambda e^{i\pi}$ immediately yields (4.2) for $s \in (0, 1)$, $\frac{\sin(\pi q)}{\pi}\lambda^{q-1}$ for $s = 0$, and (4.3) for $s = -r \in (-1, 0)$ (using $\sin(\pi - \phi/r) = +\sin(\phi/r) > 0$).

(3) Substitute $w = \wp(u;\tau) > 0$ into (4.1) to obtain (4.4) (matching Paper 4 Theorem `thm:mixture-rep` via $B = \frac{\lambda}{1+\lambda}$ and (0.3)). Since every integrand in (4.4) is strictly positive on $[u, \omega_1]$ (or $[\omega_1, u]$), Tonelli's theorem permits exchanging $\int_{\omega_1}^u$ and $\int_0^\infty$, yielding (4.5). $\blacksquare$

*Remark 4.2 (Spectral mechanism of the $s = 0, q = \frac{1}{2}$ phase transition).* In (4.5) at $s = 0$, there are no 1st- or 2nd-kind atoms ($a_{0,q} = b_{0,q} = 0$), yet as $\lambda \to \infty$, $\int_0^{\omega_1} \frac{\wp(t)}{\wp(t)+\lambda}\,dt \sim \int_0^{\omega_1}\frac{dt}{1 + \lambda t^2} \sim \frac{\pi}{2}\lambda^{-1/2}$. Multiplying by $\rho_{0,q}(\lambda) \propto \lambda^{q-1}$ gives integrand $\propto \lambda^{q - 3/2}$, which is integrable at $\lambda = \infty$ **if and only if $q - \frac{3}{2} < -1 \iff q < \frac{1}{2}$**, giving a second, purely spectral proof of the sharp $q = \frac{1}{2}$ transition of Theorem 2.2!

---

### 4.2 Induced Elliptic Deformed Arithmetic & Obstructions to Elliptic $2[r]2 = 4$

For $(s, q)$ on $I = (0, 2\omega_1)$ ($e_1 > 0$), define the transported operations
$$a \oplus_{s,q;\,\tau} b := \Phi_{s,q;\,\tau}^{-1}\bigl(\Phi_{s,q;\,\tau}(a) + \Phi_{s,q;\,\tau}(b)\bigr), \qquad a \odot_{s,q;\,\tau} t := \Phi_{s,q;\,\tau}^{-1}\bigl(t\,\Phi_{s,q;\,\tau}(a)\bigr)$$
(globally defined on $I$ in the $\mathbb{R}$-group phase $L = \infty$, and globally defined on the circle $E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z}$ in the compact $\mathbb{S}^1$-group phase $L < \infty$).

**Proposition 4.3 (Strict subadditivity in the compact phase, gauge tautology, and chamber disjointness; `[PROVED]` + `[NULL]`).**
1. **Single-point $a \oplus a = 2a$ is pure gauge (`[NULL]`):** *For any single point $a \in (0, \omega_1)$ and any $(s, q, \tau)$, setting the additive gauge constant $C(s, q, \tau) := \Phi_{s,q;\tau}(2a) - 2\Phi_{s,q;\tau}(a)$ enforces $a \oplus_{\widetilde\Phi} a = a \odot_{\widetilde\Phi} 2 = 2a$ tautologically (identical to Paper 4 `prop:aff-gauge`).*
2. **Strict subadditivity in the compact phase (`[PROVED]`):** *On any lattice with $e_1 > 0$ and any $(s, q)$ in the compact phase ($s < 0$, or $s = 0$ with $q \in (0, \frac{1}{2})$), let $\tilde\Phi_{s,q;\tau}(u) := \int_0^u \Phi'_{s,q;\tau}(t)\,dt$ be the zero-at-origin normalized generator ($\tilde\Phi(0^+) = 0$, $\tilde\Phi(\omega_1) = L$). Then:*
   - *$\tilde\Phi_{s,q;\tau}$ is strictly concave on $(0, \omega_1)$, hence strictly subadditive: $\tilde\Phi_{s,q;\tau}(a + b) < \tilde\Phi_{s,q;\tau}(a) + \tilde\Phi_{s,q;\tau}(b)$ for all $a, b > 0$ with $a + b \le \omega_1$.*
   - *Even for $a \in (\frac{1}{2}\omega_1, \omega_1)$ (where $2a > \omega_1$), the duplication defect $g(a) := \tilde\Phi_{s,q;\tau}(2a) - 2\tilde\Phi_{s,q;\tau}(a)$ decreases strictly on $(0, \frac{2}{3}\omega_1]$ and increases strictly on $[\frac{2}{3}\omega_1, \omega_1)$, with $g(0^+) = g(\omega_1^-) = 0$. Consequently,*
     $$\tilde\Phi_{s,q;\,\tau}(2a) < 2\,\tilde\Phi_{s,q;\,\tau}(a) \qquad (\forall a \in (0, \omega_1)),$$
     *so the diagonal degeneracy locus $\{a \in (0, \omega_1) : a \oplus_{s,q;\tau} a = 2a\}$ is **EMPTY** across the entire compact phase.*
   - *On the circle $E_\tau(\mathbb{R})^\circ = \mathbb{R}/2\omega_1\mathbb{Z}$, inversion $a \mapsto 2\omega_1 - a$ and the $2$-torsion relation $\omega_1 \oplus_{s,q;\tau} \omega_1 = 0$ are preserved identically for all $(s, q, \tau)$.*
3. **Disjointness of the positivity chamber and Paper 4's elliptic $2[r]2 = 4$ chamber (`[PROVED]`):** *On ANY smooth real elliptic curve $E_\tau$ (rectangular or rhombic), if $a \in (0, \omega_1)$ is a diagonal degeneracy point of Paper 4 (`cor:ell-twotwo`: $\wp''(a) = 0 \iff \zeta(2a) = 2\zeta(a)$) with $\wp(a) \ge 0$, then by the Weierstrass duplication formula,*
   $$\wp(2a) = \frac{1}{4}\left(\frac{\wp''(a)}{\wp'(a)}\right)^2 - 2\wp(a) = -2\wp(a) \le 0.$$
   *Consequently, no smooth real curve possesses a diagonal $2[r]2 = 4$ point $(a, 2a)$ inside the positivity region $\wp > 0$; in particular, the positivity chamber $\{e_1 > 0\}$ and the elliptic degeneracy chamber $\{\Delta < 0, g_2 \ge 0, g_3 < 0\}$ of Paper 4 Theorem `thm:ell-loci` are **disjoint**.*

*Proof.*
(1) Immediate from $\widetilde\Phi(2a) = 2\widetilde\Phi(a)$ and $a \oplus_{\widetilde\Phi} a = \widetilde\Phi^{-1}(2\widetilde\Phi(a)) = a \odot_{\widetilde\Phi} 2$.
(2) On $(0, \omega_1)$, $\wp$ is strictly decreasing and $F'_{s,q}(w) = q w^{s-1}((1-q)+qw^s)^{1/s - 1} > 0$ (or $qw^{q-1} > 0$ at $s=0$), so $\Phi'_{s,q;\tau}$ is strictly decreasing on $(0, \omega_1]$ and symmetric about $\omega_1$. Thus $g'(a) = 2(\Phi'(2a) - \Phi'(a))$: for $a \in (0, \frac{1}{2}\omega_1]$, $a < 2a \le \omega_1 \implies g'(a) < 0$; for $a \in (\frac{1}{2}\omega_1, \omega_1)$, $\Phi'(2a) = \Phi'(2\omega_1 - 2a)$, and $2\omega_1 - 2a > a \iff a < \frac{2}{3}\omega_1$, so $g'(a) < 0$ on $(0, \frac{2}{3}\omega_1)$ and $g'(a) > 0$ on $(\frac{2}{3}\omega_1, \omega_1)$. Since $g(0^+) = 0$ and $g(\omega_1^-) = 2L - 2L = 0$, $g(a) < 0$ on all of $(0, \omega_1)$. Evenness of $\Phi'$ about $\omega_1$ gives $\tilde\Phi(2\omega_1 - a) = 2L - \tilde\Phi(a)$, preserving inversion and $2$-torsion on $\mathbb{R}/2\omega_1\mathbb{Z}$.
(3) Immediate from the Weierstrass duplication identity and Theorem 2.1 (since $e_1 > 0$ on rhombic lattices requires $g_3 > 0$, whereas $\mathcal{L}_1^{\mathrm{ell}} \neq \emptyset$ requires $\Delta < 0, g_3 < 0$). $\blacksquare$

---

## 5. Global Pairwise Lie Classification Across the Elliptic $(s, u, q)$ Surface

On Paper 4's rational $(s, q)$ surface (`paper4/sections/lie.tex`, Theorem `thm:lie-surface-global`), three finite-dimensional $\mathfrak{aff}(1)$ families survive inside $\mathbb{R} \times [0, 1]$: the endpoint pair $\{V_0, V_1\}$, the entire $s = -1$ slice, and $\{V_{0,q}, V_1\}$ on $s = 0$. On the elliptic $(s, u, q)$ surface, **every single one of them breaks to infinite dimension** — yet on the **extended** elliptic Box–Cox slice $s = 0$, $q \in \mathbb{R}$, **six exact CM $\mathfrak{sl}_2(\mathbb{R})$ islands** emerge exclusively at $j = 1728$ and $j = 0$!

### 5.1 Lie-Infiniteness of the $s = -1$ Picard Slice

**Proposition 5.1 (Exact Lie structure and infiniteness of the $s = -1$ slice; `[PROVED]`, `[NULL]` for finite closure).**
*On the $s = -1$ slice, $V_{-1,q;\tau}^{\mathrm{ell}} = \bigl((1-q) + q\wp(u;\tau)^{-1}\bigr)\partial_u = (1-q)V_0^{\mathrm{ell}} + q V_1^{\mathrm{ell}}$ is affine-linear in $q$. Consequently:*
1. *For every pair $q \neq q' \in [0, 1]$,*
   $$\bigl[V_{-1,q;\,\tau}^{\mathrm{ell}},\, V_{-1,q';\,\tau}^{\mathrm{ell}}\bigr] = -(q' - q)\,\frac{\wp'(u;\tau)}{\wp(u;\tau)^2}\,\partial_u, \tag{5.1}$$
   *and all distinct pairs on the $s = -1$ slice generate the **exact same Lie algebra***
   $$\mathfrak{g}_{-1;\,\tau} := \operatorname{Lie}\bigl(V_{-1,q;\,\tau}^{\mathrm{ell}},\, V_{-1,q';\,\tau}^{\mathrm{ell}}\bigr) = \operatorname{Lie}\!\left(\partial_u,\; \frac{1}{\wp(u;\tau)}\,\partial_u\right).$$
2. *For every smooth elliptic curve $E_\tau$ ($\Delta \neq 0$), $\dim \mathfrak{g}_{-1;\tau} = \infty$. Specifically, at any zero $p_0 \in \mathbb{C}/\Lambda$ of $\wp$ (exact order $m \in \{1, 2\}$, where $m = 1$ if $g_3 \neq 0$ and $m = 2$ if $g_3 = 0$), the iterated brackets*
   $$(\operatorname{ad} V_0^{\mathrm{ell}})^k(V_1^{\mathrm{ell}}) = \frac{d^k}{du^k}\!\left(\frac{1}{\wp(u;\tau)}\right)\partial_u \qquad (k = 0, 1, 2, \dots)$$
   *have poles at $p_0$ of strictly increasing exact orders $m + k$ (and $1/\wp$ is not entire, violating Paper 4 Theorem `thm:schwarzian-criterion` / Remark `rem:entire-obstruction`). Moreover, $\mathfrak{g}_{-1;\tau}$ is a subalgebra of the elliptic rational (Krichever–Novikov) algebra $\mathcal{E}_0(\tau) := \{h(u)\partial_u \text{ elliptic with poles}\subseteq \wp^{-1}(0)\}$.*

*Proof.* Since $V_{-1,q}^{\mathrm{ell}} = (1-q)\partial_u + q\wp^{-1}\partial_u$, linearity gives (5.1) and $\operatorname{span}\{V_{-1,q}^{\mathrm{ell}}, V_{-1,q'}^{\mathrm{ell}}\} = \operatorname{span}\{\partial_u, \wp^{-1}\partial_u\}$. Because $\wp : \mathbb{C}/\Lambda \to \mathbb{P}^1(\mathbb{C})$ is surjective, $\wp^{-1}(0) \neq \emptyset$, so $1/\wp$ has a pole of exact order $m \in \{1, 2\}$ at $p_0 \in \wp^{-1}(0)$, whence $\frac{d^k}{du^k}(1/\wp)$ has a pole of exact order $m + k$ at $p_0$. Distinct pole orders guarantee linear independence of $\{(\operatorname{ad} V_0^{\mathrm{ell}})^k(V_1^{\mathrm{ell}})\}_{k \ge 0}$. $\blacksquare$

### 5.2 The Master Schwarzian Identity and Complete Global Pairwise Classification

For any two fields $V_1 = F_1(\wp(u))^{-1}\partial_u$ and $V_2 = F_2(\wp(u))^{-1}\partial_u$ on an open interval $J_0 \subseteq I_0$, pass to the rectified chart $v = \Phi_1(u)$ where $V_1 = \partial_v$, $V_2 = h(v)\partial_v$, and $h(v) = H(\wp(u))$ with $H(w) := F_1(w)/F_2(w)$. By Paper 4 Theorem `thm:schwarzian-criterion`, $\dim \operatorname{Lie}(V_1, V_2) < \infty$ **if and only if** $h'''(v) + 2\mathcal{B}h'(v) = 0$ for some $\mathcal{B} \in \mathbb{R}$, equivalently the first integral $(h')^2 - 2h h'' = 2\mathcal{A} + 2\mathcal{B}h^2$ holds for some $\mathcal{A}, \mathcal{B} \in \mathbb{R}$.

**Lemma 5.2 (Master Elliptic Schwarzian Identity; `[PROVED]`).**
*Let $A(w) := H'(w)/F_1(w)$ and $f(w) := 4w^3 - g_2 w - g_3$. Then $\dim \operatorname{Lie}(V_1, V_2) < \infty$ if and only if there exist constants $\mathcal{A}, \mathcal{B} \in \mathbb{R}$ such that for all $w \in \wp(J_0)$ (and hence by analytic continuation on $(0, \infty)$):*
$$A(w)^2 f(w) - \frac{2H(w)}{F_1(w)}\left[A'(w) f(w) + \frac{1}{2}A(w) f'(w)\right] = 2\mathcal{A} + 2\mathcal{B}\,H(w)^2. \tag{5.2}$$

*Proof.* By the chain rule, $h'(v) = \frac{1}{F_1(w)}\frac{d}{du}H(\wp(u)) = A(w)\wp'(u)$, so $(h')^2 = A(w)^2 f(w)$ and $h''(v) = \frac{1}{F_1(w)}\frac{d}{du}(A(\wp(u))\wp'(u)) = \frac{1}{F_1(w)}\bigl(A'(w)\wp'^2 + A(w)\wp''\bigr) = \frac{1}{F_1(w)}(A'(w)f(w) + \frac{1}{2}A(w)f'(w))$, since $\wp'' = \frac{1}{2}f'(\wp)$. Substituting into $(h')^2 - 2hh'' = 2\mathcal{A} + 2\mathcal{B}h^2$ yields (5.2). $\blacksquare$

**Theorem 5.3 (Global pairwise Lie classification on the elliptic $(s, u, q)$ surface & the 6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $E_\tau$ be ANY smooth real elliptic curve ($\Delta \neq 0$, rectangular or rhombic).*

1. **Complete Lie-infiniteness on the rank strip $\mathbb{R} \times [0, 1]$:** *For EVERY distinct pair of translation vector fields $V \neq V'$ in $\{V_{s,q;\tau}^{\mathrm{ell}} : s \in \mathbb{R},\; q \in [0, 1]\}$ (on any nonempty open subinterval of $I_0 = \{u \in I : \wp(u) > 0\}$),*
   $$\dim \operatorname{Lie}\bigl(V,\, V'\bigr) = \infty.$$
   *In stark contrast to Paper 4's rational $(s, q)$ surface, the smooth elliptic $(s, u, q)$ surface admits **ZERO** finite-dimensional pairwise Lie closures anywhere in $\mathbb{R} \times [0, 1]$.*

2. **Exact classification on the extended elliptic Box–Cox slice ($s = 0$, $q, q' \in \mathbb{R}$, $q \neq q'$):**
   *Let $V_{0,q}^{\mathrm{ell}} = \wp(u)^{-q}\partial_u$ and $V_{0,q'}^{\mathrm{ell}} = \wp(u)^{-q'}\partial_u$. Then $\dim \operatorname{Lie}(V_{0,q}^{\mathrm{ell}}, V_{0,q'}^{\mathrm{ell}}) < \infty$ if and only if $E_\tau$ is a CM curve with $j(E_\tau) \in \{0, 1728\}$ and $\{q, q'\}$ is one of the following **six exact $\mathfrak{sl}_2(\mathbb{R})$ pairs**:*
   - *Generic $j(E_\tau) \notin \{0, 1728\}$ ($g_2 g_3 \neq 0$): **ZERO** finite-dimensional pairs.*
   - ***Lemniscatic / rotated square*** ($j = 1728$, $g_3 = 0$, $g_2 \neq 0$): **EXACTLY THREE** $\mathfrak{sl}_2(\mathbb{R})$ pairs:
     - $\{q, q'\} = \{-\frac{1}{2}, \frac{1}{2}\}$: $X = \wp^{1/2}\partial_u$, $Y = \wp^{-1/2}\partial_u$, $Z = -\frac{\wp'}{\wp}\partial_u$; $[X,Y]=Z$, $[X,Z]=-g_2 Y$, $[Y,Z]=-4X$.
     - $\{q, q'\} = \{-\frac{3}{2}, \frac{1}{2}\}$: $X = \wp^{3/2}\partial_u$, $Y = \wp^{-1/2}\partial_u$, $Z = -2\wp'\partial_u$; $[X,Y]=Z$, $[X,Z]=-2g_2 X$, $[Y,Z]=2g_2 Y - 16X$.
     - $\{q, q'\} = \{-\frac{1}{2}, \frac{3}{2}\}$: $X = \wp^{1/2}\partial_u$, $Y = \wp^{-3/2}\partial_u$, $Z = -\frac{2\wp'}{\wp^2}\partial_u$; $[X,Y]=Z$, $[X,Z]=8X - 4g_2 Y$, $[Y,Z]=-8Y$.
   - ***Eisenstein*** ($j = 0$, $g_2 = 0$, $g_3 \neq 0$): **EXACTLY THREE** $\mathfrak{sl}_2(\mathbb{R})$ pairs:
     - $\{q, q'\} = \{-1, \frac{1}{2}\}$: $X = \wp\partial_u$, $Y = \wp^{-1/2}\partial_u$, $Z = -\frac{3\wp'}{2\sqrt{\wp}}\partial_u$; $[X,Y]=Z$, $[X,Z]=-\frac{9}{4}g_3 Y$, $[Y,Z]=-9X$.
     - $\{q, q'\} = \{-\frac{5}{2}, \frac{1}{2}\}$: $X = \wp^{5/2}\partial_u$, $Y = \wp^{-1/2}\partial_u$, $Z = -3\wp\wp'\partial_u$; $[X,Y]=Z$, $[X,Z]=-\frac{9}{2}g_3 X$, $[Y,Z]=\frac{9}{2}g_3 Y - 36X$.
     - $\{q, q'\} = \{-1, 2\}$: $X = \wp\partial_u$, $Y = \wp^{-2}\partial_u$, $Z = -\frac{3\wp'}{\wp^2}\partial_u$; $[X,Y]=Z$, $[X,Z]=18X - 9g_3 Y$, $[Y,Z]=-18Y$.

*Proof.*
First note that $F_{s,q}(\wp(u)) \equiv C F_{s',q'}(\wp(u))$ on a nonempty open subinterval of $I_0$ implies $F_{s,q}(w) \equiv C F_{s',q'}(w)$ on $(0, \infty)$ by analytic continuation, forcing $(s, q) = (s', q')$ (or both $q=q'=0$ or both $q=q'=1$) by `paper4/sections/lie.tex` Step 4. Assume for contradiction that $\dim \operatorname{Lie}(V_1, V_2) < \infty$, so $h(v)$ solves $h'''(v) + 2\mathcal{B}h'(v) = 0$ (hence extends to an **entire** function of $v \in \mathbb{C}$) and $H(w)$ satisfies the Master Identity (5.2) on $(0, \infty)$.

- **Step 1 (Extended $s = s' = 0$ slice, $q \neq q' \in \mathbb{R}$, proving Part (2) and the $s=s'=0$ case of Part (1)):**
  Put $F_1(w) = w^q$, $F_2(w) = w^{q'}$, $H(w) = w^{q - q'}$, $\delta := q' - q \neq 0$, $S := q + q'$. Direct differentiation (verified identically in `SymPy` in `verify_elliptic_suq.py`) reduces the Master Identity (5.2) to the exact Laurent identity:
  $$\delta\,w^{-2q' - 2}\Bigl[4(1 - S)w^3 + (1 + S)g_2 w + (2 + S)g_3\Bigr] = 2\mathcal{A} + 2\mathcal{B}\,w^{2(q - q')}. \tag{5.3}$$
  The LHS has up to three distinct powers $w^{1 - 2q'}$, $w^{-1 - 2q'}$, $w^{-2 - 2q'}$, while the RHS has at most two powers $w^0$ and $w^{2(q - q')}$.
  - *If $g_2 \neq 0$ and $g_3 \neq 0$:* At most one of the three distinct factors $1 - S$, $1 + S$, $2 + S$ can vanish, leaving two nonzero LHS terms whose exponents must match $\{0, 2(q - q')\}$:
    - $S = 1$: remaining exponents $-1 - 2q', -2 - 2q'$ (gap $1$). Setting $-1-2q'=0 \implies (q,q')=(\frac{3}{2}, -\frac{1}{2})$, giving $2(q-q') = 4 \neq -1$; setting $-2-2q'=0 \implies (q,q')=(2, -1)$, giving $2(q-q') = 6 \neq 1$.
    - $S = -1$: remaining exponents $1-2q', -2-2q'$ (gap $3$). Setting $1-2q'=0 \implies (q,q')=(-\frac{3}{2}, \frac{1}{2})$, giving $2(q-q') = -4 \neq -3$; setting $-2-2q'=0 \implies (q,q')=(0, -1)$, giving $2(q-q') = 2 \neq 3$.
    - $S = -2$: remaining exponents $1-2q', -1-2q'$ (gap $2$). Setting $1-2q'=0 \implies (q,q')=(-\frac{5}{2}, \frac{1}{2})$, giving $2(q-q') = -6 \neq -2$; setting $-1-2q'=0 \implies (q,q')=(-\frac{3}{2}, -\frac{1}{2})$, giving $2(q-q') = -2 \neq +2$.
    Hence **ZERO** solutions when $g_2 g_3 \neq 0$.
  - *If $g_3 = 0, g_2 \neq 0$ ($j = 1728$):* LHS has two terms $4\delta(1-S)w^{1-2q'} + \delta(1+S)g_2 w^{-1-2q'}$ (gap $2$). Matching both terms to $\{0, 2(q-q')\}$ yields $\{q, q'\} = \{-\frac{1}{2}, \frac{1}{2}\}$; killing $1-S=0$ and matching $-1-2q'$ yields $\{-\frac{1}{2}, \frac{3}{2}\}$; killing $1+S=0$ and matching $1-2q'$ yields $\{-\frac{3}{2}, \frac{1}{2}\}$. All three close to $\mathfrak{sl}_2(\mathbb{R})$ with the listed brackets (verified symbolically in `SymPy`).
  - *If $g_2 = 0, g_3 \neq 0$ ($j = 0$):* LHS has two terms $4\delta(1-S)w^{1-2q'} + \delta(2+S)g_3 w^{-2-2q'}$ (gap $3$). Matching both yields $\{-1, \frac{1}{2}\}$; killing $1-S=0$ yields $\{-1, 2\}$; killing $2+S=0$ yields $\{-\frac{5}{2}, \frac{1}{2}\}$. All three close to $\mathfrak{sl}_2(\mathbb{R})$ (verified symbolically in `SymPy`).
  - Notice every one of the 6 CM pairs has $\min(q, q') < 0$, so **NONE** lies in $[0, 1]^2$!

- **Step 2 ($V_0^{\mathrm{ell}} = \partial_u$ vs. any $V_{s',q'}^{\mathrm{ell}}$, $q' \in (0, 1]$):**
  Here $v = u$, so $h(u) = F_{s',q'}(\wp(u))^{-1}$ must be **entire** on $\mathbb{C}$.
  - $q' = 1$: $h(u) = 1/\wp(u)$ has poles at $\wp^{-1}(0)$ (Proposition 5.1).
  - $s' = 0, q' \in (0, 1)$: $h(u) = \wp(u)^{-q'} \sim u^{2q'}$ is branched at $0$ ($q' \neq \frac{1}{2}$) or has poles/branch points at $\wp^{-1}(0)$ ($q' = \frac{1}{2}$).
  - $s' < 0, q' \in (0, 1)$: as $u \to p_0 \in \wp^{-1}(0)$, $\wp(u)^{s'} \to \infty$ so $h(u) \to \infty$ (non-entire singularity).
  - $s' > 0, q' \in (0, 1)$: choose $u_1 \in \mathbb{C}/\Lambda$ with $\wp(u_1)^{s'} = -(1-q')/q'$ (surjectivity of $\wp$); as $u \to u_1$, $h(u) \to \infty$ (non-entire singularity). Contradiction in all subcases!

- **Step 3 ($V_1^{\mathrm{ell}} = \wp(u)^{-1}\partial_u$ vs. interior $V_{s',q'}^{\mathrm{ell}}$, $q' \in (0, 1)$):**
  Here $v = -\zeta(u) = -u^{-1} + \frac{g_2}{60}u^3 + \frac{g_3}{140}u^5 + O(u^7) \to -\infty$ as $u \to 0^+$, so $w = \wp(u) = v^2 + O(v^{-2})$, and $h(v) = w / F_{s',q'}(w)$.
  - *$s' > 0$:* $h(v) = (q')^{-1/s'}\bigl(1 - \frac{1-q'}{s'q'} v^{-2s'} + O(v^{-4s'})\bigr)$ approaches a finite limit at $v \to -\infty$ with **power-law** decay, impossible for any non-constant solution of $h''' + 2\mathcal{B}h' = 0$ (whose finite-limit solutions $B + Ae^{\lambda v}$ decay exponentially).
  - *$s' = 0$:* $h(v) = w^{1-q'} \sim |v|^{2(1-q')}$ with $2(1-q') \in (0, 2)$. Sub-exponential growth forces a polynomial of degree $\le 2$, hence $2(1-q') = 1 \iff q' = \frac{1}{2}$ and $h(v) = a_0 + a_1 v$. Differentiating $\sqrt{\wp(u)} = a_0 - a_1\zeta(u)$ gives $\wp'^2 = 4a_1^2 \wp^3$, forcing $g_2 = g_3 = 0$, contradicting $\Delta \neq 0$.
  - *$s' = -r' < 0$:* $h(v) = (1-q')^{1/r'} v^2\bigl(1 + \frac{q'}{r'(1-q')}v^{-2r'} + \dots\bigr)$ has quadratic growth at $-\infty$, forcing $\mathcal{B} = 0$ and $h(v) = a_0 + a_1 v + a_2 v^2$. Matching exponents at $v \to -\infty$ forces $2 - 2r' \in \{0, 1\}$, i.e., $r' \in \{\frac{1}{2}, 1\}$. Expanding $h - (a_0 + a_1(-\zeta) + a_2\zeta^2)$ as $u \to 0^+$ using $\wp(u) - \zeta(u)^2 = \frac{g_2}{12}u^2 + \frac{g_3}{20}u^4 + O(u^6)$ and $\sqrt{\wp(u)} - \zeta(u) = \frac{g_2}{24}u^3 + \frac{g_3}{40}u^5 + O(u^7)$ gives leading coefficients $(1-q')^{1/r'}\frac{g_2}{12}u^2 + (1-q')^{1/r'}\frac{g_3}{20}u^4$, forcing $g_2 = g_3 = 0$, contradicting $\Delta \neq 0$.

- **Step 4 (Two interior fields $(s, q) \neq (s', q')$, $q, q' \in (0, 1)$):**
  - *$s > 0, s' > 0$:* As $u \to 0^+$, $v = \Phi_{s,q}(u) \sim -q^{1/s} u^{-1} \to -\infty$ and $h(v) = F_{s,q}(w)/F_{s',q'}(w) = L_- + C|v|^{-2\min(s,s')}(1+o(1))$ with $C \neq 0$ (since $(s,q) \neq (s',q')$). Power-law approach to a finite limit contradicts $h''' + 2\mathcal{B}h' = 0$.
  - *$s > 0, s' = 0$:* As $v \to -\infty$, $h(v) \sim C|v|^{2(1-q')}$ with $2(1-q') \in (0, 2)$, forcing $q' = \frac{1}{2}$ and $h(v) = a_0 + a_1 v$. Differentiating $F_{s,q}(\wp)/\sqrt{\wp} = a_0 + a_1\Phi_{s,q}(u)$ and squaring gives the analytic identity
    $$4a_1^2 w^3\bigl((1-q) + q w^s\bigr)^2 = \bigl(q w^s - (1-q)\bigr)^2 (4w^3 - g_2 w - g_3) \qquad (\forall w > 0).$$
    Evaluating at $w = \left(\frac{1-q}{q}\right)^{1/s} > 0$ makes the RHS vanish while the LHS $= 4a_1^2 w^3 (2(1-q))^2 > 0$, immediate contradiction!
  - *$s > 0, s' = -r' < 0$:* As $v \to -\infty$, $h(v) \sim C v^2$, forcing $\mathcal{B} = 0$, $h(v) = a_0 + a_1 v + a_2 v^2$, and $(h'(v))^2 = 4a_2 h(v) + 2\mathcal{A}$, i.e., $(H'(w)/F_{s,q}(w))^2 (4w^3 - g_2 w - g_3) = 4a_2 H(w) + 2\mathcal{A}$ on $(0, \infty)$. As $w \to 0^+$, $F_{s,q}(w) \to (1-q)^{1/s} > 0$ and $F_{-r',q'}(w) \sim (q')^{-1/r'}w$, so $H(w) \sim C_0 w^{-1}$ and $H'(w) \sim -C_0 w^{-2}$. Thus RHS $= O(w^{-1})$, whereas LHS $\sim \text{const}\cdot g_3 w^{-4}$ (if $g_3 \neq 0$) or $\text{const}\cdot g_2 w^{-3}$ (if $g_3 = 0, g_2 \neq 0$). Contradiction since $(g_2, g_3) \neq (0, 0)$!
  - *$s = 0, s' = -r' < 0$:* Apply the Master Identity (5.2) as $w \to 0^+$: $F_1 = w^q$, $F_2 \sim C_2 w$, $H \sim C_0 w^{q-1}$, $A = H'/F_1 \sim C_0(q-1)w^{-2}$, $A' \sim -2C_0(q-1)w^{-3}$. The RHS $= 2\mathcal{A} + 2\mathcal{B}H^2$ has lowest exponent $\ge 2q - 2 > -2$. On the LHS: if $g_3 \neq 0$, the leading term is $-g_3 C_0^2(q-1)(q+3)w^{-4} \neq 0$ (since $q \in (0, 1)$); if $g_3 = 0, g_2 \neq 0$, the leading term is $-g_2 C_0^2(q-1)(q+2)w^{-3} \neq 0$. Both contradict lowest RHS exponent $> -2$!
  - *$s = -r < 0, s' = -r' < 0$:* Normalize $\Phi_{s,q}(0) = 0$. As $u \to 0^+$, $v = \Phi_{s,q}(u) = c_1 u + O(u^{2r+1})$ ($c_1 = (1-q)^{-1/r} > 0$), and $h(v) = L_+(1 + \tilde d_\alpha v^{2\alpha} + o(v^{2\alpha}))$ where $\alpha := \min(r, r') > 0$ and $\tilde d_\alpha \neq 0$ (since $(r, q) \neq (r', q')$). Because $h$ solves $h''' + 2\mathcal{B}h' = 0$, $h$ is analytic at $v = 0$; if $2\alpha \notin \{1, 2\}$, either $v^{2\alpha}$ is non-analytic at $0$, or $2\alpha \ge 3$ forces $h'(0) = h''(0) = 0$, whence uniqueness for $(h')'' + 2\mathcal{B}h' = 0$ forces $h' \equiv 0$ (contradiction). Thus $\alpha \in \{\frac{1}{2}, 1\}$. Now apply the Master Identity (5.2) as $w \to 0^+$: $H(w) = L_0(1 + c_\alpha w^\alpha + o(w^\alpha))$ with $c_\alpha \neq 0$, $F_1 \sim q^{-1/r}w$, $A = H'/F_1 \sim C_A w^{\alpha - 2}$ ($C_A \neq 0$), $A' \sim (\alpha - 2)C_A w^{\alpha - 3}$, while RHS $= 2\mathcal{A} + 2\mathcal{B}H^2 = O(1)$. On the LHS, since $\alpha < 2\alpha$, the dominant term as $w \to 0^+$ is:
    - if $g_3 \neq 0$: $+2g_3(q')^{1/r'}(\alpha - 2)C_A\,w^{\alpha - 4} \neq 0$ (for $\alpha \in \{\frac{1}{2}, 1\}$, $\alpha - 2 \in \{-\frac{3}{2}, -1\} \neq 0$ and $\alpha - 4 \in \{-\frac{7}{2}, -3\} < 0$);
    - if $g_3 = 0, g_2 \neq 0$: $+2g_2(q')^{1/r'}(\alpha - \frac{3}{2})C_A\,w^{\alpha - 3} \neq 0$ (for $\alpha \in \{\frac{1}{2}, 1\}$, $\alpha - \frac{3}{2} \in \{-1, -\frac{1}{2}\} \neq 0$ and $\alpha - 3 \in \{-\frac{5}{2}, -2\} < 0$).
    Both diverge as $w \to 0^+$, contradicting RHS $= O(1)$. $\blacksquare$

*Remark 5.4 (Geometric origin of the 6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands).* Notice why the 6 CM pairs exist! At $g_3 = 0$, $\Phi_{0,1/2}(u) = -\frac{1}{2}\operatorname{arccosh}(\wp/e_1)$ rectifies $\wp = e_1\cosh(2v)$, so both $\wp$ and $\wp^2$ are linear combinations of $1, \cosh(2v), \cosh(4v)$ (explaining $\{-\frac{1}{2}, \frac{1}{2}\}$ and $\{-\frac{3}{2}, \frac{1}{2}\}$), while $z := \wp'/\sqrt{\wp}$ satisfies $dz = 4\wp^{3/2}\,du$ and $4\wp^2 = z^2 + g_2$ (explaining $\{-\frac{1}{2}, \frac{3}{2}\}$). At $g_2 = 0$, $\Phi_{0,1/2}(u) = -\frac{1}{3}\operatorname{arccosh}(2\wp^{3/2}/\sqrt{g_3})$ rectifies $\wp^{3/2} = \frac{\sqrt{g_3}}{2}\cosh(3v)$ (explaining $\{-1, \frac{1}{2}\}$ and $\{-\frac{5}{2}, \frac{1}{2}\}$), while $z := \wp'$ satisfies $dz = 6\wp^2\,du$ and $4\wp^3 = z^2 + g_3$ (explaining $\{-1, 2\}$). Every one of these six algebras corresponds to an exact elementary degeneration of the curve!

---

## 6. $\mathrm{SL}_2(\mathbb{Z})$ Modular Covariance & Complex Multiplication

**Theorem 6.1 (Homothety and $\mathrm{SL}_2(\mathbb{Z})$ modular Möbius covariance; `[PROVED]`, `[NUMERICAL]` to 39–41 digits).**
1. **Lattice homothety:** *For any $\lambda \in \mathbb{C}^\times$ (with principal branches for $\lambda > 0$), $\wp(u/\lambda; \Lambda/\lambda) = \lambda^2 \wp(u; \Lambda)$ induces a **fractional-linear (Möbius) flow in the rank weight $q$**:*
   $$\Phi'_{s,q;\,\Lambda/\lambda}\!\left(\frac{u}{\lambda}\right) = \bigl((1-q) + q\lambda^{2s}\bigr)^{1/s}\,\Phi'_{s, q';\,\Lambda}(u), \qquad q' := \frac{q\,\lambda^{2s}}{(1-q) + q\,\lambda^{2s}} \quad \bigl(c_{q'} = \lambda^{2s} c_q\bigr). \tag{6.1}$$
   *For $s \neq 0$, real lattice rescaling $\lambda \in \mathbb{R}_{>0}$ acts **transitively** on $q \in (0, 1)$, making the entire rank slice $q \in (0, 1)$ scale-equivalent to the midpoint $q = \frac{1}{2}$ on rescaled lattices $\lambda\Lambda$ ($\frac{a}{\lambda} \oplus_{s,q;\Lambda/\lambda} \frac{b}{\lambda} = \frac{1}{\lambda}(a \oplus_{s,q';\Lambda} b)$). By contrast, at $s = 0$, $q' = q$ is **scale-invariant**, with differential scaling $\omega_{0,q;\Lambda/\lambda}(u/\lambda) = \lambda^{2q-1}\,\omega_{0,q;\Lambda}(u)$ (weight-$0$ strictly scale-invariant at $(s, q) = (0, \frac{1}{2})$).*
2. **Full $\mathrm{SL}_2(\mathbb{Z})$ modular action:** *For $\Lambda_\tau = \mathbb{Z} + \tau\mathbb{Z}$ and $\gamma = \begin{pmatrix} a & b \\ c & d \end{pmatrix} \in \mathrm{SL}_2(\mathbb{Z})$ with $j(\gamma, \tau) := c\tau + d$,*
   $$\omega_{s,q;\,\gamma\cdot\tau}\!\left(\frac{u}{c\tau+d}\right) = \frac{\bigl((1-q) + q(c\tau+d)^{2s}\bigr)^{1/s}}{c\tau + d}\,\omega_{s,\, \gamma\cdot_s q;\,\tau}(u), \qquad \gamma\cdot_s q := \frac{q(c\tau+d)^{2s}}{(1-q) + q(c\tau+d)^{2s}}, \tag{6.2}$$
   *defining an exact $\mathrm{SL}_2(\mathbb{Z})$-cocycle action $c_{(\gamma_1\gamma_2)\cdot_s q} = j(\gamma_1, \gamma_2\tau)^{2s} j(\gamma_2, \tau)^{2s} c_q$ (single-valued for $s \in \frac{1}{2}\mathbb{Z}$).*

*Proof.* Since $\Lambda_{\gamma\cdot\tau} = \frac{1}{c\tau+d}\Lambda_\tau$, setting $\lambda = c\tau+d$ in $\wp(u/\lambda; \Lambda/\lambda) = \lambda^2 \wp(u;\Lambda)$ gives $(1-q) + q\lambda^{2s}\wp^s = ((1-q) + q\lambda^{2s})\bigl((1-q') + q'\wp^s\bigr)$ with $q' = \frac{q\lambda^{2s}}{(1-q)+q\lambda^{2s}}$. Multiplying by $d(u/\lambda) = \lambda^{-1}\,du$ yields (6.2), and taking $s \to 0$ gives $\lim_{s\to 0}((1-q) + q\lambda^{2s})^{1/s} = \lambda^{2q}$ and $q' = q$. $\blacksquare$

**Theorem 6.2 (Complex multiplication at the Lemniscatic and Eisenstein lattices; `[PROVED]`, `[NUMERICAL]` to 38–45 digits).**
1. **Lemniscatic lattice ($\tau = i$, $j = 1728$, $g_3 = 0$, $\operatorname{Aut}(E_i) = \mathbb{Z}_4 = \langle i \rangle$):** *Using $\wp(iu; i) = -\wp(u; i)$:*
   - *For **even integers $s \in 2\mathbb{Z} \setminus \{0\}$**: $\Phi'_{s,q;i}$ is **strictly $\mathbb{Z}_4$-invariant**: $\Phi'_{s,q;i}(iu) = \Phi'_{s,q;i}(u)$ and $\omega_{s,q;i}(iu) = i\,\omega_{s,q;i}(u)$.*
   - *For **odd integers $s \in 2\mathbb{Z} + 1$** (in particular $s = \pm 1$): $u \mapsto iu$ induces the **exact Möbius involution***
     $$\Phi'_{s,q;\,i}(iu) = (1 - 2q)^{1/s}\,\Phi'_{s,\,\iota(q);\,i}(u), \qquad \iota(q) := \frac{-q}{1 - 2q} \quad \bigl(\iota^2 = \mathrm{id},\; c_{\iota(q)} = -c_q\bigr), \tag{6.3}$$
     *which fixes $q \in \{0, 1\}$, has a pole at $q = \frac{1}{2}$, and exchanges the positive interval $(0, 1)$ with its exterior $(-\infty, 0) \cup (1, \infty)$ (mapping the off-carrier pole $p$ of $s = -1$ at $\wp(p) = -c_q$ to $ip$ with $\wp(ip) = +c_q$).*
2. **Eisenstein lattice ($\tau = \omega := e^{2\pi i/3}$, $j = 0$, $g_2 = 0$, $\operatorname{Aut}(E_\omega) = \mathbb{Z}_6 = \langle -\omega \rangle$):** *Using $\wp(\omega u; \omega) = \omega\,\wp(u; \omega)$:*
   - *For **$s \in 3\mathbb{Z} \setminus \{0\}$**: $\Phi'_{s,q;\omega}$ is **strictly $\mathbb{Z}_6$-invariant**: $\Phi'_{s,q;\omega}(\pm\omega u) = \Phi'_{s,q;\omega}(u)$ and $\omega_{s,q;\omega}(\omega u) = \omega\,\omega_{s,q;\omega}(u)$.*
   - *For **$s \in \mathbb{Z} \setminus 3\mathbb{Z}$** (in particular $s = \pm 1, \pm 2$): $u \mapsto \omega u$ induces the **exact order-$3$ complex Möbius twist***
     $$\Phi'_{s,q;\,\omega}(\omega u) = \bigl((1-q) + q\omega^s\bigr)^{1/s}\,\Phi'_{s,\,\sigma_s(q);\,\omega}(u), \qquad \sigma_s(q) := \frac{q\,\omega^s}{(1-q) + q\,\omega^s} \quad \bigl(\sigma_s^3 = \mathrm{id},\; c_{\sigma_s(q)} = \omega^s c_q\bigr). \tag{6.4}$$
   - ***$\mathbb{Z}_3$-orbit geometric mean identity ($s = \pm 1 \to s = \pm 3$):*** *For every $q \in (0, 1)$, the product over the $\mathbb{Z}_3$-orbit of the $s = 1$ slice lands inside the strictly positive $\mathbb{Z}_6$-invariant $s = 3$ slice:*
     $$\Phi'_{1,q;\,\omega}(u)\,\Phi'_{1,q;\,\omega}(\omega u)\,\Phi'_{1,q;\,\omega}(\omega^2 u) = \bigl((1-q)^3 + q^3\bigr)\,\Bigl[\Phi'_{3,\tilde q;\,\omega}(u)\Bigr]^3, \qquad \tilde q := \frac{q^3}{(1-q)^3 + q^3} \in (0, 1). \tag{6.5}$$

*Proof.* Apply Theorem 6.1(1) with $\lambda = i^{-1} = -i$ ($\lambda^2 = -1$) for $\Lambda_i = i\Lambda_i$, and $\lambda = \omega^{-1} = \omega^2$ ($\lambda^2 = \omega^4 = \omega$) for $\Lambda_\omega = \omega\Lambda_\omega$. Together with $\wp(-u) = \wp(u)$, this gives $\mathbb{Z}_4$-invariance for $s \in 2\mathbb{Z}$ and $\mathbb{Z}_6$-invariance for $s \in 3\mathbb{Z}$, and the exact Möbius actions (6.3)–(6.4). For (6.5), since $1 + \omega + \omega^2 = 0$ and $\omega^3 = 1$, $\prod_{k=0}^2((1-q) + q\omega^k w) = (1-q)^3 + q^3 w^3 = ((1-q)^3 + q^3)((1-\tilde q) + \tilde q w^3)$ for $w = \wp(u;\omega)$. $\blacksquare$

---

## 7. Open Problems

1. **Exact structure of $\mathfrak{g}_{-1;\tau} = \operatorname{Lie}(\partial_u, \wp(u)^{-1}\partial_u)$ (`[OPEN]`):** Proposition 5.1 proves $\mathfrak{g}_{-1;\tau} \subseteq \mathcal{E}_0(\tau)$ is infinite-dimensional with pole orders growing by $+1$ at $\wp^{-1}(0)$. Does $\mathfrak{g}_{-1;\tau}$ equal all of $\mathcal{E}_0(\tau)$ up to finite codimension (analogous to Paper 4's exact two-pole rational algebra $\mathfrak{g}_{\max}(c, c')$ for Construction A), and is it $C^r$-dense on compact subintervals of $(0, \omega_1)$?
2. **Global moduli of the 3rd-kind period $\Pi_A(-1, q; \tau)$ and elliptic Lambert $W$ (`[OPEN]`):** In Theorem 1.1(4), $\Pi_A(-1, q; \tau)$ is real-analytic across the 2-torsion walls $q_2, q_3$ despite the change in real torus type ($\mathrm{SO}(2) \leftrightarrow \mathbb{G}_m$). What is the explicit modular differential equation (Picard–Fuchs system) satisfied by $\Pi_A(-1, q; \tau)$ in $(q, \tau)$, and how does the inverse $\Phi_{-1,q;\tau}^{-1}$ deform Lambert $W$ near the hyperbolic 2-torsion wall (3.2)?
3. **Analytic continuation of the Stieltjes/Picard mixture across $e_1 \le 0$ (`[OPEN]`):** On rhombic lattices with $g_3 < 0$ ($e_1 < 0$), $\wp(u)$ changes sign on $I$; the shifted generator $\Phi'_{s,q;\tau,c}$ ($c < e_1$) retains the Complete Bernstein mixture (4.1) on $|s| \le 1$, shifting the Picard poles to $\wp(p(\lambda)) = c - \lambda$. Does there exist a canonical shift $c = c(\tau)$ (e.g. $c = e_3$ or $c = -\eta_1/\omega_1$) compatible with $\mathrm{SL}_2(\mathbb{Z})$ quasi-modularity?
4. **Extended $(s, q)$ Lie classification outside $[0, 1]$ for $s \neq 0$ (`[OPEN]`):** Theorem 5.3 completely settles $\mathbb{R} \times [0, 1]$ and the entire extended $s = 0$ slice ($q \in \mathbb{R}$), finding 6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands. Do any additional finite-dimensional Lie pairs exist for $s \neq 0$ when $q \in \mathbb{R} \setminus [0, 1]$ (in particular at the rotated-square exceptional point $s = 2, q = \frac{4}{4+|g_2|}$ where $\Phi_{2,q}(u) = -\sqrt{q\wp(u)}$)?

---

## Appendix: Verification Summary (`scratch/verify_elliptic_suq.py`)

All quantitative and symbolic claims were verified in a single deterministic run of [`scratch/verify_elliptic_suq.py`](../scratch/verify_elliptic_suq.py) (40-digit `mpmath`, exact `SymPy`, capped at 4 CPU threads):
- **Front 1 (27 checks):** $s = -1$ closed form (1.2), reality, and exact $A$-period (1.4) across Phases A, B, C and both 2-torsion walls (1.3)/(1.5) to **$0.0$–$2.3 \times 10^{-38}$**; rhombic $s=-1$ to **$3.5 \times 10^{-41}$**; $s = 0, q = -1, \pm\frac{1}{2}$ generic $E'_\tau$ reduction (1.6)–(1.7) (exact `SymPy` + **$1.0 \times 10^{-40}$** numerical), lemniscatic/Eisenstein elementary closed forms, and rotated-square $s = 2$ integral to **$3.4 \times 10^{-41}$**.
- **Front 2 (9 checks):** Rhombic involution (2.2) for $g_2, g_3$ at $T = 0.3, 0.5, 0.8$ to **$0.0$–$3.9 \times 10^{-37}$**; $s = \frac{1}{2}$ $u \to 0^+$ expansion through $O(u^3)$ to **$1.9 \times 10^{-22}$**; finite $L_{0, 0.3}$.
- **Front 3 (12 checks):** Cuspidal limits of $\Phi'$ and $\Psi'$ (scale $10^4$) to **$10^{-18}$**; trigonometric & hyperbolic nodal limits to **$4.1 \times 10^{-32}$**; exact recovery of Paper 4's nodal law (3.2) at the hyperbolic 2-torsion wall to **$1.9 \times 10^{-32}$**.
- **Front 4 (13 checks):** Stieltjes $\Phi'$ mixture (4.4) at $s = \frac{1}{2}, \frac{1}{3}, 0, -\frac{1}{3}, -\frac{1}{2}, -\frac{3}{4}$ to **$0.0$–$2.4 \times 10^{-29}$**; integrated Picard mixture (4.5) at $s = \frac{1}{2}, 0, -\frac{1}{2}$ to **$6.3 \times 10^{-27}$–$3.2 \times 10^{-22}$**; $\mathbb{H}_+$ branch-point obstruction at $s = \pm 1.5$ to **$1.9 \times 10^{-41}$**; strict subadditivity verified.
- **Front 5 (13 checks):** Exact `SymPy` proof of (5.3) and all 6 CM $\mathfrak{sl}_2(\mathbb{R})$ closures; exact $s = -1$ pole-order sequence $[2, 3, 4, 5, 6, 7, 8, 9]$ at $\wp = 0$; numerical non-constancy of $\mathcal{B}(u)$ across 5 representative interior/mixed pairs.
- **Front 6 (20 checks):** Full $\mathrm{SL}_2(\mathbb{Z})$ modular Möbius covariance (6.2) for $\gamma = \begin{pmatrix} 2 & 1 \\ 1 & 1 \end{pmatrix}$ across $s = 1, -1, 2, \frac{1}{2}, 0$, Lemniscatic $\mathbb{Z}_4$-invariance & involution (6.3), and Eisenstein $\mathbb{Z}_6$-invariance, order-3 Möbius twist (6.4), and $\mathbb{Z}_3$-orbit product (6.5) to **$10^{-38}$–$10^{-45}$**.
