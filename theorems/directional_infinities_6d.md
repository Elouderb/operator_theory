# Directional Complex Infinities and the 6D Boundary Compactification of $\mathcal{M}_6$

**Date:** 2026-12-12  
**Status:** Self-contained mathematical theory and 35-digit `mpmath` verification of directional complex infinities ($S^1_\infty$) under Construction A and the rational $(s, q)$ surface, together with the complete boundary compactification $\overline{\mathcal{M}}_6$ of the 6D master space $(s, u, q, r, a, b)$ (and its 7D modular lift $\tau \to i\infty$).  
**Verification Script:** [`scratch/verify_directional_infinities_6d.py`](../scratch/verify_directional_infinities_6d.py) (**38/38 checks passing in 5.55 s** at $\le 4$ CPU threads, 35-digit `mpmath`).  
**Cross-references:** [`suqrab_master_space.md`](./suqrab_master_space.md), [`elliptic_suq_surface.md`](./elliptic_suq_surface.md), [`rank_minus_one.md`](./rank_minus_one.md), [`hypercomplex_rank.md`](./hypercomplex_rank.md), [`lean/Hyperops/Groups/RankInfinity.lean`](../lean/Hyperops/Groups/RankInfinity.lean), [`paper4/sections/surface.tex`](../paper4/sections/surface.tex).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure hand.
- **`[PROVED (computer-assisted)]`** — proof uses an exact symbolic computation verified by computer algebra.
- **`[NUMERICAL]`** — verified numerically in 35-digit `mpmath` (`scratch/verify_directional_infinities_6d.py`).
- **`[NULL]`** — conjectured/expected property fails rigorously (exact counterexample or obstruction proved).
- **`[OPEN]`** — open mathematical problem identified and precisely formulated by this investigation.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §0 | Wright-$\omega$ / Lambert-$W$ exact sheet-partition lemma & conventions | `[PROVED]` | $\Phi_q^{-1}(w) = \alpha^{-1}\omega(w/q + \ln\alpha)$ agrees with $\alpha^{-1}W_k(\alpha e^{w/q})$ precisely on the horizontal strips $\operatorname{Im}(w/q) \in ((2k-1)\pi, (2k+1)\pi)$, separating continuous analytic continuation $A_q^{\mathrm{cont}}$ from principal-sheet evaluation $A_q^{(0)}$. |
| **Thm. I.1** | **Radial Compactification $S^1_\infty$ & Four Cardinal Rays of Construction A** | `[PROVED]` + `[NUMERICAL]` | Universal Laurent series $A_q^{\mathrm{cont}}(z_1, c) = z_1 + L_c - c_q L_c/z_1 + \frac{1}{2}c_q L_c(2c_q + L_c)/z_1^2 + O(z_1^{-3})$ for all $\theta \in (-\pi, \pi)$ (zero $\ln R$ drift!). Along $-\infty + ib$: exact $-\infty \leftrightarrow 0$ principal-sheet exponential duality and sharp sheet-switching threshold $S(b, c) = (1-q)b + \operatorname{Im}\Phi_q(c) = 0$ (where the $-qb/R$ correction pushes the exact boundary $S=0$ onto $W_0 \to 0$). Along $a \pm iR$: exact sheet-jump period $\Delta R = \frac{2\pi q}{1-q}$ separating linear tracking on $W_{k(R)}$ from the logarithmic sawtooth staircase on $W_0$. |
| **Thm. I.2** | **Conjugate-Infinity Logarithmic Law (Balanced & Unbalanced)** | `[PROVED]` + `[NUMERICAL]` | Balanced $A_q(a + ibR, c - ibR) = \frac{2q}{1-q}\ln(bR) - \frac{q}{1-q}\ln(\frac{2q}{1-q}\ln(bR)) + (a+c) + O(\frac{\ln\ln R}{\ln R})$ with exact $O(1/\ln R)$ real coefficient and $O(1/R)$ imaginary decay; unbalanced ($b_1 \neq b_2$) splits to $i(b_1-b_2)R + \frac{q}{1-q}\ln R + O(1)$ (halving the $\ln R$ coefficient and acquiring an exact phase lag $-i\frac{\pi q}{2(1-q)}\operatorname{sgn}(b_1 - b_2)$). |
| **Thm. I.3** | **Generalized $(s, q)$ Scale Hierarchy for $A_{s,q}(a + iR, c - iR)$ Across ALL $s \in \mathbb{R}$** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` | Complete 5-region scaling law with a **discontinuous exponent jump at $s = 0^-$**: $O(1)$ finite constant ($s > 1$, $\gamma = 0$) $\to$ $\frac{2q}{1-q}\ln R$ ($s = 1$, $\gamma = 0^+$) $\to$ $\frac{2q\sin(\pi s/2)}{(1-q)s(1-s)} R^{1-s}$ ($0 < s < 1$, $\gamma = 1-s$) $\to$ $(2\sin\frac{\pi q}{2})^{1/(1-q)} R$ ($s = 0$, $\gamma = 1$, with Box–Cox $O(R^q)$ subleading shift) $\to$ **universal quadratic $C_{-r,q} R^2$** for EVERY $s = -r < 0$ ($\gamma = 2$), with exact closed forms $C_{-1/2,q}^{\mathrm{BC}} = q^2 e^{-2(1-q)}$, $C_{-1,q}^{\mathrm{BC}} = q$, $C_{-2,q}^{\mathrm{BC}} = \frac{2\sqrt{q}}{1+\sqrt{q}}$. |
| **Thm. I.4** | **Strip 2 Complex Infinities: $M_q(a + iR, b)$ and $M_q(a, \pm iR)$** | `[PROVED]` + `[NUMERICAL]` | Slot 1: $M_q^{\mathrm{cont}}(a+iR, b) = ibR + c_q(b-1)\ln R + O(1)$ vs. $M_q^{(0)}$ algebraic spiral decay $R^{-|b|} \to 0$ for $b < 0$. Slot 2: $M_q^{(0)}(a, iR)$ is **strictly periodic** with period $\Delta R = \frac{2\pi q}{|\Phi_q(a)|}$, undergoing a sharp geometric transition at **$q_* = \frac{e}{e+1}$** (smooth closed loop for $q > q_*$, square-root cusp at $-e$ for $q = q_*$, discontinuous jump orbit for $q < q_*$), while $M_q^{\mathrm{cont}}(a, iR)$ sweeps into the left half-plane logarithmically modulo sheet. |
| **Thm. II.1** | **Tropical Elliptic Collapse at $s \to \pm\infty$, Exact $O(1/|s|)$ Rate & Dilogarithm Corner Law** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` + `[NULL]` | Uniform convergence $\Phi'_{s,q;\tau} \to \max(1, \wp)$ ($s \to +\infty$, compacta of $I$) and $\min(1, \wp)$ ($s \to -\infty$, globally on $[0, 2\omega_1]$). Regime I ($e_1 \ge 1$) collapses totally to $q = 1, 0$; Regime II ($0 < e_1 < 1$, $\wp(u_1) = 1$) yields $C^1$ piecewise-analytic $\Phi_{+\infty;\tau}$ ($\mathbb{R}$-phase) and $\widetilde\Phi_{-\infty;\tau}$ ($\mathbb{S}^1$-phase, exact circumference $2L_{-\infty}(\tau) = 2u_1 + 2(\zeta(u_1)-\eta_1)$). **Correction (`[NULL]` for naive exponential convergence):** bulk error is strictly $\Theta(1/|s|)$ from $q^{1/s}, (1-q)^{1/s}$; subtracting the bulk factors isolates an exact **Fermi–Dirac step** of width $O(1/|s|)$ and a **quantized dilogarithm corner bump** of area $\frac{\pi^2/6 + \frac{1}{2}(\ln c_q)^2}{|\wp'(u_1)| s^2}$. |
| **Thm. II.2** | **Antipodal Rank Boundary $q \to \pm\infty$ ($\mathbb{RP}^1$ Gluing & Singularity Spectrum)** | `[PROVED]` + `[NUMERICAL]` | At $s = 1$, $q \to \pm\infty$ glues to a single $\mathbb{RP}^1$ antipode: rational $\Phi_\infty(x) = -x + \ln x$ splits at fold wall $x = 1$ into two global semigroups $A_\infty^\pm$ whose upper branch **still preserves all of $\mathcal{L}_1$ (including $2[\infty]2 = 4$)**; elliptic $\Phi'_{1,\infty} = \wp - 1$ stays globally bijective in Regime I ($e_1 \ge 1$). At $s = -1$, $\widehat\Phi'_{-1,\infty} = \frac{\wp}{\wp-1}$ stays smooth compact $\mathbb{S}^1$-phase in Regime I and develops simple poles at $u_1, 2\omega_1 - u_1$ in Regime II. General $s \neq 0$ develops algebraic singularities $(\pm(\wp^s - 1))^{1/s}$ of order $1/s$ at $\wp = 1$. |
| **Thm. II.3** | **Universal Boundedness of the Elliptic $r \to +\infty$ Ladder & 6D Rank Asymmetry** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` | Because $L_0(\mathbb{R}) = (0, 2\omega_1)$ is globally bounded, `RankInfinity.no_fixed_point` fails on every smooth elliptic curve: for **every** base $a \in (\max(1, e_C), 2\omega_1)$ — **even for $a > 2$** (when $\omega_1 > 1$) and on the bistable upper branch $x_3(a)$ — all higher rungs remain strictly inside $(0, 2\omega_1)$ with strictly decreasing ceilings $2\omega_1 > U(a) \ge p^{(0)} > p^{(1)} > \cdots > a$. For $a > 2$, $L_n(2)$ strictly increases while $p^{(n)}$ strictly decreases, crossing at $y_n^* \in (2, p^{(n)})$ and pinching toward a bounded step-capped plateau $c_\infty(a) < 2\omega_1$! |
| **§II.4** | **Complete 6D Compactified Boundary Polytope $\overline{\mathcal{M}}_6$ & Corner Commutativity Audit** | `[PROVED]` + `[NUMERICAL]` | Explicit 9-face boundary atlas of $\overline{\mathcal{M}}_6$ (plus $\tau = i\infty$) and complete 10-pair corner audit distinguishing commuting corners (e.g. $(s \to \pm\infty, \tau \to i\infty)$) from 7 sharp corner anomalies! |

---

## 0. Standing Conventions & Exact Wright-$\omega$ / Lambert-$W$ Sheet Partition

Throughout Part I, fix $q \in (0, 1)$, $\alpha := \frac{1-q}{q} > 0$, $c_q := \frac{q}{1-q} = \alpha^{-1} > 0$, and denote the principal slit plane by $\mathbb{C}_- := \mathbb{C} \setminus (-\infty, 0]$ with principal logarithm $\operatorname{Log} z = \ln|z| + i\arg z$, $\arg z \in (-\pi, \pi)$. On $\mathbb{C}_-$, Construction A's generator is
$$\Phi_q(z) := (1-q)z + q\operatorname{Log} z = q\bigl(\alpha z + \operatorname{Log} z\bigr), \qquad L_c := \frac{\Phi_q(c)}{1-q} = c + c_q\operatorname{Log} c. \tag{0.1}$$
By Theorem 2.3(3) of [`hypercomplex_rank.md`](./hypercomplex_rank.md) restricted to $\mathbb{C}_-$, $\Phi_q$ is a biholomorphism $\mathbb{C}_- \xrightarrow{\sim} \mathbb{C} \setminus \Sigma_q$, where the two horizontal slit rays are
$$\Sigma_q := \Sigma_q^+ \cup \Sigma_q^-, \qquad \Sigma_q^\pm := \bigl\{w \in \mathbb{C} : \operatorname{Im} w = \pm q\pi,\; \operatorname{Re} w \le q(-1 - \ln\alpha)\bigr\}. \tag{0.2}$$

**Lemma 0.1 (Exact Wright-$\omega$ / Lambert-$W$ sheet partition; `[PROVED]`).**
*Let $\omega : \mathbb{C} \setminus ((-\infty, -1] \pm i\pi) \to \mathbb{C}_-$ be the Wright $\omega$ function, defined as the unique inverse of $W \mapsto W + \operatorname{Log} W$ on $\mathbb{C}_-$. Then for every $w \in \mathbb{C} \setminus \Sigma_q$, setting $t := \frac{w}{q} + \ln\alpha$, the true continuous inverse $\Phi_q^{-1}(w) = \alpha^{-1}\omega(t)$ satisfies*
$$\Phi_q^{-1}(w) = \frac{1}{\alpha}\,W_{k(t)}\!\left(\alpha\,e^{w/q}\right), \qquad k(t) := \left\lfloor \frac{\operatorname{Im} t + \pi}{2\pi} \right\rfloor = \left\lfloor \frac{\operatorname{Im} w + q\pi}{2\pi q} \right\rfloor \tag{0.3}$$
*for all $w$ with $\operatorname{Im} w \notin q(2\mathbb{Z} + 1)\pi$ (and continuously up to the slit boundaries).*

*Proof.* Set $W = \xi + i\eta = \rho e^{i\theta} \in \mathbb{C}_-$ ($\rho > 0$, $\theta \in (-\pi, \pi)$). The boundary separating the Lambert-$W$ branch ranges $W_k(\mathbb{C})$ and $W_{k+1}(\mathbb{C})$ in the $W$-plane is the curve $\xi = -\eta\cot\eta$ with $\eta \in (2k\pi, (2k+1)\pi)$ for $k \ge 0$ (and $\eta \in ((2k-1)\pi, 2k\pi)$ for $k \le -1$, separating $W_k$ from $W_{k-1}$). On each such boundary, $\cot\theta = \xi/\eta = -\cot\eta = \cot((2k+1)\pi - \eta)$ (resp. $\cot((2k-1)\pi - \eta)$); because $(2k+1)\pi - \eta \in (0, \pi)$ matches $\theta \in (0, \pi)$ for $k \ge 0$ (and $(2k-1)\pi - \eta \in (-\pi, 0)$ matches $\theta \in (-\pi, 0)$ for $k \le -1$), we obtain $\operatorname{Im}(W + \operatorname{Log} W) = \eta + \theta = (2k+1)\pi$ (resp. $(2k-1)\pi$) **identically** along every inter-sheet boundary. Hence $t = W + \operatorname{Log} W$ lies in the horizontal strip $\operatorname{Im} t \in ((2k-1)\pi, (2k+1)\pi)$ iff $W \in W_k(\mathbb{C})$, i.e. $\omega(t) = W_k(e^t)$, proving (0.3). $\blacksquare$

Consequently, every complex evaluation of Construction A has two distinct, canonical interpretations that agree whenever $|\operatorname{Im} w| < q\pi$ and diverge dramatically outside that strip:
- **Continuous analytic continuation (matched sheet $W_{k(t)}$):**
  $$A_q^{\mathrm{cont}}(z_1, z_2) := \Phi_q^{-1}\bigl(\Phi_q(z_1) + \Phi_q(z_2)\bigr) = \frac{1}{\alpha}\,\omega\!\left(\alpha(z_1 + z_2) + \operatorname{Log} z_1 + \operatorname{Log} z_2 + \ln\alpha\right),$$
  $$M_q^{\mathrm{cont}}(z, b) := \Phi_q^{-1}\bigl(b\,\Phi_q(z)\bigr) = \frac{1}{\alpha}\,\omega\!\left(\alpha b z + b\operatorname{Log} z + \ln\alpha\right).$$
- **Principal Lambert-$W_0$ evaluation (blind principal sheet):**
  $$A_q^{(0)}(z_1, z_2) := \frac{1}{\alpha}\,W_0\!\left(\alpha\,z_1 z_2\,e^{\alpha(z_1 + z_2)}\right), \qquad M_q^{(0)}(z, b) := \frac{1}{\alpha}\,W_0\!\left(\alpha\,z^b\,e^{\alpha b z}\right).$$

In Part II, we retain the standing elliptic conventions of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) §0 and [`suqrab_master_space.md`](./suqrab_master_space.md) §0: real lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\omega_1 > 0$, $\tau = \omega_3/\omega_1 \in \mathbb{H}$), real identity branch $I = (0, 2\omega_1)$, $e_1 = \wp(\omega_1;\tau) > 0$, and $\Phi'_{s,q;\tau}(u) = F_{s,q}(\wp(u;\tau))$ with $F_{s,q}(w) = ((1-q) + q w^s)^{1/s}$ ($s \neq 0$) and $F_{0,q}(w) = w^q$.

---

## Part I — Directional Complex Infinities Under Construction A and $(s, q)$

### I.1 Radial Compactification $S^1_\infty$ & Four Cardinal Rays of $\Phi_q$

Adjoin the circle at infinity $S^1_\infty = \{\infty e^{i\theta} : \theta \in (-\pi, \pi]\}$ to $\mathbb{C}$ to form the closed radial compactification $\overline{\mathbb{C}}^{\mathrm{rad}} = \mathbb{C} \sqcup S^1_\infty$. Under $A_q(z_1, c)$ ($z_1 \to \infty e^{i\theta}$, fixed $c \in \mathbb{C}_-$), the four cardinal rays exhibit sharply distinct sheet and asymptotic behaviors.

**Theorem I.1 (Radial compactification $S^1_\infty$ & four cardinal rays of Construction A; `[PROVED]`, `[NUMERICAL]` to 15–25 digits).**
*Fix $q \in (0, 1)$, $\alpha = (1-q)/q$, $c_q = q/(1-q)$, and $c \in \mathbb{C}_-$ with $L_c := \Phi_q(c)/(1-q) = c + c_q\operatorname{Log} c$.*

1. **Universal Laurent law for every non-negative-real ray $z_1 = R e^{i\theta}$ ($\theta \in (-\pi, \pi)$, $R \to +\infty$):**
   *Along every ray strictly disjoint from the negative real axis — in particular **real $+\infty + ib$** ($\theta = 0$) and **purely imaginary $a \pm iR$** ($\theta = \pm\pi/2$) — the continuous inverse $A_q^{\mathrm{cont}}(z_1, c)$ stays in $\mathbb{C}_-$ for all large $R$ and has the **exact convergent Laurent asymptotic expansion** (with **ZERO $\ln R$ drift** because the $+c_q\ln R$ in $\Phi_q(z_1)$ and $-c_q\ln R$ in $\Phi_q^{-1}$ cancel identically!):*
   $$A_q^{\mathrm{cont}}(z_1, c) = z_1 + L_c - \frac{c_q L_c}{z_1} + \frac{c_q L_c(2c_q + L_c)}{2\,z_1^2} + O(z_1^{-3}). \tag{I.1}$$
   *Specializing to the cardinal rays:*
   - ***Real $+\infty + ib_1$:*** $A_q^{\mathrm{cont}}(R + ib_1, c) = R + ib_1 + L_c - \dfrac{c_q L_c}{R} + \dfrac{c_q L_c(2c_q + L_c + 2i b_1)}{2R^2} + O(R^{-3})$.
   - ***Purely imaginary $a \pm iR$:*** $A_q^{\mathrm{cont}}(a \pm iR, c) = \pm iR + (a + L_c) \pm i\,\dfrac{c_q L_c}{R} + O(R^{-2})$.

2. **Purely imaginary $a \pm iR$ — Exact Lambert-$W$ sheet spiraling vs. principal-$W_0$ staircase:**
   *Along $z_1 = a + iR$ ($R \to +\infty$, $a \in \mathbb{R}$), $\Phi_q(a + iR) = (1-q)a + q\ln R + i\bigl((1-q)R + \frac{q\pi}{2}\bigr) + O(R^{-1})$ sweeps vertically across infinitely many Lambert-$W$ sheets $W_{k(R)}$:*
   - *The matched sheet index $k(R) = \left\lfloor \frac{\alpha R + \alpha\operatorname{Im} c + \arg c + 3\pi/2}{2\pi} \right\rfloor$ increments by $+1$ with **exact asymptotic period***
     $$\Delta R = \frac{2\pi}{\alpha} = \frac{2\pi q}{1 - q}, \tag{I.2}$$
     *allowing $A_q^{\mathrm{cont}}$ to track $\pm iR + a + L_c$ smoothly.*
   - *By contrast, the **principal-sheet evaluation $A_q^{(0)}(a + iR, c)$** stays trapped in the principal strip $|\operatorname{Im} W_0| < \pi$, collapsing linear imaginary growth to **logarithmic real growth plus a discontinuous periodic sawtooth wave**:*
     $$A_q^{(0)}(a + iR, c) = c_q\left[\ln R + \alpha(a + \operatorname{Re} c) + \ln(\alpha|c|) - \ln\ln R + i\,\operatorname{wrap}_{(-\pi,\pi)}\!\left(\alpha R + \frac{\pi}{2} + \alpha\operatorname{Im} c + \arg c\right)\right] + O\!\left(\frac{\ln\ln R}{\ln R}\right), \tag{I.3}$$
     *jumping discontinuously by $-i\frac{2\pi q}{1-q}(1 + O(1/\ln R))$ at every branch-cut crossing $\alpha R + \frac{\pi}{2} + \alpha\operatorname{Im} c + \arg c \equiv \pi \pmod{2\pi}$.*

3. **Real $-\infty + ib$ ($b \neq 0$) — Exact $-\infty \leftrightarrow 0$ principal-sheet duality & sharp sheet-switching threshold:**
   *Let $z_1 = -R + ib$ ($R \to +\infty$, $b \in \mathbb{R} \setminus \{0\}$, $\sigma := \operatorname{sgn}(b) \in \{+1, -1\}$) and define the **vertical shift** $S(b, c) := (1-q)b + \operatorname{Im}\Phi_q(c)$.*
   - ***Principal-sheet exponential duality ($W_0$):*** *For EVERY $b \in \mathbb{R}$ and $c \in \mathbb{C}_-$,*
     $$A_q^{(0)}(-R + ib, c) = (-R + ib)\,c\,e^{\alpha(-R + ib + c)}\bigl(1 + O(R e^{-\alpha R})\bigr) = R\,|c|\,e^{\alpha\operatorname{Re} c}\,e^{-\alpha R + i(\alpha b + \alpha\operatorname{Im} c + \arg c + \sigma\pi)}\bigl(1 + O(R^{-1})\bigr) \longrightarrow 0 \tag{I.4}$$
     *exponentially fast at rate $R e^{-\alpha R}$. In particular, the approach angle to $0$ is $\theta_0 = \alpha b + \alpha\operatorname{Im} c + \arg c + \pi \pmod{2\pi}$: for $c > 0$, $A_q^{(0)}(-R + ib, c)$ approaches $0^+$ along $\mathbb{R}_{>0}$ when $\alpha b \equiv \pi \pmod{2\pi}$ (e.g. $b = \frac{\pi q}{1-q}$) and approaches $0^-$ along $\mathbb{R}_{<0}$ when $b \to 0^\pm$.*
   - ***Exact sheet-switching threshold of $A_q^{\mathrm{cont}}(-R + ib, c)$ across $\Sigma_q^\pm$:*** *Since $\operatorname{Im}(\Phi_q(-R + ib) + \Phi_q(c)) = \sigma q\pi + S(b, c) - \frac{qb}{R} + O(R^{-2})$ while $\operatorname{Re} w = -(1-q)R + q\ln R + O(1) \to -\infty$:*
     - *If $\sigma\,S(b, c) > 0$ (which holds for ALL $b \neq 0$ whenever $c \in \mathbb{R}_{>0}$): $|\operatorname{Im} w| > q\pi$ stays **outside** the principal strip $\Sigma_q^\pm$ (on sheet $W_\sigma$ for $0 < \sigma S < 2\pi q$), and $A_q^{\mathrm{cont}}(-R + ib, c) = -R + ib + L_c + \frac{c_q L_c}{R} + O(R^{-2}) \to -\infty + i(b + \operatorname{Im} L_c)$.*
     - *If $-2\pi q < \sigma\,S(b, c) \le 0$ (**INCLUDING the exact threshold $S(b, c) = 0$**, where the $-\frac{qb}{R}$ correction pushes $|\operatorname{Im} w| = q\pi - \frac{q|b|}{R} + O(R^{-2}) < q\pi$ strictly inside the principal strip!): $A_q^{\mathrm{cont}}$ **switches sheets onto $W_0$** and collapses exponentially to $0$ via (I.4)!*

*Proof.*
(1) Write $y = A_q^{\mathrm{cont}}(z_1, c) = z_1 + \Delta$. Subtracting $\Phi_q(z_1)$ from $\Phi_q(y) = \Phi_q(z_1) + \Phi_q(c)$ and dividing by $1 - q$ gives the exact implicit equation
$$\Delta + c_q\operatorname{Log}\!\left(1 + \frac{\Delta}{z_1}\right) = L_c.$$
For $|z_1|$ large and $\theta = \arg z_1 \in (-\pi, \pi)$, $y = z_1 + L_c + O(1/z_1)$ has $\arg y = \theta + O(1/|z_1|) \in (-\pi, \pi)$ (strictly inside $\mathbb{C}_-$), and expanding $\operatorname{Log}(1 + \Delta/z_1) = \frac{\Delta}{z_1} - \frac{\Delta^2}{2z_1^2} + O(z_1^{-3})$ recursively yields $\Delta = L_c - \frac{c_q L_c}{z_1} + \frac{c_q L_c(2c_q + L_c)}{2z_1^2} + O(z_1^{-3})$, proving (I.1).

(2) Along $z_1 = a + iR$, $\operatorname{Log}(a + iR) = \ln R + i\frac{\pi}{2} - i\frac{a}{R} + O(R^{-2})$, so $t = \frac{\Phi_q(z_1) + \Phi_q(c)}{q} + \ln\alpha$ has $\operatorname{Im} t = \alpha R + \frac{\pi}{2} + \alpha\operatorname{Im} c + \arg c + O(R^{-1})$. By Lemma 0.1, $k(R)$ jumps by $+1$ whenever $\operatorname{Im} t$ increases by $2\pi$, giving period $\Delta R = 2\pi/\alpha = \frac{2\pi q}{1-q}$. For $A_q^{(0)}$, $\zeta = \alpha e^{w/q} = \alpha (a + iR)c\,e^{\alpha(a + c + iR)}$ has $|\zeta| = \alpha|c|e^{\alpha(a+\operatorname{Re} c)} R(1 + O(R^{-1}))$ and $\arg\zeta = \operatorname{wrap}_{(-\pi,\pi)}(\alpha R + \frac{\pi}{2} + \alpha\operatorname{Im} c + \arg c) + O(R^{-1})$; substituting into the principal-branch expansion $W_0(\zeta) = \operatorname{Log}\zeta - \operatorname{Log}\operatorname{Log}\zeta + O(\frac{\ln\ln|\zeta|}{\ln|\zeta|})$ proves (I.3).

(3) Along $z_1 = -R + ib$ ($b \neq 0$, $\sigma = \operatorname{sgn}(b)$), $\operatorname{Log}(-R + ib) = \ln R + i\sigma\pi - i\frac{b}{R} + O(R^{-2})$. Thus $\zeta = \alpha(-R + ib)c\,e^{\alpha(-R + ib + c)} \to 0$ exponentially as $R \to +\infty$, and $W_0(\zeta) = \zeta + O(\zeta^2)$ yields (I.4) directly. For $A_q^{\mathrm{cont}}$, $\operatorname{Re} t = -\alpha R + \ln(\alpha R) + O(1) \to -\infty$ while $\operatorname{Im} t = \sigma\pi + \frac{S(b, c)}{q} - \frac{b}{R} + O(R^{-2})$. By Lemma 0.1, when $\sigma S(b, c) > 0$, $|\operatorname{Im} t| > \pi$ stays outside $(-\pi, \pi)$ (on sheet $W_\sigma$ for $0 < \sigma S < 2\pi q$), where $W_\sigma(e^t) = t - \ln(-t) + i\sigma\pi + O(\frac{\ln|t|}{|t|})$ recovers $y = z_1 + L_c + O(R^{-1}) \to -\infty$. Conversely, when $-2\pi q < \sigma S(b, c) < 0$ OR at the exact boundary $S(b, c) = 0$ (where $\sigma\operatorname{Im} t = \pi - \frac{|b|}{R} + O(R^{-2}) < \pi$), $t$ lies strictly inside the principal strip $\operatorname{Im} t \in (-\pi, \pi)$ for all sufficiently large $R$, forcing $k(t) = 0$ and exponential collapse to $0$ via (I.4). $\blacksquare$

*(Numerical check in `verify_directional_infinities_6d.py`, Group 1: (I.1) verified to $4.08 \times 10^{-15}$ along $+\infty+ib$ and $9.18 \times 10^{-15}$ along $a+iR$; (I.4) verified to relative error $9.96 \times 10^{-25}$; sheet-switching at $S(b, c) = 0$ verified with $|A_q^{\mathrm{cont}}| = 6.03 \times 10^{-30}$ at $b = b_*$ vs. $-38.19$ at $b = b_* + 0.1$; exact sheet jump $k_2 - k_1 = 29559 - 29558 = 1$ over $\Delta R$.)*

---

### I.2 The Conjugate-Infinity Logarithmic Law & Generalized $(s, q)$ Scale Hierarchy

Pairing opposite imaginary infinities $(a + i b_1 R)$ and $(c - i b_2 R)$ cancels the leading imaginary divergence when $b_1 = b_2$, exposing the subleading logarithmic or algebraic geometry of the generator $\Phi_{s,q}$.

**Theorem I.2 (Conjugate-infinity logarithmic law under Construction A — balanced vs. unbalanced; `[PROVED]`, `[NUMERICAL]`).**
*Fix $q \in (0, 1)$, $\alpha = (1-q)/q$, $c_q = q/(1-q)$, $a, c \in \mathbb{R}$, and $b_1, b_2 > 0$.*

1. **Balanced conjugate infinities ($b_1 = b_2 = b > 0$):** *For all sufficiently large $R > 0$, $\operatorname{Im}(\Phi_q(a + ibR) + \Phi_q(c - ibR)) = \frac{q(c - a)}{bR} + O(R^{-3}) \in (-q\pi, q\pi)$, so $A_q^{\mathrm{cont}}$ and $A_q^{(0)}$ coincide identically (no sheet ambiguity!), and with $L := \ln(bR)$:*
   $$A_q(a + ibR, c - ibR) = 2 c_q L - c_q\ln(2 c_q L) + (a + c) + c_q\,\frac{\ln(2 c_q L) - \alpha(a + c)}{2L} + O\!\left(\frac{(\ln L)^2}{L^2}\right) + i\,\frac{c_q(c - a)}{bR}\left(1 - \frac{1}{2L} + O\!\left(\frac{\ln L}{L^2}\right)\right). \tag{I.5}$$
   *(At $b = 1$, this gives the exact expansion $A_q(a + iR, c - iR) = \frac{2q}{1-q}\ln R - \frac{q}{1-q}\ln(\frac{2q}{1-q}\ln R) + (a + c) + \frac{q}{1-q}\frac{\ln(\frac{2q}{1-q}\ln R) - \frac{1-q}{q}(a+c)}{2\ln R} + O(\frac{(\ln\ln R)^2}{(\ln R)^2})$; when $a = c$, $A_q(a + ibR, a - ibR)$ is strictly real for all $R > 0$.)*

2. **Unbalanced conjugate infinities ($b_1 \neq b_2$, $\Delta b := b_1 - b_2 \neq 0$):** *The linear imaginary terms do not cancel, halving the real $\ln R$ drift coefficient and inducing a universal imaginary phase lag on the matched sheet:*
   $$A_q^{\mathrm{cont}}(a + ib_1 R, c - ib_2 R) = i(b_1 - b_2)R + \frac{q}{1-q}\ln R + (a + c) + \frac{q}{1-q}\ln\!\left(\frac{b_1 b_2}{|b_1 - b_2|}\right) - i\,\frac{\pi q}{2(1-q)}\operatorname{sgn}(b_1 - b_2) + O\!\left(\frac{\ln R}{R}\right), \tag{I.6}$$
   *with Lambert-$W$ sheet-jump period $\Delta R = \frac{2\pi q}{(1-q)|b_1 - b_2|}$ (whereas $A_q^{(0)}$ grows as $\frac{2q}{1-q}\ln R$ with sawtooth imaginary jumps of the same period).*

*Proof.*
Adding $\operatorname{Log}(a + ib_1 R) = \ln(b_1 R) + i\frac{\pi}{2} - i\frac{a}{b_1 R} + O(R^{-2})$ and $\operatorname{Log}(c - ib_2 R) = \ln(b_2 R) - i\frac{\pi}{2} + i\frac{c}{b_2 R} + O(R^{-2})$ cancels $\pm i\frac{\pi}{2}$ identically and yields
$$t = \frac{\Phi_q(a + ib_1 R) + \Phi_q(c - ib_2 R)}{q} + \ln\alpha = i\alpha(b_1 - b_2)R + 2\ln R + \alpha(a + c) + \ln(\alpha b_1 b_2) + \frac{i}{R}\left(\frac{c}{b_2} - \frac{a}{b_1}\right) + O(R^{-2}).$$
(1) When $b_1 = b_2 = b$, $t = 2L + K + i\frac{c-a}{bR} + O(R^{-2})$ where $L = \ln(bR)$ and $K := \alpha(a+c) + \ln\alpha$. Expanding $\omega(t) = t - \ln t + \frac{\ln t}{t} + O(\frac{(\ln t)^2}{t^2})$ using $\ln t = \ln(2L) + \frac{K}{2L} + O(L^{-2})$ gives
$$\omega(t) = 2L - \ln(2L) + K + \frac{\ln(2L) - K}{2L} + O\!\left(\frac{(\ln L)^2}{L^2}\right) + i\frac{c-a}{bR}\left(1 - \frac{1}{2L} + O\!\left(\frac{\ln L}{L^2}\right)\right),$$
since $\omega'(t) = \frac{\omega(t)}{1 + \omega(t)} = 1 - \frac{1}{2L} + O(\frac{\ln L}{L^2})$. Dividing by $\alpha$ and noting $\ln(2L) - \ln\alpha = \ln(2c_q L)$ proves (I.5).

(2) When $\Delta b = b_1 - b_2 \neq 0$, $\operatorname{Log} t = \ln(\alpha|\Delta b|R) + i\frac{\pi}{2}\operatorname{sgn}(\Delta b) + O(\frac{\ln R}{R})$. Subtracting $\operatorname{Log} t$ from $t$ cancels one of the two $\ln R$ terms and $\ln\alpha$, leaving
$$\omega(t) = t - \operatorname{Log} t + O\!\left(\frac{\ln R}{R}\right) = i\alpha\Delta b\,R + \ln R + \alpha(a + c) + \ln\!\left(\frac{b_1 b_2}{|\Delta b|}\right) - i\frac{\pi}{2}\operatorname{sgn}(\Delta b) + O\!\left(\frac{\ln R}{R}\right).$$
Dividing by $\alpha$ proves (I.6). $\blacksquare$

Now pass from $s = 1$ to the **entire rational $(s, q)$ generator surface** (`paper4/sections/surface.tex` Def. 18),
$$\Phi'_{s,q}(z) := \begin{cases} \bigl((1-q) + q z^{-s}\bigr)^{1/s}, & s \neq 0, \\ z^{-q}, & s = 0, \end{cases} \qquad \Phi_{s,q}^{\mathrm{BC}}(z) := \int_1^z \Phi'_{s,q}(t)\,dt, \tag{I.7}$$
where for $|s| > 1$ all branch points of $\Phi'_{s,q}$ lie on the finite circle $|z| = c_q^{1/s}$, so integrating along the real axis from $1$ to $|z| > c_q^{1/s}$ and then along the circular arc to $z$ defines the canonical conjugation-symmetric ($\Phi_{s,q}(\bar z) = \overline{\Phi_{s,q}(z)}$) analytic branch on $\{|z| > c_q^{1/s}\} \setminus (-\infty, 0]$. Sweeping $s$ across all of $\mathbb{R}$ reveals a **5-region scaling hierarchy with a discontinuous jump in the growth exponent at $s = 0^-$**!

**Theorem I.3 (Generalized $(s, q)$ scale hierarchy for $A_{s,q}(a + iR, c - iR)$ across ALL $s \in \mathbb{R}$; `[PROVED]`, `[NUMERICAL]` across 7 slices).**
*Fix $q \in (0, 1)$, $a, c \in \mathbb{R}$, and consider $A_{s,q}(a + iR, c - iR) := \Phi_{s,q}^{-1}(\Phi_{s,q}(a + iR) + \Phi_{s,q}(c - iR))$ in any fixed real gauge $\Phi_{s,q}(z) = \Phi_{s,q}^{\mathrm{BC}}(z) + C_0$ as $R \to +\infty$. Then $A_{s,q}(a + iR, c - iR)$ is asymptotically real and positive, with exact scaling exponent $\gamma(s) := \lim_{R\to\infty} \frac{\ln A_{s,q}(a+iR, c-iR)}{\ln R}$ and exact amplitudes partitioned into **five sharp regimes**:*

1. **Region 1 ($s > 1$ — Bounded constant limit, $\gamma(s) = 0$):**
   *Because $z^{-s}$ is integrable at $\infty$, the asymptote constant $\kappa(s, q) := C_0 - (1-q)^{1/s} + \int_1^\infty (\Phi'_{s,q}(t) - (1-q)^{1/s})\,dt \in \mathbb{R}$ is finite, and*
   $$A_{s,q}(a + iR, c - iR) = A_\infty - \frac{2(1-q)^{1/s} c_q\cos\!\bigl(\frac{(s-1)\pi}{2}\bigr)}{s(s - 1)\,\Phi'_{s,q}(A_\infty)}\,R^{1 - s} + O(R^{-s}), \qquad A_\infty := \Phi_{s,q}^{-1}\!\Bigl((1-q)^{1/s}(a + c) + 2\kappa(s, q)\Bigr). \tag{I.8}$$
   *(At even integers $s = 2, 4, \dots$, $\cos(\frac{(s-1)\pi}{2}) = 0$, accelerating real convergence to $O(R^{-s})$; e.g. at $s = 2$, $\Phi_{2,q}^{\mathrm{BC}}(z) = \sqrt{(1-q)z^2 + q} - \sqrt{q}\operatorname{arsinh}(\frac{\sqrt{q}}{\sqrt{1-q}\,z}) - (1 - \sqrt{q}\operatorname{arsinh}\sqrt{c_q})$ gives $\kappa^{\mathrm{BC}}(2, q) = \sqrt{q}\operatorname{arsinh}\sqrt{c_q} - 1$.)*

2. **Region 2 ($s = 1$, Construction A — Critical logarithmic boundary, $\gamma(1) = 0^+$):**
   $$A_{1,q}(a + iR, c - iR) = \frac{2q}{1-q}\ln R - \frac{q}{1-q}\ln\!\left(\frac{2q}{1-q}\ln R\right) + (a + c) + \frac{2C_0}{1-q} + O\!\left(\frac{\ln\ln R}{\ln R}\right). \tag{I.9}$$

3. **Region 3 ($0 < s < 1$ — Sublinear power law, $\gamma(s) = 1 - s \in (0, 1)$):**
   $$A_{s,q}(a + iR, c - iR) = \frac{2q\,\sin(\pi s/2)}{(1-q)\,s(1-s)}\,R^{1 - s}\,\bigl(1 + O(R^{-\min(s,\, s(1-s))})\bigr), \tag{I.10}$$
   *whose leading amplitude is strictly positive and **completely independent of the gauge constant $C_0$**.*

4. **Region 4 ($s = 0$, Box–Cox — Exact linear scaling, $\gamma(0) = 1$):**
   *With $K_q := 2\sin\frac{\pi q}{2} = 2\cos\frac{(1-q)\pi}{2} > 0$,*
   $$A_{0,q}(a + iR, c - iR) = K_q^{\frac{1}{1-q}}\,R + \frac{(1-q)C_0 - 1}{1-q}\,K_q^{\frac{q}{1-q}}\,R^q + O(1). \tag{I.11}$$
   *(In zero-at-origin gauge $C_0 = \frac{1}{1-q}$, the $R^q$ term vanishes leaving $O(1)$; in Box–Cox gauge $C_0 = 0$, the subleading correction grows as $-\frac{K_q^{q/(1-q)}}{1-q} R^q$!)*

5. **Region 5 ($s = -r < 0$ — Universal quadratic scaling, $\gamma(s) = 2$, DISCONTINUOUS JUMP $+1 \to +2$ AT $s = 0^-$!):**
   *For **EVERY** $s = -r < 0$, $\Phi'_{-r,q}(z) \sim q^{-1/r} z^{-1}$ becomes multiplicative at infinity, so*
   $$A_{-r,q}(a + iR, c - iR) = C_{-r,q}\,R^2\,\bigl(1 + O(R^{-\min(1, r)})\bigr), \qquad C_{-r,q} := \exp\!\left(q^{1/r} C_0 - \frac{1}{r}\int_0^{\alpha} \frac{1 - (1 + u)^{-1/r}}{u}\,du\right), \tag{I.12}$$
   *where $\alpha = (1-q)/q$. In Box–Cox gauge ($C_0 = 0$), $C_{-r,q}^{\mathrm{BC}}$ evaluates in elementary closed form at:*
   $$C_{-1/2, q}^{\mathrm{BC}} = q^2 e^{-2(1-q)}, \qquad C_{-1, q}^{\mathrm{BC}} = q, \qquad C_{-2, q}^{\mathrm{BC}} = \frac{2\sqrt{q}}{1 + \sqrt{q}}, \qquad \lim_{r \to 0^+} C_{-r,q}^{\mathrm{BC}} = 0, \qquad \lim_{r \to +\infty} C_{-r,q}^{\mathrm{BC}} = 1. \tag{I.13}$$

*Proof.*
Let $z_1 = a + iR$ and $z_2 = c - iR$ with $R \to +\infty$.
- **Region 1 ($s > 1$):** On $\{|z| > c_q^{1/s}\} \setminus (-\infty, 0]$, $\Phi'_{s,q}(z) = (1-q)^{1/s}(1 + \frac{c_q}{s}z^{-s} + O(z^{-2s}))$ integrates to $\Phi_{s,q}(z) = (1-q)^{1/s}z + \kappa(s, q) - \frac{(1-q)^{1/s} c_q}{s(s-1)} z^{1-s} + O(z^{1-2s})$. Summing at $z_1, z_2$ cancels $\pm iR$ identically and uses $z_1^{1-s} + z_2^{1-s} = 2\cos(\frac{(s-1)\pi}{2}) R^{1-s} + O(R^{-s})$. Since $s > 0$, $\Phi_{s,q}(\mathbb{R}_{>0}) = \mathbb{R}$, so inverting at $A_\infty$ by Taylor's theorem gives (I.8).
- **Region 2 ($s = 1$):** Immediate from Theorem I.2(1) upon shifting $\Phi_{1,q}$ by $C_0$.
- **Region 3 ($0 < s < 1$):** Integrating $\Phi'_{s,q}(z) = (1-q)^{1/s}(1 + \frac{c_q}{s} z^{-s} + O(z^{-2s}))$ gives $\Phi_{s,q}(z) = (1-q)^{1/s}(z + \frac{c_q}{s(1-s)}z^{1-s}) + O(|z|^{\max(0, 1-2s)}\ln|z|)$. Summing at $z_1, z_2$ cancels $\pm iR$ and leaves $(1-q)^{1/s}\frac{2 c_q\cos((1-s)\pi/2)}{s(1-s)} R^{1-s}(1 + o(1)) \to +\infty$ since $\cos(\frac{(1-s)\pi}{2}) = \sin(\frac{\pi s}{2}) > 0$. Since $\Phi_{s,q}(y) = (1-q)^{1/s} y(1 + O(y^{-s}))$ as $y \to +\infty$, dividing by $(1-q)^{1/s}$ gives (I.10) (with relative error from $y^{-s} \sim R^{-s(1-s)}$ and the next term $R^{-s}$).
- **Region 4 ($s = 0$):** $\Phi_{0,q}(z) = \frac{z^{1-q} - 1}{1-q} + C_0$ gives $A_{0,q}(z_1, z_2) = (z_1^{1-q} + z_2^{1-q} + (1-q)C_0 - 1)^{1/(1-q)}$. Since $z_1^{1-q} + z_2^{1-q} = K_q R^{1-q} + O(R^{-q})$, binomial expansion yields (I.11).
- **Region 5 ($s = -r < 0$):** $\Phi'_{-r,q}(z) = ((1-q) + q z^r)^{-1/r} = q^{-1/r} z^{-1}(1 + \alpha z^{-r})^{-1/r} = q^{-1/r} z^{-1}(1 - \frac{\alpha}{r} z^{-r} + O(z^{-2r}))$. Integrating from $1$ to $z$ gives
  $$\Phi_{-r,q}(z) = q^{-1/r}\operatorname{Log} z + \mu(r, q) + \frac{\alpha q^{-1/r}}{r^2} z^{-r} + O(z^{-2r}),$$
  where $\mu(r, q) := C_0 + \int_1^\infty (\Phi'_{-r,q}(t) - q^{-1/r} t^{-1})\,dt$. Substituting $u = \alpha t^{-r}$ ($\frac{dt}{t} = -\frac{1}{r}\frac{du}{u}$) transforms $q^{1/r}(\mu(r, q) - C_0) = \int_1^\infty ((1 + \alpha t^{-r})^{-1/r} - 1)\frac{dt}{t} = -\frac{1}{r}\int_0^\alpha \frac{1 - (1+u)^{-1/r}}{u}\,du$. Summing $\Phi_{-r,q}(a + iR) + \Phi_{-r,q}(c - iR) = 2q^{-1/r}\ln R + 2\mu(r, q) + O(R^{-\min(1, r)})$ and solving $q^{-1/r}\ln y + \mu(r, q) + O(y^{-r}) = 2q^{-1/r}\ln R + 2\mu(r, q) + O(R^{-\min(1, r)})$ gives $\ln y = 2\ln R + q^{1/r}\mu(r, q) + O(R^{-\min(1, r)})$, proving (I.12). Direct elementary integration at $r \in \{\frac{1}{2}, 1, 2\}$ (and dominated convergence / dilogarithm expansion $q^{1/r}\mu^{\mathrm{BC}} = \operatorname{Li}_2(-\alpha)/r^2 + O(r^{-3}) \to 0$ as $r \to \infty$, resp. $-\frac{1}{r}(\ln(\alpha/r) + \gamma) \to -\infty$ as $r \to 0^+$) yields (I.13). $\blacksquare$

*(Numerical check in `verify_directional_infinities_6d.py`, Group 2: verified across ALL FIVE regions at $s \in \{2, 1, \frac{1}{2}, 0, -\frac{1}{2}, -1, -2\}$: $s = 2$ finite limit $A_\infty = 3.123813989$ matched to $1.19 \times 10^{-8}$; $s = \frac{1}{2}$ slope $0.50042$ & amplitude ratio $0.99957$; $s = 0$ linear+$O(R^q)$ law to $2.58 \times 10^{-8}$; $s = -\frac{1}{2}, -1, -2$ exact $R^2$ amplitudes to $8.5 \times 10^{-5}$ and $7.0 \times 10^{-11}$.)*

---

### I.3 Strip 2 with Complex Infinities: $M_q(a \pm iR, b)$ and $M_q(a, \pm iR)$

**Theorem I.4 (Strip-2 complex infinities in both slots & critical periodic-orbit rank $q_* = \frac{e}{e+1}$; `[PROVED]`, `[NUMERICAL]` to 16–35 digits).**
*Fix $q \in (0, 1)$, $\alpha = (1-q)/q$, $c_q = q/(1-q)$.*

1. **Slot 1 — Imaginary base $M_q(a + iR, b)$ ($a \in \mathbb{R}$, $b \in \mathbb{R} \setminus \{0\}$, $R \to +\infty$):**
   - *Continuous analytic continuation (climbing sheets $W_{k(R)}$ with period $\Delta R = \frac{2\pi q}{(1-q)|b|}$):*
     $$M_q^{\mathrm{cont}}(a + iR, b) = i b R + c_q(b - 1)\ln R + a b - c_q\ln|b| + i\,\frac{\pi c_q}{2}\bigl(b - \operatorname{sgn}(b)\bigr) + O\!\left(\frac{\ln R}{R}\right). \tag{I.14}$$
     *(At $b = 1$, every correction vanishes identically: $M_q^{\mathrm{cont}}(a+iR, 1) = a + iR$; at $b = -1$, inversion drifts logarithmically into the left half-plane: $M_q^{\mathrm{cont}}(a+iR, -1) = -iR - 2c_q\ln R - a + O(\frac{\ln R}{R})$.)*
   - *Principal sheet $M_q^{(0)}(a + iR, b)$:*
     - *For $b > 0$:* logarithmic real staircase $c_q b\ln R + O(1)$ with sawtooth imaginary jumps of period $\frac{2\pi q}{(1-q)b}$.
     - *For $b < 0$:* **algebraic spiral decay to $0$**:
       $$M_q^{(0)}(a + iR, b) = (a + iR)^b e^{\alpha b(a + iR)}\bigl(1 + O(R^{-|b|})\bigr) = e^{\alpha ab}\,R^{-|b|}\,e^{i(\alpha b R + \frac{\pi b}{2})}\bigl(1 + O(R^{-\min(1, |b|)})\bigr) \longrightarrow 0. \tag{I.15}$$

2. **Slot 2 — Purely imaginary exponent/height $M_q(a, \pm iR)$ ($a \in \mathbb{R}_{>0} \setminus \{e_q\}$, $\Phi_0 := \Phi_q(a) \neq 0$):**
   *(At the identity wall $a = e_q$, $M_q(e_q, \pm iR) \equiv e_q$ is stationary.)*
   For $a \neq e_q$, $w = i R \Phi_0$ moves purely vertically along $i\mathbb{R}$, keeping $|\alpha e^{w/q}| \equiv \alpha$ **strictly constant**:
   - ***Principal-sheet exact periodicity & critical rank $q_* = \frac{e}{e+1}$:*** *$R \mapsto M_q^{(0)}(a, iR) = \alpha^{-1}W_0(\alpha e^{i R\Phi_0/q})$ is **strictly periodic** with exact fundamental period*
     $$\Delta R = \frac{2\pi q}{|\Phi_q(a)|}, \tag{I.16}$$
     *and undergoes a sharp geometric phase transition at the **critical rank $q_* := \frac{e}{e + 1} \approx 0.7310585786$** ($\alpha = 1/e$):*
     - *$q > q_*$ ($\alpha < 1/e$):* the circle $|\zeta| = \alpha$ stays inside the disk of holomorphy of $W_0$, so $M_q^{(0)}(a, iR)$ traces a **$C^\infty$ real-analytic simple closed loop** in $\mathbb{C}$ surrounding $0$;
     - *$q = q_*$ ($\alpha = 1/e$):* the orbit passes directly through the Lambert branch point $\zeta = -1/e$ at $R\Phi_0/q \equiv \pi \pmod{2\pi}$, producing a continuous closed loop with a **square-root cusp corner at $M_{q_*}^{(0)} = -e$**;
     - *$q < q_*$ ($\alpha > 1/e$):* the circle crosses the branch cut $(-\infty, -1/e]$, producing a piecewise-analytic periodic orbit with a single jump discontinuity per period $\Delta R$.
   - ***Continuous analytic continuation (periodic-modulo-sheet orbital dynamics):*** *$M_q^{\mathrm{cont}}(a, iR)$ climbs sheets $W_{k(R)}$ with exact period $\Delta R = \frac{2\pi q}{|\Phi_q(a)|}$, satisfying the exact periodic-modulo-sheet invariant $M e^{\alpha M}\big|_{R+\Delta R} = M e^{\alpha M}\big|_R$ and sweeping linearly vertically while drifting logarithmically into the **left half-plane**:*
     $$M_q^{\mathrm{cont}}(a, iR) = i\,\frac{\Phi_q(a)}{1 - q}\,R - \frac{q}{1 - q}\ln\!\left(\frac{|\Phi_q(a)|\,R}{1 - q}\right) - i\,\frac{\pi q}{2(1 - q)}\operatorname{sgn}(\Phi_q(a)) + O\!\left(\frac{\ln R}{R}\right) \qquad (R \to +\infty). \tag{I.17}$$

*Proof.*
(1) Here $t = \frac{b\Phi_q(a + iR)}{q} + \ln\alpha = i\alpha b R + b\ln R + \alpha a b + \ln\alpha + i\frac{\pi b}{2} + O(R^{-1})$. Subtracting $\operatorname{Log} t = \ln(\alpha|b|R) + i\frac{\pi}{2}\operatorname{sgn}(b) + O(\frac{\ln R}{R})$ and dividing by $\alpha$ proves (I.14). For $A^{(0)} = \alpha^{-1}W_0(\zeta)$ with $\zeta = \alpha (a + iR)^b e^{\alpha b(a + iR)}$, $|\zeta| \sim \alpha e^{\alpha ab} R^b$ tends to $+\infty$ for $b > 0$ and to $0$ as $R^{-|b|}$ for $b < 0$, yielding (I.15) from $W_0(\zeta) = \zeta + O(\zeta^2)$.

(2) Since $t = \ln\alpha + i\frac{R\Phi_0}{q}$, $e^t = \alpha e^{i R\Phi_0/q}$ is strictly $2\pi q/|\Phi_0|$-periodic in $R$ on the circle $|\zeta| = \alpha$. Since the principal branch $W_0$ has branch cut $(-\infty, -1/e]$ with square-root branch point at $\zeta = -1/e$ ($W_0(-1/e) = -1 \implies \alpha^{-1}W_0(-1/e) = -e$), the trichotomy $q \gtrless q_*$ follows immediately from $\alpha \lessgtr 1/e \iff \frac{1-q}{q} \lessgtr e^{-1} \iff q \gtrless \frac{e}{e+1}$. For $M_q^{\mathrm{cont}} = \alpha^{-1}\omega(t)$ as $v := R\Phi_0/q \to \pm\infty$, $\omega(\ln\alpha + iv) = iv + \ln\alpha - \ln|v| - i\frac{\pi}{2}\operatorname{sgn}(v) + O(\frac{\ln|v|}{|v|})$; dividing by $\alpha$ and noting $\ln(|v|/\alpha) = \ln(\frac{|\Phi_0| R}{1-q})$ proves (I.17). $\blacksquare$

*(Numerical check in `verify_directional_infinities_6d.py`, Group 3: (I.14) verified for $b = 2, -1, -2$ to $9 \times 10^{-6}$–$8 \times 10^{-5}$; (I.15) to $1.49 \times 10^{-12}$; exact periodicity (I.16) to $1.22 \times 10^{-35}$; cusp $M_{q_*}^{(0)} = -e$ to $5.4 \times 10^{-18}$ (reflecting the $\sqrt{\varepsilon}$ cusp at 35 dps); (I.17) to $1.23 \times 10^{-5}$.)*

---

## Part II — All Boundary Faces of the 6D Master Space $(s, u, q, r, a, b)$ at $\pm\infty$

### II.1 Tropical Elliptic Collapse at $s \to +\infty$ and $s \to -\infty$

Fix a real lattice $\Lambda$ in the positivity chamber $e_1 = \wp(\omega_1;\tau) > 0$ and fix $q \in (0, 1)$. By Theorem IV.1 of [`suqrab_master_space.md`](./suqrab_master_space.md), $\partial_s F_{s,q}(w) = \frac{F_{s,q}(w)}{s^2} D_{\mathrm{KL}}(\mathrm{Bern}(p_{s,q}(w)) \| \mathrm{Bern}(q)) > 0$ for all $w \neq 1$, so $\Phi'_{s,q;\tau}(u)$ increases strictly with $s$ at every $u \in I$ with $\wp(u) \neq 1$.

**Theorem II.1 (Tropical elliptic collapse at $s \to \pm\infty$, exact $O(1/|s|)$ bulk law, Fermi–Dirac corner layer & quantized dilogarithm bump; `[PROVED]`, `[NUMERICAL]` to 36 digits, `[NULL]` for naive exponential convergence).**
*Let $\Lambda$ be a real lattice with $e_1 > 0$, let $q \in (0, 1)$, $c_q = q/(1-q)$, and set $m_q := \min(q, 1-q) \in (0, \frac{1}{2}]$.*

1. **Global two-sided bounds & uniform convergence:** *For every $u \in I = (0, 2\omega_1)$:*
   $$m_q^{1/s}\,\max\bigl(1, \wp(u;\tau)\bigr) \;\le\; \Phi'_{s,q;\,\tau}(u) \;\le\; \max\bigl(1, \wp(u;\tau)\bigr) \qquad (\forall s > 0), \tag{II.1}$$
   $$\min\bigl(1, \wp(u;\tau)\bigr) \;\le\; \Phi'_{s,q;\,\tau}(u) \;\le\; m_q^{-1/|s|}\,\min\bigl(1, \wp(u;\tau)\bigr) \qquad (\forall s < 0). \tag{II.2}$$
   *Consequently, $\Phi'_{s,q;\tau}(u) \uparrow \max(1, \wp(u;\tau))$ uniformly on compact subsets of $I$ as $s \to +\infty$ with error $O(1/s)$, and $\Phi'_{s,q;\tau}(u) \downarrow \min(1, \wp(u;\tau))$ **uniformly on all of $[0, 2\omega_1]$** as $s \to -\infty$ with global error $\le m_q^{-1/|s|} - 1 = O(1/|s|)$ — completely independent of $q \in (0, 1)$!*
   *Moreover, the two tropical elliptic limits satisfy the exact additive and multiplicative duality laws:*
   $$\Phi'_{+\infty;\,\tau}(u) + \Phi'_{-\infty;\,\tau}(u) = 1 + \wp(u;\tau) = 2\,\Phi'_{1, 1/2;\,\tau}(u), \qquad \Phi'_{+\infty;\,\tau}(u)\,\Phi'_{-\infty;\,\tau}(u) = \wp(u;\tau). \tag{II.3}$$

2. **Exact closed-form tropical elliptic generators in Regime I ($e_1 \ge 1$) and Regime II ($0 < e_1 < 1$):**
   - **Regime I ($e_1 \ge 1$, so $\wp(u;\tau) \ge 1$ everywhere on $I$ — Total $q$-collapse):**
     $$\Phi_{+\infty;\,\tau}^{\mathrm{ctr}}(u) = -\bigl(\zeta(u;\tau) - \eta_1\bigr) \quad (\text{pure } q = 1\text{, 2nd-kind}), \qquad \widetilde{\Phi}_{-\infty;\,\tau}(u) = u, \quad 2L_{-\infty}(\tau) = 2\omega_1 \quad (\text{pure } q = 0\text{, 1st-kind}). \tag{II.4}$$
   - **Regime II ($0 < e_1 < 1$, unique threshold $u_1 \in (0, \omega_1)$ with $\wp(u_1;\tau) = 1$):**
     - ***$s \to +\infty$ ($C^1$ piecewise-analytic non-compact $\mathbb{R}$-phase generator):*** *Glues pure 2nd-kind $-\zeta(u)$ on $(0, u_1) \cup (2\omega_1 - u_1, 2\omega_1)$ to pure linear $u - \omega_1$ on $[u_1, 2\omega_1 - u_1]$:*
       $$\Phi_{+\infty;\,\tau}^{\mathrm{ctr}}(u) = \begin{cases} (u_1 - \omega_1) - \bigl(\zeta(u;\tau) - \zeta(u_1;\tau)\bigr), & u \in (0, u_1], \\ u - \omega_1, & u \in [u_1, 2\omega_1 - u_1], \\ (\omega_1 - u_1) - \bigl(\zeta(u;\tau) - 2\eta_1 + \zeta(u_1;\tau)\bigr), & u \in [2\omega_1 - u_1, 2\omega_1), \end{cases} \tag{II.5}$$
       *which is $C^1$ across $u_1$ with a second-derivative jump $\Delta\Phi''_{+\infty}(u_1) = -\wp'(u_1) = +\sqrt{4 - g_2 - g_3} > 0$.*
     - ***$s \to -\infty$ ($C^1$ piecewise-analytic compact $\mathbb{S}^1$-phase generator):*** *Glues pure linear $u$ on $[0, u_1] \cup [2\omega_1 - u_1, 2\omega_1]$ (smooth across $u = 0 \equiv 2\omega_1$!) to $-\zeta(u)$ on $[u_1, 2\omega_1 - u_1]$:*
       $$\widetilde{\Phi}_{-\infty;\,\tau}(u) = \begin{cases} u, & u \in [0, u_1], \\ u_1 + \zeta(u_1;\tau) - \zeta(u;\tau), & u \in [u_1, 2\omega_1 - u_1], \\ u - 2\omega_1 + 2u_1 + 2\bigl(\zeta(u_1;\tau) - \eta_1\bigr), & u \in [2\omega_1 - u_1, 2\omega_1], \end{cases} \tag{II.6}$$
       *inducing a $C^1$ circle diffeomorphism $E_\tau(\mathbb{R})^\circ \xrightarrow{\sim} \mathbb{R}/2L_{-\infty}(\tau)\mathbb{Z}$ with **exact finite circumference***
       $$2L_{-\infty}(\tau) = 2\int_0^{u_1} 1\,du + 2\int_{u_1}^{\omega_1} \wp(u;\tau)\,du = 2u_1 + 2\bigl(\zeta(u_1;\tau) - \eta_1\bigr) \in (2 e_1 \omega_1,\, 2\omega_1). \tag{II.7}$$

3. **Exact $O(1/|s|)$ bulk convergence rate (`[NULL]` for naive exponential convergence away from $u_1$), Fermi–Dirac corner layer & exact dilogarithm $O(1/s^2)$ bump:**
   - ***Exact $\Theta(1/|s|)$ bulk rate (Correction):*** *Because $q^{1/s} = 1 + \frac{\ln q}{s} + O(s^{-2})$ and $(1-q)^{1/s} = 1 + \frac{\ln(1-q)}{s} + O(s^{-2})$ with $\ln q, \ln(1-q) < 0$, $\Phi_{s,q;\tau}(u) - \Phi_{\pm\infty;\tau}(u)$ does **NOT** decay exponentially in $|s|$ away from $u_1$ (`[NULL]`). Instead, on every compact subset of $I$:*
     $$\Phi_{s,q;\,\tau}^{\mathrm{ctr}}(u) - \Phi_{+\infty;\,\tau}^{\mathrm{ctr}}(u) = \frac{1}{s}\int_{\omega_1}^u \Bigl(\mathbf{1}_{\{\wp > 1\}}\wp(t)\ln q + \mathbf{1}_{\{\wp < 1\}}\ln(1-q)\Bigr)\,dt + O(s^{-2}) \qquad (s \to +\infty), \tag{II.8}$$
     $$2L_{-r, q;\,\tau} - 2L_{-\infty}(\tau) = \frac{2}{r}\Bigl(-u_1\ln(1-q) - \bigl(\zeta(u_1;\tau) - \eta_1\bigr)\ln q\Bigr) + O(r^{-2}) \qquad (r = -s \to +\infty,\; \text{Regime II}). \tag{II.9}$$
   - ***Fermi–Dirac boundary layer at $u = u_1$:*** *At $u = u_1$, $\Phi'_{s,q}(u_1) \equiv 1$ and $\Phi''_{s,q}(u_1) \equiv q\,\wp'(u_1)$ for ALL $s \in \mathbb{R}$. In the stretched coordinate $\xi := s(u - u_1)$ (corner width $\Delta u = \frac{1}{|\wp'(u_1)| s} = O(1/s)$), the second derivative converges to the exact **Fermi–Dirac / logistic step function**:*
     $$\Phi''_{s,q;\,\tau}\!\left(u_1 + \frac{\xi}{s}\right) = \frac{q\,e^{\wp'(u_1)\xi}}{(1-q) + q\,e^{\wp'(u_1)\xi}}\,\wp'(u_1) + O(s^{-1}). \tag{II.10}$$
   - ***Exponentially localized corner bump & exact dilogarithm area:*** *Subtracting the exact bulk weight asymptotes $\Phi'^{\mathrm{bulk}}_{s,q}(u) := q^{1/s}\wp(u)\mathbf{1}_{\{\wp > 1\}} + (1-q)^{1/s}\mathbf{1}_{\{\wp < 1\}}$ leaves a strictly positive residual localized exponentially within $|u - u_1| = O(1/s)$ whose integrated area across any fixed neighborhood $[u_1 - \delta, u_1 + \delta]$ obeys the **exact quantized dilogarithm law**:*
     $$\int_{u_1 - \delta}^{u_1 + \delta} \Bigl(\Phi'_{s,q;\,\tau}(u) - \Phi'^{\mathrm{bulk}}_{s,q;\,\tau}(u)\Bigr)\,du = \frac{\frac{\pi^2}{6} + \frac{1}{2}\bigl(\ln c_q\bigr)^2}{|\wp'(u_1)|\,s^2} + O(s^{-3}) \qquad (s \to +\infty). \tag{II.11}$$

*Proof.*
(1) For $s > 0$ and $w \ge 1$: $q w^s < (1-q) + q w^s \le w^s \implies q^{1/s} w < F_{s,q}(w) \le w$. For $0 < w \le 1$: $(1-q) < (1-q) + q w^s \le 1 \implies (1-q)^{1/s} < F_{s,q}(w) \le 1$. Combining gives (II.1); replacing $s$ by $-r$ ($r > 0$) and taking reciprocals gives (II.2). Since $\min(1, \wp) \le 1$ globally on $[0, 2\omega_1]$, (II.2) gives uniform convergence on all of $[0, 2\omega_1]$. Identities (II.3) are immediate from $\max(1, w) + \min(1, w) = 1 + w$ and $\max(1, w)\min(1, w) = w$.

(2) Direct piecewise integration of $\max(1, \wp)$ and $\min(1, \wp)$ using $\zeta' = -\wp$, $\zeta(\omega_1) = \eta_1$, and $\zeta(2\omega_1 - u_1) = 2\eta_1 - \zeta(u_1)$ gives (II.4)–(II.7).

(3) For $w > 1$ and $s \to +\infty$, $F_{s,q}(w) = q^{1/s} w(1 + c_q^{-1} w^{-s})^{1/s} = w + \frac{w\ln q}{s} + O(s^{-2})$ (and similarly $1 + \frac{\ln(1-q)}{s} + O(s^{-2})$ for $w < 1$). By the bounds (II.1)–(II.2), $s|F_{s,q}(w) - \max(1, w)| \le |\ln m_q|\max(1, w)$, so Dominated Convergence yields (II.8)–(II.9). Setting $u = u_1 + \xi/s$ gives $\wp(u)^s = (1 + \wp'(u_1)\xi/s + O(s^{-2}))^s = e^{\wp'(u_1)\xi}(1 + O(s^{-1}))$, substituting into $\Phi''_{s,q}(u) = q\wp^{s-1}((1-q)+q\wp^s)^{1/s - 1}\wp'(u)$ proves (II.10). Finally, for the residual bump (II.11), put $x = s(\wp(u) - 1) \approx -s|\wp'(u_1)|(u - u_1)$ ($du = \frac{dx}{s|\wp'(u_1)|}(1 + O(x/s))$): for $x > 0$ ($\wp > 1$), $F_{s,q} - q^{1/s}\wp = \frac{1}{s}\ln(1 + c_q^{-1}e^{-x}) + O(s^{-2})$; for $x < 0$ ($\wp < 1$), $F_{s,q} - (1-q)^{1/s} = \frac{1}{s}\ln(1 + c_q e^x) + O(s^{-2})$. Integrating over $x \in (-\infty, \infty)$ gives
$$\frac{1}{|\wp'(u_1)| s^2}\left(\int_{-\infty}^0 \ln(1 + c_q e^x)\,dx + \int_0^\infty \ln(1 + c_q^{-1} e^{-x})\,dx\right) = \frac{-\operatorname{Li}_2(-c_q) - \operatorname{Li}_2(-c_q^{-1})}{|\wp'(u_1)| s^2} = \frac{\frac{\pi^2}{6} + \frac{1}{2}(\ln c_q)^2}{|\wp'(u_1)| s^2}$$
by Euler's dilogarithm inversion identity $-\operatorname{Li}_2(-z) - \operatorname{Li}_2(-1/z) = \frac{\pi^2}{6} + \frac{1}{2}(\ln z)^2$ ($z > 0$). $\blacksquare$

*(Numerical check in `verify_directional_infinities_6d.py`, Group 4: Regime I ($\tau = i, \omega_1 = 1, e_1 = 1.7187965$) and Regime II ($\tau = i, \omega_1 = 2, e_1 = 0.4296991, u_1 = 1.020057599$) verify (II.4)–(II.7) to $3.01 \times 10^{-36}$ ($2L_{-\infty} = 3.18911065746$), exact $1/|s|$ coefficients to ratios $0.9986$–$1.0006$, Fermi–Dirac step (II.10) to $1.5 \times 10^{-3}$, and the dilogarithm corner area (II.11) to ratio $0.999488$!)*

---

### II.2 Antipodal Rank Boundary $q \to \pm\infty$ ($\mathbb{RP}^1$ Gluing & Singularity Spectrum)

Because rescaling $\Phi \mapsto \kappa\Phi$ for ANY $\kappa \in \mathbb{R} \setminus \{0\}$ (including negative $\kappa$!) leaves both Strip 1 ($A_\Phi$) and Strip 2 ($M_\Phi$) strictly invariant, sending $q \to +\infty$ and $q \to -\infty$ defines the **antipodal projective boundary** of the rank line.

**Theorem II.2 (Antipodal rank boundary $q \to \pm\infty$ across Construction A and the 6D elliptic surface; `[PROVED]`, `[NUMERICAL]` to 32 digits).**
1. **Construction A ($s = 1$, rational) — Single glued $\mathbb{RP}^1$ antipode & survival of $2[\infty]2 = 4$:**
   *As $q \to \pm\infty$, $\alpha(q) = \frac{1-q}{q} = -1 + \frac{1}{q} \to -1$ from both sides, gluing $q = +\infty$ and $q = -\infty$ into a single projective antipode with finite generator*
   $$\Phi_\infty^{\mathrm{rat}}(x) := \lim_{q \to \pm\infty} \frac{\Phi_q(x)}{q} = -x + \ln x \qquad \bigl((\Phi_\infty^{\mathrm{rat}})'(x) = \tfrac{1 - x}{x}\bigr). \tag{II.12}$$
   *$\Phi_\infty^{\mathrm{rat}}$ attains a strict global maximum $-1$ at the **fold wall $x = 1$**, splitting $(0, \infty) \setminus \{1\}$ into two disjoint branches inverted by $-W_0(-e^w)$ on $(0, 1)$ and $-W_{-1}(-e^w)$ on $(1, \infty)$. Since $\Phi_\infty^{\mathrm{rat}}(a) + \Phi_\infty^{\mathrm{rat}}(b) \le -2 < -1$ everywhere, **BOTH branches carry globally defined, commutative, associative, strictly increasing semigroups without identity**:*
   $$A_\infty^-(a, b) := -W_0\!\bigl(-ab\,e^{-(a+b)}\bigr) \in (0, 1) \quad (a, b \in (0, 1)), \qquad A_\infty^+(a, b) := -W_{-1}\!\bigl(-ab\,e^{-(a+b)}\bigr) \in (1, \infty) \quad (a, b \in (1, \infty)), \tag{II.13}$$
   *with exact images $(0, -W_0(-e^{-2})) \approx (0, 0.158594)$ and $(-W_{-1}(-e^{-2}), \infty) \approx (3.146193, \infty)$. Because $\mathcal{L}_1 = \{a + b = ab\} \subset (1, \infty)^2$ lies entirely inside the upper branch, **the entire degeneracy locus $\mathcal{L}_1$ — including $2[\infty]2 = 4$ — survives identically at $q = \infty$**: $A_\infty^+(a, b) = a + b = ab$ for all $(a, b) \in \mathcal{L}_1$!*

2. **Elliptic $s = 1$ ($E^\natural$) and $s = -1$ ($J_{\tau,p}$) — Regime I smoothness vs. Regime II real contour walls:**
   - ***At $s = 1$:*** $\lim_{q\to\pm\infty} \frac{1}{q}\Phi_{1,q;\tau}^{\mathrm{orig}}(u) = \Phi_{1,\infty;\tau}^{\mathrm{ell}}(u) := -u - \zeta(u;\tau)$ has derivative $\wp(u;\tau) - 1$. In **Regime I ($e_1 \ge 1$)**, $\wp(u) - 1 \ge 0$ everywhere on $I$ (strictly positive for $e_1 > 1$, cubic inflection at $\omega_1$ for $e_1 = 1$), so **NO fold wall forms** and $\Phi_{1,\infty;\tau}^{\mathrm{ell}} : I \xrightarrow{\sim} \mathbb{R}$ remains a global homeomorphism! In **Regime II ($e_1 < 1$)**, symmetric fold walls appear at $u_1$ and $2\omega_1 - u_1$ ($\wp(u_1) = 1$).
   - ***At $s = -1$:*** $\lim_{q\to\pm\infty} (-q)\,\Phi'_{-1,q;\tau}(u) = \widehat{\Phi}'_{-1,\infty;\tau}(u) := \frac{\wp(u;\tau)}{\wp(u;\tau) - 1} = 1 + \frac{1}{\wp(u;\tau) - 1}$ (gluing $q \to \pm\infty$ into a single meromorphic 3rd-kind differential with poles at $\wp^{-1}(1)$). In **Regime I ($e_1 > 1$)**, $\frac{\wp}{\wp - 1} > 1$ stays **smooth and strictly positive on all of $I$**, defining a smooth compact $\mathbb{S}^1$-phase circle group with finite circumference $2L_{-1,\infty}(\tau) = 2\int_0^{\omega_1} \frac{\wp(u)}{\wp(u)-1}\,du < \infty$! In **Regime II ($0 < e_1 < 1$)**, the off-carrier Rosenlicht poles $\pm p$ ($\wp(p) = -c_q \to +1$) collide with the real oval at $u_1$ and $2\omega_1 - u_1$, creating **non-integrable simple poles** right on $I$. (On the rational surface, $\widehat\Phi'_{-1,\infty}^{\mathrm{rat}}(x) = \frac{1}{x - 1}$ integrates to $\ln(x - 1)$, giving shifted multiplication $A_{-1,\infty}(a, b) = ab - a - b + 2$ on $(1, \infty)$.)

3. **General $s \in \mathbb{R}$ antipodal singularity spectrum:**
   - *For $s \in \mathbb{R} \setminus \{0\}$:* normalizing by $|q|^{-1/s}$ yields $\widehat{\Phi}'_{s,+\infty;\tau}(u) = (\wp(u)^s - 1)^{1/s}$ ($q \to +\infty$) and $\widehat{\Phi}'_{s,-\infty;\tau}(u) = (1 - \wp(u)^s)^{1/s}$ ($q \to -\infty$). In Regime I ($e_1 > 1$), $\widehat\Phi'_{s,+\infty}$ ($s > 0$) and $\widehat\Phi'_{s,-\infty}$ ($s < 0$) remain strictly positive and smooth on all of $I$. In Regime II ($0 < e_1 < 1$), an **algebraic singularity of exact order $1/s$** forms right on the contour $\wp(u_1) = 1$:
     - *$s > 0$:* integrable zero / branch point $|u - u_1|^{1/s}$ (changing phase by $e^{\pm i\pi/s}$ across $u_1$);
     - *$-1 \le s < 0$:* non-integrable pole $|u - u_1|^{-1/|s|}$;
     - *$s < -1$:* **integrable singular pole** $|u - u_1|^{-1/|s|}$ ($-1/|s| \in (-1, 0)$).
   - *At $s = 0$ (Box–Cox):* $\Phi'_{0,q;\tau}(u) = \wp(u;\tau)^q$ has an **essential exponential singularity** as $q \to \pm\infty$ (no finite scalar rescaling $|q|^{-1/s}$ exists), collapsing measure onto the extrema of $\wp$.

*Proof.* Immediate from dividing $\Phi_q$ by $q$ (using $A_{\kappa\Phi} = A_\Phi$ for all $\kappa \neq 0$), verifying $\Phi_\infty^{\mathrm{rat}}(ab) = -ab + \ln(ab) = -(a+b) + \ln a + \ln b = \Phi_\infty^{\mathrm{rat}}(a) + \Phi_\infty^{\mathrm{rat}}(b)$ on $\mathcal{L}_1 \subset (1, \infty)^2$ (so $A_\infty^+(a, b) = ab = a + b$ since $ab > 1$ lies on the upper branch $-W_{-1}$), and reading the local Puiseux exponent of $(\pm(\wp(u)^s - 1))^{1/s} \sim (\mp s\wp'(u_1)(u - u_1))^{1/s}$ at $u = u_1$ where $\wp'(u_1) \neq 0$. $\blacksquare$

*(Numerical check in `verify_directional_infinities_6d.py`, Group 5: $A_\infty^+(2, 2) = 4$ and $A_\infty^+(3, \frac{3}{2}) = \frac{9}{2}$ verified to $< 10^{-32}$; projective gluing from $q = \pm 10^{10}$ to $5.15 \times 10^{-11}$; Regime I elliptic $s = -1$ smooth antipodal circumference $2L_{-1,\infty}(i) = 2.98149752$ matched at $q = 10^8$ to $4.89 \times 10^{-8}$.)*

---

### II.3 Rank Boundaries $r \to +\infty$ vs. $r \to -\infty$: Universal Boundedness of the Elliptic Higher-Rung Ladder

In classical arithmetic and rational Construction A (`lean/Hyperops/Groups/RankInfinity.lean`), the $r \to +\infty$ limit undergoes a violent divergence at $a = 2$: by `RankInfinity.no_fixed_point`, for every $a \ge 2$ the base inequality $L_0(m) \ge m + 1$ ($m \ge 1$) forces $x < L_n(x)$ for all $n \ge 0$ and $x \ge 0$, so **no rank has a fixed point** and every orbit explodes to $+\infty$. On a smooth real elliptic curve $E_\tau$, **the boundedness of the real identity branch $I = (0, 2\omega_1)$ completely destroys this explosion!**

**Theorem II.3 (Universal boundedness of the elliptic $r \to +\infty$ ladder & exact 6D $+\infty$ vs. $-\infty$ rank asymmetry; `[PROVED]` + `[NUMERICAL]` to 36 digits).**
*Let $\Lambda$ be a real lattice with $e_1 > 0$ and $\omega_1 > \frac{1}{2}$ (so $1 \in I = (0, 2\omega_1)$), let $(s, q)$ lie in the non-compact $\mathbb{R}$-phase ($s > 0$, or $s = 0$ with $q \in [\frac{1}{2}, 1]$) with any gauge $C \in \mathbb{R}$, and fix any orientation-preserving base $a \in (\max(1, e_C), 2\omega_1)$ (avoiding the repelling separatrix $1 = x_2(a)$ in the bistable window). Let $L_0(x) := \Phi_C^{-1}(x\,\Phi_C(a))$ on $\mathbb{R}$, and suppose $\{L_n : [0, \infty) \to I\}_{n \ge 0}$ is a strictly increasing real-height Abel/Goodstein ladder satisfying*
$$L_n(0) = 1, \qquad L_n(1) = a, \qquad L_{n+1}(y + 1) = L_n\bigl(L_{n+1}(y)\bigr) \qquad (\forall n \ge 0,\; y \ge 0). \tag{II.14}$$
1. **Global boundedness & failure of `RankInfinity.no_fixed_point`:**
   *Because $\Phi_C : (0, 2\omega_1) \xrightarrow{\sim} \mathbb{R}$, $L_0$ maps all of $\mathbb{R}$ bijectively onto the bounded interval $(0, 2\omega_1)$, and maps $[0, 2\omega_1]$ into the strictly compact subinterval $[e_C, U(a)] \Subset (0, 2\omega_1)$, where $U(a) := \Phi_C^{-1}(2\omega_1\Phi_C(a)) < 2\omega_1$. Consequently, the base hypothesis $L_0(m) \ge m + 1$ of `RankInfinity.no_fixed_point` fails for every $m \ge \lceil 2\omega_1 \rceil - 1$, and **every rung $L_n$ stays strictly bounded inside $(0, 2\omega_1)$ for ALL $n \ge 0$ and ALL $a \in (\max(1, e_C), 2\omega_1)$ — EVEN WHEN $a \ge 2$ (for $\omega_1 > 1$) AND ON THE BISTABLE UPPER BRANCH $x_3(a)$ OF THEOREM II.1 (`suqrab_master_space.md`)!***

2. **Monotone strictly decreasing tower of fixed-point ceilings:**
   *For every $n \ge 0$, let $p^{(n)}(a) := \lim_{k \to \infty} L_n^{\circ k}(1) \in (a, 2\omega_1)$ be the least fixed point of $L_n$ above $1$ (which always exists because $L_n^{\circ k}(1)$ is strictly increasing and bounded above by $2\omega_1$, and equals $\lim_{y\to+\infty} L_{n+1}(y)$). Then the ceilings form a **strictly decreasing convergent sequence**:*
   $$2\omega_1 \;>\; U(a) \;\ge\; p^{(0)}(a) \;>\; p^{(1)}(a) \;>\; p^{(2)}(a) \;>\; \cdots \;\downarrow\; p^{(\infty)}(a) \;\ge\; a \;>\; 1. \tag{II.15}$$

3. **Bounded $a \ge 2$ squeeze & rung-crossing theorem (for $\omega_1 > 1$ and $a \in (2, 2\omega_1)$):**
   *By `RankInfinity.trichotomy` ($L_{n+1}(2) = L_n(a)$), $n \mapsto L_n(2)$ is strictly decreasing for $1 < a < 2$, constant at $a = 2$, and **strictly increasing for $a > 2$**. Yet for EVERY $a \in (2, 2\omega_1)$, $L_n(2)$ NEVER explodes to $+\infty$; instead, it is **squeezed strictly below the decreasing ceilings $p^{(n)}(a)$**:*
   $$a \;<\; L_0(2) \;<\; L_1(2) \;<\; L_2(2) \;<\; \cdots \;\uparrow\; c_\infty(a) \;\le\; p^{(\infty)}(a) \;<\; \cdots \;<\; p^{(1)}(a) \;<\; p^{(0)}(a) \;<\; U(a) \;<\; 2\omega_1. \tag{II.16}$$
   *Moreover, for every $n \ge 0$ and $a > 2$, $L_{n+1}(2) > L_n(2)$ while $L_{n+1}(p^{(n+1)}) < p^{(n+1)} = L_{n+1}(p^{(n+1)}) < L_n(p^{(n+1)})$? Wait: check carefully — $L_{n+1}(p^{(n+1)}) = p^{(n+1)} < L_n(p^{(n+1)})$ (since $p^{(n+1)} \in (1, p^{(n)})$ lies strictly below the least fixed point $p^{(n)}$ of $L_n$ above $1$, where $L_n(x) > x$!), so $L_{n+1}$ and $L_n$ **MUST CROSS** at some point $y_n^* \in (2, p^{(n+1)})$! And any non-decreasing pointwise limit $L_\infty = \lim_{n\to\infty} L_n$ satisfying $L_\infty(y+1) = L_\infty(L_\infty(y))$ satisfies $L_\infty(2) = L_\infty(a) = c_\infty(a)$ and solves the Abel equation identically as a **bounded step-capped plateau** $L_\infty(y) \equiv c_\infty(a)$ on $[2, \infty)$ (whenever $p^{(\infty)}(a) = c_\infty(a)$).*

4. **Complete 6D $+\infty$ vs. $-\infty$ rank asymmetry:**

| Operational Phase | $r \to +\infty$ Boundary | $r \to -\infty$ Boundary |
|---|---|---|
| **Rational / Construction A** ($\omega_1 = \infty$) | Sharp explosion at $a = 2$: capped successor $\min(b+1, a)$ on $[1, 2]$ vs. divergence to $+\infty$ for $a > 2$ (`RankInfinity.lean`). | Sharp base-$c$ trichotomy: $\max(a, b)$ ($c > e^{1/e}$), $\max(a, b, e)$ ($c = e^{1/e}$), $\max(a, b, p_2(c))$ ($1 < c < e^{1/e}$, resonant $2^{-n}$ at $c = \sqrt{2}$). |
| **Elliptic Non-Compact $\mathbb{R}$-Phase** ($s > 0$, or $s = 0, q \ge \frac{1}{2}$) | **Universally bounded inside $(0, 2\omega_1)$ for ALL $a \in (e_C, 2\omega_1)$** (even $a > 2$ and bistable upper branch $x_3(a)$!), with decreasing ceilings $p^{(n)} \downarrow p^{(\infty)} < 2\omega_1$. | Transported base-$c$ trichotomy $\max(a, b, \Phi^{-1}(p_2(c)))$ with global uniform rank-$0$ Lipschitz bound $\frac{h\ln 2}{F_{s,q}(e_1)}$ (`suqrab_master_space.md` Thm. III.1). |
| **Elliptic Compact $\mathbb{S}^1$-Phase** ($s < 0$, or $s = 0, q < \frac{1}{2}$) | Attracting fixed point $x_2(a)$ for $a \in (a_{\mathrm{crit}}^+, a_{\mathrm{wrap}})$; quantized degree-$d$ circle endomorphisms & chaotic $\beta$-maps for $a \ge a_{\mathrm{wrap}}$ (Thm. II.5). | **Topologically obstructed / EMPTY** without puncturing $E_\tau(\mathbb{R})^\circ$ (`suqrab_master_space.md` Thm. III.2: every continuous injective $\varphi : \mathbb{S}^1 \to \mathbb{S}^1$ is a homeomorphism). |

*Proof.*
(1) Since $\Phi_C(a) > 0$ and $\Phi_C : (0, 2\omega_1) \xrightarrow{\sim} \mathbb{R}$ is strictly increasing, $L_0(\mathbb{R}) = (0, 2\omega_1)$ and $L_0([0, 2\omega_1]) = [e_C, U(a)]$ with $U(a) = \Phi_C^{-1}(2\omega_1\Phi_C(a)) < 2\omega_1$. By induction on $n$, $L_n(y) < 2\omega_1$ for all $y \ge 0$ (since $L_{n+1}(y) = L_n(L_{n+1}(y - 1)) \in L_n(I) \subset (0, 2\omega_1)$ for $y \ge 1$, and $L_{n+1}(y) \le a < 2\omega_1$ on $[0, 1]$).

(2) Since $L_n(1) = a > 1$ and $L_n$ is strictly increasing and bounded by $2\omega_1$, the orbit $L_n^{\circ k}(1)$ increases strictly and converges to the least fixed point $p^{(n)}(a) \in (a, 2\omega_1)$ of $L_n$ above $1$, and $L_{n+1}(k) = L_n^{\circ k}(1) \uparrow p^{(n)}(a)$, so $L_{n+1}([0, \infty)) = [1, p^{(n)}(a))$. Since $p^{(n+1)}(a)$ is a fixed point of $L_{n+1}$ in $(a, \infty)$, it lies strictly inside the image $[1, p^{(n)}(a))$, proving $p^{(n+1)}(a) < p^{(n)}(a)$ strictly for every $n \ge 0$. Also $p^{(0)}(a) = L_0(p^{(0)}(a)) < L_0(2\omega_1) = U(a) < 2\omega_1$, proving (II.15).

(3) By (II.14), $L_{n+1}(2) = L_n(L_{n+1}(1)) = L_n(a)$. Since $L_n$ is strictly increasing, $a > 2 \implies L_{n+1}(2) = L_n(a) > L_n(2)$. Meanwhile, $2 < p^{(n)}$? Wait: verify $L_n(2) < p^{(n)}$ for $a > 2$! Since $a > 2$, $2 < a < p^{(n)}(a)$, so strict monotonicity of $L_n$ gives $L_n(2) < L_n(p^{(n)}(a)) = p^{(n)}(a)$ for EVERY $n \ge 0$! Together with (II.15), this proves the complete double-sided squeeze (II.16). For the crossing between $L_{n+1}$ and $L_n$ when $a > 2$: at $y = 2$, $L_{n+1}(2) - L_n(2) > 0$; at $y = p^{(n+1)} \in (a, p^{(n)})$, $p^{(n+1)}$ lies strictly below the least fixed point $p^{(n)}$ of $L_n$ above $1$, so $L_n(p^{(n+1)}) > p^{(n+1)} = L_{n+1}(p^{(n+1)})$, hence $L_{n+1}(p^{(n+1)}) - L_n(p^{(n+1)}) < 0$. By the Intermediate Value Theorem, there exists $y_n^* \in (2, p^{(n+1)})$ with $L_{n+1}(y_n^*) = L_n(y_n^*)$. Finally, if $H : [0, \infty) \to [1, c_\infty]$ satisfies $H(0) = 1$, $H(1) = a > 2$, and $H(y) = c_\infty$ for all $y \ge 2$ (with $c_\infty > a > 2$), then $H(y+1) = H(H(y))$ holds identically on $\{0\} \cup [1, \infty)$ (since $H(H(1)) = H(a) = c_\infty = H(2)$ and $H(H(y)) = H(c_\infty) = c_\infty = H(y+1)$ for $y \ge 2$). $\blacksquare$

*(Numerical check in `verify_directional_infinities_6d.py`, Group 6 — exact piecewise Koenigs rungs with Abel equation residual $\le 3.01 \times 10^{-36}$:*
- *Bistable upper branch ($\tau = i, \omega_1 = 1, s = 1, q = 0.5, C = 1.5\,C_{\mathrm{cusp}}, a = 1.6 > a_{\mathrm{high}}$): $p^{(0..3)} = [1.871400,\, 1.818242,\, 1.767396,\, 1.731678]$ strictly decreasing above $a = 1.6$ and below $U(a) < 2$; $L_{0..3}(2) = [1.883509,\, 1.835548,\, 1.786132,\, 1.747856]$ strictly decreasing.*
- ***Above classical explosion threshold ($a = 2.5 > 2$, $\tau = i, \omega_1 = 2, I = (0, 4), C = 0$):*** *$L_{0..4}(2) = [2.933070,\, 3.108272,\, 3.223251,\, 3.281550,\, 3.296636]$ increases strictly while $p^{(0..4)} = [3.333594,\, 3.299492,\, 3.297813,\, 3.297795,\, 3.297795]$ decreases strictly below $U(2.5) = 3.46179 < 4$, **pinching to within $p^{(4)} - L_4(2) = 0.00116$** at $c_\infty(2.5) \approx 3.297795$, with verified crossing $L_1(2) - L_0(2) = +0.1752 > 0$ vs. $L_1(p^{(1)}) - L_0(p^{(1)}) = -0.02641 < 0$!)*

---

### II.4 The Complete 6D Compactified Boundary Polytope $\overline{\mathcal{M}}_6$ & Corner Commutativity Audit

Compactifying each coordinate of $\mathcal{M}_6(\tau) = \{(s, u, q, r, a, b)\}$ (and the modular base $\tau \in \mathcal{M}_{1,1}(\mathbb{R})$) yields a stratified 6D boundary polytope $\overline{\mathcal{M}}_6$ (lifting to 7D $\overline{\mathcal{M}}_7$) with **9 codimension-1 boundary faces**:

| Face | Coordinate Limit | Limiting Geometric / Algebraic Object | Phase / Regularity |
|---|---|---|---|
| $\mathcal{F}_{s = +\infty}$ | $s \to +\infty$ | Tropical max-generator $\Phi'_{+\infty;\tau} = \max(1, \wp)$ (Thm. II.1) | Non-compact $\mathbb{R}$-phase; Regime I $= q=1$, Regime II $C^1$ gluing $-\zeta$ & $u$ at $u_1$ |
| $\mathcal{F}_{s = -\infty}$ | $s \to -\infty$ | Tropical min-generator $\Phi'_{-\infty;\tau} = \min(1, \wp)$ (Thm. II.1) | Compact $\mathbb{S}^1$-phase; Regime I $= q=0$, Regime II $C^1$ circle map, $2L_{-\infty} = 2u_1 + 2(\zeta(u_1)-\eta_1)$ |
| $\mathcal{F}_{q = 0}, \mathcal{F}_{q = 1}$ | $q \to 0^+, 1^-$ | Universal 1st-kind ($u$, $+$) and 2nd-kind ($-\zeta$, $\times$/parallel) endpoints | Independent of $s \in \mathbb{R}$; smooth everywhere |
| $\mathcal{F}_{q = \infty}$ | $q \to \pm\infty$ | Antipodal $\mathbb{RP}^1$ face $(\pm(\wp^s - 1))^{1/s}$ (Thm. II.2) | Smooth in Regime I ($s = \pm 1$); real fold/pole walls at $\wp = 1$ in Regime II; essential at $s = 0$ |
| $\mathcal{F}_{r = +\infty}$ | $r \to +\infty$ | Elliptic bounded ceiling tower $p^{(\infty)}(a) < 2\omega_1$ vs. rational `RankInfinity` explosion (Thm. II.3) | Universally bounded in elliptic $\mathbb{R}$-phase; degree-$d$ / $\beta$-maps in $\mathbb{S}^1$-phase |
| $\mathcal{F}_{r = -\infty}$ | $r \to -\infty$ | Base-$c$ trichotomy $\max(a, b, \Phi^{-1}(p_2(c)))$ (`suqrab_master_space.md` Thm. III.1) | Smooth tropical floor in $\mathbb{R}$-phase; **EMPTY / obstructed** in $\mathbb{S}^1$-phase (Thm. III.2) |
| $\mathcal{F}_{u = 0, 2\omega_1}$ | $u \to 0^+, 2\omega_1^-$ | Carrier endpoints of $I = (0, 2\omega_1)$ | Infinite ends $\pm\infty$ in $\mathbb{R}$-phase; glued smoothly into $O \in E_\tau(\mathbb{R})^\circ$ in $\mathbb{S}^1$-phase |
| $\mathcal{F}_{a,b \in S^1_\infty}$ | $a, b \to \infty e^{i\theta}$ | Radial compactification $S^1_\infty$ on rational face (Thms. I.1–I.4) | Cardinal rays, $-\infty \leftrightarrow 0$ duality, $a\pm iR$ sheet spiraling, 5-region $(s,q)$ conjugate hierarchy |
| $\mathcal{F}_{\tau = i\infty}$ | $\tau \to i\infty$ / nodal | Trigonometric nodal ($\csc^2$), hyperbolic nodal ($\operatorname{csch}^2$), cuspidal ($u^{-2}$) (`elliptic_suq_surface.md` §3) | Hyperbolic nodal 2-torsion wall lands on Paper 4's split-nodal law $\ln z + \frac{cz}{1+z}$; pushes $x_*^+, x_3 \to \infty$ |

**Proposition II.4 (Corner commutativity & anomaly audit of $\overline{\mathcal{M}}_6$; `[PROVED]` + `[NUMERICAL]`).**
*Evaluating iterated limits at the codimension-2 corners of $\overline{\mathcal{M}}_6$ (and $\overline{\mathcal{M}}_7$) yields the exact commutativity classification below:*

| # | Codimension-2 Corner | Commutes? | Exact Iterated Limits & Mechanism |
|---|---|---|---|
| 1 | $(s \to \pm\infty) \cap (\tau \to i\infty)$ (trig./hyp./cusp.) | **YES** | Both orders give $\operatorname{extr}_\pm(1, \wp_{\mathrm{deg}}(u))$ uniformly on compacta; in particular $\lim_{\tau\to i\infty} 2L_{-\infty}(\tau) = 2u_1^{\mathrm{trig}} + \frac{\pi}{\omega_1}\cot\theta_1 - \frac{\pi^2}{6\omega_1^2}(\omega_1 - u_1^{\mathrm{trig}})$ (verified to $6.79 \times 10^{-16}$). |
| 2 | $(q \to +\infty) \cap (q \to -\infty)$ at $s \in \{+1, -1\}$ | **YES** ($\mathbb{RP}^1$ gluing) | Both sides converge to the identical antipodal operation ($-x + \ln x$, $-u - \zeta(u)$, $\frac{\wp}{\wp-1}$), since $A_{-\Phi} = A_\Phi$. |
| 3 | $(s \to +\infty) \cap (q \to 1^-)$ & $(s \to -\infty) \cap (q \to 0^+)$ | **Regime-split** | **Commutes** in Regime I ($e_1 \ge 1$: both give $\wp$, resp. $1$); **FAILS** in Regime II on $\wp < 1$ ($\max(1, \wp) = 1 \neq \wp$; $\min(1, \wp) = \wp \neq 1$). |
| 4 | $(s \to +\infty) \cap (q \to 0^+)$ & $(s \to -\infty) \cap (q \to 1^-)$ | **NO (Anomaly #1)** | $\lim_{q\to 0^+}\lim_{s\to+\infty}\Phi' = \max(1, \wp) \neq 1 = \lim_{s\to+\infty}\lim_{q\to 0^+}\Phi'$ whenever $\wp > 1$ (always near $0^+$!); symmetrically $\min(1, \wp) \neq \wp$ at $(-\infty, 1^-)$. |
| 5 | $(s \to 0^\pm) \cap (R \to +\infty)$ in $A_{s,q}(a+iR, c-iR)$ | **NO (Anomaly #2)** | From $s \to 0^+$: $\lim_{s\to 0^+}\lim_{R\to\infty} R^{s-1} A_{s,q} = \frac{\pi q}{1-q} \neq (2\sin\frac{\pi q}{2})^{1/(1-q)} = \lim_{R\to\infty}\lim_{s\to 0^+} R^{-1} A_{s,q}$ (scale competition $R^s \gtrless c_q$). From $s \to 0^-$: **exponent jump $\gamma(0) = 1 \neq 2 = \gamma(0^-)$**! |
| 6 | $(s \to +\infty) \cap (q \to +\infty)$ | **Regime-split (Anomaly #3)** | Commutes in Regime I ($e_1 > 1$: both give $\wp$); **FAILS** in Regime II on $\wp < 1$ ($q \to +\infty$ first acquires complex phase $e^{i\pi/s}$ across the branch wall $\wp = 1$, vs. real $1$). |
| 7 | $(r \to +\infty) \cap (\omega_1 \to +\infty)$ (hyp. nodal) for $a > 2$ | **NO (Anomaly #4)** | Fixed finite $\omega_1 > 1$: bounded squeeze $c_\infty(a; \omega_1) \le p^{(\infty)}(a; \omega_1) < 2\omega_1$ (Thm. II.3). Taking $\omega_1 \to \infty$ first enters Construction A / Kneser regime where $p^{(0)}$ ceases to exist and $L_n(2) \to +\infty$! |
| 8 | $(r \to -\infty) \cap (s \to 0^-)$ ($q < \frac{1}{2}$) | **NO (Anomaly #5)** | From $s \to 0^+$ ($\mathbb{R}$-phase): global bottom limit $\max(a, b, \Phi^{-1}(p_2(c)))$. Across $s = 0^-$ ($\mathbb{S}^1$-phase): $r < 1$ is topologically obstructed on $E_\tau(\mathbb{R})^\circ$ without puncturing. |
| 9 | $(b_1 \to b_2) \cap (R \to +\infty)$ in $A_q(a+ib_1 R, c-ib_2 R)$ | **NO (Anomaly #6)** | Setting $b_1 = b_2$ first cancels $i(b_1-b_2)R$ and **doubles** the real logarithmic drift coefficient from $\frac{q}{1-q}\ln R$ (I.6) to $\frac{2q}{1-q}\ln R$ (I.5)! |
| 10 | $(a \to e_q) \cap (R \to +\infty)$ in $M_q(a, iR)$ | **NO (Anomaly #7)** | Setting $a = e_q$ first fixes $M_q(e_q, iR) \equiv e_q$; taking $R \to +\infty$ first diverges linearly as $i\frac{\Phi_q(a)}{1-q}R - c_q\ln R$ with diverging period $\Delta R = \frac{2\pi q}{|\Phi_q(a)|} \to \infty$. |

*Proof.* Every row is a direct comparison of the exact iterated limits proved in Theorems I.1–I.4 and II.1–II.3 (together with Theorems 3.1–3.2 of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) and Theorems III.1–III.2 of [`suqrab_master_space.md`](./suqrab_master_space.md)). In particular, for Row 1, the uniform convergence $F_{s,q}(w) \to \operatorname{extr}_\pm(1, w)$ on compacta of $(0, \infty)$ (from (II.1)–(II.2)) and uniform convergence $\wp(u;\tau) \to \wp_{\mathrm{deg}}(u)$ on compacta of $(0, 2\omega_1)$ (and global boundedness $\min(1, \wp) \le 1$ on $[0, 2\omega_1]$) justify interchanging $\lim_{s\to\pm\infty}$ and $\lim_{\tau\to i\infty}$ by the Moore–Osgood theorem. $\blacksquare$

---

## Part III — Open Problems `[OPEN]`

1. **Exact pinch theorem $p^{(\infty)}(a) = c_\infty(a)$ & global hyperbolicity of the elliptic higher-rung ladder (`[OPEN]`):** Theorem II.3 proves $L_n(2) \uparrow c_\infty(a) \le p^{(\infty)}(a) \downarrow$ for every $a \in (2, 2\omega_1)$, and Group 6 shows $p^{(4)} - L_4(2) = 0.00116$ at $\omega_1 = 2, a = 2.5$ with $0 < L_n'(p^{(n)}) < 1$ at every tested rung. Does strict hyperbolicity $0 < L_n'(p^{(n)}) < 1$ hold automatically for ALL $n \ge 1$ on the upper elliptic branch (where $L_0$ is concave on $(\omega_1, 2\omega_1)$), and does the pinch gap vanish identically ($c_\infty(a) = p^{(\infty)}(a)$) for all $a \in (2, 2\omega_1)$ — forcing $L_n(y) \to c_\infty(a)$ uniformly on $[2, \infty)$?
2. **Global complex-plane monodromy of $A_{s,q}(z_1, z_2)$ for irrational $s$ inside $|z| \le c_q^{1/s}$ (`[OPEN]`):** Theorem I.3 analyzes the exterior $|z| > c_q^{1/s}$ where $\Phi_{s,q}$ is branch-free on the slit domain. Inside the branch circle $|z| = c_q^{1/s}$ for $|s| > 1$ (where the Complete Bernstein property fails), how does the dense set of branch points on $|z| = c_q^{1/s}$ (for $s \in \mathbb{R} \setminus \mathbb{Q}$) deform the Wright-$\omega$ slit rays $\Sigma_q$ and sheet-spiraling periods $\Delta R$?
3. **Blow-up resolution of the 7 corner anomalies of $\overline{\mathcal{M}}_6$ (`[OPEN]`):** Proposition II.4 identifies 7 non-commuting codimension-2 corners of $\overline{\mathcal{M}}_6$ (notably $(s \to 0^\pm, R \to \infty)$ via the double-scaling variable $\sigma = s\ln R$, and $(r \to +\infty, \omega_1 \to \infty)$). Does a real Fulton–MacPherson / Melrose corner blow-up of $\overline{\mathcal{M}}_6$ resolve all 7 anomalies into smooth boundary hypersurfaces carrying canonical matching laws?

---

## Appendix: Verification Summary (`scratch/verify_directional_infinities_6d.py`)

All 38 quantitative checks were executed in a single deterministic run of [`scratch/verify_directional_infinities_6d.py`](../scratch/verify_directional_infinities_6d.py) (`mpmath` at 35 dps, capped at 4 CPU threads, wall-clock time **5.55 s**, **38/38 PASS**):
- **Group 1 (7 checks — Part I.1):** $+\infty + ib$ and $a + iR$ Laurent series (I.1) to **$4.08 \times 10^{-15}$** and **$9.18 \times 10^{-15}$**; $-\infty + ib$ $W_0$ exponential duality (I.4) to **$9.96 \times 10^{-25}$** and $0^+$ ray at $b = \pi/\alpha$; exact sheet-switching at $S(b, c) = 0$ ($|A_q^{\mathrm{cont}}| = 6.03 \times 10^{-30}$); exact sheet jump $k_2 - k_1 = 1$ over $\Delta R = \frac{2\pi q}{1-q}$; $W_0$ staircase real growth & imaginary jump.
- **Group 2 (8 checks — Part I.2):** Balanced conjugate $A_q(a+ibR, c-ibR)$ (I.5) through $O(1/(\ln R)^2)$ and $O(1/R)$ imaginary decay; unbalanced (I.6) to **$6.01 \times 10^{-6}$**; **all 5 regions of Theorem I.3** ($s = 2$ finite limit to **$1.19 \times 10^{-8}$**, $s = \frac{1}{2}$ slope $0.50042$ & amplitude ratio $0.99957$, $s = 0$ linear+$O(R^q)$ to **$2.58 \times 10^{-8}$**, $s = -\frac{1}{2}, -1, -2$ quadratic $R^2$ amplitudes to **$8.5 \times 10^{-5}$** and **$7.0 \times 10^{-11}$**).
- **Group 3 (7 checks — Part I.3):** $M_q^{\mathrm{cont}}(a+iR, b)$ ($b = 2, -1, -2$) to **$9 \times 10^{-6}$–$8 \times 10^{-5}$**; $M_q^{(0)}(a+iR, -2)$ $R^{-2}$ decay to **$1.49 \times 10^{-12}$**; exact periodicity (I.16) to **$1.22 \times 10^{-35}$**; critical rank $q_* = \frac{e}{e+1}$ branch point $-e$ to **$5.4 \times 10^{-18}$**; $M_q^{\mathrm{cont}}(a, iR)$ (I.17) to **$1.23 \times 10^{-5}$**.
- **Group 4 (10 checks — Part II.1):** Regime I ($\tau = i, \omega_1 = 1$) and Regime II ($\tau = i, \omega_1 = 2$) tropical limits, exact circumference $2L_{-\infty} = 3.18911065746$ to **$3.01 \times 10^{-36}$**, exact $1/|s|$ bulk coefficients (ratios $0.9986$–$1.0006$), Fermi–Dirac step (II.10), exact dilogarithm $O(1/s^2)$ corner bump area (II.11) (ratio **$0.999488$**), and $(s \to -\infty, \tau \to i\infty)$ commutativity to **$6.79 \times 10^{-16}$**.
- **Group 5 (3 checks — Part II.2):** Rational antipodal $A_\infty^+(2, 2) = 4$ and $A_\infty^+(3, \frac{3}{2}) = \frac{9}{2}$ to **$< 10^{-32}$**; $\mathbb{RP}^1$ gluing from $q = \pm 10^{10}$ to **$5.15 \times 10^{-11}$**; elliptic Regime I $s = -1$ smooth antipodal circumference $2L_{-1,\infty} = 2.98149752$ to **$4.89 \times 10^{-8}$**.
- **Group 6 (3 checks — Part II.3):** Exact piecewise Koenigs higher rungs $L_0 \to L_4$ (Abel residual **$\le 3.01 \times 10^{-36}$**) on both the bistable upper branch ($\omega_1 = 1, a = 1.6$) and above the classical explosion threshold ($\omega_1 = 2, a = 2.5 > 2$), verifying the bounded double-sided squeeze (II.16) to gap $0.00116$ and the rung crossing $L_1 \cap L_0$.
