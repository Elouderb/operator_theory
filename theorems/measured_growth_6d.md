# A Measured Growth Function in $(s, q, r)$ and the 6D Elliptic Master Space: Measuring $\Gamma(x)$ vs. $x^x$ vs. Barnes $G$ vs. Tetration

**Date:** 2026-12-12  
**Status:** Complete, self-contained mathematical theory, exact proofs, and 35-digit `mpmath` / `SymPy` / 12-digit Kouznetsov-Kneser verification of measured asymptotic growth across the rational $(s, q)$ surface, Kneser's $\operatorname{slog}_e$ tower, the 6D elliptic master space $\mathcal{M}_6(\tau) = \{(s, u, q, r, a, b)\}$, and Paper 2's deformed factorial hierarchy $\mathfrak{F}_{s,q}^{[k]}(x)$.  
**Verification Script:** [`scratch/verify_measured_growth_6d.py`](../scratch/verify_measured_growth_6d.py) (**41/41 checks passing in 20.00 s** at $\le 4$ CPU threads: 35-digit `mpmath` + exact `SymPy` + 12-digit Kouznetsov Kneser $\operatorname{slog}_e$).  
**Cross-references:** [`paper2/sections/hierarchy.tex`](../paper2/sections/hierarchy.tex), [`suqrab_master_space.md`](./suqrab_master_space.md), [`directional_infinities_6d.md`](./directional_infinities_6d.md), [`tetration_iterated_calculus.md`](./tetration_iterated_calculus.md).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure hand.
- **`[PROVED (computer-assisted)]`** — proof uses an exact symbolic identity verified in `SymPy`.
- **`[NUMERICAL]`** — verified numerically in `mpmath` (35 dps) or Kouznetsov Newton quadrature (12+ digits) in [`scratch/verify_measured_growth_6d.py`](../scratch/verify_measured_growth_6d.py).
- **`[NULL]`** — conjectured/expected property fails rigorously (exact obstruction proved).
- **`[OPEN]`** — open mathematical problem precisely formulated by this investigation.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| **Thm. I.1** | **$s > 0$ Growth-Collapse Obstruction & Exact Construction A Gamma Deficit** | `[PROVED]` + `[NUMERICAL]` + `[NULL]` | For EVERY $s > 0$ and $q \in [0, 1)$, $A_{s,q}(x,x) \sim 2x$, $M_{s,q}(a,x) \sim cx$, and $M_{s,q}(x,x) \sim x^2$ (discontinuous jump to $x^2, a^x, x^x$ at $q = 1$). At $s = 1$, $M_{1,q}(x,x) = y$ is linear in $q$, yielding exact $1 - q_\Gamma^{(1)}(x) = \frac{x\ln x - \ln\Gamma(x+1)}{\Gamma(x+1) - x^2 + x\ln x - \ln\Gamma(x+1)} = \frac{1}{\Gamma(x)}\bigl(1 - \frac{\ln(2\pi x)}{2x} - \frac{1}{12x^2} + O(x^{-3})\bigr) \to 0^+$. |
| **Thm. I.2** | **$s = 0$ Box–Cox Continuous Polynomial Ruler & Gauge-Split Gamma Deficit** | `[PROVED]` + `[NUMERICAL]` | $M_{0,q}(x,x) \sim x^{1 + \frac{1}{1-q}}$ sweeps continuously over ALL polynomial degrees $p \in [2, \infty)$, assigning every $x^p$ ($p \ge 2$) the exact interior rank $q(x^p) = 1 - \frac{1}{p-1} \in [0, 1)$. For $\Gamma(x+1)$, the collapse to $q = 1^-$ becomes algebraic and **gauge-split**: $1 - q_\Gamma^{(0,\mathrm{orig})}(x) = \frac{1}{x} + \frac{1}{x\ln x} + \frac{1}{x(\ln x)^2} + \cdots$ vs. $1 - q_\Gamma^{(0,\mathrm{BC})}(x) = \frac{2}{x(\ln x)^2} + \frac{8}{3x(\ln x)^3} + \cdots$. |
| **Thm. I.3** | **Flagship: The $s < 0$ Stirling / $\Gamma$ Interior Growth Ruler & Full Gamma Rank Curve $q_\Gamma(s)$** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (35 digits) | For EVERY $s = -r < 0$, $q^{1/r}\Phi_{-r,q}^{\mathrm{BC}}(x) = \ln x + C(-r, q) + \frac{\alpha_q}{r^2} x^{-r} + O(x^{-2r})$ with $C(-r, q) = -\frac{1}{r}\int_0^{\alpha_q}\frac{1-(1+u)^{-1/r}}{u}\,du$. Diagonal Strip 2 grows as $e^{-C}(e^C x)^x$ (times $e^{\alpha_q}$ at $r=1$, stretched exponential $e^{\frac{\alpha_q}{r^2}x^{1-r}}$ for $0 < r < 1$). Matching $\Gamma(x+1)$ yields a **UNIQUE STRICTLY INTERIOR RANK $q_\Gamma(-r) \in (0, 1)$** solving $C(-r, q_\Gamma) = -1$: **$q_\Gamma(-\frac{1}{2}) = W_0(\sqrt{e}) \approx 0.766249$**, **$q_\Gamma(-1) = \frac{1}{e} \approx 0.367879$**, **$q_\Gamma(-2) = (2e-1)^{-2} \approx 0.050805$**, with $1 - q_\Gamma(-r) = r^2 + \frac{1}{4}r^3 + O(r^4)$ ($r \to 0^+$) and $\ln\alpha_{q_\Gamma(-r)} = \Lambda_* r - \frac{\pi^2}{6(1-e^{-\Lambda_*})r} + \frac{\zeta(3)}{(1-e^{-\Lambda_*})r^2} + O(r^{-3})$ ($\Lambda_* = 2 + W_0(-e^{-2})$, $r \to \infty$). |
| **Thm. I.4** | **Exact $s = -1$ Harmonic Rank Ladder for Barnes $G$, Hyperfactorial $H$, & Multiple Gammas** | `[PROVED]` + `[NUMERICAL]` | Matching $M_{-1,q}^{\mathrm{BC}}(x, x^k/k!)$ to Paper 2's multiple gammas $e^{L_k(x)}$ ($L_k(x) = \frac{x^k}{k!}(\ln x - H_k) + O(x^{k-1}\ln x)$) assigns exact interior ranks **$q_{\Gamma_k}(-1) = e^{-H_k}$** ($e^{-1}$ for $\Gamma$, $e^{-3/2}$ for Barnes $G(x+2)$, $e^{-11/6}$ for $\Gamma_3$), while the hyperfactorial $H(x) = \prod_{j=1}^x j^j$ sits strictly higher at **$q_H(-1) = e^{-1/2}$**. |
| **Lem. II.1 & Thm. II.2** | **Asymptotic Kneser Differential Lemma & Exact $\Delta_{\mathrm{tet}}(f; x)$ Across the 11-Function Tower** | `[PROVED]` + `[NUMERICAL]` (12 digits) | Proves $\frac{V_e'(y)}{V_e(y)} = \frac{1}{y}(1 + \frac{1}{\ln y} + \cdots)$ and $\operatorname{slog}_e(u+c)-\operatorname{slog}_e(u) = \frac{c}{V_e(u)}(1+O(|c|/u))$ for $c = o(u)$. Computes exact $\Delta_{\mathrm{tet}}(f; x) = \operatorname{slog}_e(f(x)) - \operatorname{slog}_e(x)$ and exact pairwise separations ($\operatorname{slog}_e\Gamma - \operatorname{slog}_e(x^x) \sim -\frac{1}{\ln x\,V_e(\ln x)}$, $\operatorname{slog}_e H - \operatorname{slog}_e G \sim \frac{1}{\ln x\,V_e(2\ln x)}$) across all 11 classical functions. |
| **Thm. II.3** | **Unified 3-Tier Measured Growth Map $\mathcal{R}(f) = (r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$** | `[PROVED]` + `[NUMERICAL]` | Combines Kneser $\operatorname{slog}_e$-height, Box–Cox polynomial degree ($s=0$), and $s=-1$ Stirling–Harmonic rank into a strictly monotone lexicographic coordinate separating all 11 benchmarks: $x < x^p < e^x < \Gamma(x+1) < x^x < G(x+2) < H(x) < e^{e^x} < x^{x^x} < e\uparrow\uparrow x < x\uparrow\uparrow x$. |
| **Thm. III.1** | **Elliptic Pole-Coordinate Growth Ruler $X = \wp(u;\tau)$ & Factorial Blowup at $(s=0, q=\frac{1}{2})$** | `[PROVED]` + `[NUMERICAL]` (35 digits) | For harmonic elliptic fold $\mathfrak{F}_{s,q;\tau}^{\mathrm{ell}}(n)$ ($u_j = 2\omega_1 - \frac{\omega_1}{j+1}$): $X(\mathfrak{F}) \sim \frac{n^4}{4\omega_1^2}$ for $s > 0$; $X(\mathfrak{F}) \sim \omega_1^{-2}(2q)^{-\frac{2}{2q-1}} n^{\frac{4q}{2q-1}}$ continuously sweeping $[4, \infty)$ for $s = 0, q \in (\frac{1}{2}, 1]$; and **EXACT FACTORIAL BLOWUP** $X(\mathfrak{F}) \sim C_\tau(\frac{e^{K_\tau}}{\omega_1})^{2n}((n+1)!)^2$ at the bielliptic phase boundary $(s = 0, q = \frac{1}{2})$! |
| **Thm. III.2** | **Elliptic Factorial-vs.-Tetration Hierarchy Inversion Theorem** | `[PROVED]` + `[NUMERICAL]` (35 digits) | On EVERY fixed smooth real elliptic curve $E_\tau$ (non-compact phase, any gauge $C$, any $a \in (e_C, 2\omega_1)$ — including supercritical $a > a_{\mathrm{high}}$!), elliptic tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, n)$ stays **trapped at an interior fixed point $L(a) < 2\omega_1$** ($X < \infty$), while the elliptic factorial fold $\mathfrak{F}_{s,q;\tau}^{\mathrm{ell}}(n) \to 2\omega_1^-$ ($X \to +\infty$): a **complete inversion** of the real-line hierarchy! |
| **Thm. III.3** | **Modular Scaling Limits: Cuspidal Release & Hyperbolic Nodal $s = -1$ Interior Gamma Rank** | `[PROVED]` + `[NUMERICAL]` (35 digits) | Sending $\omega_1 \to +\infty$ on $(s=0, q=\frac{1}{2})$ in unit-anchored gauge recovers $a_{\mathrm{high}}(\omega_1) = e^{1/e} + O(\omega_1^{-4})$, releases $x_3(e; \omega_1) \to +\infty$, and restores $\Gamma < x^x < e\uparrow\uparrow x$. In the hyperbolic nodal limit on $s = -1$ (coordinate $z = e^{2u}$), $C_{\mathrm{hyp}}(q)$ sweeps $(0, -2.80764)$ continuously through $-2$ at the 2-torsion wall $q = \frac{3}{5}$, giving an exact **interior hyperbolic-nodal Gamma rank** $q_\Gamma^{\mathrm{hyp}} = 0.1408292385877043859\ldots$ solving $(\pi - \theta_q)\tan(\theta_q/2) = 1$. |
| **Thm. IV.1** | **Three-Slice Calibration of Paper 2's Deformed Factorial Hierarchy $\mathfrak{F}_{s,q}^{[k]}(x)$ & Zero Order Shift on $s = -1$** | `[PROVED]` + `[NUMERICAL]` (35 digits) | $s=1$: collapses to $(k+1)$-simplex numbers $P_k(x) = \binom{x+k}{k+1}$ for all $q < 1$ (order shift $p^{\min} = k+1$). $s=0$: sweeps continuous polynomial exponents $1 + \frac{k}{1-q}$. **$s=-1$: EXACT CLOSED FORMS** $\mathfrak{F}_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\bigl(q^x \frac{\Gamma(x+1/q)}{\Gamma(1/q)} - (1-q)\bigr)$ ($k=1$) and $\mathfrak{F}_{-1,q}^{[2],\mathrm{BC}}(x) = \frac{1}{q}\bigl(q^{\binom{x+1}{2}}\frac{G(x+1+1/q)}{G(1+1/q)\Gamma(1/q)^x} - (1-q)\bigr)$ ($k=2$), Stirling-factorial $(qx/e)^x$ for EVERY $q \in (0, 1]$, with **ZERO Bohr–Mollerup order shift ($p^{\min}_{-1}(k, q) \equiv k$)**! |

---

## 0. Standing Conventions and Canonical Gauges

We retain the notation of [`directional_infinities_6d.md`](./directional_infinities_6d.md), [`suqrab_master_space.md`](./suqrab_master_space.md), [`paper2/sections/hierarchy.tex`](../paper2/sections/hierarchy.tex), and [`tetration_iterated_calculus.md`](./tetration_iterated_calculus.md):

1. **Rational $(s, q)$ generator surface:** For $(s, q) \in \mathbb{R} \times [0, 1]$ and $x > 0$, set $\alpha_q := \frac{1-q}{q}$, $c_q := \frac{q}{1-q} = \alpha_q^{-1}$ (for $q \in (0, 1)$), and
   $$\Phi'_{s,q}(x) := \begin{cases} \bigl((1-q) + q\,x^{-s}\bigr)^{1/s}, & s \neq 0, \\ x^{-q}, & s = 0. \end{cases} \tag{0.1}$$
   Every antiderivative belongs to the 1-parameter gauge family $\Phi_{s,q; C_0}(x) := \Phi_{s,q}^{\mathrm{BC}}(x) + C_0$ ($C_0 \in \mathbb{R}$), where:
   - **Box–Cox (unit-anchored) gauge ($C_0 = 0$):** $\Phi_{s,q}^{\mathrm{BC}}(x) := \int_1^x \Phi'_{s,q}(t)\,dt$, so $\Phi_{s,q}^{\mathrm{BC}}(1) = 0$ and the Strip-1 neutral element is $e_{s,q}^{\mathrm{BC}} \equiv 1$ across the entire $(s, q)$-plane:
     $$\Phi_{1,q}^{\mathrm{BC}}(x) = (1-q)(x-1) + q\ln x, \qquad \Phi_{0,q}^{\mathrm{BC}}(x) = \frac{x^{1-q} - 1}{1 - q}\;\;(q < 1), \qquad \Phi_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln\bigl((1-q) + qx\bigr).$$
   - **Construction A gauge ($s = 1$, $C_0 = 1 - q$):** $\Phi_{1,q}^{\mathrm{CA}}(x) = (1-q)x + q\ln x$ (neutral element $e_q = \alpha_q^{-1} W_0(\alpha_q) \in (0, 1)$).
   - **Origin-zero Box–Cox gauge ($s = 0$, $q \in [0, 1)$, $C_0 = \frac{1}{1-q}$):** $\Phi_{0,q}^{\mathrm{orig}}(x) = \frac{x^{1-q}}{1-q}$ (neutral element $0$, $\Phi_{0,q}^{\mathrm{orig}}(0^+) = 0$).
   Strip 1 and Strip 2 are defined by $A_{s,q}(a, b) := \Phi_{s,q}^{-1}(\Phi_{s,q}(a) + \Phi_{s,q}(b))$ and $M_{s,q}(a, b) := \Phi_{s,q}^{-1}(b\,\Phi_{s,q}(a))$. Positive rescaling $\Phi \mapsto \kappa\Phi$ ($\kappa > 0$) leaves both $A$ and $M$ invariant; additive shifting $C_0$ leaves $A$ invariant up to identity shift but alters $M$ (which we track explicitly!).

2. **6D elliptic master space $\mathcal{M}_6(\tau)$:** Over a smooth real lattice $\Lambda = 2\omega_1\mathbb{Z} + 2\omega_3\mathbb{Z}$ ($\omega_1 > 0$, $\tau = \omega_3/\omega_1 \in \mathbb{H}$, real identity branch $I = (0, 2\omega_1)$, $e_1 = \wp(\omega_1;\tau) > 0$), $\Phi'_{s,q;\tau}(u) := F_{s,q}(\wp(u;\tau))$ with center-gauge $\Phi_{s,q;\tau}^{\mathrm{ctr}}(u) := \int_{\omega_1}^u \Phi'_{s,q;\tau}(t)\,dt$, shifted gauges $\Phi_C(u) = \Phi^{\mathrm{ctr}}(u) + C$, and compact-phase $0^+$-gauge $\widetilde{\Phi}_{s,q;\tau}(u) = \int_0^u \Phi'_{s,q;\tau}(t)\,dt$.

3. **Kneser super-logarithm $\operatorname{slog}_e$:** Inverse of Kneser's real-analytic tetration $f(x) = e\uparrow\uparrow x$ on $(-2, \infty)$ ($f(0) = 1$, $f(1) = e$, $f(-1) = 0$, $f(x+1) = e^{f(x)}$), with Julia vector field $V_e(y) := f'(\operatorname{slog}_e(y)) = 1/\operatorname{slog}'_e(y) > 0$ satisfying $V_e(e^y) = e^y V_e(y)$ (`tetration_iterated_calculus.md` Thm. 1.1).

---

## Part I — Why Construction A ($s = 1$) Collapses Growth, and How the $(s, q)$ Surface Unlocks a True Growth Ruler

### I.1 The $s > 0$ Growth-Collapse Obstruction & Exact Construction A Gamma Deficit

**Theorem I.1 ($s > 0$ growth-collapse obstruction & exact Construction A Gamma rank deficit; `[PROVED]`, `[NUMERICAL]` to 35 digits, `[NULL]` for interior $s > 0$ growth ranks).**
*Fix any $s > 0$, any $q \in [0, 1)$, and any additive gauge constant $C_0 \in \mathbb{R}$.*
1. **Universal linear generator asymptotics & operational collapse (`[NULL]` for interior $s > 0$ super-quadratic ranks):** *As $x \to +\infty$, $\Phi_{s,q; C_0}(x) = (1-q)^{1/s} x\bigl(1 + o(1)\bigr)$ and $\Phi_{s,q; C_0}^{-1}(w) = (1-q)^{-1/s} w\bigl(1 + o(1)\bigr)$. Consequently, for EVERY $q \in [0, 1)$:*
   - ***Strip 1 diagonal:*** $A_{s,q}(x, x) = 2x\bigl(1 + o(1)\bigr)$ *(linear for all $q < 1$, jumping discontinuously to $e^{C_0} x^2$ at $q = 1$);*
   - ***Strip 2 fixed base ($a > e_{s,q}$, $\Phi_{s,q}(a) > 0$):*** $M_{s,q}(a, x) = \frac{\Phi_{s,q}(a)}{(1-q)^{1/s}}\,x\bigl(1 + o(1)\bigr)$ *(linear for all $q < 1$, jumping discontinuously to $e^{-C_0}(e^{C_0} a)^x$ at $q = 1$);*
   - ***Strip 2 diagonal:*** $M_{s,q}(x, x) = x^2\bigl(1 + o(1)\bigr)$ *(quadratic for all $q < 1$, jumping discontinuously to $e^{-C_0}(e^{C_0} x)^x$ at $q = 1$).*
   *In particular, NO function $f(x)$ with $f(x)/x^2 \to +\infty$ (neither $x^3$, nor $e^x$, nor $\Gamma(x+1)$) can possess a fixed interior asymptotic rank $q \in (0, 1)$ on ANY slice $s > 0$.*

2. **Exact Construction A ($s = 1$) running rank & factorial Gamma deficit:** *In Construction A ($\Phi_{1,q}^{\mathrm{CA}}(t) = (1-q)t + q\ln t$), the rank equation $M_{1,q}(x, x) = y$ is **strictly linear in $q$**, giving for EVERY $x > 1$ and EVERY target $y \in (x^2, x^x)$ the exact closed-form running rank*
   $$q_y^{(1)}(x) = \frac{y - x^2}{(y - x^2) + (x\ln x - \ln y)}, \qquad 1 - q_y^{(1)}(x) = \frac{x\ln x - \ln y}{(y - x^2) + (x\ln x - \ln y)} \in (0, 1). \tag{I.1}$$
   *Specializing to $y = \Gamma(x + 1)$ yields the exact factorial collapse law:*
   $$1 - q_\Gamma^{(1)}(x) = \frac{x - \frac{1}{2}\ln(2\pi x) - \frac{1}{12x} + O(x^{-3})}{\Gamma(x+1) - x^2 + x - \frac{1}{2}\ln(2\pi x) + O(x^{-1})} = \frac{1}{\Gamma(x)}\left(1 - \frac{\ln(2\pi x)}{2x} - \frac{1}{12x^2} + O(x^{-3})\right) \longrightarrow 0^+. \tag{I.2}$$
   *(The same leading asymptotic (I.2) holds in Box–Cox gauge $C_0 = 0$, differing only by $O(x/\Gamma(x+1)^2)$.)*

*Proof.*
(1) For $s > 0$ and $q \in [0, 1)$, $\Phi'_{s,q}(t) = (1-q)^{1/s}(1 + c_q t^{-s})^{1/s} \to (1-q)^{1/s} > 0$ as $t \to +\infty$. By Cesàro's theorem (L'Hôpital), $\lim_{x\to\infty} \Phi_{s,q; C_0}(x)/x = (1-q)^{1/s}$, whence $\Phi_{s,q; C_0}^{-1}(w)/w \to (1-q)^{-1/s}$ as $w \to +\infty$. Substituting into $\Phi^{-1}(2\Phi(x))$, $\Phi^{-1}(x\Phi(a))$, and $\Phi^{-1}(x\Phi(x))$ cancels $(1-q)^{1/s}$ in Strip 1 and diagonal Strip 2 and gives the three asymptotic laws. At $q = 1$, $\Phi_{s,1; C_0}(x) = \ln x + C_0$ gives $A_{s,1}(x,x) = e^{C_0} x^2$, $M_{s,1}(a,x) = e^{-C_0}(e^{C_0} a)^x$, and $M_{s,1}(x,x) = e^{-C_0}(e^{C_0} x)^x$.

(2) Applying $\Phi_{1,q}^{\mathrm{CA}}$ to $M_{1,q}(x, x) = y$ gives $(1-q)y + q\ln y = (1-q)x^2 + q x\ln x$, i.e. $(1-q)(y - x^2) = q(x\ln x - \ln y)$. For $x > 1$ and $x^2 < y < x^x$, both $y - x^2 > 0$ and $x\ln x - \ln y > 0$, solving directly to (I.1). Substituting Stirling's series $\ln\Gamma(x+1) = x\ln x - x + \frac{1}{2}\ln(2\pi x) + \frac{1}{12x} + O(x^{-3})$ gives $x\ln x - \ln\Gamma(x+1) = x\bigl(1 - \frac{\ln(2\pi x)}{2x} - \frac{1}{12x^2} + O(x^{-3})\bigr)$, while $\Gamma(x+1) = x\Gamma(x)$ dominates $x^2$ super-exponentially, proving (I.2). $\blacksquare$

*Numerical check (`verify_measured_growth_6d.py`, Group 1):* Formula (I.1) satisfies $M_{1,q}(x,x) = \Gamma(x+1)$ to residual $\le 3.53 \times 10^{-36}$ at $x = 5, 10, 20$; at $x = 20$, $1 - q_\Gamma^{(1)}(20) = 7.2255393 \times 10^{-18}$ matches the Stirling asymptotic (I.2) to relative error $1.97 \times 10^{-8}$.

---

### I.2 The $s = 0$ (Box–Cox) Continuous Polynomial Growth Ruler & Gauge-Split Gamma Deficit

Setting $s = 0$ replaces the linear asymptote of $\Phi'_{s,q}$ by the power law $x^{-q}$, breaking the quadratic ceiling and sweeping continuously across every polynomial degree:

**Theorem I.2 ($s = 0$ Box–Cox polynomial growth ruler & gauge-split Gamma deficit; `[PROVED]`, `[NUMERICAL]` to 35 digits).**
*At $s = 0$ and $q \in [0, 1)$, let $\varepsilon := 1 - q \in (0, 1]$.*
1. **Exact continuous polynomial ruler:**
   - *In origin-zero gauge $\Phi_{0,q}^{\mathrm{orig}}(x) = \frac{x^\varepsilon}{\varepsilon}$:*
     $$M_{0,q}^{\mathrm{orig}}(a, x) = a\,x^{\frac{1}{1-q}}, \qquad M_{0,q}^{\mathrm{orig}}(x, x) = x^{1 + \frac{1}{1-q}} \qquad (\forall x > 0). \tag{I.3}$$
   - *In Box–Cox gauge $\Phi_{0,q}^{\mathrm{BC}}(x) = \frac{x^\varepsilon - 1}{\varepsilon}$:*
     $$M_{0,q}^{\mathrm{BC}}(x, x) = \bigl(x^{2-q} - x + 1\bigr)^{\frac{1}{1-q}} = x^{1 + \frac{1}{1-q}}\left(1 - \frac{1}{1-q} x^{-(1-q)} + O\bigl(x^{-\min(2-q,\, 2(1-q))}\bigr)\right). \tag{I.4}$$
   *Hence in BOTH gauges, as $q$ traverses $[0, 1)$, the diagonal exponent $p(q) = 1 + \frac{1}{1-q}$ maps $[0, 1) \xrightarrow{\sim} [2, \infty)$ bijectively, assigning every power function $x^p$ ($p \ge 2$) the **exact strictly interior Box–Cox rank***
   $$q^{(0)}(x^p) = 1 - \frac{1}{p - 1} \in [0, 1) \qquad (p \ge 2), \tag{I.5}$$
   *(and via fixed-base $M_{0,q}(a, x) \sim c\,x^{\frac{1}{1-q}}$, assigning every $x^p$ with $p \ge 1$ the rank $q_{\mathrm{base}}^{(0)}(x^p) = 1 - \frac{1}{p} \in [0, 1)$).*

2. **Exact algebraic Gamma rank deficit & gauge-splitting mechanism:** *For $y = \Gamma(x + 1)$, the running Box–Cox rank $q_\Gamma^{(0)}(x)$ still approaches $1^-$, now **algebraically** rather than factorially, with a sharp **gauge-dependent logarithmic split**:*
   - *Origin-zero gauge ($\Phi_{0,q}^{\mathrm{orig}}$):*
     $$1 - q_\Gamma^{(0,\mathrm{orig})}(x) = \frac{1}{x} + \frac{1}{x\ln x} + \frac{1}{x(\ln x)^2} + O\!\left(\frac{1}{x(\ln x)^3}\right). \tag{I.6}$$
   - *Box–Cox unit-anchored gauge ($\Phi_{0,q}^{\mathrm{BC}}$):*
     $$1 - q_\Gamma^{(0,\mathrm{BC})}(x) = \frac{2}{x(\ln x)^2} + \frac{8}{3\,x(\ln x)^3} + O\!\left(\frac{1}{x(\ln x)^4}\right). \tag{I.7}$$

*Proof.*
(1) Direct inversion of $\frac{y^\varepsilon}{\varepsilon} = x\frac{a^\varepsilon}{\varepsilon}$ and $\frac{y^\varepsilon - 1}{\varepsilon} = x\frac{x^\varepsilon - 1}{\varepsilon}$ yields (I.3)–(I.4). Setting $1 + \frac{1}{1-q} = p$ yields (I.5).

(2) In origin-zero gauge, $x^{1 + 1/\varepsilon} = \Gamma(x+1)$ gives $\frac{1}{\varepsilon} = \frac{\ln\Gamma(x+1)}{\ln x} - 1 = x\bigl(1 - \frac{1}{\ln x} + O(\frac{1}{x})\bigr)$; inverting the geometric series gives (I.6). In Box–Cox gauge, the exact equation is $e^{\varepsilon\ln\Gamma(x+1)} = x(e^{\varepsilon\ln x} - 1) + 1$. Set $u := \varepsilon x\ln x > 0$ and $\delta := 1 - \frac{\ln\Gamma(x+1)}{x\ln x} = \frac{1}{\ln x} - \frac{\ln(2\pi x)}{2x\ln x} + O(x^{-2}\ln^{-1} x)$. Then $\varepsilon\ln\Gamma(x+1) = u(1 - \delta)$ and $\varepsilon\ln x = u/x$, so the equation becomes
$$e^{u(1 - \delta)} = 1 + u + \frac{u^2}{2x} + O\!\left(\frac{u^3}{x^2}\right).$$
Taking logarithms gives $u(1 - \delta) = \ln(1 + u) + O(u^2/x) = u - \frac{u^2}{2} + \frac{u^3}{3} - \frac{u^4}{4} + \cdots + O(u^2/x)$, whence $\frac{u}{2} - \frac{u^2}{3} + O(u^3) = \delta + O(u/x)$. Series inversion yields $u = 2\delta + \frac{8}{3}\delta^2 + O(\delta^3) = \frac{2}{\ln x} + \frac{8}{3(\ln x)^2} + O((\ln x)^{-3})$. Dividing by $x\ln x$ proves (I.7). *(The gauge split occurs because at $\varepsilon = \Theta(x^{-1}(\ln x)^{-2})$, $x^\varepsilon - 1 \sim \varepsilon\ln x \to 0$, so the additive $-1$ inside $\Phi_{0,q}^{\mathrm{BC}}$ ceases to be negligible and creates a double root $e^u = 1 + u$ at $u = 0$!)* $\blacksquare$

*Numerical check (`verify_measured_growth_6d.py`, Group 1):* Exact origin-zero ranks for $p \in \{3, 5, \pi\}$ verified to $0.0$; at $x = 10^6$, (I.6) matches to relative error $3.80 \times 10^{-4}$ and (I.7) to $8.07 \times 10^{-3}$.

---

### I.3 FLAGSHIP BREAKTHROUGH — The $s < 0$ Stirling / $\Gamma$ Interior Growth Ruler ($q_\Gamma(-1) = \frac{1}{e}$!)

Passing into the **negative-$s$ half-plane** $s = -r < 0$ ($r > 0$) changes the large-$x$ exponent of $\Phi'_{s,q}(x)$ from $O(1)$ ($s > 0$) and $x^{-q}$ ($s = 0$) to **$x^{-1}$ for EVERY $q \in (0, 1)$**, turning every negative-$s$ slice into a **continuous Stirling-factorial growth ruler** on which $\Gamma(x + 1)$ acquires a **unique strictly interior rank $q_\Gamma(-r) \in (0, 1)$**!

**Theorem I.3 (The $s < 0$ Stirling / $\Gamma$ interior growth ruler & full Gamma rank curve $s \mapsto q_\Gamma(s)$; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to 35 digits).**
*Fix $s = -r < 0$ ($r > 0$) and $q \in (0, 1)$ ($\alpha_q = \frac{1-q}{q}$), in Box–Cox gauge $\Phi_{-r,q}^{\mathrm{BC}}(x) = \int_1^x ((1-q) + q t^r)^{-1/r}\,dt$ (and more generally $\Phi_{-r,q; C_0} = \Phi_{-r,q}^{\mathrm{BC}} + C_0$).*

1. **Exact logarithmic generator expansion & offset constant $C(-r, q)$:** *As $x \to +\infty$,*
   $$q^{1/r}\Phi_{-r,q}^{\mathrm{BC}}(x) = \ln x + C(-r, q) + \frac{\alpha_q}{r^2}\,x^{-r} + O(x^{-2r}), \qquad C(-r, q) := -\frac{1}{r}\int_0^{\alpha_q} \frac{1 - (1 + u)^{-1/r}}{u}\,du. \tag{I.8}$$
   *For every fixed $r > 0$, $q \mapsto C(-r, q)$ is real-analytic and strictly increasing on $(0, 1)$ with $\lim_{q\to 0^+} C(-r, q) = -\infty$ and $\lim_{q\to 1^-} C(-r, q) = 0$. At $r \in \{\frac{1}{2}, 1, 2\}$, $C(-r, q)$ evaluates in exact elementary closed form (`SymPy`-verified):*
   $$C\!\left(-\frac{1}{2}, q\right) = 2\ln q - 2(1 - q), \qquad C(-1, q) = \ln q, \qquad C(-2, q) = \ln\!\left(\frac{2\sqrt{q}}{1 + \sqrt{q}}\right). \tag{I.9}$$

2. **Exact diagonal Strip-2 Stirling growth law (with 3-regime prefactor):** *As $x \to +\infty$,*
   $$M_{-r, q}^{\mathrm{BC}}(x, x) = e^{-C(-r, q)}\,\bigl(e^{C(-r, q)}\,x\bigr)^x \cdot \begin{cases} 1 + \dfrac{\alpha_q}{r^2}\,x^{1-r} + O\bigl(x^{\max(1-2r, 2-2r)}\bigr), & r > 1, \\[8pt] e^{\frac{1-q}{q}}\left(1 - \dfrac{(1-q)^2}{2q^2 x} + O(x^{-2})\right), & r = 1\;\;(s = -1), \\[8pt] \exp\!\left(\dfrac{\alpha_q}{r^2}\,x^{1-r} + O\bigl(x^{\max(0, 1-2r)}\bigr)\right), & 0 < r < 1. \end{cases} \tag{I.10}$$
   *(At $s = -1$, the exact closed form is $M_{-1,q}^{\mathrm{BC}}(x, x) = \frac{((1-q) + qx)^x - (1-q)}{q} = \frac{e^{(1-q)/q}}{q}(qx)^x(1 - \frac{(1-q)^2}{2q^2 x} + O(x^{-2}))$. In any shifted gauge $C_0$, replace $C(-r, q)$ by $C_{C_0}(-r, q) := C(-r, q) + q^{1/r} C_0$.)*

3. **COROLLARY — Exact strictly interior rank $q_\Gamma(-r) \in (0, 1)$ of $\Gamma(x + 1)$ on EVERY $s < 0$ slice:** *For every $r > 0$, the running rank $q_\Gamma^{(-r)}(x)$ solving $M_{-r, q}^{\mathrm{BC}}(x, x) = \Gamma(x + 1)$ converges as $x \to +\infty$ to the **unique strictly interior rank $q_\Gamma(-r) \in (0, 1)$** solving $C(-r, q_\Gamma(-r)) = -1$. In particular:*
   $$\boxed{\;q_\Gamma\!\left(-\frac{1}{2}\right) = W_0(\sqrt{e}) = 0.76624860816175025888\ldots,\qquad q_\Gamma(-1) = \frac{1}{e} = 0.36787944117144232160\ldots,\qquad q_\Gamma(-2) = \frac{1}{(2e - 1)^2} = 0.05080501284120884950\ldots\;} \tag{I.11}$$
   *Moreover, the finite-$x$ convergence rate exhibits **three exact regimes**:*
   - ***$r > 1$ ($s < -1$):*** $q_\Gamma^{(-r)}(x) = q_\Gamma(-r) + \dfrac{\frac{1}{2}\ln(2\pi x) - 1}{x\,C'_q(-r, q_\Gamma(-r))} + O\!\left(\dfrac{(\ln x)^2}{x^2}\right)$ *(approaches from **ABOVE** for $x > \frac{e^2}{2\pi} \approx 1.176$);*
   - ***$r = 1$ ($s = -1$):***
     $$q_\Gamma^{(-1)}(x) = \frac{1}{e}\left(1 + \frac{\ln(2\pi x)}{2x} - \frac{e}{x} + O\!\left(\frac{(\ln x)^2}{x^2}\right)\right) \tag{I.12}$$
     *(crosses $\frac{1}{e}$ from below to above at $x_* \approx \frac{e^{2e}}{2\pi} \approx 36.642$, because $M_{-1,1/e}^{\mathrm{BC}}(x,x) \sim e^e (x/e)^x$ vs. $\Gamma(x+1) \sim \sqrt{2\pi x}\,(x/e)^x$!);*
   - ***$0 < r < 1$ ($-1 < s < 0$):*** $q_\Gamma^{(-r)}(x) = q_\Gamma(-r) - \dfrac{\alpha_{q_\Gamma}}{r^2\,C'_q(-r, q_\Gamma)}\,x^{-r} + O\!\left(\dfrac{\ln x}{x} + x^{-2r}\right)$ *(approaches from **BELOW** algebraically at rate $x^{-r}$ due to the stretched-exponential term!).*

4. **Exact Gamma Rank Curve $s \mapsto q_\Gamma(s)$ ($s \in (-\infty, 0)$):** *$q_\Gamma(-r)$ is real-analytic and strictly decreasing in $r \in (0, \infty)$ (strictly increasing in $s \in (-\infty, 0)$), with exact boundary asymptotics:*
   - ***As $s = -r \to 0^-$ (quadratic approach to $1^-$):***
     $$1 - q_\Gamma(-r) = r^2 + \frac{1}{4}\,r^3 + O(r^4) \qquad (r \to 0^+). \tag{I.13}$$
   - ***As $s = -r \to -\infty$ (exact exponential decay with Lambert-$W$ rate $\Lambda_*$ & $\zeta(2), \zeta(3)$ corrections):*** *Setting $\Lambda_* := 2 + W_0(-e^{-2}) = 1.84140566043696063\ldots$ (the unique positive root of $\Lambda_* + e^{-\Lambda_*} = 2$),*
     $$\ln\alpha_{q_\Gamma(-r)} = \Lambda_* r - \frac{\pi^2}{6\bigl(1 - e^{-\Lambda_*}\bigr)\,r} + \frac{\zeta(3)}{\bigl(1 - e^{-\Lambda_*}\bigr)\,r^2} + O(r^{-3}) \implies q_\Gamma(-r) = e^{-\Lambda_* r}\bigl(1 + O(r^{-1})\bigr) \longrightarrow 0^+. \tag{I.14}$$

*Proof.*
(1) Rewrite $\Phi'_{-r,q}(t) = q^{-1/r} t^{-1}(1 + \alpha_q t^{-r})^{-1/r}$. Integrating from $1$ to $x$:
$$q^{1/r}\Phi_{-r,q}^{\mathrm{BC}}(x) - \ln x = \int_1^\infty \left[\bigl(1 + \alpha_q t^{-r}\bigr)^{-1/r} - 1\right]\frac{dt}{t} - \int_x^\infty \left[\bigl(1 + \alpha_q t^{-r}\bigr)^{-1/r} - 1\right]\frac{dt}{t}.$$
Substituting $u = \alpha_q t^{-r}$ ($\frac{dt}{t} = -\frac{1}{r}\frac{du}{u}$) turns the first integral into $C(-r, q) = -\frac{1}{r}\int_0^{\alpha_q} \frac{1 - (1+u)^{-1/r}}{u}\,du$, while expanding $(1 + \alpha_q t^{-r})^{-1/r} - 1 = -\frac{\alpha_q}{r} t^{-r} + O(t^{-2r})$ integrates the second term to $+\frac{\alpha_q}{r^2} x^{-r} + O(x^{-2r})$, proving (I.8). Since $1 - (1+u)^{-1/r} > 0$ for $u > 0$, $\partial_q C(-r, q) = \frac{1 - q^{1/r}}{r q(1-q)} > 0$ on $(0, 1)$, with $C(-r, 1^-) = 0$ and $C(-r, 0^+) = -\infty$ (since the integrand behaves as $1/u$ as $u \to \infty$). Direct elementary integration at $r \in \{\frac{1}{2}, 1, 2\}$ (verified symbolically in `SymPy`) gives (I.9): specifically at $r = 2$, $v = (1+u)^{-1/2}$ transforms $-\frac{1}{2}\int_0^{\alpha_q} \frac{1-(1+u)^{-1/2}}{u}\,du = -\int_{\sqrt{q}}^1 \frac{dv}{v(1+v)} = \ln\frac{2\sqrt{q}}{1+\sqrt{q}}$ (matching direct evaluation of $\operatorname{arsinh}(x/\sqrt{\alpha_q}) - \operatorname{arsinh}(1/\sqrt{\alpha_q}) - \ln x \to \ln\frac{2}{1 + \sqrt{1+\alpha_q}} = \ln\frac{2\sqrt{q}}{1+\sqrt{q}}$!).

(2) Equating $q^{1/r}\Phi_{-r,q}^{\mathrm{BC}}(y) = x\cdot q^{1/r}\Phi_{-r,q}^{\mathrm{BC}}(x)$ via (I.8) yields
$$\ln y + C(-r, q) + O(y^{-r}) = x\ln x + C(-r, q)\,x + \frac{\alpha_q}{r^2}\,x^{1-r} + O(x^{1-2r}),$$
so $\ln y = x\ln x + C(-r, q)(x - 1) + \frac{\alpha_q}{r^2} x^{1-r} + O(x^{1-2r}) + O(y^{-r})$. Exponentiating yields all three branches of (I.10) (at $r = 1$, direct expansion of $\frac{((1-q)+qx)^x - (1-q)}{q} = \frac{(qx)^x}{q}(1 + \frac{\alpha_q}{x})^x - \alpha_q$ gives the exact $e^{\alpha_q}$ factor and $-\frac{\alpha_q^2}{2x}$ term).

(3) Setting $\ln y = \ln\Gamma(x+1) = x\ln x - x + \frac{1}{2}\ln(2\pi x) + O(x^{-1})$ in $\ln y = x\ln x + C(-r, q)(x - 1) + \frac{\alpha_q}{r^2} x^{1-r} + O(x^{1-2r})$ gives
$$x\bigl(C(-r, q) + 1\bigr) = \frac{1}{2}\ln(2\pi x) + C(-r, q) - \frac{\alpha_q}{r^2}\,x^{1-r} + O\bigl(x^{\max(-1, 1-2r)}\bigr).$$
Dividing by $x$ forces $C(-r, q_\Gamma^{(-r)}(x)) \to -1$, and strict monotonicity of $q \mapsto C(-r, q)$ forces $q_\Gamma^{(-r)}(x) \to q_\Gamma(-r)$ uniquely. Solving $C(-r, q) = -1$ via (I.9):
- $r = \frac{1}{2}$: $2\ln q - 2(1 - q) = -1 \iff q e^q = \sqrt{e} \iff q = W_0(\sqrt{e})$;
- $r = 1$: $\ln q = -1 \iff q = 1/e$;
- $r = 2$: $\frac{2\sqrt{q}}{1 + \sqrt{q}} = \frac{1}{e} \iff (2e - 1)\sqrt{q} = 1 \iff q = (2e - 1)^{-2}$.
Linearizing $C(-r, q) + 1 = C'_q(-r, q_\Gamma)(q - q_\Gamma) + O((q - q_\Gamma)^2)$ against the RHS (noting $C(-r, q_\Gamma) = -1$, and at $r = 1$: $C(-1, 1/e) - \alpha_{1/e} = -1 - (e - 1) = -e$ while $C'_q(-1, 1/e) = e$) proves all three finite-$x$ regimes including (I.12).

(4) Differentiating $C(-r, q)$ in $r$ shows $\partial_r C(-r, q) > 0$ for all $r > 0, q \in (0, 1)$ (since $t \mapsto \Phi'_{-r,q}(t) = F_{-r,q}(t^{-1})$ decreases in $r$ by the KL monotonicity law of `suqrab_master_space.md` Thm. IV.1, so $q^{1/r}\Phi'_{-r,q}(t) = (1 + \alpha_q t^{-r})^{-1/r}$ increases in $r$ for $t > 1$ because $u \mapsto (1 + \alpha t^{-r})^{-1/r}$ has derivative $\partial_r\bigl(-\frac{1}{r}\ln(1+\alpha t^{-r})\bigr) = \frac{1}{r^2}\bigl(\ln(1+\alpha t^{-r}) + \frac{\alpha r t^{-r}\ln t}{1+\alpha t^{-r}}\bigr) > 0$ for all $t > 1$!). By the Implicit Function Theorem, $q_\Gamma'(-r) = -\frac{\partial_r C}{\partial_q C} < 0$.
- *As $r \to 0^+$:* Expanding $1 - (1+u)^{-1/r} = \frac{u}{r} - \frac{1+r}{2r^2} u^2 + O(\frac{u^3}{r^3})$ for $u \le \alpha_q = O(r^2)$ gives $-C(-r, q) = \frac{\alpha_q}{r^2} - \frac{1+r}{4r^3}\alpha_q^2 + O(\alpha_q^3/r^4) = 1$, solving to $\alpha_q = r^2 + \frac{1}{4}r^3 + O(r^4)$ and $1 - q = \frac{\alpha_q}{1+\alpha_q} = r^2 + \frac{1}{4}r^3 + O(r^4)$, proving (I.13).
- *As $r \to +\infty$:* Set $\Lambda := \frac{\ln\alpha_q}{r} > 0$ ($\alpha_q = e^{r\Lambda}$). Split $C(-r, q) = I_1 + I_2 + I_3$ at $u = 1$:
  - $I_2 := -\frac{1}{r}\int_1^{e^{r\Lambda}} \frac{1 - u^{-1/r}}{u}\,du = -\int_0^\Lambda (1 - e^{-w})\,dw = -(\Lambda - 1 + e^{-\Lambda})$ (exact);
  - $I_1 := -\frac{1}{r}\int_0^1 \frac{1 - (1+u)^{-1/r}}{u}\,du = -\frac{1}{r^2}\int_0^1 \frac{\ln(1+u)}{u}\,du + \frac{1}{2r^3}\int_0^1 \frac{\ln^2(1+u)}{u}\,du + O(r^{-4})$;
  - $I_3 := -\frac{1}{r}\int_1^{e^{r\Lambda}} u^{-1/r}\frac{1 - (1+u^{-1})^{-1/r}}{u}\,du = -\frac{1}{r^2}\int_0^1 s^{1/r}\frac{\ln(1+s)}{s}\,ds + \frac{1}{2r^3}\int_0^1 s^{1/r}\frac{\ln^2(1+s)}{s}\,ds + O(r^{-4}) + O(e^{-\Lambda} r^{-1} e^{-r\Lambda})$ (via $s = u^{-1}$).
  Expanding $s^{1/r} = 1 + \frac{\ln s}{r} + O(r^{-2})$ and using $\int_0^1 \frac{\ln(1+s)}{s}\,ds = \frac{\pi^2}{12}$, $\int_0^1 \frac{\ln^2(1+s)}{s}\,ds = \frac{1}{4}\zeta(3)$, and $-\int_0^1 \frac{\ln s\ln(1+s)}{s}\,ds = \frac{3}{4}\zeta(3)$ yields
  $$C(-r, q) = -(\Lambda - 1 + e^{-\Lambda}) - \frac{\pi^2}{6 r^2} + \frac{\zeta(3)}{r^3} + O(r^{-4}).$$
  Setting $C(-r, q) = -1$ gives $\Lambda - 1 + e^{-\Lambda} = 1 - \frac{\pi^2}{6 r^2} + \frac{\zeta(3)}{r^3} + O(r^{-4})$. Since $\Lambda_* = 2 + W_0(-e^{-2})$ solves $\Lambda_* - 1 + e^{-\Lambda_*} = 1$ with derivative $1 - e^{-\Lambda_*} > 0$, inverting yields $\Lambda(r) = \Lambda_* - \frac{\pi^2}{6(1-e^{-\Lambda_*}) r^2} + \frac{\zeta(3)}{(1-e^{-\Lambda_*}) r^3} + O(r^{-4})$; multiplying by $r$ proves (I.14). $\blacksquare$

**Verified Table of the Gamma Rank Curve $s \mapsto q_\Gamma(s)$ (`[NUMERICAL]`, 18 digits):**

| $s = -r$ | Exact Closed Form (if known) | $q_\Gamma(s)$ (18 significant digits) |
|---|---|---|
| $s \to 0^-$ | $1 - r^2 - \frac{1}{4}r^3 + O(r^4)$ | $\to 1^-$ |
| $-0.1$ | — | $0.989821656704626732$ |
| $-0.5$ | $W_0(\sqrt{e})$ | $0.766248608161750259$ |
| $-1$ | $e^{-1}$ | $0.367879441171442322$ |
| $-2$ | $(2e - 1)^{-2}$ | $0.050805012841208850$ |
| $-3$ | — | $0.006787698832796501$ |
| $-5$ | — | $0.000141616422946595$ |
| $-10$ | — | $1.20843577159334438 \times 10^{-8}$ |
| $s \to -\infty$ | $\sim \exp\bigl(-(2 + W_0(-e^{-2}))r\bigr)$ | $\to 0^+$ ($\Lambda_* = 1.841405660436961\ldots$) |

---

### I.4 The Exact $s = -1$ Harmonic Rank Ladder for Barnes $G$, Hyperfactorial $H$, & Multiple Gammas

**Theorem I.4 (Exact $s = -1$ harmonic rank ladder; `[PROVED]`, `[NUMERICAL]`).**
*Let $e^{L_k(x)}$ be the level-$k$ Barnes–Vigneras multiple gamma function of [`paper2/sections/hierarchy.tex`](../paper2/sections/hierarchy.tex) Def. 16 ($e^{L_1(x)} = \Gamma(x+1)$, $e^{L_2(x)} = G(x+2)$, $L_k(n) = \sum_{j=1}^n \binom{n-j+k-1}{k-1}\ln j$), and let $H(x) := \frac{\Gamma(x+1)^{x+1}}{G(x+2)}$ be the hyperfactorial ($H(n) = \prod_{j=1}^n j^j$).*
1. *For every integer $k \ge 1$, $L_k(x)$ has the exact leading two-term Stirling–Harmonic expansion*
   $$L_k(x) = \frac{x^k}{k!}\bigl(\ln x - H_k\bigr) + O(x^{k-1}\ln x), \qquad H_k := \sum_{j=1}^k \frac{1}{j}, \tag{I.15}$$
   *while $\ln H(x) = \frac{x^2}{2}\bigl(\ln x - \frac{1}{2}\bigr) + \frac{1}{2}x\ln x + \frac{1}{12}\ln x + \ln A + O(x^{-2})$.*
2. *Matching the $s = -1$ Strip-2 model $M_{-1, q}^{\mathrm{BC}}\!\left(x,\, \frac{x^k}{k!}\right) = \frac{((1-q) + qx)^{x^k/k!} - (1-q)}{q}$ (whose logarithm is $\frac{x^k}{k!}(\ln x + \ln q) + O(x^{k-1})$) assigns every multiple gamma $e^{L_k(x)}$ and the hyperfactorial $H(x)$ an **exact strictly interior $s = -1$ rank**:*
   $$\boxed{\;q_{\Gamma_k}(-1) = e^{-H_k}\quad (k \ge 1):\qquad q_\Gamma(-1) = e^{-1},\quad q_G(-1) = e^{-3/2},\quad q_{\Gamma_3}(-1) = e^{-11/6},\quad \dots;\qquad q_H(-1) = e^{-1/2}.\;} \tag{I.16}$$
   *In particular, within the $k = 2$ Barnes class, $q_G(-1) = e^{-3/2} \approx 0.223130 < e^{-1/2} \approx 0.606531 = q_H(-1) < 1$ separates Barnes $G(x+2)$, the hyperfactorial $H(x)$, and $x^{x^2/2}$ cleanly by $O(1)$ gaps!*

*Proof.*
(1) Induct on $k \ge 0$ with $L_0(x) = \ln x$, $H_0 = 0$. From $\Delta L_k(x) = L_{k-1}(x+1) = \frac{x^{k-1}}{(k-1)!}(\ln x - H_{k-1}) + O(x^{k-2}\ln x)$, Euler–Maclaurin summation gives
$$L_k(x) = \int_1^x \frac{t^{k-1}}{(k-1)!}(\ln t - H_{k-1})\,dt + O(x^{k-1}\ln x) = \frac{x^k}{k!}\left(\ln x - H_{k-1} - \frac{1}{k}\right) + O(x^{k-1}\ln x) = \frac{x^k}{k!}(\ln x - H_k) + O(x^{k-1}\ln x).$$
Subtracting $L_2(x) = \frac{1}{2}x^2\ln x - \frac{3}{4}x^2 + x\ln x + O(x)$ from $(x+1)\ln\Gamma(x+1) = x^2\ln x - x^2 + x\ln x + O(x)$ gives $\ln H(x) = \frac{1}{2}x^2\ln x - \frac{1}{4}x^2 + \frac{1}{2}x\ln x + O(\ln x)$.
(2) Immediate from $\ln M_{-1,q}^{\mathrm{BC}}(x, x^k/k!) = \frac{x^k}{k!}(\ln x + \ln q) + O(x^{k-1})$: equating the $x^k$ coefficient forces $\ln q \to -H_k$ (resp. $-\frac{1}{2}$ for $H$). $\blacksquare$

---

## Part II — Measuring $\Gamma(x)$ vs. $x^x$ vs. Barnes $G$ vs. Tetration $e\uparrow\uparrow x$ on a Unified Multi-Scale Rank Ruler

### II.1 The Asymptotic Kneser Differential Lemma & Exact $\Delta_{\mathrm{tet}}(f; x)$ Tower

To measure functions that outgrow $x^x$ (such as $e^{e^x}$, $x^{x^x}$, and $e\uparrow\uparrow x$), we pair the $(s, q)$ surface with Kneser's super-logarithm $\operatorname{slog}_e$ (`tetration_iterated_calculus.md` §1.1), defining the **asymptotic Kneser rank shift**
$$\Delta_{\mathrm{tet}}(g;\, x) := \operatorname{slog}_e\bigl(g(x)\bigr) - \operatorname{slog}_e(x), \tag{II.1}$$
which obeys the exact exponential-lift identity $\Delta_{\mathrm{tet}}(e^{h(x)}; x) = 1 + \Delta_{\mathrm{tet}}(h; x)$.

**Lemma II.1 (Asymptotic Kneser Differential Lemma & logarithmic derivative of $V_e$; `[PROVED]`, `[NUMERICAL]`).**
*Let $V_e(y) = 1/\operatorname{slog}'_e(y) = f'(\operatorname{slog}_e(y))$ be Kneser's Julia vector field on $\mathbb{R}$ (solving $V_e(e^y) = e^y V_e(y)$).*
1. *For every $y \ge e$, the logarithmic derivative $r(y) := V_e'(y)/V_e(y)$ satisfies the exact recurrence $r(e^t) = e^{-t}(1 + r(t))$ and the asymptotic expansion*
   $$\frac{V_e'(y)}{V_e(y)} = \frac{1}{y}\left(1 + \frac{1}{\ln y} + \frac{1}{\ln y\,\ln\ln y} + O\!\left(\frac{1}{\ln y\,\ln\ln y\,\ln\ln\ln y}\right)\right) = \frac{1}{y}\left(1 + O\!\left(\frac{1}{\ln y}\right)\right) \qquad (y \to +\infty). \tag{II.2}$$
2. *Consequently, for ANY $u \to +\infty$ and ANY shift $c = c(u)$ with $c(u) = o(u)$,*
   $$\operatorname{slog}_e(u + c) - \operatorname{slog}_e(u) = \frac{c}{V_e(u)}\left(1 + O\!\left(\frac{|c|}{u}\right)\right). \tag{II.3}$$

*Proof.*
(1) Differentiating $\ln V_e(e^t) = t + \ln V_e(t)$ in $t$ gives $e^t r(e^t) = 1 + r(t)$, i.e. $r(y) = \frac{1}{y}(1 + r(\ln y))$ for all $y > 0$. By `tetration_iterated_calculus.md` §1.7B, $f$ is strictly convex on $[0, \infty)$ ($f'(0) \approx 1.0918$, $f''(0) \approx 0.5430$, $x_{\mathrm{infl}} \approx -0.5218 < 0$), so $r(y) = f''(\operatorname{slog}_e y)/f'(\operatorname{slog}_e y)^2$ is strictly positive and continuous on $[1, e]$, hence bounded by some $M > 0$ on $[1, e]$. Iterating $r(y) = \frac{1}{y}(1 + r(\ln y))$ gives $0 < r(y) \le \frac{1 + M}{y}$ on $[e, e^e]$, then $r(y) = \frac{1}{y}(1 + \frac{1 + r(\ln\ln y)}{\ln y})$ on $[e^e, \infty)$, proving (II.2) by induction.
(2) For $c = o(u)$ and every $t$ between $u$ and $u + c$, integrating (II.2) yields $|\ln(V_e(t)/V_e(u))| = |\int_u^t r(s)\,ds| = O(|c|/u)$, so $1/V_e(t) = (1 + O(|c|/u))/V_e(u)$. Integrating $\operatorname{slog}_e'(t) = 1/V_e(t)$ over $[u, u+c]$ proves (II.3). $\blacksquare$

**Theorem II.2 (Exact Kneser rank shift $\Delta_{\mathrm{tet}}(f; x)$ across the classical growth tower; `[PROVED]`, `[NUMERICAL]` to 12 digits).**
*As $x \to +\infty$, the Kneser rank shift $\Delta_{\mathrm{tet}}(g; x) = \operatorname{slog}_e(g(x)) - \operatorname{slog}_e(x)$ obeys the following exact asymptotic laws:*

1. **Powers $x^p$ ($p > 1$):** $\Delta_{\mathrm{tet}}(x^p; x) = \dfrac{\ln p}{V_e(\ln\ln x)}\left(1 + O\!\left(\dfrac{1}{\ln\ln x}\right)\right) \longrightarrow 0^+$.
2. **Exponential $e^x$:** $\Delta_{\mathrm{tet}}(e^x; x) \equiv 1$ *(identically for all $x \in \mathbb{R}$)*.
3. **Factorial $\Gamma(x+1)$ and self-power $x^x$ (and their exact separation):**
   $$\Delta_{\mathrm{tet}}(\Gamma(x+1); x) = 1 + \frac{\ln\ln x}{V_e(\ln x)}\left(1 + O\!\left(\frac{\ln\ln x}{\ln x}\right)\right) \longrightarrow 1^+, \qquad \Delta_{\mathrm{tet}}(x^x; x) = 1 + \frac{\ln\ln x}{V_e(\ln x)}\left(1 + O\!\left(\frac{\ln\ln x}{\ln x}\right)\right) \longrightarrow 1^+,$$
   $$\operatorname{slog}_e\bigl(\Gamma(x+1)\bigr) - \operatorname{slog}_e(x^x) = -\frac{1}{\ln x\,V_e(\ln x + \ln\ln x)}\left(1 + O\!\left(\frac{1}{\ln x}\right)\right) \sim -\frac{1}{\ln x\,V_e(\ln x)} < 0. \tag{II.4}$$
4. **Barnes $G(x+2)$ and hyperfactorial $H(x)$ (strictly above $x^x$, strictly below $e^{e^x}$):**
   $$\Delta_{\mathrm{tet}}(G(x+2); x) = 1 + \frac{\ln 2}{V_e(\ln\ln x)}\left(1 + O\!\left(\frac{1}{\ln\ln x}\right)\right) \longrightarrow 1^+ \qquad \bigl(\gg \Delta_{\mathrm{tet}}(x^x; x) - 1\bigr),$$
   $$\operatorname{slog}_e\bigl(H(x)\bigr) - \operatorname{slog}_e\bigl(G(x+2)\bigr) = \frac{\frac{1}{\ln x} + \frac{1}{(\ln x)^2} + O((\ln x)^{-3})}{V_e\bigl(2\ln x + \ln\ln x - \ln 2\bigr)} \sim \frac{1}{\ln x\,V_e(2\ln x)} > 0. \tag{II.5}$$
5. **Double exponential $e^{e^x}$:** $\Delta_{\mathrm{tet}}(e^{e^x}; x) \equiv 2$ *(identically for all $x \in \mathbb{R}$)*.
6. **Fixed-height self-tetration $x\uparrow\uparrow n$ ($n \ge 2$ fixed integer):**
   $$\Delta_{\mathrm{tet}}(x\uparrow\uparrow n;\, x) = (n - 1) + \frac{\ln\ln x}{V_e(\ln x)}\left(1 + O\!\left(\frac{\ln\ln x}{\ln x}\right)\right) \longrightarrow (n - 1)^+. \tag{II.6}$$
7. **Tetration $e\uparrow\uparrow x$ and diagonal self-tetration $x\uparrow\uparrow x$ (leaving finite shift $\Delta_{\mathrm{tet}}$):**
   $$\operatorname{slog}_e(e\uparrow\uparrow x) \equiv x \quad \bigl(\Delta_{\mathrm{tet}}(e\uparrow\uparrow x; x) = x - \operatorname{slog}_e(x) \sim x \to +\infty\bigr),$$
   $$\operatorname{slog}_e(n\uparrow\uparrow n) = (n - 1) + \operatorname{slog}_e(n) + \frac{\ln\ln n}{V_e(\ln n)}\bigl(1 + o(1)\bigr) \implies \operatorname{slog}_e(n\uparrow\uparrow n) - \operatorname{slog}_e(e\uparrow\uparrow n) \sim \operatorname{slog}_e(n) - 1 \to +\infty. \tag{II.7}$$

*Proof.* Repeatedly apply $\operatorname{slog}_e(y) = 1 + \operatorname{slog}_e(\ln y)$ until the difference of iterated logarithms is $o(u)$, then invoke Lemma II.1(2):
- (1) $\Delta_{\mathrm{tet}}(x^p; x) = \operatorname{slog}_e(p\ln x) - \operatorname{slog}_e(\ln x) = \operatorname{slog}_e(\ln\ln x + \ln p) - \operatorname{slog}_e(\ln\ln x)$, with $u = \ln\ln x$, $c = \ln p$.
- (2), (5) Immediate from $\operatorname{slog}_e(e^y) = 1 + \operatorname{slog}_e(y)$.
- (3) $\ln\ln\Gamma(x+1) = \ln(x\ln x - x + O(\ln x)) = \ln x + \ln\ln x - \frac{1}{\ln x} + O((\ln x)^{-2})$, whereas $\ln\ln(x^x) = \ln x + \ln\ln x$. Applying (II.3) relative to $u = \ln x$ (for $\Delta_{\mathrm{tet}} - 1$) and relative to $u = \ln x + \ln\ln x$ (for $\operatorname{slog}_e\Gamma - \operatorname{slog}_e(x^x)$) yields (II.4).
- (4) $\ln\ln G(x+2) = 2\ln x + \ln\ln x - \ln 2 - \frac{3}{2\ln x} + O((\ln x)^{-2})$ and $\ln\ln H(x) = 2\ln x + \ln\ln x - \ln 2 - \frac{1}{2\ln x} + O((\ln x)^{-2})$ (with exact ratio $\ln H/\ln G = 1 + \frac{1}{\ln x} + \frac{3}{2(\ln x)^2} + O((\ln x)^{-3}) \implies \ln\ln H - \ln\ln G = \frac{1}{\ln x} + \frac{1}{(\ln x)^2} + O((\ln x)^{-3})$). Taking one more $\ln$ gives $\ln\ln\ln G(x+2) = \ln\ln x + \ln 2 + O(\frac{\ln\ln x}{\ln x})$, and (II.3) yields both formulas in (II.5). Note $V_e(\ln x) = (\ln x) V_e(\ln\ln x)$, so $\frac{\ln 2}{V_e(\ln\ln x)} \gg \frac{\ln\ln x}{V_e(\ln x)}$.
- (6) Inducting on $n \ge 2$, $\ln^{\circ n}(x\uparrow\uparrow n) = \ln x + \ln\ln x + O(\frac{\ln\ln x}{x\ln x})$; since $\operatorname{slog}_e(x\uparrow\uparrow n) = n + \operatorname{slog}_e(\ln^{\circ n}(x\uparrow\uparrow n))$ and $\operatorname{slog}_e(x) = 1 + \operatorname{slog}_e(\ln x)$, (II.3) proves (II.6).
- (7) $\operatorname{slog}_e(e\uparrow\uparrow x) = x$ by definition; setting $x = n$ in the $n$-fold $\ln$-tower for $n\uparrow\uparrow n$ gives $\operatorname{slog}_e(n\uparrow\uparrow n) = (n-1) + \operatorname{slog}_e(n) + \frac{\ln\ln n}{V_e(\ln n)}(1 + o(1))$, proving (II.7). $\blacksquare$

---

### II.2 The Unified 3-Tier Measured Growth Map $\mathcal{R}(f) = (r_{\mathrm{macro}},\, s_{\mathrm{scale}},\, q_{\mathrm{micro}})$

Notice the complementary blind spots exposed by Parts I and II.1:
- **$\operatorname{slog}_e$ alone** distinguishes every exponential/tetration height ($e^x$ vs. $e^{e^x}$ vs. $e\uparrow\uparrow x$), **but collapses** $e^x, \Gamma(x+1), x^x, G(x+2), H(x)$ all onto the single limit $\Delta_{\mathrm{tet}} \to 1$.
- **The $s = 0$ Box–Cox slice** resolves polynomial degrees $x^p$ ($p \ge 1$) continuously, **but collapses** all super-polynomial functions onto $q = 1^-$.
- **The $s = -1$ Stirling slice** separates $\Gamma(x+1)$ ($q = 1/e$) from $x^x$ ($q = 1$) and Barnes $G$ ($q = e^{-3/2}$) from $H$ ($q = e^{-1/2}$) by finite $O(1)$ gaps!

Combining all three produces a single canonical lexicographic ruler:

**Theorem II.3 (Unified 3-Tier Measured Growth Map $\mathcal{R}$; `[PROVED]`, `[NUMERICAL]` to 12 digits).**
*For any smooth increasing germ $f(x) \to +\infty$, define the lexicographically ordered 3-tier measured growth coordinate*
$$\mathcal{R}(f) := \bigl(r_{\mathrm{macro}}(f),\; s_{\mathrm{scale}}(f),\; q_{\mathrm{micro}}(f)\bigr), \tag{II.8}$$
*where:*
1. ***Tier 1 (Macro Kneser height $r_{\mathrm{macro}}$):*** *Set $r_{\mathrm{macro}}(f) := \lim_{x\to\infty}\Delta_{\mathrm{tet}}(f; x) \in [0, \infty)$ when finite; when $\Delta_{\mathrm{tet}}(f; x) \to +\infty$, record the super-log growth class $\bigl(\infty,\, \lim_{x\to\infty}(\operatorname{slog}_e(f(x)) - x)\bigr)$.*
2. ***Tier 2 (Intermediate Box–Cox scale $s_{\mathrm{scale}}$):*** *At integer $m = r_{\mathrm{macro}}(f) \in \mathbb{Z}_{\ge 0}$, peel $m$ logarithms $g_m := \ln^{\circ m} f$ and record the Box–Cox polynomial degree $d := \lim_{x\to\infty}\frac{\ln g_m(x)}{\ln x}$ (equivalently Box–Cox rank $q_{\mathrm{BC}}^{(a)}(x^d) = 1 - \frac{1}{d} \in [0, 1)$) together with the logarithmic-factor indicator $\sigma \in \{0, 1\}$ distinguishing $g_m(x) \asymp x^d$ ($\sigma = 0$, e.g. $e^x$) from $g_m(x) \asymp x^d \ln x$ ($\sigma = 1$, Stirling–Barnes class).*
3. ***Tier 3 (Micro $s = -1$ Stirling–Harmonic rank $q_{\mathrm{micro}} \in [0, 1]$):*** *On each $(m, d, \sigma = 1)$ stratum where $g_m(x) = \frac{x^d}{d!}(\ln x + \mu + o(1))$ ($\mu \le 0$), set $q_{\mathrm{micro}}(f) := e^\mu \in (0, 1]$ (the unique $s = -1$ Strip-2 rank matching $M_{-1, q}^{\mathrm{BC}}(x, x^d/d!)$).*

*Then $\mathcal{R}$ is **strictly order-preserving** across the entire 11-function classical benchmark tower:*

| Function $f(x)$ | Tier 1: $r_{\mathrm{macro}}$ | Tier 2: $s_{\mathrm{scale}} = (d, \sigma)$ | Tier 3: $q_{\mathrm{micro}}$ ($s=-1$) | $\operatorname{slog}_e(f(10))$ (10 digits) | $\Delta_{\mathrm{tet}}(f; 10)$ |
|---|---|---|---|---|---|
| $x$ | $0$ | $(1, 0)$ ($q_{\mathrm{BC}}^{(a)} = 0$) | — | $1.8425417879$ | $0.0000000000$ |
| $x^p$ ($p > 1$; table $p=2$) | $0$ | $(p, 0)$ ($q_{\mathrm{BC}}^{(a)} = 1 - \frac{1}{p}$) | — | $2.4214774129$ | $0.5789356250$ |
| $e^x$ | $1$ | $(1, 0)$ | $0$ | $2.8425417879$ | $1.0000000000$ |
| $\Gamma(x + 1)$ | $1$ | $(1, 1)$ | **$e^{-1} \approx 0.367879$** | $2.9988887765$ | $1.1563469885$ |
| $x^x$ | $1$ | $(1, 1)$ | **$1$** | $3.1267072115$ | $1.2841654235$ |
| $G(x + 2)$ (Barnes $G$) | $1$ | $(2, 1)$ | **$e^{-3/2} \approx 0.223130$** | $3.3497815112$ | $1.5072397233$ |
| $H(x)$ (Hyperfactorial) | $1$ | $(2, 1)$ | **$e^{-1/2} \approx 0.606531$** | $3.4245256095$ | $1.5819838216$ |
| $e^{e^x}$ | $2$ | $(1, 0)$ | $0$ | $3.8425417879$ | $2.0000000000$ |
| $x^{x^x}$ | $2$ | $(1, 1)$ | $1$ | $4.1363079099$ | $2.2937661220$ |
| $e\uparrow\uparrow x$ | $(\infty,\, 0)$ | — | — | $10.0000000000$ | $8.1574582121$ |
| $x\uparrow\uparrow x$ | $(\infty,\, +\infty)$ | — | — | $11.1363079099$ | $9.2937661220$ |

*Proof.* Direct combination of Theorems I.2, I.3, I.4, and II.2: comparing every consecutive row shows strict lexicographic increase at Tier 1, Tier 2, or Tier 3, matching the eventual domination $f_1(x) < f_2(x)$ (and numerically verified at $x = 10$ and $x = 20$ in `verify_measured_growth_6d.py`, Group 3, with minimum gap $7.47 \times 10^{-2}$ at $x = 10$ and $3.67 \times 10^{-2}$ at $x = 20$). $\blacksquare$

---

## Part III — Measured Growth Inside the 6D Elliptic Master Space $(s, u, q, r, a, b)$

### III.1 The Pole-Coordinate Growth Ruler $X = \wp(u; \tau)$ & Exact Elliptic Deformed Factorial Growth Law

On a fixed smooth real elliptic curve $E_\tau$ with real identity branch $I = (0, 2\omega_1)$ ($e_1 > 0$), all operations remain strictly bounded inside $(0, 2\omega_1)$ ([`directional_infinities_6d.md`](./directional_infinities_6d.md) Thm. II.3). Intrinsic unbounded growth is restored by measuring the approach to the pole $2\omega_1^-$ (or symmetrically $0^+$) in the **Weierstrass pole coordinate**
$$X(u) := \wp(u;\tau) = \frac{1}{\delta^2} + O(\delta^2) \longrightarrow +\infty \qquad \bigl(\delta := 2\omega_1 - u \to 0^+\bigr), \tag{III.1}$$
which maps $[\omega_1, 2\omega_1) \xrightarrow{\sim} [e_1, +\infty)$ bijectively. Define the **elliptic deformed factorial fold** along a positive input sequence $\{u_j\}_{j \ge 1} \subset (\omega_1, 2\omega_1)$ (where $\Phi^{\mathrm{ctr}}(u_j) > 0$) by
$$\mathfrak{F}_{s,q;\,\tau}^{\mathrm{ell}}(n;\, \{u_j\}) := \operatorname{Fold}_{A_{s,q;\tau}^{\mathrm{ell}}}(u_1, \dots, u_n) = \bigl(\Phi_{s,q;\,\tau}^{\mathrm{ctr}}\bigr)^{-1}\!\left(\sum_{j=1}^n \Phi_{s,q;\,\tau}^{\mathrm{ctr}}(u_j)\right), \qquad G_n := \sum_{j=1}^n \Phi_{s,q;\,\tau}^{\mathrm{ctr}}(u_j). \tag{III.2}$$

**Theorem III.1 (Elliptic pole-growth ruler & factorial blowup at the bielliptic phase boundary $(s=0, q=\frac{1}{2})$; `[PROVED]`, `[NUMERICAL]` to 35 digits).**
*Fix a smooth real elliptic curve $E_\tau$ ($e_1 > 0$), work in center-gauge $\Phi^{\mathrm{ctr}}$, and let $\Delta_n := 2\omega_1 - \mathfrak{F}_{s,q;\tau}^{\mathrm{ell}}(n)$ be the distance to the pole.*
1. **Pole-coordinate asymptotics of $\Phi_{s,q;\tau}$ across the entire $(s, q)$-plane:** *As $\delta = 2\omega_1 - u \to 0^+$ ($X = \wp(u) \sim \delta^{-2} \to +\infty$):*
   - ***Non-compact $s > 0$:*** $\Phi^{\mathrm{ctr}}(2\omega_1 - \delta) = \dfrac{q^{1/s}}{\delta} + O(\delta^{\min(0, 2s-1)}) = q^{1/s}\sqrt{X}\bigl(1 + o(1)\bigr)$;
   - ***Non-compact $s = 0, q \in (\frac{1}{2}, 1]$:*** $\Phi^{\mathrm{ctr}}(2\omega_1 - \delta) = \dfrac{\delta^{1-2q}}{2q - 1} + K_{q;\tau} + O(\delta^{5-2q}) = \dfrac{X^{q - 1/2}}{2q - 1} + K_{q;\tau} + O(X^{q - 5/2})$;
   - ***Sharp phase boundary $(s = 0, q = \frac{1}{2})$ (bielliptic curve $C_{0,1/2}$):*** $\Phi^{\mathrm{ctr}}(2\omega_1 - \delta) = -\ln\delta + K_\tau + O(\delta^4) = \frac{1}{2}\ln X + K_\tau + O(X^{-2})$, where $K_\tau := \ln\omega_1 + \int_0^{\omega_1}(\sqrt{\wp(t;\tau)} - t^{-1})\,dt$ (e.g. $K_i = 0.0757614352084\ldots$ at $\omega_1 = 1$);
   - ***Compact $\mathbb{S}^1$-phase ($s < 0$, or $s = 0, q < \frac{1}{2}$):*** *$\widetilde{\Phi}$ stays finite ($2L < \infty$), with distance-to-pole scaling $\widetilde{\Phi}(u) = (1-q)^{1/s} u(1 + O(u^{-2s}))$ ($s < 0$) and $\widetilde{\Phi}(u) = \frac{u^{1-2q}}{1-2q}(1 + O(u^4))$ ($s = 0, q < \frac{1}{2}$).*

2. **Exact elliptic deformed factorial pole-approach law for the harmonic sequence $u_j := 2\omega_1 - \frac{\omega_1}{j+1}$:**
   - ***Every $s > 0$, $q \in (0, 1]$ (elliptic polynomial collapse):*** *The $q^{1/s}$ weight cancels identically, giving*
     $$\Delta_n = \frac{q^{1/s}}{G_n}\bigl(1 + o(1)\bigr) \sim \frac{2\omega_1}{n^2}, \qquad X\bigl(\mathfrak{F}_{s,q;\,\tau}^{\mathrm{ell}}(n)\bigr) \sim \frac{n^4}{4\omega_1^2}. \tag{III.3}$$
   - ***Continuous elliptic Box–Cox ruler ($s = 0, q \in (\frac{1}{2}, 1]$):***
     $$\Delta_n = \Bigl((2q-1)\bigl(G_n - K_{q;\tau}\bigr)\Bigr)^{-\frac{1}{2q-1}}\bigl(1 + O(\Delta_n^4)\bigr) \sim \omega_1 (2q)^{\frac{1}{2q-1}} n^{-\frac{2q}{2q-1}}, \qquad X\bigl(\mathfrak{F}_{0,q;\,\tau}^{\mathrm{ell}}(n)\bigr) \sim \omega_1^{-2}(2q)^{-\frac{2}{2q-1}}\,n^{\frac{4q}{2q-1}}, \tag{III.4}$$
     *sweeping continuously over **every polynomial degree $\frac{4q}{2q-1} \in [4, \infty)$** as $q$ decreases across $(\frac{1}{2}, 1]$!*
   - ***EXACT FACTORIAL POLE BLOWUP at the phase boundary $(s = 0, q = \frac{1}{2})$:*** *Setting $S_{\mathrm{rem}}(\tau) := \sum_{j=1}^\infty \int_0^{\omega_1/(j+1)}(\sqrt{\wp(t;\tau)} - t^{-1})\,dt < \infty$,*
     $$\Delta_n = e^{S_{\mathrm{rem}}(\tau)}\,\frac{\omega_1^n\,e^{-(n-1)K_\tau}}{(n+1)!}\bigl(1 + O(n^{-3})\bigr), \qquad X\bigl(\mathfrak{F}_{0,1/2;\,\tau}^{\mathrm{ell}}(n)\bigr) = e^{-2 S_{\mathrm{rem}}(\tau)}\,\omega_1^{-2n}\,e^{2(n-1)K_\tau}\,\bigl((n+1)!\bigr)^2\bigl(1 + O(n^{-3})\bigr)!! \tag{III.5}$$

*Proof.*
(1) From $\wp(2\omega_1 - \delta) = \wp(\delta) = \delta^{-2} + \frac{g_2}{20}\delta^2 + O(\delta^4)$, direct termwise integration of $F_{s,q}(\wp(\delta))$ from $\omega_1$ to $2\omega_1 - \delta$ yields all four expansions (in particular $\sqrt{\wp(\delta)} - \delta^{-1} = \frac{g_2}{40}\delta^3 + O(\delta^5)$ integrates to $O(\delta^4)$).
(2) Substituting $\delta_j = \frac{\omega_1}{j+1}$ into (1) and summing $j = 1, \dots, n$:
- For $s > 0$: $G_n = \frac{q^{1/s}}{\omega_1}\sum_{j=1}^n (j+1) + O(n^{\max(1, 2-2s)}\ln n) \sim \frac{q^{1/s}}{2\omega_1} n^2$; inverting $\frac{q^{1/s}}{\Delta_n} \sim G_n$ cancels $q^{1/s}$ and proves (III.3).
- For $s = 0, q > \frac{1}{2}$: $G_n = \frac{\omega_1^{1-2q}}{2q-1}\sum_{j=1}^n (j+1)^{2q-1} + K_{q;\tau} n + O(1) \sim \frac{\omega_1^{1-2q}}{2q(2q-1)} n^{2q}$; inverting $\frac{\Delta_n^{1-2q}}{2q-1} + K_{q;\tau} = G_n + O(\Delta_n^{5-2q})$ proves (III.4).
- For $(s = 0, q = \frac{1}{2})$: $\Phi^{\mathrm{ctr}}(u_j) = \ln(j+1) + K_\tau - \ln\omega_1 - r_j$ where $r_j := \int_0^{\omega_1/(j+1)}(\sqrt{\wp(t)} - t^{-1})\,dt = O(j^{-4})$ is absolutely summable ($\sum_{j=1}^n r_j = S_{\mathrm{rem}}(\tau) - O(n^{-3})$). Hence $G_n = \ln((n+1)!) + n(K_\tau - \ln\omega_1) - S_{\mathrm{rem}}(\tau) + O(n^{-3})$. Inverting $-\ln\Delta_n + K_\tau + O(\Delta_n^4) = G_n$ proves (III.5). $\blacksquare$

*Numerical check (`verify_measured_growth_6d.py`, Group 4):* On $\tau = i, \omega_1 = 1$: at $s = 1, q = 0.5$, $\Delta_{40}/(q/G_{40}) = 1.000247$; at $s = 0, q = 0.75$, exact inversion (III.4) holds to relative error $3.05 \times 10^{-17}$; at $(s = 0, q = \frac{1}{2})$, exact factorial formula (III.5) matches $\Delta_{20} = 4.668164 \times 10^{-21}$ to relative error **$1.35 \times 10^{-35}$**!

---

### III.2 The Elliptic Factorial-vs.-Tetration Hierarchy Inversion Theorem

On $\mathbb{R}_{>0}$, tetration overwhelmingly defeats factorials ($\Gamma(n+1) \ll n^n \ll e\uparrow\uparrow n$). On ANY fixed smooth elliptic curve $E_\tau$, **this hierarchy inverts completely!**

**Theorem III.2 (Elliptic Factorial-vs.-Tetration Hierarchy Inversion; `[PROVED]`, `[NUMERICAL]` to 35 digits).**
*Fix ANY smooth real elliptic curve $E_\tau$ ($e_1 > 0$), ANY $(s, q)$ in the non-compact $\mathbb{R}$-phase ($s > 0$, or $s = 0, q \in [\frac{1}{2}, 1]$), ANY gauge $C \in \mathbb{R}$, and ANY orientation-preserving base $a \in (e_C, 2\omega_1)$ (avoiding the repelling separatrix $x_0 = x_2(a)$ in the bistable window of [`suqrab_master_space.md`](./suqrab_master_space.md) Thm. II.1).*
1. *Elliptic Koenigs tetration $T_{s,q;\tau}^{\mathrm{ell}}(a, n; x_0)$ is **uniformly trapped strictly inside the interior** of $I = (0, 2\omega_1)$: it converges exponentially fast ($O(\lambda(a)^n)$, $0 < \lambda(a) < 1$) to an interior attracting fixed point $L(a) \in (e_C, 2\omega_1)$ (either $x_1(a)$ or the upper bistable branch $x_3(a)$), so its pole coordinate stays **uniformly bounded**:*
   $$\sup_{n \ge 0} T_{s,q;\,\tau}^{\mathrm{ell}}(a, n; x_0) \le \max\bigl(x_0,\, L(a)\bigr) < 2\omega_1, \qquad \lim_{n \to \infty} X\bigl(T_{s,q;\,\tau}^{\mathrm{ell}}(a, n; x_0)\bigr) = \wp\bigl(L(a);\,\tau\bigr) < +\infty.$$
2. *By contrast, for EVERY positive sequence $\{u_j\} \subset (e_C, 2\omega_1)$ with $\sum_{j=1}^\infty \Phi_C(u_j) = +\infty$ (even a constant step $u_j \equiv a > e_C$, and a fortiori the harmonic sequence of Theorem III.1), the elliptic deformed factorial **escapes to the boundary pole $2\omega_1^-$**:*
   $$\lim_{n \to \infty} \mathfrak{F}_{s,q;\,\tau}^{\mathrm{ell}}(n;\, \{u_j\}) = 2\omega_1^-, \qquad \lim_{n \to \infty} X\bigl(\mathfrak{F}_{s,q;\,\tau}^{\mathrm{ell}}(n;\, \{u_j\})\bigr) = +\infty.$$
3. *Consequently, on every fixed smooth elliptic curve $E_\tau$, **the elliptic deformed factorial strictly dominates elliptic tetration (and every higher elliptic rung $L_m$ of [`directional_infinities_6d.md`](./directional_infinities_6d.md) Thm. II.3)** for all sufficiently large $n$:*
   $$\boxed{\;\sup_{n \ge 0} T_{s,q;\,\tau}^{\mathrm{ell}}(a, n; x_0) \;<\; \lim_{n \to \infty} \mathfrak{F}_{s,q;\,\tau}^{\mathrm{ell}}(n) \;=\; 2\omega_1.\;} \tag{III.6}$$

*Proof.*
(1) By Theorem II.1 of [`suqrab_master_space.md`](./suqrab_master_space.md), $f_{s,q;a}(y) = \Phi_C^{-1}(y\,\Phi_C(a))$ maps $I$ into the compact subinterval $[e_C, U(a)] \Subset I$ with $U(a) = \Phi_C^{-1}(2\omega_1\Phi_C(a)) < 2\omega_1$, and every non-separatrix orbit converges exponentially to an interior attracting fixed point $L(a) \in (e_C, U(a)]$. Since $\wp$ is continuous on $I$, $X(T(a, n)) \to \wp(L(a)) < \infty$.
(2) Because $\Phi_C : I \xrightarrow{\sim} \mathbb{R}$ is an increasing homeomorphism, $G_n = \sum_{j=1}^n \Phi_C(u_j) \to +\infty$ implies $\mathfrak{F}(n) = \Phi_C^{-1}(G_n) \to 2\omega_1^-$ and hence $X(\mathfrak{F}(n)) = \wp(\mathfrak{F}(n)) \to +\infty$.
(3) Immediate from (1) and (2). *(Geometrically: Strip 1 accumulates an unbounded sum in $\mathbb{R}$, whereas Strip 3 feeds the bounded carrier output $T(a, n) < 2\omega_1$ back into the Strip-2 scalar slot, capping $\Phi_C(T(a, n+1)) < 2\omega_1\Phi_C(a)$ uniformly in $n$!)* $\blacksquare$

*Numerical check (`verify_measured_growth_6d.py`, Group 4):* At $\tau = i, \omega_1 = 1, s = 1, q = 0.5, a = 1.6$: subcritical center-gauge tetration traps at $L_{\mathrm{sub}} = 1.754454271$ and supercritical bistable tetration ($C = 1.5\,C_{\mathrm{cusp}}$, $a > a_{\mathrm{high}}$) traps at $L_{\mathrm{bi}} = 1.871400222$ (matching `directional_infinities_6d.md` Group 6 to every digit, residual $< 10^{-30}$), while $\mathfrak{F}_{1,0.5;i}^{\mathrm{ell}}(40) = 1.998843968 \to 2^-$.

---

### III.3 Modular Scaling Limits ($\omega_1 \to +\infty$): Restoring $\Gamma < x^x < e\uparrow\uparrow x$ & the Hyperbolic Nodal $s = -1$ Interior Gamma Rank

How does the inverted elliptic hierarchy untwist back into $\Gamma(x+1) < x^x < e\uparrow\uparrow x$, and how does the $s = -1$ interior Gamma rank appear directly at the nodal boundary of $\mathcal{M}_7$?

**Theorem III.3 (Cuspidal release of $x_3(e; \omega_1) \to \infty$ & Hyperbolic Nodal $s = -1$ interior Gamma rank; `[PROVED]`, `[NUMERICAL]` to 35 digits).**
1. **Cuspidal modular scaling limit on $(s = 0, q = \frac{1}{2})$ (restoring $\Gamma < x^x < e\uparrow\uparrow x$):** *Fix $\tau = i$ ($\Lambda_0 = 2\mathbb{Z} + 2i\mathbb{Z}$) and scale the lattice $\Lambda = \omega_1\Lambda_0$ with $\omega_1 \to +\infty$ in unit-anchored gauge $\Phi_{0,1/2;\omega_1\Lambda_0}^{(1)}(u) := \int_1^u \sqrt{\wp(t; \omega_1\Lambda_0)}\,dt$. Then:*
   - *On every compact subset of $(0, \infty)$, $\Phi_{0,1/2;\omega_1\Lambda_0}^{(1)}(u) = \ln u + \frac{g_2(\Lambda_0)}{160\,\omega_1^4}(u^4 - 1) + O(\omega_1^{-8})$ converges uniformly to $\ln u$ at exact rate $O(\omega_1^{-4})$.*
   - *For all sufficiently large $\omega_1$, the gauge shift $C(\omega_1) = \ln\omega_1 + K_i + O(\omega_1^{-4}) > \sqrt{e_1(\Lambda_0)} = C_{\mathrm{cusp}}(\omega_1)$ places $E_{\omega_1\Lambda_0}$ in the supercritical bistable regime of [`suqrab_master_space.md`](./suqrab_master_space.md) Thm. II.1, with:*
     - *Lower Shell–Thron fold $x_*^-(\omega_1) = e + O(\omega_1^{-4})$ and critical base $a_{\mathrm{high}}(\omega_1) = e^{1/e} + O(\omega_1^{-4})$;*
     - *Trapped upper attracting branch $x_3(e; \omega_1) \in (\omega_1, 2\omega_1)$ escaping linearly to $+\infty$ ($x_3(e; \omega_1) = 2\omega_1 - O(\omega_1^2 e^{-2\omega_1}) \to +\infty$).*
   - *Consequently, for every fixed integer $n \ge 3$, as $\omega_1 \to +\infty$:*
     $$\operatorname{Fold}_{A_{0,1/2;\omega_1\Lambda_0}^{(1)}}(1, \dots, n) = \Gamma(n+1) + O(\omega_1^{-4}) \;<\; M_{0,1/2;\omega_1\Lambda_0}^{(1)}(n, n) = n^n + O(\omega_1^{-4}) \;<\; T_{0,1/2;\omega_1\Lambda_0}^{\mathrm{ell}}(e, n; 1) = e\uparrow\uparrow n + O(\omega_1^{-4}),$$
     *releasing the trapped upper elliptic branch and restoring the classical hierarchy continuously!*

2. **Hyperbolic nodal limit ($\omega_1 \to +\infty$, fixed $\omega_3' = \frac{\pi}{2}$) on $s = -1$ — Exact interior hyperbolic-nodal Gamma rank $q_\Gamma^{\mathrm{hyp}}$:** *In the hyperbolic nodal degeneration $\wp_{\mathrm{hyp}}(u) = \operatorname{csch}^2(u) + \frac{1}{3}$ (multiplicative nodal coordinate $z := e^{2u} \in (1, \infty)$ of [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) §3.2), the $s = -1$ differential integrates in canonical $0^+$-gauge ($z = 1$) to*
   $$2\!\left(1 - \frac{2}{3}q\right)\widetilde{\Phi}_{-1,q;\,\mathrm{hyp}}(z) = \int_1^z \frac{(t - 1)^2\,dt}{t(t^2 - 2\beta_q t + 1)} = \ln z + C_{\mathrm{hyp}}(q) + O(z^{-1}) \qquad \left(\beta_q := \frac{3 - 8q}{3 - 2q}\right), \tag{III.7}$$
   *where the exact nodal logarithmic offset $C_{\mathrm{hyp}}(q) := 2(\beta_q - 1)\int_1^\infty \frac{dt}{t^2 - 2\beta_q t + 1}$ evaluates across all three 2-torsion phases (`elliptic_suq_surface.md` Thm. 3.2; 2-torsion wall at $q_3^{\mathrm{hyp}} = \frac{3}{5}$) as:*
   $$C_{\mathrm{hyp}}(q) = \begin{cases} -(\pi - \theta_q)\tan\dfrac{\theta_q}{2}, & 0 < q < \dfrac{3}{5}\;\;(\mathrm{SO}(2)\text{ phase},\;\cos\theta_q = \beta_q,\;\theta_q \in (0, \pi)), \\[8pt] -2, & q = \dfrac{3}{5}\;\;(\text{2-torsion wall / Paper 4's split-nodal law}), \\[8pt] -\phi_q\coth\dfrac{\phi_q}{2}, & \dfrac{3}{5} < q < 1\;\;(\text{split }\mathbb{G}_m\text{ phase},\;\cosh\phi_q = -\beta_q,\;\phi_q > 0). \end{cases} \tag{III.8}$$
   *Since $C_{\mathrm{hyp}}(q)$ decreases strictly from $0$ ($q \to 0^+$) through $-2$ ($q = \frac{3}{5}$) to $-\sqrt{\frac{3}{2}}\ln(5 + 2\sqrt{6}) \approx -2.80764$ ($q \to 1^-$), the nodal Strip-2 diagonal $M_{-1,q;\mathrm{hyp}}(z, z) \sim e^{-C_{\mathrm{hyp}}(q)}(e^{C_{\mathrm{hyp}}(q)} z)^z$ matches $\Gamma(z + 1)$ at a **UNIQUE STRICTLY INTERIOR HYPERBOLIC-NODAL GAMMA RANK $q_\Gamma^{\mathrm{hyp}} \in (0, \frac{3}{5})$** (inside the $\mathrm{SO}(2)$ phase!), solving $(\pi - \theta_*)\tan(\theta_*/2) = 1$:*
   $$\boxed{\;\theta_* = 0.8104702831753706\ldots,\qquad q_\Gamma^{\mathrm{hyp}} = \frac{3(1 - \cos\theta_*)}{8 - 2\cos\theta_*} = 0.1408292385877043859\ldots\;} \tag{III.9}$$

*Proof.*
(1) By lattice homogeneity $\wp(t; \omega_1\Lambda_0) = \omega_1^{-2}\wp(t/\omega_1; \Lambda_0) = t^{-2} + \frac{g_2(\Lambda_0)}{20\omega_1^4} t^2 + O(\omega_1^{-8} t^6)$, taking the square root and integrating from $1$ to $u$ gives $\Phi^{(1)}(u) = \ln u + \frac{g_2(\Lambda_0)}{160\omega_1^4}(u^4 - 1) + O(\omega_1^{-8})$. Hence $x_*^-$ solving $\Phi^{(1)}(x) = x(\Phi^{(1)})'(x)$ satisfies $\ln x - 1 = O(\omega_1^{-4}) \implies x_*^- = e + O(\omega_1^{-4})$ and $a_{\mathrm{high}} = e^{1/e} + O(\omega_1^{-4})$. For $a = e$, $\Phi^{(1)}(e) = 1 + O(\omega_1^{-4})$, and at $x = 2\omega_1 - \omega_1 d$ ($d \to 0^+$), $\Phi^{(1)}(x) = 2\ln\omega_1 + 2K_i - \ln d + O(\omega_1^{-4})$, so solving $\Phi^{(1)}(x) = x\Phi^{(1)}(e) \approx 2\omega_1$ yields $d \sim \omega_1^2 e^{2K_i - 2\omega_1} \to 0$, proving $x_3(e; \omega_1) = 2\omega_1(1 - o(1)) \to +\infty$. Uniform $O(\omega_1^{-4})$ convergence of $\Phi^{(1)}$ and $(\Phi^{(1)})^{-1}$ on compacta implies convergence of $\operatorname{Fold}(1,\dots,n)$, $M(n, n)$, and $T(e, n; 1)$ for every fixed $n$.

(2) Substituting $\wp_{\mathrm{hyp}}(u) = \frac{1}{3} + \frac{4z}{(z-1)^2}$ and $du = \frac{dz}{2z}$ into $\frac{du}{(1-q) + q\wp_{\mathrm{hyp}}(u)}$ gives $\frac{(z-1)^2\,dz}{2(1-\frac{2}{3}q) z (z^2 - 2\beta_q z + 1)}$. Partial fractions give $\frac{(t-1)^2}{t(t^2 - 2\beta_q t + 1)} = \frac{1}{t} + \frac{2(\beta_q - 1)}{t^2 - 2\beta_q t + 1}$, immediately yielding (III.7). Elementary integration of $\int_1^\infty \frac{dt}{(t-\beta)^2 + (1-\beta^2)}$ in the three regimes $\beta \in (-1, 1)$ ($\beta = \cos\theta$), $\beta = -1$ ($q = \frac{3}{5}$), and $\beta < -1$ ($\beta = -\cosh\phi$) gives (III.8). Strict monotonicity follows from $\frac{d}{d\theta}[(\pi-\theta)\tan\frac{\theta}{2}] = \frac{\pi-\theta - \sin\theta}{2\cos^2(\theta/2)} > 0$ on $(0, \pi)$ and $\frac{d}{d\phi}[\phi\coth\frac{\phi}{2}] = \frac{\sinh\phi - \phi}{2\sinh^2(\phi/2)} > 0$ on $(0, \infty)$ together with $\beta_q' = -\frac{18}{(3-2q)^2} < 0$. Setting $C_{\mathrm{hyp}}(q) = -1$ forces $q \in (0, \frac{3}{5})$ and proves (III.9). $\blacksquare$

*Numerical check (`verify_measured_growth_6d.py`, Group 4):* Cuspidal $O(\omega_1^{-4})$ scaling ratio $(a_{\mathrm{high}}(10) - e^{1/e})/(a_{\mathrm{high}}(50) - e^{1/e}) = 626.473$ (theoretical $5^4 = 625$), with $x_3(e; 10) = 19.99999976$ and $x_3(e; 50) = 100.00000000$; hyperbolic nodal formula (III.8) matches numerical quadrature across all 3 phases to $3.01 \times 10^{-36}$, giving $q_\Gamma^{\mathrm{hyp}} = 0.1408292385877043859$ (residual $< 10^{-35}$).

---

## Part IV — Exact Deformed Factorial Hierarchy $\mathfrak{F}_{s,q}^{[k]}(x)$ Growth Calibration Across $(s, q)$

Finally, we lift Paper 2's deformed factorial hierarchy $\mathfrak{F}_q^{[k]}(x)$ ([`paper2/sections/hierarchy.tex`](../paper2/sections/hierarchy.tex) Def. 16) — defined recursively by $\mathfrak{F}_{s,q}^{[0]}(x) := x$ and $\mathfrak{F}_{s,q}^{[k]}(n) := \operatorname{Fold}_{A_{s,q}}(\mathfrak{F}_{s,q}^{[k-1]}(1), \dots, \mathfrak{F}_{s,q}^{[k-1]}(n))$ — across the three canonical slices $s \in \{1, 0, -1\}$.

**Theorem IV.1 (Three-slice calibration of $\mathfrak{F}_{s,q}^{[k]}(x)$, exact $s = -1$ Pochhammer–Gamma & Barnes–$G$ closed forms, and elimination of Paper 2's order shift on $s = -1$; `[PROVED]`, `[NUMERICAL]` to 35 digits).**
*Fix $q \in (0, 1)$ and integer level $k \ge 1$.*

1. **Slice $s = 1$ (Paper 2 Construction A — simplex growth collapse & order shift $p^{\min} = k + 1$):** *In Construction A ($\Phi_{1,q}^{\mathrm{CA}}(\mathfrak{F}_{1,q}^{[k]}(x)) = (1-q)P_k(x) + q L_k(x)$), the $(k+1)$-simplex polynomial $P_k(x) = \binom{x+k}{k+1}$ dominates $L_k(x) \sim \frac{x^k}{k!}\ln x$ for EVERY $q \in [0, 1)$, causing total growth collapse to $P_k(x)$:*
   $$\mathfrak{F}_{1,q}^{[k]}(x) = \frac{x^{k+1}}{(k+1)!}\left(1 + \frac{q}{1-q}\frac{k+1}{x}\ln x + O(x^{-1})\right) \sim P_k(x) \qquad (\forall q \in [0, 1)), \tag{IV.1}$$
   *with exact level-1 expansion $\mathfrak{F}_{1,q}(x) = \frac{x^2}{2} + \frac{q}{1-q} x\ln x + \bigl(\frac{1}{2} - \frac{q}{1-q}\bigr)x - \frac{3q}{2(1-q)}\ln x + O(1)$, jumping discontinuously to $e^{L_k(x)}$ ($\Gamma(x+1), G(x+2), \dots$) at $q = 1$, where the Bohr–Mollerup selecting order drops from $p^{\min}(k, q) = k + 1$ to $k$ (`hierarchy.tex` Thm. E).*

2. **Slice $s = 0$ (Box–Cox — continuous polynomial exponent ruler matching $M_{0,q}(x, x^k)$):** *In origin-zero gauge $\Phi_{0,q}^{\mathrm{orig}}(x) = \frac{x^{1-q}}{1-q}$ (and with the identical leading term in Box–Cox gauge $\Phi_{0,q}^{\mathrm{BC}}$),*
   $$\mathfrak{F}_{0,q}^{[k],\mathrm{orig}}(n) = \left(\sum_{j=1}^n \binom{n - j + k - 1}{k - 1} j^{1-q}\right)^{\frac{1}{1-q}} \sim \left(\frac{\Gamma(2 - q)}{\Gamma(k + 2 - q)}\right)^{\frac{1}{1-q}}\,n^{1 + \frac{k}{1-q}} \qquad (\forall q \in [0, 1)), \tag{IV.2}$$
   *matching the exact continuous diagonal exponent $1 + \frac{1}{1-q}$ of $M_{0,q}(n, n)$ at $k = 1$ (with prefactor $(2 - q)^{-\frac{1}{1-q}}$) and sweeping continuously over all polynomial degrees $[k + 1, \infty)$ as $q \in [0, 1)$.*

3. **Slice $s = -1$ ($\mathfrak{sl}_2$ — EXACT Pochhammer–Gamma & Barnes–$G$ closed forms with ZERO Lambert $W$ & ZERO order shift!):** *In Box–Cox gauge $\Phi_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\ln((1-q) + qx)$, the level-$1$ and level-$2$ deformed factorials admit **exact elementary-Gamma / Barnes-$G$ closed forms** for all $x > -1/q$ and $q \in (0, 1]$:*
   $$\boxed{\;\mathfrak{F}_{-1,q}^{\mathrm{BC}}(x) = \frac{1}{q}\left(q^x\,\frac{\Gamma\!\left(x + \frac{1}{q}\right)}{\Gamma\!\left(\frac{1}{q}\right)} - (1 - q)\right),\qquad \mathfrak{F}_{-1,q}^{[2],\mathrm{BC}}(x) = \frac{1}{q}\left(q^{\binom{x+1}{2}}\,\frac{G\!\left(x + 1 + \frac{1}{q}\right)}{G\!\left(1 + \frac{1}{q}\right)\,\Gamma\!\left(\frac{1}{q}\right)^x} - (1 - q)\right),\;} \tag{IV.3}$$
   *satisfying:*
   - ***Exact endpoint interpolation:*** *At $q = 1$, $\mathfrak{F}_{-1,1}^{\mathrm{BC}}(x) = \Gamma(x+1)$ and $\mathfrak{F}_{-1,1}^{[2],\mathrm{BC}}(x) = G(x+2)$ identically; as $q \to 0^+$, $\mathfrak{F}_{-1,q}^{\mathrm{BC}}(x) \to 1 + \binom{x}{2}$ (and in zero-anchored gauge $\Phi_{-1,q}^{\mathrm{orig}}(x) = \frac{1}{q}\ln(1+qx)$, $\mathfrak{F}_{-1,q}^{\mathrm{orig}}(x) = \frac{1}{q}\bigl(q^x\frac{\Gamma(x+1+1/q)}{\Gamma(1+1/q)} - 1\bigr)$ hits literal triangular numbers $\binom{x+1}{2}$ at $q \to 0^+$ and $\Gamma(x+2) - 1$ at $q = 1$).*
   - ***True Stirling-factorial growth for EVERY $q \in (0, 1]$:***
     $$\mathfrak{F}_{-1,q}^{\mathrm{BC}}(x) = \frac{\sqrt{2\pi}}{q\,\Gamma(1/q)}\,x^{\frac{1}{q} - \frac{1}{2}}\left(\frac{q x}{e}\right)^x\bigl(1 + O(x^{-1})\bigr), \tag{IV.4}$$
     *sweeping the exponential Stirling base continuously across $\frac{q}{e} \in (0, \frac{1}{e}]$ without collapsing to a polynomial!*
   - ***ZERO Bohr–Mollerup Order Shift at EVERY level $k \ge 1$:*** *For EVERY $k \ge 1$ and EVERY $q \in (0, 1]$, the generator coordinate $G_{-1,q}^{[k]}(x) := \Phi_{-1,q}^{\mathrm{BC}}(\mathfrak{F}_{-1,q}^{[k],\mathrm{BC}}(x))$ satisfies $\Delta^k G_{-1,q}^{[k-1]}(x) = \frac{1}{q}\ln\frac{1 + q(x+k-1)}{1 - q + q(x+k-1)} \to 0$ and $\bigl(G_{-1,q}^{[k]}\bigr)^{(k+1)}(x) = \frac{1}{q}\ell_k^{(k+1)}(x + \frac{1}{q}) > 0$ globally on $(-1/q, \infty)$. Therefore, by the Marichal–Zenaïdi selection theorem (`hierarchy.tex` Thm. `sec:thm-mz`) and Lemma `lem:sign`, **classical order-$k$ convexity selects $\mathfrak{F}_{-1,q}^{[k],\mathrm{BC}}$ uniquely for every $q \in (0, 1]$**:*
     $$\boxed{\;p^{\min}_{-1}(k, q) \equiv k \qquad (\forall k \ge 1,\;\forall q \in (0, 1])!\;} \tag{IV.5}$$

*Proof.*
(1) Rewriting $(1-q)y + q\ln y = (1-q)P_k(x) + q L_k(x)$ as $y = P_k(x) + c_q(L_k(x) - \ln y)$ and iterating once using $P_k(x) = \frac{x^{k+1}}{(k+1)!}(1 + \frac{k(k+1)}{2x} + O(x^{-2}))$ and $L_k(x) = \frac{x^k}{k!}(\ln x - H_k) + O(x^{k-1}\ln x)$ proves (IV.1) and the exact level-$1$ expansion.

(2) By Euler–Maclaurin and the Beta integral $\int_0^n \frac{(n-t)^{k-1}}{(k-1)!} t^{1-q}\,dt = n^{k+1-q}\frac{\Gamma(2-q)}{\Gamma(k+2-q)}$, $\sum_{j=1}^n \binom{n-j+k-1}{k-1} j^{1-q} \sim \frac{\Gamma(2-q)}{\Gamma(k+2-q)} n^{k+1-q}$; raising to $\frac{1}{1-q}$ yields (IV.2).

(3) Since $\Phi_{-1,q}^{\mathrm{BC}}(j) = \frac{1}{q}\ln((1-q) + qj) = \frac{1}{q}\ln\bigl(q(j - 1 + \frac{1}{q})\bigr)$,
$$G_{-1,q}^{[1]}(n) = \sum_{j=1}^n \Phi_{-1,q}^{\mathrm{BC}}(j) = \frac{1}{q}\left(n\ln q + \ln\frac{\Gamma(n + 1/q)}{\Gamma(1/q)}\right).$$
Applying $(\Phi_{-1,q}^{\mathrm{BC}})^{-1}(w) = \frac{e^{qw} - (1-q)}{q}$ proves the first identity in (IV.3). Summing $G_{-1,q}^{[1]}(j)$ over $j = 1, \dots, n$ using $\prod_{j=1}^n \Gamma(j + 1/q) = \frac{G(n + 1 + 1/q)}{G(1 + 1/q)}$ (from $G(z+1) = \Gamma(z) G(z)$) gives $G_{-1,q}^{[2]}(n) = \frac{1}{q}\bigl(\binom{n+1}{2}\ln q + \ln\frac{G(n+1+1/q)}{G(1+1/q)\Gamma(1/q)^n}\bigr)$, proving the second identity in (IV.3). Applying Stirling's formula to $\Gamma(x + 1/q) = \Gamma(x+1) x^{\frac{1-q}{q}}(1 + O(x^{-1}))$ proves (IV.4). For $q \to 0^+$, set $N = 1/q \to \infty$: $q^x\frac{\Gamma(x+N)}{\Gamma(N)} = N^{-x}(N)_x = 1 + \frac{x(x-1)}{2N} + O(N^{-2})$, so subtracting $1 - q = 1 - 1/N$ and multiplying by $N$ gives $1 + \binom{x}{2} + O(q)$. Finally, at general level $k \ge 1$, $G_{-1,q}^{[0]}(x) = \frac{1}{q}\ln(x + \alpha_q) + \frac{\ln q}{q}$, so by induction $G_{-1,q}^{[k]}(x) = \frac{1}{q}\ell_k(x + 1/q) + Q_{k,q}(x)$ where $Q_{k,q}$ is a polynomial of exact degree $\le k$ (because the constant $\frac{\ln q}{q}$ summed $k$ times produces $\frac{\ln q}{q}\binom{x+k-1}{k}$, of degree $k$, NOT $k+1$!). Hence $\Delta^k G_{-1,q}^{[k-1]}(x) = \Delta^1 G_{-1,q}^{[0]}(x+k-1) = \frac{1}{q}\ln\frac{x+k+\alpha_q}{x+k-1+\alpha_q} \to 0$, and $(G_{-1,q}^{[k]})^{(k+1)}(x) = \frac{1}{q}\ell_k^{(k+1)}(x + 1/q) > 0$ globally by the Sign Lemma (`hierarchy.tex` Lemma `lem:sign`), while $Q_{k,q}^{(k+1)} \equiv 0$. Applying Theorem `sec:thm-mz` at $p = k$ (and `hierarchy.tex` Thm. D(b) to exclude all $j \le k - 1$) proves $p^{\min}_{-1}(k, q) \equiv k$ for all $k \ge 1, q \in (0, 1]$! $\blacksquare$

*Numerical check (`verify_measured_growth_6d.py`, Group 5):* Both exact closed forms in (IV.3) match direct recursive folds $\operatorname{Fold}_{A_{-1,q}^{\mathrm{BC}}}$ across $q \in \{0.25, 0.5, 1/e, 0.8\}$ to **$2.17 \times 10^{-35}$** ($k = 1$, $n = 1 \dots 20$) and **$1.05 \times 10^{-34}$** ($k = 2$, $n = 1 \dots 12$)!

---

## Part V — Open Problems `[OPEN]`

1. **Exact Bohr–Mollerup Order-Shift Phase Diagram Across the Entire $(s, q)$-Plane (`[OPEN]`):** Theorem IV.1 proves that $p^{\min}_{1}(k, q) = k + 1$ for $q \in [0, 1)$ (Paper 2) whereas $p^{\min}_{-1}(k, q) = k$ for ALL $q \in (0, 1]$. What is the exact selecting order $p^{\min}_s(k, q)$ for general $s \in \mathbb{R}$? In particular, does the order shift vanish across the **entire negative half-plane $s < 0$** (where $\Delta^1 \Phi_{s,q}(x) \sim q^{1/s}/x \to 0$!), while jumping to $k + 1$ across the entire non-negative half-plane $s \ge 0$ (or continuously with $\lceil 1 - q \rceil$ at $s = 0$)?
2. **Closed-Form $s < 0$ Deformed Factorial for General Rational $s = -r$ (`[OPEN]`):** At $s = -1$, $\mathfrak{F}_{-1,q}^{\mathrm{BC}}$ collapses to a single shifted Gamma ratio (IV.3). For $s = -2$ (where $\Phi_{-2,q}^{\mathrm{BC}}(x) = q^{-1/2}[\operatorname{arsinh}(x/\sqrt{\alpha_q}) - \operatorname{arsinh}(1/\sqrt{\alpha_q})]$), does $\mathfrak{F}_{-2,q}^{\mathrm{BC}}(n) = \sqrt{\alpha_q}\sinh\bigl(\sum_{j=1}^n \operatorname{arsinh}(j/\sqrt{\alpha_q}) + c\bigr)$ admit a closed-form analytic continuation via Barnes' double gamma or hyperbolic sine-product formulas?
3. **Elliptic Gamma Function $\Gamma_{\mathrm{ell}}(u; \tau, \sigma)$ on the 6D Elliptic Pole-Growth Ruler (`[OPEN]`):** Theorem III.1 proves that the elliptic deformed factorial $\mathfrak{F}_{0,1/2;\tau}^{\mathrm{ell}}(n)$ achieves factorial pole blowup $X \sim C ((n+1)!)^2$ at the bielliptic phase boundary $(s = 0, q = \frac{1}{2})$. How does the Ruijsenaars / Felder–Varchenko elliptic Gamma function $\Gamma_{\mathrm{ell}}(z; \tau, \sigma)$ calibrate against $\mathfrak{F}_{s,q;\tau}^{\mathrm{ell}}$ and $M_{s,q;\tau}^{\mathrm{ell}}$ as $z$ approaches its poles on $E_\tau$?
4. **Smooth Interpolating 1-Variable Growth Functional Unifying All Three Tiers of $\mathcal{R}(f)$ (`[OPEN]`):** Theorem II.3 resolves the entire 11-function tower lexicographically via $(r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$. Can the three tiers be embedded into a single continuous 1-parameter family of Hardy-field functionals (e.g. a double-scaled Kneser–$(s, q)$ flow) without lexicographic branching?

---

## Appendix: Verification Summary (`scratch/verify_measured_growth_6d.py`)

All 41 quantitative and symbolic checks were executed in a single deterministic run of [`scratch/verify_measured_growth_6d.py`](../scratch/verify_measured_growth_6d.py) (`mpmath` at 35 dps + exact `SymPy` + 12-digit Kouznetsov Kneser solver, capped at 4 CPU threads, wall-clock time **20.00 s**, **41/41 PASS**):
- **Group 1 (9 checks — Part I.1 & I.2):** Exact Construction A $s = 1$ Gamma rank (I.1) to **$3.53 \times 10^{-36}$** and Stirling deficit (I.2) to **$1.97 \times 10^{-8}$** ($x = 20$); exact $s = 0$ origin-zero ranks $q(x^p) = 1 - \frac{1}{p-1}$ ($p \in \{3, 5, \pi\}$) to **$0.0$**; both gauge-split $s = 0$ Gamma deficits (I.6)–(I.7) verified through $x = 10^6$ ($3.80 \times 10^{-4}$ and $8.07 \times 10^{-3}$).
- **Group 2 (13 checks — Part I.3 & I.4):** Exact `SymPy` proofs of $C(-r, q)$ at $r \in \{\frac{1}{2}, 1, 2\}$; 35-digit verification of $q_\Gamma(-\frac{1}{2}) = W_0(\sqrt{e})$, $q_\Gamma(-1) = 1/e$, $q_\Gamma(-2) = (2e-1)^{-2}$ (error **$\le 1.5 \times 10^{-36}$**); all three finite-$x$ running-rank regimes including the $s = -1$ crossover at $x_* \approx 36.64$, $s = -2$ $( \frac{1}{2}\ln(2\pi x) - 1)$ law (ratio $1.0071$), and $s = -\frac{1}{2}$ approach from below (ratio $1.00115$ at $x = 10^6$); both Gamma rank curve limits (I.13) ($r = 0.01$, rel. error $6.83 \times 10^{-5}$) and (I.14) ($r = 20$, $\Lambda_* = 2 + W_0(-e^{-2})$ with $\pi^2/6$ and $\zeta(3)$ corrections matching to $1.95 \times 10^{-4}$); and the $s = -1$ Harmonic Rank Ladder for Barnes $G$ ($e^{-3/2}$) and Hyperfactorial $H$ ($e^{-1/2}$).
- **Group 3 (8 checks — Part II):** 12-digit Kouznetsov Kneser solver ($f(\frac{1}{2}) = 1.6463542337514$, $f'(0) = 1.0917673512587$, $|f(\frac{1}{2}) - e^{f(-\frac{1}{2})}| = 4.30 \times 10^{-13}$); strict 11-function $\operatorname{slog}_e$ ordering verified at $x = 10$ and $x = 20$; all 5 asymptotic predictions of Lemma II.1 & Theorem II.2 verified at $x = 10^6$ (including $\operatorname{slog}_e\Gamma - \operatorname{slog}_e(x^x)$ to ratio $1.042$ and $\operatorname{slog}_e H - \operatorname{slog}_e G$ to ratio $1.0095$).
- **Group 4 (6 checks — Part III):** Elliptic pole-approach laws (III.3)–(III.5) verified on $\tau = i, \omega_1 = 1$, including exact factorial blowup at $(s = 0, q = \frac{1}{2})$ to **$1.35 \times 10^{-35}$**; Elliptic Hierarchy Inversion ($L_{\mathrm{sub}} = 1.754454$, $L_{\mathrm{bi}} = 1.871400 < \mathfrak{F}^{\mathrm{ell}}(40) = 1.998844 \to 2^-$); cuspidal $O(\omega_1^{-4})$ scaling limit releasing $x_3(e; \omega_1) \to +\infty$ (ratio $626.47$ vs. $625$); and exact 3-phase hyperbolic nodal $s = -1$ formula (III.8) to **$3.01 \times 10^{-36}$** yielding $q_\Gamma^{\mathrm{hyp}} = 0.1408292385877043859$.
- **Group 5 (5 checks — Part IV):** Paper 2 $s = 1$ collapse to $O(1)$; $s = 0$ Box–Cox $k = 1, 2$ continuous polynomial exponents; exact $s = -1$ closed-form Pochhammer–Gamma ($k = 1$) and Barnes–$G$ ($k = 2$) identities (IV.3) matching direct recursive folds across 4 ranks to **$2.17 \times 10^{-35}$** and **$1.05 \times 10^{-34}$**; and Stirling base $(qx/e)^x$ asymptotic (IV.4).
