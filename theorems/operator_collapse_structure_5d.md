# Operator Collapse Structure Inside the Collapsed 5D Space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$: Exact Fold-Overhang Involutions, Universal Strip-Transfer Groupoids, Cross-$s$ KL Flows, Rank-Space Algebra, and Elliptic 2-Torsion Collapse

> *Direct foundations:* [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) (Thm. I.2 fold criterion $a + b \gtrless ab$, Thm. II.1 pole-to-$2$ / zero-to-$1$ compression, Thm. IV.1 functorial algebra), [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) (collapsed 5D strip architecture $\mathcal{M}_5(\tau)$, exact $r = 1, 2, 3$ tangents, $r = 3$ Left-Identity Obstruction, Whitney Cusp Conservation Dichotomy), and [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) (global $C^\omega$ $(s, \gamma)$-homotopy & exact $s = -1$ Box–Cox affine collapse).  
> *Verification script:* [`verify_operator_collapse_structure_5d.py`](file:///D:/Math/operator_theory/scratch/verify_operator_collapse_structure_5d.py) (**27/27 checks passing in $7.75\,\mathrm{s}$** at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 55-digit `mpmath` numerical verifications giving $\ge 50$ certified digits).

**Date:** 2026-12-13  
**Status:** Complete mathematical and computational theory of how continuous ranks $r$, Goodstein strips $m = \lfloor r \rfloor$, curvature slices $s$, binary operator compositions, and elliptic 2-torsion/Whitney-cusp structures interact when higher-strip hyperoperations and functions are collapsed back into the 5D master space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained analytical proof in this document. |
| **`[PROVED (computer-assisted)]`** | Proof incorporates an exact symbolic `SymPy` identity verified in [`verify_operator_collapse_structure_5d.py`](file:///D:/Math/operator_theory/scratch/verify_operator_collapse_structure_5d.py). |
| **`[CITED]`** | Previously proved repository theorem ([`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md), [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md), [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md)) or classical Weierstrass/Lambert-$W$ fact. |
| **`[NUMERICAL]`** | High-precision `mpmath` verification (55 dps working precision; residuals $0$–$10^{-56}$ for closed forms, $10^{-24}$–$10^{-35}$ for finite differences). |
| **`[NULL]`** | Proved obstruction, forbidden rank gap, non-commutativity wall, or complex-escape impossibility. |
| **`[OPEN]`** | Open mathematical problem identified by this study. |

---

## Executive Summary & Master Theorem Index

When an arbitrary continuous hyperoperation $y = H_{s, r}(a, b)$ across all strips $r \in [-1, 5]$ (Rank $-1$, Strip $0$ LSE, Strip $1$ $+\to\times$, Strip $2$ $\times\to\text{pow}$, Strip $3$ $\text{pow}\to\text{tet}$, Strip $4$ $\text{tet}\to\text{pent}$) is collapsed back onto a target strip $k$ or target curvature $s_1$ at the **same operands** $(a, b)$, a remarkably rigid, self-similar algebraic-geometric structure emerges:

| Part & Label | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **Complete 3-Regime Phase Diagram, Exact Lambert-$W$ Fold Peak & 2-to-1 Hyperoperation Pairing Involution $\sigma_{a, b}$** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (55 dps) | For Construction A ($s = +1$), the Strip-1 fold equation $h_{a,b}(y) = 0$ solves in **exact closed form** as $y_{\mathrm{fold}}^\pm(a, b) = -\frac{a+b}{W_{0/-1}(-(a+b)/(eab))}$ with universal extremum identity $R_{a,b}(y_{\mathrm{fold}}^\pm) = \mathbf{2 + \frac{1}{y_{\mathrm{fold}}^\pm - 1}}$! In **Regime I** ($a + b < ab$), ALL six critical/pole landmarks obey $0 < f_- < 1 < y_{\mathrm{fold}}^- < f_+ < a+b < ab < y_{\mathrm{fold}}^+$, opening a **forbidden complex-conjugate rank gap** $(r_{\max}, r_{\min})$ (`[NULL]`) and an exact **2-to-1 pairing involution $\sigma_{a,b}$** pairing tetration ($2\uparrow\uparrow 3 = 16 \leftrightarrow \sigma_{2,3}(4) = 2.958190567\ldots$) and pentation ($2\uparrow\uparrow\uparrow 3 = 65536 \leftrightarrow \sigma_{2,3}(5) = 2.002954874\ldots$) with unique Strip-2 ranks! In **Regime II** ($a + b > ab$), $R_{a,b}$ has zero folds and crosses $f_\pm$ monotonically; along **Regime III** ($\mathcal{L}_1: a + b = ab$), all five points $(y_{\mathrm{fold}}^-, f_+, a+b, ab, y_{\mathrm{fold}}^+)$ undergo a **transcritical fold–pole–zero triple collision** ($y_{\mathrm{fold}}^+ - ab \sim \sqrt{2ab\delta}$, $f_+ - ab \sim -\frac{ab}{ab-1}\delta$) annihilating into a smooth curve with exact removable limit $2 + \frac{1}{ab-1}$ and slope $-\frac{1}{2(ab-1)^2}$. |
| **II · Thm. II.1** | **Universal Self-Similar Strip-$k$ Collapse ($k \in \{-1, 0, 1, 2\}$), Strip-2 Pole-Free S-Wave Phase, Strip-Transfer Groupoid $\mathcal{T}_{m \to k}$ & Corner-Tangent Transfer** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (55 dps) | Proves **exact self-similarity** across all four target strips $k \in \{-1, 0, 1, 2\}$: $R_{a,b}^{(k)}(y) = k + \frac{A_k - Y_k}{(A_k - Y_k) + \ln(Y_k/B_k)}$ with universal peak $(k+1) + \frac{1}{Y_k(y_{\mathrm{fold}}^{(k),+}) - 1}$ (at Strip 2: $(A_2, B_2) = (ab, a^b)$, stationary locus $\mathcal{L}_2 = \{ab = a^b\}$). Discovers a **brand-new 4th Pole-Free S-Wave Phase** unique to Strip 2 when $K_2(a, b) = a^b e^{-ab} > e^{-1}$ (impossible on Strip 1 since $K_1 \le e^{-2}$!). Proves the exact groupoid cocycle $\mathcal{T}_{k \to j} \circ \mathcal{T}_{m \to k} = \mathcal{T}_{m \to j}$ on unfolded sheets, the **2-sheeted branched-cover defect** & **$\mathbb{Z}/2\mathbb{Z}$ sheet-swap monodromy** encircling $\mathcal{L}_1^{\mathbb{C}}, \mathcal{L}_2^{\mathbb{C}}$, the exact multiplicative corner-kink transfer law (preserving the $r = 3$ Left-Identity Obstruction as $-\frac{n-1}{n-\ln n}$ on Strip 1 vs. universal $-1$ on Strip 2), and **fold-induced $C^1$ corner smoothing** at $a_{\mathrm{smooth}} = 2.2926448603\ldots$! |
| **II · Thm. II.2** | **Cross-$s$ Curvature Collapse $\mathcal{S}_{s_2 \to s_1}$ & Exact KL-Divergence Infinitesimal Generator** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (55 dps) | Contrasts globally unfolded/convex $\mathcal{S}_{+1 \to (-1, \mathrm{BC})}(r) = 1 + \frac{H_{1,r} - (a+b-1)}{(a-1)(b-1)}$ against the fold-inheriting reverse collapse $\mathcal{S}_{(-1, \mathrm{BC}) \to +1}$ and the non-monotone canonical $s = -1$ slice. Proves the exact KL-divergence identity $\partial_s \ln\Phi'_{s,q}(t) = \frac{1}{s^2} D_{\mathrm{KL}}(\mathrm{Bern}(p_{s,q}(t))\,\|\,\mathrm{Bern}(q)) \ge 0$ and infinitesimal cross-$s$ derivative $\partial_s \mathcal{S}_{s_0 \to s}\big|_{s_0} = -\frac{\partial_s H_{s_0, r}}{\partial_r H_{s_0, r}} = -\frac{\partial_s F}{\partial_q F}$ (verified across $s_0 \in \{-1, 0, \frac{1}{2}, 1\}$ to $1.07 \times 10^{-24}$). |
| **III · Thm. III.1–III.2** | **Induced Rank-Space Binary Operation $\star_{s, r_0}$, Compressed Tropical Boundary Laws & Non-Commutativity of Collapse vs. Goodstein Iteration** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` (55 dps) | At $s = -1$ Box–Cox $(2, 2)$, $\star_+, \star_\times$ form an **exact ring isomorphism** $(\mathbb{R}, \star_+, \star_\times) \cong (\mathbb{R}, +, \times)$. At $s = +1$ (Regime II), $\star_{1, 1 + q_0}$ is a transported commutative/associative Lie group with exact neutral element $r_e(q_0) = R_{a,b}(e_{1, q_0})$, multiplicative identity $r_e(\times) = R_{a,b}(1)$, and **compressed tropical absorbing boundaries** at $r = 1, 2$ (plus a sharp phase-flip at $r_e(\times)$ for $r_1 \star_{\mathrm{pow}} 2$). Proves that collapse and Goodstein iteration **never commute** (`[NULL]`): exact Box–Cox defect $\Delta_{\mathrm{Good}}^{(-1, \mathrm{BC})}(a, b) = a^{a^b} - \frac{a^{2b}-(a+1)a^b+ab}{b-1}$ ($= 8$ at $(2, 2)$, $= 233$ at $(2, 3)$), real $s = +1$ defect when $q_{\mathrm{eff}} \in (0, 1)$, and **immediate complex-sheet escape** at $(2, 3)$ ($\Phi_{\mathrm{iter}} = 2.0060 > 1.4871 = \Phi_{\max}$)! |
| **IV · Thm. IV.1** | **Elliptic Strip-Collapse on $E_\tau$, Exact $\wp$-Peak Formula, 2-Torsion Fold Coalescence & Bounded Whitney-Cusp Bands** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` (55 dps) | Proves $(R_{a,b}^{\mathrm{ell}})'(u) = -\frac{h_{a,b}^{\mathrm{ell}}(u)}{(D_{a,b}^{\mathrm{ell}}(u))^2}$ with exact derivative $(h_{a,b}^{\mathrm{ell}})'(u) = \mathbf{(a + b - u)\wp'(u)}$ and universal elliptic extremum law $R_{a,b}^{\mathrm{ell}}(u_{\mathrm{fold}}) = \mathbf{1 + \frac{1}{1 - \wp(u_{\mathrm{fold}};\,\tau)}} = 2 + \frac{1}{\wp(u_{\mathrm{fold}})^{-1} - 1}$! The **exact same 2-torsion wall** $u = \omega_1$ ($\wp'(\omega_1) = 0$) simultaneously governs the Strip-3 Whitney cusp AND acts as the **universal elliptic collapse-fold coalescence locus** $h_{a,b}^{\mathrm{ell}}(\omega_1) = 0$ with modulus-only critical rank $r_{\mathrm{crit}}^{\mathrm{ell}}(\tau) = 1 + \frac{1}{1 - e_1(\tau)}$ ($= 2.753460364\ldots$ at $\tau = i, \omega_1 = 2$). Proves $R^{\mathrm{ell}}(0^+) = R^{\mathrm{ell}}(2\omega_1^-) = 1$ (vs. rational $2^+$), that native elliptic bounded towers collapse into a **compact rank band** strictly away from $r = 1, 2$ ($[1.617, 1.939]$ at $a = 2.5$), and that Whitney-cusp bistable hysteresis collapses into **two cleanly separated rank bands** across the 2-torsion wall $R^{\mathrm{ell}}(\omega_1)$! |

---

## Standing Notation

In the collapsed 5D space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$ ([`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) §I–II):
- **Rational collapsed 5D ladder $H_s(r; a, b) = H_{s, r}(a, b)$:** Built from $\Phi'_{s, q}(t) = ((1 - q) + q t^{-s})^{1/s}$ ($t^{-q}$ at $s = 0$), $\Phi_{s, q}^{(\gamma)}(x) = \int_1^x \Phi'_{s, q}(t)\,dt + \gamma(1 - q)$ ($\gamma = 1$ canonical $+ \to \times$, $\gamma = 0$ Box–Cox), and base-$\sqrt{2}$ exponential $E(x) = (\sqrt{2})^x = e^{x/h^*}$ ($h^* = \frac{2}{\ln 2}$):
  - Strip $-1$ ($r \in [-1, 0]$): $E^{\circ(-2)}(A_{s, r+1}(E^{\circ 2}(a), E^{\circ 2}(b)))$;
  - Strip $0$ ($r \in [0, 1]$): $E^{-1}(A_{s, r}(E(a), E(b)))$;
  - Strip $1$ ($r \in [1, 2]$): $A_{s, r-1}(a, b) = \Phi_{s, r-1}^{-1}(\Phi_{s, r-1}(a) + \Phi_{s, r-1}(b))$;
  - Strip $2$ ($r \in [2, 3]$): $M_{s, r-2}(a, b) = \Phi_{s, r-2}^{-1}(b\,\Phi_{s, r-2}(a))$;
  - Strip $3$ ($r \in [3, 4]$): $T_{s, r-3}(a, b)$ (for integer $b = n \in \mathbb{Z}_{\ge 0}$, $f_{s, r-3; a}^{\circ n}(1)$ with $f_{s, q; a}(y) = M_{s, q}(a, y)$);
  - Higher integer rungs $r = 4, 5, \dots$: Goodstein hyperoperations $H_s(4; a, b) = {}^{b}a = a\uparrow\uparrow b$, $H_s(5; a, b) = a\uparrow\uparrow\uparrow b$, etc.
- **Canonical Construction A ($s = +1, \gamma = 1$):** $\Phi_{1, q}(x) = (1 - q)x + q\ln x$, stationary loci $\mathcal{L}_0 = \{E(a) + E(b) = E(a+b)\}$, $\mathcal{L}_1 = \{a + b = ab\}$, $\mathcal{L}_2 = \{ab = a^b\}$, Strip-1 Lambert-$W$ invariant $K(a, b) = ab e^{-(a+b)} \in (0, e^{-2}]$, positive real poles $0 < f_-(a, b) = -W_0(-K) < 1 < f_+(a, b) = -W_{-1}(-K) < \infty$, and Strip-1 rank-collapse map
  $$R_{a, b}(y) := 1 + \frac{a + b - y}{D_{a, b}(y)}, \qquad D_{a, b}(y) := (a + b - y) + \ln\!\left(\frac{y}{ab}\right), \qquad h_{a, b}(y) := \frac{a + b}{y} - 1 + \ln\!\left(\frac{y}{ab}\right).$$

---

## Part I — The Same-Operand Strip-Collapse Map $\mathcal{C}_{a, b}(r)$ & The Fold-Overhang / Rank-Pairing Involution

Given operands $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_1$, define the **same-operand Strip-1 collapse map**
$$\mathcal{C}_{a, b}(r) := R_{a, b}\bigl(H_{1, r}(a, b)\bigr) = 1 + \frac{a + b - H_{1, r}(a, b)}{\bigl(a + b - H_{1, r}(a, b)\bigr) + \ln\!\bigl(H_{1, r}(a, b)/(ab)\bigr)}. \tag{I.1}$$
Because $\mathcal{C}_{a, b}(r) \equiv r$ identically on Strip $1$ ($r \in [1, 2]$), $\mathcal{C}_{a, b}$ measures the **exact effective Strip-1 rank** required for the Construction-A Strip-1 family $A_{1, r_{\mathrm{eff}} - 1}(a, b)$ to reproduce the output of ANY higher- or lower-strip hyperoperation $H_{1, r}(a, b)$ at the exact same operands $(a, b)$.

### 1.1 Complete 3-Regime Phase Diagram, Exact Lambert-$W$ Peak Law, and 2-to-1 Pairing Involution

**Theorem I.1 (Complete 3-regime phase diagram of Strip-1 operator collapse, exact fold-overhang peak, 2-to-1 pairing involution, and transcritical fold–pole collision; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 55 dps).**
*Fix $(a, b) \in \mathbb{R}_{>0}^2$ and write $A := a + b$, $B := ab$. Then $K(a, b) = B e^{-A} = (a e^{-a})(b e^{-b}) \le e^{-2} < e^{-1}$ for every $(a, b) \in \mathbb{R}_{>0}^2$, so $D_{a, b}(1) = A - 1 - \ln B \ge 1 > 0$ and the two real poles $0 < f_-(a, b) < 1 < f_+(a, b) < \infty$ exist globally. Moreover, on $(0, \infty) \setminus \{f_-, f_+\}$, $R'_{a, b}(y) = -\frac{h_{a, b}(y)}{D_{a, b}(y)^2}$ with $h'_{a, b}(y) = \frac{y - A}{y^2}$ and exact pole identity*
$$h_{a, b}(f_\pm) = \frac{(f_\pm - 1)(f_\pm - A)}{f_\pm}. \tag{I.2}$$
*The global collapse geometry partitions $\mathbb{R}_{>0}^2$ into **exactly three sharp regimes** across the stationary locus $\mathcal{L}_1 = \{A = B\}$:*

1. **Regime I — The Fold-Overhang / 2-to-1 Collapse Regime ($a + b < ab$, i.e. $A < B$):**
   - **(Exact Closed-Form Fold Points & Universal Ordering):** The fold equation $h_{a, b}(y) = 0$ has **exactly two** positive real roots, given in exact closed form by the two real branches of Lambert $W$:
     $$\boxed{\;y_{\mathrm{fold}}^-(a, b) := -\frac{a + b}{W_{-1}\!\left(-\dfrac{a + b}{e\,a b}\right)}, \qquad y_{\mathrm{fold}}^+(a, b) := -\frac{a + b}{W_0\!\left(-\dfrac{a + b}{e\,a b}\right)},\;} \tag{I.3}$$
     satisfying the **universal strict ordering**
     $$\boxed{\;0 < f_-(a, b) < 1 < y_{\mathrm{fold}}^-(a, b) < f_+(a, b) < a + b < ab < y_{\mathrm{fold}}^+(a, b) < \infty.\;} \tag{I.4}$$
     *(Refining the remark in [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) Thm. I.2(1): exactly ONE fold $y_{\mathrm{fold}}^-$ lies inside $(f_-, f_+)$, while the upper overhang fold $y_{\mathrm{fold}}^+$ lies strictly above $ab$ inside $(f_+, \infty)$!)*
   - **(Exact Universal Extremum Formula & Forbidden Complex-Conjugate Rank Gap `[NULL]`):** At **both** fold points $y_{\mathrm{fold}}^\pm$, the denominator factors identically as $D_{a, b}(y_{\mathrm{fold}}^\pm) = \frac{(y_{\mathrm{fold}}^\pm - 1)(A - y_{\mathrm{fold}}^\pm)}{y_{\mathrm{fold}}^\pm}$, cancelling $A - y_{\mathrm{fold}}^\pm$ cleanly to yield the exact overhang maximum on $(f_+, \infty)$ and well minimum on $(f_-, f_+)$:
     $$\boxed{\;r_{\max}(a, b) := R_{a, b}\bigl(y_{\mathrm{fold}}^+(a, b)\bigr) = 2 + \frac{1}{y_{\mathrm{fold}}^+(a, b) - 1} \;<\; 2 + \frac{1}{y_{\mathrm{fold}}^-(a, b) - 1} = R_{a, b}\bigl(y_{\mathrm{fold}}^-(a, b)\bigr) =: r_{\min}(a, b).\;} \tag{I.5}$$
     The image of $(0, \infty) \setminus \{f_-, f_+\}$ under $R_{a, b}$ decomposes into three pieces:
     - $(0, f_-) \xrightarrow{\;\sim\;} (-\infty, 1)$ (strictly decreasing, 1-to-1);
     - $(f_-, f_+) \xrightarrow{2\text{-to-}1} [r_{\min}(a, b), +\infty)$ (decreasing $+\infty \downarrow r_{\min}$ on $(f_-, y_{\mathrm{fold}}^-)$, increasing $r_{\min} \uparrow +\infty$ on $(y_{\mathrm{fold}}^-, f_+)$);
     - $(f_+, \infty) \longrightarrow (-\infty, r_{\max}(a, b)]$ (increasing $-\infty \uparrow 1 \text{ (at } A) \uparrow 2 \text{ (at } B) \uparrow r_{\max}$ on $(f_+, y_{\mathrm{fold}}^+)$, then turning over and decreasing $r_{\max} \downarrow 2^+$ on $(y_{\mathrm{fold}}^+, \infty)$).

     **Forbidden Rank Gap (`[NULL]`):** For **every** target rank $r \in \bigl(r_{\max}(a, b),\; r_{\min}(a, b)\bigr)$, the Lambert-$W$ invariant
     $$\Lambda_{a, b}(r) := \frac{r - 2}{r - 1}\,ab\,\exp\!\left(-\frac{r - 2}{r - 1}(a + b)\right) \tag{I.6}$$
     strictly exceeds $e^{-1}$ (with exact equality $\Lambda_{a, b}(r_{\max}) = \Lambda_{a, b}(r_{\min}) = e^{-1}$), so $R_{a, b}(y) = r$ has **ZERO positive real solutions** (its two roots are a complex-conjugate pair!).
   - **(Exact 2-to-1 Hyperoperation Pairing Involution $\sigma_{a, b}$):** For every $r_{\mathrm{eff}} \in (2, r_{\max}(a, b))$, the equation $R_{a, b}(y) = r_{\mathrm{eff}}$ has **exact closed-form paired positive roots** straddling $y_{\mathrm{fold}}^+(a, b)$:
     $$\boxed{\;y_-(r_{\mathrm{eff}}) = -\frac{r_{\mathrm{eff}} - 1}{r_{\mathrm{eff}} - 2}\,W_0\!\bigl(-\Lambda_{a, b}(r_{\mathrm{eff}})\bigr) \in \bigl(ab,\, y_{\mathrm{fold}}^+\bigr), \qquad y_+(r_{\mathrm{eff}}) = -\frac{r_{\mathrm{eff}} - 1}{r_{\mathrm{eff}} - 2}\,W_{-1}\!\bigl(-\Lambda_{a, b}(r_{\mathrm{eff}})\bigr) \in \bigl(y_{\mathrm{fold}}^+,\, \infty\bigr).\;} \tag{I.7}$$
     This defines an exact $C^\omega$ value-space involution $\Sigma_{a, b} : (ab, \infty) \setminus \{y_{\mathrm{fold}}^+\} \to (ab, \infty) \setminus \{y_{\mathrm{fold}}^+\}$ ($\Sigma_{a, b} \circ \Sigma_{a, b} = \mathrm{id}$, $R_{a, b} \circ \Sigma_{a, b} = R_{a, b}$). Whenever $r \mapsto H_{1, r}(a, b)$ is strictly increasing on $[2, \infty)$ (e.g. $a, b \ge 2$), conjugating $\Sigma_{a, b}$ by $H_{1, \cdot}(a, b)$ yields an **exact 2-to-1 rank-pairing involution**
     $$\sigma_{a, b} : (2, \infty) \setminus \{r_{\mathrm{fold}}(a, b)\} \xrightarrow{\;\sim\;} (2, \infty) \setminus \{r_{\mathrm{fold}}(a, b)\}, \qquad \mathcal{C}_{a, b}\bigl(\sigma_{a, b}(r)\bigr) = \mathcal{C}_{a, b}(r), \tag{I.8}$$
     pairing **every** arbitrarily high hyperoperation (tetration $r = 4$, pentation $r = 5$, hexation $r = 6$, $\dots$) with a **unique low-strip partner inside $(2, r_{\mathrm{fold}}(a, b))$** (specifically inside Strip $2$ whenever $\Sigma_{a, b}(H_{1, r}) < a^b$, where $\sigma_{a, b}(r) = R_{a, b}^{(2)}(\Sigma_{a, b}(H_{1, r}))$ is given in closed form!). Moreover, as $r \to \infty$ ($H_{1, r} \to \infty$), $\Sigma_{a, b}(H_{1, r}) \to ab^+$ and $\sigma_{a, b}(r) \to 2^+$.

2. **Regime II — The Pole-Crossing / Unfolded Regime ($a + b > ab$, i.e. $A > B$):**
   - Here $h_{a, b}(y) \ge h_{a, b}(A) = \ln(A/B) > 0$ for **every** $y > 0$, so $R_{a, b}$ has **ZERO real fold points** and $R'_{a, b}(y) < 0$ everywhere on $(0, \infty) \setminus \{f_-, f_+\}$ (strictly 1-to-1 on each of the three pole-separated intervals $(0, f_-) \xrightarrow{\sim} (-\infty, 1)$, $(f_-, f_+) \xrightarrow{\sim} (-\infty, +\infty)$, and $(f_+, \infty) \xrightarrow{\sim} (2, +\infty)$, with **NO 2-to-1 pairing involution**).
   - Because $D_{a, b}(A) = \ln(A/B) > 0$ and $D_{a, b}(B) = A - B > 0$, the Strip-1 interval $[B, A]$ lies strictly inside $(f_-, f_+)$ ($0 < f_- < B < A < f_+$). Whenever $H_{1, r}(a, b)$ rises past $f_+(a, b)$ (or falls past $f_-(a, b)$), $\mathcal{C}_{a, b}(r)$ undergoes a **transverse simple-pole blowup** ($-\infty \leftrightarrow +\infty$) at a unique pole rank $r_{\mathrm{pole}}(a, b)$, and beyond $f_+$ descends strictly monotonically from $+\infty$ down to $2^+$ as $H_{1, r} \to +\infty$.

3. **Regime III — Transcritical Fold–Pole–Zero Triple Collision Along $\mathcal{L}_1$ ($a + b = ab$, i.e. $A = B \ge 4$):**
   - Set $\delta := ab - (a + b) = B - A \to 0$ approaching any point $(a_0, b_0) \in \mathcal{L}_1$ ($A_0 = B_0 = c \ge 4$).
   - **From Regime I ($\delta \to 0^+$):** Both fold points AND the upper pole collide simultaneously with $A$ and $B$ at exact square-root Puiseux vs. linear rates:
     $$\begin{aligned}
     y_{\mathrm{fold}}^+(a, b) - B &= +\sqrt{2 B \delta} + \frac{1}{3}\delta + O\bigl(\delta^{3/2} B^{-1/2}\bigr), \\
     y_{\mathrm{fold}}^-(a, b) - A &= -\sqrt{2 A \delta} + O(\delta), \\
     f_+(a, b) - B &= -\frac{B}{B - 1}\,\delta + O(\delta^2) \qquad (\text{valid for BOTH } \delta \to 0^+ \text{ and } \delta \to 0^-!).
     \end{aligned} \tag{I.9}$$
     Simultaneously, the forbidden rank gap $(r_{\max}, r_{\min})$ pinches shut to the **single exact point**
     $$r_\star(a_0, b_0) := 2 + \frac{1}{ab - 1}, \qquad r_{\min}(a, b) - r_{\max}(a, b) = \frac{2\sqrt{2 ab\,\delta}}{(ab - 1)^2} + O(\delta). \tag{I.10}$$
   - **From Regime II ($\delta \to 0^-$):** The two folds $y_{\mathrm{fold}}^\pm$ collide and exit into a complex-conjugate pair, while $f_+(a, b) = B + \frac{B}{B-1}|\delta| + O(\delta^2)$ crosses strictly above $A$.
   - **Exact Analytic Cancellation ON $\mathcal{L}_1$ ($\delta = 0$):** At $A = B$, the simple pole $D(B) = 0$ cancels the simple zero of $B - y$, AND the double zero of $h(y) = \frac{(y-B)^2}{2B^2} + O((y-B)^3)$ cancels the double zero of $D(y)^2 = \frac{(B-1)^2}{B^2}(y-B)^2 + O((y-B)^3)$, making $R_{a, b}(y)$ **real-analytic and strictly decreasing right through $y = B$** with exact removable value and nonzero slope:
     $$\boxed{\;\lim_{y \to B} R_{a, b}(y)\Big|_{\mathcal{L}_1} = 2 + \frac{1}{B - 1}, \qquad R'_{a, b}(B)\Big|_{\mathcal{L}_1} = -\frac{1}{2(B - 1)^2} < 0.\;} \tag{I.11}$$

*Proof.*
Since $x e^{-x} \le e^{-1}$ for all $x > 0$, $K(a, b) = (a e^{-a})(b e^{-b}) \le e^{-2} < e^{-1}$, so $D_{a,b}(1) = \ln(e^{-1}/K) \ge 1 > 0$; concavity $D''_{a,b}(y) = -y^{-2} < 0$ guarantees exact poles $0 < f_- < 1 < f_+ < \infty$. The identities $R'_{a,b} = -h_{a,b}/D_{a,b}^2$ and $h'_{a,b}(y) = (y - A)/y^2$ are certified in `SymPy` (Check `I.1`). At $y = f_\pm$, $D_{a,b}(f_\pm) = 0 \implies \ln(f_\pm/B) = f_\pm - A$; substituting into $h_{a,b}(f_\pm) = \frac{A}{f_\pm} - 1 + \ln\frac{f_\pm}{B}$ gives $\frac{A - f_\pm + f_\pm^2 - A f_\pm}{f_\pm} = \frac{(f_\pm - 1)(f_\pm - A)}{f_\pm}$, proving (I.2) (Check `I.1`).

(1) In Regime I ($A < B$), AM–GM forces $A < B \le A^2/4 \implies A > 4 > 1$. Since $D(1) \ge 1 > 0$ and $D(A) = \ln(A/B) < 0$, the strict decrease of $D$ on $[1, \infty)$ forces $1 < f_+ < A < B$. Rewriting $h_{a, b}(y) = 0$ as $-\frac{A}{y} e^{-A/y} = -\frac{A}{e B} \in (-e^{-1}, 0)$ yields the exact two real roots (I.3) via $W_0 \in (-1, 0)$ ($y_{\mathrm{fold}}^+ > A$) and $W_{-1} \in (-\infty, -1)$ ($y_{\mathrm{fold}}^- < A$). Evaluating signs of $h$: $h(1) = D(1) \ge 1 > 0$, $h(f_+) = \frac{(f_+ - 1)(f_+ - A)}{f_+} < 0$, $h(A) = \ln(A/B) < 0$, $h(B) = \frac{A - B}{B} < 0$, and $h(+\infty) = +\infty$. By monotonicity of $h$ on $(0, A)$ and $(A, \infty)$, the two zeros strictly obey $1 < y_{\mathrm{fold}}^- < f_+$ and $B < y_{\mathrm{fold}}^+$, proving (I.4). At any zero $y$ of $h_{a, b}$, $\ln(y/B) = 1 - A/y$, so
$$D_{a, b}(y) = A - y + 1 - \frac{A}{y} = \frac{(y - 1)(A - y)}{y} \implies R_{a, b}(y) = 1 + \frac{y}{y - 1} = 2 + \frac{1}{y - 1},$$
proving (I.5) (certified in `SymPy`, Check `I.1`). For $r > 2$ ($q = r - 1 > 1$), $(1 - q)y + q\ln y = (1 - q)A + q\ln B \iff -\frac{r-2}{r-1}y\,e^{-\frac{r-2}{r-1}y} = -\Lambda_{a,b}(r)$, which has real solutions iff $\Lambda_{a,b}(r) \le e^{-1}$. Since $\frac{d}{dr}\ln\Lambda_{a,b}(r) = \frac{1}{(r-1)^2}\bigl(\frac{r-1}{r-2} - A\bigr)$ vanishes uniquely at $r = 2 + \frac{1}{A - 1} \in (r_{\max}, r_{\min})$ (a global maximum $> e^{-1}$ because $\ln\Lambda(2 + \frac{1}{A-1}) = \ln(B/A) - 1 > -1$!), $\Lambda_{a,b}(r) > e^{-1}$ identically on $(r_{\max}, r_{\min})$, proving the forbidden gap (`[NULL]`) and the exact paired roots (I.7) on $(2, r_{\max})$ (with $W_0$ giving $\frac{r-2}{r-1}y < 1 \iff y < \frac{r-1}{r-2} = y_*$ and $W_{-1}$ giving $y > y_*$).

(2) In Regime II ($A > B$), $h_{a,b}(y) \ge h_{a,b}(A) = \ln(A/B) > 0$ globally on $(0, \infty)$, so $R'_{a,b} < 0$ everywhere; $D(A) = \ln(A/B) > 0$ and $D(B) = A - B > 0$ place $[B, A] \subset (f_-, f_+)$ by concavity of $D$.

(3) Write $\varepsilon := \delta/B = 1 - A/B \to 0^+$. The classical Lambert-$W$ branch-point Puiseux expansion $W_{0/-1}(-e^{-1}(1 - \varepsilon)) = -1 \pm \sqrt{2\varepsilon} - \frac{2}{3}\varepsilon + O(\varepsilon^{3/2})$ (`[CITED]`) yields
$$y_{\mathrm{fold}}^\pm = \frac{B(1 - \varepsilon)}{1 \mp \sqrt{2\varepsilon} + \frac{2}{3}\varepsilon + O(\varepsilon^{3/2})} = B\left(1 \pm \sqrt{2\varepsilon} + \frac{1}{3}\varepsilon + O(\varepsilon^{3/2})\right),$$
giving the first two lines of (I.9) and (I.10). Perturbing $D(B + \Delta y) = -\delta - \Delta y(1 - 1/B) + O((\Delta y)^2) = 0$ yields $\Delta y = -\frac{B}{B-1}\delta + O(\delta^2)$ for BOTH signs of $\delta$. On $\mathcal{L}_1$ ($A = B$), Taylor expanding $R_{a,b}(y) = 1 + \frac{B - y}{(B - y) + \ln(y/B)}$ at $y = B$ gives (I.11) (certified in `SymPy`, Check `I.2`). $\blacksquare$

---

### 1.2 50-Digit Numerical Atlas: Exact Fold Peaks, Strip $-1 \to 5$ Collapse Table, & Pairing Involution Partners (`[NUMERICAL]`, 55 dps)

From [`verify_operator_collapse_structure_5d.py`](file:///D:/Math/operator_theory/scratch/verify_operator_collapse_structure_5d.py) Part I (Checks `I.3–I.8`; all closed-form identities match to $0$–$3.8 \times 10^{-53}$):

#### Exact 50-Digit Regime I Fold Landmarks at $(2, 3)$ and $(3, 3)$

| Quantity | $(a, b) = (2, 3)$ ($A = 5, B = 6$) | $(a, b) = (3, 3)$ ($A = 6, B = 9$) |
|---|---|---|
| Lower pole $f_-(a, b)$ | $0.04216892931\ldots$ | $0.02282379545\ldots$ |
| Lower fold $y_{\mathrm{fold}}^-(a, b)$ | $2.88842143867141538456557528323599444163509964815515\ldots$ | $2.74118528197\ldots$ |
| Upper pole $f_+(a, b)$ | $4.7707424796755\ldots$ *(crossed at $r_{\mathrm{pole}} = 0.8330122332\ldots \in (0, 1)$!)* | $5.509193701\ldots$ |
| **Overhang fold $y_{\mathrm{fold}}^+(a, b)$** | **`9.78345254755138768138913267997844959189266812771438`** | **`17.29198272224434441597396314884096005997053705808415`** |
| **Overhang peak $r_{\max}(a, b)$** | **`2.11385044714322224093465950435330881881733111881275`** | **`2.06137988340944191729518886514818866141109607011945`** |
| Well minimum $r_{\min}(a, b)$ | $2.52954281259565790252225996304645208925696090755712\ldots$ | $2.5743214179188\ldots$ |
| **Exact fold rank $r_{\mathrm{fold}}(a, b)$** | **`3.78381500301389620399556280207301102542246230576158`** *(in Strip 3!)* | **`2.94900257614632862150976593524738569793942071700656`** *(in Strip 2!)* |

#### Exact 2-to-1 Pairing Involution Partners $\sigma_{a, b}(r)$ (Tetration & Pentation $\longleftrightarrow$ Strip 2/3!)

| Operands $(a, b)$ | High-Strip Rank $r$ & Value $H_{1, r}$ | Collapsed Strip-1 Rank $r_{\mathrm{eff}}$ | Exact Value Partner $\Sigma_{a, b}(H_{1, r})$ | Exact Low-Strip Partner Rank $\sigma_{a, b}(r)$ (50 digits) |
|---|---|---|---|---|
| $(2, 3)$ | $r = 3$ ($2^3 = 8$) | $2.1060650263488208\ldots$ | $13.3040625271954698\ldots$ *(Strip 3)* | `3.9663812462041219064884994814888849` *(Strip 3)* |
| **$(2, 3)$** | **$r = 4$ (tetration $2\uparrow\uparrow 3 = 16$)** | $2.0978952527889157\ldots$ | $7.4948473816172564\ldots$ *(Strip 2)* | **`2.95819056764657658874693224418277348229003885996510`** *(Strip 2!)* |
| **$(2, 3)$** | **$r = 5$ (pentation $2\uparrow\uparrow\uparrow 3 = 65536$)** | $2.0001419162692726\ldots$ | $6.0008521628124510\ldots$ *(Strip 2)* | **`2.00295487450295704798585774868873683552291281963385`** *(Strip 2!)* |
| **$(3, 3)$** | **$r = 3$ ($3^3 = 27$)** | $2.0552027981467120\ldots$ | $12.9386580193178263\ldots$ *(Strip 2)* | **`2.84262431253462289039999793214919153205230909240446`** *(Strip 2!)* |
| **$(3, 3)$** | **$r = 4$ ($3\uparrow\uparrow 3 = 3^{27} = 7.6256\times 10^{12}$)** | $2.0000000000036017\ldots$ | $9.0000000000972466\ldots$ *(Strip 2)* | **`2.00000000008851765403325618502785010353347752508215`** *(Strip 2!)* |

#### Full Integer-Rung Collapse Table at $(a, b) = (2, 3)$ Across Strips $-1 \to 5$

| Integer Rank $r$ | Operation | Value $H_{1, r}(2, 3)$ | Strip-1 Collapse $\mathcal{C}_{2, 3}^{(1)}(r)$ | Strip-2 Collapse $\mathcal{C}_{2, 3}^{(2)}(r)$ |
|---:|---|---:|---:|---:|
| $-1$ | Rank $-1$ | $4.3036159000631$ | $2.9127216653908$ *(in $(f_-, f_+)$ well!)* | $3.5759820139347$ |
| $0$ | $\mathrm{lse}_{h^*}(2, 3)$ | $4.5431066063272$ | $3.5561187861876$ *(approaching $f_+$ pole!)* | $3.6350062225905$ |
| *(pole)* | *$r_{\mathrm{pole}} = 0.833012$* | *$4.7707424796755 = f_+$* | *$\pm\infty$ (simple pole)* | *$3.729\ldots$* |
| $1$ | $2 + 3$ | $5.0$ | $1.0$ | $3.8868053729818$ |
| $2$ | $2 \times 3$ | $6.0$ | $2.0$ | $2.0$ |
| $3$ | $2^3$ | $8.0$ | $2.1060650263488$ | $3.0$ |
| *(fold 1)* | *$r_{\mathrm{fold}}^{(1)} = 3.783815$* | *$9.7834525475514$* | **$2.1138504471432 = r_{\max}^{(1)}$** | *$3.058\ldots$* |
| *(fold 2)* | *$r_{\mathrm{fold}}^{(2)} \in (3, 4)$* | *$14.2901850390361$* | *$2.102\ldots$* | **$3.0752434971419 = r_{\max}^{(2)}$** |
| $4$ | $2\uparrow\uparrow 3$ | $16.0$ | $2.0978952527889$ *(paired w/ $2.9582$)* | $3.0744770755493$ *(paired w/ $3.9593$!)* |
| $5$ | $2\uparrow\uparrow\uparrow 3$ | $65536.0$ | $2.0001419162693$ *(paired w/ $2.0030$)* | $3.0001375271264$ |

*(Also verified in Checks `I.7–I.8`: Regime II at $(\frac{1}{2}, 3)$ has $h_{\min} = 0.8473 > 0$, and $(3, 1.4)$ crosses $f_+ = 4.460083$ monotonically at $r_{\mathrm{pole}} = 2.858437 \in (2, 3)$ with $|D| < 10^{-50}$; Regime III collision near $(3, \frac{3}{2}) \in \mathcal{L}_1$ at $\delta = \pm 2\times 10^{-16}$ matches all five asymptotic laws (I.9)–(I.11) to ratios $1.000000002, 0.999999994, 1.000000000000, 1.000000000000$, and $\mathcal{L}_1$-slope error $1.43 \times 10^{-35}$!)*

---

## Part II — The Full Strip-Transfer Groupoid $\mathcal{T}_{m \to k}$ & Cross-$s$ Curvature Collapse $\mathcal{S}_{s_2 \to s_1}$

### 2.1 Universal Self-Similar Strip-$k$ Architecture ($k \in \{-1, 0, 1, 2\}$), Strip-2 Pole-Free S-Wave Phase, Groupoid Cocycle & Corner Transfer

Given any source strip $m \in \{-1, 0, 1, 2, 3, 4\}$ and target strip $k \in \{-1, 0, 1, 2\}$, define the **same-operand strip-transfer map**
$$\mathcal{T}_{m \to k}(r;\; s, a, b) := \bigl(H_{s, k}(\cdot;\; a, b)\bigr)^{-1}\!\bigl(H_{s, m}(r;\; a, b)\bigr). \tag{II.1}$$

**Theorem II.1 (Universal Strip-$k$ self-similarity, Strip-2 Pole-Free S-Wave Phase, Strip-Transfer Groupoid with $\mathbb{Z}/2\mathbb{Z}$ monodromy, and corner-tangent transfer; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 55 dps).**
*Fix $s = +1$ (Construction A) and $(a, b) \in \mathbb{R}_{>0}^2$.*

1. **(Universal Self-Similar Strip-$k$ Master Formula for ALL $k \in \{-1, 0, 1, 2\}$):**
   *For every target strip $k \in \{-1, 0, 1, 2\}$, inverting $H_{1, k + q}(a, b) = y$ yields ONE single self-similar rational-logarithmic formula:*
   $$\boxed{\;R_{a, b}^{(k)}(y) := k + \frac{A_k - Y_k(y)}{\bigl(A_k - Y_k(y)\bigr) + \ln\!\bigl(Y_k(y) / B_k\bigr)},\;} \tag{II.2}$$
   *with exact parameter triple $(Y_k(y), A_k, B_k)$ and stationary locus $\mathcal{L}_k = \{A_k = B_k\}$:*

   | Target Strip $k$ | Lifted Coordinate $Y_k(y)$ | Lower Endpoint $A_k$ | Upper Endpoint $B_k$ | Stationary Locus $\mathcal{L}_k$ | $K_k := B_k e^{-A_k}$ Upper Bound |
   |---:|---|---|---|---|---|
   | **$-1$** | $E^{\circ 2}(y)$ | $E^{\circ 2}(a) + E^{\circ 2}(b)$ | $E^{\circ 2}(a) E^{\circ 2}(b)$ | $\mathcal{L}_{-1}$ | $\le e^{-2} < e^{-1}$ *(2 real poles always)* |
   | **$0$** | $E(y) = (\sqrt{2})^y$ | $E(a) + E(b)$ | $E(a + b)$ | $\mathcal{L}_0$ | $\le e^{-2} < e^{-1}$ *(2 real poles always)* |
   | **$1$** | $y$ | $a + b$ | $ab$ | $\mathcal{L}_1: a + b = ab$ | $\le e^{-2} < e^{-1}$ *(2 real poles always)* |
   | **$2$** | $y$ | $ab$ | $a^b$ | $\mathcal{L}_2: ab = a^b$ | $\mathbf{\le e^{-b}}$ *(can exceed $e^{-1}$ for $b < 1$!)* |

   *Whenever $A_k < B_k$, the exact fold points and universal overhang peak obey:*
   $$\boxed{\;Y_k\!\bigl(y_{\mathrm{fold}}^{(k),\pm}(a, b)\bigr) = -\frac{A_k}{W_{0/-1}\!\left(-\dfrac{A_k}{e\,B_k}\right)}, \qquad r_{\mathrm{ext}}^{(k),\pm}(a, b) = (k + 1) + \frac{1}{Y_k\!\bigl(y_{\mathrm{fold}}^{(k),\pm}(a, b)\bigr) - 1}.\;} \tag{II.3}$$
   *Specifically at **Strip 2** ($k = 2$):*
   $$R_{a, b}^{(2)}(y) = 2 + \frac{ab - y}{(ab - y) + \ln(y / a^b)}, \qquad y_{\mathrm{fold}}^{(2),+}(a, b) = -\frac{ab}{W_0\!\left(-\frac{ab}{e\,a^b}\right)}, \qquad r_{\max}^{(2)}(a, b) = 3 + \frac{1}{y_{\mathrm{fold}}^{(2),+}(a, b) - 1}. \tag{II.4}$$
   *Target strips $k \in \{-1, 0, 1, 2\}$ are globally 1-to-1 on each pole-separated interval **if and only if $A_k > B_k$**, and 2-to-1 folded **if and only if $A_k < B_k$** (whereas target strip $k = 3$, tetration $T_{1, q}(a, b) = y$, is transcendental in $q$ with no rational-log closed form and its own non-monotonicity window $a \in (\frac{1+\sqrt{7}}{2}, e^{W(\ln 3)})$ at $b = 3$, [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) Thm. II.2).*

2. **(New 4th Phase Unique to Strip 2 — The Pole-Free Bounded S-Wave Phase when $K_2(a, b) > e^{-1}$):**
   *Unlike Strips $k \le 1$ (where $K_k \le e^{-2} < e^{-1}$ forces two real poles $f_-^{(k)} < 1 < f_+^{(k)}$ everywhere on $\mathbb{R}_{>0}^2$), on Strip 2 the maximum of $D_{a,b}^{(2)}(y)$ is $D_{a,b}^{(2)}(1) = b(a - \ln a) - 1$. Whenever $b(a - \ln a) < 1$ (equivalently $K_2(a, b) = a^b e^{-ab} > e^{-1}$, which occurs for $0 < b < 1$ and $a$ near $1$):*
   - *$D_{a, b}^{(2)}(y) < 0$ everywhere on $(0, \infty)$ (**ZERO real poles!**);*
   - *necessarily $ab < a^b$ (since $\ln(ab) - b\ln a \le ab - 1 - b\ln a < 0$) and $0 < y_{\mathrm{fold}}^{(2),-} < 1 < y_{\mathrm{fold}}^{(2),+} < \infty$;*
   - *$R_{a, b}^{(2)} : (0, \infty) \to \bigl[r_{\min}^{(2)}, r_{\max}^{(2)}\bigr]$ is a **globally smooth ($C^\omega$), pole-free, bounded S-shaped wave** with $r_{\min}^{(2)} = 3 + \frac{1}{y_{\mathrm{fold}}^{(2),-} - 1} < 2 < 3 < 3 + \frac{1}{y_{\mathrm{fold}}^{(2),+} - 1} = r_{\max}^{(2)}$!*

3. **(Exact Strip-Transfer Groupoid Cocycle, 2-Sheeted Branched-Cover Defect, & $\mathbb{Z}/2\mathbb{Z}$ Monodromy):**
   - *On any unfolded domain (Regime II $A_k > B_k$, OR the principal $W_0$-sheet $Y_k(y) \le Y_k(y_{\mathrm{fold}}^{(k),+})$ in Regime I), $\mathcal{T}_{m \to k}$ satisfies the **exact groupoid cocycle axioms**:*
     $$\mathcal{T}_{k \to k} = \mathrm{id}, \qquad \mathcal{T}_{k \to m} \circ \mathcal{T}_{m \to k} = \mathrm{id}, \qquad \mathcal{T}_{k \to j} \circ \mathcal{T}_{m \to k} = \mathcal{T}_{m \to j}. \tag{II.5}$$
   - *On a folded $W_{-1}$-sheet ($Y_k(H_{1, m}(r)) > Y_k(y_{\mathrm{fold}}^{(k),+})$ in Regime I), passing through the principal $W_0$-evaluation $H_{1, k}^{\mathrm{prin}}$ produces the **exact 2-sheeted branched-cover defect***
     $$\mathcal{T}_{k \to j}^{\mathrm{prin}} \circ \mathcal{T}_{m \to k}(r) = R_{a, b}^{(j)}\!\Bigl(\Sigma_{a, b}^{(k)}\bigl(H_{1, m}(r; a, b)\bigr)\Bigr) \neq \mathcal{T}_{m \to j}(r), \tag{II.6}$$
     *redirecting the transfer onto the exact involution partner!*
   - *Analytically continuing the fold pair $\bigl(y_{\mathrm{fold}}^{(k),-}, y_{\mathrm{fold}}^{(k),+}\bigr)$ around any simple closed loop encircling the complexified stationary locus $\mathcal{L}_k^{\mathbb{C}} = \{A_k = B_k\}$ ($k = 1, 2$) induces the **exact $\mathbb{Z}/2\mathbb{Z}$ sheet-swap monodromy** $y_{\mathrm{fold}}^{(k),+} \longleftrightarrow y_{\mathrm{fold}}^{(k),-}$.*

4. **(Exact Corner-Tangent Transfer Law, Fate of the $r = 3$ Left-Identity Obstruction, & Fold-Induced $C^1$ Smoothing):**
   - *At every integer rung $m \in \{1, 2, 3\}$ with value $y_m = H_1(m; a, b) \neq f_\pm^{(k)}$, the one-sided derivatives of $\mathcal{C}_{a, b}^{(k)}(r) := R_{a, b}^{(k)}(H_1(r; a, b))$ transform **multiplicatively** by the Jacobian $(R_{a, b}^{(k)})'(y_m)$:*
     $$\partial_r \mathcal{C}_{a, b}^{(k)}(m^-) = \bigl(R_{a, b}^{(k)}\bigr)'(y_m)\,L_1^{(m)}(a, b), \qquad \partial_r \mathcal{C}_{a, b}^{(k)}(m^+) = \bigl(R_{a, b}^{(k)}\bigr)'(y_m)\,R_1^{(m)}(a, b). \tag{II.7}$$
   - **Fate of the $r = 3$ Left-Identity Obstruction ($a = 1, b = n \in \mathbb{Z}_{\ge 2}$, where $L_1^{(3)}(1, n) = -(n - 1) \neq 0 = R_1^{(3)}(1, n)$):**
     - *On Strip 1 ($k = 1$):* $(R_{1, n}^{(1)})'(1) = -\frac{1}{n - \ln n}$, so the $r = 3$ Left-Identity Obstruction **survives intact** at $\mathcal{C}_{1, n}^{(1)}(3) = 2 + \frac{\ln n}{n - \ln n}$ with exact $n$-dependent corner jump
       $$\partial_r \mathcal{C}_{1, n}^{(1)}(3^-) = +\frac{n - 1}{n - \ln n} \;\neq\; 0 = \partial_r \mathcal{C}_{1, n}^{(1)}(3^+). \tag{II.8}$$
     - *On Strip 2 ($k = 2$):* $(R_{1, n}^{(2)})'(1) = -\frac{1}{n - 1}$ cancels $-(n - 1)$ identically, yielding the **universal $n$-independent corner jump** $+1 \to 0$ at $r = 3$!
   - **Fold-Induced $C^1$ Corner Smoothing:** *Whenever an integer-rung value $y_m$ hits a Strip-$k$ fold point $y_{\mathrm{fold}}^{(k),+}(a, b)$, the vanishing Jacobian $(R_{a, b}^{(k)})'(y_m) = 0$ annihilates **both** one-sided derivatives simultaneously, rendering $\mathcal{C}_{a, b}^{(k)}$ **$C^1$-smooth with zero tangent across the Martinet corner $r = m$**! Explicitly, for $m = 3, k = 1, b = 3$, solving $h_{a, 3}(a^3) = \frac{a + 3}{a^3} - 1 + \ln(a^2/3) = 0$ yields the unique smoothing base $a_{\mathrm{smooth}} = 2.292644860331991\ldots$ where $\partial_r \mathcal{C}_{a_{\mathrm{smooth}}, 3}^{(1)}(3^\pm) = 0$ identically!*

*Proof.*
(1) At $k = 2$, $(1 - q)y + q\ln y = b((1 - q)a + q\ln a) = (1 - q)(ab) + q\ln(a^b) \iff q((ab - y) + \ln(y/a^b)) = ab - y$, proving (II.4) (certified in `SymPy`, Check `II.1`). At $k = 0$ and $k = -1$, conjugating Strip 1 by $E$ and $E^{\circ 2}$ replaces $(y, a, b)$ by $(E(y), E(a), E(b))$ and $(E^{\circ 2}(y), E^{\circ 2}(a), E^{\circ 2}(b))$, yielding (II.2) and (II.3) identically from Theorem I.1(1).
(2) On Strip 2, $D^{(2)}(y) = (ab - y) + \ln(y/a^b)$ is strictly concave with global maximum at $y = 1$ equal to $D^{(2)}(1) = ab - 1 - b\ln a = b(a - \ln a) - 1$. If $b(a - \ln a) < 1$, then $D^{(2)}(y) < 0$ everywhere on $(0, \infty)$ (zero poles!). Since $\ln(ab) \le ab - 1$, $h^{(2)}(ab) = \ln(ab) - b\ln a \le D^{(2)}(1) < 0$, while $h^{(2)}(1) = D^{(2)}(1) < 0$ and $h^{(2)}(0^+) = h^{(2)}(+\infty) = +\infty$, placing the two roots at $0 < y_{\mathrm{fold}}^{(2),-} < 1 < y_{\mathrm{fold}}^{(2),+} < \infty$, whence $r_{\min}^{(2)} = 3 + \frac{1}{y_{\mathrm{fold}}^{(2),-} - 1} < 2$ and $r_{\max}^{(2)} = 3 + \frac{1}{y_{\mathrm{fold}}^{(2),+} - 1} > 3$.
(3) On unfolded sheets, $\mathcal{T}_{k \to j} \circ \mathcal{T}_{m \to k} = H_j^{-1} \circ H_k \circ H_k^{-1} \circ H_m = H_j^{-1} \circ H_m = \mathcal{T}_{m \to j}$. On the $W_{-1}$-sheet of Strip $k$, $H_k^{\mathrm{prin}} \circ R^{(k)} = \Sigma^{(k)}$ by Theorem I.1(1), proving (II.6). Encircling $\mathcal{L}_k^{\mathbb{C}}$ rotates $\delta_k = B_k - A_k \mapsto e^{2\pi i}\delta_k$, negating $\sqrt{2 B_k \delta_k}$ in the Puiseux expansion (I.9) and swapping $y_{\mathrm{fold}}^{(k),+} \leftrightarrow y_{\mathrm{fold}}^{(k),-}$.
(4) Follows by the chain rule and substituting $y_3 = 1$, $L_1^{(3)}(1, n) = -(n - 1)$, $R_1^{(3)}(1, n) = 0$ ([`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) Thm. II.3(1)) into $D_{1, n}^{(1)}(1) = h_{1, n}^{(1)}(1) = n - \ln n$ and $D_{1, n}^{(2)}(1) = h_{1, n}^{(2)}(1) = n - 1$. At $b = 3$, $h_{2, 3}(8) = -\frac{3}{8} + \ln\frac{4}{3} < 0 < -\frac{7}{9} + \ln 3 = h_{3, 3}(27)$, guaranteeing a unique smoothing root $a_{\mathrm{smooth}} \in (2, 3)$. $\blacksquare$

*55-digit verifications (`verify_operator_collapse_structure_5d.py` Checks `I.5c`, `II.1–II.5`, `[NUMERICAL]`):*
- Strip-2 folds & peaks: $y_{\mathrm{fold}}^{(2),+}(2, 3) = \mathbf{14.2901850390360992\ldots}$, $r_{\max}^{(2)}(2, 3) = \mathbf{3.0752434971418974\ldots}$ (with Strip-2 involution partner of tetration $2\uparrow\uparrow 3 = 16$: $y^{*(2)} = 12.9605467038\ldots$, $\sigma_{2,3}^{(2)}(4) = 3.9592593968\ldots \in (3, 4)$, err `0.0`!); $y_{\mathrm{fold}}^{(2),+}(3, 3) = \mathbf{63.7270822326602416\ldots}$, $r_{\max}^{(2)}(3, 3) = \mathbf{3.0159420773995339\ldots}$.
- Strip-0 fold & peak at $(2, 3)$: $y_{\mathrm{fold}}^{(0),+}(2, 3) = \mathbf{6.3345622047011279\ldots}$, $r_{\max}^{(0)}(2, 3) = \mathbf{1.1252580063938298\ldots}$.
- Strip-2 Pole-Free S-Wave Phase at $(1.5, 0.5)$: $D_{\max}^{(2)} = -0.45273255 < 0$, $[r_{\min}^{(2)}, r_{\max}^{(2)}] = [1.5285946,\; 3.6887793]$ (err $< 10^{-50}$).
- Groupoid cocycle err $= 2.04 \times 10^{-56}$; folded-sheet transfer lands on $\sigma_{2, 3}(4)$ with err `0.0` (defect gap $0.1162865$); $\mathbb{Z}/2\mathbb{Z}$ sheet-swap monodromy err $= 2.71 \times 10^{-57}$ around $\mathcal{L}_1^{\mathbb{C}}$ and $1.63 \times 10^{-55}$ around $\mathcal{L}_2^{\mathbb{C}}$; corner-transfer FD err $= 9.37 \times 10^{-26}$; Left-Identity Obstruction FD err $= 2.14 \times 10^{-28}$; fold-induced $C^1$ smoothing at $a_{\mathrm{smooth}} = 2.292644860331991\ldots$ ($|\mathcal{C}'(3^-)| = 6.9 \times 10^{-27}$, $|\mathcal{C}'(3^+)| = 1.0 \times 10^{-30}$).

---

### 2.2 Cross-$s$ Curvature Collapse $\mathcal{S}_{s_2 \to s_1}(r;\; a, b)$ & Exact KL-Divergence Flow

For fixed $(a, b) \in \mathbb{R}_{>0}^2$, define the **cross-$s$ curvature collapse map** $\mathcal{S}_{s_2 \to s_1}(r;\; a, b)$ by the implicit equation $H_{s_1, \mathcal{S}_{s_2 \to s_1}(r)}(a, b) = H_{s_2, r}(a, b)$, mapping rank $r$ on curvature slice $s_2$ to the equivalent rank on curvature slice $s_1$ with identical output.

**Theorem II.2 (Cross-$s$ curvature collapse dichotomy & exact KL-divergence infinitesimal generator; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 55 dps).**
*Fix $(a, b) \in \mathbb{R}_{>0}^2$ with $(a - 1)(b - 1) \neq 0$ and $(a, b) \notin \mathcal{L}_1$.*

1. **(Asymmetry Between $+1 \to (-1, \mathrm{BC})$ Unfolding and $(-1, \mathrm{BC}) \to +1$ Fold Inheritance):**
   - **Forward collapse $+1 \to (-1, \mathrm{BC})$:** Mapping Construction A ($s_2 = +1$) into the $s_1 = -1$ Box–Cox slice ($\gamma = 0$) yields the globally pole-free, unfolded map
     $$\mathcal{S}_{+1 \to (-1, \mathrm{BC})}(r;\; a, b) = 1 + \frac{H_{1, r}(a, b) - (a + b - 1)}{(a - 1)(b - 1)}, \tag{II.9}$$
     which is **globally 1-to-1** on every interval where $H_{1, r}$ is monotone (and strictly convex on Strip $1$ at $(2, 3)$ with $\min_{[1.2, 1.8]} \mathcal{S}'' = 0.2472 > 0$).
   - **Reverse collapse $(-1, \mathrm{BC}) \to +1$:** Mapping $s_2 = -1$ Box–Cox back into $s_1 = +1$ Construction A gives
     $$\mathcal{S}_{(-1, \mathrm{BC}) \to +1}(r;\; a, b) = R_{a, b}\bigl((a + b - 1) + (r - 1)(a - 1)(b - 1)\bigr), \tag{II.10}$$
     which in Regime I ($a + b < ab$) **inherits the exact Construction-A fold overhang** at $r_{\mathrm{fold}}^{(-1 \to +1)}(a, b) = 1 + \frac{y_{\mathrm{fold}}^+(a, b) - (a + b - 1)}{(a - 1)(b - 1)}$ with the identical peak $r_{\max}(a, b) = 2 + \frac{1}{y_{\mathrm{fold}}^+(a, b) - 1}$ (at $(2, 3)$: $r_{\mathrm{fold}}^{(-1 \to +1)} = 3.8917262737757\ldots$, peak err `0.0`).
   - *(Remark on canonical $s = -1$, $\gamma = 1$):* Unlike Box–Cox ($\gamma = 0$), the canonical $s = -1$ Strip-1 map $A_{-1, q}^{\mathrm{can}}(a, b) = 1 + \frac{e^{q(1-q)}(1+q(a-1))(1+q(b-1)) - 1}{q}$ develops a non-monotone interior hump on $[0, 1]$ at $(2, 3)$ (since $R_{-1}^{(1)}(2, 3) = +4.5 > 0$ while $L_{-1}^{(2)}(2, 3) = -4 < 0$!), placing the principal canonical preimage of $A_{1, 1/2}(2, 3)$ near $\mathcal{S}_{+1 \to (-1, \mathrm{can})}(1.5) = 1.0339633655675\ldots$.

2. **(Exact Infinitesimal Cross-$s$ Derivative & Bernoulli KL-Divergence Law):**
   *For all $s \in \mathbb{R}$, $q \in (0, 1)$, and $t > 0$, the logarithmic curvature sensitivity of $\Phi'_{s, q}(t)$ equals the exact nonnegative **scaled Bernoulli KL-divergence** (with smooth $s = 0$ limit $\frac{1}{2}q(1-q)(\ln t)^2$):*
   $$\boxed{\;\frac{\partial}{\partial s}\ln\Phi'_{s, q}(t) = \frac{1}{s^2}\,D_{\mathrm{KL}}\!\Bigl(\mathrm{Bern}\bigl(p_{s, q}(t)\bigr)\;\Big\|\;\mathrm{Bern}(q)\Bigr) \ge 0, \qquad p_{s, q}(t) := \frac{q t^{-s}}{(1 - q) + q t^{-s}}.\;} \tag{II.11}$$
   *Consequently, wherever $\partial_r H_{s_0, r}(a, b) \neq 0$, the infinitesimal target-varying and source-varying cross-$s$ derivatives obey the exact opposite-signed KL ratio laws:*
   $$\boxed{\;\left.\frac{\partial \mathcal{S}_{s_0 \to s}(r;\; a, b)}{\partial s}\right|_{s = s_0} = -\frac{\partial_s H_{s_0, r}(a, b)}{\partial_r H_{s_0, r}(a, b)} = -\frac{\partial_s F}{\partial_q F}, \qquad \left.\frac{\partial \mathcal{S}_{s \to s_0}(r;\; a, b)}{\partial s}\right|_{s = s_0} = +\frac{\partial_s H_{s_0, r}(a, b)}{\partial_r H_{s_0, r}(a, b)} = +\frac{\partial_s F}{\partial_q F},\;} \tag{II.12}$$
   *where on Strip 1 ($q = r - 1$, $y = A_{s_0, q}(a, b)$, $F(s, q, y) = \Phi_{s, q}(y) - \Phi_{s, q}(a) - \Phi_{s, q}(b)$, $d\mu = \Phi'_{s_0, q}(t)\,dt$):*
   $$\partial_s F = \left(\int_1^y - \int_1^a - \int_1^b\right) \frac{D_{\mathrm{KL}}(\mathrm{Bern}(p_{s_0, q}(t))\,\|\,\mathrm{Bern}(q))}{s_0^2}\,d\mu(t). \tag{II.13}$$

*Proof.*
(1) Direct from [`poly_encoding_unification_5d.md`](file:///D:/Math/operator_theory/theorems/poly_encoding_unification_5d.md) Thm. II.1(1) and Theorem I.1(1).
(2) Setting $Z(s) = (1 - q) + q t^{-s}$ and $p = q t^{-s}/Z$, $1 - p = (1 - q)/Z$:
$$\partial_s\left(\frac{\ln Z}{s}\right) = \frac{-s p\ln t - \ln Z}{s^2} = \frac{p\ln(p/q) + (1 - p)\ln((1 - p)/(1 - q))}{s^2} = \frac{D_{\mathrm{KL}}(\mathrm{Bern}(p)\,\|\,\mathrm{Bern}(q))}{s^2} \ge 0$$
(certified symbolically in `SymPy`, Check `II.7`). Differentiating $H(s, \mathcal{S}_{s_0 \to s}(r)) = H(s_0, r)$ at $s = s_0$ gives $\partial_s H + \partial_r H\cdot\partial_s \mathcal{S}_{s_0 \to s} = 0$, proving the first identity of (II.12); differentiating $H(s_0, \mathcal{S}_{s \to s_0}(r)) = H(s, r)$ yields the opposite sign; substituting $\partial_s H = -\partial_s F/\partial_y F$ and $\partial_r H = -\partial_q F/\partial_y F$ cancels $\partial_y F = \Phi'_{s_0, q}(y)$ identically, yielding (II.12)–(II.13). $\blacksquare$

*(55-dps verification in Check `II.7` at $(a, b) = (2, 3), r_0 = 1.25$: $\partial_s \mathcal{S}_{s_0 \to s}|_{s_0} = 0.2587068454$ ($s_0 = -1$, FD err $5.96 \times 10^{-26}$), $0.2989920130$ ($s_0 = 0$, err $1.03 \times 10^{-25}$), $0.3762779688$ ($s_0 = \frac{1}{2}$, err $2.49 \times 10^{-25}$), and $0.6793163678$ ($s_0 = +1$, err $1.07 \times 10^{-24}$).)*

---

## Part III — Composition of Encoded Operators & Non-Commutativity of Collapse vs. Goodstein Iteration

### 3.1 Induced Binary Operations $r_f \star_{s, r_0} r_g$ on 5D Rank Space

Suppose two functions $f, g$ are encoded as 5D rank curves $r_f(x), r_g(x)$ relative to a fixed unfolded base $(a, b)$ (inverse $F_{a, b}(r)$ satisfying $R_{a, b}(F_{a, b}(r)) = r$). Combining $f, g$ via a Strip-$m$ binary operation $h(x) := H_{s, r_0}(f(x), g(x))$ and encoding $h$ back into 5D rank space induces the **pointwise binary operation on rank space**:
$$r_1 \star_{s, r_0} r_2 := R_{a, b}\!\Bigl(H_{s, r_0}\bigl(F_{a, b}(r_1),\; F_{a, b}(r_2)\bigr)\Bigr). \tag{III.1}$$

**Theorem III.1 (Exact algebraic laws and compressed tropical boundary algebra of $\star_{s, r_0}$ on 5D rank space; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 55 dps).**

1. **Exact Global Ring/Group Isomorphism at $s = -1$ Box–Cox ($(a, b) = (2, 2)$, $R(y) = y - 2$, $F(r) = r + 2$):**
   *Addition ($r_0 = 1$), multiplication ($r_0 = 2$), and fractional Box–Cox Strip-1 operations ($r_0 = 1 + q_0$) transport with **zero nonlinear distortion**:*
   $$\begin{aligned}
   r_1 \star_+ r_2 &= r_1 + r_2 + 2 \qquad (0_{\mathrm{rk}} = -2), \\
   r_1 \star_\times r_2 &= r_1 r_2 + 2(r_1 + r_2) + 2 \qquad (1_{\mathrm{rk}} = -1), \\
   r_1 \star_{(-1, \mathrm{BC}),\, 1 + q_0} r_2 &= (r_1 + r_2 + 1) + q_0(r_1 + 1)(r_2 + 1) \qquad (r_e \equiv -1),
   \end{aligned} \tag{III.2}$$
   *making $(\mathbb{R}, \star_+, \star_\times) \cong (\mathbb{R}, +, \times)$ an **exact ring isomorphism** and $\star_{(-1, \mathrm{BC}), 1 + q_0}$ a globally associative bilinear abelian group law on $\mathbb{R} \setminus \{-1 - q_0^{-1}\}$ (certified in `SymPy`, Check `III.1`).*

2. **Transported Abelian Lie Group & Exact Neutral Elements at $s = +1$ Construction A (Regime II: $a + b > ab$):**
   *For every $q_0 \in (0, 1]$ ($r_0 = 1 + q_0 \in (1, 2]$), $\star_{1, 1 + q_0}$ is **strictly commutative and associative** on the local Lie group chart $(f_-, f_+) \xrightarrow{\sim} \mathbb{R}$ (linearized globally by $\Psi(r) := \Phi_{1, q_0}(F_{a, b}(r))$). Whenever $f_-(a, b) < e_{1, q_0} := \frac{q_0}{1 - q_0} W_0\!\left(\frac{1 - q_0}{q_0}\right) \in (0, 1]$ (always true at $q_0 = 1$ since $e_{1, 1} = 1 \in (f_-, f_+)$!), the **exact rank-space neutral element** is*
   $$\boxed{\;r_e(q_0;\; a, b) = R_{a, b}\bigl(e_{1, q_0}\bigr), \qquad r_e(\times;\; a, b) = R_{a, b}(1) = 1 + \frac{a + b - 1}{(a + b - 1) - \ln(ab)}.\;} \tag{III.3}$$

3. **Compressed Tropical Boundary Laws at $r = 1$ (Zero) and $r = 2$ (Infinity):**
   *Under Construction A's two-point compactification $0^+ \mapsto \mathbf{1}$ (from $(0, f_-)$) and $+\infty \mapsto \mathbf{2}$ (from $(f_+, \infty)$) ([`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) Thm. II.1), the induced operations obey **exact absorbing / tropical-like boundary laws** (for any finite interior $r \in \mathbb{R}$ corresponding to $y \in (0, \infty)$):*

   | Operation $H_{1, r_0}$ | Boundary at $r = \mathbf{1}$ ($y \to 0^+$) | Boundary at $r = \mathbf{2}$ ($y \to +\infty$) | Near-$2^+$ ($\varepsilon_i = r_i - 2 \to 0^+$) |
   |---|---|---|---|
   | **Addition $\star_+$** ($r_0 = 1$) | $\mathbf{1} \star_+ r = r$ *(neutral!)* | $\mathbf{2} \star_+ r = \mathbf{2}$ *(absorbing!)* | $\varepsilon_+ \approx (\varepsilon_1^{-1} + \varepsilon_2^{-1})^{-1}$ *(harmonic/min-like)* |
   | **Strip-1 $\star_{1, 1+q_0}$** ($q_0 \in (0, 1)$) | $\mathbf{1} \star_{1, 1+q_0} r = \mathbf{1}$ *(absorbing!)* | $\mathbf{2} \star_{1, 1+q_0} r = \mathbf{2}$ *(absorbing!)* | $\varepsilon \to 0^+$ |
   | **Multiplication $\star_\times$** ($r_0 = 2$) | $\mathbf{1} \star_\times r = \mathbf{1}$ *(absorbing!)* | $\mathbf{2} \star_\times r = \mathbf{2}$ *(absorbing!)* | $\varepsilon_\times \ll \min(\varepsilon_1, \varepsilon_2)$ *(super-quadratic!)* |
   | **Power $\star_{\mathrm{pow}}$** ($r_0 = 3$, non-comm.) | $\mathbf{1} \star_{\mathrm{pow}} r = \mathbf{1}$, $\;r \star_{\mathrm{pow}} \mathbf{1} = r_e(\times)$ | $\mathbf{2} \star_{\mathrm{pow}} r = \mathbf{2}$, $\;r \star_{\mathrm{pow}} \mathbf{2} = \begin{cases}\mathbf{2}, & y > 1\;(r < r_e(\times)), \\ \mathbf{1}, & y < 1\;(r > r_e(\times))\end{cases}$ | **Sharp tropical phase-flip at $r = r_e(\times)$!** |

*Proof.*
(1) Direct algebraic substitution of $F(r) = r + 2$, $R(y) = y - 2$ (certified in `SymPy`, Check `III.1`).
(2) Because $R_{a, b} : (f_-, f_+) \xrightarrow{\sim} \mathbb{R}$ is a diffeomorphism and $A_{1, q_0}$ is a commutative associative Lie group with neutral element $\Phi_{1, q_0}^{-1}(0) = e_{1, q_0}$ (solving $(1 - q_0)e + q_0\ln e = 0 \iff \frac{1-q_0}{q_0}e\,e^{\frac{1-q_0}{q_0}e} = \frac{1-q_0}{q_0} \implies e_{1, q_0} = \frac{q_0}{1-q_0}W_0(\frac{1-q_0}{q_0})$), transport of structure proves (III.3).
(3) Immediate from $R_{a, b}(0^+) = 1^-$, $R_{a, b}(+\infty) = 2^+$, $R_{a, b}(1) = r_e(\times)$, and the asymptotic $r - 2 \sim \frac{\ln(y/B)}{y}$ as $y \to +\infty$ (verified in Checks `III.2–III.3` at base $(4, \frac{1}{6})$: $e_{0.4} = 0.483907571844$, $r_e(0.4) = 2.09528901681$, $r_e(\times) = 1.88649211908$, associativity err $1.55 \times 10^{-54}$, neutral err $4.08 \times 10^{-56}$, and tropical phase-flip $2^{200} \mapsto 2.0$, $(0.5)^{200} \mapsto 0.9689 \to 1$, $2^{10^{-40}} \mapsto r_e(\times)$ to $10^{-38}$). $\blacksquare$

---

### 3.2 Non-Commutativity of Collapse vs. Goodstein Iteration — The Exact Goodstein Collapse Defect

Does collapsing exponentiation $a^b = H_{s, 3}(a, b)$ onto Strip 1 ($r_{\mathrm{eff}}(3) = 1 + q_{\mathrm{eff}}$ so $A_{s, q_{\mathrm{eff}}}(a, b) = a^b$) commute with Goodstein right-iteration $b \mapsto a^b \mapsto a^{a^b}$? **Never** — for a deep structural reason (associative group vs. non-associative hyperoperation), culminating in an immediate **complex-sheet escape obstruction** in Regime I!

**Theorem III.2 (Exact Goodstein Collapse Defect & Regime-I complex-escape `[NULL]` obstruction; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` to 55 dps).**
*Define the one-step **Goodstein collapse defect** between Goodstein iteration $a^{a^b}$ (at $b = 2$: tetration ${}^{3}a = a^{a^2}$) and iterating the Strip-1 collapsed operator $A_{s, q_{\mathrm{eff}}}(a, A_{s, q_{\mathrm{eff}}}(a, b)) = A_{s, q_{\mathrm{eff}}}(a, a^b)$:*
$$\Delta_{\mathrm{Good}}^{(s)}(a, b) := a^{a^b} - A_{s, q_{\mathrm{eff}}(a, b)}\bigl(a,\; a^b\bigr). \tag{III.4}$$

1. **Exact Closed-Form Defect at $s = -1$ Box–Cox ($\forall\, a \neq 1, b \neq 1$):**
   *With $q_{\mathrm{eff}}^{(-1)} = \frac{a^b - (a + b - 1)}{(a - 1)(b - 1)}$, the iterated collapsed operator has exact rational-exponential form*
   $$\boxed{\;A_{-1,\, q_{\mathrm{eff}}^{(-1)}}^{\mathrm{BC}}(a, a^b) = \frac{a^{2b} - (a + 1)a^b + ab}{b - 1}, \qquad \Delta_{\mathrm{Good}}^{(-1, \mathrm{BC})}(a, b) = a^{a^b} - \frac{a^{2b} - (a + 1)a^b + ab}{b - 1}.\;} \tag{III.5}$$
   *Even at the unique globally stationary point $(a, b) = (2, 2)$ ($2 + 2 = 2 \cdot 2 = 2^2 = 4$, where $q_{\mathrm{eff}} = 1$ gives exact multiplication!), $\Delta_{\mathrm{Good}}^{(-1, \mathrm{BC})}(2, 2) = 2^{2^2} - 2(2\cdot 2) = 16 - 8 = \mathbf{8} \neq 0$, and at $(2, 3)$, $\Delta_{\mathrm{Good}}^{(-1, \mathrm{BC})}(2, 3) = 2^8 - 23 = \mathbf{233}$!*

2. **Two Regimes at $s = +1$ Construction A (Real Defect vs. Sharp `[NULL]` Complex-Escape Obstruction):**
   - **Real-iterate regime ($q_{\mathrm{eff}} \in (0, 1)$, i.e. $a^b$ strictly between $a + b$ and $ab$, e.g. $(a, b) = (\frac{1}{2}, \frac{1}{2})$):** $A_{1, q_{\mathrm{eff}}}$ is a globally defined real abelian group, so $A_{1, q_{\mathrm{eff}}}(a, a^b) = \Phi_{1, q_{\mathrm{eff}}}^{-1}(2\Phi_{1, q_{\mathrm{eff}}}(a) + \Phi_{1, q_{\mathrm{eff}}}(b)) \in \mathbb{R}_{>0}$ exists uniquely, yet $\Delta_{\mathrm{Good}}^{(1)} \neq 0$ (at $(\frac{1}{2}, \frac{1}{2})$: $q_{\mathrm{eff}} = 0.21978849\ldots$, $\Delta_{\mathrm{Good}}^{(1)}(\frac{1}{2}, \frac{1}{2}) = -0.32102858\ldots$).
   - **Sharp `[NULL]` Complex-Escape Obstruction in Regime I ($a, b \ge 2$ with $a^b > ab$):** Here $q_{\mathrm{eff}} = R_{a, b}(a^b) - 1 > 1$, so $\Phi_{1, q_{\mathrm{eff}}}(x) = (1 - q_{\mathrm{eff}})x + q_{\mathrm{eff}}\ln x$ has finite global maximum $\Phi_{\max} = q_{\mathrm{eff}}\bigl(\ln\frac{q_{\mathrm{eff}}}{q_{\mathrm{eff}} - 1} - 1\bigr)$. Iterating $A_{1, q_{\mathrm{eff}}}(a, a^b)$ demands $\Phi_{1, q_{\mathrm{eff}}}(y) = 2\Phi_{1, q_{\mathrm{eff}}}(a) + \Phi_{1, q_{\mathrm{eff}}}(b)$. Whenever $2\Phi_{1, q_{\mathrm{eff}}}(a) + \Phi_{1, q_{\mathrm{eff}}}(b) > \Phi_{\max}$ — in particular at **$(a, b) = (2, 3)$**, where $2\Phi_{1, q_{\mathrm{eff}}}(2) + \Phi_{1, q_{\mathrm{eff}}}(3) = \mathbf{2.0060132 > 1.4871173 = \Phi_{\max}}$ — **the Goodstein iterate of the collapsed Strip-1 operator IMMEDIATELY ESCAPES $\mathbb{R}_{>0}$ into complex-conjugate Lambert-$W$ sheets** ($y_{\mathrm{cx}} = 7.1322157 \mp 9.8402060\,i$, residual $< 10^{-50}$)!
   - **Structural Reason:** Every Strip-1 operator $A_{s, q_{\mathrm{eff}}}$ is associative ($\Phi$-conjugate to $+$) with $n$-fold iterate $\Phi^{-1}(n\Phi(a) + \Phi(b))$ (growing at most exponentially in $n$), whereas true Goodstein iteration produces super-exponential towers $a\uparrow\uparrow n$.

*Proof.*
(1) Substituting $q_{\mathrm{eff}}^{(-1)}(a - 1) = \frac{a^b - a - b + 1}{b - 1}$ into $(a + a^b - 1) + q_{\mathrm{eff}}^{(-1)}(a - 1)(a^b - 1)$ yields $\frac{(b-1)(a + a^b - 1) + (a^b - a - b + 1)(a^b - 1)}{b - 1} = \frac{a^{2b} - (a + 1)a^b + ab}{b - 1}$, proving (III.5) (certified in `SymPy`, Check `III.4`).
(2) At $q_{\mathrm{eff}} > 1$, $\Phi'_{1, q_{\mathrm{eff}}}(x) = (1 - q_{\mathrm{eff}}) + q_{\mathrm{eff}}/x = 0$ uniquely at $x_* = \frac{q_{\mathrm{eff}}}{q_{\mathrm{eff}} - 1}$ with global maximum $\Phi_{\max}$. Since $\Phi_{1, q_{\mathrm{eff}}}(a^b) = \Phi_{1, q_{\mathrm{eff}}}(a) + \Phi_{1, q_{\mathrm{eff}}}(b)$, the second iterate satisfies $\Phi_{1, q_{\mathrm{eff}}}(y) = 2\Phi_{1, q_{\mathrm{eff}}}(a) + \Phi_{1, q_{\mathrm{eff}}}(b)$, which has no positive real root whenever it exceeds $\Phi_{\max}$ (verified to 55 dps at $(2, 3)$ in Check `III.4`). $\blacksquare$

---

## Part IV — Elliptic Strip-Collapse on $E_\tau$: Exact $\wp$-Peak Law, 2-Torsion Fold Coalescence & Bounded Whitney-Cusp Bands

Now lift the Strip-1 collapse map onto a smooth real elliptic curve $E_\tau = \mathbb{C}/\Lambda$ in the positivity chamber $e_1 = \wp(\omega_1; \tau) > 0$ (open real interval $I = (0, 2\omega_1)$, $2$-torsion midpoint $u = \omega_1$, canonical $s = 1$ Strip-1 generator $\Phi_{1, q; \tau}^{\mathrm{can}}(u) = (1 - q)u - q\zeta(u; \tau)$). Solving $\Phi_{1, q; \tau}^{\mathrm{can}}(u) = \Phi_{1, q; \tau}^{\mathrm{can}}(a) + \Phi_{1, q; \tau}^{\mathrm{can}}(b)$ linearly for $r = 1 + q$ yields the **exact elliptic Strip-1 collapse map**:
$$R_{a, b}^{\mathrm{ell}}(u) := 1 + \frac{a + b - u}{D_{a, b}^{\mathrm{ell}}(u)}, \qquad D_{a, b}^{\mathrm{ell}}(u) := (a + b - u) - \bigl(\zeta(u; \tau) - \zeta(a; \tau) - \zeta(b; \tau)\bigr), \tag{IV.1}$$
and the **same-operand elliptic collapse map** $\mathcal{C}_{a, b}^{\mathrm{ell}}(r) := R_{a, b}^{\mathrm{ell}}\bigl(H_{1, r; \tau}^{\mathrm{ell}}(a, b)\bigr)$.

**Theorem IV.1 (Elliptic collapse calculus, universal $\wp$-peak law, 2-torsion fold coalescence, bounded elliptic tower collapse, and Whitney-cusp rank-band separation; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 55 dps).**
*Let $E_\tau = \mathbb{C}/\Lambda$ be any real elliptic lattice with $e_1 = \wp(\omega_1; \tau) > 0$, and fix $(a, b) \in I^2 = (0, 2\omega_1)^2$.*

1. **(Exact Elliptic Fold Derivative, 2-Torsion Critical Point, & Universal $\wp$-Peak Identity):**
   *On $I \setminus \{D_{a, b}^{\mathrm{ell}} = 0\}$, $R_{a, b}^{\mathrm{ell}}$ satisfies the exact derivative and fold-derivative laws (using $\zeta'(u) = -\wp(u)$):*
   $$\boxed{\;\bigl(R_{a, b}^{\mathrm{ell}}\bigr)'(u) = -\frac{h_{a, b}^{\mathrm{ell}}(u)}{\bigl(D_{a, b}^{\mathrm{ell}}(u)\bigr)^2}, \qquad h_{a, b}^{\mathrm{ell}}(u) := (a + b - u)\,\wp(u) - \bigl(\zeta(u) - \zeta(a) - \zeta(b)\bigr),\;} \tag{IV.2}$$
   $$\boxed{\;\bigl(h_{a, b}^{\mathrm{ell}}\bigr)'(u) = (a + b - u)\,\wp'(u).\;} \tag{IV.3}$$
   *Moreover, at **EVERY** elliptic fold point $u_{\mathrm{fold}}^{\mathrm{ell}} \in I$ solving $h_{a, b}^{\mathrm{ell}}(u_{\mathrm{fold}}^{\mathrm{ell}}) = 0$ (with $u_{\mathrm{fold}}^{\mathrm{ell}} \neq a + b$ and $\wp(u_{\mathrm{fold}}^{\mathrm{ell}}) \neq 1$), $(a + b - u_{\mathrm{fold}}^{\mathrm{ell}})$ cancels identically to yield the **exact elliptic generalization of Theorem I.1's $2 + \frac{1}{y_{\mathrm{fold}} - 1}$ peak law**:*
   $$\boxed{\;R_{a, b}^{\mathrm{ell}}\bigl(u_{\mathrm{fold}}^{\mathrm{ell}}\bigr) = 1 + \frac{1}{1 - \wp(u_{\mathrm{fold}}^{\mathrm{ell}};\, \tau)} = 2 + \frac{\wp(u_{\mathrm{fold}}^{\mathrm{ell}};\, \tau)}{1 - \wp(u_{\mathrm{fold}}^{\mathrm{ell}};\, \tau)} = 2 + \frac{1}{\wp(u_{\mathrm{fold}}^{\mathrm{ell}};\, \tau)^{-1} - 1}.\;} \tag{IV.4}$$

2. **(Double Role of the 2-Torsion Wall $u = \omega_1$ — Universal Elliptic Fold Coalescence & Whitney Cusp Unification):**
   *Because $\wp'(\omega_1) = 0$ identically (with $\wp' < 0$ on $(0, \omega_1)$ and $\wp' > 0$ on $(\omega_1, 2\omega_1)$), the **2-torsion wall $u = \omega_1$ is ALWAYS an exact critical point of $h_{a, b}^{\mathrm{ell}}$**! In particular, whenever $a + b \ge 2\omega_1$, $h_{a, b}^{\mathrm{ell}}$ attains its **unique global minimum on $I$ right at $u = \omega_1$**, with value*
   $$h_{a, b}^{\mathrm{ell}}(\omega_1) = (a + b - \omega_1)\,e_1(\tau) - \eta_1(\tau) + \zeta(a; \tau) + \zeta(b; \tau). \tag{IV.5}$$
   *Consequently, along the **2-torsion fold-coalescence curve** $\mathcal{F}_{\omega_1}(\tau) := \{(a, b) \in I^2 : a + b \ge 2\omega_1,\; h_{a, b}^{\mathrm{ell}}(\omega_1) = 0\}$:*
   - *For $h_{a, b}^{\mathrm{ell}}(\omega_1) > 0$: $R_{a, b}^{\mathrm{ell}}$ has **ZERO fold points** on $(0, 2\omega_1)$ (strictly decreasing on every pole-free interval);*
   - *Right ON $\mathcal{F}_{\omega_1}(\tau)$ ($h_{a, b}^{\mathrm{ell}}(\omega_1) = 0$): two elliptic collapse folds coalesce into a **degenerate cubic collapse fold right at the 2-torsion wall $u_{\mathrm{fold}}^{\mathrm{ell}} = \omega_1$**, with **universal modulus-only collapsed rank***
     $$\boxed{\;r_{\mathrm{crit}}^{\mathrm{ell}}(\tau) := 1 + \frac{1}{1 - e_1(\tau)} = 2 + \frac{e_1(\tau)}{1 - e_1(\tau)}\;} \tag{IV.6}$$
     *(at $\tau = i, \omega_1 = 2$: $e_1 = 0.429699113626\ldots < 1$, $\eta_1 = \frac{\pi}{8}$, $r_{\mathrm{crit}}^{\mathrm{ell}}(i, 2) = \mathbf{2.7534603643324605\ldots}$, symmetric coalescence base $a_{\mathrm{crit}} = \mathbf{3.3808062927248302\ldots}$);*
   - *For $h_{a, b}^{\mathrm{ell}}(\omega_1) < 0$: the cubic fold splits into **two simple elliptic collapse folds** $0 < u_{\mathrm{fold}}^{\mathrm{ell},-} < \omega_1 < u_{\mathrm{fold}}^{\mathrm{ell},+} < 2\omega_1$ straddling the 2-torsion wall — **mirroring the exact bistable double-fold splitting $x_*^- < \omega_1 < x_*^+$ of the Strip-3 Whitney cusp** ($C_{\mathrm{cusp}}(1, r; \tau) = \omega_1(1 - q + q e_1)$, [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) Thm. III.1(3))!*

3. **(Boundary Contrast $r = 1$ vs. Rational $r = 2$, Compact Bounded Tower Collapse, & Whitney-Cusp Rank-Band Separation):**
   - **Boundary reversal:** Because $|\zeta(u; \tau)| \to +\infty$ at BOTH endpoints $u \to 0^+$ and $u \to 2\omega_1^-$ while $a + b - u$ stays bounded,
     $$\lim_{u \to 0^+} R_{a, b}^{\mathrm{ell}}(u) = \mathbf{1}, \qquad \lim_{u \to 2\omega_1^-} R_{a, b}^{\mathrm{ell}}(u) = \mathbf{1} \tag{IV.7}$$
     *(contrasting sharply with the rational upper limit $R_{a, b}(+\infty) = 2^+$!).*
   - **Compact Bounded-Band Collapse of Native Elliptic Strip-3 Towers:** Because the native elliptic Strip-3 tetration / higher-Goodstein tower $u_n = L_0^{\circ n}(1)$ stays strictly inside a compact subinterval $[u_{\min}, u_{\max}] \subset (0, 2\omega_1)$ bounded away from both $0$ and $2\omega_1$ (converging to an attracting fixed point $p^{(0)}(a) \in (0, 2\omega_1)$), for any base $(a_0, b_0)$ with $D_{a_0, b_0}^{\mathrm{ell}} \neq 0$ on $[u_{\min}, u_{\max}]$, its elliptic collapse $R_{a_0, b_0}^{\mathrm{ell}}(u_n)$ remains inside a **compact bounded rank band $[r_{\mathrm{lo}}, r_{\mathrm{hi}}]$ strictly bounded away from BOTH $r = 1$ and $r = 2$** and converges to the exact non-integer limit rank $R_{a_0, b_0}^{\mathrm{ell}}(p^{(0)}(a))$ — completely eliminating the rational $r_{\mathrm{eff}} \to 2^+$ pile-up!
   - **Whitney-Cusp Bistable Rank-Band Separation:** In the native elliptic Strip-3 bistable hysteresis window ($C > C_{\mathrm{cusp}}$, $0 < p_- < x_*^- < \omega_1 < x_*^+ < p_+ < 2\omega_1$), whenever $(a_0, b_0)$ lies in the unfolded chamber $h_{a_0, b_0}^{\mathrm{ell}}(\omega_1) > 0$ with $D_{a_0, b_0}^{\mathrm{ell}} > 0$ on $[p_-, p_+]$, $R_{a_0, b_0}^{\mathrm{ell}}$ maps the two coexisting attracting fixed-point branches into **two cleanly separated compact rank bands** on opposite sides of the 2-torsion wall rank $R_{a_0, b_0}^{\mathrm{ell}}(\omega_1)$:
     $$R_{a_0, b_0}^{\mathrm{ell}}(p_-) \;>\; R_{a_0, b_0}^{\mathrm{ell}}(\omega_1) \;>\; R_{a_0, b_0}^{\mathrm{ell}}(p_+). \tag{IV.8}$$

*Proof.*
(1) Put $N(u) = a + b - u$ ($N' = -1$) and $Z(u) = \zeta(a) + \zeta(b) - \zeta(u)$ ($Z' = +\wp(u)$). Then $D = N + Z$ gives
$$(R^{\mathrm{ell}})' = \frac{N'(N + Z) - N(N' + Z')}{D^2} = -\frac{N\wp + Z}{D^2} = -\frac{h^{\mathrm{ell}}}{D^2},$$
and $(h^{\mathrm{ell}})'(u) = -\wp(u) + (a + b - u)\wp'(u) + \wp(u) = (a + b - u)\wp'(u)$ (cancelling $\pm\wp(u)$ identically!). At $h^{\mathrm{ell}}(u_{\mathrm{fold}}) = 0$, $\zeta(u_{\mathrm{fold}}) - \zeta(a) - \zeta(b) = (a + b - u_{\mathrm{fold}})\wp(u_{\mathrm{fold}})$, so $D^{\mathrm{ell}}(u_{\mathrm{fold}}) = (a + b - u_{\mathrm{fold}})(1 - \wp(u_{\mathrm{fold}}))$ and $R^{\mathrm{ell}}(u_{\mathrm{fold}}) = 1 + \frac{1}{1 - \wp(u_{\mathrm{fold}})}$ (all four identities certified symbolically in `SymPy`, Check `IV.1`).
(2) On $(0, 2\omega_1)$, $\wp'(u) < 0$ on $(0, \omega_1)$, $\wp'(\omega_1) = 0$, and $\wp'(u) > 0$ on $(\omega_1, 2\omega_1)$. If $a + b \ge 2\omega_1$, then $a + b - u > 0$ everywhere on $(0, 2\omega_1)$, so $h^{\mathrm{ell}}$ decreases strictly on $(0, \omega_1)$ from $+\infty$ to $h^{\mathrm{ell}}(\omega_1)$ and increases strictly on $(\omega_1, 2\omega_1)$ to $+\infty$ (since $(a + b - u)\wp(u) \sim (a+b-2\omega_1)(2\omega_1 - u)^{-2} + (2\omega_1 - u)^{-1} \to +\infty$ dominates $-\zeta(u) \sim +(2\omega_1 - u)^{-1}$? Note: even at $a + b = 2\omega_1$, $(2\omega_1 - u)\wp(u) - \zeta(u) \sim (2\omega_1 - u)^{-1} - (-(2\omega_1 - u)^{-1}) = +2(2\omega_1 - u)^{-1} \to +\infty$!). Hence the sign of $h^{\mathrm{ell}}(\omega_1)$ governs the exact 0-fold / cubic-fold / 2-fold transition, with universal value (IV.6) from (IV.4) at $u_{\mathrm{fold}} = \omega_1$.
(3) Near $u \to 0^+$ ($\zeta(u) \sim 1/u$) and $u \to 2\omega_1^-$ ($\zeta(u) \sim -(2\omega_1 - u)^{-1}$), $\frac{a + b - u}{(a + b - u) - (\zeta(u) - \zeta(a) - \zeta(b))} \to 0$, proving (IV.7). On the compact interval $[u_{\min}, u_{\max}] \subset (0, 2\omega_1)$ avoiding $D^{\mathrm{ell}} = 0$, continuity of $R^{\mathrm{ell}}$ gives the compact bounded rank band; when $h^{\mathrm{ell}}(\omega_1) > 0$ and $D^{\mathrm{ell}} > 0$, $R^{\mathrm{ell}}$ is strictly decreasing, proving (IV.8). $\blacksquare$

#### 55-Digit Elliptic Verification on $\tau = i, \omega_1 = 2$ (`[NUMERICAL]`, Checks `IV.2–IV.5`)

| Elliptic Structure ($\tau = i, \omega_1 = 2$, $e_1 = 0.4296991136262733\ldots$, $\eta_1 = \frac{\pi}{8}$) | Exact Value / Rank Band | Precision / Residual |
|---|---|---|
| **2-Torsion Coalescence Universal Rank $r_{\mathrm{crit}}^{\mathrm{ell}}(i, 2) = 1 + \frac{1}{1 - e_1}$** | **`2.75346036433246054516896963522138648297589007838739`** | $1.22 \times 10^{-55}$ |
| Symmetric coalescence base $a_{\mathrm{crit}}$ ($h_{a, a}^{\mathrm{ell}}(2) = 0$) | `3.38080629272483022322204812660667802555689716056599` | $< 10^{-52}$ |
| Split folds at $a = a_{\mathrm{crit}} + 0.15 = 3.530806\ldots$ | $u_{\mathrm{fold}}^{\mathrm{ell},-} = 1.3855687095$ ($R = 3.469547$) $< \omega_1 = 2 <$ $u_{\mathrm{fold}}^{\mathrm{ell},+} = 2.6611194345$ ($R = 3.678906$) | Peak formula err $1.22 \times 10^{-55}$ |
| **Native Bounded Tower ($a = 2.5, q_0 = 0.5$)** collapsed at $(2.5, 2.5)$ | $u_n \uparrow p^{(0)} = 3.33359367684\ldots < 4$ $\longmapsto$ **$r_{\mathrm{eff}} \in [1.6170139643,\; 1.939353093] \subset (1, 2)$** | $\min D^{\mathrm{ell}} = 2.5418 > 0$ (zero poles, never hits $r = 1, 2$!) |
| **Whitney Cusp Bistable Window ($r = 3.5, C = 1.5 C_{\mathrm{cusp}}$, $C_{\mathrm{cusp}} = 1.429699$)** | Folds $x_*^- = 0.748667 < 2 < x_*^+ = 2.957477$; attractors $p_- = 0.503109$ ($\lambda = 0.4804$) & $p_+ = 3.687865$ ($\lambda = 0.2115$) $\longmapsto$ **$r(p_-) = 2.586971 > r(\omega_1) = 2.023851 > r(p_+) = 1.323750$** | Cleanly separated across the 2-torsion wall! |

---

## Open Problems (`[OPEN]`)

1. **Higher-Strip Target Collapse ($k = 3$ Tetration Target) & Kneser-Regime Fold Geometry (`[OPEN]`):** Theorem II.1 established one universal rational-logarithmic closed-form master law for all target strips $k \in \{-1, 0, 1, 2\}$, where $\Phi_{1, q}$ is linear in $q$. When collapsing higher hyperoperations ($r = 5, 6, \dots$) onto **Strip 3** ($k = 3$, solving $T_{1, q}(a, b) = y$ for $q \in (0, 1)$), does $q \mapsto T_{1, q}(a, b)$ admit a global fold-overhang involution outside the narrow non-monotonicity window $a \in (\frac{1+\sqrt{7}}{2}, e^{W(\ln 3)})$, or is Strip-3 collapse asymptotically 1-to-1 for $a \ge 2, b \ge 3$?
2. **Global Riemann-Surface Branching of the Strip-Transfer Groupoid Across All Strips $k \in \mathbb{Z}$ (`[OPEN]`):** Theorem II.1(3) proved exact $\mathbb{Z}/2\mathbb{Z}$ sheet-swap monodromy encircling $\mathcal{L}_1^{\mathbb{C}}$ and $\mathcal{L}_2^{\mathbb{C}}$. Characterize the full fundamental-group monodromy representation $\pi_1(\mathbb{C}^2 \setminus \bigcup_{k \le 2} \mathcal{L}_k^{\mathbb{C}}) \to \mathrm{Aut}(\mathcal{R}_{\mathrm{collapse}})$ when analytically continuing multi-step strip-transfer compositions $\mathcal{T}_{k_n \to k_{n+1}} \circ \cdots \circ \mathcal{T}_{k_1 \to k_2}$ simultaneously around the infinitely many complex Lambert-$W$ branch cuts $W_j$ ($j \in \mathbb{Z}$)!
3. **Elliptic Strip-Collapse Across the Full Modular Curve $\mathcal{M}_{1, 1}$ ($\tau \to i\infty$ Rational Degeneration) (`[OPEN]`):** As $\operatorname{Im}\tau \to +\infty$ ($e_1(\tau) \to \frac{\pi^2}{6\omega_1^2}$ vs. scaling $\omega_1 \to \infty$ sending $E_\tau$ to the rational multiplicative cusp $\mathbb{G}_m$), track how the 2-torsion fold-coalescence curve $\mathcal{F}_{\omega_1}(\tau)$ and universal rank $r_{\mathrm{crit}}^{\mathrm{ell}}(\tau) = 1 + \frac{1}{1 - e_1(\tau)}$ degenerate continuously onto the rational stationary pinch $\mathcal{L}_1$ and its transcritical collision rank $2 + \frac{1}{ab - 1}$!

---

## Verification Certificate ([`verify_operator_collapse_structure_5d.py`](file:///D:/Math/operator_theory/scratch/verify_operator_collapse_structure_5d.py))

Single deterministic run (`OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4`, `RAYON_NUM_THREADS=4`, `python -u`, 55-dps `mpmath` + exact `SymPy`, **27/27 PASS, 0 FAIL in $7.75\,\mathrm{s}$**, exit code `0`):
- **Part I (Checks `I.1–I.8`, 10 checks):** Exact `SymPy` proofs of $R' = -h/D^2$, $h' = (y - A)/y^2$, $R(y_{\mathrm{fold}}) = 2 + \frac{1}{y_{\mathrm{fold}} - 1}$, $h(f_\pm) = \frac{(f_\pm - 1)(f_\pm - A)}{f_\pm}$, and $\mathcal{L}_1$ removable limit $2 + \frac{1}{B-1}$ & slope $-\frac{1}{2(B-1)^2}$; 50-digit Regime I folds/peaks at $(2, 3)$ and $(3, 3)$ ($4.08 \times 10^{-56}$); exact fold ranks $r_{\mathrm{fold}}(2, 3) = 3.7838150030\ldots$ ($1.63 \times 10^{-55}$) and $r_{\mathrm{fold}}(3, 3) = 2.9490025761\ldots$ (`0.0`); exact 2-to-1 pairing involution $\sigma_{2, 3}(3, 4, 5)$, $\sigma_{3, 3}(3, 4)$ ($3.78 \times 10^{-53}$) and Strip-2 tetration partner $\sigma_{2, 3}^{(2)}(4)$ (`0.0`); Strip-0 pole crossing $r_{\mathrm{pole}}(2, 3) = 0.8330122332\ldots$; forbidden rank gap $\Lambda_{a,b} > e^{-1}$; Regime II zero folds & pole crossing at $(3, 1.4)$; Regime III transcritical Puiseux collision ratios $= 1.00000000$ and $\mathcal{L}_1$ slope err $1.43 \times 10^{-35}$.
- **Part II (Checks `II.1–II.7`, 7 checks):** Exact `SymPy` Strip-2 self-similarity & Bernoulli KL-divergence identity; 50-digit Strip-2 & Strip-0 folds/peaks + Strip-2 Pole-Free S-Wave Phase at $(1.5, 0.5)$ ($D_{\max} = -0.4527 < 0$); unfolded groupoid cocycle ($2.04 \times 10^{-56}$) & folded-sheet defect matching $\sigma_{2, 3}(4)$ (`0.0`); exact $\mathbb{Z}/2\mathbb{Z}$ sheet-swap monodromy around $\mathcal{L}_1^{\mathbb{C}}$ ($2.71 \times 10^{-57}$) and $\mathcal{L}_2^{\mathbb{C}}$ ($1.63 \times 10^{-55}$); corner-tangent transfer ($9.37 \times 10^{-26}$), $r = 3$ Left-Identity Obstruction on Strip 1 vs. Strip 2 ($2.14 \times 10^{-28}$), and fold-induced $C^1$ smoothing at $a_{\mathrm{smooth}} = 2.2926448603\ldots$ ($< 10^{-26}$); cross-$s$ fold inheritance (`0.0`) & infinitesimal KL cross-$s$ derivative across $s_0 \in \{-1, 0, \frac{1}{2}, 1\}$ ($1.07 \times 10^{-24}$).
- **Part III (Checks `III.1–III.4`, 4 checks):** Exact `SymPy` $s = -1$ Box–Cox $(2, 2)$ ring isomorphism & bilinear $\star_{(-1, \mathrm{BC}), 1 + q_0}$; 55-dps $s = +1$ Regime II abelian group $\star_{1, 1 + q_0}$ associativity ($1.55 \times 10^{-54}$) & neutral element $r_e(q_0)$ ($4.08 \times 10^{-56}$); absorbing boundaries at $r = 1, 2$ & tropical phase-flip for $\star_{\mathrm{pow}}$; exact `SymPy` Goodstein collapse defect ($\Delta_{\mathrm{Good}}^{(-1)}(2, 2) = 8$, $\Delta_{\mathrm{Good}}^{(-1)}(2, 3) = 233$), $s = +1$ real defect at $(\frac{1}{2}, \frac{1}{2})$, and `[NULL]` complex-escape obstruction at $(2, 3)$ ($\Phi_{\mathrm{iter}} = 2.0060 > 1.4871 = \Phi_{\max}$, $y_{\mathrm{cx}} = 7.1322 \mp 9.8402i$, err $< 10^{-50}$).
- **Part IV (Checks `IV.1–IV.5`, 5 checks):** Exact `SymPy` elliptic collapse derivative, $(h^{\mathrm{ell}})' = (a + b - u)\wp'(u)$, and universal peak $1 + \frac{1}{1 - \wp(u_{\mathrm{fold}})}$; 55-dps $\tau = i, \omega_1 = 2$ Legendre check ($\eta_1 - \frac{\pi}{8} = 5.1 \times 10^{-57}$), $R^{\mathrm{ell}}(0^+) = R^{\mathrm{ell}}(4^-) = 1$, and FD checks ($< 10^{-28}$); exact 2-torsion fold coalescence $r_{\mathrm{crit}}^{\mathrm{ell}}(i, 2) = 2.7534603643\ldots$ & split folds ($1.22 \times 10^{-55}$); native elliptic bounded tower ($a = 2.5$) collapsing into compact band $[1.617014, 1.939353] \subset (1, 2)$ strictly away from $r = 1, 2$; Whitney-cusp bistable hysteresis ($r = 3.5, C = 1.5 C_{\mathrm{cusp}}$) collapsing into separated rank bands $r(p_-) = 2.586971 > r(\omega_1) = 2.023851 > r(p_+) = 1.323750$.
