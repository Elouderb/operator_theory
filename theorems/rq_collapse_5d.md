# The $(r, q) \to r$ Dimensional Collapse: 5D Master Architecture $\mathcal{M}_5 = (s, u, r, a, b)$, Multi-Rung Corner Classification ($r = 1, 2, 3$), and Contact/Homothety Cleanups

**Date:** 2026-12-13  
**Author:** `(r, q) → r` Dimensional Collapse Researcher  
**Scope:** Complete theorem-by-theorem structural audit of collapsing the 6-dimensional master space $\mathcal{M}_6(\tau) = \{(s, u, q, r, a, b)\}$ ([`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md)) along the Goodstein-strip diagonal $q = \{r\} := r - \lfloor r \rfloor$ into the 5-dimensional space $\mathcal{M}_5(\tau) = \{(s, u, r, a, b)\}$ (and 6D modular bundle $\mathcal{M}_6^{\mathrm{mod}} \to \mathcal{M}_{1,1}$), deriving new exact corner theorems at $r = 1$ and $r = 3$ across all $s \in \mathbb{R}$, auditing the elliptic Whitney cusp survival vs. loss, and proving five concrete geometric cleanups alongside exact `[NULL]` obstructions.  
**Verification Script:** [`scratch/verify_rq_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_rq_collapse_5d.py) (**27/27 checks passing in 7.90 s** at $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 40-digit `mpmath` numerical verifications).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by pure hand.
- **`[PROVED (computer-assisted)]`** — proof incorporates an exact symbolic identity certified in `SymPy`.
- **`[NUMERICAL]`** — verified numerically in 40-digit `mpmath` (`verify_rq_collapse_5d.py`; error bounds stated explicitly).
- **`[NULL]`** — expected collapse or smoothing fails rigorously (exact obstruction proved).
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Theorem Index

| Part / Thm. | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **Thm. I.1** | **Exact Bijection $(n, q) \leftrightarrow r = n + q$, Fixed-Phase Embedding Lemma & Exact Lossy Boundary** | `[PROVED]` + `[NUMERICAL]` | Every strip-based construction (Strips $-\infty \to \cdots \to 0 \to 1 \to 2 \to 3 \to 4 \to \cdots$) AND every fixed-$q_0$ discrete-rung tower (including the elliptic $r \to +\infty$ boundedness tower of [`directional_infinities_6d.md`](file:///D:/Math/operator_theory/theorems/directional_infinities_6d.md) Thm. II.3, embedded injectively as $r_n = n + q_0$) collapses **losslessly** into 5D $\mathcal{M}_5 = (s, u, r, a, b)$. The **sole** construction genuinely requiring 6D $(q, \nu)$ decoupled is varying a *second independent continuous rank* $\nu \in \mathbb{R}$ alongside the generator weight $q \in [0, 1]$ (transported continuous Bennett/Abel flow $H_{s,q,\nu;\tau}^{\mathrm{int}}$). |
| **Thm. II.1** | **Global Multi-Rung $C^0$ Gluing ($r \in [-1, 4]$) & Large-$s$ Rational Strip-3 Fold-to-Infinity Transition** | `[PROVED]` + `[NUMERICAL]` ($10^{-27}$) | In canonical gauge $\Phi_{s,q}^{\mathrm{can}}(1) = 1 - q$, the collapsed 5D rational ladder glues $C^0$-continuously across ALL rungs $r \in \{-1, 0, 1, 2, 3, 4\}$ for every $s \in \mathbb{R}$. On Strip $3 \to 4$, Koenigs Regime (A) $(e_{s,q}, a_{\mathrm{sup}}(s, q))$ is always nonempty around $a = 1$, and undergoes a **new large-$s$ transition** at $\kappa_{s,q}^{\mathrm{can}} = 0$ ($s_{\mathrm{crit}}(\frac{1}{2}) = 2.266646\ldots$) where the finite Shell–Thron saddle-node fold escapes to $+\infty$! |
| **Thm. II.2** | **Exact One-Sided Tangents at $r = 1$ ($L_s^{(1)}, R_s^{(1)}$) and $r = 3$ ($L_s^{(3)}, R_s^{(3)}$) Across All $s \in \mathbb{R}$** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` ($10^{-19}$–$10^{-24}$) | Closed-form formulas for all four one-sided derivatives across all $s \in \mathbb{R}$: $L_s^{(1)}(a,b) = \frac{h^*}{s^2}[((\sqrt{2})^{sa}-1)((\sqrt{2})^{sb}-1)-s^2]$, $R_s^{(1)}(a,b) = \frac{a^{1-s}+b^{1-s}-(a+b)^{1-s}+s(s-2)}{s(1-s)}$, $L_s^{(3)}(a,b) = \frac{a^b}{s^2}[a^{bs}-ba^s+(b-1)(1-s^2)]$, and exact closed-form geometric-series sum $R_s^{(3)}(a,n)$ (with $L_1^{(3)}(2,3) = 16$, $R_1^{(3)}(2,3) = \ln 2$, $R_1^{(3)}(2,4) = 6\ln 2$; plus a tiny non-monotonicity window $a \in (\frac{1+\sqrt{7}}{2}, e^{W(\ln 3)})$ for $q \mapsto T_{1,q}(a,3)$). |
| **Thm. II.3** | **Global Corner Classification ($r = 1, 2, 3$), New $r = 3$ Left-Identity Obstruction & Uniqueness of $(2, 2)$** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` | Proves the exact **$r = 3$ Left-Identity Obstruction**: $L_s^{(3)}(1, n) \equiv -(n - 1) \neq 0 \equiv R_s^{(3)}(1, n)$ for **all** $s \in \mathbb{R}$ and $n \ge 2$ — mirroring the $r = 2$ Right-Identity Obstruction and ruling out both regular-clock $C^1$ gluing and uniform $\mathbb{C}_s \times \mathbb{C}_r$ analytic continuation from Strip 2 to Strip 3! Proves $\mathcal{L}_0 \cap \mathcal{L}_1 = \mathcal{L}_1 \cap \mathcal{L}_2 = \mathcal{L}_2 \cap \mathcal{L}_3|_{b \in \mathbb{Z}_{\ge 2}} = \{(2, 2)\}$, while pointwise $C^1$-closing slices at $(2, 3)$ cluster near $s \approx \frac{1}{2}$ ($s_\star^{(1)} \approx 0.5628$, $s_\star^{(2)} \approx 0.4886$, $s_\star^{(3)} \approx 0.5079$). |
| **Thm. III.1** | **Complete Elliptic 5D Ladder ($r \in [0, 4]$) & Exact Whitney Cusp Survival-vs.-Gluing Conservation Law** | `[PROVED]` + `[NULL]` + `[NUMERICAL]` ($10^{-26}$–$10^{-40}$) | The $\Xi$-glued elliptic 5D ladder glues $C^0$-continuously across $r = 0, 1, 2, 3, 4$ for all $s \in \mathbb{R}$, **BUT** exact conjugacy $X_\tau \circ f^{\Xi} \circ X_\tau^{-1} = f^{\mathrm{rat}}$ **erases the elliptic inflection point and kills the Whitney cusp on $\Xi$-glued Strip $3 \to 4$ (`[NULL]`)**. Conversely, the **native** collapsed 5D Strip $3 \to 4$ ($r = 3 + q$) retains the full Whitney cusp $C_{\mathrm{cusp}}(s, r; \tau) = \omega_1 F_{s, r-3}(e_1)$ and bistable hysteresis window intact inside 5D, at the cost of the non-split $r = 2$ jump ($A_\zeta \neq \times$). |
| **Thm. III.2** | **Cleanups 1–3: Ambient 5D Contact Manifold $\mathcal{M}_5(\tau)$, Multi-Rung Rank Integrals / Unit-Square Volume Curve $V(1, r)$ & Periodic Homothety-Sawtooth Flow** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` ($10^{-32}$–$10^{-41}$) | (1) Collapsed $\mathcal{M}_5(\tau)$ IS directly the piecewise 5D contact manifold, with integer rungs $\{r \in \mathbb{Z}\}$ as exact **horizontal Martinet degeneracy walls** ($\mathcal{A}_s \equiv 0 \implies \mathcal{J} = 0$). (2) Exact $\int_0^3 H_1(r; 2, 3)\,dr = 16.31055102100662927173086\ldots$ and all six closed-form slopes of $V(1, r)$ on $[0, 1]^2$, revealing a sharp V-valley global minimum $V(1, 2) = \frac{1}{4}$ ($-\frac{2}{9} \to +\frac{3}{2}$) with a non-analytic hyperbolic-corner correction $-c\,q^2(\ln(1/q))^3$ at $r = 2^+$. (3) Off $s = 0$, $\widetilde{\omega}_1(r) = (\frac{1-\{r\}}{\{r\}})^{1/(2s)}\omega_1$ maps every strip bijectively onto $(0, \infty)$ as a periodic homothety-sawtooth wave. |
| **Thm. III.3** | **Cleanup 4: Smooth $C^\infty$-Clock Reparametrization ($C^{k-1}$ Zero-Jet Gluing vs. $C^k$ & $C^\omega$ Obstruction)** | `[PROVED]` + `[NULL]` + `[NUMERICAL]` ($10^{-13}$) | Replacing $\{r\}$ by a smooth clock $\sigma(\{r\})$ vanishing to order $k \ge 2$ at $0, 1$ makes $\widetilde{H}_s$ **$C^{k-1}$-smooth with zero $(k-1)$-jet** at every integer rung $m \in \{1, 2, 3\}$, while the $k$-th derivative jumps as $(-1)^{k+1} k! c_1 L_s^{(m)}$ vs. $k! c_0 R_s^{(m)}$ (reversing sign for even $k$, e.g. $-\frac{\pi^2}{2}L$ vs. $+\frac{\pi^2}{2}R$ for $\sin^2(\frac{\pi}{2}t)$). A flat $C^\infty$ bump achieves $C^\infty$ with infinitely flat plateaus, while $C^\omega$ (real-analyticity) remains unconditionally impossible (`[NULL]`). |
| **§III.4** | **Cleanup 5: Minimal-Dimension Architectural Atlas (6D $\to$ 5D)** | Synthesis | Complete dimension reduction table across every object in the operator-theory program, isolating the exact 6D residual. |

---

## Part I — Exact Bijection $(n, q) \leftrightarrow r = n + q$ and the Collapsed 5D Architecture $\mathcal{M}_5 = (s, u, r, a, b)$

### I.1 Lossless vs. Lossy Audit of the $(r, q) \to r$ Collapse

In [`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md) Definition I.1, the 6-dimensional master fiber over a smooth real elliptic curve $E_\tau = \mathbb{C}/\Lambda$ ($\omega_1 > 0$, $I = (0, 2\omega_1)$, $e_1 = \wp(\omega_1;\tau) > 0$) is
$$\mathcal{M}_6(\tau) := \bigl\{(s, u, q, r, a, b) \in \mathbb{R}_s \times I_u \times [0, 1]_q \times \mathbb{R}_r \times I_a \times \mathcal{B}_r\bigr\},$$
carrying the 5-dimensional incidence hypersurface $\mathcal{H}(\tau) = \{u = H_{s,q;\tau}(r; a, b)\}$ and the **Goodstein-strip diagonal submanifold**
$$\mathcal{D} := \bigl\{(s, u, q, r, a, b) \in \mathcal{M}_6(\tau) : q = \{r\} := r - \lfloor r \rfloor \in [0, 1)\bigr\} \subset \mathcal{M}_6(\tau). \tag{I.1}$$
Formally, on the disjoint union of closed strips $\widetilde{\mathcal{D}} := \bigsqcup_{n \in \mathbb{Z}} \bigl(\mathbb{R}_s \times I_u \times [0, 1]_q \times \{n\} \times I_a \times \mathcal{B}_n\bigr) / \sim$ modulo the strip-endpoint gluing $(s, u, 1, n, a, b) \sim (s, u, 0, n+1, a, b)$, collapsing $(n, q)$ into the single real rank coordinate $r := n + q$ defines the **5-dimensional collapsed master space**
$$\mathcal{M}_5(\tau) := \bigl\{(s, u, r, a, b) \in \mathbb{R}_s \times I_u \times \mathbb{R}_r \times I_a \times \mathcal{B}_{\lfloor r \rfloor}\bigr\}, \tag{I.2}$$
lifting over $\mathcal{M}_{1,1}$ to the **6-dimensional modular master bundle** $\mathcal{M}_6^{\mathrm{mod}} \to \mathcal{M}_{1,1}$.

**Theorem I.1 (Exact $(r, q) \to r$ bijection, Fixed-Phase Embedding Lemma, and Exact Lossy Boundary; `[PROVED]`, `[NUMERICAL]` in Checks `I.1–I.3`).**

1. **Exact Strip Bijection & 4D Operational Hypersurface (`[PROVED]`):**
   The projection $\pi_{rq} : \mathcal{D} \to \mathcal{M}_5(\tau)$, $(s, u, q, r, a, b) \mapsto (s, u, r, a, b)$, is a bijection with explicit inverse
   $$\iota_{rq} : \mathcal{M}_5(\tau) \xrightarrow{\;\sim\;} \mathcal{D}, \qquad \iota_{rq}(s, u, r, a, b) := \bigl(s, u, \{r\}, r, a, b\bigr), \tag{I.3}$$
   which is a $C^\omega$-diffeomorphism on every open strip $\mathcal{M}_5^{(n)}(\tau) := \{r \in (n, n+1)\}$ ($n \in \mathbb{Z}$) and a homeomorphism on $\widetilde{\mathcal{D}} \xrightarrow{\sim} \mathcal{M}_5(\tau)$. Under $\pi_{rq}$, the strip-wise operational graph $\mathcal{H} \cap \mathcal{D}$ projects identically onto the **4-dimensional incidence hypersurface**
   $$\mathcal{H}_4(\tau) := \bigl\{(s, u, r, a, b) \in \mathcal{M}_5(\tau) : u = H_{s;\,\tau}(r; a, b)\bigr\} \subset \mathcal{M}_5(\tau), \tag{I.4}$$
   the graph of a **4-input function $(s, r, a, b) \mapsto u$**. In particular, EVERY strip-based construction in the framework (Strips $\cdots \to -1 \to 0 \to 1 \to 2 \to 3 \to 4 \to 5 \to \cdots$, including continuous-height Strip $3 \to 4$ tetration $T_{s, r-3;\tau}(a, b)$ whose height $b = y$ is already the fifth coordinate of $\mathcal{M}_5$) lives **losslessly** inside $\mathcal{M}_5(\tau)$.

2. **Fixed-Phase Embedding Lemma (`[PROVED]`):**
   Let $q_0 \in [0, 1)$ be ANY fixed generator weight, and let $\mathcal{F}_{q_0} := \{(n, q_0) : n \in \mathbb{Z}\}$ be ANY decoupled fixed-$q_0$ discrete-rung tower — in particular:
   - the elliptic $r \to +\infty$ boundedness tower $L_n(y)$ at fixed $(s, q_0)$ of [`directional_infinities_6d.md`](file:///D:/Math/operator_theory/theorems/directional_infinities_6d.md) Theorem II.3;
   - the fixed-$q_0$ elliptic tetration / higher-Goodstein ladder $T_{s, q_0;\tau}^{\mathrm{ell}}(a, y)$ of [`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md) Part II;
   - the discrete negative-rung ladder $H_{s, q_0;\tau}(-n; a, b)$ ($n \ge 0$) of [`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md) Theorem III.1.

   Then the canonical coset map
   $$\epsilon_{q_0} : \mathbb{Z} \hookrightarrow \mathbb{R}_r, \qquad n \longmapsto r_n := n + q_0 \tag{I.5}$$
   embeds $\mathcal{F}_{q_0}$ **injectively and canonically** into the 1-dimensional real rank axis $\mathbb{R}_r$ as the unit-spaced arithmetic progression $\mathbb{Z} + q_0$, recovering both the discrete rung $n = \lfloor r_n \rfloor$ and the fixed generator phase $q_0 = \{r_n\}$ uniquely. Moreover, the disjoint union over all phases partitions $\mathbb{R}_r$ bijectively with zero overlap:
   $$\mathbb{R}_r = \bigsqcup_{q_0 \in [0, 1)} (\mathbb{Z} + q_0). \tag{I.6}$$
   Thus the elliptic $r \to +\infty$ bounded squeeze $L_n(2) \uparrow c_\infty(a) \le p^{(\infty)}(a) < 2\omega_1$ lives directly inside 5D $\mathcal{M}_5(\tau)$ along the discrete ray $r_n = n + q_0 \to +\infty$!

3. **Exact Lossy Boundary — The Unique Genuinely 6D Construction (`[PROVED]` + `[NULL]` for 5D collapse):**
   Collapsing $(q, r) \to r$ loses a genuine degree of freedom **if and only if** a construction varies a *second continuous rank parameter* $\nu \in \mathbb{R}$ **independently** of the continuous generator weight $q \in [0, 1]$. Within the entire operator-theory framework, this occurs **exclusively** for:
   - the **$\Phi_{s,q;\tau}$-transported continuous Bennett / Abel negative-rank flow** (Geometry (B) of [`suqr_geometry.md`](file:///D:/Math/operator_theory/theorems/suqr_geometry.md) Thm. I.2(2) and eq. (I.1) of [`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md)):
     $$H_{s, q, \nu;\,\tau}^{\mathrm{int}}(a, b) := \Phi_{s,q;\,\tau}^{-1}\!\Bigl(E_c^{\circ(\nu - 1)}\bigl(E_c^{\circ(1-\nu)}(\Phi_{s,q;\,\tau}(a)) + E_c^{\circ(1-\nu)}(\Phi_{s,q;\,\tau}(b))\bigr)\Bigr) \qquad \bigl((q, \nu) \in [0, 1] \times \mathbb{R}\bigr), \tag{I.7}$$
     and any hypothetical continuous-$\nu$ interpolation of higher Goodstein rungs $L_\nu$ held at independent generator weight $q$.
   - **Sharp non-commutativity separation (`[NULL]` for identifying $\nu = 0$ with Strip $0 \to 1$):** Even at the integer slice $\nu = 0$ of (I.7) (rational $s = 1$, $c = \sqrt{2}$), the transported Bennett operation $H_{1,q,0}^{\mathrm{int}}(a, b) = \Phi_q^{-1}(\mathrm{lse}_{h^*}(\Phi_q(a), \Phi_q(b)))$ **strictly disagrees** with collapsed Strip $0 \to 1$, $H_1(q; a, b) = E^{-1}(A_{1,q}(E(a), E(b)))$, for all $q \in (0, 1)$ because $\Phi_q$ and $E(x) = (\sqrt{2})^x$ do not commute (at $q = \frac{1}{2}, (a, b) = (2, 3)$: $H_1(\frac{1}{2}; 2, 3) = 4.620626665\ldots \neq 5.698379873\ldots = H_{1,1/2,0}^{\mathrm{int}}(2, 3)$, gap $1.07775$, Check `I.3`).

*Proof.*
(1) For every $r \in \mathbb{R}$, the Euclidean decomposition $r = \lfloor r \rfloor + \{r\}$ with $\lfloor r \rfloor \in \mathbb{Z}$ and $\{r\} \in [0, 1)$ is unique, so $\pi_{rq} \circ \iota_{rq} = \mathrm{id}_{\mathcal{M}_5}$ and $\iota_{rq} \circ \pi_{rq} = \mathrm{id}_{\mathcal{D}}$. On each open interval $(n, n+1)$, $\{r\} = r - n$ is affine and smooth; at $r = n + 1$, the endpoint identification $(n, 1) \sim (n+1, 0)$ yields the standard topology of $\mathbb{R}_r$.
(2) For fixed $q_0 \in [0, 1)$, $\lfloor n + q_0 \rfloor = n$ and $\{n + q_0\} = q_0$ for every $n \in \mathbb{Z}$, giving injectivity of $\epsilon_{q_0}$ and disjointness of $\mathbb{Z} + q_0$ across distinct $q_0 \in [0, 1)$; every $r \in \mathbb{R}$ belongs to $\mathbb{Z} + \{r\}$, proving (I.6).
(3) In (I.7), both $q \in (0, 1)$ and $\nu \in \mathbb{R}$ vary independently with linearly independent partials $\partial_q H^{\mathrm{int}}, \partial_\nu H^{\mathrm{int}}$, spanning a genuine 2D rank-weight base $[0, 1]_q \times \mathbb{R}_\nu$ (total ambient dimension $6$). Finally, $H_{1,q,0}^{\mathrm{int}} = H_1(q; \cdot, \cdot)$ holds iff the two generators $E \circ \Phi_q$ and $\Phi_q \circ E$ are affinely proportional, i.e., $(\sqrt{2})^{(1-q)x + q\ln x} = \kappa_1 ((1-q)(\sqrt{2})^x + q\frac{\ln 2}{2}x) + \kappa_0$, which is false for every $q \in (0, 1)$ (comparing $x \to +\infty$ growth rates $2^{(1-q)x/2} x^{q/h^*}$ vs. $2^{x/2}$). $\blacksquare$

*(Numerical check `I.2`: on $\tau = i, \omega_1 = 2, s = 1, q_0 = 0.5, a = 2.5$, the fixed-phase embedding $r_n = n + 0.5$ reproduces $L_0(2) = 2.9330697 < L_1(2) = 3.1082716 < p^{(0)} = 3.3335937 < 2\omega_1 = 4$ inside 5D $\mathcal{M}_5(i)$.)*

---

## Part II — Global Multi-Rung Continuity & All Integer-Rung Corners ($r = 0, 1, 2, 3$) Across $s \in \mathbb{R}$

### II.1 Rational Collapsed 5D Ladder on $r \in [-1, 4]$ & Large-$s$ Strip-3 Transition

On the rational $(s, u, r, a, b)$ collapsed 5D space, fix the canonical $+ \to \times$ gauge of [`sur_geometry_continuation.md`](file:///D:/Math/operator_theory/theorems/sur_geometry_continuation.md) §1.1:
$$\Phi'_{s,q}(t) := \begin{cases} \bigl((1 - q) + q t^{-s}\bigr)^{1/s}, & s \neq 0, \\ t^{-q}, & s = 0, \end{cases} \qquad \Phi_{s,q}^{\mathrm{can}}(x) := (1 - q) + \int_1^x \Phi'_{s,q}(t)\,dt, \tag{II.1}$$
satisfying $\Phi_{s,0}^{\mathrm{can}}(x) = x$, $\Phi_{s,1}^{\mathrm{can}}(x) = \ln x$, and $\Phi_{1,q}^{\mathrm{can}}(x) = (1-q)x + q\ln x$ (Construction A). Set $h^* := \frac{2}{\ln 2}$, $E(x) := e^{x/h^*} = (\sqrt{2})^x$, and $E^{-1}(y) = h^*\ln y = \log_{\sqrt{2}} y$ (fixing $2$ and $4$ identically, [`strip01.tex`](file:///D:/Math/operator_theory/paper/sections/strip01.tex) eq. (130)).

Define the **collapsed 5D rational hyperoperation ladder** $H_s(r; a, b)$ across all five strips $r \in [-1, 4]$ by:
$$H_s(r; a, b) := \begin{cases}
E^{\circ(-2)}\!\Bigl(A_{s,\, r+1}^{\mathrm{can}}\bigl(E^{\circ 2}(a),\, E^{\circ 2}(b)\bigr)\Bigr), & r \in [-1, 0] \quad (\text{Strip } -1 \to 0), \\[6pt]
E^{-1}\!\Bigl(A_{s,\, r}^{\mathrm{can}}\bigl(E(a),\, E(b)\bigr)\Bigr), & r \in [0, 1] \quad (\text{Strip } 0 \to 1), \\[6pt]
A_{s,\, r-1}^{\mathrm{can}}(a, b) = (\Phi_{s, r-1}^{\mathrm{can}})^{-1}\!\Bigl(\Phi_{s, r-1}^{\mathrm{can}}(a) + \Phi_{s, r-1}^{\mathrm{can}}(b)\Bigr), & r \in [1, 2] \quad (\text{Strip } 1 \to 2), \\[6pt]
M_{s,\, r-2}^{\mathrm{can}}(a, b) = (\Phi_{s, r-2}^{\mathrm{can}})^{-1}\!\Bigl(b\,\Phi_{s, r-2}^{\mathrm{can}}(a)\Bigr), & r \in [2, 3] \quad (\text{Strip } 2 \to 3), \\[6pt]
T_{s,\, r-3}(a, b), & r \in [3, 4] \quad (\text{Strip } 3 \to 4),
\end{cases} \tag{II.2}$$
where on Strip $3 \to 4$ ($q = r - 3 \in [0, 1]$), $f_{s,q;a}(y) := M_{s,q}^{\mathrm{can}}(a, y)$ generates:
- for integer heights $b = n \in \mathbb{Z}_{\ge 0}$: $T_{s,q}(a, n) := f_{s,q;a}^{\circ n}(1)$ ($T_{s,q}(a, 0) = 1$, $T_{s,q}(a, 1) = a$);
- for real heights $b \in (h_{\min}, \infty)$ on the attracting Koenigs Regime (A): $T_{s,q}(a, b) := \psi_{s,q;a}^{-1}(\lambda(s,q;a)^b\,\psi_{s,q;a}(1))$.

**Theorem II.1 (Global $C^0$ multi-rung gluing across $r \in [-1, 4]$ & exact Strip-3 Koenigs domain / large-$s$ fold-to-infinity transition; `[PROVED]`, `[NUMERICAL]` to $10^{-27}$).**

1. **Global Domain & Exact $C^0$ Gluing Across All $s \in \mathbb{R}$ (`[PROVED]`):**
   - For every $s \in \mathbb{R}$, $q \in (0, 1)$, $\Phi_{s,q}^{\mathrm{can}} : (0, \infty) \xrightarrow{\sim} (m_{s,q}, +\infty)$ is a strictly increasing, strictly concave real-analytic bijection, with $m_{s,q} = -\infty$ for $s > 0$ and $m_{s,q} = \Phi_{s,q}^{\mathrm{can}}(0^+) \in (-\infty, 0)$ for $s \le 0$ ($m_{s,0} = 0$, $m_{s,1^-} = -\infty$).
   - Consequently, for **every** $s \in \mathbb{R}$:
     - Strip $-1 \to 0$ is globally well-defined on **all of $\mathbb{R}^2$** (since $E^{\circ 2}(x) > 1$ for all $x \in \mathbb{R}$);
     - Strip $0 \to 1$ is globally well-defined on $\mathbb{R}^2$ ($s > 0$) and on $[0, \infty)^2$ ($s \le 0$);
     - Strips $1 \to 2$, $2 \to 3$, and integer-height Strip $3 \to 4$ ($b = n \in \mathbb{Z}_{\ge 0}$) are globally well-defined on $\mathbb{R}_{>0}^2$ ($s > 0$) and on $[1, \infty)^2$ ($s \le 0$).
   - **Exact $C^0$ gluing** holds at every integer rung $r \in \{0, 1, 2, 3\}$ for all $s \in \mathbb{R}$ (on the common domain, with integer $b = n \in \mathbb{Z}_{\ge 0}$ at $r = 3$, and real $b$ on $a \in (0, 1)$ where Regime (A) persists as $q \to 0^+$):
     $$H_s(-1) = a[-1]_{\sqrt{2}}b,\quad H_s(0^\pm) = \mathrm{lse}_{h^*}(a,b),\quad H_s(1^\pm) = a+b,\quad H_s(2^\pm) = ab,\quad H_s(3^\pm) = a^b,\quad H_s(4) = {}^{b}a. \tag{II.3}$$

2. **Exact Strip-3 Koenigs Regime (A) Across All $s \in \mathbb{R}$ & New Large-$s$ Fold-to-Infinity Transition (`[PROVED]` + `[NUMERICAL]`):**
   For every $s \in \mathbb{R}$ and $q \in (0, 1)$, $\Phi''_{s,q}(x) = -q\,x^{-s-1}((1-q)+q x^{-s})^{\frac{1}{s}-1} < 0$ everywhere on $(0, \infty)$, so the fold defect $g_{s,q}(x) := \Phi_{s,q}^{\mathrm{can}}(x) - x\,\Phi'_{s,q}(x)$ is **strictly increasing** on $(0, \infty)$ with $g_{s,q}(0^+) < 0$, $g_{s,q}(1) = -q < 0$, and asymptotic limit
   $$g_{s,q}(+\infty) = \begin{cases} +\infty, & s \le 1, \\[4pt] \kappa_{s,q}^{\mathrm{can}} := (1 - q) - (1 - q)^{1/s} + \displaystyle\int_1^\infty \Bigl(\bigl((1 - q) + q t^{-s}\bigr)^{1/s} - (1 - q)^{1/s}\Bigr)\,dt \in \mathbb{R}, & s > 1. \end{cases} \tag{II.4}$$
   Consequently:
   - **Regime (I) — Finite Shell–Thron Saddle-Node Fold ($s \le 1$, OR $s > 1$ with $\kappa_{s,q}^{\mathrm{can}} > 0$):** $g_{s,q}(x) = 0$ has a unique root $L_+(s, q) \in (1, \infty)$, yielding the deformed Shell–Thron fold base $a_+(s, q) := (\Phi_{s,q}^{\mathrm{can}})^{-1}(\Phi'_{s,q}(L_+)) > 1$. For every $a \in (e_{s,q}, a_+(s, q))$, $f_{s,q;a}$ has a unique attracting fixed point $L(s,q;a) \in (0, L_+)$ with $0 < \lambda < 1$, giving real-analytic Koenigs tetration $T_{s,q}(a, b)$ (and Kneser divergence for $a > a_+(s, q)$).
   - **Regime (II) — Tangent-at-Infinity Transition ($s > 1$ with $\kappa_{s,q}^{\mathrm{can}} \le 0$):** Because $\lim_{s\to+\infty}\kappa_{s,q}^{\mathrm{can}} = -q < 0$, for every $q \in (0, 1)$ there exists a sharp critical exponent $s_{\mathrm{crit}}(q) > 1$ beyond which $\kappa_{s,q}^{\mathrm{can}} \le 0$ and $g_{s,q}(x) < 0$ **everywhere on $(0, \infty)$**. On this large-$s$ regime, $Q_{s,q}(x) := \Phi_{s,q}^{\mathrm{can}}(x)/x$ increases strictly without peaking to its supremum $(1-q)^{1/s}$: every $a \in (e_{s,q}, a_\infty(s, q))$ (where $\Phi_{s,q}^{\mathrm{can}}(a_\infty) = (1-q)^{1/s} > 1-q$) has a **unique globally attracting fixed point** $L(s,q;a) \in (0, \infty)$, which **escapes to $+\infty$** as $a \uparrow a_\infty(s, q)$ instead of colliding at a finite saddle-node fold!
   - In **both** regimes, the open Koenigs Regime (A) $(e_{s,q}, a_{\mathrm{sup}}(s, q))$ ALWAYS contains $a = 1$ (with exact multiplier $\lambda(s, q; 1) = 1 - q \in (0, 1)$), and as $q \to 0^+$ it collapses onto $(0, 1)$ (since $e_{s,q} \to 0^+$ and $a_{\mathrm{sup}}(s, q) \to 1^+$).

*Proof.*
(1) Positivity of $\Phi'_{s,q}(t) > 0$ and $\Phi''_{s,q}(t) = -q t^{-s-1}((1-q)+q t^{-s})^{1/s-1} < 0$ on $(0, \infty)$ holds for all $s \in \mathbb{R}, q \in (0, 1)$. For $s > 0$, $\Phi'_{s,q}(t) \sim q^{1/s} t^{-1}$ as $t \to 0^+$ gives $m_{s,q} = -\infty$; for $s \le 0$, $\Phi'_{s,q}(t)$ is integrable at $0^+$, giving $m_{s,q} \in (-\infty, 0)$ (negative since $\Phi_{s,q}^{\mathrm{can}}(1) = 1-q > 0$ and $1-q - \int_0^1 \Phi'_{s,q}(t)\,dt < 0$ by strict concavity: $\Phi'_{s,q}(t) > \Phi'_{s,q}(1) = 1$ on $(0, 1)$). Hence for $a, b \ge 1$, $\Phi(a), \Phi(b) \ge 1-q \ge 0 > m_{s,q}$, keeping $A_{s,q}^{\mathrm{can}}, M_{s,q}^{\mathrm{can}}, T_{s,q}(\cdot, n)$ globally defined. Since $\Phi_{s,0}^{\mathrm{can}} = \mathrm{id}$ and $\Phi_{s,1}^{\mathrm{can}} = \ln$ for every $s \in \mathbb{R}$, evaluating (II.2) at $q = 0, 1$ proves (II.3).
(2) $g'_{s,q}(x) = -x\Phi''_{s,q}(x) > 0$ everywhere on $(0, \infty)$. At $x = 1$, $g_{s,q}(1) = (1-q) - 1 = -q < 0$. As $x \to +\infty$, for $s \le 1$, $\Phi_{s,q}^{\mathrm{can}}(x) - x\Phi'_{s,q}(x) \to +\infty$ directly from the asymptotic expansions of [`directional_infinities_6d.md`](file:///D:/Math/operator_theory/theorems/directional_infinities_6d.md) Theorem I.3; for $s > 1$, $\Phi_{s,q}^{\mathrm{can}}(x) = (1-q)^{1/s}x + \kappa_{s,q}^{\mathrm{can}} + O(x^{1-s})$ and $x\Phi'_{s,q}(x) = (1-q)^{1/s}x + O(x^{1-s})$, proving (II.4). By [`directional_infinities_6d.md`](file:///D:/Math/operator_theory/theorems/directional_infinities_6d.md) Theorem II.1, as $s \to +\infty$, $\Phi'_{s,q}(t) \to \max(1, 1/t) = 1$ on $[1, \infty)$, so $\kappa_{s,q}^{\mathrm{can}} \to (1-q) - 1 = -q < 0$, while $\lim_{s\to 1^+} \kappa_{s,q}^{\mathrm{can}} = +\infty$, guaranteeing a root $s_{\mathrm{crit}}(q) > 1$. Since $Q'_{s,q}(x) = -g_{s,q}(x)/x^2$ and $\lambda = 1 + g_{s,q}(L)/(L\Phi'_{s,q}(L))$, Regimes (I) and (II) follow immediately. At $a = 1$, $f_{s,q;1}(1) = 1$ and $\lambda = \Phi_{s,q}^{\mathrm{can}}(1)/\Phi'_{s,q}(1) = 1 - q$. $\blacksquare$

*(Numerical checks `II.5` & `II.13`: $C^0$ gluing jump across $r \in \{0, 1, 2, 3\}$ at $\varepsilon = 10^{-28}$ for $s \in \{1, 0, -1\}$ is $\le 1.67 \times 10^{-27}$; at $q = \frac{1}{2}$, $\kappa_{2, 1/2}^{\mathrm{can}} = \frac{1}{\sqrt{2}}\operatorname{arsinh}(1) - \frac{1}{2} = +0.12322524014\ldots > 0$ (err $< 10^{-34}$), $\kappa_{4, 1/2}^{\mathrm{can}} = -0.279247427528\ldots < 0$, crossing zero at $s_{\mathrm{crit}}(\frac{1}{2}) = 2.266646274110691\ldots$!)*

---

### II.2 Exact One-Sided Rank Tangents at $r = 1$ and $r = 3$ Across All $s \in \mathbb{R}$ (Flagship)

In [`sur_geometry_continuation.md`](file:///D:/Math/operator_theory/theorems/sur_geometry_continuation.md) Theorem III.1, we derived the exact one-sided rank tangents $L_s^{(2)}, R_s^{(2)}$ at $r = 2$. We now complete the entire rational corner calculus by deriving the **exact closed-form one-sided tangents at $r = 1$ and $r = 3$ across ALL $s \in \mathbb{R}$**!

**Theorem II.2 (Exact one-sided rank tangents at $r = 1$ and $r = 3$ across all $s \in \mathbb{R}$; `[PROVED]` + `[PROVED (computer-assisted)]`, `[NUMERICAL]` to $10^{-19}$–$10^{-24}$).**
*For the rational collapsed 5D ladder $H_s(r; a, b)$ in (II.2) (canonical gauge $\Phi_{s,q}^{\mathrm{can}}(1) = 1 - q$, $h^* = \frac{2}{\ln 2}$, $E(x) = (\sqrt{2})^x$), define the one-sided rank derivatives $L_s^{(m)}(a, b) := \partial_r H_s(r; a, b)\big|_{r=m^-}$ and $R_s^{(m)}(a, b) := \partial_r H_s(r; a, b)\big|_{r=m^+}$.*

1. **Exact $r = 1$ Tangents (Strip $0 \to 1$ meeting Strip $1 \to 2$, $\forall a, b > 0$):**
   $$L_s^{(1)}(a, b) = \begin{cases}
   \dfrac{h^*}{s^2}\Bigl[\bigl((\sqrt{2})^{sa} - 1\bigr)\bigl((\sqrt{2})^{sb} - 1\bigr) - s^2\Bigr], & s \neq 0, \\[8pt]
   h^*\left(\dfrac{ab}{(h^*)^2} - 1\right) = \dfrac{\ln 2}{2}\,ab - \dfrac{2}{\ln 2}, & s = 0,
   \end{cases} \tag{II.5}$$
   $$R_s^{(1)}(a, b) = \begin{cases}
   \dfrac{a^{1-s} + b^{1-s} - (a + b)^{1-s} + s(s - 2)}{s(1 - s)}, & s \neq 0, 1, \\[8pt]
   \ln\!\left(\dfrac{ab}{a + b}\right), & s = 1, \\[8pt]
   (a + b)\ln(a + b) - a\ln a - b\ln b - 2, & s = 0.
   \end{cases} \tag{II.6}$$
   *Specializations:*
   - **$s = 1$ (Construction A):** $L_1^{(1)}(a, b) = h^*\bigl[(\sqrt{2})^{a+b} - (\sqrt{2})^a - (\sqrt{2})^b\bigr]$ (dividing by $h^*$ in the rescaled base-$\sqrt{2}$ gauge $G_q^{(0)}(x) = (1-q)(\sqrt{2})^x + qx$ of [`strip01.tex`](file:///D:/Math/operator_theory/paper/sections/strip01.tex) Rem. `rem:junction-r1`), and $R_1^{(1)}(a, b) = \ln\frac{ab}{a+b}$.
   - **$s = -1$:** $L_{-1}^{(1)}(a, b) = h^*\bigl[(\sqrt{2})^{-(a+b)} - (\sqrt{2})^{-a} - (\sqrt{2})^{-b}\bigr]$ and $R_{-1}^{(1)}(a, b) = ab - \frac{3}{2}$.

2. **Exact $r = 3$ Tangents (Strip $2 \to 3$ meeting Strip $3 \to 4$, $\forall a > 0$, $b > 0$ for $L_s^{(3)}$ and $b = n \in \mathbb{Z}_{\ge 0}$ for $R_s^{(3)}$):**
   $$L_s^{(3)}(a, b) = \begin{cases}
   \dfrac{a^b}{s^2}\Bigl[a^{bs} - b\,a^s + (b - 1)(1 - s^2)\Bigr], & s \neq 0, \\[8pt]
   a^b(b - 1)\left(\dfrac{b}{2}(\ln a)^2 - 1\right), & s = 0,
   \end{cases} \tag{II.7}$$
   $$R_s^{(3)}(a, n) = \sum_{k=0}^{n-1} a^{n-1-k}\,R_s^{(2)}(a, a^k) = \begin{cases}
   0, & a = 1 \text{ or } n \in \{0, 1\}, \\[6pt]
   \dfrac{1}{s(1-s)}\!\left[a^{n-s}\!\left(n - \dfrac{1 - a^{-ns}}{1 - a^{-s}}\right) + s(s-2)\!\left(n\,a^{n-1} - \dfrac{a^n - 1}{a - 1}\right)\right], & s \neq 0, 1, \\[10pt]
   (\ln a)\,\dfrac{(n - 1)a^{n+1} - 2n\,a^n + n\,a^{n-1} + (n + 1)a - n}{(a - 1)^2}, & s = 1, \\[10pt]
   \dfrac{n(n - 1)}{2}\,a^n\ln a - 2n\,a^{n-1} + 2\,\dfrac{a^n - 1}{a - 1}, & s = 0.
   \end{cases} \tag{II.8}$$
   *Specializations:*
   - **$s = 1$ (Construction A):** $L_1^{(3)}(a, b) = a^b(a^b - ab)$ (vanishing identically on $\mathcal{L}_2$); $R_1^{(3)}(a, 2) = (a - 2)\ln a$; $R_1^{(3)}(a, 3) = (2a^2 - 2a - 3)\ln a$; in particular at $(2, 2)$ both vanish, while at $(2, 3)$: $L_1^{(3)}(2, 3) = 16$ vs. $R_1^{(3)}(2, 3) = \ln 2$, and at $(2, 4)$: $R_1^{(3)}(2, 4) = 6\ln 2$.
   - **$s = -1$:** $L_{-1}^{(3)}(a, b) = 1 - b\,a^{b-1}$ and $R_{-1}^{(3)}(a, n) = \frac{1}{2}\bigl[a^{n+1}(\frac{a^n - 1}{a - 1} - n) + 3(\frac{a^n - 1}{a - 1} - n a^{n-1})\bigr]$ (at $(2, 3)$: $L_{-1}^{(3)}(2, 3) = -11$ vs. $R_{-1}^{(3)}(2, 3) = \frac{49}{2} = 24.5$).
   - **Non-monotonicity discovery at $s = 1, n = 3$:** Since $R_1^{(3)}(a, 3) = (2a^2 - 2a - 3)\ln a > 0$ for $a > \frac{1+\sqrt{7}}{2} \approx 1.822876$, whereas ${}^{3}a < a^3$ for $1 < a < e^{W(\ln 3)} \approx 1.825455$, the map $q \mapsto T_{1,q}(a, 3)$ is **non-monotone in $q$** on the narrow Kneser-regime window $a \in \bigl(\frac{1+\sqrt{7}}{2},\, e^{W(\ln 3)}\bigr)$ (rising initially at $q = 0^+$ before ending lower at $q = 1$, verified at $a = 1.824$ in Check `II.12`, refining [`strip34.tex`](file:///D:/Math/operator_theory/paper/sections/strip34.tex) Thm. `thm:strip34-signlaw`(iv) outside Regime (A)).

*Proof.*
Recall the canonical endpoint perturbations $u_s(x) = \partial_q\Phi_{s,q}^{\mathrm{can}}(x)|_{q=1^-}$ and $v_s(x) = \partial_q\Phi_{s,q}^{\mathrm{can}}(x)|_{q=0^+}$ from [`sur_geometry_continuation.md`](file:///D:/Math/operator_theory/theorems/sur_geometry_continuation.md) Theorem III.1(1).
1. On Strip $0 \to 1$, $H_s(r; a, b) = E^{-1}(A_{s,r}^{\mathrm{can}}(E(a), E(b)))$. Differentiating at $r = 1^-$ using $A_{s,1}^{\mathrm{can}}(E(a), E(b)) = E(a)E(b)$ and $(E^{-1})'(y) = h^*/y$ gives $L_s^{(1)}(a, b) = \frac{h^*}{E(a)E(b)} L_s^{(2)}(E(a), E(b))$; substituting $L_s^{(2)}$ cancels $E(a)E(b)$ identically and yields (II.5). On Strip $1 \to 2$, differentiating $\Phi_{s,q}^{\mathrm{can}}(y) = \Phi_{s,q}^{\mathrm{can}}(a) + \Phi_{s,q}^{\mathrm{can}}(b)$ at $q = 0^+$ (where $\Phi'_{s,0} \equiv 1$ and $y(0) = a + b$) gives $R_s^{(1)}(a, b) = v_s(a) + v_s(b) - v_s(a + b)$, which simplifies algebraically to (II.6) (certified symbolically in `SymPy`, Check `II.1`).
2. On Strip $2 \to 3$, differentiating $\Phi_{s,q}^{\mathrm{can}}(y) = b\,\Phi_{s,q}^{\mathrm{can}}(a)$ at $q = 1^-$ (where $\Phi'_{s,1}(x) = 1/x$ and $y(1) = a^b$) gives $L_s^{(3)}(a, b) = a^b\bigl(b\,u_s(a) - u_s(a^b)\bigr)$, in which $\frac{\ln x}{s}$ cancels identically, yielding (II.7) (certified in Check `II.2`). On Strip $3 \to 4$, differentiating the Goodstein recurrence $y_{n+1}(q) = M_{s,q}^{\mathrm{can}}(a, y_n(q))$ at $q = 0^+$ (where $y_n(0) = a^n$, $\partial_y M_{s,0}^{\mathrm{can}}(a, y) \equiv a$, and $\partial_q M_{s,q}^{\mathrm{can}}(a, y)|_{q=0^+} = R_s^{(2)}(a, y)$) produces the exact linear recurrence
   $$y'_{n+1}(0^+) = a\,y'_n(0^+) + R_s^{(2)}(a, a^n), \qquad y'_0(0^+) = 0,$$
   whose unique solution is $R_s^{(3)}(a, n) = \sum_{k=0}^{n-1} a^{n-1-k} R_s^{(2)}(a, a^k)$. Substituting $R_s^{(2)}(a, a^k)$ from [`sur_geometry_continuation.md`](file:///D:/Math/operator_theory/theorems/sur_geometry_continuation.md) Theorem III.1(2) and summing the resulting geometric and arithmetic-geometric series in closed form yields (II.8) (certified symbolically for $n = 2, 3, 4$ in Check `II.4`). $\blacksquare$

*Numerical verification (`verify_rq_collapse_5d.py`, Checks `II.6–II.10`, 40 dps, 2nd-order FD at $h = 10^{-12}$, `[NUMERICAL]`):*

| Slice $s$ | $L_s^{(1)}(2, 3)$ | $R_s^{(1)}(2, 3)$ | Max $r=1$ FD Err | $L_s^{(3)}(2, 3)$ | $R_s^{(3)}(2, 3)$ | Max $r=3$ FD Err |
|---|---|---|---|---|---|---|
| $+2$ | $+12.2629078476$ | $-0.3166666667$ | $1.5 \times 10^{-20}$ | $+92.0000000000$ | $-1.6875000000$ | $5.4 \times 10^{-19}$ |
| $+1$ | $+2.3903354092$ | $+0.1823215568$ | $1.1 \times 10^{-22}$ | $+16.0000000000$ | $+0.6931471806$ ($=\ln 2$) | $2.3 \times 10^{-21}$ |
| $+1/2$ | $+0.3740370072$ | $+0.6407855698$ | $6.7 \times 10^{-24}$ | $+2.7451660041$ | $+2.9411254970$ | $4.1 \times 10^{-23}$ |
| $0$ | $-0.8059485401$ | $+1.3650583351$ | $6.6 \times 10^{-24}$ | $-4.4691276660$ | $+6.6355323334$ | $2.7 \times 10^{-23}$ |
| $-1/2$ | $-1.5149698043$ | $+2.5410137867$ | $1.8 \times 10^{-24}$ | $-8.5685424949$ | $+13.0000000000$ | $2.9 \times 10^{-23}$ |
| $-1$ | $-1.9527647642$ | $+4.5000000000$ | $6.9 \times 10^{-24}$ | $-11.0000000000$ | $+24.5000000000$ | $1.4 \times 10^{-22}$ |

---

### II.3 Global Corner Classification ($r \in \{1, 2, 3\}$), New $r = 3$ Left-Identity Obstruction & Uniqueness of $(2, 2)$

**Theorem II.3 (Global corner classification across $r = 1, 2, 3$, $r = 3$ Left-Identity Obstruction, and uniqueness of $(2, 2)$; `[PROVED]`, `[NUMERICAL]` in Checks `II.3, II.8, II.11`).**

1. **New $r = 3$ Left-Identity Obstruction (Dual to the $r = 2$ Right-Identity Obstruction; `[PROVED]` + `[NULL]`):**
   At $a = 1$, for **every** $s \in \mathbb{R}$ and **every** integer $n \ge 2$, the left and right $r = 3$ tangents obey the exact $s$-independent identity (Check `II.3`):
   $$L_s^{(3)}(1, n) \equiv -(n - 1) \neq 0, \qquad R_s^{(3)}(1, n) \equiv 0 \qquad (\forall\,s \in \mathbb{R},\; \forall\,n \in \mathbb{Z}_{\ge 2}). \tag{II.9}$$
   *Consequences:*
   - **(No regular-clock $C^1$ gluing at $r = 3$):** For EVERY fixed $s \in \mathbb{R}$ (and any $C^1$ curve $s = s(r)$ since $\partial_s H_s(3; a, n) = \partial_s(a^n) \equiv 0$), no regular clock $(\lambda, \mu)$ with $\lambda \neq 0$ can satisfy $\lambda L_s^{(3)}(a, n) = \mu R_s^{(3)}(a, n)$ for all $a > 0$: evaluating at $a = 1$ forces $\lambda(n - 1) = 0 \implies \lambda = 0$.
   - **(Uniform $\mathbb{C}_s \times \mathbb{C}_r$ No-Go across $r = 3$):** Because $T_{s, r-3}(1, n) \equiv 1$ is identically constant in $(s, r)$ while $M_{s, r-2}^{\mathrm{can}}(1, n)$ is non-constant (moving from $n$ at $r = 2$ to $1$ at $r = 3$), NO analytic continuation path in $\mathbb{C}_s \times \mathbb{C}_r$ (or any $\mathbb{C}^m \times \mathbb{C}_r$) can continue Strip 2 into Strip 3 uniformly in $a$.
   - *(Exact Duality of Operational Locks)*: At $r = 2$, the **right-identity lock** $H(r; a, 1) \equiv a$ switches on ($R^{(2)}(a, 1) \equiv 0 \neq L^{(2)}(a, 1)$); at $r = 3$, the **left-identity lock** $H(r; 1, n) \equiv 1$ switches on ($R^{(3)}(1, n) \equiv 0 \neq L^{(3)}(1, n) = -(n-1)$)!

2. **Global Uniqueness of $(2, 2)$ Across All Four Strips at $s = 1$ (`[PROVED]`):**
   For Construction A ($s = 1$), EVERY adjacent pairwise intersection of the strip degeneracy loci $\mathcal{L}_0 = \{(\sqrt{2})^{a+b} = (\sqrt{2})^a + (\sqrt{2})^b\}$, $\mathcal{L}_1 = \{a + b = ab\}$, $\mathcal{L}_2 = \{ab = a^b\}$, $\mathcal{L}_3 = \{a^b = {}^{b}a\}$ on $\mathbb{R}_{>0}^2$ (with $b \in \mathbb{Z}_{\ge 2}$ on $\mathcal{L}_3$) collapses to the **exact singleton $\{(2, 2)\}$**:
   $$\mathcal{L}_0 \cap \mathcal{L}_1 \;=\; \mathcal{L}_1 \cap \mathcal{L}_2 \;=\; \mathcal{L}_2 \cap \mathcal{L}_3\big|_{b \in \mathbb{Z}_{\ge 2}} \;=\; \{(2, 2)\}. \tag{II.10}$$
   In particular, $(2, 2)$ is the **unique** pair in $\mathbb{R}_{>0} \times \mathbb{Z}_{\ge 2}$ where $r \mapsto H_1(r; a, b)$ is globally constant ($2[r]2 \equiv 4$, hence $C^\infty$ and entire across all rungs $r = 0, 1, 2, 3$!).

3. **Pointwise $C^1$-Closing Slices $s_\star^{(m)}(a, b)$ & Complete Corner Taxonomy (`[PROVED]` + `[NUMERICAL]`):**
   Although no fixed $s$ closes any of the corners $r = 1, 2, 3$ globally on $(a, b)$, at fixed $(a, b) = (2, 3)$ the jump $L_s^{(m)}(2, 3) - R_s^{(m)}(2, 3)$ changes sign cleanly across $(-1, 1)$ at **ALL THREE** integer rungs $m \in \{1, 2, 3\}$, yielding three distinct pointwise $C^1$-closing slices tightly clustered around $s \approx \frac{1}{2}$ (Check `II.11`, residual $< 10^{-34}$):
   $$s_\star^{(1)}(2, 3) = 0.562835936605861\ldots, \qquad s_\star^{(2)}(2, 3) = 0.488613604844858\ldots, \qquad s_\star^{(3)}(2, 3) = 0.507884046030711\ldots$$

| Corner | Strip Transition | Operational Slot Change | Global $C^1$ / Analytic Obstruction | Stationary Zero-Tangent Locus ($s=1$) | $s_\star^{(m)}(2, 3)$ |
|---|---|---|---|---|---|
| **$r = 1$** | $0 \to 1$ meets $1 \to 2$ | **NONE** (transport $A_{\Psi^{(0)}} \to$ transport $A_\Phi$) | **No structural No-Go** (Bennett passes $C^\omega$ through $r=1$); piecewise-pencil chordal kink only (`RankLadder.span_pair_inter`) | $\mathcal{L}_0 \cap \mathcal{L}_1 = \{(2, 2)\}$ | $0.562836$ |
| **$r = 2$** | $1 \to 2$ meets $2 \to 3$ | **Group $\to$ Scalar Action** ($A_\Phi \to M_\Phi$; symmetry broken) | **Universal Stationarity No-Go** (Paper 2) + **Right-Identity Lock** $H(r; a, 1) \equiv a$ + **$\mathbb{C}_s \times \mathbb{C}_r$ Pointwise Disjointness** | $\mathcal{L}_1 \cap \mathcal{L}_2 = \{(2, 2)\}$ | $0.488614$ |
| **$r = 3$** | $2 \to 3$ meets $3 \to 4$ | **Algebraic Action $\to$ Dynamical Goodstein Iterate** ($M_\Phi \to T_\Phi$) | **New Left-Identity Lock** $H(r; 1, n) \equiv 1$ ($L_s^{(3)}(1, n) = -(n-1) \neq 0 = R_s^{(3)}(1, n)$) + **Uniform $\mathbb{C}_s \times \mathbb{C}_r$ No-Go** | $\mathcal{L}_2 \cap \mathcal{L}_3|_{n \ge 2} = \{(2, 2)\}$ | $0.507884$ |

*Proof.*
(1) Substituting $a = 1$ into (II.7) gives $L_s^{(3)}(1, n) = \frac{1}{s^2}[1 - n + (n-1)(1-s^2)] = -(n-1)$ (and at $s = 0$: $1(n-1)(0 - 1) = -(n-1)$). Meanwhile, $\Phi_{s,q}^{\mathrm{can}}(1) = 1 - q$ gives $M_{s,q}^{\mathrm{can}}(1, 1) = 1$ identically, so induction on $n$ yields $T_{s,q}(1, n) \equiv 1$ and $R_s^{(3)}(1, n) \equiv 0$. The clock obstruction and uniform $\mathbb{C}_s \times \mathbb{C}_r$ Identity-Theorem obstruction follow immediately.
(2) For $\mathcal{L}_0 \cap \mathcal{L}_1$: on $\mathcal{L}_1$, $t := 1/a \in (0, 1)$ and $1 - t = 1/b$, turning $\mathcal{L}_0$ into $h(t) := \phi(t) + \phi(1 - t) = 1$ where $\phi(t) := 2^{-1/(2t)} = e^{-(\ln 2)/(2t)}$. Since $\phi''(t) = \frac{\ln 2}{2 t^4}(\frac{\ln 2}{2} - 2t)\phi(t) < 0$ for all $t > \frac{\ln 2}{4} \approx 0.1733$, $\phi$ is strictly concave on $[\frac{1}{4}, \frac{3}{4}]$, giving $h(t) < 2\phi(\frac{1}{2}) = 1$ for $t \in [\frac{1}{4}, \frac{3}{4}] \setminus \{\frac{1}{2}\}$. For $t \in (0, \frac{1}{4})$ (and symmetrically $(\frac{3}{4}, 1)$), $\phi(t) < \phi(\frac{1}{4}) = \frac{1}{4}$ and $\phi(1 - t) < \phi(1) = \frac{1}{\sqrt{2}}$, so $h(t) < \frac{1}{4} + \frac{1}{\sqrt{2}} \approx 0.9571 < 1$. Thus $t = \frac{1}{2} \iff (a, b) = (2, 2)$ is unique!
For $\mathcal{L}_2 \cap \mathcal{L}_3|_{n \ge 2}$: on $\mathcal{L}_2$, $a = n^{1/(n-1)}$. At $n = 2$, $a = 2$ gives $(2, 2) \in \mathcal{L}_3$. For $n = 3, 4, 5$, direct evaluation gives ${}^{n-1}a < n$ ($(\sqrt{3})^{\sqrt{3}} \approx 2.589 < 3$; ${}^{3}(4^{1/3}) \approx 2.615 < 4$; ${}^{4}(5^{1/4}) \approx 2.313 < 5$), hence ${}^{n}a = a^{{}^{n-1}a} < a^n$. For all $n \ge 6$, $a = n^{1/(n-1)} \le 6^{1/5} \approx 1.43097 < e^{1/e} \approx 1.44467$, so by [`strip34.tex`](file:///D:/Math/operator_theory/paper/sections/strip34.tex) Theorem `thm:strip34-signlaw`(iii), ${}^{n}a < a^n$ strictly. $\blacksquare$

---

## Part III — What Actually Cleans Up on the Elliptic 5D Space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$

### III.1 Complete Elliptic 5D Ladder ($r \in [0, 4]$) & the Whitney Cusp Survival-vs.-Gluing Dichotomy

Let $E_\tau = \mathbb{C}/\Lambda$ be a real lattice in the positivity chamber $e_1 = \wp(\omega_1;\tau) > 0$, with canonical Weierstrass generator $\Phi_{s,q;\tau}^{\mathrm{can}}(u) = (1-q)\omega_1 - q\eta_1 + \int_{\omega_1}^u \Phi'_{s,q;\tau}(t)\,dt$, exponential-Weierstrass diffeomorphism $X_\tau(u) := e^{-\zeta(u;\tau)} : I \xrightarrow{\sim} \mathbb{R}_{>0}$ (with $X_\tau(u_\zeta) = 1$ at the unique zero $u_\zeta \in I$ of $\zeta$), and $\Xi_{s,q;\tau}(u) := \Phi_{s,q}^{\mathrm{can}}(X_\tau(u))$ ([`suqr_geometry.md`](file:///D:/Math/operator_theory/theorems/suqr_geometry.md) §1.2).

Extending Theorem I.2(1) of [`suqr_geometry.md`](file:///D:/Math/operator_theory/theorems/suqr_geometry.md) to all four strips $r \in [0, 4]$ defines the **collapsed 5D $\Xi$-glued elliptic ladder** (for fixed scale $h > 0$ on Strip $0 \to 1$, $E_h(u) := e^{u/h}$):
$$H_{s;\,\tau}^{\mathrm{ell},\,\Xi}(r; a, b) := \begin{cases}
E_h^{-1}\!\Bigl(A_{s, r}^{\mathrm{can}}\bigl(E_h(a),\, E_h(b)\bigr)\Bigr), & r \in [0, 1] \quad (\mathrm{lse}_h \to +), \\[6pt]
A_{s, r-1;\,\tau}^{\mathrm{ell}}(a, b) = (\Phi_{s, r-1;\,\tau}^{\mathrm{can}})^{-1}\!\Bigl(\Phi_{s, r-1;\,\tau}^{\mathrm{can}}(a) + \Phi_{s, r-1;\,\tau}^{\mathrm{can}}(b)\Bigr), & r \in [1, 2] \quad (+ \to A_\zeta), \\[6pt]
M_{s, r-2;\,\tau}^{\Xi}(a, b) = \Xi_{s, r-2;\,\tau}^{-1}\!\Bigl(X_\tau(b)\,\Xi_{s, r-2;\,\tau}(a)\Bigr), & r \in [2, 3] \quad (A_\zeta \to X_\tau^{-1}(X_a^{X_b})), \\[6pt]
T_{s, r-3;\,\tau}^{\Xi}(a, b) := X_\tau^{-1}\!\Bigl(T_{s, r-3}^{\mathrm{rat}}\bigl(X_\tau(a),\, X_\tau(b)\bigr)\Bigr), & r \in [3, 4] \quad (\text{Koenigs Goodstein iterate}).
\end{cases} \tag{III.1}$$
By contrast, the **native collapsed 5D elliptic ladder** keeps the native elliptic scalar action $M_{s, r-2;\tau}^{\mathrm{ell}}(a, b) = \Phi_{C;s,r-2;\tau}^{-1}(b\,\Phi_{C;s,r-2;\tau}(a))$ on Strip $2 \to 3$ and iterates $f_{s, r-3;\tau;a}^{\mathrm{ell}}(x) := M_{s, r-3;\tau}^{\mathrm{ell}}(a, x)$ on Strip $3 \to 4$.

**Theorem III.1 (Complete 4-strip elliptic 5D gluing vs. exact Whitney cusp conservation dichotomy; `[PROVED]` + `[NULL]` + `[NUMERICAL]` to $10^{-26}$–$10^{-40}$).**

1. **Global $C^0$ Gluing of the $\Xi$-Glued Elliptic 5D Ladder Across $r \in [0, 4]$ (`[PROVED]`):**
   For every $s \in \mathbb{R}$ (in the non-compact $\mathbb{R}$-phase $s > 0$ or $(s = 0, q \ge \frac{1}{2})$ globally on $I^2$, and for every $s \in \mathbb{R}$ near every integer rung $r = 1, 2, 3$, with $X_\tau(b) = n \in \mathbb{Z}_{\ge 0}$ or $X_\tau(a) \in (e_{s,q}, a_{\mathrm{sup}}(s,q))$ on Strip $3 \to 4$), $H_{s;\tau}^{\mathrm{ell},\Xi}(r; a, b)$ is **$C^0$-continuous across ALL integer rungs $r = 1, 2, 3$** (verified on $\tau = 2i, \omega_1 = 1$ for $s \in \{1, 0, -1\}$ to jump $\le 4.63 \times 10^{-26}$ at $\varepsilon = 10^{-26}$, Check `III.1`).

2. **Destruction of the Whitney Cusp on $\Xi$-Glued Strip $3 \to 4$ (`[NULL]` — Exact Conjugacy Obstruction):**
   The $\Xi$-glued Strip-2 self-map $f_{s,q;\tau;a}^{\Xi}(x) := M_{s,q;\tau}^{\Xi}(a, x)$ is **globally real-analytically conjugate** via $X_\tau : I \xrightarrow{\sim} \mathbb{R}_{>0}$ to the rational Strip-2 self-map:
   $$X_\tau\!\Bigl(f_{s,q;\,\tau;\,a}^{\Xi}\bigl(X_\tau^{-1}(Y)\bigr)\Bigr) = M_{s,q}^{\mathrm{can}}\bigl(X_\tau(a),\, Y\bigr) = f_{s,q;\,X_\tau(a)}^{\mathrm{rat}}(Y) \qquad (\forall\,Y > 0) \tag{III.2}$$
   (verified to $7.35 \times 10^{-40}$, Check `III.2`). Because $\Phi_{s,q}^{\mathrm{can}}$ is strictly concave everywhere on $(0, \infty)$ with **NO inflection point**, the **Whitney cusp catastrophe and bistable hysteresis window of [`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md) Theorem II.1 DO NOT EXIST on $\Xi$-glued Strip $3 \to 4$**! Instead, $f_{s,q;\tau;a}^{\Xi}$ inherits exclusively the rational single-fold Shell–Thron bifurcation at $a_+(s, r; \tau) = X_\tau^{-1}(a_+(s, r-3))$ (for $\kappa_{s,r-3}^{\mathrm{can}} > 0$) or tangent-at-infinity at $X_\tau^{-1}(a_\infty(s, r-3))$ (for $\kappa_{s,r-3}^{\mathrm{can}} \le 0$), beyond which orbits escape to $2\omega_1^-$.

3. **Full Survival of the Whitney Cusp Inside Native Collapsed 5D Strip $3 \to 4$ (`[PROVED]`):**
   On the **native collapsed 5D Strip $3 \to 4$** ($r \in (3, 4]$, $q = r - 3$, iterating $f_{s, r-3;\tau;a}^{\mathrm{ell}}(x) = \Phi_{C;s,r-3;\tau}^{-1}(x\,\Phi_{C;s,r-3;\tau}(a))$), the elliptic inflection property $\Phi''_{s,r-3;\tau}(\omega_1) = 0$ survives **100% intact inside 5D $\mathcal{M}_5(\tau)$**, yielding the exact collapsed 5D Whitney cusp hypersurface
   $$C_{\mathrm{cusp}}(s, r;\,\tau) = \omega_1\,F_{s,\, r-3}(e_1) \qquad (r \in (3, 4]), \tag{III.3}$$
   together with the full double-fold bistable hysteresis window $(a_{\mathrm{low}}(s, r; \tau),\, a_{\mathrm{high}}(s, r; \tau))$ for $C > C_{\mathrm{cusp}}$ (Check `III.3`: at $\tau = i, \omega_1 = 1, s = 1, r = 3.5$, $C_{\mathrm{cusp}} = 1.35939822725\ldots$, and $C = 1.5\,C_{\mathrm{cusp}}$ gives folds $x_*^- = 0.52558406906 < \omega_1 = 1 < x_*^+ = 1.37471066227$) and the unshifted rhombic origin-gauge cusp $T_{\mathrm{cusp}} \approx 0.3547298925$ for all $r \in (3, 3 + q_{\max}(\tau))$.

   *Structural Conservation Law:* On a smooth elliptic curve $E_\tau$ ($\Delta \neq 0$), you **cannot** simultaneously have continuous $r = 2$ gluing AND the Strip-3 Whitney cusp in a single 5D ladder: $\Xi$-gluing achieves $C^0$ continuity at $r = 2$ by conjugating Strips 2–3 to $\mathbb{R}_{>0}$ (erasing $\Phi''(\omega_1) = 0$), whereas native elliptic Strip 2–3 preserves $\Phi''(\omega_1) = 0$ and the Whitney cusp at the price of the non-split $r = 2$ discontinuity $A_\zeta \neq \times$ ([`suqr_geometry.md`](file:///D:/Math/operator_theory/theorems/suqr_geometry.md) Thm. I.1).

*Proof.*
(1) Follows directly from $E_h^{-1}(A_{s,1}^{\mathrm{can}}(E_h(a), E_h(b))) = a + b = A_{s,0;\tau}^{\mathrm{ell}}(a, b)$ at $r = 1$, Theorem I.2(1) of [`suqr_geometry.md`](file:///D:/Math/operator_theory/theorems/suqr_geometry.md) at $r = 2$, and $X_\tau^{-1}(T_{s,0}^{\mathrm{rat}}(X_\tau(a), X_\tau(b))) = X_\tau^{-1}(X_\tau(a)^{X_\tau(b)}) = M_{s,1;\tau}^{\Xi}(a, b)$ at $r = 3$.
(2) Substituting $\Xi_{s,q;\tau} = \Phi_{s,q}^{\mathrm{can}} \circ X_\tau$ into $M_{s,q;\tau}^{\Xi}(a, x) = \Xi^{-1}(X_\tau(x)\Xi(a))$ proves (III.2) identically; topological conjugacy preserves fixed-point counts and multipliers, transferring Theorem II.1(2) verbatim and ruling out 3 fixed points / Whitney cusps.
(3) Immediate by setting $q = r - 3$ in [`suqrab_master_space.md`](file:///D:/Math/operator_theory/theorems/suqrab_master_space.md) Theorems II.1–II.2. $\blacksquare$

---

### III.2 Cleanups 1–3: Ambient 5D Contact Manifold, Multi-Rung Volume Curve & Periodic Homothety-Sawtooth Flow

**Theorem III.2 (Three exact geometric cleanups of collapsed 5D $\mathcal{M}_5(\tau)$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`).**

1. **Cleanup 1 — Ambient $\mathcal{M}_5(\tau)$ IS the Piecewise 5D Contact Manifold, with Integer Rungs as Horizontal Martinet Walls (`[PROVED]` + Check `IV.1`):**
   Whereas 6D $\mathcal{M}_6(\tau)$ is even-dimensional (forcing [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) Thm. IV.2 to artificially freeze the integer rung to obtain $F_5(\tau)$), the collapsed ambient space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$ ($\dim = 5 = 2(2) + 1$) **is itself a piecewise 5D contact manifold**:
   - On Strip $1 \to 2$ ($r \in (1, 2)$, $q = r - 1$, $dr = dq$): $\alpha_5^{(1)} := \omega_{s, r-1}(u) - \omega_{s, r-1}(a) - \omega_{s, r-1}(b)$ has exact 5D contact volume
     $$\alpha_5^{(1)} \wedge \bigl(d\alpha_5^{(1)}\bigr)^2 = -2\,\mathcal{J}(s, r - 1;\, u, a, b)\,\Phi'(u)\Phi'(a)\Phi'(b)\,ds \wedge dr \wedge du \wedge da \wedge db, \tag{III.4}$$
     with Martinet locus $\Sigma_{\mathrm{Martinet}}^{(1)} = \{\wp(u) = \wp(a)\} \cup \{\wp(u) = \wp(b)\} \cup \{\wp(a) = \wp(b)\}$, purely vertical Cramer Reeb field $R_5^{(1)}$, and 4D operational hypersurface $\mathcal{H}_4^{(1)}$ whose fixed-$(s, r)$ slices $\Gamma_{s_0, r_0}^{(1)}$ AND lifted degeneracy curves $\widetilde{\mathcal{L}}_1(s_0; \tau)$ are exact **2D Legendrian submanifolds**.
   - Analogous genuine 5D contact forms $\alpha_5^{(0)}$ on Strip $0 \to 1$ ($E_h$-pullback of $\alpha_5^{(1)}$) and $\alpha_5^{(2),\mathrm{nat}}, \alpha_5^{(2),\Xi}$ on Strip $2 \to 3$ render $\mathcal{M}_5(\tau) \setminus (\{r \in \mathbb{Z}\} \cup \Sigma_{\mathrm{Martinet}})$ globally contact across Strips $0 \to 3$.
   - **Intrinsic Contact Characterization of Integer Rungs (`[PROVED]`):** As $q = \{r\} \to 0^+$ or $1^-$, $\Phi'_{s,0} \equiv 1$ and $\Phi'_{s,1} \equiv \wp$ become strictly independent of $s$, forcing the KL-connection component $\mathcal{A}_s(s, q, u) = O(q(1-q)) \to 0$ and hence $\mathcal{J}(s, \{r\}; u, a, b) \to 0$ identically (Check `IV.1`). Thus the integer-rung hyperplanes $\{r \in \mathbb{Z}\} \subset \mathcal{M}_5(\tau)$ are **exact horizontal Martinet contact-degeneracy walls** of $\mathcal{M}_5(\tau)$!

2. **Cleanup 2 — Canonical Multi-Rung Rank Integral & Unit-Square Volume Curve $V(1, r)$ (`[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`):**
   In 5D $\mathcal{M}_5$, rank integration is globally unambiguous across integer rungs: $\mathcal{I}_s(r_1, r_2; a, b) := \int_{r_1}^{r_2} H_s(r; a, b)\,dr$.
   - **Exact 30-digit multi-rung rank integral at $s = 1, (a, b) = (2, 3)$ (Check `IV.2`, panel-refinement err $2.7 \times 10^{-32}$):**
     $$\int_0^1 H_1 = 4.6591105769688757447\ldots,\quad \int_1^2 H_1 = 5.2372288390554236327\ldots,\quad \int_2^3 H_1 = 6.4142116049823298943\ldots,$$
     $$\int_0^3 H_1(r; 2, 3)\,dr = \mathbf{16.31055102100662927173086\ldots} \tag{III.5}$$
   - **Continuous Unit-Square Volume Curve $V(1, r) := \iint_{[0, 1]^2} H_1(r; a, b)\,da\,db$ across $r \in [0, 3]$ (Checks `IV.3–IV.4b`):**
     The curve $r \mapsto V(1, r)$ is continuous on $[0, 3]$, takes exact values
     $$V(1, 0) = 2.50720589059150557\ldots, \qquad V(1, 1) = 1, \qquad V(1, 2) = \frac{1}{4}, \qquad V(1, 3) = \int_0^1 \frac{a - 1}{\ln a}\,da = \ln 2, \tag{III.6}$$
     and has exact closed-form one-sided derivatives at all six integer endpoints (certified symbolically in `SymPy`, Check `IV.4a`):
     $$\begin{aligned}
     V'(1, 0^+) &= h^*\!\iint_{[0,1]^2}\frac{1}{E(a)+E(b)}\ln\frac{E(a)E(b)}{E(a)+E(b)}\,da\,db = -0.63977243849421\ldots, \\
     V'(1, 1^-) &= (h^*)^2(\sqrt{2} - 1)\bigl(h^*(\sqrt{2} - 1) - 2\bigr) = -2.7754843244129\ldots, \\
     V'(1, 1^+) &= -\frac{1}{2} - 2\ln 2 = -1.8862943611199\ldots, \\
     V'(1, 2^-) &= -\frac{2}{9} = -0.22222222222222\ldots, \\
     V'(1, 2^+) &= +\frac{3}{2} = +1.50000000000000, \\
     V'(1, 3^-) &= \frac{5}{2}\ln 3 - 2\ln 2 - 1 = +0.36023636055038\ldots
     \end{aligned} \tag{III.7}$$
     In particular, $V(1, r)$ drops monotonically through $r = 1$ to a **sharp V-shaped corner global minimum $V(1, 2) = \frac{1}{4}$ at $r = 2$** (exact slope jump $+\frac{3}{2} - (-\frac{2}{9}) = +\frac{31}{18}$), then rises to $V(1, 3) = \ln 2$. Moreover, at $r = 2^+$, the hyperbolic corner $\{0 < a, b < 1 : ab \lesssim q\ln(1/q)\}$ generates a genuine **non-analytic logarithmic subleading correction**
     $$V(1, 2 + q) = \frac{1}{4} + \frac{3}{2}q - c\,q^2\bigl(\ln(1/q)\bigr)^3 + o\bigl(q^2(\ln(1/q))^3\bigr) \qquad (c \approx 0.22,\; V''(1, 2^+) = -\infty), \tag{III.8}$$
     confirmed cleanly across $q = 10^{-4}, 10^{-5}, 10^{-6}$ ($c = 0.2197, 0.2202, 0.2235$, Check `IV.4b`).

3. **Cleanup 3 — Periodic Homothety-Sawtooth Flow on $\mathcal{M}_6^{\mathrm{mod}}$ (`[PROVED]` + Check `IV.5`):**
   Off the unique scale-invariant wall $s = 0$, gauging the fractional rank $q = \{r\} \in (0, 1)$ away into the symmetric slice $q' = \frac{1}{2}$ via the lattice homothety $\widetilde{\Lambda}(r) := \Lambda/\mu(r)$ with $\mu(r) := \bigl(\frac{\{r\}}{1 - \{r\}}\bigr)^{1/(2s)}$ and rescaled half-period
   $$\widetilde{\omega}_1(r) := \frac{\omega_1}{\mu(r)} = \left(\frac{1 - \{r\}}{\{r\}}\right)^{\!\frac{1}{2s}}\omega_1 \tag{III.9}$$
   yields the exact differential identity (verified to $4.59 \times 10^{-41}$ across $s \in \{1, 2, -1\}$ and $r \in \{1.3, 2.3, 3.3\}$, Check `IV.5`):
   $$\Phi'_{s, \{r\};\,\Lambda}(u) = \bigl(2(1 - \{r\})\bigr)^{1/s}\,\Phi'_{s, \frac{1}{2};\,\widetilde{\Lambda}(r)}\!\left(\frac{u}{\mu(r)}\right). \tag{III.10}$$
   Consequently, as $r$ traverses **every** open strip $(n, n + 1)$ ($s > 0$), $\widetilde{\omega}_1(r)$ sweeps **bijectively over the entire scale half-line $(+\infty \to 0^+)$** (reversing $0^+ \to +\infty$ for $s < 0$), passing through $\omega_1$ at $r = n + \frac{1}{2}$ and **resetting periodically** as a homothety-sawtooth wave across every integer rung $r \in \mathbb{Z}$. Equivalently, the collapsed rank axis $\mathbb{R}_r$ is the universal cover of the periodic generator circle $\mathbb{S}^1_q = \mathbb{R}/\mathbb{Z}$ with fiber $\mathbb{Z}$ indexing the integer operational rung!

*Proof.*
(1) Follows directly from [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) Theorem IV.2 upon setting $q = r - \lfloor r \rfloor$ ($dq = dr$) on each open strip $(n, n+1)$; as $q \to 0^+$ or $1^-$, $\mathcal{A}_s = D_{\mathrm{KL}}(\mathrm{Bern}(p_{s,q}(\wp))\,\|\,\mathrm{Bern}(q))/s^2 = O(q(1-q)) \to 0$ uniformly on compacta of $I_0$, killing row 2 of $\mathcal{J}$ and proving $\mathcal{J} \to 0$.
(2) Integrating $L_1^{(1)}, R_1^{(1)}, L_1^{(2)}, R_1^{(2)}, L_1^{(3)}$ from Theorem II.2 over $[0, 1]^2$:
- $\iint_{[0,1]^2} L_1^{(1)} = h^*\bigl[(\int_0^1 (\sqrt{2})^a\,da)^2 - 2\int_0^1 (\sqrt{2})^a\,da\bigr] = (h^*)^2(\sqrt{2}-1)(h^*(\sqrt{2}-1)-2)$.
- $\iint_{[0,1]^2}(\ln a + \ln b - \ln(a+b)) = -2 - (2\ln 2 - \frac{3}{2}) = -\frac{1}{2} - 2\ln 2$.
- $\iint_{[0,1]^2} ab(ab-a-b) = \frac{1}{9} - \frac{1}{6} - \frac{1}{6} = -\frac{2}{9}$.
- $\iint_{[0,1]^2}((b-1)\ln a - \ln b) = (-\frac{1}{2})(-1) + 1 = +\frac{3}{2}$.
- $\iint_{[0,1]^2} a^b(a^b - ab) = \int_0^1 \frac{a^2-1}{2\ln a}\,da - \int_0^1 \frac{b}{b+2}\,db = \frac{1}{2}\ln 3 - (1 - 2\ln\frac{3}{2}) = \frac{5}{2}\ln 3 - 2\ln 2 - 1$.
For the non-analytic $r = 2^+$ correction (III.8): on the hyperbolic corner $\{ab \lesssim q\ln(1/q)\}$ (of area $\sim q(\ln(1/q))^2$), $M_{1,q}(a, b) - ab$ saturates at $O(q\ln(1/q))$ instead of following $q((1-b)\ln(1/a)+\ln(1/b))$, subtracting $O(q^2(\ln(1/q))^3)$ from $V(1, 2+q)$ while preserving the exact first derivative $V'(1, 2^+) = \frac{3}{2}$.
(3) By lattice homogeneity $\wp(u; \Lambda) = \mu^{-2}\wp(u/\mu; \Lambda/\mu)$, $(1-q) + q\wp(u;\Lambda)^s = (1-q) + q\mu^{-2s}\wp(u/\mu;\widetilde{\Lambda})^s = 2(1-q)\bigl[\frac{1}{2} + \frac{1}{2}\wp(u/\mu;\widetilde{\Lambda})^s\bigr]$ iff $q\mu^{-2s} = 1 - q$, giving $\mu = (q/(1-q))^{1/(2s)}$ and (III.9)–(III.10). $\blacksquare$

---

### III.3 Cleanup 4: Smooth $C^\infty$-Clock Reparametrization vs. Smoothing Obstruction

Can replacing the piecewise-linear sawtooth clock $q(r) = \{r\}$ by a smooth $C^\infty$ periodic clock $q(r) = \sigma(\{r\})$ (e.g. $\sigma(t) = \sin^2(\frac{\pi}{2}t)$) cure the integer-rung corners at $r = 1, 2, 3$? The answer is an exact, sharp tradeoff theorem:

**Theorem III.3 (Exact $C^{k-1}$ stationary gluing vs. $C^k$ mismatch and $C^\omega$ No-Go under smooth clocks; `[PROVED]` + `[NULL]`, `[NUMERICAL]` in Checks `IV.6–IV.7`).**
*Let $\sigma : [0, 1] \to [0, 1]$ be a $C^\infty$ strictly increasing clock bijection with $\sigma(0) = 0, \sigma(1) = 1$, and exact endpoint vanishing order $k \in \mathbb{Z}_{\ge 1} \cup \{\infty\}$:*
$$\sigma(t) = c_0 t^k + O(t^{k+1}), \qquad 1 - \sigma(1 - t) = c_1 t^k + O(t^{k+1}) \qquad (t \to 0^+,\; c_0, c_1 > 0), \tag{III.11}$$
*and define the clock-reparametrized collapsed 5D ladder $\widetilde{H}_s(r; a, b) := H_s\bigl(\lfloor r \rfloor + \sigma(\{r\});\, a, b\bigr)$. Fix $s \in \mathbb{R}$, $(a, b) \in \mathbb{R}_{>0}^2$ ($b = n \in \mathbb{Z}_{\ge 2}$ at $r = 3$), and an integer rung $m \in \{1, 2, 3\}$.*

1. **Exact $C^{k-1}$ Stationary Gluing (`[PROVED]`):** If $2 \le k < \infty$, then $r \mapsto \widetilde{H}_s(r; a, b)$ is **$C^{k-1}$-smooth across every integer rung $m \in \{1, 2, 3\}$**, with ALL derivatives up to order $k - 1$ vanishing identically:
   $$\left.\partial_r^j \widetilde{H}_s(r; a, b)\right|_{r = m^-} = 0 = \left.\partial_r^j \widetilde{H}_s(r; a, b)\right|_{r = m^+} \qquad (1 \le j \le k - 1). \tag{III.12}$$
2. **Exact $C^k$ Mismatch & Even-$k$ Sign-Flip Law (`[PROVED]` + `[NULL]` for $C^k$ smoothness):** At order $k$, the one-sided $k$-th derivatives obey the exact formulas
   $$\left.\partial_r^k \widetilde{H}_s(r; a, b)\right|_{r = m^-} = (-1)^{k+1}\,k!\,c_1\,L_s^{(m)}(a, b), \qquad \left.\partial_r^k \widetilde{H}_s(r; a, b)\right|_{r = m^+} = k!\,c_0\,R_s^{(m)}(a, b). \tag{III.13}$$
   - For the trigonometric clock $\sigma(t) = \sin^2(\frac{\pi}{2}t)$ ($k = 2$, $c_0 = c_1 = \frac{\pi^2}{4}$): $\widetilde{H}_s$ is **$C^1$-smooth with ZERO tangent** at every rung $m = 1, 2, 3$ (matching Paper 2's Stationarity Theorem!), while its second derivative jumps from $-\frac{\pi^2}{2}L_s^{(m)}$ to $+\frac{\pi^2}{2}R_s^{(m)}$ (verified to $1.62 \times 10^{-13}$ at $r = 1, 2, 3$, Check `IV.6`), forcing an inflection jump even when $L_s^{(m)}, R_s^{(m)} > 0$!
   - For the quintic smoothstep clock $\sigma_3(t) = 10t^3 - 15t^4 + 6t^5$ ($k = 3$, $c_0 = c_1 = 10$): $\widetilde{H}_s$ is **$C^2$-smooth with zero $2$-jet**, while $\widetilde{H}_s'''(m^-) = +60 L_s^{(m)}$ vs. $\widetilde{H}_s'''(m^+) = +60 R_s^{(m)}$ (Check `IV.7`).
   - Because $(-1)^{k+1} c_1 L_s^{(m)} \equiv c_0 R_s^{(m)}$ fails identically in $(a, b)$ at $m = 1, 2, 3$ for every $s \in \mathbb{R}$ and every $c_0, c_1 > 0$, **no finite-$k$ clock achieves $C^k$ smoothness globally in $(a, b)$** (`[NULL]`).
3. **Flat $C^\infty$ Bump ($k = \infty$) Achieves $C^\infty$, While $C^\omega$ Remains Unconditionally Impossible (`[PROVED]` + `[NULL]`):**
   Choosing $\sigma_\infty(t) := \frac{e^{-1/t}}{e^{-1/t} + e^{-1/(1-t)}}$ yields a **globally $C^\infty$-smooth** rank ladder across $r \in [-1, 4]$ with an **infinitely flat stationary plateau** ($\partial_r^j \widetilde{H}_s(m) = 0$ for all $j \ge 1$) at every integer rung $m$. Conversely, **NO** smooth clock $\sigma$ can ever render $\widetilde{H}_s$ real-analytic ($C^\omega$) across $r = 1, 2, 3$: any $C^\omega$ clock with vanishing jet of all orders is constant, while any non-constant $C^\omega$ clock has finite vanishing order $k < \infty$ and hits the exact $C^k$ obstruction (III.13)!

*Proof.*
Set $h := r - m$. For $h > 0$ small, $\{r\} = h$ and $\sigma(h) = c_0 h^k + O(h^{k+1})$, so $\widetilde{H}_s(m + h) = H_s(m + c_0 h^k + O(h^{k+1})) = y_m + c_0 R_s^{(m)} h^k + O(h^{k+1})$, giving $\partial_r^j \widetilde{H}_s(m^+) = 0$ ($1 \le j < k$) and $\partial_r^k \widetilde{H}_s(m^+) = k! c_0 R_s^{(m)}$. For $h < 0$ small, $\varepsilon := -h > 0$, $\{r\} = 1 - \varepsilon$, and $1 - \sigma(1 - \varepsilon) = c_1 \varepsilon^k + O(\varepsilon^{k+1})$, so
$$\widetilde{H}_s(m + h) = H_s\bigl(m - c_1 \varepsilon^k + O(\varepsilon^{k+1})\bigr) = y_m - c_1 L_s^{(m)}(-h)^k + O(|h|^{k+1}) = y_m + (-1)^{k+1} c_1 L_s^{(m)} h^k + O(|h|^{k+1}),$$
proving (III.12)–(III.13). For $k = \infty$, $H_s(m \pm \sigma_\infty(t)) - y_m = O(e^{-1/t}) = o(|h|^N)$ for every $N \ge 1$, giving $C^\infty$ smoothness with zero $\infty$-jet; for $C^\omega$, a non-constant real-analytic function cannot have all derivatives zero at an endpoint, forcing finite $k < \infty$ and contradiction with (III.13). $\blacksquare$

---

### III.4 Cleanup 5: Minimal-Dimension Architectural Atlas (6D $\to$ 5D Collapse Table)

| Geometric / Operational Object | Pre-Collapse (6D/7D Architecture) | Post-Collapse (5D/6D Architecture) | Dimension Drop & Verdict |
|---|---|---|---|
| **Ambient Elliptic Fiber** | $\mathcal{M}_6(\tau) = (s, u, q, r, a, b)$ (even-dim; NOT contact!) | **$\mathcal{M}_5(\tau) = (s, u, r, a, b)$** (**exact piecewise 5D contact manifold!**) | **6D $\to$ 5D** (**CLEANUP:** eliminates artificial rung-freezing!) |
| **Operational Incidence Hypersurface** | 5D $\mathcal{H}(\tau) \subset \mathcal{M}_6(\tau)$ | **4D $\mathcal{H}_4(\tau) = \{u = H_{s;\tau}(r; a, b)\} \subset \mathcal{M}_5(\tau)$** (4-input function!) | **5D $\to$ 4D** (**LOSSLESS** on all strips!) |
| **Modular Master Bundle** | 7D $\mathcal{M}_7 \to \mathcal{M}_{1,1}$ | **6D $\mathcal{M}_6^{\mathrm{mod}} = (s, u, r, a, b; \tau) \to \mathcal{M}_{1,1}$** (periodic homothety-sawtooth!) | **7D $\to$ 6D** (**LOSSLESS** on all strips!) |
| **Parameter Base** | 4D $(s, q, r, \tau)$ | **3D $(s, r, \tau)$** (2D $(s, r)$ at fixed $\tau$; 1D $\mathbb{R}_r$ at fixed $(s, \tau)$) | **4D $\to$ 3D** (**CLEANUP:** unambiguous $\int_{r_1}^{r_2} H\,dr$!) |
| **Generator Bundle** | 4D $(s, u, q, r)$ | **3D $(s, u, r)$** (universal cover of $\mathbb{S}^1_q$ with fiber $\mathbb{Z}$) | **4D $\to$ 3D** (**LOSSLESS** on all strips!) |
| **Fixed-$q_0$ Discrete-Rung Tower** (incl. elliptic $r \to +\infty$ boundedness) | 2D lattice $\mathbb{Z} \times [0, 1)$ in $(r, q)$ | **1D arithmetic progression $r_n = n + q_0 \subset \mathbb{R}_r$** (Thm. I.1(2)) | **2D $\to$ 1D** (**LOSSLESS** via Fixed-Phase Embedding!) |
| **Strip $3 \to 4$ Elliptic Tetration** $T_{s,q;\tau}(a, y)$ | 6D slice $r = 3$, coordinates $(s, u, q, 3, a, y)$ | **5D strip $r = 3 + q \in (3, 4]$**, coordinates $(s, u, r, a, y)$ | **6D $\to$ 5D** (**LOSSLESS:** Whitney cusp intact in native 5D; `[NULL]` on $\Xi$-glued!) |
| **Transported Continuous Bennett / Abel Flow** $H_{s, q, \nu;\tau}^{\mathrm{int}}$ | **6D** $(s, u, q, \nu, a, b)$ (two independent continuous parameters $(q, \nu)$!) | **DOES NOT COLLAPSE** (non-commutativity of $\Phi_{s,q}$ and $E_c^{\circ(1-\nu)}$, Thm. I.1(3)) | **STAYS 6D** (the **unique** genuinely 6D object!) |

---

## Part IV — Open Problems (`[OPEN]`)

1. **Pointwise Fixed-$(a, n)$ Disjointness in $\mathbb{C}_s \times \mathbb{C}_r$ Across $r = 3$ (`[OPEN]`):** Theorem II.3(1) proves **uniform-in-$a$** $\mathbb{C}_s \times \mathbb{C}_r$ analytic disjointness of Strip 2 ($M_{s, r-2}^{\mathrm{can}}$) and Strip 3 ($T_{s, r-3}$) via the Left-Identity Obstruction at $a = 1$. Does **pointwise fixed-$(a, n)$ disjointness** hold for every pair $(a, n) \in \mathbb{R}_{>0} \times \mathbb{Z}_{\ge 2} \setminus \{(2, 2)\}$ — e.g., by using the $s = -1$ collapse where $M_{-1, q}^{\mathrm{can}}(a, n)$ has Gaussian factor $e^{(n-1)q(1-q)}$ vs. $T_{-1, q}(a, n)$'s iterated super-exponential composition of $M_{-1,q}^{\mathrm{can}}(a, \cdot)$?
2. **Exact Closed-Form Asymptotic Constant $c$ in the Non-Analytic Unit-Square Volume Law (III.8) (`[OPEN]`):** Derive analytically the exact constant $c \approx 0.22$ in $V(1, 2+q) = \frac{1}{4} + \frac{3}{2}q - c\,q^2(\ln(1/q))^3 + \cdots$ (e.g., checking whether $c = \frac{1}{4}$ or $\frac{1}{6}$ plus lower-order $\ln^2(1/q)$ corrections!) by matched asymptotics of the Wright-$\omega$ integral over the hyperbolic corner $\{ab \lesssim q\ln(1/q)\}$.
3. **Global Structure of the Large-$s$ Rational Strip-3 Critical Curve $q \mapsto s_{\mathrm{crit}}(q)$ (`[OPEN]`):** Theorem II.1(2) discovers the fold-to-infinity transition $\kappa_{s,q}^{\mathrm{can}} = 0$ at $s_{\mathrm{crit}}(\frac{1}{2}) \approx 2.266646$. Determine the exact endpoint asymptotics of $s_{\mathrm{crit}}(q)$ as $q \to 0^+$ and $q \to 1^-$, and prove whether $s \mapsto \kappa_{s,q}^{\mathrm{can}}$ is strictly decreasing on $(1, \infty)$ (making $s_{\mathrm{crit}}(q)$ strictly unique for every $q \in (0, 1)$).
4. **Contact-Topology Classification of the Horizontal Martinet Walls $\{r \in \mathbb{Z}\} \subset \mathcal{M}_5(\tau)$ (`[OPEN]`):** Theorem III.2(1) proves that the integer rungs $\{r \in \mathbb{Z}\}$ are horizontal Martinet degeneracy walls of the piecewise 5D contact structure $(\mathcal{M}_5(\tau), \alpha_5^{(k)})$. Does the contact structure $\ker\alpha_5^{(1)}$ admit a canonical $b$-contact / folded-contact desingularization across $\{r = 1\}$ and $\{r = 2\}$ matching the $b$-Poisson wall $Z_{\mathrm{id}}$ of [`differential_constructions_6d.md`](file:///D:/Math/operator_theory/theorems/differential_constructions_6d.md) Theorem IV.1?

---

## Appendix: Verification Summary (`scratch/verify_rq_collapse_5d.py`)

All **27** exact symbolic (`SymPy`) and 40-digit `mpmath` numerical checks ran in a single deterministic execution of [`scratch/verify_rq_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_rq_collapse_5d.py) (strictly $\le 4$ CPU threads, wall-clock time **7.90 s**, **27/27 PASS**):
- **Group 1 (3 checks, `I.1–I.3`):** Exact $(n, q) \leftrightarrow r = n + q$ bijection; Fixed-Phase Embedding reproducing the elliptic bounded tower $L_0(2) = 2.933070 < L_1(2) = 3.108272 < p^{(0)} = 3.333594 < 4$; exact lossy separation $|H_1(\frac{1}{2}; 2, 3) - H_{1, 1/2, 0}^{\mathrm{int}}(2, 3)| = 1.07775$.
- **Group 2 (13 checks, `II.1–II.13`):** `SymPy` exact proofs of $R_s^{(1)}$, $L_s^{(3)}$, the $s$-independent Left-Identity Obstruction $L_s^{(3)}(1, b) = -(b - 1)$, and the closed-form geometric-series sum $R_s^{(3)}(a, n)$ ($n = 2, 3, 4$); global $C^0$ gluing across $r \in [-1, 4]$ for $s \in \{1, 0, -1\}$ to **$1.67 \times 10^{-27}$**; exact $r = 1$ and $r = 3$ tangents across 6 slices $s \in \{2, 1, \frac{1}{2}, 0, -\frac{1}{2}, -1\}$ to **$1.8 \times 10^{-24}$–$5.4 \times 10^{-19}$**; $(2, 2)$ global stationarity ($0.0$); $L_1^{(3)}(2, 3) = 16$, $R_1^{(3)}(2, 3) = \ln 2$, $R_1^{(3)}(2, 4) = 6\ln 2$ ($8.5 \times 10^{-24}$); pointwise $C^1$-closing slices $s_\star^{(1)} = 0.562836$, $s_\star^{(2)} = 0.488614$, $s_\star^{(3)} = 0.507884$ ($< 10^{-34}$); non-monotonicity of $T_{1,q}(1.824, 3)$; large-$s$ rational Strip-3 transition $s_{\mathrm{crit}}(\frac{1}{2}) = 2.266646274110691\ldots$ ($< 10^{-32}$).
- **Group 3 (3 checks, `III.1–III.3`):** $\Xi$-glued elliptic 5D ladder $C^0$ gluing across $r = 1, 2, 3$ for $s \in \{1, 0, -1\}$ to **$4.63 \times 10^{-26}$**; exact $X_\tau$-conjugacy killing the Whitney cusp on $\Xi$-glued Strip 3 to **$7.35 \times 10^{-40}$**; full survival of the Whitney cusp $C_{\mathrm{cusp}}(1, 3.5; i) = 1.35939822725$ and double-fold bistability ($x_*^- = 0.525584$, $x_*^+ = 1.374711$) inside native collapsed 5D Strip $3 \to 4$.
- **Group 4 (8 checks, `IV.1–IV.7`):** `SymPy` proof that the 5D contact determinant $\mathcal{J}$ is nonzero in strip interiors and vanishes identically at $r \in \mathbb{Z}$ (horizontal Martinet walls); 32-digit multi-rung integral $\int_0^3 H_1(r; 2, 3)\,dr = 16.31055102100662927173086\ldots$ (err **$2.7 \times 10^{-32}$**); unit-square volumes $V(1, 0) = 2.507206, V(1, 1) = 1, V(1, 2) = \frac{1}{4}, V(1, 3) = \ln 2$ and `SymPy` + numerical verification of all 6 one-sided slopes plus the non-analytic $q^2(\ln(1/q))^3$ law at $r = 2^+$; periodic homothety-sawtooth identity (III.10) to **$4.59 \times 10^{-41}$**; smooth $C^\infty$-clock $C^{k-1}$ zero-jet / $C^k$ mismatch verification for $k = 2$ ($\sin^2(\frac{\pi}{2}t)$, err **$1.62 \times 10^{-13}$**) and $k = 3$ (quintic smoothstep).
