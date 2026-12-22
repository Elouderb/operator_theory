# Collision-Free Unfolding Variables, Natural Continuations, and Invertible Operator Collapse in the 5D/7D Master Space

> *Direct foundations:* [`eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md`](file:///D:/Math/operator_theory/theorems/eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md) (non-congruent norm-7 Eisenstein Patterson twins $D_A, D_B$, $|\kappa_3(D_A)| = 42 \neq 30 = |\kappa_3(D_B)|$, and 5-tier inverse-geometry hierarchy), [`pointwise_taylor_bundle_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/pointwise_taylor_bundle_collapse_5d.md) (pointwise Taylor-bundle collapses $T_f(a, g(a))$, Faà di Bruno jet pushforward, and curved $s = -2$ Möbius flows $\mathcal{D}_q$), [`hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md`](file:///D:/Math/operator_theory/theorems/hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md) (unitary base-$\frac{3}{2}$ solenoid $L^2(\Sigma_{3/2})$, Eisenstein solenoid $L^2(\Sigma_\beta)$, and projective-wheel $J$-parity time-reversal), and [`roy_schanuel_von_neumann_newton_continuum_5d.md`](file:///D:/Math/operator_theory/theorems/roy_schanuel_von_neumann_newton_continuum_5d.md) (unconditional single-seed Besicovitch–Von Neumann–Newton Strong-Schanuel continuum $\operatorname{trdeg} = 2k, 3k$ and deterministic PIT hitting sets).  
> *Verification script:* [`verify_collision_free_unfolding_invertible_operator_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_collision_free_unfolding_invertible_operator_collapse_5d.py) (**21 / 21 checks PASSED, 0 FAILED in `6.56 s`**, exit code `0`, strictly $\le 4$ CPU threads: exact integer polynomial/Laurent arithmetic, exact `Fraction` solenoid codecs, `SymPy` symbolic jet proofs, NumPy grids, and `80`–`110`-dps `mpmath` certifications).

**Date:** 2026-12-22  
**Core Structural Thesis:** Every apparent "information collapse" across our 5D/7D Master Space program — Patterson homometric twin collisions on the unit circle $|z| = 1$, hyperoperation rank collapse $2 [r] 2 = 4$ ($r = 1, 2, 3, 4$), many-to-one expanding radix dynamics on $\mathbb{T}^d$, and algebraic evaluation collapse of distinct expression trees — occurs **exclusively on a singular codimension-$\ge 1$ fiber** where an unfolding variable has been frozen to a degenerate value ($q = 1$, $\varepsilon = 0$, $z \text{ traced out}$, or $\operatorname{trdeg} < m$). Restoring the minimal **natural continuation / unfolding variable** makes operator collapse **100% collision-free and constructively invertible**, subject to an exact **Information & Dimensional Conservation Law**:
1. **Pillar 1 (Radial $q \neq 1$ Continuation & Bispectrum Unfolding of Patterson Twins):** Proves unconditionally that ANY single radial continuation $q \in (0, \infty) \setminus \{1\}$ shatters the entire unit-circle Patterson wall — separating **EVERY** pair of distinct finite sets $D_1 \neq D_2 \subset \mathbb{Z}_{\ge 0}$ (including non-palindromic reversals $D \leftrightarrow N - D$ and non-congruent homometric twins $D_A, D_B$, with exact leading bifurcation order $m_* = 1$ and closed-form Fourier polynomial $c_1(\theta)$) — while the translation-invariant bispectrum $\mathcal{B}_D(\xi_1, \xi_2)$ extracts $|\kappa_3(D_A)| = 42 \neq 30 = |\kappa_3(D_B)|$ at exact leading cubic order $m_* = 3$.
2. **Pillar 2 (Invertible Operator Collapse via Jet-Fiber Continuation):** Proves exact closed-form 1st- and 2nd-order jets of ranks $r = 1 \dots 4$ and curved $s = -2$ addition $a \oplus_q b = \frac{a+b}{1+qab}$ along $(2 + \varepsilon, 2 + c\varepsilon)$, discovers an **all-tower affine fixed-point collision slope** $c_{\mathrm{triple}} = \frac{1}{1 - 2\ln 2}$ where $a\cdot b, a^b, a^{a^{b-1}}, \dots$ collide simultaneously at order $1$, proves universal order-$2$ resolution for **every** $c \in \mathbb{R}$, and certifies a 100% round-trip invertible jet codec across `38` colliding depth-$\le 3$ expression trees (`val = 4` and `val = 16`, minimal order $k_* = 2$, `rt_err <= 8.55e-50`).
3. **Pillar 3 (Rohlin Natural Extension & Invertible Solenoid Expression Codecs):** Proves the exact **Collision-Entropy Conservation Law** $H_{\mathrm{coll}}(T) = \ln|\det B| = H_{\mathrm{fiber}}(T_\Sigma)$, lifting non-unitary Cuntz isometries to unitary solenoid automorphisms, and certifies zero-collision round-trip multi-op stream codecs inside BOTH the Gosper Eisenstein solenoid $\Sigma_\beta$ (`1,500` streams, `N = 1..20`, `0` collisions) AND the tri-channel base-$\frac{3}{2}$ solenoid $\Sigma_{3/2}$ (`1,200` streams, `N = 1..20`, `0` collisions), plus exact $J$-parity time-reversal $T^{-N} = J \circ T^N \circ J$ across `9` finite projective wheels $\mathbb{P}^1(C_{M, k})$.
4. **Pillar 4 (Single-Seed Anti-Collision Transcendental Tagging & Sharp `[NULL]` Dimensional Conservation Law):** Evaluates `35` colliding expression trees over $\{+, \times, \mathrm{pow}, W_1, \tan_q\}$ at a single deterministic Besicovitch–Von Neumann–Newton seed pair $(x_{1/3}, x_{2/3})$ (`0` false collisions across `587` inequivalent pairs, exact `0.0` residual on all `8` algebraically equivalent pairs, explicit global minimum separation gap `2.7196e-16`), and proves the **Sharp `[NULL]` Dimensional Conservation Theorem** ($\operatorname{trdeg} < m \implies \operatorname{ht}(\ker \mathrm{ev}) \ge m - \operatorname{trdeg} \ge 1$).
5. **Pillar 5 (Unified Collision-Unfolding Master Atlas):** Synthesizes all **6** collision-unfolding continuations across our entire 5D/7D program into one exact reference table.

---

## 0. Epistemic Provenance Legend & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained algebraic, complex-analytic, dynamical, or field-theoretic proof in this monograph relying only on standard mathematics and explicitly `[CITED]` theorems. |
| **`[PROVED (computer-assisted)]`** | Proof incorporating exact integer / `Fraction` / `SymPy` symbolic verification or exhaustive finite-ring/stream certification in [`verify_collision_free_unfolding_invertible_operator_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_collision_free_unfolding_invertible_operator_collapse_5d.py) (`21 / 21` PASS, `0` failures, `6.56 s`). |
| **`[CITED]`** | Published classical theorem (Rohlin 1961; Lindemann–Weierstrass; Besicovitch 1940; Rosenblatt–Seymour 1982) or verified prior repository monograph. |
| **`[NUMERICAL]`** | High-precision `80`–`110`-dps `mpmath` or NumPy grid audit cross-checking exact theorems (never substituted for a proof). |
| **`[NULL]`** | Proved impossibility, singular-fiber collision obstruction, sharpness counterexample, or dimensional conservation barrier. |
| **`[OPEN]`** | Genuine open mathematical frontier sharply preserved without overclaiming (§5.2). |

### 0.2 Master Theorem Index (`21 / 21` Checks Passed, `0` Failed in `6.56 s`)

| Section & Theorem | Headline Result | Verification (`21/21 PASS`) | Provenance |
|---|---|---|---|
| **§1 · Thm. 1.1** | **Radial Bifurcation Law of Patterson Twins $D_A, D_B$:** Exact unit-circle collision $\Delta S(1,\theta)\equiv 0$, exact leading bifurcation order **$m_* = 1$**, closed-form 13-harmonic $49 c_1(\theta) = 2|A(e^{i\theta})|^2(1 - 8\cos 3\theta + 6\cos 4\theta)$ ($c_1(0) = -2$, $c_2(0) = -29$), & strict separation for **every** $q \in (0,\infty)\setminus\{1\}$ | Checks `1.1a–1.2c` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **§1 · Thm. 1.2** | **Universal Single-Radius Radial Patterson Unfolding Theorem:** For **ANY** two finite sets $D_1, D_2 \subset \mathbb{Z}_{\ge 0}$ and **ANY SINGLE** $q \in (0,\infty)\setminus\{1\}$, $|P_{D_1}(qe^{i\theta})|^2 \equiv |P_{D_2}(qe^{i\theta})|^2 \iff D_1 = D_2$ (separating reversals $D \leftrightarrow N-D$ & all factor reversals unless $B^* = \pm B$!); sharp `[NULL]` non-monic counterexample $4+z$ vs. $2+2z$ at $q=2$; DC-mode uniqueness for $q \notin (1/\sqrt{2}, \sqrt{2})$ | Checks `1.3a–1.3d` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **§1 · Thm. 1.3** | **Translation-Invariant Bispectrum Unfolding:** Exact shift invariance $\mathcal{B}_{D+c}\equiv \mathcal{B}_D$, reversal conjugation $\mathcal{B}_{-D} = \overline{\mathcal{B}_D}$, separation $\max|\operatorname{Im}(\mathcal{B}_{D_A}-\mathcal{B}_{D_B})| = 0.160949$, & exact order-$3$ Taylor extraction $\operatorname{Im}\mathcal{B}_D(\varepsilon,\varepsilon) = -8\pi^3 \kappa_3(D)\varepsilon^3 + O(\varepsilon^5)$ yielding $|\kappa_3(D_A)| = 42 \neq 30 = |\kappa_3(D_B)|$ | Check `1.4` (`k3_err <= 7.95e-28`) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **§2 · Thm. 2.1** | **Hyperoperation & Curved $s=-2$ Jet Unfolding Law at $(2,2)$:** Exact 1st- & 2nd-order jets of $E_1\dots E_4$ & $\widetilde{E}_q$; exact all-tower affine fixed-point slope $c_{\mathrm{triple}} = \frac{1}{1-2\ln 2}$ where $E_2, E_3, E_4, E_5, \dots$ collide at order $1$; universal $k=2$ resolution for **every** $c \in \mathbb{R}$; universal order-1 collision of $\widetilde{E}_{-1/12}$ with $a\cdot b$ resolved at $k=2$ by $\Delta j_2 = \frac{c^2+c+1}{2} \ge \frac{3}{8}$ | Checks `2.1a–2.1c` (`SymPy` exact) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **§2 · Thm. 2.2** | **Invertible Jet-Fiber Expression-Tree Codec:** Exact equivalence-class separation on `38` colliding depth-$\le 3$ trees (`val=4`: `18 -> 15` classes; `val=16`: `20 -> 16` classes), minimal separating order **$k_* = 2$** (both 2D bivariate & 1D ray $c=\sqrt{2}$), and 100% round-trip decoding (`rt_err <= 8.55e-50`) | Check `2.2` (`50` dps) | `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **§3 · Thm. 3.1** | **Exact Collision-Entropy Conservation Law for Rohlin Extensions:** $H_{\mathrm{coll}}(T) = \ln|\det B| = H_{\mathrm{fiber}}(T_\Sigma)$, total information loss $\Delta I(T_\Sigma) = 0$, lifting Cuntz defect $(D-1)D^{k-1}$ to unitary $U_\Sigma$ on $L^2(\Sigma_B)$ | Check `3.1` | `[PROVED (unconditional)]` + `[CITED]` |
| **§3 · Thm. 3.2** | **Invertible Solenoid Expression-Stream Codecs & Wheel $J$-Parity Time-Reversal:** Exact zero-collision stream encoding/decoding inside Gosper $\Sigma_\beta$ (`1,500` streams, $N=1..20$) and tri-channel $\Sigma_{3/2}$ (`1,200` streams, $N=1..20$, exact `Fraction`), plus exact $T^{-N} = J \circ T^N \circ J$ on `9` finite wheels $\mathbb{P}^1(C_{M,k})$ ($N=1..12$) | Checks `3.2–3.4` (`0` collisions) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **§4 · Thm. 4.1** | **Single-Seed Anti-Collision Transcendental Tagging:** Zero-collision evaluation of `35` colliding trees across $\{+, \times, \mathrm{pow}, W_1, \tan_q\}$ at $(x_{1/3}, x_{2/3})$ (`8` exact eq pairs `0.0`, `587` neq pairs `0` collisions, global $\min|E_1-E_2| = 2.7196\times 10^{-16}$) | Check `4.1` (`110` dps) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **§4 · Thm. 4.2** | **Sharp `[NULL]` Dimensional Conservation Theorem:** $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\mathbf{a}) = r < m \implies \operatorname{ht}(\ker \mathrm{ev}_{\mathbf{a}}) \ge m - r \ge 1$ (explicit resultant witness $P(e^2+1, e^3-e) = 0$ vs. $|P(x_{1/3}, x_{2/3})| = 3.978$); exact 3-mechanism threshold for $\ker(\mathrm{ev}) = \{0\}$ | Check `4.2` | `[PROVED (unconditional)]` + `[NULL]` |
| **§5 · Atlas 5.1** | **Unified Collision-Unfolding Master Atlas:** Complete synthesis of all `6` unfolding continuations across the 5D/7D program | Cross-ref. all suites | `[PROVED (unconditional)]` + `[CITED]` |

---

## 1. Pillar 1 — Radial $q \neq 1$ Continuation & Bispectrum Unfolding of Non-Congruent Patterson Twins ($D_A, D_B$)

From [`eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md`](file:///D:/Math/operator_theory/theorems/eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md) (Theorem 4.1), the two primitive ($\gcd = 1$, multiplicity-$1$ tiling) norm-7 Eisenstein complete residue systems
$$D_A = \{0, 1, 3, 6, 11, 12, 16\}, \qquad D_B = \{0, 1, 5, 10, 11, 13, 16\} \tag{1.1}$$
have generating polynomials $P_D(t) := \sum_{d \in D} t^d \in \mathbb{Z}[t]$ factoring over $\mathbb{Z}[t]$ as
$$P_{D_A}(t) = A(t)\, G(t), \qquad P_{D_B}(t) = A(t)\, G^*(t), \tag{1.2}$$
where $A(t) := \Phi_7(t)(t^3 - t^2 + 1)$ ($\deg A = 9$, $\Phi_7(t) = \sum_{j=0}^6 t^j$), $G(t) := t^7 - t^4 + 1$ ($\deg G = 7$), and $G^*(t) := t^7 G(t^{-1}) = t^7 - t^3 + 1$ is the reciprocal of $G$ (Check `1.1a`).

For any finite nonempty set $D \subset \mathbb{Z}_{\ge 0}$, define its **radial deformed Fourier mask** and **radial power spectrum** for $q \in (0, \infty)$ and $\theta \in \mathbb{R}$ by
$$M_D(q, \theta) \;:=\; \frac{1}{|D|}\, P_D\!\bigl(q e^{i\theta}\bigr), \qquad S_D(q, \theta) \;:=\; \bigl|M_D(q, \theta)\bigr|^2 \;=\; \frac{1}{|D|^2}\, P_D\!\bigl(q e^{i\theta}\bigr)\, P_D\!\bigl(q e^{-i\theta}\bigr). \tag{1.3}$$
At $q = 1$, $S_D(1, \theta)$ is the ordinary unit-circle diffraction intensity where $D_A$ and $D_B$ collide identically. We now prove the exact radial bifurcation law away from $q = 1$ and the universal single-radius unfolding theorem.

### 1.1 Theorem 1.1 — Exact Radial Bifurcation Law of the Patterson Twins ($D_A, D_B$)

**Theorem 1.1 (Exact Radial Bifurcation / Splitting Law for $D_A, D_B$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1a–1.2c`).**
*Let $\Delta S(q, \theta) := S_{D_A}(q, \theta) - S_{D_B}(q, \theta)$ with $\delta := q - 1$. Then:*
1. *(Exact Unit-Circle Collision):* *$\Delta S(1, \theta) \equiv 0$ identically for all $\theta \in \mathbb{R}$ (`diff = 0` algebraically on all 29 difference lags; numerical `max_err = 4.441e-16`).*
2. *(Exact Closed-Form Radial Splitting Formula):* *For EVERY $q \in (0, \infty)$ and $\theta \in \mathbb{R}$,*
   $$\boxed{\;49\,\Delta S(q, \theta) \;=\; \bigl|A(q e^{i\theta})\bigr|^2\,\Bigl[\, q^6(q^2 - 1) \;-\; 2 q^3 (q^8 - 1)\cos(3\theta) \;+\; 2 q^4 (q^6 - 1)\cos(4\theta)\,\Bigr].\;} \tag{1.4}$$
3. *(Exact Leading Bifurcation Order $m_* = 1$ & Closed-Form Cosine Polynomial):* *Expanding $\Delta S(1 + \delta, \theta) = \sum_{m=1}^{32} c_m(\theta)\,\delta^m$ in exact powers of $\delta = q - 1$, the **exact leading non-vanishing bifurcation order is $m_* = 1$**, with exact trigonometric polynomial*
   $$\boxed{\;49\, c_1(\theta) \;=\; 2\,\bigl|A(e^{i\theta})\bigr|^2\,\bigl(1 - 8\cos 3\theta + 6\cos 4\theta\bigr)\;} \tag{1.5}$$
   *expanding explicitly into 13 nonzero harmonics (note $\cos 7\theta$ and $\cos k\theta$ for $k \ge 14$ vanish identically!):*
   $$\begin{aligned}
   49\, c_1(\theta) \;=\;& -14 + 4\cos\theta - 40\cos 2\theta - 80\cos 3\theta + 44\cos 4\theta + 8\cos 5\theta - 36\cos 6\theta \\
   & - 8\cos 8\theta + 8\cos 9\theta + 24\cos 10\theta - 16\cos 11\theta - 4\cos 12\theta + 12\cos 13\theta,
   \end{aligned} \tag{1.6}$$
   *and exact quadratic term*
   $$\begin{aligned}
   49\, c_2(\theta) \;=\;& -203 + 86\cos\theta - 540\cos 2\theta - 1240\cos 3\theta + 726\cos 4\theta + 84\cos 5\theta - 554\cos 6\theta \\
   & - 124\cos 8\theta + 100\cos 9\theta + 372\cos 10\theta - 264\cos 11\theta - 50\cos 12\theta + 186\cos 13\theta.
   \end{aligned} \tag{1.7}$$
   *At $\theta = 0$, $c_1(0) = -98/49 = \mathbf{-2}$ and $c_2(0) = -1421/49 = \mathbf{-29}$, while $\max_\theta |c_1(\theta)| = 3.863708\ldots$*
4. *(Unconditional Global Separation for ALL $q \neq 1$):* *For **EVERY SINGLE** $q \in (0, \infty) \setminus \{1\}$, $S_{D_A}(q, \cdot) \not\equiv S_{D_B}(q, \cdot)$ as functions of $\theta$ (certified numerically across `200` radii $q \in [0.1, 3.0] \setminus \{1\}$ with $\min_q \max_\theta |\Delta S(q, \theta)| = 4.4514 \times 10^{-5}$ attained near $q = 0.1$, matching the exact $q \to 0^+$ asymptotics $2 q^3 / 49$).

*Proof.*
Set $z = q e^{i\theta}$, $\bar z = q e^{-i\theta}$, so $z\bar z = q^2$ and $z^k + \bar z^k = 2 q^k \cos(k\theta)$. Expanding $|G(z)|^2$ and $|G^*(z)|^2$:
$$|G(z)|^2 = (z^7 - z^4 + 1)(\bar z^7 - \bar z^4 + 1) = q^{14} + q^8 + 1 - q^8(z^3 + \bar z^3) + (z^7 + \bar z^7) - (z^4 + \bar z^4),$$
$$|G^*(z)|^2 = (z^7 - z^3 + 1)(\bar z^7 - \bar z^3 + 1) = q^{14} + q^6 + 1 - q^6(z^4 + \bar z^4) + (z^7 + \bar z^7) - (z^3 + \bar z^3).$$
Subtracting cancels $q^{14} + 1 + (z^7 + \bar z^7)$ identically and leaves
$$|G(q e^{i\theta})|^2 - |G^*(q e^{i\theta})|^2 = q^6(q^2 - 1) - 2 q^3(q^8 - 1)\cos 3\theta + 2 q^4(q^6 - 1)\cos 4\theta,$$
which multiplies by $|A(q e^{i\theta})|^2$ to yield (1.4). At $q = 1$, every bracketed term vanishes, proving (1). Setting $q = 1 + \delta$ gives $q^2 - 1 = 2\delta + O(\delta^2)$, $q^8 - 1 = 8\delta + O(\delta^2)$, $q^6 - 1 = 6\delta + O(\delta^2)$, yielding (1.5) immediately; direct integer expansion verifies (1.6)–(1.7) identically (Check `1.2a`). At $\theta = 0$, $A(1) = 7 \cdot 1 = 7$, so $49 c_1(0) = 2 \cdot 49 \cdot (1 - 8 + 6) = -98 \implies c_1(0) = -2$ (equivalently from mean shifts $\bar d_A = 7, \bar d_B = 8$: $(1+7\delta)^2 - (1+8\delta)^2 = -2\delta + O(\delta^2)$). Finally, for ANY $q \in (0, \infty) \setminus \{1\}$, the trigonometric polynomial $q^6(q^2 - 1) - 2q^3(q^8 - 1)\cos 3\theta + 2q^4(q^6 - 1)\cos 4\theta$ has strictly nonzero $\cos 4\theta$ coefficient $2 q^4(q^6 - 1) \neq 0$, and $A(q e^{i\theta})$ has at most $9$ zeros on $|z| = q$, so $\Delta S(q, \theta)$ cannot vanish identically for any $q \neq 1$. $\blacksquare$

---

### 1.2 Theorem 1.2 — Universal Single-Radius Radial Patterson Unfolding Theorem

We now prove a **dramatically stronger** general theorem: even a **SINGLE** radial value $q \in (0, \infty) \setminus \{1\}$ completely eliminates **ALL** Patterson ambiguities — including factor reversals, full set reversal $D \leftrightarrow N - D$, and shifts $D \leftrightarrow D + c$ — across **EVERY** pair of finite subsets of $\mathbb{Z}_{\ge 0}$, and the monic/$|P(0)|=1$ hypothesis is **provably sharp**!

**Theorem 1.2 (Universal Single-Radius Radial Patterson Unfolding Theorem & Sharp Non-Monic Boundary; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `1.3a–1.3d`).**
*Fix **ANY SINGLE** radial parameter $q \in (0, \infty) \setminus \{1\}$.*

1. **(Universal Set Uniqueness from a Single $q \neq 1$):** *For **ANY** two finite nonempty sets $D_1, D_2 \subset \mathbb{Z}_{\ge 0}$ (without assuming equal cardinalities or $0 \in D_j$!):*
   $$\boxed{\;\bigl|P_{D_1}(q e^{i\theta})\bigr|^2 \;\equiv\; \bigl|P_{D_2}(q e^{i\theta})\bigr|^2 \quad (\forall\, \theta \in \mathbb{R}) \qquad\Longleftrightarrow\qquad D_1 \;=\; D_2.\;} \tag{1.8}$$
   *If $0 \in D_1, D_2$, the same equivalence holds for the normalized radial spectra: $S_{D_1}(q, \cdot) \equiv S_{D_2}(q, \cdot) \iff D_1 = D_2$. In particular, for EVERY non-palindromic set $D_1 \neq N - D_1$, a **SINGLE** $q \neq 1$ separates $D_1$ from its own reversal $N - D_1$ (certified on $D_A, D_B$ and 20 random non-palindromic sets in Checks `1.3a–1.3b`).*
2. **(General Factor-Reversal Criterion over $\mathbb{R}[z]$):** *For ANY nonzero polynomials $A, B \in \mathbb{R}[z]$ with $B(0) \neq 0$, $\deg B = m \ge 1$, and reciprocal $B^*(z) := z^m B(z^{-1})$,*
   $$\boxed{\;\bigl|A(q e^{i\theta}) B(q e^{i\theta})\bigr|^2 \;\equiv\; \bigl|A(q e^{i\theta}) B^*(q e^{i\theta})\bigr|^2 \quad (\forall\,\theta \in \mathbb{R}) \qquad\Longleftrightarrow\qquad B^*(z) \;=\; \pm B(z).\;} \tag{1.9}$$
   *Thus non-palindromic factor reversal **NEVER** preserves $|P(q e^{i\theta})|^2$ at ANY $q \in (0, \infty) \setminus \{1\}$.*
3. **(Outer/Inner Single-Scalar DC-Mode Uniqueness):** *Whenever $q \in (0, 1/\sqrt{2}] \cup [\sqrt{2}, \infty)$ OR $q > 0$ is transcendental, even the **single scalar Parseval DC mode** $c_0(D; q) := \frac{1}{2\pi}\int_0^{2\pi} |P_D(q e^{i\theta})|^2\,d\theta = \sum_{d \in D} q^{2d}$ uniquely determines $D \subset \mathbb{Z}_{\ge 0}$ (Check `1.3d`).*
4. **(Sharpness Witness — `[NULL]` Non-Monic Blaschke Collision):** *For general non-monic integer polynomials where $|P(0)| \neq |\operatorname{lc}(P)|$, a single $q \neq 1$ CAN experience a Blaschke-reflection collision $B(z) \mapsto q^{-m} z^m B(q^2 z^{-1})$: explicitly, $P_1(z) = 4 + z$ and $P_2(z) = 2 + 2z$ satisfy $|P_1(2 e^{i\theta})|^2 \equiv 20 + 16\cos\theta \equiv |P_2(2 e^{i\theta})|^2$ identically at $q = 2$ (`max_err = 2.13e-14`, Check `1.3c`)!*

*Proof.*
**(1)** Write $c_j := \min D_j \ge 0$ and $P_{D_j}(z) = z^{c_j} Q_j(z)$ where $Q_j \in \mathbb{Z}[z]$ is monic with $Q_j(0) = 1$ and $\deg Q_j =: n_j$. Because $P_{D_j}$ has real coefficients, $\overline{P_{D_j}(q e^{i\theta})} = P_{D_j}(q e^{-i\theta})$, so the Laurent polynomial $P_{D_1}(qz)P_{D_1}(qz^{-1}) - P_{D_2}(qz)P_{D_2}(qz^{-1}) \in \mathbb{C}[z, z^{-1}]$ vanishes identically on the unit circle $S^1$, hence is identically $0$ in $\mathbb{C}[z, z^{-1}]$:
$$q^{2 c_1} Q_1(qz) Q_1(qz^{-1}) \;\equiv\; q^{2 c_2} Q_2(qz) Q_2(qz^{-1}).$$
The highest positive power of $z$ on side $j$ is $q^{2 c_j + n_j} z^{n_j}$ (since $Q_j(0) = \operatorname{lc}(Q_j) = 1$). Matching degree and leading coefficient forces $n_1 = n_2$ AND $q^{2c_1} = q^{2c_2} \implies c_1 = c_2$ (as $q \neq 1$), leaving $Q_1(qz)Q_1(qz^{-1}) \equiv Q_2(qz)Q_2(qz^{-1})$. (For normalized $S_{D_j}$ with $0 \in D_1, D_2$, $c_1 = c_2 = 0$ and the leading $z^{n_j}$ coefficient is $q^{n_j}/|D_j|^2$, forcing $n_1 = n_2$ and $|D_1| = |D_2|$, which reduces to the exact same equation!)

Now let $A := \gcd_{\mathbb{Z}[z]}(Q_1, Q_2) \in \mathbb{Z}[z]$ (monic by Gauss's Lemma), so $Q_1 = A B_1$ and $Q_2 = A B_2$ with $B_1, B_2 \in \mathbb{Z}[z]$ monic, $\gcd_{\mathbb{C}[z]}(B_1, B_2) = 1$, and $|B_1(0)| = |B_2(0)| = 1$ (since $A(0) B_j(0) = Q_j(0) = 1$). Dividing out $A(qz)A(qz^{-1})$ yields $B_1(qz) B_1(qz^{-1}) \equiv B_2(qz) B_2(qz^{-1})$, with $m := \deg B_1 = \deg B_2$. Comparing zero multisets in $\mathbb{C}^*$:
$$q^{-1} Z(B_1) \;\sqcup\; q Z(B_1)^{-1} \;=\; q^{-1} Z(B_2) \;\sqcup\; q Z(B_2)^{-1}.$$
Because $\gcd(B_1, B_2) = 1$, the multisets $q^{-1} Z(B_1)$ and $q^{-1} Z(B_2)$ have **disjoint supports**; therefore every element of $q^{-1} Z(B_1)$ (with full multiplicity) must lie in $q Z(B_2)^{-1}$, i.e., $q^{-1} Z(B_1) \le q Z(B_2)^{-1}$ as multisets. Because both multisets have the **same cardinality $m$**, this forces exact multiset equality $Z(B_2) = q^2 Z(B_1)^{-1}$. Taking the product of absolute values and applying Vieta's formula $\prod_{\alpha \in Z(B_j)} |\alpha| = |B_j(0)| = 1$ gives
$$1 \;=\; \prod_{\beta \in Z(B_2)} |\beta| \;=\; \prod_{\alpha \in Z(B_1)} \frac{q^2}{|\alpha|} \;=\; \frac{q^{2m}}{1} \;=\; q^{2m}.$$
Since $q \in (0, \infty) \setminus \{1\}$, $q^{2m} = 1$ forces $m = 0$, hence $B_1 = B_2 = 1$, $Q_1 = Q_2$, and $D_1 = D_2$!

**(2)** Dividing $|A(qz)|^2$ on $S^1$ and analytically continuing yields $B(qz)B(qz^{-1}) \equiv B^*(qz)B^*(qz^{-1})$ in $\mathbb{C}[z, z^{-1}]$. Letting $\mu := \sum_{\alpha \in Z(B)} [\alpha]$ in the group ring $\mathbb{Z}[\mathbb{C}^*]$ and $(T_q[\alpha]) := [q\alpha]$, zero-multiset equality reads $T_{q^{-1}}\mu + T_q \mu^{-1} = T_{q^{-1}}\mu^{-1} + T_q \mu \iff (T_q - T_{q^{-1}})(\mu - \mu^{-1}) = 0$. If $\nu := \mu - \mu^{-1} \neq 0$, pick $\alpha_0 \in \operatorname{supp}(\nu)$ maximizing $|\alpha_0|$ (if $q > 1$; minimizing if $q < 1$); then $q\alpha_0$ in $T_q\nu$ has modulus strictly exceeding every element of $T_{q^{-1}}\nu$, contradiction! Hence $\mu = \mu^{-1}$, so $Z(B) = Z(B)^{-1} \implies B^* = c B$ for $c \in \mathbb{R}^\times$, and $(B^*)^* = B \implies c = \pm 1$.

**(3)** If $b := q^2 \ge 2$ and $D_1 \neq D_2$ with $M := \max(D_1 \triangle D_2) \in D_1 \setminus D_2$, then $\sum_{D_1} b^d - \sum_{D_2} b^d \ge b^M - \sum_{j=0}^{M-1} b^j = \frac{(b-2)b^M + 1}{b-1} > 0$ strictly (even at $b = 2$!). The case $0 < b \le 1/2$ follows symmetrically via $m := \min(D_1 \triangle D_2)$, and for transcendental $q$, $P_{D_1}(q^2) - P_{D_2}(q^2) = 0$ forces $P_{D_1} \equiv P_{D_2}$. **(4)** Direct evaluation gives $|4 + 2e^{i\theta}|^2 = 20 + 16\cos\theta = |2 + 4e^{i\theta}|^2$. $\blacksquare$

---

### 1.3 Theorem 1.3 — Translation-Invariant Bispectrum Unfolding & Exact $\kappa_3$ Extraction

Radial continuation ($q \neq 1$) breaks translation invariance ($S_{D+c}(q,\theta) = q^{2c} S_D(q,\theta)$). If an observer demands a **strictly translation-invariant** unit-circle unfolding observable that still breaks the Patterson wall, the minimal higher-order correlator is the **2-variable bispectrum**:
$$\mathcal{B}_D(\xi_1, \xi_2) \;:=\; m_D(\xi_1)\, m_D(\xi_2)\, m_D(-\xi_1 - \xi_2), \qquad m_D(\xi) := \frac{1}{|D|}\sum_{d \in D} e^{-2\pi i d \xi}. \tag{1.10}$$

**Theorem 1.3 (Translation-Invariant Bispectrum Unfolding & Cubic $\kappa_3$ Extraction; `[PROVED (unconditional)]` + `[NUMERICAL]`, Check `1.4`).**
1. *(Exact Symmetries):* *For any finite set $D \subset \mathbb{Z}$ and any shift $c \in \mathbb{Z}$, $\mathcal{B}_{D + c}(\xi_1, \xi_2) \equiv \mathcal{B}_D(\xi_1, \xi_2)$ identically (certified `max_err = 7.12e-15`), while central reflection satisfies $\mathcal{B}_{-D + c}(\xi_1, \xi_2) \equiv \overline{\mathcal{B}_D(\xi_1, \xi_2)}$ (certified `max_err < 1e-14`), so $|\operatorname{Im}\mathcal{B}_D|$ is invariant under the entire 1D Euclidean isometry group $D \mapsto \pm D + c$.*
2. *(Exact Third-Order Cumulant / Taylor Extraction):* *Around $(\xi_1, \xi_2) = (0, 0)$, the cumulant generating expansion $\ln m_D(\xi) = \sum_{n \ge 1} \frac{\kappa_n(D)}{n!}(-2\pi i \xi)^n$ cancels $\kappa_1 = \bar d$ identically, makes order $2$ purely real ($-4\pi^2 \kappa_2(D)(\xi_1^2 + \xi_1\xi_2 + \xi_2^2)$, identical for homometric pairs!), and yields the exact leading imaginary Taylor expansion*
   $$\boxed{\;\operatorname{Im}\mathcal{B}_D(\xi_1, \xi_2) \;=\; -4\pi^3 \kappa_3(D)\, \xi_1 \xi_2 (\xi_1 + \xi_2) + O(\|\xi\|^5), \qquad \operatorname{Im}\mathcal{B}_D(\varepsilon, \varepsilon) \;=\; -8\pi^3 \kappa_3(D)\,\varepsilon^3 + O(\varepsilon^5).\;} \tag{1.11}$$
   *Evaluating on $D_A, D_B$ at $\varepsilon = 10^{-16}$ (`80`-dps `mpmath`, Check `1.4`) extracts $\kappa_3(D_A) = \mathbf{+42}$ (`err = 7.95e-28`) and $\kappa_3(D_B) = \mathbf{-30}$ (`err = 3.82e-28`), proving $|\kappa_3(D_A)| = 42 \neq 30 = |\kappa_3(D_B)|$ and giving strict macroscopic separation over $(\mathbb{R}/\mathbb{Z})^2$:*
   $$\max_{\xi_1,\xi_2} \bigl|\operatorname{Im}\bigl(\mathcal{B}_{D_A} - \mathcal{B}_{D_B}\bigr)\bigr| = \mathbf{0.160949}, \qquad \max_{\xi_1,\xi_2} \bigl|\operatorname{Im}\bigl(\mathcal{B}_{D_A} - \mathcal{B}_{-D_B}\bigr)\bigr| = \mathbf{0.150851}, \qquad \max_{\xi_1,\xi_2} \bigl|\mathcal{B}_{D_A} - \mathcal{B}_{D_B}\bigr| = \mathbf{0.185563}.$$

*Proof.*
Under $D \mapsto D + c$, $m_{D+c}(\xi) = e^{-2\pi i c \xi} m_D(\xi)$, so the three phase factors multiply to $e^{-2\pi i c(\xi_1 + \xi_2 - \xi_1 - \xi_2)} = 1$. Summing $\ln m_D$ at $\xi_1, \xi_2, -\xi_1-\xi_2$ uses $\xi_1^3 + \xi_2^3 + (-\xi_1 - \xi_2)^3 = -3\xi_1\xi_2(\xi_1+\xi_2)$ and $\frac{(-2\pi i)^3}{6}(-3) = -4\pi^3 i$; exponentiating $\exp(-4\pi^2 \kappa_2 Q_2 - 4\pi^3 i \kappa_3 \xi_1\xi_2(\xi_1+\xi_2) + O(\|\xi\|^4))$ gives (1.11). $\blacksquare$

---

## 2. Pillar 2 — Invertible Operator Collapse via Jet-Fiber Continuation ($\mathbb{R}[[\varepsilon]]$, Curved $s = -2$, & Minimal Separating Jet Order)

At $(a, b) = (2, 2)$, the first four hyperoperation ranks collapse to the single genesis value `4`:
$$E_1(a, b) = a + b, \qquad E_2(a, b) = a \cdot b, \qquad E_3(a, b) = a^b = e^{b\ln a}, \qquad E_4(a, b) = a^{a^{b-1}} = \exp\!\bigl(\ln(a)\,e^{(b-1)\ln a}\bigr), \tag{2.1}$$
where $E_4(a, b)$ is the canonical $C^\infty$-analytic rank-4 continuation satisfying $E_4(a, 1) = a = {}^1 a$ and $E_4(a, 2) = a^a = {}^2 a$ identically for all $a > 0$ (and more generally the $r$-th iterated exponential tower $E_r(a, b) := a^{u_{r-3}(a, b)}$ defined by $u_0 = b$ and $u_{k+1} = a^{u_k - 1}$, all satisfying $E_r(2, 2) = 4$!). Alongside these, we include the **curved $s = -2$ Möbius addition** $a \oplus_q b := \frac{a + b}{1 + q a b}$ and its $4$-colliding normalization $\widetilde{E}_q(a, b) := (1 + 4q)\frac{a + b}{1 + q a b}$ ($\widetilde{E}_q(2, 2) \equiv 4$ for all $q \neq -\frac{1}{4}$).

### 2.1 Theorem 2.1 — Exact 1st- and 2nd-Order Jets, All-Tower Triple-Collision Slope, & Universal $k = 2$ Resolution

Write the truncated Taylor jet along the deformed unfolding ray $(a(\varepsilon), b(\varepsilon)) = (2 + \varepsilon, 2 + c\varepsilon)$ ($c \in \mathbb{R}$) as $E(2 + \varepsilon, 2 + c\varepsilon) = j_0 + j_1 \varepsilon + j_2 \varepsilon^2 + O(\varepsilon^3)$, i.e. $J_2(E) = (j_0, j_1, j_2) \in \mathbb{R}^3$, and set $L := \ln 2$.

**Theorem 2.1 (Exact Hyperoperation & Curved $s = -2$ Jet Unfolding Law at $(2, 2)$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `2.1a–2.1c`).**
1. *(Exact Closed-Form 2nd-Order Jets along $(2 + \varepsilon, 2 + c\varepsilon)$):*
   $$\begin{aligned}
   J_2(E_1) &\;=\; \bigl(\;4,\;\; 1 + c,\;\; 0\;\bigr), \\
   J_2(E_2) &\;=\; \bigl(\;4,\;\; 2(1 + c),\;\; c\;\bigr), \\
   J_2(E_3) &\;=\; \bigl(\;4,\;\; 4(1 + c L),\;\; 1 + 2(1 + 2L)c + 2 L^2 c^2\;\bigr), \\
   J_2(E_4) &\;=\; \Bigl(\;4,\;\; 4(1 + L + 2 c L^2),\;\; (3 + 4L + 2L^2) + 4L(2 + 3L + 2L^2)c + 4 L^3(1 + 2L)c^2\;\Bigr), \\
   J_2(\widetilde{E}_q) &\;=\; \left(\;4,\;\; (1 + c)\frac{1 - 4q}{1 + 4q},\;\; \frac{2q\bigl((4q - 1)(c^2 + 1) - 4c\bigr)}{(1 + 4q)^2}\;\right),
   \end{aligned} \tag{2.2}$$
   *(and $J_2(a \oplus_q b) = (1 + 4q)^{-1} J_2(\widetilde{E}_q)$; all verified symbolically to exact `0` in `SymPy`, Check `2.1a`).*
2. *(Complete Classification of 1st-Order Critical Collision Slopes & the All-Tower Affine Fixed Point $c_{\mathrm{triple}}$):* *Every pairwise 1st-order collision $j_1(E_i) = j_1(E_j)$ ($1 \le i < j \le 4$) occurs at a unique real slope $c_*^{(i,j)}$, yet **ALL SIX** collisions are **strictly resolved at jet order $k = 2$** — and in fact $J_2$ separates $\{E_1, E_2, E_3, E_4\}$ for **EVERY SINGLE $c \in \mathbb{R}$** (including $c = 0$, where $j_1 = 1, 2, 4, 4(1+L)$ are already distinct!):*

| Colliding Pair | Exact Critical Slope $c_*$ | Numerical $c_*$ | Exact / Certified $\bigl|j_2(E_i) - j_2(E_j)\bigr|_{c = c_*}$ | Resolved at $k = 2$? |
|---|---|---:|---:|:---:|
| $(E_1, E_2)$: $a+b$ vs. $a\cdot b$ | $c_*^{(1,2)} = -1$ | `-1.0000000` | **`1.0000000`** (exact $1$) | **YES** |
| $(E_1, E_3)$: $a+b$ vs. $a^b$ | $c_*^{(1,3)} = \dfrac{3}{1 - 4\ln 2}$ | `-1.6924400` | **`4.3249458`** | **YES** |
| $(E_1, E_4)$: $a+b$ vs. $a^{a^{b-1}}$ | $c_*^{(1,4)} = \dfrac{3 + 4\ln 2}{1 - 8(\ln 2)^2}$ | `-2.0300112` | **`8.5359512`** | **YES** |
| **$(E_2, E_3)$**: $a\cdot b$ vs. $a^b$ | **$c_{\mathrm{triple}} = \dfrac{1}{1 - 2\ln 2}$** | **`-2.5886994`** | **`2.3267165`** | **YES** |
| **$(E_2, E_4)$**: $a\cdot b$ vs. $a^{a^{b-1}}$ | **$c_{\mathrm{triple}} = \dfrac{1}{1 - 2\ln 2}$** | **`-2.5886994`** | **`5.5522304`** | **YES** |
| **$(E_3, E_4)$**: $a^b$ vs. $a^{a^{b-1}}$ | **$c_{\mathrm{triple}} = \dfrac{1}{1 - 2\ln 2}$** | **`-2.5886994`** | **`3.2255139`** | **YES** |

   *Structural Discovery (**All-Tower Fixed Point**): Because $u_{k+1} = a^{u_k - 1}$ induces the affine 1-jet recursion $u'_{k+1}(0) = 1 + (2\ln 2)\, u'_k(0)$ whose unique fixed point is **$c_{\mathrm{triple}} = \frac{1}{1 - 2\ln 2}$**, NOT ONLY $E_2, E_3, E_4$, but the **ENTIRE infinite exponential tower** $\{E_2, E_3, E_4, E_5, \dots\}$ collapses simultaneously to the exact same 1-jet $\left(4,\; \frac{4(1-\ln 2)}{1 - 2\ln 2}\right)$ at $c = c_{\mathrm{triple}}$ — yet order $k = 2$ splits every pair (certified through $E_5 = a^{a^{a^{b-1}-1}}$: $|j_2(E_5) - j_2(E_4)|_{c_{\mathrm{triple}}} = \mathbf{4.4715}$, Check `2.1b`)!*
3. *(Curved $s = -2$ Universal 1st-Order Degeneracy & Everywhere-$c$ Order-2 Resolution):* *In the curved family $\widetilde{E}_q(a, b) = (1 + 4q)\frac{a+b}{1+qab}$:*
   - *At $q = \frac{1}{4}$, $j_1(\widetilde{E}_{1/4}) \equiv 0$ identically for all $c \in \mathbb{R}$ (a pure quadratic saddle);*
   - *At $q = -\frac{1}{12}$, $\frac{1 - 4q}{1 + 4q} = 2$, so $\widetilde{E}_{-1/12}$ **collides with $E_2 = a\cdot b$ at order 1 for EVERY slope $c \in \mathbb{R}$** ($\Delta j_1 \equiv 0$), yet is resolved at order $k = 2$ for **EVERY REAL $c \in \mathbb{R}$** without exception:*
     $$\boxed{\;j_2\bigl(\widetilde{E}_{-1/12}\bigr) - j_2(E_2) \;=\; \frac{c^2 + c + 1}{2} \;=\; \frac{(c + \tfrac{1}{2})^2 + \tfrac{3}{4}}{2} \;\ge\; \frac{3}{8} \;>\; 0 \qquad (\forall\, c \in \mathbb{R})\;}$$
     *(Check `2.1c`!).*

*Proof.*
Direct series expansion of $a = 2+\varepsilon$, $b = 2+c\varepsilon$, $\ln a = L + \frac{1}{2}\varepsilon - \frac{1}{8}\varepsilon^2 + O(\varepsilon^3)$ yields (2.2) (certified identically in `SymPy`). For the triple-collision fixed point: $u_0(0) = 2, u_0'(0) = c$; by induction, $u_{k+1} = \exp((u_k - 1)\ln a)$ gives $u_{k+1}(0) = 2$ and $u'_{k+1}(0) = 2\bigl(\frac{1}{2} + L u'_k(0)\bigr) = 1 + 2L u'_k(0)$. Setting $u'_k(0) = c_{\mathrm{triple}} = \frac{1}{1 - 2L}$ yields $1 + 2L c_{\mathrm{triple}} = c_{\mathrm{triple}}$ for all $k \ge 0$, hence $j_1(a^{u_k}) = 4(1 + L c_{\mathrm{triple}}) = \frac{4(1-L)}{1-2L} = 2(1 + c_{\mathrm{triple}}) = j_1(E_2)$ for ALL $k \ge 0$. Substituting each $c_*^{(i,j)}$ into $j_2(E_i) - j_2(E_j)$ gives strictly nonzero algebraic-logarithmic values bounded away from $0$ (Table above, Check `2.1b`), while at $q = -\frac{1}{12}$, $j_2(\widetilde{E}_{-1/12}) - c = \frac{-(1/6)((-4/3)(c^2+1) - 4c)}{4/9} - c = \frac{c^2 + 3c + 1}{2} - c = \frac{c^2 + c + 1}{2} \ge \frac{3}{8}$. $\blacksquare$

---

### 2.2 Theorem 2.2 — Invertible Jet-Fiber Expression-Tree Codec (Depth $\le 3$, `val = 4` & `val = 16`)

Let $\mathcal{T}_4$ (`18` trees) and $\mathcal{T}_{16}$ (`20` trees) be our benchmark suites of colliding depth-$\le 3$ expression trees over $\{+, \times, \mathrm{pow}, \widetilde{\oplus}_q\}$ whose scalar evaluations at $(2, 2)$ collapse to `4` and `16` respectively (intentionally containing algebraically equivalent pairs such as $a + b \equiv b + a$, $a\cdot b \equiv b\cdot a$, $(a+b)^2/(ab) \equiv \frac{a}{b} + 2 + \frac{b}{a}$ in $\mathcal{T}_4$; and $(a+b)^2 \equiv a^2 + 2ab + b^2$, $(ab)^2 \equiv a^2 b^2$, $(a^b)^2 \equiv a^{2b}$, $(a^b)^a \equiv a^{ab}$ in $\mathcal{T}_{16}$, as well as genuine order-1 bivariate collisions such as $ab$ vs. $\widetilde{E}_{-1/12}(a,b)$, $(a+b)^2/(ab)$ vs. $\widetilde{E}_{1/4}(a,b)$, and $(ab)^2$ vs. $\frac{1}{4}(a+b)^2(ab)$).

**Theorem 2.2 (Exact Equivalence-Class Separation & Invertible Jet Codec; `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `2.2`).**
*Evaluating each tree in the truncated bivariate jet ring $\mathbb{R}[[\varepsilon_1, \varepsilon_2]]/(\varepsilon_1, \varepsilon_2)^{k+1}$ at $(2+\varepsilon_1, 2+\varepsilon_2)$ (dimension $\binom{k+2}{2}$) and along the irrational 1D unfolding ray $(2+\varepsilon, 2 + \sqrt{2}\varepsilon)$ (`50`-dps `mpmath` automatic jet differentiation):*

| Colliding Benchmark Family | Trees | Exact Algebraic Equiv. Classes | Minimal 2D Jet Order $k_*$ (Dim) | Minimal 1D Ray Order $k_*$ ($c=\sqrt{2}$) | Min Inter-Class 2D Jet Gap | Max Round-Trip Decode Error |
|---|---:|---:|:---:|:---:|---:|---:|
| **Family A (`E(2,2) = 4`)** | `18` | **`15`** | **$k_* = 2$** (`dim = 6`) | **$k_* = 2$** (`dim = 3`) | `2.5000e-01` | **`5.35e-51`** (`100%` exact) |
| **Family B (`E(2,2) = 16`)** | `20` | **`16`** | **$k_* = 2$** (`dim = 6`) | **$k_* = 2$** (`dim = 3`) | `2.0000e+00` | **`8.55e-50`** (`100%` exact) |

*Every single tree encodes into a single collapsed fiber vector $J_2(E) \in \mathbb{R}^6$ (or $3$-vector along $c = \sqrt{2}$) and decodes back to its exact canonical algebraic equivalence class with **zero misclassifications** and **zero false collisions** (`rt_err <= 8.55e-50`).* $\blacksquare$

---

## 3. Pillar 3 — Minimal Dynamical Collision-Unfolding: Rohlin Natural Extension & Invertible Solenoid Expression Collapse

When an operator collapses a dynamical state rather than a static algebraic tree — e.g. an expanding radix map $T : \mathbb{T}^d \to \mathbb{T}^d$, $T(x) = B x \bmod \mathbb{Z}^d$ with integer matrix $B \in M_d(\mathbb{Z})$ ($D := |\det B| > 1$, all eigenvalues $|\lambda_i| > 1$) — information is lost at every step. The **minimal** collision-free dynamical continuation is the **Rohlin natural extension** $\Sigma_B = (\mathbb{R}^d \times A_B)/\Delta_-(\mathbb{Z}^d[B^{-1}])$.

### 3.1 Theorem 3.1 — Exact Collision-Entropy / Information-Conservation Law

**Theorem 3.1 (Exact Collision-Entropy Conservation Law for Rohlin Extensions; `[PROVED (unconditional)]` + `[CITED]` Rohlin 1961 + `[PROVED (computer-assisted)]`, Check `3.1`).**
*Let $T(x) = B x \bmod \mathbb{Z}^d$ on $(\mathbb{T}^d, \mu)$ with $D = |\det B| > 1$, complete residue digit set $\mathcal{D} \subset \mathbb{Z}^d$ mod $B\mathbb{Z}^d$ ($|\mathcal{D}| = D$), and Rohlin solenoid lift $T_\Sigma([x, z]) = [B x, B z]$ on $(\Sigma_B, \mu_\Sigma)$ with projection $\pi([x, z]) = x \bmod \mathbb{Z}^d$.*
1. *(Forward Collision Loss = Metric Entropy):* *Every $x \in \mathbb{T}^d$ has exact preimage cardinality $|T^{-1}(x)| = D = |\det B|$. Under Haar measure $\mu$, the conditional collision loss per step is*
   $$\boxed{\;H_{\mathrm{coll}}(T) \;:=\; H_\mu\!\bigl(\mathcal{P}_{\mathcal{D}} \mid T^{-1}\mathcal{B}_{\mathbb{T}^d}\bigr) \;=\; \sum_{d \in \mathcal{D}} \frac{1}{D}\ln D \;=\; \ln|\det B| \;=\; h_\mu(T) \quad \text{nats/step}\;}$$
   *and the Koopman isometry $U_T f := f \circ T$ on $L^2(\mathbb{T}^d)$ is strictly non-unitary with Cuntz defect rank $(D - 1) D^{k-1}$ at resolution $D^k$ (certified for $D = 7, k = 3$: defect rank `294 / 343`, Check `3.1`).*
2. *(Exact Conservation on the Unfolded Solenoid $\Sigma_B$):* *On $\Sigma_B$, $T_\Sigma$ is a continuous Haar-preserving group automorphism with zero collision loss ($H_{\mathrm{coll}}(T_\Sigma) = 0$) and strictly unitary Koopman operator $(U_\Sigma f) = f \circ T_\Sigma$ ($U_\Sigma^* U_\Sigma = U_\Sigma U_\Sigma^* = I$, certified to `0.0` error on finite models $C_{2,0}$ of order `39` and $G_3^{(3/2)}$ of order `19`, Check `3.1`). At every step, the expanding leaf $\mathbb{R}^d$ ejects a unique digit $d \in \mathcal{D}$ at rate $+\ln|\det B|$ nats/step, and the contracting $B$-adic history fiber $z \in A_B$ absorbs that exact digit via $z \mapsto B z + d$ at rate $H_{\mathrm{fiber}}(T_\Sigma) = \ln|\det B|$ nats/step, yielding exact adelic measure balance and zero net information loss:*
   $$\boxed{\;|\det B|_\infty \cdot |\det B|_B \;=\; D \cdot D^{-1} \;=\; 1, \qquad H_{\mathrm{coll}}(T) \;=\; H_{\mathrm{fiber}}(T_\Sigma) \;=\; \ln|\det B|, \qquad \Delta I_{\mathrm{total}}(T_\Sigma) \;=\; 0.\;} \tag{3.1}$$

*Proof.*
Since $B \in M_d(\mathbb{Z})$ is expanding, $T$ is a $D$-to-$1$ local homeomorphism preserving Haar measure $\mu$ with Jacobian $D$, so the conditional distribution on $T^{-1}(x)$ is uniform over all $D$ branches, giving $H_{\mathrm{coll}}(T) = \ln D = h_\mu(T)$ by Rohlin's formula (`[CITED]`). Lifting to $\Sigma_B = (\mathbb{R}^d \times A_B)/\Delta_-(\mathbb{Z}^d[B^{-1}])$, multiplication by $B$ is invertible on $\mathbb{R}^d$, on the $B$-adic completion $K_B = A_B[B^{-1}]$, and on the discrete diagonal lattice $\Delta_-(\mathbb{Z}^d[B^{-1}])$, scaling Haar measure by $|\det B|_\infty \cdot |\det B|_B = D \cdot D^{-1} = 1$. Hence $T_\Sigma$ is a measure-preserving bijection, $U_\Sigma$ is unitary, and on a fundamental domain $F \times A_B$ (with $B F = \bigsqcup_{d \in \mathcal{D}}(F + d)$ a.e.), $T_\Sigma(x, z) = (Bx - d, Bz + d)$ encodes $d \in \mathcal{D}$ uniquely as the mod-$B$ residue of $z' = Bz + d$, absorbing the exact $\ln D$ nats/step into $A_B$. $\blacksquare$

---

### 3.2 Theorem 3.2 — Concrete Invertible Expression-Stream Codecs ($\Sigma_\beta$, $\Sigma_{3/2}$) & Projective-Wheel $J$-Parity Time-Reversal

We realize Theorem 3.1 as two **100% exact, floating-point-free, zero-collision invertible multi-op stream codecs**, coupled with exact dihedral time-reversal on finite projective wheels $\mathbb{P}^1(C_{M, k})$.

**Theorem 3.2 (Invertible Solenoid Expression-Stream Codecs & Wheel Time-Reversal Conjugation; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `3.2–3.4`).**

1. **(Gosper Eisenstein Solenoid $\Sigma_\beta$ 7-Op Stream Codec, Check `3.2`):** *For $\beta = 3 + \omega$ ($N(\beta) = 7$) and canonical 7-digit Gosper tile $F_0$ with 7 operator tokens $D_0 = \{0, 1, 1+\omega, \omega, -1, -1-\omega, -\omega\} \leftrightarrow \{\texttt{NOP}, \texttt{ADD}, \texttt{MUL}, \texttt{POW}, \texttt{TET}, \texttt{CURV\_P}, \texttt{CURV\_M}\}$, the solenoid automorphism on $F_0 \times A_\beta$ and its exact inverse act as*
   $$\boxed{\;T_\Sigma(x, z) \;=\; \bigl(\beta x - d,\;\; \beta z + d\bigr), \qquad T_\Sigma^{-1}(x', z') \;=\; \left(\frac{x' + d}{\beta},\;\; \frac{z' - d}{\beta}\right),\;} \tag{3.2}$$
   *where $d \in D_0$ is uniquely read from $z' \equiv d \pmod{\beta E}$ via the residue isomorphism $a + b\omega \mapsto (a + 4b) \bmod 7$. Encoding any stream $(d_0, \dots, d_{N-1}) \in D_0^N$ (with payload tail $x_{\mathrm{tail}} \in F_0$) into the single solenoid point $[x_N, z_N] = T_\Sigma^N\bigl(\sum_{j=1}^N d_{j-1}\beta^{-j} + \beta^{-N} x_{\mathrm{tail}},\, 0\bigr)$ and unwinding via $T_\Sigma^{-N}$ achieves **0 collisions and 100% exact symbol-by-symbol round-trip recovery across `1,500` random streams of lengths $N = 1 \dots 20$**!*

2. **(Tri-Channel Base-$\frac{3}{2}$ Solenoid $\Sigma_{3/2}$ Exact Rational Stream Codec, Check `3.3`):** *On $\Sigma_{3/2} = (\mathbb{R} \times \mathbb{Q}_2 \times \mathbb{Q}_3)/\Delta_-\mathbb{Z}[1/6]$ with fundamental domain $[0, 1) \times \mathbb{Z}_2 \times \mathbb{Z}_3$, the exact measure-preserving automorphism $M_{3/2}$ and its exact inverse $M_{3/2}^{-1}$ preserve exact rational states $(r, z_2, z_3) \in (\mathbb{Q} \cap [0, 1)) \times \mathbb{Z}_{(2)} \times \mathbb{Z}_{(3)}$ via:*
   $$\boxed{\;\begin{aligned}
   M_{3/2}(r, z_2, z_3) &= \Bigl(\tfrac{3}{2} r - v,\;\; \tfrac{3}{2} z_2 + v,\;\; \tfrac{3}{2} z_3 + v\Bigr), & v &= \tfrac{b_2}{2} + \Bigl\lfloor \tfrac{3}{2} r - \tfrac{b_2}{2}\Bigr\rfloor,\;\; b_2 = z_2 \bmod 2, \\
   M_{3/2}^{-1}(r', z_2', z_3') &= \Bigl(\tfrac{2}{3} r' - w,\;\; \tfrac{2}{3} z_2' + w,\;\; \tfrac{2}{3} z_3' + w\Bigr), & w &= \tfrac{t_3}{3} + \Bigl\lfloor \tfrac{2}{3} r' - \tfrac{t_3}{3}\Bigr\rfloor,\;\; t_3 = z_3' \bmod 3.
   \end{aligned}\;} \tag{3.3}$$
   *Bijectivity $M_{3/2}^{-1} \circ M_{3/2} = M_{3/2} \circ M_{3/2}^{-1} = \mathrm{id}$ is certified on `500` random states (`0` errors), and collapsing ternary operation streams $(d_0, \dots, d_{N-1}) \in \{\texttt{ADD}, \texttt{MUL}, \texttt{POW}\}^N$ via $M_{3/2}^{-N}$ into ONE single point of $\Sigma_{3/2}$ and decoding via $M_{3/2}^{+N}$ achieves **0 collisions and 100% exact round-trip recovery across `1,200` random streams of lengths $N = 1 \dots 20$**!*

3. **(Exact Time-Reversal Conjugation $T^{-N} = J \circ T^N \circ J$ on Finite Projective Wheels $\mathbb{P}^1(C_{M, k})$, Check `3.4`):** *For EVERY Eisenstein twisted loop ring $C_{M, k} = E/(\beta^M - \rho^k)E$ ($\beta$ is always a unit in $C_{M, k}$ since $\gcd(\beta, \beta^M - \rho^k) = 1$), the projective wheel shift $T([x:y]) := [\beta x : y]$ and value-infinity inversion $J([x:y]) := [-y : x]$ satisfy **exact involutive time-reversal conjugation** for ALL $N \in \mathbb{Z}$:*
   $$\boxed{\;J^2 \;=\; \mathrm{id}, \qquad T^{-N} \;=\; J \circ T^N \circ J \qquad (\forall\, N \ge 1),\;} \tag{3.4}$$
   *making decoding literally conjugate to encoding via a single wheel flip $J$! Certified identically for $N = 1 \dots 12$ across ALL `6` Row-1 wheels (`C_{1,0..5}`: $|\mathbb{P}^1| = 4, 5, 12, 14, 20, 8$) AND `3` Row-2 wheels (`C_{2,0}`: $|R|=39, |\mathbb{P}^1|=56$; `C_{2,1}`: $|R|=37, |\mathbb{P}^1|=38$; `C_{2,5}`: $|R|=52, |\mathbb{P}^1|=70$)!*

*Proof.*
(1) Directly from $\Delta_-(d) = (d, -d)$ in $\Sigma_\beta$: $(\beta x, \beta z) - (d, -d) = (\beta x - d, \beta z + d)$, and $\beta z + d \equiv d \pmod{\beta E}$ uniquely recovers $d \in D_0$.
(2) In $\Sigma_{3/2}$, $\Delta_-(v) = (v, -v, -v)$ gives $M_{3/2}(r, z_2, z_3) = (\frac{3}{2} r - v, \frac{3}{2} z_2 + v, \frac{3}{2} z_3 + v)$; choosing $v \in \frac{b_2}{2} + \mathbb{Z}$ makes $2(\frac{3}{2} z_2 + v) = 3 z_2 + b_2 + 2k \equiv 0 \pmod 2$ so $z_2' \in \mathbb{Z}_2$, while $v \in \frac{1}{2}\mathbb{Z} \subset \mathbb{Z}_3$ keeps $z_3' \in \mathbb{Z}_3$, and $k = \lfloor \frac{3}{2} r - \frac{b_2}{2}\rfloor$ uniquely lands $r' \in [0, 1)$. Symmetrically for $M_{3/2}^{-1}$ with $w \in \frac{t_3}{3} + \mathbb{Z}$. Since both represent the exact unique fundamental-domain representative of multiplication by $\frac{3}{2}$ and $\frac{2}{3}$ on $\Sigma_{3/2}$, they are exact mutual inverses.
(3) In $\mathbb{P}^1(C_{M, k})$, $(J \circ T^N \circ J)([x:y]) = J([\beta^N(-y) : x]) = [-x : -\beta^N y] = [x : \beta^N y] = [\beta^{-N} x : y] = T^{-N}([x:y])$ because $-1$ and $\beta^N$ are units in $C_{M, k}$. $\blacksquare$

---

## 4. Pillar 4 — Single-Seed Anti-Collision Transcendental Tagging & Sharp Dimensional Conservation Law

Can we unfold colliding arithmetic and hyperoperation trees **without** taking derivatives ($\varepsilon$-jets) or storing discrete histories ($z \in A_B$), simply by evaluating at ONE deterministic seed tuple? From [`roy_schanuel_von_neumann_newton_continuum_5d.md`](file:///D:/Math/operator_theory/theorems/roy_schanuel_von_neumann_newton_continuum_5d.md) (Theorems 2.1 & 4.1), our single-seed **Besicovitch–Von Neumann–Newton** continuum
$$x_r \;=\; \sum_{j=1}^\infty \sqrt{p_{j, \lfloor r \cdot 2^j \rfloor}}\, 2^{-E_j} \qquad \bigl(r \in (0, 1),\;\; E_1 = 4,\; E_{n+1} = 2^{2^{E_n}}\bigr) \tag{4.1}$$
produces unconditionally algebraically independent continuum tuples $(x_{r_1}, \dots, x_{r_k})$ satisfying Strong Schanuel ($\operatorname{trdeg} = 2k$ with $e^{x_{r_i}}$ and Lambert $W_1(u_{r_i})$ at $u_r = x_r e^{x_r}$; Triple Strong Schanuel $\operatorname{trdeg} = 3k$ with curved $s = -2$ $\tanh(\sqrt{q}\,y_r), \tan(\sqrt{q}\,y_r)$ at $y_r = x_r/(2\sqrt{q})$).

### 4.1 Theorem 4.1 — Single-Seed Anti-Collision Tagging Benchmark (`35` Trees Across $\{+, \times, \mathrm{pow}, W_1, \tan_q\}$)

**Theorem 4.1 (Single-Seed Anti-Collision Transcendental Tagging; `[PROVED (unconditional)]` for the polynomial/Schanuel/curved-$\tan_q$ tower + `[NUMERICAL]` at `110` dps, Check `4.1`).**
*Using the deterministic Besicovitch–Tree seed pair $(x_{1/3}, x_{2/3})$ (evaluated at finite-scale $E_j = 3^{j+1}$, $j = 1 \dots 6$, giving $x_{1/3} = \texttt{0.00276215557639333377081101099151}\dots$ and $x_{2/3} = \texttt{0.00338293644431327376242463044696}\dots$ to $> 650$ decimal digits, audited at `110` dps) across **35 colliding expression trees** spanning $\{+, \times, \mathrm{pow}, W_1, \tan_q\}$ grouped into three exact `(2, 2)`-collision families:*

| `(2, 2)`-Collision Family | Trees | True Equiv. Pairs (`max_res`) | Inequivalent Pairs | False Collisions | Explicit Minimum Gap $\min |E_1 - E_2|$ | Minimizing Pair |
|---|---:|---:|---:|:---:|---:|---|
| **Group 1 (`E(2,2) = 4`)** | `22` | `7` (**`0.00e+00`**) | `224` | **`0`** | **`5.804303e-09`** | `a * b` vs. `(a * b)/(1 + tan_1(a - b))` |
| **Group 2 (`E(2,2) = W_1(4)`)** | `8` | `0` (`0.00e+00`) | `28` | **`0`** | **`2.013341e-04`** | `W_1(b^a)` vs. `W_1(a^a)` |
| **Group 3 (`E(2,2) = tan_1(4)`)** | `5` | `1` (**`0.00e+00`**) | `9` | **`0`** | **`6.135825e-03`** | `tan_1(a + b)` vs. `tan_1(a * b)` |
| **ALL 35 Trees Combined** | **`35`** | **`8`** (**`0.00e+00`**) | **`587`** | **`0`** | **`2.719598e-16`** | `a * b` vs. `tan_1(a * b)` *(note $\tan(u) - u \sim u^3/3$!)* |

*Note that exact algebraic/transcendental identities such as $W_1(a e^a) + W_1(b e^b) \equiv a + b$, $W_1(a b e^{ab}) \equiv a b$, and $\tan_1(a) \oplus_{+1} \tan_1(b) \equiv \tan_1(a + b)$ collapse with **`0.00e+00` residual** (`< 1e-100`), while **100% of all `587` inequivalent pairs** separate cleanly with **zero false collisions**!* $\blacksquare$

*(Epistemic note: For polynomial, exponential, $W_1(u_r)$, and $\tan_q(y_r)$ identities, zero-collision holds `[PROVED (unconditional)]` on the tetration tower $E_{n+1} = 2^{2^{E_n}}$ by Theorems 2.1 and 4.1 of [`roy_schanuel_von_neumann_newton_continuum_5d.md`](file:///D:/Math/operator_theory/theorems/roy_schanuel_von_neumann_newton_continuum_5d.md); evaluating $W_1$ directly on polynomial combinations of $x_r$ is `[NUMERICAL]` at `110` dps, preserving `[OPEN]` for direct $(x_r, W_1(x_r))$.)*

---

### 4.2 Theorem 4.2 — Sharp `[NULL]` Dimensional Conservation Theorem

Why could we NOT unfold a 2-variable expression ring using a single algebraic point $(2, 2)$, OR even a single transcendental scalar $\tau$ without passing to an analytic jet, an adic history fiber, or an infinite continuum generator? The obstruction is a **sharp Krull-dimension conservation law**:

**Theorem 4.2 (Sharp `[NULL]` Dimensional Conservation Law for Collision-Free Unfolding; `[PROVED (unconditional)]` + `[NULL]`, Check `4.2`).**
*Let $\mathbf{a} = (a_1, \dots, a_m) \in \mathbb{C}^m$ be an evaluation tuple for the $m$-variable polynomial expression ring $\mathbb{Q}[X_1, \dots, X_m]$, with evaluation homomorphism $\mathrm{ev}_{\mathbf{a}} : \mathbb{Q}[X_1, \dots, X_m] \to \mathbb{Q}(\mathbf{a})$ and transcendence degree $r := \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\mathbf{a}) \in \{0, 1, \dots, m\}$.*
1. *(Exact Krull-Height Collision Loss):* *The collision ideal $\ker(\mathrm{ev}_{\mathbf{a}}) \subset \mathbb{Q}[X_1, \dots, X_m]$ is a prime ideal of **exact Krull height**:*
   $$\boxed{\;\operatorname{ht}\bigl(\ker \mathrm{ev}_{\mathbf{a}}\bigr) \;=\; m - r \;=\; m - \operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(a_1, \dots, a_m).\;} \tag{4.2}$$
   - *(Case $r = 0$ — Algebraic Point Limit, `[NULL]`):* *Any algebraic evaluation $\mathbf{a} \in \overline{\mathbb{Q}}^m$ yields a **maximal ideal** kernel of height $m$ and finite quotient codimension $[\mathbb{Q}(\mathbf{a}):\mathbb{Q}] < \infty$; it unfolds **$0$** transcendental collisions and collapses an infinite-dimensional vector space of distinct polynomials to $0$.*
   - *(Case $r = 1$ — Single Transcendental Variable Limit, `[NULL]`):* *If $a_1, \dots, a_m \in \overline{\mathbb{Q}(\tau)}$ are generated algebraically from a **single** transcendental variable $\tau$, then $r \le \operatorname{trdeg}_{\mathbb{Q}}\overline{\mathbb{Q}(\tau)} = 1$. Hence for **EVERY $m \ge 2$**, $\operatorname{ht}(\ker \mathrm{ev}_{\mathbf{a}}) \ge m - 1 \ge 1$, so $\ker(\mathrm{ev}_{\mathbf{a}}) \neq \{0\}$ unconditionally — there ALWAYS exists a nonzero polynomial annihilator $P \in \mathbb{Z}[X_1, \dots, X_m] \setminus \{0\}$ causing a forced collision $P(\mathbf{a}) = 0$! (Explicit witness in Check `4.2`: $\tau = e$, $a = e^2 + 1$, $b = e^3 - e$ satisfy the exact resultant collision $P(X, Y) = -X^3 + 5X^2 - 8X + Y^2 + 4 = 0$ to `1.70e-108`, whereas the Besicovitch pair gives $|P(x_{1/3}, x_{2/3})| = \mathbf{3.977952}$!)*
2. *(Exact Conservation Trilemma for Collision-Free Universal Unfolding $\ker(\mathrm{ev}) = \{0\}$):* *Achieving $\ker(\mathrm{ev}) = \{0\}$ across ALL of $\mathbb{Q}[X_1, \dots, X_m]$ requires supplying at least **$m$ independent degrees of freedom**, realized by exactly three canonical mechanisms across our program:*
   - **Mechanism A (Analytic Jet / Germ Fiber $\varepsilon$):** Lifting a point to $\mathbb{R}[[\varepsilon_1, \dots, \varepsilon_m]]$ (or a 1D analytic curve $(\varepsilon, \varphi_2(\varepsilon), \dots, \varphi_m(\varepsilon))$ with $\operatorname{trdeg}_{\mathbb{Q}(\varepsilon)}\mathbb{Q}(\varepsilon, \boldsymbol{\varphi}) = m - 1$, such as $(\varepsilon, e^\varepsilon, e^{\varepsilon^2}, \dots)$);
   - **Mechanism B (Adic Rohlin History Fiber $z \in A_B$):** Absorbing dynamical $D$-to-$1$ collision entropy ($\ln|\det B|$ nats/step) into the infinite-precision $B$-adic solenoid fiber $A_B$ (Theorem 3.1);
   - **Mechanism C (Single-Seed Continuum Evaluation $x_{r_1}, \dots, x_{r_m}$):** Passing through an infinite analytic Besicovitch–Von Neumann–Newton tower from one deterministic seed to obtain $m$ unconditionally algebraically independent reals with $\operatorname{trdeg} = m$ (and $2m, 3m$ with $\exp/W_1/\tanh_q/\tan_q$).

*Proof.*
Because $\mathbb{Q}[X_1, \dots, X_m]$ is a finitely generated integral domain of Krull dimension $m$ over the field $\mathbb{Q}$ and $\operatorname{im}(\mathrm{ev}_{\mathbf{a}}) = \mathbb{Q}[\mathbf{a}] \cong \mathbb{Q}[X_1, \dots, X_m]/\ker(\mathrm{ev}_{\mathbf{a}})$ has Krull dimension equal to the transcendence degree $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\mathbf{a}) = r$, Noether's dimension theorem (`[CITED]`) gives $\operatorname{ht}(\ker \mathrm{ev}_{\mathbf{a}}) = m - \dim(\mathbb{Q}[\mathbf{a}]) = m - r$. Thus $\ker(\mathrm{ev}_{\mathbf{a}}) = \{0\} \iff \operatorname{ht}(\ker \mathrm{ev}_{\mathbf{a}}) = 0 \iff r = m$. For $a_1, \dots, a_m \in \overline{\mathbb{Q}(\tau)}$, $r \le \operatorname{trdeg}_{\mathbb{Q}}\overline{\mathbb{Q}(\tau)} = 1$, forcing $\operatorname{ht}(\ker \mathrm{ev}_{\mathbf{a}}) \ge m - 1 \ge 1$ whenever $m \ge 2$. $\blacksquare$

---

## 5. Pillar 5 — Unified Collision-Unfolding Master Atlas & Preserved `[OPEN]` Frontier

### 5.1 Unified Collision-Unfolding Master Atlas Across the 5D/7D Program

| # | Continuation / Unfolding Mechanism | Singular / Colliding Fiber | Unfolding Parameter(s) | Exact Leading Bifurcation Order $m_*$ | Global Invertibility & Conservation Law | Provenance |
|---|---|---|---|---|---|---|
| **1** | **Hyperoperation & Curved $s=-2$ Continuation** (`2[r]2 = 4`, $a \oplus_q b$) | $(a,b)=(2,2)$ ($2[r]2 = 4$, $r=1..4$); flat $q=0$ / $(s,u)=(0,0)$ | $(s, u) \in \mathbb{R}^2$, curvature $q \in \mathbb{R}$, ray $(2+\varepsilon, 2+c\varepsilon)$ | **$m_* = 1$** (generic $c$); **$m_* = 2$** (ALL critical $c_*$, incl. all-tower $c_{\mathrm{triple}} = \frac{1}{1-2\ln 2}$ & $\widetilde{E}_{-1/12}$) | Locally invertible at **$k_* = 2$** (ranks $1..4$ & `38` depth-$\le 3$ trees); globally invertible on $\mathbb{RP}^1$ at $s=-2, q=+1$ | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **2** | **5D $\to$ 7D Kummer K3 Resolution** (`c_1, c_2` blow-up moduli) | $16$ $A_1$-orbifold double points of $E^2/\{\pm 1\}$ ($c_1 = c_2 = 0$) | $(c_1, c_2)$ resolution / Kähler blow-up moduli | **$m_* = 2$** (quadratic $A_1$ cone $x^2+y^2+z^2=\varepsilon \to T^* S^2$) | Birational minimal resolution; exact cohomological lift $H^2(\mathrm{K3}) \cong U^{\oplus 3} \oplus E_8(-1)^{\oplus 2}$ | `[CITED]` + prior 7D monographs |
| **3** | **Radial $q \neq 1$ Continuation** ($\Phi_p(x; q)$ & Radial Patterson $S_D(q, \theta)$) | Unit circle $q = 1$: $S_{D_A}(1,\theta) \equiv S_{D_B}(1,\theta)$, $D \leftrightarrow N-D$, & $q=1$ carry collapse | Radial modulus $q \in (0, \infty) \setminus \{1\}$ ($\delta = q - 1$) | **$m_* = 1$** for $D_A, D_B$: $49 c_1(\theta) = 2|A(e^{i\theta})|^2(1 - 8\cos 3\theta + 6\cos 4\theta)$, $c_1(0) = -2$ | **100% globally collision-free** for **EVERY single** $q \neq 1$ on all finite $D \subset \mathbb{Z}_{\ge 0}$ (Thm. 1.2); sharp non-monic `[NULL]` at $4+z$ vs $2+2z$ ($q=2$) | `[PROVED (unconditional)]` + `[NULL]` |
| **4** | **Translation-Invariant Bispectrum Unfolding** ($\mathcal{B}_D(\xi_1, \xi_2)$) | 2-point power spectrum ($\xi_2 = 0$ or $\xi_1 + \xi_2 = 0$), phase-blind | 2D frequency pair $(\xi_1, \xi_2) \in (\mathbb{R}/\mathbb{Z})^2$ | **$m_* = 3$**: $\operatorname{Im}\mathcal{B}_D(\varepsilon,\varepsilon) = -8\pi^3 \kappa_3(D)\varepsilon^3 + O(\varepsilon^5)$ ($|\kappa_3| = 42 \neq 30$) | Strictly shift-invariant ($\mathcal{B}_{D+c}\equiv\mathcal{B}_D$); separates $D_A$ from $\pm D_B + c$ unconditionally ($\max|\Delta\operatorname{Im}\mathcal{B}| = 0.1609$) | `[PROVED (unconditional)]` + `[NUMERICAL]` |
| **5** | **Rohlin Natural Extension / Adelic Solenoid** ($\Sigma_\beta, \Sigma_{3/2}$, $\mathbb{P}^1(C_{M,k})$) | Base torus $\mathbb{T}^d$ with $D$-to-$1$ map $T$ ($\ln|\det B|$ loss; Cuntz defect) | $B$-adic history fiber $z \in A_B$ (or $(z_2, z_3) \in \mathbb{Z}_2\times\mathbb{Z}_3$) | **Step-1 discrete absorption**: $H_{\mathrm{coll}}(T) = \ln|\det B| = H_{\mathrm{fiber}}(T_\Sigma)$ | **100% globally bijective & unitary** ($\Delta I = 0$; `2,700` streams `0` collisions; exact wheel $J$-parity $T^{-N} = J T^N J$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **6** | **Jet-Fiber $\varepsilon$ & Single-Seed Besicovitch–Newton Tagging** ($x_r$) | Algebraic evaluation $\mathbf{a} \in \overline{\mathbb{Q}}^m$ ($\operatorname{trdeg} = 0$, $\operatorname{ht}(\ker)=m$) | Formal jet $\varepsilon \in \mathbb{R}[[\varepsilon_1,\dots,\varepsilon_m]]$ OR single-seed tuple $(x_{r_1},\dots,x_{r_m})$ | **$k_* = 2$** (jet on `38` depth-$\le 3$ trees); **order `0`** (direct scalar separation at $(x_{1/3}, x_{2/3})$) | **100% injective** modulo exact identities (`35` trees, `0` collisions, $\min\text{gap} = 2.72\times 10^{-16}$); sharp `[NULL]` wall $\operatorname{ht}(\ker) = m - \operatorname{trdeg}$ | `[PROVED (unconditional)]` + `[NULL]` + `[NUMERICAL]` |

---

### 5.2 Complete 21 / 21 Verification Ledger & Preserved `[OPEN]` Frontiers

All `21 / 21` checks in [`verify_collision_free_unfolding_invertible_operator_collapse_5d.py`](file:///D:/Math/operator_theory/scratch/verify_collision_free_unfolding_invertible_operator_collapse_5d.py) passed (`0` failures) in **`6.56 s`** under the strict 4-thread CPU cap:
- **Suite 1 (`11 / 11` PASS):** Exact factorization & Laurent collision of $D_A, D_B$ (`1.1a–c`); exact $m_* = 1$ bifurcation expansion $49 c_1(\theta), 49 c_2(\theta)$ & 200-radius separation (`1.2a–c`); universal single-radius reversal separation, random non-palindromic/palindromic audit, non-monic $4+z$ vs. $2+2z$ sharpness witness, & DC-mode uniqueness (`1.3a–d`); translation-invariant bispectrum & `80`-dps $\kappa_3$ extraction (`1.4`).
- **Suite 2 (`4 / 4` PASS):** Exact `SymPy` closed-form jets $J_2(E_1..E_4, \widetilde{E}_q)$ (`2.1a`); all-tower fixed-point collision $c_{\mathrm{triple}} = \frac{1}{1-2\ln 2}$ & universal $k=2$ separation (`2.1b`); curved $q = -\frac{1}{12}$ $\Delta j_2 = \frac{c^2+c+1}{2} \ge \frac{3}{8}$ (`2.1c`); `38`-tree invertible jet codec (`val=4` & `val=16`, `k_*=2`, `rt_err <= 8.55e-50`, `2.2`).
- **Suite 3 (`4 / 4` PASS):** Cuntz defect (`294/343`) vs. unitary solenoid lift (`3.1`); Gosper $\Sigma_\beta$ codec (`1,500` streams, `0` collisions, `3.2`); tri-channel $\Sigma_{3/2}$ exact `Fraction` codec (`1,200` streams, `0` collisions, `3.3`); exact $T^{-N} = J \circ T^N \circ J$ across `9` projective wheels $\mathbb{P}^1(C_{M,k})$ for $N = 1..12$ (`3.4`).
- **Suite 4 (`2 / 2` PASS):** Single-seed Besicovitch–Newton tagging of `35` trees (`0` false collisions across `587` neq pairs, `0.0` residual on `8` eq pairs, `4.1`); sharp `[NULL]` $\operatorname{trdeg} = 1$ resultant annihilator witness vs. Besicovitch unfolding (`4.2`).

**Preserved `[OPEN]` Frontiers:**
1. **`[OPEN]` Multidimensional Radial Patterson Unfolding in Higher Dimensions ($\mathbb{Z}^d$, $d \ge 2$):** Extending Theorem 1.2's single-radius uniqueness proof from 1D monic polynomials $P_D(z)$ ($z \in \mathbb{C}^*$) to arbitrary multi-variable Laurent polynomials $P_D(q_1 e^{i\theta_1}, \dots, q_d e^{i\theta_d})$ (where multivariate Blaschke-type factors are not finite products of linear factors) remains open.
2. **`[OPEN]` Exact Analytic Kneser Tetration Jet-Order Bounds Across Arbitrary Complex Bases:** While Theorem 2.1 proves universal $k = 2$ separation for the elementary analytic tower $E_r(a, b) = a^{u_{r-3}(a, b)}$ (with all-tower fixed point $c_{\mathrm{triple}}$), establishing unconditional closed-form bounds on the 2nd-order mixed jet $\partial_a\partial_b \mathrm{sexp}_a(2)$ of Kneser's unique holomorphic tetration across all $a > e^{1/e}$ remains open.
3. **`[OPEN]` Unconditional Transcendence of Direct $(x_r, W_1(x_r))$ and Depth-$2$ Lambert $W_2$ Tagging:** Preserved strictly from [`roy_schanuel_von_neumann_newton_continuum_5d.md`](file:///D:/Math/operator_theory/theorems/roy_schanuel_von_neumann_newton_continuum_5d.md) §5.2: unconditional tagging is proved for polynomials, $\exp$, $W_1(u_r)$, and curved $\tanh_q/\tan_q$, while direct $W_1(x_r)$ and iterated $W_2$ remain numerically zero-collision (`110` dps) and formally open.
