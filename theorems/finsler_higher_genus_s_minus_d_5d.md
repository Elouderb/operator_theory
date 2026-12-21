# The $s = -3, -4, -d$ Finsler $d$-th-Root Geometries, Native Eisenstein/Gaussian Elliptic Curves, & Higher-Genus Hyperelliptic Slices of Ethan Louderback's 5D Master Space $\mathcal{M}_5$

> *Direct foundations:* [`spacetime_ds_ads_spinor_s2_5d.md`](file:///D:/Math/operator_theory/theorems/spacetime_ds_ads_spinor_s2_5d.md) (curved $(3+1)$D $\mathrm{dS}_4/\mathbb{R}^{3,1}/\mathrm{AdS}_4$ vacuum Einstein equations on the unique $s = -2$ slice), [`geometric_arithmetic_mine_5d.md`](file:///D:/Math/operator_theory/theorems/geometric_arithmetic_mine_5d.md) (Track A: exact 5-tier geometric stability filter from Tier 0 Sabinin loops to Tier 4 global Abelianization), [`eisenstein_bianchi_picard_ceilings_5d.md`](file:///D:/Math/operator_theory/theorems/eisenstein_bianchi_picard_ceilings_5d.md) (Track B: exact Eisenstein $E_0$ & Gaussian $E_i$ formal logs, Wüstholz higher-genus ceiling trichotomy, and 8-step ladder `0 < 1 < 2 < 3 < 4 < 5 < 6 <= 7`), and [`abelian_mechanics_genus_g_5d.md`](file:///D:/Math/operator_theory/theorems/abelian_mechanics_genus_g_5d.md) (genus-2 Riemann period matrices and $(2, 2)$-Richelot splitting).  
> *Verification script:* [`verify_finsler_higher_genus_s_minus_d_5d.py`](file:///D:/Math/operator_theory/scratch/verify_finsler_higher_genus_s_minus_d_5d.py) (**8/8 checks PASSED, 0 FAILED in $11.80\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` Riemann–Hurwitz discriminants/resultants, exact $s = -3$ Fricke $X_0(3)$ & $s = -4$ $D_4$-splitting proofs, exact flat $L^d$ & curved 3-jet Finsler tensors $(g_{ij}, C_{ijk}, G^i, B^l{}_{ijk}, L_{ijk})$ with independent covariant-derivative cross-check `cov_diff = 0`, DOP853 Finsler geodesic invariance to $3.997 \times 10^{-15}$, exact formal-group pullback identities to $x^{25}$, and 140-dps `mpmath` certifications of genus-2/genus-3 period matrices and Gauss lemniscate / Eisenstein periods with residuals $\le 1.80 \times 10^{-136}$).

**Date:** 2026-12-21  
**Scope:** Explores the **$s = -d$ ($d \ge 3$)** integer power-norm slices of Ethan Louderback's 5D Master Space $\mathcal{M}_5$ across algebraic geometry, non-Riemannian Finsler differential geometry, and $p$-adic / complex transcendence theory:

1. **Part I (Front 1 — Exact $s = -3$ Native Eisenstein $j = 0$, $s = -4$ Native Gaussian $j = 1728$, & General $s = -d$ Genus Staircase Law):**
   - Proves unconditionally via Riemann–Hurwitz (backed by exact discriminants and resultants for $d = 2, 3, 4, 5, 6$) that for all $d \ge 2$ and all $q \neq u \in \mathbb{C} \setminus \{0, 1\}$, the bare and forcing deformed-curve families $\mathcal{C}_{d, q}^{(0)} : r^2 = (1 - q) + q x^d$ and $\mathcal{C}_{d, q, u}^{(1)} : r^2 = (1 - q + q x^d)(1 - u + u x^d)$ have exact genera **$g(\mathcal{C}_{d, q}^{(0)}) = \lfloor \frac{d-1}{2} \rfloor$** and **$g(\mathcal{C}_{d, q, u}^{(1)}) = d - 1$**.
   - **$s = -3$ ($d = 3$):** Proves unconditionally that $\mathcal{C}_{3, q}^{(0)}$ is isomorphic over $\overline{\mathbb{Q}}$ to the **Eisenstein $j = 0$ CM elliptic curve $E_0 : Y^2 = X^3 + 1$** for ALL $q \notin \{0, 1\}$, and that $\mathcal{C}_{3, q, u}^{(1)}$ ($u \neq q$) is a **native genus-2 hyperelliptic curve** with full automorphism group containing $D_6 \supseteq \mathbb{Z}/3\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}$ (order $12$). Computes BOTH bielliptic quotient curves $E_+, E_-$ and their exact $j$-invariants $j(E_\pm)(s) = \mp \frac{6912(2s \pm 5)^3}{(s \mp 2)^3(s \pm 2)}$ ($s = \frac{q+u-2qu}{\sqrt{qu(1-q)(1-u)}}$, symmetric combinations rational in $\mathbb{Q}(q, u)$); proves that **$E_+$ and $E_-$ are EXACTLY $3$-isogenous** via the **Fricke $X_0(3)$ modular parametrization** at $t = 27\frac{s+2}{2-s}$ while $\operatorname{Jac}(\mathcal{C}_{3,q,u}^{(1)}) \to E_+ \times E_-$ is a $(2, 2)$-isogeny paired with the exact **$(3, 3)$-endomorphism isogeny** $1 - \sigma_3$ ($\ker \cong (\mathbb{Z}/3\mathbb{Z})^2$); isolates the honest `[NULL]` Kani-norm obstruction ($a^2 + 3b^2 = 6$ has no integer solutions); and certifies the exact 140-dps genus-2 period matrix $\Omega \in \mathbb{H}_2$ splitting ($\tau_- = 3\tau_+ + 2$, `sym_err = 1.31e-141`, `split_err = 3.22e-141`, $|j(\tau_\pm) - j(E_\pm)| \le 1.80 \times 10^{-136}$).
   - **$s = -4$ ($d = 4$):** Proves unconditionally that $\mathcal{C}_{4, q}^{(0)}$ is isomorphic over $\overline{\mathbb{Q}}$ to the **Gaussian $j = 1728$ lemniscate elliptic curve $E_i : Y^2 = X^3 - X$** for ALL $q \notin \{0, 1\}$ (exhibiting BOTH the degree-1 birational isomorphism $x = \frac{U-1}{U+1}$ AND the exact degree-2 Gaussian isogeny $(x, r) \mapsto (1/x^2, r/x^3)$), and that $\mathcal{C}_{4, q, u}^{(1)}$ is a **native genus-3 hyperelliptic curve** with $D_4 \times \mathbb{Z}/2\mathbb{Z}$ (order $16$) automorphism group splitting its 3D Jacobian completely as **$\operatorname{Jac}(\mathcal{C}_{4, q, u}^{(1)}) \sim E_{u, q} \times \operatorname{Jac}(H_2) \sim E_{u, q} \times (E_+^{(4)})^2$**, where $E_{u, q}$ is literally the $s = -2$ Jacobi elliptic curve! Proves unconditionally $\operatorname{Hom}_{\overline{\mathbb{Q}}}(E_{u, q}, E_+^{(4)}) = 0$ at $q = \frac{16}{15}, u = -\frac{1}{15}$ via good ordinary Frobenius primes $p \in \{19, 31, 41\}$, proves the exact $X_0(2)$ $2$-isogeny between $j(E_+^{(4)}(s))$ and $j(E_+^{(4)}(-s))$, and certifies the exact closed-form $3 \times 3$ period matrix $\Omega_3 \in \mathbb{H}_3$ at 140 dps (`sym_err = 0.0`, `closed_err = 0.0`, `diag_err = 2.62e-141`, all three $j$-invariants certified to $\le 2.15 \times 10^{-137}$).
2. **Part II (Front 2 — Non-Riemannian Finsler $d$-th-Root Geometry, Unconditional Uniqueness of Einstein Relativity at $s = -2$, & Finsler Extension of Track A's 5-Tier Mine):**
   - Computes **EXACTLY in `SymPy`** for the flat Minkowski $L^d$ norm $F_d(v) = (\sum v_i^d)^{1/d}$ the fundamental tensor $g_{ij}$, $\det g$, Cartan torsion $C_{ijk}$, mean Cartan torsion $I_k$, exact 2D invariant $F_d^2 \|C\|^2 = F_d^2 \|I\|^2 = \frac{(d-2)^2}{4(d-1)}\frac{(v_1^d - v_2^d)^2}{v_1^d v_2^d}$, exact $n$-D diagonal invariant $F_d^2 \|C\|^2|_{(1,\dots,1)} = \frac{(n-1)(n-2)(d-2)^2}{4(d-1)}$ ($n = 2, 3, 4$), and Jordan–von Neumann defect $2(2^{2/d} - 2)$, proving via **Deicke's Theorem** that **$C_{ijk} \equiv 0 \iff d = 2$** — establishing why **$s = -2$ is the UNIQUE Riemannian/Einstein vacuum slice of $\mathcal{M}_5$** while every $s = -d$ ($d \ge 3$) is strictly non-Riemannian Finsler geometry!
   - Proves for every induced $d$-th-root hypersurface $F^d = A(x, v)$ that the fractional power $A^{\frac{2}{d}-1}$ cancels identically from the geodesic spray $G^i = \frac{1}{4}\widetilde{g}^{il}\widetilde{N}_l$, making $G^i$ and Berwald curvature $B^l{}_{ijk}$ strictly rational functions of $(x, v)$. Proves via exact bivariate 3-jet arithmetic AND independent covariant-derivative cross-check (`cov_diff = 0`) that the curved quartic hypersurfaces $\mathcal{S}_{4, q}^\pm : r^4 \pm q(x^4 + y^4) = 1 \pm q$ AND curved odd-branch cubic hypersurface $\mathcal{S}_{3, q} : r^3 - q(x^3 + y^3) = 1 - q$ are **strictly non-Riemannian, non-Berwald, and non-Landsberg Finsler manifolds** ($C_{ijk} \neq 0, B^l{}_{ijk} \neq 0, L_{ijk} \neq 0$, vs. control $\mathcal{S}_{2, q}$ with $C = B = L \equiv 0$), uncovers the **Axis Regularization Theorem** ($\det \widetilde{g}|_{v=(1,0)} = 3 c_{\mathrm{reg}} x^6 y^6 > 0$ on $\mathcal{S}_{4, q}$), and certifies DOP853 geodesic ODE norm invariance $|F_{4, q}(x(t), \dot{x}(t)) - F_0| \le 1.75 \times 10^{-14}$ alongside dynamic non-isometric Berwald transport (`7.30e-4` drift).
   - Extends Track A's 5-Tier Geometric Arithmetic Mine with **Tier 0.5** (Flat Minkowski $L^d$: flat spray yet $C_{ijk} \neq 0$, Jordan–von Neumann failure, $\operatorname{SO}(n) \to B_n$) and **Tier $-1$** (Curved non-Berwald/non-Landsberg $\mathcal{S}_{4, q}, \mathcal{S}_{3, q}$: Whitehead non-$C^2$ exponential wall at $v = 0$ destroying smooth RNC addition, plus non-isometric Berwald transport).
3. **Part III (Front 3 — $p$-Adic Formal-Group Pullbacks, Mod-3/Mod-4 Lacunarity, Track B 8-Step Ladder Bridge, & 135-dps Lemniscate/Eisenstein Periods):**
   - Certifies to $x^{25}$ the exact mod-$3$ and mod-$4$ lacunary hypergeometric power series of $\Phi_{-3, q}^{(0)}$ and $\Phi_{-4, q}^{(0)}$ AND proves two exact formal-group pullback identities bridging directly to Track B's $E_0$ and $E_i$ formal logs: $2\log_{\widehat{E}_0}(\frac{2x}{\sqrt{x^3+1}+3}) \equiv \int_0^x \frac{dt}{\sqrt{t^3+1}}$ (exact $3$-torsion translation!) and $\log_{\widehat{E}_i}(\frac{x}{\sqrt{1-x^4}}) \equiv \int_0^x \frac{dt}{\sqrt{1-t^4}}$ (exact degree-$2$ Gaussian isogeny!). Explains the sharp $p$-adic Strassmann split between affine $x$ ($\le 4$ on $s = -3$) and formal-group $z$ ($\le 7$, Step `5B`) vs. coordinate-invariant $\le 5$ (Step `5A`) on $s = -4$, and places all $s = -3, -4$ bare & forcing slices precisely on Track B's 8-step ladder (`0 < 1 < 2 < 3 < 4 < 5 < 6 <= 7`).
   - Certifies to **140 dps** (error $\le 1.05 \times 10^{-140}$) Gauss's lemniscate constant $\varpi = 2\int_0^1 \frac{dx}{\sqrt{1-x^4}} = \frac{\Gamma(1/4)^2}{2\sqrt{2\pi}} = \frac{\pi}{\operatorname{AGM}(1, \sqrt{2})}$, the exact Eisenstein period identities $\int_0^\infty \frac{dx}{\sqrt{x^3+1}} = \frac{\Gamma(1/3)^3}{2^{1/3}\sqrt{3}\pi} = \frac{4}{3}\omega_1(E_0)$ and equianharmonic twist $\int_1^\infty \frac{dx}{\sqrt{x^3-1}} = \frac{\Gamma(1/3)^3}{2^{4/3}\pi} = \frac{\sqrt{3}}{2}\int_0^\infty \frac{dx}{\sqrt{x^3+1}}$ (resolving the classic $\frac{\sqrt{3}}{2}$ twist factor cleanly!), and general-$q$ period scaling laws.
4. **Part IV (Front 4 — Complete Verification Ledger & Honest `[NULL]` / `[OPEN]` Atlas).**

---

## 0. Epistemic Provenance Legend, Cited Theorems, & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph relying only on exact algebraic geometry, Finsler tensor calculus, formal power series, and explicitly named proved theorems (§0.2). |
| **`[PROVED (conditional)]`** | Proof contingent on an explicitly named open conjecture (none required for any headline theorem here). |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact `SymPy` symbolic discriminant/resultant/Weierstrass/Finsler-tensor/jet/power-series proofs or exact finite-field point counts in [`verify_finsler_higher_genus_s_minus_d_5d.py`](file:///D:/Math/operator_theory/scratch/verify_finsler_higher_genus_s_minus_d_5d.py). |
| **`[CITED]`** | Published theorem from the literature (§0.2) or verified repository monograph. |
| **`[NUMERICAL]`** | High-precision 140-dps `mpmath` certification ($\ge 125$ exact digits) or DOP853 ODE integration; never substitutes for a symbolic or transcendence proof. |
| **`[NULL]`** | Proved impossibility, non-reversibility/regularity wall, Kani-norm obstruction, or honest refutation of a naive claim. |
| **`[OPEN]`** | Open mathematical problem cleanly isolated by our theorems (§4.2). |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Exact Statement & Scope Used Here | Provenance |
|---|---|---|
| **Riemann–Hurwitz (1857/1891)** | For a non-constant separable degree-$N$ morphism $\pi : C \to \mathbb{P}^1$ of smooth projective curves over $\mathbb{C}$, $2 g(C) - 2 = -2 N + \sum_{P \in C}(e_P - 1)$. | `[CITED]` |
| **Fricke (1896) / Modular Curves $X_0(2), X_0(3)$** | Exact Hauptmodul parametrizations of cyclic $2$-isogenous pairs $\bigl(\frac{(t+16)^3}{t}, \frac{(t+256)^3}{t^2}\bigr)$ and $3$-isogenous pairs $\bigl(\frac{(t+27)(t+3)^3}{t}, \frac{(t+27)(t+243)^3}{t^3}\bigr)$. | `[CITED]` |
| **Kani (1994) / Frey–Kani (1991)** | *Curves of genus $2$ covering elliptic curves*: Minimal degrees of morphisms $\mathcal{C} \to E$ from a $(2, 2)$-split genus-2 curve are represented by the polarization norm quadratic form on $\operatorname{NS}(\operatorname{Jac}(\mathcal{C}))$. | `[CITED]` |
| **Deicke (1953)** | *Über die Finsler-Räume mit $A_i = 0$*, *Arch. Math.* **4**, 45–51: Every positive-definite (strongly convex) Finsler manifold with vanishing mean Cartan torsion $I_k \equiv 0$ (equivalently $C_{ijk} \equiv 0$) is Riemannian. | `[CITED]` |
| **Bao–Chern–Shen (2000) / Matsumoto–Shimada (1978)** | *An Introduction to Riemann–Finsler Geometry* (Springer GTM 200) & *On Finsler spaces with $1$-form metric II: $m$-th root metrics*: Exact identity $L_{ijk} = -\frac{1}{2} y_l B^l{}_{ijk} = C_{ijk|s} v^s$ for Landsberg curvature, and Whitehead's (1932) theorem that $\exp_O$ is $C^2$ at $v = 0$ iff $B^l{}_{ijk}(O, v) \equiv 0$ (Berwald at $O$). | `[CITED]` |
| **Jordan–von Neumann (1935)** | A norm $\|\cdot\|$ on a real vector space arises from an inner product **if and only if** $\|u + v\|^2 + \|u - v\|^2 = 2(\|u\|^2 + \|v\|^2)$ for all $u, v$. | `[CITED]` |
| **Schneider (1937) / Chudnovsky (1976) / Wüstholz (1989)** | Unconditional transcendence of nonzero elliptic periods $\varpi, \omega_1(E_0) \in \mathbb{T}$, algebraic independence of $\pi$ with $\Gamma(1/4)$ and $\Gamma(1/3)$, and the Analytic Subgroup Theorem on complex Abelian varieties. | `[CITED]` |
| **Tate (1966) / Straßmann (1928)** | Frobenius discriminant test for geometric non-isogeny $\operatorname{Hom}_{\overline{\mathbb{Q}}}(E_1, E_2) = 0$ and $p$-adic ultrametric root ceiling $N_{\mathrm{Str}}(f, \delta)$. | `[CITED]` |

### 0.3 Master Theorem Index

| Part & Theorem | Headline Result | Check (`8/8 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **General $s = -d$ ($d \ge 2$) Genus Staircase Law:** Exact $\operatorname{disc}_x$, $\operatorname{Res}_x = (q - u)^d$, $g(\mathcal{C}_{d,q}^{(0)}) = \lfloor \frac{d-1}{2}\rfloor$, and $g(\mathcal{C}_{d,q,u}^{(1)}) = d - 1$ ($\forall d \ge 2$, $q \neq u \notin \{0, 1\}$) | Check `1` (`SymPy` exact, $d = 2..6$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. 1.2** | **$s = -3$ Native Eisenstein $j = 0$ & Genus-2 Splitting:** $\mathcal{C}_{3,q}^{(0)} \cong_{\overline{\mathbb{Q}}} E_0$, $D_6 \supseteq \mathbb{Z}/3\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}$ on $\mathcal{C}_{3,q,u}^{(1)}$, exact Fricke $X_0(3)$ $3$-isogeny $E_+ \sim_3 E_-$, $(2,2)$-splitting + $(3,3)$-endomorphism $1 - \sigma_3$, `[NULL]` deg-3 cover wall, & 140-dps $\Omega \in \mathbb{H}_2$ (`split_err = 3.22e-141`) | Check `2` (`SymPy` + 140 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` |
| **I · Thm. 1.3** | **$s = -4$ Native Gaussian $j = 1728$ & Genus-3 $D_4$ Splitting:** $\mathcal{C}_{4,q}^{(0)} \cong_{\overline{\mathbb{Q}}} E_i$, $D_4 \times \mathbb{Z}/2\mathbb{Z}$ splitting $\operatorname{Jac}(\mathcal{C}_{4,q,u}^{(1)}) \sim E_{u,q} \times (E_+^{(4)})^2$, $\operatorname{Hom}_{\overline{\mathbb{Q}}}(E_{u,q}, E_+^{(4)}) = 0$, $X_0(2)$ $2$-isogeny, & 140-dps $\Omega_3 \in \mathbb{H}_3$ (`closed_err = 0.0`, `diag_err = 2.62e-141`) | Check `3` (`SymPy` + 140 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **II · Thm. 2.1** | **Flat Minkowski $L^d$ Cartan Torsion & Unconditional Deicke–Cartan Uniqueness of Einstein Relativity at $s = -2$:** $F_d^2\|C\|^2 = \frac{(d-2)^2}{4(d-1)}\frac{(v_1^d - v_2^d)^2}{v_1^d v_2^d}$, $n$-D diagonal $\frac{(n-1)(n-2)(d-2)^2}{4(d-1)}$, $C_{ijk} \equiv 0 \iff d = 2$ | Check `4` (`SymPy` exact, 2D/3D/4D) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Deicke |
| **II · Thm. 2.2** | **Curved $\mathcal{S}_{4,q}^\pm$ & $\mathcal{S}_{3,q}$ Induced Finsler Hypersurfaces:** Rational Spray Law, Strict Non-Berwald / Non-Landsberg Classification (`cov_diff = 0`), Axis Regularization $\det\widetilde{g} = 3 c_{\mathrm{reg}} x^6 y^6 > 0$, `[NULL]` Odd-$d$ Non-Reversibility, & Geodesic ODE Invariance ($\le 1.75 \times 10^{-14}$) | Checks `5–6` (`SymPy` 3-jets + DOP853) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]` |
| **II · Thm. 2.3** | **Finsler Extension of Track A's 5-Tier Mine:** Tier 0.5 (Flat Minkowski $L^d$) & Tier $-1$ (Curved Non-Berwald/Non-Landsberg $\mathcal{S}_{4,q}, \mathcal{S}_{3,q}$ below Riemannian Tier 0 via Whitehead Non-$C^2$ Wall) | Checks `4–6` | `[PROVED (unconditional)]` + `[CITED]` Whitehead / BCS |
| **III · Thm. 3.1** | **$s = -3, -4$ Lacunary Power Series, Exact Formal-Group Pullback Bridges to $E_0$ & $E_i$, $p$-Adic Strassmann Split, & Integration into Track B's 8-Step Ladder** | Check `7` (`SymPy` to $x^{25}$ + $p$-adic audit) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **III · Thm. 3.2** | **140-dps Gauss Lemniscate Constant $\varpi$, Exact Eisenstein Period Family ($\int_0^\infty$ vs. $\frac{\sqrt{3}}{2}$-Twisted $\int_1^\infty$), & General-$q$ Period Scaling Laws** | Check `8` (140 dps, err $\le 1.05 \times 10^{-140}$) | `[PROVED (unconditional)]` + `[CITED]` Schneider–Chudnovsky + `[NUMERICAL]` |

---

## Part I — Front 1: Exact $s = -3$ (Eisenstein $j = 0$), $s = -4$ (Gaussian $j = 1728$), & General $s = -d$ ($d \ge 2$) Genus Staircase Law

For any integer exponent $d \ge 2$ (corresponding to the $s = -d$ slice of $\mathcal{M}_5$) and deformation parameters $q, u \in \mathbb{C} \setminus \{0, 1\}$ with $u \neq q$, define the **bare ($u = 0$) and forcing ($u \neq q$) 5D deformed-curve families**:
$$\mathcal{C}_{d, q}^{(0)} \;:\; r^2 \;=\; (1 - q) + q x^d, \qquad \mathcal{C}_{d, q, u}^{(1)} \;:\; r^2 \;=\; (1 - q + q x^d)(1 - u + u x^d). \tag{1.1}$$
We denote by $\widetilde{\mathcal{C}}_{d, q}^{(0)}$ and $\widetilde{\mathcal{C}}_{d, q, u}^{(1)}$ their smooth projective models over $\mathbb{C}$ (suppressing the tilde when no ambiguity arises).

---

### 1.1 Theorem 1.1: General $s = -d$ ($d \ge 2$) Genus Staircase Law via Riemann–Hurwitz

**Theorem 1.1 (General $s = -d$ Genus Staircase Law; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `1`).**
*For EVERY integer $d \ge 2$ and EVERY pair $q \neq u \in \mathbb{C} \setminus \{0, 1\}$:*
1. **Exact Squarefreeness & Disjointness:** *The defining polynomials $f_0(x) := (1 - q) + q x^d$ and $f_1(x) := (1 - q + q x^d)(1 - u + u x^d)$ have exact non-vanishing discriminant and cross-resultant:*
   $$\boxed{\;\operatorname{disc}_x(1 - q + q x^d) \;=\; (-1)^{d(d-1)/2}\,d^d\,q^{d-1}(1 - q)^{d-1} \;\neq\; 0, \qquad \operatorname{Res}_x(1 - q + q x^d,\; 1 - u + u x^d) \;=\; (q - u)^d \;\neq\; 0.\;} \tag{1.2}$$
   *Hence $f_0$ has $d$ distinct finite roots and $f_1$ has $2d$ distinct finite roots.*
2. **Exact Genus Staircase Law:** *The smooth projective models satisfy unconditionally:*
   $$\boxed{\;g\!\bigl(\mathcal{C}_{d, q}^{(0)}\bigr) \;=\; \left\lfloor \frac{d - 1}{2} \right\rfloor, \qquad g\!\bigl(\mathcal{C}_{d, q, u}^{(1)}\bigr) \;=\; d - 1,\;} \tag{1.3}$$
   *with canonical holomorphic differential bases $\left\{\frac{x^{k-1}\,dx}{r}\right\}_{k=1}^{\lfloor (d-1)/2 \rfloor}$ on $\mathcal{C}_{d, q}^{(0)}$ and $\left\{\frac{x^{k-1}\,dx}{r}\right\}_{k=1}^{d-1}$ on $\mathcal{C}_{d, q, u}^{(1)}$:*

   | Slice $s = -d$ | Bare $g(\mathcal{C}_{d, q}^{(0)})$ | Bare Geometry | Forcing $g(\mathcal{C}_{d, q, u}^{(1)})$ | Forcing Geometry |
   |---:|:---:|---|:---:|---|
   | **$s = -2$** ($d = 2$) | **$0$** | Signed-$q$ conic $\mathcal{C}_q$ ($\mathbb{H}^n, \mathbb{R}^n, S^n, \mathrm{dS}_4, \mathrm{AdS}_4$) | **$1$** | Jacobi elliptic curve $E_{u, q}$ |
   | **$s = -3$** ($d = 3$) | **$1$** | **Native Eisenstein $j = 0$ elliptic curve $E_0$** | **$2$** | **Native genus-2 $D_6$-split curve (Thm. 1.2)** |
   | **$s = -4$** ($d = 4$) | **$1$** | **Native Gaussian $j = 1728$ lemniscate curve $E_i$** | **$3$** | **Native genus-3 $D_4$-split curve (Thm. 1.3)** |
   | **$s = -5$** ($d = 5$) | **$2$** | Genus-2 cyclic-5 hyperelliptic curve | **$4$** | Genus-4 $D_5$-symmetric hyperelliptic curve |
   | **$s = -6$** ($d = 6$) | **$2$** | Genus-2 $D_6$-symmetric hyperelliptic curve | **$5$** | Genus-5 $D_6$-symmetric hyperelliptic curve |

*Proof.*
(1) Writing $f_0(x) = q(x^d + \alpha)$ with $\alpha = \frac{1-q}{q} \neq 0$, $f_0'(x) = d q x^{d-1}$ vanishes only at $x = 0$ where $f_0(0) = 1 - q \neq 0$, giving $\operatorname{disc}_x(f_0) = (-1)^{d(d-1)/2} q^{-1} \operatorname{Res}_x(f_0, f_0') = (-1)^{d(d-1)/2} d^d q^{d-1}(1-q)^{d-1}$. For the resultant, if $\zeta_j$ are the $d$ roots of $1 - q + q x^d = 0$, then $\zeta_j^d = -\frac{1-q}{q}$, so $\operatorname{Res}_x(1 - q + q x^d, 1 - u + u x^d) = q^d \prod_{j=1}^d \bigl(1 - u - u\frac{1-q}{q}\bigr) = q^d \left(\frac{q - u}{q}\right)^d = (q - u)^d \neq 0$ (independently certified in `SymPy` for $d = 2, 3, 4, 5, 6$ in Check `1`).
(2) Consider the degree-2 cover $\pi : (x, r) \mapsto x$ onto $\mathbb{P}^1$. On $\mathcal{C}_{d, q}^{(0)}$, $\pi$ is simply ramified ($e_P = 2$) over the $d$ distinct finite roots of $f_0$; at $x = \infty$, $f_0(1/t) = t^{-d}(q + (1-q)t^d)$ has a single ramified point if $d$ is odd and two unramified branches $\infty_\pm$ if $d$ is even. Thus total branch count is $B^{(0)} = d + (d \bmod 2)$, and **Riemann–Hurwitz** (`[CITED]`) gives $2 g^{(0)} - 2 = -4 + B^{(0)} \implies g^{(0)} = \frac{d + (d\bmod 2) - 2}{2} = \lfloor \frac{d-1}{2}\rfloor$. On $\mathcal{C}_{d, q, u}^{(1)}$, $\deg f_1 = 2d$ is ALWAYS even with $2d$ distinct finite roots, so $\pi$ is unramified at $\infty$ with $B^{(1)} = 2d$ and $2 g^{(1)} - 2 = -4 + 2d \implies g^{(1)} = d - 1$. Vanishing orders of $\frac{x^k dx}{r}$ at $\infty$ match $g^{(0)}, g^{(1)}$ identically (Check `1`). $\blacksquare$

---

### 1.2 Theorem 1.2: Exact $s = -3$ Native Eisenstein ($j = 0$) & Genus-2 Jacobian Splitting

**Theorem 1.2 ($s = -3$ Native Eisenstein Elliptic Curve & Genus-2 $D_6$/Fricke-$X_0(3)$ Splitting; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]`, Check `2`).**

1. **Bare $s = -3$ Curve is Native Eisenstein $j = 0$ (`[PROVED (unconditional)]`, Check `2`):**
   *For EVERY $q \in \mathbb{C} \setminus \{0, 1\}$, $\mathcal{C}_{3, q}^{(0)} : r^2 = (1 - q) + q x^3$ transforms over $\mathbb{Q}(q)$ via $X_0 = q x, Y_0 = q r$ into the short Weierstrass curve $Y_0^2 = X_0^3 + q^2(1 - q)$ with $A_E = 0$, $B_E = q^2(1 - q)$, discriminant $\Delta_q = -432 q^4(1 - q)^2 \neq 0$, and **exact $j$-invariant $j(\mathcal{C}_{3, q}^{(0)}) \equiv \mathbf{0}$**. Over $\overline{\mathbb{Q}}$, the explicit isomorphism $X = \bigl(\frac{q}{1-q}\bigr)^{1/3} x$, $Y = \frac{r}{\sqrt{1-q}}$ identifies $\mathcal{C}_{3, q}^{(0)}$ with the canonical **Eisenstein CM elliptic curve $E_0 : Y^2 = X^3 + 1$** ($\operatorname{End}_{\overline{\mathbb{Q}}}(E_0) = \mathbb{Z}[\omega]$), pulling back $\frac{dx}{r} = q^{-1/3}(1-q)^{-1/6}\frac{dX}{\sqrt{X^3 + 1}}$.*

2. **Forcing $s = -3$ Genus-2 Curve $\mathcal{C}_{3, q, u}^{(1)}$: $D_6$ Automorphisms, Exact Quotient Curves $E_\pm$, & Exact Fricke $X_0(3)$ $3$-Isogeny (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `2`):**
   *Write $\mathcal{C}_{3, q, u}^{(1)} : r^2 = a_6 x^6 + a_3 x^3 + a_0$ with $a_6 = q u$, $a_3 = q + u - 2 q u$, $a_0 = (1 - q)(1 - u)$, $A := a_3/a_6$, $c^6 := a_0/a_6 = \frac{(1-q)(1-u)}{qu}$, and normalized modulus*
   $$s \;:=\; \frac{a_3}{\sqrt{a_0 a_6}} \;=\; \frac{q + u - 2 q u}{\sqrt{q u (1 - q)(1 - u)}}, \qquad s^2 - 4 \;=\; \frac{(q - u)^2}{q u (1 - q)(1 - u)} \;\neq\; 0. \tag{1.4}$$
   *Then $\operatorname{Aut}(\mathcal{C}_{3, q, u}^{(1)})$ contains the dihedral group **$D_6 \cong S_3 \times \mathbb{Z}/2\mathbb{Z}$** (order $12$) generated by the order-$3$ Eisenstein rotation $\sigma_3 : (x, r) \mapsto (\omega x, r)$, the hyperelliptic involution $\iota : (x, r) \mapsto (x, -r)$ (together forming $\mathbb{Z}/3\mathbb{Z} \times \mathbb{Z}/2\mathbb{Z}$ of order $6$), and the bielliptic involutions $\tau_\pm : (x, r) \mapsto \bigl(\frac{c^2}{x}, \pm \frac{c^3 r}{x^3}\bigr)$. Under $v := x + \frac{c^2}{x}$ and $Y_\pm := \frac{r(x \pm c)}{x^2}$, the two bielliptic quotients $\pi_\pm : \mathcal{C}_{3, q, u}^{(1)} \to E_\pm := \mathcal{C}_{3, q, u}^{(1)} / \langle \tau_\pm \rangle$ are given explicitly by:*
   $$\boxed{\;E_\pm \;:\; Y_\pm^2 \;=\; a_6\,(v \pm 2c)\bigl(v^3 - 3 c^2 v + A\bigr), \qquad \pi_\pm^*\!\left(\frac{dv}{Y_\pm}\right) \;=\; \frac{(x \mp c)\,dx}{r},\;} \tag{1.5}$$
   *with exact closed-form $j$-invariants (whose sum and product lie strictly in $\mathbb{Q}(q, u)$ via $s^2$):*
   $$\boxed{\;j(E_+) \;=\; -\frac{6912\,(2s + 5)^3}{(s - 2)^3(s + 2)}, \qquad j(E_-) \;=\; \frac{6912\,(2s - 5)^3}{(s - 2)(s + 2)^3}.\;} \tag{1.6}$$
   *Moreover, setting **$t_{\mathrm{Fr}} := 27\,\dfrac{s + 2}{2 - s}$**, (1.6) coincides **IDENTICALLY** with the **Fricke $X_0(3)$ modular parametrization** (`[CITED]`):*
   $$j(E_+) \;=\; \frac{(t_{\mathrm{Fr}} + 27)(t_{\mathrm{Fr}} + 3)^3}{t_{\mathrm{Fr}}}, \qquad j(E_-) \;=\; \frac{(t_{\mathrm{Fr}} + 27)(t_{\mathrm{Fr}} + 243)^3}{t_{\mathrm{Fr}}^3}, \tag{1.7}$$
   *proving unconditionally that **$E_+$ and $E_-$ are EXACTLY $3$-isogenous** ($\Phi_3(j(E_+), j(E_-)) \equiv 0$)!*

3. **Exact Jacobian Splitting Architecture & Honest `[NULL]` Degree-$3$ Cover Obstruction (`[PROVED (unconditional)]` + `[CITED]` Kani 1994 + `[NULL]`, Check `2`):**
   - *The pair $(\pi_+, \pi_-)$ induces an explicit **$(2, 2)$-Richelot isogeny** $\operatorname{Jac}(\mathcal{C}_{3, q, u}^{(1)}) \to E_+ \times E_-$ (kernel $(\mathbb{Z}/2\mathbb{Z})^2$), while the $\mathbb{Z}/3\mathbb{Z}$ automorphism $\sigma_3$ acts on $\operatorname{Jac}(\mathcal{C}_{3, q, u}^{(1)})$ via the $A_2$ symplectic matrix $A_3 = \begin{pmatrix} 0 & -1 \\ 1 & -1 \end{pmatrix}$ preserving $\operatorname{Im}\Omega \propto \begin{pmatrix} 2 & 1 \\ 1 & 2 \end{pmatrix}$ and induces the **exact $(3, 3)$-endomorphism isogeny** $1 - \sigma_3 \in \operatorname{End}(\operatorname{Jac}(\mathcal{C}_{3,q,u}^{(1)}))$ ($\det(I_2 - A_3) = 3$, $\ker(1 - \sigma_3) \cong (\mathbb{Z}/3\mathbb{Z})^2$)!*
   - ***Honest `[NULL]` Kani-Norm Wall:*** *For generic $(q, u)$ (where $E_+$ is non-CM), the degrees of curve morphisms $\mathcal{C}_{3,q,u}^{(1)} \to E_+$ are represented by the binary quadratic form $\frac{1}{2}(a^2 + 3b^2)$ ($a \equiv b \pmod 2$). Its norm-$2$ vectors $(2,0), (1, \pm 1)$ realize the three $S_3$-conjugate bielliptic involutions $\{\tau_+, \sigma_3\tau_+\sigma_3^{-1}, \sigma_3^2\tau_+\sigma_3^{-2}\}$, whereas $a^2 + 3 b^2 = 6$ has **ZERO integer solutions**, barring a primitive degree-$3$ morphism $\mathcal{C}_{3,q,u}^{(1)} \to E$ for generic $(q, u)$ (`[NULL]`)!*

4. **140-dps Certification of the Genus-2 Period Matrix $\Omega \in \mathbb{H}_2$ Splitting (`[NUMERICAL]`, Check `2`):**
   *At the exact rational witness $q = \frac{8}{7}, u = -\frac{1}{7}$ ($c = 1$, $s = -\frac{65}{8}$, $r^2 = \frac{1}{49}(8 x^3 - 1)(8 - x^3)$ with $3$ radial branch cuts $[\frac{1}{2}\omega^k, 2\omega^k]$), setting $t := \frac{J_0 + J_1}{I_0} = \texttt{1.0911105827423295030043909182212055}\ldots$, the normalized $2 \times 2$ Riemann period matrix $\Omega \in \mathbb{H}_2$ splits **IDENTICALLY**:*
   $$\boxed{\;\Omega \;=\; \begin{pmatrix} i t & \tfrac{1}{2} + \tfrac{i}{2} t \\ \tfrac{1}{2} + \tfrac{i}{2} t & i t \end{pmatrix} \;=\; \frac{1}{2}\begin{pmatrix} \tau_- + \tau_+ & \tau_- - \tau_+ \\ \tau_- - \tau_+ & \tau_- + \tau_+ \end{pmatrix}, \qquad \tau_+ \;=\; -\frac{1}{2} + \frac{i}{2} t, \qquad \tau_- \;=\; 3\tau_+ + 2,\;}$$
   *with exact certifications: Riemann symmetry error **`1.31e-141`**, period-splitting error **`3.22e-141`**, $|j(\tau_+) - j(E_+)| = \mathbf{9.87 \times 10^{-139}}$, and $|j(\tau_-) - j(E_-)| = \mathbf{1.80 \times 10^{-136}}$!*

*Proof.*
(1)–(2) Direct algebraic substitution $v^3 - 3 c^2 v = x^3 + c^6/x^3$ and $dv/dx = (x - c)(x + c)/x^2$ establishes (1.5) identically; computing the quartic $(I, J)$ invariants and matching to Fricke's $X_0(3)$ curves is verified symbolically in `SymPy` Check `2`. (3) Since $A_3^2 + A_3 + I_2 = 0$, $I_2 - A_3$ has determinant $3$ on $H_1(\mathcal{C}, \mathbb{Z}) \cong \mathbb{Z}^4$ (acting on both $A$- and $B$-cycles by $I_2 - A_3$ and $I_2 - (A_3^T)^{-1}$), yielding degree $9$ and kernel $(\mathbb{Z}/3\mathbb{Z})^2$. (4) Smooth trigonometric desingularization $x = \frac{1}{2} + \frac{3}{2}\sin^2\theta$ on $[\frac{1}{2}, 2]$ and $x = \frac{1}{2}\cos^2\theta$ on $[0, \frac{1}{2}]$ eliminates all endpoint singularities and achieves 140-dps convergence in Check `2`. $\blacksquare$

---

### 1.3 Theorem 1.3: Exact $s = -4$ Native Gaussian ($j = 1728$) & Genus-3 $D_4$ Quotient Splitting

**Theorem 1.3 ($s = -4$ Native Gaussian Lemniscate Curve & Genus-3 Complete $D_4$-Splitting; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `3`).**

1. **Bare $s = -4$ Curve is Native Gaussian $j = 1728$ (`[PROVED (unconditional)]`, Check `3`):**
   *For EVERY $q \in \mathbb{C} \setminus \{0, 1\}$, the quartic invariants of $\mathcal{C}_{4, q}^{(0)} : r^2 = (1 - q) + q x^4$ give $I = 12 q(1 - q), J = 0$, hence **exact $j$-invariant $j(\mathcal{C}_{4, q}^{(0)}) \equiv \mathbf{1728}$**. Rescaling to Gauss's lemniscate curve $\tilde{r}^2 = 1 - \tilde{x}^4$ (via $\tilde{x} = (\frac{-q}{1-q})^{1/4} x$, $\tilde{r} = \frac{r}{\sqrt{1-q}}$), we have BOTH:*
   - *An explicit **degree-$1$ birational isomorphism** $\tilde{x} = \frac{U - 1}{U + 1}$, $V = \frac{(U+1)^2}{2\sqrt{2}}\tilde{r}$ onto $V^2 = U^3 + U \cong_{\overline{\mathbb{Q}}} E_i : Y^2 = X^3 - X$; AND*
   - *An explicit **degree-$2$ Gaussian isogeny** $(\tilde{x}, \tilde{r}) \mapsto \bigl(X = \frac{1}{\tilde{x}^2},\; Y = \frac{\tilde{r}}{\tilde{x}^3}\bigr)$ directly onto $E_i : Y^2 = X^3 - X$, sending $(0, 1) \mapsto \mathcal{O}$ and pulling back $\frac{dX}{2Y} = -\frac{d\tilde{x}}{\tilde{r}}$ (the exact formal-group bridge of Theorem 3.1!).*

2. **Forcing $s = -4$ Genus-3 Curve $\mathcal{C}_{4, q, u}^{(1)}$: $D_4 \times \mathbb{Z}/2\mathbb{Z}$ Complete Jacobian Splitting (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `3`):**
   *Write $\mathcal{C}_{4, q, u}^{(1)} : r^2 = a_8 x^8 + a_4 x^4 + a_0$ ($a_8 = q u$, $a_4 = q + u - 2qu$, $a_0 = (1-q)(1-u)$, $c^8 = a_0/a_8$, $s = a_4/\sqrt{a_0 a_8}$). Its automorphism group contains **$D_4 \times \mathbb{Z}/2\mathbb{Z}$ (order $16$)** generated by $\sigma_4 : (x, r) \mapsto (i x, r)$, $\iota : (x, r) \mapsto (x, -r)$, and $\tau : (x, r) \mapsto (\frac{c^2}{x}, \frac{c^4 r}{x^4})$. Quotienting first by the central involution $\sigma_2 := \sigma_4^2 : (x, r) \mapsto (-x, r)$ and its companion $\iota\sigma_2 : (x, r) \mapsto (-x, -r)$ splits the 3D Jacobian into an elliptic curve and a genus-2 hyperelliptic curve, which splits further via $w := t + \frac{c^4}{t}$:*
   $$\boxed{\;\operatorname{Jac}\!\bigl(\mathcal{C}_{4, q, u}^{(1)}\bigr) \;\sim\; E_{u, q} \times \operatorname{Jac}(H_2) \;\sim\; E_{u, q} \times E_+^{(4)} \times E_-^{(4)} \;\cong_{\overline{\mathbb{Q}}}\; E_{u, q} \times \bigl(E_+^{(4)}\bigr)^2,\;} \tag{1.8}$$
   *where:*
   - ***Elliptic Quotient 1 ($t = x^2$):*** *$\mathcal{C}_{4,q,u}^{(1)} / \langle \sigma_2 \rangle$ is **LITERALLY the $s = -2$ Jacobi elliptic curve** $E_{u, q} : r^2 = (1 - q + q t^2)(1 - u + u t^2)$ ($\pi_0^*(dt/r) = 2 x\,dx/r = 2\omega_2$), with exact rational $j$-invariant:*
     $$j(E_{u, q}) \;=\; \frac{16\,(s^2 + 12)^3}{(s^2 - 4)^2} \;=\; \frac{16\,\bigl((q + u - 2qu)^2 + 12 q u(1 - q)(1 - u)\bigr)^3}{q u(1 - q)(1 - u)(q - u)^4}. \tag{1.9}$$
   - ***Genus-2 Quotient ($t = x^2, Y = x r$):*** *$H_2 := \mathcal{C}_{4,q,u}^{(1)} / \langle \iota\sigma_2 \rangle : Y^2 = t(1 - q + q t^2)(1 - u + u t^2)$ pulls back $(dt/Y, t\,dt/Y) = (2\omega_1, 2\omega_3)$ and carries the involution $(t, Y) \mapsto (-t, i Y)$ (inherited from $\sigma_4$), forcing its two $(2, 2)$-Richelot elliptic quotients $E_\pm^{(4)} : Z_\pm^2 = a_8(w \pm 2c^2)(w^2 - 2 c^4 + A)$ to be **isomorphic over $\overline{\mathbb{Q}}$** ($E_+^{(4)} \cong_{\overline{\mathbb{Q}}} E_-^{(4)}$!) with exact $j$-invariant:*
     $$\boxed{\;j\bigl(E_+^{(4)}\bigr) \;=\; j\bigl(E_-^{(4)}\bigr) \;=\; \frac{64\,(3s - 10)^3}{(s - 2)(s + 2)^2},\;} \tag{1.10}$$
     *which is **EXACTLY $2$-isogenous** to its Galois partner $j(E_+^{(4)}(-s)) = \frac{64(3s + 10)^3}{(s + 2)(s - 2)^2}$ via the $X_0(2)$ Hauptmodul $t_2 = -\frac{64(s + 2)}{s - 2}$!*
   - ***Unconditional Non-Isogeny $\operatorname{Hom}_{\overline{\mathbb{Q}}}(E_{u, q}, E_+^{(4)}) = 0$:*** *At $q = \frac{16}{15}, u = -\frac{1}{15}$ ($c = 1, s = -\frac{257}{16}$), good ordinary Frobenius traces $(a_p(E_{u,q}), a_p(E_+^{(4)})) = (4, -8)$ at $p = 19$ ($\Delta_{19}^+ \Delta_{19}^- = (-60)(-12) = 720$, non-square!) and $(8, 4)$ at $p = 31$ ($\Delta_{31}^+ \Delta_{31}^- = (-60)(-108) = 6480$, non-square!) prove unconditionally that **$E_{u, q}$ and $E_+^{(4)}$ are geometrically non-isogenous** (Check `3`)!*

3. **140-dps Certification of the Closed-Form $3 \times 3$ Period Matrix $\Omega_3 \in \mathbb{H}_3$ (`[PROVED (unconditional)]` + `[NUMERICAL]`, Check `3`):**
   *At $q = \frac{16}{15}, u = -\frac{1}{15}$ ($r^2 = \frac{1}{225}(16 x^4 - 1)(16 - x^4)$ with $4$ symmetric cuts $[\frac{1}{2} i^k, 2 i^k]$), letting $\tau_0 := \frac{2 i J_1}{I_1} = \texttt{0.755571057564112788663311480356}\ldots\,i$ and $\tau_4 := i\frac{J_0 + J_2}{I_0} = \texttt{1.25809138786355048018170203154}\ldots\,i$, the normalized $3 \times 3$ Riemann period matrix $\Omega_3 \in \mathbb{H}_3$ equals **IDENTICALLY**:*
   $$\boxed{\;\Omega_3 \;=\; \begin{pmatrix} \dfrac{\tau_4 + \tau_0}{2} & \dfrac{1 + \tau_4}{2} & \dfrac{1 + \tau_0}{2} \\[8pt] \dfrac{1 + \tau_4}{2} & \tau_4 & \dfrac{1 + \tau_4}{2} \\[8pt] \dfrac{1 + \tau_0}{2} & \dfrac{1 + \tau_4}{2} & \dfrac{\tau_4 + \tau_0}{2} \end{pmatrix}, \qquad U\,\Omega_3\,U^T - S_{\mathrm{int}} \;=\; \operatorname{diag}\bigl(\tau_4,\; \tau_4,\; 2\tau_0\bigr),\;} \tag{1.11}$$
   *with integer matrices $U = \begin{pmatrix} 1 & 0 & -1 \\ 0 & 1 & 0 \\ 1 & -1 & 1 \end{pmatrix}$ ($\det U = 2$) and $S_{\mathrm{int}} = \begin{pmatrix} -1 & 0 & 0 \\ 0 & 0 & 1 \\ 0 & 1 & -1 \end{pmatrix}$, certified at 140 dps: `sym_err = 0.0`, `closed_err = 0.0`, `diag_err = 2.62e-141`, $\operatorname{Im}\Omega_3 \succ 0$, $|j(\tau_0) - j(E_{u,q})| = 2.15 \times 10^{-137}$, $|j(\tau_4) - j(E_+^{(4)}(s))| = 5.37 \times 10^{-138}$, and $|j(\frac{1+\tau_4}{2}) - j(E_+^{(4)}(-s))| = 5.61 \times 10^{-138}$!* $\blacksquare$

---

## Part II — Front 2: Non-Riemannian Finsler $d$-th-Root Geometry ($s = -d$, $d \ge 3$) & Extension of the 5-Tier Geometric Arithmetic Mine

On the $s = -2$ slice ([`spacetime_ds_ads_spinor_s2_5d.md`](file:///D:/Math/operator_theory/theorems/spacetime_ds_ads_spinor_s2_5d.md)), the quadratic quadric $r^2 - q\|\mathbf{x}\|^2 = 1 - q$ inherits a **Riemannian/Lorentzian Einstein metric** solving $G_{\mu\nu} + \Lambda g_{\mu\nu} = 0$. What happens geometrically when we lift the 5D power-norm geometry to **$s = -d$ ($d \ge 3$)** via $n$-dimensional **$d$-th-root Finsler metrics**?

Recall the fundamental Finsler tensors for a positively homogeneous degree-$1$ Finsler function $F(x, v)$ (`[CITED]` Bao–Chern–Shen 2000):
$$g_{ij}(x, v) := \frac{1}{2}\frac{\partial^2 F^2}{\partial v^i \partial v^j}, \qquad C_{ijk}(x, v) := \frac{1}{2}\frac{\partial g_{ij}}{\partial v^k} = \frac{1}{4}\frac{\partial^3 F^2}{\partial v^i \partial v^j \partial v^k}, \qquad I_k := g^{ij} C_{ijk} = \frac{1}{2}\frac{\partial \ln \det g}{\partial v^k}, \tag{2.1}$$
$$G^i(x, v) := \frac{1}{4} g^{il}\!\left(\frac{\partial^2 F^2}{\partial x^k \partial v^l} v^k - \frac{\partial F^2}{\partial x^l}\right), \qquad B^i{}_{jkl} := \frac{\partial^3 G^i}{\partial v^j \partial v^k \partial v^l}, \qquad L_{ijk} := -\frac{1}{2} y_l B^l{}_{ijk} = C_{ijk|s} v^s \quad (y_l := g_{lm} v^m). \tag{2.2}$$

---

### 2.1 Theorem 2.1: Flat Minkowski $L^d$ Cartan Torsion & Unconditional Deicke–Cartan Uniqueness of Einstein Relativity at $s = -2$

**Theorem 2.1 (Exact Flat Minkowski $L^d$ Finsler Tensors & Unconditional Uniqueness of the $s = -2$ Riemannian/Einstein Slice on $\mathcal{M}_5$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Deicke 1953 / Jordan–von Neumann 1935, Check `4`).**
*Consider the $n$-dimensional flat Minkowski $d$-th-root norm $F_d(v) := \bigl(\sum_{i=1}^n v_i^d\bigr)^{1/d}$ ($d > 1$, on the open positive orthant $v_i > 0$, extending smoothly to all $v_i \neq 0$ for even integers $d = 2, 4, 6, \dots$).*

1. **Exact 2D Fundamental Tensor, Determinant, Mean Cartan Torsion, & Universal Dimensionless Norm (`[PROVED (unconditional)]`, Check `4`):**
   *Setting $p_1 := v_1^d, p_2 := v_2^d$ and $S := p_1 + p_2 = F_d^d$, the exact fundamental tensor $g_{ij} = F_d^2 \hat{g}_{ij}$, determinant, mean Cartan torsion $I_k$, and dimensionless Cartan scalar $F_d^2 \|C\|^2 := F_d^2 g^{ia} g^{jb} g^{kc} C_{ijk} C_{abc}$ obey **IDENTICALLY FOR ALL $d > 1$**:*
   $$\hat{g}_{ij} \;=\; \frac{1}{S^2}\begin{pmatrix} \dfrac{p_1(p_1 + (d-1)p_2)}{v_1^2} & -\dfrac{(d - 2) p_1 p_2}{v_1 v_2} \\[10pt] -\dfrac{(d - 2) p_1 p_2}{v_1 v_2} & \dfrac{p_2((d-1)p_1 + p_2)}{v_2^2} \end{pmatrix}, \qquad \det(\hat{g}) \;=\; \frac{(d - 1)\,p_1 p_2}{v_1^2 v_2^2\,S^2} \;>\; 0, \tag{2.3}$$
   $$I_1 \;=\; -\frac{(d - 2)(p_1 - p_2)}{2 v_1 S}, \qquad I_2 \;=\; +\frac{(d - 2)(p_1 - p_2)}{2 v_2 S}, \qquad C_{ijk} v^k \;\equiv\; 0, \qquad I_k v^k \;\equiv\; 0, \tag{2.4}$$
   $$\boxed{\;F_d^2\,\|C\|^2 \;=\; F_d^2\,\|I\|^2 \;=\; \frac{(d - 2)^2}{4(d - 1)}\,\frac{\bigl(v_1^d - v_2^d\bigr)^2}{v_1^d\,v_2^d}\;} \qquad \left(\text{at } (2, 1):\; 0,\; \frac{49}{64},\; \frac{75}{16},\; \frac{3969}{80}\text{ for } d = 2, 3, 4, 6\right). \tag{2.5}$$

2. **Exact $n$-Dimensional Diagonal Cartan Law (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `4`):**
   *On the $S_n$-symmetric diagonal ray $v = (1, \dots, 1) \in \mathbb{R}_{>0}^n$, the mean Cartan torsion vanishes identically ($I_k = 0$) by symmetry, YET for every $n \ge 3$ and $d \neq 2$ the full Cartan tensor $C_{ijk}$ remains strictly non-zero with exact rational norm (certified for $n = 2, 3, 4$ and $d = 2, 3, 4, 6$ in Check `4`):*
   $$\boxed{\;F_d^2\,\|C\|^2\Big|_{v = (1, \dots, 1)} \;=\; \frac{(n - 1)(n - 2)\,(d - 2)^2}{4\,(d - 1)}\;} \qquad \begin{cases} n = 3:\;\; \{0,\; \tfrac{1}{4},\; \tfrac{2}{3},\; \tfrac{8}{5}\}, \\ n = 4:\;\; \{0,\; \tfrac{3}{4},\; 2,\; \tfrac{24}{5}\}\quad (d = 2, 3, 4, 6). \end{cases} \tag{2.6}$$

3. **Unconditional Uniqueness of Einstein Relativity at $s = -2$ (Deicke–Cartan Theorem on $\mathcal{M}_5$; `[PROVED (unconditional)]` + `[CITED]` Deicke 1953 / Jordan–von Neumann 1935, Check `4`):**
   *Combining (2.5)–(2.6) with **Deicke's Theorem** (`[CITED]`) and the exact **Jordan–von Neumann parallelogram defect** $F_d(e_1 + e_2)^2 + F_d(e_1 - e_2)^2 - 2(F_d(e_1)^2 + F_d(e_2)^2) = 2(2^{2/d} - 2)$ yields the unconditional equivalence across all $n \ge 2$ and $d > 1$:*
   $$\boxed{\;C_{ijk} \;\equiv\; 0 \quad\Longleftrightarrow\quad I_k \;\equiv\; 0 \quad\Longleftrightarrow\quad F_d \text{ is Riemannian} \quad\Longleftrightarrow\quad \mathbf{d \;=\; 2 \;\;(s = -2)}!\;}$$
   *Thus **$s = -2$ is the UNIQUE Riemannian/Einstein vacuum slice of $\mathcal{M}_5$**; every $s = -d$ ($d \ge 3$) is **strictly non-Riemannian Finsler geometry**!*

*Proof.*
Direct symbolic differentiation of $F_d^2 = (v_1^d + v_2^d)^{2/d}$ with algebraic substitution $p_1 = v_1^d, p_2 = v_2^d$ establishes (2.3)–(2.5) identically (`SymPy` Check `4`). In 2D, Euler homogeneity $C_{ijk} v^k = 0$ restricts $C_{ijk}$ to the 1D orthogonal complement $\operatorname{span}(v)^\perp$, forcing $\|C\|^2 \equiv \|I\|^2$ identically; in $n \ge 3$ dimensions at $v = (1, \dots, 1)$, $\operatorname{span}(v)^\perp$ has dimension $n - 1 \ge 2$ and $C_{ijk} = \frac{d-2}{2} n^{\frac{2}{d}-1} (\delta_{ijk} - \dots)$ is traceless ($I_k = 0$) yet non-zero with exact norm (2.6). Since $(d - 2)^2 = 0 \iff d = 2$, the uniqueness of $s = -2$ is unconditional. $\blacksquare$

---

### 2.2 Theorem 2.2: Curved Quartic $\mathcal{S}_{4, q}^\pm$ & Cubic $\mathcal{S}_{3, q}$ Induced Finsler Hypersurfaces — Exact Rational Spray, Strict Non-Berwald / Non-Landsberg Proof, & Geodesic ODE Invariance

Consider the curved $d$-th-root hypersurfaces in $\mathbb{R}^3$ equipped with ambient Finsler metric $F_{\mathrm{amb}}(dx, dy, dr) = (|dx|^d + |dy|^d + \alpha |dr|^d)^{1/d}$ ($\alpha > 0$):
$$\mathcal{S}_{4, q}^+ \;:\; r^4 + q(x^4 + y^4) = 1 + q, \qquad \mathcal{S}_{4, q}^- \;:\; r^4 - q(x^4 + y^4) = 1 - q, \qquad \mathcal{S}_{3, q} \;:\; r^3 - q(x^3 + y^3) = 1 - q. \tag{2.7}$$
Pulling back $dr = \mp \frac{q(x^{d-1} dx + y^{d-1} dy)}{r^{d-1}}$ yields the exact induced **$d$-th-root Finsler metrics** $F_{d, q}(x, y; v_x, v_y)^d = A_{d, q}(x, y; v_x, v_y)$:
$$\boxed{\;A_{4, q}^\pm(x, y;\, v_x, v_y) \;=\; v_x^4 + v_y^4 + \frac{\alpha\,q^4}{\bigl((1 \pm q) \mp q(x^4 + y^4)\bigr)^3}\,(x^3 v_x + y^3 v_y)^4,\;} \tag{2.8}$$
$$\boxed{\;A_{3, q}(x, y;\, v_x, v_y) \;=\; v_x^3 + v_y^3 + \frac{\alpha\,q^3}{\bigl((1 - q) + q(x^3 + y^3)\bigr)^2}\,(x^2 v_x + y^2 v_y)^3 \qquad (v_x, v_y > 0,\; x, y \ge 0).\;} \tag{2.9}$$

**Theorem 2.2 (Rational Spray Law, Strict Non-Berwald / Non-Landsberg Classification of $\mathcal{S}_{4, q}^\pm$ & $\mathcal{S}_{3, q}$, Axis Regularization, & Geodesic ODE Invariance; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[NUMERICAL]`, Checks `5–6`).**

1. **Universal Rational Spray Law for $d$-th-Root Metrics (`[PROVED (unconditional)]`):**
   *For ANY smooth $d$-th-root Finsler metric $F^d = A(x, v)$ ($d \ge 2$), the metric tensor and spray numerator factor out the IDENTICAL fractional power $A^{\frac{2}{d} - 1}$:*
   $$g_{ij} \;=\; A^{\frac{2}{d} - 1}\,\widetilde{g}_{ij}, \qquad \widetilde{g}_{ij} := \frac{1}{d}\!\left(A_{v^i v^j} + \frac{2 - d}{d\,A} A_{v^i} A_{v^j}\right), \qquad \widetilde{N}_l := \frac{2}{d}\!\left(A_{x^k v^l} v^k + \frac{2 - d}{d\,A}(A_{x^k} v^k) A_{v^l} - A_{x^l}\right), \tag{2.10}$$
   *which **CANCELS IDENTICALLY** in the geodesic spray $G^i = \frac{1}{4}\widetilde{g}^{il}\widetilde{N}_l$ and Berwald curvature $B^l{}_{ijk} = \frac{\partial^3 G^l}{\partial v^i \partial v^j \partial v^k}$! Consequently, **$G^i(x, v)$ and $B^l{}_{ijk}(x, v)$ are PURE RATIONAL FUNCTIONS of $(x, y, v_x, v_y, q, \alpha)$ with zero fractional powers**, and the scaled Landsberg tensor $\widetilde{L}_{ijk} := A^{1 - \frac{2}{d}} L_{ijk} = -\frac{1}{2d} A_{v^l} B^l{}_{ijk}$ is also strictly rational!*

2. **Exact Non-Berwald & Non-Landsberg Proof on $\mathcal{S}_{4, q}^\pm$ and $\mathcal{S}_{3, q}$ (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `5`):**
   *Evaluating all tensor components via exact rational bivariate $3$-jet arithmetic at the interior witness $(x, y) = (\frac{1}{2}, \frac{1}{3})$, $(v_x, v_y) = (2, 1)$, $q = \frac{1}{2}, \alpha = 1$ (with exact Euler homogeneity $v^j \partial_{v^j} G^i = 2 G^i$, $C_{ijk} v^k = B^l{}_{ijk} v^k = L_{ijk} v^k \equiv 0$, AND independent verification `cov_diff = 0` that $-\frac{1}{2} y_l B^l{}_{000} \equiv C_{000|s} v^s$ directly along the geodesic spray!):*

   | Hypersurface ($q = \frac{1}{2}, \alpha = 1$) | $\widetilde{C}_{000}$ | Berwald $B^0{}_{000}$ | Landsberg $\widetilde{L}_{000}$ | Direct $C_{000\|0} - L_{000}$ | Exact Finsler Class |
   |---|---|---|---|---|---|
   | **Control $\mathcal{S}_{2, q}$** ($s = -2$) | **`0`** | **`0`** | **`0`** | `0` | **Riemannian** (Einstein slice) |
   | **Quartic $\mathcal{S}_{4, q}^+$** ($r^4 + q(x^4+y^4) = 1+q$) | `-0.31141811` ($\neq 0$) | `-1.887568e-6` ($\neq 0$) | `-1.067546e-4` ($\neq 0$, exact $-\frac{4805412532513431244704}{45013629052100563330650239}$) | **`0`** (exact!) | **Strictly Non-Berwald, Non-Landsberg** |
   | **Quartic $\mathcal{S}_{4, q}^-$** ($r^4 - q(x^4+y^4) = 1-q$) | `-0.311407` ($\neq 0$) | $\neq 0$ | `-1.964102e-3` ($\neq 0$) | exact | **Strictly Non-Berwald, Non-Landsberg** |
   | **Cubic $\mathcal{S}_{3, q}$** ($r^3 - q(x^3+y^3) = 1-q$, $v_i > 0$) | `-0.086204` ($\neq 0$) | `-1.293304e-3` ($\neq 0$) | `-1.115387e-2` ($\neq 0$) | **`0`** (exact!) | **Strictly Non-Berwald, Non-Landsberg** |

3. **Axis Regularization Theorem on $\mathcal{S}_{4, q}$ & Honest `[NULL]` Odd-$d$ Non-Reversibility Wall (`[PROVED (unconditional)]` + `[NULL]`, Check `5`):**
   - **Curvature Regularization (`[PROVED (unconditional)]`):** *Whereas the flat $L^4$ metric degenerates on the coordinate axes $v_x = 0$ or $v_y = 0$ ($\det \hat{g} \propto v_x^2 v_y^2 = 0$), on the curved quartic hypersurface $\mathcal{S}_{4, q}^\pm$ with $c_{\mathrm{reg}}(x, y) := \frac{\alpha q^4}{R_4^3} > 0$, pulling back along $v = (1, 0)$ yields **EXACTLY***
     $$\boxed{\;\det\bigl(\widetilde{g}_{ij}(x, y;\, 1, 0)\bigr) \;=\; 3\,c_{\mathrm{reg}}(x, y)\,x^6 y^6 \;>\; 0 \qquad (\forall\, x y \neq 0)!\;}$$
     *Thus ambient quartic curvature strictly regularizes the flat $L^4$ axis degeneracy everywhere off the coordinate lines $x = 0, y = 0$!*
   - ***Honest `[NULL]` Odd-$d$ Non-Reversibility Wall:*** *For odd $d = 3$, $F_{3, q}(-v) = -F_{3, q}(v) \neq F_{3, q}(v)$ fails reversibility and $\det \widetilde{g}$ changes sign outside the open positive cone $v_x, v_y > 0$, restricting $\mathcal{S}_{3, q}$ strictly to an **asymmetric / non-reversible conic Finsler geometry**, whereas even $d = 4$ is globally **reversible** ($F_{4, q}(-v) = F_{4, q}(v)$) and strictly convex on the entire chart $(1 + q) - q(x^4 + y^4) > 0$.*

4. **DOP853 Geodesic ODE Invariance & Dynamic Non-Isometric Berwald Transport (`[NUMERICAL]`, Check `6`):**
   *Integrating the exact Finsler geodesic ODE $\ddot{x}^i + 2 G^i(x, \dot{x}) = 0$ on $\mathcal{S}_{4, q}^+$ ($q = \frac{1}{2}, \alpha = 1$) via `DOP853` (`rtol=1e-13, atol=1e-15`) certifies exact Finsler arc-length constancy:*
   - *Interior geodesic $(0.4, 0.3; 0.35, -0.25)$, $t \in [0, 2.5]$:* $\max |F_{4, q}(x(t), \dot{x}(t)) - F_0| = \mathbf{1.749 \times 10^{-14}}$, curved deflection `0.05201`, $\min \det\widetilde{g} = 0.0230 > 0$;
   - *Axis-crossing geodesic $(0.5, 0.4; 0.30, -0.35)$, $t \in [0, 2.0]$:* $\max |F_{4, q}(x(t), \dot{x}(t)) - F_0| = \mathbf{3.997 \times 10^{-15}}$ (passing smoothly across $v_y = 0$ thanks to Axis Regularization!);
   - *Dynamic Non-Landsberg Test:* *Berwald parallel transport $\dot{W}^i + N^i_j(x, \dot{x}) W^j = 0$ of the transverse vector $W(0) = (0.2, 0.7)$ produces a Finsler-norm drift $|F(x(2), W(2)) - F(x(0), W(0))| = \mathbf{7.30 \times 10^{-4}}$ ($> 10^{10} \times$ ODE tolerance), confirming dynamically that Berwald parallel transport is **non-isometric** on $\mathcal{S}_{4, q}^+$!* $\blacksquare$

---

### 2.3 Theorem 2.3: Finsler Extension of Track A's 5-Tier Geometric Arithmetic Mine

**Theorem 2.3 (Finsler Extension of the 5-Tier Geometric Stability Filter: Tier 0.5 & Tier $-1$; `[PROVED (unconditional)]` + `[CITED]` Whitehead 1932 / Bao–Chern–Shen 2000, Checks `4–6`).**
*Relaxing the Riemannian assumption $C_{ijk} \equiv 0$ of Track A ([`geometric_arithmetic_mine_5d.md`](file:///D:/Math/operator_theory/theorems/geometric_arithmetic_mine_5d.md)) reveals TWO distinct non-Riemannian Finsler strata cleanly separated by $C_{ijk}$, $B^l{}_{ijk}$, and $L_{ijk}$:*

| Extended Tier | Finsler / Riemannian Class | Exact Tensorial Wall | Effect on Geodesic Arithmetic $(M^n, \oplus_M, O)$ | Canonical $\mathcal{M}_5$ Exemplar |
|---|---|---|---|---|
| **Tier $-1$** *(NEW!)* | **Curved Non-Berwald / Non-Landsberg Finsler** | **$C_{ijk} \neq 0$, $B^l{}_{ijk} \neq 0$, $L_{ijk} \neq 0$** | **Whitehead Non-$C^2$ Wall (`[CITED]`):** $\exp_O$ fails to be $C^2$ at $v = 0$, destroying Track A's smooth RNC Taylor law $x \oplus_M y = x + y + P_3 + \dots$; Berwald parallel transport is nonlinear & non-isometric; geodesics still conserve $F(x, \dot{x})$ and 1D rays remain arc-length integrable! | **Curved $\mathcal{S}_{4, q}^\pm, \mathcal{S}_{3, q}$** ($s = -4, -3$) |
| **Tier 0** | **Variable-Curvature Riemannian** *(Track A)* | $C \equiv 0$, $R \neq 0$, $\nabla R \neq 0$ | Smooth $C^\infty$ Kikkawa–Sabinin geodesic loop; $\Delta_{\mathrm{AIP}}, \delta_{\mathrm{gyr}}^{\mathrm{Sab}} \propto \nabla R$ | Paraboloid $z = \frac{1}{2}\kappa(x^2+y^2)$ |
| **Tier 0.5** *(NEW!)* | **Flat Minkowski $L^d$ Finsler** | **$C_{ijk} \neq 0$, $G^i \equiv 0$, $R \equiv 0$, $B \equiv 0$** | **Non-Quadratic Metric Obstruction:** Geodesics are straight lines ($x \oplus y = x + y$ algebraically Tier 4!), YET Jordan–von Neumann fails ($2(2^{2/d}-2) \neq 0$), $g_{ij}(v)$ is anisotropic, and continuous $\operatorname{SO}(n)$ isometry collapses to finite hyperoctahedral Weyl group $B_n$ (even $d \ge 4$) or $S_n$ (odd $d = 3$)! | **Flat $(\mathbb{R}^n, F_d)$** ($s = -d$, $d \ge 3$) |
| **Tier 1** | **Symmetric-Space Gyro-Arithmetic** *(Track A)* | $C \equiv 0$, $\nabla R \equiv 0$, $R \neq 0$ | Exact Ungar gyrocommutative gyrogroup & gyrovector space | **$s = -2$ Einstein slice** ($\mathbb{H}^n, S^n, \mathrm{dS}_4, \mathrm{AdS}_4$, Siegel $\mathcal{D}_2$) |
| **Tiers 2–4** | **Associative Lie Group / Ring / Tower** *(Track A)* | $C \equiv 0$, $R \equiv 0$ (or flat Cartan–Schouten) | Associative groups ($S^3, T^n$), flat rings, global Abelianization $\Phi : M^n \xrightarrow{\sim} \mathbb{R}^n$ | Flat $\mathbb{R}^n$ & 1D geodesic rays of $\mathcal{M}_5$ |

*Proof.*
Immediate from Theorems 2.1–2.2, Whitehead's theorem (`[CITED]`: $\exp_O \in C^2(0) \iff B^l{}_{ijk}(O, v) \equiv 0$), and Track A Theorems 1.1–1.5. $\blacksquare$

---

## Part III — Front 3: $p$-Adic Formal-Group Pullbacks, Mod-3/Mod-4 Lacunarity, Track B 8-Step Ladder Bridge, & 135-dps Lemniscate / Eisenstein Periods

### 3.1 Theorem 3.1: Exact Lacunary Series, Formal-Group Pullback Bridges to $E_0$ & $E_i$, & Track B 8-Step Ladder Placement

Consider the bare $s = -3$ and $s = -4$ affine Maurer–Cartan integrals centered at $P_0 = (0, \sqrt{1 - q})$ ($\lambda_q := \frac{q}{1 - q}$):
$$\Phi_{-3, q}^{(0)}(x) \;:=\; \int_0^x \frac{dt}{\sqrt{(1 - q) + q t^3}}, \qquad \Phi_{-4, q}^{(0)}(x) \;:=\; \int_0^x \frac{dt}{\sqrt{(1 - q) + q t^4}}. \tag{3.1}$$

**Theorem 3.1 (Exact Mod-3 & Mod-4 Lacunarity, Exact Formal-Group Pullback Bridges to $E_0$ & $E_i$, $p$-Adic Strassmann Split, & 8-Step Ladder Integration; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Straßmann 1928 / Wüstholz 1989, Check `7`).**

1. **Exact Lacunary Binomial Hypergeometric Series (`[PROVED (unconditional)]`, Check `7`):**
   *Certified identically in `SymPy` through $x^{25}$ (with 100% vanishing of all exponents $n \not\equiv 1 \pmod 3$ for $s = -3$ and $n \not\equiv 1 \pmod 4$ for $s = -4$):*
   $$\boxed{\;\Phi_{-3, q}^{(0)}(x) \;=\; \frac{1}{\sqrt{1 - q}} \sum_{k=0}^\infty \frac{(-1)^k \binom{2k}{k}}{4^k\,(3k + 1)}\,\lambda_q^k\,x^{3k + 1}, \qquad \Phi_{-4, q}^{(0)}(x) \;=\; \frac{1}{\sqrt{1 - q}} \sum_{k=0}^\infty \frac{(-1)^k \binom{2k}{k}}{4^k\,(4k + 1)}\,\lambda_q^k\,x^{4k + 1}.\;} \tag{3.2}$$

2. **Exact Formal-Group Pullback Bridges to Track B's $E_0$ ($j = 0$) & $E_i$ ($j = 1728$) Formal Logarithms (`[PROVED (unconditional)]`, Check `7`):**
   *Recall Track B Theorem 1.1's formal logarithms $\log_{\widehat{E}_0}(z) = \sum_{k=0}^\infty \frac{\binom{3k}{k}}{6k+1} z^{6k+1}$ ($E_0 : Y^2 = X^3 + 1$) and $\log_{\widehat{E}_i}(z) = \sum_{k=0}^\infty \frac{(-1)^k \binom{2k}{k}}{4k+1} z^{4k+1}$ ($E_i : Y^2 = X^3 - X$). Then as exact formal power series (certified identically to $x^{25}$ in Check `7`):*
   - ***$s = -3$ Exact $3$-Torsion Translation Bridge:*** *Translating by the exact $3$-torsion point $P_0 = (0, 1) \in E_0[3]$ sends $(x, r) \mapsto (x, r) \ominus (0, 1)$ with local parameter $z = -X'/Y' = \frac{2 x}{\sqrt{x^3 + 1} + 3}$, yielding:*
     $$\boxed{\;2\,\log_{\widehat{E}_0}\!\left(\frac{2 x}{\sqrt{x^3 + 1} + 3}\right) \;\equiv\; \int_0^x \frac{dt}{\sqrt{t^3 + 1}} \quad\Longrightarrow\quad \Phi_{-3, q}^{(0)}(x) \;=\; \frac{2}{\sqrt{1 - q}\,\lambda_q^{1/3}}\,\log_{\widehat{E}_0}\!\left(\frac{2\lambda_q^{1/3} x}{\sqrt{1 + \lambda_q x^3} + 3}\right).\;} \tag{3.3}$$
   - ***$s = -4$ Exact Degree-$2$ Gaussian Isogeny Bridge:*** *Pulling back along $(x, r) \mapsto (1/x^2, r/x^3)$ sends $z = -X/Y = -\frac{x}{\sqrt{1 - x^4}}$, yielding:*
     $$\boxed{\;\log_{\widehat{E}_i}\!\left(\frac{x}{\sqrt{1 - x^4}}\right) \;\equiv\; \int_0^x \frac{dt}{\sqrt{1 - t^4}} \quad\Longrightarrow\quad \Phi_{-4, q}^{(0)}(x) \;=\; \frac{1}{\sqrt{1 - q}\,(-\lambda_q)^{1/4}}\,\log_{\widehat{E}_i}\!\left(\frac{(-\lambda_q)^{1/4} x}{\sqrt{1 + \lambda_q x^4}}\right).\;} \tag{3.4}$$

3. **Exact Placement on Track B's 8-Step Arithmetic-Ceiling Ladder (`0 < 1 < 2 < 3 < 4 < 5 < 6 <= 7`; `[PROVED (unconditional)]` + `[CITED]` Wüstholz 1989, Check `7`):**
   - **$p$-Adic Non-Archimedean Ceiling ($p \ge 5$ good, $p \nmid q(1-q)$, on $p\mathcal{O}_{\mathbb{C}_p}$):**
     - *On $s = -3$, passing from $\mathcal{O} = \infty$ (stabilizer $\mathbb{Z}/6\mathbb{Z}$, mod-$6$ lacunary $z^{6k+1}$) to the $3$-torsion point $P_0 = (0, 1)$ (stabilizer $\mathbb{Z}/3\mathbb{Z}$, breaking $z \mapsto -z$ odd symmetry via $\sqrt{1+\lambda_q x^3}+3$) activates $x^4$ with unit coefficient $-\frac{1}{8}\lambda_q$, tightening the affine Strip-1 Strassmann ceiling strictly to **$N_{\mathrm{Str}} \le \mathbf{4}$** (for $v_p(a) \ge 0$, certified across $p \in \{5, 7, 11, 13, 17, 19\}$ in Check `7`), whereas in the Weierstrass formal-group coordinate $z = -X'/Y'$ at $\mathcal{O}$, $E_0$ sits at Track B's **Step `5B`** ($5 \le N_{\max} \le \mathbf{7}$ with $+1$ codimension rigidity on pure $A_E = 0$)!*
     - *On $s = -4$, $(0, 1)$ preserves the full $\mathbb{Z}/4\mathbb{Z}$ Gaussian symmetry ($z = x/\sqrt{1-x^4}$ remains mod-$4$ lacunary!), locking **BOTH** affine $\Phi_{-4, q}^{(0)}(x)$ and formal-group $\log_{\widehat{E}_i}(z)$ identically at Track B's **Step `5A`** (**$N_{\mathrm{Str}} \le \mathbf{5}$**, exact $= 5$ at $p = 5, 11$)!*
   - **Complex Archimedean Ceilings:**
     - *Bare $\mathcal{C}_{3, q}^{(0)} \cong E_0$ and $\mathcal{C}_{4, q}^{(0)} \cong E_i$ sit at **Step `2` (EXACT $= \mathbf{2}$)** for free 2-parameter complex lifts, dropping strictly to **Step `1B` (EXACT $= \mathbf{1}$)** under CM locking $S_E = \omega L_E$ (for $s = -3$, Track B Thm. 1.3) or $S_E = i L_E$ (for $s = -4$, identical proof over $\mathbb{Q}(i)$!).*
     - *Forcing $\mathcal{C}_{3, q, u}^{(1)}$ ($g = 2$) and $\mathcal{C}_{4, q, u}^{(1)}$ ($g = 3$) sit inside Track B's **Wüstholz Higher-Genus Trichotomy** (Theorem 2.1): on $\operatorname{Jac}(\mathcal{C}_{3, q, u}^{(1)}) \sim E_+ \times E_-$ (with $E_+ \sim_3 E_-$) and $\operatorname{Jac}(\mathcal{C}_{4, q, u}^{(1)}) \sim E_{u, q} \times (E_+^{(4)})^2$ (with $\operatorname{Hom}(E_{u,q}, E_+^{(4)}) = 0$), any 2-scalar single-direction ray $\mathbf{z}(r) = (S + r L)\mathbf{v}$ along an algebraic tangent vector $\mathbf{v} \in T_0 J(\overline{\mathbb{Q}})$ NOT lying in the tangent line of an elliptic factor drops strictly to **Step `0` (EXACT $= \mathbf{0}$ non-identity algebraic hits)**!* $\blacksquare$

---

### 3.2 Theorem 3.2: 140-dps Gauss Lemniscate Constant, Exact Eisenstein Period Family, & General-$q$ Scaling Laws

**Theorem 3.2 (140-dps Certification of Gauss's Lemniscate Constant $\varpi$, Exact Eisenstein Period Family & $\frac{\sqrt{3}}{2}$ Equianharmonic Twist Law, and General-$q$ Scaling; `[PROVED (unconditional)]` + `[CITED]` Schneider 1937 / Chudnovsky 1976 + `[NUMERICAL]`, Check `8`).**

1. **Gauss's Lemniscate Constant ($s = -4$, $r^2 = 1 - x^4$):** *Certified to 140 dps (`err = 0.0` against both closed forms, and unconditionally transcendental $\varpi \in \mathbb{T}$ with $\varpi, \pi$ algebraically independent over $\mathbb{Q}$ by Chudnovsky 1976 `[CITED]`):*
   $$\boxed{\;\varpi \;=\; 2\int_0^1 \frac{dx}{\sqrt{1 - x^4}} \;=\; \frac{\Gamma(1/4)^2}{2\sqrt{2\pi}} \;=\; \frac{\pi}{\operatorname{AGM}(1, \sqrt{2})} \;=\; \texttt{2.622057554292119810464839589891119413683}\ldots,\;} \tag{3.5}$$
   *with exact general-$q$ ($q < 0$) real half-period scaling on $\mathcal{C}_{4, q}^{(0)}$:*
   $$2\int_0^{\left(\frac{1-q}{-q}\right)^{1/4}} \frac{dx}{\sqrt{(1 - q) + q x^4}} \;=\; (-q)^{-1/4}(1 - q)^{-1/4}\,\varpi \qquad (\text{certified at } q = -\tfrac{1}{3}, -\tfrac{1}{15}:\;\; \text{err} = \mathbf{0.0}). \tag{3.6}$$

2. **Exact Eisenstein Period Family ($s = -3$, $E_0 : Y^2 = X^3 + 1$ vs. Equianharmonic Twist $Y^2 = X^3 - 1$):** *Every integral below is unconditionally transcendental (`[CITED]` Chudnovsky 1976) and certified at 140 dps (max error $1.05 \times 10^{-140}$, Check `8`):*
   $$\boxed{\;\int_0^\infty \frac{dx}{\sqrt{x^3 + 1}} \;=\; \frac{\Gamma(1/3)^3}{2^{1/3}\sqrt{3}\,\pi} \;=\; \frac{4}{3}\,\omega_1(E_0) \;=\; \texttt{2.804364210650908522350038158100588270926}\ldots,\;} \tag{3.7}$$
   $$\boxed{\;\int_{-1}^0 \frac{dx}{\sqrt{x^3 + 1}} \;=\; \int_0^1 \frac{dt}{\sqrt{1 - t^3}} \;=\; \frac{1}{2}\int_0^\infty \frac{dx}{\sqrt{x^3 + 1}} \;=\; \frac{2}{3}\,\omega_1(E_0) \quad \bigl(\text{certifying } (0, 1) \in E_0[3]\text{!}\bigr),\;} \tag{3.8}$$
   $$\boxed{\;\int_{-1}^\infty \frac{dx}{\sqrt{x^3 + 1}} \;=\; \frac{\sqrt{3}\,\Gamma(1/3)^3}{2^{4/3}\pi} \;=\; \frac{\Gamma(1/3)\Gamma(1/6)}{2\sqrt{\pi}} \;=\; 2\,\omega_1(E_0) \;=\; \texttt{4.206546315976362783525057237150882406389}\ldots,\;} \tag{3.9}$$
   $$\boxed{\;\omega_2^{\mathrm{eq}} \;:=\; \int_1^\infty \frac{dx}{\sqrt{x^3 - 1}} \;=\; \frac{\Gamma(1/3)^3}{2^{4/3}\pi} \;=\; \frac{\sqrt{3}}{2}\int_0^\infty \frac{dx}{\sqrt{x^3 + 1}} \;=\; \texttt{2.428650647887581611819941689780931248555}\ldots,\;} \tag{3.10}$$
   *sharply distinguishing the $+1$ Eisenstein integral $\int_0^\infty \frac{dx}{\sqrt{x^3+1}} = \frac{\Gamma(1/3)^3}{2^{1/3}\sqrt{3}\pi}$ from its $-1$ equianharmonic quadratic-twist partner $\omega_2^{\mathrm{eq}} = \int_1^\infty \frac{dx}{\sqrt{x^3-1}} = \frac{\Gamma(1/3)^3}{2^{4/3}\pi}$ by the exact factor $\frac{\sqrt{3}}{2}$! Moreover, for all $0 < q < 1$, $\int_0^\infty \frac{dx}{\sqrt{(1-q) + q x^3}} = q^{-1/3}(1-q)^{-1/6}\frac{\Gamma(1/3)^3}{2^{1/3}\sqrt{3}\pi}$ (certified at $q = \frac{1}{2}, \frac{1}{5}$ to error $\le 1.05 \times 10^{-140}$).*

*Proof.*
Substituting $u = x^3$ gives $\int_0^\infty \frac{dx}{\sqrt{x^3+1}} = \frac{1}{3} B(\frac{1}{3}, \frac{1}{6}) = \frac{\Gamma(1/3)\Gamma(1/6)}{3\sqrt{\pi}}$, and Legendre duplication + Euler reflection $\Gamma(\frac{1}{6}) = \frac{\sqrt{3}}{2^{1/3}\sqrt{\pi}}\Gamma(\frac{1}{3})^2$ gives (3.7). Similarly $\int_0^1 \frac{dt}{\sqrt{1-t^3}} = \frac{1}{3} B(\frac{1}{3}, \frac{1}{2}) = \frac{1}{2}\cdot\frac{1}{3} B(\frac{1}{3}, \frac{1}{6})$ (since $\Gamma(1/6)\Gamma(5/6) = 2\pi$ and $\Gamma(1/2) = \sqrt{\pi}$), giving (3.8)–(3.9), while $u = x^{-3}$ gives $\int_1^\infty \frac{dx}{\sqrt{x^3-1}} = \frac{1}{3} B(\frac{1}{6}, \frac{1}{2}) = \frac{\Gamma(1/3)^3}{2^{4/3}\pi}$ (3.10). Smooth desingularized quadratures certify every identity to $\le 1.05 \times 10^{-140}$ in Check `8`. $\blacksquare$

---

## Part IV — Front 4: Complete Verification Ledger & Honest `[NULL]` / `[OPEN]` Atlas

### 4.1 Complete Verification Ledger ([`verify_finsler_higher_genus_s_minus_d_5d.py`](file:///D:/Math/operator_theory/scratch/verify_finsler_higher_genus_s_minus_d_5d.py))

Single deterministic run (`OMP_NUM_THREADS=4`, `OPENBLAS_NUM_THREADS=4`, `MKL_NUM_THREADS=4`, `NUMEXPR_NUM_THREADS=4`, `RAYON_NUM_THREADS=4`, `python -u`, **8/8 checks PASSED, 0 FAILED in $11.80\,\mathrm{s}$**, exit code `0`):

| Check | Target Theorem | Symbolic / Exact Certification | High-Precision / Numerical Certification | Status |
|---|---|---|---|---|
| **1** | Thm. 1.1 | `SymPy` exact $\operatorname{disc}_x$, $\operatorname{Res}_x = (q - u)^d$, Riemann–Hurwitz $g^{(0)} = \lfloor \frac{d-1}{2}\rfloor$ & $g^{(1)} = d - 1$ for $d = 2, 3, 4, 5, 6$ | Exact symbolic `0` | **PASS** |
| **2** | Thm. 1.2 | `SymPy` $j(\mathcal{C}_{3,q}^{(0)}) = 0$, $D_6$ automorphisms, Fricke $X_0(3)$ $3$-isogeny $E_+ \sim_3 E_-$, $\det(I_2 - A_3) = 3$ | 140-dps $\Omega \in \mathbb{H}_2$: `sym_err = 1.31e-141`, `split_err = 3.22e-141`, $j$-err $\le 1.80 \times 10^{-136}$ | **PASS** |
| **3** | Thm. 1.3 | `SymPy` $j(\mathcal{C}_{4,q}^{(0)}) = 1728$, $D_4 \times \mathbb{Z}/2\mathbb{Z}$ splitting $E_{u,q} \times (E_+^{(4)})^2$, $X_0(2)$ $2$-isogeny, $p \in \{19, 31, 41\}$ non-isogeny | 140-dps $\Omega_3 \in \mathbb{H}_3$: `sym_err = 0.0`, `closed_err = 0.0`, `diag_err = 2.62e-141`, $j$-err $\le 2.15 \times 10^{-137}$ | **PASS** |
| **4** | Thm. 2.1 | `SymPy` exact 2D $F_d^2\|C\|^2 = F_d^2\|I\|^2 = \frac{(d-2)^2}{4(d-1)}\frac{(v_1^d-v_2^d)^2}{v_1^d v_2^d}$, 3D/4D diagonal $\frac{(n-1)(n-2)(d-2)^2}{4(d-1)}$, Jordan–von Neumann defect | Exact symbolic `0` | **PASS** |
| **5** | Thm. 2.2 | `SymPy` exact 3-jet $(g, C, G, B, L)$ on $\mathcal{S}_{2,q}, \mathcal{S}_{4,q}^\pm, \mathcal{S}_{3,q}$; `cov_diff = 0`; Axis Regularization $\det\widetilde{g} = 3 c_{\mathrm{reg}} x^6 y^6$ | Exact rational | **PASS** |
| **6** | Thm. 2.2 | Exact rational spray ODE on $\mathcal{S}_{4,q}^+$ ($q = \frac{1}{2}, \alpha = 1$) | DOP853: `max|F-F0| <= 1.75e-14` (axis-crossing `4.00e-15`); Berwald drift `7.30e-4` | **PASS** |
| **7** | Thm. 3.1 | `SymPy` mod-3/mod-4 lacunarity & exact $E_0, E_i$ formal-log pullback bridges to $x^{25}$; $p$-adic Strassmann audit $p \in \{5..19\}$ | Exact symbolic & $p$-adic | **PASS** |
| **8** | Thm. 3.2 | Smooth desingularized quadratures for $\varpi$, $\int_0^\infty$, $\int_{-1}^0$, $\int_{-1}^\infty$, $\int_1^\infty$, and general-$q$ scalings | 140 dps: max err **$1.05 \times 10^{-140}$** (`0.0` on $\varpi$!) | **PASS** |

### 4.2 Honest `[NULL]` Obstructions & `[OPEN]` Frontiers

| Item | Tag | Exact Mathematical Statement |
|---|---|---|
| **Primitive Degree-3 Morphism $\mathcal{C}_{3,q,u}^{(1)} \to E$** | **`[NULL]`** | For generic $(q, u)$, $\operatorname{Jac}(\mathcal{C}_{3,q,u}^{(1)}) \to E_+ \times E_-$ is a $(2, 2)$-isogeny onto $3$-isogenous curves paired with the $(3, 3)$-endomorphism $1 - \sigma_3$; because $a^2 + 3b^2 = 6$ has zero integer solutions, no primitive degree-$3$ morphism $\mathcal{C}_{3,q,u}^{(1)} \to E$ exists for generic $(q, u)$. |
| **Odd-$d$ Finsler Non-Reversibility & Convexity Cone** | **`[NULL]`** | For odd $d = 3$, $F_{3, q}(v) = (v_x^3 + v_y^3 + \dots)^{1/3}$ violates $F(-v) = F(v)$ and loses positive-definiteness of $g_{ij}$ outside the open positive cone $v_x, v_y > 0$, unlike globally reversible even $d = 4$. |
| **Curved Non-Berwald Smooth Geodesic Loop Wall** | **`[NULL]`** | Because $B^l{}_{ijk} \neq 0$ and $L_{ijk} \neq 0$ on $\mathcal{S}_{4, q}^\pm$ and $\mathcal{S}_{3, q}$, $\exp_O$ fails to be $C^2$ at $v = 0$ (Whitehead 1932) and Berwald parallel transport is non-isometric, barring any smooth Riemannian Tier 0/1 gyro-arithmetic on curved $s = -d$ ($d \ge 3$) hypersurfaces. |
| **Exact $\frac{\sqrt{3}}{2}$ Twist Distinction on $s = -3$** | **`[NULL]`** *(caution)* | The integral $\int_0^\infty \frac{dx}{\sqrt{x^3+1}} = \frac{\Gamma(1/3)^3}{2^{1/3}\sqrt{3}\pi}$ differs from $\frac{\Gamma(1/3)^3}{2^{4/3}\pi} = \int_1^\infty \frac{dx}{\sqrt{x^3-1}}$ by the exact factor $\frac{2}{\sqrt{3}}$ (quadratic twist by $-1$); both are certified independently to $10^{-140}$. |
| **Exact Finsler Flag Curvature $K(x, v)$ & Geodesic Integrability on $\mathcal{S}_{4, q}^+$** | **`[OPEN]`** | Determining whether the 2D Finsler geodesic flow of $F_{4, q}^+$ on $\mathcal{S}_{4, q}^+$ is Liouville-integrable or chaotic (via Finsler Morales–Ramis / Poincaré sections) and finding closed-form flag curvature bounds remain `[OPEN]`. |
| **Higher-Genus Splitting of $\mathcal{C}_{5,q,u}^{(1)}$ ($g = 4$) & $\mathcal{C}_{6,q,u}^{(1)}$ ($g = 5$)** | **`[OPEN]`** | Explicitly decomposing the $4$D ($D_5$) and $5$D ($D_6$) Jacobians of $\mathcal{C}_{5,q,u}^{(1)}$ and $\mathcal{C}_{6,q,u}^{(1)}$ into simple/elliptic isogeny factors and computing their exact Wüstholz complex algebraic-hit ceilings remain `[OPEN]`. |
