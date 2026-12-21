# Beyond $s = -2$ in Ethan Louderback's 5D Master Space $\mathcal{M}_5$: The $s = -5$ Irreducible $\mathbb{Z}[\zeta_5] / \Omega_{\zeta_5}$ Abelian-Surface Lift, $s = -3$ Cubic Finsler Lightcones, $s \to -\infty$ Tropical Rank-Shift ($r \mapsto r - 1$), Global $J$-Inversion Duality, & Closing the $r > 2$ Gap

> *Direct foundations:* [`finsler_higher_genus_s_minus_d_5d.md`](file:///D:/Math/operator_theory/theorems/finsler_higher_genus_s_minus_d_5d.md) (exact $s = -d$ deformed curves $\mathcal{C}_{d, q}^{(0)}, \mathcal{C}_{d, q, u}^{(1)}$, genus staircase $g_0 = \lfloor\frac{d-1}{2}\rfloor, g_1 = d-1$, $s = -3$ Fricke $X_0(3)$ & $s = -4$ $E_{u,q}\times(E_+^{(4)})^2$ splittings, and Deicke–Cartan uniqueness of Einstein relativity at $s = -2$), [`siegel_h2_ramanujan_nesterenko_5d.md`](file:///D:/Math/operator_theory/theorems/siegel_h2_ramanujan_nesterenko_5d.md) (exact genus-2 Igusa ring $(\psi_4, \psi_6, \chi_{10}, \chi_{12})$ and the Dual Triple-Vanishing CM point $\Omega_{\zeta_5} \in \mathbb{H}_2$ where only $\chi_{10} \neq 0$), and [`geometric_arithmetic_mine_5d.md`](file:///D:/Math/operator_theory/theorems/geometric_arithmetic_mine_5d.md) (exact 5-tier geometric stability filter and Tier 3 unconditional Curvature–Distributivity No-Go Theorem).  
> *Verification script:* [`verify_beyond_s2_jacobian_tropical_5d.py`](file:///D:/Math/operator_theory/scratch/verify_beyond_s2_jacobian_tropical_5d.py) (**8/8 checks PASSED, 0 FAILED in $7.22\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` Fermat-quintic quotient & Galois/CM-type primitivity proofs across all odd primes $p \in [5..47]$, 155-dps `mpmath` Riemann period matrix $\Omega(H_5)$ & explicit $\operatorname{Sp}(4, \mathbb{Z})$ equivalence to $\Omega_{\zeta_5}$ (`5.856e-156`) with 145-dps Igusa triple-vanishing (`|chi10 - exact| = 1.65e-149`), exact `SymPy` Lorentzian cubic Fermat / Berwald–Moor / Bogoslovsky Finsler tensors & cubic dispersion, 155-dps Dixon elliptic functions $(\operatorname{sm}, \operatorname{cm})$ & associative cubic lightcone (`err <= 1.54e-154`), exact Maslov tropical bounds / curved $q$-limits / rank-shift tower, and exact $J$-inversion duality / astroid non-convexity / Mellin-oscillatory fiber certifications).

**Date:** 2026-12-21  
**Core Structural Synthesis:** Pushing Ethan Louderback's 5D Master Space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$ **across the entire $s$-axis beyond the unique Riemannian/Einstein slice $s = -2$** reveals four interlocking mathematical regimes that map out *exactly* where higher-rank arithmetic ($r > 2$) closes cleanly and where it hits unconditional `[NULL]` obstructions:

1. **Part I (Front 1 — The $s = -5$ Dimensional Jump: Irreducible 2D Abelian Surface $A_5$, Penrose $\mathbb{Z}[\zeta_5]$ CM, Siegel $\Omega_{\zeta_5}$ Bridge, & Universal Odd-Prime Jump Law):**
   - Proves unconditionally that for every $q \in \mathbb{C} \setminus \{0, 1\}$, the bare $s = -5$ slice $\mathcal{C}_{5, q}^{(0)} : r^2 = (1 - q) + q x^5$ of genus $g = 2$ is isomorphic over $\overline{\mathbb{Q}}$ to $H_5 : y^2 = x^5 - 1$, AND discovers the **exact $\mathbb{Q}$-rational Fermat Quintic Quotient Bridge** at $q = \frac{4}{5}$: the genus-$6$ Fermat quintic $F_5 : U^5 + V^5 = 1$ maps by degree-$2$ symmetric quotient $(t, r) = \bigl(\frac{1}{U+V}, \frac{U^2+V^2}{(U+V)^2}\bigr)$ *directly* onto $\mathcal{C}_{5, 4/5}^{(0)} : r^2 = \frac{1}{5} + \frac{4}{5} t^5$ (with $\operatorname{Jac}(F_5) \sim A_5^3$).
   - Proves unconditionally via $C_4$ Galois theory that **$A_5 = \operatorname{Jac}(H_5)$ is 100% irreducible (geometrically simple)** — contrasting sharply with $s = -2$ ($g=1$), $s = -3$ ($E_+ \times E_-$), $s = -4$ ($E_{u,q} \times (E_+^{(4)})^2$), and $s = -6$ ($\operatorname{Jac}(H_6) \sim E_0^2$) — because the unique quadratic subfield of $\mathbb{Q}(\zeta_5)$ is **real** $\mathbb{Q}(\sqrt{5})$ (discriminant $+5 > 0$, ZERO imaginary quadratic subfields!). Extends this to a **Universal Odd-Prime Simplicity Theorem** for all odd primes $p \ge 5$ ($\operatorname{Stab}_{(\mathbb{Z}/p\mathbb{Z})^\times}(\Phi_p) = \{1\}$ for $\Phi_p = \{1, \dots, \frac{p-1}{2}\}$, proving e.g. that $A_7 = \operatorname{Jac}(H_7)$ is a simple 3D Abelian threefold even though $\mathbb{Q}(\sqrt{-7}) \subset \mathbb{Q}(\zeta_7)$!).
   - Computes the exact canonical Riemann period matrix $\Omega(H_5) = \begin{pmatrix} \zeta_5 - 1 & \zeta_5 + \zeta_5^3 \\ \zeta_5 + \zeta_5^3 & -\zeta_5^4 \end{pmatrix} \in \mathbb{H}_2$ via 155-dps singularity-free quadrature (`err_I1 = err_I2 = 0.0`, `sym_err = 2.913e-156`), proves its **exact minimal $\operatorname{Sp}(4, \mathbb{Z})$ equivalence** to Gottschling's CM point $\Omega_{\zeta_5} = \Omega(H_5) + \operatorname{diag}(1, 0)$ via $T_{11} \in \operatorname{Sp}(4, \mathbb{Z})$ (`5.856e-156`) and a non-trivial symplectic $\gamma \in \operatorname{Sp}(4, \mathbb{Z})$ (`7.818e-156`), and certifies at 145 dps the Dual Triple-Vanishing $\psi_4 = \psi_6 = \chi_{12} = 0$ with ONLY $\chi_{10}(\Omega_{\zeta_5}) = +\frac{\Gamma(1/5)^{30}\Gamma(2/5)^{10}}{2^{32}\cdot 5^5 \cdot \pi^{30}} \neq 0$ (`1.65e-149`).
   - Resolves the **Abel–Jacobi Dimensional Jump** on $A_5$: $r = 1$ fails on the 1D curve $H_5$ (`[NULL]`), lifts to flat 2D abelian addition $+_{A_5}$ on $A_5 = \mathbb{C}^2/\Lambda_4$, gains associative distributive $r = 2$ multiplication by $\operatorname{End}(A_5) \cong \mathbb{Z}[\zeta_5]$ (via $M_{\zeta_5} \in \operatorname{Sp}(4, \mathbb{Z})$), and admits 2D CM $r = 3$ exponentiation $\exp_{\mathbb{C}^2}$ on the universal cover $\mathbb{C}^2$, while proving **unconditionally (`[NULL]`)** via BOTH lattice real-part jump ($\operatorname{Re}(\Lambda_4) \neq 0$) and $\pi_1$-homotopy rigidity that $r = 3$ CANNOT descend to a continuous or holomorphic binary operation on compact $A_5$.
2. **Part II (Front 2 — $s = -3$ Cubic Finsler Lightcones, Berwald–Moor & Bogoslovsky Anisotropic Relativity, & Exact 155-dps Dixon Elliptic Velocity Algebra):**
   - Computes **EXACTLY in `SymPy`** the Lorentzian $(1+1)$D Fermat-cubic Finsler metric $F_3(t, x) = (t^3 - x^3)^{1/3}$ ($\det g_3 = -\frac{2tx}{(t^3-x^3)^{2/3}} < 0$, nonzero Cartan torsion $F_3^2\|C\|^2 = -\frac{(t^3+x^3)^2}{8 t^3 x^3} \neq 0$ vs. $C_{ijk} \equiv 0$ at $s = -2$), the $(3+1)$D Berwald–Moor metric $F_{\mathrm{BM}} = (x_1 x_2 x_3 x_4)^{1/4}$ ($\det g_{\mathrm{BM}} = -\frac{1}{256} = \text{const} \implies I_k \equiv 0$ yet $C_{000} \neq 0$: pseudo-Finsler escape from Deicke's theorem!), and the $(1+1)$D Bogoslovsky metric $F_b = (t-x)^{(1+b)/2}(t+x)^{(1-b)/2}$ ($C_{000} \propto b(b^2-1)$, exact 1-parameter multiplicative boost invariance with asymmetric proper-time dilation!).
   - Proves the exact Weierstrass isomorphism ($g_2 = 0, g_3 = \frac{1}{27}$) and derives the **nonsingular rational Dixon addition law** on $u^3 + v^3 = 1$, certifying to **155 dps** $\operatorname{sm}^3(z) + \operatorname{cm}^3(z) = 1$, $K_3 = \frac{\Gamma(1/3)^3}{2\pi\sqrt{3}}$ (`2.331e-156`), Eisenstein $\mathbb{Z}[\omega]$ CM (`2.606e-156`), and the **exact associative timelike cubic lightcone** $t(\eta) = \operatorname{cm}(-\eta), x(\eta) = -\operatorname{sm}(-\eta)$ ($t^3 - x^3 = 1$, associativity `1.538e-154`, finite rapidity speed-of-light horizon $\eta \to K_3^-$ with $1 - v(\eta) \sim \frac{1}{3}(K_3 - \eta)^3$!).
   - Proves for the anisotropic cubic dispersion relation $E^3 - p^3 = m^3$ the exact subluminal group velocity $v_g = \frac{\partial E}{\partial p} = \frac{p^2}{E^2} \in [0, 1)$ and cubic Lorentz factor $\gamma_3(v_g) = (1 - v_g^{3/2})^{-1/3} = 1 + \frac{1}{3} v_g^{3/2} + \frac{2}{9} v_g^3 + O(v_g^{9/2})$ (exhibiting an explicit non-quadratic $O(v_g^{3/2})$ / low-momentum $O(u^2)$ deviation from Einstein special relativity).
3. **Part III (Front 3 — The $s \to -\infty$ Tropical Limit, Exact Global Rank-Shift $r \mapsto r - 1$, Curved $q$-Collapse, & Idempotency `[NULL]` Wall):**
   - Proves the exact Maslov Log-Sum-Exp semiring isomorphism $\psi_\beta(x) = e^{\beta x} : (\mathbb{R}, \boxplus_\beta, +) \xrightarrow{\sim} (\mathbb{R}_{>0}, +, \times)$ (associative & distributive for ALL $\beta > 0$) and sharp universal convergence bound $0 < (a \boxplus_\beta b) - \max(a, b) \le \frac{\ln 2}{\beta}$ (equality iff $a = b$).
   - Contrasts flat Maslov with curved $q \neq 0$ laws (which break distributivity at exact $O(q)$ at finite $\beta$), proving BOTH exact curved tropical limits: the **curved Maslov projective law** collapses to $\min(\max(a, b),\, 2 c_{\max} - \min(a, b))$ (exact box-closure $\max(a, b)$ on $a, b \le c_{\max}$ plus tropical reflection $2 c_{\max} - \min(a, b)$ on $a + b > 2 c_{\max}$!), while the **curved parallel-cap law** collapses to $\min(\max(a, b), c_{\max})$!
   - Proves the exact **Global Tropical Rank-Shift Ladder** $T_1 = \max, T_r = H_{r-1}$ ($\forall r \ge 2$) alongside the unconditional **Idempotency `[NULL]` Wall** (in any idempotent monoid, NO non-identity element can have an additive inverse — explaining the fundamental algebraic trade-off between curved loops and tropical semirings!).
4. **Part IV (Front 4 — Global $J$-Inversion Duality $s \mapsto -s$, Non-Convex Astroid Window $0 < |s| < 1$, Imaginary Mellin Fiber $s = it$, Complete 7-Regime $s$-Axis Phase Map, & Honest Synthesis on Closing $r > 2$).**

---

## 0. Epistemic Provenance Legend, Cited Theorems, & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph relying only on exact algebraic/Galois geometry, Finsler tensor calculus, elliptic-function theory, real/complex analysis, topology, and explicitly named proved theorems (§0.2). |
| **`[PROVED (conditional)]`** | Proof contingent on an explicitly named open conjecture (none required for any headline theorem here). |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact `SymPy` symbolic polynomial/Galois/Finsler/Weierstrass/series proofs or exact integer symplectic matrix verification in [`verify_beyond_s2_jacobian_tropical_5d.py`](file:///D:/Math/operator_theory/scratch/verify_beyond_s2_jacobian_tropical_5d.py). |
| **`[CITED]`** | Published theorem from the literature (§0.2) or verified repository monograph. |
| **`[NUMERICAL]`** | High-precision 60–155 dps `mpmath` certification ($\ge 140$ exact digits on all period/Igusa/Dixon certifications); never substitutes for an algebraic or topological proof. |
| **`[NULL]`** | Proved impossibility, algebraic/topological/convexity obstruction, or honest refutation of a naive claim. |
| **`[OPEN]`** | Open mathematical or physical problem cleanly isolated by our theorems (§4.4). |

### 0.2 External Theorems Cited (`[CITED]`)

| Label | Exact Statement & Scope Used Here | Provenance |
|---|---|---|
| **Hurwitz (1893) / Riemann–Roch** | A smooth projective curve $C$ of genus $g \ge 2$ has finite automorphism group $|\operatorname{Aut}(C)| \le 84(g-1)$ and admits NO algebraic group law; its Abel–Jacobi map embeds $C \hookrightarrow \operatorname{Jac}(C) \cong \mathbb{C}^g/\Lambda_{2g}$. | `[CITED]` |
| **Shimura–Taniyama (1961) / Koblitz–Rohrlich (1978)** | *Complex Multiplication of Abelian Varieties*: A CM abelian variety of CM type $(K, \Phi)$ is geometrically simple **if and only if** $\Phi$ is primitive ($\operatorname{Stab}_{\operatorname{Gal}(K/\mathbb{Q})}(\Phi) = \{1\}$, i.e., not lifted from any proper CM subfield); $\operatorname{Jac}(F_p)$ decomposes into Jacobians of the cyclotomic quotients $y^p = x^r(1-x)^s$. | `[CITED]` |
| **Igusa (1962–1964) / Gottschling (1961) / Thomae (1870)** | Even-weight genus-2 Siegel modular ring $M_{2*}(\operatorname{Sp}_4(\mathbb{Z})) = \mathbb{C}[\psi_4, \psi_6, \chi_{10}, \chi_{12}]$, Gottschling's order-5 fixed point $\Omega_{\zeta_5}$, and Thomae's formula linking $\chi_{10}$ to hyperelliptic discriminants and period determinants. | `[CITED]` |
| **Dixon (1890) / Conrad–Flajolet (2005)** | *On the doubly periodic functions arising out of the curve $x^3 + y^3 - 3\alpha xy = 1$*: Elliptic functions $(\operatorname{sm}, \operatorname{cm})$ satisfying $\operatorname{sm}^3 + \operatorname{cm}^3 = 1$, $\operatorname{sm}' = \operatorname{cm}^2$, $\operatorname{cm}' = -\operatorname{sm}^2$, with Eisenstein $\mathbb{Z}[\omega]$ CM and real period $3 K_3$. | `[CITED]` |
| **Deicke (1953) / Bogoslovsky (1977) / Berwald–Moor (1926, 1954)** | Positive-definite Finsler $I_k \equiv 0 \iff$ Riemannian (Deicke); pseudo-Finsler unimodular Berwald–Moor metric $(x_1 x_2 x_3 x_4)^{1/4}$ and Bogoslovsky $\operatorname{DISIM}_b(2)$ anisotropic relativistic metric. | `[CITED]` |
| **Litvinov–Maslov (1998) / Viro (2001)** | *Idempotent Mathematics and Maslov Dequantization*: Convergence of Log-Sum-Exp semirings $(\mathbb{R}, \boxplus_\beta, +)$ to the Max-Plus tropical semiring $(\mathbb{R}, \max, +)$ as $\beta = \hbar^{-1} \to +\infty$. | `[CITED]` |
| **Minkowski / Reverse Minkowski Inequality (1896)** | For $p \ge 1$, $\|u+v\|_p \le \|u\|_p + \|v\|_p$ (convex norm); for $0 < p < 1$, $\|u+v\|_p \ge \|u\|_p + \|v\|_p$ on $\mathbb{R}_{\ge 0}^n$ with strict inequality for non-proportional $u, v$ (non-convex quasi-norm). | `[CITED]` |

### 0.3 Master Theorem Index (`8/8` Checks Passed, `0` Failed in `7.22s`)

| Part & Theorem | Headline Result | Check (`8/8 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **$s = -5$ Curve Family, Exact Fermat Quintic Quotient Bridge ($q = \frac{4}{5}$), Galois Simplicity of $A_5$, & Universal Odd-Prime Simplicity Theorem:** $\mathcal{C}_{5,q}^{(0)} \cong_{\overline{\mathbb{Q}}} H_5$; $F_5 \to \mathcal{C}_{5,4/5}^{(0)}$ exact over $\mathbb{Q}$; $\operatorname{Jac}(F_5) \sim A_5^3$; $A_5$ simple ($\mathbb{Q}(\sqrt{5})$ real!); $\operatorname{Jac}(H_6) \sim E_0^2$; $A_p$ simple for ALL odd primes $p \ge 5$ (incl. $A_7$ despite $\mathbb{Q}(\sqrt{-7}) \subset \mathbb{Q}(\zeta_7)$!) | Check `1` (`SymPy` exact) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` |
| **I · Thm. 1.2** | **155-dps Riemann Period Matrix $\Omega(H_5)$ & Exact $\operatorname{Sp}(4, \mathbb{Z})$ Equivalence to $\Omega_{\zeta_5}$:** $\Omega(H_5) = \left(\begin{smallmatrix} \zeta_5-1 & \zeta_5+\zeta_5^3 \\ \zeta_5+\zeta_5^3 & -\zeta_5^4 \end{smallmatrix}\right)$ (`sym_err = 2.91e-156`), $\Omega(H_5) + \operatorname{diag}(1,0) = \Omega_{\zeta_5}$ (`5.86e-156`), explicit non-trivial $\gamma \in \operatorname{Sp}(4,\mathbb{Z})$ (`7.82e-156`), 145-dps Dual Triple-Vanishing $\psi_4=\psi_6=\chi_{12}=0$, ONLY $\chi_{10} \neq 0$ (`1.65e-149`) | Check `2` (145–155 dps + `SymPy`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **I · Thm. 1.3** | **Abel–Jacobi Dimensional Jump & Closing $r = 1, 2, 3$ on $A_5$ vs. `[NULL]` Compact Descent Wall:** $r=1$ `[NULL]` on 1D $H_5$ $\to$ flat 2D $+_{A_5}$ on $A_5$; Penrose $\mathbb{Z}[\zeta_5]$ $r=2$ via $M_{\zeta_5} \in \operatorname{Sp}(4,\mathbb{Z})$; universal-cover $\exp_{\mathbb{C}^2}$ $r=3$; unconditional `[NULL]` compact descent via $\operatorname{Re}(\Lambda_4) \neq 0$ AND $\pi_1$-homotopy rigidity | Check `2` | `[PROVED (unconditional)]` + `[NULL]` |
| **II · Thm. 2.1** | **$s = -3$ Cubic Finsler Lightcones, Berwald–Moor Unimodular Escape, Bogoslovsky Boosts, & Anisotropic Cubic Dispersion:** Exact Lorentzian $g_{ij}, \det g_3 = -\frac{2tx}{(t^3-x^3)^{2/3}}, F_3^2\|C\|^2 = -\frac{(t^3+x^3)^2}{8t^3x^3}$; Berwald–Moor $\det g_{\mathrm{BM}} = -\frac{1}{256}$ ($I_k \equiv 0, C_{ijk} \neq 0$); Bogoslovsky $C_{000} \propto b(b^2-1)$; $E^3-p^3=m^3 \implies v_g = p^2/E^2 \in [0,1)$, $\gamma_3(v_g) = (1-v_g^{3/2})^{-1/3}$ | Check `3` (`SymPy` exact) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **II · Thm. 2.2** | **155-dps Dixon Elliptic Functions $(\operatorname{sm}, \operatorname{cm})$, Eisenstein $\mathbb{Z}[\omega]$ CM, & Associative Timelike Cubic Lightcone:** Exact Weierstrass bridge ($g_2=0, g_3=\frac{1}{27}$); nonsingular rational addition law; $K_3 = \frac{\Gamma(1/3)^3}{2\pi\sqrt{3}}$ (`2.33e-156`); $t(\eta)=\operatorname{cm}(-\eta), x(\eta)=-\operatorname{sm}(-\eta)$ associative (`1.54e-154`) with finite-rapidity lightcone horizon $1 - v(\eta) \sim \frac{1}{3}(K_3-\eta)^3$ | Check `4` (`SymPy` + 155 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **III · Thm. 3.1** | **Maslov Tropical Limit, Sharp $\frac{\ln 2}{\beta}$ Universal Bound, Finite-$\beta$ Distributivity, & Curved $q \neq 0$ Tropical Collapse:** Exact $(\mathbb{R}, \boxplus_\beta, +) \cong (\mathbb{R}_{>0}, +, \times)$; $0 < a\boxplus_\beta b - \max(a,b) \le \frac{\ln 2}{\beta}$; curved $O(q)$ defect; exact curved limits $\min(\max(a,b), 2c_{\max}-\min(a,b))$ & $\min(\max(a,b), c_{\max})$ | Check `5` (`SymPy` + 80 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **III · Thm. 3.2** | **Global Tropical Rank-Shift Ladder ($T_r = H_{r-1}, r \ge 2$) & Unconditional Idempotency `[NULL]` Wall:** Exact rank shift $\max, +, \times, \uparrow, \dots$; tropical polynomials; ZERO non-identity inverses in any idempotent monoid | Check `6` (`SymPy` + 60 dps) | `[PROVED (unconditional)]` + `[NULL]` |
| **IV · Thm. 4.1–4.2** | **Global $J$-Inversion Duality ($s \leftrightarrow -s$), $s \to 0$ Geometric-Mean Pinch, Non-Convex Astroid Window ($0 < |s| < 1$), Imaginary Mellin Fiber ($s = it$), & Complete 7-Regime Phase Map + Honest $r > 2$ Synthesis** | Checks `7–8` (`SymPy` + 80 dps) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` + `[OPEN]` |

---

## Part I — Front 1: The $s = -5$ Dimensional Jump — Irreducible 2D Abelian Surface $A_5$, Penrose $\mathbb{Z}[\zeta_5]$ CM, & Siegel $\Omega_{\zeta_5}$ Bridge

Recall from [`finsler_higher_genus_s_minus_d_5d.md`](file:///D:/Math/operator_theory/theorems/finsler_higher_genus_s_minus_d_5d.md) Theorem 1.1 the bare and forcing 5D Master Space deformed-curve families at integer power-norm slice $s = -d$ ($d \ge 2$, $q \neq u \in \mathbb{C} \setminus \{0, 1\}$):
$$\mathcal{C}_{d, q}^{(0)} \;:\; r^2 \;=\; (1 - q) + q x^d \qquad \left(g = \left\lfloor\frac{d-1}{2}\right\rfloor\right), \qquad \mathcal{C}_{d, q, u}^{(1)} \;:\; r^2 \;=\; (1 - q + q x^d)(1 - u + u x^d) \qquad \bigl(g = d - 1\bigr). \tag{1.1}$$
At $s = -2$ ($d = 2$), the bare curve is a genus-$0$ conic and the forcing curve is the genus-$1$ Jacobi elliptic curve $E_{u, q}$. At $s = -3$ and $s = -4$, **EVERY** Jacobian — bare AND forcing — still splits completely into **1-dimensional elliptic curves**:
- $s = -3$: $\mathcal{C}_{3, q}^{(0)} \cong_{\overline{\mathbb{Q}}} E_0$ ($j = 0$) and $\operatorname{Jac}(\mathcal{C}_{3, q, u}^{(1)}) \sim E_+ \times E_-$ (Fricke $X_0(3)$ $3$-isogenous elliptic pair);
- $s = -4$: $\mathcal{C}_{4, q}^{(0)} \cong_{\overline{\mathbb{Q}}} E_i$ ($j = 1728$) and $\operatorname{Jac}(\mathcal{C}_{4, q, u}^{(1)}) \sim E_{u, q} \times (E_+^{(4)})^2$ (three 1D elliptic factors!).

At **$s = -5$ ($d = 5$)**, this 1-dimensional reducibility **SHATTERS PERMANENTLY**.

---

### 1.1 Theorem 1.1: The $s = -5$ Curve Family, Exact Fermat Quintic Quotient Bridge ($q = \frac{4}{5}$), Galois Simplicity of $A_5$, & Universal Odd-Prime Jump Law

**Theorem 1.1 ($s = -5$ Irreducible 2D Abelian Surface $A_5$, Fermat Quintic Bridge, & General $s = -d$ Splitting Pattern; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Shimura–Taniyama / Koblitz–Rohrlich, Check `1`).**

1. **Exact Bare $s = -5$ Identification & $\mathbb{Q}$-Rational Fermat Quintic Quotient Bridge (`[PROVED (unconditional)]`, Check `1`):**
   - *For EVERY $q \in \mathbb{C} \setminus \{0, 1\}$, the bare $s = -5$ curve $\mathcal{C}_{5, q}^{(0)} : r^2 = (1 - q) + q x^5$ (genus $g = \lfloor\frac{5-1}{2}\rfloor = \mathbf{2}$) is isomorphic over $\overline{\mathbb{Q}}$ to the canonical cyclic-$5$ hyperelliptic quintic*
     $$\boxed{\;H_5 \;:\; Y^2 \;=\; X^5 - 1 \qquad \bigl(\operatorname{Aut}(H_5) \cong \mathbb{Z}/10\mathbb{Z},\;\; g(H_5) = 2\bigr)\;} \tag{1.2}$$
     *via the explicit transformation $X = \left(\frac{q}{q - 1}\right)^{1/5} x$, $Y = \frac{r}{\sqrt{q - 1}}$.*
   - ***Exact Fermat Quintic Quotient Bridge at $q = \frac{4}{5}$:*** *The smooth projective **Fermat quintic** $F_5 : U^5 + V^5 = 1$ (genus $g(F_5) = \frac{(5-1)(5-2)}{2} = 6$) carries the symmetric involution $\iota_{\mathrm{sym}} : (U, V) \mapsto (V, U)$ (with $6$ fixed points: $2U^5 = 1$ plus $[1 : -1 : 0]$ at infinity, Riemann–Hurwitz $2(6) - 2 = 2(2g'-2) + 6 \implies g' = 2$). Using the exact polynomial identity*
     $$5(U + V)\bigl(U^2 + V^2\bigr)^2 \;=\; 4\bigl(U^5 + V^5\bigr) + (U + V)^5, \tag{1.3}$$
     *the degree-$2$ $\mathbb{Q}$-rational quotient morphism*
     $$\boxed{\;\pi_{\mathrm{sym}} \;:\; F_5 \longrightarrow \mathcal{C}_{5,\, 4/5}^{(0)}, \qquad (U, V) \longmapsto \left(t = \frac{1}{U + V},\;\; r = \frac{U^2 + V^2}{(U + V)^2}\right)\;} \tag{1.4}$$
     *maps $F_5$ **EXACTLY OVER $\mathbb{Q}$** onto the bare 5D Master Space curve $\mathcal{C}_{5, 4/5}^{(0)} : r^2 = \frac{1}{5} + \frac{4}{5} t^5 \cong_{\overline{\mathbb{Q}}} H_5$! Moreover, the $6$-dimensional space $H^0(F_5, \Omega^1) = \operatorname{span}\{\omega_{a, b} = U^{a-1} V^{b-5}\,dU : a, b \ge 1,\; a+b \le 4\}$ partitions cleanly into **three disjoint $2$-dimensional subspaces** pulled back from the Koblitz–Rohrlich quotients $C_{5; 1, s} : v^5 = u(1 - u)^s$ ($s = 1, 2, 3$), with $\sigma_5$-eigenvalue CM types $\{1, 2\}$, $\{1, 3\} = 3\cdot\{1, 2\}$, and $\{1, 2\}$ (all in a single $\operatorname{Gal}(\mathbb{Q}(\zeta_5)/\mathbb{Q})$-orbit!), proving:*
     $$\boxed{\;\operatorname{Jac}(F_5) \;\sim\; A_5 \times A_5 \times A_5 \;=\; A_5^3, \qquad A_5 \;:=\; \operatorname{Jac}(H_5).\;} \tag{1.5}$$

2. **Unconditional Galois Proof of Irreducibility (Geometric Simplicity) of $A_5 = \operatorname{Jac}(H_5)$ (`[PROVED (unconditional)]`, Check `1`):**
   *The $2$-dimensional Abelian surface $A_5 = \operatorname{Jac}(H_5)$ is **100% IRREDUCIBLE (geometrically simple over $\mathbb{C}$)** — it admits **NO** non-trivial isogeny splitting $A_5 \sim E_1 \times E_2$ into $1$-dimensional elliptic curves!*

3. **General $s = -d$ ($d = 5, 6, 7, \dots$) Splitting Pattern & Universal Odd-Prime Jump Theorem (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Shimura–Taniyama, Check `1`):**
   - **Composite $s = -6$ ($d = 6$, $g = 2$) SPLITS COMPLETELY:** *On $H_6 : y^2 = x^6 - 1$, the involutions $\sigma(x, y) = (-x, y)$ and $\iota\sigma(x, y) = (-x, -y)$ yield elliptic quotients $y^2 = t^3 - 1$ ($j = 0$) and $Y^2 = t^4 - t$ ($I = 0, J = -27 \implies j = 0$), proving $\operatorname{Jac}(H_6) \sim E_0 \times E_0$ (two copies of the $s = -3$ Eisenstein curve!). Similarly $H_9 : y^2 = x^9 - 1$ ($g = 4$) covers $y^2 = u^3 - 1 \cong E_0$ ($u = x^3$) and splits off $E_0$.*
   - **Universal Odd-Prime Simplicity Theorem ($s = -p$ for EVERY odd prime $p \ge 5$):** *For EVERY odd prime $p \ge 5$, the bare $s = -p$ slice $\mathcal{C}_{p, q}^{(0)} \cong_{\overline{\mathbb{Q}}} H_p : y^2 = x^p - 1$ has genus $g_p = \frac{p-1}{2}$ and CM type $\Phi_p = \left\{1, 2, \dots, \frac{p-1}{2}\right\} \subset (\mathbb{Z}/p\mathbb{Z})^\times$ (eigenvalues of $\sigma_p^*(x^{k-1} dx/y) = \zeta_p^k x^{k-1} dx/y$). Its Galois stabilizer is **TRIVIAL** ($\operatorname{Stab}_{(\mathbb{Z}/p\mathbb{Z})^\times}(\Phi_p) = \{1\}$) for EVERY odd prime $p \ge 5$! Consequently, by Shimura–Taniyama (`[CITED]`), **$A_p := \operatorname{Jac}(H_p)$ is a GEOMETRICALLY SIMPLE $\frac{p-1}{2}$-dimensional Abelian variety with CM by $\mathbb{Z}[\zeta_p]$**!*
   - ***Sharp $s = -7$ ($d = 7$) Subtlety:*** *Unlike $\mathbb{Q}(\zeta_5)$, the cyclotomic field $\mathbb{Q}(\zeta_7)$ **DOES** contain an imaginary quadratic subfield $\mathbb{Q}(\sqrt{-7})$ (fixed by the quadratic-residue subgroup $\mathrm{QR}_7 = \{1, 2, 4\}$). Nevertheless, $H_7 : y^2 = x^7 - 1$ realizes the CM type $\Phi_7 = \{1, 2, 3\} \neq \{1, 2, 4\}$, whose stabilizer is $\{1\}$ — making **$A_7 = \operatorname{Jac}(H_7)$ a genuinely SIMPLE $3$-dimensional Abelian threefold** (contrast the Klein quartic $y^7 = x(1-x)^2$, which realizes $\{1, 2, 4\}$ and splits as $E_{\mathbb{Q}(\sqrt{-7})}^3$)!*

*Proof.*
(1) Direct algebraic substitution verifies $Y^2 - (X^5 - 1) = (r^2 - ((1-q) + q x^5))/(q - 1)$ and $r^2 - (\frac{1}{5} + \frac{4}{5} t^5) = -\frac{4(U^5 + V^5 - 1)}{5(U+V)^5}$ identically (`SymPy` Check `1`). For $C_{5;1,s} : v^5 = u(1-u)^s$ ($u = U^5, v = U V^s$), the subgroup $\{(U, V) \mapsto (\zeta_5^{-sl} U, \zeta_5^l V)\}$ leaves $\omega_{a, b} = U^{a-1} V^{b-5} dU$ invariant iff $b \equiv s a \pmod 5$, yielding the exact partition $\{(1,1),(2,2)\}$ ($s=1$, eigs $\{1,2\}$), $\{(1,2),(3,1)\}$ ($s=2$, eigs $\{1,3\}$), and $\{(1,3),(2,1)\}$ ($s=3$, eigs $\{1,2\}$), proving (1.5).

(2) **Direct Elementary Galois Proof of Simplicity of $A_5$:** The automorphism $\sigma_5(X, Y) = (\zeta_5 X, Y)$ induces a ring embedding $\mathbb{Q}(\zeta_5) \hookrightarrow \operatorname{End}^0(A_5)$. Suppose for contradiction that $A_5$ is not simple, so $A_5 \sim E_1 \times E_2$ over $\mathbb{C}$.
- *Case A ($E_1 \not\sim E_2$):* Then $\operatorname{End}^0(A_5) \cong \operatorname{End}^0(E_1) \times \operatorname{End}^0(E_2)$, where each factor is a field of $\mathbb{Q}$-dimension $1$ or $2$. Since $\mathbb{Q}(\zeta_5)$ is a field of degree $4$, any nonzero ring homomorphism $\mathbb{Q}(\zeta_5) \to R_1 \times R_2$ must inject into at least one factor $R_i$, impossible since $\dim_{\mathbb{Q}} R_i \le 2 < 4$.
- *Case B ($E_1 \sim E_2 =: E$):* Then $\operatorname{End}^0(A_5) \cong M_2(D)$ where $D := \operatorname{End}^0(E)$ is either $\mathbb{Q}$ or an imaginary quadratic field $K = \mathbb{Q}(\sqrt{-m})$ ($m > 0$).
  - If $D = \mathbb{Q}$, every matrix in $M_2(\mathbb{Q})$ has minimal polynomial over $\mathbb{Q}$ of degree $\le 2$, contradicting $[\mathbb{Q}(\zeta_5) : \mathbb{Q}] = 4$.
  - If $D = K = \mathbb{Q}(\sqrt{-m})$, let $L \cong \mathbb{Q}(\zeta_5)$ be its image inside $M_2(K)$. The commutative subalgebra $L \cdot K \subseteq M_2(K)$ generated by $L$ and the center $K \cdot I_2$ is a commutative $K$-subalgebra of $M_2(K)$, hence has $\dim_K(L \cdot K) \le 2$ (a matrix in $M_2(K)$ has minimal polynomial over $K$ of degree $\le 2$, so a field extension of $K$ inside $M_2(K)$ has degree $\le 2$). Since $[L : \mathbb{Q}] = 4$, this forces $K \subset L$ (so $[L : K] = 2$ and $K$ is a quadratic subfield of $\mathbb{Q}(\zeta_5)$!). **HOWEVER**, $\operatorname{Gal}(\mathbb{Q}(\zeta_5)/\mathbb{Q}) \cong (\mathbb{Z}/5\mathbb{Z})^\times \cong C_4$ has a **UNIQUE** subgroup of index $2$, namely $\{\pm 1\}$, whose fixed field is the **REAL** quadratic field $\mathbb{Q}(\zeta_5 + \zeta_5^{-1}) = \mathbb{Q}(\sqrt{5})$ (minimal polynomial $\eta^2 + \eta - 1 = 0$, discriminant $+5 > 0$). Thus $\mathbb{Q}(\zeta_5)$ contains **NO imaginary quadratic subfield $K$**, contradiction! Hence $A_5$ is unconditionally simple.

(3) For any odd prime $p = 2m + 1 \ge 5$ ($m \ge 2$) and any $a \in \{2, \dots, m\}$, set $k := \lfloor \frac{p}{2a} \rfloor + 1$. Since $a \ge 2$, $k \le \lfloor \frac{2m+1}{4} \rfloor + 1 = \lfloor \frac{m}{2} \rfloor + 1 \le m = \frac{p-1}{2}$ (equality at $m = 2$; strict for $m \ge 3$), so $k \in \Phi_p$. Yet $\frac{p}{2} = a \cdot \frac{p}{2a} < a k \le \frac{p}{2} + a \le \frac{p}{2} + \frac{p-1}{2} = p - \frac{1}{2} < p$, placing $a k \bmod p \in \{\frac{p+1}{2}, \dots, p-1\} = (\mathbb{Z}/p\mathbb{Z})^\times \setminus \Phi_p$. And if $a \in \{\frac{p+1}{2}, \dots, p-1\}$, then $1 \in \Phi_p \implies a \cdot 1 = a \notin \Phi_p$. Thus $\operatorname{Stab}_{(\mathbb{Z}/p\mathbb{Z})^\times}(\Phi_p) = \{1\}$ for EVERY odd prime $p \ge 5$ (independently checked for all $13$ primes $p \in [5..47]$ in Check `1`). $\blacksquare$

---

### 1.2 Theorem 1.2: Exact 155-dps Riemann Period Matrix $\Omega(H_5)$ & Exact $\operatorname{Sp}(4, \mathbb{Z})$ Equivalence to $\Omega_{\zeta_5}$

**Theorem 1.2 (Exact Period Matrix of $H_5 : y^2 = x^5 - 1$, Exact $\operatorname{Sp}(4, \mathbb{Z})$ Bridge to $\Omega_{\zeta_5}$, & 145-dps Dual Triple-Vanishing; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` at 145–155 dps, Check `2`).**

1. **Exact Beta-Function & Quadrature Periods (`[PROVED (unconditional)]` + `[NUMERICAL]` at 155 dps, Check `2`):**
   *Let $\omega_1 := \frac{dx}{\sqrt{x^5 - 1}}$ and $\omega_2 := \frac{x\,dx}{\sqrt{x^5 - 1}}$ be the canonical basis of $H^0(H_5, \Omega^1)$, with branch points $e_k = \zeta_5^k$ ($k = 0, 1, 2, 3, 4$, $\zeta_5 = e^{2\pi i/5}$). On each radial segment $[0, \zeta_5^k]$ (sheet $y = i\sqrt{1 - x^5}$), the analytic desingularization $x = \zeta_5^k \sin^2\theta$ ($\theta \in [0, \pi/2]$) evaluates:*
   $$\int_0^{\zeta_5^k} \omega_m \;=\; -i\,\zeta_5^{m k}\,I_m \quad (m = 1, 2), \qquad I_1 = \frac{1}{5} B\!\left(\frac{1}{5}, \frac{1}{2}\right), \qquad I_2 = \frac{1}{5} B\!\left(\frac{2}{5}, \frac{1}{2}\right), \tag{1.6}$$
   *with 155-dps quadrature matching exact Beta values to **`err_I1 = 0.0`, `err_I2 = 0.0`**!*

2. **Canonical Symplectic Basis & Exact Period Matrix $\Omega(H_5) \in \mathbb{H}_2$ (`[PROVED (unconditional)]` + `[NUMERICAL]` at 155 dps, Check `2`):**
   *Let $\gamma_k \in H_1(H_5, \mathbb{Z})$ ($k = 0, 1, 2, 3, 4$; $\sum_{k=0}^4 \gamma_k = 0$) be the closed loop encircling the sector $[e_k, 0, e_{k+1}]$ (so $\int_{\gamma_k} \omega_m = -2i(\zeta_5^{m(k+1)} - \zeta_5^{mk}) I_m$ and intersection matrix $(\gamma_i \cdot \gamma_j)_{0 \le i, j \le 3}$ is skew-tridiagonal with $+1$ on the superdiagonal). Choosing the canonical symplectic basis*
   $$A_1 = \gamma_0, \qquad A_2 = \gamma_2, \qquad B_1 = \gamma_1 + \gamma_3, \qquad B_2 = \gamma_3 \qquad \bigl(P_{\mathrm{symp}} M_{\mathrm{int}} P_{\mathrm{symp}}^T = J_4\bigr), \tag{1.7}$$
   *the transcendental Beta scalars $(-2i I_1, -2i I_2)$ cancel **IDENTICALLY** in $\Omega(H_5) := \Omega_A^{-1} \Omega_B$, producing the exact pure-cyclotomic Riemann period matrix in $\mathbb{H}_2$:*
   $$\boxed{\;\Omega(H_5) \;=\; \begin{pmatrix} \zeta_5 - 1 & \zeta_5 + \zeta_5^3 \\ \zeta_5 + \zeta_5^3 & -\zeta_5^4 \end{pmatrix} \;\in\; \mathbb{H}_2 \qquad \bigl(\text{155-dps }\texttt{sym\_err = 2.913e-156},\;\; \det\operatorname{Im}\Omega(H_5) = 0.77254249\ldots > 0\bigr).\;} \tag{1.8}$$

3. **Exact $\operatorname{Sp}(4, \mathbb{Z})$ Equivalence to Gottschling's $\Omega_{\zeta_5}$ & Dual Triple-Vanishing Certification (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` at 145–155 dps, Check `2`):**
   *$\Omega(H_5)$ differs from Gottschling's Siegel CM point $\Omega_{\zeta_5} = \begin{pmatrix} \zeta_5 & \zeta_5 + \zeta_5^3 \\ \zeta_5 + \zeta_5^3 & -\zeta_5^4 \end{pmatrix}$ of [`siegel_h2_ramanujan_nesterenko_5d.md`](file:///D:/Math/operator_theory/theorems/siegel_h2_ramanujan_nesterenko_5d.md) Theorem 2.2 by a **SINGLE integral symplectic translation** $T_{11} \in \operatorname{Sp}(4, \mathbb{Z})$ (shearing $B_1 \mapsto B_1 + A_1$, automorphy determinant $= 1$), AND equivalently by the non-trivial $\operatorname{Sp}(4, \mathbb{Z})$ element $\gamma$:*
   $$\boxed{\;T_{11} \cdot \Omega(H_5) \;=\; \Omega(H_5) + \begin{pmatrix} 1 & 0 \\ 0 & 0 \end{pmatrix} \;=\; \Omega_{\zeta_5} \;\; (\texttt{5.856e-156}), \qquad \gamma = \begin{pmatrix} 0 & 1 & 1 & 1 \\ 0 & 0 & 1 & 0 \\ 0 & 0 & 0 & 1 \\ -1 & 0 & -1 & -1 \end{pmatrix} \in \operatorname{Sp}(4, \mathbb{Z}),\;\; \gamma \cdot \Omega(H_5) = \Omega_{\zeta_5} \;\; (\texttt{7.818e-156}).\;} \tag{1.9}$$
   *Direct 145-dps evaluation of all 10 even genus-2 theta constants and all four Igusa generators certifies the **Dual Triple-Vanishing Theorem** ($\chi_{10}$ modularity check `1.335e-150`):*
   $$\boxed{\;\psi_4(\Omega_{\zeta_5}) = \psi_6(\Omega_{\zeta_5}) = \chi_{12}(\Omega_{\zeta_5}) = 0, \qquad \chi_{10}(\Omega_{\zeta_5}) = \chi_{10}(\Omega(H_5)) = +\frac{\Gamma(1/5)^{30}\,\Gamma(2/5)^{10}}{2^{32}\cdot 5^5 \cdot \pi^{30}} \;\neq\; 0\;} \tag{1.10}$$
   *(145-dps residuals: $|\psi_4| = \texttt{5.75e-145}$, $|\psi_6| = \texttt{1.06e-144}$, $|\chi_{12}| = \texttt{1.81e-150}$, $|\chi_{10} - \text{exact}| = \texttt{1.65e-149}$!).* $\blacksquare$

---

### 1.3 Theorem 1.3: Forced Internal Dimension (Abel–Jacobi Jump) & Closing $r = 1, 2, 3$ on $A_5$ vs. the `[NULL]` Compact Descent Wall

**Theorem 1.3 (Abel–Jacobi Dimensional Jump, Penrose $\mathbb{Z}[\zeta_5]$ Multiplication, Universal-Cover $r = 3$, & Unconditional `[NULL]` Compact Descent Obstruction; `[PROVED (unconditional)]` + `[CITED]` Hurwitz + `[NULL]`, Check `2`).**

1. **Rank-1 Failure on the 1D Curve $H_5$ (`[NULL]`):** *By Hurwitz's theorem (`[CITED]`), $H_5$ (genus $2$) has finite automorphism group $\operatorname{Aut}(H_5) \cong \mathbb{Z}/10\mathbb{Z}$ and admits **NO** algebraic or smooth $1$-dimensional group law on $H_5$ itself.*
2. **Forced 2D Internal Lift via Abel–Jacobi ($\mathrm{AJ} : H_5 \hookrightarrow A_5 \cong \mathbb{C}^2/\Lambda_4$) (`[PROVED (unconditional)]`):**
   - **Rank 1 (Associative Abelian Addition $+_{A_5}$):** *Embedding $P \mapsto \bigl(\int_\infty^P \omega_1, \int_\infty^P \omega_2\bigr) \bmod \Lambda_4$ lifts $H_5$ into its **irreducible $2$-complex-dimensional** Jacobian $A_5 = \mathbb{C}^2 / \Lambda_4$ ($\Lambda_4 = \Omega_A \mathbb{Z}^2 + \Omega_B \mathbb{Z}^2$, normalized $\mathbb{Z}^2 + \Omega_{\zeta_5}\mathbb{Z}^2$). Because $A_5$ is **simple** (Theorem 1.1(2)), $2$ complex dimensions is the **minimal forced internal dimension** restoring associative, commutative rank-$1$ addition $+_{A_5}$ (realized algebraically on $\operatorname{Sym}^2(H_5)$ by Mumford/Cantor divisor addition).*
   - **Rank 2 (Associative, Distributive Penrose CM Multiplication by $\mathbb{Z}[\zeta_5]$):** *Every Penrose cyclotomic integer $\alpha = \sum_{k=0}^3 n_k \zeta_5^k \in \operatorname{End}(A_5) \cong \mathbb{Z}[\zeta_5]$ acts on $A_5$ as an exact associative, commutative, **strictly distributive** rank-$2$ endomorphism:*
     $$\alpha \cdot (P +_{A_5} Q) \;=\; (\alpha \cdot P) +_{A_5} (\alpha \cdot Q), \qquad (\alpha + \beta) \cdot P \;=\; (\alpha \cdot P) +_{A_5} (\beta \cdot P), \tag{1.11}$$
     *represented analytically on $\mathbb{C}^2$ by the exact $2 \times 2$ diagonal matrix $\rho_a(\zeta_5) = \operatorname{diag}(\zeta_5, \zeta_5^2)$ and symplectically on $H_1(A_5, \mathbb{Z}) \cong \mathbb{Z}^4$ by $M_{\zeta_5} = \left(\begin{smallmatrix} 0 & -1 & -1 & 0 \\ -1 & 0 & 0 & -1 \\ 1 & -1 & -1 & 0 \\ 0 & 1 & 0 & 0 \end{smallmatrix}\right) \in \operatorname{Sp}(4, \mathbb{Z})$ with characteristic polynomial $\Phi_5(t) = t^4 + t^3 + t^2 + t + 1$ (Check `2`).*
   - ***Why this respects the Curvature–Distributivity No-Go Theorem:*** *In [`geometric_arithmetic_mine_5d.md`](file:///D:/Math/operator_theory/theorems/geometric_arithmetic_mine_5d.md) Theorem 1.4, non-zero curvature $R_O \neq 0$ blocks distributivity. The Abel–Jacobi dimensional jump bypasses this via **Escape A** (flattening): the hyperbolic genus-$2$ curvature of $H_5$ ($K < 0$) is absorbed entirely into the period lattice $\Lambda_4 \subset \mathbb{C}^2$, leaving $A_5 = \mathbb{C}^2/\Lambda_4$ **Riemannian-flat ($R \equiv 0$, Tier 2 compact Abelian Lie group)**!*
3. **Rank 3 on the Universal Cover $\mathbb{C}^2$ vs. Unconditional `[NULL]` Obstruction to Compact Descent (`[PROVED (unconditional)]` + `[NULL]`, Check `2`):**
   - **Universal Cover Rank-3 Exponentiation:** *On the universal cover $\widetilde{A}_5 = \mathbb{C}^2 \cong \mathbb{Q}(\zeta_5) \otimes_{\mathbb{Q}} \mathbb{R}$ (a commutative Banach algebra under componentwise multiplication $z \odot w = (z_1 w_1, z_2 w_2)$), the 2D CM matrix exponential*
     $$\exp_{\mathbb{C}^2}(z_1, z_2) \;:=\; \bigl(e^{z_1},\; e^{z_2}\bigr), \qquad z \uparrow_{A_5} w \;:=\; \exp_{\mathbb{C}^2}\!\bigl(w \odot \log_{\mathbb{C}^2}(z)\bigr) \tag{1.12}$$
     *yields a well-defined $2$-dimensional CM rank-$3$ exponential tower on $\widetilde{A}_5 = \mathbb{C}^2$ (with $\pi_{A_5}(\alpha z) = \alpha \cdot \pi_{A_5}(z)$ for $\alpha \in \mathbb{Z}[\zeta_5]$).*
   - **Unconditional `[NULL]` Compact Descent Obstruction:** *Rank-$3$ exponentiation **CANNOT descend** to a single-valued continuous or holomorphic binary operation $\uparrow : A_5 \times A_5 \to A_5$ on the compact Abelian surface $A_5 = \mathbb{C}^2/\Lambda_4$ extending $\mathbb{Z}[\zeta_5]$-scalar multiplication!*

*Proof of the Compact Descent `[NULL]` Obstruction.*
We give two independent unconditional proofs:
1. *(Analytic / Periodicity Proof):* For $\exp_{\mathbb{C}^2}$ to descend modulo $\Lambda_4$, we would need $\exp_{\mathbb{C}^2}(z + \lambda) \equiv \exp_{\mathbb{C}^2}(z) \pmod{\Lambda_4}$ for all $z \in \mathbb{C}^2, \lambda \in \Lambda_4$. In normalized coordinates $\Lambda_4 = \mathbb{Z}^2 + \Omega_{\zeta_5} \mathbb{Z}^2$, $e_1 = (1, 0) \in \Lambda_4$ has $\operatorname{Re}(e_1) = (1, 0) \neq 0$, so $\exp_{\mathbb{C}^2}(z + e_1) = (e \cdot e^{z_1}, e^{z_2})$ scales the first coordinate by the transcendental factor $e = 2.71828\ldots$ (`|e^1| - 1 = 1.71828`, Check `2`), leaving $\exp_{\mathbb{C}^2}(z + e_1) - \exp_{\mathbb{C}^2}(z) = ((e - 1) e^{z_1}, 0)$ non-constant in $z_1$ and therefore NEVER contained in the discrete lattice $\Lambda_4$!
2. *(Topological $\pi_1$-Rigidity Proof):* Topologically $A_5 \cong T^4$ is a connected compact $4$-torus with $\pi_1(A_5, 0) \cong \Lambda_4 \cong \mathbb{Z}^4$. For ANY continuous binary map $F : A_5 \times A_5 \to A_5$, the family of continuous self-maps $F_Q(\cdot) := F(\cdot, Q) : A_5 \to A_5$ ($Q \in A_5$) are all mutually homotopic (since $A_5$ is path-connected!). By homotopy invariance of the fundamental group, the induced homomorphism $(F_Q)_* : \mathbb{Z}^4 \to \mathbb{Z}^4$ is **IDENTICALLY CONSTANT in $Q \in A_5$**! Thus NO continuous binary operation on $A_5$ can continuously vary its winding-degree / multiplication matrix with $Q$ (in particular, it cannot extend $(P, \alpha) \mapsto \alpha \cdot P$ where $(\alpha\cdot)_* = M_\alpha$ varies non-trivially over $\mathbb{Z}[\zeta_5]$)! $\blacksquare$

---

## Part II — Front 2: $s = -3$ Cubic Finsler Lightcones, Berwald–Moor & Bogoslovsky Anisotropic Relativity, & Exact Dixon Elliptic Velocity Algebra

While [`finsler_higher_genus_s_minus_d_5d.md`](file:///D:/Math/operator_theory/theorems/finsler_higher_genus_s_minus_d_5d.md) proved via Deicke's Theorem that $s = -2$ is the **unique Riemannian/Einstein vacuum slice** of $\mathcal{M}_5$, the **$s = -3$ cubic slice** carries a remarkably rich **Lorentzian / anisotropic non-Riemannian Finsler spacetime geometry** coupled directly to **Eisenstein $\mathbb{Z}[\omega]$ CM elliptic mechanics**.

---

### 2.1 Theorem 2.1: Exact Cubic Fermat-Minkowski, Berwald–Moor, & Bogoslovsky Finsler Tensors & Anisotropic Cubic Dispersion

**Theorem 2.1 (Exact $s = -3$ Lorentzian Cubic Finsler Geometry, Berwald–Moor Unimodular Escape, Bogoslovsky Boosts, & Cubic Dispersion; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `3`).**

1. **$(1+1)$D Cubic Fermat-Minkowski Lightcone $F_3(t, x) := (t^3 - x^3)^{1/3}$ ($t > x > 0$, `[PROVED (unconditional)]`, Check `3`):**
   *Setting $S := t^3 - x^3 > 0$, the fundamental metric tensor $g_{ij} = \frac{1}{2}\partial_i\partial_j(F_3^2)$, determinant, mean Cartan torsion $I_k = g^{ij} C_{ijk}$, and dimensionless Lorentzian Cartan scalar $F_3^2\|C\|^2$ obey **IDENTICALLY**:*
   $$\boxed{\;g_{ij}(t, x) \;=\; \frac{1}{(t^3 - x^3)^{4/3}}\begin{pmatrix} t\,(t^3 - 2 x^3) & t^2 x^2 \\ t^2 x^2 & x\,(x^3 - 2 t^3) \end{pmatrix}, \qquad \det(g_3) \;=\; -\frac{2\,t\,x}{(t^3 - x^3)^{2/3}} \;<\; 0\;} \tag{2.1}$$
   *(strictly **Lorentzian $(1, 1)$ signature** throughout the timelike cone $t > x > 0$!), with exact **NON-ZERO Cartan torsion** ($C_{ijk} y^k \equiv 0$, $I_k y^k \equiv 0$, contrasting $s = -2$ Minkowski $F_2 = (t^2 - x^2)^{1/2}$ where $C_{ijk} \equiv 0$ identically):*
   $$\boxed{\;I_t \;=\; -\frac{t^3 + x^3}{2\,t\,(t^3 - x^3)}, \qquad I_x \;=\; +\frac{t^3 + x^3}{2\,x\,(t^3 - x^3)}, \qquad F_3^2\,\|C\|^2 \;=\; F_3^2\,\|I\|^2 \;=\; -\frac{(t^3 + x^3)^2}{8\,t^3 x^3} \;\neq\; 0.\;} \tag{2.2}$$

2. **$(3+1)$D Berwald–Moor Metric $F_{\mathrm{BM}} := (x_1 x_2 x_3 x_4)^{1/4}$ — Pseudo-Finsler Escape from Deicke's Theorem (`[PROVED (unconditional)]`, Check `3`):**
   *On the positive orthant $x_i > 0$, the $(3+1)$D Berwald–Moor metric has exact **CONSTANT determinant** $\det(g_{\mathrm{BM}}) \equiv -\frac{1}{256}$! Consequently, its mean Cartan torsion vanishes identically:*
   $$I_k \;=\; \frac{1}{2}\frac{\partial \ln|\det g_{\mathrm{BM}}|}{\partial x_k} \;\equiv\; 0 \qquad \text{YET} \qquad C_{000} \;=\; \frac{3\sqrt{x_2 x_3 x_4}}{32\,x_1^{5/2}} \;\neq\; 0! \tag{2.3}$$
   *(This cleanly illustrates why Deicke's Theorem $I_k \equiv 0 \implies$ Riemannian requires **positive-definiteness**: in indefinite pseudo-Finsler signature, unimodular $I_k \equiv 0$ coexists with genuinely non-Riemannian Cartan torsion $C_{ijk} \neq 0$!)*

3. **$(1+1)$D Bogoslovsky Anisotropic Relativity $F_b(t, x) := (t - x)^{\frac{1+b}{2}}(t + x)^{\frac{1-b}{2}}$ ($|b| < 1$, `[PROVED (unconditional)]`, Check `3`):**
   *In lightcone coordinates $u_- = t - x > 0, u_+ = t + x > 0$, the fundamental tensor has $\det(g_b) = -\frac{1 - b^2}{4}\left(\frac{u_-}{u_+}\right)^{2b} < 0$ and Cartan torsion*
   $$C_{000} \;=\; \frac{1}{4}\,b(b^2 - 1)\,u_-^{b - 2}\,u_+^{1 - b} \qquad \bigl(\text{vanishes iff } b = 0\text{ Einstein!}\bigr). \tag{2.4}$$
   *Moreover, $F_b$ is **EXACTLY INVARIANT** under the $1$-parameter multiplicative anisotropic boost group $(u_-, u_+) \mapsto \bigl(e^{(1-b)\phi} u_-,\; e^{-(1+b)\phi} u_+\bigr)$: the coordinate ratio $u_+/u_- = \frac{1+v}{1-v}$ still transforms by $e^{-2\phi}$ (preserving Einstein's velocity-addition formula $v_1 \oplus v_2 = \frac{v_1 + v_2}{1 + v_1 v_2}$!), while proper time acquires the exact **asymmetric Bogoslovsky dilation factor** $d\tau / dt = \sqrt{1 - v^2}\left(\frac{1 - v}{1 + v}\right)^{b/2}$!*

4. **Exact Anisotropic Cubic Dispersion Relation $E^3 - p^3 = m^3$ & Subluminal Group Velocity (`[PROVED (unconditional)]`, Check `3`):**
   *On the $s = -3$ mass shell $E = (m^3 + p^3)^{1/3}$ ($m > 0, p \ge 0$), the group velocity and cubic Lorentz factor obey **IDENTICALLY**:*
   $$\boxed{\;v_g(p) \;=\; \frac{\partial E}{\partial p} \;=\; \frac{p^2}{E^2} \;=\; \frac{p^2}{(m^3 + p^3)^{2/3}} \;\in\; [0, 1), \qquad \gamma_3(v_g) \;=\; \frac{E}{m} \;=\; \frac{1}{\bigl(1 - v_g^{3/2}\bigr)^{1/3}} \;=\; 1 + \frac{1}{3}\,v_g^{3/2} + \frac{2}{9}\,v_g^3 + O\!\bigl(v_g^{9/2}\bigr).\;} \tag{2.5}$$
   *Thus every massive cubic particle obeys the **exact subluminal speed-of-light bound $0 \le v_g < 1$** ($v_g \to 1^-$ as $p \to \infty$), while exhibiting an immediate **non-quadratic $O(v_g^{3/2})$ kinetic deviation** from Einstein's $\gamma_2(v) = 1 + \frac{1}{2} v^2 + \cdots$ (equivalently, at low momentum $u = p/m \ll 1$, $E/m = 1 + \frac{1}{3} u^3 - \frac{1}{9} u^6 + O(u^9)$ lacks the Newtonian $\frac{1}{2} u^2$ quadratic term entirely!).* $\blacksquare$

---

### 2.2 Theorem 2.2: 155-dps Dixon Elliptic Functions $(\operatorname{sm}, \operatorname{cm})$, Eisenstein $\mathbb{Z}[\omega]$ CM, & Exact Associative Timelike Cubic Lightcone

Contrast Bogoslovsky's multiplicative boosts with the **intrinsic elliptic group law** on the $s = -3$ Fermat cubic curve $u^3 + v^3 = 1$ (and its timelike twin $t^3 - x^3 = 1$), governed by **Dixon's elliptic functions** $\operatorname{sm}(z), \operatorname{cm}(z)$ (`[CITED]` Dixon 1890):
$$\frac{d}{dz}\operatorname{sm}(z) \;=\; \operatorname{cm}^2(z), \qquad \frac{d}{dz}\operatorname{cm}(z) \;=\; -\operatorname{sm}^2(z), \qquad \operatorname{sm}(0) = 0, \quad \operatorname{cm}(0) = 1. \tag{2.6}$$

**Theorem 2.2 (Exact Weierstrass Bridge, Nonsingular Dixon Addition Law, 155-dps $\mathbb{Z}[\omega]$ CM, & Associative Cubic Lightcone; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` at 155 dps, Check `4`).**

1. **Exact Equianharmonic Weierstrass Representation & Period $K_3$ (`[PROVED (unconditional)]` + `[NUMERICAL]` at 155 dps, Check `4`):**
   *Let $\wp(z)$ be the equianharmonic Weierstrass function solving $\wp'^2 = 4\wp^3 - \frac{1}{27}$ ($g_2 = 0, g_3 = \frac{1}{27}$, Eisenstein $j = 0$!). Then:*
   $$\boxed{\;\operatorname{sm}(z) \;=\; \frac{6\,\wp(z)}{1 - 3\,\wp'(z)}, \qquad \operatorname{cm}(z) \;=\; \frac{3\,\wp'(z) + 1}{3\,\wp'(z) - 1}, \qquad \operatorname{sm}^3(z) + \operatorname{cm}^3(z) \;\equiv\; 1,\;} \tag{2.7}$$
   *with exact Eisenstein $\mathbb{Z}[\omega]$ CM ($\operatorname{sm}(\omega z) = \omega\operatorname{sm}(z)$, $\operatorname{cm}(\omega z) = \operatorname{cm}(z)$), reflection identities $\operatorname{sm}(-z) = -\frac{\operatorname{sm}(z)}{\operatorname{cm}(z)}, \operatorname{cm}(-z) = \frac{1}{\operatorname{cm}(z)}$, and exact real quarter-like period $\operatorname{sm}(K_3) = 1, \operatorname{cm}(K_3) = 0$:*
   $$\boxed{\;K_3 \;=\; \int_0^1 \frac{du}{(1 - u^3)^{2/3}} \;=\; \frac{1}{3} B\!\left(\frac{1}{3}, \frac{1}{3}\right) \;=\; \frac{\Gamma(1/3)^3}{2\pi\sqrt{3}} \;=\; \texttt{1.766638750285449957313689}\ldots \;\; (\text{quad err } \texttt{2.331e-156}).\;} \tag{2.8}$$

2. **Exact Nonsingular Associative Cubic Addition Law (`[PROVED (unconditional)]` + `[NUMERICAL]` at 155 dps, Check `4`):**
   *On $u^3 + v^3 = 1$, writing $(u_1, v_1) = (\operatorname{sm} a, \operatorname{cm} a)$ and $(u_2, v_2) = (\operatorname{sm} b, \operatorname{cm} b)$, the group law of $E_0$ pulls back to the **EXACT NONSINGULAR RATIONAL ADDITION FORMULAS** (with strictly positive denominator $v_1 + u_1^2 u_2 v_2 > 0$ on the entire positive quadrant, reducing directly to doubling $\operatorname{sm}(2z) = \frac{u(1+v^3)}{v(1+u^3)}, \operatorname{cm}(2z) = \frac{v^3-u^3}{v(1+u^3)}$ when $a = b$!):*
   $$\boxed{\;\operatorname{sm}(a + b) \;=\; \frac{u_1 v_1 v_2^2 + u_2}{v_1 + u_1^2 u_2 v_2}, \qquad \operatorname{cm}(a + b) \;=\; \frac{v_1^2 v_2 - u_1 u_2^2}{v_1 + u_1^2 u_2 v_2}\;} \tag{2.9}$$
   *(155-dps certifications: $|\operatorname{sm}^3 + \operatorname{cm}^3 - 1| = \texttt{5.714e-155}$, period error `3.915e-156`, $\mathbb{Z}[\omega]$ CM error `2.606e-156`, nonsingular addition error `3.729e-155`!).*

3. **Exact Associative Timelike Cubic Lightcone $t^3 - x^3 = 1$ & Finite-Rapidity Horizon (`[PROVED (unconditional)]` + `[NUMERICAL]` at 155 dps, Check `4`):**
   *Parametrizing the $(1+1)$D timelike cubic lightcone $t^3 - x^3 = 1$ ($t \ge 1, x \ge 0$) by*
   $$\boxed{\;t(\eta) \;:=\; \operatorname{cm}(-\eta) \;=\; 1 + \frac{\eta^3}{3} + \cdots, \qquad x(\eta) \;:=\; -\operatorname{sm}(-\eta) \;=\; \eta + \frac{\eta^4}{6} + \cdots \qquad \bigl(\eta \in [0, K_3)\bigr)\;} \tag{2.10}$$
   *satisfies $t(\eta)^3 - x(\eta)^3 \equiv 1$ identically, equips the cubic mass shell with an **EXACT ASSOCIATIVE CUBIC VELOCITY-ADDITION LAW** (setting $u = -x, v = t$ in (2.9); 155-dps associativity residual **`1.538e-154`**!), AND exhibits a striking relativistic difference from Einstein's $\tanh\eta$: the speed-of-light horizon $v(\eta) := \frac{x(\eta)}{t(\eta)} \to 1^-$ is reached at the **FINITE RAPIDITY $\eta = K_3 = \frac{\Gamma(1/3)^3}{2\pi\sqrt{3}}$** with cubic horizon scaling*
   $$1 - v(\eta) \;=\; 1 - \bigl(1 - t(\eta)^{-3}\bigr)^{1/3} \;\sim\; \frac{1}{3}(K_3 - \eta)^3 \qquad \bigl(\text{at } \eta = K_3 - 10^{-10}:\;\; 1 - v(\eta) = \texttt{3.3333e-31} > 0\bigr)! \qquad \blacksquare$$

---

## Part III — Front 3: The $s \to -\infty$ Tropical Limit, Exact Global Rank-Shift ($r \mapsto r - 1$), Curved $q$-Collapse, & Idempotency `[NULL]` Wall

Sending $s = -\beta \to -\infty$ drives $\mathcal{M}_5$ from curved algebraic/Finsler geometry into **Maslov's Tropical / Idempotent Mathematics** (`[CITED]` Litvinov–Maslov 1998, Viro 2001).

---

### 3.1 Theorem 3.1: Sharp Maslov Convergence, Exact Finite-$\beta$ Distributivity, & Exact Curved $q \neq 0$ Tropical Limits

Define on $\mathbb{R}_{>0}$ the $L^\beta$ power-mean addition $a \oplus_{-\beta} b := (a^\beta + b^\beta)^{1/\beta}$, and on $\mathbb{R}$ its logarithmic **Maslov Log-Sum-Exp** twin ($\beta = -s > 0$):
$$a \boxplus_\beta b \;:=\; \frac{1}{\beta}\ln\!\bigl(e^{\beta a} + e^{\beta b}\bigr) \qquad (a, b \in \mathbb{R}). \tag{3.1}$$

**Theorem 3.1 (Sharp Tropical Error Bound, Exact Finite-$\beta$ Maslov Distributivity, & Exact Curved $q \neq 0$ Tropical Limits; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `5`).**

1. **Exact Finite-$\beta$ Semiring Isomorphism (`[PROVED (unconditional)]`, Check `5`):**
   *For EVERY finite $\beta > 0$, the exponential map $\psi_\beta(x) := e^{\beta x}$ is a **strict semiring isomorphism** $\psi_\beta : (\mathbb{R}, \boxplus_\beta, +) \xrightarrow{\sim} (\mathbb{R}_{>0}, +, \times)$ (and $x \mapsto x^\beta$ is an isomorphism $(\mathbb{R}_{>0}, \oplus_{-\beta}, \times) \xrightarrow{\sim} (\mathbb{R}_{>0}, +, \times)$). Consequently, for EVERY finite $\beta > 0$, $\boxplus_\beta$ is **EXACTLY associative, commutative, AND strictly distributive over ordinary addition $+$**:*
   $$\boxed{\;(a + b) \boxplus_\beta (a + c) \;=\; a + (b \boxplus_\beta c) \qquad (\forall\, a, b, c \in \mathbb{R},\;\; \forall\, \beta > 0).\;} \tag{3.2}$$

2. **Exact Sharp Universal Tropical Convergence Bound (`[PROVED (unconditional)]`, Check `5`):**
   *For EVERY $a, b \in \mathbb{R}$ and EVERY $\beta > 0$,*
   $$\boxed{\;0 \;<\; (a \boxplus_\beta b) - \max(a, b) \;=\; \frac{1}{\beta}\ln\!\bigl(1 + e^{-\beta |a - b|}\bigr) \;\le\; \frac{\ln 2}{\beta},\;} \tag{3.3}$$
   *with the upper bound $\frac{\ln 2}{\beta}$ attained **if and only if $a = b$** (certified to 80 dps across $\beta \in \{1, 10, 10^2, 10^3, 10^5\}$, `max_ratio = 1.0`). Hence $a \boxplus_\beta b \to \max(a, b)$ **uniformly on all of $\mathbb{R}^2$** as $\beta = -s \to +\infty$!*

3. **Curved $q \neq 0$ Bounded Laws: Exact Finite-$\beta$ $O(q)$ Distributivity Defect & Exact Tropical Collapse (`[PROVED (unconditional)]` + `[NUMERICAL]`, Check `5`):**
   *In sharp contrast to flat Maslov ($\boxplus_\beta$), introducing curvature $q > 0$ into the multiplicative $L^\beta$ addition $u \oplus_{-\beta, q} v := \left(\frac{u^\beta + v^\beta}{1 + q u^\beta v^\beta}\right)^{1/\beta}$ **breaks distributivity over $\times$ immediately at $O(q)$** (at $\beta = 1$: $w(u \oplus_q v) - (wu \oplus_q wv) = q\,u v w(u + v)(w^2 - 1) + O(q^2) \neq 0$, Check `5`). As $\beta = -s \to +\infty$, curvature collapses into **piecewise-linear tropical geometry** in two exact canonical ways:*
   - **Model A — Curved Maslov Projective Law** ($q = e^{-2\beta c_{\max}}$, fixed cutoff $c_{\max} \in \mathbb{R}$):
     $$\boxed{\;a \boxplus_{\beta, c_{\max}} b \;:=\; \frac{1}{\beta}\ln\!\left(\frac{e^{\beta a} + e^{\beta b}}{1 + e^{\beta(a + b - 2 c_{\max})}}\right) \;\xrightarrow{\;\beta \to +\infty\;}\; \max(a, b) - \max\bigl(0,\; a + b - 2 c_{\max}\bigr) \;=\; \min\!\bigl(\max(a, b),\;\; 2 c_{\max} - \min(a, b)\bigr)\;} \tag{3.4}$$
     *(certified at $\beta = 600$ to `1.459e-29`): on the subluminal box $a, b \le c_{\max}$, $a + b \le 2 c_{\max}$ kills curvature completely and restores exact $\max(a, b) \le c_{\max}$, while in the supercritical region $a + b > 2 c_{\max}$, $q$-curvature survives as an **exact tropical reflection** $2 c_{\max} - \min(a, b)$ across $c_{\max}$ (still breaking global distributivity over $+$ when shifts cross $2 c_{\max}$)!*
   - **Model B — Curved Parallel-Cap $L^\beta$ Law** ($a, b, c_{\max} > 0$):
     $$\boxed{\;\Bigl(\bigl(a^\beta + b^\beta\bigr)^{-1} + c_{\max}^{-\beta}\Bigr)^{-1/\beta} \;\xrightarrow{\;\beta \to +\infty\;}\; \min\!\bigl(\max(a, b),\;\; c_{\max}\bigr)\;} \tag{3.5}$$
     *(certified at $\beta = 600$ to `1.291e-50`): exact **bounded tropical box-addition** capping $\max(a, b)$ cleanly at $c_{\max}$!*

*Proof.*
(1)–(2) Writing $M = \max(a, b)$, $e^{\beta a} + e^{\beta b} = e^{\beta M}(1 + e^{-\beta|a-b|})$; taking $\frac{1}{\beta}\ln$ gives (3.3) identically, and $0 < e^{-\beta|a-b|} \le 1$ proves the sharp $\frac{\ln 2}{\beta}$ bound. (3) Applying (3.3) separately to the numerator and denominator of Model A gives $\max(a, b) - \max(0, a + b - 2 c_{\max}) = \min(\max(a, b), \max(a, b) - a - b + 2c_{\max}) = \min(\max(a, b), 2 c_{\max} - \min(a, b))$ (since $\max(a,b) - a - b = -\min(a, b)$!). Similarly Model B evaluates via $(x^{-\beta} + y^{-\beta})^{-1/\beta} \to \min(x, y)$ composed with $(a^\beta + b^\beta)^{1/\beta} \to \max(a, b)$. $\blacksquare$

---

### 3.2 Theorem 3.2: Exact Global Tropical Rank-Shift Ladder ($r \mapsto r - 1$) & the Unconditional Idempotency `[NULL]` Wall

**Theorem 3.2 (Exact Tropical Rank-Shift Ladder $T_r = H_{r-1}$ & Unconditional Idempotency `[NULL]` Wall; `[PROVED (unconditional)]` + `[NULL]`, Check `6`).**

1. **Exact Global Rank-Shift Theorem ($r \mapsto r - 1$; `[PROVED (unconditional)]`, Check `6`):**
   *Let $H_1(a, b) = a + b$, $H_2(a, b) = a \cdot b$, $H_3(a, b) = a^b$, $H_4(a, b) = a \uparrow\uparrow b, \dots$ denote the classical hyperoperation tower on $\mathbb{R}_{>0}$. Under Maslov conjugation $\psi_\beta(x) = e^{\beta x}$ (conjugating both operands for associative binary operations $r = 1, 2$ and iterating the resulting rank-$2$ operation for $r \ge 3$):*
   - *Rank 1:* $\psi_\beta^{-1}(\psi_\beta(a) + \psi_\beta(b)) = a \boxplus_\beta b \xrightarrow{\beta\to\infty} \mathbf{\max(a, b)} =: T_1(a, b)$;
   - *Rank 2:* $\psi_\beta^{-1}(\psi_\beta(a) \cdot \psi_\beta(b)) \equiv \mathbf{a + b} = H_1(a, b) =: T_2(a, b)$ *(exact for ALL $\beta > 0$!)*;
   - *Rank 3 (repeated Rank 2):* $\psi_\beta^{-1}(\psi_\beta(a)^b) \equiv \mathbf{b \cdot a} = H_2(b, a) =: T_3(a, b)$ *(exact for ALL $\beta > 0$! — epistemic precision note: conjugating BOTH arguments of $x^y$ yields $\psi_\beta^{-1}(\psi_\beta(a)^{\psi_\beta(b)}) = a e^{\beta b}$, which diverges as $\beta \to \infty$; the clean $r \mapsto r - 1$ tower holds specifically for the **recursive hyperoperation / semiring tower**!)*;
   - *Rank 4 (repeated Rank 3):* $\mathbf{a^b} = H_3(a, b) =: T_4(a, b)$; and in general **$\boxed{T_r(a, b) = H_{r-1}(a, b)\;\; (\forall\, r \ge 2)}$**!

   | Hyperoperation Rank | Classical $(\mathbb{R}_{>0}, +, \times, \uparrow, \dots)$ | Tropical Limit ($s \to -\infty$) | Exact Shifted Identity Verified (Check `6`) |
   |:---:|:---:|:---:|---|
   | **Rank $1$** | $a + b$ | **$\max(a, b)$** | Associative, commutative, **idempotent** $\max(a, a) = a$ |
   | **Rank $2$** | $a \cdot b$ | **$a + b$** | **Distributivity:** $a + \max(b, c) = \max(a+b, a+c)$ |
   | **Rank $3$** | $a^b$ | **$b \cdot a$** | **Exponent $\mapsto$ Mult:** $c(a+b) = ca + cb$, $(a\cdot b)\cdot c = a\cdot(b\cdot c)$ |
   | **Rank $4$** | $a \uparrow\uparrow b$ | **$a^b$** | **Power law:** $a^{b+c} = a^b \cdot a^c$ |
   | **Polynomials** | $\sum_{k=0}^n c_k x^k$ | **$\max_{0 \le k \le n}(c_k + k x)$** | Piecewise-linear convex envelope (`beta=500` err `1.07e-111 <= ln(4)/500`) |

2. **Unconditional Idempotency `[NULL]` Wall (`[PROVED (unconditional)]` + `[NULL]`, Check `6`):**
   *In **ANY** idempotent monoid $(S, \oplus, e)$ (where $a \oplus a = a$ for all $a \in S$, such as $(\mathbb{R} \cup \{-\infty\}, \max, -\infty)$ at $s = -\infty$): **NO non-identity element $a \neq e$ can possess an additive inverse $b$**!*

*Proof of the Idempotency `[NULL]` Wall.*
Suppose $a \oplus b = e$. Using associativity, identity $e$, and idempotency $a \oplus a = a$:
$$a \;=\; a \oplus e \;=\; a \oplus (a \oplus b) \;=\; (a \oplus a) \oplus b \;=\; a \oplus b \;=\; e!$$
Thus ONLY $e = -\infty$ is invertible; **tropical subtraction is unconditionally `[NULL]`**! Quantitatively, at finite $\beta$, the information separating $b = 1$ from $c = 2$ inside $5 \boxplus_\beta b$ vs. $5 \boxplus_\beta c$ collapses exponentially as $O(e^{-3\beta}/\beta)$ (`1.435e-67` at $\beta = 50$, Check `6`). **Conceptual Payoff:** This resolves the grand algebraic trade-off of $\mathcal{M}_5$: at finite curved $s = -d$ ($q \neq 0$), one keeps **inverses** (loop/group) at the cost of losing **distributivity** (Theorem 1.4 of [`geometric_arithmetic_mine_5d.md`](file:///D:/Math/operator_theory/theorems/geometric_arithmetic_mine_5d.md)); at $s \to -\infty$, one **recovers full distributivity AND the entire $r \mapsto r - 1$ semiring tower** ONLY by sacrificing **additive inverses** to idempotency! $\blacksquare$

---

## Part IV — Front 4: Global $J$-Inversion Duality ($s \mapsto -s$), Non-Convex Astroid Window ($0 < |s| < 1$), Imaginary Mellin Fiber, & Honest $r > 2$ Synthesis

### 4.1 Theorem 4.1: Global $J$-Inversion Duality ($s \mapsto -s$ via $J(x) = 1/x$) & $s \to 0$ Geometric-Mean Pinch

Define the **inversion involution** $J(x) := 1/x$ on $\mathbb{R}_{>0}$ (extending to $0 \leftrightarrow \infty$ on $\mathbb{RP}^1$, linking directly to the $\infty = -\infty$ projective compactification!), and for every $s \in \mathbb{R} \setminus \{0\}$ set $a \oplus_s b := (a^{-s} + b^{-s})^{-1/s}$ (so $a \oplus_{-d} b = (a^d + b^d)^{1/d}$ and $a \oplus_{+d} b = (a^{-d} + b^{-d})^{-1/d}$ for $d > 0$).

**Theorem 4.1 (Exact Global $J$-Inversion Duality & $s \to 0$ Geometric-Mean Asymptotics; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `7`).**

1. **Exact $J$-Conjugacy Across All $s \in \mathbb{R} \setminus \{0\}$ (`[PROVED (unconditional)]`, Check `7`):**
   *For EVERY $d > 0$ and ALL $a, b, c > 0$:*
   $$\boxed{\;a \oplus_{+d} b \;=\; J\!\bigl(J(a) \oplus_{-d} J(b)\bigr) \;=\; \frac{1}{\bigl(a^{-d} + b^{-d}\bigr)^{1/d}}, \qquad c \cdot (a \oplus_{+d} b) \;=\; (c a) \oplus_{+d} (c b).\;} \tag{4.1}$$
   *Because $J$ is a **multiplicative automorphism** ($J(ab) = J(a) J(b)$) and **order-reversing involution** ($a < b \iff J(a) > J(b)$), $(\mathbb{R}_{>0}, \oplus_{+d}, \times) \cong (\mathbb{R}_{>0}, \oplus_{-d}, \times)$ is an isomorphic distributive semifield for every $d > 0$, transporting **the entire flat/positive-$s$ hyperoperation tower** cleanly across $s = 0$:*
   - **$s = -1 \xleftrightarrow{\;J\;} s = +1$:** Flat addition $a + b \;\longleftrightarrow\;$ **Harmonic parallel-resistor addition** $\dfrac{ab}{a + b}$;
   - **$s = -2 \xleftrightarrow{\;J\;} s = +2$:** Pythagorean/Einstein $L^2$ norm $\sqrt{a^2 + b^2} \;\longleftrightarrow\;$ **Inverse-square Kepler / conformal addition** $\dfrac{ab}{\sqrt{a^2 + b^2}}$;
   - **$s = -3 \xleftrightarrow{\;J\;} s = +3$:** Cubic Fermat $(a^3 + b^3)^{1/3} \;\longleftrightarrow\;$ **Inverse-cubic** $\dfrac{ab}{(a^3 + b^3)^{1/3}}$;
   - **$s \to -\infty \xleftrightarrow{\;J\;} s \to +\infty$:** **Max-Plus** $\max(a, b) \;\longleftrightarrow\;$ **Min-Plus** $\min(a, b)$ (additive twin $x \mapsto -x$ gives $(\mathbb{R}, \min, +) \cong (\mathbb{R}, \max, +)$!);
   - **Curved $q$-Deformed Dual:** $J\bigl(J(a) \oplus_{-d, q} J(b)\bigr) = \left(\dfrac{a^d b^d + q}{a^d + b^d}\right)^{1/d}$ identically (Check `7`).

2. **Exact $s \to 0$ Pinch: Unnormalized Singular Split vs. Normalized Geometric Mean (`[PROVED (unconditional)]`, Check `7`):**
   *As $s \to 0$, unnormalized $(a^{-s} + b^{-s})^{-1/s} \sim 2^{-1/s}\sqrt{ab}$ blows up to $+\infty$ from $s \to 0^-$ and collapses to $0^+$ from $s \to 0^+$. Dividing by $2$ yields the **normalized power mean** $M_{-s}(a, b) := \bigl(\frac{a^{-s}+b^{-s}}{2}\bigr)^{-1/s}$, which is **real-analytic through $s = 0$** with exact odd-power cumulant expansion ($L := \ln(a/b)$, certified at $s = 10^{-12}$ to `6.77e-38`):*
   $$\boxed{\;\ln\!\left(\frac{M_{-s}(a, b)}{\sqrt{a b}}\right) \;=\; -\frac{s}{8} L^2 + \frac{s^3}{192} L^4 - \frac{s^5}{2880} L^6 + O(s^7) \implies \lim_{s \to 0} M_{-s}(a, b) \;=\; \sqrt{a b}.\;} \qquad \blacksquare \tag{4.2}$$

---

### 4.2 Theorem 4.2: The Non-Convex Astroid Window ($0 < |s| < 1$) & Imaginary Mellin-Oscillatory Fiber ($s = i t$)

**Theorem 4.2 (Reverse Minkowski Failure on $0 < |s| < 1$ & Destructive Interference on $s = it$; `[PROVED (unconditional)]` + `[NULL]`, Check `8`).**

1. **Non-Convex Astroid Window ($0 < |s| < 1$, `[NULL]` for Triangle Inequality / Convex Norm Geometry):**
   *For $p = |s| \in (0, 1)$, the $L^p$ quasi-norm obeys the **Reverse Minkowski Inequality** (`[CITED]`): $\|u + v\|_p \ge \|u\|_p + \|v\|_p$ on $\mathbb{R}_{\ge 0}^n$, strictly violating the triangle inequality on orthogonal unit vectors ($\|e_1 + e_2\|_p = 2^{1/p} > 2 = \|e_1\|_p + \|e_2\|_p$):*
   - **$s = -\frac{1}{2}$ (Parabolic Cross-Term Witness):** $a \oplus_{-1/2} b = (\sqrt{a} + \sqrt{b})^2 = a + b + 2\sqrt{ab}$ (exact positive cross-term $+2\sqrt{ab}$!), with $\|e_1 + e_2\|_{1/2} = \mathbf{4} > 2$;
   - **$s = -\frac{2}{3}$ (Classical Four-Cusped Astroid $x^{2/3} + y^{2/3} = 1$):** Parametrized on the first quadrant by $(x, y) = (\cos^3\theta, \sin^3\theta)$, its exact second derivative is $\frac{d^2 y}{dx^2} = +\frac{1}{3\sin\theta\cos^4\theta} > 0$ (strictly **concave inward / non-convex unit ball!**), with midpoint norm $\|(1/2, 1/2)\|_{2/3} = \sqrt{2} > 1$ lying strictly outside the unit ball!

2. **Imaginary Mellin-Oscillatory Fiber ($s = i t$, $t \in \mathbb{R} \setminus \{0\}$, `[PROVED (unconditional)]` + `[NULL]`, Check `8`):**
   *Along the imaginary axis $s = i t$, $x^{-it} = e^{-it\ln x} \in S^1$ obeys the exact oscillatory identity:*
   $$\boxed{\;a^{-it} + b^{-it} \;=\; 2\,(ab)^{-it/2}\,\cos\!\left(\frac{t}{2}\ln\frac{a}{b}\right).\;} \tag{4.3}$$
   - **Destructive-Interference `[NULL]` Walls:** *Whenever $\frac{t}{2}\ln\frac{a}{b} = \bigl(k + \frac{1}{2}\bigr)\pi$ ($k \in \mathbb{Z}$), $a^{-it} + b^{-it} = 0$ (certified to `1.029e-81`), creating logarithmic branch-point singularities that obstruct any single-valued global binary addition on $s = it$!*
   - **Pure Mellin Phase Rotation (between walls, $\cos > 0$):** *$\bigl(\frac{a^{-it}+b^{-it}}{2}\bigr)^{i/t} = \sqrt{ab}\cdot\bigl(\cos(\frac{t}{2}\ln\frac{a}{b})\bigr)^{i/t}$ has exact constant modulus $\sqrt{ab}$ (`err = 2.636e-82`) and oscillates purely in phase!* $\blacksquare$

---

### 4.3 Complete Global $s$-Axis Phase Map (7 Real Regimes + Imaginary Mellin Fiber)

| Regime on $s$-Axis | Geometry / Algebraic Model | Genus / Dimension | Rank $r = 1$ ($+$) | Rank $r = 2$ ($\times$) | Rank $r \ge 3$ ($\uparrow, \dots$) | Key Invariant / Obstruction |
|---|---|---|---|---|---|---|
| **$s = -\infty$** | **Max-Plus Tropical Semiring** $(\mathbb{R}, \max, +)$ | Piecewise-linear | $\max(a, b)$ (**no inverses** `[NULL]`) | $a + b$ (**distributive!**) | **$T_r = H_{r-1}$ closes ALL $r \ge 2$!** | Sharp $\frac{\ln 2}{\beta}$ convergence; idempotency kills subtraction |
| **$s = -5, -7, -p$** *(odd primes $\ge 5$)* | **Irreducible Simple Abelian Variety** $A_p = \operatorname{Jac}(H_p) \cong \mathbb{C}^{(p-1)/2}/\Lambda$ | $g_0 = \frac{p-1}{2}$ (simple!) | `[NULL]` on 1D $H_p$; **flat $(p-1)/2$-D $+_{A_p}$** via AJ | **Associative distributive $\mathbb{Z}[\zeta_p]$ CM** ($M_{\zeta_p} \in \operatorname{Sp}_{p-1}(\mathbb{Z})$) | $\exp_{\mathbb{C}^g}$ on universal cover; **`[NULL]` on compact $A_p$** | $\Omega(H_5) \sim \Omega_{\zeta_5}$ (only $\chi_{10} \neq 0$); $\pi_1$-rigidity blocks compact $r=3$ |
| **$s = -3, -4, -6$** *(split higher-genus)* | **Non-Riemannian Finsler $L^d$** ($C_{ijk} \neq 0$) + **Split Elliptic Jacobians** | $g_0 = 1, 1, 2$ (all split to $E_0, E_i, E_\pm$) | Dixon $(\operatorname{sm},\operatorname{cm})$ / $E_0, E_i$ elliptic group law | $\mathbb{Z}[\omega]$ ($s=-3, -6$) & $\mathbb{Z}[i]$ ($s=-4$) CM; curved Finsler `[NULL]` | Universal cover $\mathbb{C}$ only; **`[NULL]` on compact $E$** | Non-Berwald/Non-Landsberg; cubic $v_g = p^2/E^2$, $\gamma_3 = (1-v_g^{3/2})^{-1/3}$ |
| **$s = -2$** | **UNIQUE Riemannian / Einstein Vacuum Slice** ($\mathbb{H}^n, S^n, \mathrm{dS}_4, \mathrm{AdS}_4$) | $g_0 = 0$ conic, $g_1 = 1$ ($E_{u,q}$) | **Tier 1** Ungar gyrogroup ($q \neq 0$); Tier 4 on 1D rays | Gyrovector scalar $\otimes$; vector dist **`[NULL]`** ($R \neq 0$) | Tier 4 along 1D rays via $\Phi_{-2,q}^{(0)}$; multi-D **`[NULL]`** | Deicke–Cartan uniqueness ($C_{ijk} \equiv 0 \iff d = 2$) |
| **$s = -1$** | **Flat Euclidean / Affine Slice** ($\mathbb{R}^n, +$) | Flat ($R \equiv 0$) | Standard $a + b$ (Abelian group) | Standard $a \cdot b$ (field!) | Full classical tower $H_r$ ($r = 1, 2, 3, 4, \dots$) | Tier 4 global Abelianization baseline |
| **$s \in (-1, 0)$** *(and $(0, 1)$)* | **Non-Convex Astroid Quasi-Norm Window** | Non-convex ($d^2 y/dx^2 > 0$) | $a \oplus_{-p} b = (a^p + b^p)^{1/p}$ (e.g. $a+b+2\sqrt{ab}$) | Distributive over $\times$ on $\mathbb{R}_{>0}$ | Semifield tower via $x \mapsto x^p$ | **Reverse Minkowski `[NULL]`** (triangle inequality fails!) |
| **$s = 0$** | **Geometric-Mean Pinch** ($M_0 = \sqrt{ab}$) | Degenerate limit | Unnormalized blows up/collapses; normalized $\sqrt{ab}$ | $M_0$ is multiplicative mean | Singular transition $s^- \leftrightarrow s^+$ | $\ln(M_{-s}/\sqrt{ab}) = -\frac{s}{8}L^2 + \frac{s^3}{192}L^4 - \cdots$ |
| **$s > 0$** *(finite)* | **$J$-Inverted Harmonic / Conformal Dual** ($s = +1$: $\frac{ab}{a+b}$; $s = +2$: $\frac{ab}{\sqrt{a^2+b^2}}$) | Isomorphic via $J(x) = 1/x$ | $J(J(a)\oplus_{-s} J(b))$ | **Distributive semifield** over $\times$ | Full $J$-conjugated positive-$s$ tower! | Exact order-reversing multiplicative involution $J$ |
| **$s = +\infty$** | **Min-Plus Tropical Semiring** $(\mathbb{R}, \min, +)$ | Piecewise-linear | $\min(a, b)$ (**no inverses** `[NULL]`) | $a + b$ (**distributive!**) | **$J$-dual $r \mapsto r - 1$ tower closes ALL $r \ge 2$!** | Exact dual of Max-Plus via $J(x) = 1/x$ ($x \mapsto -x$) |
| **$s = i t$** *(imaginary fiber)* | **Mellin-Oscillatory Fiber** | Complex oscillatory | $2(ab)^{-it/2}\cos(\frac{t}{2}\ln\frac{a}{b})$ | Broken at interference walls | **`[NULL]`** globally (branch singularities) | Destructive-interference walls $\frac{t}{2}\ln\frac{a}{b} = (k+\frac{1}{2})\pi$ |

---

### 4.4 Honest Epistemic Synthesis: Closing the $r > 2$ Gap vs. Unconditional `[NULL]` & `[OPEN]` Boundaries

1. **Where the $r > 2$ Gap CLOSES CLEANLY (`[PROVED (unconditional)]`):**
   - **Flat 2D (and $(p-1)/2$-D) CM Lifts at $s = -5, -7, -p$:** Lifting from the curved 1D curve $H_p$ into its flat simple Jacobian $A_p = \mathbb{C}^{(p-1)/2}/\Lambda$ restores exact associative $r = 1$ addition and exact associative, distributive $r = 2$ Penrose $\mathbb{Z}[\zeta_p]$ multiplication; passing to the universal cover $\mathbb{C}^{(p-1)/2}$ closes explicit 2D/multi-D CM $r = 3$ exponentiation $\exp_{\mathbb{C}^g}$.
   - **Tropical Limits $s \to \pm\infty$ (Max-Plus & Min-Plus):** The exact global rank shift $T_r = H_{r-1}$ ($r \ge 2$) closes the **ENTIRE infinite hyperoperation tower $r = 1, 2, 3, 4, \dots$** inside an associative, distributive idempotent semiring.
   - **Positive-$s$ Harmonic/Conformal Mirror ($s > 0$):** Global $J$-conjugation $J(x) = 1/x$ transports the entire flat/positive-$s$ hyperoperation tower isomorphically across $s = 0$.
   - **1D Geodesic Rays of Curved Spaces ($s = -2, -3$):** Along 1D rays (via $\Phi_{-2, q}^{(0)}$ or Dixon's elliptic rapidity $\eta \in [0, K_3)$), intrinsic curvature vanishes and Construction A closes higher ranks up to the rapidity horizon.

2. **Unconditional `[NULL]` Obstructions (Hard Walls — Cannot Be Bypassed Without Changing the Category):**
   - **`[NULL]` 1 (Scalar Curved Distributive Rings):** No smooth single-valued multiplication with any invertible element distributes over curved geodesic addition when $R_O \neq 0$ ([`geometric_arithmetic_mine_5d.md`](file:///D:/Math/operator_theory/theorems/geometric_arithmetic_mine_5d.md) Theorem 1.4).
   - **`[NULL]` 2 (Genus $g \ge 2$ Curve Group Law):** $H_5$ itself admits no algebraic group law (Hurwitz); the Abel–Jacobi dimensional jump to 2D $A_5$ is mandatory.
   - **`[NULL]` 3 (Compact $r = 3$ Descent on $A_5$):** No continuous or holomorphic binary operation $A_5 \times A_5 \to A_5$ can extend $\mathbb{Z}[\zeta_5]$-multiplication (unconditionally blocked by BOTH $\operatorname{Re}(\Lambda_4) \neq 0$ and $\pi_1$-homotopy rigidity, Theorem 1.3(3)).
   - **`[NULL]` 4 (Tropical Additive Inverses):** Idempotency ($\max(a, a) = a$ or $\min(a, a) = a$) unconditionally destroys all non-identity additive inverses at $s = \pm\infty$ (Theorem 3.2(2)).
   - **`[NULL]` 5 (Convex Norm Geometry on $0 < |s| < 1$):** Reverse Minkowski unconditionally breaks the triangle inequality throughout the astroid window (Theorem 4.2(1)).
   - **`[NULL]` 6 (Global Single-Valued Imaginary Fiber $s = i t$):** Destructive-interference walls $\frac{t}{2}\ln\frac{a}{b} = (k + \frac{1}{2})\pi$ force logarithmic branch singularities (Theorem 4.2(2)).

3. **Cleanly Isolated `[OPEN]` Frontiers:**
   - **`[OPEN]` 1 (Genus-2 Numeric Nesterenko at $\Omega_{\zeta_5}$):** Proving unconditionally that $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}\bigl(\pi, \Gamma(1/5), \Gamma(2/5)\bigr) = 3$ (the $s = -5$ numeric step of [`siegel_h2_ramanujan_nesterenko_5d.md`](file:///D:/Math/operator_theory/theorems/siegel_h2_ramanujan_nesterenko_5d.md)'s Schanuel Staircase, anchored directly on our certified $\chi_{10}(\Omega_{\zeta_5}) = \frac{\Gamma(1/5)^{30}\Gamma(2/5)^{10}}{2^{32}\cdot 5^5 \cdot \pi^{30}}$).
   - **`[OPEN]` 2 (Higher-Prime $s = -p$ Siegel Modular Points):** Explicit $\operatorname{Sp}(p - 1, \mathbb{Z})$ CM period matrices $\Omega_{\zeta_p} \in \mathbb{H}_{(p-1)/2}$ and vanishing loci of genus-$\frac{p-1}{2}$ Siegel modular forms for $p = 7, 11, \dots$.
   - **`[OPEN]` 3 (Curved Tropical Higher-Rank Hyperoperations):** Determining whether a non-trivial $q$-deformed tropicalization of $r \ge 3$ preserves a piecewise-linear hyperfield structure across the supercritical reflection wall $a + b = 2 c_{\max}$ of Theorem 3.1(3).
   - **`[OPEN]` 4 (Phenomenological Bounds on Cubic/Bogoslovsky Finsler Dispersion):** Tightening experimental bounds on anisotropic $O(v_g^{3/2})$ cubic dispersion and Bogoslovsky $b$-parameter departures from $s = -2$ Lorentz invariance.

---

### 4.5 Complete Verification Ledger (`verify_beyond_s2_jacobian_tropical_5d.py`)

| Check | Scope & Methods | Key Certified Outputs | Status |
|---|---|---|---|
| **Check `1`** | `SymPy` exact $s = -5$ iso, Fermat quintic quotient $F_5 \to \mathcal{C}_{5,4/5}^{(0)}$, $H^0(F_5, \Omega^1)$ partition, $C_4$ Galois disc $+5$, $H_6 \to E_0^2$, prime-$p$ stabilizer ($p \in [5..47]$) | `iso diff = 0`, `Fermat rem = 0`, `disc = +5`, `j(H_6 quotients) = (0, 0)`, all $13$ primes `Stab = {1}` | **`PASS`** (`0.24s`) |
| **Check `2`** | 155-dps quadrature vs. Beta $I_1, I_2$, canonical $\Omega(H_5)$, exact $T_{11}, \gamma \in \operatorname{Sp}(4, \mathbb{Z})$, 145-dps Igusa $(\psi_4, \psi_6, \chi_{10}, \chi_{12})$, $\chi_{10}$ modularity, $\operatorname{Re}(\Lambda_4)$ wall | `err_I1 = err_I2 = 0.0`, `sym_err = 2.91e-156`, `T11 err = 5.86e-156`, `gamma err = 7.82e-156`, `|chi10 - exact| = 1.65e-149` | **`PASS`** (`2.61s`) |
| **Check `3`** | `SymPy` exact $(g_{ij}, \det g, C_{ijk}, I_k, F^2\|C\|^2)$ for $(1+1)$D $F_3$, $(3+1)$D $F_{\mathrm{BM}}$, $(1+1)$D Bogoslovsky $F_b$, and cubic dispersion $E^3 - p^3 = m^3$ | $\det g_3 = -\frac{2tx}{(t^3-x^3)^{2/3}}$, $F_3^2\|C\|^2 = -\frac{(t^3+x^3)^2}{8t^3x^3}$, $\det g_{\mathrm{BM}} = -\frac{1}{256}$, $\gamma_3 = 1 + \frac{1}{3}v_g^{3/2} + \frac{2}{9}v_g^3 + \cdots$ | **`PASS`** (`1.97s`) |
| **Check `4`** | `SymPy` Weierstrass bridge ($g_2=0, g_3=\frac{1}{27}$) & nonsingular Dixon law + 155-dps $K_3$, $(\operatorname{sm}, \operatorname{cm})$, $\mathbb{Z}[\omega]$ CM, timelike $t^3 - x^3 = 1$ associativity & horizon | `K3 err = 2.33e-156`, `sm^3+cm^3-1 = 5.71e-155`, `Z[omega] CM = 2.61e-156`, `assoc err = 1.54e-154`, $1-v(K_3-10^{-10}) = \texttt{3.33e-31}$ | **`PASS`** (`1.70s`) |
| **Check `5`** | `SymPy` finite-$\beta$ Maslov isomorphism & $O(q)$ defect + 80-dps sharp $\frac{\ln 2}{\beta}$ bound & curved Model A / Model B tropical limits ($\beta = 600$) | `max_ratio = 1.0`, Model A err `1.46e-29`, Model B err `1.29e-50` | **`PASS`** (`0.15s`) |
| **Check `6`** | `SymPy` Maslov rank conjugation + shifted identities $T_1..T_4$ + 60-dps tropical polynomial (`beta=500`) + idempotency `[NULL]` inverse & cancellation collapse | `poly err = 1.07e-111 <= ln(4)/500`, `invertible = [0]`, cancellation gap `1.44e-67` | **`PASS`** (`0.03s`) |
| **Check `7`** | `SymPy` global $J$-conjugacy, $s = \pm 1, \pm 2, \pm 3, \pm\infty$, curved $q$-dual, positive-$s$ distributivity, & $s \to 0$ cumulant expansion (60 dps) | All symbolic diffs `= 0`; $s = 10^{-12}$ asymptotic err `6.77e-38` | **`PASS`** (`0.26s`) |
| **Check `8`** | `SymPy` $s = -1/2$ cross-term, $s = -2/3$ astroid $d^2 y/dx^2 > 0$ & midpoint norm $\sqrt{2} > 1$, imaginary Mellin identity + 80-dps interference zero & phase | `zero err = 1.03e-81`, `Mellin phase err = 2.64e-82` | **`PASS`** (`0.24s`) |
| **TOTAL** | **`8/8` Master Checks — Strict $\le 4$-Thread Cap (`OMP/OPENBLAS/MKL/NUMEXPR/RAYON = 4`)** | **Exit Code `0` — `0` Failures** | **`8/8 PASS`** (`7.22s`) |
