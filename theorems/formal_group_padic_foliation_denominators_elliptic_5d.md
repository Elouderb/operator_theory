# Formal-Group-Law Classification of $p$-Adic Operator-Power Denominators, Elliptic & Hyperelliptic 5D Master Space Foliations ($E_i, E_0, H_5$), Multi-Variable Formal Flows, and $p$-Adic Convergence Radius Boosts

> *Direct foundation:* [`generalized_uniformizer_measures_wright_curved_s_minus2_5d.md`](file:///D:/Math/operator_theory/theorems/generalized_uniformizer_measures_wright_curved_s_minus2_5d.md) (Pillar 4, Theorems 4.1–4.2: universal formal-flow $p$-adic integrality equivalence $p \nmid \widetilde{L}_m(\mathcal{D}_P) \iff \Phi_P \in \mathbb{Z}_{(p)}[Y][[t]] \iff g_P \in \mathbb{Z}_{(p)}[[u]] \iff v_p(a_k) \ge v_p(k+1)$, exact quadratic formula $L_m(\mathcal{D}_q) = m!/\prod_{p\in\{2\}\cup\{p\mid q\}} p^{v_p(m!)}$, $3$-free cyclotomic $1+Y+Y^2$, and the downward pole propagation surprise on $1+Y^5$ at $p=7$).  
> *Verification suite:* [`verify_formal_group_padic_foliation_denominators_elliptic_5d.py`](file:///D:/Math/operator_theory/scratch/verify_formal_group_padic_foliation_denominators_elliptic_5d.py) (**12 / 12 checks PASSED, 0 FAILED in `0.58s`**, exit code `0`, strictly $\le 4$ CPU threads: 100% exact `Fraction`/integer/polynomial/bivariate-series arithmetic and exact $\bmod\, 3^{100}$, $\bmod\, 2^{160}$, $\bmod\, 3^{80}$, $\bmod\, 7^{60}$ $p$-adic certifications).

**Date:** 2026-12-29  
**Executive Summary:** Extends Pillar 4's Universal $p$-Adic Operator-Power Denominator Law across four frontier pillars — establishing an exact closed formula for the **first failure degree** $m_{\min}(P, p) = p^{1 + s_*}$ (solving downward pole propagation completely), a **3-tier formal-group-law hierarchy**, a **height-2 supersingular $m = p \to p^2$ delay theorem** on CM elliptic 5D Master Space foliations ($E_i, E_0$) alongside a **5-way Cartier-kernel / cubic $m = p^3$ delay discovery** on the genus-2 Penrose hyperelliptic curve $H_5$, an exact **multi-variable formal-flow integrality and half-factorial $2$-adic savings law** for 2D Master Space flows, and an unconditional **$p$-adic convergence radius boost theorem** certified inside the boosted annuli $R_p(\exp_p) < |t|_p < R_p(\Phi)$ up to $\bmod\, 3^{100}, 2^{160}, 3^{80}, 7^{60}$:

1. **Pillar 1 — Exact First-Failure Degree $m_{\min}(P, p) = p^{1 + s_*}$, Cartier $p$-Curvature Identity, & 3-Tier Formal-Group-Law Hierarchy:**
   - **Theorem 1.1 (Universal Cartier $p$-Curvature Identity & Exact First-Failure Law; `[PROVED (unconditional)]`):** For ANY $P(Y) \in \mathbb{Z}[Y]$ with $p \nmid P(0)$ and $1/P(Y) = \sum_{k \ge 0} a_k Y^k$, proves unconditionally via the shifted compositional inverse $h_Y(\Delta) = \int_0^\Delta \frac{dv}{P(Y+v)} = \sum_{n \ge 1} b_n(Y)\Delta^n$ ($b_n(Y) = \sum_{j \ge n-1}\binom{j+1}{n}\frac{a_j}{j+1} Y^{j+1-n}$) and Lucas's theorem that whenever $p$ is NOT free:
     $$\boxed{\;m_{\min}(P, p) \;=\; p^{1 + s_*}, \qquad s_* \;:=\; \min\bigl\{v_p(a_k) : k \ge 0,\; v_p(a_k) < v_p(k + 1)\bigr\}, \qquad v_p\bigl(\widetilde{L}_{p^{1 + s_*}}(\mathcal{D}_P)\bigr) \;=\; 1!\;}$$
     Proves in 6 lines the characteristic-$p$ Cartier $p$-curvature identity $D_P^p(Y) \equiv -P(Y)\partial_Y^{p-1}(P(Y)^{p-1}) \equiv P(Y)\sum_{j \ge 0}([Y^{pj+p-1}] P(Y)^{p-1}) Y^{pj} \pmod p$, explaining downward pole propagation completely (e.g., $1 + Y^5$ at $p = 7$: $k_* + 1 = 21$, $s_* = 0 \implies m_{\min} = 7$; $1 + 3 Y^{26}$ at $p = 3$: $k_* + 1 = 27$, $s_* = 1 \implies m_{\min} = 9$; $1 + 9 Y^{26}$ at $p = 3$: $s_* = 2 \implies m_{\min} = 27$!).
   - **Theorem 1.2 (Exact Formal-Group Equivalence & 3-Tier Hierarchy; `[PROVED (unconditional)]` + `[CITED]`):** Defining $F_P(u, v) := g_P^{-1}(g_P(u) + g_P(v))$ (with invariant differential $du/P(u)$), proves unconditionally that **$D_P$ is $p$-free iff $F_P \cong_{\mathbb{Z}_{(p)}} \widehat{\mathbb{G}}_a$** (Tier 1), isolates **Tier 2** ($F_P \in \mathbb{Z}_{(p)}[[u, v]]$ non-additive — ZERO downward propagation, degree-by-degree equality $v_p([t^m]\Phi_P) = v_p([t^m]\varphi_P)$, including exact closed forms $F_{1+qY^2} = \frac{u+v}{1-quv}$, $F_{1+Y+Y^2} = \frac{u+v+uv}{1-uv}$, and the **new Honda height-1 classification** $1 \pm Y^d \in \text{Tier 2} \iff p \equiv 1 \pmod d$), and isolates **Tier 3** ($F_P \notin \mathbb{Z}_{(p)}[[u, v]]$, sole cause of downward propagation, featuring the late-failing surprise **$1 + 3 Y^8$ at $p = 3$** whose $F_P(u, u)$ remains $3$-integral through degree $73$ and breaks at exact degree **$81 = 3^4$**!).

2. **Pillar 2 — Elliptic & Hyperelliptic 5D Master Space Foliations ($E_i, E_0, H_5$): Exact Ordinary vs. Supersingular Dichotomy & Genus-2 Cartier-Kernel Cubic Delay:**
   - **Theorem 2.1 (Ambient-to-Curve Equivalence for Binomial 5D Foliations; `[PROVED (unconditional)]`):** For EVERY ambient 3D foliation $\mathcal{D}_{d, \epsilon} = \partial_X + W\partial_Y + \frac{\epsilon d}{2} Y^{d-1}\partial_W$ ($W^2 = 1 + \epsilon Y^d$, $\epsilon = \pm 1$) and every odd prime $p$, proves via weighted homogeneity and the unimodular change of basis $\mathbb{Z}[Y, W] \cong \mathbb{Z}[Y, c] \oplus W\mathbb{Z}[Y, c]$ ($c = W^2 - \epsilon Y^d$) that the ambient 3D operator-power denominators have the **exact same** first failure degree $m_{\min}(\mathcal{D}_{d, \epsilon}, p) = p^{1 + s_*(d, p)}$ as the 1D curve flow $\sqrt{1 + \epsilon Y^d}\partial_Y$!
   - **Theorem 2.2 (Supersingular Height-2 Delay for CM Elliptic $E_i, E_0$ & 5-Way Cartier-Kernel Cubic Delay for Penrose $H_5$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`):** Via Kummer's base-$p$ carry theorem on $\binom{2n}{n}$ applied to $g_E(u) = \int_0^u dy/\sqrt{1 + \epsilon y^d}$:
     - **CM Elliptic $E_i$ ($W^2 = 1 - Y^4$, $j = 1728$, CM by $\mathbb{Z}[i]$):** Ordinary $p \equiv 1 \pmod 4 \implies m_{\min} = p$; **EVERY supersingular $p \equiv 3 \pmod 4 \implies m_{\min} = p^2$** (certified exact $p=3 \to m=9$, $p=7 \to m=49$)!
     - **CM Elliptic $E_0$ ($W^2 = 1 - Y^3$, $j = 0$, CM by $\mathbb{Z}[\omega]$):** Wild $p = 3 \implies$ **$3$-FREE for all $m \ge 1$**; ordinary $p \equiv 1 \pmod 3 \implies m_{\min} = p$; **EVERY supersingular $p \equiv 2 \pmod 3 \implies m_{\min} = p^2$** (certified exact $p=5 \to m=25$)!
     - **Penrose Genus-2 Hyperelliptic $H_5$ ($W^2 = 1 + Y^5$):** Uncovers a **5-way exact split** governed by the $2 \times 2$ Hasse–Witt / Cartier–Manin matrix $M_p$ on $\langle \omega_1 = dY/W, \omega_2 = Y dY/W \rangle$:
       * $p = 5$: **$5$-FREE** ($\forall m \ge 1$);
       * $p \equiv 1 \pmod 5$ (ordinary): $m_{\min} = p$;
       * **$p \equiv 3 \pmod 5$ (supersingular $a = 1$, $M_p = \bigl(\begin{smallmatrix} 0 & 0 \\ * & 0 \end{smallmatrix}\bigr)$, $C(\omega_1) \neq 0$): $m_{\min} = p$** (certified $p = 3, 13$ — splits the supersingular non-superspecial locus in half!);
       * $p \equiv 4 \pmod 5$ (superspecial, $M_p = 0$): **$m_{\min} = p^2$** ($p = 19 \to 361$);
       * **$p \equiv 2 \pmod 5$ (supersingular $a = 1$, $M_p = \bigl(\begin{smallmatrix} 0 & * \\ 0 & 0 \end{smallmatrix}\bigr)$, $C(\omega_1) = 0$): CUBIC DELAY $m_{\min} = p^3$** (two forced base-$p$ carries! $p = 7 \to 343$, $p = 17 \to 4913$)!

3. **Pillar 3 — Multi-Variable Formal-Flow Integrality, Complexification Conservation, & Coupled $s = -2$ Half-Factorial $2$-Adic Law:**
   - **Theorem 3.1 (`[PROVED (unconditional)]`):** Extends formal-flow equivalence AND the universal **prime-power first-failure law** ($m_{\min}(\mathcal{D}, p) = p^r$, $v_p(\widetilde{L}_{p^r}) = 1$) to arbitrary $d$-dimensional polynomial vector fields $V = \sum_{i=1}^d P_i(\mathbf{Y})\partial_{Y_i}$, establishes exact criteria for additive/linear skew-product extensions and complexification conservation ($\widetilde{L}_m(\mathcal{D}_{P_1, P_2}) = \widetilde{L}_m(\mathcal{D}_P)$), and certifies exact $L_m$ through $m = 10$ across five 2D Master Space flows: Gaussian $1+Z^2$ ($2$-free, $L_m = (m!)_{\mathrm{odd}}$), Eisenstein $1+Z+Z^2$ ($3$-free, $L_m = m!/3^{v_3(m!)}$), Lotka–Volterra ($L_m = m!$), $2$-free skew-product $(1+Y_1^2, 2 Y_1 Y_2)$ ($L_m = (m!)_{\mathrm{odd}}$), and the **coupled $s = -2$ / Lambert 5D flow** $(1+Y_1^2, Y_2(1+Y_1))$, for which we prove unconditionally via the exact closed form $\Phi_2(t, Y_1, Y_2) = Y_2 \frac{e^{(1+i)t}}{1 + (1 + i Y_1)\frac{e^{2it}-1}{2}}$ the **half-factorial $2$-adic savings law** $v_2(\widetilde{L}_m) \le v_2(\lfloor m/2 \rfloor!) = v_2(m!) - \lfloor m/2 \rfloor$ (exact equality $m = 1 \dots 10$, $m_{\min}(p = 2) = 4 = 2^2$!).

4. **Pillar 4 — Universal Newton-Slope $p$-Adic Radius Boost & Exact High-Precision Certifications ($\bmod\, 3^{100}, 2^{160}, 3^{80}, 7^{60}$):**
   - **Theorem 4.1 (Universal Newton-Slope Radius Law & Supersingular Elliptic Radius Boost; `[PROVED (unconditional)]` + `[CITED]`):** Proves unconditionally $v_p([t^m]\varphi(t)) \ge -(m - 1)\lambda_p(g)$ ($\lambda_p(g) := \sup_{k \ge 2} \frac{(-v_p(g_k))_+}{k-1}$), forcing $R_p(\varphi) \ge 1 > p^{-1/(p-1)} = R_p(\exp_p)$ for EVERY $p$-free foliation, and proves exact equality:
     - **Eisenstein $1+Y+Y^2$ at $p=3$:** exact mod-$3$ cubic $t(1-\varphi_3^3) \equiv \varphi_3 + \varphi_3^2 \pmod 3 \implies R_3(\varphi_3) = 1 > 3^{-1/2}$; certifies BOTH the **boundary/boosted root** of $y\varphi_3(y) = -3$ in ramified $\mathbb{Q}_3(\sqrt{-3})$ at $v_3(y) = \frac{1}{2}$ (where $\exp_3(y)$ diverges while $\varphi_3(y)$ and the Eisenstein $\sqrt{-3}$-rescue $\exp_3(\sqrt{-3}\, y)$ converge!) $\bmod\, 3^{100}$ AND the unramified root $y\varphi_3(y) = 9$ $\bmod\, 3^{100}$, yielding unconditional $\mathbb{Z}[\omega]$ effective $3$-adic irrationality measures with **ZERO norm-squaring penalty** ($C_3^{\mathrm{sharp}} = \mathbf{29.70}$ for $z_0 = 9$, and $\mathbf{9.90}$ for $z_0 = 81$)!
     - **$2$-Adic Quadratic Boost ($1 + q Y^2$, $q = 3, 5$):** certifies $y\varphi_q(y) \equiv 20 \pmod{32}$ and exact roots of $y\varphi_3(y) = 20$ and $y\varphi_5(y) = 20$ $\bmod\, 2^{160}$ right on $|y|_2 = \frac{1}{2} = R_2(\exp_2)$!
     - **Supersingular Elliptic $E_i$ ($p \equiv 3 \pmod 4$) & $E_0$ ($p \equiv 2 \pmod 3$):** proves **exact radius** $R_p(\mathrm{sl}_p) = p^{-1/(p^2 - 1)} > p^{-1/(p - 1)} = R_p(\exp_p)$ (via $p$-torsion zeros of $g_{E_i}$) and certifies ODE + exact inverse + Fagnano duplication **strictly inside the boosted annuli** at $t = 3^{1/4}$ ($|t|_3 = 0.7598 \in (0.5774, 0.8717)$) **$\bmod\, 3^{80}$** and $t = 7^{1/8}$ ($|t|_7 = 0.7841 \in (0.7230, 0.9603)$) in $\mathbb{Z}_7[\sqrt{7}]$ **$\bmod\, 7^{60}$**! Also establishes the exact 5-way hyperelliptic radius atlas for $H_5$, including the **cubic radius boost** $R_p(\varphi_{H_5}) = p^{-1/(2 p^3 - 1)}$ at $p \equiv 2 \pmod 5$ ($R_7 = 7^{-1/685} = 0.99716\ldots$)!

---

## 0. Provenance Legend, Cited Literature, & Master Theorem Index

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph relying only on elementary algebra, formal power series, $p$-adic analysis, and explicitly `[CITED]` theorems. |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact `Fraction`/integer/polynomial/bivariate-series algebra or exact $\bmod\, 3^{100}, 2^{160}, 3^{80}, 7^{60}$ $p$-adic arithmetic in [`verify_formal_group_padic_foliation_denominators_elliptic_5d.py`](file:///D:/Math/operator_theory/scratch/verify_formal_group_padic_foliation_denominators_elliptic_5d.py) (`12/12 PASS` in `0.58s`). |
| **`[CITED]`** | Published proved theorems: **Lucas (1878)**, **Kummer (1852)**, **Wilson (1770)**, **Cartier (1957)**, **Lazard (1955)**, **Honda (1970)**, **Dieudonné–Dwork**, **Atkin–Swinnerton-Dyer (1971)**, **$p$-adic Weierstrass Preparation**, and Pillar 4 of our prior monograph. |
| **`[NUMERICAL]`** | Floating-point display of exact $p$-adic radii $p^{-\lambda}$ or Hermite constants $C_3^{\mathrm{sharp}}$. |
| **`[NULL]`** | Proved non-integrality (Tier-3 failure of $F_P$), absence of $p$-free primes (Lotka–Volterra, $1+Y+Y^2+Y^3$), or breakdown of naive supersingular delay on $H_5$ at $p \equiv 3 \pmod 5$. |
| **`[OPEN]`** | Genuine open mathematical frontier strictly preserved here — notably effective $p$-adic irrationality measures for non-exponential elliptic roots $\mathrm{sl}_p(y) = a/b$ and exact $v_p(\widetilde{L}_m)$ closed formulas for general non-binomial higher-genus curves. |

| Pillar & Theorem | Headline Result | Check (`12/12 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Cartier $p$-Curvature Identity & Exact First-Failure Law:** $D_P^p(Y) \equiv P(Y)\sum_j ([Y^{pj+p-1}] P^{p-1}) Y^{pj} \pmod p$; exact $m_{\min}(P, p) = p^{1+s_*}$ and $v_p(\widetilde{L}_{p^{1+s_*}}) = 1$ via shifted inverse $b_n(Y) = \sum_{j \ge n-1}\binom{j+1}{n}\frac{a_j}{j+1}Y^{j+1-n}$ | Checks `1.1–1.2` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. 1.2** | **3-Tier Formal-Group-Law Hierarchy:** Tier 1 ($F_P \cong_{\mathbb{Z}_{(p)}} \widehat{\mathbb{G}}_a \iff p$-free), Tier 2 ($F_P \in \mathbb{Z}_{(p)}[[u,v]]$, zero downward propagation; exact $1\pm Y^d \in \text{Tier 2} \iff p \equiv 1 \pmod d$), Tier 3 ($F_P \notin \mathbb{Z}_{(p)}[[u,v]]$, including $1+3Y^8$ failing $F(u,u)$ at exact deg $81 = 3^4$!) | Check `1.3` | `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]` |
| **II · Thms. 2.1–2.2** | **Elliptic & Hyperelliptic 5D Foliations ($E_i, E_0, H_5$):** Ambient-to-curve exact equivalence; height-2 supersingular $p \to p^2$ delay on $E_i$ ($p \equiv 3 \pmod 4$) and $E_0$ ($p \equiv 2 \pmod 3$; $3$-free!); **5-way Cartier-kernel split on $H_5$** ($p=5$: free; $p \equiv 1,3$: $p$; $p \equiv 4$: $p^2$; **$p \equiv 2$: cubic $p^3$ delay!**) | Checks `2.1–2.3` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **III · Thms. 3.1–3.2** | **Multi-Variable Formal-Flow Integrality & 2D 5D Flows:** Global equivalence + universal prime-power first-failure law ($m_{\min} = p^r, v_p = 1$) in $\mathbb{Z}[X, \mathbf{Y}]$; skew-product & complexification laws; exact $L_m$ ($m \le 10$) for 5 flows; **half-factorial $2$-adic law** $v_2(\widetilde{L}_m) \le v_2(\lfloor m/2 \rfloor !)$ on coupled $(1+Y_1^2, Y_2(1+Y_1))$ | Checks `3.1–3.2` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **IV · Thms. 4.1–4.3** | **Universal Newton-Slope $p$-Adic Radius Boost & Certifications:** $R_3(\varphi_{1+Y+Y^2}) = 1$ (ramified $y\varphi_3(y)=-3$ at $v_3=\frac{1}{2}$ & unramified $=9$ $\bmod\, 3^{100}$, $\mathbb{Z}[\omega]$ $C_3 = 29.70 / 9.90$); $2$-adic $1+qY^2$ ($q=3,5$) $\bmod\, 2^{160}$; **supersingular $R_p(\mathrm{sl}_p) = p^{-1/(p^2-1)}$** certified at $t = 3^{1/4}$ $\bmod\, 3^{80}$ & $t = 7^{1/8}$ $\bmod\, 7^{60}$; $H_5$ 5-way radius atlas ($R_7 = 7^{-1/685}$) | Checks `4.1–4.4` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[OPEN]` |

---

## Part I — Pillar 1: Exact Failure-Order Law, Cartier $p$-Curvature, & 3-Tier Formal-Group-Law Hierarchy

Recall the notation from Pillar 4 of [`generalized_uniformizer_measures_wright_curved_s_minus2_5d.md`](file:///D:/Math/operator_theory/theorems/generalized_uniformizer_measures_wright_curved_s_minus2_5d.md): for $P(Y) \in \mathbb{Z}[Y]$, set $D_P := P(Y)\partial_Y$, $\mathcal{D}_P := \partial_X + D_P$, $\Phi_P(t, Y) := \exp(t D_P)(Y) = \sum_{m=0}^\infty c_m(Y) t^m$ with $c_m(Y) := \frac{1}{m!} D_P^m(Y) \in \mathbb{Q}[Y]$, and
$$\widetilde{L}_m(\mathcal{D}_P) \;:=\; \operatorname{lcm}\Bigl\{\operatorname{denom}\bigl(\text{coeffs of }\tfrac{1}{m!}\mathcal{D}_P^m(F)\bigr) : F \in \mathbb{Z}[X, Y]\Bigr\}. \tag{1.1}$$
When $p \nmid P(0)$, write $1/P(Y) = \sum_{k=0}^\infty a_k Y^k \in \mathbb{Z}_{(p)}[[Y]]$, $g_P(u) := \int_0^u \frac{dy}{P(y)} = \sum_{k=0}^\infty \frac{a_k}{k+1} u^{k+1}$, and $\varphi_P(t) := g_P^{-1}(t) = \Phi_P(t, 0)$. For any prime $p$ that is NOT free, define the **exact first-failure degree**
$$m_{\min}(P, p) \;:=\; \min\bigl\{m \ge 1 : p \mid \widetilde{L}_m(\mathcal{D}_P)\bigr\}, \qquad k_*(P, p) \;:=\; \min\bigl\{k \ge 0 : v_p(a_k) < v_p(k + 1)\bigr\}. \tag{1.2}$$

### 1.1 Theorem 1.1 — Exact First-Failure Degree $m_{\min}(P, p) = p^{1 + s_*}$ & Cartier $p$-Curvature Identity

**Theorem 1.1 (Exact First-Failure Law, Exact Deficit $v_p = 1$, & Cartier $p$-Curvature Identity; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1–1.2`).**
*Let $p$ be ANY prime and let $P(Y) \in \mathbb{Z}_{(p)}[[Y]]^\times$ (in particular, any $P(Y) \in \mathbb{Z}[Y]$ with $p \nmid P(0)$) with $1/P(Y) = \sum_{k=0}^\infty a_k Y^k$.*
1. **(Reduction to $c_m(Y) = \frac{1}{m!} D_P^m(Y)$):** *$m_{\min}(P, p) = \min\bigl\{m \ge 1 : c_m(Y) \notin \mathbb{Z}_{(p)}[[Y]]\bigr\}$; moreover, for EVERY $M \ge 1$,*
   $$\forall\, 1 \le m \le M,\;\; c_m(Y) \in \mathbb{Z}_{(p)}[[Y]] \quad\Longleftrightarrow\quad \forall\, 1 \le n \le M,\;\; b_n(Y) := \sum_{j=n-1}^\infty \binom{j+1}{n}\frac{a_j}{j+1}\, Y^{j+1-n} \in \mathbb{Z}_{(p)}[[Y]], \tag{1.3}$$
   *and at the exact first failure degree $M = m_{\min}(P, p)$,*
   $$c_M(Y) \;\equiv\; -P(Y)^{M+1}\, b_M(Y) \pmod{\mathbb{Z}_{(p)}[[Y]]}. \tag{1.4}$$
2. **(Exact Closed Formula for $m_{\min}(P, p)$ & Exact Unit Deficit):** *If $p$ is NOT free (i.e., $\{k \ge 0 : v_p(a_k) < v_p(k + 1)\} \neq \emptyset$), define*
   $$s_*(P, p) \;:=\; \min\bigl\{v_p(a_k) : k \ge 0,\;\; v_p(a_k) < v_p(k + 1)\bigr\} \;\in\; \mathbb{Z}_{\ge 0}. \tag{1.5}$$
   *Then unconditionally:*
   $$\boxed{\;m_{\min}(P, p) \;=\; p^{1 + s_*(P, p)} \qquad\text{AND}\qquad v_p\bigl(\widetilde{L}_{p^{1 + s_*}}(\mathcal{D}_P)\bigr) \;=\; \mathbf{1}!\;} \tag{1.6}$$
   *In particular, $m_{\min}(P, p) \le k_*(P, p) + 1$ ALWAYS, and downward pole propagation ($m_{\min} < k_* + 1$) occurs whenever $k_* + 1$ is NOT equal to $p^{1 + s_*}$ (e.g., whenever $s_* = 0$ and $k_* + 1 = q p$ with $q \ge 2$).*
3. **(Exact Characteristic-$p$ Cartier $p$-Curvature Formula for $P \in \mathbb{Z}[Y]$):** *For EVERY polynomial $P(Y) \in \mathbb{Z}[Y]$ (even without $p \nmid P(0)$!):*
   $$\boxed{\;D_P^p(Y) \;\equiv\; -P(Y)\,\partial_Y^{p-1}\!\bigl(P(Y)^{p-1}\bigr) \;\equiv\; P(Y)\sum_{j \ge 0} \Bigl([Y^{pj + p - 1}]\, P(Y)^{p-1}\Bigr) Y^{pj} \pmod p.\;} \tag{1.7}$$
   *Consequently, $m_{\min}(P, p) = p \iff s_*(P, p) = 0 \iff D_P^p(Y) \not\equiv 0 \pmod p \iff \exists\, j \ge 0,\; [Y^{pj+p-1}] P(Y)^{p-1} \not\equiv 0 \pmod p$.*

*Proof.*
**(1)** Write $R := \mathbb{Z}_{(p)}[[Y]]$. Since $\exp(t \mathcal{D}_P)(F) = F(X + t, \Phi_P(t, Y))$, strong induction on $M$ shows that $p \nmid \widetilde{L}_m(\mathcal{D}_P)$ for all $1 \le m \le M$ iff $c_m(Y) \in R$ for all $1 \le m \le M$ (taking $F = Y$ gives $\Rightarrow$; ring-homomorphism composition gives $\Leftarrow$). Now set $\Delta(t) := \Phi_P(t, Y) - Y = \sum_{m=1}^\infty c_m(Y) t^m$ ($c_1(Y) = P(Y) \in R^\times$). The autonomous flow law $g_P(\Phi_P(t, Y)) = g_P(Y) + t$ reads $h_Y(\Delta(t)) = t$, where
$$h_Y(\Delta) \;:=\; g_P(Y + \Delta) - g_P(Y) \;=\; \int_0^\Delta \frac{dv}{P(Y + v)} \;=\; \sum_{n=1}^\infty \frac{a_{n-1}(Y)}{n}\, \Delta^n,$$
with $a_{n-1}(Y) = \frac{1}{(n-1)!}\partial_Y^{n-1}(1/P(Y)) = \sum_{j=n-1}^\infty \binom{j}{n-1} a_j Y^{j-(n-1)}$. Using the exact binomial identity $\frac{1}{n}\binom{j}{n-1} = \frac{1}{j+1}\binom{j+1}{n}$ gives $b_n(Y) := \frac{a_{n-1}(Y)}{n} = \sum_{j=n-1}^\infty \binom{j+1}{n}\frac{a_j}{j+1} Y^{j+1-n}$, with $b_1(Y) = 1/P(Y) \in R^\times$. Extracting $[t^M]$ from $h_Y(\Delta(t)) = t$:
$$b_1(Y) c_M(Y) + \sum_{n=2}^{M-1} b_n(Y)\,[t^M]\bigl(\Delta(t)^n\bigr) + b_M(Y)\, c_1(Y)^M \;=\; 0. \tag{1.8}$$
If $b_1, \dots, b_{M-1} \in R$ and $c_1, \dots, c_{M-1} \in R$, the middle sum lies in $R$; multiplying by $P(Y) = b_1(Y)^{-1} \in R^\times$ yields $c_M(Y) \equiv -P(Y)^{M+1} b_M(Y) \pmod R$, proving both (1.3) and (1.4) by strong induction!

**(2)** Set $N := j + 1 \ge n$. The $Y^{N-n}$-coefficient of $b_n(Y)$ has exact $p$-adic valuation
$$v_p\!\left(\binom{N}{n}\frac{a_{N-1}}{N}\right) \;=\; v_p(a_{N-1}) + v_p\!\binom{N}{n} - v_p(N) \;=\; v_p(a_{N-1}) + v_p\!\binom{N-1}{n-1} - v_p(n). \tag{1.9}$$
- *Lower bound ($m_{\min} \ge p^{1 + s_*}$):* If (1.9) is $< 0$, then $v_p(a_{N-1}) < v_p(N)$ (from the middle form) and $v_p(a_{N-1}) < v_p(n)$ (from the right form). By definition (1.5), $s_* \le v_p(a_{N-1}) < v_p(n)$, so $v_p(n) \ge 1 + s_*$, forcing $n \ge p^{1 + s_*}$.
- *Upper bound ($m_{\min} \le p^{1 + s_*}$) & exact valuation $-1$:* Pick $k \ge 0$ achieving $v_p(a_k) = s_* < v_p(k + 1)$, set $N := k + 1$, $r := 1 + s_* \le v_p(N)$, and $n := p^r$. Because $p^r \mid N$, the base-$p$ expansion of $N - 1$ ends in $r$ consecutive digits equal to $p - 1$, matching every nonzero base-$p$ digit of $p^r - 1$. By Lucas's theorem (`[CITED]`), $\binom{N-1}{p^r - 1} \equiv \prod_{i=0}^{r-1}\binom{p-1}{p-1} = 1 \pmod p$, so $v_p\binom{N-1}{p^r - 1} = 0$ and (1.9) evaluates to $s_* + 0 - (1 + s_*) = -1 < 0$. Meanwhile, for EVERY $N \ge p^r$: if $v_p(a_{N-1}) \ge v_p(N)$ then (1.9) $\ge 0$; if $v_p(a_{N-1}) < v_p(N)$ then $v_p(a_{N-1}) \ge s_*$, so (1.9) $\ge s_* + 0 - (1 + s_*) = -1$. Thus $\min_j v_p([Y^j] b_{p^r}(Y)) = -1$, and by (1.4), $\min_j v_p([Y^j] c_{p^r}(Y)) = -1$. Since $[t^j]\Phi_P \in R$ for all $j < p^r$, every $[t^{p^r}] \Phi_P^b$ is congruent mod $R$ to $b Y^{b-1} c_{p^r}(Y)$, proving $v_p(\widetilde{L}_{p^{1+s_*}}(\mathcal{D}_P)) = 1$!

**(3)** For $p \nmid P(0)$, multiply (1.4) at $M = p$ by $p!$ and reduce mod $p$ (note: (1.4) holds even when $b_p \in R$, since $c_m \in R$ for all $m \le p - 1$ unconditionally as $v_p(m!) = 0$!). By Wilson's theorem (`[CITED]`), $(p - 1)! \equiv -1 \pmod p$, so:
$$D_P^p(Y) \;=\; p!\, c_p(Y) \;\equiv\; -(p-1)!\, P(Y)^{p+1}\, a_{p-1}(Y) \;\equiv\; P(Y)^{p+1}\, a_{p-1}(Y) \pmod p.$$
Since $a_{p-1}(Y) = \frac{1}{(p-1)!}\partial_Y^{p-1}(1/P(Y)) \equiv -\partial_Y^{p-1}\!\bigl(P(Y)^{p-1}/P(Y)^p\bigr) = -P(Y)^{-p}\partial_Y^{p-1}(P(Y)^{p-1}) \pmod p$ (as $\partial_Y(P^p) \equiv 0 \pmod p$), multiplying by $P(Y)^{p+1}$ gives $D_P^p(Y) \equiv -P(Y)\partial_Y^{p-1}(P(Y)^{p-1}) \pmod p$. For any monomial $Y^m$, $\partial_Y^{p-1}(Y^m) = m(m-1)\cdots(m-p+2) Y^{m-p+1}$ vanishes mod $p$ unless $m = p j + p - 1$, where it equals $(p-1)! Y^{pj} \equiv -Y^{pj} \pmod p$, giving (1.7). Finally, because (1.7) is a polynomial identity in the coefficients of $P$ over $\mathbb{F}_p[Y]$ that holds on the Zariski-open locus $P(0) \neq 0$, it holds identically for ALL $P \in \mathbb{F}_p[Y]$! $\blacksquare$

#### Table 1.1 — Certified Exact First-Failure Law $m_{\min}(P, p) = p^{1 + s_*}$ Across Flagship & Adversarial Polynomials (`Checks 1.1–1.2`)

| Foliation $P(Y)$ | Prime $p$ | First pole $k_* + 1$ of $g_P(u)$ | $v_p(a_{k_*})$ | Min $s_*$ | Predicted $p^{1+s_*}$ | Actual $m_{\min}$ & $v_p(\widetilde{L}_{m_{\min}})$ | Downward Propagation? |
|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $1 + q Y^2$ ($q \in \{1, 3, 5\}$, $p \nmid 2q$) | $3, 5$ | $p$ | $0$ | $0$ | $p$ | $p$ ($v_p = 1$) | No (Tier 2) |
| $1 + Y^3$ | $2, 5$ | $4,\; 10$ | $0,\; 0$ | $0,\; 0$ | $2,\; 5$ | $2,\; 5$ ($v_p = 1$) | **Yes** ($4 \to 2$, $10 \to 5$) |
| $1 + Y^4$ | $3, 5$ | $9,\; 5$ | $0,\; 0$ | $0,\; 0$ | $3,\; 5$ | $3,\; 5$ ($v_p = 1$) | $p=3$: **Yes** ($9 \to 3$); $p=5$: No |
| **$1 + Y^5$** | **$7$** | **$21$** | **$0$** | **$0$** | **$7$** | **$7$ ($v_7 = 1$)** | **Yes ($21 \to 7$!)** |
| **$1 + Y^6$** | **$5$** | **$25$** | **$0$** | **$0$** | **$5$** | **$5$ ($v_5 = 1$)** | **Yes ($25 \to 5$!)** |
| **$1 + 3 Y^8$** | **$3$** | **$9$** | **$1$** | **$1$** | **$9 = 3^2$** | **$9$ ($v_3 = 1$)** | No ($9 \to 9$) |
| **$1 + 3 Y^{26}$** | **$3$** | **$27$** | **$1$** | **$1$** | **$9 = 3^2$** | **$9$ ($v_3 = 1$)** | **Yes ($27 \to 9$!)** |
| **$1 + 9 Y^{26}$** | **$3$** | **$27$** | **$2$** | **$2$** | **$27 = 3^3$** | **$27$ ($v_3 = 1$)** | No ($27 \to 27$) |
| $1 + Y + Y^2 + Y^3$ | $2, 3, 5$ | $2,\; 6,\; 5$ | $0,\; 0,\; 0$ | $0,\; 0,\; 0$ | $2,\; 3,\; 5$ | $2,\; 3,\; 5$ ($v_p = 1$) | $p=3$: **Yes** ($6 \to 3$) |
| $1 + Y^2 + 2 Y^3$ / $1 + Y^2 + 4 Y^3$ | $2$ | $4,\; 8$ | $1,\; 2$ | $1,\; 2$ | $4,\; 8$ | $4,\; 8$ ($v_2 = 1$) | No |
| $1 + Y + Y^2 + 3 Y^8$ | $3$ | $9$ | $1$ | $1$ | $9$ | $9$ ($v_3 = 1$) | No |

---

### 1.2 Theorem 1.2 — Exact Formal-Group-Law Equivalence & The 3-Tier Hierarchy

For $P(Y) \in \mathbb{Z}_{(p)}[[Y]]^\times$ (with $P(0) \in \mathbb{Z}_{(p)}^\times$), define the **associated 1-parameter formal group law** over $\mathbb{Q}$:
$$F_P(u, v) \;:=\; g_P^{-1}\!\bigl(g_P(u) + g_P(v)\bigr) \;\in\; \mathbb{Q}[[u, v]], \qquad \omega_P(u) \;=\; \left(\frac{\partial F_P}{\partial v}(u, 0)\right)^{-1} du \;=\; \frac{P(0)}{P(u)}\, du. \tag{1.10}$$
Its autonomous flow is literally $\Phi_P(t, Y) = g_P^{-1}(t + g_P(Y)) = F_P(\varphi_P(t), Y)$.

**Theorem 1.2 (Formal-Group-Law Equivalence, 3-Tier Hierarchy, & Honda Classification for $1 \pm Y^d$; `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]`, Check `1.3`).**
1. **(Tier 1 $\iff$ Strict Isomorphism to $\widehat{\mathbb{G}}_a$ over $\mathbb{Z}_{(p)}$):** *For EVERY $P \in \mathbb{Z}_{(p)}[[Y]]^\times$:*
   $$\boxed{\;\forall m \ge 1,\;\; p \nmid \widetilde{L}_m(\mathcal{D}_P) \quad\Longleftrightarrow\quad g_P(u) \in \mathbb{Z}_{(p)}[[u]] \quad\Longleftrightarrow\quad F_P(u, v) \;\cong_{\mathbb{Z}_{(p)}}\; \widehat{\mathbb{G}}_a(u, v) = u + v.\;} \tag{1.11}$$
2. **(Tier 2 — Integral Non-Additive Formal Group Laws $F_P \in \mathbb{Z}_{(p)}[[u, v]]$ & Zero Downward Propagation):** *If $F_P(u, v) \in \mathbb{Z}_{(p)}[[u, v]]$ (strictly weaker than Tier 1; characterized by Honda's functional equation $p g_P(u) - \sum_{i \ge 1} c_i g_P(u^{p^i}) \in p\mathbb{Z}_{(p)}[[u]]$, `[CITED]` Honda 1970), then $\Phi_P(t, Y) = F_P(\varphi_P(t), Y)$ has **ZERO downward pole propagation**:*
   $$\forall\, M \ge 1,\qquad \bigl(\forall m \le M,\; c_m(Y) \in \mathbb{Z}_{(p)}[[Y]]\bigr) \;\Longleftrightarrow\; \bigl(\forall m \le M,\; [t^m]\varphi_P(t) \in \mathbb{Z}_{(p)}\bigr) \;\Longleftrightarrow\; \bigl(\forall k < M,\; v_p(a_k) \ge v_p(k+1)\bigr). \tag{1.12}$$
   *In particular, $m_{\min}(P, p) = k_*(P, p) + 1 = p^h$ where $h \ge 1$ is the height of $F_P$ over $\mathbb{F}_p$. Explicit closed-form Tier-2 laws include:*
   - $P(Y) = 1 + Y$: $F_P(u, v) = u + v + uv = \widehat{\mathbb{G}}_m$ (Tier 2, height $1$ at every prime $p$; $v_p(\widetilde{L}_m) = v_p(m!)$);
   - $P(Y) = 1 + q Y^2$: $F_P(u, v) = \frac{u + v}{1 - q u v} \in \mathbb{Z}[[u, v]]$ (Tier 1 iff $p \mid 2q$; Tier 2, height $1$ at all odd $p \nmid q$);
   - $P(Y) = 1 + Y + Y^2$: $F_P(u, v) = \frac{u + v + u v}{1 - u v} \in \mathbb{Z}[[u, v]]$ (Tier 1 at $p = 3$; Tier 2, height $1$ at all $p \neq 3$).
3. **(Exact Honda Classification of Binomial Foliations $P(Y) = 1 + \epsilon Y^d$, $\epsilon = \pm 1$, $d \ge 1$):**
   - **$p \mid d$:** **Tier 1** ($F_P \cong_{\mathbb{Z}_{(p)}} \widehat{\mathbb{G}}_a$, $p$-free $\forall m \ge 1$);
   - **$p \equiv 1 \pmod d$:** **Tier 2, height $1$** ($F_P \in \mathbb{Z}_{(p)}[[u, v]]$, via the exact Honda identity $p g_P(u) - (-\epsilon)^{(p-1)/d} g_P(u^p) \in p\mathbb{Z}_{(p)}[[u]]$, e.g. $1 + Y^3$ at $p = 7$, $1 + Y^4$ at $p = 5$, $1 + Y^6$ at $p = 7$);
   - **$p \not\equiv 0, 1 \pmod d$:** **Tier 3** ($F_P \notin \mathbb{Z}_{(p)}[[u, v]]$, downward propagation whenever $k_* + 1 > p$).
4. **(Tier 3 — Non-Integral $F_P \notin \mathbb{Z}_{(p)}[[u, v]]$ & The Late-Failing $1 + 3 Y^8$ Surprise):** *Whenever downward propagation occurs ($m_{\min} < k_* + 1$), $F_P$ is necessarily Tier 3. Even WITHOUT downward propagation, $F_P$ can be Tier 3: on **$P(Y) = 1 + 3 Y^8$ at $p = 3$**, $g_P(u) \equiv u - \frac{1}{3} u^9 \pmod{\mathbb{Z}_{(3)}[[u]]}$ has ONLY a single non-integral term ($3^n > 8n + 1$ for all $n \ge 3$), violating Honda's criterion; $F_P(u, u)$ remains $3$-integral through degree $73$ and breaks at **exact degree $81 = 3^4$** ($v_3([u^{81}] F_P(u, u)) = -1$, $v_3([t^{81}]\varphi_P(t)) = -10$, Check `1.3`)!*

*Proof.*
(1) A strict isomorphism $\psi : F_P \xrightarrow{\sim} \widehat{\mathbb{G}}_a$ over $\mathbb{Z}_{(p)}$ satisfies $\psi \in u + u^2\mathbb{Z}_{(p)}[[u]]$ and $\psi(F_P(u, v)) = \psi(u) + \psi(v)$. Differentiating w.r.t. $v$ at $v = 0$ forces $\psi'(u) = \psi'(0) \frac{\partial F_P}{\partial v}(u, 0)^{-1} = P(0) g_P'(u)$, so $\psi(u) = P(0) g_P(u)$ uniquely. Hence $F_P \cong_{\mathbb{Z}_{(p)}} \widehat{\mathbb{G}}_a \iff g_P \in \mathbb{Z}_{(p)}[[u]]$, which equals $p$-freeness by Pillar 4 Theorem 4.1.
(2) If $F_P(u, v) = \sum f_{a, b} u^a v^b \in \mathbb{Z}_{(p)}[[u, v]]$, then $\Phi_P(t, Y) = F_P(\varphi_P(t), Y) \pmod{t^{M+1}}$ only uses $\varphi_1, \dots, \varphi_M$ with $\mathbb{Z}_{(p)}$-coefficients, yielding (1.12).
(3) For $P(Y) = 1 + \epsilon Y^d$ with $p \equiv 1 \pmod d$ (write $p - 1 = d q$), every term $u^{p(d m + 1)} = u^{d(p m + q) + 1}$ in $p g_P(u) - (-\epsilon)^q g_P(u^p)$ has coefficient $p\frac{(-\epsilon)^{pm+q}}{p(dm+1)} - (-\epsilon)^q\frac{(-\epsilon)^m}{dm+1} = 0$ (since $p m \equiv m \pmod 2$ for odd $p$, and $d = 1, p = 2$ gives $\widehat{\mathbb{G}}_m$), leaving only $p \cdot \frac{(-\epsilon)^n}{dn+1} u^{dn+1}$ with $p \nmid (dn+1)$, which lies in $p\mathbb{Z}_{(p)}[[u]]$. By Honda's theorem (`[CITED]`), $F_P \in \mathbb{Z}_{(p)}[[u, v]]$. Conversely, if $p \not\equiv 0, 1 \pmod d$, the smallest $N = d n + 1$ divisible by $p$ is either $N = q p$ with $p \nmid q$, $q \ge 2$ (where $F_P$ has $[u^p v^{N-p}] F_P \equiv \frac{(-\epsilon)^n}{N}\binom{N}{p} \notin \mathbb{Z}_{(p)}$ since $v_p\binom{qp}{p} = 0$ by Lucas!), or $N = p^h$ with $h \ge 2$ (where $v_p([u^{p^h}] g_P) = -h \le -2$, so $[u^{p^{h-1}} v^{p^h - p^{h-1}}] F_P$ has $v_p = 1 - h \le -1$, violating $\mathbb{Z}_{(p)}$-integrality!).
(4) For $1 + 3 Y^8$ at $p = 3$: $g_P(u) = u - \frac{1}{3} u^9 + h(u)$ with $h \in u^2\mathbb{Z}_{(3)}[[u]]$. If $3 g_P(u) - \sum_{i \ge 1} c_i g_P(u^{3^i}) \in 3\mathbb{Z}_{(3)}[[u]]$, matching $u^9$ forces $c_2 \equiv -1 \pmod 3$, whereupon $c_2 g_P(u^9)$ introduces $+\frac{1}{3} u^{81}$ which cannot be cancelled by any integral $c_i u^{81}$ ($i \ge 1$) or by $3 g_P(u)$ (which is $3$-integral at $u^{81}$). Hence $F_P \notin \mathbb{Z}_{(3)}[[u, v]]$ (Check `1.3` confirms exact first failure at degree $81$). $\blacksquare$

---

## Part II — Pillar 2: Elliptic & Hyperelliptic 5D Master Space Foliations ($E_i, E_0, H_5$): Ordinary vs. Supersingular Dichotomy

On a hyperelliptic/elliptic curve $E : W^2 = Q(Y)$ ($Q(Y) \in \mathbb{Z}[Y]$, $Q(0) = 1$), consider the ambient 3D polynomial foliation on $\mathbb{Z}[\tfrac{1}{2}][X, Y, W]$:
$$\mathcal{D}_E \;:=\; \partial_X + D_E, \qquad D_E \;:=\; W\partial_Y + \frac{Q'(Y)}{2}\partial_W. \tag{2.1}$$
Because $D_E(W^2 - Q(Y)) = 2 W \cdot \frac{Q'(Y)}{2} - Q'(Y) W \equiv 0$, $c := W^2 - Q(Y) + 1$ is an exact first integral, and restricting to the fiber $c = 1$ ($W = \sqrt{Q(Y)} \in 1 + Y\mathbb{Z}_{(p)}[[Y]]$ for every odd prime $p$) reduces $D_E$ to the 1D formal vector field $D_{\sqrt{Q}} = \sqrt{Q(Y)}\partial_Y$ with formal logarithm $g_E(u) = \int_0^u \frac{dy}{\sqrt{Q(y)}}$ and elliptic/hyperelliptic inverse flow $\varphi_E(t) = g_E^{-1}(t)$.

### 2.1 Theorem 2.1 — Exact Ambient-to-Curve Equivalence for Binomial 5D Foliations

**Theorem 2.1 (Ambient-to-Curve Equivalence for $W^2 = 1 + \epsilon Y^d$; `[PROVED (unconditional)]`, Checks `2.1–2.2`).**
*For ANY $d \ge 2$, $\epsilon \in \{\pm 1\}$, and EVERY odd prime $p$, let $\mathcal{D}_{d, \epsilon} = \partial_X + W\partial_Y + \frac{\epsilon d}{2} Y^{d-1}\partial_W$ act on $\mathbb{Z}_{(p)}[X, Y, W]$. Then the ambient 3D operator-power denominators $\widetilde{L}_m(\mathcal{D}_{d, \epsilon})$ and the 1D curve-restricted flow $D_{\sqrt{1 + \epsilon Y^d}}$ have the **EXACT SAME** $p$-integrality at every order $M$ and the **EXACT SAME** first failure degree:*
$$\forall\, M \ge 1,\quad \Bigl(\forall m \le M,\; p \nmid \widetilde{L}_m(\mathcal{D}_{d, \epsilon})\Bigr) \;\Longleftrightarrow\; \Bigl(\forall m \le M,\; \tfrac{1}{m!} D_{\sqrt{1 + \epsilon Y^d}}^m(Y) \in \mathbb{Z}_{(p)}[[Y]]\Bigr). \tag{2.2}$$
*Consequently, for every odd prime $p$:*
- *If $p \mid d$, then $\mathcal{D}_{d, \epsilon}$ is **$p$-FREE for ALL $m \ge 1$**;*
- *If $p \nmid d$, then*
  $$\boxed{\;m_{\min}(\mathcal{D}_{d, \epsilon}, p) \;=\; p^{1 + s_*(d, p)}, \qquad s_*(d, p) \;=\; \min\left\{v_p\!\binom{2n}{n} : n \ge 1,\;\; v_p\!\binom{2n}{n} < v_p(d n + 1)\right\},\;}$$
  *with exact deficit $v_p\bigl(\widetilde{L}_{p^{1 + s_*}}(\mathcal{D}_{d, \epsilon})\bigr) = \mathbf{1}$.*

*Proof.*
Let $c := W^2 - \epsilon Y^d \in \mathbb{Z}[Y, W]$. Substituting $W^2 = c + \epsilon Y^d$ defines a **unimodular $\mathbb{Z}$-algebra isomorphism** $\mathbb{Z}[Y, W] \cong \mathbb{Z}[Y, c] \oplus W\mathbb{Z}[Y, c]$. Give $Y$ weight $2$, $W$ weight $d$, $c$ weight $2 d$, and $D_{d, \epsilon}$ weight $d - 2$; then $F_m(Y, W) := \frac{1}{m!} D_{d, \epsilon}^m(Y)$ is weighted-homogeneous of weight $2 + m(d - 2)$ and has exact $W$-parity $(-1)^m$ (under the ODE symmetry $(Y, W, t) \mapsto (Y, -W, -t)$). Thus:
- For $m$ even, $F_m(Y, W) = \sum_i \alpha_{m, i} Y^i c^{(2 + m(d-2) - 2i)/(2d)}$; setting $c = 1$ sends distinct monomials to distinct powers $Y^i$ with **ZERO collisions**, so $F_m(Y, W) \in \mathbb{Z}_{(p)}[Y, W] \iff F_m|_{c=1} \in \mathbb{Z}_{(p)}[Y]$.
- For $m$ odd, $F_m(Y, W) = W \sum_i \beta_{m, i} Y^i c^{(2 + m(d-2) - d - 2i)/(2d)}$; setting $c = 1$ gives $B_m(Y)\sqrt{1 + \epsilon Y^d}$. Because $\sqrt{1 + \epsilon Y^d} \in 1 + Y\mathbb{Z}_{(p)}[[Y]]$ is a **unit** in $\mathbb{Z}_{(p)}[[Y]]$ for odd $p$, $F_m(Y, W) \in \mathbb{Z}_{(p)}[Y, W] \iff B_m(Y) \in \mathbb{Z}_{(p)}[Y] \iff F_m|_{c=1} \in \mathbb{Z}_{(p)}[[Y]]$.
Finally, for the $W$-component, $\frac{1}{m!} D_{d, \epsilon}^m(W) = \frac{1}{m!} D_{d, \epsilon}^{m+1}(Y) = (m + 1) F_{m+1}(Y, W)$! At any $m \le M$ where $F_1, \dots, F_M \in \mathbb{Z}_{(p)}[Y, W]$: for $m < M$ this is already $p$-integral; at $m = M = p^{1+s_*} - 1$, $M + 1 = p^{1+s_*}$ cancels the unit pole $v_p(F_{p^{1+s_*}}) = -1$ (leaving $v_p \ge s_* \ge 0$), so $W$ NEVER fails before $Y$! Applying Theorem 1.1 to $P(Y) = \sqrt{1 + \epsilon Y^d} \in \mathbb{Z}_{(p)}[[Y]]^\times$ (where $a_{dn} = \epsilon^n \binom{-1/2}{n} = (-\epsilon)^n 4^{-n}\binom{2n}{n}$, so $v_p(a_{dn}) = v_p\binom{2n}{n}$ for odd $p$) completes the proof! $\blacksquare$

---

### 2.2 Theorem 2.2 — Supersingular Height-2 Delay ($E_i, E_0$) & Genus-2 Cartier-Kernel Cubic Delay ($H_5$)

**Theorem 2.2 (Exact Ordinary vs. Supersingular Dichotomy for $E_i, E_0$ & 5-Way Cartier-Kernel Split for $H_5$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `2.1–2.3`).**
*Let $p$ be ANY odd prime. Then unconditionally:*
1. **(CM Elliptic $E_i : W^2 = 1 - Y^4$, $j = 1728$, CM by $\mathbb{Z}[i]$; Tier 2 at every odd $p$):**
   $$\boxed{\;m_{\min}(\mathcal{D}_{E_i}, p) \;=\; \begin{cases} p & \text{if } p \equiv 1 \pmod 4 \quad \text{(ordinary, height } h = 1\text{)}, \\[4pt] p^2 & \text{if } p \equiv 3 \pmod 4 \quad \text{(supersingular, height } h = 2\text{)}. \end{cases}\;} \tag{2.3}$$
   *Moreover, $F_{E_i}(u, v) = \frac{u\sqrt{1 - v^4} + v\sqrt{1 - u^4}}{1 + u^2 v^2} \in \mathbb{Z}_{(p)}[[u, v]]$ (Fagnano–Euler addition law) is Tier 2 at every odd $p$, so there is ZERO downward propagation: $\varphi_{E_i}(t) = \mathrm{sl}(t)$ fails at the exact same $m = p$ (ordinary) or $m = p^2$ (supersingular).*
2. **(CM Elliptic $E_0 : W^2 = 1 - Y^3$, $j = 0$, CM by $\mathbb{Z}[\omega]$; Tier 1 at $p = 3$, Tier 2 at $p \ge 5$):**
   $$\boxed{\;m_{\min}(\mathcal{D}_{E_0}, p) \;=\; \begin{cases} \infty \;\;(3\text{-FREE }\forall m \ge 1) & \text{if } p = 3 \quad \text{(wild / additive, Tier 1)}, \\[4pt] p & \text{if } p \equiv 1 \pmod 3 \quad \text{(ordinary, height } h = 1\text{)}, \\[4pt] p^2 & \text{if } p \equiv 2 \pmod 3 \quad \text{(supersingular, height } h = 2\text{)}. \end{cases}\;} \tag{2.4}$$
3. **(Penrose Genus-2 Hyperelliptic $H_5 : W^2 = 1 + Y^5$ — Exact 5-Way Cartier-Kernel Split & Cubic $p^3$ Delay!):**
   *On $H_5$, the 2-dimensional space of holomorphic differentials $H^0(H_5, \Omega^1) = \langle \omega_1 = dY/W,\; \omega_2 = Y dY/W \rangle$ carries the $2 \times 2$ Hasse–Witt / Cartier–Manin matrix $M_p = \bigl([Y^{ip-j}](1+Y^5)^{(p-1)/2} \bmod p\bigr)_{1 \le i, j \le 2}$. Unconditionally for every odd prime $p$:*
   $$\boxed{\;m_{\min}(\mathcal{D}_{H_5}, p) \;=\; \begin{cases} \infty \;\;(5\text{-FREE }\forall m \ge 1) & \text{if } p = 5 \quad \text{(wild)}, \\[4pt] p & \text{if } p \equiv 1 \pmod 5 \quad \text{(ordinary, } M_p \text{ diag. inv.)}, \\[4pt] p & \text{if } p \equiv 3 \pmod 5 \quad \text{(supersingular } a=1,\; C(\omega_1) = M_{21}\omega_2 \neq 0\text{!)}, \\[4pt] p^2 & \text{if } p \equiv 4 \pmod 5 \quad \text{(superspecial, } a=2,\; M_p = 0\text{)}, \\[4pt] \mathbf{p^3} & \text{if } p \equiv 2 \pmod 5 \quad \text{(supersingular } a=1,\; C(\omega_1) = 0 \implies \textbf{CUBIC DELAY!}\text{)}. \end{cases}\;} \tag{2.5}$$
   *Unlike elliptic $E_i, E_0$, the 1D formal law $F_{H_5}(u, v) = g_{H_5}^{-1}(g_{H_5}(u) + g_{H_5}(v))$ is **Tier 3** at $p = 3$ (`[NULL]` for Tier 2: $[u^3 v^3] F_{H_5} = +\frac{5}{3} \notin \mathbb{Z}_{(3)}$), causing downward propagation from $\varphi_{H_5}$'s first pole at $t^6$ down to $m_{\min}(\mathcal{D}_{H_5}, 3) = 3$ (Checks `2.1–2.3`)!*

*Proof.*
By Theorem 2.1 and Kummer's carry theorem (`[CITED]`), $v_p\binom{2n}{n}$ equals the exact number of base-$p$ carries when adding $n + n$ in base $p$. Whenever $p^r \mid (d n + 1)$ ($p \nmid d$), the lowest $r$ base-$p$ digits $(d_0, d_1, \dots, d_{r-1})_p$ of $n$ equal the first $r$ digits of the periodic $p$-adic expansion of $-1/d \in \mathbb{Z}_p$.
- **($E_i$, $d = 4$):**
  * $p \equiv 1 \pmod 4$: $n = \frac{p-1}{4} < \frac{p}{2}$ has $4n + 1 = p$ ($v_p = 1$) and $0$ carries ($v_p\binom{2n}{n} = 0$), so $s_* = 0 \implies m_{\min} = p$.
  * $p \equiv 3 \pmod 4$: $-1/4$ has period-$2$ digits $\bigl(\frac{3p-1}{4},\, \frac{p-3}{4}\bigr)_p$. Every $n$ with $p \mid (4n + 1)$ has $d_0 = \frac{3p-1}{4} > \frac{p-1}{2}$, forcing a carry $c_1 = 1$, hence $v_p\binom{2n}{n} \ge 1$ (so $s_* \ge 1$). At the witness $n = \frac{p^2-1}{4} = \frac{3p-1}{4} + \frac{p-3}{4} p$: $4n + 1 = p^2$ ($v_p = 2$), while $2 d_0 = \frac{3p-1}{2} \ge p$ ($c_1 = 1$) and $2 d_1 + c_1 = \frac{p-1}{2} < p$ ($c_2 = 0$), giving exact $v_p\binom{2n}{n} = 1 < 2$. Thus $s_* = 1 \implies m_{\min} = p^2$!
- **($E_0$, $d = 3$):**
  * $p = 3$: $3 \mid d \implies 3$-free!
  * $p \equiv 1 \pmod 3$: $n = \frac{p-1}{3} \le \frac{p-1}{2}$ has $0$ carries $\implies s_* = 0 \implies m_{\min} = p$.
  * $p \equiv 2 \pmod 3$: $-1/3$ has period-$2$ digits $\bigl(\frac{2p-1}{3},\, \frac{p-2}{3}\bigr)_p$. Every $p \mid (3n+1)$ has $d_0 = \frac{2p-1}{3} > \frac{p-1}{2} \implies c_1 = 1 \implies s_* \ge 1$. At $n = \frac{p^2-1}{3}$: $3n + 1 = p^2$ ($v_p = 2$), and $2 d_1 + 1 = \frac{2p-1}{3} < p$ ($c_2 = 0$), giving $v_p\binom{2n}{n} = 1 < 2 \implies s_* = 1 \implies m_{\min} = p^2$!
- **($H_5$, $d = 5$):**
  * $p = 5$: $5 \mid d \implies 5$-free!
  * $p \equiv 1 \pmod 5$: $n = \frac{p-1}{5} < \frac{p}{2}$ has $0$ carries $\implies s_* = 0 \implies m_{\min} = p$.
  * $p \equiv 3 \pmod 5$: $n = \frac{2p-1}{5} \le \frac{p-1}{2}$ (note $2p - 1 \le \frac{5p - 5}{2} \iff p \ge 3$!) has $5n + 1 = 2p$ ($v_p = 1$) and $0$ carries $\implies s_* = 0 \implies m_{\min} = p$! (Geometrically, $M_{21} = \binom{(p-1)/2}{(2p-1)/5} \not\equiv 0 \pmod p$, so $C(\omega_1) = M_{21}\omega_2 \neq 0$!)
  * $p \equiv 4 \pmod 5$ (superspecial): $-1/5$ has period-$2$ digits $\bigl(\frac{4p-1}{5},\, \frac{p-4}{5}\bigr)_p$. Every $p \mid (5n+1)$ has $d_0 = \frac{4p-1}{5} > \frac{p-1}{2} \implies c_1 = 1 \implies s_* \ge 1$. At $n = \frac{p^2-1}{5}$: $5n+1 = p^2$ ($v_p = 2$) and $2 d_1 + 1 = \frac{2p-3}{5} < p$ ($c_2 = 0$), giving exact $v_p\binom{2n}{n} = 1 < 2 \implies s_* = 1 \implies m_{\min} = p^2$!
  * $p \equiv 2 \pmod 5$ ($p \ge 7$, $C(\omega_1) = 0$): $-1/5$ has period-$4$ digits
    $$\left(d_0,\, d_1,\, d_2,\, d_3\right)_p \;=\; \left(\frac{3p-1}{5},\;\; \frac{4p-3}{5},\;\; \frac{2p-4}{5},\;\; \frac{p-2}{5}\right)_p.$$
    Whenever $p \mid (5n+1)$, $d_0 = \frac{3p-1}{5} > \frac{p-1}{2}$ forces carry $c_1 = 1$ (so $v_p\binom{2n}{n} \ge 1$). Whenever $p^2 \mid (5n+1)$, we ALSO have $d_1 = \frac{4p-3}{5} > \frac{p-1}{2}$, so $2 d_1 + c_1 = \frac{8p-1}{5} \ge p$ forces a **SECOND carry $c_2 = 1$** (hence $v_p\binom{2n}{n} \ge 2$!). Thus $s_* \ge 2$! At the witness $n = \frac{2p^3 - 1}{5} = d_0 + d_1 p + d_2 p^2$: $5n + 1 = 2 p^3$ ($v_p = 3$), while $2 d_2 + c_2 = \frac{4p-3}{5} < p$ gives $c_3 = 0$, so $v_p\binom{2n}{n} = 2 < 3$. Therefore **$s_* = 2 \implies m_{\min}(\mathcal{D}_{H_5}, p) = p^3$**! $\blacksquare$

#### Table 2.1 — Certified Exact Ambient Valuations $v_p(L_m(\mathcal{D}_E))$ ($m = 1 \dots 16$) & Curve Failure Orders (`Checks 2.1–2.3`)

| Curve & Prime $p$ | Geometric Type | Ambient $v_p(L_m^{(Y,W)})$ for $m = 1 \dots 16$ | First Failure $m_{\min}$ | Exact Witness $n$ ($d n + 1$) |
|---|---|---|---:|---|
| **$E_i$: $p = 3$** | **Supersingular ($h = 2$)** | `0,0,0,0,0,0,0,0, 1,1,0,1,1,0,1,1` *(note: $\widetilde{L}_m \ge 1\;\forall m \ge 9$)* | **$9 = 3^2$** | $n = 2$ ($9 = 3^2$) |
| **$E_i$: $p = 5$** | Ordinary ($h = 1$) | `0,0,0,0, 1,1,1,1,1, 2,2,2,2,2, 3,3` ($= v_5(m!)$) | $5$ | $n = 1$ ($5$) |
| **$E_i$: $p = 7, 11$** | **Supersingular ($h = 2$)** | `0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0` | **$49 = 7^2$, $121 = 11^2$** | $n = 12$ ($49$), $n = 30$ ($121$) |
| **$E_i$: $p = 13$** | Ordinary ($h = 1$) | `0,...,0, 1,1,1,1` ($= v_{13}(m!)$) | $13$ | $n = 3$ ($13$) |
| **$E_0$: $p = 3$** | **Wild (Tier 1)** | `0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0` | **$\infty$ ($3$-FREE!)** | none |
| **$E_0$: $p = 5, 11$** | **Supersingular ($h = 2$)** | `0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0` | **$25 = 5^2$, $121 = 11^2$** | $n = 8$ ($25$), $n = 40$ ($121$) |
| **$E_0$: $p = 7, 13$** | Ordinary ($h = 1$) | $p=7$: `0,...,0, 1,...,1, 2,2,2` ($= v_7(m!)$) | $7,\; 13$ | $n = 2$ ($7$), $n = 4$ ($13$) |
| **$H_5$: $p = 5$** | **Wild** | `0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0` | **$\infty$ ($5$-FREE!)** | none |
| **$H_5$: $p = 3, 13$** | Supersing. $a=1$, $C(\omega_1)\neq 0$ | $p=3$: `0,0,1,1,1,2,2,2,4,4,4,5,5,5,6,6` *(Tier 3!)* | **$3,\; 13$** (`[NULL]` delay!) | $n = 1$ ($6$), $n = 5$ ($26$) |
| **$H_5$: $p = 11$** | Ordinary ($p$-rank $2$) | `0,...,0, 1,1,1,1,1,1` | $11$ | $n = 2$ ($11$) |
| **$H_5$: $p = 19, 29$** | **Superspecial ($M_p = 0$)** | $0$ for all $m < p^2$ | **$361 = 19^2$, $841 = 29^2$** | $n = 72$ ($361$), $n = 168$ ($841$) |
| **$H_5$: $p = 7, 17$** | **Supersing. $a=1$, $C(\omega_1) = 0$** | `0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0` | **$343 = 7^3$, $4913 = 17^3$** | $n = 137$ ($686$), $n = 1965$ ($9826$) |

*(Subtle note on $E_i$ at $p = 3$: the purely vertical basis $\{Y, W, Y^2, YW, W^2\}$ experiences accidental $3$-cancellation at $m = 11, 14$, giving $v_3(L_{11}^{(Y,W)}) = v_3(L_{14}^{(Y,W)}) = 0$, whereas the full ring denominator $\widetilde{L}_m(\mathcal{D}_{E_i})$ including $X$-shifts satisfies $\widetilde{L}_{m-1} \mid \widetilde{L}_m$, so $v_3(\widetilde{L}_m(\mathcal{D}_{E_i})) \ge 1$ for all $m \ge 9$.)*

---

## Part III — Pillar 3: Multi-Variable Formal-Flow Integrality & 2D 5D Master Space Flows

Let $V = \sum_{i=1}^d P_i(\mathbf{Y})\partial_{Y_i}$ ($P_i \in \mathbb{Z}[Y_1, \dots, Y_d]$), $\mathcal{D} := \partial_X + V$, and $\boldsymbol{\Phi}(t, \mathbf{Y}) := \exp(t V)(\mathbf{Y}) = \sum_{m=0}^\infty \mathbf{c}_m(\mathbf{Y}) t^m \in \mathbb{Q}[\mathbf{Y}][[t]]^d$.

### 3.1 Theorem 3.1 — Multi-Variable Formal-Flow Integrality, Prime-Power First-Failure Law, & Functoriality

**Theorem 3.1 (Multi-Variable Formal-Flow Equivalence, Universal Prime-Power Failure, & Skew/Complex Functoriality; `[PROVED (unconditional)]`, Checks `3.1–3.2`).**
*For ANY $d$-dimensional polynomial vector field $V = \sum_{i=1}^d P_i(\mathbf{Y})\partial_{Y_i}$ over $\mathbb{Z}$ and ANY prime $p$:*
1. **(Global Equivalence):** *$\frac{1}{m!}\mathcal{D}^m(\mathbb{Z}[X, \mathbf{Y}]) \subset \mathbb{Z}_{(p)}[X, \mathbf{Y}]$ for all $m \ge 1$ (i.e., $p \nmid \widetilde{L}_m(\mathcal{D})$ $\forall m$) **IF AND ONLY IF** every component $\Phi_i(t, \mathbf{Y}) = \exp(t V)(Y_i)$ lies in $\mathbb{Z}_{(p)}[\mathbf{Y}][[t]]$.*
2. **(Universal Multi-Variable Prime-Power First-Failure Law):** *Whenever $p$ is NOT free, $m_{\min}(\mathcal{D}, p) := \min\{m \ge 1 : p \mid \widetilde{L}_m(\mathcal{D})\}$ equals $\min\{m \ge 1 : \exists i,\; \frac{1}{m!} V^m(Y_i) \notin \mathbb{Z}_{(p)}[\mathbf{Y}]\}$, is **ALWAYS a pure prime power $p^r$ ($r \ge 1$)**, and ALWAYS satisfies*
   $$\boxed{\;m_{\min}(\mathcal{D}, p) \;=\; p^r \quad (r \ge 1) \qquad\text{AND}\qquad v_p\bigl(\widetilde{L}_{p^r}(\mathcal{D})\bigr) \;=\; \mathbf{1}!\;} \tag{3.1}$$
3. **(Exact Complexification Conservation):** *For ANY 1D $P(Z) \in \mathbb{Z}[Z]$ and any quadratic integer $\theta$ ($\theta^2 - T\theta + N = 0$, $T, N \in \mathbb{Z}$, e.g. Gaussian $\theta = i$ or Eisenstein $\theta = \omega$), decomposing $P(Y_1 + \theta Y_2) = P_1(Y_1, Y_2) + \theta P_2(Y_1, Y_2)$ gives $\Phi_1 + \theta \Phi_2 = \Phi_P(t, Y_1 + \theta Y_2)$, hence **$\widetilde{L}_m(\mathcal{D}_{P_1, P_2}) = \widetilde{L}_m(\mathcal{D}_P)$ identically for ALL $m \ge 1$**!*
4. **(Exact Triangular / Skew-Product Criteria):** *Let $P_1(Y_1) \in \mathbb{Z}[Y_1]$ be $p$-free with $p \nmid P_1(0)$, and let $A(Y_1) \in \mathbb{Z}[Y_1]$.*
   - *(Additive skew-product $P_1(Y_1)\partial_{Y_1} + A(Y_1)\partial_{Y_2}$):* *$p$-free **iff** $h(u) := \int_0^u \frac{A(y)}{P_1(y)} dy \in \mathbb{Z}_{(p)}[[u]]$.*
   - *(Linear multiplicative skew-product $P_1(Y_1)\partial_{Y_1} + A(Y_1) Y_2 \partial_{Y_2}$):* *$p$-free **iff** $\psi(u) := \exp\!\left(\int_0^u \frac{A(y)}{P_1(y)} dy\right) \in \mathbb{Z}_{(p)}[[u]]^\times$ (characterized by the Dieudonné–Dwork criterion $h(u) - \frac{1}{p} h(u^p) \in \mathbb{Z}_{(p)}[[u]]$, `[CITED]`).*

*Proof.*
(1) Identical to the 1D ring-homomorphism argument: $\exp(t\mathcal{D})(F) = F(X + t, \boldsymbol{\Phi}(t, \mathbf{Y}))$.
(2) Let $M := m_{\min}(\mathcal{D}, p)$. By strong induction, $\mathbf{c}_0, \dots, \mathbf{c}_{M-1} \in \mathbb{Z}_{(p)}[\mathbf{Y}]^d$ while $\mathbf{c}_M \notin \mathbb{Z}_{(p)}[\mathbf{Y}]^d$. Comparing $[t^a s^{M-a}]$ ($1 \le a \le M - 1$) in the 1-parameter group law $\boldsymbol{\Phi}(t + s, \mathbf{Y}) = \boldsymbol{\Phi}(t, \boldsymbol{\Phi}(s, \mathbf{Y}))$ gives
$$\binom{M}{a}\,\mathbf{c}_M(\mathbf{Y}) \;=\; [s^{M-a}]\,\mathbf{c}_a\bigl(\boldsymbol{\Phi}(s, \mathbf{Y})\bigr) \;\in\; \mathbb{Z}_{(p)}[\mathbf{Y}]^d \qquad (\forall\, 1 \le a \le M - 1). \tag{3.2}$$
Since $\gcd_{1 \le a \le M-1}\binom{M}{a}$ equals $p$ if $M = p^r$ and $1$ otherwise, $\mathbf{c}_M \notin \mathbb{Z}_{(p)}[\mathbf{Y}]^d$ forces $M = p^r$ ($r \ge 1$) and $p\,\mathbf{c}_{p^r} \in \mathbb{Z}_{(p)}[\mathbf{Y}]^d$, yielding $v_p(\widetilde{L}_{p^r}(\mathcal{D})) = 1$!
(3) $\{1, \theta\}$ is a $\mathbb{Z}$-basis of $\mathbb{Z}[\theta]$, so $\Phi_1, \Phi_2 \in \mathbb{Z}_{(p)}[Y_1, Y_2][[t]] \iff \Phi_P(t, Y_1 + \theta Y_2) \in \mathbb{Z}_{(p)}[\theta][Y_1, Y_2][[t]] \iff \Phi_P(t, Z) \in \mathbb{Z}_{(p)}[Z][[t]]$.
(4) Along the flow, $\Phi_2 = Y_2 + h(\Phi_1) - h(Y_1)$ (additive) and $\Phi_2 = Y_2 \frac{\psi(\Phi_1)}{\psi(Y_1)}$ (linear multiplicative). Since $\Phi_1(t, 0) = \varphi_{P_1}(t)$ is a unit-linear-term automorphism of $\mathbb{Z}_{(p)}[[t]]$ (as $P_1$ is $p$-free), evaluating at $Y_1 = 0$ gives necessity, and $\Phi_1(t, Y_1) \in \mathbb{Z}_{(p)}[Y_1][[t]]$ gives sufficiency! $\blacksquare$

---

### 3.2 Theorem 3.2 — Exact Classification of Five 2D Master Space Flows & Half-Factorial $2$-Adic Law for the Coupled $s = -2$ / Lambert Flow

**Theorem 3.2 (Exact $L_m$ for Five 2D Flows & Coupled Half-Factorial $2$-Adic Law; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `3.1–3.2`).**
*For the **coupled $s = -2$ / Lambert 5D flow** $V_{\mathrm{coup}} = (1 + Y_1^2)\partial_{Y_1} + Y_2(1 + Y_1)\partial_{Y_2}$, the exact formal flow is*
$$\Phi_1(t, Y_1) \;=\; \frac{Y_1 + \tan t}{1 - Y_1 \tan t}, \qquad \Phi_2(t, Y_1, Y_2) \;=\; Y_2\, \frac{e^{(1 + i) t}}{1 + (1 + i Y_1)\,\dfrac{e^{2 i t} - 1}{2}}. \tag{3.3}$$
*Because $\frac{e^{2 i t} - 1}{2} = \sum_{k \ge 1} \frac{2^{k-1} i^k}{k!} t^k \in t\,\mathbb{Z}_{(2)}[i][[t]]$ (since $v_2(2^{k-1}/k!) = s_2(k) - 1 \ge 0$ for all $k \ge 1$) while $v_2\!\left(\frac{(1+i)^k}{k!}\right) = \frac{k}{2} - v_2(k!) \ge -v_2(\lfloor k/2 \rfloor !)$, we obtain unconditionally for EVERY $m \ge 1$:*
$$\boxed{\;v_2\bigl(\widetilde{L}_m(\mathcal{D}_{\mathrm{coup}})\bigr) \;\le\; v_2\!\left(\left\lfloor \frac{m}{2} \right\rfloor !\right) \;=\; v_2(m!) - \left\lfloor \frac{m}{2} \right\rfloor \qquad \bigl(m_{\min}(\mathcal{D}_{\mathrm{coup}}, 2) = \mathbf{4 = 2^2},\;\; R_2(\Phi_{\mathrm{coup}}) = 2^{-1/2} > \tfrac{1}{2}\bigr)!\;} \tag{3.4}$$

#### Table 3.1 — Certified Exact $L_m$ ($m = 1 \dots 10$, Basis $\{Y_1, Y_2, Y_1^2, Y_1 Y_2, Y_2^2\}$) Across Five 2D Master Space Flows (`Checks 3.1–3.2`)

| 2D Polynomial Vector Field $(P_1, P_2)$ | Exact $L_{10}$ | Exact Formula ($m = 1 \dots 10$) | Prime-Free Set | Mechanism / Provenance |
|---|---:|---|---|---|
| **Gaussian $1 + Z^2$** $(1 + Y_1^2 - Y_2^2,\; 2 Y_1 Y_2)$ | `14,175` | $(m!)_{\mathrm{odd}} = m! / 2^{v_2(m!)}$ | **$\{2\}$** | Complexification of $1+Z^2$ (Thm. 3.1(3)) |
| **Eisenstein $1 + Z + Z^2$** $(1+Y_1+Y_1^2-Y_2^2,\; Y_2+2Y_1Y_2-Y_2^2)$ | `44,800` | $m! / 3^{v_3(m!)}$ | **$\{3\}$** | $\mathbb{Z}[\omega]$-complexification of $1+Z+Z^2$ (Thm. 3.1(3)) |
| **Lotka–Volterra** $(Y_1(1 - Y_2),\; Y_2(Y_1 - 1))$ | `3,628,800` | $m!$ *(zero cancellation!)* | **$\emptyset$** (`[NULL]`) | Linearization at $(0, 0)$ gives $(e^t, e^{-t})$! |
| **Coupled $s=-2$ / Lambert** $(1 + Y_1^2,\; Y_2(1 + Y_1))$ | `113,400` | **$m! / 2^{\lfloor m/2 \rfloor}$** | $\emptyset$ *(half-fact. $2$-saving, $m_{\min}(2) = 4$!)* | Exact (3.3): $e^{(1+i)t}$ + Dieudonné–Dwork cancel at $u^2$! |
| **Linear Skew-Product** $(1 + Y_1^2,\; 2 Y_1 Y_2)$ | `14,175` | $(m!)_{\mathrm{odd}} = m! / 2^{v_2(m!)}$ | **$\{2\}$** | Thm. 3.1(4): $\psi(u) = 1 + u^2 \in \mathbb{Z}[u]^\times$! |

---

## Part IV — Pillar 4: Universal Newton-Slope $p$-Adic Radius Boost & High-Precision Certifications

### 4.1 Theorem 4.1 — Universal Newton-Slope $p$-Adic Radius Theorem

**Theorem 4.1 (Universal Newton-Slope Lower Bound & Exact Supersingular Elliptic Radius Boost; `[PROVED (unconditional)]` + `[CITED]`, Checks `4.1–4.4`).**
*Let $g(u) = u + \sum_{k=2}^\infty g_k u^k \in u + u^2\mathbb{Q}_p[[u]]$ have compositional inverse $\varphi(t) = g^{-1}(t) = t + \sum_{m=2}^\infty \varphi_m t^m$, and define its steepest Newton-polygon slope*
$$\lambda_p(g) \;:=\; \sup_{k \ge 2} \frac{\max\bigl(0,\, -v_p(g_k)\bigr)}{k - 1} \;\in\; [0, \infty]. \tag{4.1}$$
1. **(Universal Coefficient Bound & Symmetry):** *If $\lambda_p(g) < \infty$, then for EVERY $m \ge 1$:*
   $$\boxed{\;v_p(\varphi_m) \;\ge\; -(m - 1)\,\lambda_p(g), \qquad \sup_{m \ge 2}\frac{\max(0, -v_p(\varphi_m))}{m - 1} \;=\; \lambda_p(g), \qquad R_p(\varphi) \;\ge\; p^{-\lambda_p(g)}.\;} \tag{4.2}$$
   *In particular, for **EVERY $p$-free foliation** ($\lambda_p(g_P) = 0$), **$R_p(\varphi_P) \ge 1 > p^{-\frac{1}{p - 1}} = R_p(\exp_p)$**!*
2. **(Exact Supersingular Elliptic Radius Boost for $E_i$ and $E_0$):** *Unconditionally:*
   $$\boxed{\;R_p(\mathrm{sl}_p) \;=\; \begin{cases} p^{-\frac{1}{p - 1}} & p \equiv 1 \pmod 4\;\text{(ord.)}, \\[4pt] \mathbf{p^{-\frac{1}{p^2 - 1}}} & p \equiv 3 \pmod 4\;\text{(supersing.)}, \end{cases} \qquad R_p(\varphi_{E_0}) \;=\; \begin{cases} \mathbf{1} & p = 3\;\text{(wild)}, \\[4pt] p^{-\frac{1}{p - 1}} & p \equiv 1 \pmod 3\;\text{(ord.)}, \\[4pt] \mathbf{p^{-\frac{1}{p^2 - 1}}} & p \equiv 2 \pmod 3\;\text{(supersing.)}. \end{cases}\;} \tag{4.3}$$
3. **(Exact 5-Way Hyperelliptic Radius Atlas for Penrose $H_5 : W^2 = 1 + Y^5$):** *For EVERY odd prime $p$:*
   $$\boxed{\;R_p(\varphi_{H_5}) \;=\; \begin{cases} 1 & p = 5, \\ p^{-\frac{1}{p - 1}} & p \equiv 1 \pmod 5, \\ p^{-\frac{1}{2 p - 1}} & p \equiv 3 \pmod 5, \\ p^{-\frac{1}{p^2 - 1}} & p \equiv 4 \pmod 5\;\text{(superspecial)}, \\ \mathbf{p^{-\frac{1}{2 p^3 - 1}}} & p \equiv 2 \pmod 5\;\text{(\textbf{cubic radius boost!})}. \end{cases}\;} \tag{4.4}$$

*Proof.*
(1) Set $\lambda := \lambda_p(g) < \infty$. In $\mathbb{C}_p$, the rescaled series $\tilde{g}(\tilde{u}) := p^{-\lambda} g(p^\lambda \tilde{u}) = \sum_{k \ge 1} (g_k p^{(k-1)\lambda})\tilde{u}^k$ lies in $\tilde{u} + \tilde{u}^2\mathcal{O}_{\mathbb{C}_p}[[\tilde{u}]]$ since $v_p(g_k) + (k-1)\lambda \ge 0$ for all $k \ge 2$. Because $\tilde{g}'(0) = 1 \in \mathcal{O}_{\mathbb{C}_p}^\times$, its compositional inverse $\tilde{\varphi}(\tilde{t}) = p^{-\lambda}\varphi(p^\lambda \tilde{t})$ also lies in $\mathcal{O}_{\mathbb{C}_p}[[\tilde{t}]]$, yielding $v_p(\varphi_m) + (m-1)\lambda \ge 0$ for all $m \ge 1$. Symmetry (swapping $g \leftrightarrow \varphi$) gives equality of the suprema in (4.2) and $R_p(\varphi) \ge p^{-\lambda_p(g)}$.
(2) For $E_i$ at supersingular $p \equiv 3 \pmod 4$: by the periodic base-$p$ expansion of $-1/4$ in Theorem 2.2, every $N = 4n + 1$ with $r := v_p(N)$ forces at least $\lceil r/2 \rceil$ carries in $n + n$, so $v_p(g_N) \ge \lceil r/2 \rceil - r = -\lfloor r/2 \rfloor$. Hence $\lambda_p(g_{E_i}) = \sup_{r \ge 1} \frac{r}{p^{2r} - 1} = \frac{1}{p^2 - 1}$ (uniquely achieved at $N = p^2$, $v_p(g_{p^2}) = -1$), giving $R_p(\mathrm{sl}_p) \ge p^{-1/(p^2 - 1)}$. Conversely, the Newton polygon of $g_{E_i}$ has first segment from $(1, 0)$ to $(p^2, -1)$ of slope $-\frac{1}{p^2 - 1}$ and all subsequent vertices strictly above this line; by the $p$-adic Weierstrass Preparation Theorem (`[CITED]`), $g_{E_i}(u)$ possesses $p^2 - 1$ nonzero zeros $u_0 \in \mathbb{C}_p$ of exact valuation $v_p(u_0) = \frac{1}{p^2 - 1}$ (the $p$-torsion points of $F_{E_i}$). On the closed disk $|u|_p \le p^{-1/(p^2 - 1)}$, $g_{E_i}(u)$ converges and maps $|u|_p \le p^{-1/(p^2-1)}$ into $|t|_p \le p^{-1/(p^2 - 1)}$. If $R_p(\mathrm{sl}_p) > p^{-1/(p^2 - 1)}$, then $\mathrm{sl}_p(g_{E_i}(u)) = u$ would hold analytically on $|u|_p \le p^{-1/(p^2 - 1)}$, giving the contradiction $0 = \mathrm{sl}_p(0) = \mathrm{sl}_p(g_{E_i}(u_0)) = u_0 \neq 0$! Hence $R_p(\mathrm{sl}_p) = p^{-1/(p^2 - 1)}$ identically. The identical argument proves (4.3) for $E_0$ and (4.4) for $H_5$ (using the carry-deficit counts from Theorem 2.2: at $p \equiv 2 \pmod 5$, $r = 1, 2$ give deficit $0$, $r = 3$ gives deficit $1$ at $N = 2 p^3$, and $r = 4$ gives deficit $2$ at $N = p^4$ with $\frac{2}{p^4 - 1} < \frac{1}{2 p^3 - 1}$ for all $p \ge 7$!). $\blacksquare$

---

### 4.2 Theorem 4.2 — Exact $3$-Adic Eisenstein Boost, $\mathbb{Z}[\omega]$ Irrationality Measures, $2$-Adic Quadratic Boost, & Supersingular Elliptic Certifications

**Theorem 4.2 (High-Precision $p$-Adic Boost Certifications & Ramified $\mathbb{Z}[\omega]$ Effective Measure; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `4.1–4.3`).**
1. **(Eisenstein $1 + Y + Y^2$ at $p = 3$ — Exact $R_3(\varphi_3) = 1$, Ramified Boundary Rescue $\bmod\, 3^{100}$, & Unconditional $\mathbb{Z}[\omega]$ Effective Measure):**
   - *Exact $R_3(\varphi_3) = 1$:* Reducing $g_3(u) = \sum_{n \ge 0} (\frac{u^{3n+1}}{3n+1} - \frac{u^{3n+2}}{3n+2}) \equiv \frac{u(1+u)}{1 - u^3} \pmod 3$ shows $\varphi_3(t) \pmod 3$ satisfies the exact cubic $t(1 - \varphi_3(t)^3) \equiv \varphi_3(t) + \varphi_3(t)^2 \pmod 3$ in $\mathbb{F}_3[[t]]$. No polynomial $f \in \mathbb{F}_3[t]$ of degree $d \ge 1$ can satisfy this (since $\deg\text{LHS} = 3d + 1 > 2d = \deg\text{RHS}$), so infinitely many coefficients of $\varphi_3$ are units in $\mathbb{Z}_{(3)}$, proving **$R_3(\varphi_3) = 1 > 3^{-1/2} = R_3(\exp_3)$**!
   - *Ramified Boundary Rescue in $\mathbb{Q}_3(\sqrt{-3})$ ($\bmod\, \pi^{200} = 3^{100}$):* Setting $\pi := \sqrt{-3}$ ($v_3(\pi) = \frac{1}{2}$), the equation $y\,\varphi_3(y) = -3$ has a unique root $y_{\mathrm{ram}} \equiv 300 + 154\sqrt{-3} \pmod{3^6}$ ($v_3(y_{\mathrm{ram}}) = \frac{1}{2}$, sitting **ON the divergence boundary** $|y|_3 = 3^{-1/2} = R_3(\exp_3)$ where $\exp_3(y_{\mathrm{ram}})$ diverges!), yet BOTH $\varphi_3(y_{\mathrm{ram}})$ AND the **Eisenstein Cayley $\sqrt{-3}$-rescue uniformizer**
     $$\exp_3(\sqrt{-3}\, y) \;=\; \frac{1 - \omega^2 \varphi_3(y)}{1 - \omega \varphi_3(y)} \qquad \Bigl(v_3(\sqrt{-3}\, y_{\mathrm{ram}}) = 1 > \tfrac{1}{2}\Bigr) \tag{4.5}$$
     converge and agree identically $\bmod\, 3^{100}$ (Check `4.1`)!
   - *Unramified $\mathbb{Q}_3$ Root & Unconditional $\mathbb{Z}[\omega]$ Effective Measure (ZERO Norm-Squaring Penalty!):* For $y\,\varphi_3(y) = 9$, the unique root $y_3 \equiv 345 \pmod{3^6}$ ($v_3(y_3) = 1$, certified $\bmod\, 3^{100}$) has $v_3(\sqrt{-3}\, y_3) = \frac{3}{2}$. Because $3 = -\omega^2(\sqrt{-3})^2$ is **ramified** in $\mathbb{Z}[\omega]$, every $M \in \mathbb{Z}[\omega] \setminus \{0\}$ satisfies $1 \le |N(M)|_\infty |N(M)|_3 = |M|_\infty^2 |M|_3^2 \implies \mathbf{1 \le |M|_\infty |M|_3}$ (**ZERO norm-squaring penalty**, unlike split $5 = (2+i)(2-i)$ in $\mathbb{Z}[i]$!). Since $3^{3/2} = 5.196 < 2 e = 5.437$, power-lift $L = 3$ ($t' = 3\sqrt{-3}\, r/s$, $v_3(t') = \frac{5}{2}$, $\kappa_3 = \frac{5}{2}\ln 3 - \ln(2e) = 1.05338 > 0$, certified Hermite valuations $v_3(C_{k,m} R^{(0)}(t')) = \frac{39}{2},\, 32$ at $(k, m) = (2, 2), (3, 2)$) proves unconditionally:
     $$\boxed{\;\left|y_3 - \frac{r}{s}\right|_3 \;>\; \exp\!\Bigl(-(29.70 + \varepsilon)\, (\ln H)^2\Bigr) \qquad \bigl(\text{and direct } L = 1 \text{ at } y\,\varphi_3(y) = 81:\;\; C_3^{\mathrm{sharp}} = \mathbf{9.90}\bigr)!\;} \tag{4.6}$$
2. **($2$-Adic Quadratic Boost on $1 + q Y^2$ for $q = 3, 5$ $\bmod\, 2^{160}$):** *For every odd $q \in \mathbb{Z}$ and every $y \in 2\mathbb{Z}_2^\times$, $y\,\varphi_q(y) \equiv 20 \pmod{32}$. Unique exact roots of $y\,\varphi_3(y) = 20$ ($y \equiv 2274 \pmod{2^{12}}$) and $y\,\varphi_5(y) = 20$ ($y \equiv 314 \pmod{2^{12}}$) sit right at $|y|_2 = \frac{1}{2} = R_2(\exp_2)$ and are certified $\bmod\, 2^{160}$ via $g_q(20/y) = y$, direct Newton inversion, and Taylor-ODE checks (Check `4.2`).*
3. **(Supersingular Elliptic Boosted-Annulus Certifications for $E_i : W^2 = 1 - Y^4$ $\bmod\, 3^{80}$ & $\bmod\, 7^{60}$):** *Writing $\mathrm{sl}_p(t) = t\cdot H(t^4)$:*
   - *At $p = 3$ ($R_3(\mathrm{sl}_3) = 3^{-1/8} = 0.8717 > 0.5774 = R_3(\exp_3)$):* **strictly inside the boosted annulus** at $t = 3^{1/4}$ ($|t|_3 = 3^{-1/4} = 0.7598$, $w = t^4 = 3 \in \mathbb{Q}_3$), $H(3) \equiv 1 \pmod{81}$ is certified $\bmod\, 3^{80}$ against the exact ODE $\mathrm{sl}_3'(t)^2 + 3 H(3)^4 \equiv 1$, exact inverse $g_{E_i}(\mathrm{sl}_3(t))/t \equiv 1$, and exact Fagnano duplication $\mathrm{sl}_3(2t)/(2t) \equiv \frac{H(t^4)\mathrm{sl}_3'(t)}{1 + t^4 H(t^4)^4}$ (plus unramified $t = 3$ $\bmod\, 3^{80}$, Check `4.3`)!
   - *At $p = 7$ ($R_7(\mathrm{sl}_7) = 7^{-1/48} = 0.9603 > 0.7230 = R_7(\exp_7)$):* **strictly inside the boosted annulus** at $t = 7^{1/8}$ ($|t|_7 = 7^{-1/8} = 0.7841$, $w = t^4 = \sqrt{7} \in \mathbb{Z}_7[\sqrt{7}]$), $H(\sqrt{7}) \equiv 8 + 37\sqrt{7} \pmod{49}$ is certified $\bmod\, 7^{60}$ against the exact ODE, exact inverse, and exact Fagnano duplication (plus unramified $t = 7$ $\bmod\, 7^{60}$, Check `4.3`)! $\blacksquare$

> **Honest `[OPEN]` Frontier Note:** While Theorem 4.2 upgrades the $3$-free Eisenstein foliation directly to an unconditional effective $3$-adic irrationality measure (4.6) via its exponential Cayley uniformizer (4.5), obtaining comparable effective $p$-adic irrationality measures for algebraic-elliptic equations like $y\,\mathrm{sl}_p(y) = z_0$ in the supersingular boosted annulus requires replacing Hermite's exponential Padé system by elliptic-function auxiliary polynomials (Chudnovsky / Masser–Wüstholz / Bertrand elliptic Padé machinery), and remains strictly **`[OPEN]`** in our self-contained uniformizer framework.

---

## Part V — Unified Master Atlas & Complete Verification Ledger (`12 / 12 PASSED, 0 FAILED in 0.58s`)

### 5.1 Master Atlas Across All Four Pillars

| Target / Family | Exact Law / Formula | Headline Phenomenon | Epistemic Tag |
|---|---|---|---|
| **1D $D_P = P(Y)\partial_Y$ ($p \nmid P(0)$)** | $m_{\min}(P, p) = p^{1+s_*}$, $v_p(\widetilde{L}_{p^{1+s_*}}) = 1$; $D_P^p(Y) \equiv P\sum_j([Y^{pj+p-1}] P^{p-1})Y^{pj} \pmod p$ | Exact downward-propagation law ($1+Y^5$ at $p=7$: $21 \to 7$; $1+3Y^{26}$ at $p=3$: $27 \to 9$) | `[PROVED (unconditional)]` |
| **Formal Group $F_P(u, v)$** | Tier 1 ($\cong \widehat{\mathbb{G}}_a \iff p$-free) / Tier 2 ($F_P \in \mathbb{Z}_{(p)}[[u,v]]$) / Tier 3 ($F_P \notin \mathbb{Z}_{(p)}[[u,v]]$) | $1\pm Y^d \in \text{Tier 2} \iff p \equiv 1 \pmod d$; $1+3Y^8$ late Tier-3 failure at exact deg $81$ | `[PROVED (unconditional)]` + `[CITED]` |
| **CM Elliptic $E_i$ ($1-Y^4$) & $E_0$ ($1-Y^3$)** | Ordinary: $m_{\min}=p,\; R_p = p^{-1/(p-1)}$; **Supersingular: $m_{\min} = p^2,\; R_p = p^{-1/(p^2-1)}$** ($E_0$ $3$-free!) | Ambient 3D $\equiv$ curve 1D; height-2 formal-group delay & radius boost ($t=3^{1/4}\bmod 3^{80}$, $t=7^{1/8}\bmod 7^{60}$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **Penrose Genus-2 $H_5$ ($1+Y^5$)** | $p=5$: $\infty$; $p\equiv 1,3$: $p$; $p\equiv 4$: $p^2$; **$p\equiv 2$: $p^3$ ($R_p = p^{-1/(2p^3-1)}$!)** | Exact 5-way Cartier-kernel split ($C(\omega_1)\neq 0$ at $p\equiv 3$, $C(\omega_1)=0$ cubic delay at $p\equiv 2$!) | `[PROVED (unconditional)]` + `[NULL]` |
| **Multi-Var $V = \sum P_i \partial_{Y_i}$ & 2D Flows** | $m_{\min}(\mathcal{D}, p) = p^r$, $v_p(\widetilde{L}_{p^r}) = 1$; Coupled $(1+Y_1^2, Y_2(1+Y_1))$: $v_2(\widetilde{L}_m) \le v_2(\lfloor m/2 \rfloor!)$ | Gauss $2$-free, Eisenstein $3$-free, LV $m!$ (`[NULL]`), Coupled half-factorial $2$-adic saving ($m_{\min}=4$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **$p$-Free Boost ($1+Y+Y^2$, $1+qY^2$)** | $R_3(\varphi_3) = 1 > 3^{-1/2}$; $R_2(\varphi_q) = 1 > \frac{1}{2}$; ramified $\mathbb{Z}[\omega]$ $C_3^{\mathrm{sharp}} = 29.70$ ($z=9$) / $9.90$ ($z=81$) | Boundary roots certified $\bmod\, 3^{100}$ ($v_3 = \frac{1}{2}$) & $\bmod\, 2^{160}$ ($v_2 = 1$); zero $\mathbb{Z}[\omega]$ norm-squaring loss | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |

### 5.2 Complete Verification Ledger (`12 / 12 PASSED, 0 FAILED in 0.58s`)

| Check | Pillar | Certified Mathematical Assertion | Exact Observed Outcome | Status |
|---|---|---|---|---|
| `1.1` | 1 | Cartier $p$-curvature identity (40 pairs) & exact $m_{\min} = p^{1+s_*}, v_p = 1$ (22 polynomials) | 40/40 Cartier PASS; 22/22 exact $m_{\min}$ & $v_p = -1$ PASS (`1+Y^5` $21\to 7$, `1+3Y^26` $27\to 9$, `1+9Y^26` $27$) | **PASS** |
| `1.2` | 1 | Exact compositional-inverse shift congruence $c_M(Y) \equiv -P^{M+1} b_M(Y) \pmod{\mathbb{Z}_{(p)}[[Y]]}$ | 4/4 flagship cases (`1+Y^5`, `1+3Y^8`, `1+Y+Y^2+Y^3`, `1+Y^2+2Y^3`) exact PASS | **PASS** |
| `1.3` | 1 | 3-Tier FGL hierarchy: closed $F_P$, Honda Tier-2 ($p \equiv 1 \pmod d$), Tier-3, & `1+3Y^8` deg 81 | Closed $F_{1+qY^2}, F_{1+Y+Y^2}$ exact; 4/4 Tier 2, 8/8 Tier 3; `1+3Y^8` $F(u,u)$ integral $\le 73$, fails deg $81$ ($v_3=-1$) | **PASS** |
| `2.1` | 2 | Ambient 3D $\mathcal{D}_E$ ($E_i, E_0, H_5$) exact $L_m$ through $m = 16$, $p \in \{3, 5, 7, 11, 13\}$ | $E_i$: $\{3:9, 5:5, 7:\text{free}, 11:\text{free}, 13:13\}$; $E_0$: $\{3:\text{free}, 5:\text{free}, 7:7, 11:\text{free}, 13:13\}$; $H_5$: $\{3:3, 5:\text{free}, 7:\text{free}, 11:11, 13:13\}$ | **PASS** |
| `2.2` | 2 | Higher-order curve flows $\varphi_E$ ($m \le 60$) & Kummer carry classification ($3 \le p \le 47$) | Exact $E_i(p=7) \to 49$, $E_0(p=5) \to 25$; exact 5-way $H_5$ split across all 14 odd primes $\le 47$ | **PASS** |
| `2.3` | 2 | Elliptic Tier-2 ($E_i, E_0$) vs. Hyperelliptic Tier-3 ($H_5$) & $2 \times 2$ Hasse–Witt matrix $M_p$ | $F_{E_i}, F_{E_0}$ $p$-integral; $F_{H_5}$ fails deg $6$ ($+\frac{5}{3} u^3 v^3$); $\ker C$ matches $p \equiv 2, 4 \pmod 5$ (8 primes) | **PASS** |
| `3.1` | 3 | Exact $L_m$ ($m = 1 \dots 10$, deg $\le 2$ basis) for 5 flagship 2D Master Space flows | Gauss $(m!)_{\mathrm{odd}}$, Eisenstein $m!/3^{v_3(m!)}$, LV $m!$, Coupled $m!/2^{\lfloor m/2 \rfloor}$, Skew $(m!)_{\mathrm{odd}}$ exact | **PASS** |
| `3.2` | 3 | Exact closed form $\Phi_2 = Y_2 e^{(1+i)t}/(1 + (1+iY_1)\frac{e^{2it}-1}{2})$ & $2$-integrality of $\frac{e^{2it}-1}{2}$ | Exact bivariate polynomial match through $t^8$ (`0` imaginary residual, `0` rational discrepancy) | **PASS** |
| `4.1` | 4 | Eisenstein $3$-adic boost: mod-$3$ cubic ($R_3 = 1$), ramified $y\varphi_3(y)=-3$ & unramified $=9$ $\bmod\, 3^{100}$ | Both roots + Cayley rescue exact $\bmod\, 3^{100}$; $v_3(C R) = \frac{39}{2}, 32$; $C_3(z=9)=29.70$, $C_3(z=81)=9.90$ | **PASS** |
| `4.2` | 4 | $2$-adic quadratic boost ($1+qY^2$, $q=3,5$): mod-$32$ law & exact roots at $|y|_2 = \frac{1}{2}$ $\bmod\, 2^{160}$ | $y\varphi_q(y) \equiv 20 \pmod{32}$; $q=3$ ($y \equiv 2274 \pmod{2^{12}}$), $q=5$ ($y \equiv 314 \pmod{2^{12}}$) exact $\bmod\, 2^{160}$ | **PASS** |
| `4.3` | 4 | Supersingular $E_i$ boosted-annulus certifications: $t = 3^{1/4}$ $\bmod\, 3^{80}$ & $t = 7^{1/8}$ $\bmod\, 7^{60}$ | ODE + exact inverse $g_{E_i}(\mathrm{sl}_p(t)) = t$ + exact Fagnano duplication PASS at both boosted & unramified points | **PASS** |
| `4.4` | 4 | Universal Newton-slope bound $v_p(\varphi_m) \ge -(m-1)\lambda_p(g)$ & $H_5$ 5-way radius atlas | Tight equality on $E_i, E_0, H_5$ ($m \le 60$); exact $H_5$ 5-way slopes verified across all 9 odd primes $\le 29$ | **PASS** |
