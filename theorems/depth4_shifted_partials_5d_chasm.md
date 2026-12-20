# Depth-4 Arithmetic Circuit Lower Bounds ($\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$), Projected Shifted Partials, and Limaye–Srinivasan–Tavenas Constant-Depth Lower Bounds on 5D Deformations $P_q(X)$ and $\mathrm{IMM}_{n, d}^{(q)}$

> *Direct foundations & companion files:* [`vp_vnp_det_perm_5d_jets.md`](file:///D:/Math/operator_theory/theorems/vp_vnp_det_perm_5d_jets.md) (Agent 1: all-$n$ $\mathfrak{gl}_{n^2}$ stabilizer collapse, Mignon–Ressayre Hessian collapse, unprojected $\Gamma_{k,\ell}^{\mathrm{hom}}$ at $n = 3, 4$, 2-jet curvature, and GCT/EGOW barrier audit), [`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) (Paper 12: $q$-exterior algebra $\Lambda_{\alpha(q)}$ and $s = -1$ Strip-1 matrix folds), [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) (Paper 10: zero-weight nilpotent matrix encodings $Q_P$), [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md), and [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) (Paper 12: bilateral $\ell^2(\mathbb{Z})$ shift operator $Q_f$ and iterated matrix products).  
> *Verification script:* [`verify_depth4_shifted_partials_5d_chasm.py`](file:///D:/Math/operator_theory/scratch/verify_depth4_shifted_partials_5d_chasm.py) (**12/12 exact symbolic & combinatorial checks passing in $4.74\,\mathrm{s}$; exit code `0`** over $\mathbb{Q}$, $\mathbb{Q}(q)$, $\mathbb{Q}(t)$, and $\mathbb{F}_{32029}$, executed under a strict 4-CPU-thread cap).

**Date:** 2026-12-19  
**Scope:** Exact projected shifted partial derivative ranks $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}$ vs. $\Gamma_{k,\ell}^{\mathrm{hom}}$ at $n = 3, 4, 5$; Sturmfels exact diagonal-Gröbner minimization of $\Gamma_{k,\ell}^{\mathrm{hom}}$ at $\det_n$ and unconditional $2^{\Omega(\sqrt{n})}$ homogeneous depth-4 $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ lower bounds uniformly across $P_q(X)$ ($q \in \mathbb{C}^\times$) and $L_t(X)$ ($t \neq \frac{1}{2}$); the exact Depth-4 Determinant Ceiling and Chasm Gap; Limaye–Srinivasan–Tavenas (2021) non-uniform word-weight matrices $M_w$ and super-polynomial constant-depth lower bounds for 5D deformed Iterated Matrix Multiplication $\mathrm{IMM}_{n, d}^{(q)}$; exhaustive row-bipartition and all-$n$ shifted row-bipartition Laplace-syzygy theorems; and the Four-Wall Barrier Table & Minimum-Viable Algebraic Theorems (MVAT-1 & MVAT-2) for $\mathrm{VP} \neq \mathrm{VNP}$.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained algebraic, combinatorial, or probabilistic proof in this document with no unproved hypotheses. |
| **`[PROVED (conditional)]`** | Theorem proved under an explicit stated hypothesis (e.g., cryptographic assumptions for Algebraic Natural Proofs). |
| **`[PROVED (computer-assisted)]`** | Proof incorporates an exact symbolic computation over $\mathbb{Q}$, $\mathbb{Q}(q)$, $\mathbb{Q}(t)$, or $\mathbb{F}_{32029}$ certified in [`verify_depth4_shifted_partials_5d_chasm.py`](file:///D:/Math/operator_theory/scratch/verify_depth4_shifted_partials_5d_chasm.py). |
| **`[CITED]`** | Published theorem cited explicitly (Narasimhan 1986, Sturmfels 1990, Caniglia–Guccione–Guccione 1990, Seppäläinen 1997, Agrawal–Vinay 2008, Koiran 2012, Kayal 2012, Gupta–Kamath–Kayal–Saptharishi 2013/2016, Kayal–Saha–Saptharishi 2014, Tavenas 2015, Grochow–Kumar–Saks–Saraf 2017, Forbes–Shpilka–Volk 2018, Efremenko–Garg–Oliveira–Wigderson 2018, Efremenko–Landsberg–Schenck–Weyman 2018, Bürgisser–Ikenmeyer–Panova 2019, Limaye–Srinivasan–Tavenas 2021/2025). |
| **`[NUMERICAL]`** | High-precision floating-point evaluation of asymptotic exponents, partition-conservation margins, or chasm/decay curves. |
| **`[NULL]`** | Proved obstruction, complexity barrier, or exact sharpness ceiling blocking super-polynomial $\mathrm{VP}$ vs. $\mathrm{VNP}$ separation. |
| **`[OPEN]`** | Open mathematical problem sharply isolated by this investigation (including Valiant's $\mathrm{VP} \neq \mathrm{VNP}$, MVAT-1, and MVAT-2). |

---

## Executive Summary & Master Theorem Index

| Front & Theorem | Headline Result | Provenance | Core Mathematical Discovery |
|---|---|---|---|
| **I · Thm. I.1** | **Exact Projected Shifted Partials $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}$ ($n = 3, 4, 5$) & Exact Reachable-Space Saturation** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` | Computes exact $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}$ vs. $\Gamma_{k,\ell}^{\mathrm{hom}}$ over $\mathbb{Q}$ and $\mathbb{F}_{32029}$. Discovers three sharp algebraic phenomena: (i) at $n = 3$, $E_3$ plunges under $\pi_{\mathrm{mult}}$ from $75 \to \mathbf{57} < 65 = \mathrm{PSP}_{1,1}(\det_3)$; (ii) at $n = 4$, $P_4(2), E_4, L_4(2)$ saturate **100%** of the reachable multilinear spaces ($\mathbf{528}/528$ at $(2, 1)$ and $\mathbf{1812}/1812$ at $(2, 2)$), while $\mathrm{perm}_4$ has exact defect $(16, 1)$ and $\det_4$ has defect $(112, 61)$; (iii) at $n = 5$, $\mathrm{PSP}_{1,1}^{\mathrm{hom}} = \Gamma_{1,1}^{\mathrm{hom}}$ jumps $577 \to 617$ ($+40$). |
| **I · Thm. I.2** | **Sturmfels Global Minimum Law & Unconditional $2^{\Omega(\sqrt{n})}$ Depth-4 $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ Lower Bound for ALL $P_q$ ($q \neq 0$) & $L_t$ ($t \neq \frac{1}{2}$)** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` | Proves $\mathrm{LM}_{\succ}(\partial_M P_q) = \mathrm{diag}(\bar{I}, \bar{J})$ for EVERY $q \in \mathbb{C}^\times$ (identical to $\det_n, \mathrm{perm}_n$). Combining with Sturmfels's diagonal Gröbner basis for determinantal ideals proves **$\Gamma_{k,\ell}^{\mathrm{hom}}(P_q) \ge |\mathcal{L}_{k,\ell}(n)| = \Gamma_{k,\ell}^{\mathrm{hom}}(\det_n)$ for ALL $n, k, \ell, q \in \mathbb{C}^\times$** (verified with exact equality $65, 45, 226, 416$ at $n = 3, 4$). Yields TWO unconditional $2^{\Omega(\sqrt{n})}$ homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ lower bounds (verbatim GKKS 2013 transfer + self-contained Geometric-Exponents Coupling / Seppäläinen / exact LP partition-conservation proof giving $s \ge \exp((0.06028 - o(1))\frac{n}{t})$!). |
| **I · Thm. I.3** | **The Exact Depth-4 Determinant Ceiling & Chasm Gap Analysis** | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` | Proves why leading-monomial shifted partials equal $\Gamma_{k,\ell}(\det_n)$ identically and can NEVER breach Tavenas's $\mathrm{size}_{\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}}(\det_n) \le n^{O(\sqrt{n})}$, pinning down the exact $\Theta(\log n)$ exponent-ratio chasm between GKKS ($2^{0.087\sqrt{n}}$), KSS ($n^{\Omega(\sqrt{n})}$), Tavenas ($n^{O(\sqrt{n})}$), and $\mathrm{VP} \neq \mathrm{VNP}$ ($n^{\omega(\sqrt{n})}$), reinforced by ELSW (2018) `[CITED]`. |
| **II · Thm. II.1** | **LST (2021) Non-Uniform Word-Weight Matrix $M_w$ on 5D Deformed $\mathrm{IMM}_{n, d}^{(q)}$** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` | Connects Paper 10/12's $s = -1$ Strip-1 matrix fold $[A_{-1,\lambda}^{\mathrm{zero}}(U_1, \dots, U_d)]_{1, n}$ directly to descent-weighted 5D $\mathrm{IMM}_{n, d}^{(q)}$. Proves symbolically that $\det M_w(P_w^{(q)}) = q^{E(w)}$, yielding exact full relative rank **$\mathrm{relrk}_w(P_w^{(q)}) = 1$ for EVERY $q \in \mathbb{C}^\times$** (verified on $d = 3, 4, 6$ up to $16 \times 16$, with strict collapse to $1/M^L$ at $q = 0$), and certifies exact Kronecker multiplicativity & non-uniform imbalance decay ($1/4$ vs. $1$ at $d = 6$). |
| **II · Thm. II.2** | **Unconditional Super-Polynomial Constant-Depth Lower Bounds for $\mathrm{IMM}_{n, d}^{(q)}$ ($q \neq 0$) & $\Delta \to \log\log n$ Collapse Barrier** | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` + `[NUMERICAL]` | Transfers LST (2021) unconditionally to our 5D $\mathrm{IMM}_{n, d}^{(q)}$ for ALL $q \in \mathbb{C}^\times$: size $\ge n^{\Omega(d^{1/(2^\Delta - 1)}/\Delta)}$ for product-depth-$\Delta$ set-multilinear formulas and $N^{d^{\exp(-O(\Delta))}}$ for general constant-depth circuits ($d = o(\log N)$). Quantifies the exact doubly-exponential collapse $d^{1/(2^\Delta - 1)} \to O(1)$ at $\Delta = \lceil \log_2 \ln d \rceil$ ($\Delta = 4$ for $d = 10^6$), explaining why LST stops exponentially below general $\mathrm{VP}$ depth $O(\log n)$. |
| **III · Thm. III.1–III.2** | **Exhaustive Row-Bipartition Classification ($n = 4, 5$), $P_q$ Interleaving-Cut Law & All-$n$ Shifted Laplace-Syzygy Separation** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` | Proves unshifted $M_{P|N}$ is 100% blind to $\det_n$ vs. $\mathrm{perm}_n$ across all $2^n - 2$ cuts, doubles for $E_n, L_n(t)$ ($6 \to 12$ at $n=4$; $10 \to 20$ at $n=5$), and splits $P_4(q)$ strictly by **interleaving vs. non-interleaving cuts** ($6$ on $\{1,2\}|\{3,4\}$ & $\{1,4\}|\{2,3\}$ vs. **$8$** on $\{1,3\}|\{2,4\}$, governed by $\det = -q^4(q-1)(q+1)$). Proves unconditionally for **ALL $n \ge 3$ and ALL $1 \le k \le n - 2$** that shift-$1$ breaks the tie on every $(k, n-k)$ cut: $\mathrm{perm}_n$ hits full rank $n^2 \binom{n}{k}$, while $\det_n$ drops by exact Laplace-syzygy deficit $(n - k)\binom{n}{k - 1}$ ($25, 61, 88, 121, 235, 230$ certified across $n = 3, 4, 5$)! |
| **IV · Synthesis** | **Four-Wall Algebraic Complexity Barrier Table & MVAT-1 / MVAT-2 Blueprint** | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` + `[OPEN]` | Synthesizes Depth-4 $\det_n$/ELSW ceiling, LST $\Delta \to \log\log n$ collapse, EGOW (2018) rank ceiling, and BIP (2019) GCT occurrence barrier into a complete map of the $\mathrm{VP} \neq \mathrm{VNP}$ frontier, stating exact Minimum-Viable Algebraic Theorems **MVAT-1** and **MVAT-2**. |

---

## Standing Notation & 5D Coordinate Dictionary

Let $X = (X_{ij})_{1 \le i,j \le n}$ be an $n \times n$ matrix of commuting indeterminates over $\mathbb{C}$ ($N := n^2$). Following [`vp_vnp_det_perm_5d_jets.md`](file:///D:/Math/operator_theory/theorems/vp_vnp_det_perm_5d_jets.md) §0, we study the two canonical 1-parameter deformations inside the $s = -1$ polynomial slice of Ethan Louderback's 5D Master Space $\mathcal{M}_5$:
$$P_q(X) := \sum_{\sigma \in S_n} q^{\mathrm{inv}(\sigma)} \prod_{i=1}^n X_{i, \sigma(i)}, \qquad L_t(X) := (1 - t)\det_n(X) + t\,\mathrm{perm}_n(X) = E_n(X) + (2t - 1)\,O_n(X), \tag{0.1}$$
where $\mathrm{inv}(\sigma) := |\{(i, j) : 1 \le i < j \le n,\; \sigma(i) > \sigma(j)\}|$, $E_n := \sum_{\sigma \in A_n} \prod_i X_{i, \sigma(i)}$, $O_n := \sum_{\sigma \notin A_n} \prod_i X_{i, \sigma(i)}$, $P_{-1} = L_0 = \det_n$, $P_{+1} = L_1 = \mathrm{perm}_n$, $P_0 = \prod_{i=1}^n X_{ii}$, and $L_{1/2} = E_n$.

For any homogeneous polynomial $f \in \mathbb{F}[x_1, \dots, x_N]_d$ and integers $0 \le k \le d$, $\ell \ge 0$:
- **Homogeneous Shifted Partial Derivatives** (Kayal 2012; GKKS 2013 `[CITED]`):
  $$\Gamma_{k, \ell}^{\mathrm{hom}}(f) := \dim_{\mathbb{F}} \operatorname{span}\bigl\{\mathbf{x}^{\alpha}\,\partial^{\beta} f : |\alpha| = \ell,\; |\beta| = k\bigr\}, \qquad \Gamma_{k, \le \ell}(f) := \sum_{j=0}^{\ell} \Gamma_{k, j}^{\mathrm{hom}}(f). \tag{0.2}$$
- **Projected Shifted Partial Derivatives** (Kayal–Saha–Saptharishi 2014 `[CITED]`): let $\pi_{\mathrm{mult}} : \mathbb{F}[\mathbf{x}] \to \mathbb{F}[\mathbf{x}]^{\mathrm{mult}}$ be the linear projection annihilating every non-multilinear monomial (every monomial divisible by $x_v^2$ for some $v \in [N]$). Then
  $$\mathrm{PSP}_{k, \ell}^{\mathrm{hom}}(f) := \dim_{\mathbb{F}} \operatorname{span}\bigl\{\pi_{\mathrm{mult}}(\mathbf{x}^{\alpha}\,\partial^{\beta} f) : |\alpha| = \ell,\; |\beta| = k\bigr\}, \qquad \mathrm{PSP}_{k, \le \ell}(f) := \sum_{j=0}^{\ell} \mathrm{PSP}_{k, j}^{\mathrm{hom}}(f). \tag{0.3}$$
  Because $\pi_{\mathrm{mult}}(\mathbf{x}^\alpha \partial^\beta f) = 0$ whenever $\mathbf{x}^\alpha$ is non-multilinear, $\mathrm{PSP}_{k, \ell}^{\mathrm{hom}}(f)$ is equivalently spanned by multilinear shifts $\mathbf{x}^S$ ($S \subseteq [N], |S| = \ell$), and always satisfies $\mathrm{PSP}_{k, \ell}^{\mathrm{hom}}(f) \le \min\!\bigl(\Gamma_{k, \ell}^{\mathrm{hom}}(f),\; \binom{N}{\ell + d - k}\bigr)$.

---

## Part I (Front 1) — Depth-4 ($\Sigma\Pi\Sigma\Pi^{[t]}$) Shifted-Partial & Projected Shifted-Partial Bounds Along $P_q$ and $L_t$

### 1.1 Exact Projected Shifted Partial Derivatives $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}$ vs. $\Gamma_{k,\ell}^{\mathrm{hom}}$ ($n = 3, 4, 5$)

**Theorem I.1 (Exact $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}$ vs. $\Gamma_{k,\ell}^{\mathrm{hom}}$ separation, $E_3$ multilinear drop, and exact $n = 4$ reachable-space saturation; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `#01–#02, #11`).**

1. **Exact $n = 3$ Table over $\mathbb{Q}$ and $\mathbb{F}_{32029}$ (Check `#01`; $\binom{9}{4} = 126$, $\binom{9}{5} = 126$, $\binom{9}{2} = 36$, $\binom{9}{3} = 84$):**

| $n = 3$ Polynomial | $\Gamma_{1,1} / \mathrm{PSP}_{1,1}$ | $\Gamma_{1,2} / \mathrm{PSP}_{1,2}$ | $\Gamma_{1,3} / \mathrm{PSP}_{1,3}$ | $\Gamma_{2,1} / \mathrm{PSP}_{2,1}$ | $\Gamma_{2,2} / \mathrm{PSP}_{2,2}$ |
|---|---|---|---|---|---|
| $\det_3$ ($q = -1$), $L_3(e^{i\pi/3})$ *(Eisenstein!)* | **$65$ / $65$** | $270$ / $126$ | $846$ / $126$ | $45$ / $36$ | $165$ / $84$ |
| $\mathrm{perm}_3, P_3(2), P_3(i), P_3(e^{i\pi/3}), L_3(2)$ | **$77$ / $77$** | $333$ / $126$ | $1026$ / $126$ | $45$ / $36$ | $165$ / $84$ |
| $E_3 = L_3(\frac{1}{2})$ *(disjoint cubics!)* | **$75$ / $57$** | $324$ / $126$ | $1008$ / $126$ | $45$ / $36$ | $165$ / $84$ |
| $P_3(0) = X_{11}X_{22}X_{33}$ | $25$ / $19$ | $117$ / $51$ | $405$ / $75$ | $24$ / $21$ | $109$ / $64$ |

   *Exact proof of the $E_3$ multilinear reversal ($75 \to 57 < 65$):* $E_3 = X_{11}X_{22}X_{33} + X_{12}X_{23}X_{31} + X_{13}X_{21}X_{32}$ is a sum of $3$ variable-disjoint degree-$3$ monomials. Each of its $9$ first partials $\partial_{ij} E_3$ is a single degree-$2$ monomial $m_{ij}$. Shifting $m_{ij}$ by either of the $2$ variables dividing $m_{ij}$ produces $2 \times 9 = 18$ distinct non-multilinear monomials $X_u^2 X_v$ that are linearly independent inside $\langle \mathbf{x}^{=1} \partial^{=1} E_3 \rangle$ (since each occurs in a unique triple) and annihilated by $\pi_{\mathrm{mult}}$, yielding $\mathrm{PSP}_{1,1}^{\mathrm{hom}}(E_3) = 75 - 18 = \mathbf{57}$ — strictly below $\mathrm{PSP}_{1,1}^{\mathrm{hom}}(\det_3) = 65$!

2. **Exact $n = 4$ Table over $\mathbb{Q}$ and $\mathbb{F}_{32029}$ (Check `#02`) & Exact Reachable-Space Saturation (`[PROVED (unconditional)]`):**

| $n = 4$ Polynomial | $\Gamma_{1,1} / \mathrm{PSP}_{1,1}$ | $\mathrm{PSP}_{1,2}^{\mathrm{hom}}$ *(amb. $4368$)* | $\Gamma_{2,0} / \mathrm{PSP}_{2,0}$ | $\Gamma_{2,1} / \mathrm{PSP}_{2,1}$ *(reach. $528$)* | $\mathrm{PSP}_{2,2}^{\mathrm{hom}}$ *(reach. $1812$)* | Defect from Reachable at $(2,1) / (2,2)$ |
|---|---|---|---|---|---|---|
| $\det_4$ ($q = -1$) | **$226$ / $226$** | **$1456$** | $36$ / $36$ | **$416$ / $416$** | **$1751$** | $112$ / $61$ |
| $\mathrm{perm}_4$ ($q = +1$) | **$250$ / $250$** | **$1824$** | $36$ / $36$ | **$512$ / $512$** | **$1811$** | $16$ / **$1$** |
| $P_4(2)$ (generic Hecke) | **$250$ / $250$** | **$1824$** | $40$ / $40$ | $544$ / **$528$** | **$1812$** | **$0$ / $0$** *(100% sat.!)* |
| $E_4, L_4(2)$ (interior pencil) | **$250$ / $250$** | **$1824$** | $72$ / $72$ | $672$ / **$528$** | **$1812$** | **$0$ / $0$** *(100% sat.!)* |
| $P_4(0) = \prod_{i=1}^4 X_{ii}$ | $61$ / $49$ | $276$ | $6$ / $6$ | $88$ / $76$ | $445$ | $452$ / $1367$ |

   *Exact Reachable Multilinear Space Formula (`[PROVED (unconditional)]`):* For ANY $4 \times 4$ matrix permutation polynomial $f = \sum_{\sigma \in S_4} c_\sigma \prod_i X_{i,\sigma(i)}$, every monomial in $\partial^{=2} f$ is a $2$-matching (occupying $2$ distinct rows and $2$ distinct columns). Hence a degree-$r$ multilinear monomial ($r = \ell + 2$) can lie in the support of $\pi_{\mathrm{mult}}(\mathbf{x}^{=\ell} \partial^{=2} f)$ **only if** it is neither contained in a single row nor contained in a single column. The unreachable count is $2 \cdot 4\binom{4}{r}$, giving the exact reachable multilinear ceilings:
   - At $k = 2, \ell = 1$ ($r = 3$): $\binom{16}{3} - 8\binom{4}{3} = 560 - 32 = \mathbf{528}$.
   - At $k = 2, \ell = 2$ ($r = 4$): $\binom{16}{4} - 8\binom{4}{4} = 1820 - 8 = \mathbf{1812}$.
   Remarkably, generic $P_4(q)$, $E_4$, and $L_4(t)$ saturate **100%** of BOTH reachable spaces ($528/528$ and $1812/1812$), while $\mathrm{perm}_4$ sits at exact codimension $16$ (at $\ell = 1$) and exact codimension **$1$** (at $\ell = 2$: $1811$ vs. $1812$), and $\det_4$ drops to $416$ and $1751$ (and drops by $-368$ at $\mathrm{PSP}_{1,2}$: $1456$ vs. $1824$!).

3. **Exact $n = 5$ Verification (Check `#11`, over $\mathbb{F}_{32029}$):**
   $$\Gamma_{1,1}^{\mathrm{hom}}(\det_5) = \mathrm{PSP}_{1,1}^{\mathrm{hom}}(\det_5) = \mathbf{577} \quad<\quad \Gamma_{1,1}^{\mathrm{hom}}(f) = \mathrm{PSP}_{1,1}^{\mathrm{hom}}(f) = \mathbf{617} \qquad \bigl(f \in \{\mathrm{perm}_5, P_5(2), E_5, L_5(2)\}\bigr),$$
   confirming the $+2n(n - 1) = +40$ Lie-orbit jump persists identically under $\pi_{\mathrm{mult}}$ at $n = 5$. $\blacksquare$

---

### 1.2 Leading-Monomial Cone Invariance, Sturmfels Global Minimum Law & Unconditional $2^{\Omega(\sqrt{n})}$ Homogeneous Depth-4 Lower Bound for ALL $P_q$ ($q \neq 0$)

Order the $N = n^2$ matrix entries lexicographically by row then column: $X_{11} > X_{12} > \dots > X_{1n} > X_{21} > \dots > X_{nn}$, inducing the lexicographic monomial order $\succ_{\mathrm{lex}}$ on $\mathbb{C}[X]$. For any $k \in \{0, \dots, n\}$ and any $(n - k)$-element row/column subsets $\bar{I} = \{r_1 < \dots < r_{n-k}\}$, $\bar{J} = \{s_1 < \dots < s_{n-k}\} \subseteq [n]$, define the **leading diagonal monomial** and its **$\ell$-shifted monomial cones**:
$$\mathrm{diag}(\bar{I}, \bar{J}) := \prod_{m=1}^{n-k} X_{r_m, s_m}, \qquad \mathcal{L}_{k, \ell}(n) := \Bigl\{\mathbf{x}^\alpha \cdot \mathrm{diag}(\bar{I}, \bar{J}) : |\alpha| = \ell,\; |\bar{I}| = |\bar{J}| = n - k\Bigr\}, \tag{1.1}$$
$$\mathcal{L}_{k, \ell}^{\mathrm{mult}}(n) := \Bigl\{\mathbf{x}^S \cdot \mathrm{diag}(\bar{I}, \bar{J}) : |S| = \ell,\; S \cap \mathrm{diag}(\bar{I}, \bar{J}) = \emptyset,\; |\bar{I}| = |\bar{J}| = n - k\Bigr\}. \tag{1.2}$$

**Theorem I.2 (Exact leading-monomial cone invariance, Sturmfels global-minimum law, and unconditional $2^{\Omega(\sqrt{n})}$ homogeneous depth-4 lower bound uniformly along $P_q$ & $L_t$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Checks `#03–#04`).**

1. **Universal Leading-Monomial Cone Invariance (`[PROVED (unconditional)]` + Check `#03`):** *Let $f(X) = \sum_{\sigma \in S_n} c_\sigma \prod_{i=1}^n X_{i, \sigma(i)}$ be **ANY** matrix permutation polynomial with $c_\sigma \neq 0$ for every $\sigma \in S_n$ — in particular **EVERY $P_q(X)$ with $q \in \mathbb{C}^\times$** and **EVERY $L_t(X)$ with $t \in \mathbb{C} \setminus \{\frac{1}{2}\}$**. Then for EVERY $k$-matching $M$ with complementary row/column sets $\bar{I}, \bar{J}$ ($|\bar{I}| = |\bar{J}| = n - k$):*
   $$\mathrm{LM}_{\succ_{\mathrm{lex}}}\bigl(\partial_M f\bigr) = \mathrm{diag}(\bar{I}, \bar{J}) \qquad \text{(with nonzero leading coefficient } c_{M \cup \mathrm{id}_{\bar{I}, \bar{J}}} \neq 0\text{)}, \tag{1.3}$$
   *and consequently, for EVERY $n \ge 1$, $0 \le k \le n$, and $\ell \ge 0$:*
   $$\Gamma_{k, \ell}^{\mathrm{hom}}(f) \;\ge\; \bigl|\mathcal{L}_{k, \ell}(n)\bigr|, \qquad \mathrm{PSP}_{k, \ell}^{\mathrm{hom}}(f) \;\ge\; \bigl|\mathcal{L}_{k, \ell}^{\mathrm{mult}}(n)\bigr|. \tag{1.4}$$

2. **Sturmfels Global-Minimum Law (`[PROVED (unconditional)]` + `[CITED]` Narasimhan 1986, Sturmfels 1990, Caniglia–Guccione–Guccione 1990 + Check `#03`):** *Because the $(n - k) \times (n - k)$ minors of $X$ form a **universal Gröbner basis** of the determinantal ideal $I_{n-k}(X)$ under the diagonal term order $\succ_{\mathrm{lex}}$, its initial ideal is $\mathrm{in}_{\succ_{\mathrm{lex}}}(I_{n-k}(X)) = \langle \mathrm{diag}(\bar{I}, \bar{J}) : |\bar{I}| = |\bar{J}| = n - k \rangle$, whose degree-$(\ell + n - k)$ Hilbert function equals $|\mathcal{L}_{k, \ell}(n)|$ identically. Therefore, for **EVERY $n \ge 1$, EVERY $0 \le k \le n$, EVERY $\ell \ge 0$, EVERY $q \in \mathbb{C}^\times$, and EVERY $t \in \mathbb{C} \setminus \{\frac{1}{2}\}$**:*
   $$\boxed{\;\Gamma_{k, \ell}^{\mathrm{hom}}(P_q) \;\ge\; \bigl|\mathcal{L}_{k, \ell}(n)\bigr| \;=\; \Gamma_{k, \ell}^{\mathrm{hom}}(\det_n), \qquad \Gamma_{k, \ell}^{\mathrm{hom}}(L_t) \;\ge\; \bigl|\mathcal{L}_{k, \ell}(n)\bigr| \;=\; \Gamma_{k, \ell}^{\mathrm{hom}}(\det_n).\;} \tag{1.5}$$
   *(Certified with exact equality $|\mathcal{L}_{k,1}(n)| = \Gamma_{k,1}^{\mathrm{hom}}(\det_n)$ at all four pairs $(n, k) \in \{(3,1), (3,2), (4,1), (4,2)\}$: $65, 45, 226, 416$ in Check `#03`! Thus $\det_n$ is the **exact global minimum** of $\Gamma_{k,\ell}^{\mathrm{hom}}$ across the entire punctured 5D deformation space!)*

3. **Unconditional $2^{\Omega(n/t)}$ Homogeneous Depth-4 $\Sigma\Pi\Sigma\Pi^{[t]}$ Lower Bound Uniformly Along $P_q$ ($q \neq 0$) & $L_t$ ($t \neq \frac{1}{2}$) (`[PROVED (unconditional)]` + `[CITED]` GKKS 2013, Seppäläinen 1997, Check `#04`):** *For EVERY $n \ge 1$, EVERY bottom fan-in $1 \le t \le n$, EVERY $q \in \mathbb{C}^\times$, and EVERY $t_L \in \mathbb{C} \setminus \{\frac{1}{2}\}$, ANY homogeneous $\Sigma\Pi\Sigma\Pi^{[t]}$ circuit computing $P_q(X)$ or $L_{t_L}(X)$ must have top fan-in (and hence total size)*
   $$\boxed{\;s \;\ge\; \exp\!\left(\bigl(c^* - o(1)\bigr)\frac{n}{t}\right) = 2^{\Omega(n/t)}, \qquad c^* = 0.060285\ldots \;\;\Bigl(\text{at } t = \sqrt{n}:\;\; s \ge 2^{(0.08697 - o(1))\sqrt{n}} = 2^{\Omega(\sqrt{n})}\Bigr).\;} \tag{1.6}$$

*Proof.*
**(1)** For any $k$-matching $M$ with complementary sets $\bar{I} = \{r_1 < \dots < r_{n-k}\}$ and $\bar{J} = \{s_1 < \dots < s_{n-k}\}$, $\partial_M f = \sum_{\tau : \bar{I} \xrightarrow{\sim} \bar{J}} c_{M \cup \tau} \prod_{m=1}^{n-k} X_{r_m, \tau(r_m)}$. Since every $c_{M \cup \tau} \neq 0$, maximizing the monomial in $\succ_{\mathrm{lex}}$ greedily selects the lexicographically largest variable $X_{r_1, s_1}$ in row $r_1$, then $X_{r_2, s_2}$ in row $r_2$, inductively yielding the unique leading monomial $\mathrm{diag}(\bar{I}, \bar{J})$. Multiplying by $\mathbf{x}^\alpha$ preserves $\succ_{\mathrm{lex}}$, so $\mathrm{LM}(\mathbf{x}^\alpha \partial_M f) = \mathbf{x}^\alpha \mathrm{diag}(\bar{I}, \bar{J})$; distinct leading monomials are linearly independent, proving $\Gamma_{k,\ell}^{\mathrm{hom}}(f) \ge |\mathcal{L}_{k,\ell}(n)|$. For $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}(f)$, whenever $S \subseteq [N]$ has $|S| = \ell$ and $S \cap \mathrm{diag}(\bar{I}, \bar{J}) = \emptyset$, $\mathbf{x}^S \mathrm{diag}(\bar{I}, \bar{J})$ is squarefree and survives $\pi_{\mathrm{mult}}$ with the same nonzero leading coefficient while every other surviving term remains strictly smaller in $\succ_{\mathrm{lex}}$, proving $\mathrm{PSP}_{k,\ell}^{\mathrm{hom}}(f) \ge |\mathcal{L}_{k,\ell}^{\mathrm{mult}}(n)|$.

**(2)** Since $\partial^{=k} \det_n$ spans precisely the $(n - k) \times (n - k)$ minors of $X$, $\langle \mathbf{x}^{=\ell} \partial^{=k} \det_n \rangle$ is the degree-$(\ell + n - k)$ homogeneous component of $I_{n-k}(X)$, whose dimension equals the degree-$(\ell + n - k)$ Hilbert function of $\mathrm{in}_{\succ_{\mathrm{lex}}}(I_{n-k}(X)) = \langle \mathrm{diag}(\bar{I}, \bar{J}) \rangle$ (`[CITED]` Sturmfels 1990), namely $|\mathcal{L}_{k, \ell}(n)|$. Combining with (1.4) proves (1.5).

**(3) Two independent proofs of (1.6):**
- *Proof A (Verbatim GKKS 2013 Transfer):* By (1.5), $\Gamma_{k,\ell}^{\mathrm{hom}}(P_q) \ge \Gamma_{k,\ell}^{\mathrm{hom}}(\det_n)$ for all $q \neq 0$ (and $\Gamma_{k,\ell}^{\mathrm{hom}}(L_{t_L}) \ge \Gamma_{k,\ell}^{\mathrm{hom}}(\det_n)$ for all $t_L \neq \frac{1}{2}$). Since GKKS (2013, *CCC* / *JACM* 2016 `[CITED]`) proves the $2^{\Omega(n/t)}$ homogeneous $\Sigma\Pi\Sigma\Pi^{[t]}$ lower bound purely from $\Gamma_{k,\ell}^{\mathrm{hom}}(\det_n)$, their bound transfers verbatim to EVERY $P_q$ ($q \neq 0$) and EVERY $L_{t_L}$ ($t_L \neq \frac{1}{2}$).
- *Proof B (Self-Contained Geometric-Exponents Coupling + Exact LP Partition-Conservation Bound):*
  1. *Lower bound on $|\mathcal{L}_{k, \ell}(n)|$:* A monomial $m$ of degree $D_1 = \ell + n - k$ in $N = n^2$ variables lies in $\mathcal{L}_{k, \ell}(n)$ iff its support $\operatorname{supp}(m) \subseteq [n] \times [n]$ contains a strictly increasing chain $(i_1, j_1) < \dots < (i_{n-k}, j_{n-k})$ of length $n - k$. Let $E_{ij} \stackrel{\text{i.i.d.}}{\sim} \mathrm{Geom}_0(\rho)$ ($\Pr[E_{ij} = r] = \rho(1 - \rho)^r$, so $\Pr[E_{ij} \ge 1] = 1 - \rho =: p$), and set $S_N := \sum_{i,j} E_{ij} \sim \mathrm{NegBin}(N, \rho)$ with mean $\mu = \frac{1 - \rho}{\rho} N$ and std $\sigma = \frac{\sqrt{1 - \rho}}{\rho} n$. Conditioned on $S_N = D$, $(E_{ij})$ is **exact uniform** over all $\binom{N + D - 1}{D}$ degree-$D$ monomials, and the monotone event $\mathcal{A} := \{\mathrm{LIS}(\mathbf{1}[E_{ij} \ge 1]) \ge n - k\}$ has $\Pr[\mathcal{A} \mid S_N = D]$ non-decreasing in $D$ (by exact Pólya-urn coupling: multiplying a uniform degree-$D$ monomial by $X_{ij}$ with weight $(E_{ij} + 1)/(N + D)$ yields an exact uniform degree-$(D+1)$ monomial). By Seppäläinen's exact Bernoulli($p$) directed last-passage percolation theorem (`[CITED]` Seppäläinen 1997, *Ann. Appl. Probab.* 7(4):886–898), $\frac{1}{n}\mathrm{LIS}(\mathbf{1}[E_{ij} \ge 1]) \to \frac{2\sqrt{1 - \rho}}{1 + \sqrt{1 - \rho}} = 1 - \frac{\rho}{4} + O(\rho^2)$ in probability. Fixing $k = \epsilon \frac{n}{t}$ and $\rho = (4 - \delta)\frac{k}{n}$ (arbitrary small $\delta > 0$) gives $\Pr[\mathcal{A}] \to 1$. Choosing $D_1 := \lceil \mu + 2\sigma \rceil = \frac{1 - \rho}{\rho} N (1 + O(\frac{1}{n}))$ gives $\Pr[S_N > D_1] \le \frac{1}{4}$ by Chebyshev, whence
     $$\frac{|\mathcal{L}_{k, \ell}(n)|}{\binom{N + D_1 - 1}{D_1}} = \Pr[\mathcal{A} \mid S_N = D_1] \;\ge\; \Pr[\mathcal{A}] - \Pr[S_N > D_1] \;\ge\; \frac{1}{2} \qquad (n \text{ sufficiently large}). \tag{1.7}$$
  2. *Exact LP Partition-Conservation Gate Upper Bound:* Let $T = \prod_{j=1}^m Q_j$ be any homogeneous degree-$n$ product gate with $\deg Q_j \le t$. Greedily multiplying pairs of factors of degree $\le t/2$ produces $a$ factors $Q'_1, \dots, Q'_a$ with $\deg Q'_j = d_j \le t$, $\sum_{j=1}^a d_j = n$, and at most one factor of degree $\le t/2$, so $a = (2 - x)\frac{n}{t} + O(1)$ with $x \in [0, 1]$. For any $k$-th derivative $\partial^\beta T$ ($k = \epsilon \frac{n}{t} \le a$), extending the set of differentiated factors to a subset $S \subseteq [a]$ of size $k$ expresses $\mathbf{x}^{=\ell} \partial^\beta T$ inside $\sum_{|S|=k} \mathbf{x}^{=\ell + \sum_{i \in S} d_i - k} \prod_{j \notin S} Q'_j$. By linear programming over $d_j \in [\frac{t}{2}, t]$ subject to $\sum_{j=1}^a d_j = n$, the maximum degree of any $k$ factors satisfies $\sum_{i \in S} d_i \le \min\!\bigl(k t,\; n - (a - k)\frac{t}{2}\bigr) + O(t) = \frac{\epsilon + \min(\epsilon, x)}{2} n + O(t) =: d_{\max}(\epsilon, x) + O(t)$. Thus $\Gamma_{k,\ell}^{\mathrm{hom}}(T) \le \binom{a}{k}\binom{N + D_2 - 1}{D_2}$ with $D_2 := \ell + d_{\max}(\epsilon, x) - k + O(t)$, leaving a strictly positive degree gap $\Delta := D_1 - D_2 = \bigl(1 - \frac{\epsilon + \min(\epsilon, x)}{2}\bigr) n - O(t)$.
  3. *Ratio Optimization:* Using $\frac{\binom{N + D_1 - 1}{D_1}}{\binom{N + D_2 - 1}{D_2}} \ge \bigl(1 + \frac{N}{D_1}\bigr)^\Delta = \exp\bigl((4 - \delta)\epsilon\bigl(1 - \frac{\epsilon + \min(\epsilon, x)}{2}\bigr)\frac{n}{t}(1 - o(1))\bigr)$ and $\binom{a}{k} \le \exp\bigl((2 - x) H(\frac{\epsilon}{2 - x})\frac{n}{t} + O(\log n)\bigr)$ ($H(p) = -p\ln p - (1-p)\ln(1-p)$), minimizing over ALL partitions $x \in [0, 1]$ and maximizing over $\epsilon \in (0, 1)$ (Check `#04`) yields the exact worst-case exponent $\epsilon^* = 0.3960$, $c^* = \min_{x \in [0,1]} \bigl[4\epsilon^*(1 - \frac{\epsilon^* + \min(\epsilon^*, x)}{2}) - (2 - x) H(\frac{\epsilon^*}{2 - x})\bigr] = \mathbf{+0.060285} > 0$, proving (1.6) by subadditivity of $\Gamma_{k,\ell}^{\mathrm{hom}}$! $\blacksquare$

---

### 1.3 The Exact Depth-4 Determinant Ceiling & Chasm Gap (`[PROVED (unconditional)]` + `[CITED]` + `[NULL]`)

**Theorem I.3 (The Depth-4 Determinant Ceiling & Constant-Factor Chasm Gap; `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` + `[NUMERICAL]`, Check `#05`).**

1. **Chasm at Depth 4 (`[CITED]` Agrawal–Vinay 2008, Koiran 2012, Tavenas 2015):** *Every degree-$d$ $N$-variate polynomial computable by a general arithmetic circuit of size $s$ admits a homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{d}]}$ circuit of size $\exp\bigl(O(\sqrt{d\log(ds)\log N})\bigr)$. In particular, because $\det_n \in \mathrm{VP}$ has circuit size $O(n^3)$ and degree $n$ in $N = n^2$ variables, $\det_n$ itself admits a homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ circuit of size*
   $$\mathrm{size}_{\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}}(\det_n) \;\le\; 2^{c_{\mathrm{Tav}} \sqrt{n}\log_2 n} = n^{c_{\mathrm{Tav}} \sqrt{n}} \qquad (\text{absolute constant } c_{\mathrm{Tav}} > 0). \tag{1.8}$$
   *Consequently, proving ANY $n^{\omega(\sqrt{n})}$ homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ lower bound for $\mathrm{perm}_n$ IMMEDIATELY proves $\mathrm{VP} \neq \mathrm{VNP}$!*
2. **Unbreakable Leading-Monomial Ceiling (`[PROVED (unconditional)]` + `[NULL]`):** *By Theorem I.2(2), EVERY lower bound proved by counting leading monomials $\mathcal{L}_{k,\ell}(n)$ of $\partial^{=k} f$ equals $\Gamma_{k,\ell}^{\mathrm{hom}}(\det_n)$ identically. Because $\det_n$ has a homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ circuit of size $n^{c_{\mathrm{Tav}}\sqrt{n}}$, **NO leading-monomial shifted-partial argument can EVER exceed $n^{c_{\mathrm{Tav}}\sqrt{n}}$** (and in fact GKKS's shifted-partial ratio on $\det_n$ is capped at $2^{\Theta(\sqrt{n})}$, missing the $\mathrm{VP} \neq \mathrm{VNP}$ chasm by a multiplicative $\omega(\log n)$ factor in the exponent)!*
3. **Full Shifted-Partial Barrier (`[CITED]` Efremenko–Landsberg–Schenck–Weyman 2018 `[NULL]`):** *Even WITHOUT restricting to leading monomials (i.e., exploiting the strict finite-$n$ separation $\Gamma_{2,1}^{\mathrm{hom}}(\mathrm{perm}_4) = 512 > 416 = \Gamma_{2,1}^{\mathrm{hom}}(\det_4)$ and $\mathrm{PSP}_{1,2}^{\mathrm{hom}}(\mathrm{perm}_4) = 1824 > 1456$ of Theorem I.1!), ELSW (2018, *Comput. Complex.*) proved unconditionally that the shifted partial derivative measure $\Gamma_{k,\ell}$ CANNOT separate padded $\mathrm{perm}_m$ from $\det_n$ for super-polynomial $n(m)$, because $\Gamma_{k,\ell}(\det_n)$ already achieves near-maximal shifted-partial growth relative to the depth-4 gate upper bound.*

#### Exact Depth-4 Chasm Gap Table ($\log_2(\text{circuit size})$ at bottom fan-in $t = \sqrt{n}$; Check `#05`)

| Matrix Size $n$ | $\sqrt{n}$ | GKKS / Thm. I.2 Bound ($\ge c^*\sqrt{n}/\ln 2$) | KSS (2014) NW Bound ($\sim \frac{1}{2}\sqrt{n}\log_2 n$) | Tavenas $\det_n$ Upper Bound ($\sim 2\sqrt{n}\log_2 n$) | $\mathrm{VP} \neq \mathrm{VNP}$ Threshold ($\omega(\sqrt{n}\log_2 n)$) | Exponent Ratio KSS / GKKS |
|---:|---:|---:|---:|---:|---|---:|
| $16$ | $4$ | $0.35$ bits | $8.00$ bits | $32.00$ bits | $\gg 32$ bits | $23.00\times$ |
| $64$ | $8$ | $0.70$ bits | $24.00$ bits | $96.00$ bits | $\gg 96$ bits | $34.49\times$ |
| $256$ | $16$ | $1.39$ bits | $64.00$ bits | $256.00$ bits | $\gg 256$ bits | $45.99\times$ |
| $1024$ | $32$ | $2.78$ bits | $160.00$ bits | $640.00$ bits | $\gg 640$ bits | $57.49\times$ |
| $10{,}000$ | $100$ | $8.70$ bits | $664.39$ bits | $2657.54$ bits | $\gg 2658$ bits | $76.39\times$ |

*(Notice the exact two-stage structure of the Chasm: (i) KSS 2014 `[CITED]` closed the $\log n$ exponent gap from GKKS's $2^{\Omega(\sqrt{n})}$ up to $n^{\Omega(\sqrt{n})}$ using **projected** shifted partials $\mathrm{PSP}_{k,\ell}$ on Nisan–Wigderson design polynomials $\mathrm{NW}_{n, d} \in \mathrm{VNP}$; (ii) YET closing the final constant-factor / super-constant chasm from $n^{\Omega(\sqrt{n})}$ to $n^{\omega(\sqrt{n})}$ remains completely open — and is blocked for ALL linear-rank methods by EGOW 2018 and ELSW 2018!)*

---

## Part II (Front 2) — Limaye–Srinivasan–Tavenas (2021) Constant-Depth Set-Multilinear Engine Applied to 5D Iterated Matrix Encodings

### 2.1 The Exact 5D Bridge: Strip-1 Matrix Folds $\longleftrightarrow$ Deformed Iterated Matrix Multiplication $\mathrm{IMM}_{n, d}^{(q)}$

In Paper 10 ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(4)) and Paper 12 ([`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) Thm. I.1; [`universal_function_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/universal_function_encoding_5d.md) Thm. II.2), the $s = -1$ zero-centered Strip-1 fold of $d$ matrices $U_1, \dots, U_d \in M_n(\mathbb{C}[X])$ satisfies
$$\Bigl[A_{-1, \lambda}^{\mathrm{zero}}(U_1, \dots, U_d)\Bigr]_{a, b} = \frac{1}{\lambda}\left[\prod_{r=1}^d \bigl(I_n + \lambda U_r\bigr) - I_n\right]_{a, b} = \sum_{k=1}^d \lambda^{k-1} \sum_{1 \le i_1 < \dots < i_k \le d} \bigl[U_{i_1}\cdots U_{i_k}\bigr]_{a, b}. \tag{2.1}$$
Its top-degree homogeneous component $[\lambda^{d-1}]\bigl[A_{-1,\lambda}^{\mathrm{zero}}(U_1, \dots, U_d)\bigr]_{1, 1} = [U_1 U_2 \cdots U_d]_{1, 1}$ is literally the canonical $\mathrm{VP}$-complete **Iterated Matrix Multiplication** polynomial $\mathrm{IMM}_{n, d}(U_1, \dots, U_d)$!

To continuously deform $\mathrm{IMM}_{n, d}$ along a 5D parameter $q \in \mathbb{C}$ (directly analogous to the inversion weight $q^{\mathrm{inv}(\sigma)}$ in $P_q$), define the **5D descent-weighted Iterated Matrix Multiplication polynomial**:
$$\mathrm{IMM}_{n, d}^{(q)}\bigl(X^{(1)}, \dots, X^{(d)}\bigr) := \sum_{j_1, \dots, j_{d-1} \in \{0, \dots, n-1\}} q^{\mathrm{desc}(0, j_1, \dots, j_{d-1}, 0)}\, X^{(1)}_{0, j_1} X^{(2)}_{j_1, j_2} \cdots X^{(d)}_{j_{d-1}, 0}, \tag{2.2}$$
where $\mathrm{desc}(j_0, j_1, \dots, j_d) := |\{0 \le r \le d - 1 : j_r > j_{r+1}\}|$ counts strict path descents! Notice that $\mathrm{IMM}_{n, d}^{(q)}$ is realized directly by scaling every strictly lower-triangular entry of $X^{(r)}$ by $q$: $(U_r)_{a, b} := q^{\mathbf{1}[a > b]} X^{(r)}_{a, b}$ inside the 5D Strip-1 fold (2.1), continuously interpolating between:
- $q = +1$: standard $\mathrm{IMM}_{n, d}$;
- $q = -1$: descent-alternating signed $\mathrm{IMM}_{n, d}^{(-1)}$;
- $q = 0$: strictly non-decreasing (upper-triangular) path product $\mathrm{IMM}_{n, d}^{(0)}$!

### 2.2 Non-Uniform Word-Weight Matrices $M_w(P_w^{(q)})$ & Exact Full Relative Rank for ALL $q \neq 0$

Following **Limaye–Srinivasan–Tavenas (2021, *FOCS* Best Paper; *JACM* 2025 `[CITED]`)**, fix a base alphabet size $M \ge 2$ and a **balanced word** $w = (w_1, \dots, w_d) \in (\mathbb{Z} \setminus \{0\})^d$ with $\sum_{i=1}^d w_i = 0$ and bounded prefix sums $|s_r| := \bigl|\sum_{i=1}^r w_i\bigr| \le B$ ($0 \le r \le d$). Partition $[d] = P_w \sqcup N_w$ into positive indices $P_w := \{i : w_i > 0\}$ and negative indices $N_w := \{i : w_i < 0\}$, assign variable sets $X_i$ of non-uniform sizes $|X_i| = M^{|w_i|}$, and put $L := \sum_{i \in P_w} w_i = \sum_{i \in N_w} |w_i|$ so $|\mathcal{M}_w^P| = |\mathcal{M}_w^N| = M^L$. For any set-multilinear polynomial $f$ over $(X_1, \dots, X_d)$, define its $M^L \times M^L$ **word-weight coefficient matrix** $M_w(f)$ (indexed by $(m_P, m_N) \in \mathcal{M}_w^P \times \mathcal{M}_w^N$) and **relative rank**:
$$\mathrm{relrk}_w(f) := \frac{\operatorname{rank}\bigl(M_w(f)\bigr)}{\sqrt{|\mathcal{M}_w^P|\cdot|\mathcal{M}_w^N|}} = \frac{\operatorname{rank}\bigl(M_w(f)\bigr)}{M^L} \in [0, 1]. \tag{2.3}$$

**Theorem II.1 (Exact 5D word-polynomial projection $P_w^{(q)}$, symbolic full relative rank for ALL $q \neq 0$, and exact Kronecker imbalance decay; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `#06–#07, #12`).**

1. **Exact Full Relative Rank Along $\mathrm{IMM}_{n, d}^{(q)}$ for ALL $q \in \mathbb{C}^\times$ (`[PROVED (unconditional)]` + Checks `#06, #12`):** *Let $w \in (\mathbb{Z} \setminus \{0\})^d$ be any balanced word with $\max_r |s_r| = B$, and set matrix width $n := M^B$. Applying LST's canonical word-projection $\pi_w$ (keeping at step $r$ only the buffer-transition entries of $U_r$ reading $X_r$ into/out of the unmatched $M$-ary buffer of length $|s_r|$) embeds the deformed word polynomial $P_w^{(q)} := \pi_w(\mathrm{IMM}_{n, d}^{(q)})$ identically into the top-degree component of the 5D Strip-1 fold (2.1). Every matched string $z \in \{0, \dots, M - 1\}^L$ traces a unique path $(0 = j_0(z), \dots, j_d(z) = 0)$ in $[n]^{d+1}$, whence*
   $$\boxed{\;M_w\bigl(P_w^{(q)}\bigr) = \operatorname{diag}\!\Bigl(q^{\mathrm{desc}(j(z))}\Bigr)_{z \in \{0,\dots,M-1\}^L}, \qquad \det M_w\bigl(P_w^{(q)}\bigr) = q^{E(w)} \quad\Bigl(E(w) := \sum_z \mathrm{desc}(j(z))\Bigr).\;} \tag{2.4}$$
   *Consequently, for **EVERY $q \in \mathbb{C}^\times$**, $\mathrm{relrk}_w(P_w^{(q)}) = \mathbf{1}$ (full rank $M^L$!), whereas at the monotone endpoint $q = 0$, only the unique all-zero path $z = 0^L$ has zero descents, collapsing $\operatorname{rank} M_w(P_w^{(0)}) = 1$ and $\mathrm{relrk}_w(P_w^{(0)}) = M^{-L}$!*

2. **Certified Symbolic Instances (`[PROVED (computer-assisted)]`, Checks `#06–#07, #12`, $M = 2$):**

| Word $w$ | Degree $d$ | Width $n = 2^B$ | Matrix $M_w$ | Symbolic $\det M_w(P_w^{(q)})$ | $\mathrm{relrk}_w(q \neq 0)$ | $q = 0$ Rank & $\mathrm{relrk}_w$ |
|---|---:|---:|---:|---|---:|---:|
| $(+2, -1, -1)$ *(non-uniform)* | $3$ | $4$ | $4 \times 4$ | **$q^4$** *(explicit Strip-1 fold Check `#12`!)* | **$1$** | $1 / 4 = 0.2500$ |
| $(+1, -1, +1, -1)$ *(uniform)* | $4$ | $2$ | $4 \times 4$ | **$q^4$** | **$1$** | $1 / 4 = 0.2500$ |
| $(+2, -1, +1, -2)$ *(non-uniform)* | $4$ | $4$ | $8 \times 8$ | **$q^{10}$** | **$1$** | $1 / 8 = 0.1250$ |
| $(+2, -1, -1, +2, -1, -1)$ *(LST 3-periodic)* | $6$ | $4$ | $16 \times 16$ | **$q^{32}$** | **$1$** | $1 / 16 = 0.0625$ |

3. **Exact Sub-Additivity, Kronecker Multiplicativity & Non-Uniform Imbalance Decay (`[PROVED (unconditional)]` + Check `#07`):** *For any set-multilinear $f = \prod_{r=1}^t f_r$ supported on disjoint blocks $\bigsqcup_{r=1}^t S_r = [d]$, $M_w(f) = \bigotimes_{r=1}^t M_{w|_{S_r}}(f_r)$ (up to row/column permutation), so*
   $$\mathrm{relrk}_w(f) = \prod_{r=1}^t \mathrm{relrk}_{w|_{S_r}}(f_r) \;\le\; M^{-\frac{1}{2}\sum_{r=1}^t |w(S_r)|} \qquad \Bigl(w(S_r) := \sum_{i \in S_r} w_i\Bigr). \tag{2.5}$$
   *Why non-uniform weights break constant-depth circuits (certified at $d = 6$, Check `#07`):* Under the $3$-factor degree-$2$ split $S_1 = \{1, 2\}, S_2 = \{3, 4\}, S_3 = \{5, 6\}$, the uniform word $w_U = (+1, -1, +1, -1, +1, -1)$ has $w_U(S_r) = (0, 0, 0) \implies \mathrm{relrk}_{w_U} \le 1$ (**zero decay**), whereas the non-uniform 3-periodic word $w_N = (+2, -1, -1, +2, -1, -1)$ forces imbalances $(+1, +1, -2)$, summing to $4$ and capping **every** such $3$-factor gate at $\mathrm{relrk}_{w_N} \le 2^{-4/2} = \mathbf{\frac{1}{4}}$ (explicitly realized by the $16 \times 16$ Kronecker product $A_1 \otimes A_2 \otimes A_3$ of exact rank $2 \cdot 2 \cdot 1 = 4$ in Check `#07`)! $\blacksquare$

---

### 2.3 Unconditional Super-Polynomial Constant-Depth Lower Bounds for 5D $\mathrm{IMM}_{n, d}^{(q)}$ & the $\Delta \to \log\log n$ Collapse Wall

**Theorem II.2 (Unconditional super-polynomial constant-depth lower bounds for 5D $\mathrm{IMM}_{n, d}^{(q)}$ for ALL $q \neq 0$, and exact $\Delta \to \log\log d$ collapse barrier; `[PROVED (unconditional)]` + `[CITED]` LST 2021/2025 + `[NULL]` + `[NUMERICAL]`, Check `#08`).**

1. **Unconditional Set-Multilinear & General Constant-Depth Lower Bounds for $\mathrm{IMM}_{n, d}^{(q)}$ (`[PROVED (unconditional)]` + `[CITED]` LST 2021, Thms. 1 & 2):** *Because every $q \in \mathbb{C}^\times$ achieves full relative rank $\mathrm{relrk}_w(P_w^{(q)}) = 1$ for every $B$-unbiased word $w$ of LST (2021) (Theorem II.1(1)), LST's inductive product-depth upper bound on $\mathrm{relrk}_w(C)$ transfers **verbatim** to our 5D deformed polynomial $\mathrm{IMM}_{n, d}^{(q)}$ for **EVERY $q \in \mathbb{C}^\times$** (over $\mathbb{C}$ or any field of characteristic $0$):*
   - *Set-multilinear formulas of product-depth $\Delta \ge 1$ ($d \le (\log n)/100$):*
     $$\boxed{\;\mathrm{size}_{\mathrm{sm},\,\Delta}\!\bigl(\mathrm{IMM}_{n, d}^{(q)}\bigr) \;\ge\; n^{\Omega\!\left(d^{1/(2^\Delta - 1)} / \Delta\right)} \qquad (\forall\, q \in \mathbb{C}^\times)!\;} \tag{2.6}$$
   - *General (non-set-multilinear!) algebraic circuits of product-depth $\Delta \ge 1$ (with $N = d n^2$ variables and $d = o(\log N)$, via LST's set-multilinearization reduction losing $d^{O(d)}$):*
     $$\boxed{\;\mathrm{size}_{\Delta}\!\bigl(\mathrm{IMM}_{n, d}^{(q)}\bigr) \;\ge\; N^{d^{\exp(-O(\Delta))}} \qquad (\forall\, q \in \mathbb{C}^\times)!\;} \tag{2.7}$$
     *In particular, for every constant product-depth $\Delta = O(1)$, $\mathrm{IMM}_{n, d}^{(q)}$ ($q \neq 0$) requires **unconditionally super-polynomial** circuit size!*

2. **Why LST (2021) Stops Exponentially Short of General $\mathrm{VP}$ (`[PROVED (unconditional)]` + `[NULL]` + Check `#08`):** *Two structural ceilings prevent (2.6)–(2.7) from reaching general $\mathrm{VP}$ (where depth is $\Delta = O(\log n)$):*
   - **(a) Doubly-Exponential Exponent Collapse (`[NULL]`):** *The exponent $d^{1/(2^\Delta - 1)} = \exp\bigl(\frac{\ln d}{2^\Delta - 1}\bigr)$ collapses to $O(1)$ the instant $2^\Delta = \Omega(\ln d)$, i.e. at*
     $$\Delta_{\mathrm{collapse}}(d) = \bigl\lceil \log_2(\ln d) \bigr\rceil = \Theta(\log\log d) \qquad \bigl(\text{for } d = \Theta(\log N):\;\; \Delta = \Theta(\log\log\log N)!\bigr), \tag{2.8}$$
     *exponentially below $\mathrm{VP}$'s $O(\log n)$ depth!*
   - **(b) Low-Degree Set-Multilinearization Overhead (`[NULL]`):** *Converting a general circuit to a set-multilinear formula costs $d^{O(d)}$, which stays sub-polynomial in $N$ ONLY when $d = o(\log N / \log\log N)$ (or $d \le (\log n)/100$); moreover, $\mathrm{IMM}_{n, d}$ ITSELF lies in $\mathrm{VP}$ (computed by a $\Delta = \lceil \log_2 d \rceil$ balanced binary-tree formula of size $O(d n^3)$), so NO lower bound proved for $\mathrm{IMM}_{n, d}$ can EVER separate $\mathrm{VP}$ from $\mathrm{VNP}$!*

#### Exact LST Exponent Decay Curve $d^{1/(2^\Delta - 1)}$ (Check `#08`)

| Product-Depth $\Delta$ | $2^\Delta - 1$ | $d = 64$ | $d = 1024$ | $d = 10^6$ | $d = 10^{12}$ | Regime (at $d = 10^6$) |
|---:|---:|---:|---:|---:|---:|---|
| $1$ ($\Sigma\Pi$) | $1$ | $64.0000$ | $1024.0000$ | $10^6$ | $10^{12}$ | Super-poly |
| $2$ ($\Sigma\Pi\Sigma\Pi$) | $3$ | $4.0000$ | $10.0794$ | $100.0000$ | $10000.0000$ | Super-poly |
| $3$ | $7$ | $1.8114$ | $2.6918$ | $7.1969$ | $51.7947$ | Super-poly |
| $4$ ($\Delta_{\mathrm{col}}$ for $10^6$) | $15$ | $1.3195$ | $1.5874$ | **$2.5119$** | $6.3096$ | Threshold ($< e$) |
| $5$ | $31$ | $1.1436$ | $1.2506$ | $1.5615$ | $2.4384$ | Collapsing $\to O(1)$ |
| $6$ | $63$ | $1.0682$ | $1.1163$ | $1.2452$ | $1.5505$ | Collapsing $\to O(1)$ |
| $8$ | $255$ | $1.0164$ | $1.0276$ | $1.0557$ | $1.1144$ | Trivial $O(1)$ |

---

## Part III (Front 3) — Non-Uniform Row-Bipartition Matrices $M_{P|N}$ & All-$n$ Shifted Laplace-Syzygy Separation

Can non-uniform word-weight matrices $M_w$ — adapted directly to the $n$ matrix rows $X_1, \dots, X_n$ of an $n \times n$ matrix polynomial $f \in \{\det_n, \mathrm{perm}_n, P_q, L_t, E_n\}$ — separate $\mathrm{perm}_n$ from $\det_n$? We answer this **exhaustively** for BOTH unshifted bipartition matrices $M_{P|N}(f)$ (where rows $= \prod_{i \in P} X_i$, cols $= \prod_{j \in N} X_j$) and **shifted / projected row-bipartition matrices**:
$$\operatorname{rank} M_{P|N}^{\mathrm{shift}, \ell}(f) := \dim_{\mathbb{F}} \operatorname{span}\bigl\{\mathbf{x}^{\alpha}\,\partial_{m_P} f : |\alpha| = \ell,\; m_P \in \prod_{i \in P} X_i\bigr\}, \tag{3.1}$$
$$\mathrm{PSP}_{P|N, \ell}(f) := \dim_{\mathbb{F}} \operatorname{span}\bigl\{\pi_{\mathrm{mult}}(\mathbf{x}^S\,\partial_{m_P} f) : |S| = \ell,\; m_P \in \prod_{i \in P} X_i\bigr\}. \tag{3.2}$$

### 3.1 Unshifted Row-Bipartition Classification & the $P_4(q)$ Interleaving-Cut Theorem

**Theorem III.1 (Exhaustive unshifted row-bipartition blindness for $\det_n$ vs. $\mathrm{perm}_n$, $E_n$ exact doubling, and the $P_4(q)$ interleaving-cut theorem; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `#09–#11`).**

1. **Complete Unshifted Blindness (`[PROVED (unconditional)]` + `[NULL]`):** *For EVERY $n \ge 2$ and EVERY nontrivial row bipartition $[n] = P \sqcup N$ ($|P| = k$, $1 \le k \le n - 1$, uniform OR non-uniform!),*
   $$\operatorname{rank} M_{P|N}(\det_n) = \operatorname{rank} M_{P|N}(\mathrm{perm}_n) = \binom{n}{k} \tag{3.3}$$
   *(since both decompose via Laplace expansion $\sum_{|S|=k} (\pm 1)\,\mathrm{sub}(X_{P, S})\,\mathrm{sub}(X_{N, \bar{S}})$ into $\binom{n}{k}$ column-disjoint rank-$1$ blocks!). Thus **unshifted row-bipartition matrices $M_{P|N}$ are 100% blind to $\det_n$ vs. $\mathrm{perm}_n$ across ALL $2^n - 2$ bipartitions**!*
2. **Exact Rank Doubling for $E_n$ and $L_n(t)$ ($t \notin \{0, 1\}$) (`[PROVED (unconditional)]` + Checks `#09, #11`):** *For every $n \ge 4$ and every interior row bipartition with $2 \le k \le n - 2$, every column-subset block $S \in \binom{[n]}{k}$ splits into even and odd sub-permutations on $X_{P, S}$ and $X_{N, \bar{S}}$, forming the $2 \times 2$ coupling matrix $\begin{pmatrix} 1 & 2t - 1 \\ 2t - 1 & 1 \end{pmatrix}$ of determinant $4t(1 - t) \neq 0$ (and $\begin{pmatrix} 1 & 0 \\ 0 & 1 \end{pmatrix}$ at $t = \frac{1}{2}$ for $E_n$!). Hence*
   $$\operatorname{rank} M_{P|N}(E_n) = \operatorname{rank} M_{P|N}(L_t) = \mathbf{2\binom{n}{k}} \qquad (\forall\, n \ge 4,\; 2 \le k \le n - 2,\; t \notin \{0, 1\}) \tag{3.4}$$
   *(certified across all $6$ $(2, 2)$ cuts at $n = 4$: $6 \to \mathbf{12}$, and at $n = 5$ on $(2, 3)$ and $(3, 2)$: $10 \to \mathbf{20}$!).*
3. **Exact Interleaving-Cut Theorem for $P_4(q)$ (`[PROVED (unconditional)]` + Check `#09`):** *Across all $14$ nontrivial bipartitions of $[4]$ and EVERY $q \in \mathbb{C} \setminus \{0, -1, +1\}$:*
   - *On all $8$ $(1, 3)$ and $(3, 1)$ cuts:* $\operatorname{rank} M_{P|N}(P_4(q)) = 4$.
   - *On all $4$ **non-interleaving** $(2, 2)$ cuts ($\{1, 2\}|\{3, 4\}$, $\{3, 4\}|\{1, 2\}$, $\{1, 4\}|\{2, 3\}$, $\{2, 3\}|\{1, 4\}$):* cross-inversions between $P$ and $N$ are independent of the internal order of the inner block, so every column-subset block has rank $1$, giving $\operatorname{rank} M_{P|N}(P_4(q)) = \mathbf{6}$.
   - *On the $2$ **interleaving** $(2, 2)$ cuts ($\{1, 3\}|\{2, 4\}$ and $\{2, 4\}|\{1, 3\}$):* the $2$ interleaving column subsets $S \in \{\{1, 3\}, \{2, 4\}\}$ produce the $2 \times 2$ block $\begin{pmatrix} 1 & q^3 \\ q^3 & q^4 \end{pmatrix}$ (up to $q$-shift) with exact determinant $-q^4(q - 1)(q + 1) \neq 0$, lifting the rank strictly to $\operatorname{rank} M_{\{1,3\}|\{2,4\}}(P_4(q)) = 4 \cdot 1 + 2 \cdot 2 = \mathbf{8}$! (Similarly at $n = 5$, Check `#11`: $P_5(2)$ stays at $10$ on contiguous $\{1, 2\}|\{3, 4, 5\}$ and jumps to $\mathbf{15}$ on interleaving $\{1, 3\}|\{2, 4, 5\}$!) $\blacksquare$

---

### 3.2 All-$n$ Exact Shifted Row-Bipartition Laplace-Syzygy Separation Theorem

Shifting by a **single degree** ($\ell = 1$) immediately breaks the unshifted $\det_n = \mathrm{perm}_n$ tie on **EVERY** $(k, n - k)$ row bipartition with $1 \le k \le n - 2$, obeying an exact closed-form all-$n$ law!

**Theorem III.2 (All-$n$ exact shifted row-bipartition Laplace-syzygy separation theorem; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `#09–#11`).**
*Let $n \ge 3$ and let $[n] = P \sqcup N$ be **ANY** row bipartition of size $|P| = k$, $|N| = n - k$ (uniform OR non-uniform!).*

1. **Universal All-$n$ Separation ($1 \le k \le n - 2$):** *Over any field of characteristic $\neq 2$, for EVERY $1 \le k \le n - 2$:*
   $$\boxed{\;\operatorname{rank} M_{P|N}^{\mathrm{shift}, 1}(\mathrm{perm}_n) = \mathrm{PSP}_{P|N, 1}(\mathrm{perm}_n) = n^2 \binom{n}{k},\;} \tag{3.5}$$
   $$\boxed{\;\operatorname{rank} M_{P|N}^{\mathrm{shift}, 1}(\det_n) = \mathrm{PSP}_{P|N, 1}(\det_n) = n^2 \binom{n}{k} - (n - k)\binom{n}{k - 1} \;<\; n^2 \binom{n}{k}.\;} \tag{3.6}$$
2. **Exact Degenerate Tie at $k = n - 1$ (`[PROVED (unconditional)]`):** *When $|P| = n - 1$ and $|N| = 1$ (say $N = \{n\}$), $\partial_{m_P} f$ spans the $n$ single variables $\{X_{n,1}, \dots, X_{n,n}\}$ for every full-support $f \in \{\det_n, \mathrm{perm}_n, P_q, L_t, E_n\}$, giving the exact universal tie:*
   $$\operatorname{rank} M_{P|N}^{\mathrm{shift}, 1}(f) = n(n^2 - n) + \binom{n + 1}{2} = n^3 - \frac{n(n - 1)}{2}, \qquad \mathrm{PSP}_{P|N, 1}(f) = n^3 - \frac{n(n + 1)}{2} \tag{3.7}$$
   *(explicitly: $24 / 21$ at $n = 3$; $58 / 54$ at $n = 4$; certified in Checks `#09–#10`).*
3. **Asymptotic Relative-Gap Ceiling (`[NULL]`):** *Although (3.5)–(3.6) cleanly separates $\mathrm{perm}_n$ from $\det_n$ for EVERY $n \ge 3$ and EVERY $1 \le k \le n - 2$, the relative separation ratio satisfies*
   $$\frac{\operatorname{rank} M_{P|N}^{\mathrm{shift}, 1}(\det_n)}{\operatorname{rank} M_{P|N}^{\mathrm{shift}, 1}(\mathrm{perm}_n)} = 1 - \frac{k(n - k)}{n^2(n - k + 1)} = 1 - O\!\left(\frac{1}{n}\right) \;\xrightarrow{\;n \to \infty\;}\; 1, \tag{3.8}$$
   *which cannot yield a super-polynomial lower bound against $\mathrm{VP}$ and lies strictly inside the ELSW (2018) / EGOW (2018) linear-rank barrier.*

*Proof of (1).* Let $B_S := \mathrm{perm}(X_{N, S})$ (resp. $D_S := \det(X_{N, S})$) for $S \in \binom{[n]}{n - k}$ be the $\binom{n}{k}$ linearly independent basis polynomials of $\operatorname{span}\{\partial_{m_P} f\}$, and consider any linear relation $\sum_{v \in [n]^2} \sum_{|S|=n-k} c_{v, S} X_v B_S = 0$ (resp. $D_S$).
- For $v = (i, j)$ with $i \in P$: row $i$ appears in no $B_S, D_S$, so matching the coefficient of $X_{ij}$ gives $\sum_S c_{(i,j), S} B_S = 0 \implies c_{(i,j), S} = 0$.
- For $v = (r, j)$ with $r \in N$: every monomial has unique doubled row $r$ and column multiset $T = S \cup \{j\}$. If $j \in S$, the squared variable $X_{r, j}^2$ multiplies $\mathrm{perm}(X_{N \setminus \{r\}, S \setminus \{j\}})$ (resp. $\det$), uniquely identifying $(r, j, S)$ and forcing $c_{(r, j), S} = 0$ (which also proves every linear relation is supported strictly on multilinear monomials, hence $\mathrm{PSP}_{P|N, 1} = \operatorname{rank} M_{P|N}^{\mathrm{shift}, 1}$ identically!).
- For $v = (r, j)$ with $j \notin S$: fix $r \in N$ and $T = S \cup \{j\} \in \binom{[n]}{n - k + 1}$ (there are $(n - k)\binom{n}{k - 1}$ such pairs $(r, T)$). For any two distinct $a, b \in T$ and any bijection $\pi : N \setminus \{r\} \to T \setminus \{a, b\}$, the multilinear monomial $X_{r, a} X_{r, b} \prod_{i \in N \setminus \{r\}} X_{i, \pi(i)}$ receives contributions ONLY from $(a, T \setminus \{a\})$ and $(b, T \setminus \{b\})$:
  - *For $\mathrm{perm}_n$:* both signs are $+1$, yielding $c_{(r, a), T \setminus \{a\}} + c_{(r, b), T \setminus \{b\}} = 0$ for all distinct $a, b \in T$. Since $|T| = n - k + 1 \ge 3$ ($k \le n - 2$), choosing three distinct $a, b, c \in T$ gives $2 c_{(r, a), T \setminus \{a\}} = 0 \implies c \equiv 0$, proving (3.5)!
  - *For $\det_n$:* swapping $a \leftrightarrow b$ flips the sign by $(-1)^{\operatorname{pos}_T(a) - \operatorname{pos}_T(b)}$, giving $c_{(r, a), T \setminus \{a\}} (-1)^{\operatorname{pos}_T(a)} = c_{(r, b), T \setminus \{b\}} (-1)^{\operatorname{pos}_T(b)}$, whose solution space in each $(r, T)$ block is **precisely $1$-dimensional** (spanned by the Laplace expansion $\sum_{j \in T} (-1)^{\operatorname{pos}_T(j)} X_{r, j} \det(X_{N, T \setminus \{j\}}) = 0$ of the repeated-row determinant!). Summing over all $(n - k)\binom{n}{k - 1}$ disjoint $(r, T)$ blocks proves exact equality in (3.6)! $\blacksquare$

#### Certified Exhaustive Row-Bipartition & Shifted-Bipartition Summary Table ($n = 3, 4, 5$, Checks `#09–#11`)

| Size & Row Bipartition $P \mid N$ | $\det_n$ (unsh / sh-1 / PSP-1) | $\mathrm{perm}_n$ (unsh / sh-1 / PSP-1) | $P_n(2)$ (unsh / sh-1 / PSP-1) | $E_n$ (unsh / sh-1 / PSP-1) | $L_n(2)$ (unsh / sh-1 / PSP-1) |
|---|---|---|---|---|---|
| $n = 3$: $(1, 2)\; \{1\} \mid \{2, 3\}$ | $3$ / **$25$** / $25$ | $3$ / **$27$** / $27$ | $3$ / $27$ / $27$ | $3$ / $27$ / **$21$** | $3$ / $27$ / $27$ |
| $n = 3$: $(2, 1)\; \{1, 2\} \mid \{3\}$ | $3$ / $24$ / $21$ | $3$ / $24$ / $21$ | $3$ / $24$ / $21$ | $3$ / $24$ / $21$ | $3$ / $24$ / $21$ |
| $n = 4$: $(1, 3)\; \{1\} \mid \{2, 3, 4\}$ | $4$ / **$61$** / $61$ | $4$ / **$64$** / $64$ | $4$ / $64$ / $64$ | $4$ / $64$ / $64$ | $4$ / $64$ / $64$ |
| $n = 4$: $(2, 2)\; \{1, 2\} \mid \{3, 4\}$ *(adj)* | $6$ / **$88$** / $88$ | $6$ / **$96$** / $96$ | $6$ / $96$ / $96$ | **$12$** / $168$ / $144$ | **$12$** / $168$ / $144$ |
| $n = 4$: $(2, 2)\; \{1, 4\} \mid \{2, 3\}$ *(non-int)* | $6$ / **$88$** / $88$ | $6$ / **$96$** / $96$ | **$6$** / $96$ / $96$ | **$12$** / $168$ / $144$ | **$12$** / $168$ / $144$ |
| $n = 4$: $(2, 2)\; \{1, 3\} \mid \{2, 4\}$ *(interl.)* | $6$ / **$88$** / $88$ | $6$ / **$96$** / $96$ | **$8$** / **$120$** / **$112$** | **$12$** / $168$ / $144$ | **$12$** / $168$ / $144$ |
| $n = 4$: $(3, 1)\; \{1, 2, 3\} \mid \{4\}$ | $4$ / $58$ / $54$ | $4$ / $58$ / $54$ | $4$ / $58$ / $54$ | $4$ / $58$ / $54$ | $4$ / $58$ / $54$ |
| $n = 5$: $(1, 4)\; \{1\} \mid \{2, 3, 4, 5\}$ | $5$ / **$121$** / $121$ | $5$ / **$125$** / $125$ | $5$ / $125$ / $125$ | $5$ / $125$ / $125$ | $5$ / $125$ / $125$ |
| $n = 5$: $(2, 3)\; \{1, 2\} \mid \{3, 4, 5\}$ *(adj)* | $10$ / **$235$** / $235$ | $10$ / **$250$** / $250$ | $10$ / $250$ / $250$ | **$20$** / $485$ / $485$ | **$20$** / $485$ / $485$ |
| $n = 5$: $(2, 3)\; \{1, 3\} \mid \{2, 4, 5\}$ *(interl.)* | $10$ / **$235$** / $235$ | $10$ / **$250$** / $250$ | **$15$** / **$370$** / **$365$** | **$20$** / $485$ / $485$ | **$20$** / $485$ / $485$ |
| $n = 5$: $(3, 2)\; \{1, 2, 3\} \mid \{4, 5\}$ *(adj)* | $10$ / **$230$** / $230$ | $10$ / **$250$** / $250$ | $10$ / $250$ / $250$ | **$20$** / $440$ / $400$ | **$20$** / $440$ / $400$ |

---

## Part IV (Front 4) — Four-Wall Algebraic Complexity Barrier Table & Minimum-Viable Algebraic Theorems (MVAT) for $\mathrm{VP} \neq \mathrm{VNP}$

Synthesizing Parts I–III of this paper with Agent 1's GCT/EGOW/Hessian/jet audit ([`vp_vnp_det_perm_5d_jets.md`](file:///D:/Math/operator_theory/theorems/vp_vnp_det_perm_5d_jets.md) Thm. III.3) yields the exact **Four-Wall Map of the $\mathrm{VP}$ vs. $\mathrm{VNP}$ Frontier**:

### 4.1 The Four-Wall Algebraic Complexity Barrier Table (`[PROVED (unconditional)]` + `[CITED]` + `[NULL]`)

| Wall | Formal Barrier & Literature | Exact Mathematical Ceiling | Status on 5D Deformations $P_q, L_t, \mathrm{IMM}^{(q)}$ | What Would Break This Wall? |
|---|---|---|---|---|
| **Wall 1 · Depth-4 $\det_n$ & ELSW Ceiling** | Tavenas (2015); GKKS (2013); KSS (2014); ELSW (2018) `[CITED]` | $\mathrm{size}_{\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}}(\det_n) \le n^{O(\sqrt{n})}$; $\Gamma_{k,\ell}^{\mathrm{hom}}(\det_n) = |\mathcal{L}_{k,\ell}(n)|$; shifted partials cannot separate $\mathrm{perm}_m$ from $\det_n$ | **Proved** $2^{\Omega(\sqrt{n})}$ uniformly for all $P_q$ ($q \neq 0$) & $L_t$ ($t \neq \frac{1}{2}$) (Thm. I.2), AND exact $\mathrm{PSP}$ / shifted-bipartition separation at finite $n = 3, 4, 5$ (Thms. I.1, III.2), yet strictly capped at $n^{O(\sqrt{n})}$ (`[NULL]`). | A complexity measure $\mu$ that is **asymmetrically small** on $\det_n$ ($\le n^{O(\sqrt{n})}$) yet **$n^{\omega(\sqrt{n})}$** on $\mathrm{perm}_n$ (MVAT-1). |
| **Wall 2 · LST Depth-Collapse & $\mathrm{IMM} \in \mathrm{VP}$** | Limaye–Srinivasan–Tavenas (2021/2025) `[CITED]` | Exponent $d^{1/(2^\Delta - 1)} \to O(1)$ at $\Delta = \lceil\log_2 \ln d\rceil = O(\log\log n)$; set-multilinearization requires $d = o(\log N)$; $\mathrm{IMM}_{n, d} \in \mathrm{VP}$ | **Proved** unconditional super-poly constant-depth lower bounds for 5D $\mathrm{IMM}_{n, d}^{(q)}$ ($\forall q \neq 0$, Thm. II.2), collapsing at $\Delta = 4$ for $d = 10^6$ (`[NULL]`). | Depth-escalation to $\Delta = \omega(\log\log n)$ on a $\mathrm{VNP}$-hard polynomial (e.g. $\mathrm{perm}_n$ / $P_q$), removing the $d = o(\log N)$ cap (MVAT-2). |
| **Wall 3 · EGOW Linear-Rank & Natural Proofs** | Efremenko–Garg–Oliveira–Wigderson (2018); GKKS (2017) / FSV (2018) `[CITED]` | Every linear rank method $\mu(f) = \operatorname{rank}(L(f))$ is capped at $O_d(n^{\lfloor d/2 \rfloor})$ ($6n$ for 3-tensors), and every Large constructive measure hits Algebraic Natural Proofs | Blocks Hessian ($\le \lceil n^2/2 \rceil$), 2-jet $\mathcal{B}_2$, Koszul flattening $T^{\wedge 1}$, unshifted/shifted partials $\Gamma_{k,\ell}$, $\mathrm{PSP}_{k,\ell}$, and $M_w$ from proving general $\mathrm{VP}$ lower bounds (`[NULL]`). | Non-rank / non-Large algebraic invariants (e.g., syzygy/Betti geometry, nonlinear coordinate-ring multiplicities, or $\mathfrak{g}_n$-equivariant invariants). |
| **Wall 4 · BIP GCT Occurrence Wall** | Bürgisser–Ikenmeyer–Panova (2019, *JAMS*) `[CITED]` | Pure occurrence obstructions ($\operatorname{mult}_{\det}(\lambda) = 0 < \operatorname{mult}_{\mathrm{perm}}(\lambda)$) **DO NOT EXIST** for $m \ge n^{25}$ | $\dim \mathfrak{g}_n(P_q)$ **strictly evades Natural Proofs' Largeness** ([`vp_vnp_det_perm_5d_jets.md`](file:///D:/Math/operator_theory/theorems/vp_vnp_det_perm_5d_jets.md) Thm. I.1, III.3), yet pure occurrence obstructions fail for $m \ge n^{25}$ (`[NULL]`). | Strict rectangular Kronecker multiplicity inequalities $\operatorname{mult}_{\mathrm{perm}}(\lambda) > \operatorname{mult}_{\det}(\lambda) > 0$. |

---

### 4.2 Minimum-Viable Algebraic Theorems (MVAT-1 & MVAT-2) for $\mathrm{VP} \neq \mathrm{VNP}$ (`[OPEN]`)

Every unconditional theorem proved in Parts I–III and Agent 1's companion paper falls cleanly on the near side of the Four Walls above. Pinpointing the exact threshold where a breakthrough would cross the chasm yields two sharply formulated **Minimum-Viable Algebraic Theorems** (neither of which is claimed proved here — both remain `[OPEN]`):

1. **MVAT-1 (Depth-4 Chasm Break — Non-Rank $\det_n$-Blind Separation; `[OPEN]`):**
   *Construct a subadditive complexity measure $\mu : \mathbb{C}[X_{11}, \dots, X_{nn}]_n \to \mathbb{R}_{\ge 0}$ (necessarily **NOT** a pure linear rank method and **NOT** bounded above by $\Gamma_{k,\ell}^{\mathrm{hom}}(\det_n)$, evading Walls 1 & 3) such that:*
   - *(i) Homogeneous Depth-4 Gate Upper Bound:* For every homogeneous $\Pi\Sigma\Pi^{[\sqrt{n}]}$ product gate $T = \prod_{j=1}^a Q_j$ ($\deg Q_j \le \sqrt{n}$, $\sum \deg Q_j = n$), $\mu(T) \le U(n)$;
   - *(ii) Super-Tavenas Ratio on $\mathrm{perm}_n$ (or on any 5D deformation $P_q$ with $q \in \mathbb{C} \setminus \{-1, 0\}$):*
     $$\frac{\mu(\mathrm{perm}_n)}{U(n)} \;=\; n^{\omega(\sqrt{n})} \qquad \Bigl(\text{equivalently, } \frac{\log \mu(\mathrm{perm}_n) - \log U(n)}{\sqrt{n}\log n} \;\xrightarrow{\;n \to \infty\;}\; +\infty\Bigr). \tag{4.1}$$
   *By Tavenas (2015 `[CITED]`), MVAT-1 IMMEDIATELY implies $\mathrm{perm}_n \notin \mathrm{VP}$ ($\mathrm{VP} \neq \mathrm{VNP}$), and automatically forces $\mu(\det_n) \le n^{O(\sqrt{n})} U(n) \ll \mu(\mathrm{perm}_n)$.*

2. **MVAT-2 (LST Depth-Escalation Beyond $\Delta = \omega(\log\log n)$ on a $\mathrm{VNP}$-Hard Target; `[OPEN]`):**
   *Overcome Wall 2's doubly-exponential decay AND the $\mathrm{IMM} \in \mathrm{VP}$ barrier simultaneously by:*
   - *(i) Escalating the inductive rank-decay step of LST (2021) from $d^{1/(2^\Delta - 1)}$ to an exponent staying $\omega(1)$ (or $d^{\Omega(1/\Delta)}$) at depth $\Delta = \omega(\log\log n)$ (for instance, replacing the binary factor-splitting recurrence $e_\Delta = \frac{e_{\Delta-1}}{2 e_{\Delta-1} + 1}$ with a linear recurrence), AND*
   - *(ii) Replacing $\mathrm{IMM}_{n, d} \in \mathrm{VP}$ with a $\mathrm{VNP}$-hard set-multilinear target (such as $\mathrm{perm}_n$ or $P_q$ with $d = n$, removing the $d = o(\log N)$ set-multilinearization ceiling — where by Theorem III.1–III.2, unshifted bipartitions are blind and shifted bipartitions must move beyond EGOW's linear-rank regime).*
   *Even achieving (i) alone for $\mathrm{IMM}_{n, d}$ up to $\Delta = o(\log n / \log\log n)$ would resolve the long-standing super-polynomial formula-size lower bound problem ($\mathrm{VF} \neq \mathrm{VBP}$ / $\mathrm{VP}$); achieving (i)+(ii) up to $\Delta = \Omega(\log n)$ (or combining depth-reduction to depth $4$ with MVAT-1) implies $\mathrm{VP} \neq \mathrm{VNP}$.*

---

## Summary of Open Problems (`[OPEN]`)

1. **MVAT-1 (Depth-4 Chasm Break):** Proving an $n^{\omega(\sqrt{n})}$ homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ lower bound for $\mathrm{perm}_n$ (or any $P_q$ with $q \notin \{-1, 0\}$) via a non-rank, non-ELSW invariant separating $\mathrm{perm}_n$ from $\det_n$ (immediately implies $\mathrm{VP} \neq \mathrm{VNP}$).
2. **MVAT-2 (LST Depth-Escalation):** Extending LST's non-uniform word-weight paradigm beyond $\Delta = O(\log\log n)$ and beyond $d = o(\log N)$ without colliding with EGOW's linear-rank ceiling.
3. **Exact Codimension-$1$ Syzygy of $\mathrm{PSP}_{2, 2}^{\mathrm{hom}}(\mathrm{perm}_4) = 1811 < 1812$:** Theorem I.1 discovered that at $n = 4, k = 2, \ell = 2$, $P_4(2), E_4, L_4(2)$ saturate all $1812$ reachable degree-$4$ multilinear monomials while $\mathrm{perm}_4$ has an exact **$1$-dimensional syzygy** ($1811/1812$). Characterizing this unique multilinear syzygy of $\mathrm{perm}_n$ for general $n \ge 4$ is an intriguing finite-combinatorial open question.
4. **All-$n$ Interleaving-Cut Formula for $P_n(q)$:** Theorem III.1 proved $\operatorname{rank} M_{\{1,3\}|\{2,4\}}(P_4(q)) = 8$ ($q \notin \{0, \pm 1\}$) and computed $15$ for $P_5(2)$ on $\{1, 3\}|\{2, 4, 5\}$; deriving the exact closed-form bipartition rank $\operatorname{rank} M_{P|N}(P_n(q))$ as a function of the run-structure of $P \subseteq [n]$ for all $n \ge 4$ remains open.
