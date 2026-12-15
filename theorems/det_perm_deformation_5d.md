# Continuous 5D $(s = -1)$ Deformation Between $\det_n$ and $\mathrm{perm}_n$: Exact Lie-Stabilizer Phase Transitions, Eisenstein Revival, Monotone Cone Separation & a Four-Barrier Complexity Audit

> *Companion files:* [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) (Method A matrix-rank encodings & truncated Hausdorff Hankel PSD cone), [`quintic_inverses_5d.md`](file:///D:/Math/operator_theory/theorems/quintic_inverses_5d.md) ($S_5/A_5$ Galois–monodromy barrier-evading impossibility), [`algebra_interpolation.md`](file:///D:/Math/operator_theory/theorems/algebra_interpolation.md) ($q = \frac{1}{2}$ $\mathbb{H} \leadsto \mathbb{O}$ division-algebra phase transition), [`measured_growth_6d.md`](file:///D:/Math/operator_theory/theorems/measured_growth_6d.md) (3-tier measured growth ruler), and [`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) ($\Psi^{(m)}_{1,q}$ convergence threshold $q_{\max}$).  
> *Verification script:* [`verify_det_perm_deformation_5d.py`](file:///D:/Math/operator_theory/scratch/verify_det_perm_deformation_5d.py) (**15/15 exact symbolic `SymPy` checks passing in $14.18\,\mathrm{s}$** under a strict 4-CPU-thread cap; exit code `0`).

**Date:** 2026-12-13  
**Status:** Complete algebraic, representation-theoretic, monotone-complexity, and complexity-barrier investigation of continuous deformations connecting $\det_n(X)$ and $\mathrm{perm}_n(X)$ inside the 5D $(s = -1)$ hyperoperation framework.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED]`** | Complete, self-contained algebraic or combinatorial proof in this document (with named external theorems explicitly marked `[CITED]`). |
| **`[PROVED (computer-assisted)]`** | Proof relies on an exact symbolic `SymPy` computation over $\mathbb{Q}$, $\mathbb{Q}(q)$, $\mathbb{Q}(\sqrt{-3})$, or $\mathbb{F}_p$ verified in [`verify_det_perm_deformation_5d.py`](file:///D:/Math/operator_theory/scratch/verify_det_perm_deformation_5d.py). |
| **`[CITED]`** | Standard published theorem (Pólya 1913, Frobenius 1897, Marcus–May 1962, Baker–Gill–Solovay 1975, Jerrum–Snir 1982, Razborov 1987, Smolensky 1987, Nisan 1991, Razborov–Rudich 1997, Mignon–Ressayre 2004, Aaronson–Wigderson 2009, Grenet 2011, Alper–Bogart–Velasco 2017, Grochow–Kumar–Saks–Saraf 2017, Forbes–Shpilka–Volk 2018, Bürgisser–Ikenmeyer–Panova 2019). |
| **`[NUMERICAL]`** | High-precision numerical verification (none required here; all computations are exact algebraic/rational). |
| **`[NULL]`** | Proved obstruction, complexity barrier hit, or sharpness boundary blocking a naive separation attempt. |
| **`[OPEN]`** | Open mathematical problem sharply isolated by this investigation. |

---

## Executive Summary & Master Theorem Index

Inside our 5D/6D hyperoperation geometry ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md)), the slice $s = -1$ is the unique polynomial gateway, governed by the zero-centered binary fold $u \oplus_\lambda v := A_{-1,\lambda}^{\mathrm{zero}}(u, v) = u + v + \lambda u v$. Here we continuously deform the determinant $\det_n(X)$ ($q = 0$) into the permanent $\mathrm{perm}_n(X)$ ($q = 1$) via the signed weight $\alpha(q) := 2q - 1 \in [-1, 1]$ along two canonical families—the **Hecke / inversion-weight $q$-determinant** $P_n^{(q)}(X)$ and the **linear parity-weight pencil** $D_n^{(q)}(X) = (1 - q)\det_n(X) + q\,\mathrm{perm}_n(X)$—proving exact complexity phase transitions, discovering an unexpected **complex Eisenstein DFT revival** of $\det_3$ at $q_\pm = \frac{3 \pm i\sqrt{3}}{4}$, establishing unconditional exponential monotone ABP lower bounds, and executing an **honest, rigorous audit** of our entire 5D toolkit against the four major barriers of complexity theory.

| Part & Theorem | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **$q$-Deformed Exterior Algebra $\Lambda_{\alpha(q)}(\mathbb{C}^n)$, $q$-Jordan–Wigner ABP & $s = -1$ Fold** | `[PROVED]` + `[PROVED (computer-assisted)]` | $\Lambda_{2q-1}(\mathbb{C}^n)$ is a flat $2^n$-dim associative deformation for ALL $q \in \mathbb{C}$ (faithful $2^n \times 2^n$ representation $E_k = I_2^{\otimes(k-1)}\otimes \sigma_+ \otimes Z_\alpha^{\otimes(n-k)}$ even at $\alpha = 0$), with $[A_{-1,\lambda}^{\mathrm{zero}}(u_1,\dots,u_n)]_{1,2^n} = \lambda^{n-1} P_n^{(q)}(X)$. Gaussian elimination fails instantaneously off $q = 0$ via $(e_1 + e_2)^2 = 2q\,e_1 \wedge_q e_2$. |
| **I · Thm. I.2** | **Isolated $\det_n$ Lie-Stabilizer Spike (All $n \ge 2$), Complete Complex $n = 3$ Classification & Eisenstein DFT Revival** | `[PROVED]` + `[PROVED (computer-assisted)]` | For EVERY $n \ge 2$: $\dim \mathfrak{g}_{\mathrm{LR}} = 2n^2 - 1$ at $q = 0$ and **$2n - 1$ for ALL $q \in \mathbb{C} \setminus \{0\}$**. At $n = 2$, $\mathrm{dc} = 2$ universally ($\dim \mathfrak{g}_{\mathrm{full}} = 6$, $9$ at $q = \frac{1}{2}$). At $n = 3$: $P_3^{(q)}$ has $\dim \mathfrak{g}_{\mathrm{full}} = 16$ ($q=0$), $56$ ($q=\frac{1}{2}$), $4$ (all other $q \in \mathbb{C}$); **$D_3^{(q)}$ revives $\det_3$ ($\dim \mathfrak{g}_{\mathrm{full}} = 16, \mathrm{dc} = 3$) at the exact Eisenstein triad $q \in \{0, \frac{3\pm i\sqrt{3}}{4}\}$** ($\alpha^3 = -1$) via the $3 \times 3$ DFT Hadamard scaling $\Omega_3^{\pm 1} \circ X$, jumps to $\dim = 6$ at $q = \frac{1}{2}$ ($E_3$), and is $4$ elsewhere. For all $n \ge 4$, generalized Pólya kills every Hadamard revival off $q = 0$. |
| **I · Thm. I.3** | **Exact Universal Mignon–Ressayre Hessian Identities, Grenet $7 \times 7$ Constructions & PD/Nisan Rank Jumps** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` | Two single zero-spurious-root identities certify $n = 3$ across ALL $q \in \mathbb{C}$: $\det H_{P_3^{(q)}}(X_{\mathrm{MR}}^{(P_3)}) = -128\,q^4(2q-1)^{13}$ and $\det H_{D_3^{(q)}}(X_{\mathrm{MR}}) = -128\,q^3(4q^2-6q+3)^3 = -16(\alpha^3 + 1)^3$, proving **$5 \le \mathrm{dc} \le 7$ everywhere outside $\{0, \frac{1}{2}\}$ (for $P_3^{(q)}$) and outside the Eisenstein triad (for $D_3^{(q)}$)**, paired with explicit $7 \times 7$ Grenet matrices for BOTH families. At $n = 4$: $\mathrm{dc} \ge 8$ ($\operatorname{rank} H = 16$ vs $8$), $\dim \partial^2 P_4^{(q)}$ jumps $36 \to 40$ interior, and both $\dim \partial^2 D_4^{(q)}$ ($36 \to 72$) and Nisan $R_2(D_4^{(q)})$ ($6 \to 12$) **double** on $\mathbb{C} \setminus \{0, 1\}$. |
| **I · Thm. I.4** | **$q = \frac{1}{2}$ Monotonicity Phase Transition, Hausdorff Hankel PSD Separation & Exponential Monotone ABP Lower Bounds** | `[PROVED]` + `[CITED]` | Exact positive-orthant transition at $q = \frac{1}{2}$ (parallel to `algebra_interpolation.md` Thm. 2.4). $\det_n((x-1)I_n + J_n)$ violates truncated Hausdorff Hankel PSD for every $n \ge 2$, while $\mathrm{perm}_n$ positive rank-1 mixtures lie strictly inside the PSD cone. Unconditional self-contained monotone ABP bounds: size $\ge 2^n$ for $P_n^{(q)}, D_n^{(q)}$ on $q \in (\frac{1}{2}, 1]$, and **size $\ge 2^{n+1} - 2n - 2$ for the alternating midpoint $E_n = D_n^{(1/2)}$ ($n \ge 4$)**—strictly harder in monotone ABPs than $\mathrm{perm}_n$! |
| **II · Thm. II.1** | **Four-Barrier Complexity Audit of All 5D Invariants** | `[PROVED]` + `[CITED]` + `[NULL]` | Audits every 5D tool against **Relativization** (BGS 1975), **Natural Proofs** (RR 1997 / algebraic GKSS–FSV), **Algebrization** (AW 2009), and **GCT Occurrence Obstructions** (BIP 2019). Proves PD/Nisan/Hessian/Hankel ranks and $\Psi^{(m)}_{1,q}$ $q_{\max}$ are `[NULL]` for general $\mathrm{VP}/\mathrm{P/poly}$ separation, while proving via an explicit generic cubic ($\dim \mathfrak{g}_{\mathrm{full}}(f_{\mathrm{gen}}) = 0$) that **$\dim \mathfrak{g}_{\mathrm{full}} > 0$ evades Natural Proofs' Largeness** (yet still faces BIP's multiplicity barrier `[OPEN]`). |
| **II · Thm. II.2** | **Three Barrier-Free Regimes Where 5D Tools Yield Unconditional Lower Bounds** | `[PROVED]` + `[CITED]` | (1) Monotone ABPs / positive Hankel cone ($\Omega(2^n)$ vs $O(n^3)$); (2) $\mathrm{AC}^0[p]$ via $s = -1$ Boolean gates $A_{-1,-1}^{\mathrm{zero}} = \mathrm{OR}_n$ and $A_{-1,-2}^{\mathrm{zero}} = \mathrm{XOR}_n$ ($\mathbb{F}_2$-deg $1$ vs full $\mathbb{F}_3$-deg $n$, linking directly to Razborov–Smolensky); (3) Solvable radical-elementary impossibility (`quintic_inverses_5d.md` $S_5/A_5$ paradigm) contrasted cleanly with Lie-stabilizer collapse. |

---

## Standing Notation and Continuous Deformation Families

Let $X = (X_{ij})_{1 \le i,j \le n}$ be an $n \times n$ matrix of commuting indeterminates over $\mathbb{C}$, and let $S_n$ be the symmetric group on $[n] = \{1, \dots, n\}$ with alternating subgroup $A_n \le S_n$. For $\sigma \in S_n$, denote its Coxeter inversion number by
$$\mathrm{inv}(\sigma) := \bigl|\{(i, j) : 1 \le i < j \le n,\; \sigma(i) > \sigma(j)\}\bigr|, \qquad \operatorname{sgn}(\sigma) = (-1)^{\mathrm{inv}(\sigma)}.$$
Introduce the linear sign-interpolation coordinate $\alpha(q) := 2q - 1$ for $q \in \mathbb{C}$ (so $q \in [0, 1]$ maps monotonically onto $\alpha \in [-1, 1]$, with $q = 0 \mapsto \alpha = -1$, $q = \frac{1}{2} \mapsto \alpha = 0$, $q = 1 \mapsto \alpha = +1$), and define the **even (alternating)** and **odd** permutation sums:
$$E_n(X) := \sum_{\sigma \in A_n} \prod_{i=1}^n X_{i, \sigma(i)}, \qquad O_n(X) := \sum_{\sigma \in S_n \setminus A_n} \prod_{i=1}^n X_{i, \sigma(i)},$$
so that $\det_n(X) = E_n(X) - O_n(X)$ and $\mathrm{perm}_n(X) = E_n(X) + O_n(X)$. We study two canonical continuous $q$-deformations connecting $\det_n$ ($q = 0$) to $\mathrm{perm}_n$ ($q = 1$):

1. **Inversion-weight / Hecke $q$-determinant:**
   $$P_n^{(q)}(X) := \sum_{\sigma \in S_n} \alpha(q)^{\mathrm{inv}(\sigma)} \prod_{i=1}^n X_{i, \sigma(i)} = \sum_{\sigma \in S_n} (2q - 1)^{\mathrm{inv}(\sigma)} \prod_{i=1}^n X_{i, \sigma(i)}, \tag{0.1}$$
   with convention $0^0 = 1$, satisfying $P_n^{(0)} = \det_n$, $P_n^{(1/2)}(X) = \prod_{i=1}^n X_{ii}$ (pure diagonal monomial!), and $P_n^{(1)} = \mathrm{perm}_n$.
2. **Parity-weight / linear pencil $q$-permanent:**
   $$D_n^{(q)}(X) := \sum_{\sigma \in S_n} (2q - 1)^{\mathbf{1}[\sigma \text{ odd}]} \prod_{i=1}^n X_{i, \sigma(i)} = E_n(X) + (2q - 1)O_n(X) = (1 - q)\det_n(X) + q\,\mathrm{perm}_n(X), \tag{0.2}$$
   satisfying $D_n^{(0)} = \det_n$, $D_n^{(1/2)} = E_n = \frac{1}{2}(\det_n + \mathrm{perm}_n)$ (the pure alternating permanent!), and $D_n^{(1)} = \mathrm{perm}_n$.

For any homogeneous polynomial $f \in \mathbb{C}[X_{11}, \dots, X_{nn}]_n$:
- Its **determinantal complexity** $\mathrm{dc}(f)$ is the smallest integer $m \ge 1$ for which there exists an $m \times m$ matrix $L(X) = A_0 + L_1(X)$ of affine-linear forms in $X$ with $\det_m(L(X)) = f(X)$.
- Its **left–right infinitesimal symmetry Lie algebra** in $\mathfrak{gl}_n(\mathbb{C}) \oplus \mathfrak{gl}_n(\mathbb{C})$ is
  $$\mathfrak{g}_{\mathrm{LR}}(f) := \left\{(A, B) \in \mathfrak{gl}_n(\mathbb{C}) \oplus \mathfrak{gl}_n(\mathbb{C}) : \sum_{i,j=1}^n (AX + XB)_{ij}\,\frac{\partial f}{\partial X_{ij}} \equiv 0\right\}, \tag{0.3}$$
  which always contains the $1$-dimensional trivial kernel $\mathcal{K}_{\mathrm{triv}} := \{(cI_n, -cI_n) : c \in \mathbb{C}\}$ of the representation $\mathfrak{gl}_n \oplus \mathfrak{gl}_n \to \mathfrak{gl}_{n^2}$.
- Its **full infinitesimal symmetry Lie algebra** in $\mathfrak{gl}_{n^2}(\mathbb{C})$ is
  $$\mathfrak{g}_{\mathrm{full}}(f) := \left\{M \in \mathfrak{gl}_{n^2}(\mathbb{C}) : \sum_{i,j,k,\ell=1}^n M_{(i,j),(k,\ell)}\,X_{k,\ell}\,\frac{\partial f}{\partial X_{ij}} \equiv 0\right\}, \tag{0.4}$$
  so $\mathfrak{g}_{\mathrm{LR}}(f) / \mathcal{K}_{\mathrm{triv}} \hookrightarrow \mathfrak{g}_{\mathrm{full}}(f)$ canonically.

---

## Part I — Continuous 5D $q$-Deformations, Exact Complexity Phase Transitions & Monotone Cone Separation

### 1.1 The $q$-Deformed Exterior Algebra $\Lambda_{\alpha(q)}(\mathbb{C}^n)$, $q$-Jordan–Wigner Realization & $s = -1$ Fold

Recall from [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) §0 and §2.2 that over any associative unital $\mathbb{C}$-algebra $\mathcal{A}$, the zero-centered $s = -1$ Strip-1 operation $u \oplus_\lambda v := A_{-1,\lambda}^{\mathrm{zero}}(u, v) = u + v + \lambda u v$ ($\lambda \in \mathbb{C}^\times$) is associative and satisfies $1 + \lambda A_{-1,\lambda}^{\mathrm{zero}}(u_1, \dots, u_n) = \prod_{i=1}^n (1 + \lambda u_i)$.

For every $q \in \mathbb{C}$ ($\alpha = 2q - 1$), define the **$q$-deformed exterior (Grassmann) algebra** $\Lambda_{\alpha(q)}(\mathbb{C}^n)$ as the unital associative $\mathbb{C}$-algebra generated by $e_1, \dots, e_n$ with product $\wedge_q$ subject to the relations
$$e_i \wedge_q e_i = 0 \quad (1 \le i \le n), \qquad e_j \wedge_q e_i = \alpha(q)\, e_i \wedge_q e_j = (2q - 1)\, e_i \wedge_q e_j \quad (1 \le i < j \le n). \tag{1.1}$$

**Theorem I.1 ($q$-Deformed exterior algebra, faithful $q$-Jordan–Wigner representation, $s = -1$ fold & Gaussian-elimination obstruction; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*For every $n \ge 2$ and every $q \in \mathbb{C}$ ($\alpha = 2q - 1$):*
1. **Flat $2^n$-dimensional PBW deformation (`[PROVED]`):** *The algebra $\Lambda_{\alpha(q)}(\mathbb{C}^n)$ has exact dimension $2^n$ for EVERY $q \in \mathbb{C}$ (including the degenerate midpoint $q = \frac{1}{2}$, $\alpha = 0$), with canonical PBW basis $\{e_I := e_{i_1} \wedge_q \cdots \wedge_q e_{i_k} : I = \{i_1 < \dots < i_k\} \subseteq [n]\}$.*
2. **Faithful $2^n \times 2^n$ $q$-Jordan–Wigner matrix representation (`[PROVED]` + verified for $n = 2, 3, 4$):** *Setting $\sigma_+ := \begin{pmatrix} 0 & 1 \\ 0 & 0 \end{pmatrix}$ and $Z_\alpha := \begin{pmatrix} 1 & 0 \\ 0 & \alpha \end{pmatrix}$, the $2^n \times 2^n$ matrices*
   $$E_k := I_2^{\otimes (k - 1)} \otimes \sigma_+ \otimes Z_\alpha^{\otimes (n - k)} \in M_{2^n}(\mathbb{C}[q]) \qquad (k = 1, \dots, n) \tag{1.2}$$
   *define an exact faithful representation $\rho_q : \Lambda_{\alpha(q)}(\mathbb{C}^n) \hookrightarrow M_{2^n}(\mathbb{C})$ for EVERY $q \in \mathbb{C}$ (including $\alpha = 0$, where the first row of $\rho_q(e_I)$ has a single $+1$ at column $\sum_{r \in I} 2^{n-r}$).*
3. **Exact wedge-product & $s = -1$ Strip-1 fold realization of $P_n^{(q)}(X)$ (`[PROVED]` + verified for $n = 2, 3, 4$):** *Putting $u_i := \sum_{j=1}^n X_{ij} e_j \in \Lambda_{\alpha(q)}^1(\mathbb{C}^n)$ (and $U_i := \rho_q(u_i) \in M_{2^n}(\mathbb{C}[X, q])$), for EVERY $q \in \mathbb{C}$ and EVERY $\lambda \in \mathbb{C}^\times$:*
   $$\bigwedge_{q,\, i=1}^n \left(\sum_{j=1}^n X_{ij} e_j\right) = P_n^{(q)}(X)\; e_1 \wedge_q e_2 \wedge_q \cdots \wedge_q e_n, \tag{1.3}$$
   $$\Bigl[A_{-1,\lambda}^{\mathrm{zero}}\bigl(U_1, \dots, U_n\bigr)\Bigr]_{1,\, 2^n} = \lambda^{n-1}\,\Bigl[\prod_{i=1}^n U_i\Bigr]_{1,\, 2^n} = \lambda^{n-1}\,P_n^{(q)}(X). \tag{1.4}$$
4. **Exact algebraic obstruction to Gaussian elimination off $q = 0$ (`[PROVED]`):** *For all $1 \le i < j \le n$,*
   $$(e_i + e_j) \wedge_q (e_i + e_j) = \bigl(1 + \alpha(q)\bigr)\,e_i \wedge_q e_j = 2q\,e_i \wedge_q e_j. \tag{1.5}$$
   *Consequently, the defining ideal of $\Lambda_{\alpha(q)}(\mathbb{C}^n)$ is $\mathrm{GL}_n(\mathbb{C})$-invariant (equivalently, elementary row/column operations $u_i \mapsto u_i + c u_k$ preserve the top wedge product and permit Gaussian elimination) **if and only if $q = 0$** ($\det_n$).*

*Proof.*
(1) Apply Bergman's Diamond Lemma to the terminating rewrite system $e_j e_i \to \alpha e_i e_j$ ($j > i$) and $e_i^2 \to 0$ (ordered by degree and inversion count). There are four overlap ambiguities:
- $e_k e_j e_i$ ($k > j > i$): $(e_k e_j)e_i \to \alpha e_j e_k e_i \to \alpha^2 e_j e_i e_k \to \alpha^3 e_i e_j e_k$ matches $e_k(e_j e_i) \to \alpha e_k e_i e_j \to \alpha^2 e_i e_k e_j \to \alpha^3 e_i e_j e_k$ identically for all $\alpha \in \mathbb{C}$;
- $e_j e_j e_i$ ($j > i$): $(e_j^2)e_i \to 0$ matches $e_j(e_j e_i) \to \alpha e_j e_i e_j \to \alpha^2 e_i e_j^2 \to 0$;
- $e_j e_i e_i$ ($j > i$): $(e_j e_i)e_i \to \alpha e_i e_j e_i \to \alpha^2 e_i^2 e_j \to 0$ matches $e_j(e_i^2) \to 0$;
- $e_i e_i e_i$: both reductions give $0$.
Thus all overlaps resolve for every $\alpha \in \mathbb{C}$, so the irreducible words $\{e_I : I \subseteq [n]\}$ form a basis of dimension $2^n$.

(2) Clearly $E_k^2 = 0$ since $\sigma_+^2 = 0$. For $1 \le i < j \le n$, slot $j$ of $E_i E_j$ is $Z_\alpha \sigma_+ = \sigma_+$ whereas slot $j$ of $E_j E_i$ is $\sigma_+ Z_\alpha = \alpha \sigma_+$ (all other slots agree), proving $E_j E_i = \alpha E_i E_j$. Acting on the vacuum basis vector $v_\varnothing = |0\cdots 0\rangle$ (index $1$), $Z_\alpha |0\rangle = |0\rangle$ independently of $\alpha$, so row $1$ of $E_{i_1}\cdots E_{i_k}$ ($i_1 < \dots < i_k$) has a single nonzero entry equal to $+1$ at the binary index $1 + \sum_{r=1}^k 2^{n - i_r}$ (all $2^n$ distinct!). Thus the $2^n$ matrices $\rho_q(e_I)$ are linearly independent for EVERY $q \in \mathbb{C}$ (including $\alpha = 0$), proving faithfulness.

(3) Expanding $\prod_{i=1}^n (\sum_{j=1}^n X_{ij} e_j) = \sum_{\tau : [n] \to [n]} (\prod_i X_{i, \tau(i)}) e_{\tau(1)}\cdots e_{\tau(n)}$: if $\tau$ is not bijective, pick a repeated value $a = \tau(r) = \tau(s)$ ($r < s$) with minimal gap $s - r$; sorting the intervening indices brings the two copies of $e_a$ adjacent (multiplying by a nonnegative power of $\alpha$), where $e_a^2 = 0$ annihilates the word for ALL $\alpha \in \mathbb{C}$ (including $\alpha = 0$). If $\tau \in S_n$ is a permutation, bubble-sorting $(\tau(1), \dots, \tau(n))$ into $(1, \dots, n)$ performs exactly $\mathrm{inv}(\tau)$ adjacent swaps $e_j e_i \to \alpha e_i e_j$ ($j > i$), proving (1.3). For (1.4), $1 + \lambda A_{-1,\lambda}^{\mathrm{zero}}(U_1, \dots, U_n) = \prod_{i=1}^n (I + \lambda U_i)$; since each $U_i$ increases Hamming weight by exactly $1$, only the degree-$n$ product $\lambda^n U_1 \cdots U_n$ maps $|0\cdots 0\rangle$ to $|1\cdots 1\rangle$ (entry $(1, 2^n)$), giving $\lambda^{n-1} P_n^{(q)}(X)$ after dividing by $\lambda$.

(4) Expanding $(e_i + e_j)^2 = e_i^2 + e_i e_j + e_j e_i + e_j^2 = (1 + \alpha(q)) e_i e_j = 2q\, e_i e_j$ proves (1.5). For $q = 0$, $\Lambda_{-1}(\mathbb{C}^n) = \Lambda(\mathbb{C}^n)$ is $\mathrm{GL}_n$-equivariant; for $q \neq 0$, the linear change $e_1 \mapsto e_1 + e_2$ does not preserve $e_1^2 = 0$. $\blacksquare$

*(Symbolically verified for $n = 2, 3, 4$ in `verify_det_perm_deformation_5d.py`, Checks #01–#02.)*

---

### 1.2 Isolated Symmetry Spike at $\det_n$, Exact Complex Classification & the Eisenstein DFT Revival

**Theorem I.2 (General-$n$ left–right Lie-stabilizer collapse, $n = 2$ universality, complete complex $n = 3$ classification, Eisenstein DFT revival & generalized Pólya obstruction; `[PROVED]` + `[PROVED (computer-assisted)]`).**

1. **Universal isolated $\det_n$ spike in $\mathfrak{g}_{\mathrm{LR}}$ for ALL $n \ge 2$ (`[PROVED]` + verified for $n = 2, 3, 4$):** *For EVERY integer $n \ge 2$ and EVERY complex parameter $q \in \mathbb{C}$, BOTH continuous deformations $P_n^{(q)}$ and $D_n^{(q)}$ obey the exact codimension-1 symmetry collapse:*
   $$\dim_{\mathbb{C}} \mathfrak{g}_{\mathrm{LR}}\bigl(P_n^{(q)}\bigr) = \dim_{\mathbb{C}} \mathfrak{g}_{\mathrm{LR}}\bigl(D_n^{(q)}\bigr) = \begin{cases} 2n^2 - 1, & q = 0 \;\;(\det_n:\;\; \mathfrak{sl}_n \oplus \mathfrak{sl}_n \oplus \mathbb{C} \oplus \mathcal{K}_{\mathrm{triv}}), \\[4pt] 2n - 1, & q \in \mathbb{C} \setminus \{0\} \;\;(\text{diagonal tori } \operatorname{Tr}(A + B) = 0 \text{ ONLY!}). \end{cases} \tag{1.6}$$
2. **$n = 2$ Universality (`[PROVED]` + `[PROVED (computer-assisted)]`):** *At $n = 2$, $P_2^{(q)}(X) = D_2^{(q)}(X) = X_{11}X_{22} + (2q - 1)X_{12}X_{21} = \det\begin{pmatrix} X_{11} & -(2q-1)X_{12} \\ X_{21} & X_{22} \end{pmatrix}$ has **determinantal complexity $\mathrm{dc} = 2$ for EVERY $q \in \mathbb{C}$**, with full $\mathfrak{gl}_4$-stabilizer*
   $$\dim_{\mathbb{C}} \mathfrak{g}_{\mathrm{full}}\bigl(P_2^{(q)}\bigr) = \begin{cases} 6 \;\;(\mathfrak{so}_4(\mathbb{C})), & q \in \mathbb{C} \setminus \{\tfrac{1}{2}\}, \\ 9 \;\;(\text{degenerate rank-}2\text{ monomial } X_{11}X_{22}), & q = \tfrac{1}{2}. \end{cases} \tag{1.7}$$
3. **Complete exhaustive complex classification of $\mathfrak{g}_{\mathrm{full}}$ at $n = 3$ (`[PROVED (computer-assisted)]`):** *Across the ENTIRE complex plane $q \in \mathbb{C}$, with no omitted exceptions:*
   - *(Hecke family $P_3^{(q)}$, certified by exact $77 \times 77$ minor determinant $4096\,q^{12}(2q - 1)^{133}$):*
     $$\dim_{\mathbb{C}} \mathfrak{g}_{\mathrm{full}}\bigl(P_3^{(q)}\bigr) = \begin{cases} 16 & (\mathfrak{sl}_3 \oplus \mathfrak{sl}_3),\quad q = 0 \;\;(\det_3), \\ 56 & (6\cdot 9 + 2),\quad q = \tfrac{1}{2} \;\;(X_{11}X_{22}X_{33}), \\ 4 & (\text{diagonal torus}),\quad \forall\, q \in \mathbb{C} \setminus \bigl\{0,\; \tfrac{1}{2}\bigr\}. \end{cases} \tag{1.8}$$
   - *(Linear parity pencil $D_3^{(q)}$, certified by exact $77 \times 77$ minor determinant $4096\,q^{12}(2q - 1)^{23}(4q^2 - 6q + 3)^{12}$):*
     $$\dim_{\mathbb{C}} \mathfrak{g}_{\mathrm{full}}\bigl(D_3^{(q)}\bigr) = \begin{cases} 16 & (\mathfrak{sl}_3 \oplus \mathfrak{sl}_3),\quad q \in \Bigl\{0,\; \dfrac{3 + i\sqrt{3}}{4},\; \dfrac{3 - i\sqrt{3}}{4}\Bigr\} \;\;(\text{exact Eisenstein triad } \alpha^3 = -1!), \\[6pt] 6 & (\mathbb{C}^2 \oplus \mathbb{C}^2 \oplus \mathbb{C}^2),\quad q = \tfrac{1}{2} \;\;(\text{alternating permanent } E_3 = \text{sum of } 3 \text{ disjoint cubics}), \\[4pt] 4 & (\text{diagonal torus}),\quad \forall\, q \in \mathbb{C} \setminus \Bigl\{0,\; \tfrac{1}{2},\; \dfrac{3 \pm i\sqrt{3}}{4}\Bigr\}. \end{cases} \tag{1.9}$$
4. **The $n = 3$ Eisenstein DFT Revival & Generalized Pólya Obstruction for $n \ge 4$ (`[PROVED]`):**
   - *At $n = 3$, let $\omega := e^{2\pi i/3} = \frac{-1 + i\sqrt{3}}{2}$ and define the $3 \times 3$ Discrete Fourier Transform (Vandermonde) phase matrix $(\Omega_3)_{ij} := \omega^{(i-1)(j-1)}$ ($1 \le i,j \le 3$). At the conjugate Eisenstein points $q_\pm := \frac{3 \pm i\sqrt{3}}{4}$ (where $\alpha(q_\pm) = e^{\pm i\pi/3} = -\omega^{\mp 1}$ solves $\alpha^3 = -1$), Hadamard entrywise scaling revives $\det_3$ identically:*
     $$\det_3(\Omega_3 \circ X) = \omega^2\,D_3^{(q_+)}(X), \qquad \det_3(\Omega_3^{-1} \circ X) = \omega\,D_3^{(q_-)}(X), \tag{1.10}$$
     *whence $\mathrm{dc}(D_3^{(q_\pm)}) = 3$ and $\dim \mathfrak{g}_{\mathrm{full}}(D_3^{(q_\pm)}) = 16$ (even though $\dim \mathfrak{g}_{\mathrm{LR}}(D_3^{(q_\pm)}) = 5$, because $\Omega_3 \circ (\cdot) \in \mathrm{GL}_9(\mathbb{C}) \setminus (\mathrm{GL}_3 \times \mathrm{GL}_3)$!).*
   - *For **every $n \ge 4$** and **every $q \in \mathbb{C} \setminus \{0\}$**, there exists **NO** Hadamard phase matrix $C \in (\mathbb{C}^\times)^{n \times n}$ and $\lambda \in \mathbb{C}^\times$ such that $D_n^{(q)}(X) = \lambda \det_n(C \circ X)$ (generalizing Pólya's 1913 real/complex obstruction for $\mathrm{perm}_n$ to the entire complex line $\mathbb{C} \setminus \{0\}$).*

*Proof.*
**(1) General-$n$ $\mathfrak{g}_{\mathrm{LR}}$ proof:** Write $f(X) = \sum_{\sigma \in S_n} c_\sigma \prod_{i=1}^n X_{i, \sigma(i)}$ with $c_{\mathrm{id}} = 1$. Suppose $(A, B) \in \mathfrak{g}_{\mathrm{LR}}(f)$, so $\sum_{r, k, j} A_{r, k} X_{k, j} \partial_{r, j} f + \sum_{i, \ell, j} X_{i, \ell} B_{\ell, j} \partial_{i, j} f \equiv 0$. Fix any distinct rows $a \neq b$ and any permutation $\sigma \in S_n$, and extract the coefficient of the non-permutation monomial
$$M_{a \to b;\, \sigma} := \frac{X_{b, \sigma(a)}}{X_{a, \sigma(a)}} \prod_{i=1}^n X_{i, \sigma(i)},$$
which has degree $0$ in row $a$, degree $2$ in row $b$, and degree $1$ in every row $i \notin \{a, b\}$. Every term in $(XB) \cdot f$ preserves the row-degree vector $(1, \dots, 1)$ and therefore contributes **$0$** to $M_{a \to b;\, \sigma}$. In $(AX) \cdot f$, deleting a variable from row $a$ and inserting a variable in row $b$ uniquely selects $(r, k) = (a, b)$, and exactly two permutations $\tau \in \{\sigma,\, \sigma \circ (a\; b)\}$ yield $M_{a \to b;\, \sigma}$ (replacing $X_{a, \sigma(a)} \mapsto X_{b, \sigma(a)}$ for $\tau = \sigma$ and $X_{a, \sigma(b)} \mapsto X_{b, \sigma(b)}$ for $\tau = \sigma \circ (a\; b)$). Thus:
$$A_{a, b}\,\bigl(c_\sigma + c_{\sigma \circ (a\,b)}\bigr) = 0 \qquad (\forall\, a \neq b,\;\; \forall\, \sigma \in S_n), \tag{1.11}$$
and symmetrically by column degrees,
$$B_{c, d}\,\bigl(c_\sigma + c_{(c\,d) \circ \sigma}\bigr) = 0 \qquad (\forall\, c \neq d,\;\; \forall\, \sigma \in S_n). \tag{1.12}$$
- *For $D_n^{(q)}$:* One of $\sigma, \sigma \circ (a\,b)$ is even and the other is odd, so $c_\sigma + c_{\sigma \circ (a\,b)} = 1 + (2q - 1) = 2q$ for every $\sigma$. If $q \neq 0$, then (1.11)–(1.12) force $A_{a, b} = B_{c, d} = 0$ for all $a \neq b, c \neq d$; diagonal $(A, B)$ acts by $(\operatorname{Tr} A + \operatorname{Tr} B) f = 0 \iff \operatorname{Tr}(A + B) = 0$, giving $\dim \mathfrak{g}_{\mathrm{LR}} = 2n - 1$. If $q = 0$, $2q = 0$ leaves all off-diagonal entries free, giving $\dim \mathfrak{g}_{\mathrm{LR}} = 2n^2 - 1$.
- *For $P_n^{(q)}$:* Fix any $a < b$. If $q = \frac{1}{2}$ ($\alpha = 0$), take $\sigma = \mathrm{id}$: $c_{\mathrm{id}} + c_{(a\,b)} = 1 + 0 = 1 \neq 0$. If $q \notin \{0, \frac{1}{2}\}$ ($\alpha \notin \{-1, 0\}$), choose $\sigma \in S_n$ with $\sigma(a) = 1$, $\sigma(b) = 2$, and $\sigma(k) \ge 3$ for all $k \notin \{a, b\}$. Every index $k$ strictly between $a$ and $b$ satisfies $\sigma(k) > 2 > 1$, so swapping $\sigma(a)$ and $\sigma(b)$ creates exactly one new inversion: $\mathrm{inv}(\sigma \circ (a\,b)) = \mathrm{inv}(\sigma) + 1$, giving $c_\sigma + c_{\sigma \circ (a\,b)} = \alpha^{\mathrm{inv}(\sigma)}(1 + \alpha) = 2q\,\alpha^{\mathrm{inv}(\sigma)} \neq 0$. Thus $A_{a, b} = 0$ for all $a \neq b$, and symmetrically (choosing $\sigma^{-1}(c) = 1, \sigma^{-1}(d) = 2$) $B_{c, d} = 0$ for all $c \neq d$, yielding $\dim \mathfrak{g}_{\mathrm{LR}}(P_n^{(q)}) = 2n - 1$ for all $q \neq 0$ (and $2n^2 - 1$ at $q = 0$).

**(2)–(3) Exhaustive complex classification for $n = 2, 3$:** In `verify_det_perm_deformation_5d.py` (Checks #03–#06), we assemble the exact linear system $M_{\mathrm{full}}(q)$ ($N^2$ columns, $N = n^2$) over $\mathbb{Q}[q]$, select a maximal-rank square submatrix at $q = \frac{1}{3}$, and compute its exact symbolic determinant over $\mathbb{Q}(q)$ via `DomainMatrix.lu()`:
- At $n = 2$: $10 \times 10$ minor det $= -(2q - 1)^5$ (unique candidate root $q = \frac{1}{2}$, where rank drops from $10$ to $7$, giving $\dim = 9$).
- At $n = 3$, $P_3^{(q)}$: $77 \times 77$ minor det $= 4096\,q^{12}(2q - 1)^{133}$, proving **no** rank drop can occur anywhere in $\mathbb{C} \setminus \{0, \frac{1}{2}\}$; exact rank over $\mathbb{Q}$ at $q = 0$ gives $\dim = 16$ and at $q = \frac{1}{2}$ gives $\dim = 56$ ($6 \times 9 = 54$ free actions on the $6$ absent variables plus the $2$-dim diagonal torus on $X_{11}X_{22}X_{33}$).
- At $n = 3$, $D_3^{(q)}$: $77 \times 77$ minor det $= 4096\,q^{12}(2q - 1)^{23}(4q^2 - 6q + 3)^{12}$, whose **complete** complex root set is $\{0, \frac{1}{2}, \frac{3 + i\sqrt{3}}{4}, \frac{3 - i\sqrt{3}}{4}\}$; exact ranks over $\mathbb{Q}$ and $\mathbb{Q}(\sqrt{-3})$ give $\dim = 16$ at $q \in \{0, q_\pm\}$ and $\dim = 6$ at $q = \frac{1}{2}$ (where $E_3 = X_{11}X_{22}X_{33} + X_{12}X_{23}X_{31} + X_{13}X_{21}X_{32}$ partitions the $9$ variables into $3$ disjoint triples, each carrying an independent $2$-dim diagonal torus, $3 \times 2 = 6$).

**(4) Eisenstein DFT revival & $n \ge 4$ obstruction:** At $n = 3$, for $A_{ij} := (i-1)(j-1) \bmod 3$, direct check gives $\sum_{i=1}^3 A_{i, \sigma(i)} \equiv 2 \pmod 3$ for all three even $\sigma \in A_3$ and $\equiv 1 \pmod 3$ for all three odd $\sigma \in S_3 \setminus A_3$. Hence $\det_3(\Omega_3 \circ X) = \omega^2 E_3(X) - \omega O_3(X) = \omega^2(E_3(X) - \omega^2 O_3(X)) = \omega^2 D_3^{(q_+)}(X)$ since $-\omega^2 = \frac{1 + i\sqrt{3}}{2} = 2q_+ - 1$; conjugating gives the $q_-$ identity (1.10).

Now suppose $n \ge 4$ and $D_n^{(q)}(X) = \lambda \det_n(C \circ X)$ with $C_{ij} \in \mathbb{C}^\times, \lambda \neq 0$, so $\lambda \operatorname{sgn}(\sigma) \prod_{i=1}^n C_{i, \sigma(i)} = \alpha^{\mathbf{1}[\sigma \text{ odd}]}$ ($\alpha = 2q - 1$, necessarily nonzero). Fix any $2 \times 2$ block $\{i_1, i_2\} \times \{j_1, j_2\}$. Because $n - 2 \ge 2$, the complementary $(n - 2) \times (n - 2)$ block admits BOTH an even bijection $\pi_+$ and an odd bijection $\pi_-$. Comparing $\sigma = (i_1 \mapsto j_1, i_2 \mapsto j_2, \pi_+)$ with its transposition $(i_1 \mapsto j_2, i_2 \mapsto j_1, \pi_+)$ fixes the cross-ratio $\kappa := \frac{C_{i_1 j_2} C_{i_2 j_1}}{C_{i_1 j_1} C_{i_2 j_2}} = -\alpha^{\pm 1}$, while the same comparison with $\pi_-$ forces $\kappa = -\alpha^{\mp 1}$. Hence $-\alpha = (-\alpha)^{-1} \implies \alpha^2 = 1 \implies \alpha \in \{-1, +1\}$. The case $\alpha = -1$ is $q = 0$. The case $\alpha = +1$ ($q = 1$, $\mathrm{perm}_n$) forces every $2 \times 2$ cross-ratio $\kappa = -1$, which violates Pólya's (1913 `[CITED]`) $3 \times 3$ submatrix parity obstruction: on $\{1,2,3\}^2$, the product of the $3$ odd $3$-monomials of $C$ equals the product of the $3$ even $3$-monomials of $C$ (both equal $\prod_{i,j=1}^3 C_{ij}$), yet their ratio must equal $(-1)^3 = -1 \neq +1$, contradiction! $\blacksquare$

---

### 1.3 Exact Determinantal Complexity Phase Transitions, Universal Hessian Identities & PD/Nisan Ranks

Before stating Theorem I.3, we record two short, completely self-contained lower-bound lemmas used throughout.

**Lemma 1.1 (Self-contained symmetry & Mignon–Ressayre Hessian lower bounds on $\mathrm{dc}(f)$; `[PROVED]` + `[CITED]` Mignon–Ressayre 2004).**
*Let $f \in \mathbb{C}[X_{11}, \dots, X_{nn}]_n$ be homogeneous of degree $n \ge 2$ with $\mathrm{dc}(f) = m$.*
1. *(Symmetry jump $\implies \mathrm{dc} \ge n + 1$):* *If $f$ depends essentially on all $n^2$ variables ($\dim \operatorname{span}\{\partial_{ij} f\} = n^2$) and $\dim \mathfrak{g}_{\mathrm{full}}(f) \neq 2n^2 - 2$, then $\mathrm{dc}(f) \ge n + 1$.*
2. *(Mignon–Ressayre Hessian bound):* *For EVERY zero $X_0 \in \mathbb{C}^{n^2}$ satisfying $f(X_0) = 0$, the $n^2 \times n^2$ Hessian matrix $H_f(X_0) := (\partial_{X_{ij}}\partial_{X_{k\ell}} f(X_0))$ satisfies*
   $$\operatorname{rank} H_f(X_0) \le 2m \quad\Longrightarrow\quad \mathrm{dc}(f) \ge \left\lceil \frac{\operatorname{rank} H_f(X_0)}{2} \right\rceil. \tag{1.13}$$
   *(And if $X_0$ is a singular zero, $\nabla f(X_0) = 0$, then $\operatorname{rank} H_f(X_0) \le 2(m - 1)$.)*

*Proof.*
(1) Clearly $m \ge \deg f = n$. If $m = n$, write $f(X) = \det_n(A_0 + L_1(X))$. Replacing $X \mapsto tX$ and matching $t^n$ forces $f(X) = \det_n(L_1(X))$ (homogeneous). Essential dependence on all $n^2$ variables forces $L_1 : \mathbb{C}^{n^2} \to M_n(\mathbb{C})$ to be injective, hence $L_1 \in \mathrm{GL}_{n^2}(\mathbb{C})$, forcing $\dim \mathfrak{g}_{\mathrm{full}}(f) = \dim \mathfrak{g}_{\mathrm{full}}(\det_n) = 2n^2 - 2$, contradiction.
(2) Write $f(X) = \det_m(A_0 + L_1(X))$ and shift $Y := X - X_0$, setting $A' := A_0 + L_1(X_0)$ ($\det A' = f(X_0) = 0$, so $r := \operatorname{rank} A' \le m - 1$). If $r \le m - 3$, all second derivatives of $\det_m$ at $A'$ vanish ($H_f(X_0) = 0$). If $r = m - 2$, the quadratic term of $\det_m(A' + Z)$ is a $2 \times 2$ determinant in $Z$, whose Hessian has rank $4 \le 2m$. If $r = m - 1$, change left/right bases so $A' = \operatorname{diag}(1, \dots, 1, 0)$; expanding $\det_m(A' + Z)$ to quadratic order yields
$$Q(Z) = Z_{m, m} \sum_{i=1}^{m-1} Z_{i, i} - \sum_{i=1}^{m-1} Z_{i, m} Z_{m, i},$$
a sum of $m$ rank-$2$ hyperbolic pairs, so $\operatorname{rank} H_{\det_m}(A') = 2m$, and pulling back by $Z = L_1(Y)$ gives $\operatorname{rank} H_f(X_0) \le 2m$. At a singular zero ($\nabla f(X_0) = 0$), the linear term $Z_{m, m} = L_1(Y)_{m, m} \equiv 0$ kills the first pair, leaving $\operatorname{rank} H_f(X_0) \le 2(m - 1)$. $\blacksquare$

**Theorem I.3 (Exact $n = 3$ universal complexity phase transitions, closed-form Mignon–Ressayre Hessian determinants, explicit $7 \times 7$ Grenet matrices & $n = 4$ rank jumps; `[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]`).**

1. **Exact universal closed-form $n = 3$ Mignon–Ressayre Hessian identities (`[PROVED (computer-assisted)]`):**
   - *For $P_3^{(q)}(X)$ at the closed-form zero $X_{\mathrm{MR}}^{(P_3)}(q) := \begin{pmatrix} -(\alpha + \alpha^2) & 1 & 1 \\ 1 & 1 & 1 \\ 1 & 1 & 1 \end{pmatrix}$ ($\alpha = 2q - 1$, $P_3^{(q)}(X_{\mathrm{MR}}^{(P_3)}(q)) \equiv 0$):*
     $$\boxed{\;\det H_{P_3^{(q)}}\!\bigl(X_{\mathrm{MR}}^{(P_3)}(q)\bigr) = -128\,q^4\,(2q - 1)^{13} = -8\,(\alpha + 1)^4\,\alpha^{13}.\;} \tag{1.14}$$
   - *For $D_3^{(q)}(X)$ at the $q$-independent zero $X_{\mathrm{MR}} := \begin{pmatrix} -2 & 1 & 1 \\ 1 & 1 & 1 \\ 1 & 1 & 1 \end{pmatrix}$ ($D_3^{(q)}(X_{\mathrm{MR}}) \equiv 0$):*
     $$\boxed{\;\det H_{D_3^{(q)}}(X_{\mathrm{MR}}) = -128\,q^3\,(4q^2 - 6q + 3)^3 = -16\,\bigl(\alpha^3 + 1\bigr)^3.\;} \tag{1.15}$$
2. **Explicit $7 \times 7$ Grenet determinantal representations for BOTH $P_3^{(q)}$ and $D_3^{(q)}$ (`[PROVED]` + `[PROVED (computer-assisted)]`):** *For EVERY $q \in \mathbb{C}$ ($\alpha = 2q - 1$),*
   $$P_3^{(q)}(X) = \det\!\begin{pmatrix}
   X_{11} & X_{12} & X_{13} & 0 & 0 & 0 & 0 \\
   -1 & 0 & 0 & X_{22} & X_{23} & 0 & 0 \\
   0 & -1 & 0 & \alpha X_{21} & 0 & X_{23} & 0 \\
   0 & 0 & -1 & 0 & \alpha X_{21} & \alpha X_{22} & 0 \\
   0 & 0 & 0 & -1 & 0 & 0 & X_{33} \\
   0 & 0 & 0 & 0 & -1 & 0 & \alpha X_{32} \\
   0 & 0 & 0 & 0 & 0 & -1 & \alpha^2 X_{31}
   \end{pmatrix}, \qquad
   D_3^{(q)}(X) = \det\!\begin{pmatrix}
   X_{11} & X_{12} & X_{13} & 0 & 0 & 0 & 0 \\
   -1 & 0 & 0 & X_{22} & \alpha X_{23} & 0 & 0 \\
   0 & -1 & 0 & \alpha X_{21} & 0 & X_{23} & 0 \\
   0 & 0 & -1 & 0 & X_{21} & \alpha X_{22} & 0 \\
   0 & 0 & 0 & -1 & 0 & 0 & X_{33} \\
   0 & 0 & 0 & 0 & -1 & 0 & X_{32} \\
   0 & 0 & 0 & 0 & 0 & -1 & X_{31}
   \end{pmatrix}. \tag{1.16}$$
3. **Complete $n = 3$ determinantal-complexity phase diagram across ALL $q \in \mathbb{C}$ (`[PROVED]` + `[CITED]`):**
   - *For $P_3^{(q)}$:* $\mathrm{dc}(P_3^{(q)}) = 3$ for $q \in \{0, \frac{1}{2}\}$, and **$5 \le \mathrm{dc}(P_3^{(q)}) \le 7$ for EVERY $q \in \mathbb{C} \setminus \{0, \frac{1}{2}\}$** (with sharp value $\mathrm{dc}(\mathrm{perm}_3) = 7$ at $q = 1$, `[CITED]` Alper–Bogart–Velasco 2017; Grenet 2011).
   - *For $D_3^{(q)}$:* $\mathrm{dc}(D_3^{(q)}) = 3$ on the **Eisenstein triad** $q \in \{0, \frac{3 \pm i\sqrt{3}}{4}\}$, and **$5 \le \mathrm{dc}(D_3^{(q)}) \le 7$ for EVERY $q \in \mathbb{C} \setminus \{0, \frac{3 \pm i\sqrt{3}}{4}\}$** (including the alternating midpoint $E_3 = D_3^{(1/2)}$!).
4. **$n = 4$ Complexity Jump, Partial-Derivative Splitting & Nisan-Rank Doubling (`[PROVED (computer-assisted)]`):**
   - *At $n = 4$, the Mignon–Ressayre Hessian rank jumps from $\max \operatorname{rank} H_{\det_4}(X_0) = 8$ ($\mathrm{dc} = 4$) at $q = 0$ to FULL rank $16$ ($\mathbf{\mathrm{dc} \ge 8}$) at $X_{\mathrm{MR}} = -4 E_{11} + J_4$ for $D_4^{(q)}$ ($q \in \{\frac{1}{2}, 1, \frac{1}{3}\}$) and at $X_{\mathrm{MR}}^{(P_4)}(q)$ for $P_4^{(q)}$ ($q \in \{1, \frac{1}{3}\}$), while collapsing to rank $2$ ($\mathrm{dc} = 4$) at $P_4^{(1/2)} = \prod_{i=1}^4 X_{ii}$.*
   - *Both commutative $k$-th partial-derivative dimensions $\dim \partial^k f$ and Nisan's (1991 `[CITED]`) row-ordered communication matrix ranks $R_k(f) := \operatorname{rank} M_k(f)$ (splitting rows $\{1..k\}$ vs $\{k+1..n\}$) exhibit exact interior complexity jumps at $n = 4$:*

| $n = 4$ Family & Parameter $q$ | $\dim \mathfrak{g}_{\mathrm{LR}}$ | $\dim \partial^k f$ ($k = 1, 2, 3$) | Nisan Row-Rank $R_k$ ($k = 1, 2, 3$) | Max $\operatorname{rank} H(X_0)$ & $\mathrm{dc}$ Bound |
|---|---|---|---|---|
| $q = 0$ ($\det_4$, both $P_4, D_4$) | **$31$** | $[16,\; 36,\; 16]$ | $[4,\; 6,\; 4]$ | $8 \implies \mathrm{dc} = 4$ |
| $P_4^{(1/2)} = X_{11}X_{22}X_{33}X_{44}$ | $7$ | $[4,\; 6,\; 4]$ | $[1,\; 1,\; 1]$ | $2 \implies \mathrm{dc} = 4$ |
| $P_4^{(1)} = \mathrm{perm}_4$ | $7$ | $[16,\; 36,\; 16]$ | $[4,\; 6,\; 4]$ | $16 \implies \mathrm{dc} \ge 8$ |
| $P_4^{(1/3)}$ (interior Hecke) | $7$ | $[16,\; \mathbf{40},\; 16]$ | $[4,\; 6,\; 4]$ | $16 \implies \mathrm{dc} \ge 8$ |
| $D_4^{(1/2)} = E_4$ (alternating!) | $7$ | $[16,\; \mathbf{72},\; 16]$ | $[4,\; \mathbf{12},\; 4]$ | $16 \implies \mathrm{dc} \ge 8$ |
| $D_4^{(1/3)}$ (interior linear pencil) | $7$ | $[16,\; \mathbf{72},\; 16]$ | $[4,\; \mathbf{12},\; 4]$ | $16 \implies \mathrm{dc} \ge 8$ |

*Proof.*
(1)–(2) Verified symbolically over $\mathbb{Q}(q)$ and $\mathbb{Q}[X, q]$ in `verify_det_perm_deformation_5d.py` (Checks #08–#10). Because (1.14) has **no spurious roots** outside $\{0, \frac{1}{2}\}$ and (1.15) has **no spurious roots** outside the Eisenstein triad $\{0, \frac{3\pm i\sqrt{3}}{4}\}$, applying Lemma 1.1(2) immediately yields $\operatorname{rank} H = 9 \implies \mathrm{dc} \ge \lceil 9/2 \rceil = 5$ across the entire complement in $\mathbb{C}$, while (1.16) provides the uniform upper bound $\mathrm{dc} \le 7$, proving (3).
(4) Verified symbolically over $\mathbb{Q}$ in Checks #11–#12. Conceptually:
- In $P_4^{(q)}$, the Nisan matrix $M_2(P_4^{(q)})$ stays block-diagonal of rank $\binom{4}{2} = 6$ for all $q \neq \frac{1}{2}$ because inversion count splits additively across any contiguous row cut $\{1, 2\} \mid \{3, 4\}$: $\mathrm{inv}(\sigma) = \mathrm{inv}(\sigma|_{\{1,2\}}) + \mathrm{inv}(\sigma|_{\{3,4\}}) + \mathrm{cross}(S, \bar{S})$. By contrast, commutative second partials $\partial_{X_{11}}\partial_{X_{33}} P_4^{(q)}$ vs $\partial_{X_{13}}\partial_{X_{31}} P_4^{(q)}$ split **non-adjacent** rows $\{1, 3\}$, where $\mathrm{inv}(1, 2, 3, 4) - \mathrm{inv}(1, 4, 3, 2) = 0 - 3 = -3 \neq 3 - 4 = -1 = \mathrm{inv}(3, 2, 1, 4) - \mathrm{inv}(3, 4, 1, 2)$, breaking proportionality when $\alpha^2 \neq 1$ and lifting $\dim \partial^2 P_4^{(q)}$ from $36$ to $40$!
- In $D_4^{(q)} = E_4 + \alpha O_4$, for every $2$-subset block $S \in \binom{[4]}{2}$, the $2 \times 2$ block of $M_2(D_4^{(q)})$ has entries $\begin{pmatrix} 1 & \alpha \\ \alpha & 1 \end{pmatrix}$ (up to sign flip on $\mathrm{cross}(S, \bar{S})$), whose determinant is $1 - \alpha^2 = 4q(1 - q) \neq 0$ for EVERY $q \in \mathbb{C} \setminus \{0, 1\}$, **doubling** both $R_2(D_4^{(q)})$ from $6$ to $12 = 2\binom{4}{2}$ and $\dim \partial^2 D_4^{(q)}$ from $36$ to $72 = 2\binom{4}{2}^2$! $\blacksquare$

---

### 1.4 Monotone Positive-Cone Phase Transition at $q = \frac{1}{2}$, Hausdorff Hankel PSD Separation & Exponential Monotone ABP Lower Bounds

A striking structural parallel links this investigation to [`algebra_interpolation.md`](file:///D:/Math/operator_theory/theorems/algebra_interpolation.md) Theorem 2.4: in the dual-quaternion-to-octonion bilinear pencil $\star_q = (1 - q)\star_0 + q\star_1$, the rational midpoint $q = \frac{1}{2}$ is the **exact real division-algebra phase transition** ($\det L_x^{(q)} > 0 \iff q > \frac{1}{2}$). Along our $\det_n \leadsto \mathrm{perm}_n$ deformations $P_n^{(q)}$ and $D_n^{(q)}$, the **exact same midpoint $q = \frac{1}{2}$** governs the transition from cancellation-rich non-monotone polynomials to the **positive/monotone cone** on $X \in \mathbb{R}_{\ge 0}^{n \times n}$!

**Theorem I.4 (Monotone phase transition at $q = \frac{1}{2}$, Hausdorff Hankel PSD cone separation & unconditional exponential monotone ABP lower bounds; `[PROVED]` + `[CITED]`).**

1. **Exact $q = \frac{1}{2}$ monotonicity threshold (`[PROVED]`):** *For EVERY $n \ge 2$ and $q \in \mathbb{R}$, every monomial coefficient of $P_n^{(q)}(X)$ (resp. $D_n^{(q)}(X)$) is nonnegative **if and only if $q \ge \frac{1}{2}$** ($\alpha(q) = 2q - 1 \ge 0$).*
2. **Exact Truncated Hausdorff Hankel PSD Cone Separation (`[PROVED]` + `[CITED]` [`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(3)):** *Recall that a univariate degree-$n$ polynomial $f(x) = \sum_{k=0}^n a_k(x - 1)^k$ admits a **positive $s = -1$ rank-mixture representation** $f(x) = \int_0^1 ((1 - q) + q x)^n\,d\mu(q)$ ($\mu \ge 0$ on $[0, 1]$) iff its normalized moments $m_k := a_k / \binom{n}{k}$ satisfy the truncated Hausdorff Hankel PSD criterion ($H_0, H_1 \succeq 0$ for even $n$; $H_+, H_- \succeq 0$ for odd $n$).*
   - *(Determinant obstruction):* *Along the positive-orthant matrix ray $X_{\mathrm{ray}}(x) := (x - 1)I_n + J_n$ ($X_{\mathrm{ray}}(x) \ge 0$ for all $x \ge 0$),*
     $$\det_n\bigl((x - 1)I_n + J_n\bigr) = (x - 1)^{n-1}(x + n - 1) = n(x - 1)^{n-1} + (x - 1)^n \tag{1.17}$$
     *has normalized moment vector $(m_0, \dots, m_n) = (0, \dots, 0, 1, 1)$, which **violates the Hausdorff Hankel PSD cone for EVERY $n \ge 2$** (a principal $2 \times 2$ minor of $H_0$ or $H_+$ equals $\det\begin{pmatrix} 0 & 1 \\ 1 & 1 \end{pmatrix} = -1 < 0$).*
   - *(Permanent positive-cone witness):* *Along every positive rank-$1$ matrix ray $X_q(x) := ((1 - q) + qx) J_n$ ($q \in [0, 1]$), $\det_n(X_q(x)) \equiv 0$ identically for $n \ge 2$, whereas $\mathrm{perm}_n(X_q(x)) = n!\,((1 - q) + q x)^n$ is an exact Dirac atom $n!\,\delta_q$ in the Hausdorff PSD cone; every positive convex mixture $\sum_j w_j \mathrm{perm}_n(X_{q_j}(x))$ ($w_j > 0$) lies strictly inside the interior of the Hausdorff Hankel PSD cone!*
3. **Unconditional Exponential Monotone ABP Lower Bounds (`[PROVED]`, sharpening Jerrum–Snir 1982 `[CITED]` along the entire monotone half-interval $q \in [\frac{1}{2}, 1]$):** *Let $B$ be ANY homogeneous **monotone algebraic branching program** (all edge labels nonnegative linear forms $\sum \gamma_{ij} X_{ij}$, $\gamma_{ij} \ge 0$, no subtractions—equivalently, any cancellation-free positive-cone matrix product of length $n$).*
   - *(a) For EVERY $q \in (\frac{1}{2}, 1]$ and BOTH $P_n^{(q)}(X)$ and $D_n^{(q)}(X)$ ($n \ge 2$):* the width $w_k$ at layer $k \in \{0, \dots, n\}$ obeys
     $$w_k \ge \binom{n}{k}, \qquad \operatorname{size}_{\mathrm{mABP}}\bigl(P_n^{(q)}\bigr) = \operatorname{size}_{\mathrm{mABP}}\bigl(D_n^{(q)}\bigr) \ge \sum_{k=0}^n \binom{n}{k} = 2^n \tag{1.18}$$
     *(sharp to the EXACT vertex for $P_n^{(q)}$, attained by our $q$-Jordan–Wigner / Grenet positive-weight ABP of size $2^n$!).*
   - *(b) At the midpoint $q = \frac{1}{2}$, sharp bifurcation between $P_n^{(1/2)}$ and $D_n^{(1/2)} = E_n$:*
     - *For $P_n^{(1/2)}(X) = \prod_{i=1}^n X_{ii}$:* $\operatorname{size}_{\mathrm{mABP}}(P_n^{(1/2)}) = n + 1$ ($w_k \equiv 1$, linear!).
     - *For the alternating permanent $E_n = D_n^{(1/2)}$ ($n \ge 4$):* for every interior layer $2 \le k \le n - 2$,
       $$w_k(E_n) \ge 2\binom{n}{k} \quad\Longrightarrow\quad \operatorname{size}_{\mathrm{mABP}}(E_n) \ge 2^{n+1} - 2n - 2 > 2^n! \tag{1.19}$$
       *Thus the alternating permanent $E_n = \frac{1}{2}(\det_n + \mathrm{perm}_n)$ requires **strictly larger** monotone ABP size than $\mathrm{perm}_n$ itself for every $n \ge 4$!*
   - *(c) Exponential non-monotone vs. monotone separation (`[CITED]`):* *By contrast, allowing cancellations at $q = 0$ ($\det_n$) collapses ABP size from $2^{\Omega(n)}$ to $O(n^3)$ (Mahajan–Vinay / Berkowitz / Csanky), while Jerrum–Snir (1982 `[CITED]`) proved even general monotone arithmetic circuits for $\mathrm{perm}_n$ require $\ge n(2^{n-1} - 1)$ multiplications.*

*Proof.*
(1) Immediate from $\alpha(q) = 2q - 1 \ge 0 \iff q \ge \frac{1}{2}$ (every odd permutation carries $\alpha^1$ in $D_n^{(q)}$ and $\alpha^{\mathrm{inv}(\sigma)}$ in $P_n^{(q)}$; every adjacent transposition $(i, i+1)$ has $\mathrm{inv} = 1$).
(2) The matrix $(x - 1)I_n + J_n$ has eigenvalues $x + n - 1$ (multiplicity $1$) and $x - 1$ (multiplicity $n - 1$), proving (1.17). Its coefficients in $(x - 1)^k$ are $a_{n-1} = n$, $a_n = 1$, and $a_k = 0$ ($k \le n - 2$), giving $m = (0, \dots, 0, 1, 1)$. Any positive measure $\mu \ge 0$ on $[0, 1]$ with $m_0 = \mu([0, 1]) = 0$ must vanish identically, contradicting $m_n = 1$ (equivalently, the bottom-right $2 \times 2$ principal minor of $H_0$ for even $n$ or $H_+$ for odd $n$ is $\begin{pmatrix} 0 & 1 \\ 1 & 1 \end{pmatrix}$ with $\det = -1 < 0$; verified for $n = 2, 3, 4$ in Check #13).
(3) Fix a homogeneous monotone ABP $B$ computing $f(X) = \sum_{\sigma \in S_n} c_\sigma \prod_i X_{i, \sigma(i)}$ ($c_\sigma \ge 0$), and let $v$ be any active vertex at layer $k \in \{1, \dots, n - 1\}$. Let $L_v$ (resp. $R_v$) be the set of degree-$k$ (resp. degree-$(n-k)$) monomials with positive coefficient in the polynomial computed from $s$ to $v$ (resp. from $v$ to $t$). Because all edge weights are $\ge 0$, no cancellation occurs, so $L_v \cdot R_v \subseteq \operatorname{supp}(f) \subseteq S_n$. Fixing any $m_2 \in R_v$ (using $(n-k)$ distinct rows $\bar{I}$ and $(n-k)$ distinct columns $\bar{J}$), every $m_1 \in L_v$ MUST use the exact complementary row set $I = [n] \setminus \bar{I}$ and column set $J = [n] \setminus \bar{J}$ (otherwise $m_1 m_2$ would repeat a row or column and leave $S_n$). Thus $L_v$ consists of bijections $\tau_1 : I \to J$ ($|L_v| \le k!$) and $R_v$ of bijections $\tau_2 : \bar{I} \to \bar{J}$ ($|R_v| \le (n-k)!$), so $v$ covers at most $|L_v| \cdot |R_v| \le k!(n-k)!$ monomials of $\operatorname{supp}(f)$.
- *Case (a) ($q \in (\frac{1}{2}, 1]$):* $|\operatorname{supp}(f)| = n!$, so $w_k \cdot k!(n-k)! \ge n! \implies w_k \ge \binom{n}{k}$, proving (1.18).
- *Case (b) ($E_n = D_n^{(1/2)}$, $2 \le k \le n - 2$):* Here $\operatorname{supp}(E_n) = A_n$ has size $\frac{n!}{2}$. For any $\tau_1 \in L_v$ and $\tau_2 \in R_v$, $\operatorname{sgn}(\tau_1 \sqcup \tau_2) = \operatorname{sgn}(\tau_1)\operatorname{sgn}(\tau_2)\varepsilon(I, J) = +1$, where $\varepsilon(I, J) \in \{\pm 1\}$ depends only on $(I, J)$. Fixing one $\tau_2 \in R_v$ forces all $\tau_1 \in L_v$ to share a single parity, hence $|L_v| \le \frac{k!}{2}$ (as $k \ge 2$); symmetrically $|R_v| \le \frac{(n-k)!}{2}$ (as $n - k \ge 2$). Thus each vertex covers at most $\frac{1}{4}k!(n-k)!$ even permutations, forcing $w_k \cdot \frac{1}{4}k!(n-k)! \ge \frac{n!}{2} \implies w_k \ge 2\binom{n}{k}$. Combined with $w_0 = w_n = 1$ and $w_1, w_{n-1} \ge n$, summing gives $2 + 2n + 2(2^n - 2 - 2n) = 2^{n+1} - 2n - 2$, proving (1.19)! $\blacksquare$

*(Verified in `verify_det_perm_deformation_5d.py`, Checks #13–#14.)*

---

## Part II — Exact Rigorous Complexity-Barrier Audit & Barrier-Free Regimes

Can any algebraic, analytic, or geometric invariant developed across our 5D/6D hyperoperation framework separate $\mathrm{P}$ from $\mathrm{NP}$ or $\mathrm{VP}$ from $\mathrm{VNP}$? To answer with complete mathematical honesty, we audit **every single 5D invariant** against the four established complexity-theoretic barriers, distinguishing sharply between what is provably blocked (`[NULL]`), what genuinely evades a specific barrier (`[PROVED]`), what remains open (`[OPEN]`), and where our 5D tools **do** prove unconditional lower bounds.

### 2.1 Four-Barrier Audit of the 5D Framework

**Theorem II.1 (Honest four-barrier complexity audit of 5D hyperoperation invariants; `[PROVED]` + `[CITED]` + `[NULL]`).**

1. **Barrier 1 — Relativization (Baker–Gill–Solovay 1975 `[CITED]` $\implies$ `[NULL]` for the 5D Measured-Growth Ruler):**
   *There exist oracles $A, B$ with $\mathrm{P}^A = \mathrm{NP}^A$ (e.g., $A = \mathrm{TQBF}$) and $\mathrm{P}^B \neq \mathrm{NP}^B$. Our 3-tier measured-growth ruler $\mathcal{R}(f) = (r_{\mathrm{macro}}, s_{\mathrm{scale}}, q_{\mathrm{micro}})$ ([`measured_growth_6d.md`](file:///D:/Math/operator_theory/theorems/measured_growth_6d.md) Thm. II.3) separates polynomial growth $n^p$ ($s = 0$, $q = 1 - \frac{1}{p-1} < 1$) from exponential/factorial growth $2^n, n!$ ($s = -1$, $q_\Gamma(-1) = e^{-1}$) via asymptotic rate comparison. Any argument built solely from growth-rate hierarchies (such as Time Hierarchy diagonalization $\mathrm{DTIME}^O(n^p) \subsetneq \mathrm{DTIME}^O(2^n)$) holds identically relative to every oracle $O$—including $O = \mathrm{TQBF}$ where $\mathrm{P}^O = \mathrm{NP}^O$—and therefore **cannot** separate $\mathrm{P}$ from $\mathrm{NP}$ (`[NULL]`).*

2. **Barrier 2 — Natural Proofs (Razborov–Rudich 1997 `[CITED]`; Algebraic Natural Proofs, Grochow–Kumar–Saks–Saraf 2017 & Forbes–Shpilka–Volk 2018 `[CITED]`):**
   *Recall that a property $\mathcal{C}_N$ of $N$-variable functions (size $M = 2^N$ truth table, or coefficient vector of $\mathrm{Sym}^d(\mathbb{C}^N)$) is **natural** if it is **Useful** (holds for no small circuit), **Constructive** (decidable in $\mathrm{poly}(M)$ time), and **Large** (holds for a $\ge M^{-O(1)}$ fraction—or Zariski-open dense set—of all functions). Assuming strong pseudorandom functions exist in $\mathrm{P/poly}$, no $\mathrm{P/poly}$-natural proof can prove $\mathrm{NP} \not\subset \mathrm{P/poly}$ (and analogously for algebraic circuits / $\overline{\mathrm{VP}}$). Auditing our 5D invariants yields a sharp dichotomy:*
   - **(2a) `[NULL]` — Invariants that HIT Natural Proofs (Constructive + Large):**
     - *Partial-derivative rank $\dim \partial^k f$, Nisan row-partition rank $R_k(f)$, shifted partial-derivative rank, and Mignon–Ressayre Hessian rank $\operatorname{rank} H_f(X_0)$:* Every one of these is computable by polynomial-time linear algebra in the coefficient table (**Constructive**) and achieves its **maximal** value on a Zariski-open dense set of probability $1$ (**Large**). Hence none of them can yield super-polynomial lower bounds for general $\mathrm{P/poly}$ or $\mathrm{VP}$ (and indeed $\det_n$ itself already attains maximal $\dim \partial^k = \binom{n}{k}^2$ and maximal $R_k = \binom{n}{k}$, identical to $\mathrm{perm}_n$!).
     - *Truncated Hausdorff Hankel PSD rank & cone membership ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Thm. II.1(3)):* Constructive via eigenvalue/LDL$^T$ testing. Full Hankel rank is Zariski-open (**Large**); cone membership ($\mu_P \ge 0$) has positive Euclidean volume (**Large** on positive polynomials) and fails **Usefulness** on general non-monotone circuits ($\det_n$ exits the cone while trivial $x^n$ stays inside).
     - *Construction A $\Psi^{(m)}_{1,q}$ convergence threshold $q_{\max}$ ([`taylor_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/taylor_encoding_5d.md) Thm. II.1):* Every finite-degree polynomial (both $\det_n$ and $\mathrm{perm}_n$!) is entire of exponential type $\tau = 0$, giving $q_{\max} = 1$ identically; hence $q_{\max}$ fails **Usefulness** completely on finite-degree polynomials (`[NULL]`).
   - **(2b) `[PROVED]` — Symmetry Invariants that STRICTLY EVADE Largeness:**
     *For every $n \ge 3$, the property $\dim \mathfrak{g}_{\mathrm{full}}(f) > 0$ (having a nontrivial continuous Lie symmetry) is **Zariski-closed of measure zero** (non-Large!) in $\mathrm{Sym}^n(\mathbb{C}^{n^2})$: indeed, $\dim \mathrm{Sym}^n(\mathbb{C}^{n^2}) = \binom{n^2 + n - 1}{n} > n^4 = \dim \mathfrak{gl}_{n^2}$ (e.g. $165 > 81$ at $n = 3$), and the explicit rational cubic*
     $$f_{\mathrm{gen}}(X) := \sum_{k=1}^9 k\,v_k^3 + \sum_{k=1}^9 p_k\,v_k v_{k+1} v_{k+2} + 23\,v_1 v_4 v_7 + 29\,v_2 v_5 v_8 + 31\,v_3 v_6 v_9 \in \mathrm{Sym}^3(\mathbb{C}^9)$$
     *(with $(v_1,\dots,v_9) = (X_{11},\dots,X_{33})$, cyclic indices, primes $p_1,\dots,p_9 = 1, 2, 3, 5, 7, 11, 13, 17, 19$) has **$\dim_{\mathbb{C}} \mathfrak{g}_{\mathrm{full}}(f_{\mathrm{gen}}) = 0$** (verified over $\mathbb{Q}$ in Check #07!). Because the locus $\{\dim \mathfrak{g}_{\mathrm{full}} \ge 1\}$ is a proper closed subvariety, orbit-closure invariants of high-symmetry polynomials ($\det_n$ with $\dim = 2n^2 - 2$, $\mathrm{perm}_n$ with $\dim = 2n - 2$) **provably evade Natural Proofs' Largeness condition**—precisely as do the Galois/monodromy obstructions of [`quintic_inverses_5d.md`](file:///D:/Math/operator_theory/theorems/quintic_inverses_5d.md)!*

3. **Barrier 3 — Algebrization (Aaronson–Wigderson 2009 `[CITED]` $\implies$ `[NULL]` for Pure Polynomial/Jet Arithmetization):**
   *There exist oracle pairs $(A, \tilde{A})$ where $\tilde{A}$ is a low-degree polynomial extension of $A$ over a finite field such that $\mathrm{NP}^A \subseteq \mathrm{P}^{\tilde{A}}$ (and analogous algebraic collapses). Our universal polynomial encodings ([`polynomial_encoding_6d.md`](file:///D:/Math/operator_theory/theorems/polynomial_encoding_6d.md) Encodings 1–4: nilpotent $M_{-1,Q_P}$, root folds, truncated jets $\mathbb{J}_d$, and $\Psi^{(m)}_{1,q}$ bases) act as faithful low-degree arithmetizations; any separation argument relying solely on low-degree polynomial extension or multilinearity without exploiting circuit-internal non-algebrizing structure algebrizes and therefore **cannot** separate $\mathrm{P}$ from $\mathrm{NP}$ (`[NULL]`).*

4. **Barrier 4 — GCT Occurrence-Obstruction Barrier (Bürgisser–Ikenmeyer–Panova 2019 `[CITED]` $\implies$ `[NULL]` for Pure Occurrence Obstructions):**
   *Although the Lie-stabilizer collapse $\dim \mathfrak{g}_{\mathrm{full}}(\det_n) = 2n^2 - 2 \to \dim \mathfrak{g}_{\mathrm{full}}(\mathrm{perm}_n) = 2n - 2$ evades Natural Proofs' Largeness (and proves $\mathrm{dc}(f) \ge n + 1$ for every $n \ge 3$ via Lemma 1.1(1)), lifting stabilizer geometry to super-polynomial lower bounds on border determinantal complexity $\overline{\mathrm{dc}}(\mathrm{perm}_n)$ via Mulmuley–Sohoni **occurrence obstructions** (irreducible $\mathrm{GL}_{m^2}$-modules $V_\lambda$ occurring with multiplicity $> 0$ in $\mathbb{C}[\overline{\mathrm{GL}_{m^2} \cdot x_0^{m-n}\mathrm{perm}_n}]_d$ and multiplicity $0$ in $\mathbb{C}[\overline{\mathrm{GL}_{m^2} \cdot \det_m}]_d$, governed by rectangular Kronecker coefficients $g(\lambda, d^m, d^m)$) is **provably impossible** for $m \ge n^{25}$ (`[CITED]` Bürgisser–Ikenmeyer–Panova, *J. Amer. Math. Soc.* **32** (2019), 735–793). Consequently, separating $\mathrm{VP}$ from $\mathrm{VNP}$ via representation theory requires **strict multiplicity inequalities** ($\operatorname{mult}_{\mathrm{perm}}(\lambda) > \operatorname{mult}_{\det}(\lambda) > 0$) rather than zero/nonzero occurrence checks (`[OPEN]`).*

#### Master Complexity-Barrier Audit Table

| 5D Framework Tool / Invariant | Relativization (BGS 1975) | Natural Proofs (RR 1997 / Alg. NP) | Algebrization (AW 2009) | GCT Occurrence Barrier (BIP 2019) | Honest Verdict |
|---|---|---|---|---|---|
| **3-Tier Measured Growth Ruler** (`measured_growth_6d.md`) | **BLOCKED** `[NULL]` | N/A (uniform time classes) | **BLOCKED** `[NULL]` | N/A | Separates Time Hierarchies only; cannot touch $\mathrm{P}$ vs $\mathrm{NP}$. |
| **Encodings 1–4 ($M_{-1,Q}$, $\mathbb{J}_d$, $\Psi^{(m)}_{1,q}$ $q_{\max}$)** (`polynomial_encoding_6d.md`, `taylor_encoding_5d.md`) | **BLOCKED** `[NULL]` | $q_{\max} \equiv 1$ on polys (`[NULL]`) | **BLOCKED** `[NULL]` | N/A | Exact algebraic embedding/arithmetization layer; not a lower-bound engine on its own. |
| **Truncated Hausdorff Hankel PSD Cone** (`polynomial_encoding_6d.md` Thm. II.1(3)) | N/A (non-uniform) | **Constructive + Large** on $\mathbb{R}_{\ge 0}$ (`[NULL]` for $\mathrm{VP}$) | N/A | N/A | **BARRIER-FREE for monotone ABPs** (Thm. I.4); `[NULL]` for general circuits. |
| **PD Rank, Nisan Rank $R_k$, Hessian Rank $H_f(X_0)$** (Thm. I.3) | N/A | **Constructive + Large** (`[NULL]` for $\mathrm{VP}$) | N/A | N/A | Proves exact small-$n$ jumps ($\mathrm{dc} \ge \lceil n^2/2 \rceil$) & non-comm. $2^n$ bounds; blocked at $\Omega(n^2)$ for $\mathrm{VP}$. |
| **Lie Stabilizer $\dim \mathfrak{g}_{\mathrm{full}}$ & Orbit Closures** (Thm. I.2) | Evades (non-relativizing) | **EVADES LARGENESS** (`[PROVED]`: $\dim \mathfrak{g}_{\mathrm{full}}(f_{\mathrm{gen}}) = 0$) | Evades | **BLOCKED** for pure occurrence (`[NULL]`); **multiplicity `[OPEN]`** | Exact $\mathrm{dc} \ge n+1$ & Eisenstein triad; super-poly $\mathrm{VP} \neq \mathrm{VNP}$ requires multiplicity inequalities. |
| **$s = -1$ Boolean Gate Algebra ($q = -1, -2$)** (Thm. II.2(2)) | Evades (circuit-internal) | **BARRIER-FREE** (no PRFs in $\mathrm{AC}^0[p]$) | Evades | N/A | Reproduces unconditional $\mathrm{PARITY} \notin \mathrm{AC}^0[3]$ via $\mathbb{F}_p$-degree. |
| **$S_5 / A_5$ Galois–Monodromy** (`quintic_inverses_5d.md`) | Evades | **EVADES LARGENESS** (global Galois group) | Evades | N/A (exact closure invariant!) | **UNCONDITIONAL** $\operatorname{BR}(z) \notin \mathcal{E}_{\mathrm{rad}}$ (Thm. II.2(3)). |

---

### 2.2 Where 5D Tools DO Prove Unconditional Lower Bounds (Three Barrier-Free Regimes)

**Theorem II.2 (Three barrier-free regimes of unconditional lower bounds inside the 5D framework; `[PROVED]` + `[CITED]`).**

1. **Regime 1 — Monotone ABPs & Positive-Cone $M_{-1,Q}$ Encodings (No PRFs in Monotone Classes):**
   *Because monotone arithmetic/Boolean circuits cannot compute parity or pseudorandom functions, Razborov–Rudich's Natural Proofs barrier does not apply. Theorem I.4 proves unconditionally that inside the positive orthant $q \in [\frac{1}{2}, 1]$, monotone ABP size is $\ge 2^n$ for all $P_n^{(q)}$ and $D_n^{(q)}$ ($q \in (\frac{1}{2}, 1]$) and $\ge 2^{n+1} - 2n - 2$ for the alternating midpoint $E_n = D_n^{(1/2)}$ ($n \ge 4$), yielding an unconditional exponential separation from non-monotone $\det_n$ ($O(n^3)$).*

2. **Regime 2 — Bounded-Depth $\mathrm{AC}^0[p]$ Circuits via the $s = -1$ Boolean Gate Algebra (`[PROVED]` + `[PROVED (computer-assisted)]` + `[CITED]` Razborov 1987, Smolensky 1987):**
   *Restricting the zero-centered $s = -1$ Strip-1 fold $u \oplus_q v := A_{-1,q}^{\mathrm{zero}}(u, v) = u + v + q u v$ to Boolean inputs $u_1, \dots, u_n \in \{0, 1\}$ yields two exact integer-ring Boolean gate families:*
   - *At $q = -1$ (**Boolean $\mathrm{OR}$ gate**):*
     $$A_{-1, -1}^{\mathrm{zero}}(u_1, \dots, u_n) = 1 - \prod_{i=1}^n (1 - u_i) = \bigvee_{i=1}^n u_i \qquad \bigl(\forall\, u \in \{0, 1\}^n\bigr), \tag{2.1}$$
     *which has exact multilinear degree $n$ over every field $\mathbb{F}_p$, yet admits probabilistic Razborov–Smolensky low-degree approximation ($O(\log(1/\varepsilon))$) over every $\mathbb{F}_p$.*
   - *At $q = -2$ (**Boolean $\mathrm{XOR}$ / $\mathrm{PARITY}$ gate**):*
     $$A_{-1, -2}^{\mathrm{zero}}(u_1, \dots, u_n) = \frac{1 - \prod_{i=1}^n (1 - 2 u_i)}{2} = \bigoplus_{i=1}^n u_i \qquad \bigl(\forall\, u \in \{0, 1\}^n\bigr). \tag{2.2}$$
     *Its $\mathbb{F}_p$-polynomial degree undergoes a sharp characteristic-$2$ phase transition:*
     $$\deg_{\mathbb{F}_p}\!\Bigl(A_{-1, -2}^{\mathrm{zero}}(u_1, \dots, u_n)\Bigr) = \begin{cases} 1, & p = 2 \;\;(\text{since } q = -2 \equiv 0 \pmod 2 \text{ decouples the } u_i u_j \text{ term!}), \\ n, & \text{every odd prime } p \ge 3 \;\;(\text{since } q = -2 \not\equiv 0 \pmod p!). \end{cases} \tag{2.3}$$
   *Over $\mathbb{F}_3$ (where $q = -2 \equiv +1 \pmod 3$ leaves the multiplicative coupling intact), Smolensky's (1987 `[CITED]`) polynomial-approximation theorem shows every constant-depth $\mathrm{AC}^0[3]$ circuit of size $S$ is well-approximated by an $\mathbb{F}_3$-polynomial of degree $(\log S)^{O(1)}$, whereas $A_{-1,-2}^{\mathrm{zero}}(u_1, \dots, u_n) = \mathrm{PARITY}_n$ requires $\mathbb{F}_3$-approximation degree $\Omega(\sqrt{n})$, proving unconditionally that $\mathrm{PARITY} \notin \mathrm{AC}^0[3]$ (and $\mathrm{MOD}_r \notin \mathrm{AC}^0[p]$ for distinct primes $p \neq r$).*

3. **Regime 3 — Solvable Radical-Elementary Complexity (`quintic_inverses_5d.md` $S_5/A_5$ Paradigm vs. Lie-Stabilizer Collapse; `[PROVED]` + `[CITED]`):**
   *Compare the two symmetry-driven lower-bound architectures across our 5D framework:*
   - *In [`quintic_inverses_5d.md`](file:///D:/Math/operator_theory/theorems/quintic_inverses_5d.md) (Thms. III.1 & IV.1), every elementary-radical extension step ($+, -, \times, \div, \sqrt[n]{\cdot}, \exp, \log$) extends the global monodromy group by an **abelian / solvable** quotient—a **circuit-closed group-theoretic invariant**. Because the Bring radical $\operatorname{BR}(z)$ has non-solvable monodromy $S_5 \triangleright A_5$ (simple of order $60$), this immediately forces the **unconditional, barrier-evading impossibility theorem** $\operatorname{BR}(z) \notin \mathcal{E}_{\mathrm{rad}}$ (Khovanskii / Abel–Ruffini).*
   - *In our $\det_n \leadsto \mathrm{perm}_n$ deformation (Thm. I.2), the Lie-stabilizer dimension $\dim \mathfrak{g}_{\mathrm{full}}$ drops discontinuously from $2n^2 - 2$ at $\det_n$ to $2n - 2$ at $\mathrm{perm}_n$ (and generically across $\mathbb{C}$), cleanly proving $\mathrm{dc}(f) \ge n + 1$ for all $n \ge 3$ while evading Natural Proofs' Largeness. The exact structural reason why $\mathrm{VP} \neq \mathrm{VNP}$ remains open (`[OPEN]`) whereas $\operatorname{BR}(z) \notin \mathcal{E}_{\mathrm{rad}}$ is proved is that **solvability of monodromy is preserved under arbitrary composition of radical-elementary operations**, whereas **Lie-stabilizer dimension is NOT preserved under affine projections $X \mapsto A_0 + L_1(X)$ of larger size $m > n$** (an affine projection can break all $\mathrm{SL}_m \times \mathrm{SL}_m$ symmetries of $\det_m$ and land on a polynomial with trivial stabilizer!).*

*Proof.*
(1) Immediate from Theorem I.4(3).
(2) On $\{0, 1\}$, $1 + (-1)u_i = 1 - u_i \in \{0, 1\}$, so $\prod_{i=1}^n (1 - u_i) = 0$ iff some $u_i = 1$, proving (2.1). Similarly, $1 + (-2)u_i = (-1)^{u_i} \in \{\pm 1\}$, so $\prod_{i=1}^n (1 - 2u_i) = (-1)^{\sum u_i}$, giving $\frac{1 - (-1)^{\sum u_i}}{2} = \bigoplus_{i=1}^n u_i$, proving (2.2). Expanding (2.2) gives $\sum_{k=1}^n (-2)^{k-1} e_k(u_1, \dots, u_n)$ (elementary symmetric polynomials): the top monomial $u_1 \cdots u_n$ has integer coefficient $(-2)^{n-1}$, which vanishes mod $2$ for $n \ge 2$ (leaving degree $1$: $\sum u_i$) and is nonzero mod $p$ for every odd prime $p \ge 3$ (leaving exact degree $n$), proving (2.3) (verified exhaustively on all $\{0, 1\}^n$ for $n = 1, 2, 3, 4$ and over $\mathbb{F}_2, \mathbb{F}_3$ in Check #15). Combining with Smolensky (1987 `[CITED]`) yields $\mathrm{PARITY} \notin \mathrm{AC}^0[3]$.
(3) Synthesizes [`quintic_inverses_5d.md`](file:///D:/Math/operator_theory/theorems/quintic_inverses_5d.md) Thms. III.1, IV.1 with Theorems I.2 and II.1. $\blacksquare$

---

## Summary of Open Problems (`[OPEN]`)

1. **Exact determinantal complexity of $P_3^{(q)}$ and $D_3^{(q)}$ off the exceptional loci (`[OPEN]`):** Theorem I.3 proves $5 \le \mathrm{dc}(P_3^{(q)}) \le 7$ for all $q \in \mathbb{C} \setminus \{0, \frac{1}{2}\}$ and $5 \le \mathrm{dc}(D_3^{(q)}) \le 7$ for all $q \in \mathbb{C} \setminus \{0, \frac{3\pm i\sqrt{3}}{4}\}$, with exact value $\mathrm{dc}(\mathrm{perm}_3) = 7$ at $q = 1$ (Alper–Bogart–Velasco 2017). Does $\mathrm{dc}(D_3^{(1/2)}) = \mathrm{dc}(E_3)$ equal $5$, $6$, or $7$ (as a sum of $3$ disjoint cubics with $\dim \mathfrak{g}_{\mathrm{full}} = 6$), and does $\mathrm{dc}(P_3^{(q)}) = 7$ hold for all generic $q \in \mathbb{C} \setminus \{0, \frac{1}{2}\}$?
2. **Exact border determinantal complexity $\overline{\mathrm{dc}}$ along $q \to 0$ (`[OPEN]`):** Because $\lim_{q \to 0} D_n^{(q)} = \det_n$, the curve $\{D_n^{(q)}\}$ meets the orbit $\mathrm{GL}_{n^2} \cdot \det_n$ at $q = 0$ (and at $q_\pm$ for $n = 3$); determining whether $\overline{\mathrm{dc}}(P_3^{(q)})$ or $\overline{\mathrm{dc}}(D_3^{(q)})$ drops strictly below $\mathrm{dc}$ for generic $q$ tests border-vs.-exact complexity on a 1-parameter curve anchored at $\det_3$.
3. **Multiplicity obstructions beyond BIP (2019) (`[OPEN]`):** Can explicit rectangular Kronecker multiplicity inequalities $\operatorname{mult}_{\mathrm{perm}}(\lambda) > \operatorname{mult}_{\det}(\lambda) > 0$—or an algebraic projection-closed invariant analogous to monodromy solvability in Paper 10—be constructed to separate $\overline{\mathrm{dc}}(\mathrm{perm}_n)$ super-polynomially from $n$?
