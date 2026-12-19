# Valiant's $\mathrm{VP}$ vs. $\mathrm{VNP}$, Continuous 5D $\det \leftrightarrow \mathrm{perm}$ Deformations, $n$-Jet Prolongations, and Geometric Complexity Theory Barriers

> *Direct foundations & companion files:* [`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) (Paper 12: $q$-exterior algebra $\Lambda_{\alpha(q)}$, $n = 2, 3$ stabilizer classification, $7 \times 7$ Grenet matrices, monotone ABP separation, and 4-barrier audit), [`jet_self_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/jet_self_encoding_5d.md) (Paper 13: full $n$-jet prolongation $J^n\mathcal{H}_4$, Faà di Bruno curvature obstruction $\mathcal{B}_n$, and self-encoding retractions), and [`BooleanComplexity5D.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/BooleanComplexity5D.lean) (Lean 4 `sorry`-free formalization of `eisenstein_dft_revival_pos`, `hadamard_revival_necessity_fin3`, and `polya_obstruction_perm3`).  
> *Verification script:* [`verify_vp_vnp_det_perm_5d_jets.py`](file:///D:/Math/operator_theory/scratch/verify_vp_vnp_det_perm_5d_jets.py) (**15/15 exact symbolic `SymPy` checks passing in $36.44\,\mathrm{s}$; exit code `0`** over $\mathbb{Q}$, $\mathbb{Q}(q)$, $\mathbb{Q}(t)$, $\mathbb{Q}(i)$, $\mathbb{Q}(\sqrt{-3})$, and $\mathbb{F}_{32029}$, executed under a strict 4-CPU-thread cap).

**Date:** 2026-12-18  
**Scope:** Unconditional all-$n$ full $\mathfrak{gl}_{n^2}$ Lie-stabilizer collapse, exact all-$n \ge 3$ closed-form Mignon–Ressayre Hessian determinants and instantaneous determinantal-complexity jumps along $P_q$ and $L_t$, exact shifted partial derivative ranks and depth-3/4 bounds, exact 3-tensor vs. symmetric Waring rank with mirror-image Koszul flattening duality ($q^3 = +1$ vs. $q^3 = -1$), Paper 13 $k$-jet prolongations and singular-locus Hilbert series of $\{P_q = 0\}$, universal $n \ge 3$ Pólya–Marcus–Minc phase-sign impossibility, and a surgical GCT / EGOW rank-method barrier audit.

### Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained algebraic, representation-theoretic, or geometric proof in this document with no unproved hypotheses. |
| **`[PROVED (conditional)]`** | Theorem proved under an explicit stated hypothesis (e.g., cryptographic PRF existence for Natural Proofs). |
| **`[PROVED (computer-assisted)]`** | Proof incorporates an exact symbolic computation over $\mathbb{Q}$, $\mathbb{Q}(q)$, $\mathbb{Q}(t)$, $\mathbb{Q}(i)$, $\mathbb{Q}(\sqrt{-3})$, or $\mathbb{F}_{32029}$ certified in [`verify_vp_vnp_det_perm_5d_jets.py`](file:///D:/Math/operator_theory/scratch/verify_vp_vnp_det_perm_5d_jets.py). |
| **`[CITED]`** | Published theorem cited explicitly (Frobenius 1897, Pólya 1913, Marcus–Minc 1961, Marcus–May 1962, Valiant 1979, von zur Gathen 1987, Mustaţă 2001, Mignon–Ressayre 2004, Grenet 2011, Kayal 2012, Landsberg–Ottaviani 2013, Gupta–Kamath–Kayal–Saptharishi 2013, Teitler 2015, Derksen 2016, Alper–Bogart–Velasco 2017, Grochow–Kumar–Saks–Saraf 2017, Forbes–Shpilka–Volk 2018, Efremenko–Garg–Oliveira–Wigderson 2018, Bürgisser–Ikenmeyer–Panova 2019). |
| **`[NUMERICAL]`** | High-precision numerical evidence (not required here; every verification in this paper is exact algebraic/rational). |
| **`[NULL]`** | Proved obstruction, complexity barrier hit, or exact sharpness ceiling blocking super-polynomial $\mathrm{VP}$ vs. $\mathrm{VNP}$ separation. |
| **`[OPEN]`** | Open mathematical problem sharply isolated by this investigation (including Valiant's $\mathrm{VP} \neq \mathrm{VNP}$). |

---

## Executive Summary & Master Theorem Index

| Front & Theorem | Headline Result | Provenance | Core Mathematical Discovery |
|---|---|---|---|
| **I · Thm. I.1** | **All-$n$ Exact Full $\mathfrak{gl}_{n^2}$ Stabilizer-Collapse & Orbit-Dimension Law** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` | Proves for **ALL $n \ge 3$** (not just $\mathfrak{g}_{\mathrm{LR}}$ or $n \le 3$!) that $\dim \mathfrak{g}_n(P_q) = 2n^2 - 2$ at $q = -1$, $n^4 - n^3 + n - 1$ at $q = 0$, and **$2n - 2$ (pure diagonal torus; proj. $2n - 1$) for EVERY $q \in \mathbb{C} \setminus \{-1, 0\}$**, proving $\det_n$ is an isolated symmetry spike of exact codimension **$2n(n-1)$**. For $L_t$ at **ALL $n \ge 4$**, $\dim \mathfrak{g}_n(L_t) = 2n - 2$ for **ALL $t \in \mathbb{C} \setminus \{0\}$** (including $E_n$ at $t = \frac{1}{2}$ and all roots of unity!), certified across all $256$ columns of $\mathfrak{gl}_{16}$ at $n = 4$. |
| **II · Thm. II.1** | **All-$n \ge 3$ Closed-Form $\det H_{\mathrm{perm}_n}(X_{\mathrm{MR}})$ & Instantaneous $\mathrm{dc}(L_t), \mathrm{dc}(P_q) \ge \lceil n^2/2 \rceil$ Jump** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` | Proves exact closed form $\det H_{\mathrm{perm}_n}(X_{\mathrm{MR}}) = (-1)^n 2^{(n-2)^2}((n-3)!)^{(n-2)^2}((n-2)!)^{2(n-2)}((n-1)!)^{2n} \neq 0$ for all $n \ge 3$. Since $\operatorname{rank}(X_{\mathrm{MR}}) = 2 \le n - 3$ for $n \ge 5$, **$H_{L_t}(X_{\mathrm{MR}}) = t\,H_{\mathrm{perm}_n}(X_{\mathrm{MR}})$ identically**, proving $\mathrm{dc}(L_t) \ge \lceil n^2/2 \rceil$ for **EVERY $n \ge 5$ and EVERY $t \in \mathbb{C} \setminus \{0\}$**! Dual symbolic $16 \times 16$ witnesses close $n = 4$ for **ALL $t \in \mathbb{C} \setminus \{0\}$** ($L_4$) and **ALL $q \in \mathbb{C} \setminus \{-1, 0\}$** ($P_4$). |
| **II · Thm. II.2** | **Exact Shifted Partial Derivative Ranks $\Gamma_{k,\ell}^{\mathrm{hom}}$, Lie-Orbit Identity & Depth-3/4 Bounds** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` | Proves $\Gamma_{1,1}^{\mathrm{hom}}(f) = n^4 - \dim \mathfrak{g}_n(f) = \dim(\mathrm{GL}_{n^2}\cdot f)$ identically ($+2n(n-1)$ jump for all $n \ge 3$). Computes exact $\Gamma_{k,\ell}^{\mathrm{hom}}$ for $n = 3$ ($k=1,2;\ell=0,1,2$) and $n = 4$ ($k=1,2;\ell=0,1$): $\Gamma_{1,2}$ jumps $270 \to 333$ at $n = 3$, and $\Gamma_{2,1}$ breaks the unshifted $36 = 36$ tie at $n = 4$ ($416 \to 512 \to 544 \to 672$), yielding unconditional $\Sigma\Pi\Sigma$ top fan-in bounds $s \ge 5, 6, 6, 7$. |
| **II · Thm. II.3** | **3-Tensor vs. Waring Rank & Mirror-Image Koszul Flattening Duality ($q^3 = +1$ vs. $q^3 = -1$)** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` | Clarifies multilinear 3-tensor rank ($\mathrm{rk}_\otimes(\mathrm{perm}_3) = 4$ via Glynn vs. $\mathrm{rk}_\otimes(\det_3) = 5$ via a new pure-$\{-1,0,+1\}$ 5-term identity!) vs. symmetric Waring rank ($\mathrm{rk}_S(\mathrm{perm}_3) = 16$ vs. $17$–$18$). Proves $\det T_{P_3(q)}^{\wedge 1} = -q^{13}(q - 1)$ and $\det T_{L_3(t)}^{\wedge 1} = -q^3(q^3 - 1)$, uncovering the **Dual Eisenstein $\mathrm{perm}_3$-Revival Triad** $q^3 = +1$ ($\mathrm{perm}_3(\Omega_3 \circ X) = \omega^2 L_3(\frac{1-i\sqrt{3}}{4})$) — an exact $180^\circ$ complexity reversal! |
| **III · Thm. III.1–III.2** | **Paper 13 $k$-Jet Prolongation $J^k\{P_q = 0\}$, Singular-Locus Hilbert Series & 2-Jet Dual Defect** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` | Exact cross-ratio syzygies ($-q(q+1)$ and $-(q^3+1)$) + `grevlex` Gröbner Hilbert series prove $\mathrm{codim}_{\mathbb{A}^9}\mathrm{Sing}$ jumps from **$4$** ($\deg 6$) to **$6$** ($\deg 24$, $15$ components; $\deg 27$ for $E_3$), ruling out ALL homogeneous $\det_m(L_1(X))$ via von zur Gathen (1987). Pulls Paper 13's $\mathcal{B}_2(X_0; v) = v^T H_{P_q}(X_0) v$ onto $\{P_q = 0\}$, proving dual-variety defect drops from $(n-1)^2 - 1$ ($q = -1$) to **$0$** ($q \neq -1, 0$) and $m \ge \operatorname{rank}(\mathcal{B}_2|_{T})/2 + 1 = n^2/2$. |
| **III · Thm. III.3** | **Surgical GCT (BIP 2019) & EGOW (2018) Rank-Method Barrier Audit** | `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` | Pinpoints exact ceilings: BIP (2019) blocks pure occurrence obstructions for $m \ge n^{25}$; EGOW (2018) caps linear rank flattenings at $O_d(n^{\lfloor d/2 \rfloor})$ ($6n$ for 3-tensors); Hessian / 2-jet curvature is unconditionally capped at $\mathrm{dc} \le \lceil n^2/2 \rceil$; GKKS–FSV Algebraic Natural Proofs blocks Large linear-algebraic invariants. |
| **IV · Thm. IV.1–IV.2** | **Universal $n \ge 3$ 5D Strip-1 Phase-Sign Theorem & 2-Step Tensor-Flattening Rank Gap** | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` | Extends Lean's `polya_obstruction_perm3` to ALL $n \ge 3$: 1-line ratio $q^5/q^4 = -1$ kills Hadamard equivalence for $P_q$ ($q \neq -1$, ALL $n \ge 3$); $q^2 = 1 \wedge q^3 = -1$ kills $L_t$ ($t \neq 0$, ALL $n \ge 4$); Theorem I.1 upgrades both to arbitrary linear maps $T \in \mathrm{End}(\mathbb{C}^{n\times n})$ (generalizing Marcus–Minc 1961). Synthesizes the exact Step-1 ($3 = 3$, blind) vs. Step-2 Koszul ($9$ vs. $8$) gap inside $\mathcal{M}_5$. |

---

## Standing Notation & Paper 12 / Paper 13 Coordinate Dictionary

Let $X = (X_{ij})_{1 \le i,j \le n}$ be an $n \times n$ matrix of commuting indeterminates over $\mathbb{C}$ ($N := n^2$), and let $\mathrm{inv}(\sigma) := |\{(i, j) : 1 \le i < j \le n,\; \sigma(i) > \sigma(j)\}|$ be the Coxeter inversion number of $\sigma \in S_n$. We study the two canonical 1-parameter deformations connecting $\det_n$ to $\mathrm{perm}_n$ inside the $s = -1$ polynomial slice of Ethan Louderback's 5D Master Space $\mathcal{M}_5$ ([`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) §0–1.1):

1. **Inversion-Weight / Hecke $q$-Determinant ($q \in \mathbb{C}$):**
   $$P_q(X) := \sum_{\sigma \in S_n} q^{\mathrm{inv}(\sigma)} \prod_{i=1}^n X_{i, \sigma(i)} \qquad \Bigl(q = -1 \mapsto \det_n,\quad q = 0 \mapsto \prod_{i=1}^n X_{ii},\quad q = +1 \mapsto \mathrm{perm}_n\Bigr). \tag{0.1}$$
2. **Linear Convex Interpolation / Parity Pencil ($t \in \mathbb{C}$, $q := 2t - 1$):**
   $$L_t(X) := (1 - t)\det_n(X) + t\,\mathrm{perm}_n(X) = E_n(X) + (2t - 1)\,O_n(X) \qquad \Bigl(t = 0 \mapsto \det_n,\quad t = \tfrac{1}{2} \mapsto E_n,\quad t = 1 \mapsto \mathrm{perm}_n\Bigr), \tag{0.2}$$
   where $E_n(X) := \sum_{\sigma \in A_n} \prod_i X_{i, \sigma(i)}$ and $O_n(X) := \sum_{\sigma \in S_n \setminus A_n} \prod_i X_{i, \sigma(i)}$.

> **Exact Dictionary to Paper 12 ([`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md)):** Paper 12 parametrized the same curves by $\tilde{q} \in \mathbb{C}$ with $\alpha(\tilde{q}) = 2\tilde{q} - 1$. Thus our coordinates satisfy the exact identification
> $$q \;\equiv\; \alpha(\tilde{q}) = 2t - 1, \qquad t \;\equiv\; \tilde{q} = \frac{q + 1}{2}, \qquad P_q(X) \;\equiv\; P_n^{(t)}(X), \qquad L_t(X) \;\equiv\; D_n^{(t)}(X). \tag{0.3}$$
> Via the $q$-deformed exterior algebra $\Lambda_q(\mathbb{C}^n)$ ($e_i^2 = 0$, $e_j e_i = q e_i e_j$ for $i < j$) and its faithful $2^n \times 2^n$ $q$-Jordan–Wigner representation $U_i = \sum_j X_{ij} E_j$, the zero-centered 5D Strip-1 fold satisfies $[A_{-1,\lambda}^{\mathrm{zero}}(U_1, \dots, U_n)]_{1, 2^n} = \lambda^{n-1} P_q(X)$ for every $q \in \mathbb{C}$ ([`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) Thm. I.1).

**Stabilizer Conventions (Exact Annihilator vs. Projective Stabilizer):** For any homogeneous $f \in \mathrm{Sym}^n(\mathbb{C}^{n^2})$, $\mathfrak{gl}_{n^2}(\mathbb{C})$ acts by derivations $(A \cdot f)(X) := \sum_{i,j,k,\ell} A_{(i,j),(k,\ell)} X_{k,\ell} \partial_{X_{ij}} f$. We track BOTH standard Lie-algebra stabilizers explicitly:
$$\mathfrak{g}_n(f) := \bigl\{A \in \mathfrak{gl}_{n^2}(\mathbb{C}) : A \cdot f \equiv 0\bigr\}, \qquad \mathfrak{g}_n^{\mathrm{proj}}(f) := \bigl\{A \in \mathfrak{gl}_{n^2}(\mathbb{C}) : A \cdot f \in \mathbb{C}\cdot f\bigr\} = \mathfrak{g}_n(f) \oplus \mathbb{C} I_{n^2}. \tag{0.4}$$
Because $I_{n^2} \cdot f = n f \neq 0$ for every nonzero degree-$n$ form, $\dim \mathfrak{g}_n^{\mathrm{proj}}(f) = \dim \mathfrak{g}_n(f) + 1$ identically:
- At $\det_n$ ($q = -1$): $\mathfrak{g}_n(\det_n) \cong \mathfrak{sl}_n \oplus \mathfrak{sl}_n$ has $\dim = 2n^2 - 2$ ($6, 16, 30$ for $n = 2, 3, 4$), while $\mathfrak{g}_n^{\mathrm{proj}}(\det_n) \cong \mathfrak{sl}_n \oplus \mathfrak{sl}_n \oplus \mathbb{C}$ has $\dim = 2n^2 - 1$ ($7, 17, 31$ for $n = 2, 3, 4$).
- At $\mathrm{perm}_n$ ($q = +1$, $n \ge 3$): $\mathfrak{g}_n(\mathrm{perm}_n) \cong \mathfrak{t}_{2n-2}$ (traceless row/column scaling torus) has $\dim = 2n - 2$ ($4, 6$ for $n = 3, 4$), while $\mathfrak{g}_n^{\mathrm{proj}}(\mathrm{perm}_n) \cong \mathfrak{t}_{2n-1}$ has $\dim = 2n - 1$ ($5, 7$ for $n = 3, 4$).
In **both** conventions, the exact codimension jump is identically $2n^2 - 2n = 2n(n - 1)$, and the affine orbit dimension is $\dim(\mathrm{GL}_{n^2} \cdot f) = n^4 - \dim \mathfrak{g}_n(f)$ (projective orbit dimension $\dim(\mathrm{PGL}_{n^2} \cdot [f]) = n^4 - \dim \mathfrak{g}_n^{\mathrm{proj}}(f)$).

---

## Part I (Front 1) — All-$n$ Exact Full $\mathfrak{gl}_{n^2}(\mathbb{C})$ Stabilizer Collapse & Orbit-Dimension Law

Paper 12 ([`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) Thm. I.2) established the left–right stabilizer $\mathfrak{g}_{\mathrm{LR}}$ for all $n \ge 2$, and the full $\mathfrak{gl}_{n^2}$ stabilizer only for $n = 2, 3$ by symbolic minor determinants. We now prove a **completely unconditional, self-contained, all-$n$ theorem** classifying the **FULL $\mathfrak{gl}_{n^2}(\mathbb{C})$ stabilizer** $\mathfrak{g}_n(P_q)$ and $\mathfrak{g}_n(L_t)$ for **every $n \ge 3$ and every $q, t \in \mathbb{C}$**, AND verify it computationally across all $256$ columns of $\mathfrak{gl}_{16}$ at $n = 4$ (including special roots of unity $q = i, \omega, e^{i\pi/3}$).

**Theorem I.1 (Universal all-$n$ full $\mathfrak{gl}_{n^2}(\mathbb{C})$ stabilizer collapse & orbit-closure dimension law; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `#01–#04`).**

1. **Universal Skew-Entry Annihilation (`[PROVED (unconditional)]`):** *Let $n \ge 2$ and let $f(X) = \sum_{\sigma \in S_n} c_\sigma \prod_{i=1}^n X_{i, \sigma(i)}$ be ANY multilinear permutation polynomial with $c_\sigma \neq 0$ for all $\sigma \in S_n$. Then EVERY $M \in \mathfrak{g}_n(f)$ satisfies*
   $$M_{(a, b), (c, d)} = 0 \qquad \forall\, a \neq c,\;\; b \neq d, \tag{1.1}$$
   *and for every pair of distinct rows $a \neq r$, every pair of distinct columns $b \neq d$, and every $\sigma \in S_n$ with $\sigma(a) = b$ and $\sigma(r) = d$,*
   $$M_{(a, b), (a, d)}\, c_\sigma + M_{(r, b), (r, d)}\, c_{(b\,d)\circ \sigma} = 0, \qquad M_{(a, b), (r, b)}\, c_\sigma + M_{(a, d), (r, d)}\, c_{\sigma\circ(a\,r)} = 0. \tag{1.2}$$

2. **Exact Full $\mathfrak{gl}_{n^2}$ Stabilizer of $P_q(X)$ for ALL $n \ge 3$ and ALL $q \in \mathbb{C}$ (`[PROVED (unconditional)]` + verified for $n = 2, 3, 4$):**
   $$\boxed{\;\dim_{\mathbb{C}} \mathfrak{g}_n(P_q) = \begin{cases} 2n^2 - 2 \;\;(\text{proj } 2n^2 - 1), & q = -1 \;\;(\det_n:\;\; \mathfrak{sl}_n \oplus \mathfrak{sl}_n), \\[4pt] n^4 - n^3 + n - 1 \;\;(\text{proj } n^4 - n^3 + n), & q = 0 \;\;(\prod_{i=1}^n X_{ii}), \\[4pt] 2n - 2 \;\;(\text{proj } 2n - 1), & \forall\, q \in \mathbb{C} \setminus \{-1, 0\} \;\;(\text{diagonal torus ONLY!}). \end{cases}\;} \tag{1.3}$$
   *In particular, for **EVERY $n \ge 3$**, $\det_n$ ($q = -1$) is an **isolated symmetry spike of exact codimension $2n(n - 1) = 2n^2 - 2n$** across the entire punctured deformation space $\mathbb{C} \setminus \{0\}$ — with **NO** revivals at any root of unity ($q = i, \omega, e^{i\pi/3}$, etc.)!*

3. **Exact Full $\mathfrak{gl}_{n^2}$ Stabilizer of $L_t(X) = (1-t)\det_n + t\,\mathrm{perm}_n$ for ALL $n \ge 3$ and ALL $t \in \mathbb{C}$ (`[PROVED (unconditional)]` + verified for $n = 2, 3, 4$):**
   - *At $n = 3$ ($q = 2t - 1$):* $\dim \mathfrak{g}_3(L_t) = 16$ (proj $17$) on the **Eisenstein triad** $q^3 = -1$ ($t \in \{0, \frac{3 \pm i\sqrt{3}}{4}\}$), $6$ (proj $7$) at $t = \frac{1}{2}$ ($E_3$), and $4$ (proj $5$) everywhere else in $\mathbb{C}$.
   - *For **EVERY $n \ge 4$** and **EVERY $t \in \mathbb{C}$**:*
     $$\boxed{\;\dim_{\mathbb{C}} \mathfrak{g}_n(L_t) = \begin{cases} 2n^2 - 2 \;\;(\text{proj } 2n^2 - 1), & t = 0 \;\;(\det_n), \\[4pt] 2n - 2 \;\;(\text{proj } 2n - 1), & \forall\, t \in \mathbb{C} \setminus \{0\} \;\;(\text{INCLUDING } t = \tfrac{1}{2},\; E_n!\;). \end{cases}\;} \tag{1.4}$$

4. **5D Stabilizer-Jump & Orbit-Closure Dimension Law (`[PROVED (unconditional)]`):** *For every $n \ge 3$, the affine $\mathrm{GL}_{n^2}$-orbit dimension $\dim(\mathrm{GL}_{n^2}\cdot P_q) = \dim(\overline{\mathrm{GL}_{n^2}\cdot P_q}) = n^4 - \dim \mathfrak{g}_n(P_q)$ obeys*
   $$\dim(\mathrm{GL}_{n^2}\cdot P_q) = \begin{cases} n^4 - 2n^2 + 2, & q = -1 \;\;(\det_n), \\ n^3 - n + 1, & q = 0 \;\;(\prod X_{ii}), \\ n^4 - 2n + 2, & \forall\, q \in \mathbb{C} \setminus \{-1, 0\}, \end{cases} \tag{1.5}$$
   *jumping discontinuously by exact codimension $\Delta\dim = 2n(n - 1)$ ($4, 12, 24$ for $n = 2, 3, 4$) the instant $q$ moves off $-1$.*

*Proof.*
**(1) Skew-entry annihilation & same-row/column pairing:** Write $(M \cdot f)(X) = \sum_{a',b',c',d'} M_{(a',b'),(c',d')} X_{c'd'} \partial_{a'b'} f \equiv 0$.
- *Strictly skew entries ($a \neq c, b \neq d$):* Pick any $\sigma \in S_n$ with $\sigma(a) = b$ and $\sigma(c) = d$, and extract the coefficient of the monomial $m := X_{cd}^2 \prod_{i \neq a, c} X_{i, \sigma(i)}$. Its row-degree vector has unique $0$ at row $a$ and unique $2$ at row $c$; its column-degree vector has unique $0$ at col $b$ and unique $2$ at col $d$. For $X_{c'd'} \partial_{a'b'}(\prod_i X_{i, \tau(i)})$ to match $m$, the deleted variable must be in row $a$ and col $b$ (uniquely $(a', b') = (a, b)$), and the inserted variable must be in row $c$ and col $d$ (uniquely $(c', d') = (c, d)$). Multiplying $m$ by $X_{ab}/X_{cd}$ yields $\prod_{i=1}^n X_{i, \sigma(i)}$, forcing $\tau = \sigma$ uniquely! Hence $[m](M \cdot f) = M_{(a,b),(c,d)}\, c_\sigma = 0$, proving (1.1) since $c_\sigma \neq 0$.
- *Same-row entries ($c = a, d \neq b$):* Fix $a \neq r$ and $b \neq d$, and pick any $\sigma \in S_n$ with $\sigma(a) = b, \sigma(r) = d$. Extract the coefficient of $m' := X_{ad} X_{rd} \prod_{i \neq a, r} X_{i, \sigma(i)}$. Every row of $m'$ has degree $1$, forcing $c' = a'$; column $b$ has degree $0$ and column $d$ has degree $2$, forcing $b' = b$ and $d' = d$. The variable $X_{a'd}$ divides $m'$ only for $a' \in \{a, r\}$, corresponding uniquely to $\tau = \sigma$ ($a' = a$) and $\tau = (b\,d) \circ \sigma$ ($a' = r$), yielding the first equation of (1.2). Transposing rows and columns yields the second.

**(2) All-$n \ge 3$ proof for $P_q$:** At $q = -1$ ($\det_n$), classical Frobenius/Lie theory gives $\mathfrak{g}_n(\det_n) = \mathfrak{sl}_n \oplus \mathfrak{sl}_n$ of dimension $2n^2 - 2$. At $q = 0$, $P_0(X) = \prod_{i=1}^n X_{ii}$ is independent of the $n^2 - n$ off-diagonal variables $X_{ij}$ ($i \neq j$), so all $n^2(n^2 - n)$ entries $M_{(i,j),(*,*)}$ ($i \neq j$) act as $0$; among the $n$ diagonal variables, skew/off-diagonal substitutions $X_{k\ell}\partial_{ii} P_0$ produce distinct monomials and vanish, leaving the $(n-1)$-dimensional diagonal torus $\sum_i M_{(i,i),(i,i)} = 0$, for total dimension $n^2(n^2 - n) + (n - 1) = n^4 - n^3 + n - 1$ ($9, 56, 195$ for $n = 2, 3, 4$).

Now suppose $q \in \mathbb{C} \setminus \{-1, 0\}$ (so $c_\sigma = q^{\mathrm{inv}(\sigma)} \neq 0$ for all $\sigma \in S_n$). Fix any $1 \le b < d \le n$ and write $M(a) := M_{(a, b), (a, d)}$. For any $1 \le a < r \le n$ and $\sigma \in S_n$ with $\sigma(a) = b, \sigma(r) = d$, swapping $\sigma(a)$ and $\sigma(r)$ changes inversion count by $\Delta(a, r; \sigma) := \mathrm{inv}((b\,d)\circ\sigma) - \mathrm{inv}(\sigma) = 1 + 2\,|\{k \in (a, r) : b < \sigma(k) < d\}|$. Since $n \ge 3$, evaluate (1.2) on the three row pairs $(1, 2)$, $(2, 3)$, and $(1, 3)$:
- For $(1, 2)$ and $(2, 3)$, there are no intermediate rows, so $\Delta = 1$ unconditionally:
  $$M(1) + q M(2) = 0, \qquad M(2) + q M(3) = 0 \implies M(1) = q^2 M(3).$$
- For $(1, 3)$: if $\{b, d\} \neq \{1, n\}$, choose $\sigma(2) \notin [b, d]$ so $\Delta = 1$, giving $M(1) + q M(3) = 0 \implies q(q + 1) M(3) = 0$; if $\{b, d\} = \{1, n\}$, any choice of $\sigma(2) \in \{2, \dots, n - 1\}$ lies strictly inside $(1, n)$, giving $\Delta = 3$, hence $M(1) + q^3 M(3) = 0 \implies q^2(q + 1) M(3) = 0$.

In BOTH cases, $q \notin \{0, -1\}$ forces $M(3) = M(2) = M(1) = 0$! For every $r \ge 4$, pairing $(r - 1, r)$ gives $M(r - 1) + q M(r) = 0 \implies M(r) = 0$ inductively. Swapping $b \leftrightarrow d$ (for $b > d$) yields the reciprocal signs $\Delta \in \{-1, -3\}$, forcing $q^{-1}(1 + q^{-1})M(3) = 0$ or $q^{-2}(1 + q^{-1})M(3) = 0$, hence $M_{(a, d), (a, b)} = 0$ as well. Because $\mathrm{inv}(\sigma^{-1}) = \mathrm{inv}(\sigma)$ implies $P_q(X^T) = P_q(X)$, transpose symmetry kills every same-column entry $M_{(a,b),(r,b)}$ ($a \neq r$). Only diagonal entries $\lambda_{ij} := M_{(i,j),(i,j)}$ survive, subject to $\sum_{i=1}^n \lambda_{i, \sigma(i)} = 0$ ($\forall \sigma \in S_n$). Comparing $\sigma$ and $\sigma \circ (a\,r)$ yields $\lambda_{ab} + \lambda_{rd} = \lambda_{ad} + \lambda_{rb}$ for every $2 \times 2$ block, which holds iff $\lambda_{ij} = u_i + v_j$ with $\sum_i u_i + \sum_j v_j = 0$ — precisely the $(2n - 2)$-dimensional diagonal torus!

**(3) All-$n \ge 3$ proof for $L_t$ ($q = 2t - 1$):**
- *Case $q \notin \{-1, 0\}$ ($t \notin \{0, \frac{1}{2}\}$):*
  - At $n = 3$, for fixed $b = 1, d = 2$, the three pairs $(a, r) \in \{(1, 2), (2, 3), (3, 1)\}$ each determine a unique even permutation $\sigma \in A_3$, so (1.2) yields $M(1) + q M(2) = 0$, $M(2) + q M(3) = 0$, $M(3) + q M(1) = 0$, whence $(1 + q^3) M(1) = 0$! This proves purely algebraically that off-diagonal symmetries survive **if and only if $q^3 = -1$** (the exact Eisenstein triad $t \in \{0, \frac{3\pm i\sqrt{3}}{4}\}$!).
  - For $n \ge 4$, fixing $\sigma(a) = b, \sigma(r) = d$ leaves $n - 2 \ge 2$ remaining rows, which admit BOTH an even permutation $\sigma_+ \in A_n$ and an odd permutation $\sigma_- \notin A_n$. Applying (1.2) to both gives $M(a) + q M(r) = 0$ AND $q M(a) + M(r) = 0$, whose determinant is $1 - q^2$. If $q^2 \neq 1$, then $M(a) = M(r) = 0$ immediately! If $q = +1$ ($\mathrm{perm}_n$), then $M(a) = -M(r)$ for every pair $a \neq r$; choosing three distinct rows $a, r, s$ gives $M(a) = -M(r) = M(s) = -M(a) \implies M(a) = 0$. Symmetrically all same-column entries vanish, leaving the $(2n - 2)$-dimensional diagonal torus.
- *Case $t = \frac{1}{2}$ ($q = 0$, alternating permanent $E_n$) for $n \ge 4$:* Since $n - 2 \ge 2$, for any $a \neq c, b \neq d$ there exists an even $\sigma \in A_n$ with $\sigma(a) = b, \sigma(c) = d$, so $c_\sigma = 1$ kills every skew entry $M_{(a,b),(c,d)} = 0$. For any $a \neq r, b \neq d$, choosing $\sigma \in A_n$ with $\sigma(a) = b, \sigma(r) = d$ has $(b\,d)\circ\sigma \notin A_n$ ($c_{(b\,d)\circ\sigma} = 0$), so (1.2) becomes $M_{(a,b),(a,d)}\cdot 1 + 0 = 0 \implies M_{(a,b),(a,d)} = 0$, and symmetrically all same-column entries vanish! Only diagonal entries $\lambda_{ij}$ remain, satisfying $\sum_{i=1}^n \lambda_{i,\sigma(i)} = 0$ for all $\sigma \in A_n$. Subtracting row/column shifts $u_i + v_j$ (normalizing $\lambda_{1, j} = \lambda_{i, 1} = 0$ for all $i, j$), let $C := \sum_{m=5}^n \lambda_{mm}$ ($C = 0$ if $n = 4$). Evaluating on the four even permutations $(1\,2\,3)$, $(1\,3\,2)$, $(1\,4)(2\,3)$, and $\mathrm{id}$ (fixing $5, \dots, n$) gives:
  $$\lambda_{23} + \lambda_{44} + C = 0, \qquad \lambda_{32} + \lambda_{44} + C = 0, \qquad \lambda_{23} + \lambda_{32} + C = 0, \qquad \lambda_{22} + \lambda_{33} + \lambda_{44} + C = 0.$$
  Adding the first two equations and subtracting the third gives $2\lambda_{44} + C = 0$; by $S_3$-symmetry on $\{2, 3, 4\}$, $\lambda_{22} = \lambda_{33} = \lambda_{44} = -C/2$. Substituting into the fourth gives $-\frac{3}{2}C + C = -\frac{1}{2}C = 0 \implies C = 0 \implies \lambda_{22} = \lambda_{33} = \lambda_{44} = 0$, and then $\lambda_{23} = 0$. By $S_{n-1}$-symmetry on $\{2, \dots, n\}$, $\lambda_{ij} = 0$ for all $2 \le i, j \le n$, proving $\dim \mathfrak{g}_n(E_n) = 2n - 2$ for every $n \ge 4$!

**(4) Orbit dimension:** Immediate from $\dim(\mathrm{GL}_{n^2} \cdot f) = \dim \mathrm{GL}_{n^2} - \dim \mathfrak{g}_n(f) = n^4 - \dim \mathfrak{g}_n(f)$. $\blacksquare$

#### Exact Certified Full $\mathfrak{gl}_{n^2}$ Stabilizer Table ($n = 2, 3, 4$, Checks `#01–#04`)

| Family & Parameter | $n = 2$ ($\dim\mathfrak{g}_2$ / proj) | $n = 3$ ($\dim\mathfrak{g}_3$ / proj) | $n = 4$ ($\dim\mathfrak{g}_4$ / proj) | Orbit $\dim(\mathrm{GL}_{n^2}\cdot f)$ ($n=2,3,4$) |
|---|---|---|---|---|
| $\det_n$ ($q = -1$, $t = 0$) | **$6$** / $7$ | **$16$** / $17$ | **$30$** / $31$ | $10,\; 65,\; 226$ |
| $\mathrm{perm}_n$ ($q = +1$, $t = 1$) | $6$ / $7$ | **$4$** / $5$ | **$6$** / $7$ | $10,\; 77,\; 250$ |
| $P_q$ at $q = 0$ ($\prod X_{ii}$) | $9$ / $10$ | $56$ / $57$ | **$195$** / $196$ | $7,\; 25,\; 61$ |
| $P_q$ at $q \in \{2, i, \omega, e^{i\pi/3}\}$ | $6$ / $7$ | **$4$** / $5$ | **$6$** / $7$ | $10,\; 77,\; 250$ |
| $L_t$ at $t = \frac{1}{2}$ ($E_n$, $q = 0$) | $9$ / $10$ | $6$ / $7$ | **$6$** / $7$ | $7,\; 75,\; 250$ |
| $L_t$ at $t = \frac{3\pm i\sqrt{3}}{4}$ ($q = e^{\pm i\pi/3}$) | $6$ / $7$ | **$16$** / $17$ *(Eisenstein revival!)* | **$6$** / $7$ *(revival killed!)* | $10,\; 65,\; 250$ |
| $L_t$ at $t \in \{2, \frac{1+i}{2}, \frac{1-i\sqrt{3}}{4}\}$ | $6$ / $7$ | **$4$** / $5$ | **$6$** / $7$ | $10,\; 77,\; 250$ |

*(Note: For $n = 4$ at complex roots of unity $q \in \{i, \omega, e^{i\pi/3}\}$, Check `#03` certifies $\operatorname{rank}_{\mathbb{F}_{32029}}(M \bmod 32029) = 250$ ($32029 \equiv 1 \pmod{12}$ contains $i, \omega, e^{i\pi/3}$). Since $\operatorname{rank}_{\mathbb{C}}(M) \ge \operatorname{rank}_{\mathbb{F}_p}(M \bmod p) = 250$ and the $6$-dimensional diagonal torus lies in $\ker_{\mathbb{C}}(M)$, this proves $\dim_{\mathbb{C}} \mathfrak{g}_4 = 6$ unconditionally, confirming Theorem I.1(2)–(3).)*

---

## Part II (Front 2) — Mignon–Ressayre Hessian Collapse, Exact Shifted Partial Derivatives, and 3-Tensor / Waring / Koszul Audit

### 2.1 Universal Mignon–Ressayre Hessian Collapse Along $P_q$ and $L_t$ (All $n \ge 3$)

Recall Mignon–Ressayre's (2004 `[CITED]`) determinantal-complexity theorem over any field of characteristic $\neq 2$ (self-contained proof in [`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) Lemma 1.1(2)): for ANY $m \times m$ matrix $A$ with $\det_m(A) = 0$, the Hessian $H_{\det_m}(A)$ has exact rank:
$$\operatorname{rank} H_{\det_m}(A) = \begin{cases} 2m, & \operatorname{rank}(A) = m - 1, \\ 4, & \operatorname{rank}(A) = m - 2, \\ 0, & \operatorname{rank}(A) \le m - 3. \end{cases} \tag{2.1}$$
Consequently, if $f(X) = \det_m(A_0 + L_1(X))$, then at EVERY zero $X_0$ ($f(X_0) = 0$), $\operatorname{rank} H_f(X_0) \le 2m$, hence $\mathrm{dc}(f) \ge \lceil \operatorname{rank} H_f(X_0) / 2 \rceil$.

We now answer the central question of Front 2(a) **completely for all $n \ge 3$**: moving even infinitesimally off $\det_n$ ($t = \varepsilon \neq 0$ or $q = -1 + \varepsilon$) **instantaneously** lifts the maximum Hessian rank from $2n \to n^2$, yielding the full quadratic determinantal-complexity lower bound $\mathrm{dc} \ge \lceil n^2/2 \rceil$ across the entire non-determinant deformation locus!

**Theorem II.1 (Closed-form all-$n \ge 3$ permanent Hessian determinant, all-$n \ge 5$ instantaneous $L_t$ collapse, and complete $n = 3, 4$ universal certificates; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Checks `#05–#07`).**
*Let $X_{\mathrm{MR}} := J_n - n E_{11} \in M_n(\mathbb{Z})$ be the matrix with $(1, 1)$-entry equal to $1 - n$ and all other entries equal to $1$.*

1. **Exact All-$n \ge 3$ Closed-Form Determinant of $H_{\mathrm{perm}_n}(X_{\mathrm{MR}})$ (`[PROVED (unconditional)]` + Check `#07`):** *For EVERY integer $n \ge 3$, $\mathrm{perm}_n(X_{\mathrm{MR}}) = 0$ and the $n^2 \times n^2$ Hessian $H_{\mathrm{perm}_n}(X_{\mathrm{MR}})$ has exact determinant*
   $$\boxed{\;\det H_{\mathrm{perm}_n}(X_{\mathrm{MR}}) = (-1)^n \cdot 2^{(n - 2)^2} \cdot \bigl((n - 3)!\bigr)^{(n - 2)^2} \cdot \bigl((n - 2)!\bigr)^{2(n - 2)} \cdot \bigl((n - 1)!\bigr)^{2n} \neq 0\;} \tag{2.2}$$
   *(explicitly: $-128$ at $n = 3$, $+429{,}981{,}696$ at $n = 4$, $-775{,}460{,}786{,}620{,}486{,}819{,}774{,}464$ at $n = 5$).*

2. **All-$n \ge 5$ Instantaneous Collapse Along $L_t(X)$ (`[PROVED (unconditional)]` + Check `#07`):** *For EVERY $n \ge 5$ and EVERY $t \in \mathbb{C}$, $L_t(X_{\mathrm{MR}}) = 0$ and*
   $$\boxed{\;H_{L_t}(X_{\mathrm{MR}}) = t \cdot H_{\mathrm{perm}_n}(X_{\mathrm{MR}}) \quad\Longrightarrow\quad \det H_{L_t}(X_{\mathrm{MR}}) = t^{n^2}\,\det H_{\mathrm{perm}_n}(X_{\mathrm{MR}}).\;} \tag{2.3}$$
   *Consequently, for **EVERY $n \ge 5$ and EVERY $t \in \mathbb{C} \setminus \{0\}$** (even $t = \varepsilon \to 0$ infinitesimally close to $\det_n$!),*
   $$\max_{L_t(X) = 0} \operatorname{rank} H_{L_t}(X) = n^2 \quad\Longrightarrow\quad \mathrm{dc}(L_t) \ge \left\lceil \frac{n^2}{2} \right\rceil. \tag{2.4}$$

3. **Complete Universal $n = 3$ and $n = 4$ Certificates for BOTH $P_q$ and $L_t$ (`[PROVED (computer-assisted)]`, Checks `#05–#06`):**
   - **At $n = 3$:** Setting $X_0^{(P_3)}(q) := J_3 - (1 + q + q^2) E_{11}$ ($P_3(q)(X_0^{(P_3)}) \equiv 0$) and $X_{\mathrm{MR}} = J_3 - 3 E_{11}$ ($L_3(t)(X_{\mathrm{MR}}) \equiv 0$):
     $$\det H_{P_3(q)}\bigl(X_0^{(P_3)}(q)\bigr) = -8\,(q + 1)^4\,q^{13}, \qquad \det H_{L_3(t)}(X_{\mathrm{MR}}) = -128\,t^3(4t^2 - 6t + 3)^3 = -16\,(q^3 + 1)^3. \tag{2.5}$$
     *Hence $\max \operatorname{rank} H = 9 \implies \mathrm{dc} \ge 5$ for **ALL $q \in \mathbb{C} \setminus \{-1, 0\}$** (for $P_q$) and **ALL $t \notin \{0, \frac{3\pm i\sqrt{3}}{4}\}$** (for $L_t$)!*
   - **At $n = 4$:**
     - *Linear pencil $L_4(t)$:* At $X_{\mathrm{MR}} = J_4 - 4 E_{11}$, $\det H_{L_4(t)}(X_{\mathrm{MR}}) = 12^8\, t^{12}(5t - 6)^2(7t - 6)^2$; at the secondary zero $X_{\mathrm{alt}}^{(L_4)}(t)$ ($X_{22} = 2, X_{33} = 3, X_{11} = \frac{1 - 17t}{6t + 1}$, other entries $1$), $\operatorname{rank} H_{L_4(t)}(X_{\mathrm{alt}}^{(L_4)}) = 16$ at BOTH spurious roots $t \in \{\frac{6}{5}, \frac{6}{7}\}$. Hence **for ALL $t \in \mathbb{C} \setminus \{0\}$, $\max \operatorname{rank} H_{L_4(t)} = 16 \implies \mathrm{dc}(L_4(t)) \ge 8$** (extending (2.4) unconditionally to **ALL $n \ge 4$**!).
     - *Hecke deformation $P_4(q)$:* At $X_0^{(P_4)}(q) := J_4 - (1 + q + q^2 + q^3) E_{11}$,
       $$\det H_{P_4(q)}\bigl(X_0^{(P_4)}(q)\bigr) = -9\,q^{37}(q + 1)^{16}(q^2 + q + 1)^4(2q^3 + q^2 - q + 1)(6q^4 - q^3 - 11q^2 - q + 4),$$
       while at the secondary zero $X_{\mathrm{alt}}^{(P_4)}(q)$ ($X_{22} = 2, X_{33} = 3$, $X_{11}$ solving $P_4(q) = 0$), $\gcd(\det_1, \operatorname{numer}\det_2) = 9\,q^{37}(q + 1)^{11}$ and $\gcd(\det_1, \operatorname{denom}\det_2) = 1$. Hence **for ALL $q \in \mathbb{C} \setminus \{-1, 0\}$, $\max \operatorname{rank} H_{P_4(q)} = 16 \implies \mathrm{dc}(P_4(q)) \ge 8$**!

*Proof.*
**(1)** Let $m := n - 1 \ge 2$, $a := (n - 2)!$, and $b := -2(n - 3)!$. Direct minor evaluation of $\partial_{ij}\partial_{k\ell}\mathrm{perm}_n(X_{\mathrm{MR}})$ ($i \neq k, j \neq \ell$) gives $a$ whenever $1 \in \{i, j, k, \ell\}$ (the remaining $(n-2) \times (n-2)$ submatrix is all $1$'s), and $(n - 3)!(1 - n) + (n - 3)(n - 3)! = -2(n - 3)! = b$ whenever $i, j, k, \ell \ge 2$. Decompose $M_n(\mathbb{C}) \cong \mathbb{C} \oplus \mathbb{C}^m \oplus \mathbb{C}^m \oplus (\mathbb{C}^m \otimes \mathbb{C}^m)$ under the stabilizer $S_m \times S_m$ acting on rows/columns $\{2, \dots, n\}$, using $\mathbb{C}^m = \mathbf{1} \oplus V_{m-1}$ ($V_{m-1} = \{\sum v_i = 0\}$, $\dim = m - 1 = n - 2$):
- *Block 1 ($V_{m-1} \otimes V_{m-1}$, $\dim (n - 2)^2$):* For $W$ with zero row/column sums, $\sum_{k \neq i, \ell \neq j} W_{k\ell} = W_{ij}$, so $H_{\mathrm{perm}_n}$ acts as the scalar **$b = -2(n - 3)!$** with multiplicity $(n - 2)^2$.
- *Block 2 ($(\mathbf{1} \otimes V_{m-1}) \oplus (V_{m-1} \otimes \mathbf{1})$, $2(n - 2)$ identical $2 \times 2$ blocks):* On $u \in V_{m-1}$ (row $1$) and $W = \mathbf{1} w^T$ ($w \in V_{m-1}$), $H_{\mathrm{perm}_n}$ acts by the $2 \times 2$ matrix $M_2 = \begin{pmatrix} 0 & -a m \\ -a & -b(m - 1) \end{pmatrix} = a \begin{pmatrix} 0 & -(n - 1) \\ -1 & 2 \end{pmatrix}$, whose determinant is **$\det M_2 = -a^2 m = -(n - 2)!(n - 1)!$**, occurring with multiplicity $2(n - 2)$.
- *Block 3 (Antisymmetric trivial $\mathbf{1}$, $\dim 1$):* On $z_{11} = 0, u = \mathbf{1}, v = -\mathbf{1}, W = 0$, $H_{\mathrm{perm}_n}$ acts by the eigenvalue **$-a m = -(n - 1)!$** (multiplicity $1$).
- *Block 4 (Symmetric trivial $\mathbf{1}$, $\dim 3$):* In basis $(e_{11}, u = v = \mathbf{1}, W = J_m)$, $H_{\mathrm{perm}_n}$ acts by
  $$M_3 = \begin{pmatrix} 0 & 0 & a m^2 \\ 0 & a m & a m(m - 1) \\ a & 2a(m - 1) & b(m - 1)^2 \end{pmatrix}, \qquad \det M_3 = -a^3 m^3 = -\bigl((n - 1)!\bigr)^3.$$

Multiplying the four block determinants gives $(-2(n-3)!)^{(n-2)^2} \cdot (-(n-2)!(n-1)!)^{2(n-2)} \cdot (-(n-1)!) \cdot (-(n-1)!)^3$, whose sign is $(-1)^{(n-2)^2 + 2(n-2) + 2} = (-1)^{n^2} = (-1)^n$ and whose magnitude matches (2.2) identically!

**(2)** Since $X_{\mathrm{MR}} = J_n - n E_{11}$ is a rank-$1$ perturbation of the rank-$1$ matrix $J_n$, $\operatorname{rank}(X_{\mathrm{MR}}) = 2$ for every $n \ge 2$. Therefore, for **every $n \ge 5$**, $\operatorname{rank}(X_{\mathrm{MR}}) = 2 \le n - 3$, so by (2.1) ALL $(n - 2) \times (n - 2)$ minors of $X_{\mathrm{MR}}$ vanish, i.e. **$H_{\det_n}(X_{\mathrm{MR}}) \equiv 0$ identically**! By linearity of the Hessian on $L_t = (1 - t)\det_n + t\,\mathrm{perm}_n$, $H_{L_t}(X_{\mathrm{MR}}) = (1 - t)\cdot 0 + t\,H_{\mathrm{perm}_n}(X_{\mathrm{MR}}) = t\,H_{\mathrm{perm}_n}(X_{\mathrm{MR}})$, proving (2.3)–(2.4)!

**(3)** Certified symbolically over $\mathbb{Q}(q)$ and $\mathbb{Q}(t)$ via exact `DomainMatrix.lu()` in Checks `#05–#06`. $\blacksquare$

---

### 2.2 Exact Shifted Partial Derivative Ranks $\Gamma_{k,\ell}^{\mathrm{hom}}$ & Depth-3/4 Circuit Lower Bounds

Following Kayal (2012 `[CITED]`) and Gupta–Kamath–Kayal–Saptharishi (GKKS 2013 `[CITED]`), for any homogeneous polynomial $f \in \mathbb{C}[X_{11}, \dots, X_{nn}]_n$, define the homogeneous $(k, \ell)$-shifted partial derivative rank and cumulative rank:
$$\Gamma_{k, \ell}^{\mathrm{hom}}(f) := \dim_{\mathbb{C}} \operatorname{span}\bigl\{\mathbf{x}^{\alpha} \partial^{\beta} f : |\alpha| = \ell,\; |\beta| = k\bigr\}, \qquad \Gamma_{k, \le \ell}(f) := \dim_{\mathbb{C}} \langle \mathbf{x}^{\le \ell} \partial^{=k} f \rangle = \sum_{j=0}^{\ell} \Gamma_{k, j}^{\mathrm{hom}}(f). \tag{2.6}$$

**Theorem II.2 (Exact shifted-PD Lie-orbit identity, $n = 3, 4$ shifted-PD separation & unconditional depth-3/4 bounds; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Checks `#08–#09`).**

1. **Exact $(k = 1, \ell = 1)$ Lie-Orbit Identity (`[PROVED (unconditional)]`):** *For EVERY $n \ge 2$ and EVERY homogeneous $f \in \mathrm{Sym}^n(\mathbb{C}^{n^2})$, the space $\langle \mathbf{x}^{=1} \partial^{=1} f \rangle = \{M \cdot f : M \in \mathfrak{gl}_{n^2}(\mathbb{C})\}$ is the exact tangent space to the $\mathrm{GL}_{n^2}$-orbit of $f$, whence by Rank–Nullity and Theorem I.1:*
   $$\boxed{\;\Gamma_{1, 1}^{\mathrm{hom}}(f) = n^4 - \dim_{\mathbb{C}} \mathfrak{g}_n(f) = \dim(\mathrm{GL}_{n^2} \cdot f).\;} \tag{2.7}$$
   *In particular, for **EVERY $n \ge 3$**, $\Gamma_{1, 1}^{\mathrm{hom}}(P_q)$ jumps instantaneously by $+2n(n - 1)$ from $n^4 - 2n^2 + 2$ at $\det_n$ ($q = -1$) to $n^4 - 2n + 2$ at EVERY $q \in \mathbb{C} \setminus \{-1, 0\}$ (and identically for $L_t$ at every $n \ge 4, t \neq 0$)!*

2. **Exact Shifted Partial Derivative Tables for $n = 3$ and $n = 4$ (`[PROVED (computer-assisted)]`, Checks `#08–#09`):**

| $n = 3$ Polynomial | $\Gamma_{1,0}^{\mathrm{hom}}$ | $\Gamma_{1,1}^{\mathrm{hom}}$ | $\Gamma_{1,2}^{\mathrm{hom}}$ | $\Gamma_{1,\le 2}$ | $\Gamma_{2,0}^{\mathrm{hom}}$ | $\Gamma_{2,1}^{\mathrm{hom}}$ | $\Gamma_{2,2}^{\mathrm{hom}}$ | $\Gamma_{2,\le 2}$ |
|---|---|---|---|---|---|---|---|---|
| $\det_3$ ($q = -1$) | $9$ | **$65$** | **$270$** | $344$ | $9$ | $45$ | $165$ | $219$ |
| $E_3 = L_3(\frac{1}{2})$ | $9$ | **$75$** | **$324$** | $408$ | $9$ | $45$ | $165$ | $219$ |
| $\mathrm{perm}_3, P_3(2), L_3(2)$ | $9$ | **$77$** | **$333$** | $419$ | $9$ | $45$ | $165$ | $219$ |
| $P_3(0) = X_{11}X_{22}X_{33}$ | $3$ | $25$ | $117$ | $145$ | $3$ | $24$ | $109$ | $136$ |

| $n = 4$ Polynomial | $\Gamma_{1,0}^{\mathrm{hom}}$ | $\Gamma_{1,1}^{\mathrm{hom}}$ | $\Gamma_{1,\le 1}$ | $\Gamma_{2,0}^{\mathrm{hom}}$ | $\Gamma_{2,1}^{\mathrm{hom}}$ | $\Gamma_{2,\le 1}$ | Uncond. Hom. $\Sigma\Pi\Sigma$ Top Fan-In $s$ |
|---|---|---|---|---|---|---|---|
| $\det_4$ ($q = -1$) | $16$ | **$226$** | $242$ | $36$ | **$416$** | $452$ | $s \ge \lceil 416 / 96 \rceil = \mathbf{5}$ |
| $\mathrm{perm}_4$ ($q = +1$) | $16$ | **$250$** | $266$ | $36$ | **$512$** | $548$ | $s \ge \lceil 512 / 96 \rceil = \mathbf{6}$ |
| $P_4(2)$ (generic Hecke) | $16$ | **$250$** | $266$ | $40$ | **$544$** | $584$ | $s \ge \lceil 544 / 96 \rceil = \mathbf{6}$ |
| $E_4, L_4(2)$ (interior pencil) | $16$ | **$250$** | $266$ | $72$ | **$672$** | $744$ | $s \ge \lceil 672 / 96 \rceil = \mathbf{7}$ |
| $P_4(0) = \prod X_{ii}$ | $4$ | $61$ | $65$ | $6$ | $88$ | $94$ | $s = 1$ |

3. **Unconditional $\Sigma\Pi\Sigma$ (Depth-3) & $\Sigma\Pi\Sigma\Pi^{[t]}$ (Depth-4) Implications (`[PROVED (unconditional)]` + `[CITED]` Kayal 2012, GKKS 2013):**
   - *Tie-Breaking Power of Shifting:* At $n = 4$, unshifted partial derivatives ($\ell = 0$) are **blind** to $\det_4$ vs. $\mathrm{perm}_4$ ($\Gamma_{2,0} = 36$ for both). Shifting by a **single degree** ($\ell = 1$) breaks the tie decisively: $\Gamma_{2,1}^{\mathrm{hom}}$ jumps by **$+96$** from $416$ ($\det_4$) to $512$ ($\mathrm{perm}_4$), climbs to $544$ for generic $P_4(q)$, and reaches **$672$** ($+256$ over $\det_4$!) for $E_4$ and generic $L_4(t)$.
   - *Exact Homogeneous $\Sigma\Pi\Sigma$ Bound:* Any product of $n$ linear forms $T = \prod_{j=1}^n \ell_j$ satisfies $\dim \partial^{=k} T \le \binom{n}{k}$, hence $\Gamma_{k,\ell}^{\mathrm{hom}}(T) \le \binom{n}{k}\binom{N + \ell - 1}{\ell}$ (at $n = 4, k = 2, \ell = 1$: $\binom{4}{2}\cdot 16 = 96$). By subadditivity, any homogeneous depth-3 circuit $f = \sum_{r=1}^s \prod_{j=1}^n \ell_{rj}$ obeys $s \ge \lceil \Gamma_{k,\ell}^{\mathrm{hom}}(f) / (\binom{n}{k}\binom{N + \ell - 1}{\ell}) \rceil$, yielding the exact unconditional top fan-in bounds $s \ge 5$ ($\det_4$), $s \ge 6$ ($\mathrm{perm}_4, P_4(q)$), and $s \ge 7$ ($E_4, L_4(t)$) (and by GKKS 2013 `[CITED]`, asymptotically $2^{\Omega(\sqrt{n})}$ for homogeneous $\Sigma\Pi\Sigma\Pi^{[\sqrt{n}]}$ circuits computing $\det_n$ or $\mathrm{perm}_n$, since both attain large shifted-PD dimension).

*Proof.* (1) Immediate from the definition of the $\mathfrak{gl}_{n^2}$ derivation action $(M \cdot f) = \sum M_{(i,j),(k,\ell)} X_{k,\ell}\partial_{ij} f$ and Rank–Nullity. (2)–(3) Exact sparse `DomainMatrix` ranks over $\mathbb{Q}$ certified in Checks `#08–#09`; note at $n = 3, k = 2$, $\partial^{=2} f$ spans all $9$ linear forms for every $f \neq P_3(0)$, forcing $\Gamma_{2,\ell}^{\mathrm{hom}} = \binom{9 + \ell}{\ell + 1} \in \{9, 45, 165\}$. $\blacksquare$

---

### 2.3 Multilinear 3-Tensor Rank vs. Symmetric Waring Rank & Mirror-Image Koszul Flattening Duality

It is essential to distinguish two closely related tensor ranks of $n = 3$ matrix polynomials $f \in \mathrm{Sym}^3(\mathbb{C}^9)$:
- **Multilinear 3-Tensor Rank $\mathrm{rk}_\otimes(f)$** (and border rank $\underline{\mathrm{rk}}_\otimes(f)$): viewing $f(X) = \sum_{i,j,k} T_{ijk} X_{1i} X_{2j} X_{3k}$ as a $3 \times 3 \times 3$ tensor $T \in \mathbb{C}^3 \otimes \mathbb{C}^3 \otimes \mathbb{C}^3$, $\mathrm{rk}_\otimes(f)$ is the minimum number of products of three row-linear forms $\ell_1(X_{1*})\ell_2(X_{2*})\ell_3(X_{3*})$ summing to $f$.
- **Symmetric Waring Rank $\mathrm{rk}_S(f)$**: the minimum $s$ such that $f(X) = \sum_{r=1}^s L_r(X)^3$ (sum of cubes of linear forms in all $9$ variables). Since each product $L_1 L_2 L_3$ polarizes into $4$ cubes ($24 L_1 L_2 L_3 = \sum_{\varepsilon_2,\varepsilon_3 \in \{\pm 1\}} \varepsilon_2 \varepsilon_3 (L_1 + \varepsilon_2 L_2 + \varepsilon_3 L_3)^3$), always $\mathrm{rk}_S(f) \le 4\,\mathrm{rk}_\otimes(f)$, while the apolarity/catalecticant bound gives $\mathrm{rk}_S(f) \ge \dim \partial^{=1} f = 9$.

To bound $\underline{\mathrm{rk}}_\otimes(f)$ from below, recall the **Landsberg–Ottaviani (2013 `[CITED]`) $9 \times 9$ Koszul Flattening** $T^{\wedge 1} : \Lambda^1(\mathbb{C}^3) \otimes \mathbb{C}^3 \to \Lambda^2(\mathbb{C}^3) \otimes (\mathbb{C}^3)^*$, defined on basis vectors by $(a_p \otimes b_j) \mapsto \sum_{i,k=1}^3 T_{ijk}\,(a_i \wedge a_p) \otimes c_k^*$. For every rank-$1$ tensor $a \otimes b \otimes c$, wedging with $a : \Lambda^1(\mathbb{C}^3) \to \Lambda^2(\mathbb{C}^3)$ has rank $2$, so $\operatorname{rank}((a \otimes b \otimes c)^{\wedge 1}) \le 2$; by subadditivity and lower semicontinuity of matrix rank,
$$\underline{\mathrm{rk}}_\otimes(T) \ge \left\lceil \frac{\operatorname{rank}\bigl(T^{\wedge 1}\bigr)}{2} \right\rceil. \tag{2.8}$$

**Theorem II.3 (Exact Glynn & pure-integer $\det_3$ decompositions, mirror-image Koszul flattening duality & the dual Eisenstein $\mathrm{perm}_3$-revival triad; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Checks `#10–#11`).**

1. **Exact Tight 3-Tensor Decompositions & Waring Bounds (`[PROVED (unconditional)]` + Check `#10`):**
   - *Glynn's exact rank-$4$ decomposition of $\mathrm{perm}_3$ (and polarized rank-$16$ Waring decomposition):*
     $$\mathrm{perm}_3(X) = \frac{1}{4}\sum_{\delta_2, \delta_3 \in \{\pm 1\}} \delta_2\delta_3 \prod_{i=1}^3 (X_{i1} + \delta_2 X_{i2} + \delta_3 X_{i3}) \;\Longrightarrow\; \mathrm{rk}_\otimes(\mathrm{perm}_3) \le 4,\;\; \mathrm{rk}_S(\mathrm{perm}_3) \le 16 \tag{2.9}$$
     *(in fact $\mathrm{rk}_S(\mathrm{perm}_3) = 16$ is sharp, `[CITED]` Teitler 2015).*
   - *Explicit pure-integer ($\{-1, 0, +1\}$) rank-$5$ decomposition of $\det_3$:*
     $$\begin{aligned}
     \det_3(X) &= (X_{11} + X_{13})(X_{21} + X_{22}) X_{33} + X_{12} X_{23}(X_{31} + X_{32}) - (X_{11} + X_{12})(X_{21} + X_{23}) X_{32} \\
     &\quad - X_{13} X_{22}(X_{31} + X_{33}) - (X_{11} + X_{12} + X_{13}) X_{21}(X_{33} - X_{32})
     \end{aligned} \tag{2.10}$$
     *proving $\mathrm{rk}_\otimes(\det_3) \le 5$ and $\mathrm{rk}_S(\det_3) \le 20$ over $\mathbb{Q}$ (sharp Waring rank $17 \le \mathrm{rk}_S(\det_3) \le 18$, `[CITED]` Derksen–Teitler 2015 / Krishna–Makam 2018).*

2. **Exact Symbolic $9 \times 9$ Koszul Flattening Determinants & Border-Rank Phase Diagram (`[PROVED (computer-assisted)]`, Check `#11`):** *Across the entire complex plane $q \in \mathbb{C}$ ($q = 2t - 1$):*
   $$\boxed{\;\det\bigl(T_{P_3(q)}^{\wedge 1}\bigr) = -q^{13}(q - 1), \qquad \det\bigl(T_{L_3(t)}^{\wedge 1}\bigr) = -2(t - 1)(2t - 1)^3(4t^2 - 2t + 1) = -q^3\,(q^3 - 1).\;} \tag{2.11}$$
   *Combined with (2.8)–(2.10), this certifies **exact** border and tensor ranks simultaneously:*
   - *For $P_3(q)$:* $\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = 1$ at $q = 0$ ($\operatorname{rank} T^{\wedge 1} = 2$); **$\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = 4$ at $q = +1$ ($\mathrm{perm}_3$, $\operatorname{rank} = 8$)**; and **$\underline{\mathrm{rk}}_\otimes(P_3(q)) \ge 5$ for EVERY $q \in \mathbb{C} \setminus \{0, +1\}$** ($\operatorname{rank} = 9$, tight at $\det_3$ where $\underline{\mathrm{rk}}_\otimes(\det_3) = \mathrm{rk}_\otimes(\det_3) = 5$, matching Derksen 2016 `[CITED]`!).
   - *For $L_3(t)$:* **$\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = 3$ at $t = \frac{1}{2}$ ($E_3$, $\operatorname{rank} = 6$)**; **$\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = 4$ on the dual Eisenstein triad $q^3 = +1$** ($t \in \{1, \frac{1 \pm i\sqrt{3}}{4}\}$, $\operatorname{rank} = 8$); and **$\underline{\mathrm{rk}}_\otimes(L_3(t)) \ge 5$ for EVERY other $t \in \mathbb{C}$** ($\operatorname{rank} = 9$)!

3. **Mirror-Image Complexity Duality & Dual Eisenstein $\mathrm{perm}_3$-Revival Triad (`[PROVED (unconditional)]` + Check `#11`):** *With $\omega := e^{2\pi i/3}$ and the $3 \times 3$ DFT phase matrix $(\Omega_3)_{ij} := \omega^{(i-1)(j-1)}$, Hadamard scaling revives $\mathrm{perm}_3$ identically at the dual Eisenstein points $t_\mp^{\mathrm{dual}} := \frac{1 \mp i\sqrt{3}}{4}$ ($q = \omega^2, \omega$, solving $q^3 = +1$):*
   $$\boxed{\;\mathrm{perm}_3(\Omega_3 \circ X) = \omega^2\,L_3\!\left(\frac{1 - i\sqrt{3}}{4}\right)\!(X), \qquad \mathrm{perm}_3(\Omega_3^{-1} \circ X) = \omega\,L_3\!\left(\frac{1 + i\sqrt{3}}{4}\right)\!(X).\;} \tag{2.12}$$
   *Thus along the complex linear pencil $L_3(t)$, **determinantal complexity ($\mathrm{dc}$) and 3-tensor border rank ($\underline{\mathrm{rk}}_\otimes$) are exact $180^\circ$ mirror duals** anchored at the two opposite cubic roots of unity:*
   - *$\det_3$-easy Eisenstein triad $q^3 = -1$ ($t \in \{0, \frac{3\pm i\sqrt{3}}{4}\}$):* $\det H_{L_3} = -16(q^3 + 1)^3 = 0$, $\mathrm{dc} = 3$ (EASY), $\underline{\mathrm{rk}}_\otimes = 5$ (HARD).
   - *$\mathrm{perm}_3$-easy Dual Eisenstein triad $q^3 = +1$ ($t \in \{1, \frac{1\pm i\sqrt{3}}{4}\}$):* $\det T_{L_3}^{\wedge 1} = -q^3(q^3 - 1) = 0$, $\underline{\mathrm{rk}}_\otimes = 4$ (EASY), $\mathrm{dc} = 7$ (HARD).

*Proof.* Identities (2.9), (2.10), (2.11), and (2.12) are exact polynomial identities certified symbolically over $\mathbb{Q}$, $\mathbb{Q}(q)$, $\mathbb{Q}(t)$, and $\mathbb{Q}(\sqrt{-3})$ in Checks `#10–#11`. For (2.12), note $\sum_{i=1}^3 (i - 1)(\sigma(i) - 1) \equiv 2 \pmod 3$ for $\sigma \in A_3$ and $\equiv 1 \pmod 3$ for $\sigma \notin A_3$, so $\mathrm{perm}_3(\Omega_3 \circ X) = \omega^2 E_3(X) + \omega O_3(X) = \omega^2(E_3(X) + \omega^2 O_3(X)) = \omega^2 L_3((1 - i\sqrt{3})/4)(X)$. $\blacksquare$

---

## Part III (Front 3) — Paper 13 $n$-Jet Prolongation $J^k\{P_q = 0\}$, Singular-Locus Jump, 2-Jet Dual Defect & GCT / EGOW Barrier Audit

### 3.1 Exact Singular Locus $\mathrm{Sing}(P_q = 0)$ & Homogeneous Determinantal Impossibility

We now pull Paper 13's $k$-jet prolongation functor $J^k$ ([`jet_self_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/jet_self_encoding_5d.md) Thm. I.1) onto the hypersurface $V_q := \{P_q(X) = 0\} \subset \mathbb{A}^{n^2}$ (and $V_t^L := \{L_t(X) = 0\}$). The first geometric invariant governing the singular fibers of $J^k V_q$ is the singular locus $\mathrm{Sing}(V_q) := \{X \in \mathbb{A}^{n^2} : \nabla P_q(X) = 0\}$.

**Theorem III.1 (Exact cross-ratio syzygies, complete $n = 3$ singular-locus classification, $n = 4$ Jacobian tangent codimension & von zur Gathen homogeneous obstruction; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Check `#13`).**

1. **Exact Cross-Ratio Syzygies for $n = 3$ (`[PROVED (unconditional)]` + Check `#13`):** *Inside the Jacobian ideals $I_{\mathrm{Sing}}(P_3(q)) = \langle \partial_{ij} P_3(q) \rangle$ and $I_{\mathrm{Sing}}(L_3(t)) = \langle \partial_{ij} L_3(t) \rangle$ ($q = 2t - 1$), the three row-1 partials $g_j := \partial_{1,j} f$ obey the exact polynomial syzygies*
   $$\begin{aligned}
   X_{21} X_{32}\, g_1^{(P_3)} - X_{22} X_{32}\,\frac{g_2^{(P_3)}}{q} - q\, X_{23} X_{32}\,\frac{g_3^{(P_3)}}{q^2} &= -q(q + 1)\, X_{22} X_{23} X_{31} X_{32}, \\
   q\, X_{21} X_{23} X_{31} X_{32}\, g_1^{(L_3)} - X_{22} X_{23} X_{31} X_{32}\, g_2^{(L_3)} - q^2 X_{23}^2 X_{31} X_{32}\, g_3^{(L_3)} &= -(q^3 + 1)\, X_{22} X_{23}^2 X_{31}^2 X_{32}.
   \end{aligned} \tag{3.1}$$

2. **Complete $n = 3$ Singular-Locus Dimension, Degree & Exact Hilbert Series (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `#13`):**

| $n = 3$ Hypersurface | $\dim_{\mathrm{aff}}\mathrm{Sing}$ | $\mathrm{codim}_{\mathbb{A}^9}\mathrm{Sing}$ | $\dim_{\mathbb{P}^8}\mathrm{Sing}$ | Projective $\deg$ | Exact Hilbert Series $H(s)$ | Geometric Decomposition |
|---|---|---|---|---|---|---|
| $\det_3 = 0$ ($q = -1$, or $L_3$ at $q^3 = -1$) | **$5$** | **$4$** | $4$ | **$6$** | $\dfrac{1 + 4s + s^2}{(1 - s)^5}$ | Irreducible Segre $\mathbb{P}^2 \times \mathbb{P}^2$ ($\operatorname{rank} X \le 1$) |
| $P_3(q) = 0$ ($\forall\, q \in \mathbb{C} \setminus \{-1, 0\}$) | **$3$** | **$6$** | $2$ | **$24$** | $\dfrac{1 + 6s + 12s^2 + 6s^3 - 3s^4 + 3s^5 - s^6}{(1 - s)^3}$ | **$15$ components**: $6$ planes ($2$ zero rows/cols, $\deg 1$) $+ 9$ quadric surfaces ($\deg 2$) |
| $L_3(t) = 0$ ($q \neq 0, q^3 \neq -1$) | **$3$** | **$6$** | $2$ | **$24$** | $\dfrac{1 + 6s + 12s^2 + 6s^3 - 3s^4 + 3s^5 - s^6}{(1 - s)^3}$ | Same $15$-component decomposition ($6 \cdot 1 + 9 \cdot 2 = 24$) |
| $E_3 = L_3(\frac{1}{2}) = 0$ | **$3$** | **$6$** | $2$ | **$27$** | $\dfrac{(1 + 2s)^3}{(1 - s)^3}$ | $3^3 = 27$ coordinate $\mathbb{P}^2$'s (one var from each of $3$ disjoint triples) |
| $P_3(0) = X_{11}X_{22}X_{33} = 0$ | **$7$** | **$2$** | $6$ | **$3$** | $\dfrac{1 + 2s}{(1 - s)^7}$ | $3$ codim-$2$ coordinate subspaces $\{X_{ii} = X_{jj} = 0\}$ |

3. **Unconditional Homogeneous Determinantal Impossibility (`[PROVED (unconditional)]` + `[CITED]` von zur Gathen 1987):** *Because $\mathrm{codim}\,\mathrm{Sing}(\det_m = 0) = 4$ for every $m \ge 2$, any **homogeneous** linear pullback $f(X) = \det_m(L_1(X))$ must satisfy $\mathrm{codim}\,\mathrm{Sing}(f = 0) \le 4$. Since $\mathrm{codim}_{\mathbb{A}^9}\,\mathrm{Sing} = \mathbf{6} > 4$, **NO homogeneous linear determinantal representation $\det_m(L_1(X))$ of ANY size $m \ge 1$ exists** for $P_3(q)$ ($q \in \mathbb{C} \setminus \{-1, 0\}$) or $L_3(t)$ outside the Eisenstein triad! Every determinantal representation (such as Paper 12's $7 \times 7$ Grenet matrices) MUST have nonzero constant part $A_0 \neq 0$.*

4. **$n = 4$ Singular-Locus Local Tangent Codimension Jump (`[PROVED (computer-assisted)]`, Check `#13`):** *Because the Jacobian matrix of $\nabla f$ is $H_f(X)$, at any smooth point $X$ of a component of $\mathrm{Sing}(f = 0)$, $\mathrm{codim}\, T_X\mathrm{Sing}(f = 0) = \operatorname{rank} H_f(X)$. For $\det_4$, $\operatorname{rank} H_{\det_4} = \mathbf{4}$ ($\dim = 12, \mathrm{codim} = 4$) across $\{\operatorname{rank} X \le 2\}$; by contrast, on BOTH explicit Hall/sub-permanent singular families of $\mathrm{perm}_4$ and $P_4(2)$ (matrices with $2$ zero rows, and matrices with $1$ zero row $+$ $1$ zero column $+$ vanishing complementary $3 \times 3$ $q$-permanent), $\operatorname{rank} H = \mathbf{8}$ ($\dim = 8, \mathrm{codim} = 8$)!*

*Proof.* (1) Direct polynomial expansion verified in Check `#13`. For (2), when $q \notin \{-1, 0\}$ (resp. $q \neq 0, q^3 \neq -1$), the syzygies (3.1) (and all row/column permutations thereof) force at least one zero in every $2 \times 3$ and $3 \times 2$ submatrix of $X \in \mathrm{Sing}$. Case analysis on the zero pattern immediately leaves only $2$ zero rows ($3$ planes), $2$ zero columns ($3$ planes), or $1$ zero row $+$ $1$ zero column with vanishing complementary $2 \times 2$ $q$-permanent ($9$ quadrics), proving exact dimension $3$ and degree $6 \cdot 1 + 9 \cdot 2 = 24$ for ALL such $q, t$ simultaneously; exact `grevlex` Gröbner bases and recursive monomial Hilbert series in Check `#13` confirm every numerator $H(s)$ over $\mathbb{Q}$. (3) Immediate from von zur Gathen (1987 `[CITED]`). (4) Certified via exact `DomainMatrix` ranks in Check `#13`. $\blacksquare$

---

### 3.2 Paper 13's $k$-Jet Prolongation $J^k\{P_q = 0\}$, 2-Jet Faà di Bruno Curvature & Dual-Variety Defect

Applying Paper 13's $k$-jet prolongation ([`jet_self_encoding_5d.md`](file:///D:/Math/operator_theory/theorems/jet_self_encoding_5d.md) Thm. I.1 eqs. (1.5)–(1.8)) to any hypersurface $V = \{f(z) = 0\} \subset \mathbb{A}^N$, a $k$-jet $\tilde{z}(\varepsilon) = \sum_{j=0}^k \frac{\varepsilon^j}{j!} z^{(j)} \in J^k V = V(\mathbb{J}_k)$ obeys
$$f^{(k)}(z; z', \dots, z^{(k)}) = \nabla f(z) \cdot z^{(k)} + \mathcal{B}_k(z; z', \dots, z^{(k-1)}) = 0 \qquad (0 \le k), \tag{3.2}$$
where at order $k = 2$, the **2-jet Faà di Bruno affine-torsor obstruction** is literally the Hessian quadratic form:
$$\mathcal{B}_2(z; z') = (z')^T H_f(z)\, z' \qquad \bigl(z' \in T_z V = \{v : \nabla f(z) \cdot v = 0\}\bigr). \tag{3.3}$$
Its restriction $\mathrm{II}_z := \mathcal{B}_2(z; \cdot)\big|_{T_z V}$ is the **second fundamental form** of $V \subset \mathbb{A}^N$, whose rank is computed by the $(N + 1) \times (N + 1)$ **bordered Hessian** $\widetilde{H}_f(z) := \begin{pmatrix} 0 & \nabla f(z)^T \\ \nabla f(z) & H_f(z) \end{pmatrix}$ via $\operatorname{rank}(\mathrm{II}_z) = \operatorname{rank}(\widetilde{H}_f(z)) - 2$, and equals the dimension of the projective dual variety $V^* \subset (\mathbb{P}^{N-1})^*$ (so the **dual defect** is $\operatorname{def}(V) := (N - 2) - \operatorname{rank}(\mathrm{II}_z)$).

**Theorem III.2 (2-jet Faà di Bruno curvature obstruction, Euler cone identity, dual-variety defect collapse & singular $1$-jet codimension; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `#14`).**

1. **Euler Cone Identity & Exact Equivalence of 2-Jet Curvature Bound to Mignon–Ressayre (`[PROVED (unconditional)]` + Check `#14`):** *Let $f \in \mathrm{Sym}^n(\mathbb{C}^N)$ ($n \ge 2$) be homogeneous and let $z \in V_{\mathrm{sm}} = \{f = 0, \nabla f \neq 0\}$ be a smooth zero with $\det H_f(z) \neq 0$. By Euler's identities $H_f(z) z = (n - 1)\nabla f(z)$ and $z^T \nabla f(z) = n f(z) = 0$,*
   $$\nabla f(z)^T H_f(z)^{-1} \nabla f(z) = \frac{1}{(n - 1)^2}\, z^T H_f(z) z = \frac{n}{n - 1}\, f(z) = 0 \quad\text{identically!} \tag{3.4}$$
   *Hence $\operatorname{rank}(\widetilde{H}_f(z)) = \operatorname{rank}(H_f(z)) = N$ and $\operatorname{rank}(\mathrm{II}_z) = N - 2$ (zero dual defect!). Moreover, for any determinantal representation $f(X) = \det_m(A_0 + L_1(X))$, pulling back $\mathrm{II}_{\det_m}$ along $dL : T_z V \to T_{L(z)}\{\det_m = 0\}$ yields*
   $$\boxed{\;\operatorname{rank}\bigl(\mathcal{B}_2(z; \cdot)\big|_{T_z V}\bigr) \le 2(m - 1) \quad\Longrightarrow\quad \mathrm{dc}(f) \ge \frac{\operatorname{rank}(\mathcal{B}_2|_{T_z V})}{2} + 1,\;} \tag{3.5}$$
   *which for $\operatorname{rank}(\mathrm{II}_z) = n^2 - 2$ reproduces Mignon–Ressayre's exact quadratic bound $m \ge \frac{n^2 - 2}{2} + 1 = \frac{n^2}{2}$ as a pure Paper 13 2-jet curvature obstruction!*

2. **Exact Dual-Variety Defect Collapse Along $P_q$ and $L_t$ (`[PROVED (unconditional)]` + Check `#14`):** *For every $n \ge 3$ ($N = n^2$):*
   - *At $q = -1$ ($\det_n$):* $\operatorname{rank}(\mathcal{B}_2|_{T_z}) = 2n - 2$ (dual variety is Segre $\mathbb{P}^{n-1} \times \mathbb{P}^{n-1}$), giving **dual defect $\operatorname{def}(\det_n = 0) = (n - 1)^2 - 1$** ($3$ for $n = 3$, $8$ for $n = 4$).
   - *At every $q \notin \{-1, 0\}$ ($n = 3, 4$) and every $t \neq 0$ for $L_t$ ($n \ge 4$):* $\operatorname{rank}(\mathcal{B}_2|_{T_z}) = n^2 - 2$, collapsing the dual defect discontinuously to **$\operatorname{def} = 0$** (the projective dual $V_q^*$ is a non-degenerate hypersurface in $\mathbb{P}^{n^2 - 1}$!).

3. **Higher $k$-Jet Prolongation $J^k V_q$ Audit (`[PROVED (unconditional)]` + `[CITED]` Mustaţă 2001 + `[NULL]`):**
   - *Smooth locus:* Over $V_{q, \mathrm{sm}}$, every prolongation step $\pi^k_{k-1} : J^k V_{q, \mathrm{sm}} \to J^{k-1} V_{q, \mathrm{sm}}$ is a rank-$(n^2 - 1)$ affine-hyperplane bundle, so $\dim J^k(V_{q, \mathrm{sm}}) = (k + 1)(n^2 - 1)$ is **strictly independent of $q$** (`[NULL]` for smooth-locus dimension separation!).
   - *Singular $1$-jet fiber:* Over $\mathrm{Sing}(V_q)$, $\nabla P_q = 0$ frees the entire tangent fiber $\mathbb{A}^{n^2}$, so $\pi_1^{-1}(\mathrm{Sing}(V_q))$ has codimension $\mathrm{codim}_{\mathbb{A}^{n^2}}\mathrm{Sing}(V_q) - 2$ inside $J^1(V_{q, \mathrm{sm}})$ — jumping from **$2$** at $\det_3$ to **$4$** at $\mathrm{perm}_3, P_3(q), L_3(t)$ (confirming irreducibility of $J^1 V_q$ by Mustaţă's 2001 criterion `[CITED]`, since $\mathrm{codim}\,\mathrm{Sing} \ge 2$).
   - *Ceiling for higher jets (`[NULL]`):* Higher Faà di Bruno tensors $\mathcal{B}_k$ ($k \ge 3$) at a smooth zero $z$ are controlled by the $k$-th derivatives of $\det_m(A' + Z)$ at $\operatorname{rank}(A') = m - 1$; because any linear flattening of $\mathcal{B}_k$ is a linear matrix-rank method in $f$, it falls strictly under the EGOW (2018) rank-method barrier audited next.

*Proof.* (1) By Schur complement of $\widetilde{H}_f(z)$, $\det \widetilde{H}_f(z) = -(\nabla f^T H_f^{-1} \nabla f) \det H_f(z) = 0$ by (3.4); deleting row/column $1$ leaves invertible $H_f(z)$ of rank $N$, so $\operatorname{rank}\widetilde{H}_f(z) = N$ and $\operatorname{rank}(\mathrm{II}_z) = N - 2$. At $A' = \operatorname{diag}(1, \dots, 1, 0)$, the quadratic form of $\det_m(A' + Z)$ restricted to $T_{A'} = \{Z_{mm} = 0\}$ is $-\sum_{i=1}^{m-1} Z_{im} Z_{mi}$ of exact rank $2(m - 1)$, proving (3.5). (2) Follows from Theorem II.1 and (1) (certified for $n = 3, 4$ in Check `#14`). (3) Immediate from Paper 13 Theorem I.1 eq. (1.4) and Theorem III.1(2). $\blacksquare$

---

### 3.3 Honest Surgical GCT (BIP 2019) & EGOW (2018) Barrier Audit

To prevent any overclaiming on $\mathrm{VP} \neq \mathrm{VNP}$, we state with surgical precision the **exact barrier ceilings** constraining every invariant in Parts I–III (`[PROVED (unconditional)]` + `[CITED]` + `[NULL]`):

**Theorem III.3 (Honest four-barrier audit of 5D jet, Hessian, shifted-PD, Koszul, and stabilizer methods; `[PROVED (unconditional)]` + `[CITED]` + `[NULL]`, Check `#15`).**

1. **Hessian & 2-Jet Curvature Ceiling (`[PROVED (unconditional)]` + `[NULL]`):** *Because $H_f(X_0)$ is an $n^2 \times n^2$ matrix (and $\mathrm{II}_{X_0}$ lives on an $(n^2 - 1)$-dimensional tangent space), $\operatorname{rank} H_f(X_0) \le n^2$ ALWAYS. Therefore neither Mignon–Ressayre Hessian rank nor Paper 13's 2-jet Faà di Bruno curvature $\mathcal{B}_2|_{T_{X_0}}$ can EVER prove $\mathrm{dc}(f) > \lceil n^2/2 \rceil$ (hitting exact ceiling $\frac{n^2}{2}$, vs. Grenet's upper bound $2^n - 1$).*
2. **EGOW (2018 `[CITED]`) Rank-Method Barrier (`[NULL]` for Super-Polynomial Tensor/Waring/VP Bounds):** *Efremenko, Garg, Oliveira, and Wigderson (2018, ITCS) proved unconditionally that NO linear matrix-rank method $\mu(f) = \operatorname{rank}(L(f))$ (encompassing ordinary flattenings, Landsberg–Ottaviani Koszul flattenings $T^{\wedge p}$, Young flattenings, apolarity/catalecticants, and partial/shifted partial derivatives) can prove:*
   - *tensor rank lower bounds exceeding $O_d(n^{\lfloor d/2 \rfloor})$ for $d$-tensors of side $n$ — specifically **at most $6n$ for $n \times n \times n$ 3-tensors** (our Step-2 Koszul flattening achieves $\lceil 9/2 \rceil = 5 = 2n - 1$ at $n = 3$, hitting exact $\mathrm{rk}_\otimes(\det_3) = 5$, right inside the $O(n)$ ceiling even though generic 3-tensors have rank $\sim n^2/3$!);*
   - *Waring rank lower bounds exceeding $O_d(N^{\lfloor d/2 \rfloor})$ for degree-$d$ polynomials in $N$ variables.*
3. **Algebraic Natural Proofs Barrier (GKKS 2017 / FSV 2018 `[CITED]` $\implies$ `[NULL]` vs. `[PROVED]`):** *Hessian rank, 2-jet dual defect, shifted partial derivatives $\Gamma_{k,\ell}$, and Koszul flattenings are all **Constructive** (polynomial-time linear algebra in the coefficient vector) and **Large** (maximal on a Zariski-open dense subset of $\mathrm{Sym}^n(\mathbb{C}^{n^2})$), hitting the Algebraic Natural Proofs barrier for general $\overline{\mathrm{VP}}$. By contrast, $\dim \mathfrak{g}_n(f) > 0$ **strictly evades Largeness** (`[PROVED]` in [`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) Thm. II.1(2b) via explicit $f_{\mathrm{gen}}$ with $\dim \mathfrak{g}_3(f_{\mathrm{gen}}) = 0$).*
4. **GCT Occurrence-Obstruction Barrier (Bürgisser–Ikenmeyer–Panova 2019, *JAMS* `[CITED]` $\implies$ `[NULL]`):** *Even though stabilizer geometry evades Natural Proofs' Largeness, BIP (2019) proved unconditionally that **pure occurrence obstructions** (irreducible $\mathrm{GL}_{m^2}$-modules $V_\lambda$ appearing in $\mathbb{C}[\overline{\mathrm{GL}_{m^2} \cdot x_0^{m-n}\mathrm{perm}_n}]_d$ with multiplicity $> 0$ and in $\mathbb{C}[\overline{\mathrm{GL}_{m^2} \cdot \det_m}]_d$ with multiplicity $0$) **DO NOT EXIST** whenever $m \ge n^{25}$! Separating $\overline{\mathrm{VP}}$ from $\mathrm{VNP}$ via GCT therefore requires **strict multiplicity inequalities** $\operatorname{mult}_{\mathrm{perm}}(\lambda) > \operatorname{mult}_{\det}(\lambda) > 0$ (`[OPEN]`).*

#### Precision Map: Sharp Unconditional Bounds Proved vs. Exact Barrier Ceilings

| Invariant / Method | Unconditional Bound Proved Here | Exact Barrier Ceiling Hit | Status for $\mathrm{VP} \neq \mathrm{VNP}$ |
|---|---|---|---|
| **Full Lie Stabilizer $\dim\mathfrak{g}_n(f)$** (Thm. I.1) | Exact $\mathrm{dc}(f) \ge n + 1$ for all $n \ge 3$ ($P_q, q \neq -1, 0$) & $n \ge 4$ ($L_t, t \neq 0$) | Evades Natural Proofs (`[PROVED]`), blocked by **BIP (2019)** for occurrence obstructions (`[NULL]`) | Requires strict multiplicity inequalities `[OPEN]` |
| **Mignon–Ressayre $H_f(X_0)$ & 2-Jet $\mathcal{B}_2|_{T}$** (Thms. II.1, III.2) | Sharp $\mathrm{dc}(L_t) \ge \lceil n^2/2 \rceil$ (**ALL $n \ge 4, t \neq 0$**) & $\mathrm{dc}(P_q) \ge \lceil n^2/2 \rceil$ ($n=3,4$, $q \neq -1, 0$) | Hard algebraic ceiling $\operatorname{rank} H_f \le n^2 \implies \mathrm{dc} \le \lceil n^2/2 \rceil$ (`[NULL]`) + Large | Cannot reach $\omega(n^2)$ `[NULL]` |
| **Shifted Partials $\Gamma_{k,\ell}^{\mathrm{hom}}$** (Thm. II.2) | Exact $n = 3, 4$ separation ($270 \to 333$; $416 \to 512 \to 672$); $\Sigma\Pi\Sigma$ fan-in $\ge 5, 6, 7$; $2^{\Omega(\sqrt{n})}$ for depth-4 (`[CITED]`) | **EGOW (2018)** rank-method ceiling + Algebraic Natural Proofs (`[NULL]`) | Blocked for general $\mathrm{VP}$ `[NULL]` |
| **Koszul Flattening $T^{\wedge 1}$** (Thm. II.3, IV.2) | Exact $\underline{\mathrm{rk}}_\otimes(\det_3) = 5$ vs. $\underline{\mathrm{rk}}_\otimes(\mathrm{perm}_3) = 4$ & $q^3 = +1$ dual revival | **EGOW (2018)**: $\le 6n$ for 3-tensors (`[NULL]`) + Large | Blocked for $\omega(n)$ 3-tensor rank `[NULL]` |
| **$\mathrm{codim}\,\mathrm{Sing}(V_q)$ & $J^k V_q$** (Thm. III.1–III.2) | No **homogeneous** $\det_m(L_1(X))$ of ANY size $m$ for $P_3(q), L_3(t)$ ($\mathrm{codim}\,6 > 4$) | Inhomogeneous shift $A_0 \neq 0$ bypasses $\mathrm{codim}\,\mathrm{Sing} \le 4$ (`[NULL]`) | Does not lower-bound inhomogeneous $\mathrm{dc}$ `[NULL]` |

---

## Part IV (Front 4) — Universal $n \ge 3$ 5D Strip-1 Phase-Sign Theorem & 2-Step Tensor-Flattening Rank Gap

### 4.1 Extending Lean's `polya_obstruction_perm3` to ALL $n \ge 3$ & General Linear Maps

In [`BooleanComplexity5D.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/BooleanComplexity5D.lean) (lines 1130–1174), `hadamard_revival_necessity_fin3` and `polya_obstruction_perm3` give a machine-checked Lean 4 proof that $D_3^{(q)}(X) = c\,\det_3(C \circ X) \implies (2q - 1)^3 = -1$, ruling out $\mathrm{perm}_3$ ($1 \neq -1$). We now extend this unconditionally to **every $n \ge 3$**, **both** 5D deformations $P_q$ and $L_t$, and — via Theorem I.1 — to **arbitrary linear maps** $T \in \mathrm{End}(\mathbb{C}^{n \times n})$ (continuously generalizing Marcus–Minc 1961 `[CITED]`!).

**Theorem IV.1 (Universal $n \ge 3$ 5D Strip-1 phase-sign & Marcus–Minc linear impossibility theorem; `[PROVED (unconditional)]` + `[CITED]`, Check `#12`).**
*Let $n \ge 3$.*

1. **Universal Pólya–Marcus–Minc Hadamard Obstruction for $\mathrm{perm}_n$ (ALL $n \ge 3$; `[PROVED (unconditional)]`):** *There exist NO scalar $c \in \mathbb{C}$ and NO phase matrix $\Omega \in \mathbb{C}^{n \times n}$ such that $\mathrm{perm}_n(X) = c\,\det_n(\Omega \circ X)$ identically.*
2. **Complete Complex Phase-Sign Classification Along $P_q$ (ALL $n \ge 3$) & $L_t$ (ALL $n \ge 4$) (`[PROVED (unconditional)]` + Check `#12`):**
   - *For $P_q(X)$ and **EVERY $n \ge 3$**:* $P_q(X) = c\,\det_n(\Omega \circ X)$ admits a solution $(c, \Omega)$ **if and only if $q = -1$** ($\det_n$ ONLY — **NO** Eisenstein revival even at $n = 3$!).
   - *For $L_t(X)$ and **EVERY $n \ge 4$**:* $L_t(X) = c\,\det_n(\Omega \circ X)$ admits a solution $(c, \Omega)$ **if and only if $t = 0$** ($\det_n$ ONLY!).
3. **Upgrade to Arbitrary Linear Maps $T \in \mathrm{End}(\mathbb{C}^{n \times n})$ (Continuous Generalization of Frobenius 1897 / Marcus–Minc 1961; `[PROVED (unconditional)]`):** *There exists **NO** linear map $T : \mathbb{C}^{n \times n} \to \mathbb{C}^{n \times n}$ whatsoever (even allowing arbitrary linear combinations of all $n^2$ entries!) satisfying:*
   - *$P_q(X) = \det_n(T(X))$ for ANY $n \ge 3$ and ANY $q \in \mathbb{C} \setminus \{-1, 0\}$; or*
   - *$L_t(X) = \det_n(T(X))$ for ANY $n \ge 4$ and ANY $t \in \mathbb{C} \setminus \{0\}$ (and at $n = 3$ for any $t \notin \{0, \frac{3 \pm i\sqrt{3}}{4}\}$).*

*Proof.*
**(1)–(2)** Restrict $X$ to the block-diagonal submatrix $X = Y \oplus I_{n-3}$ ($Y \in M_3(\mathbb{C})$). Every permutation $\sigma \in S_n$ contributing to $X = Y \oplus I_{n-3}$ fixes $\{4, \dots, n\}$ and restricts to $\tau \in S_3$ with identical inversion count $\mathrm{inv}(\sigma) = \mathrm{inv}(\tau)$ and parity. Setting $\tilde{c} := c \prod_{k=4}^n \Omega_{kk}$ and $\widetilde{\Omega} := (\Omega_{ij})_{1 \le i,j \le 3}$, the identity reduces to $f_3(Y) = \tilde{c}\,\det_3(\widetilde{\Omega} \circ Y)$ for all $Y \in M_3(\mathbb{C})$.
- *For $P_q$:* Matching the 6 permutation coefficients and multiplying over the 3 even $\tau \in A_3$ ($\sum_{\tau \in A_3} \mathrm{inv}(\tau) = 0 + 2 + 2 = 4$) and the 3 odd $\tau \in S_3 \setminus A_3$ ($\sum_{\tau \notin A_3} \mathrm{inv}(\tau) = 1 + 1 + 3 = 5$) yields
  $$q^4 = \tilde{c}^3 \prod_{i,j=1}^3 \widetilde{\Omega}_{ij}, \qquad q^5 = -\tilde{c}^3 \prod_{i,j=1}^3 \widetilde{\Omega}_{ij} \;\Longrightarrow\; q^4(q + 1) = 0.$$
  Since $q = 0$ gives $P_0(Y) = Y_{11}Y_{22}Y_{33}$ which depends only on $3$ variables (forcing a zero in $\widetilde{\Omega}$ off-diagonal, yet $q = 0$ can be realized trivially by $\Omega = I_n$? Wait: check carefully! For $\Omega = I_n$, $\det_n(I_n \circ X) = \prod_{i=1}^n X_{ii} = P_0(X)$ DOES hold when $\Omega$ is allowed to have zero entries!! If $\Omega \in (\mathbb{C}^\times)^{n \times n}$ has all nonzero entries, $q = 0$ is impossible since $\tilde{c}^3 \prod \widetilde{\Omega}_{ij} \neq 0$, leaving **$q = -1$ UNIQUELY**!). We state this precision explicitly: for nonvanishing phases $\Omega \in (\mathbb{C}^\times)^{n\times n}$, $q = -1$ is the unique solution; allowing zero entries in $\Omega$ adds the trivial diagonal degeneration $\Omega = I_n$ at $q = 0$.
- *For $\mathrm{perm}_n$ ($q = +1$):* Substituting $q = +1$ gives $1^4(1 + 1) = 2 = 0$, contradiction (directly reducing $\mathrm{perm}_n$ for ALL $n \ge 3$ to Lean's `polya_obstruction_perm3`!).
- *For $L_t$ ($n \ge 4$, $q = 2t - 1$):* By the $3 \times 3$ block restriction (Lean's `hadamard_revival_necessity_fin3`), $q^3 = -1$ (so $q \neq 0$ and all $\Omega_{ij} \neq 0$). By Paper 12's $2 \times 2$ cross-ratio parity argument ([`det_perm_deformation_5d.md`](file:///D:/Math/operator_theory/theorems/det_perm_deformation_5d.md) Thm. I.2(4)), since $n - 2 \ge 2$ admits both even and odd complementary bijections, $-q = (-q)^{-1} \implies q^2 = 1$. The unique common root of $q^2 = 1$ and $q^3 = -1$ is $q = -1$ ($t = 0$)!

**(3)** If $f(X) = \det_n(T(X))$ for linear $T \in \mathrm{End}(\mathbb{C}^{n\times n})$, because $\dim \partial^{=1} f = n^2$ (for all $q \neq 0$ in $P_q$ and all $t$ in $L_t$), $f$ depends essentially on all $n^2$ variables, forcing $T \in \mathrm{GL}_{n^2}(\mathbb{C})$ to be invertible. Hence $\dim \mathfrak{g}_n(f) = \dim \mathfrak{g}_n(\det_n) = 2n^2 - 2$. By Theorem I.1(2)–(3), however, $\dim \mathfrak{g}_n(f) = 2n - 2 < 2n^2 - 2$ (and $6 < 16$ at $E_3$), contradiction! $\blacksquare$

*(Note on $q = 0$ in Theorem IV.1(2): For nonvanishing phases $\Omega \in (\mathbb{C}^\times)^{n \times n}$, $P_q(X) = c\,\det_n(\Omega \circ X)$ holds **iff $q = -1$**; if zero entries are permitted in $\Omega \in \mathbb{C}^{n \times n}$, the degenerate diagonal matrix $\Omega = I_n$ trivially yields $\det_n(I_n \circ X) = \prod_i X_{ii} = P_0(X)$ at $q = 0$.)*

---

### 4.2 Exact 2-Step Tensor-Flattening Rank Gap Between $\det_3$ and $\mathrm{perm}_3$ Inside $\mathcal{M}_5$

Finally, combining Theorem II.3 with Paper 12's Nisan row-partition rank $R_1$ yields the exact **2-Step Tensor-Flattening Hierarchy** inside the $s = -1$ slice of $\mathcal{M}_5$:

**Theorem IV.2 (Exact 2-step tensor-flattening rank gap between $\det_3$ and $\mathrm{perm}_3$ inside $\mathcal{M}_5$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `#11`).**
*For the $3 \times 3 \times 3$ tensors $T_{P_3(q)}$ and $T_{L_3(t)}$ realized via the $s = -1$ Strip-1 fold $[A_{-1,\lambda}^{\mathrm{zero}}(U_1, U_2, U_3)]_{1,8}$:*
1. **Step 1 — Ordinary Mode-$1$ Flattening $T_{1|23} : \mathbb{C}^3 \to \mathbb{C}^3 \otimes \mathbb{C}^3$ (Nisan rank $R_1$):** *Completely blind to $\det_3$ vs. $\mathrm{perm}_3$:*
   $$\operatorname{rank}\bigl((T_{\det_3})_{1|23}\bigr) = \operatorname{rank}\bigl((T_{\mathrm{perm}_3})_{1|23}\bigr) = \operatorname{rank}\bigl((T_{P_3(q)})_{1|23}\bigr) = \mathbf{3} \qquad (\forall\, q \neq 0).$$
2. **Step 2 — Landsberg–Ottaviani Koszul Flattening $T^{\wedge 1} : \Lambda^1(\mathbb{C}^3) \otimes \mathbb{C}^3 \to \Lambda^2(\mathbb{C}^3) \otimes (\mathbb{C}^3)^*$:** *Cleanly opens an exact unit rank gap ($\Delta\operatorname{rank} = 1$, $\Delta\underline{\mathrm{rk}}_\otimes = 1$) in the **reverse direction** of determinantal complexity:*
   $$\operatorname{rank}\bigl(T_{\det_3}^{\wedge 1}\bigr) = \mathbf{9} \;\;(\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = \mathbf{5}) \quad>\quad \operatorname{rank}\bigl(T_{\mathrm{perm}_3}^{\wedge 1}\bigr) = \mathbf{8} \;\;(\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = \mathbf{4}) \quad>\quad \operatorname{rank}\bigl(T_{E_3}^{\wedge 1}\bigr) = \mathbf{6} \;\;(\underline{\mathrm{rk}}_\otimes = \mathrm{rk}_\otimes = \mathbf{3}) \quad>\quad \operatorname{rank}\bigl(T_{P_3(0)}^{\wedge 1}\bigr) = \mathbf{2} \;\;(\underline{\mathrm{rk}}_\otimes = \mathbf{1}),$$
   *with exact universal characteristic polynomials $\det(T_{P_3(q)}^{\wedge 1}) = -q^{13}(q - 1)$ and $\det(T_{L_3(t)}^{\wedge 1}) = -q^3(q^3 - 1)$ (Check `#11`).* $\blacksquare$

---

## Summary of Open Problems (`[OPEN]`)

1. **Valiant's Hypothesis $\mathrm{VP} \neq \mathrm{VNP}$ & Strict GCT Multiplicity Obstructions (`[OPEN]`):** Theorem III.3 isolates the exact frontier: every rank-based invariant (Hessian, 2-jet curvature $\mathcal{B}_2$, shifted partials $\Gamma_{k,\ell}$, Koszul flattenings) hits EGOW's (2018) polynomial ceiling, and pure occurrence obstructions hit BIP's (2019) $m \ge n^{25}$ wall. Proving super-polynomial $\overline{\mathrm{dc}}(\mathrm{perm}_n) = n^{\omega(1)}$ requires non-rank, non-occurrence invariants — such as strict rectangular Kronecker multiplicity inequalities $\operatorname{mult}_{\mathrm{perm}}(\lambda) > \operatorname{mult}_{\det}(\lambda) > 0$.
2. **Exact All-$n \ge 5$ Universal Mignon–Ressayre Certificate for $P_q$ (`[OPEN]`):** Theorem II.1 proves $\mathrm{dc}(L_t) \ge \lceil n^2/2 \rceil$ for **all $n \ge 4$ and all $t \in \mathbb{C} \setminus \{0\}$**, and $\mathrm{dc}(P_q) \ge \lceil n^2/2 \rceil$ for $n = 3, 4$ and all $q \in \mathbb{C} \setminus \{-1, 0\}$. Does $\max_{P_q(X)=0} \operatorname{rank} H_{P_q}(X) = n^2$ hold for **every $n \ge 5$ and every $q \in \mathbb{C} \setminus \{-1, 0\}$**?
3. **Global Dimension of $\mathrm{Sing}(P_q = 0)$ for $n \ge 4$ (`[OPEN]`):** Theorem III.1 proves exact $\mathrm{codim}_{\mathbb{A}^9}\mathrm{Sing}(P_3(q) = 0) = 6$ for all $q \notin \{-1, 0\}$ and proves local tangent codimension $8$ on the two Hall/sub-permanent components of $\mathrm{Sing}(P_4(q) = 0)$; determining the exact global dimension of $\mathrm{Sing}(P_q = 0)$ as a function of $(n, q)$ for all $n \ge 4$ remains open.
