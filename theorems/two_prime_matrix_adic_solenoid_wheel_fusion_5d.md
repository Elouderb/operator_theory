# Two-Prime Adelic Eisenstein Solenoids, 4-Class & $M_2(\mathbb{Z}[\omega])$ Matrix-Adic Systems, and Solenoid–Projective-Wheel Time-Reversal Fusion

> *Direct foundations:* [`eisenstein_matrix_adic_handoff.md`](file:///D:/Math/operator_theory/eisenstein_matrix_adic_handoff.md) (Single-prime Eisenstein base $\beta = 3 + \omega$, Gosper digit tiling, six $C_6$-twisted loop rings $C_{N,k}$, and $6$-point DFT reconstruction), [`cyclic_adelic_operator_algebra_handoff.md`](file:///D:/Math/operator_theory/cyclic_adelic_operator_algebra_handoff.md) (Scalar $p$-adic solenoid $\Sigma_p$, $S$-integer loop pruning, and observation/evolution commutator $[E_n, U]U^{-1} = E_n - E_{n-1}$), and [`quadruple_fusion_fractal_tile_wheel_5d.md`](file:///D:/Math/operator_theory/theorems/quadruple_fusion_fractal_tile_wheel_5d.md) (Projective wheels $\mathbb{P}^1(A_\beta)$, curved $\oplus_{\mu,\lambda}$ arithmetic, 3-axis pole rotation, and $\operatorname{PGL}_2(\mathbb{F}_7)$ symmetry).  
> *Verification script:* [`verify_two_prime_matrix_adic_solenoid_wheel_fusion_5d.py`](file:///D:/Math/operator_theory/scratch/verify_two_prime_matrix_adic_solenoid_wheel_fusion_5d.py) (**4 / 4 suites PASSED, 0 FAILED in `0.65 s`**, exit code `0`, strictly $\le 4$ CPU threads: 3-place product formula on `1,014` units + `200` exact reversible $M_q$ trajectories; Eisenstein LTE law & blind broken-$C_6$-DFT reconstruction across `720` pairs $N = 1 \dots 120, k = 0 \dots 5$; all 4 expanding matrix classes including Jordan SNF/fixed-point groups, `300` 4D Eisenstein carry-cocycle triples, cross-matrix carry non-commutativity, and Bruhat–Tits distances; complete Row-1 & Row-2 atlases of $\mathbb{P}^1(C_{N,k})$, dihedral $\langle T, J \rangle$ orbit decompositions, divisibility projections, and the `[NULL]` additive-solenoid lift obstruction).

**Date:** 2026-12-22  
**Core Structural Thesis:** Extending single-prime Eisenstein solenoids in three orthogonal directions — **(I) two-prime adelic coupling** $(\mathbb{C}, K_\beta, K_{\bar\beta})$ with $S$-integer loop pruning, **(II) true non-scalar & non-commutative matrix bases** $B \in M_n(\mathbb{Z})$ and $M_2(\mathbb{Z}[\omega])$, and **(III) Double-Loop Fusion** joining scale-infinity loops $C_{N,k}$ with value-infinity projective wheels $\mathbb{P}^1(C_{N,k})$ — reveals a sharp, unified arithmetic-dynamical architecture:

1. **Part I (Two-Prime Adelic Eisenstein Solenoid $X$ & the Pure-Rotation Transfer Engine $M_q$):** Constructs $X = (\mathbb{C} \times K_\beta \times K_{\bar\beta}) / \Delta_- E[1/7]$, proves the exact 3-place product formula $|z|_{\mathbb{C}}^2 |z|_\beta |z|_{\bar\beta} = 1$, computes the exact pure-rotation multiplier $q = \beta/\bar\beta = (8 + 5\omega)/7$ (minimal polynomial $7t^2 - 11t + 7$, angle $\theta_q = \arccos(11/14) \approx 38.2132^\circ$, zero Archimedean Lyapunov exponents, yet strictly positive purely non-Archimedean entropy $h_{\mathrm{top}}(M_q) = \ln 7$!), constructs its explicit reversible fundamental-domain transfer map, and proves the **Complete Homoclinic & Expansiveness Trichotomy on $X$**: $\Delta(X, M_7) \cong E[1/7]$ (expansive) vs. **$\Delta(X, M_\beta) = \Delta(X, M_q) = \{0\}$** (`[NULL]` homoclinic collapse whenever any single place is neutral!).
2. **Part II (Eisenstein $S$-Integer Loop Pruning, Exact LTE Law, & Broken-DFT Second-Prime Detector):** Proves the exact identity $\beta = (-\omega)(1 + \omega\bar\beta)$ and unconditional Eisenstein Lifting-The-Exponent law $v_{\bar\beta}(\beta^N - \rho^k) = 1 + v_7(N)$ at the **unique** twist $k^*(N) \equiv -N \pmod 6$ (and $0$ at all 5 other twists!). Proves that inverting $\bar\beta$ breaks all three vanishing $C_6$-DFT checksum modes $m \in \{2, 3, 4\}$ with a rank-one spike $-\frac{\Delta_N}{6}\rho^{-mN}$, enabling **blind exact recovery of BOTH $\beta^N$ AND the hidden second prime's pruning factor $7^{1 + v_7(N)}$** purely from the 6 pruned counts $P_{N,k}^{(7)}$!
3. **Part III (4-Class Taxonomy of Expanding Matrix Bases & Non-Commutative 4D $M_2(\mathbb{Z}[\omega])$ Systems):** Separates expanding matrices into four distinct structural classes — **(I) Companion/Ring**, **(II) Anisotropic Hyperbolic** ($B_{\mathrm{ram}} = [[3,1],[1,2]]$ with $A_B \cong \mathbb{Z}_5[\sqrt{5}]$ vs. $B_{\mathrm{split}} = [[4,1],[1,3]]$ with $A_B \cong \mathbb{Z}_{11}$), **(III) Non-Diagonalizable Jordan** ($B_J = [[2,1],[0,2]]$ with parity-oscillating SNF, cofinal $A_B \cong \mathbb{Z}_2^2$, and fixed-point group $\mathbb{Z}/g_N \times \mathbb{Z}/((2^N-1)^2/g_N)$ separating it from $2I$ at $N=6$ despite identical counts $(2^N-1)^2$!), and **(IV) Non-Commutative 4D $M_2(\mathbb{Z}[\omega])$** (non-commuting hyperbolic $B_1, B_2$ of real determinant $7$ with Bruhat–Tits speed $d_{\mathrm{BT}} = k$ vs. elliptic $B_3$ of period-4 Bruhat–Tits orbit $[2, 2, 2, 0]$, exact 2-cocycle carry law, explicit cross-matrix carry non-commutativity, and exact localization non-pruning of $B_1 - I_2$ on $L_{B_1}$).
4. **Part IV (Double-Loop Fusion $\mathbb{P}^1(C_{N,k})$, Exact Dihedral Time-Reversal $\langle T, J \rangle$, Complete Row-1/Row-2 Atlas, & `[NULL]` Solenoid Lift Wall):** Proves that value-infinity Möbius inversion $J([x:y]) = [-y:x]$ literally **reverses the solenoid shift** $J \circ T \circ J^{-1} = T^{-1}$ on EVERY finite twisted loop wheel $\mathbb{P}^1(C_{N,k})$ and intertwines $\oplus_{\mu,\lambda}$ covariantly via $T(x \oplus_{\mu,\lambda} y) = T(x) \oplus_{\beta^{-1}\mu,\, \beta^{-2}\lambda} T(y)$. Discovers that the **6 Row-1 twisted rings $C_{1,0} \dots C_{1,5}$ of $\beta = 3 + \omega$ AUTOMATICALLY realize ALL FOUR Quadruple-Fusion archetypes plus the $1 \bmod 4$ and CRT regimes** ($\mathbb{F}_3, \mathbb{F}_4, \mathbb{F}_3[\varepsilon]/(\varepsilon^2), \mathbb{F}_{13}, \mathbb{F}_4 \times \mathbb{F}_3, \mathbb{F}_7$), lifts $\langle T, J \rangle$ to the **profinite projective solenoid** $\widehat{\mathbb{P}^1_\beta} = \varprojlim \mathbb{P}^1(C_{N,0})$, and proves the sharp **`[NULL]` obstruction** preventing $J$ from descending to the infinite additive solenoid $\Sigma_\beta$.

---

## 0. Epistemic Provenance Legend & Master Theorem Index

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained algebraic, valuation-theoretic, or dynamical proof relying on zero unproven conjectures. |
| **`[PROVED (computer-assisted)]`** | Proof certified exhaustively by exact integer, Eisenstein, `Fraction`, HNF, and finite-group computations in [`verify_two_prime_matrix_adic_solenoid_wheel_fusion_5d.py`](file:///D:/Math/operator_theory/scratch/verify_two_prime_matrix_adic_solenoid_wheel_fusion_5d.py) (`4 / 4` PASS, `0` failures, `0.65 s`). |
| **`[CITED]`** | Published standard theorem (Lind–Ward 1988; Lind–Schmidt 1999; Serre, *Trees* — Bruhat–Tits tree of $\operatorname{PGL}_2(K)$) or prior repository handoff/monograph. |
| **`[NUMERICAL]`** | Double-precision NumPy eigenvalue moduli / trigonometric angle evaluations (never substituted for an algebraic proof). |
| **`[NULL]`** | Proved impossibility, homoclinic collapse, non-invariance, pole singularity, or lift obstruction with explicit algebraic witness. |
| **`[OPEN]`** | Genuine open mathematical frontier (§5). |

### Master Theorem Index (`4 / 4` Suites Passed, `0` Failed, `0.65 s`)

| Part & Theorem | Headline Result | Verification Suite | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Two-Prime Solenoid $X$, 3-Place Product Formula, & $M_q$ Pure-Rotation Transfer Engine:** $q = \beta/\bar\beta = (8+5\omega)/7$, minpoly $7t^2 - 11t + 7$, $\theta_q = \arccos(11/14) \approx 38.2132^\circ$, $h_{\mathrm{top}}(M_q) = \ln 7$ purely non-Archimedean, exact reversible fundamental-domain map, $J_{\mathrm{conj}} M_q J_{\mathrm{conj}}^{-1} = M_q^{-1}$ | Check `1` (`1,014` units + `200` $M_q$ states) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` |
| **I · Thm. 1.2** | **Complete Homoclinic & Expansiveness Trichotomy on $X$:** For $\alpha = \rho^c \beta^a \bar\beta^b$: strictly hyperbolic ($a, b, a+b \neq 0$, e.g. $7$, $\beta^2/\bar\beta$) $\implies$ expansive & $\Delta(X, M_\alpha) \cong E[1/7]$; one-place-neutral ($M_\beta, M_{\bar\beta}, M_q$) $\implies$ non-expansive & **`[NULL]` trivial $\Delta(X, M_\alpha) = \{0\}$** despite positive entropy | Check `1` | `[PROVED (unconditional)]` + `[NULL]` |
| **II · Thm. 2.1** | **Eisenstein $S$-Integer Loop Pruning & Exact LTE Law:** $\beta = (-\omega)(1+\omega\bar\beta)$ $\implies$ $v_{\bar\beta}(\beta^N - \rho^k) = 1 + v_7(N)$ iff $k \equiv -N \pmod 6$ (else $0$); unique pruned twist $P_{N,k}^{(7)} = P_{N,k}/7^{1+v_7(N)}$ | Check `2` (`720` pairs, $N=1..120$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **II · Thm. 2.2** | **Broken-$C_6$-DFT Second-Prime Detector & Blind Reconstruction:** Checksum modes $m \in \{2,3,4\}$ spike to $-\frac{\Delta_N}{6}\rho^{-mN}$, recovering $\beta^N = (-1)^N \widehat{P}_{N,4}^{(7)} - \widehat{P}_{N,1}^{(7)}$, $k^*(N)$, and $7^{1+v_7(N)}$ blindly from $P_{N,k}^{(7)}$; full adelic limit collapses all $P_{N,k}^{(\mathrm{all})} = 1$ at constant entropy $\ln 7$ | Check `2` (`N=1..120` + multi-prime $S$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **III · Thm. 3.1** | **Classes I–III Expanding Integer Matrix Taxonomy & Jordan Shearing:** Companion $t^2-2$, anisotropic $B_{\mathrm{ram}}=[[3,1],[1,2]]$ ($A_B \cong \mathbb{Z}_5[\sqrt{5}]$) vs. $B_{\mathrm{split}}=[[4,1],[1,3]]$ ($A_B \cong \mathbb{Z}_{11}$), and Jordan $B_J = [[2,1],[0,2]]$ (parity-oscillating SNF, cofinal $A_B \cong \mathbb{Z}_2^2$, fixed-point group $\mathbb{Z}/g_N \times \mathbb{Z}/((2^N-1)^2/g_N)$ separating $B_J$ from $2I$ at $N=6$) | Check `3` ($k=1..12$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` |
| **III · Thm. 3.2** | **Class IV Non-Commutative 4D $M_2(\mathbb{Z}[\omega])$ Systems & Bruhat–Tits Dynamics:** Hyperbolic $B_1, B_2$ ($|\det_{\mathbb{R}}|=7$, $[B_1, B_2] \neq 0$, $d_{\mathrm{BT}}(B_1^k) = k$, exact carry 2-cocycle & cross-matrix carry non-commutativity) vs. elliptic $B_3$ ($|\det_{\mathbb{R}}|=49$, period-4 Bruhat–Tits orbit $[2,2,2,0]$); exact unpruned $|\operatorname{Fix}(T_{B_1})|=7$ on $L_{B_1}$ vs. `[NULL]` non-invariance of $L_{B_1}$ under non-central $U_{\mathrm{swap}}$ | Check `3` (`300` triples + $k=1..12$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **IV · Thm. 4.1** | **Double-Loop Dihedral Time-Reversal Law & Scaling Covariance:** On every $\mathbb{P}^1(C_{N,k})$, $J \circ T \circ J^{-1} = T^{-1}$, $J^2 = \mathrm{id}$, $\langle T, J \rangle \cong D_{M_{N,k}}$ (order $2 M_{N,k}$), and $T(x \oplus_{\mu,\lambda} y) = T(x) \oplus_{\beta^{-1}\mu,\, \beta^{-2}\lambda} T(y)$ (preserving pole-freeness!) | Check `4` (Rows $N=1, 2$) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **IV · Thm. 4.2** | **Complete Row-1 & Row-2 Atlas of $\mathbb{P}^1(C_{N,k})$:** The 6 Row-1 rings of $\beta = 3+\omega$ exhaust ALL 4 Quadruple-Fusion archetypes + $1\bmod 4$ + CRT ($\mathbb{F}_3, \mathbb{F}_4, \mathbb{F}_3[\varepsilon]/(\varepsilon^2), \mathbb{F}_{13}, \mathbb{F}_4 \times \mathbb{F}_3, \mathbb{F}_7$; $|\mathbb{P}^1| = 4, 5, 12, 14, 20, 8$; cyclic $C_4, C_5, C_{12}, C_{14}, C_{20}, C_8$; $\langle T, J, S_1 \rangle = \operatorname{PGL}_2(\mathbb{F}_7)$ on $C_{1,5}$); Row-2 divisibility projections $\mathbb{P}^1(C_{2, 2k}) \twoheadrightarrow \mathbb{P}^1(C_{1,k})$ | Check `4` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **IV · Thm. 4.3** | **Profinite Projective Solenoid $\widehat{\mathbb{P}^1_\beta}$ vs. `[NULL]` Additive Solenoid Lift Wall:** $\langle T, J \rangle$ lifts continuously to $\widehat{\mathbb{P}^1_\beta} = \varprojlim_N \mathbb{P}^1(C_{N,0})$, YET componentwise $J(x, z) = (-1/x, -1/z)$ CANNOT descend to $\Sigma_\beta$ (or $\mathbb{A}_{\mathbb{Q}(\omega)}/\mathbb{Q}(\omega)$): explicit witness $(x, z)=(1,3), v=1 \implies w_{\mathbb{C}} = \frac{1}{2} \neq \frac{1}{6} = w_\beta$ | Check `4` | `[PROVED (unconditional)]` + `[NULL]` |

---

## Part I — Two-Prime Simultaneous Adelic Eisenstein Solenoid $X$ & the $M_q$ Pure-Rotation Transfer Engine

Let $E := \mathbb{Z}[\omega]$ ($\omega = e^{2\pi i/3}$, $\omega^2 = -1 - \omega$, $\bar\omega = -1 - \omega$) with unit group $E^\times = \mu_6 = \langle \rho \rangle$, $\rho := 1 + \omega = e^{i\pi/3}$. Fix the prime factorization of $7$ in the PID $E$:
$$\beta := 3 + \omega, \qquad \bar\beta := 2 - \omega, \qquad \beta + \bar\beta = 5, \qquad \beta\bar\beta = 7.$$
In the lattice basis $(1, \omega)$, multiplication by $a + b\omega$ is $M(a, b) = \begin{pmatrix} a & -b \\ b & a - b \end{pmatrix}$, giving $B_+ = M(3, 1) = \begin{pmatrix} 3 & -1 \\ 1 & 2 \end{pmatrix}$, $B_- = M(2, -1) = \begin{pmatrix} 2 & 1 \\ -1 & 3 \end{pmatrix}$, $R = M(1, 1) = \begin{pmatrix} 1 & -1 \\ 1 & 0 \end{pmatrix}$, and conjugation $J_{\mathrm{conj}} = \begin{pmatrix} 1 & -1 \\ 0 & -1 \end{pmatrix}$ satisfying $J_{\mathrm{conj}}^2 = I$, $J_{\mathrm{conj}} B_+ J_{\mathrm{conj}} = B_-$, and $J_{\mathrm{conj}} R J_{\mathrm{conj}} = R^{-1}$.

Let $A_\beta := \varprojlim_m E/\beta^m E \cong \mathbb{Z}_7$ ($\omega \equiv 4 \pmod\beta$) and $A_{\bar\beta} := \varprojlim_m E/\bar\beta^m E \cong \mathbb{Z}_7$ ($\omega \equiv 2 \pmod{\bar\beta}$), with fraction fields $K_\beta = A_\beta[1/\beta]$ and $K_{\bar\beta} = A_{\bar\beta}[1/\bar\beta]$. Define the **two-prime simultaneous adelic Eisenstein solenoid** via the anti-diagonal embedding $\Delta_- v := (v, -v, -v)$ of $E[1/7] = \mathbb{Z}[\omega][1/7]$:
$$X \;:=\; (\mathbb{C} \times K_\beta \times K_{\bar\beta}) \big/\, \Delta_- E[1/7]. \tag{1.1}$$
Because $E[1/7] \cap A_\beta \cap A_{\bar\beta} = E$, Strong Approximation reduces any triple modulo $\Delta_- E[1/7]$ into $F_{\mathrm{fund}} \times A_\beta \times A_{\bar\beta}$ (where $F_{\mathrm{fund}} := [0,1) + [0,1)\omega$, or the Gosper tile), proving $X$ is a compact connected abelian topological group with Pontryagin dual $\widehat{X} \cong E[1/7]$ (discrete) and exact dihedral symmetry group
$$G_X \;:=\; \bigl(E[1/7]^\times\bigr) \rtimes \langle J_{\mathrm{conj}} \rangle \;\cong\; (\mathbb{Z}^2 \times C_6) \rtimes C_2, \tag{1.2}$$
where $J_{\mathrm{conj}}([x, z_\beta, z_{\bar\beta}]) := [\bar x, \bar z_{\bar\beta}, \bar z_\beta]$ swaps the two local fields $K_\beta \leftrightarrow K_{\bar\beta}$, conjugates $M_\beta \leftrightarrow M_{\bar\beta}$, and inverts $R \mapsto R^{-1}$ and $M_q \mapsto M_q^{-1}$.

### 1.1 Theorem 1.1: 3-Place Product Formula & the $q = \beta/\bar\beta$ Irrational-Rotation Transfer Engine

**Theorem 1.1 (3-Place Product Formula, Pure-Rotation Transfer Multiplier $q$, & Purely Non-Archimedean Entropy; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]`, Check `1`).**

1. *(Exact 3-Place Product Formula):* *Define the normalized absolute values at the three places $\{\infty, \beta, \bar\beta\}$ by $|z|_\infty^{\mathrm{norm}} := |z|_{\mathbb{C}}^2 = N_{\mathbb{Q}(\omega)/\mathbb{Q}}(z)$, $|z|_\beta := 7^{-v_\beta(z)}$, and $|z|_{\bar\beta} := 7^{-v_{\bar\beta}(z)}$. Then for EVERY $z \in E[1/7] \setminus \{0\}$,*
   $$|z|_{\mathbb{C}}^2 \cdot |z|_\beta \cdot |z|_{\bar\beta} \;=\; \prod_{\mathfrak{p} \nmid 7} N(\mathfrak{p})^{v_{\mathfrak{p}}(z)} \;\ge\; 1, \tag{1.3}$$
   *with **exact equality $= 1$ if and only if $z \in E[1/7]^\times$** (verified across all `1,014` units $\rho^c \beta^a \bar\beta^b$ with $|a|,|b| \le 6$ in Check `1`).*

2. *(Exact Arithmetic of $q = \beta/\bar\beta$):* *The pure-rotation transfer multiplier $q := \beta/\bar\beta = \beta^2/7 \in E[1/7]^\times$ has exact Eisenstein expansion, minimal polynomial, and rotation angle:*
   $$\boxed{\;q \;=\; \frac{\beta}{\bar\beta} \;=\; \frac{8 + 5\omega}{7}, \qquad 7 t^2 - 11 t + 7 = 0, \qquad \theta_q \;=\; \arccos\!\left(\frac{11}{14}\right) \;=\; 2\arctan\!\left(\frac{\sqrt{3}}{5}\right) \;\approx\; 38.2132107017^\circ.\;} \tag{1.4}$$
   *Because $v_\beta(q^n) = +n \neq 0$ and $v_{\bar\beta}(q^n) = -n \neq 0$ for every $n \ge 1$, $q$ has **infinite multiplicative order**; hence $q^n$ is **dense on the unit circle $S^1 \subset \mathbb{C}$**, $\theta_q/\pi \notin \mathbb{Q}$, and $J_{\mathrm{conj}} \circ M_q \circ J_{\mathrm{conj}}^{-1} = M_{q^{-1}} = M_q^{-1}$.*

3. *(Exact Local-Entropy Table & Purely Non-Archimedean Entropy of $M_q$):* *By the Yuzvinskii–Lind–Ward $S$-arithmetic entropy theorem (`[CITED]`), $h_{\mathrm{top}}(M_\alpha \text{ on } X) = \log^+|\alpha|_{\mathbb{C}}^2 + \log^+|\alpha|_\beta + \log^+|\alpha|_{\bar\beta}$ for every $\alpha \in E[1/7]^\times$. In particular, **$M_q$ has ZERO Archimedean Lyapunov exponents $(0, 0)$ (pure irrational rotation on $\mathbb{C}$), YET strictly positive topological entropy $h_{\mathrm{top}}(M_q) = \ln 7$ arising 100% from the non-Archimedean $\bar\beta$-adic place**, while simultaneously contracting $K_\beta$ by $1/7$:*

| Multiplier $\alpha \in E[1/7]^\times$ | $\|\alpha\|_{\mathbb{C}}^2$ (Archimedean) | $\|\alpha\|_\beta$ ($\beta$-adic) | $\|\alpha\|_{\bar\beta}$ ($\bar\beta$-adic) | 3-Place Product | Archimedean Lyap. | Non-Arch. Lyap. $(\beta, \bar\beta)$ | $h_{\mathrm{top}}(M_\alpha \text{ on } X)$ |
|---|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\beta = 3 + \omega$ | $7$ | $1/7$ | $1$ *(neutral)* | $1$ | $(\frac{1}{2}\ln 7, \frac{1}{2}\ln 7)$ | $(-\ln 7,\; 0)$ | $\ln 7$ |
| $\bar\beta = 2 - \omega$ | $7$ | $1$ *(neutral)* | $1/7$ | $1$ | $(\frac{1}{2}\ln 7, \frac{1}{2}\ln 7)$ | $(0,\; -\ln 7)$ | $\ln 7$ |
| $7 = \beta\bar\beta$ | $49$ | $1/7$ | $1/7$ | $1$ | $(\ln 7, \ln 7)$ | $(-\ln 7,\; -\ln 7)$ | $2\ln 7$ |
| **$q = \beta/\bar\beta = \frac{8+5\omega}{7}$** | **$1$ *(irr. rot.)*** | **$1/7$ *(contract)*** | **$7$ *(expand)*** | **$1$** | **$(0, 0)$** | **$(-\ln 7,\; +\ln 7)$** | **$\ln 7$** *(purely non-Arch.!)* |
| $\beta^2/\bar\beta$ | $7$ | $1/49$ | $7$ | $1$ | $(\frac{1}{2}\ln 7, \frac{1}{2}\ln 7)$ | $(-2\ln 7,\; +\ln 7)$ | $2\ln 7$ |
| $\rho^k$ ($k \in \{0..5\}$) | $1$ | $1$ | $1$ | $1$ | $(0, 0)$ | $(0, 0)$ | $0$ |

4. *(Explicit Reversible Transfer Law for $M_q$ on $F_{\mathrm{fund}} \times A_\beta \times A_{\bar\beta}$):* *The digit set $D := \{0\} \cup \mu_6$ is simultaneously a complete residue system modulo BOTH $\beta$ ($\omega \equiv 4$) and $\bar\beta$ ($\omega \equiv 2$). On fundamental-domain coordinates $(x, z_\beta, z_{\bar\beta}) \in F_{\mathrm{fund}} \times A_\beta \times A_{\bar\beta}$, let $d := z_{\bar\beta} \bmod \bar\beta \in D$ and let $u \in E$ be the unique lattice shift such that $q(x + d) - u \in F_{\mathrm{fund}}$. Then the exact forward and inverse maps (verified to satisfy $M_{q^{-1}} \circ M_q = M_q \circ M_{q^{-1}} = \mathrm{id}$ across `200` exact rational states in Check `1`) are:*
   $$M_q(x, z_\beta, z_{\bar\beta}) \;=\; \bigl(q(x + d) - u,\;\; q(z_\beta - d) + u,\;\; q(z_{\bar\beta} - d) + u\bigr), \tag{1.5}$$
   *with $M_{q^{-1}}$ given symmetrically by reading $d' := z_\beta \bmod \beta \in D$ and replacing $q \leftrightarrow q^{-1}$!*

*Proof.*
(1) Every $z \in E[1/7]^\times$ factors uniquely in the UFD $E$ as $z = \rho^c \beta^a \bar\beta^b$ ($a, b \in \mathbb{Z}$), giving $|z|_{\mathbb{C}}^2 |z|_\beta |z|_{\bar\beta} = 7^{a+b} 7^{-a} 7^{-b} = 1$; any outside prime $\mathfrak{p} \nmid 7$ contributes $N(\mathfrak{p})^{v_{\mathfrak{p}}(z)}$ solely to $|z|_{\mathbb{C}}^2$, proving (1.3).
(2) Direct computation: $\beta^2 = (3+\omega)^2 = 9 + 6\omega + (-1-\omega) = 8 + 5\omega$, so $q = \beta^2/7 = (8+5\omega)/7$. Then $\bar q = (3 - 5\omega)/7$, $q + \bar q = 11/7$, and $q\bar q = (64 - 40 + 25)/49 = 1$, proving minimal polynomial $7t^2 - 11t + 7 = 0$ and $\cos\theta_q = \operatorname{Re}(q) = 11/14$. If $q^n = 1$ for some $n \ge 1$, then $0 = v_\beta(q^n) = n$, contradiction; hence $\langle q \rangle$ is dense in $S^1$.
(3)–(4) Since $v_{\bar\beta}(z_{\bar\beta} - d) \ge 1$, $q(z_{\bar\beta} - d) = \beta \cdot \frac{z_{\bar\beta} - d}{\bar\beta} \in A_{\bar\beta}$; since $\bar\beta \in A_\beta^\times$, $q(z_\beta - d) \in A_\beta$; and subtracting $\Delta_-(-q d + u)$ leaves the coset in $X$ invariant while preserving $F_{\mathrm{fund}} \times A_\beta \times A_{\bar\beta}$. $\blacksquare$

---

### 1.2 Theorem 1.2: Complete Homoclinic & Expansiveness Trichotomy on $X$

Recall that $h \in X$ is **homoclinic** for $M_\alpha$ if $\lim_{n \to \pm\infty} M_\alpha^n h = 0$ in $X$, forming the homoclinic subgroup $\Delta(X, M_\alpha) \le X$. The single-prime solenoid $\Sigma_\beta$ has a rich homoclinic group $\Delta(\Sigma_\beta, M_\beta) \cong E[1/\beta]$ because $M_\beta$ contracts the unique finite place $\beta$ and expands $\mathbb{C}$. Passing to the two-prime solenoid $X$ introduces a **dramatic homoclinic collapse** whenever ANY place in $\{\infty, \beta, \bar\beta\}$ becomes isometric!

**Theorem 1.2 (Complete Homoclinic & Expansiveness Trichotomy on $X$; `[PROVED (unconditional)]` + `[NULL]`, Check `1`).**
*Let $\alpha = \rho^c \beta^a \bar\beta^b \in E[1/7]^\times$ ($a, b \in \mathbb{Z}$, $c \in \{0..5\}$) act on $X = (\mathbb{C} \times K_\beta \times K_{\bar\beta}) / \Delta_- E[1/7]$. Then $M_\alpha$ falls into exactly one of three regimes:*

1. **Strictly Hyperbolic / Expansive Regime ($a \neq 0$, $b \neq 0$, AND $a + b \neq 0$ — e.g. $\alpha = 7$ or $\alpha = \beta^2/\bar\beta$):**
   *No place in $\{\infty, \beta, \bar\beta\}$ has $|\alpha|_v = 1$. Then $M_\alpha$ is **expansive** on $X$, and its homoclinic group is **dense and maximal**:*
   $$\boxed{\;\Delta(X, M_\alpha) \;\cong\; E[1/7].\;}$$
   *Explicitly, partitioning $\{\infty, \beta, \bar\beta\} = S_+ \sqcup S_-$ into expanding ($|\alpha|_v > 1$) and contracting ($|\alpha|_v < 1$) places, every $v \in E[1/7]$ gives a homoclinic pulse $h_v$ supported on $S_-$ (e.g., for $M_7$: $h_v = [v, 0, 0] = [0, v, v]$; for $M_{\beta^2/\bar\beta}$: $h_v = [0, v, 0] = [v, 0, -v]$).*

2. **One-Place-Neutral / Partially Hyperbolic Regime (exactly ONE of $a = 0$, $b = 0$, or $a + b = 0$ holds — i.e., $M_\beta$, $M_{\bar\beta}$, and $M_q$!):**
   *Exactly one place $v_0 \in \{\infty, \beta, \bar\beta\}$ is isometric ($|\alpha|_{v_0} = 1$), while the other two places form a hyperbolic contracting/expanding pair ($h_{\mathrm{top}}(M_\alpha) > 0$). Then:*
   - *(Expansiveness `[NULL]`):* *$M_\alpha$ is **NOT expansive** on $X$ (arbitrarily small perturbations purely in the $v_0$-coordinate stay uniformly bounded by $\epsilon$ for ALL $n \in \mathbb{Z}$).*
   - *(Homoclinic Collapse `[NULL]`):* *The **ENTIRE homoclinic group on $X$ collapses strictly to zero**:*
     $$\boxed{\;\Delta(X, M_\beta) \;=\; \Delta(X, M_{\bar\beta}) \;=\; \Delta(X, M_q) \;=\; \{0\}!\;} \tag{1.6}$$
   - *(Exact One-Sided Asymptotic Behavior):* *For $M_q$, $h_v^{(q)} := [0, v, 0] = [v, 0, -v]$ ($v \in E[1/7] \setminus \{0\}$) converges to $0$ as $n \to +\infty$ ($|q|_\beta = 1/7$), while as $n \to -\infty$ its $\bar\beta$-coordinate vanishes ($|q^{-1}|_{\bar\beta} = 1/7$) and its $\mathbb{C}$-coordinate orbits **densely on the circle $|z| = |v|$** (never converging to $0$). Symmetrically, for $M_\beta$, $h_v^{(\beta)} := [v, 0, 0] = [0, v, v]$ converges to $0$ as $n \to -\infty$, while as $n \to +\infty$ its $\beta$-coordinate vanishes and its $\bar\beta$-coordinate orbits inside the $\bar\beta$-adic sphere $|w|_{\bar\beta} = |v|_{\bar\beta}$.*

3. **Elliptic / Finite-Order Regime ($a = b = 0$, $\alpha = \rho^c$):** *All three places are neutral; $M_\alpha^6 = \mathrm{id}$, $h_{\mathrm{top}} = 0$, $\Delta(X, M_\alpha) = \{0\}$.*

*Proof.*
Let $h = [x, y, w] \in \Delta(X, M_\alpha)$. Because $M_\alpha^n h \to 0$ as $n \to \pm\infty$, there exist $v_n \in E[1/7]$ such that
$$(\alpha^n x + v_n,\;\; \alpha^n y - v_n,\;\; \alpha^n w - v_n) \;\longrightarrow\; (0, 0, 0) \quad \text{in } \mathbb{C} \times K_\beta \times K_{\bar\beta} \qquad (n \to \pm\infty).$$
Multiplying the $n$-th vector by $\alpha$ (continuous on all three local fields) and subtracting the $(n+1)$-th vector shows that $\Delta_-(\alpha v_n - v_{n+1}) \to (0, 0, 0)$ as $n \to \pm\infty$. By (1.3), $\Delta_- E[1/7]$ is **discrete** in $\mathbb{C} \times K_\beta \times K_{\bar\beta}$ (any $u \in E[1/7]$ with $|u|_{\mathbb{C}} < 1$ and $|u|_\beta, |u|_{\bar\beta} \le 1$ lies in $E$ with norm $< 1$, hence $u = 0$). Therefore there exist $N_+, N_- \ge 0$ and fixed elements $v_+, v_- \in E[1/7]$ such that $v_n = \alpha^n v_+$ for all $n \ge N_+$ and $v_n = \alpha^n v_-$ for all $n \le -N_-$.
- At each place $v \in \{\infty, \beta, \bar\beta\}$:
  - As $n \to +\infty$, $|\alpha|_v \ge 1$ forces the $v$-coordinate of $(x + v_+, y - v_+, w - v_+)$ to be **strictly zero**;
  - As $n \to -\infty$, $|\alpha|_v \le 1$ forces the $v$-coordinate of $(x + v_-, y - v_-, w - v_-)$ to be **strictly zero**.
- **In Regime (2) (one-place-neutral, $|\alpha|_{v_0} = 1$):** BOTH inequalities $|\alpha|_{v_0} \ge 1$ and $|\alpha|_{v_0} \le 1$ hold simultaneously at $v_0$! Thus at $v_0$ the coordinate must equal BOTH $\pm v_+$ AND $\pm v_-$, forcing **$v_+ = v_-$**! The remaining two places (one with $|\alpha| > 1$, one with $|\alpha| < 1$) force the remaining two coordinates to equal $\pm v_+$ and $\pm v_- = \pm v_+$, respectively. Hence $(x, y, w) = \Delta_-(-v_+) \in \Delta_- E[1/7]$, proving $h = 0$ identically!
- **In Regime (1) ($|\alpha|_v \neq 1$ for all $v$):** Every place lies cleanly in $S_+$ (fixing that coordinate to $\pm v_+$) or $S_-$ (fixing it to $\pm v_-$). Subtracting $\Delta_-(-v_+)$ shifts $v_+$ to $0$, giving $h = h_{v_- - v_+}$ uniquely parametrized by $v := v_- - v_+ \in E[1/7]$, proving $\Delta(X, M_\alpha) \cong E[1/7]$! $\blacksquare$

---

## Part II — Eisenstein $S$-Integer Loop Pruning, Exact LTE Law, & Broken-DFT Second-Prime Detector

We now generalize the rational $S$-integer loop-pruning theorem of [`cyclic_adelic_operator_algebra_handoff.md`](file:///D:/Math/operator_theory/cyclic_adelic_operator_algebra_handoff.md) (§8) to the Eisenstein solenoid $X$ and its multi-prime extensions $X_S$.

### 2.1 Theorem 2.1: Exact Two-Prime Loop Pruning & Eisenstein Lifting-The-Exponent (LTE) Law

On the two-prime solenoid $X = (\mathbb{C} \times K_\beta \times K_{\bar\beta}) / \Delta_- E[1/7]$, consider the $C_6$-twisted fixed-point subgroup $\ker(M_\beta^N - R^k \text{ on } X)$ for $N \ge 1$ and $k \in \{0, 1, 2, 3, 4, 5\}$. Since $a_{N,k} := \beta^N - \rho^k \neq 0$ acts invertibly on $\mathbb{C} \times K_\beta \times K_{\bar\beta}$, lifting to the quotient identifies $\ker(M_\beta^N - R^k \text{ on } X) \cong E[1/7] / a_{N,k} E[1/7]$. Because $v_\beta(\beta^N - \rho^k) = 0$ always, inverting $\beta$ leaves $P_{N,k} = N(\beta^N - \rho^k)$ unchanged, while inverting $\bar\beta$ strips out the exact $\bar\beta$-primary factor $7^{v_{\bar\beta}(\beta^N - \rho^k)}$:
$$P_{N,k}^{(7)} \;:=\; \bigl|\ker(M_\beta^N - R^k \text{ on } X)\bigr| \;=\; N(\beta^N - \rho^k) \cdot |\beta^N - \rho^k|_{\bar\beta} \;=\; \frac{P_{N,k}}{7^{v_{\bar\beta}(\beta^N - \rho^k)}}. \tag{2.1}$$

**Theorem 2.1 (Eisenstein Lifting-The-Exponent Law for $v_{\bar\beta}(\beta^N - \rho^k)$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `2`).**
*In $E = \mathbb{Z}[\omega]$, the exact algebraic identity*
$$\boxed{\;\beta \;=\; (-\omega)(1 + \omega\bar\beta) \;=\; \rho^{-1}(1 + \omega\bar\beta)\;} \tag{2.2}$$
*holds identically (hence $\beta \equiv \rho^{-1} \equiv 5 \pmod{\bar\beta}$ and $\beta - \rho^5 = \bar\beta \rho$). Consequently, for **EVERY** $N \ge 1$ and **EVERY** twist $k \in \{0, 1, 2, 3, 4, 5\}$ (exhaustively verified across all `720` pairs $N = 1 \dots 120$, $k = 0 \dots 5$ in Check `2`):*
$$\boxed{\;v_{\bar\beta}(\beta^N - \rho^k) \;=\; \begin{cases} 1 + v_7(N), & \text{if } k \equiv -N \pmod 6, \\ 0, & \text{otherwise,}\end{cases} \qquad\text{so}\qquad P_{N,k}^{(7)} \;=\; \begin{cases} P_{N,k} \big/\, 7^{1 + v_7(N)}, & \text{if } k \equiv -N \pmod 6, \\ P_{N,k}, & \text{otherwise.}\end{cases}\;} \tag{2.3}$$
*In particular, for every loop length $N \ge 1$, inverting $\bar\beta$ prunes **EXACTLY ONE** twist $k^*(N) \equiv -N \pmod 6$ (by $7$ whenever $7 \nmid N$, by $49$ at $N = 7$ where $P_{7,5} = 825{,}307 \mapsto 16{,}843$, etc.) and leaves all five other twists **100% unpruned**!*

*Proof.*
Verify (2.2) directly: $(-\omega)(1 + \omega(2 - \omega)) = (-\omega)(1 + 2\omega + 1 + \omega) = (-\omega)(2 + 3\omega) = -2\omega + 3 + 3\omega = 3 + \omega = \beta$. Reducing modulo $\bar\beta$ ($\omega \equiv 2 \pmod{\bar\beta}$, $\rho = 1 + \omega \equiv 3 \pmod{\bar\beta}$, multiplicative order $6$ in $\mathbb{F}_7^\times$) yields $\beta^N - \rho^k \equiv \rho^{-N} - \rho^k \pmod{\bar\beta}$, which vanishes mod $\bar\beta$ if and only if $k \equiv -N \pmod 6$. At the unique matching twist $k \equiv -N \pmod 6$, we have $\rho^k = \rho^{-N}$, so by (2.2):
$$\beta^N - \rho^k \;=\; \rho^{-N}\bigl((1 + \omega\bar\beta)^N - 1\bigr).$$
In the unramified odd-prime DVR $A_{\bar\beta} \cong \mathbb{Z}_7$ (uniformizer $\bar\beta$, $v_{\bar\beta}(7) = 1$, $v_{\bar\beta}(\omega) = 0$), write $N = 7^e m$ with $7 \nmid m$. For any $x \in \bar\beta A_{\bar\beta} \setminus \bar\beta^2 A_{\bar\beta}$ (i.e. $v_{\bar\beta}(x) = r \ge 1$), $(1 + x)^7 - 1 = 7x + \sum_{j=2}^6 \binom{7}{j} x^j + x^7$ has leading term $7x$ of valuation $r + 1$, whereas every middle term has valuation $\ge 1 + 2r \ge r + 2$ and $x^7$ has valuation $7r \ge r + 2$ (since $p = 7 > 2$). Inducting on $e = v_7(N)$ gives $v_{\bar\beta}((1 + \omega\bar\beta)^{7^e} - 1) = 1 + e$, and raising to the $m$-th power ($7 \nmid m$) preserves the valuation since $(1 + y)^m - 1 \equiv m y \pmod{y^2}$. Hence $v_{\bar\beta}(\beta^N - \rho^{-N}) = 1 + v_7(N)$ unconditionally. $\blacksquare$

---

### 2.2 Theorem 2.2: Broken-$C_6$-DFT Second-Prime Detector, Blind $\beta^N$ Recovery, & Full Adelic Collapse

On the single-prime solenoid $\Sigma_\beta$, the $6$-point $C_6$-DFT $\widehat{P}_{N,m} := \frac{1}{6}\sum_{k=0}^5 P_{N,k}\rho^{mk}$ satisfies **three identically vanishing checksum modes** $\widehat{P}_{N,2} = \widehat{P}_{N,3} = \widehat{P}_{N,4} = 0$ ([`eisenstein_matrix_adic_handoff.md`](file:///D:/Math/operator_theory/eisenstein_matrix_adic_handoff.md) §6). Theorem 2.1 proves that inverting the hidden second prime $\bar\beta$ **breaks all three checksum modes cleanly**, turning them into an **exact algebraic detector** for $\bar\beta$!

**Theorem 2.2 (Broken-$C_6$-DFT Second-Prime Detector & Blind Reconstruction; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `2`).**
*Let $k^*(N) := (-N) \bmod 6$, let $\Delta_N := P_{N, k^*(N)} - P_{N, k^*(N)}^{(7)} = P_{N, k^*(N)}(1 - 7^{-(1+v_7(N))}) > 0$, and let $\widehat{P}_{N,m}^{(7)} := \frac{1}{6}\sum_{k=0}^5 P_{N,k}^{(7)}\rho^{mk}$ be the $C_6$-DFT of the two-prime counts. Then for EVERY $N \ge 1$ (certified for $N = 1 \dots 120$ in Check `2`):*

1. *(Exact Rank-One Broken Checksum Signature):* *All three previously vanishing modes become strictly nonzero with exact closed form*
   $$\boxed{\;\widehat{P}_{N,m}^{(7)} \;=\; -\frac{\Delta_N}{6}\,\rho^{-mN} \qquad (m \in \{2, 3, 4\}).\;} \tag{2.4}$$
2. *(Blind Detection of the Hidden Second Prime & Exact Recovery of $\beta^N$):* *An observer given **ONLY** the six two-prime counts $P_{N,0}^{(7)}, \dots, P_{N,5}^{(7)}$ and $N$ recovers EVERY hidden invariant algebraically:*
   - *Pruning defect:* $\Delta_N = -6(-1)^N \widehat{P}_{N,3}^{(7)}$;
   - *Unique pruned twist:* $\rho^{k^*(N)} = \widehat{P}_{N,4}^{(7)} / \widehat{P}_{N,3}^{(7)}$;
   - *Hidden second-prime pruning factor:* $\bigl(P_{N, k^*(N)}^{(7)} + \Delta_N\bigr) \big/ P_{N, k^*(N)}^{(7)} = 7^{1 + v_7(N)}$;
   - *Exact base power $\beta^N$ (automatically cancelling the pruned twist!):*
     $$\boxed{\;\beta^N \;=\; (-1)^N \widehat{P}_{N,4}^{(7)} - \widehat{P}_{N,1}^{(7)} \;=\; -\frac{1}{3}\sum_{\substack{0 \le k \le 5 \\ k \not\equiv N \pmod 2}} P_{N,k}^{(7)}\,\rho^k.\;} \tag{2.5}$$
3. *(General $S$-Pruning & Full Eisenstein Adelic Limit):* *For any finite set of Eisenstein primes $S \ni \beta$, on $X_S = (\mathbb{C} \times \prod_{\mathfrak{p} \in S} K_{\mathfrak{p}}) / \Delta_- E[S^{-1}]$ we have $P_{N,k}^{(S)} = N(\beta^N - \rho^k)\prod_{\mathfrak{p} \in S}|\beta^N - \rho^k|_{\mathfrak{p}}$ while $h_{\mathrm{top}}(M_\beta \text{ on } X_S) = \ln 7$ stays constant. In the **full Eisenstein adelic solenoid** $\mathbb{A}_{\mathbb{Q}(\omega)} / \mathbb{Q}(\omega)$ (Pontryagin dual $\mathbb{Q}(\omega)$), $\beta^N - \rho^k \in \mathbb{Q}(\omega)^\times$ is invertible for ALL $N \ge 1, k \in \{0..5\}$, collapsing **ALL nontrivial twisted loops to $P_{N,k}^{(\mathrm{all})} = 1$** while preserving $h_{\mathrm{top}}(M_\beta) = \ln 7$!*

*Proof.*
By Theorem 2.1, $P_{N,k}^{(7)} = P_{N,k} - \Delta_N \delta_{k, k^*(N)}$. Taking the $C_6$-DFT gives $\widehat{P}_{N,m}^{(7)} = \widehat{P}_{N,m} - \frac{\Delta_N}{6}\rho^{m k^*(N)} = \widehat{P}_{N,m} - \frac{\Delta_N}{6}\rho^{-mN}$. Since $\widehat{P}_{N,m} = 0$ for $m \in \{2, 3, 4\}$, (2.4) follows immediately, with $\widehat{P}_{N,3}^{(7)} = -\frac{\Delta_N}{6}(-1)^N$ and $\widehat{P}_{N,4}^{(7)}/\widehat{P}_{N,3}^{(7)} = \rho^{-N} = \rho^{k^*(N)}$. Finally, because $\rho^{-4N} = (-1)^N\rho^{-N}$,
$$(-1)^N \widehat{P}_{N,4}^{(7)} - \widehat{P}_{N,1}^{(7)} \;=\; (-1)^N\!\left(-\frac{\Delta_N}{6}\rho^{-4N}\right) - \left(-\beta^N - \frac{\Delta_N}{6}\rho^{-N}\right) \;=\; \beta^N,$$
proving (2.5) unconditionally! (At $N=1$: $P_{1,k}^{(7)} = [3, 4, 9, 13, 12, 1]$, $-\frac{1}{3}(3\cdot 1 + 9\omega + 12(-1-\omega)) = 3 + \omega = \beta$, and $\widehat{P}_{1,3}^{(7)} = +1 \implies \Delta_1 = 6 \implies 7/1 = 7$!) $\blacksquare$

#### Table 2.1 — Exact Multi-Prime Eisenstein $S$-Pruning Progression ($N = 1 \dots 6$, Check `2`)

| $N$ | $S = \{\beta\}$ ($P_{N,k}$) | $S = \{\beta, \bar\beta\}$ ($P_{N,k}^{(7)}$, pruned $k^*$) | $S \cup \{1 - \omega\}$ (norm $3$) | $S \cup \{1 - \omega, 2\}$ (norm $4$) | Full Adelic $\mathbb{A}_{\mathbb{Q}(\omega)}/\mathbb{Q}(\omega)$ |
|---:|---|---|---|---|---|
| **1** | `[3, 4, 9, 13, 12, 7]` | `[3, 4, 9, 13, 12, 1]` ($k^*=5$, $\div 7$) | `[1, 4, 1, 13, 4, 1]` | `[1, 1, 1, 13, 1, 1]` | `[1, 1, 1, 1, 1, 1]` |
| **2** | `[39, 37, 48, 61, 63, 52]` | `[39, 37, 48, 61, 9, 52]` ($k^*=4$, $\div 7$) | `[13, 37, 16, 61, 1, 52]` | `[13, 37, 1, 61, 1, 13]` | `[1, 1, 1, 1, 1, 1]` |
| **3** | `[324, 307, 327, 364, 381, 361]` | `[324, 307, 327, 52, 381, 361]` ($k^*=3$, $\div 7$) | `[4, 307, 109, 52, 127, 361]` | `[1, 307, 109, 13, 127, 361]` | `[1, 1, 1, 1, 1, 1]` |
| **4** | `[2379, 2308, 2331, 2425, 2496, 2473]` | `[2379, 2308, 333, 2425, 2496, 2473]` ($k^*=2$, $\div 7$) | `[793, 2308, 37, 2425, 832, 2473]` | `[793, 577, 37, 2425, 13, 2473]` | `[1, 1, 1, 1, 1, 1]` |
| **5** | `[16833, 16597, 16572, 16783, 17019, 17044]` | `[16833, 2371, 16572, 16783, 17019, 17044]` ($k^*=1$, $\div 7$) | `[5611, 2371, 5524, 16783, 1891, 17044]` | `[5611, 2371, 1381, 16783, 1891, 4261]` | `[1, 1, 1, 1, 1, 1]` |
| **6** | `[117936, 117253, 116967, 117364, 118047, 118333]` | `[16848, 117253, 116967, 117364, 118047, 118333]` ($k^*=0$, $\div 7$) | `[208, 117253, 38989, 117364, 39349, 118333]` | `[13, 117253, 38989, 29341, 39349, 118333]` | `[1, 1, 1, 1, 1, 1]` |

*(Notice at $N = 7, k^* = 5$: $P_{7,5} = 825{,}307$ jumps to a $7^2 = 49$ pruning, dropping to $P_{7,5}^{(7)} = 16{,}843$!)*

---

## Part III — True Matrix-Base & Non-Commutative $M_2(\mathbb{Z}[\omega])$ Eisenstein Matrix-Adic Solenoids

Scalar Eisenstein multiplication $M(\beta)$ is conformal, commutative, and semisimple. To map the full landscape of expanding matrix-adic solenoids $\Sigma_B = (\mathbb{R}^n \times V_B) / \Delta_- L_B$ (with $A_B = \varprojlim_k L/B^k L$), we classify expanding integer and $M_2(\mathbb{Z}[\omega])$ matrices into **four structurally distinct classes**.

#### Table 3.1 — Complete 4-Class Taxonomy of Expanding Matrix-Adic Bases (Check `3`)

| Class | Canonical Witness Matrix $B$ | Real Dim | Eigenvalues & $|\det_{\mathbb{R}} B|$ | Exact SNF of $B^k$ ($L / B^k L$) | Adic Completion $A_B$ | Key Structural Phenomenon |
|---|---|:---:|---|---|---|---|
| **I · Companion / Ring** | $\begin{pmatrix}0&2\\1&0\end{pmatrix}$ / $M(3,1)$ | $2$ | $\pm\sqrt{2}$ (`2`) / $3+\omega$ (`7`) | $(2^{\lfloor k/2\rfloor}, 2^{\lceil k/2\rceil})$ / $(1, 7^k)$ | $\mathbb{Z}_2[\sqrt{2}]$ / $\mathbb{Z}_7$ | Commutative algebraic-integer ring completion |
| **II · Anisotropic Hyperbolic** | $B_{\mathrm{ram}} = \begin{pmatrix}3&1\\1&2\end{pmatrix}$ vs. $B_{\mathrm{split}} = \begin{pmatrix}4&1\\1&3\end{pmatrix}$ | $2$ | $\frac{5\pm\sqrt{5}}{2}$ (`5`) vs. $\frac{7\pm\sqrt{5}}{2}$ (`11`) | $(5^{\lfloor k/2\rfloor}, 5^{\lceil k/2\rceil})$ vs. $(1, 11^k)$ | $\mathbb{Z}_5[\sqrt{5}]$ vs. $\mathbb{Z}_{11}$ | Distinct real Lyapunov exp. ($\ln\lambda_+ \neq \ln\lambda_-$), non-conformal self-affine tile |
| **III · Non-Diag. Jordan Block** | $B_J = \begin{pmatrix}2&1\\0&2\end{pmatrix}$ | $2$ | $2, 2$ (mult. 2, geom. 1; `4`) | $(2^{k-1}, 2^{k+1})$ odd $k$; $(2^k, 2^k)$ even $k$ | $\mathbb{Z}_2^2$ *(cofinal)* with dual-number shear $\mathbb{Z}_2[\varepsilon]/(\varepsilon^2)$ | Parity-oscillating SNF; fixed-point group separates $B_J$ from $2I$ at $N=6$! |
| **IV · Non-Commutative 4D $M_2(\mathbb{Z}[\omega])$** | $B_1 = \begin{pmatrix}0&-\beta\\1&1\end{pmatrix}$, $B_2 = \begin{pmatrix}1&-\beta\\1&0\end{pmatrix}$, $B_3 = \begin{pmatrix}\beta&1\\\beta^2&\beta\rho\end{pmatrix}$ | $4$ | $B_1, B_2$: `1.5418, 1.7160` (`7`); $B_3$: `1.5364, 4.5562` (`49`) | $B_1, B_2$: cyclic $\mathbb{Z}/7^k\mathbb{Z}$; $B_3$: rank-2 over $A_\beta$ | $B_1, B_2$: $\mathbb{Z}_7$ (1D adic / 4D real!); $B_3$: $\mathbb{Z}_7^2$ | $[B_1, B_2] \neq 0$, non-commuting carries, hyperbolic ($d_{\mathrm{BT}}=k$) vs. period-4 elliptic Bruhat–Tits dynamics |

---

### 3.1 Theorem 3.1: Classes I–III — Anisotropic Real-Quadratic Completions & Jordan-Block Shearing

**Theorem 3.1 (Anisotropic Split/Ramified Real-Quadratic & Non-Semisimple Jordan-Block Matrix-Adic Systems; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]`, Check `3`).**

1. *(Class II — Anisotropic Real-Quadratic Dichotomy):*
   - *For $B_{\mathrm{ram}} = \begin{pmatrix} 3 & 1 \\ 1 & 2 \end{pmatrix}$ ($\chi(t) = t^2 - 5t + 5$, eigenvalues $\lambda_\pm = \frac{5 \pm \sqrt{5}}{2} \approx 3.618034, 1.381966 > 1$, ratio $\phi^2$, entropy $\ln 5$), we have the exact identity $B_{\mathrm{ram}}^2 = 5 U$ with $U = B_{\mathrm{ram}} - I = \begin{pmatrix} 2 & 1 \\ 1 & 1 \end{pmatrix} \in \operatorname{SL}_2(\mathbb{Z})$. Hence $\operatorname{SNF}(B_{\mathrm{ram}}^k) = (5^{\lfloor k/2 \rfloor}, 5^{\lceil k/2 \rceil})$ for ALL $k \ge 1$ and $A_{B_{\mathrm{ram}}} \cong \mathbb{Z}_5[\sqrt{5}]$ (ramified real-quadratic completion).*
   - *By contrast, for $B_{\mathrm{split}} = \begin{pmatrix} 4 & 1 \\ 1 & 3 \end{pmatrix}$ ($\chi(t) = t^2 - 7t + 11$, $\lambda_\pm = \frac{7 \pm \sqrt{5}}{2} \approx 4.618034, 2.381966 > 1$), $11$ splits in $\mathbb{Q}(\sqrt{5})$, so $\operatorname{SNF}(B_{\mathrm{split}}^k) = (1, 11^k)$ is **cyclic** for ALL $k \ge 1$ and $A_{B_{\mathrm{split}}} \cong \mathbb{Z}_{11}$.*

2. *(Class III — Non-Diagonalizable Jordan Block $B_J = \begin{pmatrix} 2 & 1 \\ 0 & 2 \end{pmatrix} = 2I + N$, $N^2 = 0$):*
   - *(Exact Parity-Oscillating SNF):* *Since $B_J^k = \begin{pmatrix} 2^k & k \cdot 2^{k-1} \\ 0 & 2^k \end{pmatrix}$, the gcd of entries is $2^{k-1}\gcd(2, k)$, yielding for ALL $k \ge 1$:*
     $$\boxed{\;L / B_J^k L \;\cong\; \begin{cases} \mathbb{Z}/2^{k-1}\mathbb{Z} \times \mathbb{Z}/2^{k+1}\mathbb{Z}, & k \text{ odd } (k=1: \mathbb{Z}/4\mathbb{Z},\; k=3: \mathbb{Z}/4 \times \mathbb{Z}/16), \\ \mathbb{Z}/2^k\mathbb{Z} \times \mathbb{Z}/2^k\mathbb{Z}, & k \text{ even } (k=2: (\mathbb{Z}/4)^2,\; k=4: (\mathbb{Z}/16)^2).\end{cases}\;} \tag{3.1}$$
   - *(Cofinal Topological Group Identification & Dual-Number Action):* *Because $B_J^{k+1} L \subseteq 2^k L \subseteq B_J^{k-1} L$ for all $k \ge 1$, the filtrations $\{B_J^k L\}$ and $\{2^k L\}$ are **cofinal**, proving $A_{B_J} \cong \mathbb{Z}_2^2$ (as an additive topological group) and $V_{B_J} \cong \mathbb{Q}_2^2$, while the subring generated by $B_J$ in $\operatorname{End}(A_{B_J})$ is the **non-reduced dual-number ring $\mathbb{Z}_2[\varepsilon]/(\varepsilon^2)$** ($\varepsilon = N$).*
   - *(Fixed-Point Group Separation from $2I$ Despite Identical Counts):* *Both $B_J$ and $2I$ have **identical** untwisted fixed-point counts $|\operatorname{Fix}(T^N)| = (2^N - 1)^2$ and identical entropy $2\ln 2$. Yet the exact Smith Normal Form of $B_J^N - I$ is $(g_N, (2^N-1)^2/g_N)$ where $g_N := \gcd(N, 2^N - 1)$:*
     $$\boxed{\;\operatorname{Fix}(T_{B_J}^N) \;\cong\; \mathbb{Z}/g_N\mathbb{Z} \times \mathbb{Z}/\bigl((2^N - 1)^2/g_N\bigr)\mathbb{Z} \qquad \bigl(g_N = \gcd(N, 2^N - 1)\bigr),\;} \tag{3.2}$$
     *which is **cyclic** whenever $\gcd(N, 2^N - 1) = 1$ ($N = 1..5$) and first splits at $N = 6$ into **$\mathbb{Z}/3\mathbb{Z} \times \mathbb{Z}/1323\mathbb{Z}$** (vs. $(\mathbb{Z}/63\mathbb{Z})^2$ for $2I$)!*
   - *(Sheared Digit Tile):* *For $D = \{0, 1\}^2$, $B_J^{-j} = 2^{-j}\begin{pmatrix} 1 & -j/2 \\ 0 & 1 \end{pmatrix}$ generates the sheared unit-area tile $\mathcal{T}_{B_J} = \{(u - s(y), y) : u, y \in [0, 1]\}$ where $s(y) = \frac{1}{2}\sum_{j \ge 1} j 2^{-j} b_j(y) \in [0, 1]$, tiling $\mathbb{R}^2$ by $\mathbb{Z}^2$ with horizontal shear bounded in $[-1, 1]$.*

*Proof.*
All SNF formulas follow directly from $\operatorname{SNF}\begin{pmatrix} a & b \\ c & d \end{pmatrix} = (\gcd(a,b,c,d),\; |\det|/\gcd)$. For $B_J$, $B_J^{k+1} = 2^k\begin{pmatrix} 2 & k+1 \\ 0 & 2 \end{pmatrix} \in 2^k M_2(\mathbb{Z})$ and $2^{k+1} B_J^{-k} = \begin{pmatrix} 2 & -k \\ 0 & 2 \end{pmatrix} \in M_2(\mathbb{Z})$, proving cofinality $B_J^{k+1} L \subseteq 2^k L \subseteq B_J^{k-1} L$. For $B_J^N - I = \begin{pmatrix} 2^N - 1 & N \cdot 2^{N-1} \\ 0 & 2^N - 1 \end{pmatrix}$, since $2^N - 1$ is odd, $\gcd(2^N - 1, N \cdot 2^{N-1}) = \gcd(2^N - 1, N) = g_N$, yielding (3.2) unconditionally. $\blacksquare$

---

### 3.2 Theorem 3.2: Class IV — Non-Commutative 4D $M_2(\mathbb{Z}[\omega])$ Systems, Carry Cocycles, & Bruhat–Tits Dynamics

Now pass to **4 real dimensions** $L := \mathbb{Z}[\omega]^2 \cong A_2 \oplus A_2$ and construct three concrete non-scalar expanding Eisenstein matrices in $M_2(\mathbb{Z}[\omega])$:
$$B_1 := \begin{pmatrix} 0 & -\beta \\ 1 & 1 \end{pmatrix}, \qquad B_2 := \begin{pmatrix} 1 & -\beta \\ 1 & 0 \end{pmatrix}, \qquad B_3 := \begin{pmatrix} \beta & 1 \\ \beta^2 & \beta\rho \end{pmatrix} \;\in\; M_2(\mathbb{Z}[\omega]). \tag{3.3}$$
Under the exact $4 \times 4$ integer embedding $M_2(\mathbb{Z}[\omega]) \hookrightarrow M_4(\mathbb{Z})$ replacing each entry $z$ by $M(z) \in M_2(\mathbb{Z})$, we have $|\det_{\mathbb{R}}(B)| = N_{\mathbb{Q}(\omega)/\mathbb{Q}}(\det_{\mathbb{Z}[\omega]} B) = |L / B L|$.

**Theorem 3.2 (Non-Commutative 4D Eisenstein Matrix-Adic Systems, Cross-Matrix Carry Non-Commutativity, & Bruhat–Tits Tree Dichotomy; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` + `[NULL]`, Check `3`).**

1. *(Strict 4D Expansion, Coset Cardinality, & Non-Commutativity):*
   - *$\det_{\mathbb{Z}[\omega]}(B_1) = \det_{\mathbb{Z}[\omega]}(B_2) = \beta$ ($|\det_{\mathbb{R}}| = \mathbf{7}$ cosets in $\mathbb{R}^4$!), common characteristic polynomial $t^2 - t + \beta$ with strictly expanding complex eigenvalues $|\lambda_1| \approx 1.71597 > 1$, $|\lambda_2| \approx 1.54184 > 1$, yet **strictly non-commuting**:*
     $$[B_1, B_2] \;=\; B_1 B_2 - B_2 B_1 \;=\; \begin{pmatrix} 0 & 2\beta \\ 2 & 0 \end{pmatrix} \;\neq\; 0. \tag{3.4}$$
   - *$\det_{\mathbb{Z}[\omega]}(B_3) = \beta^2 \omega$ ($|\det_{\mathbb{R}}| = \mathbf{49}$ cosets in $\mathbb{R}^4$), strictly expanding eigenvalues $|\lambda_1| \approx 4.55621 > 1$, $|\lambda_2| \approx 1.53637 > 1$.*

2. *(Exact Non-Commutative Matrix-Adic Carry Law & Cross-Matrix Non-Commutativity):*
   - *For $B_1$ ($x \in B_1 L \iff \beta \mid x_1$) and $B_2$ ($x \in B_2 L \iff \beta \mid (x_1 - x_2)$), the 7-element set $D := \{(d, 0) : d \in \{0\} \cup \mu_6\}$ is a complete coset digit system for **BOTH** $B_1$ and $B_2$. Defining digit extraction $\delta_B(x) \in D$, quotient shift $T_B(x) := B^{-1}(x - \delta_B(x))$, and carry $c_B(x, y) := B^{-1}(\delta_B(x) + \delta_B(y) - \delta_B(x+y)) \in L$, we have for all $x, y, z \in L$ (verified across `300` random triples for both $B_1$ and $B_2$ in Check `3`):*
     $$T_B(x + y) \;=\; T_B(x) + T_B(y) + c_B(x, y), \qquad c_B(x, y) + c_B(x + y, z) \;=\; c_B(y, z) + c_B(x, y + z). \tag{3.5}$$
   - *Defining the shift-up operator $S_B(x) := B x$, cross-matrix carries fail sharply to commute:*
     $$[T_{B_1}, S_{B_2}](x) \;=\; (B_1^{-1} B_2 - B_2 B_1^{-1}) x + B_2 B_1^{-1}\delta_{B_1}(x) - B_1^{-1}\delta_{B_1}(B_2 x),$$
     *with explicit witness $w = (1, \omega) \in \mathbb{Z}[\omega]^2$: $[T_{B_1}, S_{B_2}](w) = (1 - 2\omega, 0) \neq (3\omega, -\omega) = [T_{B_2}, S_{B_1}](w)$ and $T_{B_1}(T_{B_2}(w)) \neq T_{B_2}(T_{B_1}(w))$!*

3. *(Bruhat–Tits Tree Dichotomy in $\operatorname{PGL}_2(K_\beta)$):* *Let $\mathcal{B}_7$ be the $8$-valent Bruhat–Tits tree of homothety classes of $A_\beta$-lattices in $K_\beta^2$ (`[CITED]` Serre, Trees), with exact vertex distance $d_{\mathrm{BT}}([A_\beta^2], [g A_\beta^2]) = v_\beta(\det g) - 2 \min_{i,j} v_\beta(g_{ij})$:*
   - **$B_1, B_2$ are HYPERBOLIC of exact translation speed $1$ along TWO DISTINCT geodesic axes:**
     $$d_{\mathrm{BT}}\bigl([A_\beta^2],\; [B_1^k A_\beta^2]\bigr) \;=\; d_{\mathrm{BT}}\bigl([A_\beta^2],\; [B_2^k A_\beta^2]\bigr) \;=\; k \quad (\forall\, k \ge 1), \qquad d_{\mathrm{BT}}\bigl([A_\beta^2],\; [B_1 B_2 A_\beta^2]\bigr) \;=\; 2.$$
     *Because $\chi_{B_1}(t) = t^2 - t + \beta \equiv t(t - 1) \pmod\beta$ Hensel-splits into one contracting root $\mu_1 \in \beta A_\beta$ and one unit root $\mu_2 \in 1 + \beta A_\beta$, the completion $A_{B_1} = \varprojlim L/B_1^k L \cong A_\beta \cong \mathbb{Z}_7$ is **1-dimensional over $A_\beta$** (a rank-1 adic / 4D Archimedean solenoid $\Sigma_{B_1} = (\mathbb{C}^2 \times K_\beta)/\Delta_- L_{B_1}$ with $h_{\mathrm{top}} = \ln 7$)!*
   - **$B_3$ is ELLIPTIC of exact period $4$ in $\mathcal{B}_7$:**
     $$d_{\mathrm{BT}}\bigl([A_\beta^2],\; [B_3^k A_\beta^2]\bigr) \;=\; \begin{cases} 0, & 4 \mid k, \\ 2, & 4 \nmid k\end{cases} \qquad (\text{since } B_3^4 \in \beta^4 \operatorname{GL}_2(A_\beta)!),$$
     *with full rank-2 completion $A_{B_3} \cong A_\beta^2 \cong \mathbb{Z}_7^2$ and $h_{\mathrm{top}} = 2\ln 7$!*

4. *(Subtlety of Matrix-Adic Localization & Non-Central Twists):*
   - *Even though $v_\beta(\det_{\mathbb{Z}[\omega]}(B_1^N - I_2)) = 1$ for EVERY $N \ge 1$ (since $B_1^N \equiv \begin{pmatrix}0&0\\1&1\end{pmatrix} \pmod\beta$ has eigenvalue $1 \bmod \beta$), $(B_1^N - I_2)$ is **NOT pruned** on $L_{B_1} = \bigcup_{j \ge 0} B_1^{-j} L$ because the $\mu_2$-eigenline is NOT inverted in $L_{B_1}$ (certified: $\min v_\beta(B_1^j (B_1 - I_2)^{-1}) = -1$ for all $j \ge 1$)! Hence $|\ker(T_{B_1}^N - \rho^k I_2 \text{ on } \Sigma_{B_1})| = |\det_{\mathbb{R}}(B_1^N - \rho^k I_2)|$ for ALL $N, k$ (e.g. $N=1$: `[7, 3, 7, 21, 13, 3]`, $N=2$: `[147, 121, 39, 13, 21, 73]`).*
   - *(` [NULL]` Non-Invariance of $L_{B_1}$ under Non-Central Twists):* *Non-central $U_{\mathrm{swap}} = \begin{pmatrix} 0 & 1 \\ 1 & 0 \end{pmatrix}$ does NOT preserve the $\mu_1$-eigenline mod $\beta^2$, hence does NOT preserve $L_{B_1}$ (Check `3`: $U_{\mathrm{swap}} B_1^{-2} e_1 \notin L_{B_1}$); it acts cleanly on the 4-torus $\mathbb{C}^2/L$ (hitting a singular 2D continuum $\det(B_1 - U_{\mathrm{swap}}) = 0$ at $N = 1$, and isolated counts `21, 441, 3108, 16317, 106281` for $N = 2..6$) and on the full $\beta$-localized solenoid $(\mathbb{C}^2 \times K_\beta^2)/\Delta_- L[1/\beta]$ (where $v_\beta$ IS pruned to `3, 63, 444, 2331, 15183`!).* $\blacksquare$

---

## Part IV — Double-Loop Fusion: Scale-Infinity Loop ($\Sigma_\beta / C_{N,k}$) $\times$ Value-Infinity Projective Wheel ($\mathbb{P}^1$, $\infty = -\infty$)

We now fuse the two canonical "loops at infinity":
1. **Scale-infinity loop:** the finite twisted quotient rings $C_{N,k} := E / (\beta^N - \rho^k) E$ ($|C_{N,k}| = P_{N,k} = N(\beta^N - \rho^k) \ge 3$) carrying the invertible solenoid shift $T(x) = \beta x$ (since $\beta^N = \rho^k \in C_{N,k}^\times$ is a unit of order dividing $6$, so $\beta \in C_{N,k}^\times$ has exact multiplicative order $M_{N,k} := \operatorname{ord}_{C_{N,k}^\times}(\beta) \mid 6N$);
2. **Value-infinity projective wheel:** $\mathbb{P}^1(C_{N,k}) := \{(x, y) \in C_{N,k}^2 : x C_{N,k} + y C_{N,k} = C_{N,k}\} / C_{N,k}^\times$ equipped with Möbius inversion $J([x:y]) := [-y:x]$ (affine $x \mapsto -1/x$, swapping $0 \leftrightarrow \infty$) and curved $s = -2$ / Artin–Schreier addition
   $$[x_1 : y_1] \oplus_{\mu,\lambda} [x_2 : y_2] \;:=\; [x_1 y_2 + y_1 x_2 + \mu x_1 x_2 \;:\; y_1 y_2 - \lambda x_1 x_2]. \tag{4.1}$$

### 4.1 Theorem 4.1: Exact Dihedral Time-Reversal Law & Scaling Covariance

**Theorem 4.1 (Solenoid–Projective-Wheel Dihedral Time-Reversal & Scaling Covariance; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `4`).**
*For EVERY $N \ge 1$ and EVERY $k \in \{0, 1, 2, 3, 4, 5\}$, define $T([x:y]) := [\beta x : y]$ and $J([x:y]) := [-y : x]$ on $\mathbb{P}^1(C_{N,k})$. Then:*

1. *(Exact Dihedral Time-Reversal Law):* *Value-infinity inversion $J$ is an exact involution that **literally reverses the solenoid scale shift $T \leftrightarrow T^{-1}$**:*
   $$\boxed{\;J \circ T \circ J^{-1} \;=\; T^{-1}, \qquad J^2 \;=\; \mathrm{id}, \qquad T^{M_{N,k}} \;=\; \mathrm{id}, \qquad \langle T, J \rangle \;\cong\; D_{M_{N,k}} \;\;(\text{exact order } 2 M_{N,k})!\;} \tag{4.2}$$
2. *(Exact $\beta$-Scaling Covariance of Curved Projective Addition):* *For any $(\mu, \lambda) \in C_{N,k} \times C_{N,k}^\times$,*
   $$\boxed{\;T\bigl(p \oplus_{\mu,\lambda} q\bigr) \;=\; T(p) \oplus_{\beta^{-1}\mu,\; \beta^{-2}\lambda} T(q), \qquad\text{in particular}\qquad \beta(x \oplus_\lambda y) \;=\; (\beta x) \oplus_{\beta^{-2}\lambda} (\beta y).\;} \tag{4.3}$$
   *Because $\beta^{-2} \in (C_{N,k}^\times)^2$ is a **square** in $C_{N,k}^\times$, $T$ preserves the quadratic residue class of $\lambda$ and induces an **exact group isomorphism** $(\mathbb{P}^1(C_{N,k}), \oplus_{\mu,\lambda}) \xrightarrow{\sim} (\mathbb{P}^1(C_{N,k}), \oplus_{\beta^{-1}\mu, \beta^{-2}\lambda})$ (preserving global pole-freeness!). Moreover, for bare $\lambda = 1$, $J(x) = x \oplus_1 \infty$ satisfies $J(x) \oplus_1 J(y) = x \oplus_1 y$.*

*Proof.*
(1) Since $\beta \in C_{N,k}^\times$, $T$ preserves primitivity and is well-defined on projective equivalence classes with $T^{-1}([x:y]) = [\beta^{-1}x : y] = [x : \beta y]$. Direct evaluation gives $J^2([x:y]) = [-x:-y] = [x:y]$ and
$$(J \circ T \circ J^{-1})([x:y]) \;=\; J\bigl(T([-y:x])\bigr) \;=\; J([-\beta y : x]) \;=\; [-x : -\beta y] \;=\; [x : \beta y] \;=\; T^{-1}([x:y]).$$
Since $P_{N,k} = |\beta^N - \rho^k|^2 \ge (\sqrt{7}-1)^2 > 2$, $C_{N,k}$ is nontrivial, so $0 = [0:1] \neq [1:0] = \infty$. Every power $T^r$ fixes $[0:1]$, whereas $J([0:1]) = [1:0]$, proving $J \notin \langle T \rangle$. Since $T$ acts faithfully on $\{[u:1] : u \in C_{N,k}^\times\}$ with exact order $M_{N,k}$, $\langle T, J \rangle \cong D_{M_{N,k}}$ of exact order $2 M_{N,k}$ (with $D_1 = C_2$ when $M_{N,k} = 1$).
(2) Scaling the first projective coordinate of (4.1) by $\beta$ gives
$$[\beta(x_1 y_2 + y_1 x_2 + \mu x_1 x_2) : y_1 y_2 - \lambda x_1 x_2] \;=\; [(\beta x_1) y_2 + y_1 (\beta x_2) + (\beta^{-1}\mu)(\beta x_1)(\beta x_2) : y_1 y_2 - (\beta^{-2}\lambda)(\beta x_1)(\beta x_2)],$$
proving (4.3) unconditionally! $\blacksquare$

*(Unifying Parallel between Part I and Part IV: On the two-prime additive solenoid $X$, Eisenstein conjugation $J_{\mathrm{conj}}$ reverses the pure-rotation transfer engine $M_q$ via $J_{\mathrm{conj}} M_q J_{\mathrm{conj}}^{-1} = M_q^{-1}$; on every finite projective loop wheel $\mathbb{P}^1(C_{N,k})$, value-infinity inversion $J$ reverses the scale shift $T = M_\beta$ via $J T J^{-1} = T^{-1}$!)*

---

### 4.2 Theorem 4.2: Complete Row-1 & Row-2 Atlas of $\mathbb{P}^1(C_{N,k})$ — Automatic Emergence of ALL 4 Quadruple-Fusion Archetypes

Computing the six Row-1 generators $\alpha_k := \beta - \rho^k$ for ONE SINGLE Eisenstein base $\beta = 3 + \omega$ reveals an extraordinary structural unification with [`quadruple_fusion_fractal_tile_wheel_5d.md`](file:///D:/Math/operator_theory/theorems/quadruple_fusion_fractal_tile_wheel_5d.md):

**Theorem 4.2 (Complete Row-1 & Row-2 Atlas of $\mathbb{P}^1(C_{N,k})$ & Equivariant Divisibility Projections; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `4`).**

1. *(Row $N = 1$ — Automatic Realization of ALL Quadruple-Fusion Archetypes):* *The six Row-1 twisted loop rings $C_{1,k} = E/(\beta - \rho^k)E$ ($k = 0 \dots 5$) satisfy the exact ring isomorphisms, projective wheel group structures, and dihedral $\langle T, J \rangle$ decompositions in Table 4.1. In particular:*
   - **$k = 0$ ($\alpha_0 = 2+\omega$):** Ramified residue field $\mathbb{F}_3$;
   - **$k = 1$ ($\alpha_1 = 2$):** Inert Sierpiński field $\mathbb{F}_4$ (bare $\oplus_1$ `[NULL]` wild-ramification pole, Artin–Schreier $\oplus_{1,\omega} \implies C_5$);
   - **$k = 2$ ($\alpha_2 = 3$):** Level-$2$ Ramified Dragon local ring $\mathbb{F}_3[\varepsilon]/(\varepsilon^2)$ (bare $\oplus_1 \implies C_{12}$);
   - **$k = 3$ ($\alpha_3 = 4+\omega$):** Split $1 \bmod 4$ prime field $\mathbb{F}_{13}$ (bare $\oplus_1$ `[NULL]` pole $[5:1]\oplus_1[8:1]$, non-square $\lambda = 2 \implies C_{14}$);
   - **$k = 4$ ($\alpha_4 = 2(2+\omega)$):** CRT hybrid $\mathbb{F}_4 \times \mathbb{F}_3$ ($|\mathbb{P}^1| = 5 \times 4 = 20$; the single global Artin–Schreier parameter $(\mu, \lambda) = (3, \omega)$ reduces simultaneously to $(1, \omega) \bmod 2$ and $(0, 1) \bmod (2+\omega)$, yielding exact cyclic group $C_5 \times C_4 \cong C_{20}$!);
   - **$k = 5$ ($\alpha_5 = \bar\beta\rho$):** Split Gosper field $\mathbb{F}_7$ (bare $\oplus_1 \implies C_8$, maximal dihedral $\langle T, J \rangle = D_6$ of order `12`, and adjoining wheel shift $S_1(x) = x \oplus_1 1$ generates the **entire group $\operatorname{PGL}_2(\mathbb{F}_7)$ of exact order `336`**!).

#### Table 4.1 — Complete Row-1 Atlas of $\mathbb{P}^1(C_{1,k})$ for $\beta = 3 + \omega$ (Check `4`)

| $k$ | $\alpha_k = \beta - \rho^k$ | Exact Ring Isomorphism $C_{1,k}$ | $\|C_{1,k}\|$ | $\|\mathbb{P}^1(C_{1,k})\|$ | Bare $\oplus_1$ Pole-Free? | Pole-Free Wheel Law & Group | $\beta \bmod \alpha_k$ & $\langle T, J \rangle$ | $\langle T, J \rangle$-Orbit Sizes |
|:---:|---|---|:---:|:---:|:---:|---|---|---|
| **0** | $2 + \omega$ | $\mathbb{F}_3$ *(Ramified $k=1$)* | $3$ | $4$ | **YES** | $\oplus_1 \implies C_4$ | $\beta \equiv 1$; $D_1 = C_2$ (ord `2`) | `[2, 2]` |
| **1** | $2$ | $\mathbb{F}_4$ *(Inert Sierpiński $k=1$)* | $4$ | $5$ | **`[NULL]`** | $\oplus_{1,\omega} \implies C_5$ | $\beta \equiv \omega^2$; $D_3 \cong S_3$ (ord `6`) | `[2, 3]` |
| **2** | $3$ | $\mathbb{F}_3[\varepsilon]/(\varepsilon^2)$ *(Ram. Dragon $k=2$)* | $9$ | $12$ | **YES** | $\oplus_1 \implies C_{12}$ | $\beta \equiv \omega$; $D_3$ (ord `6`) | `[2, 2, 2, 6]` |
| **3** | $4 + \omega$ | $\mathbb{F}_{13}$ *(Split $1 \bmod 4$)* | $13$ | $14$ | **`[NULL]`** | $\oplus_2 \implies C_{14}$ | $\beta \equiv -1$; $D_2 \cong C_2^2$ (ord `4`) | `[2, 2, 2, 4, 4]` |
| **4** | $2(2 + \omega)$ | $\mathbb{F}_4 \times \mathbb{F}_3$ *(CRT Inert $\times$ Ram.)* | $12$ | $20$ | **`[NULL]`** | $\oplus_{3,\omega} \implies C_{20}$ | $\beta \equiv \omega^2$; $D_3$ (ord `6`) | `[2, 2, 2, 2, 6, 6]` |
| **5** | $\bar\beta\rho = 3 + 2\omega$ | $\mathbb{F}_7$ *(Split Gosper $k=1$)* | $7$ | $8$ | **YES** | $\oplus_1 \implies C_8$ | $\beta \equiv 5$; $D_6$ (ord `12`) | `[2, 6]` |

2. *(Row $N = 2$ Atlas & Canonical $\langle T, J \rangle$-Equivariant Divisibility Projections):* *Whenever $d \ge 1$ and $k' \equiv d k \pmod 6$, $(\beta^N - \rho^k) \mid (\beta^{dN} - \rho^{k'})$ induces a surjective ring homomorphism $C_{dN, k'} \twoheadrightarrow C_{N,k}$ and hence a surjective, **$\langle T, J \rangle$-equivariant** projective wheel projection $\mathbb{P}^1(C_{dN, k'}) \twoheadrightarrow \mathbb{P}^1(C_{N,k})$ (exhaustively verified across all six Row-2 $\to$ Row-1 pairs $(k_2, k_1) \in \{(0,0), (0,3), (2,1), (2,4), (4,2), (4,5)\}$ in Check `4`):*

#### Table 4.2 — Complete Row-2 Atlas of $\mathbb{P}^1(C_{2,k})$ for $\beta = 3 + \omega$ (Check `4`)

| $k$ | $\|C_{2,k}\|$ | Exact Ring Structure $C_{2,k}$ | $\|\mathbb{P}^1(C_{2,k})\|$ | Bare $\oplus_1$ OK? | $\langle T, J \rangle$ (Order) | Projects Equivariantly Onto |
|:---:|:---:|---|:---:|:---:|---|---|
| **0** | $39$ | $C_{1,0} \times C_{1,3} \cong \mathbb{F}_3 \times \mathbb{F}_{13}$ | $56 = 4 \cdot 14$ | `[NULL]` ($\mathbb{F}_{13}$) | $D_2$ (`4`) | $\mathbb{P}^1(C_{1,0}),\; \mathbb{P}^1(C_{1,3})$ |
| **1** | $37$ | $\mathbb{F}_{37}$ *(prime $1 \bmod 4$)* | $38$ | `[NULL]` | **$D_{12}$ (`24`, max!)** | — |
| **2** | $48$ | $E/(4) \times \mathbb{F}_3$ *(Inert $k=2 \times$ Ram. $k=1$)* | $80 = 20 \cdot 4$ | `[NULL]` ($E/(4)$) | $D_6$ (`12`) | $\mathbb{P}^1(C_{1,1}),\; \mathbb{P}^1(C_{1,4})$ |
| **3** | $61$ | $\mathbb{F}_{61}$ *(prime $1 \bmod 4$)* | $62$ | `[NULL]` | $D_4$ (`8`) | — |
| **4** | $63$ | $C_{1,2} \times C_{1,5} \cong \mathbb{F}_3[\varepsilon]/(\varepsilon^2) \times \mathbb{F}_7$ | $96 = 12 \cdot 8$ | **YES ($C_{12} \times C_8$!)** | $D_6$ (`12`) | $\mathbb{P}^1(C_{1,2}),\; \mathbb{P}^1(C_{1,5})$ |
| **5** | $52$ | $\mathbb{F}_4 \times \mathbb{F}_{13}$ | $70 = 5 \cdot 14$ | `[NULL]` | **$D_{12}$ (`24`, max!)** | — |

---

### 4.3 Theorem 4.3: The Profinite Projective Solenoid $\widehat{\mathbb{P}^1_\beta}$ vs. the Sharp `[NULL]` Additive Solenoid Lift Wall

Why does value-infinity time-reversal $J(x) = -1/x$ work cleanly on **every** finite loop $\mathbb{P}^1(C_{N,k})$ AND on the local fields $\mathbb{P}^1(\mathbb{C}), \mathbb{P}^1(K_\beta)$, yet **FAIL** to lift to the infinite additive solenoid $\Sigma_\beta = (\mathbb{C} \times K_\beta) / \Delta_- E[1/\beta]$? The answer isolates a sharp functorial boundary between **rings** and **additive groups**.

**Theorem 4.3 (Profinite Projective Solenoid vs. `[NULL]` Additive Solenoid Lift Wall; `[PROVED (unconditional)]` + `[NULL]`, Check `4`).**

1. *(Global Continuous Lift to the Profinite Projective Solenoid $\widehat{\mathbb{P}^1_\beta}$):* *Ordering $\mathbb{N}$ by divisibility ($N \mid M \implies C_{M,0} \twoheadrightarrow C_{N,0}$), the inverse limit of the $\langle T, J \rangle$-equivariant finite projective wheels*
   $$\widehat{\mathbb{P}^1_\beta} \;:=\; \varprojlim_{(N,\, \mid)} \mathbb{P}^1\bigl(E/(\beta^N - 1)E\bigr) \tag{4.4}$$
   *is a compact totally disconnected topological space carrying a **well-defined, continuous, faithful dihedral action** $\langle T, J \rangle \cong \widehat{\mathbb{Z}} \rtimes C_2$ (with $J \circ T \circ J^{-1} = T^{-1}$ and $J^2 = \mathrm{id}$ globally!).*

2. *(`[NULL]` Obstruction on the Infinite Additive Solenoid $\Sigma_\beta$ and Full Adelic Solenoid $\mathbb{A}_{\mathbb{Q}(\omega)}/\mathbb{Q}(\omega)$):* *The componentwise Möbius inversion $\widetilde{J}(x, z) := (-1/x, -1/z)$ on $(\mathbb{C} \setminus \{0\}) \times (K_\beta \setminus \{0\})$ **CANNOT descend** to a well-defined map on $\Sigma_\beta = (\mathbb{C} \times K_\beta)/\Delta_- E[1/\beta]$ (even on a dense open subset, and even if $E[1/\beta]$ is enlarged to $\mathbb{Q}(\omega)$!).*
   - *Explicit Witness (Check `4`):* *Take $(x, z) = (1, 3) \in \mathbb{C} \times K_\beta$ and shift by $\Delta_-(1) = (1, -1) \in \Delta_- E[1/\beta]$ to the equivalent representative $(x + 1, z - 1) = (2, 2)$. For $\widetilde{J}(2, 2) = (-1/2, -1/2)$ and $\widetilde{J}(1, 3) = (-1, -1/3)$ to be equivalent modulo $\Delta_- E[1/\beta]$, there must exist $w \in E[1/\beta]$ satisfying BOTH*
     $$w \;=\; -\frac{1}{2} - (-1) \;=\; +\frac{1}{2} \qquad\text{AND}\qquad -w \;=\; -\frac{1}{2} - \left(-\frac{1}{3}\right) \;=\; -\frac{1}{6} \iff w \;=\; +\frac{1}{6}. \tag{4.5}$$
     *This fails at **TWO** independent algebraic walls simultaneously:*
     1. *$\frac{1}{2} \notin E[1/\beta]$ (since $2 \nmid 7$, $E[1/\beta]$ is not a field and fails to close under $x \mapsto -1/x$);*
     2. *$w_{\mathbb{C}} = \frac{1}{2} \neq \frac{1}{6} = w_\beta$ (nonlinear dependence of $(-1/(x+v)) + 1/x = \frac{v}{x(x+v)}$ on $x$ vs. $z$ breaks anti-diagonal matching even in $\mathbb{Q}(\omega)$!).*

*Proof.*
(1) Every divisibility transition map $\pi_{M,N} : \mathbb{P}^1(C_{M,0}) \twoheadrightarrow \mathbb{P}^1(C_{N,0})$ is continuous (finite discrete spaces) and commutes with both $T$ and $J$ by Theorem 4.2, so $(T, J)$ passes continuously to the compact inverse limit $\widehat{\mathbb{P}^1_\beta}$ with $J T J^{-1} = T^{-1}$ coordinatewise.
(2) Verified identically by (4.5): $(1, 3) \equiv (2, 2) \pmod{\Delta_- E[1/\beta]}$, yet $\widetilde{J}(2, 2) - \widetilde{J}(1, 3) = (1/2, -1/6) \notin \Delta_- \mathbb{Q}(\omega) \supset \Delta_- E[1/\beta]$. Conceptually, $\mathbb{P}^1(R)$ is a functor of commutative rings $R$ (every $C_{N,k}$ is a ring), whereas $\Sigma_\beta$ is strictly an additive topological group quotient whose subgroup $\Delta_- E[1/\beta]$ is NOT an ideal of $\mathbb{C} \times K_\beta$. $\blacksquare$

---

## Part V — Honest `[NULL]` Wall Ledger & `[OPEN]` Mathematical Frontiers

### 5.1 Summary of Proved `[NULL]` Walls
1. **Homoclinic Collapse on $X$ (Thm. 1.2):** $\Delta(X, M_\beta) = \Delta(X, M_{\bar\beta}) = \Delta(X, M_q) = \{0\}$ despite positive entropy $\ln 7$ — any single neutral place annihilates all global homoclinic orbits.
2. **Non-Invariance of Rank-1 Matrix-Adic Lattice $L_{B_1}$ (Thm. 3.2):** Non-central $U_{\mathrm{swap}} \in \operatorname{GL}_2(\mathbb{Z}[\omega])$ does not preserve $L_{B_1} = \bigcup_{j \ge 0} B_1^{-j} L$ (acts on $\mathbb{T}^4$ and on $L[1/\beta]$, NOT on $\Sigma_{B_1}$).
3. **Row-1 Bare-$\lambda=1$ Poles (Thm. 4.2):** On $C_{1,1} \cong \mathbb{F}_4$, $C_{1,3} \cong \mathbb{F}_{13}$, and $C_{1,4} \cong \mathbb{F}_4 \times \mathbb{F}_3$, bare $\oplus_1$ hits exact singular poles (repaired unconditionally by Artin–Schreier $\oplus_{1,\omega}$, non-square $\oplus_2$, and CRT-coupled $\oplus_{3,\omega}$).
4. **Additive Solenoid Lift Wall for $J$ (Thm. 4.3):** Componentwise $x \mapsto -1/x$ cannot descend to $\Sigma_\beta$ or $\mathbb{A}_{\mathbb{Q}(\omega)}/\mathbb{Q}(\omega)$ (explicit witness $(1,3), v=1 \implies w_{\mathbb{C}} = \frac{1}{2} \neq \frac{1}{6} = w_\beta$).

### 5.2 Genuine `[OPEN]` Frontiers
1. **4D Fractal Digit Tiles for Class IV $B_1, B_2 \in M_2(\mathbb{Z}[\omega])$ (`[OPEN]`):** Does the 7-digit attractor $\mathcal{T}_{B_1} = \{\sum_{j \ge 1} B_1^{-j} d_j\} \subset \mathbb{C}^2 \cong \mathbb{R}^4$ tile $\mathbb{R}^4$ by $\mathbb{Z}[\omega]^2$ with multiplicity $1$, and what is its exact 4D Bandt–Wang neighbor automaton and boundary Hausdorff dimension?
2. **Non-Commutative Observation-Evolution Operator Algebras (`[OPEN]`):** On $L^2(\Sigma_{B_1, \mathrm{full}})$ (where BOTH $B_1$ and $B_2$ act as unitary Koopman operators $U_1, U_2$ with $[U_1, U_2] \neq 0$), characterize the C*-algebra generated by $\{U_1, U_2\}$ together with the non-commuting resolution-band projections $\{E_j^{(1)}, E_j^{(2)}\}$ along the two distinct Bruhat–Tits geodesic axes of $\mathcal{B}_7$.
3. **Dihedral Harmonic Analysis on $\widehat{\mathbb{P}^1_\beta}$ (`[OPEN]`):** Lift the Projective-Wheel Gosper DFT and exact $J$-parity splitting of [`quadruple_fusion_fractal_tile_wheel_5d.md`](file:///D:/Math/operator_theory/theorems/quadruple_fusion_fractal_tile_wheel_5d.md) Part III to the profinite projective solenoid $\widehat{\mathbb{P}^1_\beta} = \varprojlim_N \mathbb{P}^1(C_{N,0})$ and analyze the spectral decomposition of the non-abelian dihedral crossed product $C(\widehat{\mathbb{P}^1_\beta}) \rtimes (\langle T, J \rangle)$!
