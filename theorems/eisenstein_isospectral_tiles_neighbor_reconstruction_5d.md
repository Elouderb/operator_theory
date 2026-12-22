# Eisenstein Twisted Loops, Isospectral Digit Perturbations, Observation–Evolution Commutators, and Inverse Tile-Geometry Reconstruction

> *Direct foundations:* [`eisenstein_matrix_adic_handoff.md`](file:///D:/Math/operator_theory/eisenstein_matrix_adic_handoff.md) (Eisenstein base $\beta = 3 + \omega$, 6-twist periodic loops $C_{N,k}$, minimal count reconstruction, and observation-operator bridge), [`cyclic_adelic_operator_algebra_handoff.md`](file:///D:/Math/operator_theory/cyclic_adelic_operator_algebra_handoff.md) (CAOA real–$p$-adic solenoid $\Sigma_p$, homoclinic pulse coding, and observation–evolution commutator $[E_n, U]U^{-1} = E_n - E_{n-1}$), and [`radix_tiling_solenoid_gosper_e8_cuntz_weyl_5d.md`](file:///D:/Math/operator_theory/theorems/radix_tiling_solenoid_gosper_e8_cuntz_weyl_5d.md) (`Paper35`: Gosper adelic Baker shift, Bandt–Wang neighbor automaton, Fuglede spectral orthogonality, and 7-way Cuntz $\mathcal{O}_7$–Weyl FFT).  
> *Verification script:* [`verify_eisenstein_isospectral_tiles_neighbor_reconstruction_5d.py`](file:///D:/Math/operator_theory/scratch/verify_eisenstein_isospectral_tiles_neighbor_reconstruction_5d.py) (**9 / 9 checks PASSED, 0 FAILED in $11.65\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: Handoff Section 9 baseline `6,561` inputs & `N = 1..64` loops; general $C_6$-DFT & all `12` non-antipodal twist-pair reconstructions across `10` Eisenstein bases $\times$ `12` lengths; Gaussian $C_4$-DFT across `6` bases $\times$ `12` lengths; exact Möbius & $\gcd$-Möbius $T$-orbit decompositions on $C_{N,0}$ and twisted $C_{N,k}$ vs brute-force ring enumeration; 20-entry systematic atlas of norm-7 digit perturbations with exact Markov $0$-reachability tiling test, exact termination/cycle certification, exact Faddeev–LeVerrier characteristic polynomials & irreducible Perron minimal polynomials; exact CAOA operator identities on `31` multi-band characters, `30`-vector orthonormal basis across all `6` angular sectors $\Pi_m D_j$ & exact $\ell^2(C_{N,0})$ sector dimensions; level-1 mask blindness `5.08e-17`, verbatim $R_3$ Fourier recovery `1.11e-15`, Cuntz–Weyl/tile-FT ratio `3.49e-13`, modulus-only Bandt–Wang recovery `1.78e-15`, and non-congruent Patterson homometric tiling twins $D_A, D_B$).

**Date:** 2026-12-22  
**Core Structural Thesis:** On the compact Eisenstein solenoid $\Sigma_\beta = (\mathbb{C} \times K_\beta)/\Delta_-(E[1/\beta])$, six labeled twisted loop counts $P_{N,k} = |E/(\beta^N - \rho^k)E|$ uniquely determine the oriented linear inflation matrix $B$ (equivalently $\beta \in \mathbb{Z}[\omega]$) — yet they sit behind a **two-walled inverse-geometry obstruction**:
1. **Wall 1 (The Isospectral Wall — Loop Counts & Koopman/Resolution Algebra Are Digit-Blind):** All twisted loop counts $P_{N,k}$, all exact-period orbit decompositions, and the *entire* Koopman–rotation–resolution operator algebra $\{U, S, E_j, \Pi_m\}$ on $L^2(\Sigma_\beta)$ are **strictly independent of the digit set $D'$** (`[NULL]`). Across a 20-entry atlas of norm-7 coset-preserving digit perturbations of the Gosper base $\beta = 3 + \omega$, identical loop counts hide an **exact integer Perron boundary ladder** ($\rho \in \{3, 4, 5\}$), a **golden-ratio fractal boundary** ($\rho = \frac{5+\sqrt{5}}{2}$), a **6-neighbor non-Gosper twin** with identical hexagonal contact graph yet strictly larger $\dim_H(\partial F')$ and broken termination, explicit period-$1, 2, 3$ non-terminating arithmetic cycles, and **coset-preserving non-tilers** ($m \in \{3, 4, 12\}$).
2. **Wall 2 (The Patterson Homometric Wall — Power Spectrum Recovers $\dim_H(\partial F')$ Yet Misses Tile Congruence):** Adding modulus-only diffraction $|m_{D'}(\xi)|^2$ breaks Wall 1 completely and **constructively determines** the exact Bandt–Wang transition matrix $M_{\mathcal{N}}$, tiling multiplicity $m(F')$, and exact boundary Hausdorff dimension $\dim_H(\partial F')$ — **yet STILL fails** to determine $D'$ or the tile $F'$ up to Euclidean congruence! We exhibit an explicit **non-congruent Patterson homometric tiling twin** $D_A = \{0, 1, 3, 6, 11, 12, 16\}$ vs. $D_B = \{0, 1, 5, 10, 11, 13, 16\}$ sharing all $P_{N,k}$, identical $|m_{D}|^2 \equiv |\widehat{\mathbf{1}_F}|^2$, and identical 56-neighbor $\dim_H = 1.954984\dots$, proved non-congruent via Euclidean-isometry-invariant third central moments $|\kappa_3(D_A)| = 42 \neq 30 = |\kappa_3(D_B)|$. Only **complex Fourier phase** $m_{D'}(\xi)$ on $(B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2$ for $k \ge 2$ past the digit radius (note level $k = 1$ is identically blind!) — equivalently **Cuntz–Weyl digit-branch correlations** $\langle \mathbf{1}_{F'}, W_\xi V_d^{(D')} \mathbf{1}_{F'}\rangle$ — pierces both walls and recovers $(B, E, D', m(F'), \mathcal{N}(F'), \dim_H(\partial F'))$ verbatim.

---

## 0. Epistemic Provenance Legend & Master Theorem Index

### 0.1 Strict Epistemic Provenance Legend

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained algebraic, Fourier-analytic, Markov-chain, or operator-theoretic proof relying on zero unproven hypotheses. |
| **`[PROVED (computer-assisted)]`** | Proof backed by exact integer / `Fraction` / Faddeev–LeVerrier / `SymPy` factorization / exhaustive finite-ball or finite-ring verification in [`verify_eisenstein_isospectral_tiles_neighbor_reconstruction_5d.py`](file:///D:/Math/operator_theory/scratch/verify_eisenstein_isospectral_tiles_neighbor_reconstruction_5d.py) (`9 / 9` PASS, `0` failures). |
| **`[CITED]`** | Published standard theorem (Kenyon 1992; Lagarias–Wang 1996/1997; Vince 2000; Bandt–Wang 2001; Rosenblatt–Seymour 1982) or verified prior repository monograph (`Paper29`, `Paper32`, `Paper35`). |
| **`[NUMERICAL]`** | IEEE-754 double-precision Fourier inversion / unitary projection identity (`< 1e-12`) cross-checking exact algebraic theorems (never substitutes for a proof). |
| **`[NULL]`** | Proved impossibility, observational blindness theorem, non-tiling certificate, or non-congruent homometric obstruction with explicit witness. |
| **`[OPEN]`** | Genuine open mathematical problem or future Lean formalization target (`Paper38`). |

### 0.2 Master Theorem Index

| Section & Theorem | Headline Result | Check (`9/9 PASS`) | Provenance |
|---|---|---|---|
| **§1 · Thm. 1.1** | **General Eisenstein $C_6$-DFT & Minimal Non-Antipodal Reconstruction (vs. Gaussian $C_4$-DFT):** Exact recovery of arbitrary expanding $\beta \in E$ from 3 counts $(P_{N,k_1}, P_{N,k_2}, P_{N,k_1+3})$ ($\det = \pm 3$) or 2 counts given $N(\beta)$; 3 vanishing consistency modes vs. 1 for $\mathbb{Z}[i]$; Paper35 equivalence $(1+\omega)(3+\omega) = 2+3\omega$ | Checks `1.1–1.3` (`6,561` inputs; `10` Eis. + `6` Gauss. bases) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **§1 · Thm. 1.2** | **Exact Möbius & $\gcd$-Möbius $T$-Orbit Decomposition on Twisted Loops $C_{N,k}$:** Exact $T$-period orbit counts on $C_{N,0}$ and twisted $C_{N,k}$ via $E^{(T)}_{N,k}(d) = \sum_{c\mid d}\mu(d/c) N(\gcd(\beta^N - \rho^k, \beta^c - 1))$ | Check `1.4` (brute-force `N=1..4, k=0..5`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **§1 · Thm. 1.3** | **Sharp `[NULL]` Isospectral Ambiguity Theorem:** All $P_{N,k}$, orbit counts, and dynamical zeta functions are strictly invariant under arbitrary digit-set changes $D \mapsto D'$, even when tiling, symmetry, termination, and $\dim_H(\partial F')$ change | Checks `1.1, 2.1` | `[PROVED (unconditional)]` + `[NULL]` |
| **§2 · Thm. 2.1** | **Exact Markov $0$-Reachability Tiling Criterion & Prime-Norm Dichotomy:** Equivalence of $m(F') = 1 \iff \rho(M_{\mathcal{N}}) < N(\beta) \iff 0$ reachable from all $V_0$ in $G_{\mathrm{inv}}$; at prime $N(\beta)=7$, $m(F') = [E : \mathbb{Z}[B, D']] = N(\gcd_{d\in D'}(d-d_0))$ | Check `2.1` (`20` perturbations) | `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]` |
| **§2 · Thm. 2.2** | **Systematic Norm-7 Isospectral Perturbation Atlas ($\beta = 3+\omega$):** Exact integer Perron ladder $\rho \in \{3, 4, 5\}$, golden-ratio twin $\rho = \frac{5+\sqrt{5}}{2}$, 6-neighbor non-Gosper twin `S1_u3` ($\rho = 3.205569$, $z=1$ fixed point), period-$2,3$ non-terminating cycles, & coset-preserving non-tilers ($m \in \{3, 4, 12\}$) | Check `2.1` (exact Faddeev–LeVerrier + `SymPy`) | `[PROVED (computer-assisted)]` + `[NULL]` |
| **§3 · Thm. 3.1** | **Eisenstein CAOA Observation–Evolution Algebra & Resolution of Handoff §8:** Exact $[E_j, U]U^{-1} = D_j$, $[\Pi_m, D_j] = 0$; ALL SIX angular sectors $\Pi_m D_j$ ($m = 0..5$) are equally infinite-dimensional (explicit orthonormal basis) & asymptotically equipartitioned in $\ell^2(C_{N,0})$; `[NULL]` digit-blindness of $\{U, S, E_j, \Pi_m\}$ | Checks `3.1–3.2` (`31` chars; `30` unit vecs; `N=1..6`) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **§4 · Thm. 4.1** | **Homometric Rigidity of $\dim_H(\partial F')$ & Non-Congruent Patterson Tiling Twins:** Modulus-only $|m_{D'}(\xi)|^2$ constructively recovers $M_{\mathcal{N}}, m(F'), \dim_H(\partial F')$, YET fails to determine $F'$ up to Euclidean congruence: $D_A=\{0,1,3,6,11,12,16\}$ vs. $D_B=\{0,1,5,10,11,13,16\}$ ($|\kappa_3| = 42 \neq 30$) | Check `4.2` (`diff=2.22e-16`; exact cyclotomics) | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **§4 · Thm. 4.2** | **Exact 5-Tier Inverse-Geometry Reconstruction Hierarchy & Level-1 Blindness:** Level-1 mask $m_{D'}|_{(B^\top)^{-1}\mathbb{Z}^2/\mathbb{Z}^2} \equiv \delta_{\xi,0}$ is 100% blind (`[NULL]`); complex phase $m_{D'}$ on $(B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2$ ($k \ge 2$ past digit radius) or Cuntz–Weyl branch correlations recover $D'$ verbatim and deterministically reconstruct $(B, E, D', m, \mathcal{N}, \dim_H)$ | Check `4.1` (`err <= 1.11e-15`, `9` sets) | `[PROVED (unconditional)]` + `[NUMERICAL]` + `[NULL]` |

---

## 1. Six-Twist Periodic Loop Reconstruction, General $C_6$/$C_4$ DFT, & Isospectral Ambiguity

### 1.1 Setup & Exact Equivalence to `Paper35`

Let $E := \mathbb{Z}[\omega]$ ($\omega = e^{2\pi i/3}$, $\omega^2 = -1 - \omega$) with ordered basis $(1, \omega)$, multiplication matrix $M(a,b) = \begin{pmatrix} a & -b \\ b & a-b \end{pmatrix}$, quadratic metric $G = \begin{pmatrix} 1 & -1/2 \\ -1/2 & 1 \end{pmatrix}$, norm $N(a+b\omega) = a^2 - ab + b^2 = \det M(a,b)$, and cyclic unit generator $\rho := 1 + \omega = e^{i\pi/3}$ ($R := M(1,1) = \begin{pmatrix} 1 & -1 \\ 1 & 0 \end{pmatrix}$, $R^6 = I$, $R^3 = -I$).

For the Handoff base $\beta := 3 + \omega$ ($B = M(3,1) = \begin{pmatrix} 3 & -1 \\ 1 & 2 \end{pmatrix}$, $\chi_B(t) = t^2 - 5t + 7$, $N(\beta) = 7$), multiplying by the unit $\rho = 1 + \omega$ yields the exact `Paper35` Gosper base:
$$\rho \cdot (3 + \omega) \;=\; (1 + \omega)(3 + \omega) \;=\; 3 + 4\omega + (-1 - \omega) \;=\; 2 + 3\omega \;=\; \beta_{\mathrm{P35}}. \tag{1.1}$$
Both $\beta$ and $\beta_{\mathrm{P35}}$ generate the **exact same prime ideal** $(\beta) = (\beta_{\mathrm{P35}}) \subset E$ above $7$, with identical residue homomorphism $E/(\beta) \xrightarrow{\;\sim\;} \mathbb{F}_7$ sending $\omega \mapsto 4 \equiv -3 \pmod 7$ (Check `1.1`, which also re-verifies all `6,561` norm-descending digit inputs in $[-40, 40]^2$ and all `N = 1..64` loop identities from Section 9 of [`eisenstein_matrix_adic_handoff.md`](file:///D:/Math/operator_theory/eisenstein_matrix_adic_handoff.md)).

### 1.2 Theorem 1.1: General $C_6$-DFT & Minimal Twist-Pair Reconstruction (vs. Gaussian $C_4$-DFT)

**Theorem 1.1 (General Expanding Eisenstein $C_6$-DFT & Minimal Measurement Theorem; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1–1.3`).**
*Let $\beta \in E$ be **ANY** expanding Eisenstein integer ($N(\beta) > 1$), with matrix $B = M(\beta)$, solenoid $\Sigma_\beta = (\mathbb{C} \times K_\beta)/\Delta_-(E[1/\beta])$, shift $T[x,z] = [\beta x, \beta z]$, and rotation $R[x,z] = [\rho x, \rho z]$. For every $N \ge 1$ and $k \in \{0, \dots, 5\}$, write $\beta^N = a_N + b_N\omega$ and $s_N := N(\beta)^N + 1$. Then:*

1. *(Exact Twisted Fixed-Point Count):* *Because $\beta^N - \rho^k \equiv -\rho^k \pmod\beta$ is a unit modulo $\beta$, localization at $\beta$ leaves $E/(\beta^N - \rho^k)E$ unchanged, so*
   $$\operatorname{Fix}(T^N R^{-k}) \;\cong\; C_{N,k} := E/(\beta^N - \rho^k)E, \qquad P_{N,k} := |C_{N,k}| = |\det(B^N - R^k)| = s_N - \beta^N \rho^{-k} - \bar\beta^N \rho^k. \tag{1.2}$$
2. *(Exact $C_6$-DFT & Three Vanishing Consistency Modes):*
   $$\widehat{P}_{N,m} \;:=\; \frac{1}{6}\sum_{k=0}^5 P_{N,k}\,\rho^{mk} \;=\; \begin{cases} s_N, & m = 0, \\ -\beta^N, & m = 1, \\ -\bar\beta^N, & m = 5, \\ 0, & m \in \{2, 3, 4\}, \end{cases} \qquad \sum_{k=0}^5 P_{N,k} = 6 s_N, \qquad \prod_{k=0}^5 P_{N,k} = N(\beta^{6N} - 1). \tag{1.3}$$
3. *(Complete Characterization of Minimal Measurement Schemes):* *For any pair of twists $(k_1, k_2) \in \{0, \dots, 5\}^2$, let $t_k := s_N - P_{N,k} = \operatorname{Tr}_{K/\mathbb{Q}}(\beta^N \rho^{-k}) = c_k a_N + d_k b_N$, where $c_k = \operatorname{Tr}(\rho^{-k})$ and $d_k = \operatorname{Tr}(\omega\rho^{-k})$. The $2 \times 2$ determinant satisfies*
   $$\boxed{\;\det\begin{pmatrix} c_{k_1} & d_{k_1} \\ c_{k_2} & d_{k_2} \end{pmatrix} \;=\; \begin{cases} 0 & \text{if } k_1 \equiv k_2 \pmod 3\;\;(\text{antipodal or equal}), \\ \pm 3 & \text{if } k_1 \not\equiv k_2 \pmod 3\;\;(\text{any of the 12 non-antipodal pairs})!\end{cases}\;} \tag{1.4}$$
   *Consequently:*
   - *Given $N(\beta)$ (hence $s_N$), **ANY non-antipodal pair $(P_{N,k_1}, P_{N,k_2})$** ($k_1 \not\equiv k_2 \pmod 3$) uniquely reconstructs $(a_N, b_N)$ in exact integer arithmetic (e.g. for $(0,1)$: $a_N = (2s_N - P_{N,0} - P_{N,1})/3$, $b_N = s_N - P_{N,1} - a_N$).*
   - *Without knowing $N(\beta)$, **ANY non-antipodal pair plus one antipodal partner** $(P_{N,k_1}, P_{N,k_2}, P_{N,k_1+3 \bmod 6})$ recovers $s_N = (P_{N,k_1} + P_{N,k_1+3})/2$ and $(a_N, b_N)$, with the quadratic norm identity $a_N^2 - a_N b_N + b_N^2 = s_N - 1$ serving as an exact self-consistency certificate.*
4. *(Comparison with Gaussian $C_4$-DFT on $\mathbb{Z}[i]$ — Check `1.3`):* *For any expanding Gaussian integer $\gamma = a + bi \in \mathbb{Z}[i]$ ($N(\gamma) = a^2 + b^2 > 1$) and $90^\circ$ rotation $R_4 = \begin{pmatrix} 0 & -1 \\ 1 & 0 \end{pmatrix}$, $P_{N,k}^{(4)} = |\mathbb{Z}[i]/(\gamma^N - i^k)\mathbb{Z}[i]| = N(\gamma)^N + 1 - \gamma^N i^{-k} - \bar\gamma^N i^k$ satisfies*
   $$\widehat{P}_{N,m}^{(4)} := \frac{1}{4}\sum_{k=0}^3 P_{N,k}^{(4)} i^{mk} = \begin{cases} N(\gamma)^N + 1, & m=0, \\ -\gamma^N, & m=1, \\ 0, & m=2, \\ -\bar\gamma^N, & m=3, \end{cases} \qquad \prod_{k=0}^3 P_{N,k}^{(4)} = N(\gamma^{4N} - 1), \tag{1.5}$$
   *with minimal recovery $s_N = (P_{N,0}^{(4)} + P_{N,2}^{(4)})/2$, $a_N = (s_N - P_{N,0}^{(4)})/2$, $b_N = (s_N - P_{N,1}^{(4)})/2$ (determinant $\pm 2$). Thus Eisenstein $C_6$ carries **three** vanishing consistency modes ($m \in \{2,3,4\}$) compared to **one** ($m = 2$) for Gaussian $C_4$, while both require exactly `3` labeled counts without knowing the norm (or `2` non-antipodal counts given the norm).*

*Proof.*
(1)–(2) Expanding $N(\beta^N - \rho^k) = (\beta^N - \rho^k)(\bar\beta^N - \rho^{-k}) = s_N - \beta^N\rho^{-k} - \bar\beta^N\rho^k$ and applying character orthogonality $\frac{1}{6}\sum_{k=0}^5 \rho^{(m-r)k} = \delta_{m \equiv r \pmod 6}$ yields (1.3); the product identity follows from $\prod_{k=0}^5 (\beta^N - \rho^k) = \beta^{6N} - 1$.
(3) Because $\operatorname{Tr}_{K/\mathbb{Q}}(z) = z + \bar z$, the matrix $\begin{pmatrix} c_{k_1} & d_{k_1} \\ c_{k_2} & d_{k_2} \end{pmatrix}$ equals $\begin{pmatrix} \rho^{-k_1} & \rho^{k_1} \\ \rho^{-k_2} & \rho^{k_2} \end{pmatrix}\begin{pmatrix} 1 & \omega \\ 1 & \bar\omega \end{pmatrix}$, whose determinant is $(\rho^{k_2 - k_1} - \rho^{k_1 - k_2})(\bar\omega - \omega) = (2i\sin\frac{(k_2-k_1)\pi}{3})(-i\sqrt{3}) = 2\sqrt{3}\sin\frac{(k_2-k_1)\pi}{3} \in \{0, \pm 3\}$, vanishing iff $k_1 \equiv k_2 \pmod 3$.
(4) Identical expansion with $i^k$ and $\prod_{k=0}^3 (t - i^k) = t^4 - 1$. Certified across `10` Eisenstein bases $\times$ `12` lengths and `6` Gaussian bases $\times$ `12` lengths in Checks `1.2–1.3`. $\blacksquare$

### 1.3 Theorem 1.2: Exact Möbius & $\gcd$-Möbius $T$-Orbit Decomposition on $C_{N,k}$

Because $T$ commutes with $T^N R^{-k}$, $T$ acts as a group automorphism on every twisted finite quotient $C_{N,k} = E/(\beta^N - \rho^k)E$ (multiplication by $\beta$ modulo $\beta^N - \rho^k$). Moreover, $X \in C_{N,k} \implies T^{M_{N,k}} X = R^{k \cdot \operatorname{ord}(R^k)} X = X$, where $M_{N,k} := N \cdot \frac{6}{\gcd(6, k)}$.

**Theorem 1.2 (Exact $\gcd$-Möbius $T$-Orbit Formula on Twisted Loops $C_{N,k}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `1.4`).**
*For every $N \ge 1$, $k \in \{0, \dots, 5\}$, and every divisor $d \mid M_{N,k} := N \cdot \frac{6}{\gcd(6, k)}$, the exact number of elements $E^{(T)}_{N,k}(d)$ and exact number of $T$-orbits $O^{(T)}_{N,k}(d)$ of exact $T$-period $d$ inside the twisted loop group $C_{N,k}$ are given by*
$$\boxed{\;E^{(T)}_{N,k}(d) \;=\; \sum_{c \mid d} \mu(d/c)\, N\!\Bigl(\gcd_E\bigl(\beta^N - \rho^k,\; \beta^c - 1\bigr)\Bigr), \qquad O^{(T)}_{N,k}(d) \;=\; \frac{E^{(T)}_{N,k}(d)}{d} \;\in\; \mathbb{Z}_{\ge 0}, \qquad \sum_{d \mid M_{N,k}} E^{(T)}_{N,k}(d) \;=\; P_{N,k}.\;} \tag{1.6}$$
*In particular, for untwisted loops ($k = 0$, $M_{N,0} = N$), $\gcd_E(\beta^N - 1, \beta^c - 1) = \beta^c - 1$ for $c \mid N$, recovering standard Möbius inversion $E_{N,0} = \sum_{c \mid N} \mu(N/c) P_{c,0}$.*

*Proof.* Since $E = \mathbb{Z}[\omega]$ is a Euclidean domain, the subgroup of $C_{N,k} = E/(\beta^N - \rho^k)E$ fixed by $T^c$ is $C_{N,k} \cap C_{c,0} = E / \bigl((\beta^N - \rho^k)E + (\beta^c - 1)E\bigr) = E / \gcd_E(\beta^N - \rho^k, \beta^c - 1)E$, whose cardinality is $N(\gcd_E(\beta^N - \rho^k, \beta^c - 1))$. Every element of $C_{N,k}$ has exact $T$-period dividing $M_{N,k}$; Möbius inversion on the divisor poset of $M_{N,k}$ gives (1.6). Certified against brute-force enumeration of every ring element of $C_{N,k}$ across all $N \in \{1..4\}, k \in \{0..5\}$ (plus $N = 1..12$ untwisted) in Check `1.4`. $\blacksquare$

#### Table 1.1 — Exact Untwisted ($k=0$, $N=1..8$) & Twisted ($N=1,2$, $k=0..5$) $T$-Orbit Decompositions for $\beta = 3 + \omega$

| $N$ | $P_{N,0}$ | Exact-Period Pts $E_{N,0}$ | Exact $T$-Orbits $O_{N,0}$ | | $(N, k)$ | $P_{N,k}$ | $M_{N,k}$ | Exact $T$-Orbits `(len: count)` in $C_{N,k}$ |
|---:|---:|---:|---:|---|---:|---:|---:|---|
| 1 | 3 | 3 | 3 | | $(1, 0)$ | 3 | 1 | `{1: 3}` |
| 2 | 39 | 36 | 18 | | $(1, 1)$ | 4 | 6 | `{1: 1, 3: 1}` *(note: $T^3 = I$ on $E/2E$!)* |
| 3 | 324 | 321 | 107 | | $(1, 2)$ | 9 | 3 | `{1: 3, 3: 2}` |
| 4 | 2,379 | 2,340 | 585 | | $(1, 3)$ | 13 | 2 | `{1: 1, 2: 6}` |
| 5 | 16,833 | 16,830 | 3,366 | | $(1, 4)$ | 12 | 3 | `{1: 3, 3: 3}` |
| 6 | 117,936 | 117,576 | 19,596 | | $(1, 5)$ | 7 | 6 | `{1: 1, 6: 1}` |
| 7 | 824,799 | 824,796 | 117,828 | | $(2, 1)$ | 37 | 12 | `{1: 1, 12: 3}` |
| 8 | 5,769,075 | 5,766,696 | 720,837 | | $(2, 5)$ | 52 | 12 | `{1: 1, 3: 1, 12: 4}` |

*(Arithmetic subtlety exposed in Table 1.1: For $(N, k) = (1, 1)$, $C_{1,1} = E/(2)E \cong \mathbb{F}_4$ has $M_{1,1} = 6$, yet $\beta = 3+\omega \equiv 1+\omega \pmod 2$ has multiplicative order `3` in $\mathbb{F}_4^\times$, yielding one fixed point `0` and one period-`3` orbit — zero period-`6` orbits! The $\gcd$-Möbius formula (1.6) captures all torsion collapses exactly.)*

### 1.4 Theorem 1.3: Sharp `[NULL]` Isospectral Ambiguity Theorem

**Theorem 1.3 (Sharp `[NULL]` Isospectral Ambiguity Theorem; `[PROVED (unconditional)]` + `[NULL]`).**
*Fix any expanding $\beta \in E$ ($N(\beta) > 1$), and let $D, D' \subset E$ be ANY two finite subsets of $E$ — in particular, any coset-preserving digit perturbation $D' = \{d + \beta c_d : d \in D\}$ (including rigid shifts $D + c$ and nonlinear multi-digit shifts). Then:*
1. *Every twisted fixed-point group $C_{N,k} = \operatorname{Fix}(T^N R^{-k})$, every twisted loop count $P_{N,k}$ ($N \ge 1, k \in \{0..5\}$), every exact-period orbit count $O^{(T)}_{N,k}(d)$, and every dynamical Artin–Mazur zeta function $\zeta_{T,k}(z) := \exp\bigl(\sum_{N\ge 1} \frac{P_{N,k}}{N} z^N\bigr)$ are **strictly identical** for $(B, D)$ and $(B, D')$.*
2. *Yet, as proved constructively in §2 (Theorem 2.2), coset-preserving perturbations $D'$ of the canonical Gosper digit set $D_0$ at $\beta = 3 + \omega$ can simultaneously:*
   - *rigidly shift $F' = F + c/(\beta - 1)$ (destroying $0 \in \operatorname{int}(F')$ and breaking termination),*
   - *break rotational symmetry from $C_6$ down to $C_3, C_2$, or $C_1$,*
   - *destroy finite lattice termination (creating explicit finite attracting cycles of lengths $1, 2, 3$),*
   - *preserve multiplicity-1 plane tiling while strictly changing the neighbor count $\#\mathcal{N}(F')$, the exact irreducible Perron minimal polynomial, and the boundary Hausdorff dimension $\dim_H(\partial F') \in [1.129, 1.888]$, AND*
   - ***break plane tiling altogether** (creating overlap multiplicities $m(F') \in \{3, 4, 12\}$ with $\operatorname{Leb}_2(F') = m\frac{\sqrt{3}}{2}$).*

*Proof.* The compact solenoid $\Sigma_\beta = (\mathbb{C} \times K_\beta)/\Delta_-(E[1/\beta])$ and its automorphisms $T[x,z] = [\beta x, \beta z]$, $R[x,z] = [\rho x, \rho z]$ are defined purely from $(E, \beta, \rho)$ with zero reference to any digit set $D$. The constructive separations in (2) are certified in Theorem 2.2 below. $\blacksquare$

---

## 2. Systematic Atlas of Isospectral Norm-7 Digit Perturbations ($\beta = 3 + \omega$)

### 2.1 Theorem 2.1: Exact Markov $0$-Reachability Tiling Criterion & Prime-Norm Dichotomy

Let $\beta \in E$ be expanding ($N(\beta) > 1$) and $D' \subset E$ be any complete residue system (CRS) modulo $\beta E$, with self-affine attractor $F' := \{\sum_{j\ge 1} d_j \beta^{-j} : d_j \in D'\}$ and normalized self-similar probability measure $\mu_{F'}$. Set $R_{\mathrm{diam}} := \frac{\operatorname{diam}(D')}{|\beta| - 1}$ and $V_0 := \{v \in E : |v| \le R_{\mathrm{diam}}\}$.

**Theorem 2.1 (Exact Markov $0$-Reachability Tiling Criterion & Prime-Norm Multiplicity Law; `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]`, Check `2.1`).**
*Define the $N(\beta)$-regular directed graph $G_{\mathrm{inv}}$ on $V_0$ by drawing, for each $v \in V_0$ and each $d \in D'$, the edge $v \to \beta^{-1}(v + e - d)$ where $e \in D'$ is the unique digit with $e \equiv d - v \pmod{\beta E}$. Let $M_{\mathcal{N}}$ be the nonnegative integer adjacency matrix of the pruned forward Bandt–Wang neighbor graph $\mathcal{N} \subseteq V_0 \setminus \{0\}$ (edges $v \to \beta v + e - d$, the exact transpose of $G_{\mathrm{inv}}|_{V_0 \setminus \{0\}}$).*

1. *(Invariance, Positive Measure, & Integer Tiling Multiplicity):* *$V_0$ is 100% closed under $G_{\mathrm{inv}}$, $0 \in V_0$ is an absorbing state (all $N(\beta)$ outgoing edges map $0 \to 0$), and there is a positive integer $m(F') \in \mathbb{Z}_{\ge 1}$ such that $\sum_{v \in E} \mathbf{1}_{F'}(x + v) = m(F')$ for a.e. $x \in \mathbb{C}$ and $\operatorname{Leb}_2(F') = m(F')\frac{\sqrt{3}}{2}$.*
2. *(Exact Spectral / Markov Equivalence for Multiplicity-1 Tiling):* *The following four conditions are **unconditionally equivalent**:*
   $$\boxed{\;m(F') = 1 \;\;\Longleftrightarrow\;\; \rho(M_{\mathcal{N}}) < N(\beta) \;\;\Longleftrightarrow\;\; 0 \text{ is reachable from every } v \in V_0 \text{ in } G_{\mathrm{inv}} \;\;\Longleftrightarrow\;\; G_{\mathrm{inv}} \text{ has no closed class } C \subseteq V_0 \setminus \{0\}.\;} \tag{2.1}$$
   *When $m(F') = 1$, the exact boundary Hausdorff dimension is $\dim_H(\partial F') = \frac{2\ln\rho(M_{\mathcal{N}})}{\ln N(\beta)}$ (`[CITED]` Bandt–Wang 2001); when $m(F') > 1$, $\rho(M_{\mathcal{N}}) = N(\beta)$ identically.*
3. *(Prime-Norm Law for $\beta = 3 + \omega$):* *Because $N(\beta) = 7$ is **prime** and $\mathbb{Z}[\beta] = E$, every $B$-invariant sublattice $\mathbb{Z}[B, D']$ is an ideal $(g) E$ generated by $g := \gcd_{d \in D'}(d - d_0)$. By Lagarias–Wang's prime-determinant lattice tiling theorem (`[CITED]` Lagarias–Wang 1996/1997; Kenyon 1992), $F'$ tiles $\mathbb{C}$ by $\mathbb{Z}[B, D'] = g E$ with multiplicity $1$, so its **exact $E$-tiling multiplicity** is*
   $$\boxed{\;m(F') \;=\; \bigl[E : \mathbb{Z}[B, D']\bigr] \;=\; N\!\bigl(\gcd_{d \in D'}(d - d_0)\bigr) \quad\Longrightarrow\quad \bigl(m(F') = 1 \;\Longleftrightarrow\; \gcd_{d \in D'}(d - d_0) \in E^\times\bigr).\;} \tag{2.2}$$

*Proof.*
(1) *Ball closure:* For $|v| \le R_{\mathrm{diam}}$, $|\beta^{-1}(v + e - d)| \le |\beta|^{-1}(R_{\mathrm{diam}} + \operatorname{diam}(D')) = R_{\mathrm{diam}}$, so $G_{\mathrm{inv}}$ maps $V_0 \to V_0$. At $v = 0$, $e \equiv d \pmod{\beta E} \implies e = d \implies 0 \mapsto 0$ for all $N(\beta)$ edges.
*Positive measure & integer multiplicity:* Because $D'$ is a CRS mod $\beta E$, for every $\lambda^* \in \Lambda^* \setminus \{0\}$ of $\bar\beta$-adic valuation $k$, $m_{D'}(\bar\beta^{-(k+1)}\lambda^*) = 0$, so $\widehat{\mu_{F'}}(\lambda^*) = 0$. By Fourier uniqueness on $\mathbb{C}/E$, $\sum_{v \in E}\mu_{F'}(\cdot + v) = \frac{2}{\sqrt{3}}\mathrm{Leb}_2$, which forces $\mu_{F'} \ll \mathrm{Leb}_2$ and $\operatorname{Leb}_2(F') \ge \frac{\sqrt{3}}{2} > 0$. Since $\operatorname{Leb}_2(\beta F') = N(\beta)\operatorname{Leb}_2(F') = \sum_{d \in D'}\operatorname{Leb}_2(F' + d)$, pairwise overlaps $(F'+d) \cap (F'+e)$ ($d \neq e$) have measure zero. Hence $f(x) := \sum_{v \in E}\mathbf{1}_{F'}(x + v)$ satisfies $f(x) = f(\beta x)$ a.e. on $\mathbb{C}/E$; ergodicity of multiplication by $\beta$ on $\mathbb{C}/E$ forces $f(x) = m(F') \in \mathbb{Z}_{\ge 1}$ a.e.
(2) Let $A_v := \operatorname{Leb}_2(F' \cap (F' + v))$ for $v \in V_0$. Zero-overlap self-similarity gives $N(\beta) A_v = \sum_{d,e \in D'} A_{\beta v + e - d}$. Since $\beta v + e - d = 0$ is impossible for $v \neq 0$ (as $D'$ is a CRS mod $\beta E$), the vector $\mathbf{a} = (A_v)_{v \in \mathcal{N}}$ satisfies $M_{\mathcal{N}}\mathbf{a} = N(\beta)\mathbf{a}$. Moreover, for fixed $v$ and fixed $(d_1,\dots,d_n) \in (D')^n$, the map $(e_1,\dots,e_n) \mapsto \sum_{j=1}^n e_j\beta^{n-j}$ is injective, so at most $|V_0|$ words land in $V_0$, giving $\sum_w (M_{\mathcal{N}}^n)_{v,w} \le |V_0|\,N(\beta)^n$ and thus $\rho(M_{\mathcal{N}}) \le N(\beta)$ unconditionally.
- *(0-reachability $\implies \rho(M_{\mathcal{N}}) < N(\beta)$):* Letting $P := \frac{1}{N(\beta)} A(G_{\mathrm{inv}})$, if every $v \in V_0$ reaches the absorbing state $0$, then $(P|_{V_0 \setminus \{0\}})^k \to 0$, so $\rho(M_{\mathcal{N}}) \le N(\beta)\rho(P|_{V_0 \setminus \{0\}}) < N(\beta)$.
- *($\rho(M_{\mathcal{N}}) < N(\beta) \implies m(F') = 1$):* $M_{\mathcal{N}}\mathbf{a} = N(\beta)\mathbf{a}$ with $\rho(M_{\mathcal{N}}) < N(\beta)$ forces $\mathbf{a} = \mathbf{0}$, so $A_v = 0$ for all $v \neq 0$, hence $m(F') = 1$.
- *($m(F') = 1 \implies$ 0-reachability):* Contrapositively, suppose a closed communicating class $C \subseteq V_0 \setminus \{0\}$ of $G_{\mathrm{inv}}$ exists (cannot reach $0$). Fix any $w_0 \in C$ and any $x = \sum_{j=1}^\infty d_j\beta^{-j} \in F'$. For each $n \ge 1$, step $n$ times inside $C$ using $d_n, d_{n-1}, \dots, d_1$ in reverse: $w_k := \beta^{-1}(w_{k-1} + e_{n+1-k} - d_{n+1-k}) \in C$. Unfolding yields $\sum_{j=1}^n d_j\beta^{-j} + w_n = \sum_{j=1}^n e_j\beta^{-j} + \beta^{-n}w_0$. By finiteness of $C$ and compactness of $F'$, a subsequence gives $c \in C$ and $y \in F'$ with $x + c = y \in F'$. Since $x \in F'$ was arbitrary, $F' \subseteq \bigcup_{c \in C}(F' - c)$, hence $0 < \operatorname{Leb}_2(F') \le \sum_{c \in C} A_{-c}$, proving $A_{-c} > 0$ for some $c \in C \subset E \setminus \{0\}$ and therefore $m(F') \ge 2$!
(3) Follows directly from Lagarias–Wang's prime-determinant theorem `[CITED]` and $\mathbb{Z}[\beta] = E$, verified across all 20 perturbations in Check `2.1`. $\blacksquare$

*(Note on global termination certification: For any CRS $D'$ mod $\beta$, if $|z| > R_{D'}/(\sqrt{7}-1)$ where $R_{D'} := \max_{d \in D'} |d|$, then $|(z-d)/\beta| \le (|z| + R_{D'})/\sqrt{7} < |z|$ strictly. Thus EVERY orbit of $z \mapsto (z-d)/\beta$ enters the finite ball $B_{\mathrm{term}} := \{z \in E : |z| \le R_{D'}/(\sqrt{7}-1)\}$ in finitely many steps, so global termination on ALL of $E$ is **100% decidable** by exhaustive cycle detection on $B_{\mathrm{term}}$!)*

### 2.2 Theorem 2.2: Systematic 20-Entry Atlas of Isospectral Norm-7 Perturbations ($\beta = 3 + \omega$)

**Theorem 2.2 (Atlas of Isospectral Norm-7 Perturbations, Integer Perron Ladder, 6-Neighbor Non-Gosper Twin, & Coset-Preserving Non-Tilers; `[PROVED (computer-assisted)]` + `[NULL]`, Check `2.1`).**
*Every one of the 20 complete residue systems $D'$ in Table 2.1 shares the exact base $\beta = 3 + \omega$ and **100% identical twisted loop counts $P_{N,k}$ for all $N \ge 1, k \in \{0..5\}$**, yet exhibits the exact geometric, arithmetic, and fractal-dimension taxonomy below:*

#### Table 2.1 — Exact Atlas of 20 Isospectral Norm-7 Digit Sets for $\beta = 3 + \omega$ (`Check 2.1`, 100% exact Faddeev–LeVerrier + `SymPy`)

| Perturbation Name & Definition | $m = [E:\mathbb{Z}[B,D']]$ | Global Term. | Tiles $E$? | $\#\mathcal{N}$ | $\mathrm{Aut}_D / \mathrm{Aut}_{\mathcal{N}}$ | Exact Perron $\rho(M_{\mathcal{N}})$ | Exact $\dim_H(\partial F')$ | Exact Irreducible Minimal Poly of $\rho$ |
|---|:---:|:---:|:---:|---:|:---:|---:|---:|---|
| `D0_Gosper` (canonical $D_0 = \{0\}\cup\{\rho^k\}$) | `1` | **YES** | **`m=1`** | **6** | $C_6/C_6$ | **`3.000000`** | **`1.129150`** | **$x - 3$** |
| `D0 + 1` (rigid shift) | `1` | NO | `m=1` | 6 | $C_6/C_6$ | `3.000000` | `1.129150` | $x - 3$ |
| `S1_u0`: $1 \mapsto 1 + \beta$ | `1` | **YES** | `m=1` | 12 | $C_1/C_2$ | `4.582200` | `1.564491` | $x^5 - 7x^4 + 11x^3 + 3x^2 - 11x - 5$ |
| `S1_u1`: $1 \mapsto 1 + \beta(1+\omega)$ | `1` | NO | `m=1` | 8 | $C_1/C_2$ | `4.425110` | `1.528637` | $x^4 - 6x^3 + 6x^2 + 7x - 12$ |
| **`S1_u2`**: $1 \mapsto 1 + \beta\omega$ **[Golden]** | `1` | **YES** | **`m=1`** | **8** | $C_1/C_2$ | **`3.618034`** | **`1.321675`** | **$x^2 - 5x + 5$** ($\rho = \frac{5+\sqrt{5}}{2}$) |
| **`S1_u3`**: $1 \mapsto 1 - \beta$ **[6-Nbr Twin]** | `1` | **NO** | **`m=1`** | **6** | $C_1/C_6$ | **`3.205569`** | **`1.197270`** | **$x^3 - 5x^2 + 7x - 4$** |
| **`S1_u4`**: $1 \mapsto 1 - \beta(1+\omega)$ **[$\rho=4$]** | `1` | **YES** | **`m=1`** | **10** | $C_1/C_2$ | **`4.000000`** | **`1.424829`** | **$x - 4$** |
| `S1_u5`: $1 \mapsto 1 - \beta\omega$ | `1` | NO | `m=1` | 10 | $C_1/C_2$ | `4.449490` | `1.534284` | $x^2 - 4x - 2$ ($\rho = 2+\sqrt{6}$) |
| `S2_sym1`: $\pm 1 \mapsto \pm(1 - \beta)$ | `1` | NO | `m=1` | 8 | $C_2/C_2$ | `3.819121` | `1.377268` | $x^3 - 4x^2 + 2x - 5$ |
| `S2_sym2`: $\pm 1 \mapsto \pm(1 - \beta\omega)$ | `1` | NO | `m=1` | 18 | $C_2/C_2$ | `5.402058` | `1.733667` | $x^6 - 6x^5 + 4x^4 - 11x^3 + 26x^2 + 54x + 28$ |
| `S2_sym3`: $\pm 1 \mapsto \pm(1 + \beta)$ | `1` | NO | `m=1` | 16 | $C_2/C_2$ | `5.749690` | `1.797766` | $x^7 - 9x^6 + 18x^5 + 11x^4 - 47x^3 + 48x^2 - 64x + 18$ |
| `C3_u0`: $\{1,\omega,\omega^2\}(1+\beta)$ | `1` | **YES** | `m=1` | 48 | $C_3/C_6$ | `6.278031` | `1.888121` | $x^5 - 10x^4 + 19x^3 + 38x^2 - 62x - 28$ |
| **`C3_u3`**: $\{1,\omega,\omega^2\}(1-\beta)$ **[$\rho=5$]** | `1` | NO | **`m=1`** | **12** | $C_3/C_6$ | **`5.000000`** | **`1.654175`** | **$x - 5$** |
| `C3_u5`: $\{1,\omega,\omega^2\}(1-\beta\omega)$ | `1` | NO | `m=1` | 42 | $C_3/C_6$ | `6.131225` | `1.863801` | $x^3 - 5x^2 - 4x - 18$ |
| **`C6_m3`**: $(1-\beta) D_0$ **[Coset-Pres]** | **`3`** | NO | **`m=3`** | 18 | $C_6/C_6$ | **`7.000000`** | `OVERLAP` | $x - 7$ |
| **`C6_m4`**: $2\omega D_0 = (1+\beta\omega) D_0$ **[c-p]** | **`4`** | NO | **`m=4`** | 18 | $C_6/C_6$ | **`7.000000`** | `OVERLAP` | $x - 7$ |
| **`Deform_m3`**: $(1-\beta)\cdot\mathrm{S1}_{u4}$ **[non-$C_6$]** | **`3`** | NO | **`m=3`** | 26 | $C_1/C_2$ | **`7.000000`** | `OVERLAP` | $x - 7$ |
| **`C6_m12`**: $(1-\beta\omega) D_0$ **[c-p]** | **`12`** | NO | **`m=12`** | 60 | $C_6/C_6$ | **`7.000000`** | `OVERLAP` | $x - 7$ |
| `SNF_linear`: $\{0, 1, 2, 3, 4, 5, 6\}$ | `1` | NO | `m=1` | 10 | $C_2/C_2$ | `4.734676` | `1.598135` | $x^3 - 4x^2 - 2x - 7$ |
| `SNF_balanced`: $\{-3,-2,-1,0,1,2,3\}$ | `1` | NO | `m=1` | 10 | $C_2/C_2$ | `4.734676` | `1.598135` | $x^3 - 4x^2 - 2x - 7$ |

#### Four Structural Highlights Certified from Table 2.1

1. **Exact Integer Perron Ladder ($\rho = 3, 4, 5$) of Isospectral Multiplicity-1 Tiling Twins:**
   Three genuine multiplicity-1 plane tilers at the same base $\beta = 3 + \omega$ achieve exact *rational-integer* boundary Perron eigenvalues:
   - `D0_Gosper`: $\rho = \mathbf{3}$, $\#\mathcal{N} = 6$, $\dim_H = \frac{2\ln 3}{\ln 7} \approx 1.129150$ (100% terminating),
   - `S1_u4` ($1 \mapsto 1 - \beta(1+\omega) = -1 - 3\omega$): $\rho = \mathbf{4}$, $\#\mathcal{N} = 10$, $\dim_H = \frac{4\ln 2}{\ln 7} \approx 1.424829$ (100% terminating!),
   - `C3_u3` ($\{1,\omega,\omega^2\} \mapsto \{1,\omega,\omega^2\}(1-\beta)$): $\rho = \mathbf{5}$, $\#\mathcal{N} = 12$, $\dim_H = \frac{2\ln 5}{\ln 7} \approx 1.654175$ ($C_3$-symmetric).
2. **The 6-Neighbor Non-Gosper Twin (`S1_u3`: $1 \mapsto 1 - \beta = -2 - \omega$):**
   Replacing the single digit $1$ by $1 - \beta = -2 - \omega$ preserves the **EXACT SAME 6 hexagonal neighbors** $\{\pm 1, \pm\omega, \pm\omega^2\}$ ($\mathrm{Aut}_{\mathcal{N}} = C_6$ despite $\mathrm{Aut}_D = C_1$) and preserves multiplicity-1 tiling, yet breaks uniform out-degree `3` into row sums `(4, 4, 2, 2, 4, 4)`:
   $$M_{\mathcal{N}}(D_0) = \begin{pmatrix} 2&0&1&0&0&0\\ 1&2&0&0&0&0\\ 0&0&2&0&1&0\\ 0&1&0&2&0&0\\ 0&0&0&0&2&1\\ 0&0&0&1&0&2 \end{pmatrix}, \qquad M_{\mathcal{N}}(\mathrm{S1}_{u3}) = \begin{pmatrix} 2&0&2&0&0&0\\ 1&2&0&1&0&0\\ 0&0&1&0&1&0\\ 0&1&0&1&0&0\\ 0&0&1&0&2&1\\ 0&0&0&2&0&2 \end{pmatrix}, \tag{2.3}$$
   ordered by $[(-1,-1), (-1,0), (0,-1), (0,1), (1,0), (1,1)]$. Their exact characteristic polynomials are:
   $$\chi_{D_0}(x) = (x - 3)(x - 1)(x^2 - 5x + 7)(x^2 - 3x + 3), \qquad \chi_{\mathrm{S1}_{u3}}(x) = x(x^2 - 5x + 7)(x^3 - 5x^2 + 7x - 4), \tag{2.4}$$
   jumping the boundary dimension from $\frac{2\ln 3}{\ln 7} = 1.129150$ to $\dim_H = 1.197270$ ($\rho = 3.205569$) while simultaneously destroying global termination via the 1-line fixed point $1 = (-2-\omega) + \beta\cdot 1 \implies 1 \mapsto (1 - (1-\beta))/\beta = 1$!
3. **Explicit Non-Terminating Periodic Cycles (Lengths `1`, `2`, `3`):**
   - `D0 + 1`: fixed points $\{-1\}, \{\omega\}$ ($0 \notin D'$);
   - `S1_u1`: fixed point $\{-2-\omega\}$; `S1_u3`: fixed point $\{1\}$; `S1_u5`: fixed point $\{2\omega\}$;
   - `S2_sym3`: **period-2 cycle** $\{-1 \leftrightarrow 1\}$;
   - `C3_u3`: three $C_3$-symmetric fixed points $\{1\}, \{\omega\}, \{-1-\omega\}$;
   - `C3_u5`: **period-3 cycle** $\{-1-\omega \to 1 \to \omega \to -1-\omega\}$ plus three fixed points $\{-2-2\omega\}, \{2\}, \{2\omega\}$.
   Note that `S1_u3`, `S2_sym3`, `C3_u3`, and `C3_u5` all **tile the plane with multiplicity 1** despite failing finite lattice termination — confirming that finite lattice termination is strictly *stronger* than multiplicity-1 tiling!
4. **Coset-Preserving Non-Tilers (`m = 3, 4, 12`):**
   Because $1 - \beta \equiv 1 \pmod\beta$ ($N = 3$), $1 + \beta\omega = 2\omega \equiv 1 \pmod\beta$ ($N = 4$), and $1 - \beta\omega \equiv 1 \pmod\beta$ ($N = 12$), multiplying $D_0$ (or the deformed twin `S1_u4`) by any of these factors keeps **every single digit in its exact original coset mod $\beta$** ($d' = d + \beta c_d$), leaves all $P_{N,k}$ untouched, yet forces $0$-unreachability in $G_{\mathrm{inv}}$, $\rho(M_{\mathcal{N}}) = 7$, and exact tiling overlap multiplicity $m \in \{3, 4, 12\}$!

---

## 3. Eisenstein Observation–Evolution Algebra & All Six Angular Sectors

On the Hilbert space $\mathcal{H} := L^2(\Sigma_\beta, \mu_H)$ with Pontryagin dual $\widehat{\Sigma}_\beta = \bigcup_{j \ge 0} (B^\top)^{-j}\mathbb{Z}^2 \subset \mathbb{Q}^2$ and orthonormal character basis $\{e_\xi : \xi \in \widehat{\Sigma}_\beta\}$, define the unitary Koopman shift $U f := f \circ T$ ($U e_\xi = e_{B^\top \xi}$), the $C_6$ rotational unitary $S f := f \circ R$ ($S e_\xi = e_{R^\top \xi}$, $S^6 = I$, $US = SU$), the topological resolution projections $E_j$ onto $\overline{\operatorname{span}}\{e_\xi : \xi \in (B^\top)^{-j}\mathbb{Z}^2\}$ ($j \in \mathbb{Z}$), the resolution-band projections $D_j := E_j - E_{j-1}$, and the six angular sector projections $\Pi_m := \frac{1}{6}\sum_{k=0}^5 \rho^{-mk} S^k$ ($m \in \mathbb{Z}/6\mathbb{Z}$).

**Theorem 3.1 (Eisenstein CAOA Commutator Algebra, Full 6-Sector Non-Emptiness, & `[NULL]` Algebraic Digit-Blindness; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Checks `3.1–3.2`).**
1. *(Exact Multiresolution & Angular Commutation):* *For all $j, k \in \mathbb{Z}$, $r \ge 1$, and $m, m' \in \{0, \dots, 5\}$:*
   $$\boxed{\;E_j E_k = E_{\min(j,k)}, \qquad U E_j U^{-1} = E_{j-1}, \qquad [E_j, U]U^{-1} = D_j, \qquad [E_j, U^r]U^{-r} = \sum_{s=0}^{r-1} D_{j-s},\;} \tag{3.1}$$
   $$\boxed{\;[S, E_j] = 0, \qquad [\Pi_m, E_j] = [\Pi_m, D_j] = 0, \qquad \Pi_m \Pi_{m'} = \delta_{mm'}\Pi_m, \qquad \sum_{m=0}^5 \Pi_m = I.\;} \tag{3.2}$$
2. *(Resolution of Handoff Section 8 — All Six Sectors $\Pi_m D_j$ Are Equally Infinite-Dimensional!):* *Even though the loop-count DFT $\widehat{P}_{N,m}$ vanishes identically for $m \in \{2, 3, 4\}$ (Theorem 1.1), **NONE** of the Hilbert-space angular sectors $\Pi_m D_j \mathcal{H}$ vanish! Every nonzero frequency $\xi \in (B^\top)^{-j}\mathbb{Z}^2 \setminus (B^\top)^{-(j-1)}\mathbb{Z}^2$ has a **free $C_6$-orbit** $\{(R^\top)^k \xi : k = 0..5\}$ of size $6$ contained inside $D_j\mathcal{H}$, yielding six explicit pairwise orthonormal unit vectors spanning all six angular sectors:*
   $$\boxed{\;\psi_{j,m}(\xi) \;:=\; \sqrt{6}\,\Pi_m e_\xi \;=\; \frac{1}{\sqrt{6}}\sum_{k=0}^5 \rho^{-mk}\, e_{(R^\top)^k \xi} \;\in\; \Pi_m D_j \mathcal{H}, \qquad \bigl\langle \psi_{j,m}(\xi), \psi_{j',m'}(\xi') \bigr\rangle = \delta_{jj'}\delta_{mm'}\;\;(\text{distinct orbits}).\;} \tag{3.3}$$
   *Moreover, on the finite periodic approximations $\ell^2(C_{N,0})$, the exact sector dimensions are given by the character trace formula*
   $$\dim\bigl(\Pi_m \ell^2(C_{N,0})\bigr) \;=\; \frac{1}{6}\sum_{r=0}^5 \rho^{-mr}\, N\!\bigl(\gcd_E(\beta^N - 1, \rho^r - 1)\bigr) \;=\; \frac{P_{N,0}}{6} + O(1) \qquad (\forall\, m \in \{0,\dots,5\}), \tag{3.4}$$
   *which are **strictly positive for every $N \ge 2$** and asymptotically equipartitioned across all `6` sectors!*
3. *(Sharp `[NULL]` Digit-Blindness of the Algebraic Observation Algebra):* *The entire operator algebra $\mathcal{A}_{\mathrm{alg}} := C^*\langle U, S, \{E_j\}_{j \in \mathbb{Z}}, \{W_\xi\}_{\xi \in \widehat{\Sigma}_\beta}, \{V_y\}_{y \in \Sigma_\beta} \rangle \subseteq B(L^2(\Sigma_\beta))$ is **100% independent of the digit set $D'$**.*

*Proof.*
(1) Since $U e_\xi = e_{B^\top \xi}$ and $(B^\top)^{-1}\xi \in (B^\top)^{-j}\mathbb{Z}^2 \iff \xi \in (B^\top)^{-(j-1)}\mathbb{Z}^2$, $U E_j U^{-1} = E_{j-1}$, giving $[E_j, U]U^{-1} = E_j - U E_j U^{-1} = D_j$. Since $R^\top \in \mathrm{GL}_2(\mathbb{Z})$ commutes with $B^\top$, $R^\top$ preserves every lattice $(B^\top)^{-j}\mathbb{Z}^2$, proving $[S, E_j] = 0$ and (3.2).
(2) Because $R^\top = \begin{pmatrix} 1 & 1 \\ -1 & 0 \end{pmatrix}$ has eigenvalues $e^{\pm i\pi/3} \notin \{1, -1, \omega, \omega^2\}$, $(R^\top)^k \xi = \xi$ for $k \in \{1..5\}$ implies $\xi = 0$. Hence every nonzero $\xi \in (B^\top)^{-j}\mathbb{Z}^2 \setminus (B^\top)^{-(j-1)}\mathbb{Z}^2$ (e.g. $\xi_j := (B^\top)^{-j}(1,0)^\top$) generates a 6-element free orbit in $D_j\mathcal{H}$, and orthogonality of characters gives $\langle \psi_{j,m}, \psi_{j,m'} \rangle = \delta_{mm'}$ (certified across $5 \times 6 = 30$ vectors to `Gram_err < 1e-14` in Check `3.2`). On $\ell^2(C_{N,0})$, $\operatorname{Tr}(S^r) = |\operatorname{Fix}_{C_{N,0}}(R^r)| = N(\gcd_E(\beta^N - 1, \rho^r - 1))$ gives (3.4): since $1 - \omega \mid \beta - 1$, $|\operatorname{Fix}(R^{\pm 2})| = 3$ for all $N \ge 1$, while $|\operatorname{Fix}(R^3)| = 4$ if $3 \mid N$ and $1$ otherwise, and $|\operatorname{Fix}(R^{\pm 1})| = 1$.
(3) Every generator of $\mathcal{A}_{\mathrm{alg}}$ is constructed purely from the group $(\Sigma_\beta, \mu_H)$ and automorphisms $(T, R)$, independent of $D'$. $\blacksquare$

#### Table 3.1 — Exact Angular Sector Dimensions $\dim(\Pi_m \ell^2(C_{N,0}))$ (`Check 3.2`: Formula vs. Explicit Matrices)

| $N$ | $P_{N,0}$ | $|\operatorname{Fix}_{C_{N,0}}(R^r)|_{r=0..5}$ | $\dim(\Pi_0)$ | $\dim(\Pi_1)$ | $\dim(\Pi_2)$ | $\dim(\Pi_3)$ | $\dim(\Pi_4)$ | $\dim(\Pi_5)$ |
|---:|---:|---|---:|---:|---:|---:|---:|---:|
| 1 | 3 | `[3, 1, 3, 1, 3, 1]` | 2 | 0 | 0 | 1 | 0 | 0 |
| 2 | 39 | `[39, 1, 3, 1, 3, 1]` | 8 | 6 | 6 | 7 | 6 | 6 |
| 3 | 324 | `[324, 1, 3, 4, 3, 1]` | 56 | 53 | 54 | 54 | 54 | 53 |
| 4 | 2,379 | `[2379, 1, 3, 1, 3, 1]` | 398 | 396 | 396 | 397 | 396 | 396 |
| 5 | 16,833 | `[16833, 1, 3, 1, 3, 1]` | 2,807 | 2,805 | 2,805 | 2,806 | 2,805 | 2,805 |
| 6 | 117,936 | `[117936, 1, 3, 4, 3, 1]` | 19,658 | 19,655 | 19,656 | 19,656 | 19,656 | 19,655 |

*(Why the count DFT $\widehat{P}_{N,m}$ vanishes for $m = 2, 3, 4$ while $\dim(\Pi_m \ell^2(C_{N,0})) \sim P_{N,0}/6$: $\widehat{P}_{N,m}$ is the $C_6$-Fourier transform of the **twists** $k \mapsto |\operatorname{Fix}(T^N R^{-k})|$, which is a pure degree-$1$ trigonometric polynomial $s_N - 2\cdot 7^{N/2}\cos(N\theta - k\pi/3)$ in $k$; whereas $\dim(\Pi_m \ell^2(C_{N,0}))$ is the $C_6$-Fourier transform of $r \mapsto |\operatorname{Fix}_{C_{N,0}}(R^r)|$, which has a huge $\delta_{r,0}$ spike of height $P_{N,0}$ that populates **all six** harmonic sectors equally!)*

---

## 4. Sharp Inverse-Geometry Reconstruction: Breaking Both the Isospectral Wall and the Patterson Wall

To break the digit-blindness of $\mathcal{A}_{\mathrm{alg}}$ (Theorem 3.1), we adjoin the **digit-dependent Cuntz $\mathcal{O}_7$ isometry representation** on $L^2(F', \mu_{F'})$ (lifted to $L^2(\Sigma_\beta) \cong L^2(F') \otimes L^2(A_\beta)$ when $m(F') = 1$):
$$\bigl(V_d^{(D')} f\bigr)(x) \;:=\; \sqrt{7}\,\mathbf{1}_{\beta^{-1}(F'+d)}(x)\, f(\beta x - d) \qquad (d \in D'), \tag{4.1}$$
satisfying $(V_d^{(D')})^* V_e^{(D')} = \delta_{de} I$ and $\sum_{d \in D'} V_d^{(D')}(V_d^{(D')})^* = I$. Testing against the ground state $\psi_0 := \mathbf{1}_{F'}$ and Euclidean character modulations $(W_\xi f)(x) := e^{-2\pi i \langle x, \xi \rangle} f(x)$ yields the **Fuglede / Cohen Fourier mask** and **single-branch Cuntz–Weyl correlations**:
$$m_{D'}(\xi) := \frac{1}{7}\sum_{d \in D'} e^{-2\pi i \langle d, \xi \rangle}, \qquad \widehat{\mu_{F'}}(\xi) = \prod_{k=1}^\infty m_{D'}\bigl((B^\top)^{-k}\xi\bigr), \tag{4.2}$$
$$\bigl\langle \psi_0,\; W_\xi V_d^{(D')} \psi_0 \bigr\rangle \;=\; \frac{1}{\sqrt{7}}\, e^{-2\pi i \langle d, (B^\top)^{-1}\xi \rangle}\, \widehat{\mu_{F'}}\bigl((B^\top)^{-1}\xi\bigr), \qquad m_{D'}(\eta) \;=\; \frac{\widehat{\mu_{F'}}(B^\top\eta)}{\widehat{\mu_{F'}}(\eta)}. \tag{4.3}$$

### 4.1 Theorem 4.1: Homometric Rigidity of $\dim_H(\partial F')$ & Non-Congruent Patterson Tiling Twins

Before jumping to full phase-aware recovery, we ask a razor-sharp inverse-scattering question: **what can modulus-only diffraction data $|m_{D'}(\xi)|^2$ (or $|\widehat{\mathbf{1}_{F'}}(\xi)|^2$) recover on its own?** The answer splits cleanly into a **positive rigidity theorem** and a **sharp `[NULL]` non-congruent Patterson obstruction**:

**Theorem 4.1 (Modulus-Only Boundary-Dimension Rigidity & Non-Congruent Patterson Homometric Tiling Twins; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]`, Check `4.2`).**
*Fix $\beta = 3 + \omega$ and let $D_A, D_B \subset E$ be any two CRS digit sets mod $\beta E$.*
1. *(Modulus-Only Diffraction Constructively Recovers $M_{\mathcal{N}}$, $m(F')$, and $\dim_H(\partial F')$!):* *The difference multiplicity function $\mu_D(\delta) := \#\{(d, e) \in D^2 : e - d = \delta\}$ is recovered verbatim from $|m_D(\xi)|^2$ on $(B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2$ (for $7^k > 4\operatorname{diam}(D)^2$) by finite inverse Fourier transform:*
   $$\mu_D(\delta) \;=\; \frac{49}{7^k}\sum_{\xi \in (B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2} |m_D(\xi)|^2\, e^{2\pi i \langle \delta, \xi \rangle}. \tag{4.4}$$
   *Because the Bandt–Wang transition matrix entry is **literally** $(M_{\mathrm{fwd}})_{v, w} = \mu_D(w - \beta v)$, ANY two homometric digit sets ($|m_{D_A}|^2 \equiv |m_{D_B}|^2$) have **100% identical inverse Markov graphs $G_{\mathrm{inv}}$, identical Bandt–Wang neighbor sets $\mathcal{N}$, identical integer transition matrices $M_{\mathcal{N}}$, identical tiling multiplicities $m(F_A) = m(F_B)$, and identical boundary Hausdorff dimensions $\dim_H(\partial F_A) = \dim_H(\partial F_B)$**! (Verified constructively on `S1_u4` in Check `4.2`, recovering $\mu_D$ to `1.78e-15` and rebuilding $\mathcal{N}$ verbatim.)*
2. *(Sharp `[NULL]` Patterson Obstruction — Modulus-Only Diffraction Cannot Determine $D'$ or $F'$ Even Up to Euclidean Congruence!):*
   - *Coset-preserving central-inversion ambiguity:* For any non-centrally-symmetric perturbation (e.g. `S1_u0`: $1 \mapsto 1 + \beta$ vs. `-S1_u0`: $-1 \mapsto -1 - \beta$), both are coset-preserving perturbations of $D_0$ with identical $|m|^2$ yet $F' \neq -F' + t$.
   - ***Non-congruent Patterson homometric tiling twins:*** *Consider the two primitive ($\gcd = 1 \implies m = 1$) CRS-mod-$\beta$ digit sets on $\mathbb{Z} \subset E$:*
     $$\boxed{\;D_A \;=\; \{0, 1, 3, 6, 11, 12, 16\}, \qquad D_B \;=\; \{0, 1, 5, 10, 11, 13, 16\}.\;} \tag{4.5}$$
     *Their generating polynomials factor in $\mathbb{Z}[t]$ with the palindromic cyclotomic factor $\Phi_7(t) = \sum_{j=0}^6 t^j$:*
     $$\boxed{\;P_{D_A}(t) \;=\; \Phi_7(t)\,(t^3 - t^2 + 1)\,(t^7 - t^4 + 1), \qquad P_{D_B}(t) \;=\; \Phi_7(t)\,(t^3 - t^2 + 1)\,\underbrace{(t^7 - t^3 + 1)}_{t^7 G(t^{-1})}.\;} \tag{4.6}$$
     *Consequently, $P_{D_A}(t)P_{D_A}(t^{-1}) \equiv P_{D_B}(t)P_{D_B}(t^{-1})$ identically, so $D_A$ and $D_B$ share:*
     - *identical loop counts $P_{N,k}$ for all $N, k$,*
     - *identical power spectrum $|m_{D_A}(\xi)|^2 \equiv |m_{D_B}(\xi)|^2$ (`diff = 2.22e-16`) AND identical tile diffraction modulus $|\widehat{\mathbf{1}_{F_A}}(\xi)| \equiv |\widehat{\mathbf{1}_{F_B}}(\xi)|$ (`diff = 5.55e-16`) for ALL $\xi \in \mathbb{R}^2$,*
     - *multiplicity-1 plane tiling ($m = 1$) and identical 56-neighbor Bandt–Wang transition matrix ($\rho = 6.70003032\dots$, exact degree-16 irreducible Perron polynomial, $\dim_H = 1.95498446\dots$).*
     *YET the planar tiles $F_A$ and $F_B$ are **NOT congruent under ANY Euclidean isometry** (no translation, rotation, or reflection maps $F_A$ to $F_B$)!*

*Proof of Non-Congruence.* By self-similarity $z = \beta^{-1}(z' + d)$ with independent $z' \sim \mu_F$ and uniform $d \in D$, the third central moment $\mathbb{E}_{\mu_F}[(z - \bar z)^3]$ satisfies $\mathbb{E}[(z - \bar z)^3] = \beta^{-3}(\mathbb{E}[(z' - \bar z)^3] + \kappa_3(D))$, hence $\mathbb{E}_{\mu_F}[(z - \bar z)^3] = \frac{\kappa_3(D)}{\beta^3 - 1}$ where $\kappa_3(D) := \frac{1}{7}\sum_{d \in D}(d - \bar d)^3$. Direct exact computation yields $\bar d_A = 7$, $\bar d_B = 8$, and
$$\kappa_3(D_A) = \frac{(-7)^3 + (-6)^3 + (-4)^3 + (-1)^3 + 4^3 + 5^3 + 9^3}{7} = \mathbf{+42}, \qquad \kappa_3(D_B) = \frac{(-8)^3 + (-7)^3 + (-3)^3 + 2^3 + 3^3 + 5^3 + 8^3}{7} = \mathbf{-30}. \tag{4.7}$$
Because the absolute value $\left|\int_F (z - \bar z)^3\, d\mu_F(z)\right| = \frac{|\kappa_3(D)|}{|\beta^3 - 1|}$ is strictly invariant under all translations ($z \mapsto z + t$), all rotations ($z \mapsto e^{i\theta} z$), and reflections ($z \mapsto \bar z$), the strict inequality $|\kappa_3(D_A)| = \mathbf{42} \neq \mathbf{30} = |\kappa_3(D_B)|$ proves unconditionally that $F_A \not\cong F_B$ under $\mathrm{Isom}(\mathbb{R}^2)$! $\blacksquare$

### 4.2 Theorem 4.2: Exact 5-Tier Inverse-Geometry Reconstruction Hierarchy

**Theorem 4.2 (Exact 5-Tier Inverse-Geometry Hierarchy & Level-1 Blindness; `[PROVED (unconditional)]` + `[NUMERICAL]` + `[NULL]`, Checks `4.1–4.2`).**
*Fix an Eisenstein lattice $E$. An observer reconstructing an unknown expanding radix tiling $(B, E, D', F')$ faces **five strictly separated observational tiers**:*

| Observational Tier | Available Data | What Is Uniquely Recovered | Provable Blind Spot (`[NULL]`) |
|---|---|---|---|
| **Tier 0** | Unlabeled loop counts $\{P_{N,k}\}$ | Norm $N(\beta)$ and $|\operatorname{tr}(B)|$ | Ambiguous up to $\beta \leftrightarrow \bar\beta$ and $C_6$ rotation; completely blind to $D'$ |
| **Tier 1** | Labeled counts $P_{N,k}$ + entire algebra $\{U, S, E_j, \Pi_m\}$ on $L^2(\Sigma_\beta)$ | Oriented base $B$ ($\beta$ in frame) via 3 counts $(P_{N,0}, P_{N,1}, P_{N,3})$ (Thm. 1.1) | **100% blind** to $D'$, $m(F')$, $\mathcal{N}(F')$, $\dim_H(\partial F')$ (Thms. 1.3, 2.2, 3.1) |
| **Tier 1.5** | Tier 1 + **level-1** mask $m_{D'}(\xi)$ on $(B^\top)^{-1}\mathbb{Z}^2/\mathbb{Z}^2$ | Certifies $D'$ is a CRS mod $\beta E$ | **Still 100% blind** to all coset-preserving perturbations: $m_{D'}(\xi) \equiv \delta_{\xi, 0}$ (`err = 5.08e-17`, Check `4.1`)! |
| **Tier 2A** | Tier 1 + **modulus-only** diffraction $|m_{D'}(\xi)|^2$ on $(B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2$ ($7^k > 4\operatorname{diam}(D')^2$) | Exact difference multiset $\Delta(D')$, exact $M_{\mathcal{N}}$, exact $m(F')$, exact $\dim_H(\partial F')$ (Thm. 4.1) | **Blind to Patterson twins & congruence:** cannot distinguish $D_A$ vs. $D_B$ (Eq. 4.5, $|\kappa_3| = 42 \neq 30$) or $D'$ vs. $-D'$! |
| **Tier 2B $\to$ Tier 3** | Tier 1 + **complex phase** $m_{D'}(\xi)$ on $(B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2$ ($k \ge 2$, $7^k > 4 R_{D'}^2$), OR Cuntz–Weyl branch correlations $\langle \psi_0, W_\xi V_d^{(D')}\psi_0\rangle$, OR one-scale tile-FT ratio $\widehat{\mu_{F'}}(B^\top\eta)/\widehat{\mu_{F'}}(\eta)$ | **Verbatim $D' \subset E$** (zero translation or Patterson ambiguity!) $\implies$ deterministic Bandt–Wang & Markov reconstruction of **$(B, E, D', m(F'), \mathcal{N}(F'), \dim_H(\partial F'))$**! | **None** (100% complete reconstruction; Check `4.1` certifies `9` atlas sets verbatim at $k=3$, `err = 1.11e-15`) |

*Proof of Level-1 Blindness & Tier 2B Verbatim Recovery.*
1. *(Level-1 Blindness):* If $\xi \in (B^\top)^{-1}\mathbb{Z}^2$, then $B^\top\xi \in \mathbb{Z}^2$, so $e^{-2\pi i \langle d + Bc_d, \xi\rangle} = e^{-2\pi i \langle d, \xi\rangle} e^{-2\pi i \langle c_d, B^\top\xi\rangle} = e^{-2\pi i \langle d, \xi\rangle}$. Thus $m_{D'}(\xi) = m_{D_0}(\xi) = \delta_{\xi \in \mathbb{Z}^2}$ for *every* CRS $D'$ mod $\beta E$.
2. *(Exact Finite-Group Fourier Inversion at Level $k \ge 2$):* On the finite group $R_k = E/\beta^k E$ (order $7^k$) with Pontryagin dual $\widehat{R_k} \cong (B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2$, $7 m_{D'}(\xi) = \sum_{x \in R_k} \mathbf{1}_{D' \bmod \beta^k}(x)\, e^{-2\pi i \langle x, \xi\rangle}$. By finite Fourier inversion,
   $$\boxed{\;\mathbf{1}_{D' \bmod \beta^k}(x) \;=\; \frac{7}{7^k}\sum_{\xi \in (B^\top)^{-k}\mathbb{Z}^2/\mathbb{Z}^2} m_{D'}(\xi)\, e^{2\pi i \langle x, \xi\rangle} \qquad (\forall\, x \in R_k).\;} \tag{4.8}$$
   Whenever every $d \in D'$ lies strictly inside the open Voronoi cell of $\beta^k E$ (sufficient condition: $N(d) < \frac{7^k}{4}$, e.g. $N(d) \le 85$ at $k = 3$), lifting each recovered coset $x \in R_k$ to its unique minimal-norm representative in $E$ recovers $D' \subset E$ **verbatim** (including exact translation and breaking both central-inversion and Patterson homometric ambiguities; Check `4.1`: `max_err = 1.11e-15` across 9 perturbations, and `max_phase_diff = 0.729` separating $D_A$ vs. $D_B$ in Check `4.2`). Once $(B, D')$ is known, Theorem 2.1 deterministically reconstructs $m(F')$, $\mathcal{N}(F')$, $M_{\mathcal{N}}$, and $\dim_H(\partial F')$. $\blacksquare$

---

## 5. Cross-Links to the Master Program & Roadmap for `Paper38` Lean Formalization

### 5.1 Integration Across `Paper29`, `Paper32`, and `Paper35`

| Prior Monograph | Exact Interface with Present Results |
|---|---|
| **[`Paper35`](file:///D:/Math/operator_theory/theorems/radix_tiling_solenoid_gosper_e8_cuntz_weyl_5d.md)** (Gosper Cuntz $\mathcal{O}_7$–Weyl FFT & $C_6$ Neighbor Out-Degree `3`) | Exact unit-rotation equivalence $\beta_{\mathrm{P35}} = (1+\omega)(3+\omega) = 2+3\omega$ generating the same prime ideal $(\beta)$ above $7$. Our `S1_u3` twin ($1 \mapsto 1 - \beta$) shows that `Paper35`'s uniform out-degree `3` on the 6 hexagonal neighbors is fragile: a single coset-preserving digit shift keeps all 6 neighbors intact while jumping $\rho$ from $3$ to $3.205569$. Meanwhile, `Paper35`'s Cuntz $\mathcal{O}_7$–Weyl FFT on $R_k = E/\beta^k E$ is **precisely** the Tier 2B inverse-geometry engine (Eq. 4.8) that pierces both the Isospectral Wall and the Patterson Wall! |
| **[`Paper32`](file:///D:/Math/operator_theory/theorems/golden_pentagon_shimura_cerednik_drinfeld_5d.md) & [`adic_positional_operator_algebra_5d.md`](file:///D:/Math/operator_theory/theorems/adic_positional_operator_algebra_5d.md)** (Positional Cuntz Relations & Carry Calculus) | Theorem 3.1 proves that the purely additive solenoid algebra $\{U, S, E_j, \Pi_m\}$ is digit-blind, pinpointing the **positional Cuntz $\mathcal{O}_N$ isometries $V_d^{(D')}$** (and their carry-encoding Weyl intertwining $U_s V_a = V_{D(a+s)} U_{T(a+s)}$) as the *exact* algebraic carrier of tile geometry and digit perturbations. |
| **`Paper29`** (Fractal Continuous Dimension & Spectral Scaling) | Table 2.1 produces an explicit, isospectral family of multiplicity-1 planar tilers at fixed scaling factor $\sqrt{7}$ spanning a dense algebraic ladder of exact Hausdorff boundary dimensions $\dim_H(\partial F') \in [1.129150, 1.954984]$, including exact integer Perron roots $\rho \in \{3, 4, 5\}$ and the golden-ratio boundary $\rho = \frac{5+\sqrt{5}}{2}$, all with identical solenoid spectral/loop invariants $P_{N,k}$. |

### 5.2 Ready-to-Formalize Theorem Blueprint for Future `Paper38` (Lean 4) `[OPEN]`

The following four purely algebraic/combinatorial theorems from this monograph require **zero** measure-theoretic or analytic boilerplate and are immediately ready for zero-`sorry` Lean 4 formalization in a future `Paper38`:
1. **`EisensteinC6DFT` (Theorem 1.1):** Exact integer identities for $P_{N,k} = N(\beta^N - \rho^k)$ on $\mathbb{Z}[\omega]$, the 6-point DFT vanishing modes $m \in \{2,3,4\}$, the $\pm 3$ determinant formula for all 12 non-antipodal twist pairs $(k_1, k_2)$, and the Gaussian $C_4$ analogue ($\det = \pm 2$, vanishing mode $m = 2$).
2. **`CAOACommutatorAlgebra` (Theorem 3.1):** Exact indicator-projection algebra on $\widehat{\Sigma}_\beta = \mathbb{Z}[\omega][1/\beta]$ proving $E_j E_k = E_{\min(j,k)}$, $U E_j U^{-1} = E_{j-1}$, $[E_j, U]U^{-1} = D_j$, $[S, E_j] = 0$, and freeness of every nonzero $C_6$-orbit on $\mathbb{Q}^2$ (certifying non-emptiness of all six sectors $\Pi_m D_j$).
3. **`PattersonCyclotomicIdentity` (Theorem 4.1):** Exact `ring` / `decide` proof in $\mathbb{Z}[t]$ that $P_{D_A}(t) = \Phi_7(t)(t^3 - t^2 + 1)(t^7 - t^4 + 1)$ and $P_{D_B}(t) = \Phi_7(t)(t^3 - t^2 + 1)(t^7 - t^3 + 1)$ yield identical difference multisets $\Delta(D_A) = \Delta(D_B)$, are both complete residue systems mod $7$, have $\gcd = 1$, yet have distinct third central moment magnitudes $|\kappa_3(D_A)| = 42 \neq 30 = |\kappa_3(D_B)|$.
4. **`FiniteGroupMaskInversion` (Theorem 4.2):** Exact orthogonality of characters on $R_k = E/\beta^k E$ proving level-1 blindness ($m_{D'}(\xi) = \delta_{\xi, 0}$ on $(B^\top)^{-1}\mathbb{Z}^2/\mathbb{Z}^2$) and exact Fourier inversion recovery of $\mathbf{1}_{D' \bmod \beta^k}$ at $k \ge 2$.
