# Paper 19 Notation & Style Guide

**Paper 19 Title:** *Collatz Carry Cascades, Multi-Cut 5D-MCSP Collapse, Correlated TC^0-SAT, Quaternionic 3D and Octonionic 7D Relativity, and Generalized Two-Term Transcendence Miracles on the 5D Master Space*
**Companion Volumes:** Paper 8 (`\cite{louderback-paper8}`), Paper 12 (`\cite{louderback-paper12}`), Paper 16 (`\cite{louderback-paper16}`), Paper 17 (`\cite{louderback-paper17}`), Paper 18 (`\cite{louderback-paper18}`).

## House Style & Constraints
- Document class: `\documentclass[10pt]{amsart}`, strictly 7-bit ASCII across all `.tex`, `.bib`, and `.md` files.
- Epistemic provenance tags (via `\ep{...}`):
  - `[PROVED (unconditional)]`
  - `[PROVED (conditional)]`
  - `[PROVED (computer-assisted)]`
  - `[CITED]`
  - `[NUMERICAL]`
  - `[NULL]`
  - `[OPEN]`
- Code vs. Lean macros:
  - `\code{...}` for filenames, verification scripts, and Lean module names (escape underscores as `\_`).
  - `\lean{...}` strictly for verbatim public Lean 4 theorem/lemma identifiers checked 100% against `D:\Math\operator_theory\lean\Hyperops\Groups\Paper19DynamicsRelativity5D.lean` (93 public theorems, 0 `sorry`, 0 custom axioms; uses `\DeclareUrlCommand` so underscores are verbatim).
- Theorem-plus-list hygiene: Always insert a short introductory sentence before `\begin{enumerate}` inside any theorem/proposition/lemma/corollary to prevent `amsart` overfull theorem headers.
- Strict non-overclaiming: Collatz Conjecture, Langton's Ant Highway Conjecture, $\mathrm{P} \neq \mathrm{NP}$, $\mathrm{NP} \not\subseteq \mathrm{P/poly}$, $\mathrm{NEXP} \not\subseteq \mathrm{TC}^0$, unconditional forward Collatz $b_k \notin \mathrm{AC}^0$, $G \notin \mathbb{Q}$, $\gamma \notin \mathbb{Q}$, and $\pi^\pi \notin \overline{\mathbb{Q}}$ are explicitly preserved as `[OPEN]`.

## Core Symbols
- `\Mfive`: 5D elliptic master space $(s, u, r, a, b)$ (Papers 9--18).
- `\Life`, `K_r^{(m)}(k)`, `\Kcube`, `\Kcont`, `\Hspec`: Conway's Game of Life local rule, binary Krawtchouk polynomials, 5D Boolean cube and continuous curvatures, Walsh--Hadamard spectral entropy (\S 2).
- `L_{\mathrm{ant}}`, `\Jcal`, `\chi_{\mathrm{bip}}`: Langton's Ant update, Birkhoff involution, and conserved bipartite parity charge (\S 2).
- `T`, `Q_k`, `b_k`, `\Phi`, `T_{p,c}`, `\Delta_r(a, \epsilon)`, `C_s`: Accelerated Terras Collatz map, $k$-step parity vector and $k$-th parity bit, $2$-adic isometry, generalized $(px+c)/2$ map, coset-shift disagreement rate, and $s$-step sibling coalescing set (\S 2).
- `R_{184}^T`: $T$-step Rule 184 traffic-flow cellular automaton (\S 2).
- `D_k^{\mathrm{NIH}}`, `D_k^{\mathrm{NIH\text{-}SMP}}`, `D_k^{\mathrm{NOF\text{-}SMP}}`: $k$-party Number-in-Hand (interactive and simultaneous) and Number-on-Forehead communication complexity (\S 3).
- `K(F)`, `G_n = B_n \times \Z/2\Z`, `E_\oplus(A)`: Khrapchenko measure, hyperoctahedral-complement symmetry group, and 4-tuple XOR additive energy (\S 3).
- `R_{\setminus i^*}(S)`, `\phiG = (1+\sqrt{5})/2`, `c(\lambda) = \lambda/(\lambda-1)`, `\varepsilon_d(\lambda)`, `\lambda_{\mathrm{crit}}^{\mathrm{CT}}(d)`: second-largest live margin, Golden Ratio, wire-contraction shrinkage factor, depth-$d$ excess exponent, and Chen--Tell finite-depth crossing threshold (\S 4).
- `\rho_p^{(-)}`, `\rho_p^{(+)}`, `\Var^{(-)}`, `\Var^{(+)}`: anti-correlated and positively-correlated matched-pair restrictions and hypergeometric variances (\S 4).
- `\Ccal_q`, `\pi_{\mathrm{NSW}}(n)`, `E_{u,q}`, `\rho = u(1-q)/q`, `j(E_{u,q})`: 5-regime signed-$q$ conic group, Pell--NSW Pisano period, elliptic-relativistic Jacobi quartic surface, cross-ratio modulus, and $j$-invariant (\S 5).
- `\Hcal_q^3`, `\oplus_{-2,q}`, `\gyr[\ba,\bb]`, `\widetilde{U}_q(\ba,\bb)`, `\omega_{\mathrm{TW}}`, `\Lcal_q(\Q)`, `\Lcal_{1/2}(\Z)`: 3D relativistic hyperboloid/3-sphere, Einstein--Ungar gyrogroup addition, Thomas--Wigner gyroautomorphism, spinor quaternion, precession angle, and rational/integral boost lattices (\S 6).
- `\Obb`, `\gyr_7`, `\Delta_{\mathrm{gyro}}`, `[\ba,\bb,\bc]_{\Obb}`: Cayley--Dickson octonions, 7D $G_2$-equivariant gyroautomorphism, 3-boost gyro-defect, and octonionic associator (\S 6).
- `\Om = W_1(1)`, `a_c`, `y_{\mathrm{fold}}`, `K_2^{\mathrm{LC}}`: Omega constant, positive-coupling constant $\ln a_c = c a_c$, Canonical Strip-2 pinned fold, and Log-Chart Strip-2 phase invariant (\S 7).
- `G_C(w)`, `D_\infty(\logC)`, `\Ehat(\Cp)`: Carlitz zero series, convergence disk, and $p$-adic elliptic formal group (\S 7).

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec01_intro.tex`)
- `\label{sec:collatz-ca}` (`sections/sec02_collatz_ca_fractran.tex`)
  - `thm:life9-krawtchouk`, `thm:eca-hierarchy`, `thm:langton-ant`, `thm:collatz-triangular-top`, `thm:collatz-mahler`, `thm:lie-fastforward-obstruction`, `thm:collatz-circuit-complexity`, `thm:collatz-forward-conjugacy-coset`, `thm:collatz-coalescence-barrier`, `thm:gen-tpc-trichotomy`, `thm:fractran-algebra`, `thm:rule184-tropical`
- `\label{sec:multicut-mcsp}` (`sections/sec03_multicut_mcsp.tex`)
  - `thm:kparty-nih-halving`, `thm:nof-3bit-collapse`, `thm:cut-dichotomy-kraft`, `thm:valiant-depth-gap`, `thm:genus-kplanar-bounds`, `thm:harper-khrapchenko`, `thm:obdd-tight-sandwich`, `thm:mvct3-four-separations`, `thm:mvct3-double-star`
- `\label{sec:tc0-sat}` (`sections/sec04_correlated_tc0_sat.tex`)
  - `lem:second-largest-margin`, `thm:geometric-contraction`, `thm:powerlaw-golden`, `thm:biased-hub-contraction`, `thm:depthd-cascade`, `thm:depthd-chentell-metallic`, `thm:berry-esseen-bottleneck`, `thm:paired-cancellation-monotone`, `thm:lowrank-nullspace-dp`, `thm:sign-rank-dichotomy`
- `\label{sec:conic-elliptic}` (`sections/sec05_conic_elliptic_forcing.tex`)
  - `thm:five-regime-conic`, `thm:padic-pisano-mahler`, `thm:elliptic-euq-invariants`, `thm:elliptic-cm-trichotomy`
- `\label{sec:quat-oct-relativity}` (`sections/sec06_quaternionic_octonionic_relativity.tex`)
  - `thm:quat-3d-gyrogroup`, `thm:signed-q-3d-gauss-bonnet`, `thm:strip2-3d-lattice`, `thm:oct-7d-g2`, `thm:oct-orthogonal-decoupling`, `thm:tw-niven-transcendence`, `thm:tw-effective-bw`
- `\label{sec:miracles-nonarch}` (`sections/sec07_miracles_effective_nonarch.tex`)
  - `lem:ray-coupled-deriv`, `thm:affine-2term-miracles`, `thm:cross-slice-elliptic-miracles`, `thm:tightened-hp-kappa1`, `thm:s2-quartic-pullback`, `thm:eb-pinned-fold`, `thm:ramified-cp-fermat-galois`, `thm:carlitz-three-shape-deg2`, `thm:carlitz-weierstrass-barrier`, `thm:padic-elliptic-shatter`
- `\label{sec:lean-ledger}` (`sections/sec08_lean_verification.tex`)
  - `thm:paper19-lean-certificate`, `thm:paper19-python-certificate`
- `\label{sec:open-roadmap}` (`sections/sec09_open_roadmap.tex`)
  - `op:collatz-forward-ac0`, `op:mvct1-star`, `op:mvct3-double-star`, `op:integral-tw-pi2`, `op:ramified-cp-sliver`, `op:carlitz-high-deg`
