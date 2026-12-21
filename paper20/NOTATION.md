# Paper 20 Notation & Style Guide

**Paper 20 Title:** *Composed Recursive Integral Transforms, Ramanujan--Gauss Nested Operators, Symplectic and Painleve Nested-Operator ODEs, Infinite-Order 5D/7D Differential Series, and $\infty$-Jet Fixed-Point Manifolds*
**Series Continuity:** Extends Papers 6, 10, 13, 16, and 18 (`\cite{louderback-paper6,louderback-paper10,louderback-paper13,louderback-paper16,louderback-paper18}`).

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
  - `\code{...}` for file names, verification scripts, Lean module names, `noncomputable def` names, and check IDs.
  - `\lean{...}` strictly for verbatim Lean 4 public theorem names checked 100% verbatim against `D:\Math\operator_theory\lean\Hyperops\Groups\Paper20RecursiveCalculus5D.lean` (`75` public theorems, `0` `sorry`, `0` custom axioms).
- Theorem-plus-list hygiene: Always insert a short introductory sentence before `\begin{enumerate}` inside any theorem/proposition/lemma to avoid `amsart` overfull theorem headers.

## Core Symbols
- `\Mfive`, `\Mseven`, `\Sigtr`: 5D elliptic master space, 7D complex-dual CR master space, and 7D strictly pseudoconvex CR manifold $\Sigma_7^{\mathrm{tr}} = \Mfive^{\C} \cap S^9$.
- `\Phisuq`, `\Asuq`, `\Msuq`, `\Lsuq = (\Phisuq')^{-1}\frac{d}{dx}`, `\Esuq = \Phisuq \Lsuq`: 5D generator chart, Strip-1 addition, Strip-2 scaling, invariant Lie derivative, and Euler scaling field.
- `\Tcal_{\Phi,\Psi;c}`, `\Tsuq`, `\Tsuqtilde`: general, 5D conjugated, and 5D unconjugated composed recursive integral transforms (\S 2).
- `W_0`, `W_{-1}`, `W_1`, `W_2`, `\Ei`, `E_1`, `\gamma`, `\dGomp = e E_1(1)`, `\muR`, `\varpi`: Lambert branches, nested exponential inverses, exponential integrals, Euler--Mascheroni, Gompertz, Ramanujan--Soldner, and lemniscate constants (\S 2--\S 3, \S 6).
- `\Rcal_k`, `\Pcal`, `g_{\min}`, `V_a`, `V_{a,b}`, `V_{a;c}`, `\VRR`: Volterra--Ramanujan radical towers, $2^k$ pantograph operator, and Volterra continued fractions (\S 3).
- `\Dcal_a`, `S_{\Ai} = -\Ai'/\Ai`, `\Lcal[f] = f'/f`, `\Scal[f]`: differential continued-fraction operator, Airy radical-derivative tower, logarithmic derivative, and Schwarzian (\S 3).
- `M_s(a,b)`, `M_{(s,s')}`, `\Llan(\rho) = 4\sqrt{\rho}/(1+\sqrt{\rho})^2`, `E_{u,q}`, `\Om(E_{u,q})`: 5D power means, Gauss--Landen 2-isogeny, and elliptic-relativistic Jacobi surface (\S 3--\S 4).
- `\delta_G[f] = (G\circ f)'`, `\Ical_G^{\mathrm{MC}}`, `\Hcal`, `\omega_{G_1,G_2}`, `C_{q,E}`, `P_{\mathrm{I}}`, `P_{\mathrm{II}}`: Maurer--Cartan calculus, period-2 symplectic Hamiltonians, relativistic quadric-intersection curve, and Painleve I/II towers (\S 4).
- `\Ocal_c^{(s,u,q)}`, `\sigma(\zeta)`, `\tauB(\sigma)`, `\Bcal^{(s,u,q)}`, `\SSD^{(s,u,q)}`, `\sigSD`, `\Hcal_\tau^{(s,u,q)}`, `\qnome`, `\Jcal_a^{(s,u,q)}`, `\Ecal_{\alpha,a}^{(s,u,q)}`: infinite-order 5D differential series, Borel type, Borel--Laplace, Sophomore's Dream, heat-flow, Jacobi nome, Bessel-$I_0$, and Mittag--Leffler operators (\S 5).
- `\Jinf(\Mfive)`, `\Jcal_{s,u,q}`, `f_{s,u,q;\lambda}`, `{}^C \Lsuq^\alpha`, `E_\alpha(\lambda \Phisuq^\alpha)`, `u_k = (k+1)^{k+1}/k^k`, `\DC`, `\JmC`: infinite-jet bundle, shift operator, 4-parameter and 5-parameter 5D fixed-point manifolds, quantized staircase, and complex Weil jet algebras (\S 6).

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec01_intro.tex`)
- `\label{sec:composed}` (`sections/sec02_composed_recursive_integrals.tex`)
  - `lem:autonomous-quadrature`, `thm:exp-integral-tower`, `thm:log-integral-tower`, `thm:power-radical-trichotomy`, `thm:alternating-2step`, `thm:5d-conjugated-strip2`, `thm:5d-unconjugated-atlas`, `thm:commutativity-rigidity`, `thm:composed-transcendence`
- `\label{sec:ramanujan}` (`sections/sec03_ramanujan_gauss_nested.tex`)
  - `thm:volterra-ramanujan-towers`, `thm:volterra-cf-atlas`, `thm:exp-3phase-gudermannian`, `thm:dcf-lambert-gevrey`, `thm:borel-airy-resurgence`, `thm:logderiv-schwarzian`, `thm:gauss-agm-powermeans`, `thm:euq-landen-cm`
- `\label{sec:painleve}` (`sections/sec04_nested_operator_odes_painleve.tex`)
  - `thm:kperiodic-mc-equiv`, `thm:period2-symplectic`, `thm:k3-trichotomy-lyapunov`, `thm:riccati-weierstrass`, `thm:painleve-i-ii-volterra`, `thm:painleve-surprise`, `thm:constrA-period2`, `thm:rel-s2-lorentz-elliptic`, `thm:euq-period2-elem`, `thm:darboux-liouville-nonint`
- `\label{sec:inforder}` (`sections/sec05_infinite_order_diff_series.tex`)
  - `thm:5d-symbol-flow`, `thm:7d-dual-telescoping`, `thm:5d-borel-laplace`, `thm:sophomore-dream-op`, `thm:5d-heat-modular`, `thm:5d-bessel-mittagleffler`, `thm:inforder-odes`, `thm:paper10-tripartite`
- `\label{sec:infjet}` (`sections/sec06_infinite_jet_attractors.tex`)
  - `thm:dinf-4regime`, `thm:5d-4param-manifold`, `thm:5d-mittagleffler-staircase`, `thm:infjet-shift`, `thm:7d-weil-jordan`, `thm:6slice-transcendence`
- `\label{sec:verification}` (`sections/sec07_lean_verification.tex`)
  - `thm:paper20-lean-certificate`, `thm:paper20-python-certificate`
- `\label{sec:open}` (`sections/sec08_open_problems.tex`)
  - `op:p20-ei-gompertz-vrr`, `op:p20-sd-roots`, `op:p20-period2-genus-painleve`, `op:p20-power-mean-stokes`, `op:p20-7d-cr-elliptic-sd`, `op:p20-frac-wn-jet`
