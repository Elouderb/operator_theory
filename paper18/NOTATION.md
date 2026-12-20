# Paper 18 Notation & Style Guide

**Paper 18 Title:** *Relativistic 2D $(s, r)$ Transcendence Forcing, Non-Archimedean Three-World Ceilings, the Infinite $W_n$ Super-Root Hierarchy, and $k$-Fold Catalan--Euler--Mascheroni Tensors on the 5D Master Space*
**Series Continuity:** Extends Papers 5, 9, 13, 14, 15, and 16 (`\cite{louderback-paper5,louderback-paper9,louderback-paper13,louderback-paper14,louderback-paper15,louderback-paper16}`).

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
  - `\code{...}` for file names, verification scripts, Lean module names, and check IDs.
  - `\lean{...}` strictly for verbatim Lean 4 theorem/definition names checked against `D:\Math\operator_theory\lean\Hyperops\Groups\Paper18Transcendence5D.lean` (`76` public theorems) and `D:\Math\operator_theory\lean\Hyperops\Groups\Paper18AnalyticAndWn5D.lean` (`82` public theorems).
- Theorem-plus-list hygiene: Always insert a short introductory sentence before `\begin{enumerate}` inside any theorem/proposition/lemma to avoid `amsart` overfull theorem headers.

## Core Symbols
- `\Mfive`: 5D elliptic master space $(s, u, r, a, b)$.
- `\Phi_{s,q}^{\mathrm{BC}}`, `A_{s,q}^{\mathrm{BC}}`, `M_{s,q}^{\mathrm{BC}}`, `T_{s,q}^{(m)}`: Box--Cox ($\gamma = 0$) curvature-$s$ Strip-1, Strip-2, and Strip-3 operations (\S 2).
- `R_x = \sqrt{(1-q) + q x^2}`, `\lambda_q(x)`, `v_q(x)`, `B_q(x) \in \SO^+(1,1)`: relativistic $s = -2$ Lorentz coordinates (\S 2).
- `\Galg`, `\Galgbar`, `\Gtr`: infinite 2D algebraic and transcendental $(s, q)$-plane grids (\S 2).
- `N_{\mathrm{int}}^{(1)}`, `N_{\mathrm{int}}^{(2,\mathrm{can})}`, `N_{\mathrm{full}}^{\mathrm{ell}}`: interior and global algebraic-hit counts (\S 2--\S 4).
- `\mathbb{S}_\lambda(V_D)`, `\SSYT(\lambda, \{0,\dots,N-1\})`, `\Thmax(\alpha,\beta,\delta,\dtr)`: Schur functors, semi-standard Young tableaux, and compressed-jet barrier (\S 3).
- `\Gamma_3(z)`, `\Bico(R) = H(R)^3/f(R)^5`, `S_\pm = \int_0^1 x^{\mp x}\,dx`: Barnes triple gamma, Klein degree-60 Belyi map, and Sophomore's Dream (\S 3).
- `\Nstr(f, \delta)`, `D_\infty(\logC)`, `\Ehat(\Cp)`, `\log_{\Ehat}`: Strassmann Newton-polygon degree, Carlitz disk, and $p$-adic elliptic formal groups (\S 4).
- `N_n(t)`, `W_n = N_n^{-1}`, `\sroot_{n+1} = \exp \circ W_n \circ \ln`, `\Ecal(W_1, \dots, W_n)`: nested exponential tower, super-root inverses, and elementary-extension hierarchy (\S 5).
- `\gamma`, `\delta = e E_1(1)`, `\Ein(z)`, `\Lambda / \Lambda_0`, `Q_2(\Lambda / \Lambda_0)`: Euler--Mascheroni constant, Gompertz constant, entire exponential integral, and quotient-lattice Gram matrix (\S 5--\S 6).
- `G` / `\GCat`, `\beta(m) = L(m, \chi_{-4})`, `K_{3,\mathrm{wt2}}^{(G)}`, `K_{k,\mathrm{half}}^{(G)}`, `\widetilde{K}_{k,\mathrm{half}}^{(G)}`, `\omegaSC(\rho)`, `\beta_2(m)`: Catalan's constant, Dirichlet beta values, coupled $k$-fold kernels, Super-Catalan odd-prime savings, and $2$-adic Euler--Mahler beta constants (\S 7).
- `\Thraw`, `\Thcan`, `\lambda_{\mathrm{eff}}`: raw vs. normalization-invariant height-decay metrics (\S 7).

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec01_intro.tex`)
- `\label{sec:s-axis}` (`sections/sec02_s_axis_relativistic.tex`)
  - `thm:s-axis-forcing`, `thm:s2-lorentz`, `thm:s2-strip2-strip3`, `thm:2d-collapse`, `thm:kl-jacobian-sigmoid`, `thm:2d-miracles-sixexp`, `thm:s2-effective-bounds`
- `\label{sec:strip-tensor}` (`sections/sec03_strip_curves_tensor.tex`)
  - `lem:strip1-curvature`, `thm:strip1-4case-signed`, `thm:strip2-dual`, `thm:strip12-miracles-kappa1`, `thm:padic-elliptic-tier2`, `thm:barnes-gamma3`, `thm:klein-belyi-measures`, `thm:sophomore-pade-wall`, `thm:ssyt-schur-conservation`, `thm:compressed-jet-pde`
- `\label{sec:nonarch}` (`sections/sec04_nonarchimedean_ceilings.tex`)
  - `thm:arch-elliptic-2`, `lem:padic-double-collinearity`, `thm:padic-unramified-3`, `thm:padic-ramified-5`, `thm:carlitz-max3q`, `prop:carlitz-obstructions`, `thm:padic-elliptic-ceiling`, `thm:four-world-master`
- `\label{sec:wn-hierarchy}` (`sections/sec05_wn_superroot_hierarchy.tex`)
  - `thm:w1-w2-integrals`, `thm:wn-lagrange-padic-radius`, `thm:wn-exact-order`, `lem:ufd-exclusion`, `thm:wn-strict-hierarchy`, `thm:wn-numeric-sroot3`, `thm:wn-gamma-v-wall`
- `\label{sec:gamma-borel}` (`sections/sec06_euler_gamma_borel.tex`)
  - `thm:tensor-additivity-dichotomy`, `thm:radon-2d-zeta2`, `thm:gamma-radon-7645`, `thm:quotient-det-conservation`, `thm:gamma-lcm-symmetry-wall`, `thm:ein-infinite-rank`, `thm:gompertz-rank5-swave`
- `\label{sec:catalan-kfold}` (`sections/sec07_catalan_kfold_snf.tex`)
  - `thm:catalan-3fold-span-v20`, `thm:catalan-odd-snf-1133`, `thm:catalan-supercatalan-whipple`, `thm:normalization-inflation`, `thm:euler-mahler-corank1`, `thm:catalan-k13-k14-k15`
- `\label{sec:verification}` (`sections/sec08_lean_verification.tex`)
  - `thm:paper18-lean-certificate`, `thm:paper18-python-certificate`
- `\label{sec:open}` (`sections/sec09_open_problems.tex`)
  - `op:p18-ramified-carlitz-elliptic`, `op:p18-s-axis-3hits`, `op:p18-wn-numeric`, `op:p18-gamma-kernel`, `op:p18-catalan-5beta`, `op:p18-subrank-pipi`
