# Paper 17 Notation & Style Guide

**Paper 17 Title:** *Algebraic and Boolean Complexity on the 5D Master Space: Quaternionic Polya Breakdown, Shifted Laplace-Syzygy Chasms, TC^0-SAT Contraction, and the Communication-Sparsity Ceiling for 5D-MCSP*
**Companion Volumes:** Paper 12 (*Universal Function Encodings, Boolean Circuits, Iterated Combinatorial Growth, and Algebraic Complexity on the 5D Master Space*, `\cite{louderback-paper12}`), Paper 13 (`\cite{louderback-paper13}`), Paper 16 (`\cite{louderback-paper16}`).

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
  - `\code{...}` for filenames, verification scripts, Lean module names, and check identifiers.
  - `\lean{...}` strictly for verbatim public Lean 4 theorem/lemma/definition names checked 100% against `D:\Math\operator_theory\lean\Hyperops\Groups\Paper17Complexity5D.lean`.
- Theorem-plus-list hygiene: Always insert a short introductory sentence before `\begin{enumerate}` inside any theorem/proposition/lemma/corollary to prevent `amsart` overfull theorem headers.
- Strict non-overclaiming: $\mathrm{VP} \neq \mathrm{VNP}$, $\mathrm{P} \neq \mathrm{NP}$, $\mathrm{NP} \not\subseteq \mathrm{P/poly}$, and $\mathrm{NEXP} \not\subseteq \mathrm{TC}^0$ are explicitly preserved as `[OPEN]`.

## Core Symbols
- `\Mfive`: 5D elliptic master space $(s, u, r, a, b)$ (Papers 9--16).
- `P_q(X)`, `L_t(X)`: 5D Hecke $q$-determinant $\sum_{\sigma\in S_n} q^{\inv(\sigma)}\prod_i X_{i,\sigma(i)}$ and linear parity pencil $(1-t)\det_n + t\perm_n = E_n + (2t-1)O_n$ (\S 2--\S 3).
- `\gfrak_n(f)`, `\gfrak_n^{\mathrm{proj}}(f)`: exact and projective $\gl_{n^2}(\C)$ Lie-algebra stabilizers (\S 2).
- `Q_3`, `Q_3(\theta)`: Paper 8 rank-1 quaternionic phase matrix $\mathbf{1}\cdot(\bi,\bj,\bk)$ and $S^3$-geodesic half-inverse pencil (\S 2).
- `\ABP_{\mathrm{nc}}(f)`: exact minimum non-commutative ABP size via Nisan's theorem (\S 2).
- `T^{\wedge 1}`, `T^{\wedge 1, \wedge 2}`, `\Psi_f`: Landsberg--Ottaviani Koszul flattening ($9\times 9$), square bi-Koszul Young flattening ($96\times 96$), and symmetric Koszul Young flattening ($2176\times 1920$) (\S 2).
- `\Gamma_{k,\ell}^{\mathrm{hom}}(f)`, `\PSP_{k,\ell}^{\mathrm{hom}}(f)`: homogeneous and projected shifted partial derivative ranks (\S 2--\S 3).
- `\IMM_{n,d}^{(q)}`, `M_w(P_w^{(q)})`, `\relrk_w`: 5D descent-weighted Iterated Matrix Multiplication and LST non-uniform word-weight relative rank (\S 3).
- `M_{P|N}^{\mathrm{shift},1}(f)`: shift-1 row-bipartition rank governed by the All-$n$ Shifted Laplace-Syzygy Law (\S 3).
- `\Ecal_f(r)`, `I(f)`, `\Kcube(f)`, `\Kcont(f)`: 5D Bonami--Beckner heat-flow energy, total influence, discrete hypercube Hessian curvature, and continuous $[0,1]^n$ Hessian curvature (\S 4).
- `\widetilde{\Rcal}_{\tilde{\btheta}}`: Idempotent-Tail Jet Ring $\bigotimes_{j=1}^m \Z[\varepsilon_j]/(\varepsilon_j^{\tilde{\theta}_j+1}-\varepsilon_j^{\tilde{\theta}_j})$ (\S 5).
- `\phiG = (1+\sqrt{5})/2`: Golden Ratio governing both the $n=4$ bi-Koszul resonance ($\alpha^2+3\alpha+1=0$), the $\DISJ_m$ variance identity ($p_*(1-p_*)=1/9$), and the exact depth-$d$ `TC^0` crossing law $c(\lambda) < \phiG \iff \lambda > \phiG^2$ (\S 2, \S 5).
- `\size_{\DeM}(f)`, `L_{\DeM}(f)`, `D_{\mathrm{DAG}}^{\Ftwo}(f)`: 5D $s=-1$ De Morgan DAG/formula size and Paper 12 nilpotent $\Ftwo$-ABP dimension (\S 6).
- `\FiveDMCSP[s]`, `\GapMCSP[s, s']`: exact and promise gap Minimum 5D Circuit Size Problems on $N=2^n$-bit truth tables (\S 4, \S 6).
- `D_{L|R}(F)`: deterministic two-party communication complexity across bipartition $(L, R)$ (\S 6).

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec01_intro.tex`)
- `\label{sec:det-perm}` (`sections/sec02_det_perm_polya.tex`)
  - `thm:stab-collapse`, `thm:mr-hessian`, `thm:koszul-eisenstein`, `thm:strip1-polya`, `thm:quat-polya`, `thm:abp-nc`, `thm:bikoszul-n4`, `thm:gct-egow-audit`
- `\label{sec:depth4}` (`sections/sec03_depth4_laplace_lst.tex`)
  - `thm:psp-saturation`, `thm:sturmfels-depth4`, `thm:laplace-syzygy`, `thm:lst-5d-imm`, `thm:depth4-ceiling-fourwalls`
- `\label{sec:curvature-barriers}` (`sections/sec04_curvature_lucas_barriers.tex`)
  - `thm:fourier-variance`, `thm:curvature-heat-id`, `cor:curvature-dt-ac0`, `thm:lucas-maj-ac02`, `thm:natural-proofs-xray`, `thm:williams-tc0-wall`
- `\label{sec:tc0-sat}` (`sections/sec05_tc0_sat_golden.tex`)
  - `thm:spectral-disj-wall`, `thm:idempotent-jet-fft`, `thm:alg3b-dominance`, `thm:russo-literal-contraction`, `thm:alg3b-lin-tree`, `thm:golden-crossing-law`, `thm:etg-boolean-obstruction`
- `\label{sec:mcsp}` (`sections/sec06_mcsp_comm_sparsity.tex`)
  - `thm:mcsp-census`, `thm:mcsp-universal-laws`, `thm:mcsp-ac0-mag`, `thm:neciporuk-choprs`, `thm:six-paradigm-audit`, `thm:whitebox-bipolarity`, `thm:linear-ge-ceiling`, `thm:planar-comm-sparsity`
- `\label{sec:lean-ledger}` (`sections/sec07_lean_verification.tex`)
  - `thm:paper17-verification-ledger`
- `\label{sec:open-roadmap}` (`sections/sec08_open_roadmap.tex`)
  - `op:mvat1`, `op:mvat2`, `op:mvct1star`, `op:mvct2`, `op:mvct3star`
