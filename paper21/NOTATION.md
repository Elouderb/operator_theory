# Paper 21 Notation & Style Guide

**Paper 21 Title:** *Operator-First Number Systems, Minimal-Prior Complex Forcing, Indeterminance-Graded Hyperfields, the Ax-Free $W_n$ Super-Root Liouvillian Hierarchy, and the Four-World Algebraic-Hit Ceiling Dichotomy*
**Series Continuity:** Extends Papers 1, 4, 5, 9, 14, 15, 16, 18, 19, and 20 (`\cite{louderback-paper1,louderback-paper4,louderback-paper5,louderback-paper9,louderback-paper14,louderback-paper15,louderback-paper16,louderback-paper18,louderback-paper19,louderback-paper20}`).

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
  - `\lean{...}` strictly for verbatim Lean 4 public theorem names checked against `D:\Math\operator_theory\lean\Hyperops\Groups\Paper21OperatorSetAndTier15D.lean` (`85` public theorems, `0` `sorry`, `0` custom axioms).
- Theorem-plus-list hygiene: Always insert a short introductory sentence before `\begin{enumerate}` inside any theorem/proposition/lemma to avoid `amsart` overfull theorem headers.

## Core Symbols
- `\Mfive`: 5D elliptic master space $(s, u, r, a, b)$.
- `\Cl(\Scal; \Fcal)`: finitary partial-operator closure hull (\S 2).
- `\Qrad`, `\Qbar`, `\CF`, `\EL`, `\EL_n = \EL(W_1, \dots, W_n)`: radical, algebraic, explicit closed-form, elementary, and Rank-4 super-root numeric fields (\S 2).
- `\xBJ`: unique real root of Bring--Jerrard $x^5 - x - 1 = 0$ (\S 2).
- `\Pcal`, `\Pexp`, `\Lliou`, `\Ppfaff`, `\Dalg`: Kontsevich--Zagier periods, exponential periods, Liouvillian, Pfaffian, and differentially-algebraic closures (\S 2).
- `\Ccal_{-1}`, `\odot_{-1}`, `\zeta_{-1}`, `I_{\mathrm{conic}} = (1,-1)`, `\Lambda_{\mathrm{even}}`: spherical $s=-2, q=-1$ Strip-1 conic field isomorphic to $\Q(i)$ (\S 3).
- `q_* = e/(e-1)`, `y_{\max}(q)`: super-unit Construction A complex-forcing threshold (\S 3).
- `\Kbb_{1,q}`, `\Kbb_{1,\Q}^{\mathrm{fr}}`, `\Kbb_{1,q}^{(1)}`: rational-rank field collapse vs. pure Strip-1 infinite antichain (\S 3).
- `\Bcal(\Ocal; \bz)`, `F_{k_1,k_2}`, `F^{(n)}_{\bk}`: multivalued branch sets and $\Z^n$ recursive contraction operators (\S 4).
- `\Thyp`, `\Kbb`, `\boxplus_{\Tbb}`, `\boxplus_{\mathrm{Deq}}`: Viro tropical hyperfield, Krasner hyperfield, and Paper 4 Maslov dequantization (\S 4).
- `\Lambda_{s,u,r}`, `\Thmax(m, \dtr, \delta; r)`, `\Ical(z) = (\beta_{\mathrm{br}}, \eta_{\mathrm{an}}, \delta_{\mathrm{Sch}})`: logarithmic condition number, Paper 15 universal zero-estimate barrier, and tripartite indeterminance vector (\S 4).
- `\Tclass`, `\SfourE`, `\Mcal_{e^e}`, `\Mcal_{W_2}`: Paper 14 classical theory, Strong Four Exponentials, and new height-2 flipping models (\S 4).
- `N_n(t)`, `W_n`, `\sroot_{n+1}`, `E_j`, `R_j`, `V_1, \dots, V_m`, `\Lcal(W_1)`: nested exponential tower, Ax-free commuting-symmetry derivations, and interleaved Liouvillian $W_1$-class (\S 5).
- `D_p`, `\Acal(D_p)`, `\Mcal_p(D_p)`: $p$-adic convergence disk $|x|_p < p^{-1/(p-1)}$ and meromorphic differential field (\S 5).
- `\Ehat(\Cp)`, `\log_{\Ehat}`, `G_{\Ehat}`, `\Nstr`, `D_\infty(\logC)`: $p$-adic elliptic formal groups, Strassmann degree, and Carlitz disk (\S 6).

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec01_intro.tex`)
- `\label{sec:operator-first}` (`sections/sec02_operator_first.tex`)
  - `def:op-closure`, `thm:classical-op-first`, `thm:countability-ostrowski`, `thm:all-n-numeric-tower`, `thm:six-slice-atlas`, `thm:higher-analytic-periods`
- `\label{sec:minimal-complex}` (`sections/sec03_minimal_complex_forcing.tex`)
  - `thm:conic-Qi-iso`, `thm:constA-complex-forcing`, `thm:asymmetric-forcing`, `thm:universal-rational-collapse`, `thm:ax-trace-independence`, `thm:strip1-antichain`, `thm:disjointness-transc-escape`
- `\label{sec:hyperfields}` (`sections/sec04_hyperfields_fracture.tex`)
  - `thm:rank3-three-regime`, `thm:wn-zn-branch-tree`, `thm:maslov-viro-deq`, `thm:sensitivity-laws`, `thm:paper15-barrier-bridge`, `thm:fracture-rank3-models`, `thm:16-constant-atlas`
- `\label{sec:wn-tier1}` (`sections/sec05_tier1_wn_hierarchy.tex`)
  - `lem:commuting-symmetries`, `def:liouvillian-w-tower`, `thm:interleaved-LW1`, `thm:liouvillian-closure-En`, `lem:wk-liouville-descent`, `thm:universal-nonintegrability`, `thm:sharp-integration-dichotomy`, `thm:padic-wn-transfer`
- `\label{sec:four-world-tier1}` (`sections/sec06_tier1_four_world_ceilings.tex`)
  - `prop:rank2-splitting-gm`, `thm:elliptic-p5-p11-sharp5`, `thm:elliptic-p7-six-hit`, `thm:carlitz-ell0-c2`, `thm:carlitz-deg3-q7-q8`, `thm:multicomp-qp-projection`
- `\label{sec:verification}` (`sections/sec07_lean_verification.tex`)
  - `thm:paper21-lean-certificate`, `thm:paper21-python-certificate`
- `\label{sec:open}` (`sections/sec08_open_problems.tex`)
  - `op:p21-interleaved-LW12`, `op:p21-numeric-wn`, `op:p21-elliptic-N7`, `op:p21-carlitz-d4`, `op:p21-ramified-m0`, `op:p21-periods-height2`
