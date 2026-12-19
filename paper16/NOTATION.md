# Paper 16 Notation & Style Guide

**Paper 16 Title:** *Unconditional Transcendence, Polylogarithm Rodrigues Engines, Modular and Elliptic 5D Peaks, and Hypergeometric Period Groups on the 5D Master Space*
**Companion Volume:** Paper 15 (*Schanuel Hierarchies, Universal Archimedean Zero-Estimate Barriers, Adelic $p$-Curvature, and the Three-World Transcendence Rosetta Stone on the 5D Master Space*, `\cite{louderback-paper15}`).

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
  - `\lean{...}` strictly for verbatim Lean 4 theorem/definition/structure names checked against `D:\Math\operator_theory\lean\Hyperops\Groups\FrontierTranscendence5D.lean` (or earlier Lean modules).
- Theorem-plus-list hygiene: Always insert a short introductory sentence before `\begin{enumerate}` inside any theorem/proposition/lemma to avoid `amsart` overfull theorem headers.

## Core Symbols
- `\Mfive`: 5D elliptic master space $(s, u, r, a, b)$ (Papers 9--15).
- `E_{p/q}(z)`, `F_{p/q,r}(u)`, `F_\rho(u)`: Mittag--Leffler functions and reparametrized Siegel $E$-functions (\S 2).
- `\Gdiff`: Picard--Vessiot differential Galois group.
- `\Li_s(z)`, `\Ti_2(z)`, `\chi_2(z)`: classical polylogarithm, inverse tangent integral (Legendre/Catalan--Lerch deformation), and Legendre chi function (\S 3).
- `\Theta`, `\Thfull`, `\Thno`, `\mu(\cdot)`: arithmetic exponent $\Theta = -\limsup \frac{1}{n}\ln|L_n| / \limsup \frac{1}{n}\ln H_n$ (irrationality when $\Theta > 1$, measure $\mu \le 1 + 1/(\Theta - 1)$).
- `\Rell(u) = 1 + 1/(1-\wp(u))`: Paper 13 elliptic rank-collapse map (\S 4).
- `A_2(\tau), B_2(\tau), C_2(\tau)`: $\Gamma_0(2)$ modular generators; `X_6, X_{10}`: Yang's Shimura curves (\S 4).
- `\Cinf`, `\pitilde`, `\expC`, `\logC`, `\zetaC(s)`, `\Li_s^{(C)}(z)`: Carlitz function-field objects over $A = \Fq[T]$ (\S 4, \S 5).
- `G` or `\GCat`: Catalan's constant $\sum_{k \ge 0} (-1)^k (2k+1)^{-2}$; `\gamma`: Euler--Mascheroni constant (\S 5, \S 6).
- `W(D_5)`, `W(E_7)`, `S_5`: Rhin--Viola / Bailey hypergeometric permutation groups (\S 5, \S 6).
- `R(q)`, `\Bico(R) = j`, `\qBJ(t)`, `\tauBJ(t)`: Rogers--Ramanujan continued fraction, degree-60 icosahedral Belyi map, and Bring--Jerrard modular periods (\S 7).
- `G(z)` (Barnes), `A`: Barnes $G$-function and Glaisher--Kinkelin constant (\S 7).
- `a_+(q)`, `L_-(q)`, `q_\Gamma^{\mathrm{hyp}}`: Strip-3 tetration boundary, period-doubling fixed point, and Paper 10 hyperbolic-nodal Gamma rank (\S 7).

## Section & Label Registry
- `\label{sec:intro}` (`sections/intro.tex`)
- `\label{sec:efunc}` (`sections/efunc_stokes_towers.tex`)
  - `thm:epq-class`, `thm:10const-efunc`, `thm:arbitrary-rank-ml`, `thm:fresnel-ext`, `thm:stokes-wall`
- `\label{sec:polylog}` (`sections/polylog_rodrigues.tex`)
  - `thm:single-rodrigues`, `thm:coprime-amgm`, `thm:li2-q7`, `thm:nonbaker-tuples`, `thm:general-s-li3`, `thm:ti2-catalan-lerch`, `thm:5d-swave-lifts`
- `\label{sec:modular}` (`sections/modular_elliptic_5d.tex`)
  - `thm:loophole-a-wall`, `thm:shimura-cs`, `thm:gamma0n-heegner9`, `thm:rell-whitney`, `thm:carlitz-polylog-jets`
- `\label{sec:hypergeom}` (`sections/hypergeom_rhin_viola.tex`)
  - `thm:rv-atlas`, `thm:nikishin-collapse`, `thm:5d-gamma-g-swave`, `thm:kappa1-measures`, `thm:carlitz-zeta-changyu`
- `\label{sec:catalan-zeta5}` (`sections/catalan_zeta5_hunt.tex`)
  - `thm:catalan-s5-restoration`, `thm:zeta5-obstructions`, `thm:vasilyev-nesterenko`
- `\label{sec:corpus}` (`sections/corpus_mining.tex`)
  - `thm:ico-sduality`, `thm:bj-periods`, `thm:barnes-g-sd`, `thm:cr-spd`, `thm:kummer-mahler-null`, `thm:weil-dual-lifts`, `thm:strip3-gamma-gems`, `thm:corpus-roadmap`
- `\label{sec:formal}` (`sections/formal_open.tex`)
  - `thm:audit-183`, `op:p16-q1`, `op:p16-q2`, `op:p16-q3`, `op:p16-q4`, `op:p16-q5`
