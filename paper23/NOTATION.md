# Paper 23 (Tier-1 Capstone B) Notation & Style Guide

**Title:** *The Eight-Step Arithmetic-Ceiling Ladder: Consecutive Algebraic-Hit Dichotomies Across Archimedean, Cyclotomic, Function-Field, Elliptic, and Curved $p$-Adic Worlds*
**Author:** Ethan Louderback (December 2026)
**Design Goal:** Standalone, self-contained journal-grade manuscript readable cover-to-cover by an external arithmetic geometer or $p$-adic analyst with zero prior exposure to Papers 1--22.

## House Style & Build Rules
- Document class: `\documentclass[10pt]{amsart}`, strictly 7-bit ASCII across all `.tex`, `.bib`, and `.md` files.
- Build command (Windows PowerShell 5.1):
  `pdflatex -interaction=nonstopmode main.tex; bibtex main; pdflatex -interaction=nonstopmode main.tex; pdflatex -interaction=nonstopmode main.tex`
- Epistemic provenance tags via `\ep{...}`:
  - `[PROVED (unconditional)]`
  - `[PROVED (conditional)]`
  - `[PROVED (computer-assisted)]`
  - `[CITED]`
  - `[NUMERICAL]`
  - `[NULL]`
  - `[OPEN]`
- Code vs. Lean macros:
  - `\code{...}` for file names, verification scripts, and Lean module names.
  - `\lean{...}` strictly for verbatim public Lean 4 theorem identifiers verified against `Paper18Transcendence5D.lean`, `Paper21OperatorSetAndTier15D.lean`, `Paper22OpenNeedles5D.lean`, `Paper24MineEisensteinCyclotomic5D.lean`, `Paper25OrbifoldsSiegelNeedles5D.lean`, `Paper28SchwarzianOctonionicPadic5D.lean`, and `Paper29TilingsBuildingsFractals5D.lean` (625 total public theorems/lemmas, zero `sorry`, zero custom axioms).
- Theorem-plus-list hygiene: Always insert an introductory line before `\begin{enumerate}` inside any theorem/proposition/lemma to avoid `amsart` overfull headers.

## Core Symbols
- `A_q(a, b)`, `M_q(a, b)`, `u = q/(1-q)`: Strip-1 and Strip-2 binary deformations and rational/algebraic rank parameter.
- `y + u \log_G(y) = S + u L`: universal Master Space affine-logarithmic equation across algebraic/formal group fibers `G`.
- `N_{\mathrm{rat}}^{(1, p)}`, `N_{\mathrm{alg}}^{(2, C)}`, `N_{\mathrm{rat}}^{(1, \widehat{E}_p)}`: non-degenerate algebraic-hit counts in `\Cp`, `\C_\infty`, and `\widehat{E}(\Cp)`.
- `\Qbar`, `\Qp`, `\Zp`, `\Cp`, `\Ocal_K`, `\mfrak_K`, `\mu_{p^\infty}`: algebraic closure, `p`-adic fields, rings of integers, maximal ideals, `p`-power roots of unity.
- `v_p`, `v_\infty`, `N_{\mathrm{Str}}(f, \delta)`: `p`-adic and infinity valuations, and Strassmann zero bound on closed disk `D_\delta`.
- `\omega = e^{2\pi i/3}`, `\Z[\omega]`, `E_0 : y^2 = x^3 + B_E`, `E_i : y^2 = x^3 + A_E x`: Eisenstein ring, Eisenstein (`j=0`) and Gaussian (`j=1728`) CM elliptic curves.
- `C_{\mathrm{Pic}} : y^3 = x^4 + x + 1`, `\Ccal_2^{\mathrm{simp}}`, `\Omega_{\mathrm{Pic}} \in \Hbb_3`, `\Omega_2 \in \Hbb_2`: certified geometrically simple genus-3 Picard and genus-2 hyperelliptic curves and Riemann period matrices.
- `\mathrm{Dic}_3`, `A_6`, `N_6`, `\operatorname{Cl}_2(\theta)`, `G`: Eisenstein Bianchi basepoint stabilizer, spinor lift matrices, Clausen function, and Catalan's constant.
- `\Phi_{p^k}`, `\mathfrak{D}(K/\Qp)`, `q_0 = u_1/(u_2-u_1)`, `F_2, F_3`: prime-power cyclotomic polynomials, Hilbert different, rational invariant ratio, and dual-basis `p`-adic power series projections.
- `k = \Fbb_q(T)`, `\C_\infty`, `\log_C`, `D_\infty(\log_C)`, `C_a(y)`, `h_k`, `C_k`: Carlitz function-field logarithm, convergence disk, Carlitz polynomial action, complete homogeneous symmetric polynomials, and Catalan numbers.
- `\widehat{E}`, `\log_{\widehat{E}}`, `\exp_{\widehat{E}}`, `\mathrm{CR}`, `J_4, J_5`, `\mathrm{SNF}_{\Zp}`, `q_7(m)`: elliptic formal group, cross-ratio, parameter Jacobians, Smith Normal Form, and base-7 Fermat quotient.
- `\Dcal_{p, d} = p\Ocal_{\Q_{p^2}}`, `\oplus_{p, d}`, `\otimes_{p, d}`, `\operatorname{gyr}`, `\operatorname{artanh}_p`, `\tanh_p`: unramified quadratic `p`-adic hyperbolic gyrovector disk and norm-coupled binomial scalar multiplication.
- `\Tcal_p`, `\Omega^2(\Cp)`, `\Bcal_p(A_2)`, `\delta_W`, `T_\lambda`, `I_{p+1, 5}`: Bruhat--Tits tree, Drinfeld upper half-plane, `A_2` Bruhat--Tits building, Weyl distance, Hecke operators, and Bourdon hyperbolic building.

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec00_intro.tex`)
- `\label{sec:prelim}` (`sections/sec01_preliminaries.tex`)
- `\label{sec:rungs012}` (`sections/sec02_rungs_012.tex`)
- `\label{sec:rung3}` (`sections/sec03_rung_3.tex`)
- `\label{sec:rungs45}` (`sections/sec04_rungs_45.tex`)
- `\label{sec:rungs67}` (`sections/sec05_rungs_67.tex`)
- `\label{sec:curved}` (`sections/sec06_curved_buildings.tex`)
- `\label{sec:lean}` (`sections/sec07_lean_open.tex`)
