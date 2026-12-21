# Paper 22 (Tier-1 Capstone A) Notation & Style Guide

**Title:** *Unconditional Liouvillian Closure, Hopf Call-Forest Grading, and Certified Siegel-Disk Bounds for the Iterated Lambert-$W$ Hierarchy*
**Author:** Ethan Louderback (December 2026)
**Design Goal:** Standalone, self-contained journal-grade manuscript readable end-to-end by an external analyst or differential-algebra referee with zero prior exposure to Papers 1--21.

## House Style & Build Rules
- Document class: `\documentclass[10pt]{amsart}`, strictly 7-bit ASCII across all `.tex`, `.bib`, and `.md` files.
- Build command (Windows PowerShell 5.1):
  `pdflatex -interaction=nonstopmode main.tex; bibtex main; pdflatex -interaction=nonstopmode main.tex; pdflatex -interaction=nonstopmode main.tex`
- Epistemic provenance tags via `\ep{...}`:
  - `[PROVED (unconditional)]`
  - `[PROVED (computer-assisted)]`
  - `[CITED]`
  - `[NUMERICAL]`
  - `[NULL]`
  - `[OPEN]`
- Code vs. Lean macros:
  - `\code{...}` for file names, verification scripts, and Lean module names.
  - `\lean{...}` strictly for verbatim public Lean 4 theorem identifiers verified against `Paper22OpenNeedles5D.lean`, `Paper23AbelianLawvereWn5D.lean`, `Paper24MineEisensteinCyclotomic5D.lean`, `Paper25OrbifoldsSiegelNeedles5D.lean`, `Paper33SchlafliSiegelMPhiBeyondS25D.lean`, and `Paper34MetaNewtonTaylorCollapse5D.lean` (all zero `sorry`, zero custom axioms).
- Theorem-plus-list hygiene: Always insert an introductory line before `\begin{enumerate}` inside any theorem/proposition/lemma to avoid `amsart` overfull headers.

## Core Symbols
- `N_n(t)`, `W_n(x)`, `\sroot_{n+1}(x)`: nested exponential tower $N_0(t)=t$, $N_n(t)=t e^{N_{n-1}(t)}$, principal inverse $W_n = N_n^{-1}$, and super-roots $\sroot_{n+1} = \exp\circ W_n\circ\ln$.
- `E_j(y)`, `R_j(y)`: intermediate exponentials $E_0=1$, $E_j=e^{y E_{j-1}}$, and derivative polynomials $R_0=1$, $R_j = 1 + y E_{j-1} R_{j-1}$.
- `G_{\balpha}(t)`, `HW_{\balpha}(x)`, `\Pcal_m`: Galidakis weighted exponential tower, hyper-Lambert inverse, and $(m-1)$-dimensional projective shape moduli space $(\C^\times)^m/\C^\times$.
- `\Ecal`, `\Lcal`, `\Lcal(W_1,\dots,W_n)`, `\Ecal(W_1,\dots,W_m)`: elementary, Liouvillian, and interleaved $W$-tower differential fields inside `\Mcal` (complex germs) and `\Mcal_p(D_p)` ($p$-adic meromorphic functions on $D_p = \{|x|_p < p^{-1/(p-1)}\}$).
- `\Cfrak_r`, `\Cfrak`: Ritt elementary chains of length $\le r$ and all finite Ritt chains.
- `\eta_j`, `\omega_j`, `V_j`, `\afrak_m`, `\Lcal_D`: canonical $\Lcal_D$-invariant $1$-forms, dual abelian Lie algebra of commuting derivations $[D,V_j]=[V_i,V_j]=0$, and Lie derivative.
- `I_r[f](x)`: $r$-fold antiderivative $\frac{1}{(r-1)!}\int_0^x (x-s)^{r-1} f(s)\,ds$.
- `\Fcal_m(n)`, `c_{m,n}`, `a_{m,n}`, `\Hcal_{\mathrm{CF}}^{(m)}`: depth-$m$ labeled $n$-rooted call forests, EGF coefficients of $W_m$ and $N_m$, and depth-graded cocommutative Hopf algebra.
- `N_\infty(t) = -W_1(-t)`, `W_\infty(x) = x e^{-x}`, `\tau(x)=xe^{-x}`, `\Tcal_{\mathrm{ST}} = \tau(\Dbb)`: self-referential limit pair and Shell--Thron domain.
- `\Phi(t)`, `\Psi(x)`, `\psi_x`, `\phi_x`, `R_{\max}(x)`: universal scaling functions, Konigs linearizing coordinate, inverse Konigs map, and exact convergence radius.
- `R_m`, `M_\Phi`, `C_\Phi = 1 + \ln M_\Phi`: principal-sheet convergence radius of $W_m$, Siegel conformal-radius supremum $\sup_{|x|<1}|\Phi(xe^{-x})|$, and asymptotic constant.
- `G_x(\zeta) = \tanh(F_x(\zeta)/4)`, `P_n(x)`, `\beta_k(x)`, `D_R(c)`: Cayley--hyperbolic Bieberbach--Eilenberg transform, Gronwall area coefficients, and $N=3$ Positivstellensatz cubic.
- `\rho_W(s)`, `\sigma_{\mathrm{SD}}(\lambda)`, `I_{\mathrm{SD}}`, `J_{\mathrm{SD}}`: depth-1 Lambert-branch spectral density and Sophomore's Dream generating function/constants.
- `T_\theta^{(m)}`, `Q_\theta^{(m)}`, `P_n^{(m,\theta)}`, `M_d^{(m)}(\theta)`, `K_d^{(m)}`, `\widetilde{K}_d^{(m)}`: depth-$m$ ($m=1,2$) Abel--Gould tree generator, Delta operator, Sheffer polynomials, unipotent Borel Lax flow, and left/right Lax generators.
- `\rho_{\mathrm{real}}^{(2)}(s)`, `\rho_{W_2}(s)`, `B_2(\lambda)`: depth-2 real Laplace density, 2-pair conjugate-branch spectral density, and entire Borel dual.
- `\Nop[g](z) = z - g/g'`, `g_c(z) = -z/W(cz)`, `S_m(z)`: Meta-Newton functional operator, exact Lambert-$W$ fixed-point manifold, and order-$m$ Schroder iteration.

## Section & Label Registry
- `\label{sec:intro}` (`sections/sec00_intro.tex`)
- `\label{sec:prelim}` (`sections/sec01_preliminaries.tex`)
- `\label{sec:liouvillian}` (`sections/sec02_liouvillian_closure.tex`)
- `\label{sec:galidakis}` (`sections/sec03_galidakis_hopf.tex`)
- `\label{sec:collapse}` (`sections/sec04_collapse_padic.tex`)
- `\label{sec:siegel}` (`sections/sec05_siegel_mphi.tex`)
- `\label{sec:spectral}` (`sections/sec06_spectral_lax_metanewton.tex`)
- `\label{sec:lean}` (`sections/sec07_lean_open.tex`)
