# Paper 25 Notation and Style Guide

**Title:** *Universal Kummer-Orbit Cartier Delays, Superelliptic Class-Number and $r = 24$ Extremality Laws, Multi-Dimensional Jacobian Union-Delay, Spin-Double-Cover $2$-Adic Flows, and Fa\`a di Bruno Hopf Integrality*
**Author:** Ethan Louderback (December 2026)
**Design Goal:** Completely standalone, self-contained journal preprint readable cover-to-cover by an external specialist in arithmetic geometry, algebraic geometry, number theory, or $p$-adic analysis.

## House Style and Build Rules
- Document class: `\documentclass[10pt]{amsart}`, strictly 7-bit ASCII across all `.tex`, `.bib`, and `.md` files.
- Build command (Windows PowerShell 5.1):
  `pdflatex -interaction=nonstopmode main; bibtex main; pdflatex -interaction=nonstopmode main; pdflatex -interaction=nonstopmode main`
- Epistemic provenance tags via `\ep{...}`:
  - `[PROVED (unconditional)]`
  - `[PROVED (computer-assisted)]`
  - `[CITED]`
  - `[NUMERICAL]`
  - `[NULL]`
  - `[OPEN]`
- Code and identifier macros:
  - `\code{...}` for reproducible verification scripts and software identifiers.
  - `\lean{...}` strictly for verified public Lean 4 theorem and module identifiers.
- Theorem-plus-list hygiene: Always place an introductory clause before `\begin{enumerate}` inside any theorem, proposition, lemma, or corollary environment.
- Table width hygiene: Standard `amsart` 10pt `\textwidth` is `360pt` (`12.65cm`); keep every table strictly within `12.3cm`.

## Core Symbols
- `P(Y) \in \Z[Y]`, `D_P = P(Y)\partial_Y`, `\Dcal_P = \partial_X + D_P`, `\Phi_P(t, Y) = \exp(t D_P)(Y)`: polynomial foliation, ambient differential operator, and formal flow.
- `\widetilde{L}_m(\Dcal_P)`: universal clearing denominator of `\frac{1}{m!}\Dcal_P^m(\Z[X, Y])`.
- `g_P(u) = \int_0^u dy/P(y)`, `\varphi_P(t) = g_P^{-1}(t)`, `F_P(u, v) = g_P^{-1}(g_P(u) + g_P(v))`: formal logarithm, inverse curve flow, and associated 1-parameter formal group law.
- `m_{\min}(P, p) = p^{1 + s_*(P, p)}`, `s_*(P, p)`: exact first `p`-failure degree and minimal deficit valuation.
- `C_{r, d, \varepsilon} : W^r = 1 + \varepsilon Y^d`, `\Dcal_{r, d, \varepsilon}`, `H_{d, \varepsilon} = C_{2, d, \varepsilon}`: superelliptic and hyperelliptic cyclic-cover foliations.
- `q_j = (c p^{-j} \bmod d)`, `u_j = (a p^{-j} \bmod r)`, `k_j = (q_j p^j - c)/d`, `\alpha_j = (u_j p^j - a)/r`, `\gamma_j = \One[k_j > \alpha_j]`: generalized Kummer-orbit remainders, `p`-adic truncations, and carry indicators.
- `r_*(r, d; a, b, p)`, `r_*(r, d, p) = r_*(r, d; 1, 0, p)`: universal Cartier-delay exponent.
- `\delta_{\ge k}(r, d)`, `\delta_\infty(r, d)`, `\Delta_k(r) = \lim_{d \to \infty} \delta_{\ge k}(r, d)`, `\Ecal(r) = \sum_{k \ge 1} \Delta_k(r)`: Dirichlet delay densities, tame `p`-free density, asymptotic Weil--Weyl densities, and asymptotic expected delay.
- `h(-D)`: class number of the imaginary quadratic order of discriminant `-D`.
- `Q_r = \{u^2 \bmod r : u \in (\Z/r\Z)^\times\}`, `\mu_r`: unit-square subgroup and its normalized mean.
- `\lambda_p(g)`, `R_p(\varphi)`, `D_N(F)`, `D_N^{\mathrm{tame}}(F)`, `\kappa(r, d)`: Newton slope, `p`-adic radius of convergence, cumulative clearing denominator, and global collapse constant.
- `\Bcal_{r, d}`, `M_p`, `a(\operatorname{Jac}(C_{r, d}) \bmod p)`, `f(\operatorname{Jac}(C_{r, d}) \bmod p)`: canonical holomorphic basis, `g \times g` Cartier matrix, `a`-number, and `p`-rank.
- `\delta_{\ge 2}^{\exists \omega}(C_{r, d})`, `\delta_{\ge 2}^{\forall \omega}(C_{r, d})`, `H_{\mathrm{ord}}`, `H_{\mathrm{all}}`: Jacobian union-delay and superspecial densities and stabilizing subgroups.
- `\mathrm{Cl}(p, q)`, `\mathrm{Cl}_{\Z}(p, q)`, `\mathrm{Spin}^+(1, 3)`, `\mathbf{h}_u`, `\oplus_M`, `\oplus_E`, `Q_{u, v}`, `\theta_{\mathrm{TW}}`: Clifford algebras, integral Clifford lattice, Lorentz spin group, half-velocity, Mobius and Einstein addition, Thomas--Wigner rotor and angle.
- `\widehat{T}(U, V)`, `F_{\mathrm{BCH}}^{(q)}`, `D_A(Y) = 1 + Y A Y`, `D_\Omega(Y) = 1 + q Y^2 + \lambda[\Omega, Y]`: completed free tensor algebra, Clifford-BCH formal group law, twisted non-commutative Riccati flow, and bivector-coupled flow.
- `\Hcal_{\mathrm{FdB}}^{\Z} = \Z[c_2, c_3, \dots]`, `\Delta_{\mathrm{FdB}}`, `S_{\mathrm{FdB}}`, `\widehat{B}_{n, k}`, `B_{n, k}`, `\chi_g`: integral Faa di Bruno Hopf algebra, coproduct, compositional-inversion antipode, partial Bell polynomials, and Hopf character.

## Section and Label Registry
- `\label{sec:intro}` (`sections/sec00_intro.tex`)
- `\label{sec:kummer}` (`sections/sec01_kummer_cartier_law.tex`)
- `\label{sec:escape}` (`sections/sec02_escape_hatches_r24_class_numbers.tex`)
- `\label{sec:jacobian}` (`sections/sec03_jacobian_union_delay.tex`)
- `\label{sec:spin-hopf}` (`sections/sec04_spin_clifford_hopf_integrality.tex`)
- `\label{sec:verification}` (`sections/sec05_verification_open.tex`)
