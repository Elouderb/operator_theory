# Paper 26 Notation and Style Guide

**Title:** *Non-Liouville All-Orders $C^\infty$-Flat Hilbert's Hotels, Fibonacci--Tribonacci--Penrose Quasicrystal Stealth Phasons, ADE Root-Lattice Kac-Support Laws, and Infinite 2D--8D $O(d)$-Non-Congruent Patterson Twins*
**Author:** Ethan Louderback (December 2026)
**Design Goal:** Standalone, self-contained publication-grade Zenodo preprint (`26--40` pp.) for readers in Diophantine approximation, aperiodic order / mathematical quasicrystals, discrete geometry, and Lie lattices.

## House Style and Build Rules
- Document class: `\documentclass[10pt]{amsart}`, strictly 7-bit ASCII across all `.tex`, `.bib`, and `.md` files.
- Build command (Windows PowerShell 5.1, strictly 1-thread):
  `Set-Location D:\Math\operator_theory\paper26; pdflatex -interaction=nonstopmode main.tex; bibtex main; pdflatex -interaction=nonstopmode main.tex; pdflatex -interaction=nonstopmode main.tex`
- Epistemic provenance tags via `\ep{...}`:
  - `[PROVED (unconditional)]`
  - `[PROVED (computer-assisted)]`
  - `[CITED]`
  - `[NUMERICAL]`
  - `[NULL]`
  - `[OPEN]`
- Code and identifier macros:
  - `\code{...}` for reproducible verification scripts and computational parameters.
  - `\lean{...}` strictly for verified public Lean 4 theorem/module identifiers.
- Theorem-plus-list hygiene: Always include an introductory sentence before `\begin{enumerate}` inside every theorem, proposition, lemma, or corollary environment.
- Table width hygiene: Standard `amsart` 10pt `\textwidth` is `360pt` (`12.65cm`); keep every table strictly inside `12.4cm` with zero Overfull `\hbox` warnings.

## Core Symbols
- `A_2 = 2\N_0`, `A_6^{\mathrm{Parry}} = \{n \in \N_0 : n \equiv 0, 4 \pmod 6\}`: periodic even hotel and Period-6 Golden-Parry hotel (`\phi^{-1} F_{A_6^{\mathrm{Parry}}}(1/\phi) = 3/4`).
- `q_i`, `\mathbf{q} = (q_i)_{i \ge 1}`, `S_m = \sum_{i=1}^m q_i`, `\Ecal_{\mathbf{q}} = \{e(S) = \sum_{i \in S} q_i\}`: super-gapped move schedule, partial sums, and subset-sum set.
- `H_{\mathbf{q}}(z) = \prod_{i=1}^\infty (1 - z^{q_i})`, `G_{\mathbf{q}}(z) = (z - 1) H_{\mathbf{q}}(z)`: Euler product and hotel difference generating function (`H_k, G_k` for Mahler schedule `q_i = k^i`, odd `k \ge 3`; `H_{\mathrm{df}}, G_{\mathrm{df}}` for odd double-factorial `q_i = (2i+1)!!`).
- `\mu(x)`, `\mu_p(x)`, `w_d(x)`, `\widehat{w}_d(x)`: real and `p`-adic irrationality exponents, ordinary and uniform degree-`d` Diophantine approximation exponents.
- `\mu_{\mathrm{crit}} = 5 - \sqrt{5} \approx 2.763932`: Roy Golden Corridor upper threshold (`\beta \in (3, 6 - \sqrt{5})`).
- `\Scal`: Salem's closed set of Pisot--Vijayaraghavan numbers; `\beta_{n, 2k}`: dominant Perron root of `x^n - x^{n-1} - 2k`.
- `\phi = (1+\sqrt{5})/2`, `\tau_3 \approx 1.839287`: golden ratio and Tribonacci Pisot unit (`\tau_3^3 = \tau_3^2 + \tau_3 + 1`).
- `\Lambda_A^{(\mathrm{Fib})}, \Lambda_B^{(\mathrm{Fib})}`, `q_i^{\mathrm{Fib}} = F_{3(i+1)}/2`, `\delta_{\mathrm{Fib}} = \frac{\ln 2}{3\ln\phi}`: canonical 1D Fibonacci quasicrystal, stealth phason hotel, and Cantor dimension.
- `\Lambda_A^{(\mathrm{Trib})}, \Lambda_B^{(\mathrm{Trib})}`, `T_n`, `q_i^{\mathrm{Rauzy}} = (T_{2i+3} + T_{2i+4})/2`, `\delta_{\mathrm{Trib}} = \frac{\ln 2}{2\ln\tau_3}`: canonical 3-letter Tribonacci word, word lengths, zero-carry Rauzy schedule, and Cantor dimension.
- `\Lambda_A^{(\mathrm{Pen})}, \Lambda_B^{(\mathrm{Pen})}`, `\mathbf{e}_j = \zeta_5^j`, `\Mcal^*`, `\mathbf{k}_{\mathrm{even}}^* = (\frac{2}{\sqrt{5}\phi^2}, 0)`: de Bruijn pentagrid 2D 5-fold Penrose tiling, Fourier module, and even 10-fold Bragg stealth wavevector.
- `\gamma_\Lambda`, `\widehat{\gamma}_\Lambda`, `\eta^{(R)}`, `S_\Delta`: Eberlein autocorrelation, diffraction measure, finite-patch autocorrelation, and unnormalized difference diffraction.
- `\Lambda \in \{A_n, D_n, E_6, E_7, E_8\}`, `\Phi^+(\Lambda)`, `R = |\Phi^+|`, `\theta_\Lambda = \sum_{i=1}^r m_i \alpha_i`, `m_{\max}(\Lambda)`, `N_{\ge 2}(\Lambda) = \#\{i : m_i(\theta_\Lambda) \ge 2\}`: simply-laced ADE root systems, positive roots, highest-root Kac marks, and Kac-support count.
- `2\Lambda^+ = (2\N_0)^r`, `A_{\mathrm{per}}`, `W(\Lambda) = m_{\max} + 1`, `P(\Lambda) = W(\Lambda) R`, `G_\Lambda^{(2\Lambda^+)}`, `G_\Lambda^{\mathrm{opt}}`: period-2 checkerboard vs. optimal `2P`-periodic equal-slope ADE crystal hotels.
- `M_3(S) = \frac{1}{|S|} \sum_{u \in S} (u - \bar{s})^{\otimes 3}`, `\|M_3(S)\|_F^2`: `O(d)`-invariant third central moment tensor and squared Frobenius norm.
- `T_{1,2}^{(m)} \subset \Z[\omega]`, `U_{1,2}^{(m)} \subset \Z^3`, `W_{1,2}^{(m)} \subset D_4`, `E_{1,2}^{(m)} \subset E_8`: infinite 2D, 3D, 4D Hurwitz, and 8D spinor `D = 1` non-congruent Patterson homometric twin families.

## Section and Label Registry
- `\label{sec:intro}` (`sections/sec00_intro.tex`)
- `\label{sec:nonliouville}` (`sections/sec01_nonliouville_mahler_hotels.tex`)
- `\label{sec:quasicrystal}` (`sections/sec02_quasicrystal_stealth_phasons.tex`)
- `\label{sec:ade}` (`sections/sec03_ade_kac_support_crystal_hotels.tex`)
- `\label{sec:patterson}` (`sections/sec04_patterson_twins_2d_to_8d.tex`)
- `\label{sec:verification}` (`sections/sec05_verification_open.tex`)
