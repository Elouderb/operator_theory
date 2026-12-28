# Paper 24 Notation and Style Guide

**Title:** *Eisenstein Matrix-Adic Solenoids, Non-Congruent Patterson Homometric Tiling Twins, Single-Radius Radial Unfolding, and the $p$-Independent Carry-Defect Commutator Law*
**Author:** Ethan Louderback (December 2026)
**Design Goal:** Completely standalone, self-contained journal manuscript readable cover-to-cover by an external specialist in discrete geometry, algebraic dynamics, harmonic analysis, or operator theory.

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
  - `\lean{...}` strictly for verified public Lean 4 theorem identifiers.
- Theorem-plus-list hygiene: Always place an introductory clause before `\begin{enumerate}` inside any theorem, proposition, lemma, or corollary environment to avoid `amsart` overfull headers.
- Table width hygiene: Standard `amsart` 10pt `\textwidth` is `360pt` (`12.65cm`); keep every table strictly within `12.4cm`.

## Core Symbols
- `\omega = e^{2\pi i/3}`, `E = \Z[\omega]`, `\rho = 1 + \omega = e^{i\pi/3}`, `\mu_6 = \langle \rho \rangle`: Eisenstein ring and unit group.
- `M(a,b)`, `G`, `N(z) = a^2 - ab + b^2`, `R = M(1,1)`, `J_{\mathrm{conj}}`: regular matrix representation, metric, norm, `60^\circ` rotation, and Eisenstein conjugation.
- `\beta = 3 + \omega`, `\bar\beta = 2 - \omega`, `B = M(3,1)`, `D_0 = \{0\} \cup \mu_6`, `F_0`: canonical norm-7 Gosper base, digit set, and self-affine tile.
- `A_\beta`, `K_\beta`, `\Sigma_\beta = (\C \times K_\beta)/\Delta_- E[1/\beta]`: single-prime `\beta`-adic integers, local field, and Eisenstein solenoid.
- `C_{N,k} = E/(\beta^N - \rho^k)E`, `P_{N,k} = |C_{N,k}|`, `\widehat{P}_{N,m}`, `E^{(T)}_{N,k}(d)`, `O^{(T)}_{N,k}(d)`: twisted loop rings, fixed-point counts, `C_6`-DFT modes, and exact-period `T`-orbit counts.
- `G_{\mathrm{inv}}`, `\Ncal(F')`, `M_{\Ncal}`, `\rho(M_{\Ncal})`, `m(F')`, `\dim_H(\partial F')`: inverse Markov graph, Bandt--Wang neighbor set, transition matrix, Perron root, tiling multiplicity, and boundary Hausdorff dimension.
- `U`, `S`, `E_j`, `D_j = E_j - E_{j-1}`, `\Pi_m`, `V_d^{(D')}`, `W_\xi`: Koopman shift, `C_6` rotation, resolution projections, band projections, angular-sector projections, Cuntz `\Ocal_7` isometries, and Weyl modulations.
- `D_A = \{0,1,3,6,11,12,16\}`, `D_B = \{0,1,5,10,11,13,16\}`, `\Phi_7(t)`, `\kappa_3(D)`: non-congruent Patterson homometric tiling twins and third central moment.
- `M_D(q, \theta)`, `S_D(q, \theta) = |M_D(q, \theta)|^2`, `\Delta S(q, \theta)`, `c_m(\theta)`, `\Bcal_D(\xi_1, \xi_2)`: radial Fourier mask, radial power spectrum, radial splitting expansion, and translation-invariant bispectrum.
- `H_{\mathrm{coll}}(T)`, `H_{\mathrm{fiber}}(T_\Sigma)`: forward collision entropy and Rohlin fiber absorption entropy.
- `X = (\C \times K_\beta \times K_{\bar\beta})/\Delta_- E[1/7]`, `q = \beta/\bar\beta = (8+5\omega)/7`, `\theta_q = \arccos(11/14)`, `\Delta(X, M_\alpha)`: two-prime adelic Eisenstein solenoid, pure-rotation transfer multiplier, and homoclinic subgroup.
- `P_{N,k}^{(7)}`, `\widehat{P}_{N,m}^{(7)}`, `k^*(N) \equiv -N \pmod 6`, `\Delta_N`: two-prime `S`-pruned twisted loop counts and broken-DFT defect.
- `B_{\mathrm{ram}}`, `B_{\mathrm{split}}`, `B_J`, `B_1, B_2, B_3 \in M_2(\Z[\omega])`, `\Bcal_7`, `d_{\mathrm{BT}}`: 4-class expanding matrix taxonomy and Bruhat--Tits tree of `\PGL_2(K_\beta)`.
- `\Pbb^1(C_{N,k})`, `\oplus_{\mu,\lambda}`, `J([x:y]) = [-y:x]`, `\widehat{\Pbb^1_\beta}`: finite projective wheels, curved projective addition, value-infinity inversion, and profinite projective solenoid.
- `d_{\max}^{\mathrm{aniso}}(p)`, `V_k(\Zp)`, `\psi_{j,n,m}`, `D_p^\alpha`, `U_p : L^2(\Zp) \xrightarrow{\sim} L^2([0,1])`, `\widetilde{D}_p^\alpha`: `p`-adic anisotropy threshold, Kozyrev wavelets, Vladimirov derivative, Monna unitary, and pulled-back real ultrametric Laplacian.
- `A_{p,k}`, `B_{p,k}`, `C_{p,k} = A_{p,k} B_{p,k} A_{p,k}^{-1} B_{p,k}^{-1}`, `\Bcal_{p,k}`, `\Scal_{p,k}`: Monna-conjugated odometer, real shift, multiplicative carry commutator, carry-cascade boundaries, and carry-cascade skeleton.
- `\Sigma_{3/2}`, `E_{m,n}^{\mathrm{res}}`, `\Sigma_{2\phi}`, `G_N^{(3/2)}`, `G_N^{(2\phi)}`, `G_N^{(q)}`: hybrid tri-channel solenoids and exact finite unitary periodic models.
- `\Zcal_p`, `K_\Theta`, `W : \SL_2(\Fbb_p) \to U(p)`, `\gamma_v(a)`, `\Fcal_{p, G}`, `\Psi_\Lambda^{\mathrm{vac}}`: adelic Zak transform, theta intertwiner, Weil representation, Weil indices, local lattice Fourier transform, and zero-ramification unimodular vacuum.

## Section and Label Registry
- `\label{sec:intro}` (`sections/sec00_intro.tex`)
- `\label{sec:twisted}` (`sections/sec01_twisted_loops_dft.tex`)
- `\label{sec:atlas}` (`sections/sec02_isospectral_atlas_patterson.tex`)
- `\label{sec:radial}` (`sections/sec03_radial_bispectrum_unfolding.tex`)
- `\label{sec:twoprime}` (`sections/sec04_two_prime_matrix_adic_wheel.tex`)
- `\label{sec:hybrid}` (`sections/sec05_hybrid_hilbert_carry_commutator.tex`)
- `\label{sec:verification}` (`sections/sec06_verification_open.tex`)
