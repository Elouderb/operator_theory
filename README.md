# Continuous Hyperoperations & the 5D Master Space

[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--2902--7856-A6CE39?logo=orcid)](https://orcid.org/0009-0003-2902-7856)
[![License: GPL v3](https://img.shields.io/badge/Code-GPLv3-blue.svg)](LICENSE)
[![Preprints: CC BY 4.0](https://img.shields.io/badge/Preprints-CC%20BY%204.0-lightgrey.svg)](https://creativecommons.org/licenses/by/4.0/)

Research program by **Ethan Louderback** ([ORCID: 0009-0003-2902-7856](https://orcid.org/0009-0003-2902-7856)) treating hyperoperation rank as a continuous variable — originating in **Construction A**
$$\Phi_q(x) = (1 - q)x + q\ln x, \qquad A_q(a,b) = \Phi_q^{-1}\!\bigl(\Phi_q(a) + \Phi_q(b)\bigr), \qquad M_q(a,b) = \Phi_q^{-1}\!\bigl(b\,\Phi_q(a)\bigr),$$
and unifying rank interpolation, elliptic pencils, superelliptic Cartier/Jacobian delays & Hodge–Tate geometry, quasicrystal stealth phasons & ADE root lattices, curved $s = -2$ relativistic QYBE kernels, continuous rank-homotopy solvers, adic positional operator algebras, and transcendence theory inside the **collapsed 5D Master Space** $\mathcal{M}_5(\tau) = (s, u, r, a, b)$ and its complexified 7D extension $\mathcal{M}_7$.

### At a Glance

- **10 Published Zenodo Preprints (Wave 1, permanent DOIs + standalone GitHub companion repos):** [`Papers 1–5`](#published-wave-1-zenodo-preprint-series) (foundations) and [`Papers 23–27`](#published-wave-1-zenodo-preprint-series) (curated flagship series).
- **27 compiled LaTeX manuscripts** (`1,216` pages total, zero build errors): [`paper/`](paper/) through [`paper27/`](paper27/).
- **241 Markdown documents** in [`theorems/`](theorems/) (`219` theorem monographs + `21` adversarial `*_REFEREE.md` reports + [`DEFINITIONS.md`](theorems/DEFINITIONS.md)).
- **112 `sorry`-free Lean 4 + Mathlib (`v4.34.0-rc2`) modules** in [`lean/Hyperops/`](lean/Hyperops/) (`113` `.lean` files including root [`lean/Hyperops.lean`](lean/Hyperops.lean); **`5,424` public theorems**, **`109,950` lines**, `0` `sorry`, `0` custom axioms, `0` `native_decide`, standard axioms `[propext, Classical.choice, Quot.sound]` only — **`3,411` theorems** across `Paper22`–`Paper49` alone).
- **26 core test suites** in [`tests/`](tests/) (`tests/run_all.py`) plus **401 Python scripts** in [`scratch/`](scratch/) (including **`186` standalone `verify_*.py` suites**).

---

## Published Wave 1 Zenodo Preprint Series

Ten standalone preprints (`CC-BY-4.0`) paired with ten self-contained public GitHub companion repositories (`GNU GPL v3.0`; Lean 4 modules preserve `Apache-2.0` headers):

| Paper | Title | Zenodo DOI | Companion Repo |
|---:|---|---|---|
| **1** | *A Lambert-$W$ Deformation of the Hyperoperation Ladder* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25767806.svg)](https://doi.org/10.5281/zenodo.25767806) | [`lambert-w-hyperoperation-ladder`](https://github.com/Elouderb/lambert-w-hyperoperation-ladder) |
| **2** | *Selection, Wobbles, and Obstructions in Construction A* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25767974.svg)](https://doi.org/10.5281/zenodo.25767974) | [`construction-a-selection-wobbles`](https://github.com/Elouderb/construction-a-selection-wobbles) |
| **3** | *Rank as a Variable: One Degeneracy Locus, Five Descriptions* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768045.svg)](https://doi.org/10.5281/zenodo.25768045) | [`rank-as-a-variable-degeneracy-locus`](https://github.com/Elouderb/rank-as-a-variable-degeneracy-locus) |
| **4** | *Ambient Structures and Calculus of a Deformed Arithmetic* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768158.svg)](https://doi.org/10.5281/zenodo.25768158) | [`deformed-arithmetic-ambient-structures`](https://github.com/Elouderb/deformed-arithmetic-ambient-structures) |
| **5** | *Functional and Numeric Transcendence of Iterated Lambert Functions, Construction A, and the $\pi$-Tower* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768196.svg)](https://doi.org/10.5281/zenodo.25768196) | [`iterated-lambert-pi-tower-transcendence`](https://github.com/Elouderb/iterated-lambert-pi-tower-transcendence) |
| **23** | *The Eight-Step Arithmetic-Ceiling Ladder* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768230.svg)](https://doi.org/10.5281/zenodo.25768230) | [`eight-step-arithmetic-ceiling-ladder`](https://github.com/Elouderb/eight-step-arithmetic-ceiling-ladder) |
| **24** | *Eisenstein Matrix-Adic Solenoids, Patterson Twins, Radial Unfolding, and the Carry-Defect Commutator Law* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768407.svg)](https://doi.org/10.5281/zenodo.25768407) | [`eisenstein-solenoids-patterson-twins-carry-commutators`](https://github.com/Elouderb/eisenstein-solenoids-patterson-twins-carry-commutators) |
| **25** | *Universal Kummer-Orbit Cartier Delays, $r = 24$ Extremality, Jacobian Union-Delay, Spin-Double-Cover Flows, and Hopf Integrality* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768428.svg)](https://doi.org/10.5281/zenodo.25768428) | [`superelliptic-cartier-delays-r24-jacobians-hopf`](https://github.com/Elouderb/superelliptic-cartier-delays-r24-jacobians-hopf) |
| **26** | *Non-Liouville Hilbert's Hotels, Fibonacci–Tribonacci–Penrose Quasicrystal Phasons, ADE Kac-Support Laws, and 2D–8D Patterson Twins* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768464.svg)](https://doi.org/10.5281/zenodo.25768464) | [`nonliouville-hotels-quasicrystal-phasons-ade-patterson`](https://github.com/Elouderb/nonliouville-hotels-quasicrystal-phasons-ade-patterson) |
| **27** | *Triangular-Hermite $C_\infty = 2$ Measures, Curved $s = -2$ QYBE Dagger Kernels, and Continuous Rank-Homotopy with Monodromy* | [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25768483.svg)](https://doi.org/10.5281/zenodo.25768483) | [`triangular-hermite-curved-qybe-rank-homotopy`](https://github.com/Elouderb/triangular-hermite-curved-qybe-rank-homotopy) |

---

## Flagship Results — Start Here

Every major finding in the repository is explicitly tagged by provenance (`[PROVED (unconditional)]`, `[PROVED (conditional)]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]` proved obstruction, or `[OPEN]`). Five pillars anchor the program:

1. **Tier-1 Capstone A — All-$m$ $W_n$ / Galidakis Liouvillian Hierarchy, Hopf Call-Forest Grading, & Certified Siegel-Disk $M_\Phi \in [1.6556, 2.00]$**
   - **100% Ax-free & Rosenlicht-free** proof of $W_{n+1} \notin \mathcal{L}(W_1, \dots, W_n)$ and all-$m$ ($m \ge 2$) Galidakis rigidity $HW_{\boldsymbol{\alpha}} \in \mathcal{L}(W_1, \dots, W_m) \iff \alpha_1 = \dots = \alpha_m$.
   - Exact Hopf-algebra call-forest derivation law $\exp(\sum c_j V_j) W_m = HW_{\boldsymbol{\alpha}}$ and natural-boundary collapse resolution $\lim_{m\to\infty} R_m = 1$ with $-\ln R_m = \frac{\ln m + 1 + \ln M_\Phi}{m} + o(m^{-1})$.
   - **Lean-proved pen-and-paper bound $M_\Phi \le 2.87 < 3 < \pi < 4$** via Cayley–hyperbolic Bieberbach–Eilenberg / Gronwall area rigidity, and pure `mpmath.iv` interval Taylor-model enclosure **$M_\Phi \in [1.655593, 2.00]$** (cutting Koebe's $4$ strictly in half and slashing $1 + \ln M_\Phi$ uncertainty by `78.6%`).
   - *Key files:* [`liouvillian_wn_tower_closure_5d.md`](theorems/liouvillian_wn_tower_closure_5d.md), [`wn_abelian_recursion_trees_padic_5d.md`](theorems/wn_abelian_recursion_trees_padic_5d.md), [`higher_depth_wn_spectral_lax_rigidity_5d.md`](theorems/higher_depth_wn_spectral_lax_rigidity_5d.md), [`cyclotomic_allk_and_mphi_needles_5d.md`](theorems/cyclotomic_allk_and_mphi_needles_5d.md), [`irrational_p_nct_siegel_mphi_5d.md`](theorems/irrational_p_nct_siegel_mphi_5d.md), [`Paper22`](lean/Hyperops/Paper22OpenNeedles5D.lean)–[`Paper25`](lean/Hyperops/Paper25OrbifoldsSiegelNeedles5D.lean), [`Paper33`](lean/Hyperops/Paper33SchlafliSiegelMPhiBeyondS25D.lean).

2. **Tier-1 Capstone B — The Complete 8-Step Arithmetic-Ceiling Ladder (`0 < 1 < 2 < 3 < 4 < 5 < 6 <= 7`)**
   - Exact classification of consecutive algebraic/integer rank hits across Archimedean, $p$-adic, function-field, elliptic, and curved gyro-worlds: Simple Picard $g = 3$ (`= 0`), Simple $g = 2$ & Eisenstein $E_0$ (`= 1`), Archimedean $\mathbb{C}$ (`= 2`), universal cyclotomic $\mathbb{Q}_p(\zeta_{p^k})$ ($\forall p \ge 2, k \ge 1$) and curved $p$-adic hyperbolic disk $\mathcal{D}_{p, d}$ (`= 3`), Carlitz $\mathbb{F}_9, \mathbb{F}_5$ (`= 4`), ramified $\mathbb{Q}_5(\sqrt{5})$ (`= 5`), bad-prime elliptic $p \mid A_E$ (`= 6`), and universal good-reduction elliptic ceiling (`<= 7`).
   - Includes the $p = 3$ Eisenstein binomial analytic continuation past $\tanh_3$ with zero $3$-torsion, compiled as standalone Tier-1 Capstone B in [`paper23/main.pdf`](paper23/main.pdf) (`48` pp., `0` overfulls).
   - *Key files:* [`paper23/main.pdf`](paper23/main.pdf), [`four_world_ceilings_finale_5d.md`](theorems/four_world_ceilings_finale_5d.md), [`eisenstein_bianchi_picard_ceilings_5d.md`](theorems/eisenstein_bianchi_picard_ceilings_5d.md), [`roots_of_unity_cyclotomic_multisection_5d.md`](theorems/roots_of_unity_cyclotomic_multisection_5d.md), [`padic_bruhat_tits_drinfeld_gyro_5d.md`](theorems/padic_bruhat_tits_drinfeld_gyro_5d.md), [`bruhat_tits_a2_building_padic_eisenstein_5d.md`](theorems/bruhat_tits_a2_building_padic_eisenstein_5d.md), [`Paper24`](lean/Hyperops/Paper24MineEisensteinCyclotomic5D.lean), [`Paper28`](lean/Hyperops/Paper28SchwarzianOctonionicPadic5D.lean)–[`Paper29`](lean/Hyperops/Paper29TilingsBuildingsFractals5D.lean).

3. **Curved, $p$-Adic, Tiling, Unimodular, & Real/Complex 7D Jacobian Systems ($s = -2$ Spine through $s = -7$ & Deligne Super-Gyrogroups)**
   - Exact 5-tier geometric arithmetic stability filter, Deicke–Cartan uniqueness of Einstein $s = -2$, Schwarzian curvature law $\{\Phi_{-2,q}, 0\} = K_q = \frac{1}{3}\Lambda(q)$, exact $(3+1)$D vacuum Einstein equations ($\mathrm{dS}_4 \leftrightarrow \mathbb{R}^{3,1} \leftrightarrow \mathrm{AdS}_4$), 6D Siegel $\mathcal{D}_2$ gyro-arithmetic, and hard **16D octonionic Cayley-plane ceiling $\mathbb{O}H^2$** ($\mathbb{O}H^3$ `[NULL]`).
   - **Triple & Quadruple Fusion, $E_8$ / Leech $\Lambda_{24}$ Self-Dual Weyl, & Bring's Curve:** $\infty = -\infty$ + Eisenstein + $p$-adics ($p \bmod 12$ law), **unimodular $E_8$ & 24D Leech $\Lambda_{24}$ self-dual finite Weyl algebras** (zero degenerate primes $\forall n \ge 2$, `Co_0` 19-generator covariance, 3-line No-Reflection `[NULL]` theorem, `24D` hexacode DP Leech quantizer `+21.12%` over $\mathbb{Z}^{24}$, $(q\frac{d}{dq} - E_2)\Theta_{\Lambda_{24}} = -E_4^2 E_6$), **$\{5, 4\}$ Golden-Pentagon Cerednik–Drinfeld** uniformization recovering **Bring's Curve ($g = 4$)**, and **Quadruple-Fusion Fractal-Tile Projective Wheels** (3-axis Gosper miracle, $J$-parity DFT, $\operatorname{PSL}_2(\mathbb{F}_7)/\operatorname{PGL}_2(\mathbb{F}_7)$).
   - **Beyond $s = -2$ through $s = -7$ & Real/Complex 7D Jacobian Collapses:** Real 7D Branched-Jacobian $\widetilde{\mathcal{M}}_7^{\mathrm{Jac}} \to \mathbb{P}(1,2) \to \mathcal{O}_3^{(g=2)}$ (`Harder` $-\frac{1}{1440}$, all 6 Gottschling `Sp(4, ℤ)` vertices), Complex 7D collapse to the explicit 16-node Kummer K3 quartic $K_{H_5}$ ($\rho = 18$) and Igusa $\mathbb{P}_{\mathbb{C}}(1,2,3,5)$, $s = -7$ Fermat septic `3 + 2` splitting + Mumford `1/0/9` even theta-nulls + fermionic $\operatorname{Sp}(2m)$ / $\operatorname{OSp}(p|2m)$ Deligne super-gyrogroups, and $s \to -\infty$ tropical rank-shift.
   - *Key files:* [`spacetime_ds_ads_spinor_s2_5d.md`](theorems/spacetime_ds_ads_spinor_s2_5d.md), [`leech_24d_self_dual_weyl_golay_5d.md`](theorems/leech_24d_self_dual_weyl_golay_5d.md), [`quadruple_fusion_fractal_tile_wheel_5d.md`](theorems/quadruple_fusion_fractal_tile_wheel_5d.md), [`s_minus_7_siegel_h3_deligne_supergyro_5d.md`](theorems/s_minus_7_siegel_h3_deligne_supergyro_5d.md), [`real_7d_jacobian_orbifold_collapse_5d.md`](theorems/real_7d_jacobian_orbifold_collapse_5d.md), [`complex_7d_jacobian_igusa_kummer_collapse_5d.md`](theorems/complex_7d_jacobian_igusa_kummer_collapse_5d.md), [`Paper28`](lean/Hyperops/Paper28SchwarzianOctonionicPadic5D.lean)–[`Paper37`](lean/Hyperops/Paper37RealComplex7DRoyConjecture5D.lean).

4. **Transcendence Frontiers, Schanuel Staircase, Roy's Conjecture (`n = 2, 3`), CDT/Katz, & Diophantine Hermite–Padé**
   - **Schanuel Staircase & Roy's Conjecture (`n = 2` & `n = 3`):** Constructive $p$-adic Fibonacci–Roy extremal $\xi_{\mathrm{Fib}, p}^{(m)}$, unconditional characteristic-0 Darboux classifications (`Y`; `X, Y`; `1 + qY^2`), Discriminant $\mathcal{D}$-Jet Killing, **Besicovitch–Von Neumann–Newton Strong-Schanuel continuum ($\operatorname{trdeg} = 2k$, ALL $k \ge 1$)**, exact **Roy-vs.-Schanuel threshold** $\mu_{\mathrm{crit}} = 5 - \sqrt{5}$, unconditional **degree-$n$ / two-variable $(w_1, w_2) \mapsto \widehat{w}_3$ resultant-desert exclusion** & $\widehat{w}_3(\xi_{\mathrm{Fib}}) = 3$ collapse, German cubic lens saturation, and the **$p$-adic $n = 3$ Weil-height compositum-$D=9$ necessity theorem** + exact $\rho_* = \sqrt{2}$ peak.
   - **Adelic $G$-Functions, Katz $p$-Curvature, & Diophantine Hermite–Padé:** Exact `1.3863` vs. `0.6931` CDT holonomy split (`L(2,\chi_{-3})` vs. Catalan's $G$), **unconditional all-primes Katz $p$-curvature theorem** for $E_1$, **curved $s = -2$ `{0,1,\infty}` + Lucas prime cancellation breaking `< 1` at $\pi/4$ (`0.6397 < 1`, $\mu_{\mathrm{eff}}(\pi) \le 15.70$)** and recovering Rukhadze's `3.8914` for $\ln 2$, Type I Hermite–Padé collapsing non-binomial cubics (Plastic $\rho$, Tribonacci $\tau$) to Schmidt-optimal `1/2` & beating $5$-adic Liouville (`2.58 < 3`), and the amplified $c_D n^2\ln n$ Shafer $W_1$ wall vs. $O(n\ln n)$ uniformizer pullback.
   - *Key files:* [`adelic_gfunction_holonomy_catalan_gamma_5d.md`](theorems/adelic_gfunction_holonomy_catalan_gamma_5d.md), [`roys_conjecture_n3_cubic_extremals_templates_5d.md`](theorems/roys_conjecture_n3_cubic_extremals_templates_5d.md), [`padic_n3_roy_cubic_resultant_chains_5d.md`](theorems/padic_n3_roy_cubic_resultant_chains_5d.md), [`diophantine_hermite_pade_curved_shafer_5d.md`](theorems/diophantine_hermite_pade_curved_shafer_5d.md), [`roy_schanuel_von_neumann_newton_continuum_5d.md`](theorems/roy_schanuel_von_neumann_newton_continuum_5d.md), [`Paper25`](lean/Hyperops/Paper25OrbifoldsSiegelNeedles5D.lean)–[`Paper27`](lean/Hyperops/Paper27SchanuelStaircase5D.lean), [`Paper36`](lean/Hyperops/Paper36LeechCDTDeligneSupergyro5D.lean)–[`Paper37`](lean/Hyperops/Paper37RealComplex7DRoyConjecture5D.lean).

5. **Hybrid Adelic / Matrix-Adic Hilbert Spaces, Collision-Free Unfolding, & Universal Nested-Radical / Schwarzian Inversion**
   - **Hybrid $p$-Adic / Base-$\beta$ / Adelic Hilbert Spaces & Patterson Unfolding:** Multibase carry calculus, **non-congruent Patterson homometric tiling twins** $D_A, D_B$ at $\beta = 3+\omega$ (`56`-neighbor identical Bandt–Wang graph yet $|\kappa_3| = 42 \neq 30$) separated unconditionally at **any single radial $q \neq 1$** (`m_* = 1`) and by the bispectrum, **$p$-independent Carry-Defect Commutator Law** (`HS = \sqrt{2(k+1)}`, skeleton $r \mapsto r+2 \bmod k+1$), Base-$\frac{3}{2}$ Signed Resolution-Trade Operator, two-prime $U_q$ rotation-to-shift transducer, $J T J^{-1} = T^{-1}$ double-loop time-reversal, and zero-ramification $E_8$/Leech adelic vacua.
   - **Universal Inversion, Collision-Root Uniformization, & Collatz Mixing:** Invertible $k = 2$ jet & Rohlin solenoid expression codecs (`2,700` streams, `0` collisions), **closed-form cubic curved $s=-2$ Radical-Halley** & global adelic solvable-tower completion of non-solvable $S_5$ roots (exact `mod p^{100}` in $\mathbb{Z}_{17}, \mathbb{Z}_{23}, \mathbb{Z}_{31}$), full `120`-element $S_5$ Bring fold-loop monodromy, **zero-parameter Bring Schwarzian uniformizer** $\{u, y\} = \frac{6y^2(2y^4 - 23R^4)}{25(y^4+R^4)^2}$ with exact Golden-Ratio trace $-\phi$ (`59` digits) & closed-form `{4, 2, 20}` ${}_2 F_1$ disk map, `+26`-decade multi-point Puiseux–Hermite gain, and unconditional Collatz Fourier mixing (`Paper22`/`Paper26`).
   - *Key files:* [`eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md`](theorems/eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md), [`two_prime_matrix_adic_solenoid_wheel_fusion_5d.md`](theorems/two_prime_matrix_adic_solenoid_wheel_fusion_5d.md), [`hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md`](theorems/hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md), [`collision_free_unfolding_invertible_operator_collapse_5d.md`](theorems/collision_free_unfolding_invertible_operator_collapse_5d.md), [`infinite_nested_radicals_complex_rank_inversion_5d.md`](theorems/infinite_nested_radicals_complex_rank_inversion_5d.md), [`multipoint_puiseux_collision_roots_schwarzian_uniformizer_5d.md`](theorems/multipoint_puiseux_collision_roots_schwarzian_uniformizer_5d.md), [`Paper32`](lean/Hyperops/Paper32GoldenPentagonAdicPositional5D.lean), [`Paper34`](lean/Hyperops/Paper34MetaNewtonTaylorCollapse5D.lean)–[`Paper35`](lean/Hyperops/Paper35PhiPqRadixQuadrupleFusion5D.lean).

---

## Post-Paper-21 Verified Research Atlas (79 Monographs, `Paper22`–`Paper49` Lean-Backed)

Every monograph below has a standalone zero-failure Python verification script (`scratch/verify_*.py`), with `Paper22`–`Paper49` (`28` modules, `3,411` public theorems) formalized in `sorry`-free Lean 4:

| Lean Capstone | Public Thms | Verified Source Monographs (`theorems/`) |
|---|---:|---|
| [`Paper22OpenNeedles5D.lean`](lean/Hyperops/Paper22OpenNeedles5D.lean) | 86 | [`liouvillian_wn_tower_closure_5d.md`](theorems/liouvillian_wn_tower_closure_5d.md), [`four_world_ceilings_finale_5d.md`](theorems/four_world_ceilings_finale_5d.md), [`collatz_mixing_and_metacomplexity_mcsp_5d.md`](theorems/collatz_mixing_and_metacomplexity_mcsp_5d.md), [`spacetime_ds_ads_spinor_s2_5d.md`](theorems/spacetime_ds_ads_spinor_s2_5d.md) |
| [`Paper23AbelianLawvereWn5D.lean`](lean/Hyperops/Paper23AbelianLawvereWn5D.lean) | 86 | [`abelian_mechanics_genus_g_5d.md`](theorems/abelian_mechanics_genus_g_5d.md), [`lawvere_borel_lagrange_duality_5d.md`](theorems/lawvere_borel_lagrange_duality_5d.md), [`wn_abelian_recursion_trees_padic_5d.md`](theorems/wn_abelian_recursion_trees_padic_5d.md) |
| [`Paper24MineEisensteinCyclotomic5D.lean`](lean/Hyperops/Paper24MineEisensteinCyclotomic5D.lean) | 86 | [`geometric_arithmetic_mine_5d.md`](theorems/geometric_arithmetic_mine_5d.md), [`eisenstein_bianchi_picard_ceilings_5d.md`](theorems/eisenstein_bianchi_picard_ceilings_5d.md), [`roots_of_unity_cyclotomic_multisection_5d.md`](theorems/roots_of_unity_cyclotomic_multisection_5d.md), [`higher_depth_wn_spectral_lax_rigidity_5d.md`](theorems/higher_depth_wn_spectral_lax_rigidity_5d.md) |
| [`Paper25OrbifoldsSiegelNeedles5D.lean`](lean/Hyperops/Paper25OrbifoldsSiegelNeedles5D.lean) | 95 | [`master_orbifold_monodromy_5d.md`](theorems/master_orbifold_monodromy_5d.md), [`sophomores_dream_gieseking_pipi_pade_5d.md`](theorems/sophomores_dream_gieseking_pipi_pade_5d.md), [`cyclotomic_allk_and_mphi_needles_5d.md`](theorems/cyclotomic_allk_and_mphi_needles_5d.md) |
| [`Paper26FinslerCollatzSiegel5D.lean`](lean/Hyperops/Paper26FinslerCollatzSiegel5D.lean) | 88 | [`finsler_higher_genus_s_minus_d_5d.md`](theorems/finsler_higher_genus_s_minus_d_5d.md), [`collatz_higher_order_and_spencer_5d.md`](theorems/collatz_higher_order_and_spencer_5d.md), [`siegel_h2_ramanujan_nesterenko_5d.md`](theorems/siegel_h2_ramanujan_nesterenko_5d.md) |
| [`Paper27SchanuelStaircase5D.lean`](lean/Hyperops/Paper27SchanuelStaircase5D.lean) | 88 | [`schanuel_step3_mixed_abelian_disjunctions_5d.md`](theorems/schanuel_step3_mixed_abelian_disjunctions_5d.md), [`schanuel_step4_exponential_motives_roy_5d.md`](theorems/schanuel_step4_exponential_motives_roy_5d.md) |
| [`Paper28SchwarzianOctonionicPadic5D.lean`](lean/Hyperops/Paper28SchwarzianOctonionicPadic5D.lean) | 99 | [`jet_7d_schwarzian_inverse_collapse_5d.md`](theorems/jet_7d_schwarzian_inverse_collapse_5d.md), [`octonionic_16d_cayley_plane_gyro_5d.md`](theorems/octonionic_16d_cayley_plane_gyro_5d.md), [`padic_bruhat_tits_drinfeld_gyro_5d.md`](theorems/padic_bruhat_tits_drinfeld_gyro_5d.md) |
| [`Paper29TilingsBuildingsFractals5D.lean`](lean/Hyperops/Paper29TilingsBuildingsFractals5D.lean) | 94 | [`hyperbolic_tilings_simplex_arithmetics_5d.md`](theorems/hyperbolic_tilings_simplex_arithmetics_5d.md), [`bruhat_tits_a2_building_padic_eisenstein_5d.md`](theorems/bruhat_tits_a2_building_padic_eisenstein_5d.md), [`fractal_continuous_dimension_arithmetics_5d.md`](theorems/fractal_continuous_dimension_arithmetics_5d.md) |
| [`Paper30InfinityEisensteinFusion5D.lean`](lean/Hyperops/Paper30InfinityEisensteinFusion5D.lean) | 105 | [`infinity_eisenstein_padic_fusion_5d.md`](theorems/infinity_eisenstein_padic_fusion_5d.md) (executing [`infinity_eisenstein_handoff.md`](infinity_eisenstein_handoff.md)) |
| [`Paper31SwappableCoresE8Weyl5D.lean`](lean/Hyperops/Paper31SwappableCoresE8Weyl5D.lean) | 109 | [`swappable_tiling_cores_triple_fusion_5d.md`](theorems/swappable_tiling_cores_triple_fusion_5d.md) |
| [`Paper32GoldenPentagonAdicPositional5D.lean`](lean/Hyperops/Paper32GoldenPentagonAdicPositional5D.lean) | 119 | [`golden_pentagon_shimura_cerednik_drinfeld_5d.md`](theorems/golden_pentagon_shimura_cerednik_drinfeld_5d.md), [`adic_positional_operator_algebra_5d.md`](theorems/adic_positional_operator_algebra_5d.md) (executing [`adic_positional_operator_handoff.md`](adic_positional_operator_handoff.md)) |
| [`Paper33SchlafliSiegelMPhiBeyondS25D.lean`](lean/Hyperops/Paper33SchlafliSiegelMPhiBeyondS25D.lean) | 126 | [`schlafli_continuous_pd_volumes_5d.md`](theorems/schlafli_continuous_pd_volumes_5d.md), [`irrational_p_nct_siegel_mphi_5d.md`](theorems/irrational_p_nct_siegel_mphi_5d.md), [`beyond_s2_jacobian_tropical_5d.md`](theorems/beyond_s2_jacobian_tropical_5d.md) |
| [`Paper34MetaNewtonTaylorCollapse5D.lean`](lean/Hyperops/Paper34MetaNewtonTaylorCollapse5D.lean) | 118 | [`meta_newton_halley_hensel_wn_5d.md`](theorems/meta_newton_halley_hensel_wn_5d.md), [`pointwise_taylor_bundle_collapse_5d.md`](theorems/pointwise_taylor_bundle_collapse_5d.md) |
| [`Paper35PhiPqRadixQuadrupleFusion5D.lean`](lean/Hyperops/Paper35PhiPqRadixQuadrupleFusion5D.lean) | 134 | [`phi_pq_simultaneous_transcendence_base32_5d.md`](theorems/phi_pq_simultaneous_transcendence_base32_5d.md), [`radix_tiling_solenoid_gosper_e8_cuntz_weyl_5d.md`](theorems/radix_tiling_solenoid_gosper_e8_cuntz_weyl_5d.md), [`quadruple_fusion_fractal_tile_wheel_5d.md`](theorems/quadruple_fusion_fractal_tile_wheel_5d.md) |
| [`Paper36LeechCDTDeligneSupergyro5D.lean`](lean/Hyperops/Paper36LeechCDTDeligneSupergyro5D.lean) | 116 | [`leech_24d_self_dual_weyl_golay_5d.md`](theorems/leech_24d_self_dual_weyl_golay_5d.md), [`adelic_gfunction_holonomy_catalan_gamma_5d.md`](theorems/adelic_gfunction_holonomy_catalan_gamma_5d.md), [`s_minus_7_siegel_h3_deligne_supergyro_5d.md`](theorems/s_minus_7_siegel_h3_deligne_supergyro_5d.md) |
| [`Paper37RealComplex7DRoyConjecture5D.lean`](lean/Hyperops/Paper37RealComplex7DRoyConjecture5D.lean) | 119 | [`real_7d_jacobian_orbifold_collapse_5d.md`](theorems/real_7d_jacobian_orbifold_collapse_5d.md), [`complex_7d_jacobian_igusa_kummer_collapse_5d.md`](theorems/complex_7d_jacobian_igusa_kummer_collapse_5d.md), [`roys_conjecture_fibonacci_extremal_padic_functional_5d.md`](theorems/roys_conjecture_fibonacci_extremal_padic_functional_5d.md), [`roys_conjecture_darboux_templates_n2_barrier_5d.md`](theorems/roys_conjecture_darboux_templates_n2_barrier_5d.md) |
| [`Paper38DiophantineRoyN3StrongSchanuel5D.lean`](lean/Hyperops/Paper38DiophantineRoyN3StrongSchanuel5D.lean) | 148 | [`diophantine_functional_newton_curved_taylor_5d.md`](theorems/diophantine_functional_newton_curved_taylor_5d.md), [`diophantine_hermite_pade_curved_shafer_5d.md`](theorems/diophantine_hermite_pade_curved_shafer_5d.md), [`roy_schanuel_von_neumann_newton_continuum_5d.md`](theorems/roy_schanuel_von_neumann_newton_continuum_5d.md), [`roys_conjecture_n3_cubic_extremals_templates_5d.md`](theorems/roys_conjecture_n3_cubic_extremals_templates_5d.md), [`padic_n3_roy_cubic_resultant_chains_5d.md`](theorems/padic_n3_roy_cubic_resultant_chains_5d.md) |
| [`Paper39EisensteinPattersonSolenoidHilbert5D.lean`](lean/Hyperops/Paper39EisensteinPattersonSolenoidHilbert5D.lean) | 132 | [`eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md`](theorems/eisenstein_isospectral_tiles_neighbor_reconstruction_5d.md), [`two_prime_matrix_adic_solenoid_wheel_fusion_5d.md`](theorems/two_prime_matrix_adic_solenoid_wheel_fusion_5d.md), [`hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md`](theorems/hybrid_padic_basebeta_adelic_hilbert_transforms_5d.md) |
| [`Paper40CollisionUnfoldingRadicalsBringSchwarzian5D.lean`](lean/Hyperops/Paper40CollisionUnfoldingRadicalsBringSchwarzian5D.lean) | 123 | [`collision_free_unfolding_invertible_operator_collapse_5d.md`](theorems/collision_free_unfolding_invertible_operator_collapse_5d.md), [`infinite_nested_radicals_complex_rank_inversion_5d.md`](theorems/infinite_nested_radicals_complex_rank_inversion_5d.md), [`multipoint_puiseux_collision_roots_schwarzian_uniformizer_5d.md`](theorems/multipoint_puiseux_collision_roots_schwarzian_uniformizer_5d.md) |
| [`Paper41HilbertHotelAllOrdersCrossovers5D.lean`](lean/Hyperops/Paper41HilbertHotelAllOrdersCrossovers5D.lean) – [`Paper49SuperellipticJacobianPisotADE5D.lean`](lean/Hyperops/Paper49SuperellipticJacobianPisotADE5D.lean) | 1,319 | Non-Liouville Mahler/Quasicrystal/Penrose/ADE $E_6$–$E_8$ Hotels & 4D/8D Patterson Twins; Triangular-Hermite $C_\infty=2$ & $4d_R$ Measures; Superelliptic Kummer-Orbit Cartier Delays, $r=24$ Extremality, & $100\%$ Jacobian Union-Delay; Spin-Double-Cover $2$-Adic Flows & Faà di Bruno Hopf Integrality; Curved $s=-2$ QYBE Dagger Kernels & Continuous Rank-Homotopy with Monodromy; $p$-Adic Catalan $G_p$ / Dwork–Boyarsky Crystals (`Paper41`–`Paper49`) |
| *(Pending `Paper50`)* | — | [`master_maze_six_metawalls_obstruction_atlas_5d.md`](theorems/master_maze_six_metawalls_obstruction_atlas_5d.md), [`catalan_g_gp_subhalf_holonomy_overconvergent_5d.md`](theorems/catalan_g_gp_subhalf_holonomy_overconvergent_5d.md), [`superelliptic_kummer_hodge_tate_exotic_cycles_r24_5d.md`](theorems/superelliptic_kummer_hodge_tate_exotic_cycles_r24_5d.md) |

---

## Compiled Manuscripts (Papers 1–27 — 1,216 Pages Total)

| Paper | Pages | Title | Source |
|---|---:|---|---|
| **Paper 1** | 45 | *A Lambert-$W$ deformation of the hyperoperation ladder: characterization by degeneracy preservation and strips from rank $0$ to pentation* | `paper/` |
| **Paper 2** | 49 | *Selection, wobbles, and obstructions in Construction A: rank flows, the deformed factorial hierarchy, and sharp extremal windows* | `paper2/` |
| **Paper 3** | 28 | *Rank as a variable: one degeneracy locus, five descriptions* | `paper3/` |
| **Paper 4** | 46 | *Ambient structures and calculus of a deformed arithmetic: the elliptic pencil, the $(s,q)$ generator surface, and rank-dropping differentiation* | `paper4/` |
| **Paper 5** | 50 | *Functional and Numeric Transcendence of Iterated Lambert Functions, Construction A, and the $\pi$-Tower* | `paper5_transcendence/` |
| **Paper 6** | 49 | *Higher-Order Calculus of Tetration, Pentation, and the Iterated Sophomore's Dream* | `paper6/` |
| **Paper 7** | 55 | *Below Rank Zero and Multi-Parameter Hyperoperation Geometry: $(s, q, r)$, the Elliptic $(s, u, q)$ Surface, and Integration* | `paper7/` |
| **Paper 8** | 68 | *The 5D Elliptic Master Space and Non-Commutative, Hypercomplex, and Operator Ranks* | `paper8/` |
| **Paper 9** | 51 | *Elliptic, Modular, $p$-Adic, Differential, and Transcendence Structures on the 5D Master Space* | `paper9/` |
| **Paper 10** | 52 | *Measured Growth, Iterative Calculus, Polynomial and Taylor Encodings, and Quintic Galois Geometry on the 5D Master Space* | `paper10/` |
| **Paper 11** | 47 | *Arithmetic, Primes, $\pi^\pi$ Transcendence, and Complex-Dual 7D CR Geometry on the 5D Master Space* | `paper11/` |
| **Paper 12** | 41 | *Universal Function Encodings, Boolean Circuits, Iterated Combinatorial Growth, and Algebraic Complexity on the 5D Master Space* | `paper12/` |
| **Paper 13** | 37 | *Higher-Order 5D and 7D Jet Self-Encodings, Operator Collapse Dynamics, and Heterogeneous Coordinate Systems on the 5D Master Space* | `paper13/` |
| **Paper 14** | 43 | *Transcendence Forcing, Model-Theoretic Disjunction Independence, Archimedean Zero-Estimate Barriers, and Modular/$p$-Adic $\pi^\pi$ Theory on the 5D Master Space* | `paper14/` |
| **Paper 15** | 44 | *Schanuel Hierarchies, Universal Archimedean Zero-Estimate Barriers, Adelic $p$-Curvature, and the Three-World Transcendence Rosetta Stone on the 5D Master Space* | `paper15/` |
| **Paper 16** | 39 | *Unconditional Transcendence, Polylogarithm Rodrigues Engines, Modular and Elliptic 5D Peaks, and Hypergeometric Period Groups on the 5D Master Space* | `paper16/` |
| **Paper 17** | 42 | *Algebraic and Boolean Complexity on the 5D Master Space: Quaternionic Pólya Breakdown, Shifted Laplace-Syzygy Chasms, $\mathrm{TC}^0$-SAT Contraction, and the Communication-Sparsity Ceiling for 5D-MCSP* | `paper17/` |
| **Paper 18** | 45 | *Relativistic 2D $(s, r)$ Transcendence Forcing, Non-Archimedean Three-World Ceilings, the Infinite $W_n$ Super-Root Hierarchy, and $k$-Fold Catalan–Euler–Mascheroni Tensors on the 5D Master Space* | `paper18/` |
| **Paper 19** | 47 | *Collatz Carry Cascades, Multi-Cut 5D-MCSP Collapse, Correlated $\mathrm{TC}^0$-SAT, Quaternionic 3D and Octonionic 7D Relativity, and Generalized Two-Term Transcendence Miracles on the 5D Master Space* | `paper19/` |
| **Paper 20** | 44 | *Composed Recursive Integral Transforms, Ramanujan–Gauss Nested Operators, Symplectic and Painlevé Nested-Operator ODEs, Infinite-Order 5D/7D Differential Series, and $\infty$-Jet Fixed-Point Manifolds* | `paper20/` |
| **Paper 21** | 44 | *Operator-First Number Systems, Minimal-Prior Complex Forcing, Indeterminance-Graded Hyperfields, the Ax-Free $W_n$ Super-Root Liouvillian Hierarchy, and the Four-World Algebraic-Hit Ceiling Dichotomy* | `paper21/` |
| **Paper 22** | 45 | *Unconditional Liouvillian Closure, Hopf Call-Forest Grading, and Certified Siegel-Disk Bounds for the Iterated Lambert-$W$ Hierarchy* *(Standalone Tier-1 Capstone A)* | `paper22/` |
| **Paper 23** | 48 | *The Eight-Step Arithmetic-Ceiling Ladder: Consecutive Algebraic-Hit Dichotomies Across Archimedean, Cyclotomic, Function-Field, Elliptic, and Curved $p$-Adic Worlds* *(Zenodo DOI `10.5281/zenodo.25768230`)* | `paper23/` |
| **Paper 24** | 48 | *Eisenstein Matrix-Adic Solenoids, Non-Congruent Patterson Homometric Tiling Twins, Single-Radius Radial Unfolding, and the $p$-Independent Carry-Defect Commutator Law* *(Zenodo DOI `10.5281/zenodo.25768407`)* | `paper24/` |
| **Paper 25** | 36 | *Universal Kummer-Orbit Cartier Delays, Superelliptic Class-Number and $r = 24$ Extremality Laws, Multi-Dimensional Jacobian Union-Delay, Spin-Double-Cover $2$-Adic Flows, and Faà di Bruno Hopf Integrality* *(Zenodo DOI `10.5281/zenodo.25768428`)* | `paper25/` |
| **Paper 26** | 36 | *Non-Liouville All-Orders $C^\infty$-Flat Hilbert's Hotels, Fibonacci–Tribonacci–Penrose Quasicrystal Stealth Phasons, ADE Root-Lattice Kac-Support Laws, and Infinite 2D–8D $O(d)$-Non-Congruent Patterson Twins* *(Zenodo DOI `10.5281/zenodo.25768464`)* | `paper26/` |
| **Paper 27** | 37 | *Triangular-Hermite $C_\infty = 2$ Uniformizer Irrationality Measures, Curved $s = -2$ Quantum Yang–Baxter Dagger Kernels, and Staged Geodesic-Log Continuous Rank-Homotopy with Complex-Rank Monodromy* *(Zenodo DOI `10.5281/zenodo.25768483`)* | `paper27/` |

Each paper directory contains `main.tex`, `main.pdf`, and bibliography/section sources (`paper/`–`paper3/` and `paper15/`–`paper27/` also include `NOTATION.md` contracts).

---

## Quick Start

```bash
# Lean 4 formalization (requires elan; toolchain pinned in lean/lean-toolchain)
cd lean && lake exe cache get && lake build

# Check a single Lean module
cd lean && lake env lean Hyperops/Paper33SchlafliSiegelMPhiBeyondS25D.lean

# Python verification suites (Python 3)
python3 -m venv .venv && .venv/bin/pip install mpmath sympy numpy scipy matplotlib
.venv/bin/python tests/run_all.py --fast
```

Individual post-Paper-16 verification scripts live in `scratch/verify_*.py` and run standalone (e.g., `python scratch/verify_irrational_p_nct_siegel_mphi_5d.py`).

---

## Lean 4 Formalization (`lean/Hyperops/`, 112 Modules, 5,424 Theorems, 0 `sorry`)

Package `Hyperops` on Mathlib `v4.34.0-rc2` (root module [`lean/Hyperops.lean`](lean/Hyperops.lean), `113` `.lean` files total, `109,950` total lines; detailed legacy scope notes in `lean/STATUS.md` and `lean/README.md`):

- **Core Construction A & Characterization (`14` modules):** `Basic`, `Degeneracy`, `NoGo`, `RankFlow`, `Wobble`, `LambertW`, `ConstructionA`, `DeformedFactorial`, `Inverse`, and the unconditional Theorem 4 chain in `Char/{Interfaces,Strip2,Transport,Residual,Main}.lean`.
- **Algebraic, Elliptic, Rank-Calculus & Hypercomplex Extensions (`Hyperops/Groups/`, `53` modules):** Transport, quandles, $\operatorname{Hom}(\mathbb{G}_m, \mathbb{G}_a)$, dequantized $\boxplus$ monoids, elliptic Vieta & strip-2 rigidity (`EllipticChar`, `EllipticStrip2`, `EllipticModular5D`), higher strips (`Strip34`, `Strip45`, `Pentation`, `RankMinusOne`, `RankZero`, `RankInfinity`), rank calculus, Weyl ordering/phases, non-commutative/quantum/Hilbert/Minkowski ranks, 5D collapse (`Collapse5D`, `OperatorCollapse5D`), polynomial/Taylor/quintic geometry (`TaylorPoly5D`, `Quintic5D`), Boolean complexity (`BooleanComplexity5D`), and modulo/prime structure (`ModuloPrimes5D`).
- **Papers 14–21 Capstone Modules (`Hyperops/Groups/`, `17` modules):** `Transcendence`, `PiTower`, `PiTowerTwoPoint`, `SchanuelRoute`, `GSRoute`, `PadicIntegrality`, `TranscendenceModels5D`, plus the nine Papers 15–21 flagship modules (`FrontierTranscendence5D`, `Paper15AdelicBarriers5D`, `Paper16Unconditional5D`, `Paper17Complexity5D`, `Paper18Transcendence5D`, `Paper18AnalyticAndWn5D`, `Paper19DynamicsRelativity5D`, `Paper20RecursiveCalculus5D`, `Paper21OperatorSetAndTier15D` — **686 public theorems**).
- **Post-Paper-21 Capstone Modules (`Hyperops/Paper22..49`, `28` modules — `3,411` public theorems):** `Paper22`–`Paper37` (`1,668` public theorems) plus `Paper38DiophantineRoyN3StrongSchanuel5D` (`148`), `Paper39EisensteinPattersonSolenoidHilbert5D` (`132`), `Paper40CollisionUnfoldingRadicalsBringSchwarzian5D` (`123`), `Paper41HilbertHotelAllOrdersCrossovers5D` (`122`), `Paper42MahlerHotelCatalanKatz5D` (`125`), `Paper43DworkRobbaW1UniformizerFoliation5D` (`144`), `Paper44UniformizerFoliationCartierDelay5D` (`156`), `Paper45PolygammaDworkRank8CalegariGp5D` (`139`), `Paper46PisotRootLatticeQuasicrystalHotels5D` (`110`), `Paper47CliffordTensorShuffleHopf5D` (`171`), `Paper48DaggerKernelsRankHomotopy5D` (`165`), and `Paper49SuperellipticJacobianPisotADE5D` (`187`).

---

## Repository Layout

| Path | Contents |
|---|---|
| `README.md` | Project overview, flagship results, and research atlas (this file). |
| `paper/` – `paper27/` | All 27 compiled LaTeX manuscripts (`paper5_transcendence/` is Paper 5; `1,216` pages total; 10 published on Zenodo in Wave 1). |
| `theorems/` | 219 theorem monographs, `DEFINITIONS.md` (canonical notation & provenance legend), and 21 `*_REFEREE.md` adversarial reports (`241` files total). |
| `lean/` | Lean 4 + Mathlib `Hyperops` formalization (`112` leaf modules / `113` `.lean` files, `5,424` public theorems, `109,950` lines, `0` `sorry`). |
| `tests/` | 26 `test_*.py` core numerical test suites and `tests/run_all.py` runner (`--fast` skips >3 min mpmath suites). |
| `scratch/` | 401 Python scripts including `186` standalone `verify_*.py` suites backing Papers 4–50. |
| `*_handoff.md` | Research handoff specs (`infinity_eisenstein`, `adic_positional_operator`, `cyclic_adelic_operator_algebra`, `eisenstein_matrix_adic`) executed across `Paper30`–`Paper38`. |
| `RESULTS.md`, `OPEN.md` | Structured result index and consolidated open-problem tracker (Papers 1–3 foundations; newer papers and monographs carry per-file provenance tables). |
| `research/`, `literature/` | Feasibility memos, prior-art surveys, and publisher/arXiv citation verification logs. |
| `GROUPS_ELLIPTIC_FINDINGS.md` | Early bridge note connecting Construction A to group transport and the elliptic pencil. |
| `continuous_hyperoperation_framework_checkpoint.md`, `archive/` | Historical Aug 2026 narrative checkpoint and read-only archival snapshots. |

---

## Conventions & Epistemic Provenance

- **Rank & Strips:** $H_1 = +$, $H_2 = \times$, $H_3 = \text{pow}$, $H_4 = \text{tetration}$. Construction A strips: $A_q \leftrightarrow \text{rank } 1+q$, $M_q \leftrightarrow \text{rank } 2+q$, $T_q \leftrightarrow \text{rank } 3+q$. In the collapsed 5D Master Space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$, $s$ is the curvature/shift/metric parameter ($s = 0$ flat, $s = -2$ Einstein/Riemannian, $s = -3, -4, -5$ Finsler/higher-genus, $s \to -\infty$ Tropical), $u$ is the elliptic modulus parameter, $r$ is continuous rank, and $(a, b)$ are operands.
- **Strict Epistemic Tagging:** Every claim across monographs and papers carries an explicit provenance tag — `[PROVED (unconditional)]`, `[PROVED (conditional)]`, `[PROVED (computer-assisted)]`, `[CITED]`, `[NUMERICAL]`, `[NULL]` (proved barrier/obstruction), or `[OPEN]` (preserving strict separation from unsolved conjectures such as $\mathrm{P}\neq\mathrm{NP}$, $\mathrm{VP}\neq\mathrm{VNP}$, Collatz, RH, FLT, Schanuel, $G\notin\mathbb{Q}$, $\gamma\notin\mathbb{Q}$, and $\pi^\pi\notin\overline{\mathbb{Q}}$). See [`theorems/DEFINITIONS.md`](theorems/DEFINITIONS.md) for canonical symbol conventions.

## License

This project — including the manuscripts, the Lean 4 formalization, and the Python code — is licensed under the GNU General Public License v3.0. See [LICENSE](LICENSE).
