# Notation Reference -- Zenodo Flagship Paper 27

All LaTeX sources (`main.tex`, `references.bib`, `sections/*.tex`) are strictly 7-bit ASCII and build cleanly under single-thread `pdflatex` + `bibtex`.

## Number Systems, Algebras, and Epistemic Tags
- `\R, \C, \N, \Z, \Q, \Hbb` : reals, complexes, naturals, integers, rationals, Hamilton quaternions `\mathbb{H} \cong \mathrm{Cl}(0,2)`.
- `\Qp, \Zp, \Zloc{p}` : p-adic field `\mathbb{Q}_p`, p-adic integers `\mathbb{Z}_p`, p-local integers `\mathbb{Z}_{(p)}`.
- `\Cl(p,q)` : real Clifford algebra of signature `(p,q)`; `\Cl^+(1,3) \cong \Cl(3,0)`.
- `\ep{PROVED (unconditional)}`, `\ep{PROVED (computer-assisted)}`, `\ep{CITED}`, `\ep{NUMERICAL}`, `\ep{NULL}`, `\ep{OPEN}` : strict epistemic provenance tags.

## Section 1 -- Holonomic Uniformizers, Triangular-Hermite Measures, & Foliations
- `W_1(z)` : principal branch of the Lambert W function (`y e^y = z`); `\Omega = W_1(1)`.
- `W_{1,p}(z)` : p-adic Lambert W function solving `y \exp_p(y) = z`.
- `W_2(z)` : depth-2 inverse solving `y^y = z`, i.e., `W_2(z) = e^{W_1(\ln z)}`.
- `T_1(z), U_1(z)` : curved `s=-2` inverses solving `y\tanh y = z` and `y\tan y = z`.
- `F_{\mathrm{SD}}(z) = \sum_{k \ge 1} k^{-k} z^k`, `I_{\mathrm{SD}} = F_{\mathrm{SD}}(1)` : Sophomore's Dream generating series and integral.
- `R^{(i)}(t), A_{i,j}(t)` : `(k+1)`-function Hermite Type I Pade remainders and polynomial coefficients.
- `R_{\mathrm{tri}}^{(i)}(t), A_{i,j}^{\mathrm{tri}}(t)` : triangular-profile (`m_\ell = \ell`) Hermite system achieving `C_\infty = 2`.
- `D_k = \operatorname{lcm}(1,\dots,k)`, `L_k`, `\Mcal_{k,m}` : clearing LCMs and integer multipliers.
- `\Dcal_{\exp}, \widetilde{\Dcal}_{W_1}, \Dcal_q, \Dcal_P` : polynomial foliation derivations; `L_m(\Dcal), \widetilde{L}_m(\Dcal)` : operator-power clearing denominators.

## Section 2 -- Dagger Algebraic Kernels & Curved s = -2 QYBE
- `(\Kcal_{\mathrm{dag}}, \star, \dagger)` : dagger algebraic kernel category; `\Gcal_K = K^\dagger \star K` : self-adjoint Gram kernel.
- `K_{\mathrm{Cay}}, K_{W_1}, K_{\mathrm{Dw}}, K_{\mathrm{Pat}}` : four flagship cross-space bridge kernels.
- `u \oplus_q v = (u+v)/(1 - q u v)` : curved `s = -2` formal group law (`q = -s^2`).
- `R_q(u;\eta), \check{R}_q(u;\eta) = P_{\mathrm{swap}} R_q(u;\eta)` : curved `s = -2` spectral Quantum Yang--Baxter and braid matrices.
- `B(\mathbf{u}) = (1+\mathbf{h})/s \in \mathrm{Spin}^+(1,3)` : Lorentz boost spinors in `\Cl(3,0)`.
- `P_\pm = (1 \pm \sigma_E)/2`, `L_E^{\mathrm{SL}}` : Fricke fold projectors and Zagier E Sturm--Liouville operator.
- `M_2(S), M_3(S)` : 2nd and 3rd central moment tensors of a finite lattice set `S \subset \Z^d`.

## Sections 3 & 4 -- Edge-Kernel Systems, Rank-Homotopy, & Complex-Rank Monodromy
- `F(\bx) = C \be(\bx)`, `J_F(\bx) = C D_E(\bx)` : Two-Layer Operadic Edge-Kernel Normal Form and Jacobian factorization.
- `a [r] b`, `a \uparrow\uparrow k` : rank-r hyperoperation and right-associative height-k tetration.
- `\Hcal_{\mathrm{poly}}(a,b;r)`, `\Hcal_{\mathrm{exp}}(a,b;r)`, `\Hcal_{\mathrm{geo}}(a,b;r)` : Lagrange polynomial, log-Lagrange exponential, and Lazy Monotone Staged Geodesic-Log rank kernels.
- `\Tcal_k^{\mathrm{poly}}, \Tcal_k^{\mathrm{geo}}` : recursive height-k continuous-rank towers.
- `\Delta_r(a,b) = \frac{(r-1)(r-2)}{2}(a^b - b^a)` : continuous-rank antisymmetry defect.
- `\Scal_{\mathrm{Ethan}}` : flagship 3D mixed tetration--trigonometric--exponential system.
- `h_K = \beta \eta L < 1/2`, `r_-, r_+` : Kantorovich certification parameter and existence/uniqueness radii.
- `\Ccal_F`, `\Sigma_U`, `\mu : \pi_1(U \setminus \Sigma_U, r_*) \to \mathrm{Sym}(\pi^{-1}(r_*))` : rank Riemann surface, discriminant locus, and monodromy representation.
