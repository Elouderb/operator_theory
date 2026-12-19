# Weyl–Heisenberg Operators, Positive-Operator Construction A, Non-Commuting Operator Rank, and the Elliptic / $(s,q)$ Operator Band

> *Definitions and notation:* [`theorems/DEFINITIONS.md`](DEFINITIONS.md) — this file works primarily with Strip 1 ($\mathcal{L}_1 = \{(a,b) \in \mathbb{R}_{>0}^2 : a + b = ab\}$) on positive operators $\mathrm{SPD}_n$ and Weyl–Heisenberg observables.

**Date:** 2026-12-12
**Status:** Self-contained operator-theoretic analysis of Construction A on positive self-adjoint / SPD matrices, Weyl–Heisenberg exponentials and Harper–Hofstadter spectral flow, non-commuting operator-valued rank $Q$, the elliptic Lamé Weyl commutator, and the Kubo–Ando / Löwner operator-monotonicity band $|s| \le 1$ on the $(s,q)$ surface.
**Provenance legend** (matching `theorems/DEFINITIONS.md` §1 and `theorems/lie_algebra_structure.md`):
- **`[PROVED]`** — proved in full in this file (or reduced cleanly to a named, verified Lean 4 theorem in `lean/Hyperops/Groups/` or a standard cited theorem).
- **`[CITED]`** — standard classical theorem (Bhatia, Löwner, Golden–Thompson, Hadamard, Kalf–Schmincke, Kubo–Ando, James).
- **`[NUMERICAL]`** — verified numerically in [`scratch/verify_weyl_operator_rank.py`](../scratch/verify_weyl_operator_rank.py) (double precision, deterministic seeds, exit code 0).
- **`[NULL]`** — algebraically true, but a $2$-jet tautology, universal identity, or coordinate relabelling rather than a new structural phenomenon.
- **`[OPEN]`** — not settled here.

**Sources & Lean cross-references:**
- `theorems/lie_algebra_structure.md` (§§8–9), `ROUND5_FINDINGS.md` (§17, §20, Referee pass)
- `paper4/sections/elliptic.tex`, `paper4/sections/surface.tex`
- Lean 4 (`lean/Hyperops/Groups/`): `WeylPhase.lean`, `WeylOrdering.lean`, `HilbertRank.lean`, `Hermitian.lean`, `ClockQM.lean`, `QuantumRank.lean`, `StatThread.lean`
- Numerical verification script: `scratch/verify_weyl_operator_rank.py`

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §0.2 | Honest audit of Heisenberg $H_3$ $2$-jet collapse, $q \leftrightarrow 2-q$ flip, and generic $[f(X),P]=i\hbar f'(X)$ | `[NULL]` / `[PROVED]` | Separates genuine non-commutative matrix/spectral theorems from $2$-jet tautologies already flagged in `lie_algebra_structure.md` §9. |
| §1.1 (Thm. 1.1) | Global real-analytic diffeomorphism $\Phi_q : \mathrm{SPD}_n \xrightarrow{\sim} \mathrm{Herm}_n$ ($q \in (0,1]$) & Daleckii–Krein Fréchet derivative | `[PROVED]` | $D\Phi_q(A) > 0$ globally on $(\mathrm{Herm}_n, \langle\cdot,\cdot\rangle_{\mathrm{HS}})$; $\phi_q^{-1}$ is holomorphic on the strip $\{\lvert\operatorname{Im} w\rvert < q\pi\}$; $(\mathrm{SPD}_n, A_q) \cong (\mathrm{Herm}_n, +)$. |
| §1.2 (Prop. 1.2) | Weyl exponentials $A=e^X, B=e^P$ ($[X,P]=i\hbar$): Toda/Harper–Hofstadter $\leftrightarrow$ Weyl exponential | `[PROVED]` | $A_0(e^X,e^P)=e^X+e^P$; $A_1(e^X,e^P)=e^{X+P}=e^{-i\hbar/2}e^Xe^P=e^{+i\hbar/2}e^Pe^X$ (the $\mp i\hbar/2$ BCH phase is uniquely what restores self-adjointness). |
| §1.3 (Thm. 1.3) | Exact operator & trace rank-velocity, trace–det conservation, Karamata–Lidskii sandwich, Golden–Thompson | `[PROVED]` | $\frac{d}{dq}\operatorname{Tr} A_q = \frac{1}{q}\operatorname{Tr}(a_q(C)(C-A-B))$; exact endpoint velocities $\ln\frac{\det(AB)}{\det(A+B)}$ ($q=0^+$) and $\operatorname{Tr}(C_1^2 - C_1(A+B))$ ($q=1^-$); $\sum A_q(\lambda^\downarrow,\mu^\uparrow) \le \operatorname{Tr} A_q \le \sum A_q(\lambda^\downarrow,\mu^\downarrow)$. |
| §1.4 (Thm. 1.4) | Collapse of the Operator Degeneracy Locus $\mathcal{L}_1^{\mathrm{op}}(n)$ to the commuting variety | `[PROVED]` | $A_q(A,B)$ is $q$-independent $\iff A+B = e^{\ln A + \ln B} \implies [A,B]=0$ and $(A-I)(B-I)=I$ for **every** $n \ge 1$ (6-line proof via Golden–Thompson + AM–GM + `Hermitian.degeneracy_comm`, plus explicit $n=2$ hyperbolic proof via $r\coth r$). |
| §1.5 | Spectral flow of shifted Harper–Hofstadter, discrete-torus Weyl exponentials, and truncated oscillator | `[NUMERICAL]` | Non-monotone trace flow on clock–shift models, band-gap expansion, level-spacing drift $\langle r\rangle: 0.8216 \to 0.6342$, and strictly positive Golden–Thompson gaps. |
| §2.1 (Thm. 2.1) | Ordering–velocity identity & Lambert-conjugate Hermiticity kernel | `[PROVED]` | $\Phi_Q^L(A) - \Phi_Q^{\mathrm{Weyl}}(A) = \frac{1}{2}[Q, \partial_q\Phi_q(A)]$; $\Phi_Q^L(A)$ can still be Hermitian for $[Q,A]\neq 0$ iff $A$ has a Lambert-conjugate eigenvalue pair $L(\lambda_i,\lambda_j)=1$. |
| §2.2 (Thm. 2.2) | Rank–value uncertainty & two-sided commutator equivalence | `[PROVED]` | $\Delta_\psi Q\cdot\Delta_\psi A \ge \frac{1}{2}\lvert\langle[Q,A]\rangle_\psi\rvert$; $[Q,\Phi_q(A)]=0 \iff [Q,A]=0$ quantitatively with factor $[(1-q)+q/\lambda_{\max},\, (1-q)+q/\lambda_{\min}]$. |
| §2.3 (Thm. 2.3) | Universal $2[Q]2=4$, **Global Diffeomorphism Theorem for $\Phi_Q^{\mathrm{Weyl}}$ on $0 < Q \le I$ (zero fold points!)**, non-normality, and shifted folds outside $[0,I]$ | `[PROVED]` + `[NUMERICAL]` | $D\Phi_Q^{\mathrm{Weyl}}(A) = L_Q((L_Q^{-1}-I)+M_A)$ has **strictly real positive spectrum** for every $0 \le Q \le I$ and $A \in \mathrm{SPD}_n$ (zero fold points!), and $\Phi_Q^{\mathrm{Weyl}}$ is a global diffeomorphism on $0 < Q \le I$ (Hadamard). Its symmetric part can still go negative when $\lambda_{\min}(A)<1$ (never when $A \ge I$). Folds appear only outside $[0,I]$ and are shifted by $[Q,A]$. |
| §3.1 (Thm. 3.1) | Elliptic Weyl commutator, Weierstrass Lamé operator $H_s$, and rectified momentum $P_s^{\mathrm{ell}}$ | `[PROVED]` + `[CITED]` + `[NUMERICAL]` | $[\Phi_s(X), P] = i\hbar((1-s)+s\wp(X))$; Paper 4's bijection threshold $\alpha > -e_{\min}$ is identically strict positivity of the Lamé potential AND unitary equivalence $P_s^{\mathrm{ell}} \cong -i\hbar\partial_w$ on $L^2(\mathbb{R})$. |
| §3.2 (Thm. 3.2) | Complete operator-monotonicity band $\lvert s\rvert \le 1$ & **sharp dimensional asymmetry** outside $\lvert s\rvert \le 1$ | `[PROVED]` + `[NUMERICAL]` | Operator-monotone & concave on $\mathrm{SPD}_n$ ($\forall n$) iff $\lvert s\rvert \le 1$. Below ($s < -1$): fails at $n=2$ (explicit $2\times 2$ witness at $s=-2$). **Above ($s > +1$): $S(\Phi_{s,q}) > 0$ implies $2$-monotonicity holds on ALL of $\mathrm{SPD}_2$ for EVERY $s > 1$** (no $2\times 2$ counterexample exists!), yet full operator monotonicity fails for every $s > 1$ via branch point $z_0 \in \mathbb{C}_+$, first failing at $n=3$ for $s=+2$ (explicit rational $3\times 3$ witness). |

---

## 0. Notation, Matrix-Cone Conventions, and Honest Audit Boundary

### 0.1 Standing Spaces and Conventions

- For $n \ge 1$, let $\mathrm{Herm}_n := \{H \in M_n(\mathbb{C}) : H^* = H\}$ (real vector space of dimension $n^2$) equipped with the Hilbert–Schmidt inner product $\langle H, K \rangle_{\mathrm{HS}} := \operatorname{Tr}(HK)$ and norm $\|H\|_{\mathrm{HS}} = \|H\|_F = \sqrt{\operatorname{Tr}(H^2)}$, and let $\mathrm{SPD}_n := \{A \in \mathrm{Herm}_n : A > 0\}$ be the open convex cone of strictly positive-definite Hermitian matrices.
- For $A \in \mathrm{SPD}_n$ with spectral decomposition $A = U\operatorname{diag}(\lambda_1, \dots, \lambda_n)U^*$ ($\lambda_i > 0$), functional calculus sets $f(A) := U\operatorname{diag}(f(\lambda_1), \dots, f(\lambda_n))U^*$ for any $f : (0, \infty) \to \mathbb{R}$. We denote eigenvalues in nonincreasing and nondecreasing order by $\lambda_1^\downarrow(A) \ge \dots \ge \lambda_n^\downarrow(A)$ and $\lambda_1^\uparrow(A) \le \dots \le \lambda_n^\uparrow(A)$.
- The **logarithmic mean** of $\lambda, \mu > 0$ is
  $$L(\lambda, \mu) := \begin{cases} \dfrac{\lambda - \mu}{\ln\lambda - \ln\mu}, & \lambda \neq \mu, \\ \lambda, & \lambda = \mu, \end{cases} \qquad \frac{1}{L(\lambda, \mu)} = \int_0^\infty \frac{dt}{(\lambda + t)(\mu + t)} > 0.$$
- For scalar Construction A ($q \in (0, 1)$, $\alpha = (1-q)/q$), $\phi_q(x) := (1-q)x + q\ln x$ has inverse $\phi_q^{-1}(s) = \alpha^{-1} W_0(\alpha e^{s/q})$, translation field $a_q(x) := 1/\phi_q'(x) = x/((1-q)x + q)$, and moving identity $e_q = W_0(\alpha)/\alpha = e^{-W_0(\alpha)}$. On $\mathrm{SPD}_n$, $\Phi_q(A) := (1-q)A + q\ln A$.
- Commutator and anticommutator: $[X, Y] := XY - YX$, $\{X, Y\} := XY + YX$.

### 0.2 Honest Audit Boundary: Separating Genuine Quantum/Operator Structure from `[NULL]` Tautologies

Building directly on `theorems/lie_algebra_structure.md` §9.2 and the Referee pass of `ROUND5_FINDINGS.md`, we record three items that are **algebraically true but `[NULL]`** as standalone discoveries, so that they are never inflated below:

1. **Heisenberg $H_3(\mathbb{R})$ $2$-jet collapse (`[NULL]`, `WeylPhase.lean`, `lie_algebra_structure.md` §9.2):** On the step-$2$ nilpotent Heisenberg group $H_3(\mathbb{R}) = \{I + N : N^3 = 0\}$, the identity-normalized generator $\widetilde\Phi_{s,q}(I + N) = N - \frac{q}{2}N^2$ depends *only* on the $2$-jet $\Phi''_{s,q}(1) = -q$, independent of $s$. Thus the $\tau = q/2$ quantization-ordering dictionary sees only the $2$-jet and cannot distinguish Construction A ($s=1$) from Box–Cox ($s=0$) or $\mathfrak{sl}_2$ ($s=-1$). What *is* `[PROVED]` and structural on $H_3$ is that varying $q$ shifts the central cocycle $c_\tau$ only by a $2$-coboundary (`WeylPhase.cocycle_coboundary`), while `WeylPhase.no_finite_ccr` ($\operatorname{Tr}[A,B]=0$) prevents any finite-dimensional matrix realization of $[X, P] = i\hbar I$ ($\hbar \neq 0$).
2. **Inversion flip $q \leftrightarrow 2-q$ (`[NULL]`, `WeylOrdering.lean`, `ROUND5_FINDINGS.md` Referee pass):** Under $x \mapsto 1/x$, *every* $C^2$ generator with $\Phi(1)=0, \Phi'(1)=1, \Phi''(1)=-q$ transforms to $\Psi(x) = -\Phi(1/x)$ with $\Psi''(1) = -(2-q)$, and the corresponding adjoint/Fourier swap $\tau \leftrightarrow 1 - \tau$ is textbook $\tau$-ordering theory (`[CITED]`: Shubin, Boggiatto–De Donno–Oliaro).
3. **Generic Weyl commutator (`[NULL]` as an abstract identity):** For any smooth function $f$ of position $X$ with $[X, P] = i\hbar$, the identity $[f(X), P] = i\hbar f'(X)$ is elementary. What is specific in Part III (§3.1) is the *identification* of $\Phi_s'(X)$ with the Weierstrass Lamé potential $(1-s) + s\wp(X)$ and the exact coincidence of Paper 4's bijection threshold $\alpha > -e_{\min}$ with both strict potential positivity and unitary rectification of $P_s^{\mathrm{ell}}$.

By contrast, everything proved in Parts I–III below—non-commutative Fréchet derivatives, Golden–Thompson collapse of $\mathcal{L}_1^{\mathrm{op}}$, global diffeomorphism of $\Phi_Q^{\mathrm{Weyl}}$ on $0 < Q \le I$, and the dimensional asymmetry between $s < -1$ and $s > +1$—goes strictly beyond $2$-jets and depends on the full nonlinear operator calculus on $\mathrm{SPD}_n$.

---

## Part I — Construction A on Positive Operators & the Harper–Hofstadter $\leftrightarrow$ Weyl-Exponential Deformation

### 1.1 Global Real-Analytic Diffeomorphism and Fréchet Derivative on $\mathrm{SPD}_n$

**Theorem 1.1 (Global SPD diffeomorphism and transported group law; `[PROVED]`).**
*Fix $n \ge 1$ and $q \in (0, 1]$. Define $\Phi_q : \mathrm{SPD}_n \to \mathrm{Herm}_n$ by $\Phi_q(A) := (1-q)A + q\ln A$.*
1. *(Global real-analytic diffeomorphism)* *$\Phi_q : \mathrm{SPD}_n \xrightarrow{\sim} \mathrm{Herm}_n$ is a global real-analytic diffeomorphism, with inverse $\Phi_q^{-1}(Y) = \phi_q^{-1}(Y)$ given by functional calculus of $\phi_q^{-1}(w) = \alpha^{-1}W_0(\alpha e^{w/q})$ for $q \in (0, 1)$ (and $\Phi_1^{-1}(Y) = e^Y$).*
2. *(Exact Fréchet derivative & strict HS positivity)* *For every $A \in \mathrm{SPD}_n$ and $H \in \mathrm{Herm}_n$,*
   $$D\Phi_q(A)[H] = (1-q)H + q\int_0^\infty (A + tI)^{-1} H (A + tI)^{-1}\,dt. \tag{1.1}$$
   *In any unitary eigenbasis $A = U\operatorname{diag}(\lambda_1, \dots, \lambda_n)U^*$ with $\widetilde H := U^* H U$,*
   $$\bigl(U^* D\Phi_q(A)[H] U\bigr)_{ij} = \phi_q^{[1]}(\lambda_i, \lambda_j)\,\widetilde H_{ij}, \qquad \phi_q^{[1]}(\lambda_i, \lambda_j) = (1-q) + \frac{q}{L(\lambda_i, \lambda_j)} > 0. \tag{1.2}$$
   *Consequently, $D\Phi_q(A)$ is a self-adjoint, strictly positive-definite linear operator on $(\mathrm{Herm}_n, \langle\cdot,\cdot\rangle_{\mathrm{HS}})$ satisfying*
   $$\left((1-q) + \frac{q}{\lambda_{\max}(A)}\right)\|H\|_{\mathrm{HS}}^2 \;\le\; \bigl\langle H, D\Phi_q(A)[H] \bigr\rangle_{\mathrm{HS}} \;\le\; \left((1-q) + \frac{q}{\lambda_{\min}(A)}\right)\|H\|_{\mathrm{HS}}^2. \tag{1.3}$$
3. *(Transported abelian Lie group & endpoint limits)* *For $q \in (0, 1]$,*
   $$A_q(A, B) := \Phi_q^{-1}\bigl(\Phi_q(A) + \Phi_q(B)\bigr) \qquad (A, B \in \mathrm{SPD}_n)$$
   *defines a real-analytic, associative, commutative, unitarily equivariant ($A_q(UAU^*, UBU^*) = U A_q(A,B) U^*$) abelian Lie group structure on $\mathrm{SPD}_n$ isomorphic via $\Phi_q$ to $(\mathrm{Herm}_n, +)$, with neutral element $e_q I$ and inverse $\iota_q(A) = \Phi_q^{-1}(-\Phi_q(A))$. Moreover, for every fixed $A, B \in \mathrm{SPD}_n$,*
   $$\lim_{q \to 0^+} A_q(A, B) = A + B, \qquad \lim_{q \to 1^-} A_q(A, B) = e^{\ln A + \ln B}. \tag{1.4}$$

*Proof.*
- **(1) Bijectivity & real-analyticity:** Since $\phi_q : (0, \infty) \xrightarrow{\sim} \mathbb{R}$ is a strictly increasing bijection, functional calculus on spectral projections immediately gives $\Phi_q(\Phi_q^{-1}(Y)) = Y$ and $\Phi_q^{-1}(\Phi_q(A)) = A$ for all $A \in \mathrm{SPD}_n, Y \in \mathrm{Herm}_n$. For real-analyticity: $\phi_q(z) = (1-q)z + q\ln z$ is holomorphic on $\mathbb{C} \setminus (-\infty, 0] \supset \sigma(A)$, so Riesz–Dunford functional calculus $\Phi_q(A) = \frac{1}{2\pi i}\oint_\Gamma \phi_q(z)(zI - A)^{-1}\,dz$ (with $\Gamma \subset \{\operatorname{Re} z > 0\}$) proves $\Phi_q$ is real-analytic on $\mathrm{SPD}_n$. For $\Phi_q^{-1}$ ($q \in (0, 1)$): if $w = u + iv$ lies in the open horizontal strip $S_q := \{|\operatorname{Im} w| < q\pi\}$, then $\arg(\alpha e^{w/q}) = v/q \in (-\pi, \pi)$, so $\alpha e^{w/q} \notin (-\infty, 0] \supset (-\infty, -1/e]$. Because $W_0$ is holomorphic on $\mathbb{C} \setminus (-\infty, -1/e]$, $\phi_q^{-1}(w) = \alpha^{-1} W_0(\alpha e^{w/q})$ is holomorphic on the entire strip $S_q \supset \mathbb{R}$. Applying Riesz–Dunford functional calculus on a contour inside $S_q$ enclosing $\sigma(Y) \subset \mathbb{R}$ proves $\Phi_q^{-1}$ is real-analytic on all of $\mathrm{Herm}_n$. (At $q = 1$, $\exp$ is entire.)
- **(2) Fréchet derivative:** From the classical resolvent representation $\ln A = \int_0^\infty \bigl((1+t)^{-1}I - (A + tI)^{-1}\bigr)\,dt$ and the resolvent derivative $D(A+tI)^{-1}[H] = -(A+tI)^{-1} H (A+tI)^{-1}$, differentiating under the convergent integral gives
  $$D\ln(A)[H] = \int_0^\infty (A + tI)^{-1} H (A + tI)^{-1}\,dt,$$
  yielding (1.1). Conjugating by $U$ (where $U^* A U = \operatorname{diag}(\lambda_1, \dots, \lambda_n)$) evaluates the $(i,j)$ entry as
  $$(1-q)\widetilde H_{ij} + q\widetilde H_{ij}\int_0^\infty \frac{dt}{(\lambda_i + t)(\lambda_j + t)} = \left((1-q) + \frac{q}{L(\lambda_i, \lambda_j)}\right)\widetilde H_{ij},$$
  confirming the Daleckii–Krein divided-difference formula (1.2). Since $\lambda_{\min}(A) \le L(\lambda_i, \lambda_j) \le \lambda_{\max}(A)$, taking the Hilbert–Schmidt inner product with $H$ yields
  $$\langle H, D\Phi_q(A)[H] \rangle_{\mathrm{HS}} = \sum_{i,j=1}^n \phi_q^{[1]}(\lambda_i, \lambda_j)\,|\widetilde H_{ij}|^2,$$
  which establishes self-adjointness and both inequalities in (1.3).
- **(3) Group law & endpoint limits:** Associativity, commutativity, identity $e_q I = \Phi_q^{-1}(0)$, inverse, and unitary equivariance follow immediately from transport of $(\mathrm{Herm}_n, +)$ via the unitarily equivariant diffeomorphism $\Phi_q$. For $q \to 0^+$: $Y_q := \Phi_q(A) + \Phi_q(B) \to A + B \in \mathrm{SPD}_n$. Let $[m, M] \subset (0, \infty)$ contain $\sigma(A + B)$ in its interior; for $y \in [m, M]$ and $q \in (0, 1/2)$, $x = \phi_q^{-1}(y)$ satisfies $(1-q)x + q\ln x = y$. Since $x$ stays uniformly bounded in $[m/2, 2M]$ for small $q$ (at $x = m/2$, $\phi_q(m/2) \to m/2 < m$; at $x = 2M$, $\phi_q(2M) \to 2M > M$), we get $|x - y| = \frac{q}{1-q}|x - \ln x| = O(q)$ uniformly on $[m, M]$. Hence $\Phi_q^{-1}(Y_q) \to A + B$ as $q \to 0^+$. Similarly, as $q \to 1^-$, $Y_q \to \ln A + \ln B$ and $\phi_q^{-1}(y) \to e^y$ uniformly on compact subsets of $\mathbb{R}$, giving $A_q(A, B) \to e^{\ln A + \ln B}$. $\blacksquare$

*Remark 1.1a (Contrast with `Hermitian.lean` matrix trilemma).* Theorem 1.1 does *not* violate the matrix trilemma (`ROUND5_FINDINGS.md` §20, `Hermitian.lean`: `polarize_jordan`): $A_q$ is smooth, associative, and commutative on $\mathrm{SPD}_n$, with $A_1(A, B) = e^{\ln A + \ln B}$ extending $\times$ on commuting pairs, precisely because its left translations $B \mapsto A_q(A, B)$ are **nonlinear** (transported by $\Phi_q$).

---

### 1.2 Weyl Exponentials $A = e^X$, $B = e^P$: Harper–Hofstadter / Toda $\leftrightarrow$ Weyl-Symmetrized Exponential

**Proposition 1.2 (Weyl exponential endpoints and BCH self-adjointness phase; `[PROVED]`).**
1. *(Finite-dimensional Hermitian pair)* *For any $X, P \in \mathrm{Herm}_n$, setting $A := e^X \in \mathrm{SPD}_n$ and $B := e^P \in \mathrm{SPD}_n$, the Construction A path $q \mapsto A_q(e^X, e^P)$ smoothly deforms the additive exponential Hamiltonian into the log-Euclidean exponential:*
   $$A_0(e^X, e^P) = e^X + e^P, \qquad A_1(e^X, e^P) = e^{X + P}. \tag{1.5}$$
2. *(Weyl–Heisenberg CCR $[X, P] = i\hbar$)* *Whenever $X, P$ satisfy the canonical commutation relation $[X, P] = i\hbar$ with central $i\hbar$ (in the Weyl algebra or on the common analytic-vector domain of $(X, P)$ in $L^2(\mathbb{R})$, where $e^X e^P = e^{i\hbar} e^P e^X$ formally; recall by `WeylPhase.no_finite_ccr` that no finite-dimensional matrices satisfy $[X, P] = i\hbar I$ for $\hbar \neq 0$), the Baker–Campbell–Hausdorff formula gives*
   $$A_0(e^X, e^P) = e^X + e^P \qquad\text{(open relativistic Toda / 2-term Harper–Hofstadter operator)},$$
   $$A_1(e^X, e^P) = e^{X + P} = e^{-\frac{i\hbar}{2}} e^X e^P = e^{+\frac{i\hbar}{2}} e^P e^X \qquad\text{(Weyl-symmetrized exponential)}. \tag{1.6}$$
   *Moreover, $e^X e^P$ itself is not self-adjoint when $\hbar \notin 2\pi\mathbb{Z}$ (since $(e^X e^P)^* = e^P e^X = e^{-i\hbar} e^X e^P$), and the exact BCH phase factor $e^{-i\hbar/2}$ is the unique unimodular factor (up to sign $\pm 1$, fixed to $+1$ by positivity) making $e^{-i\hbar/2} e^X e^P$ positive self-adjoint.*

*Proof.*
(1) Immediate from Theorem 1.1(3) since $\ln(e^X) = X$ and $\ln(e^P) = P$.
(2) Because $[X, [X, P]] = [P, [X, P]] = 0$, the BCH series truncates at second order:
$$e^X e^P = e^{X + P + \frac{1}{2}[X, P]} = e^{+\frac{i\hbar}{2}} e^{X + P}, \qquad e^P e^X = e^{X + P - \frac{1}{2}[X, P]} = e^{-\frac{i\hbar}{2}} e^{X + P},$$
whence $e^{X+P} = e^{-i\hbar/2} e^X e^P = e^{+i\hbar/2} e^P e^X$. Taking adjoints of $e^{i\theta} e^X e^P$ gives $e^{-i\theta} e^P e^X = e^{-i\theta - i\hbar} e^X e^P$, which equals $e^{i\theta} e^X e^P$ iff $e^{2i\theta} = e^{-i\hbar}$, i.e., $e^{i\theta} = \pm e^{-i\hbar/2}$; positivity selects $+e^{-i\hbar/2}$. $\blacksquare$

*(Sign check: with $[X, P] = +i\hbar$, the product $e^X e^P = 1 + X + P + \frac{1}{2}X^2 + XP + \frac{1}{2}P^2 + \cdots$ exceeds $e^{X+P}$ by $+\frac{1}{2}[X, P] = +\frac{i\hbar}{2}$ at quadratic order, so $e^{X+P} = e^{-i\hbar/2} e^X e^P = e^{+i\hbar/2} e^P e^X$. If the opposite convention $[X, P] = -i\hbar$ is used, the signs $\mp i\hbar/2$ reverse.)*

---

### 1.3 Exact Operator & Trace Rank-Velocity, Conservation Law, and Golden–Thompson / Majorization Bounds

**Theorem 1.3 (Operator rank-velocity, trace velocity, and spectral bounds; `[PROVED]`).**
*Fix $A, B \in \mathrm{SPD}_n$ and let $C(q) := A_q(A, B)$ for $q \in (0, 1)$, with $C(0) := A + B$ and $C(1) := e^{\ln A + \ln B}$.*
1. *(Exact operator rank-velocity equation)* *For every $q \in (0, 1)$,*
   $$D\Phi_q(C(q))\bigl[C'(q)\bigr] = (\ln A - A) + (\ln B - B) - (\ln C(q) - C(q)) = \frac{1}{q}\bigl(C(q) - A - B\bigr) = \frac{1}{1-q}\bigl(\ln A + \ln B - \ln C(q)\bigr). \tag{1.7}$$
2. *(Exact trace rank-velocity & endpoint derivatives)* *With $a_q(C) := (\Phi_q'(C))^{-1} = C\bigl((1-q)C + qI\bigr)^{-1}$ (the Kubo–Ando harmonic translation field of `Hermitian.harmonic_field` and `QuantumRank.aq`),*
   $$\frac{d}{dq}\operatorname{Tr} A_q(A, B) = \frac{1}{q}\operatorname{Tr}\!\Bigl[a_q(C(q))\bigl(C(q) - A - B\bigr)\Bigr] = \frac{1}{1-q}\operatorname{Tr}\!\Bigl[a_q(C(q))\bigl(\ln A + \ln B - \ln C(q)\bigr)\Bigr], \tag{1.8}$$
   *with exact one-sided endpoint velocities:*
   $$\left.\frac{d}{dq}\operatorname{Tr} A_q(A, B)\right|_{q=0^+} = \ln\frac{\det(A)\det(B)}{\det(A + B)}, \qquad \left.\frac{d}{dq}\operatorname{Tr} A_q(A, B)\right|_{q=1^-} = \operatorname{Tr}\!\Bigl[C(1)^2 - C(1)(A + B)\Bigr]. \tag{1.9}$$
3. *(Exact trace–determinant conservation & AM–GM lower bound)* *For every $q \in [0, 1]$,*
   $$(1-q)\operatorname{Tr} A_q(A, B) + q\ln\det A_q(A, B) = (1-q)\operatorname{Tr}(A + B) + q\ln\det(AB), \tag{1.10}$$
   *and consequently*
   $$\frac{1}{n}\operatorname{Tr} A_q(A, B) \;\ge\; \phi_q^{-1}\!\left((1-q)\frac{\operatorname{Tr}(A+B)}{n} + q\ln\bigl(\det(AB)^{1/n}\bigr)\right). \tag{1.11}$$
4. *(Karamata–Lidskii majorization sandwich & Golden–Thompson bound)* *For every $q \in (0, 1]$,*
   $$\sum_{i=1}^n A_q\bigl(\lambda_i^\downarrow(A),\, \lambda_i^\uparrow(B)\bigr) \;\le\; \operatorname{Tr} A_q(A, B) \;\le\; \sum_{i=1}^n A_q\bigl(\lambda_i^\downarrow(A),\, \lambda_i^\downarrow(B)\bigr). \tag{1.12}$$
   *Equality holds on the right (resp. left) **if and only if** $A$ and $B$ are simultaneously unitarily diagonalizable with eigenvalues ordered co-monotonely (resp. anti-monotonely); in particular, both inequalities are **strict** whenever $[A, B] \neq 0$. At $q = 1$, Golden–Thompson (`[CITED]`: Bhatia Thm. IX.3.7) refines the upper bound to*
   $$\operatorname{Tr} A_1(A, B) = \operatorname{Tr}\bigl(e^{\ln A + \ln B}\bigr) \;\le\; \operatorname{Tr}(AB) \;\le\; \sum_{i=1}^n \lambda_i^\downarrow(A)\lambda_i^\downarrow(B), \tag{1.13}$$
   *with $\operatorname{Tr} A_1(A, B) < \operatorname{Tr}(AB)$ strictly whenever $[A, B] \neq 0$.*

*Proof.*
- **(1):** Differentiating $(1-q)C(q) + q\ln C(q) = (1-q)(A+B) + q(\ln A + \ln B)$ with respect to $q$ gives $D\Phi_q(C)[C'] = (\ln A + \ln B - \ln C) + (C - A - B)$. From the defining relation, $(1-q)(C - A - B) = q(\ln A + \ln B - \ln C)$; substituting eliminates either term and yields (1.7).
- **(2):** Because $D\Phi_q(C)$ is self-adjoint on $(\mathrm{Herm}_n, \langle\cdot,\cdot\rangle_{\mathrm{HS}})$,
  $$\frac{d}{dq}\operatorname{Tr} C(q) = \langle I, C'(q) \rangle_{\mathrm{HS}} = \bigl\langle (D\Phi_q(C))^{-1}[I],\, D\Phi_q(C)[C'(q)] \bigr\rangle_{\mathrm{HS}}.$$
  Since $I$ commutes with $C$, (1.2) gives $D\Phi_q(C)[I] = \Phi_q'(C) = (1-q)I + qC^{-1}$, so $(D\Phi_q(C))^{-1}[I] = (\Phi_q'(C))^{-1} = a_q(C)$, proving (1.8). Letting $q \to 0^+$ in the second form of (1.8) uses $a_0(A+B) = I$ and $\operatorname{Tr}(\ln A + \ln B - \ln(A+B)) = \ln(\det A\det B / \det(A+B))$. Letting $q \to 1^-$ in the first form uses $a_1(C(1)) = C(1)$, giving (1.9).
- **(3):** Taking the trace of $\Phi_q(C(q)) = \Phi_q(A) + \Phi_q(B)$ and using $\operatorname{Tr}\ln M = \ln\det M$ gives (1.10). By AM–GM on the positive eigenvalues of $C(q)$, $\ln\det C(q) \le n\ln(\operatorname{Tr} C(q)/n)$; substituting into (1.10), dividing by $n$, and applying the strictly increasing function $\phi_q^{-1}$ gives (1.11).
- **(4):** Set $X := \Phi_q(A)$, $Y := \Phi_q(B) \in \mathrm{Herm}_n$. Because $\phi_q$ is strictly increasing, $\lambda_i^\downarrow(X) = \phi_q(\lambda_i^\downarrow(A))$ and $\lambda_i^{\downarrow/\uparrow}(Y) = \phi_q(\lambda_i^{\downarrow/\uparrow}(B))$. By the Lidskii–Wielandt / Ky Fan majorization inequalities (`[CITED]`: Bhatia Thm. III.4.1),
  $$\lambda^\downarrow(X) + \lambda^\uparrow(Y) \;\prec\; \lambda^\downarrow(X + Y) \;\prec\; \lambda^\downarrow(X) + \lambda^\downarrow(Y).$$
  Since $\phi_q''(x) = -q/x^2 < 0$ for every $q \in (0, 1]$, $\phi_q$ is strictly concave, hence $\phi_q^{-1}$ is **strictly convex** on $\mathbb{R}$. By Karamata's majorization inequality for strictly convex functions (`[CITED]`: Bhatia Thm. II.3.1),
  $$\sum_{i=1}^n \phi_q^{-1}\bigl(\lambda_i^\downarrow(X) + \lambda_i^\uparrow(Y)\bigr) \;\le\; \sum_{i=1}^n \phi_q^{-1}\bigl(\lambda_i^\downarrow(X+Y)\bigr) = \operatorname{Tr} A_q(A, B) \;\le\; \sum_{i=1}^n \phi_q^{-1}\bigl(\lambda_i^\downarrow(X) + \lambda_i^\downarrow(Y)\bigr),$$
  which is (1.12). Strict convexity of $\phi_q^{-1}$ forces equality on the right iff $\lambda^\downarrow(X+Y) = \lambda^\downarrow(X) + \lambda^\downarrow(Y)$. Inducting on top eigenvectors ($\langle v_1, (X+Y)v_1\rangle = \lambda_1(X) + \lambda_1(Y) \implies X v_1 = \lambda_1(X)v_1$ and $Y v_1 = \lambda_1(Y)v_1$) shows this holds iff $X, Y$ (equivalently $A, B$) share a co-monotone orthonormal eigenbasis (and analogously for the left bound). At $q = 1$, (1.13) is Golden–Thompson plus von Neumann's trace inequality, with strictness for $[A, B] \neq 0$ (`[CITED]`: Petz 1988; So 1992). $\blacksquare$

*Numerical verification (`verify_weyl_operator_rank.py`, Test 1):* On random non-commuting $A, B \in \mathrm{SPD}_4$, $\Phi_q^{-1}(\Phi_q(A)) = A$ holds to $2.38 \times 10^{-14}$; (1.1), (1.7), (1.8) match finite differences to $10^{-8}$–$10^{-9}$; (1.10) holds to $2.75 \times 10^{-14}$; both endpoint formulas (1.9) and the majorization sandwich (1.12) hold across all tested $q \in (0, 1)$.

---

### 1.4 Collapse of the Operator Degeneracy Locus $\mathcal{L}_1^{\mathrm{op}}$ to the Commuting Variety

In `Hermitian.lean` (`degeneracy_comm`), it is proved that $A + B = AB$ forces $[A, B] = 0$. On $\mathrm{SPD}_n$, however, the rank-$1$ endpoint of Construction A is $A_1(A, B) = e^{\ln A + \ln B}$ rather than the non-Hermitian product $AB$. A priori, one might wonder whether the Hermitian log-Euclidean degeneracy equation $A + B = e^{\ln A + \ln B}$ admits **non-commuting** solutions (which would yield $q$-independent non-commuting pairs for Construction A). The following theorem proves unconditionally in **every** dimension $n \ge 1$ that **no non-commuting solutions exist**.

**Theorem 1.4 (Complete collapse of $\mathcal{L}_1^{\mathrm{op}}(n)$; `[PROVED]`).**
*Fix $n \ge 1$ and define the **operator Strip-1 degeneracy locus** by*
$$\mathcal{L}_1^{\mathrm{op}}(n) := \bigl\{(A, B) \in \mathrm{SPD}_n^2 : A_q(A, B) \text{ is independent of } q \in [0, 1]\bigr\}.$$
1. *(Equivalence with log-Euclidean degeneracy and operator bounds)* *For $(A, B) \in \mathrm{SPD}_n^2$, the following are equivalent:*
   - *(a) $(A, B) \in \mathcal{L}_1^{\mathrm{op}}(n)$;*
   - *(b) $A_{q_1}(A, B) = A_{q_2}(A, B)$ for some two distinct $q_1 \neq q_2$ in $[0, 1]$;*
   - *(c) $A + B = e^{\ln A + \ln B}$ (equivalently, $\ln(A + B) = \ln A + \ln B$).*
   *Every pair satisfying (c) automatically obeys $A > I$, $B > I$, and $A + B \ge 4I$.*
2. *(Global commutation theorem for all $n \ge 1$)* *Every $(A, B) \in \mathrm{SPD}_n^2$ satisfying $A + B = e^{\ln A + \ln B}$ **must commute** and satisfy $A + B = AB$. Consequently,*
   $$\mathcal{L}_1^{\mathrm{op}}(n) = \bigl\{(A, B) \in \mathrm{SPD}_n^2 : [A, B] = 0,\ (A - I)(B - I) = I\bigr\}. \tag{1.14}$$
   *In particular, no non-commuting pair $(A, B) \in \mathrm{SPD}_n^2$ can ever have a $q$-independent Construction A trajectory.*
3. *(Direct geometric obstruction in $n = 2$)* *For $A = e^X, B = e^Y \in \mathrm{SPD}_2$ written in Pauli coordinates $X = x_0 I + \vec r_1 \cdot \vec\sigma$, $Y = y_0 I + \vec r_2 \cdot \vec\sigma$ ($r_i = \|\vec r_i\|$, $R = \|\vec r_1 + \vec r_2\|$), $[X, Y] \neq 0$ reduces $e^X + e^Y = e^{X+Y}$ to the single scalar equation $r_1\coth r_1 + r_2\coth r_2 = R\coth R$, which is impossible because $r \mapsto r\coth r$ is strictly increasing and strictly subadditive on $(0, \infty)$.*

*Proof.*
- **(1):** If $C := A + B = e^{\ln A + \ln B}$, then $\ln C = \ln A + \ln B$, so for every $q \in [0, 1]$,
  $$\Phi_q(C) = (1-q)C + q\ln C = (1-q)(A+B) + q(\ln A + \ln B) = \Phi_q(A) + \Phi_q(B),$$
  hence $A_q(A, B) = C$ for all $q \in [0, 1]$. Conversely, if $A_{q_1}(A, B) = A_{q_2}(A, B) =: C$ for $q_1 \neq q_2$, then $(1-q_k)(C - A - B) + q_k(\ln C - \ln A - \ln B) = 0$ ($k = 1, 2$); since $\det\begin{pmatrix}1-q_1 & q_1 \\ 1-q_2 & q_2\end{pmatrix} = q_2 - q_1 \neq 0$, both $C = A + B$ and $\ln C = \ln A + \ln B$ follow. For the operator bounds: since $A + B > A$ and $\ln$ is strictly operator monotone, $\ln A + \ln B = \ln(A + B) > \ln A \implies \ln B > 0 \implies B > I$ (and symmetrically $A > I$). By operator concavity of $\ln$, $\ln((A+B)/2) \ge \frac{1}{2}(\ln A + \ln B) = \frac{1}{2}\ln(A + B)$, so $\frac{1}{2}\ln(A+B) \ge (\ln 2)I$, i.e. $\ln(A + B) \ge (\ln 4)I$, hence $\lambda_{\min}(A + B) \ge 4$ and $A + B \ge 4I$.
- **(2) General-$n$ proof (Golden–Thompson + AM–GM):** Let $X := \ln A \in \mathrm{Herm}_n$ and $Y := \ln B \in \mathrm{Herm}_n$, so $e^X + e^Y = e^{X+Y}$. Multiply on the left by $e^{-(X+Y)}$ and take the trace:
  $$n = \operatorname{Tr}(I) = \operatorname{Tr}\!\Bigl(e^{-(X+Y)}(e^X + e^Y)\Bigr) = \operatorname{Tr}\bigl(e^{-(X+Y)} e^X\bigr) + \operatorname{Tr}\bigl(e^{-(X+Y)} e^Y\bigr).$$
  Applying the Golden–Thompson inequality $\operatorname{Tr}(e^U e^V) \ge \operatorname{Tr}(e^{U+V})$ (`[CITED]`: Bhatia Thm. IX.3.7; note that only the weak inequality is needed, not its equality characterization) twice—first with $(U, V) = (-(X+Y), X)$ and then with $(U, V) = (-(X+Y), Y)$—yields
  $$\operatorname{Tr}\bigl(e^{-(X+Y)} e^X\bigr) \ge \operatorname{Tr}(e^{-Y}) = \operatorname{Tr}(B^{-1}), \qquad \operatorname{Tr}\bigl(e^{-(X+Y)} e^Y\bigr) \ge \operatorname{Tr}(e^{-X}) = \operatorname{Tr}(A^{-1}).$$
  Summing gives
  $$\operatorname{Tr}\bigl(A^{-1} + B^{-1}\bigr) \;\le\; n. \tag{1.15}$$
  On the other hand, set $M := A^{-1} + B^{-1} \in \mathrm{SPD}_n$. Since $A M B = A(A^{-1} + B^{-1})B = B + A = e^{X+Y}$, taking determinants gives
  $$\det(A)\det(M)\det(B) = \det(e^{X+Y}) = e^{\operatorname{Tr}(X+Y)} = e^{\operatorname{Tr} X} e^{\operatorname{Tr} Y} = \det(A)\det(B),$$
  whence $\det(M) = 1$. Applying the arithmetic–geometric mean inequality to the positive eigenvalues $\mu_1, \dots, \mu_n > 0$ of $M$,
  $$\operatorname{Tr}(M) = \sum_{i=1}^n \mu_i \;\ge\; n\left(\prod_{i=1}^n \mu_i\right)^{1/n} = n\,\det(M)^{1/n} = n. \tag{1.16}$$
  Combining (1.15) and (1.16) forces equality in AM–GM: $\mu_1 = \dots = \mu_n = 1$, so $M = A^{-1} + B^{-1} = I$. Multiplying on the left by $A$ and on the right by $B$ gives $A + B = AB$, i.e. $(A - I)(B - I) = I$. By `Hermitian.degeneracy_comm` (left inverses of square matrices are right inverses), $(B - I)(A - I) = I$, hence $BA = A + B = AB$ and $[A, B] = 0$.
- **(3) Direct $n = 2$ proof:** Since $(\vec v\cdot\vec\sigma)^2 = \|\vec v\|^2 I$, we have $e^{v_0 I + \vec v\cdot\vec\sigma} = e^{v_0}(\cosh\|\vec v\|\,I + \operatorname{sinhc}(\|\vec v\|)\,\vec v\cdot\vec\sigma)$ where $\operatorname{sinhc}(t) := (\sinh t)/t$. If $[X, Y] \neq 0$, then $\vec r_1, \vec r_2 \in \mathbb{R}^3$ are linearly independent (so $r_1, r_2 > 0$ and $R = \|\vec r_1 + \vec r_2\| < r_1 + r_2$). Equating the traceless parts of $e^X + e^Y = e^{X+Y}$ gives $e^{-y_0} = \operatorname{sinhc}(R)/\operatorname{sinhc}(r_1)$ and $e^{-x_0} = \operatorname{sinhc}(R)/\operatorname{sinhc}(r_2)$. Substituting into the scalar ($I$) part divided by $e^{x_0+y_0}$ produces $r_1\coth r_1 + r_2\coth r_2 = R\coth R$. However, $(r\coth r)' = (\sinh(2r) - 2r)/(2\sinh^2 r) > 0$ and $\coth$ is strictly decreasing on $(0, \infty)$, so
  $$R\coth R < (r_1 + r_2)\coth(r_1 + r_2) = r_1\coth(r_1+r_2) + r_2\coth(r_1+r_2) < r_1\coth r_1 + r_2\coth r_2,$$
  a contradiction. $\blacksquare$

*Numerical cross-check (`verify_weyl_operator_rank.py`, Test 2):* Minimizing the scale-free logarithmic residual $\|\ln(e^X + e^Y) - (X + Y)\|_F$ subject to $\|[X, Y]\|_F \ge \delta$ ($\delta \in \{0.05, 0.25\}$) over real symmetric ($n = 2, 3, 4$) and complex Hermitian ($n = 3$) matrices confirms the residual stays bounded strictly away from zero in every case ($\ge 3.08\times 10^{-3}$ at $\delta=0.05$ and $\ge 1.85\times 10^{-2}$ at $\delta=0.25$).

---

### 1.5 Numerical Spectral Flow of Weyl / Harper–Hofstadter and Truncated Oscillator Operators `[NUMERICAL]`

All computations below are from `scratch/verify_weyl_operator_rank.py` (Test 3).

#### Model 3A: Shifted Harper–Hofstadter Operator on the Finite Quantum Torus
For $U_N V_N = e^{2\pi i p/N} V_N U_N$ ($U_N = \operatorname{diag}(e^{2\pi i p k/N})$, $V_N |k\rangle = |k-1 \bmod N\rangle$) and shift $c = 2.5 > 2$, set $A := cI + U_N + U_N^* \in \mathrm{SPD}_N$ and $B := cI + V_N + V_N^* \in \mathrm{SPD}_N$. At $q = 0$, $A_0(A, B) = 2cI + U_N + U_N^* + V_N + V_N^*$ is the shifted Harper–Hofstadter Hamiltonian at magnetic flux $\phi = p/N$.

| Flux $p/N$ ($N$) | $q$ | $\lambda_{\min}$ | $\lambda_{\max}$ | Spectral Width | Max Gap | $\operatorname{Tr}(A_q)$ | $\det(A_q)^{1/N}$ |
|---|---:|---:|---:|---:|---:|---:|---:|
| $1/3$ ($N=12$) | $0.00$ | $2.55051$ | $7.73205$ | $5.18154$ | $2.44949$ | $60.00000$ | $4.59454$ |
| | $0.25$ | $2.27289$ | $7.89140$ | $5.61852$ | $2.58517$ | $59.83179$ | $4.51240$ |
| | $0.50$ | $1.89491$ | $8.17482$ | $6.27991$ | $2.83111$ | $59.82095$ | $4.39161$ |
| | $0.75$ | $1.42324$ | $8.82930$ | $7.40606$ | $3.41206$ | $60.81581$ | $4.22963$ |
| | $1.00$ | $0.96833$ | $12.72828$ | $11.75995$ | $6.94881$ | $73.96148$ | $4.32657$ |
| $2/5$ ($N=15$) | $0.00$ | $2.50431$ | $7.61803$ | $5.11372$ | $1.99722$ | $75.00000$ | $4.56959$ |
| | $0.50$ | $1.78066$ | $7.99548$ | $6.21482$ | $2.40610$ | $74.21977$ | $4.26577$ |
| | $1.00$ | $0.86133$ | $11.66183$ | $10.80050$ | $5.64424$ | $91.74968$ | $4.04956$ |
| $1/12$ ($N=12$) | $0.00$ | $1.48996$ | $8.51004$ | $7.02008$ | $0.91542$ | $60.00000$ | $4.52368$ |
| | $0.50$ | $0.87976$ | $9.18170$ | $8.30194$ | $1.05285$ | $59.40199$ | $4.20404$ |
| | $1.00$ | $0.47287$ | $17.97905$ | $17.50618$ | $3.88119$ | $74.86726$ | $3.99967$ |

**Observations (`[NUMERICAL]`):**
- **Non-monotone trace flow:** In all three flux sectors, $\operatorname{Tr} A_q(A, B)$ initially *decreases* from $q = 0$ (negative endpoint velocity $\ln(\det(AB)/\det(A+B)) < 0$ because the low band lies in the sub-degeneracy regime), attains an interior minimum near $q \approx 0.4$–$0.5$, and then surges upward as the upper band enters the multiplicative regime $ab > a+b$.
- **Band-gap amplification:** Increasing $q$ from $0 \to 1$ monotonically stretches the spectral width by $2.1\times$–$2.5\times$ and expands the principal Hofstadter band gap by $2.8\times$–$4.2\times$ without closing any rational-flux gap.
- **Golden–Thompson gaps at $q = 1$:** $\operatorname{Tr}(AB) - \operatorname{Tr}(A_1)$ equals $1.038520$ ($\phi = 1/3$), $2.000324$ ($\phi = 2/5$), and $0.132738$ ($\phi = 1/12$) — strictly positive, quantifying non-commutativity of the Hofstadter hopping terms.

#### Models 3B & 3C: Discrete-Torus Weyl Exponentials and Truncated Harmonic Oscillator
- **Model 3B (Discrete-Torus Exponentials, $N=16$, $\beta = 0.8$):** $X_N = \operatorname{diag}(-\pi + 2\pi k/N)$, $P_N = F_N^* X_N F_N$ ($F_N$ unitary DFT), $A = e^{\beta X_N}$, $B = e^{\beta P_N}$. As $q$ sweeps $0 \to 1$:
  - $\lambda_{\min}$ drops $0.34693 \to 0.01848$, $\lambda_{\max}$ rises $13.24675 \to 28.87573$;
  - $\operatorname{Tr}(A_q)$ is again **non-monotone**: $66.454 \to 59.008 \to 52.185$ ($q=0.8$) $\to 62.455$ ($q=1$), with Golden–Thompson gap $\operatorname{Tr}(e^{\beta X_N} e^{\beta P_N}) - \operatorname{Tr}(e^{\beta(X_N+P_N)}) = 6.546069$;
  - The mean consecutive level-spacing ratio $\langle r \rangle = \langle \min(s_k, s_{k+1})/\max(s_k, s_{k+1}) \rangle$ drifts monotonically downward from $0.8216$ ($q=0$) to $0.6342$ ($q=1$), reflecting increasing exponential stretching of the spectrum toward the top edge.
- **Model 3C (Truncated Harmonic Oscillator, $N=16$, $\beta = 0.35$):** $X_N = (a + a^*)/\sqrt{2}$, $P_N = i(a^* - a)/\sqrt{2}$ with exact boundary-corrected CCR $[X_N, P_N] = i(I - N|N-1\rangle\langle N-1|)$ (verified to $7.89 \times 10^{-15}$). Because $\operatorname{Tr} X_N = \operatorname{Tr} P_N = 0$, $\det(A_1)^{1/N} = 1$ exactly, while $\det(A_q)^{1/N}$ flows monotonically $2.45433 \to 2.00626 \to 1.59258 \to 1.26202 \to 1.00000$, $\operatorname{Tr}(A_q)$ flows monotonically $49.03942 \to 35.73464$, the ground state drops $e_0: 0.67345 \to 0.09819$, and the Golden–Thompson gap at $q = 1$ is $0.247228$.

---

## Part II — Non-Commuting Operator-Valued Rank $Q$ & Rank–Value Uncertainty

Promote the scalar rank $q \in \mathbb{R}$ to a Hermitian rank observable $Q \in \mathrm{Herm}_n$ that need not commute with $A \in \mathrm{SPD}_n$. Define the left-ordered, right-ordered, and Weyl-symmetrized (Jordan / anticommutator) rank-$Q$ generators:
$$\Phi_Q^L(A) := (I - Q)A + Q\ln A, \qquad \Phi_Q^R(A) := A(I - Q) + (\ln A)Q = \bigl(\Phi_Q^L(A)\bigr)^*,$$
$$\Phi_Q^{\mathrm{Weyl}}(A) := \frac{1}{2}\{I - Q, A\} + \frac{1}{2}\{Q, \ln A\} = \frac{1}{2}\bigl(\Phi_Q^L(A) + \Phi_Q^R(A)\bigr) \in \mathrm{Herm}_n. \tag{2.1}$$

### 2.1 Exact Ordering–Velocity Identity and the Lambert-Conjugate Hermiticity Kernel

**Theorem 2.1 (Ordering–velocity identity and Hermiticity criterion; `[PROVED]`).**
*For every $Q \in \mathrm{Herm}_n$ and $A \in \mathrm{SPD}_n$:*
1. *(Exact ordering–velocity identity)* *With $\partial_q \Phi_q(A) = \ln A - A$ the $q$-independent generator rank-velocity,*
   $$\Phi_Q^L(A) - \Phi_Q^{\mathrm{Weyl}}(A) = \frac{1}{2}\bigl[Q,\, \ln A - A\bigr] = \frac{1}{2}\bigl[Q,\, \partial_q\Phi_q(A)\bigr], \qquad \Phi_Q^L(A) - \Phi_Q^R(A) = \bigl[Q,\, \partial_q\Phi_q(A)\bigr]. \tag{2.2}$$
   *In particular, $\Phi_Q^L(A) = \Phi_Q^{\mathrm{Weyl}}(A) + \frac{1}{2}[Q, \partial_q\Phi_q(A)]$ is the exact Hermitian / skew-Hermitian decomposition of $\Phi_Q^L(A)$.*
2. *(Spectral formula & Lambert-conjugate kernel)* *In an eigenbasis $A = U\operatorname{diag}(\lambda_1, \dots, \lambda_n)U^*$ with $\widetilde Q := U^* Q U$,*
   $$\bigl(U^*(\Phi_Q^L(A) - \Phi_Q^{\mathrm{Weyl}}(A))U\bigr)_{ij} = \frac{1}{2}\left(\frac{1}{L(\lambda_i, \lambda_j)} - 1\right)\bigl(U^*[Q, A]U\bigr)_{ij}. \tag{2.3}$$
   *Consequently, $\Phi_Q^L(A)$ is Hermitian ($\Phi_Q^L(A) = \Phi_Q^{\mathrm{Weyl}}(A)$) **if and only if** $\widetilde Q_{ij} = 0$ for every pair $(i, j)$ with $L(\lambda_i, \lambda_j) \neq 1$.*
   - *If $\sigma(A) \subseteq (0, 1]$ or $\sigma(A) \subseteq [1, \infty)$, then $\Phi_Q^L(A) \in \mathrm{Herm}_n \iff [Q, A] = 0$.*
   - *However, if $A$ possesses a **Lambert-conjugate eigenvalue pair** $\lambda_1 < 1 < \lambda_2$ satisfying $\lambda_1 e^{-\lambda_1} = \lambda_2 e^{-\lambda_2}$ (equivalently $L(\lambda_1, \lambda_2) = 1$, i.e., $\lambda_2 = -W_{-1}(-\lambda_1 e^{-\lambda_1})$), then $\Phi_Q^L(A) = \Phi_Q^{\mathrm{Weyl}}(A)$ is Hermitian even for non-commuting $Q$ coupling those eigenspaces.*

*Proof.*
(1) Directly,
$$\Phi_Q^L(A) - \Phi_Q^R(A) = (I - Q)A - A(I - Q) + Q\ln A - (\ln A)Q = -[Q, A] + [Q, \ln A] = [Q, \ln A - A],$$
and $\Phi_Q^L - \Phi_Q^{\mathrm{Weyl}} = \frac{1}{2}(\Phi_Q^L - \Phi_Q^R)$. Since $Q, \ln A - A \in \mathrm{Herm}_n$, their commutator $[Q, \ln A - A]$ is skew-Hermitian, while $\Phi_Q^{\mathrm{Weyl}}(A)$ is Hermitian.
(2) With $u(x) := \ln x - x$, $(U^*[Q, u(A)]U)_{ij} = \widetilde Q_{ij}(u(\lambda_j) - u(\lambda_i))$. For $\lambda_i \neq \lambda_j$,
$$u(\lambda_j) - u(\lambda_i) = (\ln\lambda_j - \ln\lambda_i) - (\lambda_j - \lambda_i) = \left(\frac{1}{L(\lambda_i, \lambda_j)} - 1\right)(\lambda_j - \lambda_i),$$
while $\widetilde Q_{ij}(\lambda_j - \lambda_i) = (U^*[Q, A]U)_{ij}$, proving (2.3). Because $u'(x) = x^{-1} - 1$ is strictly positive on $(0, 1)$ and strictly negative on $(1, \infty)$, $u$ is injective on $(0, 1]$ and on $[1, \infty)$, whereas for any $0 < \lambda_1 < 1$ the unique $\lambda_2 > 1$ with $u(\lambda_2) = u(\lambda_1)$ satisfies $\lambda_2 e^{-\lambda_2} = \lambda_1 e^{-\lambda_1} \in (0, e^{-1})$, i.e., $\lambda_2 = -W_{-1}(-\lambda_1 e^{-\lambda_1})$. $\blacksquare$

*Numerical witness (`verify_weyl_operator_rank.py`, Test 4):* At $\lambda_1 = 0.5$, $\lambda_2 = -W_{-1}(-0.5 e^{-0.5}) \approx 1.7564312$, $A = \operatorname{diag}(\lambda_1, \lambda_2)$, and $Q = \begin{pmatrix}0.3 & 0.25 \\ 0.25 & 0.7\end{pmatrix}$, we have $\|[Q, A]\|_F = 0.444216 \neq 0$, yet $\|\Phi_Q^L(A) - \Phi_Q^{\mathrm{Weyl}}(A)\|_F = 1.11 \times 10^{-16}$.

---

### 2.2 Rank–Value Uncertainty Principle and Quantitative Commutator Equivalence

**Theorem 2.2 (Rank–value uncertainty and spectral commutator comparison; `[PROVED]`).**
*Let $Q \in \mathrm{Herm}_n$ and $A \in \mathrm{SPD}_n$.*
1. *(Robertson uncertainty)* *For every unit state $|\psi\rangle \in \mathbb{C}^n$ and every scalar rank $q \in [0, 1]$,*
   $$\Delta_\psi Q \cdot \Delta_\psi A \;\ge\; \frac{1}{2}\bigl|\langle\psi|[Q, A]|\psi\rangle\bigr|, \qquad \Delta_\psi Q \cdot \Delta_\psi \Phi_q(A) \;\ge\; \frac{1}{2}\bigl|(1-q)\langle\psi|[Q, A]|\psi\rangle + q\langle\psi|[Q, \ln A]|\psi\rangle\bigr|, \tag{2.4}$$
   *where $\Delta_\psi T := \sqrt{\langle\psi|T^2|\psi\rangle - \langle\psi|T|\psi\rangle^2}$.*
2. *(Quantitative commutator equivalence)* *Unlike the velocity observable $\ln A - A$ in Theorem 2.1, for **every** $q \in [0, 1]$,*
   $$\left((1-q) + \frac{q}{\lambda_{\max}(A)}\right)\|[Q, A]\|_{\mathrm{HS}} \;\le\; \bigl\|[Q, \Phi_q(A)]\bigr\|_{\mathrm{HS}} \;\le\; \left((1-q) + \frac{q}{\lambda_{\min}(A)}\right)\|[Q, A]\|_{\mathrm{HS}}. \tag{2.5}$$
   *In particular, $[Q, \Phi_q(A)] = 0 \iff [Q, A] = 0$ unconditionally for every $q \in [0, 1]$ and every $A \in \mathrm{SPD}_n$.*

*Proof.*
(1) Standard Robertson inequality $\Delta_\psi X \cdot \Delta_\psi Y \ge \frac{1}{2}|\langle\psi|[X, Y]|\psi\rangle|$ applied to $(Q, A)$ and $(Q, \Phi_q(A))$ using linearity of $[Q, \cdot]$.
(2) In an eigenbasis $A = U\operatorname{diag}(\lambda_1, \dots, \lambda_n)U^*$ with $\widetilde Q = U^* Q U$,
$$\bigl(U^*[Q, \Phi_q(A)]U\bigr)_{ij} = \widetilde Q_{ij}\bigl(\phi_q(\lambda_j) - \phi_q(\lambda_i)\bigr) = \phi_q^{[1]}(\lambda_i, \lambda_j)\,\bigl(U^*[Q, A]U\bigr)_{ij}.$$
Squaring moduli and summing over $i, j$, using $(1-q) + q/\lambda_{\max}(A) \le \phi_q^{[1]}(\lambda_i, \lambda_j) \le (1-q) + q/\lambda_{\min}(A)$ from (1.2)–(1.3), yields (2.5). Since $(1-q) + q/\lambda_{\max}(A) > 0$, $[Q, \Phi_q(A)] = 0 \iff [Q, A] = 0$. $\blacksquare$

---

### 2.3 Universal Operator $2[Q]2 = 4$, Global Diffeomorphism on $0 < Q \le I$, and Non-Normality vs. Fold Points

A central question for non-commuting operator-valued rank $Q$ is whether strong non-commutation $[Q, A] \neq 0$ can destabilize $\Phi_Q^{\mathrm{Weyl}}$ inside the physical rank interval $0 < Q < I$ and create **quantum fold points** ($\det D\Phi_Q^{\mathrm{Weyl}}(A) = 0$). Remarkably, the answer is a **resounding NO**: even though $D\Phi_Q^{\mathrm{Weyl}}(A)$ becomes **non-self-adjoint** and its symmetric part can acquire large negative eigenvalues when $\lambda_{\min}(A) < 1$, the Jacobian $D\Phi_Q^{\mathrm{Weyl}}(A)$ itself is **similar to a strictly positive-definite self-adjoint operator** throughout $0 < Q \le I$, yielding a **global real-analytic diffeomorphism** on all of $\mathrm{SPD}_n$!

**Theorem 2.3 (Universal $2[Q]2 = 4$, Global Diffeomorphism on $0 < Q \le I$, and Fold Points; `[PROVED]`, fold witnesses `[NUMERICAL]`).**
*Fix $n \ge 1$ and $Q \in \mathrm{Herm}_n$.*
1. *(Universal operator degeneracy $2[Q]2 = 4$)* *For **every** $Q \in \mathrm{Herm}_n$ (unrestricted spectrum) and every scalar pair $(a, b) \in \mathcal{L}_1$ (in particular $a = b = 2$, $a+b = ab = 4$),*
   $$\Phi_Q^{\mathrm{Weyl}}(aI) + \Phi_Q^{\mathrm{Weyl}}(bI) = \Phi_Q^{\mathrm{Weyl}}\bigl((a+b)I\bigr) = \Phi_Q^{\mathrm{Weyl}}\bigl(ab\,I\bigr), \qquad \Phi_Q^{\mathrm{Weyl}}(2I) + \Phi_Q^{\mathrm{Weyl}}(2I) = \Phi_Q^{\mathrm{Weyl}}(4I), \tag{2.6}$$
   *and identically for $\Phi_Q^L$ and $\Phi_Q^R$.*
2. *(Exact Fréchet derivative & strictly real positive spectrum on $0 \le Q \le I$)* *Define the self-adjoint Jordan-multiplication operator $L_Q(H) := \frac{1}{2}\{Q, H\}$ and the positive-definite logarithmic differential $M_A(H) := D\ln(A)[H]$ on $(\mathrm{Herm}_n, \langle\cdot,\cdot\rangle_{\mathrm{HS}})$. Then*
   $$D\Phi_Q^{\mathrm{Weyl}}(A) = L_{I - Q} + L_Q \circ M_A. \tag{2.7}$$
   *Whenever $0 \le Q \le I$ and $A \in \mathrm{SPD}_n$ (regardless of how large $\|[Q, A]\|$ or $\kappa(A) = \lambda_{\max}/\lambda_{\min}$ is!):*
   - *(a) **Zero fold points:** Every eigenvalue of $D\Phi_Q^{\mathrm{Weyl}}(A)$ is **strictly real and strictly positive**, so $D\Phi_Q^{\mathrm{Weyl}}(A)$ is globally invertible everywhere on $\mathrm{SPD}_n$. Specifically, for $0 < Q \le I$, $D\Phi_Q^{\mathrm{Weyl}}(A)$ is similar to the strictly positive-definite self-adjoint operator*
     $$L_Q^{-1/2}\,D\Phi_Q^{\mathrm{Weyl}}(A)\,L_Q^{1/2} = L_Q^{1/2}\Bigl((L_Q^{-1} - I_{\mathrm{Herm}_n}) + M_A\Bigr)L_Q^{1/2} \;>\; 0. \tag{2.8}$$
   - *(b) **Symmetric part $\mathcal{S}(Q, A) := \frac{1}{2}(D\Phi_Q^{\mathrm{Weyl}}(A) + D\Phi_Q^{\mathrm{Weyl}}(A)^*)$:** Whenever $[Q, A] = 0$, $D\Phi_Q^{\mathrm{Weyl}}(A)$ is self-adjoint and $> 0$. Whenever $\lambda_{\min}(A)^{-1} + \lambda_{\max}(A)^{-1} \le 2$ (in particular, for **every** $A \ge I$ and **every** $0 \le Q \le I$, even with arbitrarily large $[Q, A]$!),*
     $$\mathcal{S}(Q, A) \;\ge\; \lambda_{\max}(A)^{-1}\, I_{\mathrm{Herm}_n} \;>\; 0. \tag{2.9}$$
     *By contrast, when $\lambda_{\min}(A) < 1$ and $[Q, A] \neq 0$, non-normality can drive $\lambda_{\min}(\mathcal{S}(Q, A)) < 0$ while all eigenvalues of $D\Phi_Q^{\mathrm{Weyl}}(A)$ remain strictly positive real.*
3. *(Global Diffeomorphism Theorem on $0 < Q \le I$)* *For every $Q \in \mathrm{Herm}_n$ satisfying $0 < Q \le I$, the map*
   $$\Phi_Q^{\mathrm{Weyl}} : \mathrm{SPD}_n \xrightarrow{\;\sim\;} \mathrm{Herm}_n$$
   *is a **global real-analytic diffeomorphism**. Consequently, the operator-rank binary law*
   $$A_Q^{\mathrm{Weyl}}(A, B) := \bigl(\Phi_Q^{\mathrm{Weyl}}\bigr)^{-1}\!\Bigl(\Phi_Q^{\mathrm{Weyl}}(A) + \Phi_Q^{\mathrm{Weyl}}(B)\Bigr)$$
   *makes $(\mathrm{SPD}_n, A_Q^{\mathrm{Weyl}})$ a globally defined real-analytic abelian Lie group isomorphic to $(\mathrm{Herm}_n, +)$, with neutral element $E_Q = U\operatorname{diag}(e_{q_1}, \dots, e_{q_n})U^*$ (where $Q = U\operatorname{diag}(q_1,\dots,q_n)U^*$) and universal identity $A_Q^{\mathrm{Weyl}}(2I, 2I) = 4I$ (i.e. $2[Q]2 = 4$).*
4. *(Quantum fold points outside $[0, I]$)* *When $\lambda_{\max}(Q) > 1$ or $\lambda_{\min}(Q) < 0$, $\det D\Phi_Q^{\mathrm{Weyl}}(A) = 0$ develops genuine fold hypersurfaces in $\mathrm{SPD}_n$; non-commutation $[Q, A] \neq 0$ shifts these fold points away from the scalar folds $\lambda = q/(q-1)$ of `HilbertRank.fold_on_carrier_iff`.*

*Proof.*
- **(1):** Since $aI, bI, (a+b)I$ are central, $\Phi_Q^{\mathrm{Weyl}}(cI) = c(I - Q) + (\ln c)Q$. When $a + b = ab$, $\ln a + \ln b = \ln(ab) = \ln(a+b)$, giving (2.6).
- **(2a):** Differentiating (2.1) immediately gives (2.7). In an eigenbasis $Q = U\operatorname{diag}(q_1, \dots, q_n)U^*$, $(U^* L_Q(H) U)_{ij} = \frac{q_i + q_j}{2}(U^* H U)_{ij}$, so $L_Q$ is self-adjoint on $(\mathrm{Herm}_n, \langle\cdot,\cdot\rangle_{\mathrm{HS}})$ with eigenvalues $\{\frac{q_i + q_j}{2} : 1 \le i, j \le n\}$.
  - *Case $0 < Q \le I$:* Every eigenvalue $\frac{q_i+q_j}{2}$ lies in $(0, 1]$, so $0 < L_Q \le I_{\mathrm{Herm}_n}$ and hence $L_Q^{-1} - I_{\mathrm{Herm}_n} \ge 0$. Since $M_A = D\ln(A) > 0$ globally on $\mathrm{Herm}_n$ by Theorem 1.1(2) (at $q=1$), we have $(L_Q^{-1} - I_{\mathrm{Herm}_n}) + M_A > 0$. Factoring $L_{I-Q} + L_Q M_A = L_Q\bigl((L_Q^{-1} - I_{\mathrm{Herm}_n}) + M_A\bigr)$ and conjugating by $L_Q^{-1/2}$ yields (2.8), which is self-adjoint and strictly positive-definite. Hence every eigenvalue of $D\Phi_Q^{\mathrm{Weyl}}(A)$ is strictly real and strictly positive.
  - *Boundary case $0 \le Q \le I$ (allowing $0 \in \sigma(Q)$):* Decompose $\mathrm{Herm}_n = V_0 \oplus V_1$ with $V_0 := \ker(L_Q)$ and $V_1 := V_0^\perp = \operatorname{im}(L_Q)$, with orthogonal projections $P_0, P_1$. On $V_0$, $L_{I-Q}|_{V_0} = I_{V_0}$ and $L_Q P_0 = 0$; on $V_1$, $0 < L_Q|_{V_1} \le I_{V_1}$. Thus $D\Phi_Q^{\mathrm{Weyl}}(A)$ is block lower-triangular:
    $$D\Phi_Q^{\mathrm{Weyl}}(A) = \begin{pmatrix} I_{V_0} & 0 \\ L_Q P_1 M_A P_0 & L_{I-Q}|_{V_1} + L_Q|_{V_1} (P_1 M_A P_1) \end{pmatrix}.$$
    Its eigenvalues are $1$ (on $V_0$) together with the eigenvalues of $L_{I-Q}|_{V_1} + L_Q|_{V_1}(P_1 M_A P_1)$ on $V_1$; since $P_1 M_A P_1 > 0$ on $V_1$, the same conjugation by $(L_Q|_{V_1})^{-1/2}$ proves every eigenvalue on $V_1$ is strictly real and strictly positive.
- **(2b):** Write $M_A = \mu_0 I_{\mathrm{Herm}_n} + \Delta_A$ where $\mu_0 := \frac{1}{2}(\lambda_{\min}^{-1} + \lambda_{\max}^{-1})$ and $\|\Delta_A\|_{\mathrm{op}} = \frac{1}{2}(\lambda_{\min}^{-1} - \lambda_{\max}^{-1})$ (from the spectral range $[\lambda_{\max}^{-1}, \lambda_{\min}^{-1}]$ of $M_A$). Then
  $$\mathcal{S}(Q, A) = L_{I + (\mu_0 - 1)Q} + \frac{1}{2}(L_Q \Delta_A + \Delta_A L_Q).$$
  When $\mu_0 \le 1$ (equivalently $\lambda_{\min}^{-1} + \lambda_{\max}^{-1} \le 2$, automatic whenever $A \ge I$) and $0 \le Q \le I$, we have $I + (\mu_0 - 1)Q \ge \mu_0 I$ so $L_{I+(\mu_0-1)Q} \ge \mu_0 I_{\mathrm{Herm}_n}$, while $\|L_Q\|_{\mathrm{op}} \le \|Q\|_{\mathrm{op}} \le 1$ gives $\|\frac{1}{2}(L_Q\Delta_A + \Delta_A L_Q)\|_{\mathrm{op}} \le \|\Delta_A\|_{\mathrm{op}}$. Subtracting yields $\mathcal{S}(Q, A) \ge (\mu_0 - \|\Delta_A\|_{\mathrm{op}}) I_{\mathrm{Herm}_n} = \lambda_{\max}(A)^{-1} I_{\mathrm{Herm}_n} > 0$, proving (2.9).
- **(3) Global diffeomorphism via Hadamard's theorem:** By (2a) and real-analyticity of $\ln$ on $\mathrm{SPD}_n$, $\Phi_Q^{\mathrm{Weyl}} : \mathrm{SPD}_n \to \mathrm{Herm}_n$ is a real-analytic local diffeomorphism everywhere on $\mathrm{SPD}_n$. We prove it is **proper** whenever $0 < q_{\min} I \le Q \le I$. Let $K \subset \mathrm{Herm}_n$ be compact, with $\|Y\|_{\mathrm{op}} \le R$ for all $Y \in K$, and let $A \in \mathrm{SPD}_n$ satisfy $\Phi_Q^{\mathrm{Weyl}}(A) \in K$.
  - Let $v$ be a unit eigenvector of $A$ with eigenvalue $\lambda_{\max} = \lambda_{\max}(A)$, and set $\theta := \langle v, Q v \rangle \in [q_{\min}, 1]$. Since $Av = \lambda_{\max} v$ and $(\ln A)v = (\ln\lambda_{\max})v$,
    $$R \ge \langle v, \Phi_Q^{\mathrm{Weyl}}(A) v \rangle = (1 - \theta)\lambda_{\max} + \theta\ln\lambda_{\max}.$$
    If $\lambda_{\max} \ge 1$, then $\lambda_{\max} > \ln\lambda_{\max} \ge 0$ implies $(1 - \theta)\lambda_{\max} + \theta\ln\lambda_{\max} \ge \ln\lambda_{\max}$, hence $\lambda_{\max}(A) \le e^R$.
  - Let $w$ be a unit eigenvector of $A$ with eigenvalue $\lambda_{\min} = \lambda_{\min}(A)$, and set $\eta := \langle w, Q w \rangle \in [q_{\min}, 1]$. If $\lambda_{\min} \le 1$, then $\ln\lambda_{\min} \le 0$ and $(1-\eta)\lambda_{\min} \le 1 - q_{\min}$, so
    $$-R \le \langle w, \Phi_Q^{\mathrm{Weyl}}(A) w \rangle = (1-\eta)\lambda_{\min} + \eta\ln\lambda_{\min} \le (1 - q_{\min}) + q_{\min}\ln\lambda_{\min},$$
    hence $\lambda_{\min}(A) \ge \exp\bigl(-(R + 1 - q_{\min})/q_{\min}\bigr) > 0$.
  Thus $(\Phi_Q^{\mathrm{Weyl}})^{-1}(K)$ is a closed subset of the compact set $\{A \in \mathrm{SPD}_n : \exp(-(R+1-q_{\min})/q_{\min}) I \le A \le e^R I\}$, hence compact. Because $\mathrm{SPD}_n$ is connected and $\mathrm{Herm}_n \cong \mathbb{R}^{n^2}$ is simply connected, Hadamard's global inverse function theorem (`[CITED]`: Krantz–Parks Thm. 6.2.8) proves $\Phi_Q^{\mathrm{Weyl}}$ is a global diffeomorphism (and real-analytic by the real-analytic inverse function theorem). Finally, in an eigenbasis of $Q = U\operatorname{diag}(q_i)U^*$, $E_Q = U\operatorname{diag}(e_{q_i})U^*$ commutes with $Q$ and satisfies $\Phi_Q^{\mathrm{Weyl}}(E_Q) = U\operatorname{diag}(\phi_{q_i}(e_{q_i}))U^* = 0$.
- **(4):** For $Q$ with eigenvalue $q_0 \notin [0, 1]$, already on the commuting locus $A = \lambda I$ we have $D\Phi_Q^{\mathrm{Weyl}}(\lambda I) = L_{I + (\lambda^{-1}-1)Q}$, which becomes singular at $\lambda = q_0/(q_0 - 1) > 0$. The non-commuting shift is certified numerically below. $\blacksquare$

*Numerical verification (`verify_weyl_operator_rank.py`, Test 4, `[NUMERICAL]`):*
- Across $300$ extreme random non-commuting pairs $(Q, A)$ with $0 < Q < I$ and $\sigma(A) \subset [10^{-4}, 10^{2.5}]$ in $n = 2, 3, 4$: $\min \operatorname{Re}\lambda(J) = +2.669 \times 10^{-2} > 0$ and $\max|\operatorname{Im}\lambda(J)| = 0.000$ (every eigenvalue strictly real and positive, zero fold points). Meanwhile, $\lambda_{\min}(\mathcal{S}(Q, A))$ went negative in $142/300$ cases (down to $-221.81$), while staying $\ge +7.324 \times 10^{-2} > 0$ in every case with $A \ge I$.
- **Explicit $2\times 2$ non-normal witness:** For $A = \operatorname{diag}(0.001, 1)$ and $Q = \begin{pmatrix}0.5 & 0.49 \\ 0.49 & 0.5\end{pmatrix}$ ($\sigma(Q) = \{0.01, 0.99\} \subset (0, 1)$),
  $$\sigma\bigl(D\Phi_Q^{\mathrm{Weyl}}(A)\bigr) = \{1.0000,\; 2.5329,\; 3.9573,\; 501.9245\} \subset \mathbb{R}_{>0},$$
  $$\sigma\bigl(\mathcal{S}(Q, A)\bigr) = \{-51.0171,\; 1.0182,\; 3.9573,\; 555.4563\}.$$
- **Explicit shifted fold points outside $[0, I]$:**
  - Above $I$: for $Q = \begin{pmatrix}0.7 & 0.5 \\ 0.5 & 0.7\end{pmatrix}$ ($\sigma(Q) = \{0.2, 1.2\}$, scalar fold at $1.2/0.2 = 6.0$), fixing $\lambda_2 = 1$ shifts the non-commuting fold ($\det J = 0$) to $A = \operatorname{diag}(48.328381,\, 1.0)$, where $\sigma(J) = \{0,\; 0.3574,\; 0.6718,\; 1.0\}$.
  - Below $0$: for $Q = \begin{pmatrix}0.2 & 0.5 \\ 0.5 & 0.2\end{pmatrix}$ ($\sigma(Q) = \{-0.3, 0.7\}$, scalar fold at $3/13 \approx 0.2308$), fixing $\lambda_2 = 1$ shifts the non-commuting fold to $A = \operatorname{diag}(0.024287,\, 1.0)$, where $\sigma(J) = \{0,\; 1.0,\; 1.5621,\; 10.5971\}$.

---

## Part III — Weyl Operators in $(s, u)$: Elliptic Lamé Potential & the Kubo–Ando $|s| \le 1$ Band

*(Notation reminder matching `paper4/sections/elliptic.tex` and `surface.tex`: in §3.1, $s \in \mathbb{R}$ is the elliptic pencil parameter with $\alpha = (1-s)/s$; in §3.2, $s \in \mathbb{R}$ is the $(s,q)$ form/field duality exponent.)*

### 3.1 Elliptic Weyl Commutator, Lamé Potential, and Rectified Elliptic Momentum

Let $E = \mathbb{C}/\Lambda$ be a smooth real Weierstrass elliptic curve ($\wp'^2 = 4\wp^3 - g_2\wp - g_3$, $\Delta = g_2^3 - 27g_3^2 \neq 0$) with real identity branch $I = (0, 2\omega_1)$, unique real minimum $e_{\min} := \wp(\omega_1)$, and elliptic pencil $\Phi_s(u) = (1-s)u - s\zeta(u)$ (`paper4/sections/elliptic.tex` Prop. `prop:ell-bijection`). On $L^2(I, du)$ with position operator $(X\psi)(u) = u\psi(u)$ and momentum $P = -i\hbar\frac{d}{du}$ on $C_c^\infty(I)$ (so $[X, P] = i\hbar$), define:
- the **Weyl-deformed elliptic (Lamé) Hamiltonian** $H_s := P^2 + \Phi_s'(X) = -\hbar^2\frac{d^2}{du^2} + (1-s) + s\wp(u)$, and
- the **symmetrized elliptic translation momentum** $P_s^{\mathrm{ell}} := \frac{1}{2}\bigl(\Phi_s'(X)^{-1} P + P \Phi_s'(X)^{-1}\bigr)$ (associated to $V_s^{\mathrm{ell}} = \Phi_s'(u)^{-1}\partial_u$).

**Theorem 3.1 (Elliptic Lamé commutator, positivity threshold, and unitary rectification; `[PROVED]`, Kalf–Schmincke `[CITED]`).**
1. *(Elliptic Weyl commutator)* *On $C_c^\infty(I)$,*
   $$\bigl[\Phi_s(X),\, P\bigr] = i\hbar\,\Phi_s'(X) = i\hbar\bigl((1 - s) + s\wp(X)\bigr) = i\hbar\, s\bigl(\alpha + \wp(X)\bigr) \qquad (s \neq 0,\ \alpha = (1-s)/s). \tag{3.1}$$
   *(The abstract rule $[f(X), P] = i\hbar f'(X)$ is generic `[NULL]`; the structural content is that $\Phi_s'(X) = (1-s) + s\wp(X)$ is the exact Weierstrass Lamé / $2$-body elliptic Calogero–Moser potential.)*
2. *(Bijection threshold = strict potential positivity)* *For $s > 0$, the Lamé potential $\Phi_s'(u)$ is strictly positive on all of $I$ **if and only if** $\alpha > -e_{\min}$ (identically Paper 4's bijection threshold `prop:ell-bijection`(i)), in which case $H_s$ satisfies the strict quadratic-form lower bound*
   $$\langle\psi, H_s\psi\rangle \;\ge\; s(\alpha + e_{\min})\|\psi\|^2 \;>\; 0 \qquad (\forall \psi \in C_c^\infty(I) \setminus \{0\}), \tag{3.2}$$
   *ensuring a strictly positive ground-state energy $E_0(s) > s(\alpha + e_{\min}) > 0$. Near the singular endpoints $u \to 0^+, 2\omega_1^-$, $\wp(u) \sim u^{-2}$ (resp. $(2\omega_1 - u)^{-2}$), so by the classical Hardy / Kalf–Schmincke criterion (`[CITED]`): $H_s$ is bounded below iff $s \ge -\frac{1}{4}\hbar^2$, essentially self-adjoint on $C_c^\infty(I)$ iff $s \ge \frac{3}{4}\hbar^2$, and finite-gap ($n$-gap Lamé) at the integer couplings $s = \hbar^2 n(n+1)$ ($n \in \mathbb{Z}_{\ge 1}$).*
3. *(Unitary rectification & self-adjointness of $P_s^{\mathrm{ell}}$)* *Whenever $s > 0$ and $\alpha > -e_{\min}$, the unitary change of variables $U_s : L^2(I, du) \xrightarrow{\sim} L^2(\mathbb{R}, dw)$ defined by $(U_s\psi)(w) := (\Phi_s'(u))^{-1/2}\psi(u)$ (where $w = \Phi_s(u)$) intertwines*
   $$U_s\, P_s^{\mathrm{ell}}\, U_s^{-1} = -i\hbar\frac{d}{dw} \qquad\text{on } C_c^\infty(\mathbb{R}). \tag{3.3}$$
   *Consequently, in the exact bijective regime $\alpha > -e_{\min}$, $P_s^{\mathrm{ell}}$ is **essentially self-adjoint** on $C_c^\infty(I)$ (deficiency indices $(0, 0)$) with purely absolutely continuous spectrum $\mathbb{R}$. By contrast, at $s = 0$, $P_0^{\mathrm{ell}} = -i\hbar\frac{d}{du}$ on the bounded interval $I = (0, 2\omega_1)$ has deficiency indices $(1, 1)$ (discrete spectra parametrized by $U(1)$ boundary phases), and for $\alpha < -e_{\min}$ the coefficient $\Phi_s'(u)^{-1}$ develops two interior simple poles in $I$.*

*Proof.*
(1) Using $\zeta'(u) = -\wp(u)$ and $[f(X), -i\hbar\partial_u]\psi = i\hbar f'(u)\psi$ yields (3.1).
(2) Since $\min_{u \in I}\wp(u) = \wp(\omega_1) = e_{\min}$ (`paper4/sections/elliptic.tex` Prop. `prop:ell-bijection`), $\min_{u\in I}\Phi_s'(u) = s(\alpha + e_{\min}) > 0 \iff \alpha > -e_{\min}$; since $P^2 \ge 0$ on $C_c^\infty(I)$ (strictly $> 0$ by Poincaré's inequality on the bounded interval $I$), (3.2) follows.
(3) Because $\Phi_s : I \xrightarrow{\sim} \mathbb{R}$ is a real-analytic diffeomorphism with $\Phi_s' > 0$, $\int_{\mathbb{R}} |(U_s\psi)(w)|^2\,dw = \int_I (\Phi_s'(u))^{-1}|\psi(u)|^2\Phi_s'(u)\,du = \|\psi\|_{L^2(I)}^2$, so $U_s$ is unitary mapping $C_c^\infty(I) \xrightarrow{\sim} C_c^\infty(\mathbb{R})$. Setting $f(u) := \Phi_s'(u)^{-1} > 0$ and $\psi(u) = f(u)^{-1/2}\varphi(\Phi_s(u))$, direct differentiation gives
$$\frac{1}{2}(f\partial_u + \partial_u f)\psi = f\psi' + \frac{1}{2}f'\psi = f\Bigl(-\frac{1}{2}f^{-3/2}f'\varphi + f^{-1/2}\varphi'(\Phi_s(u))f^{-1}\Bigr) + \frac{1}{2}f'f^{-1/2}\varphi = f^{-1/2}\varphi'(\Phi_s(u)).$$
Multiplying by $-i\hbar$ yields $U_s P_s^{\mathrm{ell}} U_s^{-1}\varphi = -i\hbar\varphi'$, proving (3.3). Since $-i\hbar\frac{d}{dw}$ is essentially self-adjoint on $C_c^\infty(\mathbb{R})$ with spectrum $\mathbb{R}$, the same holds for $P_s^{\mathrm{ell}}$. At $s = 0$, the solutions of $(-i\hbar\partial_u \mp i)\psi = 0$ on the bounded interval $(0, 2\omega_1)$ are $e^{\mp u/\hbar} \in L^2(0, 2\omega_1)$, giving deficiency indices $(1, 1)$. $\blacksquare$

*Numerical check (`verify_weyl_operator_rank.py`, Test 5, `[NUMERICAL]`):* On the lemniscatic curve $g_2 = 4, g_3 = 0$ ($\Delta = 64 > 0$, $e_{\min} = e_1 = 1$, $\omega_1 = K(1/2)/\sqrt{2} \approx 1.311029$, $\alpha > -1$ holds for all $s > 0$), Dirichlet discretization ($N = 400$, $\hbar = 1$) gives $\min_I \Phi_s' = 1.0000$ and strictly increasing Lamé ground-state energies $E_0(s) = 2.43553$ ($s=0$), $2.95638$ ($s=0.5$), $3.31457$ ($s=1$), $3.85683$ ($s=2$), all strictly above the bound $s(\alpha + e_{\min}) = 1$. (On a rhombic curve with $e_{\min} < 0$, e.g. $g_2 = 0, g_3 = -4$ where $e_{\min} = -1$, $\Phi_s'(\omega_1) = 1 - 2s$ crosses zero precisely at the bijection boundary $s = 1/2$, $\alpha = 1 = -e_{\min}$.)

---

### 3.2 Operator-Monotonicity Band $|s| \le 1$ and Sharp Dimensional Asymmetry on the $(s, q)$ Surface

On the $(s, q)$ generator surface (`paper4/sections/surface.tex` Def. `def:surface`), fix the additive gauge $\Phi_{s,q}(1) = 0$:
$$\Phi_{s,q}(x) := \int_1^x \Phi'_{s,q}(t)\,dt, \qquad \Phi'_{s,q}(x) := \begin{cases} \bigl[(1-q) + q x^{-s}\bigr]^{1/s}, & s \neq 0, \\ x^{-q}, & s = 0, \end{cases} \qquad (q \in [0, 1]).$$
Recall that a smooth function $f : (0, \infty) \to \mathbb{R}$ is **$n$-monotone** (operator-monotone on $\mathrm{SPD}_n$) iff $0 < A \le B \implies f(A) \le f(B)$ for all $A, B \in \mathrm{SPD}_n$; by integrating $Df(A + t(B-A))[B-A]$ over $t \in [0, 1]$ and testing rank-$1$ perturbations $H = v v^*$, $f$ is $n$-monotone **if and only if** every $n \times n$ Löwner matrix $L_f(x_1, \dots, x_n)_{ij} := f^{[1]}(x_i, x_j)$ ($x_1, \dots, x_n > 0$) is positive semidefinite.

**Theorem 3.2 (Exact operator-monotonicity band $|s| \le 1$ and dimensional asymmetry; `[PROVED]`, matrix witnesses `[NUMERICAL]`).**
*Fix $q \in (0, 1)$ and $s \in \mathbb{R}$.*
1. *(Sufficiency on $|s| \le 1$: full operator-monotonicity and operator-concavity)* *For every $|s| \le 1$, $\Phi_{s,q}$ is **both operator-monotone and operator-concave on $\mathrm{SPD}_n$ for every $n \ge 1$**.*
2. *(Exact Schwarzian derivative and $2$-monotonicity dichotomy)* *With $w(x) := \dfrac{q}{q + (1-q)x^s} \in (0, 1)$, the Schwarzian derivative of $\Phi_{s,q}$ is*
   $$S(\Phi_{s,q})(x) = \frac{w(x)}{x^2}\left((1 + s) - \Bigl(s + \frac{1}{2}\Bigr)w(x)\right) = \frac{w(x)}{x^2}\left((1 + s)\bigl(1 - w(x)\bigr) + \frac{1}{2}w(x)\right). \tag{3.4}$$
   *Consequently, **$\Phi_{s,q}$ is $2$-monotone (operator-monotone on all of $\mathrm{SPD}_2$) if and only if $s \ge -1$**.*
   - *For **every $s < -1$**, $S(\Phi_{s,q})(x) < 0$ for small $x > 0$ (where $w(x) \to 0^+$), so operator monotonicity **already fails at dimension $n = 2$**.*
   - *For **every $s > +1$**, $S(\Phi_{s,q})(x) > 0$ on all of $(0, \infty)$, so **no $2 \times 2$ counterexample exists** for any $s > 1$!*
3. *(Necessity of $|s| \le 1$ for full operator monotonicity)* *For **every** $|s| > 1$, $\Phi_{s,q}$ **fails** to be operator-monotone on $\mathrm{SPD}_n$ for sufficiently large $n$: its analytic continuation develops an explicit algebraic branch point strictly inside the upper half-plane $\mathbb{C}_+$, namely*
   $$z_0 := \left(\frac{q}{1-q}\right)^{1/s} e^{i\pi/|s|} \in \mathbb{C}_+, \tag{3.5}$$
   *with non-integer branch exponent $1 + 1/s \in (0, 1) \cup (1, 2)$, violating Löwner's theorem (`[CITED]`: Bhatia Thm. V.4.7).*
4. *(Explicit minimal-dimension counterexamples at $q = \frac{1}{2}$)*
   - *At $s = -2$ (minimal dimension $n = 2$, $\Phi_{-2,1/2}(x) = \sqrt{2}(\operatorname{arsinh} x - \operatorname{arsinh} 1)$): with*
     $$A = \begin{pmatrix} 1/5 & 0 \\ 0 & 4/5 \end{pmatrix}, \qquad B = A + \frac{1}{2}\begin{pmatrix} 1 & 1 \\ 1 & 1 \end{pmatrix} = \begin{pmatrix} 7/10 & 1/2 \\ 1/2 & 13/10 \end{pmatrix} \ge A > 0,$$
     *we have $\sigma\bigl(\Phi_{-2,1/2}(B) - \Phi_{-2,1/2}(A)\bigr) = \{-0.006166,\; +1.016361\} \not\subset [0, \infty)$.*
   - *At $s = +2$ (minimal dimension $n = 3$ since $n = 2$ is impossible by (2), $\Phi_{2,1/2}(x) = \frac{1}{\sqrt{2}}(\sqrt{x^2+1} - \operatorname{arsinh}(1/x) - c_0)$): with*
     $$A = \operatorname{diag}\!\left(\tfrac{1}{2},\, 2,\, 20\right), \qquad B = A + \frac{1}{10}\mathbf{1}\mathbf{1}^T \ge A > 0,$$
     *the $3\times 3$ Löwner matrix has $\lambda_{\min}(L_3(\frac{1}{2}, 2, 20)) = -1.019 \times 10^{-3} < 0$, and $\sigma\bigl(\Phi_{2,1/2}(B) - \Phi_{2,1/2}(A)\bigr) = \{-9.9 \times 10^{-5},\; 0.029142,\; 0.263199\} \not\subset [0, \infty)$.*

*Proof.*
- **(1) Two complementary proofs on $|s| \le 1$:**
  - *Direct Pick/Stieltjes argument (self-contained):* Let $z = r e^{i\theta} \in \mathbb{C}_+$ ($r > 0, \theta \in (0, \pi)$). For $0 < s \le 1$, $\arg(z^{-s}) = -s\theta \in (-\pi, 0)$, adding $1-q > 0$ keeps $\arg((1-q) + q z^{-s}) \in (-s\theta, 0)$, and raising to $1/s$ gives $\arg\Phi'_{s,q}(z) \in (-\theta, 0) \subset (-\pi, 0)$. For $-1 \le s < 0$ ($p := -s \in (0, 1]$), $\arg(z^p) = p\theta \in (0, \pi)$, adding $1-q > 0$ keeps the argument in $(0, p\theta)$, and raising to $-1/p$ again yields $\arg\Phi'_{s,q}(z) \in (-\theta, 0)$ (and at $s = 0$, $\arg(z^{-q}) = -q\theta \in (-\theta, 0)$). Hence $\operatorname{Im}\Phi'_{s,q}(z) < 0$ and $\operatorname{Im}(z\Phi'_{s,q}(z)) > 0$ on $\mathbb{C}_+$, which characterizes Stieltjes functions (`[CITED]`: Kubo–Ando 1980, Bondesson 1992), yielding the probability representation $\Phi'_{s,q}(x) = \int_0^1 \frac{d\nu_{s,q}(b)}{(1-b) + b x}$ of `paper4/sections/surface.tex` Thm. `thm:mixture-rep`.
  - *Elementary operator proof from the Stieltjes representation:* Integrating termwise from $1$ to $x$ gives
    $$\Phi_{s,q}(x) = \int_0^1 g_b(x)\,d\nu_{s,q}(b), \qquad g_b(x) := \int_1^x \frac{dt}{(1-b)+bt} = \begin{cases} x - 1, & b = 0, \\ b^{-1}\ln\bigl((1-b) + bx\bigr), & b \in (0, 1]. \end{cases}$$
    For $b = 0$, $g_0(A) = A - I$ is trivially operator-monotone and operator-concave. For $b \in (0, 1]$, $A \mapsto (1-b)I + bA$ is positive affine and $X \mapsto \ln X = \int_0^\infty \bigl((1+t)^{-1}I - (X+tI)^{-1}\bigr)\,dt$ is both operator-monotone and operator-concave (because $X \mapsto -X^{-1}$ is operator-monotone and operator-concave on $\mathrm{SPD}_n$; `[CITED]`: Bhatia Prop. V.1.6, Thm. V.2.5). Hence each $g_b$ is operator-monotone and operator-concave on $\mathrm{SPD}_n$, and integrating against the probability measure $\nu_{s,q}$ preserves both properties for every $n \ge 1$.
- **(2) Schwarzian & $2$-monotonicity:** For $s \neq 0$, differentiating $\ln\Phi'_{s,q}(x) = \frac{1}{s}\ln((1-q) + q x^{-s})$ gives
  $$\frac{\Phi''_{s,q}}{\Phi'_{s,q}} = -\frac{w(x)}{x}, \qquad w'(x) = -\frac{s}{x}\,w(x)(1 - w(x)).$$
  Therefore
  $$S(\Phi_{s,q}) = \left(-\frac{w}{x}\right)' - \frac{1}{2}\left(-\frac{w}{x}\right)^2 = \frac{w - x w'}{x^2} - \frac{w^2}{2x^2} = \frac{w(1 + s - sw) - \frac{1}{2}w^2}{x^2},$$
  proving (3.4) (and at $s = 0$, $\Phi''_{0,q}/\Phi'_{0,q} = -q/x$ gives $S(\Phi_{0,q}) = q(1 - q/2)/x^2$, matching (3.4) with $w \equiv q$).
  Now we prove the exact equivalence **$f$ is $2$-monotone $\iff S(f) \ge 0$ on $(0, \infty)$** (Dobsch 1937, self-contained):
  - *($\Rightarrow$):* Expanding $\det L_f(x, x + h) = f'(x)f'(x+h) - \bigl((f(x+h)-f(x))/h\bigr)^2$ in $h$ yields $\det L_f(x, x+h) = \frac{h^2}{6}(f'(x))^2 S(f)(x) + O(h^3)$. Thus $L_f(x, x+h) \ge 0$ for small $h$ forces $S(f)(x) \ge 0$ everywhere.
  - *($\Leftarrow$):* Set $h(t) := (f'(t))^{-1/2} > 0$. Direct differentiation gives $h''(t) = -\frac{1}{2}(f'(t))^{-1/2} S(f)(t) \le 0$, so $h$ is **concave** on $(0, \infty)$. For any $0 < x < y$ and $\theta \in [0, 1]$, $h((1-\theta)x + \theta y) \ge (1-\theta)h(x) + \theta h(y)$, hence
    $$\frac{f(y) - f(x)}{y - x} = \int_0^1 \frac{d\theta}{h((1-\theta)x+\theta y)^2} \;\le\; \int_0^1 \frac{d\theta}{\bigl((1-\theta)h(x) + \theta h(y)\bigr)^2} = \frac{1}{h(x)h(y)} = \sqrt{f'(x)f'(y)},$$
    so $\det L_f(x, y) \ge 0$ for all $x, y > 0$ (and diagonal entries $f' > 0$), proving $L_f(x, y) \ge 0$ and hence $2$-monotonicity.
  Applying this to (3.4): as $x$ sweeps $(0, \infty)$, $w(x)$ sweeps $(0, 1)$. The linear expression $(1+s)(1-w) + \frac{1}{2}w$ is $\ge 0$ for all $w \in (0, 1)$ **if and only if** its endpoint values at $w = 0$ ($1 + s$) and $w = 1$ ($\frac{1}{2}$) are both $\ge 0$, i.e., **$s \ge -1$**!
- **(3) Upper-half-plane branch point for $|s| > 1$:** For $|s| > 1$ and $q \in (0, 1)$, let $z_0$ be given by (3.5). Since $0 < \pi/|s| < \pi$, we have $\operatorname{Im} z_0 > 0$, i.e. $z_0 \in \mathbb{C}_+$. Direct substitution gives
  $$(1-q) + q z_0^{-s} = (1-q) + q\cdot \frac{1-q}{q} e^{\mp i\pi} = (1-q) - (1-q) = 0,$$
  with simple derivative $\frac{d}{dz}((1-q) + q z^{-s})|_{z_0} = -sq z_0^{-s-1} \neq 0$. Thus near $z_0$, $\Phi'_{s,q}(z) = c_0 (z - z_0)^{1/s}(1 + O(z - z_0))$ with $c_0 \neq 0$. Integrating yields a Puiseux expansion $\Phi_{s,q}(z) = \Phi_{s,q}(z_0) + \frac{c_0}{1 + 1/s}(z - z_0)^{1 + 1/s}(1 + O(z - z_0))$. Because $|s| > 1$, we have $1/s \in (-1, 0) \cup (0, 1)$, so $1 + 1/s \in (0, 1) \cup (1, 2)$ is **never an integer**. Hence $\Phi_{s,q}$ has an algebraic branch point strictly inside $\mathbb{C}_+$ and cannot extend holomorphically to $\mathbb{C}_+$. By Löwner's theorem (`[CITED]`: Bhatia Thm. V.4.7), $\Phi_{s,q}$ is not operator-monotone on $\mathrm{SPD}_n$ for all $n$.
- **(4):** Direct spectral evaluation verified in `verify_weyl_operator_rank.py` (Test 5). $\blacksquare$

*Numerical landscape across $s$ at $q = 1/2$ (`verify_weyl_operator_rank.py`, Test 5):*
- $s \in [-1, 1]$: $\lambda_{\min}(L_7) > 0$ on $[0.05, 0.2, 0.5, 1, 2, 5, 20]$ at $s = -1, -0.5, 0, 0.5, 1$.
- $s = -1.5, -2.0$: already $\det L_2 < 0$ ($-0.1035$, $-0.1546$).
- $s = +2.0, +3.0, +5.0$: $\det L_2 > 0$ everywhere (confirming Theorem 3.2(2)!), while $\lambda_{\min}(L_3) = -1.019\times 10^{-3}, -2.494\times 10^{-2}, -6.430\times 10^{-2} < 0$.
- $s = +1.5$: still $> 0$ on the $7$-point grid (as $s \to 1^+$, the branch point $z_0 = e^{i\pi/s}$ approaches the negative real axis, pushing the minimal failure dimension $n_*(s)$ upward).

---

## 4. Consolidated Provenance Audit and Open Problems

### 4.1 What Is Genuine vs. `[NULL]`

| Claim | Status | Notes |
|---|---|---|
| Global diffeomorphism $\Phi_q : \mathrm{SPD}_n \xrightarrow{\sim} \mathrm{Herm}_n$ & Daleckii–Krein derivative | `[PROVED]` | Thm. 1.1; relies on full strip holomorphy of $W_0$ and integral resolvent formula. |
| Exact operator/trace rank-velocity, trace–det conservation, Karamata–Lidskii majorization | `[PROVED]` | Thm. 1.3; generalizes spectral Golden–Thompson sandwich to all $q \in (0, 1]$. |
| Complete collapse of $\mathcal{L}_1^{\mathrm{op}}(n) = \{A+B = e^{\ln A+\ln B}\}$ to commuting variety | `[PROVED]` | Thm. 1.4; 6-line Golden–Thompson + AM–GM proof for all $n \ge 1$. |
| Spectral flow of shifted Harper–Hofstadter & discrete-torus Weyl exponentials | `[NUMERICAL]` | §1.5; non-monotone trace flow, gap amplification, positive GT gaps. |
| Ordering–velocity identity $\Phi_Q^L - \Phi_Q^{\mathrm{Weyl}} = \frac{1}{2}[Q, \partial_q\Phi_q(A)]$ & Lambert-conjugate kernel | `[PROVED]` | Thm. 2.1; sharp distinction between $[Q, A] = 0$ and $[Q, \ln A - A] = 0$. |
| Global diffeomorphism of $\Phi_Q^{\mathrm{Weyl}}$ on $0 < Q \le I$ (zero fold points!) & shifted folds outside $[0,I]$ | `[PROVED]` + `[NUMERICAL]` | Thm. 2.3; factorization $L_Q((L_Q^{-1}-I)+M_A)$ + Hadamard theorem. |
| Elliptic Lamé commutator $[\Phi_s(X), P] = i\hbar((1-s)+s\wp(X))$ & unitary rectification of $P_s^{\mathrm{ell}}$ | `[PROVED]` | Thm. 3.1; bijection threshold $\alpha > -e_{\min}$ = strict Lamé positivity = self-adjointness of $P_s^{\mathrm{ell}}$. |
| Operator-monotonicity band $\lvert s\rvert \le 1$ & $2$-monotone / $3$-non-monotone asymmetry for $s > 1$ | `[PROVED]` + `[NUMERICAL]` | Thm. 3.2; explicit $2\times 2$ witness at $s=-2$ and rational $3\times 3$ witness at $s=+2$. |
| $H_3(\mathbb{R})$ ordering parameter $\tau = q/2$, inversion flip $q \leftrightarrow 2-q$, generic $[f(X),P]=i\hbar f'(X)$ | `[NULL]` | §0.2; $2$-jet / universal identities, not specific to Construction A. |

### 4.2 Open Problems (`[OPEN]`)

1. **Unbounded $L^2(\mathbb{R})$ domain theory of $A_q(e^X, e^P)$ (`[OPEN]`):** On $L^2(\mathbb{R})$ with $[X, P] = i\hbar$, $e^X + e^P$ ($q=0$) is unitarily equivalent to $e^X$ via Faddeev's non-compact quantum dilogarithm, while $e^{X+P}$ ($q=1$) is unitarily equivalent to $e^{\sqrt{2}\,X}$ by a metaplectic rotation. Does the intermediate unbounded operator $A_q(e^X, e^P) = \Phi_q^{-1}(\Phi_q(e^X) + \Phi_q(e^P))$ admit an explicit self-adjoint realization on $L^2(\mathbb{R})$ and a continuous unitary intertwiner (a "$q$-deformed quantum dilogarithm")?
2. **Boundary injectivity of $\Phi_Q^{\mathrm{Weyl}}$ when $0 \in \sigma(Q)$ (`[OPEN]`):** Theorem 2.3(2a) proves $D\Phi_Q^{\mathrm{Weyl}}(A)$ has strictly positive real spectrum even on the closed boundary $0 \le Q \le I$ (so $\Phi_Q^{\mathrm{Weyl}}$ is everywhere a local diffeomorphism), while Theorem 2.3(3) proves global bijectivity for $0 < Q \le I$. When $0 \in \sigma(Q)$ (e.g., $Q$ an orthogonal projection), is $\Phi_Q^{\mathrm{Weyl}}$ still globally *injective* onto its open image in $\mathrm{Herm}_n$?
3. **Minimal failure dimension $n_*(s)$ as $s \to 1^+$ (`[OPEN]`):** Theorem 3.2 proves $n_*(s) = 2$ for all $s < -1$, $n_*(s) \ge 3$ for all $s > 1$, and $n_*(2) = 3$. Determining the exact staircase $n_*(s) = \min\{n : \Phi_{s,q} \text{ fails } n\text{-monotonicity}\}$ as $s \downarrow 1^+$ (where $n_*(s) \to \infty$) remains open.
4. **Trace-monotonicity characterization for $q \mapsto \operatorname{Tr} A_q(A, B)$ (`[OPEN]`):** In §1.5, $\operatorname{Tr} A_q(A, B)$ is non-monotone for shifted Harper–Hofstadter pairs and discrete-torus Weyl exponentials, yet strictly decreasing for the truncated oscillator. What sharp spectral criterion on $(A, B) \in \mathrm{SPD}_n^2$ guarantees monotonicity of $q \mapsto \operatorname{Tr} A_q(A, B)$ on $[0, 1]$?
