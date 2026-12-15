# Interpolating Between Algebraic Systems: Rigidity, Bilinear Pencils, Cayley–Dickson Contractions, $U(1)$ 3-Cocycles, and Hypercomplex Parameters

> *Definitions and notation:* [`theorems/DEFINITIONS.md`](DEFINITIONS.md) and [`theorems/hypercomplex_rank.md`](hypercomplex_rank.md).

**Date:** 2026-12-12
**Status:** Self-contained mathematical investigation of continuous interpolation between algebraic systems themselves—centered on $\mathbb{H} \leadsto \mathbb{O}$ alongside the full Cayley–Dickson ladder $\mathbb{R} \leadsto \mathbb{C} \leadsto \mathbb{H} \leadsto \mathbb{O}$, and testing real, complex, quaternionic, and octonionic interpolation parameters.

**Provenance legend** (matching `theorems/DEFINITIONS.md` §1 and `theorems/hypercomplex_rank.md`):
- **`[PROVED]`** — proved in full in this file (including exact rational/symbolic computer-assisted linear-algebra proofs where noted).
- **`[NUMERICAL]`** — verified numerically in `scratch/verify_algebra_interpolation.py` (64-bit IEEE floating point, errors $\le 10^{-13}$).
- **`[CITED]`** — standard classical theorem or verified repository result.
- **`[NULL]`** — mathematically valid, but reduces to trivial base extension or $\mathbb{C}$-collapse rather than a genuinely new hypercomplex interpolation phenomenon.
- **`[OPEN]`** — open mathematical question not settled here.

**Verification script:** [`scratch/verify_algebra_interpolation.py`](../scratch/verify_algebra_interpolation.py) — all symbolic, exact-rational, and numerical checks pass with exit code `0`.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §1.1 | Rigidity Wall: Hurwitz/Adams rungs and exact cohomological rigidity $H^2_{\mathrm{Hoch}}(\mathbb{H}, \mathbb{H}) = 0$, $H^2_{\mathrm{Alt}}(\mathbb{O}, \mathbb{O}) = 0$ | `[CITED]` + `[PROVED]` | Division-algebra dimensions are discrete ($n \in \{1, 2, 4, 8\}$); exact linear algebra confirms $\dim Z^2_{\mathrm{Hoch}}(\mathbb{H}) = \dim B^2(\mathbb{H}) = 13$ and $\dim Z^2_{\mathrm{Alt}}(\mathbb{O}) = \dim B^2(\mathbb{O}) = 50$. Any $\mathbb{H} \leadsto \mathbb{O}$ interpolation must cross a singular wall, break alternativity, or deform the ambient monoidal category. |
| §1.2 | Universal Bilinear Algebra Pencil Theorem ($\star_q = (1-q)\star_0 + q\star_1$) | `[PROVED]` + `[NUMERICAL]` | Unitality and the degeneracy locus $\mathcal{L}(\star_0, \star_1) = \ker(\star_1 - \star_0)$ are $q$-invariant for all $q \in k$. The associator is exact quadratic in $q$: $[x,y,z]_q = (1-q)^2[x,y,z]_0 + q^2[x,y,z]_1 + q(1-q)\mathcal{M}(x,y,z)$. For associative/alternative endpoints, interior satisfaction holds for one $q \notin \{0,1\}$ iff it holds for all $q$ iff $\Delta = \star_1 - \star_0$ satisfies the identity. |
| §2.1 | Cayley–Dickson $\gamma$-family $\mathcal{O}_\gamma$: exact associator, alternativity, composition law, and $\gamma = 0$ non-associativity | `[PROVED]` | Every $\gamma \in \mathbb{R}$ is alternative and obeys $N_\gamma(x\cdot_\gamma y) = N_\gamma(x)N_\gamma(y)$. At the singular wall $\gamma = 0$, $[(0,1),(0,i),(j,0)]_0 = 0$ yet $\mathcal{O}_0$ remains **strictly non-associative** ($[(i,0),(j,0),(0,1)]_0 = (0, 2k)$), unlike the associative $\gamma = 0$ wall of $\mathbb{C} \leadsto \mathbb{H}$. |
| §2.2 | Derivation Lie algebra jump & Inönü–Wigner contraction of $\operatorname{Der}(\mathcal{O}_\gamma)$ | `[PROVED]` | $\operatorname{Der}(\mathcal{O}_\gamma)$ is 14D $\mathfrak{g}_2$ ($\gamma < 0$, Killing $(0,14,0)$) and 14D $\mathfrak{g}_{2(2)}$ ($\gamma > 0$, Killing $(8,6,0)$), but **jumps to 15D** at $\gamma = 0$: $\operatorname{Der}(\mathcal{O}_0) \cong (\mathfrak{so}(3)_{P'} \oplus \mathfrak{so}(3)_S \oplus \mathbb{R}E)\ltimes \mathbb{R}^8$ (Killing $(1,6,8)$), containing the 14D Inönü–Wigner contraction $\mathfrak{so}(4)\ltimes \mathbb{R}^8$ plus the grading derivation $E(a,b)=(0,b)$. |
| §2.3 | Dual-quaternion-to-octonion bilinear pencil $\star_q$: exact $\mathcal{L}$, complete interior law-breaking, and Hurwitz norm defect | `[PROVED]` | $\mathcal{L}(\star_0, \star_1) = \mathcal{L}_I \cup \mathcal{L}_{II}$ ($\dim 10$ and $\dim 9$ in $\mathbb{R}^{16}$). Left/right alternativity, flexibility, **third-power associativity**, Jordan identity ($\circ_q$), and Malcev identity ($[\cdot,\cdot]_q$) ALL break everywhere on $\mathbb{C} \setminus \{0, 1\}$. |
| §2.4 | Exact Division-Algebra Phase Transition at $q = \frac12$ for $\star_q$ | `[PROVED]` + `[NUMERICAL]` | Closed-form determinant $\det L_x^{(q)} = F_1 F_2 F_3$ proves $(\mathbb{R}^8, \star_q)$ is a **genuine 8D real division algebra iff $q \in (\frac12, \infty)$**! At $q = \frac12$, $\det L_x^{(1/2)} = \frac12 a_0^2 |a|^4(2|a|^2+|b|^2)$ collapses on the 7D hyperplane $\operatorname{Re}(a) = 0$; for $q \in (0, \frac12)$, $F_2 = 0$ yields explicit zero divisors. |
| §2.5 | Albuquerque–Majid $U(1)$ 3-cocycle rotation on $\mathbb{C}[\mathbb{Z}_2^3]$ | `[PROVED]` | With the exact 9-term $\mathbb{F}_2$-polynomial $\alpha(u, v)$, $F_t = e^{i\pi t\alpha}$ and $\phi_t = dF_t$ obey $d\phi_t \equiv 1$ for all $t \in \mathbb{R}$ (verified on all $4096$ quadruples). Because $H^2(\mathbb{Z}_2^2, U(1)) \cong \mathbb{Z}_2$ is discrete, no continuous 2-cocycle path connects $\mathbb{C}[\mathbb{Z}_2^2]$ to $\mathbb{C}\otimes\mathbb{H}$. At $t = \frac12$, $\phi_{1/2} \in \{\pm 1, \pm i\}$ and $R_{1/2}(u,v) = \pm i$ (exact analogue of `RankMidpoint.lean` and `WeylPhase.lean`). |
| §3.1 | Complex parameters: bypassing the $\gamma = 0$ wall with $\mathbb{Z}_2$ monodromy, and complex $\star_q$ | `[PROVED]` | For all $\gamma \in \mathbb{C}^\times$, $\Psi_s(a, b) = (a, sb)$ ($s^2 = -\gamma$) gives $\mathcal{O}_\gamma^{\mathbb{C}} \xrightarrow{\sim} \mathbb{C}\otimes\mathbb{O}$, continuously connecting $\mathbb{C}\otimes\mathbb{O}$ to $\mathbb{C}\otimes\mathbb{O}'$ around $\gamma = 0$ with monodromy $(a, b) \mapsto (a, -b) \in G_2$. |
| §3.2 | Quaternionic & octonionic parameters: Cayley–Dickson rigidity vs. internal left-parameterized pencils $\star_q^L$ | `[PROVED]` + `[NUMERICAL]` | Plugging $\gamma \in \mathbb{H}$ into Cayley–Dickson breaks alternativity iff $\gamma \notin \mathbb{R}$. By contrast, the internal left-pencil $x \star_q^L y = (1-q)(x\star_0 y) + q(x\star_1 y)$ preserves unitality and $\mathcal{L}(\star_0, \star_1)$ for **all $q \in \mathbb{O}$**, has chirality $[q, \Delta]_{\mathbb{O}}$, and **injects non-associativity (and breaks left-alternativity)** even into compatible associative and commutative-associative algebra pencils! |
| §3.3 | External tensor-parameterized interpolation ($B \otimes_{\mathbb{R}} A$) and the Freudenthal–Tits Magic Square | `[NULL]` / `[PROVED]` / `[CITED]` | A single external parameter $q \in B \in \{\mathbb{H}, \mathbb{O}\}$ on $1 \otimes A \subset B \otimes_{\mathbb{R}} A$ collapses to $\mathbb{R}[q]\otimes A \cong \mathbb{C}\otimes A$ (`[NULL]`). By contrast, $\mathbb{H}\otimes\mathbb{O}$ is genuinely non-alternative (explicit witness), and $\mathcal{M}(\mathbb{A}_1, \mathcal{O}_\gamma)$ lifts $\mathcal{O}_\gamma$ to continuous contractions of $\mathfrak{f}_4, \mathfrak{e}_6, \mathfrak{e}_7, \mathfrak{e}_8$. |
| §4 | Synthesis dictionary (Construction A $\leftrightarrow$ Algebra Interpolation) & Open Problems | `[CITED]` / `[OPEN]` | Exact structural correspondence between discrete hyperoperation rungs and division-algebra rungs, plus 5 crisp open problems. |

---

## 0. Standing Conventions

Let $\mathbb{H} = \operatorname{span}_{\mathbb{R}}\{1, i, j, k\}$ be the real quaternion division algebra with $i^2 = j^2 = k^2 = ijk = -1$, real part $\operatorname{Re}(a) = a_0$, imaginary part $\operatorname{Im}(a) = a - a_0$, conjugation $\bar{a} = a_0 - \operatorname{Im}(a)$, commutator $[a, c] = ac - ca$, and Euclidean norm $|a|^2 = a\bar{a} = a_0^2 + a_1^2 + a_2^2 + a_3^2$.

Throughout this document we identify the 8-dimensional real vector space $\mathbb{H} \oplus \mathbb{H}\ell \cong \mathbb{R}^8$ via the ordered basis
$$(e_0, e_1, e_2, e_3, e_4, e_5, e_6, e_7) = \bigl((1,0), (i,0), (j,0), (k,0), (0,1), (0,i), (0,j), (0,k)\bigr),$$
so $x = (a, b) \in \mathbb{H} \oplus \mathbb{H}\ell$ has Euclidean norm $|x|^2 = |a|^2 + |b|^2$. For any binary product $\star$ on a vector space $V$, its **associator** is
$$[x, y, z]_\star := (x \star y) \star z - x \star (y \star z).$$
An algebra $(V, \star)$ is **associative** if $[x, y, z]_\star \equiv 0$; **left-alternative** if $[x, x, y]_\star \equiv 0$; **right-alternative** if $[y, x, x]_\star \equiv 0$; **alternative** if both hold; **flexible** if $[x, y, x]_\star \equiv 0$; and **third-power-associative** if $[x, x, x]_\star \equiv 0$.

---

## Part I — The Rigidity Wall & General Bilinear Algebra Pencils

### 1.1 The Discrete Rungs Obstruction and Cohomological Rigidity

Just as the integer hyperoperations $(+, \times, \wedge, \dots)$ sit at isolated rungs separated by a no-go wall for simultaneous algebraic identities (`theorems/no_go.md`), the classical division algebras $(\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O})$ sit at isolated rungs governed by three classical obstructions:

1. **Hurwitz's Theorem (1898; `[CITED]`):** Every finite-dimensional real unital composition algebra with positive-definite quadratic norm $N(xy) = N(x)N(y)$ has dimension $n \in \{1, 2, 4, 8\}$ and is isomorphic to $\mathbb{R}, \mathbb{C}, \mathbb{H},$ or $\mathbb{O}$. Relaxing positive-definiteness to non-degeneracy adds only the split composition algebras $\mathbb{C}' \cong \mathbb{R}\oplus\mathbb{R}$, $\mathbb{H}' \cong M_2(\mathbb{R})$, and $\mathbb{O}'$ (Zorn's vector matrices) in dimensions $2, 4, 8$.
2. **Adams' Theorem (1960) / Kervaire–Milnor (1958; `[CITED]`):** Even dropping the norm, unitality, and alternativity completely, a finite-dimensional real division algebra (no nonzero zero divisors; equivalently, $S^{n-1}$ is parallelizable / Hopf invariant one) exists only for $n \in \{1, 2, 4, 8\}$.
3. **Deformation Rigidity (`[PROVED]` + `[CITED]`):** Within their defining equational varieties, $\mathbb{H}$ and $\mathbb{O}$ admit **no** non-trivial infinitesimal deformations.

**Theorem 1.1 (Cohomological rigidity of $\mathbb{H}$ and $\mathbb{O}$; `[PROVED]` via exact linear algebra, `[CITED]` classical).**
1. *For the associative algebra $\mathbb{H}$, the space of Hochschild $2$-cocycles $Z^2_{\mathrm{Hoch}}(\mathbb{H}, \mathbb{H}) \subset \operatorname{Hom}_{\mathbb{R}}(\mathbb{H}^{\otimes 2}, \mathbb{H})$ (first-order associative deformations) coincides identically with the space of $2$-coboundaries $B^2(\mathbb{H}, \mathbb{H}) = \{\delta f(x, y) = f(x)y + xf(y) - f(xy) : f \in \operatorname{End}_{\mathbb{R}}(\mathbb{H})\}$:*
   $$\dim_{\mathbb{R}} \operatorname{Der}(\mathbb{H}) = 3, \qquad \dim_{\mathbb{R}} B^2(\mathbb{H}, \mathbb{H}) = \dim_{\mathbb{R}} Z^2_{\mathrm{Hoch}}(\mathbb{H}, \mathbb{H}) = 13 \quad\Longrightarrow\quad H^2_{\mathrm{Hoch}}(\mathbb{H}, \mathbb{H}) = 0. \tag{1.1}$$
2. *For the alternative algebra $\mathbb{O}$, let $Z^2_{\mathrm{Alt}}(\mathbb{O}, \mathbb{O}) \subset \operatorname{Hom}_{\mathbb{R}}(\mathbb{O}^{\otimes 2}, \mathbb{O})$ denote the space of infinitesimal alternative deformations $\mu$ satisfying the linearized left- and right-alternativity equations*
   $$\delta_{\mathrm{assoc}}\mu(x, y, z) + \delta_{\mathrm{assoc}}\mu(y, x, z) = 0, \qquad \delta_{\mathrm{assoc}}\mu(z, x, y) + \delta_{\mathrm{assoc}}\mu(z, y, x) = 0,$$
   *where $\delta_{\mathrm{assoc}}\mu(x, y, z) := \mu(x, y)z + \mu(xy, z) - x\mu(y, z) - \mu(x, yz)$. Then $Z^2_{\mathrm{Alt}}(\mathbb{O}, \mathbb{O}) = B^2(\mathbb{O}, \mathbb{O})$:*
   $$\dim_{\mathbb{R}} \operatorname{Der}(\mathbb{O}) = 14, \qquad \dim_{\mathbb{R}} B^2(\mathbb{O}, \mathbb{O}) = \dim_{\mathbb{R}} Z^2_{\mathrm{Alt}}(\mathbb{O}, \mathbb{O}) = 50 \quad\Longrightarrow\quad H^2_{\mathrm{Alt}}(\mathbb{O}, \mathbb{O}) = 0. \tag{1.2}$$

*Proof.*
(1) Classically, $\mathbb{H}$ is a finite-dimensional central simple (hence separable) real associative algebra, so $H^p_{\mathrm{Hoch}}(\mathbb{H}, M) = 0$ for all $p \ge 1$ and every bimodule $M$. Independently, in `scratch/verify_algebra_interpolation.py` (Check 1), we assemble the integer linear systems for $\delta : \mathbb{Q}^{16} \to \mathbb{Q}^{64}$ and $\delta_{\mathrm{assoc}} : \mathbb{Q}^{64} \to \mathbb{Q}^{256}$ and compute exact ranks over $\mathbb{Q}$ (`DomainMatrix(..., QQ)`): $\operatorname{rank}_{\mathbb{Q}}(\delta) = 13$ (hence $\dim \operatorname{Der}(\mathbb{H}) = 16 - 13 = 3$) and $\operatorname{rank}_{\mathbb{Q}}(\delta_{\mathrm{assoc}}) = 51$ (hence $\dim Z^2_{\mathrm{Hoch}}(\mathbb{H}) = 64 - 51 = 13$). Since $B^2 \subseteq Z^2_{\mathrm{Hoch}}$ over $\mathbb{Q}$, we have $H^2_{\mathrm{Hoch}}(\mathbb{H}, \mathbb{H}) = 0$ (and by base extension, over $\mathbb{R}$ and $\mathbb{C}$).

(2) For $\mathbb{O}$ over $\mathbb{Q}$ (exact integer structure constants $C_{ijk} \in \{-1, 0, 1\}$), exact rank over $\mathbb{Q}$ gives $\operatorname{rank}_{\mathbb{Q}}(\delta) = 50$, hence $\dim \operatorname{Der}(\mathbb{O}) = 64 - 50 = 14$ and $\dim_{\mathbb{Q}} B^2(\mathbb{O}) = 50$. Direct exact substitution over $\mathbb{Q}$ verifies $B^2(\mathbb{O}) \subseteq Z^2_{\mathrm{Alt}}(\mathbb{O})$ (zero residual on every basis coboundary), giving the exact lower bound $\dim_{\mathbb{Q}} Z^2_{\mathrm{Alt}}(\mathbb{O}) \ge 50$, i.e. $\operatorname{rank}_{\mathbb{Q}}(M_{\mathrm{Alt}}) \le 512 - 50 = 462$, where $M_{\mathrm{Alt}}$ is the integer constraint matrix for $Z^2_{\mathrm{Alt}}(\mathbb{O})$. Reducing $M_{\mathrm{Alt}}$ modulo the prime $p = 10^9 + 7$, exact rank computation over $\mathbb{F}_p$ yields $\operatorname{rank}_{\mathbb{F}_p}(M_{\mathrm{Alt}}) = 462$. Because reduction mod $p$ cannot increase rank ($\operatorname{rank}_{\mathbb{Q}}(M_{\mathrm{Alt}}) \ge \operatorname{rank}_{\mathbb{F}_p}(M_{\mathrm{Alt}})$), we obtain the exact sandwich $462 \le \operatorname{rank}_{\mathbb{Q}}(M_{\mathrm{Alt}}) \le 462$, hence $\dim_{\mathbb{Q}} Z^2_{\mathrm{Alt}}(\mathbb{O}) = 50 = \dim_{\mathbb{Q}} B^2(\mathbb{O})$, and therefore $H^2_{\mathrm{Alt}}(\mathbb{O}, \mathbb{O}) = 0$ over $\mathbb{Q}$, $\mathbb{R}$, and $\mathbb{C}$. $\blacksquare$

**Consequence (The Three Escape Routes):** Because the division-algebra dimensions are discrete and both $\mathbb{H}$ (associative) and $\mathbb{O}$ (alternative) are infinitesimally rigid, any continuous interpolation $\mathbb{H} \leadsto \mathbb{O}$ must embed $\mathbb{H}$ into an 8D carrier and relax at least one classical axiom:
- **Route A (Cayley–Dickson $\gamma$-family, §2.1–2.2):** Preserve alternativity and the composition law everywhere, paying the price of a **singular/degenerate wall** at $\gamma = 0$ where the norm degenerates and a nilpotent ideal opens up.
- **Route B (Bilinear pencil $\star_q$, §2.3–2.4):** Interpolate linearly on $\mathbb{H} \oplus \mathbb{H}\ell$ from associative dual quaternions $\mathbb{D}\otimes\mathbb{H}$ to $\mathbb{O}$, paying the price of **breaking alternativity** everywhere in the interior $q \notin \{0, 1\}$.
- **Route C ($U(1)$ 3-cocycle rotation, §2.5):** Deform the **ambient monoidal category** $\operatorname{Vec}_{\mathbb{Z}_2^3}^{\phi_t}$ over $\mathbb{C}$ so the algebra stays associative *inside the moving category*.

---

### 1.2 General Bilinear Algebra Pencils

Let $V$ be a vector space over a field $k$ (we take $k = \mathbb{R}$ or $\mathbb{C}$), and let $\star_0, \star_1 : V \times V \to V$ be two $k$-bilinear products. For any $q \in k$, define the **bilinear algebra pencil**
$$x \star_q y := (1 - q)(x \star_0 y) + q(x \star_1 y) = x \star_0 y + q\,\Delta(x, y), \qquad \Delta(x, y) := x \star_1 y - x \star_0 y. \tag{1.3}$$
Define the **degeneracy locus** (agreement set / base locus) and **mixed associator** by
$$\mathcal{L}(\star_0, \star_1) := \{(x, y) \in V^2 : x \star_0 y = x \star_1 y\} = \ker \Delta, \tag{1.4}$$
$$\mathcal{M}(x, y, z) := (x \star_0 y) \star_1 z + (x \star_1 y) \star_0 z - x \star_0 (y \star_1 z) - x \star_1 (y \star_0 z). \tag{1.5}$$

**Theorem 1.2 (Universal structural identities of bilinear algebra pencils; `[PROVED]`, checked `[NUMERICAL]`).**
*For any two bilinear products $\star_0, \star_1$ on $V$ and any $q \in k$:*
1. *(Unitality persistence)* *If $1 \in V$ is a two-sided unit for both $\star_0$ and $\star_1$, then $1 \star_q x = x \star_q 1 = x$ for every $q \in k$ and every $x \in V$.*
2. *(Exact base-locus / stationary-set invariance)* *For every $(x, y) \in V^2$, the following are equivalent:*
   - $(x, y) \in \mathcal{L}(\star_0, \star_1)$;
   - *the map $q \mapsto x \star_q y$ is constant on $k$ (and $\partial_q(x \star_q y) = 0$ at every/any $q$);*
   - $x \star_{q_1} y = x \star_{q_2} y$ *for some (equivalently all) distinct $q_1 \neq q_2$ in $k$.*
   *In particular, if $1$ is a shared unit, then $(V \times k\cdot 1) \cup (k\cdot 1 \times V) \subseteq \mathcal{L}(\star_0, \star_1)$.*
3. *(Quadratic associator identity)* *For all $x, y, z \in V$ and all $q \in k$,*
   $$[x, y, z]_q = (1 - q)^2 [x, y, z]_0 + q^2 [x, y, z]_1 + q(1 - q)\,\mathcal{M}(x, y, z), \tag{1.6}$$
   *and equivalently in Taylor form around $q = 0$,*
   $$[x, y, z]_q = [x, y, z]_0 + q\bigl(\mathcal{M}(x, y, z) - 2[x, y, z]_0\bigr) + q^2\,[x, y, z]_\Delta, \tag{1.7}$$
   *where $[x, y, z]_\Delta := \Delta(\Delta(x, y), z) - \Delta(x, \Delta(y, z)) = [x, y, z]_0 + [x, y, z]_1 - \mathcal{M}(x, y, z)$.*
4. *(Interior associativity and alternativity dichotomy)*
   - *Suppose both $\star_0$ and $\star_1$ are **associative** ($[\cdot,\cdot,\cdot]_0 \equiv [\cdot,\cdot,\cdot]_1 \equiv 0$). Then $[x, y, z]_q = q(1 - q)\,\mathcal{M}(x, y, z) = -q(1 - q)\,[x, y, z]_\Delta$. Hence an interior algebra $\star_{q_*}$ ($q_* \in k \setminus \{0, 1\}$) is associative **if and only if** $\mathcal{M} \equiv 0$, **if and only if** $\Delta = \star_1 - \star_0$ is associative, in which case **every** $\star_q$ ($q \in k$) is associative (a compatible bi-associative pair).*
   - *Suppose both $\star_0$ and $\star_1$ are **alternative** (resp. **flexible**). Then*
     $$[x, x, y]_q = q(1 - q)\,\mathcal{M}(x, x, y), \qquad [y, x, x]_q = q(1 - q)\,\mathcal{M}(y, x, x), \qquad [x, y, x]_q = q(1 - q)\,\mathcal{M}(x, y, x). \tag{1.8}$$
     *Hence an interior algebra $\star_{q_*}$ ($q_* \in k \setminus \{0, 1\}$) is left-alternative (resp. right-alternative, flexible) **if and only if** $\mathcal{M}(x, x, y) \equiv 0$ (resp. $\mathcal{M}(y, x, x) \equiv 0$, $\mathcal{M}(x, y, x) \equiv 0$), **if and only if** $\Delta$ has that property, in which case **every** $\star_q$ ($q \in k$) has that property. Otherwise, the identity holds **exclusively at the rungs $q \in \{0, 1\}$**.*
   - *If $\star_0$ is associative and $\star_1$ is non-associative, then $[x, y, z]_q = q\bigl(\mathcal{M}(x, y, z) + q([x, y, z]_1 - \mathcal{M}(x, y, z))\bigr)$. Thus an interior $q_* \notin \{0, 1\}$ can be associative only if $\mathcal{M} = -\frac{q_*}{1 - q_*}[\cdot, \cdot, \cdot]_1$ identically on $V^3$ (at most one isolated point $q_*$).*

*Proof.*
(1) $1 \star_q x = (1-q)(1\star_0 x) + q(1\star_1 x) = (1-q)x + qx = x$, and symmetrically for $x \star_q 1$.
(2) $x \star_{q_2} y - x \star_{q_1} y = (q_2 - q_1)\Delta(x, y)$ and $\partial_q(x \star_q y) = \Delta(x, y)$ identically; since $k$ is a field, $(q_2 - q_1)\Delta(x, y) = 0$ for $q_1 \neq q_2$ iff $\Delta(x, y) = 0$.
(3) Expanding $(x \star_q y)\star_q z = (1-q)^2(x\star_0 y)\star_0 z + q^2(x\star_1 y)\star_1 z + q(1-q)[(x\star_0 y)\star_1 z + (x\star_1 y)\star_0 z]$ and subtracting the analogous expansion of $x \star_q (y \star_q z)$ yields (1.6). Expanding $(1 - q)^2 = 1 - 2q + q^2$ and $q(1 - q) = q - q^2$ gives the coefficient of $q^2$ as $[x,y,z]_0 + [x,y,z]_1 - \mathcal{M}(x,y,z)$, which equals $\Delta(\Delta(x,y), z) - \Delta(x, \Delta(y, z)) = [x,y,z]_\Delta$ by direct expansion of $\Delta = \star_1 - \star_0$, proving (1.7).
(4) Immediate from (1.6)–(1.7) since $q_*(1 - q_*) \neq 0$ for $q_* \in k \setminus \{0, 1\}$ over a field $k$. $\blacksquare$

*(Numerical sanity check on random 8D unital tensors in `scratch/verify_algebra_interpolation.py`: error $7.78 \times 10^{-14}$ for (1.6) and $6.70 \times 10^{-14}$ for $[x,y,z]_\Delta = [x,y,z]_0 + [x,y,z]_1 - \mathcal{M}(x,y,z)$.)*

---

## Part II — Three Concrete $\mathbb{H} \leadsto \mathbb{O}$ Interpolations

### 2.1 The Cayley–Dickson $\gamma$-Family $\mathcal{O}_\gamma$ (and Lower Rungs $\mathbb{R} \leadsto \mathbb{C} \leadsto \mathbb{H}$)

Before analyzing $\mathbb{H} \leadsto \mathbb{O}$, recall how the generalized Cayley–Dickson doubling $A_\gamma := (A \oplus A\ell, \cdot_\gamma)$ with parameter $\gamma \in \mathbb{R}$,
$$(a, b) \cdot_\gamma (c, d) := (ac + \gamma\bar{d}b,\; da + b\bar{c}), \tag{2.1}$$
behaves across the lower rungs of the Hurwitz ladder:
- **$\mathbb{R} \leadsto \mathbb{C}$ ($A = \mathbb{R}$, trivial conjugation $\bar{a} = a$):** $(a, b)\cdot_\gamma (c, d) = (ac + \gamma bd,\; ad + bc)$ yields $\mathbb{C}$ ($\gamma < 0$), the dual numbers $\mathbb{D} = \mathbb{R}[\varepsilon]/(\varepsilon^2)$ ($\gamma = 0$), and the split-complex numbers $\mathbb{C}' \cong \mathbb{R}\oplus\mathbb{R}$ ($\gamma > 0$). Every $\gamma \in \mathbb{R}$ is **commutative and associative**.
- **$\mathbb{C} \leadsto \mathbb{H}$ ($A = \mathbb{C}$, complex conjugation):** $(a, b)\cdot_\gamma (c, d) = (ac + \gamma\bar{d}b,\; da + b\bar{c})$ yields $\mathbb{H}$ ($\gamma < 0$), a degenerate non-commutative algebra $\mathcal{H}_0$ ($\gamma = 0$), and the split-quaternions $\mathbb{H}' \cong M_2(\mathbb{R})$ ($\gamma > 0$). Because $\mathbb{C}$ is commutative and associative, a 2-line check gives $((a,b)\cdot_\gamma (c,d))\cdot_\gamma (e,f) = (a,b)\cdot_\gamma((c,d)\cdot_\gamma (e,f))$ for **every** $\gamma \in \mathbb{R}$—including $\gamma = 0$, which is **associative**!

At the next rung $A = \mathbb{H}$, non-commutativity of $\mathbb{H}$ dramatically changes the singular wall $\gamma = 0$. Denote $\mathcal{O}_\gamma := (\mathbb{H} \oplus \mathbb{H}\ell, \cdot_\gamma)$ with quadratic form $N_\gamma(a, b) := |a|^2 - \gamma |b|^2$.

**Theorem 2.1 (Exact structure of the Cayley–Dickson $\gamma$-family $\mathcal{O}_\gamma$; `[PROVED]`).**
*For every $\gamma \in \mathbb{R}$ (and, replacing $|\cdot|^2$ by the $\mathbb{C}$-bilinear quadratic form $Q_{\mathbb{H}}(a) = a\bar{a}$, for every $\gamma \in \mathbb{C}$ on $\mathbb{H}_{\mathbb{C}}\oplus\mathbb{H}_{\mathbb{C}}\ell$):*
1. *(Exact composition law)* $N_\gamma(x \cdot_\gamma y) = N_\gamma(x)\,N_\gamma(y)$ *for all $x, y \in \mathcal{O}_\gamma$. For $\gamma < 0$, $\mathcal{O}_\gamma \cong \mathbb{O}$ via $(a, b) \mapsto (a, \sqrt{|\gamma|}\,b)$; for $\gamma > 0$, $\mathcal{O}_\gamma \cong \mathbb{O}'$ (split-octonions) via $(a, b) \mapsto (a, \sqrt{\gamma}\,b)$; at $\gamma = 0$, $N_0(a, b) = |a|^2$ is degenerate with radical $I := 0 \oplus \mathbb{H}\ell$ satisfying $I \cdot_0 I = 0$.*
2. *(Exact associator formula)* *For all $x = (a, b)$, $y = (c, d)$, $z = (e, f) \in \mathbb{H} \oplus \mathbb{H}\ell$,*
   $$[(a, b), (c, d), (e, f)]_\gamma = \Bigl(\gamma\bigl([\bar{d}b, e] + [\bar{f}d, a] + [\bar{f}b, \bar{c}]\bigr),\;\; f[a, c] - d[a, e] + b[c, e] + \gamma\bigl(f\bar{d}b - b\bar{d}f\bigr)\Bigr). \tag{2.2}$$
3. *(Universal alternativity and flexibility)* *$\mathcal{O}_\gamma$ is left-alternative, right-alternative, and flexible for **every** $\gamma \in \mathbb{R}$ (and $\gamma \in \mathbb{C}$).*
4. *(Persistence of non-associativity at the singular wall $\gamma = 0$)* *At $\gamma = 0$,*
   $$[(a, b), (c, d), (e, f)]_0 = \bigl(0,\; f[a, c] - d[a, e] + b[c, e]\bigr). \tag{2.3}$$
   *In particular, while $[(0, 1), (0, i), (j, 0)]_0 = (0, 0)$ (any triple with at least two entries in $I = 0\oplus\mathbb{H}\ell$ associates because $I \cdot_0 I = 0$), $\mathcal{O}_0$ is **still strictly non-associative**:*
   $$[(a, 0), (c, 0), (0, f)]_0 = (0, f[a, c]), \qquad [(0, b), (c, 0), (e, 0)]_0 = (0, b[c, e]), \qquad [(a, 0), (0, d), (e, 0)]_0 = (0, -d[a, e]). \tag{2.4}$$
   *Concretely, $[(i, 0), (j, 0), (0, 1)]_0 = (0, 2k)$, $[(0, 1), (i, 0), (j, 0)]_0 = (0, 2k)$, and $[(i, 0), (0, 1), (j, 0)]_0 = (0, -2k)$.*

*Proof.*
(1) Using $|u + v|^2 = |u|^2 + |v|^2 + 2\operatorname{Re}(u\bar{v})$ and $\operatorname{Re}(uv) = \operatorname{Re}(vu)$ in $\mathbb{H}$,
$$\begin{aligned}
N_\gamma\bigl((a, b)\cdot_\gamma (c, d)\bigr) &= |ac + \gamma\bar{d}b|^2 - \gamma|da + b\bar{c}|^2 \\
&= \bigl(|a|^2|c|^2 + \gamma^2|d|^2|b|^2 + 2\gamma\operatorname{Re}(ac\bar{b}d)\bigr) - \gamma\bigl(|d|^2|a|^2 + |b|^2|c|^2 + 2\operatorname{Re}(dac\bar{b})\bigr) \\
&= (|a|^2 - \gamma|b|^2)(|c|^2 - \gamma|d|^2) = N_\gamma(a, b)\,N_\gamma(c, d),
\end{aligned}$$
since $\operatorname{Re}(ac\bar{b}d) = \operatorname{Re}(dac\bar{b})$. The rescaling $(a, b) \mapsto (a, \sqrt{|\gamma|}\,b)$ sends $\gamma \bar{d}b$ to $\operatorname{sgn}(\gamma)\,\overline{(\sqrt{|\gamma|}d)}(\sqrt{|\gamma|}b)$, proving $\mathcal{O}_\gamma \cong \mathbb{O}$ for $\gamma < 0$ and $\mathcal{O}_\gamma \cong \mathbb{O}'$ for $\gamma > 0$.

(2) Expanding both parenthesizations directly in the associative algebra $\mathbb{H}$:
$$(x\cdot_\gamma y)\cdot_\gamma z = \Bigl(ace + \gamma(\bar{d}be + \bar{f}da + \bar{f}b\bar{c}),\; fac + da\bar{e} + b\bar{c}\bar{e} + \gamma f\bar{d}b\Bigr),$$
$$x\cdot_\gamma (y\cdot_\gamma z) = \Bigl(ace + \gamma(a\bar{f}d + \bar{c}\bar{f}b + e\bar{d}b),\; fca + d\bar{e}a + b\bar{e}\bar{c} + \gamma b\bar{d}f\Bigr).$$
Subtracting gives first slot $\gamma([\bar{d}b, e] + [\bar{f}d, a] + [\bar{f}b, \bar{c}])$ and second slot $f[a, c] + d[a, \bar{e}] + b[\bar{c}, \bar{e}] + \gamma(f\bar{d}b - b\bar{d}f)$. Because $\bar{q} = 2\operatorname{Re}(q) - q$ and real parts commute with everything in $\mathbb{H}$, we have $[a, \bar{e}] = -[a, e]$ and $[\bar{c}, \bar{e}] = [c, e]$, yielding (2.2).

(3) Setting $y = x$ ($c = a, d = b$) in (2.2): in the first slot, $\bar{b}b = |b|^2 \in \mathbb{R}$ commutes with $e$, and $[\bar{f}b, a] + [\bar{f}b, \bar{a}] = [\bar{f}b, a + \bar{a}] = 0$ since $a + \bar{a} = 2\operatorname{Re}(a) \in \mathbb{R}$; in the second slot, $f[a, a] - b[a, e] + b[a, e] = 0$ and $f\bar{b}b - b\bar{b}f = |b|^2(f - f) = 0$. Hence $[x, x, z]_\gamma \equiv 0$. Right-alternativity ($z = y$, i.e. $e = c, f = d$) follows symmetrically: $[\bar{d}b, c + \bar{c}] = 0$, $[\bar{d}d, a] = 0$, $d[a, c] - d[a, c] + b[c, c] = 0$, and $d\bar{d}b - b\bar{d}d = 0$. Flexibility follows automatically from left- and right-alternativity (and is also immediate from (2.2) at $z = x$).

(4) Setting $\gamma = 0$ in (2.2) gives (2.3) and (2.4). Conceptually, $(a, 0)\cdot_0(0, d) = (0, da)$ turns $\mathbb{H}\ell$ into a *right* $\mathbb{H}$-module acting on the left, while $(0, b)\cdot_0(c, 0) = (0, b\bar{c})$ acts via the anti-automorphism $c \mapsto \bar{c}$; both reverse multiplication order on the non-commutative base $\mathbb{H}$, preventing associativity from recovering at $\gamma = 0$. *(Symbolically verified across all 24 coordinates in `scratch/verify_algebra_interpolation.py`, Check 2.)* $\blacksquare$

---

### 2.2 Derivation Lie Algebra Jump & Inönü–Wigner Contraction at $\gamma = 0$

A subtle algebraic-geometric phenomenon occurs in the derivation Lie algebra $\operatorname{Der}(\mathcal{O}_\gamma)$ as $\gamma$ passes through $0$: by upper semicontinuity of nullity, the symmetry dimension **jumps up** at the singular wall, producing the Inönü–Wigner contraction of $\mathfrak{g}_2$ extended by a new grading derivation.

**Theorem 2.2 (Exact derivation Lie algebra $\operatorname{Der}(\mathcal{O}_\gamma)$ and $\gamma = 0$ contraction; `[PROVED]`).**
1. *For every $\gamma < 0$, $\operatorname{Der}(\mathcal{O}_\gamma) \cong \mathfrak{g}_2$ (compact real form, $\dim = 14$, Killing signature $(0, 14, 0)$).*
2. *For every $\gamma > 0$, $\operatorname{Der}(\mathcal{O}_\gamma) \cong \mathfrak{g}_{2(2)}$ (split real form, $\dim = 14$, Killing signature $(8, 6, 0)$).*
3. *At the singular wall $\gamma = 0$, the derivation algebra has dimension **$15$** and explicit block-triangular parameterization*
   $$D(a, b) = \bigl([p, a],\; R(a) + s_0 b + [p, b]\bigr), \qquad p \in \operatorname{Im}\mathbb{H},\;\; s_0 \in \mathbb{H},\;\; R \in \mathcal{R}_8, \tag{2.5}$$
   *where $\mathcal{R}_8 := \{R \in \operatorname{End}_{\mathbb{R}}(\mathbb{H}) : R(1) = 0,\; R(ac) = R(c)a + R(a)\bar{c}\}$ is the $8$-dimensional real space uniquely parameterized by $(R(i), R(j)) \in \mathbb{H}^2$ via $R(k) = R(j)i - R(i)j$.*
4. *(Levi / semidirect decomposition at $\gamma = 0$)* *Decomposing $s_0 = \lambda + s \in \mathbb{R} \oplus \operatorname{Im}\mathbb{H}$ and shifting to the commuting basis $P'_p(a, b) := ([p, a], -bp)$, $S_s(a, b) := (0, sb)$, $E(a, b) := (0, b)$, and $R(a, b) := (0, R(a))$, we have the exact Lie algebra isomorphism*
   $$\operatorname{Der}(\mathcal{O}_0) \;\cong\; \bigl(\mathfrak{so}(3)_{P'} \oplus \mathfrak{so}(3)_S \oplus \mathbb{R}\cdot E\bigr) \ltimes \mathbb{R}^8, \qquad \dim = 3 + 3 + 1 + 8 = 15, \tag{2.6}$$
   *with Killing signature **$(1, 6, 8)$** (since $\operatorname{tr}(\operatorname{ad}_E^2) = +8$ via $[E, R] = +R$ on the $8$-dimensional abelian radical $\mathcal{R}_8 \cong \mathbb{R}^8$, while $\mathfrak{so}(4) \cong \mathfrak{so}(3)_{P'} \oplus \mathfrak{so}(3)_S$ has Killing signature $(0, 6, 0)$). The codimension-$1$ ideal $\mathfrak{so}(4) \ltimes \mathbb{R}^8$ ($\dim = 14$, trace-free derivations) is the exact Inönü–Wigner contraction of $\mathfrak{g}_2 = \mathfrak{so}(4) \oplus \mathbf{8}$ as $\gamma \to 0$.*

*Proof.*
(1)–(2) Follow from $\mathcal{O}_\gamma \cong \mathbb{O}$ ($\gamma < 0$) and $\mathcal{O}_\gamma \cong \mathbb{O}'$ ($\gamma > 0$) together with $\operatorname{Der}(\mathbb{O}) \cong \mathfrak{g}_2$ and $\operatorname{Der}(\mathbb{O}') \cong \mathfrak{g}_{2(2)}$ (`[CITED]`, and verified by exact rational nullspace and Killing-form computation at $\gamma = \pm 1, \pm \frac12$ in `scratch/verify_algebra_interpolation.py`, Check 2).

(3) Write $D(a, b) = (P(a) + Q(b),\; R(a) + S(b))$ with $P, Q, R, S \in \operatorname{End}_{\mathbb{R}}(\mathbb{H})$, and impose $D(x\cdot_0 y) = D(x)\cdot_0 y + x\cdot_0 D(y)$ on the four block pairs of $(a,b)\cdot_0(c,d) = (ac, da + b\bar{c})$:
- *Block $(I, I)$:* $x = (0, b), y = (0, d)$ gives $0 = (0, d\,Q(b) + b\,\overline{Q(d)})$. Setting $d = 1$ gives $Q(b) = -b\overline{Q(1)}$; setting $b = 1$ shows $u := Q(1) \in \operatorname{Im}\mathbb{H}$, so $Q(b) = bu$. Substituting back yields $dbu - bu\bar{d} = 0$; taking $b = 1$ and $d = u$ gives $2u^2 = -2|u|^2 = 0$, hence $u = 0$ and **$Q \equiv 0$**.
- *Block $(\mathbb{H}, \mathbb{H})$:* $x = (a, 0), y = (c, 0)$ yields $P(ac) = P(a)c + aP(c)$ (so $P \in \operatorname{Der}(\mathbb{H})$, i.e. $P(a) = [p, a]$ for a unique $p \in \operatorname{Im}\mathbb{H}$) and $R(ac) = R(c)a + R(a)\bar{c}$. Setting $a = c = 1$ gives $R(1) = 0$. By bilinearity and $R(1) = 0$, the equation holds on $\mathbb{H} \times \mathbb{H}$ iff it holds on $\{i, j, k\}^2$, where $\bar{c} = -c$, giving $R(ac) = R(c)a - R(a)c$. For $a = c$ this is $0 = 0$; for distinct pairs it reduces to the three cyclic equations $R(k) = R(j)i - R(i)j$, $R(i) = R(k)j - R(j)k$, $R(j) = R(i)k - R(k)i$. Substituting the first into the second and third gives $(R(j)i - R(i)j)j - R(j)k = R(j)k + R(i) - R(j)k = R(i)$ and $R(i)k - (R(j)i - R(i)j)i = R(i)k + R(j) - R(i)k = R(j)$ identically! Thus $(R(i), R(j)) \in \mathbb{H}^2$ is completely unconstrained, proving $\dim_{\mathbb{R}} \mathcal{R}_8 = 8$.
- *Blocks $(\mathbb{H}, I)$ and $(I, \mathbb{H})$:* Give $S(da) = S(d)a + d[p, a]$ and $S(b\bar{c}) = S(b)\bar{c} + b[p, \bar{c}]$. Setting $d = 1$ in the first yields $S(a) = s_0 a + [p, a]$ with $s_0 := S(1) \in \mathbb{H}$, which satisfies both block equations identically for every $s_0 \in \mathbb{H}$.

(4) Setting $P'_p := D_{p, 0, 0} - S_p$ gives $P'_p(a, b) = ([p, a], -bp)$. Since left and right quaternion multiplications commute, $[P'_p, S_s] = 0$, $[P'_p, E] = [S_s, E] = 0$, and $[P'_{p_1}, P'_{p_2}] = P'_{[p_1, p_2]}$, $[S_{s_1}, S_{s_2}] = S_{[s_1, s_2]}$. For any $R_1, R_2 \in \mathcal{R}_8$, $R_1 R_2(a, b) = R_1(0, R_2(a)) = (0, 0)$ (so $\mathcal{R}_8$ is an $8$-dimensional abelian ideal), and $[E, R](a, b) = (0, R(a)) - (0, 0) = R(a, b)$. Exact rational nullspace computation in `scratch/verify_algebra_interpolation.py` (Check 2) independently confirms $\dim \operatorname{Der}(\mathcal{O}_0) = 15$, Killing signature $(1, 6, 8)$, and all commutation relations. $\blacksquare$

---

### 2.3 The Dual-Quaternion-to-Octonion Bilinear Pencil $\star_q$

We now turn to **Route B**: the bilinear pencil $\star_q := (1 - q)\star_0 + q\star_1$ on $\mathbb{H} \oplus \mathbb{H}\ell$ connecting
- **$\star_0$ (associative dual quaternions $\mathbb{D} \otimes_{\mathbb{R}} \mathbb{H} = \mathbb{H}[\varepsilon]/(\varepsilon^2)$):** $(a, b) \star_0 (c, d) := (ac,\; ad + bc)$,
- **$\star_1$ (Hurwitz octonions $\mathbb{O}$):** $(a, b) \star_1 (c, d) := (ac - \bar{d}b,\; da + b\bar{c})$,

so that for every $q \in \mathbb{R}$ (or $q \in \mathbb{C}$ on $\mathbb{H}_{\mathbb{C}}\oplus\mathbb{H}_{\mathbb{C}}\ell$),
$$(a, b) \star_q (c, d) = \Bigl(ac - q\bar{d}b,\;\; (1 - q)(ad + bc) + q(da + b\bar{c})\Bigr), \tag{2.7}$$
with velocity tensor $\Delta((a, b), (c, d)) = (-\bar{d}b,\; [d, a] - 2b\operatorname{Im}(c))$.

**Theorem 2.3 (Exact degeneracy locus, interior law-breaking, and Hurwitz defect of $\star_q$; `[PROVED]`).**
1. *(Exact degeneracy locus)* *The $q$-invariant agreement set $\mathcal{L}(\star_0, \star_1) \subset (\mathbb{H}\oplus\mathbb{H}\ell)^2 \cong \mathbb{R}^{16}$ is the union of two irreducible real algebraic varieties:*
   $$\mathcal{L}(\star_0, \star_1) = \underbrace{\bigl\{((a, 0), (c, d)) : [a, d] = 0\bigr\}}_{\mathcal{L}_I,\;\dim = 10} \;\cup\; \underbrace{\bigl\{((a, b), (c, 0)) : c \in \mathbb{R}\bigr\}}_{\mathcal{L}_{II},\;\dim = 9}, \tag{2.8}$$
   *with $5$-dimensional intersection $\mathcal{L}_I \cap \mathcal{L}_{II} = \{((a, 0), (c, 0)) : a \in \mathbb{H},\; c \in \mathbb{R}\}$, containing the entire quaternionic subalgebra $\mathbb{H} \times \mathbb{H} \subset \mathcal{L}_I$ ($\dim = 8$) and both unit axes $(\mathbb{R}\cdot 1 \times \mathbb{O}) \cup (\mathbb{O} \times \mathbb{R}\cdot 1)$.*
2. *(Complete interior law-breaking over $\mathbb{C}$)* *For every $q \in \mathbb{C}$, the left-alternativity, right-alternativity, flexibility, and third-power-associativity defects factor identically as $q(1 - q)\mathcal{M}(\cdots)$, and **every one of them is nonzero for all $q \in \mathbb{C} \setminus \{0, 1\}$**:*
   $$\begin{aligned}
   [(i, 1), (i, 1), (j, 0)]_q &= \bigl(2q(q - 1)j,\; 0\bigr), \\
   [(j, 0), (i, 1), (i, 1)]_q &= \bigl(0,\; 4q(q - 1)k\bigr), \\
   [(i, 1 + j), (i, 1 + j), (i, 1 + j)]_q &= \bigl(4q(q - 1)(i + k),\; -4q(q - 1)\bigr).
   \end{aligned} \tag{2.9}$$
   *Moreover, for the symmetrized product $x \circ_q y := \frac12(x\star_q y + y\star_q x)$ and commutator $[x, y]_q := x\star_q y - y\star_q x$, the **Jordan identity** $((x\circ_q x)\circ_q y)\circ_q x = (x\circ_q x)\circ_q (y\circ_q x)$ and the **Malcev identity** $J_q(x, y, [x, z]_q) = [J_q(x, y, z), x]_q$ hold over $\mathbb{C}$ **if and only if $q \in \{0, 1\}$**.*
3. *(Exact Hurwitz norm defect)* *For all $x, y \in \mathbb{H}\oplus\mathbb{H}\ell$ and $q \in \mathbb{R}$,*
   $$N_q(x, y) := |x \star_q y|^2 - |x|^2 |y|^2 = (1 - q)^2 |\Delta(x, y)|^2 - 2(1 - q)\operatorname{Re}\langle x \star_1 y,\; \Delta(x, y)\rangle, \tag{2.10}$$
   *where $\langle u, v\rangle$ is the standard Euclidean inner product on $\mathbb{R}^8$.*

*Proof.*
(1) $(a, b)\star_0 (c, d) = (a, b)\star_1 (c, d)$ holds iff $\bar{d}b = 0$ and $[d, a] = b(c - \bar{c}) = 2b\operatorname{Im}(c)$. Because $\mathbb{H}$ is a division algebra, $\bar{d}b = 0 \iff b = 0$ or $d = 0$. If $b = 0$, the second equation becomes $[d, a] = 0$ (giving $\mathcal{L}_I$, of real dimension $4 + (4 + 2) = 10$ since the centralizer of a generic $a \in \mathbb{H}\setminus\mathbb{R}$ is 2-dimensional $\mathbb{R}[a]$). If $d = 0$, the second equation becomes $2b\operatorname{Im}(c) = 0 \iff b = 0$ (already in $\mathcal{L}_I$) or $\operatorname{Im}(c) = 0$, i.e. $c \in \mathbb{R}$ (giving $\mathcal{L}_{II}$, of dimension $4 + 4 + 1 = 9$).

(2) Since $\star_0$ is associative and $\star_1$ is alternative, Theorem 1.2(4) gives $[x, x, y]_q = q(1-q)\mathcal{M}(x,x,y)$ and likewise for $[y,x,x]_q$, $[x,y,x]_q$, $[x,x,x]_q$. Direct evaluation of the three explicit witnesses yields (2.9); in particular, the third witness proves $[x, x, x]_q \neq 0$ (hence both third-power associativity and flexibility fail) for all $q \in \mathbb{C} \setminus \{0, 1\}$. For $\circ_q$ and $[\cdot, \cdot]_q$: at $q = 0$ ($\star_0$ associative), $\circ_0$ is a special Jordan algebra and $[\cdot,\cdot]_0$ is a Lie (hence Malcev) algebra; at $q = 1$ ($\star_1 = \mathbb{O}$ alternative), $\circ_1$ is a Jordan spin factor and $[\cdot,\cdot]_1$ is Malcev (`[CITED]`). Computing the monic GCD in $\mathbb{Q}[q]$ of the Jordan-defect and Malcev-defect polynomials over explicit integer witnesses (`scratch/verify_algebra_interpolation.py`, Check 3) yields $q(q - 1)$ for both, proving neither identity holds at any $q \in \mathbb{C} \setminus \{0, 1\}$.

(3) Write $x \star_q y = x \star_1 y - (1 - q)\Delta(x, y)$ and expand $|x \star_q y|^2$ using $|x \star_1 y|^2 = |x|^2 |y|^2$. *(All identities symbolically verified in Check 3.)* $\blacksquare$

---

### 2.4 Exact Division-Algebra Phase Transition at $q = \frac12$

Although alternativity, flexibility, power-associativity, and the Hurwitz norm all break immediately for $q \in (0, 1)$, a **striking surprise** emerges when we test for zero divisors: the bilinear pencil $\star_q$ undergoes a sharp, exact **division-algebra phase transition at the midpoint $q = \frac12$**.

**Theorem 2.4 (Closed-form left-multiplication determinant and exact division-algebra window; `[PROVED]`, checked `[NUMERICAL]`).**
*For every $x = (a, b) \in \mathbb{H} \oplus \mathbb{H}\ell$ and every $q \in \mathbb{R}$ (or $\mathbb{C}$), let $L_x^{(q)} : y \mapsto x \star_q y$ be left multiplication in $(\mathbb{H}\oplus\mathbb{H}\ell, \star_q)$, and decompose $a = a_0 + \operatorname{Im}a$, $\operatorname{Im}b = \operatorname{Im}b_\parallel + \operatorname{Im}b_\perp$ relative to $\operatorname{Im}a$ (so $|\operatorname{Im}a|^2|\operatorname{Im}b_\perp|^2 = |\operatorname{Im}a \times \operatorname{Im}b|^2$). Then:*
1. *(Exact closed-form determinant)*
   $$\det L_x^{(q)} = F_1(x; q)\,F_2(x; q)\,F_3(x; q), \tag{2.11}$$
   *where*
   $$F_1(x; q) = |a|^2 + q|b|^2, \qquad F_2(x; q) = |a|^2 + q(2q - 1)|b|^2, \tag{2.12}$$
   $$\begin{aligned}
   F_3(x; q) &= a_0^4 + a_0^2|\operatorname{Im}a|^2\bigl((2q - 1)^2 + 1\bigr) + |\operatorname{Im}a|^4(2q - 1)^2 + 2q(2q - 1)a_0^2|b|^2 \\
   &\quad + 2q(2q - 1)^2|\operatorname{Im}a|^2\bigl(|b|^2 - |\operatorname{Im}b_\perp|^2\bigr) + 2q(2q - 1)\bigl(q^2 + (q - 1)^2\bigr)|\operatorname{Im}a \times \operatorname{Im}b|^2 \\
   &\quad + q^2(2q - 1)^2|b|^4.
   \end{aligned} \tag{2.13}$$
2. *(Exact midpoint collapse at $q = \frac12$)* *At $q = \frac12$, the product simplifies to $(a, b)\star_{1/2}(c, d) = \bigl(ac - \frac12\bar{d}b,\; \frac12(ad + da) + \operatorname{Re}(c)\,b\bigr)$, and*
   $$\det L_x^{(1/2)} = \frac{1}{2}\,a_0^2\,|a|^4\bigl(2|a|^2 + |b|^2\bigr), \tag{2.14}$$
   *which vanishes on the entire $7$-dimensional hyperplane $\operatorname{Re}(a) = 0$ (witness: $(i, rj) \star_{1/2} (-\frac{r}{2}i, j) = 0$ for every $r \in \mathbb{R}$).*
3. *(Exact real division-algebra window)* *For $q \in \mathbb{R}$,*
   $$(\mathbb{R}^8, \star_q)\text{ is a real division algebra (no nonzero zero divisors)} \quad\Longleftrightarrow\quad q \in \bigl(\tfrac{1}{2}, \infty\bigr). \tag{2.15}$$

*Proof.*
(1) Every automorphism $\varphi \in \operatorname{Aut}(\mathbb{H}) \cong \mathrm{SO}(3)$ commutes with quaternionic conjugation ($\varphi(\bar{c}) = \overline{\varphi(c)}$), so $(a, b) \mapsto (\varphi(a), \varphi(b))$ is an orthogonal algebra automorphism of BOTH $\star_0$ and $\star_1$, hence of every $\star_q$. By $\mathrm{SO}(3)$-invariance of $\det L_x^{(q)}$, we may rotate $x = (a, b)$ into the canonical 5-parameter form $a = a_0 + a_1 i$, $b = b_0 + b_1 i + b_2 j$ (where $|a|^2 = a_0^2 + a_1^2$, $|b|^2 = b_0^2 + b_1^2 + b_2^2$, $|b|^2 - |\operatorname{Im}b_\perp|^2 = b_0^2 + b_1^2$, and $|\operatorname{Im}a \times \operatorname{Im}b|^2 = a_1^2 b_2^2$). In $4 \times 4$ block form $L_x^{(q)} = \begin{pmatrix} A & B \\ C & D \end{pmatrix}$, we have $A = L_a^{\mathbb{H}}$ satisfying $A A^T = |a|^2 I_4$ and $\det A = |a|^4$. For $a \neq 0$, the Schur complement gives $\det L_x^{(q)} = |a|^{-4} \det(|a|^2 D - C A^T B)$, which is computed symbolically in `scratch/verify_algebra_interpolation.py` (Check 3) and equals $F_1 F_2 F_3$ identically; continuity (and direct evaluation at $a = 0$, giving $q^4(2q-1)^3 |b|^8$) extends (2.11) to all $x \in \mathbb{R}^8$.

(2) Substitute $q = \frac12$ (so $2q - 1 = 0$) into (2.7) and (2.11)–(2.13): $F_1 = |a|^2 + \frac12|b|^2$, $F_2 = |a|^2$, $F_3 = a_0^4 + a_0^2|\operatorname{Im}a|^2 = a_0^2 |a|^2$, giving (2.14). Direct calculation confirms $(i, rj)\star_{1/2}(-\frac{r}{2}i, j) = (0, 0)$ for all $r \in \mathbb{R}$.

(3) A finite-dimensional algebra over $\mathbb{R}$ has no nonzero zero divisors iff $\det L_x^{(q)} \neq 0$ for all $x \neq 0$.
- *($\Leftarrow$):* For $q > \frac12$, we have $q > 0$, $2q - 1 > 0$, and $q^2 + (q-1)^2 > 0$. Every term in $F_1$, $F_2$, and $F_3$ is non-negative, while the pure terms $a_0^4 + (2q-1)^2|\operatorname{Im}a|^4 + q^2(2q-1)^2|b|^4$ are strictly positive whenever $(a, b) \neq (0, 0)$. Hence $\det L_x^{(q)} > 0$ for all $x \neq 0$.
- *($\Rightarrow$):* At $q = 0$, $0 \oplus \mathbb{H}\ell$ consists of zero divisors. For $q < 0$, $F_1 = |a|^2 + q|b|^2 = 0$ on the real cone $|a|^2 = |q||b|^2$ (nonzero $x$ exists). For $q \in (0, \frac12)$, $F_2 = |a|^2 + q(2q-1)|b|^2 = 0$ on $|a|^2 = q(1-2q)|b|^2$, with explicit zero-divisor pair $(1, ri) \star_q (qrk, j) = (0, 0)$ for $r = 1/\sqrt{q(1-2q)}$! At $q = \frac12$, $(i, rj)\star_{1/2}(-\frac{r}{2}i, j) = 0$. $\blacksquare$

**Remark 2.5 (Consistency with Hurwitz and Adams):** Theorem 2.4(3) does *not* contradict Hurwitz or Adams: the set of 8-dimensional real division algebras is an open cone in $\operatorname{Hom}(\mathbb{R}^8 \otimes \mathbb{R}^8, \mathbb{R}^8)$ around $\mathbb{O}$ (Adams permits non-alternative division algebras in dimension 8). What is remarkable is that the dual-quaternion-to-octonion pencil enters this open division-algebra cone at the **exact rational midpoint $q = \frac12$**, producing an explicit 1-parameter family of unital, non-alternative, non-power-associative 8D real division algebras for $q \in (\frac12, \infty)\setminus\{1\}$ passing through the unique Hurwitz/alternative/Jordan/Malcev rung $\mathbb{O}$ at $q = 1$.

---

### 2.5 Albuquerque–Majid $U(1)$ 3-Cocycle Rotation on $\mathbb{C}[\mathbb{Z}_2^3]$

We now turn to **Route C**, following Albuquerque & Majid (1999; `[CITED]`). Identify our Cayley–Dickson octonion basis with $G := \mathbb{Z}_2^3 = \{0, 1\}^3$ via
$$u = (u_1, u_2, u_3) \longmapsto e_u := e_{u_1 + 2u_2 + 4u_3} \in \{1, i, j, k, \ell, i\ell, j\ell, k\ell\},$$
with group law $u + v$ taken coordinatewise mod $2$, and quaternionic subgroup $H := \mathbb{Z}_2^2 = \{(u_1, u_2, 0)\} \subset G$. In $\mathbb{O}$, basis products satisfy $e_u \cdot e_v = F_1(u, v)\,e_{u+v}$ with $F_1(u, v) = (-1)^{\alpha(u, v)} \in \{\pm 1\}$ and $\alpha : G \times G \to \{0, 1\}$.

**Theorem 2.6 ($U(1)$ 3-cocycle rotation on $\mathbb{C}[\mathbb{Z}_2^3]$, discrete $H^2$ obstruction, and $t = \frac12$ midpoint; `[PROVED]`).**
1. *(Exact $\mathbb{F}_2$-polynomial for $\alpha$)* *The Cayley–Dickson octonion sign exponent $\alpha : \mathbb{Z}_2^3 \times \mathbb{Z}_2^3 \to \{0, 1\}$ is given identically by the $9$-term cubic polynomial over $\mathbb{F}_2$:*
   $$\alpha(u, v) \equiv \sum_{1 \le j \le i \le 3} u_i v_j \;+\; u_1 v_2 v_3 + u_2 v_1 v_3 + u_3 v_1 v_2 \pmod{2}, \tag{2.16}$$
   *with $\alpha(0, v) = \alpha(u, 0) = 0$ for all $u, v \in G$, $\alpha(u, u) = 1$ for all $7$ nonzero $u$, and $\alpha(u, v) - \alpha(v, u) \in \{\pm 1\}$ for all $42$ ordered pairs of distinct nonzero $u, v$.*
2. *(Continuous quasialgebra family in $\operatorname{Vec}_{\mathbb{Z}_2^3}^{\phi_t}$)* *For every $t \in \mathbb{R}$, define the $U(1)$-valued $2$-cochain $F_t(u, v) := e^{i\pi t\,\alpha(u, v)}$, the twisted product $e_u \star_t e_v := F_t(u, v)\,e_{u+v}$ on $\mathbb{C}[\mathbb{Z}_2^3]$, and its $3$-coboundary $\phi_t := dF_t : G^3 \to U(1)$:*
   $$\phi_t(u, v, w) := \frac{F_t(u, v)\,F_t(u + v, w)}{F_t(v, w)\,F_t(u, v + w)} = e^{i\pi t\,(d\alpha)(u, v, w)}, \tag{2.17}$$
   *where $(d\alpha)(u, v, w) := \alpha(u, v) + \alpha(u+v, w) - \alpha(v, w) - \alpha(u, v+w) \in \mathbb{Z}$. Then:*
   - *$e_0$ is a two-sided unit for every $t \in \mathbb{R}$;*
   - *$\phi_t$ satisfies the exact **pentagon / $3$-cocycle identity** $(d\phi_t)(u, v, w, z) \equiv 1$ for every $t \in \mathbb{R}$ and all $u, v, w, z \in G$;*
   - *$(e_u \star_t e_v) \star_t e_w = \phi_t(u, v, w)\,e_u \star_t (e_v \star_t e_w)$, making $\mathbb{C}_{F_t}[\mathbb{Z}_2^3]$ an **associative algebra object (coboundary quasialgebra)** in the monoidal category $\operatorname{Vec}_{\mathbb{Z}_2^3}^{\phi_t}$ for every $t \in \mathbb{R}$!*
   - *At $t = 0$: $\mathbb{C}_{F_0}[\mathbb{Z}_2^3] = \mathbb{C}[\mathbb{Z}_2^3] \cong \mathbb{C}^8$ (commutative & associative). At $t = 1$: $\phi_1(u, v, w) = (-1)^{\det_{\mathbb{F}_2}(u, v, w)}$, recovering $\mathbb{C}\otimes_{\mathbb{R}}\mathbb{H}$ on $\mathbb{Z}_2^2$ ($\det = 0$, associative) and $\mathbb{C}\otimes_{\mathbb{R}}\mathbb{O}$ on $\mathbb{Z}_2^3$ (non-associative on all $168 = |\mathrm{GL}_3(\mathbb{F}_2)|$ linearly independent triples).*
3. *(Cohomological status and discrete $H^2(\mathbb{Z}_2^2, U(1))$ obstruction)* *For every $t \in \mathbb{R}$, $[\phi_t] = [dF_t] = 0 \in H^3(G, U(1))$ (coboundary quasialgebra: twist-equivalent to $\mathbb{C}[G]$ via the monoidal equivalence $(\mathrm{Id}, F_t^{-1}) : \operatorname{Vec}_G^1 \xrightarrow{\sim} \operatorname{Vec}_G^{\phi_t}$). Moreover, because $H^2(\mathbb{Z}_2^2, U(1)) \cong \mathbb{Z}_2$ is **discrete**, **no continuous family of genuine $2$-cocycles** ($dF_t \equiv 1$) can connect the trivial cocycle $F_0 \equiv 1$ to the quaternion $2$-cocycle $F_1|_{\mathbb{Z}_2^2}$: every continuous path $F_t$ must leave $Z^2$ and acquire a nontrivial $3$-coboundary $\phi_t \neq 1$ in the interior $t \in (0, 1)$, even on $\mathbb{Z}_2^2$!*
   *Explicitly, the integer coboundary $d\alpha$ takes the exact distributions:*
   - *On $\mathbb{Z}_2^2$ ($64$ triples): $\{-2: 3,\; 0: 58,\; +2: 3\}$ (always **even**, so $\phi_t|_{\mathbb{Z}_2^2} \in \{1, e^{\pm 2\pi i t}\}$ returns to $+1$ at $t = 1$);*
   - *On $\mathbb{Z}_2^3$ ($512$ triples): $\{-2: 21,\; -1: 84,\; 0: 302,\; +1: 84,\; +2: 21\}$ (the $84 + 84 = 168$ odd triples are precisely the $\det_{\mathbb{F}_2}(u,v,w) = 1$ bases).*
4. *(Midpoint $t = \frac12$ and exact link to `RankMidpoint.lean` & `WeylPhase.lean`)* *For every $t \in \mathbb{R}$ and every pair of distinct nonzero $u, v \in \mathbb{Z}_2^3$,*
   $$e_u \star_t e_v = R_t(u, v)\,(e_v \star_t e_u), \qquad R_t(u, v) := \frac{F_t(u, v)}{F_t(v, u)} = e^{\pm i\pi t}, \qquad e_u \star_t e_u = e^{i\pi t}\,e_0. \tag{2.18}$$
   *At the midpoint $t = \frac12$:*
   - *$\phi_{1/2}(u, v, w) \in \{+1, -1, +i, -i\}$ with exact multiplicities $(302, 42, 84, 84)$;*
   - *$e_u \star_{1/2} e_u = i\,e_0$ and $e_u \star_{1/2} e_v = \pm i\,(e_v \star_{1/2} e_u)$ ($u \neq v \neq 0$);*
   - *Complex conjugation of the phase satisfies $\overline{F_{1/2}(u, v)} = F_1(u, v)\,F_{1/2}(u, v)$ and $\overline{R_{1/2}(u, v)} = R_{1/2}(v, u)$ (swapping multiplication order).*

*Proof.*
(1) Applying the $\mathbb{F}_2$-Möbius transform to the $8 \times 8$ octonion sign matrix $F_1(u, v)$ yields (2.16) (`scratch/verify_algebra_interpolation.py`, Check 4).
(2) Because $G$ is abelian, the cochain coboundary operator $d$ on $C^\bullet(G, U(1))$ satisfies $d^2 = 1$ identically: in the alternating sum $(d^2\alpha)(u,v,w,z) = d\alpha(v,w,z) - d\alpha(u+v,w,z) + d\alpha(u,v+w,z) - d\alpha(u,v,w+z) + d\alpha(u,v,w)$, every $\alpha$-term cancels pairwise in $\mathbb{Z}$ (independently verified on all $8^4 = 4096$ quadruples in Check 4). The identity $(e_u\star_t e_v)\star_t e_w = \phi_t(u,v,w)\,e_u\star_t(e_v\star_t e_w)$ is immediate from (2.17). At $t = 1$, $\phi_1(u,v,w) = (-1)^{d\alpha(u,v,w)}$ equals $(-1)^{\det_{\mathbb{F}_2}(u,v,w)}$ across all $512$ triples (Check 4; conceptually, by Artin's theorem any linearly dependent triple lies in a $\le 4$-dimensional associative subalgebra, whereas any basis of $\mathbb{F}_2^3$ anti-associates in $\mathbb{O}$).
(3) For any $2$-cocycle $F \in Z^2(\mathbb{Z}_2^2, U(1))$, its commutator pairing $R(u, v) = F(u, v)/F(v, u)$ is an alternating bicharacter $\mathbb{Z}_2^2 \times \mathbb{Z}_2^2 \to U(1)$. Since $2u = 0$, $R(u, v)^2 = R(2u, v) = 1$, so $R(u, v) \in \{\pm 1\}$ is locally constant in any continuous family of $2$-cocycles. Since $R_0 \equiv +1$ while $R_1(i, j) = -1$, no continuous path in $Z^2(\mathbb{Z}_2^2, U(1))$ connects $F_0$ to $F_1|_{\mathbb{Z}_2^2}$. The exact $d\alpha$ counts are verified exhaustively in Check 4.
(4) Follows directly from $\alpha(u, u) = 1$ ($u \neq 0$) and $\alpha(u, v) - \alpha(v, u) \in \{\pm 1\}$ ($u \neq v \neq 0$). $\blacksquare$

**Structural Comparison with `RankMidpoint.lean` and `WeylPhase.lean`:**
- In [`RankMidpoint.lean`](../lean/Hyperops/Groups/RankMidpoint.lean), no continuous real half-inverse of negation exists (`no_continuous_sqrt_neg`), so rotating $+1 \to -1$ requires moving into $U(1)$ via $z = e^{i\pi t}$, with the midpoint $t = \frac12$ ($z = i$) displaying conjugation/order-reversal self-duality (`half_twist_galois`). Equation (2.18) exhibits the **exact same $U(1)$ rotation** $R_t(u, v) = e^{\pm i\pi t}$ interpolating commutativity ($+1$) to anticommutativity ($-1$) with conjugation-order duality at $t = \frac12$!
- In [`WeylPhase.lean`](../lean/Hyperops/Groups/WeylPhase.lean), the Heisenberg group on $\mathbb{R}^2$ has a **continuous** 2-cocycle cohomology $H^2(\mathbb{R}^2, U(1))$, allowing the Weyl phase $e^{i\hbar\omega(v,w)/2}$ to deform continuously *inside* $Z^2$ (preserving associativity!). On the finite group $\mathbb{Z}_2^2 \subset \mathbb{Z}_2^3$, $H^2(\mathbb{Z}_2^2, U(1)) \cong \mathbb{Z}_2$ is discrete, so continuously rotating the discrete Weyl phase $e^{\pm i\pi t}$ forces the cochain **one cohomological degree higher**, from a 2-cocycle to the 3-coboundary $\phi_t = dF_t$!

---

## Part III — Complex, Quaternionic, and Octonionic Interpolation Parameters

### 3.1 Complex Parameters ($\gamma \in \mathbb{C}$ and $q \in \mathbb{C}$)

#### (A) Complex Cayley–Dickson $\gamma \in \mathbb{C}$: Bypassing the Singular Wall with $\mathbb{Z}_2$ Monodromy

Over $\mathbb{R}$, passing from $\mathbb{O}$ ($\gamma = -1$) to $\mathbb{O}'$ ($\gamma = +1$) along the real line $\gamma \in \mathbb{R}$ **must** collide with the singular wall $\gamma = 0$. Complexifying the carrier to the bioctonion space $\mathcal{O}_\gamma^{\mathbb{C}} := (\mathbb{H}_{\mathbb{C}} \oplus \mathbb{H}_{\mathbb{C}}\ell, \cdot_\gamma)$—where $\mathbb{H}_{\mathbb{C}} := \mathbb{C} \otimes_{\mathbb{R}} \mathbb{H} \cong M_2(\mathbb{C})$ with **$\mathbb{C}$-linear** quaternionic conjugation $\overline{\lambda \otimes a} := \lambda \otimes \bar{a}$ (fixing the complex scalar $I \in \mathbb{C}$ and negating $i, j, k \in \mathbb{H}$)—completely resolves the singularity:

**Theorem 3.1 (Wall-bypassing isomorphism and $\mathbb{Z}_2$ monodromy of $\mathcal{O}_\gamma^{\mathbb{C}}$; `[PROVED]`).**
1. *(Global isomorphism away from $\gamma = 0$)* *For every $\gamma \in \mathbb{C}^\times$ and either square root $s \in \mathbb{C}^\times$ with $s^2 = -\gamma$, the $\mathbb{C}$-linear bijection $\Psi_s : \mathcal{O}_\gamma^{\mathbb{C}} \to \mathcal{O}_{-1}^{\mathbb{C}} = \mathbb{C} \otimes_{\mathbb{R}} \mathbb{O}$ defined by*
   $$\Psi_s(a, b) := (a,\; s\,b) \tag{3.1}$$
   *is an isomorphism of complex alternative composition algebras. At $\gamma = 0$, $\mathcal{O}_0^{\mathbb{C}}$ is **not** isomorphic to $\mathbb{C}\otimes\mathbb{O}$ (it has the nonzero nilpotent ideal $0 \oplus \mathbb{H}_{\mathbb{C}}\ell$ and $\dim_{\mathbb{C}} \operatorname{Der}_{\mathbb{C}}(\mathcal{O}_0^{\mathbb{C}}) = 15 > 14$).*
2. *(Continuous bypass and $\mathbb{Z}_2$ monodromy)* *Along the unit circle $\gamma(\theta) = -e^{i\theta} \in S^1 \subset \mathbb{C}^\times$ ($\theta \in [0, 2\pi]$), the continuous family $\mathcal{O}_{\gamma(\theta)}^{\mathbb{C}}$ interpolates $\mathbb{C}\otimes\mathbb{O}$ ($\theta = 0$) to $\mathbb{C}\otimes\mathbb{O}'$ ($\theta = \pi$) through mutually isomorphic simple algebras without ever touching the $\gamma = 0$ wall. Transporting around the full loop $\theta \in [0, 2\pi]$ via the continuous trivialization $s(\theta) = e^{i\theta/2}$ produces the **non-trivial $\mathbb{Z}_2$ monodromy automorphism***
   $$M := \Psi_{s(2\pi)}^{-1} \circ \Psi_{s(0)} : (a, b) \longmapsto (a, -b), \tag{3.2}$$
   *which is the canonical Cayley–Dickson $\mathbb{Z}_2$-grading involution $\sigma \in \operatorname{Aut}(\mathbb{O}) = G_2$ (of order $2$, fixing $\mathbb{H}$ and negating $\mathbb{H}\ell$).*

*Proof.*
Since $s \in \mathbb{C}$ is central in $\mathbb{H}_{\mathbb{C}}$ and fixed by the $\mathbb{C}$-linear involution $\overline{\cdot}$ ($\overline{sd} = s\bar{d}$),
$$\Psi_s(a, b)\cdot_{-1}\Psi_s(c, d) = (a, sb)\cdot_{-1}(c, sd) = \bigl(ac - s^2\bar{d}b,\; s(da + b\bar{c})\bigr) = \Psi_s\bigl((a, b)\cdot_\gamma (c, d)\bigr)$$
whenever $-s^2 = \gamma$. As $\theta$ increases from $0$ to $2\pi$, $s(\theta) = e^{i\theta/2}$ satisfies $s(0) = +1$ and $s(2\pi) = -1$, so $\Psi_{-1}^{-1}\circ\Psi_{+1}(a, b) = (a, -b)$, which preserves $\cdot_{-1}$ because $(-1)^2 = +1$. *(Symbolically verified in Check 5.1.)* $\blacksquare$

#### (B) Complex Bilinear Pencil $\star_q$ ($q \in \mathbb{C}$)

Extending the dual-quaternion-to-octonion pencil $\star_q$ to $q \in \mathbb{C}$ on $\mathbb{C}\otimes_{\mathbb{R}}(\mathbb{H}\oplus\mathbb{H}\ell)$:
- **No hidden complex algebraic rungs (`[PROVED]`):** By Theorem 2.3(2), left-alternativity, right-alternativity, flexibility, third-power associativity, the Jordan identity (for $\circ_q$), and the Malcev identity (for $[\cdot,\cdot]_q$) ALL have defect polynomials with monic GCD $q(q - 1)$ over $\mathbb{C}$; thus **no** complex value $q \in \mathbb{C} \setminus \{0, 1\}$ restores any of these identities!
- **Complex determinant / zero-divisor locus (`[PROVED]`):** By Theorem 2.4(1), $\det L_x^{(q)} = F_1 F_2 F_3$ vanishes on complex hyperplanes/hypersurfaces for every $q \in \mathbb{C}$ (as already occurs in the bioctonions at $q = 1$, since $Q_{\mathbb{O}}$ is isotropic over $\mathbb{C}$). On real inputs $x \in \mathbb{R}^8$, however, complex zeros of $F_2 = |a|^2 + q(2q-1)|b|^2 = 0$ occur along the circle-like curve $\operatorname{Re}(q(2q-1)) < 0$, $\operatorname{Im}(q(2q-1)) = 0 \implies \operatorname{Re}(q) = \frac{1}{4}$ or $q \in (0, \frac12)$! Concretely, for $x = (1, i)$, $F_2 = 1 - q + 2q^2 = 0$ vanishes at $q = \frac{1 \pm i\sqrt{7}}{4}$, while $(1, i)\star_q(qi, 1) = (0,\; 1 - 2q + 2q^2)$ vanishes at $q = \frac{1 \pm i}{2}$ (a root of $F_3 = 0$!).

---

### 3.2 Quaternionic ($q \in \mathbb{H}$) and Octonionic ($q \in \mathbb{O}$) Interpolation Parameters

What happens when we replace a scalar parameter $q$ (or $\gamma$) by a **quaternionic** or **octonionic** parameter? There are two fundamentally distinct internal constructions—one rigid, one remarkably flexible—plus the external tensor construction (§3.3).

#### (A) Quaternionic Cayley–Dickson Parameter $\gamma \in \mathbb{H}$: Immediate Rigidity

Suppose we keep the carrier $\mathbb{H} \oplus \mathbb{H}\ell$ real and insert a non-real quaternion $\gamma \in \mathbb{H}$ directly into the Cayley–Dickson product: $(a, b)\cdot_\gamma (c, d) := (ac + \gamma\bar{d}b,\; da + b\bar{c})$.

**Proposition 3.2 (Rigidity of quaternionic Cayley–Dickson $\gamma \in \mathbb{H}$; `[PROVED]`).**
*For every $\gamma \in \mathbb{H}$, $(1, 0)$ remains a two-sided unit of $\cdot_\gamma$ and $\mathbb{H}\oplus 0$ remains an associative subalgebra. However, left-alternativity holds **if and only if $\gamma \in Z(\mathbb{H}) = \mathbb{R}$**:*
$$[(j, 1), (j, 1), (0, 1)]_\gamma = \bigl([\gamma, j],\; 2\operatorname{Im}\gamma\bigr). \tag{3.3}$$

*Proof.* Direct computation: $(j, 1)\cdot_\gamma (j, 1) = (-1 + \gamma, 0)$, so $((j, 1)\cdot_\gamma (j, 1))\cdot_\gamma (0, 1) = (0, -1 + \gamma)$. Meanwhile $(j, 1)\cdot_\gamma (0, 1) = (\gamma, j)$, so $(j, 1)\cdot_\gamma ((j, 1)\cdot_\gamma (0, 1)) = (j\gamma - \gamma j,\; -1 + \bar{\gamma})$. Subtracting gives $(-[j, \gamma],\; \gamma - \bar{\gamma}) = ([\gamma, j],\; 2\operatorname{Im}\gamma)$, which vanishes iff $\operatorname{Im}\gamma = 0$, i.e. $\gamma \in \mathbb{R}$. *(Symbolically verified in Check 5.2.)* $\blacksquare$

#### (B) Internal Left-Parameterized Pencils $\star_q^L$ on $\mathbb{O}$ (for $q \in \mathbb{H} \subset \mathbb{O}$ or $q \in \mathbb{O}$)

Let $\star_0, \star_1$ be any two unital bilinear products on the 8-dimensional real vector space $\mathbb{O}$ sharing the unit $1 = (1, 0)$, and denote the standard octonion product by $\cdot_{\mathbb{O}}$ and the velocity tensor by $\Delta(x, y) := x \star_1 y - x \star_0 y$. For any **octonionic parameter** $q \in \mathbb{O}$ (in particular $q \in \mathbb{H} \subset \mathbb{O}$), define the **left-** and **right-$q$-parameterized bilinear pencils**:
$$x \star_q^L y := (1 - q)\cdot_{\mathbb{O}}(x \star_0 y) + q\cdot_{\mathbb{O}}(x \star_1 y) = (x \star_0 y) + q\cdot_{\mathbb{O}}\Delta(x, y), \tag{3.4}$$
$$x \star_q^R y := (x \star_0 y)\cdot_{\mathbb{O}}(1 - q) + (x \star_1 y)\cdot_{\mathbb{O}} q = (x \star_0 y) + \Delta(x, y)\cdot_{\mathbb{O}} q. \tag{3.5}$$

**Theorem 3.3 (Universal structure of $\mathbb{O}$-parameterized pencils and parameter-injected non-associativity; `[PROVED]`, checked `[NUMERICAL]`).**
1. *(Unitality persistence for every $q \in \mathbb{O}$)* *For **every** $q \in \mathbb{O}$ and every $x \in \mathbb{O}$,*
   $$1 \star_q^L x = x \star_q^L 1 = x, \qquad 1 \star_q^R x = x \star_q^R 1 = x. \tag{3.6}$$
2. *(Exact $\mathcal{L}$-invariance for every $q \in \mathbb{O}$)* *For any distinct $q_1 \neq q_2$ in $\mathbb{O}$ and any $(x, y) \in \mathbb{O}^2$,*
   $$x \star_{q_1}^L y = x \star_{q_2}^L y \;\Longleftrightarrow\; (x, y) \in \mathcal{L}(\star_0, \star_1), \tag{3.7}$$
   *and identically for $\star_q^R$. In particular, $x \star_q^L y = x \star_0 y$ is completely $q$-invariant on $\mathcal{L}(\star_0, \star_1)$ across all $q \in \mathbb{O}$.*
3. *(Left–right chirality)* *For all $q, x, y \in \mathbb{O}$,*
   $$x \star_q^L y - x \star_q^R y = [q,\; \Delta(x, y)]_{\mathbb{O}}. \tag{3.8}$$
4. *(Exact associator expansion)* *Writing $L_q(w) := q \cdot_{\mathbb{O}} w$,*
   $$\begin{aligned}
   [x, y, z]_q^L &= [x, y, z]_0 + \Bigl(L_q(\Delta(x, y))\star_0 z - x\star_0 L_q(\Delta(y, z)) + L_q(\Delta(x\star_0 y, z) - \Delta(x, y\star_0 z))\Bigr) \\
   &\quad + \Bigl(L_q\bigl(\Delta(L_q(\Delta(x, y)), z) - \Delta(x, L_q(\Delta(y, z)))\bigr)\Bigr).
   \end{aligned} \tag{3.9}$$
5. *(Parameter-injected non-associativity on compatible associative & commutative-associative pairs)* *Even when $\star_0$ and $\star_1$ are **compatible associative** (or even **compatible commutative associative**) algebras—so that the scalar pencil $\star_q$ is globally associative for **every** $q \in \mathbb{C}$—evaluating $\star_q^L$ at a quaternionic ($q \in \mathbb{H}\setminus\mathbb{R}$) or octonionic ($q \in \mathbb{O}\setminus\mathbb{H}$) parameter **injects genuine non-associativity** (and can even destroy left-alternativity!):*
   - *Compatible associative pair $\star_0 = \mathbb{D}\otimes\mathbb{H}$ ($(ac, ad+bc)$) vs. $\star_1 = \mathbb{C}\otimes\mathbb{H}$ ($(ac-bd, ad+bc)$):* $[x, y, z]_q \equiv 0$ for all $q \in \mathbb{C}$, yet
     $$[(j, 0), (0, 1), (0, 1)]_{q=i}^L = (-2k, 0) \neq 0, \qquad [(0, i), (0, j), (k, 0)]_{q=\ell}^L = (0, -2) \neq 0. \tag{3.10}$$
   - *Compatible **commutative associative** pair $\star_0 = \mathbb{A}_4[\varepsilon]/(\varepsilon^2)$ vs. $\star_1 = \mathbb{A}_4[\varepsilon]/(\varepsilon^2 + 1)$ (where $\mathbb{A}_4 := \mathbb{R}[u, v]/(u^2, v^2)$ identified with $\mathbb{H}$ via $(1, u, v, uv) \leftrightarrow (1, i, j, k)$):* $\star_q$ is globally commutative and associative for all $q \in \mathbb{C}$, yet
     $$[(0, i), (0, 1), (0, j)]_{q=i}^L = (0, j) \neq 0, \qquad [(0, 1), (0, 1), (0, i)]_{q=\ell}^L = (0, -2i) \neq 0, \tag{3.11}$$
     *where the $q = \ell \in \mathbb{O}$ witness simultaneously **breaks left-alternativity** ($x = y = (0, 1)$)!*

*Proof.*
(1) Uses **only** right distributivity (resp. left distributivity) of $\cdot_{\mathbb{O}}$ over $+$:
$$1 \star_q^L x = (1 - q)\cdot_{\mathbb{O}} x + q\cdot_{\mathbb{O}} x = ((1 - q) + q)\cdot_{\mathbb{O}} x = 1 \cdot_{\mathbb{O}} x = x,$$
requiring neither commutativity nor associativity of $\cdot_{\mathbb{O}}$.
(2) $x\star_{q_1}^L y - x\star_{q_2}^L y = (q_1 - q_2)\cdot_{\mathbb{O}}\Delta(x, y) = 0 \iff \Delta(x, y) = 0$ because $\mathbb{O}$ is a division algebra (no zero divisors).
(3) Immediate from subtracting (3.5) from (3.4).
(4) Direct expansion of $(x\star_0 y + L_q\Delta(x, y))\star_0 z + L_q\Delta(\cdots)$ minus the right-parenthesized expression.
(5) For $\star_0 = \mathbb{D}\otimes\mathbb{H}$ and $\star_1 = \mathbb{C}\otimes\mathbb{H}$, $\Delta((a,b),(c,d)) = (-bd, 0)$ and $\star_q$ is the associative algebra $\mathbb{H}[t]/(t^2 + q)$ for every scalar $q \in \mathbb{C}$ (verified symbolically in Check 5.3). At $q = i = (i, 0)$, $((j,0)\star_i^L(0,1))\star_i^L(0,1) = (0, j)\star_i^L(0, 1) = (i,0)\cdot_{\mathbb{O}}(-j, 0) = (-k, 0)$, whereas $(j,0)\star_i^L((0,1)\star_i^L(0,1)) = (j,0)\star_i^L(-i, 0) = (-ji, 0) = (+k, 0)$, difference $(-2k, 0)$. At $q = \ell = (0, 1)$, $\ell \cdot_{\mathbb{O}} (w, 0) = (0, \bar{w})$, so $((0,i)\star_\ell^L(0,j))\star_\ell^L(k,0) = (0, \overline{-k})\star_0(k,0) = (0, k^2) = (0, -1)$, whereas $(0,i)\star_\ell^L((0,j)\star_\ell^L(k,0)) = (0,i)\star_\ell^L(0,i) = (0, \overline{+1}) = (0, +1)$, difference $(0, -2)$.
For the commutative-associative pair on $\mathbb{A}_4[\varepsilon]$, $\star_q$ is $\mathbb{A}_4[\varepsilon]/(\varepsilon^2 + q)$ for scalar $q$ (verified commutative and associative symbolically in Check 5.3). At $q = \ell$, $(0,1)\star_\ell^L(0,1) = (0, -1)$, so $((0,1)\star_\ell^L(0,1))\star_\ell^L(0,i) = (0, \bar{i}) = (0, -i)$, while $(0,1)\star_\ell^L((0,1)\star_\ell^L(0,i)) = (0,1)\star_\ell^L(0, \overline{-i}) = (0,1)\star_\ell^L(0,i) = (0, +i)$, difference $(0, -2i)$. *(All witnesses and random-$q$ identities verified in Check 5.3.)* $\blacksquare$

---

### 3.3 External Tensor-Parameterized Interpolation ($B \otimes_{\mathbb{R}} A$) & the Freudenthal–Tits Magic Square

Instead of placing $q$ inside the carrier $A$, one may try to take an external parameter $q \in B$ ($B = \mathbb{H}$ or $\mathbb{O}$) inside the tensor product $B \otimes_{\mathbb{R}} A$. Here we must separate trivial collapse from genuine higher structure with complete honesty:

1. **Single-Parameter Collapse (`[NULL]` / `[PROVED]`):** Fix a single element $q \in B$ ($B \in \{\mathbb{H}, \mathbb{O}\}$) and define $(1 \otimes x) \star_q (1 \otimes y) := (1 - q)\otimes (x \star_0 y) + q \otimes (x \star_1 y)$ on $1 \otimes A \subset B \otimes_{\mathbb{R}} A$. Because any single element $q \in B$ generates an associative, commutative subalgebra $\mathbb{R}[q] \subseteq B$ isomorphic to $\mathbb{R}$ (if $q \in \mathbb{R}$) or $\mathbb{C}$ (if $q \notin \mathbb{R}$), the entire subalgebra generated by $1 \otimes A$ and $q \otimes 1$ lives inside $\mathbb{R}[q] \otimes_{\mathbb{R}} A \cong \mathbb{C} \otimes_{\mathbb{R}} A$! Thus single-parameter external tensor evaluation in $\mathbb{H}$ or $\mathbb{O}$ adds **nothing** beyond complexification ($q \in \mathbb{C}$); it is an $\mathrm{SO}(3)$- or $G_2$-equivariant relabelling of the complex pencil (`[NULL]`).
2. **Failure of Alternativity in Full Tensor Products $\mathbb{H} \otimes_{\mathbb{R}} \mathbb{O}$ (`[PROVED]`):** Unlike $\mathbb{C} \otimes_{\mathbb{R}} \mathbb{O}$ (which remains alternative because $\mathbb{C}$ is commutative and associative), the full tensor product $\mathbb{H} \otimes_{\mathbb{R}} \mathbb{O}$ is **not even alternative**. Explicitly, with $X := i \otimes e_1 + j \otimes e_2$ and $Y := 1 \otimes \ell$ in $\mathbb{H} \otimes_{\mathbb{R}} \mathbb{O}$ (`scratch/verify_algebra_interpolation.py`, Check 5.4),
   $$[X, X, Y]_{\mathbb{H}\otimes\mathbb{O}} = 4\,(k \otimes k\ell) \neq 0. \tag{3.12}$$
   *(Proof:* $X^2 = (i^2\otimes e_1^2 + j^2\otimes e_2^2) + (ij\otimes e_1e_2 + ji\otimes e_2e_1) = 2(1\otimes 1) + 2(k \otimes e_3)$, so $X^2 Y = 2(1\otimes\ell) + 2(k\otimes e_3\ell)$. Meanwhile $XY = i\otimes e_1\ell + j\otimes e_2\ell$, and $X(XY) = 2(1\otimes\ell) + k\otimes(e_1(e_2\ell) - e_2(e_1\ell)) = 2(1\otimes\ell) - 2(k\otimes e_3\ell)$, giving $X^2 Y - X(XY) = 4(k\otimes k\ell)$.*)*
3. **Genuine Structural Enrichment — The $\gamma$-Deformed Freudenthal–Tits Magic Square (`[CITED]` + `[PROVED]` at $\operatorname{Der}$ level):**
   In the Vinberg (1966) / Tits (1966) / Barton–Sudbery (2003) construction (`[CITED]`), the symmetric tensor-product pairs $\mathbb{A}_1 \otimes_{\mathbb{R}} \mathbb{A}_2$ ($\mathbb{A}_1, \mathbb{A}_2 \in \{\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}\}$) assemble via triality into the $4 \times 4$ **Freudenthal–Tits Magic Square** of Lie algebras
   $$\mathcal{M}(\mathbb{A}_1, \mathbb{A}_2) := \operatorname{tri}(\mathbb{A}_1) \oplus \operatorname{tri}(\mathbb{A}_2) \oplus 3(\mathbb{A}_1 \otimes_{\mathbb{R}} \mathbb{A}_2), \tag{3.13}$$
   yielding $\mathfrak{f}_4, \mathfrak{e}_6, \mathfrak{e}_7, \mathfrak{e}_8$ ($\dim = 52, 78, 133, 248$) along the octonionic row $\mathbb{A}_2 = \mathbb{O}$ (in particular $\mathbb{H}\otimes\mathbb{O} \leadsto \mathfrak{e}_7$ and $\mathbb{O}\otimes\mathbb{O} \leadsto \mathfrak{e}_8$). Replacing $\mathbb{O}$ by the Cayley–Dickson $\gamma$-family $\mathcal{O}_\gamma$ lifts the $\mathbb{H} \leadsto \mathbb{O}$ interpolation (and Theorem 2.2's $\operatorname{Der}(\mathcal{O}_\gamma)$ contraction from $\mathfrak{g}_2$ through $\gamma = 0$ to $\mathfrak{g}_{2(2)}$) directly to a continuous $\gamma$-family $\mathcal{M}(\mathbb{A}_1, \mathcal{O}_\gamma)$ interpolating compact exceptional Lie algebras ($\gamma < 0$) through an Inönü–Wigner contraction wall ($\gamma = 0$) to non-compact/split real forms ($\gamma > 0$), with complexification $\gamma \in \mathbb{C}^\times$ bypassing the singular wall with $\mathbb{Z}_2$ monodromy induced by Theorem 3.1!

---

## Part IV — Synthesis: Structural Dictionary with Construction A & Open Problems

### 4.1 The Hyperoperation–Algebra Interpolation Dictionary

Comparing hyperoperation rank interpolation (`theorems/no_go.md`, `theorems/pencil.md`, `theorems/complex_rank.md`, `theorems/hypercomplex_rank.md`, `RankMidpoint.lean`, `WeylPhase.lean`) with algebraic system interpolation (Parts I–III above) reveals an extraordinarily tight structural correspondence:

| Structural Phenomenon | Hyperoperation Rank Interpolation ($+ \leadsto \times \leadsto \wedge$, Construction A) | Algebraic System Interpolation ($\mathbb{R} \leadsto \mathbb{C} \leadsto \mathbb{H} \leadsto \mathbb{O}$) |
|---|---|---|
| **Discrete classical rungs** | Integer ranks $r = 1, 2, 3, \dots$ ($+, \times, \wedge$); no-go wall (`no_go.md`) forbids continuous interpolation preserving distributivity | Hurwitz/Adams dimensions $n \in \{1, 2, 4, 8\}$ ($\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}$); cohomological rigidity $H^2_{\mathrm{Hoch}}(\mathbb{H}) = 0$, $H^2_{\mathrm{Alt}}(\mathbb{O}) = 0$ (Thm. 1.1) |
| **Pencil base locus / degeneracy locus $\mathcal{L}$** | $\mathcal{L}_1 = \{a+b=ab\}$, $\mathcal{L}_2 = \{a^b = ab\}$ (contains $(2,2)$): exact $q$-invariant stationary set of the generator pencil $\Phi_q = (1-q)\Phi_0 + q\Phi_1$ (`pencil.md`) | $\mathcal{L}(\star_0, \star_1) = \ker(\star_1 - \star_0)$: exact $q$-invariant stationary set of the bilinear pencil $\star_q = (1-q)\star_0 + q\star_1$ (Thm. 1.2); explicitly $\mathcal{L}_I \cup \mathcal{L}_{II}$ for $\mathbb{D}\otimes\mathbb{H} \leadsto \mathbb{O}$ (Thm. 2.3) |
| **Interior law-breaking $q(1-q)$** | Distributivity/Lax curvature defect scales as $\frac{1}{2}q(1-q)(\ln x)^2$ (`hypercomplex_rank.md` §1.3), vanishing exclusively at $q \in \{0, 1\}$ | Left/right alternativity, flexibility, and 3rd-power-associativity defects equal $q(1-q)\mathcal{M}(\cdots)$, vanishing exclusively at $q \in \{0, 1\}$ (Thms. 1.2, 2.3) |
| **Singular wall & complex bypass monodromy** | Real boundary wall $q = 0$ ($e_q \to 0$); complex $q \in \mathbb{C}$ loops around $q = 0$ with Lambert-$W$ / logarithmic monodromy (`complex_rank.md`) | Real singular wall $\gamma = 0$ in Cayley–Dickson $\mathcal{O}_\gamma$ ($\dim\operatorname{Der}$ jumps $14 \to 15$, Thm. 2.2); complex $\gamma \in \mathbb{C}^\times$ bypasses $\gamma = 0$ with $\mathbb{Z}_2$ monodromy $(a,b) \mapsto (a,-b) \in G_2$ (Thm. 3.1) |
| **$U(1)$ rotational midpoint ($t = \frac12$)** | Half-inverse $\zeta = e^{i\pi/2} = i$ (`RankMidpoint.lean`); continuous Heisenberg 2-cocycle $e^{i\hbar\omega/2}$ (`WeylPhase.lean`) | Albuquerque–Majid 2-cochain $F_t = e^{i\pi t\alpha}$ with commutator phase $R_{1/2} = \pm i$ and 3-coboundary $\phi_{1/2} \in \{\pm 1, \pm i\}$ forced by discreteness of $H^2(\mathbb{Z}_2^2, U(1)) \cong \mathbb{Z}_2$ (Thm. 2.6) |
| **Non-commutative / non-associative parameters ($q \in \mathbb{H}, \mathbb{O}$)** | Left vs. right rank $A_q^L \neq A_q^R$ preserves $2[q]_L 2 = 4$ universally for $q \in \mathbb{O}\setminus\{4/3\}$; octonionic rank activates $[a,b,c] \neq 0$ (`hypercomplex_rank.md` §§2.3, 3.2–3.3) | Left vs. right pencil $\star_q^L \neq \star_q^R$ preserves $1$ and $\mathcal{L}(\star_0, \star_1)$ for **all** $q \in \mathbb{O}$; $q \in \mathbb{H}, \mathbb{O}$ injects non-associativity even into compatible commutative-associative pencils (Thm. 3.3) |
| **Honest `[NULL]` boundary** | $\mathrm{SO}(3)$-revolution of 2D elliptic $\zeta$ is trivial (`hypercomplex_rank.md` §4) | Single external parameter $q \in \mathbb{H}, \mathbb{O}$ on $1\otimes A \subset B\otimes A$ collapses to $\mathbb{C}\otimes A$ (§3.3) |

---

### 4.2 Open Questions (`[OPEN]`)

1. **Characterization / Uniqueness of Canonical Interpolation Paths (`[OPEN]`):** In hyperoperation theory, Construction A is characterized by linearity of the generator pencil (equivalently, exact invariance of the degeneracy locus $\mathcal{L}_1$ / Bohr–Mollerup convexity). Is there an algebraic analogue—e.g. among all smooth 1-parameter families of unital bilinear products on $\mathbb{H}\oplus\mathbb{H}\ell$ connecting $\mathbb{D}\otimes\mathbb{H}$ (or $\mathcal{O}_0$) to $\mathbb{O}$—that uniquely selects either the Cayley–Dickson family $\mathcal{O}_\gamma$ (via alternativity + quadratic composition) or the bilinear pencil $\star_q$ (via constancy of $\mathcal{L}(\star_0, \star_1)$) or the Albuquerque–Majid rotation $F_t$ (via $\mathbb{Z}_2^3$-grading + pentagon coherence)?
2. **Exact Classification of the Non-Alternative Division Algebras $(\mathbb{R}^8, \star_q)$ for $q \in (\frac12, \infty)\setminus\{1\}$ (`[OPEN]`):** Theorem 2.4 proves that $(\mathbb{R}^8, \star_q)$ is a genuine 8D real division algebra for every $q > \frac12$. Are the algebras $(\mathbb{R}^8, \star_q)$ pairwise **non-isomorphic** for distinct $q \in (\frac12, \infty)$, and what is their full automorphism group $\operatorname{Aut}(\star_q)$ for $q \neq 1$? (Clearly $\mathrm{SO}(3) = \operatorname{Aut}(\mathbb{H}) \subseteq \operatorname{Aut}(\star_q)$; is $\operatorname{Aut}(\star_q)$ strictly larger than $\mathrm{SO}(3)$, or does it collapse from 14D $G_2$ at $q = 1$ directly down to 3D $\mathrm{SO}(3)$ for all $q \neq 1$?)
3. **Sedenions $\mathbb{O} \leadsto \mathbb{S}$ ($\dim 16$) via $\gamma$-Deformation and Bilinear Pencils (`[OPEN]`):** At the next Cayley–Dickson rung $\mathbb{O} \oplus \mathbb{O}\ell_2$ ($\gamma = -1$ gives the 16D sedenions $\mathbb{S}$, which already lose alternativity and acquire zero divisors), how does $\operatorname{Der}(\mathcal{S}_\gamma)$ behave at $\gamma = 0$ vs. $\gamma \neq 0$ (where $\operatorname{Der}(\mathbb{S}) \cong \mathfrak{g}_2 \oplus \mathfrak{so}(3)$ or $\mathfrak{g}_2$?), and does the bilinear pencil $(\mathbb{D}\otimes\mathbb{O}) \leadsto \mathbb{S}$ exhibit any intermediate division-free or flexibility window?
4. **Explicit Contraction Structure of the $\gamma$-Deformed Magic Square $\mathcal{M}(\mathbb{A}_1, \mathcal{O}_\gamma)$ (`[OPEN]`):** Determine the exact dimension jump (analogous to $14 \to 15$ in Theorem 2.2) and Levi/radical decomposition of $\mathcal{M}(\mathbb{A}_1, \mathcal{O}_0)$ for $\mathbb{A}_1 \in \{\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}\}$ at $\gamma = 0$, and verify whether $\mathcal{M}(\mathbb{H}, \mathcal{O}_\gamma)$ and $\mathcal{M}(\mathbb{O}, \mathcal{O}_\gamma)$ form flat families of Lie algebras over $\mathbb{C}$ away from $\gamma = 0$.
5. **Continuous $U(1)$ 3-Cocycle Quantization on $\mathbb{C}[\mathbb{Z}_2^3]$ and Representation Theory at $t = \frac12$ (`[OPEN]`):** At the midpoint $t = \frac12$ of the Albuquerque–Majid rotation (§2.5), $\phi_{1/2}$ takes values in the fourth roots of unity $\{\pm 1, \pm i\}$ and $e_u \star_{1/2} e_v = \pm i(e_v \star_{1/2} e_u)$. What is the quasi-Hopf representation theory (module category) of $\mathbb{C}_{F_{1/2}}[\mathbb{Z}_2^3]$, and does it admit an explicit geometric realization via $U(1)$ Berry holonomy analogous to the $\mathrm{SU}(2)$ spherical-triangle holonomy of `theorems/hypercomplex_rank.md` §2.1?
