# Lie-Algebraic Structure of Construction A, the $(s,q)$ Surface, the Elliptic Pencil, and the Hyperoperation Ladder

> *Definitions and notation:* [`theorems/DEFINITIONS.md`](DEFINITIONS.md) — this file uses $\mathcal{L}_2 = \mathcal{L}_2^{\mathrm{full}} = \{(a,b) \in X^2 : a^b = ab\}$.

**Date:** 2026-12-12
**Status:** Self-contained mathematical deep-dive and audit of the Lie-algebraic architecture across Construction A, the $(s,q)$ generator surface, the elliptic pencil, the rank-$2$ no-go kink, the Strip $3 \to 4$ Julia vector field, and the ambient/Heisenberg/Minkowski/Cayley–Klein structures.
**Provenance legend** (matching `theorems/DEFINITIONS.md` §1, plus `[NULL]` from `ROUND5_FINDINGS.md`):
- **`[PROVED]`** — proved in full in this file (or certified in a named Lean 4 file in `lean/Hyperops/Groups/`).
- **`[PROVED (computer-assisted)]`** — proof reduces to an exact symbolic computation (here, an exact polynomial determinant over $\mathbb{Q}(r)$ via SymPy `DomainMatrix`).
- **`[CITED]`** — reduced to a verified standard theorem or verified repository result.
- **`[CITED-unverified]`** — bibliographic attribution to an external source whose full text was not opened here (never load-bearing for any proof below).
- **`[OPEN]`** — not settled here.
- **`[NULL]`** — algebraically true, but a coordinate relabelling, 2-jet tautology, or restatement of known classical material rather than a new structural obstruction.

**Sources & Lean cross-references:**
- `ROUND5_FINDINGS.md` (§§3, 12, 13, 15, 17, 19, Referee pass, Round 6 *Larger structure*)
- `GROUPS_ELLIPTIC_FINDINGS.md` (§§1–3)
- `paper4/sections/surface.tex`, `paper4/sections/elliptic.tex`
- `theorems/no_go.md` (§§1–3), `theorems/rank_velocity.md` (§0), `theorems/third_strip.md` (§§0–2)
- Lean 4 (`lean/Hyperops/Groups/`): `RankProjective.lean`, `GeneratorSurface.lean`, `WeylPhase.lean`, `WeylOrdering.lean`, `Minkowski.lean`, `AmbientFamily.lean`, `RankAlgebra.lean`, `RankAbel.lean`, `Rank5Surface.lean`, `LadderTower.lean`.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §1 | Lie's 1D classification ($\dim \mathfrak{g} \le 3$), uniqueness of $\mathfrak{sl}_2(\mathbb{R})$ containing $\mathfrak{aff}(1)$, three real forms, zero-tetration Cayley transform, rank-2 ceiling | `[PROVED]` (core in `RankProjective.lean`) | Self-contained 15-line proof of Lie (1880); $\mathrm{PGL}_2(\mathbb{R})$ cannot reach squaring $x \mapsto x^2$. |
| §1.3 | Exact Schwarzian & ODE criterion for $\dim \operatorname{Lie}(V_\Phi, V_\Psi) \in \{1, 2, 3, \infty\}$ | `[PROVED]` | $\dim < \infty \iff S(k) = \mathcal{A}(k')^2 + \mathcal{B} \iff f''' + 2\mathcal{B}f' = 0$ ($k = \Psi\circ\Phi^{-1}$, $f = 1/k'$). |
| §2 | Sharp audit of the Projective No-Go vs. the $s = -1$ `affPath` line | `[PROVED]` (core in `RankProjective.lean`) | $\mathcal{M}_{\mathfrak{sl}_2}(\mathbb{R}_{>0}) = \mathcal{E}_+ \sqcup \mathcal{E}_0 \sqcup \mathcal{E}_-$ has three clopen components; `affPath` escapes via carrier enlargement $(-\frac{1-t}{t}, \infty) \supsetneq \mathbb{R}_{>0}$. |
| §3 | Pairwise Lie algebra $\mathfrak{g}(q,q') = \operatorname{Lie}(V_q, V_{q'})$ for Construction A | `[PROVED]` + `[PROVED (computer-assisted)]` | $\dim < \infty \iff \{q,q'\} = \{0,1\}$ ($\mathfrak{aff}(1)$). Exact structure in all 3 infinite cases: $\mathfrak{g}(0,q') \cong \mathfrak{W}_{\ge 1}$; $\mathfrak{g}(q,1) = s(1-s)\mathbb{R}[s]\partial_s \not\cong \mathfrak{W}_{\ge 1}$; $\mathfrak{g}(q,q') = \mathbb{R}V_q \oplus \mathbb{R}V_{q'} \oplus \mathcal{I}_{c_q,c_{q'}}$ (exact codim-1 two-pole rational algebra). All 3 are $C^k$-dense on compact $K \subset \mathbb{R}_{>0}$. |
| §4 | Complete global pairwise Lie classification on the $(s,q)$ surface (within-slice and cross-slice) | `[PROVED]` | On $\mathbb{R}\times[0,1]$, $\dim \operatorname{Lie}(V_{s,q}, V_{s',q'}) < \infty$ iff $\{V_0,V_1\}$, or $s=s'=-1$, or $s=0$ paired with $q'=1$ (plus $q+q'=2$ for $q,q'\in\mathbb{R}$ on $s=0$). Pure real-asymptotic proof; plus exact Witt identification $\operatorname{Lie}(V_{1,q}, V_{-1,1-q}) \cong \mathfrak{W}_{\ge 0}$ at the Kubo–Ando dual pair. |
| §5 | Fixed-rank $\mathfrak{aff}(1)_q \subset \mathfrak{sl}_2(\mathbb{R})_q$, cross-rank rigidity, and Lax deformation $\dot V_q = [Z_q, V_q]$ | `[PROVED]` | $\dim \operatorname{Lie}(\mathfrak{aff}(1)_\Phi, \mathfrak{aff}(1)_\Psi) < \infty \iff \Psi$ is Möbius in $\Phi$ (affine for global bijections $\mathbb{R}_{>0}\to\mathbb{R}$). Infinitesimal deformation satisfies $\partial_q V_q = [Z_q, V_q]$ with $Z_q = (\partial_q\Phi_q/\Phi_q')\partial_x$, and $\dim \operatorname{Lie}(V_q, \dot V_q) = \infty$ for $q \in [0, 1)$, $= 2$ at $q = 1$. |
| §6 | Cohomological reading of Paper 2's No-Go Theorem and the $r = 2$ kink | `[PROVED]` | $L_u = ab\, d_{\mathrm{grp}} u \in \mathcal{T}_{\mathrm{grp}}$ (symmetric group 2-coboundary) and $R_v = (d_{\mathrm{act}} v)(b)(ab) \in \mathcal{T}_{\mathrm{act}}$ (scaling-action 1-coboundary) are transverse: $\mathcal{T}_{\mathrm{grp}} \cap \mathcal{T}_{\mathrm{act}} = \{0\}$. Explains why $r = 2$ has a kink while $r = 1$ does not. |
| §7 | Strip $3 \to 4$ Julia vector field $V_{q,a} = (\ln\lambda)(\psi/\psi')\partial_y$ and the slot switch | `[PROVED]` | For every $q \in (0,1]$ and Regime-A base $a$, both $\dim \operatorname{Lie}(V_q, V_{q,a}) = \infty$ and $\dim \operatorname{Lie}(S_q, V_{q,a}) = \infty$. Moving $y$ from inside $\Phi_q$ (Strip 2) to outside $\Phi_q$ (Strip 3) makes $\widetilde f_{q,a}(u) = c\,\Phi_q^{-1}(u)$ transcendental and breaks out of $\mathfrak{sl}_2(\mathbb{R})_q$. |
| §8 | Elliptic pencil pairwise Lie algebra vs. Construction A | `[PROVED]` | $\dim \operatorname{Lie}(V_s^{\mathrm{ell}}, V_{s'}^{\mathrm{ell}}) = \infty$ for *every* distinct bijective pair $s \neq s'$ (zero finite-dimensional pairs, reflecting non-splitting of $E^\natural$ vs. splitting of $\mathbb{G}_a \times \mathbb{G}_m$). |
| §9 | Ambient abelian Lie algebras vs. non-abelian carrier algebras; Heisenberg/Weyl & Minkowski/Cayley–Klein audit | `[PROVED]` / `[NULL]` | Separates genuine structure (form/field duality, Cayley–Klein triad, Heisenberg 2-cocycle class, $H^2(\mathfrak{su}(2)) = 0$) from 2-jet tautologies ($\tau = q/2$, $q \leftrightarrow 2-q$) and $\mathbb{P}^1$ relabellings (Minkowski light cone). |

---

## 0. Notation and Standing Conventions

Throughout, $X := \mathbb{R}_{>0} = (0, \infty)$ is the carrier manifold. For any $C^1$ strictly monotone generator $\Phi : X \to I \subseteq \mathbb{R}$ ($\Phi' > 0$ on $X$):

- **Transported operations:** $A_\Phi(a, b) := \Phi^{-1}(\Phi(a) + \Phi(b))$ (where $\Phi(a)+\Phi(b) \in I$) and $M_\Phi(a, b) := \Phi^{-1}(b\,\Phi(a))$ (where $b\,\Phi(a) \in I$).
- **Invariant $1$-form and translation vector field:**
  $$\omega_\Phi := d\Phi = \Phi'(x)\,dx, \qquad V_\Phi := \frac{1}{\Phi'(x)}\,\partial_x,$$
  so $\omega_\Phi(V_\Phi) = 1$, and the local flow $\varphi_t^{V_\Phi}(x) = \Phi^{-1}(\Phi(x) + t)$ is the $A_\Phi$-translation semigroup.
- **Lie bracket on $\operatorname{Vect}(I)$:** For $X = f(x)\partial_x$ and $Y = g(x)\partial_x$,
  $$[X, Y] = \bigl(f(x)g'(x) - f'(x)g(x)\bigr)\partial_x.$$
  Under a diffeomorphism $u = \theta(x)$, $\theta_*(f(x)\partial_x) = (f \cdot \theta')(\theta^{-1}(u))\,\partial_u$, and $\theta_*$ is a Lie algebra isomorphism. In the rectified chart $u = \Phi(x)$, $V_\Phi = \partial_u$.
- **Construction A ($s = 1$):** $\Phi_q(x) = (1-q)x + q\ln x$ ($q \in [0, 1]$), $\Phi_q'(x) = (1-q) + q/x$, with moving identity $e_q = W(\alpha)/\alpha = e^{-W(\alpha)}$ ($\alpha = (1-q)/q$, $c_q := q/(1-q) = 1/\alpha$ for $q \in (0, 1)$), off-carrier $\omega_q$-zero $p_q := -c_q = -q/(1-q)$, and translation field
  $$V_q = \frac{x}{(1-q)x + q}\,\partial_x \qquad (V_0 = \partial_x,\quad V_1 = x\partial_x).$$
- **The $(s,q)$ generator surface:** For $s \in \mathbb{R}$ and $q \in [0, 1]$,
  $$\Phi'_{s,q}(x) := \begin{cases} \bigl[(1-q) + q x^{-s}\bigr]^{1/s}, & s \neq 0, \\ x^{-q}, & s = 0, \end{cases} \qquad V_{s,q} := \frac{1}{\Phi'_{s,q}(x)}\,\partial_x = \begin{cases} \bigl[(1-q) + q x^{-s}\bigr]^{-1/s}\partial_x, & s \neq 0, \\ x^q\partial_x, & s = 0. \end{cases}$$

---

## 1. Lie's 1D Classification, the Schwarzian Criterion, and the Rank-2 Ceiling

### 1.1 Self-Contained Proof of Lie's 1880 Theorem in Dimension 1

**Theorem 1.1 (Lie's 1D classification, 1880; `[PROVED]`, classical `[CITED]` Lie 1880).**
*Let $I \subseteq \mathbb{R}$ be an open interval and let $\mathfrak{g} \subset \operatorname{Vect}^\omega(I)$ be a finite-dimensional real Lie algebra of real-analytic vector fields on $I$. Assume $\mathfrak{g} \neq \{0\}$ and let $x_0 \in I$ be any point where $\mathfrak{g}$ does not vanish identically (such $x_0$ exists by analyticity). Then:*
1. *$\dim_{\mathbb{R}} \mathfrak{g} \le 3$.*
2. *There is a real-analytic local coordinate $v$ on a neighborhood $U \subseteq I$ of $x_0$ in which $\mathfrak{g}|_U$ is a subalgebra of*
   $$\mathfrak{sl}_2(\mathbb{R})_v := \operatorname{span}_{\mathbb{R}}\{\partial_v,\, v\partial_v,\, v^2\partial_v\},$$
   *whose structure constants are $[\partial_v, v\partial_v] = \partial_v$, $[\partial_v, v^2\partial_v] = 2v\partial_v$, $[v\partial_v, v^2\partial_v] = v^2\partial_v$ (certified in `RankProjective.lean`: `sl2_bracket`, `aff_bracket`).*
3. *Up to local real-analytic diffeomorphism, the only nonzero finite-dimensional Lie algebras of analytic vector fields on a $1$-manifold are $\mathbb{R} = \operatorname{span}\{\partial_v\}$ ($\dim 1$), $\mathfrak{aff}(1) = \operatorname{span}\{\partial_v, v\partial_v\}$ ($\dim 2$), and $\mathfrak{sl}_2(\mathbb{R}) = \operatorname{span}\{\partial_v, v\partial_v, v^2\partial_v\}$ ($\dim 3$).*

*Proof.* Choose $X \in \mathfrak{g}$ with $X(x_0) \neq 0$. By the real-analytic rectification theorem (Cauchy–Kovalevskaya / analytic ODE flow), there is a real-analytic coordinate $u$ on a neighborhood $U$ of $x_0$ with $u(x_0) = 0$ such that $X|_U = \partial_u$. Consider the linear endomorphism $D := \operatorname{ad}(\partial_u) : \mathfrak{g} \to \mathfrak{g}$, which acts on $f(u)\partial_u \in \mathfrak{g}$ by $D(f\partial_u) = f'(u)\partial_u$.

Since $\dim_{\mathbb{R}} \mathfrak{g} < \infty$, the complexification $\mathfrak{g}_{\mathbb{C}} := \mathfrak{g} \otimes_{\mathbb{R}} \mathbb{C}$ decomposes into generalized eigenspaces $V_\lambda = \ker(D - \lambda I)^{m_\lambda}$ over the finite spectrum $\Lambda \subset \mathbb{C}$ of $D$. Each element of $V_\lambda$ solves $(d/du - \lambda)^{m_\lambda} f = 0$, hence has the form $p(u)e^{\lambda u}\partial_u$ with $p \in \mathbb{C}[u]$. Since $\partial_u \in \mathfrak{g}$, we have $0 \in \Lambda$.

For $u^a e^{\lambda u}\partial_u$ and $u^b e^{\mu u}\partial_u$, direct differentiation gives
$$[u^a e^{\lambda u}\partial_u,\, u^b e^{\mu u}\partial_u] = \bigl((\mu - \lambda)u^{a+b} + (b - a)u^{a+b-1}\bigr) e^{(\lambda+\mu)u}\partial_u. \tag{1.1}$$
We constrain $V_0$ and $\Lambda \setminus \{0\}$:

- **Bound on $V_0$:** Every element of $V_0$ is polynomial $p(u)\partial_u$. If $m$ is the maximal degree appearing in $V_0$, repeated application of $D = d/du$ places $\partial_u, u\partial_u, \dots, u^m\partial_u \in V_0$. If $m \ge 3$, then $[u^2\partial_u, u^m\partial_u] = (m-2)u^{m+1}\partial_u \in V_0 \setminus \{0\}$, contradicting maximality of $m$. Thus $m \le 2$, i.e., $V_0 \subseteq \operatorname{span}_{\mathbb{C}}\{\partial_u, u\partial_u, u^2\partial_u\}$.
- **Case $\Lambda = \{0\}$:** Then $\mathfrak{g} \subseteq \operatorname{span}_{\mathbb{R}}\{\partial_u, u\partial_u, u^2\partial_u\} = \mathfrak{sl}_2(\mathbb{R})_u$, and we are done with $v = u$.
- **Case $\Lambda \neq \{0\}$:** Let $\ell : \mathbb{C} \to \mathbb{R}$ be any $\mathbb{R}$-linear functional that does not vanish identically on $\Lambda \setminus \{0\}$; replacing $\ell$ by $-\ell$ if necessary, let $\lambda_+ \in \Lambda$ maximize $\ell$ on $\Lambda$, with $\ell(\lambda_+) > 0$.
  - If $V_{\lambda_+}$ contained a generalized eigenvector $p(u)e^{\lambda_+ u}\partial_u$ of degree $d \ge 1$, applying $(D - \lambda_+)$ repeatedly would give $e^{\lambda_+ u}\partial_u, u e^{\lambda_+ u}\partial_u \in V_{\lambda_+}$, and $[e^{\lambda_+ u}\partial_u, u e^{\lambda_+ u}\partial_u] = e^{2\lambda_+ u}\partial_u \neq 0$, forcing $2\lambda_+ \in \Lambda$ with $\ell(2\lambda_+) = 2\ell(\lambda_+) > \ell(\lambda_+)$, contradiction. Thus $V_{\lambda_+} = \mathbb{C}\cdot e^{\lambda_+ u}\partial_u$.
  - If any $\mu \in \Lambda \setminus \{\lambda_+\}$ satisfied $\ell(\mu) > 0$, then $e^{\mu u}\partial_u \in V_\mu$ and $[e^{\lambda_+ u}\partial_u, e^{\mu u}\partial_u] = (\mu - \lambda_+)e^{(\lambda_+ + \mu)u}\partial_u \neq 0$, forcing $\lambda_+ + \mu \in \Lambda$ with $\ell(\lambda_+ + \mu) > \ell(\lambda_+)$, contradiction.
  - Because this holds for *every* half-plane $\{\ell > 0\}$ containing a point of $\Lambda \setminus \{0\}$, $\Lambda \setminus \{0\}$ can contain at most one point in every open half-plane. Consequently $\Lambda \setminus \{0\}$ lies on a single real line through $0$ with at most one point on each ray: $\Lambda \subseteq \{-\lambda, 0, \lambda\}$ for a single $\lambda \in \mathbb{C}^\times$ (with $V_{\pm\lambda} \subseteq \mathbb{C}\cdot e^{\pm\lambda u}\partial_u$).
  - Moreover, $u\partial_u \notin V_0$, because $[u\partial_u, e^{\lambda u}\partial_u] = (\lambda u - 1)e^{\lambda u}\partial_u$ would place $u e^{\lambda u}\partial_u \in V_\lambda$, already ruled out. Hence $V_0 = \mathbb{C}\cdot \partial_u$, and
    $$\mathfrak{g}_{\mathbb{C}} \subseteq \operatorname{span}_{\mathbb{C}}\{e^{-\lambda u}\partial_u,\ \partial_u,\ e^{\lambda u}\partial_u\}.$$
  - Since $\mathfrak{g}$ is real, $\Lambda$ is invariant under complex conjugation, so either $\lambda \in \mathbb{R}^\times$ or $\lambda = i\omega \in i\mathbb{R}^\times$.
    - If $\lambda \in \mathbb{R}^\times$: set $v := e^{\lambda u}$ (real-analytic on $U$). Then $\partial_u = \lambda v\partial_v$, $e^{\lambda u}\partial_u = \lambda v^2\partial_v$, $e^{-\lambda u}\partial_u = \lambda\partial_v$, so $\mathfrak{g}|_U \subseteq \mathfrak{sl}_2(\mathbb{R})_v$.
    - If $\lambda = i\omega \in i\mathbb{R}^\times$: then $\mathfrak{g}|_U \subseteq \operatorname{span}_{\mathbb{R}}\{\partial_u, \cos(\omega u)\partial_u, \sin(\omega u)\partial_u\}$. Set $v := \tan(\omega u / 2)$ (real-analytic near $u = 0$). Since $dv/du = \frac{\omega}{2}(1 + v^2)$, $\cos(\omega u) = \frac{1-v^2}{1+v^2}$, and $\sin(\omega u) = \frac{2v}{1+v^2}$, we obtain $\partial_u = \frac{\omega}{2}(1+v^2)\partial_v$, $\cos(\omega u)\partial_u = \frac{\omega}{2}(1-v^2)\partial_v$, $\sin(\omega u)\partial_u = \omega v\partial_v$, whose span is again $\mathfrak{sl}_2(\mathbb{R})_v$.

Part (3) follows immediately from the classification of subalgebras of $\mathfrak{sl}_2(\mathbb{R})$ (every $2$-dimensional subalgebra of $\mathfrak{sl}_2(\mathbb{R})$ is a Borel subalgebra, isomorphic to $\mathfrak{aff}(1)$ and conjugate under $\mathrm{PGL}_2(\mathbb{R})$ to $\operatorname{span}\{\partial_v, v\partial_v\}$). $\blacksquare$

**Corollary 1.2 (Uniqueness of $\mathfrak{sl}_2$ containing $\mathfrak{aff}(1)$; `[PROVED]`).**
*Let $\mathfrak{g} \subset \operatorname{Vect}^\omega(I)$ be a finite-dimensional Lie algebra containing $\mathfrak{aff}(1)_u = \operatorname{span}\{\partial_u, u\partial_u\}$ in some real-analytic chart $u$ on $I$. Then*
$$\mathfrak{g} = \mathfrak{aff}(1)_u \qquad\text{or}\qquad \mathfrak{g} = \mathfrak{sl}_2(\mathbb{R})_u = \operatorname{span}\{\partial_u,\, u\partial_u,\, u^2\partial_u\}.$$

*Proof.* In the proof of Theorem 1.1 with $X = \partial_u$, we showed that $\Lambda \setminus \{0\} \neq \emptyset$ forces $u\partial_u \notin V_0$. Since $u\partial_u \in \mathfrak{g}$, we must have $\Lambda = \{0\}$, hence $\mathfrak{aff}(1)_u \subseteq \mathfrak{g} = V_0 \subseteq \mathfrak{sl}_2(\mathbb{R})_u$. $\blacksquare$

---

### 1.2 Three Real Types in $\mathfrak{sl}_2(\mathbb{R})$, Zero Tetration via Cayley Transform, and the Rank-2 Ceiling

For any nonzero $V = (a + bx + cx^2)\partial_x \in \mathfrak{sl}_2(\mathbb{R})_x$, its invariant $1$-form is $\omega = \frac{dx}{a + bx + cx^2}$, and its **discriminant** $\Delta_V := b^2 - 4ac$ is invariant up to positive squares under $\mathrm{PGL}_2(\mathbb{R})$ (it is proportional to the Killing form of $\mathfrak{sl}_2(\mathbb{R})$). Every transported group law inside $\mathfrak{sl}_2(\mathbb{R})_x$ is a **homographic law** $F_{b,c}(t, u) = \frac{t + u + btu}{1 - ctu}$ (`RankProjective.lean`: `homog_assoc`), falling into three real orbit types:

1. **Parabolic ($\Delta_V = 0$):** $V \sim \partial_u$, $\Phi(x) = \int \frac{dx}{(px+r)^2}$, algebraic group $\mathbb{G}_a$ (includes addition $+$ at $a=1, b=c=0$ and parallel sum $\frac{xy}{x+y}$ at $a=b=0, c=1$).
2. **Hyperbolic / split torus ($\Delta_V > 0$):** $V \sim u\partial_u$, $\Phi(x) = \frac{1}{r_1-r_2}\ln\left|\frac{x-r_1}{x-r_2}\right|$, algebraic group $\mathbb{G}_m$ (includes multiplication $\times$ at $a=c=0, b=1$, and the entire open $s = -1$ slice $V_{-1,q} = ((1-q)+qx)\partial_x$ for $q \in (0, 1]$, where $\Delta = q^2 > 0$).
3. **Elliptic / non-split torus ($\Delta_V < 0$):** $V \sim (1 + u^2)\partial_u$, $\Phi(x) \propto \arctan(\cdots)$, algebraic group $\mathrm{SO}(2) \cong \mathbb{R}/\pi\mathbb{Z}$ with tangent addition $F_{0,-1}(t, u) = \frac{t+u}{1-tu}$.

**Proposition 1.3 (Zero tetration as the elliptic $\mathfrak{sl}_2$ branch; `[PROVED]`).**
*Let $t(h) := \tan(\pi h / 2)$ be the elliptic one-parameter subgroup of $\mathrm{PSL}_2(\mathbb{R})$ generated by $\frac{\pi}{2}(1 + t^2)\partial_t$. Under the Cayley Möbius transformation $C(t) := (1 - it)^{-1} \in \mathrm{PGL}_2(\mathbb{C})$,*
$$C\bigl(\tan(\pi h / 2)\bigr) = \frac{1}{1 - i\tan(\pi h/2)} = \frac{1 + e^{i\pi h}}{2} \qquad (\forall h \in \mathbb{R} \setminus (2\mathbb{Z}+1)),$$
*which extends holomorphically to all $h \in \mathbb{C}$ as the minimal-exponential-type zero-tetration interpolant $0 \uparrow\uparrow h = \frac{1 + e^{i\pi h}}{2}$ (mapping $2\mathbb{Z} \mapsto 1$ and $2\mathbb{Z}+1 \mapsto 0$).*

*Proof.* For $h \notin 2\mathbb{Z}+1$,
$$\frac{1}{1 - i\tan(\pi h/2)} = \frac{\cos(\pi h/2)}{\cos(\pi h/2) - i\sin(\pi h/2)} = e^{i\pi h/2}\cos(\pi h/2) = e^{i\pi h/2}\frac{e^{i\pi h/2} + e^{-i\pi h/2}}{2} = \frac{1 + e^{i\pi h}}{2}. \qquad\blacksquare$$

**Proposition 1.4 (Rank-2 ceiling of $\mathfrak{sl}_2$ systems; `[PROVED]`, Lean: `RankProjective.sq_not_moebius`).**
*No Lie-preserving system of binary operations on $\mathbb{R}_{>0}$ whose partial maps lie in a single copy of $\mathrm{PGL}_2(\mathbb{R})$ containing $+$ and $\times$ can extend to a rank-3 law $H(a, b)$ satisfying $H(a, 2) = a^2$ for all $a > 0$.*

*Proof.* By Corollary 1.2, any finite-dimensional Lie algebra containing $\partial_x$ ($+$) and $x\partial_x$ ($\times$) is contained in $\mathfrak{sl}_2(\mathbb{R})_x$, whose integrated group action on $\mathbb{R}_{>0}$ consists of Möbius maps $x \mapsto (ax+b)/(cx+d)$ ($ad - bc \neq 0$). If $x^2 = (ax+b)/(cx+d)$ for all $x > 0$, then the cubic $cx^3 + dx^2 - ax - b$ vanishes on $\mathbb{R}_{>0}$, forcing $a = b = c = d = 0$, contradicting $ad - bc \neq 0$. $\blacksquare$

---

### 1.3 The Exact Schwarzian and ODE Criterion for Pairwise Lie-Finiteness

Let $\Phi, \Psi : I \to \mathbb{R}$ be real-analytic generators ($\Phi' > 0, \Psi' > 0$) on an open interval $I$, with transition map $k := \Psi \circ \Phi^{-1} : \Phi(I) \to \Psi(I)$ and ratio function
$$f(u) := \frac{1}{k'(u)} = \left.\frac{\Phi'(x)}{\Psi'(x)}\right|_{x = \Phi^{-1}(u)} > 0.$$
Recall the **Schwarzian derivative** $S(k) := (k''/k')' - \frac{1}{2}(k''/k')^2$.

**Theorem 1.5 (Complete pairwise Lie-dimension & Schwarzian criterion; `[PROVED]`).**
*In the rectified coordinate $u = \Phi(x)$ on $J := \Phi(I)$, we have $V_\Phi = \partial_u$ and $V_\Psi = f(u)\partial_u$. The Lie algebra $\mathfrak{g} := \operatorname{Lie}(V_\Phi, V_\Psi)$ satisfies the exact dichotomy:*
1. **$\dim \mathfrak{g} = 1$** $\iff f'(u) \equiv 0 \iff \Psi = a\Phi + b$ ($a > 0, b \in \mathbb{R}$).
2. **$\dim \mathfrak{g} = 2$ ($\mathfrak{g} \cong \mathfrak{aff}(1)$)** $\iff f' \not\equiv 0$ and $\exists\,\lambda \in \mathbb{R}$ with $f'' = \lambda f'$ $\iff$ either $f(u) = a_0 + a_1 u$ ($a_1 \neq 0$) or $f(u) = B + A e^{\lambda u}$ ($A, \lambda \neq 0$).
3. **$\dim \mathfrak{g} = 3$ ($\mathfrak{g} \cong \mathfrak{sl}_2(\mathbb{R})$)** $\iff \dim \mathfrak{g} \notin \{1, 2\}$ and $\exists\,\mathcal{B} \in \mathbb{R}$ such that
   $$f'''(u) + 2\mathcal{B}\,f'(u) = 0 \qquad (\forall u \in J), \tag{1.2}$$
   *equivalently, $f$ takes one of the three forms:*
   - $\mathcal{B} = 0$: $f(u) = a_0 + a_1 u + a_2 u^2$ ($a_2 \neq 0$);
   - $\mathcal{B} = -\lambda^2/2 < 0$: $f(u) = B + A e^{\lambda u} + C e^{-\lambda u}$ ($AC \neq 0, \lambda > 0$);
   - $\mathcal{B} = +\omega^2/2 > 0$: $f(u) = B + A\cos(\omega u) + C\sin(\omega u)$ ($(A, C) \neq (0, 0), \omega > 0$).
4. **Schwarzian equivalence:** *$\dim \mathfrak{g} < \infty$ (i.e., $\dim \mathfrak{g} \le 3$) if and only if there exist constants $\mathcal{A}, \mathcal{B} \in \mathbb{R}$ such that*
   $$S(k)(u) = \mathcal{A}\,(k'(u))^2 + \mathcal{B} \qquad (\forall u \in J). \tag{1.3}$$
   *Geometrically, (1.3) holds iff there exists a common projective chart $z = \theta(u)$ on $J$ in which $S(\theta)(u) = \mathcal{B}$ and $S(\theta \circ k^{-1})(w) = -\mathcal{A}$ are both constant, i.e., the projective-structure lines compatible with $V_\Phi$ and $V_\Psi$ intersect.*
5. **$\dim \mathfrak{g} = \infty$** $\iff$ *$f'''$ and $f'$ are $\mathbb{R}$-linearly independent on $J$ (equivalently, no constants $\mathcal{A}, \mathcal{B}$ satisfy (1.3)).*

*Proof.*
- **(1)–(3):** Since $V_\Phi = \partial_u$, if $\dim \mathfrak{g} < \infty$, the proof of Theorem 1.1 shows that $\mathfrak{g}_{\mathbb{C}}$ is contained either in $\operatorname{span}\{1, u, u^2\}\partial_u$ ($\Lambda = \{0\}$, where every coefficient satisfies $f''' = 0$) or in $\operatorname{span}\{e^{-\lambda u}, 1, e^{\lambda u}\}\partial_u$ ($\Lambda \subseteq \{-\lambda, 0, \lambda\}$ with $\lambda \in \mathbb{R}^\times \cup i\mathbb{R}^\times$, where every coefficient satisfies $f''' - \lambda^2 f' = 0$). Setting $2\mathcal{B} := -\lambda^2 \in \mathbb{R}$ gives (1.2) in all cases. Conversely, the solution space of (1.2) is $\operatorname{span}\{1, u, u^2\}$ ($\mathcal{B}=0$), $\operatorname{span}\{1, e^{\lambda u}, e^{-\lambda u}\}$ ($\mathcal{B} = -\lambda^2/2 < 0$), or $\operatorname{span}\{1, \cos\omega u, \sin\omega u\}$ ($\mathcal{B} = \omega^2/2 > 0$), each of which is a 3-dimensional Lie algebra containing $\partial_u$. Finally, $\operatorname{Lie}(\partial_u, f\partial_u)$ has dimension $\le 2$ iff $[\partial_u, f\partial_u] = f'\partial_u \in \operatorname{span}\{\partial_u, f\partial_u\}$, i.e., $f' = \lambda f + \mu$ for some $\lambda, \mu \in \mathbb{R}$, equivalently $f'' = \lambda f'$.
- **(4):** Since $k' = 1/f$, we have $k''/k' = -f'/f$ and therefore
  $$S(k) = \left(-\frac{f'}{f}\right)' - \frac{1}{2}\left(\frac{f'}{f}\right)^2 = \frac{(f')^2 - 2 f f''}{2 f^2}. \tag{1.4}$$
  Multiplying (1.3) by $2 f^2 = 2/(k')^2$ converts (1.3) into the exact identity
  $$(f')^2 - 2 f f'' = 2\mathcal{A} + 2\mathcal{B} f^2. \tag{1.5}$$
  Differentiating (1.5) in $u$ gives $2f'f'' - 2f'f'' - 2f f''' = 4\mathcal{B} f f'$, i.e., $-2f(f''' + 2\mathcal{B} f') = 0$. Since $f > 0$ everywhere on $J$, (1.5) implies (1.2); conversely, if (1.2) holds, then $\frac{d}{du}\bigl(\frac{1}{2}(f')^2 - f f'' - \mathcal{B} f^2\bigr) = -f(f''' + 2\mathcal{B} f') = 0$, so (1.5) holds for some constant $\mathcal{A} \in \mathbb{R}$ (explicitly, $\mathcal{A} = (a_1^2 - 4a_0 a_2)/2$ if $\mathcal{B} = 0$, and $\mathcal{A} = \lambda^2(B^2 - 4AC)/2$ if $\mathcal{B} = -\lambda^2/2$).
  For the projective-structure reading: in any chart $z = \theta(u)$, $\partial_u = P(z)\partial_z$ lies in $\mathfrak{sl}_2(\mathbb{R})_z$ iff $P(z) = c_0 + c_1 z + c_2 z^2$ is quadratic; since $z'(u) = P(z(u))$, direct differentiation yields $S(\theta)(u) = P P'' - \frac{1}{2}(P')^2 = -\frac{1}{2}\Delta_P = \text{const}$. Applying the Schwarzian chain rule $S(\theta)(u) = S(\theta\circ k^{-1})(k(u))\cdot(k'(u))^2 + S(k)(u)$ identifies (1.3) with simultaneous constancy of $S(\theta)$ and $S(\theta \circ k^{-1})$. $\blacksquare$

*Remark 1.6 (Entireness obstruction).* Every solution of (1.2) extends to an **entire** function of $u \in \mathbb{C}$. Consequently, if $f(u) = 1/k'(u)$ develops *any* finite pole or branch point in $\mathbb{C}$ (as occurs in Construction A, the elliptic pencil, and generic $(s,q)$ pairs), $\dim \operatorname{Lie}(V_\Phi, V_\Psi) = \infty$ immediately.

---

## 2. Sharp Audit of the Projective No-Go vs. the $s = -1$ Line

In `ROUND5_FINDINGS.md` §3, the headline reads:
> **Projective no-go (PROVED).** No continuous path of laws from $+$ to $\times$ stays in one finite-dimensional algebra.

On the other hand, on the $s = -1$ slice (`ROUND5_FINDINGS.md` §15, `paper4/sections/surface.tex` Prop. `prop:aff-gauge`, `RankProjective.lean`: `affPath`), the vector fields $V_{-1,t} = ((1-t) + tx)\partial_x$ ($t \in [0, 1]$) *do* stay inside $\mathfrak{aff}(1)_x \subset \mathfrak{sl}_2(\mathbb{R})_x$ all the way from $V_{-1,0} = \partial_x$ ($+$) to $V_{-1,1} = x\partial_x$ ($\times$), and with $e(t) = 4t/(1+3t)$ the affine laws
$$a \circ_{t, e(t)} b = \frac{((1-t)+ta)((1-t)+tb)/((1-t)+te(t)) - (1-t)}{t}$$
converge pointwise to $a + b$ as $t \to 0^+$ and to $ab$ as $t \to 1^-$!

**Why is there no contradiction?** Because `affPath` **leaves the carrier $\mathbb{R}_{>0}$** for every $t \in (0, 1)$:
$$a \circ_{t, e} b > 0 \iff (1-t)(a + b - e) + tab > 0.$$
Whenever $e > 0$ and $t \in (0, 1)$, letting $a, b \to 0^+$ makes the right-hand side converge to $-(1-t)e < 0$. Thus $a \circ_{t, e(t)} b$ is a group law only on the **strictly larger moving carrier** $X_t := (-\frac{1-t}{t}, \infty) \supsetneq \mathbb{R}_{>0}$, *not* a binary operation $\mathbb{R}_{>0} \times \mathbb{R}_{>0} \to \mathbb{R}_{>0}$.

The exact, load-bearing theorem—and the exact mechanism behind `expansive_ne_mul_div` and `expansive_limit` in `RankProjective.lean`—is the following complete topological decomposition of all $\mathfrak{sl}_2$-laws that actually **close on $\mathbb{R}_{>0}$**.

**Theorem 2.1 (Clopen decomposition & Audited Projective No-Go; `[PROVED]`, Lean core: `RankProjective.expansive_ne_mul_div`, `expansive_limit`).**
*Let $\mathcal{M}_{\mathrm{fin}}(\mathbb{R}_{>0})$ denote the set of all binary operations $\oplus : \mathbb{R}_{>0} \times \mathbb{R}_{>0} \to \mathbb{R}_{>0}$ (defined on all of $\mathbb{R}_{>0}^2$ and valued in $\mathbb{R}_{>0}$) of the form $a \oplus b = \Phi^{-1}(\Phi(a) + \Phi(b))$, where $\Phi : \mathbb{R}_{>0} \to I \subseteq \mathbb{R}$ is a $C^\omega$ generator whose translation field $V_\Phi = (1/\Phi')\partial_x$ lies in $\mathfrak{sl}_2(\mathbb{R})_x = \operatorname{span}\{\partial_x, x\partial_x, x^2\partial_x\}$. Equip $\mathcal{M}_{\mathrm{fin}}(\mathbb{R}_{>0})$ with the topology of pointwise convergence on $\mathbb{R}_{>0}^2$. Then:*
1. *(Exact classification)* *Every $\oplus \in \mathcal{M}_{\mathrm{fin}}(\mathbb{R}_{>0})$ has $V_\Phi = P(x)\partial_x$ with $P(x) = a_0 + a_1 x + a_2 x^2 > 0$ on $\mathbb{R}_{>0}$ (after replacing $\Phi$ by $-\Phi$ if needed) and falls into exactly one of three pairwise disjoint families:*
   - **Expansive semigroups $\mathcal{E}_+$** ($a_0 > 0, a_2 = 0, a_1 \ge 0$, $\Phi(\mathbb{R}_{>0}) = (c, \infty)$ with $c \ge 0$): $a \oplus b > a$ for all $a, b > 0$ (contains $+$ at $a_1 = 0, c = 0$, and the $s = -1$ boundary-identity semigroup $a + b + \frac{t}{1-t}ab$ at $c = 0$).
   - **Multiplicative groups $\mathcal{E}_0$** ($a_0 = a_2 = 0, a_1 > 0$, $\Phi(\mathbb{R}_{>0}) = \mathbb{R}$): $a \oplus b = ab/e$ for some $e > 0$ (contains $\times$ at $e = 1$).
   - **Contractive semigroups $\mathcal{E}_-$** ($a_0 = 0, a_2 > 0, a_1 \ge 0$, $\Phi(\mathbb{R}_{>0}) = (-\infty, c)$ with $c \le 0$): $a \oplus b < a$ for all $a, b > 0$ (contains parallel sum $\frac{ab}{a+b}$ at $a_1 = 0, c = 0$).
   *In particular, no law with $a_0 > 0$ and $a_2 > 0$ (including every elliptic law $\Delta_P < 0$) closes on $\mathbb{R}_{>0}$.*
2. *(Clopen separation)* *Each of $\mathcal{E}_+$, $\mathcal{E}_0$, $\mathcal{E}_-$ is closed—hence clopen—in $\mathcal{M}_{\mathrm{fin}}(\mathbb{R}_{>0})$.*
3. *(Audited Projective No-Go)* *Let $(\oplus_t)_{t \in [0,1]}$ be a pointwise-continuous path of binary operations $\mathbb{R}_{>0}^2 \to \mathbb{R}_{>0}$ generated by $C^\omega$ fields $V_t$ all lying in a single finite-dimensional Lie algebra $\mathfrak{g} \subset \operatorname{Vect}^\omega(\mathbb{R}_{>0})$, with $\oplus_0 = +$ and $\oplus_1 = \times$. **No such path exists.** (Equivalently, any continuous path of $\mathfrak{aff}(1)$- or $\mathfrak{sl}_2$-generated operations connecting $+$ to $\times$, such as the $s = -1$ path `affPath`, MUST violate closure on $\mathbb{R}_{>0}$ by enlarging the carrier.)*

*Proof.*
- **(1):** Since $V_\Phi = P(x)\partial_x$ is nonvanishing on $(0, \infty)$, $P(x) = a_0 + a_1 x + a_2 x^2 > 0$ on $(0, \infty)$ (WLOG), forcing $a_0 \ge 0$ and $a_2 \ge 0$. Because $\oplus$ maps $\mathbb{R}_{>0}^2 \to \mathbb{R}_{>0}$, the open interval $I = \Phi((0, \infty)) = (\Phi(0^+), \Phi(\infty^-))$ must be closed under ordinary addition ($I + I \subseteq I$). An open interval $(A, B) \subseteq \mathbb{R}$ is closed under addition iff $I = \mathbb{R}$, or $I = (A, \infty)$ with $A \ge 0$, or $I = (-\infty, B)$ with $B \le 0$; in particular, $I$ cannot be bounded.
  - If $a_0 > 0$ and $a_2 > 0$: $\int_0^\infty \frac{dx}{a_0 + a_1 x + a_2 x^2} < \infty$, so $I$ is bounded, impossible.
  - If $a_0 > 0$ and $a_2 = 0$: then $a_1 \ge 0$ (since $P > 0$ on $(0, \infty)$), $\int_0^1 \frac{dx}{P} < \infty$ while $\int_1^\infty \frac{dx}{P} = \infty$, so $I = (A, \infty)$ with $A \ge 0$. Hence $\Phi(x) > 0$ for all $x > 0$, so $\Phi(a \oplus b) = \Phi(a) + \Phi(b) > \Phi(a)$ and $a \oplus b > a$ ($\mathcal{E}_+$).
  - If $a_0 = 0$ and $a_2 > 0$: then $a_1 \ge 0$, $\int_0^1 \frac{dx}{P} = \infty$ while $\int_1^\infty \frac{dx}{P} < \infty$, so $I = (-\infty, B)$ with $B \le 0$. Hence $\Phi(x) < 0$ for all $x > 0$, so $\Phi(a \oplus b) < \Phi(a)$ and $a \oplus b < a$ ($\mathcal{E}_-$).
  - If $a_0 = a_2 = 0$: then $a_1 > 0$, $\Phi(x) = a_1^{-1}\ln x + C$ has $I = \mathbb{R}$, and $a \oplus b = ab/e$ with $e = e^{-a_1 C} > 0$ ($\mathcal{E}_0$).
- **(2):** By `RankProjective.expansive_limit`, the weak inequality $a \le a \oplus b$ ($\forall a, b > 0$) passes to pointwise limits; by `RankProjective.expansive_ne_mul_div`, no element of $\mathcal{E}_0$ satisfies $a \le a \oplus b$, and manifestly no element of $\mathcal{E}_-$ does. Hence $\mathcal{E}_+$ is closed in $\mathcal{M}_{\mathrm{fin}}(\mathbb{R}_{>0})$. Symmetrically, $a \oplus b \le a$ ($\forall a, b > 0$) defines a closed set containing $\mathcal{E}_-$ and disjoint from $\mathcal{E}_+ \cup \mathcal{E}_0$ (testing $a = e, b = 2e$ gives $2e \le e$, contradiction), so $\mathcal{E}_-$ is closed. Finally, if $ab/e_n \to F(a, b) \in (0, \infty)$ pointwise on $\mathbb{R}_{>0}^2$, evaluating at $(1, 1)$ gives $e_n \to e := 1/F(1,1) > 0$, so $F(a, b) = ab/e \in \mathcal{E}_0$, proving $\mathcal{E}_0$ is closed.
- **(3):** Since $\mathfrak{g}$ contains $V_0 = \partial_x$ and $V_1 = x\partial_x$, Corollary 1.2 forces $\mathfrak{g} \subseteq \mathfrak{sl}_2(\mathbb{R})_x$, so the path $t \mapsto \oplus_t$ is a continuous map $[0, 1] \to \mathcal{M}_{\mathrm{fin}}(\mathbb{R}_{>0})$ from $+ \in \mathcal{E}_+$ to $\times \in \mathcal{E}_0$. Since $[0, 1]$ is connected and $\mathcal{E}_+, \mathcal{E}_0$ are disjoint clopen subsets, no such path exists. $\blacksquare$

*Audit note (precise hypotheses of the Projective No-Go).* The theorem requires **fixed carrier $\mathbb{R}_{>0}$** (closure of $\oplus_t$ on $\mathbb{R}_{>0}^2$). Dropping fixed-carrier closure allows the $s = -1$ affine path `affPath` (which stays in $\mathfrak{aff}(1)_x$ and hits $2 \circ 2 = 4$, though it still fails whole-locus degeneracy preservation $\mathcal{L}_1$ by `GeneratorSurface.form_and_field_linear` and still hits the rank-2 ceiling by Proposition 1.4). Dropping finite-dimensional Lie closure allows Construction A ($s = 1$), which achieves $\Phi_q(\mathbb{R}_{>0}) = \mathbb{R}$ for all $q \in (0, 1]$ by combining $x^{-1}$ behavior near $0$ with constant behavior near $\infty$—precisely what no quadratic $P(x) = a_0 + a_1 x + a_2 x^2$ can do.

---

## 3. Exact Pairwise Lie Algebra $\mathfrak{g}(q, q')$ for Construction A

For Construction A ($s = 1$), $V_q = \frac{x}{D_q(x)}\partial_x$ where $D_q(x) := (1-q)x + q$. For $q \in (0, 1)$, write $c_q := \frac{q}{1-q} > 0$, so $W_{c_q} := (1-q)V_q = \frac{x}{x + c_q}\partial_x$ has a simple zero at $x = 0$, a simple pole at $x = -c_q$, and limit $1$ as $x \to \infty$.

### 3.1 Explicit Bracket and Exact Finite-Dimensionality Dichotomy

**Lemma 3.1 (Construction A pairwise bracket; `[PROVED]`).**
*For all $q, q' \in [0, 1]$,*
$$[V_q, V_{q'}] = \frac{(q' - q)\,x^2}{\bigl((1-q)x + q\bigr)^2 \bigl((1-q')x + q'\bigr)^2}\,\partial_x. \tag{3.1}$$
*For $q, q' \in (0, 1)$, in rescaled generators $W_c = \frac{x}{x+c}\partial_x$ ($c = c_q, c' = c_{q'}$),*
$$[W_c, W_{c'}] = \frac{(c' - c)\,x^2}{(x + c)^2 (x + c')^2}\,\partial_x. \tag{3.2}$$

*Proof.* Set $f_q(x) := x / D_q(x)$. Then $f_q'(x) = \frac{D_q(x) - x(1-q)}{D_q(x)^2} = \frac{q}{D_q(x)^2}$. Therefore
$$f_q f_{q'}' - f_q' f_{q'} = \frac{x\bigl(q' D_q - q D_{q'}\bigr)}{D_q^2 D_{q'}^2} = \frac{x\bigl((q'(1-q) - q(1-q'))x + (q'q - qq')\bigr)}{D_q^2 D_{q'}^2} = \frac{(q' - q)x^2}{D_q^2 D_{q'}^2}.$$
Multiplying by $(1-q)(1-q')$ and using $\frac{q'-q}{(1-q)(1-q')} = \frac{q'}{1-q'} - \frac{q}{1-q} = c' - c$ yields (3.2). $\blacksquare$

**Theorem 3.2 (Complete structure of $\mathfrak{g}(q, q') = \operatorname{Lie}(V_q, V_{q'})$; parts 1–3, 4(a) `[PROVED]`, parts 4(b)–(c) `[PROVED (computer-assisted)]`).**
*Let $0 \le q < q' \le 1$, and set $\mathfrak{g}(q, q') := \operatorname{Lie}(V_q, V_{q'}) \subset \operatorname{Vect}(\mathbb{R}_{>0})$. Then $\dim \mathfrak{g}(q, q') < \infty \iff (q, q') = (0, 1)$. More precisely, the exact Lie algebra in all four regimes is:*

1. **Endpoint pair $(q, q') = (0, 1)$:**
   $$\mathfrak{g}(0, 1) = \operatorname{span}_{\mathbb{R}}\{\partial_x,\, x\partial_x\} = \mathfrak{aff}(1) \qquad (\dim = 2).$$
2. **Additive–interior pair $q = 0,\ q' \in (0, 1)$** (set $c := c_{q'} > 0$, $u := x + c$, $w := (x+c)^{-1}$):
   $$\mathfrak{g}(0, q') = \operatorname{span}_{\mathbb{R}}\bigl\{(x + c)^{-m}\partial_x : m \ge 0\bigr\} = w^2\mathbb{R}[w]\partial_w \cong \mathfrak{W}_{\ge 1},$$
   *where $\mathfrak{W}_{\ge 1} = \operatorname{span}_{\mathbb{R}}\{L_k : k \ge 1\}$ is the positive Witt algebra ($[L_j, L_k] = (k-j)L_{j+k}$). It is residually nilpotent ($\bigcap_{k \ge 1} \mathcal{C}^k(\mathfrak{g}(0,q')) = \{0\}$), has codimension-$2$ derived subalgebra $w^4\mathbb{R}[w]\partial_w$, and is $C^r$-dense in $\operatorname{Vect}^r(K)$ for every compact $K \subset \mathbb{R}_{>0}$ and every $r \ge 0$.*
3. **Interior–multiplicative pair $q \in (0, 1),\ q' = 1$** (set $c := c_q > 0$, $s := \frac{c}{x + c} \in (0, 1)$):
   $$\mathfrak{g}(q, 1) = \operatorname{span}_{\mathbb{R}}\bigl\{s^n(1-s)\partial_s : n \ge 1\bigr\} = s(1-s)\mathbb{R}[s]\partial_s = \operatorname{span}_{\mathbb{R}}\left\{\frac{x}{(x+c)^{n-1}}\partial_x : n \ge 1\right\}.$$
   *Its derived subalgebra is $[\mathfrak{g}(q,1), \mathfrak{g}(q,1)] = s^2(1-s)^2\mathbb{R}[s]\partial_s$ (codimension $2$), and its lower central series stabilizes at step $2$:*
   $$\mathcal{C}^2(\mathfrak{g}(q,1)) = \mathcal{C}^3(\mathfrak{g}(q,1)) = \cdots = s^2(1-s)^2\mathbb{R}[s]\partial_s \neq \{0\}.$$
   *In particular, $\mathfrak{g}(q, 1) \not\cong \mathfrak{g}(0, q')$ as abstract Lie algebras. It is $C^r$-dense in $\operatorname{Vect}^r(K)$ for every compact $K \subset \mathbb{R}_{>0}$ and every $r \ge 0$.*
4. **Generic interior pair $0 < q < q' < 1$** (set $0 < c := c_q < c' := c_{q'}$):
   - **(a) Pure-hand infinite-dimensionality & pole-order blowup (`[PROVED]`):** The iterated brackets $X_2 := [W_c, W_{c'}]$ and $X_{k+1} := [W_c, X_k]$ ($k \ge 2$) have exact pole orders $(2k - 2,\, k)$ at $(-c,\, -c')$ and vanish to exact order $k$ in $z = 1/x$ as $x \to \infty$. Hence $\{X_k\}_{k \ge 2}$ are linearly independent and $\dim \mathfrak{g}(q, q') = \infty$.
   - **(b) Exact two-pole rational identification (`[PROVED (computer-assisted)]`):** Define the codimension-$1$ subalgebra of the ambient two-pole rational algebra $\mathcal{R}_{c, c'} := \{f(x)\partial_x \text{ rational with poles}\subseteq\{-c,-c'\},\, f(0)=0,\, f(\infty)=O(1)\}$ by
     $$\mathfrak{g}_{\max}(c, c') := \mathbb{R} V_q \oplus \mathbb{R} V_{q'} \oplus \mathcal{I}_{c, c'}, \qquad \mathcal{I}_{c, c'} := \left\{\frac{x^2 P(x)}{(x+c)^m (x+c')^n}\,\partial_x : m, n \ge 0,\ \deg P \le m + n - 4\right\}.$$
     Then
     $$\mathfrak{g}(q, q') = \mathfrak{g}_{\max}(c, c'), \qquad [\mathfrak{g}(q, q'), \mathfrak{g}(q, q')] = \mathcal{I}_{c, c'}. \tag{3.3}$$
     Moreover, $\mathcal{I}_{c, c'}$ contains the two single-pole subalgebras $\operatorname{span}\{x^2(x+c)^{-m}\partial_x : m \ge 4\} = s^4(1-s)^2\mathbb{R}[s]\partial_s \subset [\mathfrak{g}(q,1), \mathfrak{g}(q,1)]$ and $\operatorname{span}\{x^2(x+c')^{-n}\partial_x : n \ge 4\} \subset [\mathfrak{g}(q',1), \mathfrak{g}(q',1)]$ bridged by the $3$-dimensional mixed space $\operatorname{span}\{Q_{3,1}, Q_{2,2}, Q_{1,3}\}$, where $Q_{m,n} := x^2(x+c)^{-m}(x+c')^{-n}\partial_x$.
   - **(c) Density (`[PROVED (computer-assisted)]`):** $\mathfrak{g}(q, q')$ is $C^r$-dense in $\operatorname{Vect}^r(K)$ for every compact $K \subset \mathbb{R}_{>0}$ and every $r \ge 0$.

*Proof.*
- **(1):** Immediate from $[V_0, V_1] = [\partial_x, x\partial_x] = \partial_x = V_0$.
- **(2):** In $u = x + c$, $V_0 = \partial_u$ and $(1-q')V_{q'} = \frac{u-c}{u}\partial_u = \partial_u - c u^{-1}\partial_u$, so $\operatorname{span}\{V_0, V_{q'}\} = \operatorname{span}\{\partial_u, u^{-1}\partial_u\}$. Set $e_k := -u^{1-k}\partial_u$ for $k \ge 1$. Direct computation gives $[e_j, e_k] = (k - j) e_{j+k}$, so $e_k \mapsto L_k$ embeds $\operatorname{span}\{e_k : k \ge 1\}$ isomorphically as $\mathfrak{W}_{\ge 1}$. Starting from $e_1 = -\partial_u$ and $e_2 = -u^{-1}\partial_u$, the recursion $[e_1, e_k] = (k-1)e_{k+1}$ generates $e_k$ for every $k \ge 1$ since $k - 1 \neq 0$ for $k \ge 2$. In $w = 1/u$, $\partial_u = -w^2\partial_w$, so $e_k = w^{k+1}\partial_w$, yielding $w^2\mathbb{R}[w]\partial_w$. Since $\deg_w$ increases strictly under brackets (specifically $[e_j, e_k]$ has degree $j + k + 1 > \max(j+1, k+1)$), $\mathcal{C}^m(\mathfrak{W}_{\ge 1}) \subseteq \operatorname{span}\{e_k : k \ge m+1\}$, so $\bigcap_m \mathcal{C}^m = \{0\}$. On any compact $K \subset \mathbb{R}_{>0}$, $x \mapsto w = (x+c)^{-1}$ is a diffeomorphism onto a compact interval $K_w \subset (0, 1/c)$, and $\mathbb{R}[w]$ is $C^r$-dense in $C^r(K_w)$ by Weierstrass approximation.
- **(3):** Set $s = \frac{c}{x+c} \in (0, 1)$. Then $x = c\frac{1-s}{s}$ and $\frac{ds}{dx} = -\frac{s^2}{c}$, so $\partial_x = -\frac{s^2}{c}\partial_s$. Hence
  $$E_1 := -V_1 = s(1-s)\partial_s, \qquad E_2 := -q V_q = s^2(1-s)\partial_s.$$
  Define $E_n := s^n(1-s)\partial_s = s^{n-1}E_1 = -c^{n-1}\frac{x}{(x+c)^{n-1}}\partial_x$ ($n \ge 1$). Then
  $$[E_1, E_n] = [E_1, s^{n-1}E_1] = E_1(s^{n-1})\,E_1 = (n-1)s^n(1-s)^2\partial_s = (n-1)(E_n - E_{n+1}). \tag{3.4}$$
  Since $n - 1 \neq 0$ for all $n \ge 2$, induction gives $E_{n+1} = E_n - \frac{1}{n-1}[E_1, E_n] \in \mathfrak{g}(q, 1)$ for all $n \ge 1$. Because $s(1-s)\mathbb{R}[s]\partial_s = \operatorname{span}\{E_n : n \ge 1\}$ is closed under the Lie bracket (polynomial vector fields vanishing at $s = 0, 1$), we obtain $\mathfrak{g}(q, 1) = s(1-s)\mathbb{R}[s]\partial_s$.
  For the lower central series: any two $f\partial_s, g\partial_s \in s(1-s)\mathbb{R}[s]\partial_s$ satisfy $(fg' - f'g)'(0) = 0$ and $(fg' - f'g)'(1) = 0$, so $[\mathfrak{g}(q,1), \mathfrak{g}(q,1)] \subseteq s^2(1-s)^2\mathbb{R}[s]\partial_s = \operatorname{span}\{F_n : n \ge 2\}$ where $F_n := s^n(1-s)^2\partial_s$. By (3.4), $[E_1, E_n] = (n-1)F_n$ ($n \ge 2$), giving equality $\mathcal{C}^2(\mathfrak{g}(q,1)) = \operatorname{span}\{F_n : n \ge 2\}$. Moreover, since $F_n = s^{n-1}(1-s)E_1 = s^{n-2}(1-s)E_2$,
  $$[E_1, F_n] = (n-1)F_n - n F_{n+1}, \qquad [E_2, F_n] = (n-2)F_{n+1} - (n-1)F_{n+2} \qquad (n \ge 2).$$
  From $[E_2, F_2] = -F_4$ and $[E_2, F_n]$ for $n \ge 3$, induction gives $F_k \in \mathcal{C}^3$ for all $k \ge 4$; then $[E_1, F_3] = 2F_3 - 3F_4$ gives $F_3 \in \mathcal{C}^3$, and $[E_1, F_2] = F_2 - 2F_3$ gives $F_2 \in \mathcal{C}^3$. Hence $\mathcal{C}^3 = \mathcal{C}^2 \neq \{0\}$, distinguishing $\mathfrak{g}(q, 1)$ from the residually nilpotent algebra $\mathfrak{g}(0, q')$. On any compact $K \subset \mathbb{R}_{>0}$, $s(K) \subset (0, 1)$ stays bounded away from $0$ and $1$, so multiplication by $s(1-s)$ is a $C^r$-automorphism and $\mathbb{R}[s]$ gives $C^r$-density.
- **(4a):** Near $x = -c$ (set $\varepsilon = x + c$), $W_c = (-\frac{c}{\varepsilon} + 1)\partial_\varepsilon$. For any meromorphic vector field $Z = (a\varepsilon^{-m} + O(\varepsilon^{-m+1}))\partial_\varepsilon$ with $a \neq 0$ and $m \ge 2$,
  $$[W_c, Z] = \left[\left(-\frac{c}{\varepsilon} + 1\right)\left(-\frac{ma}{\varepsilon^{m+1}}\right) - \frac{c}{\varepsilon^2}\cdot\frac{a}{\varepsilon^m} + O(\varepsilon^{-m-1})\right]\partial_\varepsilon = \frac{(m-1)ca}{\varepsilon^{m+2}}\partial_\varepsilon + O(\varepsilon^{-m-1})\partial_\varepsilon.$$
  Since $X_2 = [W_c, W_{c'}] = (c'-c)\frac{x^2}{(x+c)^2(x+c')^2}\partial_x$ has a pole of exact order $m_2 = 2$ at $x = -c$ (numerator $(c'-c)(-c)^2 \neq 0$, other factor $(c'-c)^2 \neq 0$), induction shows $X_k$ has a pole of exact order $m_k = 2k - 2$ at $x = -c$ with leading coefficient $\prod_{j=2}^{k-1}(2j-3)c \neq 0$. Similarly, near $x = -c'$ (where $W_c(-c') = \frac{-c'}{c-c'} \neq 0$ is holomorphic and nonzero), $\operatorname{ad}(W_c)$ raises a pole of order $n \ge 1$ to $n + 1$ with leading factor $-n W_c(-c') \neq 0$, so the pole order at $-c'$ is $k$. Near $x = \infty$ ($z = 1/x$), $W_c = -(z^2 + O(z^3))\partial_z$, so $\operatorname{ad}(W_c)$ sends $z^k\partial_x = -z^{k+2}\partial_z$ to $-k z^{k+1}\partial_x + O(z^{k+2})\partial_x$, giving exact vanishing order $k$ in $z$ for $X_k$. Linear independence follows immediately from distinct pole orders $2k - 2$.
- **(4b):** Rescale $x \mapsto c x$, which conjugates $(W_c, W_{c'})$ to $(W_1, W_r)$ with $r := c'/c > 1$ and $\delta := r - 1 > 0$.
  *Inclusion $\mathfrak{g} \subseteq \mathfrak{g}_{\max}(1, r)$:* Near $x = 0$, $W_1, W_r = O(x)\partial_x$, so $[O(x)\partial_x, O(x)\partial_x] = O(x^2)\partial_x$ and $[O(x)\partial_x, O(x^2)\partial_x] = O(x^2)\partial_x$. Near $x = \infty$, $W_1, W_r = (1 + O(x^{-1}))\partial_x$, so $[W_1, W_r] = O(x^{-2})\partial_x$ and $[O(1)\partial_x, O(x^{-2})\partial_x] = O(x^{-3})\partial_x \subset O(x^{-2})\partial_x$. Hence $\mathcal{I}_{1,r}$ is an ideal of $\mathfrak{g}_{\max}(1, r)$ containing $[W_1, W_r]$, so $[\mathfrak{g}, \mathfrak{g}] \subseteq \mathcal{I}_{1,r}$ and $\mathfrak{g} \subseteq \mathfrak{g}_{\max}(1, r)$.
  *Basis and explicit $\operatorname{ad}$-action on $\mathcal{I}_{1,r}$:* Using the partial-fraction identity $\delta Q_{m+1, n+1} = Q_{m+1, n} - Q_{m, n+1}$ (since $(x+r) - (x+1) = \delta$), every $Q_{m,n}$ with $m, n \ge 1$ and $m+n \ge 5$ reduces inductively to the linearly independent basis
  $$\mathcal{B}_{1, r} := \{Q_{3,1},\, Q_{2,2},\, Q_{1,3}\} \;\cup\; \{Q_{m, 0} : m \ge 4\} \;\cup\; \{Q_{0, n} : n \ge 4\}.$$
  Using logarithmic derivatives and $x = (x+1) - 1 = (x+r) - r$, direct computation yields for all $m, n \ge 0$ with $m + n \ge 4$:
  $$[W_1, Q_{m,n}] = (2 - m - n)Q_{m+1, n} + (m - 1)Q_{m+2, n} + n r\, Q_{m+1, n+1}, \tag{3.5}$$
  $$[W_r, Q_{m,n}] = (2 - m - n)Q_{m, n+1} + (n - 1)r\, Q_{m, n+2} + m\, Q_{m+1, n+1}. \tag{3.6}$$
  *Finite base case (computer-assisted exact symbolic determinant):* Since $[W_1, W_r] = \delta Q_{2,2}$, we have $Q_{2,2} \in \mathfrak{g}$. Applying the $17$ words in $\{\operatorname{ad} W_1, \operatorname{ad} W_r\}$ of length $\le 4$
  $$\{\varnothing,\ 1,\ 2,\ 11,\ 12,\ 22,\ 111,\ 112,\ 122,\ 211,\ 212,\ 222,\ 1111,\ 1112,\ 1122,\ 1222,\ 2222\}$$
  to $Q_{2,2}$ produces $17$ elements in the $17$-dimensional subspace $\operatorname{span}(\{Q_{3,1}, Q_{2,2}, Q_{1,3}\} \cup \{Q_{m,0}\}_{m=4}^{10} \cup \{Q_{0,n}\}_{n=4}^{10})$. Evaluating the exact $17 \times 17$ determinant over $\mathbb{Q}(r)$ via SymPy `DomainMatrix` gives
  $$\det M(r) = \frac{158018273280000\, r^{19}(r + 1)(r^2 + 183r - 49)}{(r - 1)^{45}}.$$
  For every $r > 1$, $r^2 + 183r - 49 > 135 > 0$, so $\det M(r) > 0$. Thus all $17$ basis elements—in particular $Q_{3,1}, Q_{2,2}, Q_{1,3}, Q_{4,0}, Q_{5,0}, Q_{0,4}, Q_{0,5}$—lie in $\mathfrak{g}$.
  *Inductive step (pure hand):* Setting $n = 0$ in (3.5) and $m = 0$ in (3.6) gives
  $$Q_{m+2, 0} = \frac{1}{m - 1}\bigl([W_1, Q_{m, 0}] + (m - 2)Q_{m+1, 0}\bigr) \quad (m \ge 4),$$
  $$Q_{0, n+2} = \frac{1}{(n - 1)r}\bigl([W_r, Q_{0, n}] + (n - 2)Q_{0, n+1}\bigr) \quad (n \ge 4),$$
  generating every element of $\mathcal{B}_{1, r}$. Hence $\mathcal{I}_{1, r} \subseteq [\mathfrak{g}, \mathfrak{g}]$, proving (3.3).
- **(4c):** Since $Q_{m, 0}(x) = x^2 (x + c)^{-4} \cdot (x + c)^{-(m-4)}\partial_x \in \mathfrak{g}(q, q')$ for all $m \ge 4$, setting $w = (x+c)^{-1}$ and using $x^2 w^4 > 0$ on any compact $K \subset \mathbb{R}_{>0}$, Weierstrass approximation in $\mathbb{R}[w]$ gives $C^r$-density in $\operatorname{Vect}^r(K)$ for all $r \ge 0$. $\blacksquare$

---

## 4. Complete Global Lie Classification Across the $(s, q)$ Generator Surface

On the $(s, q)$ surface, $V_{s,q} = f_{s,q}(x)\partial_x$ with $f_{s,q}(x) = [(1-q) + q x^{-s}]^{-1/s}$ ($s \neq 0$) and $f_{0,q}(x) = x^q$. All points $(s, 0)$ share $V_0 = \partial_x$, and all points $(s, 1)$ share $V_1 = x\partial_x$.

**Theorem 4.1 (Global pairwise Lie classification on the $(s, q)$ surface; `[PROVED]`).**
*Let $V, V'$ be two distinct translation vector fields from $\{V_{s,q} : s \in \mathbb{R},\ q \in [0, 1]\}$. Then $\dim \operatorname{Lie}(V, V') < \infty$ **if and only if** one of the following three exhaustive cases holds:*
1. $\{V, V'\} = \{V_0, V_1\} = \{\partial_x, x\partial_x\}$, *giving $\mathfrak{aff}(1)$ ($\dim = 2$);*
2. $V = V_{-1, q}$ *and* $V' = V_{-1, q'}$ *($q, q' \in [0, 1]$, $q \neq q'$), giving $\mathfrak{aff}(1) = \operatorname{span}\{\partial_x, x\partial_x\}$ ($\dim = 2$);*
3. $\{V, V'\} = \{V_{0, q},\, V_1\} = \{x^q\partial_x,\, x\partial_x\}$ *($q \in [0, 1)$), giving $\operatorname{span}\{x^q\partial_x, x\partial_x\} \cong \mathfrak{aff}(1)$ ($\dim = 2$).*

*Extended $s = 0$ (Box–Cox) slice ($q, q' \in \mathbb{R}$, $q \neq q'$):*
$$\dim \operatorname{Lie}(x^q\partial_x,\, x^{q'}\partial_x) < \infty \iff q = 1 \text{ or } q' = 1 \text{ ($\mathfrak{aff}(1)$)} \quad\text{or}\quad q + q' = 2 \text{ ($\mathfrak{sl}_2(\mathbb{R})$)}.$$
*In particular, for every $a \neq 1$, $\{x^a\partial_x, x\partial_x, x^{2-a}\partial_x\} \cong \mathfrak{sl}_2(\mathbb{R})$ (`GeneratorSurface.boxcox_triple_exponents`; at $a = 0$: addition, multiplication, and parallel sum $(a^{-1}+b^{-1})^{-1}$), and for every $s \notin \{0, -1\}$ (in particular $s = -2$, where $V_{-2,q} = \sqrt{(1-q)+qx^2}\partial_x$, and $s = -1/2$), **no** pair with an interior point $q \in (0, 1)$ closes to a finite-dimensional Lie algebra.*

*Proof.* We first handle the $s = 0$ slice for arbitrary $q, q' \in \mathbb{R}$ ($q \neq q'$), then prove the global classification on $\mathbb{R} \times [0, 1]$ using the ODE criterion (1.2) of Theorem 1.5 and pure real asymptotics.

**Step 1 (Extended $s = 0$ slice).** Set $e_\gamma := x^{\gamma + 1}\partial_x$, so $[e_\gamma, e_\delta] = (\delta - \gamma)e_{\gamma + \delta}$. Let $\alpha = q - 1$, $\beta = q' - 1$ ($\alpha \neq \beta$).
- If $\alpha = 0$ or $\beta = 0$: $[e_0, e_\gamma] = \gamma e_\gamma$ closes on $\mathfrak{aff}(1)$ ($\dim 2$).
- If $\alpha + \beta = 0$ ($\alpha \neq 0$): $[e_\alpha, e_{-\alpha}] = -2\alpha e_0$, $[e_0, e_{\pm\alpha}] = \pm\alpha e_{\pm\alpha}$ closes on $\mathfrak{sl}_2(\mathbb{R})$ ($\dim 3$).
- Otherwise $\alpha, \beta \neq 0$ and $\alpha + \beta \neq 0$. If $\alpha, \beta$ have the same sign (WLOG $\alpha, \beta > 0$), then $e_{\alpha+\beta} = \frac{1}{\beta-\alpha}[e_\alpha, e_\beta] \in \mathfrak{g}$ and inductively $[e_\alpha, e_{n\alpha + \beta}] = ((n-1)\alpha + \beta)e_{(n+1)\alpha + \beta}$ with $(n-1)\alpha + \beta > 0$ for all $n \ge 1$, giving infinitely many distinct exponents. If $\alpha, \beta$ have opposite signs (WLOG $\alpha > 0, \beta < 0, \alpha + \beta > 0$), then $\gamma_1 := \alpha + \beta \in (0, \alpha)$ is positive and distinct from $\alpha$, reducing to the same-sign case on $(e_\alpha, e_{\gamma_1})$. Thus $\dim = \infty$.

**Step 2 (Endpoint $V_0 = \partial_x$ vs. interior $V_{s, q}$, $q \in (0, 1)$).** Here $u = x \in (0, \infty)$ and $f(x) = f_{s,q}(x)$ is strictly positive, strictly increasing, and bounded by $O(x)$ as $x \to \infty$ (no oscillations or exponential growth). Hence (1.2) forces $\mathcal{B} = 0$, i.e., $f(x) = a_0 + a_1 x + a_2 x^2$.
- For $s = 0$: $x^q$ ($q \in (0,1)$) is not a polynomial.
- For $s > 0$: $f_{s,q}(x) \to (1-q)^{-1/s}$ as $x \to \infty$ while $f'_{s,q} > 0$, impossible for a nonconstant polynomial.
- For $s < 0$ (set $r := -s > 0$): $f_{s,q}(x) = [(1-q) + q x^r]^{1/r} \sim q^{1/r}x$ as $x \to \infty$, forcing degree $1$: $(1-q) + q x^r = (a_0 + a_1 x)^r$ with $a_0 = (1-q)^{1/r} > 0$, $a_1 = q^{1/r} > 0$. Evaluating at $x = 1$ gives $1 = (q^{1/r} + (1-q)^{1/r})^r$, i.e. $q^{1/r} + (1-q)^{1/r} = 1$. Since $q, 1-q \in (0, 1)$, $r \mapsto q^{1/r} + (1-q)^{1/r}$ is strictly increasing on $(0, \infty)$ and equals $1$ uniquely at $r = 1$, i.e., $s = -1$.

**Step 3 (Endpoint $V_1 = x\partial_x$ vs. interior $V_{s, q}$, $q \in (0, 1)$).** In $u = \ln x \in \mathbb{R}$, $V_1 = \partial_u$ and $V_{s,q} = g_{s,q}(u)\partial_u$.
- For $s = 0$: $g_{0,q}(u) = e^{(q-1)u}$ gives $\mathfrak{aff}(1)$ (case 3).
- For $s \neq 0$: $g_{s,q}(u) = [(1-q)e^{su} + q]^{-1/s} > 0$ is strictly decreasing in $u$, so (1.2) forces $\mathcal{B} \le 0$.
  - If $s > 0$: $g_{s,q}(u) \to q^{-1/s} > 0$ as $u \to -\infty$ and $g_{s,q}(u) \to 0$ as $u \to +\infty$. No nonconstant polynomial or $B + Ae^{\lambda u} + Ce^{-\lambda u}$ has finite limits at both $\pm\infty$.
  - If $s < 0$ ($r := -s > 0$): $g_{s,q}(u) = [(1-q)e^{-ru} + q]^{1/r} \to q^{1/r}$ as $u \to +\infty$ and $\sim (1-q)^{1/r}e^{-u}$ as $u \to -\infty$. Among solutions of (1.2) with $\mathcal{B} \le 0$, finite limit at $+\infty$ and exponential growth $e^{-u}$ at $-\infty$ force $g_{s,q}(u) = q^{1/r} + (1-q)^{1/r}e^{-u}$. Evaluating at $u = 0$ gives $1 = q^{1/r} + (1-q)^{1/r}$, hence $r = 1$, i.e., $s = -1$.

**Step 4 (Interior $(s, q)$ vs. interior $(s', q')$, $q, q' \in (0, 1)$, $(s, q) \neq (s', q')$).** We first verify that $f_{s,q}(x) \equiv C f_{s',q'}(x)$ on $\mathbb{R}_{>0}$ forces $(s, q) = (s', q')$: evaluating at $x = 1$ gives $C = 1$, then $f'_{s,q}(1) = q$ gives $q = q'$, and $f''_{s,q}(1) = -q(1-q)(s+1)$ gives $s = s'$. Now assume $\dim \operatorname{Lie}(V_{s,q}, V_{s',q'}) < \infty$; in the chart $u = \Phi_{s,q}(x)$, $f(u) = f_{s',q'}(x)/f_{s,q}(x) > 0$ is nonconstant and solves (1.2) on $J = \Phi_{s,q}(\mathbb{R}_{>0})$.
- **Subcase 4a ($s = 0$, $s' \neq 0$):** Here $u = \frac{x^{1-q}}{1-q} \in (0, \infty)$; setting $v = (1-q)u = x^{1-q} > 0$,
  $$f(u) = v^{-\frac{q}{1-q}}\bigl[(1-q') + q' v^{-\frac{s'}{1-q}}\bigr]^{-1/s'}.$$
  Since $f(u) > 0$ is power-law as $v \to \infty$ (no oscillations or exponential growth), (1.2) forces $\mathcal{B} = 0$, so $f$ is a polynomial of degree $\le 2$ in $v$. If $s' > 0$, $f(v) \sim (1-q')^{-1/s'} v^{-q/(1-q)} \to 0$ as $v \to \infty$, impossible for a nonzero polynomial. If $s' < 0$ ($r' = -s' > 0$), $f(v) \sim (1-q')^{1/r'} v^{-q/(1-q)} \to +\infty$ as $v \to 0^+$, impossible for a polynomial.
- **Subcase 4b ($s > 0$, $s' > 0$):** Here $J = \mathbb{R}$ (since $u \sim (1-q)^{1/s}x \to +\infty$ as $x \to \infty$ and $u \sim q^{1/s}\ln x \to -\infty$ as $x \to 0^+$), while $f(u)$ has finite nonzero limits at *both* ends: $f(u) \to (1-q')^{-1/s'}/(1-q)^{-1/s}$ as $u \to +\infty$ and $f(u) \to (q')^{-1/s'}/q^{-1/s}$ as $u \to -\infty$. The only solutions of (1.2) with finite limits at both $\pm\infty$ are constants, contradicting $(s, q) \neq (s', q')$.
- **Subcase 4c ($s > 0$, $s' < 0$, or vice versa):** WLOG $s > 0, s' < 0$ ($r' = -s' > 0$). Again $J = \mathbb{R}$, with $f(u) \sim C_+ u$ (linear!) as $u \to +\infty$ and $f(u) \sim C_- e^{-q^{-1/s} u}$ (exponential!) as $u \to -\infty$ ($C_\pm > 0$). No solution of (1.2) has linear growth at $+\infty$ and exponential growth at $-\infty$.
- **Subcase 4d ($s < 0$, $s' < 0$):** Set $r = -s > 0$, $r' = -s' > 0$. Here $\Phi'_{s,q}(x) \to (1-q)^{-1/r}$ as $x \to 0^+$ and $\sim q^{-1/r}x^{-1}$ as $x \to \infty$, so $J = (u_0, +\infty)$ with $u_0 \in \mathbb{R}$ finite, while $f(u) \to L_+ := (q')^{1/r'}/q^{1/r} \in (0, \infty)$ as $u \to +\infty$. The only nonconstant solutions of (1.2) with a finite limit $L_+$ at $+\infty$ have $\mathcal{B} = -\lambda^2/2 < 0$ and take the form
  $$f(u) = L_+ + C e^{-\lambda u} \qquad (C \neq 0,\ \lambda > 0).$$
  Note $f(u_0) - L_+ = C e^{-\lambda u_0} \neq 0$, and differentiating $\ln|f(x) - L_+| = -\lambda \Phi_{s,q}(x) + \text{const}$ yields
  $$\frac{f'(x)}{f(x) - L_+} = -\lambda\,\Phi'_{s,q}(x) = -\lambda\bigl[(1-q) + q x^r\bigr]^{-1/r} \xrightarrow{x \to 0^+} -\lambda(1-q)^{-1/r} \in \mathbb{R}^\times. \tag{4.1}$$
  On the other hand, expanding $f(x) = \frac{[(1-q') + q' x^{r'}]^{1/r'}}{[(1-q) + q x^r]^{1/r}}$ near $x = 0^+$ gives $f(0) = L_0 := (1-q')^{1/r'}/(1-q)^{1/r} \neq L_+$ and
  $$f'(x) = L_0\left(\frac{q'}{1-q'} x^{r'-1} - \frac{q}{1-q} x^{r-1} + o\bigl(x^{\min(r,r')-1}\bigr)\right).$$
  If $r = r'$, then $\frac{q'}{1-q'} - \frac{q}{1-q} \neq 0$ (since $q \neq q'$), so (4.1) forces $r - 1 = 0$, i.e., $s = s' = -1$ (case 2). If $r \neq r'$, the smaller exponent $\min(r, r') - 1$ has a strictly nonzero coefficient, so (4.1) forces $\min(r, r') = 1$; WLOG $r = 1$ ($s = -1$) and $r' > 1$. Then $u = q^{-1}\ln((1-q)+qx)$, so $e^{-\lambda u} = ((1-q)+qx)^{-\mu}$ with $\mu := \lambda/q > 0$, and
  $$\frac{[(1-q') + q' x^{r'}]^{1/r'}}{(1-q) + qx} = L_+ + C\bigl((1-q) + qx\bigr)^{-\mu} \qquad (\forall x > 0).$$
  Expanding both sides as $x \to +\infty$: since $r' > 1$, the LHS equals $L_+(1 - \frac{1-q}{q} x^{-1} + o(x^{-1}))$, while the RHS equals $L_+ + C q^{-\mu} x^{-\mu}(1 + O(x^{-1}))$. Matching leading powers forces $\mu = 1$ and $C = -L_+(1-q)$, so the RHS simplifies to $L_+ \frac{qx}{(1-q)+qx}$. Clearing the denominator gives $[(1-q') + q' x^{r'}]^{1/r'} = L_+ q x$ for all $x > 0$, contradicting $x \to 0^+$ where LHS $= (1-q')^{1/r'} > 0$ and RHS $= 0$. $\blacksquare$

**Proposition 4.2 (Two constructive supplements on the $(s, q)$ surface; `[PROVED]`).**
1. *(Within-slice singularity blowup for $s \notin \{0, -1\}$)* Change coordinates to $y := x^{-s}$, $\gamma := 1/s$, $c := (1-q)/q$, so $V_{s,q} \propto X := y^{\gamma+1}(y+c)^{-\gamma}\partial_y$. For $0 < q < q' < 1$ ($c > c' > 0$):
   - If $s > 0$ or $s < -1$ (so $\gamma + 1 > 0$), then $X_2 = [X, Y] = \gamma(c'-c)y^{2\gamma+2}(y+c)^{-(\gamma+1)}(y+c')^{-(\gamma+1)}\partial_y$, and $X_{k+1} = [X, X_k]$ has leading singularity $\varepsilon^{-(k-1)(\gamma+1)}$ at $\varepsilon = y + c = 0$ with nonzero coefficient $\gamma - (k-1)(\gamma+1) = -(k-2)(\gamma+1) - 1 \le -1$.
   - If $-1 < s < 0$ (so $\mu := -(\gamma+1) > 0$), then normalizing $\hat X = c^{-(1+\mu)} X$, $\hat Y = (c')^{-(1+\mu)} Y$, the difference $Z_1 = \hat X - \hat Y$ and $Z_{k+1} = [\hat X, Z_k]$ have real singularities $y^{-(k\mu + k - 2)}$ as $y \to 0^+$ with nonzero coefficients $\mu - \beta_1 = 1$ and $\mu - \beta_k = -(k-1)\mu - (k-2) < 0$ ($k \ge 2$).
2. *(Exact Witt algebra of the Kubo–Ando dual pair $(1, q)$ vs. $(-1, 1-q)$)* For every $q \in (0, 1)$, in the coordinate $z := (q + (1-q)x)^{-1}$, we have $V_{-1, 1-q} = -(1-q)z\partial_z$ and $V_{1, q} = -(z^2 - q z^3)\partial_z$. Consequently,
   $$\operatorname{Lie}\bigl(V_{1, q},\, V_{-1, 1-q}\bigr) = \operatorname{span}_{\mathbb{R}}\{z^n\partial_z : n \ge 1\} = z\mathbb{R}[z]\partial_z \cong \mathfrak{W}_{\ge 0}.$$

*Proof of (2).* From $dz/dx = -(1-q)z^2$ and $x = (z^{-1} - q)/(1-q)$, substitution gives $V_{-1,1-q} = -(1-q)z\partial_z$ and $V_{1,q} = -(z^2 - qz^3)\partial_z$. Since $[z\partial_z, z^2 - qz^3] = (z^2 - 2qz^3)\partial_z$ and $q \neq 0$, both $z^2\partial_z$ and $z^3\partial_z$ lie in the algebra; then $[z^2\partial_z, z^k\partial_z] = (k-2)z^{k+1}\partial_z$ generates $z^n\partial_z$ for all $n \ge 1$. $\blacksquare$

---

## 5. Fixed-Rank $\mathfrak{aff}(1)_q \subset \mathfrak{sl}_2(\mathbb{R})_q$, Cross-Rank Obstruction, and Infinitesimal Deformation

### 5.1 The Strip-(1+2) Algebra $\mathfrak{aff}(1)_q$ and Cross-Rank Rigidity

For **every** $C^\omega$ generator $\Phi : X \to I \subseteq \mathbb{R}$, pull back $\mathfrak{sl}_2(\mathbb{R})_u$ along $u = \Phi(x)$:
$$V_\Phi := \frac{1}{\Phi'(x)}\partial_x, \qquad S_\Phi := \frac{\Phi(x)}{\Phi'(x)}\partial_x, \qquad K_\Phi := \frac{\Phi(x)^2}{\Phi'(x)}\partial_x.$$
They satisfy $[V_\Phi, S_\Phi] = V_\Phi$, $[V_\Phi, K_\Phi] = 2S_\Phi$, $[S_\Phi, K_\Phi] = K_\Phi$, generating $\mathfrak{aff}(1)_\Phi := \operatorname{span}\{V_\Phi, S_\Phi\} \subset \mathfrak{sl}_2(\mathbb{R})_\Phi := \operatorname{span}\{V_\Phi, S_\Phi, K_\Phi\}$. For Construction A ($\Phi = \Phi_q$, $q \in [0, 1]$):
- $V_q$ generates Strip-1 translations $x \mapsto A_q(x, \Phi_q^{-1}(t))$;
- $S_q$ generates Strip-2 scalings $x \mapsto M_q(x, e^t)$, vanishing uniquely at the moving identity $x = e_q$;
- At $q = 0$, $S_0 = x\partial_x = V_1$: **the Strip-2 scaling field at rank $1$ coincides with the Strip-1 translation field at rank $2$**.

Even though $\operatorname{Lie}(V_0, V_1) = \mathfrak{aff}(1)_0$ is $2$-dimensional, combining the **full** Strip-(1+2) algebras across *any* two distinct ranks is *always* infinite-dimensional—even for $(q, q') = (0, 1)$ and even on the $s = -1$ slice!

**Theorem 5.1 (Cross-rank $\mathfrak{aff}(1)$ rigidity; `[PROVED]`).**
*Let $\Phi, \Psi : X \to \mathbb{R}$ be $C^\omega$ generators ($\Phi', \Psi' > 0$).*
1. $\dim \operatorname{Lie}\bigl(\mathfrak{aff}(1)_\Phi,\, \mathfrak{aff}(1)_\Psi\bigr) < \infty \iff \Psi(x) = \dfrac{a\Phi(x) + b}{c\Phi(x) + d}$ *for some $a, b, c, d \in \mathbb{R}$ with $ad - bc \neq 0$ (i.e., $k = \Psi \circ \Phi^{-1}$ is a Möbius transformation).*
2. *If $\Phi : X \xrightarrow{\sim} \mathbb{R}$ and $\Psi : X \xrightarrow{\sim} \mathbb{R}$ are global bijections onto $\mathbb{R}$, then*
   $$\dim \operatorname{Lie}\bigl(\mathfrak{aff}(1)_\Phi,\, \mathfrak{aff}(1)_\Psi\bigr) < \infty \iff \Psi = a\Phi + b \quad (a > 0,\ b \in \mathbb{R}) \iff V_\Psi \in \mathbb{R}^\times V_\Phi.$$
3. *In particular, for **every** $0 \le q < q' \le 1$ on Construction A (including $(q, q') = (0, 1)$) and for **every** $0 \le q < q' \le 1$ on the $s = -1$ slice,*
   $$\dim \operatorname{Lie}\bigl(\mathfrak{aff}(1)_q,\, \mathfrak{aff}(1)_{q'}\bigr) = \infty.$$

*Proof.*
- **(1):** ($\Leftarrow$) If $w = k(u) = (au+b)/(cu+d)$ is Möbius, then $k$ induces a Lie algebra automorphism $\mathfrak{sl}_2(\mathbb{R})_u = \mathfrak{sl}_2(\mathbb{R})_w$, so both $\mathfrak{aff}(1)_\Phi$ and $\mathfrak{aff}(1)_\Psi$ lie in the $3$-dimensional algebra $\mathfrak{sl}_2(\mathbb{R})_\Phi$.
  ($\Rightarrow$) Suppose $\mathfrak{g} := \operatorname{Lie}(\mathfrak{aff}(1)_\Phi, \mathfrak{aff}(1)_\Psi)$ is finite-dimensional. By Corollary 1.2 in the chart $u = \Phi(x)$, $\mathfrak{g} \subseteq \mathfrak{sl}_2(\mathbb{R})_u$. Hence both $V_\Psi = P(u)\partial_u$ and $S_\Psi = Q(u)\partial_u$ have polynomial coefficients $P, Q$ of degree $\le 2$, where $P = 1/k'$ and $Q = k/k'$. Thus $k = Q/P$ is a rational function satisfying $k'(u) = 1/P(u)$. A rational function $1/P(u)$ ($\deg P \le 2$) has a rational antiderivative $k$ iff $P$ has no simple roots (else $\int du/P$ involves $\ln$ or $\arctan$), so either $P(u) = c_0$ ($k$ affine) or $P(u) = c_0(u - r)^2$ ($k(u) = -\frac{1}{c_0(u-r)} + d$, Möbius).
- **(2):** If $\Phi(X) = \mathbb{R}$ and $k(u) = (au+b)/(cu+d)$ maps $\mathbb{R}$ bijectively onto $\mathbb{R}$, $k$ can have no finite pole, forcing $c = 0$, hence $\Psi = a'\Phi + b'$.
- **(3):** For Construction A with $(q, q') = (0, 1)$, $\Phi_0(x) = x$ and $\Phi_1(x) = \ln x$ are not Möbius-related; explicitly, $(\operatorname{ad}\partial_x)^{k+2}(x\ln x\,\partial_x) = (-1)^k k!\, x^{-(k+1)}\partial_x$ ($k \ge 0$). For all other Construction A pairs, Theorem 3.2 already gives $\dim \operatorname{Lie}(V_q, V_{q'}) = \infty$. On the $s = -1$ slice, $\Phi_{-1,q}(x) = q^{-1}\ln((1-q)+qx)$ ($q > 0$) and $\Phi_{-1,0}(x) = x$: for $0 \le q < q' \le 1$, $\Phi_{-1,q'} \circ \Phi_{-1,q}^{-1}$ is either logarithmic ($q = 0$) or $u \mapsto \frac{1}{q'}\ln(\alpha e^{qu} + \beta)$ ($q > 0$, non-rational since $q \neq q'$ implies $\beta = 1 - q'/q \neq 0$), never Möbius. $\blacksquare$

### 5.2 Infinitesimal Rank Deformation: Lax Equation $\partial_q V_q = [Z_q, V_q]$

**Proposition 5.2 (Lax-type deformation of translation fields; `[PROVED]`).**
*Let $(\Phi_q)$ be any $C^2$ family of generators on $X$ with generator velocity $u_q := \partial_q \Phi_q$, and define the **conjugating velocity vector field** $Z_q := \frac{u_q}{\Phi_q'}\partial_x$. Then:*
1. $\partial_q V_q = [Z_q, V_q] = \mathcal{L}_{Z_q}(V_q) = -\dfrac{u_q'}{(\Phi_q')^2}\,\partial_x$.
2. *A gauge rescaling $\widetilde\Phi_q = \rho(q)\Phi_q$ shifts $Z_q \mapsto Z_q + \frac{\rho'(q)}{\rho(q)} S_q$ and $\dot V_q \mapsto \dot V_q - \frac{\rho'(q)}{\rho(q)} V_q$.*
3. *For Construction A ($u_q(x) = \ln x - x$, $Z_q = \frac{x(\ln x - x)}{(1-q)x + q}\partial_x$):*
   $$\dot V_q = \partial_q V_q = \frac{x(x - 1)}{\bigl((1-q)x + q\bigr)^2}\,\partial_x,$$
   *and the Lie algebra $\operatorname{Lie}(V_q, \dot V_q)$ has exact behavior:*
   - *At $q = 0$:* $\dot V_0 = (1 - x^{-1})\partial_x$, and $\operatorname{Lie}(V_0, \dot V_0) = \operatorname{span}\{x^{-m}\partial_x : m \ge 0\} \cong \mathfrak{W}_{\ge 1}$ ($\dim = \infty$).
   - *At $q \in (0, 1)$:* in $s = \frac{c_q}{x+c_q}$, $\operatorname{span}\{V_q, \dot V_q\} = \operatorname{span}\{s^2(1-s)\partial_s,\, s^3(1-s)\partial_s\}$, and $(\operatorname{ad} V_q)^k(\dot V_q)$ has a pole of exact order $2k + 2$ at $x = -c_q$ ($\dim = \infty$).
   - *At $q = 1$:* $\dot V_1 = x(x - 1)\partial_x \in \mathfrak{sl}_2(\mathbb{R})_0$, so $\operatorname{Lie}(V_1, \dot V_1) = \operatorname{span}\{x\partial_x, x^2\partial_x\} \cong \mathfrak{aff}(1)$ ($\dim = 2$). However, $\ddot V_1 = 2x(x-1)^2\partial_x \notin \mathfrak{sl}_2(\mathbb{R})_0$: Construction A is tangent to $\mathfrak{sl}_2(\mathbb{R})_0$ to first order at $q = 1$ and leaves it at second order.

*Proof.*
- **(1):** Directly, $\partial_q(1/\Phi_q') = -u_q'/(\Phi_q')^2$, while
  $$[Z_q, V_q] = \left(\frac{u_q}{\Phi_q'}\left(-\frac{\Phi_q''}{(\Phi_q')^2}\right) - \frac{u_q'\Phi_q' - u_q\Phi_q''}{(\Phi_q')^2}\cdot\frac{1}{\Phi_q'}\right)\partial_x = -\frac{u_q'}{(\Phi_q')^2}\partial_x.$$
- **(2):** $\partial_q(\rho\Phi_q)/(\rho\Phi_q') = u_q/\Phi_q' + (\rho'/\rho)(\Phi_q/\Phi_q')$, and $[S_q, V_q] = -V_q$.
- **(3):** For Construction A, $u_q'(x) = \frac{1}{x} - 1 = -\frac{x-1}{x}$, giving $\dot V_q = \frac{x(x-1)}{((1-q)x+q)^2}\partial_x$. At $q = 0$, $\operatorname{span}\{\partial_x, (1-x^{-1})\partial_x\} = \operatorname{span}\{\partial_x, x^{-1}\partial_x\}$ generates $\mathfrak{W}_{\ge 1}$ as in Theorem 3.2(2). At $q \in (0, 1)$, with $s = c_q/(x+c_q)$ and $E_n = s^n(1-s)\partial_s$, we have $-q V_q = E_2$ and $(1-q)^2 \dot V_q = -\frac{1}{c_q}(E_2 - \frac{1}{q}E_3)$, while $\dot V_q$ has a double pole at $x = -c_q$ (numerator $(-c_q)(-c_q-1) > 0$), so the leading-pole formula of Theorem 3.2(4a) yields pole order $2k + 2$ for $(\operatorname{ad} V_q)^k(\dot V_q)$. At $q = 1$, $\dot V_1 = (x^2-x)\partial_x$ and $\ddot V_1 = \left.\partial_q^2\frac{x}{(1-q)x+q}\right|_{q=1}\partial_x = 2x(x-1)^2\partial_x$. $\blacksquare$

---

## 6. Cohomological Reading of Paper 2's No-Go Theorem and the $r = 2$ Kink

Recall from `theorems/no_go.md` §§2–3 that any generator-strip rank curve $H_r$ ($H_r = A^{G_r}$ for $r \le 2$ with $G_2 = \ln$; $H_r = M^{\widetilde G_r}$ for $r \ge 2$ with $\widetilde G_2 = \mathrm{id}$) satisfying Hypothesis (T) has one-sided tangents at $r = 2$:
$$L_u(a, b) = ab\bigl[u(a) + u(b) - u(ab)\bigr], \qquad R_v(a, b) = b\,v(a) - v(ab),$$
and Theorem 1 of `no_go.md` proves that pointwise differentiability at $r = 2$ ($L_u = R_v$ on $X^2$) forces $L_u = R_v \equiv 0$.

We now exhibit the exact Lie/group-cohomological origin of $L_u$, $R_v$, and the $r = 2$ obstruction.

### 6.1 The Two Deformation Complexes at $H_2(a, b) = ab$

1. **Left strip ($r \le 2$) — Symmetric Group $2$-Coboundaries $B^2_{\mathrm{sym}}(G, \mathfrak{g})$:**
   Let $G = (X, \times)$ be the multiplicative Lie group with Lie algebra $\mathfrak{g} = T_1 G = \mathbb{R}\cdot(x\partial_x) \cong \mathbb{R}$ (trivial $G$-module). For any first-order associative deformation $A_\varepsilon(a, b) = ab + \varepsilon\,\omega(a, b) + O(\varepsilon^2)$, dividing the linearized associativity condition $c\,\omega(a,b) + \omega(ab, c) = a\,\omega(b, c) + \omega(a, bc)$ by $abc$ shows that $\widetilde\omega(a, b) := \omega(a, b)/(ab) = (L_{ab})_*^{-1}\omega(a, b)$ is a **group $2$-cocycle** in $Z^2(G, \mathbb{R})$:
   $$(d_{\mathrm{grp}}\widetilde\omega)(a, b, c) := \widetilde\omega(b, c) - \widetilde\omega(ab, c) + \widetilde\omega(a, bc) - \widetilde\omega(a, b) = 0.$$
   For conjugated additions $A^{G_r}$ (trivial deformations by $\varphi_\varepsilon(x) = \exp(G_{2-\varepsilon}(x)) = x(1 - \varepsilon u(x) + O(\varepsilon^2))$), $\widetilde\omega$ is literally the **symmetric group $2$-coboundary**
   $$\widetilde\omega(a, b) = (d_{\mathrm{grp}} u)(a, b) := u(a) + u(b) - u(ab) \in B^2_{\mathrm{sym}}(G, \mathbb{R}),$$
   so $L_u(a, b) = ab\,(d_{\mathrm{grp}} u)(a, b) = (L_{ab})_*(d_{\mathrm{grp}} u(a, b))$. Its kernel is literally the group $1$-cocycle space
   $$\ker(L) = Z^1(G, \mathbb{R}) = \operatorname{Hom}_{\mathrm{grp}}((X, \times), (\mathbb{R}, +)),$$
   which under continuity/measurability reduces to $\mathbb{R}\cdot\ln$ (explaining `no_go.md` Lemma 2.5(2) and why Hamel bases are the exact discontinuous kernel!).

2. **Right strip ($r \ge 2$) — Scaling-Action $1$-Coboundaries $B^1(S, \operatorname{Vect}(X))$:**
   Let $S = (X, \times)$ act on $X$ by scalings $s_b(a) := ba$, inducing the pushforward representation $(s_b)_*(v\partial_x)\big|_x = b\,v(x/b)\partial_x$ on $\operatorname{Vect}(X)$ (or on arbitrary functions $X \to \mathbb{R}$ identified with formal vector fields $v(x)\partial_x$, no regularity needed). For any first-order deformation $M_\varepsilon(a, b) = ba + \varepsilon\,\rho(a, b) + O(\varepsilon^2)$ of the scalar action satisfying $M_\varepsilon(M_\varepsilon(a, b), c) = M_\varepsilon(a, bc)$ and $M_\varepsilon(a, 1) = a$, linearization gives
   $$\rho(a, bc) = c\,\rho(a, b) + \rho(ab, c), \qquad \rho(a, 1) = 0.$$
   Setting $\alpha(b)(x) := \rho(x/b, b)\partial_x$, this is **literally the group $1$-cocycle equation** $\alpha(bc) = (s_c)_*\alpha(b) + \alpha(c)$ in $Z^1(S, \operatorname{Vect}(X))$. For conjugated scalings $M^{\widetilde G_r}$ ($\widetilde G_{2+\varepsilon}(x) = x + \varepsilon v(x) + O(\varepsilon^2)$), we have
   $$R_v(a, b)\,\partial_x\big|_{ab} = \bigl((s_b)_*(v\partial_x) - v\partial_x\bigr)\big|_{ab} = \bigl(d_{\mathrm{act}}(v\partial_x)\bigr)(b)\big|_{ab},$$
   a **group $1$-coboundary** in $B^1(S, \operatorname{Vect}(X))$. Its kernel is unconditionally the $S$-invariant subspace
   $$\ker(R) = H^0(S, \operatorname{Vect}(X)) = \operatorname{Vect}(X)^S = \mathbb{R}\cdot(x\partial_x)$$
   (explaining `no_go.md` Lemma 2.5(1), including why *no* regularity hypothesis is needed on $v$!).

### 6.2 Cohomological Transversality and Why $r = 2$ Kinks While $r = 1$ Does Not

**Theorem 6.1 (Cohomological transversality at $r = 2$; `[PROVED]`).**
*Inside the vector space $\mathcal{F}(X \times X)$ of infinitesimal deformations of $H_2(a, b) = ab$, let $\mathcal{T}_{\mathrm{grp}} := \operatorname{im}(L)$ and $\mathcal{T}_{\mathrm{act}} := \operatorname{im}(R)$. Then*
$$\mathcal{T}_{\mathrm{grp}} \cap \mathcal{T}_{\mathrm{act}} = \{0\}. \tag{6.1}$$

*Proof.* Suppose $T = L_u = R_v \in \mathcal{T}_{\mathrm{grp}} \cap \mathcal{T}_{\mathrm{act}}$.
1. *Unitality of $1$-cocycles kills identity drift:* Every $\alpha \in Z^1(S, \operatorname{Vect}(X))$ satisfies $\alpha(1) = 0$, i.e., $R_v(a, 1) = 0$. Hence $a\,u(1) = L_u(a, 1) = 0$, so $u(1) = 0$ (the group $2$-coboundary $d_{\mathrm{grp}} u$ is normalized).
2. *Abelian symmetry of $G$ kills the orbit at $a = 1$:* Since $L_u(a, b) = L_u(b, a)$, we get $R_v(1, b) = L_u(1, b) = L_u(b, 1) = 0$ for all $b > 0$.
3. *Transitivity of $S$ on $X$ forces $v \in H^0(S, \operatorname{Vect}(X))$:* $0 = R_v(1, b) = b\,v(1) - v(b)$ gives $v(b) = v(1)\,b \in \ker(d_{\mathrm{act}})$, so $T = R_v \equiv 0$. $\blacksquare$

**Structural consequences (`[PROVED]`):**
- **Dual $\mathfrak{aff}(1)$-roles of $H_2$:** Although $V_1 = S_0 = x\partial_x$ at $r = 2$, the left strip deforms $H_2$ as the **abelian translation subgroup** $\mathbb{R} \triangleleft \mathrm{Aff}(1)_1$ (symmetric in $(a,b)$, identity $e_q$ free to drift), whereas the right strip deforms $H_2$ as the **multiplicative scaling subgroup** $\mathbb{R}^\times \subset \mathrm{Aff}(1)_0$ (asymmetric in $(a,b)$, scalar identity $b = 1$ rigidly fixed). Theorem 6.1 shows these two deformation spaces are completely transverse.
- **Why there is NO no-go at $r = 1$ (`ROUND5_FINDINGS.md` §2):** Strip $0 \to 1$ ($\mathrm{LSE}_{\sqrt{2}} \to +$) and Strip $1 \to 2$ ($+ \to \times$) are *both* group-law strips ($A^{\Phi_r}$). At $r = 1$, both one-sided tangents lie in the *same* space $\mathcal{T}_{\mathrm{grp}}^{(+)} = \{u(a)+u(b)-u(a+b)\}$ of additive group $2$-coboundaries, so $\mathcal{T}_{\mathrm{left}} \cap \mathcal{T}_{\mathrm{right}} = \mathcal{T}_{\mathrm{grp}}^{(+)} \neq \{0\}$ and nonzero-velocity $C^1$ (even analytic, as in the continuous Bennett ladder) gluing across $r = 1$ is unobstructed.
- **Degeneracy loci as coboundary zero sets:** For Construction A ($u = v = \ln - \mathrm{id}$), $L_u(a, b) = ab(ab - a - b)$ vanishes precisely on $\mathcal{L}_1$, and $R_v(a, b) = (b-1)\ln a - \ln b$ vanishes precisely on $\mathcal{L}_2^{\mathrm{full}}$. Their coincidence curve $\Gamma = \{L_u = R_v\}$ contains $\mathcal{L}_1 \cap \mathcal{L}_2^{\mathrm{full}} = \{(2, 2)\}$, where both coboundaries vanish simultaneously.

---

## 7. Strip $3 \to 4$: The Julia Vector Field $V_{q, a}$ and the Slot Switch

Fix $q \in (0, 1]$ and a Regime-A base $a \in (e_q, a_+(q))$ (with $a \neq 1$ when $q = 1$, i.e. $a \in (1, e^{1/e})$ or $(e^{-e}, 1)$ at $q = 1$). Set $c := \Phi_q(a) \neq 0$ (for $q \in (0, 1)$, $a > e_q \implies c > 0$; for $q = 1$, $a \in (1, e^{1/e}) \implies c = \ln a > 0$, while $a \in (e^{-e}, 1)$ has $c < 0$ and orientation-reversing $f_{1,a}$, which we exclude by taking $c > 0$, i.e., $a \in (1, e^{1/e})$ at $q = 1$). The Strip-3 step map is
$$f_{q,a}(y) := M_q(a, y) = \Phi_q^{-1}\bigl(c\, y\bigr) \qquad (y > 0),$$
with attracting fixed point $L \in (0, e)$, multiplier $\lambda = f'_{q,a}(L) \in (0, 1)$, immediate basin $J \ni L, 1$, and real-analytic Koenigs linearization $\psi : J \to \psi(J)$ satisfying $\psi \circ f_{q,a} = \lambda\,\psi$, $\psi(L) = 0$, $\psi'(L) = 1$ (`theorems/third_strip.md` §2).

The continuous iteration flow $F_t(y) := \psi^{-1}(\lambda^t \psi(y))$ ($F_1 = f_{q,a}$, $T_q(a, h) = F_h(1)$) is generated on $J$ by the **Julia (Jabotinsky) vector field**
$$V_{q, a} := J_{q,a}(y)\,\partial_y, \qquad J_{q,a}(y) := (\ln\lambda)\,\frac{\psi(y)}{\psi'(y)},$$
which satisfies $(f_{q,a})_* V_{q,a} = V_{q,a}$, i.e. $J_{q,a}(f_{q,a}(y)) = f'_{q,a}(y)\,J_{q,a}(y)$, with $J_{q,a}(L) = 0$ and $J'_{q,a}(L) = \ln\lambda < 0$.

### 7.1 Lie-Theoretic Meaning of the Strip-2 $\to$ Strip-3 Slot Switch

- **Strip 2** holds the second slot fixed ($x \mapsto M_q(x, e^t) = \Phi_q^{-1}(e^t \Phi_q(x))$): the active variable sits **inside $\Phi_q$**, so the map conjugates to linear scaling $u \mapsto e^t u$ in the $\Phi_q$-chart and is the flow of $S_q \in \mathfrak{aff}(1)_q$.
- **Strip 3** holds the first slot fixed ($y \mapsto M_q(a, y) = \Phi_q^{-1}(c\, y)$): the active variable sits **outside $\Phi_q$**. Conjugated into the $\Phi_q$-chart $u = \Phi_q(y)$, the step map becomes
  $$\widetilde f_{q,a}(u) := (\Phi_q \circ f_{q,a} \circ \Phi_q^{-1})(u) = c\,\Phi_q^{-1}(u) = \begin{cases} (\ln a)\,e^u, & q = 1, \\ \frac{c}{\alpha}\,W(\alpha e^{u/q}), & q \in (0, 1). \end{cases} \tag{7.1}$$
  At $q = 0$ ($\Phi_0 = \mathrm{id}$), $\widetilde f_{0,a}(u) = au$ stays linear (inside $\mathrm{Aff}(1)_0$). For **every** $q \in (0, 1]$, $\widetilde f_{q,a}$ is transcendental and leaves $\mathrm{PGL}_2(\mathbb{R})_q$.

### 7.2 Brackets and Infinite-Dimensionality of $\operatorname{Lie}(V_q, V_{q,a})$ and $\operatorname{Lie}(S_q, V_{q,a})$

**Theorem 7.1 (Strip-3 breakout from $\mathfrak{sl}_2(\mathbb{R})_q$; `[PROVED]`).**
*Fix $q \in (0, 1]$ and $a \in (e_q, a_+(q))$ (with $a \in (1, e^{1/e})$ if $q = 1$, so $c = \Phi_q(a) > 0$ and $\lambda \in (0, 1)$). On the immediate basin $J$:*
1. *(Explicit brackets)*
   $$[V_q, V_{q,a}] = \frac{1}{\Phi_q'}\left(J'_{q,a} + \frac{\Phi_q''}{\Phi_q'} J_{q,a}\right)\partial_y, \qquad [S_q, V_{q,a}] = \frac{1}{\Phi_q'}\left(\Phi_q J'_{q,a} - \left(\Phi_q' - \frac{\Phi_q \Phi_q''}{\Phi_q'}\right)J_{q,a}\right)\partial_y.$$
   *At the fixed point $y = L > e_q$, $[V_q, V_{q,a}]|_L = (\ln\lambda)\,V_q|_L \neq 0$ and $[S_q, V_{q,a}]|_L = (\ln\lambda)\,S_q|_L \neq 0$.*
2. *(Complete Lie breakout)* *Neither $V_q$ nor $S_q$ forms a finite-dimensional Lie algebra with $V_{q,a}$:*
   $$\dim \operatorname{Lie}\bigl(V_q,\, V_{q,a}\bigr) = \infty \qquad\text{and}\qquad \dim \operatorname{Lie}\bigl(S_q,\, V_{q,a}\bigr) = \infty.$$
   *A fortiori, $\dim \operatorname{Lie}(\mathfrak{aff}(1)_q, V_{q,a}) = \infty$.*

*Proof.*
- **(1):** Direct expansion of $[f\partial_y, g\partial_y] = (fg' - f'g)\partial_y$ with $f = 1/\Phi_q'$ and $f = \Phi_q/\Phi_q'$; evaluating at $y = L$ uses $J_{q,a}(L) = 0$, $J'_{q,a}(L) = \ln\lambda \neq 0$, and $\Phi_q(L) = c L > 0$.
- **(2a) Proof of $\dim \operatorname{Lie}(V_q, V_{q,a}) = \infty$:** Pass to the $\Phi_q$-chart $u = \Phi_q(y)$ on $\widetilde J := \Phi_q(J)$ (which contains $(-\infty, \Phi_q(L)]$ since $(0, L] \subset J$ by `third_strip.md` Lemma 2.1). There $V_q = \partial_u$ and $V_{q,a} = g(u)\partial_u$, whose time-$1$ flow on $\widetilde J$ is $\widetilde f(u) = c\,\Phi_q^{-1}(u)$. Suppose $\dim \operatorname{Lie}(\partial_u, g(u)\partial_u) < \infty$. By Theorem 1.5, $g'''(u) + 2\mathcal{B} g'(u) = 0$ on $\widetilde J$ for some $\mathcal{B} \in \mathbb{R}$. We rule out all three signs of $\mathcal{B}$:
  - *$\mathcal{B} > 0$ ($\omega = \sqrt{2\mathcal{B}} > 0$):* Then $g(u) = B + A\cos(\omega u) + C\sin(\omega u)$ is $2\pi/\omega$-periodic, so its time-$1$ flow satisfies $\widetilde f(u + 2\pi/\omega) = \widetilde f(u) + 2\pi/\omega$ (whenever defined, hence on $(-\infty, \Phi_q(L)]$), forcing $\widetilde f'(u)$ to be $2\pi/\omega$-periodic. Yet $\widetilde f'(u) = c/\Phi_q'(y)$ equals $(\ln a)e^u$ ($q = 1$) or $\frac{cy}{(1-q)y+q}$ ($q \in (0, 1)$), both strictly increasing in $u$—never periodic.
  - *$\mathcal{B} = 0$:* Then $g(u) = a_0 + a_1 u + a_2 u^2 \in \mathfrak{sl}_2(\mathbb{R})_u$, so its time-$1$ flow $\widetilde f(u) = c\,\Phi_q^{-1}(u)$ is a Möbius transformation of $u$, forcing $\Phi_q(y)$ to be a Möbius transformation of $y$. This is impossible for every $q \in (0, 1]$ because $\Phi_q(y) = (1-q)y + q\ln y$ is transcendental (e.g., $\Phi_q'(y) = (1-q) + q/y$ cannot equal $C/(py+r)^2$).
  - *$\mathcal{B} < 0$ ($\lambda_0 = \sqrt{-2\mathcal{B}} > 0$):* Then $g(u) = B + A e^{\lambda_0 u} + C e^{-\lambda_0 u}$, which in $v = e^{\lambda_0 u}$ lies in $\mathfrak{sl}_2(\mathbb{R})_v$. Hence the time-$1$ flow $\widetilde f$ acts as a Möbius transformation on $v = e^{\lambda_0 u}$:
    $$e^{\lambda_0 \widetilde f(u)} = \frac{p\, e^{\lambda_0 u} + r}{s\, e^{\lambda_0 u} + t} \qquad (pt - rs \neq 0,\ u \in \widetilde J). \tag{7.2}$$
    - At $q = 1$: $\widetilde f(u) = (\ln a) e^u$, so $e^{\lambda_0(\ln a)e^u}$ must equal $(p e^{\lambda_0 u} + r)/(s e^{\lambda_0 u} + t)$ on $(-\infty, \ln L]$, hence on all of $\mathbb{C}$ by analytic continuation—impossible since the LHS has infinite order as $u \to +\infty$ (growth $\exp(\lambda_0(\ln a)e^u)$) while the RHS has finite limit $p/s$ or growth $e^{\lambda_0 u}$.
    - At $q \in (0, 1)$: substitute $u = (1-q)y + q\ln y$ and $\widetilde f(u) = cy$ for $y \in (0, L] \subset J$. Then (7.2) reads
      $$e^{\lambda_0 c y} = \frac{p\, y^{q\lambda_0} e^{(1-q)\lambda_0 y} + r}{s\, y^{q\lambda_0} e^{(1-q)\lambda_0 y} + t}. \tag{7.3}$$
      As $y \to 0^+$, the LHS is $1 + \lambda_0 c y + O(y^2)$ (smooth, nonzero linear term), while on the RHS $y^{q\lambda_0} \to 0$, so the leading nonconstant term is proportional to $y^{q\lambda_0}$ (as $pt - rs \neq 0$, hence $t \neq 0$ since LHS $\to 1$). Matching exponents forces $q\lambda_0 = 1$, i.e., $\lambda_0 = 1/q$ and $(1-q)\lambda_0 = \alpha$. Clearing the denominator in (7.3) gives
      $$s\, y e^{(\alpha + c/q)y} + t\, e^{cy/q} - p\, y e^{\alpha y} - r = 0 \qquad (\forall y \in (0, L]).$$
      Since $\alpha > 0$ and $c/q > 0$, the four functions $\{1,\ e^{cy/q},\ y e^{\alpha y},\ y e^{(\alpha + c/q)y}\}$ are linearly independent on $(0, L]$ (even if $c/q = \alpha$, the factor of $y$ separates $e^{\alpha y}$ from $y e^{\alpha y}$), forcing $s = t = p = r = 0$, contradicting $pt - rs \neq 0$.
- **(2b) Proof of $\dim \operatorname{Lie}(S_q, V_{q,a}) = \infty$:** On the subinterval $J_+ := J \cap (e_q, \infty)$ (which contains $(e_q, L]$ since $e_q < L$), set $w := \ln \Phi_q(y) \in (-\infty, \ln\Phi_q(L)]$. Then $S_q = \partial_w$, and the time-$1$ flow of $V_{q,a}$ in $w$ is
  $$\hat f(w) := \ln\Phi_q\bigl(f_{q,a}(\Phi_q^{-1}(e^w))\bigr) = \ln c + \ln\bigl(\Phi_q^{-1}(e^w)\bigr),$$
  with derivative $\hat f'(w) = \frac{e^w}{y \Phi_q'(y)} = \frac{\Phi_q(y)}{y\Phi_q'(y)}$. Note that for $q = 1$, $\hat f(w) = \ln\ln a + e^w$, whose proof is identical to (2a) at $q = 1$. For $q \in (0, 1)$, as $w \to -\infty$ ($y \to e_q^+$) we have $\hat f'(w) = \frac{\Phi_q(y)}{y\Phi_q'(y)} \to 0$, whereas $\hat f'(\ln\Phi_q(L)) = \lambda > 0$; a nonconstant continuous function on $(-\infty, \ln\Phi_q(L)]$ tending to $0$ at $-\infty$ cannot be periodic, ruling out $\mathcal{B} > 0$.
  - *$\mathcal{B} = 0$:* $\hat f(w) = \frac{Aw + B}{Cw + D}$ would give $y = c^{-1}\exp(\frac{Aw+B}{Cw+D})$. As $w \to -\infty$ ($y \to e_q^+$), this forces $C \neq 0$ and $y - e_q \sim \text{const}/w$, contradicting $e^w = \Phi_q(y) \sim \Phi_q'(e_q)(y - e_q)$ (which makes $y - e_q$ decay exponentially in $w$).
  - *$\mathcal{B} < 0$ ($\lambda_0 > 0$):* $e^{\lambda_0 \hat f(w)} = c^{\lambda_0} y^{\lambda_0}$ must be a Möbius function of $e^{\lambda_0 w} = \Phi_q(y)^{\lambda_0}$:
    $$c^{\lambda_0} y^{\lambda_0} = \frac{p\,\Phi_q(y)^{\lambda_0} + r}{s\,\Phi_q(y)^{\lambda_0} + t} \qquad (pt - rs \neq 0,\ y \in (e_q, L]).$$
    As $y \to e_q^+$, the LHS is $(c e_q)^{\lambda_0}(1 + \frac{\lambda_0}{e_q}(y - e_q) + O((y-e_q)^2))$, while $\Phi_q(y)^{\lambda_0} \sim (\Phi_q'(e_q))^{\lambda_0}(y - e_q)^{\lambda_0}$. Matching leading exponents at $y = e_q$ forces $\lambda_0 = 1$, which makes $\Phi_q(y)$ a Möbius function of $y$—contradiction since $q > 0$. $\blacksquare$

*Remark 7.2 (Universal surface breakout).* The same proof shows that on *any* slice of the $(s, q)$ surface (including $s = -1$, where `Rank5Surface.sm1_conjugation` shows $f_{-1,q,a}$ is conjugate to classical exponential $D e^{c y}$), the Strip-3 map $\widetilde f_{s,q,a}(u) = c\,\Phi_{s,q}^{-1}(u)$ is non-Möbius for all $q \in (0, 1]$, so Strip 3 *universally* leaves $\mathfrak{sl}_2(\mathbb{R})_{s,q}$ and enters infinite-dimensional dynamics.

---

## 8. Lie-Algebraic Structure of the Elliptic Pencil

On the real identity branch $I = (0, 2\omega_1)$ of a smooth real Weierstrass curve $E = \mathbb{C}/\Lambda$ ($\wp'^2 = 4\wp^3 - g_2\wp - g_3$, $\Delta \neq 0$, $e_{\min} := \wp(\omega_1)$), the elliptic pencil (`GROUPS_ELLIPTIC_FINDINGS.md` §2, `paper4/sections/elliptic.tex`) is
$$\Phi_s(u) = (1 - s)u - s\zeta(u), \qquad \Phi_s'(u) = (1 - s) + s\wp(u) = s\bigl(\alpha + \wp(u)\bigr) \quad (\alpha = (1-s)/s),$$
bijective $I \xrightarrow{\sim} \mathbb{R}$ iff $s > 0$ and $\alpha > -e_{\min}$ (with $s = 0$ giving $\Phi_0(u) = u$). Its translation vector field is
$$V_s^{\mathrm{ell}} := \frac{1}{(1-s) + s\wp(u)}\,\partial_u \qquad (V_0^{\mathrm{ell}} = \partial_u).$$

**Theorem 8.1 (Elliptic pencil pairwise Lie-infiniteness; `[PROVED]`).**
1. *For any two parameters $s, s'$,*
   $$[V_s^{\mathrm{ell}}, V_{s'}^{\mathrm{ell}}] = \frac{(s - s')\,\wp'(u)}{\bigl((1-s) + s\wp(u)\bigr)^2 \bigl((1-s') + s'\wp(u)\bigr)^2}\,\partial_u. \tag{8.1}$$
2. *For **every** distinct pair $s \neq s'$ in the bijective region $\{0\} \cup \{s > 0 : (1-s)/s > -e_{\min}\}$,*
   $$\dim \operatorname{Lie}\bigl(V_s^{\mathrm{ell}},\, V_{s'}^{\mathrm{ell}}\bigr) = \infty.$$
   *In contrast to Construction A (which has exactly one finite-dimensional pair, $\mathfrak{g}(0, 1) = \mathfrak{aff}(1)$), the elliptic pencil has **zero** finite-dimensional pairwise Lie algebras.*

*Proof.*
- **(1):** Writing $D_s(u) = (1-s) + s\wp(u)$, we have $D_s' = s\wp'$ and $(1/D_s)' = -s\wp'/D_s^2$, so
  $$[V_s^{\mathrm{ell}}, V_{s'}^{\mathrm{ell}}] = \frac{\wp'(s D_{s'} - s' D_s)}{D_s^2 D_{s'}^2}\,\partial_u = \frac{(s - s')\wp'}{D_s^2 D_{s'}^2}\,\partial_u.$$
- **(2):**
  - *Case $s = 0$, $s' > 0$:* Since $\wp : \mathbb{C}/\Lambda \to \mathbb{P}^1$ is surjective, $D_{s'}(u) = s'(\alpha' + \wp(u))$ vanishes at some $u_0 \in \mathbb{C}/\Lambda$ of order $m \in \{1, 2\}$. Hence $f(u) = 1/D_{s'}(u)$ has a finite pole at $u_0$ in $\mathbb{C}$, so $(\operatorname{ad}\partial_u)^k(V_{s'}^{\mathrm{ell}}) = f^{(k)}(u)\partial_u$ has poles of strictly increasing orders $m + k$ ($k \ge 0$) at $u_0$ (equivalently, $f$ is not entire, violating Theorem 1.5 / Remark 1.6).
  - *Case $s > 0, s' > 0, s \neq s'$:* Pick $u_0 \in \mathbb{C}/\Lambda$ with $\wp(u_0) = -\alpha$ of order $m \in \{1, 2\}$. Since $\alpha \neq \alpha'$, $D_{s'}(u_0) = s'(\alpha' - \alpha) \neq 0$. Setting $\varepsilon := u - u_0$, we have $\wp(u) = -\alpha + c_m\varepsilon^m + O(\varepsilon^{m+1})$ ($c_m \neq 0$), so $\wp'(u) = m c_m \varepsilon^{m-1} + O(\varepsilon^m)$, $V_s^{\mathrm{ell}} = (a_0\varepsilon^{-m} + O(\varepsilon^{-m+1}))\partial_\varepsilon$ ($a_0 \neq 0$), and by (8.1) the bracket $X_2 := [V_s^{\mathrm{ell}}, V_{s'}^{\mathrm{ell}}]$ has a pole at $u_0$ of exact order $p_2 = 2m - (m - 1) = m + 1$. Inductively setting $X_{k+1} := [V_s^{\mathrm{ell}}, X_k]$ and using $[a_0\varepsilon^{-m}\partial_\varepsilon, b\varepsilon^{-p}\partial_\varepsilon] = (m - p)a_0 b\,\varepsilon^{-(p+m+1)}\partial_\varepsilon$, $X_k$ has exact pole order $p_k = (k-1)(m+1)$ at $u_0$ with leading factor $m - p_k = -(k-2)(m+1) - 1 \le -1 < 0$ for all $k \ge 2$. Since $p_k \to \infty$, $\{X_k\}_{k \ge 2}$ are linearly independent. $\blacksquare$

*Structural comparison (split vs. non-split).* Construction A lives in the **split** commutative group $\mathbb{G}_a \times \mathbb{G}_m$, which has two $1$-dimensional algebraic quotients ($q = 0$ and $q = 1$) whose pulled-back differentials $dx$ and $dx/x$ have no zeros on $\mathbb{C}^\times$ and whose dual fields $\partial_x, x\partial_x$ close to $\mathfrak{aff}(1)$. The elliptic pencil lives in the **non-split** universal vector extension $0 \to \mathbb{G}_a \to E^\natural \to E \to 0$, which has only *one* $1$-dimensional algebraic quotient ($s = 0$, $E^\natural \to E$); every $s > 0$ introduces a zero of $\omega_s = (1-s)du + s\wp(u)du$ on $E$, hence a pole of $V_s^{\mathrm{ell}}$ on $\mathbb{C}/\Lambda$, destroying *all* finite-dimensional pairwise Lie closures.

---

## 9. Abelian Ambient Algebras vs. Non-Abelian Carrier Algebras & Structural Audit of Heisenberg/Weyl and Minkowski/Cayley–Klein

### 9.1 The Fundamental Architectural Dichotomy

Two distinct Lie-theoretic structures coexist in this framework and must not be conflated:

| Aspect | Ambient Parameter Algebra | Carrier Symmetry Algebra |
|---|---|---|
| **Objects** | $\operatorname{Lie}(\mathbb{G}_a \times \mathbb{G}_m) \cong \mathbb{R}^2$ (Construction A); $\operatorname{Lie}(E^\natural) \cong H^1_{\mathrm{dR}}(E)^\vee$ (elliptic); $J_{\tau,p}$ (bridge) | $\mathfrak{aff}(1)_q \subset \mathfrak{sl}_2(\mathbb{R})_q \subset \operatorname{Vect}(\mathbb{R}_{>0})$ |
| **Lie type** | **Abelian**, dimension $2$ | **Non-abelian**, dimension $2$ or $3$ (or infinite across ranks) |
| **Linearized object** | Invariant **$1$-forms** $\omega_q = (1-q)dx + q\,dx/x$ ($s = 1$) | Invariant **vector fields** $V_{-1,q} = ((1-q)+qx)\partial_x$ ($s = -1$) |
| **What it preserves** | Linear functional equations (F1), (F2) on the whole degeneracy loci $\mathcal{L}_1, \mathcal{L}_2$ | Finite-dimensional Lie closure ($\mathfrak{aff}(1)_0 \subset \mathfrak{sl}_2(\mathbb{R})_0$) |
| **Algebraic rungs** | $1$-dim algebraic quotients: $2$ for $\mathbb{G}_a\times\mathbb{G}_m$ (split), $1$ for $E^\natural$ (non-split) | Endpoints $q \in \{0, 1\}$ where form-linearity and field-linearity coincide |

The **Degeneracy–Lie Tradeoff** (`GeneratorSurface.form_and_field_linear`, `paper4/sections/surface.tex` Thm. `thm:tradeoff`) is literally the non-compatibility of linearizing in $\Omega^1_{\mathrm{inv}}(\mathbb{G}_a \times \mathbb{G}_m)$ ($s = 1$) and linearizing in $\mathfrak{sl}_2(\mathbb{R})_0 \subset \operatorname{Vect}(\mathbb{R}_{>0})$ ($s = -1$), because the pairing $\omega \mapsto \omega^{-1}$ is nonlinear.

### 9.2 Audit of the Heisenberg / Weyl Thread (`WeylPhase.lean`, `WeylOrdering.lean`)

On the $3$-dimensional Heisenberg group $H_3(\mathbb{R}) = \{I + xE_{12} + yE_{23} + zE_{13}\}$ (nilpotent of step $2$, $N^3 = 0$), the identity-normalized generator $\widetilde\Phi_q(I + N) = (1-q)N + q\ln(I+N) = N - \frac{q}{2}N^2$ induces the coordinate change $\mathrm{coord}_\tau(x, y, z) = (x, y, z - \tau xy)$ with $\tau = q/2$.

- **What is `[PROVED]` and genuinely structural:**
  1. *(Central extension cocycle, `WeylPhase.heis_mul_coord`, `cocycle_identity`, `cocycle_coboundary`, `cocycle_antisymm`, `cocycle_weyl`)* In $\tau$-coordinates, $ab = \widetilde A_q(a, b)\cdot \exp(c_\tau(a,b)E_{13})$ with bilinear $2$-cocycle $c_\tau((x,y),(x',y')) = xy' - \tau(xy' + x'y)$. Varying $q$ changes $c_\tau$ only by a $2$-coboundary, leaving $[c_\tau] \in H^2(\mathbb{R}^2, \mathbb{R})$ and its symplectic antisymmetrization $xy' - x'y$ invariant; $q = 1$ ($\tau = 1/2$) is the unique skew-symmetric representative (Weyl / BCH exponential coordinates).
  2. *(Finite-dimensional & compact obstructions, `WeylPhase.no_finite_ccr`, `comm_law_lower_bound`, `swap_conj_inv`)* Trace kills any finite-dimensional CCR ($[A, B] = cI \implies c = 0$); any commutative transported law misses $ab$ or $ba$ by at least $\frac{1}{2}d(ab, ba)$; and for $\mathrm{SU}(2)$ / quaternions, $H^2(\mathfrak{su}(2), \mathbb{R}) = 0$ (Whitehead's lemma), so no central-phase decomposition exists.
- **What is `[NULL]` (tautological / classical, per `ROUND5_FINDINGS.md` Referee pass):**
  1. *(2-jet collapse)* Because $N^3 = 0$ on $H_3(\mathbb{R})$, $\widetilde\Phi_{s,q}(I + N) = N - \frac{q}{2}N^2$ holds identically for **every** slice $s \in \mathbb{R}$ of the $(s, q)$ surface (since $\Phi'_{s,q}(1) = 1$ and $\Phi''_{s,q}(1) = -q$ for all $s$!). Thus Heisenberg quantization sees *only* the $2$-jet $-q$ and cannot distinguish Construction A from Box–Cox ($s=0$) or $\mathfrak{sl}_2$ ($s=-1$).
  2. *(Inversion flip $q \leftrightarrow 2-q$, `WeylOrdering.coord_inv`, `boxcox_inv`)* Under $x \mapsto 1/x$, *any* normalized generator $\Phi$ with $\Phi(1) = 0, \Phi'(1) = 1, \Phi''(1) = -q$ transforms to $\Psi(x) = -\Phi(1/x)$ with $\Psi'(1) = 1, \Psi''(1) = -(2 - q)$. The $\tau \leftrightarrow 1 - \tau$ adjoint/Fourier correspondence is standard $\tau$-ordering theory (`[CITED-unverified]`: Cohen 1966; Shubin §23; Boggiatto–De Donno–Oliaro 2010).

### 9.3 Audit of the Minkowski and Cayley–Klein Threads (`Minkowski.lean`)

- **Minkowski light-cone reading — `[PROVED]` algebraically, `[NULL]` as independent geometry:**
  On $\Omega^1_{\mathrm{inv}}(\mathbb{G}_a \times \mathbb{G}_m) = \{\alpha\,dx + \beta\,dx/x\}$, the quadratic form $Q(\alpha, \beta) = \alpha\beta$ (`Minkowski.pencil_timelike_iff`, `boost_cosh_invariant`, `velocity_of_rank`, `einstein_odds`) has signature $(1, 1)$ with null lines $+, \times$ and timelike cone $0 < q < 1$. As noted in `ROUND5_FINDINGS.md` §19, this is a relabelling of $\mathbb{P}^1$ with two marked points $\{0, \infty\}$ and its automorphism group $\mathbb{R}_{>0}^\times \cong \mathrm{SO}^+(1, 1)$ (unit rescalings $x \mapsto kx$). Its one genuine operational payoff is **unit-invariance**: $q$ itself carries units under $x \mapsto kx$ ($c_q \mapsto c_q/k$), so the canonical scale-invariant rank metric on $(0, 1)$ is the Hilbert/rapidity metric $|d\ln c_q| = |d\operatorname{logit} q|$.
- **Cayley–Klein deformation $\mathbb{R}[j]/(j^2 + \tau)$ — `[PROVED]` and genuinely structural:**
  Deforming the dual numbers $\mathbb{R}[\varepsilon]/(\varepsilon^2)$ ($\tau = 0$, unit group $\mathbb{G}_a \times \mathbb{G}_m$) to $\mathbb{R}[j]/(j^2 + \tau)$ (`Minkowski.cayley_klein_proj`, `deformed_pencil`) produces the unified pencil of invariant differentials
  $$\omega_{q, \tau} = \left(\frac{1-q}{1+\tau y^2} + \frac{q}{y} - \frac{q\tau y}{1+\tau y^2}\right)dy = \frac{(1-q)y + q}{y(1 + \tau y^2)}\,dy,$$
  keeping the finite zero at $y = -q/(1-q)$ for all $\tau \in \mathbb{R}$, while varying the real form of the ambient $2$-dimensional commutative algebraic group and its count of algebraic quotients (rungs):
  - $\tau = 0$ ($\mathbb{G}_a \times \mathbb{G}_m$): exactly $2$ algebraic rungs ($q \in \{0, 1\}$: $+, \times$).
  - $\tau < 0$ ($\mathbb{G}_m \times \mathbb{G}_m$, split $2$-torus): countable dense set of algebraic rungs ($q \in \mathbb{Q}$, characters $u^m v^n$).
  - $\tau > 0$ ($\mathbb{C}^\times \cong \mathbb{R}_{>0} \times S^1$, non-split torus): no interior real algebraic rungs; the $q = 0$ rung is the compact circle $\mathrm{SO}(2)$ whose homographic law $\frac{y+y'}{1-\tau yy'}$ is the elliptic $\mathfrak{sl}_2$ branch housing zero tetration (Proposition 1.3).

---

## 10. Prior Art & Open Questions

### 10.1 Prior Art Positioning
- **1D Lie classification:** Sophus Lie (1880), *Theorie der Transformationsgruppen I*, Math. Ann. **16**, 441–528 (and Lie–Engel 1888–1893) `[CITED-unverified]`; self-contained proof provided in Theorem 1.1.
- **Rational formal group laws & homographic $\mathfrak{sl}_2$ laws:** R. F. Coleman and F. O. McGuinness (1991), *Rational formal group laws*, Pacific J. Math. **147**(1), 25–27 `[CITED-unverified]`, characterizing $1$-dimensional rational formal group laws in characteristic $0$ as the homographic laws $(x+y+bxy)/(1-cxy)$ (precisely the $\mathfrak{sl}_2$ laws of §1.2).
- **Generalized Jacobians & algebraic quotients:** M. Rosenlicht (1956); J.-P. Serre, *Algebraic Groups and Class Fields* (identifying $\mathbb{G}_a \times \mathbb{G}_m$ as the generalized Jacobian of $(\mathbb{P}^1, [0] + 2[\infty])$) `[CITED-unverified]`.
- **Quasi-arithmetic / deformed-logarithm generators:** J. Aczél (1948, 1966) (representation of continuous associative cancellative operations); Box–Cox (1964) / Tsallis (1988) ($s = 0$ slice); Kaniadakis–Lissia–Scarfone / Borges–Roditi (two-parameter deformed logarithms containing $s = 0$ but not $s = \pm 1$) `[CITED-unverified]`. The complete pairwise Lie-algebra classification across the $(s, q)$ surface (Theorem 4.1), the exact two-pole identification of $\mathfrak{g}(q, q')$ (Theorem 3.2), the cohomological transversality proof of Paper 2's No-Go Theorem (Theorem 6.1), and the Strip-3 Julia breakout theorem (Theorem 7.1) appear to be new to this framework.

### 10.2 Open Questions `[OPEN]`
1. **Pure-hand proof of Theorem 3.2(4b):** Find a short conceptual (determinant-free) proof that $Q_{4,0}, Q_{5,0}, Q_{3,1}, Q_{1,3}, Q_{0,4}, Q_{0,5} \in \mathfrak{g}(q, q')$ for all $0 < q < q' < 1$, replacing the $17 \times 17$ symbolic determinant over $\mathbb{Q}(r)$ in Theorem 3.2(4b).
2. **Exact algebra for the continuous Bennett ladder:** On the continuous Bennett ladder ($\Phi_\nu = \psi_{\sqrt{2}^x, 4} \circ \dots$, analytic in rank $\nu$ with zero-free $1$-forms $\omega_\nu$), classify $\operatorname{Lie}(V_\nu^{\mathrm{Ben}}, V_{\nu'}^{\mathrm{Ben}})$ for $\nu \neq \nu'$—in particular, determine whether $\dim \operatorname{Lie}(V_\nu^{\mathrm{Ben}}, V_{\nu'}^{\mathrm{Ben}}) < \infty$ occurs only at integer pairs $\{\nu, \nu'\} = \{n, n+1\}$ (where it is conjugate to $\mathfrak{aff}(1)$).
3. **Lie classification on the full $3$-parameter beta / Schwarz–Christoffel ambient family (`AmbientFamily.lean`):** Extend Theorem 4.1 from the cusp edge $\beta = 0$ to $\Phi'_{s,\beta,q}(x) = [(1-q) + q x^{-s}]^{1/s - \beta}$, in particular checking whether any of the $13$ CM elliptic rung points (`ROUND5_FINDINGS.md` Round 6) admit nontrivial finite-dimensional Lie pairings.
4. **Kneser-regime Strip $3 \to 4$ breakout:** Theorem 7.1 proves $\dim \operatorname{Lie}(V_q, V_{q,a}) = \dim \operatorname{Lie}(S_q, V_{q,a}) = \infty$ in the attracting Regime A ($e_q < a < a_+(q)$) via the Koenigs Julia field. Extend this directly to the Kneser-regime Julia field ($a > a_+(q)$, where no real fixed point exists) using the Kneser/Paulsen–Cowgill Abel coordinate.
