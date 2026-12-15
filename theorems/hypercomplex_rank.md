# Hypercomplex Ranks and Rotational Inverses over $\mathbb{D}$, $\mathbb{C}$, $\mathbb{H}$, and $\mathbb{O}$

> *Definitions and notation:* [`theorems/DEFINITIONS.md`](DEFINITIONS.md) — this file uses $\mathcal{L}_2 = \mathcal{L}_2^{\mathrm{full}} = \{(a, b) \in X^2 : a^b = ab\}$, the full zero set (both branches and the line $b = 1$).

**Date:** 2026-12-12
**Status:** Self-contained mathematical investigation of hypercomplex rank extensions and rotational inverses across the dual numbers $\mathbb{D} = \mathbb{R}[\varepsilon]/(\varepsilon^2)$, complex numbers $\mathbb{C}$, quaternions $\mathbb{H}$, and octonions $\mathbb{O}$, together with their lifts to the elliptic pencil $(s, u)$ and the $(s, q)$ generator surface.
**Provenance legend** (matching `theorems/DEFINITIONS.md` §1 and `ROUND5_FINDINGS.md`):
- **`[PROVED]`** — proved in full in this file (or a direct reduction to a verified Lean 4 theorem in `lean/Hyperops/Groups/`).
- **`[NUMERICAL]`** — verified numerically in `scratch/verify_hypercomplex_rank.py` (64-bit IEEE floating point, errors $10^{-16}$–$10^{-8}$).
- **`[CITED]`** — standard verified theorem or verified repository result.
- **`[CITED-unverified]`** — attribution to external literature whose full source text was not opened here (never load-bearing for any proof below).
- **`[OPEN]`** — open mathematical question not settled here.
- **`[NULL]`** — mathematically valid, but a coordinate relabelling, trivial $\mathrm{SO}(3)$-revolution of a 2D theory, or restatement of known classical structure rather than a genuinely new hypercomplex phenomenon.

**Sources & Lean cross-references:**
- Lean 4 (`lean/Hyperops/Groups/`): `RankMidpoint.lean`, `HilbertRank.lean`, `Minkowski.lean`, `WeylPhase.lean`
- Manuscript sections: `paper4/sections/calculus.tex` (§5.2–5.3), `paper4/sections/elliptic.tex`, `paper4/sections/surface.tex`, `paper4/sections/lie.tex`
- Project notes & theorem files: `ROUND5_FINDINGS.md` (§§6, 15, 17, 19), `theorems/rank_velocity.md`, `theorems/lie_algebra_structure.md` (§5.2)
- Verification script: `scratch/verify_hypercomplex_rank.py` (all checks passing).

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §1.1 | Dual-rank Construction A ($\mathbb{D} = \mathbb{R}[\varepsilon]/(\varepsilon^2)$) is a global $\mathbb{D}$-module isomorphism onto $(\mathbb{D}, +)$ | `[PROVED]` + `[NUMERICAL]` | For $q_0 \in (0, 1]$, $\Phi_{q_0 + \varepsilon q_1} : \mathbb{D}_{>0} \xrightarrow{\sim} \mathbb{D}$ is a global bijection; $(\mathbb{D}_{>0}, A_{\mathbf{q}})$ is an associative, commutative group $\cong (\mathbb{D}, +)$ with moving dual identity $\mathbf{e}_{\mathbf{q}} = e_{q_0} + \varepsilon q_1 \partial_q e_{q_0}$. |
| §1.2 | Exact dual jet evaluation on Strips 1 & 2 and stationary loci $\mathcal{L}_1, \mathcal{L}_2^{\mathrm{full}}$ | `[PROVED]` + `[NUMERICAL]` | $a[r_0 + \varepsilon r_1]b = a[r_0]b + \varepsilon r_1 \partial_r(a[r_0]b)$; for $r_1 \neq 0$, the dual part vanishes iff $(a, b) \in \mathcal{L}_1$ (Strip 1) or $(a, b) \in \mathcal{L}_2^{\mathrm{full}}$ (Strip 2). |
| §1.3 | Dual-number lift of the elliptic pencil $(s, u)$, the $(s, q)$ surface, and the flat Lax connection | `[PROVED]` + `[NUMERICAL]` | Dual functoriality yields $\partial_q V_{s,q} = [Z^{(q)}, V_{s,q}]$, $\partial_s V_{s,q} = [Z^{(s)}, V_{s,q}]$, exact zero-curvature $\partial_q Z^{(s)} - \partial_s Z^{(q)} + [Z^{(s)}, Z^{(q)}] = 0$, and $\left.\partial_s \ln \Phi'_{s,q}(x)\right|_{s=0} = \frac{1}{2}q(1-q)(\ln x)^2$. |
| §2.1 | Quaternionic $S^3$-twisted medial quasigroups, $S^2$ of half-inverses, and exact $\mathrm{SU}(2)$ Berry holonomy | `[PROVED]` + `[NUMERICAL]` | $\star_\zeta$ ($u + \zeta v$) is medial for all $\zeta \in \mathbb{H}$, associative iff $\zeta \in \{0, 1\}$, commutative iff $\zeta = 1$. Orthogonal half-inverses compose to $\mathbf{n}_1\mathbf{n}_2 = \mathbf{n}_1 \times \mathbf{n}_2 \in S^2$. Around a spherical triangle $\Delta \subset S^2$ of solid angle $\Omega$, the holonomy is **exactly** $H_\Delta = e^{+(\Omega/2)\mathbf{n}_1} \in S^3$ (hemisphere $\Omega = 2\pi$ flips $+ \mapsto -$). |
| §2.2 | Quaternionic Construction A at real rank $q \in (0, 1]$: global diffeomorphism, 4D Jacobian, and Log-Euclidean BCH defect | `[PROVED]` + `[NUMERICAL]` | $\Phi_q : \mathbb{H}_- \xrightarrow{\sim} \mathbb{H} \setminus \Sigma_q^{\mathbb{H}}$ is a global real-analytic diffeomorphism onto the complement of the 3D half-cylinder $\Sigma_q^{\mathbb{H}}$, with $\det D\Phi_q(x) = |\Phi_q'(z)|^2((1-q) + q\frac{\theta}{r\sin\theta})^2 > 0$. At $q = 1$, $A_1^{\mathbb{H}}(a, b) = \exp(\ln a + \ln b) = ab$ iff $ab = ba$. |
| §2.3 | Quaternionic rank $q \in \mathbb{H}$ (Left vs. Right): exact 4D Jacobian, slice-breaking, and universal $2[q]2 = 4$ | `[PROVED]` + `[NUMERICAL]` | Closed-form $\det D\Phi_q^L(x) = \det D\Phi_q^R(x) = R_1^2 + R_2^2 \ge 0$ (always orientation-preserving!). Non-commuting $(q, x)$ mixes $(\mathbf{n}_q, \mathbf{n}_x, \mathbf{n}_q \times \mathbf{n}_x)$ and yields $A_q^L \neq A_q^R$. Because $2, 4 \in Z(\mathbb{H})$, $2[1+q]_L 2 = 2[2+q]_L 2 = 4$ holds locally for **every** $q \in \mathbb{H} \setminus \{4/3\}$. |
| §2.4 | Quaternionic $s = -1$ slice and $\mathrm{PSL}_2(\mathbb{H}) \cong \mathrm{SO}^+(5, 1)$ on $\mathbb{H}\mathbb{P}^1 \cong S^4$ | `[PROVED]` + `[NUMERICAL]` | $\mathrm{Aff}_1(\mathbb{H})$ gives an associative non-commutative $s = -1$ law $a \circ_{t,e}^{\mathbb{H}} b$ preserving $2 \circ 2 = 4$; naive homographic $F_{b,c}(u,v) = (u+v+buv)(1-cuv)^{-1}$ fails associativity for $c \neq 0$ on generic quaternions (repaired by full Möbius conjugation $\theta^{-1}(\theta(u)\theta(v))$); $\mathrm{PSL}_2(\mathbb{H})$ still hits the rank-2 ceiling. |
| §3.1 | Octonions $\mathbb{O}$: Artin threshold, global 8D Jacobian, real-rank Strip-1 associativity, and $S^7$-mediality | `[PROVED]` + `[NUMERICAL]` | Single binary evaluations at real $q$ sit in $\operatorname{Alg}(a,b) \subseteq \mathbb{H}$ (Artin). Real-rank $A_q^{\mathbb{O}}$ remains globally associative & commutative on $\mathbb{O}$ (conjugated to $+$ on $\mathbb{R}^8$). Even $S^7$-twisted $\star_\zeta$ stays medial by left-alternativity, with half-inverse locus $S^6$. |
| §3.2 | Exact activation of octonionic non-associativity: Strip-2 power law, octonionic rank $q \in \mathbb{O}$, and $S^4 \subset S^7$ | `[PROVED]` + `[NUMERICAL]` | Strip-2 power law fails iff $[c, b, a] \neq 0$, with exact $\Phi_q$-defect $((1-q)+q\frac{\theta}{r\sin\theta})[c, b, a]$ (independent of $q$). Exact 8D Jacobian for $q \in \mathbb{O}$ is $(R_1^2 + R_2^2)|(1-q) + \lambda q|^4$. Any equatorial $S^4 \subset S^7$ through $1$ has $\dim \operatorname{Im} = 4 > 3 = \dim \operatorname{Im}\mathbb{H}$, so a.e. triple on $(S^4)^3$ activates $[a, b, c] \neq 0$. |
| §3.3 | Universal octonionic $2[q]2 = 4$ invariance | `[PROVED]` + `[NUMERICAL]` | Because $\mathbb{R} = Z(\mathbb{O}) = N(\mathbb{O})$, $\det D\Phi_q^L(4) = |1 - \frac{3}{4}q|^8 > 0$ for all $q \neq 4/3$, giving $2[1+q]_L 2 = 2[2+q]_L 2 = 4$ locally for **every** $q \in \mathbb{O} \setminus \{4/3\}$. |
| §4 | Honest structural assessment of hypercomplex $(s, u)$ and $(s, q)$ interpolation | `[PROVED]` / `[CITED-unverified]` / `[OPEN]` / `[NULL]` | Complex $(s, u)$ is natural; dual $(s, u)$ is the exact tangent bundle; naive slice-regular quaternionic $\zeta(u)$ on $\mathbb{H}/\Lambda_4$ is **impossible** (axial symmetry vs. discrete 4D lattice, and $\mathcal{D}(u) = -2 \neq 0$ rules out Fueter-regular pencils containing $+$, while $\mathrm{SO}(3)$-revolution of 2D $\zeta$ is `[NULL]`). |

---

## 0. Standing Notation

Throughout this document, $X := \mathbb{R}_{>0} = (0, \infty)$. For real rank $q \in (0, 1)$, Construction A is generated by
$$\Phi_q(x) := (1 - q)x + q\ln x, \qquad \alpha := \frac{1 - q}{q} > 0, \qquad c_q := \frac{q}{1 - q} = \frac{1}{\alpha},$$
with moving identity $e_q := \Phi_q^{-1}(0) = W(\alpha)/\alpha = e^{-W(\alpha)} \in (0, 1)$ ($W = W_0$ principal Lambert branch), endpoint perturbation $u(x) := \partial_q \Phi_q(x) = \ln x - x$, and strip operations
$$a[1 + q]b := A_q(a, b) := \Phi_q^{-1}\bigl(\Phi_q(a) + \Phi_q(b)\bigr), \qquad a[2 + q]b := M_q(a, b) := \Phi_q^{-1}\bigl(b\,\Phi_q(a)\bigr).$$
The degeneracy loci are
$$\mathcal{L}_1 := \{(a, b) \in X^2 : a + b = ab\}, \qquad \mathcal{L}_2 = \mathcal{L}_2^{\mathrm{full}} := \{(a, b) \in X^2 : a^b = ab\}.$$
For any real normed division algebra $\mathbb{A} \in \{\mathbb{R}, \mathbb{C}, \mathbb{H}, \mathbb{O}\}$ of real dimension $d \in \{1, 2, 4, 8\}$, write $x = x_0 + \mathbf{v} \in \mathbb{R} \oplus \operatorname{Im}\mathbb{A}$, conjugate $\bar{x} = x_0 - \mathbf{v}$, norm $|x| = \sqrt{x\bar{x}} = \sqrt{x_0^2 + |\mathbf{v}|^2}$, unit sphere $S^{d-1} = \{x \in \mathbb{A} : |x| = 1\}$, pure imaginary unit sphere $S^{d-2} = \{\mathbf{n} \in \operatorname{Im}\mathbb{A} : |\mathbf{n}| = 1\} = \{\mathbf{n} \in \mathbb{A} : \mathbf{n}^2 = -1\}$ (for $d \ge 2$), and slit domain
$$\mathbb{A}_- := \mathbb{A} \setminus (-\infty, 0].$$
Every $x = x_0 + \mathbf{v} \in \mathbb{A}_-$ has a unique polar decomposition $x = r e^{\theta \mathbf{n}} = r(\cos\theta + \mathbf{n}\sin\theta)$ with $r = |x| > 0$, $\theta = \arccos(x_0/r) \in [0, \pi)$, and $\mathbf{n} = \mathbf{v}/|\mathbf{v}| \in S^{d-2}$ (for $\mathbf{v} \neq 0$). Its **principal logarithm** is the real-analytic map $\ln : \mathbb{A}_- \to \{w_0 + \mathbf{w} \in \mathbb{A} : |\mathbf{w}| < \pi\}$ defined by
$$\ln x := \ln r + \theta\mathbf{n} = \ln|x| + \frac{\arccos(x_0/|x|)}{|\mathbf{v}|}\,\mathbf{v}$$
(extending smoothly to $\mathbf{v} = 0$ via $\lim_{\theta \to 0} \frac{\theta}{r\sin\theta} = \frac{1}{x_0}$), with inverse $\exp(w_0 + \mathbf{w}) = e^{w_0}\bigl(\cos|\mathbf{w}| + \frac{\sin|\mathbf{w}|}{|\mathbf{w}|}\mathbf{w}\bigr)$.

---

## Part I — Dual Numbers $\mathbb{D} = \mathbb{R}[\varepsilon]/(\varepsilon^2)$ in Rank $r$, Elliptic $(s, u)$, and the $(s, q)$ Surface

Let $\mathbb{D} := \mathbb{R}[\varepsilon]/(\varepsilon^2) = \{x_0 + \varepsilon x_1 : x_0, x_1 \in \mathbb{R},\; \varepsilon^2 = 0\}$ be the commutative real algebra of dual numbers, and let $\mathbb{D}_{>0} := \{x_0 + \varepsilon x_1 \in \mathbb{D} : x_0 > 0\}$ be its positive cone (a multiplicative subgroup of $\mathbb{D}^\times$). Every $C^1$ function $f : U \to \mathbb{R}$ ($U \subseteq \mathbb{R}$ open) lifts canonically (via the Weil tangent functor $T$) to $U + \varepsilon\mathbb{R} \subset \mathbb{D}$ by
$$f(x_0 + \varepsilon x_1) := f(x_0) + \varepsilon f'(x_0) x_1.$$
In particular, $\ln(x_0 + \varepsilon x_1) = \ln x_0 + \varepsilon\frac{x_1}{x_0}$ is a group isomorphism $(\mathbb{D}_{>0}, \times) \xrightarrow{\sim} (\mathbb{D}, +)$ (cf. `Minkowski.lean`: `dual_arg_add`).

### 1.1 Dual-Rank Construction A as a Global $\mathbb{D}$-Module Isomorphism

**Theorem 1.1 (Dual-rank bijection and $\mathbb{D}$-module structure; `[PROVED]`, verified `[NUMERICAL]`).**
*Fix a dual rank $\mathbf{q} = q_0 + \varepsilon q_1 \in \mathbb{D}$ with $q_0 \in [0, 1]$ and $q_1 \in \mathbb{R}$, and define $\Phi_{\mathbf{q}} : \mathbb{D}_{>0} \to \mathbb{D}$ by*
$$\Phi_{\mathbf{q}}(\mathbf{x}) := (1 - \mathbf{q})\mathbf{x} + \mathbf{q}\ln\mathbf{x} = \Phi_{q_0}(x_0) + \varepsilon\Bigl(\Phi_{q_0}'(x_0)\,x_1 + q_1\,u(x_0)\Bigr), \tag{1.1}$$
*where $\mathbf{x} = x_0 + \varepsilon x_1 \in \mathbb{D}_{>0}$ and $u(x_0) = \ln x_0 - x_0$.*
1. *(Global diffeomorphism)* *For every $q_0 \in (0, 1]$ and every $q_1 \in \mathbb{R}$, $\Phi_{\mathbf{q}} : \mathbb{D}_{>0} \xrightarrow{\sim} \mathbb{D}$ is a global real-analytic bijection with exact inverse*
   $$\Phi_{\mathbf{q}}^{-1}(y_0 + \varepsilon y_1) = x_0 + \varepsilon\,\frac{y_1 - q_1\,u(x_0)}{\Phi_{q_0}'(x_0)}, \qquad x_0 := \Phi_{q_0}^{-1}(y_0). \tag{1.2}$$
   *(At the boundary $q_0 = 0$, $\Phi_{\varepsilon q_1}$ is a global bijection $\mathbb{D}_{>0} \xrightarrow{\sim} \mathbb{D}_{>0}$ with $\Phi_{\varepsilon q_1}^{-1}(y_0 + \varepsilon y_1) = y_0 + \varepsilon(y_1 - q_1 u(y_0))$.)*
2. *(Group and $\mathbb{D}$-module laws)* *For every $q_0 \in (0, 1]$ and $q_1 \in \mathbb{R}$, define*
   $$A_{\mathbf{q}}(\mathbf{a}, \mathbf{b}) := \Phi_{\mathbf{q}}^{-1}\bigl(\Phi_{\mathbf{q}}(\mathbf{a}) + \Phi_{\mathbf{q}}(\mathbf{b})\bigr) \quad (\mathbf{a}, \mathbf{b} \in \mathbb{D}_{>0}), \qquad M_{\mathbf{q}}(\mathbf{a}, \mathbf{b}) := \Phi_{\mathbf{q}}^{-1}\bigl(\mathbf{b}\,\Phi_{\mathbf{q}}(\mathbf{a})\bigr) \quad (\mathbf{a} \in \mathbb{D}_{>0},\; \mathbf{b} \in \mathbb{D}).$$
   *Then $(\mathbb{D}_{>0}, A_{\mathbf{q}})$ is an **associative, commutative group isomorphic to $(\mathbb{D}, +) \cong (\mathbb{R}^2, +)$**, and $(\mathbb{D}_{>0}, A_{\mathbf{q}}, M_{\mathbf{q}})$ is a **free rank-$1$ $\mathbb{D}$-module** isomorphic to $\mathbb{D}$ via $\Phi_{\mathbf{q}}$.*
3. *(Moving dual identity)* *The neutral element of $(\mathbb{D}_{>0}, A_{\mathbf{q}})$ for $q_0 \in (0, 1)$ is*
   $$\mathbf{e}_{\mathbf{q}} := \Phi_{\mathbf{q}}^{-1}(0) = e_{q_0} - \varepsilon q_1\,\frac{u(e_{q_0})}{\Phi_{q_0}'(e_{q_0})} = e_{q_0} + \varepsilon q_1\,\frac{e_{q_0}^2}{q_0\bigl((1 - q_0)e_{q_0} + q_0\bigr)} = e_{q_0} + \varepsilon q_1\,\partial_q e_{q_0}. \tag{1.3}$$

*Proof.*
(1) Expanding $(1 - q_0 - \varepsilon q_1)(x_0 + \varepsilon x_1) + (q_0 + \varepsilon q_1)(\ln x_0 + \varepsilon x_1/x_0)$ modulo $\varepsilon^2 = 0$ immediately yields (1.1). For $q_0 \in (0, 1]$, $\Phi_{q_0} : \mathbb{R}_{>0} \xrightarrow{\sim} \mathbb{R}$ is a real-analytic bijection with $\Phi_{q_0}'(x_0) = (1 - q_0) + q_0/x_0 > 0$ everywhere. Given $y_0 + \varepsilon y_1 \in \mathbb{D}$, the real part equation $\Phi_{q_0}(x_0) = y_0$ has the unique solution $x_0 = \Phi_{q_0}^{-1}(y_0) > 0$, and the dual part equation $\Phi_{q_0}'(x_0)x_1 + q_1 u(x_0) = y_1$ is linear in $x_1$ with strictly positive leading coefficient $\Phi_{q_0}'(x_0)$, yielding the unique solution (1.2). At $q_0 = 0$, $\Phi_0(x_0) = x_0$ maps $\mathbb{R}_{>0}$ onto itself with $\Phi_0' \equiv 1$, giving a bijection $\mathbb{D}_{>0} \xrightarrow{\sim} \mathbb{D}_{>0}$.

(2) Transporting the additive group $(\mathbb{D}, +)$ and its canonical free rank-$1$ $\mathbb{D}$-module structure back along the bijection $\Phi_{\mathbf{q}} : \mathbb{D}_{>0} \xrightarrow{\sim} \mathbb{D}$ makes $\Phi_{\mathbf{q}}$ an isomorphism of $\mathbb{D}$-modules; hence $A_{\mathbf{q}}$ is associative and commutative, and $M_{\mathbf{q}}$ satisfies all $\mathbb{D}$-module axioms.

(3) Setting $y_0 = y_1 = 0$ in (1.2) gives $x_0 = e_{q_0}$ and $x_1 = -q_1 u(e_{q_0})/\Phi_{q_0}'(e_{q_0})$. From $\Phi_{q_0}(e_{q_0}) = (1-q_0)e_{q_0} + q_0\ln e_{q_0} = 0$, we obtain $\ln e_{q_0} = -\frac{1-q_0}{q_0}e_{q_0}$, so $u(e_{q_0}) = \ln e_{q_0} - e_{q_0} = -e_{q_0}/q_0$. Dividing by $\Phi_{q_0}'(e_{q_0}) = ((1-q_0)e_{q_0} + q_0)/e_{q_0}$ yields (1.3); implicit differentiation of $\Phi_q(e_q) = 0$ confirms $-u(e_q)/\Phi_q'(e_q) = \partial_q e_q$. $\blacksquare$

*(Numerical check in `scratch/verify_hypercomplex_rank.py`: across 25 random dual tuples, inversion error $\le 2.16 \times 10^{-15}$, associativity $\le 1.60 \times 10^{-14}$, commutativity $= 0$, $\mathbb{D}$-module error $\le 7.11 \times 10^{-15}$, and moving dual identity error $= 2.22 \times 10^{-16}$.)*

### 1.2 Exact Dual Jet Evaluation on Strips 1 & 2 and the Stationary Loci

**Theorem 1.2 (Dual-rank jet evaluation and degeneracy-locus characterization; `[PROVED]`, verified `[NUMERICAL]`).**
*Let $q_0 \in (0, 1)$, $q_1 \in \mathbb{R}$, and $a, b \in \mathbb{R}_{>0}$ (embedded in $\mathbb{D}_{>0}$ with zero dual part).*
1. *(Strip 1: $r = 1 + q$)* *With $y_0 := A_{q_0}(a, b)$,*
   $$a[1 + q_0 + \varepsilon q_1]b = A_{q_0 + \varepsilon q_1}(a, b) = y_0 + \varepsilon q_1\,\frac{u(a) + u(b) - u(y_0)}{\Phi_{q_0}'(y_0)} = y_0 + \varepsilon q_1\,\frac{y_0 - (a + b)}{q_0\,\Phi_{q_0}'(y_0)} = A_{q_0}(a, b) + \varepsilon q_1\,\partial_q A_{q_0}(a, b). \tag{1.4}$$
   *For $q_1 \neq 0$, the dual part vanishes if and only if $(a, b) \in \mathcal{L}_1 = \{(a, b) \in X^2 : a + b = ab\}$.*
2. *(Strip 2: $r = 2 + q$)* *For $a \in \mathbb{R}_{>0}$ and $b \in \mathbb{R}$, with $z_0 := M_{q_0}(a, b)$,*
   $$a[2 + q_0 + \varepsilon q_1]b = M_{q_0 + \varepsilon q_1}(a, b) = z_0 + \varepsilon q_1\,\frac{b\,u(a) - u(z_0)}{\Phi_{q_0}'(z_0)} = z_0 + \varepsilon q_1\,\frac{z_0 - ab}{q_0\,\Phi_{q_0}'(z_0)} = M_{q_0}(a, b) + \varepsilon q_1\,\partial_q M_{q_0}(a, b). \tag{1.5}$$
   *For $q_1 \neq 0$, the dual part vanishes if and only if $(a, b) \in \mathcal{L}_2^{\mathrm{full}} = \{(a, b) \in X^2 : a^b = ab\}$ (note that for $b \le 0$, $z_0 > 0 \ge ab$, so the dual part never vanishes).*
3. *(Full dual inputs)* *For general $\mathbf{a} = a_0 + \varepsilon a_1, \mathbf{b} = b_0 + \varepsilon b_1 \in \mathbb{D}_{>0}$,*
   $$A_{q_0 + \varepsilon q_1}(\mathbf{a}, \mathbf{b}) = A_{q_0}(a_0, b_0) + \varepsilon\bigl(\partial_a A_{q_0}\,a_1 + \partial_b A_{q_0}\,b_1 + \partial_q A_{q_0}\,q_1\bigr),$$
   *where $\partial_a A_{q_0} = \Phi_{q_0}'(a_0)/\Phi_{q_0}'(y_0)$ and $\partial_b A_{q_0} = \Phi_{q_0}'(b_0)/\Phi_{q_0}'(y_0)$ (and analogously for $M_{\mathbf{q}}$).*

*Proof.*
(1) From (1.1), $\Phi_{\mathbf{q}}(a) + \Phi_{\mathbf{q}}(b) = (\Phi_{q_0}(a) + \Phi_{q_0}(b)) + \varepsilon q_1(u(a) + u(b))$. Applying (1.2) yields the first equality in (1.4). Since $\Phi_{q_0}(y_0) = \Phi_{q_0}(a) + \Phi_{q_0}(b)$, we have $q_0(\ln y_0 - \ln a - \ln b) = -(1 - q_0)(y_0 - a - b)$, hence
$$u(a) + u(b) - u(y_0) = (y_0 - a - b) - (\ln y_0 - \ln a - \ln b) = \left(1 + \frac{1 - q_0}{q_0}\right)(y_0 - a - b) = \frac{y_0 - (a + b)}{q_0}.$$
Implicit differentiation of $\Phi_q(A_q(a, b)) = \Phi_q(a) + \Phi_q(b)$ gives $\partial_q A_{q_0}(a, b) = (u(a) + u(b) - u(y_0))/\Phi_{q_0}'(y_0)$ (matching `rank_velocity.md` Thm. 1.2). Since $q_0 > 0$ and $\Phi_{q_0}'(y_0) > 0$, the dual part vanishes (for $q_1 \neq 0$) iff $y_0 = a + b$, which by injectivity of $\Phi_{q_0}$ holds iff $\Phi_{q_0}(a + b) = \Phi_{q_0}(a) + \Phi_{q_0}(b)$, i.e. $q_0 \ln(a + b) = q_0 \ln(ab)$, i.e. $a + b = ab \iff (a, b) \in \mathcal{L}_1$.

(2) Similarly, $b\,\Phi_{\mathbf{q}}(a) = b\Phi_{q_0}(a) + \varepsilon q_1 b u(a)$, and applying (1.2) gives the first equality in (1.5). Eliminating $\ln z_0 - b\ln a = -\frac{1-q_0}{q_0}(z_0 - ab)$ from $\Phi_{q_0}(z_0) = b\Phi_{q_0}(a)$ yields $b u(a) - u(z_0) = (z_0 - ab)/q_0$. For $q_1 \neq 0$, the dual part vanishes iff $z_0 = ab > 0$, which requires $b > 0$ and $\Phi_{q_0}(ab) = b\Phi_{q_0}(a)$, i.e. $q_0 \ln(ab) = q_0 b\ln a$, i.e. $ab = a^b \iff (a, b) \in \mathcal{L}_2^{\mathrm{full}}$.

(3) Immediate from (1.1)–(1.2) by linearity of the $\varepsilon$-component. $\blacksquare$

### 1.3 Dual Lift of the Elliptic Pencil $(s, u)$, the $(s, q)$ Surface, and the Flat Lax Connection

We now lift both the elliptic pencil (`paper4/sections/elliptic.tex`) and the $(s, q)$ generator surface (`paper4/sections/surface.tex`) to $\mathbb{D}$, showing how dual-number functoriality directly encodes parameter velocity, stationary sets, and the Lax deformation of `theorems/lie_algebra_structure.md` §5.2.

**Proposition 1.3 (Dual-number lift of the elliptic pencil; `[PROVED]`, verified `[NUMERICAL]`).**
*Let $\Lambda \subset \mathbb{C}$ be a real-conjugate-invariant lattice with real identity branch $I = (0, 2\omega_1)$, $e_{\min} = \wp(\omega_1)$, and elliptic pencil $\Phi_s^{\mathrm{ell}}(u) = (1 - s)u - s\zeta(u)$ with $D_s(u) := (\Phi_s^{\mathrm{ell}})'(u) = (1 - s) + s\wp(u)$. For any dual parameter $\mathbf{s} = s_0 + \varepsilon s_1$ with $s_0 > 0$ and $(1 - s_0)/s_0 > -e_{\min}$, and any dual coordinate $\mathbf{u} = u_0 + \varepsilon u_1 \in I + \varepsilon\mathbb{R}$:*
1. $\Phi_{\mathbf{s}}^{\mathrm{ell}}(\mathbf{u}) = \Phi_{s_0}^{\mathrm{ell}}(u_0) + \varepsilon\Bigl(D_{s_0}(u_0)\,u_1 - s_1\bigl(u_0 + \zeta(u_0)\bigr)\Bigr)$ *is a global real-analytic bijection $I + \varepsilon\mathbb{R} \xrightarrow{\sim} \mathbb{D}$ with inverse*
   $$(\Phi_{\mathbf{s}}^{\mathrm{ell}})^{-1}(y_0 + \varepsilon y_1) = u_0 + \varepsilon\,\frac{y_1 + s_1(u_0 + \zeta(u_0))}{D_{s_0}(u_0)}, \qquad u_0 := (\Phi_{s_0}^{\mathrm{ell}})^{-1}(y_0).$$
2. *The induced dual elliptic laws $(I + \varepsilon\mathbb{R}, A_{\mathbf{s}}^{\mathrm{ell}}, M_{\mathbf{s}}^{\mathrm{ell}})$ form a free rank-$1$ $\mathbb{D}$-module isomorphic to $\mathbb{D}$. On real inputs $a, b \in I$ and $t \in \mathbb{R}$,*
   $$A_{s_0 + \varepsilon s_1}^{\mathrm{ell}}(a, b) = A_{s_0}^{\mathrm{ell}}(a, b) + \varepsilon s_1\,\frac{A_{s_0}^{\mathrm{ell}}(a, b) - (a + b)}{s_0\,D_{s_0}(A_{s_0}^{\mathrm{ell}}(a, b))}, \qquad M_{s_0 + \varepsilon s_1}^{\mathrm{ell}}(a, t) = M_{s_0}^{\mathrm{ell}}(a, t) + \varepsilon s_1\,\frac{M_{s_0}^{\mathrm{ell}}(a, t) - ta}{s_0\,D_{s_0}(M_{s_0}^{\mathrm{ell}}(a, t))}. \tag{1.6}$$
   *For $s_1 \neq 0$, the dual parts vanish (for $a + b \in I$, resp. $ta \in I$) if and only if $(a, b) \in \mathcal{L}_1^{\mathrm{ell}}$ (horizontal chord $\wp'(a) = \wp'(b)$ or inflection $\wp''(a) = 0$), resp. $(a, t) \in \mathcal{L}_2^{\mathrm{ell}}$ ($\zeta(ta) = t\zeta(a)$).*

*Proof.* Since $D_{s_0}(u_0) > 0$ on $I$ (`paper4/sections/elliptic.tex` Prop. `prop:ell-bijection`), the dual lift is globally invertible by the same linear dual-part inversion as Theorem 1.1. Writing $y_0 = A_{s_0}^{\mathrm{ell}}(a, b)$, we have $\Phi_{\mathbf{s}}^{\mathrm{ell}}(a) + \Phi_{\mathbf{s}}^{\mathrm{ell}}(b) = \Phi_{s_0}^{\mathrm{ell}}(y_0) - \varepsilon s_1(a + b + \zeta(a) + \zeta(b))$. Applying $(\Phi_{\mathbf{s}}^{\mathrm{ell}})^{-1}$ gives dual part $s_1\bigl((y_0 - a - b) + (\zeta(y_0) - \zeta(a) - \zeta(b))\bigr)/D_{s_0}(y_0)$. Substituting $s_0(\zeta(y_0) - \zeta(a) - \zeta(b)) = (1 - s_0)(y_0 - a - b)$ (from $\Phi_{s_0}^{\mathrm{ell}}(y_0) = \Phi_{s_0}^{\mathrm{ell}}(a) + \Phi_{s_0}^{\mathrm{ell}}(b)$) collapses the numerator to $(y_0 - a - b)/s_0$, proving (1.6) (and identically for $M_{\mathbf{s}}^{\mathrm{ell}}$). Characterization of the vanishing loci follows from `paper4/sections/elliptic.tex` Prop. `prop:ell-pencil` and Thm. `thm:ell-loci`. $\blacksquare$

**Theorem 1.4 (Dual lift of the $(s, q)$ surface and flat Lax connection; `[PROVED]`, verified `[NUMERICAL]`).**
*Let $\Phi_{s, q}(x) := \int_1^x \Phi'_{s,q}(t)\,dt + C(s, q)$ be a smooth gauge choice of the $(s, q)$ generator surface (`paper4/sections/surface.tex` Def. `def:surface`), where $\Phi'_{s,q}(x) = [(1 - q) + q x^{-s}]^{1/s}$ for $s \neq 0$ and $\Phi'_{0,q}(x) = x^{-q}$, with $A(s, q, x) := (1 - q) + q x^{-s}$ and $W_{s,q}(x) := \frac{q x^{-s}}{A(s,q,x)}$.*
1. *(Exact dual derivative of $\ln \Phi'_{s,q}$)* *For dual parameters $\mathbf{s} = s_0 + \varepsilon s_1$, $\mathbf{q} = q_0 + \varepsilon q_1$ ($q_0 \in (0, 1)$) and $\mathbf{x} = x_0 + \varepsilon x_1 \in \mathbb{D}_{>0}$,*
   $$\ln\Phi'_{\mathbf{s},\mathbf{q}}(\mathbf{x}) = \ln\Phi'_{s_0,q_0}(x_0) + \varepsilon\Bigl(-\frac{W_{s_0,q_0}(x_0)}{x_0}\,x_1 + \partial_q\ln\Phi'_{s_0,q_0}(x_0)\,q_1 + \partial_s\ln\Phi'_{s_0,q_0}(x_0)\,s_1\Bigr), \tag{1.7}$$
   *where for $s \neq 0$,*
   $$\partial_q\ln\Phi'_{s,q}(x) = \frac{x^{-s} - 1}{s\,A(s, q, x)}, \qquad \partial_s\ln\Phi'_{s,q}(x) = -\frac{\ln A(s, q, x) + s\,W_{s,q}(x)\,\ln x}{s^2}, \tag{1.8}$$
   *extending smoothly across the self-dual Box–Cox slice $s = 0$ with exact limits*
   $$\left.\partial_q\ln\Phi'_{s,q}(x)\right|_{s=0} = -\ln x, \qquad \left.\partial_s\ln\Phi'_{s,q}(x)\right|_{s=0} = +\frac{1}{2}\,q(1 - q)\,(\ln x)^2. \tag{1.9}$$
2. *(Dual functoriality = Lax equation)* *For any $C^2$ family of generators $\Phi_\lambda$ with $\lambda = \lambda_0 + \varepsilon \lambda_1 \in \mathbb{D}$, define the infinitesimal dual diffeomorphism $\psi_\varepsilon := \Phi_{\lambda_0}^{-1} \circ \Phi_{\lambda_0 + \varepsilon\lambda_1} : \mathbb{D}_{>0} \to \mathbb{D}_{>0}$. Then*
   $$\psi_\varepsilon(x) = x + \varepsilon\lambda_1\,\frac{\partial_\lambda\Phi_{\lambda_0}(x)}{\Phi_{\lambda_0}'(x)} = (\mathrm{id} + \varepsilon\lambda_1 Z_{\lambda_0})(x), \qquad Z_{\lambda_0} := \frac{\partial_\lambda\Phi_{\lambda_0}}{\Phi_{\lambda_0}'}\,\partial_x,$$
   *and pushing forward $\partial_y$ along $\Phi_{\lambda_0 + \varepsilon\lambda_1}^{-1} = \psi_\varepsilon^{-1} \circ \Phi_{\lambda_0}^{-1}$ immediately gives*
   $$V_{\lambda_0 + \varepsilon\lambda_1} = (\psi_\varepsilon^{-1})_* V_{\lambda_0} = V_{\lambda_0} + \varepsilon\lambda_1\,[Z_{\lambda_0}, V_{\lambda_0}] \implies \partial_\lambda V_\lambda = [Z_\lambda, V_\lambda]. \tag{1.10}$$
3. *(Two-parameter zero-curvature system on the $(s, q)$ surface)* *Applying (1.10) along $\mathbf{s} = s_0 + \varepsilon s_1$ and $\mathbf{q} = q_0 + \varepsilon q_1$ with $Z^{(s)}_{s,q} := \frac{\partial_s\Phi_{s,q}}{\Phi'_{s,q}}\partial_x$ and $Z^{(q)}_{s,q} := \frac{\partial_q\Phi_{s,q}}{\Phi'_{s,q}}\partial_x$ gives the compatible Lax system*
   $$\partial_s V_{s,q} = \bigl[Z^{(s)}_{s,q},\, V_{s,q}\bigr], \qquad \partial_q V_{s,q} = \bigl[Z^{(q)}_{s,q},\, V_{s,q}\bigr], \qquad \partial_q Z^{(s)}_{s,q} - \partial_s Z^{(q)}_{s,q} + \bigl[Z^{(s)}_{s,q},\, Z^{(q)}_{s,q}\bigr] = 0. \tag{1.11}$$

*Proof.*
(1) Differentiating $\ln\Phi'_{s,q}(x) = \frac{1}{s}\ln((1-q) + q x^{-s})$ in $x, q, s$ gives (1.7)–(1.8) directly. For the $s \to 0$ limit (1.9), note that $\ln((1-q) + q e^{-s\ln x})$ is the cumulant generating function of a $\mathrm{Bernoulli}(q)$ variable evaluated at $t = -s\ln x$:
$$\ln A(s, q, x) = q(-s\ln x) + \frac{1}{2}q(1-q)(-s\ln x)^2 + O(s^3) = -qs\ln x + \frac{1}{2}q(1-q)s^2(\ln x)^2 + O(s^3).$$
Dividing by $s$ yields $\ln\Phi'_{s,q}(x) = -q\ln x + \frac{1}{2}q(1-q)s(\ln x)^2 + O(s^2)$, whose $q$- and $s$-derivatives at $s = 0$ are $-\ln x$ and $+\frac{1}{2}q(1-q)(\ln x)^2$.

(2) In $\mathbb{D}$, $\Phi_{\lambda_0 + \varepsilon\lambda_1}(x) = \Phi_{\lambda_0}(x) + \varepsilon\lambda_1 \partial_\lambda\Phi_{\lambda_0}(x)$, so $\psi_\varepsilon(x) = \Phi_{\lambda_0}^{-1}(\Phi_{\lambda_0}(x) + \varepsilon\lambda_1 \partial_\lambda\Phi_{\lambda_0}(x)) = x + \varepsilon\lambda_1 Z_{\lambda_0}(x)$ with inverse $\psi_\varepsilon^{-1}(y) = y - \varepsilon\lambda_1 Z_{\lambda_0}(y)$. For any $V = v(x)\partial_x$, the pushforward under $\psi_\varepsilon^{-1}$ at $y$ is
$$(\psi_\varepsilon^{-1})_*(v\partial_x)\big|_y = v(\psi_\varepsilon(y))\cdot(\psi_\varepsilon^{-1})'(\psi_\varepsilon(y))\,\partial_y = \bigl(v(y) + \varepsilon\lambda_1 Z_{\lambda_0}(y) v'(y)\bigr)\bigl(1 - \varepsilon\lambda_1 Z_{\lambda_0}'(y)\bigr)\partial_y = \bigl(v + \varepsilon\lambda_1(Z_{\lambda_0} v' - Z_{\lambda_0}' v)\bigr)\partial_y = V + \varepsilon\lambda_1 [Z_{\lambda_0}, V].$$
Taking $V = V_{\lambda_0} = (\Phi_{\lambda_0}^{-1})_*\partial_y$ gives $V_{\lambda_0 + \varepsilon\lambda_1} = V_{\lambda_0} + \varepsilon\lambda_1 [Z_{\lambda_0}, V_{\lambda_0}]$, proving (1.10).

(3) Write $u_s := \partial_s\Phi_{s,q}$, $u_q := \partial_q\Phi_{s,q}$, $\Phi' := \partial_x\Phi_{s,q}$. By equality of mixed partials $u_{sq} = u_{qs}$,
$$\partial_q\!\left(\frac{u_s}{\Phi'}\right) - \partial_s\!\left(\frac{u_q}{\Phi'}\right) = \frac{u_{sq}\Phi' - u_s u_q' - u_{qs}\Phi' + u_q u_s'}{(\Phi')^2} = \frac{u_q u_s' - u_s u_q'}{(\Phi')^2}.$$
Meanwhile,
$$\bigl[Z^{(s)}, Z^{(q)}\bigr] = \left[\frac{u_s}{\Phi'}\partial_x,\; \frac{u_q}{\Phi'}\partial_x\right] = \left(\frac{u_s}{\Phi'}\frac{u_q'\Phi' - u_q\Phi''}{(\Phi')^2} - \frac{u_q}{\Phi'}\frac{u_s'\Phi' - u_s\Phi''}{(\Phi')^2}\right)\partial_x = \frac{u_s u_q' - u_q u_s'}{(\Phi')^2}\partial_x.$$
The $\Phi''$ terms cancel identically, yielding $\partial_q Z^{(s)} - \partial_s Z^{(q)} + [Z^{(s)}, Z^{(q)}] = 0$. $\blacksquare$

---

## Part II — Quaternionic Twists ($S^3 \cong \mathrm{SU}(2)$), Non-Abelian Half-Inverses, and Coupled Quaternionic Construction A

Let $\mathbb{H} = \{x_0 + x_1\mathbf{i} + x_2\mathbf{j} + x_3\mathbf{k} : x_\mu \in \mathbb{R}\}$ be Hamilton's quaternions with $S^3 = \{\zeta \in \mathbb{H} : |\zeta| = 1\} \cong \mathrm{SU}(2)$ and pure imaginary unit 2-sphere $S^2 = \{\mathbf{n} \in \operatorname{Im}\mathbb{H} : |\mathbf{n}| = 1\} = \{\mathbf{n} \in \mathbb{H} : \mathbf{n}^2 = -1\}$. For $x = x_0 + \mathbf{u}$ and $y = y_0 + \mathbf{v}$, multiplication is $xy = (x_0 y_0 - \mathbf{u}\cdot\mathbf{v}) + (x_0\mathbf{v} + y_0\mathbf{u} + \mathbf{u}\times\mathbf{v})$.

### 2.1 $S^3$-Twisted Medial Quasigroups, the $S^2$ of Half-Inverses, and Exact $\mathrm{SU}(2)$ Berry Holonomy

In `RankMidpoint.lean` (`paper4/sections/calculus.tex` Prop. `prop:twist-quasigroup`), the absence of a continuous real half-inverse ($g \circ g = -\mathrm{id}$) is resolved over $\mathbb{C}$ by the $U(1)$-twisted law $u \star_\zeta v = u + \zeta v$ ($\zeta = e^{i\pi t}$), which has two half-inverses $\zeta = \pm i$. Lifting from $S^1 \subset \mathbb{C}$ to $S^3 \subset \mathbb{H}$ replaces the abelian circle with the non-abelian group $\mathrm{SU}(2)$.

**Theorem 2.1 (Quaternionic $S^3$-twisted medial quasigroups and $S^2$ of half-inverses; `[PROVED]`, verified `[NUMERICAL]`).**
*For any fixed $\zeta \in \mathbb{H}$, define the left-twisted operation $u \star_\zeta v := u + \zeta v$ on $\mathbb{H}$.*
1. *(Mediality without commutativity)* *For every fixed $\zeta \in \mathbb{H}$ and all $u, v, w, z \in \mathbb{H}$, $\star_\zeta$ is **medial (entropic)**:*
   $$(u \star_\zeta v) \star_\zeta (w \star_\zeta z) = (u \star_\zeta w) \star_\zeta (v \star_\zeta z). \tag{2.1}$$
   *For every $\zeta \in \mathbb{H}^\times$ (in particular every $\zeta \in S^3$), $(\mathbb{H}, \star_\zeta)$ is a medial quasigroup.*
2. *(Associativity and commutativity)* *$\star_\zeta$ is associative if and only if $\zeta \in \{0, 1\}$, and commutative if and only if $\zeta = 1$. On $S^3$, both hold solely at $\zeta = 1$.*
3. *(2-sphere of half-inverses)* *Let $T_\zeta(v) := \zeta v$ be the second-slot twist operator. Then $T_\zeta^2 = -\mathrm{id}_{\mathbb{H}}$ (a half-inverse of negation $T_{-1}(v) = -v$) if and only if $\zeta \in S^2 = \{\mathbf{n} \in \operatorname{Im}\mathbb{H} : |\mathbf{n}| = 1\}$. Every $\mathbf{n} \in S^2$ defines a geodesic path $\zeta_{\mathbf{n}}(t) := e^{\mathbf{n}\pi t} = \cos(\pi t) + \mathbf{n}\sin(\pi t) \in S^3$ from $+1$ ($t=0$) through the half-inverse $\mathbf{n}$ ($t = \frac{1}{2}$) to $-1$ ($t=1$), and for real generator values $\sigma, \tau \in \mathbb{R}$, $\sigma + \mathbf{n}(-\tau) = \overline{\sigma + \mathbf{n}\tau}$.*
4. *(Non-abelian composition of half-inverses)* *For any $\mathbf{n}_1, \mathbf{n}_2 \in S^2$ with $\cos\theta = \mathbf{n}_1 \cdot \mathbf{n}_2$,*
   $$T_{\mathbf{n}_1} \circ T_{\mathbf{n}_2} = T_{\mathbf{n}_1 \mathbf{n}_2}, \qquad \mathbf{n}_1\mathbf{n}_2 = -\cos\theta + \mathbf{n}_1 \times \mathbf{n}_2.$$
   *In particular, if $\mathbf{n}_1 \perp \mathbf{n}_2$, then $\mathbf{n}_1\mathbf{n}_2 = \mathbf{n}_1 \times \mathbf{n}_2 \in S^2$ is **another half-inverse**, NOT full inversion $-1$! Composition of two half-inverses yields $-1$ iff $\mathbf{n}_1 = \mathbf{n}_2$, and yields $+1$ iff $\mathbf{n}_1 = -\mathbf{n}_2$.*

*Proof.*
(1) Using only additive commutativity, left-distributivity, and $\zeta(\zeta z) = \zeta^2 z$ (never commuting $\zeta$ past $u, v, w, z$):
$$(u \star_\zeta v) \star_\zeta (w \star_\zeta z) = (u + \zeta v) + \zeta(w + \zeta z) = u + \zeta v + \zeta w + \zeta^2 z = (u + \zeta w) + \zeta(v + \zeta z) = (u \star_\zeta w) \star_\zeta (v \star_\zeta z).$$
For $\zeta \neq 0$, $u \star_\zeta v = c$ solves uniquely for $u = c - \zeta v$ and $v = \zeta^{-1}(c - u)$, giving a quasigroup.

(2) $(u \star_\zeta v) \star_\zeta w - u \star_\zeta (v \star_\zeta w) = (\zeta - \zeta^2)w$, which vanishes for all $w \in \mathbb{H}$ iff $\zeta^2 = \zeta$. Since $\mathbb{H}$ is a division ring, $\zeta(\zeta - 1) = 0 \iff \zeta \in \{0, 1\}$. Commutativity at $(u, v) = (1, 0)$ gives $1 = \zeta$, and conversely $\zeta = 1$ gives $+$.

(3)–(4) $T_\zeta^2(v) = \zeta^2 v = -v$ for all $v$ iff $\zeta^2 = -1$. Writing $\zeta = \zeta_0 + \mathbf{v}$, $\zeta^2 = (\zeta_0^2 - |\mathbf{v}|^2) + 2\zeta_0\mathbf{v} = -1 \iff \zeta_0 = 0$ and $|\mathbf{v}| = 1$, i.e. $\zeta \in S^2$. For $\mathbf{n}_1, \mathbf{n}_2 \in S^2$, $\mathbf{n}_1\mathbf{n}_2 = -\mathbf{n}_1\cdot\mathbf{n}_2 + \mathbf{n}_1\times\mathbf{n}_2$, which lies in $S^2$ whenever $\mathbf{n}_1 \cdot \mathbf{n}_2 = 0$, equals $-1$ iff $\mathbf{n}_1 \cdot \mathbf{n}_2 = 1$ ($\mathbf{n}_1 = \mathbf{n}_2$), and equals $+1$ iff $\mathbf{n}_1 = -\mathbf{n}_2$. $\blacksquare$

**Theorem 2.2 (Exact $\mathrm{SU}(2)$ Berry / spherical-triangle holonomy on $S^2$; `[PROVED]`, verified `[NUMERICAL]`).**
*Let $(\mathbf{n}_1, \mathbf{n}_2, \mathbf{n}_3)$ be any spherical triangle on $S^2$ with no antipodal adjacent vertices ($\mathbf{n}_a \cdot \mathbf{n}_b > -1$) and oriented solid angle $\Omega \in (-2\pi, 2\pi)$. For each edge $\mathbf{n}_a \to \mathbf{n}_b$ of geodesic length $\theta_{ab} = \arccos(\mathbf{n}_a \cdot \mathbf{n}_b) \in [0, \pi)$, let*
$$g_{a \to b} := \exp\!\left(\frac{\theta_{ab}}{2}\frac{\mathbf{n}_a \times \mathbf{n}_b}{|\mathbf{n}_a \times \mathbf{n}_b|}\right) = \frac{1 - \mathbf{n}_b\mathbf{n}_a}{\sqrt{2(1 + \mathbf{n}_a \cdot \mathbf{n}_b)}} \in S^3 \tag{2.2}$$
*be the unique minimal geodesic $\mathrm{SU}(2)$ transport satisfying $g_{a \to b}\,\mathbf{n}_a\,g_{a \to b}^{-1} = \mathbf{n}_b$. Then the holonomy around the closed triangle $\mathbf{n}_1 \to \mathbf{n}_2 \to \mathbf{n}_3 \to \mathbf{n}_1$ satisfies the **exact algebraic identity***
$$(1 - \mathbf{n}_1\mathbf{n}_3)(1 - \mathbf{n}_3\mathbf{n}_2)(1 - \mathbf{n}_2\mathbf{n}_1) = 2\Bigl(1 + \mathbf{n}_1\cdot\mathbf{n}_2 + \mathbf{n}_2\cdot\mathbf{n}_3 + \mathbf{n}_3\cdot\mathbf{n}_1 + \det(\mathbf{n}_1, \mathbf{n}_2, \mathbf{n}_3)\,\mathbf{n}_1\Bigr), \tag{2.3}$$
*and consequently*
$$H_\Delta := g_{3 \to 1}\,g_{2 \to 3}\,g_{1 \to 2} = \exp\!\left(\frac{\Omega}{2}\,\mathbf{n}_1\right) = \cos\!\left(\frac{\Omega}{2}\right) + \sin\!\left(\frac{\Omega}{2}\right)\mathbf{n}_1 \in S^3. \tag{2.4}$$
*In particular, transporting a twist along the boundary of a positively oriented hemisphere ($\Omega = 2\pi$) yields $H_\Delta = -1$, converting the group operation $u \star_1 v = u + v$ into its inverse $u \star_{-1} v = u - v$ via pure geometric phase!*

*Proof.* First verify (2.2): with $\mathbf{m} := (\mathbf{n}_a \times \mathbf{n}_b)/\sin\theta_{ab} \in S^2$, we have $-\mathbf{n}_b\mathbf{n}_a = \mathbf{n}_b\cdot\mathbf{n}_a - \mathbf{n}_b\times\mathbf{n}_a = \cos\theta_{ab} + \mathbf{m}\sin\theta_{ab} = e^{\theta_{ab}\mathbf{m}}$, so $1 - \mathbf{n}_b\mathbf{n}_a = 1 + e^{\theta_{ab}\mathbf{m}} = 2\cos(\theta_{ab}/2)\,e^{(\theta_{ab}/2)\mathbf{m}}$. Dividing by $|1 - \mathbf{n}_b\mathbf{n}_a| = 2\cos(\theta_{ab}/2) = \sqrt{2(1 + \mathbf{n}_a\cdot\mathbf{n}_b)}$ gives (2.2), and since $\mathbf{m} \perp \mathbf{n}_a$, $g_{a\to b}\mathbf{n}_a g_{a\to b}^{-1} = e^{\theta_{ab}\mathbf{m}}\mathbf{n}_a = (-\mathbf{n}_b\mathbf{n}_a)\mathbf{n}_a = \mathbf{n}_b$.

To prove (2.3), expand the left-hand side using $\mathbf{n}_k^2 = -1$ and $-\mathbf{n}_a\mathbf{n}_b - \mathbf{n}_b\mathbf{n}_a = 2(\mathbf{n}_a \cdot \mathbf{n}_b)$:
\begin{align*}
(1 - \mathbf{n}_1\mathbf{n}_3)(1 - \mathbf{n}_3\mathbf{n}_2)(1 - \mathbf{n}_2\mathbf{n}_1)
&= (1 - \mathbf{n}_1\mathbf{n}_3 - \mathbf{n}_3\mathbf{n}_2 - \mathbf{n}_1\mathbf{n}_2)(1 - \mathbf{n}_2\mathbf{n}_1) \\
&= 1 - \mathbf{n}_1\mathbf{n}_3 - \mathbf{n}_3\mathbf{n}_2 - \mathbf{n}_1\mathbf{n}_2 - \mathbf{n}_2\mathbf{n}_1 + \mathbf{n}_1\mathbf{n}_3\mathbf{n}_2\mathbf{n}_1 - \mathbf{n}_3\mathbf{n}_1 + 1 \\
&= 2 + 2(\mathbf{n}_1\cdot\mathbf{n}_3) + 2(\mathbf{n}_1\cdot\mathbf{n}_2) + \bigl(\mathbf{n}_1(\mathbf{n}_3\mathbf{n}_2)\mathbf{n}_1 - \mathbf{n}_3\mathbf{n}_2\bigr).
\end{align*}
Write $q := \mathbf{n}_3\mathbf{n}_2 = q_0 + \mathbf{v}$ with $q_0 = -\mathbf{n}_2\cdot\mathbf{n}_3$ and $\mathbf{v} = \mathbf{n}_3 \times \mathbf{n}_2$. For any pure vector $\mathbf{v} \in \operatorname{Im}\mathbb{H}$, $\mathbf{n}_1\mathbf{v}\mathbf{n}_1 = (-\mathbf{n}_1\cdot\mathbf{v} + \mathbf{n}_1\times\mathbf{v})\mathbf{n}_1 = \mathbf{v} - 2(\mathbf{n}_1\cdot\mathbf{v})\mathbf{n}_1$, while $\mathbf{n}_1 q_0 \mathbf{n}_1 = -q_0$. Hence
$$\mathbf{n}_1 q \mathbf{n}_1 - q = -2q_0 - 2(\mathbf{n}_1\cdot\mathbf{v})\mathbf{n}_1 = 2(\mathbf{n}_2\cdot\mathbf{n}_3) - 2\bigl(\mathbf{n}_1\cdot(\mathbf{n}_3\times\mathbf{n}_2)\bigr)\mathbf{n}_1 = 2(\mathbf{n}_2\cdot\mathbf{n}_3) + 2\det(\mathbf{n}_1, \mathbf{n}_2, \mathbf{n}_3)\,\mathbf{n}_1,$$
proving (2.3). Dividing (2.3) by $\sqrt{8(1+\mathbf{n}_1\cdot\mathbf{n}_2)(1+\mathbf{n}_2\cdot\mathbf{n}_3)(1+\mathbf{n}_3\cdot\mathbf{n}_1)} = 2\sqrt{2(1+\mathbf{n}_1\cdot\mathbf{n}_2)(1+\mathbf{n}_2\cdot\mathbf{n}_3)(1+\mathbf{n}_3\cdot\mathbf{n}_1)}$ and invoking the van Oosterom–Strackee formula (`[CITED]`: $\tan(\Omega/2) = \frac{\det(\mathbf{n}_1,\mathbf{n}_2,\mathbf{n}_3)}{1 + \mathbf{n}_1\cdot\mathbf{n}_2 + \mathbf{n}_2\cdot\mathbf{n}_3 + \mathbf{n}_3\cdot\mathbf{n}_1}$, with numerator and denominator giving the exact signs of $\sin(\Omega/2)$ and $\cos(\Omega/2)$ since $|H_\Delta| = 1$) yields (2.4). $\blacksquare$

*(Numerical check in `scratch/verify_hypercomplex_rank.py`: on the octant $(\mathbf{i}, \mathbf{j}, \mathbf{k})$ with $\Omega = \pi/2$, $H_\Delta = (1+\mathbf{i})/\sqrt{2}$ with error $3.14 \times 10^{-16}$; across 25 random spherical triangles on $S^2$, max error $\le 5.74 \times 10^{-15}$.)*

---

### 2.2 Quaternionic Construction A at Real Rank $q \in (0, 1]$: Global Diffeomorphism, Exact 4D Jacobian, and Log-Euclidean BCH Defect

**Theorem 2.3 (Real-rank quaternionic Construction A: slice-regularity, exact 4D Jacobian, and global slit diffeomorphism; `[PROVED]`, verified `[NUMERICAL]`).**
*Fix a real rank $q \in (0, 1)$ with $\alpha = (1-q)/q > 0$, and define $\Phi_q : \mathbb{H}_- \to \mathbb{H}$ on $\mathbb{H}_- = \mathbb{H} \setminus (-\infty, 0]$ by*
$$\Phi_q(x) := (1 - q)x + q\ln x = \bigl((1-q)r\cos\theta + q\ln r\bigr) + \bigl((1-q)r\sin\theta + q\theta\bigr)\mathbf{n}, \qquad x = r e^{\theta\mathbf{n}}. \tag{2.5}$$
1. *(Slice-regularity and $\mathrm{SO}(3)$-equivariance)* *$\Phi_q$ preserves every complex slice $\mathbb{C}_{\mathbf{n}} = \mathbb{R} + \mathbb{R}\mathbf{n}$ ($\mathbf{n} \in S^2$), restricts on $\mathbb{C}_{\mathbf{n}} \setminus (-\infty, 0]$ to the complex Pick function $\Phi_q^{\mathbb{C}}(z) = (1-q)z + q\operatorname{Log} z$ (`HilbertRank.lean`), is slice-regular on $\mathbb{H}_-$, and satisfies $\Phi_q(gxg^{-1}) = g\Phi_q(x)g^{-1}$ for all $g \in S^3$.*
2. *(Exact 4D Jacobian determinant)* *For every $x = r e^{\theta\mathbf{n}} \in \mathbb{H}_-$ (setting $z := r e^{i\theta} \in \mathbb{C} \setminus (-\infty, 0]$),*
   $$\det D\Phi_q(x) = \bigl|\Phi_q'(z)\bigr|^2 \cdot \left((1 - q) + q\,\frac{\theta}{r\sin\theta}\right)^2 = \left|(1 - q) + \frac{q}{z}\right|^2 \cdot \left((1 - q) + q\,\frac{\theta}{r\sin\theta}\right)^2 > 0 \tag{2.6}$$
   *(with $\frac{\theta}{r\sin\theta} := \frac{1}{x_0}$ when $\theta = 0$, giving $\det D\Phi_q(x_0) = (\Phi_q'(x_0))^4$). The unique zero of the first factor is the slit fold $x = -c_q = -q/(1-q) \in (-\infty, 0)$, which lies strictly outside $\mathbb{H}_-$.*
3. *(Global diffeomorphism onto the complement of a 3D half-cylinder)* *Define the 3-dimensional half-cylinder (the $\mathrm{SO}(3)$-revolution of the complex Wright-$\omega$ slit rays)*
   $$\Sigma_q^{\mathbb{H}} := \bigl\{w_0 + \mathbf{w} \in \mathbb{H} : |\mathbf{w}| = q\pi,\; w_0 \le q(-1 - \ln\alpha)\bigr\} \cong \bigl(-\infty,\; q(-1 - \ln\alpha)\bigr] \times S^2.$$
   *Then $\Phi_q : \mathbb{H}_- \xrightarrow{\sim} \mathbb{H} \setminus \Sigma_q^{\mathbb{H}}$ is a **global real-analytic diffeomorphism**, with slice-wise inverse given by the quaternionic Wright $\omega$ function $\Phi_q^{-1}(w_0 + \mathbf{w}) = \alpha^{-1}\omega\bigl((w_0 + \mathbf{w})/q + \ln\alpha\bigr)$.*
4. *(Induced groupoid law)* *Wherever $\Phi_q(a) + \Phi_q(b) \notin \Sigma_q^{\mathbb{H}}$, $A_q^{\mathbb{H}}(a, b) := \Phi_q^{-1}(\Phi_q(a) + \Phi_q(b))$ is real-analytic, **commutative**, and **associative** (on triples whose partial and total sums avoid $\Sigma_q^{\mathbb{H}}$; in particular globally defined for all pairwise products in the open convex tube $\{x \in \mathbb{H}_- : |\operatorname{Im}\Phi_q(x)| < q\pi/2\}$).*

*Proof.*
(1) Immediate from (2.5) since the stem function $F_q(x_0, y) = ((1-q)x_0 + q\ln\sqrt{x_0^2+y^2},\; (1-q)y + q\operatorname{atan2}(y, x_0))$ satisfies the Cauchy–Riemann equations on $\mathbb{C} \setminus (-\infty, 0]$.

(2) Write $\Phi_q(x_0 + \mathbf{v}) = U(x_0, y) + \frac{V(x_0, y)}{y}\mathbf{v}$ where $y = |\mathbf{v}|$ and $U + iV = \Phi_q^{\mathbb{C}}(x_0 + iy)$. For $y > 0$, choose an orthonormal basis $\{1, \mathbf{n}, \mathbf{e}_2, \mathbf{e}_3\}$ of $\mathbb{H}$ with $\mathbf{n} = \mathbf{v}/y$ and $\mathbf{e}_2, \mathbf{e}_3 \perp \mathbf{n}$. Perturbing $\mathbf{v} \mapsto \mathbf{v} + t\mathbf{e}_j$ satisfies $\left.\frac{d}{dt}\right|_{t=0} y = 0$, so $D\Phi_q(x)[\mathbf{e}_j] = \frac{V(x_0, y)}{y}\mathbf{e}_j$ ($j = 2, 3$), while on $\operatorname{span}\{1, \mathbf{n}\}$ the differential is the $2\times 2$ holomorphic Jacobian of $\Phi_q^{\mathbb{C}}$ at $z = x_0 + iy$ with determinant $|\Phi_q'(z)|^2$. Thus $D\Phi_q(x)$ is block diagonal with determinant $|\Phi_q'(z)|^2 (V/y)^2$. Since $V/y = (1-q) + q\frac{\theta}{r\sin\theta} > 0$ for all $\theta \in (0, \pi)$ and $q \in [0, 1]$, and $(1-q) + q/z = 0 \iff z = -c_q \notin \mathbb{C} \setminus (-\infty, 0]$, we obtain $\det D\Phi_q(x) > 0$ on all of $\mathbb{H}_-$.

(3) Fix $w = w_0 + \mathbf{w} \in \mathbb{H}$. If $\mathbf{w} = 0$, then since $(1-q)r\sin\theta + q\theta > 0$ for $\theta \in (0, \pi)$, any preimage $x \in \mathbb{H}_-$ must have $\theta = 0$, i.e. $x \in \mathbb{R}_{>0}$, where $\Phi_q : \mathbb{R}_{>0} \xrightarrow{\sim} \mathbb{R}$ is a bijection. If $\mathbf{w} \neq 0$, write $\mathbf{w} = q v\,\mathbf{n}$ with $v = |\mathbf{w}|/q > 0$ and $\mathbf{n} = \mathbf{w}/|\mathbf{w}| \in S^2$. Matching imaginary parts forces any preimage $x = r e^{\theta \mathbf{n}_x} \in \mathbb{H}_-$ to have $\mathbf{n}_x = \mathbf{n}$ and $\alpha r\sin\theta + \theta = v$. Thus $r$ is uniquely determined as a function of $\theta$:
$$r(\theta) = \frac{v - \theta}{\alpha\sin\theta} > 0, \qquad \theta \in (0, \min(v, \pi)).$$
Along this curve, $g(\theta) := \frac{1}{q}\operatorname{Re}\Phi_q(r(\theta)e^{\theta\mathbf{n}}) = (v - \theta)\cot\theta + \ln\frac{v - \theta}{\alpha\sin\theta}$ has exact derivative
$$g'(\theta) = -2\cot\theta - \frac{v - \theta}{\sin^2\theta} - \frac{1}{v - \theta} = -\frac{\bigl((v - \theta) + \sin\theta\cos\theta\bigr)^2 + \sin^4\theta}{\sin^2\theta\,(v - \theta)} < 0$$
for **every** $\theta \in (0, \min(v, \pi))$! Hence $g$ is strictly decreasing:
- As $\theta \to 0^+$, $g(\theta) \to +\infty$.
- If $v < \pi$: as $\theta \to v^-$, $g(\theta) \to -\infty$, so $g$ maps $(0, v)$ bijectively onto $\mathbb{R}$.
- If $v > \pi$: as $\theta \to \pi^-$, $(v - \pi)\cot\theta \to -\infty$ dominates $\ln(1/\sin\theta)$, so $g(\theta) \to -\infty$, and $g$ maps $(0, \pi)$ bijectively onto $\mathbb{R}$.
- If $v = \pi$ (i.e. $|\mathbf{w}| = q\pi$): as $\theta \to \pi^-$, $\frac{\pi - \theta}{\sin\theta} \to 1$, so $r(\theta) \to 1/\alpha = c_q$ (approaching the slit fold $x = -c_q$) and $g(\theta) \to -1 - \ln\alpha$; thus $g$ maps $(0, \pi)$ bijectively onto $(-1 - \ln\alpha, +\infty)$.

Combining all cases proves that $\Phi_q$ is a bijection $\mathbb{H}_- \xrightarrow{\sim} \mathbb{H} \setminus \Sigma_q^{\mathbb{H}}$; since $\det D\Phi_q > 0$ everywhere on $\mathbb{H}_-$, it is a global real-analytic diffeomorphism. Part (4) follows immediately by transport of $(\mathbb{H}, +)$. $\blacksquare$

**Proposition 2.4 (Log-Euclidean product at $q = 1$ and exact commutation criterion; `[PROVED]`, verified `[NUMERICAL]`).**
*At $q = 1$, $\Phi_1(x) = \ln x$ maps $\mathbb{H}_-$ diffeomorphically onto $\{w_0 + \mathbf{w} : |\mathbf{w}| < \pi\}$, and the induced operation $A_1^{\mathbb{H}}(a, b) := \exp(\ln a + \ln b)$ is the symmetric **Log-Euclidean product** on $\mathbb{H}_-$. It differs from quaternionic multiplication $ab = \exp(\mathrm{BCH}(\ln a, \ln b))$ by the Baker–Campbell–Hausdorff commutator series, and for all $a, b \in \mathbb{H}_-$:*
$$A_1^{\mathbb{H}}(a, b) = ab \iff ab = ba.$$

*Proof.* Write $a = |a|e^{\theta_a\mathbf{n}_a}$, $b = |b|e^{\theta_b\mathbf{n}_b}$ with $\theta_a, \theta_b \in [0, \pi)$. Cancelling the central positive scalar $|a||b|$, $A_1^{\mathbb{H}}(a, b) = ab$ reduces to $e^{\theta_a\mathbf{n}_a + \theta_b\mathbf{n}_b} = e^{\theta_a\mathbf{n}_a}e^{\theta_b\mathbf{n}_b}$. If $ab = ba$, then $\theta_a\mathbf{n}_a$ and $\theta_b\mathbf{n}_b$ commute and equality holds. Conversely, if $ab \neq ba$, then $\theta_a, \theta_b \in (0, \pi)$ and $\mathbf{n}_a \times \mathbf{n}_b \neq 0$. The imaginary part of $e^{\theta_a\mathbf{n}_a + \theta_b\mathbf{n}_b}$ lies in $\operatorname{span}\{\mathbf{n}_a, \mathbf{n}_b\}$, whereas the imaginary part of $e^{\theta_a\mathbf{n}_a}e^{\theta_b\mathbf{n}_b}$ has nonzero orthogonal component $\sin\theta_a\sin\theta_b\,(\mathbf{n}_a \times \mathbf{n}_b) \neq 0$ (since $\sin\theta_a, \sin\theta_b > 0$), so equality fails. $\blacksquare$

*(Remark `[NULL]` context: As noted in `ROUND5_FINDINGS.md` §17 and `WeylPhase.lean`, because $H^2(\mathfrak{su}(2)) = 0$ there is no central phase rescuing $A_q^{\mathbb{H}}$ into a non-commutative product on $\mathrm{SU}(2)$; any commutative law misses $ab$ or $ba$ by at least $\frac{1}{2}|ab - ba|$.)*

---

### 2.3 Quaternionic Rank $q \in \mathbb{H}$ (Left vs. Right), Exact 4D Jacobian, and Universal $2[q]2 = 4$

When the rank $q = q_0 + \mathbf{q}_I \in \mathbb{H}$ is itself a quaternion, non-commutativity splits Construction A into **left-rank**, **pure right-rank**, and **mixed-rank** generators on $\mathbb{H}_-$:
$$\Phi_q^L(x) := (1 - q)x + q\ln x, \qquad \Phi_q^R(x) := x(1 - q) + (\ln x)q, \qquad \Phi_q^{\mathrm{mix}}(x) := (1 - q)x + (\ln x)q.$$
Notice the exact conjugation duality $\overline{\Phi_q^L(x)} = \Phi_{\bar{q}}^R(\bar{x})$.

**Theorem 2.5 (Quaternionic rank: slice reduction, frame mixing, exact 4D Jacobian, and universal $2[q]2 = 4$; `[PROVED]`, verified `[NUMERICAL]`).**
*Let $q = q_0 + \mathbf{q}_I \in \mathbb{H}$ and $x = r e^{\theta \mathbf{n}_x} \in \mathbb{H}_-$ ($r = |x| > 0$, $\theta \in [0, \pi)$).*
1. *(Slice reduction)* *If $q, a, b$ lie in a common complex slice $\mathbb{C}_{\mathbf{n}}$ ($\mathbf{n} \in S^2$), then $\Phi_q^L = \Phi_q^R = \Phi_q^{\mathrm{mix}}$ on $\mathbb{C}_{\mathbf{n}} \setminus (-\infty, 0]$, reducing verbatim to complex-rank Construction A (`theorems/complex_rank.md`).*
2. *(Slice-breaking and 3D frame mixing)* *When $\mathbf{q}_I = \rho\mathbf{n}_q$ ($\rho > 0$) and $\operatorname{Im} x = y\mathbf{n}_x$ ($y = r\sin\theta > 0$) are linearly independent ($\mathbf{n}_q \times \mathbf{n}_x \neq 0$),*
   $$\operatorname{Im}\Phi_q^L(x) = \rho(\ln r - x_0)\,\mathbf{n}_q + \bigl((1 - q_0)y + q_0\theta\bigr)\,\mathbf{n}_x + \rho(\theta - y)\,(\mathbf{n}_q \times \mathbf{n}_x), \tag{2.7}$$
   *with left–right defects $\Phi_q^L(x) - \Phi_q^R(x) = [q, \ln x - x] = 2\rho(\theta - y)(\mathbf{n}_q \times \mathbf{n}_x)$ and $\Phi_q^L(x) - \Phi_q^{\mathrm{mix}}(x) = [q, \ln x] = 2\rho\theta(\mathbf{n}_q \times \mathbf{n}_x)$. Thus $\Phi_q^L$ breaks slice-preservation everywhere off the hypersurface $r = \theta/\sin\theta$.*
3. *(Exact closed-form 4D Jacobian determinant)* *Set $c := \frac{\cos\theta}{r}$, $s := \frac{\sin\theta}{r}$, and $\lambda := \frac{\theta}{r\sin\theta}$ (with $c = \lambda = 1/x_0, s = 0$ at $\theta = 0$). Then for **every** $q \in \mathbb{H}$ and $x \in \mathbb{H}_-$,*
   $$\det D\Phi_q^L(x) = \det D\Phi_q^R(x) = R_1(q, x)^2 + R_2(q, x)^2 \ge 0, \tag{2.8}$$
   *where*
   \begin{align*}
   R_1(q, x) &:= |1 - q|^2 + (q_0 - |q|^2)(c + \lambda) + (\mathbf{q}_I \cdot \mathbf{n}_x)\,s + |q|^2 c\lambda, \\
   R_2(q, x) &:= -(\mathbf{q}_I \cdot \mathbf{n}_x)(\lambda - c) - (q_0 - |q|^2)s - |q|^2 s\lambda.
   \end{align*}
   *In particular:*
   - *$\Phi_q^L$ and $\Phi_q^R$ are **always orientation-preserving** ($\det \ge 0$) wherever nonsingular, with a codimension-$2$ critical locus $\{R_1 = 0,\; R_2 = 0\}$.*
   - *At every positive real point $x_0 \in \mathbb{R}_{>0}$,*
     $$\det D\Phi_q^L(x_0) = \det D\Phi_q^R(x_0) = \left|(1 - q) + \frac{q}{x_0}\right|^4, \tag{2.9}$$
     *which is **strictly positive for every non-real quaternion $q \in \mathbb{H} \setminus \mathbb{R}$** (and for real $q$, vanishes solely at $q = x_0/(x_0 - 1)$).*
4. *(Universal quaternionic invariance $2[q]2 = 4$ and $\mathcal{L}_1, \mathcal{L}_2^{\mathrm{full}}$)* *For **every** quaternion $q \in \mathbb{H}$ and every $(a, b) \in \mathcal{L}_1$ (resp. $(a, b) \in \mathcal{L}_2^{\mathrm{full}}$),*
   $$\Phi_q^L(a) + \Phi_q^L(b) = \Phi_q^L(a + b) \qquad \text{(resp. } b\,\Phi_q^L(a) = \Phi_q^L(ab)\text{)},$$
   *and identically for $\Phi_q^R$ and $\Phi_q^{\mathrm{mix}}$. In particular, at $a = b = 2$, $\det D\Phi_q^L(4) = |1 - \frac{3}{4}q|^4 > 0$ for **every $q \in \mathbb{H} \setminus \{4/3\}$** (including all $q \in \mathbb{H} \setminus \mathbb{R}$), so the locally inverted quaternionic operations satisfy*
   $$2[1 + q]_L\, 2 = 2[2 + q]_L\, 2 = 4 \qquad (\forall q \in \mathbb{H} \setminus \{4/3\}). \tag{2.10}$$

*Proof.*
(1)–(2) Direct expansion of $(1 - q_0 - \rho\mathbf{n}_q)(x_0 + y\mathbf{n}_x) + (q_0 + \rho\mathbf{n}_q)(\ln r + \theta\mathbf{n}_x)$ using $\mathbf{n}_q\mathbf{n}_x = -\mathbf{n}_q\cdot\mathbf{n}_x + \mathbf{n}_q\times\mathbf{n}_x$.

(3) At $q = 0$, $D\Phi_0^L = I_4$ and $R_1 = 1, R_2 = 0$, so (2.8) holds. Assume $q \neq 0$ and write $D\Phi_q^L(x) = L_{1-q} + L_q \circ D\ln(x) = L_q \circ (L_\alpha + D\ln(x))$, where $\alpha := q^{-1}(1 - q) \in \mathbb{H}$ and $L_w(h) := wh$ has $\det L_w = |w|^4$. At $\theta = 0$ ($x = x_0 > 0$), $D\ln(x_0) = x_0^{-1} I_4$, giving $D\Phi_q^L(x_0) = L_{(1-q)+q/x_0}$ and (2.9) (which matches $R_1^2 + R_2^2$ directly).

For $\theta \in (0, \pi)$, choose a right-handed orthonormal quaternion frame $(1, \mathbf{i}', \mathbf{j}', \mathbf{k}')$ with $\mathbf{i}' = \mathbf{n}_x$ and $\mathbf{j}' \perp \mathbf{n}_x$ chosen so that $\alpha = \alpha_0 + \alpha_1 \mathbf{i}' + \alpha_\perp \mathbf{j}'$ ($\alpha_\perp \ge 0$). From Theorem 2.3(2) at $q = 1$, $D\ln(x)$ acts as left multiplication by $x^{-1} = c - s\mathbf{i}'$ on $\operatorname{span}\{1, \mathbf{i}'\}$ and as $\lambda I_2$ on $\operatorname{span}\{\mathbf{j}', \mathbf{k}'\}$. Adding $L_\alpha$ in this basis gives the $4 \times 4$ block matrix
$$T := L_\alpha + D\ln(x) = \begin{pmatrix} P & Q \\ -Q & R \end{pmatrix}, \qquad P = \begin{pmatrix} A & -B \\ B & A \end{pmatrix},\quad R = \begin{pmatrix} C & -\alpha_1 \\ \alpha_1 & C \end{pmatrix},\quad Q = \begin{pmatrix} -\alpha_\perp & 0 \\ 0 & \alpha_\perp \end{pmatrix},$$
where $A = \alpha_0 + c$, $B = \alpha_1 - s$, $C = \alpha_0 + \lambda$. Using $Z := \operatorname{diag}(1, -1)$ (so $Q = -\alpha_\perp Z$, $Z R^T Z = R$), Schur complements (for $R$ invertible, and by continuity everywhere) yield
$$\det(T) = \det(R)\det\!\bigl(P + \alpha_\perp^2 Z R^{-1} Z\bigr) = (C^2 + \alpha_1^2)\det\!\left(P + \frac{\alpha_\perp^2}{C^2 + \alpha_1^2}R\right).$$
Since $P$ and $R$ represent the commuting complex numbers $A + iB$ and $C + i\alpha_1$,
$$\det(T) = \frac{1}{C^2 + \alpha_1^2}\bigl|(A+iB)(C^2+\alpha_1^2) + \alpha_\perp^2(C + i\alpha_1)\bigr|^2 = \bigl|(A + iB)(C - i\alpha_1) + \alpha_\perp^2\bigr|^2.$$
Expanding $(A+iB)(C-i\alpha_1) + \alpha_\perp^2 = (|\alpha|^2 + \alpha_0(c+\lambda) - \alpha_1 s + c\lambda) + i(\alpha_1(\lambda-c) - \alpha_0 s - s\lambda)$ and multiplying inside the squared modulus by $|q|^2$ using $|q|^2\alpha = \bar{q}(1 - q)$ (so $|q|^2\alpha_0 = q_0 - |q|^2$, $|q|^2\alpha_1 = -\mathbf{q}_I \cdot \mathbf{n}_x$, $|q|^2|\alpha|^2 = |1 - q|^2$) yields $\det D\Phi_q^L(x) = |q|^4\det(T) = R_1^2 + R_2^2$. Since $\Phi_q^R(x) = \overline{\Phi_{\bar{q}}^L(\bar{x})}$ and conjugation has determinant $-1$ on both domain and codomain while preserving $\mathbf{q}_I \cdot \mathbf{n}_x$, $\det D\Phi_q^R(x) = \det D\Phi_q^L(x)$.

(4) Because $a, b, a+b, ab \in \mathbb{R}_{>0} \subset Z(\mathbb{H})$ are central, $\Phi_q^L(a) + \Phi_q^L(b) = (1-q)(a+b) + q\ln(ab) = \Phi_q^L(a+b)$ whenever $a + b = ab$, and $b\Phi_q^L(a) = (1-q)(ab) + q\ln(a^b) = \Phi_q^L(ab)$ whenever $a^b = ab$. By (2.9), $\det D\Phi_q^L(4) = |1 - \frac{3}{4}q|^4 > 0$ iff $q \neq 4/3$, so the Inverse Function Theorem guarantees a unique local real-analytic inverse near $\Phi_q^L(4)$ mapping $\Phi_q^L(4) \mapsto 4$, proving (2.10). $\blacksquare$

*(Numerical checks in `scratch/verify_hypercomplex_rank.py`: (i) Formula (2.8) matches numerical $4\times 4$ finite-difference Jacobians across 15 random $(q, x)$ pairs to relative error $\le 9.67 \times 10^{-9}$ (Left) and $\le 6.15 \times 10^{-9}$ (Right); (ii) at $q = 0.35 + 0.25\mathbf{i} - 0.15\mathbf{j} + 0.2\mathbf{k}$, 4D Newton inversion converges to $< 10^{-13}$ with $|A_q^L(a, b) - A_q^R(a, b)| = 0.243087$ and $|A_q^L(a, b) - A_q^{\mathrm{mix}}(a, b)| = 0.158842$; (iii) across 20 random quaternions $q \in \mathbb{H} \setminus \{4/3\}$, perturbed Newton inversion recovers $2[1+q]_L 2 = 4$ to max error $5.96 \times 10^{-14}$.)*

---

### 2.4 Quaternionic Möbius Transformations on $\mathbb{H}\mathbb{P}^1 \cong S^4$ and the $s = -1$ Slice

Over $\mathbb{R}$, the $s = -1$ slice (`paper4/sections/surface.tex`) lies inside $\mathrm{PSL}_2(\mathbb{R})$ acting on $\mathbb{R}\mathbb{P}^1 \cong S^1$ ($\dim = 3$); over $\mathbb{C}$, it lifts to $\mathrm{PSL}_2(\mathbb{C}) \cong \mathrm{SO}^+(3, 1)$ acting conformally on $\mathbb{C}\mathbb{P}^1 \cong S^2$ ($\dim = 6$). Over $\mathbb{H}$, the projective line is the $4$-sphere $\mathbb{H}\mathbb{P}^1 = \mathbb{H} \cup \{\infty\} \cong S^4$, acted on conformally by the $15$-dimensional group
$$\mathrm{PSL}_2(\mathbb{H}) := \mathrm{SL}_2(\mathbb{H})/\{\pm I_2\} \cong \mathrm{SO}^+(5, 1) \cong \mathrm{Conf}^+(S^4), \qquad g \cdot x := (ax + b)(cx + d)^{-1} \quad \left(g = \begin{pmatrix} a & b \\ c & d \end{pmatrix}\right),$$
containing the $8$-dimensional affine subgroup $\mathrm{Aff}_1(\mathbb{H}) = \{x \mapsto ax + b : a \in \mathbb{H}^\times,\, b \in \mathbb{H}\}$.

**Proposition 2.6 (Quaternionic $s = -1$ law, homographic associativity obstruction, and the $S^4$ rank-2 ceiling; `[PROVED]`, verified `[NUMERICAL]`).**
1. *(Associative non-commutative $s = -1$ law in $\mathrm{Aff}_1(\mathbb{H})$)* *For every $t \in \mathbb{H}^\times$ and identity $e \in \mathbb{H}$ with $(1 - t) + te \neq 0$, the affine conjugation $\psi_{t,e}(x) := ((1-t)+te)^{-1}((1-t)+tx) \in \mathrm{Aff}_1(\mathbb{H})$ induces an **associative, non-commutative** group law on $\mathbb{H} \setminus \{1 - t^{-1}\}$:*
   $$a \circ_{t,e}^{\mathbb{H}} b := t^{-1}\Bigl[\bigl((1-t)+ta\bigr)\bigl((1-t)+te\bigr)^{-1}\bigl((1-t)+tb\bigr) - (1-t)\Bigr]. \tag{2.11}$$
   *Choosing the central gauge $e(t) := 4t(1 + 3t)^{-1}$ ($t \in \mathbb{H} \setminus \{0, -1/3\}$) enforces $2 \circ_{t,e(t)}^{\mathbb{H}} 2 = 4$.*
2. *(Failure of naive homographic associativity vs. genuine Möbius conjugation)* *Unlike the commutative case (`paper4/sections/surface.tex` Prop. `prop:sl2-ceiling`(i)), the naive quaternionic homographic formula $F_{b,c}^{\mathbb{H}}(u, v) := (u + v + buv)(1 - cuv)^{-1}$ is associative on $\mathbb{H}$ for $c = 0$ (where it lies in $\mathrm{Aff}_1(\mathbb{H})$), but **fails associativity on generic non-commuting quaternions whenever $c \neq 0$** (the cubic mixed terms in $(u \star v) \star w$ and $u \star (v \star w)$ differ by $c(uvw - wuv)$). Genuine associative projective laws in $\mathrm{PSL}_2(\mathbb{H})$ are obtained instead by conjugating quaternionic multiplication by $\theta \in \mathrm{PSL}_2(\mathbb{H})$, $u \star_\theta v := \theta^{-1}(\theta(u)\theta(v))$ (e.g., $\theta(x) = (1+x)(1-x)^{-1}$), which agrees with $F_{0,-1}^{\mathbb{H}}$ iff $uv = vu$.*
3. *(Rank-2 ceiling on $\mathbb{H}\mathbb{P}^1 \cong S^4$)* *The squaring map $x \mapsto x^2$ does not lie in $\mathrm{PSL}_2(\mathbb{H})$: no Möbius transformation $(ax+b)(cx+d)^{-1}$ agrees with $x^2$ on any nonempty open subset of $\mathbb{H}$ (or even on $\mathbb{R}_{>0}$). Hence conformal $\mathrm{PSL}_2(\mathbb{H})$ systems on $S^4$ remain capped at rank $2$.*

*Proof.*
(1) Direct verification: $\psi_{t,e} : \mathbb{H} \setminus \{1 - t^{-1}\} \xrightarrow{\sim} \mathbb{H}^\times$ is bijective and satisfies $\psi_{t,e}(a \circ_{t,e}^{\mathbb{H}} b) = \psi_{t,e}(a)\psi_{t,e}(b)$, guaranteeing associativity (and non-commutativity since $\mathbb{H}^\times$ is non-abelian). Since $2, 4$ are central, $e(t) = 4t(1+3t)^{-1}$ gives $(1-t) + te(t) = (1+t)^2(1+3t)^{-1}$, yielding $2 \circ_{t,e(t)}^{\mathbb{H}} 2 = t^{-1}[(1+t)(1+3t)(1+t)^{-2}(1+t) - (1-t)] = t^{-1}(4t) = 4$.

(2) For $c = 0$, $1 + b(u + v + buv) = (1 + bu)(1 + bv)$, which is associative. For $c \neq 0$, expanding $F_{0,c}^{\mathbb{H}}(u, v) = u + v + c(u+v)uv + O(|u,v|^5)$ to cubic order gives $(u \star v) \star w - u \star (v \star w) = c(uvw - wuv) + O(4)$ (for $u, v, w$ with $uvw \neq wuv$, e.g. $u = 0.2 + 0.3\mathbf{i} + 0.1\mathbf{j}$, $v = -0.1 + 0.4\mathbf{j} + 0.2\mathbf{k}$, $w = 0.3 + 0.1\mathbf{i} + 0.5\mathbf{k}$, verified numerically: associativity defect $= 0.064599$, whereas $\theta^{-1}(\theta(u)\theta(v))$ has defect $2.29 \times 10^{-16}$). (Note: on purely orthogonal triples $(a\mathbf{i}, b\mathbf{j}, c\mathbf{k})$, $uv$ happens to commute with $w$ and $uvw = wuv$, which is why generic quaternions are needed to witness the defect.)

(3) If $x^2(cx + d) = ax + b$ for all $x \in \mathbb{R}_{>0}$, writing each quaternion coefficient in the basis $\{1, \mathbf{i}, \mathbf{j}, \mathbf{k}\}$ forces four real cubic polynomials in $x$ to vanish identically on $\mathbb{R}_{>0}$, hence $a = b = c = d = 0$, contradicting invertibility in $\mathrm{GL}_2(\mathbb{H})$. $\blacksquare$

---

## Part III — Octonions $\mathbb{O}$, Unit $7$-Sphere $S^7$, Equatorial $S^4 \subset S^7$, and the Artin-Theorem Threshold

Let $\mathbb{O} = \mathbb{H} \oplus \mathbb{H}e_4$ be the $8$-dimensional real normed division algebra of octonions equipped with the Cayley–Dickson product $(p, q)(r, s) = (pr - \bar{s}q,\; sp + q\bar{r})$, standard orthonormal basis $\{1, e_1, \dots, e_7\}$, unit $7$-sphere $S^7 = \{x \in \mathbb{O} : |x| = 1\}$ (a Moufang loop), and pure imaginary unit $6$-sphere $S^6 = \{\mathbf{n} \in \operatorname{Im}\mathbb{O} : |\mathbf{n}| = 1\} = \{\mathbf{n} \in \mathbb{O} : \mathbf{n}^2 = -1\}$. Recall the **associator** $[x, y, z] := (xy)z - x(yz)$, which is completely alternating in $(x, y, z)$ (alternativity: $[x, x, y] = [y, x, x] = [x, y, x] = 0$), and the center/nucleus coincidence $Z(\mathbb{O}) = N(\mathbb{O}) = \mathbb{R}\cdot 1$.

### 3.1 The Artin-Theorem Threshold, Real-Rank Associativity, and $S^7$-Mediality

**Theorem 3.1 (Artin threshold, real-rank Construction A on $\mathbb{O}_-$, and $S^7$-mediality; `[PROVED]`, `[CITED]` Artin's Theorem, verified `[NUMERICAL]`).**
*Let $q \in (0, 1)$ be a real rank and define $\Phi_q^{\mathbb{O}}(x) := (1 - q)x + q\ln x$ on $\mathbb{O}_- := \mathbb{O} \setminus (-\infty, 0]$.*
1. *(Global 8D diffeomorphism and exact 8D Jacobian)* *$\Phi_q^{\mathbb{O}}$ is slice-regular on $\mathbb{O}_-$ with exact 8D Jacobian determinant*
   $$\det D\Phi_q^{\mathbb{O}}(x) = \bigl|\Phi_q'(z)\bigr|^2 \cdot \left((1 - q) + q\,\frac{\theta}{r\sin\theta}\right)^6 > 0 \qquad (\forall x = r e^{\theta\mathbf{n}} \in \mathbb{O}_-), \tag{3.1}$$
   *and maps $\mathbb{O}_-$ globally and diffeomorphically onto $\mathbb{O} \setminus \Sigma_q^{\mathbb{O}}$, where $\Sigma_q^{\mathbb{O}} := \{w_0 + \mathbf{w} \in \mathbb{O} : |\mathbf{w}| = q\pi,\; w_0 \le q(-1 - \ln\alpha)\} \cong (-\infty, q(-1-\ln\alpha)] \times S^6$.*
2. *(Artin invisibility on single real-rank binary evaluations)* *For any fixed real $q \in (0, 1]$ and any two octonions $a, b \in \mathbb{O}_-$, the real subalgebra $\mathcal{A} := \operatorname{Alg}_{\mathbb{R}}(a, b) \subseteq \mathbb{O}$ is associative (isomorphic to $\mathbb{R}$, $\mathbb{C}$, or $\mathbb{H}$) by Artin's theorem. Since $\ln(\mathcal{A} \cap \mathbb{O}_-) \subseteq \mathcal{A}$ and $(\Phi_q^{\mathbb{O}})^{-1}(\mathcal{A} \setminus \Sigma_q^{\mathbb{O}}) \subseteq \mathcal{A}$, both $A_q^{\mathbb{O}}(a, b)$ and $M_q^{\mathbb{O}}(a, b)$ lie inside $\mathcal{A} \hookrightarrow \mathbb{H}$. Hence octonionic non-associativity is completely invisible on any single binary evaluation at real rank $q$.*
3. *(Real-rank Strip 1 stays globally associative and commutative even on triples!)* *For any real $q \in (0, 1)$ and **any** triple $a, b, c \in \mathbb{O}_-$ (even generating all of $\mathbb{O}$, with $[a, b, c] \neq 0$), wherever the sums avoid $\Sigma_q^{\mathbb{O}}$,*
   $$A_q^{\mathbb{O}}\bigl(A_q^{\mathbb{O}}(a, b),\, c\bigr) = (\Phi_q^{\mathbb{O}})^{-1}\bigl(\Phi_q^{\mathbb{O}}(a) + \Phi_q^{\mathbb{O}}(b) + \Phi_q^{\mathbb{O}}(c)\bigr) = A_q^{\mathbb{O}}\bigl(a,\, A_q^{\mathbb{O}}(b, c)\bigr), \tag{3.2}$$
   *because $\Phi_q^{\mathbb{O}}$ conjugates $A_q^{\mathbb{O}}$ to vector addition $+$ on $\mathbb{O} \cong \mathbb{R}^8$, which is associative and commutative!*
4. *($S^7$-twisted medial quasigroups)* *For any fixed $\zeta \in \mathbb{O}$, $u \star_\zeta v := u + \zeta v$ **remains medial** on $\mathbb{O}$ (requiring only left-distributivity and additive commutativity), is associative iff $\zeta \in \{0, 1\}$ (by the left-alternative identity $\zeta(\zeta z) = \zeta^2 z$), and is commutative iff $\zeta = 1$. Its half-inverse locus is the unit $6$-sphere $S^6 \subset \operatorname{Im}\mathbb{O}$, while composing three left-twists $T_{\zeta_1} \circ T_{\zeta_2} \circ T_{\zeta_3}$ deviates from $T_{(\zeta_1\zeta_2)\zeta_3}$ by the associator $-[\zeta_1, \zeta_2, \zeta_3]$.*

*Proof.*
(1) Identical to Theorem 2.3, replacing the $2$-dimensional transverse tangent space $T_{\mathbf{n}} S^2$ with the $6$-dimensional tangent space $T_{\mathbf{n}} S^6$; all $6$ transverse eigenvalues of $D\Phi_q^{\mathbb{O}}(x)$ equal $(1-q) + q\frac{\theta}{r\sin\theta} > 0$, giving the $6$-th power in (3.1), and the slice-wise completion-of-the-square monotonicity proof establishes global bijectivity onto $\mathbb{O} \setminus \Sigma_q^{\mathbb{O}}$.

(2) By Artin's theorem (`[CITED]`, Schafer 1966 / Baez 2002), $\mathcal{A} = \operatorname{Alg}_{\mathbb{R}}(a, b)$ is associative and hence isomorphic to a subalgebra of $\mathbb{H}$. For any $x = r e^{\theta\mathbf{n}} \in \mathcal{A} \cap \mathbb{O}_-$, $\mathbf{n} \in \operatorname{span}_{\mathbb{R}}\{1, x\} \subseteq \mathcal{A}$, so $\ln x, \Phi_q^{\mathbb{O}}(x) \in \mathcal{A}$, and similarly $(\Phi_q^{\mathbb{O}})^{-1}(w) \in \operatorname{span}_{\mathbb{R}}\{1, w\} \subseteq \mathcal{A}$ for $w \in \mathcal{A} \setminus \Sigma_q^{\mathbb{O}}$. Thus both $A_q^{\mathbb{O}}(a, b)$ and $M_q^{\mathbb{O}}(a, b)$ remain inside $\mathcal{A} \hookrightarrow \mathbb{H}$.

(3) Immediate from $\Phi_q^{\mathbb{O}}(A_q^{\mathbb{O}}(a, b)) = \Phi_q^{\mathbb{O}}(a) + \Phi_q^{\mathbb{O}}(b)$ and associativity/commutativity of vector addition on $\mathbb{R}^8$.

(4) $(u + \zeta v) + \zeta(w + \zeta z) = u + \zeta v + \zeta w + \zeta(\zeta z)$ is manifestly symmetric under $v \leftrightarrow w$. For associativity, $(u + \zeta v) + \zeta w = u + \zeta(v + \zeta w) \iff \zeta w = \zeta(\zeta w) = \zeta^2 w$ (using left-alternativity $\zeta(\zeta w) = \zeta^2 w$) $\iff \zeta^2 = \zeta \iff \zeta \in \{0, 1\}$. The remaining claims are immediate. $\blacksquare$

---

### 3.2 Where Octonionic Non-Associativity Actually Switches On: Strip 2, Octonionic Rank, and $S^4 \subset S^7$

Theorem 3.1 proves that Strip 1 at real rank $q$ *never* detects non-associativity. Octonionic non-associativity switches on sharply via **two exact mechanisms** that bring three independent octonions into multiplicative contact:

**Theorem 3.2 (Strip-2 deformed power-law failure = octonionic associator; `[PROVED]`, verified `[NUMERICAL]`).**
*Fix real rank $q \in (0, 1]$, let $a = r e^{\theta\mathbf{n}_a} \in \mathbb{O}_-$, and let $b, c \in \mathbb{O}$ be octonionic exponents such that $b\,\Phi_q^{\mathbb{O}}(a)$, $c(b\,\Phi_q^{\mathbb{O}}(a))$, and $(cb)\,\Phi_q^{\mathbb{O}}(a)$ all avoid $\Sigma_q^{\mathbb{O}}$. Define the left-scalar Strip-2 law $M_q^L(a, b) := (\Phi_q^{\mathbb{O}})^{-1}(b\,\Phi_q^{\mathbb{O}}(a))$. Then:*
1. *(Exact $\Phi_q$-defect scaling identity)*
   $$\Phi_q^{\mathbb{O}}\bigl(M_q^L(a, cb)\bigr) - \Phi_q^{\mathbb{O}}\bigl(M_q^L(M_q^L(a, b), c)\bigr) = \bigl[c,\, b,\, \Phi_q^{\mathbb{O}}(a)\bigr] = \left((1 - q) + q\,\frac{\theta}{r\sin\theta}\right)\,[c, b, a] \tag{3.3}$$
   *(with the prefactor equal to $(1-q) + q/a$ when $a \in \mathbb{R}_{>0}$, where both sides vanish).*
2. *($q$-independent power-law criterion)* *The deformed power law holds if and only if the octonionic associator vanishes:*
   $$M_q^L\bigl(M_q^L(a, b),\, c\bigr) = M_q^L(a, cb) \iff [c, b, a] = 0, \qquad \text{independent of } q \in (0, 1]! \tag{3.4}$$
   *In particular, the identity holds identically on every quaternion subalgebra $\mathbb{H} \subset \mathbb{O}$, and fails generically on $\mathbb{O}$ (including at $q = 1$, where $\exp(c\ln\exp(b\ln a)) \neq \exp((cb)\ln a)$ precisely by $\frac{\theta}{r\sin\theta}[c, b, a]$ in log-coordinates).*

*Proof.* Applying $\Phi_q^{\mathbb{O}}$ to both sides directly yields $\Phi_q^{\mathbb{O}}(M_q^L(a, cb)) - \Phi_q^{\mathbb{O}}(M_q^L(M_q^L(a, b), c)) = (cb)\Phi_q^{\mathbb{O}}(a) - c(b\Phi_q^{\mathbb{O}}(a)) = [c, b, \Phi_q^{\mathbb{O}}(a)]$. Decomposing $a = a_0 + \mathbf{v}_a$ with $|\mathbf{v}_a| = r\sin\theta$, we have
$$\Phi_q^{\mathbb{O}}(a) = \bigl((1-q)a_0 + q\ln r\bigr) + \left((1-q) + q\,\frac{\theta}{r\sin\theta}\right)\mathbf{v}_a.$$
Since $\mathbb{R} = N(\mathbb{O})$ is the nucleus of $\mathbb{O}$, real parts drop out of the associator ($[c, b, \lambda] = 0$ for all $\lambda \in \mathbb{R}$), and $\mathbb{R}$-trilinearity gives
$$\bigl[c,\, b,\, \Phi_q^{\mathbb{O}}(a)\bigr] = \left((1-q) + q\,\frac{\theta}{r\sin\theta}\right)[c, b, \mathbf{v}_a] = \left((1-q) + q\,\frac{\theta}{r\sin\theta}\right)[c, b, a],$$
proving (3.3). Since $\Phi_q^{\mathbb{O}}$ is injective on $\mathbb{O}_-$ and $(1-q) + q\frac{\theta}{r\sin\theta} > 0$ everywhere on $\mathbb{O}_-$ for $q \in (0, 1]$, (3.4) follows immediately. $\blacksquare$

**Theorem 3.3 (Equatorial $4$-sphere $S^4 \subset S^7$ associator activation threshold; `[PROVED]`, verified `[NUMERICAL]`).**
*Let $S^4 := S^7 \cap (\mathbb{R}\cdot 1 \oplus W)$ be **any** equatorial $4$-sphere inside $S^7 \subset \mathbb{O}$ passing through $1$, where $W \subset \operatorname{Im}\mathbb{O}$ is a $4$-dimensional real linear subspace.*
1. *(Dimension obstruction)* *$S^4$ is not contained in any associative subalgebra of $\mathbb{O}$: every associative subalgebra of $\mathbb{O}$ has imaginary dimension $\le 3$ ($\dim\operatorname{Im}\mathbb{H} = 3$), whereas $\dim W = 4$.*
2. *(Explicit witness inside every $S^4$)* *For any two orthogonal unit vectors $u, v \in W$, there exists a unit vector $w \in W$ orthogonal to $\operatorname{span}\{u, v, uv\}$, and for every such triple $(u, v, w) \in (S^4)^3$,*
   $$[u, v, w] = 2(uv)w, \qquad \bigl|[u, v, w]\bigr| = 2 \neq 0. \tag{3.5}$$
3. *(Generic activation)* *For Lebesgue-almost every triple $(a, b, c) \in (S^4)^3$, the associator $[a, b, c] \neq 0$ is strictly nonzero. Consequently, $\dim = 4$ is the **exact minimal equatorial sphere dimension** inside $S^7$ through $1$ whose generic triples inevitably activate octonionic non-associativity in both Strip 2 ($M_q^L(M_q^L(a, b), c) \neq M_q^L(a, cb)$) and octonionic-rank Strip 1 ($A_q^L(a, b)$ with $(q, a, b) \in (S^4)^3$).*

*Proof.*
(1)–(2) Pick any two orthogonal unit vectors $u, v \in W \subset \operatorname{Im}\mathbb{O}$. Then $\mathcal{H} := \operatorname{span}_{\mathbb{R}}\{1, u, v, uv\} \cong \mathbb{H}$ is a $4$-dimensional quaternion subalgebra whose imaginary part $\operatorname{Im}\mathcal{H} = \operatorname{span}_{\mathbb{R}}\{u, v, uv\}$ has dimension $3$. Since $\dim W = 4 > 3$, $W \cap (\operatorname{Im}\mathcal{H})^\perp$ has dimension at least $1$, so it contains a unit vector $w \in W$ orthogonal to $1, u, v, uv$. By the Cayley–Dickson doubling theorem, $\mathbb{O} = \mathcal{H} \oplus \mathcal{H}w$ with $(p, q)(r, s) = (pr - \bar{s}q,\, sp + q\bar{r})$. Representing $u = (u, 0)$, $v = (v, 0)$, $w = (0, 1)$ (with $uv = -vu$), we compute directly:
$$(uv)w = (uv, 0)(0, 1) = (0, uv), \qquad u(vw) = (u, 0)(0, v) = (0, vu) = (0, -uv),$$
whence $[u, v, w] = (0, 2uv) = 2(uv)w$, with norm $|[u, v, w]| = 2|u||v||w| = 2$.

(3) The map $(a, b, c) \mapsto |[a, b, c]|^2$ is a non-negative real-analytic (polynomial) function on the connected real-analytic manifold $(S^4)^3$ which does not vanish identically by (3.5). Hence its zero locus is a proper real-analytic subvariety of $(S^4)^3$ of Lebesgue measure zero. By contrast, an equatorial $S^3 = S^7 \cap \mathcal{H}$ inside a quaternion subalgebra $\mathcal{H} \cong \mathbb{H}$ has $[a, b, c] \equiv 0$ identically, proving that $\dim = 4$ is the exact minimal dimension threshold. $\blacksquare$

**Theorem 3.4 (Octonionic rank $q \in \mathbb{O}$: exact 8D Jacobian, slice-breaking, and universal $2[q]2 = 4$; `[PROVED]`, verified `[NUMERICAL]`).**
*For an arbitrary octonionic rank $q = q_0 + \mathbf{q}_I \in \mathbb{O}$, define $\Phi_q^L(x) := (1 - q)x + q\ln x$ and $\Phi_q^R(x) := x(1 - q) + (\ln x)q$ on $\mathbb{O}_-$.*
1. *(Exact closed-form 8D Jacobian determinant)* *For every $q \in \mathbb{O}$ and every $x = r e^{\theta\mathbf{n}_x} \in \mathbb{O}_-$, with $c = \frac{\cos\theta}{r}$, $s = \frac{\sin\theta}{r}$, $\lambda = \frac{\theta}{r\sin\theta}$, and $R_1, R_2$ given by the exact same formulas as Theorem 2.5(3) (using the inner product $\mathbf{q}_I \cdot \mathbf{n}_x$ in $\operatorname{Im}\mathbb{O} \cong \mathbb{R}^7$),*
   $$\det D\Phi_q^L(x) = \det D\Phi_q^R(x) = \bigl(R_1(q, x)^2 + R_2(q, x)^2\bigr) \cdot \bigl|(1 - q) + \lambda q\bigr|^4 \ge 0. \tag{3.6}$$
   *At every positive real point $x_0 \in \mathbb{R}_{>0}$,*
   $$\det D\Phi_q^L(x_0) = \det D\Phi_q^R(x_0) = \left|(1 - q) + \frac{q}{x_0}\right|^8, \tag{3.7}$$
   *which is strictly positive for all $q \in \mathbb{O} \setminus \{x_0/(x_0 - 1)\}$ (in particular, for every non-real octonion $q \in \mathbb{O} \setminus \mathbb{R}$).*
2. *(Non-associative triple coupling in a single binary evaluation)* *For three independent octonions $(q, a, b) \in \mathbb{O} \times \mathbb{O}_- \times \mathbb{O}_-$ with $[q, a, b] \neq 0$, the sum $w = \Phi_q^L(a) + \Phi_q^L(b)$ escapes every quaternion subalgebra containing $q$, the locally inverted operation $A_q^L(a, b) = (\Phi_q^L)^{-1}(w)$ breaks slice-preservation with $[q, a, A_q^L(a, b)] \neq 0$ and $A_q^L(a, b) \neq A_q^R(a, b)$, while remaining commutative and locally associative in $(a, b)$ at fixed $q$.*
3. *(Universal octonionic $2[q]2 = 4$ invariance)* *Because $\mathbb{R} = Z(\mathbb{O}) = N(\mathbb{O})$ is both the center and the nucleus of $\mathbb{O}$, $\Phi_q^L(2) + \Phi_q^L(2) = \Phi_q^L(4)$ and $2\,\Phi_q^L(2) = \Phi_q^L(4)$ hold for **every** $q \in \mathbb{O}$ (and identically for every $(a, b) \in \mathcal{L}_1$ and $(a, b) \in \mathcal{L}_2^{\mathrm{full}}$). Since $\det D\Phi_q^L(4) = |1 - \frac{3}{4}q|^8 > 0$ for all $q \neq 4/3$, the locally defined octonionic Strip-1 and Strip-2 operations satisfy*
   $$2[1 + q]_L\, 2 = 2[2 + q]_L\, 2 = 4 \qquad (\forall q \in \mathbb{O} \setminus \{4/3\}). \tag{3.8}$$

*Proof.*
(1) Fix $q \in \mathbb{O}$ and $x \in \mathbb{O}_-$. By Artin's theorem, $\operatorname{Alg}_{\mathbb{R}}(q, x)$ is contained in a $4$-dimensional quaternion subalgebra $\mathcal{H} \cong \mathbb{H} \subset \mathbb{O}$. Decompose $\mathbb{O} = \mathcal{H} \oplus \mathcal{H}^\perp$ orthogonally. Since $q \in \mathcal{H}$, $L_q$ preserves $\mathcal{H}$; moreover, for $h_1 \in \mathcal{H}$ and $h_2 \in \mathcal{H}^\perp$, $\langle q h_2, h_1 \rangle = \langle h_2, \bar{q} h_1 \rangle = 0$ (since $\bar{q} h_1 \in \mathcal{H}$), so $L_q$ also preserves $\mathcal{H}^\perp$ (and likewise $L_{1-q}$). Meanwhile, since $\mathbb{C}_{\mathbf{n}_x} \subseteq \mathcal{H}$, we have $\mathcal{H}^\perp \subseteq (\mathbb{C}_{\mathbf{n}_x})^\perp$, on which $D\ln(x)$ acts simply as scalar multiplication $\lambda\,\mathrm{id}_{\mathcal{H}^\perp}$! Therefore $D\Phi_q^L(x) = L_{1-q} + L_q \circ D\ln(x)$ is **block diagonal** on $\mathcal{H} \oplus \mathcal{H}^\perp$:
- On $\mathcal{H} \cong \mathbb{H}$, its determinant is $R_1(q, x)^2 + R_2(q, x)^2$ by Theorem 2.5(3).
- On $\mathcal{H}^\perp \cong \mathbb{R}^4$, it acts as $L_{(1-q)+\lambda q}|_{\mathcal{H}^\perp}$. Since $|w h| = |w||h|$ in $\mathbb{O}$, this restriction is a $4$-dimensional orthogonal similitude of scaling factor $|(1-q) + \lambda q|$ (with positive orientation by connectedness of $\mathbb{O} \setminus \{0\}$), hence determinant $|(1-q) + \lambda q|^4$.

Multiplying the two block determinants proves (3.6); at $\theta = 0$ ($c = \lambda = 1/x_0, s = 0$), both factors equal $|(1-q) + q/x_0|^4$, yielding (3.7). Conjugation duality $\Phi_q^R(x) = \overline{\Phi_{\bar{q}}^L(\bar{x})}$ (conjugation on $\mathbb{O}$ has determinant $(-1)^7 = -1$ on both domain and codomain) gives $\det D\Phi_q^R = \det D\Phi_q^L$.

(2)–(3) Follow from the Inverse Function Theorem applied to (3.6)–(3.7) and the fact that $\mathbb{R} = Z(\mathbb{O}) = N(\mathbb{O})$ commutes and associates with all octonions. $\blacksquare$

*(Numerical checks in `scratch/verify_hypercomplex_rank.py`: (i) 8D Jacobian formula (3.6) matches numerical $8\times 8$ finite-difference Jacobians to relative error $\le 1.37 \times 10^{-9}$ (real $q$) and $\le 1.26 \times 10^{-8}$ (octonionic $q$); (ii) real-rank Strip-1 associativity error on $S^4 \subset S^7$ is $7.47 \times 10^{-16}$, whereas Strip-2 power-law defect is $3.62 \times 10^{-17}$ on $\mathbb{H}$ and $0.118831$ on $S^4 \subset S^7$, matching scaling identity (3.3) to $2.04 \times 10^{-16}$; (iii) at octonionic rank $q = 0.4 + 0.15e_1 + 0.2e_4$, 8D Newton converges with $|[q,a,b]| = 0.042426$, $|A_q^L - A_q^R| = 0.126717$, and $|[q,a,A_q^L]| = 0.049753$; (iv) across 20 random octonions $q \in \mathbb{O}$ including $10$ on $S^4 \subset S^7$, $2[1+q]_L 2 = 4$ holds to $3.25 \times 10^{-13}$ and $2[2+q]_L 2 = 4$ to $1.14 \times 10^{-12}$.)*

---

## Part IV — Hypercomplex $(s, u)$ and $(s, q)$ Interpolation: Honest Structural Assessment

To prevent notation clashes (cf. `paper4/sections/elliptic.tex` vs. `surface.tex`), we treat **both** the elliptic pencil $\Phi_s^{\mathrm{ell}}(u) = (1-s)u - s\zeta(u)$ on $E_\tau = \mathbb{C}/\Lambda$ and the $(s, q)$ generator surface $\Phi'_{s,q}(x) = [(1-q) + qx^{-s}]^{1/s}$ cleanly across $\mathbb{C}$, $\mathbb{D}$, and $\mathbb{H}$.

### 4.1 Complex $(s, u)$ and Complex $(s, q)$ (`[PROVED]`)

- **Complex elliptic pencil $(s, u) \in \mathbb{C} \times (\mathbb{C} \setminus \Lambda)$:** Completely natural and meromorphic. The derivative $D_s(u) = (1 - s) + s\wp(u)$ is an elliptic function of degree $2$ on $E_\tau$ with two zeros $u_\pm(s) \in E_\tau$ where $\wp(u_\pm) = -(1-s)/s$ (merging at a $2$-torsion point when $-(1-s)/s \in \{e_1, e_2, e_3\}$). Away from $\Lambda$ and $u_\pm(s)$, $\Phi_s^{\mathrm{ell}}$ is locally biholomorphic, inducing locally defined meromorphic operations $A_s^{\mathrm{ell}}, M_s^{\mathrm{ell}}$ with square-root branch points at $\Phi_s^{\mathrm{ell}}(u_\pm(s))$. (Indeed, the pairwise Lie-infiniteness proof of `paper4/sections/elliptic.tex` Thm. `thm:ell-lie-inf` already relies directly on this complex continuation.)
- **Complex $(s, q)$ surface:** For $s, q \in \mathbb{C}$ and $x \in \mathbb{C}_-$, $\Phi'_{s,q}(x) = [(1-q) + qx^{-s}]^{1/s}$ is holomorphic wherever $(1-q) + qx^{-s} \in \mathbb{C}_-$, realizing a complex incomplete-beta / Schwarz–Christoffel integral. At $s = 1$, it is Paper 3's complex-rank Construction A; at $s = 0$, $\Phi'_{0,q}(x) = e^{-q\operatorname{Log} x}$ is single-valued holomorphic on all of $\mathbb{C}_-$ for every $q \in \mathbb{C}$; at $s = -1$, it lifts to $\mathrm{PSL}_2(\mathbb{C})$ on $\mathbb{C}\mathbb{P}^1 = S^2$.

### 4.2 Dual $(s, u)$ and Dual $(s, q)$ (`[PROVED]` — Part I)

Dualizing $(s, u)$ or $(s, q)$ via $\mathbb{D} = \mathbb{R}[\varepsilon]/(\varepsilon^2)$ is completely unobstructed and globally functorial: it lifts both families to their exact tangent bundles (Prop. 1.3 and Thm. 1.4), encoding parameter velocities, stationary loci ($\mathcal{L}_1^{\mathrm{ell}}, \mathcal{L}_2^{\mathrm{ell}}$), and the flat two-parameter Lax connection (1.11).

### 4.3 Quaternionic $(s, u)$: Why Naive Slice-Regular Elliptic $\zeta(u)$ Fails vs. Genuine Hypercomplex Analogues

Unlike $\mathbb{C}$ and $\mathbb{D}$, lifting the elliptic pencil $(s, u)$ to a genuinely $4$-dimensional quaternionic torus $\mathbb{H}/\Lambda_4$ hits **two sharp, provable obstructions**.

**Theorem 4.1 (No-Go for slice-regular or Fueter-regular 4D elliptic pencils containing $+$; `[PROVED]`).**
1. *(No slice-meromorphic elliptic $\zeta$ on a 4D lattice $\Lambda_4 \subset \mathbb{H}$)* *Let $\Lambda_4 \subset \mathbb{H} \cong \mathbb{R}^4$ be any discrete lattice of rank $4$. No non-constant slice-meromorphic function $f$ on $\mathbb{H}$ can have a discrete $\Lambda_4$-invariant pole set $P \neq \emptyset$ (in particular, Weierstrass $\zeta$ and $\wp$ admit no slice-meromorphic extension quasi-periodic/periodic with respect to $\Lambda_4$).*
2. *(Addition generator $u$ is not Fueter-regular)* *Let $\mathcal{D} := \partial_{x_0} + \mathbf{i}\partial_{x_1} + \mathbf{j}\partial_{x_2} + \mathbf{k}\partial_{x_3}$ be the Cauchy–Fueter operator on $\mathbb{H}$. Then the identity map $\Phi_0(u) = u$ satisfies*
   $$\mathcal{D}(u) = 1 + \mathbf{i}^2 + \mathbf{j}^2 + \mathbf{k}^2 = -2 \neq 0. \tag{4.1}$$
   *Hence no linear pencil $\Phi_s(u) = (1 - s)u - s\zeta_{\Lambda_4}(u)$ starting from addition $\Phi_0(u) = u$ can be Fueter-regular for $s \neq 1$.*

*Proof.*
(1) By the Representation Formula for slice-regular/slice-meromorphic functions (`[CITED]`, Gentili–Struppa 2007/2013), if $f$ has a pole at $p = p_0 + \mathbf{v} \in \mathbb{H}$ with $\mathbf{v} \neq 0$, then $f$ must be singular along the entire $2$-sphere $p_0 + |\mathbf{v}|S^2$ (since slice-meromorphic functions are axially determined by their restriction to any two distinct half-slices, making the singular locus $\mathrm{SO}(3)$-invariant around $\mathbb{R}$). Because $\Lambda_4$ has rank $4$ over $\mathbb{Z}$, $\Lambda_4 \not\subset \mathbb{R}$; hence for any pole $p \in P$, translating by some $\lambda \in \Lambda_4$ produces a pole $p + \lambda \in P \setminus \mathbb{R}$, forcing an entire $2$-sphere of poles inside $P$ and contradicting discreteness of $P$.

(2) Direct computation: $\mathcal{D}(x_0 + x_1\mathbf{i} + x_2\mathbf{j} + x_3\mathbf{k}) = 1 + \mathbf{i}\cdot\mathbf{i} + \mathbf{j}\cdot\mathbf{j} + \mathbf{k}\cdot\mathbf{k} = 1 - 1 - 1 - 1 = -2 \neq 0$. (The Fueter-regular linear polynomials are instead spanned by $z_k := x_k - x_0\mathbf{e}_k$, $k = 1, 2, 3$, which do not span $u$.) $\blacksquare$

**Honest structural map of what DOES exist in 4D (`[NULL]` / `[PROVED]` / `[CITED-unverified]` / `[OPEN]`):**
1. **$\mathrm{SO}(3)$-revolution of the 2D elliptic pencil (`[NULL]` as a 4D elliptic theory):** Lifting a real-conjugate-invariant 2D lattice $\Lambda_2 \subset \mathbb{C}$ by axial symmetry defines $\Phi_s^{\mathrm{ell}}(u) = (1-s)u - s\zeta_{\Lambda_2}(u)$ as a slice-meromorphic function on $\mathbb{H} \setminus \bigcup_{\lambda \in \Lambda_2} (\operatorname{Re}\lambda + |\operatorname{Im}\lambda| S^2)$, locally invertible near $I = (0, 2\omega_1)$ with exact 4D Jacobian $|D_s(z)|^2(\operatorname{Im}\Phi_s^{\mathrm{ell}}(z)/\operatorname{Im} z)^2$. However, it has no 4D lattice periodicity — it is purely the $\mathrm{SO}(3)$-revolution of the 2D complex elliptic pencil.
2. **Fueter–Weierstrass / monogenic elliptic functions on $\mathbb{R}^4/\Lambda_4$ (`[CITED-unverified]` / `[OPEN]`):** In classical hypercomplex analysis (Fueter 1935/1948; Ryan 1995; Kraußhar, *Generalized Analytic Automorphic Forms in Hypercomplex Spaces*, Birkhäuser 2004 `[CITED-unverified]`), the genuine 4D lattice analogues of $\wp$ and $\zeta$ are built as Eisenstein-type series from the Cauchy–Fueter kernel $q_0(x) = \bar{x}/|x|^4$ ($\mathcal{D} q_0 = 0$ on $\mathbb{H} \setminus \{0\}$) and its derivatives (with convergence subtractions for 4D lattices). Because $\mathcal{D}(u) = -2 \neq 0$ (Theorem 4.1(2)) and Fueter-regularity is not preserved under composition or inversion, constructing an associative transported group law $\Phi^{-1}(\Phi(a) + \Phi(b))$ from Fueter–Weierstrass primitives does not stay inside the Fueter-regular category and remains **`[OPEN]`** (and likely structurally obstructed as an algebraic group extension, since a 4D real torus $\mathbb{R}^4/\Lambda_4$ carries no quaternionic algebraic group structure analogous to $E^\natural$).
3. **Genuine quaternionic $(s, q)$ surface via $\mathrm{PSL}_2(\mathbb{H})$ on $S^4$ (`[PROVED]` + `[OPEN]`):** By contrast, the **$(s, q)$ generator surface** lifts naturally to $\mathbb{H}$ along *three* distinct axes:
   - Real $(s, q)$ with $x \in \mathbb{H}_-$: slice-regular with exact 4D Jacobian $|\Phi'_{s,q}(z)|^2(\operatorname{Im}\Phi_{s,q}(z)/\operatorname{Im} z)^2$.
   - $s = -1$ (conformal/projective axis): lifts natively to the genuinely non-commutative associative law $a \circ_{t,e}^{\mathbb{H}} b$ in $\mathrm{Aff}_1(\mathbb{H}) \subset \mathrm{PSL}_2(\mathbb{H}) \cong \mathrm{SO}^+(5, 1)$ acting on $\mathbb{H}\mathbb{P}^1 \cong S^4$ (Proposition 2.6).
   - $s = 1$ (Construction A) and $s = 0$ (Box–Cox) with quaternionic rank $q \in \mathbb{H}$: breaks slice-regularity and mixes the $(\mathbf{n}_q, \mathbf{n}_x, \mathbf{n}_q \times \mathbf{n}_x)$ frame while preserving $2[q]2 = 4$ universally (Theorem 2.5).
   - **`[OPEN]`:** Classifying all non-commutative associative laws on $\mathbb{H}$ arising from $\mathrm{PSL}_2(\mathbb{H})$ Möbius conjugations $\theta^{-1}(\theta(u)\theta(v))$ beyond $\mathrm{Aff}_1(\mathbb{H})$, and determining the global injectivity domain (beyond the local IFT region $\{R_1^2 + R_2^2 > 0\}$) of $\Phi_q^L$ for non-real $q \in \mathbb{H}$ and $q \in \mathbb{O}$.

---

## 5. Comparative Summary Across $\mathbb{R}$, $\mathbb{D}$, $\mathbb{C}$, $\mathbb{H}$, and $\mathbb{O}$

| Algebra $\mathbb{A}$ | $\dim_{\mathbb{R}}$ | Half-inverse locus ($\zeta^2 = -1$) | $\star_\zeta$ medial? | Real-$q$ Strip 1 $A_q$ | Real-$q$ Strip 2 power law $M_q^L(M_q^L(a,b),c)=M_q^L(a,cb)$ | Rank $q \in \mathbb{A}$: $2[q]2 = 4$ holds for | $\det D\Phi_q^L(x_0)$ ($x_0 > 0$) | Projective $s = -1$ group & space |
|---|---|---|---|---|---|---|---|---|
| $\mathbb{R}$ | $1$ | $\emptyset$ (obstructed) | Yes | Assoc., comm. | Holds | $q \neq \frac{4}{3}$ | $(1-q + q/x_0)$ | $\mathrm{PSL}_2(\mathbb{R})$ on $S^1$ ($\dim 3$) |
| $\mathbb{D}$ | $2$ | $\emptyset$ ($\varepsilon^2 = 0$) | Yes | Assoc., comm. ($\cong \mathbb{D}$) | Holds ($\mathbb{D}$-module) | $q_0 \neq \frac{4}{3}$ | $(1-q_0 + q_0/x_0)^2$ | $T\mathrm{PSL}_2(\mathbb{R})$ on $TS^1$ ($\dim 6$) |
| $\mathbb{C}$ | $2$ | $S^0 = \{\pm i\}$ | Yes | Assoc., comm. (off slit) | Holds (off slit) | $q \neq \frac{4}{3}$ | $|1-q + q/x_0|^2$ | $\mathrm{PSL}_2(\mathbb{C}) \cong \mathrm{SO}^+(3,1)$ on $S^2$ ($\dim 6$) |
| $\mathbb{H}$ | $4$ | $S^2$ ($\mathrm{SU}(2)$ holonomy $e^{\frac{\Omega}{2}\mathbf{n}_1}$) | Yes | Assoc., comm. (off $\Sigma_q^{\mathbb{H}}$); $q=1$ is Log-Euclidean | Holds (off $\Sigma_q^{\mathbb{H}}$) | **Every $q \in \mathbb{H} \setminus \{\frac{4}{3}\}$** | $|1-q + q/x_0|^4$ | $\mathrm{PSL}_2(\mathbb{H}) \cong \mathrm{SO}^+(5,1)$ on $S^4$ ($\dim 15$) |
| $\mathbb{O}$ | $8$ | $S^6$ (non-assoc. triples) | **Yes** (left-alt.) | **Still assoc., comm.** (off $\Sigma_q^{\mathbb{O}}$) | **Fails iff $[c, b, a] \neq 0$** (generic on $S^4 \subset S^7$) | **Every $q \in \mathbb{O} \setminus \{\frac{4}{3}\}$** | $|1-q + q/x_0|^8$ | No $\mathrm{PSL}_2(\mathbb{O})$ matrix group; $\mathbb{O}\mathbb{P}^1 \cong S^8$ via $\mathrm{Spin}(9,1)$ (`[CITED]`) |

### Numerical Verification Certificate (`scratch/verify_hypercomplex_rank.py`)

All quantitative claims were verified in a single self-contained Python run (`OMP_NUM_THREADS=4`):
- **Part I ($\mathbb{D}$):** Global inversion ($2.16 \times 10^{-15}$), associativity ($1.60 \times 10^{-14}$), $\mathbb{D}$-module axioms ($7.11 \times 10^{-15}$), moving dual identity ($2.22 \times 10^{-16}$), Strip-1/2 closed-form jets vs. finite differences ($\le 6.22 \times 10^{-9}$) and locus vanishing on $\mathcal{L}_1, \mathcal{L}_2^{\mathrm{full}}$ ($\le 6.15 \times 10^{-16}$), $(s,q)$ limit at $s=0$ ($7.81 \times 10^{-9}$), two-parameter Lax and zero-curvature identities ($\le 7.38 \times 10^{-5}$ FD), and dual elliptic pencil formula ($9.80 \times 10^{-11}$).
- **Part II ($\mathbb{H}$):** Mediality of $\star_\zeta$ ($2.39 \times 10^{-15}$), $\mathrm{SU}(2)$ Berry holonomy on octant ($3.14 \times 10^{-16}$) and 25 random spherical triangles ($5.74 \times 10^{-15}$), exact 4D Jacobians (real $q$: $1.29 \times 10^{-9}$; quaternionic $q$ Left/Right: $9.67 \times 10^{-9} / 6.15 \times 10^{-9}$), Log-Euclidean BCH defect ($0.476773$ vs. $4.19 \times 10^{-16}$ commuting), quaternionic-rank left/right splitting ($|A_q^L - A_q^R| = 0.243087$), universal $2[q]2 = 4$ over 20 random $q \in \mathbb{H}$ ($5.96 \times 10^{-14}$), $\mathrm{Aff}_1(\mathbb{H})$ associativity ($1.54 \times 10^{-14}$) and $2 \circ 2 = 4$ ($6.87 \times 10^{-16}$), and generic homographic non-associativity ($0.064599$) vs. Möbius-conjugated associativity ($2.29 \times 10^{-16}$).
- **Part III ($\mathbb{O}$):** Cayley–Dickson norm-multiplicativity ($1.78 \times 10^{-15}$), alternativity ($1.62 \times 10^{-14}$), $S^7$-mediality ($8.52 \times 10^{-15}$), $|[e_1, e_2, e_4]| = 2.000000$, exact 8D Jacobians (real $q$: $1.37 \times 10^{-9}$; octonionic $q$: $1.26 \times 10^{-8}$), real-rank Strip-1 associativity on $S^4 \subset S^7$ ($7.47 \times 10^{-16}$), Strip-2 defect ($3.62 \times 10^{-17}$ on $\mathbb{H}$ vs. $0.118831$ on $S^4 \subset S^7$) matching the exact scaling identity (3.3) to $2.04 \times 10^{-16}$, octonionic-rank slice-breaking ($|[q, a, A_q^L]| = 0.049753$, $|A_q^L - A_q^R| = 0.126717$), and universal $2[q]2 = 4$ across 20 random octonions including $S^4 \subset S^7$ (Strip 1: $3.25 \times 10^{-13}$, Strip 2: $1.14 \times 10^{-12}$).
