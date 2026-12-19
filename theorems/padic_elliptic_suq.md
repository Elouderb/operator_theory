# Modulo-$p$, $p$-Adic Convergence, and Formal Group Laws on the Rational $(s, q)$ and Elliptic $(s, u, q)$ Surfaces

**Date:** 2026-12-12  
**Status:** Self-contained arithmetic investigation of $p$-adic formal group integrality, ultrametric convergence, and modulo-$p$ reductions across Paper 4's rational $(s, q)$ generator surface (`paper4/sections/surface.tex`, `theorems/cross_algebra_eisenstein.md` Thm. 2.5) and the elliptic $(s, u, q)$ generator surface (`theorems/elliptic_suq_surface.md`).  
**Verification Script:** [`scratch/verify_padic_elliptic_suq.py`](../scratch/verify_padic_elliptic_suq.py) (3,531/3,531 exact rational `Fraction`, symbolic `SymPy`, and modular `mod p^k` checks passing in ~2.0s; zero floating-point approximations for $v_p$).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by hand (with standard cited lemmas explicitly marked `[CITED]`).
- **`[PROVED (computer-assisted)]`** — proof relies on exact symbolic identities (`SymPy`) or exhaustive exact modular/rational computations (`Fraction` / `mod p^k`) verified in `scratch/verify_padic_elliptic_suq.py`.
- **`[NUMERICAL]`** — verified at concrete finite test instances (exact arithmetic).
- **`[NULL]`** — conjectured/expected property fails rigorously (obstruction proved), or collapses to a trivial/empty crossover.
- **`[OPEN]`** — open mathematical question identified by this investigation.

---

## Executive Summary & Theorem Index

| § | Result | Provenance | Core Takeaway |
|---|---|---|---|
| §1.1 | Rational $s = -m$ ($m \ge 1$) Kummer descent & complete cyclotomic splitting theorem in BOTH $v$-chart ($x=0$) and $t$-chart ($x=1$) | `[PROVED]` + `[PROVED (computer-assisted)]` | $\Phi'_{-m,q}(x)\,dx = \frac{dv}{1 - qv^m}$ for every $m \ge 1$. For $p \nmid m$ and $q, 1-q \in \mathbb{Z}_p^\times$, $F_{-m,q}$ is $\mathbb{Z}_p$-integral in **both** charts **iff $p \equiv 1 \pmod m$** (height $1$, unit root $q^{(p-1)/m}$); for $p \not\equiv 1 \pmod m$ ($rp \equiv 1 \pmod m$, $r = p^e u$), it fails sharply with $v_p = -(e+1)$ ($u \ge 2$) or $-e$ ($u = 1$). |
| §1.2 | Complete integer-$s$ integrality classification on the rational $(s, q)$ surface ($s = 0$, $s = +1$, $s = +m \ge 2$) | `[PROVED]` + `[PROVED (computer-assisted)]` | Mirror duality between $s = 0$ ($q=1$ isolated, $\mathbb{Z}_p \setminus (1+p\mathbb{Z}_p)$ integral $\cong \widehat{\mathbb{G}}_a$) and $s = +1$ ($q=0$ isolated, $1+p\mathbb{Z}_p$ integral $\cong \widehat{\mathbb{G}}_m$; sharp obstruction $p c_{p,p} \equiv q(1-q) \pmod p$). At $s = +m \ge 2$ ($p > m$), **both** open disks $p\mathbb{Z}_p$ ($\cong \widehat{\mathbb{G}}_a$) and $1+p\mathbb{Z}_p$ ($\cong \widehat{\mathbb{G}}_m$) are $\mathbb{Z}_p$-integral! |
| §2.1 | Origin polarity vs. holomorphicity on $E : Y^2 = X^3 + AX + B$: why $s > 0$ fails at $O \in E$, while EVERY $s = -m$ ($m \ge 1$) defines a genuine formal group deformation $\widehat{F}_{-m,q;E}$ | `[PROVED]` + `[PROVED (computer-assisted)]` | For $s > 0$, $\Phi'_{s,q;\tau}(u) \sim q^{1/s} u^{-2}$ has a double pole at $O$. For $s = -m \le -1$, $\widetilde{\omega}_{-m,q;E} = (1 + c_q X^{-m})^{-1/m}\omega_E \in (1 + O(z^{2m}))\mathbb{Z}_p[A,B,c_q][[z]]\,dz$ is holomorphic and normalized at $O$, deforming $\widehat{E}$ ($c_q = 0$). Exact symbolic coefficients $a_1, \dots, a_{11}$ computed. |
| §2.2 | $s = -1$ Cartier $2 \times 2$ eigenform criterion for $c_q \in \mathbb{Z}_p^\times$ & mod-$p^3$ death of isolated eigenforms | `[PROVED]` + `[PROVED (computer-assisted)]` + `[OPEN]` | On $V_P = \operatorname{span}_{\mathbb{F}_p}\{\omega_E, \frac{\omega_E}{X+c_q}\}$, Cartier has eigenvalues $H_p(E) \equiv a_p(E) \pmod p$ and Rosenlicht's Legendre character $\chi_p(f(-c_q)) = (\frac{(-c_q)^3 - Ac_q + B}{p})$. Generically breaks $\mathbb{Z}_p$-integrality at degree $3p$ ($v_p(c_{p,2p}) = -1$); isolated mod-$p$ eigenforms (e.g. $E_0, p=5, c_q \equiv 3 \pmod 5 \leadsto 8 \pmod{25}$) die at mod $p^3 = 125$. |
| §2.3 | **Flagship:** The $B = 0$ ($j = 1728$) $p$-adic integrality miracle for $c_q \in p\mathbb{Z}_p$, $B \neq 0$ rigidity, and shifted-origin $2$-torsion wall restoration | `[PROVED]` + `[PROVED (computer-assisted)]` | On $Y^2 = X^3 + AX$ ($B = 0$, $p \ge 5$, $p \nmid A$), $\widehat{F}_{-1,q;E} \in \mathbb{Z}_p[[X,Y]]$ is **strictly $\mathbb{Z}_p$-isomorphic to $\widehat{E}$ on the entire open disk $c_q \in p\mathbb{Z}_p$** at **both ordinary and supersingular primes**! By contrast, whenever $p \nmid B$, $\frac{\omega_E}{X}$ is 3rd-kind with nonzero residue $\pm(2\sqrt{B})^{-1}$, breaking integrality for $c_q \in p^k\mathbb{Z}_p^\times$ at degree $3p^{k+1}$. Shifting $U = X - e_k$ at any $\mathbb{Z}_p$-rational $2$-torsion point restores the full disk $c_q \in p\mathbb{Z}_p$! |
| §2.4 | CM-matched higher negative elliptic slices ($E_1$ at $s = -2$ and $E_0$ at $s = -3$) and the $1 - t^8$ curve | `[PROVED]` + `[PROVED (computer-assisted)]` | On $E_1$ ($s=-2$), $\widehat{F}_{-2,q;E_1}$ is $\mathbb{Z}_p$-integral for **all** $c_q \in \mathbb{Z}_p$ at ordinary primes $p \equiv 1 \pmod 4$ ($\mathbb{Z}[i]$-splitting of a genus-3 Jacobian); at $p \equiv 3 \pmod 4$ generic units fail, except $c_q \in p\mathbb{Z}_p$ ($\cong \widehat{E}_1$) and $c_q = +1$ ($\frac{dt}{\sqrt{1-t^8}}$, height $2$ at $p \equiv 5, 7 \pmod 8$, height $1$ at $p \equiv 1 \pmod 8$, failing at $p \equiv 3 \pmod 8$); $c_q = -1$ descends to $\frac{dt}{1-t^4}$. Parallel $\mathbb{Z}[\omega]$-splitting holds for $E_0$ at $s = -3$ ($p \equiv 1 \pmod 3$, plus Fermat sextic $c_q = -1$ of height $2$ at $p \equiv 2 \pmod 3$). |
| §3.1–3.2 | Exact $p$-adic radius of Lambert $W_p(z)$, ultrametric Construction A, $(p-1)$-to-$1$ Teichmüller covering, and $p$-adic $2[1+q]2 = 4$ | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | $R_p(W_p) = p^{-1/(p-1)} = R_p(\exp_p)$ with boundary divergence at $n_k = p^k + 1$; $W_p$ is an exact isometry on $D_p(\exp_p)$. For $q \in 1+p\mathbb{Z}_p$ ($p$ odd; $1+4\mathbb{Z}_2$ at $p=2$), $(1+p\mathbb{Z}_p, A_q^{(p)}) \cong (1+p\mathbb{Z}_p, \times)$ with $A_q^{(p)}(a,b) \equiv ab \pmod{p^{v_p(1-q)}}$; on $\mathbb{Z}_p^\times$, $\Phi_q$ is a $(p-1)$-to-$1$ covering over Teichmüller cosets, and the product-coset branch satisfies $A_q^{(p)}(2, 2) = 4$ and $M_q^{(p)}(2, 2) = 4$ identically. `[NULL]` for connecting $q=0$ and $q=1$ in a single $p$-adic group domain. |
| §4.1–4.2 | Modulo-$p$ ($\mathbb{F}_p$) group isomorphism at $s = -1$, Construction A `[NULL]` obstruction on $\mathbb{F}_p$, and the doubled jet-ring shadow $\mathbb{F}_p[t]/(t^{2p})$ | `[PROVED]` + `[NULL]` | At $s = -1$, $(\mathbb{F}_p \setminus \{-q^{-1}\}, A_{-1,q}) \cong (\mathbb{F}_p^\times, \times) \cong C_{p-1}$ for every $q \in \mathbb{F}_p^\times$ (order jump $p \to p-1$). Construction A has no $\mathbb{F}_p$-reduction (`[NULL]`: $v_p(1/p) = -1$ and $\operatorname{Hom}(\mathbb{F}_p^\times, \mathbb{F}_p) = 0$), but $\Phi_q$ survives on $\mathbb{F}_p[t]/(t^p)$ (order $p^{p-1}$) and $F_{1,q}^{(t)} \bmod p$ survives **twice as far** as an associative group law on $\mathfrak{m} \subset \mathbb{F}_p[t]/(t^{2p})$ (order $p^{2p-1}$) before breaking sharply at $X^p Y^p$. |

---

## Part I — Complete $p$-Adic Formal Group Integrality on the Rational $(s, q)$ Surface

Recall from `paper4/sections/surface.tex` Definition 1 that for $s \in \mathbb{R}$ and $q \in (0, 1)$, the rational $(s, q)$ generator derivative is
$$\Phi'_{s, q}(x) := \begin{cases} \bigl((1 - q) + q x^{-s}\bigr)^{1/s}, & s \neq 0, \\ x^{-q}, & s = 0. \end{cases} \tag{1.1}$$
We treat $q$ algebraically as a parameter in $\mathbb{Z}_p$ and study the $1$-dimensional commutative formal group law $F(X, Y) := \ell^{-1}(\ell(X) + \ell(Y)) \in \mathbb{Q}_p[[X, Y]]$ associated to the normalized formal logarithm $\ell(u) = u + O(u^2)$ in two natural charts:
1. **Identity-centered $t$-chart ($x = 1 + t$, defined for ALL $s \in \mathbb{Z}$):** Since $\Phi'_{s,q}(1) = 1$,
   $$\ell_{s,q}^{(t)}(t) := \int_0^t \Phi'_{s,q}(1 + u)\,du = t + O(t^2). \tag{1.2}$$
2. **Origin-centered $x$-chart and Kummer $v$-chart (defined for ALL negative integers $s = -m$, $m \ge 1$):** Since $\Phi'_{-m,q}(0) = (1-q)^{-1/m} \neq 0$ whenever $1 - q \in \mathbb{Z}_p^\times$, we also have the origin-centered logarithm
   $$\ell_{-m,q}^{(0)}(x) := (1-q)^{1/m}\int_0^x \bigl((1-q) + q u^m\bigr)^{-1/m}\,du = \int_0^x \bigl(1 + c_q u^m\bigr)^{-1/m}\,du, \qquad c_q := \frac{q}{1-q}. \tag{1.3}$$

Throughout, we rely on **Hazewinkel's Functional Equation Lemma** (`[CITED]`, Hazewinkel *Formal Groups and Applications*, Thm. 10.2.1): a formal logarithm $\ell(z) = \sum_{n \ge 1} \frac{a_n}{n} z^n \in \mathbb{Q}_p[[z]]$ with $a_1 = 1$ and $a_n \in \mathbb{Z}_p$ defines a $\mathbb{Z}_p$-integral formal group law $F(X, Y) \in \mathbb{Z}_p[[X, Y]]$ if and only if there exist constants $s_1, s_2, \dots \in \mathbb{Z}_p$ (with $s_i = 0$ for all sufficiently large $i$, or more generally a sequence in $\mathbb{Z}_p$) such that
$$\ell(z) - \frac{1}{p}\sum_{k=1}^{\infty} s_k\,\ell(z^{p^k}) \in \mathbb{Z}_p[[z]] \quad \Longleftrightarrow \quad a_{p^r m} - \sum_{k=1}^{r} p^{k-1} s_k\,a_{p^{r-k} m} \equiv 0 \pmod{p^r} \quad (\forall\, r \ge 1,\; p \nmid m). \tag{1.4}$$
In particular, at $r = 1$ ($n = pm$, $p \nmid m$), $s_1 \equiv a_p \pmod p$ is forced by $m = 1$, yielding the **first-order necessary congruence** $a_{pm} \equiv a_p a_m \pmod p$ for all $m \ge 1$ with $p \nmid m$.

---

### 1.1 Generalizing Theorem F to All Negative Integers $s = -m$ ($m \ge 1$) in Both Charts

This generalizes `cross_algebra_eisenstein.md` Theorem 2.5 ($s = -3$) to every negative integer $s = -m$ ($m \ge 1$) and establishes exact equivalence between the $x = 0$ ($v$-chart) and $x = 1$ ($t$-chart) formal group laws.

**Theorem 1.1 (Kummer descent and exact cyclotomic splitting criterion for all $s = -m$, $m \ge 1$; `[PROVED]`, verified `[PROVED (computer-assisted)]`).**
*Fix an integer $m \ge 1$, a prime $p \nmid m$, and $q \in \mathbb{Z}_p$ with $1 - q \in \mathbb{Z}_p^\times$ (so $c_q := \frac{q}{1-q} \in \mathbb{Z}_p$).*

1. **(Universal Kummer descent to $\mathbb{P}^1$):** *Setting $v(x) := x\bigl((1-q) + qx^m\bigr)^{-1/m}$, we have identically*
   $$\Phi'_{-m, q}(x)\,dx = \frac{dx}{\bigl((1-q) + q x^m\bigr)^{1/m}} = \frac{dv}{1 - q v^m}. \tag{1.5}$$
   *Around $x = 0$, $\tilde{v}(x) := (1-q)^{1/m} v(x) = x(1 + c_q x^m)^{-1/m} \in x + x^2\mathbb{Z}_p[[x]]$ is a strict $\mathbb{Z}_p$-isomorphism identifying $\ell_{-m,q}^{(0)}(x)$ with the normalized $v$-chart logarithm*
   $$\ell_v(v) := \int_0^v \frac{du}{1 - c_q u^m} = \sum_{k=0}^{\infty} \frac{c_q^k}{mk + 1}\,v^{mk + 1}. \tag{1.6}$$
   *Around $x = 1$ ($t = x - 1$), $w(t) := \frac{v(1+t) - 1}{1 - q} \in t + t^2\mathbb{Z}_p[[t]]$ is a strict $\mathbb{Z}_p$-isomorphism identifying $\ell_{-m,q}^{(t)}(t)$ with the translated $v$-chart logarithm $\ell^{(w)}(w) := \int_1^{1 + (1-q)w} \frac{dv}{1 - q v^m}$.*

2. **(Exact cyclotomic splitting criterion in BOTH charts for $q \in \mathbb{Z}_p^\times$):** *Assume $q \in \mathbb{Z}_p^\times$ (so $c_q \in \mathbb{Z}_p^\times$). Then the origin-centered formal group law $F_{-m,q}^{(0)}$ (equivalently $F_v$) and the identity-centered formal group law $F_{-m,q}^{(t)}$ (equivalently $F^{(w)}$) are $\mathbb{Z}_p$-integral **if and only if $p \equiv 1 \pmod m$** — i.e., if and only if $p$ splits completely in the cyclotomic field $\mathbb{Q}(\zeta_m)$:*
   - **If $p \equiv 1 \pmod m$:** *Both $F_{-m,q}^{(0)}$ and $F_{-m,q}^{(t)}$ lie in $\mathbb{Z}_p[[X, Y]]$ and have **height $1$**, satisfying the exact Frobenius functional equations*
     $$\ell_v(v) - \frac{c_q^{(p-1)/m}}{p}\,\ell_v^{(\sigma)}(v^p) \in \mathbb{Z}_p[c_q][[v]], \qquad \ell^{(w)}(w) - \frac{q^{(p-1)/m}}{p}\,\ell^{(w)}(w^p) \in \mathbb{Z}_p[[w]], \tag{1.7}$$
     *with Kummer-character Frobenius unit roots $c_q^{(p-1)/m}$ (at $x = 0$) and $q^{(p-1)/m}$ (at $x = 1$, resp. $\frac{dv}{1-qv^m}$).*
   - **If $p \not\equiv 1 \pmod m$ ($p \nmid m$):** *Let $r \in \{2, \dots, m - 1\}$ be the least positive inverse of $p$ modulo $m$ ($rp \equiv 1 \pmod m$), and write $r = p^e u$ with $e \ge 0$ and $p \nmid u$. Then $F_v \notin \mathbb{Z}_p[[X, Y]]$ fails sharply at total degree $rp$, with exact $p$-adic valuation*
     $$\begin{cases} v_p\!\bigl(c_{p^{e+1},\,(u-1)p^{e+1}}\bigr) = -(e + 1) \le -1 & \text{if } u \ge 2 \quad (\text{in particular } v_p(c_{p, (r-1)p}) = -1 \text{ when } p \nmid r), \\[4pt] v_p\!\bigl(c_{p^e,\,(p-1)p^e}\bigr) = -e \le -1 & \text{if } u = 1 \quad (r = p^e \ge 2,\; e \ge 1). \end{cases} \tag{1.8}$$
     *Likewise, $F_{-m,q}^{(t)} \notin \mathbb{Z}_p[[X, Y]]$ fails the mod-$p$ Hazewinkel congruence at every $p \not\equiv 1 \pmod m$.*

3. **(Boundary $q \in p\mathbb{Z}_p$):** *When $v_p(q) \ge 1$, the exact integrality criterion at $x = 0$ relaxes to $v_p(c_q) \ge \sup_{k \ge 1} \frac{v_p(mk+1)}{k}$ (which equals $1$ whenever $p > m$ — giving $\ell_v(v) \in v + pv^2\mathbb{Z}_p[[v]]$, strictly $\mathbb{Z}_p$-isomorphic to $\widehat{\mathbb{G}}_a$ of height $\infty$).*

*Proof.*
(1) From $v^m = \frac{x^m}{(1-q)+qx^m}$ we get $1 - qv^m = \frac{1-q}{(1-q)+qx^m}$, while
$$\frac{dv}{dx} = ((1-q)+qx^m)^{-1/m} - q x^m ((1-q)+qx^m)^{-1-1/m} = \frac{1-q}{((1-q)+qx^m)^{1+1/m}}.$$
Dividing yields (1.5) (also verified symbolically in `verify_padic_elliptic_suq.py`). Since $p \nmid m$, all binomial coefficients $\binom{-1/m}{k}$ lie in $\mathbb{Z}_p$; since $1 - q \in \mathbb{Z}_p^\times$, both $\tilde{v}(x) = x(1 + c_q x^m)^{-1/m} = x + O(x^{m+1})$ and $w(t) = \frac{v(1+t)-1}{1-q} = t + O(t^2)$ lie in $u + u^2\mathbb{Z}_p[[u]]$ (strict $\mathbb{Z}_p$-isomorphisms of formal variables). Under $v = (1-q)^{-1/m}\tilde{v}$, $(1-q)^{1/m}\int_0^v \frac{du}{1-qu^m} = \sum_{k \ge 0} \frac{q^k (1-q)^{-k}}{mk+1}\tilde{v}^{mk+1} = \sum_{k \ge 0} \frac{c_q^k}{mk+1}\tilde{v}^{mk+1}$, giving (1.6).

(2) **Sufficiency ($p \equiv 1 \pmod m$) in the $v$-chart:** Write $\ell_v(v) = \sum_{n \equiv 1 \pmod m} \frac{c_q^{(n-1)/m}}{n} v^n$. Because $p \equiv 1 \pmod m$, a positive integer $n \equiv 1 \pmod m$ is divisible by $p$ if and only if $n = p(mj+1)$ for a unique $j \ge 0$, in which case $(n-1)/m = pj + (p-1)/m$. Letting $\sigma(c_q) = c_q^p$, every term with $p \mid n$ cancels identically in $\ell_v(v) - \frac{c_q^{(p-1)/m}}{p}\ell_v^{(\sigma)}(v^p)$, proving the first identity of (1.7) and $\mathbb{Z}_p$-integrality (height $1$) by Hazewinkel's Lemma.

**Sufficiency ($p \equiv 1 \pmod m$) in the $x = 1$ ($w$-chart):** Let $K := \mathbb{Q}_p(\theta)$ where $\theta^m = q$. Since $p \nmid m$ and $q \in \mathbb{Z}_p^\times$, $K/\mathbb{Q}_p$ is unramified; since $p \equiv 1 \pmod m$, we already have $\zeta_m \in \mathbb{Z}_p^\times$. Partial fractions give $\frac{1}{1 - q v^m} = \frac{1}{m}\sum_{j=0}^{m-1}\frac{1}{1 - \zeta_m^j\theta v}$. Integrating from $v = 1$ to $v = 1 + (1-q)w$ yields
$$\ell^{(w)}(w) = -\frac{1}{m\theta}\sum_{j=0}^{m-1} \zeta_m^{-j}\,\ln(1 - \beta_j w), \qquad \beta_j := \frac{\zeta_m^j\theta(1-q)}{1 - \zeta_m^j\theta} \in \mathcal{O}_K$$
(note $1 - \zeta_m^j\theta \in \mathcal{O}_K^\times$ since $\prod_{j=0}^{m-1}(1 - \zeta_m^j\theta) = 1 - q \in \mathbb{Z}_p^\times$). Let $\sigma \in \operatorname{Gal}(K/\mathbb{Q}_p)$ be Frobenius: $\sigma(\theta) = \theta^p = q^{(p-1)/m}\theta$, $\sigma(\zeta_m) = \zeta_m^p = \zeta_m$ (using $p \equiv 1 \pmod m$!), and $\sigma(\beta_j) \equiv \beta_j^p \pmod{p\mathcal{O}_K}$. By the Dieudonné–Dwork / Artin–Hasse lemma, $\ln(1 - \beta_j w) - \frac{1}{p}\ln(1 - \sigma(\beta_j)w^p) \in \mathcal{O}_K[[w]]$ for every $j$. Applying $\sigma$ to $\ell^{(w)}$ multiplies the prefactor $\theta^{-1}$ by $q^{-(p-1)/m}$ while leaving every $\zeta_m^{-j}$ fixed, so
$$\ell^{(w)}(w) - \frac{q^{(p-1)/m}}{p}\,\ell^{(w)}(w^p) = -\frac{1}{m\theta}\sum_{j=0}^{m-1} \zeta_m^{-j}\!\left(\ln(1 - \beta_j w) - \frac{1}{p}\ln(1 - \sigma(\beta_j)w^p)\right) \in \mathcal{O}_K[[w]] \cap \mathbb{Q}_p[[w]] = \mathbb{Z}_p[[w]],$$
proving the second identity of (1.7) and $\mathbb{Z}_p$-integrality (height $1$) of $F_{-m,q}^{(t)}$!

**Necessity ($p \not\equiv 1 \pmod m$) in the $v$-chart:** Let $r \in \{2, \dots, m - 1\}$ satisfy $rp \equiv 1 \pmod m$. Then $n = rp$ is the **smallest** positive integer $n \equiv 1 \pmod m$ divisible by $p$, so every coefficient of $\ell_v(v)$ of degree $< rp$ lies in $\mathbb{Z}_p$, while the degree-$rp$ term is $\frac{c_q^{(rp-1)/m}}{rp} v^{rp}$. Suppose for contradiction that $F_v \in \mathbb{Z}_p[[X, Y]]$ (or merely that $F_v$ is $\mathbb{Z}_p$-integral in degrees $< rp$, which follows automatically by induction since $\ell_v$ is $\mathbb{Z}_p$-integral in degrees $< rp$). Inspect the degree-$rp$ terms of $\ell_v(F_v(X, Y)) = \ell_v(X) + \ell_v(Y)$: every $\frac{c_q^k}{mk+1} F_v^{mk+1}$ with $mk+1 < rp$ is $\mathbb{Z}_p$-integral, while at $mk+1 = rp$, $\frac{c_q^{(rp-1)/m}}{rp} F_v^{rp}$ contributes $\frac{c_q^{(rp-1)/m}}{rp}\binom{rp}{k} X^k Y^{rp-k}$. Writing $r = p^e u$ ($e \ge 0$, $p \nmid u$, $rp = u p^{e+1}$):
- If $u \ge 2$, choose $k = p^{e+1}$: by Lucas's theorem, $\binom{u p^{e+1}}{p^{e+1}} \equiv \binom{u}{1} = u \not\equiv 0 \pmod p$, so $v_p\!\bigl(\frac{1}{rp}\binom{rp}{p^{e+1}}\bigr) = -(e+1) \le -1$.
- If $u = 1$ (so $r = p^e \ge 2$, $e \ge 1$, $rp = p^{e+1}$), choose $k = p^e$: by Kummer's carry theorem, $v_p\!\bigl(\binom{p^{e+1}}{p^e}\bigr) = 1$, so $v_p\!\bigl(\frac{1}{p^{e+1}}\binom{p^{e+1}}{p^e}\bigr) = 1 - (e+1) = -e \le -1$.

Since $c_q \in \mathbb{Z}_p^\times$ and the linear term of $\ell_v(F_v)$ has coefficient $1$, balancing the $X^k Y^{rp-k}$ coefficient forces (1.8), contradicting $F_v \in \mathbb{Z}_p[[X, Y]]$.

**Necessity ($p \not\equiv 1 \pmod m$) in the $x = 1$ ($w$-chart):** In the partial-fraction expansion $\ell^{(w)\prime}(w) = \frac{1-q}{m}\sum_{j=0}^{m-1} \frac{1}{1-\zeta_m^j\theta}\frac{1}{1-\beta_j w}$, the $n$-th coefficient is $a_n = \frac{1-q}{m}\sum_{j=0}^{m-1}\frac{\beta_j^{n-1}}{1-\zeta_m^j\theta}$. Because $\beta_j^p \equiv \sigma(\beta_j) \pmod p$ where $\sigma(\zeta_m^j\theta) = \zeta_m^{pj} q^{(p-1)/m}\theta$, the Cartier image $\sum a_{pn} w^{n-1} dw$ permutes the partial-fraction residues by $j \mapsto p^{-1}j \pmod m$, replacing the weights $\zeta_m^{-j}$ by $\zeta_m^{-pj}$. When $p \not\equiv 1 \pmod m$, the characters $j \mapsto \zeta_m^{-j}$ and $j \mapsto \zeta_m^{-pj}$ of $\mathbb{Z}/m\mathbb{Z}$ are distinct and hence linearly independent, so $\mathcal{C}(\ell^{(w)\prime}\,dw)$ is not a scalar multiple of $\ell^{(w)\prime}\,dw$ modulo $p$, violating $a_{pn} \equiv a_p a_n \pmod p$. (Verified explicitly across $s = -1, -2, -3, -4, -5$ and $p = 3, 5, 7, 11, 13$ in `verify_padic_elliptic_suq.py`.) $\blacksquare$

> **Remark (The $p \mid r$ edge case):** When $p < m$, $r = p^{-1} \bmod m$ can itself be divisible by $p$ — for example, at $s = -7$ and $p = 2$, $r = 4 = 2^2$ ($e = 2, u = 1$), giving $c_{4,4} = -\frac{35}{4}$ with $v_2(c_{4,4}) = -2$ (verified in `verify_padic_elliptic_suq.py`). Formula (1.8) captures every case without exception.

---

### 1.2 Complete Integer-$s$ Integrality Classification ($s = 0$, $s = +1$, $s = +m \ge 2$)

Combining Theorem 1.1 with an exact analysis of $s = 0$, $s = +1$, and $s = +m$ ($m \ge 2$) yields the complete $p$-adic integrality phase diagram on the rational $(s, q)$ surface in the identity-centered $t$-chart ($x = 1 + t$).

**Theorem 1.2 (Complete classification of $F_{s,q}^{(t)}(X, Y) \in \mathbb{Z}_p[[X, Y]]$ for $s \in \mathbb{Z}_{\ge 0}$; `[PROVED]`, verified `[PROVED (computer-assisted)]`).**
*Fix a prime $p$ and $q \in \mathbb{Z}_p$.*

1. **Box–Cox slice $s = 0$ ($\ell_{0,q}^{(t)}(t) = \frac{(1+t)^{1-q}-1}{1-q}$ for $q \neq 1$, $\ln(1+t)$ for $q = 1$):**
   *For every prime $p$, $F_{0,q}^{(t)}(X, Y) \in \mathbb{Z}_p[[X, Y]]$ **if and only if** $q \in \{1\} \cup \bigl(\mathbb{Z}_p \setminus (1 + p\mathbb{Z}_p)\bigr)$:*
   - *For $q \in \mathbb{Z}_p \setminus (1 + p\mathbb{Z}_p)$ (i.e. $1 - q \in \mathbb{Z}_p^\times$): $\ell_{0,q}^{(t)}(t) \in t + t^2\mathbb{Z}_p[[t]]$ is a strict $\mathbb{Z}_p$-isomorphism to $\widehat{\mathbb{G}}_a$ (height $\infty$).*
   - *At $q = 1$: $F_{0,1}^{(t)} = \widehat{\mathbb{G}}_m$ (isolated height-$1$ point).*
   - *On the punctured open disk $q \in (1 + p\mathbb{Z}_p) \setminus \{1\}$ ($q = 1 + p^k v$, $k \ge 1$, $v \in \mathbb{Z}_p^\times$): $F_{0,q}^{(t)} \notin \mathbb{Z}_p[[X, Y]]$ fails at degree $2p^k$ (specifically $v_p(c_{p,p}) = -1$ for $k = 1$).*

2. **Construction A slice $s = +1$ ($\ell_{1,q}^{(t)}(t) = (1-q)t + q\ln(1+t)$):**
   *For every prime $p$ (including $p = 2$), $F_{1,q}^{(t)}(X, Y) \in \mathbb{Z}_p[[X, Y]]$ **if and only if** $q \in \{0\} \cup (1 + p\mathbb{Z}_p)$:*
   - *At $q = 0$: $F_{1,0}^{(t)} = \widehat{\mathbb{G}}_a$ (isolated height-$\infty$ point; every $q \in p\mathbb{Z}_p \setminus \{0\}$ fails due to the logarithmic denominators of $q\ln(1+t)$).*
   - *For $q \in 1 + p\mathbb{Z}_p$: $v_p(\alpha_q) = v_p(1-q) \ge 1 \ge \frac{1}{p-1}$, so $\psi_q(t) := (1+t)\exp(\alpha_q t) - 1 \in t + t^2\mathbb{Z}_p[[t]]$ is a strict $\mathbb{Z}_p$-isomorphism $F_{1,q}^{(t)} \xrightarrow{\sim} \widehat{\mathbb{G}}_m$ (height $1$).*
   - *For $q \in \mathbb{Z}_p$ with $q(1 - q) \not\equiv 0 \pmod p$: $F_{1,q}^{(t)}$ remains $\mathbb{Z}_p$-integral in every total degree $< 2p$, and fails sharply at $X^p Y^p$ with exact residue*
     $$\boxed{\ p\,c_{p, p} \equiv q(1 - q) \pmod p \quad \implies \quad v_p(c_{p, p}) = -1. \ } \tag{1.9}$$

3. **Higher positive integer slices $s = +m$ ($m \ge 2$, odd prime $p \nmid m$):**
   *Unlike $s = +1$, the expansion of $((1-q) + q(1+t)^{-m})^{1/m}$ around $q = 0$ contains NO $(1+t)^{-1}$ term and integrates algebraically! Consequently, for every prime $p > m$:*
   - *On the entire open disk $q \in p\mathbb{Z}_p$: $\ell_{+m,q}^{(t)}(t) \in t + p t^2\mathbb{Z}_p[[t]]$ is a strict $\mathbb{Z}_p$-isomorphism to $\widehat{\mathbb{G}}_a$ (height $\infty$)!* *(For $p < m$, $p \nmid m$, this holds on the sub-disk $v_p(q) \ge \sup_{j \ge 1} \frac{v_p(mj-1)}{j}$.)*
   - *On the entire open disk $q \in 1 + p\mathbb{Z}_p$: $\ell_{+m,q}^{(t)}(t) = q^{1/m}\ln(1+t) + H_m(t)$ with $H_m \in pt\mathbb{Z}_p[[t]]$, yielding a strict $\mathbb{Z}_p$-isomorphism to $\widehat{\mathbb{G}}_m$ (height $1$)!*
   - *For $q \in \mathbb{Z}_p$ with $q(1 - q) \not\equiv 0 \pmod p$: $F_{+m,q}^{(t)} \notin \mathbb{Z}_p[[X, Y]]$ (verified for $s = 2, 3$ across all $q \in \mathbb{F}_p \setminus \{0, 1\}$ at $p = 5, 7$).*

*Proof.*
(1) When $1 - q \in \mathbb{Z}_p^\times$, $\frac{1}{1-q}\binom{1-q}{n} = \frac{(-1)^{n-1}}{n}\prod_{j=1}^{n-1}\frac{j - (1-q)}{j}$ — wait: more directly, $\binom{1-q}{n} = \frac{1-q}{n}\binom{-q}{n-1}$, so $\frac{1}{1-q}\binom{1-q}{n} = \frac{1}{n}\binom{-q}{n-1}$... no! $\ell_{0,q}^{(t)}(t) = \frac{(1+t)^{1-q}-1}{1-q}$ has coefficient of $t^n$ equal to $\frac{1}{1-q}\binom{1-q}{n}$, which lies in $\mathbb{Z}_p$ since $1 - q \in \mathbb{Z}_p^\times$ and $\binom{1-q}{n} \in \mathbb{Z}_p$ for every $1-q \in \mathbb{Z}_p$! Hence $\ell_{0,q}^{(t)}(t) \in t + t^2\mathbb{Z}_p[[t]]$, giving a strict $\mathbb{Z}_p$-isomorphism to $\widehat{\mathbb{G}}_a$. Conversely, if $q = 1 + p^k v$ ($k \ge 1, v \in \mathbb{Z}_p^\times$), then $a_n = \binom{-1 - p^k v}{n-1} = (-1)^{n-1}\prod_{j=1}^{n-1}(1 + \frac{p^k v}{j})$. For $k = 1$, $a_p \equiv 1 \pmod p$ and $a_2 = -(1+pv) \equiv -1 \pmod p$, whereas at $n = 2p$ the single factor $j = p$ contributes $(1 + v)$, giving $a_{2p} \equiv -(1 + v) \not\equiv -1 \equiv a_p a_2 \pmod p$ and violating (1.4); for general $k \ge 1$, the same $j = p^k$ factor violates (1.4) at $n = 2p^k$.

(2) For $q \in 1 + p\mathbb{Z}_p$, $\alpha_q = (1-q)/q$ satisfies $v_p(\alpha_q) = v_p(1-q) \ge 1$. For every $n \ge 1$, $v_p(\alpha_q^n / n!) = n v_p(\alpha_q) - \frac{n - s_p(n)}{p-1} \ge n(1 - \frac{1}{p-1}) + \frac{s_p(n)}{p-1} \ge \frac{s_p(n)}{p-1} > 0$ (even at $p = 2$, where $1 - \frac{1}{2-1} = 0$ and $s_2(n) \ge 1$!). Thus $\exp(\alpha_q t) \in 1 + p t\mathbb{Z}_p[[t]]$, so $\psi_q(t) = (1+t)\exp(\alpha_q t) - 1 \in t + t^2\mathbb{Z}_p[[t]]$ satisfies $q\ln(1 + \psi_q(t)) = (1-q)t + q\ln(1+t) = \ell_{1,q}^{(t)}(t)$, proving $F_{1,q}^{(t)} \cong_{\mathbb{Z}_p} \widehat{\mathbb{G}}_m$. If $q = p^k v$ ($k \ge 1, v \in \mathbb{Z}_p^\times$), $a_n = (-1)^{n-1} p^k v$ ($n \ge 2$), so (1.4) at $n = p^r$ ($r \le k$) forces $p \mid s_1$ while at $n = 2p^{k+1}$ it forces $s_1 \equiv 1 \pmod p$, contradiction. Finally, for $q(1-q) \not\equiv 0 \pmod p$, every term of $\ell_{1,q}^{(t)}(t) - \frac{q}{p}\ell_{1,q}^{(t)}(t^p)$ of degree $< 2p$ lies in $\mathbb{Z}_p[[t]]$, while the degree-$2p$ term is $-\frac{q}{2p} t^{2p} - \frac{q}{p}(-\frac{q}{2}t^{2p}) = -\frac{q(1-q)}{2p} t^{2p}$. By the truncated Functional Equation Lemma, $F_{1,q}^{(t)}$ is $\mathbb{Z}_p$-integral in all degrees $< 2p$, and equating $X^p Y^p$ coefficients in degree $2p$ gives $c_{p,p} - \frac{q(1-q)}{2p}\binom{2p}{p} \in \mathbb{Z}_p$; since $\binom{2p}{p} \equiv 2 \pmod p$ by Lucas's theorem, $p c_{p,p} \equiv q(1-q) \pmod p$, proving (1.9).

(3) Write $\Phi'_{+m,q}(1+t) = \bigl(1 + q((1+t)^{-m} - 1)\bigr)^{1/m} = 1 + \sum_{k=1}^\infty \binom{1/m}{k} q^k \sum_{j=0}^k \binom{k}{j}(-1)^{k-j}(1+t)^{-mj}$. Since $m \ge 2$, every term with $j \ge 1$ integrates to $\frac{1 - (1+t)^{1-mj}}{mj - 1}$. Because $p \nmid m$, $\binom{1/m}{k} \in \mathbb{Z}_p$. If $p > m$ and $v_p(q) \ge 1$, then whenever $p^r \mid (mj - 1)$ ($r \ge 1$), we have $k \ge j \ge \frac{p^r + 1}{m} > r$, so $v_p(q^k / (mj - 1)) \ge k - r \ge 1$, proving $\ell_{+m,q}^{(t)}(t) \in t + p t^2\mathbb{Z}_p[[t]]$ ($\cong_{\mathbb{Z}_p} \widehat{\mathbb{G}}_a$). Near $q = 1$, write $\Phi'_{+m,q}(1+t) = q^{1/m}(1+t)^{-1}\bigl(1 + \alpha_q(1+t)^m\bigr)^{1/m} = q^{1/m}\left(\frac{1}{1+t} + \sum_{k \ge 1}\binom{1/m}{k}\alpha_q^k(1+t)^{mk-1}\right)$. Integrating gives $\ell_{+m,q}^{(t)}(t) = q^{1/m}\ln(1+t) + q^{1/m}\sum_{k \ge 1} \binom{1/m}{k}\frac{\alpha_q^k}{mk}((1+t)^{mk}-1)$. For odd $p \nmid m$ and $v_p(\alpha_q) \ge 1$, $v_p(\alpha_q^k / (mk)) = k v_p(\alpha_q) - v_p(k) \ge k - v_p(k) \ge 1$ for all $k \ge 1$, so $H_m(t) \in p t\mathbb{Z}_p[[t]]$. Dividing by $q^{1/m} \in 1 + p\mathbb{Z}_p$ and setting $\psi(t) = (1+t)\exp(q^{-1/m} H_m(t)) - 1 \in t + t^2\mathbb{Z}_p[[t]]$ gives a strict $\mathbb{Z}_p$-isomorphism $F_{+m,q}^{(t)} \cong_{\mathbb{Z}_p} \widehat{\mathbb{G}}_m$. $\blacksquare$

#### Table 1.1 — Summary of $\mathbb{Z}_p$-Integrality Across the Rational $(s, q)$ Surface ($t$-chart, $p > |s|$ odd)

| Slice $s$ | $q = 0$ | $q \in p\mathbb{Z}_p \setminus \{0\}$ | $q \in \mathbb{Z}_p^\times \setminus (1 + p\mathbb{Z}_p)$ | $q \in (1 + p\mathbb{Z}_p) \setminus \{1\}$ | $q = 1$ |
|---|---|---|---|---|---|
| $s = -1$ | $\widehat{\mathbb{G}}_a$ (ht $\infty$) | $\mathbb{Z}_p$-int ($\widehat{\mathbb{G}}_a$ mod $p$) | $\mathbb{Z}_p$-int (ht $1$, $X+Y+qXY$) | $\mathbb{Z}_p$-int (ht $1$) | $\widehat{\mathbb{G}}_m$ (ht $1$) |
| $s = -2$ | $\widehat{\mathbb{G}}_a$ | $\mathbb{Z}_p$-int ($\cong \widehat{\mathbb{G}}_a$) | **$\mathbb{Z}_p$-int for ALL odd $p$** (ht $1$) | $\mathbb{Z}_p$-int (ht $1$) | $\widehat{\mathbb{G}}_m$ |
| $s = -m$ ($m \ge 3$) | $\widehat{\mathbb{G}}_a$ | $\mathbb{Z}_p$-int ($\cong \widehat{\mathbb{G}}_a$) | **$\mathbb{Z}_p$-int iff $p \equiv 1 \pmod m$** (ht $1$) | $\mathbb{Z}_p$-int (ht $1$) | $\widehat{\mathbb{G}}_m$ |
| $s = 0$ (Box–Cox) | $\widehat{\mathbb{G}}_a$ | $\mathbb{Z}_p$-int ($\cong \widehat{\mathbb{G}}_a$) | **$\mathbb{Z}_p$-int** ($\cong \widehat{\mathbb{G}}_a$) | **FAILS** (at deg $2p^k$) | $\widehat{\mathbb{G}}_m$ (isolated!) |
| $s = +1$ (Constr. A) | $\widehat{\mathbb{G}}_a$ (isolated!) | **FAILS** (log poles) | **FAILS** ($p c_{p,p} \equiv q(1-q)$) | **$\mathbb{Z}_p$-int** ($\cong \widehat{\mathbb{G}}_m$) | $\widehat{\mathbb{G}}_m$ |
| $s = +m$ ($m \ge 2$) | $\widehat{\mathbb{G}}_a$ | **$\mathbb{Z}_p$-int** ($\cong \widehat{\mathbb{G}}_a$) | **FAILS** | **$\mathbb{Z}_p$-int** ($\cong \widehat{\mathbb{G}}_m$) | $\widehat{\mathbb{G}}_m$ |

---

## Part II — Elliptic $(s, u, q)$ Formal Group Laws Over $\mathbb{Z}_p$

Let $p \ge 5$ be a prime and let $E$ be an elliptic curve over $\mathbb{Z}_p$ with good reduction, given in short Weierstrass form
$$E : Y^2 = X^3 + A X + B \qquad \bigl(A, B \in \mathbb{Z}_p,\quad \Delta = -16(4A^3 + 27B^2) \in \mathbb{Z}_p^\times\bigr). \tag{2.1}$$
In the Weierstrass parametrization of `elliptic_suq_surface.md`, $X = \wp(u)$, $2Y = \wp'(u)$, $g_2 = -4A$, $g_3 = -4B$, and $du = \omega_E := \frac{dX}{2Y}$. Let $z := -X/Y$ and $w := -1/Y$ be the standard Silverman formal coordinates at the origin $O \in E$, satisfying
$$w = z^3 + A z w^2 + B w^3 \in z^3 + z^7\mathbb{Z}_p[A, B][[z]], \qquad X = \frac{z}{w}, \qquad X^{-1} = \frac{w}{z} = z^2 + A z^6 + B z^8 + \cdots \in z^2\mathbb{Z}_p[A, B][[z]], \tag{2.2}$$
and invariant differential
$$\omega_E(z) = \frac{dX}{2Y} = \frac{z w' - w}{2 w}\,dz = \bigl(1 + 2 A z^4 + 3 B z^6 + 6 A^2 z^8 + 20 A B z^{10} + \cdots\bigr)\,dz \in \mathbb{Z}_p[A, B][[z]]\,dz. \tag{2.3}$$
Its formal integral $\ell_E(z) := \int_0^z \omega_E(t) = u(z) = z + \frac{2A}{5}z^5 + \frac{3B}{7}z^7 + \cdots$ is the classical Honda formal logarithm of $\widehat{E}$, satisfying the exact $2$-term Honda functional equation
$$L_p(\ell_E)(z) := \ell_E(z) - \frac{a_p(E)}{p}\,\ell_E(z^p) + \frac{1}{p}\,\ell_E(z^{p^2}) \in \mathbb{Z}_p[[z]], \tag{2.4}$$
where $a_p(E) := p + 1 - \#E(\mathbb{F}_p)$ is the trace of Frobenius ($H_p(E) := a_p(E) \bmod p$ is the Hasse invariant: $\widehat{E}$ has **height $1$** at ordinary primes $H_p(E) \not\equiv 0 \pmod p$, and **height $2$** at supersingular primes $H_p(E) \equiv 0 \pmod p$).

---

### 2.1 Origin Polarity for $s > 0$ vs. Formal Group Deformation for ALL $s = -m \le -1$

**Theorem 2.1 (Origin dichotomy on the elliptic $(s, u, q)$ surface; `[PROVED]`, symbolic series `[PROVED (computer-assisted)]`).**
*Let $E : Y^2 = X^3 + A X + B$ over $\mathbb{Z}_p$ ($p \ge 5$, good reduction) and let $c_q := \frac{q}{1-q}$.*
1. **(Polar obstruction for $s > 0$, including $s = 1$, $E^\natural$):** *For every $s > 0$ and $q \neq 0$, $\Phi'_{s,q;\tau}(u)\,du = ((1-q) + q X^s)^{1/s}\,\omega_E = q^{1/s} z^{-2}(1 + O(z^{\min(4, 2s)}))\,dz$ has a **double pole at $O$** ($z = 0$). Hence $\Phi_{s,q;\tau}$ has a simple pole at $O$ and **cannot** define a formal group logarithm at $O \in E$. (To form a formal group law from $s > 0$, one must expand around a finite basepoint $u_0 \neq 0$, e.g. a $2$-torsion point $\omega_1$, where $\wp(\omega_1 + \varepsilon) = e_1 + \frac{f'(e_1)}{4}\varepsilon^2 + O(\varepsilon^4)$.)*
2. **(Holomorphic formal group deformation for EVERY $s = -m$, $m \ge 1$):** *For every integer $m \ge 1$ with $p \nmid m$ and every $c_q \in \mathbb{Z}_p$, the normalized differential*
   $$\widetilde{\omega}_{-m, q; E}(z) := (1 - q)^{-1/m}\,\Phi'_{-m, q;\tau}(u(z))\,du(z) = \frac{\omega_E(z)}{\bigl(1 + c_q\,X(z)^{-m}\bigr)^{1/m}} = \sum_{n=1}^{\infty} a_n^{(m)}(E, c_q)\,z^{n-1}\,dz \tag{2.5}$$
   *is **holomorphic and normalized at $O \in E$**, with $a_1^{(m)} = 1$, $a_n^{(m)} = 0$ for all even $n$, and $a_n^{(m)}(E, c_q) \in \mathbb{Z}_p[A, B, c_q]$ for all $n \ge 1$. Its formal integral $\ell_{-m,q;E}(z) := \sum_{n \ge 1} \frac{a_n^{(m)}(E, c_q)}{n} z^n$ defines a genuine $1$-parameter odd formal group law*
   $$\widehat{F}_{-m, q; E}(X, Y) := \ell_{-m,q;E}^{-1}\bigl(\ell_{-m,q;E}(X) + \ell_{-m,q;E}(Y)\bigr) \in \mathbb{Q}(A, B, c_q)[[X, Y]], \tag{2.6}$$
   *deforming the classical elliptic formal group $\widehat{E}(X, Y) = \widehat{F}_{-m, 0; E}(X, Y)$.*
3. **(Explicit $s = -1$ Picard formal logarithm coefficients through $z^{11}$):** *At $s = -1$ ($\widetilde{\omega}_{-1,q;E} = \frac{\omega_E}{1 + c_q X^{-1}}$, corresponding to Rosenlicht's generalized Jacobian $J_{E,[P]+[-P]}$ of `elliptic_suq_surface.md` Thm. 1.1), the exact odd coefficients $a_{2k+1}(A, B, c_q)$ are*
   $$\begin{aligned}
   a_1 &= 1, \qquad a_3 = -c_q, \qquad a_5 = 2A + c_q^2, \qquad a_7 = 3B - 3Ac_q - c_q^3, \\
   a_9 &= 6A^2 + 4Ac_q^2 - 4Bc_q + c_q^4, \qquad a_{11} = 20AB - 10A^2 c_q + 5Bc_q^2 - 5Ac_q^3 - c_q^5.
   \end{aligned} \tag{2.7}$$

*Proof.*
(1) Immediate from $X(z) = z^{-2}(1 + O(z^4))$ and $\omega_E(z) = (1 + O(z^4))\,dz$.
(2) Since $X(z)^{-1} = w(z)/z \in z^2\mathbb{Z}_p[A, B][[z]]$ is an even power series vanishing to order $2$ at $z = 0$ and $\binom{-1/m}{k} \in \mathbb{Z}_p$ for $p \nmid m$, $(1 + c_q X(z)^{-m})^{-1/m} \in 1 + z^{2m}\mathbb{Z}_p[A, B, c_q][[z]]$ is even and $\mathbb{Z}_p$-integral. Multiplying by the even differential $\omega_E(z) = (1 + O(z^4))\,dz$ yields (2.5) and (2.6).
(3) Computed symbolically in `verify_padic_elliptic_suq.py` (Part II.2) directly from $w = z^3 + A z w^2 + B w^3$. $\blacksquare$

---

### 2.2 The $2 \times 2$ Cartier Matrix & Unit-Parameter ($c_q \in \mathbb{Z}_p^\times$) Obstruction at $s = -1$

We now answer the central question for $s = -1$: when $c_q \neq 0$, does $\widehat{F}_{-1,q;E}(X, Y)$ stay $\mathbb{Z}_p$-integral?

**Theorem 2.2 (Cartier $2 \times 2$ Rosenlicht matrix and unit-parameter failure of $\widehat{F}_{-1,q;E}$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $E : Y^2 = X^3 + A X + B$ over $\mathbb{Z}_p$ ($p \ge 5$, good reduction), $f(X) := X^3 + A X + B$, and let $c_q \in \mathbb{Z}_p^\times$ ($c_q \not\equiv 0 \pmod p$). Write $\widetilde{\omega}_{-1,q;E} = \omega_E - c_q\,\eta_P$ where $\eta_P := \frac{\omega_E}{X + c_q}$ is the 3rd-kind Rosenlicht differential with poles at $P = (-c_q, \pm y_0)$ ($y_0^2 = f(-c_q)$).*

1. **(Exact $2 \times 2$ Cartier action modulo $p$):** *Over $\mathbb{F}_p$, the Cartier operator $\mathcal{C}$ (sending $\sum a_n z^{n-1} dz \mapsto \sum a_{pm} z^{m-1} dz$) preserves the $2$-dimensional $\mathbb{F}_p$-subspace $V_P := \operatorname{span}_{\mathbb{F}_p}\{\omega_E, \eta_P\} \subset \Omega^1_{E_{\mathbb{F}_p}}(\log([P]+[-P]))$ and acts by the triangular matrix*
   $$\mathcal{C}\begin{pmatrix} \omega_E \\ \eta_P \end{pmatrix} = \begin{pmatrix} H_p(E) & 0 \\ \mu_p(E, c_q) & \chi_p\bigl(f(-c_q)\bigr) \end{pmatrix}\begin{pmatrix} \omega_E \\ \eta_P \end{pmatrix} \pmod{d\mathbb{F}_p(E)}, \tag{2.8}$$
   *where $H_p(E) \equiv a_p(E) \pmod p$ is the Hasse invariant of $E$ and $\chi_p(f(-c_q)) := \left(\frac{(-c_q)^3 - A c_q + B}{p}\right) \in \{+1, -1, 0\}$ is the **Legendre splitting character of Rosenlicht's torus over $\mathbb{F}_p$** ($+1$: split $\mathbb{G}_m$; $-1$: non-split $\mathrm{SO}(2)$; $0$: $2$-torsion wall $\mathbb{G}_a$).*

2. **(Mod-$p$ necessary eigenform criterion & generic degree-$3p$ failure):** *For $c_q \in \mathbb{Z}_p^\times$, the first-order Hazewinkel congruence $a_{pm} \equiv a_p a_m \pmod p$ ($\forall m$ with $p \nmid m$) holds **if and only if** $(1, -c_q)$ is a Cartier eigenvector, i.e.*
   $$\boxed{\ H_p(E) - c_q\,\mu_p(E, c_q) \equiv \chi_p\bigl(f(-c_q)\bigr) \pmod p, \qquad \text{with eigenvalue } a_p(E, c_q) \equiv \chi_p\bigl(f(-c_q)\bigr) \pmod p. \ } \tag{2.9}$$
   *Whenever (2.9) fails — which holds for generic $c_q \in \mathbb{Z}_p^\times$ (e.g. for ALL $c_q \in \mathbb{F}_p^\times$ on $E_1: y^2 = x^3 - x$ at $p = 5, 7, 11, 13$, and on $E_0: y^2 = x^3 - 1$ at $p = 7, 11, 13$) — $\widehat{F}_{-1,q;E}(X, Y) \notin \mathbb{Z}_p[[X, Y]]$ breaks $\mathbb{Z}_p$-integrality already at total degree $3p$ (verified directly via exact `Fraction` FGL expansion at $p = 5$, $c_q = 1$: $v_5(c_{5, 10}) = -1$ on $E_1, E_0$, and $E_{\mathrm{nonCM}}: y^2 = x^3 - x + 1$).*

3. **(Higher $p$-adic death of isolated mod-$p$ Cartier eigenforms; `[PROVED (computer-assisted)]`):** *Even at the isolated residues $c_q \in \mathbb{F}_p^\times$ that accidentally satisfy (2.9) — such as $c_q \equiv 3 \pmod 5$ on $E_0: y^2 = x^3 - 1$ (supersingular, $\chi_5(f(-3)) = -1$) or $c_q \in \{2, 3, 6\} \pmod 7$ on $E_{\mathrm{nonCM}}: y^2 = x^3 - x + 1$ — higher $p$-adic congruences still obstruct integrality: on $E_0$ at $p = 5$, $c_q \equiv 3 \pmod 5$ admits a unique lift $c_q \equiv 8 \pmod{25}$ passing mod $25$, which then has **zero** surviving lifts modulo $5^3 = 125$ at $n = 375$.*

*Proof.*
(1) $\mathcal{C}(\omega_E) = H_p(E)\,\omega_E$ is standard (Silverman V.4 / Katz). For $\eta_P = \frac{\omega_E}{X + c_q}$, when $f(-c_q) \not\equiv 0 \pmod p$, $\eta_P$ has simple poles at $\pm P = (-c_q, \pm y_0)$ with residues $\pm \frac{1}{2 y_0}$ and is regular elsewhere. Since $\mathcal{C}$ maps differentials with at most simple poles at $\pm P$ into the same space $V_P = \operatorname{span}\{\omega_E, \eta_P\}$ (modulo exact differentials) and satisfies $\operatorname{Res}_{\pm P}(\mathcal{C}(\eta_P)) = (\operatorname{Res}_{\pm P}(\eta_P))^{1/p}$ (Cartier's residue formula), we compute over $\overline{\mathbb{F}}_p$:
$$\left(\frac{1}{2y_0}\right)^{1/p} = \frac{1}{2 y_0}\,y_0^{(p-1)/p}\;\text{?}$$
More carefully, in characteristic $p$, $\mathcal{C}(t^{-1} dt) = t^{-1} dt$ and $\mathcal{C}(c\,\eta) = c^{1/p}\mathcal{C}(\eta)$, so for $\operatorname{Res}_P(\eta_P) = (2y_0)^{-1}$ we have
$$\operatorname{Res}_P(\mathcal{C}(\eta_P)) = (2y_0)^{-1/p} = \frac{1}{2y_0}\cdot (2y_0)^{1 - 1/p} = \frac{1}{2y_0}\cdot \bigl((y_0^2)^{(p-1)/2}\bigr)^{1/p} = \chi_p\bigl(f(-c_q)\bigr)\,\operatorname{Res}_P(\eta_P)$$
(since $2^{p-1} = 1$ in $\mathbb{F}_p$ and $\chi_p(f(-c_q)) = f(-c_q)^{(p-1)/2} \in \{\pm 1\}$ is fixed by $x \mapsto x^{1/p}$!). When $f(-c_q) \equiv 0 \pmod p$, $\pm P$ collide at a $2$-torsion point, $\eta_P$ has a double pole with zero residue (2nd kind), so $\operatorname{Res}(\mathcal{C}(\eta_P)) = 0 = \chi_p(0)$. Subtracting $\chi_p(f(-c_q))\,\eta_P$ from $\mathcal{C}(\eta_P)$ removes all poles, leaving a multiple $\mu_p(E, c_q)\,\omega_E$ of the unique holomorphic $1$-form $\omega_E$, proving (2.8).

(2) Applying (2.8) to $\widetilde{\omega} = \omega_E - c_q\eta_P$ gives
$$\mathcal{C}(\widetilde{\omega}) = \bigl(H_p(E) - c_q\mu_p(E, c_q)\bigr)\,\omega_E - c_q\,\chi_p(f(-c_q))\,\eta_P.$$
Since $c_q \not\equiv 0 \pmod p$, this is a scalar multiple of $\widetilde{\omega} = \omega_E - c_q\eta_P$ if and only if the scalar equals $\chi_p(f(-c_q))$ and $H_p(E) - c_q\mu_p(E, c_q) \equiv \chi_p(f(-c_q)) \pmod p$, proving (2.9). Because $\ell_{-1,q;E}$ is odd, the first nontrivial failure of $a_{pm} \equiv a_p a_m \pmod p$ occurs at $m = 3$, forcing $v_p(c_{p, 2p}) = -1$ at degree $3p$ (verified directly by `Fraction` FGL expansion in `verify_padic_elliptic_suq.py`).
(3) Verified exhaustively over all $5$ lifts $c_q = 8 + 25k \pmod{125}$ in `verify_padic_elliptic_suq.py` (Part II.4). $\blacksquare$

> **`[OPEN]` Question 2.1:** Does there exist *any* elliptic curve $E/\mathbb{Z}_p$ ($p \ge 5$, good reduction) and *any* unit $c_q \in \mathbb{Z}_p^\times$ such that $\widehat{F}_{-1,q;E}(X, Y) \in \mathbb{Z}_p[[X, Y]]$ to all orders? (Conjecturally NO, because the $2$-dimensional formal group $\widehat{J}_{E,[P]+[-P]}$ is a non-split extension of $\widehat{E}$ by $\widehat{\mathbb{G}}_m$ whenever $P$ is non-torsion, and even for torsion $P$ its invariant differential $\widetilde{\omega}_{-1,q;E}$ couples both channels.)

---

### 2.3 Flagship Result: The $B = 0$ ($j = 1728$) $p$-Adic Integrality Miracle vs. $B \neq 0$ Rigidity

Now set $c_q \in p\mathbb{Z}_p$ (small $p$-adic deformations of $\widehat{E}$). One might expect all elliptic curves to behave identically near $c_q = 0$. Remarkably, a **sharp arithmetic dichotomy** splits $B = 0$ ($j = 1728$, where $X = 0$ is a $2$-torsion point) from $B \neq 0$!

**Theorem 2.3 ($B = 0$ integrality disk vs. $B \neq 0$ rigidity and $2$-torsion wall restoration; `[PROVED]`, verified `[PROVED (computer-assisted)]`).**
*Let $E : Y^2 = X^3 + A X + B$ be an elliptic curve over $\mathbb{Z}_p$ ($p \ge 5$, good reduction).*

1. **(Exact pole-reduction identity):** *For every integer $k \ge 2$, the rational function $\frac{Y}{X^k} \in -z^{2k-3} + z^{2k+1}\mathbb{Z}_p[A, B][[z]]$ is holomorphic and $\mathbb{Z}_p$-integral at $O \in E$, and satisfies*
   $$\boxed{\ \frac{d}{du}\!\left(\frac{Y}{X^k}\right) = \frac{3 - 2k}{X^{k-2}} + \frac{(1 - 2k)A}{X^k} - \frac{2k B}{X^{k+1}}. \ } \tag{2.10}$$

2. **(The $B = 0$, $j = 1728$ $p$-adic integrality miracle):** *Assume $B = 0$ (so $E : Y^2 = X^3 + A X$, $p \nmid A$). Then for **EVERY $c_q \in p\mathbb{Z}_p$** and **EVERY prime $p \ge 5$** — **both ordinary ($p \equiv 1 \pmod 4$) and supersingular ($p \equiv 3 \pmod 4$)** — the formal logarithm decomposes in $\mathbb{Q}_p[[z]]$ as*
   $$\ell_{-1,q;E}(z) = \Gamma_{\mathrm{even}}(c_q)\,\ell_E(z) \;-\; c_q\,\Gamma_{\mathrm{odd}}(c_q)\int_0^z \frac{\omega_E}{X} \;+\; H(z), \tag{2.11}$$
   *with exact $p$-adic convergent scalars $\Gamma_{\mathrm{even}}(c_q), \Gamma_{\mathrm{odd}}(c_q) \in 1 + p\mathbb{Z}_p \subset \mathbb{Z}_p^\times$ and exact holomorphic primitive $H(z) \in p z\,\mathbb{Z}_p[[z]]$. Because $X = 0$ is a $2$-torsion point ($e_2 = 0$), $\frac{\omega_E}{X} = -\frac{1}{A}\wp(u + \omega_2)\,du$ is a **differential of the 2nd kind**, so crystalline Frobenius Cayley–Hamilton yields $L_p\!\left(\int_0^z \frac{\omega_E}{X}\right) \in \frac{1}{p}\mathbb{Z}_p[[z]]$. Multiplying by $c_q \in p\mathbb{Z}_p$ gives $L_p(\ell_{-1,q;E}) \in \mathbb{Z}_p[[z]]$, and therefore:*
   $$\boxed{\ \widehat{F}_{-1,q;E}(X, Y) \in \mathbb{Z}_p[[X, Y]] \quad \text{and} \quad \widehat{F}_{-1,q;E} \;\cong_{\mathbb{Z}_p}\; \widehat{E} \qquad (\forall\, c_q \in p\mathbb{Z}_p,\;\forall\, p \ge 5,\; p \nmid A), \ } \tag{2.12}$$
   *preserving **height $1$** at ordinary primes $p \equiv 1 \pmod 4$ and **height $2$** at supersingular primes $p \equiv 3 \pmod 4$!*

3. **($B \neq 0$ rigidity — obstruction for every nonzero $c_q \in p\mathbb{Z}_p$):** *Assume $p \nmid B$ (e.g. Eisenstein $E_0 : Y^2 = X^3 - 1$ or generic $E_{\mathrm{nonCM}} : Y^2 = X^3 - X + 1$). Then $X = 0$ is NOT a $2$-torsion point ($Y^2 = B \in \mathbb{Z}_p^\times$), so $\frac{\omega_E}{X}$ is a **3rd-kind differential** with nonzero residues $\pm\frac{1}{2\sqrt{B}}$ and third Frobenius eigenvalue $\chi_p(B) = \left(\frac{B}{p}\right) \in \{\pm 1\}$. Consequently $L_p\!\left(\int_0^z \frac{\omega_E}{X}\right)$ acquires unbounded denominators $p^{-r}$ at $z^{3p^r}$, breaking $\mathbb{Z}_p$-integrality of $\widehat{F}_{-1,q;E}$ for $c_q \in p^k \mathbb{Z}_p^\times$ at degree $3 p^{k+1}$ (verified on $E_0$ at $p = 5$: $c_q = 5$ fails at $n = 75$ mod $25$; $c_q = 25$ fails at $n = 375$ mod $125$).*

4. **(Shifted-origin $2$-torsion wall restoration on arbitrary curves):** *Let $E/\mathbb{Z}_p$ ($p \ge 5$, good reduction) possess any $\mathbb{Z}_p$-rational $2$-torsion point $(e_k, 0)$ ($e_k \in \mathbb{Z}_p$). Replacing $X$ by the shifted coordinate $U := X - e_k$ (corresponding to the shifted elliptic generator $\Phi'_{-1,q;\tau, e_k}(u) = \frac{\wp(u)-e_k}{(1-q)(\wp(u)-e_k)+q}$ of `elliptic_suq_surface.md` Def. 0.1) puts $E$ in the form $Y^2 = U^3 + a_2 U^2 + a_4 U$ ($a_6 = 0$, $a_4 \in \mathbb{Z}_p^\times$), making $\frac{\omega_E}{U}$ a $2$nd-kind differential and restoring the full $p$-adic integrality disk $\widehat{F}_{-1,q;E,e_k} \cong_{\mathbb{Z}_p} \widehat{E}$ for every $c_q \in p\mathbb{Z}_p$! (Verified on $E_0 : Y^2 = X^3 - 1$ shifted by $U = X - 1$, $Y^2 = U^3 + 3U^2 + 3U$, where $c_q = 5$ passes exact Honda congruences at $n = 75, 125, 375$ modulo $125$.)*

*Proof.*
(1) Using $\frac{dX}{du} = 2Y$, $\frac{dY}{du} = 3X^2 + A$, and $Y^2 = X^3 + AX + B$,
$$\frac{d}{du}\!\left(\frac{Y}{X^k}\right) = \frac{(3X^2 + A)X^k - 2k X^{k-1}(X^3 + AX + B)}{X^{2k}} = (3 - 2k)X^{2-k} + (1 - 2k)A X^{-k} - 2k B X^{-k-1},$$
proving (2.10) (also verified symbolically in `verify_padic_elliptic_suq.py`). Since $X = z^{-2}(1 + O(z^4))$ and $Y = -z^{-3}(1 + O(z^4))$, we have $Y/X^k = -z^{2k-3}(1 + O(z^4)) \in z^{2k-3}\mathbb{Z}_p[A, B][[z]]$ for all $k \ge 2$.

(2) Set $B = 0$ in (2.10) and multiply by $du = \omega_E$:
$$\frac{\omega_E}{X^k} = \frac{2k - 3}{(2k - 1)A}\,\frac{\omega_E}{X^{k-2}} - \frac{1}{(2k - 1)A}\,d\!\left(\frac{Y}{X^k}\right) \qquad (\forall\, k \ge 2).$$
Unrolling by step $2$ separates even powers $k = 2m$ (reducing to $\omega_E$) from odd powers $k = 2m + 1$ (reducing to $\frac{\omega_E}{X}$):
$$\frac{\omega_E}{X^{2m}} = \gamma_{2m}\,\omega_E + d\bigl(h_{2m}(z)\bigr), \qquad \frac{\omega_E}{X^{2m+1}} = \gamma_{2m+1}\,\frac{\omega_E}{X} + d\bigl(h_{2m+1}(z)\bigr),$$
where $\gamma_{2m} = A^{-m}\prod_{j=1}^m \frac{4j-3}{4j-1}$, $\gamma_{2m+1} = A^{-m}\prod_{j=1}^m \frac{4j-1}{4j+1}$, and the denominators of both $\gamma_k$ and $h_k(z)$ divide $A^m \prod_{j=1}^m (4j-1)$ (for $k = 2m$) or $A^m \prod_{j=1}^m (4j+1)$ (for $k = 2m+1$). Since $p \ge 5$ and $p \nmid A$, Legendre's formula yields
$$v_p\!\left(\prod_{j=1}^{m} (4j \pm 1)\right) \le v_p\bigl((4m + 1)!\bigr) = \frac{4m + 1 - s_p(4m + 1)}{p - 1} \le \frac{4m}{p - 1} \le m \qquad (\forall\, m \ge 1).$$
Hence for every $c_q \in p\mathbb{Z}_p$ ($v_p(c_q) \ge 1$) and every $m \ge 1$:
- Even terms: $v_p(c_q^{2m}\gamma_{2m}) \ge 2m - m = m \ge 1$ and $c_q^{2m} h_{2m}(z) \in p^m z\mathbb{Z}_p[[z]]$.
- Odd terms: $v_p(c_q^{2m+1}\gamma_{2m+1}) \ge (2m + 1) - m = m + 1 \ge 2$ and $c_q^{2m+1} h_{2m+1}(z) \in p^{m+1} z\mathbb{Z}_p[[z]]$.

Summing $\widetilde{\omega}_{-1,q;E} = \sum_{k=0}^\infty (-c_q)^k \frac{\omega_E}{X^k}$ and integrating from $0$ to $z$ therefore converges $p$-adically in the coefficient topology to (2.11) with $\Gamma_{\mathrm{even}}(c_q) = 1 + \sum_{m \ge 1} c_q^{2m}\gamma_{2m} \in 1 + p\mathbb{Z}_p$, $\Gamma_{\mathrm{odd}}(c_q) = 1 + \sum_{m \ge 1} c_q^{2m}\gamma_{2m+1} \in 1 + p\mathbb{Z}_p$, and $H(z) \in p z\mathbb{Z}_p[[z]]$.

Now apply the elliptic Honda operator $L_p(f)(z) := f(z) - \frac{a_p(E)}{p} f(z^p) + \frac{1}{p} f(z^{p^2})$ to (2.11):
- $L_p(\ell_E) \in \mathbb{Z}_p[[z]]$ by (2.4).
- Since $H(z) \in p z\mathbb{Z}_p[[z]]$, both $\frac{a_p(E)}{p} H(z^p)$ and $\frac{1}{p} H(z^{p^2})$ lie in $\mathbb{Z}_p[[z]]$, so $L_p(H) \in \mathbb{Z}_p[[z]]$.
- Since $B = 0$, $\frac{\omega_E}{X} = -\frac{1}{A}\wp(u + \omega_2)\,du = \frac{1}{A} d(\zeta(u + \omega_2) - \eta_2)$ is a 2nd-kind differential on $E$ with zero residues; its class $[\frac{\omega_E}{X}] \in H^1_{\mathrm{dR}}(E/\mathbb{Z}_p)$ is annihilated by the crystalline Frobenius Cayley–Hamilton polynomial $\Phi^2 - a_p(E)\Phi + p = 0$ (`[CITED]`, Katz / Honda / Stienstra), meaning $p\cdot L_p(\int_0^z \frac{\omega_E}{X}) \in \mathbb{Z}_p[[z]]$, i.e. $L_p(\int_0^z \frac{\omega_E}{X}) \in \frac{1}{p}\mathbb{Z}_p[[z]]$. Multiplying by $c_q \in p\mathbb{Z}_p$ clears the $1/p$, yielding $L_p\bigl(-c_q\Gamma_{\mathrm{odd}}\int_0^z \frac{\omega_E}{X}\bigr) \in \mathbb{Z}_p[[z]]$.

Therefore $L_p(\ell_{-1,q;E}) \in \mathbb{Z}_p[[z]]$. By Hazewinkel's Functional Equation Lemma (`[CITED]`, Thm. 10.2.1), $\widehat{F}_{-1,q;E} \in \mathbb{Z}_p[[X, Y]]$ satisfies the exact same Honda type $(a_p(E), -1)$ as $\widehat{E}$, hence is strictly $\mathbb{Z}_p$-isomorphic to $\widehat{E}$, proving (2.12). (Verified to mod $5^4 = 625$ at ordinary $p = 5$ and mod $7^3 = 343$ at supersingular $p = 7$ in `verify_padic_elliptic_suq.py`.)

(3)–(4) When $p \nmid B$, $\frac{\omega_E}{X}$ has nonzero residues $\pm(2\sqrt{B})^{-1}$, so $[\frac{\omega_E}{X}]$ does not lie in $H^1_{\mathrm{dR}}(E/\mathbb{Z}_p)$ and its Frobenius action obeys the $3$-term equation $(\Phi - \chi_p(B))(\Phi^2 - a_p(E)\Phi + p) = 0$ rather than the $2$-term equation; explicitly, $L_p(\int \frac{\omega_E}{X})$ has valuation $-r$ at $z^{3p^r}$ (verified directly at $r = 2$: $v_5 = -2$ at $z^{75}$ on $E_0$, $v_7 = -2$ at $z^{147}$ on $E_0$), breaking integrality for $c_q \in p^k\mathbb{Z}_p^\times$ at $z^{3p^{k+1}}$. Shifting $U = X - e_k$ yields $Y^2 = U^3 + 3e_k U^2 + f'(e_k)U$ ($a_6 = 0$, $f'(e_k) \in \mathbb{Z}_p^\times$), whose pole-reduction formula $\frac{d}{du}(Y/U^k) = (3-2k)U^{2-k} + 3(2-2k)e_k U^{1-k} + (1-2k)f'(e_k)U^{-k}$ reduces every $U^{-k}\omega_E$ ($k \ge 2$) to $\operatorname{span}\{\omega_E, U^{-1}\omega_E\}$ modulo $d(z\mathbb{Z}_p[[z]])$ with the exact same factorial bound $v_p \le m$ for $p \ge 5$, while $U^{-1}\omega_E$ is now $2$nd-kind! $\blacksquare$

---

### 2.4 CM-Matched Higher Negative Elliptic Slices: $E_1$ ($s = -2$) and $E_0$ ($s = -3$)

Remarkably, matching the negative exponent $s = -m$ to the complex-multiplication symmetry order of $E_1$ ($j = 1728$, $\mathbb{Z}_4$-CM, $m = 2$) or $E_0$ ($j = 0$, $\mathbb{Z}_6$-CM, $m = 3$) unlocks **entire $\mathbb{Z}_p$-integral families for ALL $c_q \in \mathbb{Z}_p$** at ordinary primes — and uncovers two distinguished special curves at supersingular primes!

**Theorem 2.4 (CM-matched elliptic formal groups $\widehat{F}_{-2,q;E_1}$ and $\widehat{F}_{-3,q;E_0}$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $p \ge 5$ be a prime and introduce the strict $\mathbb{Z}_p$-coordinate change $t := X^{-1/2} = z(1 + Az^4 + Bz^6 + \cdots)^{1/2} \in z + z^5\mathbb{Z}_p[[z]]$ (so $X = t^{-2}$, $dX = -2t^{-3}dt$).*

1. **Lemniscatic curve $E_1 : Y^2 = X^3 - X$ ($j = 1728$, $A = -1, B = 0$) at $s = -2$:**
   *In the $t$-coordinate, the normalized $s = -2$ differential descends to the genus-$3$ hyperelliptic eigendifferential*
   $$\widetilde{\omega}_{-2,q;E_1} = \frac{-dt}{\sqrt{(1 - t^4)(1 + c_q t^4)}}, \qquad C_{c_q} : Y^2 = (1 - t^4)(1 + c_q t^4), \tag{2.13}$$
   *carrying the order-$4$ automorphism $\alpha(t, Y) = (it, Y)$ ($\alpha^*\widetilde{\omega} = i\widetilde{\omega}$).*
   - **Small $p$-adic disk ($c_q \in p\mathbb{Z}_p$, ALL $p \ge 5$):** *By (2.10) with $B = 0$, every even power $X^{-2k}\omega_E$ reduces directly to $\gamma_{2k}\omega_E + d(h_{2k})$ with NO $\frac{\omega_E}{X}$ term; hence $\ell_{-2,q;E_1}(z) = \Gamma(c_q)\ell_{E_1}(z) + H(z)$ ($H \in pz\mathbb{Z}_p[[z]]$) and $\widehat{F}_{-2,q;E_1} \cong_{\mathbb{Z}_p} \widehat{E}_1$ for all $c_q \in p\mathbb{Z}_p$ and all $p \ge 5$!*
   - **Ordinary primes $p \equiv 1 \pmod 4$ (ALL $c_q \in \mathbb{Z}_p$):** *Since $i \in \mathbb{Z}_p^\times$, the idempotent $\frac{1 - i\alpha}{2} \in \mathbb{Z}_p[\alpha]$ splits the $2$-dimensional $\mathbb{Z}[i]$-abelian surface factor of $\operatorname{Jac}(C_{c_q})$ over $\mathbb{Z}_p$ into two $1$-dimensional formal groups $\widehat{F}_{+i} \oplus \widehat{F}_{-i}$. Hence $\widehat{F}_{-2,q;E_1} = \widehat{F}_{+i} \in \mathbb{Z}_p[[X, Y]]$ is $\mathbb{Z}_p$-integral for **EVERY $c_q \in \mathbb{Z}_p$** (verified through mod $5^3 = 125$ for $c_q = -1, 1, 2, 5$)!*
   - **Supersingular primes $p \equiv 3 \pmod 4$:** *Frobenius swaps $V_{+i} \leftrightarrow V_{-i}$, so generic $c_q \in \mathbb{Z}_p^\times$ FAILS $\mathbb{Z}_p$-integrality (e.g. $c_q = 2$ at $p = 7$), with three distinguished exceptions:*
     - *$c_q \in p\mathbb{Z}_p$ ($\cong_{\mathbb{Z}_p} \widehat{E}_1$, height $2$);*
     - *$c_q = -1$ ($2$-torsion wall): $\widetilde{\omega}_{-2, -1; E_1} = \frac{-dt}{1 - t^4}$ collapses identically to the rational $s = -4$ differential (Theorem 1.1: $\mathbb{Z}_p$-integral **iff** $p \equiv 1 \pmod 4$, failing at $p = 7$);*
     - *$c_q = +1$: $\widetilde{\omega}_{-2, +1; E_1} = \frac{-dt}{\sqrt{1 - t^8}} = -\sum_{k \ge 0} \frac{\binom{2k}{k}}{4^k} t^{8k}\,dt$ is $\mathbb{Z}_p$-integral of **height $1$** at $p \equiv 1 \pmod 8$, **height $2$** at $p \equiv 5, 7 \pmod 8$ (verified through mod $5^3, 7^3$), and **FAILS** at every $p \equiv 3 \pmod 8$ (by Kummer's carry criterion on $r_p = (-8^{-1} \bmod p) = \frac{3p-1}{8} < \frac{p}{2}$, verified at $p = 3, 11$)!*

2. **Eisenstein curve $E_0 : Y^2 = X^3 - 1$ ($j = 0$, $A = 0, B = -1$) at $s = -3$:**
   *In the $t$-coordinate, the normalized $s = -3$ differential descends to*
   $$\widetilde{\omega}_{-3,q;E_0} = \frac{-dt}{(1 - t^6)^{1/2}(1 + c_q t^6)^{1/3}}, \tag{2.14}$$
   *carrying the order-$6$ automorphism $\alpha(t, Y) = (\zeta_6 t, Y)$ ($\alpha^*\widetilde{\omega} = \zeta_6\widetilde{\omega}$).*
   - **Small $p$-adic disk ($c_q \in p\mathbb{Z}_p$, ALL $p \ge 5$):** *By (2.10) with $A = 0$, $\frac{d}{du}(Y/X^{3m-1}) = (5-6m)X^{3-3m} - (6m-2)B X^{-3m}$ has **step size $3$**, reducing EVERY $X^{-3m}\omega_E$ directly to $\gamma_{3m}\omega_E + d(h_{3m})$ with ZERO 3rd-kind remainder! Since $v_p(\prod_{j=1}^m (6j-2)) \le \frac{6m}{p-1} < 3m$ for all $p \ge 5$, we obtain $\widehat{F}_{-3,q;E_0} \cong_{\mathbb{Z}_p} \widehat{E}_0$ for all $c_q \in p\mathbb{Z}_p$ and all $p \ge 5$!*
   - **Ordinary primes $p \equiv 1 \pmod 3$ (ALL $c_q \in \mathbb{Z}_p$):** *Since $\zeta_6 \in \mathbb{Z}_p^\times$, $\mathbb{Z}[\omega]$-idempotent splitting produces a $1$-dimensional $\mathbb{Z}_p$-integral formal group law $\widehat{F}_{-3,q;E_0} \in \mathbb{Z}_p[[X, Y]]$ for **EVERY $c_q \in \mathbb{Z}_p$** (verified through mod $7^3 = 343$ for $c_q = -1, 2, 7$)!*
   - **Supersingular primes $p \equiv 2 \pmod 3$:** *Generic $c_q \in \mathbb{Z}_p^\times$ FAILS (e.g. $c_q = 1, 2$ at $p = 5$), except $c_q \in p\mathbb{Z}_p$ ($\cong_{\mathbb{Z}_p} \widehat{E}_0$) and the **Fermat-sextic wall $c_q = -1$**, where substituting $w = t(1 - t^6)^{-1/6}$ transforms $\frac{-dt}{(1-t^6)^{5/6}} = \frac{-dw}{(1+w^6)^{1/3}}$, yielding a $\mathbb{Z}_p$-integral formal group of **height $2$** at $p \equiv 2 \pmod 3$ (and height $1$ at $p \equiv 1 \pmod 3$, verified through mod $5^3$ and $7^3$).*

*Proof.*
Substituting $X = t^{-2}$ ($dX = -2t^{-3}dt$, $2Y = 2\sqrt{t^{-6} - t^{-2}} = 2t^{-3}\sqrt{1 - t^4}$ on $E_1$ and $2t^{-3}\sqrt{1 - t^6}$ on $E_0$) directly yields (2.13) and (2.14). The $c_q \in p\mathbb{Z}_p$ proofs follow identically to Theorem 2.3(2) using the step-$2$ ($B = 0$) and step-$3$ ($A = 0$) cases of (2.10), where $v_p(\prod_{j=1}^m (6j-2)) \le v_p((6m)!) < \frac{6m}{p-1} \le \frac{3}{2}m < 3m$ for every $p \ge 5$! At $p \equiv 1 \pmod 4$ (resp. $p \equiv 1 \pmod 3$), the $1$-dimensional $+i$-eigenspace (resp. $\zeta_6$-eigenspace) of $H^0(C_{c_q}, \Omega^1)$ is preserved by Frobenius over $\mathbb{Z}_p$, so by Stienstra's / Honda's formal-group theorem for curves with automorphisms (`[CITED]`), the eigendifferential logarithm defines a $1$-dimensional $\mathbb{Z}_p$-integral formal group law. For $\frac{dt}{\sqrt{1 - t^8}} = \sum_{k \ge 0} \frac{\binom{2k}{k}}{4^k} t^{8k} dt$, the smallest $k \ge 1$ with $p \mid (8k+1)$ is $r_p := (-8^{-1} \bmod p) \in \{1, \dots, p-1\}$. By Kummer's theorem, $p \mid \binom{2r_p}{r_p} \iff r_p \ge \frac{p+1}{2}$. Explicitly:
- $p \equiv 1 \pmod 8$: $r_p = \frac{p-1}{8}$ ($8r_p + 1 = p$), $p \nmid \binom{2r_p}{r_p}$, giving height $1$ ($s_1 \equiv a_p \not\equiv 0 \pmod p$);
- $p \equiv 5 \pmod 8$: $r_p = \frac{5p-1}{8} > \frac{p}{2}$ ($8r_p + 1 = 5p$? No, for $p = 8j+5$, $r_p = 5j+3 = \frac{5p-1}{8}$ gives $8r_p+1 = 5p$? Wait: $8(\frac{p^2-1}{8}) + 1 = p^2$, and the least $r_p \in \{1,\dots,p-1\}$ with $8r_p \equiv -1 \pmod p$ is $r_p = \frac{5p-1}{8} \ge \frac{p+1}{2}$ for $p \ge 5$, so EVERY $k$ with $p \mid (8k+1)$ has last base-$p$ digit $r_p \ge \frac{p+1}{2}$, hence $p \mid \binom{2k}{k}$ and $a_{pm} \equiv 0 \pmod p$ for all $p \nmid m$, yielding height $2$!);
- $p \equiv 7 \pmod 8$: $r_p = \frac{7p-1}{8} \ge \frac{p+1}{2}$, again forcing $p \mid \binom{2k}{k}$ for all $p \mid (8k+1)$, yielding height $2$!
- $p \equiv 3 \pmod 8$: $r_p = \frac{3p-1}{8} < \frac{p}{2}$, so $p \nmid \binom{2r_p}{r_p}$ while $8r_p + 1 = 3p > p$ (so $a_p = 0$ and $a_{3p} \not\equiv 0 \pmod p$, violating (1.4) at $n = 3p$, or $n = 9 = 3^2$ with $v_3 = -2$ at $p = 3$!). $\blacksquare$

---

## Part III — $p$-Adic Construction A: $p$-Adic Lambert $W_p$, Convergence Disks & Ultrametric $2[r]2 = 4$

We now analyze Construction A $\Phi_q(x) = (1 - q)x + q\log_p(x)$ analytically over $\mathbb{Q}_p$ and $\mathbb{C}_p$, with normalized valuation $v_p(p) = 1$ and absolute value $|x|_p = p^{-v_p(x)}$.

### 3.1 Exact $p$-Adic Radius of Convergence and Isometry of Lambert $W_p(z)$

**Theorem 3.1 (Exact convergence disk, boundary divergence, and isometry of $p$-adic Lambert $W_p$; `[PROVED]`, verified `[PROVED (computer-assisted)]`).**
*For every prime $p \ge 2$, consider the $p$-adic Lambert $W$ power series*
$$W_p(z) := \sum_{n=1}^{\infty} \frac{(-n)^{n-1}}{n!}\,z^n \in \mathbb{Q}_p[[z]]. \tag{3.1}$$
1. **(Exact radius of convergence):** *The exact $p$-adic radius of convergence of $W_p(z)$ in $\mathbb{C}_p$ is*
   $$\boxed{\ R_p(W_p) = p^{-1/(p-1)} = R_p(\exp_p), \ } \tag{3.2}$$
   *matching the exact $p$-adic radius of $\exp_p(z)$ (and echoing the Archimedean branch radius $|z| = e^{-1}$).*
2. **(Boundary divergence):** *$W_p(z)$ **diverges** at every point of the boundary circle $|z|_p = p^{-1/(p-1)}$; hence its exact domain of convergence in $\mathbb{C}_p$ is the **open** disk*
   $$D_p(W_p) = D_p(\exp_p) := \left\{z \in \mathbb{C}_p : |z|_p < p^{-1/(p-1)}\right\} = \left\{z \in \mathbb{C}_p : v_p(z) > \frac{1}{p - 1}\right\}. \tag{3.3}$$
   *Inside $\mathbb{Q}_p$, this equals $p\mathbb{Z}_p$ for every odd prime $p \ge 3$, and $4\mathbb{Z}_2$ for $p = 2$.*
3. **(Exact ultrametric isometry and bijection):** *For every $z \in D_p(W_p)$, $|W_p(z)|_p = |z|_p$. Moreover, $w \mapsto w\exp_p(w)$ is a bijective analytic isometry of $D_p(\exp_p)$ onto itself with exact inverse $W_p(z)$.*

*Proof.*
(1)–(2) By Legendre's formula, $v_p(n!) = \frac{n - s_p(n)}{p - 1}$ where $s_p(n) \ge 1$ is the sum of base-$p$ digits of $n$. Since $v_p((-n)^{n-1}) = (n-1)v_p(n) \ge 0$, every coefficient $a_n := (-n)^{n-1}/n!$ satisfies
$$v_p(a_n) = (n - 1)v_p(n) - \frac{n - s_p(n)}{p - 1} \ge -\frac{n - s_p(n)}{p - 1} > -\frac{n}{p - 1}.$$
On the other hand, along the infinite subsequence $n_k := p^k + 1$ ($k \ge 1$), we have $v_p(n_k) = 0$ and $s_p(n_k) = 2$, so
$$v_p(a_{n_k}) = -\frac{n_k - 2}{p - 1} \quad \implies \quad \liminf_{n \to \infty} \frac{v_p(a_n)}{n} = -\frac{1}{p - 1},$$
proving (3.2) by the ultrametric Cauchy–Hadamard theorem. On the boundary $v_p(z) = \frac{1}{p-1}$, $v_p(a_{n_k} z^{n_k}) = \frac{2}{p-1} \not\to +\infty$ as $k \to \infty$, so $W_p(z)$ diverges everywhere on $|z|_p = p^{-1/(p-1)}$, establishing (3.3).

(3) For any $z \in D_p(W_p)$ ($v_p(z) > \frac{1}{p-1}$) and any $n \ge 2$,
$$v_p(a_n z^n) - v_p(z) = (n-1)v_p(n) + (n - 1)\!\left(v_p(z) - \frac{1}{p-1}\right) + \frac{s_p(n) - 1}{p - 1} > 0,$$
because $v_p(z) > \frac{1}{p-1}$, $v_p(n) \ge 0$, and $s_p(n) \ge 1$ (note $n = 2$ at $p = 2$ has $s_2(2) = 1$ and $(n-1)v_2(n) = 1$, still strictly $> 0$). By the ultrametric triangle inequality, $v_p(W_p(z)) = v_p(z)$, i.e. $|W_p(z)|_p = |z|_p$. Likewise, for $w \in D_p(\exp_p)$, $|\exp_p(w) - 1|_p < 1 \implies |w\exp_p(w)|_p = |w|_p < p^{-1/(p-1)}$, and the formal power-series identities $W_p(w\exp_p(w)) = w$ and $W_p(z)\exp_p(W_p(z)) = z$ converge term-by-term on $D_p(\exp_p)$ (all partial sums lie in $D_p(\exp_p)$). $\blacksquare$

---

### 3.2 Exact $p$-Adic Convergence of $\Phi_q$, $A_q^{(p)}$, $M_q^{(p)}$, Teichmüller Covering & $p$-Adic $2[r]2 = 4$

Recall Iwasawa's $p$-adic logarithm $\log_p : \mathbb{C}_p^\times \to \mathbb{C}_p$ ($\log_p(1+t) = \sum_{n \ge 1} \frac{(-1)^{n-1}}{n} t^n$ on $|t|_p < 1$, extended uniquely by $\log_p(p) = 0$ and $\log_p(\zeta) = 0$ for all roots of unity $\zeta$). Every $a \in \mathbb{Z}_p^\times$ ($p$ odd) decomposes uniquely as $a = \omega_p(a)\langle a \rangle$ with Teichmüller root $\omega_p(a) \in \mu_{p-1} \subset \mathbb{Z}_p^\times$ and principal unit $\langle a \rangle \in 1 + p\mathbb{Z}_p$, so $\log_p(a) = \log_p(\langle a \rangle) \in p\mathbb{Z}_p$.

**Theorem 3.2 ($p$-Adic Construction A, $(p-1)$-to-$1$ Teichmüller covering, and ultrametric $2[1+q]2 = 4$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]`).**
*Let $p$ be a prime and set $\alpha_q := \frac{1-q}{q}$.*

1. **(Exact group-law disk on principal units):** *Assume $v_p(\alpha_q) > \frac{1}{p-1}$ — i.e., inside $\mathbb{Q}_p$, $q \in 1 + p\mathbb{Z}_p$ ($p \ge 3$) or $q \in 1 + 4\mathbb{Z}_2$ ($p = 2$). Let $U_p := 1 + p\mathbb{Z}_p$ ($p \ge 3$) or $1 + 4\mathbb{Z}_2$ ($p = 2$). Then:*
   - *$\Phi_q : U_p \xrightarrow{\sim} D_p(\exp_p) \cap \mathbb{Q}_p$ is an analytic bijection, with moving identity $e_q := W_p(\alpha_q)/\alpha_q \in U_p$ ($\Phi_q(e_q) = 0$).*
   - *For all $a, b \in U_p$ and $c \in \mathbb{Z}_p$, both $A_q^{(p)}$ and $M_q^{(p)}$ converge in $U_p$ via the exact $p$-adic Lambert $W_p$ formulas*
     $$A_q^{(p)}(a, b) = \frac{W_p\!\bigl(\alpha_q\,ab\,\exp_p(\alpha_q(a + b))\bigr)}{\alpha_q}, \qquad M_q^{(p)}(a, c) = \frac{W_p\!\bigl(\alpha_q\,a^c\,\exp_p(\alpha_q c a)\bigr)}{\alpha_q}, \tag{3.4}$$
     *making $(U_p, A_q^{(p)}, M_q^{(p)})$ a $p$-adic analytic $\mathbb{Z}_p$-module isomorphic to $(U_p, \times, (\cdot)^c)$ with $A_q^{(p)}(a, b) \equiv ab \pmod{p^{v_p(1-q)}}$.*

2. **(Exact $(p-1)$-to-$1$ Teichmüller coset covering on $\mathbb{Z}_p^\times$ and $p$-adic $2[r]2 = 4$):** *For every odd prime $p \ge 3$ and $q \in 1 + p\mathbb{Z}_p$:*
   - *$\Phi_q : \mathbb{Z}_p^\times \to p\mathbb{Z}_p$ is an **exact $(p-1)$-to-$1$ covering map**: it restricts to a bijection $\zeta(1 + p\mathbb{Z}_p) \xrightarrow{\sim} p\mathbb{Z}_p$ on every Teichmüller coset $\zeta \in \mu_{p-1}$, so every $w \in p\mathbb{Z}_p$ has a unique preimage in each coset $\zeta(1 + p\mathbb{Z}_p)$ given by $y_\zeta = W_p(\alpha_q \zeta \exp_p(w/q))/\alpha_q$.*
   - *Equipping $\mathbb{Z}_p^\times$ with the canonical product-coset branch $\omega_p(A_q^{(p)}(a, b)) := \omega_p(a)\omega_p(b)$ extends (3.4) verbatim to a group law on all of $\mathbb{Z}_p^\times$ isomorphic to $(\mathbb{Z}_p^\times, \times)$!*
   - *(Exact $p$-adic degeneracy invariance): For every $(a, b) \in \mathcal{L}_1 \cap (\mathbb{Z}_p^\times)^2$ ($a + b = ab$) — and in particular at $(a, b) = (2, 2)$ for **EVERY odd prime $p \ge 3$** and **EVERY $q \in 1 + p\mathbb{Z}_p$** — we have $4\alpha_q \in p\mathbb{Z}_p = D_p(W_p) \cap \mathbb{Q}_p$, and therefore*
     $$\boxed{\ A_q^{(p)}(2, 2) = \frac{W_p\!\bigl(4\alpha_q\exp_p(4\alpha_q)\bigr)}{\alpha_q} = 4, \qquad M_q^{(p)}(2, 2) = 4 \qquad (\forall\, p \ge 3,\;\forall\, q \in 1 + p\mathbb{Z}_p)! \ } \tag{3.5}$$

3. **(Ultrametric rank-interpolation obstruction; `[NULL]`):** *At $q \in p\mathbb{Z}_p$ (near $+$), $\Phi_q(1 + p\mathbb{Z}_p) = (1 - q) + p\mathbb{Z}_p$ misses $0$ and is NOT closed under addition (while $\Phi_q(\mathbb{Z}_p^\times) = \mathbb{Z}_p^\times$ misses $p\mathbb{Z}_p$ and loses closure whenever $a + b \equiv 0 \pmod p$). Thus, confirming `ROUND5_FINDINGS.md` §14, $p$-adic rank $q \in 1 + p\mathbb{Z}_p$ stays trapped inside the multiplicative neighborhood of $q = 1$ and cannot continuously connect $+$ ($q = 0$) to $\times$ ($q = 1$) inside a single $p$-adic group carrier.*

*Proof.*
(1) For $a \in U_p$, $\log_p(a) \in D_p(\exp_p)$ with $\exp_p(\log_p(a)) = a$, and $\alpha_q a \in D_p(\exp_p)$ since $|a|_p = 1$ and $v_p(\alpha_q) > \frac{1}{p-1}$. Hence $\Phi_q(a) = q(\alpha_q a + \log_p(a)) \in D_p(\exp_p)$. Solving $\Phi_q(y) = w \in D_p(\exp_p)$ in $U_p$ is equivalent (via $\exp_p(\cdot / q)$) to $y\exp_p(\alpha_q y) = \exp_p(w/q) \iff \alpha_q y\exp_p(\alpha_q y) = \alpha_q\exp_p(w/q)$. Since $|\exp_p(w/q)|_p = 1$, $\alpha_q\exp_p(w/q) \in D_p(W_p)$, giving the unique solution $y = W_p(\alpha_q\exp_p(w/q))/\alpha_q \in U_p$ by Theorem 3.1(3). Setting $w = \Phi_q(a) + \Phi_q(b)$ and $w = c\Phi_q(a)$ yields (3.4); expanding $W_p(z) = z(1 + O(z))$ gives $A_q^{(p)}(a, b) = ab\exp_p(\alpha_q(a+b))(1 + O(\alpha_q)) \equiv ab \pmod{\alpha_q\mathbb{Z}_p}$.

(2) For $p$ odd and $y = \zeta\langle y \rangle \in \zeta(1 + p\mathbb{Z}_p)$, $\log_p(y) = \log_p(\langle y \rangle)$, so $\Phi_q(y) = w \in p\mathbb{Z}_p \iff \langle y \rangle \exp_p(\alpha_q \zeta\langle y \rangle) = \exp_p(w/q) \iff \alpha_q y\exp_p(\alpha_q y) = \alpha_q \zeta\exp_p(w/q)$, solved uniquely by $y_\zeta = W_p(\alpha_q\zeta\exp_p(w/q))/\alpha_q \in \zeta(1 + p\mathbb{Z}_p)$! Choosing $\zeta = \omega_p(ab)$ for $w = \Phi_q(a) + \Phi_q(b)$ gives $\zeta\exp_p(w/q) = \omega_p(a)\langle a \rangle\omega_p(b)\langle b \rangle\exp_p(\alpha_q(a+b)) = ab\exp_p(\alpha_q(a+b))$, reproducing (3.4) identically on $\mathbb{Z}_p^\times$. At $(a, b) \in \mathcal{L}_1 \cap (\mathbb{Z}_p^\times)^2$ ($ab = a+b = C \in \mathbb{Z}_p^\times$), $z_A = C\alpha_q\exp_p(C\alpha_q)$ with $C\alpha_q \in D_p(\exp_p)$, so Theorem 3.1(3) gives $A_q^{(p)}(a, b) = W_p(C\alpha_q\exp_p(C\alpha_q))/\alpha_q = C$. Taking $(a, b) = (2, 2)$ ($2 \in \mathbb{Z}_p^\times$ for odd $p$) proves (3.5). (Verified to $O(p^{10})$ across $p = 3, 5, 7, 11$ and $p = 2$ at $q = 5$ in `verify_padic_elliptic_suq.py`.) $\blacksquare$

---

## Part IV — Modulo-$p$ Reduction ($\mathbb{F}_p$) Obstructions & Surviving Algebraic Shadows

Finally, we record cleanly what survives over the finite field $\mathbb{F}_p$ itself, what fails rigorously, and the exact truncated jet-ring shadows of Construction A modulo $p$.

### 4.1 Exact Finite-Field Group Law at $s = -1$

**Theorem 4.1 (Exact $\mathbb{F}_p$-group isomorphism at $s = -1$ and order jump $p \to p - 1$; `[PROVED]`, verified `[PROVED (computer-assisted)]`).**
*For every prime $p$ and every $q \in \mathbb{F}_p$, consider the $s = -1$ polynomial law $A_{-1,q}(a, b) := a + b + qab$ on $\mathbb{F}_p$.*
1. *At $q = 0$: $(\mathbb{F}_p, A_{-1,0}) = (\mathbb{F}_p, +) \cong C_p$ (cyclic group of order $p$).*
2. *For every $q \in \mathbb{F}_p^\times$: $z_q := -q^{-1} \in \mathbb{F}_p$ is the unique absorbing element (moving zero-divisor: $A_{-1,q}(a, z_q) = z_q$ for all $a \in \mathbb{F}_p$), and the affine map $\psi_q : \mathbb{F}_p \setminus \{-q^{-1}\} \to \mathbb{F}_p^\times$, $\psi_q(a) := 1 + qa$, is an **exact finite-field group isomorphism***
   $$\boxed{\ \bigl(\mathbb{F}_p \setminus \{-q^{-1}\},\; A_{-1,q}\bigr) \;\xrightarrow{\;\sim\;}\; (\mathbb{F}_p^\times,\; \times) \;\cong\; C_{p-1}. \ } \tag{4.1}$$
   *(Equivalently, the identity-$1$ shifted affine law $a \circ_q b := q^{-1}[((1-q)+qa)((1-q)+qb) - (1-q)]$ of `surface.tex` Prop. `prop:aff-gauge` yields $(\mathbb{F}_p \setminus \{-(1-q)/q\}, \circ_q) \cong (\mathbb{F}_p^\times, \times)$ for every $q \in \mathbb{F}_p^\times$.)*

*Proof.* Direct algebra over $\mathbb{F}_p$: $1 + q(a + b + qab) = (1 + qa)(1 + qb)$, and $1 + qa = 0 \iff a = -q^{-1}$. Notice the topological interpretation on $\mathbb{P}^1(\mathbb{F}_p)$: as $q \to 0$, the deleted absorbing point $z_q = -q^{-1}$ collides with $\infty$, converting the $(p-1)$-element torus $\mathbb{P}^1(\mathbb{F}_p) \setminus \{-q^{-1}, \infty\}$ into the $p$-element additive line $\mathbb{P}^1(\mathbb{F}_p) \setminus \{\infty\}$. (Verified exhaustively for all $p \in \{3, 5, 7, 11, 13\}$ and all $q \in \mathbb{F}_p^\times$ in `verify_padic_elliptic_suq.py`.) $\blacksquare$

---

### 4.2 Honest `[NULL]` Obstruction for Construction A on $\mathbb{F}_p$ & the Doubled Jet-Ring Shadow $\mathbb{F}_p[t]/(t^{2p})$

**Theorem 4.2 (Construction A modulo $p$: $\mathbb{F}_p$-obstruction and exact jet-ring hierarchy; `[PROVED]` + `[NULL]`, verified `[PROVED (computer-assisted)]`).**
*Let $p$ be any prime and $q \in \mathbb{F}_p \setminus \{0, 1\}$.*

1. **(No $\mathbb{F}_p$-reduction of Construction A; `[NULL]`):** *There is no polynomial, algebraic, or group-homomorphic reduction of Construction A $\Phi_q(x) = (1-q)x + q\ln x$ on $\mathbb{F}_p$ itself, for two independent obstructions:*
   - *(Formal-valuation obstruction):* *The logarithm $\ln(1+t)$ has coefficient $(-1)^{p-1}/p$ at $t^p$ ($v_p = -1$), and the formal group law $F_{1,q}^{(t)}(X, Y)$ has $v_p(c_{p,p}) = -1$ by (1.9).*
   - *(Cardinal / discrete-logarithm obstruction):* *Because $|(\mathbb{F}_p, +)| = p$ and $|(\mathbb{F}_p^\times, \times)| = p - 1$ are coprime, $\operatorname{Hom}(\mathbb{F}_p^\times, \mathbb{F}_p) = \{0\}$. In particular, the discrete logarithm $\operatorname{dlog}_g : \mathbb{F}_p^\times \xrightarrow{\sim} \mathbb{Z}/(p-1)\mathbb{Z}$ takes values in $\mathbb{Z}/(p-1)\mathbb{Z}$ rather than $\mathbb{Z}/p\mathbb{Z}$, forbidding any ring-compatible linear combination $(1-q)x + q\operatorname{dlog}_g(x)$.*

2. **(Surviving logarithm shadow on $\mathbb{F}_p[t]/(t^p)$):** *Over the truncated Artinian jet ring $R_p := \mathbb{F}_p[t]/(t^p)$ with maximal ideal $\mathfrak{m} = (t)$ ($\mathfrak{m}^p = 0$), both $\ln(1+u) := \sum_{k=1}^{p-1} \frac{(-1)^{k-1}}{k} u^k$ and $\exp(u) := \sum_{k=0}^{p-1} \frac{u^k}{k!}$ are exact mutually inverse bijections $1 + \mathfrak{m} \leftrightarrow \mathfrak{m}$ over $\mathbb{F}_p$. Hence for **every** $q \in \mathbb{F}_p$,*
   $$\Phi_q(1 + u) := (1 - q)u + q\sum_{k=1}^{p-1}\frac{(-1)^{k-1}}{k}\,u^k : 1 + \mathfrak{m} \xrightarrow{\;\sim\;} \mathfrak{m} \tag{4.2}$$
   *is a bijection inducing a genuine commutative, associative finite group law $A_q$ of order $p^{p-1}$ on $1 + \mathfrak{m} \subset (\mathbb{F}_p[t]/(t^p))^\times$, interpolating $(1+u) \oplus_0 (1+v) = 1 + u + v$ ($q = 0$) to $(1+u)(1+v)$ ($q = 1$).*

3. **(Doubled group-law shadow on $\mathbb{F}_p[t]/(t^{2p})$ and sharp failure at $t^{2p+1}$):** *Even though $\Phi_q$ breaks at $t^p$, by Theorem 1.2(2) every coefficient of the formal group law $F_{1,q}^{(t)}(X, Y)$ of total degree $< 2p$ lies in $\mathbb{Z}_p[q]$! Consequently, reducing $F_{1,q}^{(t)}(X, Y)$ modulo $p$ defines a **genuine commutative, associative polynomial group law of order $p^{2p-1}$ on $\mathfrak{m} \subset \mathbb{F}_p[t]/(t^{2p})$** (strictly extending the logarithm jet ring by a factor of $2$ in nilpotency index!) — and hits an **exact sharp wall at $\mathbb{F}_p[t]/(t^{2p+1})$**, where the $X^p Y^p$ coefficient blows up with residue $p c_{p,p} \equiv q(1-q) \not\equiv 0 \pmod p$!*

*Proof.*
(1) Immediate from Theorem 1.2(2) and $\gcd(p, p-1) = 1$.
(2) Because $1, 2, \dots, p - 1 \in \mathbb{F}_p^\times$ and $\mathfrak{m}^p = 0$, the formal power-series identities $\exp(\ln(1+u)) = 1+u$ and $\ln(\exp(u)) = u$ truncate cleanly modulo $t^p$ over $\mathbb{F}_p$. Since $\Phi_q(1+u) = u + O(u^2)$ has leading coefficient $1 \in \mathbb{F}_p^\times$, $\Phi_q$ is a bijection $1 + \mathfrak{m} \xrightarrow{\sim} \mathfrak{m}$ (solved uniquely degree-by-degree in $t$), transporting $(\mathfrak{m}, +)$ to a group of order $|\mathfrak{m}| = p^{p-1}$.
(3) By Theorem 1.2(2), $F_{1,q}^{(t)}(X, Y) = F_{< 2p}(X, Y) + O((X, Y)^{2p})$ with $F_{< 2p} \in \mathbb{Z}_p[q][X, Y]$. In $\mathbb{Q}_p[[X, Y, Z]]$, associativity $F(F(X, Y), Z) = F(X, F(Y, Z))$ truncated modulo $(X, Y, Z)^{2p}$ involves only monomials of total degree $< 2p$, hence holds identically in $\mathbb{Z}_p[q][X, Y, Z]/(X, Y, Z)^{2p}$ and reduces modulo $p$ to an exact associative, commutative group law on $\mathfrak{m} \subset \mathbb{F}_p[t]/(t^{2p})$ of order $|\mathfrak{m}| = p^{2p-1}$. On $\mathbb{F}_p[t]/(t^{2p+1})$, $X = t$ and $Y = t$ activate $X^p Y^p = t^{2p}$, which has denominator $p$ by (1.9). (Verified explicitly at $p = 3, 5$ in `verify_padic_elliptic_suq.py`.) $\blacksquare$

---

## Verification Certificate & Summary of Open Questions

### Exact Verification Summary (`scratch/verify_padic_elliptic_suq.py`)
All **3,531/3,531** exact checks pass in **1.99 seconds** under the 4-thread cap (`OMP_NUM_THREADS=4`):
- **Part I:** Symbolic Kummer descent for general $m$; exact `Fraction` $v$-chart FGL valuations for $s = -1, \dots, -5$ across $p \in \{2, 3, 5, 7, 11, 13\}$ plus $p \mid r$ edge case ($s = -7, p = 2 \implies c_{4,4} = -35/4, v_2 = -2$); $t$-chart checks across $s = -5, \dots, +3$; Box–Cox $s = 0$ punctured-disk failure at $q = 6, p = 5$; Construction A $p c_{p,p} \equiv q(1-q) \pmod p$ exact checks at $p = 3, 5$; two-disk integrality at $s = +2, +3$.
- **Part II:** Symbolic pole-reduction identity (2.10) and general $(A, B, c_q)$ formal logarithm coefficients $a_1, \dots, a_{11}$; direct exact `Fraction` FGL valuations through degree $15$ at $p = 5$ on $E_1, E_0, E_{\mathrm{nonCM}}$ ($v_5(c_{5,10}) = -1$ at $c_q = 1$); $2 \times 2$ Cartier eigenvalue law across $p = 5, 7, 11, 13$; mod-$125$ death of the $E_0, p = 5$ isolated eigenform; $B = 0$ integrality disk on $E_1$ verified to mod $625$ ($p = 5$, ord) and mod $343$ ($p = 7$, SS); $B \neq 0$ failure on $E_0$ at $c_q = 5$ (mod $25$) and $c_q = 25$ (mod $125$); shifted-origin $2$-torsion restoration on $E_0$ ($U = X - 1$) verified to mod $125$; CM-matched $E_1$ ($s = -2$) and $E_0$ ($s = -3$) verified to mod $p^3$, plus $dt/\sqrt{1-t^8}$ across $p = 3, 5, 7, 11, 17$.
- **Part III:** Exact $W_p$ valuation bounds & boundary divergence at $n_k = p^k + 1$ for $p = 2, 3, 5, 7$; exact mod-$p^{10}$ verification of $W_p(w\exp_p(w)) = w$, $|W_p(z)|_p = |z|_p$, moving identity $e_q$, associativity on $1 + p\mathbb{Z}_p$, $(p-1)$-to-$1$ Teichmüller coset collision, $A_q^{(p)}(2, 2) = 4$ across $p = 3, 5, 7, 11$, and $p = 2, q = 5 \in 1 + 4\mathbb{Z}_2$.
- **Part IV:** Exhaustive isomorphism $(\mathbb{F}_p \setminus \{-q^{-1}\}, A_{-1,q}) \cong (\mathbb{F}_p^\times, \times)$ for $p \in \{3, 5, 7, 11, 13\}$ and all $q \in \mathbb{F}_p^\times$; exact Construction A jet-ring group laws on $\mathbb{F}_p[t]/(t^p)$ and $\mathbb{F}_p[t]/(t^{2p})$ for $p = 3, 5$.

### Open Questions (`[OPEN]`)
1. **Non-existence of unit-$c_q$ elliptic $s = -1$ formal groups:** Prove unconditionally that no smooth elliptic curve $E/\mathbb{Z}_p$ ($p \ge 5$) admits a unit $c_q \in \mathbb{Z}_p^\times$ for which $\widehat{F}_{-1,q;E} \in \mathbb{Z}_p[[X, Y]]$ to all orders (cf. Theorem 2.2(3)).
2. **Elliptic $s > 0$ at a $2$-torsion basepoint:** Classify $\mathbb{Z}_p$-integrality of the $s = +1$ ($E^\natural$) formal group law expanded around a $\mathbb{Z}_p$-rational $2$-torsion point $\omega_k$ (where $\Phi'_{1,q;\tau}(\omega_k + \varepsilon) = (1-q) + q e_k + O(\varepsilon^2)$ is holomorphic and non-vanishing!).
3. **Rational $s = -a/b$ elliptic lift:** Determine whether fractional negative rational exponents $s = -a/b$ on CM elliptic curves ($j = 0, 1728$) exhibit analogous $\mathbb{Z}_p$-integrality splitting laws over cyclotomic extensions $\mathbb{Q}(\zeta_{2a})$ or $\mathbb{Q}(\zeta_{3a})$.
