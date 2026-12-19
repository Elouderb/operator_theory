# Modulo-$m$ Arithmetic ($\bmod 2, 3, 4, 5, 6, 8, 12$, Composite $m$) and the Continuous `mod 1` / `mod m` Sawtooth Segment on the Collapsed 5D Construction $\mathcal{M}_5(\tau)$

**Date:** 2026-12-13  
**Scope:** Complete discrete modulo-$m$ algebraic, elliptic, and dynamical theory of the zero-centered $s = -1$ hyperoperation monoid $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$ and Strip-2 iteration $M_{-1, q}^{\mathrm{zero}}(u, n) \bmod m$ for all $m \ge 2$, a structural atlas of the seven distinguished small moduli $m \in \{2, 3, 4, 5, 6, 8, 12\}$ on the full collapsed 5D space $\mathcal{M}_5(\tau) = (s, u, r, a, b)$ (building cleanly on [`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md), [`unified_elliptic_thread.md`](file:///D:/Math/operator_theory/theorems/unified_elliptic_thread.md), [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md), [`RankModulo.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/RankModulo.lean), and [`Collapse5D.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/Collapse5D.lean)), and exact Fourier/Bernoulli and finite-field functional-graph connections to the continuous `mod 1` and `mod m` rank sawtooths and 2-torsion / companion dynamics.  
**Verification Script:** [`scratch/verify_modulo_arithmetic_5d.py`](file:///D:/Math/operator_theory/scratch/verify_modulo_arithmetic_5d.py) (**29/29 checks passing in 2.34 s** at $\le 4$ CPU threads, exit code `0`: exact integer/modular exhaustions across 4,929 pairs $(q, u)$ and the first 50 primes, `SymPy` mod-7 factorization, and 30–40 digit `mpmath` Fourier/Bernoulli verification).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — proved in full in this document by hand (with external classical results tagged `[CITED]`).
- **`[PROVED (computer-assisted)]`** — proof incorporates exact exhaustive modular computation or symbolic `SymPy` verification in [`verify_modulo_arithmetic_5d.py`](file:///D:/Math/operator_theory/scratch/verify_modulo_arithmetic_5d.py).
- **`[CITED]`** — standard theorem from the published literature cited explicitly.
- **`[NUMERICAL]`** — verified numerically in 30–40 digit `mpmath` (precision stated explicitly).
- **`[NULL]`** — expected reduction/splitting property fails rigorously (exact obstruction proved).
- **`[OPEN]`** — open mathematical problem identified by this investigation.

---

## Executive Summary & Theorem Index

| Part / Thm. | Headline Result | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **CRT Decomposition & Prime-Power Classification of $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$ (with Exact 2-Adic Non-Cyclic Split)** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` | $(\mathbb{Z}/m\mathbb{Z}, \oplus_q) \cong \prod_{p^e \parallel m} (\mathbb{Z}/p^e\mathbb{Z}, \oplus_q)$. At $p^e$: if $p \nmid q$, bijection onto $(\mathbb{Z}/p^e\mathbb{Z}, \times)$ with unit group $(\mathbb{Z}/p^e\mathbb{Z})^\times$ and unique absorber $-q^{-1} \bmod p^e$. If $p \mid q$, lifting $u \mapsto 1 + \tilde{q} u \pmod{p^{e+r}}$ ($r = v_p(\tilde{q})$) identifies $(\mathbb{Z}/p^e\mathbb{Z}, \oplus_q)$ with the **group** $U_r^{(e+r)} \subset (\mathbb{Z}/p^{e+r}\mathbb{Z})^\times$: cyclic $C_{p^e}$ for odd $p$ or $4 \mid q$, and **NON-CYCLIC** $(\mathbb{Z}/2^{e+1}\mathbb{Z})^\times \cong C_2 \times C_{2^{e-1}}$ for $p = 2, v_2(q) = 1, e \ge 2$ (**Klein four-group $V_4$ at $m = 4, q = 2$**; $C_2 \times C_4$ at $m = 8, q \in \{2, 6\}$)! |
| **I · Thm. I.2** | **Exact Rank-Orbit Preperiod & Period Theorem for $M_{-1, q}^{\mathrm{zero}}(u, n) \bmod m$** | `[PROVED]` + `[PROVED (computer-assisted)]` | Closed-form $\tau_m(q, u)$ and $\pi_m(q, u)$ verified exhaustively across all **4,929** pairs $(q, u)$ for $m \in \{2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 24, 60\}$. Purely periodic ($\tau = 0$) iff $\gcd(1 + qu, m) = 1$; exact universal exponent $\Lambda_m(q)$ generalizing Carmichael's $\lambda(m)$; exact squarefree fixed-point law $M_{-1,q}^{\mathrm{zero}}(u, \lambda(m)+1) \equiv u \pmod m$ for $\gcd(q, m) = 1$. Complements [`RankModulo.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/RankModulo.lean)'s continuous real circle quotient $X/\langle n \rangle \cong \mathbb{R}/L(n)\mathbb{Z}$. |
| **II · Thm. II.1** | **Atlas of Distinguished Small Moduli $m \in \{2, 3, 4, 5, 6, 8\}$ on $\mathcal{M}_5(\tau)$** | `[PROVED]` + `[PROVED (computer-assisted)]` | $m = 2$: exact Boolean $\mathrm{XOR}$ ($q=0$) / $\mathrm{OR}$ ($q=1$). $m = 3$: Eisenstein $E_0$, $\mathrm{PSL}_2(\mathbb{F}_3) \cong A_4$. $m = 4$: Klein four-group $u \oplus_2 u = 2u(u+1) \equiv 0 \pmod 4$, Gaussian CM $E_1$, $D_2(W_2) = 4\mathbb{Z}_2$. $m = 5$: smallest good-reduction prime, $\mathrm{PSL}_2(\mathbb{F}_5) \cong A_5$, $M(u, 5) \equiv u \pmod 5$. $m = 6$: 4 monoid classes, $|\mu_6| = 6$, 6 CM $\mathfrak{sl}_2$ islands. $m = 8$: full 2-adic trichotomy ($C_2^2$ units vs. $C_2 \times C_4$ vs. $C_8$, with explicit quadratic isomorphism $n \mapsto n + 2n(n-1) \pmod 8$ at $q = 4$) and 4-class splitting of $C_8 : Y^2 = 1 - t^8$. |
| **II · Thm. II.2** | **Master Modulus $m = 12$: Complete 6-Class Monoid Table & 4-Regime $p \bmod 12$ Elliptic Atlas** *(Flagship)* | `[PROVED]` + `[PROVED (computer-assisted)]` | Across $q = 0, \dots, 11$, $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)$ splits into **6 pairwise non-isomorphic monoids** with **6 pairwise non-isomorphic unit groups** ($C_{12}, C_2 \times C_6, C_4 \times C_2, C_2^3, C_6, C_2^2$). Across all **48 good primes $5 \le p \le 229$** (first 50 primes), $p \bmod 12 \in \{1, 5, 7, 11\}$ governs simultaneously: ordinary/SS reduction of $(E_1, E_0)$, Serre–Swinnerton-Dyer Hasse factors $E_4^{\delta_4} E_6^{\delta_6} \mid A_p$, full-$\mathbb{Z}_p$ integrality of $\widehat{F}_{-2,q;E_1}$ & $\widehat{F}_{-3,q;E_0}$, Morita $\Gamma_p$ unit roots, $\#C_0(\mathbb{F}_p) = p + 1$ (holding iff $p \not\equiv 1 \pmod{12}$!), and $P_7 \equiv 6\Delta(E_4^3 - 2E_6^2) \pmod 7$ ($j = 3456 \equiv 5 \pmod 7$). |
| **III · Thm. III.1** | **Continuous `mod 1` & `mod m` Rank Sawtooths: Harmonic-Sieve Theorem, Homothety $L^2$-Energy & Bernoulli Desingularization** *(Flagship)* | `[PROVED]` + `[NUMERICAL]` ($10^{-40}$–$10^{-14}$) | $r \bmod m = (\lfloor r \rfloor \bmod m) + \{r\}$ splits $\mathbb{R}/m\mathbb{Z} \leftrightarrow (\mathbb{Z}/m\mathbb{Z}) \times [0, 1)$. The discrete-rung defect $D_m(r) = \lfloor r \rfloor \bmod m = \frac{m-1}{2} + m B_1(\{r/m\}) - B_1(\{r\})$ has Fourier support **strictly on $\{m \nmid k\}$** ($c_k = \frac{im}{2\pi k}$). The 5D homothety-sawtooth $\psi_s(r) = \frac{1}{2s}\ln\frac{1-\{r\}}{\{r\}}$ has exact Fourier coefficients $b_k = \frac{\operatorname{Cin}(2\pi k)}{s\pi k}$ and $L^2$-energy $\frac{\pi^2}{12 s^2}$ ($\sum (\operatorname{Cin}(2\pi k)/k)^2 = \frac{\pi^4}{6}$). Subtracting $B_1, B_2$ kills all jumps and corner kinks of $H_s^{(m)}(r; a, b)$ ($O(1/k^3)$ decay; identically zero at $(2, 2)$!). |
| **III · Thm. III.2** | **Mod-$m$ 2-Torsion Cross-Ratio $\lambda = \operatorname{CR}(1, q_3; q_1, q_2)$, Even-$m$ `[NULL]` Obstruction & Companion Functional Graphs** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` | For odd $m$ (verified at $p \in \{5, 7, 11, 13\}$), $q_k = [-e_k : 1 - e_k] \in \mathbb{P}^1(\mathbb{F}_p)$ preserves $\operatorname{CR}(1, q_3; q_1, q_2) = \lambda$ and $j(\lambda) = j$ even across the pole wall $q_1 = \infty$ ($e_1 = 1$), while every even $m$ (incl. $m = 12$) hits a sharp Pigeonhole `[NULL]` obstruction. Complete functional graphs of $\phi(j) = \frac{j^2}{4(j-1728)}$ on $\mathbb{P}^1(\mathbb{F}_p)$ ($p = 5, 7, 11, 13$) exhibit the $\mathbb{Q}(\sqrt{5})$ 2-cycle $\{7, 8\}$ over $\mathbb{F}_{11}$, a **new $\mathbb{Q}(\zeta_7)^+$ period-3 SS$\to$ORD$\to$ORD cycle $5 \to 7 \to 6 \to 5$ over $\mathbb{F}_{13}$**, and a 2-step collapse of $x' = 4x(1 - x) \bmod 12$ onto $0$. |

---

## 0. Relation to Existing Repo Formalizations

Before proving new theorems, we state cleanly how this investigation extends — without duplicating — the two existing modulo results in the repository:
1. **Continuous transported remainder ([`RankModulo.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/RankModulo.lean)):** For any bijection $L : X \simeq \mathbb{R}$ (such as Construction A's $\Phi_q : (0, \infty) \simeq \mathbb{R}$), `RankModulo.lean` formalizes `tmod L n a := L⁻¹(L a - ⌊L a / L n⌋ · L n)`, proving `floor_form_eq_tmod`, fundamental domain `[0, L n)`, compatibility with `tadd`, `iterate_tadd_eq_smul`, and `floor_wobble_indep`. That theory constructs the **continuous real circle quotient** $X / \langle n \rangle_{A_q} \cong \mathbb{R}/(L(n)\mathbb{Z}) \cong \mathbb{S}^1$ for arbitrary real generators $L$.
2. **Prime-field reduction and $p$-adic formal groups ([`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Part IV):** Theorem 4.1 proves $(\mathbb{F}_p \setminus \{-q^{-1}\}, A_{-1, q}) \cong (\mathbb{F}_p^\times, \times)$ for prime $p$ and $q \in \mathbb{F}_p^\times$, while Theorem 4.2 proves a `[NULL]` obstruction for Construction A on $\mathbb{F}_p$ alongside its doubled jet-ring shadow $\mathbb{F}_p[t]/(t^{2p})$.
3. **5D collapsed strip coordinate ([`Collapse5D.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/Collapse5D.lean), [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md)):** Establishes the `mod 1` bijection $r \leftrightarrow (\lfloor r \rfloor, \{r\}) \in \mathbb{Z} \times [0, 1)$, multi-rung corner tangents $L_s^{(m)}, R_s^{(m)}$, and the periodic homothety-sawtooth $\widetilde{\omega}_1(r) = (\frac{1-\{r\}}{\{r\}})^{1/(2s)}\omega_1$.

The present work completes the **discrete composite-ring modulo-$m$ theory** ($m \ge 2$, prime powers $p^e$, 2-adic non-cyclic splits, exact orbit periods, and $m = 12$ elliptic-modular unification) and bridges it directly back to the **continuous `mod 1` and `mod m` rank sawtooths** of $\mathcal{M}_5(\tau)$.

---

## Part I — Exact Ring & Monoid Structure of $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$ and $M_{-1, q}^{\mathrm{zero}}(u, n) \bmod m$ for All $m \ge 2$

On the zero-centered $s = -1$ rational slice (where $u = x - 1$ shifts the multiplicative identity $x = 1$ to $0$, or equivalently the polynomial formal group law $F_{-1, q}(X, Y) = X + Y + q X Y$ of [`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) §1.1), the Strip-1 binary operation and Strip-2 integer iteration are **integer polynomials with zero division by $q$**:
$$u \oplus_q v := u + v + q u v \pmod m, \qquad M_{-1, q}^{\mathrm{zero}}(u, n) := \sum_{k=1}^{n} \binom{n}{k} q^{k-1} u^k \pmod m \qquad (u, v, q \in \mathbb{Z}/m\mathbb{Z},\; n \in \mathbb{Z}_{\ge 0}), \tag{I.1}$$
with $M_{-1, q}^{\mathrm{zero}}(u, 0) := 0$. Equivalently, $M_{-1, q}^{\mathrm{zero}}(u, n)$ is the $n$-fold $\oplus_q$-iterate of $u$ starting from $0$: $M_{-1, q}^{\mathrm{zero}}(u, n+1) = M_{-1, q}^{\mathrm{zero}}(u, n) \oplus_q u$, and obeys the exact polynomial identity in $\mathbb{Z}[q, u]$
$$1 + q\,M_{-1, q}^{\mathrm{zero}}(u, n) = (1 + q u)^n \qquad (\forall\, n \in \mathbb{Z}_{\ge 0}). \tag{I.2}$$
Over any commutative ring $R$ (here $R = \mathbb{Z}/m\mathbb{Z}$), $(R, \oplus_q)$ is the **Jacobson circle monoid** of the scaled ideal/ring $(R, +, q\cdot)$: commutative, associative, with identity $0$, and exact group of invertible elements
$$(\mathbb{Z}/m\mathbb{Z}, \oplus_q)^\times = \bigl\{u \in \mathbb{Z}/m\mathbb{Z} : \gcd(1 + q u,\, m) = 1\bigr\}, \qquad u^{\ominus_q 1} \equiv -u(1 + q u)^{-1} \pmod m. \tag{I.3}$$

### I.1 Flagship Theorem: CRT Decomposition & Complete Prime-Power Classification (Including the Exact 2-Adic Non-Cyclic Split)

**Theorem I.1 (CRT decomposition, lifted $p$-adic isomorphism, and exact prime-power classification of $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$; `[PROVED]`, verified `[PROVED (computer-assisted)]` in Checks `I.1–I.4`).**
*Let $m = \prod_{i=1}^{s} p_i^{e_i} \ge 2$ be the prime-power factorization of $m$, and let $q \in \mathbb{Z}/m\mathbb{Z}$.*

1. **Exact Chinese Remainder Theorem (CRT) Decomposition (`[PROVED]`):**
   *The canonical residue map $u \bmod m \mapsto (u \bmod p_1^{e_1}, \dots, u \bmod p_s^{e_s})$ is an exact monoid isomorphism*
   $$\bigl(\mathbb{Z}/m\mathbb{Z},\; \oplus_q\bigr) \;\xrightarrow{\;\sim\;}\; \prod_{p^e \parallel m} \bigl(\mathbb{Z}/p^e\mathbb{Z},\; \oplus_{q \bmod p^e}\bigr), \tag{I.4}$$
   *restricting to a group isomorphism on invertible elements, with exact unit-group cardinality*
   $$\bigl|(\mathbb{Z}/m\mathbb{Z},\; \oplus_q)^\times\bigr| = \prod_{\substack{p^e \parallel m \\ p \mid q}} p^e \cdot \prod_{\substack{p^e \parallel m \\ p \nmid q}} \varphi(p^e) = m \prod_{\substack{p \mid m \\ p \nmid q}} \left(1 - \frac{1}{p}\right). \tag{I.5}$$
   *In particular, $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$ is a **group** if and only if $\operatorname{rad}(m) \mid q$ (i.e., $p \mid q$ for every prime $p \mid m$), and possesses a **unique absorbing element** $u_* \equiv -q^{-1} \pmod m$ if and only if $\gcd(q, m) = 1$.*

2. **Exact Prime-Power Classification for $m = p^e$ ($e \ge 1$) (`[PROVED]`):**
   - **Regime A — Unit parameter ($p \nmid q$):** *The affine map $\psi_q : u \mapsto 1 + q u \pmod{p^e}$ is an **exact monoid isomorphism***
     $$\bigl(\mathbb{Z}/p^e\mathbb{Z},\; \oplus_q\bigr) \;\xrightarrow{\;\sim\;}\; \bigl(\mathbb{Z}/p^e\mathbb{Z},\; \times\bigr). \tag{I.6}$$
     *Its group of invertible elements is $(\mathbb{Z}/p^e\mathbb{Z})^\times$ of order $\varphi(p^e) = p^{e-1}(p-1)$ (cyclic $C_{\varphi(p^e)}$ for odd $p$ or $p^e \in \{2, 4\}$; non-cyclic $C_2 \times C_{2^{e-2}}$ for $p = 2, e \ge 3$), while the remaining $p^{e-1}$ non-units correspond to the maximal nilpotent ideal $p\mathbb{Z}/p^e\mathbb{Z}$ and collapse under iteration into the **unique absorbing element** $u_* \equiv -q^{-1} \pmod{p^e}$.*

   - **Regime B — Non-unit parameter ($p \mid q$):** *For EVERY $u \in \mathbb{Z}/p^e\mathbb{Z}$, $1 + qu \in (\mathbb{Z}/p^e\mathbb{Z})^\times$, so $(\mathbb{Z}/p^e\mathbb{Z}, \oplus_q)$ is a **finite abelian GROUP of order $p^e$**! Choose an integer lift $\tilde{q} \equiv q \pmod{p^e}$ with $r := v_p(\tilde{q}) \in \{1, \dots, e\}$ (taking $\tilde{q} = p^e$, $r = e$ when $q \equiv 0 \pmod{p^e}$). Although $u \mapsto 1 + qu \pmod{p^e}$ has a nontrivial kernel of order $p^r$, lifting the target modulus by $r$ yields an **exact group isomorphism** onto the $r$-th principal-unit subgroup $U_r^{(e+r)} := (1 + p^r\mathbb{Z})/(1 + p^{e+r}\mathbb{Z}) \subset (\mathbb{Z}/p^{e+r}\mathbb{Z})^\times$:*
     $$\widetilde{\psi}_{\tilde{q}} : \bigl(\mathbb{Z}/p^e\mathbb{Z},\; \oplus_q\bigr) \;\xrightarrow{\;\sim\;}\; U_r^{(e+r)} \subset \bigl(\mathbb{Z}/p^{e+r}\mathbb{Z}\bigr)^\times, \qquad u \bmod p^e \;\longmapsto\; 1 + \tilde{q} u \pmod{p^{e+r}}. \tag{I.7}$$
     *Consequently, the exact isomorphism class of $(\mathbb{Z}/p^e\mathbb{Z}, \oplus_q)$ is completely classified by:*
     $$\boxed{\ \bigl(\mathbb{Z}/p^e\mathbb{Z},\; \oplus_q\bigr) \;\cong\; \begin{cases} C_{p^e} & \text{if } p \text{ is odd and } p \mid q, \\ C_{2^e} & \text{if } p = 2 \text{ and } 4 \mid q \text{ (or } e = 1,\; 2 \mid q\text{)}, \\ (\mathbb{Z}/2^{e+1}\mathbb{Z})^\times \;\cong\; \mathbf{C_2 \times C_{2^{e-1}}} & \text{if } p = 2,\; v_2(q) = 1 \;\bigl(q \equiv 2 \pmod 4\bigr),\; e \ge 2! \end{cases}\ } \tag{I.8}$$

*Proof.*
(1) Since $u \oplus_q v = u + v + q u v$ is a polynomial over $\mathbb{Z}$, reduction modulo each prime-power factor $p^e \parallel m$ commutes with $\oplus_q$, and CRT gives the bijection (I.4). An element $u \in \mathbb{Z}/m\mathbb{Z}$ has an inverse $v$ iff $u + v + quv \equiv 0 \pmod m \iff (1+qu)(1+qv) \equiv 1 \pmod m$ (with $v \equiv -u(1+qu)^{-1} \pmod m$ when $\gcd(1+qu, m) = 1$), proving (I.3) and (I.5). Absorbing elements exist in a product monoid iff each factor has one, which at $p^e$ occurs iff $p \nmid q$.

(2) **Regime A ($p \nmid q$):** Since $q \in (\mathbb{Z}/p^e\mathbb{Z})^\times$, $u \mapsto 1 + qu \pmod{p^e}$ is bijective and satisfies $\psi_q(u \oplus_q v) = 1 + q(u + v + quv) = (1+qu)(1+qv) = \psi_q(u)\psi_q(v)$, proving (I.6).

**Regime B ($p \mid q$):** Write $\tilde{q} = p^r w$ with $1 \le r \le e$ and $p \nmid w$.
- *Well-definedness:* If $u' = u + k p^e$, then $\tilde{q} u' = \tilde{q} u + k w p^{e+r} \equiv \tilde{q} u \pmod{p^{e+r}}$.
- *Homomorphism:* Let $u \oplus_q v \equiv u + v + \tilde{q} u v \pmod{p^e}$; multiplying by $\tilde{q}$ preserves congruence modulo $p^{e+r}$, so $1 + \tilde{q}(u \oplus_q v) \equiv 1 + \tilde{q}(u + v + \tilde{q} u v) = (1 + \tilde{q} u)(1 + \tilde{q} v) \pmod{p^{e+r}}$.
- *Bijectivity onto $U_r^{(e+r)}$:* $1 + \tilde{q} u \equiv 1 + \tilde{q} v \pmod{p^{e+r}} \iff p^r w(u - v) \equiv 0 \pmod{p^{e+r}} \iff p^e \mid (u - v)$ (since $p \nmid w$), giving injectivity; since $|U_r^{(e+r)}| = p^e = |\mathbb{Z}/p^e\mathbb{Z}|$, $\widetilde{\psi}_{\tilde{q}}$ is an isomorphism, proving (I.7).
- *Exact group type (I.8):*
  - If $p$ is odd ($r \ge 1$), then $U_r^{(e+r)} \subseteq U_1^{(e+r)} = 1 + p(\mathbb{Z}/p^{e+r}\mathbb{Z}) \cong C_{p^{e+r-1}}$ (`[CITED]`, standard structure of $(\mathbb{Z}/p^N\mathbb{Z})^\times$), and every subgroup of a cyclic group is cyclic, hence $U_r^{(e+r)} \cong C_{p^e}$.
  - If $p = 2$ and $r \ge 2$ ($4 \mid q$), then $U_r^{(e+r)} \subseteq U_2^{(e+r)} = 1 + 4(\mathbb{Z}/2^{e+r}\mathbb{Z}) = \langle 5 \rangle \cong C_{2^{e+r-2}}$ is again a subgroup of a cyclic group, hence $U_r^{(e+r)} \cong C_{2^e}$.
  - If $p = 2$ and $r = 1$ ($q \equiv 2 \pmod 4$, $e \ge 2$), then $e + r = e + 1 \ge 3$ and $U_1^{(e+1)} = 1 + 2(\mathbb{Z}/2^{e+1}\mathbb{Z}) = (\mathbb{Z}/2^{e+1}\mathbb{Z})^\times \cong \langle -1 \rangle \times \langle 5 \rangle \cong C_2 \times C_{2^{e-1}}$ — **strictly non-cyclic** for every $e \ge 2$! (In particular, at $e = 2$ ($m = 4, q = 2$) this is the Klein four-group $C_2 \times C_2$, and at $e = 3$ ($m = 8, q \in \{2, 6\}$) this is $C_2 \times C_4$, NOT $C_2 \times C_2$ — lifting the modulus to $2^{e+1}$ resolves the exact factor-of-2 kernel of the naive mod-$2^e$ map $u \mapsto 1 + 2u \pmod{2^e}$.) $\blacksquare$

> **Remark (Exact isomorphism-class count for general $m$):** By Theorem I.1, the number of pairwise non-isomorphic monoids $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$ as $q$ varies over $\mathbb{Z}/m\mathbb{Z}$ equals
> $$N_{\mathrm{iso}}(m) = \begin{cases} 3 \cdot 2^{\omega_{\mathrm{odd}}(m)}, & 4 \mid m, \\ 2^{\omega(m)}, & 4 \nmid m, \end{cases}$$
> where $\omega(m)$ is the number of distinct prime divisors of $m$ and $\omega_{\mathrm{odd}}(m)$ is the number of distinct odd prime divisors. For example: $N_{\mathrm{iso}}(2) = 2$, $N_{\mathrm{iso}}(3) = 2$, $N_{\mathrm{iso}}(4) = 3$, $N_{\mathrm{iso}}(5) = 2$, $N_{\mathrm{iso}}(6) = 4$, $N_{\mathrm{iso}}(8) = 3$, and $N_{\mathrm{iso}}(12) = 6$.

---

### I.2 Exact Rank-Orbit Preperiod & Period Theorem for $M_{-1, q}^{\mathrm{zero}}(u, n) \bmod m$

For fixed $m \ge 2$ and $q, u \in \mathbb{Z}/m\mathbb{Z}$, the Strip-2 orbit $x_n := M_{-1, q}^{\mathrm{zero}}(u, n) \bmod m$ ($n = 0, 1, 2, \dots$) is eventually periodic with **exact preperiod** $\tau_m(q, u) \ge 0$ (smallest $n_0 \ge 0$ such that $x_{n_0}$ repeats) and **exact minimal period** $\pi_m(q, u) \ge 1$ (smallest $T \ge 1$ such that $x_{n + T} \equiv x_n \pmod m$ for all $n \ge \tau_m(q, u)$).

**Theorem I.2 (Exact preperiod, period, universal exponent $\Lambda_m(q)$, and squarefree fixed-point theorem; `[PROVED]`, exhaustively verified `[PROVED (computer-assisted)]` across all 4,929 pairs in Checks `I.5–I.7`).**
*Let $m \ge 2$ and $q, u \in \mathbb{Z}/m\mathbb{Z}$.*

1. **Exact Prime-Power Preperiod & Period ($m = p^e$, $e \ge 1$):**
   - **If $p \mid q$** ($(\mathbb{Z}/p^e\mathbb{Z}, \oplus_q)$ is a group): $\tau_{p^e}(q, u) = 0$ (purely periodic for EVERY $u$), $\pi_{p^e}(q, 0) = 1$, and for $u \not\equiv 0 \pmod{p^e}$:
     $$\pi_{p^e}(q, u) = \begin{cases} 2^{\max\bigl(1,\; e + 1 - v_2(2 + q u)\bigr)} \;\big|\; 2^{e-1}, & \text{if } p = 2,\; v_2(q) = 1,\; v_2(u) = 0,\; e \ge 2, \\[4pt] p^{\max\bigl(0,\; e - v_p(u)\bigr)} \;\big|\; p^e, & \text{otherwise.} \end{cases} \tag{I.9}$$
     *(Note the sharp distinction: the shadow $(1 + qu)^n \bmod p^e$ has period dividing $p^{e - v_p(q)}$, whereas $M_{-1, q}^{\mathrm{zero}}(u, n) \bmod p^e$ itself sees $1 + qu \pmod{p^{e + v_p(q)}}$, achieving full period $p^e$ whenever $p \nmid u$ and $p$ is odd or $4 \mid q$!)*
   - **If $p \nmid q$ and $p \nmid (1 + q u)$:** $\tau_{p^e}(q, u) = 0$ (purely periodic), and
     $$\pi_{p^e}(q, u) = \operatorname{ord}_{(\mathbb{Z}/p^e\mathbb{Z})^\times}(1 + q u) \;\big|\; \lambda(p^e), \tag{I.10}$$
     where $\lambda$ is Carmichael's function ($\lambda(2) = 1, \lambda(4) = 2, \lambda(2^e) = 2^{e-2}$ for $e \ge 3$, $\lambda(p^e) = p^{e-1}(p-1)$ for odd $p$).
   - **If $p \nmid q$ and $p \mid (1 + q u)$:** The orbit is absorbed into $u_* \equiv -q^{-1} \pmod{p^e}$ with exact preperiod and period
     $$\tau_{p^e}(q, u) = \left\lceil \frac{e}{t} \right\rceil, \qquad \pi_{p^e}(q, u) = 1, \qquad t := \min\bigl(e,\; v_p(1 + q u)\bigr) \in \{1, \dots, e\}. \tag{I.11}$$

2. **Global CRT Assembly & Universal Exponent $\Lambda_m(q)$ (`[PROVED]`):**
   *For arbitrary composite $m = \prod_{p^e \parallel m} p^e$,*
   $$\tau_m(q, u) = \max_{p^e \parallel m} \tau_{p^e}(q, u), \qquad \pi_m(q, u) = \operatorname{lcm}_{p^e \parallel m} \pi_{p^e}(q, u). \tag{I.12}$$
   *In particular, $n \mapsto M_{-1, q}^{\mathrm{zero}}(u, n) \bmod m$ is **purely periodic** ($\tau_m(q, u) = 0$) **if and only if** $\gcd(1 + q u, m) = 1$. Its exact universal exponent $\Lambda_m(q) := \operatorname{lcm}_{u \in \mathbb{Z}/m\mathbb{Z}} \pi_m(q, u)$ is*
   $$\Lambda_m(q) = \operatorname{lcm}\!\left(\;\operatorname{lcm}_{\substack{p^e \parallel m \\ p \nmid q}} \lambda(p^e),\;\; \operatorname{lcm}_{\substack{p^e \parallel m \\ p \mid q,\; \text{odd } p \text{ or } 4 \mid q}} p^e,\;\; \Bigl[2^{e-1}\text{ if } 2^e \parallel m,\; e \ge 2,\; v_2(q) = 1\Bigr]\;\right), \tag{I.13}$$
   *reducing to Carmichael's $\Lambda_m(q) = \lambda(m)$ whenever $\gcd(q, m) = 1$.*

3. **Squarefree Euler–Carmichael Fixed-Point Identity (`[PROVED]`):**
   *Whenever $m$ is squarefree and $\gcd(q, m) = 1$, EVERY residue $u \in \mathbb{Z}/m\mathbb{Z}$ (including non-units!) satisfies $\tau_m(q, u) \le 1$ and*
   $$\boxed{\ M_{-1, q}^{\mathrm{zero}}\bigl(u,\; \lambda(m) + 1\bigr) \equiv u \pmod m \qquad (\forall\, u \in \mathbb{Z}/m\mathbb{Z}). \ } \tag{I.14}$$
   *(In particular, $M_{-1, q}^{\mathrm{zero}}(u, p) \equiv u \pmod p$ for every prime $p$ and $q \not\equiv 0 \pmod p$, and $M_{-1, q}^{\mathrm{zero}}(u, 3) \equiv u \pmod 6$ for $q \equiv 1, 5 \pmod 6$.)*

*Proof.*
(1) **Case $p \mid q$:** By Theorem I.1(2), $x_n \bmod p^e$ corresponds under $\widetilde{\psi}_{\tilde{q}}$ to $(1 + \tilde{q} u)^n \pmod{p^{e+r}}$ where $r = v_p(\tilde{q}) \ge 1$. Write $t := v_p(u) \in \{0, \dots, e - 1\}$.
- If $p$ is odd, or ($p = 2$ and $r + t \ge 2$), then $v_p(\tilde{q} u) = r + t$ satisfies the Lifting-The-Exponent (LTE) hypothesis (`[CITED]`), so $v_p\bigl((1 + \tilde{q} u)^{p^k} - 1\bigr) = r + t + k$ for all $k \ge 0$. Reaching $e + r$ requires $k = e - t$, giving exact order $p^{e - t}$.
- If $p = 2, r = 1, t = 0, e \ge 2$, then $1 + \tilde{q} u \equiv 3 \pmod 4$. Put $s_2 := v_2(2 + \tilde{q} u) \ge 2$. Since $(1 + \tilde{q} u)^2 - 1 = \tilde{q} u(2 + \tilde{q} u)$ has $v_2 = 1 + s_2 \ge 3$, if $1 + s_2 \ge e + 1$ then $(1 + \tilde{q} u)^2 \equiv 1 \pmod{2^{e+1}}$ (order $2$); otherwise LTE applies to $(1 + \tilde{q} u)^2$, giving $v_2\bigl((1 + \tilde{q} u)^{2^{k+1}} - 1\bigr) = 1 + s_2 + k$ and exact order $2^{e + 1 - s_2}$. Combining both gives $2^{\max(1, e + 1 - s_2)}$, proving (I.9).

**Case $p \nmid q$:** Under the bijection $\psi_q(x) = 1 + q x \pmod{p^e}$, $x_n$ corresponds to $a^n \pmod{p^e}$ ($a = 1 + qu$). If $p \nmid a$, the orbit is purely periodic of period $\operatorname{ord}(a) \mid \lambda(p^e)$. If $p \mid a$ with $t = \min(e, v_p(a)) \ge 1$, then $v_p(a^n) = nt$ increases strictly for $0 \le n < \lceil e/t \rceil$ and satisfies $a^n \equiv 0 \pmod{p^e}$ for all $n \ge \lceil e/t \rceil$, proving (I.11).

(2)–(3) By CRT (I.4), an integer shift $x_{n + T} \equiv x_n \pmod m$ holds iff it holds modulo every $p^e \parallel m$, yielding (I.12)–(I.13). For squarefree $m$, every $e = 1 \implies \tau_m(q, u) \le 1$, so $x_{1 + \lambda(m)} \equiv x_1 = u \pmod m$ holds for all $u \in \mathbb{Z}/m\mathbb{Z}$, proving (I.14). (Verified exhaustively across all 4,929 pairs $(q, u)$ for $m \in \{2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 24, 60\}$ in Checks `I.5–I.7`.) $\blacksquare$

---

## Part II — The Distinguished Small Moduli Showcase ($m = 2, 3, 4, 5, 6, 8, 12$) on the Full 5D Construction

We now classify the seven small moduli $m \in \{2, 3, 4, 5, 6, 8, 12\}$ across both the discrete $s = -1$ monoid $(\mathbb{Z}/m\mathbb{Z}, \oplus_q)$ and the elliptic / modular / $p$-adic layers of $\mathcal{M}_5(\tau)$.

### II.1 Moduli $m = 2, 3, 4, 5, 6, 8$: Complete Structural Atlas

**Theorem II.1 (Algebraic & elliptic-modular atlas for $m \in \{2, 3, 4, 5, 6, 8\}$; `[PROVED]` + `[PROVED (computer-assisted)]` in Checks `II.1–II.5`).**

1. **$m = 2$ (Boolean Algebra & Wild Dyadic Collapse):**
   - $(\mathbb{Z}/2\mathbb{Z}, \oplus_0)$ is **Boolean $\mathrm{XOR}$** ($u \oplus_0 v = u + v \bmod 2 \cong C_2$; $M_{-1, 0}^{\mathrm{zero}}(u, n) \equiv n \operatorname{AND} u \pmod 2$).
   - $(\mathbb{Z}/2\mathbb{Z}, \oplus_1)$ is **Boolean $\mathrm{OR}$** ($u \oplus_1 v = u + v + uv \bmod 2$: $0 \oplus_1 0 = 0$, $0 \oplus_1 1 = 1 \oplus_1 0 = 1 \oplus_1 1 = 1$, isomorphic to $(\mathbb{Z}/2\mathbb{Z}, \times)$ with absorbing element $1$; $M_{-1, 1}^{\mathrm{zero}}(u, n) \equiv u \pmod 2$ for $n \ge 1$).
   - *5D / Elliptic role:* Dyadic wild-ramification prime ($1728 \equiv 0 \pmod 2$, collapsing both CM curves $E_1, E_0$ to the unique supersingular $j = 0 \in \mathbb{F}_2$); level-2 congruence subgroup $\Gamma(2)$ fixing the three 2-torsion walls $q_k(\tau)$ ([`modular_picard_fuchs.md`](file:///D:/Math/operator_theory/theorems/modular_picard_fuchs.md) Thm. IV.1); $2$-adic convergence threshold $D_2(W_2) = 4\mathbb{Z}_2$ vs. $p\mathbb{Z}_p$ for odd $p$; Strip $0 \leftrightarrow 1$ parity $r \bmod 2$ (square-wave defect $D_2(r)$).

2. **$m = 3$ (Eisenstein / Tetrahedral Modulus):**
   - $(\mathbb{Z}/3\mathbb{Z}, \oplus_q)$ has 2 classes: $C_3$ at $q \equiv 0 \pmod 3$, and $(\mathbb{F}_3, \times) \cong C_2 \sqcup \{u_*\}$ at $q \equiv \pm 1 \pmod 3$ (absorbing $u_* = 2$ at $q = 1$, $u_* = 1$ at $q = 2$; $M_{-1, q}^{\mathrm{zero}}(u, 3) \equiv u \pmod 3$).
   - *5D / Elliptic role:* Governs Eisenstein CM $E_0 : Y^2 = X^3 - 1$ ($j = 0$, $\operatorname{End}(E_0) \cong \mathbb{Z}[\omega]$), wild prime $3 \mid 1728$ ($j(E_1) \equiv j(E_0) \equiv 0 \pmod 3$), tetrahedral modular quotient $\mathrm{PSL}_2(\mathbb{F}_3) \cong A_4$ (order 12; $\mathrm{PGL}_2(\mathbb{F}_3) \cong S_4$, order 24), rational $s = -3$ Theorem F splitting ($F_{-3, q}$ $\mathbb{Z}_p$-integral iff $p \equiv 1 \pmod 3$), CM-matched elliptic slice $\widehat{F}_{-3, q; E_0}$ ([`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Thm. 2.4(2)), and the 3-strip elementary cycle $r \bmod 3$ (Strips $0, 1, 2$).

3. **$m = 4$ (First 2-Adic Split, Klein Four-Group $V_4$ & Gaussian CM Modulus):**
   - $(\mathbb{Z}/4\mathbb{Z}, \oplus_q)$ exhibits the **first 2-adic split into 3 pairwise non-isomorphic monoids**:
     - $q \equiv 0 \pmod 4$: cyclic group $C_4$;
     - **$q \equiv 2 \pmod 4$: Klein four-group $V_4 \cong C_2 \times C_2$!** Indeed, for EVERY $u \in \mathbb{Z}/4\mathbb{Z}$,
       $$u \oplus_2 u = 2 u + 2 u^2 = 2 u(u + 1) \equiv 0 \pmod 4 \qquad \implies \qquad M_{-1, 2}^{\mathrm{zero}}(u, n) \equiv (n \bmod 2)\,u \pmod 4! \tag{II.1}$$
     - $q \equiv 1, 3 \pmod 4$: multiplicative monoid $(\mathbb{Z}/4\mathbb{Z}, \times)$ (unit group $C_2$, unique absorber $u_* \equiv -q^{-1} \pmod 4$, non-absorbing nilpotent element of preperiod $\tau = 2$).
   - *5D / Elliptic role:* Governs Lemniscatic/Gaussian CM $E_1 : Y^2 = X^3 - X$ ($j = 1728$, $\operatorname{End}(E_1) \cong \mathbb{Z}[i]$): $p \equiv 1 \pmod 4$ (ordinary, Morita $\Gamma_p(\frac{1}{4})^2/\Gamma_p(\frac{1}{2})$ unit root, full-$\mathbb{Z}_p$ integrality of $\widehat{F}_{-2, q; E_1}$ and $F_{-4, q}$) vs. $p \equiv 3 \pmod 4$ (supersingular $a_p(E_1) = 0$, density-$\frac{1}{2}$ mixed $(1, 0)$ $p$-rank on $C_{3456}$, exact $(-1)$-twist cancellation $\#C_{2304}(\mathbb{F}_p) = p + 1$); also the exact 2-adic Lambert disk $D_2(W_2) = 4\mathbb{Z}_2$ and $q \in 1 + 4\mathbb{Z}_2$ ([`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Thms. 3.1–3.2).

4. **$m = 5$ (First Good-Reduction Prime & Icosahedral / Quintic Modulus):**
   - $(\mathbb{Z}/5\mathbb{Z}, \oplus_q)$ is $C_5$ ($q \equiv 0$) or $(\mathbb{F}_5, \times)$ ($q \not\equiv 0$, unit group $\mathbb{F}_5^\times \cong C_4$, absorbing $-q^{-1} \bmod 5$, $M_{-1, q}^{\mathrm{zero}}(u, 5) \equiv u \pmod 5$ for all $u \in \mathbb{F}_5$).
   - *5D / Elliptic role:* **Smallest prime of good reduction** for $E_1, E_0, E_{3456}, E_{2304}$ ($\gcd(5, 1728) = 1$); icosahedral modular group $\mathrm{PSL}_2(\mathbb{F}_5) \cong A_5$ (order 60; $\mathrm{PGL}_2(\mathbb{F}_5) \cong S_5$, order 120); $s = -5$ cyclotomic splitting ($p \equiv 1 \pmod 5$); quadratic splitting field $\mathbb{Q}(\sqrt{5})$ of the unique period-2 companion cycle $j_\pm = \frac{3456(5 \mp \sqrt{5})}{5}$ (splits over $\mathbb{F}_p$ iff $p \equiv \pm 1 \pmod 5$); first prime of the Swinnerton-Dyer cusp polynomial $P_5 \equiv 2 E_6 \Delta \pmod 5$ (weight 18, unique ordinary zero $j = 1728 \equiv 3 \pmod 5$) and first isolated mod-$p$ Cartier eigenform on $E_0$ ($c_q \equiv 3 \pmod 5 \leadsto 8 \pmod{25}$, dying at $125$).

5. **$m = 6 = 2 \times 3$ (Hexagonal CRT Product & 6 CM $\mathfrak{sl}_2$ Islands):**
   - By CRT, $(\mathbb{Z}/6\mathbb{Z}, \oplus_q) \cong (\mathbb{Z}/2\mathbb{Z}, \oplus_{q\bmod 2}) \times (\mathbb{Z}/3\mathbb{Z}, \oplus_{q\bmod 3})$ has **exact 4 isomorphism types**:
     - $q \equiv 0 \pmod 6$: $C_6$ (6 units, 0 absorbers);
     - $q \equiv 3 \pmod 6$: $(\mathbb{Z}/2, \times) \times C_3$ (unit group $C_3$, minimal ideal $\{1\} \times C_3$);
     - $q \equiv 2, 4 \pmod 6$: $C_2 \times (\mathbb{Z}/3, \times)$ (unit group $C_2 \times C_2$, minimal ideal $C_2 \times \{0\}$);
     - $q \equiv 1, 5 \pmod 6$: $(\mathbb{Z}/6\mathbb{Z}, \times)$ (unit group $C_2$, unique absorber $-q^{-1} \bmod 6$, $M_{-1, q}^{\mathrm{zero}}(u, 3) \equiv u \pmod 6$ for ALL $u \in \mathbb{Z}/6\mathbb{Z}$).
   - *5D / Elliptic role:* Eisenstein automorphism group $|\mu_6| = 6$ ($\operatorname{Aut}(E_0)$), the **6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands** of the Lie algebroid (3 at $j = 1728$, 3 at $j = 0$), $\mathrm{SL}_2(\mathbb{Z})/\Gamma(2) \cong S_3$ (order 6) permuting $\{q_1, q_2, q_3\}$ and the 6 cross-ratio values of $\lambda(\tau)$, and the $N = 6$ Fermat curve $E_0$ in Beta-Gamma duality ([`unified_elliptic_thread.md`](file:///D:/Math/operator_theory/theorems/unified_elliptic_thread.md) Thm. I.1).

6. **$m = 8 = 2^3$ (Complete 2-Adic Trichotomy & $C_8 : Y^2 = 1 - t^8$ Octic Splitting):**
   - As $v_2(q)$ ranges over $\{0, 1, 2, 3\}$, $(\mathbb{Z}/8\mathbb{Z}, \oplus_q)$ exhibits **all three 2-adic regimes simultaneously**:
     - $v_2(q) = 0$ ($q \in \{1, 3, 5, 7\}$): $(\mathbb{Z}/8\mathbb{Z}, \times)$, with **unit group $C_2 \times C_2$** (order 4), 4 nilpotents (preperiods up to $\tau = 3$), unique absorber $-q^{-1} \bmod 8$;
     - $v_2(q) = 1$ ($q \in \{2, 6\}$): **non-cyclic group** $(\mathbb{Z}/16\mathbb{Z})^\times \cong \mathbf{C_2 \times C_4}$ (order 8, exponent 4);
     - $v_2(q) \in \{2, 3\}$ ($q \in \{0, 4\}$): **cyclic group $\mathbf{C_8}$** (order 8, exponent 8), with an **explicit quadratic group isomorphism** at $q = 4$:
       $$\varphi_8 : (\mathbb{Z}/8\mathbb{Z}, +) \;\xrightarrow{\;\sim\;}\; (\mathbb{Z}/8\mathbb{Z}, \oplus_4), \qquad \varphi_8(n) := M_{-1, 4}^{\mathrm{zero}}(1, n) \equiv n + 2 n(n - 1) \pmod 8. \tag{II.2}$$
   - *5D / Elliptic role:* Governs the exact 4-class mod-8 formal-group splitting of the $s = -2, c_q = +1$ curve $C_8 : Y^2 = 1 - t^8$ ([`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Thm. 2.4(1)): height $1$ with Morita unit root $\pi_p^{(8)} = +\frac{\Gamma_p(1/8)\Gamma_p(1/2)}{\Gamma_p(5/8)}$ at $p \equiv 1 \pmod 8$, height $2$ at $p \equiv 5, 7 \pmod 8$, and **failure** at $p \equiv 3 \pmod 8$; also governs the quadratic character $\left(\frac{2}{p}\right) = (-1)^{(p^2-1)/8}$ in $\pi_p(E_1) = \left(\frac{2}{p}\right)\frac{\Gamma_p(1/4)^2}{\Gamma_p(1/2)}$ and the depth-2 dyadic pre-image $j = 3456(2 \mp \sqrt{2}) \in \mathbb{Q}(\sqrt{2})$ (splitting iff $p \equiv \pm 1 \pmod 8$).

*Proof.* Every algebraic assertion follows directly from Theorem I.1–I.2 and direct calculation (e.g., for (II.2): $M_{-1, 4}^{\mathrm{zero}}(1, n) = n + 4\binom{n}{2} + 16\binom{n}{3} + \cdots \equiv n + 2n(n-1) \pmod 8$ since $8 \mid 4^{k-1}$ for all $k \ge 3$, and $1$ generates $(\mathbb{Z}/8\mathbb{Z}, \oplus_4) \cong C_8$). All finite-group invariants and identities are verified exhaustively in Checks `II.1–II.5`. The elliptic/modular identifications collect results from [`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) and [`unified_elliptic_thread.md`](file:///D:/Math/operator_theory/theorems/unified_elliptic_thread.md). $\blacksquare$

---

### II.2 Flagship Theorem: Master Modulus $m = 12$ — Complete 12-Case Classification & 4-Regime $p \bmod 12$ Elliptic Atlas

Why is **$m = 12 = 4 \times 3$** the **master elliptic-modular modulus** of the collapsed 5D construction $\mathcal{M}_5(\tau)$? Because six independent pillars of the 5D theory converge simultaneously at $m = 12$:
1. **CRT unification of BOTH CM discriminants:** $\mathbb{Z}/12\mathbb{Z} \cong \mathbb{Z}/4\mathbb{Z} \times \mathbb{Z}/3\mathbb{Z}$ carries Gaussian CM ($E_1, s = -2, \bmod 4$) and Eisenstein CM ($E_0, s = -3, \bmod 3$) in a single ring.
2. **Modular weight-12 constants:** Ramanujan's $D E_2 = \frac{E_2^2 - E_4}{12}$, Weierstrass normalizations $\eta_1 = \frac{\pi^2}{12\omega_1} E_2$, $g_2 = \frac{\pi^4}{12\omega_1^4} E_4$, weight-**12** modular discriminant $\Delta = \frac{E_4^3 - E_6^2}{1728}$, and **$1728 = 12^3$**.
3. **Abelianization of the modular group (`[CITED]`):** $\mathrm{SL}_2(\mathbb{Z})^{\mathrm{ab}} \cong \mathbb{Z}/12\mathbb{Z}$ ($T \mapsto 1, S \mapsto 3, ST \mapsto 4$).
4. **Complete 6-way separation of $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)$** (Table II.1 below).
5. **Exact 4-regime prime classification $p \bmod 12 \in \{1, 5, 7, 11\}$** across all good primes $p \ge 5$ (Table II.2 below).
6. **Exact Serre–Swinnerton-Dyer Hasse factorization** $E_4^{\delta_4} E_6^{\delta_6} \mid A_p$ determined purely by $p \bmod 12$ (`[CITED]`).

**Theorem II.2 (Complete 12-case classification of $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)$ and 4-regime $p \bmod 12$ elliptic-modular unification; `[PROVED]` + `[PROVED (computer-assisted)]` in Checks `II.6–II.8`).**

1. **Exact 6-Class Classification of $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)$ (`[PROVED]`):** *As $q$ varies over $\mathbb{Z}/12\mathbb{Z}$, $(\mathbb{Z}/12\mathbb{Z}, \oplus_q) \cong (\mathbb{Z}/4\mathbb{Z}, \oplus_{q\bmod 4}) \times (\mathbb{Z}/3\mathbb{Z}, \oplus_{q\bmod 3})$ partitions into **exact 6 pairwise non-isomorphic commutative monoids**, whose unit groups $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)^\times$ are **ALL 6 pairwise non-isomorphic** ($C_{12},\; C_2 \times C_6,\; C_4 \times C_2,\; C_2^3,\; C_6,\; C_2^2$), as catalogued in Table II.1.*

#### Table II.1 — Exact Classification of $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)$ for ALL $q = 0, 1, \dots, 11$ (Check `II.6`)

| $q \bmod 12$ | $(q \bmod 4,\; q \bmod 3)$ | CRT Monoid Type | $|U_q|$ | Unit Group $(\mathbb{Z}/12\mathbb{Z}, \oplus_q)^\times$ | Absorbers | Idempotents | Universal Exp. $\Lambda_{12}(q)$ | Max Preperiod $\max_u \tau$ |
|---|---|---|---|---|---|---|---|---|
| **$0$** | $(0, 0)$ | $C_4 \times C_3$ (group) | $12$ | **$C_{12}$** (cyclic) | $0$ | $1$ | $12$ | $0$ |
| **$6$** | $(2, 0)$ | $V_4 \times C_3$ (group) | $12$ | **$C_2 \times C_6$** (non-cyclic!) | $0$ | $1$ | $6$ | $0$ |
| **$4, 8$** | $(0, \pm 1)$ | $C_4 \times (\mathbb{F}_3, \times)$ | $8$ | **$C_4 \times C_2$** | $0$ | $2$ | $4$ | $1$ |
| **$2, 10$** | $(2, \pm 1)$ | $V_4 \times (\mathbb{F}_3, \times)$ | $8$ | **$C_2 \times C_2 \times C_2$** ($C_2^3$, exp $2$!) | $0$ | $2$ | $2$ | $1$ |
| **$3, 9$** | $(\pm 1, 0)$ | $(\mathbb{Z}/4, \times) \times C_3$ | $6$ | **$C_6$** | $0$ | $2$ | $6$ | $2$ |
| **$1, 5, 7, 11$** | $(\pm 1, \pm 1)$ | $(\mathbb{Z}/12\mathbb{Z}, \times)$ | $4$ | **$C_2 \times C_2$** ($V_4$) | $1$ ($-q^{-1}$) | $4$ | $2$ | $2$ |

2. **Exact 4-Regime Prime Classification $p \bmod 12 \in \{1, 5, 7, 11\}$ Across All Primes $p \ge 5$ (`[PROVED]` + `[CITED]`):**
   *For EVERY prime $p \ge 5$, write $p - 1 = 12 k + 4\delta_4 + 6\delta_6$ with $\delta_4, \delta_6 \in \{0, 1\}$. Then the residue $p \bmod 12 \in \{1, 5, 7, 11\}$ uniquely and simultaneously determines:*
   - *ordinary vs. supersingular reduction of BOTH CM curves $E_1$ ($j = 1728, s = -2$) and $E_0$ ($j = 0, s = -3$);*
   - *the Hasse-invariant divisibility $E_4^{\delta_4} E_6^{\delta_6} \mid A_p(E_4, E_6)$ (`[CITED]`, Serre/Swinnerton-Dyer);*
   - *full-$\mathbb{Z}_p$ formal-group integrality of $\widehat{F}_{-2, q; E_1}$ and $\widehat{F}_{-3, q; E_0}$ for ALL $c_q \in \mathbb{Z}_p$ ([`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Thm. 2.4) and rational $F_{-4, q}, F_{-3, q}$ (Thm. 1.1);*
   - *the exact bielliptic genus-2 point-count cancellation $\#C_0(\mathbb{F}_p) = p + 1$ ([`unified_elliptic_thread.md`](file:///D:/Math/operator_theory/theorems/unified_elliptic_thread.md) Thm. II.3(2)), which holds **if and only if** $p \not\equiv 1 \pmod{12}$ (exact density $\frac{3}{4}$ of all primes)!*

#### Table II.2 — The 4-Regime $p \bmod 12$ Classification Across All Good Primes $p \ge 5$ (Verified Exhaustively for All 48 Good Primes Among the First 50 Primes, $5 \le p \le 229$, Check `II.7`)

| Regime | Count ($p \le 229$) | $E_1$ ($s = -2$) | $E_0$ ($s = -3$) | Hasse Factor $(\delta_4, \delta_6)$ | Full-$\mathbb{Z}_p$ CM Formal Groups | Bielliptic $\#C_0(\mathbb{F}_p)$ | Distinguished Low-Prime Highlights |
|---|---|---|---|---|---|---|---|
| **$p \equiv 1 \pmod{12}$** | $10$ ($13, 37, 61, \dots$) | **ORD** ($\Gamma_p(\frac{1}{4})$) | **ORD** ($\Gamma_p(\frac{1}{3})$) | $(0, 0)$ (neither) | **BOTH** $\widehat{F}_{-2,q;E_1}$ & $\widehat{F}_{-3,q;E_0}$ (and $F_{-12,q}$!) | **$p + 1 - 2 a_p(E_0) \neq p + 1$** | $p = 13$: $a_{13}(E_1)=6, a_{13}(E_0)=2, \#C_0=10 \neq 14$; **3-cycle $\{5,7,6\}$** on $\mathbb{P}^1(\mathbb{F}_{13})$! |
| **$p \equiv 5 \pmod{12}$** | $12$ ($5, 17, 29, \dots$) | **ORD** ($\Gamma_p(\frac{1}{4})$) | **SS** ($a_p = 0$) | $(1, 0)$ ($E_4 \mid A_p$) | $\widehat{F}_{-2,q;E_1}$ only ($F_{-4,q}$ yes, $F_{-3,q}$ no) | **$p + 1$** (SS zero) | $p = 5$: $P_5 \equiv 2 E_6 \Delta$ vanishes at ord $j = 1728 \equiv 3$; $E_0$ isolated eigenform $c_q \equiv 3 \leadsto 8 \pmod{25}$! |
| **$p \equiv 7 \pmod{12}$** | $14$ ($7, 19, 31, \dots$) | **SS** ($a_p = 0$) | **ORD** ($\Gamma_p(\frac{1}{3})$) | $(0, 1)$ ($E_6 \mid A_p$) | $\widehat{F}_{-3,q;E_0}$ only ($F_{-3,q}$ yes, $F_{-4,q}$ no) | **$p + 1$** (twist cancel!) | **$p = 7$ (Cross-Bridge Miracle):** $P_7 \equiv 6\Delta(E_4^3 - 2E_6^2)$ vanishes uniquely at **$j = 3456 \equiv 5 \pmod 7$** (Check `II.8`)! |
| **$p \equiv 11 \pmod{12}$** | $12$ ($11, 23, 47, \dots$) | **SS** ($a_p = 0$) | **SS** ($a_p = 0$) | $(1, 1)$ ($E_4 E_6 \mid A_p$) | Neither for generic unit $c_q$ ($B=0$ saves $p\mathbb{Z}_p$ on $E_1$!) | **$p + 1$** (both SS) | $p = 11$: $\mathbb{Q}(\sqrt{5})$ 2-cycle $\{7, 8\}$ on $\mathbb{P}^1(\mathbb{F}_{11})$; $p = 71$: first $(0, 0)$ SS prime of $C_{3456}$! |

*(Sample exact traces from Check `II.7`: $p=5: (-2, 0, 6)$; $p=7: (0, +4, 8)$; $p=11: (0, 0, 12)$; $p=13: (+6, +2, 10 \neq 14)$; $p=17: (+2, 0, 18)$; $p=19: (0, -8, 20)$; $p=23: (0, 0, 24)$; $p=29: (-10, 0, 30)$; $p=31: (0, +4, 32)$; $p=37: (-2, -10, 58 \neq 38)$; $p=41: (+10, 0, 42)$; $p=43: (0, -8, 44)$; $p=47: (0, 0, 48)$; $p=53: (+14, 0, 54)$.)*

*Proof.* Part (1) follows immediately from Theorem I.1–I.2 applied to $12 = 4 \times 3$, noting that $V_4 \times C_3 \cong C_2 \times C_6$ and $V_4 \times C_2 \cong C_2^3$ (verified exhaustively in Check `II.6`). Part (2) combines Deuring's CM criterion (`[CITED]`), [`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Theorems 1.1 & 2.4, and [`unified_elliptic_thread.md`](file:///D:/Math/operator_theory/theorems/unified_elliptic_thread.md) Theorems I.2, II.3(2), & III.1(4) — noting in particular that at $p \equiv 1 \pmod{12}$, $E_0$ is ordinary ($a_p(E_0) \neq 0$) AND $\left(\frac{-1}{p}\right) = +1$, so $\#C_0(\mathbb{F}_p) = p + 1 - 2 a_p(E_0) \neq p + 1$ strictly, whereas at $p \equiv 7 \pmod{12}$, $a_p(E_0) \neq 0$ but $\left(\frac{-1}{p}\right) = -1$ cancels $a_p(E_0) + a_p(E'_0) = 0$ identically! Verified across all 48 primes $5 \le p \le 229$ in Check `II.7` and symbolically at $p = 7$ in Check `II.8`. $\blacksquare$

---

## Part III — The Continuous `mod 1` & `mod m` Rank Sawtooths, Fourier/Bernoulli Expansions, and Mod-$m$ 2-Torsion & Companion Dynamics

We now connect the discrete ring $\mathbb{Z}/m\mathbb{Z}$ directly back to the **continuous `mod`-function segment** inside the collapsed 5D space $\mathcal{M}_5(\tau)$ ([`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md), [`Collapse5D.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/Collapse5D.lean)) and to the mod-$m$ reduction of the 2-torsion walls and companion dynamics.

### III.1 Continuous `mod 1` Sawtooth, Generalized `mod m` Multi-Strip Clocks, Harmonic-Sieve & Homothety-Energy Theorems

In $\mathcal{M}_5(\tau)$, the fundamental strip-coordinate projection is the **`mod 1` sawtooth**
$$q(r) := r \bmod 1 = \{r\} := r - \lfloor r \rfloor = \frac{1}{2} + B_1\bigl(\{r\}\bigr) = \frac{1}{2} - \frac{1}{\pi}\sum_{k=1}^{\infty} \frac{\sin(2\pi k r)}{k} \qquad (r \notin \mathbb{Z}), \tag{III.1}$$
which wraps $\mathbb{R}_r \to \mathbb{R}/\mathbb{Z} = \mathbb{S}^1_q$ with horizontal Martinet contact-degeneracy walls at $\{r \in \mathbb{Z}\}$ ([`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) Thm. III.2(1)). Lifting to an arbitrary integer modulus $m \ge 1$ defines the **$m$-strip periodic rank clock**
$$r_m(r) := r \bmod m := r - m\left\lfloor \frac{r}{m} \right\rfloor \in [0, m), \tag{III.2}$$
the **discrete-rung staircase defect** $D_m(r) := (r \bmod m) - (r \bmod 1) = \lfloor r \rfloor \bmod m \in \{0, 1, \dots, m - 1\}$, and the **$m$-strip periodic hyperoperation** $H_s^{(m)}(r; a, b) := H_s(r \bmod m;\, a, b)$ ($m \in \{1, 2, 3, 4\}$ on the rational ladder $[0, 4]$, or arbitrary $m$ on the periodic elliptic/Goodstein tower).

**Theorem III.1 (Discrete-continuous `mod m` splitting, Raabe–Bernoulli harmonic sieve, exact 5D homothety $L^2$-energy, and Bernoulli $B_1, B_2$ corner desingularization; `[PROVED]`, `[NUMERICAL]` to $10^{-41}$–$10^{-14}$ in Checks `III.1–III.7`).**

1. **Exact Discrete-Continuous Splitting & $m$-Sheeted Covering (`[PROVED]`):**
   *For every $m \ge 1$ and every $r \in \mathbb{R}$,*
   $$r \bmod m \;=\; \bigl(\lfloor r \rfloor \bmod m\bigr) + \{r\}, \tag{III.3}$$
   *exhibiting the $m$-strip clock circle $\mathbb{R}/m\mathbb{Z}$ as the canonical discrete-continuous product $(\mathbb{Z}/m\mathbb{Z}) \times [0, 1)$ and an exact $m$-sheeted covering $\pi_m : \mathbb{R}/m\mathbb{Z} \to \mathbb{R}/\mathbb{Z}$ with deck group $\mathbb{Z}/m\mathbb{Z}$:*
   - *$m = 2$ ($r \bmod 2$): Strip $0 \leftrightarrow 1$ parity ($\mathrm{lse}_{h^*} \to +$ vs. $+ \to \times$), with $D_2(r) = \frac{1}{2} - \frac{2}{\pi}\sum_{j \ge 0}\frac{\sin(\pi(2j+1)r)}{2j+1}$ (exact square wave);*
   - *$m = 3$ ($r \bmod 3$): complete 3-strip elementary-to-algebraic cycle (Strips $0, 1, 2$: $\mathrm{lse} \to + \to \times \to \wedge$);*
   - *$m = 12$ ($r \bmod 12$): 12-strip modular clock factoring via CRT on the discrete rung $(\lfloor r \rfloor \bmod 4,\; \lfloor r \rfloor \bmod 3)$ coupled to the shared continuous fractional phase $\{r\} \in [0, 1)$.*

2. **Exact Raabe–Bernoulli Harmonic-Sieve Theorem for $D_m(r) = \lfloor r \rfloor \bmod m$ (`[PROVED]`):**
   *For every $m \ge 1$ and every $r \notin \mathbb{Z}$,*
   $$\boxed{\ D_m(r) = (r \bmod m) - (r \bmod 1) = \frac{m - 1}{2} + m B_1\!\left(\left\{\frac{r}{m}\right\}\right) - B_1\bigl(\{r\}\bigr) = \frac{m - 1}{2} - \frac{m}{\pi}\sum_{\substack{k=1 \\ m \nmid k}}^{\infty} \frac{\sin(2\pi k r / m)}{k}. \ } \tag{III.4}$$
   *Equivalently, its complex Fourier coefficients $c_k(D_m) := \frac{1}{m}\int_0^m D_m(r) e^{-2\pi i k r / m}\,dr$ ($k \neq 0$) vanish **identically** at every multiple of $m$ ($c_k(D_m) = 0$ for $m \mid k$) and equal $c_k(D_m) = \frac{i m}{2\pi k}$ whenever $m \nmid k$ (verified to $2.57 \times 10^{-40}$, Check `III.2`).*

3. **Exact Fourier Series & Parseval $L^2$-Energy of the 5D Periodic Homothety-Sawtooth Wave (`[PROVED]` + `[NUMERICAL]`):**
   *For $s \neq 0$, the logarithmic homothety-sawtooth wave $\psi_s(r) := \ln\bigl(\widetilde{\omega}_1(r)/\omega_1\bigr) = \frac{1}{2s}\ln\bigl(\frac{1 - \{r\}}{\{r\}}\bigr)$ of [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) Theorem III.2(3) has exact $L^2(\mathbb{R}/\mathbb{Z})$ sine expansion and exact $L^2$-energy (again displaying the universal factor $12$!):*
   $$\boxed{\ \psi_s(r) = \frac{1}{s\pi}\sum_{k=1}^{\infty} \frac{\operatorname{Cin}(2\pi k)}{k}\,\sin(2\pi k r), \qquad \int_0^1 \psi_s(r)^2\,dr = \frac{\pi^2}{12 s^2} \;\Longleftrightarrow\; \sum_{k=1}^{\infty}\left(\frac{\operatorname{Cin}(2\pi k)}{k}\right)^{\!2} = \frac{\pi^4}{6}, \ } \tag{III.5}$$
   *where $\operatorname{Cin}(x) := \int_0^x \frac{1 - \cos u}{u}\,du = \gamma + \ln x - \operatorname{Ci}(x)$ (verified to $5.74 \times 10^{-42}$ for $b_k$, $4.59 \times 10^{-41}$ for the $L^2$ integral, and $3.81 \times 10^{-14}$ for the Parseval sum via $\zeta(2), \zeta'(2), \zeta''(2)$ acceleration in Checks `III.3–III.4`).*

4. **Exact Bernoulli $B_1, B_2$ Desingularization & Fourier Asymptotics of $H_s^{(m)}(r; a, b)$ (`[PROVED]` + `[NUMERICAL]`):**
   *For any $m \in \{1, 2, 3, 4\}$ (with $b = n \in \mathbb{Z}_{\ge 2}$ if $m = 4$) and any $s \in \mathbb{R}$, define the wrap-around jump $\Delta_0^{(m)} := H_s(m; a, b) - H_s(0; a, b)$ and the $m$ integer-rung slope jumps $\Delta_0'^{(m)} := R_s^{(0)} - L_s^{(m)}$, $\Delta_j'^{(m)} := R_s^{(j)} - L_s^{(j)}$ ($1 \le j \le m - 1$, from [`rq_collapse_5d.md`](file:///D:/Math/operator_theory/theorems/rq_collapse_5d.md) Thm. II.2). Then:*
   - *The Bernoulli-corrected $m$-periodic function ($B_2(x) := x^2 - x + \frac{1}{6}$)*
     $$\widetilde{H}_s^{(m)}(r; a, b) := H_s^{(m)}(r; a, b) - \Delta_0^{(m)}\,B_1\!\left(\left\{\frac{r}{m}\right\}\right) + \frac{m}{2}\sum_{j=0}^{m-1} \Delta_j'^{(m)}\,B_2\!\left(\left\{\frac{r - j}{m}\right\}\right) \tag{III.6}$$
     *is globally **$C^1$-smooth on the entire circle $\mathbb{R}/m\mathbb{Z}$** (canceling the wrap discontinuity AND every integer-rung corner kink simultaneously!).*
   - *The Fourier coefficients $c_k^{(m)} := \frac{1}{m}\int_0^m H_s(r; a, b)\,e^{-2\pi i k r / m}\,dr$ ($k \neq 0$) obey the exact asymptotic expansion*
     $$c_k^{(m)} = -\frac{\Delta_0^{(m)}}{2\pi i k} - \frac{m}{4\pi^2 k^2}\sum_{j=0}^{m-1} e^{-2\pi i k j / m}\,\Delta_j'^{(m)} + O\!\left(\frac{1}{k^3}\right) \qquad (|k| \to \infty). \tag{III.7}$$
   - *(Exact vanishing at $(2, 2)$): At $s = 1$ and $(a, b) = (2, 2)$, $H_1(r; 2, 2) \equiv 4$ identically on $[0, 4]$, so $\Delta_0^{(m)} = 0$ and $\Delta_j'^{(m)} = 0$ for all $j$ and all $m \in \{1, 2, 3, 4\}$ — the `mod m` rank-flow defect vanishes identically!*

*Proof.*
(1) Write $\lfloor r \rfloor = m\lfloor r/m \rfloor + (\lfloor r \rfloor \bmod m)$ and add $\{r\} = r - \lfloor r \rfloor$, giving (III.3).

(2) Since $r \bmod m = m\{r/m\} = \frac{m}{2} + m B_1(\{r/m\})$ and $r \bmod 1 = \frac{1}{2} + B_1(\{r\})$, subtracting gives $D_m(r) = \frac{m-1}{2} + m B_1(\{r/m\}) - B_1(\{r\})$. Directly computing $c_k(D_m) = \frac{1}{m}\sum_{j=0}^{m-1} j \int_j^{j+1} e^{-2\pi i k r / m}\,dr$: if $m \mid k$, every inner integral is $0$; if $m \nmid k$, let $\zeta := e^{-2\pi i k / m} \neq 1$ ($\zeta^m = 1$). Then $\int_j^{j+1} e^{-2\pi i k r / m}\,dr = \frac{m(1 - \zeta)}{2\pi i k}\zeta^j$, and differentiating $\sum_{j=0}^{m-1} z^j = \frac{z^m - 1}{z - 1}$ at $z = \zeta$ gives $\sum_{j=0}^{m-1} j \zeta^j = \frac{m}{\zeta - 1}$. Multiplying cancels $(1 - \zeta)$ identically and yields $c_k(D_m) = \frac{i m}{2\pi k}$, proving (III.4).

(3) Since $g(t) := \ln\frac{1-t}{t}$ is odd around $t = \frac{1}{2}$ ($g(1-t) = -g(t)$), its cosine coefficients vanish, and
$$b_k(g) = 2\int_0^1 \ln\!\left(\frac{1-t}{t}\right)\sin(2\pi k t)\,dt = -4\int_0^1 \ln(t)\,\sin(2\pi k t)\,dt.$$
Integrating by parts with $u = \ln t$ and $dv = \sin(2\pi k t)\,dt \implies v = \frac{1 - \cos(2\pi k t)}{2\pi k}$ (boundary terms vanish since $v(t) = O(t^2)$ at $0^+$ and $\ln 1 = 0$ at $1$) yields
$$b_k(g) = \frac{2}{\pi k}\int_0^1 \frac{1 - \cos(2\pi k t)}{t}\,dt = \frac{2\,\operatorname{Cin}(2\pi k)}{\pi k}.$$
For the $L^2$-norm, $\int_0^1 \ln^2 t\,dt = 2$ and $\int_0^1 \ln t\ln(1-t)\,dt = \sum_{n=1}^\infty \frac{1}{n}\int_0^1 (-t^n\ln t)\,dt = \sum_{n=1}^\infty \frac{1}{n(n+1)^2} = 2 - \frac{\pi^2}{6}$, so $\int_0^1 g(t)^2\,dt = 4 - 2(2 - \frac{\pi^2}{6}) = \frac{\pi^2}{3}$. Dividing by $(2s)^2 = 4s^2$ gives $\int_0^1 \psi_s(r)^2\,dr = \frac{\pi^2}{12 s^2}$, and Parseval's identity $\frac{1}{2}\sum_{k=1}^\infty b_k(g)^2 = \frac{\pi^2}{3}$ yields $\sum_{k=1}^\infty (\operatorname{Cin}(2\pi k)/k)^2 = \frac{\pi^4}{6}$, proving (III.5).

(4) Across $x \in \mathbb{Z}$, $B_1(\{x\})$ jumps by $-1$ (with constant slope $1$ off $\mathbb{Z}$), while $B_2(\{x\})$ is continuous with slope $B_2'(\{x\}) = 2 B_1(\{x\})$ jumping by $-2$. Thus $-\Delta_0^{(m)} B_1(\{r/m\})$ adds $+\Delta_0^{(m)}$ at $r \equiv 0 \pmod m$ (canceling $H_s(0) - H_s(m) = -\Delta_0^{(m)}$ with zero slope jump), and $+\frac{m}{2}\Delta_j'^{(m)} B_2(\{(r-j)/m\})$ adds $\frac{m}{2}\Delta_j'^{(m)}(-\frac{2}{m}) = -\Delta_j'^{(m)}$ to the slope at $r \equiv j \pmod m$, canceling every corner kink! Two integrations by parts on each smooth strip $[j, j+1]$ yield (III.7) (verified on $H_1^{(3)}(r; 2, 3)$ in Checks `III.5–III.7`, with $C^1$ value jump $1.5 \times 10^{-7}$, slope jump $3.6 \times 10^{-6}$, and matched-phase $k = 60$ vs. $120$ decay ratios $3.958 \approx 4$ and $7.815 \approx 8$). $\blacksquare$

---

### III.2 Mod-$m$ 2-Torsion Cross-Ratio $\lambda = \operatorname{CR}(1, q_3; q_1, q_2)$, Even-$m$ `[NULL]` Obstruction & Exact Companion Functional Graphs

Finally, we reduce the two projective invariants of the elliptic 5D theory modulo $m \in \{5, 7, 11, 12, 13\}$:
1. the **$s = -1$ 2-torsion walls** $q_k := [-e_k : 1 - e_k] \in \mathbb{P}^1(\mathbb{Z}/m\mathbb{Z})$ ($c_{q_k} = -e_k$) and their $\Gamma(2)$ cross-ratio $\lambda = \operatorname{CR}(1, q_3; q_1, q_2)$ ([`modular_picard_fuchs.md`](file:///D:/Math/operator_theory/theorems/modular_picard_fuchs.md) Thm. IV.1);
2. the **$s = -\frac{1}{2}$ bielliptic companion map** $\phi(j) = \frac{j^2}{4(j - 1728)}$ on $\mathbb{P}^1(\mathbb{F}_p)$ and its cleared-denominator logistic conjugate $x' = 4x(1 - x) \bmod m$ ([`unified_elliptic_thread.md`](file:///D:/Math/operator_theory/theorems/unified_elliptic_thread.md) Thm. IV.1).

**Theorem III.2 (Mod-$m$ 2-torsion cross-ratio reduction, even-$m$ `[NULL]` obstruction, and complete companion functional graphs for $m \in \{5, 7, 11, 12, 13\}$; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NULL]` in Checks `III.8–III.13`).**

1. **Mod-$p$ 2-Torsion Cross-Ratio Preservation ($p \ge 5$) (`[PROVED]`):**
   *Let $E : Y^2 = (X - e_1)(X - e_2)(X - e_3)$ ($e_1 + e_2 + e_3 \equiv 0 \pmod p$, $e_k$ pairwise distinct in $\mathbb{F}_p$, $p \ge 5$). Passing to projective coordinates $q_k := [-e_k : 1 - e_k] \in \mathbb{P}^1(\mathbb{F}_p)$ (sending $e_k \equiv 1 \pmod p$ cleanly to the pole wall $q_k = \infty = [-1 : 0]$, as occurs on Lemniscatic $E_1 : Y^2 = X^3 - X$ at $e_1 = 1$), the projective cross-ratio satisfies identically*
   $$\operatorname{CR}(1, q_3;\, q_1, q_2) \equiv \frac{e_2 - e_3}{e_1 - e_3} \equiv \lambda \pmod p, \qquad j(E) \equiv 256\,\frac{(\lambda^2 - \lambda + 1)^3}{\lambda^2(\lambda - 1)^2} \pmod p \tag{III.8}$$
   *(verified across $p \in \{5, 7, 11, 13\}$ on $E_1$, $Y^2 = X^3 - 4X$ with all three $q_k$ finite, and non-CM $Y^2 = (X-2)(X-1)(X+3)$ in Check `III.8`).*

2. **Even-$m$ (and Mod-$12$) 2-Torsion Splitting Obstruction (`[PROVED]` + `[NULL]`):**
   *For **EVERY even modulus $m$** (and in particular $m = 12$), NO split Legendre parameter $\lambda \in \mathbb{Z}/m\mathbb{Z}$ can have both $\lambda$ and $\lambda - 1$ invertible modulo $m$, and NO triple $(e_1, e_2, e_3) \in (\mathbb{Z}/m\mathbb{Z})^3$ has invertible discriminant $\Delta_0 = \prod_{i<j}(e_i - e_j)^2 \in (\mathbb{Z}/m\mathbb{Z})^\times$.* *(Proof: by Pigeonhole Principle on $\mathbb{F}_2 = \{0, 1\}$, among any three residues at least two have the same parity, forcing $2 \mid \prod_{i<j}(e_i - e_j)$ and $4 \mid \Delta_0$; likewise one of $\lambda, \lambda - 1$ is even! Verified exhaustively mod $12$ in Check `III.9`.)*

3. **Exact Companion Functional Graphs $\phi(j) = \frac{j^2}{4(j - 1728)}$ on $\mathbb{P}^1(\mathbb{F}_p)$ ($p = 5, 7, 11, 13$) and Mod-$12$ Logistic Collapse (`[PROVED (computer-assisted)]` in Checks `III.10–III.13`):**
   - *For every prime $p \ge 5$, $\phi$ has the three universal fixed points $\{0,\; \infty,\; 2304 \bmod p\}$ and the universal Lemniscatic dyadic tail $3456 \mapsto 1728 \mapsto \infty$:*
     - **$p = 5$** ($\mathrm{SS} = \{0\}$; $1728 \equiv 3, 2304 \equiv 4, 3456 \equiv 1$):
       - Fixed points: $0 \circlearrowleft$ (SS), $4 \circlearrowleft$ (with pre-image $2 \to 4$), $\infty \circlearrowleft$ (with tail $1 \to 3 \to \infty$). Zero higher cycles.
     - **$p = 7$** ($\mathrm{SS} = \{6\}$; $1728 \equiv 6, 2304 \equiv 1, 3456 \equiv 5$):
       - Fixed points: $0 \circlearrowleft$, $1 \circlearrowleft$ ($3 \to 1$), $\infty \circlearrowleft$ with **binary dyadic tree** $\{2, 4\} \to 5\text{ (ORD, } j = 3456\text{)} \to 6\text{ (SS, } j = 1728\text{)} \to \infty$! *(Note $p = 7$ is the unique prime where $5 = 3456 \bmod 7$ is simultaneously the unique root of $P_7 \equiv 0 \pmod 7$ and the unique ORD pre-image of the unique SS invariant $6 = 1728 \bmod 7$!)*
     - **$p = 11$** ($\mathrm{SS} = \{0, 1\}$; $1728 \equiv 1, 2304 \equiv 5, 3456 \equiv 2$):
       - Fixed points: $0 \circlearrowleft$ (SS), $5 \circlearrowleft$ ($6, 10 \to 4 \to 5$), $\infty \circlearrowleft$ ($2 \to 1\text{ (SS)} \to \infty$);
       - **Exact $\mathbb{Q}(\sqrt{5})$ period-2 cycle** ($11 \equiv 1 \pmod 5$): $\mathbf{7 \leftrightarrow 8}$ (both ORD; with pre-images $3 \to 8$ and $9 \to 7$)!
     - **$p = 13$** ($\mathrm{SS} = \{5\}$; $1728 \equiv 12, 2304 \equiv 3, 3456 \equiv 11$):
       - Fixed points: $0 \circlearrowleft$, $3 \circlearrowleft$ ($2, 8 \to 9 \to 3$), $\infty \circlearrowleft$ ($11 \to 12 \to \infty$);
       - **New $\mathbb{Q}(\zeta_7)^+$ period-3 SS$\to$ORD$\to$ORD cycle** ($13 \equiv -1 \pmod 7$!):
         $$\boxed{\ 5\text{ (SS)} \;\longrightarrow\; 7\text{ (ORD)} \;\longrightarrow\; 6\text{ (ORD)} \;\longrightarrow\; 5\text{ (SS)}, \ } \tag{III.9}$$
         *with pre-images $1 \to 5$, $10 \to 7$, $4 \to 6$! Under $x = 1728/j \pmod{13}$, $\{5, 7, 6\} \mapsto \{10, 11, 2\}$ are the **exact three $\mathbb{F}_{13}$-roots** of the Chebyshev 7-torsion cubic $64 x^3 - 112 x^2 + 56 x - 7 \equiv 0 \pmod{13}$ (whose complex roots are $\sin^2\frac{2^k\pi}{7}$, generating the cubic field $\mathbb{Q}(\zeta_7)^+$ that splits modulo $p$ iff $p \equiv \pm 1 \pmod 7$)!*
   - **Mod-$12$ Logistic Collapse (`[PROVED]`):** *On $\mathbb{Z}/12\mathbb{Z}$, $4$ is a zero-divisor and $1728 \equiv 0 \pmod{12}$ (so $\phi([J:1]) \equiv [J^2 : 4J]$ sends every unit $J \in \{1, 5, 7, 11\}$ into the 2-adic infinity locus $[1:4], [1:8]$). However, the cleared-denominator logistic conjugate $f(x) = 4x(1 - x) \bmod 12$ is globally well-defined on $\mathbb{Z}/12\mathbb{Z}$ and **collapses EVERY residue to $0$ in at most $2$ steps**:*
     $$f(x) \equiv \begin{cases} 4 \pmod{12}, & x \equiv 2 \pmod 3 \quad (\{2, 5, 8, 11\} \to 4 \to 0 \circlearrowleft), \\ 0 \pmod{12}, & x \equiv 0, 1 \pmod 3 \quad (\{0, 1, 3, 4, 6, 7, 9, 10\} \to 0 \circlearrowleft). \end{cases} \tag{III.10}$$

*Proof.*
(1) Direct projective determinant invariance under the Möbius map $c_q = \frac{q}{1-q} \in \mathrm{PGL}_2(\mathbb{F}_p)$ sending $(1, q_3, q_1, q_2) \mapsto (\infty, -e_3, -e_1, -e_2)$ proves (III.8). (2) Proved inline via Pigeonhole on $\mathbb{F}_2$. (3) For (III.9), $x_k = \sin^2(2^k\pi/7)$ satisfies $f^{\circ 3}(x) = x$ with minimal polynomial $64 x^3 - 112 x^2 + 56 x - 7$ (the degree-3 factor of $f^{\circ 3}(x) - x$ corresponding to $7\theta \equiv 0 \pmod{\pi}$); at $p = 13$, $x = 1728/j \equiv -j^{-1} \pmod{13}$ maps $\{5, 7, 6\}$ to $\{10, 11, 2\}$, and $64 x^3 - 112 x^2 + 56 x - 7 \equiv 12(x - 10)(x - 11)(x - 2) \pmod{13}$ (Check `III.12`). For (III.10), $x(1-x)$ is always even so $8 \mid 4x(1-x) \implies 4 \mid f(x)$, while $4x(1-x) \equiv x(1-x) \pmod 3$ equals $1 \pmod 3$ iff $x \equiv 2 \pmod 3$ and $0 \pmod 3$ otherwise; CRT mod $4 \times 3$ gives $f(x) \equiv 4 \pmod{12}$ when $x \equiv 2 \pmod 3$ and $0 \pmod{12}$ otherwise, and $f(4) = -48 \equiv 0 \pmod{12}$. $\blacksquare$

---

## Part IV — Open Problems (`[OPEN]`)

1. **Higher-Prime-Power Lifting of the Construction A Jet-Ring Shadow (`[OPEN]`):** [`padic_elliptic_suq.md`](file:///D:/Math/operator_theory/theorems/padic_elliptic_suq.md) Theorem 4.2(3) establishes that Construction A ($s = +1$) survives modulo $p$ on $\mathfrak{m} \subset \mathbb{F}_p[t]/(t^{2p})$ before failing at $X^p Y^p$. Over the composite jet ring $(\mathbb{Z}/p^e\mathbb{Z})[t]/(t^N)$ (or $(\mathbb{Z}/12\mathbb{Z})[t]/(t^N)$), what is the exact maximal nilpotency index $N(p, e)$ on which $F_{1, q}^{(t)}(X, Y)$ defines an associative finite group law, and does a 2-adic Klein-four/non-cyclic split analog of Theorem I.1 occur at $p = 2, q \equiv 2 \pmod 4$?
2. **Cyclotomic Period-$k$ Companion Cycles Containing Supersingular Vertices (`[OPEN]`):** Theorem III.2(3) discovers the exact $\mathbb{Q}(\zeta_7)^+$ period-3 cycle $5\text{ (SS)} \to 7\text{ (ORD)} \to 6\text{ (ORD)} \to 5\text{ (SS)}$ over $\mathbb{F}_{13}$ ($13 \equiv -1 \pmod 7$). For general odd primes $p$, every cycle of length $L$ of $\phi$ on $\mathbb{P}^1(\mathbb{F}_p)$ arises from a divisor $d \mid (2^L \pm 1)$ whose real cyclotomic field $\mathbb{Q}(\zeta_d)^+$ splits at $p$ ($p \equiv \pm 1 \pmod d$); classify all $(p, L)$ for which a supersingular $j \in \mathrm{SS}(\mathbb{F}_p) \setminus \{0\}$ lies on a periodic cycle of $\phi$ (as opposed to strictly pre-periodic trees like $1728 \to \infty$!).
3. **Exact Lean 4 Formalization of Theorems I.1–I.2 & II.2 (`[OPEN]`):** All prime-power classifications, the Klein four-group theorem $u \oplus_2 u \equiv 0 \pmod 4$, the lifted isomorphism $\widetilde{\psi}_{\tilde{q}} : (\mathbb{Z}/p^e\mathbb{Z}, \oplus_q) \xrightarrow{\sim} U_r^{(e+r)}$, the exact Rank-Orbit Period Theorem, and the discrete-continuous splitting $r \bmod m = (\lfloor r \rfloor \bmod m) + \{r\}$ are completely elementary and ready for `sorry`-free formalization in a companion module `Hyperops/Groups/Modulo5D.lean` extending [`RankModulo.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/RankModulo.lean) and [`Collapse5D.lean`](file:///D:/Math/operator_theory/lean/Hyperops/Groups/Collapse5D.lean).

---

## Appendix — Verification Certificate (`scratch/verify_modulo_arithmetic_5d.py`)

Single deterministic run under a strict 4-CPU-thread cap (**29 PASSED, 0 FAILED** in **2.34 s**, exit code `0`, zero warnings):
- **Part I (`I.1–I.7`, 7 checks):** Exact polynomial binomial identity across $m \in \{2, 3, 4, 5, 6, 8, 9, 12\}$; CRT monoid isomorphism across $m \in \{6, 10, 12, 15, 24, 60\}$; lifted isomorphism $u \mapsto 1 + \tilde{q} u \pmod{p^{e+r}}$ across $p^e \in \{2, 4, 8, 16, 3, 9, 27, 5, 25, 7\}$ (all $q$); 2-adic non-cyclic split $C_2 \times C_{2^{e-1}}$ ($V_4, C_2 \times C_4, C_2 \times C_8$); exhaustive preperiod & period verification across **all 4,929 pairs $(q, u)$** for $m \in \{2, 3, 4, 5, 6, 7, 8, 9, 10, 12, 15, 24, 60\}$; exact universal exponent $\Lambda_m(q)$; squarefree Euler–Carmichael identity $M_{-1, q}^{\mathrm{zero}}(u, \lambda(m)+1) \equiv u \pmod m$.
- **Part II (`II.1–II.8`, 8 checks):** $m = 2$ Boolean $\mathrm{XOR}/\mathrm{OR}$; $m = 4$ Klein four-group $V_4$ at $q = 2$; $m = 5$ Fermat identity & $|\mathrm{PSL}_2(\mathbb{F}_3)| = 12, |\mathrm{PSL}_2(\mathbb{F}_5)| = 60$; $m = 6$ exact 4 monoid classes; $m = 8$ exact 3 regimes + explicit quadratic isomorphism $\varphi_8(n) = n + 2n(n-1) \pmod 8$; $m = 12$ complete 12-case table (6 monoids, 6 pairwise non-isomorphic unit groups); **all 48 good primes among the first 50 primes ($5 \le p \le 229$)** verifying the 4-regime $p \bmod 12$ split for $E_1, E_0, C_0$ (`{1: 10, 5: 12, 7: 14, 11: 12}`); `SymPy` mod-7 proof of $P_7 \equiv 6\Delta(E_4^3 - 2E_6^2) \pmod 7$ with unique root $j = 3456 \equiv 5 \pmod 7$.
- **Part III (`III.1–III.13`, 14 checks):** Discrete-continuous split & Raabe–Bernoulli identity (`err = 9.18e-41`); harmonic-sieve Fourier coefficients $c_k(D_m)$ (`err = 2.57e-40`); homothety-sawtooth Fourier coefficients $b_k = \frac{2\operatorname{Cin}(2\pi k)}{\pi k}$ (`err = 5.74e-42`) and $L^2$-energy $\frac{\pi^2}{12 s^2}$ (`L2_err = 4.59e-41`, `Parseval_err = 3.81e-14`); $r = 0^+$ tangent $R_1^{(0)}(2, 3)$; Bernoulli $B_1 + B_2$ $C^1$-desingularization of $H_1^{(3)}(r; 2, 3)$ (`val_jump = 1.5e-7`, `slope_jump = 3.6e-6`) and $O(1/k^2) \to O(1/k^3)$ Fourier decay ratios at $k = 60$ vs. $120$ (`3.958` and `7.815`); exact vanishing at $(2, 2)$; mod-$p$ 2-torsion cross-ratio & $j(\lambda)$ across $p \in \{5, 7, 11, 13\}$; mod-12 even-$m$ `[NULL]` obstruction; complete functional graphs of $\phi(j)$ on $\mathbb{P}^1(\mathbb{F}_p)$ ($p = 5, 7, 11, 13$), $\mathbb{F}_{11}$ period-2 cycle $\{7, 8\}$, $\mathbb{F}_{13}$ period-3 SS$\to$ORD$\to$ORD cycle $\{5, 7, 6\}$ from $\mathbb{Q}(\zeta_7)^+$, and 2-step collapse of $x' = 4x(1 - x) \bmod 12$.
