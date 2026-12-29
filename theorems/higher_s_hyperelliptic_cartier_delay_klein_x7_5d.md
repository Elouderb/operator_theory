# Universal Kummer-Orbit Cartier-Delay Law for Binomial Hyperelliptic Foliations $H_{d,\varepsilon}$, Genus-3 $s = -7$ Atlas ($H_7$ vs. Klein Quartic $X(7)$ / $E_{-7}$), Unbounded Prime-Power Delay Towers, and Exact Dirichlet Class-Number Densities

> *Direct foundation:* [`formal_group_padic_foliation_denominators_elliptic_5d.md`](file:///D:/Math/operator_theory/theorems/formal_group_padic_foliation_denominators_elliptic_5d.md) (Theorems 1.1–1.2, 2.1–2.2, 4.1: exact first-failure law $m_{\min}(P, p) = p^{1+s_*}$ with unit deficit $v_p(\widetilde{L}_{p^{1+s_*}}) = 1$, ambient-to-curve equivalence for $W^2 = 1 + \varepsilon Y^d$, supersingular $p^2$ delay on $E_i, E_0$, Penrose $H_5$ 5-way Cartier-kernel cubic $p^3$ delay, and the universal Newton-slope $p$-adic radius law $R_p(\varphi) \ge p^{-\lambda_p(g)}$).  
> *Verification suite:* [`verify_higher_s_hyperelliptic_cartier_delay_klein_x7_5d.py`](file:///D:/Math/operator_theory/scratch/verify_higher_s_hyperelliptic_cartier_delay_klein_x7_5d.py) (**9 / 9 checks PASSED, 0 FAILED in `4.37s`**, exit code `0`, strictly $\le 4$ CPU threads: 100% exact integer/`Fraction`/polynomial/series/$\bmod\, 3^{50}$ arithmetic).

**Date:** 2026-12-29  
**Executive Summary:** Generalizes the supersingular elliptic ($p^2$) and Penrose $H_5$ cubic ($p^3$) Cartier-delay phenomena to the **entire infinite family** of binomial hyperelliptic 5D Master Space foliations $H_{d, \varepsilon} : W^2 = 1 + \varepsilon Y^d$ ($d \ge 3$, $\varepsilon \in \{\pm 1\}$) and resolves the $s = -7$ genus-3 landscape ($H_7$ vs. non-hyperelliptic Klein quartic $X(7)$ and its CM elliptic isogeny factor $E_{-7}$ of $j = -3375$) across four high-teeth pillars:

1. **Pillar 1 — Universal Kummer-Orbit Cartier-Delay Theorem & The Carry-Ripple Phenomenon:**
   - **Theorem 1.1 (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1–1.2`):** For EVERY $d \ge 3$, $\varepsilon \in \{\pm 1\}$, and EVERY odd prime $p$:
     - **Wild primes ($p \mid d$):** $H_{d, \varepsilon}$ is **$p$-FREE** for all $m \ge 1$ ($m_{\min} = \infty$), AND its curve inverse satisfies the exact mod-$p$ algebraic identity $t^2(1 + \varepsilon \varphi_{d, \varepsilon}(t)^d) \equiv \varphi_{d, \varepsilon}(t)^2 \pmod p$, proving unconditionally **$R_p(\varphi_{d, \varepsilon}) = 1$**!
     - **Tame primes ($p \nmid d$):** Writing $k_r := \frac{q_r p^r - 1}{d} = \sum_{j=0}^{r-1} c_j p^j$ with $q_r := (p^{-r} \bmod d) \in \{1, \dots, d - 1\}$, the exact $j$-th base-$p$ carry $\gamma_j$ in doubling $k_r + k_r$ collapses **WITHOUT ANY SMALL-PRIME EXCEPTION** to $\gamma_j = \lfloor 2 k_j / p^j \rfloor = \mathbf{1}[q_j > d/2]$! Consequently, defining
       $$\boxed{\;r_*(d, p) \;:=\; \min\left\{r \ge 1 \;:\; \bigl(p^{-r} \bmod d\bigr) < \frac{d}{2}\right\} \;\in\; \bigl[1,\, \operatorname{ord}_d(p)\bigr],\;}$$
       we prove unconditionally $s_*(H_{d, \varepsilon}, p) = r_*(d, p) - 1$, **$m_{\min}(H_{d, \varepsilon}, p) = p^{r_*(d, p)}$**, and $v_p(\widetilde{L}_{p^{r_*}}) = 1$! In particular, **$r_*(d, p)$ depends strictly and exclusively on the residue class $p \bmod d$**.
     - **Sharp Carry-Ripple Warning (`[NULL]` for naive digit threshold):** The naive base-$p$ digit test $c_{r-1} \le (p-1)/2$ **FAILS** whenever a propagating middle digit $c_{r-1} = (p-1)/2$ receives an incoming carry $\gamma_{r-1} = 1$ ($2 c_{r-1} + 1 = p \implies \gamma_r = 1$!), first striking at **$(d, p) = (7, 3)$** ($-1/7 = (2, 1, 2, 0, 1, 0, \dots)_3$, carries $(1, 1, 1, 0, \dots)$: naive gives $r = 2$, true law gives **$r_* = 4$, $m_{\min} = 81$**; certified across all 189 exact $(d, p)$ pairs with $0$ orbit mismatches and $4$ naive failures at $(7, 3), (11, 7), (17, 11), (19, 3)$!).

2. **Pillar 2 — Complete $s = -7$ Genus-3 Atlas: Hyperelliptic $H_7$ vs. Non-Hyperelliptic Klein Quartic $X(7)$ & CM Elliptic Factor $E_{-7}$ ($j = -3375$):**
   - **Theorem 2.1 (7-Way $H_7$ Cartier Atlas & Quartic $p^4$ Delay; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Check `2.1`):** Classifies the $3 \times 3$ Hasse–Witt / Cartier matrix $M_p$ on $H^0(H_7, \Omega^1) = \langle dY/W, Y dY/W, Y^2 dY/W \rangle$ across all 7 classes $p \bmod 7$, yielding **$p = 7$ ($7$-free, $R_7 = 1$)**, $p \equiv 1$ (ordinary, $m_{\min} = p$), $p \equiv 4$ ($p$-rank $0$, slopes $\{\tfrac{1}{3}, \tfrac{2}{3}\}$, $a = 2$, $C(\omega_1) \neq 0 \implies m_{\min} = p$), $p \equiv 5$ (supersingular, $a = 1$, $C(\omega_1) \neq 0 \implies m_{\min} = p$), $p \equiv 6$ (superspecial, $a = 3$, $M_p = 0 \implies m_{\min} = p^2$), $p \equiv 2$ ($p$-rank $0$, slopes $\{\tfrac{1}{3}, \tfrac{2}{3}\}$, $a = 2$, $C(\omega_1) = 0 \implies m_{\min} = p^2$), and **$p \equiv 3 \pmod 7$ (supersingular, $a = 1$, $C(\omega_1) = 0$) achieving QUARTIC DELAY $m_{\min} = p^4$** ($p = 3 \to 81$, $p = 17 \to 83{,}521$, $p = 31 \to 923{,}521$) with exact radius **$R_p(\varphi_{H_7}) = p^{-\frac{1}{2 p^4 - 1}}$** ($R_3 = 3^{-1/161} \approx 0.993200$, certified $\bmod\, 3^{50}$ strictly inside the boosted annulus at $t = 3^{1/7}$)!
   - **Theorem 2.2 (Klein Quartic $X(7)$ Lagrange–Kummer Trinomial Dichotomy & CM $E_{-7}$ Tier-2 Formal Group; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `2.2–2.3`):** On the non-hyperelliptic Klein quartic $X(7) : x^3 y + y^3 + x = 0$ at $(0, 0)$, Lagrange inversion proves unconditionally $\omega_1(y) = \frac{dy}{1 + 3 x^2 y} = \sum_{n=0}^\infty (-1)^n \binom{3n}{n} y^{7n} dy$, whose base-$p$ Kummer trinomial carry obeys the **exact quadratic-character identity** $\delta_j = \lfloor 3 k_j / p^j \rfloor - \lfloor 2 k_j / p^j \rfloor = \frac{1 - \chi_{-7}(p)^j}{2}$! This proves unconditionally that **BOTH** $X(7)_{\omega_1}$ (Tier 3, downward propagation $36 \to 9$ at $p = 3$) **AND** its CM elliptic isogeny factor $E_{-7} : y^2 + xy = x^3 - x^2 - 2x - 1$ (`49a1`, $j = -3375$; Tier 2 with **ZERO downward propagation** certified through $m = 30$ and deg $180$) obey the exact $\mathbb{Q}(\sqrt{-7})$ CM trichotomy: $p = 7$ (**$7$-FREE**, Tier 1!), $\chi_{-7}(p) = +1$ ($p \equiv 1, 2, 4 \pmod 7 \implies m_{\min} = p$), and $\chi_{-7}(p) = -1$ ($p \equiv 3, 5, 6 \pmod 7 \implies m_{\min} = p^2$)!

3. **Pillar 3 — Unbounded Prime-Power Cartier-Delay Tower & Simultaneous Multi-Prime Delay Theorem:**
   - **Theorem 3.1 (`[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `3.1–3.2`):** For EVERY $R \ge 2$ and EVERY odd prime $p \ge 3$, the explicit curve $H_{d, \varepsilon}$ with **$d = p^{R - 1} + 1$** achieves exact period-$(2R-2)$ digits $(p-1)^{R-1} 0^{R-1}$ of $-1/d$, exact witness $n_* = p^{R-1} - 1$ ($d n_* + 1 = p^{2R-2}$, deficit $R - 1$), exact first failure **$m_{\min}(H_{p^{R-1}+1, \varepsilon}, p) = p^R$**, and exact super-exponential radius staircase **$R_p(\varphi_{H_{p^{R-1}+1}}) = p^{-\frac{R - 1}{p^{2R - 2} - 1}} \to 1^-$**! Moreover, for ANY finite set of odd primes $S = \{p_1, \dots, p_k\}$ and ANY $R \ge 2$, **$d = 1 + \prod_{i=1}^k p_i^{R - 1}$** forces **$m_{\min}(H_{d, \varepsilon}, p_i) \ge p_i^R$ SIMULTANEOUSLY for every $p_i \in S$**! We also tabulate minimal $d(R, p)$ (discovering $d = 25 \to 3^5$, $d = 41 \to 5^8$, $d = 81 \to 7^8$) and certify exact series for $R = 3, 4, 5$ at $p = 3$ plus $H_7$ $\bmod\, 3^{50}$ at $t = 3^{1/7}$.

4. **Pillar 4 — Universal Exact $\frac{1}{2}$ Density Conservation Law, Sharp `[NULL]` Global Obstruction, & Exact Dirichlet Class-Number Formula for $\delta_{\ge 3}(d)$:**
   - **Theorem 4.1 (`[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]`, Checks `4.1–4.2`):** For **EVERY** integer $d \ge 3$, the exact Dirichlet density of delayed primes ($m_{\min} \ge p^2$) is **IDENTICALLY**
     $$\boxed{\;\delta_{\ge 2}(d) \;=\; \mathbf{\frac{1}{2}} \qquad (\forall\, d \ge 3),\;}$$
     proving an even sharper **`[NULL]` Global Obstruction** than $1 - 1/\varphi(d)$: **NO** single binomial hyperelliptic curve $H_{d, \varepsilon}$ can ever exceed $50\%$ delayed primes! Furthermore, the cubic-or-higher delay density satisfies $\delta_{\ge 3}(d) = \frac{1}{2}\mathbb{P}_{x \in (\mathbb{Z}/d\mathbb{Z})^\times}[(x^2 \bmod d) > d/2]$, which for **EVERY prime $d \ge 5$** evaluates **EXACTLY via Dirichlet's Class Number Formula**:
     $$\boxed{\;\delta_{\ge 3}(d) \;=\; \begin{cases} \mathbf{\dfrac{1}{4}} & \text{if } d \equiv 1 \pmod 4, \\[10pt] \mathbf{\dfrac{1}{4} \;-\; \dfrac{\bigl(2 - \bigl(\tfrac{2}{d}\bigr)\bigr)\, h(-d)}{2(d - 1)}} \;<\; \dfrac{1}{4} & \text{if } d \equiv 3 \pmod 4\;\;(d > 3),\; \end{cases}\;}$$
     where $h(-d)$ is the class number of $\mathbb{Q}(\sqrt{-d})$ (certified against reduced binary quadratic forms across all 44 primes $5 \le d < 200$)! We also classify $\delta_{\ge 3}(d) = 0$ ($d \in \{3, 4, 6, 8, 12, 15, 20, 24\}$) and isolate the composite super-$\frac{1}{4}$ anomaly $\delta_{\ge 3}(14) = \frac{1}{3}$ and super-$2$ expectation $\mathbb{E}[r_*(41, p)] = \frac{87}{40} = 2.175$.

---

## 0. Provenance Legend, Cited Literature, & Master Theorem Index

| Tag | Exact Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this monograph relying only on elementary number theory, formal power series, $p$-adic analysis, and explicitly `[CITED]` theorems. |
| **`[PROVED (computer-assisted)]`** | Proof backed by 100% exact integer/`Fraction`/polynomial/series/$\bmod\, 3^{50}$ verification in [`verify_higher_s_hyperelliptic_cartier_delay_klein_x7_5d.py`](file:///D:/Math/operator_theory/scratch/verify_higher_s_hyperelliptic_cartier_delay_klein_x7_5d.py) (`9/9 PASS` in `4.37s`). |
| **`[CITED]`** | Published proved theorems: **Kummer (1852)**, **Lucas (1878)**, **Dirichlet (1837, 1839)** (primes in arithmetic progressions & imaginary quadratic class number formula), **Lagrange Inversion**, **Honda (1970)**, **Atkin–Swinnerton-Dyer (1971)**, **Shimura–Taniyama**, **$p$-adic Weierstrass Preparation**, and Theorems 1.1–1.2, 2.1, 4.1 of our prior monograph. |
| **`[NUMERICAL]`** | Floating-point display of exact algebraic/exponential values such as $p^{-\lambda}$ or $\mathbb{E}[r_*]$. |
| **`[NULL]`** | Proved impossibility or breakdown: failure of the naive digit threshold $c_{r-1} \le (p-1)/2$ on carry-ripple primes; absence of delay on $H_7$ at supersingular $p \equiv 5 \pmod 7$ and $p$-rank-$0$ $p \equiv 4 \pmod 7$; universal $50\%$ global ceiling $\delta_{\ge 2}(d) = \frac{1}{2} < 1$. |
| **`[OPEN]`** | Genuine open mathematical frontier: exact closed-form characterization of $\limsup_{d \to \infty} \mathbb{E}[r_*(d, p)]$ and general non-binomial higher-genus Cartier-delay exponents. |

| Pillar & Theorem | Headline Result | Check (`9/9 PASS`) | Provenance |
|---|---|---|---|
| **I · Thm. 1.1** | **Universal Kummer-Orbit Law & Carry-Ripple Trap:** $p \mid d \implies p$-free, $R_p = 1$; $p \nmid d \implies \gamma_j = \mathbf{1}[(p^{-j}\bmod d) > d/2]$, $r_*(d, p) = \min\{r \ge 1 : (p^{-r}\bmod d) < d/2\}$, $m_{\min}(H_{d,\varepsilon}, p) = p^{r_*(d, p)}$ | Checks `1.1–1.2` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **II · Thm. 2.1** | **Complete 7-Way $H_7$ Cartier Atlas & Quartic $p^4$ Delay:** $3 \times 3$ Hasse–Witt matrix $M_p$, $p$-rank, $a$-number, slopes; **$p \equiv 3 \pmod 7 \implies m_{\min} = p^4$, $R_p = p^{-1/(2p^4-1)}$** ($3 \to 81, 17 \to 83{,}521$) | Check `2.1` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[NULL]` |
| **II · Thm. 2.2** | **Klein Quartic $X(7)$ Lagrange–Kummer Trinomial Law & CM $E_{-7}$ (`49a1`):** $\omega_1 = \sum (-1)^n \binom{3n}{n} y^{7n} dy$, $\delta_j = \frac{1 - \chi_{-7}(p)^j}{2}$; BOTH $X(7)_{\omega_1}$ (Tier 3) & $E_{-7}$ (Tier 2, zero prop.) obey $7$-free / $p$ / $p^2$ trichotomy | Checks `2.2–2.3` | `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]` |
| **III · Thm. 3.1** | **Unbounded Prime-Power & Multi-Prime Delay Towers:** $d = p^{R-1}+1 \implies m_{\min} = p^R,\; R_p = p^{-(R-1)/(p^{2R-2}-1)}$; $d = 1 + \prod p_i^{R-1} \implies$ simultaneous $m_{\min} \ge p_i^R$; minimal $d(R,p)$ & $H_7$ $\bmod\, 3^{50}$ at $t = 3^{1/7}$ | Checks `3.1–3.2` | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **IV · Thm. 4.1** | **Exact $\frac{1}{2}$ Conservation Law & Dirichlet Class-Number Formula:** $\delta_{\ge 2}(d) = \frac{1}{2}$ $\forall d \ge 3$ (`[NULL]` $>50\%$ ceiling); prime $\delta_{\ge 3}(d) = \frac{1}{4}$ ($d \equiv 1 \pmod 4$) and $\frac{1}{4} - \frac{(2-(2/d))h(-d)}{2(d-1)}$ ($d \equiv 3 \pmod 4$) | Checks `4.1–4.2` | `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]` + `[NULL]` |

---

## Part I — Pillar 1: Universal Kummer-Orbit Cartier-Delay Theorem for ALL $H_{d, \varepsilon}$

Let $d \ge 3$, $\varepsilon \in \{\pm 1\}$, and consider the binomial hyperelliptic 5D Master Space foliation
$$H_{d, \varepsilon} \;:\; W^2 = 1 + \varepsilon Y^d, \qquad \mathcal{D}_{d, \varepsilon} \;=\; \partial_X + W\partial_Y + \frac{\varepsilon d}{2} Y^{d-1}\partial_W, \tag{1.1}$$
with 1D curve-restricted logarithm $g_{d, \varepsilon}(u) = \int_0^u \frac{dy}{\sqrt{1 + \varepsilon y^d}} = \sum_{n=0}^\infty \frac{(-\varepsilon)^n 4^{-n} \binom{2n}{n}}{d n + 1} u^{d n + 1}$ and inverse $\varphi_{d, \varepsilon}(t) = g_{d, \varepsilon}^{-1}(t)$. By Theorem 2.1 of [`formal_group_padic_foliation_denominators_elliptic_5d.md`](file:///D:/Math/operator_theory/theorems/formal_group_padic_foliation_denominators_elliptic_5d.md), for EVERY odd prime $p$, ambient 3D operator-power denominators $\widetilde{L}_m(\mathcal{D}_{d, \varepsilon})$ and 1D curve denominators share the exact same $p$-integrality at every order and the exact same first failure degree $m_{\min}(H_{d, \varepsilon}, p) = p^{1 + s_*(d, p)}$ ($v_p(\widetilde{L}_{p^{1+s_*}}) = 1$), where
$$s_*(d, p) \;=\; \min\left\{v_p\!\binom{2n}{n} \;:\; n \ge 1,\;\; v_p\!\binom{2n}{n} < v_p(d n + 1)\right\}. \tag{1.2}$$

### 1.1 Theorem 1.1 — Universal Kummer-Orbit Cartier-Delay Law & The Carry-Ripple Phenomenon

**Theorem 1.1 (Universal Kummer-Orbit Cartier-Delay Theorem for $H_{d, \varepsilon}$; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.1–1.2`).**
*Let $d \ge 3$, $\varepsilon \in \{\pm 1\}$, and let $p$ be ANY odd prime.*
1. **(Wild Primes $p \mid d$ — Unconditional $p$-Freeness & Unit Radius $R_p = 1$):** *If $p \mid d$, then $p \nmid \widetilde{L}_m(\mathcal{D}_{d, \varepsilon})$ for ALL $m \ge 1$ ($m_{\min}(H_{d, \varepsilon}, p) = \infty$), the formal logarithm reduces mod $p$ to $g_{d, \varepsilon}(u) \equiv u(1 + \varepsilon u^d)^{-1/2} \pmod p$, and $\varphi_{d, \varepsilon}(t) \in t\,\mathbb{Z}_{(p)}[[t^d]]$ satisfies the exact mod-$p$ algebraic equation*
   $$\boxed{\;t^2\bigl(1 + \varepsilon\,\varphi_{d, \varepsilon}(t)^d\bigr) \;\equiv\; \varphi_{d, \varepsilon}(t)^2 \pmod p \quad\Longrightarrow\quad R_p(\varphi_{d, \varepsilon}) \;=\; \mathbf{1}!\;} \tag{1.3}$$
2. **(Tame Primes $p \nmid d$ — Exact Modular-Orbit Carry Collapse):** *Write the unique $p$-adic expansion $-\frac{1}{d} = \sum_{j=0}^\infty c_j p^j \in \mathbb{Z}_p$ ($0 \le c_j \le p - 1$), its truncations $k_r := \sum_{j=0}^{r-1} c_j p^j \in \{0, \dots, p^r - 1\}$, and its modular remainders*
   $$q_j \;:=\; \bigl(p^{-j} \bmod d\bigr) \;\in\; \{1, 2, \dots, d - 1\} \qquad (j \ge 0,\;\; q_0 = 1), \tag{1.4}$$
   *which satisfy $d c_j + q_j = p q_{j+1}$ and $k_r = \frac{q_r p^r - 1}{d}$. Then in base-$p$ addition of $k_r + k_r$, the exact carry $\gamma_j \in \{0, 1\}$ out of digit position $j - 1$ into position $j$ obeys — **WITHOUT ANY SMALL-PRIME EXCEPTION** —*
   $$\boxed{\;\gamma_j \;=\; \left\lfloor \frac{2 k_j}{p^j} \right\rfloor \;=\; \mathbf{1}\!\left[q_j > \frac{d}{2}\right] \;=\; \mathbf{1}\!\left[\bigl(p^{-j} \bmod d\bigr) > \frac{d}{2}\right] \qquad (\forall\, j \ge 1).\;} \tag{1.5}$$
3. **(Exact First-Failure Degree $m_{\min}(H_{d, \varepsilon}, p) = p^{r_*(d, p)}$):** *Define the first half-interval hitting time of the inverse-Frobenius orbit $\langle p^{-1} \rangle \bmod d$:*
   $$\boxed{\;r_*(d, p) \;:=\; \min\left\{r \ge 1 \;:\; \bigl(p^{-r} \bmod d\bigr) < \frac{d}{2}\right\} \;\in\; \bigl[1,\, \operatorname{ord}_d(p)\bigr].\;} \tag{1.6}$$
   *Then $r_*(d, p)$ is ALWAYS finite, depends **strictly and exclusively on $p \bmod d$**, and satisfies unconditionally:*
   $$\boxed{\;s_*(H_{d, \varepsilon}, p) \;=\; r_*(d, p) - 1, \qquad m_{\min}\bigl(H_{d, \varepsilon}, p\bigr) \;=\; p^{\,r_*(d, p)}, \qquad v_p\bigl(\widetilde{L}_{p^{r_*(d, p)}}(\mathcal{D}_{d, \varepsilon})\bigr) \;=\; \mathbf{1}!\;} \tag{1.7}$$
4. **(Kummer Carry-Ripple Trap — `[NULL]` for Naive High-Digit Counting):** *Because the carry automaton $\gamma_{j+1} = \lfloor (2 c_j + \gamma_j)/p \rfloor$ has threshold $c_j \ge \frac{p+1}{2}$ when $\gamma_j = 0$ but **$c_j \ge \frac{p-1}{2}$ when $\gamma_j = 1$**, the naive stopping time $r_{\mathrm{naive}}(d, p) := \min\{r \ge 1 : c_{r-1} \le (p-1)/2\}$ **STRICTLY UNDERESTIMATES** $r_*(d, p)$ whenever a propagating middle digit $c_{r-1} = (p-1)/2$ receives an incoming carry $\gamma_{r-1} = 1$ (which occurs for $p < d$, e.g. at $(d, p) \in \{(7, 3), (11, 7), (17, 11), (19, 3)\}$).*

*Proof.*
**(1)** If $p \mid d$, then $d n + 1 \equiv 1 \pmod p$ for all $n \ge 0$, so $v_p(d n + 1) = 0 \le v_p\binom{2n}{n}$, giving $p$-freeness and $R_p(\varphi_{d, \varepsilon}) \ge 1$ by Theorem 4.1 of our prior monograph. Moreover, reducing $g_{d, \varepsilon}(u) = \sum_{n \ge 0} \frac{\binom{-1/2}{n}\varepsilon^n}{d n + 1} u^{d n + 1}$ termwise mod $p$ yields $g_{d, \varepsilon}(u) \equiv u (1 + \varepsilon u^d)^{-1/2} \pmod p$. Substituting $u = \varphi_{d, \varepsilon}(t)$ into $g_{d, \varepsilon}(u) = t$ and squaring gives $t^2(1 + \varepsilon \varphi_{d, \varepsilon}(t)^d) \equiv \varphi_{d, \varepsilon}(t)^2 \pmod p$ in $\mathbb{F}_p[[t]]$. If $\varphi_{d, \varepsilon}(t) \bmod p$ were a polynomial of degree $m \ge 1$, the LHS would have degree $2 + d m$ while the RHS has degree $2 m < 2 + d m$, contradiction. Thus infinitely many coefficients of $\varphi_{d, \varepsilon}$ are $p$-adic units, proving $R_p(\varphi_{d, \varepsilon}) = 1$!

**(2)** Since $q_0 = 1$ and $p q_{j+1} = d c_j + q_j$, induction gives $1 \le q_j \le d - 1$ (as $0 < \frac{0 + 1}{p} \le q_{j+1} \le \frac{d(p-1) + d - 1}{p} = d - \frac{1}{p}$) and $p q_{j+1} \equiv q_j \pmod d$, so $q_j = (p^{-j} \bmod d)$. Summing $d c_j p^j = (p q_{j+1} - q_j) p^j$ telescopically over $0 \le j < r$ gives $d k_r = q_r p^r - 1$, i.e., $k_r = \frac{q_r p^r - 1}{d} \in \{0, \dots, p^r - 1\}$. Because the lowest $j$ base-$p$ digits of $k_r$ form $k_j$, the carry $\gamma_j \in \{0, 1\}$ out of position $j - 1$ when doubling $k_r + k_r$ equals $\lfloor 2 k_j / p^j \rfloor$. Now compute directly:
$$2 k_j \ge p^j \;\Longleftrightarrow\; \frac{2 q_j p^j - 2}{d} \ge p^j \;\Longleftrightarrow\; (2 q_j - d) p^j \ge 2.$$
Because $2 q_j - d$ is an **integer** and $p^j \ge 3 > 2$, $(2 q_j - d) p^j \ge 2$ holds **IF AND ONLY IF** $2 q_j - d \ge 1 \iff q_j > d/2$ (note $2 q_j = d$ is impossible for $d \ge 3$ since $\gcd(q_j, d) = 1$). This proves (1.5) unconditionally for ALL $d \ge 3$ and ALL odd $p \nmid d$!

**(3)** First, $r_*(d, p)$ is finite because $L := \operatorname{ord}_d(p) \ge 1$ gives $q_L = 1 < d/2$ (as $d \ge 3$), so $1 \le r_*(d, p) \le L$.
- *Lower bound ($s_* \ge r_* - 1$):* Take ANY $n \ge 1$ with $v_p\binom{2n}{n} < v_p(d n + 1)$ and set $t := v_p(d n + 1) \ge 1$. Then $d n + 1 \equiv 0 \pmod{p^t} \implies n \equiv -1/d \equiv k_t \pmod{p^t}$, so the lowest $t$ base-$p$ digits of $n$ are $(c_0, \dots, c_{t-1})$. By Kummer's carry theorem (`[CITED]`) and (1.5), the first $t$ carries in $n + n$ are $\gamma_1, \dots, \gamma_t$, hence $v_p\binom{2n}{n} \ge \sum_{j=1}^t \gamma_j = \sum_{j=1}^t \mathbf{1}[q_j > d/2]$. If $t < r_*$, then $q_1, \dots, q_t > d/2$, giving $v_p\binom{2n}{n} \ge t = v_p(d n + 1)$, contradiction! Therefore $t \ge r_*$, and the first $r_* - 1$ carries $\gamma_1, \dots, \gamma_{r_* - 1}$ all equal $1$, forcing $v_p\binom{2n}{n} \ge r_* - 1$. Thus $s_*(d, p) \ge r_*(d, p) - 1$.
- *Upper bound ($s_* \le r_* - 1$):* Set $r := r_*(d, p)$ and take the explicit witness $n_* := k_r = \frac{q_r p^r - 1}{d} \in \{1, \dots, p^r - 1\}$ ($n_* \ge 1$ since $q_r p^r \ge 3 > 1$). Then $d n_* + 1 = q_r p^r$ has $v_p(d n_* + 1) = r + v_p(q_r) \ge r$. Because $n_* < p^r$, all digits of $n_*$ at positions $\ge r$ are $0$; by definition of $r_*$, $\gamma_1 = \dots = \gamma_{r-1} = 1$ while $\gamma_r = \mathbf{1}[q_r > d/2] = 0$, so NO carry propagates into position $\ge r$. Hence $v_p\binom{2 n_*}{n_*} = r - 1 < r \le v_p(d n_* + 1)$, proving $s_* = r_* - 1$ and (1.7)!

**(4)** Direct verification at $(d, p) = (7, 3)$: $-1/7 = (2, 1, 2, 0, 1, 0, \dots)_3$, where $c_0 = 2 \ge 2 \implies \gamma_1 = 1$, then $c_1 = 1 = \frac{3-1}{2}$ gives $2 c_1 + \gamma_1 = 3 \ge 3 \implies \gamma_2 = 1$, then $c_2 = 2 \implies \gamma_3 = 1$, and finally $c_3 = 0 \implies \gamma_4 = 0$, yielding $r_*(7, 3) = 4$ ($m_{\min} = 81$) while $r_{\mathrm{naive}}(7, 3) = 2$! $\blacksquare$

#### Table 1.1 — Certified Carry-Ripple Trap Pairs (`Check 1.1`, 189/189 Exact Orbit Matches)

| Pair $(d, p)$ | Orbit $(p^{-j} \bmod d)_{j=1}^5$ | Base-$p$ digits $(c_0, c_1, c_2, c_3, \dots)$ of $-1/d$ | Exact carries $(\gamma_1, \gamma_2, \gamma_3, \gamma_4, \dots)$ | Naive $r_{\mathrm{naive}}$ (`[NULL]`) | Exact $r_*(d, p)$ & $m_{\min}$ |
|:---:|---|---|---|:---:|:---:|
| **$(7, 3)$** | $(5, 4, 6, 2, 3)$ | $(2, \mathbf{1}, 2, 0, 1, 0, \dots)_3$ | $(1, \mathbf{1}, 1, 0, 0, 0, \dots)$ | $2$ (WRONG) | **$4 \implies m_{\min} = 3^4 = 81$** |
| **$(11, 7)$** | $(8, 9, 6, 4, 10)$ | $(5, 5, \mathbf{3}, 2, \dots)_7$ | $(1, 1, \mathbf{1}, 0, \dots)$ | $3$ (WRONG) | **$4 \implies m_{\min} = 7^4 = 2{,}401$** |
| **$(17, 11)$** | $(14, 9, 7, 13, 15)$ | $(9, \mathbf{5}, 4, \dots)_{11}$ | $(1, \mathbf{1}, 0, \dots)$ | $2$ (WRONG) | **$3 \implies m_{\min} = 11^3 = 1{,}331$** |
| **$(19, 3)$** | $(13, 17, 12, 4, 14)$ | $(2, 2, \mathbf{1}, 0, \dots)_3$ | $(1, 1, \mathbf{1}, 0, \dots)$ | $3$ (WRONG) | **$4 \implies m_{\min} = 3^4 = 81$** |

---

## Part II — Pillar 2: Complete $s = -7$ Genus-3 Atlas ($H_7$ vs. Klein Quartic $X(7)$ / CM $E_{-7}$)

Two celebrated genus-$3$ algebraic curves govern the $s = -7$ ($\mathbb{Q}(\sqrt{-7})$) arithmetic geometry:
1. The **hyperelliptic binomial curve** $H_7 : W^2 = 1 + Y^7$, whose Jacobian has CM by the sextic cyclotomic field $\mathbb{Q}(\zeta_7)$ (containing $\mathbb{Q}(\sqrt{-7})$ as its unique quadratic subfield, fixed by $\langle 2 \rangle \subset (\mathbb{Z}/7\mathbb{Z})^\times$), and
2. The **non-hyperelliptic Klein quartic** $X(7) : x^3 y + y^3 z + z^3 x = 0$ (automorphism group $\mathrm{PSL}_2(\mathbb{F}_7)$ of order $168$), whose Jacobian splits up to isogeny as $\operatorname{Jac}(X(7)) \sim E_{-7}^3$, where $E_{-7}$ is the CM elliptic curve (`49a1`, $j = -3375$, $\operatorname{End}(E_{-7}) = \mathbb{Z}[\frac{1+\sqrt{-7}}{2}]$):
   $$E_{-7} \;:\; y^2 + x y \;=\; x^3 - x^2 - 2 x - 1 \qquad (\Delta = -7^3,\;\; c_4 = 21,\;\; c_6 = 189). \tag{2.1}$$

Comparing their Cartier-delay laws reveals a **dramatic geometric bifurcation** across the 7 residue classes $p \bmod 7$.

### 2.1 Theorem 2.1 — Complete 7-Way $H_7$ Cartier Atlas, Quartic $p^4$ Delay, & Exact 7-Way Radius Law

**Theorem 2.1 (Complete 7-Way $H_7$ Cartier-Delay & Exact $p$-Adic Radius Atlas; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `1.2, 2.1`).**
*On $H_7 : W^2 = 1 + Y^7$, let $H^0(H_7, \Omega^1) = \langle \omega_1 = dY/W,\; \omega_2 = Y dY/W,\; \omega_3 = Y^2 dY/W \rangle$, with $3 \times 3$ Hasse–Witt / Cartier matrix $M_p = \bigl([Y^{ip - j}](1 + Y^7)^{(p-1)/2} \bmod p\bigr)_{1 \le i, j \le 3}$ (so $C(\omega_j) = \sum_{i=1}^3 M_{i,j}\omega_i$). Then for EVERY odd prime $p$:*
1. **(7-Way Exact Delay, $p$-Rank, $a$-Number, & Newton Slopes of $\operatorname{Jac}(H_7)$):**

| Residue $p \bmod 7$ | Sample Primes | $\operatorname{Jac}(H_7)$ Newton Slopes | $p$-rank | $a$-num | Nonzero $(i,j)$ of $M_p$ | $C(\omega_1) = 0$? | Exact $r_*(7, p)$ | Exact $m_{\min}(H_7, p)$ | Exact Radius $R_p(\varphi_{H_7})$ |
|:---:|---|---|:---:|:---:|---|:---:|:---:|:---:|:---:|
| **$p = 7$** | $7$ | Wild / additive | — | — | — | — | $\infty$ | **$\infty$ ($7$-FREE)** | **$1$** |
| **$p \equiv 1$** | $29, 43$ | $\{0^3, 1^3\}$ (ordinary) | $3$ | $0$ | $(1,1),(2,2),(3,3)$ | No | $1$ | $p$ | $p^{-\frac{1}{p - 1}}$ |
| **$p \equiv 4$** | $11, 53$ | $\{\tfrac{1}{3}^3, \tfrac{2}{3}^3\}$ (`[NULL]` delay!) | $0$ | $2$ | $(2,1)$ | No | $1$ | $p$ | $p^{-\frac{1}{2 p - 1}}$ |
| **$p \equiv 5$** | $5, 19, 47$ | $\{\tfrac{1}{2}^6\}$ (supersing., `[NULL]`!) | $0$ | $1$ | $(2,3),(3,1)$ | No | $1$ | $p$ | $p^{-\frac{1}{3 p - 1}}$ |
| **$p \equiv 6$** | $13, 41$ | $\{\tfrac{1}{2}^6\}$ (superspecial) | $0$ | $3$ | $\emptyset$ ($M_p = 0$) | **Yes** | $2$ | **$p^2$** | $p^{-\frac{1}{p^2 - 1}}$ |
| **$p \equiv 2$** | $23, 37$ | $\{\tfrac{1}{3}^3, \tfrac{2}{3}^3\}$ ($p$-rank $0$) | $0$ | $2$ | $(1,2)$ | **Yes** | $2$ | **$p^2$** | $p^{-\frac{1}{2 p^2 - 1}}$ |
| **$p \equiv 3$** | **$3, 17, 31$** | $\{\tfrac{1}{2}^6\}$ (supersing., $a = 1$) | $0$ | $1$ | $(1,3),(3,2)$ | **Yes** | **$4$** | **$\mathbf{p^4}$ (QUARTIC!)** | **$\mathbf{p^{-\frac{1}{2 p^4 - 1}}}$** |

2. **(Quartic $p^4$ Delay & Exact $p$-Adic Radius Boost at $p \equiv 3 \pmod 7$):** *At $p \equiv 3 \pmod 7$, $m_{\min}(H_7, p) = p^4$ ($p = 3 \to 81$, $p = 17 \to 83{,}521$, $p = 31 \to 923{,}521$), while the curve inverse $\varphi_{H_7}(t)$ has exact radius $R_p(\varphi_{H_7}) = p^{-\frac{1}{2 p^4 - 1}}$ (`[NUMERICAL]`: $R_3 = 3^{-1/161} \approx 0.993200$ vs. $R_3(\exp_3) = 0.577350$; $R_{17} = 17^{-1/167041} \approx 0.99998304$). At $p = 3$, $\varphi_{H_7}(t)$ is $3$-integral through degree $161$ and hits its first pole at degree $162 = 2 \cdot 3^4$ ($v_3(\varphi_{162}) = -1$), which propagates downward (Tier 3) to $m_{\min}(\mathcal{D}_{H_7}, 3) = 81 = 3^4$ ($v_3(b_{81}) = -1$)!*

*Proof.*
For $p \neq 7$, $r_*(7, p)$ follows immediately from Theorem 1.1 using the exact orbits of $q_j = (p^{-j} \bmod 7)$:
- $p \equiv 1$: $(1)$; $p \equiv 4$: $(2, 4, 1)$; $p \equiv 5$: $(3, 2, 6, 4, 5, 1)$; $p \equiv 6$: $(6, 1)$; $p \equiv 2$: $(4, 2, 1)$; $p \equiv 3$: $(5, 4, 6, 2, 3, 1)$ (giving $q_1, q_2, q_3 \in \{5, 4, 6\} > 3.5$ and $q_4 = 2 < 3.5 \implies r_* = 4$!).
For $M_p$, entry $M_{i, j} = \binom{(p-1)/2}{(i p - j)/7} \bmod p$ is nonzero iff $7 \mid (i p - j)$ AND $0 \le \frac{i p - j}{7} \le \frac{p-1}{2}$ (which by Lucas's theorem is equivalent to $i p - j \equiv 0 \pmod 7$ and $i p - j \le \frac{7(p-1)}{2}$); checking all 9 pairs $(i, j) \in \{1, 2, 3\}^2$ for each $p \bmod 7$ reproduces the exact sparsity table above, showing $C(\omega_1) = 0 \iff r_*(7, p) \ge 2 \iff p \equiv 2, 3, 6 \pmod 7$! The Newton slopes of $\operatorname{Jac}(H_7)$ follow from the Shimura–Taniyama formula (`[CITED]`) on the CM type $\Phi = \{1, 2, 3\} \subset (\mathbb{Z}/7\mathbb{Z})^\times$: at $p \equiv 2, 4 \pmod 7$, the decomposition subgroup $\langle 2 \rangle = \{1, 2, 4\}$ intersects $\Phi$ in $\{1, 2\}$ (fraction $2/3$) and its conjugate $\{3, 5, 6\}$ in $\{3\}$ (fraction $1/3$), giving slopes $\{\tfrac{1}{3}^3, \tfrac{2}{3}^3\}$ ($p$-rank $0$, neither ordinary nor supersingular!). Finally, for the exact Newton-polygon slope $\lambda_p(g_{H_7}) = \sup_{n \ge 1} \frac{(v_p(7n+1) - v_p\binom{2n}{n})_+}{7 n}$: at $p \equiv 3 \pmod 7$, $r = 1, 2, 3$ have deficit $0$, $r = 4$ achieves deficit $1$ at $7 n_* + 1 = 2 p^4$ (slope $\frac{1}{2 p^4 - 1}$), $r = 5$ has $q_5 = 3$ (deficit $2$ at $3 p^5$ for $p \ge 17$, or merges into $r = 6$ at $p = 3$), and $r = 6$ has deficit $3$ at $p^6$ with $\frac{3}{p^6 - 1} < \frac{1}{2 p^4 - 1}$ even at $p = 3$ ($\frac{3}{728} < \frac{1}{161}$!); all higher periods $6k + j$ ($k \ge 1$) have deficit $\le 3k + 2$ and denominator $\ge p^{6k} - 1$, strictly below $\frac{1}{2 p^4 - 1}$. The identical dominance check across the remaining 5 residue classes and the $p$-adic Weierstrass Preparation zero-obstruction argument (`[CITED]`, Theorem 4.1 of our prior monograph) yield exact equality for all 7 radii! $\blacksquare$

---

### 2.2 Theorem 2.2 — Klein Quartic $X(7)$ Lagrange–Kummer Trinomial Dichotomy & CM Elliptic Factor $E_{-7}$

**Theorem 2.2 (Non-Hyperelliptic Klein Quartic $X(7)$ Exact Trinomial Law & CM $E_{-7}$ Formal-Group Dichotomy; `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]`, Checks `2.2–2.3`).**
1. **(Klein Quartic $X(7) : x^3 y + y^3 + x = 0$ — Exact Lagrange-Inversion Formula & Trinomial Carry Law):** *At the smooth rational inflection point $(x, y) = (0, 0)$ with local uniformizer $y$ ($x(y) = -y^3 + y^{10} - 3 y^{17} + \dots \in \mathbb{Z}[[y]]$), the canonical holomorphic differential $\omega_1 := \frac{dy}{1 + 3 x^2 y} \in H^0(X(7), \Omega^1)$ has the **EXACT** power-series expansion*
   $$\boxed{\;\omega_1(y) \;=\; \sum_{n=0}^\infty (-1)^n \binom{3n}{n}\, y^{7n}\, dy, \qquad g_{X(7), \omega_1}(y) \;=\; \sum_{n=0}^\infty \frac{(-1)^n \binom{3n}{n}}{7n + 1}\, y^{7n + 1}.\;} \tag{2.2}$$
   *For EVERY prime $p \ge 3$ with $p \neq 7$ and EVERY $j \ge 1$, setting $q_j := (p^{-j} \bmod 7)$ and $k_j := \frac{q_j p^j - 1}{7}$, the exact $j$-th base-$p$ carry $\delta_j$ in Kummer's addition $k_j + (2 k_j)$ for $\binom{3 k_j}{k_j}$ obeys the **EXACT Legendre-character identity**:*
   $$\boxed{\;\delta_j \;=\; \left\lfloor \frac{3 k_j}{p^j} \right\rfloor - \left\lfloor \frac{2 k_j}{p^j} \right\rfloor \;=\; \frac{1 - \chi_{-7}(q_j)}{2} \;=\; \frac{1 - \chi_{-7}(p)^j}{2} \;\in\; \{0, 1\},\;} \tag{2.3}$$
   *where $\chi_{-7}(a) = \bigl(\frac{a}{7}\bigr) \in \{\pm 1\}$ ($+1$ for $a \in \{1, 2, 4\}$, $-1$ for $a \in \{3, 5, 6\}$). Consequently, unconditionally for **EVERY prime $p \ge 2$** (including $p = 2$):*
   $$\boxed{\;m_{\min}\bigl(X(7)_{\omega_1},\, p\bigr) \;=\; \begin{cases} \infty \;\;(7\text{-FREE }\forall m \ge 1,\; R_7 = 1) & \text{if } p = 7, \\[4pt] p & \text{if } \chi_{-7}(p) = +1 \;\;(p \equiv 1, 2, 4 \pmod 7:\; 2, 11, 23, 29, \dots), \\[4pt] \mathbf{p^2} & \text{if } \chi_{-7}(p) = -1 \;\;(p \equiv 3, 5, 6 \pmod 7:\; 3, 5, 13, 17, 19, 31, \dots). \end{cases}\;} \tag{2.4}$$
   *Because $X(7)$ has genus $3$, the 1D formal law of $\omega_1$ is **Tier 3** (exhibiting downward pole propagation: at $p = 3$, $g_{X(7), \omega_1}$ first fails at $y^{36}$ with $v_3 = -1$, propagating down to $m_{\min} = 9 = 3^2$, $v_3(b_9) = -1$, Check `2.2`)!*
2. **(CM Elliptic Factor $E_{-7} : y^2 + xy = x^3 - x^2 - 2x - 1$, `49a1`, $j = -3375$ — Tier-2 Formal Group & Exact Dichotomy):** *In Tate formal-group coordinates $z = -x/y$ at infinity, the invariant differential $\omega_{E_{-7}}(z) = (1 + z - z^3 - 5 z^4 - 12 z^5 - 14 z^6 - 3 z^7 + 42 z^8 + \dots)\, dz \in \mathbb{Z}[[z]]\, dz$ defines an integral formal group law $\widehat{E}_{-7}$ over $\mathbb{Z}$ (**Tier 1** at $p = 7$; **Tier 2** with **ZERO downward propagation** at every $p \neq 7$), satisfying unconditionally for EVERY prime $p \ge 2$:*
   $$\boxed{\;m_{\min}\bigl(\mathcal{D}_{E_{-7}},\, p\bigr) \;=\; \begin{cases} \infty \;\;(7\text{-FREE, Tier 1, } R_7 = 1) & \text{if } p = 7 \;\;(\text{additive reduction, } a_{7k} = 0), \\[4pt] p \;\;(\text{height } 1,\; R_p = p^{-\frac{1}{p - 1}}) & \text{if } \chi_{-7}(p) = +1 \;\;(\text{ordinary, } a_p \neq 0), \\[4pt] \mathbf{p^2} \;\;(\text{height } 2,\; \mathbf{R_p = p^{-\frac{1}{p^2 - 1}}}) & \text{if } \chi_{-7}(p) = -1 \;\;(\text{supersingular, } a_p = 0)!\; \end{cases}\;} \tag{2.5}$$

*Proof.*
**(1)** Setting $u := -y^3$, the curve equation reads $x + y x^3 = u$. Differentiating w.r.t. $u$ (holding $y$ fixed) gives $\frac{\partial x}{\partial u} = \frac{1}{1 + 3 x^2 y}$. Applying Lagrange Inversion (`[CITED]`) to $f(x) = x(1 + y x^2) = u$:
$$[u^{2n+1}]\, x(u) \;=\; \frac{1}{2n+1}[t^{2n}](1 + y t^2)^{-(2n+1)} \;=\; \frac{1}{2n+1}\binom{-(2n+1)}{n} y^n \;=\; \frac{(-1)^n}{2n+1}\binom{3n}{n} y^n,$$
with $[u^{2n}] x(u) = 0$. Differentiating w.r.t. $u$ and substituting $u = -y^3$ gives $\frac{1}{1 + 3 x^2 y} = \sum_{n \ge 0} (-1)^n \binom{3n}{n} y^n (-y^3)^{2n} = \sum_{n \ge 0} (-1)^n \binom{3n}{n} y^{7n}$, proving (2.2)!
For (2.3), by Kummer's theorem (`[CITED]`), $v_p\binom{3n}{n}$ equals the number of base-$p$ carries in adding $n + (2n)$. For any integers $a, b$ and $M = p^j$, $a + (b \bmod M) = a + b - M\lfloor b/M \rfloor$, so the carry out of digit $j - 1$ in $a + b$ is $\lfloor \frac{a + (b \bmod M)}{M} \rfloor = \lfloor \frac{a + b}{M} \rfloor - \lfloor \frac{b}{M} \rfloor$. Setting $a = k_j = \frac{q_j p^j - 1}{7}$ and $b = 2 k_j$ ($p^j \ge 3$, so $0 < \frac{2}{p^j} < \frac{3}{p^j} \le 1$):
$$\delta_j \;=\; \left\lfloor \frac{3 q_j - 3/p^j}{7} \right\rfloor - \left\lfloor \frac{2 q_j - 2/p^j}{7} \right\rfloor \;=\; \begin{cases} 0 - 0 = 0 & (q_j = 1, 2), \\ 1 - 0 = 1 & (q_j = 3), \\ 1 - 1 = 0 & (q_j = 4), \\ 2 - 1 = 1 & (q_j = 5, 6), \end{cases}$$
which equals $\frac{1 - \chi_{-7}(q_j)}{2} = \frac{1 - \chi_{-7}(p)^j}{2}$ identically! (Even at the boundary $p = 3, j = 1, q_1 = 5$: $\lfloor (15 - 1)/7 \rfloor - \lfloor (10 - 2/3)/7 \rfloor = 2 - 1 = 1$!)
- If $p = 7$, $7n + 1 \equiv 1 \pmod 7 \implies 7$-free!
- If $p = 2$: $n = 1$ gives $7(1) + 1 = 8$ ($v_2 = 3$) while $\binom{3}{1} = 3$ ($v_2 = 0 < 3$), so $s_* = 0 \implies m_{\min} = 2$.
- If $p \ge 3$ and $\chi_{-7}(p) = +1$: $q_1 \in \{1, 2, 4\} \implies \delta_1 = 0$; at $n_* = k_1 = \frac{q_1 p - 1}{7}$, $k_1 < p$ and $\lfloor 2 k_1 / p \rfloor \le 1 < p$, so adding $k_1 + 2 k_1$ has ZERO carries at every position $\ge 1$ as well, yielding $v_p\binom{3 k_1}{k_1} = 0 < 1 \le v_p(7 k_1 + 1) \implies s_* = 0 \implies m_{\min} = p$!
- If $p \ge 3$ and $\chi_{-7}(p) = -1$: $\delta_1 = 1$ forces $v_p\binom{3n}{n} \ge 1$ whenever $p \mid (7n + 1)$ (so $s_* \ge 1$), while $\delta_2 = 0$ at $q_2 \in \{1, 2, 4\}$ gives witness $n_* = k_2 = \frac{q_2 p^2 - 1}{7}$ with $7 n_* + 1 = q_2 p^2$ ($v_p \ge 2$) and exact carries $v_p\binom{3 k_2}{k_2} = 1 < 2$ (as $\lfloor 2 k_2 / p^2 \rfloor \le 1 < p$ adds zero higher carries!), proving $s_* = 1 \implies m_{\min} = p^2$!

**(2)** By Honda's theorem (`[CITED]`), the formal group $\widehat{E}_{-7}$ over $\mathbb{Z}$ is strictly isomorphic over $\mathbb{Z}$ to the $L$-series formal group with logarithm $L(u) = \sum_{n=1}^\infty \frac{a_n}{n} u^n$, where $L(E_{-7}, s) = \sum a_n n^{-s}$ is the Hecke $L$-function of the grossencharacter of $\mathbb{Q}(\sqrt{-7})$ of conductor $(\sqrt{-7})$. At $p = 7$ (additive reduction, Euler factor $1$), $a_{7k} = 0$ for all $k \ge 1$, so $L(u) \in \mathbb{Z}_{(7)}[[u]]$, proving $\widehat{E}_{-7} \cong_{\mathbb{Z}_{(7)}} \widehat{\mathbb{G}}_a$ (**Tier 1, $7$-FREE for ALL $m \ge 1$**)! At good primes $p \neq 7$, CM by $\mathbb{Q}(\sqrt{-7})$ gives ordinary height $1$ ($a_p \not\equiv 0 \pmod p$, $m_{\min} = p$, $R_p = p^{-1/(p-1)}$) iff $\chi_{-7}(p) = +1$, and supersingular height $2$ ($a_p = 0$, $m_{\min} = p^2$, $R_p = p^{-1/(p^2-1)}$) iff $\chi_{-7}(p) = -1$! Check `2.3` certifies $\omega_{E_{-7}}$ through deg $180$ (capturing $p = 13 \to 169$) and exact $c_m(z)$ through $m = 30$ with **ZERO downward propagation**! $\blacksquare$

#### Table 2.1 — Direct Contrast of the Two $s = -7$ Genus-3 Curves ($H_7$ vs. Klein $X(7)$ / $E_{-7}$) Across $p \bmod 7$

| Residue $p \bmod 7$ | $\chi_{-7}(p)$ | $H_7$ (`W^2 = 1 + Y^7`, CM $\mathbb{Q}(\zeta_7)$) | Klein $X(7)_{\omega_1}$ (`x^3y+y^3+x=0`, Tier 3) | CM Elliptic $E_{-7}$ (`49a1`, Tier 2/1) | Headline Contrast |
|:---:|:---:|---|---|---|---|
| $p = 7$ | $0$ | **$7$-FREE** ($R_7 = 1$) | **$7$-FREE** ($R_7 = 1$) | **$7$-FREE** ($R_7 = 1$) | All three wild / $7$-free |
| $p \equiv 1$ ($29, 43$) | $+1$ | $m_{\min} = p$ (ord.) | $m_{\min} = p$ (ord.) | $m_{\min} = p$ (ord.) | All three ordinary |
| **$p \equiv 2$ ($23, 37$)** | **$+1$** | **$m_{\min} = p^2$** (slopes $\{\tfrac{1}{3},\tfrac{2}{3}\}$, $C(\omega_1)=0$) | $m_{\min} = p$ (ord.) | $m_{\min} = p$ (ord.) | **$H_7$ delays while $X(7)/E_{-7}$ is ordinary!** |
| **$p \equiv 3$ ($3, 17, 31$)** | **$-1$** | **$\mathbf{m_{\min} = p^4}$ (QUARTIC!)** | $m_{\min} = p^2$ | $m_{\min} = p^2$ | **$H_7$ doubles delay exponent ($p^2 \to p^4$)!** |
| $p \equiv 4$ ($11, 53$) | $+1$ | $m_{\min} = p$ (slopes $\{\tfrac{1}{3},\tfrac{2}{3}\}$, $C(\omega_1)\neq 0$) | $m_{\min} = p$ (ord.) | $m_{\min} = p$ (ord.) | $H_7$ has $p$-rank $0$ yet zero delay (`[NULL]`) |
| **$p \equiv 5$ ($5, 19, 47$)** | **$-1$** | **$m_{\min} = p$** (supersing., $C(\omega_1)\neq 0$) | **$m_{\min} = p^2$** | **$m_{\min} = p^2$** | **$X(7)/E_{-7}$ delays while $H_7$ fails (`[NULL]`)!** |
| $p \equiv 6$ ($13, 41$) | $-1$ | $m_{\min} = p^2$ (superspecial) | $m_{\min} = p^2$ | $m_{\min} = p^2$ | All three quadratic $p^2$ delay |

---

## Part III — Pillar 3: Unbounded Prime-Power Cartier-Delay Tower Theorem

Using Theorem 1.1's exact modular-orbit formula $r_*(d, p) = \min\{r \ge 1 : (p^{-r} \bmod d) < d/2\}$, constructing arbitrarily tall prime-power Cartier delays — both at a single prime $p$ and **simultaneously at any finite set of odd primes** — becomes completely elementary and exact.

### 3.1 Theorem 3.1 — Unbounded Prime-Power Tower, Simultaneous Multi-Prime Tower, & Super-Exponential Radius Staircase

**Theorem 3.1 (Unbounded Prime-Power & Multi-Prime Cartier-Delay Tower Theorem; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`, Checks `3.1–3.2`).**
1. **(Explicit Exact Tower $d = p^{R - 1} + 1$):** *For EVERY odd prime $p \ge 3$, EVERY integer $R \ge 2$, and EVERY $\varepsilon \in \{\pm 1\}$, set $d(R, p) := p^{R - 1} + 1$. Then:*
   - *The $p$-adic expansion of $-\frac{1}{p^{R-1}+1}$ is purely periodic of period $2R - 2$ with repeating block*
     $$-\frac{1}{p^{R - 1} + 1} \;=\; \bigl(\underbrace{p - 1,\; \dots,\; p - 1}_{R - 1},\;\; \underbrace{0,\; \dots,\; 0}_{R - 1}\bigr)_{\!p}^{\!\infty}; \tag{3.1}$$
   - *The exact witness is $n_* = p^{R - 1} - 1$ ($d n_* + 1 = p^{2R - 2}$, $v_p\binom{2n_*}{n_*} = R - 1$, deficit $= R - 1$);*
   - *Unconditionally, the exact first-failure degree and exact $p$-adic convergence radius are:*
     $$\boxed{\;r_*\bigl(p^{R - 1} + 1,\, p\bigr) \;=\; R, \qquad m_{\min}\bigl(H_{p^{R-1}+1,\, \varepsilon},\, p\bigr) \;=\; p^R, \qquad R_p\bigl(\varphi_{H_{p^{R-1}+1,\, \varepsilon}}\bigr) \;=\; p^{-\frac{R - 1}{p^{2R - 2} - 1}} \;\longrightarrow\; 1^-!\;} \tag{3.2}$$
2. **(Simultaneous Multi-Prime Unbounded Tower):** *For ANY finite set of odd primes $S = \{p_1, \dots, p_k\}$ and ANY integer $R \ge 2$, set $d_S(R) := 1 + \prod_{i=1}^k p_i^{R - 1}$. Then **SIMULTANEOUSLY** for EVERY $p_i \in S$:*
   $$\boxed{\;r_*\bigl(d_S(R),\, p_i\bigr) \;\ge\; R \qquad\text{AND}\qquad m_{\min}\bigl(H_{d_S(R),\, \varepsilon},\, p_i\bigr) \;\ge\; p_i^R!\;} \tag{3.3}$$
3. **(Quartic Boosted-Annulus Certification of $H_7$ at $p = 3$ $\bmod\, 3^{50}$):** *Writing $\varphi_{H_7}(t) = t\cdot H(t^7)$, strictly inside the quartic boosted annulus $R_3(\exp_3) = 3^{-1/2} \approx 0.5774 < |t|_3 = 3^{-1/7} \approx 0.8548 < 3^{-1/161} \approx 0.9932 = R_3(\varphi_{H_7})$ at $t = 3^{1/7}$ ($w = t^7 = 3 \in \mathbb{Q}_3$), $H(3) \equiv 319 \pmod{3^6}$ is certified **$\bmod\, 3^{50}$** by three independent checks: Hensel lifting on $g_{H_7}(t H(3))/t = 1$, direct shifted-series evaluation $U(x) = H(3x) \in 1 + x\mathbb{Z}_3[[x]]$, and the exact ODE $(H(3) + 21 H'(3))^2 \equiv 1 + 3 H(3)^7 \pmod{3^{50}}$ (Check `3.2`)!*

*Proof.*
**(1)** By geometric series in $\mathbb{Z}_p$:
$$-\frac{1}{p^{R - 1} + 1} \;=\; \frac{p^{R - 1} - 1}{1 - p^{2R - 2}} \;=\; (p^{R - 1} - 1)\sum_{m=0}^\infty p^{(2R - 2)m},$$
whose base-$p$ digits are literally $(R - 1)$ copies of $p - 1$ followed by $(R - 1)$ copies of $0$, proving (3.1). Equivalently, $p^{R-1} \equiv -1 \pmod{p^{R-1}+1}$ gives $q_j = (p^{R-1}+1) - p^{R-1-j} > \frac{p^{R-1}+1}{2}$ for $1 \le j \le R - 1$ (since $p \ge 3 \implies p^{R-1-j} \le p^{R-2} < \frac{p^{R-1}+1}{2}$) and $q_R = p^{R-2} < \frac{p^{R-1}+1}{2}$, so $r_* = R$ and $m_{\min} = p^R$ by Theorem 1.1! Moreover, $n_* = \frac{q_R p^R - 1}{p^{R-1}+1} = \frac{p^{2R-2}-1}{p^{R-1}+1} = p^{R-1} - 1$ is the smallest $n \ge 1$ with $v_p(d n + 1) \ge R$, achieving deficit $R - 1$ at $d n_* + 1 = p^{2R-2}$ (slope $\frac{R - 1}{p^{2R - 2} - 1}$). For any $t = (2R-2)m + u$ ($m \ge 1, 0 \le u < 2R-2$), the deficit is at most $(R-1)m + \max(0, u - (R-1))$ while $d n \ge p^{(2R-2)m + u} - 1$, whose ratio is strictly smaller than $\frac{R - 1}{p^{2R - 2} - 1}$ for all $(m, u) \neq (1, 0)$. Hence the Newton polygon of $g_{d, \varepsilon}$ has unique steepest first segment from $(1, 0)$ to $(p^{2R - 2}, -(R - 1))$, and $p$-adic Weierstrass Preparation (`[CITED]`) yields exact radius $R_p = p^{-\frac{R - 1}{p^{2R - 2} - 1}}$!

**(2)** Set $N := \prod_{i=1}^k p_i^{R - 1}$ so $d_S(R) = N + 1$. For EVERY $p_i \in S$ and EVERY $1 \le j \le R - 1$, $p_i^j \mid N$, so $p_i^j \cdot (-N / p_i^j) = -N \equiv 1 \pmod{N + 1}$. Therefore
$$q_j(p_i) \;=\; \bigl(p_i^{-j} \bmod (N + 1)\bigr) \;=\; (N + 1) - \frac{N}{p_i^j} \;\ge\; (N + 1) - \frac{N}{3} \;=\; \frac{2N + 3}{3} \;>\; \frac{N + 1}{2},$$
forcing $q_1(p_i), \dots, q_{R-1}(p_i) > d_S(R)/2$, hence $r_*(d_S(R), p_i) \ge R$ for ALL $p_i \in S$ simultaneously! $\blacksquare$

#### Table 3.1 — Exact Super-Exponential Radius Staircase ($d = 3^{R-1} + 1$) & Minimal $d(R, p)$ Atlas (`Checks 3.1–3.2`)

| Delay Exponent $R$ | Explicit Tower $d = 3^{R-1} + 1$ ($p = 3$) | Exact $m_{\min}$ | Exact Radius $R_3(\varphi)$ (`[NUMERICAL]`) | Minimal $d$ at $p = 3$ (actual $r_*$) | Minimal $d$ at $p = 5$ (actual $r_*$) | Minimal $d$ at $p = 7$ (actual $r_*$) |
|:---:|---:|---:|---|:---:|:---:|:---:|
| **$R = 2$** | $d = 4$ ($E_i$) | $9 = 3^2$ | $3^{-1/8} \approx 0.8716855$ | $d = 4$ ($r_* = 2$) | $d = 3$ ($r_* = 2$) | $d = 4$ ($r_* = 2$) |
| **$R = 3$** | $d = 10$ ($H_{10}$) | $27 = 3^3$ | $3^{-1/40} \approx 0.9729084$ | $d = 7$ ($r_* = 4$) | $d = 13$ ($r_* = 3$) | $d = 5$ ($r_* = 3$) |
| **$R = 4$** | $d = 28$ ($H_{28}$) | $81 = 3^4$ | $3^{-3/728} \approx 0.9954830$ | **$d = 7$ ($r_* = 4$)** | $d = 18$ ($r_* = 4$) | $d = 11$ ($r_* = 4$) |
| **$R = 5$** | $d = 82$ ($H_{82}$) | $243 = 3^5$ | $3^{-1/1640} \approx 0.9993303$ | **$d = 25$ ($r_* = 5$)** | **$d = 41$ ($r_* = 8$!)** | **$d = 29$ ($r_* = 6$!)** |
| **$R = 6$** | $d = 244$ ($H_{244}$) | $729 = 3^6$ | $3^{-5/59048} \approx 0.9999070$ | $d = 46$ ($r_* = 6$) | $d = 41$ ($r_* = 8$) | $d = 29$ ($r_* = 6$) |
| **$R = 7$** | $d = 730$ ($H_{730}$) | $2{,}187 = 3^7$ | $3^{-6/531440} \approx 0.9999876$ | $d = 73$ ($r_* = 7$) | $d = 41$ ($r_* = 8$) | **$d = 81$ ($r_* = 8$!)** |

---

## Part IV — Pillar 4: Universal Exact $\frac{1}{2}$ Density Conservation, Sharp `[NULL]` Obstruction, & Dirichlet Class-Number Formula

Because Theorem 1.1 proves that $r_*(d, p)$ depends **exclusively** on $p \bmod d \in (\mathbb{Z}/d\mathbb{Z})^\times$, Dirichlet's Theorem on Primes in Arithmetic Progressions (`[CITED]`) yields exact rational formulas for the asymptotic Dirichlet densities
$$\delta_{\ge k}(d) \;:=\; \lim_{X \to \infty} \frac{\#\{p \le X : r_*(d, p) \ge k\}}{\pi(X)} \;=\; \frac{1}{\varphi(d)}\,\#\Bigl\{a \in (\mathbb{Z}/d\mathbb{Z})^\times : r_*(d, a) \ge k\Bigr\}, \qquad \mathbb{E}\bigl[r_*(d, p)\bigr] \;=\; \sum_{k=1}^\infty \delta_{\ge k}(d). \tag{4.1}$$

### 4.1 Theorem 4.1 — Universal $\frac{1}{2}$ Conservation Law, Global `[NULL]` Ceiling, & Exact Class-Number Formula for $\delta_{\ge 3}(d)$

**Theorem 4.1 (Exact $\frac{1}{2}$ Conservation Law, Sharp Global Obstruction, & Dirichlet Class-Number Formula; `[PROVED (unconditional)]` + `[CITED]` + `[PROVED (computer-assisted)]`, Checks `4.1–4.2`).**
1. **(Universal Exact $\frac{1}{2}$ Density Conservation Law & Sharp `[NULL]` Global Ceiling):** *For **EVERY** integer $d \ge 3$ (prime or composite, unconditionally, NOT merely asymptotically as $d \to \infty$!):*
   $$\boxed{\;\delta_{\ge 2}(d) \;=\; \mathbf{\frac{1}{2}} \qquad \bigl(\forall\, d \ge 3\bigr)!\;} \tag{4.2}$$
   *In particular, while the ordinary class $p \equiv 1 \pmod d$ already forces $\delta_{\ge 2}(d) \le 1 - \frac{1}{\varphi(d)} < 1$, the true global obstruction is **strictly sharper**: **NO** fixed binomial hyperelliptic curve $H_{d, \varepsilon}$ ($d \ge 3$) can ever achieve $m_{\min} \ge p^2$ on more than **exactly $50\%$** of primes!*
2. **(Exact Square-Half Formula for $\delta_{\ge 3}(d)$ & Square-Vanishing Characterization):** *For EVERY integer $d \ge 3$:*
   $$\boxed{\;\delta_{\ge 3}(d) \;=\; \frac{1}{2}\cdot \frac{1}{\varphi(d)}\,\#\Bigl\{x \in (\mathbb{Z}/d\mathbb{Z})^\times \;:\; (x^2 \bmod d) > \frac{d}{2}\Bigr\}.\;} \tag{4.3}$$
   *Consequently, $\delta_{\ge 3}(d) = 0$ (i.e., $m_{\min}(H_{d, \varepsilon}, p) \le p^2$ for ALL odd $p \nmid d$) **IF AND ONLY IF** every square in $(\mathbb{Z}/d\mathbb{Z})^\times$ lies in $(0, d/2)$ — which holds for all $d$ with Carmichael exponent $\lambda(d) \le 2$ ($d \in \{3, 4, 6, 8, 12, 24\}$) as well as $d \in \{15, 20\}$ (where squares are $\{1, 4\}$ and $\{1, 9\}$)!*
3. **(Exact Dirichlet Class-Number Formula for Prime $d \ge 5$):** *For **EVERY** odd prime $d \ge 5$:*
   $$\boxed{\;\delta_{\ge 3}(d) \;=\; \begin{cases} \mathbf{\dfrac{1}{4}} & \text{if } d \equiv 1 \pmod 4, \\[12pt] \mathbf{\dfrac{1}{4} \;-\; \dfrac{\bigl(2 - \bigl(\tfrac{2}{d}\bigr)\bigr)\, h(-d)}{2(d - 1)}} \;<\; \dfrac{1}{4} & \text{if } d \equiv 3 \pmod 4,\; \end{cases}\;} \tag{4.4}$$
   *where $h(-d) \ge 1$ is the class number of the imaginary quadratic field $\mathbb{Q}(\sqrt{-d})$ and $\bigl(\tfrac{2}{d}\bigr) = (-1)^{(d^2-1)/8}$. In particular, $\delta_{\ge 3}(d) \to \frac{1}{4}$ along primes $d \to \infty$ (since $h(-d) = O(\sqrt{d}\log d)$), whereas composite moduli can **EXCEED $\frac{1}{4}$** (e.g., $\delta_{\ge 3}(14) = \frac{1}{3} > \frac{1}{4}$) and expected delay exponents can **EXCEED $2$** (e.g., $\mathbb{E}[r_*(41, p)] = \frac{87}{40} = 2.175 > 2$)!*

*Proof.*
**(1)** By Theorem 1.1, $r_*(d, a) \ge 2 \iff (a^{-1} \bmod d) > d/2$. Since $a \mapsto a^{-1} \bmod d$ is a bijection on $(\mathbb{Z}/d\mathbb{Z})^\times$, $\delta_{\ge 2}(d) = \frac{1}{\varphi(d)} \#\{x \in (\mathbb{Z}/d\mathbb{Z})^\times : x > d/2\}$. The negation map $x \mapsto d - x$ is a **fixed-point-free involution** on $(\mathbb{Z}/d\mathbb{Z})^\times$ (for $d \ge 3$, $x = d - x \implies 2 x = d \implies \gcd(x, d) = d/2 > 1$, impossible!) that exchanges $\{x \in (\mathbb{Z}/d\mathbb{Z})^\times : x < d/2\}$ with $\{x \in (\mathbb{Z}/d\mathbb{Z})^\times : x > d/2\}$. Therefore **exactly half** of all units exceed $d/2$, proving $\delta_{\ge 2}(d) = \frac{1}{2}$ identically for EVERY $d \ge 3$!

**(2)** Similarly, $r_*(d, a) \ge 3 \iff x := a^{-1} \bmod d$ satisfies BOTH $x > d/2$ AND $(x^2 \bmod d) > d/2$. Because $(d - x)^2 \equiv x^2 \pmod d$, the fixed-point-free involution $x \mapsto d - x$ preserves the subset $S_{\mathrm{high}} := \{x \in (\mathbb{Z}/d\mathbb{Z})^\times : (x^2 \bmod d) > d/2\}$ while swapping $x < d/2$ with $x > d/2$. Hence exactly half of $S_{\mathrm{high}}$ satisfies $x > d/2$, proving (4.3)!

**(3)** Let $d \ge 5$ be prime, and let $R_+ := \#\{\text{QR} \in (0, d/2)\}$, $R_- := \#\{\text{QR} \in (d/2, d)\}$, so $R_+ + R_- = \frac{d-1}{2}$ and (4.3) reads $\delta_{\ge 3}(d) = \frac{R_-}{d - 1}$.
- If $d \equiv 1 \pmod 4$: $-1$ is a quadratic residue mod $d$, so $y \mapsto d - y$ maps quadratic residues to quadratic residues and swaps $(0, d/2) \leftrightarrow (d/2, d)$, forcing $R_- = R_+ = \frac{d - 1}{4} \implies \delta_{\ge 3}(d) = \frac{1}{4}$ identically!
- If $d \equiv 3 \pmod 4$: $-1$ is a quadratic non-residue mod $d$, and by **Dirichlet's Class Number Formula** (`[CITED]` Dirichlet 1839), the excess of quadratic residues in $(0, d/2)$ over $(d/2, d)$ equals
  $$R_+ - R_- \;=\; \sum_{1 \le m < d/2} \left(\frac{m}{d}\right) \;=\; \left(2 - \left(\frac{2}{d}\right)\right) h(-d) \;>\; 0!$$
  Solving $R_+ + R_- = \frac{d-1}{2}$ and $R_+ - R_- = (2 - (\tfrac{2}{d})) h(-d)$ gives $R_- = \frac{d-1}{4} - \frac{(2 - (2/d)) h(-d)}{2}$, and dividing by $d - 1$ yields (4.4)!
Finally, at $d = 14$, the squares in $(\mathbb{Z}/14\mathbb{Z})^\times = \{1, 3, 5, 9, 11, 13\}$ are $\{1, 9, 11\}$ (2 of 3 exceed $7$), giving $\delta_{\ge 3}(14) = \frac{1}{2} \cdot \frac{2}{3} = \frac{1}{3} > \frac{1}{4}$. $\blacksquare$

#### Table 4.1 — Certified Exact Dirichlet Density & Class-Number Atlas (`Checks 4.1–4.2`)

| $d$ | $\varphi(d)$ | $\delta_{\ge 2}(d)$ | $\delta_{\ge 3}(d)$ (exact) | Class-Number Formula ($d \equiv 3 \pmod 4$ prime) | $\delta_{\ge 4}(d)$ | $r_{\max}(d)$ | $\mathbb{E}[r_*(d, p)]$ (`[NUMERICAL]`) |
|:---:|:---:|:---:|:---:|---|:---:|:---:|:---:|
| $3, 4, 6$ | $2$ | $\mathbf{1/2}$ | $0$ | ($\lambda(d) = 2$) | $0$ | $2$ | $3/2$ ($1.5000$) |
| $5$ | $4$ | $\mathbf{1/2}$ | $\mathbf{1/4}$ | prime $1 \pmod 4$ | $0$ | $3$ | $7/4$ ($1.7500$) |
| **$7$** | $6$ | $\mathbf{1/2}$ | **$1/6$** | $\frac{1}{4} - \frac{(2-1)\cdot 1}{12} = \frac{1}{6}$ ($h(-7) = 1$) | $1/6$ | $4$ | $11/6$ ($1.8333$) |
| $8, 12$ | $4$ | $\mathbf{1/2}$ | $0$ | ($\lambda(d) = 2$) | $0$ | $2$ | $3/2$ ($1.5000$) |
| $9$ | $6$ | $\mathbf{1/2}$ | $1/6$ | composite ($3^2$) | $1/6$ | $4$ | $11/6$ ($1.8333$) |
| $10$ | $4$ | $\mathbf{1/2}$ | $1/4$ | composite ($-1 \equiv 3^2$) | $0$ | $3$ | $7/4$ ($1.7500$) |
| **$11$** | $10$ | $\mathbf{1/2}$ | **$1/10$** | $\frac{1}{4} - \frac{(2+1)\cdot 1}{20} = \frac{1}{10}$ ($h(-11) = 1$) | $1/10$ | $4$ | $17/10$ ($1.7000$) |
| $13$ | $12$ | $\mathbf{1/2}$ | $\mathbf{1/4}$ | prime $1 \pmod 4$ | $1/12$ | $4$ | $11/6$ ($1.8333$) |
| **$14$** | $6$ | $\mathbf{1/2}$ | **$\mathbf{1/3 > 1/4}$!** | composite ($2 \cdot 7$: squares $\{1, 9, 11\}$) | $0$ | $3$ | $11/6$ ($1.8333$) |
| $15, 20$ | $8$ | $\mathbf{1/2}$ | $0$ | squares $\subset (0, d/2)$ | $0$ | $2$ | $3/2$ ($1.5000$) |
| $17$ | $16$ | $\mathbf{1/2}$ | $\mathbf{1/4}$ | prime $1 \pmod 4$ | $1/8$ | $5$ | $31/16$ ($1.9375$) |
| **$19$** | $18$ | $\mathbf{1/2}$ | **$1/6$** | $\frac{1}{4} - \frac{(2+1)\cdot 1}{36} = \frac{1}{6}$ ($h(-19) = 1$) | $1/6$ | $4$ | $11/6$ ($1.8333$) |
| **$23$** | $22$ | $\mathbf{1/2}$ | **$2/11$** | $\frac{1}{4} - \frac{(2-1)\cdot 3}{44} = \frac{2}{11}$ ($h(-23) = 3$) | $1/11$ | $4$ | $39/22$ ($1.7727$) |
| **$41$** | $40$ | $\mathbf{1/2}$ | $\mathbf{1/4}$ | prime $1 \pmod 4$ | **$1/5$** | **$8$** | **$\mathbf{87/40 = 2.1750 > 2}$!** |
| $1009$ | $1008$ | $\mathbf{1/2}$ | $\mathbf{1/4}$ | prime $1 \pmod 4$ | $135/1008$ | $12$ | $2048/1008$ ($2.0318$) |

> **Honest `[OPEN]` Frontier Note:** While Theorem 4.1 pins down $\delta_{\ge 2}(d) = \frac{1}{2}$ for all $d \ge 3$ and $\delta_{\ge 3}(d)$ via $h(-d)$ for all primes, determining the exact asymptotic behavior of the higher hitting probabilities $\delta_{\ge k}(d)$ ($k \ge 4$) and the exact extremal constants $\sup_{d \ge 3} \mathbb{E}[r_*(d, p)]$ and $\lim_{d \to \infty} \mathbb{E}[r_*(d, p)]$ (conjecturally $2$ along generic large $d$, matching i.i.d. coin flips $2^{-(k-1)}$, while finite-$d$ resonances like $d = 41$ reach $2.175$) requires exponential-sum equidistribution bounds for short multiplicative orbits $(x, x^2, \dots, x^{k-1}) \bmod d$ and remains strictly **`[OPEN]`**.

---

## Part V — Complete Verification Ledger (`9 / 9 PASSED, 0 FAILED in 4.37s`)

| Check | Pillar | Certified Mathematical Assertion | Exact Observed Outcome | Status |
|---|---|---|---|---|
| `1.1` | 1 | Universal Kummer-Orbit Law across $d \in \{3..19\}$, odd $p \le 53$; Carry-Ripple trap; wild $p \mid d \implies R_p = 1$ | **189 / 189** exact pairs (`0` mismatches); 4 naive-threshold failures certified (`(7,3),(11,7),(17,11),(19,3)`); 6 wild mod-$p$ algebraic checks PASS | **PASS** |
| `1.2` | 1 | Shifted-inverse $b_m(Y)$ exact unit-pole law (6 high-delay pairs) & ambient 3D $\mathcal{D}_{H_7}$ exact $L_m$ ($m \le 16$) | Exact $v_p(b_{p^{r_*}}) = -1$ up to $7^3=343$ & $3^5=243$; ambient $\mathcal{D}_{H_7}$ fails at `{3:None, 5:5, 7:None, 11:11, 13:None}` | **PASS** |
| `2.1` | 2 | Complete 7-way $H_7$ $3 \times 3$ Hasse–Witt atlas ($p \le 53$), 7-way radius atlas, & exact $\varphi_{H_7}$ at $p = 3$ | 14/14 odd primes exact match; quartic $p^4$ delay at $p \equiv 3 \pmod 7$; $\varphi_{H_7}$ integral $\le 161$, first pole at deg $162$ ($v_3 = -1$, Tier 3 $\to 81$) | **PASS** |
| `2.2` | 2 | Klein quartic $X(7)$ exact Lagrange identity $\omega_1 = \sum (-1)^n \binom{3n}{n} y^{7n} dy$ & Kummer-trinomial dichotomy | Exact deg $\le 56$ match; $\delta_j = \frac{1-\chi_{-7}(p)^j}{2}$ & full dichotomy PASS (all 14 primes $2 \le p \le 43$); Tier-3 $36 \to 9$ at $p = 3$ PASS | **PASS** |
| `2.3` | 2 | CM elliptic $E_{-7}$ (`49a1`, $j = -3375$) formal group (deg $\le 180$) & exact $c_m(z)$ ($m \le 30$, Tier-2 zero prop.) | Exact $a_p \bmod p$, exact $s_*$ ($2\to 2, 3\to 9, 5\to 25, 7\to\text{free}, 11\to 11, 13\to 169, 23\to 23, 29\to 29$); zero downward propagation PASS (10/10 primes) | **PASS** |
| `3.1` | 3 | Unbounded Tower $d = p^{R-1}+1$ (35 pairs), Simultaneous Multi-Prime Tower (5 sets), & minimal $d(R, p)$ atlas | 35/35 tower pairs exact period-$(2R-2)$ & witness $p^{R-1}-1$; $S=\{3,5,7\}, R=4$ ($d=1{,}157{,}626$) PASS; minimal $d$ ($5^8$ at $d=41$, $7^8$ at $d=81$) PASS | **PASS** |
| `3.2` | 3 | Direct exact series for $R = 3, 4, 5$ at $p = 3$ & $H_7$ quartic boosted-annulus certification at $t = 3^{1/7}$ $\bmod\, 3^{50}$ | $H_{10}$ ($\varphi_{81}$ $v_3 = -2$, $b_{27}$ fails), $H_{25}$ ($\varphi$ integral $\le 376$, $b_{243}$ fails); $H_7$ at $t=3^{1/7}$: $H(3) \equiv 319 \pmod{3^6}$, Hensel == Series == ODE $\bmod\, 3^{50}$ | **PASS** |
| `4.1` | 4 | Universal Exact $\frac{1}{2}$ Conservation Law $\delta_{\ge 2}(d) = \frac{1}{2}$ ($3 \le d \le 200$) & sharp `[NULL]` ceiling | 198/198 moduli exact $\delta_{\ge 2}(d) = 1/2$; flagship $\delta_{\ge 3}, \mathbb{E}[r_*]$ ($d=14: 1/3$, $d=41: 87/40=2.175$) PASS | **PASS** |
| `4.2` | 4 | Exact Square-Half Identity ($3 \le d \le 200$) & Dirichlet Class-Number Formula across all primes $5 \le d < 200$ | 198/198 square identity PASS; 21/21 primes $\equiv 1 \pmod 4$ exact $1/4$; 23/23 primes $\equiv 3 \pmod 4$ exact match against reduced quadratic forms $h(-d)$ | **PASS** |
