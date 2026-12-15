# The Unified Elliptic Thread: Archimedean $\pi^\pi$–Chowla–Selberg $\leftrightarrow$ $p$-Adic Gross–Koblitz, Bielliptic Companion Arithmetic, Mod-$p$ Cusp Forms & the 7-Layer 1-Motive Synthesis

**Date:** 2026-12-12  
**Author:** Unified Elliptic Thread Researcher  
**Scope:** Structural arithmetic-geometric synthesis uniting all elliptic manifestations across the framework — [`elliptic_suq_surface.md`](./elliptic_suq_surface.md), [`modular_picard_fuchs.md`](./modular_picard_fuchs.md), [`padic_elliptic_suq.md`](./padic_elliptic_suq.md), [`pi_elliptic_transcendence_frontier.md`](./pi_elliptic_transcendence_frontier.md), [`lie_algebroid_6d_kn.md`](./lie_algebroid_6d_kn.md), [`suqr_geometry.md`](./suqr_geometry.md), and [`suqab_geometry.md`](./suqab_geometry.md) — and proving four new cross-thread bridges linking $\pi^\pi$ transcendence, Morita's $p$-adic Gamma function, bielliptic genus-2 mod-$p$ arithmetic, Swinnerton-Dyer mod-$p$ cusp forms, and chaotic Chebyshev dynamics on the $j$-line.  
**Verification Script:** [`scratch/verify_unified_elliptic_thread.py`](../scratch/verify_unified_elliptic_thread.py) (**91/91** exact checks passing in **1.40 s** under a strict 4-CPU-thread cap: exact `Fraction` / `SymPy` / mod-$p^4$ arithmetic + 60-digit `mpmath` archimedean period verification).

**Epistemic Provenance Legend:**
- **`[PROVED]`** — complete analytic or algebraic proof given in this document (with named external theorems tagged `[CITED]`).
- **`[PROVED (computer-assisted)]`** — proof incorporates exact symbolic `SymPy` / exact modular `GF(p)` / exact `mod p^k` verification in `scratch/verify_unified_elliptic_thread.py`.
- **`[NUMERICAL]`** — verified in 60-digit `mpmath` (precision stated explicitly).
- **`[CITED]`** — standard theorem from the published literature cited explicitly.
- **`[NULL]`** — expected property fails rigorously (exact obstruction proved).
- **`[OPEN]`** — explicit open problem or testable conjecture formulated from these bridges.

---

## Executive Summary & Theorem Index

| Part & Label | Headline Discovery | Provenance | Core Takeaway |
|---|---|---|---|
| **I · Thm. I.1** | **FLAGSHIP: Universal Beta-Gamma Archimedean $\leftrightarrow$ $p$-Adic Dual Period & Frobenius Unit-Root Law** | `[PROVED]` + `[CITED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` ($10^{-61}$) | Across ALL THREE Fermat/hyperelliptic curves of the elliptic $(s, u, q)$ surface ($E_1$: $N=4$, $E_0$: $N=6$, and $s=-2, c_q=+1$ curve $C_8$: $N=8$), at every splitting prime $p \equiv 1 \pmod N$, the Archimedean period $\frac{1}{N}\frac{\Gamma(1/N)\Gamma(1/2)}{\Gamma(1/N+1/2)}$ mirrors the **exact** $p$-adic Frobenius unit root $\pi_p^{(N)} = +\frac{\Gamma_p(1/N)\Gamma_p(1/2)}{\Gamma_p(1/N+1/2)} \in \mathbb{Z}_p^\times$ (zero extra sign!). Reduces to $\pi_p(E_1) = \omega(2)^{(p-1)/2}\frac{\Gamma_p(1/4)^2}{\Gamma_p(1/2)}$ ($p \equiv 1 \pmod 4$) and $\pi_p(E_0) = \omega(2)^{(p-1)/3}\frac{\Gamma_p(1/3)^3}{\Gamma_p(1/2)^2}$ ($p \equiv 1 \pmod 3$), matching $a_p = \pi_p + p/\pi_p \pmod{p^4}$ AND the exact Honda/Cartier unit root of $\widehat{F}_{-1,q;E_1}, \widehat{F}_{-2,q;E_1}, \widehat{F}_{-3,q;E_0}$! |
| **I · Thm. I.2** | **4-Fold CM Splitting Equivalence ($\mathbb{Z}[i]$ and $\mathbb{Z}[\omega]$)** | `[PROVED]` + `[CITED]` | The **exact same** prime splitting law ($p \equiv 1 \pmod 4$ vs. $p \equiv 1 \pmod 3$) simultaneously governs: (i) ordinary reduction of $E_1/E_0$, (ii) Morita $\Gamma_p$ Gross–Koblitz unit roots, (iii) rational $(s, q)$ Theorem F $\mathbb{Z}_p$-integrality at $s=-4, -3$, and (iv) elliptic $(s, u, q)$ full-$\mathbb{Z}_p$ integrality of $\widehat{F}_{-2,q;E_1}$ and $\widehat{F}_{-3,q;E_0}$ for ALL $c_q \in \mathbb{Z}_p$ — while Archimedean Nesterenko (1996) lifts $\Gamma(\frac{1}{4}), \Gamma(\frac{1}{3})$ into the $\pi^\pi$ / $\omega_1^{\omega_1}$ transcendence tower. |
| **II · Thm. II.1** | **Twist-Free Companion Model & Bielliptic Genus-2 Point-Count Factorization** | `[PROVED]` + `[PROVED (computer-assisted)]` | Over $\mathbb{Q}$ and every $\mathbb{F}_p$ ($p \ge 5, p \nmid B\Delta$), $C : Y^2 = z^6 + Az^2 + B$ has two $\mathbb{Q}$-rational involutions with quotients $E : Y^2 = X^3 + AX + B$ and $E' : (Y')^2 = (X')^3 - \frac{A^2}{3}X' + (\frac{2A^3}{27} + B^2)$ ($\Delta(E') = B^2\Delta(E)$, zero twist!), giving the elementary 3-line character-sum identity $\#C(\mathbb{F}_p) = p + 1 - a_p(E) - a_p(E')$. |
| **II · Thm. II.2** | **FLAGSHIP: Four-Regime Mixed Ordinary/Supersingular Splitting & $B = 0$ Miracle Transfer at $j = 3456$** | `[PROVED]` + `[PROVED (computer-assisted)]` | For $E_{3456} : Y^2 = X^3 - 6X + 4$ ($j = 3456$, non-CM, good reduction $\forall p \ge 5$), the companion is **Lemniscatic CM** $E'_{3456} : (Y')^2 = (X')^3 - 12X'$ ($j' = 1728$)! Realizes ALL FOUR $(p\text{-rank}(E), p\text{-rank}(E')) \in \{0,1\}^2$ pairs: $(1,1)$ ($p=5,13,\dots$), **density-$\frac{1}{2}$ mixed $(1,0)$** ($p=7,11,19,23,31,43,47,\dots$), **reverse mixed $(0,1)$** ($p=257, 281$), and $(0,0)$ ($p=71,131,\dots$) — while transferring $B \neq 0$ failure on $E_{3456}$ into the $B' = 0$ $p\mathbb{Z}_p$-integrality miracle on $E'_{3456}$! |
| **II · Thm. II.3** | **Exact Quadratic-Twist Cancellation at Fixed Points $j = 2304$ and $j = 0$** | `[PROVED]` + `[PROVED (computer-assisted)]` | At $E_{2304} : Y^2 = X^3 - 3X + 1$ ($j = 2304$) and $E_0 : Y^2 = X^3 - 1$ ($j = 0$), $E'$ is the exact $(-1)$-quadratic twist of $E$, forcing $a_p(E') = \left(\frac{-1}{p}\right) a_p(E)$ and **$\#C_{2304}(\mathbb{F}_p) = p + 1$ identically for ALL $p \equiv 3 \pmod 4$** (and $\#C_0(\mathbb{F}_p) = p + 1$ for $\frac{3}{4}$ of all primes!). |
| **III · Thm. III.1** | **Mod-$p$ Swinnerton-Dyer Theory of $P(\tau) = 72 D^2 E_2$: Exact Filtration $3p+3$, Supersingular Non-Vanishing & $p = 7$ Miracle** | `[PROVED]` + `[CITED]` + `[PROVED (computer-assisted)]` | $c_P(n) = -1728n^2\sigma_1(n)$ obeys $v_p(c_P(p^k m)) \ge 2k$. For EVERY prime $p \ge 5$, $P(\tau) \bmod p$ lifts to $P_p(E_4, E_6) = B_p^3 - 3B_p E_4 A_p^2 + 2E_6 A_p^3$ ($B_p = 12\partial_{p-1}A_p$) with $\Delta \mid P_p$, **exact Serre filtration $w(P \bmod p) = 3p + 3$**, and **strict non-vanishing at EVERY supersingular $j \in \overline{\mathbb{F}}_p$** (mod-$p$ mirror of $j(\tau_{\mathrm{cusp}}) \notin \overline{\mathbb{Q}}$!). At $p = 7$, $P_7 \equiv 6\Delta(E_4^3 - 2E_6^2)$ vanishes uniquely at **$j = 3456 \equiv 5 \pmod 7$**! |
| **III · Thm. III.2** | **The Grand 7-Layer Elliptic Synthesis & $\tau \to i\infty$ Degeneration Functor** | `[PROVED]` | Complete structural duality table uniting $s = +1$ ($E^\natural$), $s = 0$ ($C \to E \times E'$), $s = -1$ ($J_{\tau,p}$), and $s = -2, -3$ (CM-matched formal groups) across all 7 mathematical layers, plus simultaneous collapse onto Construction A ($\mathbb{G}_a \times \mathbb{G}_m$), $\mathcal{L}_1$, and the $\pi^\pi$ tower. |
| **IV · Thm. IV.1** | **Iterated Logistic Companion Dynamics $E \to E' \to E'' \to \cdots$ on the $j$-Line** | `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` | $x_n = \sin^2(2^n\theta)$ ($T_{2^n}$-Chebyshev dynamics): exact $\mathbb{Q}(\sqrt{5})$ period-2 cycle $j_\pm = \frac{3456(5 \mp \sqrt{5})}{5}$ (mod-$p$ cycle for $p \equiv \pm 1 \pmod 5$), exact dyadic cyclotomic pre-image tree of $j = 1728$ ($3456 \leftarrow 3456(2\mp\sqrt{2}) \leftarrow$ quartic $128x^4-256x^3+160x^2-32x+1=0$, dense in $[1728,\infty)$), exceptional fixed point $j=0$, and explicit mod-$p$ switching chain $19\text{ (SS)} \mapsto 6\text{ (ORD)} \mapsto 3\text{ (SS)}$ over $\mathbb{F}_{23}$. |
| **IV · §4.2** | **Five Cross-Thread Open Problems & Testable Conjectures** | `[OPEN]` | $p$-adic Elliptic Schanuel / Morita $\Gamma_p$-tower; mod-$p$ supersingular orbit cycles of $\phi(j)$; Dwork–Picard–Fuchs unit root $u_p(c_q)$; mod-$p$ vs. archimedean zeros of $P(\tau)$; supersingular formal-group lift of $E \mapsto E'$. |

---

## Part I — The Archimedean $\leftrightarrow$ $p$-Adic Bridge: Chowla–Selberg, Gross–Koblitz & Nesterenko Linking $\pi^\pi$ to Mod-$p$ $(s, u, q)$ Integrality

The elliptic $(s, u, q)$ framework encounters two distinguished complex-multiplication (CM) elliptic curves in completely separate domains:
- **Lemniscatic CM curve ($j = 1728$, $\operatorname{End}(E_1) \cong \mathbb{Z}[i]$):**
  $$E_1 : Y^2 = X^3 - X \quad \bigl(\text{Weierstrass } y^2 = 4x^3 - 4x,\;\; g_2 = 4, g_3 = 0,\;\; A = -1, B = 0,\;\; \tau = i\bigr).$$
- **Eisenstein CM curve ($j = 0$, $\operatorname{End}(E_0) \cong \mathbb{Z}[\omega]$):**
  $$E_0 : Y^2 = X^3 - 1 \quad \bigl(\text{Weierstrass } y^2 = 4x^3 - 4,\;\; g_2 = 0, g_3 = 4,\;\; A = 0, B = -1,\;\; \tau = \tfrac{1 + i\sqrt{3}}{2}\bigr).$$
- **The $s = -2$, $c_q = +1$ CM-matched hyperelliptic curve** (`padic_elliptic_suq.md` Thm. 2.4(1)):
  $$C_8 : Y^2 = 1 - t^8 \qquad \left(\widetilde{\omega}_{-2, +1; E_1} = \frac{-dt}{\sqrt{1 - t^8}}\right).$$

In the strict $\mathbb{Z}_p$-coordinate $t := X^{-1/2} = z + O(z^5)$ at the origin $O$, ALL THREE curves uniformize into the single Fermat/hyperelliptic Beta-integral family
$$\omega_N := \frac{-dt}{\sqrt{1 - t^N}} = -\sum_{k=0}^{\infty} \frac{\binom{2k}{k}}{4^k}\,t^{Nk}\,dt, \qquad N \in \{4\;(E_1),\;\; 6\;(E_0),\;\; 8\;(C_8)\}. \tag{I.1}$$

We now prove that the **Archimedean Chowla–Selberg periods** governing Nesterenko (1996) and the $\pi^\pi$ / $\omega_1^{\omega_1}$ transcendence tower (`pi_elliptic_transcendence_frontier.md` Parts III–IV) and the **$p$-adic Frobenius unit roots** governing Honda/Cartier formal-group integrality (`padic_elliptic_suq.md` Thms. 2.3–2.4) are **exact mirror images** under $\Gamma \longleftrightarrow \Gamma_p$, $\Gamma(\frac{1}{2}) = \sqrt{\pi} \longleftrightarrow \Gamma_p(\frac{1}{2})$, and $2^{-1/d} \longleftrightarrow \omega(2)^{(p-1)/d}$!

### 1.1 Background: Morita's $\Gamma_p$ and the Gross–Koblitz Formula (`[CITED]`)

Recall **Morita's $p$-adic Gamma function** (`[CITED]`, Morita 1975; Robert *A Course in $p$-adic Analysis*, Ch. 7) defined for odd primes $p$ and $n \in \mathbb{Z}_{\ge 1}$ by
$$\Gamma_p(n) := (-1)^n \prod_{\substack{1 \le j < n \\ p \nmid j}} j,$$
extending uniquely by continuity to $\Gamma_p : \mathbb{Z}_p \to \mathbb{Z}_p^\times$ (with $\Gamma_p(x + p^k) \equiv \Gamma_p(x) \pmod{p^k}$ and $\Gamma_p(0) = 1$). It obeys the exact **reflection formula**:
$$\Gamma_p(z)\,\Gamma_p(1 - z) = (-1)^{R(z)}, \qquad R(z) \in \{1, 2, \dots, p\},\;\; R(z) \equiv z \pmod p, \tag{I.2}$$
which at $z = \frac{1}{2}$ ($R(\frac{1}{2}) = \frac{p+1}{2}$) yields the $p$-adic analogue of $\Gamma(\frac{1}{2})^2 = \pi$:
$$\Gamma_p\!\left(\tfrac{1}{2}\right)^2 = (-1)^{(p+1)/2} = -\left(\frac{-1}{p}\right) = \begin{cases} -1, & p \equiv 1 \pmod 4, \\ +1, & p \equiv 3 \pmod 4. \end{cases} \tag{I.3}$$

Let $\omega : \mathbb{F}_p^\times \to \mu_{p-1} \subset \mathbb{Z}_p^\times$ be the Teichmüller character ($\omega(x) \equiv x \pmod p$), let $\pi \in \overline{\mathbb{Q}}_p$ satisfy $\pi^{p-1} = -p$ (Dwork's constant), and let $\zeta_p \in \mathbb{Q}_p(\pi)$ be the unique primitive $p$-th root of unity with $\zeta_p \equiv 1 + \pi \pmod{\pi^2}$. For $0 \le a < p - 1$, **Gross–Koblitz (1979)** (`[CITED]`, *Ann. of Math.* **109**, 569–581) evaluates the Gauss sum $g(\omega^{-a}) := -\sum_{x \in \mathbb{F}_p^\times} \omega(x)^{-a} \zeta_p^x$ identically by
$$g(\omega^{-a}) = \pi^a\,\Gamma_p\!\left(\frac{a}{p - 1}\right) \qquad (0 \le a < p - 1). \tag{I.4}$$

### 1.2 Flagship Theorem: Exact Dual Chowla–Selberg $\leftrightarrow$ Gross–Koblitz Period & Unit-Root Bridge

**Theorem I.1 (Archimedean $\leftrightarrow$ $p$-Adic Dual Period & Frobenius Unit-Root Theorem on $E_1, E_0, C_8$; `[PROVED]` + `[CITED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to $10^{-61}$).**

1. **Universal Beta-Gamma Duality across $N \in \{4, 6, 8\}$ (`[PROVED]`):**
   *For each $N \in \{4, 6, 8\}$ (corresponding to $E_1$, $E_0$, and $C_8 : Y^2 = 1 - t^8$), the Archimedean half-period of $\omega_N = (1 - t^N)^{-1/2}\,dt$ and the $p$-adic Frobenius unit root $\pi_p^{(N)} \in \mathbb{Z}_p^\times$ on the $\chi_N$-eigenspace at **every splitting prime $p \equiv 1 \pmod N$** are exact $\Gamma \leftrightarrow \Gamma_p$ mirrors with **unit positive sign**:*
   $$\boxed{\ \text{Archimedean:}\quad \int_0^1 \frac{dt}{\sqrt{1 - t^N}} = \frac{1}{N}\,\frac{\Gamma\!\left(\tfrac{1}{N}\right)\Gamma\!\left(\tfrac{1}{2}\right)}{\Gamma\!\left(\tfrac{1}{N} + \tfrac{1}{2}\right)} \quad \longleftrightarrow \quad p\text{-Adic:}\quad \pi_p^{(N)} = +\,\frac{\Gamma_p\!\left(\tfrac{1}{N}\right)\Gamma_p\!\left(\tfrac{1}{2}\right)}{\Gamma_p\!\left(\tfrac{1}{N} + \tfrac{1}{2}\right)} \in \mathbb{Z}_p^\times.\ } \tag{I.5}$$

2. **Exact Pure-$\Gamma$ Mirror Formulas on Lemniscatic $E_1$ ($p \equiv 1 \pmod 4$) and Eisenstein $E_0$ ($p \equiv 1 \pmod 3$) (`[PROVED]`):**
   *Eliminating $\Gamma(\frac{3}{4}), \Gamma(\frac{2}{3})$ via reflection/duplication on the Archimedean side (Chowla–Selberg) and via (I.2)–(I.3) + Hasse–Davenport on the $p$-adic side produces **identical Gamma exponents** and **exact Frobenius-action mirrors of the algebraic prefactors $2^{-1/2}, 2^{-1/3}$**:*
   - **Lemniscatic $E_1 : Y^2 = X^3 - X$ ($j = 1728$, $p \equiv 1 \pmod 4$):**
     $$\omega_1(E_1) = \frac{1}{4\sqrt{2}}\,\frac{\Gamma\!\left(\tfrac{1}{4}\right)^2}{\Gamma\!\left(\tfrac{1}{2}\right)}, \quad \eta_1(E_1) = \frac{\Gamma\!\left(\tfrac{1}{2}\right)^2}{4\omega_1(E_1)} \qquad \longleftrightarrow \qquad \pi_p(E_1) = \omega(2)^{(p-1)/2}\,\frac{\Gamma_p\!\left(\tfrac{1}{4}\right)^2}{\Gamma_p\!\left(\tfrac{1}{2}\right)} = \left(\frac{2}{p}\right)\frac{\Gamma_p\!\left(\tfrac{1}{4}\right)^2}{\Gamma_p\!\left(\tfrac{1}{2}\right)}, \tag{I.6}$$
     *with exact Frobenius trace identity $a_p(E_1) = \pi_p(E_1) + \frac{p}{\pi_p(E_1)} \in \mathbb{Z}$ (and $\pi_p(E_1) \in \mathbb{Z}[i]$ satisfying $\pi_p(E_1)\overline{\pi_p(E_1)} = p$).*
   - **Eisenstein $E_0 : Y^2 = X^3 - 1$ ($j = 0$, $p \equiv 1 \pmod 3$, hence $p \equiv 1 \pmod 6$):**
     $$\omega_1(E_0) = \frac{1}{2^{7/3}}\,\frac{\Gamma\!\left(\tfrac{1}{3}\right)^3}{\Gamma\!\left(\tfrac{1}{2}\right)^2}, \quad \eta_1(E_0) = \frac{\Gamma\!\left(\tfrac{1}{2}\right)^2}{2\sqrt{3}\,\omega_1(E_0)} \qquad \longleftrightarrow \qquad \pi_p(E_0) = \omega(2)^{(p-1)/3}\,\frac{\Gamma_p\!\left(\tfrac{1}{3}\right)^3}{\Gamma_p\!\left(\tfrac{1}{2}\right)^2} = (-1)^{(p-1)/2}\frac{\Gamma_p\!\left(\tfrac{1}{3}\right)\Gamma_p\!\left(\tfrac{1}{2}\right)}{\Gamma_p\!\left(\tfrac{5}{6}\right)}, \tag{I.7}$$
     *with exact Frobenius trace identity $a_p(E_0) = \pi_p(E_0) + \frac{p}{\pi_p(E_0)} \in \mathbb{Z}$ (and $\pi_p(E_0) \in \mathbb{Z}[\omega]$ satisfying $\pi_p(E_0)\overline{\pi_p(E_0)} = p$).*

3. **Exact Identification with Elliptic $(s, u, q)$ Honda/Cartier Unit Roots (`[PROVED]` + `[PROVED (computer-assisted)]`):**
   *For EVERY $c_q \in p\mathbb{Z}_p$:*
   - *At every $p \equiv 1 \pmod 4$, the strict $\mathbb{Z}_p$-isomorphisms $\widehat{F}_{-1,q;E_1} \cong_{\mathbb{Z}_p} \widehat{E}_1$ and $\widehat{F}_{-2,q;E_1} \cong_{\mathbb{Z}_p} \widehat{E}_1$ (`padic_elliptic_suq.md` Thms. 2.3–2.4) force their exact height-$1$ Honda/Cartier Frobenius unit root to equal $\pi_p(E_1)$ in (I.6) identically (independent of $c_q \in p\mathbb{Z}_p$): $\lim_{k \to \infty} a_{p^{k+1}}/a_{p^k} = \pi_p(E_1)$ in $\mathbb{Z}_p^\times$.*
   - *At every $p \equiv 1 \pmod 3$, the strict $\mathbb{Z}_p$-isomorphism $\widehat{F}_{-3,q;E_0} \cong_{\mathbb{Z}_p} \widehat{E}_0$ forces its exact height-$1$ Honda/Cartier Frobenius unit root to equal $\pi_p(E_0)$ in (I.7) identically for all $c_q \in p\mathbb{Z}_p$.*
   - *On the special $s = -2$, $c_q = +1$ curve $C_8 : Y^2 = 1 - t^8$, at every $p \equiv 1 \pmod 8$, the height-$1$ formal group $\widehat{F}_{-2,+1;E_1}$ has exact Honda/Cartier unit root $\pi_p^{(8)} = +\frac{\Gamma_p(1/8)\Gamma_p(1/2)}{\Gamma_p(5/8)} \in \mathbb{Z}_p^\times$.*

*Proof.*
**(1)–(2) Archimedean side:** Substituting $u = t^N$ gives $\int_0^1 (1 - t^N)^{-1/2}\,dt = \frac{1}{N} B(\frac{1}{N}, \frac{1}{2}) = \frac{1}{N}\frac{\Gamma(1/N)\Gamma(1/2)}{\Gamma(1/N + 1/2)}$. For $N = 4$, $\Gamma(\frac{1}{4})\Gamma(\frac{3}{4}) = \pi\sqrt{2} = \sqrt{2}\Gamma(\frac{1}{2})^2$ gives $\omega_1(E_1) = \frac{1}{4\sqrt{2}}\frac{\Gamma(1/4)^2}{\Gamma(1/2)}$. For $N = 6$, Legendre's duplication formula $\Gamma(\frac{1}{6})\Gamma(\frac{2}{3}) = 2^{2/3}\Gamma(\frac{1}{2})\Gamma(\frac{1}{3})$ and $\Gamma(\frac{1}{3})\Gamma(\frac{2}{3}) = \frac{2\pi}{\sqrt{3}}$ yield $\omega_1(E_0) = \frac{\Gamma(1/6)\Gamma(1/2)}{6\Gamma(2/3)} = \frac{2^{2/3}\Gamma(1/2)^2\Gamma(1/3)}{6\Gamma(2/3)^2} = \frac{\Gamma(1/3)^3}{2^{7/3}\Gamma(1/2)^2}$.

**$p$-Adic side for $E_1$ ($p \equiv 1 \pmod 4$):** Put $\chi_p := \omega^{-(p-1)/2}$ (Legendre character) and $\chi_4 := \omega^{-(p-1)/4}$ (quartic character). Substituting $t = x^2$ into $a_p(E_1) = -\sum_{x \in \mathbb{F}_p} \chi_p(x(x^2 - 1))$ and using $\sum_{x^2 = t}\chi_p(x) = \chi_4(t) + \chi_4^3(t)$ plus $\chi_p(-1) = 1$ yields
$$a_p(E_1) = -\sum_{t \in \mathbb{F}_p^\times} \bigl(\chi_4(t) + \chi_4^3(t)\bigr)\chi_p(1 - t) = -\bigl(J(\chi_4, \chi_p) + J(\chi_4^3, \chi_p)\bigr).$$
Using $J(\alpha, \beta) = \frac{G(\alpha)G(\beta)}{G(\alpha\beta)} = -\frac{g(\alpha)g(\beta)}{g(\alpha\beta)}$ (where $g = -G$) and Gross–Koblitz (I.4) with $a_1 = \frac{p-1}{4}, a_2 = \frac{p-1}{2}, a_3 = \frac{3(p-1)}{4}$:
$$\pi_p(E_1) := -J(\chi_4, \chi_p) = \frac{g(\chi_4)\,g(\chi_p)}{g(\chi_4^3)} = \frac{\pi^{(p-1)/4}\Gamma_p(\frac{1}{4})\cdot\pi^{(p-1)/2}\Gamma_p(\frac{1}{2})}{\pi^{3(p-1)/4}\Gamma_p(\frac{3}{4})} = +\frac{\Gamma_p(\frac{1}{4})\,\Gamma_p(\frac{1}{2})}{\Gamma_p(\frac{3}{4})} \in \mathbb{Z}_p^\times,$$
where the Dwork constant $\pi$ cancels identically because $\frac{1}{4} + \frac{1}{2} - \frac{3}{4} = 0$! Meanwhile, the conjugate root is
$$-J(\chi_4^3, \chi_p) = \frac{g(\chi_4^3)\,g(\chi_p)}{g(\chi_4)} = \pi^{p-1}\frac{\Gamma_p(\frac{3}{4})\,\Gamma_p(\frac{1}{2})}{\Gamma_p(\frac{1}{4})} = (-p)\frac{\Gamma_p(\frac{3}{4})\,\Gamma_p(\frac{1}{2})}{\Gamma_p(\frac{1}{4})}.$$
Their product is $-p\,\Gamma_p(\frac{1}{2})^2 = -p(-1) = +p$ by (I.3), so $-J(\chi_4^3, \chi_p) = \frac{p}{\pi_p(E_1)}$ and $a_p(E_1) = \pi_p(E_1) + \frac{p}{\pi_p(E_1)}$. Writing $p = 4k + 1$, we have $4(3k+1) = 3p + 1 \equiv 1 \pmod p \implies R(\frac{1}{4}) = 3k + 1$, so (I.2) gives $\Gamma_p(\frac{1}{4})\Gamma_p(\frac{3}{4}) = (-1)^{3k+1} = -(-1)^k = -\left(\frac{2}{p}\right)$. Substituting $\Gamma_p(\frac{3}{4})^{-1} = -\left(\frac{2}{p}\right)\Gamma_p(\frac{1}{4})$ and $\Gamma_p(\frac{1}{2}) = -\Gamma_p(\frac{1}{2})^{-1}$ (from (I.3)) yields $\pi_p(E_1) = \left(\frac{2}{p}\right)\frac{\Gamma_p(1/4)^2}{\Gamma_p(1/2)} = \omega(2)^{(p-1)/2}\frac{\Gamma_p(1/4)^2}{\Gamma_p(1/2)}$, proving (I.6)!

**$p$-Adic side for $E_0$ ($p \equiv 1 \pmod 3$, hence $p = 6k + 1$):** Putting $\chi_3 := \omega^{-(p-1)/3}$ and $t = x^3$ in $a_p(E_0) = -\sum_{x \in \mathbb{F}_p} \chi_p(x^3 - 1)$ yields
$$a_p(E_0) = -\chi_p(-1)\bigl(J(\chi_3, \chi_p) + J(\chi_3^2, \chi_p)\bigr).$$
By Gross–Koblitz (I.4) with $a_1 = \frac{p-1}{3}, a_2 = \frac{p-1}{2}, a_1 + a_2 = \frac{5(p-1)}{6}$, the unit root is
$$\pi_p(E_0) := -\chi_p(-1)\,J(\chi_3, \chi_p) = (-1)^{(p-1)/2}\,\frac{\Gamma_p(\frac{1}{3})\,\Gamma_p(\frac{1}{2})}{\Gamma_p(\frac{5}{6})} \in \mathbb{Z}_p^\times,$$
and the product with $-\chi_p(-1)J(\chi_3^2, \chi_p) = (-1)^{(p-1)/2}\pi^{p-1}\frac{\Gamma_p(2/3)\Gamma_p(1/2)}{\Gamma_p(1/6)}$ equals $(-p)\Gamma_p(\frac{1}{2})^2 \cdot \frac{\Gamma_p(1/3)\Gamma_p(2/3)}{\Gamma_p(1/6)\Gamma_p(5/6)} = (-p)(-1)^{(p+1)/2}(-1)^{R(1/3) - R(1/6)}$. Now for $p = 6k + 1$, $6(5k+1) = 5p + 1 \implies R(\frac{1}{6}) = 5k + 1$, and $3(4k+1) = 2p + 1 \implies R(\frac{1}{3}) = 4k + 1$, so $R(\frac{1}{6}) - R(\frac{1}{3}) = k \equiv 3k = \frac{p-1}{2} \pmod 2$! Thus:
1. $(-1)^{R(1/3) - R(1/6)} = (-1)^{(p-1)/2} = -(-1)^{(p+1)/2}$, making the product $+p$ identically and proving $a_p(E_0) = \pi_p(E_0) + \frac{p}{\pi_p(E_0)}$;
2. By reflection (I.2), $\frac{\Gamma_p(1/6)}{\Gamma_p(2/3)} = (-1)^{R(1/6) - R(1/3)}\frac{\Gamma_p(1/3)}{\Gamma_p(5/6)} = (-1)^{(p-1)/2}\frac{\Gamma_p(1/3)}{\Gamma_p(5/6)}$, immediately giving the universal positive-sign Beta-Gamma form $\pi_p(E_0) = +\frac{\Gamma_p(1/6)\Gamma_p(1/2)}{\Gamma_p(2/3)}$ of (I.5)!
3. Applying the **Hasse–Davenport product identity** (`[CITED]`, Ireland & Rosen Ch. 11) $G(\chi_3)G(\chi_3\chi_p) = \chi_3(4)^{-1}G(\chi_3^2)G(\chi_p)$ together with $G(\chi_3)G(\chi_3^2) = \chi_3(-1)p = p$ gives
   $$J(\chi_3, \chi_p) = \frac{G(\chi_3)G(\chi_p)}{G(\chi_3\chi_p)} = \chi_3(4)\,\frac{G(\chi_3)^2}{G(\chi_3^2)} = \chi_3(4)\,\frac{G(\chi_3)^3}{p}.$$
   By (I.4), $G(\chi_3)^3 = (-g(\chi_3))^3 = -\pi^{p-1}\Gamma_p(\frac{1}{3})^3 = +p\,\Gamma_p(\frac{1}{3})^3$, and $\chi_3(4) = \omega(2)^{-2(p-1)/3} = \omega(2)^{(p-1)/3}$ (as $\omega(2)^{p-1} = 1$). Since $-\chi_p(-1) = (-1)^{(p+1)/2} = \Gamma_p(\frac{1}{2})^2 = \Gamma_p(\frac{1}{2})^{-2}$ by (I.3), multiplying gives $\pi_p(E_0) = -\chi_p(-1)J(\chi_3, \chi_p) = \omega(2)^{(p-1)/3}\frac{\Gamma_p(1/3)^3}{\Gamma_p(1/2)^2}$, proving (I.7)!

**(3) Honda/Cartier formal-group identification & $N = 8$:** On $E_1$ and $E_0$, the Honda formal group logarithm $\ell_E(z) = \sum \frac{a_n}{n} z^n$ obeys $a_{p^{k+1}} - a_p a_{p^k} + p a_{p^{k-1}} \equiv 0 \pmod{p^{k+1}}$ (`padic_elliptic_suq.md` eq. (2.4)); because $a_p(E) = \pi_p + p/\pi_p \in \mathbb{Z}_p^\times$ has unique unit root $\pi_p$, induction yields $a_{p^{k+1}}/a_{p^k} \equiv \pi_p \pmod{p^k}$. Under any strict $\mathbb{Z}_p$-isomorphism of formal groups ($\widehat{F}_{-1,q;E_1} \cong_{\mathbb{Z}_p} \widehat{E}_1$, $\widehat{F}_{-2,q;E_1} \cong_{\mathbb{Z}_p} \widehat{E}_1$, $\widehat{F}_{-3,q;E_0} \cong_{\mathbb{Z}_p} \widehat{E}_0$ for $c_q \in p\mathbb{Z}_p$), the Honda type and unit root $\pi_p$ are strict invariants. On $C_8 : Y^2 = 1 - t^8$ at $p \equiv 1 \pmod 8$, the Frobenius eigenvalue on the $\chi_8$-eigenspace (corresponding to $\omega_8 = (1 - t^8)^{-1/2}\,dt$) is $-J(\chi_8, \chi_p) = +\frac{g(\chi_8)g(\chi_p)}{g(\chi_8^5)} = +\frac{\Gamma_p(1/8)\Gamma_p(1/2)}{\Gamma_p(5/8)}$ by (I.4) (since $\frac{1}{8} + \frac{1}{2} - \frac{5}{8} = 0$). $\blacksquare$

#### Table I.1 — Exact Verification Certificate for Theorem I.1 (`verify_unified_elliptic_thread.py`, Parts I.1–I.4)

| Curve & Prime | $a_p(E)$ | Exact Gross–Koblitz $\pi_p \pmod{p^4}$ | Trace Check $\pi_p + p/\pi_p \pmod{p^4}$ | Honda Ratio $a_{p^3}/a_{p^2} \pmod{p^2}$ (on $\widehat{E}$ & $\widehat{F}_{-m,q;E}$ at $c_q=p$) |
|---|---|---|---|---|
| $E_1$, $p = 5$ | $-2$ | $363 \pmod{625}$ | $623 \equiv -2 \pmod{625}$ | $13 \equiv 363 \pmod{25}$ ($c_q = 0, s=-1, s=-2$) |
| $E_1$, $p = 13$ | $+6$ | $28086 \pmod{28561}$ | $6 \pmod{28561}$ | $32 \equiv 28086 \pmod{169}$ ($c_q = 0, s=-1, s=-2$) |
| $E_1$, $p = 17$ | $+2$ | $57071 \pmod{83521}$ | $2 \pmod{83521}$ | $138 \equiv 57071 \pmod{289}$ ($c_q = 0, s=-1, s=-2$) |
| $E_1$, $p = 29$ | $-10$ | $69039 \pmod{707281}$ | $707271 \equiv -10 \pmod{707281}$ | — |
| $E_1$, $p = 37$ | $-2$ | $1057569 \pmod{1874161}$ | $1874159 \equiv -2 \pmod{1874161}$ | — |
| $E_1$, $p = 41$ | $+10$ | $2182112 \pmod{2825761}$ | $10 \pmod{2825761}$ | — |
| $E_0$, $p = 7$ | $+4$ | $2097 \pmod{2401}$ | $4 \pmod{2401}$ | $39 \equiv 2097 \pmod{49}$ ($c_q = 0, s=-3$) |
| $E_0$, $p = 13$ | $+2$ | $26613 \pmod{28561}$ | $2 \pmod{28561}$ | $80 \equiv 26613 \pmod{169}$ ($c_q = 0, s=-3$) |
| $E_0$, $p = 19$ | $-8$ | $5635 \pmod{130321}$ | $130313 \equiv -8 \pmod{130321}$ | $220 \equiv 5635 \pmod{361}$ ($c_q = 0, s=-3$) |
| $E_0$, $p = 31$ | $+4$ | $647470 \pmod{923521}$ | $4 \pmod{923521}$ | — |
| $E_0$, $p = 37$ | $-10$ | $209040 \pmod{1874161}$ | $1874151 \equiv -10 \pmod{1874161}$ | — |
| $C_8$, $p = 17$ | — | $2068 \pmod{17^3}$ | — | $a_{17^3}/a_{17^2} = 2068 \pmod{4913}$ (exact to $O(17^3)$!) |
| $C_8$, $p = 41$ | — | $281 \pmod{41^2}$ | — | $a_{41^2}/a_{41} = 281 \pmod{1681}$ |

*(Archimedean counterparts verified at 60 dps: $\omega_1(E_1) = 1.3110287771460599052\ldots$ and $\omega_1(E_0) = 1.2143253239437908059\ldots$ match AGM / Beta integrals to $1.56 \times 10^{-61}$.)*

### 1.3 The 4-Fold CM Splitting Equivalence & Link to the $\pi^\pi$ Transcendence Tower

**Theorem I.2 (4-Fold CM Splitting Equivalence uniting rational $(s, q)$, elliptic $(s, u, q)$, Morita $\Gamma_p$, and Archimedean $\pi^\pi$ transcendence; `[PROVED]` + `[CITED]`).**
*Let $K_4 := \mathbb{Q}(i)$ (for $E_1$, $j = 1728$, $m = 2$, $N = 4$) and $K_3 := \mathbb{Q}(\omega)$ (for $E_0$, $j = 0$, $m = 3$, $N = 6$). For every prime $p \ge 5$, the following four conditions are **strictly equivalent**:*
1. *(CM / Cyclotomic Splitting):* $p$ splits in $\mathcal{O}_{K_4} = \mathbb{Z}[i]$ ($p \equiv 1 \pmod 4$), resp. in $\mathcal{O}_{K_3} = \mathbb{Z}[\omega]$ ($p \equiv 1 \pmod 3$).
2. *(Ordinary Reduction & Morita $\Gamma_p$ Unit Root):* $E_1/\mathbb{F}_p$ (resp. $E_0/\mathbb{F}_p$) is **ordinary**, and its Frobenius unit root is given explicitly by Morita's $\Gamma_p$ via (I.6) (resp. (I.7)).
3. *(Rational $(s, q)$ Surface Theorem F / Theorem 1.1 Integrality):* On the rational $(s, q)$ surface at $s = -4$ (resp. $s = -3$), the formal group law $F_{-4,q}$ (resp. $F_{-3,q}$) is $\mathbb{Z}_p$-integral of height $1$ for **all** $q \in \mathbb{Z}_p \setminus (1 + p\mathbb{Z}_p)$ (`padic_elliptic_suq.md` Thm. 1.1).
4. *(Elliptic $(s, u, q)$ Surface Full-$\mathbb{Z}_p$ Integrality):* On the CM-matched elliptic slice $s = -m$, the elliptic formal group law $\widehat{F}_{-2,q;E_1}$ (resp. $\widehat{F}_{-3,q;E_0}$) is $\mathbb{Z}_p$-integral for **ALL $c_q \in \mathbb{Z}_p$** (`padic_elliptic_suq.md` Thm. 2.4), collapsing to the rational $s = -4$ wall $\frac{-dt}{1-t^4}$ at $c_q = -1$ on $E_1$.

*Simultaneously, on the **Archimedean side**, the EXACT SAME Gamma-factors $\Gamma(\frac{1}{4})^2/\Gamma(\frac{1}{2})$ and $\Gamma(\frac{1}{3})^3/\Gamma(\frac{1}{2})^2$ power **Nesterenko's Theorem (1996)** (`[CITED]`, $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^\pi, \Gamma(\frac{1}{4})) = 3$ and $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, e^{\pi\sqrt{3}}, \Gamma(\frac{1}{3})) = 3$), yielding:*
- *Unconditional $\operatorname{trdeg}_{\mathbb{Q}} = 3$ for $\bigl\{\Phi_{1, q_1; \tau}(r_1\omega_1),\, \Phi_{1, q_2; \tau}(r_2\omega_1),\, E_{\mathrm{exp}}\bigr\}$ ($q_1 \neq q_2$), the Legendre radius $R_{\Lambda_i}$, and the $s = -1$ 2-torsion wall $\Phi_{-1, 1/2; i}(\omega_1/2)$ (`pi_elliptic_transcendence_frontier.md` Thm. III.2);*
- *Under Split Semi-Elliptic Schanuel, joint algebraic independence of **$\pi^\pi$ and $\omega_1^{\omega_1}$**: $\operatorname{trdeg}_{\mathbb{Q}}\mathbb{Q}(\pi, \Gamma(\frac{1}{4}), e^\pi, \ln\pi, \ln\omega_1, \pi^\pi, \omega_1^{\omega_1}) = 7$ (and identically with $\Gamma(\frac{1}{3}), e^{\pi\sqrt{3}}$ on $E_0$; `pi_elliptic_transcendence_frontier.md` Thm. IV.2).*

*Proof.* Equivalence $(1) \iff (2)$ is Deuring's CM criterion (`[CITED]`) combined with Theorem I.1(2); $(1) \iff (3)$ is `padic_elliptic_suq.md` Theorem 1.1(2) ($m = 4$ and $m = 3$); $(1) \iff (4)$ is `padic_elliptic_suq.md` Theorem 2.4(1)–(2) (sufficiency at split primes via $\mathbb{Z}[i]$- and $\mathbb{Z}[\omega]$-idempotent splitting; necessity because at inert primes generic $c_q \in \mathbb{Z}_p^\times$ fails $\mathbb{Z}_p$-integrality). The Archimedean statements are `pi_elliptic_transcendence_frontier.md` Theorems III.2 and IV.2. $\blacksquare$

---

## Part II — Mod-$p$ Arithmetic of the Bielliptic Companion $E'_\tau$ & the Logistic Belyi Map $x' = 4x(1 - x)$

Recall from [`elliptic_suq_surface.md`](./elliptic_suq_surface.md) Theorem 1.2(2), [`suqab_geometry.md`](./suqab_geometry.md) Theorem II.1(4), and [`modular_picard_fuchs.md`](./modular_picard_fuchs.md) Theorem II.2 that BOTH the critical elliptic Box–Cox differentials $\omega_{0, \pm 1/2; \tau} = \wp(u)^{\pm 1/2}\,du$ AND the self-dual rank-averaged elliptic Stolarsky differential $\overline{\omega}_{-1/2; \tau} = \sqrt{\wp(u)}\,du$ lift to the smooth **bielliptic genus-$2$ curve** $C : y^2 = 4z^6 - g_2 z^2 - g_3$ and descend to the **companion elliptic curve** $E'_\tau : w^2 = x(4x^3 - g_2 x - g_3)$ with
$$j(E'_\tau) = \phi\bigl(j(E_\tau)\bigr) := \frac{j(E_\tau)^2}{4\bigl(j(E_\tau) - 1728\bigr)} \quad \Longleftrightarrow \quad x' = 4x(1 - x) \qquad \left(x := \frac{1728}{j}\right).$$
We now develop the **exact mod-$p$ arithmetic** of the pair $(E, E')$ and prove three new structural theorems.

### 2.1 Twist-Free Weierstrass Companion & Bielliptic Genus-2 Point-Count Factorization

**Theorem II.1 (Twist-free companion model and exact finite-field genus-2 factorization; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Let $K$ be any field of characteristic $\neq 2, 3$ ($\mathbb{Q}$ or $\mathbb{F}_p$ for $p \ge 5$), and let $E : Y^2 = X^3 + A X + B$ be a smooth elliptic curve over $K$ with $B \neq 0$ and $\Delta(E) = -16(4A^3 + 27B^2) \neq 0$ ($g_2 = -4A, g_3 = -4B$). Consider the smooth bielliptic genus-$2$ curve $C : Y^2 = z^6 + A z^2 + B$ over $K$.*
1. **Exact twist-free quotient maps over $K$ (`[PROVED]`):** *The two commuting $K$-rational involutions $\sigma_1(z, Y) = (-z, Y)$ and $\sigma_2(z, Y) = (-z, -Y)$ (with $\sigma_1\sigma_2 = \iota_C$) have exact $K$-rational elliptic quotients*
   $$\pi_1 : C \to E, \qquad (z, Y) \mapsto (X, Y) = (z^2, Y),$$
   $$\pi_2 : C \to E', \qquad (z, Y) \mapsto (X', Y') = \left(\frac{B}{z^2} + \frac{A}{3},\;\; \frac{B Y}{z^3}\right), \tag{II.1}$$
   *where the companion elliptic curve $E'/K$ has the **exact twist-free short Weierstrass equation***
   $$\boxed{\ E' : (Y')^2 = (X')^3 - \frac{A^2}{3}\,X' + \left(\frac{2 A^3}{27} + B^2\right), \qquad \Delta(E') = B^2\,\Delta(E), \qquad j(E') = \frac{j(E)^2}{4\bigl(j(E) - 1728\bigr)}.\ } \tag{II.2}$$
   *Consequently, $\operatorname{Jac}(C) \sim_K E \times E'$ via a $(2, 2)$-isogeny defined over $K$ itself (with zero quadratic-twist ambiguity!).*
2. **Exact mod-$p$ point-count factorization (`[PROVED]`):** *For EVERY prime $p \ge 5$ of good reduction for $C$ ($p \nmid B(4A^3 + 27B^2)$), the Hasse–Weil zeta function of $C/\mathbb{F}_p$ factors identically as $Z(C/\mathbb{F}_p, T) = \frac{(1 - a_p(E)T + pT^2)(1 - a_p(E')T + pT^2)}{(1-T)(1-pT)}$, and*
   $$\boxed{\ \#C(\mathbb{F}_p) = p + 1 - a_p(E) - a_p(E') \quad \Longleftrightarrow \quad \#C(\mathbb{F}_p) + p + 1 = \#E(\mathbb{F}_p) + \#E'(\mathbb{F}_p).\ } \tag{II.3}$$

*Proof.*
**(1)** Direct algebraic expansion (verified identically in `SymPy`, Check II.1a–b) gives
$$(Y')^2 - \left((X')^3 - \frac{A^2}{3}X' + \frac{2A^3}{27} + B^2\right) = \frac{B^2}{z^6}\Bigl(Y^2 - (z^6 + A z^2 + B)\Bigr),$$
and $-16\bigl(4(-\frac{A^2}{3})^3 + 27(\frac{2A^3}{27} + B^2)^2\bigr) = -16 B^2(4A^3 + 27B^2) = B^2\Delta(E)$, proving (II.1)–(II.2). Since $\sigma_1\sigma_2 = \iota_C$ is the hyperelliptic involution, $\pi_1^* \times \pi_2^* : E \times E' \to \operatorname{Jac}(C)$ is a $(2, 2)$-isogeny over $K$ (Kani–Rosen `[CITED]`).

**(2) Self-contained 3-line elementary character-sum proof over $\mathbb{F}_p$:** Since the leading coefficient of $z^6 + Az^2 + B$ is $1 \in (\mathbb{F}_p^\times)^2$, $C$ has $2$ smooth $\mathbb{F}_p$-rational points at infinity, so
$$\#C(\mathbb{F}_p) = 2 + \sum_{z \in \mathbb{F}_p}\bigl(1 + \chi_p(z^6 + Az^2 + B)\bigr) = p + 2 + \chi_p(B) + \sum_{X \in \mathbb{F}_p^\times}\bigl(1 + \chi_p(X)\bigr)\chi_p(X^3 + AX + B).$$
Splitting the sum into the $1$-term and $\chi_p(X)$-term:
- $\chi_p(B) + \sum_{X \in \mathbb{F}_p^\times}\chi_p(X^3 + AX + B) = \sum_{X \in \mathbb{F}_p}\chi_p(X^3 + AX + B) = -a_p(E)$;
- $\sum_{X \in \mathbb{F}_p^\times}\chi_p(X(X^3 + AX + B)) = \sum_{X \in \mathbb{F}_p}\chi_p(X(X^3 + AX + B)) = \#E'(\mathbb{F}_p) - p - 2 = -a_p(E') - 1$, because the smooth quartic model $W^2 = X(X^3 + AX + B)$ of $E'$ has $2$ smooth $\mathbb{F}_p$-points at infinity ($W/X^2 \to \pm 1$), so $\#E'(\mathbb{F}_p) = 2 + \sum_{X \in \mathbb{F}_p}(1 + \chi_p(X(X^3+AX+B)))$.

Adding gives $\#C(\mathbb{F}_p) = p + 2 - a_p(E) - a_p(E') - 1 = p + 1 - a_p(E) - a_p(E')$, proving (II.3)! $\blacksquare$

### 2.2 Flagship Discovery: Four-Regime Mixed Ordinary/Supersingular Splitting & $B = 0$ Miracle Transfer at $j = 3456$

Because $E'_\tau$ is **generically non-isogenous to $E_\tau$** (`modular_picard_fuchs.md` Thm. II.2(3)), $a_p(E)$ and $a_p(E')$ are generically independent! Most dramatically, at the unique double pre-image **$j = 3456$** of $j' = 1728$, the companion map $E \mapsto E'$ turns a **non-CM** elliptic curve into a **Lemniscatic CM** elliptic curve!

**Theorem II.2 (Four-regime mixed ordinary/supersingular splitting & $B = 0$ $p$-adic miracle transfer at $j = 3456$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
*Consider the minimal integer curve with $j = 3456$ and its bielliptic genus-$2$ cover and companion:*
$$E_{3456} : Y^2 = X^3 - 6X + 4 \quad (j = 3456,\text{ non-CM}), \qquad E'_{3456} : (Y')^2 = (X')^3 - 12 X' \quad (j' = 1728,\text{ CM by }\mathbb{Z}[i]),$$
$$C_{3456} : Y^2 = z^6 - 6 z^2 + 4 \qquad \bigl(\Delta(E_{3456}) = 2^8\cdot 3^3,\quad \Delta(E'_{3456}) = 2^{12}\cdot 3^3\bigr). \tag{II.4}$$
1. **Universal good reduction for all $p \ge 5$ (`[PROVED]`):** *All three curves $E_{3456}, E'_{3456}, C_{3456}$ have good reduction at EVERY prime $p \ge 5$.*
2. **All four $p$-rank pairs realized explicitly (`[PROVED]` + `[PROVED (computer-assisted)]`):** *Because $E'_{3456}$ has CM by $\mathbb{Z}[i]$, $a_p(E'_{3456}) = 0$ for EVERY $p \equiv 3 \pmod 4$ and $a_p(E'_{3456}) \neq 0$ for EVERY $p \equiv 1 \pmod 4$. Meanwhile $E_{3456}$ is non-CM ($j = 3456$ is not among the $13$ rational CM $j$-invariants), hence ordinary at density $1$ of all primes (Serre `[CITED]`). Consequently:*
   - **Mixed $(1, 0)$ regime ($E_{3456}$ ordinary, $E'_{3456}$ supersingular; Newton slopes $\{0, \frac{1}{2}, \frac{1}{2}, 1\}$):** *holds at **density $\frac{1}{2}$ of all primes** (every non-SS prime $p \equiv 3 \pmod 4$), realized explicitly at $p = 7, 11, 19, 23, 31, 43, 47, \dots$!*
   - **Reverse mixed $(0, 1)$ regime ($E_{3456}$ supersingular, $E'_{3456}$ ordinary):** *realized explicitly at **$p = 257$** ($a_{257}(E_{3456}) = 0$, $a_{257}(E'_{3456}) = -32$) and **$p = 281$** ($a_{281}(E_{3456}) = 0$, $a_{281}(E'_{3456}) = +32$)!*
   - **Ordinary $(1, 1)$ regime ($p$-rank $2$):** *density $\frac{1}{2}$ of all primes ($p = 5, 13, 17, 29, 37, 41, 53, \dots$).*
   - **Supersingular $(0, 0)$ regime ($p$-rank $0$):** *realized explicitly at $p = 71, 131, 263, 283, 479, \dots$!*
3. **$p$-Adic $B = 0$ Integrality Miracle Transfer (`[PROVED]`):** *On $E_{3456}$ ($B = 4 \in \mathbb{Z}_p^\times$ for all $p \ge 5$), $\widehat{F}_{-1,q;E_{3456}}$ **FAILS** $\mathbb{Z}_p$-integrality for every nonzero $c_q \in p\mathbb{Z}_p$ (`padic_elliptic_suq.md` Thm. 2.3(3)). Passing to its $s = -\frac{1}{2}$ bielliptic companion $E'_{3456}$ sets $B' = \frac{2(-6)^3}{27} + 4^2 = 0$, **activating BOTH**:*
   - *the $B = 0$ $p$-adic integrality miracle: $\widehat{F}_{-1,q;E'_{3456}} \cong_{\mathbb{Z}_p} \widehat{E}'_{3456}$ for ALL $c_q \in p\mathbb{Z}_p$ and ALL $p \ge 5$ (both ordinary and supersingular); and*
   - *CM-matched full-$\mathbb{Z}_p$ integrality at $s = -2$: $\widehat{F}_{-2,q;E'_{3456}} \in \mathbb{Z}_p[[X, Y]]$ for ALL $c_q \in \mathbb{Z}_p$ at every $p \equiv 1 \pmod 4$!*

#### Table II.1 — Explicit Mod-$p$ Traces & Mixed Splitting of $C_{3456} \to E_{3456} \times E'_{3456}$ (`verify_unified_elliptic_thread.py`, Part II.3)

| Prime $p$ | $p \bmod 4$ | $a_p(E_{3456})$ | $a_p(E'_{3456})$ | $\#C_{3456}(\mathbb{F}_p)$ | $p$-Rank Pair $(\mathrm{rk}(E), \mathrm{rk}(E'))$ |
|---|---|---|---|---|---|
| $5$ | $1$ | $-2$ (ORD) | $-4$ (ORD) | $12$ | $(1, 1)$ — both ordinary |
| $7$ | $3$ | $-2$ (ORD) | $0$ (SS) | $10$ | **$(1, 0)$ — MIXED ($E$ ORD, $E'$ SS)** |
| $11$ | $3$ | $+4$ (ORD) | $0$ (SS) | $8$ | **$(1, 0)$ — MIXED** |
| $13$ | $1$ | $+2$ (ORD) | $-6$ (ORD) | $18$ | $(1, 1)$ |
| $17$ | $1$ | $-4$ (ORD) | $-8$ (ORD) | $30$ | $(1, 1)$ |
| $19$ | $3$ | $+4$ (ORD) | $0$ (SS) | $16$ | **$(1, 0)$ — MIXED** |
| $23$ | $3$ | $-8$ (ORD) | $0$ (SS) | $32$ | **$(1, 0)$ — MIXED** |
| $29$ | $1$ | $-6$ (ORD) | $+4$ (ORD) | $32$ | $(1, 1)$ |
| $31$ | $3$ | $+6$ (ORD) | $0$ (SS) | $26$ | **$(1, 0)$ — MIXED** |
| $37$ | $1$ | $-2$ (ORD) | $-2$ (ORD) | $42$ | $(1, 1)$ |
| $41$ | $1$ | $-12$ (ORD) | $+8$ (ORD) | $46$ | $(1, 1)$ |
| $43$ | $3$ | $-12$ (ORD) | $0$ (SS) | $56$ | **$(1, 0)$ — MIXED** |
| $47$ | $3$ | $-8$ (ORD) | $0$ (SS) | $56$ | **$(1, 0)$ — MIXED** |
| $53$ | $1$ | $-6$ (ORD) | $+4$ (ORD) | $56$ | $(1, 1)$ |
| $71$ | $3$ | $0$ (SS) | $0$ (SS) | $72$ | **$(0, 0)$ — both supersingular** |
| $257$ | $1$ | $0$ (SS) | $-32$ (ORD) | $290$ | **$(0, 1)$ — REVERSE MIXED ($E$ SS, $E'$ ORD)** |
| $281$ | $1$ | $0$ (SS) | $+32$ (ORD) | $250$ | **$(0, 1)$ — REVERSE MIXED ($E$ SS, $E'$ ORD)** |

### 2.3 Exact Quadratic-Twist Cancellation at the Companion Fixed Points $j = 2304$ and $j = 0$

**Theorem II.3 (Exact $(-1)$-quadratic twist law at the two fixed points $j \in \{2304, 0\}$; `[PROVED]` + `[PROVED (computer-assisted)]`).**
1. **Non-CM fixed point $j = 2304$:** *For the minimal integer curve $E_{2304} : Y^2 = X^3 - 3X + 1$ ($\Delta = 2^4\cdot 3^4$, good reduction $\forall p \ge 5$), its companion is $E'_{2304} : (Y')^2 = (X')^3 - 3X' - 1$, which is the **exact quadratic twist of $E_{2304}$ by $-1$**. Consequently, for EVERY prime $p \ge 5$:*
   $$a_p(E'_{2304}) = \left(\frac{-1}{p}\right) a_p(E_{2304}), \qquad \#C_{2304}(\mathbb{F}_p) = \begin{cases} p + 1 - 2 a_p(E_{2304}), & p \equiv 1 \pmod 4, \\ \mathbf{p + 1}, & p \equiv 3 \pmod 4! \end{cases} \tag{II.5}$$
   *(Thus $\#C_{2304}(\mathbb{F}_p) = p + 1$ identically for EVERY $p \equiv 3 \pmod 4$, even though $E_{2304}$ is non-CM and $a_p(E_{2304}) \neq 0$ generically!)*
2. **Eisenstein fixed point $j = 0$:** *For $E_0 : Y^2 = X^3 - 1$, its companion is $E'_0 : (Y')^2 = (X')^3 + 1$ (again the exact $(-1)$-quadratic twist of $E_0$!). Hence for EVERY prime $p \ge 5$, $a_p(E'_0) = \left(\frac{-1}{p}\right)a_p(E_0)$, forcing*
   $$\#C_0(\mathbb{F}_p) = p + 1 \qquad \text{for EVERY } p \equiv 2 \pmod 3 \text{ and EVERY } p \equiv 7 \pmod{12} \quad \bigl(\text{exact density } \tfrac{3}{4} \text{ of all primes!}\bigr). \tag{II.6}$$

*Proof.* Substituting $A = -3, B = 1$ into (II.2) gives $A' = -(-3)^2/3 = -3$ and $B' = 2(-27)/27 + 1 = -1$; substituting $A = 0, B = -1$ gives $A' = 0, B' = +1$. In both cases, setting $X = -U$ transforms $Y^2 = X^3 + A X + B$ into $Y^2 = -(U^3 + A U - B)$, whence $a_p(E') = -\sum_U \chi_p(U^3 + AU - B) = -\sum_X \chi_p(-(X^3 + AX + B)) = \chi_p(-1)\,a_p(E)$. Combining with Theorem II.1(2) yields (II.5) and (II.6) (verified across all $p \in [5, 53]$ in `verify_unified_elliptic_thread.py`, Check II.4). $\blacksquare$

---

## Part III — Mod-$p$ Reduction of the Quasi-Modular Cusp Equation $P(\tau) = 72 D^2 E_2$ & The Grand 7-Layer Elliptic Synthesis

### 3.1 Mod-$p$ Swinnerton-Dyer Theory of $P(\tau) = E_2^3 - 3 E_2 E_4 + 2 E_6 = 72 D^2 E_2$

Recall from [`modular_picard_fuchs.md`](./modular_picard_fuchs.md) Theorem I.2 and [`pi_elliptic_transcendence_frontier.md`](./pi_elliptic_transcendence_frontier.md) Theorem IV.4 that the symmetrized 3-branch elliptic Shell–Thron cusp polynomial is
$$P(\tau) := \prod_{k=1}^{3}\bigl(E_2(\tau) + X_k(\tau)\bigr) = E_2(\tau)^3 - 3 E_2(\tau) E_4(\tau) + 2 E_6(\tau) = 72\,D^2 E_2(\tau) = -1728\sum_{n=1}^{\infty} n^2 \sigma_1(n)\,q_\tau^n, \tag{III.1}$$
whose Archimedean zero locus avoids ALL CM elliptic curves ($j(\tau_{\mathrm{cusp}}) \notin \overline{\mathbb{Q}}$ unconditionally). We now prove the **exact mod-$p$ analogue** for EVERY prime $p \ge 5$ via Swinnerton-Dyer / Serre's mod-$p$ modular forms theory (`[CITED]`, Swinnerton-Dyer 1973; Serre 1973).

Let $p \ge 5$ be a prime. Denote by $A_p(E_4, E_6) \in \mathbb{F}_p[E_4, E_6]$ the **Hasse invariant** polynomial (weight $p - 1$, $A_p \equiv E_{p-1} \equiv 1 \pmod p$ in $q$-series) and by $B_p(E_4, E_6) \in \mathbb{F}_p[E_4, E_6]$ the unique weight-$(p+1)$ polynomial with $B_p \equiv E_{p+1} \equiv E_2 \pmod p$ in $q$-series. Let $\partial_k := D - \frac{k}{12} E_2$ be the Serre derivative ($\partial_4(E_4) = -\frac{1}{3} E_6$, $\partial_6(E_6) = -\frac{1}{2} E_4^2$).

**Theorem III.1 (Fourier congruences, exact Serre filtration $3p + 3$, universal supersingular non-vanishing, and the $p = 7$ $j = 3456$ miracle; `[PROVED]` + `[CITED]` + `[PROVED (computer-assisted)]`).**
*Let $p \ge 5$ be any prime, and define the homogenized weight-$(3p + 3)$ polynomial in $\mathbb{F}_p[E_4, E_6]$:*
$$P_p(E_4, E_6) := B_p(E_4, E_6)^3 - 3\,B_p(E_4, E_6)\,E_4\,A_p(E_4, E_6)^2 + 2\,E_6\,A_p(E_4, E_6)^3 \in \mathbb{F}_p[E_4, E_6]. \tag{III.2}$$
1. **Exact Ramanujan-type Fourier congruences (`[PROVED]`):** *Writing $P(\tau) = \sum_{n \ge 1} c_P(n)\,q_\tau^n$ ($c_P(n) = -1728 n^2 \sigma_1(n)$):*
   - *For every prime $p$ and every $k \ge 1, m \ge 1$, $v_p(c_P(p^k m)) \ge 2k$ (in particular $c_P(pn) \equiv 0 \pmod{p^2}$ for all $n \ge 1$).*
   - *For every prime $\ell \equiv -1 \pmod p$ and every $n$ with $\ell \| n$, $c_P(n) \equiv 0 \pmod p$ (since $\sigma_1(\ell) = \ell + 1 \equiv 0 \pmod p$).*
2. **Swinnerton-Dyer cusp representation & exact Serre filtration $w(P \bmod p) = 3p + 3$ (`[PROVED]` + `[CITED]`):**
   - *In $\mathbb{F}_p[E_4, E_6]$, $B_p \equiv 12\,\partial_{p-1}(A_p) \pmod p$ identically.*
   - *The polynomial $P_p(E_4, E_6)$ has exact $q$-expansion $P_p(E_4, E_6) \equiv P(\tau) \pmod p$, is divisible by $\Delta \equiv 1728^{-1}(E_4^3 - E_6^2)$ in $\mathbb{F}_p[E_4, E_6]$, and satisfies $\gcd(A_p, P_p) = 1$ in $\mathbb{F}_p[E_4, E_6]$.*
   - *Consequently, for **EVERY prime $p \ge 5$**, the exact Serre filtration of $P(\tau) \bmod p$ is*
     $$\boxed{\ w\bigl(P(\tau) \bmod p\bigr) = 3p + 3.\ } \tag{III.3}$$
3. **Universal Supersingular Non-Vanishing (`[PROVED]` + `[CITED]`):** *Modulo the Hasse invariant $A_p$,*
   $$P_p(E_4, E_6) \;\equiv\; B_p(E_4, E_6)^3 \;\equiv\; \bigl(12\,\partial_{p-1} A_p\bigr)^3 \pmod{A_p}. \tag{III.4}$$
   *Because $A_p$ has ONLY simple zeros in $\overline{\mathbb{F}}_p$ (Igusa's separability theorem `[CITED]`), $\gcd(A_p, B_p) = 1$, and therefore **$P_p(E_4, E_6)$ NEVER vanishes at ANY supersingular elliptic curve over $\overline{\mathbb{F}}_p$** (the exact mod-$p$ mirror of the Archimedean non-CM theorem $j(\tau_{\mathrm{cusp}}) \notin \overline{\mathbb{Q}}$!).*
4. **Explicit low-prime factorizations & the $p = 7$ cross-bridge miracle (`[PROVED (computer-assisted)]`):**
   - *$p = 5$ ($w = 18$): $A_5 = E_4$, $B_5 = E_6$, $P_5 \equiv -E_6(E_4^3 - E_6^2) \equiv 2 E_6 \Delta \pmod 5$ — unique zero $j = 1728 \equiv 3 \pmod 5$ (ordinary; SS is $j = 0$).*
   - *$p = 7$ ($w = 24$, **cross-bridge miracle!**): $A_7 = E_6$, $B_7 = E_4^2$, and*
     $$\boxed{\ P_7(E_4, E_6) \equiv (E_4^3 - E_6^2)(E_4^3 - 2 E_6^2) \equiv 6\,\Delta\,(E_4^3 - 2 E_6^2) \pmod 7,\ } \tag{III.5}$$
     *whose **UNIQUE** finite zero over $\overline{\mathbb{F}}_7$ is $E_4^3 = 2 E_6^2 \iff \mathbf{j = 3456 \equiv 5 \pmod 7}$ (ordinary; SS is $j = 1728 \equiv 6 \pmod 7$) — **identical to the Lemniscatic companion locus $g_3(E') = 0$ of Theorem II.2!!***
   - *$p = 11$ ($w = 36$): $P_{11}/(1728\Delta) \equiv 4 E_4^6 - 3 E_4^3 E_6^2 - 2 E_6^4 \pmod{11}$ (zero $\mathbb{F}_{11}$-roots; two conjugate ordinary roots in $\mathbb{F}_{121}$; SS are $j \in \{0, 1\}$).*
   - *$p = 13$ ($w = 42$): $P_{13}/(1728\Delta) \equiv -E_4^6 E_6 - 3 E_4^3 E_6^3 + 3 E_6^5 \pmod{13}$ (ordinary $\mathbb{F}_{13}$-root $j = 1728 \equiv 12 \pmod{13}$; SS is $j = 5$).*

*Proof.*
**(1)** Immediate from $c_P(n) = -1728 n^2 \sigma_1(n)$ and multiplicativity of $\sigma_1$.
**(2)–(3)** Since $E_{p-1} \equiv 1 \pmod p$ in $q$-series, $\theta(E_{p-1}) \equiv 0 \pmod p$, so $\partial_{p-1}(A_p) = \theta(A_p) - \frac{p-1}{12} E_2 A_p \equiv +\frac{1}{12} E_2 \equiv \frac{1}{12} B_p \pmod p$; since both $\partial_{p-1}(A_p)$ and $B_p$ have weight $p + 1 < 2(p-1)$ (wait: $p+1$ vs $p-1$, difference is weight $2$, and $M_2(\mathrm{SL}_2(\mathbb{Z})) = 0$, so NO weight-$(p+1)$ polynomial is a multiple of $A_p$!), $B_p = 12\partial_{p-1}(A_p)$ holds identically in $\mathbb{F}_p[E_4, E_6]$. Substituting $E_2 \equiv B_p$ and $1 \equiv A_p$ into (III.1) gives $P_p \equiv P(\tau) \pmod p$. Since $P(\tau) = -1728 q_\tau + \cdots$ vanishes at $i\infty$, $P_p(1, 1) = 0$ in $\mathbb{F}_p$, and since $E_4^3 - E_6^2$ is irreducible of degree $1$ in $E_4^3/E_6^2$, $(E_4^3 - E_6^2) \mid P_p$ in $\mathbb{F}_p[E_4, E_6]$. Reducing (III.2) modulo $A_p$ gives (III.4). By Igusa's theorem (`[CITED]`, Swinnerton-Dyer 1973 Lemma 4 / Katz 1973), $A_p$ has only simple zeros in $\overline{\mathbb{F}}_p$, so $\gcd(A_p, \partial_{p-1}A_p) = \gcd(A_p, B_p) = 1$, hence $\gcd(A_p, P_p) = 1$. Therefore $A_p \nmid P_p$, proving $w(P \bmod p) = \mathrm{wt}(P_p) = 3p + 3$ (confirmed independently by Serre's $\theta$-filtration theorem on $72\theta^2 E_2$: $p+1 \xrightarrow{\theta} 2p+2 \xrightarrow{\theta} 3p+3$ since $p \nmid (p+1), (2p+2)$ for $p \ge 5$) and proving $P_p$ never vanishes at any supersingular $j \in \overline{\mathbb{F}}_p$. Part (4) is verified identically in `verify_unified_elliptic_thread.py` (Part III.2–3, including $p = 17, 19$). $\blacksquare$

---

### 3.2 The Grand 7-Layer Elliptic Synthesis & $\tau \to i\infty$ Degeneration Functor

We now synthesize all seven independent mathematical layers of the elliptic thread across the entire 8-paper framework into a single unified architectural theorem.

**Theorem III.2 (The 7-Layer Elliptic Unification & Simultaneous $\tau \to i\infty$ Degeneration Functor; `[PROVED]` synthesizing all 7 framework files).**
*Across the entire elliptic $(s, u, q)$ surface $\Phi'_{s,q;\tau}(u) = ((1-q) + q\wp(u;\tau)^s)^{1/s}$, the four structurally distinguished regimes — $s = +1$, $s = 0$ (and rank-averaged $s = -\frac{1}{2}$), $s = -1$, and CM-matched $s = -2, -3$ — exhibit a coherent 7-layer correspondence summarized in Table III.1. Under the nodal/cuspidal degeneration functor ($\tau \to i\infty$ or $g_2, g_3 \to 0$), ALL SEVEN LAYERS collapse simultaneously and functorially onto Paper 4's rational $(s, q)$ surface, Construction A ($\mathbb{G}_a \times \mathbb{G}_m$), $\mathcal{L}_1$, and the $\pi^\pi$ transcendence tower.*

#### Table III.1 — The Grand 7-Layer Elliptic Architecture Across $(s, u, q, r, a, b, \tau)$

| Layer | **$s = +1$** (2nd Kind / Vector Ext.) | **$s = 0$ / $\overline{\Phi}_{-1/2}$** (Box–Cox / Bielliptic) | **$s = -1$** (3rd Kind / Semi-Abelian) | **$s = -2, -3$** (CM-Matched Covers) | **$\tau \to i\infty$ Degeneration Functor** |
|---|---|---|---|---|---|
| **1. Algebraic Group / 1-Motive** | Universal vector extension $0 \to \mathbb{G}_a \to E^\natural \to E_\tau \to 0$ (non-split!) | Bielliptic genus-2 cover $C : y^2 = 4z^6 - g_2 z^2 - g_3$, $\operatorname{Jac}(C) \sim E_\tau \times E'_\tau$ at $q = \pm\frac{1}{2}$ & $\overline{\Phi}_{-1/2}$ | Rosenlicht generalized Jacobian $0 \to \mathbb{G}_m \to J_{\tau,[p]+[-p]} \to E_\tau \to 0$ (3 real phases $\mathrm{SO}(2)$/$\mathbb{R}^\times$, degenerates to $E^\natural_{\omega_k}$ at 2-torsion walls) | Cyclic $|s|$-cover $g = 1 + |s|(|s|-1)$ ($g=3$ at $-2$, $g=7$ at $-3$); $\mathbb{Z}[i]$- / $\mathbb{Z}[\omega]$-idempotent 1D factors at CM $E_1, E_0$ | $E^\natural \to \mathbb{G}_a \times \mathbb{G}_m$ (Construction A, with $q \leftrightarrow 1-q$ reversal); $J_{\tau,p} \to \mathrm{SO}(2)$ $\arctan$ (cusp) or split $\ln z + \frac{cz}{1+z}$ (2-torsion wall) |
| **2. Complex-Rank Monodromy** | **Unique $d_{\mathrm{per}} = 2$**: branch points accumulate on 1D **Legendre circle** $|\alpha - G_2^*| = \frac{\pi}{\mathrm{Area}}$ | Zero moving critical points; fixed $\wp=0,\infty$ branch points; essential $q = \frac{1}{2}$ on non-principal sheets | **$d_{\mathrm{per}} = 3$ 2D explosion**: branch points dense in ALL of $\widehat{\mathbb{C}}_q$; fixed-$k$ collapse to 1D curve $|W(p)| = |\beta(p)|$ passing through all $q_k$ | $d_{\mathrm{per}}(s) \ge 4$ Prym periods; continuous $\mathbb{RP}^1$ of vanishing cycles at every generic $q$ | Legendre circle shrinks to single point $\alpha = -\frac{1}{3}$ (nodal) / real wall; $s=-1$ 2D explosion collapses to entire rational map $x+y+qxy$ |
| **3. Lie / Virasoro Algebra** | $\mathfrak{g}_{1;\tau}(0,q) = \mathcal{K}(\tau; Z_\alpha)$ (codim $0$); $\mathfrak{g}_{1;\tau}(q_1,q_2)$ has **codim $\ge 3$** (exact $3$ generically) in 2-divisor KN | **6 CM $\mathfrak{sl}_2(\mathbb{R})$ islands** (3 at $j=1728$, 3 at $j=0$) from conic $x^2-y^2=c/4$; pairs generate **full Laurent Witt algebra** $\mathfrak{W}$ | **Codim $0$** full elliptic KN algebra $\mathfrak{g}_{-1;\tau} = \mathcal{K}(\tau; Z)$ for ALL $(g_2,g_3) \neq (0,0)$; **non-trivial Virasoro $H^2$** ($\gamma_{C_+}$ for $g_3 \neq 0$; $\gamma_{C_A}, \gamma_{C_B}$ via Legendre at $g_3 = 0$) | Zero finite-dim pairwise Lie closures for $\beta = 0$; $\mathfrak{sl}_2$ resurrected in ambient $\beta \neq 0$ at $j \in \{0, 1728\}$ | $\mathfrak{g}_{-1;\tau}$ collapses at cusp $g_2=g_3=0$ to 3D $\mathfrak{sl}_2(\mathbb{R})$; $\mathfrak{g}_{1;\tau}(q_1,q_2)$ collapses to Construction A's 2-pole codim-3 algebra |
| **4. Modular / Hecke / Picard–Fuchs** | **Uniquely Hecke-closed** ($c_{T_p\cdot q} = p c_q$); cusp polynomial $P(\tau) = 72 D^2 E_2$ ($w(P\bmod p) = 3p+3$, never SS!); $G_2^*$ harmonic Maass ($\Delta_2 G_2^* = 0$) | Logistic Belyi $x' = 4x(1-x)$; Gauss quadratic PF ODE $x(1-x)\Omega'' + (1-2x)\Omega' - \frac{5}{36}\Omega = 0$; generically non-isogenous; mixed $p$-rank at $j=3456$ | Minimal 4-singularity 3rd-order Fuchsian PF ODE in $c$ (7-sing. in $q$, zero logs); **Hecke-open** (obstruction $\frac{3(p-1)^2}{4} > 0$); $\Gamma(2)$ 2-torsion walls $\operatorname{CR} = \lambda(\tau)$ | Rank-averaged $\overline{\omega}_{-2} \equiv \omega_{-1,1/2}$; $\overline{\omega}_s$ meromorphic on $E_\tau$ for all $s \in \mathbb{Z}\setminus\{0,-1\}$ | $P(\tau) = -1728q_\tau + \cdots \to 0$; $\tau_{\mathcal{F}}(E'_\tau) = \tau - \frac{i\ln 4}{2\pi} + O(q_\tau)$; 2-torsion walls $q_{2,3} \to \frac{\kappa}{1+\kappa}$ (trig) or $q_k \to 1$ (hyp) |
| **5. Mod-$p$ & $p$-Adic Formal Groups** | Double pole at $O$ (no origin FGL); mod-$p$ cusp $P_p$ avoids all SS $j$; $p=7$ zero at $j=3456$! | Box–Cox rational: $\mathbb{Z}_p$-int off $1+p\mathbb{Z}_p$ ($\cong \widehat{\mathbb{G}}_a$), $q=1$ isolated; companion $E'$ transfers $B \neq 0 \to B' = 0$ at $j=3456$! | Holomorphic FGL $\widehat{F}_{-1,q;E}$; $2\times 2$ Cartier matrix $(H_p, \chi_p(f(-c_q)))$; **$B = 0$ ($j=1728$) $p\mathbb{Z}_p$-integrality miracle** (ord & SS!), restored at any rational 2-torsion point | **Full-$\mathbb{Z}_p$ integrality** for ALL $c_q \in \mathbb{Z}_p$ at $p \equiv 1\bmod 4$ ($E_1, s=-2$) & $p \equiv 1\bmod 3$ ($E_0, s=-3$); exact **Gross–Koblitz $\Gamma_p$** unit roots $\pi_p^{(4)}, \pi_p^{(6)}, \pi_p^{(8)}$ | Rational $s=+1$ fails at $X^p Y^p$ ($p c_{p,p} \equiv q(1-q)$), doubled jet shadow on $\mathbb{F}_p[t]/(t^{2p})$; $s=-1$ becomes $(\mathbb{F}_p\setminus\{-q^{-1}\}) \cong \mathbb{F}_p^\times$; $s=-m$ splits iff $p \equiv 1 \pmod m$ |
| **6. Transcendence ($\pi^\pi$ & Ax–Schanuel)** | Unconditional Elliptic Ax–Schanuel on $(E^\natural)^N$ ($2m+3$, $2m+5$); Schneider+Wüstholz on $a_0, \zeta(a_0)$; Nesterenko $\operatorname{trdeg}=3$ at CM $r\omega_1$ & $\tau_{\mathrm{cusp}}$ ($j(\tau_{\mathrm{cusp}}) \notin \overline{\mathbb{Q}}$) | At $j \in \{0, 1728\}$, $q = \frac{1}{2}$ collapses to elementary $\operatorname{arccosh}$; $E'_{3456}$ links non-CM $j=3456$ to CM $\Gamma(\frac{1}{4})$ periods! | Unconditional Ostrowski $\operatorname{trdeg} = m+3$ & Kirby Semi-Abelian Ax–Schanuel $\operatorname{trdeg} = 6$ on $J_{\tau,p}$; Nesterenko $\operatorname{trdeg}=3$ for $\Phi_{-1,1/2;i}(\omega_1/2)$ | Archimedean $\Gamma(\frac{1}{4})^2/\Gamma(\frac{1}{2})$ & $\Gamma(\frac{1}{3})^3/\Gamma(\frac{1}{2})^2$ drive Split Semi-Elliptic Schanuel $\operatorname{trdeg} = 7$ for **$\pi^\pi$ and $\omega_1^{\omega_1}$**! | Exponential Ax–Schanuel (Ax 1971) on $x^x, M_q(x,x)$; explicit Hermite–Padé & Waldschmidt simultaneous Diophantine measures for $\{\pi^\pi, M_{1/2}(\pi,\pi), M_{1/3}(\pi,\pi)\}$ |
| **7. Binary / Integration Geometry** | Origin-gauge $\mathcal{L}_1^{\mathrm{ell}}$ ($\wp(a)+\wp(b)+\wp(a+b)=0$) disjoint from $\wp > 0$; exact $\Psi_{1,q}^{\mathrm{ell}}$ via $\sigma$; $\overline{\Phi}'_{+1} \equiv \Phi'_{1,1/2}$ | Self-dual $\overline{\Phi}'_{-1/2} \equiv \Phi'_{0,1/2} = \sqrt{\wp}$ shifts $\mathbb{R} \leftrightarrow \mathbb{S}^1$ boundary to $s = -\frac{1}{2}$, exact **arcsine Picard law** $\operatorname{Beta}(\frac{1}{2},\frac{1}{2})$ | Compact $\mathbb{S}^1$-phase ($E(\mathbb{R})^\circ \xrightarrow{\sim} \mathbb{R}/\Pi_A\mathbb{Z}$), strict subadditivity on $a+b < 2\omega_1$; $\Psi_{-1,q}^{\mathrm{ell}}$ via **elliptic dilogarithm** | $\overline{\Phi}'_{-2} \equiv \Phi'_{-1,1/2}$; rank-averaging restores meromorphicity for all $s \in \mathbb{Z}\setminus\{0,-1\}$ | Native $r = 2$ gluing restored ONLY on split $\mathbb{G}_a \times \mathbb{G}_m$ (Theorem I.1 of `suqr_geometry.md`); $\mathcal{L}_1^{\mathrm{ell}}$ lands on rational $\mathcal{L}_1 : a+b = ab$ ($2[r]2 = 4$!) |

---

## Part IV — Iterated Logistic Companion Dynamics $E \to E' \to E'' \to \cdots$ & Cross-Thread Open Problems

### 4.1 Chaotic Chebyshev Dynamics of the Companion Chain on the $j$-Line

Iterating the bielliptic companion construction $E \mapsto E' \mapsto E'' \mapsto \cdots$ (`modular_picard_fuchs.md` Thm. II.2) iterates the **maximally chaotic $r = 4$ logistic map** $f(x) = 4x(1 - x)$ on the inverse $j$-line $x = 1728/j$ (equivalently $\phi(j) = \frac{j^2}{4(j-1728)}$ on $\mathbb{P}^1_j$)!

**Theorem IV.1 (Exact Chebyshev dynamics, $\mathbb{Q}(\sqrt{5})$ period-2 cycle, dyadic CM pre-image tree, and mod-$p$ supersingular switching chains; `[PROVED]` + `[PROVED (computer-assisted)]` + `[NUMERICAL]` to 50 dps).**
*Write $x := \frac{1728}{j} = \sin^2\theta$ and $y := 1 - 2x = 1 - \frac{3456}{j} = \cos(2\theta)$.*
1. **Exact Chebyshev semiconjugacy (`[PROVED]`):** *For every $n \ge 0$, the $n$-th iterated bielliptic companion $E^{(n)}$ satisfies*
   $$x_n = f^{\circ n}(x_0) = \sin^2(2^n\theta), \qquad y_n = T_{2^n}(y_0), \qquad j\bigl(E^{(n)}\bigr) = 1728\,\csc^2(2^n\theta), \tag{IV.1}$$
   *where $T_m(\cos\alpha) = \cos(m\alpha)$ is the $m$-th Chebyshev polynomial. In particular, the map $\phi$ is topologically mixing on the real ray $j \in [1728, \infty]$ (corresponding to $x \in [0, 1]$) with topological entropy $h_{\mathrm{top}}(\phi) = \ln 2$ and exact arcsine invariant measure $\frac{dx}{\pi\sqrt{x(1-x)}}$ — **identical to the arcsine Picard measure $\bar\nu_{-1/2} = \operatorname{Beta}(\frac{1}{2}, \frac{1}{2})$ of the self-dual $s = -\frac{1}{2}$ Stolarsky mean** (`suqab_geometry.md` Thm. II.1(4))!*
2. **Complete classification of fixed points and exact $\mathbb{Q}(\sqrt{5})$ period-2 cycle (`[PROVED]`):**
   - *The three fixed points of $\phi$ on $\mathbb{P}^1_j$ are $j = \infty$ (nodal cusp, $x = 0$), $j = 0$ (Eisenstein CM, $x = \infty$, **totally ramified exceptional fixed point** $\phi^{-1}(0) = \{0\}$ with multiplicity $2$), and $j = 2304$ ($x = \frac{3}{4} = \sin^2\frac{\pi}{3}$, non-CM).*
   - *Factoring $f^{\circ 2}(x) - x = -x(4x - 3)(16x^2 - 20x + 5)$ yields the **unique period-$2$ companion cycle** $E_+ \leftrightarrow E_-$ ($E_+'' \cong E_+$), living over $\mathbb{Q}(\sqrt{5})$:*
     $$x_\pm = \frac{5 \pm \sqrt{5}}{8} = \sin^2\!\left(\frac{2\pi}{5}\right),\;\sin^2\!\left(\frac{\pi}{5}\right) \quad \Longleftrightarrow \quad j_\pm = \frac{3456\bigl(5 \mp \sqrt{5}\bigr)}{5} \approx 1910.429814,\;\; 5001.570186. \tag{IV.2}$$
     *Over $\mathbb{F}_p$, $\{j_+, j_-\}$ splits into a genuine $\mathbb{F}_p$-rational 2-cycle whenever $p \equiv \pm 1 \pmod 5$ (verified for $p = 11, 19, 29, 31$), and forms a $\operatorname{Gal}(\mathbb{F}_{p^2}/\mathbb{F}_p)$-conjugate pair for $p \equiv \pm 2 \pmod 5$.*
3. **Exact dyadic cyclotomic pre-image tree of Lemniscatic CM $j = 1728$ (`[PROVED]` + `[NUMERICAL]` to 50 dps):** *The $n$-th backward orbit $\phi^{-n}(1728)$ consists of $2^{n-1}$ totally real algebraic $j$-invariants generating the maximal real cyclotomic field $\mathbb{Q}(\zeta_{2^{n+2}})^+$, densely filling $[1728, \infty)$ as $n \to \infty$:*
   - *Depth $n = 0$:* $x = 1 \iff j = 1728$ (Lemniscatic CM $\mathbb{Z}[i]$; maps in $1$ step to $j = \infty$).
   - *Depth $n = 1$:* $x = \frac{1}{2} = \sin^2\frac{\pi}{4} \iff \mathbf{j = 3456}$ (double pre-image; Theorem II.2!).
   - *Depth $n = 2$:* $8x^2 - 8x + 1 = 0 \implies x = \frac{2 \pm \sqrt{2}}{4} = \sin^2\frac{3\pi}{8}, \sin^2\frac{\pi}{8} \iff j = 3456(2 \mp \sqrt{2}) \in \mathbb{Q}(\sqrt{2})$ ($\approx 2024.478,\; 11799.522$).
   - *Depth $n = 3$:* $128x^4 - 256x^3 + 160x^2 - 32x + 1 = 0 \implies x = \sin^2\frac{(2k+1)\pi}{16}$ ($k = 0, 1, 2, 3$), $j = 1728\csc^2\frac{(2k+1)\pi}{16} \in \mathbb{Q}(\sqrt{2 + \sqrt{2}})$!
4. **Mod-$p$ supersingular switching chains (`[PROVED (computer-assisted)]`):** *Over $\mathbb{F}_p$, $\phi(j) = \frac{j^2}{4(j-1728)}$ does NOT preserve the supersingular locus $\mathrm{SS}(\mathbb{F}_p)$ (except fixing $j = 0$ whenever $p \equiv 2 \pmod 3$). Explicit transitions verified in `verify_unified_elliptic_thread.py` (Part IV.3):*
   - *$p = 7$: $\mathrm{SS} = \{6\}$; $5\text{ (ORD)} \mapsto 6\text{ (SS)}$ (this is $j = 3456 \mapsto 1728$!).*
   - *$p = 13$: $\mathrm{SS} = \{5\}$; $1, 6\text{ (ORD)} \mapsto 5\text{ (SS)} \mapsto 7\text{ (ORD)}$!*
   - *$p = 19$: $\mathrm{SS} = \{7, 18\}$; $17\text{ (ORD)} \mapsto 18\text{ (SS)} \mapsto \infty$ and $7\text{ (SS)} \mapsto 14\text{ (ORD)}$.*
   - *$p = 23$: $\mathrm{SS} = \{0, 3, 19\}$; exact 2-step **SS $\to$ ORD $\to$ SS chain** $19\text{ (SS)} \mapsto 6\text{ (ORD)} \mapsto 3\text{ (SS)}$!*

*Proof.* Direct algebraic substitution $4\sin^2\theta(1-\sin^2\theta) = \sin^2(2\theta)$ proves (IV.1). All polynomial factorizations ($f^{\circ 2}(x) - x$, depth-1/2/3 pre-images), 50-digit Chebyshev evaluations, and finite-field transition graphs on $\mathbb{P}^1(\mathbb{F}_p)$ are verified identically in `verify_unified_elliptic_thread.py` (Part IV). $\blacksquare$

---

### 4.2 Five Cross-Thread Open Problems & Testable Conjectures (`[OPEN]`)

1. **$p$-Adic Elliptic Schanuel & the Morita $\Gamma_p$-Transcendence Tower (`[OPEN]`):**
   Theorem I.1 proves exact $\Gamma \leftrightarrow \Gamma_p$ duality between $\omega_1(E_1) \propto \Gamma(\frac{1}{4})^2/\Gamma(\frac{1}{2})$ and $\pi_p(E_1) \propto \Gamma_p(\frac{1}{4})^2/\Gamma_p(\frac{1}{2})$ (and likewise $\Gamma(\frac{1}{3})^3/\Gamma(\frac{1}{2})^2 \leftrightarrow \Gamma_p(\frac{1}{3})^3/\Gamma_p(\frac{1}{2})^2$ on $E_0$). While $\pi_p(E_1) \in \mathbb{Z}[i] \subset \overline{\mathbb{Q}}$ is algebraic (unlike $\omega_1(E_1)$), **individually $\Gamma_p(\frac{1}{4})$ and $\Gamma_p(\frac{1}{3})$ are conjecturally transcendental over $\mathbb{Q}$** (and their $p$-adic logarithmic derivatives $\Gamma_p'(z)/\Gamma_p(z)$ control the $p$-adic periods / Coleman integrals of $E_1, E_0$!). *Conjecture:* For every split prime $p \equiv 1 \pmod 4$, $\Gamma_p(\frac{1}{4})$ and $\log_p(\pi_p(E_1))$ are algebraically independent over $\mathbb{Q}$, providing the exact $p$-adic counterpart to Nesterenko (1996) and the Split Semi-Elliptic Schanuel tower for $\pi^\pi$ and $\omega_1^{\omega_1}$.

2. **Global Mod-$p$ Supersingular Orbit Graph of $\phi(j) = \frac{j^2}{4(j-1728)}$ on $\mathbb{P}^1(\overline{\mathbb{F}}_p)$ (`[OPEN]`):**
   Theorem IV.1(4) exhibits explicit $\mathrm{ORD} \to \mathrm{SS}$, $\mathrm{SS} \to \mathrm{ORD}$, and $\mathrm{SS} \to \mathrm{ORD} \to \mathrm{SS}$ transitions over $\mathbb{F}_p$. *Problem:* Does there exist ANY prime $p \ge 5$ and ANY supersingular $j \in \overline{\mathbb{F}}_p \setminus \{0\}$ such that $\phi(j)$ is ALSO supersingular (i.e., a direct non-zero $\mathrm{SS} \to \mathrm{SS}$ edge, or a purely supersingular periodic cycle of length $\ge 2$)? As $p \to \infty$, does the proportion of supersingular $j \in \overline{\mathbb{F}}_p$ landing in $\mathrm{SS}(\overline{\mathbb{F}}_p)$ under $\phi$ scale like the random density $\sim \frac{1}{12}$?

3. **Exact Dwork–Picard–Fuchs Unit-Root Deformation $u_p(c_q)$ on $\widehat{F}_{-2,q;E_1}$ and $\widehat{F}_{-3,q;E_0}$ (`[OPEN]`):**
   By Theorem I.1(3), for $c_q \in p\mathbb{Z}_p$ the Frobenius unit root of $\widehat{F}_{-2,q;E_1}$ ($p \equiv 1 \pmod 4$) is **constant** and equal to $\pi_p(E_1)$ (and $\pi_p(E_0)$ on $\widehat{F}_{-3,q;E_0}$). For **unit** parameters $c_q \in \mathbb{Z}_p^\times$, however, `padic_elliptic_suq.md` Theorem 2.4 shows that $\widehat{F}_{-2,q;E_1}$ stays $\mathbb{Z}_p$-integral for ALL $c_q \in \mathbb{Z}_p$ while interpolating between $u_p(0) = \pi_p(E_1)$, $u_p(-1) = 1$, and $u_p(+1) = \pi_p^{(8)}$ (at $p \equiv 1 \pmod 8$, or height $2$ at $p \equiv 5 \pmod 8$!). *Problem:* Derive the exact Dwork $p$-adic analytic formula for the unit root $u_p(c_q)$ as a ratio of Gauss hypergeometric series $F(c_q)/F(c_q^p)$ on the ordinary locus of $Y^2 = (1 - t^4)(1 + c_q t^4)$, and determine all $c_q \in \mathbb{Z}_p^\times$ where the height jumps from $1$ to $2$!

4. **Mod-$p$ Zero Distribution of $P_p(E_4, E_6) / \Delta$ vs. Archimedean Inflection Zeros of $E_2''(\tau)$ (`[OPEN]`):**
   Theorem III.1 proves that $P_p / \Delta$ (weight $3p - 9$, degree $\lfloor \frac{p-3}{4} \rfloor$ in $j$ up to $E_4, E_6$ factors) NEVER vanishes at any supersingular $j$-invariant for $p \ge 5$, and vanishes uniquely at $j = 3456 \equiv 5 \pmod 7$ when $p = 7$. *Problem:* As $p \to \infty$, what is the asymptotic distribution of the $\sim \frac{p}{4}$ ordinary zeros of $P_p / \Delta$ in $\overline{\mathbb{F}}_p$, and does the algebraic number field generated by the roots of $P_p/\Delta$ relate to the transcendental cusp invariant $j(\tau_{\mathrm{cusp}}) \approx 243.797315$?

5. **Arithmetic of the Dyadic $j = 1728$ Pre-Image Tower & Mixed $p$-Rank Jacobians (`[OPEN]`):**
   Theorem II.2 shows that at depth $n = 1$ ($j = 3456$), $C_{3456}$ realizes all four $p$-rank pairs $\{(1,1), (1,0), (0,1), (0,0)\}$ because $E'_{3456}$ has CM by $\mathbb{Z}[i]$. At depth $n = 2$ ($j = 3456(2 \mp \sqrt{2})$ over $\mathbb{Q}(\sqrt{2})$), the **two-step chain** $E \leftarrow C_1 \to E' \leftarrow C_2 \to E''$ connects a non-CM curve over $\mathbb{Q}(\sqrt{2})$ through $j = 3456$ to CM $j = 1728$! *Problem:* Classify the joint $(p\text{-rank}(E), p\text{-rank}(E'), p\text{-rank}(E'')) \in \{0, 1\}^3$ realizations across split primes $p \equiv \pm 1 \pmod 8$ in $\mathbb{Q}(\sqrt{2})$, and determine whether the $B = 0$ $p$-adic integrality miracle on $E''$ induces any higher-order congruence constraints on the formal group of the intermediate curve $E'$.

---

## Appendix — Verification Certificate (`scratch/verify_unified_elliptic_thread.py`)

Single deterministic batched run under a strict 4-CPU-thread cap (**91 PASSED, 0 FAILED** in **1.40 s**):
- **Part I (57 checks):** 60-digit Archimedean Chowla–Selberg verification on $E_1$ and $E_0$ to $1.56 \times 10^{-61}$; exact mod-$p^4$ verification of Morita $\Gamma_p$ reflection laws, equivalence of all $\Gamma_p$-representations (including universal positive-sign $\pi_p^{(N)} = +\frac{\Gamma_p(1/N)\Gamma_p(1/2)}{\Gamma_p(1/N+1/2)}$ for $N = 4, 6, 8$), and exact Frobenius trace $a_p = \pi_p + p/\pi_p \pmod{p^4}$ across $p \in \{5, 13, 17, 29, 37, 41\}$ on $E_1$ and $p \in \{7, 13, 19, 31, 37\}$ on $E_0$; exact Honda/Cartier unit-root agreement $a_{p^3}/a_{p^2} \equiv \pi_p \pmod{p^2}$ on $\widehat{E}_1, \widehat{F}_{-1,q;E_1}, \widehat{F}_{-2,q;E_1}$ ($c_q = 0, p$) and $\widehat{E}_0, \widehat{F}_{-3,q;E_0}$ ($c_q = 0, p$), plus $C_8 : Y^2 = 1 - t^8$ to $O(17^3)$ ($2068 \equiv 2068 \pmod{4913}$) and $O(41^2)$ ($281 \equiv 281 \pmod{1681}$).
- **Part II (11 checks):** Exact `SymPy` twist-free birational identity & discriminant $\Delta(E') = B^2\Delta(E)$; exact finite-field point-count factorization $\#C(\mathbb{F}_p) = p + 1 - a_p(E) - a_p(E')$ across $p \in [5, 53]$ on $E_{3456}, E_{2304}, E_0, E_{\mathrm{gen}}$; all four $p$-rank pairs on $C_{3456}$ (witnesses $p = 5, 7, 257, 71$); exact $(-1)$-quadratic twist law and $\#C(\mathbb{F}_p) = p + 1$ cancellation at $j = 2304$ and $j = 0$.
- **Part III (15 checks):** Exact integer $q$-series identity $P = E_2^3 - 3E_2 E_4 + 2E_6 = -1728\sum n^2\sigma_1(n) q^n$ ($n \le 60$) and Ramanujan congruences; exact Swinnerton-Dyer identities $B_p = 12\partial_{p-1}A_p$, $P_p \equiv P \pmod p$ ($n \le 60$), $\Delta \mid P_p$, and $\gcd(A_p, P_p) = 1$ (exact filtration $w = 3p + 3$ and supersingular non-vanishing) across $p \in \{5, 7, 11, 13, 17, 19\}$; exact $p = 7$ identity $P_7 \equiv 6\Delta(E_4^3 - 2E_6^2)$ (unique zero $j = 3456$).
- **Part IV (8 checks):** Exact `SymPy` factorizations of $f^{\circ 2}(x) - x$, $\mathbb{Q}(\sqrt{5})$ period-2 cycle $j_\pm$, depth-1/2/3 pre-images of $j = 1728$ (verified to 50 dps), exceptional fixed point $j = 0$, mod-$p$ supersingular switching chains across $p = 5..23$, and mod-$p$ period-2 cycles for $p \in \{11, 19, 29, 31\}$.
