# Explicit Quantitative Effective Transcendence & Simultaneous Irrationality Measures for the Four 5D $\pi^\pi$ Disjunctions

> *Direct foundations:* [`pi_elliptic_transcendence_frontier.md`](file:///D:/Math/operator_theory/theorems/pi_elliptic_transcendence_frontier.md) (Paper 9 Part I — self-contained Hermite–Padé $\exp(-48 H^2\ln H)$ & Waldschmidt algebraic measure template), [`pi_pi_unified_group_jets_5d7d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_unified_group_jets_5d7d.md) ($\pi$-free HL conjugate-pair triple $\{\pi^\pi, y^*(\pi, \pi), r_{\mathrm{eff}}\}$, Strip-2 tetration triple, and GS fold-pair $\{y_{\mathrm{fold}}^+, y_{\mathrm{fold}}^-\}$), [`arithmetic_elliptic_pi_synthesis_5d.md`](file:///D:/Math/operator_theory/theorems/arithmetic_elliptic_pi_synthesis_5d.md) (3-term Dirichlet pure self-power triple $\{\pi^\pi, L(1, \chi_4)^{L(1, \chi_4)}, L(1, \chi_{-3})^{L(1, \chi_{-3})}\}$), and [`transcendental_operations_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/transcendental_operations_forcing_5d.md) (Global 2-vs-3-vs-4 collapsed-line sharpness theorem).  
> *Verification script:* [`scratch/verify_pi_pi_effective_measures_5d.py`](file:///D:/Math/operator_theory/scratch/verify_pi_pi_effective_measures_5d.py) (**ALL assertions & 125-dps census checks PASS in $4.43\,\mathrm{s}$**, exit code `0`, strictly $\le 4$ CPU threads: exact `SymPy` symbolic proofs + 125-dps `mpmath` validations giving $> 100$ certified digits).

**Date:** 2026-12-13  
**Scope:** Upgrades ALL FOUR qualitative unconditional 5D transcendence disjunctions of the $\pi^\pi$ program into **explicit, quantitative, unconditional effective transcendence and simultaneous Diophantine approximation measures** — combining a zero-black-box Hermite–Padé construction, a universal zero-multiplicity-loss polynomial-to-root bridge, explicit Baker–Wüstholz (1993) / Waldschmidt (1993, 2000) / Laurent–Roy (1999) bounds with exact degree and height exponents, a proved `[NULL]` obstruction against naive $\mu(\pi)$-substitution, and a 100+ digit simultaneous LLL, PSLQ, and continued-fraction Diophantine census.

---

## 0. Epistemic Provenance, External Theorems, Universal Polynomial-to-Root Bridge, and Executive Verdict Table

### 0.1 Strict Epistemic Provenance Legend

| Tag | Meaning |
|---|---|
| **`[PROVED (unconditional)]`** | Complete, self-contained proof in this document using **only** elementary/analytic/algebraic arguments and named proved theorems listed in §0.2. |
| **`[PROVED (computer-assisted)]`** | Proof incorporates exact symbolic (`SymPy`) or finite-range certified (`mpmath`) verification executed in [`verify_pi_pi_effective_measures_5d.py`](file:///D:/Math/operator_theory/scratch/verify_pi_pi_effective_measures_5d.py). |
| **`[CITED]`** | Named published theorem from transcendental number theory (exact citation and hypothesis scope in §0.2). |
| **`[NUMERICAL]`** | High-precision 125-dps `mpmath` evaluation, PSLQ null test, continued-fraction census, or simultaneous LLL search; never substitutes for a proof. |
| **`[NULL]`** | Proved impossibility or obstruction (e.g., why combining Baker–Wüstholz $m = 3$ with Salikhov/Zeilberger–Zudilin $\mu(\pi) \le 7.103206$ cannot close the gap on $\Lambda_1 = \pi\ln 2$ alone). |
| **`[OPEN]`** | Open mathematical problem sharply delineated by this study (individual transcendence of $\pi^\pi, y^*(\pi, \pi), y_{\mathrm{fold}}^+(\pi, \pi), L(1, \chi_4)^{L(1, \chi_4)}$, and non-vanishing of $\Delta_{23}$ alone = Strong Four Exponentials). |

### 0.2 External Theorems Cited (With Exact Coefficient-Domain Scope)

| Label | Statement & Exact Scope | Provenance |
|---|---|---|
| **Hermite–Lindemann (1882) & Gelfond–Schneider (1934)** | $e^\beta \notin \overline{\mathbb{Q}}$ for $\beta \in \overline{\mathbb{Q}}^\times$; $\alpha^\beta \notin \overline{\mathbb{Q}}$ for $\alpha \in \overline{\mathbb{Q}}\setminus\{0, 1\}$, $\beta \in \overline{\mathbb{Q}}\setminus\mathbb{Q}$. | `[CITED]` |
| **Baker (1966 / 1975 Thm. 2.1)** | If $\alpha_1, \dots, \alpha_m \in \overline{\mathbb{Q}}^\times$ have $\mathbb{Q}$-independent logarithms, $1, \ln\alpha_1, \dots, \ln\alpha_m$ are $\overline{\mathbb{Q}}$-linearly independent. | `[CITED]` |
| **Baker–Wüstholz (1993, Main Theorem)** | **RATIONAL INTEGER COEFFICIENTS ONLY ($b_j \in \mathbb{Z}$):** For nonzero $\alpha_1, \dots, \alpha_m \in K$ ($d = [K:\mathbb{Q}]$), $b_1, \dots, b_m \in \mathbb{Z}$ with $B' := \max(|b_1|, \dots, |b_m|, e)$, and $\Lambda = \sum_{j=1}^m b_j \ln\alpha_j \neq 0$: $\ln|\Lambda| > -18(m+1)!\, m^{m+1}\,(32 d)^{m+2}\,\ln(2 m d)\, h'(\alpha_1)\cdots h'(\alpha_m)\,\ln B'$, where $h'(\alpha) := \max(h(\alpha), |\ln\alpha|/d, 1/d)$. (A. Baker & G. Wüstholz, *J. Reine Angew. Math.* **442** (1993), 19–62.) | `[CITED]` |
| **Laurent–Mignotte–Nesterenko (1995, Cor. 1–2)** | Sharp $m = 2$ integer-coefficient bound $\ln|b_2\ln\alpha_2 - b_1\ln\alpha_1| > -C\, d^4 (\log A_1)(\log A_2)(\log b')^2$ ($C = 24.34$ positive / $30.9$ general). (M. Laurent, M. Mignotte & Yu. Nesterenko, *J. Number Theory* **55** (1995), 285–321.) | `[CITED]` |
| **Philippon–Waldschmidt (1988) / Waldschmidt (1993 Thm. 1.1; 2000 Ch. 9 Thm. 9.1 & Cor. 9.21–9.22)** | **ALGEBRAIC COEFFICIENTS ($\beta_j \in K$) & INHOMOGENEOUS FORMS:** Explicit lower bounds for $\Lambda = \beta_0 + \sum_{j=1}^m \beta_j \ln\alpha_j \neq 0$ over $K$ ($[K:\mathbb{Q}] = d$) with: (i) for $m = 1$ inhomogeneous ($\beta_0 \neq 0$), $\ln|\Lambda| > -C_{\mathrm{W}}\, d^3\, (\log A_1)(h(\beta_0) + \ln d)\ln(e d h)$; (ii) for $m = 2$ homogeneous algebraic-coefficient $\beta_1\lambda_1 + \beta_2\lambda_2 \neq 0$, $\ln|\Lambda| > -C_{\mathrm{W},2}\, d^4\, (\log A_1)(\log A_2)(h(\beta_1/\beta_2) + \ln(e d \log A))^2$. (P. Philippon & M. Waldschmidt, *Illinois J. Math.* **32** (1988), 281–314; M. Waldschmidt, *Canad. J. Math.* **45** (1993), 176–224; *Diophantine Approximation on Linear Algebraic Groups*, Springer, 2000, Ch. 9–10.) | `[CITED]` |
| **Roy Strong Six Exponentials (1992, Cor. 2) & Waldschmidt Quantitative Linear Subgroup Theorem (2000, Ch. 11) / Laurent–Roy (1999)** | Qualitative: a $2 \times 3$ matrix over $\widetilde{\mathcal{L}} = \overline{\mathbb{Q}} + \overline{\mathbb{Q}}\cdot\mathcal{L}$ with $\overline{\mathbb{Q}}$-independent rows & columns has rank $\ge 2$. Quantitative: distance of a point in $\operatorname{Lie}(\mathbb{G}_a^{d_0} \times \mathbb{G}_m^{d_1})$ to a proper algebraic subgroup / simultaneous approximation in transcendence degree $\ge 1$. (D. Roy, *J. Number Theory* **41** (1992), 22–47; M. Laurent & D. Roy, *Ann. Inst. Fourier* **49** (1999), 27–55; M. Waldschmidt, *Diophantine Approximation on Linear Algebraic Groups*, Springer, 2000, Ch. 11 & Ch. 15.) | `[CITED]` |
| **Salikhov (2008) / Zeilberger–Zudilin (2020)** | Irrationality measure of $\pi$: $\mu(\pi) \le 7.103205334137$, i.e. $|\pi - p/q| > q^{-7.103206}$ for all sufficiently large $q$. (V. Kh. Salikhov, *Russian Math. Surveys* **63** (2008), 570–572; D. Zeilberger & W. Zudilin, *Moscow J. Comb. Number Theory* **9** (2020), 407–419.) | `[CITED]` |

---

### 0.3 Foundational Tool: Universal Zero-Multiplicity-Loss Polynomial-to-Root Bridge

To pass cleanly and unconditionally from simultaneous algebraic approximation measures $\max_j |y_j - \beta_j|$ to **completely arbitrary** (possibly reducible, possibly non-squarefree!) nonzero polynomials $P_j \in \mathbb{Z}[X]$ of degree $\le D$ and classical height $H(P_j) := \|P_j\|_\infty \le H$ ($D \ge 1$, $H \ge 2$) **without losing a single power of $D$ to root multiplicity**, we prove the following self-contained bridge lemma.

**Lemma 0.1 (Universal Polynomial-to-Root Bridge with Zero Multiplicity Loss; `[PROVED (unconditional)]` + `[NUMERICAL]` stress-tested in Part 0).**
*Let $P \in \mathbb{Z}[X] \setminus \{0\}$ have degree $d_P \le D$ and classical height $H(P) \le H$ ($D \ge 1$, $H \ge 2$), and let $y \in \mathbb{C}$. Choose a root $\beta \in \overline{\mathbb{Q}}$ of $P$ minimizing $|y - \beta|$, let $Q \in \mathbb{Z}[X]$ be the primitive minimal polynomial of $\beta$ of degree $d_Q := \deg\beta \ge 1$, and let $e \ge 1$ be the multiplicity of $Q$ in $P$ (so $P = Q^e R$ with $Q \nmid R$ and $e\, d_Q + \deg R = d_P \le D$). Then:*
1. *(Absolute logarithmic Weil height bound):*
   $$h(\beta) \;=\; \frac{\ln M(Q)}{d_Q} \;\le\; \frac{\ln\bigl(\sqrt{D + 1}\, H\bigr)}{e\, d_Q} \;\le\; \widetilde{h}(D, H) \;:=\; \ln H + \frac{1}{2}\ln(D + 1). \tag{0.1}$$
2. *(Exact polynomial evaluation lower bound via discriminant & resultant):*
   $$\ln|P(y)| \;\ge\; e\,\ln|y - \beta| \;-\; \Bigl(D^2 \ln 2 + 3 D \ln H + 3 D \ln(2 D)\Bigr). \tag{0.2}$$
3. *(Zero-Multiplicity-Loss Transfer for $k$-Tuples):* *Suppose $(y_1, \dots, y_k) \in \mathbb{C}^k$ satisfies a simultaneous algebraic approximation bound $\max_{1 \le j \le k}|y_j - \beta_j| > \exp\bigl(-C\, d_{\mathrm{joint}}^A\, \Psi(h, d_{\mathrm{joint}})\bigr)$ with $A \ge 1$, where $d_{\mathrm{joint}} \le c_0 \prod_{j=1}^k d_{Q_j}$ (e.g. $c_0 = 1, 2, 4$ for adjoining $i, \sqrt{3}$) and $\Psi$ is non-decreasing. Because $d_{Q_j} \le D / e_j$ implies*
   $$e_{j_0}\, d_{\mathrm{joint}}^A \;\le\; e_{j_0} \left(\frac{c_0 D^k}{e_1 \cdots e_k}\right)^A \;\le\; c_0^A\, D^{k A} \qquad (\forall A \ge 1,\;\; \forall j_0 \in \{1, \dots, k\}), \tag{0.3}$$
   *the multiplicity $e_{j_0}$ cancels completely: for **ALL** nonzero $P_1, \dots, P_k \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H$,*
   $$\max_{1 \le j \le k} |P_j(y_j)| \;>\; \exp\!\Bigl(-C\, c_0^A D^{k A}\, \Psi\bigl(\widetilde{h},\, c_0 D^k\bigr) - D^2\ln 2 - 3 D\ln H - 3 D\ln(2 D)\Bigr). \tag{0.4}$$

*Proof.*
(1) By multiplicativity of the Mahler measure and Landau's inequality, $M(Q)^e M(R) = M(P) \le L_2(P) \le \sqrt{d_P + 1}\, H \le \sqrt{D + 1}\, H$; since $M(R) \ge 1$, taking $\ln$ and dividing by $e d_Q$ gives (0.1).

(2) Factor $Q(X) = a \prod_{i=1}^{d_Q}(X - \alpha_i)$ ($\alpha_1 = \beta$, $a \in \mathbb{Z}_{\ge 1}$) and $R(X) = b \prod_{m=1}^{d_R}(X - \gamma_m)$ ($b \in \mathbb{Z} \setminus \{0\}$, $d_R = \deg R$). Since $\beta$ is the closest root of $P$ to $y$, every other root $\zeta \neq \beta$ of $P$ obeys $|\beta - \zeta| \le |\beta - y| + |y - \zeta| \le 2|y - \zeta|$. Hence
$$|P(y)| = |a|^e |b|\, |y - \beta|^e \prod_{i=2}^{d_Q}|y - \alpha_i|^e \prod_{m=1}^{d_R}|y - \gamma_m| \;\ge\; 2^{-(d_P - e)}\, |y - \beta|^e\, |Q'(\beta)|^e\, |R(\beta)|.$$
Because $Q$ is primitive irreducible, $|\operatorname{Disc}(Q)| = |a|^{d_Q - 2} \prod_{i=1}^{d_Q} |Q'(\alpha_i)| \ge 1$ (for $d_Q = 1$, $|Q'(\beta)| = |a| \ge 1$). Using $L_1(Q) \le 2^{d_Q} M(Q)$, each conjugate obeys $|Q'(\alpha_i)| \le d_Q 2^{d_Q} M(Q) \max(1, |\alpha_i|)^{d_Q - 1}$, whose product over $i = 2, \dots, d_Q$ is bounded by $|a|^{-(d_Q - 1)} d_Q^{d_Q - 1} 2^{d_Q(d_Q - 1)} M(Q)^{2(d_Q - 1)}$, giving $|Q'(\beta)| \ge d_Q^{-d_Q} 2^{-d_Q^2} M(Q)^{-2 d_Q}$. Similarly, since $Q \nmid R$, $|\operatorname{Res}(Q, R)| = |a|^{d_R} \prod_{i=1}^{d_Q}|R(\alpha_i)| \ge 1$ yields $|R(\beta)| \ge 2^{-d_R(d_Q - 1)} M(R)^{-(d_Q - 1)} M(Q)^{-d_R}$. Combining both bounds with $M(Q)^e M(R) = M(P) \le \sqrt{D + 1}\, H$ and $e d_Q + d_R \le D$ gives:
- $2^{d_P - e} \cdot 2^{e d_Q^2} \cdot 2^{d_R(d_Q - 1)} \le 2^{D + d_Q(e d_Q + d_R)} \le 2^{D + D^2}$;
- $d_Q^{e d_Q} \le D^D$;
- $M(Q)^{2 e d_Q + d_R} M(R)^{d_Q - 1} \le M(P)^{2 d_Q + d_R + d_Q - 1} < M(P)^{3 D} \le (D + 1)^{3D/2} H^{3 D}$.

Noting $D\ln 2 + D\ln D + \frac{3}{2} D\ln(D + 1) \le 3 D\ln(2 D)$ for all $D \ge 1$ proves (0.2).

(3) Choosing $j_0$ achieving $\max_j |y_j - \beta_j|$ and applying (0.2) + (0.3) immediately yields (0.4). Stress-tested across 9 reducible and non-squarefree test polynomials (including $(x - 36)^3$ and $(22x - 45)^2$) in Part 0 of `verify_pi_pi_effective_measures_5d.py`. $\blacksquare$

---

### 0.4 Executive Verdict Table — All Four Quantitative Effective Measures

| Part & Theorem | Target Tuple | Exact Measure (Algebraic $\beta_j$ / Polynomial $P_j \in \mathbb{Z}[X]$) | Key Constants & Exact Exponents | Provenance |
|---|---|---|---|---|
| **I · Thm. I.1** | $\{\pi^\pi,\; y^*(\pi, \pi),\; r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)\}$ *(+ Strip-2 tetration triple)* | **Zero-Black-Box Hermite–Padé Rational Measures:** <br>• Common denom $q_1=q_2=q_3=Q \ge 2$: $\delta > \exp(-35\, Q^2\ln Q)$ ($Q \ge 10$: $9$, asymp. $6.9240$) <br>• Indep. denoms $q_j \le Q$: $\delta > \exp(-28\, Q^3\ln Q)$ ($Q \ge 10$: $12$, asymp. $10.3860$) <br>• Strip-2 tetration: $\exp(-31257\, Q^2\ln Q)$ / $\exp(-35086\, Q^3\ln Q)$ | $\kappa = \mathbf{2}$ (common denom) vs. $\kappa = \mathbf{3}$ (indep. denoms); exact $C_{\mathrm{Lip}}^{\mathrm{conj}} < 21.31$, $C_{\mathrm{exp}}^{\mathrm{conj}} < 60.86$ at $\delta_0 = 0.005$ | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` |
| **I · Thm. I.2** | $\{\pi^\pi,\; y^*(\pi, \pi),\; r_{\mathrm{eff}}\}$ & $\{\pi^{\pi^\pi}, y^{*(2)}, r_{\mathrm{eff}}^{(2)}\}$ | **Waldschmidt Algebraic Measure ($n = 1$ inhomogeneous):** <br>$\delta > \exp(-C_{\mathrm{W}}\, d^3 h (h + \ln d)\ln(e d h))$ ($d \le D^3$) <br>$\max_j |P_j(y_j)| > \exp(-C_{\mathrm{W,poly}}\, D^9 \widetilde{h}(\widetilde{h} + \ln D)\ln(e D \widetilde{h}))$ | Exponential height speedup: $Q^2\ln Q \to (\ln H)^2\ln\ln H$ at $D = 1$; zero multiplicity loss via Lemma 0.1 | `[PROVED (unconditional)]` + `[CITED]` (Waldschmidt 1993/2000) |
| **II · Thm. II.1(1)** | $\{\pi^\pi,\; \pi^{i\pi}\}$ | **Effective $m = 2$ Algebraic-Coefficient GS Measure:** <br>$\delta > \exp(-C_{\mathrm{GS1}}\, d^4 h^2 (\ln(e d h))^2)$ ($d \le 2 D^2$) <br>$\max_j |P_j(y_j)| > \exp(-C_{\mathrm{GS1,poly}}\, D^8 \widetilde{h}^2 (\ln(e D \widetilde{h}))^2)$ | Exact branch $\operatorname{Log}(\beta_2) + 2\pi i - i\ln\beta_1$; $C_{\mathrm{Lip}}^{\mathrm{GS1}} < 1.0802$; $h(-i) = 0$; sharp $d^4 \le 16 D^8$ (or $D^4$ in a common degree-$D$ field!) | `[PROVED (unconditional)]` + `[CITED]` (Waldschmidt 1993/2000; PW 1988) |
| **II · Thm. II.1(2)** | $\{y_{\mathrm{fold}}^+(\pi, \pi),\; y_{\mathrm{fold}}^-(\pi, \pi)\}$ & $\{r_{\max}(\pi, \pi),\; r_{\min}(\pi, \pi)\}$ | **Effective $m = 2$ Fold-Pair Measure ($\alpha_2 = -1$ Height Collapse!):** <br>$\delta > \exp(-C_{\mathrm{GS2}}\, d^3 h (h + \ln d)^2)$ ($d \le 2 D^2$) <br>$\max_j |P_j(y_j)| > \exp(-C_{\mathrm{GS2,poly}}\, D^6 \widetilde{h} (\widetilde{h} + \ln D)^2)$ | $h(-1) = 0 \implies h'(-1) = \pi/d$ saves an entire factor of $d \cdot h$ ($D^8 \to D^6$)! Complex non-realness $\operatorname{Re}(\gamma) > 0.606$; $C_{\mathrm{Lip}}^{\mathrm{GS2}} < 1.292$ | `[PROVED (unconditional)]` + `[CITED]` (Waldschmidt 1993/2000; PW 1988) |
| **III · Thm. III.1** | $\{\pi^\pi,\; L(1, \chi_4)^{L(1, \chi_4)},\; L(1, \chi_{-3})^{L(1, \chi_{-3})}\}$ | **Quantitative Strong Six Exponentials + Exact `[NULL]` BW–Salikhov Wall:** <br>(1) Certified $2 \times 3$ Lipschitz ($C_{12} < 2.588, C_{13} < 5.056, C_{23} < 6.347$) + Waldschmidt Ch. 11 Quantitative Linear Subgroup Measure (and exact $d^6 h^3 \to D^{18}\widetilde{h}^3$ for rational-exponent twin $\{A, B, L_3^{\sqrt{3} L_3}\}$); <br>(2) Explicit BW $m=3$ constant $1.174\times 10^{12} d^5\ln(6d)$ + proved `[NULL]` wall vs. $\mu(\pi) \le 7.103206$ (gap $> 2.389 \times 10^{11}$) | Separates unconditionally proved $2 \times 3$ matrix measure from `[OPEN]` $\Delta_{23}$ alone (Strong Four Exponentials) and `[NULL]` $\mu(\pi)$ substitution | `[PROVED (unconditional)]` + `[CITED]` (Roy 1992; Waldschmidt 2000 Ch. 11; BW 1993; ZZ 2020) + `[NULL]` + `[OPEN]` |
| **IV · Thm. IV.1 & §4.2** | Global 4-Rank Impossibility at $(\pi, \pi)$ & $(e, \pi)$ + 100-Digit LLL/PSLQ Census | **Two-Branch Effective Baker–Wüstholz $m = 3$ Bound ($B' = 3$!):** <br>• Branch A ($\Delta_g = 0$): **EXPLICIT** BW $m = 3$, $\max_j|P_j(u_j)| > \exp(-C_{\mathrm{BW},4}\, D^{15}\ln(6 D^3)\widetilde{h}^3\ln 3)$ <br>• Branch B ($\Delta_g \neq 0$): Waldschmidt $n = 1$ ($D^9\widetilde{h}^2\ln(eD\widetilde{h})$) <br>• 125-dps Census: **17/17 PSLQ NULL**; LLL to $q \sim 2.6 \times 10^{12}$ gives generic $\omega_{\mathrm{emp}} \in [1.368, 1.751]$ | Overhang ranks $\{\frac{39}{19}, \frac{47}{23}, \frac{59}{29}, \frac{79}{39}\} \subset (2, r_{\max})$ yield tiny exact integer weights $M = (1, -2, 1), M' = (2, -3, 1)$, $B' = 3$ | `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` (BW 1993; Waldschmidt 2000) + `[NUMERICAL]` (125 dps) |

---

## Part I — Self-Contained Hermite–Padé & Waldschmidt Measures for the $\pi$-Free Conjugate-Pair Triple $\{\pi^\pi,\; y^*(\pi, \pi),\; r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)\}$

### 1.1 Exact $\pi$-Free Functional & Certified Lipschitz–Exponential Bridge

From [`pi_pi_unified_group_jets_5d7d.md`](file:///D:/Math/operator_theory/theorems/pi_pi_unified_group_jets_5d7d.md) Theorem I.2(1), the Strip-1 $(\pi, \pi)$ conjugate-pair triple
$$y_1 := \pi^\pi = 36.4621596072079117709908260227\ldots, \qquad y_2 := y^*(\pi, \pi) = 13.4764519720162694182097190445\ldots,$$
$$y_3 := r_{\mathrm{eff}}(\pi^\pi;\; \pi, \pi) = 2.0452621234446505008362150429\ldots$$
obeys the exact base-free ($\pi$- and $\ln\pi$-free) exponential identity
$$\frac{y_1}{y_2} = \exp\!\left(\frac{y_3 - 2}{y_3 - 1}(y_1 - y_2)\right) \quad \Longleftrightarrow \quad \Lambda_{\mathrm{conj}}(y_1, y_2, y_3) := \frac{y_3 - 2}{y_3 - 1}(y_1 - y_2) - \ln\!\left(\frac{y_1}{y_2}\right) = 0, \tag{1.1}$$
with true exponent $w_{\mathrm{true}} = \frac{y_3 - 2}{y_3 - 1}(y_1 - y_2) = 0.9953311357137114675812119\ldots$ and $\beta_{\mathrm{true}} = y_1/y_2 = e^{w_{\mathrm{true}}} = 2.705620120408639920743025\ldots$ (verified to residual $1.625 \times 10^{-124}$ at 125 dps).

**Lemma I.0 (Exact Lipschitz & exponential perturbation bridge on $B_\infty(y, \delta_0)$; `[PROVED (unconditional)]` + `[NUMERICAL]` 125 dps).**
*Fix $\delta_0 := \frac{1}{200} = 0.005 < \frac{1}{4}(y_3 - 2)$, and let $(z_1, z_2, z_3) \in \mathbb{R}_{>0}^3$ satisfy $\delta := \max_{i=1,2,3} |y_i - z_i| \le \delta_0$. Put*
$$w := \frac{z_3 - 2}{z_3 - 1}(z_1 - z_2), \qquad \beta := \frac{z_1}{z_2}.$$
*Then on the entire closed cube $B_\infty(y, \delta_0)$, ALL THREE partial derivatives $\partial_1\Lambda_{\mathrm{conj}} = \frac{z_3 - 2}{z_3 - 1} - \frac{1}{z_1}$, $\partial_2\Lambda_{\mathrm{conj}} = \frac{1}{z_2} - \frac{z_3 - 2}{z_3 - 1}$, and $\partial_3\Lambda_{\mathrm{conj}} = \frac{z_1 - z_2}{(z_3 - 1)^2}$ are strictly positive ($\partial_1\Lambda \ge 0.01127 > 0$, $\partial_2\Lambda \ge 0.02631 > 0$, $\partial_3\Lambda > 0$), $w$ is strictly bounded away from $0$, and:*
$$w \in [0.889247,\; 1.100500] \subset (0.888,\; 1.101), \qquad \beta \le \beta_{\max} := \frac{y_1 + \delta_0}{y_2 - \delta_0} = 2.70699548\ldots < 2.7070, \tag{1.2}$$
$$\bigl|\Lambda_{\mathrm{conj}}(z_1, z_2, z_3)\bigr| \;\le\; C_{\mathrm{Lip}}^{\mathrm{conj}}\,\delta, \qquad \bigl|e^w - \beta\bigr| \;\le\; C_{\mathrm{exp}}^{\mathrm{conj}}\,\delta, \tag{1.3}$$
*with certified explicit constants:*
$$C_{\mathrm{Lip}}^{\mathrm{conj}} = 21.3060732175854\ldots < \mathbf{21.31}, \qquad C_{\mathrm{exp}}^{\mathrm{conj}} := \beta_{\max}\,\frac{e^{C_{\mathrm{Lip}}^{\mathrm{conj}}\delta_0} - 1}{C_{\mathrm{Lip}}^{\mathrm{conj}}\delta_0}\, C_{\mathrm{Lip}}^{\mathrm{conj}} = 60.8595957673284\ldots < \mathbf{60.86}. \tag{1.4}$$
*Likewise, on Strip 2 for the tetration triple $y^{(2)} = \bigl(\pi^{\pi^\pi},\; y^{*(2)}(\pi^{\pi^\pi}; \pi, \pi),\; r_{\mathrm{eff}}^{(2)}(\pi^{\pi^\pi}; \pi, \pi)\bigr)$ (where $y_1^{(2)} \approx 1.340164 \times 10^{18}$, $y_2^{(2)} - \pi^\pi \approx 2.75969 \times 10^{-14}$, $y_3^{(2)} - 3 \approx 2.84615 \times 10^{-17}$, $w_{\mathrm{true}}^{(2)} = 38.143048805\ldots$) at radius $\delta_0^{(2)} := 10^{-19} < \frac{1}{100}(y_3^{(2)} - 3)$:*
$$w^{(2)} \in (38.00,\; 38.2771) \subset (38,\; 38.28), \qquad C_{\mathrm{Lip}}^{(2)} < 1.34017 \times 10^{18}, \qquad C_{\mathrm{exp}}^{(2)} < 5.2711 \times 10^{34}. \tag{1.5}$$

*Proof.* On $B_\infty(y, \delta_0)$, $z_3 - 2 \ge y_3 - 2 - \delta_0 > 0.04026 > 0$, so $\frac{z_3 - 2}{z_3 - 1}$ is strictly increasing in $z_3$ with minimum $\frac{y_3 - \delta_0 - 2}{y_3 - \delta_0 - 1} \approx 0.03870 > 0.02743 \approx \frac{1}{y_1 - \delta_0}$ (giving $\partial_1\Lambda \ge 0.011274 > 0$) and maximum $\frac{y_3 + \delta_0 - 2}{y_3 + \delta_0 - 1} \approx 0.04786 < 0.07418 \approx \frac{1}{y_2 + \delta_0}$ (giving $\partial_2\Lambda \ge 0.026319 > 0$). By the Mean Value Theorem on the convex cube $B_\infty(y, \delta_0)$, $|\Lambda_{\mathrm{conj}}(z)| \le (\sup|\partial_1\Lambda| + \sup|\partial_2\Lambda| + \sup|\partial_3\Lambda|)\,\delta = C_{\mathrm{Lip}}^{\mathrm{conj}}\,\delta$. Writing $e^w - \beta = \beta(e^{\Lambda_{\mathrm{conj}}} - 1)$ and applying convexity of $t \mapsto (e^t - 1)/t$ on $(0, \infty)$ gives (1.3)–(1.4). The Strip-2 estimate (1.5) is identical on $B_\infty(y^{(2)}, 10^{-19})$ using $\Lambda_{\mathrm{conj}}^{(2)}(z) = \frac{z_3 - 3}{z_3 - 2}(z_1 - z_2) - \ln(z_1/z_2)$. All constants certified at 125 dps in Part I of `verify_pi_pi_effective_measures_5d.py`. $\blacksquare$

---

### 1.2 Theorem I.1: Zero-Black-Box Self-Contained Hermite–Padé Simultaneous Rational Measure ($\kappa = 2$ Common Denominator vs. $\kappa = 3$ Independent Denominators)

**Theorem I.1 (Self-contained Hermite–Padé simultaneous irrationality measure — ZERO black boxes; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]`).**
*Let $(y_1, y_2, y_3) = \bigl(\pi^\pi,\; y^*(\pi, \pi),\; r_{\mathrm{eff}}(\pi^\pi;\; \pi, \pi)\bigr)$.*
1. **(Common-denominator simultaneous approximation — optimal exponent $\kappa = 2$):** *For EVERY integer $Q \ge 2$ and ALL integers $p_1, p_2, p_3 \in \mathbb{Z}$,*
   $$\boxed{\;\max\!\left(\left|\pi^\pi - \frac{p_1}{Q}\right|,\; \left|y^*(\pi, \pi) - \frac{p_2}{Q}\right|,\; \left|r_{\mathrm{eff}}(\pi^\pi;\; \pi, \pi) - \frac{p_3}{Q}\right|\right) \;>\; \exp\!\bigl(-35\, Q^2 \ln Q\bigr).\;} \tag{1.6}$$
   *For all $Q \ge 10$, the constant $35$ sharpens to $\mathbf{9}$ (and asymptotically to $8 e \rho_1 = 2 e c_v w_{\mathrm{ub}}^2 = 6.924007\ldots$ as $Q \to \infty$).*
2. **(Independent-denominator simultaneous approximation — optimal exponent $\kappa = 3$):** *For EVERY integer $Q \ge 2$ and ALL rationals $p_j / q_j \in \mathbb{Q}$ ($j = 1, 2, 3$) with $1 \le q_1, q_2, q_3 \le Q$,*
   $$\boxed{\;\max\!\left(\left|\pi^\pi - \frac{p_1}{q_1}\right|,\; \left|y^*(\pi, \pi) - \frac{p_2}{q_2}\right|,\; \left|r_{\mathrm{eff}}(\pi^\pi;\; \pi, \pi) - \frac{p_3}{q_3}\right|\right) \;>\; \exp\!\bigl(-28\, Q^3 \ln Q\bigr).\;} \tag{1.7}$$
   *For all $Q \ge 10$, the constant $28$ sharpens to $\mathbf{12}$ (and asymptotically to $12 e \rho_1 = 3 e c_v w_{\mathrm{ub}}^2 = 10.386011\ldots$ as $Q \to \infty$).*
3. **(Fixed-denominator Mahler–Davis optimal regime):** *If the reduced denominator $v = D_w$ of $w = \frac{p_3 - 2q_3}{p_3 - q_3}\cdot\frac{p_1 q_2 - p_2 q_1}{q_1 q_2}$ is held bounded ($v \le V_0$) while $B = p_2 q_1 \to \infty$, then $\delta > c(V_0)\, B^{-2 - O(1/\ln\ln B)}$.*
4. **(Strip-2 Tetration Triple $\{\pi^{\pi^\pi}, y^{*(2)}(\pi^{\pi^\pi}), r_{\mathrm{eff}}^{(2)}(\pi^{\pi^\pi})\}$):** *The identical self-contained Hermite–Padé construction yields, for ALL $Q \ge 2$,*
   $$\max_{1 \le j \le 3}\left|y_j^{(2)} - \frac{p_j}{Q}\right| > \exp\!\bigl(-31257\, Q^2 \ln Q\bigr) \quad (\text{for } Q \ge 10:\; 14878,\; \text{asymp. } 7966.52),$$
   $$\max_{1 \le j \le 3}\left|y_j^{(2)} - \frac{p_j}{q_j}\right| > \exp\!\bigl(-35086\, Q^3 \ln Q\bigr) \quad (1 \le q_j \le Q;\;\text{for } Q \ge 10:\; 18856,\; \text{asymp. } 11949.78).$$

*Proof (100% self-contained from first principles).*
Recall the diagonal Hermite–Padé approximants to $e^x$ ([`pi_elliptic_transcendence_frontier.md`](file:///D:/Math/operator_theory/theorems/pi_elliptic_transcendence_frontier.md) §1.2): for every $n \ge 0$, integrating $I_n(x) := \frac{x^{2n+1}}{n!}\int_0^1 t^n(1-t)^n e^{tx}\, dt$ by parts $2n + 1$ times yields
$$A_n(x) - B_n(x)\, e^x = (-1)^{n+1} I_n(x), \qquad A_n(x) := \sum_{m=0}^n \frac{(2n-m)!}{m!\,(n-m)!}\, x^m \in \mathbb{Z}[x], \qquad B_n(x) := A_n(-x). \tag{1.8}$$
The consecutive Padé determinant obeys the exact monomial identity (certified symbolically in `SymPy` for $n = 0, \dots, 10$, and integral remainder verified at $w_{\mathrm{true}}$ to $< 10^{-85}$ for $n = 1, 3, 5, 7$)
$$A_n(x) B_{n+1}(x) - A_{n+1}(x) B_n(x) = 2(-1)^{n+1}\, x^{2n+1} \neq 0 \qquad (\forall x \neq 0), \tag{1.9}$$
together with the elementary bounds for $x > 0$ and $k \ge 1$:
$$0 < I_k(x) \le \frac{x^{2k+1} e^x}{4^k\, k!}, \qquad |B_k(x)| \le A_k(x) < \frac{(2k)!}{k!}\, e^x. \tag{1.10}$$

Now assume $\delta \le \delta_0 = 0.005$ (otherwise $\delta > 0.005$ already exceeds the right-hand sides of (1.6) and (1.7) for all $Q \ge 2$). By Lemma I.0, $w \in (0.888, w_{\mathrm{ub}})$ with $w_{\mathrm{ub}} := 1.101$, $|e^w - \beta| \le 60.86\,\delta$, and the integer numerators satisfy:
$$0 < p_3 - q_3 = q_3\left(\frac{p_3}{q_3} - 1\right) \le (y_3 + \delta_0 - 1)\, q_3 < c_v\, q_3 \quad (c_v := 1.0503),$$
$$0 < p_2 \le (y_2 + \delta_0)\, q_2 < c_B\, q_2 \quad (c_B := 13.482).$$
Crucially, notice the sharp denominator drop between independent and common denominators:
- **Common denominator ($q_1 = q_2 = q_3 = Q$, $\kappa = 2$):**
  $$w = \frac{p_3 - 2 Q}{p_3 - Q}\cdot\frac{p_1 - p_2}{Q} =: \frac{u}{v} \implies 1 \le v \le (p_3 - Q) Q < c_v\, Q^2, \qquad \beta = \frac{p_1}{p_2} =: \frac{A}{B} \implies 1 \le B = p_2 < c_B\, Q.$$
- **Independent denominators ($1 \le q_1, q_2, q_3 \le Q$, $\kappa = 3$):**
  $$w = \frac{p_3 - 2 q_3}{p_3 - q_3}\cdot\frac{p_1 q_2 - p_2 q_1}{q_1 q_2} =: \frac{u}{v} \implies 1 \le v \le (p_3 - q_3) q_1 q_2 < c_v\, Q^3, \qquad \beta = \frac{p_1 q_2}{p_2 q_1} =: \frac{A}{B} \implies 1 \le B = p_2 q_1 < c_B\, Q^2.$$

In BOTH cases ($\kappa \in \{2, 3\}$, with $B < c_B\, Q^{\kappa - 1}$), put $\rho_{\mathrm{ub}} := 0.3184 > \frac{c_v w_{\mathrm{ub}}^2}{4} = 0.318293\ldots$, so $R := \frac{v w^2}{4} \le R_{\max}(Q) := \rho_{\mathrm{ub}}\, Q^\kappa$. Choose
$$n := \left\lceil 2 e\, \rho_{\mathrm{ub}}\, Q^\kappa + \kappa\ln Q + 8 \right\rceil.$$
By (1.9) and $w > 0$, at least one index $k \in \{n, n + 1\}$ makes $M_k := v^k(A_k(w) B - B_k(w) A) \in \mathbb{Z} \setminus \{0\}$, so $|M_k| \ge 1$ and
$$\frac{1}{v^k B} \;\le\; \left|A_k(w) - B_k(w)\frac{A}{B}\right| \;\le\; |I_k(w)| + |B_k(w)|\,|e^w - \beta|. \tag{1.11}$$
For both $k \in \{n, n + 1\}$, $k \ge 2 e R_{\max}(Q)$ and $k \ge \kappa\ln Q + 8$, so using $k! \ge (k/e)^k$:
$$v^k B\,|I_k(w)| \le c_B Q^{\kappa - 1} w_{\mathrm{ub}} e^{w_{\mathrm{ub}}}\,\frac{R_{\max}^k}{k!} < 44.67\, Q^{\kappa - 1}\, 2^{-k} \le 44.67\, 2^{-8}\, Q^{(\kappa - 1) - \kappa\ln 2} < 0.175 < \frac{1}{2}$$
(since $2 - 2\ln 2 - 1 = 1 - 1.386 < 0$ for $\kappa = 2$, and $3 - 1 - 3\ln 2 = 2 - 2.079 < 0$ for $\kappa = 3$ — also verified explicitly for every $Q$ in `verify_pi_pi_effective_measures_5d.py`!). Substituting $v^k B |I_k(w)| < \frac{1}{2}$ into (1.11) forces $|B_k(w)|\,|e^w - \beta| > \frac{1}{2 v^k B}$, and hence by Lemma I.0 and (1.10):
$$\delta \;>\; \frac{1}{2\cdot 60.86\, v^k B\, |B_k(w)|} \;>\; \frac{k!}{121.72\, c_v^k\, c_B\, Q^{\kappa k + \kappa - 1}\, (2k)!\, e^{w_{\mathrm{ub}}}} \qquad (k \le n + 1). \tag{1.12}$$
Direct certified evaluation of $-\ln(\text{RHS of (1.12)}) / (Q^\kappa \ln Q)$ for $2 \le Q \le 59$ combined with the analytic Stirling upper bound $\ln((2k)!/k!) \le k\ln(4k/e) + \frac{1}{2}\ln 2$ for $Q \ge 60$ (monotonically decreasing to $4 \kappa e \rho_{\mathrm{ub}}$) proves:
- For $\kappa = 2$: maximum at $Q = 2$ is $34.0325\ldots < 35$; for $Q \ge 10$, maximum at $Q = 10$ is $8.3904\ldots < 9$; asymptotic limit is $8 e \rho_{\mathrm{ub}} = 6.924007\ldots$;
- For $\kappa = 3$: maximum at $Q = 2$ is $27.6957\ldots < 28$; for $Q \ge 10$, maximum at $Q = 10$ is $11.2415\ldots < 12$; asymptotic limit is $12 e \rho_{\mathrm{ub}} = 10.386011\ldots$.

Parts (3) and (4) follow by the identical estimate (choosing $k \sim \frac{\ln B}{\ln\ln B}$ for fixed $v \le V_0$, and replacing $(c_v, c_B, w_{\mathrm{ub}}, C_{\mathrm{exp}})$ by the Strip-2 constants of Lemma I.0(1.5) with $n = \lceil 2 e \rho_2 Q^\kappa + \kappa\ln Q + 70\rceil$). $\blacksquare$

---

### 1.3 Theorem I.2: Waldschmidt Effective Algebraic & Polynomial Measure (Strip 1 & Strip 2)

Passing from Hermite–Padé to **Waldschmidt's inhomogeneous linear-forms-in-logarithms theorem** improves the height dependence **exponentially** ($Q^2\ln Q \longrightarrow (\ln H)^2\ln\ln H$ at $D = 1$) and extends the measure simultaneously to **all algebraic numbers and arbitrary nonzero polynomials $P_j \in \mathbb{Z}[X]$**!

**Theorem I.2 (Simultaneous algebraic & polynomial measure for the Strip-1 and Strip-2 conjugate triples; `[PROVED (unconditional)]` + `[CITED]` Philippon–Waldschmidt 1988 / Waldschmidt 1993 Thm. 1.1 & 2000 Thm. 9.1).**
*Let $(y_1, y_2, y_3)$ be EITHER the Strip-1 conjugate triple $\bigl(\pi^\pi,\, y^*(\pi, \pi),\, r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)\bigr)$ OR the Strip-2 tetration triple $\bigl(\pi^{\pi^\pi},\, y^{*(2)}(\pi^{\pi^\pi}; \pi, \pi),\, r_{\mathrm{eff}}^{(2)}(\pi^{\pi^\pi}; \pi, \pi)\bigr)$.*
1. *(Algebraic approximations):* *There exists an effectively computable positive constant $C_{\mathrm{W}}^{(\nu)} > 0$ ($\nu \in \{1, 2\}$) such that for ALL algebraic triples $(\beta_1, \beta_2, \beta_3) \in \overline{\mathbb{Q}}^3$ generating a number field $K = \mathbb{Q}(\beta_1, \beta_2, \beta_3)$ of degree $d := [K : \mathbb{Q}]$ and maximum Weil height $h := \max(1, h(\beta_1), h(\beta_2), h(\beta_3))$,*
   $$\max_{1 \le j \le 3} |y_j - \beta_j| \;>\; \exp\!\Bigl(-C_{\mathrm{W}}^{(\nu)}\, d^3\, h\,\bigl(h + \ln d\bigr)\,\ln(e d h)\Bigr). \tag{1.13}$$
   *In particular, for rational approximations ($d = 1, h = \ln H, H \ge 3$), $\max_j |y_j - p_j/q_j| > \exp\bigl(-C_{\mathrm{W}}^{(\nu)}\, (\ln H)^2 \ln\ln H\bigr)$.*
2. *(Arbitrary nonzero polynomials $P_j \in \mathbb{Z}[X]$ — zero multiplicity loss):* *There exists an effectively computable constant $C_{\mathrm{W,poly}}^{(\nu)} > 0$ such that for ALL nonzero polynomials $P_1, P_2, P_3 \in \mathbb{Z}[X]$ (reducible or non-squarefree allowed!) of degree $\le D$ and classical height $\le H$ ($D \ge 1, H \ge 2$, $\widetilde{h} := \ln H + \frac{1}{2}\ln(D + 1)$),*
   $$\boxed{\;\max_{1 \le j \le 3} |P_j(y_j)| \;>\; \exp\!\Bigl(-C_{\mathrm{W,poly}}^{(\nu)}\, \mathbf{D^9}\, \widetilde{h}\,\bigl(\widetilde{h} + \ln D\bigr)\,\ln(e D \widetilde{h})\Bigr).\;} \tag{1.14}$$

*Proof.* Assume $\delta \le \delta_0^{(\nu)}$ (Lemma I.0). Then $w := \frac{\beta_3 - (\nu + 1)}{\beta_3 - \nu}(\beta_1 - \beta_2) \in K$ is strictly nonzero ($\operatorname{Re} w > 0.88 > 0$ on Strip 1, $> 38$ on Strip 2) and $\gamma := \beta_1/\beta_2 \in K^\times$, so $\Lambda = w - \ln\gamma$ is an **$n = 1$ inhomogeneous linear form in $1$ logarithm** over $K$ — strictly nonzero by **Hermite–Lindemann (1882)**!
By elementary Weil height inequalities:
- $h(\gamma) = h(\beta_1/\beta_2) \le h(\beta_1) + h(\beta_2) \le 2 h$;
- Since $x \mapsto \frac{x - (\nu + 1)}{x - \nu}$ is a degree-$1$ Möbius map with coefficients bounded by $\nu + 1$, $h\!\left(\frac{\beta_3 - (\nu+1)}{\beta_3 - \nu}\right) \le h(\beta_3) + \ln(\nu + 2)$, whence $h(w) \le h(\beta_1) + h(\beta_2) + h(\beta_3) + \ln(2(\nu + 2)) \le 3 h + \ln 8$;
- $|\ln\gamma|$ is uniformly bounded on $B_\infty(y, \delta_0^{(\nu)})$ ($\le 1.11$ on Strip 1, $\le 38.3$ on Strip 2).

Applying **Philippon–Waldschmidt (1988) / Waldschmidt (1993, Thm. 1.1) / Waldschmidt (2000, Ch. 9, Thm. 9.1 & Cor. 9.22)** (`[CITED]`) on $\mathbb{G}_a \times \mathbb{G}_m$ gives $\ln|\Lambda| > -C_{\mathrm{W}}^{(\nu)}\, d^3\, h(h + \ln d)\ln(e d h)$; combining with $|\Lambda| \le C_{\mathrm{Lip}}^{(\nu)}\,\delta$ (Lemma I.0) proves (1.13). Applying **Lemma 0.1(3)** with $k = 3, c_0 = 1, A = 3$ (so $e_{j_0} d^3 \le D^9$ with zero multiplicity loss!) proves (1.14). $\blacksquare$

---

## Part II — Effective Simultaneous Transcendence Measures for the Two 2-Term Gelfond–Schneider Pairs $\{\pi^\pi,\; \pi^{i\pi}\}$ and $\{y_{\mathrm{fold}}^+(\pi, \pi),\; y_{\mathrm{fold}}^-(\pi, \pi)\}$

### 2.1 Critical Coefficient-Domain & Degree-Exponent Precision

Before stating Theorem II.1, we emphasize **two essential technical subtleties** that distinguish rigorous bounds from sloppy exponents:
1. **Algebraic vs. integer coefficients:** Baker–Wüstholz (1993) (`[CITED]`, $C_{\mathrm{BW}}(2, d) = 18 \cdot 3! \cdot 2^3 (32 d)^4 \ln(4d) = 905{,}969{,}664\, d^4 \ln(4d)$) applies **strictly to rational integer coefficients** $b_1, b_2 \in \mathbb{Z}$. Both 2-term Gelfond–Schneider pairs below generate homogeneous $m = 2$ linear forms with **non-rational algebraic coefficients** ($-i \notin \mathbb{Q}$ for $\{\pi^\pi, \pi^{i\pi}\}$, and $i\gamma \notin \mathbb{Q}$ for $\{y_{\mathrm{fold}}^+, y_{\mathrm{fold}}^-\}$). The exact published theorems governing algebraic-coefficient $m = 2$ forms are **Philippon–Waldschmidt (1988) / Waldschmidt (1993, Thm. 1.1 & Cor. 1.2) / Waldschmidt (2000, Ch. 9 Thm. 9.1 & Ch. 10 Cor. 10.1)** (`[CITED]`), which yield the interpolation-determinant scaling
   $$\ln|\beta_1 \lambda_1 + \beta_2 \lambda_2| \;>\; -C_{\mathrm{W},2}\, d^4\, (\log A_1)(\log A_2)\, \bigl(h(\beta_1/\beta_2) + \ln(e d \log A_1 \log A_2)\bigr)^2, \tag{2.1}$$
   where $\log A_j := \max\bigl(h(\alpha_j), |\lambda_j|/d, 1/d\bigr)$ (matching Laurent–Mignotte–Nesterenko 1995 in the rational-coefficient limit $h(\beta_1/\beta_2) = \ln B$).
2. **Joint field degree $d$ vs. individual polynomial degree $D$:** Given two independent polynomials $P_1, P_2 \in \mathbb{Z}[X]$ of degree $\le D$ with roots $\beta_1, \beta_2$, the compositum $K = \mathbb{Q}(\beta_1, \beta_2, i)$ has degree **$d = [K : \mathbb{Q}] \le 2 D^2$** (NOT $D$!). Hence:
   - $d^4 \le 16\, \mathbf{D^8}$ for arbitrary independent polynomials $P_1, P_2$ of degree $\le D$;
   - $d^4 \le 16\, \mathbf{D^4}$ ONLY when $\beta_1, \beta_2$ are restricted to lie in a **common** number field of degree $\le D$ over $\mathbb{Q}$!
   - Even better, for **Pair 2**, the second logarithm is $\ln(-1) = i\pi$, which has **$h(-1) = 0 \implies \log A_2 = \frac{\pi}{d}$**, canceling one full power of $d$ and one full power of $h$ ($d^4 \to \mathbf{d^3} \le 8\, \mathbf{D^6}$)!

### 2.2 Theorem II.1: Explicit Simultaneous Transcendence Measures for Both Gelfond–Schneider Pairs

**Theorem II.1 (Effective simultaneous transcendence measures for $\{\pi^\pi, \pi^{i\pi}\}$, $\{y_{\mathrm{fold}}^+(\pi, \pi), y_{\mathrm{fold}}^-(\pi, \pi)\}$, and $\{r_{\max}(\pi, \pi), r_{\min}(\pi, \pi)\}$; `[PROVED (unconditional)]` + `[CITED]` Waldschmidt 1993/2000 & Philippon–Waldschmidt 1988).**

1. **Pair 1 — Complex-Euler Self-Power Pair $\bigl\{\pi^\pi,\; \pi^{i\pi}\bigr\}$:**
   *Put $y_1 := \pi^\pi = 36.4621596072\ldots$ and $y_2 := \pi^{i\pi} = -0.8984005797577\ldots - 0.4391769555554\ldots i$. Because $\pi\ln\pi = 3.5962749997\ldots \in (\pi, 2\pi)$, the exact branch-corrected $m = 2$ linear form*
   $$\Lambda_{\mathrm{GS1}}(\beta_1, \beta_2) := \bigl(\operatorname{Log}(\beta_2) + 2\pi i\bigr) - i\ln\beta_1 \tag{2.2}$$
   *vanishes identically at $(y_1, y_2)$ (verified to $2.97 \times 10^{-126}$), satisfies $|\Lambda_{\mathrm{GS1}}(\beta_1, \beta_2)| \le C_{\mathrm{Lip}}^{\mathrm{GS1}}\,\delta$ with $C_{\mathrm{Lip}}^{\mathrm{GS1}} = 1.0800949\ldots < \mathbf{1.0802}$ on $\delta \le 0.05$, and has $h(-i) = 0$. Consequently, there exist effectively computable constants $C_{\mathrm{GS1}}, C_{\mathrm{GS1,poly}} > 0$ such that:*
   - *For ALL algebraic pairs $(\beta_1, \beta_2) \in \overline{\mathbb{Q}}^2$ with $d := [\mathbb{Q}(\beta_1, \beta_2, i):\mathbb{Q}]$ and $h := \max(1, h(\beta_1), h(\beta_2))$:*
     $$\max\bigl(|\pi^\pi - \beta_1|,\; |\pi^{i\pi} - \beta_2|\bigr) \;>\; \exp\!\Bigl(-C_{\mathrm{GS1}}\, \mathbf{d^4}\, h^2\, \bigl(\ln(e d h)\bigr)^2\Bigr). \tag{2.3}$$
     *(In particular, for approximations in a common degree-$D$ field over $\mathbb{Q}$, $d \le 2 D$ gives $D^4 h^2 (\ln(e D h))^2$; for Gaussian rationals $\beta_1 \in \mathbb{Q}, \beta_2 \in \mathbb{Q}(i)$ of height $\le H$, $d = 2$ gives $\exp(-C (\ln H)^2 (\ln\ln H)^2)$.)*
   - *For ALL arbitrary nonzero polynomials $P_1, P_2 \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H$ (using $d \le 2 D^2$ and Lemma 0.1 with zero multiplicity loss):*
     $$\boxed{\;\max\bigl(|P_1(\pi^\pi)|,\; |P_2(\pi^{i\pi})|\bigr) \;>\; \exp\!\Bigl(-C_{\mathrm{GS1,poly}}\, \mathbf{D^8}\, \widetilde{h}^2\, \bigl(\ln(e D \widetilde{h})\bigr)^2\Bigr).\;} \tag{2.4}$$

2. **Pair 2 — $(\pi, \pi)$ Fold-Peak Pair $\bigl\{y_{\mathrm{fold}}^+(\pi, \pi),\; y_{\mathrm{fold}}^-(\pi, \pi)\bigr\}$ & Forbidden-Gap Pair $\bigl\{r_{\max}(\pi, \pi),\; r_{\min}(\pi, \pi)\bigr\}$ ($\alpha_2 = -1$ Height Collapse!):**
   *Put $y_+ := y_{\mathrm{fold}}^+(\pi, \pi) = 19.4089295776\ldots$, $y_- := y_{\mathrm{fold}}^-(\pi, \pi) = 2.7649578711\ldots$, and $\gamma(z_+, z_-) := 2\bigl(z_-^{-1} - z_+^{-1}\bigr)$ ($\gamma_{\mathrm{true}} = 0.6202929737\ldots$). The exact homogeneous $m = 2$ linear form in $\bigl(\ln(z_+/z_-),\; \ln(-1)\bigr)$*
   $$\Lambda_{\mathrm{GS2}}(\beta_+, \beta_-) := \ln\!\left(\frac{\beta_+}{\beta_-}\right) + i\,\gamma(\beta_+, \beta_-)\,\ln(-1) \tag{2.5}$$
   *vanishes identically at $(y_+, y_-)$ (verified to $1.48 \times 10^{-126}$), satisfies $|\Lambda_{\mathrm{GS2}}(\beta_+, \beta_-)| \le C_{\mathrm{Lip}}^{\mathrm{GS2}}\,\delta$ with $C_{\mathrm{Lip}}^{\mathrm{GS2}} = 1.2891712\ldots < \mathbf{1.292}$ on $\delta \le 0.05$, and is **unconditionally nonzero for ALL complex algebraic $(\beta_+, \beta_-) \in \overline{\mathbb{Q}}^2$ with $\delta \le 0.05$**. Because $\alpha_2 = -1$ has $h(-1) = 0 \implies \log A_2 = \frac{\pi}{d}$ while $h(i\gamma) \le 2h + 2\ln 2$, there exist effectively computable constants $C_{\mathrm{GS2}}, C_{\mathrm{GS2,poly}} > 0$ such that:*
   - *For ALL algebraic pairs $(\beta_+, \beta_-) \in \overline{\mathbb{Q}}^2$ with $d := [\mathbb{Q}(\beta_+, \beta_-, i):\mathbb{Q}]$ and $h := \max(1, h(\beta_+), h(\beta_-))$:*
     $$\max\bigl(|y_{\mathrm{fold}}^+(\pi, \pi) - \beta_+|,\; |y_{\mathrm{fold}}^-(\pi, \pi) - \beta_-|\bigr) \;>\; \exp\!\Bigl(-C_{\mathrm{GS2}}\, \mathbf{d^3}\, h\, \bigl(h + \ln d\bigr)^2\Bigr). \tag{2.6}$$
     *(For rational approximations $D = 1, d = 2$: $\exp(-C\, (\ln H)^3)$!)*
   - *For ALL arbitrary nonzero polynomials $P_1, P_2 \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H$ (using $d \le 2 D^2 \implies d^3 \le 8 D^6$ and Lemma 0.1 with zero multiplicity loss):*
     $$\boxed{\;\max\bigl(|P_1(y_{\mathrm{fold}}^+(\pi, \pi))|,\; |P_2(y_{\mathrm{fold}}^-(\pi, \pi))|\bigr) \;>\; \exp\!\Bigl(-C_{\mathrm{GS2,poly}}\, \mathbf{D^6}\, \widetilde{h}\, \bigl(\widetilde{h} + \ln D\bigr)^2\Bigr).\;} \tag{2.7}$$
   - *Equivalently, since $y_{\mathrm{fold}}^\pm = 1 + (r_{\max/\min} - 2)^{-1}$ is an exact integer Möbius involution (Lipschitz $|dy/dr| \le 340.14 < 340.2$ on $|r - r_{\max/\min}| \le 10^{-4}$, preserving degree $D$ and shifting height by at most $+\ln 3$), the **EXACT SAME** $d^3 h (h + \ln d)^2$ and $D^6 \widetilde{h} (\widetilde{h} + \ln D)^2$ measures hold for the forbidden-gap endpoint pair $\bigl\{r_{\max}(\pi, \pi),\; r_{\min}(\pi, \pi)\bigr\}$!*

*Proof.*
(1) On $\delta \le \delta_0 = 0.05$, $|\beta_1 - y_1| \le 0.05 \implies |\beta_1| \ge y_1 - 0.05 > 36.41 > 1$, and $|\beta_2 - y_2| \le 0.05 \implies |\beta_2| \ge 1 - 0.05 = 0.95$ stays strictly away from the negative real branch cut of $\operatorname{Log}$ (since $\arg(y_2) = \pi\ln\pi - 2\pi \approx -2.6869 \in (-\pi, -\frac{3\pi}{4})$). Hence $\Lambda_{\mathrm{GS1}}(\beta_1, \beta_2)$ is holomorphic on the polydisk with $|\partial_1\Lambda_{\mathrm{GS1}}| = |\beta_1|^{-1} \le (y_1 - 0.05)^{-1}$ and $|\partial_2\Lambda_{\mathrm{GS1}}| = |\beta_2|^{-1} \le 0.95^{-1}$, giving $C_{\mathrm{Lip}}^{\mathrm{GS1}} = 1.0800949\ldots < 1.0802$. If $\Lambda_{\mathrm{GS1}}(\beta_1, \beta_2) = 0$, then $\beta_2 = e^{\operatorname{Log}\beta_2 + 2\pi i} = \beta_1^i$ with $\beta_1 \in \overline{\mathbb{Q}}\setminus\{0, 1\}$ and $i \in \overline{\mathbb{Q}}\setminus\mathbb{Q}$, contradicting **Gelfond–Schneider (1934)**! Applying **Waldschmidt (1993/2000)** (2.1) with $m = 2$, $h(-i) = 0$, $\log A_1 \asymp h$, $\log A_2 \asymp h$ proves (2.3); **Lemma 0.1(3)** ($k = 2, c_0 = 2, A = 4 \implies e_{j_0} d^4 \le 16 D^8$) proves (2.4).

(2) On the complex polydisk $\max(|\beta_+ - y_+|, |\beta_- - y_-|) \le 0.05$, we bound $|\gamma(\beta_+, \beta_-) - \gamma_{\mathrm{true}}| \le \frac{2\cdot 0.05}{(y_- - 0.05)^2} + \frac{2\cdot 0.05}{(y_+ - 0.05)^2} = 0.013833\ldots$, whence
$$\operatorname{Im}\bigl(i\,\gamma(\beta_+, \beta_-)\bigr) = \operatorname{Re}\bigl(\gamma(\beta_+, \beta_-)\bigr) \;\ge\; 0.620292 - 0.013834 = 0.606459\ldots \;>\; 0.60 \;>\; 0!$$
Therefore $i\gamma(\beta_+, \beta_-) \notin \mathbb{R}$ — and in particular **$i\gamma \in \overline{\mathbb{Q}} \setminus \mathbb{Q}$ EVEN FOR COMPLEX ALGEBRAIC $(\beta_+, \beta_-) \in \overline{\mathbb{Q}}^2$**! Since $\operatorname{Re}(\beta_+/\beta_-) > 6.8 > 1$, $\Lambda_{\mathrm{GS2}}(\beta_+, \beta_-) = 0$ would force $(-1)^{-i\gamma} = \beta_+/\beta_- \in \overline{\mathbb{Q}}$, contradicting **Gelfond–Schneider (1934)**!
Next, exact Weil height bounds give:
- $h(\alpha_1) = h(\beta_+/\beta_-) \le h(\beta_+) + h(\beta_-) \le 2 h$, so $\log A_1 \le 2 h + O(1)$;
- $\alpha_2 = -1$ has $h(-1) = 0$ and $|\ln(-1)| = \pi$, so **$\log A_2 = \max(0, \pi/d, 1/d) = \frac{\pi}{d}$**;
- $h(i\gamma) = h(2(\beta_-^{-1} - \beta_+^{-1})) \le \ln 2 + h(\beta_-^{-1}) + h(\beta_+^{-1}) + \ln 2 = h(\beta_+) + h(\beta_-) + 2\ln 2 \le \mathbf{2 h + 2\ln 2}$ (using $h(x^{-1}) = h(x)$!).

Plugging $\log A_1 \asymp h$, $\log A_2 = \frac{\pi}{d}$, and $h(i\gamma) \le 2h + 2\ln 2$ into (2.1) gives
$$d^4\, (\log A_1)\, \left(\frac{\pi}{d}\right)\, \bigl(2h + 2\ln 2 + \ln(e d h)\bigr)^2 \;\asymp\; \mathbf{d^3\, h\, (h + \ln d)^2},$$
proving (2.6). Combining with $|\Lambda_{\mathrm{GS2}}| \le C_{\mathrm{Lip}}^{\mathrm{GS2}}\,\delta$ ($C_{\mathrm{Lip}}^{\mathrm{GS2}} = 1.2891712\ldots < 1.292$) and **Lemma 0.1(3)** ($k = 2, c_0 = 2, A = 3 \implies e_{j_0} d^3 \le 8 D^6$) proves (2.7). Finally, if $P_1, P_2 \in \mathbb{Z}[X]$ approximate $r_{\max}, r_{\min}$, replacing each root $r_\pm$ by $y_\pm = 1 + (r_\pm - 2)^{-1}$ preserves the field $K = \mathbb{Q}(r_+, r_-, i)$ ($d \le 2 D^2$) and satisfies $h(y_\pm) \le h(r_\pm) + \ln 3$, transferring (2.6)–(2.7) identically to $\{r_{\max}(\pi, \pi), r_{\min}(\pi, \pi)\}$. $\blacksquare$

> **Structural Contrast (Pair 1 vs. Pair 2):** Pair 1 $\{\pi^\pi, \pi^{i\pi}\}$ has **higher degree power** ($d^4 \le 16 D^8$) but **lower height power** ($h^2 (\ln h)^2$, because the coefficient $-i$ is fixed), whereas Pair 2 $\{y_{\mathrm{fold}}^+, y_{\mathrm{fold}}^-\}$ has **lower degree power** ($d^3 \le 8 D^6$, thanks to the $\alpha_2 = -1$ height collapse!) but **higher height power** ($h^3$, because the coefficient $i\gamma$ varies with $\beta_\pm$).

---

## Part III — Effective Simultaneous Transcendence Measure for the Flagship 3-Term Pure Self-Power Dirichlet Triple $\{\pi^\pi,\; L(1, \chi_4)^{L(1, \chi_4)},\; L(1, \chi_{-3})^{L(1, \chi_{-3})}\}$

Let
$$A := \pi^\pi = 36.46215960720791177\ldots, \qquad B := L(1, \chi_4)^{L(1, \chi_4)} = \left(\frac{\pi}{4}\right)^{\pi/4} = 0.82718716196262219\ldots,$$
$$C := L(1, \chi_{-3})^{L(1, \chi_{-3})} = \left(\frac{\pi}{3\sqrt{3}}\right)^{\pi/(3\sqrt{3})} = 0.73769288279326138\ldots.$$
From [`arithmetic_elliptic_pi_synthesis_5d.md`](file:///D:/Math/operator_theory/theorems/arithmetic_elliptic_pi_synthesis_5d.md) Theorem II.2(1), for any algebraic approximation triple $(\beta_1, \beta_2, \beta_3) \in \overline{\mathbb{Q}}_{>0}^3$ over $K := \mathbb{Q}(\beta_1, \beta_2, \beta_3, i, \sqrt{3})$ ($d := [K:\mathbb{Q}] \le 4 D^3$), define
$$\Lambda_1(\beta_1, \beta_2) := \frac{1}{2}\ln\beta_1 - 2\ln\beta_2, \qquad \Lambda_2(\beta_1, \beta_3) := \frac{2}{3}\ln\beta_1 - 2\sqrt{3}\ln\beta_3, \tag{3.1}$$
forming the $2 \times 3$ matrix of linear forms in logarithms (elements of $\widetilde{\mathcal{L}}$):
$$M(\beta_1, \beta_2, \beta_3) := \begin{pmatrix} 1 & \ln 2 & \ln 3 \\ -i\ln(-1) & \Lambda_1(\beta_1, \beta_2) & \Lambda_2(\beta_1, \beta_3) \end{pmatrix}, \tag{3.2}$$
whose three $2 \times 2$ minors are
$$\Delta_{12} := \Lambda_1(\beta_1, \beta_2) - \pi\ln 2, \qquad \Delta_{13} := \Lambda_2(\beta_1, \beta_3) - \pi\ln 3, \qquad \Delta_{23} := (\ln 3)\Lambda_1 - (\ln 2)\Lambda_2 = (\ln 3)\Delta_{12} - (\ln 2)\Delta_{13}. \tag{3.3}$$
All three minors vanish identically at $(A, B, C)$ (verified to $\le 2.95 \times 10^{-126}$ in Part III of `verify_pi_pi_effective_measures_5d.py`).

**Theorem III.1 (Quantitative $2 \times 3$ Strong Six Exponentials measure, rational-exponent twin scaling, exact Baker–Wüstholz $m = 3$ bound, and proved `[NULL]` Mahler–Salikhov obstruction; `[PROVED (unconditional)]` + `[CITED]` + `[NULL]` + `[OPEN]`).**

1. **(Certified $2 \times 3$ Minor Lipschitz Bridge; `[PROVED (unconditional)]`):** *On $\delta := \max(|\beta_1 - A|, |\beta_2 - B|, |\beta_3 - C|) \le \delta_0 = 0.05$,*
   $$|\Delta_{12}| \le C_{12}\,\delta, \qquad |\Delta_{13}| \le C_{13}\,\delta, \qquad |\Delta_{23}| \le C_{23}\,\delta, \tag{3.4}$$
   *with explicit certified constants $C_{12} = 2.58711438\ldots < \mathbf{2.588}$, $C_{13} = 5.05558891\ldots < \mathbf{5.056}$, and $C_{23} = 6.34650285\ldots < \mathbf{6.347}$.*

2. **(Unconditional Quantitative Strong Six Exponentials / Waldschmidt Ch. 11 Measure & Sharp `[OPEN]` $\Delta_{23}$-Alone Boundary; `[PROVED (unconditional)]` + `[CITED]` + `[OPEN]`):**
   - *Epistemic sharpness on $\Delta_{23}$ alone (`[OPEN]`):* Ruling out $\Delta_{23}(\beta_1, \beta_2, \beta_3) = \det\begin{pmatrix}\ln 2 & \Lambda_1\\ \ln 3 & \Lambda_2\end{pmatrix} = 0$ **alone** (without using the first column $(1, \pi)^T$ of $M$) is equivalent to the **open Strong Four Exponentials Conjecture** (since $\Lambda_1/\ln 2 = \Lambda_2/\ln 3 = x \approx \pi$ at an arbitrary irrational $x$ gives a $2 \times 2$ rank-$1$ matrix in $\widetilde{\mathcal{L}}$).
   - *Full $2 \times 3$ Matrix Quantitative Measure (`[PROVED (unconditional)]` + `[CITED]` Roy 1992 Cor. 2, Waldschmidt 2000 Ch. 11 Quantitative Linear Subgroup Theorem, Laurent–Roy 1999):* Because BOTH $|\Delta_{12}| \le 2.588\,\delta$ AND $|\Delta_{13}| \le 5.056\,\delta$ vanish simultaneously at $(A, B, C)$, the point $\mathbf{u} = (1, \ln 2, \ln 3, \ln(-1), \ln\beta_1, \ln\beta_2, \ln\beta_3) \in \operatorname{Lie}(\mathbb{G}_a \times \mathbb{G}_m^6)$ lies within distance $O(\delta)$ of a rank-$1$ linear subspace over $K$ whose algebraic-subgroup containment is unconditionally forbidden by **Baker (1966)** ($\{1, \ln 2, \ln 3\}$ $\overline{\mathbb{Q}}$-indep.) + **Lindemann (1882)** ($\{1, \pi\}$ $\overline{\mathbb{Q}}$-indep.) + **Roy (1992, Cor. 2)**.
     - **Companion Rational-Exponent Triple $\bigl\{\pi^\pi,\; L(1, \chi_4)^{L(1, \chi_4)},\; L(1, \chi_{-3})^{\sqrt{3}\, L(1, \chi_{-3})}\bigr\}$:** Replacing $C$ by $C' := C^{\sqrt{3}} = (\frac{\pi}{3\sqrt{3}})^{\pi/3}$ makes BOTH $\Lambda_1 = \ln(\beta_1^{1/2}\beta_2^{-2})$ and $\Lambda_2' = \ln(\beta_1^{2/3}(\beta_3')^{-2})$ pure logarithms of algebraic numbers ($\gamma_1, \gamma_2$) while Row 1 $(1, \ln 2, \ln 3)$ has **fixed height $O(1)$**. Balancing Laurent's $2 \times 3$ interpolation determinant ($L_1 L_2 = S^3$, $d L_1 S \lesssim U$, $d L_2 S h \lesssim U$, $U = S^3\ln E \implies U \asymp d^6 h^3$) via **Waldschmidt (2000, Ch. 11 & Ch. 15) / Laurent–Roy (1999)** (`[CITED]`) yields
       $$\max\bigl(|\pi^\pi - \beta_1|,\; |L_4^{L_4} - \beta_2|,\; |L_3^{\sqrt{3} L_3} - \beta_3'|\bigr) \;>\; \exp\!\Bigl(-C_{\mathrm{LR}}'\, \mathbf{d^6}\, h^3\, \bigl(\ln(e d h)\bigr)^3\Bigr) \qquad (d \le 2 D^3), \tag{3.5}$$
       and via Lemma 0.1 for arbitrary nonzero polynomials $P_j \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H$, $\max_j |P_j| > \exp\bigl(-C_{\mathrm{LR,poly}}'\, \mathbf{D^{18}}\, \widetilde{h}^3\, (\ln(e D \widetilde{h}))^3\bigr)$!
     - **Flagship Pure Self-Power Triple $\bigl\{\pi^\pi,\; L(1, \chi_4)^{L(1, \chi_4)},\; L(1, \chi_{-3})^{L(1, \chi_{-3})}\bigr\}$:** Because $\Lambda_2 = \frac{2}{3}\ln\beta_1 - 2\sqrt{3}\ln\beta_3 \in \overline{\mathbb{Q}}\cdot\mathcal{L}$ carries the irrational algebraic coefficient $\sqrt{3}$, **Waldschmidt's Quantitative Linear Subgroup Theorem (2000, Ch. 11, Thm. 11.4)** (`[CITED]`) on $G = \mathbb{G}_a \times \mathbb{G}_m^6$ ($d \le 4 D^3$) yields an effective unconditional simultaneous approximation measure of polynomial growth in $(d, h)$:
       $$\max\bigl(|P_1(\pi^\pi)|,\; |P_2(L_4^{L_4})|,\; |P_3(L_3^{L_3})|\bigr) \;>\; \exp\!\Bigl(-C_{\mathrm{RW}}\, D^{\kappa_D}\, \widetilde{h}^{\kappa_h}\, \bigl(\ln(e D \widetilde{h})\bigr)^{\kappa_l}\Bigr), \tag{3.6}$$
       where the explicit exponents $(\kappa_D, \kappa_h, \kappa_l)$ are determined directly by the Waldschmidt Ch. 11 multiplicity-estimate parameters on $\mathbb{G}_a \times \mathbb{G}_m^6$ (with zero subgroup exceptions by Roy 1992 Cor. 2). *(Epistemic honesty note: unlike Parts I, II, and IV where every exponent is computed to exact integer sharpness, deriving a sharp numerical constant and minimal $(\kappa_D, \kappa_h)$ for the 7-dimensional $\sqrt{3}$-coupled group $\mathbb{G}_a \times \mathbb{G}_m^6$ requires the full unsimplified parameter matrix of Waldschmidt 2000 Ch. 11 and is NOT overclaimed here as $d^6 h^3$.)*

3. **(Explicit Baker–Wüstholz $m = 3$ Bound & Proved `[NULL]` Obstruction Against Mahler/Salikhov/Zeilberger–Zudilin $\mu(\pi)$-Substitution; `[PROVED (unconditional)]` + `[NULL]` + `[CITED]`):**
   *For ANY rational $p/q \in \mathbb{Q}$ ($q \ge 2$) and algebraic $(\beta_1, \beta_2) \in \overline{\mathbb{Q}}_{>0}^2$ ($d = [\mathbb{Q}(\beta_1, \beta_2):\mathbb{Q}] \le D^2$), whenever the homogeneous integer-coefficient $m = 3$ form $\Lambda_q^{(1)} := q\ln\beta_1 - 4 q\ln\beta_2 - 2 p\ln 2 \neq 0$, **Baker–Wüstholz (1993)** (`[CITED]`) gives the **100%-explicit** bound*
   $$\ln|\Lambda_q^{(1)}| \;>\; -1{,}174{,}136{,}684{,}544\; d^5 \ln(6 d)\, h'(\beta_1)\, h'(\beta_2)\, (\ln 2)\, \ln\max(4 q, 2|p|). \tag{3.7}$$
   ***`[NULL]` Obstruction:*** *Substituting ANY rational approximation $p/q$ to $\pi$ into $\Lambda_q^{(1)} = 2 q\Delta_{12} + (2\ln 2)\, q(\pi - p/q)$ **CANNOT** close the gap to yield an unconditional measure on $\{\pi^\pi, L_4^{L_4}\}$ (or $\{A, B, C\}$): by **Salikhov (2008) / Zeilberger–Zudilin (2020)** (`[CITED]`), $q|\pi - p/q| > q^{-6.103206} = \exp(-6.103206\ln q)$ for all large $q$, whereas even at $d = 1, h' = 1$ the Baker–Wüstholz exponent in (3.7) is $> 1.4582 \times 10^{12} \ln(4 q)$ — larger than $6.103206\ln q$ by a factor exceeding **$2.389 \times 10^{11}$**! Structurally, closing this gap on $\Lambda_1 = \pi\ln 2$ alone would prove transcendence of at least one of the 2-term pair $\{\pi^\pi, L(1, \chi_4)^{L(1, \chi_4)}\}$ — which is equivalent to the **open Strong Four Exponentials Conjecture**!*

*Proof.* (1) Differentiating (3.1) on $B_\infty((A, B, C), 0.05)$ yields $C_{12} = \frac{1/2}{A - 0.05} + \frac{2}{B - 0.05} = 2.587114\ldots < 2.588$, $C_{13} = \frac{2/3}{A - 0.05} + \frac{2\sqrt{3}}{C - 0.05} = 5.055589\ldots < 5.056$, and $C_{23} = (\ln 3) C_{12} + (\ln 2) C_{13} = 6.346503\ldots < 6.347$. (2) Follows from Roy (1992, Cor. 2), Laurent–Roy (1999), and Waldschmidt (2000, Ch. 11 & Ch. 15) plus Lemma 0.1. (3) Exact arithmetic $18 \cdot 4! \cdot 3^4 \cdot 32^5 = 1{,}174{,}136{,}684{,}544$, $\times \ln 6 \cdot \ln 2 = 1.4582226 \times 10^{12}$, divided by $6.103206$ gives $2.389273 \times 10^{11} \gg 1$ (verified in Part III of `verify_pi_pi_effective_measures_5d.py`). $\blacksquare$

---

## Part IV — Effective Baker–Wüstholz Lower Bound for the Global 4-Rank Impossibility Theorem & 100-Digit Simultaneous LLL / PSLQ / Continued-Fraction Census

### 4.1 Theorem IV.1: Quantitative Two-Branch Baker–Wüstholz Lower Bound for the Global 4-Rank Impossibility Theorem

Recall from [`transcendental_operations_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/transcendental_operations_forcing_5d.md) Theorem I.2 that for **EVERY** $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_\nu$ ($\nu \in \{1, 2\}$), **3** distinct rational collapsed ranks CAN simultaneously yield rational outputs (even all 3 on the single connected overhang branch!), whereas **4** distinct algebraic collapsed ranks is **UNCONDITIONALLY IMPOSSIBLE** (`[NULL]`). We now make this global 4-rank impossibility **completely quantitative**, obtaining a **100%-EXPLICIT Baker–Wüstholz (1993) $m = 3$ lower bound with ZERO uncomputed constants** on the critical collinear locus $\Delta_g = 0$!

**Theorem IV.1 (Quantitative Two-Branch Baker–Wüstholz / Waldschmidt Global 4-Rank Lower Bound; `[PROVED (unconditional)]` + `[PROVED (computer-assisted)]` + `[CITED]` Baker–Wüstholz 1993 & Waldschmidt 1993/2000).**
*Fix Strip $\nu \in \{1, 2\}$, ANY $(a, b) \in \mathbb{R}_{>0}^2 \setminus \mathcal{L}_\nu$, and ANY four pairwise distinct rational collapsed ranks $r_1, r_2, r_3, r_4 \in \mathbb{Q} \setminus \{\nu, \nu + 1\}$ with $\alpha_j := \frac{\nu + 1 - r_j}{r_j - \nu} \in \mathbb{Q}^\times$, common denominator $D_\alpha \in \mathbb{Z}_{\ge 1}$, and positive outputs $u_j > 0$ solving $\alpha_j u_j + \ln u_j = \alpha_j P_\nu + Q_\nu$ (on ANY choice of $W_0$ or $W_{-1}$ branch). Define the integer weights*
$$M := \bigl(D_\alpha(\alpha_3 - \alpha_2),\; D_\alpha(\alpha_1 - \alpha_3),\; D_\alpha(\alpha_2 - \alpha_1)\bigr) \in (\mathbb{Z}\setminus\{0\})^3,$$
$$M' := \bigl(D_\alpha(\alpha_4 - \alpha_2),\; D_\alpha(\alpha_1 - \alpha_4),\; D_\alpha(\alpha_2 - \alpha_1)\bigr) \in (\mathbb{Z}\setminus\{0\})^3,$$
*the coefficient height $B' := \max(|M_1|, |M_2|, |M_3|, |M_1'|, |M_2'|, |M_4'|, e)$, and the two exact elimination functionals vanishing at $(u_1, u_2, u_3, u_4)$:*
$$\mathcal{E}_{123}(z_1, z_2, z_3) := D_\alpha \Delta_g(1, 2, 3) + M_1\ln z_1 + M_2\ln z_2 + M_3\ln z_3,$$
$$\mathcal{E}_{124}(z_1, z_2, z_4) := D_\alpha \Delta_g(1, 2, 4) + M_1'\ln z_1 + M_2'\ln z_2 + M_4'\ln z_4, \tag{4.1}$$
*where $\Delta_g(i, j, k) := (\alpha_k - \alpha_j)\alpha_i z_i + (\alpha_i - \alpha_k)\alpha_j z_j + (\alpha_j - \alpha_i)\alpha_k z_k$. Fix $\delta_0 \in \bigl(0, \min(\frac{1}{4}\min_{i \neq j}|u_i - u_j|,\; \frac{1}{2}\min_j u_j)\bigr)$ and let $C_{\mathrm{Lip}}^{(4)}$ be the Lipschitz constant of $\max(|\mathcal{E}_{123}|, |\mathcal{E}_{124}|)$ on $B_\infty(u, \delta_0)$.*

*Then for EVERY algebraic quadruple $(\beta_1, \beta_2, \beta_3, \beta_4) \in \overline{\mathbb{Q}}^4$ with $\delta := \max_{1 \le j \le 4}|u_j - \beta_j| \le \delta_0$, individual degrees $\le D$ (so each triple generates a field of degree $d \le \mathbf{D^3}$!), and $h := \max_j \max(1, h(\beta_j))$:*
1. **(Branch A — Collinear Locus $\Delta_g(1, 2, 3) = \Delta_g(1, 2, 4) = 0$ — 100%-EXPLICIT Baker–Wüstholz $m = 3$ Lower Bound!):**
   *By Rolle's theorem on the unique inflection point $\alpha_{\mathrm{infl}} = K/(2 S_0)$, at least ONE of the pure homogeneous $m = 3$ forms $\Lambda_{123}^{\mathrm{hom}} = M_1\ln\beta_1 + M_2\ln\beta_2 + M_3\ln\beta_3$ or $\Lambda_{124}^{\mathrm{hom}} = M_1'\ln\beta_1 + M_2'\ln\beta_2 + M_4'\ln\beta_4$ is strictly nonzero, and **Baker–Wüstholz (1993)** gives the **completely explicit** bound:*
   $$\boxed{\;\delta \;>\; \frac{1}{C_{\mathrm{Lip}}^{(4)}}\,\exp\!\Bigl(-1{,}174{,}136{,}684{,}544\; d^5 \ln(6 d)\, h'_{\max}{}^3\, \ln B'\Bigr) \qquad (d \le D^3).\;} \tag{4.2}$$
2. **(Branch B — Non-Collinear Locus $\max(|\Delta_g(1, 2, 3)|, |\Delta_g(1, 2, 4)|) > 0$):**
   *The nonzero functional $\mathcal{E}_{ijk} = w - \ln\gamma$ is an $n = 1$ inhomogeneous linear form ($w = D_\alpha \Delta_g \neq 0$, $\gamma = \beta_i^{-M_i}\beta_j^{-M_j}\beta_k^{-M_k}$), bounded unconditionally by **Waldschmidt (1993/2000)** as $\delta > \exp(-C_{\mathrm{W}}^{(4)}\, d^3 h (h + \ln d)\ln(e d h))$ — strictly **sharper** in both $d$ and $h$ than (4.2)!*
3. **(Unified Arbitrary-Polynomial Bound via Lemma 0.1 — Zero Multiplicity Loss):** *Combining Branches A and B with Lemma 0.1 ($k = 3$ per triple, $A = 5 \implies e_{j_0} d^5 \le \mathbf{D^{15}}$!), for ALL nonzero polynomials $P_1, P_2, P_3, P_4 \in \mathbb{Z}[X]$ of degree $\le D$ and height $\le H$:*
   $$\boxed{\;\max_{1 \le j \le 4} |P_j(u_j)| \;>\; \exp\!\Bigl(-C_{\mathrm{BW},4}\, \mathbf{D^{15}}\, \ln(6 D^3)\, \widetilde{h}^3\, \ln B'\Bigr).\;} \tag{4.3}$$
4. **(Explicit Overhang Instantiation at BOTH $(\pi, \pi)$ and $(e, \pi)$ — Minimal Integer Height $B' = 3$!):**
   *Choosing the four genuine Strip-1 overhang rational ranks*
   $$r_1 = \frac{39}{19} = 2 + \frac{1}{19}, \qquad r_2 = \frac{47}{23} = 2 + \frac{1}{23}, \qquad r_3 = \frac{59}{29} = 2 + \frac{1}{29}, \qquad r_4 = \frac{79}{39} = 2 + \frac{1}{39}, \tag{4.4}$$
   *ALL FOUR lie strictly inside the Regime-I overhang interval $(2, r_{\max})$ for BOTH $(\pi, \pi)$ ($r_{\max} = 2.054321\ldots > \frac{39}{19} = 2.052631\ldots$) AND $(e, \pi)$ ($r_{\max} = 2.066010\ldots > \frac{39}{19}$), with $\alpha_j = -\frac{1}{20}, -\frac{1}{24}, -\frac{1}{30}, -\frac{1}{40}$ ($D_\alpha = 120$), exact `SymPy`-certified integer weights **$M = (1, -2, 1)$** and **$M' = (2, -3, 1)$**, and minimal coefficient height **$B' = 3$** ($\ln B' = \ln 3 = 1.098612\ldots$)!*

*Proof.* By `SymPy` verification (Part IV of `verify_pi_pi_effective_measures_5d.py`), $\mathcal{E}_{123}$ and $\mathcal{E}_{124}$ eliminate $(P_\nu, Q_\nu)$ identically. On $B_\infty(u, \delta_0)$, $\beta_1, \dots, \beta_4$ are strictly distinct and positive; hence on Branch A ($\Delta_g(1, 2, 3) = \Delta_g(1, 2, 4) = 0$), the collinearity parameters $(S_0, K)$ are uniquely determined by $(\alpha_1, \beta_1)$ and $(\alpha_2, \beta_2)$ with $K \neq 0$, so simultaneous vanishing $\Lambda_{123}^{\mathrm{hom}} = \Lambda_{124}^{\mathrm{hom}} = 0$ would yield 4 distinct real roots of $\ln(S_0 - K/\alpha) - (m\alpha + c) = 0$, contradicting Rolle's theorem on the unique inflection point $\alpha_{\mathrm{infl}} = K/(2 S_0)$ ([`transcendental_operations_forcing_5d.md`](file:///D:/Math/operator_theory/theorems/transcendental_operations_forcing_5d.md) Thm. I.2). Thus **Baker–Wüstholz (1993)** (`[CITED]`) applies directly to the non-vanishing homogeneous $m = 3$ form over $K_{123}$ or $K_{124}$ ($d \le D^3$), yielding (4.2) with $18 \cdot 4! \cdot 3^4 \cdot 32^5 = 1{,}174{,}136{,}684{,}544$. On Branch B, Hermite–Lindemann forces $\mathcal{E}_{ijk} \neq 0$, and Waldschmidt (1993/2000) gives the sharper $d^3 h(h + \ln d)\ln(e d h)$ bound. Applying Lemma 0.1(3) yields (4.3). $\blacksquare$

#### Table IV.1 — Certified 4-Rank Overhang Outputs & Explicit Baker–Wüstholz $m = 3$ Bounds at $(\pi, \pi)$ and $(e, \pi)$ (`[NUMERICAL]`, 125 dps)

| Base $(a, b)$ | $r_{\max}$ & $C_{\mathrm{Lip}}^{(4)}$ ($\delta_0 = 0.05$) | Lower Overhang $W_0$ Outputs $(u_1, u_2, u_3, u_4)$ | Upper Overhang $W_{-1}$ Outputs |
|---|---|---|---|
| **$(\pi, \pi)$** | $r_{\max} = 2.0543214637\ldots$ <br> $C_{\mathrm{Lip}}^{(4)} = 0.1932154\ldots$ | $u_1 = 16.22476308115562370\ldots$ <br> $u_2 = 13.12548013505134109\ldots$ <br> $u_3 = 11.90293012815281428\ldots$ <br> $u_4 = 11.14521895839669345\ldots$ | $(24.3198\ldots,\; 39.6711\ldots,\; 60.8534\ldots,\; 98.1748\ldots)$ |
| **$(e, \pi)$** | $r_{\max} = 2.0660099899\ldots$ <br> $C_{\mathrm{Lip}}^{(4)} = 0.3330119\ldots$ | $u_1 = 11.09479082193760572\ldots$ <br> $u_2 = 10.25669639119120442\ldots$ <br> $u_3 = 9.70872410090347966\ldots$ <br> $u_4 = 9.30871306694828606\ldots$ | $(32.7329\ldots,\; 46.5686\ldots,\; 68.1845\ldots,\; 106.9742\ldots)$ |

Sample explicit Baker–Wüstholz $m = 3$ lower bounds (Branch A, $B' = 3$, at $(\pi, \pi)$):
- $(D = 1,\; H = 10,\; d \le 1)$: $-\ln\delta < 5.0174 \times 10^{13}$ ($\delta > 10^{-2.179 \times 10^{13}}$);
- $(D = 1,\; H = 10^6,\; d \le 1)$: $-\ln\delta < 6.5648 \times 10^{15}$ ($\delta > 10^{-2.851 \times 10^{15}}$);
- $(D = 2,\; H = 10^3,\; d \le 8)$: $-\ln\delta < 6.7852 \times 10^{19}$ ($\delta > 10^{-2.947 \times 10^{19}}$);
- $(D = 3,\; H = 10^3,\; d \le 27)$: $-\ln\delta < 4.1351 \times 10^{22}$ ($\delta > 10^{-1.796 \times 10^{22}}$).

---

### 4.2 100-Digit Simultaneous LLL, PSLQ, and Continued-Fraction Diophantine Census (`[NUMERICAL]`, 125 dps)

All four flagship tuples were subjected to a comprehensive 125-dps ($> 100$ certified digits) empirical Diophantine census in [`verify_pi_pi_effective_measures_5d.py`](file:///D:/Math/operator_theory/scratch/verify_pi_pi_effective_measures_5d.py):

#### (A) 100-Digit PSLQ Independence Census (`tol = 1e-100`, 17/17 NULL)
- **Individual algebraicity ($\deg \le 6$, $|c_k| \le 10^8$, Dirichlet safety margin $> 50$ orders of magnitude):** **NULL** for all 9 constants $\pi^\pi$, $y^*(\pi, \pi)$, $r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)$, $\operatorname{Re}(\pi^{i\pi})$, $\operatorname{Im}(\pi^{i\pi})$, $y_{\mathrm{fold}}^+(\pi, \pi)$, $y_{\mathrm{fold}}^-(\pi, \pi)$, $L(1, \chi_4)^{L(1, \chi_4)}$, $L(1, \chi_{-3})^{L(1, \chi_{-3})}$.
- **Joint $\mathbb{Q}$-linear independence with $1$ ($|c_k| \le 10^{15}$):** **NULL** for all 4 flagship tuples.
- **Joint polynomial independence ($\deg \le 2$ for 3-tuples, $\deg \le 3$ for $\{y_{\mathrm{fold}}^+, y_{\mathrm{fold}}^-\}$, $|c_k| \le 10^6$, Dirichlet safety margin $> 46$ orders of magnitude):** **NULL** for all 4 tuples (mod $\operatorname{Re}^2 + \operatorname{Im}^2 = 1$ on $\pi^{i\pi}$).

#### (B) Continued-Fraction Census (First 12 Partial Quotients & 29-Term Khinchin Mean; $K_0 = 2.68545\ldots$)

| Constant | Continued Fraction $[a_0;\; a_1, \dots, a_{11}, \dots]$ | $\max(a_1..a_{29})$ | Khinchin $K_{29}$ |
|---|---|---|---|
| $\pi^\pi$ | $[36;\; 2, 6, 9, 2, 1, 2, 5, 1, 1, 6, 2, \dots]$ | $291$ | $3.3104$ |
| $y^*(\pi, \pi)$ | $[13;\; 2, 10, 8, 1, 1, 2, 1, 3, 2, 6, 1, \dots]$ | $10$ | $2.2427$ |
| $r_{\mathrm{eff}}(\pi^\pi; \pi, \pi)$ | $[2;\; 22, 10, 1, 2, 4, 16, 1, 378, 1, 4, 1, \dots]$ | $378$ | $3.6872$ |
| $\operatorname{Re}(\pi^{i\pi})$ | $[-1;\; 9, 1, 5, 2, 1, 5, 4, 1, 17, 16, 1, \dots]$ | $117$ | $3.4652$ |
| $\operatorname{Im}(\pi^{i\pi})$ | $[-1;\; 1, 1, 3, 1, 1, 1, 1, 3, 3, 2, 5, \dots]$ | $32$ | $2.1848$ |
| $y_{\mathrm{fold}}^+(\pi, \pi)$ | $[19;\; 2, 2, 4, 12, 1, 1, 2, 1, 1, 1, 5, \dots]$ | $12$ | $1.6159$ |
| $y_{\mathrm{fold}}^-(\pi, \pi)$ | $[2;\; 1, 3, 3, 1, 12, 1, 29, 5, 55, 1, 17, \dots]$ | $55$ | $2.7807$ |
| $r_{\max}(\pi, \pi)$ *(Möbius shift of $y_{\mathrm{fold}}^+$)* | $[2;\; 18, 2, 2, 4, 12, 1, 1, 2, 1, 1, 1, \dots]$ | $18$ | $1.7431$ |
| $r_{\min}(\pi, \pi)$ *(Möbius shift of $y_{\mathrm{fold}}^-$)* | $[2;\; 1, 1, 3, 3, 1, 12, 1, 29, 5, 55, 1, \dots]$ | $55$ | $2.7150$ |
| $L(1, \chi_4)^{L(1, \chi_4)}$ | $[0;\; 1, 4, 1, 3, 1, 2, 5, 2, 1, 3, 1, \dots]$ | $45$ | $1.8568$ |
| $L(1, \chi_{-3})^{L(1, \chi_{-3})}$ | $[0;\; 1, 2, 1, 4, 3, 22, 54, 2, 5, 7, 1, \dots]$ | $58$ | $3.9537$ |

*(Notice the exact integer Möbius shift $r_{\max/\min} = 2 + (y_{\mathrm{fold}}^\pm - 1)^{-1}$ visibly inserting $a_1 = 18$ and $a_1 = 1$ at the front of the identical partial-quotient tail!)*

#### (C) Simultaneous LLL Diophantine Approximation Census ($Q \sim 10^2 \text{ to } 2.6 \times 10^{12}$)

Using exact-integer LLL reduction on the $(k+1)$-dimensional simultaneous Minkowski lattice across six scale grids $Q \in \{10^2, 10^4, 10^6, 10^8, 10^{10}, 10^{12}\}$, we measure the empirical simultaneous approximation exponent $\omega_{\mathrm{emp}}(q) := -\frac{\ln\max_j |y_j - p_j/q|}{\ln q}$ against Dirichlet's universal pigeonhole exponent $1 + \frac{1}{k}$ ($= \frac{4}{3} = 1.3333$ for $k = 3$, $= \frac{3}{2} = 1.5000$ for $k = 2$) and our proved Theorem I.1 Hermite–Padé lower bound:

| Flagship Tuple (Dirichlet $1 + 1/k$) | Small-$q$ Best LLL Hit | Large-$q$ Best LLL Hit ($q \sim 10^{11}$–$10^{12}$) | Max $\omega_{\mathrm{emp}}$ | Proved Theoretical Floor Comparison |
|---|---|---|---|---|
| **1. $\{\pi^\pi, y^*, r_{\mathrm{eff}}\}$** ($4/3 = 1.3333$) | $q = 65$: $\delta = 8.92 \times 10^{-4}$, $\omega = 1.6823$ | $q = 266{,}007{,}287{,}036$: $\delta = 7.06 \times 10^{-17}$, $\omega = 1.4137$ | $1.6823$ | $-\ln\delta = 37.19 \ll 6.52 \times 10^{25}$ (Thm. I.1 HP) |
| **2. $\{\pi^\pi, \operatorname{Re}(\pi^{i\pi}), \operatorname{Im}(\pi^{i\pi})\}$** ($4/3 = 1.3333$) | $q = 305$: $\delta = 1.67 \times 10^{-4}$, $\omega = 1.5201$ | $q = 2{,}603{,}873{,}168{,}333$: $\delta = 1.03 \times 10^{-17}$, $\omega = 1.3682$ | $1.5201$ | Generic $O(q^{-4/3})$ decay vs. Thm. II.1(1) $\exp(-C(\ln q)^2(\ln\ln q)^2)$ |
| **3. $\{y_{\mathrm{fold}}^+, y_{\mathrm{fold}}^-\}$** ($3/2 = 1.5000$) | $q = 132$: $\delta = 1.94 \times 10^{-4}$, $\omega = 1.7509$ | $q = 702{,}800{,}522{,}987$: $\delta = 2.10 \times 10^{-19}$, $\omega = 1.5767$ | $1.7509$ | Generic $O(q^{-3/2})$ decay vs. Thm. II.1(2) $\exp(-C(\ln q)^3)$ |
| **4. $\{\pi^\pi, L_4^{L_4}, L_3^{L_3}\}$** ($4/3 = 1.3333$) | $q = 145$: $\delta = 3.99 \times 10^{-4}$, $\omega = 1.5726$ | $q = 508{,}850{,}315{,}212$: $\delta = 4.98 \times 10^{-17}$, $\omega = 1.3926$ | $1.5726$ | Generic $O(q^{-4/3})$ decay vs. Thm. III.1 Waldschmidt Ch. 11 |

All four flagship tuples exhibit completely generic, non-Liouville, Dirichlet-optimal simultaneous Diophantine behavior up to $q > 2.6 \times 10^{12}$, fully consistent with the conjectured algebraic independence of every coordinate under Schanuel's Conjecture and unconditionally separated from simultaneous algebraic collapse by Theorems I.1–IV.1.
