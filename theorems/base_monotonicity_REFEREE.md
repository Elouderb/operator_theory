# Referee report — `theorems/base_monotonicity.md` (card e6778c2d)

Adversarial pass. Goal: break the results. Context read: `super_root_path.md` §2
(Props. 2.2, 2.4, 2.6, 2.7, Rem. 2.6a, Thm. 2.8), `third_strip.md` §1 (Lemma 1.1,
Props. 1.2, 1.3, Cor. 1.4) and §2, then the target file in full. Numerics in
`scratch/ref_bm_*.py` (mpmath, dps as noted), reusing the `Koenigs` harness.

Verdict format per claim: **HOLDS** / **HOLDS WITH FIX** / **BROKEN**.

## Part A — analytic audit (symbolic re-derivations)

### A1. Definition 2.1 / Prop. 2.2 (translation family) — **HOLDS**
Re-derived from scratch. $f(y)=\Phi_q^{-1}(y\Phi_q(a))$, so
$\Phi_q(f(y))=y\Phi_q(a)>0$ whenever $y>0$; hence
$s\mapsto\ln\Phi_q(f(y))=\ln y+\ln\Phi_q(a)=\ln y+\tau$, and with
$y=\Phi_q^{-1}(e^s)$ this is exactly $H_\tau(s)=Q(s)+\tau$,
$Q=\ln\circ\Phi_q^{-1}\circ\exp$. $Q$ depends only on $q$: correct, and the
mechanism is transparent — $f$ is *linear in $y$ after applying $\Phi_q$*, so
$\ln\Phi_q\circ f$ is a shift of $\ln y$. $s_0=\ln\Phi_q(1)=\ln(1-q)$: correct.
$q=1$: $Q(s)=\ln\exp(e^s)=e^s$, $\tau=\ln\ln a$: correct.

**Domain (the referee's specific worry) is clean.** $s=\ln\Phi_q(y)$ needs
$\Phi_q(y)>0\iff y>e_q$, so $s$ is a bijection $(e_q,\infty)\to\mathbb R$ and
$H_\tau:\mathbb R\to\mathbb R$ with **no** domain restriction (the image
$Q(\mathbb R)=(\ln e_q,\infty)$, and adding $\tau$ keeps it in $\mathbb R$).
The forward orbit $\mathcal O_+\subset[\min(1,L),\max(1,L)]\subset(e_q,e)$ is
strictly inside. One genuine gap in coverage: for $e_q<a\le1$ the basin is all of
$X=(0,\infty)$ (`third_strip.md` Lemma 2.1(2)), and the $s$-coordinate does **not**
cover $y\le e_q$. Harmless for §§2–5 (everything is on $\mathcal O_+$) but it makes
the phrase "on the basin" in Thm. 2.5/2.6 imprecise — see A4.

### A2. Lemma 2.3 ($Q',Q''$ closed forms) — **HOLDS**
Verified symbolically term by term. With $\Phi=\Phi_q$: $y\Phi'-\Phi=q(1-\ln y)$,
$-y\Phi''=q/y$, so
$\frac{d}{dy}\frac{\Phi}{y\Phi'}=\frac{\Phi'(y\Phi'-\Phi)-y\Phi\Phi''}{y^2\Phi'^2}
=\frac{q[\Phi'(1-\ln y)+\Phi/y]}{y^2\Phi'^2}$, and
$\Phi'(1-\ln y)+\Phi/y=(1-q)(2-\ln y)+q/y$ exactly (the $\ln y$ terms in the
$q/y$ slot cancel). Multiplying by $dy/ds=\Phi/\Phi'$ gives the boxed $Q''$.
$q=1$ limit $Q'=Q''=e^s=\ln y$: correct.
Sign: on $\mathcal O_+\subset(e_q,e)$, $2-\ln y>1$ and $\Phi_q(y)>0$, so $Q''>0$. Correct.

### A3. Lemma 2.4 (transport of signs) — **HOLDS**
$v(s)=(ds/dy)V_a(y)=V_a(y)\Phi'(y)/\Phi(y)$ (vector-field pushforward, and $s\leftrightarrow y$
is $a$-free so $\partial_\tau$ at fixed $s$ = $\partial_\tau$ at fixed $y$);
$da/d\tau=\Phi(a)/\Phi'(a)>0$. Both prefactors positive on $\mathcal O_+$. Correct.
Consistency check that the file does not make but that the referee did:
Lemma 2.4 + `super_root_path.md` Prop. 2.7 give
$D(s^*)=\frac{\Phi'(L)}{\Phi(L)}\frac{\Phi(a)}{\Phi'(a)}\cdot\frac{-\ln\lambda}{1-\lambda}\frac{L\Phi'(a)}{\Phi'(L)}
=\frac{-\ln\lambda}{1-\lambda}\cdot\frac{L\Phi(a)}{\Phi(L)}=D^\ast$
because $\Phi(L)=L\Phi(a)$ (fixed-point equation). So Lemma 3.1's first identity is
consistent with Prop. 2.7 — a nontrivial cross-check that passes.

### A4. Thm. 2.5 (one-term transport) — **HOLDS** (statement); **HOLDS WITH FIX** (the words "on the basin")
Re-derived. Julia in the $s$-coordinate is $v_\tau\circ H_\tau=H_\tau'\cdot v_\tau$.
$\partial_\tau$ at fixed $s$, using $\partial_\tau H\equiv1$, $\partial_\tau H'\equiv0$:
$$D(H(s))+v'(H(s))\cdot 1=Q'(s)D(s)+0\cdot v(s)\Rightarrow(2.1).$$
$\partial_s$ of Julia: $v'(H)H'=H''v+H'v'\Rightarrow(2.2)$. Both correct.

*Why the $(\partial_af')V$ term of `super_root_path.md` Thm. 2.8 vanishes:* it does **not**
vanish; it is *reparametrised away*. Under $y\mapsto s$ the family $\{f_{q,a}\}_a$ becomes
$\{Q+\tau\}_\tau$, whose $\tau$-derivative of the *derivative* is identically zero because
$Q$ carries all the $y$-dependence and $\tau$ none. The other term
$-V_a'(f)(\partial_af)$ becomes $-v'(H)\cdot 1$. This is a genuine simplification and
the file's account of it is accurate — with the caveat that $D$ here means
$\partial_\tau v_\tau$ (Lemma 2.4), **not** $\partial_aV_a$; the two differ by a positive
factor. The file reuses the letter $D$ for both (§0 defines $D=\partial_aV_a$;
Lemma 2.4 redefines it). **FIX:** state the overload explicitly at Lemma 2.4, or
write $\tilde D$ in the $s$-coordinate. It never causes a sign error, but §5.1 mixes
the two conventions in one sentence ("$R(h)=\partial_aT_q(a,h)>0$" alongside the
$s$-coordinate $R$ of Prop. 2.8).

### A5. Thm. 2.6 ($v'<\ln\lambda$) — upper half **HOLDS**; lower half **HOLDS WITH FIX** (over-claimed domain)
*Upper half, $1<a<a_+(q)$.* The proof is correct and, importantly, the domain is safe:
"$s<s^*$ in the basin" is exactly $y\in(e_q,L)$ with $L<e$, so $\ln y<1<2$ and
Lemma 2.3 gives $Q''>0$ on **all** of it — no extra hypothesis is needed. Iterates
$H^{\circ n}(s)\uparrow s^*$, $v>0$, so (2.2) makes $v'$ strictly increasing along the
orbit with limit $v'(s^*)=\ln\lambda$; hence $v'(s)<\ln\lambda$. **HOLDS.**

*Lower half, $e_q<a<1$.* Here the file writes "the same argument gives the **reverse**
inequality $v'(s)>\ln\lambda$ for $s>s^*$". As stated (for all $s>s^*$ in the basin)
this is **not** covered by the argument: for $a\le1$ the basin is $J=X$
(`third_strip.md` Lemma 2.1(2)), so $\{s>s^*\}$ is $y\in(L,\infty)$, unbounded, and
Lemma 2.3's sign condition $\ln y<2+\frac{q}{(1-q)y}$ **fails** for $y\gtrsim e^2$.
Where $Q''<0$ and $v<0$, (2.2) reverses and $v'$ is no longer monotone along the orbit,
so the limit argument gives nothing. See B2 for the numerical hunt.
**FIX:** restrict the lower-half clause to $\mathcal O_+=[L,1]$ (where $y\le1<e$ and
$Q''>0$), which is all the file ever uses. With that restriction it **HOLDS**.
The same wording fix applies to the phrase "on the basin" in Thm. 2.5.

### A6. Cor. 2.7 (forward propagation) — **HOLDS**
$D(H(s))=Q'(s)D(s)-v'(H(s))\ge 0+(-\ln\lambda)>0$ when $D(s)\ge0$, $Q'>0$, $H(s)<s^*$.
Induction along $H^{\circ n}$ is legitimate because $\mathcal O_+$ below $s^*$ is
forward-invariant. Correct, and the file is honest that it only moves the problem to
the same unit window that Prop. 2.4(3) already isolates.

### A7. Prop. 2.8 (Abel cocycle) — boxes **HOLD**; item (1) is **BROKEN as stated**
The three boxed identities re-derive cleanly:
$\partial_\tau$ of $\alpha_\tau(Q(s)+\tau)=\alpha_\tau(s)+1$ at fixed $s$ gives
$A(H(s))+\alpha'(H(s))=A(s)$, i.e. $A(s)-A(H(s))=1/v(H(s))$;
$A'=\partial_s\partial_\tau\alpha=\partial_\tau(1/v)=-D/v^2$;
$\partial_\tau$ of $\alpha_\tau(\sigma(h))=\alpha_\tau(s_0)+h$ gives
$\partial_\tau\sigma(h)=v(\sigma(h))[A(s_0)-A(\sigma(h))]$. Item (2) (telescoping) and
item (3) ($\int_x^{x+1}\hat\chi=A(\Theta(x))-A(\Theta(x+1))=\Lambda(x+1)$) are correct.

**But item (1) claims an equivalence that is false.** Written out for $a>1$ ($v>0$):
the boxed identity gives
$$R(h)>0\ \forall h>0\iff A(\sigma(h))<A(s_0)\ \forall h>0,$$
i.e. *$A\circ\sigma$ stays strictly below its initial value* — **not** that it is strictly
decreasing. Strict decrease is strictly stronger, and by the file's own computation
$\frac{d}{dh}A(\sigma(h))=-D/v$, so "strictly decreasing" $\iff D>0$ on $\mathcal O_+$
— which `super_root_path.md` Prop. 2.6 (quoted in this file's §1 item 3) explicitly says is
**sufficient but not necessary** ("The converse fails"). So Prop. 2.8(1) asserts the
equivalence of (A) with a condition the file elsewhere states is not equivalent to (A).
This is an internal contradiction, and the parenthetical
"(Not merely sufficient — this is an equivalence, unlike the $D>0$ criterion …)"
is exactly backwards: the *identity* is an equivalence, the *monotonicity reading* is not.
**FIX:** replace item (1) by
"(A) at base $a$ for all real $h>0$ $\iff$ $A(\sigma(h))<A(s_0)$ for all $h>0$ (for $a>1$;
$>$ for $a<1$). $D>0$ on $\mathcal O_+$ is the stronger statement that $A\circ\sigma$ is
strictly monotone." Item (3)'s reading of the gap (the unit-window mean is prescribed,
the initial partial window is not) is unaffected and is the file's best observation.
Also: this file's $R$ denotes $\partial_\tau\sigma(h)$ while `super_root_path.md`'s $R$ is
$\partial_aT_q(a,h)$; sign-equivalent, but the symbol should be disambiguated.

### A8. Lemma 3.1, Def. 3.2, Thm. 3.3 — **HOLD** (all three re-derived independently)
* $D(s^*)=D^\ast$: (2.1) at $s^*$. Cross-checks against Prop. 2.7 (see A3).
* $v''(s^*)=Q''(s^*)D^\ast/\lambda$: $\partial_s$ of (2.1) at $s^*$; the $D'$ terms cancel
  because $Q'(s^*)=\lambda$. Correct.
* $D'(s^*)$: with $v_\tau(s)=\ln\lambda\,(s-s^*)+b_2(s-s^*)^2+\cdots$,
  $\partial_\tau$ at fixed $s$ then $\partial_s$ at $s^*$ gives $D'(s^*)=\dot\lambda/\lambda-2b_2\dot s^*$;
  $\dot s^*=1/(1-\lambda)$ from $s^*=Q(s^*)+\tau$ (uses $\partial_\tau Q\equiv0$ — the whole
  point of Prop. 2.2), $\dot\lambda=Q''(s^*)\dot s^*$, $2b_2=v''(s^*)$. Result
  $D'(s^*)=\frac{Q''(s^*)\dot s^*}{\lambda}(1-D^\ast)=\frac{Q''(s^*)(1-\lambda+\ln\lambda)}{\lambda(1-\lambda)^2}<0$.
  Correct, and $1-\lambda+\ln\lambda<0$ on $(0,1)$ is elementary.
* Def. 3.2: the two forms of $\varepsilon$ agree because $D^\ast(\lambda-1)=\ln\lambda$ exactly.
  Double zero at $s^*$ verified: $\varepsilon(s^*)=D^\ast(\lambda-1)-\ln\lambda=0$ and
  $\varepsilon'(s^*)=D^\ast Q''(s^*)-\lambda v''(s^*)=0$ by the second bullet. Correct.
* Thm. 3.3: the increment computation is exact —
  $\Lambda(x+k)-\Lambda(x+k-1)=-\frac{Q'(s_{k-1})-1}{v(s_k)}$ (Julia),
  $\Lambda'(x+k)=-v'(s_k)/v(s_k)$, so
  $\Xi(x+k)-\Xi(x+k-1)=\frac{D^\ast(Q'(s_{k-1})-1)-v'(s_k)}{v(s_k)}=\frac{\varepsilon(s_{k-1})}{v_k}$.
  $\Xi\to D'(s^*)/v'(s^*)=D'(s^*)/\ln\lambda$ by L'Hôpital. Summation to $\infty$ is
  legitimate because the tail is $O(\lambda^k)$. **HOLDS.**
* **Convergence rate — the file's claim is right but understated.** Terms are
  $\varepsilon(s_{k-1})/v_k=O(\lambda^{2k})/\Theta(\lambda^k)=O(\lambda^k)$: geometric with
  ratio $\lambda$, so the truncation at $N$ terms in the harness costs $O(\lambda^N)$.
  At $\lambda=0.93$ (the file's worst upper-half sample) $\lambda^{45}\approx4\times10^{-2}$
  relative to the first term — see B4: the harness default `N=45` is **not** enough near
  $a_+(q)$, and this affects the reported margins.
* Minor: (M) is stated "for every $s\in\mathcal O_+=[1,L]$", but $\Sigma(s^*)$ is $0/0$.
  Read $\Sigma(s^*):=0$ (so (M) is $0\le\Xi_\infty$, trivially true). Should be said.

### A9. Thm. 4.1 (proved sub-window near $a=1$) — **HOLDS**, but weaker than it reads
Checked every step.
* **Is $a=1$ in the regime?** Yes for $q\in(0,1)$: $e_q<1<a_+(q)$ (`third_strip.md` Cor. 1.4),
  $\Phi_q(1)=1-q>0$, $L(1)=1$ (since $\Phi_q(1)=1\cdot\Phi_q(1)$) and
  $\lambda(1)=\Phi_q(1)/\Phi_q'(1)=(1-q)/1=1-q\in(0,1)$. So $a=1$ is an **ordinary,
  hyperbolic** point of regime (A) — *not* degenerate. What degenerates is only the
  *orbit*: $\mathcal O_+(1)=\{1\}=\{L(1)\}$, a single point. The file says this correctly.
* $D(L)|_{a=1}=\frac{-\ln(1-q)}{q}>0$: correct (Prop. 2.7 with $L=1$, $\Phi_q'(a)=\Phi_q'(L)$).
* **"for ALL real $h>0$" is justified, and needs no uniformity argument.** $\mathcal O_+(a)$
  is the *closed* interval with endpoints $1$ and $L(a)$ — it contains its limit point
  $L(a)$ — and it is contained in the fixed open box $N$ on which $\partial_aV_a>0$.
  So $\inf_{\mathcal O_+}\partial_aV_a>0$ automatically (continuity on a compact set),
  and `super_root_path.md` Prop. 2.6 integrates. The $h\to\infty$ end is the *easiest*
  point here, not the hardest. **HOLDS.**
* **$\epsilon_q$ is purely existential**, and the file says so. Two things it does not say:
  (i) the argument gives no handle on $\epsilon_q$ because it is a bare compactness/continuity
  argument — an effective version would need a quantitative modulus for $\partial_aV_a$,
  i.e. exactly the kind of bound (M) is missing; (ii) **$\epsilon_q$ is not uniform in $q$**
  and must collapse as $q\uparrow1$, since $a=1$ becomes $e_1$, where $\lambda\to0$ and
  $D^\ast\to\infty$. So Thm. 4.1 is a *family* of sub-windows shrinking to nothing in the
  classical limit. §6.1 says it "does not transfer to $q=1$" but not that it degenerates
  *continuously* as $q\uparrow1$. Recommend adding.

### A10. Thm. 4.2 and the reduction (M) $\Rightarrow$ (O1) — **HOLDS**
Each equivalence is immediate algebra from $D=D^\ast+v\Xi$, $\Xi=\Xi_\infty-\Sigma$ and
$\operatorname{sign}v$; I re-checked all four:
upper half $D\ge D^\ast\iff\Xi\ge0\iff\Sigma\le\Xi_\infty$;
$D>0\iff\Sigma<\Xi_\infty+D^\ast/v$; lower half $D>0\iff|v|(\Xi_\infty-\Sigma)<D^\ast$.
All correct, and the logical direction of the file's use — (M) $\Rightarrow$ $D\ge D^\ast>0$
$\Rightarrow$ (O1) via `super_root_path.md` Prop. 2.6 — is sound (sufficiency only, as
stated). The margin columns of §5.1 are computed for the right quantities:
"upper" $=1-\Sigma/\Xi_\infty=\Xi/\Xi_\infty$, "lower" $=1-|v|\Xi/D^\ast=D/D^\ast$.
**But see B3: those are the wrong *normalisations* to draw the file's conclusion from.**

## Part B — independent numerics (`scratch/ref_bm_1..6.py`, mpmath, dps 25–45)

All checks written from the *statements*, reusing only the `Koenigs` harness; $D$ recomputed
by central differences in $\tau$ with several step sizes, $\Sigma$ resummed with a variable
term count, and $\Xi$ also obtained *without* $\Sigma$ as $(D-D^\ast)/v$.

### B1. The identities are far more accurate than the file reports — and the file's error attribution is wrong
At dps $=45$, $\Sigma$ summed to $800$ terms, $D$ by central difference with $h=10^{-14}$:

| $q$ | $a$ | $\lambda$ | Thm. 3.3 vs $D$ | (2.1) resid | (2.2) resid |
|---|---|---|---|---|---|
| 0.5 | 0.879639 | 0.3377 | $3.0\times10^{-19}$ | $1.7\times10^{-30}$ | $0$ |
| 0.5 | 1.12964  | 0.7375 | $3.7\times10^{-18}$ | $2.2\times10^{-31}$ | $9\times10^{-45}$ |
| 1   | 1.4002   | 0.6356 | $2.6\times10^{-17}$ | $1.3\times10^{-30}$ | $5\times10^{-44}$ |

So **Thm. 3.3 is confirmed to 17–19 digits**, not 8. Moreover, at dps $=25$ the
finite-difference $D$ is *stable to 12 printed digits* across steps $h=10^{-6},10^{-8},10^{-10}$.
Hence the file's statements
"*(2.1) to $1.5\times10^{-15}$, the loss being the $O(10^{-8})$ finite difference used for $D$*" (§2.2)
and "*max rel. error $2.0\times10^{-8}$*" (group 5) **misattribute their own error**: the
finite difference is not the bottleneck. The $2\times10^{-8}$ is caused by
(a) truncating $\Sigma$ at the harness default `N=45` and (b) dps $=25$ working precision.
This matters because it means the numerics *understate* the evidence and, worse, the
same truncation biases the §5.1 margins (B4).

### B2. Thm. 2.6, lower half: the proof's hypothesis genuinely fails off the orbit — conclusion survives
Lemma 2.3's sign condition is $\ln y<2+\frac{q}{(1-q)y}$, i.e. $y\lesssim e^{2}$. For $a\le1$
the basin is all of $X$, so "$s>s^*$ in the basin" reaches arbitrarily large $y$. Measured
$Q''$ and $v'$ there ($q=0.5$, three bases; $q=0.1$):

| $y$ | 3 | 8 | 20 | 200 | $10^{5}$ | $10^{12}$ |
|---|---|---|---|---|---|---|
| $Q''$ ($q=0.5$) | $+0.237$ | $+0.0050$ | $-0.047$ | $-0.0167$ | $-9.5\times10^{-5}$ | $-2.6\times10^{-11}$ |

$Q''$ turns **negative** at $y\approx8.3$ ($q=0.5$) and at $y\approx7.4$ ($q=0.1$), so the
monotonicity-of-$v'$-along-the-orbit step of the proof is unavailable there. **No numerical
violation of $v'>\ln\lambda$ was found** (worst $v'-\ln\lambda=0.976$ at $q=0.5$,
$a=0.9109$, $y=10^{12}$) — because $|\ln\lambda|$ is comfortably large while $v'\to0$.
So the *conclusion* is safe; only the *stated domain of the proof* is not. Fix as in A5.

### B3. Margin scan pushed to both window ends — **the file's two "worst margins" are not the worst, and the framing is misleading**
21 bases at fractions $t$ of $(e_q,a_+(q))$, orbit heights $h\in\{0,0.05,0.25,0.5,1,2,4,8\}$,
with $\Xi$ computed as $(D-D^\ast)/v$ (no truncation):

| $q$ | $t$ | $a$ | $\lambda$ | $1-\Sigma/\Xi_\infty$ | $D/D^\ast$ | $\min D$ |
|---|---|---|---|---|---|---|
| 1 | 0.999 | 1.444223 | 0.95964 | **0.0502** | 1.151 | 1.175 |
| 1 | 0.9999 | 1.444623 | 0.98712 | **0.0161** | 1.167 | 1.174 |
| 1 | 0.99999 | 1.444663 | 0.99592 | **0.00511** | 1.172 | 1.174 |
| 0.5 | 0.99999 | 1.192128 | 0.99787 | **0.0163** | 1.116 | 1.117 |
| 0.5 | $10^{-6}$ | 0.5671439 | $6.3\times10^{-7}$ | 1.0 | **0.0606** | 0.8657 |
| 0.9 | $10^{-6}$ | 0.9043961 | $4.8\times10^{-7}$ | 1.0 | **0.0657** | 0.9561 |
| 0.1 | $10^{-6}$ | 0.1865582 | $8.5\times10^{-7}$ | 1.0 | **0.0645** | 0.9022 |

Two conclusions, both against the file:
1. **The reported worst margins $0.191$ / $0.177$ are artefacts of the sampling range.**
   Continuing to the ends gives $0.0051$ (upper) and $0.0606$ (lower), still falling.
   §5.1's "*Neither approaches $0$ in the sampled range*" is true only of that range.
   In fact both **provably** tend to $0$: on the upper half
   $\Xi_\infty=\frac{Q''(s^*)(1-\lambda+\ln\lambda)}{\lambda(1-\lambda)^2\ln\lambda}
   \sim\frac{Q''(s^*)}{2(1-\lambda)}\to\infty$ as $\lambda\uparrow1$ (use
   $1-\lambda+\ln\lambda=-\tfrac12(1-\lambda)^2+O((1-\lambda)^3)$), while $D-D^\ast=v\Xi$
   stays $O(1)$; measured, $1-\Sigma/\Xi_\infty=(1.25\pm0.01)(1-\lambda)$ at $q=1$ — exactly
   linear. On the lower half $D^\ast=\frac{-\ln\lambda}{1-\lambda}\to\infty$ as
   $a\downarrow e_q$ while $\min D$ tends to a **positive constant**, so
   $D/D^\ast\sim\min D/|\ln\lambda|\to0$ logarithmically. The file's
   "*the ratio $D(s_0)/D^\ast$ falls towards $\approx0.15$*" is therefore **wrong**: it falls
   to $0$, just very slowly (already $0.061$ at $t=10^{-6}$).
2. **But (O1) itself is in no danger at either end.** $\min D$ over the whole extended scan is
   $\approx0.866$ ($q=0.5$, $a\downarrow e_q$) and $\approx1.117$ at the parabolic end;
   $D\ge D^\ast$ holds throughout the upper half with $D/D^\ast\to1.11$–$1.17$ (increasing
   toward $a_+$). So the two "margins" go to zero for *normalisation* reasons only. The
   file's §5.1 gloss — "*These two ends of the window are where a proof of (M)/(M$^-$) would
   have to be sharpest*" — inverts the picture: in the invariant quantity $D$ the ends are
   the **most comfortable** part of the window, and $D$, not $\Xi/\Xi_\infty$ or $D/D^\ast$,
   is what a proof should target.

### B4. The harness truncates $\Sigma$ at 45 terms — not enough near $a_+(q)$, and the bias is one-signed
Terms of $\Sigma$ decay like $\lambda^k$, so `N=45` leaves a relative tail $\sim\lambda^{45}$.
Measured at $q=0.5$, $a=1.12964$ ($\lambda=0.7375$): $\Sigma_{45}$ vs $\Sigma_{400}$ differ by
$2.9\times10^{-8}$ in $D$; at $q=1$, $a=1.4002$ ($\lambda=0.6356$), $3.2\times10^{-9}$.
At $\lambda=0.93$ the tail is $\sim3\%$ of $\Sigma$. Since $\varepsilon\ge0$ and $v>0$ on the
upper half, **every dropped term is positive**, so truncation *under*-estimates $\Sigma$ and
*over*-states the margin $1-\Sigma/\Xi_\infty$. The §5.1 table's largest-$\lambda$ rows
($0.9267$, $0.8885$, $0.8758$) are therefore optimistic by $\sim1$–$3\%$ relative.
**FIX:** make `N` adaptive, e.g. $N=\lceil (\text{dps}+5)\ln 10/(-\ln\lambda)\rceil$, or
compute $\Xi$ as $(D-D^\ast)/v$ and use $\Sigma$ only as the independent check.

### B5. Confirmations (no break found)
* Lemma 3.1: $|D(s^*)/D^\ast-1|\le4\times10^{-19}$; $|v''(s^*)-Q''(s^*)D^\ast/\lambda|\le3\times10^{-30}$;
  $D'(s^*)$ matches the closed form to $1.7\times10^{-13}$ (limited by the $10^{-6}$ second
  difference), and $D'(s^*)<0$ in all 6 cases. **HOLDS.**
* Prop. 2.8 third box, in the $s$-coordinate: relative error $4\times10^{-17}$–$6\times10^{-14}$
  at 15 $(q,a,h)$ — an order of magnitude better than the file's $3.76\times10^{-7}$
  (which is limited by differentiating $\alpha_a$ in $a$ in the $y$-coordinate). **HOLDS.**
* $\varepsilon\ge0$ on the upper-half orbit: $\min\varepsilon>0$ at all 30 $(q,a)$ of the
  extended scan, down to $2.5\times10^{-26}$ (double zero at $s^*$). No counterexample; still
  **[OPEN]**, correctly labelled (B3 of the file).
* $Q''>0$ on $\mathcal O_+$, $Q=\exp$ at $q=1$, $H_\tau=Q+\tau$: exact, reconfirmed.

## Part C — literature (§6.2) — **HOLDS WITH FIX**; one citation is misattributed

Spot-checked by web search (Aug 2026).

* **Paulsen–Cowgill, Adv. Comput. Math. 43 (2017) 1261–1282 — MISCITED.** The file lists it
  among works located "*for $1<b<e^{1/e}$*". The paper's own scope is
  **$b>e^{1/e}$** (real bases *outside* the Shell–Thron region): it compares candidate
  solutions of $F(z+1)=b^{F(z)}$, $F(0)=1$, to Kneser's solution and finds conditions forcing
  uniqueness, answering a Trappmann–Kouznetsov conjecture, plus a $10^{-50}$-accurate
  numerical method. It is therefore evidence about the **wrong side** of $e^{1/e}$ for this
  file's window. **FIX:** move it out of the "$1<b<e^{1/e}$" list, or say explicitly that it
  covers the complementary regime.
* **Paulsen, *Tetration for complex bases*, Adv. Comput. Math. (2019) — partially supports the
  claim.** It extends the 2017 uniqueness conditions to complex $b$ by analytically continuing
  Kneser's solution in $b$, and does treat bases inside the Shell–Thron region (with separate
  iteration methods inside and outside). But note the abstract's proviso "*when $b$ is not on
  the boundary of the Shell–Thron region*": the boundary is **excluded**, not crossed. The
  file's "*including across the Shell–Thron boundary*" is an over-claim on the located
  evidence. Also, what these papers establish is analyticity **in $z$** plus continuation
  **in $b$**; the file's phrasing "*continuous (indeed holomorphic) dependence of the
  tetrational on the base $b$*" is stronger than what the abstracts state and should be
  softened or pinned to a specific theorem number.
* **The negative claim is the important one and it is honest.** "*I did not locate a
  statement, let alone a proof, of strict monotonicity in the base at fixed non-integer real
  height*" — my own searches agree; nothing in the located material asserts it. The file's
  explicit framing ("*That is a statement about two searches, not a proof of absence*") is
  exactly the right register. **HOLDS.**
* Walker 1991, Hooshmand 2006, Trappmann–Kouznetsov 2009/2010/2011, Szekeres 1958,
  Kuczma–Choczewski–Ger 1990 are cited only for what they are standardly cited for
  (uniqueness criteria / regular iteration / parameter dependence) and no specific claim is
  attached to them that I can falsify. **HOLDS** (not independently re-verified).

## Part D — labels, and the "route (2)" verdict

* **[PROVED] labels** are honest with the two exceptions in A5 (Thm. 2.6's lower-half domain)
  and A7 (Prop. 2.8(1)'s "equivalence"). Everything else labelled [PROVED] I re-derived and it
  is proved.
* **[NUMERICAL] / [OPEN]** labels are honest: (M), (M$^-$), $\varepsilon\ge0$, $\epsilon_q$'s
  size, and the literature question are all correctly *not* claimed as proved. The file's
  own headline "**Verdict of this file: (O1) is not closed**" is accurate and is the single
  most important thing it gets right.
* **"Route (2) runs the wrong way" — the claim is correct but is only in the card comment,
  not in the file.** It follows from this file's own results: running (2.1) backwards gives
  $D(s)=\bigl[D(H(s))+v'(H(s))\bigr]/Q'(s)$, and by Thm. 2.6 $v'(H(s))<\ln\lambda<0$, so
  $D(H(s))>0$ yields only $D(s)>v'(H(s))/Q'(s)<0$ — no information. **FIX:** add this
  one-line justification to §2.2; as written the file never says why route (2) fails, and
  Cor. 2.7 (which runs *forward*) is easily misread as the answer to it.
* One notational hazard worth fixing: $D$ means $\partial_aV_a$ in §0 and $\partial_\tau v_\tau$
  from Lemma 2.4 on; $R$ means $\partial_aT_q(a,h)$ in §1/§5.1 and $\partial_\tau\sigma(h)$ in
  Prop. 2.8. Sign-equivalent in both cases (Lemma 2.4), never wrong, but a reader checking
  Lemma 3.1 against `super_root_path.md` Prop. 2.7 will find they differ by
  $L\Phi_q(a)/\Phi_q(L)$ — which is $1$ only because of the fixed-point equation.

---

## Must-fix list (ordered by severity)

1. **[BROKEN] Prop. 2.8(1), lines ~176–182.** The asserted *equivalence* of (A) with
   "$h\mapsto A(\sigma(h))$ strictly decreasing" is false and contradicts §1 item 3
   (`super_root_path.md` Prop. 2.6: "the converse fails"). The boxed identity gives only
   (A) $\iff A(\sigma(h))<A(s_0)\ \forall h>0$. Replace the sentence; drop the parenthetical
   "*Not merely sufficient — this is an equivalence, unlike the $D>0$ criterion …*", which is
   backwards. Items (2) and (3) and all three boxes are unaffected. **This is the only claim
   in the file that is wrong as stated rather than over-scoped.**
2. **[OVER-SCOPED] Thm. 2.6, lower-half clause, lines ~135–137** (and "on the basin" in
   Thm. 2.5, line ~114). Restrict to $\mathcal O_+=[L,1]$ (or to $\{Q''>0\}$, i.e.
   $\ln y<2+\frac q{(1-q)y}$). For $a\le1$ the basin is all of $X$ and $Q''<0$ for
   $y\gtrsim e^{2}$ (measured: sign change at $y\approx8.3$ for $q=0.5$), so the proof does
   not reach where the statement claims. No counterexample to the conclusion was found (B2).
3. **[MISLEADING NUMERICS] §5.1 and §7 "Numerical, not proved", lines ~350–356, ~437–441.**
   (a) The worst margins are not $0.191$/$0.177$; extending the scan to $t=10^{-6}$ and
   $t=1-10^{-5}$ gives $0.0051$ (upper) and $0.0606$ (lower). (b) Both margins **provably
   tend to $0$** at the respective window ends — $\Xi_\infty\sim Q''(s^*)/(2(1-\lambda))$ and
   $D^\ast=-\ln\lambda/(1-\lambda)$ both diverge — so "*Neither approaches $0$*" and
   "*falls towards $\approx0.15$*" must go. (c) The correct reading is the opposite of the
   file's: $\min D\approx0.87$–$1.17$ *uniformly* out to both ends, so the ends are the
   comfortable part of the window in the invariant quantity. Report $\min D$ (and
   $D-D^\ast$) as the headline, keep $1-\Sigma/\Xi_\infty$ only as a check on (M).
4. **[TEST BUG] `tests/test_base_monotonicity.py`, `Sigma(..., N=45)`.** Fixed 45-term
   truncation with one-signed dropped terms: biases every §5.1 upper-half margin upward,
   by $\sim1$–$3\%$ relative at $\lambda\ge0.88$, and is the real cause of group 5's
   $2\times10^{-8}$. Make `N` depend on $\lambda$ and dps, or compute $\Xi=(D-D^\ast)/v$.
5. **[WRONG ATTRIBUTION OF ERROR] §2.2 parenthetical and group 5 note.** "*the loss being the
   $O(10^{-8})$ finite difference used for $D$*" is false — the central difference is stable
   to 12 digits across $h=10^{-6},10^{-8},10^{-10}$. With $\Sigma$ resummed and dps $=45$,
   Thm. 3.3 verifies to $3\times10^{-19}$ and (2.1)/(2.2) to $10^{-30}$/$10^{-44}$. The file
   is selling its own numerics short by eleven digits.
6. **[MISCITATION] §6.2.** Paulsen–Cowgill 2017 is about $b>e^{1/e}$, not $1<b<e^{1/e}$;
   Paulsen 2019's Shell–Thron statement excludes the boundary. Soften
   "*holomorphic dependence … including across the Shell–Thron boundary*".
7. **[MINOR]** (i) Define $\Sigma(s^*):=0$ so that (M) is well posed at the endpoint $s=s^*$
   (currently $0/0$). (ii) Flag the $D$ / $R$ symbol overload (Lemma 2.4 vs §0, Prop. 2.8 vs
   §1). (iii) Add the one-line reason route (2) fails (Part D). (iv) Note in Thm. 4.1 that
   $\epsilon_q$ is not uniform in $q$ and degenerates as $q\uparrow1$, and that $a=1$ is an
   *ordinary hyperbolic* base ($\lambda=1-q$) whose *orbit* — not whose dynamics — degenerates.

## Verdict: what is citable as PROVED

**Citable as PROVED, unchanged:**
Prop. 2.2, Lemma 2.3, Lemma 2.4, **Thm. 2.5**, Cor. 2.7, the three boxed identities of
Prop. 2.8 and its items (2)–(3), **Lemma 3.1**, Def. 3.2, **Thm. 3.3**, **Thm. 4.1**,
Thm. 4.2. Each was re-derived independently here and each survived; Thm. 3.3 and Lemma 3.1
additionally survive a $10^{-17}$–$10^{-19}$ numerical audit, and Thm. 3.3's internal
consistency with `super_root_path.md` Prop. 2.7 (via $\Phi_q(L)=L\Phi_q(a)$) is a genuine
cross-check that the file does not make and that passes.

* **Thm. 2.6** — citable as PROVED **on the upper half $1<a<a_+(q)$ exactly as stated**
  (the domain $\{s<s^*\}$ is automatically inside $\{Q''>0\}$ because $L<e$). The lower-half
  sentence must be restricted to $\mathcal O_+$ before it is cited. With that restriction it
  is proved; as printed it is not.
* **Thm. 3.3** — PROVED, and the strongest thing in the file. Cite freely.
* **Thm. 4.1** — PROVED, and its "for all real $h>0$" is fully justified (the orbit is
  compact and contains its limit point; no uniformity issue exists). Cite, but do not let it
  carry more weight than it has: $\epsilon_q$ is non-effective and $\to0$ as $q\uparrow1$.
* **Prop. 2.8(1)** — **not citable as stated** (must-fix 1). The corrected version
  ($A\circ\sigma$ stays below $A(s_0)$) is citable and is a real equivalence.

**Not proved, correctly labelled:** (M), (M$^-$), $\varepsilon\ge0$, effectivity of
$\epsilon_q$, and the literature question (B4). The file's own verdict — **(O1) is not
closed** — stands, and after this pass it stands for exactly the reason the file gives:
everything reduces to a single scalar inequality whose truth is numerically robust
($\min D\approx0.87$ over an extended scan) but for which no bound on $\Sigma$ exists.

**Net assessment.** One broken claim (Prop. 2.8(1)), one over-scoped domain (Thm. 2.6 lower
half), one misleading numerical narrative (§5.1's margins), one miscitation, one test-harness
truncation bug. The mathematical core — the translation coordinate, the one-term transport,
$v'<\ln\lambda$, and the renormalised representation — is **correct and stronger than the
file claims for it**.
