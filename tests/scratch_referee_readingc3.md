# Referee round 3 — `theorems/reading_c_round2.md`

Setting recap (verified against the file): $u=1-z$, $f(u)=u-u^2/2$, $\omega=2/u$,
$F(\omega)=\omega+1+\frac1{\omega-1}$, $\alpha=\frac2u+\ln u+h$,
$R=D-g_0D_1-(2g_1-g_0)D_2$, $\mathcal B_R(u)=R(-1+u)=O(u^2)$,
$\mathcal D_R(u)=R(1-u)$, $\mathcal D_R\circ f-\mathcal D_R=\mathcal B_R$.

## Item 1 — Q1 / S1.2 (uniform petal bound)

**Orbit estimate.** $\Re F(\omega)=\Re\omega+1+\Re\frac1{\omega-1}$ and
$\Re\frac1{\omega-1}>0$ whenever $\Re\omega>1$. So on $P_\theta=\{\Re\omega>\theta\}$,
$\theta\ge2$, the forward orbit satisfies $\Re\omega_n>\theta+n$ **strictly**, and
$|\omega_n|\ge\Re\omega_n$. Hence $|u_n|=2/|\omega_n|\le 2/(\theta+n)$ and
$\sum_{n\ge0}|u_n|^2\le4\sum_{n\ge0}(\theta+n)^{-2}\le4(\theta^{-2}+\theta^{-1})$.
The stated bound $|\mathcal D_{\rm att}|\le 4C_R(\theta^{-2}+\theta^{-1})$ is **CORRECT**,
and the hypothesis $\theta\ge\max(2/r,2)$ is exactly what is needed so that
$|u_0|=2/|\omega_0|<r$ (then $|u_n|\le|u_0|<r$ automatically). Also
$P_\theta=\{|z-(1-1/\theta)|<1/\theta\}\subset\mathbb D$ for $\theta>1$: a disc
internally tangent at $z=1$, so $R$ really is defined on all of $P_\theta$. **CONFIRMED.**

**The "sharper" bound $4C_R(\frac{\pi}{2|\Im\omega_0|}+\frac1{|\omega_0|^2})$ is
NOT proved as stated (gap, minor).** Forward, $\Im\omega_{n+1}=\Im\omega_n(1-|\omega_n-1|^{-2})$,
so $|\Im\omega_n|$ **decreases**; one needs the drift lower bound
$|\Im\omega_n|\ge cM$ with $c=\prod_{k\ge0}(1-|\omega_k-1|^{-2})$. For $\theta\ge12$
the telescoping product $\prod_{m\ge11}\frac{(m-1)(m+1)}{m^2}=\tfrac{10}{11}$ gives
$c\ge0.909$, so the true bound is $4C_R(\frac{\pi}{2c|\Im\omega_0|}+\dots)$. The
constant $\pi/2$ (and S4.4's $2\pi C_R/|\Im\omega|$) needs this factor.
Worse, S4.4's stated *reason* — "all orbit points have $|u_n|\le2/|\Im\omega|$" —
is **false as written** (the inequality goes the other way, $|\Im\omega_n|\le|\Im\omega_0|$);
the correct route is $|\omega_n|^2\ge(\theta+n)^2+c^2M^2$ and
$\sum_n[(\theta+n)^2+c^2M^2]^{-1}\le\frac{\pi}{2cM}+O(M^{-2})$. Conclusion salvageable,
proof text must be fixed.

**Does it supersede L5.3/P11?** Partly, and the file's own wording is honest
("for $\mathcal D_{\rm att}=R-L$"). S1.2 bounds $\mathcal D_{\rm att}$, **not** $R$;
$R=\mathcal D_{\rm att}+\Lambda\circ\alpha$ and $\Lambda\circ\alpha$ is precisely the
term L5.3 could not control (its $\max_{K_{\theta,M}}|R|$). L5.3's actual conclusion
($R$ bounded on $\{|\Im\alpha|\le M\}$-sub-petals) **is** recovered, because
$\Lambda\in\mathcal O(\mathbb C^*)$ is bounded on the annulus $e^{-2\pi M}\le|q|\le e^{2\pi M}$ —
but that step imports L5.5, it is not part of S1.2. So "supersedes L5.3/P11" is
defensible but should read "supersedes L5.3/P11 *once combined with L5.5*".
Backward iteration, the Im-drift lemma and the $\zeta^{-1}$ branch are genuinely
eliminated. **CONFIRMED with a wording fix.**

**Scope slip (minor).** S1.2 defines $\mathcal D_{\rm att}$ only on $P_\theta$, but
S2.1/S2.2 use it on $V^\pm$ and on all of $P_{\rm att}$ (including $|z|>1$, where $R$
does not exist). This is fine — the orbit sum needs only the germ $\mathcal B_R$ and
forward convergence, which hold on the whole attracting petal $P_{\rm att}$ — but the
file should define $\mathcal D_{\rm att}$ on $P_{\rm att}$ and note $P_\theta\subset P_{\rm att}$.

## Item 2 — the split $R(1-u)=\mathcal D_{\rm att}+\Lambda\circ\alpha$ (S1.3–S1.4)

**CONFIRMED.** It is not a new theorem, it is L5.5 rewritten, and the rewriting is
correct: $\zeta^{\,n}(1-u)=1-f^{\,n}(u)$, hence $-\zeta^{\,n}(z)=-1+f^{\,n}(u)$ and
$R(-\zeta^{\,n}z)=\mathcal B_R(f^{\,n}u)$, so L5.5's
$L=R+\sum_{n\ge0}R\circ(-\zeta^{\,n})$ reads $L(1-u)=\mathcal D_R(u)-\mathcal D_{\rm att}(u)$.
The "difference is $f$-invariant hence a function of $\alpha$" worry does **not** arise
here: $L$ is manufactured $\zeta$-invariant on $\mathbb D$ by construction. The step that
does need $\alpha$ injective mod $\mathbb Z$ is $L|_{P_\theta}=\Lambda\circ\alpha$;
$\alpha$ is injective on $P_\theta$ for $\theta$ large ($d\alpha/d\omega=1-\omega^{-1}+O(\omega^{-2})$,
and the $\ln$ term is $\theta^{-1}$-Lipschitz there), and $\alpha(P_\theta)\supseteq\{\Re\alpha>A\}$
is classical. Since $\{\Re\alpha>A\}$ surjects onto $\mathbb C^*$ under $q=e^{2\pi i\alpha}$
and $\Lambda$ is $1$-periodic, $\Lambda\in\mathcal O(\mathbb C^*)$. ✓

**(C0) $\iff\Lambda$ bounded $\iff\Lambda\equiv$const: CONFIRMED.** Bounded holomorphic on
$\mathbb C^*$ ⟹ both punctures removable ⟹ bounded entire ⟹ constant. The reverse is
immediate from S1.2. Note also that round 1's (C0) ("$R$ bounded on the *shallow* part
of the petal") is equivalent, since the shallow region already sweeps $|q|\to0$ and
$|q|\to\infty$ with $\Re\alpha$ covering full periods. ✓

## Item 3 — Q2 / S2.1–S2.2, S3.1 (the obstruction $\mathcal S$)

All the mechanics check out:
* $\mathcal D_{\rm rep}\circ f-\mathcal D_{\rm rep}=\mathcal B$ and
  $\mathcal D_{\rm att}\circ f-\mathcal D_{\rm att}=\mathcal B$ telescope correctly;
  their difference is exactly $-\sum_{n\in\mathbb Z}\mathcal B(f^{\,n}u)$, with the stated
  sign. ✓ $f$-invariance of $\Phi^\pm$ is immediate (both solve the same equation). ✓
* Backward convergence: numerically $f^{-50}(u_0)=-0.0433,-0.0366,-0.0450$ for
  $u_0=-5,-0.3,-100$, all $\approx-2/50$ — the $-2/n$ law is universal and independent of
  the starting point, so the terms are $O(n^{-2})$ on the repelling side. ✓
* $\mathcal S(\mathcal E\circ f-\mathcal E)=0$ for $\mathcal E\in u\mathbb C\{u\}$:
  bi-infinite telescoping, both endpoints $\to\mathcal E(0)=0$. ✓
* S3.1 both directions correct. ($\Leftarrow$) coboundary ⟹ $\mathcal E$ is simultaneously
  $\mathcal D_{\rm att}$ and $\mathcal D_{\rm rep}$. ($\Rightarrow$) $P_{\rm att}\cup P_{\rm rep}$
  covers a punctured disc, both pieces are bounded and $\to0$, Riemann removes the
  singularity. Convergence of $\widehat{\mathcal D}$ then follows from L5.6's triangular
  uniqueness. ✓ So **L5.6(C1)(a) is genuinely upgraded from conjecture to theorem.**
* S2.2 both directions correct.
* The unfolding $a^{+}_k=-\int_{\Im\alpha=Y}\mathcal B_R(u(\alpha))e^{-2\pi ik\alpha}d\alpha$
  is right (it is the standard periodisation/unfolding, not really Poisson summation),
  as is $e^{-2\pi ik\alpha}=u^{-2\pi ik}e^{-4\pi ik/u}e^{-2\pi ikh}$. ✓

**FLAW 3a (load-bearing).** $\Lambda^\pm$ extends across $q=0$ **with value $0$** — hence
$\Phi^\pm=O(e^{-2\pi|\Im\alpha|})$ and the Fourier series starting at $k=1$ — is deduced
"from the S1.2/S1.5 bounds". But S1.2's *proved* bound is a constant,
$4C_R(\theta^{-2}+\theta^{-1})$; only the **unproved "sharper" bound** (item 1) gives decay.
Boundedness alone gives $\Lambda^+=\sum_{k\ge0}a^+_kq^k$ with a possibly non-zero $a^+_0$.
So Q6's exponential-smallness claim rests on a bound whose proof is missing. Fixable
(the drift constant $c\ge10/11$ argument), but it must be supplied.

**FLAW 3b (a claim that is simply wrong).** S1.5/S2.1 say "Assume (RC)" and the summary
says the ray "is what makes $\mathcal S(\mathcal B_R)$ *defined*". **It is not.**
$\mathcal B_R$ is holomorphic on the disc $\{|u|<r\}$ by analyticity at $z=-1$ alone, and
$P_{\rm rep}=\{|u|<r,\,|\arg(-u)|<\pi-\delta\}\subset\{|u|<r\}$. So
$\mathcal D_{\rm rep}$, $\Phi^\pm$, $\Lambda^\pm$ and $\mathcal S(\mathcal B_R)$ are **all
defined from the germ at $z=-1$ alone**, with no ray hypothesis whatsoever. The ray is
used in exactly one place in the whole file: the "More than the petal" extension to
$(1,\infty)$ (S1.5 / Q4). This materially deflates claim (iii) of the Honest Final
Statement.

**Minor 3c.** $V^{+}$ is defined as the component with $\Im u>0$, but $\Im\alpha\approx\Im\omega=-2\Im u/|u|^2$,
so $\Im u>0$ gives $\Im\alpha\to-\infty$. The labels $V^{\pm}$ vs $\{\pm\Im\alpha>Y_0\}$
vs $\Lambda^{\pm}=\sum_{k\ge1}a_k^\pm e^{\pm2\pi ik\alpha}$ are internally inconsistent
by one sign. Cosmetic, but fix it.

**Minor 3d.** "$|\mathcal D_{\rm rep}|\le4C_R(\theta^{-2}+\theta^{-1})$ **by the mirror of S1.2**"
— there is no mirror: $f(-u)\ne-f(u)$, and on $\Re\omega<-\theta$ one gets
$\Re\omega_{-n}\le-\theta-n(1-1/\theta)$, not $-\theta-n$. The constant needs a
$(1-1/\theta)^{-1}$ factor.

## Item 4 — Q3/Q7 (S2.3): the headline negative

### Numerics: fully reproduced (independent re-implementation)

`tests/scratch_referee_readingc3.py`, `mp.dps=60`, $\omega_0=-iT$, $N=4000$ each way:

| $T$ | $|\mathcal S(u^8)|$ | ratio |
|---|---|---|
| 2 | 1.87 | — |
| 3 | 2.348e-3 | 1.256e-3 |
| 4 | 3.507e-6 | 1.493e-3 |
| 5 | 5.681e-9 | 1.620e-3 |
| 6 | 9.621e-12 | 1.693e-3 |

$e^{-2\pi}=1.8674\cdot10^{-3}$. The file's quoted values (1.87, 2.3e-3, 3.5e-6, 5.7e-9,
9.6e-12; ratios 1.26, 1.49, 1.62, 1.69 $\cdot10^{-3}$) are **exact matches**. ✓
$\mathcal S(u^2)$: partial sums are $2.0\cdot10^{-3}$ at $N=4000$ and $5.0\cdot10^{-4}$ at
$N=16000$ — a clean $8/N$, i.e. $\to0$, matching the exact identity
$\sum_{-N}^{N}u_n^2=2(u_{-N}-u_{N+1})$. ✓
$\mathcal S(u^m)$, $m=4..12$, at $T=4$: 1.383e-7, 4.085e-7, 9.828e-7, 1.997e-6, 3.507e-6,
5.420e-6, 7.474e-6, 9.301e-6, 1.054e-5, all $N$-stable to $10^{-12}$ or better. ✓
S3.2 relations verified at $N=60000$: $\mathcal S(u^3)=3.4585\cdot10^{-8}$ vs
$\frac14\mathcal S(u^4)=3.4583\cdot10^{-8}$ ✓; $\mathcal S(u^4)=1.3833\cdot10^{-7}$ vs
$\frac12\mathcal S(u^5)-\frac1{12}\mathcal S(u^6)=1.3833\cdot10^{-7}$ ✓.
Coboundary residuals: $j=3,7,11\to2.50\cdot10^{-10},1.56\cdot10^{-23},9.75\cdot10^{-37}$
against $|\mathcal S(u^{j+1})|=1.4\cdot10^{-7},3.5\cdot10^{-6},1.1\cdot10^{-5}$ ✓
(matches the file's 2.5e-10 / 1.6e-23 / 9.8e-37).

### FLAW 4a — the label "PROVED"

S2.3 is headed "**PROVED** (numerically decisive; structurally expected)". It is not
proved; $\mathcal S(u^m)\ne0$ is a numerical statement (Q7's table row says "numerics",
so the file contradicts itself). Non-triviality of the Écalle–Voronin class of
$v\mapsto v+v^2$ does **not** formally imply $\mathcal S\ne0$ on the *linear*
cohomological equation — different object. **Relabel NUMERICAL.**

### The referee's repair: it can be made a genuine theorem, cheaply

Take the Fatou cocycle itself. With $\alpha=\frac2u+\ln u+h$ and $\alpha\circ f=\alpha+1$,
$$h\circ f-h=\mathcal B_0(u):=1-\frac1{1-u/2}-\ln\Bigl(1-\frac u2\Bigr)=-\frac{u^2}8-\frac{u^3}{12}-\frac{3u^4}{64}-\cdots$$
$\mathcal B_0$ is elementary, $=O(u^2)$, **holomorphic on $\mathbb C\setminus[2,\infty)$** —
hence on a full neighbourhood of $\{0\}\cup(-\infty,0]$ — and real on the ray. And
$$\mathcal S(\mathcal B_0)=0\iff h\ \text{converges}\iff f\ \text{is analytically conjugate to its formal normal form},$$
which is **false** for a simple parabolic germ with non-trivial Écalle–Voronin class, i.e.
for $v\mapsto v+v^2$ (classical: Écalle, Voronin, Ilyashenko). So $\mathcal S(\mathcal B_0)\ne0$
is a *theorem*. Verified numerically (exact-coboundary acceleration, $K=12$, $N$-stable):
$|\mathcal S(\mathcal B_0)|=2.000\cdot10^{-5},\ 2.987\cdot10^{-8},\ 4.839\cdot10^{-11},\ 8.194\cdot10^{-14}$
at $T=3,4,5,6$, ratios $1.49,1.62,1.69\cdot10^{-3}\to e^{-2\pi}$. This single example
replaces the entire numerical table for the purpose of Q7, and makes S2.3 PROVED.
(Caution: the naive $N=4000$ sum for $\mathcal B_0$ returns $2.5\cdot10^{-4}$ — pure
truncation tail. The file's monomial numerics are safe only because $m\ge8$; anyone
redoing this must subtract an exact coboundary first.)

### FLAW 4b — the interpretive overclaim (the important one)

Is $u^m$ (or $\mathcal B_0$, or any finite combination) realisable as $\mathcal B_R$ for an
$R$ solving $(E)$ on $\mathbb D$? **Provably not — and the file's own round-1 P13 says so.**
$\mathcal B_R(u)=R(-1+u)$ is the germ of $R$ at $z=-1$. If that germ continues to an
**entire** function, then $R$ continues to an entire function, $R(z)+R(-z)-R(\zeta z)$ is
entire and vanishes on $\mathbb D$, hence vanishes identically, so $R$ is an entire
solution of $(E)$, so $R\equiv0$ by **P13** (`reading_c.md` L5.6(C2)(i)), so
$\mathcal B\equiv0$. Directly: $\mathcal B=u^m$ forces $R(z)=(1+z)^m$, and
$R(z)+R(-z)-R(\zeta z)=(1+z)^m+(1-z)^m-\bigl(\frac{3+z^2}2\bigr)^m$ is $-0.215+0.049i$,
$-1.191+0.261i$, $-2.699+0.534i$, $-24.86-0.443i$ at $z=0.31+0.17i$ for $m=2,3,4,8$ —
never $0$ (degree $m$ vs degree $2m$).
**So the entire cocycles exhibited in Q7 are exactly the ones P13 rules out.**

Consequently the *proved* statement is the weak one:
> the ray hypothesis, read as a condition on the cocycle **alone**, does not force
> $\mathcal S(\mathcal B)=0$; i.e. $\mathcal S$ does not vanish identically on the class
> $\{\mathcal B=O(u^2)$ holomorphic near $\{0\}\cup(-\infty,0]\}$.

and **not** the headline "the ray half of (RC) cannot imply (C1)". The body of S2.3
actually says the right thing ("cannot **by itself** imply (C1)… Any proof of (C1) must
use the extra fact that $\mathcal B_R$ is not free"), and S3.6 honestly flags the image as
open. But **Q7's summary row** — "Hence **the ray hypothesis — even $\mathcal B$ entire —
does not imply (C1)**" — and the S2.3 heading "does the ray force $\mathcal S(\mathcal B)=0$?
**NO**" are stated as if quantified over actual solutions. They must be requantified.

## Item 5 — Q4 / S1.5 (repelling solution along the whole ray)

**CONFIRMED (with a wording fix).** $f^{-1}(u)=1-\sqrt{1-2u}$ on $u<0$ gives
$f^{-1}(u)\in(u,0)$ (since $f(u)<u$ for $u<0$: the negative axis is repelling), so the
backward orbit is monotone, stays in $(u_*,0)$ and $\to0^-$; numerically
$f^{-50}(u_0)\approx-2/50$ from $u_0=-0.3,-5,-100$ alike. Terms are $O(n^{-2})$ once the
orbit enters $|u|<r$, and only finitely many terms lie outside, where $\mathcal B_R$ is
bounded by (RC). So the series converges near every point of $(-\infty,0)$, and by
compactness on a complex neighbourhood of each compact sub-segment. ✓
$\widetilde R(\zeta z)-\widetilde R(z)=R(-z)$ for $z>1$ is exactly
$\mathcal D_{\rm rep}\circ f-\mathcal D_{\rm rep}=\mathcal B_R$ under $\zeta(1-u)=1-f(u)$,
and here $R(-z)$ with $-z<-1$ genuinely means the ray continuation. **This is the one
place in the file where the ray hypothesis is really used, and it is used correctly.**
No conflict with part1 Lemma 2 / §4(3): part1 says $\zeta$-iteration does not *determine*
$D$ on $(1,\infty)$, round 2 exhibits a *normalised* solution of the same difference
equation there. Consistent with the fundamental-interval criterion: $\widetilde R$ is
holomorphic near an interval $(\alpha,\beta)$ with $\beta>\zeta(\alpha)$, so Lemma 2(3)–(4)
propagates it along all of $(1,\infty)$ — same conclusion, different construction.

**Wording flaw.** "a canonical extension of $R$ to $z\in(1,\infty)$" over-sells it.
$\widetilde R$ is not an analytic continuation of $R$: $R(1-u)=\mathcal D_{\rm att}+\Lambda\circ\alpha$
need not even have a limit as $u\to0^+$ (if $\Lambda$ is non-constant, $\Lambda(q)$
oscillates on $|q|=1$). $\widetilde R$ is canonically *associated* to $R$ (via
$\mathcal B_R$), and coincides with a continuation of $R$ only if (C0) holds. Say that.

## Item 6 — S3.5, S4.2, S4.4

**S3.5: CONFIRMED.** $\zeta(\mathbb D)\subset D(\frac12,\frac12)$ ✓;
$\partial D(\frac12,\frac12)\cap\partial\mathbb D=\{1\}$ ✓ (from $|w|^2=\Re w$ and $|w|=1$).
$\zeta(e^{i\theta})=\frac{1+e^{2i\theta}}2=e^{i\theta}\cos\theta$ — verified to 60 digits —
so $|\zeta(e^{i\theta})|=|\cos\theta|<1$ except at $\theta=0,\pi$, both mapping to $w=1$.
Hence ${\rm even}(R)=\frac12R\circ\zeta$ is holomorphic in a neighbourhood of
$\partial\mathbb D\setminus\{\pm1\}$. ✓ Genuinely new and clean.

**S4.4's dictionary: CONFIRMED.** $\zeta(\partial\mathbb D)=\{|w-\frac12|=\frac12\}$ (a
double cover) $=\{\Re\frac2{1-w}=2\}$: from $|w|^2-\Re w=\frac{2(2-\Re\omega)}{|\omega|^2}$. ✓

**S4.2 (tempered growth $\Rightarrow$ (C0)): CONFIRMED, and it is the best thing in the file.**
Every step checks: $1-|z|\ge\frac{1-|z|^2}2=\frac{2(\Re\omega-1)}{|\omega|^2}=\frac{2(\theta-1)}{\theta^2+M^2}$
so $|R|=O(M^{2N})$; $\Im\alpha=M-\arg\omega+O(1)=M+O(1)$ with $|\arg\omega|<\frac\pi2$;
$\Re\alpha$ advances by $\approx1$ as $\Re\omega$ runs over $[\theta,\theta+1]$;
$\max_{|q|=\varrho}|\Lambda|=O((\log\frac1\varrho)^{2N})$; Cauchy on the Laurent
coefficients kills $a_n$, $n\ge1$, as $\varrho\to\infty$ and $a_n$, $n\le-1$, as
$\varrho\to0$. ✓ (Nit: $|q|$ is only constant up to $e^{\pm c}$ along that arc, so one
gets an annulus rather than a circle — harmless.)
S4.3's borderline remark is correct in spirit: $\Lambda(q)=q^k$ gives $|L|=e^{2\pi k|\Im\alpha|}\approx e^{4\pi k/|1-z|}$,
the singular-inner-function scale, where Phragmén–Lindelöf at a boundary point fails. ✓

**S4.4's equivalence "(C0) $\iff$ ${\rm even}(R)$ bounded on $\partial\mathbb D$": CONFIRMED
modulo FLAW 1.** The argument needs $|\mathcal D_{\rm att}|\to0$ on the line $\Re\omega=2$,
i.e. the unproved sharper bound, and the stated justification ("all orbit points have
$|u_n|\le2/|\Im\omega|$") is **false** — $|\Im\omega_n|$ decreases forward. Repairable
exactly as in item 1. Note also $\theta=2$ violates the standing $\theta\ge\max(2/r,2)$
for the $C_R|u|^2$ bound near $w=0$ ($|u_0|=1>r$); boundedness there is free by
compactness ($\zeta(\partial\mathbb D)\setminus\{1\}\Subset\mathbb D$), but the file should
say so rather than quote the constant.

## Item 7 — Tests

`./.venv/bin/python tests/test_reading_c_round2.py`: **9/9 PASS**
(`test_D_att_uniformly_bounded_on_petal`, `test_S_is_f_invariant`,
`test_S_kills_analytic_coboundaries`, `test_S_of_higher_monomials_is_nonzero`,
`test_S_of_u_squared_vanishes_exactly`, `test_S_scales_like_exp_minus_two_pi_per_unit_height`,
`test_conjugate_to_v_plus_v_squared`, `test_exact_normal_form_and_dictionary`,
`test_monomial_relation_S3_2`). All the numbers they encode are independently
reproduced above.
**Conjugacy $u=-2v$: CONFIRMED.** $f(-2v)=-2v-2v^2=-2(v+v^2)$ exactly, and
$P(\frac12+v)=\frac12+v+v^2$ for $P(z)=z^2+\frac14$. ✓
Two test-quality nits: `test_monomial_relation_S3_2`'s docstring describes the
$\mathcal S(u^3)=\frac14\mathcal S(u^4)$ relation but the body tests $j=8$ instead — the
docstring should be fixed or the $j=3$ case added (it holds: $3.4585$e-8 vs $3.4583$e-8).
`test_S_of_higher_monomials_is_nonzero` asserts $>10^{-7}$ while the $m=8$ value at
$T=-4i$ is $3.5\cdot10^{-6}$; fine, but the margin over the $N$-truncation floor
($\sim10^{-24}$) deserves an explicit assertion.

## Item 8 — consistency with round 1, and citations

### Round-1 bookkeeping

Correct as far as it goes: `reading_c.md` L6 now carries a Round-2 note (line 210)
recording that L5.3/P11 are superseded, that (C0)$\iff\Lambda$ const, that
(C1)$\iff$(C0)$\wedge\mathcal S=0$, and that $\mathcal S\not\equiv0$ "numerically" (that
word is right there, which makes S2.3's "PROVED" label the odd one out). Round 2's
"Still open" list — (C1a)=(C0), (C1b), (C2) unchanged — matches L6. ✓

**Three round-1 statements are now false or stale and are NOT annotated:**
1. `reading_c.md` L5.6, paragraph "**Where the ray hypothesis is used**":
   "*Any proof of (C0)/(C1) must therefore draw its strength from the ray.*"
   Round 2 S4.1 explicitly declares this **false for (C0)**. The paragraph needs an
   inline retraction, not just a footnote 40 lines below.
2. `reading_c.md` L6 "Honest final statement", last paragraph: same claim repeated
   ("any proof must extract new strength from it"), plus "*This is a resurgence question
   about the germ $u\mapsto u-\frac{u^2}2$*", which round 2's own S5 says is the wrong
   phrasing. Both need annotating.
3. `reading_c.md` L5.6 **(C1)(a)**: "their equivalence to (C1) is **conjectural, not proved
   here**". S3.1 proves (a). The round-2 note should say so explicitly (it only says
   "proves (C1) ⟺ …"). (C1)(b), the horn-map formulation, is *still* not given a precise
   meaning — S2.1–S2.2 essentially do give it one ($\Lambda^\pm$ = horn-map data), so this
   is a missed opportunity rather than an error.

### Internal tension inside round 2 (FLAW 8a)

S3.3 proves "$\Lambda$ is **not** free — it is *determined* by $\mathcal B_R$", but S4.1
concludes "(C0) cannot be obtained … from any local datum at the parabolic point or on the
ray" and the Honest Final Statement says the ray "cannot buy (C0) at all". Those are
**incompatible as stated**: since $\mathcal B_R$ determines $R$ hence $\Lambda$, no
information-theoretic obstruction exists. What S4.1 actually establishes — and Q11's table
row states correctly — is only that the *specific route* ("$\mathcal D_{\rm rep}$ bounded
$+\ \Phi^\pm$ periodic and small") re-derives nothing beyond S1.2. Downgrade S4.1's
generalisation from "REFUTED / proved" to a heuristic.

### Citations (verified by fetching the arXiv records)

* **arXiv:1307.8093** exists and matches: *The resurgent character of the Fatou
  coordinates of a simple parabolic germ*, **A. Dudko and D. Sauzin**, C. R. Math. Acad.
  Sci. Paris **352** (2014) 255–261. ✓ title, ✓ ID, ✓ journal.
  **Attribution error: the file credits "D. Sauzin" alone — A. Dudko is omitted.**
* **arXiv:1307.8095** exists and matches: *On the resurgent approach to Écalle–Voronin's
  invariants*, **A. Dudko and D. Sauzin**. ✓ title, ✓ ID.
  **Two errors:** (i) same missing co-author; (ii) the arXiv record shows **no journal
  reference**, whereas the file assigns it "C. R. Acad. Sci. Paris 352 (2014)" — which is
  in fact the journal reference of 1307.8093. Fix or drop.
* **Scope of use.** 1307.8093 is about the Fatou coordinate — i.e. exactly the single
  cocycle $\mathcal B_0$ of item 4 — not about the cohomological equation
  $\mathcal E\circ f-\mathcal E=\mathcal B$ for arbitrary analytic $\mathcal B$. S5's bullet
  ("*for a simple parabolic germ the cohomological equation has a unique formal solution
  which is $2\pi i\mathbb Z$-resurgent and $1$-summable*") states more than the cited
  paper. The generalisation is standard, but say "cf." or cite a resurgence text for the
  general cocycle.
  1307.8095 gives a *method* for computing Écalle–Voronin invariants; it does not itself
  certify that the class of $v\mapsto v+v^2$ is non-trivial (that is classical
  Écalle/Voronin/Ilyashenko). Minor.
* **Milnor, *Dynamics in One Complex Variable*, 3rd ed., §10** — §10 is the Leau–Fatou
  flower / parabolic fixed points. ✓ Correct for S1.1.
* **Shishikura, *Bifurcation of parabolic fixed points*** — correct title (in *The
  Mandelbrot Set, Theme and Variations*, LMS Lect. Notes 274). ✓

---

## Verdict table

| # | Item | Verdict |
|---|---|---|
| 1 | Q1 uniform petal bound $4C_R(\theta^{-2}+\theta^{-1})$ on all of $P_\theta$ | **CONFIRMED**; the *sharper* $O(1/|\Im\omega|)$ form is **FLAWED (fixable)** |
| 1' | "supersedes L5.3/P11" | **CONFIRMED** but only jointly with L5.5 (it bounds $\mathcal D_{\rm att}$, not $R$) |
| 2 | exact split + (C0)$\iff\Lambda$ bounded $\iff$ const | **CONFIRMED** |
| 3 | $\mathcal S$, $\ker\mathcal S$, (C1)$\iff$(C1a)$\wedge$(C1b) | **CONFIRMED**; two flaws: decay of $\Phi^\pm$ rests on the unproved sharper bound; "(RC) makes $\mathcal S$ defined" is **FALSE** |
| 4 | $\mathcal S(u^2)=0$, $\mathcal S(u^m)\ne0$, $e^{-2\pi}$ scaling | numerics **CONFIRMED exactly**; label "PROVED" **wrong**; interpretive claim **OVERCLAIMED** |
| 5 | Q4 canonical repelling solution along the ray | **CONFIRMED** (one wording fix: not an "extension of $R$") |
| 6 | S3.5, S4.2 tempered growth, S4.4 boundary reformulation | **CONFIRMED** (S4.4 inherits flaw 1) |
| 7 | 9/9 tests pass; $u=-2v$ conjugacy | **CONFIRMED** |
| 8 | round-1 consistency; citations | **FLAWED**: 3 stale round-1 claims unannotated; missing co-author on both Sauzin refs; wrong journal ref on 1307.8095 |
