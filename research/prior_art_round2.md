# Prior art, round 2: deformed factorials / Γ-type equations, and convex Abel functions

Card 8dfbaf14. Companion to `feasibility_factorial.md` §2–§3 and `feasibility_third_strip.md` §6.
Verdicts: **CRITICAL** = contains our object/theorem; **ADJACENT** = same architecture, other
object (cite and distinguish); **IRRELEVANT**. All verified at source unless marked otherwise.

**Bottom line.** *Part A:* **no critical prior art** — nobody has $\mathfrak F_q$ or the
generator $\Phi_q=(1-q)x+q\ln x$. But two ADJACENT families force a rewrite of the novelty
claim: (i) the Tsallis "deformed factorial via a deformed product" architecture (Suyari 2006 /
Niven–Suyari 2009) is exactly our construction with another generator, and Niven–Suyari give a
Bohr–Mollerup-style axiomatic definition; (ii) "order-1 fails, order-2 works" is **not new** —
Moak 1980 proved it for Jackson's $\Gamma_q$, $q>1$, and Marichal–Zenaïdi say so (Remark 10.3).
*Part B:* **no critical prior art for Theorem 2.4**; Kuczma's convex-Abel theorem is the
*parabolic* case, disjoint from our hyperbolic one — a cleaner separation than §6 assumed.

---

## Part A — deformed factorials and Γ-type equations

### A.1 The Tsallis / deformed-algebra line (same architecture, different generator)

**[ADJACENT — must cite, headline comparison]  Suyari 2006.**
H. Suyari, *Mathematical structure derived from the $q$-multinomial coefficient in Tsallis
statistics*, Physica A **368** (1) (2006) 63–82, doi:10.1016/j.physa.2005.12.061;
preprint arXiv:cond-mat/0401546. Verbatim from the preprint, eq. (11):

> "For the $q$−factorial $n!_q$ for $n\in\mathbb N$ and $q>0$ defined by
> $n!_q := 1\otimes_q\cdots\otimes_q n$, the $q$−Stirling's formula ($q\neq1$) is
> $\ln_q(n!_q)\simeq \frac{n+1}{2-q}\frac{n^{1-q}-1}{1-q}-\frac{n+1}{2-q}+\frac12-\delta_q$
> if $q>0$ and $q\neq1,2$."

Here $\otimes_q$ is Borges' $q$-product, $x\otimes_q y=\exp_q(\ln_q x+\ln_q y)$ with
$\ln_q x=(x^{1-q}-1)/(1-q)$ — **generator-conjugated multiplication, i.e. our $A_q$ with
$\Phi_q$ replaced by $\ln_q$** — and $n!_q$ is our $\operatorname{Fold}_{A_q}(1,\dots,n)$ for
that generator. *Distinguish:* (a) different generator ($\ln_q$ is a pure power; the two
families meet only at $q=1$); (b) $n!_q$ is defined **only on $\mathbb N$** — an asymptotic
$q$-Stirling formula, no real-variable interpolation; (c) **no uniqueness or convexity
statement of any kind** appears. Our $q\to0$ limit has no counterpart: $\ln_0x=x-1$ gives
$x\otimes_0y=x+y-1$, so $n!_0=\binom{n+1}2-(n-1)$, not $T_n$.

**[ADJACENT — closest single item in Part A]  Niven–Suyari 2009.**
R. K. Niven, H. Suyari, *The $q$-gamma and $(q,q)$-polygamma functions of Tsallis statistics*,
Physica A **388** (19) (2009) 4045–4060, doi:10.1016/j.physa.2009.06.018. No arXiv version
(`au:Suyari` returns 24 items, none is this); paywalled, so from the publisher abstract:

> "An axiomatic definition is given for the $q$-gamma function $\Gamma_q(x)$, $q\in\mathbb R$,
> $q>0$, $x\in\mathbb R$ of Tsallis (non-extensive) statistical physics, the continuous
> analogue of the $q$-factorial of Suyari [H. Suyari, Physica A 368 (1) (2006) 63], and the
> $q$-analogue of the gamma function $\Gamma(x)$ of Euler and Gauss."

and (publisher summary, *unverified at source*) the definition rests on "three mathematical
axioms, analogous to the Bohr–Mollerup definition of the gamma function", with a zeta-based
closed form. **This is the one paper sharing both halves of our architecture.** *Distinguish:*
generator $\ln_q$ vs. $\Phi_q$; their closed form is zeta-based, ours a Lambert-$W$ of $\Gamma$;
their axioms are asserted, not derived from a Krull–Marichal–Zenaïdi theorem. **ACTION
REQUIRED: obtain the full text and check the third axiom before submission** — if it is
"$\ln_q\Gamma_q$ is convex", Proposition G says the analogous axiom is *false* for our family.

**[ADJACENT — one line]  Wada–Suyari, $\kappa$-Stirling.** T. Wada, H. Suyari, *The
$\kappa$-generalizations of Stirling approximation and multinominal coefficients*, Entropy **15**
(12) (2013) 5144–5153, doi:10.3390/e15125144 (arXiv:cond-mat/0510018). Abstract, verbatim:
*"Stirling approximation of the factorials and multinominal coefficients are generalized based
on the one-parameter ($\kappa$) deformed functions introduced by Kaniadakis … by introducing a
new $\kappa$-product operation."* Same architecture, generator
$\ln_\kappa x=\frac1{2\kappa}(x^\kappa-x^{-\kappa})$; integers and asymptotics only, **no
interpolation, no uniqueness theorem, no $\kappa$-Gamma** in the Bohr–Mollerup sense.

**[IRRELEVANT — cite as a negative]  Borges–da Costa 2022.** E. P. Borges, B. G. da Costa,
*Deformed mathematical objects stemming from the $q$-logarithm function*, Axioms **11** (3)
(2022) 138, doi:10.3390/axioms11030138 (arXiv:2105.01549). Full text checked: *gamma*,
*factorial*, *Stirling* **do not occur**. It is the systematic catalogue of $q$-deformed numbers,
arithmetics and derivatives — the natural home for a deformed $\Gamma$, and it is not there.

### A.2 The Γ-type / Bohr–Mollerup line (same theorem-shape, other objects)

**[ADJACENT — already in `refs.bib` as `webster1997`; hypotheses now verified]  Webster 1997.**
R. Webster, *Log-convex solutions to the functional equation $f(x+1)=g(x)f(x)$: $\Gamma$-type
functions*, J. Math. Anal. Appl. **209** (2) (1997) 605–623, doi:10.1006/jmaa.1997.5343.
His theorem: for $g:\mathbb R_+\to\mathbb R_+$, among $f:\mathbb R_+\to\mathbb R_+$ with
$f(x+1)=g(x)f(x)$ and $f(1)=1$, **if $g$ is eventually log-concave and $g(x+w)/g(x)\to1$ as
$x\to\infty$ for each $w>0$, there is exactly one eventually log-convex solution**, given by
$f(x)=\lim_{n}\frac{g(1)\cdots g(n)\,g(n)^{x}}{g(x)\cdots g(x+n)}$; such $f$ are the
*$\Gamma$-type functions*, examples being $\Gamma$ and Jackson's $\Gamma_q$ ($0<q<1$).
*Why it does not apply to us:* Webster's asymptotic hypothesis is exactly
$\Delta\ln g(n)\to0$, i.e. Krull's $p=1$ condition in multiplicative dress. In our problem the
multiplicative structure is $A_q$, not $\cdot$, so in additive form $g=\Phi_q$ and
$\Delta\Phi_q(n)\to1-q\neq0$ for every $q<1$. **Webster's theorem covers our equation only at
$q=1$.** There is no deformed-additive version of his theorem in the paper.

**[ADJACENT — THE MOST IMPORTANT PART-A HIT; not currently cited]  Moak 1980.**
D. S. Moak, *The $q$-gamma function for $q>1$*, Aequationes Math. **20** (2–3) (1980) 278–285,
doi:10.1007/BF02190519. Content (*publisher/secondary summary; full text not retrieved —
verify before submission*): for $q>1$, log-convexity **together with** $f(x+1)=[x]_qf(x)$ and
$f(1)=1$ **no longer forces** $f=\Gamma_q$; a condition stronger than log-convexity is needed,
and either $D^3\ln f\le0$ or $D^2\ln f\ge\ln q$ suffices. **This is the same
"order-1 fails / order-2 succeeds" dichotomy as our Theorem F + Proposition G, published in
1980 for a different deformation.** Marichal–Zenaïdi make the connection explicit, Remark 10.3
(verbatim from arXiv:2009.14742v3, p. 177):

> "When $q>1$, the $q$-gamma function $\Gamma_q:\mathbb R_+\to\mathbb R_+$ is also defined by
> Eq. (10.9). In this case, using L'Hospital's rule we can readily see that
> $\Delta g_q(x)\to\ln q$ as $x\to\infty$, and hence $\deg g_q=1$. An analogue of the
> Bohr-Mollerup characterization for $\Gamma_q$ was established by Moak [74]. We can see now
> that this characterization is a trivial consequence of our uniqueness Theorem 3.1 in the
> special case when $p=2$."

*Consequence for our paper.* The claim "$p=2$ is the right tool, a genuinely $q$-dependent
phenomenon" must be **downgraded from novel to precedented**: $\Delta g\to c\neq0$ forcing $p=2$
is exactly Moak's $q>1$ Jackson case. What survives is (i) the *explicit* 1-periodic convex
impostor of Proposition G, (ii) the failure of $p=0$ as well, (iii) the object itself. Cite Moak
1980 and MZ Remark 10.3 in the same breath as Proposition G.

**[ADJACENT]  Rassias–Trif 2007.** T. M. Rassias, T. Trif, *Log-convex solutions of the second
order to the functional equation $f(x+1)=g(x)f(x)$*, J. Math. Anal. Appl. **331** (2) (2007)
1440–1451 (MZ ref. [86]; MZ Appendix B). The $p=2$ multiplicative Bohr–Mollerup, applied to
the Barnes $G$-function — i.e. our exact theorem-shape, one deformation earlier, for a
non-deformed object. Must be cited alongside `marichal2022`.

**[ADJACENT — decisive for how we phrase novelty]  Marichal–Zenaïdi, book examples.**
J.-L. Marichal, N. Zenaïdi, *A Generalization of Bohr–Mollerup's Theorem for Higher Order
Convex Functions*, Developments in Mathematics **70**, Springer, 2022 (open access;
**Jackson $q$-gamma (§10.4)**, Barnes $G$, Hurwitz zeta, Stieltjes constants, Catalan numbers,
principal indefinite sums, multiple gamma, incomplete gamma, erf, $\mathrm{Ei}$, **hyperfactorial
(§12.5, $g=x\ln x$, $p=2$)**, Hurwitz–Lerch, **Bernoulli polynomials (§12.7, $g_n=n\,x^{n-1}$,
in $\mathcal K_n$)**, Bernoulli polys of the 2nd kind. **No entry has a generator $(1-q)x+q\ln x$**,
and none interpolates triangular numbers and factorials ("triangular number" does not occur in
the book). But both endpoints of our family are catalogued: $q=1$ is §10.1 ($g=\ln x$, $p=1$),
$q=0$ is §12.7 with $n=2$ ($g=2x$, $\Sigma g=B_2(x)-B_2(1)=x^2-x$). Verbatim, §12.7:

> "All solutions $f_n:\mathbb R_+\to\mathbb R$ to the equation $f_n(x+1)-f_n(x)=n\,x^{n-1}$
> that lie in $\mathcal K_n$ are of the form $f_n(x)=c_n+B_n(x)$, where $c_n\in\mathbb R$."

Since $\Delta$ and $\Sigma$ are linear, our $f_q=(1-q)\frac{x(x-1)}2+q\ln\Gamma(x)$ is
**literally the convex combination of two catalogued examples**: the existence half of Theorem
F is a one-line linear-combination remark, and the content is the deformed-algebra reading
plus Proposition G. Also from §10.4: Jackson's $\Gamma_q$ ($0<q<1$) has
$g_q(x)=\ln\frac{1-q^x}{1-q}$, $\deg g_q=0$ — **base-$q$, not deformation-$q$**, and Askey's
Bohr–Mollerup analogue for it is Krull's $p=1$ case. Say in a footnote that our $q$ is unrelated.

**[ADJACENT — historical]  Krull and Kuczma.** Krull [54],[55] = Math. Nachr. **1** (1948)
365–376 and **2** (1949) 251–262. MZ §3.3, verbatim: *"the only attempts to establish
uniqueness and existence results for any value of $p$ were made by Kuczma [60, pp. 118–121]
and Ardjomande [9]"* — [60] is **Kuczma 1968**, so the same book that carries the Part-B
material also holds a general-$p$ Krull precursor. Variants: Gronau–Matkowski (geometric
convexity), Alzer–Matkowski, Anastassiadis, Rohde, Himmel–Matkowski — none deformed.

### A.3 Part A verdict

**Critical prior art: NO.** Nothing contains $\mathfrak F_q$, the generator $\Phi_q$, the
equation $\mathfrak F(x+1)=\Phi_q^{-1}(\Phi_q(\mathfrak F(x))+\Phi_q(x+1))$, or a
triangular-number ↔ factorial interpolation. **Two mandatory rewrites:** (1) the *architecture*
"deformed factorial = fold of a generator-conjugated product, then interpolate" is Suyari 2006 /
Niven–Suyari 2009 — frame ours as the same architecture for a different generator, and state the
outstanding check on their axioms; (2) the *phenomenon* "order 1 fails, order 2 selects" is Moak
1980, read as a $p=2$ instance by MZ Remark 10.3 — Proposition G keeps its value as an explicit
periodic counterexample plus the $p=0$ failure, not as a new phenomenon.

---

## Part B — convex solutions of Abel's equation

**[ADJACENT — the flagged hit, now pinned down]  Kuczma 1965.** M. Kuczma, *On convex
solutions of Abel's functional equation*, Bull. Acad. Polon. Sci. Sér. Sci. Math. Astronom.
Phys. **13** (1965) 645–648; MR0199587; zbMATH record confirms author/title/volume/pages. The
journal is not digitised and the paper was **not obtained at source**; the statement below is
quoted verbatim from S. Finch, *Abel's functional equation and interrelations*,
arXiv:2503.00579v2 (2025), p. 1, who cites Kuczma 1965 / Kuczma 1968 pp. 163–174 / KCG 1990
pp. 67, 69–74, 93 for it — the same three references and page ranges the memo carries, so the
memo's citation *is* this note:

> "Let $f:(0,r)\to(0,\infty)$ be concave, where $0<r\le\infty$; assume that $f$ obeys
> $0<f(x)<x$ always and $\lim_{x\to0^+}\frac{f(x)}{x}=1$. The Abel equation $F(f(x))=F(x)+1$
> hence possesses a convex solution $F:(0,r)\to(-\infty,\infty)$, unique up to an additive
> constant. If $f$ is strictly increasing, then $F$ is strictly decreasing [1,2,3]."

**The decisive hypothesis is $\lim_{x\to0^+}f(x)/x=1$: Kuczma's theorem is the PARABOLIC
case.** The multiplier is $1$, there is no Koenigs function, the Abel function is the only
linearizing coordinate, and convexity is imposed on the *whole* $(0,r)$. Theorem 2.4 lives in
the **hyperbolic attracting** case $0<\lambda<1$, where $\psi$ exists. Disjoint regimes.
*Two corrections to the memo:* (i) KCG 1990 pp. 67–93 is **Ch. 2, "Linear equations and
branching processes" (pp. 51–95)**, not the Abel chapter (Ch. 9, pp. 365–388) — Cambridge ToC
verified. (ii) **Before submission check Kuczma 1968 pp. 163–174 for a hyperbolic
($0<f'(0)<1$) version** — if one exists it is the real competitor. MZ §3.3 also flags Kuczma
1968 pp. 118–121, so that book is unusually load-bearing for both parts of this project.

**[IRRELEVANT for selection — verified negative]  Szekeres 1958.** G. Szekeres, *Regular
iteration of real and complex functions*, Acta Math. **100** (1958) 203–258,
doi:10.1007/BF02559539. Full text read (open access, Tsinghua Acta Mathematica archive).
Sections: 1 Intro, 2 Schroeder Iterates, **3 Koenigs Iterates**, 4 Lévy Iterates, 5–6 Regular
Iteration, 7 Asymptotic Differentiability, 8–9 Analytical Iterates. **The word "convex" does
not occur anywhere in the paper** (one hit, a bibliography title); "Abel" occurs 4 times, all
in Lévy's sense (a continuous strictly monotone solution of $\lambda(f(x))=\lambda(x)-1$ is a
"logarithm of iteration"). Szekeres gives the *construction* and **no convexity criterion**:
cite him for $T_{\mathrm{reg}}$, never for selection; the memo's "check Szekeres" → *none*.

**[ADJACENT — already cited]  Hooshmand 2006.** M. H. Hooshmand, *Ultra power and ultra
exponential functions*, Integral Transforms Spec. Funct. **17** (8) (2006) 549–558,
doi:10.1080/10652460500422247. Paywalled; abstract (RePEc/publisher) verified: he proves a
uniqueness theorem for $f(x)=a\,f(x-1)$, $x>-1$, $f(0)=1$, defines $\mathrm{uxp}_a$, and
"determines the general solution of Abel's $\exp_a$-equation **for every $0<a\neq1$**".
So the *general* base range is $0<a\neq1$, with the axiom in the "$f'$ nondecreasing or
nonincreasing on $(-1,0)$" form (= convex **or** concave on a unit interval); the sharper
convex-plus-endpoint form ($f$ convex on $(-1,0)$, $f'(0^-)\le f'(0^+)$) is the base-$e$
statement. **Regime (A) has $e_q<a<a_+(q)$ with $a<1$ possible, so the general-base
("monotone derivative") theorem is the raw-coordinate competitor, and its axiom shape is
exactly Theorem 2.4(2)'s "convex or concave".** *(Per-base hypotheses unverified at source.)*

### B.5 Positioning: Theorem 2.4 vs. Kuczma's convex-solution theorem

Kuczma (1965) selects by convexity **in the raw coordinate, on the whole half-line**, and only
in the **parabolic** regime $f'(0^+)=1$ — where no Koenigs coordinate exists, so the raw
coordinate is the only one available and global convexity is the natural axiom. Theorem 2.4
selects in the **hyperbolic attracting** regime $0<\lambda<1$, where $\psi$ exists and hands us
a canonical coordinate: $u=\ln|\psi\circ T|$ satisfies $u(h+1)=u(h)+\ln\lambda$, so $u$ minus
its linear part is $1$-periodic, and a $1$-periodic convex function on an interval of length
$>1$ is constant. Our axiom is thus (i) in a *different, canonically supplied* coordinate,
(ii) *local* — one bounded interval of length $>1$, or a closed unit interval plus one-sided
differentiability at an endpoint — and (iii) symmetric in convex/concave, which Kuczma's is
not. The two are **complementary, not competing**: Kuczma covers $\lambda=1$ with a global raw
axiom, Theorem 2.4 covers $\lambda\in(0,1)$ with a local Koenigs axiom, neither implies the
other. Honest claim: *"a sharpening in the hyperbolic regime — the same conclusion from
convexity on one bounded interval, at the cost of passing to the Koenigs coordinate; Kuczma's
theorem addresses the parabolic regime, where our argument has no analogue because $\psi$ does
not exist."* That is more defensible than the memo's "same conclusion, from one interval
instead of the whole half-basin", which compared theorems in different dynamical regimes.
Still cite Kuczma, with Hooshmand 2006 as its rank-3 descendant, and present §2.3's numerics
as showing that the two axioms select *different* objects, not as a conflict.

## Bib entries ready to paste (none of these keys exists in `paper/refs.bib`)

```bibtex
@article{suyari2006, author={Suyari, Hiroki}, title={Mathematical structure derived from the $q$-multinomial coefficient in {T}sallis statistics}, journal={Physica A}, volume={368}, number={1}, pages={63--82}, year={2006}, doi={10.1016/j.physa.2005.12.061}}
@article{niven2009, author={Niven, Robert K. and Suyari, Hiroki}, title={The $q$-gamma and $(q,q)$-polygamma functions of {T}sallis statistics}, journal={Physica A}, volume={388}, number={19}, pages={4045--4060}, year={2009}, doi={10.1016/j.physa.2009.06.018}}
@article{wada2013, author={Wada, Tatsuaki and Suyari, Hiroki}, title={The $\kappa$-generalizations of {S}tirling approximation and multinominal coefficients}, journal={Entropy}, volume={15}, number={12}, pages={5144--5153}, year={2013}, doi={10.3390/e15125144}}
@article{borges2022, author={Borges, Ernesto P. and da Costa, Bruno G.}, title={Deformed mathematical objects stemming from the $q$-logarithm function}, journal={Axioms}, volume={11}, number={3}, pages={138}, year={2022}, doi={10.3390/axioms11030138}}
@article{moak1980, author={Moak, Daniel S.}, title={The $q$-gamma function for $q>1$}, journal={Aequationes Math.}, volume={20}, number={2-3}, pages={278--285}, year={1980}, doi={10.1007/BF02190519}}
@article{rassias2007, author={Rassias, Themistocles M. and Trif, Tiberiu}, title={Log-convex solutions of the second order to the functional equation $f(x+1)=g(x)f(x)$}, journal={J. Math. Anal. Appl.}, volume={331}, number={2}, pages={1440--1451}, year={2007}, doi={10.1016/j.jmaa.2006.09.060}}
@article{webster1997b, author={Webster, Roger}, title={Log-convex solutions to the functional equation $f(x+1)=g(x)f(x)$: $\Gamma$-type functions}, journal={J. Math. Anal. Appl.}, volume={209}, number={2}, pages={605--623}, year={1997}, doi={10.1006/jmaa.1997.5343}}
@article{krull1949, author={Krull, Wolfgang}, title={Bemerkungen zur Differenzengleichung $g(x+1)-g(x)=\varphi(x)$. {II}}, journal={Math. Nachr.}, volume={2}, pages={251--262}, year={1949}}
@article{kuczma1965, author={Kuczma, Marek}, title={On convex solutions of {A}bel's functional equation}, journal={Bull. Acad. Polon. Sci. S\'er. Sci. Math. Astronom. Phys.}, volume={13}, pages={645--648}, year={1965}, note={MR0199587}}
@article{szekeres1958, author={Szekeres, George}, title={Regular iteration of real and complex functions}, journal={Acta Math.}, volume={100}, number={3-4}, pages={203--258}, year={1958}, doi={10.1007/BF02559539}}
@book{mzbook2022, author={Marichal, Jean-Luc and Zena{\"i}di, Na{\"i}m}, title={A Generalization of {B}ohr--{M}ollerup's Theorem for Higher Order Convex Functions}, series={Developments in Mathematics}, volume={70}, publisher={Springer}, year={2022}, note={Open access; arXiv:2009.14742}, doi={10.1007/978-3-030-95088-0}}
@article{marichal2024, author={Marichal, Jean-Luc and Zena{\"i}di, Na{\"i}m}, title={A generalization of {B}ohr--{M}ollerup's theorem for higher order convex functions: a tutorial}, journal={Aequationes Math.}, volume={98}, number={2}, pages={455--481}, year={2024}, doi={10.1007/s00010-023-00968-9}}
```
`koenigs1884`/`kcg1990` already exist or were listed in the memo; check whether `webster1997`
points at JMAA **209** (keep) or the Rev. Anal. Numér. note (then add `webster1997b`);
`mzbook2022` supersedes the bare `@misc{marichal2022}`.
