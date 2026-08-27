# Citation verification at source

**Card 9458edd4, workstream B.** Date of verification pass: **2026-08-26**.
Method: WebSearch + WebFetch against publisher pages, arXiv, Numdam, AMS/zbMATH records;
where a PDF was retrievable it was downloaded and text-extracted, and quotations below are
**verbatim from the extracted text** (mathematical typography degraded by extraction is
re-typeset in LaTeX and flagged as such).

Verdict vocabulary:

| Verdict | Meaning |
|---|---|
| **CONFIRMED** | Bibliographic record verified *and* the claim the project makes was read in the source. |
| **CONFIRMED-with-correction** | Verified, but the project's wording or attribution needs a stated fix. |
| **RECORD-CONFIRMED / CONTENT-UNVERIFIED** | Bibliographic data verified at an authoritative record; the specific claim could not be read (paywall). |
| **NOT ACCESSIBLE** | Neither record nor content could be verified. |
| **CONTRADICTED** | The source says something incompatible with the project's claim. |

A **patch list** for every `[CITED-unverified]` occurrence is in §14.

---

## 1. Marichal–Zenaïdi 2024 (the tutorial) — Theorem 1.4

**Record (verified).** J.-L. Marichal, N. Zenaïdi, *A generalization of Bohr–Mollerup's theorem
for higher order convex functions: a tutorial*, Aequationes Math. **98** (2024), no. 2, 455–481,
doi:10.1007/s00010-023-00968-9. Preprint arXiv:2207.12694v2 [math.CA], 1 Aug 2023 — **full text
retrieved and read**.

**Project claim.** `theorems/deformed_factorial.md:372–385` quotes "Theorem 1.4" verbatim as the
uniqueness engine, used at order $p=2$ (Theorem F) and at $p=k+1$ in
`theorems/deformed_hierarchy.md`.

**What the source says (verbatim, arXiv:2207.12694v2, p. 4).**

> **Theorem 1.4 (Uniqueness).** Let $p\ge 0$ be an integer and let the function
> $g:\mathbb R_+\to\mathbb R$ have the property that the sequence $n\mapsto\Delta^p g(n)$
> converges to zero. Suppose that $f:\mathbb R_+\to\mathbb R$ is an eventually $p$-convex or
> eventually $p$-concave function satisfying the difference equation $\Delta f=g$. Then $f$ is
> uniquely determined (up to an additive constant) by $g$ through the equation
> $f(x)=f(1)+\lim_{n\to\infty}f^p_n[g](x)$, $x>0$, and the convergence is uniform on any
> bounded subset of $\mathbb R_+$.

with, **displayed immediately above the theorem** (not inside it),
$$f^p_n[g](x)=\sum_{k=1}^{n-1}g(k)-\sum_{k=0}^{n-1}g(x+k)+\sum_{j=1}^{p}\binom xj\Delta^{j-1}g(n),\qquad x>0 .$$

**Verdict: CONFIRMED** (wording, hypotheses, conclusion and the formula all match the project's
quote exactly). *Minor correction:* the project's block quote splices the display of
$f^p_n[g](x)$ into the theorem body; in the source that display precedes the theorem. Recommend
rendering it as "…through the equation (5), where [display]" or adding "(the notation $f^p_n[g]$
is defined immediately above the theorem in the source)". No mathematical change.

---

## 2. Marichal–Zenaïdi 2022 (the book) — Remark 10.3, and the order at which Barnes' $G$ is characterized

**Record (verified).** J.-L. Marichal, N. Zenaïdi, *A Generalization of Bohr–Mollerup's Theorem
for Higher Order Convex Functions*, Developments in Mathematics **70**, Springer, Cham, 2022,
open access, doi:10.1007/978-3-030-95088-0. Preprint arXiv:2009.14742 [math.CA] (v. of 9 Jul
2022) — **full text retrieved and read**. The repo's `mzbook2022` entry is correct as it stands.

**(a) Remark 10.3 — project claim.** `theorems/deformed_factorial.md:506–519`,
`theorems/deformed_hierarchy.md:65–68`, `paper2/sections/sharpness.tex:128–144`: MZ read Moak's
characterization as their $p=2$ theorem, noting $\Delta g_q(x)\to\ln q\neq0$.

**What the source says (verbatim, book §10.2, p. 178).**

> **Remark 10.3.** When $q>1$, the $q$-gamma function $\Gamma_q:\mathbb R_+\to\mathbb R_+$ is
> also defined by Eq. (10.9). In this case, using L'Hospital's rule we can readily see that
> $\Delta g_q(x)\to\ln q$ as $x\to\infty$, and hence $\deg g_q=1$. An analogue of the
> Bohr–Mollerup characterization for $\Gamma_q$ was established by Moak [74]. We can see now
> that this characterization is a trivial consequence of our uniqueness Theorem 3.1 in the
> special case when $p=2$. The complete analysis of $\Gamma_q$ through our results is similar to
> the case when $0<q<1$ and is left to the reader.

(Here (10.9) is $\ln\Gamma_q(x)=\Sigma g_q(x)$, $g_q(x)=\ln\frac{1-q^x}{1-q}$; the book's [74] is
Moak 1980, cited as *Aequationes Math.* **20**(2–3):278–285, 1980.)

**Verdict: CONFIRMED** for everything the project attributes to MZ — the $p=2$ reading, the
$\Delta g_q(x)\to\ln q\neq0$ observation, and the deg-$1$ inhomogeneity. **Correction to note:**
Remark 10.3 says only that Moak "established an analogue of the Bohr–Mollerup characterization";
it does **not** itself assert that log-convexity *fails* to select, nor does it name Moak's
extra hypothesis. So MZ supports the *order* half of the project's Moak sentence but not the
*failure* half — see §3.

Also verified in the book, immediately before Remark 10.3 (p. 178):

> Askey [13] proved an analogue of the Bohr-Mollerup theorem for $\Gamma_q$. However, as
> Webster [98, p. 615] already observed, this is actually an immediate consequence of the
> uniqueness Theorem 3.1 in the special case when $p=1$.

i.e. for $0<q<1$ the order is $1$ and for $q>1$ it is $2$ — exactly the "order shift" the
project cites as precedent.

**(b) Barnes' $G$ — the order.** Project claim: `theorems/deformed_hierarchy.md:667–675`
(Remark D.1), that the $k=2$ case is the classical order-$2$ characterization of Barnes' $G$.

**What the source says.** Book, Example 1.6 (p. 12), verbatim:

> **Example 1.6 (The Barnes $G$-function, see Section 10.5).** The restriction to $\mathbb R_+$
> of the Barnes $G$-function can be defined as the function $G:\mathbb R_+\to\mathbb R_+$ whose
> logarithm $f(x)=\ln G(x)$ is the unique eventually $2$-convex solution that vanishes at $x=1$
> to the equation $f(x+1)-f(x)=\ln\Gamma(x)$, $x>0$. Thus, our Theorems 1.4 and 1.5 apply with
> $g(x)=\ln\Gamma(x)$ and $p=2$ …

and §10.5 (p. 183–184), verbatim:

> All solutions $f:\mathbb R_+\to\mathbb R_+$ to the equation $f(x+1)=\Gamma(x)f(x)$ for which
> $\ln f$ lies in $\mathcal K^2$ are of the form $f(x)=c\,G(x)$, where $c>0$.

**Verdict: CONFIRMED — Barnes' $G$ is characterized at order $p=2$** in MZ, at a page that has
now been opened. Remark D.1's hedge ("I could not open the specific chapter/page") can be
dropped.

**(c) Bonus: the multiple-gamma recurrence, from MZ §5.2 (p. 43), verbatim.**

> Barnes [14–16] introduced a sequence of functions $\Gamma_1,\Gamma_2,\dots$, called multiple
> gamma functions, that generalize the Euler gamma function. The restrictions of these functions
> to $\mathbb R_+$ are characterized by the equations
> $\Gamma_{p+1}(x+1)=\frac{\Gamma_{p+1}(x)}{\Gamma_p(x)}$, $\Gamma_1(x)=\Gamma(x)$,
> $\Gamma_p(1)=1$, for $x>0$ and $p\in\mathbb N^*$, together with the convexity condition
> $(-1)^{p+1}D^{p+1}\ln\Gamma_p(x)\ge0$, $x>0$.
> … Thus defined, this sequence of functions satisfies the conditions
> $\ln\Gamma_{p+1}(x)=-\Sigma\ln\Gamma_p(x)$ and $\deg(\ln\circ\,\Gamma_p)=p$.

This is exactly the recurrence and the signed higher-convexity condition that
`theorems/deformed_hierarchy.md` Remark 0.8 and Remark D.1 attribute to Vignéras. **It is
available verbatim from a source the project already cites**, with MZ attributing it to
**Barnes [14–16]** — *not* to Vignéras. Note that the MZ book has **no Vignéras entry at all**
in its bibliography. See §5.

**(d) Bonus: the Lerch–Barnes identity of Lemma 0.6(4).** Book, eq. (10.12), p. 183:
$\ln G(x)=-\tfrac{\;\cdot\;}{}x^2+(x-1)\ln\Gamma(x)+\tfrac12\ln(2\pi)\,x-\psi_{-2}(x)$
(the leading rational coefficient was lost in text extraction; $\psi_{-2}(x)=\int_0^x\ln\Gamma$).
The essential content — that $(x-1)\ln\Gamma(x)-\ln G(x)$ equals an explicit elementary
expression plus $\psi_{-2}$ — is thereby sourced. MZ prove (10.12) by exactly the argument the
project uses (both sides vanish at $1$ and are eventually $2$-convex solutions of
$\Delta f=\ln\Gamma$). **Verdict: CONFIRMED-with-correction** — cite `mzbook2022`, eq. (10.12),
in place of the un-sourced "classical Lerch–Barnes relation", and re-check the leading
coefficient against the published PDF before quoting the identity in full.

---

## 3. Moak 1980 — the $q>1$ Bohr–Mollerup analogue

**Record (verified, three independent authorities).** D. S. Moak, *The $q$-gamma function for
$q>1$*, Aequationes Math. **20** (1980), no. 2–3, 278–285, doi:10.1007/BF02190519.
Verified at: EuDML record `eudml.org/doc/182404` (ISSN 0001-9054, Zbl **0437.33002**, keywords
"$q$-gamma function; inequalities; Bohr–Mollerup theorem", MSC 26D15/33B15/26A51); the
Marichal–Zenaïdi book bibliography, entry [74]; and P. I. Pastro, *The $q$-analogue of Hölder's
theorem for the gamma function*, Rend. Sem. Mat. Univ. Padova **70** (1983) 47–53, ref. [5]
(Numdam, read at source). **The repo's `moak1980` entry is bibliographically correct as it
stands** (note: the correct zbMATH number is Zbl 0437.33002, not 0433.33001).

**Full text: NOT obtained.** Springer is paywalled behind an IdP redirect loop; the EuDML record
points to a GDZ scan (`GDZPPN002550148`) whose viewer could not be resolved by this tool.

**Project claim.** `theorems/deformed_factorial.md:506–519` (Remark G.3),
`theorems/deformed_hierarchy.md:65–68`, `paper2/sections/sharpness.tex:128–144`: Moak proved
that (i) log-convexity + recurrence + normalization **no longer force** $f=\Gamma_q$ when $q>1$,
and that (ii) $D^3\ln f\le0$ (or $D^2\ln f\ge\ln q$) **restores uniqueness**.

**What a reliable secondary source says (verbatim).** A. El-Guindy, Z. Mansour, *Functional
definitions for $q$-analogues of Eulerian functions and applications*, arXiv:1309.4585v1, p. 2,
which cites Moak by *theorem number*:

> Moak [13] proved slightly different results for the case $q>1$.
> **Theorem 1.2. Moak [13, Theorem 1 and Theorem 2]** If $q>1$, and $f:(0,\infty)\to(0,\infty)$
> is a positive function that satisfies $f(x+1)=[x]_qf(x)$, $f(1)=1$, and either of the following
> conditions $\frac{d^3}{dx^3}\log f(x)\le0$, $\frac{d^2}{dx^2}\log f(x)\ge\log q$, then
> $f(x)=\Gamma_q(x)$.

(Their [13] is exactly Moak 1980, *Aequationes Mathematicae* **20**(2–3):278–285.) On the same
page, Askey's $0<q<1$ result is stated as plain logarithmic convexity (Theorem 1.1).

**Verdict on (ii): CONFIRMED** — the two sufficient conditions the project quotes are Moak's
Theorem 1 and Theorem 2, verbatim, with the *same two* conditions and the *same* $\log q$
threshold; and the order-$2$ reading is Marichal–Zenaïdi's Remark 10.3 (§2 above), verified.

**Verdict on (i): NOT VERIFIED AT SOURCE — soften the wording.** No accessible source states
that log-convexity *fails* to select $\Gamma_q$ for $q>1$; what is documented is that Moak
proves uniqueness under *strictly stronger* hypotheses ($D^2\ln f\ge\ln q>0$ is strictly stronger
than $D^2\ln f\ge0$, and $D^3\ln f\le0$ is a third-order condition), and that MZ classify the
result at $p=2$ rather than $p=1$. Recommended wording, which is fully supported:

> "For Jackson's $\Gamma_q$ with base $q>1$, Moak [moak1980, Thms 1 and 2] characterized
> $\Gamma_q$ among positive solutions of $f(x+1)=[x]_qf(x)$, $f(1)=1$ under either
> $D^3\ln f\le0$ or $D^2\ln f\ge\ln q$ — conditions strictly stronger than the log-convexity
> that suffices for $0<q<1$ (Askey); Marichal–Zenaïdi read this characterization as their
> $p=2$ theorem [mzbook2022, Rem. 10.3], observing $\Delta g_q(x)\to\ln q\ne0$."

**Verdict overall: CONFIRMED-with-correction.** Every project claim about *which conditions Moak
uses* is now sourced at theorem-number granularity; the assertion that log-convexity *fails* is
the one clause that should be recast as "no longer suffices in Moak's hypotheses / is replaced by
a strictly stronger condition", unless the Aequationes text is obtained. The "we were unable to
obtain the full text" honesty note in `paper2/sections/sharpness.tex` should be **kept**, but
updated to cite El-Guindy–Mansour as the intermediary rather than "secondary summaries".

---

## 4. Niven–Suyari 2009 — the axiomatic $q$-gamma (the project's open action item)

**Record (verified).** R. K. Niven, H. Suyari, *The $q$-gamma and $(q,q)$-polygamma functions of
Tsallis statistics*, Physica A **388** (2009), no. 19, 4045–4060,
doi:10.1016/j.physa.2009.06.018. Verified at Semantic Scholar (DOI record) and at the publisher
listing; the repo's `niven2009` entry is correct as it stands.

**Abstract (as displayed by the publisher).** "An axiomatic definition is given for the
$q$-gamma function of Tsallis (non-extensive) statistical physics, the continuous analogue of the
$q$-factorial of Suyari [Physica A 368 (1) (2006) 63], and the $q$-analogue of the gamma function
of Euler and Gauss. A working definition in closed form, based on the Hurwitz and Riemann zeta
functions (including their analytic continuations), is shown to satisfy this definition. The new
functions are used to calculate the inferred probabilities and multipliers for Tsallis systems
with finite numbers of particles."

**THIRD AXIOM: NOT OBTAINED.** The paper is closed access (Unpaywall: `is_oa: false`, no OA
locations; Semantic Scholar: abstract elided by publisher; ScienceDirect returns 403; there is
**no arXiv preprint** — an arXiv API query for `q-gamma AND Suyari` returns zero results).
Searches of citing literature did not surface a paper that reproduces the axiom list.

**Verdict: RECORD-CONFIRMED / CONTENT-UNVERIFIED.** The open action of
`theorems/deformed_factorial.md:899–900` — "obtain Niven–Suyari 2009 and check their third axiom;
if it is '$\ln_q\Gamma_q$ is convex', Proposition G says the analogue is false for our family" —
**remains open** and cannot be closed from the open web. It requires an institutional
ScienceDirect subscription or an interlibrary copy. Recommend: keep the citation (the
architecture claim rests only on the abstract, which is verified), keep the action item, and
re-word it to say the paper is closed-access rather than merely "not yet obtained".

---

## 5. Barnes 1900 — "The theory of the $G$-function"

**Record (verified, with a year caveat).** E. W. Barnes, *The theory of the $G$-function*,
Quarterly Journal of Pure and Applied Mathematics **31**, pp. 264–314. Journal, volume and page
range are confirmed by four independent bibliographies; **the year is cited both as 1899 and as
1900** in the literature (vol. 31 straddles the two years):

* 1900 — Wolfram MathWorld, *Barnes G-Function*, bibliography: "Barnes, E. W. 'The Theory of the
  $G$-Function.' *Quart. J. Pure Appl. Math.* **31**, 264-314, 1900."
* 1899 — M.-F. Vignéras, Astérisque **61** (1979), bibliography [3] (read at source, Numdam):
  "E.W. BARNES – The Theory of the G-function. Quaterly Journal of Mathematics vol 31, p.
  264.314, (1899)." [*sic*, "Quaterly"]
* 1899 — Vakeroudis–Yor, *The Barnes $G$ function and its relations with sums and products of
  generalized Gamma convolution variables*, Electron. Commun. Probab. **14** (2009),
  bibliography [3] (read at source, Project Euclid): "E.W. BARNES: The theory of the
  $G$-function, Quart. J. Pure Appl. Math. **31** (1899), 264–314."

**Project claim.** `paper2/refs.bib` entry `barnes1900`: author Barnes, title "The theory of the
$G$-function", journal Quart. J. Pure Appl. Math., vol. 31, year 1900, pages 264–314.

**Verdict: CONFIRMED.** Author, title, journal, volume and pages are exactly right. **Optional
correction:** add `note = {Volume 31 is variously dated 1899 and 1900}` or set the year to
`{1899--1900}`, since a referee consulting Vignéras or Vakeroudis–Yor will see 1899. No claim in
the project depends on the year.

**Adjacent, useful for `deformed_hierarchy.md` Remark 0.8.** The Marichal–Zenaïdi book cites the
*other* three Barnes papers for the multiple gamma functions, verbatim from its bibliography:

> [14] E. W. Barnes. The genesis of the double gamma functions. Proc. Lond. Math. Soc.,
> 31:358–381, 1899.
> [15] E. W. Barnes. The theory of the double gamma function. Lond. Phil. Trans. (A),
> 196:265–387, 1901.
> [16] E. W. Barnes. On the theory of the multiple gamma function. Trans. Cambridge Philos. Soc.,
> 19:374–425, 1904.

(Vignéras' [4]–[6] are the same three papers with slightly different years/pages: 1900,
358–381; 1901, 265–388; and vol. 19, 374–439. Where the project needs the *multiple* gamma
functions rather than $G$ alone, cite `mzbook2022` §5.2 — see §6.)

---

## 6. Vignéras 1979 — multiple gamma functions $\Gamma_n$

**Record (verified at source, Numdam, full text read).** M.-F. Vignéras, *L'équation
fonctionnelle de la fonction zêta de Selberg du groupe modulaire $\mathrm{PSL}(2,\mathbb Z)$*,
Astérisque **61** (1979), 235–249. Numdam id `AST_1979__61__235_0`; SMF, Journées Arithmétiques
de Luminy.

**Project claim.** `theorems/deformed_hierarchy.md:228–235` (Remark 0.8) and `:667–675`
(Remark D.1): the ladder is "$\Gamma_{k+1}(z+1)=\Gamma_{k+1}(z)/\Gamma_k(z)$, $\Gamma_1=\Gamma$,
of Vignéras (*Astérisque* **61** (1979) 235–249)", and "Vignéras' characterization of the
multiple gamma functions by $(-1)^{k+1}$-signed higher convexity".

**What the source actually says (verbatim, p. 239; typography reconstructed from the Numdam
scan, `£`/OCR artefacts silently repaired, mathematics unchanged).**

> **2.8 – Proposition :** Pour tout $n\ge1$, il existe une unique fonction $G_n(z)$ méromorphe
> telle que :
> (1) $G_n(z+1)=G_{n-1}(z)\,G_n(z)$ pour $z\in\mathbb C$
> (2) $G_n(1)=1$
> (3) pour $x>1$, $G_n(x)$ est indéfiniment dérivable et
> $\dfrac{d^{n+1}}{dx^{n+1}}\operatorname{Log}G_n(x)\ge0$
> (4) $G_0(z)=z$.
>
> On reconnaît la définition d'Artin de la fonction $\Gamma(x)$ pour $n=1$. On définit ainsi des
> fonctions gamma d'ordre $n$ en posant $\Gamma_n(z)=G_n(z)^{(-1)^n}$.

She adds that the proposition follows immediately from the **Dufresnoy–Pisot** theorem, which
supplies existence, uniqueness and the Weierstrass product simultaneously.

**Verdict: CONFIRMED-with-correction.** Three corrections, none affecting any mathematics
(Remark 0.8 and Remark D.1 are explicitly load-bearing nowhere):

1. **Title.** Add it. It is a *Selberg zeta* paper; the multiple gamma material is §2, and
   Proposition 2.8 sits on **p. 239**. Cite as "Vignéras, *L'équation fonctionnelle de la
   fonction zêta de Selberg du groupe modulaire $\mathrm{PSL}(2,\mathbb Z)$*, Astérisque **61**
   (1979), 235–249, Prop. 2.8 (p. 239)".
2. **Which recurrence is hers.** Vignéras' own normalization is the **$G$-ladder**
   $G_n(z+1)=G_{n-1}(z)G_n(z)$, $G_0(z)=z$, $G_n(1)=1$; the multiple gamma functions are then
   *defined* by the inversion $\Gamma_n(z)=G_n(z)^{(-1)^n}$. The division form
   $\Gamma_{k+1}(z+1)=\Gamma_{k+1}(z)/\Gamma_k(z)$ that the project quotes is the
   **Barnes/Marichal–Zenaïdi** normalization, not Vignéras' display. It is available verbatim
   from `mzbook2022` §5.2 (p. 43) — quoted in §2(c) above — where it is attributed to Barnes.
3. **Where the sign lives.** Vignéras' convexity condition is **unsigned** on $G_n$:
   $D^{n+1}\operatorname{Log}G_n\ge0$ for $x>1$. The $(-1)^{k+1}$ signs that Remark D.1
   attributes to her appear only after the inversion, i.e. on $\Gamma_n$; in that (Barnes/MZ)
   normalization the condition reads $(-1)^{p+1}D^{p+1}\ln\Gamma_p(x)\ge0$, `mzbook2022` §5.2.
   So the project's sentence is *true* but attributes the signed form to the wrong
   normalization.

**Bonus for Remark 0.8's "$e^{L_1}=\Gamma(\cdot+1)$, $e^{L_2}=G(\cdot+2)$" claim.** Vignéras
notes explicitly that $n=1$ **is** Artin's definition of $\Gamma$, and MZ show $G=1/\Gamma_2$
(book §10.5, verbatim: "The Barnes function $G:\mathbb R_+\to\mathbb R_+$ is the function
$G=1/\Gamma_2$ as defined in Section 5.2"). Both halves of the project's $k=1,2$ identification
are therefore now sourced; only the argument shifts ($\cdot+1$, $\cdot+2$) remain a matter of the
project's own normalization and are checked in `theorems/deformed_hierarchy.md` itself.

---

## 7. Corless–Gonnet–Hare–Jeffrey–Knuth 1996 — eqs. (4.20) and (4.22)

**Record (verified).** R. M. Corless, G. H. Gonnet, D. E. G. Hare, D. J. Jeffrey, D. E. Knuth,
*On the Lambert $W$ function*, Adv. Comput. Math. **5** (1996), no. 1, 329–359,
doi:10.1007/BF02124750. **Full text read at source** (the authors' distributed copy,
`cs.uwaterloo.ca/research/tr/1993/03/W.pdf`, whose header states: "The text below is the same as
that published in Advances in Computational Mathematics, Vol 5 (1996) 329 – 359, except for a
minor correction after equation (1.1). The pagination matches the published version until the
bibliography."). The repo's `corless1996` entry is correct as it stands.

**Project claims.** `theorems/complex_rank.md:198` — "The asymptotic form of $W_k$ is Corless et
al. 1996 eq. (4.20) **[CITED]**: $W_k(\zeta)=L_1+2\pi ik-L_2+o(1)$ with $L_1=\ln\zeta$,
$L_2=\ln(L_1+2\pi ik)$." `theorems/complex_rank.md:420` — Lemma 4.1 "equivalent to Corless et al.
1996 eq. (4.22)", with the normalization $\sigma_{\mathrm C}=\pm\sqrt{2(ez+1)}$.

**What the source says (verbatim, p. 350).**

> $$W_k(z)=\log z+2\pi ik-\log(\log z+2\pi ik)+\sum_{n=0}^{\infty}\sum_{m=1}^{\infty}c_{nm}\log^m(\log z+2\pi ik)(\log z+2\pi ik)^{-n-m}.\qquad(4.20)$$
> [Equation (4.20) corrected from original.]

and (p. 350, "Series expansions about the branch point"):

> If we put $p=+\sqrt{2(ez+1)}$ in $We^W=z$, and expand in powers of $1+W$, we obtain
> $\frac{p^2}2-1=We^{1+W}=-1+\sum_{k\ge1}\bigl(\frac1{(k-1)!}-\frac1{k!}\bigr)(1+W)^k$, (4.21)
> and then the series can be reverted to give
> $$W(z)=\sum_{\ell=0}^{\infty}\mu_\ell p^{\ell}=-1+p-\tfrac13p^2+\tfrac{11}{72}p^3+\cdots.\qquad(4.22)$$
> This series converges for $|p|<\sqrt2$.

Immediately above (4.20), the same page carries the $L_1=\operatorname{Log}z$, $L_2=\log\log z$
expansion (4.19).

**Verdict: CONFIRMED, both equations, verbatim.** (4.20) is exactly $W_k=L_1+2\pi ik-L_2+o(1)$
with the project's $L_1,L_2$; (4.22) is exactly the branch-point series in the project's
$\sigma_{\mathrm C}=p=\pm\sqrt{2(ez+1)}$ normalization, with the project's $-1+p-\tfrac13p^2$
head and $\psi'(0)=\sqrt{2e}$ consistent with $dW/dp|_0=1$, $p=\sqrt{2e}\,\sigma$.

**One correction worth carrying:** the authors' own note "[Equation (4.20) corrected from
original.]" means **the published Adv. Comput. Math. text of (4.20) contains a typo**. The
project quotes the corrected form. Recommend a `note` on `corless1996`, e.g.
`note = {Eq. (4.20) is quoted in the authors' corrected form; the published text has a typo,
flagged in the authors' distributed version}`, so that a referee checking the journal version is
not misled. The project's claim is unaffected because the leading terms — the only ones used —
are identical in both.

---

## 8. Webster 1997

**Record (verified twice, from the Marichal–Zenaïdi bibliographies, read at source).** There are
**two** Webster 1997 papers, and the project cites the right one:

> [98] R. Webster. Log-convex solutions to the functional equation $f(x+1)=g(x)f(x)$:
> $\Gamma$-type functions. J. Math. Anal. Appl., 209:605–623, 1997. (book bib; tutorial bib [19])
> [18] R. Webster. On the Bohr-Mollerup-Artin characterization of the gamma function. Rev. Anal.
> Numér. Théor. Approx., 26(1-2):249–258, 1997. (tutorial bib; book bib [97])

**Project claim.** `paper2/refs.bib:78–89` `webster1997` = the JMAA paper, vol. 209, no. 2,
605–623, doi:10.1006/jmaa.1997.5343. Used as the independent rediscovery of Krull's $p=1$
theorem in its multiplicative ($\Gamma$-type) form.

**What the sources say.** MZ tutorial, p. 5: "We observe that Theorem 1.6 was first proved in the
special case when $p=0$ by John [9]. It was also established in the case when $p=1$ by Krull
[10, 11] and then in its multiplicative version by Webster [18, 19]." MZ book §3.3: "the
uniqueness and existence result in the case when $p=1$ was established in the pioneering work of
Krull [54,55] and then independently by Webster [97,98] as a generalization of Bohr–Mollerup's
theorem." MZ book §10.2: "as Webster [98, p. 615] already observed, this [Askey's $q$-analogue] is
actually an immediate consequence of the uniqueness Theorem 3.1 in the special case when $p=1$."

**Verdict: CONFIRMED.** Author, title, journal, volume, pages and the role ("Bohr–Mollerup-type
theorem for Krull's equation, multiplicative form") are all confirmed. *Optional addition:* if
the project ever wants the Bohr–Mollerup–Artin half, that is the **second** Webster 1997 paper
(Rev. Anal. Numér. Théor. Approx. **26** (1–2), 249–258) — currently uncited, and a referee may
expect the pair.

---

## 9. Krull 1948 / 1949

**Record (verified twice, from both MZ bibliographies, read at source).**

> [54] W. Krull. Bemerkungen zur Differenzengleichung $g(x+1)-g(x)=\varphi(x)$. (German). Math.
> Nachr., **1**:365–376, 1948.
> [55] W. Krull. Bemerkungen zur Differenzengleichung $g(x+1)-g(x)=\varphi(x)$. II. (German).
> Math. Nachr., **2**:251–262, 1949.

**Project claim.** `paper2/refs.bib:91–102` `krull1949` = the part II paper, Math. Nachr. **2**,
no. 5, 251–262, 1949, doi:10.1002/mana.19490020503; and
`theorems/deformed_factorial.md:903–905` records both parts with exactly these volume/page data.

**Verdict: CONFIRMED.** Titles, journal, volumes, years and page ranges match exactly (the
project's German title, with the minus sign, is the correct one — the MZ *tutorial*'s rendering
"$g(x+1)\,g(x)='(x)$" is a PDF-extraction artefact, and the book's rendering carries the minus).
*Recommendation:* add the 1948 Part I as a second bib entry (`krull1948`) since
`theorems/deformed_factorial.md` and `theorems/wobble_selection.md` §8.6(iii) both cite the pair;
citing only Part II under the name "Krull 1948/49" is a mismatch a referee will notice.

---

## 10. Szekeres 1958

**Record (verified).** G. Szekeres, *Regular iteration of real and complex functions*, Acta Math.
**100** (1958), 203–258, doi:10.1007/BF02559539; open at Project Euclid
(`projecteuclid.org/euclid.acta/1485889052`) and at Springer. `theorems/third_strip.md:358`
already records this and states it was **read at source** by an earlier pass.

**Project claim.** `theorems/third_strip.md:350–358` and `theorems/third_strip_order.md:501–522`:
the $q\to1$ endpoint of the third-strip family is the Szekeres/Koenigs regular iterate of
$y\mapsto a^y$, "regular tetration in the sense of Szekeres".

**Verdict: CONFIRMED (record); content previously verified at source and not re-opened here.**
Bibliographic data is exact. `theorems/base_monotonicity.md:484` and `:564` cite the same paper
for regular iteration of real functions and parameter dependence — same record, no correction.

---

## 11. Kuczma 1965, and Kuczma 1968 pp. 163–174 (the third-strip Q4)

**Kuczma 1965 — record (verified).** M. Kuczma, *On convex solutions of Abel's functional
equation*, Bull. Acad. Polon. Sci. Sér. Sci. Math. Astronom. Phys. **13** (1965), 645–648;
**MR0199587**. Verified in the bibliography of S. Finch, *Abel's Functional Equation and
Interrelations*, arXiv:2503.00579v3 (18 Mar 2025), ref. [1], read at source. The paper itself is
not digitised; **content NOT obtained at source.**

**Project claim.** `theorems/third_strip.md:329–342` (Remark 3.4): "for concave
$f:(0,r)\to(0,\infty)$ with $0<f(x)<x$ **and $\lim_{x\to0^+}f(x)/x=1$**, $F\circ f=F+1$ has a
convex solution on $(0,r)$, unique up to an additive constant", quoted via Finch p. 1, and used
to argue that **Kuczma's theorem is the parabolic case** while Theorem 3.1 is hyperbolic.

**What Finch actually says (verbatim, arXiv:2503.00579v3, p. 1).**

> Let $f:(0,r)\to(0,\infty)$ be concave, where $0<r\le\infty$; assume that $f$ obeys
> $0<f(x)<x$ always and $\lim_{x\to0^+}\frac{f(x)}{x}=1$. The Abel equation $F(f(x))=F(x)+1$
> hence possesses a convex solution $F:(0,r)\to(-\infty,\infty)$, unique up to an additive
> constant. If $f$ is strictly increasing, then $F$ is strictly decreasing [1, 2, 3]. If $f$ is
> real analytic, then $F$ is real analytic as well [4].

**Verdict on the quotation: CONFIRMED.** The project's rendering of the statement, including the
decisive hypothesis $\lim_{x\to0^+}f(x)/x=1$, is word-for-word Finch's, and the provenance note
in Remark 3.4 ("quoted via S. Finch, arXiv:2503.00579v2, p. 1") is accurate — update the version
tag to **v3**, and note that Finch's statement carries the multiplicity of sources [1, 2, 3].

**Kuczma 1968 pp. 163–174 — the Q4 question: does that range hold a *hyperbolic*
($0<f'(0)<1$) convex-solution theorem?**

**Record (verified).** M. Kuczma, *Functional Equations in a Single Variable*, Monografie
Matematyczne **46**, PWN–Polish Scientific Publishers, Warszawa, 1968; **MR0228862**. Verified
in Finch's bibliography, ref. [2], and in the MZ book bibliography, ref. [60].

**Content: NOT ACCESSIBLE.** The book is not on the open web. Two Internet Archive scans exist
(`archive.org/details/functionalequati0000kucz` and `…0000mare`) but are lending-only and their
search-inside API is unreachable from this environment; Google Books has no preview (id
`V4hsAAAAMAAJ`).

**Strong indirect evidence, however — and it points to NO.** Two independent, verified data
points:

1. **Finch's ref. [2] is literally "M. Kuczma, Functional Equations in a Single Variable,
   Warszawa PWN-Polish Scientific Publishers, 1968, pp. 163–174; MR0228862"**, and he cites it
   — together with Kuczma 1965 [1] and KCG 1990 [3] — as the joint support for the **parabolic**
   statement quoted above, the one whose hypothesis is $\lim_{x\to0^+}f(x)/x=1$. The page range
   `163–174` in the project's Q4 therefore comes from *Finch's own citation for the parabolic
   theorem*: it is the book's treatment of that same result, not evidence of a separate
   hyperbolic one.
2. Finch's KCG 1990 pages, **pp. 67, 69–74, 93**, sit inside the range
   `theorems/third_strip.md` already identifies (KCG Ch. 2, pp. 51–95), so the three references
   are cited as one coherent body of parabolic convex-solution theory.

Independently, the MZ book §3.3 cites the *same* Kuczma 1968 for the **difference-equation**
material at **pp. 114–118** (Krull's result presented and revisited) and **pp. 118–121**
(attempts at general $p$) — a different, earlier part of the book. So the two page ranges that
the literature actually attaches to Kuczma 1968 are 114–121 (Krull's equation) and 163–174
(Abel/parabolic convex solutions); neither is advertised as hyperbolic.

**Verdict: NOT ACCESSIBLE (direct); indirect evidence CONSISTENT with the project's reading and
mildly against a hyperbolic theorem at those pages.** Recommend rewriting the Q4 hedge from
"may hold a hyperbolic version" to "is the book's treatment of the *same parabolic* theorem
(it is Finch's citation for exactly that statement); a hyperbolic version is not advertised
anywhere in the literature that cites this book, but the pages were not opened." Do **not**
upgrade Q4 to closed — the pages remain unread.

---

## 12. Re-confirmations (previously verified by referee rounds; records re-checked 2026-08-26)

| Source | Record as re-verified | Where checked | Verdict |
|---|---|---|---|
| **Bronstein–Corless–Davenport–Jeffrey 2008** | *Algebraic properties of the Lambert $W$ function from a result of Rosenlicht and of Liouville*, Integral Transforms Spec. Funct. **19** (2008), no. 10, 709–712, doi:10.1080/10652460802332342 | Semantic Scholar DOI record (journal, vol. 19, pp. 709–712, 2008) | **CONFIRMED** — matches `theorems/inverse_structure.md:603–606` exactly |
| **Ritt 1925** | J. F. Ritt, *Elementary functions and their inverses*, Trans. Amer. Math. Soc. **27** (1925), no. 1, 68–90, doi:10.1090/S0002-9947-1925-1501299-9; free AMS PDF `S0002-9947-1925-1501299-9.pdf`; JSTOR 1989165 | AMS journal archive + JSTOR record | **CONFIRMED** — matches `theorems/third_superroot_transcendence.md:75–76, 905` exactly. *Optional:* add the DOI, which the repo omits |
| **Rosenlicht 1969** | M. Rosenlicht, *On the explicit solvability of certain transcendental equations*, Publ. Math. Inst. Hautes Études Sci. **36** (1969), 15–22, doi:10.1007/BF02684595 | Numdam item `PMIHES_1969__36__15_0`, read at source | **CONFIRMED** — matches `theorems/third_superroot_transcendence.md:444, 900` exactly |
| **Dudko–Sauzin 2014** | A. Dudko, D. Sauzin, *The resurgent character of the Fatou coordinates of a simple parabolic germ*, C. R. Math. Acad. Sci. Paris **352** (2014), no. 3, 255–261, doi:10.1016/j.crma.2013.12.005; preprint arXiv:1307.8093 | Semantic Scholar DOI record | **CONFIRMED** — matches `paper/refs.bib:257–266`. Note the record carries an online-first year of **2013** while the issue is **2014**; the repo's `year = {2014}` (issue year) is the correct citation form, and the bib key `dudko2013fatou` is harmless |

---

## 13. What could not be obtained

| Item | Why | Consequence |
|---|---|---|
| **Moak 1980**, full text | Springer paywall (IdP redirect loop); the EuDML-linked GDZ scan `GDZPPN002550148` would not resolve | Theorem statements recovered at theorem-number granularity from El-Guindy–Mansour arXiv:1309.4585; the "log-convexity fails" clause remains unsourced |
| **Niven–Suyari 2009**, any text beyond the abstract | Closed access; Unpaywall `is_oa:false`, no OA location; no arXiv preprint; ScienceDirect 403 | **The third axiom is still unknown**; `theorems/deformed_factorial.md`'s open action stands |
| **Kuczma 1968**, pp. 163–174 | Book not on the open web; Internet Archive copies lending-only and their search API unreachable; no Google Books preview | Q4 of `theorems/third_strip.md` §10 stays open, but the indirect evidence (§11) points to "parabolic, same theorem" |
| **Kuczma 1965**, full text | Bull. Acad. Polon. Sci. vol. 13 not digitised | Statement quoted via Finch, which is now verified verbatim |
| **Barnes 1900**, full text | Quart. J. Pure Appl. Math. vol. 31 not on the open web | Only the bibliographic record is used by the project; that is confirmed |

---

## 14. PATCH LIST

**Read this first.** Nothing in this section changes any mathematics; every item is a
provenance label, a bibliographic field, or an attribution clause. **Line numbers are as of
2026-08-26 after workstream A1's header-pointer pass** (that pass shifted every theorem file by
+2 lines); each row therefore also carries an **anchor string** to grep for, which is stable.
Patches are for the **lead** to apply.

### 14.1 The nine `[CITED-unverified]` sites in `theorems/deformed_hierarchy.md`

| # | file:line | anchor | recommended label | wording correction |
|---|---|---|---|---|
| P1 | `theorems/deformed_hierarchy.md:10` | `**[CITED-unverified]** = attributed to a source` | **keep** | Legend line, not a citation. No change. |
| P2 | `theorems/deformed_hierarchy.md:66` | `**[CITED-unverified** — the Moak content is a publisher/secondary summary` | → **`[CITED]`** | Replace the parenthesis with: "(Moak 1980, Thms 1 and 2 — conditions verified at theorem-number granularity via El-Guindy–Mansour, arXiv:1309.4585, p. 2; the Aequationes full text was not obtained, see `literature/citation_verification.md` §3; MZ book Remark 10.3, verbatim there)". Drop "and must be checked at source before submission". |
| P3 | `theorems/deformed_hierarchy.md:164` | `4. $\lambda_1(x)=(x-1)\ln\Gamma(x)-\ln G(x)$` | → **`[CITED]` + `[NUMERICAL]`** | Replace "(classical Lerch–Barnes relation …; I could not open a primary source)" with "(equivalent to Marichal–Zenaïdi, `mzbook2022`, eq. (10.12), p. 183, read at source; classically the Lerch–Barnes relation $\zeta'(-1,x)=\zeta'(-1)-\ln G(x)+(x-1)\ln\Gamma(x)$)". Keep the numerical confirmation. **Before quoting (10.12) itself, re-check its leading rational coefficient in the published PDF** — text extraction dropped it here. |
| P4 | `theorems/deformed_hierarchy.md:204` | `**[CITED-unverified + NUMERICAL]**; the rest is **[PROVED]**` | → **`[CITED + NUMERICAL]`** | Consequential on P3 only. |
| P5 | `theorems/deformed_hierarchy.md:228` | `**Remark 0.8 (relation to the multiple gamma functions).**` | → **`[CITED]`** | Three fixes (§6): (a) give Vignéras' title — *L'équation fonctionnelle de la fonction zêta de Selberg du groupe modulaire $\mathrm{PSL}(2,\mathbb Z)$*, Astérisque **61** (1979) 235–249, **Prop. 2.8, p. 239**; (b) the recurrence $\Gamma_{k+1}(z+1)=\Gamma_{k+1}(z)/\Gamma_k(z)$, $\Gamma_1=\Gamma$ is the **Barnes/Marichal–Zenaïdi** normalization (`mzbook2022` §5.2, p. 43, verbatim) — Vignéras' own display is $G_n(z+1)=G_{n-1}(z)G_n(z)$, $G_n(1)=1$, $G_0(z)=z$, with $\Gamma_n=G_n^{(-1)^n}$; (c) delete "**I could not open either page**" — both are now open. Keep "used nowhere below". |
| P6 | `theorems/deformed_hierarchy.md:667` | `**Remark D.1 (prior art at $q=1$).**` | → **`[CITED]`** | Delete "**I could not open the specific chapter/page**" and "also unverified at source". Barnes' $G$ at order $2$ is `mzbook2022` Example 1.6 (p. 12) and §10.5 (pp. 183–184), both quoted in §2(b). For the signed higher convexity write: "$(-1)^{p+1}D^{p+1}\ln\Gamma_p\ge0$ (`mzbook2022` §5.2); Vignéras states the unsigned form $D^{n+1}\log G_n\ge0$ on the $G$-normalization (Prop. 2.8)". |
| P7 | `theorems/deformed_hierarchy.md:798` | `\| **Lem. 0.6(4)**: $\lambda_1=(x-1)\ln\Gamma-\ln G$ \|` | → **`CITED` + `NUMERICAL`** | Change the "source" cell from "classical Lerch–Barnes identity" to "`mzbook2022` eq. (10.12)". |
| P8 | `theorems/deformed_hierarchy.md:800` | `\| **Rem. 0.8**: $e^{L_k}$ = Barnes/Vignéras multiple gamma \|` | → **`CITED`** | Source cell → "`mzbook2022` §5.2 (Barnes normalization); Vignéras Prop. 2.8 ($G$-normalization)". |
| P9 | `theorems/deformed_hierarchy.md:813` | `\| **Rem. D.1**: attribution of the classical order to MZ book / Vignéras \| page not opened \|` | → **`CITED`** | Source cell "page not opened" → "`mzbook2022` Ex. 1.6, §10.5 (order $2$ for Barnes' $G$); §5.2 (signed convexity)". |

### 14.2 `theorems/super_root_path.md` — three sites, one real bibliographic error

| # | file:line | anchor | recommended label | wording correction |
|---|---|---|---|---|
| P10 | `theorems/super_root_path.md:16` | `**[CITED-unverified]** classical attribution for Euler's tower` | → **`[CITED-with-corrected-record]`**, or plain **`[CITED]`** if the label set has no such value | Status-line echo of P11. |
| P11 | `theorems/super_root_path.md:105` | `**Convergence range [CITED-unverified].**` | → **`[CITED]`** for the Euler half; keep **`[CITED-unverified]`** for the Eisenstein half | **Year error.** The Euler Archive record (E489, `scholarlycommons.pacific.edu/euler-works/489`) gives: *De formulis exponentialibus replicatis*, **Acta Academiae Scientiarum Imperialis Petropolitanae**, volume **1777:I**, volume year **1777**, **published 1778**, pp. **38–60**; presented to the St. Petersburg Academy 12 June 1777; the archive's own summary records that Euler "determines that the critical value seems to be at $r=e^{1/e}\approx1.44467$", answering a question of **Condorcet**. The repo currently reads "Acta Acad. Sci. Petropolitanae **1** (1778, publ. 1783)" — **the publication year 1783 is wrong** (it is 1778) and the volume year is 1777, not 1778. Also add the Condorcet provenance, which strengthens the attribution. The **Eisenstein 1844** half was *not* verified; it is usually cited as J. Reine Angew. Math. (Crelle) **28** (1844), 49–52, but this pass could not confirm the volume/pages — keep it flagged. |
| P12 | `theorems/super_root_path.md:111` | `so the attribution — not the mathematics — is tagged **[CITED-unverified]**` | → split | Reword to: "the Euler attribution and record are now verified at the Euler Archive (E489); the Eisenstein lower-endpoint attribution remains **[CITED-unverified]**". |

### 14.3 `theorems/self_root.md` — three sites, all now verifiable

| # | file:line | anchor | recommended label | wording correction |
|---|---|---|---|---|
| P13 | `theorems/self_root.md:282` | `**[CITED-unverified]** (bibliographic data from a web search; … the page range was not verified` | → **`[CITED]`** | **Page range now verified.** Mező–Baricz, *On the generalization of the Lambert $W$ function*, Trans. Amer. Math. Soc. **369** (2017), **7917–7934**, doi:10.1090/tran/6911 — confirmed against the AMS DOI record. Delete the entire parenthetical caveat. |
| P14 | `theorems/self_root.md:289` | `065802 (arXiv:1505.01555), and Scott–Mann–Martinez (2006). **[CITED-unverified]**` | → **`[CITED]`** for Mező–Keady; **keep `[CITED-unverified]`** for Scott–Mann–Martinez | Mező–Keady, *Some physical applications of generalized Lambert functions*, **Eur. J. Phys. 37** (2016) 065802, doi:10.1088/0143-0807/37/6/065802, arXiv:1505.01555 — title, authors, journal, volume and arXiv id all confirmed at the DOI record. Scott–Mann–Martinez (2006) carries no journal/volume/pages in the repo at all: either complete it (AAECC **17** (2006) 41–47 is the usual reference — **not checked here**) or drop it. |
| P15 | `theorems/self_root.md:293` | `(da Silva et al., *Physica A* **525** (2019) 164–170). It deforms the *exponential*` | **keep `[CITED-unverified]`** | Out of scope of this pass; not checked. Flag for a later round. |

### 14.4 `theorems/third_superroot_transcendence.md` — three sites

| # | file:line | anchor | recommended label | wording correction |
|---|---|---|---|---|
| P16 | `theorems/third_superroot_transcendence.md:660` | `*Contributions to Algebra* (Academic Press, 1977), 329–342 **[CITED-unverified]**` | → **`[CITED — record verified; content unverified]`** | The record is standard and now corroborated: Rosenlicht & Singer, *On elementary, generalized elementary, and Liouvillian extension fields*, in **Contributions to Algebra (a collection of papers dedicated to Ellis Kolchin)**, Academic Press, New York, 1977, **329–342**. Add the subtitle; keep the content caveat. |
| P17 | `theorems/third_superroot_transcendence.md:923` | `no. 2, 673–688. Records verified; content **[CITED-unverified]**` | **keep** | Prelle–Singer / Singer content genuinely not read. No change. |
| P18 | `theorems/third_superroot_transcendence.md:928` | `Academic Press (1977), 329–342. **[CITED-unverified]**; record not verified.` | → **`[CITED-unverified]`; record verified** | Change "record not verified" to "record verified 2026-08-26 (§14.4 P16); content not read". |

### 14.5 `paper2/refs.bib:232` and the `.bib` files

| # | file:line | anchor | recommended action |
|---|---|---|---|
| P19 | `paper2/refs.bib:232` | `% of e^{L_k} with the Barnes/Vigneras multiple gamma functions [CITED-unverified].  The paper` | Update the comment: the identification is now **CITED** — `mzbook2022` §5.2 and Vignéras Prop. 2.8; and **add a `vigneras1979` entry** with the title (see P5), since the comment names her but no entry exists. |
| P20 | `paper2/refs.bib` (`barnes1900`) | `year    = {1900},` | Optional: add `note = {Volume 31 is dated 1899 in several standard bibliographies (Vign\'eras 1979; Vakeroudis--Yor 2009)}`, or set `year = {1899--1900}`. Author/title/journal/volume/pages are confirmed. |
| P21 | `paper/refs.bib` and `paper2/refs.bib` (`corless1996`) | `doi     = {10.1007/BF02124750}` | Add `note = {Eq.~(4.20) is quoted in the authors' corrected form; the published text carries a typographical error, flagged in the authors' distributed version}`. |
| P22 | `paper2/refs.bib` (`krull1949`) | `@article{krull1949,` | **Add a second entry `krull1948`**: Krull, *Bemerkungen zur Differenzengleichung $g(x+1)-g(x)=\varphi(x)$*, Math. Nachr. **1** (1948), 365–376. `theorems/deformed_factorial.md` and `theorems/wobble_selection.md` §8.6(iii) cite the pair; citing only Part II under the name "Krull 1948/49" is a mismatch. |
| P23 | `theorems/third_superroot_transcendence.md` (Ritt) / `refs.bib` | `Trans. Amer. Math. Soc. **27** (1925), no. 1, 68–90` | Optional: add `doi = {10.1090/S0002-9947-1925-1501299-9}` (JSTOR 1989165). Record otherwise exact. |

### 14.6 Sites that are **not** labelled `[CITED-unverified]` but that this pass changes

| # | file:line | anchor | recommended action |
|---|---|---|---|
| P24 | `theorems/deformed_factorial.md:506–507` (Rem. G.3 header, currently `**[CITED — Marichal–Zenaïdi half verbatim; Moak half NOT yet verified at source]**`) | `Marichal–Zenaïdi half verbatim; Moak half NOT yet verified` | → **`[CITED]`**. Rewrite the Moak sentence to the wording in §3 of this memo: attribute **Theorems 1 and 2** with the two conditions $D^3\ln f\le0$ / $D^2\ln f\ge\ln q$, and replace "log-convexity … no longer force $f=\Gamma_q$" with "conditions strictly stronger than the log-convexity that suffices for $0<q<1$ (Askey)" — **that failure clause is the one thing no accessible source states.** |
| P25 | `theorems/deformed_factorial.md:515–517` (the `**Caveat, from research/prior_art_round2.md:**` block) | `the Moak content above is a publisher/secondary summary` | Replace "publisher/secondary summary" with "El-Guindy–Mansour, arXiv:1309.4585, p. 2, which cites Moak by theorem number"; keep "the full text was not retrieved". |
| P26 | `paper2/sections/sharpness.tex:128–144` (Remark `sec:rem-moak`) | `we were unable to obtain the full text of \cite{moak1980}` | **Keep the honesty note** but upgrade it: "we were unable to obtain the full text of \cite{moak1980}; the two sufficient conditions quoted above are as stated in \cite[Thm.~1.2]{elguindy2013}, which attributes them to \cite[Thms.~1 and 2]{moak1980}, and the order-two reading is \cite[Rem.~10.3]{mzbook2022}, quoted at source." Also soften the "no longer forces" clause exactly as in P24. **New bib entry needed**: `elguindy2013` = A. El-Guindy, Z. Mansour, *Functional definitions for $q$-analogues of Eulerian functions and applications*, arXiv:1309.4585. |
| P27 | `theorems/deformed_factorial.md:901–902` (the Niven–Suyari open action) | `**Open action:** obtain Niven–Suyari 2009 and check their third axiom` | Keep the action **open**, but record why it is hard: "closed access (Elsevier), no arXiv preprint, no OA copy (Unpaywall: none); requires a ScienceDirect subscription or interlibrary copy — see `literature/citation_verification.md` §4." |
| P28 | `theorems/third_strip.md:341` (Rem. 3.4 provenance) | `quoted via S. Finch, arXiv:2503.00579v2, p. 1` | Bump **v2 → v3** (18 Mar 2025); the quotation is verified word-for-word against v3, p. 1. Note that Finch cites the statement to **[1,2,3] jointly** = Kuczma 1965, Kuczma 1968 **pp. 163–174**, and KCG 1990 **pp. 67, 69–74, 93**. Add `MR0199587` for Kuczma 1965 and `MR0228862` for the 1968 book. |
| P29 | `theorems/third_strip.md:342` and `:717–719` (Q4) | `**Kuczma 1968, pp. 163–174 could not be accessed** and may hold a hyperbolic version` | Rewrite: "Kuczma 1968, pp. 163–174 could not be accessed. That page range is **Finch's own citation for the parabolic statement** ($\lim_{x\to0^+}f(x)/x=1$), alongside Kuczma 1965 and KCG 1990, so it is most likely the book's treatment of the *same* theorem; no source advertises a hyperbolic version there. **Q4 remains open** — the pages were not opened." Independently, MZ (`mzbook2022` §3.3) cite the same book at **pp. 114–118 and 118–121** for the *difference-equation* material, a different part. |
| P30 | `theorems/complex_rank.md:198` and `:420` | `Corless et al. 1996 eq. (4.20)` / `eq. (4.22)` | **No label change — both are `[CITED]` and now verified verbatim** (§7). Optionally add "(quoted in the authors' corrected form; see the note on `corless1996`)" at line 198, per P21. |

**Count: 30 patch items**, of which **19** are the `[CITED-unverified]` occurrences enumerated by
the card's grep and **11** are consequential corrections at sites carrying other labels.
**Label upgrades to `[CITED]`: 12** (P2, P3, P4, P5, P6, P7, P8, P9, P11-Euler-half, P13,
P14-Mező–Keady-half, P24). **Downgrades: none.** **Genuine factual corrections: 4** — the Euler
E489 publication year (P11), the Vignéras normalization/sign attribution (P5, P6), the
Moak "log-convexity fails" clause (P24, P26), and the missing `krull1948` entry (P22).
**Still open after this pass: 3** — the Niven–Suyari third axiom (P27), Kuczma 1968 pp. 163–174
(P29), and the Eisenstein 1844 lower-endpoint record (P11).
