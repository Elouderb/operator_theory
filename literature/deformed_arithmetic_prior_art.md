# Deformed-arithmetic prior art: Tsallis / Borges, Kaniadakis, Naudts, and the comparison with Construction A

**Card:** c88e0d9b
**Date:** 2026-08-25
**Scope:** the nonextensive-statistics deformed-arithmetic literature identified as missing in `review_2026-08-25.md` §4b, verified and compared against Construction A.
**Numerics:** `tests/deformed_arithmetic_families.py`, `tests/test_families_compare.py` (mpmath, 30 digits). All numbers quoted below come from a run of that suite.

Every bibliographic field below was checked against the Crossref record for the item. Primary sources were read in full (arXiv e-prints for Borges, Nivanen et al., Kaniadakis, Naudts; the published PDF for Crespo–Montáns), so the formulas quoted are taken from the papers, not from secondary summaries. **Where a DOI could not be confirmed it is marked `DOI: not confirmed`.**

---

## 1. Verified source-ledger entries (checkpoint Part XXXVIII format)

### Tsallis, Constantino

“Possible generalization of Boltzmann-Gibbs statistics.”

Journal of Statistical Physics 52(1–2), 1988, pp. 479–487.

DOI:

https://doi.org/10.1007/BF01016429

Role:

- origin of the nonextensive entropic index \(q\);
- the source from which the \(q\)-logarithm / \(q\)-exponential family descends.

Note: the \(q\)-logarithm \(\ln_q x=(x^{1-q}-1)/(1-q)\) itself is first written down in
C. Tsallis, *Química Nova* **17** (1994) 468 (cited as ref. [9] by Borges 2004). **DOI: not confirmed** — no Crossref record located for that item.

---

### Nivanen, L.; Le Méhauté, A.; Wang, Q. A.

“Generalized algebra within a nonextensive statistics.”

Reports on Mathematical Physics 52(3), 2003, pp. 437–444.

DOI:

https://doi.org/10.1016/S0034-4877(03)80040-X

Preprint: arXiv:math-ph/0303061

Role:

- generalizes all four elementary operations (addition, subtraction, product, division) from the deformed logarithm/exponential;
- establishes associativity, commutativity and existence of neutral elements for the generalized operators;
- shows that **distributivity and the opposite element fail** in the generalized algebra;
- independent and near-simultaneous with Borges 2004 (acknowledged by Borges).

---

### Borges, Ernesto P.

“A possible deformed algebra and calculus inspired in nonextensive thermostatistics.”

Physica A: Statistical Mechanics and its Applications 340(1–3), 2004, pp. 95–101.

DOI:

https://doi.org/10.1016/j.physa.2004.03.082

Preprint: arXiv:cond-mat/0304545

Corrigenda: Physica A 581 (2021) 126206, https://doi.org/10.1016/j.physa.2021.126206

Role:

- **the closest architectural precedent for Parts V and XXVII of the checkpoint**;
- defines \(q\)-sum \(x\oplus_q y=x+y+(1-q)xy\), \(q\)-difference, \(q\)-product \(x\otimes_q y=[x^{1-q}+y^{1-q}-1]_+^{1/(1-q)}\), \(q\)-quotient, \(q\)-derivative and \(q\)-integral — i.e. the whole “hierarchy-adapted calculus” program with a power-law generator path instead of a linear one;
- defines the **\(q\)-power** \(x^{\otimes n}=[n x^{1-q}-(n-1)]_+^{1/(1-q)}=\ln_q^{-1}(n\ln_q x)\), the exact analogue of the checkpoint’s second-strip \(M_q=\Phi_q^{-1}(b\Phi_q(a))\);
- explicitly flags the **same structural fork as §9/§31–§32**: the iterated \(q\)-sum gives a *different*, non-commutative product \(\odot_q\) with \(n\odot_q x\neq x\odot_q n\).

---

### Kaniadakis, G.

“Non-linear kinetics underlying generalized statistics.”

Physica A: Statistical Mechanics and its Applications 296(3–4), 2001, pp. 405–425.

DOI:

https://doi.org/10.1016/S0378-4371(01)00184-4

Role:

- introduces the \(\kappa\)-deformation and the \(\kappa\)-entropy;
- first of the two papers Borges names as the inspiration for his own deformed calculus.

---

### Kaniadakis, G.

“Statistical mechanics in the context of special relativity.”

Physical Review E 66(5), 2002, article 056125.

DOI:

https://doi.org/10.1103/PhysRevE.66.056125

Preprint: arXiv:cond-mat/0210467

Role:

- §II.B **“Deformed algebra”**: defines \(\kappa\)-sum and \(\kappa\)-product through \((x\oplus y)_{\{\kappa\}}=x_{\{\kappa\}}+y_{\{\kappa\}}\) and \((x\otimes y)_{\{\kappa\}}=x_{\{\kappa\}}\,y_{\{\kappa\}}\) with \(x_{\{\kappa\}}=\kappa^{-1}\operatorname{arcsinh}(g(\kappa x))\);
- proves \((\mathbb R,\oplus,\otimes)\) is an **abelian field isomorphic to \((\mathbb R,+,\cdot)\)** — the transported-field branch, i.e. the checkpoint’s \(B_q\), not \(A_q\);
- the \(\kappa\)-sum \(x\oplus y=x\sqrt{1+\kappa^2y^2}+y\sqrt{1+\kappa^2x^2}\) is defined **on all of \(\mathbb R\)**, negatives and zero included;
- the number-level \(\kappa\)-product has a **moving neutral element** \(I=1^{\{\kappa\}}=\sinh\kappa/\kappa\);
- Eq. (2.41) already exhibits a *whole class* of deformed logarithms parametrized by an arbitrary generator \(g\);
- also gives the \(\kappa\)-derivative \(df/d x_{\{\kappa\}}\) and \(\kappa\)-power \(f^{\otimes r}=\exp_{\{\kappa\}}(r\ln_{\{\kappa\}}f)\).

---

### Kaniadakis, G.; Scarfone, A. M.

“A new one-parameter deformation of the exponential function.”

Physica A: Statistical Mechanics and its Applications 305(1–2), 2002, pp. 69–75.

DOI:

https://doi.org/10.1016/S0378-4371(01)00642-2

Role:

- companion one-parameter deformation;
- the third of the three Kaniadakis references Borges builds on.

---

### Kaniadakis, G.; Lissia, M.; Scarfone, A. M.

“Two-parameter deformations of logarithm, exponential, and entropy: A consistent framework for generalized statistical mechanics.”

Physical Review E 71(4), 2005, article 046128.

DOI:

https://doi.org/10.1103/PhysRevE.71.046128

Role:

- the \((\kappa,r)\) two-parameter deformed logarithm/exponential and the induced \((\kappa,r)\)-algebra;
- shows the deformation families form a two-parameter surface rather than a curve — directly relevant to §96 (“Is \(\Phi_q\) canonical?”).

Companion: Kaniadakis, Lissia, Scarfone, “Deformed logarithms and entropies”, Physica A 340(1–3), 2004, pp. 41–49, https://doi.org/10.1016/j.physa.2004.03.075.

---

### Naudts, Jan

“Deformed exponentials and logarithms in generalized thermostatistics.”

Physica A: Statistical Mechanics and its Applications 316(1–4), 2002, pp. 323–334.

DOI:

https://doi.org/10.1016/S0378-4371(02)01018-X

Preprint: arXiv:cond-mat/0203489

Role:

- **the general theory of which every family in this ledger is a special case**;
- axiomatizes the deformed logarithm: (B1) strictly increasing and concave on \((0,\infty)\); (B2) \(\ln_\kappa(1)=0\); (B3) \(\int_0^1\ln_\kappa\) finite;
- introduces the *deduced* logarithm \(\omega_\kappa(x)=(x-1)F_\kappa(0)-xF_\kappa(1/x)\).

Companion (the \(\varphi\)-logarithm in its final form, \(\ln_\varphi(u)=\int_1^u dv/\varphi(v)\)):

Naudts, “Generalized thermostatistics based on deformed exponential and logarithmic functions”, Physica A 340(1–3), 2004, pp. 32–40, https://doi.org/10.1016/j.physa.2004.03.074.

Book:

Naudts, *Generalised Thermostatistics*, Springer London, 2011, https://doi.org/10.1007/978-0-85729-355-8.

---

### Abe, Sumiyoshi

“A note on the \(q\)-deformation-theoretic aspect of the generalized entropies in nonextensive physics.”

Physics Letters A 224(6), 1997, pp. 326–330.

DOI:

https://doi.org/10.1016/S0375-9601(96)00832-8

Role:

- connects Jackson’s dilation \(q\)-derivative to nonextensive entropy;
- the reference Borges explicitly distinguishes his own translation-type \(q\)-derivative from. Useful for §78: there are **two** unrelated “\(q\)-derivatives” in the literature and the checkpoint’s is neither of them.

---

### Umarov, Sabir; Tsallis, Constantino; Steinberg, Stanly

“On a \(q\)-Central Limit Theorem Consistent with Nonextensive Statistical Mechanics.”

Milan Journal of Mathematics 76(1), 2008, pp. 307–328.

DOI:

https://doi.org/10.1007/s00032-008-0087-y

Role:

- the \(q\)-algebra put to analytic work (\(q\)-Fourier transform, \(q\)-CLT);
- evidence that the deformed-arithmetic architecture supports real theorems, which is the standard a paper on Construction A will be held to.

---

### Corless, R. M.; Jeffrey, D. J.

“The Wright \(\omega\) Function.”

In: *Artificial Intelligence, Automated Reasoning, and Symbolic Computation* (AISC/Calculemus 2002), Lecture Notes in Computer Science / LNAI 2385, Springer, 2002, pp. 76–89.

DOI:

https://doi.org/10.1007/3-540-45470-5_10

Role:

- \(\omega(z)\) is defined by \(\omega+\ln\omega=z\) — **exactly the equation solved by \(\Phi_q^{-1}\)**;
- verified identity (numerically confirmed to 20 digits): \(\Phi_q^{-1}(s)=\alpha^{-1}\omega\!\left(s/q+\ln\alpha\right)\), and at \(q=1/2\), \(\Phi_{1/2}^{-1}(s)=\omega(2s)\);
- gives the branch-continuity machinery the checkpoint will need for §98/Q16, in a form with fewer discontinuities than \(W\).

---

### Burgin, Mark; Czachor, Marek

*Non-Diophantine Arithmetics in Mathematics, Physics and Psychology.*

World Scientific, 2020.

DOI:

https://doi.org/10.1142/11665

Role:

- the same conjugacy architecture pushed to arbitrary bijections \(f:X\to\mathbb R\), with the induced non-Newtonian calculus;
- the broadest umbrella under which \(A_q\) sits; cite alongside Grossman–Katz so the generality of the architecture is acknowledged up front.

---

### Nixon, James David (JmsNxn)

*Analytically Interpolating Addition, Multiplication, and Exponentiation.*

Tetration Forum manuscript, 24 June 2022 (non-peer-reviewed).

URL:

https://www.tetrationforum.org/attachment.php?aid=1748

DOI: not applicable (forum manuscript).

Role:

- **directly competing prior art for the addition→multiplication→exponentiation interpolation**, more specific than the §87 thread the checkpoint currently cites;
- defines the “modified Bennet operators” \(x[s]y=\exp^{\circ s}_{y^{1/y}}\!\left(\log^{\circ s}_{y^{1/y}}(x)+y\right)\), which hit \(x+y\), \(xy\), \(x^y\) at \(s=0,1,2\) in a *single* analytic family;
- solves the Goodstein functional equation \(x\langle s\rangle(x\langle s+1\rangle y)=x\langle s+1\rangle(y+1)\) perturbatively about the first-order approximation;
- restricted to \(x,y>e\), so \(2[s]2\) is outside its domain — this construction cannot be tested against the invariant locus at all.

---

## 2. Comparison table

Numbers in the “preserves \((a-1)(b-1)=1\)?” column are the values of the operation at the midpoint of its parameter range, from `tests/test_families_compare.py`. Targets are \(A(2,2)=4\) and \(A(3,1.5)=4.5\).

| | **Construction A** \(A_q\) | **Tsallis / Borges** \(\otimes_q\) | **Kaniadakis** \(\otimes_\kappa\) | **Naudts** \(\varphi\)-log framework | **Urban** addiplication | **Crespo–Montáns** \(H_{3/2}\) | **Bennett / non-Newtonian** |
|---|---|---|---|---|---|---|---|
| **Generator / path** | \(\Phi_q=(1-q)x+q\ln x\); **linear in \(q\)** in function space | \(\ln_q x=\frac{x^{1-q}-1}{1-q}\); power path | \(\ln_\kappa x=\frac{x^\kappa-x^{-\kappa}}{2\kappa}=\frac{\sinh(\kappa\ln x)}{\kappa}\) | \(\ln_\varphi u=\int_1^u\frac{dv}{\varphi(v)}\), \(\varphi>0\) increasing (arbitrary) | \(\exp^{\circ -n}\); fractional iterate of \(\exp\) | none — built from means: \(m_{3/2}=\mathrm{agm}\) | \(\exp^{\circ -t}\) applied to \(\times\); Grossman–Katz generator \(\alpha\) |
| **Endpoints** | \(q\to0^+:\ a+b\)  \(q\to1^-:\ ab\) | \(q\to0:\ a+b-1\)  \(q\to1:\ ab\) | \(\kappa\to0:\ ab\); no additive end at all | whatever \(\varphi\) gives; always \(\to ab\) when \(\varphi(t)=t\) | \(n=0:\ a+b\)  \(n=1:\ ab\) (exact) | \(r=1:\ a+b\), \(r=2:\ ab\) by definition; only \(r=3/2\) constructed | \(t=0:\ ab\)  \(t=1:\ e^{\ln a\ln b}\) |
| **Associative?** | **yes** (err \(0\)) | yes (err \(0\)) | yes (err \(8\!\times\!10^{-30}\)) | yes for every \(\varphi\) | yes (err \(3\!\times\!10^{-30}\)) with a fixed scheme | **no** (err \(1.78\!\times\!10^{-2}\)) | yes (err \(0\)) |
| **Commutative?** | yes | yes | yes | yes | yes | yes | yes |
| **Identity** | **moving**, closed form \(e_q=W(\alpha)/\alpha\): \(0\to\Omega\to1\); \(e_{1/2}=\Omega=0.567143290409784\) | **fixed at 1** for every \(q\) (\(\ln_q1=0\)) | **fixed at 1** for every \(\kappa\); but the *field* product \((x\otimes y)_{\{\kappa\}}=x_{\{\kappa\}}y_{\{\kappa\}}\) has moving \(I=\sinh\kappa/\kappa\) (\(1.0104,1.0422,1.0964\) at \(\kappa=.25,.5,.75\)) | **fixed at 1** — forced by Naudts axiom (B2) \(\ln_\varphi(1)=0\) | **moving** \(e_n=\exp^{\circ n}(0)\), \(0\to1\); scheme-dependent (\(0.25/0.5/0.75\) linear base vs \(0.189/0.414/0.682\) smooth base) | **moving**, \(\varepsilon_{3/2}=\mathrm{agmo}(2,4)=0.703051938142618\) (reproduces their published \(0.70305193814261\)) | **moving** \(e_t=\exp^{\circ t}(1)\), \(1\to e\) (\(1.2840,1.6487,2.1170\)) |
| **Domain** | \(a,b>0\); for \(0<q<1\), \(\Phi_q:(0,\infty)\to\mathbb R\) onto, so \(((0,\infty),A_q)\cong(\mathbb R,+)\). At \(q=0\) only a semigroup — **the limit is structurally singular** | \(x,y>0\) **with the Tsallis cutoff** \(x^{1-q}+y^{1-q}>1\); Borges’ table (14) lists the exceptions; opposite element not universal | \(x,y>0\) for \(\otimes_\kappa\); the \(\kappa\)-**sum** works on **all of \(\mathbb R\)** — the one place this literature beats Construction A | \((0,\infty)\) | wherever \(\exp^{\circ-n}\) is defined; scheme-dependent | \(x,y>0\) | \(a,b>0\) (Bennett \(H_3\) needs positives; higher members need \(>1\)) |
| **Linear in the parameter? rank inverse in closed form?** | **yes / yes.** \(q=\dfrac{a+b-n}{a+b-n+\ln(n/ab)}\), **rational in \((a,b,n)\) up to one log** | no. \(n^{1-q}=a^{1-q}+b^{1-q}-1\) is a sum of three exponentials in \(q\) — no elementary inverse | no; transcendental in \(\kappa\) | no in general | no; no closed form for \(\exp^{\circ n}\) | not a family — no rank inverse exists | no |
| **Preserves \((a-1)(b-1)=1\)?** | **yes**, whole locus. \(A_q(2,2)=4\), \(A_q(3,1.5)=4.5\), \(A_q(5,1.25)=6.25\); max deviation \(<2\times10^{-30}\) over \(q\in[0.001,0.999]\). Also \(M_q(2,2)=4\) | **no.** \(2\otimes_{1/2}2=3.34314575051\); max dev \(0.999\). Structurally impossible (see §3) | **no.** \(2\otimes_{1/2}2=3.73205080757=2+\sqrt3\); max dev \(0.696\) | **no** — with the *normalised* linear generator \(L_q=\Phi_q-(1-q)\), \(2\,\square_{1/2}\,2=3.21764472\); max dev \(0.9997\) | **no.** \(2\oplus_{1/2}2=4.35584126858\) (linear-base scheme) or \(4.05650851812\) (smooth base) — **the two schemes disagree by \(0.30\), so there is no canonical value**; \(3\oplus_{1/2}1.5=5.19556\) vs target \(4.5\) | **partly.** \(H_{3/2}(2,2)=4\) exactly — but **imposed**, by their Condition 11 — while \(H_{3/2}(3,1.5)=4.5433544991\ne4.5\) (dev \(0.043\)). It preserves the point, not the locus | **no** (\(2.42612\) at \(t=1/2\)); it is not an addition→multiplication family |
| **Closed form for the inverse generator** | **Lambert \(W\)**: \(\Phi_q^{-1}(s)=W(\alpha e^{s/q})/\alpha\); equivalently Wright \(\omega\): \(\alpha^{-1}\omega(s/q+\ln\alpha)\), \(=\omega(2s)\) at \(q=1/2\) | elementary: \(\exp_q(x)=[1+(1-q)x]_+^{1/(1-q)}\) | elementary: \(\exp_\kappa(x)=(\kappa x+\sqrt{1+\kappa^2x^2})^{1/\kappa}\) | none in general (it is an integral) | **none** | none — \(\mathrm{agmo}\) inverts an elliptic integral, computed numerically | none for fractional \(t\) |
| **Calculus defined in the source** | \(D_qf=\Phi_q^{-1}\big((\Phi_q\circ f)'\big)\), \(\mathcal I_q\), \(\ominus_q\), FTC, bigeometric \(\widehat D_q\) (checkpoint §77–§82) | **yes, the full program**: \(D_{(q)}f=[1+(1-q)x]f'(x)\), dual \(D^{(q)}f=f'/[1+(1-q)f]\), \(\int_{(q)}f\,d_qx=\int\frac{f}{1+(1-q)x}dx\), dual integral, both chain rules | \(\kappa\)-derivative \(df/dx_{\{\kappa\}}\), \(\kappa\)-trigonometry, \(\kappa\)-De Moivre | entropy/escort-distribution machinery; no operation-rank calculus | **none** (used as a neural-net transfer function) | **none** | geometric \(e^{f'/f}\) and bigeometric \(e^{xf'/f}\) derivatives, product integral (Grossman–Katz; Bashirov et al. 2008) |

---

## 3. One paragraph per family

### Construction A

\(\Phi_q(x)=(1-q)x+q\ln x\) is a **straight line in function space** between the identity coordinate and the logarithmic coordinate. Everything specific about the construction follows from that one word, *linear*. Linearity gives the Lambert-W inverse (the equation \(\alpha x+\ln x=s/q\) is precisely the defining equation of the Wright \(\omega\) function, so \(\Phi_q^{-1}\) is a rescaled \(\omega\); numerically confirmed to 20 digits). Linearity makes the rank inverse solvable in closed form, because \(q\) appears affinely in \(\Phi_q(n)=\Phi_q(a)+\Phi_q(b)\). And linearity is the whole mechanism behind the invariant locus: a triple is \(q\)-independent iff \(\Phi_q(c)=\Phi_q(a)+\Phi_q(b)\) for all \(q\), which for a generator in \(\mathrm{span}\{x,\ln x\}\) reduces to the *two* endpoint conditions \(a+b=c\) and \(ab=c\), i.e. \((a-1)(b-1)=1\). Verified numerically: \(A_q(2,2)=4\), \(A_q(3,1.5)=4.5\) and \(A_q(5,1.25)=6.25\) to better than \(2\times10^{-30}\) across \(q\in[0.001,0.999]\); \(\Phi_q(4)=2\Phi_q(2)\) exactly, because both basis functions satisfy \(f(4)=2f(2)\). The price is the domain: for \(q>0\) the structure \(((0,\infty),A_q)\) is a group isomorphic to \((\mathbb R,+)\) with identity \(e_q=W(\alpha)/\alpha>0\), but at \(q=0\) it degenerates to a semigroup with no identity in the domain, so the \(q\to0\) limit is continuous pointwise and discontinuous algebraically.

### Tsallis / Borges \(q\)-product

Borges 2004 (with Nivanen, Le Méhauté and Wang 2003 arriving independently and simultaneously) is the closest architectural precedent to the checkpoint’s Parts V and XXVII, and a referee will say so immediately. Borges defines the \(q\)-sum, \(q\)-difference, \(q\)-product, \(q\)-quotient, \(q\)-derivative and \(q\)-integral from \(\ln_q\) and \(e_q\) — the whole Part XXVII program — and even defines the \(q\)-power \(x^{\otimes n}=\ln_q^{-1}(n\ln_q x)\), which is the exact analogue of the checkpoint’s second strip \(M_q\), while explicitly noting that iterating the \(q\)-sum instead yields a *different*, non-commutative product, which is the same structural fork the checkpoint discusses in §9 and §31–§32. What Borges does **not** have is the addition endpoint: \(\ln_0(x)=x-1\), so \(x\otimes_0y=x+y-1\). This is not a cosmetic difference and it cannot be repaired by rescaling: conjugated addition is invariant under \(\Phi\mapsto c\Phi\) but **not** under \(\Phi\mapsto\Phi+d\), and the two endpoint generators \(x-1\) and \(\ln x\) differ by exactly such a shift. The Borges \(q\)-derivative is also a different object from the checkpoint’s \(D_q\): he deforms the *difference quotient* (\(D_{(q)}f=[1+(1-q)x]f'\), dual \(D^{(q)}f=f'/[1+(1-q)f]\)) rather than conjugating the whole derivative, so his operators stay first order in \(f'\) whereas \(D_1f=e^{f'/f}\) does not.

### Kaniadakis \(\kappa\)-product

Kaniadakis’ \(\kappa\)-algebra (Phys. Rev. E **66**, 056125, §II.B) is the second such family and is structurally the *transported-field* branch, i.e. the checkpoint’s \(B_q\) rather than \(A_q\): he builds a full field \((\mathbb R,\oplus,\otimes)\) isomorphic to \((\mathbb R,+,\cdot)\) by pushing both operations through \(x\mapsto x_{\{\kappa\}}=\kappa^{-1}\operatorname{arcsinh}(g(\kappa x))\). The \(\kappa\)-product of positive reals, \(\ln_\kappa^{-1}(\ln_\kappa a+\ln_\kappa b)\) with \(\ln_\kappa x=\sinh(\kappa\ln x)/\kappa\), is a deformation of **multiplication only**: at \(\kappa=0\) it is \(ab\), and there is no value of \(\kappa\) at which it becomes addition. It therefore cannot preserve \((a-1)(b-1)=1\) and numerically does not (\(2\otimes_{1/2}2=2+\sqrt3=3.732\)). Two features of the \(\kappa\)-algebra are nevertheless directly relevant. First, the \(\kappa\)-**sum** \(x\oplus y=x\sqrt{1+\kappa^2y^2}+y\sqrt{1+\kappa^2x^2}\) lives on **all of \(\mathbb R\)** — negatives, zero and inverses included — which is precisely the domain completion the checkpoint lists as OPEN in §98; anyone attacking that problem should read this construction first. Second, Kaniadakis’ number-level \(\otimes\) has a **moving neutral element** \(I=\sinh\kappa/\kappa\) (numerically \(1.0104,1.0422,1.0964\) at \(\kappa=0.25,0.5,0.75\)), so a moving identity is not by itself a novelty.

### Naudts general \(\varphi\)-logarithm framework

Naudts is the general theory, and it is where Construction A should be *located* rather than merely compared. His deformed logarithm is \(\ln_\varphi(u)=\int_1^u dv/\varphi(v)\) for any positive increasing \(\varphi\), subject to (B1) strictly increasing and concave, (B2) \(\ln_\varphi(1)=0\), (B3) \(\int_0^1\ln_\varphi\) finite. Now \(\Phi_q'(x)=(1-q)+q/x=\big((1-q)x+q\big)/x\), so \(\Phi_q\) **is** a \(\varphi\)-logarithm with \(\varphi(t)=t/\big((1-q)t+q\big)\) — except that \(\Phi_q(1)=1-q\ne0\), violating (B2). Precisely: \(\Phi_q=L_q+(1-q)\) where \(L_q(x)=(1-q)(x-1)+q\ln x\) is the Naudts-normalised generator. Axiom (B2) is not decoration: it forces the induced product to have neutral element 1 for **every** deformation in the entire nonextensive literature. The constant \((1-q)\) is therefore the whole delta, and it buys exactly two things — the exact additive endpoint and the moving identity. The numerics make this concrete: running the *same linear path* in normalised form gives endpoints \(a+b-1\) and \(ab\), identity 1 for all \(q\), and \(2\,\square_{1/2}\,2=3.2176\), i.e. it loses the invariant locus. Naudts’ framework defines no operation-rank calculus, so Part XXVII is not anticipated by him, only by Borges.

### Urban’s addiplication

\(x\oplus_ny=\exp^{\circ n}\!\big(\exp^{\circ-n}x+\exp^{\circ-n}y\big)\) is the only *published* construction found that reaches **exactly** \(a+b\) and \(ab\), and the checkpoint is right to treat it as the main prior art for the addition→multiplication continuum. It is associative and commutative (verified to \(3\times10^{-30}\) with a fixed iteration scheme) and its identity moves \(0\to1\) as \(e_n=\exp^{\circ n}(0)\). It has three weaknesses relative to Construction A. It is not canonical: \(\exp^{\circ n}\) requires a choice of Abel function, and running the same operation through two different fractional-iteration schemes gives \(2\oplus_{1/2}2=4.3558\) versus \(4.0565\) — a spread of \(0.30\), so the number itself is scheme-dependent. It has no closed form, and therefore no closed-form rank inverse. And it does **not** preserve the invariant locus under either scheme. The structural reason is clean and worth writing up: locus preservation requires \(\Phi_t(4)=2\Phi_t(2)\) for all \(t\), i.e. the generator path must be homogeneous under doubling along the orbit; measured, \(\exp^{\circ-n}(4)/2\exp^{\circ-n}(2)\) is \(0.9449,0.9421,0.9437\) at \(n=0.25,0.5,0.75\), never 1. The related non-peer-reviewed manuscript by J. D. Nixon (2022) covers addition→multiplication→exponentiation in one analytic family via the “modified Bennet operators”, but is restricted to \(x,y>e\) and so cannot even be evaluated at \((2,2)\).

### Crespo–Montáns \(H_{3/2}\)

This is the most important entry to get right, because it is closer to the checkpoint’s claims than the nonextensive literature is in two specific respects. First, **Crespo and Montáns already state \(2[r]2=4\) as a requirement**: their *Condition 11 (Tetration Identity)* reads “All arithmetical operation in \(\mathcal H\) shall comply with \(2\,\dot{}_r\,2=4,\ r\in\mathbb R\).” It is an imposed hypothesis, not a theorem, but the invariant as a *design criterion for continuous-rank operations* is prior art. Second, their neutral element **moves**: \(\varepsilon_{3/2}=\mathrm{agmo}(2,4)\), which the numerics here reproduce as \(0.703051938142618\) against their published \(0.70305193814261\). Against that, their construction is much weaker than Construction A. It is built from the arithmetic–geometric mean (\(m_{3/2}=\mathrm{agm}\), \(x\,\dot{}_{3/2}\,y=\mathrm{agmo}(\mathrm{agm}(x,y),\varepsilon_{3/2})\)) rather than a generator, so it is an approximation with no closed form; it is **not associative** (measured error \(1.8\times10^{-2}\), and they say so themselves); it is not distributive with \(+\), \(\times\) or \(H_{5/2}\); it exists only at \(r=3/2\), so there is no family and no rank inverse; and — the decisive point — **it preserves the point but not the locus**: \(H_{3/2}(2,2)=4\) exactly (because it is imposed) while \(H_{3/2}(3,1.5)=4.5433544991\), missing \(4.5\) by \(0.043\). Construction A hits every point of \((a-1)(b-1)=1\) to \(10^{-30}\).

### Bennett / non-Newtonian field transport

Bennett’s 1915 third-grade operation \(a\circledast b=e^{\ln a\ln b}=a^{\ln b}\) heads the commutative hierarchy \(H_{n+1}(a,b)=\exp H_n(\ln a,\ln b)\), whose fractional members \(\exp^{\circ t}(\exp^{\circ-t}a\cdot\exp^{\circ-t}b)\) interpolate \(\times\to\circledast\), not \(+\to\times\); this is the checkpoint’s \(B_q\) branch and its \(q=1\) endpoint. It is associative and commutative, and it too has a moving identity \(e_t=\exp^{\circ t}(1)\) running \(1\to e\) (measured \(1.2840,1.6487,2.1170\)). Grossman and Katz’s non-Newtonian calculus, its modern revival by Bashirov, Mısırlı and Özyapıcı (2008), and Burgin–Czachor’s non-Diophantine arithmetics are the general form of the same idea: fix a generator, transport the whole field, and read off a derivative and integral. The checkpoint already concedes that the \(q=1\) calculus endpoints (geometric \(e^{f'/f}\), bigeometric \(e^{xf'/f}\)) are known; the correct additional concession is that the *entire construction* of a deformed calculus from a deformed logarithm is a standard move in three independent literatures.

---

## 4. Distinguishing features of Construction A

### What is **not** new

1. **The conjugacy representation** \(f^{-1}(f(a)+f(b))\). Aczél-type theorems, Grossman–Katz, Nivanen et al., Borges, Kaniadakis, Naudts and Burgin–Czachor all use it. The checkpoint already says this in §16; keep saying it.
2. **Deriving a whole deformed calculus from a deformed logarithm.** Borges 2004 does the entire Part XXVII program (deformed sum, difference, product, quotient, power, derivative, integral, chain rules, and a fundamental theorem) with a power-law path. Part XXVII is a *re-run with a different path*, not a new program.
3. **The second-strip scalar action** \(\Phi^{-1}(b\Phi(a))\). This is Borges’ \(q\)-power \(x^{\otimes n}=\ln_q^{-1}(n\ln_q x)\) and Kaniadakis’ \(f^{\otimes r}=\exp_\kappa(r\ln_\kappa f)\).
4. **The fork between the iterated-sum operation and the scalar-action power** (§9, §31–§32). Borges flags exactly this: \(n\odot_qx\ne x\odot_qn\).
5. **Exactly interpolating \(+\) and \(\times\).** Urban’s addiplication does it; so does Nixon’s modified Bennet family (through \(\wedge\) as well). This is already conceded in §14 and must stay conceded.
6. **A moving identity.** Crespo–Montáns \(\varepsilon_{3/2}\approx0.70305\); Kaniadakis’ field product \(I=\sinh\kappa/\kappa\); Urban \(\exp^{\circ n}(0)\); Bennett \(\exp^{\circ t}(1)\). Stronger: for *any* family whose endpoints are exactly \(a+b\) and \(ab\), the identity **must** move from 0 to 1, because those are the identities of the endpoints. A moving identity is therefore forced, not discovered. §29’s “[POTENTIALLY NOVEL INTERPRETATION]” has to be narrowed accordingly.
7. **\(2[r]2=4\) as a requirement on continuous-rank operations.** Crespo–Montáns Condition 11 states it explicitly as a hypothesis.

### What **is** new (nothing found to the contrary)

1. **The generator path itself.** No source was found using \(\Phi_q=(1-q)x+q\ln x\), a *linear* interpolation between the identity and logarithmic coordinates, as an arithmetic deformation. Every family in the nonextensive literature travels a power-law or \(\sinh\) path; every family in the hyperoperation literature travels the \(\exp\)-iteration path. The linear path appears to be unoccupied.
2. **Exact endpoints *and* a closed-form inverse generator, simultaneously.** This is the sharpest single sentence available. The nonextensive families have elementary inverse generators but the wrong low endpoint (\(a+b-1\)); Urban and Nixon have the right endpoints but no closed form and no canonical choice. Construction A has both, via Lambert \(W\) / Wright \(\omega\): \(A_q(a,b)=\alpha^{-1}W\!\left(\alpha ab\,e^{\alpha(a+b)}\right)\), and \(A_{1/2}(a,b)=W(ab\,e^{a+b})\).
3. **The rank inverse in closed form.** \(q=(a+b-n)/\big(a+b-n+\ln(n/ab)\big)\). This exists *because* the path is linear in \(q\); no other family in the comparison admits one, and for the Tsallis family the corresponding equation \(n^{1-q}=a^{1-q}+b^{1-q}-1\) is a three-term exponential equation in \(q\) with no elementary solution.
4. **Preservation of the entire locus \((a-1)(b-1)=1\), not just the point \((2,2)\).** Construction A holds \(A_q(2,2)=4\), \(A_q(3,1.5)=4.5\) and \(A_q(5,1.25)=6.25\) to \(2\times10^{-30}\) for all \(q\); the Tsallis, Kaniadakis, normalised-linear, Urban and Bennett families all fail even at \((2,2)\); Crespo–Montáns holds \((2,2)\) by fiat but fails at \((3,1.5)\) by \(0.043\). As far as this pass could determine, **Construction A is the only construction in the literature that preserves the full locus, and it does so as a consequence rather than as an axiom.**
5. **The endpoint obstruction, stated as a lemma.** If a continuous family satisfies \(A_0(a,b)=a+b-1\) and \(A_1(a,b)=ab\), then any triple with \(A_t(a,b)=c\) for all \(t\) must satisfy \(a+b-1=ab\), i.e. \((a-1)(b-1)=0\) — only the identity. So the invariant-locus phenomenon is **structurally unavailable** to every family in the nonextensive literature, whatever the path. This is a one-line proof and it converts the endpoint difference from a cosmetic remark into a theorem.
6. **The exact placement inside Naudts.** \(\Phi_q=L_q+(1-q)\) with \(L_q=\ln_\varphi\), \(\varphi(t)=t/((1-q)t+q)\). Construction A is an *un-normalised* \(\varphi\)-logarithm, and the non-zero constant is precisely what produces the exact additive endpoint and the moving identity. Presented this way, the claim becomes falsifiable, modest and interesting instead of over-broad.
7. **The value of the identity.** \(e_q=W(\alpha)/\alpha\) in closed form, with \(e_{1/2}=\Omega=0.567143290409784\). Moving identities are prior art; a closed-form identity curve that passes through \(\Omega\) at the exact midpoint is not.
8. **The mechanism, as a selection principle.** Preservation of the single point \((2,2)\) \(\iff\Phi_t(4)=2\Phi_t(2)\) for all \(t\); preservation of the whole locus \(\iff\Phi_t(1+s)+\Phi_t(1+1/s)=\Phi_t(2+s+1/s)\) for all \(s>0\) and all \(t\). Both hold for \(\Phi_t\in\mathrm{span}\{x,\ln x\}\) because both basis functions satisfy them, and already the point condition fails measurably for the \(\exp\)-iteration path (ratio \(\approx0.944\), not 1). This is the concrete form of the characterization conjecture in `review_2026-08-25.md` §2, and the comparison here supplies the negative evidence it needs.

---

## 5. Critical prior art found?

**No.** No source was found that anticipates Construction A. Evidence:

| Search | Result |
|---|---|
| Exact generator \((1-q)x+q\ln x\) as an arithmetic deformation | Nothing. Crossref, arXiv metadata, and targeted web searches return only the power-law (\(\ln_q\)), \(\sinh\) (\(\ln_\kappa\)), and \(\exp\)-iteration paths. |
| Formula \(W(ab\,e^{a+b})\) or \(\alpha^{-1}W(\alpha ab\,e^{\alpha(a+b)})\) as an operation interpolation | Nothing. The Lambert-\(W\) literature surveyed (Corless et al. 1996; Mező–Baricz 2017; Mező’s reference list) contains no such use. |
| A deformed-arithmetic family with endpoints exactly \(a+b\) and \(ab\) | Only Urban’s addiplication (already cited in §14) and Nixon’s non-peer-reviewed modified Bennet operators (2022). Both use \(\exp\)-iteration, both lack a closed form, neither preserves the locus. |
| A *linear* mix of two generators anywhere in the deformed-arithmetic literature | Nothing. Kaniadakis 2002 Eq. (2.41) parametrizes a large class of deformed logarithms by an arbitrary generator \(g\), and Kaniadakis–Lissia–Scarfone 2005 give a two-parameter family, but neither is an affine interpolation between the identity and the logarithm. |

Two near-misses a referee might mistake for prior art, worth a one-line cite-and-distinguish: the **Lambert–Tsallis \(W_q\) function** (arXiv:1810.09530, arXiv:2004.07101), which solves \(W_q(x)\exp_q(W_q(x))=x\) — a deformation of \(W\) itself, not a generator path or an arithmetic interpolation; and **Borges & da Costa, "Deformed mathematical objects stemming from the q-logarithm function"** (arXiv:2105.01549), whose only "\(q\ln x\)" is the subscript notation \({}_q\ln x=\ln_q x\), with no affine combination of generators and no Lambert \(W\). (Independent citation spot-check, 2026-08-25: Crespo–Montáns Condition 11, Borges' full operation inventory, and Nixon's \((e,\infty)\) domain were all confirmed verbatim against the primary texts; the Hindawi/Wiley URLs now return 403 to automated access — cite the DOI, the Semantic Scholar mirror carries the CC-BY full text.)

Two findings that are *not* critical prior art but do **narrow** specific novelty claims, and must be reported in the paper rather than discovered by a referee:

- **Crespo–Montáns already impose \(2[r]2=4\)** (their Condition 11). The checkpoint’s §22 result should be presented as “the invariant that Crespo–Montáns impose as an axiom is a *theorem* for Construction A, and holds on the whole locus rather than at the single point where they check it”.
- **Borges 2004 is the architecture of Part XXVII.** Part XXVII should be reframed as “the same program on a different path”, with the differences (exact endpoints, moving identity, conjugated rather than difference-quotient derivative) stated explicitly.

---

## 6. Proposed edits (not applied — the checkpoint was not modified)

### 6a. Proposed replacement for §97

> ## 97. Is the linear interpolation special?
>
> The reason \(\Phi_q=(1-q)x+q\ln x\) is powerful is that it is linear in \(q\). Three consequences follow from that single fact, and they are the whole content of Construction A:
>
> 1. the inverse generator is closed form — \(\Phi_q^{-1}(s)=\alpha^{-1}W(\alpha e^{s/q})=\alpha^{-1}\omega(s/q+\ln\alpha)\), a rescaled Wright \(\omega\) function;
> 2. the rank inverse is algebraically solvable, because \(q\) enters \(\Phi_q(n)=\Phi_q(a)+\Phi_q(b)\) affinely;
> 3. a triple is \(q\)-independent iff it is degenerate at both endpoints, because \(\Phi_q\) is a linear combination of two functions that separately satisfy the endpoint relations. This is what produces the invariant locus \((a-1)(b-1)=1\).
>
> Whether the linear path is *canonical* remains open, but the comparison suite (Part XXXVII, §103) now supplies negative evidence for the alternatives. Compare against:
>
> - the **Tsallis / Borges power path** \(\ln_q x=(x^{1-q}-1)/(1-q)\) — endpoints \(a+b-1\) and \(ab\), identity fixed at 1, no closed-form rank inverse, and **structurally incapable** of a non-trivial invariant locus (see the lemma below);
> - the **Kaniadakis \(\sinh\) path** \(\ln_\kappa x=\sinh(\kappa\ln x)/\kappa\) — a deformation of multiplication only, with no additive endpoint;
> - the **Naudts \(\varphi\)-logarithm** family \(\ln_\varphi u=\int_1^u dv/\varphi(v)\), which contains all of the above and whose normalization axiom \(\ln_\varphi(1)=0\) forces the identity to stay at 1;
> - **Urban's fractional-exponential path**, which has the correct endpoints but no closed form, no canonical Abel function, and measurable scheme dependence;
> - geodesics under natural norms on monotone functions; operator means; beta-method semi-operators; Kneser-normalized paths.
>
> **Lemma (endpoint obstruction).** Let \(A_t\) be a continuous family of binary operations with \(A_0(a,b)=a+b-1\) and \(A_1(a,b)=ab\). If \(A_t(a,b)=c\) for all \(t\), then \(a+b-1=ab=c\), i.e. \((a-1)(b-1)=0\), so \(a=1\) or \(b=1\) and the triple is trivial. Hence no deformation in the nonextensive family — whatever its path — can preserve a non-trivial invariant locus. Only a family with the endpoints \(a+b\) and \(ab\) can, and among those, only one whose generator path is a linear combination of \(x\) and \(\ln x\) has been found to do so.
>
> **Placement.** \(\Phi_q(x)=L_q(x)+(1-q)\) where \(L_q(x)=(1-q)(x-1)+q\ln x=\ln_\varphi(x)\) with \(\varphi(t)=t/((1-q)t+q)\). Construction A is therefore an **un-normalized Naudts \(\varphi\)-logarithm**, and the additive constant \((1-q)\) is exactly what produces (i) the exact additive endpoint \(a+b\) rather than \(a+b-1\) and (ii) the moving identity \(0\to\Omega\to1\). Running the same linear path in Naudts-normalized form gives endpoints \(a+b-1\) and \(ab\), identity 1 for all \(q\), and no invariant locus (numerically \(2\,\square_{1/2}\,2=3.2176\)). The constant is the entire novelty surface; say so.

### 6b. Proposed replacement for §103

> ## 103. Comparison suite
>
> For \(1<r<2\), compare:
>
> - Construction A \(A_q\);
> - the **Tsallis / Borges \(q\)-product** \(x\otimes_qy=[x^{1-q}+y^{1-q}-1]_+^{1/(1-q)}\);
> - the **Kaniadakis \(\kappa\)-product** \(\ln_\kappa^{-1}(\ln_\kappa a+\ln_\kappa b)\) and the \(\kappa\)-**sum** on \(\mathbb R\);
> - the **Naudts-normalized linear path** \(L_q=(1-q)(x-1)+q\ln x\) (control: isolates the effect of the constant \((1-q)\));
> - Crespo–Montáns \(H_{3/2}=\mathrm{agmo}(\mathrm{agm}(x,y),\varepsilon_{3/2})\);
> - Urban addiplication, evaluated under **at least two** fractional-iteration schemes;
> - Bennett-field interpolation \(\exp^{\circ t}(\exp^{\circ-t}a\cdot\exp^{\circ-t}b)\).
>
> Metrics:
>
> - associativity error;
> - commutativity;
> - monotonicity;
> - neutral element — value **and** whether it moves;
> - rank smoothness;
> - invariant preservation, tested on the whole locus \((a-1)(b-1)=1\) and not only at \((2,2)\);
> - rank invertibility (closed form? transcendental? nonexistent?);
> - scheme dependence, for any family requiring a choice of Abel function;
> - numerical conditioning.
>
> **Status: implemented.** `tests/deformed_arithmetic_families.py` and `tests/test_families_compare.py`, mpmath at 30 digits. Results as of 2026-08-25:
>
> | family | assoc. | identity | \(op(2,2)\) at midpoint | \(op(3,1.5)\) at midpoint | preserves locus |
> |---|---|---|---|---|---|
> | Construction A | yes (err 0) | moving, \(e_q=W(\alpha)/\alpha\), \(e_{1/2}=\Omega\) | **4** (dev \(<10^{-30}\)) | **4.5** (dev \(<10^{-30}\)) | **yes, whole locus** |
> | Naudts-normalized linear | yes | 1 | 3.21764472 | 3.69665031 | no |
> | Tsallis / Borges \(q\)-product | yes | 1 | 3.34314575 | 3.82904933 | no (structurally impossible) |
> | Kaniadakis \(\kappa\)-product | yes | 1 (field version: \(\sinh\kappa/\kappa\)) | 3.73205081 | 4.20499673 | no |
> | Urban addiplication | yes | moving, \(\exp^{\circ n}(0)\) | 4.35584127 / 4.05650852 (scheme-dependent) | 5.19556116 | no |
> | Bennett / non-Newtonian | yes | moving, \(\exp^{\circ t}(1)\) | 2.42612264 | 2.70402470 | no (wrong endpoints) |
> | Crespo–Montáns \(H_{3/2}\) | **no** (err \(1.8\times10^{-2}\)) | moving, \(\varepsilon_{3/2}=0.70305194\) | **4** (imposed) | 4.54335450 | point only, not locus |

### 6c. Proposed additions to Part XXXVIII (source ledger)

Insert the ten verified entries of §1 above into §104 “Classical and peer-reviewed sources”, in the checkpoint’s existing format, in this order: Tsallis 1988, Nivanen–Le Méhauté–Wang 2003, Borges 2004, Kaniadakis 2001, Kaniadakis 2002, Kaniadakis–Scarfone 2002, Kaniadakis–Lissia–Scarfone 2005, Naudts 2002 (+ 2004 companion and 2011 book), Abe 1997, Umarov–Tsallis–Steinberg 2008, Corless–Jeffrey 2002 (Wright \(\omega\)), Burgin–Czachor 2020.

Add to Part XL (“Current / non-peer-reviewed overlap”), as a new subsection alongside the Shifa Liu preprints:

> ### Nixon, James David — *Analytically Interpolating Addition, Multiplication, and Exponentiation* (2022)
>
> Tetration Forum manuscript, https://www.tetrationforum.org/attachment.php?aid=1748
>
> Role:
>
> - non-peer-reviewed but directly competing: a single analytic family (“modified Bennet operators”) hitting \(+\), \(\times\) and \(\wedge\) at \(s=0,1,2\);
> - solves Goodstein's functional equation perturbatively about a first-order approximation;
> - restricted to \(x,y>e\), so \(2[s]2\) lies outside its domain and cannot be compared against the invariant locus.
>
> This should be cited alongside Urban wherever the addition→multiplication continuum is discussed.

Also amend the following existing statements:

- **§15** — replace “Related deformed logarithms and generalized arithmetics exist extensively” with the specific placement: “\(\Phi_q\) is a Naudts \(\varphi\)-logarithm with \(\varphi(t)=t/((1-q)t+q)\), shifted by the constant \((1-q)\) that violates Naudts’ normalization \(\ln_\varphi(1)=0\). The novelty is the linear path and that constant, not the deformed-coordinate concept.”
- **§17** — add: “The equation \(\alpha x+\ln x=s/q\) is the defining equation of the Wright \(\omega\) function (Corless–Jeffrey 2002); \(\Phi_q^{-1}(s)=\alpha^{-1}\omega(s/q+\ln\alpha)\), and \(\Phi_{1/2}^{-1}(s)=\omega(2s)\). Use \(\omega\) rather than \(W\) wherever branch continuity matters.”
- **§29** — narrow the novelty label. Proposed text: “A moving identity is *forced* for any family whose endpoints are exactly \(a+b\) and \(ab\), since 0 and 1 are the identities of those endpoints; moving identities also occur in Crespo–Montáns (\(\varepsilon_{3/2}\approx0.70305\)), in Kaniadakis’ field product (\(\sinh\kappa/\kappa\)) and in Urban’s addiplication (\(\exp^{\circ n}(0)\)). What is specific to Construction A is the closed form \(e_q=W(\alpha)/\alpha\) and the fact that the curve passes through \(\Omega\) at the exact midpoint.”
- **Part XXVII (§77–§80)** — add a leading provenance note: “This program — deformed sum, difference, product, quotient, power, derivative, integral and fundamental theorem, all generated from a deformed logarithm — was carried out by Borges (Physica A 340, 2004) with the power-law path, and by Nivanen, Le Méhauté and Wang (Rep. Math. Phys. 52, 2003) independently. What follows is the same program on the linear path. Note that Borges’ \(q\)-derivative deforms the difference quotient, \(D_{(q)}f=[1+(1-q)x]f'\), whereas \(D_q\) here conjugates the whole derivative, \(\Phi_q^{-1}((\Phi_q\circ f)')\); the two are different operators and only the latter has \(e^{f'/f}\) as an endpoint.”
- **§91 / Part XXXII (novelty map)** — Candidate 1 should be narrowed exactly as `review_2026-08-25.md` §4a recommends, and the “moving identity” item demoted from a candidate to a remark, with the closed form \(W(\alpha)/\alpha\) and the value \(\Omega\) retained as the actual claim.
- **§98 (domain completion)** — add: “Kaniadakis’ \(\kappa\)-sum \(x\oplus y=x\sqrt{1+\kappa^2y^2}+y\sqrt{1+\kappa^2x^2}\) is a deformation of addition defined on all of \(\mathbb R\), with identity 0 and opposite \(-x\), i.e. the domain completion this section asks for, achieved by giving up the multiplicative endpoint. Any attempt at completing Construction A’s domain should start from that trade-off.”
- **§111 (“Do not claim the following”)** — add three items: do not claim the deformed-calculus program is new (Borges 2004); do not claim a moving identity is new (Crespo–Montáns, Kaniadakis, Urban); do not claim \(2[r]2=4\) as a design criterion is new (Crespo–Montáns Condition 11). The defensible claims are the linear path, its closed forms, the rational rank inverse, and locus preservation as a *theorem* over the whole locus.

---

## 7. Reproducing the numbers

```
cd /home/ethos/Math/operator_theory
.venv/bin/python tests/deformed_arithmetic_families.py     # generator round trips
.venv/bin/python tests/test_families_compare.py            # full comparison suite
```

The suite reports `all checks passed`. Independent cross-checks embedded in it: Crespo–Montáns’ published \(\varepsilon_{3/2}=0.70305193814261\) is reproduced to 14 digits from their construction; \(e_{1/2}=W(1)=\Omega\); Borges’ \(q\)-power satisfies \(\ln_q(x^{\otimes n})=n\ln_q x\); and \(\Phi_q^{-1}(s)=\alpha^{-1}\omega(s/q+\ln\alpha)\) was verified to 20 digits.
