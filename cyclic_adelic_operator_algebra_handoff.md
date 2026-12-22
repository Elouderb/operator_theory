# Cyclic Adelic Operator Algebra (CAOA)
## Research handoff: closing the real–p-adic positional loop
**Date:** 2026-12-21  
**Status:** Exploratory mathematical synthesis; proofs below are elementary derivations or applications of established theory. Novelty and Lean formalization are not established.

## 0. Executive summary

The motivating question was whether the opposite expansion directions of ordinary real base-$p$ numbers and $p$-adic numbers can be joined into a closed positional structure, analogous in spirit to identifying $+\infty$ and $-\infty$.

The answer separates into three complementary constructions:

1. **Finite positional closure:** impose $p^N=1$ in the ring `Z/(p^N-1)Z`. Base multiplication becomes cyclic digit rotation.
2. **Infinite topological closure:** join the real and p-adic completions via a lattice quotient, obtaining the classical p-adic solenoid. A digit that leaves the real expansion enters its p-adic counterpart, reversibly.
3. **Filtered operator algebra:** on the solenoid, combine reversible evolution, translations, character modulations, and nested Fourier observation projections. The observation/evolution commutator isolates an exact resolution band.

The central results are:

$$
\begin{aligned}
\Sigma_p&=(\mathbb R\times\mathbb Q_p)/\Delta_-\mathbb Z[1/p],\\
T(r,z)&=(pr-\lfloor pr\rfloor,\;pz+\lfloor pr\rfloor),\\
\lim_{n\to\pm\infty}T^nh&=0,\quad h=[1,0]=[0,1]\neq0,\\
\operatorname{Fix}(T^N)&\cong\mathbb Z/(p^N-1)\mathbb Z,\\
[E_n,U]U^{-1}&=E_n-E_{n-1},\\
V_hW_{p^{-N}}&=e^{2\pi i/p^N}W_{p^{-N}}V_h.
\end{aligned}
$$

These connect positional arithmetic, homoclinic dynamics, cyclic groups, multiresolution analysis, and Weyl operators. The solenoid, homoclinic coding, and Fourier/entropy machinery belong to known mathematics; the unified observation and computational architecture is the research proposal.

## 1. Background and motivation

For a prime $p$, write a nonzero rational as $x=p^k m/n$ with neither $m$ nor $n$ divisible by $p$. Define

$$v_p(x)=k,\qquad |x|_p=p^{-k},\qquad |0|_p=0.$$

The metric is $d_p(x,y)=|x-y|_p$. It satisfies the ultrametric inequality. Completion of the rationals gives `Q_p`; its integer subring is

$$\mathbb Z_p=\varprojlim_n\mathbb Z/p^n\mathbb Z.$$

Real positional expansions can extend infinitely toward negative powers. P-adic expansions extend infinitely toward positive powers:

$$r=\sum_{k<0}a_kp^k,\qquad z=\sum_{k\ge0}a_kp^k.$$

For digits $a_k\in\{0,\ldots,p-1\}$, the first sum converges in the reals and the second in `Z_p`. The underlying bilateral digit stream can therefore encode a pair of numbers. Multiplication by $p$ expands the real direction but contracts the p-adic direction.

Important: these are different topologies, not two directions on a single ordinary real line. The proposed identification concerns positional states rather than equating infinity as a field element.

For the lifted product evolution $M_p(r,z)=(pr,pz)$,

$$|pr|_\infty|pz|_p=|r|_\infty|z|_p.$$

This product is conserved on the product space, but generally **does not descend to the quotient** because translating representatives changes it.

### 1.1 Elementary cancellation across completions

The real and p-adic geometric sums evaluate to opposite rationals:

$$
\sum_{k=1}^\infty p^{-Nk}=\frac1{p^N-1}\quad(\mathbb R),\qquad
\sum_{k=0}^\infty p^{Nk}=-\frac1{p^N-1}\quad(\mathbb Q_p).
$$

For $p=2,N=1$, these are $1/2+1/4+\cdots=1$ and $1+2+4+\cdots=-1$. Their rational values cancel after identifying the common rational subfield. One must not literally add arbitrary real and p-adic values without specifying a common ambient group.

For a repeated length-$N$ block with digits $b_0,\ldots,b_{N-1}$ in increasing exponent order, let $B=\sum b_jp^j$. Its p-adic periodic sum is $B/(1-p^N)$; the real repeating expansion with the **reversed reading convention** is $B/(p^N-1)$. Reversal matters for nonsymmetric blocks.

## 2. Finite cyclic positional algebra

Let $m_N=p^N-1$ and

$$C_{p,N}=\mathbb Z/m_N\mathbb Z.$$

Then $p^N=1$ in the ring and $p$ is a unit. Multiplication by $p$ rotates an $N$-digit base-$p$ word modulo $m_N$. Division by $p$ rotates in the opposite direction.

Example: $p=2,N=6,m_N=63$, so $2^{-1}=32\pmod{63}$. The word consisting entirely of ones represents the same residue as the all-zero word. Digit rotation is exact modulo $m_N$; arithmetic addition requires end-around carry.

This is the finite version of exponent closure. It cannot be imposed as a nontrivial quotient of the field `Q_p`, where $p^N-1$ is a unit. It is also a unit in `Z_p`.

## 3. Infinite closure: the p-adic solenoid

Set $A=\mathbb Z[1/p]$, and choose the **anti-diagonal** convention throughout the single-prime construction:

$$\Delta_-A=\{(a,-a):a\in A\},\qquad
\Sigma_p=(\mathbb R\times\mathbb Q_p)/\Delta_-A.$$

This is a compact abelian topological group with Pontryagin dual $A$. The anti-diagonal convention is equivalent to the ordinary diagonal by changing sign in the p-adic coordinate. Its compact fundamental-domain model is

$$\Sigma_p\cong ([0,1]\times\mathbb Z_p)/((1,z)\sim(0,z+1)).$$

Proof sketch: subtract an anti-diagonal rational with denominator a power of $p$ to make the p-adic coordinate integral, then subtract an integer to normalize the real coordinate. In the domain $0\le r<1, z\in\mathbb Z_p$, the representative is unique. The two interval endpoints are glued by adding one to $z$.

An equivalent inverse-limit representation is

$$\Sigma_p\cong\varprojlim(\mathbb R/\mathbb Z\xleftarrow{\times p}\mathbb R/\mathbb Z\xleftarrow{\times p}\cdots).$$

The solenoid is compact and connected but not an ordinary circle, manifold, or torus. Locally it has a real interval and a totally disconnected transverse component.

Critical distinction: this is an **additive group quotient**, not a quotient ring. The anti-diagonal lattice is not an ideal; an ideal containing ((1,-1)) in the product ring would contain a unit and collapse the entire ring. Multiplication by a common scalar from $A$ does descend to the group.

### 3.1 Digit transfer and inverse

Multiplication by $p$ on the two factors preserves the lattice, and induces an automorphism $T$ of the solenoid. On representatives define

$$q=\lfloor pr\rfloor,\quad T(r,z)=(pr-q,\;pz+q).$$

Here $q\in\{0,\ldots,p-1\}$ is the first real fractional digit. The quotient boundary condition converts it into the new low-order p-adic digit. The inverse is

$$q=z\bmod p,\quad T^{-1}(r,z)=((r+q)/p,\;(z-q)/p).$$

Both preserve the half-open domain and compose to identity. This is an exact arithmetic natural extension of the noninvertible map $r\mapsto pr\bmod1$ on the circle.

For $p=2$, the state $(5/7,-5/7)$ evolves as

```text
(5/7,-5/7) --1--> (3/7,-3/7) --0--> (6/7,-6/7) --1--> (5/7,-5/7)
```

The negative rational in the second coordinate belongs to `Z_2` (denominator odd). This is a period-three loop with transferred word 101. The all-ones versus terminating-zero ambiguity occurs in symbolic expansions, not in the chosen half-open representatives.

## 4. Homoclinic pulse and bilateral coding

Define $h=[1,0]=[0,1]\neq0$. Forward and backward tails admit different representatives:

$$T^nh=[0,p^n]\to0\quad(n\to+\infty),\qquad T^{-n}h=[p^{-n},0]\to0\quad(n\to+\infty).$$

Thus $h$ is homoclinic: the same zero state is approached in both directions of time. This is a rigorous analog of closing the two opposite expansion directions; it is not a literal identification of real infinities.

For a bilateral stream of digits $a_k\in\{0,\ldots,p-1\}$,

$$\Phi(a)=\sum_{k\in\mathbb Z}a_kT^kh
=\left[\sum_{k<0}a_kp^k,\;\sum_{k\ge0}a_kp^k\right].$$

Both tails converge in their own fields, so every point of the solenoid is represented. Define the shift by $(\sigma a)_k=a_{k-1}$; then

$$T\Phi(a)=\Phi(\sigma a),\qquad Th=ph.$$

The latter identity implements carrying. The coding is not injective globally: real expansions at terminating boundaries have two choices, with matching p-adic shifts/carries. In particular all digits (p-1) give $[1,-1]=0$, as do all zero digits.

Research direction: derive the symbolic equivalence relation explicitly, including boundary ambiguities; investigate linear convolution and carry-aware coding of the homoclinic generator. Avoid claiming a topological conjugacy with the full bilateral shift (the full shift is totally disconnected; the solenoid is connected).

## 5. Periodicity, number theory, and finite subgroups

Let $G_N=\operatorname{Fix}(T^N)$. Since $T^N-1$ acts as multiplication by $m_N=p^N-1$,

$$G_N=\{[a/m_N,-a/m_N]:a\in A\}\cong A/m_NA\cong\mathbb Z/m_N\mathbb Z.$$

The last isomorphism uses $\gcd(p,m_N)=1$. This is an additive group identification. On the representative indexed by $a$, evolution acts as $a\mapsto pa\pmod{m_N}$.

For example, $a=5,m_3=7$ gives the period-three loop above.

### 5.1 Divisibility lattice

Because a point fixed by $T^n$ and $T^m$ is fixed by $T^{\gcd(n,m)}$,

$$G_n\cap G_m=G_{\gcd(n,m)},\qquad n\mid m\Rightarrow G_n\subseteq G_m.$$

The corresponding arithmetic identity is

$$\gcd(p^n-1,p^m-1)=p^{\gcd(n,m)}-1.$$

For $n\mid m$, the inclusion on residue labels is $a\mapsto a\,(p^m-1)/(p^n-1)\bmod(p^m-1)$. This is an additive embedding, not generally a unital ring embedding. In the other direction there is a natural quotient reduction of rings.

Nuance: the subgroup generated by $G_n,G_m$ has order $\operatorname{lcm}(p^n-1,p^m-1)$; it need not be all of $G_{\operatorname{lcm}(n,m)}$.

### 5.2 Exact periods and cycle counts

By Möbius inversion, exact-period points and distinct orbits are

$$P_N=\sum_{d\mid N}\mu(d)(p^{N/d}-1),\qquad C_N=P_N/N.$$

Binary example (formula evaluated for periods 1–12 in the previous exploration):

| N | Fixed points | Exact-period points | Cycles |
|---:|---:|---:|---:|
|1|1|1|1|
|2|3|2|1|
|3|7|6|2|
|4|15|12|3|
|5|31|30|6|
|6|63|54|9|
|7|127|126|18|
|8|255|240|30|
|9|511|504|56|
|10|1023|990|99|
|11|2047|2046|186|
|12|4095|4020|335|

A second factorization is $p^N-1=\prod_{d\mid N}\Phi_d(p)$, using cyclotomic polynomials. For $p=2,N=6$, $63=1\cdot3\cdot7\cdot3$. Distinguish this arithmetic factorization from decomposition of the points by exact period; cyclotomic factors need not be pairwise coprime.

On $G_N$, the exact period of a nonzero residue $a$ is the multiplicative order of $p$ modulo $m_N/\gcd(a,m_N)$. The zero residue has period one. This supplies a direct fast orbit classification.

## 6. Fourier operator algebra

Let $\mathcal H=L^2(\Sigma_p,\mu_H)$, with normalized Haar measure. Its orthonormal character basis is indexed by $a\in A=\mathbb Z[1/p]$. Using the anti-diagonal convention, an explicit character is

$$e_a([r,z])=\exp(2\pi i(ar+\{az\}_p)),$$

where the p-adic fractional part is the rational sum of negative-power digits, in ([0,1)). On an anti-diagonal lattice vector the exponent is an integer, making the character well-defined.

Define the unitary Koopman operator $Uf(x)=f(Tx)$, translations $V_yf(x)=f(x+y)$, and modulations $W_af(x)=e_a(x)f(x)$. Then

$$Ue_a=e_{pa},\quad V_yW_a=e_a(y)W_aV_y,$$
$$UW_aU^{-1}=W_{pa},\quad UV_yU^{-1}=V_{T^{-1}y}.$$

The scaling of translation and modulation is opposite, preserving the character pairing. For the pulse $h$, $e_a(h)=e^{2\pi ia}$, giving

$$V_hW_{p^{-N}}=e^{2\pi i/p^N}W_{p^{-N}}V_h.$$

This is a hierarchy of Weyl phases indexed by resolution. It comes from the infinite solenoid and uses $p^N$-th roots of unity. Do not confuse it with the finite orbit Weyl pair below, which uses $p^N-1$-th roots.

### 6.1 Finite periodic Weyl representations

On $\ell^2(G_N)\cong\mathbb C^{m_N}$, label points by $j\bmod m_N$. Let

$$Xf(j)=f(j+1),\quad Zf(j)=\omega^j f(j),\quad \omega=e^{2\pi i/m_N},\quad U_N f(j)=f(pj).$$

Then $XZ=\omega ZX$, $U_N ZU_N^{-1}=Z^p$, and $U_N XU_N^{-1}=X^{p^{-1}\bmod m_N}$. All three are unitary. $U_N^N=I$, while a particular state or orbit can have a shorter period.

The period groups are useful computational discretizations. For fixed nonzero $a=b/p^k$, the mean of $e_a$ over $G_N$ vanishes unless $m_N\mid b$. Thus the uniform measures on $G_N$ converge weakly to Haar as $N\to\infty$ (test characters, then use density of their finite spans). This is a mathematically justified direction for finite approximations, not a guarantee that arbitrary infinite-space operators converge under naive discretization.

## 7. Observation/evolution algebra

This is the strongest connection to our broader observation/operator program.

For every $n\in\mathbb Z$, let $E_n$ be the orthogonal projection onto the closed span of Fourier basis vectors indexed by $p^{-n}\mathbb Z$:

$$E_ne_a=\mathbf1_{a\in p^{-n}\mathbb Z}e_a.$$

The observation can also be understood as conditional expectation onto the sigma-algebra generated by the corresponding circle factor $the character (e_{p^{-n}})$. This is **topological resolution**, not a conventional low-pass filter by magnitude: each level contains arbitrarily large harmonics.

By nesting,

$$E_nE_m=E_{\min(n,m)},\qquad E_n^*=E_n.$$

Since $Ue_a=e_{pa}$,

$$UE_nU^{-1}=E_{n-1}.$$

Define a resolution band $D_n=E_n-E_{n-1}$. Then

$$\boxed{[E_n,U]U^{-1}=D_n},\qquad D_nD_m=\delta_{nm}D_n.$$

The sign convention is $[E_n,U]=E_nU-UE_n$. For $k>0$,

$$[E_n,U^k]U^{-k}=E_n-E_{n-k}=\sum_{j=n-k+1}^{n}D_j.$$

All identities follow by applying the operators to each character, or by telescoping. In particular, the commutator extracts exactly the new Fourier resolution information between two levels.

The bands cover the nonconstant part of the Hilbert space: as $n\to+\infty$, the projections converge strongly to identity; as $n\to-\infty$, they converge strongly to the constant projection. Thus $I=E_{-\infty}+\sum_{n\in\mathbb Z}D_n$ in the strong sense.

The proposed algebra is

$$\mathcal A_p=\operatorname{Alg}^{*}\langle U,V_y,W_a,E_n\rangle\subseteq B(\mathcal H).$$

Specify the generators and closure explicitly in future work (algebraic *-algebra versus norm-closed C*-algebra versus von Neumann closure). Since all characters and translations are included, the von Neumann closure is actually all of $B(\mathcal H)$: a commuting operator must be both multiplication by a translation-invariant function and hence scalar. Therefore the meaningful research object is a *structured* generator/filtration algebra or a restricted subalgebra, not novelty of the full operator closure.

### 7.1 ROG interpretation

Order of observation and evolution changes the accessible information, even though the underlying state evolution is reversible. The commutator makes that statement precise in this model. It does not demonstrate a physical measurement postulate, quantum collapse, or superluminal behavior. A useful next task would be comparing the exact projection identities to our existing ROG observation primitives.

## 8. Multi-prime extensions: adding arithmetic dimensions removes loops

For a finite set of primes $S$, define $A_S=\mathbb Z[S^{-1}]$ and

$$X_S=(\mathbb R\times\prod_{q\in S}\mathbb Q_q)/\Delta A_S.$$

Here use the ordinary diagonal; the previous single-prime convention is recovered by negating the p-adic coordinate. Multiplication by $p\in S$ is an automorphism. The periodic group is isomorphic as an additive group to $A_S/(p^N-1)A_S$, so

$$|\operatorname{Fix}(T^N)|=(p^N-1)\prod_{q\in S}|p^N-1|_q.$$

Each inverted prime removes its factors from the modulus. This is an instance of classical S-integer dynamical systems.

For multiplication by 2:

| N | S={2} | S={2,3} |
|---:|---:|---:|
|2|3|1|
|4|15|5|
|6|63|7|
|8|255|85|
|10|1023|341|
|12|4095|455|

These are the computed fixed-point counts; no dynamical simulation has been performed. For even $N$, $v_3(2^N-1)=1+v_3(N/2)$ by the lifting-the-exponent identity; for odd $N$, it is zero.

When all primes are included, the correct locally compact construction is the **restricted** adelic product, not the unrestricted Cartesian product. The full solenoid is $\mathbb A_{\mathbb Q}/\mathbb Q$, with dual `Q`. Multiplication by a nonzero integer is invertible. For multiplier $p>1$, $p^N-1$ is invertible on the dual `Q`, so the fixed-point subgroup is trivial for every N. The rational product formula gives the same count of 1.

Interpretation: adding coordinates can eliminate cycles present in partial arithmetic descriptions. This is an exact statement for these quotient dynamics, and only an analogy for physical observations or incomplete state descriptions.

## 9. Entropy and reversible memory

For the single-prime solenoid, $T$ is invertible and Haar-measure-preserving, yet

$$h_{\rm top}(T)=h_{\mu_H}(T)=\log p.$$

With logarithm base two, the rate is $\log_2p$ bits per step. The real-coordinate factor alone loses its leading digit under $r\mapsto pr\bmod1$; the p-adic coordinate stores it, allowing exact inversion of the full state. This does not imply lossless infinite memory on finite hardware or a thermodynamic arrow of time. It motivates a reversible split-state memory prototype.

The topological entropy formula for appropriate rational solenoidal automorphisms sums local expanding contributions. For multiplier $p$, only the real place contributes positive log-growth; the p-adic place contracts and the other finite places are isometric. Even the full adelic solenoid can have positive entropy despite having no nonzero periodic points. Do not identify entropy with periodic-point growth without expansiveness or the appropriate hypothesis.

## 10. Implementation plan for the desktop agent

### Phase A — exact arithmetic baseline

- Use Python fractions for rational representatives whose p-adic denominators are prime to $p$. Compute $z\bmod p=(\mathrm{num}\cdot\mathrm{den}^{-1})\bmod p$. Implement $T,T^{-1}$ with exact fractions; assert both inverse identities.
- Unit-test the $5/7$ orbit, zero state, boundary carries, and normalized half-open representatives.
- Implement general finite rings for several primes and N; enumerate small orbits and verify each count against Möbius inversion and multiplicative orders.
- Implement the multi-prime periodic-count formula by stripping factors from $p^N-1$. Verify the table above.
- Treat finite p-adic precision as a quotient with a specified precision budget. The forward shift discards the top stored digit at fixed precision; exact reversibility requires preserving it elsewhere.

### Phase B — finite Weyl experiments

- Construct permutation $X,U_N$ and diagonal $Z$; test all Weyl and covariance relations exactly at the index level, and numerically for phases.
- Compare the spectrum of $U_N$ with cycle decomposition. Each orbit of length $d$ contributes the full set of $d$-th roots of unity, once.
- Build a Fourier basis for the periodic group and investigate how fixed-frequency characters sample the infinite solenoidal space.
- Keep finite Weyl phases modulo $p^N-1$ distinct from the infinite solenoid resolution phases modulo $p^N$.

### Phase C — observation algebra

- Use a finite test set of rational character labels $b/p^k$. Apply $U$ symbolically to labels rather than pretending a finite truncation is invariant under it.
- Implement $E_n,D_n$ as indicator masks; verify the exact commutator formulas and nesting. Test integer, zero, and reduced fractional frequency labels.
- Study restricted generator sets, crossed products and multiresolution subalgebras; determine meaningful spectral or representation-theoretic invariants.
- For several primes, introduce a vector resolution label and analyze conditional expectations on Fourier subgroups. For nested local subgroups, intersections give commuting projections; genuinely noncommuting observers require additional conjugations or different structures.
- Formalize the projection identities, periodic group arithmetic, and digit-transfer inverse in Lean 4 before attempting analytic solenoid construction.

### Phase D — experimental architecture and broader integration

- Compare a reversible radix transfer memory with a conventional FIFO/shift-register baseline. Test random and structured digit streams, finite precision, exact recovery, compression/error, and resource cost. Do not attribute special memory capabilities without such comparisons.
- Explore connections to our Weyl, positional/adic, infinity-identification, ROG, and optimization projects. In particular, the observer commutator is a candidate multiscale extraction primitive, not yet a learned optimizer or attention architecture.
- Extend from rational multipliers to algebraic number fields and localized rings of integers (e.g., Eisenstein integers). Investigate prime ideals, local completions, norm expansions/contractions, and multiplication by algebraic units. Avoid assuming ordinary complex conjugation is the correct local duality.
- Possible experimental repo layout: `caoa/`, `tests/`, `experiments/`, `lean/`, `notes/`. Suggested modules: `radix.py`, `transfer.py`, `periods.py`, `weyl.py`, `observation.py`, `multiplace.py`.

## 11. Reading list and provenance

These references were surfaced during the preceding exploration; they support the established mathematical background. They are not evidence that the research synthesis is novel.

1. Paul Garrett, *Adele groups, p-adic groups, solenoids* (2014), section on solenoid as quotient and inverse limit. https://www-users.cse.umn.edu/~garrett/m/mfms/notes_2013-14/12_1_adeles.pdf
2. Cris Poor, Jerry Shurman, David S. Yuen, *Self-duality of Qp and R via the solenoid*, character duality and localization. https://people.reed.edu/~jerry/361/lectures/unitaryduals.pdf
3. *S-integer dynamical systems*, examples of solenoid automorphisms, natural extensions, entropy and periodic points. https://ueaeprints.uea.ac.uk/id/eprint/18601/1/sintdynsys.pdf
4. *Automorphisms of solenoids and p-adic entropy*, Ergodic Theory and Dynamical Systems, local entropy contributions and periodicity/expansiveness. https://www.cambridge.org/core/services/aop-cambridge-core/content/view/926CF2FF598F97B2DB0ADBB81E7235BE/S0143385700004545a.pdf/automorphisms_of_solenoids_and_padic_entropy.pdf
5. Simion Filip, *Dynamics and Rigidity* lecture notes (2018), section 8.3.3 on the solenoid. https://people.math.harvard.edu/~sfilip/teaching/2018_04_24_dynamics_and_rigidity.pdf
6. Klaus Schmidt, *Entropy and periodic points of principal algebraic actions*, lecture notes (2011). https://warwick.ac.uk/fac/sci/maths/research/events/2010-2011/30annwks/programme/schmidt.pdf

Search next: homoclinic coding for expansive algebraic actions, Pontryagin duality, Smale spaces, adelic harmonic analysis, solenoidal wavelets, multiresolution martingale differences, crossed-product C*-algebras, S-arithmetic dynamics, and reversible baker maps.

## 12. Bottom line

The original conceptual move was to close opposing infinities by treating real and p-adic expansions as complementary representations. The rigorous closure is a compact additive solenoid with reversible transport. Its finite periodic subgroups recover cyclic positional arithmetic. Its Fourier dual produces both a hierarchy of Weyl relations and an exact observation/evolution commutator. Adding more local fields prunes periodic loops, and the full adelic completion eliminates nontrivial cycles for integer scaling.

The strongest next step is to formalize and test the filtered operator construction, not to re-prove all of classical solenoid theory or claim a new field structure. Separate established math, elementary consequences, and exploratory applications throughout.
