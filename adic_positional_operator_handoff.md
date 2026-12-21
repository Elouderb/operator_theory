# Adic positional operator algebra
## Research handoff — multibase arithmetic, topology, and operator theory

**Purpose.** Develop a common framework connecting positional numeral systems, adic completions, digit dynamics, cross-base operators, and algebraic-integer representations. This is a mathematical research specification, not a claim of novelty. Established results, derived identities, and proposed investigations are distinguished below.

## 1. Foundations: two completions of positional arithmetic

For prime $p$, ordinary real base-$p$ expansions have the form $x=\sum_{k=-\infty}^{N}a_kp^k$ (for nonnegative real numbers), whereas nonzero elements of $\mathbb Q_p$ have expansions $x=\sum_{k=N}^{\infty}a_kp^k$, with digits $0\le a_k<p$. The former converges toward negative powers, the latter toward positive powers. The finite positional arithmetic is shared; the topology differs.

The valuation $v_p(x)$ gives $|x|_p=p^{-v_p(x)}$. In particular $p^k\to0$ adically, and $\sum_{k\ge0}(p-1)p^k=-1$. Thus the infinite string of maximal digits represents negative one.

## 2. Arbitrary integer bases

For $n\ge2$, define

$$R_n=\varprojlim_k\mathbb Z/n^k\mathbb Z.$$

Use $R_n$ rather than ambiguous notation $\mathbb Z_n$. Each element has a unique digit sequence $x=\sum_{k\ge0}a_kn^k$, $a_k\in\{0,\ldots,n-1\}$. The series converges in the inverse-limit topology.

If $n=\prod_i p_i^{e_i}$, the Chinese remainder theorem and cofinality give the established isomorphism

$$R_n\cong\prod_{p\mid n}\mathbb Z_p.$$

| Base | Completion |
|---|---|
| 2, 4, 8 | $\mathbb Z_2$ |
| 6, 12 | $\mathbb Z_2\times\mathbb Z_3$ |
| 10 | $\mathbb Z_2\times\mathbb Z_5$ |
| 30, 60 | $\mathbb Z_2\times\mathbb Z_3\times\mathbb Z_5$ |

Prime support determines the topological ring; exponents determine the positional filtration. Bases with multiple distinct prime factors have nontrivial idempotents and zero divisors. Prime-power bases do not.

Define $v_n(x)=\sup\{k\ge0:x\in n^kR_n\}$ and $d_n(x,y)=n^{-v_n(x-y)}$, with $n^{-\infty}=0$. This is an ultrametric; the associated absolute value is generally not multiplicative for composite bases with multiple prime factors. The digit space is a rooted $n$-ary tree boundary. Congruence classes modulo $n^k$ are cylinder sets, and normalized Haar measure assigns each such cylinder mass $n^{-k}$.

## 3. Positional operators and exact identities

On $R_n$, define the following maps, interpreting extracted digits as embedded ordinary integers:

| Operator | Definition |
|---|---|
| $S_n$ | $S_n(x)=nx$ |
| $D_n$ | $D_n(x)=x\bmod n$, canonical digit |
| $T_n$ | $T_n(x)=(x-D_n(x))/n$ |
| $I_{n,a}$ | $I_{n,a}(x)=nx+a$, $0\le a<n$ |
| $P_{n,k}$ | $P_{n,k}(x)=x\bmod n^k$, canonical representative |

Division in $T_n$ is unique because multiplication by $n$ is injective on $R_n$, even when the ring has other zero divisors.

Direct substitution proves

$$T_nS_n=\mathrm{Id},\qquad S_nT_n=\mathrm{Id}-D_n,$$
$$[T_n,S_n](x):=T_n(S_n(x))-S_n(T_n(x))=D_n(x).$$

Also $T_nI_{n,a}=\mathrm{Id}$, $D_nI_{n,a}=a$, and $I_{n,D_n(x)}T_n(x)=x$.

Digit extraction at position $k$ is $D_nT_n^k$, and

$$P_{n,k}(x)=\sum_{j=0}^{k-1}n^jD_nT_n^j(x),\qquad x=P_{n,k}(x)+n^kT_n^k(x).$$

**Important caveat:** these maps are nonlinear. The pointwise composition difference above is an exact identity but is not automatically a Lie bracket; distributivity and Jacobi must not be assumed. Start with a transformation monoid equipped with pointwise operations, or linearize explicitly.

### Linearization route

On $L^2(R_n,\mu)$ with normalized Haar measure, define $V_a f(x)=\sqrt n\,1_{a+nR_n}(x)f(T_nx)$. Its adjoint is $V_a^*f(x)=n^{-1/2}f(I_{n,a}x)$. These satisfy $V_a^*V_b=\delta_{ab}I$ and $\sum_aV_aV_a^*=I$. This is a concrete representation of the Cuntz relations and provides a genuine associative operator algebra with ordinary commutators. It is a natural bridge to symbolic dynamics and noncommutative geometry, not a new construction claim.

## 4. Cross-base compatibility and universal space

For $m\mid n$ there is a canonical projection $R_n\to R_m$ induced by congruences; projections compose consistently. More generally prime-support inclusion suffices for the canonical CRT projection. The universal completion is

$$\widehat{\mathbb Z}=\varprojlim_n\mathbb Z/n\mathbb Z\cong\prod_p\mathbb Z_p.$$

Every integer embeds diagonally. Each $R_n$ is a projection of this universal space. On $\widehat{\mathbb Z}$, $S_n,D_n,T_n$ are all well-defined: $x-D_n(x)$ lies in $n\widehat{\mathbb Z}$, and multiplication by $n$ is injective. This resolves the domain issue when composing operators for different bases.

### Initial cross-base derivations

For $m,n\ge2$, on the common domain,

$$[T_m,S_n](x)=\frac{nD_m(x)-D_m(nx)}m=\left\lfloor\frac{nD_m(x)}m\right\rfloor.$$

This is precisely a carry term. It depends only on $x\bmod m$ and takes values from 0 to $n-1$. For $m=n$ it reduces to $D_n$. Also

$$[D_m,S_n](x)=-m\left\lfloor\frac{nD_m(x)}m\right\rfloor.$$

Nested canonical Euclidean quotients satisfy $T_mT_n=T_{mn}=T_nT_m$. Proof: write $x=r+n(s+my)$ with $0\le r<n$, $0\le s<m$; then $r+ns$ is the canonical remainder modulo $mn$. Consequently the shift-removal commutator vanishes across bases, while shift-insertion/removal commutators encode carries.

These identities are elementary derivations, not computationally benchmarked or formally verified here. They provide immediate targets for Lean and property-based tests.

## 5. Carry algebra and mixed radix

For $x,y\in\widehat{\mathbb Z}$, define $c_n(x,y)=\lfloor(D_n(x)+D_n(y))/n\rfloor$. Then

$$T_n(x+y)=T_n(x)+T_n(y)+c_n(x,y).$$

The carry obeys the cocycle identity

$$c_n(x,y)+c_n(x+y,z)=c_n(y,z)+c_n(x,y+z).$$

This follows by expanding $T_n(x+y+z)$ in both associations. Investigate carry propagation as a finite-state transducer and the resulting cocycles, rather than assuming carries are linear.

For mixed radices $b_0,b_1,\ldots\ge2$, put $B_0=1$ and $B_k=\prod_{j<k}b_j$. The completion $\varprojlim\mathbb Z/B_k\mathbb Z$ admits expansions $\sum a_kB_k$, $0\le a_k<b_k$. Prime exponents in the supernatural number $\prod_jb_j$ determine its CRT decomposition: finite positive exponents give finite cyclic rings; infinite exponents give $\mathbb Z_p$. A radix schedule in which every prime occurs infinitely often recovers the profinite integers.

## 6. Real–adic bridge

The established adele ring is $\mathbb A_{\mathbb Q}=\mathbb R\times\prod_p'\mathbb Q_p$, with almost all finite components integral. For $q\in\mathbb Q^\times$,

$$|q|_\infty\prod_p|q|_p=1.$$

For $q=12$, the nontrivial factors are $12$, $1/4$, and $1/3$. This provides a rigorous balance between real and prime-adic magnitudes. It does not identify real and adic convergence or make arbitrary real digit strings rational.

## 7. Eisenstein integration

Let $A=\mathbb Z[\omega]$, $\omega^2+\omega+1=0$. For nonzero nonunit $\beta\in A$, define

$$A_\beta=\varprojlim_k A/(\beta^k).$$

Choose a fixed complete residue system $\mathcal D_\beta$ containing zero. It has $N(\beta)=a^2-ab+b^2$ elements for $\beta=a+b\omega$. Every completion element has a unique expansion $\sum_{k\ge0}d_k\beta^k$ with $d_k\in\mathcal D_\beta$. Finite termination for ordinary lattice elements is a separate question and depends on the digit set.

Define $S_\beta(x)=\beta x$, $D_\beta(x)$ as the chosen representative, and $T_\beta(x)=(x-D_\beta(x))/\beta$. The same single-base commutator identity holds. The cross-base identity becomes $(\gamma D_\beta(x)-D_\beta(\gamma x))/\beta$ on a suitable common completion, but no real floor formula is generally available. Carry geometry now lives on a triangular lattice.

Examples: $1-\omega$ has norm 3 and lies over the ramified rational prime 3; 2 is inert and has norm 4; 7 splits into conjugate prime factors. Compare rational bases and split, inert, and ramified Eisenstein bases. CRT decomposes the completion into prime-ideal completions. The earlier infinity-identification construction should be treated as a separate extension: identifying infinities does not by itself define a ring, and compatibility with these completions must be established independently.

## 8. Integration with operator-theory research

- **Weyl/Heisenberg:** on finite quotients $\mathbb Z/n^k\mathbb Z$, use translations $U_af(x)=f(x+a)$ and modulations $V_bf(x)=e^{2\pi ibx/n^k}f(x)$. Then $U_aV_b=e^{2\pi iab/n^k}V_bU_a$. Study compatibility across levels and the limit using continuous characters. Do not conflate digit shifts with unitary translations.
- **Hyperoperations:** multiplication by the base is a positional shift; iterating it gives powers. Explore interpolating these operators only after specifying topology, domain and continuity. Noninvertible shifts obstruct unrestricted group flows.
- **Collatz:** on $\mathbb Z_2$, the accelerated map is $x/2$ for even $x$ and $(3x+1)/2$ for odd $x$. It is well-defined using digit-conditioned affine maps. Study parity itineraries, symbolic conjugacies and carry dynamics. Adic dynamics alone does not prove the positive-integer Collatz conjecture.
- **Computational systems:** model carries and digit shifts as transducers; investigate minimal circuits and symbolic normal forms. Benchmark against ordinary radix arithmetic before claiming efficiency gains.
- **LLM/tokenization (speculative):** mixed-radix trees and finite Weyl transforms may suggest hierarchical representations or structured compression. No learning or compression advantage has been established here.

## 9. Implementation and verification plan

1. Build exact Python reference functions for canonical remainder, shift, removal, truncation, carry, and CRT. Test signed integers first; use finite residues for completion approximations.
2. Track precision explicitly: removing a digit from a residue modulo $n^k$ returns information modulo $n^{k-1}$. For mixed bases, division by $m$ requires modulus divisible by $m$ and reduces precision accordingly. Do not treat fixed-precision truncation as an exact infinite operator.
3. Exhaustively test bases 2–16 and signed integers -1000 through 1000 for the identities in sections 3–5. Add random large integers and CRT-compatible residues.
4. Implement Eisenstein integers as integer pairs, with exact multiplication $(a,b)(c,d)=(ac-bd,ad+bc-bd)$. Use a lattice fundamental domain or Smith normal form to choose canonical residues; verify quotient size and reconstruction.
5. Implement finite Weyl matrices and digit-branch isometries between successive finite levels. Verify exact algebraic identities where possible; report floating-point tolerance for numerical checks.
6. Formalize the integer identities in Lean using Euclidean division, then extend to inverse limits and algebraic-integer completions. Keep the nonlinear transformation identities separate from the linearized algebra.
7. Compare the resulting construction against existing literature before asserting novelty. Record counterexamples, hypotheses, and reproducible tests.

Suggested modules: `positional.py`, `crt_completion.py`, `mixed_radix.py`, `eisenstein.py`, `weyl.py`, `tests/`, and `lean/Positional.lean`.

## 10. Literature starting points (not freshly checked)

- Fernando Q. Gouvêa, *p-adic Numbers: An Introduction* — completions and expansions.
- Jean-Pierre Serre, *Local Fields* — local rings, valuations and extensions.
- J. W. S. Cassels and A. Fröhlich (eds.), *Algebraic Number Theory* — local/global arithmetic and adeles.
- Joachim Cuntz, “Simple C*-algebras generated by isometries,” *Communications in Mathematical Physics* 57 (1977), 173–185 — linearized digit-branch relations.
- Douglas Lind and Brian Marcus, *An Introduction to Symbolic Dynamics and Coding* — shift spaces and transducers.
- Daniel J. Bernstein and Jeffrey C. Lagarias, “The 3x+1 conjugacy map,” *Canadian Journal of Mathematics* 48 (1996), 1154–1169 — 2-adic Collatz dynamics.

## 11. Status and next decision

Established: adic completions, CRT decomposition, profinite integers, adeles, and standard Cuntz/Weyl relations. Derived here: explicit positional commutators, cross-base carry formula, commuting digit removals, and carry cocycle. Proposed: a unified multibase operator framework, Eisenstein cross-base experiments, and applications to the existing research program. No simulations, Lean proofs, repository integration, or novelty search were performed for this handoff.

The recommended first milestone is an exact multibase carry calculus on the profinite integers, followed by its Eisenstein analogue and a linear operator representation. This isolates the strongest concrete identities before attempting broader integrations.
