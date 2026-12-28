# Hilbert’s Hotel, positional evaluation and transcendence

**Research handoff · 27 December 2026 · For the main mathematics agent**

**Question.** How much arithmetic information can a bounded rearrangement of an infinite set change while leaving its population and asymptotic observations intact?

**Main result.** One fixed rearrangement of the even rooms moves each guest at most one step. It changes rational evaluations to transcendental ones simultaneously in every integer base $b\ge2$ over the reals and in every $\mathbb Q_p$ with $p\mid b$. The two populations differ by at most one in every initial window. Their generating functions differ by a quantity tending to zero along the real radius, yet one extends meromorphically and the other has a natural boundary.

**Stronger result in §4.** For any prescribed finite derivative order, a periodic starting hotel and one-step rearrangement can hide the change from all radial derivative comparisons through that order. The pair depends on the order. This is the first result to audit.

These are elementary derivations for review. No novelty claim or Lean verification is implied. The repository mapping uses the prior positional and solenoid handoffs. The current repository revision was unavailable for comparison.

## 1. Objects and observations

A hotel has rooms $\mathbb N_0$ and occupancy $A\subseteq\mathbb N_0$. Use the same room labels for both hotels. Write

$$
N_A(M)=\#(A\cap[0,M)),\qquad F_A(z)=\sum_{n\in A}z^n.
$$

The formal series determines the set exactly. The following operations retain different amounts of information.

| Observation | Formula | Interpretation |
|---|---|---|
| Prefix population | $N_A(M)$ | Exact count before room $M$ |
| Abel density | $\lim_{r\uparrow1}(1-r)F_A(r)$ | Smoothed population fraction, when defined |
| Real digits | $F_A(1/b)$ | Exponents become positions to the right of the radix point, with room zero the units digit |
| Local digits | $F_A(b)\in\mathbb Q_p$, $p\mid b$ | Converges since $\lvert b\rvert_p<1$ |
| Boundary behavior | Germs of $F_A$ from the open unit disk | Tests analytic continuation |

For integer $b$, the local evaluations together live in $\varprojlim_k\mathbb Z/b^k\mathbb Z\cong\prod_{p\mid b}\mathbb Z_p$. Transcendence here always means over $\mathbb Q$ in each field separately. No joint algebraic independence is asserted.

A bijection $f:A\to B$ with $|f(n)-n|\le D$ gives $N_A(M-D)\le N_B(M)\le N_A(M+D)$ for $M\ge D$. Thus $|N_B(M)-N_A(M)|\le D$. Starting from the **full** half-line, an injection with that bound can free at most $D$ rooms. Our examples instead start with periodic vacancies, allowing infinitely many disjoint moves in one synchronized round. Work, parallel time and displacement are distinct costs.

## 2. The basic construction

Take $A=2\mathbb N_0$, $K=\{n!:n\ge2\}$ and $B=(A\setminus K)\cup(K+1)$. Every source is even and every destination odd. The moves $2\to3$, $6\to7$, $24\to25$, $120\to121$, … do not collide.

With $T(z)=\sum_{n\ge2}z^{n!}$, direct coefficient comparison gives

$$
F_A(z)=\frac1{1-z^2},\qquad F_B(z)-F_A(z)=(z-1)T(z).
$$

**Counts.** The prefix difference is $-1$ exactly when $M=n!+1$ for some $n\ge2$ and zero otherwise. Both densities are $1/2$. The moved subset has density zero.

**Radial limit.** For any integer $q\ge1$, factorial gaps eventually exceed $q$. Bounding the tail of $T(r)$ by $1/(1-r^q)$ shows $\limsup_{r\uparrow1}(1-r)T(r)\le1/q$. Let $q\to\infty$. Thus even the unnormalized difference tends to zero.

**Arithmetic.** At $z=1/b$ and locally at $z=b$, the rational term is defined and the coefficient $z-1$ is nonzero. Section 3 proves transcendence of both values of $T$. A nonconstant rational affine change preserves transcendence. Every finite truncation of the relocation rule still gives rational values on both sides.

**Complex boundary.** If $\zeta$ has order $q$, then $\zeta^{n!}=1$ for $n\ge q$. Hence $T(r\zeta)$ diverges in real part as $r\uparrow1$. Roots of unity are dense, so no boundary arc admits analytic continuation. On every arc we can avoid $\pm1$ and divide out $z-1$ after subtracting $F_A$. Thus $F_B$ also has the unit circle as a natural boundary. The vanishing difference along the radius at 1 does not supply a complex germ there.

## 3. A common proof in the real and local fields

**Lemma.** Let $0<a_1<a_2<\cdots$ be integers with $\limsup a_{j+1}/a_j=\infty$. Put $U(z)=\sum_j z^{a_j}$. For every integer $b\ge2$, both $U(1/b)$ and $U(b)$ in each $\mathbb Q_p$ for $p\mid b$ are transcendental.

Fix a nonzero $Q\in\mathbb Z[X]$ of degree $d\ge1$. Work along a subsequence of unbounded ratios. All truncations in either sequence are distinct rationals, so only finitely many can be roots of $Q$.

**Real proof.** Set $R_j=\sum_{i\le j} b^{-a_i}$. Its denominator divides $b^{a_j}$ and the tail is at most $2b^{-a_{j+1}}$. If the limit were a root, boundedness of $Q'$ on the containing compact interval would imply

$$
b^{-da_j}\le |Q(R_j)|\le C b^{-a_{j+1}},
$$

which fails along the chosen subsequence.

**Local proof.** Set $P_j=\sum_{i\le j} b^{a_i}$ and $e=v_p(b)>0$. The local tail has valuation $e a_{j+1}$ because the first omitted term has uniquely least valuation. An integer polynomial is 1-Lipschitz on $\mathbb Z_p$ by factoring $Q(x)-Q(y)$. If the local limit were a root, $p^{e a_{j+1}}$ would divide the nonzero integer $Q(P_j)$. In ordinary absolute value,

$$
p^{e a_{j+1}}\le |Q(P_j)|\le C' b^{d a_j},
$$

since $P_j\le2b^{a_j}$. This fails as soon as the ratios are sufficiently large. The factor $e\log p/\log b$ matters in composite bases. This completes the proof.

**Scope.** The lemma is sufficient only. It does not decide squares or powers of two. For §2 apply it to the moved rooms, since the occupied sets themselves have bounded gaps.

## 4. Extension to arbitrary finite derivative order

**Claim.** For each $k\ge0$, there are a periodic $A_k$ and a one-step rearrangement $B_k$ such that

$$
\lim_{r\uparrow1}\frac{d^j}{dr^j}(F_{B_k}-F_{A_k})(r)=0
\qquad(0\le j\le k),
$$

with the same simultaneous rational-to-transcendental change and natural boundary as in §2.

**Block design.** Set $m=k+1$, $L=2^m$ and form the finite Thue–Morse polynomial

$$
P_m(z)=\prod_{i=0}^{m-1}(1-z^{2^i})
=\sum_{t=0}^{L-1}(-1)^{s_2(t)}z^t,
$$

where $s_2(t)$ counts binary ones. The identity follows by selecting subsets of the powers of two. The zero at 1 has exact order $m$.

Repeat the pattern of occupied positive coefficients in every length-$L$ block to obtain $A_k$. At block indices $n!$ for $n\ge2$, swap positive and negative occupancy to obtain $B_k$. Every adjacent pair $(2u,2u+1)$ has opposite signs. The swap moves exactly one occupant one room within each pair. The prefix discrepancy is at most one, both densities are $1/2$, and the modified blocks have density zero.

$$
F_{A_k}(z)=\frac{\sum_{0\le t<L,\ s_2(t)\ \mathrm{even}} z^t}{1-z^L},
\qquad F_{B_k}-F_{A_k}=-P_m(z)T(z^L).
$$

Section 3 applies to exponents $Ln!$. The polynomial factor is nonzero at $1/b$ and $b$. The roots-of-unity argument still works away from the finitely many exceptional points.

**Derivative estimate.** Put $h=1-r$ and $V(r)=T(r^L)$. The zero-density argument gives $V(r)=o(h^{-1})$. For fixed $j$ and $r>1/2$, each term of $V^{(j)}(r)$ is at most $C_jh^{-j}r^{a/2}$ for exponent $a=Ln!$, since $(ha)^j e^{-ha/2}$ is bounded. Summation yields

$$
V^{(j)}(r)\le C_j h^{-j}V(\sqrt r)=o(h^{-j-1}).
$$

For $0\le i\le j\le k$, $P_m^{(i)}(r)=O(h^{m-i})$. Leibniz gives a total $o(h^{m-j-1})=o(1)$. This compares derivatives of the **difference**. The individual functions have poles or divergent behavior at 1.

**Small example.** For $k=1$ use $L=4$, repeat occupancy 1001 and flip selected blocks to 0110. The correction in block $u$ is $-z^{4u}(1-z)(1-z^2)$. Both the number of guests and the sum of their room indices agree within each block. Higher $k$ gives agreement of all block moments through degree $k$.

**Quantifiers.** This proves one pair for each finite $k$. A single pair working for every $k$ would require another argument. No finite nonzero polynomial has infinite vanishing order.

## 5. Operators and the earlier infinity model

Let $S$ multiply a series by $z$, $C_qF(z)=F(z^q)$ and $E=z\partial_z$. Then

$$
[E,S]=S,\quad EC_q=qC_qE,\quad C_qS=S^qC_q.
$$

Thus §4 is the explicit operator $-\prod_{i<m}(I-S^{2^i})C_LT$. Each factor is a finite difference. On coefficient sequences the product can produce signed multiplicities. The paired block construction proves that the final occupancy stays binary.

Set $\varepsilon=1-z$ and $\Omega=1/\varepsilon$. The full hotel satisfies $(I-S)\Omega=1$. In a Laurent expansion, $\Omega+c$ and $\Omega$ have equal leading terms while $2\Omega$ retains multiplicity two. Exact zero has no field inverse. The convention $a\oslash0=a\Omega$ uses a chosen regulator. A natural boundary prevents us from assuming that every hotel has a convergent Laurent expansion around 1.

For $F=\varepsilon^{-d}A(z)$ with $A$ analytic and $A(1)\ne0$, the limits of $\varepsilon F'/F$ and $\varepsilon^d F$ recover $d$ and $A(1)$. L’Hôpital compares ratios under its usual hypotheses, including convergence of the derivative ratio and an eventually nonzero denominator derivative. Section 4 gives a concrete limitation on what a finite list of radial derivatives can distinguish. It does not justify differentiating arbitrary asymptotic equivalences.

## 6. Two positional constructions to keep separate

**Shared one-sided word.** At prime base $p$, evaluate the same coefficients at $1/p$ and locally at $p$. Shifting all occupied indices forward acts by $(x,y)\mapsto(x/p,py)$, contracting both local metrics by $1/p$.

**Two-sided solenoid.** In the earlier convention $\Sigma_p=(\mathbb R\times\mathbb Q_p)/\{(u,-u):u\in\mathbb Z[1/p]\}$, choose $r\in[0,1)$ and $y\in\mathbb Z_p$. With $a=\lfloor pr\rfloor$, digit transfer is $(r,y)\mapsto(pr-a,py+a)$. This uses different halves of a two-sided word. Each finite transfer preserves algebraicity of each coordinate because its affine map is invertible over $\mathbb Q$. The two dynamics have different formulas. Local evaluation is a change of completion, not complex analytic continuation.

## 7. Work plan for the main agent

1. **Audit §4 first.** Verify the sign convention, pairwise bijection, derivative estimate and quantifiers. Compare the moment cancellation with the Prouhet–Thue–Morse construction and the gap lemma with Liouville approximation. Establish prior art before making novelty claims.
2. **Formalize the finite core.** Prove the product expansion by induction, the pair swap, prefix bound and equality of moments. Then separate real approximation and local divisibility into independent lemmas. Use exact arithmetic. Finite samples cannot certify transcendence.
3. **Investigate all orders.** Can one fixed pair be invisible to every radial derivative? Varying block lengths destroys the simple periodic baseline unless handled carefully. Track binary occupancy, displacement, cancellation and approximation heights independently.
4. **Test the base-β boundary.** The proof covers all positive integer bases. For algebraic noninteger $\beta>1$, first choose places with $|\beta|_v<1$, then bound all conjugate contributions to heights. Algebraic units may have no contracting finite place. Check admissibility separately if the repository requires greedy digits.
5. **Compare observation operators.** Determine which repository projections act on room indices, digits or solenoid characters. Establish an intertwining identity before identifying their commutators. As controls, use finite flips, periodic flips, factorial flips and powers-of-two flips. The last case lies outside §3.

**Requested return.** A dependency-ordered theorem list, any failed hypotheses with counterexamples, a repository mapping pinned to a commit, and a verdict on the all-orders problem. Separate established results from conjectures.

## 8. Reproducible finite check

Run with Python 3. For each order this checks the moment identities, exact displacement and every prefix in 26 blocks. The infinite estimates above are separate.

~~~python
from math import factorial
for k in range(7):
    L = 2 ** (k + 1)
    signs = [(-1)**t.bit_count() for t in range(L)]
    for j in range(k + 1):
        assert sum(s*t**j for t, s in enumerate(signs)) == 0
    assert sum(s*t**(k+1) for t, s in enumerate(signs)) != 0
    flips = {factorial(n) for n in range(2, 5)}
    delta = 0
    for u in range(26):
        for t in range(0, L, 2):
            a = t + int(signs[t] < 0)
            b = a ^ int(u in flips)
            assert abs(a-b) == int(u in flips)
            for room in (t, t+1):
                delta += int(room == b) - int(room == a)
                assert abs(delta) <= 1
        assert delta == 0
    print(k, L, "ok")
~~~

## 9. Context and references

- Project target [Elouderb/operator_theory](https://github.com/Elouderb/operator_theory). Prior internal notes are named **cyclic_adelic_operator_algebra_handoff.md** and **adic_positional_operator_handoff.md**. The proofs above are self-contained.
- [Encyclopedia of Mathematics, Hadamard’s gap theorem](https://encyclopediaofmath.org/wiki/Hadamard_theorem) gives a general natural-boundary criterion. Section 2 uses the simpler roots-of-unity proof specific to factorials.
- [OpenStax, L’Hôpital’s rule](https://openstax.org/books/calculus-volume-1/pages/4-8-lhopitals-rule) and [PlanetMath, Stolz–Cesàro theorem](https://planetmath.org/stolzcesarotheorem) provide the continuous and discrete ratio background. Neither is needed for the transcendence proof.
