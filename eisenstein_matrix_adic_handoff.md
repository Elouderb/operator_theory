# Eisenstein tiles, matrix-adic loops and reconstruction from finite counts

Research handoff · 21 December 2026 · Companion to the Cyclic Adelic Operator Algebra notes

## 1. The question and the result

Can one matrix generate a planar tile, a positional arithmetic, and a reversible system joining the two infinite directions of a digit string? Can we then recover the geometry by counting states?

For the Eisenstein base $\beta=3+\omega$, the answer is yes, with one important qualification. Six **labeled** counts recover complex multiplication in a chosen coordinate frame. They do not specify the digit set or the tile boundary. The distinction matters if the long-term goal is to recover geometry from observations.

The example combines established digit tiling and algebraic dynamics with elementary deductions below. No priority claim or formal verification is implied. Section 9 contains a reproducible exact test. Section 10 proposes a first follow-up experiment.

## 2. From a matrix to two directions of convergence

Let $L=\mathbb Z^n$ and let $B$ be an integer matrix with all eigenvalues of modulus greater than one. Choose one digit per coset of $L/BL$, giving $|\det B|$ digits. Irreducibility here means that the characteristic polynomial is irreducible over $\mathbb Q$. It rules out proper nonzero rational invariant subspaces. Expansion supplies the convergence needed below. The two hypotheses play different roles.

| Object | Definition | What a digit does |
|---|---|---|
| Euclidean attractor | $\mathcal T=\{\sum_{j\ge1}B^{-j}d_{-j}\}$ | Selects a nested subtile |
| Adic completion | $A_B=\varprojlim L/B^jL$ | Selects a residue at increasing depth |
| Localized space | $V_B=\bigcup_{j\ge0}B^{-j}A_B$ | Allows inverse shifts |
| Localized lattice | $L_B=\bigcup_{j\ge0}B^{-j}L$ | Transfers finite amounts across the join |

The attractor satisfies $B\mathcal T=\bigcup_{d\in D}(\mathcal T+d)$. Whether translates by the original lattice tile with multiplicity one needs proof. The adic side always has unique digit strings for these coset representatives. It is naturally an additive group. Multiplication requires additional structure, supplied below by the Eisenstein ring.

For comparison, the companion matrix of $t^2-2$ squares to $2I$ and its completion in the power basis is $\mathbb Z_2[\sqrt2]$. Two shifts make one binary shift. The Eisenstein example will instead select one of two primes above 7.

### What closes at infinity

Use the anti-diagonal sign convention throughout. Set

$$
\Sigma_B=(\mathbb R^n\times V_B)/\{(v,-v):v\in L_B\},
\qquad T[x,z]=[Bx,Bz].
$$

This compact additive group is a matrix solenoid. One can first move the adic coordinate into $A_B$ by subtracting a finite principal part, then reduce the real coordinate modulo $L$. This gives compact representatives. The localized lattice is discrete because a localized lattice element integral on the adic side belongs to $L$.

For $v\in L$, the single digit $h_v=[v,0]=[0,v]$ satisfies

$$
\lim_{j\to-\infty}T^jh_v=0=\lim_{j\to+\infty}T^jh_v.
$$

Use the real representative on the left and the adic representative on the right. This homoclinic orbit realizes the intuition of joining the two infinities. It need never repeat. General infinite strings need not converge under iteration. Exact periodicity is a separate condition imposed in section 6.

## 3. Recovering Eisenstein arithmetic from the lattice

Take $\omega=e^{2\pi i/3}$, $\omega^2=-1-\omega$, $E=\mathbb Z[\omega]$. Coordinates $(a,b)$ mean $a+b\omega$. Use the following matrix and metric.

$$
M(a,b)=\begin{pmatrix}a&-b\\b&a-b\end{pmatrix},
\qquad G=\begin{pmatrix}1&-1/2\\-1/2&1\end{pmatrix}.
$$

Direct multiplication gives $M(z)M(w)=M(zw)$ and

$$
M(z)^\top GM(z)=N(z)G,\qquad
N(a+b\omega)=a^2-ab+b^2=\det M(z).
$$

The reverse construction starts with an oriented triangular translation lattice. Choose an origin, a unit translation, and a positive 120-degree rotation $W$. Then $W^2+W+I=0$ and $aI+bW$ acts as multiplication by $a+b\omega$. The oriented lattice supplies the ring once these choices are fixed. A hierarchy of inflated patches supplies a radix if inflation preserves the lattice and digit offsets represent the cosets. Bare adjacency leaves orientation, unit and substitution ambiguous.

## 4. A seven-child tile with terminating arithmetic

Choose

$$
\beta=3+\omega,\quad
B=\begin{pmatrix}3&-1\\1&2\end{pmatrix},\quad
\rho=1+\omega=e^{i\pi/3},\quad
D=\{0\}\cup\{\rho^k:0\le k<6\}.
$$

The characteristic polynomial $t^2-5t+7$ has discriminant $-3$. In physical coordinates the map scales lengths by $\sqrt7$ and rotates by $\arctan(\sqrt3/5)$. In lattice coordinates use $G$ for lengths.

### Exact digit extraction

Modulo $\beta$, $\omega\equiv-3$. The residue map is $a+b\omega\mapsto a-3b\pmod7$. Its kernel contains $\beta E$ and both have index seven, so they agree.

| Residue | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---|---|---|---|---|---|---|---|
| Digit | $0$ | $1$ | $\omega^2$ | $-\omega$ | $\omega$ | $-\omega^2$ | $-1$ |

Choose the digit $d$ from the table and replace $z$ by $(z-d)/\beta$. For $z\ne0$,

$$
|(z-d)/\beta|\le (|z|+1)/\sqrt7<|z|.
$$

The nonnegative integral norm decreases strictly, proving termination. Residues force uniqueness up to leading zeros. For example $2=\omega^2+\beta$. A carry changes direction as well as scale.

### Why the Gosper island tiles

Let $F=\{\sum_{j\ge1}\beta^{-j}d_{-j}\}$. Its seven pieces satisfy $\beta F=F+D$. By the lattice digit tiling theorem for an expanding radix with finite expansions of every lattice point, $F+E$ tiles the plane up to null overlaps. See Vince in section 11. Here is also a direct check.

1. Round $\beta^m x$ to a nearby lattice point and expand that point. Dividing back by $\beta^m$ places the approximation in $F+E$. The union is closed by compactness and local finiteness, so it covers the plane.
2. The seven pieces have total area exactly equal to that of $\beta F$, so overlaps have measure zero. The same holds at every depth.
3. Any two lattice offsets occur together at some finite depth by termination and zero padding. Thus their translates overlap only on a null set. The tile has area $\sqrt3/2$, the lattice covolume.

Two addresses sharing the first $m$ fractional digits have Euclidean separation at most $2\,7^{-m/2}/(\sqrt7-1)$. Two adic strings sharing their first $m$ digits agree modulo $\beta^m$. The Euclidean implication cannot generally be reversed near a subtile boundary.

## 5. Carrying through the join

Write $A_\beta=\varprojlim E/\beta^mE$ and $K_\beta=A_\beta[1/\beta]$. Section 2 becomes

$$
\Sigma_\beta=(\mathbb C\times K_\beta)/\Delta_- E[1/\beta].
$$

On representatives in $F\times A_\beta$, choose $d$ with $\beta x-d\in F$. Then

$$
T(x,z)=(\beta x-d,\beta z+d).
$$

To reverse from $(y,w)$, read $d=w\bmod\beta$ from the table and return $((y+d)/\beta,(w-d)/\beta)$. These formulas agree almost everywhere. On boundaries use quotient classes or retain the chosen digit address.

Example: $x=1/\beta$, $z=0$ moves to $(0,1)$. One digit passes from the tile into adic memory. Its future is $(0,\beta^j)$ and its distant past approaches zero through the plane.

## 6. Six boundary conditions and a reconstruction theorem

Rotation $R=M(1,1)$ satisfies $R^6=I$, $R^3=-I$, $RB=BR$ and $RD=D$. Thus $RF=F$ and rotation commutes with the solenoid shift. At length $N\ge1$, impose $\beta^N=\rho^k$ for $k=0,\dots,5$.

$$
C_{N,k}=E/(\beta^N-\rho^k)E,\qquad
P_{N,k}=|C_{N,k}|=|\det(B^N-R^k)|.
$$

These are finite quotient rings. The counts equal the number of solutions to $T^NX=R^kX$ on the solenoid. Indeed, put $a=\beta^N-\rho^k$. A solution lifts to a pair whose product by $a$ lies in the anti-diagonal lattice. Dividing lattice elements by $a$ identifies the kernel with $E[1/\beta]/aE[1/\beta]$. Since $a$ is coprime to $\beta$, localization leaves $E/aE$ unchanged. This argument identifies additive groups. The solenoid itself has no implied quotient-ring multiplication.

### Proposition

The labeled counts recover the oriented complex power $\beta^N$. Write $\theta=\arg\beta$. Expanding the norm gives

$$
P_{N,k}=7^N+1-\beta^N\rho^{-k}-\bar\beta^N\rho^k
=7^N+1-2\cdot7^{N/2}\cos(N\theta-k\pi/3).
$$

Multiply by $\rho^{mk}$ and average over $k$. Orthogonality of the sixth roots gives

$$
\widehat P_{N,m}=\frac16\sum_{k=0}^5 P_{N,k}\rho^{mk}
=\begin{cases}
7^N+1&m=0,\\
-\beta^N&m=1,\\
-\bar\beta^N&m=5,\\
0&m=2,3,4.
\end{cases}
$$

At $N=1$ this recovers $B$ in the chosen Eisenstein basis. At a single larger length it recovers the power. Two consecutive lengths recover the base by taking a ratio. Reversing twist labels conjugates the answer. The three vanishing modes are consistency checks.

| $k$ | 0 | 1 | 2 | 3 | 4 | 5 |
|---|---:|---:|---:|---:|---:|---:|
| $P_{1,k}$ | 3 | 4 | 9 | 13 | 12 | 7 |

The sum is 48 and the product is 117936. Generally

$$
\sum_k P_{N,k}=6(7^N+1),\qquad
\prod_k P_{N,k}=N_{K/\mathbb Q}(\beta^{6N}-1),\quad K=\mathbb Q(\omega).
$$

The product follows from $\prod_k(t-\rho^k)=t^6-1$. This count identity alone gives no direct-product decomposition of rings. Counts include all fixed solutions, even those of smaller period.

### A shorter measurement scheme

Put $\beta^N=a+b\omega$ and $s=7^N+1$. Then $s-P_{N,0}=2a-b$ and $s-P_{N,1}=a+b$. Thus

$$
a=(2s-P_{N,0}-P_{N,1})/3,\qquad b=s-P_{N,1}-a.
$$

Only two neighboring twists are needed when the norm is known. Otherwise use $s=(P_{N,0}+P_{N,3})/2$. For the first row this gives $(3,1)$. This is a useful exact baseline for any proposed reconstruction algorithm.

## 7. Reflection and the two primes above seven

Conjugation is $J=\begin{pmatrix}1&-1\\0&-1\end{pmatrix}$. We have $J^2=I$, $JRJ=R^{-1}$ and

$$
B_+=B,\quad B_-=JBJ=\begin{pmatrix}2&1\\-1&3\end{pmatrix},
\qquad B_+B_-=7I,\quad B_++B_-=5I.
$$

Reflection exchanges the two handed tiles and the two prime completions. The pair carries the order-12 dihedral action. A reflection symmetry of either individual tile does not follow.

The factors $\beta$ and $\bar\beta$ of 7 are relatively prime. The residue maps send $\omega$ to 4 and 2 modulo 7 respectively. Both roots of $t^2+t+1$ are simple modulo 7 and lift uniquely. Thus each completion is isomorphic to $\mathbb Z_7$, while completion at the integer 7 retains both factors.

To let both multipliers act invertibly together use

$$
X=(\mathbb C\times K_\beta\times K_{\bar\beta})/
\{(v,-v,-v):v\in E[1/7]\}.
$$

| Multiplier | Complex length | $\beta$-adic magnitude | $\bar\beta$-adic magnitude |
|---|---:|---:|---:|
| $\beta$ | $\sqrt7$ | $1/7$ | 1 |
| $\bar\beta$ | $\sqrt7$ | 1 | $1/7$ |
| $7$ | 7 | $1/7$ | $1/7$ |
| $q=\beta/\bar\beta$ | 1 | $1/7$ | 7 |

The product of the **squared** complex magnitude and the two local magnitudes is one. The ratio $q$ rotates the plane by about 38.21 degrees. Its nonzero prime valuations rule out finite order, hence its powers are dense on the unit circle. They need not preserve an individual tile.

The two valuations distinguish the independent powers of the two bases. Adjoining unit rotations and reflection gives $(\mathbb Z^2\times C_6)\rtimes C_2$, with reflection swapping exponents and inverting the unit. The scale and ratio generators alone span the index-two sublattice of exponent pairs of equal parity.

**Scope warning.** The single-prime homoclinic proof uses contraction in every retained finite coordinate. On $X$, multiplication by $\beta$ preserves the other local magnitude. Use multiplication by 7 to recover simultaneous contraction. The finite counts in section 6 refer to the single-prime system.

## 8. Connection to observation operators

On $L^2(\Sigma_B)$ take $Uf=f\circ T$. The dual group is $\bigcup_{j\ge0}(B^\top)^{-j}\mathbb Z^2$. For integer $j$ let $E_j$ project onto characters with frequencies in $(B^\top)^{-j}\mathbb Z^2$. Pullback sends frequency $\xi$ to $B^\top\xi$, giving

$$
UE_jU^{-1}=E_{j-1},\qquad [E_j,U]U^{-1}=E_j-E_{j-1}.
$$

This isolates one resolution band. Rotation preserves each band because it commutes with the base and is unimodular. For $Sf=f\circ R$ the six projections $\Pi_m=\frac16\sum_k\rho^{-mk}S^k$ therefore commute with $E_j$. The products $\Pi_m(E_j-E_{j-1})$ resolve scale and angular symmetry together. The vanishing count modes in section 6 do **not** imply empty function-space sectors.

## 9. Exact verification in Python

Run with Python 3. No external dependencies are needed. All coordinates are integer pairs in the basis $(1,\omega)$.

```python
from math import prod

def mul(x, y):
    a, b = x
    c, d = y
    return a*c-b*d, a*d+b*c-b*d

def norm(x):
    a, b = x
    return a*a-a*b+b*b

units = [(1,0), (1,1), (0,1), (-1,0), (-1,-1), (0,-1)]
digits = {(a-3*b) % 7: (a,b) for a,b in [(0,0)] + units}
assert len(digits) == 7
for i in range(-40, 41):
    for j in range(-40, 41):
        z = i,j
        while z != (0,0):
            a,b = z
            c,d = digits[(a-3*b) % 7]
            u,v = mul((a-c,b-d), (2,-1))
            assert u % 7 == v % 7 == 0
            z = u//7, v//7
            assert norm(z) < norm((a,b))

z = (1,0)
for n in range(1, 65):
    z = mul(z, (3,1))
    a,b = z
    p = [norm((a-u,b-v)) for u,v in units]
    if n == 1:
        assert p == [3,4,9,13,12,7]
    s = (p[0]+p[3])//2
    assert s == 7**n+1 and sum(p) == 6*s
    assert 3*a == 2*s-p[0]-p[1] and b == s-p[1]-a
    sixth = (1,0)
    for _ in range(6):
        sixth = mul(sixth,z)
    assert prod(p) == norm((sixth[0]-1,sixth[1]))
    expected = [(6*s,0),(-6*a,-6*b),(0,0),(0,0),(0,0),
                (-6*(a-b),6*b)]
    for m in range(6):
        terms = [mul((p[k],0),units[m*k % 6]) for k in range(6)]
        assert tuple(map(sum,zip(*terms))) == expected[m]
print("Passed 6561 digit inputs and 64 loop lengths")
```

## 10. Next experiment: what can the counts miss?

Keep $B$ fixed. Compare $D$ with $D'=D+1$. The new attractor is $F+1/(\beta-1)$ by summing the geometric series. Every twisted count stays identical. This already proves that counts cannot recover the placement of a tile. For a test that also changes shape, modify just one digit by a multiple of $\beta$, then separately check termination, overlaps and the translation lattice. The original norm descent may fail.

A practical next step is to construct the neighbor graph. Start with nonzero lattice offsets $v$ satisfying $|v|\le2/(\sqrt7-1)$, the diameter bound. For the original tile these are precisely the six units. For every pair $d,e\in D$ draw the labeled transition

$$
v\longrightarrow \beta v+e-d
$$

whenever the target remains in the candidate set. This comes from expanding two points in $F$ separated by $v$. Remove vertices with no infinite continuation. Bounded infinite paths recover actual contacts by summing the digit series. Recompute the radius bound for modified digits. Compare labeled transitions, contact multiplicities and the action of rotation, then test which data distinguish tilings with identical loop counts.

A useful research target is a reconstruction theorem with explicit assumptions on what the observer knows. Separate the linear base, the lattice frame, the digit representatives and the boundary geometry. The first is already recoverable from a few labeled counts. The last two require additional observations.

## 11. Reading and provenance

- [Andrew Vince, Digit Tiling of Euclidean Space](https://www.math.uni-bielefeld.de/~frettloe/papers/vince-digitt.pdf) covers expanding matrices, digit tiles and lattice tilings.
- [GosperReplicate mathematical documentation](https://metacpan.org/pod/Math::PlanePath::GosperReplicate) gives the complex base and six unit directions plus zero. Coordinate and orientation conventions vary.
- [Douglas Lind and Klaus Schmidt, Homoclinic Points of Algebraic Z^d-Actions](https://sites.math.washington.edu/~lind/Papers/HomoclinicPoints.pdf) gives the dynamical setting for convergence in both time directions.
- Prior project note: cyclic_adelic_operator_algebra_handoff.md. The anti-diagonal convention and observation commutator above follow that scalar construction.

The count identities, reconstruction formulas and suggested experiments are derived here from the stated definitions. The references provide background. They do not establish novelty for the combined framework.
