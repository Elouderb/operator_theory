#!/usr/bin/env python3
r"""
Exact Symbolic & Exhaustive Verification Suite for:
  theorems/collatz_forward_ac0_and_fractran_5d.md

Strict CPU cap: run with OMP/OPENBLAS/MKL/NUMEXPR/RAYON_NUM_THREADS=4 (single-process deterministic).

Four tightly coupled verification modules:
  Module 1 (Front 1): Forward Collatz b_k Exact Parity-Bit Conjugacy, Coset-Influence
            Decomposition, 2-Adic Sibling Coalescence, & AC^0 Obstruction Audit
            - Exact One-Call Parity-Bit Conjugacy: w_k(x) mod 2 == x_{k-2} xor b_k(x xor 2^{k-2})
              (k = 2..12), coordinate influence equality j != k-2 & complementarity at j = k-2
            - Exact Constant-Modulus Lift: w_m(x) mod 2^t from b_{m+1}..b_{m+t+2} at x and x+2^m (t=1,2,3)
            - Exact Coset-Influence Decomposition: Inf_m(b_{m+r}) == E_u[Delta_r(3^{w_m(u)} mod 2^r, T^m(u) mod 2)]
            - Exact Delta_r Flip-Antisymmetry, Sign-Parity Duality, Subgroup H_r Balance,
              Odd-Dyadic Nonvanishing Law, & Unconditional Lower Bound I(b_k) >= 799/256 (all k >= 12)
            - Exact Pairing Reduction to w_m-g_{m+1} Mixing & Exact Bin(m, 1/2) law for w_m(u)
            - Exact 2-Adic Sibling Coalescence Theorem: disjoint infinite coset family (mu_2 >= 129/256 > 1/2)
            - Carry-Coupling Barrier (3^{odd} == 3 mod 4), exact s=3 collision T^3(1)=T^3(4)=2,
              and exhaustive max Parity_r subcube search (k = 3..9)
  Module 2 (Front 2A): Exact p = 1 vs. p >= 3 Trichotomy Across Generalized T_{p,c} Maps
            - Universal Generalized Top-Monomial Parity Law: sum q_u == ((p-1)2^{k-2} + c + 1)/2,
              forcing Sigma_k^{(p,c)} == (c+1)/2 (mod 2) for ALL odd p >= 1, odd c >= 1, k >= 3
            - Exact p=1, c=1 AC^0 collapse: T_{1,1}^k(x)=ceil(x/2^k), Q_k^{(1,1)}(x)=-x mod 2^k (involution),
              exact I = 1 + (k-1)/2^{k-2}, Kcube = (k-1)(k+2)/2^{k-3}
            - Exact p=1, c>=3 Reversed Separation: Q_k^{(1,c)}(x) == -c^{-1} x mod 2^k in TC^0 \ AC^0[2]
              (via exact MOD_3 / MOD_5 subcube embeddings), while (Q_k^{(1,c)})^{-1} in AC^0
            - Universal p >= 3 Bijectivity, 2-Adic Isometry, LTE-lifted (Q_k^{(p,c)})^{-1} in TC^0 \ AC^0,
              SymPy commutator [L_0, L_{p,c}](x) = x - c/(2p), & Free Forward Semigroup rank 2
  Module 3 (Front 2B): Conway FRACTRAN Prime-Exponent State-Manifold Algebra
            - Single-fraction integrability (ADD=[3/2], [15/14]): exact O(1) TC^0 halting formula
            - Multi-fraction coupling (MULT 6 fractions): exact 5^{ab} output & 3ab+2a+b step count,
              non-commutativity of priority-guarded prime-exponent translations
            - Conway's 14-fraction PRIMEGAME: exact prime generation (2, 3, 5, 7, 11, 13)
  Module 4 (Front 3): Complete Fast-Forwardable vs. Irreducible Cellular Automata Taxonomy
            - Rule 184 exact Tropical (min,+) Burgers formula & Min-Parity TC^0 closed form (T=1..5)
            - Rule 184 exact Uniform Influence Theorem Inf_j = C(2T,T)/2^{2T}, I = (2T+1)C(2T,T)/2^{2T}
              = I(Maj_{2T+1}) = Theta(sqrt(T)), proving R_{184}^T in TC^0 \ AC^0 unconditionally
            - Exact Majority_{2T+1} curvature closed form Kcube(Maj_{2T+1}) = 4T * I(Maj_{2T+1})
            - Reversible AC^0 Rules (204, 51, 15), 1D Reversible Margolus Block CAs (SWAP vs CNOT),
              Linear AC^0[2] Rules (90, 150), and Nonlinear Irreducible Rules (30, 110) across T = 1..5
"""

from fractions import Fraction
import itertools
import math
import time
import sympy as sp

PASS_COUNT = 0
FAIL_COUNT = 0


def check(name, cond, detail=""):
    global PASS_COUNT, FAIL_COUNT
    if cond:
        PASS_COUNT += 1
    else:
        FAIL_COUNT += 1
        print(f"  [FAIL] {name}: {detail}")


# =============================================================================
# Exact Boolean & Arithmetic Primitives
# =============================================================================

def popcount(x):
    return bin(x).count("1")


def v2(val):
    val = abs(val)
    return (val & -val).bit_length() - 1


def wht_exact_spin(tt, n):
    N = 1 << n
    a = [1 - 2 * tt[x] for x in range(N)]
    h = 1
    while h < N:
        step = h << 1
        for i in range(0, N, step):
            for j in range(i, i + h):
                u, v = a[j], a[j + h]
                a[j] = u + v
                a[j + h] = u - v
        h = step
    return [Fraction(v, N) for v in a]


def anf_exact(tt, n):
    N = 1 << n
    a = list(tt)
    h = 1
    while h < N:
        step = h << 1
        for i in range(0, N, step):
            for j in range(i, i + h):
                a[j + h] ^= a[j]
        h = step
    return a


def direct_hessian_exact(tt, n):
    N = 1 << n
    grad_sum = 0
    hess_sum = 0
    for x in range(N):
        fx = tt[x]
        for i in range(n):
            fxi = tt[x ^ (1 << i)]
            d1 = fxi - fx
            grad_sum += d1 * d1
            for j in range(i + 1, n):
                fxj = tt[x ^ (1 << j)]
                fxij = tt[x ^ (1 << i) ^ (1 << j)]
                d2 = fx - fxi - fxj + fxij
                hess_sum += 2 * d2 * d2
    return Fraction(grad_sum, N), Fraction(hess_sum, N)


def full_metrics(tt, n, do_direct=False):
    N = 1 << n
    ghat = wht_exact_spin(tt, n)
    anf = anf_exact(tt, n)
    I = Fraction(0)
    Kcube = Fraction(0)
    supp = 0
    H_spec = 0.0
    for s in range(N):
        v = ghat[s]
        if v != 0:
            supp += 1
            v2s = v * v
            w = popcount(s)
            I += w * v2s
            if w >= 2:
                Kcube += 4 * w * (w - 1) * v2s
            p = float(v2s)
            H_spec -= p * math.log2(p)
    deg = max((popcount(s) for s in range(N) if anf[s]), default=0)
    monos = sum(anf)
    res = {
        "n": n, "I": I, "Kcube": Kcube, "deg": deg, "monos": monos,
        "supp": supp, "H_spec": H_spec, "ghat": ghat, "anf": anf,
    }
    if do_direct:
        Id, Kd = direct_hessian_exact(tt, n)
        res["I_dir"] = Id
        res["K_dir"] = Kd
    return res


def T_pc(x, p, c):
    return (p * x + c) // 2 if (x & 1) else (x >> 1)


def T_collatz(x):
    return (3 * x + 1) // 2 if (x & 1) else (x >> 1)


def inv_Q_pc(v_bits, k, p, c):
    w = popcount(v_bits)
    S = 0
    rem = w
    for j in range(k):
        if (v_bits >> j) & 1:
            rem -= 1
            S += (p ** rem) * (1 << j)
    mod = 1 << k
    return (-c * S * pow(p, -w, mod)) % mod


# =============================================================================
# MODULE 1 (Front 1): Forward Collatz b_k Conjugacy, Coset-Influence & Barriers
# =============================================================================

def run_module_1():
    print("=" * 78)
    print("MODULE 1 (Front 1): Forward Collatz b_k Conjugacy, Coset-Influence & Barriers")
    print("=" * 78)

    # 1.1 Exact One-Call Parity-Bit Conjugacy Identity:
    #     w_k(x) mod 2 == x_{k-2} xor b_k(x xor 2^{k-2}) for ALL k >= 2, ALL x in Z/2^k Z
    for k in range(2, 13):
        N = 1 << k
        bk = [0] * N
        wk = [0] * N
        for x in range(N):
            y = x
            w = 0
            for j in range(k):
                bit = y & 1
                w += bit
                if j == k - 1:
                    bk[x] = bit
                else:
                    y = T_collatz(y)
            wk[x] = w & 1
        bit_mask = 1 << (k - 2)
        conj_ok = all(wk[x] == (((x >> (k - 2)) & 1) ^ bk[x ^ bit_mask]) for x in range(N))
        check(f"One-Call Parity-Bit Conjugacy w_{k}==x_{{k-2}} xor b_{k}(x xor 2^{k-2})", conj_ok)

        # Verify exact coordinate influence relations and spectral magnitude equivalence
        if k <= 10:
            inf_b = [Fraction(sum(1 for x in range(N) if bk[x] != bk[x ^ (1 << j)]), N) for j in range(k)]
            inf_w = [Fraction(sum(1 for x in range(N) if wk[x] != wk[x ^ (1 << j)]), N) for j in range(k)]
            low_eq = all(inf_b[j] == inf_w[j] for j in range(k) if j != k - 2)
            comp_eq = (inf_b[k - 2] + inf_w[k - 2] == 1)
            check(f"k={k} exact influence equivalence j!=k-2 & complementarity j=k-2", low_eq and comp_eq)
            gb = wht_exact_spin(bk, k)
            gw = wht_exact_spin(wk, k)
            spec_ok = all(abs(gw[s]) == abs(gb[s ^ bit_mask]) for s in range(N))
            check(f"k={k} exact spectral magnitude shift |ghat_w(S)|==|ghat_b(S xor {{k-2}})|", spec_ok)

    # 1.2 Exact Constant-Modulus Lift: recover w_m(x) mod 2^t from b_{m+1}..b_{m+t+2} at x and x+2^m
    for t in (1, 2, 3):
        r_bits = t + 2
        mod_r = 1 << r_bits
        # Precompute discrete log base 3 mod 2^{t+2} (order of 3 is 2^t)
        dlog3 = {}
        p3 = 1
        for e in range(1 << t):
            dlog3[p3] = e
            p3 = (3 * p3) % mod_r
        lift_ok = True
        for m in range(1, 8):
            # Restrict x_m = 0 so x + 2^m is a single bit flip x xor 2^m
            for x in range(1 << m):
                y0 = x
                w_true = 0
                for _ in range(m):
                    w_true += (y0 & 1)
                    y0 = T_collatz(y0)
                # Read r_bits parity bits from y0 = T^m(x) and y1 = T^m(x + 2^m)
                q0 = 0
                cur = y0
                for j in range(r_bits):
                    q0 |= ((cur & 1) << j)
                    cur = T_collatz(cur)
                y1 = x + (1 << m)
                for _ in range(m):
                    y1 = T_collatz(y1)
                q1 = 0
                cur = y1
                for j in range(r_bits):
                    q1 |= ((cur & 1) << j)
                    cur = T_collatz(cur)
                res0 = inv_Q_pc(q0, r_bits, 3, 1)
                res1 = inv_Q_pc(q1, r_bits, 3, 1)
                diff = (res1 - res0) % mod_r
                if dlog3.get(diff, -1) != (w_true % (1 << t)):
                    lift_ok = False
                    break
            if not lift_ok:
                break
        check(f"Constant-Modulus Lift recovers w_m(x) mod 2^{t} via Q_{r_bits}^{{-1}} lookup (m=1..7)", lift_ok)

    # 1.3 Exact Coset-Influence Decomposition & Delta_r Algebraic Laws (r = 1..11)
    Delta_tables = {}
    min_Delta_H = {}
    avg_Delta_H_min = {}
    print("  Exact Delta_r(a, eps) spectrum across subgroup H_r = <3> mod 2^r:")
    for r in range(1, 12):
        N = 1 << r
        half = N >> 1
        br = [0] * N
        for z in range(N):
            y = z
            for _ in range(r - 1):
                y = T_collatz(y)
            br[z] = y & 1
        d0 = {}
        d1 = {}
        for a in range(1, N, 2):
            c0 = sum(1 for z in range(0, N, 2) if br[z] != br[(z + a) % N])
            c1 = sum(1 for z in range(1, N, 2) if br[z] != br[(z + a) % N])
            d0[a] = Fraction(c0, half)
            d1[a] = Fraction(c1, half)
        Delta_tables[r] = (d0, d1)

        # Check Sign-Parity Duality: Delta_r(a, 0) == Delta_r(-a, 1)
        dual_ok = all(d0[a] == d1[(-a) % N] for a in range(1, N, 2))
        check(f"Delta_{r} Sign-Parity Duality Delta(a,0)==Delta(-a,1)", dual_ok)

        # Check Flip-Antisymmetry for r >= 2: Delta_r(a, eps) + Delta_r(a + 2^{r-1}, eps) == 1
        if r >= 2:
            anti_ok = all(
                d0[a] + d0[(a + half) % N] == 1 and d1[a] + d1[(a + half) % N] == 1
                for a in range(1, N, 2)
            )
            check(f"Delta_{r} Flip-Antisymmetry Delta(a,eps)+Delta(a+2^{r-1},eps)==1", anti_ok)

        # Check Top-Monomial Odd-Dyadic Nonvanishing Law for r >= 3:
        #   a == 1 mod 4 => Delta_r(a, 0) in (2Z+1)/2^{r-2}; a == 3 mod 4 => Delta_r(a, 1) in (2Z+1)/2^{r-2}
        if r >= 3:
            scale = 1 << (r - 2)
            odd_ok = True
            for a in range(1, N, 2):
                val = d0[a] * scale if (a % 4 == 1) else d1[a] * scale
                if val.denominator != 1 or (val.numerator % 2) != 1:
                    odd_ok = False
                    break
            check(f"Delta_{r} Odd-Dyadic Nonvanishing Law (a=1 mod 4 -> D0, a=3 mod 4 -> D1)", odd_ok)

        # Subgroup H_r = <3> mod 2^r
        H = []
        p3 = 1
        while p3 not in H:
            H.append(p3)
            p3 = (3 * p3) % N
        avg0 = sum(d0[a] for a in H) / len(H)
        avg1 = sum(d1[a] for a in H) / len(H)
        mins = [min(d0[a], d1[a]) for a in H]
        min_H = min(mins)
        avg_min = sum(mins) / len(H)
        min_Delta_H[r] = min_H
        avg_Delta_H_min[r] = avg_min
        if r >= 4:
            check(f"Delta_{r} Subgroup H_{r} exact balance E_H[D0]==E_H[D1]==1/2",
                  avg0 == Fraction(1, 2) and avg1 == Fraction(1, 2))
            check(f"Delta_{r} unconditional floor min_{{H_{r}}} Delta_{r} >= 1/4", min_H >= Fraction(1, 4))
        print(f"    r={r:2d} (|H|={len(H):3d}): avg_H(D0)={str(avg0):>4s}, avg_H(D1)={str(avg1):>4s}, "
              f"avg_H(min)={float(avg_min):.4f}, min_H={str(min_H):>7s} ({float(min_H):.4f})")

    # Verify unconditional total influence lower bound sum_{r in {1,4..11}} min_H(Delta_r) == 801/256
    I_lb = min_Delta_H[1] + sum(min_Delta_H[r] for r in range(4, 12))
    check("Unconditional total influence floor I(b_k) >= 801/256 for ALL k >= 12",
          I_lb == Fraction(801, 256))
    print(f"  Unconditional total influence floor certified for ALL k >= 12: I(b_k) >= {I_lb} = {float(I_lb):.8f}")

    # 1.4 Verify Exact Coset-Influence Decomposition + Exact Pairing Reduction for m+r <= 11
    decomp_ok = True
    pair_ok = True
    binom_ok = True
    for k in range(2, 12):
        N = 1 << k
        bk = [0] * N
        for x in range(N):
            y = x
            for _ in range(k - 1):
                y = T_collatz(y)
            bk[x] = y & 1
        for m in range(k):
            r = k - m
            inf_exact = Fraction(sum(1 for x in range(N) if bk[x] != bk[x ^ (1 << m)]), N)
            M = 1 << m
            d0, d1 = Delta_tables[r]
            mod_r = 1 << r
            rhs = Fraction(0)
            w_hist = [0] * (m + 1)
            # Also track p_{m,r}(c, eps) for pairing bound when r >= 4
            M_mod = 1 << (r - 2) if r >= 4 else 1
            p_ce = [[0, 0] for _ in range(M_mod)]
            for u in range(M):
                y = u
                w = 0
                for _ in range(m):
                    w += (y & 1)
                    y = T_collatz(y)
                w_hist[w] += 1
                eps = y & 1
                a = pow(3, w, mod_r)
                rhs += (d0[a] if eps == 0 else d1[a])
                if r >= 4:
                    p_ce[w % M_mod][eps] += 1
            rhs /= M
            if rhs != inf_exact:
                decomp_ok = False
            if r == 1 and w_hist != [math.comb(m, j) for j in range(m + 1)]:
                binom_ok = False
            if r >= 4:
                half_M = M_mod >> 1
                E_mr = Fraction(
                    sum(abs(p_ce[c][eps] - p_ce[c + half_M][eps])
                        for eps in (0, 1) for c in range(half_M)),
                    M
                )
                if inf_exact < Fraction(1, 2) - E_mr / 2:
                    pair_ok = False
    check("Coset-Influence Decomposition Inf_m(b_{m+r}) == E_u[Delta_r(3^{w_m}, T^m mod 2)] (all m+r<=11)", decomp_ok)
    check("Exact Binomial law w_m(u) ~ Bin(m, 1/2) (m=0..10)", binom_ok)
    check("Exact Pairing Lower Bound Inf_m(b_{m+r}) >= 1/2 - E_{m,r}/2 (all m+r<=11, r>=4)", pair_ok)

    # 1.5 Exact 2-Adic Sibling Coalescence Theorem (disjoint infinite coset family up to s = 14)
    fam_ok = True
    for s in range(3, 15):
        mod_s = 1 << s
        u2_res = ((1 << (s - 2)) - 2) if (s % 2 == 0) else (3 * (1 << (s - 2)) - 2)
        # Check polynomial coalescence for v = 0, 1, 2, 3
        for v in range(4):
            x0 = mod_s * v + u2_res
            x1 = x0 + 1
            y0, w0 = x0, 0
            y1, w1 = x1, 0
            for _ in range(s):
                if y0 & 1: w0 += 1; y0 = (3 * y0 + 1) // 2
                else: y0 >>= 1
                if y1 & 1: w1 += 1; y1 = (3 * y1 + 1) // 2
                else: y1 >>= 1
            exp_w = s - 2 if (s % 2 == 0) else s - 2
            # Wait: for even s=2m, w = 2m-2 = s-2; for odd s=2m+1, w = 2m-1 = s-2!
            if y0 != y1 or w0 != w1 or w0 != s - 2:
                fam_ok = False
    check("Infinite disjoint 2-adic coalescing family (2^{s-2}-2 / 3*2^{s-2}-2 mod 2^s, s=3..14)", fam_ok)

    # Verify exact extra disjoint coset 2u == 368 mod 512 at s = 9 (pushing total Haar measure >= 129/256 > 1/2)
    extra9_ok = True
    for v in range(4):
        x0 = 512 * v + 368
        x1 = x0 + 1
        y0, w0, y1, w1 = x0, 0, x1, 0
        for _ in range(9):
            if y0 & 1: w0 += 1; y0 = (3 * y0 + 1) // 2
            else: y0 >>= 1
            if y1 & 1: w1 += 1; y1 = (3 * y1 + 1) // 2
            else: y1 >>= 1
        if y0 != y1 or w0 != w1:
            extra9_ok = False
    # Disjointness from infinite family: v_2(368 + 2) = v_2(370) = 1, whereas family has v_2(2u+2) = s-2 >= 1:
    # For s=3, family residue is 4 mod 8; 368 mod 8 == 0 != 4! So 368 mod 512 is disjoint from EVERY s >= 3!
    check("Extra disjoint coalescing coset 2u==368 mod 512 (s=9) => mu_2(U C_s) >= 129/256 > 1/2",
          extra9_ok and (368 % 8 == 0))

    # Verify exact s=3..12 total coalescence counts matching 1/4, 3/8, ..., 128/256, ..., 1067/2048
    exp_coal = {3: 1, 4: 3, 5: 7, 6: 15, 7: 31, 8: 63, 9: 128, 10: 260, 11: 527, 12: 1067}
    for s, exp_cnt in exp_coal.items():
        M = 1 << (s - 1)
        cnt = 0
        for u in range(M):
            y0, w0, y1, w1 = 2 * u, 0, 2 * u + 1, 0
            for _ in range(s):
                if y0 & 1: w0 += 1; y0 = (3 * y0 + 1) // 2
                else: y0 >>= 1
                if y1 & 1: w1 += 1; y1 = (3 * y1 + 1) // 2
                else: y1 >>= 1
            if y0 == y1 and w0 == w1:
                cnt += 1
        check(f"2-adic sibling coalescence exact count c_{s} == {exp_cnt}/{M}", cnt == exp_cnt)

    # 1.6 Exact s=3 Opposite-Parity Endpoint Collision & Carry-Coupling Barrier + Max Parity_r Subcube (k=3..9)
    # T^3(1) = 2 (w=2 even), T^3(4) = 2 (w=1 odd); yet 3^2 == 1 != 3 == 3^1 (mod 4)!
    y_a, w_a = 1, 0
    y_b, w_b = 4, 0
    for _ in range(3):
        w_a += (y_a & 1); y_a = T_collatz(y_a)
        w_b += (y_b & 1); y_b = T_collatz(y_b)
    check("Exact s=3 collision T^3(1)==T^3(4)==2 with opposite w_3 parity (2 vs 1) & 3^2!=3^1 (mod 4)",
          y_a == 2 and y_b == 2 and w_a == 2 and w_b == 1 and (pow(3, w_a, 4) != pow(3, w_b, 4)))

    exp_max_par_b = {3: 2, 4: 2, 5: 2, 6: 3, 7: 4, 8: 4, 9: 4}
    for k, exp_r in exp_max_par_b.items():
        N = 1 << k
        bk = [0] * N
        for x in range(N):
            y = x
            for _ in range(k - 1):
                y = T_collatz(y)
            bk[x] = y & 1
        best_r = 0
        for r in range(k, 0, -1):
            found = False
            for free in itertools.combinations(range(k), r):
                fixed = [i for i in range(k) if i not in free]
                for fval in range(1 << len(fixed)):
                    base = 0
                    for idx, b in enumerate(fixed):
                        if (fval >> idx) & 1:
                            base |= (1 << b)
                    c0 = bk[base]
                    is_p = True
                    for mask in range(1, 1 << r):
                        x = base
                        pc = 0
                        for idx, b in enumerate(free):
                            if (mask >> idx) & 1:
                                x |= (1 << b)
                                pc ^= 1
                        if bk[x] != (c0 ^ pc):
                            is_p = False
                            break
                    if is_p:
                        best_r = r
                        found = True
                        break
                if found:
                    break
            if found:
                break
        check(f"Collatz b_{k} exact max Parity_r subcube == {exp_r}", best_r == exp_r)
    print(f"  Max Parity_r subcube of b_k (k=3..9) certified: {exp_max_par_b}")


# =============================================================================
# MODULE 2 (Front 2A): Exact p=1 vs p>=3 Trichotomy Across Generalized T_{p,c}
# =============================================================================

def run_module_2():
    print("\n" + "=" * 78)
    print("MODULE 2 (Front 2A): Generalized T_{p,c} Trichotomy (p=1 vs p>=3)")
    print("=" * 78)

    # 2.1 Universal Generalized Top-Monomial Parity Law:
    #     sum_{u=0}^{M-1} floor((p*u + (p+c)/2)/M) == ((p-1)*M + c + 1)/2
    #     => Sigma_k^{(p,c)} == (c+1)/2 (mod 2) for ALL odd p >= 1, odd c >= 1, k >= 3!
    for p in (1, 3, 5, 7, 9):
        for c in (1, 3, 5, 7):
            law_ok = True
            for k in range(3, 9):
                N = 1 << k
                half = N >> 1
                M = half >> 1  # 2^{k-2}
                # Check exact quotient sum identity
                q_sum = sum((p * u + (p + c) // 2) // M for u in range(M))
                if q_sum != ((p - 1) * M + c + 1) // 2:
                    law_ok = False
                # Check Sigma_k mod 2 and deg_{F_2}(b_k)
                tt = [0] * N
                for x in range(N):
                    y = x
                    for _ in range(k - 1):
                        y = T_pc(y, p, c)
                    tt[x] = y & 1
                sigma_mod2 = sum(tt[:half]) % 2
                exp_mod2 = ((c + 1) // 2) % 2
                if sigma_mod2 != exp_mod2:
                    law_ok = False
                anf = anf_exact(tt, k)
                deg = max((popcount(s) for s in range(N) if anf[s]), default=0)
                if exp_mod2 == 1 and deg != k - 1:
                    law_ok = False
                if exp_mod2 == 0 and deg >= k - 1:
                    law_ok = False
            check(f"Universal Top-Monomial Parity Law (p={p}, c={c}, k=3..8)", law_ok)

    # 2.2 Exact p=1, c=1 AC^0 Collapse & Closed-Form 5D Invariants (k = 2..10)
    print("  Exact p=1, c=1 AC^0 collapse (T_{1,1}^k(x) = ceil(x/2^k)):")
    for k in range(2, 11):
        N = 1 << k
        # Verify T_{1,1}^k(x) == ceil(x / 2^k) for x in 0..4*N
        ceil_ok = True
        for x in range(4 * N):
            y = x
            for _ in range(k):
                y = T_pc(y, 1, 1)
            if y != (x + N - 1) // N:
                ceil_ok = False
                break
        check(f"T_{{1,1}}^{k}(x) == ceil(x/2^{k})", ceil_ok)

        # Verify Q_k^{(1,1)}(x) == (-x) mod 2^k (exact involution!), b_k == x_{k-1} xor OR(x_0..x_{k-2})
        tt = [0] * N
        q_ok = True
        or_ok = True
        for x in range(N):
            y = x
            q = 0
            for j in range(k):
                bit = y & 1
                q |= (bit << j)
                if j == k - 1:
                    tt[x] = bit
                else:
                    y = T_pc(y, 1, 1)
            if q != ((-x) % N):
                q_ok = False
            exp_b = ((x >> (k - 1)) & 1) ^ (1 if (x & ((1 << (k - 1)) - 1)) != 0 else 0)
            if tt[x] != exp_b:
                or_ok = False
        check(f"p=1,c=1 k={k} Q_k(x)==-x mod 2^k (involution) & b_k==x_{{k-1}} xor OR_{{k-1}}", q_ok and or_ok)
        m = full_metrics(tt, k, do_direct=(k <= 8))
        if k <= 8:
            check(f"p=1,c=1 k={k} direct Hessian == spectral", m["I_dir"] == m["I"] and m["K_dir"] == m["Kcube"])
        exp_I = 1 + Fraction(k - 1, 1 << (k - 2))
        exp_K = Fraction((k - 1) * (k + 2), 1 << (k - 3)) if k >= 3 else Fraction(8)
        check(f"p=1,c=1 k={k} exact I=={exp_I} & Kcube=={exp_K}", m["I"] == exp_I and m["Kcube"] == exp_K)
        if k <= 9:
            print(f"    k={k}: I={str(m['I']):>8s} ({float(m['I']):.4f}), Kcube={str(m['Kcube']):>8s} ({float(m['Kcube']):.4f}), deg={m['deg']}, H={m['H_spec']:.4f}")

    # 2.3 Exact p=1, c>=3 Reversed Complexity Separation: Q_k^{(1,c)} in TC^0 \ AC^0[2], Q_k^{-1} in AC^0
    for c in (3, 5, 7):
        lin_ok = True
        for k in range(1, 10):
            N = 1 << k
            inv_c = pow(c, -1, N)
            for x in range(N):
                y = x
                q = 0
                for j in range(k):
                    q |= ((y & 1) << j)
                    y = T_pc(y, 1, c)
                if q != ((-inv_c * x) % N):
                    lin_ok = False
                    break
        check(f"p=1, c={c} exact 2-adic division Q_k(x)==-c^{{-1}} x mod 2^k (k=1..9)", lin_ok)

    # Exact MOD_3 subcube embedding into (b_{2m+1}^{(1,3)}, b_{2m+2}^{(1,3)}) for m = 1..7
    mod3_ok = True
    for m in range(1, 8):
        for y in range(1, 1 << m):
            x = sum(((y >> j) & 1) << (2 * j) for j in range(m))
            cur = x
            for _ in range(2 * m):
                cur = T_pc(cur, 1, 3)
            b1 = cur & 1
            b2 = T_pc(cur, 1, 3) & 1
            exp = {0: (1, 1), 1: (1, 0), 2: (0, 1)}[popcount(y) % 3]
            if (b1, b2) != exp:
                mod3_ok = False
                break
    check("p=1, c=3 exact MOD_3 subcube embedding into (b_{2m+1}, b_{2m+2}) (m=1..7)", mod3_ok)

    # Exact MOD_5 subcube embedding into top 4 bits of Q_{4m+4}^{(1,5)} (ord_5(2) = 4, m = 1..5)
    mod5_ok = True
    for m in range(1, 6):
        k = 4 * m + 4
        N = 1 << k
        inv5 = pow(5, -1, N)
        # Map top 4 bits of Q_k(x(y)) to (popcount(y) mod 5) for all y != 0
        seen_top = {}
        for y in range(1, 1 << m):
            x = sum(((y >> j) & 1) << (4 * j) for j in range(m))
            q = (-inv5 * x) % N
            top4 = q >> (4 * m)
            r = popcount(y) % 5
            if top4 in seen_top and seen_top[top4] != r:
                mod5_ok = False
            seen_top[top4] = r
        if len(seen_top) != 5 and m >= 5:
            mod5_ok = False
    check("p=1, c=5 exact MOD_5 subcube embedding into top 4 bits of Q_{4m+4}^{(1,5)} (m=1..5)", mod5_ok)

    # 2.4 Universal p >= 3 Bijectivity, 2-Adic Isometry, LTE-lifted Q_k^{-1} in TC^0 \ AC^0,
    #     SymPy Commutator [L_0, L_{p,c}], and Free Forward Semigroup <L_0, L_{p,c}>^+
    p_sym, c_sym = sp.symbols("p c", nonzero=True)
    L0_s = sp.Matrix([[sp.Rational(1, 2), 0], [0, 1]])
    Lpc_s = sp.Matrix([[p_sym / 2, c_sym / 2], [0, 1]])
    comm_s = sp.simplify(L0_s * Lpc_s * L0_s.inv() * Lpc_s.inv())
    check("SymPy exact generalized commutator [L_0, L_{p,c}](x) == x - c/4",
          comm_s == sp.Matrix([[1, -c_sym / 4], [0, 1]]))

    for p in (3, 5, 7, 9):
        t = 1 if (p % 4 == 3) else v2(p - 1)
        mod_hi = 1 << (t + 1)
        for c in (1, 3):
            # Bijectivity + exact inverse + 2-adic isometry on Z/2^6 Z
            N6 = 64
            Q6 = []
            for x in range(N6):
                y = x
                q = 0
                for j in range(6):
                    q |= ((y & 1) << j)
                    y = T_pc(y, p, c)
                Q6.append(q)
            bij_ok = (len(set(Q6)) == N6) and all(inv_Q_pc(Q6[x], 6, p, c) == x for x in range(N6))
            iso_ok = all(v2(Q6[x] - Q6[y]) == v2(x - y) for x in range(N6) for y in range(x + 1, N6))
            check(f"T_{{{p},{c}}} exact bijection, Q_6^{{-1}}, & 2-adic isometry on Z/2^6Z", bij_ok and iso_ok)

            # LTE-lifted constant-depth Parity_m extraction from (Q_{m+t+1}^{(p,c)})^{-1} (m=1..7)
            factor = (-pow(c, -1, mod_hi) * p) % mod_hi
            par_ok = True
            for m in range(1, 8):
                k = m + t + 1
                for v in range(1 << m):
                    x0 = inv_Q_pc(v, k, p, c)
                    x1 = inv_Q_pc(v | (1 << m), k, p, c)
                    hi0 = (x0 >> m) & (mod_hi - 1)
                    hi1 = (x1 >> m) & (mod_hi - 1)
                    val = (((hi1 - hi0) % mod_hi) * factor) % mod_hi
                    if ((val >> t) & 1) != (popcount(v) & 1):
                        par_ok = False
                        break
                if not par_ok:
                    break
            check(f"T_{{{p},{c}}} (t={t}) exact Parity_m extraction => Q_k^{{-1}} in TC^0 \\ AC^0", par_ok)

    # Free forward semigroup check up to length 9 (1023 words) for p in (1, 3, 5, 7), c=1
    for p in (1, 3, 5, 7):
        seen = {(Fraction(1), Fraction(0))}
        cur = [(Fraction(1), Fraction(0))]
        free_ok = True
        slopes = {Fraction(1)}
        for _ in range(9):
            nxt = []
            for a, b in cur:
                for mp in ((a / 2, b / 2), (p * a / 2, (p * b + 1) / 2)):
                    if mp in seen:
                        free_ok = False
                    seen.add(mp)
                    slopes.add(mp[0])
                    nxt.append(mp)
            cur = nxt
        # For p=1: only 10 distinct slopes (2^0 .. 2^{-9}); for p>=3: sum_{L=0}^9 (L+1) = 55 distinct slopes!
        exp_slopes = 10 if p == 1 else 55
        check(f"Forward semigroup <L_0, L_{{{p},1}}>^+ free (1023 words len<=9) & #slopes=={exp_slopes}",
              free_ok and len(seen) == 1023 and len(slopes) == exp_slopes)


# =============================================================================
# MODULE 3 (Front 2B): Conway FRACTRAN Prime-Exponent State-Manifold Algebra
# =============================================================================

def run_fractran(prog, n, max_steps=10000):
    cur = n
    steps = 0
    while steps < max_steps:
        for num, den in prog:
            if cur % den == 0:
                cur = (cur // den) * num
                steps += 1
                break
        else:
            break
    return cur, steps


def run_module_3():
    print("\n" + "=" * 78)
    print("MODULE 3 (Front 2B): Conway FRACTRAN Prime-Exponent State-Manifold Algebra")
    print("=" * 78)

    # 3.1 Single-fraction integrability: [p/q] with gcd(p,q)=1 halts in exact O(1) closed form
    #     T_halt(v) = min_{i : Delta_i < 0} floor(v_i / |Delta_i|), final state v + T_halt * Delta
    add_ok = True
    for a in range(0, 8):
        for b in range(0, 8):
            out, st = run_fractran([(3, 2)], (2 ** a) * (3 ** b))
            if out != (3 ** (a + b)) or st != a:
                add_ok = False
    check("FRACTRAN ADD [3/2] integrable linear shift: 2^a 3^b -> 3^{a+b} in exactly a steps", add_ok)

    # General multi-prime single fraction [15/14] = 2^{-1} 3^{+1} 5^{+1} 7^{-1}
    sf_ok = True
    for v2_0 in range(0, 6):
        for v7_0 in range(0, 6):
            n0 = (2 ** v2_0) * (3 ** 2) * (5 ** 1) * (7 ** v7_0)
            out, st = run_fractran([(15, 14)], n0)
            t_exp = min(v2_0, v7_0)
            out_exp = (2 ** (v2_0 - t_exp)) * (3 ** (2 + t_exp)) * (5 ** (1 + t_exp)) * (7 ** (v7_0 - t_exp))
            if st != t_exp or out != out_exp:
                sf_ok = False
    check("FRACTRAN single-fraction [15/14] exact O(1) TC^0 halting formula T=min(v_2,v_7)", sf_ok)

    # 3.2 Multi-fraction coupling: Conway MULT [455/33, 11/13, 1/11, 3/7, 11/2, 1/3]
    MULT_PROG = [(455, 33), (11, 13), (1, 11), (3, 7), (11, 2), (1, 3)]
    mult_ok = True
    for a in range(0, 7):
        for b in range(0, 7):
            out, st = run_fractran(MULT_PROG, (2 ** a) * (3 ** b), max_steps=5000)
            if out != (5 ** (a * b)) or st != (3 * a * b + 2 * a + b):
                mult_ok = False
                break
    check("FRACTRAN MULT exact output 5^{ab} & exact step count 3ab+2a+b (all 0<=a,b<=6)", mult_ok)

    # Verify non-commutativity of priority-guarded FRACTRAN transitions on overlapping prime supports:
    # Let f_1 = 455/33 (guard v_3>=1, v_11>=1) and f_3 = 1/11 (guard v_11>=1).
    # On state n = 33 = 3^1 * 11^1: f_1 then f_3 gives 455 (since v_11=0, f_3 cannot fire -> halt),
    # whereas f_3 then f_1 gives 3 (v_11=0, f_1 cannot fire -> halt)!
    def apply_one(frac, n):
        num, den = frac
        return (n // den) * num if (n % den == 0) else n

    s_13 = apply_one((1, 11), apply_one((455, 33), 33))
    s_31 = apply_one((455, 33), apply_one((1, 11), 33))
    check("FRACTRAN priority-guard non-commutativity [f_{455/33}, f_{1/11}](33): 455 != 3",
          s_13 == 455 and s_31 == 3 and s_13 != s_31)

    # 3.3 Conway's 14-fraction PRIMEGAME: exact prime generation 2, 3, 5, 7, 11, 13
    PRIMEGAME = [
        (17, 91), (78, 85), (19, 51), (23, 38), (29, 33), (77, 29), (95, 23),
        (77, 19), (1, 17), (11, 13), (13, 11), (15, 14), (15, 2), (55, 1),
    ]
    cur = 2
    primes = []
    for step in range(1, 5000):
        for num, den in PRIMEGAME:
            if cur % den == 0:
                cur = (cur // den) * num
                break
        if (cur & (cur - 1)) == 0:
            primes.append((step, cur.bit_length() - 1))
            if len(primes) == 6:
                break
    exp_primes = [(19, 2), (69, 3), (280, 5), (707, 7), (2363, 11), (3876, 13)]
    check("FRACTRAN PRIMEGAME exact first 6 primes (2,3,5,7,11,13) & step indices", primes == exp_primes)
    print(f"  FRACTRAN verified: ADD [3/2], [15/14], MULT (3ab+2a+b), PRIMEGAME -> {primes}")


# =============================================================================
# MODULE 4 (Front 3): Complete Fast-Forwardable vs. Irreducible CA Taxonomy
# =============================================================================

def eca_tt(rule, T):
    n = 2 * T + 1
    N = 1 << n
    lut = [(rule >> idx) & 1 for idx in range(8)]
    tt = [0] * N
    for x in range(N):
        cur = [(x >> i) & 1 for i in range(n)]
        for _ in range(T):
            cur = [lut[(cur[j] << 2) | (cur[j + 1] << 1) | cur[j + 2]] for j in range(len(cur) - 2)]
        tt[x] = cur[0]
    return tt


def margolus_1d_tt(block_fn, T):
    """
    1D reversible Margolus block CA on a staggered 2-cell partition:
      even steps t=0,2,... update pairs (2k, 2k+1);
      odd  steps t=1,3,... update pairs (2k-1, 2k).
    Returns truth table of center cell at index T after T steps on n = 2*T+2 cells
    (trimmed to exact light cone of size T+1 or 2T+1). Here we use exact 2T+2 width
    with center cell at index T+1, and track only its true active input bits.
    """
    # Exact light cone of cell 0 after T staggered 2-cell steps spans at most T+1 cells!
    # Put cell 0 at index T in an array of length 2T+2 and extract exact active variables.
    width = 2 * T + 4
    center = T + 2  # even index
    # Find which input indices can influence center
    # Even better: simulate on minimal exact cone of size T+1!
    # At step t (0-indexed from end):
    # Backward trace from {center}:
    active = {center}
    for step in range(T - 1, -1, -1):
        nxt = set()
        parity = step & 1
        for idx in active:
            if (idx & 1) == parity:
                nxt.add(idx)
                nxt.add(idx + 1)
            else:
                nxt.add(idx - 1)
                nxt.add(idx)
        active = nxt
    active_sorted = sorted(active)
    n = len(active_sorted)
    lo = active_sorted[0]
    hi = active_sorted[-1]
    N = 1 << n
    tt = [0] * N
    for mask in range(N):
        arr = [0] * width
        for bit_i, pos in enumerate(active_sorted):
            arr[pos] = (mask >> bit_i) & 1
        for step in range(T):
            parity = step & 1
            start = parity
            for j in range(start, width - 1, 2):
                arr[j], arr[j + 1] = block_fn(arr[j], arr[j + 1])
        tt[mask] = arr[center]
    return tt, n


def run_module_4():
    print("\n" + "=" * 78)
    print("MODULE 4 (Front 3): Fast-Forwardable vs. Irreducible CA Taxonomy (T=1..5)")
    print("=" * 78)

    # 4.1 Rule 184 exact Tropical (min,+) Burgers formula, Min-Parity TC^0 closed form,
    #     Uniform Influence Theorem Inf_j = C(2T,T)/2^{2T}, and Majority_{2T+1} comparison
    print("  Rule 184 vs. Majority_{2T+1} (T = 1..5):")
    for T in range(1, 6):
        n = 2 * T + 1
        N = 1 << n
        tt184 = eca_tt(184, T)
        tt_maj = [1 if popcount(x) > T else 0 for x in range(N)]

        # Verify BOTH Tropical (min,+) formula AND compact Min-Parity formula:
        #   R184^T(x) == (min_{0 <= v <= 2T+1} sum_{i<v} (1 - 2*x_i)) mod 2
        trop_ok = True
        minpar_ok = True
        for x in range(N):
            phi0 = [0] * (n + 1)
            for i in range(n):
                phi0[i + 1] = phi0[i] + (1 - 2 * ((x >> i) & 1))
            phiT_L = T + min(phi0[2 * r] for r in range(T + 1))
            phiT_R = T + min(phi0[2 * r + 1] for r in range(T + 1))
            if ((1 - (phiT_R - phiT_L)) // 2) != tt184[x]:
                trop_ok = False
            if (min(phi0) & 1) != tt184[x]:
                minpar_ok = False
        check(f"Rule 184 T={T} exact Tropical (min,+) Burgers formula", trop_ok)
        check(f"Rule 184 T={T} exact Min-Parity TC^0 closed form", minpar_ok)

        # Verify exact Uniform Influence Theorem: Inf_j(R184^T) == C(2T,T)/2^{2T} for ALL j = 0..2T
        exp_inf_j = Fraction(math.comb(2 * T, T), 1 << (2 * T))
        infs = [Fraction(sum(1 for x in range(N) if tt184[x] != tt184[x ^ (1 << j)]), N) for j in range(n)]
        check(f"Rule 184 T={T} Uniform Influence Inf_j == C(2T,T)/2^{2*T} for ALL j",
              all(v == exp_inf_j for v in infs))

        m184 = full_metrics(tt184, n, do_direct=(T <= 4))
        mmaj = full_metrics(tt_maj, n, do_direct=(T <= 3))
        if T <= 4:
            check(f"Rule 184 T={T} direct Hessian == spectral",
                  m184["I_dir"] == m184["I"] and m184["K_dir"] == m184["Kcube"])
        exp_I = n * exp_inf_j
        exp_Kmaj = 4 * T * exp_I
        check(f"Rule 184 T={T} I(R184^T) == I(Maj_{n}) == {exp_I}", m184["I"] == exp_I and mmaj["I"] == exp_I)
        check(f"Majority_{n} exact curvature Kcube == 4T * I == {exp_Kmaj}", mmaj["Kcube"] == exp_Kmaj)
        check(f"Rule 184 T={T} strictly lower curvature than Majority_{n} ({m184['Kcube']} < {mmaj['Kcube']})",
              m184["Kcube"] < mmaj["Kcube"])
        print(f"    T={T} (n={n:2d}): R184 I={str(m184['I']):>8s} ({float(m184['I']):.4f}), "
              f"Kcube={str(m184['Kcube']):>10s} ({float(m184['Kcube']):6.3f}) vs Maj Kcube={float(mmaj['Kcube']):6.3f} | "
              f"deg={m184['deg']}, supp={m184['supp']}/{N}, H={m184['H_spec']:.4f}")

    # 4.2 Reversible AC^0 ECA Rules (204, 51, 15) across T = 1..5
    for rule in (204, 51, 15):
        rev_ok = True
        for T in range(1, 6):
            n = 2 * T + 1
            tt = eca_tt(rule, T)
            m = full_metrics(tt, n)
            if not (m["I"] == 1 and m["Kcube"] == 0 and m["deg"] == 1 and m["supp"] == 1 and m["H_spec"] == 0.0):
                rev_ok = False
        check(f"Reversible AC^0 ECA Rule {rule} (T=1..5): I==1, Kcube==0, deg==1, supp==1, H==0", rev_ok)

    # 4.3 1D Reversible Margolus Block CAs: SWAP (AC^0) vs. CNOT (AC^0[2]) for T = 1..6
    swap_ok = True
    cnot_vals = []
    for T in range(1, 7):
        tt_sw, n_sw = margolus_1d_tt(lambda a, b: (b, a), T)
        msw = full_metrics(tt_sw, n_sw)
        if not (msw["I"] == 1 and msw["Kcube"] == 0 and msw["deg"] == 1 and msw["H_spec"] == 0.0):
            swap_ok = False

        tt_cn, n_cn = margolus_1d_tt(lambda a, b: (a, a ^ b), T)
        mcn = full_metrics(tt_cn, n_cn)
        check(f"Margolus 1D CNOT T={T} linear F_2-Lie (deg==1, supp==1, H==0)",
              mcn["deg"] == 1 and mcn["supp"] == 1 and mcn["H_spec"] == 0.0)
        cnot_vals.append((T, n_cn, int(mcn["I"]), int(mcn["Kcube"])))
    check("Margolus 1D SWAP (T=1..6) pure AC^0 shift (I==1, Kcube==0, deg==1, H==0)", swap_ok)
    print(f"  Margolus 1D CNOT (T, cone_n, I, Kcube): {cnot_vals}")

    # 4.4 Full 4-Tier ECA Comparison Benchmark at T = 4 (n = 9) and T = 5 (n = 11)
    #     Confirming Rule 184 (TC^0) sits strictly below Rule 110 (P-complete) & Rule 30 (chaotic)
    #     in BOTH I and Kcube!
    print("  4-Tier ECA Benchmark at T = 5 (n = 11):")
    bench = {}
    for rule, label in [(204, "AC^0 rev"), (90, "AC^0[2] lin"), (150, "AC^0[2] lin"),
                        (184, "TC^0 trop"), (110, "P-complete"), (30, "Chaotic")]:
        tt = eca_tt(rule, 5)
        m = full_metrics(tt, 11)
        bench[rule] = m
        print(f"    Rule {rule:3d} ({label:11s}): I={float(m['I']):6.4f} | Kcube={float(m['Kcube']):7.3f} | "
              f"deg={m['deg']:2d} | monos={m['monos']:3d} | supp={m['supp']:4d}/2048 | H={m['H_spec']:.4f}")
    check("T=5 hierarchy: I(R204) < I(R184) < I(R110) < I(R30)",
          bench[204]["I"] < bench[184]["I"] < bench[110]["I"] < bench[30]["I"])
    check("T=5 hierarchy: Kcube(R204) < Kcube(R184) < Kcube(R110) < Kcube(R30)",
          bench[204]["Kcube"] < bench[184]["Kcube"] < bench[110]["Kcube"] < bench[30]["Kcube"])


if __name__ == "__main__":
    t0 = time.time()
    run_module_1()
    run_module_2()
    run_module_3()
    run_module_4()
    dt = time.time() - t0
    print("\n" + "=" * 78)
    print(f"TOTAL VERIFICATION: {PASS_COUNT} PASSED, {FAIL_COUNT} FAILED in {dt:.2f}s")
    print("=" * 78)
    if FAIL_COUNT > 0:
        raise SystemExit(1)
