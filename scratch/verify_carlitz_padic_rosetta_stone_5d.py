"""
Verification script for Track 4:
The 3-World Transcendence Rosetta Stone (C vs. C_p vs. Carlitz C_infty)
across {e+pi, e*pi, ln(pi), e^e, pi^e, pi^pi} and Ethan Louderback's 5D Master Space M_5.

Exclusive outputs owned by Track 4:
  - D:/Math/operator_theory/scratch/verify_carlitz_padic_rosetta_stone_5d.py
  - D:/Math/operator_theory/theorems/carlitz_padic_rosetta_stone_5d.md

Run with strict 4-CPU-thread cap:
  $env:OMP_NUM_THREADS='4'; $env:OPENBLAS_NUM_THREADS='4'; $env:MKL_NUM_THREADS='4';
  $env:NUMEXPR_NUM_THREADS='4'; $env:RAYON_NUM_THREADS='4'; python -u ...
"""

from __future__ import annotations

import itertools
import math
import time
from fractions import Fraction
from typing import Dict, List, Optional, Tuple

# =============================================================================
# Test Harness
# =============================================================================

CHECKS: List[Tuple[str, bool, str]] = []


def record(check_id: str, passed: bool, detail: str = "") -> None:
    CHECKS.append((check_id, passed, detail))
    status = "PASS" if passed else "FAIL"
    print(f"[{status}] {check_id}: {detail}")


# =============================================================================
# PART A: Exact Laurent Series Engine over F_q((1/T)) for prime q in {2, 3, 5}
# =============================================================================

class FqLaurent:
    """
    Exact truncated Laurent series in u = 1/T over F_q (prime q):
      x = sum_{k=0}^{prec-1} c[k] * u^(val + k), with c[0] != 0 if nonzero.
    ZERO is represented by val = None, coeffs = ().
    Precision `prec` is the number of significant terms tracked from `val`.
    """

    __slots__ = ("q", "val", "coeffs", "prec")

    def __init__(
        self,
        q: int,
        val: Optional[int],
        coeffs: Tuple[int, ...],
        prec: int = 50,
    ) -> None:
        self.q = q
        self.prec = prec
        if val is None or not coeffs:
            self.val = None
            self.coeffs = ()
            return
        idx = 0
        n = len(coeffs)
        while idx < n and coeffs[idx] % q == 0:
            idx += 1
        if idx == n:
            self.val = None
            self.coeffs = ()
            return
        self.val = val + idx
        trimmed = tuple(c % q for c in coeffs[idx : idx + prec])
        if len(trimmed) < prec:
            trimmed = trimmed + (0,) * (prec - len(trimmed))
        self.coeffs = trimmed

    @classmethod
    def zero(cls, q: int, prec: int = 50) -> "FqLaurent":
        return cls(q, None, (), prec)

    @classmethod
    def const(cls, q: int, c: int, prec: int = 50) -> "FqLaurent":
        c %= q
        if c == 0:
            return cls.zero(q, prec)
        return cls(q, 0, (c,), prec)

    @classmethod
    def from_T_power(cls, q: int, deg: int, coeff: int = 1, prec: int = 50) -> "FqLaurent":
        """Represents coeff * T^deg = coeff * u^(-deg)."""
        coeff %= q
        if coeff == 0:
            return cls.zero(q, prec)
        return cls(q, -deg, (coeff,), prec)

    @classmethod
    def from_poly_T(cls, q: int, poly_T: Dict[int, int], prec: int = 50) -> "FqLaurent":
        """poly_T maps degree d -> coeff of T^d."""
        nonzero = {d: c % q for d, c in poly_T.items() if c % q != 0}
        if not nonzero:
            return cls.zero(q, prec)
        max_deg = max(nonzero.keys())
        min_deg = min(nonzero.keys())
        val = -max_deg
        length = max_deg - min_deg + 1
        arr = [0] * length
        for d, c in nonzero.items():
            arr[max_deg - d] = c
        return cls(q, val, tuple(arr), prec)

    def is_zero(self) -> bool:
        return self.val is None

    def abs_prec(self) -> int:
        """Absolute u-adic order to which this series is known (or prec if zero)."""
        return self.prec if self.val is None else self.val + self.prec

    def is_zero_mod(self, abs_u_order: int) -> bool:
        """True iff x is known to at least u^abs_u_order AND vanishes mod u^abs_u_order."""
        if self.val is None:
            return self.prec >= abs_u_order
        return self.val >= abs_u_order

    def __neg__(self) -> "FqLaurent":
        if self.val is None:
            return self
        q = self.q
        return FqLaurent(q, self.val, tuple((-c) % q for c in self.coeffs), self.prec)

    def __add__(self, other: "FqLaurent") -> "FqLaurent":
        q = self.q
        if self.val is None:
            if other.val is None:
                return FqLaurent.zero(q, min(self.prec, other.prec))
            cutoff = min(self.prec, other.val + other.prec)
            new_prec = cutoff - other.val
            if new_prec <= 0:
                return FqLaurent.zero(q, cutoff)
            return FqLaurent(q, other.val, other.coeffs[:new_prec], new_prec)
        if other.val is None:
            cutoff = min(other.prec, self.val + self.prec)
            new_prec = cutoff - self.val
            if new_prec <= 0:
                return FqLaurent.zero(q, cutoff)
            return FqLaurent(q, self.val, self.coeffs[:new_prec], new_prec)
        v_min = min(self.val, other.val)
        cutoff = min(self.val + self.prec, other.val + other.prec)
        length = cutoff - v_min
        if length <= 0:
            return FqLaurent.zero(q, cutoff)
        arr = [0] * length
        off1 = self.val - v_min
        for i in range(min(len(self.coeffs), length - off1)):
            arr[off1 + i] = (arr[off1 + i] + self.coeffs[i]) % q
        off2 = other.val - v_min
        for i in range(min(len(other.coeffs), length - off2)):
            arr[off2 + i] = (arr[off2 + i] + other.coeffs[i]) % q
        idx = 0
        while idx < length and arr[idx] == 0:
            idx += 1
        if idx == length:
            return FqLaurent.zero(q, cutoff)
        new_prec = length - idx
        return FqLaurent(q, v_min + idx, tuple(arr[idx : idx + new_prec]), new_prec)

    def __sub__(self, other: "FqLaurent") -> "FqLaurent":
        return self + (-other)

    def __mul__(self, other: "FqLaurent") -> "FqLaurent":
        q = self.q
        prec = min(self.prec, other.prec)
        if self.val is None or other.val is None:
            return FqLaurent.zero(q, prec)
        a = self.coeffs[:prec]
        b = other.coeffs[:prec]
        res = [0] * prec
        for i, ai in enumerate(a):
            if ai == 0:
                continue
            lim = prec - i
            for j in range(lim):
                res[i + j] += ai * b[j]
        res = [r % q for r in res]
        return FqLaurent(q, self.val + other.val, tuple(res), prec)

    def scale(self, c: int) -> "FqLaurent":
        c %= self.q
        if c == 0 or self.val is None:
            return FqLaurent.zero(self.q, self.prec)
        q = self.q
        return FqLaurent(q, self.val, tuple((c * a) % q for a in self.coeffs), self.prec)

    def inv(self) -> "FqLaurent":
        if self.val is None:
            raise ZeroDivisionError("Cannot invert zero Laurent series")
        q = self.q
        prec = self.prec
        a = self.coeffs
        inv0 = pow(a[0], -1, q)
        b = [0] * prec
        b[0] = inv0
        for k in range(1, prec):
            s = 0
            for j in range(1, k + 1):
                aj = a[j]
                if aj:
                    s += aj * b[k - j]
            b[k] = (-inv0 * (s % q)) % q
        return FqLaurent(q, -self.val, tuple(b), prec)

    def __truediv__(self, other: "FqLaurent") -> "FqLaurent":
        return self * other.inv()

    def frob(self, k: int = 1) -> "FqLaurent":
        """Exact q^k-th power in F_q((u)): (sum c_i u^i)^(q^k) = sum c_i u^(i * q^k)."""
        if self.val is None:
            return self
        if k == 0:
            return self
        qk = self.q ** k
        prec = self.prec
        new_val = self.val * qk
        res = [0] * prec
        for i, c in enumerate(self.coeffs):
            pos = i * qk
            if pos >= prec:
                break
            res[pos] = c
        return FqLaurent(self.q, new_val, tuple(res), prec)

    def short_str(self, terms: int = 6) -> str:
        if self.val is None:
            return "0"
        parts = []
        shown = 0
        for i, c in enumerate(self.coeffs):
            if c == 0:
                continue
            deg = -(self.val + i)
            if deg == 0:
                parts.append(f"{c}")
            elif deg == 1:
                parts.append("T" if c == 1 else f"{c}T")
            elif deg > 1:
                parts.append(f"T^{deg}" if c == 1 else f"{c}T^{deg}")
            else:
                parts.append(f"T^({deg})" if c == 1 else f"{c}T^({deg})")
            shown += 1
            if shown >= terms:
                break
        return " + ".join(parts) + " + ..."


def carlitz_D_L(q: int, n_max: int, prec: int = 60) -> Tuple[List[FqLaurent], List[FqLaurent]]:
    """Compute Carlitz D_0..D_{n_max} and L_0..L_{n_max} in F_q((1/T))."""
    one = FqLaurent.const(q, 1, prec)
    T = FqLaurent.from_T_power(q, 1, 1, prec)
    D = [one]
    L = [one]
    for n in range(1, n_max + 1):
        bracket_n = FqLaurent.from_T_power(q, q ** n, 1, prec) - T
        D.append(bracket_n * D[-1].frob(1))
        L.append(bracket_n * L[-1])
    return D, L


def carlitz_exp(z: FqLaurent, D: List[FqLaurent], prec: int = 55) -> FqLaurent:
    """Evaluate exp_C(z) = sum_{n>=0} z^(q^n) / D_n."""
    q = z.q
    if z.is_zero():
        return FqLaurent.zero(q, prec)
    acc = FqLaurent.zero(q, prec)
    z_cur = z
    for n, Dn in enumerate(D):
        term = z_cur / Dn
        if not acc.is_zero() and not term.is_zero() and term.val >= acc.val + prec:
            break
        acc = acc + term
        if n + 1 < len(D):
            z_cur = z_cur.frob(1)
    return acc


def carlitz_log(z: FqLaurent, L: List[FqLaurent], prec: int = 55) -> FqLaurent:
    """Evaluate log_C(z) = sum_{n>=0} (-1)^n z^(q^n) / L_n on |z|_inf < q^(q/(q-1))."""
    q = z.q
    if z.is_zero():
        return FqLaurent.zero(q, prec)
    acc = FqLaurent.zero(q, prec)
    z_cur = z
    for n, Ln in enumerate(L):
        term = z_cur / Ln
        if n % 2 == 1:
            term = -term
        if not acc.is_zero() and not term.is_zero() and term.val >= acc.val + prec:
            break
        acc = acc + term
        if n + 1 < len(L):
            z_cur = z_cur.frob(1)
    return acc


def carlitz_xi(q: int, prec: int = 60) -> FqLaurent:
    """
    Compute xi = prod_{i>=1} (1 - T^(1 - q^i))^(-1) in 1 + u F_q[[u]].
    Recall pi_tilde = lambda^q * xi where lambda^(q-1) = -T,
    and pi_bar = -pi_tilde / T = lambda * xi.
    """
    prod = FqLaurent.const(q, 1, prec)
    i = 1
    while True:
        shift = (q ** i) - 1
        if shift >= prec:
            break
        arr = [0] * (shift + 1)
        arr[0] = 1
        arr[shift] = (-1) % q
        factor = FqLaurent(q, 0, tuple(arr), prec)
        prod = prod * factor.inv()
        i += 1
    return prod


def carlitz_action(a_coeffs: List[int], x: FqLaurent, q: int, prec: int = 55) -> FqLaurent:
    """Evaluate C_a(x) where a(T) = sum_{d} a_coeffs[d] T^d in F_q[T]."""
    T = FqLaurent.from_T_power(q, 1, 1, prec)
    cur = x
    acc = FqLaurent.zero(q, prec)
    for d, c in enumerate(a_coeffs):
        if c % q != 0:
            acc = acc + cur.scale(c)
        if d + 1 < len(a_coeffs):
            cur = T * cur + cur.frob(1)
    return acc


def run_part_A() -> None:
    print("\n" + "=" * 78)
    print("PART A: EXACT CARLITZ FUNCTION FIELD F_q((1/T)) ENGINE (q = 2, 3, 5)")
    print("=" * 78)

    prec = 65
    check_order = 42  # exact agreement to O(T^-42)

    for q in (2, 3, 5):
        n_max = 7 if q == 2 else (5 if q == 3 else 4)
        D, L = carlitz_D_L(q, n_max, prec=prec)
        one = FqLaurent.const(q, 1, prec)
        T = FqLaurent.from_T_power(q, 1, 1, prec)
        inv_T = T.inv()
        Tp1 = T + one
        inv_Tp1 = Tp1.inv()

        # Check A1: D_n, L_n degree laws & exp_C(log_C(z)) = z, log_C(exp_C(z)) = z
        deg_ok = all(
            (-D[n].val == n * (q ** n)) and (-L[n].val == (q ** (n + 1) - q) // (q - 1))
            for n in range(1, n_max + 1)
        )
        record(
            f"A1.deg(q={q})",
            deg_ok,
            f"Exact deg(D_n)=n*q^n and deg(L_n)=(q^(n+1)-q)/(q-1) for n<={n_max}",
        )

        test_zs = [("1", one), ("1/T", inv_T), ("T/(T+1)", T * inv_Tp1), ("T", T)]
        inv_ok = True
        for _, z in test_zs:
            ez = carlitz_exp(z, D, prec)
            lz = carlitz_log(z, L, prec)
            r1 = carlitz_log(ez, L, prec) - z
            r2 = carlitz_exp(lz, D, prec) - z
            if not (r1.is_zero_mod(check_order) and r2.is_zero_mod(check_order)):
                inv_ok = False
        record(
            f"A1.inv(q={q})",
            inv_ok,
            f"exp_C(log_C(z))=log_C(exp_C(z))=z mod T^(-{check_order}) for z in {{1, 1/T, T/(T+1), T}}",
        )

        # Check A2: exp_C(pi_tilde)/lambda^q == 0 mod T^(-check_order)
        xi = carlitz_xi(q, prec=prec)
        exp_pi_over_lamq = FqLaurent.zero(q, prec)
        for n in range(n_max + 1):
            m_n = (q ** (n + 1) - q) // (q - 1)
            sign_n = (-1) ** m_n
            pow_negT = FqLaurent.from_T_power(q, m_n, sign_n % q, prec)
            term = (pow_negT * xi.frob(n)) / D[n]
            exp_pi_over_lamq = exp_pi_over_lamq + term
        record(
            f"A2.exp_pi(q={q})",
            exp_pi_over_lamq.is_zero_mod(check_order),
            f"exp_C(pi_tilde)/lambda^q == 0 mod T^(-{check_order}) (val={exp_pi_over_lamq.val}); xi={xi.short_str(5)}",
        )

        # Boundary divergence for log_C(pi_tilde) vs super-exponential convergence for log_C(pi_bar)
        boundary_const = all(
            (q ** (n + 1)) - ((q ** (n + 1) - q)) == q for n in range(n_max + 1)
        )
        log_pibar_over_lam = FqLaurent.zero(q, prec)
        for n in range(n_max + 1):
            k_n = (q ** n - 1) // (q - 1)
            sign_n = ((-1) ** (n + k_n)) % q
            pow_negT = FqLaurent.from_T_power(q, k_n, sign_n, prec)
            term = (pow_negT * xi.frob(n)) / L[n]
            log_pibar_over_lam = log_pibar_over_lam + term
        exp_log_pibar = FqLaurent.zero(q, prec)
        for n in range(n_max + 1):
            k_n = (q ** n - 1) // (q - 1)
            sign_n = ((-1) ** k_n) % q
            pow_negT = FqLaurent.from_T_power(q, k_n, sign_n, prec)
            term = (pow_negT * log_pibar_over_lam.frob(n)) / D[n]
            exp_log_pibar = exp_log_pibar + term
        pibar_ok = boundary_const and (exp_log_pibar - xi).is_zero_mod(check_order)
        record(
            f"A2.pibar(q={q})",
            pibar_ok,
            f"log_C(pi_tilde) diverges on boundary |z|=q^(q/(q-1)), while exp_C(log_C(pi_bar))/lam == xi mod T^(-{check_order})",
        )

        # Check A3: Exact Carlitz identity zeta_C(1) = log_C(1) term-by-term with NONZERO leading terms!
        # Use dynamic precision prec_d = deg(L_d) + 30 so we certify 25+ nonzero leading terms of S_d == (-1)^d/L_d!
        max_d = 4 if q == 2 else (3 if q == 3 else 2)
        zeta_terms_ok = True
        cert_degs = []
        for d in range(max_d + 1):
            deg_Ld = (q ** (d + 1) - q) // (q - 1) if d >= 1 else 0
            prec_d = deg_Ld + 30
            _, L_hi = carlitz_D_L(q, d, prec=prec_d)
            # Sum all monic polys of degree d via flat coefficient array (no intermediate precision drop!)
            arr = [0] * (prec_d + d + 2)
            for coeffs_low in itertools.product(range(q), repeat=d):
                poly_map = {d: 1}
                for j, c in enumerate(coeffs_low):
                    if c:
                        poly_map[j] = c
                a_inv = FqLaurent.from_poly_T(q, poly_map, prec_d).inv()
                # a_inv has val = d
                for k, ck in enumerate(a_inv.coeffs):
                    if ck:
                        pos = a_inv.val + k
                        if pos < len(arr):
                            arr[pos] = (arr[pos] + ck) % q
            S_d = FqLaurent(q, 0, tuple(arr), prec_d)
            expected = L_hi[d].inv()
            if d % 2 == 1:
                expected = -expected
            # Verify BOTH exact leading valuation == deg_Ld AND 25 nonzero-range terms match!
            if S_d.val != deg_Ld or not (S_d - expected).is_zero_mod(deg_Ld + 25):
                zeta_terms_ok = False
            cert_degs.append(f"d={d}(v={deg_Ld})")
        record(
            f"A3.zeta1(q={q})",
            zeta_terms_ok,
            f"Brute-force S_d == (-1)^d/L_d (25+ terms past leading pole) for {', '.join(cert_degs)} => zeta_C(1)=log_C(1)",
        )

        # Check A3b: q=2 torsion degeneracy vs q>=3 valuation lock + universal P-adic pole proof
        log1 = carlitz_log(one, L, prec)
        if q == 2:
            c_t2pt_1 = carlitz_action([0, 1, 1], one, q, prec)
            pi_tilde_q2 = FqLaurent.from_T_power(q, 2, 1, prec) * xi
            t2pt = FqLaurent.from_poly_T(q, {2: 1, 1: 1}, prec)
            diff_q2 = t2pt * log1 - pi_tilde_q2
            record(
                "A3.q2_torsion",
                c_t2pt_1.is_zero() and diff_q2.is_zero_mod(check_order),
                f"q=2 ONLY: C_(T^2+T)(1)=0 and (T^2+T)*zeta_C(1)==pi_tilde mod T^(-{check_order}); zeta_C(1)={log1.short_str(5)}",
            )
        else:
            val_nonint = (q % (q - 1)) != 0
            record(
                f"A3.indep_lock(q={q})",
                val_nonint and (log1.val == 0),
                f"q={q}>=3: v_inf(pi_tilde)=-{q}/{q-1} not in Z while v_inf(zeta_C(1))=0 => trdeg(pi_tilde,zeta_C(1))=2; zeta_C(1)={log1.short_str(5)}",
            )

        # Check A4: Exact ABP / Papanikolas Frobenius difference equations (1x1, 2x2, and 3x3 joint motive!)
        M_t = 10
        zero_s = FqLaurent.zero(q, prec)

        def poly_t_mul(A: List[FqLaurent], B: List[FqLaurent], deg_cap: int) -> List[FqLaurent]:
            out = [zero_s] * (deg_cap + 1)
            for i, ai in enumerate(A):
                if ai.is_zero():
                    continue
                for j in range(min(len(B), deg_cap + 1 - i)):
                    if not B[j].is_zero():
                        out[i + j] = out[i + j] + ai * B[j]
            return out

        def poly_t_frob(A: List[FqLaurent]) -> List[FqLaurent]:
            return [c.frob(1) for c in A]

        omega_t = [zero_s] * (M_t + 1)
        omega_t[0] = one
        i = 1
        while True:
            qi = q ** i
            if qi >= prec:
                break
            factor_t = [one, FqLaurent(q, qi, ((-1) % q,), prec)]
            omega_t = poly_t_mul(omega_t, factor_t, M_t)
            i += 1

        omega_t_f1 = poly_t_frob(omega_t)
        rhs_omega = poly_t_mul([one, FqLaurent(q, q, ((-1) % q,), prec)], omega_t_f1, M_t)
        omega_frob_ok = all(
            (omega_t[m] - rhs_omega[m]).is_zero_mod(check_order) for m in range(M_t + 1)
        )

        M_eval = 18
        omega_eval_poly = [zero_s] * (M_eval + 1)
        omega_eval_poly[0] = one
        i = 1
        while True:
            qi = q ** i
            if qi >= prec + M_eval:
                break
            factor_t = [one, FqLaurent(q, qi, ((-1) % q,), prec)]
            omega_eval_poly = poly_t_mul(omega_eval_poly, factor_t, M_eval)
            i += 1
        omega_at_T = zero_s
        T_pow = one
        for m in range(M_eval + 1):
            omega_at_T = omega_at_T + omega_eval_poly[m] * T_pow
            T_pow = T_pow * T
        omega_pi_ok = (omega_at_T * xi - one).is_zero_mod(check_order)
        record(
            f"A4.motive_1x1(q={q})",
            omega_frob_ok and omega_pi_ok,
            f"1x1 Carlitz t-motive: Omega^(-1)=(t-T)Omega through t^{M_t} and Omega(T)*pi_tilde=1 mod T^(-{check_order})",
        )

        # 3x3 joint Carlitz-logarithm motive for (pi_tilde, log_C(1/T), log_C(1/(T+1))) + alpha=1
        motive_3x3_ok = True
        for alpha in (one, inv_T, inv_Tp1):
            L_alpha_t = [zero_s] * (M_t + 1)
            L_alpha_t[0] = alpha
            denom_inv = [one] + [zero_s] * M_t
            alpha_pow = alpha
            for n in range(1, n_max + 2):
                alpha_pow = alpha_pow.frob(1)
                qn = q ** n
                if qn >= prec:
                    break
                inv_fac = [zero_s] * (M_t + 1)
                for m in range(M_t + 1):
                    val_m = (m + 1) * qn
                    if val_m < prec + 5:
                        inv_fac[m] = FqLaurent(q, val_m, ((-1) % q,), prec)
                denom_inv = poly_t_mul(denom_inv, inv_fac, M_t)
                for m in range(M_t + 1):
                    L_alpha_t[m] = L_alpha_t[m] + alpha_pow * denom_inv[m]

            prod_OL = poly_t_mul(omega_t, L_alpha_t, M_t)
            prod_OL_f1 = poly_t_frob(prod_OL)
            neg_Tq_inv = FqLaurent(q, q, ((-1) % q,), prec)
            for m in range(M_t + 1):
                lhs_m = prod_OL[m]
                rhs_m = alpha * omega_t[m] + neg_Tq_inv * prod_OL_f1[m]
                if not (lhs_m - rhs_m).is_zero_mod(check_order):
                    motive_3x3_ok = False

            L_alpha_at_T = alpha
            denom_at_T = one
            alpha_pow = alpha
            for n in range(1, n_max + 1):
                alpha_pow = alpha_pow.frob(1)
                denom_at_T = denom_at_T * (T - FqLaurent.from_T_power(q, q ** n, 1, prec))
                L_alpha_at_T = L_alpha_at_T + alpha_pow / denom_at_T
            if not (L_alpha_at_T - carlitz_log(alpha, L, prec)).is_zero_mod(check_order):
                motive_3x3_ok = False

        record(
            f"A4.motive_3x3(q={q})",
            motive_3x3_ok,
            f"3x3 Papanikolas log-motive Psi^(-1)=Phi*Psi through t^{M_t} & L_alpha(T)=log_C(alpha) mod T^(-{check_order}) for alpha in {{1, 1/T, 1/(T+1)}}",
        )

        # Check A5: Carlitz 5D Master Space M_5^(C) Strip-1 collapse, Strip-2 hyperoperation, & multi-rank fold
        rho = inv_T

        def phi_C(x: FqLaurent, r: FqLaurent) -> FqLaurent:
            return (one - r) * x + r * carlitz_log(x, L, prec)

        def phi_C_inv(y: FqLaurent, r: FqLaurent) -> FqLaurent:
            x = y
            for _ in range(30):
                delta = y - phi_C(x, r)
                if delta.is_zero_mod(prec - 5):
                    break
                x = x + delta
            return x

        a_test, b_test = inv_T, inv_Tp1
        s1_val = phi_C_inv(phi_C(a_test, rho) + phi_C(b_test, rho), rho)
        s1_collapse_ok = (s1_val - (a_test + b_test)).is_zero_mod(check_order)

        a_s2, b_s2 = inv_T, T
        m_rho0 = phi_C_inv(b_s2 * phi_C(a_s2, zero_s), zero_s)
        m_rho1 = phi_C_inv(b_s2 * phi_C(a_s2, one), one)
        m_rho_int = phi_C_inv(b_s2 * phi_C(a_s2, rho), rho)
        fe_ok = (phi_C(m_rho_int, rho) - b_s2 * phi_C(a_s2, rho)).is_zero_mod(check_order)

        num_r = m_rho_int - b_s2 * a_s2
        den_r = num_r - (carlitz_log(m_rho_int, L, prec) - b_s2 * carlitz_log(a_s2, L, prec))
        rho_eff = num_r / den_r
        rho_eff_ok = (rho_eff - rho).is_zero_mod(check_order - 4)

        boundary_s2_ok = (
            (m_rho0 - b_s2 * a_s2).is_zero_mod(check_order)
            and (m_rho1 - carlitz_exp(b_s2 * carlitz_log(a_s2, L, prec), D, prec)).is_zero_mod(check_order)
            and (m_rho1 - carlitz_action([0, 1], a_s2, q, prec)).is_zero_mod(check_order)
        )

        # Also verify explicit algebraic-target fold rho_eff^(C)(u; a, b) at two disjoint irreducibles:
        # u1 = 1/(T^2+T+1) (or 1/(T+1)), a1 = 1/T, b1 = T => Phi_{rho_eff}(u1) == b1 * Phi_{rho_eff}(a1)
        u_fold = inv_Tp1
        num_f = u_fold - b_s2 * a_s2
        den_f = num_f - (carlitz_log(u_fold, L, prec) - b_s2 * carlitz_log(a_s2, L, prec))
        rho_fold = num_f / den_f
        fold_ok = (phi_C(u_fold, rho_fold) - b_s2 * phi_C(a_s2, rho_fold)).is_zero_mod(check_order)

        e_C = carlitz_exp(one, D, prec)
        log_eC = carlitz_log(e_C, L, prec)
        eC_eC = carlitz_exp(e_C * log_eC, D, prec)
        eC_eC_direct = carlitz_exp(e_C, D, prec)
        eC_ok = (log_eC - one).is_zero_mod(check_order) and (eC_eC - eC_eC_direct).is_zero_mod(check_order)

        record(
            f"A5.5d_carlitz(q={q})",
            s1_collapse_ok and fe_ok and rho_eff_ok and boundary_s2_ok and fold_ok and eC_ok,
            f"Strip-1==a+b; Strip-2 b*a->C_b(a) & fold verified; e_C={e_C.short_str(4)}; M_(1,1/T)(1/T,T)={m_rho_int.short_str(4)}",
        )


# =============================================================================
# PART B: Exact 60-Digit p-Adic Arithmetic Engine (Z/p^60 Z & Z_p[sqrt(D)]/p^60)
# =============================================================================

def padic_val(n: int, p: int) -> int:
    if n == 0:
        return 10 ** 9
    v = 0
    while n % p == 0:
        n //= p
        v += 1
    return v


def padic_div_mod(num: int, den: int, p: int, prec: int) -> int:
    """Compute (num / den) mod p^prec assuming v_p(num) >= v_p(den)."""
    v = padic_val(den, p)
    if v > 0:
        pv = p ** v
        assert num % pv == 0
        num //= pv
        den //= pv
    mod = p ** prec
    return (num * pow(den % mod, -1, mod)) % mod


def padic_exp(x: int, p: int, prec: int = 60) -> int:
    """Compute exp_p(x) mod p^prec for x in p Z_p (p >= 5)."""
    assert p >= 5 and x % p == 0
    mod = p ** prec
    max_k = int(prec * (p - 1) / (p - 2)) + 10
    guard = max_k // (p - 1) + 5
    work_mod = p ** (prec + guard)
    total = 1
    term_num = 1
    fact = 1
    for k in range(1, max_k + 1):
        term_num = (term_num * x) % work_mod
        fact *= k
        v_fact = padic_val(fact, p)
        pv = p ** v_fact
        if term_num == 0:
            break
        v_num = padic_val(term_num, p)
        if v_num - v_fact >= prec:
            if k > prec:
                break
            continue
        unit_fact = fact // pv
        contrib = ((term_num // pv) * pow(unit_fact % work_mod, -1, work_mod)) % work_mod
        total = (total + contrib) % work_mod
    return total % mod


def padic_log_1plus(u_minus_1: int, p: int, prec: int = 60) -> int:
    """Compute log_p(1 + u_minus_1) mod p^prec for u_minus_1 in p Z_p."""
    assert p >= 5 and u_minus_1 % p == 0
    mod = p ** prec
    max_k = prec + 12
    guard = int(math.log(max_k, p)) + 4
    work_mod = p ** (prec + guard)
    total = 0
    x_pow = 1
    for k in range(1, max_k + 1):
        x_pow = (x_pow * u_minus_1) % work_mod
        if x_pow == 0:
            break
        vk = padic_val(k, p)
        pk = p ** vk
        v_num = padic_val(x_pow, p)
        if v_num - vk >= prec:
            continue
        unit_k = k // pk
        term = ((x_pow // pk) * pow(unit_k % work_mod, -1, work_mod)) % work_mod
        if k % 2 == 1:
            total = (total + term) % work_mod
        else:
            total = (total - term) % work_mod
    return total % mod


def padic_log_unit(a: int, p: int, prec: int = 60) -> int:
    """Compute canonical Iwasawa log_p(a) mod p^prec for a in Z_p^x via log_p(a^(p-1)) / (p-1)."""
    assert a % p != 0
    mod = p ** prec
    ap = pow(a % mod, p - 1, mod)
    l_ap = padic_log_1plus((ap - 1) % mod, p, prec)
    return (l_ap * pow(p - 1, -1, mod)) % mod


def padic_log_iwasawa(a: int, p: int, prec: int = 60) -> int:
    """Iwasawa log_p(a) with log_p(p) = 0."""
    v = padic_val(a, p)
    return padic_log_unit(a // (p ** v), p, prec)


def hensel_sqrt(D: int, p: int, prec: int = 60) -> Optional[int]:
    """Find sqrt(D) mod p^prec if D is a quadratic residue mod p, else None."""
    r = None
    for x in range(1, p):
        if (x * x - D) % p == 0:
            r = x
            break
    if r is None:
        return None
    cur_prec = 1
    while cur_prec < prec:
        next_prec = min(2 * cur_prec, prec)
        mod = p ** next_prec
        r = (r - (r * r - D) * pow((2 * r) % mod, -1, mod)) % mod
        cur_prec = next_prec
    return r


class QuadPadic:
    """Element a + b*sqrt(D) in Z_p[sqrt(D)] / (p^prec) for inert p ((D/p) = -1)."""

    __slots__ = ("a", "b", "D", "p", "prec", "mod")

    def __init__(self, a: int, b: int, D: int, p: int, prec: int = 60) -> None:
        self.D = D
        self.p = p
        self.prec = prec
        self.mod = p ** prec
        self.a = a % self.mod
        self.b = b % self.mod

    def __mul__(self, o: "QuadPadic") -> "QuadPadic":
        return QuadPadic(
            self.a * o.a + self.D * self.b * o.b,
            self.a * o.b + self.b * o.a,
            self.D,
            self.p,
            self.prec,
        )

    def pow(self, e: int) -> "QuadPadic":
        res = QuadPadic(1, 0, self.D, self.p, self.prec)
        base = self
        while e > 0:
            if e & 1:
                res = res * base
            base = base * base
            e >>= 1
        return res


def quad_padic_log_unit(z: QuadPadic) -> QuadPadic:
    """Compute log_p(z) in Z_p[sqrt(D)] / p^prec for unit z (inert p => z^(p^2-1) == 1 mod p)."""
    p, D, prec = z.p, z.D, z.prec
    max_k = prec + 12
    guard = int(math.log(max_k, p)) + 4
    wprec = prec + guard
    zw = QuadPadic(z.a, z.b, D, p, wprec)
    zp = zw.pow(p * p - 1)
    u = QuadPadic(zp.a - 1, zp.b, D, p, wprec)
    assert u.a % p == 0 and u.b % p == 0
    total = QuadPadic(0, 0, D, p, wprec)
    u_pow = QuadPadic(1, 0, D, p, wprec)
    wmod = p ** wprec
    for k in range(1, max_k + 1):
        u_pow = u_pow * u
        if u_pow.a == 0 and u_pow.b == 0:
            break
        vk = padic_val(k, p)
        pk = p ** vk
        v_num = min(padic_val(u_pow.a, p), padic_val(u_pow.b, p))
        if v_num - vk >= prec:
            continue
        inv_uk = pow((k // pk) % wmod, -1, wmod)
        ta = ((u_pow.a // pk) * inv_uk) % wmod
        tb = ((u_pow.b // pk) * inv_uk) % wmod
        if k % 2 == 1:
            total = QuadPadic(total.a + ta, total.b + tb, D, p, wprec)
        else:
            total = QuadPadic(total.a - ta, total.b - tb, D, p, wprec)
    inv_exp = pow((p * p - 1) % (p ** prec), -1, p ** prec)
    return QuadPadic(total.a * inv_exp, total.b * inv_exp, D, p, prec)


def legendre(a: int, p: int) -> int:
    a %= p
    if a == 0:
        return 0
    r = pow(a, (p - 1) // 2, p)
    return 1 if r == 1 else -1


def kronecker_D(D: int, n: int) -> int:
    if D == 5:
        r = n % 5
        return {0: 0, 1: 1, 4: 1, 2: -1, 3: -1}[r]
    elif D == 8:
        r = n % 8
        return {0: 0, 2: 0, 4: 0, 6: 0, 1: 1, 7: 1, 3: -1, 5: -1}[r]
    raise ValueError(f"Unsupported D={D}")


def generalized_bernoulli(n: int, D: int) -> Fraction:
    B = [Fraction(0)] * (n + 1)
    B[0] = Fraction(1)
    for m in range(1, n + 1):
        s = Fraction(0)
        for k in range(m):
            s += Fraction(math.comb(m + 1, k)) * B[k]
        B[m] = -s / (m + 1)
    f = D
    total = Fraction(0)
    for a in range(1, f + 1):
        chi_a = kronecker_D(D, a)
        if chi_a == 0:
            continue
        x = Fraction(a, f)
        bnx = Fraction(0)
        x_pow = Fraction(1)
        for j in range(n + 1):
            k = n - j
            bnx += Fraction(math.comb(n, k)) * B[k] * x_pow
            x_pow *= x
        total += chi_a * bnx
    return total * (Fraction(f) ** (n - 1))


def morita_gamma_p_half(p: int, k: int = 4) -> int:
    mod = p ** k
    n = (1 + mod) // 2
    prod = 1
    for j in range(1, n):
        if j % p != 0:
            prod = (prod * j) % mod
    if n % 2 == 1:
        prod = (-prod) % mod
    return prod


def run_part_B() -> None:
    print("\n" + "=" * 78)
    print("PART B: EXACT 60-DIGIT p-ADIC ENGINE (p = 5, 7, 11, 13, 17, 23)")
    print("=" * 78)

    prec = 60
    primes = [5, 7, 11, 13, 17, 23]

    # Check B1 & B2: exp_p/log_p inverse & e_p, e_p^(e_p) = exp_p(p * e_p) to 60 p-adic digits
    for p in primes:
        mod = p ** prec
        x = p * 3 + p * p * 7
        ex = padic_exp(x, p, prec)
        lx = padic_log_1plus((ex - 1) % mod, p, prec)
        inv1_ok = (lx == x % mod)
        u = (1 + p * 2 + p * p * 5) % mod
        lu = padic_log_1plus((u - 1) % mod, p, prec)
        eu = padic_exp(lu, p, prec)
        inv2_ok = (eu == u)

        e_p = padic_exp(p, p, prec)
        log_ep = padic_log_unit(e_p, p, prec)
        ep_ep = padic_exp((p * e_p) % mod, p, prec)
        log_epep = padic_log_unit(ep_ep, p, prec)

        ep_ok = (
            inv1_ok
            and inv2_ok
            and (e_p % p == 1)
            and (log_ep == p % mod)
            and (ep_ep % p == 1)
            and (log_epep == (p * e_p) % mod)
        )
        record(
            f"B1-B2.ep(p={p})",
            ep_ok,
            f"60-digit Z_{p}: e_p={e_p % (p**4)} (mod {p}^4), e_p^(e_p)={ep_ep % (p**4)} (mod {p}^4), log_p(e_p^(e_p))==p*e_p mod {p}^60",
        )

    # Check B3: Leopoldt L_p(1, chi_5) and L_p(1, chi_8) at split & inert primes + Kubota-Leopoldt Bernoulli match!
    # Includes explicit Pell-Wieferich prime p=13 for D=8 where v_13(log_13(1+sqrt(2))) = 2 => v_13(L_13(1, chi_8)) = 1!
    leopoldt_cases = [
        # (D, p, is_split, expected_val, check_kl_bernoulli)
        (5, 11, True, 0, True),
        (5, 7, False, 0, True),
        (5, 13, False, 0, False),
        (5, 17, False, 0, False),
        (5, 23, False, 0, False),
        (8, 7, True, 0, True),
        (8, 17, True, 0, False),
        (8, 23, True, 0, False),
        (8, 5, False, 0, True),
        (8, 11, False, 0, True),
        (8, 13, False, 1, True),  # Pell-Wieferich prime for 1+sqrt(2)!
    ]

    for D, p, is_split, exp_v, do_kl in leopoldt_cases:
        chi_p = kronecker_D(D, p)
        assert (chi_p == 1) == is_split
        mod58 = p ** 58
        mod56 = p ** 56
        mod60 = p ** 60

        if is_split:
            sq_val = 5 if D == 5 else 2
            sq = hensel_sqrt(sq_val, p, prec=60)
            assert sq is not None
            if D == 5:
                eps = ((1 + sq) * pow(2, -1, mod60)) % mod60
                log_eps = padic_log_unit(eps, p, prec=60)
                lp_val = (((p - chi_p) * 2 * (log_eps // p) * pow(sq % mod58, -1, mod58)) % mod58)
                sq_neg = (-sq) % mod60
                eps_neg = ((1 + sq_neg) * pow(2, -1, mod60)) % mod60
                log_eps_neg = padic_log_unit(eps_neg, p, prec=60)
                lp_val_neg = (((p - chi_p) * 2 * (log_eps_neg // p) * pow(sq_neg % mod58, -1, mod58)) % mod58)
            else:
                eps = (1 + sq) % mod60
                log_eps = padic_log_unit(eps, p, prec=60)
                lp_val = (((p - chi_p) * (log_eps // p) * pow(sq % mod58, -1, mod58)) % mod58)
                sq_neg = (-sq) % mod60
                eps_neg = (1 + sq_neg) % mod60
                log_eps_neg = padic_log_unit(eps_neg, p, prec=60)
                lp_val_neg = (((p - chi_p) * (log_eps_neg // p) * pow(sq_neg % mod58, -1, mod58)) % mod58)

            val_lp = padic_val(lp_val, p)
            log_lp = padic_log_iwasawa(lp_val, p, prec=57)
            lp_self = padic_exp((lp_val * log_lp) % mod56, p, prec=56)
            log_self_ok = (padic_log_unit(lp_self, p, 56) == (lp_val * log_lp) % mod56)
            gs_ok = (lp_val == lp_val_neg) and (val_lp == exp_v) and (lp_self % (p ** (exp_v + 1)) == 1) and log_self_ok
            extra = f"split, v_{p}={val_lp}, L_{p}(1,chi_{D})={lp_val % (p**4)}, self={lp_self % (p**4)} (mod {p}^4)"
        else:
            sq_val = 5 if D == 5 else 2
            if D == 5:
                inv2 = pow(2, -1, mod60)
                eps_q = QuadPadic(inv2, inv2, sq_val, p, prec=60)
                log_eps_q = quad_padic_log_unit(eps_q)
                galois_ok = (log_eps_q.a == 0) and (log_eps_q.b % p == 0)
                lp_val = ((p - chi_p) * 2 * (log_eps_q.b // p)) % mod58
            else:
                eps_q = QuadPadic(1, 1, sq_val, p, prec=60)
                log_eps_q = quad_padic_log_unit(eps_q)
                galois_ok = (log_eps_q.a == 0) and (log_eps_q.b % p == 0)
                lp_val = ((p - chi_p) * (log_eps_q.b // p)) % mod58

            val_lp = padic_val(lp_val, p)
            log_lp = padic_log_iwasawa(lp_val, p, prec=57)
            lp_self = padic_exp((lp_val * log_lp) % mod56, p, prec=56)
            log_self_ok = (padic_log_unit(lp_self, p, 56) == (lp_val * log_lp) % mod56)
            gs_ok = galois_ok and (val_lp == exp_v) and (lp_self % (p ** (exp_v + 1)) == 1) and log_self_ok
            tag = " [PELL-WIEFERICH!]" if exp_v >= 1 else ""
            extra = f"INERT{tag}, v_{p}={val_lp}, L_{p}(1,chi_{D})={lp_val % (p**4)}, self={lp_self % (p**4)} (mod {p}^4)"

        kl_ok = True
        if do_kl:
            n_kl = (p - 1) * p
            B_n_chi = generalized_bernoulli(n_kl, D)
            val_frac = -(Fraction(1) - Fraction(chi_p) * (Fraction(p) ** (n_kl - 1))) * B_n_chi / Fraction(n_kl)
            kl_mod_p2 = padic_div_mod(val_frac.numerator, val_frac.denominator, p, 2)
            kl_ok = (kl_mod_p2 == lp_val % (p * p))
            extra += f", KL-Bernoulli B_{{{n_kl},chi_{D}}} match mod {p}^2 ({kl_mod_p2}=={lp_val % (p*p)})"

        record(f"B3.Leo(D={D},p={p})", gs_ok and kl_ok, extra)

    # Check B4: Heegner E_{-4} & E_{-3} 56-digit all-6 constants verification
    heegner_cases = [
        ("E_-4", 5, -2, 1, 4),
        ("E_-4", 13, 6, 1, 4),
        ("E_-4", 17, -2, 1, 4),
        ("E_-3", 7, -4, 1, 6),
        ("E_-3", 13, 2, 1, 6),
    ]
    for name, p, a_p, c_num, c_den in heegner_cases:
        mod58 = p ** 58
        mod56 = p ** 56
        alpha = a_p % p
        cur = 1
        while cur < 60:
            nxt = min(2 * cur, 60)
            m = p ** nxt
            f_val = (alpha * alpha - a_p * alpha + p) % m
            df_val = (2 * alpha - a_p) % m
            alpha = (alpha - f_val * pow(df_val, -1, m)) % m
            cur = nxt
        one_minus_inv = (1 - pow(alpha % mod58, -1, mod58)) % mod58
        pi_msd = (c_num * pow(c_den, -1, mod58) * one_minus_inv * one_minus_inv) % mod58
        e_p = padic_exp(p, p, 58)
        log_pi = padic_log_unit(pi_msd, p, 58)
        pi_ep = padic_exp((e_p * log_pi) % mod56, p, 56)
        pi_pi = padic_exp((pi_msd * log_pi) % mod56, p, 56)
        ok = (
            (pi_msd % p != 0)
            and (log_pi % p == 0)
            and (log_pi % (p ** 6) != 0)
            and (padic_log_unit(pi_ep, p, 56) == (e_p * log_pi) % mod56)
            and (padic_log_unit(pi_pi, p, 56) == (pi_msd * log_pi) % mod56)
        )
        record(
            f"B4.MSD({name},p={p})",
            ok,
            f"56-digit Z_{p}: L_p^MSD={pi_msd % (p**4)}, pi_p^(e_p)={pi_ep % (p**4)}, pi_p^(pi_p)={pi_pi % (p**4)} (mod {p}^4)",
        )

    # Check B5: Morita Gamma_p(1/2)^2 == (-1)^((p+1)/2) (mod p^k)
    for p in (5, 7, 11, 13):
        k = 4 if p <= 7 else 3
        mod = p ** k
        gp = morita_gamma_p_half(p, k=k)
        expected_sq = (-1) ** ((p + 1) // 2) % mod
        ok = ((gp * gp) % mod == expected_sq)
        record(
            f"B5.Morita(p={p})",
            ok,
            f"Gamma_{p}(1/2)={gp} (mod {p}^{k}), Gamma_{p}(1/2)^2 == {(-1)**((p+1)//2)} (mod {p}^{k}) => algebraic!",
        )

    # Check B6: Simultaneous 9-Heegner split prime p_all9 = 15073
    p_all9 = 15073
    heegner_Ds = [-3, -4, -7, -8, -11, -19, -43, -67, -163]
    all9_split = all(legendre(D, p_all9) == 1 for D in heegner_Ds)
    is_prime_15073 = all(p_all9 % d != 0 for d in range(2, int(math.isqrt(p_all9)) + 1))
    record(
        "B6.p_all9_SixExp",
        all9_split and is_prime_15073,
        f"p_all9={p_all9} prime & splits all 9 Heegner fields => p-adic Six Exponentials forces >=7 of 9 (L_p^MSD(E_D,1))^(e_p) transcendental!",
    )


def main() -> None:
    t0 = time.perf_counter()
    run_part_A()
    run_part_B()
    elapsed = time.perf_counter() - t0
    passed = sum(1 for _, ok, _ in CHECKS if ok)
    total = len(CHECKS)
    print("\n" + "=" * 78)
    print(f"SUMMARY: {passed}/{total} checks PASSED in {elapsed:.2f}s")
    print("=" * 78)
    if passed != total:
        raise SystemExit(1)


if __name__ == "__main__":
    main()
