"""Deformed-arithmetic families, implemented on a common interface for comparison.

Card c88e0d9b.  Every family here is a one-parameter family of binary operations
built by conjugating ordinary addition (or ordinary multiplication) through a
generator:

        op_t(a, b) = G_t^{-1}( G_t(a) + G_t(b) ).

What separates the families is the *path* the generator takes and how it is
normalised.  The families implemented are

  ConstructionA         Phi_q(x) = (1-q) x + q ln x                (this project)
  ConstructionA_M       second strip, M_q(a,b) = Phi_q^{-1}(b Phi_q(a))
  NaudtsNormalisedLinear   the same linear path, but normalised so G(1) = 0
  TsallisQProduct       ln_q(x) = (x^{1-q} - 1)/(1-q)              Borges 2004
  TsallisQSum           x + y + (1-q) x y                          Borges 2004
  KaniadakisKappaProduct   ln_k(x) = (x^k - x^{-k}) / (2k)         Kaniadakis 2002
  KaniadakisKappaSum    x sqrt(1 + k^2 y^2) + y sqrt(1 + k^2 x^2)  Kaniadakis 2002
  KaniadakisFieldProduct   (x (*) y)_{k} = x_{k} y_{k}             Kaniadakis 2002
  UrbanAddiplication    exp^{o n}( exp^{o -n} a + exp^{o -n} b )   Urban 2015/2018
  BennettFamily         exp^{o t}( exp^{o -t} a . exp^{o -t} b )   Bennett 1915
  CrespoMontansH32      agmo( agm(x, y), eps_{3/2} )               Crespo-Montans 2016

Sources for the formulas are recorded in
``literature/deformed_arithmetic_prior_art.md``.

Run this file directly for a quick self-check of the generator round trips.
"""

from mpmath import (mp, mpf, log, exp, sqrt, asinh, sinh, lambertw, agm,
                    findroot, isnan, isinf, inf, nstr)

mp.dps = 30

# --------------------------------------------------------------------------
# helpers
# --------------------------------------------------------------------------

_UNDEF = None          # returned when an operation is outside its domain


def _mp(x):
    return x if isinstance(x, type(mpf(0))) else mpf(x)


class Family:
    """Common interface.

    ``op(t, a, b)``      the binary operation at parameter ``t``
    ``t_lo`` / ``t_hi``  parameter values at the two ends of the range
    ``end_lo(a, b)`` / ``end_hi(a, b)``  the operations those ends should equal
    ``identity(t)``      neutral element, or ``None`` if it has to be solved for
    ``associative``      documented/expected associativity
    ``domain``           human-readable description
    """

    name = "family"
    parameter = "t"
    t_lo, t_hi = mpf(0), mpf(1)
    end_lo_name = "a + b"
    end_hi_name = "a * b"
    associative = True
    commutative = True
    domain = "(0, inf)"
    closed_form_inverse = "-"
    calculus_in_source = "-"
    # starting points for an independent numerical solve of op(t, a, e) = a
    identity_guesses = (mpf('0.7'), mpf('0.3'), mpf('1.0'), mpf('0.05'))

    def op(self, t, a, b):                      # pragma: no cover - interface
        raise NotImplementedError

    def end_lo(self, a, b):
        return _mp(a) + _mp(b)

    def end_hi(self, a, b):
        return _mp(a) * _mp(b)

    def identity(self, t):
        """Neutral element e with op(t, a, e) = a, solved numerically."""
        a = mpf(3)
        try:
            return findroot(lambda e: self.op(t, a, e) - a, mpf('0.7'))
        except Exception:
            return None


# --------------------------------------------------------------------------
# Construction A  (this project)
# --------------------------------------------------------------------------

def phi(q, x):
    """Phi_q(x) = (1-q) x + q ln x."""
    q, x = _mp(q), _mp(x)
    return (1 - q) * x + q * log(x)


def alpha(q):
    q = _mp(q)
    return (1 - q) / q


def phi_inv(q, s):
    """Phi_q^{-1}(s) = W(alpha e^{s/q}) / alpha."""
    q, s = _mp(q), _mp(s)
    a = alpha(q)
    return lambertw(a * exp(s / q)) / a


def A_q(q, a, b):
    """Construction A first strip: addition -> multiplication."""
    q = _mp(q)
    if q <= 0:
        return _mp(a) + _mp(b)
    if q >= 1:
        return _mp(a) * _mp(b)
    return phi_inv(q, phi(q, a) + phi(q, b))


def A_q_closed(q, a, b):
    """Closed form  W(alpha a b e^{alpha(a+b)}) / alpha."""
    q, a, b = _mp(q), _mp(a), _mp(b)
    al = alpha(q)
    return lambertw(al * a * b * exp(al * (a + b))) / al


def M_q(q, a, b):
    """Construction A second strip: multiplication -> exponentiation."""
    q = _mp(q)
    if q <= 0:
        return _mp(a) * _mp(b)
    if q >= 1:
        return _mp(a) ** _mp(b)
    return phi_inv(q, _mp(b) * phi(q, a))


def e_q(q):
    """Neutral element of A_q:  e_q = W(alpha)/alpha,  0 -> Omega -> 1."""
    q = _mp(q)
    if q <= 0:
        return mpf(0)
    if q >= 1:
        return mpf(1)
    al = alpha(q)
    return lambertw(al) / al


class ConstructionA(Family):
    name = "Construction A  A_q"
    parameter = "q"
    end_lo_name, end_hi_name = "a + b", "a * b"
    domain = "a, b > 0  (q > 0); (0, inf) is a group iso to (R, +)"
    closed_form_inverse = "Phi_q^{-1}(s) = W(alpha e^{s/q})/alpha, alpha=(1-q)/q"
    calculus_in_source = "D_q f = Phi^{-1}((Phi o f)'), I_q f = Phi^{-1}(int Phi o f)"

    def op(self, t, a, b):
        return A_q(t, a, b)

    def identity(self, t):
        return e_q(t)


class ConstructionA_M(Family):
    """Second strip.  Not a conjugated addition: b enters as a scalar."""
    name = "Construction A  M_q"
    parameter = "q"
    end_lo_name, end_hi_name = "a * b", "a ** b"
    associative = False          # a^b is not associative either
    commutative = False
    domain = "a > 0, b real"
    closed_form_inverse = "M_q = W(alpha a^b e^{alpha a b})/alpha"

    def op(self, t, a, b):
        return M_q(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) * _mp(b)

    def end_hi(self, a, b):
        return _mp(a) ** _mp(b)

    def identity(self, t):
        return mpf(1)            # M_q(a, 1) = a for every q


# --------------------------------------------------------------------------
# The same linear path, Naudts-normalised so that G(1) = 0
# --------------------------------------------------------------------------

def L_q(q, x):
    """(1-q)(x-1) + q ln x  --  the Naudts phi-logarithm with

           phi(t) = t / ((1-q) t + q),      L_q(1) = 0.

    Differs from Phi_q by the constant (1-q).
    """
    q, x = _mp(q), _mp(x)
    return (1 - q) * (x - 1) + q * log(x)


def L_q_inv(q, s):
    q, s = _mp(q), _mp(s)
    return phi_inv(q, s + (1 - q))


class NaudtsNormalisedLinear(Family):
    """Control experiment: identical generator path, normalised to L(1) = 0.

    Shows that the *whole* difference between Construction A and the
    nonextensive families is the additive constant (1-q) in the generator.
    """
    name = "Normalised linear path (Naudts form)"
    parameter = "q"
    end_lo_name, end_hi_name = "a + b - 1", "a * b"
    domain = "a, b > 0"
    closed_form_inverse = "L_q^{-1}(s) = W(alpha e^{(s+1-q)/q})/alpha"

    def op(self, t, a, b):
        t = _mp(t)
        if t <= 0:
            return _mp(a) + _mp(b) - 1
        if t >= 1:
            return _mp(a) * _mp(b)
        return L_q_inv(t, L_q(t, a) + L_q(t, b))

    def end_lo(self, a, b):
        return _mp(a) + _mp(b) - 1

    def identity(self, t):
        return mpf(1)            # L_q(1) = 0 for every q


# --------------------------------------------------------------------------
# Tsallis / Borges q-algebra
# --------------------------------------------------------------------------

def ln_q(q, x):
    """Tsallis q-logarithm  (x^{1-q} - 1)/(1-q),  ln_1 = ln."""
    q, x = _mp(q), _mp(x)
    if q == 1:
        return log(x)
    return (x ** (1 - q) - 1) / (1 - q)


def exp_q(q, x):
    """Tsallis q-exponential  [1 + (1-q) x]_+^{1/(1-q)},  exp_1 = exp."""
    q, x = _mp(q), _mp(x)
    if q == 1:
        return exp(x)
    base = 1 + (1 - q) * x
    if base <= 0:
        return mpf(0)                       # Tsallis cutoff  [.]_+
    return base ** (1 / (1 - q))


def q_product(q, x, y):
    """Borges q-product  [x^{1-q} + y^{1-q} - 1]_+^{1/(1-q)}  = ln_q^{-1}(ln_q x + ln_q y)."""
    q, x, y = _mp(q), _mp(x), _mp(y)
    if q == 1:
        return x * y
    base = x ** (1 - q) + y ** (1 - q) - 1
    if base <= 0:
        return mpf(0)                       # cutoff
    return base ** (1 / (1 - q))


def q_sum(q, x, y):
    """Borges q-sum  x + y + (1-q) x y  = ln_q(exp_q(x) exp_q(y))."""
    q, x, y = _mp(q), _mp(x), _mp(y)
    return x + y + (1 - q) * x * y


def q_power(q, x, n):
    """Borges q-power  x^{(x)n} = [n x^{1-q} - (n-1)]_+^{1/(1-q)} = ln_q^{-1}(n ln_q x).

    The Tsallis analogue of Construction A's second strip M_q.
    """
    q, x, n = _mp(q), _mp(x), _mp(n)
    if q == 1:
        return x ** n
    base = n * x ** (1 - q) - (n - 1)
    if base <= 0:
        return mpf(0)
    return base ** (1 / (1 - q))


class TsallisQProduct(Family):
    name = "Tsallis / Borges q-product"
    parameter = "q"
    t_lo, t_hi = mpf(0), mpf(1)
    end_lo_name, end_hi_name = "a + b - 1", "a * b"
    domain = "a, b > 0 with a^{1-q} + b^{1-q} > 1 (Tsallis cutoff)"
    closed_form_inverse = "exp_q(x) = [1+(1-q)x]_+^{1/(1-q)}  (elementary)"
    calculus_in_source = ("D_(q) f = [1+(1-q)x] f'(x);  dual D^(q) f = f'/[1+(1-q)f];  "
                          "q-integral int f/[1+(1-q)x] dx")

    def op(self, t, a, b):
        return q_product(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) + _mp(b) - 1

    def identity(self, t):
        return mpf(1)            # ln_q(1) = 0 for every q


class TsallisQSum(Family):
    name = "Tsallis / Borges q-sum"
    parameter = "q"
    identity_guesses = (mpf('0.2'), mpf('-0.2'), mpf('0.01'))
    end_lo_name, end_hi_name = "x + y + x y", "x + y"
    domain = "all of R (no cutoff)"
    closed_form_inverse = "opposite:  -x / (1 + (1-q) x)"

    def op(self, t, a, b):
        return q_sum(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) + _mp(b) + _mp(a) * _mp(b)      # q = 0

    def end_hi(self, a, b):
        return _mp(a) + _mp(b)                        # q = 1

    def identity(self, t):
        return mpf(0)            # x (+)_q 0 = x for every q


# --------------------------------------------------------------------------
# Kaniadakis kappa-algebra
# --------------------------------------------------------------------------

def ln_kappa(k, x):
    """kappa-logarithm  (x^k - x^{-k}) / (2k)  = sinh(k ln x)/k."""
    k, x = _mp(k), _mp(x)
    if k == 0:
        return log(x)
    return (x ** k - x ** (-k)) / (2 * k)


def exp_kappa(k, x):
    """kappa-exponential  (k x + sqrt(1 + k^2 x^2))^{1/k}."""
    k, x = _mp(k), _mp(x)
    if k == 0:
        return exp(x)
    return (k * x + sqrt(1 + k * k * x * x)) ** (1 / k)


def kappa_product(k, x, y):
    """Kaniadakis kappa-product of positive reals: ln_k^{-1}(ln_k x + ln_k y).

    (Eq. 2.57 of Kaniadakis 2002 in function form.)  Reduces to x y at k = 0.
    """
    k, x, y = _mp(k), _mp(x), _mp(y)
    if k == 0:
        return x * y
    return exp_kappa(k, ln_kappa(k, x) + ln_kappa(k, y))


def kappa_sum(k, x, y):
    """Kaniadakis kappa-sum on R:  x sqrt(1 + k^2 y^2) + y sqrt(1 + k^2 x^2).

    This is (x (+) y)_{k} = x_{k} + y_{k} with x_{k} = arcsinh(k x)/k
    (Kaniadakis 2002, Eq. 2.3, generator g = id).
    """
    k, x, y = _mp(k), _mp(x), _mp(y)
    return x * sqrt(1 + k * k * y * y) + y * sqrt(1 + k * k * x * x)


def kappa_field_product(k, x, y):
    """Kaniadakis number-level kappa-product:  (x (*) y)_{k} = x_{k} . y_{k},
    with x_{k} = arcsinh(k x)/k.  Neutral element I = sinh(k)/k."""
    k, x, y = _mp(k), _mp(x), _mp(y)
    if k == 0:
        return x * y
    return sinh(k * (asinh(k * x) / k) * (asinh(k * y) / k)) / k


class KaniadakisKappaProduct(Family):
    name = "Kaniadakis kappa-product"
    parameter = "kappa"
    t_lo, t_hi = mpf(0), mpf(1)
    end_lo_name, end_hi_name = "a * b", "exp_1(ln_1 a + ln_1 b)  (no classical name)"
    domain = "a, b > 0"
    closed_form_inverse = "exp_k(x) = (k x + sqrt(1+k^2 x^2))^{1/k}  (elementary)"
    calculus_in_source = "kappa-derivative d f / d x_{k} = f'(x) / (dx_{k}/dx)"

    def op(self, t, a, b):
        return kappa_product(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) * _mp(b)

    def end_hi(self, a, b):
        return kappa_product(mpf(1), a, b)

    def identity(self, t):
        return mpf(1)            # ln_k(1) = 0 for every kappa


class KaniadakisKappaSum(Family):
    name = "Kaniadakis kappa-sum"
    parameter = "kappa"
    identity_guesses = (mpf('0.2'), mpf('-0.2'), mpf('0.01'))
    end_lo_name, end_hi_name = "a + b", "relativistic-style sum (no mult. limit)"
    domain = "all of R"
    closed_form_inverse = "x^{k} = sinh(k x)/k  (elementary)"

    def op(self, t, a, b):
        return kappa_sum(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) + _mp(b)

    def end_hi(self, a, b):
        return kappa_sum(mpf(1), a, b)

    def identity(self, t):
        return mpf(0)


class KaniadakisFieldProduct(Family):
    """The one deformed product in this literature that has a MOVING identity."""
    name = "Kaniadakis field product (x*y)_{k}=x_{k} y_{k}"
    parameter = "kappa"
    identity_guesses = (mpf('1.05'), mpf('1.0'), mpf('0.9'))
    end_lo_name, end_hi_name = "a * b", "field product at kappa = 1"
    domain = "R (field (R, (+), (*)) iso to (R, +, .))"
    closed_form_inverse = "x^{k} = sinh(k x)/k"

    def op(self, t, a, b):
        return kappa_field_product(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) * _mp(b)

    def end_hi(self, a, b):
        return kappa_field_product(mpf(1), a, b)

    def identity(self, t):
        t = _mp(t)
        if t == 0:
            return mpf(1)
        return sinh(t) / t                  # I = 1^{k}


# --------------------------------------------------------------------------
# Urban addiplication and the Bennett family: fractional iterates of exp
# --------------------------------------------------------------------------
#
# exp^{o n} needs a fractional-iteration scheme.  We use the standard
# "linear approximation" super-exponential, which is C^0 (C^1 away from the
# knots) and is the scheme most often used for quick tetration numerics:
#
#     sexp(x) = x + 1                on [-1, 0]
#     sexp(x) = exp(sexp(x - 1))     for x > 0
#     sexp(x) = ln(sexp(x + 1))      for x < -1
#
# then  exp^{o n}(x) = sexp(n + sexp^{-1}(x)).
#
# The scheme is NOT canonical; a second, smoother base is provided so that
# scheme dependence can be exhibited numerically.

def _sexp(x, base="linear"):
    x = _mp(x)
    if x > 0:
        return exp(_sexp(x - 1, base))
    if x < -1:
        v = _sexp(x + 1, base)
        if v <= 0:
            return mpf('-inf')
        return log(v)
    # base interval [-1, 0]
    if base == "linear":
        return x + 1
    # a smoother alternative that also satisfies f(-1)=0, f(0)=1
    return (2 ** (x + 1)) - 1 + mpf(0)


def _base_inverse(y, base="linear"):
    """Inverse of _sexp restricted to the base interval [-1, 0] (range [0, 1])."""
    y = _mp(y)
    if base == "linear":
        return y - 1
    return log(y + 1) / log(2) - 1


def _slog(y, base="linear"):
    """Exact inverse of _sexp: iterate log/exp into the base interval [0, 1]."""
    y = _mp(y)
    k = 0
    guard = 0
    while y > 1 and guard < 100:
        y = log(y)
        k += 1
        guard += 1
    while y <= 0 and guard < 200:
        y = exp(y)
        k -= 1
        guard += 1
    return k + _base_inverse(y, base)


def exp_iter(n, x, base="linear"):
    """exp^{o n}(x) via the chosen super-exponential."""
    n = _mp(n)
    if n == 0:
        return _mp(x)
    if n == 1:
        return exp(_mp(x))
    if n == -1:
        return log(_mp(x))
    return _sexp(n + _slog(x, base), base)


def urban_addiplication(n, a, b, base="linear"):
    """exp^{o n}( exp^{o -n}(a) + exp^{o -n}(b) )  (Urban 2015/2018)."""
    n = _mp(n)
    if n == 0:
        return _mp(a) + _mp(b)
    if n == 1:
        return _mp(a) * _mp(b)
    return exp_iter(n, exp_iter(-n, a, base) + exp_iter(-n, b, base), base)


def bennett(t, a, b, base="linear"):
    """exp^{o t}( exp^{o -t}(a) . exp^{o -t}(b) ): multiplication -> a^{ln b}."""
    t = _mp(t)
    if t == 0:
        return _mp(a) * _mp(b)
    if t == 1:
        return exp(log(_mp(a)) * log(_mp(b)))
    return exp_iter(t, exp_iter(-t, a, base) * exp_iter(-t, b, base), base)


class UrbanAddiplication(Family):
    name = "Urban addiplication"
    parameter = "n"
    end_lo_name, end_hi_name = "a + b", "a * b"
    domain = "wherever exp^{o -n} is defined; scheme dependent"
    closed_form_inverse = "none (fractional iterate of exp; no closed form)"
    calculus_in_source = "none (used as a neural transfer function)"

    def op(self, t, a, b):
        return urban_addiplication(t, a, b)


class BennettFamily(Family):
    name = "Bennett / non-Newtonian field transport"
    parameter = "t"
    identity_guesses = (mpf('1.3'), mpf('2.0'), mpf('1.05'))
    end_lo_name, end_hi_name = "a * b", "exp(ln a ln b)"
    domain = "a, b > 0 (Bennett's H_3 needs a, b > 0)"
    closed_form_inverse = "none for fractional t"
    calculus_in_source = ("Grossman-Katz geometric / bigeometric derivative "
                          "e^{f'/f}, e^{x f'/f}")

    def op(self, t, a, b):
        return bennett(t, a, b)

    def end_lo(self, a, b):
        return _mp(a) * _mp(b)

    def end_hi(self, a, b):
        return exp(log(_mp(a)) * log(_mp(b)))

    def identity(self, t):
        # need exp^{o -t}(e) = 1, i.e. e = exp^{o t}(1): moves 1 -> e
        t = _mp(t)
        if t == 0:
            return mpf(1)
        return exp_iter(t, mpf(1))


# --------------------------------------------------------------------------
# Crespo-Montans H_{3/2}
# --------------------------------------------------------------------------
#
# Crespo & Montans 2016 build H_{3/2} from the arithmetic-geometric mean:
#
#     m_{3/2}(x, y) = agm(x, y)                              (their Eq. 31)
#     x .._{3/2} y  = agmo( agm(x, y), eps_{3/2} )           (their Eq. 38)
#     eps_{3/2}     = agmo(2, 4) ~ 0.70305193814261          (their Eq. 37)
#
# where agmo(m, x) ("agm opposite term") is the y with agm(x, y) = m.

def agm_opposite(m, x):
    """agmo(m, x): the y > 0 with agm(x, y) = m."""
    m, x = _mp(m), _mp(x)
    f = lambda y: agm(x, y) - m
    guess = 2 * m - x if 2 * m - x > 0 else m
    return findroot(f, guess)


EPS_32 = None                     # filled in lazily


def crespo_montans_eps():
    """eps_{3/2} = agmo(2, 4)."""
    global EPS_32
    if EPS_32 is None:
        EPS_32 = agm_opposite(mpf(2), mpf(4))
    return EPS_32


def crespo_montans_H32(x, y):
    """x .._{3/2} y = agmo( agm(x, y), eps_{3/2} )."""
    return agm_opposite(agm(_mp(x), _mp(y)), crespo_montans_eps())


class CrespoMontansH32(Family):
    """Single operation, not a family: only rank 3/2 is constructed."""
    name = "Crespo-Montans H_{3/2}"
    parameter = "r (only r = 3/2 constructed)"
    end_lo_name, end_hi_name = "a + b", "a * b"
    associative = False
    domain = "a, b > 0"
    closed_form_inverse = "agmo, computed numerically (agm has no elementary inverse)"
    calculus_in_source = "none"

    def op(self, t, a, b):
        t = _mp(t)
        if t <= 1:
            return _mp(a) + _mp(b)
        if t >= 2:
            return _mp(a) * _mp(b)
        return crespo_montans_H32(a, b)

    def identity(self, t):
        t = _mp(t)
        if t <= 1:
            return mpf(0)
        if t >= 2:
            return mpf(1)
        return crespo_montans_eps()


# --------------------------------------------------------------------------
# registry
# --------------------------------------------------------------------------

ALL_FAMILIES = [
    ConstructionA(),
    NaudtsNormalisedLinear(),
    TsallisQProduct(),
    TsallisQSum(),
    KaniadakisKappaProduct(),
    KaniadakisKappaSum(),
    KaniadakisFieldProduct(),
    UrbanAddiplication(),
    BennettFamily(),
    CrespoMontansH32(),
]

# Families that claim to interpolate ordinary + and ordinary x.
PLUS_TIMES_FAMILIES = [ConstructionA(), UrbanAddiplication(), CrespoMontansH32()]


if __name__ == "__main__":
    print("generator round trips")
    for q in ('0.25', '0.5', '0.8'):
        q = mpf(q)
        print("  Phi_q^-1(Phi_q(3))  q=%s -> %s" % (q, nstr(phi_inv(q, phi(q, 3)), 20)))
        print("  L_q^-1(L_q(3))      q=%s -> %s" % (q, nstr(L_q_inv(q, L_q(q, 3)), 20)))
    print("  ln_q^-1(ln_q 3) q=0.4 ->",
          nstr(exp_q(mpf('0.4'), ln_q(mpf('0.4'), 3)), 20))
    print("  ln_k^-1(ln_k 3) k=0.4 ->",
          nstr(exp_kappa(mpf('0.4'), ln_kappa(mpf('0.4'), 3)), 20))
    print("  eps_{3/2} = agmo(2,4) =", nstr(crespo_montans_eps(), 15))
    print("  Omega = W(1)          =", nstr(lambertw(1), 15))
    print("  sexp linear check: exp^{o 1}(2) =", nstr(exp_iter(1, 2), 15),
          " exp^{o 0.5} twice on 2 =",
          nstr(exp_iter(mpf('0.5'), exp_iter(mpf('0.5'), 2)), 15))
