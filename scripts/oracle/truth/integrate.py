"""The truth's integrals: double-exponential (tanh-sinh) quadrature in Real arithmetic, to far below a binary64 ulp (ADR 004).

An integral of the truth is the integral, not a rule's estimate of it. Tanh-sinh converges almost exponentially in the number of
points for an integrand analytic inside the interval, whatever it does at the ends, and each level halves the step and reuses the
last level's points. A level is accepted when it agrees with the one before to 2^-TOL_BITS of its value: since the error roughly
squares from one level to the next, the accepted value is then far better than that. No convergence by the last level raises, so a
truth that cannot be had is reported, never passed. `integrate` splits the interval where the integrand changes regime.
"""
from fractions import Fraction

from . import real as T

TOL_BITS = 110                  # two levels agree to 1e-33: the value is good to far below 1e-33
T_MAX = 5                       # past |t| = 5 a weight is below 2^-330
MAX_LEVEL = 10

_rules = {}


def _level(k):
    """[(tanh-sinh abscissa offset from the nearer end, as a fraction of the half-width; its weight; its sign)] of level k: the new
    points only (odd multiples of the step), and at level 0 the whole grid. Each node is kept by its distance from the end it is
    near, so a node beside an end is not rounded into it."""
    key = (T.PREC, k)
    if key in _rules:
        return _rules[key]
    h = T.Real(Fraction(1, 2 ** k))
    half_pi = T.pi() / 2
    out = []
    n = T_MAX * 2 ** k
    for j in range(0 if k == 0 else 1, n + 1, 1 if k == 0 else 2):
        t = h * j
        u = half_pi * T.sinh(t)
        e2u = T.exp(2 * u)
        gap = 2 / (e2u + 1)                          # 1 − tanh u, exactly as a distance from the end
        ch = T.cosh(u)
        w = half_pi * T.cosh(t) / (ch * ch)
        out.append((gap, w, j == 0))
    _rules[key] = out
    return out


def tanh_sinh(f, a, b):
    """∫ f over [a, b], a < b given as Reals or numbers. f takes a Real and returns a Real."""
    a, b = T.Real(a), T.Real(b)
    half = (b - a) / 2
    total, previous = T.Real(0), None
    for k in range(MAX_LEVEL + 1):
        part = T.Real(0)
        for gap, w, centre in _level(k):
            off = half * gap
            if centre:
                part = part + w * f(a + half)
            else:
                part = part + w * (f(a + off) + f(b - off))
        total = total + part
        value = total * half / 2 ** k
        if value.is_nan():
            raise ArithmeticError("tanh_sinh: the integrand is not a number")
        if previous is not None and k >= 3:
            diff = abs(value - previous)
            if diff == 0 or diff <= abs(value) * T.Real(Fraction(1, 2 ** TOL_BITS)):
                return value
        previous = value
    raise ArithmeticError(f"tanh_sinh: no convergence over [{float(a)!r}, {float(b)!r}]")


def integrate(f, a, b, splits=()):
    """∫ f over [a, b], split at the given points that lie inside it."""
    a, b = T.Real(a), T.Real(b)
    edges = [a] + sorted((T.Real(s) for s in splits if a < T.Real(s) < b), key=float) + [b]
    total = T.Real(0)
    for lo, hi in zip(edges, edges[1:]):
        total = total + tanh_sinh(f, lo, hi)
    return total
