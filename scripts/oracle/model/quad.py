"""hisab 3.6.0's `calc_integral_gauss_legendre`, modelled bit for bit (D9, ADR 007).

Written from the function's comment, where hisab states the order of operations as part of its contract: "THE ORDER OF OPERATIONS", steps
1 to 7, cited below. The nodes and weights are not copied: they are solved here, to 100 digits, and rounded once. probe P1
(scripts/probes/p1_quad.py) compares them with the bundle's tables, and the model with the rule on three targets.
"""
import math
from decimal import Decimal, localcontext
from fractions import Fraction

import mpfr_ref as M

TINY = 2.2250738585072014e-308          # DBL_MIN


def _legendre(n, x):
    """(P_n(x), P_n'(x)) by the recurrence, in the current Decimal context."""
    a, b = Decimal(1), x
    for k in range(2, n + 1):
        a, b = b, ((2 * k - 1) * x * b - (k - 1) * a) / k
    return b, n * (x * b - a) / (x * x - 1)


def rule(n):
    """[(node, weight)] of the n-point Gauss-Legendre rule on [−1, 1], ascending, each the binary64 nearest the exact value."""
    out = []
    with localcontext() as ctx:
        ctx.prec = 110
        for i in range(n):
            x = Decimal(-math.cos(math.pi * (i + 0.75) / (n + 0.5)))
            if 2 * i + 1 == n:
                x = Decimal(0)
            for _ in range(7):                                     # quadratic from 1e-3: far past 100 digits
                p, d = _legendre(n, x)
                x -= p / d
            _, d = _legendre(n, x)
            out.append((M.round_exact(Fraction(x)) if x else 0.0, M.round_exact(Fraction(2 / ((1 - x * x) * d * d)))))
    return out


RULES = {5: rule(5), 16: rule(16)}


class _Sum:
    """Neumaier's compensated sum, its first term the start (steps 5 and 6)."""

    def __init__(self, first):
        self.s, self.c = first, 0.0

    def add(self, t):
        s = self.s
        sn = s + t
        self.c += (t - sn) + s if abs(s) < abs(t) else (s - sn) + t
        self.s = sn

    def total(self):
        return self.s if not math.isfinite(self.s) or self.c == 0 else self.s + self.c


def _panel_sum(samples, nodes, q):
    acc = _Sum(nodes[0][1] * samples[0] * q)
    for (_, w), v in zip(nodes[1:], samples[1:]):
        acc.add(w * v * q)
    return acc.total()


def gauss_legendre(f, a, b, panels, points=16):
    """The composite rule for ∫ f over [a, b], as the binary64 hisab returns. f takes and returns a binary64."""
    if panels < 1 or points not in RULES:
        raise ValueError("HSB_ERR_INVALID_INPUT")
    if b - a == 0:
        return 0.0
    nodes, n = RULES[points], float(panels)
    p = 0                                                           # step 1: the frame
    if math.isfinite(a) and math.isfinite(b):
        if not math.isfinite(b - a):
            p = -1
        elif abs((b - a) / n * 0.5) < TINY:
            p = 600
    into, back = {0: (1.0, 1.0), -1: (0.5, 2.0), 600: (2.0 ** 600, 2.0 ** -600)}[p]
    ta, tb = a * into, b * into
    h = (tb - ta) / n
    first_nan, total, lo = None, None, ta
    for k in range(panels):
        hi = tb if k + 1 == panels else ta + float(k + 1) * h       # step 2: shared edges, the last one exact
        half = (hi - lo) * 0.5                                      # step 3
        mid = lo + half
        samples = [f((mid + half * t) * back if p else mid + half * t) for t, _ in nodes]                  # step 4
        for v in samples:
            if v != v and first_nan is None:
                first_nan = M.from_bits(M.bits(v) | 1 << 51)
        s = _panel_sum(samples, nodes, 1.0)                         # step 5
        value = half * s
        if not math.isfinite(s) and all(map(math.isfinite, samples)):
            value = half * _panel_sum(samples, nodes, 0.25) * 4.0
        if total is None:                                           # step 6
            total = _Sum(value)
        else:
            total.add(value)
        lo = hi
    r = total.total()                                               # step 7
    if r != r:
        return first_nan if first_nan is not None else M.from_bits(0x7FF8 << 48)
    if p == -1:
        return r * 2.0
    if p == 600:
        if math.isfinite(r) and abs(r) >= TINY:                     # the exact pair, rounded once at 2^-600
            pair = Fraction(r) + Fraction(total.c - (r - total.s))
            return M.round_exact(pair / Fraction(2) ** 600)
        return r * 2.0 ** -600
    return r
