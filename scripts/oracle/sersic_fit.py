"""The polynomials of Sersic's b_n (R13, R14; M5): the b with P(2n, b) = 1/2, as a smooth function of a = 2n.

Ciotti & Bertin (1999) give b = a − 1/3 + 8/(405a) + … for large a, an asymptotic series, and P's small-b form gives ln b → −ln 2/a − γ for
small a. What is left over either is smooth:

- a ≥ 1: b = a − 1/3 + G(s) s, s = 1/a, on s ∈ [0, 1/2] and [1/2, 1];
- a < 1: ln b = −ln 2/a + H(a), on the octaves [2^-(k+1), 2^-k] for k = 0 … 5, and on [0, 2^-6], where H is ln Γ(1 + a)/a to within e^-44.

Each piece is interpolated at Chebyshev's nodes in 256-bit arithmetic, with b solved exactly there (truth/web.py), and rewritten in
powers of x, which runs over [−1, 1]: x = 4s − 1, 4s − 3, a 2^(k+2) − 3 and a 2^7 − 1. The splits are powers of 2, so x is exact but on the
two pieces that reach 0. TERMS coefficients are kept, each rounded once; what is cut off is below 2^-60.
"""
import functools

from truth import real as T
from truth import web as TW

TERMS = 24
OCTAVES = 6
NODES = 40


def _g(s):
    a = 1 / s
    return (TW.sersic_b(a / 2) - a + T.Real(1) / 3) * a


def _h(a):
    return T.log(TW.sersic_b(a / 2)) + T.log(T.Real(2)) / a


def _h_small(a):
    return T.log(T.gamma(1 + a)) / a


PIECES = [(_g, 0, 2), (_g, 2, 4)] + [(_h, 2, 4)] * OCTAVES + [(_h_small, 0, 2)]      # each over [lo, hi]/scale
SCALES = [4, 4] + [2 ** (k + 2) for k in range(OCTAVES)] + [2 ** (OCTAVES + 1)]


def _fit(f, lo, hi, scale):
    """The TERMS coefficients of f((x + mid)/scale), lowest power first."""
    mid, n = (lo + hi) // 2, NODES
    angles = [T.pi() * (2 * j + 1) / (2 * n) for j in range(n)]
    values = [f((T.cos(t) + mid) / scale) for t in angles]
    cheb = [T.Real(2 if k else 1) / n * sum((v * T.cos(k * t) for v, t in zip(values, angles)), T.Real(0)) for k in range(n)]
    cut = sum((abs(c) for c in cheb[TERMS:]), T.Real(0))
    assert float(cut) < 2.0 ** -60, (lo, hi, scale, float(cut))
    out, before, now = [T.Real(0)] * TERMS, [T.Real(1)], [T.Real(0), T.Real(1)]        # T_0 and T_1 in powers of x
    for k in range(TERMS):
        for i, c in enumerate(before):
            out[i] = out[i] + cheb[k] * c
        after = [T.Real(0)] + [2 * c for c in now]
        for i, c in enumerate(before):
            after[i] = after[i] - c
        before, now = now, after
    return [float(c) for c in out]


@functools.lru_cache(1)
def table():
    """The nine pieces' coefficients, one after another."""
    with T.wide_range():
        return tuple(c for (f, lo, hi), scale in zip(PIECES, SCALES) for c in _fit(f, lo, hi, scale))
