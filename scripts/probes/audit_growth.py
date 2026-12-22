"""The audit of 2.0.0: which closure of CPT92's fit is nearest to linear growth (R27, ADR 003 row 53).

    python3 -I -B scripts/probes/audit_growth.py

The fit is D ∝ a x/(x^(4/7) − y + (1 + x/2)(1 + y/70)) with x = Ω_m(z). Three choices of y, for a universe that also has curvature and
radiation: 1 − x (1.0.1's and 2.0.0's), dark energy's own share, and 1 − x − Ω_k(z) (2.0.1's). Each is held to the growth equation,

    D″ + (2 + d ln E/d ln a) D′ = (3/2) Ω_m(a) D,    ′ = d/d ln a,

by fourth-order Runge-Kutta in ln a from a = 10⁻⁷, on Mészáros's growing mode where there is radiation. Halving its step moves no
figure. In binary64: the figures are for three digits.
"""
import math

STEPS = 6000
UNIVERSES = [("Planck 2018", 0.315, 0.0, 9.21e-5, -1.0), ("WMAP9", 0.2865, 0.0, 8.71e-5, -1.0), ("closed", 0.3, -0.05, 9e-5, -1.0),
             ("open", 0.3, 0.2, 9e-5, -1.0), ("open, without Λ or radiation", 0.3, 0.7, 0.0, -1.0), ("w0 = -0.9", 0.3, 0.0, 9e-5, -0.9)]
REDSHIFTS = (0.5, 1.0, 3.0, 10.0, 30.0, 100.0, 1100.0)


def universe(om, ok, orad, w0):
    ol = 1.0 - om - ok - orad
    terms = lambda a: (orad / a ** 4, om / a ** 3, ok / a ** 2, ol * a ** (-3.0 * (1.0 + w0)))  # noqa: E731
    slopes = (-4.0, -3.0, -2.0, -3.0 * (1.0 + w0))
    return terms, slopes


def growth(om, orad, terms, slopes, steps=STEPS):
    """z ↦ D(z)/D(0)."""
    x0 = math.log(1e-7 if orad else 1e-5)
    a = math.exp(x0)
    y = 1.5 * a * om / orad if orad else a
    d, p = (1.0 + y, y) if orad else (a, a)
    h, grid = -x0 / steps, []

    def rates(x, d, p):
        t = terms(math.exp(x))
        e2 = sum(t)
        return p, 1.5 * t[1] / e2 * d - (2.0 + 0.5 * sum(s * v for s, v in zip(slopes, t)) / e2) * p
    for k in range(steps + 1):
        x = x0 + k * h
        grid.append((d, p))
        a1, b1 = rates(x, d, p)
        a2, b2 = rates(x + h / 2, d + h / 2 * a1, p + h / 2 * b1)
        a3, b3 = rates(x + h / 2, d + h / 2 * a2, p + h / 2 * b2)
        a4, b4 = rates(x + h, d + h * a3, p + h * b3)
        d, p = d + h / 6 * (a1 + 2 * a2 + 2 * a3 + a4), p + h / 6 * (b1 + 2 * b2 + 2 * b3 + b4)

    def at(z):                                                       # cubic Hermite between two steps
        u = (-math.log1p(z) - x0) / h
        k = min(int(u), steps - 1)
        s, (d0, p0), (d1, p1) = u - k, grid[k], grid[k + 1]
        return (d0 * (1 + 2 * s) * (1 - s) ** 2 + h * p0 * s * (1 - s) ** 2 + d1 * s * s * (3 - 2 * s) + h * p1 * s * s * (s - 1)) / grid[-1][0]
    return at


def fit(z, terms, closure):
    """a times CPT92's x/(x^(4/7) − y + (1 + x/2)(1 + y/70))."""
    a = 1.0 / (1.0 + z)
    r, m, k, _ = (t / sum(terms(a)) for t in terms(a))
    y = {"1 - x": 1.0 - m, "dark energy": 1.0 - m - k - r, "1 - x - curvature": 1.0 - m - k}[closure]
    return a * m / (m ** (4.0 / 7.0) - y + (1.0 + m / 2.0) * (1.0 + y / 70.0))


if __name__ == "__main__":
    CLOSURES = ("1 - x", "dark energy", "1 - x - curvature")
    for name, om, ok, orad, w0 in UNIVERSES:
        terms, slopes = universe(om, ok, orad, w0)
        exact, finer = growth(om, orad, terms, slopes), growth(om, orad, terms, slopes, 2 * STEPS)
        print(f"{name}: Ω_m {om}, Ω_k {ok}, Ω_r {orad}, w₀ {w0}; D(z)/D(0), and the fit's error with each y")
        for z in REDSHIFTS:
            assert abs(finer(z) / exact(z) - 1.0) < 1e-6
            off = [fit(z, terms, y) / fit(0.0, terms, y) / exact(z) - 1.0 for y in CLOSURES]
            print(f"  z = {z:<6g} {exact(z):<12.6g}" + "  ".join(f"{y}: {100 * o:+.2f} %" for y, o in zip(CLOSURES, off)))
