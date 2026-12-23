"""The truths of the expansion, growth, distances, times and windows (ADR 004): the mathematics 1.0.1's documentation states, on the
same binary64 inputs, in Real arithmetic. A cosmology is its record's fields, each an input; the constants are the port's binary64
values. Integrals are the integrals, by integrate.py, in variables of their own: z for distances and times, a for the age. A
derivative is the limit, by a central difference of step 2^-80 at 256 bits, good to some 1e-48.
"""
import math
from fractions import Fraction
from math import factorial

import constants as P3

from . import integrate as I
from . import real as T

C_KM_S, GYR_S = P3.value("C_KM_S"), P3.value("GYR_S")
MPC_KM, G = P3.value("MPC_KM"), P3.value("G")

FIELDS = ("h", "omega_m", "omega_b", "omega_k", "omega_r", "n_s", "sigma_8", "w0", "wa", "t_cmb", "h0_si", "rho_crit", "omega_lambda")


class Cosmo:
    """A record's fields as Reals."""

    def __init__(self, values):
        for name, v in zip(FIELDS, values):
            setattr(self, name, T.Real(v))


def de_ratio(opz, c):
    """ρ_DE(z)/ρ_DE(0) = (1+z)^(3(1 + w₀ + w_a)) exp(−3 w_a z/(1+z)), the CPL density, as a function of 1 + z."""
    return T.power(opz, 3 * (1 + c.w0 + c.wa)) * T.exp(-3 * c.wa * (opz - 1) / opz)


def e2(opz, c):
    """E² = Ω_r(1+z)⁴ + Ω_m(1+z)³ + Ω_k(1+z)² + Ω_Λ ρ_DE/ρ_DE0."""
    return c.omega_r * opz ** 4 + c.omega_m * opz ** 3 + c.omega_k * opz ** 2 + c.omega_lambda * de_ratio(opz, c)


def eos(z, c):
    return c.w0 + c.wa * z / (1 + z)


def cpt92(x, y):
    """Carroll, Press & Turner (1992), as Eisenstein & Hu (1998) quote it: g = (5/2) x / (x^(4/7) − y + (1 + x/2)(1 + y/70))."""
    return Fraction(5, 2) * x / (T.power(x, T.Real(Fraction(4, 7))) - y + (1 + x / 2) * (1 + y / 70))


def growth_w_unnorm(opz, c):
    """a times the fit, with the density parameters at z that Eisenstein & Hu (1998) print beside it: Ω_m(z) = Ω_m(1+z)³/E², and an
    Ω_Λ(z) that is all but matter and curvature, (Ω_Λ ρ_DE/ρ_DE0 + Ω_r(1+z)⁴)/E² (R27)."""
    whole = e2(opz, c)
    return cpt92(c.omega_m * opz ** 3 / whole, (c.omega_lambda * de_ratio(opz, c) + c.omega_r * opz ** 4) / whole) / opz


def growth_factor_w(z, c):
    return growth_w_unnorm(1 + z, c) / growth_w_unnorm(T.Real(1), c)


def growth_factor(z, c):
    """The flat ΛCDM fit growth_factor documents: Ω_m(z) and Ω_Λ(z) from Ω_m and Ω_Λ alone."""
    def at(opz):
        a3 = 1 / opz ** 3
        den = c.omega_m + c.omega_lambda * a3
        return cpt92(c.omega_m / den, c.omega_lambda * a3 / den) / opz
    return at(1 + z) / at(T.Real(1))


STEP = T.Real(Fraction(1, 2 ** 80))


def growth_rate(z, c):
    """f = d ln D/d ln a of growth_factor_w's D: 1 + z' = (1 + z) e^(∓h)."""
    opz = 1 + z
    late = T.log(growth_w_unnorm(opz * T.exp(-STEP), c))
    early = T.log(growth_w_unnorm(opz * T.exp(STEP), c))
    return (late - early) / (2 * STEP)


def _over_e(z, c, power, start=0):
    """∫ dz′ / ((1+z′)^power E(z′)) from `start`, which is 0, to z."""
    return I.integrate(lambda x: 1 / ((1 + x) ** power * T.sqrt(e2(1 + x, c))), start, z,
                       splits=sorted({*_splits(z), *_dips(start, z, c), *_hump(start, z, c)}))


def _dips(z_lo, z_hi, c):
    """Where E² has a least value of under a third of what its terms are in size, between two redshifts: beside it E² has a pair of
    complex zeros, and tanh-sinh converges quickly only with them at an end. To a float: a split may be anywhere."""
    lo, hi = math.log1p(float(z_lo)), min(math.log1p(float(z_hi)), 100.0)       # E² is one power well before e^100
    if lo >= hi:
        return []
    om, ok, orad, ol, w0, wa = (float(getattr(c, k)) for k in ("omega_m", "omega_k", "omega_r", "omega_lambda", "w0", "wa"))

    def share(u):
        x = math.exp(u)
        t = (orad * x ** 4, om * x ** 3, ok * x * x, ol * math.exp(3 * (1 + w0 + wa) * u - 3 * wa * (1 - 1 / x)))
        return sum(t) / sum(map(abs, t))
    step, out = (hi - lo) / 400, []
    v = [share(lo + step * k) for k in range(401)]
    beyond, w = hi, 1.0                                         # a zero just past z_hi: splits that close in on it by fours
    if share(hi) < 1 / 3:
        for _ in range(60):
            w /= 2
            beyond += w * (share(beyond + w) > 0)
        out += [math.expm1(beyond - 4.0 ** -k) for k in range(1, 26) if lo < beyond - 4.0 ** -k < hi]
    for k in range(1, 400):
        if v[k] < 1 / 3 and v[k] <= v[k - 1] and v[k] < v[k + 1]:
            a, b = lo + step * (k - 1), lo + step * (k + 1)
            for _ in range(80):
                p, q = a + (b - a) / 3, b - (b - a) / 3
                a, b = (a, q) if share(p) < share(q) else (p, b)
            if lo + 1e-9 < a < hi - 1e-9:
                out.append(math.expm1(a))
            reach = math.sqrt(max(share(a), 0.0))               # its zeros are about this far away: splits that close in on them
            out += [math.expm1(a + s * 4.0 ** -k) for s in (-1, 1) for k in range(1, 26) if 4.0 ** -k > reach / 4 and lo < a + s * 4.0 ** -k < hi]
    return out


def _hump(z_lo, z_hi, c):
    """Dark energy far from a constant can rise and fall by a hundred orders of size within ln(1 + z) = 5: splits about where it crosses
    the other terms, which has complex zeros of E² π/|slope| away, and about its peak. To floats, as in _dips."""
    om, ok, orad, ol, w0, wa = (float(getattr(c, k)) for k in ("omega_m", "omega_k", "omega_r", "omega_lambda", "w0", "wa"))
    if abs(w0) + abs(wa) < 5.0:
        return []
    lo, hi = math.log1p(float(z_lo)), min(math.log1p(float(z_hi)), 60.0)

    def over(u):
        """(ln of dark energy over the rest, its slope)."""
        x = math.exp(u)
        rest = orad * x ** 4 + om * x ** 3 + ok * x * x
        return (math.log(abs(ol)) + 3 * (1 + w0 + wa) * u - 3 * wa * (1 - 1 / x) - math.log(rest) if rest > 0.0 and ol != 0.0 else math.inf,
                3 * (w0 + wa - wa / x))
    out, n = [], 4000
    for k in range(n):
        a, b = lo + (hi - lo) * k / n, lo + (hi - lo) * (k + 1) / n
        (fa, sa), (fb, sb) = over(a), over(b)
        if (fa > 0.0) != (fb > 0.0):
            out += [a + d / max(abs(sa), 1.0) for d in (-12.0, -3.0, 0.0, 3.0, 12.0)]
        if (sa > 0.0) != (sb > 0.0):
            out += [a + d / math.sqrt(max(abs(3 * wa) * math.exp(-a), 1.0)) for d in (-6.0, 0.0, 6.0)]
    return [math.expm1(u) for u in out if lo + 1e-9 < u < hi - 1e-9]


def _splits(z):
    """Where the integrand of a long integral changes regime: decades of 1 + z."""
    out, edge = [], 1
    while edge * 10 - 1 < float(z):
        edge *= 10
        out.append(edge - 1)
    return out


def comoving_distance(z, c):
    return C_KM_S / (100 * c.h) * _over_e(z, c, 0)


def luminosity_distance(z, c):
    return (1 + z) * comoving_distance(z, c)


def angular_diameter_distance(z, c):
    return comoving_distance(z, c) / (1 + z)


def distance_modulus(z, c):
    return 5 * T.log10(luminosity_distance(z, c)) + 25


def comoving_volume_element(z, c):
    chi = comoving_distance(z, c)
    return C_KM_S / (100 * c.h) * chi * chi / T.sqrt(e2(1 + z, c))


def lookback_time(z, c):
    return _over_e(z, c, 1) / (c.h0_si * GYR_S)


def time_between(z, z_form, c):
    """In Gyr, the time that passes from z_form to a lower z."""
    return _over_e(z_form, c, 1, z) / (c.h0_si * GYR_S)


def age_of_universe(z, c):
    """t(z) = (1/H₀) ∫₀^a da′/(a′ E(a′)), over a itself. For dark energy alone 1/(a′E) = Ω_Λ^(-1/2) a′^(q-1) e^((3/2) w_a (1 − a′)) with
    q = 3(1 + w₀ + w_a)/2, which is singular at 0 for a small q: over v = a′^q, da′ a′^(q-1) = dv/q, it is not."""
    a = 1 / (1 + z)
    if c.omega_m == 0 and c.omega_r == 0 and c.omega_k == 0:
        q = Fraction(3, 2) * (1 + c.w0 + c.wa)
        g = I.integrate(lambda v: T.exp(Fraction(3, 2) * c.wa * (1 - T.power(v, 1 / q))), 0, T.power(a, q)) if c.wa != 0 else T.power(a, q)
        return g / q / T.sqrt(c.omega_lambda) / (c.h0_si * GYR_S)
    # Dark energy that has risen a hundred orders stays above matter to a = 10⁻²⁶ and further, and 1/(a′E) goes nearly as 1/a′ till then.
    steep = abs(float(c.w0)) + abs(float(c.wa)) >= 5.0
    splits = [Fraction(1, 10 ** k) for k in range(1, 27 if steep else 7) if 10 ** -k < float(a)]
    splits = sorted([*splits, *(1 / (1 + d) for d in (*_dips(z, 1e9 * (1 + float(z)), c), *_hump(z, 1e26 * (1 + float(z)), c)))], key=float)

    def f(x):
        return 1 / (x * T.sqrt(e2(1 / x, c)))
    return I.integrate(f, 0, a, splits=splits) / (c.h0_si * GYR_S)


# ── the record and the windows ──────────────────────────────────────────────────────────────────────────────────────

def derived(h, omega_m, omega_k, omega_r):
    """from_valid_params's derived fields: H₀ in s⁻¹ = 100h/MPC_KM, ρ_crit = 3H₀²/8πG, Ω_Λ = 1 − Ω_m − Ω_k − Ω_r."""
    h0 = h * 100 / T.Real(MPC_KM)
    return h0, 3 * h0 * h0 / (8 * T.pi() * T.Real(G)), 1 - omega_m - omega_k - omega_r


_TINY = T.Real(Fraction(1, 2 ** 300))
SERIES_BELOW = T.Real("1e-6")


def _tophat_series(x, deriv):
    """Σ (−1)^k 3(2k + 2)/(2k + 3)! x^2k, or its derivative, summed until a term is below 2^-300 of the sum."""
    y, total, k = x * x, T.Real(0), 0
    power = T.Real(1) if not deriv else x            # x^2k, or x^(2k−1) times 2k folded in below
    while True:
        if deriv:
            if k > 0:
                term = 2 * k * (-1) ** k * T.Real(Fraction(3 * (2 * k + 2), factorial(2 * k + 3))) * power
                power = power * y
            else:
                term = T.Real(0)
        else:
            term = (-1) ** k * T.Real(Fraction(3 * (2 * k + 2), factorial(2 * k + 3))) * power
            power = power * y
        total = total + term
        if k > 2 and abs(term) <= _TINY * abs(total):
            return total
        k += 1


def tophat(x):
    """W(x) = 3(sin x − x cos x)/x³. Below |x| = 1e-6 the closed form would cancel some 2·20 of the 256 bits and more below, so the
    series is summed there."""
    if abs(x) < SERIES_BELOW:
        return _tophat_series(x, False)
    return 3 * (T.sin(x) - x * T.cos(x)) / x ** 3


def tophat_deriv(x):
    """W′(x) = 3((x² − 3) sin x + 3x cos x)/x⁴."""
    if abs(x) < SERIES_BELOW:
        return _tophat_series(x, True)
    return 3 * ((x * x - 3) * T.sin(x) + 3 * x * T.cos(x)) / x ** 4


def gaussian(x):
    return T.exp(-x * x / 2)


def integrated_sachs_wolfe(z_min, z_max, c):
    """2[Φ(z_min) − Φ(z_max)], Φ(z) = (1 + z) D(z)/D(0) with growth_factor_w's D, as 1.0.1 documents it. The difference keeps 192
    bits however close the redshifts are: the arithmetic widens by log2((1 + z_max)/(z_max − z_min))."""
    z_min, z_max = T.Real(z_min), T.Real(z_max)
    gap = float(T.log((1 + abs(z_max)) / (z_max - z_min)) / T.log(T.Real(2))) if z_max > z_min else 0.0
    bits = T.PREC + max(0, int(gap) + 64)
    with T.at(bits):
        fields = [T.Real(getattr(c, f)) for f in FIELDS]
        cc = Cosmo(fields)
        a, b = T.Real(z_min), T.Real(z_max)
        phi = lambda z: (1 + z) * growth_factor_w(z, cc)  # noqa: E731
        out = 2 * (phi(a) - phi(b))
    return T.Real(out)
