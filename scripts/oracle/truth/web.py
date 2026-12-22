"""The truths of cosmic_web.rs and morphology.rs (ADR 004): the documented formulas exactly, the voids on the whole σ(R) integrals,
Sersic's b_n as the exact root of P(2n, b) = 1/2 (MPFR), and the stellar mass density as the integral to z = 10 that its documentation
states. Constants are the port's binary64 values.
"""
from fractions import Fraction

import constants as P3

from . import background as TB
from . import halo as TH
from . import integrate as I
from . import real as T

DELTA_V, VOID_EXPANSION, DELTA_C = (P3.value(n) for n in ("DELTA_V", "VOID_EXPANSION", "DELTA_C"))


def void_radius(v):
    return T.cbrt(3 * v / (4 * T.pi()))


def svdw_first_crossing(sigma):
    """Jennings, Li & Hu's Eq. 8, the fit as published: the switch at x = 0.276 and four terms."""
    dv = abs(T.Real(DELTA_V))
    d = dv / (T.Real(DELTA_C) + dv)
    x = d * sigma / dv
    if x <= T.Real("0.276"):
        return T.sqrt(2 / T.pi()) * (dv / sigma) * T.exp(-dv * dv / (2 * sigma * sigma))
    total = T.Real(0)
    for j in range(1, 5):
        jpi = j * T.pi()
        total = total + T.exp(-(jpi * x) ** 2 / 2) * jpi * x * x * T.sin(jpi * d)
    return 2 * total


def void_abundance(r, z, c):
    r_l = r / T.Real(VOID_EXPANSION)
    sigma = TH.sigma(r_l, z, c)
    return svdw_first_crossing(sigma) / (4 * T.pi() * r_l ** 3 / 3) * abs(TH.slope(r_l, c))


def filamentarity(a, b, c):
    e = sorted((a, b, c), key=float)
    return (e[1] - e[2]) / (e[0] - e[2])


def minkowski(nu, s0, s1):
    lam = s1 / (T.sqrt(T.Real(3)) * s0)
    g = T.exp(-nu * nu / 2)
    two_pi = 2 * T.pi()
    return (T.erfc(nu / T.sqrt(T.Real(2))) / 2, lam / (3 * T.pi()) * g, Fraction(2, 3) * lam ** 2 / T.power(two_pi, T.Real("1.5")) * nu * g,
            lam ** 3 / two_pi ** 2 * (nu * nu - 1) * g)


def sersic_b(n):
    """The b with γ(2n, b) = Γ(2n)/2, that is Γ(2n, b) = Γ(2n)/2, by Newton in u = ln b, since b itself is below 1e-140 for n under 0.0011.
    From Ciotti & Bertin's first terms, or P's small-b form."""
    if n > 100000:          # Ciotti & Bertin's (1999) own expansion, to n^-4: the next term is under 1e-29 of b_n
        return (2 * n - T.Real(1) / 3 + 4 / (405 * n) + 46 / (25515 * n * n) + 131 / (1148175 * n ** 3)
                - 2194697 / (30690717750 * n ** 4))
    a = 2 * n
    target = T.gamma(a) / 2
    u = T.log(T.Real(2) * n - T.Real(1) / 3) if n >= T.Real("0.5") else T.log((1 - T.Real("0.5772156649") * a) / 2) / a
    f = lambda u: T.gamma_inc(a, T.exp(u)) - target  # noqa: E731
    df = lambda u: -T.exp(a * u - T.exp(u))  # noqa: E731
    return T.exp(T.newton(f, df, u))


def sersic_profile(r, r_e, n):
    return T.exp(-sersic_b(n) * (T.power(r / r_e, 1 / n) - 1))


def sfr(z):
    opz = 1 + z
    return T.Real("0.015") * T.power(opz, T.Real("2.7")) / (1 + T.power(opz / T.Real("2.9"), T.Real("5.6")))


def stellar_mass_density(z, c):
    """∫_z^10 ψ(z′)/((1 + z′) H₀ E(z′)) dz′, H₀ in yr⁻¹ (the Julian year)."""
    h0_yr = c.h0_si * T.Real("3.15576e7")
    f = lambda x: sfr(x) / ((1 + x) * h0_yr * T.sqrt(TB.e2(1 + x, c)))  # noqa: E731
    return I.integrate(f, z, 10, splits=sorted({1, 2, 4, *TB._dips(z, 10.0, c)}))
