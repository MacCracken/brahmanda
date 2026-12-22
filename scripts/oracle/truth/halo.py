"""The truths of halo.rs (ADR 004): the profiles and relations exactly, the mass functions on the whole σ(R) integrals, and the
cumulative Schechter function as the whole integral, φ* Γ(α + 1, x_min) (R11). Constants are the port's binary64 values.
"""
import math
from fractions import Fraction

import constants as P3

from . import background as TB
from . import power as TP
from . import real as T

M_SUN, MPC_M, KPC_M, G = (P3.value(n) for n in ("M_SUN", "MPC_M", "KPC_M", "G"))
DELTA_C, ST_A, ST_P, ST_BIG_A = (P3.value(n) for n in ("DELTA_C", "ST_A", "ST_P", "ST_BIG_A"))


def nfw_factor(x):
    """ln(1 + x) − x/(1 + x); below x = 1e-3, Σ_{n≥2} yⁿ/n with y = x/(1 + x), summed to 2^-300 of the sum."""
    if x < T.Real("1e-3"):
        y = x / (1 + x)
        total, term, n = T.Real(0), y * y, 2
        while True:
            piece = term / n
            total = total + piece
            if piece <= total * T.Real(Fraction(1, 2 ** 300)):
                return total
            term, n = term * y, n + 1
    return T.log1p(x) - x / (1 + x)


def nfw_density(r, rho_s, r_s):
    x = r / r_s
    return rho_s / (x * (1 + x) ** 2)


def nfw_enclosed_mass(r, rho_s, r_s):
    return 4 * T.pi() * rho_s * r_s ** 3 * nfw_factor(r / r_s)


def nfw_circular_velocity(r, rho_s, r_s):
    return T.sqrt(T.Real(G) * nfw_enclosed_mass(r, rho_s, r_s) * T.Real(M_SUN) / (r * T.Real(KPC_M))) / 1000


def virial_radius(m, c):
    return T.cbrt(3 * m * T.Real(M_SUN) / (4 * T.pi() * 200 * c.rho_crit)) / T.Real(KPC_M)


def concentration(m, c):
    return T.power(T.Real(10), T.Real("0.905") - T.Real("0.101") * T.log10(m * c.h / T.Real(10) ** 12))


def lagrangian_radius(m, c):
    return T.cbrt(3 * m * T.Real(M_SUN) / (4 * T.pi() * c.omega_m * c.rho_crit)) / T.Real(MPC_M) * c.h


def rho_m(c):
    return c.omega_m * c.rho_crit * T.Real(MPC_M) ** 3 / T.Real(M_SUN) / c.h ** 3


def sigma(r, z, c):
    """σ(R, z) = √(A_s σ²_raw(R)) D(z), the whole integrals."""
    return T.sqrt(TP.a_s(c) * TP.sigma2_raw(r, c)) * TB.growth_factor_w(z, c)


def slope(r, c):
    """d ln σ/d ln R = (dσ²/d ln R)/(2σ²)."""
    return TP.dsigma2_dlnr_raw(r, c) / (2 * TP.sigma2_raw(r, c))


def peak_height(m, z, c):
    return T.Real(DELTA_C) / sigma(lagrangian_radius(m, c), z, c)


def _f_ps(nu):
    return T.sqrt(2 / T.pi()) * nu * T.exp(-nu * nu / 2)


def _f_st(nu):
    a_nu2 = T.Real(ST_A) * nu * nu
    return T.Real(ST_BIG_A) * T.sqrt(2 * T.Real(ST_A) / T.pi()) * nu * (1 + T.power(a_nu2, -T.Real(ST_P))) * T.exp(-a_nu2 / 2)


def _f_tinker(z):
    opz = 1 + z
    alpha = T.power(T.Real(10), -T.power(T.Real("0.75") / T.log10(T.Real(200) / 75), T.Real("1.2")))
    big_a = T.Real("0.186") * T.power(opz, T.Real("-0.14"))
    a = T.Real("1.47") * T.power(opz, T.Real("-0.06"))
    b = T.Real("2.57") * T.power(opz, -alpha)

    def f(nu):
        s = T.Real(DELTA_C) / nu
        return big_a * (T.power(s / b, -a) + 1) * T.exp(-T.Real("1.19") / (s * s))
    return f


def mass_function(m, z, c, f):
    """dn/d ln M = (ρ̄_m/M) |d ln σ/d ln M| f(ν), d ln R/d ln M = 1/3."""
    r = lagrangian_radius(m, c)
    nu = T.Real(DELTA_C) / sigma(r, z, c)
    return rho_m(c) / m * abs(slope(r, c) / 3) * f(nu)


def press_schechter(m, z, c):
    return mass_function(m, z, c, _f_ps)


def sheth_tormen(m, z, c):
    return mass_function(m, z, c, _f_st)


def tinker08(m, z, c):
    return mass_function(m, z, c, _f_tinker(z))


def bias_mo_white(m, z, c):
    nu = peak_height(m, z, c)
    return 1 + (nu * nu - 1) / T.Real(DELTA_C)


def bias_sheth_tormen(m, z, c):
    nu = peak_height(m, z, c)
    a_nu2 = T.Real(ST_A) * nu * nu
    dc = T.Real(DELTA_C)
    return 1 + (a_nu2 - 1) / dc + 2 * T.Real(ST_P) / (dc * (1 + T.power(a_nu2, T.Real(ST_P))))


def bias_tinker10(m, z, c):
    nu = peak_height(m, z, c)
    y = T.log10(T.Real(200))
    damp = T.exp(-(4 / y) ** 4)
    big_a = 1 + T.Real("0.24") * y * damp
    a = T.Real("0.44") * y - T.Real("0.88")
    big_c = T.Real("0.019") + T.Real("0.107") * y + T.Real("0.19") * damp
    nu_a = T.power(nu, a)
    return (1 - big_a * nu_a / (nu_a + T.power(T.Real(DELTA_C), a)) + T.Real("0.183") * T.power(nu, T.Real("1.5"))
            + big_c * T.power(nu, T.Real("2.4")))


def schechter_smf(log_m, log_m0, phi_star, alpha):
    """The inputs are taken exactly: log M − log M*₀ and α + 1 in Real arithmetic, never in binary64's."""
    x = T.power(T.Real(10), T.Real(log_m) - log_m0)
    return T.log(T.Real(10)) * phi_star * T.power(x, T.Real(alpha) + 1) * T.exp(-x)


def upper_gamma(a, x):
    """Γ(a, x): MPFR's below x = 30; from 30, where MPFR takes up to half a second, the same integral as
    e^(−x) ∫₀^∞ (x + s)^(a−1) e^(−s) ds, by Gauss-Legendre checked against its halves over s ∈ [0, 1], [1, 2], [2, 4], …"""
    if x < 30:
        return T.gamma_inc(a, x)
    f = lambda s: T.power(x + s, a - 1) * T.exp(-s)  # noqa: E731
    total, lo = TP._gl_adaptive(f, T.Real(0), T.Real(1)), T.Real(1)
    for _ in range(7):
        total = total + TP._gl_adaptive(f, lo, lo * 2)
        lo = lo * 2
    return T.exp(-x) * total                        # past s = 128, e^(−128) of the integral is left: below 2^-180


def schechter_cumulative(log_min, log_m0, phi_star, alpha):
    """φ* Γ(α + 1, x_min): ∫ φ d log M from log M*_min to infinity, since d log M = dx/(x ln 10)."""
    return phi_star * upper_gamma(T.Real(alpha) + 1, T.power(T.Real(10), T.Real(log_min) - log_m0))


_N_HALO = {}


def n_halo(m, z, c, shrink=1):
    """n(>M) = ∫₀^∞ dn/d ln M (M e^t) dt, whole (R24), by 24-point Gauss-Legendre with σ² to 2^-80: panels of 10/`shrink` e-folds of
    the integrand's decay, no wider than 2/`shrink`, until one adds less than 2^-90 of the sum. With `shrink` 2 the value moves by
    less than 2e-30 of itself (four halos, to z = 12). For an M moved by half an ulp, the first order from the M it was: −(dn/d ln M) δ ln M."""
    at = T.Real(float(m))
    key = (float(m), float(z), shrink, tuple(float(getattr(c, f)) for f in TB.FIELDS))
    with TP.loose():
        if key not in _N_HALO:
            total, t = T.Real(0), T.Real(0)
            while True:
                here = at * T.exp(t)
                r = lagrangian_radius(here, c)
                rate = 1 + abs(slope(r, c)) / 3 * (peak_height(here, z, c) ** 2 - 1)
                width = T.Real(min(2.0, 10.0 / float(rate))) / shrink
                piece = TP._gl(lambda s: press_schechter(at * T.exp(s), z, c), t, t + width)
                total, t = total + piece, t + width
                if piece < total * T.Real(Fraction(1, 2 ** 90)):
                    break
            _N_HALO[key] = total
        moved = m - at
        return _N_HALO[key] if moved == 0 else _N_HALO[key] - press_schechter(at, z, c) * moved / at


def sham_stellar_mass(m_halo, z, log_m0, phi_star, alpha, c):
    """The log M* whose Schechter abundance n(>M*) equals the halos' above M_h: Newton on the exact n, from a bisection start."""
    target = n_halo(m_halo, z, c)
    lo, hi = T.Real(6), log_m0 + 3
    g = lambda lm: schechter_cumulative(lm, log_m0, phi_star, alpha) - target  # noqa: E731
    x = T.bisect(g, lo, hi, steps=40)
    dg = lambda lm: -schechter_smf(lm, log_m0, phi_star, alpha)  # noqa: E731
    return T.newton(g, dg, x)


def ok_float(x):
    return isinstance(x, float) and math.isfinite(x)
