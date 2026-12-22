"""halo.rs in binary64 (ADR 004): 1.0.1's formulas in its operation order, on P3's constants, but for the repairs P4 settled:
- R1: the NFW mass factor ln(1 + x) − x/(1 + x) as Σ_{n≥2} yⁿ/n, y = x/(1 + x), below x = NFW_SERIES_BELOW; there the mass takes
  its scale in before the series' last factor y, and the circular velocity takes that y after its division, so that no product
  underflows where the result does not (4d);
- R11: schechter_cumulative is the whole integral, φ* ∫ x^α e^(−x) dx from x_min, by hisab's rule over u = ln x;
- R18: Sheth & Tormen's A is the normalisation P3 computed;
- SHAM's halo abundance is the whole n(>M), by a march of hisab's rule over t = ln(M′/M) (R24, M4).
`old=True` keeps 1.0.1's forms where the port's differ. A division by a computed value is N.div, binary64's infinity or NaN where
Python's `/` raises.
"""
import math

import constants as P3

from . import num as N
from . import power as MP
from .quad import gauss_legendre

PI, LN_10 = math.pi, N.ln(10.0)
M_SUN, MPC_M, KPC_M, G = (P3.value(n) for n in ("M_SUN", "MPC_M", "KPC_M", "G"))
DELTA_C, ST_A, ST_P, ST_BIG_A = (P3.value(n) for n in ("DELTA_C", "ST_A", "ST_P", "ST_BIG_A"))
ST_BIG_A_101 = 0.3222
TINKER_DELTA, LOG_M_HALO_MAX = 200.0, 16.0

NFW_SERIES_BELOW = 0.5          # R1 (P4)
NFW_TERMS = 34                  # y < 1/3 there: (1/3)^34/36 < 2^-55
SCHECHTER_WIDTH = 0.75          # R11: the widest panel over ln x (P4)
SCHECHTER_FOLDS = 8.0           # R33: and the most e-folds the integrand may change by over one
SCHECHTER_NONE = 800.0          # past the peak, an integrand e^(−800) and less is a count of 0
SCHECHTER_FULL = 712.0          # and a peak of e^712 one past an f64
SCHECHTER_PANELS = 4096
SCHECHTER_LEAST = 2.0 ** -1000  # the least M*/M*₀ the march starts from: e^t overflows short of the peak below some 1e-307
SCHECHTER_START = 64.0          # e-folds below the peak, before it, where the march starts at the earliest
SHAM_FOLDS = 10.0               # R24: a panel of n(>M)'s march is this many e-folds of the mass function's own decay, (M4,
SHAM_CAP = 2.0                  # and no wider than this in ln M                       scripts/probes/m4_sham.py)

_NFW_C = [P3.M.round_exact(P3.Q(1, n)) for n in range(2, 2 + NFW_TERMS)]


def mean_matter_density_h2(c):
    rho_m_kg_m3 = c.omega_m * c.rho_crit
    rho_m_msun_mpc3 = rho_m_kg_m3 * (MPC_M * MPC_M * MPC_M) / M_SUN
    return N.div(rho_m_msun_mpc3, c.h * c.h * c.h)


def _positive3(r, rho_s, r_s, context):
    for v in (r, rho_s, r_s):
        N.require_finite(v, context)
    if r <= 0.0 or rho_s <= 0.0 or r_s <= 0.0:
        raise N.invalid_structure(f"{context}: r, rho_s, r_s must be positive")


def nfw_density(r, rho_s, r_s):
    _positive3(r, rho_s, r_s, "nfw_density")
    x = r / r_s
    return N.ensure_finite(N.div(rho_s, x * (1.0 + x) * (1.0 + x)), "nfw_density")


def nfw_series(x):
    """R1's series below NFW_SERIES_BELOW, where ln(1 + x) and x/(1 + x) cancel (1.8e-13 at x = 0.01, 14 % at 4e-8):
    Σ_{n≥2} yⁿ/n with y = x/(1 + x), by Horner's rule on the rounded 1/n. It is (y Σ yⁿ⁻²/n) · y, given as its two factors."""
    y = x / (1.0 + x)
    acc = _NFW_C[-1]
    for coef in reversed(_NFW_C[:-1]):
        acc = acc * y + coef
    return acc * y, y


def nfw_factor(x):
    """ln(1 + x) − x/(1 + x): R1's series below NFW_SERIES_BELOW; above, ln_1p(x) spares the rounding of 1 + x."""
    if x < NFW_SERIES_BELOW:
        head, y = nfw_series(x)
        return head * y
    return N.ln_1p(x) - x / (1.0 + x)


def nfw_enclosed_mass(r, rho_s, r_s, old=False):
    _positive3(r, rho_s, r_s, "nfw_enclosed_mass")
    x = r / r_s
    if old:
        return N.ensure_finite(4.0 * PI * rho_s * r_s * r_s * r_s * (N.ln(1.0 + x) - x / (1.0 + x)), "nfw_enclosed_mass")
    scale = 4.0 * PI * rho_s * r_s * r_s * r_s
    if x < NFW_SERIES_BELOW:
        head, y = nfw_series(x)
        return N.ensure_finite(scale * head * y, "nfw_enclosed_mass")     # y² alone is subnormal from x ≈ 1e-154
    return N.ensure_finite(scale * (N.ln_1p(x) - x / (1.0 + x)), "nfw_enclosed_mass")


def nfw_circular_velocity(r_kpc, rho_s, r_s_kpc, old=False):
    m = nfw_enclosed_mass(r_kpc, rho_s, r_s_kpc, old)        # its checks and errors, as 1.0.1
    r_m = r_kpc * KPC_M
    x = r_kpc / r_s_kpc
    if old or x >= NFW_SERIES_BELOW:
        v_ms = N.sqrt(N.div(G * (m * M_SUN), r_m))
    else:                                                   # the mass underflows from x ≈ 1e-160, the speed only near 1e-320
        head, y = nfw_series(x)
        v_ms = N.sqrt(G * (4.0 * PI * rho_s * r_s_kpc * r_s_kpc * r_s_kpc * head * M_SUN) / r_m * y)
    return N.ensure_finite(v_ms / 1e3, "nfw_circular_velocity")


def virial_radius(m, c):
    N.require_finite(m, "virial_radius")
    if m <= 0.0:
        raise N.invalid_structure("virial_radius: mass must be positive")
    delta = 200.0
    m_kg = m * M_SUN
    r_m = N.cbrt(N.div(3.0 * m_kg, 4.0 * PI * delta * c.rho_crit))
    return N.ensure_finite(r_m / KPC_M, "virial_radius")


def concentration_dutton_maccio(m, c):
    N.require_finite(m, "concentration_dutton_maccio")
    if m <= 0.0:
        raise N.invalid_structure("concentration_dutton_maccio: mass must be positive")
    log_m = N.log10(N.div(m, N.div(1e12, c.h)))
    log_c = 0.905 - 0.101 * log_m
    return N.ensure_finite(N.powf(10.0, log_c), "concentration_dutton_maccio")


def halo_properties(m, c):
    """HaloProperties::from_mass: (M, R_vir, r_s, c)."""
    N.require_finite(m, "HaloProperties::from_mass")
    r_vir = virial_radius(m, c)
    conc = concentration_dutton_maccio(m, c)
    return m, r_vir, N.ensure_finite(N.div(r_vir, conc), "HaloProperties::from_mass"), conc


def lagrangian_radius(m, c):
    N.require_finite(m, "lagrangian_radius")
    if m <= 0.0:
        raise N.invalid_structure("lagrangian_radius: mass must be positive")
    if c.omega_m == 0.0:
        raise N.invalid_structure("lagrangian_radius: omega_m must be positive")
    m_kg = m * M_SUN
    rho_m = c.omega_m * c.rho_crit
    r_m = N.cbrt(N.div(3.0 * m_kg, 4.0 * PI * rho_m))
    return N.ensure_finite(r_m / MPC_M * c.h, "lagrangian_radius")


def peak_height(m, z, c, old=False):
    r = lagrangian_radius(m, c)
    sigma = MP.sigma_r(r, z, c, old)
    return N.ensure_finite(N.div(DELTA_C, sigma), "peak_height")


def mass_function(m, z, c, f_nu, old=False):
    r = lagrangian_radius(m, c)
    sigma, dlns_dlnr = MP.sigma_and_log_slope(r, z, c, old)
    nu = N.div(DELTA_C, sigma)
    dlns_dlnm = dlns_dlnr / 3.0
    rho_m = mean_matter_density_h2(c)
    return N.ensure_finite(rho_m / m * abs(dlns_dlnm) * f_nu(nu), "mass_function")


def _mass_ok(m, z, context):
    N.require_finite(m, context)
    N.require_finite(z, context)
    if m <= 0.0:
        raise N.invalid_structure(f"{context}: mass must be positive")


def press_schechter_dndlnm(m, z, c, old=False):
    _mass_ok(m, z, "press_schechter_dndlnm")
    return mass_function(m, z, c, lambda nu: N.sqrt(2.0 / PI) * nu * N.exp(-nu * nu / 2.0), old)


def bias_mo_white(m, z, c, old=False):
    nu = peak_height(m, z, c, old)
    return N.ensure_finite(1.0 + (nu * nu - 1.0) / DELTA_C, "bias_mo_white")


def sheth_tormen_dndlnm(m, z, c, old=False):
    _mass_ok(m, z, "sheth_tormen_dndlnm")
    big_a = ST_BIG_A_101 if old else ST_BIG_A

    def f(nu):
        a_nu2 = ST_A * nu * nu
        return big_a * N.sqrt(2.0 * ST_A / PI) * nu * (1.0 + N.powf(a_nu2, -ST_P)) * N.exp(-a_nu2 / 2.0)
    return mass_function(m, z, c, f, old)


def bias_sheth_tormen(m, z, c, old=False):
    nu = peak_height(m, z, c, old)
    a_nu2 = ST_A * nu * nu
    b = 1.0 + (a_nu2 - 1.0) / DELTA_C + N.div(2.0 * ST_P, DELTA_C * (1.0 + N.powf(a_nu2, ST_P)))
    return N.ensure_finite(b, "bias_sheth_tormen")


def tinker08_alpha(delta):
    return N.powf(10.0, -N.powf(N.div(0.75, N.log10(delta / 75.0)), 1.2))


def tinker08_dndlnm(m, z, c, old=False):
    _mass_ok(m, z, "tinker08_dndlnm")
    a0, a_a, a_b, a_c = 0.186, 1.47, 2.57, 1.19
    big_a = a0 * N.powf(1.0 + z, -0.14)
    a = a_a * N.powf(1.0 + z, -0.06)
    b = a_b * N.powf(1.0 + z, -tinker08_alpha(TINKER_DELTA))
    cc = a_c

    def f(nu):
        sigma = N.div(DELTA_C, nu)
        return big_a * (N.powf(N.div(sigma, b), -a) + 1.0) * N.exp(N.div(-cc, sigma * sigma))
    return mass_function(m, z, c, f, old)


def tinker10_bias_nu(nu, delta):
    y = N.log10(delta)
    damp = N.exp(-N.powi(N.div(4.0, y), 4))
    big_a = 1.0 + 0.24 * y * damp
    a = 0.44 * y - 0.88
    big_b, b = 0.183, 1.5
    big_c = 0.019 + 0.107 * y + 0.19 * damp
    cc = 2.4
    nu_a = N.powf(nu, a)
    return 1.0 - N.div(big_a * nu_a, nu_a + N.powf(DELTA_C, a)) + big_b * N.powf(nu, b) + big_c * N.powf(nu, cc)


def bias_tinker10(m, z, c, old=False):
    nu = peak_height(m, z, c, old)
    return N.ensure_finite(tinker10_bias_nu(nu, TINKER_DELTA), "bias_tinker10")


def mass_accretion_wechsler(m0, z, alpha):
    for v in (m0, z, alpha):
        N.require_finite(v, "mass_accretion_wechsler")
    if m0 <= 0.0:
        raise N.invalid_structure("mass_accretion_wechsler: mass must be positive")
    if z <= -1.0:
        raise N.invalid_structure("mass_accretion_wechsler: z must be > -1")
    if alpha <= 0.0:
        raise N.invalid_structure("mass_accretion_wechsler: alpha must be positive")
    return N.ensure_finite(m0 * N.exp(-alpha * z), "mass_accretion_wechsler")


def accretion_rate_from_concentration(conc):
    N.require_finite(conc, "accretion_rate_from_concentration")
    if conc <= 0.0:
        raise N.invalid_structure("accretion_rate_from_concentration: c must be positive")
    return N.ensure_finite(2.0 * 4.1 / conc, "accretion_rate_from_concentration")


def mass_accretion_mcbride(m0, z, beta, gamma):
    for v in (m0, z, beta, gamma):
        N.require_finite(v, "mass_accretion_mcbride")
    if m0 <= 0.0:
        raise N.invalid_structure("mass_accretion_mcbride: mass must be positive")
    if z <= -1.0:
        raise N.invalid_structure("mass_accretion_mcbride: z must be > -1")
    if gamma < 0.0:
        raise N.invalid_structure("mass_accretion_mcbride: gamma must be non-negative")
    return N.ensure_finite(m0 * N.powf(1.0 + z, beta) * N.exp(-gamma * z), "mass_accretion_mcbride")


def schechter_smf(log_m, log_m0, phi_star, alpha, old=False):
    """φ = ln 10 φ* x^(α+1) e^(−x), its root squared: apart, as in 1.0.1, one factor leaves an f64 where φ does not (R33)."""
    for v in (log_m, log_m0, phi_star, alpha):
        N.require_finite(v, "schechter_smf")
    if phi_star <= 0.0:
        raise N.invalid_structure("schechter_smf: phi_star must be positive")
    dex = log_m - log_m0
    x = N.powf(10.0, dex)
    if old:
        return N.ensure_finite(LN_10 * phi_star * N.powf(x, alpha + 1.0) * N.exp(-x), "schechter_smf")
    half = N.exp(0.5 * ((alpha + 1.0) * dex * LN_10 - x))
    return N.ensure_finite(LN_10 * phi_star * half * half, "schechter_smf")


def schechter_cumulative(log_min, log_m0, phi_star, alpha, old=False):
    """n(>M*) = ∫ φ d log M from log M*_min up. R11: the whole integral, φ* ∫_x_min^∞ x^α e^(−x) dx, as φ* ∫ x^(α+1) e^(−x) dt over
    x = r e^t, where the integrand has no singularity, by hisab's rule in panels that march up from x_min. r is the greater of x_min and the
    integrand's peak, α + 1, and the integrand is taken over its value there, whose root is multiplied in twice at the end: so no factor
    leaves an f64 alone, and no exponent is large where the integral is. Each panel is as wide as leaves the integrand's logarithm, whose
    slope is α + 1 − x, a change of SCHECHTER_FOLDS at most, and no wider than SCHECHTER_WIDTH; they end, past the peak, at one that adds
    nothing (R33). Short of the peak they start SCHECHTER_START e-folds below it at the earliest: the integral there is less than e^(−64)
    of the whole. 1.0.1 used 200 Simpson panels over log M up to log M*₀ + 4: 7 % off at log M* = 13."""
    N.require_finite(log_min, "schechter_cumulative")
    N.require_finite(log_m0, "schechter_cumulative")
    if old:
        from .background import simpson
        log_max = log_m0 + 4.0
        if log_min >= log_max:
            return 0.0
        n = simpson(lambda lm: schechter_smf(lm, log_m0, phi_star, alpha, True), log_min, log_max, 200)
        return N.ensure_finite(n, "schechter_cumulative")
    N.require_finite(phi_star, "schechter_cumulative")
    N.require_finite(alpha, "schechter_cumulative")
    if phi_star <= 0.0:
        raise N.invalid_structure("schechter_cumulative: phi_star must be positive")
    dex = log_min - log_m0
    x_min = N.powf(10.0, dex)
    top = alpha + 1.0
    ln_x = dex * LN_10
    if x_min >= top:
        t, ref, ln_ref_value = 0.0, x_min, top * ln_x - x_min
        if ln_ref_value < -SCHECHTER_NONE:
            return 0.0
    else:
        ln_top = N.ln(top)
        t, ref, ln_ref_value = N.max_(ln_x - ln_top, -1.0 - SCHECHTER_START / top), top, top * (ln_top - 1.0)
        if ln_ref_value > SCHECHTER_FULL:
            raise N.computation("schechter_cumulative", "the count is past an f64")
    if ref * N.exp(t) < SCHECHTER_LEAST:
        raise N.computation("schechter_cumulative", "M*/M*₀ is too small to integrate from")
    half = N.exp(0.5 * ln_ref_value)

    def f(t):
        return N.exp(top * t - ref * N.exp_m1(t))
    total = 0.0
    for _ in range(SCHECHTER_PANELS):
        x = ref * N.exp(t)
        w = SCHECHTER_WIDTH
        while w > 0.0 and w * (abs(top - x) + x * w) > SCHECHTER_FOLDS:
            w *= 0.5
        new = total + gauss_legendre(f, t, t + w, 1)
        if (new == total and x >= top) or not math.isfinite(new):
            return N.ensure_finite(phi_star * half * new * half, "schechter_cumulative")
        total, t = new, t + w
    return N.ensure_finite(N.NAN, "schechter_cumulative")


def n_halo_101(log_m_h, z, c):
    """1.0.1's halo abundance: 100 Simpson panels over log₁₀ M, cut at 10¹⁶ M☉."""
    from .background import simpson
    return simpson(lambda log_m: press_schechter_dndlnm(N.powf(10.0, log_m), z, c, True) * LN_10, log_m_h, LOG_M_HALO_MAX, 100)


def halo_decay(m, z, c):
    """The rate at which Press & Schechter's dn/d ln M falls with ln M, but for the slope's own change: 1 + (|d ln σ/d ln R|/3)(ν² − 1)."""
    sigma, slope = MP.sigma_and_log_slope(lagrangian_radius(m, c), z, c)
    nu = N.div(DELTA_C, sigma)
    return 1.0 + abs(slope) / 3.0 * (nu * nu - 1.0)


def halo_abundance(m, z, c):
    """R24: n(>M) = ∫₀^∞ dn/d ln M (M e^t) dt, the whole integral. The mass function falls faster and faster, so the panels march up from
    t = 0, each SHAM_FOLDS e-folds of its decay where the panel starts and no wider than SHAM_CAP, until one no longer changes the
    sum. In t, not log₁₀ M, a node's rounding is of a number near 0, and M itself is exact. A rate that is not finite is left to the
    mass function to refuse."""
    def f(t):
        return press_schechter_dndlnm(m * N.exp(t), z, c)
    total = t = 0.0
    while True:
        rate = halo_decay(m * N.exp(t), z, c)
        width = N.div(SHAM_FOLDS, rate) if math.isfinite(rate) and rate * SHAM_CAP > SHAM_FOLDS else SHAM_CAP
        new = total + gauss_legendre(f, t, t + width, 1)
        if new == total:
            return new
        total, t = new, t + width


def sham_stellar_mass(m_halo, z, log_m0, phi_star, alpha, c, old=False):
    for v in (m_halo, z, log_m0, phi_star, alpha):
        N.require_finite(v, "sham_stellar_mass")
    if m_halo <= 0.0:
        raise N.invalid_structure("sham_stellar_mass: halo mass must be positive")
    log_m_h = N.log10(m_halo)
    if log_m_h >= LOG_M_HALO_MAX:
        raise N.invalid_structure("sham_stellar_mass: halo mass must be below 1e16 M_sun")
    n_halo = n_halo_101(log_m_h, z, c) if old else halo_abundance(m_halo, z, c)
    if n_halo <= 0.0:
        raise N.computation("sham_stellar_mass", "cumulative halo density is not positive")
    lo, hi = 6.0, log_m0 + 3.0
    if schechter_cumulative(lo, log_m0, phi_star, alpha, old) < n_halo:
        raise N.computation("sham_stellar_mass", "halo abundance exceeds n_gal(>10^6 M_sun); outside the search range")
    if not old and schechter_cumulative(hi, log_m0, phi_star, alpha) > n_halo:       # ADR 003 row 65
        raise N.computation("sham_stellar_mass", "halo abundance is below n_gal(>10^3 M*_0); outside the search range")
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        if schechter_cumulative(mid, log_m0, phi_star, alpha, old) > n_halo:
            lo = mid
        else:
            hi = mid
    return N.ensure_finite(0.5 * (lo + hi), "sham_stellar_mass")
