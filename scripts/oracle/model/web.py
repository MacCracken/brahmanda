"""cosmic_web.rs and morphology.rs in binary64 (ADR 004): 1.0.1's formulas in its operation order, on P3's constants, but for the
repairs P4 settled:
- R19: δ_v is the EdS shell crossing P3 derived;
- R13, R14: Sersic's b_n to the last place for every n, from generated polynomials (sersic_fit.py, M5);
- R10, R25: the stellar mass density by the distances' march, in panels no wider than SMD_CAP.
`old=True` keeps 1.0.1's forms. A division by a computed value is N.div, binary64's infinity or NaN where Python's `/` raises.
"""
import math

import constants as P3
import mpfr_ref as M
import sersic_fit as SF

from . import background as MB
from . import cosmology as MC
from . import num as N
from . import power as MP
from .quad import gauss_legendre

PI, SQRT_2 = math.pi, 1.4142135623730951
DELTA_V, DELTA_V_101, VOID_EXPANSION, DELTA_C = P3.value("DELTA_V"), -2.717, P3.value("VOID_EXPANSION"), P3.value("DELTA_C")
SMD_CAP = 0.2                   # R10: the density's widest panel: ψ(z) has zeros of its denominator 0.56 off the axis (M5)


# ── cosmic_web.rs ───────────────────────────────────────────────────────────────────────────────────────────────────

def void_radius_mpc(v):
    N.require_finite(v, "void_radius_mpc")
    if v <= 0.0:
        raise N.invalid_structure("void_radius_mpc: volume must be positive")
    return N.ensure_finite(N.cbrt(3.0 * v / (4.0 * PI)), "void_radius_mpc")


def density_contrast(rho, rho_mean):
    N.require_finite(rho, "density_contrast")
    N.require_finite(rho_mean, "density_contrast")
    if rho_mean <= 0.0:
        raise N.invalid_structure("density_contrast: mean density must be positive")
    return N.ensure_finite((rho - rho_mean) / rho_mean, "density_contrast")


def two_point_correlation_power_law(r, r0, gamma):
    for v in (r, r0, gamma):
        N.require_finite(v, "two_point_correlation")
    if r <= 0.0 or r0 <= 0.0:
        raise N.invalid_structure("two_point_correlation: distances must be positive")
    return N.ensure_finite(N.powf(r0 / r, gamma), "two_point_correlation")


def void_density_profile_hsw(r, r_v, delta_c, alpha, beta, r_s):
    for v in (r, r_v, delta_c, alpha, beta, r_s):
        N.require_finite(v, "void_density_profile_hsw")
    if r < 0.0:
        raise N.invalid_structure("void_density_profile_hsw: radius must be non-negative")
    if r_v <= 0.0 or r_s <= 0.0:
        raise N.invalid_structure("void_density_profile_hsw: r_v and r_s must be positive")
    if alpha <= 0.0 or beta <= 0.0:
        raise N.invalid_structure("void_density_profile_hsw: alpha and beta must be positive")
    x_s, x_v = r / r_s, r / r_v
    return N.ensure_finite(delta_c * (1.0 - N.powf(x_s, alpha)) / (1.0 + N.powf(x_v, beta)), "void_density_profile_hsw")


def svdw_first_crossing(sigma, delta_v=DELTA_V):
    dv = abs(delta_v)
    d = dv / (DELTA_C + dv)
    x = d * sigma / dv
    if x <= 0.276:
        return N.sqrt(2.0 / PI) * N.div(dv, sigma) * N.exp(N.div(-dv * dv, 2.0 * sigma * sigma))
    total = 0.0
    for j in range(1, 5):
        jpi = float(j) * PI
        total += N.exp(-N.powi(jpi * x, 2) / 2.0) * jpi * x * x * N.sin(jpi * d)
    return 2.0 * total


def void_abundance_svdw(r, z, c, old=False):
    N.require_finite(r, "void_abundance_svdw")
    N.require_finite(z, "void_abundance_svdw")
    if r <= 0.0:
        raise N.invalid_structure("void_abundance_svdw: radius must be positive")
    r_l = r / VOID_EXPANSION
    sigma, slope = MP.sigma_and_log_slope(r_l, z, c, old)
    volume = 4.0 / 3.0 * PI * r_l * r_l * r_l
    f = svdw_first_crossing(sigma, DELTA_V_101 if old else DELTA_V)
    return N.ensure_finite(N.div(f, volume) * abs(slope), "void_abundance_svdw")


def _total(x):
    """Rust's total_cmp as a key, for numbers that are finite: −0 comes before 0."""
    return x, math.copysign(1.0, x)


WEB_ENVIRONMENT = ("Node", "Filament", "Sheet", "Void")
HESSIAN_MORPHOLOGY = ("Blob", "Filament", "Wall", "Background")


def classify_web_environment(ev, threshold):
    for v in (*ev, threshold):
        N.require_finite(v, "classify_web_environment")
    return 3 - sum(v > threshold for v in ev)


def classify_hessian_morphology(ev, ridge_threshold):
    N.require_all_finite(ev, "classify_hessian_morphology")
    N.require_finite(ridge_threshold, "classify_hessian_morphology")
    if ridge_threshold <= 0.0 or ridge_threshold >= 1.0:
        raise N.invalid_structure("classify_hessian_morphology: ridge_threshold must be in (0, 1)")
    e = sorted(ev, key=lambda x: _total(abs(x)), reverse=True)
    lam_max = abs(e[0])
    if lam_max == 0.0:                       # 1.0.1 took anything under 1e-30 for 0: every field in SI units (R31)
        return 3
    n = 1 + sum(abs(v) / lam_max > ridge_threshold for v in e[1:])
    return 3 - n if all(v < 0.0 for v in e[:n]) else 3


def filamentarity(ev):
    N.require_all_finite(ev, "filamentarity")
    e = sorted(ev, key=_total)
    denom = e[0] - e[2]
    if not math.isfinite(denom):
        e = [0.5 * v for v in e]
        denom = e[0] - e[2]
    if denom == 0.0:                         # 1.0.1: anything under 1e-30 (R31)
        return 0.0
    return N.ensure_finite((e[1] - e[2]) / denom, "filamentarity")


def minkowski_functionals(nu, sigma0, sigma1):
    for v in (nu, sigma0, sigma1):
        N.require_finite(v, "minkowski_functionals")
    if sigma0 <= 0.0 or sigma1 <= 0.0:
        raise N.invalid_structure("minkowski_functionals: sigma0 and sigma1 must be positive")
    lam = sigma1 / (math.sqrt(3.0) * sigma0)
    gauss = N.exp(-nu * nu / 2.0)
    two_pi = 2.0 * PI
    v0 = 0.5 * M.erfc(nu / SQRT_2)
    v1 = lam / (3.0 * PI) * gauss
    v2 = 2.0 / 3.0 * lam * lam / (two_pi * N.sqrt(two_pi)) * nu * gauss
    v3 = N.powi(lam, 3) / (two_pi * two_pi) * (nu * nu - 1.0) * gauss
    return tuple(N.ensure_finite(v, f"minkowski_functionals:V{k}") for k, v in enumerate((v0, v1, v2, v3)))


# ── morphology.rs ───────────────────────────────────────────────────────────────────────────────────────────────────

def sersic_b(n):
    """R13, R14: b_n with P(2n, b) = 1/2, from the polynomials of sersic_fit.py in what is left over Ciotti & Bertin's a − 1/3, for
    a = 2n ≥ 1, or over −ln 2/a in ln b, below. (P4 solved for it by Newton on the incomplete gamma; M5 found this as accurate, at a
    hundredth of the cost, and with no function whose bits only its own code can give.)"""
    a = 2.0 * n
    if a >= 1.0:
        s = 1.0 / a
        piece, x = (0, 4.0 * s - 1.0) if s < 0.5 else (1, 4.0 * s - 3.0)
        return a - 1.0 / 3.0 + _sersic_poly(piece, x) * s
    return N.exp(N.div(-N.LN_2, a) + _sersic_h(a))


def _sersic_h(a):
    """ln b_n + ln 2/a for a = 2n below 1."""
    piece, scale = 2, 4.0
    while piece < SERSIC_LAST and a * scale < 2.0:
        piece, scale = piece + 1, scale * 2.0
    x = a * scale - 3.0 if piece < SERSIC_LAST else a * SERSIC_SMALL - 1.0
    return _sersic_poly(piece, x)


SERSIC_LAST = len(SF.SCALES) - 1        # the last piece, [0, 2^-6], and its scale
SERSIC_SMALL = float(SF.SCALES[-1])
SERSIC_TINY = 2.0 ** -10                # R30: the n below which the profile takes b_n's logarithm: b_n itself is under 1e-150


def _sersic_poly(piece, x):
    c = SF.table()
    return MC._horner(c[SF.TERMS * piece:SF.TERMS * (piece + 1)], x)


def sersic_b_101(n):
    if n >= 1.0:
        return 2.0 * n - 1.0 / 3.0 + 4.0 / (405.0 * n) + 46.0 / (25515.0 * n * n)
    a = 2.0 * n
    ln_g = _ln_gamma_1_to_3(a + 1.0)
    ln_half = -N.LN_2
    u = (ln_half + ln_g) / a
    for _ in range(60):
        x = N.exp(u)
        term, total, k = 1.0, 1.0, 1.0
        while term > 1e-17 * total:
            term *= x / (a + k)
            total += term
            k += 1.0
        f = a * u - x - ln_g + N.ln(total) - ln_half
        du = -f * total / a
        u += du
        if abs(du) < 1e-14:
            break
    return N.exp(u)


_LANCZOS = (0.9999999999998099, 676.5203681218851, -1259.1392167224028, 771.3234287776531, -176.6150291621406, 12.507343278686905,
            -0.13857109526572012, 9.984369578019572e-6, 1.5056327351493116e-7)


def _ln_gamma_1_to_3(x):
    """1.0.1's Lanczos ln Γ (g = 7, n = 9), for the old b_n only."""
    xm1 = x - 1.0
    a = _LANCZOS[0]
    t = xm1 + 7.0 + 0.5
    for i, p in enumerate(_LANCZOS[1:], 1):
        a += p / (xm1 + float(i))
    return 0.5 * N.ln(2.0 * PI) + (xm1 + 0.5) * N.ln(t) - t + N.ln(a)


def sersic_profile(r, r_e, n, old=False):
    for v in (r, r_e, n):
        N.require_finite(v, "sersic_profile")
    if r_e <= 0.0 or n <= 0.0:
        raise N.invalid_galaxy("sersic_profile: r_e and n must be positive")
    if r < 0.0:
        raise N.invalid_galaxy("sersic_profile: r must be non-negative")
    if old:
        ratio = N.powf(N.div(r, r_e), N.div(1.0, n))
        return N.ensure_finite(N.exp(-sersic_b_101(n) * (ratio - 1.0)), "sersic_profile")
    lg = N.ln(N.div(r, r_e))
    if n < SERSIC_TINY:                      # R30: b_n alone is 0 for n under 0.00047, and (r/R_e)^(1/n) infinite
        return N.ensure_finite(N.exp(-N.exp(N.div(lg - 0.5 * N.LN_2, n) + _sersic_h(2.0 * n))), "sersic_profile")
    return N.ensure_finite(N.exp(-sersic_b(n) * N.exp_m1(N.div(lg, n))), "sersic_profile")          # R30: (r/R_e)^(1/n) − 1 cancels


def faber_jackson_ratio(sigma, sigma_ref):
    N.require_finite(sigma, "faber_jackson_ratio")
    N.require_finite(sigma_ref, "faber_jackson_ratio")
    if sigma <= 0.0 or sigma_ref <= 0.0:
        raise N.invalid_galaxy("faber_jackson_ratio: dispersions must be positive")
    return N.ensure_finite(N.powi(sigma / sigma_ref, 4), "faber_jackson_ratio")


def tully_fisher_ratio(v_rot, v_ref, alpha):
    for v in (v_rot, v_ref, alpha):
        N.require_finite(v, "tully_fisher_ratio")
    if v_rot <= 0.0 or v_ref <= 0.0:
        raise N.invalid_galaxy("tully_fisher_ratio: velocities must be positive")
    return N.ensure_finite(N.powf(v_rot / v_ref, alpha), "tully_fisher_ratio")


def mass_metallicity_tremonti(x):
    N.require_finite(x, "mass_metallicity_tremonti")
    return N.ensure_finite(-1.492 + 1.847 * x - 0.08026 * x * x, "mass_metallicity_tremonti")


def mass_metallicity_z(log_m, z):
    N.require_finite(z, "mass_metallicity_z")
    if z < 0.0:
        raise N.invalid_galaxy("mass_metallicity_z: z must be non-negative")
    mzr_0 = mass_metallicity_tremonti(log_m)
    return N.ensure_finite(mzr_0 - 0.3 * z, "mass_metallicity_z")


SFR_FAR = 2.0 ** 10                     # R32: x^5.6 is 2^56 there


def sfr_density_madau_dickinson(z):
    N.require_finite(z, "sfr_density_madau_dickinson")
    if z < 0.0:
        raise N.invalid_galaxy("sfr_density_madau_dickinson: z must be non-negative")
    opz = 1.0 + z
    x = opz / 2.9
    if x > SFR_FAR:                          # R32: there the 1 is lost, and further on the powers overflow. x^(2.7 − 5.6) is x^−2.9, in two
        far = 0.015 * N.powf(2.9, 2.7) * N.powf(x, -2.875) * N.powf(x, -0.025)          # parts, whose first exponent is exact
        return N.ensure_finite(far, "sfr_density_madau_dickinson")
    return N.ensure_finite(0.015 * N.powf(opz, 2.7) / (1.0 + N.powf(opz / 2.9, 5.6)), "sfr_density_madau_dickinson")


def stellar_mass_density(z, c, old=False):
    N.require_finite(z, "stellar_mass_density")
    if z < 0.0:
        raise N.invalid_galaxy("stellar_mass_density: z must be non-negative")
    z_max = 10.0
    if z >= z_max:
        return 0.0
    h0_per_yr = c.h0_si * 3.15576e7

    if old:
        def f(zz):
            return sfr_density_madau_dickinson(zz) / ((1.0 + zz) * h0_per_yr * MB.hubble_parameter_ratio(zz, c))
        return N.ensure_finite(MB.simpson(f, z, z_max, 200), "stellar_mass_density")

    def g(u):                   # dz′/(1 + z′) = du; from z itself, so that neither end is a difference of close numbers
        zz = z + (1.0 + z) * N.exp_m1(u)
        sfr = sfr_density_madau_dickinson(zz)
        e = MB.hubble_parameter_ratio(zz, c)
        return N.div(sfr, h0_per_yr * e)
    MB.hubble_parameter_ratio(z_max, c)                      # a universe that never was at z_max is refused
    if not MB.ever(z, c):
        raise N.computation("stellar_mass_density", "the universe is never at this redshift")
    return N.ensure_finite(MB.march(g, 1.0 / (1.0 + z), c, N.ln_1p((z_max - z) / (1.0 + z)), SMD_CAP), "stellar_mass_density")
