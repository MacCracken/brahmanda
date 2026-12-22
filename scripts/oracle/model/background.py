"""power_spectrum.rs's expansion, growth, distances and times in binary64 (ADR 004): 1.0.1's formulas in its operation order,
but for the repairs P4 settled: the integrals use hisab's 16-point rule with the panels below (R8, R9), and growth_rate is the
CPT92 fit differentiated (R3). The `_101` functions keep 1.0.1's own forms, to measure what the repairs change (class F). A
division that can meet a zero is N.div: the infinity or NaN of binary64, where Python's `/` raises.
"""
import constants as P3

from . import num as N
from .quad import gauss_legendre

C_KM_S, GYR_S = P3.value("C_KM_S"), P3.value("GYR_S")

DISTANCE_WIDTH = 0.75           # R8: 16-point panels over u = ln(1 + z), none wider than this, and at least
DISTANCE_MIN_PANELS = 8         #     this many (P4)
AGE_OCTAVES = 24                # R9: s = √a in octaves [s_max 2^-(k+1), s_max 2^-k], k < AGE_OCTAVES, then one panel to 0
AGE_OCTAVE_PANELS = (8, 4, 2)   #     with these panels from the top octave down, the last repeated (P4)


def require_redshift(z, context, reason):
    N.require_finite(z, context)
    if z <= -1.0:
        raise N.invalid_structure(reason)


def de_density_ratio(z, c):
    if c.w0 == -1.0 and c.wa == 0.0:
        return 1.0
    a = 1.0 / (1.0 + z)
    return N.powf(1.0 + z, 3.0 * (1.0 + c.w0 + c.wa)) * N.exp(-3.0 * c.wa * (1.0 - a))


def e2_of_z(z, c):
    opz = 1.0 + z
    opz2 = opz * opz
    return c.omega_r * opz2 * opz2 + c.omega_m * opz2 * opz + c.omega_k * opz2 + c.omega_lambda * de_density_ratio(z, c)


def cpt92_den(x, y):
    """R20: the CPT92 denominator x^(4/7) − y + (1 + x/2)(1 + y/70) with x + y = 1, which is x^(4/7) + 1.5x + y(2 + x)/140:
    no term cancels another for 0 ≤ x ≤ 1. As written, it is 1/70 at x = 0 from terms near 1."""
    return N.powf(x, 4.0 / 7.0) + 1.5 * x + y * (2.0 + x) / 140.0


def cpt92_den_101(x, y):
    return N.powf(x, 4.0 / 7.0) - y + (1.0 + x / 2.0) * (1.0 + y / 70.0)


def growth_w_unnorm(z, c, den=cpt92_den):
    a = 1.0 / (1.0 + z)
    om_z = N.div(c.omega_m * N.powi(1.0 + z, 3), e2_of_z(z, c))
    ol_z = 1.0 - om_z
    return N.div(2.5 * om_z, den(om_z, ol_z)) * a


def growth_w_norm(z, c, den=cpt92_den):
    return N.ensure_finite(N.div(growth_w_unnorm(z, c, den), growth_w_unnorm(0.0, c, den)), "growth_factor_w")


def growth_factor(z, c, den=cpt92_den):
    require_redshift(z, "growth_factor", "growth_factor: z must be > -1")
    omega_m, omega_lambda = c.omega_m, c.omega_lambda

    def growth_at(zz):
        a = 1.0 / (1.0 + zz)
        a3 = a * a * a
        om_z = N.div(omega_m, omega_m + omega_lambda * a3)
        ol_z = N.div(omega_lambda * a3, omega_m + omega_lambda * a3)
        d = N.div(2.5 * om_z, den(om_z, ol_z))
        return d * a
    return N.ensure_finite(N.div(growth_at(z), growth_at(0.0)), "growth_factor")


def growth_factor_w(z, c, den=cpt92_den):
    require_redshift(z, "growth_factor_w", "growth_factor_w: z must be > -1")
    return growth_w_norm(z, c, den)


def growth_factor_101(z, c):
    return growth_factor(z, c, cpt92_den_101)


def growth_factor_w_101(z, c):
    return growth_factor_w(z, c, cpt92_den_101)


def dark_energy_eos(z, c):
    require_redshift(z, "dark_energy_eos", "dark_energy_eos: z must be > -1")
    return N.ensure_finite(c.w0 + c.wa * z / (1.0 + z), "dark_energy_eos")


def dark_energy_density_ratio(z, c):
    require_redshift(z, "dark_energy_density_ratio", "dark_energy_density_ratio: z must be > -1")
    return N.ensure_finite(de_density_ratio(z, c), "dark_energy_density_ratio")


def hubble_parameter_ratio(z, c):
    require_redshift(z, "hubble_parameter_ratio", "hubble_parameter_ratio: z must be > -1")
    return N.ensure_finite(N.sqrt(e2_of_z(z, c)), "hubble_parameter_ratio")


# ── growth_rate (R3) ────────────────────────────────────────────────────────────────────────────────────────────────

def growth_rate(z, c):
    """R3: f = d ln D/d ln a of the CPT92 fit, differentiated. With x = Ω_m(z), y = 1 − x and the denominator g(x) =
    x^(4/7) + 1.5x + y(2 + x)/140 (R20), D ∝ a x/g(x), so f = 1 + (d ln x/d ln a)(1 − x g′(x)/g(x)), g′(x) = (4/7)x^(−3/7) + 1.5 −
    (1 + 2x)/140. And d ln x/d ln a = −3 − d ln E²/d ln a = (r₄ − k₂ + 3w l₀)/E², with r₄ = Ω_r(1+z)⁴, k₂ = Ω_k(1+z)²,
    l₀ = Ω_Λ ρ_DE/ρ_DE0 and w = w(z): no term cancels in matter domination, where it is near 0."""
    require_redshift(z, "growth_rate", "growth_rate: z must be > -1")
    opz = 1.0 + z
    opz2 = opz * opz
    de = de_density_ratio(z, c)
    r4, m3, k2 = c.omega_r * opz2 * opz2, c.omega_m * opz2 * opz, c.omega_k * opz2
    l0 = c.omega_lambda * de
    e2 = r4 + m3 + k2 + l0
    w = c.w0 + c.wa * z / opz
    x = N.div(m3, e2)
    dlnx = N.div(r4 - k2 + 3.0 * w * l0, e2)
    y = 1.0 - x
    g = cpt92_den(x, y)
    dg = 4.0 / 7.0 * N.powf(x, -3.0 / 7.0) + 1.5 - (1.0 + 2.0 * x) / 140.0
    return N.ensure_finite(1.0 + dlnx * (1.0 - N.div(x * dg, g)), "growth_rate")


def growth_rate_101(z, c):
    require_redshift(z, "growth_rate", "growth_rate: z must be > -1")
    h = 1e-4
    opz = 1.0 + z
    z_late = opz * N.exp(-h) - 1.0
    z_early = opz * N.exp(h) - 1.0
    f = (N.ln(growth_w_unnorm(z_late, c, cpt92_den_101)) - N.ln(growth_w_unnorm(z_early, c, cpt92_den_101))) / (2.0 * h)
    return N.ensure_finite(f, "growth_rate")


# ── distances and times (R8, R9) ────────────────────────────────────────────────────────────────────────────────────

def simpson(f, a, b, n):
    """1.0.1's composite Simpson: 2n + 1 evaluations."""
    h = (b - a) / float(n)
    s = f(a) + f(b)
    for i in range(n):
        x0 = a + float(i) * h
        if i > 0:
            s += 2.0 * f(x0)
        s += 4.0 * f(x0 + 0.5 * h)
    return s * h / 6.0


def distance_panels(z):
    """max(8, ⌈ln(1 + z)/0.75⌉): 8 panels to z = 402, 10 at 1100, 31 at 1e10."""
    return max(DISTANCE_MIN_PANELS, int(N.ceil(N.ln_1p(z) / DISTANCE_WIDTH)))


def graded_age(f, s_max):
    """R9: the bottom panel [0, s_max 2^-24], then each octave upward, summed in that order."""
    lo = s_max * 2.0 ** -AGE_OCTAVES
    total = gauss_legendre(f, 0.0, lo, 1)
    for k in range(AGE_OCTAVES - 1, -1, -1):
        n = AGE_OCTAVE_PANELS[min(k, len(AGE_OCTAVE_PANELS) - 1)]
        total += gauss_legendre(f, s_max * 2.0 ** -(k + 1), s_max * 2.0 ** -k, n)
    return total


def _chi_integral(z, c, old):
    def f(u):
        zz = N.exp_m1(u)
        return N.div(1.0 + zz, N.sqrt(e2_of_z(zz, c)))
    if old:
        return simpson(f, 0.0, N.ln_1p(z), 200)
    return gauss_legendre(f, 0.0, N.ln_1p(z), distance_panels(z))


def comoving_distance(z, c, old=False):
    N.require_finite(z, "comoving_distance")
    if z < 0.0:
        raise N.invalid_structure("comoving_distance: z must be non-negative")
    if z == 0.0:
        return 0.0
    integral = _chi_integral(z, c, old)
    return N.ensure_finite(C_KM_S / (100.0 * c.h) * integral, "comoving_distance")


def luminosity_distance(z, c, old=False):
    chi = comoving_distance(z, c, old)
    return N.ensure_finite((1.0 + z) * chi, "luminosity_distance")


def distance_modulus(z, c, old=False):
    N.require_finite(z, "distance_modulus")
    if z <= 0.0:
        raise N.invalid_structure("distance_modulus: z must be positive")
    dl = luminosity_distance(z, c, old)
    return N.ensure_finite(5.0 * N.log10(dl) + 25.0, "distance_modulus")


def angular_diameter_distance(z, c, old=False):
    chi = comoving_distance(z, c, old)
    return N.ensure_finite(chi / (1.0 + z), "angular_diameter_distance")


def comoving_volume_element(z, c, old=False):
    N.require_finite(z, "comoving_volume_element")
    if z < 0.0:
        raise N.invalid_structure("comoving_volume_element: z must be non-negative")
    chi = comoving_distance(z, c, old)
    e = hubble_parameter_ratio(z, c)
    c_over_h0 = C_KM_S / (100.0 * c.h)
    return N.ensure_finite(N.div(c_over_h0 * chi * chi, e), "comoving_volume_element")


def lookback_time(z, c, old=False):
    N.require_finite(z, "lookback_time")
    if z < 0.0:
        raise N.invalid_structure("lookback_time: z must be non-negative")
    if z == 0.0:
        return 0.0
    f = lambda u: N.div(1.0, N.sqrt(e2_of_z(N.exp_m1(u), c)))  # noqa: E731
    if old:
        integral = simpson(f, 0.0, N.ln_1p(z), 200)
    else:
        integral = gauss_legendre(f, 0.0, N.ln_1p(z), distance_panels(z))
    return N.ensure_finite(N.div(integral, c.h0_si * GYR_S), "lookback_time")


def a4_e2(a, c):
    a2 = a * a
    if c.w0 == -1.0 and c.wa == 0.0:
        de = a2 * a2
    else:
        de = N.powf(a, 1.0 - 3.0 * (c.w0 + c.wa)) * N.exp(-3.0 * c.wa * (1.0 - a))
    return c.omega_r + c.omega_m * a + c.omega_k * a2 + c.omega_lambda * de


def age_of_universe(z, c, old=False):
    N.require_finite(z, "age_of_universe")
    if z < 0.0:
        raise N.invalid_structure("age_of_universe: z must be non-negative")
    if c.omega_m == 0.0 and c.omega_r == 0.0 and c.omega_k == 0.0 and c.w0 + c.wa <= -1.0:
        raise N.invalid_structure("age_of_universe: infinite without matter, radiation or curvature")
    s_max = N.sqrt(1.0 / (1.0 + z))

    def f(s):
        if s == 0.0:
            return 0.0
        return N.div(2.0 * s * s * s, N.sqrt(a4_e2(s * s, c)))
    if old:
        integral = simpson(f, 0.0, s_max, 400)
    else:
        integral = graded_age(f, s_max)
    return N.ensure_finite(N.div(integral, c.h0_si * GYR_S), "age_of_universe")


# ── the Sachs-Wolfe effects (R4) ────────────────────────────────────────────────────────────────────────────────────

ISW_WIDTH = 0.75                # R4: hisab's rule over ln(1 + z), panels no wider than this (P4)


def sachs_wolfe(phi):
    N.require_finite(phi, "sachs_wolfe")
    return N.ensure_finite(phi / 3.0, "sachs_wolfe")


def _one_minus_f(z, c):
    """1 − f(z) = −(d ln x/d ln a)(1 − x g′/g), from growth_rate's closed form (R3), with no cancellation where f is near 1."""
    opz = 1.0 + z
    opz2 = opz * opz
    de = de_density_ratio(z, c)
    r4, m3, k2 = c.omega_r * opz2 * opz2, c.omega_m * opz2 * opz, c.omega_k * opz2
    l0 = c.omega_lambda * de
    e2 = r4 + m3 + k2 + l0
    w = c.w0 + c.wa * z / opz
    x = N.div(m3, e2)
    dlnx = N.div(r4 - k2 + 3.0 * w * l0, e2)
    g = cpt92_den(x, 1.0 - x)
    dg = 4.0 / 7.0 * N.powf(x, -3.0 / 7.0) + 1.5 - (1.0 + 2.0 * x) / 140.0
    return -dlnx * (1.0 - N.div(x * dg, g))


def integrated_sachs_wolfe(z_min, z_max, c, old=False):
    """2[Φ(z_min) − Φ(z_max)], Φ(z) = (1 + z) D(z)/D(0). R4: the difference cancels between neighbouring redshifts and where Φ is
    flat (radiation gives it a turning point near z ≈ 11), so it is −2∫ Φ′ dz with Φ′ = Φ(1 − f)/(1 + z), over u = ln(1 + z):
    2∫ Φ(z) (−(1 − f)) … , each factor without cancellation."""
    N.require_finite(z_min, "integrated_sachs_wolfe")
    N.require_finite(z_max, "integrated_sachs_wolfe")
    if z_min < 0.0 or z_max <= z_min:
        raise N.invalid_structure("integrated_sachs_wolfe: need 0 <= z_min < z_max")
    if old:
        g0 = growth_w_unnorm(0.0, c, cpt92_den_101)
        phi = lambda z: (1.0 + z) * growth_w_unnorm(z, c, cpt92_den_101) / g0  # noqa: E731
        return N.ensure_finite(2.0 * (phi(z_min) - phi(z_max)), "integrated_sachs_wolfe")
    g0 = growth_w_unnorm(0.0, c)

    def f(u):
        z = N.exp_m1(u)
        return (1.0 + z) * growth_w_unnorm(z, c) / g0 * _one_minus_f(z, c)
    u_lo, u_hi = N.ln_1p(z_min), N.ln_1p(z_max)
    panels = max(1, int(N.ceil((u_hi - u_lo) / ISW_WIDTH)))
    return N.ensure_finite(-2.0 * gauss_legendre(f, u_lo, u_hi, panels), "integrated_sachs_wolfe")
