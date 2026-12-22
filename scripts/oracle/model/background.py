"""power_spectrum.rs's expansion, growth, distances and times in binary64 (ADR 004): 1.0.1's formulas in its operation order,
but for the repairs P4 settled: the integrals use hisab's 16-point rule in panels that follow E² (R8, R9, R25), and growth_rate is the
CPT92 fit differentiated (R3). The `_101` functions keep 1.0.1's own forms, to measure what the repairs change (class F). A
division that can meet a zero is N.div: the infinity or NaN of binary64, where Python's `/` raises.
"""
import math

import constants as P3

from . import num as N
from .quad import gauss_legendre

C_KM_S, GYR_S = P3.value("C_KM_S"), P3.value("GYR_S")

MARCH_CAP = 0.75                # R25: the widest panel of an integral over ln(1 + z)
MARCH_FLOOR = 2.0 ** -12        #     the narrowest a panel is halved to
MARCH_BEND = 0.5                #     the most ln E² may bend over one: |L″| w² and |L‴| w³
END_OF_ALONE = 40.0             #     where dark energy alone has become a power of a, in ln(1 + z)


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


def a4_e2(a, c):
    """1.0.1's a⁴E²(a), for its age (`old`)."""
    a2 = a * a
    if c.w0 == -1.0 and c.wa == 0.0:
        de = a2 * a2
    else:
        de = N.powf(a, 1.0 - 3.0 * (c.w0 + c.wa)) * N.exp(-3.0 * c.wa * (1.0 - a))
    return c.omega_r + c.omega_m * a + c.omega_k * a2 + c.omega_lambda * de


def a2_terms(a, c):
    """a²E²(a) by its terms: Ω_r/a², Ω_m/a, Ω_k and Ω_DE a² ρ_DE(a)/ρ_DE(1). Between E²'s, whose radiation overflows from z = 1e77 on, and
    a⁴E²'s, whose dark energy underflows there, these stay in range to z = 1e154."""
    if c.w0 == -1.0 and c.wa == 0.0:
        de = a * a
    else:
        de = N.powf(a, -1.0 - 3.0 * (c.w0 + c.wa)) * N.exp(-3.0 * c.wa * (1.0 - a))
    return N.div(N.div(c.omega_r, a), a), N.div(c.omega_m, a), c.omega_k, c.omega_lambda * de


def log_bend(a, c):
    """(|L″|, |L‴|) at the scale factor a, for L = ln E² as a function of ln(1 + z). They come from a²E²'s terms, whose logarithm
    differs from L by a straight line. A term is a power of 1 + z, but for CPL dark energy,
    whose logarithm has the slope d₁ = 3(1 + w(z)). As sums over E²'s complex zeros of 1/(distance)² and 2/(distance)³, they are large
    near a zero, and 0 for a single power."""
    d1 = d2 = 0.0
    if not (c.w0 == -1.0 and c.wa == 0.0):
        d2 = 3.0 * c.wa * a
        d1 = 3.0 * (1.0 + c.w0 + c.wa) - d2
    r4, m3, k2, l0 = a2_terms(a, c)
    e2 = r4 + m3 + k2 + l0
    p = N.div(4.0 * r4 + 3.0 * m3 + 2.0 * k2 + d1 * l0, e2)
    q = N.div(16.0 * r4 + 9.0 * m3 + 4.0 * k2 + (d1 * d1 + d2) * l0, e2)
    t = N.div(64.0 * r4 + 27.0 * m3 + 8.0 * k2 + (d1 * d1 * d1 + 3.0 * d1 * d2 - d2) * l0, e2)
    return abs(q - p * p), abs(t - 3.0 * p * q + 2.0 * p * p * p)


def march_width(a, stretch, c, cap):
    """The width of a march's panel that starts at the scale factor a: `cap`, halved until ln E² bends by no more than MARCH_BEND over it.
    `stretch` is d ln(1 + z) over the march's own variable there."""
    l2, l3 = log_bend(a, c)
    w = cap
    while w > MARCH_FLOOR:
        u = w * stretch
        if not (l2 * u * u > MARCH_BEND or l3 * u * u * u > MARCH_BEND):
            break
        w *= 0.5
    return w


def march(f, a0, c, end, cap=MARCH_CAP):
    """R25: ∫₀^end f(t) dt over t = ln((1 + z′)/(1 + z)), from the scale factor a0 = 1/(1 + z) down, for an f made of 1/E: hisab's rule in
    panels that march up from t = 0, each as wide as march_width allows. The rule's error is set by how near E²'s zeros come in the
    complex plane: a cosmology whose E² dips towards 0 inside the range has a pair of them beside it, and the bend sees them coming.
    It ends at `end`, which may be infinite, at a panel that does not change the sum, or at a sum that is not finite."""
    total = t = 0.0
    while True:
        w = march_width(a0 * N.exp(-t), 1.0, c, cap)
        last = not w < end - t
        hi = end if last else t + w
        new = total + gauss_legendre(f, t, hi, 1)
        if last or new == total or not math.isfinite(new):
            return new
        total, t = new, hi


def _chi_integral(z, c, old):
    def f(u):
        zz = N.exp_m1(u)
        return N.div(1.0 + zz, N.sqrt(e2_of_z(zz, c)))
    if old:
        return simpson(f, 0.0, N.ln_1p(z), 200)
    return march(f, 1.0, c, N.ln_1p(z))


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
        integral = march(f, 1.0, c, N.ln_1p(z))
    return N.ensure_finite(N.div(integral, c.h0_si * GYR_S), "lookback_time")


def age_of_universe(z, c, old=False):
    """(1/H₀) ∫₀^∞ dt/E over t = ln((1 + z′)/(1 + z)), as a₀ ∫ e^(−t)/√(a²E²) dt, whose terms stay in range (a2_terms). Dark energy
    alone decays no faster than its own power, as slowly as one likes: by t = END_OF_ALONE it is that power to the last bit, and
    the rest of the integral is the integrand there over 3(1 + w₀ + w_a)/2."""
    N.require_finite(z, "age_of_universe")
    if z < 0.0:
        raise N.invalid_structure("age_of_universe: z must be non-negative")
    alone = c.omega_m == 0.0 and c.omega_r == 0.0 and c.omega_k == 0.0
    if alone and c.w0 + c.wa <= -1.0:
        raise N.invalid_structure("age_of_universe: infinite without matter, radiation or curvature")
    if old:
        def f(s):
            return 0.0 if s == 0.0 else N.div(2.0 * s * s * s, N.sqrt(a4_e2(s * s, c)))
        return N.ensure_finite(N.div(simpson(f, 0.0, N.sqrt(1.0 / (1.0 + z)), 400), c.h0_si * GYR_S), "age_of_universe")
    a0 = 1.0 / (1.0 + z)

    def g(t):
        r = N.exp(-t)
        r4, m3, k2, l0 = a2_terms(a0 * r, c)
        return N.div(r, N.sqrt(r4 + m3 + k2 + l0))
    if alone:
        integral = march(g, a0, c, END_OF_ALONE) + N.div(g(END_OF_ALONE), 1.5 * (1.0 + c.w0 + c.wa))
    else:
        integral = march(g, a0, c, math.inf)
    return N.ensure_finite(N.div(a0 * integral, c.h0_si * GYR_S), "age_of_universe")


# ── the Sachs-Wolfe effects (R4) ────────────────────────────────────────────────────────────────────────────────────

def sachs_wolfe(phi):
    N.require_finite(phi, "sachs_wolfe")
    return N.ensure_finite(phi / 3.0, "sachs_wolfe")


def _potential_parts(z, c):
    """(1 + z, q = ρ_DE(z)/ρ_DE(0)/(1 + z)³, x = Ω_m(z)), with x = 1/(1 + y), y = (Ω_r(1 + z) + Ω_k/(1 + z) + Ω_DE q)/Ω_m."""
    opz = 1.0 + z
    q = N.powf(opz, 3.0 * (c.w0 + c.wa)) * N.exp(-3.0 * c.wa * z / opz)
    y = N.div(c.omega_r * opz + c.omega_k / opz + c.omega_lambda * q, c.omega_m)
    return opz, q, N.div(1.0, 1.0 + y)


def integrated_sachs_wolfe(z_min, z_max, c, old=False):
    """2[Φ(z_min) − Φ(z_max)], Φ(z) = (1 + z) D(z)/D(0). R4: the difference cancels between neighbouring redshifts and where Φ is flat
    (radiation gives it a turning point near z ≈ 11). With x = Ω_m(z), Φ is (x/g(x))/(x₀/g(x₀)), g CPT92's denominator (R20), so the
    difference is (x₁g₂ − x₂g₁)/(g₁g₂), whose numerator is two terms of one sign:

        x₁x₂^(4/7) (1 − (x₂/x₁)^(3/7)) + (x₁ − x₂)(2 + x₁x₂)/140,

    and x₁ − x₂ = x₁x₂ Δy, Δy from the differences of y's own terms (M6)."""
    N.require_finite(z_min, "integrated_sachs_wolfe")
    N.require_finite(z_max, "integrated_sachs_wolfe")
    if z_min < 0.0 or z_max <= z_min:
        raise N.invalid_structure("integrated_sachs_wolfe: need 0 <= z_min < z_max")
    if old:
        g0 = growth_w_unnorm(0.0, c, cpt92_den_101)
        phi = lambda z: (1.0 + z) * growth_w_unnorm(z, c, cpt92_den_101) / g0  # noqa: E731
        return N.ensure_finite(2.0 * (phi(z_min) - phi(z_max)), "integrated_sachs_wolfe")
    o1, q1, x1 = _potential_parts(z_min, c)
    o2, _, x2 = _potential_parts(z_max, c)
    _, _, x0 = _potential_parts(0.0, c)
    dz = z_max - z_min
    da = dz / o1 / o2                                                # 1/(1 + z_min) − 1/(1 + z_max)
    dq = q1 * N.exp_m1(3.0 * (c.w0 + c.wa) * N.ln_1p(dz / o1) - 3.0 * c.wa * da)
    dy = N.div(c.omega_r * dz - c.omega_k * da + c.omega_lambda * dq, c.omega_m)
    if dy >= 0.0:
        ln_ratio = N.ln_1p(dy * x1)                                  # ln(x₁/x₂), from whichever side does not cancel
    else:
        ln_ratio = -N.ln_1p(-dy * x2)
    top = -x1 * N.powf(x2, 4.0 / 7.0) * N.exp_m1(-(3.0 / 7.0) * ln_ratio) + dy * x1 * x2 * (2.0 + x1 * x2) / 140.0
    g0, g1, g2 = cpt92_den(x0, 1.0 - x0), cpt92_den(x1, 1.0 - x1), cpt92_den(x2, 1.0 - x2)
    return N.ensure_finite(2.0 * N.div(N.div(N.div(top, g1), g2) * g0, x0), "integrated_sachs_wolfe")
