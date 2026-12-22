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
MARCH_FLOOR = 2.0 ** -45        #     the narrowest a panel is halved to: beside a zero of E², the panels shrink by a constant factor
MARCH_BEND = 0.5                #     the most ln E² may bend over one: |L″| w² and |L‴| w³
MARCH_STEEP = 4.0               #     the most the logarithm of dark energy's own density may change over one (R28)
MARCH_GONE = 2.0 ** -60         #     its share of the other terms below which it is gone, if it does not rise again
MARCH_PANELS = 4096             #     a range that needs more is refused: a w₀ or w_a of thousands and more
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


def growth_w_unnorm_101(z, c):
    """1.0.1's D(z), whose Ω_DE(z) is all that is not matter."""
    a = 1.0 / (1.0 + z)
    om_z = N.div(c.omega_m * N.powi(1.0 + z, 3), e2_of_z(z, c))
    ol_z = 1.0 - om_z
    return N.div(2.5 * om_z, cpt92_den_101(om_z, ol_z)) * a


def matter_shares(z, c):
    """E²(z)'s terms over its matter: (ρ, κ, λ) = (Ω_r(1 + z), Ω_k/(1 + z), Ω_DE q)/Ω_m with q = ρ_DE(z)/ρ_DE(0)/(1 + z)³; and
    s = 1 + ρ + κ + λ = 1/Ω_m(z). They stay in range for every z."""
    opz = 1.0 + z
    if c.w0 == -1.0 and c.wa == 0.0:
        q = 1.0 / opz / opz / opz
    else:
        q = N.powf(opz, 3.0 * (c.w0 + c.wa)) * N.exp(-3.0 * c.wa * z / opz)
    rad, curv, de = N.div(c.omega_r * opz, c.omega_m), N.div(c.omega_k / opz, c.omega_m), N.div(c.omega_lambda * q, c.omega_m)
    return rad, curv, de, 1.0 + rad + curv + de


def growth_den(rad, curv, de, s):
    """R27: G = g(x, y)/x, g CPT92's denominator x^(4/7) − y + (1 + x/2)(1 + y/70) at x = Ω_m(z) = 1/s and y = 1 − x − Ω_k(z) =
    (ρ + λ)/s. Then D ∝ a/G, and with x + y + κ/s = 1

        G = s^(3/7) + 3/2 + κ + (ρ + λ)(2 + 1/s)/140,

    in which only a closed universe's κ is negative. 1.0.1 took y = 1 − x, so that curvature counted as dark energy; the fit has a
    separate Ω_Λ(z) for that. Radiation, which the fit does not know, stays with dark energy: with it apart too D is further off, 3.4 % low
    at z = 100 for Planck in place of 2.3 %."""
    return N.powf(s, 3.0 / 7.0) + 1.5 + curv + (rad + de) * (2.0 + N.div(1.0, s)) / 140.0


NO_GROWTH = "the growth fit has no value here: its denominator is not positive"


def no_growth_at(z, c):
    """Whether E² or the growth fit's G is 0 or less at z, which takes curvature or dark energy below 0."""
    if c.omega_k >= 0.0 and c.omega_lambda >= 0.0:
        return False
    m = matter_shares(z, c)
    return m[3] <= 0.0 or growth_den(*m) <= 0.0


def growth_lasts(z, c):
    """Whether E² and G stay positive all the way from 0 to z. Where one does not, D(z)/D(0) has gone through a pole, or a universe that
    was never there, and means nothing though both ends may look well. They do where dark energy's density is not negative and κ, which is
    largest at the lowest z, is above −1: then s > 0, and G > ½. Elsewhere this looks along the way at the steps of Limber's march, which
    close in on a zero of either and do not pass it."""
    if c.omega_lambda >= 0.0 and N.div(c.omega_k / (1.0 + min(z, 0.0)), c.omega_m) > -1.0:
        return True
    end = N.ln_1p(z)
    way, t = abs(end), 0.0
    for _ in range(MARCH_PANELS):
        u = -t if end < 0.0 else t
        zz = N.exp_m1(u)
        if no_growth_at(zz, c):
            return False
        if t >= way:
            return True
        w = min(march_width(N.exp(-u), 1.0, c, MARCH_CAP), halved(*growth_bend(zz, c), 1.0, MARCH_CAP))
        if w <= 0.0:
            return False
        t = min(t + w, way)
    return False


def growth_w_norm(z, c, old=False):
    """D(z)/D(0) = G(0)/G(z)/(1 + z)."""
    if old:
        return N.ensure_finite(N.div(growth_w_unnorm_101(z, c), growth_w_unnorm_101(0.0, c)), "growth_factor_w")
    now, then = growth_den(*matter_shares(0.0, c)), growth_den(*matter_shares(z, c))
    if now <= 0.0 or then <= 0.0 or not growth_lasts(z, c):
        raise N.computation("growth_factor_w", NO_GROWTH)
    return N.ensure_finite(N.div(now, then) / (1.0 + z), "growth_factor_w")


def growth_factor(z, c, den=cpt92_den):
    require_redshift(z, "growth_factor", "growth_factor: z must be > -1")
    omega_m, omega_lambda = c.omega_m, c.omega_lambda

    def growth_at(zz):
        a = 1.0 / (1.0 + zz)
        a3 = a * a * a
        om_z = N.div(omega_m, omega_m + omega_lambda * a3)
        ol_z = N.div(omega_lambda * a3, omega_m + omega_lambda * a3)
        fit = den(om_z, ol_z)
        if fit <= 0.0 and den is cpt92_den:
            raise N.computation("growth_factor", NO_GROWTH)
        return N.div(2.5 * om_z, fit) * a
    return N.ensure_finite(N.div(growth_at(z), growth_at(0.0)), "growth_factor")


def growth_factor_w(z, c, old=False):
    require_redshift(z, "growth_factor_w", "growth_factor_w: z must be > -1")
    return growth_w_norm(z, c, old)


def growth_factor_101(z, c):
    return growth_factor(z, c, cpt92_den_101)


def growth_factor_w_101(z, c):
    return growth_factor_w(z, c, True)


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
    """R3 and R27: f = d ln D/d ln a of the CPT92 fit, differentiated: D ∝ a/G, so f = 1 − G′/G, with ′ = d/d ln a. ρ′ = −ρ, κ′ = κ and
    λ′ = −3w(z)λ, so s′ = −ρ + κ − 3wλ and

        G′ = (3/7) s^(3/7) s′/s + κ − [(ρ + 3wλ)(2 + 1/s) + (ρ + λ)s′/s²]/140,

    whose every term is near 0 in matter domination. Like E(z) it is local: beyond a pole of the fit, or a bounce, it has a value again."""
    require_redshift(z, "growth_rate", "growth_rate: z must be > -1")
    rad, curv, de, s = matter_shares(z, c)
    g = growth_den(rad, curv, de, s)
    if g <= 0.0:
        raise N.computation("growth_rate", NO_GROWTH)
    w3 = 3.0 * (c.w0 + c.wa * z / (1.0 + z))
    bend = N.div(-rad + curv - w3 * de, s)
    steep = ((rad + w3 * de) * (2.0 + N.div(1.0, s)) + (rad + de) * N.div(bend, s)) / 140.0
    slope = 3.0 / 7.0 * N.powf(s, 3.0 / 7.0) * bend + curv - steep
    return N.ensure_finite(1.0 - N.div(slope, g), "growth_rate")


def growth_rate_101(z, c):
    require_redshift(z, "growth_rate", "growth_rate: z must be > -1")
    h = 1e-4
    opz = 1.0 + z
    z_late = opz * N.exp(-h) - 1.0
    z_early = opz * N.exp(h) - 1.0
    f = (N.ln(growth_w_unnorm_101(z_late, c)) - N.ln(growth_w_unnorm_101(z_early, c))) / (2.0 * h)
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
    a⁴E²'s, whose dark energy underflows there, these stay in range for a from 1e-150 up, but for a w₀ + w_a above 1."""
    if c.w0 == -1.0 and c.wa == 0.0:
        de = a * a
    else:
        de = N.powf(a, -1.0 - 3.0 * (c.w0 + c.wa)) * N.exp(-3.0 * c.wa * (1.0 - a))
    return N.div(N.div(c.omega_r, a), a), N.div(c.omega_m, a), c.omega_k, c.omega_lambda * de


def a2_e2(a, c):
    r4, m3, k2, l0 = a2_terms(a, c)
    return r4 + m3 + k2 + l0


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


def growth_bend(z, c):
    """(|L″|, |L‴|) at z for L = ln|G| as a function of u = ln(1 + z), G the growth fit's denominator over Ω_m(z) (growth_den). They are
    large near a complex zero of G, where D has a pole. Every term is a power of 1 + z but for dark energy, whose logarithm has the slope
    d = 3w(z). p1 to p3 and i1 to i3 are the derivatives of s^(3/7) and 1/s over themselves, m1 to m3 those of ρ + λ, and v1 to v3 those of
    (ρ + λ)/s (R27)."""
    rad, curv, de, s = matter_shares(z, c)
    a = 1.0 / (1.0 + z)
    d2 = 3.0 * c.wa * a
    d1 = 3.0 * (c.w0 + c.wa) - d2
    e2, e3 = d1 * d1 + d2, d1 * d1 * d1 + 3.0 * d1 * d2 - d2
    r1, r2, r3 = N.div(rad - curv + d1 * de, s), N.div(rad + curv + e2 * de, s), N.div(rad - curv + e3 * de, s)
    p = N.powf(s, 3.0 / 7.0)
    i1, i2, i3 = -r1, 2.0 * r1 * r1 - r2, 6.0 * r1 * r2 - r3 - 6.0 * r1 * r1 * r1
    p1 = 3.0 / 7.0 * r1
    p2 = 3.0 / 7.0 * (r2 - 4.0 / 7.0 * r1 * r1)
    p3 = 3.0 / 7.0 * (r3 - 12.0 / 7.0 * r1 * r2 + 44.0 / 49.0 * r1 * r1 * r1)
    m0, m1, m2, m3 = rad + de, rad + d1 * de, rad + e2 * de, rad + e3 * de
    v1 = N.div(m1 + m0 * i1, s)
    v2 = N.div(m2 + 2.0 * m1 * i1 + m0 * i2, s)
    v3 = N.div(m3 + 3.0 * m2 * i1 + 3.0 * m1 * i2 + m0 * i3, s)
    g = growth_den(rad, curv, de, s)
    g1 = N.div(p * p1 - curv + (2.0 * m1 + v1) / 140.0, g)
    g2 = N.div(p * p2 + curv + (2.0 * m2 + v2) / 140.0, g)
    g3 = N.div(p * p3 - curv + (2.0 * m3 + v3) / 140.0, g)
    return abs(g2 - g1 * g1), abs(g3 - 3.0 * g1 * g2 + 2.0 * g1 * g1 * g1)


def march_width(a, stretch, c, cap):
    """The width of a march's panel that starts at the scale factor a: `cap`, halved until ln E² bends by no more than MARCH_BEND over it.
    `stretch` is d ln(1 + z) over the march's own variable there. Where dark energy crosses the other terms, E² has zeros π/|slope| away,
    which the bend does not see until it is among them; so a panel is no wider than MARCH_STEEP over dark energy's slope either, 3(1 + w)
    now and its change over the panel, unless dark energy is gone for good (R28). 0 where a term below 0 leaves E² at 0 or less: beside a
    zero of E² the panels close in until the terms cancel to the last bit, and a bend over 0 says nothing."""
    r4, m3, k2, l0 = a2_terms(a, c)
    if (k2 < 0.0 or l0 < 0.0) and r4 + m3 + k2 + l0 <= 0.0:
        return 0.0
    w = halved(*log_bend(a, c), stretch, cap)
    if c.w0 == -1.0 and c.wa == 0.0:
        return w
    last, d2 = 3.0 * (1.0 + c.w0 + c.wa), 3.0 * c.wa * a
    now = last - d2
    if now <= 0.0 and last <= 0.0:
        if l0 <= MARCH_GONE * (r4 + m3 + k2):
            return w
    while w > MARCH_FLOOR:
        u = w * stretch
        if not u * (abs(now) + abs(d2) * u) > MARCH_STEEP:
            break
        w *= 0.5
    return w


def halved(l2, l3, stretch, cap):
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
    It ends at `end`, or at a sum that is not finite; and with an infinite `end`, at a panel that does not change the sum, and whose mean
    f, were the panel not a narrow one, would not either, once what is left is no more than about twice f there (`settled`). Inside a
    finite range f may fall and come back: w₀ = 80, w_a = −130.
    A NaN where E² is 0 or less at a panel's start, and for a range of more than MARCH_PANELS panels."""
    total = t = 0.0
    for _ in range(MARCH_PANELS):
        w = march_width(a0 * N.exp(-t), 1.0, c, cap)
        if w <= 0.0:
            return N.NAN
        last = not w < end - t
        hi = end if last else t + w
        part = gauss_legendre(f, t, hi, 1)
        new = total + part
        if last or not math.isfinite(new):
            return new
        if end == math.inf and new == total and new + part / w == new and settled(a0 * N.exp(-hi), c):
            return new
        total, t = new, hi
    return N.NAN


def settled(a, c):
    """Whether ∫ dt/E from the scale factor a down is no more than about twice 1/E(a). It is where matter, radiation and curvature have
    more than dark energy, since theirs rises as (1 + z)² at the least; and where dark energy's rises, and goes on rising, by a slope of
    1 or more. It is not where dark energy has the most and is to fall again, as it does from w₀ + w_a < −2/3 with w_a < 0; nor where its
    density is negative, unless the terms that rise as fast as it, or faster, have more: otherwise E² has a zero ahead, and the universe no
    beginning."""
    r4, m3, k2, l0 = a2_terms(a, c)
    end = 3.0 * (1.0 + c.w0 + c.wa)
    now = end - 3.0 * c.wa * a
    if l0 < 0.0:
        steep = N.max_(end, now)
        hold = 0.0
        if steep <= 4.0:
            hold = r4
        if steep <= 3.0:
            hold = hold + m3
        if steep <= 2.0:
            hold = hold + k2
        return -l0 < hold
    if l0 <= r4 + m3 + k2:
        return True
    return end >= 1.0 and now >= 1.0


def ever(z, c):
    """Whether the universe is ever at z: E² is positive all the way from today, which only curvature or dark energy below 0 can end."""
    def g(t):
        return N.div(N.exp(-t), N.sqrt(a2_e2(N.exp(-t), c)))
    return (c.omega_k >= 0.0 and c.omega_lambda >= 0.0) or math.isfinite(march(g, 1.0, c, N.ln_1p(z)))


def reaches(z, c):
    """Whether E²(z) is positive: no such redshift otherwise, in a universe that bounced."""
    return e2_of_z(z, c) > 0.0


def _chi_integral(z, c, old):
    def f(u):
        zz = N.exp_m1(u)
        return N.div(1.0 + zz, N.sqrt(e2_of_z(zz, c)))
    if old:
        return simpson(f, 0.0, N.ln_1p(z), 200)
    return march(f, 1.0, c, N.ln_1p(z)) if reaches(z, c) else N.NAN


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
        integral = march(f, 1.0, c, N.ln_1p(z)) if reaches(z, c) else N.NAN
    return N.ensure_finite(N.div(integral, c.h0_si * GYR_S), "lookback_time")


def age_of_universe(z, c, old=False):
    """(1/H₀) ∫₀^∞ dt/E over t = ln((1 + z′)/(1 + z)), as a₀ ∫ e^(−t)/√(a²E²) dt, whose terms stay in range (a2_terms). Dark energy
    alone decays no faster than its own power, as slowly as one likes: by t = END_OF_ALONE it is that power to the last bit, and
    the rest of the integral is the integrand there over 3(1 + w₀ + w_a)/2. The terms have to stay in range all the way down, by which
    √(a²E²) may rise by some 2^53, or fall by e^40 for dark energy alone: so it starts between 2^-448 and 2^459."""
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
    if not ever(z, c):
        raise N.computation("age_of_universe", "the universe is never at this redshift")
    a0 = 1.0 / (1.0 + z)

    def g(t):
        r = N.exp(-t)
        return N.div(r, N.sqrt(a2_e2(a0 * r, c)))
    if g(0.0) >= 2.0 ** 448 or g(0.0) <= 2.0 ** -459:
        raise N.computation("age_of_universe", "E(z) is too large or too small to integrate from")
    if alone:
        integral = march(g, a0, c, END_OF_ALONE) + N.div(g(END_OF_ALONE), 1.5 * (1.0 + c.w0 + c.wa))
    else:
        integral = march(g, a0, c, math.inf)
    return N.ensure_finite(N.div(a0 * integral, c.h0_si * GYR_S), "age_of_universe")


# ── the Sachs-Wolfe effects (R4) ────────────────────────────────────────────────────────────────────────────────────

def sachs_wolfe(phi):
    N.require_finite(phi, "sachs_wolfe")
    return N.ensure_finite(phi / 3.0, "sachs_wolfe")


def integrated_sachs_wolfe(z_min, z_max, c, old=False):
    """2[Φ(z_min) − Φ(z_max)], Φ(z) = (1 + z) D(z)/D(0). R4: the difference cancels between neighbouring redshifts and where Φ is flat
    (radiation gives it a turning point). Φ is G(0)/G(z), G the growth fit's denominator over Ω_m(z) (R27), so the difference is
    G(0) (G₂ − G₁)/(G₁G₂), and G₂ − G₁ comes from the differences of its terms, none of which cancels within itself:

        s₂^(3/7) − s₁^(3/7) = s₁^(3/7) expm1((3/7) ln(s₂/s₁)), Δκ, and [2Δμ + (Δμ(1 + κ₁) − μ₁Δκ)/(s₁s₂)]/140 for μ = ρ + λ."""
    N.require_finite(z_min, "integrated_sachs_wolfe")
    N.require_finite(z_max, "integrated_sachs_wolfe")
    if z_min < 0.0 or z_max <= z_min:
        raise N.invalid_structure("integrated_sachs_wolfe: need 0 <= z_min < z_max")
    from . import halo                                               # which imports this module
    if old:
        g0 = growth_w_unnorm_101(0.0, c)
        phi = lambda z: (1.0 + z) * growth_w_unnorm_101(z, c) / g0  # noqa: E731
        return N.ensure_finite(2.0 * (phi(z_min) - phi(z_max)), "integrated_sachs_wolfe")
    rad1, curv1, de1, s1 = matter_shares(z_min, c)
    rad2, curv2, de2, s2 = matter_shares(z_max, c)
    g0, g1, g2 = growth_den(*matter_shares(0.0, c)), growth_den(rad1, curv1, de1, s1), growth_den(rad2, curv2, de2, s2)
    if g0 <= 0.0 or g1 <= 0.0 or g2 <= 0.0 or not growth_lasts(z_max, c):
        raise N.computation("integrated_sachs_wolfe", NO_GROWTH)
    o1 = 1.0 + z_min
    dz = z_max - z_min
    da = dz / o1 / (1.0 + z_max)                                     # 1/(1 + z_min) − 1/(1 + z_max)
    x = dz / o1
    # ln(q₂/q₁) = 3[w(z₁)L + w_a(L − x/(1 + x))/(1 + z₁)], L = ln(1 + x), whose second bracket is the NFW mass's (R1).
    power = 3.0 * ((c.w0 + c.wa * z_min / o1) * N.ln_1p(x) + c.wa * halo.nfw_factor(x) / o1)
    d_curv = N.div(-c.omega_k * da, c.omega_m)
    d_more = N.div(c.omega_r * dz, c.omega_m) + de1 * N.exp_m1(power)                 # Δρ + Δλ
    ds = d_curv + d_more
    if ds >= 0.0:
        ln_s = N.ln_1p(N.div(ds, s1))                                # ln(s₂/s₁), from whichever side does not cancel
    else:
        ln_s = -N.ln_1p(N.div(-ds, s2))
    d_pow = N.powf(s1, 3.0 / 7.0) * N.exp_m1(3.0 / 7.0 * ln_s)
    d_share = N.div(N.div(d_more * (1.0 + curv1) - (rad1 + de1) * d_curv, s1), s2)   # (ρ₂ + λ₂)/s₂ − (ρ₁ + λ₁)/s₁
    top = d_pow + d_curv + (2.0 * d_more + d_share) / 140.0
    return N.ensure_finite(2.0 * (N.div(N.div(top, g1), g2) * g0), "integrated_sachs_wolfe")

