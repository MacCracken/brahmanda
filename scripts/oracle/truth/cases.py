"""What the truth gate runs: for each function of brahmanda, its arguments, the model's call and the truth's (ADR 004).

A case's arguments are flat: floats are inputs, and those named in `moved` are moved by half an ulp to make the input spread (the
others do not enter the function). `kinds` has one letter an output: r a real, s a state that must be equal. `prepare` runs once a
row, on the unmoved arguments, and gives the truth what must not change with them. `old` is 1.0.1's own formula, where the port's
differs, for --old. A cosmology is its record's 13 fields, from the model's from_valid_params, so that a derived field is the
binary64 value the port stores.
"""
import math
from typing import Callable, NamedTuple

import tara_lives
from model import background as MB
from model import cosmology as MC
from model import halo as MH
from model import orbital as MO
from model import power as MP
from model import stellar as MS
from model import web as MW

from . import background as TB
from . import halo as TH
from . import orbital as TO
from . import power as TP
from . import real as TR
from . import stellar as TS
from . import web as TW

FIELDS = TB.FIELDS
H, OM, OB, OK, OR, NS, S8, W0, WA, TC, H0, RHO, OL = range(1, 14)          # an argument's place, after z or x


class Case(NamedTuple):
    name: str
    sample: Callable                # rng → arguments
    model: Callable
    truth: Callable
    kinds: str = "r"
    cost: int = 1                   # how much dearer a row is than the usual one
    moved: tuple = None             # the arguments whose half ulp is an input's spread; None: every float
    edges: tuple = ()
    old: Callable = None
    loose: bool = False             # the moved truths at 2^-80 (truth/power.py): only their difference from the row's counts


# ── arguments ───────────────────────────────────────────────────────────────────────────────────────────────────────

def lg(r, lo, hi):
    return math.exp(r.uniform(math.log(lo), math.log(hi)))


def primaries(r):
    """h, Ω_m, Ω_b, Ω_k, Ω_r, n_s, σ₈, w₀, w_a, T: the presets, and around and far from them."""
    h = r.choice((0.674, 0.6932, r.uniform(0.5, 0.9), lg(r, 0.05, 5.0)))
    om = r.choice((0.315, r.uniform(0.05, 1.0), lg(r, 1e-4, 2.0), 1.0, 0.0))
    ok = r.choice((0.0, 0.0, r.uniform(-0.2, 0.2), lg(r, 1e-8, 0.1)))
    orad = r.choice((9.2e-5, 8.7e-5, 0.0, lg(r, 1e-7, 1e-2)))
    w0 = r.choice((-1.0, -1.0, r.uniform(-1.5, -0.5), -1.0 + r.choice((-1, 1)) * lg(r, 1e-12, 1e-3)))
    wa = r.choice((0.0, 0.0, r.uniform(-0.8, 0.8), r.choice((-1, 1)) * lg(r, 1e-12, 1e-3)))
    return h, om, min(om, 0.049), ok, orad, 0.965, 0.811, w0, wa, 2.7255


def record(p):
    return tuple(MC.from_valid_params(*p))


def physical(fields, z_hi, z_lo=0.0):
    """E² positive from z_lo to z_hi, at 4001 points evenly spaced in ln(1 + z)."""
    c = MC.Cosmology(*fields)
    lo, hi = math.log1p(z_lo), math.log1p(z_hi)
    for k in range(4001):
        z = math.expm1(lo + (hi - lo) * k / 4000)
        try:
            if not MB.e2_of_z(z, c) > 0.0:
                return False
        except (ArithmeticError, ValueError):
            return False
    return True


def cosmo(r, z_hi, z_lo=0.0):
    for _ in range(1000):
        f = record(primaries(r))
        if physical(f, z_hi, z_lo):
            return f
    raise RuntimeError("no physical cosmology drawn")


def cosmo_age(r, z):
    """A cosmology whose age at z is finite and defined: E² positive back to z = 1e30, and matter, radiation or positive
    curvature to end the integral at a = 0. A universe of dark energy alone, which 1.0.1 accepts when w₀ + w_a > −1, has an
    integrand like a^(3(1 + w₀ + w_a)/2 − 1) there: outside the documented range."""
    for _ in range(1000):
        f = record(primaries(r))
        if (f[OM - 1] > 0.0 or f[OR - 1] > 0.0 or f[OK - 1] > 0.0) and physical(f, 1e30, z):
            return f
    raise RuntimeError("no physical cosmology drawn")


def loitering(r, deepest=1e-6):
    """(z, a closed cosmology whose expansion all but stops between now and z): E²'s least is `deepest` to 0.1 of its terms' size. Ω_k is
    found by bisection between a cosmology that never stops and one that does (R25)."""
    while True:
        om, w0 = r.choice((r.uniform(0.005, 0.6), lg(r, 1e-4, 0.6))), r.choice((-1.0, -1.0, r.uniform(-1.6, -0.9)))
        orad, wa = r.choice((0.0, 9.2e-5)), r.choice((0.0, r.uniform(-0.5, 0.3))) if w0 != -1.0 else 0.0
        end, goal = r.uniform(1.0, 9.0), lg(r, deepest, 0.1)

        def least(ok):
            ol = 1.0 - om - ok - orad
            best = (2.0, 0.0)
            lo, hi = 0.0, end
            for _ in range(6):
                for k in range(61):
                    u = lo + (hi - lo) * k / 60
                    x = math.exp(u)
                    t = (orad * x ** 4, om * x ** 3, ok * x * x, ol * math.exp(3 * (1 + w0 + wa) * u - 3 * wa * (1 - 1 / x)))
                    best = min(best, (sum(t) / sum(map(abs, t)), u))
                w = (hi - lo) / 60
                lo, hi = max(0.0, best[1] - w), min(end, best[1] + w)
            return best
        lo, hi = -5.0, 0.0
        if least(lo)[0] > 0.0 or least(hi)[0] < 0.3:
            continue
        for _ in range(50):
            mid = 0.5 * (lo + hi)
            lo, hi = (lo, mid) if least(mid)[0] > goal else (mid, hi)
        if 0.05 < least(hi)[1] < end - 0.05:
            return math.expm1(end), *record((r.uniform(0.5, 0.9), om, min(om, 0.04), hi, orad, 0.965, 0.811, w0, wa, 2.7255))


def beside_a_zero(r):
    """(z, a cosmology) with a zero of E² beside the range: a dip to 1e-12 of its terms, or a bounce just past z (R28)."""
    if r.random() < 0.5:
        return loitering(r, 1e-12)
    while True:
        om, ok, w0 = lg(r, 0.01, 0.6), -r.uniform(0.2, 1.5), r.choice((-1.0, r.uniform(-1.5, -0.8)))
        f = record((r.uniform(0.5, 0.9), om, 0.1 * om, ok, r.choice((0.0, 9.2e-5)), 0.965, 0.811, w0, 0.0, 2.7255))
        c, lo, w = MC.Cosmology(*f), 0.0, 3.0
        u = next((k / 200 for k in range(1, 601) if not MB.e2_of_z(math.expm1(k / 200), c) > 0.0), None)
        if u is None:
            continue
        lo, hi = u - 1 / 200, u
        for _ in range(60):
            w = 0.5 * (lo + hi)
            lo, hi = (w, hi) if MB.e2_of_z(math.expm1(w), c) > 0.0 else (lo, w)
        z = math.expm1(lo) * (1.0 - lg(r, 1e-13, 0.1))
        if z > 0.0 and MB.e2_of_z(z, c) > 0.0:
            return z, *f


def hump(r):
    """(z, a cosmology) whose dark energy rises above everything into the past and falls below it again: w₀ of 5 to 90 and w₀ + w_a of −1 to
    −60, the rest matter with some curvature and radiation (R28)."""
    w0 = lg(r, 5.0, 90.0)
    f = record((0.7, r.uniform(0.1, 0.5), 0.04, r.choice((0.0, 0.1)), r.choice((0.0, 9.2e-5)), 0.965, 0.811, w0, -w0 - lg(r, 1.0, 60.0), 2.7255))
    return r.choice((r.uniform(0.0, 3.0), lg(r, 1.0, 1e3))), *f


def redshift(r):
    return r.choice((r.uniform(0.0, 3.0), r.uniform(0.0, 10.0), lg(r, 1e-12, 1.0), lg(r, 1.0, 1e5), lg(r, 1e5, 1e10), 1100.0,
                     lg(r, 1e-300, 1e-12)))


def redshift_any(r):
    """z > −1, the future included."""
    return r.choice((redshift(r), -1.0 + lg(r, 1e-6, 1.0), -r.uniform(0.0, 0.9)))


def with_z(sampler, future=False):
    def draw(r):
        z = sampler(r)
        return (z, *cosmo(r, max(z, 0.0), min(z, 0.0)))
    return draw


def model_c(fn, **kw):
    return lambda z, *f: fn(z, MC.Cosmology(*f), **kw)


def truth_c(fn):
    return lambda z, *f: fn(z, TB.Cosmo(f))


E_IN = (0, OM, OK, OR, W0, WA, OL)                        # what E(z) reads
PLANCK, WMAP = tuple(MC.planck2018()), tuple(MC.wmap9())


def background_cases():
    out = []

    def add(name, model, truth, moved, sampler, cost=1, old=None, edges=()):
        out.append(Case(name, sampler, model, truth, "r", cost, moved, edges, old))
    zs = (0.0, 1e-300, 1e-10, 0.5, 1.0, 1100.0, 1e5)
    future = (-0.5, -0.9, -1.0 + 1e-9)
    add("background.dark_energy_eos", model_c(MB.dark_energy_eos), truth_c(TB.eos), (0, W0, WA), with_z(redshift_any),
        edges=[(z, *PLANCK) for z in zs + future])
    add("background.dark_energy_density_ratio", model_c(MB.dark_energy_density_ratio),
        lambda z, *f: TB.de_ratio(1 + z, TB.Cosmo(f)), (0, W0, WA), with_z(redshift_any))
    add("background.hubble_parameter_ratio", model_c(MB.hubble_parameter_ratio),
        lambda z, *f: TB.T.sqrt(TB.e2(1 + z, TB.Cosmo(f))), E_IN, with_z(redshift_any),
        edges=[(z, *c) for z in zs + future for c in (PLANCK, WMAP)])
    add("background.growth_factor_w", model_c(MB.growth_factor_w), truth_c(TB.growth_factor_w), E_IN, with_z(redshift_any),
        old=model_c(MB.growth_factor_w_101), edges=[(z, *PLANCK) for z in zs + future])
    add("background.growth_factor", model_c(MB.growth_factor), truth_c(TB.growth_factor), (0, OM, OL), with_z(redshift_any),
        old=model_c(MB.growth_factor_101))
    add("background.growth_rate", model_c(MB.growth_rate), truth_c(TB.growth_rate), E_IN, with_z(redshift_any), cost=2,
        old=model_c(MB.growth_rate_101), edges=[(z, *c) for z in zs + future for c in (PLANCK, WMAP)])
    dist_edges = [(z, *c) for z in zs[1:] for c in (PLANCK, WMAP)]
    for name, fn, moved in (("comoving_distance", TB.comoving_distance, E_IN + (H,)),
                            ("luminosity_distance", TB.luminosity_distance, E_IN + (H,)),
                            ("angular_diameter_distance", TB.angular_diameter_distance, E_IN + (H,)),
                            ("comoving_volume_element", TB.comoving_volume_element, E_IN + (H,)),
                            ("lookback_time", TB.lookback_time, E_IN + (H0,))):
        m = getattr(MB, name)
        add(f"background.{name}", model_c(m), truth_c(fn), moved, with_z(redshift), cost=12,
            old=model_c(m, old=True), edges=dist_edges)
    add("background.distance_modulus", model_c(MB.distance_modulus), truth_c(TB.distance_modulus), E_IN + (H,),
        with_z(lambda r: max(redshift(r), 1e-300)), cost=12, old=model_c(MB.distance_modulus, old=True), edges=dist_edges)
    add("background.age_of_universe", model_c(MB.age_of_universe), truth_c(TB.age_of_universe), E_IN + (H0,),
        lambda r: (lambda z: (z, *cosmo_age(r, z)))(redshift(r)),
        cost=12, old=model_c(MB.age_of_universe, old=True), edges=[(z, *c) for z in zs for c in (PLANCK, WMAP)])
    # R25: the same integrals through a dip of E². Fewer rows: the truth's own integrals are dear there.
    for name, fn in (("comoving_distance", TB.comoving_distance), ("lookback_time", TB.lookback_time)):
        add(f"background.{name}.loitering", model_c(getattr(MB, name)), truth_c(fn), E_IN + (H, H0), loitering, cost=25)
        add(f"background.{name}.zero", model_c(getattr(MB, name)), truth_c(fn), E_IN + (H, H0), beside_a_zero, cost=60)
        add(f"background.{name}.hump", model_c(getattr(MB, name)), truth_c(fn), E_IN + (H, H0), hump, cost=60)
    add("background.age_of_universe.hump", model_c(MB.age_of_universe), truth_c(TB.age_of_universe), E_IN + (H0,), hump, cost=60)
    add("background.age_of_universe.loitering", model_c(MB.age_of_universe), truth_c(TB.age_of_universe), E_IN + (H0,),
        lambda r: (0.0, *loitering(r)[1:]), cost=25)
    add("background.age_of_universe.far", model_c(MB.age_of_universe), truth_c(TB.age_of_universe), E_IN + (H0,), far_or_alone, cost=12)
    return out


def far_or_alone(r):
    """The age where E² itself would overflow, or where dark energy is all there is and its density is all but constant."""
    if r.random() < 0.5:
        return lg(r, 1e60, 1e140), *r.choice((PLANCK, WMAP, record((0.7, 1.0, 0.04, 0.0, 0.0, 0.965, 0.811, -1.0, 0.0, 2.7255))))
    slope, wa = lg(r, 1e-6, 1.0), r.choice((0.0, 0.0, r.uniform(-1.0, 1.0)))
    return r.choice((0.0, lg(r, 1e-3, 1e3), lg(r, 1e60, 1e134))), *record((0.7, 0.0, 0.0, 0.0, 0.0, 0.965, 0.811, -1.0 + slope - wa, wa, 2.7255))


def window_x(r):
    """(x,) for a window: where the series and the closed form meet, below and far above them, both signs."""
    return (r.choice((r.uniform(0.0, 4.0), lg(r, 1e-8, 0.2), r.uniform(1.5, 2.5), lg(r, 0.2, 200.0), lg(r, 1e-300, 1e-8),
                      lg(r, 200.0, 1e8))) * r.choice((1.0, 1.0, -1.0)),)


def window_cases():
    x_sample = window_x
    edges = [(x,) for x in (0.0, 0.1, math.nextafter(0.1, 0), MC.TOPHAT_SWITCH, math.nextafter(MC.TOPHAT_SWITCH, 0), 1.0, 4.4934094579)]
    return [
        Case("cosmology.window_tophat", x_sample, lambda x: MC.window(MC.TOPHAT, x), TB.tophat, edges=edges,
             old=lambda x: MC.window_101(MC.TOPHAT, x)),
        Case("cosmology.window_gaussian", x_sample, lambda x: MC.window(MC.GAUSSIAN, x), TB.gaussian),
        Case("power_spectrum.tophat_window_deriv", x_sample, MC.tophat_window_deriv, TB.tophat_deriv, edges=edges,
             old=MC.tophat_window_deriv_101),
    ]


def record_cases():
    def draw(r):
        p = primaries(r)
        return p[0], p[1], p[3], p[4]
    return [
        Case("cosmology.from_valid_params", draw,
             lambda h, om, ok, orad: tuple(MC.from_valid_params(h, om, 0.0, ok, orad, 0.965, 0.811, -1.0, 0.0, 2.7255))[10:],
             lambda h, om, ok, orad: TB.derived(h, om, ok, orad), "rrr"),
    ]


# ── linear power and halos (4b) ─────────────────────────────────────────────────────────────────────────────────────

def matter(r):
    """Primaries with matter: Ω_m from 0.05 to 1, Ω_b up to 0.1 and 0 and Ω_m at the edges, n_s and σ₈ around and far from the
    presets, T₀ at the presets' and elsewhere."""
    p = list(primaries(r))
    p[0] = r.choice((0.674, 0.6932, r.uniform(0.5, 0.9), lg(r, 0.3, 1.5)))
    p[1] = r.choice((0.315, 0.2865, r.uniform(0.05, 1.0)))
    p[2] = r.choice((0.049, r.uniform(0.0, min(p[1], 0.1)), 0.0, p[1]))
    p[5] = r.choice((0.965, 0.9608, r.uniform(0.8, 1.2), r.uniform(-1.0, 3.0)))
    p[6] = r.choice((0.811, 0.82, r.uniform(0.6, 1.0)))
    p[9] = r.choice((2.7255, 2.72548, r.uniform(2.0, 3.5)))
    return p


def cosmo_matter(r, z):
    for _ in range(1000):
        f = record(matter(r))
        if physical(f, max(z, 0.0), min(z, 0.0)):
            return f
    raise RuntimeError("no physical cosmology drawn")


def radius(r):
    return r.choice((8.0, r.uniform(1.0, 20.0), lg(r, 0.01, 300.0), lg(r, 0.01, 300.0), 0.01, 300.0))


def redshift_low(r):
    return r.choice((0.0, 0.0, r.uniform(0.0, 3.0), lg(r, 1e-6, 10.0)))


SHAPE = (OM, OB, H, TC, NS)                               # what Δ² reads
POWER_IN = SHAPE + (S8,) + E_IN[1:]                       # and A_s and D(z)


def cosmo_args(draw):
    def sample(r):
        lead = draw(r)
        z = lead[1] if len(lead) > 1 else 0.0
        return (*lead, *cosmo_matter(r, z))
    return sample


def with_c(fn, lead):
    return lambda *a: fn(*a[:lead], MC.Cosmology(*a[lead:]))


def truth_with_c(fn, lead):
    return lambda *a: fn(*a[:lead], TB.Cosmo(a[lead:]))


def shifted(moved, lead):
    """The cosmology's places after `lead` leading arguments (a case's own arguments come first)."""
    return tuple(range(lead)) + tuple(lead - 1 + m for m in moved)


def _old_g(fn):
    def call(*a):
        MP.OLD_G = True
        try:
            return fn(*a)
        finally:
            MP.OLD_G = False
    return call


def power_cases():
    out = []
    pk = lambda r: (lg(r, 1e-5, 1e3), r.uniform(0.05, 1.0), 0.0, 0.0)  # noqa: E731

    def tf_args(r):
        k, om, _, _ = pk(r)
        return k, om, r.choice((0.049, r.uniform(0.0, min(om, 0.1)), 0.0, om)), r.choice((0.674, r.uniform(0.5, 0.9), lg(r, 0.3, 1.5)))
    t0 = MP.T_CMB_DEFAULT
    out.append(Case("power.transfer_function_eh", tf_args, MP.transfer_function_eh,
                    lambda k, om, ob, h: TP.no_wiggle(k, om, ob, h, TR.Real(t0))))
    out.append(Case("power.transfer_function_eh_wiggle", tf_args, MP.transfer_function_eh_wiggle,
                    lambda k, om, ob, h: TP.wiggle(k, om, ob, h, TR.Real(t0)), old=_old_g(MP.transfer_function_eh_wiggle)))
    out.append(Case("power.transfer_function_eh_wiggle.little_matter",
                    lambda r: (lambda om: (lg(r, 1e-5, 1e3), om, om * r.uniform(0.01, 0.2), r.uniform(0.3, 0.9)))(lg(r, 1e-5, 0.05)),
                    MP.transfer_function_eh_wiggle, lambda k, om, ob, h: TP.wiggle(k, om, ob, h, TR.Real(t0))))      # R29
    out.append(Case("power.primordial_power", cosmo_args(lambda r: (lg(r, 1e-5, 1e3),)), with_c(MP.primordial_power, 1),
                    truth_with_c(lambda k, c: TR.power(k, c.n_s), 1), moved=shifted((NS,), 1)))
    aspl = lambda c: TP.a_s(c)  # noqa: E731
    out.append(Case("power.power_spectrum_amplitude", lambda r: cosmo_matter(r, 0.0),
                    lambda *f: MP.power_spectrum_amplitude(MC.Cosmology(*f)), lambda *f: aspl(TB.Cosmo(f)), cost=20,
                    moved=tuple(m - 1 for m in SHAPE + (S8,)), old=lambda *f: MP.power_spectrum_amplitude(MC.Cosmology(*f), True),
                    loose=True))

    def lin_truth(k, z, c):
        t = TP.no_wiggle(k, c.omega_m, c.omega_b, c.h, c.t_cmb)
        d = TB.growth_factor_w(z, c)
        return TP.a_s(c) * TR.power(k, c.n_s) * t * t * d * d
    out.append(Case("power.linear_power_spectrum", cosmo_args(lambda r: (lg(r, 1e-5, 1e3), redshift_low(r))),
                    with_c(MP.linear_power_spectrum, 2), truth_with_c(lin_truth, 2), cost=20, moved=shifted(POWER_IN, 2),
                    old=with_c(lambda k, z, c: MP.linear_power_spectrum(k, z, c, True), 2), loose=True))
    for name, filt in (("sigma_r_tophat", MC.TOPHAT), ("sigma_r_gaussian", MC.GAUSSIAN), ("sigma_r_sharp_k", MC.SHARP_K)):
        out.append(Case(f"power.{name}", cosmo_args(lambda r: (radius(r), redshift_low(r))),
                        with_c(lambda r_, z, c, f=filt: MP.sigma_r_filter(r_, z, c, f), 2),
                        truth_with_c(lambda r_, z, c, f=filt: TR.sqrt(TP.a_s(c) * TP.sigma2_raw(r_, c, f)) * TB.growth_factor_w(z, c), 2),
                        cost=30, moved=shifted(POWER_IN, 2),
                        old=with_c(lambda r_, z, c, f=filt: MP.sigma_r_filter(r_, z, c, f, True), 2), loose=True))
    out.append(Case("power.sigma_and_log_slope", cosmo_args(lambda r: (radius(r), redshift_low(r))),
                    with_c(MP.sigma_and_log_slope, 2), truth_with_c(lambda r_, z, c: (TH.sigma(r_, z, c), TH.slope(r_, c)), 2),
                    "rr", cost=40, moved=shifted(POWER_IN, 2),
                    old=with_c(lambda r_, z, c: MP.sigma_and_log_slope(r_, z, c, True), 2), loose=True))
    # R26: n_s from −2.8, near which the truth's own integral still converges, to −1, where `matter` begins.
    out.append(Case("power.power_spectrum_amplitude.steep", steep, lambda *f: MP.power_spectrum_amplitude(MC.Cosmology(*f)),
                    lambda *f: aspl(TB.Cosmo(f)), cost=50, moved=tuple(m - 1 for m in SHAPE + (S8,))))
    out.append(Case("power.sigma_and_log_slope.steep", lambda r: (radius(r), 0.0, *steep(r)), with_c(MP.sigma_and_log_slope, 2),
                    truth_with_c(lambda r_, z, c: (TH.sigma(r_, z, c), TH.slope(r_, c)), 2), "rr", cost=50, moved=shifted(POWER_IN, 2)))
    out.append(Case("power.sigma_and_log_slope.far", lambda r: far_radius(r, 1e6), with_c(MP.sigma_and_log_slope, 2),
                    truth_with_c(lambda r_, z, c: (TH.sigma(r_, z, c), TH.slope(r_, c)), 2), "rr", cost=50, moved=shifted(POWER_IN, 2), loose=True))
    for name, filt in (("sigma_r_tophat", MC.TOPHAT), ("sigma_r_gaussian", MC.GAUSSIAN), ("sigma_r_sharp_k", MC.SHARP_K)):
        out.append(Case(f"power.{name}.far", lambda r: far_radius(r, 1e50),
                        with_c(lambda r_, z, c, f=filt: MP.sigma_r_filter(r_, z, c, f), 2),
                        truth_with_c(lambda r_, z, c, f=filt: TR.sqrt(TP.a_s(c) * TP.sigma2_raw(r_, c, f)) * TB.growth_factor_w(z, c), 2),
                        cost=50, moved=shifted(POWER_IN, 2), loose=True))
    for name, filt in (("sigma_r_gaussian", MC.GAUSSIAN), ("sigma_r_sharp_k", MC.SHARP_K)):
        out.append(Case(f"power.{name}.steep", lambda r: (radius(r), 0.0, *steep(r)),
                        with_c(lambda r_, z, c, f=filt: MP.sigma_r_filter(r_, z, c, f), 2),
                        truth_with_c(lambda r_, z, c, f=filt: TR.sqrt(TP.a_s(c) * TP.sigma2_raw(r_, c, f)) * TB.growth_factor_w(z, c), 2),
                        cost=50, moved=shifted(POWER_IN, 2)))
    return out


def schechter_far(r):
    """Any slope, up to where the count leaves an f64: x^(α+1) or e^(−x) alone leaves it sooner (R33)."""
    alpha = r.choice((r.uniform(-30.0, -1.9), r.uniform(0.5, 170.0)))
    return r.uniform(8.0, 13.9 if alpha > 100.0 else 13.4), 10.65, 4.5e-3, alpha


def far_radius(r, most):
    """A radius far outside the mass functions', and an n_s from all of the top hat's range (R35). σ is held to its truth up to R = 1e50.
    Its slope is past K from about 1e12, and 1.5e-14 off at 1e43: a rounding of ln k, near −100 there, is 1e-14 of k^(3+n_s), and no
    input's own rounding moves the slope by as much."""
    f = list(cosmo_matter(r, 0.0))
    f[5] = r.uniform(-2.8, 4.0)
    return (r.choice((lg(r, 1e3, most), lg(r, most * 1e-4, most), lg(r, 1e-8, 1e-2))), 0.0, *f)


def little_matter(r):
    """Matter so thin that T(k) turns below the least k of Halofit's usual mesh, and a spectrum that still has a nonlinear scale (R34)."""
    om = lg(r, 1e-10, 1e-5)
    c = MC.new(r.uniform(0.6, 0.8), om, r.uniform(0.0, 0.2) * om, 0.0, 0.0, r.uniform(0.6, 1.2), r.uniform(0.6, 1.2), -1.0, 0.0, 2.7255)
    return (lg(r, 1e-3, 30.0), 0.0, *c)


def steep(r):
    """A cosmology whose n_s is between −2.8 and −1."""
    f = list(cosmo_matter(r, 0.0))
    f[5] = r.uniform(-2.8, -1.0)
    return tuple(f)


def mass(r):
    return r.choice((1e12, 1e15, lg(r, 1e8, 1e16), lg(r, 1e10, 1e15)))


def halo_cases():
    out = []
    nfw_args = lambda r: (r.choice((lg(r, 1e-12, 1e3), lg(r, 0.01, 10.0), lg(r, 1e-300, 1e-12))) * 20.0, lg(r, 1e5, 1e9), 20.0)  # noqa: E731
    for name in ("nfw_density", "nfw_enclosed_mass", "nfw_circular_velocity"):
        m = getattr(MH, name)
        old = (lambda *a, m=m: m(*a, old=True)) if name != "nfw_density" else None
        out.append(Case(f"halo.{name}", nfw_args, m, getattr(TH, name), old=old,
                        edges=[(x * 20.0, 1e7, 20.0) for x in (MH.NFW_SERIES_BELOW, math.nextafter(MH.NFW_SERIES_BELOW, 0), 4e-8, 0.01)]))
    lead_m = cosmo_args(lambda r: (mass(r),))
    for name, truth in (("virial_radius", TH.virial_radius), ("concentration_dutton_maccio", TH.concentration),
                        ("lagrangian_radius", TH.lagrangian_radius)):
        out.append(Case(f"halo.{name}", lead_m, with_c(getattr(MH, name), 1), truth_with_c(truth, 1)))
    lead_mz = cosmo_args(lambda r: (mass(r), redshift_low(r)))
    for name, truth, kinds in (("peak_height", TH.peak_height, "r"), ("press_schechter_dndlnm", TH.press_schechter, "r"),
                               ("sheth_tormen_dndlnm", TH.sheth_tormen, "r"), ("tinker08_dndlnm", TH.tinker08, "r"),
                               ("bias_mo_white", TH.bias_mo_white, "r"), ("bias_sheth_tormen", TH.bias_sheth_tormen, "r"),
                               ("bias_tinker10", TH.bias_tinker10, "r")):
        m = getattr(MH, name)
        out.append(Case(f"halo.{name}", lead_mz, with_c(m, 2), truth_with_c(truth, 2), kinds, cost=40,
                        moved=shifted(POWER_IN, 2), old=with_c(lambda a, b, c, m=m: m(a, b, c, True), 2), loose=True))
    out.append(Case("halo.mass_accretion_wechsler", lambda r: (mass(r), redshift_low(r), r.uniform(0.1, 3.0)),
                    MH.mass_accretion_wechsler, lambda m, z, a: m * TR.exp(-a * z)))
    out.append(Case("halo.accretion_rate_from_concentration", lambda r: (lg(r, 1.0, 40.0),), MH.accretion_rate_from_concentration,
                    lambda c: TR.Real("8.2") / c))
    out.append(Case("halo.mass_accretion_mcbride", lambda r: (mass(r), redshift_low(r), r.uniform(-1.0, 1.0), r.uniform(0.1, 2.0)),
                    MH.mass_accretion_mcbride, lambda m, z, b, g: m * TR.power(1 + z, b) * TR.exp(-g * z)))
    smf = lambda r: (r.uniform(6.0, 13.0), r.choice((10.65, r.uniform(10.0, 11.5))), r.choice((4.5e-3, lg(r, 1e-4, 1e-2))),  # noqa: E731
                     r.choice((-1.2, r.uniform(-1.9, 0.5))))
    out.append(Case("halo.schechter_smf", smf, MH.schechter_smf, TH.schechter_smf))
    out.append(Case("halo.schechter_cumulative", smf, MH.schechter_cumulative, TH.schechter_cumulative,
                    old=lambda *a: MH.schechter_cumulative(*a, old=True),
                    edges=[(lm, 10.65, 4.5e-3, -1.2) for lm in (6.0, 10.0, 12.0, 13.0, 14.0, 14.6)]))
    out.append(Case("halo.schechter_cumulative.far", schechter_far, MH.schechter_cumulative, TH.schechter_cumulative))      # R33
    out.append(Case("halo.schechter_smf.far", schechter_far, MH.schechter_smf, TH.schechter_smf))

    def sham_args(r):
        """Halos rare enough to match a galaxy above 1e6 M_sun, up to the 1e16 that SHAM refuses."""
        z = r.choice((0.0, r.uniform(0.0, 2.0), r.uniform(2.0, 8.0)))
        _, log_m0, phi, alpha = smf(r)
        return (r.choice((1e12, lg(r, 3e11, 9.9e15), lg(r, 1e15, 9.9e15))), z, log_m0, phi, max(alpha, -1.7), *cosmo_matter(r, z))
    # An exact n(>M) is two hundred mass functions, so a row moves the inputs that need no other one: M and the Schechter ones.
    out.append(Case("halo.sham_stellar_mass", sham_args, lambda m, z, a, b, g, *f: MH.sham_stellar_mass(m, z, a, b, g, MC.Cosmology(*f)),
                    lambda m, z, a, b, g, *f: TH.sham_stellar_mass(m, z, a, b, g, TB.Cosmo(f)), cost=250, moved=(0, 2, 3, 4),
                    old=lambda m, z, a, b, g, *f: MH.sham_stellar_mass(m, z, a, b, g, MC.Cosmology(*f), True)))
    return out


# ── the web, galaxies and the Sachs-Wolfe effects (4c) ──────────────────────────────────────────────────────────────

def sersic_far(r):
    """(r, R_e, n) for an n above 20, or so small that b_n leaves an f64's range, and there half the radii near √2 R_e, where the profile
    falls from 1 to 0 (R30)."""
    if r.random() < 0.5:
        return lg(r, 1e-3, 30.0) * 5.0, 5.0, lg(r, 20.0, 1e18)
    n = lg(r, 1e-9, 2e-3)
    return 5.0 * r.choice((lg(r, 0.01, 100.0), math.exp(0.5 * math.log(2.0) + n * r.uniform(-8.0, 4.0)))), 5.0, n


def web_cases():
    sgn = lambda r: r.choice((-1.0, 1.0))  # noqa: E731
    out = [
        Case("web.void_radius_mpc", lambda r: (lg(r, 1e-6, 1e9),), MW.void_radius_mpc, TW.void_radius),
        Case("web.density_contrast", lambda r: (lg(r, 1e-3, 1e3), r.choice((lg(r, 1e-3, 1e3), 1.0))), MW.density_contrast,
             lambda rho, m: (rho - m) / m),
        Case("web.two_point_correlation_power_law", lambda r: (lg(r, 0.01, 200.0), r.choice((5.0, lg(r, 1.0, 20.0))),
                                                               r.choice((1.8, r.uniform(1.0, 2.5)))),
             MW.two_point_correlation_power_law, lambda x, r0, g: TR.power(r0 / x, g)),
        Case("web.void_density_profile_hsw", lambda r: (lg(r, 0.01, 200.0), r.uniform(5.0, 40.0), r.uniform(-0.9, -0.3), r.uniform(0.5, 4.0),
                                                        r.uniform(4.0, 12.0), r.uniform(5.0, 40.0)), MW.void_density_profile_hsw,
             lambda x, rv, dc, a, b, rs: dc * (1 - TR.power(x / rs, a)) / (1 + TR.power(x / rv, b))),
        Case("web.filamentarity", lambda r: (lambda s: tuple(s * r.uniform(-5.0, 5.0) for _ in range(3)))(r.choice((1.0, 1.0, lg(r, 1e-60, 1e60)))),
             lambda a, b, c: MW.filamentarity((a, b, c)),
             TW.filamentarity),
        Case("web.minkowski_functionals", lambda r: (r.choice((r.uniform(-4.0, 4.0), sgn(r) * lg(r, 1e-6, 30.0), 1.0, -1.0)),
                                                     lg(r, 0.01, 10.0), lg(r, 0.01, 10.0)),
             MW.minkowski_functionals, TW.minkowski, "rrrr"),
        Case("web.void_abundance_svdw", cosmo_args(lambda r: (r.choice((10.0, lg(r, 1.0, 100.0))), redshift_low(r))),
             with_c(MW.void_abundance_svdw, 2), truth_with_c(TW.void_abundance, 2), cost=40, moved=shifted(POWER_IN, 2),
             old=with_c(lambda a, b, c: MW.void_abundance_svdw(a, b, c, True), 2), loose=True),
    ]
    n_draw = lambda r: r.choice((r.uniform(0.5, 10.0), lg(r, 0.05, 1.0), lg(r, 1e-3, 0.05), lg(r, 1.0, 20.0), 1.0, 4.0))  # noqa: E731
    out += [
        Case("galaxy.sersic_b", lambda r: (n_draw(r),), MW.sersic_b, TW.sersic_b, old=MW.sersic_b_101, cost=4,
             edges=[(n,) for n in (0.05, 0.058, 0.5, 1.0, math.nextafter(1.0, 0), 4.0, 10.0)]),
        Case("galaxy.sersic_profile", lambda r: (r.choice((lg(r, 1e-3, 1.0), lg(r, 1.0, 20.0), 1.0)) * 5.0, 5.0, n_draw(r)),
             MW.sersic_profile, TW.sersic_profile, old=lambda *a: MW.sersic_profile(*a, old=True), cost=4),
        Case("galaxy.sersic_profile.far", sersic_far, MW.sersic_profile, TW.sersic_profile, cost=2),
        Case("galaxy.faber_jackson_ratio", lambda r: (lg(r, 50.0, 500.0), lg(r, 50.0, 500.0)), MW.faber_jackson_ratio,
             lambda s, s0: (s / s0) ** 4),
        Case("galaxy.tully_fisher_ratio", lambda r: (lg(r, 50.0, 500.0), lg(r, 50.0, 500.0), r.uniform(2.5, 5.0)), MW.tully_fisher_ratio,
             lambda v, v0, a: TR.power(v / v0, a)),
        Case("galaxy.mass_metallicity_tremonti", lambda r: (r.uniform(7.0, 12.5),), MW.mass_metallicity_tremonti,
             lambda x: TR.Real("-1.492") + TR.Real("1.847") * x - TR.Real("0.08026") * x * x),
        Case("galaxy.mass_metallicity_z", lambda r: (r.uniform(7.0, 12.5), r.uniform(0.0, 4.0)), MW.mass_metallicity_z,
             lambda x, z: TR.Real("-1.492") + TR.Real("1.847") * x - TR.Real("0.08026") * x * x - TR.Real("0.3") * z),
        Case("galaxy.sfr_density_madau_dickinson", lambda r: (r.choice((r.uniform(0.0, 10.0), lg(r, 1e-8, 1.0), lg(r, 10.0, 1e3), lg(r, 1e3, 1e100))),),
             MW.sfr_density_madau_dickinson, TW.sfr),
        Case("galaxy.stellar_mass_density", with_z(lambda r: r.choice((0.0, r.uniform(0.0, 10.0), lg(r, 1e-6, 9.9)))),
             model_c(MW.stellar_mass_density), truth_c(TW.stellar_mass_density), moved=E_IN + (H0,), cost=12,
             old=model_c(MW.stellar_mass_density, old=True)),
        Case("galaxy.stellar_mass_density.loitering", lambda r: (0.0, *loitering(r)[1:]), model_c(MW.stellar_mass_density),
             truth_c(TW.stellar_mass_density), moved=E_IN + (H0,), cost=25),
        Case("background.sachs_wolfe", lambda r: (r.uniform(-1e-4, 1e-4),), MB.sachs_wolfe, lambda p: p / 3),
    ]

    def isw_args(r):
        a = r.choice((0.0, r.uniform(0.0, 3.0), lg(r, 1e-6, 10.0), r.uniform(9.0, 13.0)))
        b = a + r.choice((r.uniform(0.0, 3.0), lg(r, 1e-12, 1.0), lg(r, 1.0, 1e4), math.ulp(max(a, 1e-300))))
        if not b > a:
            b = math.nextafter(a, math.inf)
        return (a, b, *cosmo_matter(r, b))                 # D(z) needs matter
    out.append(Case("background.integrated_sachs_wolfe", isw_args, lambda a, b, *f: MB.integrated_sachs_wolfe(a, b, MC.Cosmology(*f)),
                    lambda a, b, *f: TB.integrated_sachs_wolfe(a, b, TB.Cosmo(f)), moved=(0, 1) + tuple(m + 1 for m in E_IN[1:]), cost=2,
                    old=lambda a, b, *f: MB.integrated_sachs_wolfe(a, b, MC.Cosmology(*f), True)))
    out.append(Case("power.halofit_nl", cosmo_args(lambda r: (r.choice((0.1, lg(r, 1e-3, 30.0), lg(r, 0.01, 3.0))), redshift_low(r))),
                    with_c(MP.halofit_nl, 2), truth_with_c(TP.halofit, 2), cost=60, moved=shifted(POWER_IN, 2),
                    old=with_c(lambda k, z, c: MP.halofit_nl(k, z, c, True), 2), loose=True))
    out.append(Case("power.halofit_nl.little", little_matter, with_c(MP.halofit_nl, 2), truth_with_c(TP.halofit, 2), cost=60,
                    moved=shifted(POWER_IN, 2), loose=True))
    out.append(Case("power.halofit_nl.steep", lambda r: (lg(r, 1e-3, 30.0), 0.0, *steep(r)), with_c(MP.halofit_nl, 2), truth_with_c(TP.halofit, 2),
                    cost=60, moved=shifted(POWER_IN, 2)))
    out.append(Case("background.integrated_sachs_wolfe.loitering", isw_loitering, lambda a, b, *f: MB.integrated_sachs_wolfe(a, b, MC.Cosmology(*f)),
                    lambda a, b, *f: TB.integrated_sachs_wolfe(a, b, TB.Cosmo(f)), moved=(0, 1) + tuple(m + 1 for m in E_IN[1:]), cost=4))
    for name, args in (("", limber_args), (".loitering", limber_loitering)):
        out.append(limber_case("power.angular_power_spectrum_limber" + name, args))
    return out


def isw_loitering(r):
    """Two redshifts on either side of a dip of E², or close together in it."""
    z, *f = loitering(r)
    a = r.choice((0.0, z * r.random(), lg(r, 1e-3, 1.0) * z))
    return a, max(r.choice((z, a + 1e-9 * (1.0 + a), 1.5 * a + 0.1)), math.nextafter(a, math.inf)), *f


def limber_args(r):
    while True:
        f = cosmo_matter(r, 6.0)
        if f[5] <= 2.75:                                    # C_l diverges at n_s = 3; from about 2.83 the port refuses it
            tiny = lg(r, 1e-120, 1e-2) if f[5] <= 1.9 else 1.0   # above, k^n_s overflows sooner for a tiny z_max
            return r.choice((1, 10, 100, r.randint(2, 2000))), r.choice((1.0, 5.0, r.uniform(0.1, 6.0), tiny)), *f


def least_den(c, top):
    """The least of the growth fit's denominator G over ln(1 + z) from 0 to `top`, and the z it is at; −1 where E² is not positive."""
    lo, hi, best = 0.0, top, (math.inf, 0.0)
    for _ in range(3):
        for k in range(201):
            u = lo + (hi - lo) * k / 200
            m = MB.matter_shares(math.expm1(u), c)
            if m[3] <= 0.0:
                return -1.0, math.expm1(u)
            best = min(best, (MB.growth_den(*m), u))
        w = (hi - lo) / 200
        lo, hi = max(0.0, best[1] - w), min(top, best[1] + w)
    return best[0], math.expm1(best[1])


def grazing(om, least):
    """(z, a closed ΛCDM universe) in which the growth fit's denominator has its least value, `least`, at z: by bisection in Ω_k. Below 0
    the fit has a pole."""
    lo, hi = 0.0, -5.0
    for _ in range(60):
        mid = (lo + hi) / 2.0
        c = MC.new(0.7, om, 0.1 * om, mid, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7255)
        lo, hi = (mid, hi) if least_den(c, 3.4)[0] > least else (lo, mid)
    c = MC.new(0.7, om, 0.1 * om, lo, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7255)
    return least_den(c, 3.4)[1], tuple(c)


def limber_loitering(r):
    """A universe that slows down, but in which the growth fit's denominator stays positive: by 0.05 at least, or in one row of four by
    0.002 to 0.05 (about 2.5 is usual); with a tenth of its matter baryons, since the transfer function has no value for nothing but
    baryons in so little matter."""
    if r.random() < 0.25:
        z, f = grazing(lg(r, 0.005, 0.04), lg(r, 0.002, 0.05))
        return r.choice((1, 10, 100, r.randint(2, 2000))), (z + 0.1) * r.choice((1.0, 1.5, 3.0)), *f
    while True:
        z, *f = loitering(r)
        f[2] = 0.1 * f[1]
        if least_den(MC.Cosmology(*f), math.log1p(z))[0] > 0.05:
            return r.choice((1, 10, 100, r.randint(2, 2000))), z, *f


def limber_case(name, args):
    return Case(name, args,
                lambda l, zm, *f: MP.angular_power_spectrum_limber(l, zm, MC.Cosmology(*f)),
                lambda l, zm, *f: TP.limber(l, zm, TB.Cosmo(f)), cost=200, moved=(1,) + tuple(m + 1 for m in POWER_IN),
                old=lambda l, zm, *f: MP.angular_power_spectrum_limber(l, zm, MC.Cosmology(*f), True), loose=True)


# ── the bridge to falak (ADR 009) ───────────────────────────────────────────────────────────────────────────────────

def direction(r):
    """A unit vector, one in five along an axis."""
    if r.random() < 0.2:
        return r.choice(((1.0, 0.0, 0.0), (0.0, -1.0, 0.0), (0.0, 0.0, 1.0)))
    while True:
        v = [r.uniform(-1.0, 1.0) for _ in range(3)]
        n = math.sqrt(sum(c * c for c in v))
        if 0.01 < n <= 1.0:
            return tuple(c / n for c in v)


def orbital_halo_args(r):
    """A mass, scale radius and concentration, on both sides of the series' switch; an edge, or none; and Ω_Λ and H₀."""
    r_s = lg(r, 0.5, 1000.0)
    c = with_lambda(r)
    return lg(r, 1e8, 1e16), r_s, r.choice((lg(r, 3.0, 40.0), lg(r, 0.01, 1.0))), r.choice((0.0, r_s * lg(r, 0.1, 100.0))), c[OL - 1], c[H0 - 1]


def orbital_any_halo_args(r):
    """The same, and in one of four a mass and a concentration so small that the square of the latter underflows."""
    args = orbital_halo_args(r)
    return args if r.random() < 0.75 else (lg(r, 1e-60, 1e-40), args[1], lg(r, 1e-161, 1e-140), *args[3:])


def with_lambda(r):
    """A cosmology whose dark energy is a constant that pushes."""
    while True:
        p = list(primaries(r))
        p[7:9] = [-1.0, 0.0]
        c = record(p)
        if c[OL - 1] >= 0.0:
            return c


def orbital_halo(m, r_s, conc, edge, omega_lambda, h0):
    return MO.orbital_halo((m, 0.0, r_s, conc), edge, 1, MC.planck2018()._replace(omega_lambda=omega_lambda, h0_si=h0))


def a_halo(r):
    """A halo's record: with a push in half of them."""
    h = orbital_halo(*orbital_halo_args(r))
    return h if r.random() < 0.5 else h._replace(push_per_s2=0.0)


def orbital_place(r, h):
    """A place about a halo: from deep in its cusp to far outside, beside its edge, where dark energy balances it, or a stone's throw out."""
    far = [h.r_s_m * lg(r, 1e-6, 1e3), h.r_s_m * lg(r, 0.01, 30.0), lg(r, 1e-9, 1e12)]
    if h.r_edge_m > 0.0:
        far.append(h.r_edge_m * (1.0 + r.choice((-1.0, 1.0)) * lg(r, 1e-16, 1e-3)))
    if h.push_per_s2 > 0.0:
        far.append((h.mu_s_m3_s2 / h.push_per_s2) ** (1 / 3) * r.uniform(0.5, 3.0))
    d = r.choice(far)
    return tuple(d * c for c in direction(r))


def orbital_state(r):
    """(a halo, a mass at its centre, a state about it, a step): from a ten-thousandth of the time the orbit takes there to all of it."""
    h = a_halo(r)
    d = h.r_s_m * lg(r, 0.01, 30.0)
    mu = r.choice((1.0, lg(r, 1e18, 1e31)))
    a = math.sqrt(sum(c * c for c in MO.pull(h._replace(push_per_s2=0.0), (d, 0.0, 0.0)))) + mu / (d * d)
    speed = math.sqrt(a * d) * r.uniform(0.1, 1.5)
    return (*h, mu, *(d * c for c in direction(r)), *(speed * c for c in direction(r)), r.choice((-1.0, 1.0)) * math.sqrt(d / a) * lg(r, 1e-4, 1.0))


def orbital_cases():
    halo = MO.Halo
    return [
        Case("orbital.halo", orbital_any_halo_args, orbital_halo, TO.halo, "rrrr"),
        Case("orbital.pull", lambda r: (lambda h: (*h, *orbital_place(r, h)))(a_halo(r)), lambda *c: MO.pull(halo(*c[:4]), c[4:]), TO.pull, "rrr"),
        Case("orbital.step", orbital_state, lambda *c: MO.step(halo(*c[:4]), c[4], c[5:11], c[11]), TO.step, "rrrrrr", 2)]


# ── the bridge to tara (ADR 010) ────────────────────────────────────────────────────────────────────────────────────

def metallicity(r):
    return r.choice((lg(r, 0.0001, 0.03), lg(r, 0.0001, 0.03), 0.0001, 0.001, 0.02, 0.03))


def a_time(r, draw=cosmo):
    """(z, a higher redshift, a cosmology)."""
    z = r.choice((0.0, r.uniform(0.0, 3.0), lg(r, 1e-6, 1.0), lg(r, 1.0, 8.0)))
    z_form = r.choice((10.0, z + (1.0 + z) * lg(r, 3e-4, 30.0), z + lg(r, 0.1, 1000.0)))
    return z, z_form, *draw(r, z_form, z)


def uneven(r):
    """(z, a cosmology) whose expansion pauses before z, or that dark energy all but stops the clock of for a while: the core's two hard kinds."""
    return loitering(r) if r.random() < 0.5 else hump(r)


def soon(r):
    """A redshift near 0 and not 0, where 1/(1 + z) is rounded and a hump at its steepest."""
    return lg(r, 1e-8, 0.3)


def an_uneven_time(r):
    end, *f = uneven(r)
    return r.choice((end * r.random(), min(soon(r), 0.9 * end))), end, *f


def an_uneven_moment(r):
    """(the age of the universe in millions of years, a redshift, a cosmology), as a_moment's."""
    while True:
        (end, *f), z = uneven(r), soon(r)
        z = r.choice((0.0, z, z, end))
        try:
            return 1000.0 * MB.age_of_universe(z, MC.Cosmology(*f)), z, *f
        except MS.N.BrahmandaError:
            continue


def stellar_turnoff_args(r, time=a_time):
    """Two redshifts, a metallicity and a cosmology between which some star's main sequence ends."""
    while True:
        z, z_form, *f = time(r)
        args = z, z_form, metallicity(r), *f
        try:
            stellar_turnoff(*args)
        except MS.N.BrahmandaError:
            continue
        return args


def a_moment(r, draw):
    """(the age of the universe in millions of years, a redshift, a cosmology)."""
    while True:
        z = r.choice((0.0, r.uniform(0.0, 3.0), lg(r, 1e-6, 1.0), lg(r, 1.0, 100.0)))
        f = draw(r, z)
        try:
            return 1000.0 * MB.age_of_universe(z, MC.Cosmology(*f)), z, *f
        except MS.N.BrahmandaError:
            continue


def birth_alone(r):
    """A life, a redshift and a universe of dark energy alone, whose age is 1/(q H0) for q = 3 (1 + w0)/2 and whose births go back to any redshift: the
    life is drawn by ln(1 + z) at the birth, up to that of 1e149, or to where a part in 1e10 of the age is left. Nearer the beginning than an f64
    of the life can say, there is no birth to find."""
    f = record((r.uniform(0.5, 1.0), 0.0, 0.0, 0.0, 0.0, 0.965, 0.811, -1.0 + lg(r, 1e-3, 0.3), 0.0, 2.7255))
    c, z = MC.Cosmology(*f), r.choice((0.0, soon(r), r.uniform(0.0, 5.0)))
    q, x = 1.5 * (1.0 + c.w0), math.log1p(z)
    far = x + lg(r, 1e-4, min(343.0 - x, 23.0 / q))
    return (math.exp(-q * x) - math.exp(-q * far)) / (q * c.h0_si * MB.GYR_S) * 1000.0, z, *f


def stellar_birth_args(r, moment=lambda r: a_moment(r, cosmo_age)):
    """A life, a redshift and a cosmology old enough by then: tara's lives, any other, and one that takes all but the first moments."""
    while True:
        age, z, *f = moment(r)
        life = r.choice((r.choice(LIVES), r.choice(LIVES), lg(r, 1.0, 20000.0), age * (1.0 - lg(r, 1e-10, 0.1))))
        if life < age:
            return life, z, *f


LIVES = list(tara_lives.recorded().values())


def stellar_turnoff(z, z_form, metal, *f):
    return MS.turnoff_mass(z, z_form, metal, MC.Cosmology(*f))


# Dark energy at its steepest near today, at redshifts whose 1/(1 + z) is rounded badly: 17 and 35 units off without the clock's slip (ADR 010).
STEEP_TURNOFF = (2.4118265971614368e-08, 0.5473591781690246, 0.0001, *record((0.7, 0.2690884406900731, 0.04, 0.1, 9.2e-5, 0.965, 0.8,
                                                                              72.8699257751136, -75.01102905904435, 2.7255)))
STEEP_BIRTH = (146.9678111843876, 2.3656979258863633e-06, *record((0.7, 0.31820848699522114, 0.04, 0.1, 0.0, 0.965, 0.811, 75.18911672284555,
                                                                    -85.88092864142862, 2.7255)))


def stellar_cases():
    def turnoff(name, args, cost, edges=()):
        return Case(f"stellar.turnoff_mass{name}", args, stellar_turnoff, lambda z, z_form, metal, *f: TS.turnoff_mass(z, z_form, metal, TB.Cosmo(f)),
                    cost=cost, moved=(0, 1, 2, *(n + 2 for n in (*E_IN[1:], H0))), edges=edges)

    def birth(name, args, cost, edges=()):
        return Case(f"stellar.birth_redshift{name}", args, lambda life, z, *f: MS.born(life, z, MC.Cosmology(*f)),
                    lambda life, z, *f: TS.born(life, z, TB.Cosmo(f)), cost=cost, moved=(0, 1, *(n + 1 for n in (*E_IN[1:], H0))), edges=edges)
    return [turnoff("", stellar_turnoff_args, 20), turnoff(".uneven", lambda r: stellar_turnoff_args(r, an_uneven_time), 60, [STEEP_TURNOFF]),
            birth("", stellar_birth_args, 20), birth(".uneven", lambda r: stellar_birth_args(r, an_uneven_moment), 60, [STEEP_BIRTH]),
            birth(".alone", birth_alone, 20)]


CASES = background_cases() + window_cases() + record_cases() + power_cases() + halo_cases() + web_cases() + orbital_cases() + stellar_cases()
