"""What the truth gate runs: for each function of brahmanda, its arguments, the model's call and the truth's (ADR 004).

A case's arguments are flat: floats are inputs, and those named in `moved` are moved by half an ulp to make the input spread (the
others do not enter the function). `kinds` has one letter an output: r a real, s a state that must be equal. `prepare` runs once a
row, on the unmoved arguments, and gives the truth what must not change with them. `old` is 1.0.1's own formula, where the port's
differs, for --old. A cosmology is its record's 13 fields, from the model's from_valid_params, so that a derived field is the
binary64 value the port stores.
"""
import math
from typing import Callable, NamedTuple

from model import background as MB
from model import cosmology as MC

from . import background as TB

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
    return out


def window_cases():
    def x_sample(r):
        return (r.choice((r.uniform(0.0, 4.0), lg(r, 1e-8, 0.2), r.uniform(1.5, 2.5), lg(r, 0.2, 200.0), lg(r, 1e-300, 1e-8),
                          lg(r, 200.0, 1e8))) * r.choice((1.0, 1.0, -1.0)),)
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


CASES = background_cases() + window_cases() + record_cases()
