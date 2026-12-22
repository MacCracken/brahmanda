"""The golden modules of the numeric functions, one a Cyrius file, and the dispatcher that replays them (tests/parity_fns.cyr).

A function is one line of `FNS`: its Rust name, the port's, its golden module (the Cyrius file it is in, D18), what it takes and
gives, its class (port plan §6) and its model. `ins` has a letter an argument: f an f64, i an integer, and C a cosmology, its 13
fields, which the replay makes into a record with an empty A_s cache. `outs` has a letter a value of the result, f or i, after how it
is given: nothing for a returned value, `>` for an out-pointer, and `!` for an out-pointer of a function that can fail, which returns
a code; a refusal's row holds the error's variant and its Display text.

The arguments are the truth gate's own samples where it has them (truth/cases.py), so the formula that a row holds the port to has
been held to the exact value on arguments like it; and `EDGES`, the branch points on both sides, with what no formula makes.
(falak 2.0.1's emit/physics.py.)
"""
import functools
import itertools
import math
import random
from typing import Callable, NamedTuple

import golden as G
from emit import error
from model import background as MB
from model import cosmology as MC
from model import halo as MH
from model import power as MP
from model import web as MW
from model.num import BrahmandaError
from truth import cases as T


# σ² and its slope's integral are kept here, in the emitter alone: σ, its slope, and the halo functions on them take the same radii
# and cosmologies, and each integral is a thousand transcendentals in MPFR.
MP.sigma2_unnormalized = functools.lru_cache(2048)(MP.sigma2_unnormalized)
MP.dsigma2_dlnr_unnormalized = functools.lru_cache(2048)(MP.dsigma2_dlnr_unnormalized)
# And a halo's abundance, a hundred mass functions, for each Schechter function it is matched to.
MH.halo_abundance = functools.lru_cache(64)(MH.halo_abundance)


class Fn(NamedTuple):
    rust: str
    port: str
    module: str
    ins: str
    outs: str
    cls: str
    model: Callable


def same_primaries(a, b):
    """1.0.1's PartialEq for Cosmology: the ten primary fields with `==`."""
    return int(all(x == y for x, y in zip(a[:10], b[:10])))


F13 = "f" * 13
FNS = [
    Fn("cosmology::Cosmology::new", "brahmanda_cosmology_new", "cosmology", "f" * 10, "!" + F13, "B", MC.new),
    Fn("cosmology::Cosmology::planck2018", "brahmanda_cosmology_planck2018", "cosmology", "", ">" + F13, "A", MC.planck2018),
    Fn("cosmology::Cosmology::wmap9", "brahmanda_cosmology_wmap9", "cosmology", "", ">" + F13, "A", MC.wmap9),
    Fn("cosmology::Cosmology::eq", "brahmanda_cosmology_eq", "cosmology", "CC", "i", "A", same_primaries),
    Fn("cosmology::Cosmology::clone", "brahmanda_cosmology_clone", "cosmology", "C", ">" + F13, "A", lambda c: c),
    Fn("cosmology::FilterFunction::window", "brahmanda_filter_window", "cosmology", "if", "f", "C", MC.window),
    Fn("power_spectrum::tophat_window_deriv", "_brahmanda_tophat_window_deriv", "cosmology", "f", "f", "C", MC.tophat_window_deriv),
    *(Fn(f"power_spectrum::{name}", f"brahmanda_{name}", "background", "fC", "!f", cls, getattr(MB, name)) for name, cls in (
        ("dark_energy_eos", "B"), ("dark_energy_density_ratio", "C"), ("hubble_parameter_ratio", "C"), ("growth_factor", "C"),
        ("growth_factor_w", "C"), ("growth_rate", "C"), ("comoving_distance", "Q"), ("luminosity_distance", "Q"),
        ("distance_modulus", "Q"), ("angular_diameter_distance", "Q"), ("comoving_volume_element", "Q"), ("lookback_time", "Q"),
        ("age_of_universe", "Q"))),
    Fn("power_spectrum::log_bend", "_brahmanda_log_bend", "background", "fC", ">ff", "C", MB.log_bend),     # the march's, R25
    Fn("power_spectrum::transfer_function_eh", "brahmanda_transfer_function_eh", "transfer", "ffff", "!f", "C", MP.transfer_function_eh),
    Fn("power_spectrum::transfer_function_eh_wiggle", "brahmanda_transfer_function_eh_wiggle", "transfer", "ffff", "!f", "C",
       MP.transfer_function_eh_wiggle),
    Fn("power_spectrum::EhWiggle::new::G", "_brahmanda_eh_g", "transfer", "f", "f", "C", MP.eh_g),     # Eq. 15's G(y), R22
    Fn("power_spectrum::primordial_power", "brahmanda_primordial_power", "transfer", "fC", "!f", "C", MP.primordial_power),
    Fn("cosmology::Cosmology::power_spectrum_amplitude", "brahmanda_cosmology_power_spectrum_amplitude", "power", "C", "f", "Q",
       MP.power_spectrum_amplitude),
    Fn("power_spectrum::linear_power_spectrum", "brahmanda_linear_power_spectrum", "power", "ffC", "!f", "Q", MP.linear_power_spectrum),
    Fn("power_spectrum::sigma_r", "brahmanda_sigma_r", "power", "ffC", "!f", "Q", MP.sigma_r),
    Fn("power_spectrum::sigma_r_filter", "brahmanda_sigma_r_filter", "power", "ffCi", "!f", "Q", MP.sigma_r_filter),
    Fn("power_spectrum::sigma_and_log_slope", "_brahmanda_sigma_and_log_slope", "power", "ffC", "!ff", "Q", MP.sigma_and_log_slope),
    *(Fn(f"halo::{name}", f"brahmanda_{name}", "halo", ins, "!f", cls, getattr(MH, name)) for name, ins, cls in (
        ("nfw_density", "fff", "B"), ("nfw_enclosed_mass", "fff", "C"), ("nfw_circular_velocity", "fff", "C"),
        ("virial_radius", "fC", "C"), ("concentration_dutton_maccio", "fC", "C"), ("lagrangian_radius", "fC", "C"),
        ("peak_height", "ffC", "Q"), ("mass_accretion_wechsler", "fff", "C"), ("accretion_rate_from_concentration", "f", "B"),
        ("mass_accretion_mcbride", "ffff", "C"))),
    Fn("halo::HaloProperties::from_mass", "brahmanda_halo_properties_from_mass", "halo", "fC", "!ffff", "C", MH.halo_properties),
    Fn("halo::HaloProperties::eq", "brahmanda_halo_properties_eq", "halo", "HH", "i", "A", lambda a, b: int(all(x == y for x, y in zip(a, b)))),
    *(Fn(f"halo::{name}", f"brahmanda_{name}", "mass_function", "ffC", "!f", "Q", getattr(MH, name)) for name in (
        "press_schechter_dndlnm", "bias_mo_white", "sheth_tormen_dndlnm", "bias_sheth_tormen", "tinker08_dndlnm", "bias_tinker10")),
    Fn("halo::tinker08_alpha", "_brahmanda_tinker08_alpha", "mass_function", "f", "f", "C", MH.tinker08_alpha),
    Fn("halo::tinker10_bias_nu", "_brahmanda_tinker10_bias_nu", "mass_function", "ff", "f", "C", MH.tinker10_bias_nu),
    Fn("halo::schechter_smf", "brahmanda_schechter_smf", "sham", "ffff", "!f", "C", MH.schechter_smf),
    Fn("halo::schechter_cumulative", "brahmanda_schechter_cumulative", "sham", "ffff", "!f", "Q", MH.schechter_cumulative),
    Fn("halo::halo_abundance", "_brahmanda_halo_abundance", "sham", "ffC", "!f", "Q", lambda *a: MH.halo_abundance(*a)),
    Fn("halo::sham_stellar_mass", "brahmanda_sham_stellar_mass", "sham", "fffffC", "!f", "D", MH.sham_stellar_mass),
    Fn("cosmic_web::classify_web_environment", "brahmanda_classify_web_environment", "cosmic_web", "Vf", "!i", "A", MW.classify_web_environment),
    Fn("cosmic_web::classify_hessian_morphology", "brahmanda_classify_hessian_morphology", "cosmic_web", "Vf", "!i", "A",
       MW.classify_hessian_morphology),
    Fn("cosmic_web::filamentarity", "brahmanda_filamentarity", "cosmic_web", "V", "!f", "B", MW.filamentarity),
    Fn("cosmic_web::void_radius_mpc", "brahmanda_void_radius_mpc", "cosmic_web", "f", "!f", "C", MW.void_radius_mpc),
    Fn("cosmic_web::density_contrast", "brahmanda_density_contrast", "cosmic_web", "ff", "!f", "B", MW.density_contrast),
    Fn("cosmic_web::two_point_correlation_power_law", "brahmanda_two_point_correlation_power_law", "cosmic_web", "fff", "!f", "C",
       MW.two_point_correlation_power_law),
    Fn("cosmic_web::void_density_profile_hsw", "brahmanda_void_density_profile_hsw", "cosmic_web", "ffffff", "!f", "C",
       MW.void_density_profile_hsw),
    Fn("cosmic_web::svdw_first_crossing", "_brahmanda_svdw_first_crossing", "cosmic_web", "f", "f", "C", MW.svdw_first_crossing),
    Fn("cosmic_web::void_abundance_svdw", "brahmanda_void_abundance_svdw", "cosmic_web", "ffC", "!f", "Q", MW.void_abundance_svdw),
    Fn("cosmic_web::minkowski_functionals", "brahmanda_minkowski_functionals", "cosmic_web", "fff", "!ffff", "C", MW.minkowski_functionals),
    Fn("morphology::sersic_b", "_brahmanda_sersic_b", "morphology", "f", "f", "C", MW.sersic_b),
    *(Fn(f"morphology::{name}", f"brahmanda_{name}", "morphology", ins, "!f", cls, getattr(MW, name)) for name, ins, cls in (
        ("sersic_profile", "fff", "C"), ("faber_jackson_ratio", "ff", "C"), ("tully_fisher_ratio", "fff", "C"),
        ("mass_metallicity_tremonti", "f", "B"), ("mass_metallicity_z", "ff", "B"), ("sfr_density_madau_dickinson", "f", "C"),
        ("stellar_mass_density", "fC", "Q"))),
    Fn("power_spectrum::halofit_nl", "brahmanda_halofit_nl", "halofit", "ffC", "!f", "Q", MP.halofit_nl),
    Fn("power_spectrum::angular_power_spectrum_limber", "brahmanda_angular_power_spectrum_limber", "angular", "ifC", "!f", "Q",
       MP.angular_power_spectrum_limber),
    Fn("power_spectrum::growth_bend", "_brahmanda_growth_bend", "angular", "fC", ">ff", "C", MB.growth_bend),     # Limber's march, R27
    Fn("power_spectrum::sachs_wolfe", "brahmanda_sachs_wolfe", "angular", "f", "!f", "B", MB.sachs_wolfe),
    Fn("power_spectrum::integrated_sachs_wolfe", "brahmanda_integrated_sachs_wolfe", "angular", "ffC", "!f", "C", MB.integrated_sachs_wolfe),
    Fn("morphology::GalaxyProperties::eq", "brahmanda_galaxy_properties_eq", "morphology", "GG", "i", "A",
       lambda a, b: int(all(x == y for x, y in zip(a, b)))),
]
# A record argument: its cells, and the model's type. A cosmology becomes a record with an empty cache; the others' cells are their
# fields as they lie: H a HaloProperties, V three f64s, and G a GalaxyProperties, an integer before its four.
RECORDS = {"C": (13, MC.Cosmology), "H": (4, lambda *f: f), "V": (3, lambda *f: f), "G": (5, lambda *f: f)}
CELLS = {"C": "f" * 13, "H": "ffff", "V": "fff", "G": "iffff"}


# ── arguments ───────────────────────────────────────────────────────────────────────────────────────────────────────

NAN, INF = math.nan, math.inf
WILD = [NAN, INF, -INF, 5e-324, 1.7976931348623157e308, -1.7976931348623157e308]
BASE = (0.7, 0.3, 0.04, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7)          # 1.0.1's tests' cosmology


def about(x):
    """x and the doubles on either side."""
    return [math.nextafter(x, -INF), x, math.nextafter(x, INF)]


def each(args, values):
    """The arguments with each one in turn replaced by each of the values."""
    return [tuple(x if j == k else v for j, v in enumerate(args)) for k in range(len(args)) for x in values]


def new_edges():
    """Each check of Cosmology::new on both sides, each argument wild, the presets and 1.0.1's tests' arguments."""
    out = each(BASE, (NAN, INF, -INF, 0.0, -0.0, 5e-324, -5e-324, -1.0, 1e300))
    out += [(0.7, m, b, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7) for m, b in ((0.3, 0.3), (0.3, math.nextafter(0.3, 1.0)), (0.0, 0.0), (0.0, -0.0),
                                                                          (-0.0, 0.0), (0.3, 0.5), (0.0, 5e-324))]
    out += [tuple(getattr(MC, p)())[:10] for p in ("planck2018", "wmap9")]
    out += [(0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -1.0, 0.0, 2.725), (0.693, 0.286, 0.047, 0.0, 8.5e-5, 0.965, 0.82, -1.0, 0.0, 2.725)]
    return out + [(NAN, -1.0, 2.0, INF, -1.0, NAN, 0.0, INF, NAN, -1.0)]


# Arguments whose result the series' top term changes, W's and then W′'s: about one in 800,000 near |x| = 2, where that term is
# 1e-5 ulp, so no sample finds one. Found by a search of the model (random.Random(2), x uniform in [1.6, 2)).
TOP_W = [float.fromhex(h) for h in ("0x1.f57a58583512cp+0", "0x1.f372f396a72e3p+0", "0x1.f0e41d57197ddp+0")]
TOP_DW = [float.fromhex(h) for h in ("0x1.d8af8de1725dep+0", "0x1.f9f31e3b4a0d5p+0", "0x1.e30ff5b92c9d5p+0")]
assert all(MC._horner(MC.TOPHAT_W, x * x) != MC._horner(MC.TOPHAT_W[:-1], x * x) for x in TOP_W), "R2 changed: search again"
assert all(x * MC._horner(MC.TOPHAT_DW, x * x) != x * MC._horner(MC.TOPHAT_DW[:-1], x * x) for x in TOP_DW), "R2 changed: search again"


def x_edges():
    return [(x,) for x in (0.0, -0.0, 5e-324, 1e-300, *about(0.1), *about(-0.1), *about(MC.TOPHAT_SWITCH), *about(-MC.TOPHAT_SWITCH),
                           *about(1.0), 4.4934094579, 1e8, 1e300, *WILD, *TOP_W, *TOP_DW)]


def cosmology(**changed):
    """1.0.1's tests' cosmology with the primary fields named changed, as a record."""
    p = dict(zip(("h", "omega_m", "omega_b", "omega_k", "omega_r", "n_s", "sigma_8", "w0", "wa", "t_cmb"), BASE))
    return tuple(MC.new(*{**p, **changed}.values()))


def background_edges():
    """Each background function's branch points: z on both sides of −1 and of 0, R8's panel counts where they step, and the
    extremes, with Planck's cosmology and 1.0.1's tests'; and at z = 0, 1 and 1100, ΛCDM's shortcut on both sides (w₀ = −1 with
    w_a = 0), and the age's refusal of a past of dark energy alone, w₀ + w_a ≤ −1, on both sides."""
    zs = [-INF, -1.7976931348623157e308, *about(-1.0), -0.5, -0.0, 0.0, 5e-324, 1e-300, *about(1.0), 1100.0, 1e10, 1e300,
          1.7976931348623157e308, INF, NAN]
    zs += [x for u in (6.0, 6.75, 22.5) for x in about(math.expm1(u))]           # ⌈ln(1 + z)/0.75⌉ steps: 8, 9, 30 panels
    one = math.nextafter(-1.0, INF)
    cs = [tuple(MC.planck2018()), cosmology(), cosmology(w0=one), cosmology(wa=5e-324), cosmology(w0=-0.9, wa=0.3, omega_k=-0.05),
          cosmology(omega_m=0.0, omega_b=0.0), cosmology(omega_m=0.0, omega_b=0.0, w0=one),
          cosmology(omega_m=0.0, omega_b=0.0, w0=-0.5, wa=-0.5), cosmology(omega_m=0.0, omega_b=0.0, w0=-0.5, wa=math.nextafter(-0.5, 0.0)),
          cosmology(omega_m=2.0, omega_b=0.04, omega_k=-1.5), cosmology(omega_r=0.01)]
    return [(z, *c) for z in zs for c in cs[:2]] + [(z, *c) for z in (0.0, 1.0, 1100.0) for c in cs[2:]]


BACKGROUND = {f"power_spectrum::{c.name.removeprefix('background.')}": c for c in T.background_cases()}
POWER = {f"power_spectrum::{c.name.removeprefix('power.')}": c for c in T.power_cases()
         if c.name.removeprefix("power.") in ("transfer_function_eh", "transfer_function_eh_wiggle", "primordial_power")}


def j0_edge():
    """The k at which the wiggle fit's x = k s̃ reaches 1e-8, where j₀ is taken as 1 below: by bisection in the model, at
    Planck's Ω_m, Ω_b and h."""
    c = MC.planck2018()
    w = MP.EhWiggle(c.omega_m, c.omega_b, c.h, MP.T_CMB_DEFAULT)

    def x(k_h):
        k = k_h * w.h
        ks = k * w.s
        return k * (w.s / MP.N.cbrt(1.0 + MP.N.powi(w.beta_node / ks, 3)))
    lo, hi = 1e-12, 1.0
    while math.nextafter(lo, hi) < hi:
        mid = math.sqrt(lo * hi) if hi / lo > 1.0001 else (lo + hi) / 2.0
        if mid in (lo, hi):
            break
        lo, hi = (mid, hi) if x(mid) < 1e-8 else (lo, mid)
    return about(hi)


def transfer_edges():
    """k, Ω_m, Ω_b and h each on both sides of what validation refuses, wild and at their extremes; Ω_b = 0, where the
    wiggle fit has no baryons, and Ω_b = Ω_m, where it has no CDM; the k where j₀ is taken as 1; and P4's sweep of k."""
    base = (0.1, 0.315, 0.049, 0.674)
    out = each(base, (NAN, INF, -INF, 0.0, -0.0, 5e-324, -5e-324, -1.0))
    out += [(k, *base[1:]) for k in (1e-300, 1e-6, 1e-5, 1e-3, 0.01, 1.0, 10.0, 1e3, 1e8, 1e300, 1.7976931348623157e308, *j0_edge())]
    out += [(0.1, om, ob, h) for om, ob in ((0.315, 0.0), (0.315, 0.315), (0.315, math.nextafter(0.315, 1.0)), (1.0, 0.049),
                                            (0.05, 0.049), (2.0, 0.1), (1e-3, 1e-4)) for h in (0.674, 0.3, 1.5)]
    return out


# Arguments of G(y) whose result R22's last term changes: just above y = 0.5, where u² = 2/3 is largest, about one in thirty,
# but no sample is drawn there. Found by a search of the model (random.Random(3), y uniform in [0.5, 0.52]).
G_LAST = [float.fromhex(h) for h in ("0x1.04d0c47f69962p-1", "0x1.066ab88c9d5c4p-1", "0x1.06404d8d231a2p-1")]


def _g_without_last(y):
    """eh_g's series in its order of operations, without the last term."""
    u = MP.N.div(1.0, MP.N.sqrt(1.0 + y))
    u2 = u * u
    return 2.0 * y * MC._horner(MP._G_C[:-1], u2) * u2 * u


assert all(MP.eh_g(y) != _g_without_last(y) for y in G_LAST), "R22 changed: search again"


def sigma_edges(filters=False):
    """R on both sides of 0, below 2e-308 where X1/R overflows, and at the extremes; z on both sides of −1; n_s on both sides of the
    top hat's range, (−3, 4]; a cosmology without matter; and with `filters`, each filter and two numbers that are none."""
    planck = tuple(MC.planck2018())
    out = [(r, 0.0, *planck) for r in (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e-310, 1e-300, 1e-5, 0.01, 8.0, 300.0, 1e10, 1e300,
                                       1.7976931348623157e308)]
    out += [(8.0, z, *planck) for z in (NAN, INF, -1.0, math.nextafter(-1.0, 0.0), -0.5, 1.0, 1100.0, 1e300)]
    out += [(8.0, 0.0, *cosmology(n_s=n)) for n in (-3.0, math.nextafter(-3.0, 0.0), 4.0, math.nextafter(4.0, 5.0), 1.0, NAN)
            if math.isfinite(n)]
    out += [(r, 0.0, *cosmology(n_s=n)) for r in (0.1, 8.0, 300.0) for n in (*about(-1.5), -2.5, -2.95)]            # R26's steep spectra
    out += [(1e7, 0.0, *cosmology(n_s=-2.5))]                    # where k_lo is STEEP_K_LO_X/R, and a k_lo of 1e-12 would be felt
    out += [(8.0, 0.0, *cosmology(omega_m=0.0, omega_b=0.0)), (8.0, 0.0, *cosmology(omega_b=0.3)), (8.0, 0.0, *cosmology(sigma_8=1e-300))]
    if filters:
        out = [(*row[:2], *row[2:], f) for row in out for f in (0, 1, 2)]
        out += [(8.0, 0.0, *planck, f) for f in (3, -1, 2 ** 62)]
        out += [(8.0, 0.0, *cosmology(n_s=n), f) for n in (math.nextafter(-3.0, 0.0), 4.5, 30.0) for f in (1, 2)]
    return out


def amplitude_edges():
    return [tuple(MC.planck2018()), tuple(MC.wmap9()), cosmology(), cosmology(omega_m=0.0, omega_b=0.0), cosmology(n_s=-3.0),
            cosmology(n_s=math.nextafter(-3.0, 0.0)), cosmology(n_s=4.0), cosmology(n_s=math.nextafter(4.0, 5.0)),
            *(cosmology(n_s=n) for n in (*about(-1.5), -2.5, -2.95)), cosmology(omega_b=0.3), cosmology(sigma_8=1e-300), cosmology(h=5.0, omega_m=2.0), cosmology(h=0.05),
            cosmology(h=1e-200)]                                  # Ω_m h² underflows, and σ²(8) is a NaN


def linear_edges():
    planck = tuple(MC.planck2018())
    out = [(k, 0.0, *planck) for k in (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e-300, 1e-5, 0.1, 1e3, 1e300, 1.7976931348623157e308)]
    out += [(0.1, z, *planck) for z in (NAN, -1.0, math.nextafter(-1.0, 0.0), 1.0, 1e300)]
    return out + [(0.1, 0.0, *c) for c in amplitude_edges()[2:]]


def halofit_edges():
    """k and z on both sides of what is refused and at their extremes; the redshifts where the field is linear at 0.01 Mpc/h, on both
    sides; n_s near −3, where the moments' closed terms are felt; an amplitude past the search's range, and one that is not finite; no matter; and |1 − Ω_m(z)| = 0.01, below which f₁, f₂ and
    f₃ are 1, on both sides, with dark energy and with curvature."""
    planck = tuple(MC.planck2018())
    out = [(k, 0.0, *planck) for k in (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e-300, 1e-4, 0.005, 0.1, 1.0, 10.0, 1e3, 1e100, 1e300)]
    out += [(1.0, z, *planck) for z in (NAN, INF, -1.0, math.nextafter(-1.0, 0.0), -0.5, 1.0, 6.0, 10.0, 20.0, 25.0, 30.0, 40.0, 200.0, 1e300)]
    out += [(1.0, 0.0, *cosmology(**c)) for c in (
        {"omega_m": 0.0, "omega_b": 0.0}, {"n_s": -3.0}, {"n_s": 4.5}, {"n_s": 3.9}, *({"n_s": n} for n in (*about(-1.5), -2.5)), {"n_s": -2.95, "sigma_8": 1.08}, {"n_s": -2.9, "sigma_8": 1.2}, {"n_s": -2.8, "sigma_8": 1.5}, {"sigma_8": 1e-3}, {"sigma_8": 1e4},
        {"sigma_8": 1e200}, {"omega_m": 1.0}, {"omega_m": 0.98999}, {"omega_m": 0.99001}, {"omega_m": 1.02, "omega_k": -0.02},
        {"omega_k": 0.7}, {"omega_k": 0.3}, {"w0": -0.9, "wa": 0.3}, {"h": 1e-200})]
    return out


# Closed universes that slow down as far as the growth fit has a value, and further: with its denominator's least 0.05, 0.005, 0.002,
# −0.01 and −0.1 at some z, and −0.05 today.
GRAZING = [T.grazing(om, least) for om, least in ((0.02, 0.05), (0.02, 0.005), (0.04, 0.002), (0.02, -0.01), (0.03, -0.1), (0.4, -0.05))]


def limber_edges():
    """l and z_max on both sides of what is refused and at their extremes; n_s on the way to 3, where the integral diverges; no matter;
    universes that slow down, three of them to the edge of where the growth fit has a pole; and three past it, one of them today."""
    planck = tuple(MC.planck2018())
    out = [(l, 1.0, *planck) for l in (0, -1, 1, 2, 10, 100, 2000, 2 ** 32 - 1, 2 ** 32, 2 ** 62, -2 ** 63)]
    out += [(10, z, *planck) for z in (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e-300, 1e-155, 1e-150, 1e-140, 1e-125, 1e-112, 1e-100, 1e-9, 0.1, 6.0, 1100.0, 1e10, 1e60, 1e70, 1e80, 1e100, 1e300)]
    out += [(0, z, *planck) for z in (NAN, -1.0)]
    out += [(10, 1.0, *cosmology(**c)) for c in ({"omega_m": 0.0, "omega_b": 0.0}, {"n_s": -3.0}, {"n_s": 2.0}, {"n_s": 2.8}, {"n_s": 2.95},
                                                 {"n_s": 3.0}, {"n_s": 3.5}, {"n_s": 4.5}, {"h": 1e-200}, {"w0": -0.9, "wa": 0.3},
                                                 {"sigma_8": 1e-150}, {"sigma_8": 1e-162}, {"sigma_8": 1e-300}, {"sigma_8": 1e-300, "n_s": 3.5})]
    out += [(2 ** 32 - 1, 1e-100, *planck), (10, 1e-60, *cosmology(n_s=-2.5)), (10 ** 6, 1.0, *cosmology(n_s=-1000.0))]
    rng = random.Random("limber loitering")
    out += [T.limber_loitering(rng) for _ in range(10)]
    return out + [(10, 2.0 * z + 0.1, *c) for z, c in GRAZING]


def isw_edges():
    """Both redshifts on both sides of what is refused, next to each other, and at their extremes; no matter; universes that slow down; and
    dark energy of each kind."""
    planck = tuple(MC.planck2018())
    pairs = [*each((0.5, 2.0), (NAN, INF, -INF, 0.0, -0.0, 5e-324, -5e-324, -1.0, 1e300)), (0.0, 2.0), (0.0, 5e-324), (1.0, 1.0),
             (1.0, math.nextafter(1.0, 2.0)), (1.0, math.nextafter(1.0, 0.0)), (0.0, 1.0), (1.0, 2.0), (11.0, 11.5), (0.0, 1100.0), (1e10, 1e12)]
    out = [(*p, *planck) for p in pairs]
    out += [(0.5, 2.0, *cosmology(**c)) for c in ({"omega_m": 0.0, "omega_b": 0.0}, {"omega_m": 1.0}, {"omega_m": 2.0, "omega_k": -1.5},
                                                  {"w0": -0.9, "wa": 0.3}, {"w0": -1.5}, {"w0": 0.5, "wa": 1.0}, {"omega_r": 0.01})]
    rng = random.Random("isw loitering")
    return out + [T.isw_loitering(rng) for _ in range(40)]


# Arguments x = r/r_s whose mass R1's last term changes: just below x = 0.5, about one in a hundred. Found by a search of the
# model (random.Random(4), x uniform in [0.4, 0.5)).
NFW_LAST = [float.fromhex(h) for h in ("0x1.f62d5059a9968p-2", "0x1.f89be42f340ccp-2", "0x1.ed4fa4d0ceda4p-2")]


def _nfw_without_last(x):
    """The enclosed mass for ρ_s = r_s = 1 in its order of operations, without the series' last term."""
    y = x / (1.0 + x)
    return 4.0 * math.pi * (MC._horner(MH._NFW_C[:-1], y) * y) * y


assert all(MH.nfw_enclosed_mass(x, 1.0, 1.0) != _nfw_without_last(x) for x in NFW_LAST), "R1 changed: search again"


def nfw_edges():
    """r, ρ_s and r_s wild and on both sides of 0; x on both sides of R1's switch and at its cancelling end; the radii where the mass
    underflows and the speed does not."""
    base = (10.0, 1e7, 20.0)
    out = each(base, (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e-300, 1e300, 1.7976931348623157e308))
    out += [(x * 1.0, 1e7, 1.0) for x in (*about(MH.NFW_SERIES_BELOW), 4e-8, 1e-8, 0.01, 1.0, 1e3, 1e-154, 1e-160, 1e-200, 1e-320)]
    return out + [(x, 1.0, 1.0) for x in NFW_LAST]


def halo_edges(two):
    """A mass, with a redshift where `two`, and a cosmology: the mass on both sides of 0 and at the extremes; z on both sides of −1;
    no matter; an h whose cube underflows; n_s on both sides of σ's range."""
    planck = tuple(MC.planck2018())
    out = [(m, 0.0, *planck) for m in (NAN, INF, -INF, 0.0, -0.0, -1e12, 5e-324, 1e-300, 1.0, 1e8, 1e12, 1e13, 1e16, 1e40, 1e300,
                                       1.7976931348623157e308)]
    if two:
        out += [(1e13, z, *planck) for z in (NAN, INF, -1.0, math.nextafter(-1.0, 0.0), -0.5, 1.0, 1100.0)]
        out += [(1e13, 0.0, *cosmology(n_s=n)) for n in (-3.0, 4.0, math.nextafter(4.0, 5.0))]
        out += [(1e13, 0.0, *cosmology(sigma_8=1e-300))]                       # A_s and σ are 0, and ν is infinite
    out += [(1e13, 0.0, *cosmology(omega_m=0.0, omega_b=0.0)), (1e13, 0.0, *cosmology(h=1e-200)), (1e13, 0.0, *cosmology(h=1e-110))]
    return out if two else [(row[0], *row[2:]) for row in out]


def schechter_edges(cumulative):
    """Each argument wild and on both sides of 0; for the count, log M* on both sides of log M*₀ + 4, where it is 0, and of log M*₀, where
    the integral loses its first part; so far below that x is 0; and slopes whose integral overflows, on both sides of the panels it
    may take."""
    base = (10.0, 10.65, 4.5e-3, -1.2)
    out = each(base, (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e300))
    if cumulative:
        out += [(m, 10.65, 4.5e-3, -1.2) for m in (*about(10.65 + 4.0), *about(10.65), 6.0, 13.0, -290.0, -400.0)]
        out += [(-400.0, 10.65, 4.5e-3, 0.5), (-1e300, 10.65, 4.5e-3, 0.5), (10.0, 10.65, 4.5e-3, 0.5), (10.0, 10.65, 4.5e-3, 80.0),
                (10.65 + 4.0, 10.65, 0.0, -1.2), (10.0, 10.65, 4.5e-3, 200.0), (10.0, 10.65, 4.5e-3, 1e5), (10.0, 10.65, 4.5e-3, 1e300), (14.0, 10.65, 4.5e-3, 1000.0)]
    return out


def halo_counts():
    """(M, z, cosmology) of the abundances that are worked out: 1.0.1's tests' halo; one near 1e16, where 1.0.1's cut took much of the
    count, and whose decay starts between SHAM_FOLDS/SHAM_CAP and SHAM_FOLDS; a steep one, whose panels are far narrower than the cap, in a cosmology of low n_s; and three that end at once: an
    abundance of 0, a σ of 0, whose mass function is refused inside a panel, and a z that is refused."""
    planck = tuple(MC.planck2018())
    low = cosmology(omega_m=0.4, omega_b=0.05, n_s=0.75, w0=-0.9, wa=0.2)
    return [(1e12, 0.0, planck), (5e15, 0.0, planck), (2e13, 6.5, low), (1e15, 60.0, planck), (1e13, 0.0, cosmology(sigma_8=1e-300)),
            (1e13, -1.0, planck)]


def sham_edges():
    """Each abundance matched to a Schechter function; and at the first, those that have no match, are refused, or turn the bracket
    round, and each argument wild; the halo's mass on both sides of 1e16. Two φ* are chosen for the first abundance: one whose match
    is log M* = 6.5, near the bracket's end, and one whose match is 8 where α = 0.5 makes the count so flat that many log M* have
    the same, the halo's."""
    first, *rest = halo_counts()
    m, z, c = first
    usual = (10.65, 4.5e-3, -1.2)
    out = [(m_, z_, *usual, *c_) for m_, z_, c_ in halo_counts()] + [(m, z, *s, *c) for s in (
        (11.0, 1e-2, -0.5), (10.65, 1e-12, -1.2), (10.65, 0.0, -1.2), (10.65, 4.5e-3, 1e6), (1.0, 4.5e-3, -1.2), (2.5, 4.5e-3, -1.2),
        (300.0, 4.5e-3, -1.2), (10.65, 0.0003285439075563489, -1.2), (10.65, 0.010374964010217178, 0.5),
        (10.65, 4.5e-3, 100.0), (10.65, 4.5e-3, 140.0), (10.65, 4.5e-3, 150.0), (1e230, 4.3e-3, 0.47), (1e42, 2.6e-3, -0.18))]
    out += [(*row, *c) for row in each((m, z, *usual), (NAN, INF))]
    return out + [(m_, 0.0, *usual, *c) for m_ in (0.0, -1.0, 1e16, 1e17)]


def eigen_edges(threshold):
    """Three eigenvalues in every order, equal, zeros of both signs, tiny on both sides of 1e-30, huge, and wild; with a threshold where
    the function takes one, at, below and above its range, and at an eigenvalue's own size."""
    triples = [p for t in ((-10.0, -8.0, 0.1), (-10.0, -9.0, -8.0), (-10.0, -0.1, -0.1), (1.0, 0.5, -0.3), (-1.0, 0.0, -0.0), (0.0, -0.0, 0.0),
                           (2.0, -1.0, -0.5)) for p in itertools.permutations(t)]
    triples += [(-5.0, -5.0, -5.0), (-1e-30, 0.0, 0.0), (-9.9e-31, 0.0, 0.0), (1e-30, 0.0, 0.0), (-5e-324, 0.0, 0.0), (1e300, -1e300, 1.0),
                (1.7976931348623157e308, -1.7976931348623157e308, 0.0), (-1.7976931348623157e308, -1.0, 0.0)]
    triples += each((-10.0, -8.0, 0.1), (NAN, INF, -INF))
    if not threshold:
        return triples
    out = [(*t, 0.5) for t in triples] + [(*t, 0.0) for t in triples[:12]]
    return out + [(-10.0, -8.0, 0.1, t) for t in (*about(0.8), *about(0.01), *about(1.0), *about(0.0), -10.0, 0.1, -8.0, NAN, INF)]


def sersic_ns():
    """Sersic's n where b_n changes piece, on both sides, and at the extremes."""
    return [x for k in range(-7, 1) for x in about(2.0 ** k)] + [4.0, 10.0, 1e3, 1e8, 1e300, 1.7976931348623157e308, 1e-3, 5e-4, 1e-5, 1e-300, 5e-324]


def web_edges():
    w = (NAN, INF, -INF, 0.0, -0.0, -1.0, 5e-324, 1e300, 1.7976931348623157e308)
    sw = 0.276 * abs(MW.DELTA_V) / (abs(MW.DELTA_V) / (MW.DELTA_C + abs(MW.DELTA_V)))        # the σ at which the fit changes form
    planck = tuple(MC.planck2018())
    return {
        "cosmic_web::classify_web_environment": eigen_edges(True),
        "cosmic_web::classify_hessian_morphology": eigen_edges(True),
        "cosmic_web::filamentarity": eigen_edges(False),
        "cosmic_web::void_radius_mpc": [(x,) for x in (*w, 1000.0)],
        "cosmic_web::density_contrast": [(2.0, 1.0), *each((2.0, 1.0), w)],
        "cosmic_web::two_point_correlation_power_law": [(5.0, 5.0, 1.8), *each((10.0, 5.0, 1.8), w)],
        "cosmic_web::void_density_profile_hsw": [(0.0, 20.0, -0.8, 2.0, 8.0, 18.0), *each((10.0, 20.0, -0.8, 2.0, 8.0, 18.0), w)],
        "cosmic_web::svdw_first_crossing": [(x,) for x in (*about(sw), 1e-3, 1e-300, 1e-160, 0.0, 1e3, 1e300, NAN)],
        "cosmic_web::void_abundance_svdw": [(r, 0.0, *planck) for r in (*w, 5.0, 10.0, 20.0, 30.0, 0.5)] + [
            (10.0, z, *planck) for z in (NAN, -1.0, 1.0)] + [(10.0, 0.0, *cosmology(n_s=5.0)), (10.0, 0.0, *cosmology(sigma_8=1e-300)),
                                                              (10.0, 0.0, *cosmology(omega_m=0.0, omega_b=0.0))],
        "cosmic_web::minkowski_functionals": [(nu, 1.0, 0.5) for nu in (-1.0, 0.0, 1.0, 2.0, 40.0, -40.0)] + each((1.0, 1.0, 0.5), w) + [
            (0.5, 1e-200, 1e200), (0.0, 1e-110, 1.0), (1.0, 1e-160, 1.0)],
        "morphology::sersic_b": [(n,) for n in sersic_ns()],
        "morphology::sersic_profile": [(r, 1.0, n) for n in sersic_ns() for r in (0.0, 0.5, 3.0)] + each((3.0, 1.0, 4.0), w),
        "morphology::faber_jackson_ratio": each((400.0, 200.0), w),
        "morphology::tully_fisher_ratio": each((300.0, 150.0, 4.0), w),
        "morphology::mass_metallicity_tremonti": [(x,) for x in (*w, 8.0, 10.5)],
        "morphology::mass_metallicity_z": each((10.0, 1.0), w),
        "morphology::sfr_density_madau_dickinson": [(x,) for x in (*w, 1.0, 2.0, 1e60)],
        "morphology::stellar_mass_density": [(z, *c) for _, *c in LOITERING for z in (0.0, 1.0)] + [(z, *planck) for z in (*w, 1.0, 5.0, *about(10.0), 9.999)] + [
            (0.0, *c) for c in (cosmology(omega_m=2.0, omega_b=0.05), cosmology(omega_m=0.3, omega_k=-0.9, omega_b=0.04), cosmology(h=1e-310))],
        "morphology::GalaxyProperties::eq": [(1, 0.0, 1.0, 2.0, 3.0, 1, -0.0, 1.0, 2.0, 3.0)],
    }


def accretion_edges(base):
    return [base, *each(base, (NAN, INF, -INF, 0.0, -0.0, 5e-324, -1.0, 1e300))]


def g_edges():
    return [(y,) for y in (*about(MP.G_SERIES_FROM), 0.0, -0.0, 5e-324, 1e-300, 1e-8, 0.1, 1.0, 3.0, 30.0, 1e3, 1e8, 1e300, -0.5, -1.0,
                           -2.0, *WILD, *G_LAST)]
EDGES_BACKGROUND = {name: [*c.edges, *background_edges()] for name, c in BACKGROUND.items() if name.rpartition("::")[2] not in ("sachs_wolfe",
                                                                                                                   "integrated_sachs_wolfe")}
# Cosmologies whose expansion all but stops inside the range (R25), where the march halves its panels again and again.
LOITERING = [T.loitering(r) for r in [random.Random("loitering")] for _ in range(16)]
EDGES = {
    **EDGES_BACKGROUND,
    **{f"power_spectrum::{n}": [*EDGES_BACKGROUND[f"power_spectrum::{n}"], *LOITERING] for n in ("comoving_distance", "lookback_time")},
    "power_spectrum::age_of_universe": [*EDGES_BACKGROUND["power_spectrum::age_of_universe"], *((0.0, *c) for _, *c in LOITERING),
                                        *(T.far_or_alone(r) for r in [random.Random("far or alone")] for _ in range(24))],
    "power_spectrum::log_bend": [(1.0 / (1.0 + s * z), *c) for z, *c in LOITERING for s in (0.0, 0.5, 1.0)]
                                + [(a, *c) for a in (0.0, 1e-300, 1e-100, 1e-9, 1.0, 2.0) for _, *c in LOITERING[:4]],
    "power_spectrum::growth_bend": [(s * z, *c) for z, *c in LOITERING if c[1] > 0.0 for s in (0.0, 0.5, 1.0)]
                                   + [(s * z, *c) for z, c in GRAZING for s in (0.0, 0.9, 1.0, 1.1)],
    "cosmology::Cosmology::new": new_edges(),
    "power_spectrum::transfer_function_eh": transfer_edges(),
    "power_spectrum::transfer_function_eh_wiggle": transfer_edges(),
    "power_spectrum::EhWiggle::new::G": g_edges(),
    **{f"halo::{n}": nfw_edges() for n in ("nfw_density", "nfw_enclosed_mass", "nfw_circular_velocity")},
    **{f"halo::{n}": halo_edges(False) for n in ("virial_radius", "concentration_dutton_maccio", "lagrangian_radius",
                                                  "HaloProperties::from_mass")},
    **{f"halo::{n}": halo_edges(True) for n in ("peak_height", "press_schechter_dndlnm", "bias_mo_white", "sheth_tormen_dndlnm",
                                                 "bias_sheth_tormen", "tinker08_dndlnm", "bias_tinker10")},
    **web_edges(),
    "power_spectrum::halofit_nl": halofit_edges(),
    "power_spectrum::angular_power_spectrum_limber": limber_edges(),
    "power_spectrum::sachs_wolfe": [(x,) for x in (0.0, -0.0, 5e-324, 3e-5, 1.0, -1.0, *WILD)],
    "power_spectrum::integrated_sachs_wolfe": isw_edges(),
    "halo::schechter_smf": schechter_edges(False),
    "halo::schechter_cumulative": schechter_edges(True),
    "halo::halo_abundance": [(m, z, *c) for m, z, c in halo_counts()],
    "halo::sham_stellar_mass": sham_edges(),
    "halo::mass_accretion_wechsler": accretion_edges((1e12, 1.0, 1.0)),
    "halo::accretion_rate_from_concentration": accretion_edges((8.0,)),
    "halo::mass_accretion_mcbride": accretion_edges((1e12, 1.0, 0.1, 0.8)),
    "halo::tinker08_alpha": [(200.0,), (75.0,), (74.0,), (0.0,), (NAN,), (INF,)],
    "halo::tinker10_bias_nu": [(nu, 200.0) for nu in (0.0, -0.0, 5e-324, 0.5, 1.0, 2.0, 3.0, 1e300, -1.0, NAN, INF)] + [(1.0, 1.0)],
    "cosmology::Cosmology::power_spectrum_amplitude": [(*c,) for c in amplitude_edges()],
    "power_spectrum::linear_power_spectrum": linear_edges(),
    "power_spectrum::sigma_r": sigma_edges(),
    "power_spectrum::sigma_r_filter": sigma_edges(True),
    "power_spectrum::sigma_and_log_slope": sigma_edges(),
    "power_spectrum::primordial_power": [(k, *cosmology(n_s=n)) for k in (NAN, INF, 0.0, -0.0, 5e-324, 1e-300, 1.0, 1e300)
                                         for n in (0.965, 0.0, -3.0, 4.0)],
    "cosmology::FilterFunction::window": [(k, *x) for k in (0, 1, 2, 3, -1, 2 ** 62) for x in x_edges()],
    "power_spectrum::tophat_window_deriv": x_edges(),
}


def truth_draws(name, n):
    """n draws of a truth case's sampler."""
    r, sample = random.Random(f"2.0.1 {name}"), next(c.sample for c in T.CASES if c.name == name)
    return [sample(r) for _ in range(n)]


def audited():
    """What the audit of 2.0.0 repaired, in the ranges it repaired it in (docs/audit/2026-12-22-audit.md): {function: rows}."""
    # A universe with a zero of E² at z = 1.147972415, short of it, past it, and where E² is positive again; and one whose dip reaches 4e-13
    # of E²'s terms below 0 (R28).
    bounced, dipped = cosmology(omega_m=0.05, omega_b=0.04, omega_k=-0.4), cosmology(omega_k=-1.0134604028744556)
    past = [(z, *bounced) for z in (1.147972, 1.1479724, 1.1479725, 1.2, 3.0, 30.0, 1100.0)] + [(5.0, *dipped)]
    humps, zeros = truth_draws("background.age_of_universe.hump", 16), truth_draws("background.comoving_distance.zero", 16)
    out = {f"power_spectrum::{n}": [*past, *humps[:4], *zeros[:4]] for n in (
        "luminosity_distance", "distance_modulus", "angular_diameter_distance", "comoving_volume_element")}
    # Bounces so shallow that E² computes to 0 at the start of a panel: Ω_m, Ω_k, and a z in it or beyond it.
    shallow = [(z, *cosmology(omega_m=m, omega_b=0.1 * m, omega_k=k)) for m, k, z in (
        (0.17021219216676153, -0.6634467872318446, 1.6), (0.5693519228158515, -1.6600381638629496, 0.9539695100685026),
        (0.03236652228191783, -0.20224573249869332, 3.2))]
    out |= {f"power_spectrum::{n}": [*past, *humps, *zeros, *shallow, *((1100.0, *c) for _, *c in shallow)]
            for n in ("comoving_distance", "lookback_time")}
    out["power_spectrum::age_of_universe"] = [(0.0, *bounced), (8.0, *bounced), (0.0, *dipped), *humps, *((0.0, *c) for _, *c in zeros + shallow)] + [
        (0.0, *cosmology(omega_m=1.0 + x, w0=1.0 / 3.0)) for x in (1e-3, 1e-7, 1e-9, 1e-13)] + [                                  # no beginning
        (z, *cosmology(omega_m=1.0 + x, omega_r=r, w0=w)) for x in (1e-3, 1e-9) for r in (0.0, 1e-50, 1e-4) for w in (-0.5, -0.1, 1.0 / 6.0, 0.4)
        for z in (0.0, 1e25)] + [(z, *cosmology(omega_r=9e-5)) for z in (1e138, 1e140, 1e141)]
    out["morphology::stellar_mass_density"] = [(0.0, *bounced), (8.0, *bounced), (0.0, *dipped), *((0.0, *c) for _, *c in humps[:8] + shallow)]
    grazing = [(s * z, *c) for z, c in GRAZING for s in (0.0, 0.9, 1.0, 1.1)]
    # The fit's pole, or a bounce, between the two redshifts, with a positive denominator at both; and ones behind z = 0.
    between = [(z, *cosmology(omega_m=m, omega_b=0.1 * m, omega_k=k)) for m, k in ((0.025, -0.17), (0.05, -0.27), (0.04, -0.23), (0.3, -0.01), (1.5, -0.2))
               for z in (3.0, 60.0, 1e3, -0.5, -0.99)]
    out |= {f"power_spectrum::{n}": grazing + between for n in ("growth_factor_w", "growth_rate")}                                # R27
    out["power_spectrum::growth_factor"] = [(z, *cosmology(omega_m=m, omega_k=k)) for m, k in ((0.3, 0.999), (1.2831317628608185, 0.0), (0.3, 0.7))
                                            for z in (1.0, 0.1, -0.1, -0.38, -0.39, -0.395, -0.41, -0.9)]
    out["power_spectrum::angular_power_spectrum_limber"] = [
        (l, z, *cosmology(omega_m=0.0458266787144922, omega_b=0.0045826678714492195, omega_k=-0.2502265382298577, n_s=0.96))
        for l, z in ((10, 0.4), (10, 0.888633088603034), (10, 0.9), (100, 1.4))]
    out["power_spectrum::integrated_sachs_wolfe"] = [(0.0, z, *c) for z, *c in grazing + between if z > 0.0] + [
        (a, a + d, *cosmology(w0=-0.9, wa=0.1)) for a in (0.0, 1.0, 100.0) for d in (1e-9, 1e-6, 1e-3)]
    small = [(r, 0.0, *cosmology(omega_m=m, omega_b=0.1 * m, n_s=n)) for m in (0.05, 1e-2, 1e-3, 1e-4, 1e-6) for n in (-2.5, -1.0, 0.965)
             for r in (8.0, 100.0)]                                                                                               # R34
    planck = tuple(MC.planck2018())
    far = [(r, 0.0, *planck) for r in (1e40, 1e49, *about(MP.R_MOST), 1e51, 1e55, 1e60, 1e80, 1e-60, 1e-80, 1e-200)] + [
        (r, 0.0, *cosmology(n_s=n)) for r in (1e17, 1e18, 1e30, 1e45, 1e50, *about(MP.R_MOST_SMOOTH)) for n in (3.0, 4.0, -2.9)]                                              # R35
    out |= {f"power_spectrum::{n}": small + far for n in ("sigma_r", "sigma_and_log_slope")}
    out["power_spectrum::sigma_r_filter"] = [(*row, f) for row in small[::3] + far for f in (0, 1, 2)]
    out["cosmology::Cosmology::power_spectrum_amplitude"] = [c for _, _, *c in small[::2]] + [cosmology(sigma_8=x) for x in (1e150, 1e154, 1e155, 1e160)]
    out["power_spectrum::halofit_nl"] = [(1.0, 0.0, *cosmology(omega_m=m, omega_b=0.1 * m)) for m in (0.05, 0.01, 1e-3)] + [
        (k, 0.0, *cosmology(omega_m=m, omega_b=0.1 * m, n_s=n, sigma_8=1.2)) for m in (1e-4, 1e-6, 1e-8, 1e-10) for n in (0.6, 1.0) for k in (0.1, 10.0)]
    out["power_spectrum::transfer_function_eh_wiggle"] = truth_draws("power.transfer_function_eh_wiggle.little_matter", 24)       # R29
    out["morphology::sersic_profile"] = truth_draws("galaxy.sersic_profile.far", 48)                                              # R30
    out["morphology::sfr_density_madau_dickinson"] = [(x,) for x in (*about(2.9 * MW.SFR_FAR - 1.0), 1e4, 1e30, 1e100, 1e107, 1e109, 1e113, 1e200)]
    units = [1e-300, 1e-150, 1e-40, 1e-31, 1e-30, 1e-29, 1e30, 1e150, 1e300]                                                      # R31
    out["cosmic_web::filamentarity"] = [(a * u, b * u, c * u) for u in units for a, b, c in ((-10.0, -9.0, -0.1), (-5.0, -5.0, -5.0), (3.0, -1.0, 2.0))]
    out["cosmic_web::classify_hessian_morphology"] = [(a * u, b * u, c * u, 0.5) for u in units
                                                      for a, b, c in ((-10.0, -9.0, -8.0), (-10.0, -8.0, -0.1), (-10.0, -0.1, -0.1), (1.0, 0.5, 0.1))]
    out["halo::schechter_cumulative"] = truth_draws("halo.schechter_cumulative.far", 48) + [                                      # R33
        (20.0, 10.65, x, a) for x, a in ((-1.0, -1.2), (NAN, -1.2), (4.5e-3, NAN), (4.5e-3, INF), (4.5e-3, 701.0), (4.5e-3, 699.0))] + [
        (x, 10.65, 4.5e-3, a) for x in (-320.0, 9.0, 10.65, 13.0, 13.526, 13.9) for a in (-1.0, -0.9, 60.0, 160.0, 170.4, 171.0, 200.0, 1e5, 1e300, -1e5, -1e15, -1e300)] + [
        (x, 10.65, 4.5e-3, a) for x in (*about(10.65 - 1000.0 * math.log10(2.0)), -280.0) for a in (-1.2, -0.95, 0.5)]
    out["halo::schechter_smf"] = truth_draws("halo.schechter_smf.far", 48) + [
        (x, 10.65, 4.5e-3, a) for x in (-320.0, 13.0, 13.526, 13.9, 14.65) for a in (-1.2, -1.0, 60.0, 100.0, 160.0, 1000.0, -1e300)]
    out["halo::mass_accretion_wechsler"] = [(1e12, z, 1.0) for z in (*about(-1.0), -2.0, -3.0)]
    out["halo::mass_accretion_mcbride"] = [(1e12, z, 2.0, g) for z in (*about(-1.0), -2.0, -3.0, 1.0) for g in (0.8, 0.0, -0.1)]
    out["cosmology::Cosmology::new"] = [(h, *BASE[1:]) for h in (1e150, 1e153, 1e154, 1e160, 1e200)] + [(0.7, 1.5e308, 0.04, 1.5e308, *BASE[4:])]
    return out


for _name, _more in audited().items():
    EDGES[_name] = [*EDGES[_name], *_more]


def record(rng):
    return T.record(T.primaries(rng))


def pair(rng):
    """Two cosmologies: the same, one primary field apart, or only the derived fields apart."""
    a = list(record(rng))
    b = list(a)
    k = rng.randrange(13)
    b[k] = rng.choice((math.nextafter(a[k], INF), -a[k], NAN, 0.0, -0.0))
    return (*a, *b)


SAMPLES = {
    "cosmology.Cosmology.new": lambda r: T.primaries(r),
    "cosmology.Cosmology.planck2018": lambda r: (),
    "cosmology.Cosmology.wmap9": lambda r: (),
    "cosmology.Cosmology.eq": pair,
    "cosmology.Cosmology.clone": record,
    "cosmology.FilterFunction.window": lambda r: (r.randrange(3), *T.window_x(r)),
    "power_spectrum.tophat_window_deriv": lambda r: T.window_x(r),
    "power_spectrum.EhWiggle.new.G": lambda r: (r.choice((r.uniform(0.0, 1.0), T.lg(r, 0.3, 30.0), T.lg(r, 1e-6, 1e6))),),
}


# M6's functions: the truth gate's samplers, fewer rows of the ones whose every row is a thousand transcendentals and more.
M6 = {f"power_spectrum::{c.name.partition('.')[2]}": (c, n) for n, c in (
    (n, c) for c in T.CASES for name, n in (("power.halofit_nl", 50), ("power.angular_power_spectrum_limber", 40),
                                            ("background.sachs_wolfe", 50), ("background.integrated_sachs_wolfe", 150)) if c.name == name)}


# The background's functions take three kinds of argument from the truth gate's samplers: a redshift in the past or the
# future, one in the past, and one for the age. Each kind is drawn once, for every function that takes it: a draw checks
# E² at 4,001 points (truth/cases.py's `physical`).
POOL_OF = {**{f"power_spectrum::{n}": "past and future" for n in ("log_bend", "growth_bend", "dark_energy_eos", "dark_energy_density_ratio",
                                                                    "hubble_parameter_ratio", "growth_factor", "growth_factor_w",
                                                                    "growth_rate")},
           **{f"power_spectrum::{n}": "past" for n in ("comoving_distance", "luminosity_distance", "distance_modulus",
                                                        "angular_diameter_distance", "comoving_volume_element", "lookback_time")},
           "power_spectrum::age_of_universe": "age"}
POOL_CASE = {"past and future": "power_spectrum::hubble_parameter_ratio", "past": "power_spectrum::comoving_distance",
             "age": "power_spectrum::age_of_universe"}
_pools = {}

# σ's functions share one draw of the truth gate's sampler (R, z and a cosmology with matter), so that each cosmology's A_s, which
# the model keeps, is worked out once for all of them. P(k) takes a k of its own range in place of R; sigma_r_filter the filters in
# turn; A_s the cosmologies alone.
SIGMA_FNS = ("cosmology::Cosmology::power_spectrum_amplitude", "power_spectrum::linear_power_spectrum", "power_spectrum::sigma_r",
             "power_spectrum::sigma_r_filter", "power_spectrum::sigma_and_log_slope")


def sigma_draws(rust):
    if "sigma" not in _pools:
        case = {c.name: c for c in T.power_cases()}["power.sigma_r_tophat"]
        rng = random.Random("power sigma")
        _pools["sigma"] = [case.sample(rng) for _ in range(150)]
    pool = _pools["sigma"]
    if rust == "cosmology::Cosmology::power_spectrum_amplitude":
        return [row[2:] for row in pool]
    if rust == "power_spectrum::linear_power_spectrum":
        rng = random.Random("power k")
        return [(T.lg(rng, 1e-5, 1e3), *row[1:]) for row in pool]
    if rust == "power_spectrum::sigma_r_filter":
        return [(*row, j % 3) for j, row in enumerate(pool)]
    return pool


WEB = {f"cosmic_web::{c.name.removeprefix('web.')}": c for c in T.CASES if c.name.startswith("web.")}
WEB |= {f"morphology::{c.name.removeprefix('galaxy.')}": c for c in T.CASES if c.name.startswith("galaxy.")}


def web_draws(fn):
    """A web or galaxy function's arguments: the truth gate's sampler, σ's shared cosmologies under the void abundance, and draws of its
    own for the classifications."""
    rng = random.Random(fn.rust)
    if fn.rust == "cosmic_web::void_abundance_svdw":
        rows = sigma_draws("power_spectrum::sigma_r")
        return [(rng.choice((10.0, T.lg(rng, 1.0, 100.0))), *row[1:]) for row in rows[:60]]
    if fn.rust == "cosmic_web::svdw_first_crossing":
        return [(T.lg(rng, 0.05, 5.0),) for _ in range(150)]
    if fn.ins in ("Vf", "V"):
        out = []
        for _ in range(150):
            ev = [rng.choice((rng.uniform(-5.0, 5.0), -T.lg(rng, 0.01, 10.0), T.lg(rng, 0.01, 1.0))) for _ in range(3)]
            if rng.random() < 0.2:
                ev[rng.randrange(3)] = ev[rng.randrange(3)]
            out.append((*ev, rng.choice((0.0, 0.5, rng.uniform(0.0, 1.0))))[:3 + (fn.ins == "Vf")])
        return out
    if fn.ins == "GG":
        out = []
        for _ in range(100):
            a = [rng.randrange(5), T.lg(rng, 1e7, 1e12), T.lg(rng, 0.1, 50.0), rng.uniform(0.5, 8.0), rng.uniform(30.0, 400.0)]
            b, k = list(a), rng.randrange(6)
            if k < 5:
                b[k] = rng.randrange(5) if k == 0 else rng.choice((math.nextafter(a[k], INF), -a[k], NAN))
            out.append((*a, *b))
        return out
    return [WEB[fn.rust].sample(rng) for _ in range(60 if "C" in fn.ins else 150)]


HALO = {f"halo::{c.name.removeprefix('halo.')}": c for c in T.halo_cases()}


def halo_draws(fn):
    """A halo function's arguments: the truth gate's sampler where it takes no cosmology; otherwise σ's shared cosmologies and
    redshifts, with a mass drawn as the truth gate draws one, the same for every function."""
    rng = random.Random("halo")
    if fn.ins == "HH":
        out = []
        for _ in range(150):
            a = [T.lg(rng, 1e8, 1e16), T.lg(rng, 1.0, 1e4), T.lg(rng, 0.1, 1e3), T.lg(rng, 1.0, 40.0)]
            b = list(a)
            k = rng.randrange(5)
            if k < 4:
                b[k] = rng.choice((math.nextafter(a[k], INF), -a[k], NAN, 0.0))
            out.append((*a, *b))
        return out
    if fn.rust in ("halo::halo_abundance", "halo::sham_stellar_mass"):
        return []                                             # a row takes the model seconds: the edges hold what they need
    if fn.rust == "halo::tinker08_alpha":
        return [(rng.choice((200.0, T.lg(rng, 76.0, 3200.0))),) for _ in range(150)]
    if fn.rust == "halo::tinker10_bias_nu":
        return [(T.lg(rng, 0.05, 10.0), rng.choice((200.0, T.lg(rng, 100.0, 3200.0)))) for _ in range(150)]
    if "C" not in fn.ins:
        return [HALO[fn.rust].sample(rng) for _ in range(150)]
    rows = [(T.mass(rng), *row[1:]) for row in sigma_draws("power_spectrum::sigma_r")]
    return rows if fn.ins == "ffC" else [(row[0], *row[2:]) for row in rows]


def draws(fn):
    """The function's sampled arguments: 150 sets drawn as the truth gate draws them, one for a function of none."""
    if fn.rust.startswith("halo::"):
        return halo_draws(fn)
    if fn.rust.startswith(("cosmic_web::", "morphology::")):
        return web_draws(fn)
    if fn.ins == "":
        return [()]
    if fn.rust in M6:
        case, n = M6[fn.rust]
        rng = random.Random(fn.rust)
        return [case.sample(rng) for _ in range(n)]
    if fn.rust in POWER:
        rng = random.Random(fn.rust)
        return [POWER[fn.rust].sample(rng) for _ in range(150)]
    if fn.rust in SIGMA_FNS:
        return sigma_draws(fn.rust)
    if fn.rust in POOL_OF:
        kind = POOL_OF[fn.rust]
        if kind not in _pools:
            rng = random.Random(f"background {kind}")
            _pools[kind] = [BACKGROUND[POOL_CASE[kind]].sample(rng) for _ in range(150)]
        if fn.rust == "power_spectrum::log_bend":                                   # takes a scale factor
            return [(1.0 / (1.0 + z), *c) for z, *c in _pools[kind]]
        return _pools[kind]
    rng = random.Random(fn.rust)
    return [SAMPLES[fn.rust.replace("::", ".")](rng) for _ in range(150)]


# ── rows ────────────────────────────────────────────────────────────────────────────────────────────────────────────

def call(fn, flat):
    """The model's answer to flat arguments, as a list of cells."""
    args, k = [], 0
    for kind in fn.ins:
        width, make = RECORDS.get(kind, (1, None))
        args.append(make(*flat[k:k + width]) if make else flat[k])
        k += width
    assert k == len(flat), (fn.rust, flat)
    return spread(fn.model(*args))


def spread(x):
    return [c for y in x for c in spread(y)] if isinstance(x, (tuple, list)) else [x]


def token(kind, x):
    return G.i(x) if kind == "i" else G.f(x)


def answer(fn, flat):
    """A row's cells after its inputs: the refusal of a function that can fail, or a token a value."""
    try:
        got = call(fn, flat)
    except BrahmandaError as e:
        if fn.outs[0] != "!":
            raise
        return True, error.refusal(e)
    return False, [token(k, x) for k, x in zip(fn.outs.lstrip("!>"), got, strict=True)]


NAMES = list(dict.fromkeys(f.module for f in FNS))
SLICES = 12                     # the shares each module's rows are worked out in, by gen.py's processes
_rows, _answers = {}, {}


def rows(fn):
    """The function's rows, the edges and then the draws, as (its slice, its arguments). Functions whose draws are of the same
    cosmologies have them in the same slices, so that what the model keeps of a cosmology serves them all."""
    if fn.rust not in _rows:
        _rows[fn.rust] = [(j % SLICES, flat) for part in (EDGES.get(fn.rust, ()), draws(fn)) for j, flat in enumerate(part)]
    return _rows[fn.rust]


def draw(fns):
    """The rows of functions that share their draws: {function: its rows}."""
    return {FNS[i].rust: rows(FNS[i]) for i in fns}


def work(job):
    """The answers to some rows, each (its function, its number, its arguments): {(function, row): its cells}."""
    return {(FNS[i].rust, j): answer(FNS[i], flat) for i, j, flat in job}


def share(pool):
    """Draws every module's rows and works them out on the pool, for `module` to lay out; the last modules first, since they are the
    dearest."""
    together = {}
    for i, fn in enumerate(FNS):
        together.setdefault(POOL_OF.get(fn.rust) or (fn.module if fn.module in ("power", "halo", "mass_function", "sham") else fn.rust), []).append(i)
    for got in pool.imap_unordered(draw, together.values()):
        _rows.update(got)
    jobs = {(name, k): [] for name in reversed(NAMES) for k in range(SLICES)}
    for i, fn in enumerate(FNS):
        for j, (k, flat) in enumerate(rows(fn)):
            jobs[fn.module, k].append((i, j, flat))
    for got in pool.imap_unordered(work, jobs.values()):
        _answers.update(got)


def module(name):
    """The golden module of one Cyrius file."""
    m = G.Module(name)
    for fn in (f for f in FNS if f.module == name):
        kinds = "".join(CELLS.get(k, k) for k in fn.ins)
        for j, (_, flat) in enumerate(rows(fn)):
            ins = [token(k, x) for k, x in zip(kinds, flat, strict=True)]
            refused, cells = _answers.get((fn.rust, j)) or answer(fn, flat)
            m.row(fn.rust, fn.cls, ins if refused else ins or [G.NONE], cells)
    return m


MODULES = [lambda name=name: module(name) for name in NAMES]


# ── tests/parity_fns.cyr ────────────────────────────────────────────────────────────────────────────────────────────

def parity_fns(mark):
    most = 0                                                                         # the cells an f64 argument comes from
    for f in FNS:
        k = 0
        for kind in f.ins:
            k += RECORDS.get(kind, (1,))[0]
            most = max(most, k) if kind == "f" else most
    cells = max(len(f.outs.lstrip("!>")) for f in FNS)
    lines = [mark, "#", "# The replay's calls of the numeric functions (scripts/oracle/emit/physics.py), for tests/parity.tcyr.", "",
             "# Calls the function that the `n` bytes at `p` name on the row's inputs and records what it gives: 1, or 0 for no such",
             "# function. A cosmology argument is made a record with an empty A_s cache. One that can fail starts with 7.0 in each",
             "# cell of its output, which a refusal has to leave. One that fills a record is called again with that record laid over",
             "# each record argument.",
             "fn _par_fn(p, n, err: *BrahmandaError, text: *BrahmandaBuf): i64 {", f"    var out: f64[{cells}];", "    var in_at = &_par_in_val;",
             "    var k = 0;", f"    while (k < {cells}) {{", "        out[k] = 7.0;", "        k = k + 1;", "    }",
             *(f"    var x{k}: f64 = load64(in_at + {8 * k});" for k in range(most))]
    for f in FNS:
        args, records, k = [], [], 0
        for kind in f.ins:
            if kind == "C":
                records.append(k)
                args.append(f"&c{k}")
            elif kind in RECORDS:
                args.append(f"in_at + {8 * k}")
            else:
                args.append(f"x{k}" if kind == "f" else f"load64(in_at + {8 * k})")
            k += RECORDS.get(kind, (1,))[0]
        lines.append(f'    if (_par_eq(p, n, "{f.rust}") == 1) {{')
        for r in records:
            lines += [f"        var c{r}: BrahmandaCosmology;", f"        _par_cosmology(&c{r}, in_at + {8 * r});"]
        if f.outs[0] in "!>":
            lines.append(f"        var code = {f.port}(&out{''.join(', ' + a for a in args)}{', err' if f.outs[0] == '!' else ''});")
            lines += in_place(f, args, records)
            lines.append(f'        return 1 + _par_got_code(code, &out, "{f.outs[1:]}", err, text);')
        else:
            lines.append(f"        return 1 + {'_par_got(105, ' if f.outs == 'i' else '_par_got_f('}{f.port}({', '.join(args)}));")
        lines.append("    }")
    return "\n".join([y for x in lines for y in wrapped(x)] + ["    return 0;", "}"]) + "\n"


def in_place(f, args, records):
    """The lines that call it again with its result laid over each record argument: the same bits, whatever it overwrites."""
    if not records or len(f.outs) - 1 != RECORDS["C"][0]:
        return []
    out = ["        if (code == BRAHMANDA_ERR_NONE) {"]
    for r in records:
        out += [f"            {f.port}(&c{r}{''.join(', ' + a for a in args)}{', 0' if f.outs[0] == '!' else ''});",
                f"            _par_in_place(&out, &c{r}, {len(f.outs) - 1});", f"            _par_cosmology(&c{r}, in_at + {8 * r});"]
    return out + ["        }"]


def wrapped(line):
    """A line of code in pieces of at most 120 columns, broken after a comma and indented as `cyrius fmt` has it."""
    if len(line) <= 120:
        return [line]
    cut = line.rindex(", ", 0, 119) + 1
    return [line[:cut], " " * (len(line) - len(line.lstrip()) + 2) + line[cut + 1:]]
