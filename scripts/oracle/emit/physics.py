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
import math
import random
from typing import Callable, NamedTuple

import golden as G
from emit import error
from model import background as MB
from model import cosmology as MC
from model.num import BrahmandaError
from truth import cases as T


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
]
RECORDS = {"C": (13, MC.Cosmology)}          # a record argument: its cells, and the model's type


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
EDGES = {
    **{name: [*c.edges, *background_edges()] for name, c in BACKGROUND.items() if name.rpartition("::")[2] not in ("sachs_wolfe",
                                                                                                                   "integrated_sachs_wolfe")},
    "cosmology::Cosmology::new": new_edges(),
    "cosmology::FilterFunction::window": [(k, *x) for k in (0, 1, 2, 3, -1, 2 ** 62) for x in x_edges()],
    "power_spectrum::tophat_window_deriv": x_edges(),
}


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
}


# The background's functions take three kinds of argument from the truth gate's samplers: a redshift in the past or the
# future, one in the past, and one for the age. Each kind is drawn once, for every function that takes it: a draw checks
# E² at 4,001 points (truth/cases.py's `physical`).
POOL_OF = {**{f"power_spectrum::{n}": "past and future" for n in ("dark_energy_eos", "dark_energy_density_ratio",
                                                                    "hubble_parameter_ratio", "growth_factor", "growth_factor_w",
                                                                    "growth_rate")},
           **{f"power_spectrum::{n}": "past" for n in ("comoving_distance", "luminosity_distance", "distance_modulus",
                                                        "angular_diameter_distance", "comoving_volume_element", "lookback_time")},
           "power_spectrum::age_of_universe": "age"}
POOL_CASE = {"past and future": "power_spectrum::hubble_parameter_ratio", "past": "power_spectrum::comoving_distance",
             "age": "power_spectrum::age_of_universe"}
_pools = {}


def draws(fn):
    """The function's sampled arguments: 150 sets drawn as the truth gate draws them, one for a function of none."""
    if fn.ins == "":
        return [()]
    if fn.rust in POOL_OF:
        kind = POOL_OF[fn.rust]
        if kind not in _pools:
            rng = random.Random(f"background {kind}")
            _pools[kind] = [BACKGROUND[POOL_CASE[kind]].sample(rng) for _ in range(150)]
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


def module(name):
    """The golden module of one Cyrius file."""
    m = G.Module(name)
    for fn in (f for f in FNS if f.module == name):
        kinds = "".join("f" * RECORDS[k][0] if k in RECORDS else k for k in fn.ins)
        outs = fn.outs.lstrip("!>")
        for flat in [*EDGES.get(fn.rust, ()), *draws(fn)]:
            ins = [token(k, x) for k, x in zip(kinds, flat, strict=True)]
            try:
                got = call(fn, flat)
            except BrahmandaError as e:
                if fn.outs[0] != "!":
                    raise
                m.row(fn.rust, fn.cls, ins, error.refusal(e))
                continue
            m.row(fn.rust, fn.cls, ins or [G.NONE], [token(k, x) for k, x in zip(outs, got, strict=True)])
    return m


MODULES = [lambda name=name: module(name) for name in dict.fromkeys(f.module for f in FNS)]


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
            if kind in RECORDS:
                records.append(k)
                args.append(f"&c{k}")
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
