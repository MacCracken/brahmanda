"""The golden module `orbital`: the bridge to falak, bit for bit (ADR 009), and the table its suite holds whole orbits to. tests/orbital.tcyr replays it.

`run` is falak_propagate_cowell with the halo's pull, as model/orbital.py has them both: a row gives the code, 0 or FALAK_ERR_MATH's 2, and the state.
The arguments are the truth gate's (truth/cases.py), then hostile ones, then each check on both sides. The record's JSON rows are of the kinds that
emit/json.py makes of 1.0.1's records.
"""
import math
import random

import golden as G
import published as P
from emit import error
from emit import json as EJ
from model import cosmology as MC
from model import jsontext as J
from model import orbital as MO
from model.num import BrahmandaError
from truth import cases as T
from truth import orbital as TO
from truth import real as R

NAN, INF = math.nan, math.inf
SPECIAL = [0.0, -0.0, INF, -INF, NAN, 5e-324, 1.7976931348623157e308, -1.0, 1.0, 1e-300, 1e300, 1e155, 1e-155, 1e-10, 1e21]
KPC, GYR = MO.MH.KPC_M, 31557600000000000.0
FALAK_MATH = 2                                                      # FALAK_ERR_MATH
LEO = (1.5e12, 299.0, 299.0 / 9.56, 9.56)                          # Sohn et al.'s middle halo
J.STRUCTS["OrbitalHalo"] = [(name, "f64", "") for name in MO.Halo._fields]


def made(*a):
    return MO.orbital_halo(a[:4], a[4], a[5], MC.Cosmology(*a[6:]))


def wild(r, x):
    """x with one to three of its numbers made extreme."""
    x = list(x)
    for k in r.sample(range(len(x)), r.choice((1, 1, 2, 3))):
        x[k] = r.choice(SPECIAL) if r.random() < 0.7 else x[k] * 2.0 ** r.randrange(-400, 400)
    return x


def halo_rows(r):
    planck = tuple(MC.planck2018())
    base = (*LEO, 299.0, 1)
    rows = [(*base, *planck), (*base[:4], 0.0, 0, *planck)]
    for _ in range(200):
        m, r_s, conc, edge, _, _ = T.orbital_halo_args(r)
        rows.append((m, r_s * conc, r_s, conc, edge, r.choice((0, 1)), *T.with_lambda(r)))
    rows += [(*wild(r, r.choice(rows)[:5]), r.choice((0, 1)), *planck) for _ in range(150)]
    rows += [(*(x if j == k else v for j, v in enumerate(base[:5])), 1, *planck) for k in range(5) for x in (*SPECIAL, -0.5, -5e-324)]
    rows += [(*base[:5], flag, *planck) for flag in (-1, 0, 2, 2 ** 62, -2 ** 63)]
    rows += [(1e-40, 1.0, 31.0, conc, 0.0, 0, *planck) for conc in (1e-150, 1e-155, 1e-161, 1e-162, 1e-170, 5e-324)]      # its square underflows
    rows += [(*base[:3], conc, 299.0, 0, *planck) for conc in (math.nextafter(0.5, 0.0), 0.5, math.nextafter(0.5, 1.0))]   # the series' switch
    c = MC.planck2018()
    for flag in (0, 1):                                             # what is no constant that pushes, on both sides
        for changed in ({"w0": math.nextafter(-1.0, 0.0)}, {"w0": math.nextafter(-1.0, -2.0)}, {"wa": 5e-324}, {"wa": -0.0}, {"omega_lambda": 0.0},
                        {"omega_lambda": -0.0}, {"omega_lambda": -5e-324}, {"omega_lambda": NAN}, {"omega_lambda": INF}, {"h0_si": 1e160}, {"w0": NAN}):
            rows.append((*base[:5], flag, *c._replace(**changed)))
    return rows


def pull_rows(r):
    leo = MO.orbital_halo(LEO, 299.0, 1, MC.planck2018())
    rows = []
    for _ in range(400):
        h = T.a_halo(r)
        rows.append((*h, *T.orbital_place(r, h)))
    rows += [tuple(wild(r, r.choice(rows))) for _ in range(300)]
    edge, near = leo.r_edge_m, 1e-10                               # about the edge, and about the centre, r³ = 1e-30
    beside = lambda x: (math.nextafter(x, 0.0), x, math.nextafter(x, INF))                                                  # noqa: E731
    rows += [(*leo, d, 0.0, 0.0) for x in (edge, near, 0.5 * leo.r_s_m) for d in beside(x)]
    rows += [(*leo, *at) for at in ((0.0, 0.0, 0.0), (-0.0, 0.0, -0.0), (0.0, 1e-200, 0.0), (1e103, 0.0, 0.0), (1e200, 0.0, 0.0))]
    rows += [(*(x if j == k else v for j, v in enumerate(leo)), KPC, -2.0 * KPC, 0.0) for k in range(4) for x in (*SPECIAL, -5e-324)]
    return rows


def run_rows(r):
    leo, open_ = (MO.orbital_halo(LEO, edge, 0, MC.planck2018()) for edge in (299.0, 0.0))
    s = (260.6 * KPC, 0.0, 0.0, 167900.0, 101000.0, 0.0)
    step = GYR / 500
    rows = [(*h, 1.0, *s, total, step) for h in (leo, open_) for total in (0.0, step, -0.5 * GYR, GYR, 0.3 * step, 7.5 * step, 7.0000001 * step, -0.0)]
    for _ in range(60):
        *x, dt = T.orbital_state(r)
        rows.append((*x, dt * r.choice((1.0, 3.0, 20.0, r.uniform(1.0, 40.0))), abs(dt)))
    for _ in range(25):                                             # over the edge and back
        h = T.a_halo(r)
        h = h._replace(r_edge_m=h.r_s_m * T.lg(r, 0.5, 5.0))
        d = h.r_edge_m
        fast = math.sqrt(MO.pull(h._replace(push_per_s2=0.0), (d, 0.0, 0.0))[0] * -d)
        rows.append((*h, 1.0, *(0.95 * d * c for c in T.direction(r)), *(fast * r.uniform(0.3, 1.2) * c for c in T.direction(r)), 3.0 * d / fast, 0.05 * d / fast))
    rows += [(*leo, 1.0, KPC, 0.0, 0.0, 0.0, 0.0, 0.0, step, step / 50), (*leo, 1.0, *(0.0 for _ in range(6)), step, step / 5)]     # through the centre, and at it
    rows += [(*(x if j == k else v for j, v in enumerate(leo)), 1.0, *s, step, step) for k in range(4) for x in (NAN, INF, -1.0, 0.0)]
    return rows


def eq_rows(r):
    rows = []
    for _ in range(60):
        h = list(T.a_halo(r))
        other = list(h)
        k = r.randrange(5)
        if k < 4:
            other[k] = r.choice((math.nextafter(h[k], INF), -h[k], NAN))
        rows.append((*h, *other))
    return rows


def ran(*c):
    try:
        return [G.i(0), *map(G.f, MO.cowell(MO.Halo(*c[:4]), c[4], c[5:11], c[11], c[12]))]
    except MO.FalakMath:
        return [G.i(FALAK_MATH)]


# name: (its rows, a letter an input after the first ones, which are f64s, the answer's tokens, its class)
FNS = {
    "halo": (halo_rows, lambda c: [G.f(x) for x in c[:5]] + [G.i(c[5])] + [G.f(x) for x in c[6:]], lambda *c: [G.f(x) for x in made(*c)], "C"),
    "pull": (pull_rows, lambda c: [G.f(x) for x in c], lambda *c: [G.f(x) for x in MO.pull(MO.Halo(*c[:4]), c[4:])], "C"),
    "run": (run_rows, lambda c: [G.f(x) for x in c], ran, "C"),
    "eq": (eq_rows, lambda c: [G.f(x) for x in c], lambda *c: [G.i(int(all(x == y for x, y in zip(c[:4], c[4:]))))], "A"),
}


def emit():
    m = G.Module("orbital")
    for name, (rows, ins, answer, cls) in FNS.items():
        for x in rows(random.Random(name)):
            try:
                got = answer(*x)
            except BrahmandaError as e:
                got = error.refusal(e)
            m.row(f"orbital::{name}", cls, ins(x), got)
    for doc in sum(EJ.type_docs("OrbitalHalo", random.Random("json")), []):
        EJ.read_row(m, "OrbitalHalo", doc)
    return m


# ── what the suite holds whole orbits to ────────────────────────────────────────────────────────────────────────────

# An orbit: what it is; the halo's edge (kpc) and whether dark energy pushes; the pericentre (kpc) and the speed there (km/s).
ORBITS = [("inside the edge all the way", 299.0, 0, 20.0, 200.0), ("in a halo without an edge", 0.0, 0, 60.0, 300.0),
          ("the same, with dark energy's push", 0.0, 1, 60.0, 300.0), ("out of the cusp, 19 times as far out as in", 299.0, 0, 2.0, 300.0),
          ("outside the edge all the way, where it is Kepler's", 10.0, 0, 50.0, 70.0), ("over the edge and back", 299.0, 0, 60.0, 340.0),
          ("the same, with dark energy's push", 299.0, 1, 60.0, 340.0)]


def table(name, about, width, rows, text):
    out = [f"# {x}" for x in about] + [f"var {name}: f64[{width * len(rows)}] = {{"]
    for head, row in rows:
        out += [f"    # {head}"] + [f"    {text(repr(x))}," for x in row]
    return [*out, "};", ""]


def _real(h):
    return [R.Real(x) for x in h]


def orbits():
    """ORBITS, each worked out exactly."""
    planck, out = MC.planck2018(), []
    with R.wide_range():
        for what, edge, push, near, speed in ORBITS:
            h, near, speed = MO.orbital_halo(LEO, edge, push, planck), near * KPC, speed * 1000.0
            far, period, angle = TO.orbit(_real(h), R.Real(near), R.Real(speed))
            c, s = R.cos(angle), R.sin(angle)
            out.append((what, [*h, near, speed, *map(float, (far, period, near * c, near * s, -speed * s, speed * c))]))
    return out


def papers():
    """(Leo I's distance and speeds, and by how much more the first paper's halos hold it uncut; its three halos; the second paper's one): what
    two papers print, and the exact values. constants.py --self-test changes each of their numbers, and this has to change with it."""
    planck, leo = MC.planck2018(), []
    with R.wide_range():
        paper = P.sohn13()
        r, v_rad, v_tan = now = [float(paper[k]) for k in ("r", "v_rad", "v_tan")]
        for it in paper["halos"]:
            m, conc, r_vir, v = (float(it[k]) for k in ("m", "c", "r_vir", "v_esc"))
            cut, whole = (_real(MO.orbital_halo((m, r_vir, r_vir / conc, conc), edge, 0, planck)) for edge in (r_vir, 0.0))
            near, ago = TO.last_pericentre(cut, R.Real(r * KPC), R.Real(v_rad * 1000.0), R.Real(v_tan * 1000.0))
            speeds = [float(TO.escape_speed(h, R.Real(r * KPC)) / 1000) for h in (cut, whole)]
            leo.append((f"{it['m']} solar masses", [m, conc, r_vir, v, *speeds, *map(float, it["peri"] + it["ago"]), float(near / R.Real(KPC)), float(ago / R.Real(GYR))]))
        more = [float(x) for x in paper["without_cut"]]
        paper = P.bk13()
        m, conc, d = (float(paper[k]) for k in ("m", "c", "r"))
        h0 = R.Real(paper["H0"]) * 1000 / R.Real(MO.MH.MPC_M)
        r_vir = float(R.cbrt(2 * R.Real(MO.MH.G) * R.Real(m) * R.Real(MO.MH.M_SUN) / (R.Real(paper["delta"]) * h0 * h0)) / R.Real(KPC))
        whole, cut = (_real(MO.orbital_halo((m, r_vir, r_vir / conc, conc), edge, 0, planck)) for edge in (0.0, d))
        free = ("7e11 solar masses", [m, conc, r_vir, *(float(paper[k]) for k in ("v", "v_cut")),
                                      *(float(TO.escape_speed(h, R.Real(d * KPC)) / 1000) for h in (whole, cut))])
    return [*now, *more], leo, free


def truth_file(mark, text):
    """tests/orbital_truth.cyr: whole orbits, and Leo I's, worked out exactly, and what the papers print. `text` writes a number positionally."""
    whole, ((r, v_rad, v_tan, least, most), leo, free) = orbits(), papers()
    lines = [mark, "#", "# What tests/orbital.tcyr holds whole orbits to: exact values (scripts/oracle/truth/orbital.py), and what two papers",
             "# print (scripts/oracle/published.py). Distances in the halo's record and in the orbits are in m, speeds in m/s, times",
             "# in s.", "",
             f"const ORBITS = {len(whole)};", "const ORBIT = 12;", f"const LEO_R_KPC = {text(repr(r))};", f"const LEO_V_RAD_KM_S = {text(repr(v_rad))};",
             f"const LEO_V_TAN_KM_S = {text(repr(v_tan))};", f"const SOHN_UNCUT_FROM_KM_S = {text(repr(least))};",
             f"const SOHN_UNCUT_TO_KM_S = {text(repr(most))};", ""]
    lines += table("_orbits", ["An orbit in 1.5e12 solar masses: the halo's record (4); the pericentre and the speed there; the apocentre; the time to",
                               "the next pericentre; and the place there (x, y) and the velocity, for a start on the x axis along y."], 12, whole, text)
    lines += table("_sohn", ["Leo I in Sohn et al. (2013): the halo's mass, concentration and virial radius (kpc); the paper's speed of escape",
                             "(km/s), with the halo cut there, and the exact ones with the cut and without; the paper's last pericentre (kpc) and",
                             "its error, and how long ago (Gyr) and its error; and the exact ones."], 12, leo, text)
    lines += table("_boylan", ["Leo I in Boylan-Kolchin et al. (2013): the halo's mass, concentration and virial radius (kpc); the paper's speeds of",
                               "escape (km/s), without a cut and with one at Leo I; and the exact ones."], 7, [free], text)
    return "\n".join(lines).rstrip("\n") + "\n"
