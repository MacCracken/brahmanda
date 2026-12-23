"""The golden module `stellar`: the bridge to tara, bit for bit (ADR 010), and the exact answers its suite holds a few of its own to.
tests/stellar.tcyr replays it.

A row `life` is a star's life on the main sequence and its whole life by lib/tara.cyr, held to what tara's own reference model gave (tara_lives.py): the
bridge takes both from there.
The other arguments are the truth gate's (truth/cases.py), then hostile ones, then each check on both sides.
"""
import math
import multiprocessing
import random

import golden as G
import tara_lives
from emit import error
from emit.orbital import table
from model import cosmology as MC
from model import stellar as MS
from model.num import BrahmandaError
from truth import background as TB
from truth import cases as T
from truth import real as R
from truth import stellar as TS

NAN, INF = math.nan, math.inf
SPECIAL = [0.0, -0.0, INF, -INF, NAN, 5e-324, 1.7976931348623157e308, -1.0, 1.0, 1e-300, 1e300, 1e-10, 1e21]
STARS, LIVES = tara_lives.recorded(), tara_lives.both()
PLANCK = tuple(MC.planck2018())


def beside(x):
    return math.nextafter(x, -INF), x, math.nextafter(x, INF)


def wild(r, x, keep=()):
    """x with one to three of its numbers made extreme, but for those at `keep`."""
    x = list(x)
    for k in r.sample([k for k in range(len(x)) if k not in keep], r.choice((1, 1, 2, 3))):
        x[k] = r.choice(SPECIAL) if r.random() < 0.6 else x[k] * r.choice((0.5, 0.9, 1.1, 2.0, 2.0 ** r.randrange(-400, 400)))
    return tuple(x)


def odd_cosmologies():
    """What Planck's becomes when a field is changed: without a beginning, without matter, bouncing, empty, or not a number."""
    c = MC.planck2018()
    alone = {"omega_m": 0.0, "omega_r": 0.0, "omega_k": 0.0, "omega_lambda": 1.0}
    return [tuple(c._replace(**x)) for x in (
        alone, {**alone, "w0": -0.9}, {**alone, "w0": -0.999}, {**alone, "w0": -1.1}, {"omega_m": 0.0, "omega_k": 0.3}, {"omega_lambda": -1.0},
        {"omega_k": -1.5, "omega_lambda": 2.2}, {"omega_lambda": 0.0}, {"w0": 0.5}, {"w0": -3.0}, {"w0": 80.0, "wa": -130.0}, {"h0_si": 0.0}, {"h0_si": INF},
        {"h0_si": 1e-300}, {"omega_m": NAN}, {"omega_m": 1e300}, {"h0_si": 1e-20}, {"h0_si": 1e-15})]


def alone(w0):
    """Planck's, of dark energy alone: with w0 a little above -1, births go back past the redshifts of an f64."""
    return tuple(MC.planck2018()._replace(omega_m=0.0, omega_r=0.0, omega_k=0.0, omega_lambda=1.0, w0=w0))


def drawn(r):
    """A maker of cosmologies for the truth gate's samples: one of 60 that have a beginning, or in one of twenty rows an uneven one. To draw a new one
    for each row would take longer than all the rest."""
    pool, odd = [T.cosmo_age(r, 0.0) for _ in range(60)], [T.uneven(r)[1:] for _ in range(15)]
    return lambda r, *_: r.choice(pool if r.random() < 0.95 else odd)


def life_rows(_):
    return list(STARS)


def turnoff_rows(r):
    base, draw = (0.0, 10.0, 0.02, *PLANCK), drawn(r)
    rows = [base] + [T.stellar_turnoff_args(r, lambda r: T.a_time(r, draw)) for _ in range(500)] + [T.stellar_turnoff_args(r, T.an_uneven_time) for _ in range(10)]
    rows += [wild(r, r.choice(rows)) for _ in range(150)]
    rows += [(*base[:k], x, *base[k + 1:]) for k in range(3) for x in SPECIAL]
    rows += [(*base[:2], x, *PLANCK) for end in (0.0001, 0.03) for x in beside(end)]
    rows += [(z, z_form, 0.02, *PLANCK) for z in (0.0, 1.0, 1100.0) for z_form in beside(z)]
    rows += [(0.0, x, 0.02, *PLANCK) for x in (2e-4, 2.4e-4, 2.5e-4, 3e-4, 1e5, 1e10, 1e77, 1e160)] + [(12.0, 1e300, 0.001, *PLANCK), (1e10, 1e11, 0.02, *PLANCK)]
    rows += [(0.0, x, 0.02, *PLANCK) for x in beside(MS.TOO_LARGE)] + [T.STEEP_TURNOFF]
    rows += [(0.0, x, m, *PLANCK) for x in (2.29e-4, 2.35e-4) for m in (0.0001, 0.02, 0.03)]                              # the heaviest star's life, by its metals
    young = PLANCK[0:10] + (PLANCK[10] / 400.0,) + PLANCK[11:]                          # 5,500 Gyr: about the life of the lightest star
    rows += [(0.0, z_form, m, *young) for z_form in (3.0, 10.0, 30.0, 1000.0) for m in (0.0001, 0.001, 0.02)]
    return rows + [(z, z_form, 0.004, *c) for c in odd_cosmologies() for z, z_form in ((0.0, 0.5), (1.0, 5.0), (0.0, 1e4))]


def birth_rows(r):
    stars, draw = list(STARS), drawn(r)
    base = (8.0, 0.02, 2.0, *PLANCK)
    rows = [base] + [(m, z, 0.0, *PLANCK) for m, z in stars[:115]]                       # the whole grid of masses, dying today
    while len(rows) < 600:
        age, z, *f = T.a_moment(r, draw)
        young = [s for s in stars if STARS[s] < age or r.random() < 0.02]                # and a few that outlive the universe
        if young:
            rows.append((*r.choice(young), z, *f))
    rows += [wild(r, r.choice(rows), keep=(0, 1)) for _ in range(150)]
    rows += [(*base[:k], x, *base[k + 1:]) for k in range(3) for x in SPECIAL if k == 2 or (k, x) != (0, 1.0)]
    rows += [(x, 0.02, 2.0, *PLANCK) for x in (math.nextafter(0.1, 0.0), math.nextafter(100.0, INF))]
    rows += [(8.0, x, 2.0, *PLANCK) for x in (math.nextafter(0.0001, 0.0), math.nextafter(0.03, 1.0))]
    rows += [(8.0, 0.02, x, *PLANCK) for x in (1e-300, 25.0, 40.0, 50.0, 60.0, 1e3, 1e139, 1e141, 1e300)]
    hold = lambda age, life: PLANCK[0:10] + (PLANCK[10] * age / life,) + PLANCK[11:]                                       # noqa: E731
    age = 1000.0 * MS.MB.age_of_universe(0.0, MC.planck2018())
    flat = tuple(MC.from_valid_params(0.7, 1.0, 0.049, 0.0, 9.2e-5, 0.965, 0.811, -1.0, 0.0, 2.7255))
    old = 1000.0 * MS.MB.age_of_universe(5.0, MC.Cosmology(*flat))
    for m in (1.0, 8.0, 100.0):                                     # the same at z = 5, where the search ends with nothing left to halve
        rows += [(m, 0.02, 5.0, *flat[:10], flat[10] * old / (STARS[m, 0.02] * (1.0 + x)), *flat[11:]) for x in (1e-14, 1e-13, 1e-12, 1e-11, 1e-9)]
    rows += [(m, 0.02, z, *birth) for w0 in (-0.9, -0.99, -0.995, -0.9999) for birth in [alone(w0)] for m in (0.1, 0.5, 1.0) for z in (0.0, 0.1)]
    for x in (100.0, 148.0, 149.8, 150.0, 155.0, 158.5, 161.0, 163.0):          # ... to 1 + z = 10^x, on both sides of the farthest it gives
        w0, life = -0.999, STARS[1.0, 0.02]
        spent = -math.expm1(-1.5 * (1.0 + w0) * x * math.log(10.0))
        rows.append((1.0, 0.02, 0.0, *alone(w0)[:10], spent / (1.5 * (1.0 + w0) * MS.MB.GYR_S * life / 1000.0), *alone(w0)[11:]))
    for m in (1.0, 8.0, 100.0):                                     # a universe as old as the star, to a few parts in 2^53, and a little older
        rows += [(m, 0.02, 0.0, *hold(age, STARS[m, 0.02] * (1.0 + x))) for x in (-1e-15, -2.3e-16, 0.0, 2.3e-16, 1e-15, 4e-15, 1e-13, 1e-10, 1e-6, 1e-3)]
    return rows + [(m, 0.001, z, *c) for c in odd_cosmologies() for m, z in ((1.0, 0.0), (8.0, 1.0), (100.0, 5.0), (0.1, 0.0))]


# name: (its rows, the model)
FNS = {"life": (life_rows, lambda m, z: LIVES[m, z]),
       "turnoff_mass": (turnoff_rows, lambda *x: MS.turnoff_mass(*x[:3], MC.Cosmology(*x[3:]))),
       "birth_redshift": (birth_rows, lambda *x: MS.birth_redshift(*x[:3], MC.Cosmology(*x[3:])))}


def rows_of(name):
    return FNS[name][0](random.Random(name))


def answers(name, rows):
    out = []
    for x in rows:
        try:
            got = FNS[name][1](*x)
            out.append([G.f(v) for v in (got if isinstance(got, tuple) else (got,))])
        except BrahmandaError as e:
            out.append(error.refusal(e))
    return out


def emit():
    m, parts = G.Module("stellar"), 8
    with multiprocessing.get_context("fork").Pool(4) as pool:
        for name, rows in zip(FNS, pool.map(rows_of, FNS, 1)):
            got = pool.starmap(answers, [(name, rows[k::parts]) for k in range(parts)], 1)
            for n, x in enumerate(rows):
                m.row(f"stellar::{name}", "C", [G.f(v) for v in x], got[n % parts][n // parts])
    return m


# ── what the suite holds the two functions to ───────────────────────────────────────────────────────────────────────

TURNOFFS = [(z, z_form, metal) for metal in (0.02, 0.0001)
            for z, z_form in ((0.0, 10.0), (2.0, 10.0), (0.0, 1.0), (5.0, 6.0), (0.0, 1100.0), (10.0, 10.056))]
BIRTHS = [(m, metal, z) for metal in (0.02, 0.0001) for m, z in ((8.0, 2.0), (1.0, 0.0), (3.0, 1.0), (100.0, 0.0), (25.0, 8.0))]


AGED = 0.9732, 0.02, 0.0                                            # it has lived 0.9993 of the universe's age: the least error in that is much in z


def truth_file(mark, text):
    """tests/stellar_truth.cyr: a few answers for Planck's universe, worked out exactly. `text` writes a number positionally."""
    with R.wide_range():
        c = TB.Cosmo(PLANCK)
        turnoffs = [(f"z = {z:g}, born at {zf:g}, Z = {m}", [z, zf, m, float(TS.turnoff_mass(R.Real(z), R.Real(zf), R.Real(m), c))]) for z, zf, m in TURNOFFS]
        exact = lambda m, metal, z: [m, metal, z, STARS[m, metal], float(TS.born(R.Real(STARS[m, metal]), R.Real(z), c))]              # noqa: E731
        aged = [("The exact redshift is good to a part in 1e12, no more", exact(*AGED))]
        births = [(f"{m:g} solar masses, Z = {metal}, z = {z:g}", exact(m, metal, z))
                  for m, metal, z in BIRTHS]
    lines = [mark, "#", "# What tests/stellar.tcyr holds the bridge to, for Planck 2018: exact values (scripts/oracle/truth/stellar.py), and",
             "# the lives that tara's own reference model gives (scripts/oracle/tara_lives.py).", "",
             f"const TURNOFFS = {len(turnoffs)};", f"const BIRTHS = {len(births)};", ""]
    lines += table("_turnoffs", ["A redshift, the one the population was born at, its metallicity, and the mass (solar) that is leaving the main",
                                 "sequence."], 4, turnoffs, text)
    lines += table("_births", ["A star's initial mass (solar), its metallicity, the redshift it dies at, its life (millions of years), and the",
                               "redshift it was born at."], 5, births, text)
    lines += table("_aged", ["The same of a star that has lived nearly as long as the universe."], 5, aged, text)
    return "\n".join(lines).rstrip("\n") + "\n"
