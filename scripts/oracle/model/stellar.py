"""src/stellar.cyr, the bridge to tara, in binary64 (ADR 010): which stars are leaving the main sequence, and when a star that dies was born.

Not of 1.0.1. The life on the main sequence is tara_sse_ms_lifetime_myr, in tara's order of operations and with the coefficients that lib/tara.cyr
has (Hurley, Pols & Tout 2000, eqs. 4, 5 and 7; x, their eq. 6, is that of Hurley's SSE code instead: truth/stellar.py; tara 2.1.2's
scripts/oracle/model/sse.py). A whole life is one that tara's own model gave
(tara_lives.py), so `birth_redshift` knows the stars of that record alone; `born` takes any life.
"""
import functools
import math
import re
from pathlib import Path

import tara_lives

from . import background as MB
from . import num as N

LEAST, MOST = 0.1, 100.0                # M☉: the masses tara's fits are for
Z_LEAST, Z_MOST = 0.0001, 0.03          # the metallicities they are for
SETTLED = 2.0 ** -33                    # a step of Newton's this much of u, or of 1, is the last: the error left is its square
TRIES = 200
TOO_LARGE = 2.0 ** 512                  # its square is past an f64
FARTHEST = 2.0 ** 498                   # 8e149: a² leaves an f64's range beyond (background.a2_terms)
NONE_LEAVES = "no star of 0.1 to 100 solar masses leaves the main sequence then"
TARA = Path(__file__).resolve().parents[3] / "lib" / "tara.cyr"


# ── tara's life on the main sequence ────────────────────────────────────────────────────────────────────────────────

@functools.cache
def coefficients():
    """{17: the decimals of a polynomial in ζ, ..., 21: a number's} as lib/tara.cyr writes them."""
    text, out = TARA.read_text(encoding="utf-8"), {}
    for k in (17, 18, 19, 20, 22, 24, 25):
        cells = re.search(rf"^var _TARA_SSE_A{k}: f64\[5\] = \{{(.*?)\}};", text, re.M | re.S)[1]
        out[k] = [x.strip() for x in cells.split(",") if x.strip()]
        if len(out[k]) != 5:
            raise ValueError(f"lib/tara.cyr: a{k} has {len(out[k])} terms")
    for k in (21, 23, 26):
        out[k] = re.search(rf"^const _TARA_SSE_A{k}_CONST = (-?[\d.]+);", text, re.M)[1]
    return out


@functools.cache
def _doubles():
    return {k: [float(x) for x in v] if isinstance(v, list) else float(v) for k, v in coefficients().items()}


def _coeff(k, ze):
    a = _doubles()[k]
    s = a[4]
    for x in reversed(a[:4]):
        s = s * ze + x
    return s


@functools.lru_cache(4096)
def _at(metallicity):
    """What the life takes from the metallicity alone."""
    ze = N.log10(metallicity / 0.02)
    low_z = N.min_(0.98 - 100.0 / 7.0 * (metallicity - 0.001), 0.99)
    return [_coeff(k, ze) for k in (17, 18, 19, 20, 22, 24, 25)], N.max_(N.max_(0.95 - 10.0 / 3.0 * (metallicity - 0.01), low_z), 0.95)


def ms_lifetime_myr(mass, metallicity):
    """tara_sse_ms_lifetime_myr, for a mass above 0 and a metallicity inside tara's range."""
    (a17, a18, a19, a20, a22, a24, a25), floor = _at(metallicity)
    a = _doubles()
    m2 = mass * mass
    m4 = m2 * m2
    m55 = N.powf(mass, 5.5)
    m7 = m4 * m2 * mass
    num = a17 + a18 * m4 + a19 * m55 + m7
    den = a20 * m2 + a[21] * m7
    t = 0.0 if den <= 0.0 else num / den
    if t <= 0.0:
        return 0.0
    most = N.max_(a22 / N.powf(mass, a[23]), a24 + a25 / N.powf(mass, a[26]))
    return N.max_(N.max_(1.0 - 0.01 * most, 0.5), floor) * t


# ── the time after a redshift and before ────────────────────────────────────────────────────────────────────────────

class Clock:
    """The time before z, over u = ln((1 + z′)/(1 + z)): the core's age integrand, and the millions of years that a unit of its integral is."""

    def __init__(self, z, c):
        above = 1.0 + z
        part = above - 1.0
        rest = (1.0 - (above - part)) + (z - part)          # 1 + z is above + rest, exactly
        self.c, self.a0 = c, 1.0 / above
        self.unit = N.div(self.a0, c.h0_si * MB.GYR_S) * 1000.0
        self.slip = math.fma(self.a0, above, -1.0) + self.a0 * rest     # a0 (1 + z) - 1: how far the rounded a0 is from its place
        self.now = self.f(0.0)

    def f(self, t):
        r = N.exp(-t)
        return N.div(r, N.sqrt(MB.a2_e2(self.a0 * r, self.c)))

    def since(self, u):
        return (MB.march(self.f, self.a0, self.c, u) + self.slip * (self.f(u) - self.now)) * self.unit


def born(life, z, c):
    """The redshift `life` millions of years before z, when there is one: Newton's steps from z, none to more than 2u + 1, held inside what is known
    to be too late and too early. A NaN where they do not settle."""
    k = Clock(z, c)
    u = late = got = 0.0
    early = math.inf
    for _ in range(TRIES):
        step = N.div(life - got, k.f(u) * k.unit)
        to = u + step
        done = abs(step) <= SETTLED * N.min_(to, 1.0)
        if not done:
            far = 2.0 * u + 1.0
            if to > far:
                to = far
            if not late < to < early:
                to = late + 0.5 * (early - late) if early < math.inf else far
                done = not late < to < early
        if done:
            return z + (1.0 + z) * N.exp_m1(to)
        u = to
        got = k.since(u)
        if got != got:
            break
        if got <= life:
            late = u
        if got >= life:
            early = u
    return N.NAN


# ── the two functions ───────────────────────────────────────────────────────────────────────────────────────────────

def _check_z(z, context):
    N.require_finite(z, context)
    if z < 0.0:
        raise N.invalid_structure("stellar: z must be non-negative")


def _check_metallicity(metallicity, context):
    N.require_finite(metallicity, context)
    if metallicity < Z_LEAST or metallicity > Z_MOST:
        raise N.invalid_galaxy("stellar: the metallicity must be from 0.0001 to 0.03, by mass")


def turnoff_mass(z, z_form, metallicity, c):
    context = "stellar_turnoff_mass"
    _check_z(z, context)
    N.require_finite(z_form, context)
    _check_metallicity(metallicity, context)
    if z_form <= z:
        raise N.invalid_structure("stellar_turnoff_mass: z_form must be above z")
    if z_form >= TOO_LARGE:
        raise N.computation(context, "z_form is too large to integrate to")
    if not MB.reaches(z_form, c) or not MB.ever(z_form, c):
        raise N.computation(context, "the universe is never at this redshift")
    t = N.ensure_finite(Clock(z, c).since(N.ln_1p((z_form - z) / (1.0 + z))), context)
    lo, hi = LEAST, MOST
    if t > ms_lifetime_myr(lo, metallicity) or t < ms_lifetime_myr(hi, metallicity):
        raise N.computation(context, NONE_LEAVES)
    while True:
        mid = lo + 0.5 * (hi - lo)
        if mid <= lo or mid >= hi:
            return lo
        if ms_lifetime_myr(mid, metallicity) >= t:
            lo = mid
        else:
            hi = mid


def birth_redshift(mass, metallicity, z, c):
    context = "stellar_birth_redshift"
    N.require_finite(mass, context)
    _check_metallicity(metallicity, context)
    _check_z(z, context)
    if mass < LEAST or mass > MOST:
        raise N.invalid_galaxy("stellar_birth_redshift: the mass must be from 0.1 to 100 solar masses")
    age = MB.age_of_universe(z, c)
    life = tara_lives.recorded()[mass, metallicity]
    if life >= age * 1000.0:
        raise N.computation(context, "the star lives longer than the universe is old")
    at = born(life, z, c)
    if not at <= FARTHEST:
        raise N.computation(context, "the birth is at no redshift up to 8e149")
    return at
