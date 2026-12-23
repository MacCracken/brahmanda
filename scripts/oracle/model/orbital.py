"""src/orbital.cyr, the bridge to falak, in binary64 (ADR 009): an NFW halo in falak's units, its pull, and falak's integrator about it.

Not of 1.0.1. `cowell` is falak_propagate_cowell with the halo's pull as its perturbation, in falak's order of operations: the classical
Runge-Kutta method, from lib/falak.cyr. (falak 2.1.1's scripts/oracle/model/propagate.py.)
"""
import math
from typing import NamedTuple

from . import halo as MH
from . import num as N

CENTRE = 1e-30                          # (m³) for an r³ of this or less there is no pull, as falak has none of its own μ's there
STEP_SNAP = 1e-6                        # falak's: a remainder of rounding takes no step of its own
BAD = "integration produced a non-finite state"


class Halo(NamedTuple):
    mu_s_m3_s2: float
    r_s_m: float
    r_edge_m: float
    push_per_s2: float


class FalakMath(Exception):
    """What falak answers with FALAK_ERR_MATH."""


def orbital_halo(p, edge_kpc, dark_energy, c):
    """The halo of p = (M_vir, r_vir, r_s, concentration), which ends at edge_kpc or, for 0, nowhere."""
    m, _, r_s, conc = p
    for v in (m, r_s, conc, edge_kpc):
        N.require_finite(v, "orbital_halo")
    if m <= 0.0 or r_s <= 0.0 or conc <= 0.0:
        raise N.invalid_structure("orbital_halo: mass, scale radius and concentration must be positive")
    if edge_kpc < 0.0:
        raise N.invalid_structure("orbital_halo: the edge must be positive, or 0 for none")
    if dark_energy not in (0, 1):
        raise N.invalid_structure("orbital_halo: dark_energy must be 0 or 1")
    push = 0.0
    if dark_energy == 1:
        if c.w0 != -1.0 or c.wa != 0.0 or not c.omega_lambda >= 0.0:
            raise N.invalid_structure("orbital_halo: dark energy must be a cosmological constant that is not negative")
        push = c.omega_lambda * c.h0_si * c.h0_si
    gm = MH.G * (m * MH.M_SUN)
    if conc < MH.NFW_SERIES_BELOW:                                  # as R1 has the mass: the two factors' product can underflow
        head, y = MH.nfw_series(conc)
        mu_s = N.div(N.div(gm, head), y)
    else:
        mu_s = N.div(gm, MH.nfw_factor(conc))
    return Halo(*(N.ensure_finite(x, "orbital_halo") for x in (mu_s, r_s * MH.KPC_M, edge_kpc * MH.KPC_M, push)))


def is_halo(h):
    return h.mu_s_m3_s2 > 0.0 and 0.0 < h.r_s_m < math.inf and h.r_edge_m >= 0.0 and h.push_per_s2 >= 0.0


def pull(h, position):
    """The acceleration at a place, or NaNs for a record that is no halo."""
    x, y, z = position
    r2 = x * x + y * y + z * z
    r = N.sqrt(r2)
    r3 = r2 * r
    net = N.NAN
    if is_halo(h):
        net = h.push_per_s2
        if r3 > CENTRE:
            within = h.r_edge_m if h.r_edge_m > 0.0 and r > h.r_edge_m else r
            net = h.push_per_s2 - h.mu_s_m3_s2 * MH.nfw_factor(within / h.r_s_m) / r3
    return net * x, net * y, net * z


def rate(h, mu, at):
    x, y, z = at[:3]
    r2 = x * x + y * y + z * z
    r3 = r2 * N.sqrt(r2)
    k = mu / r3 if r3 > 1e-30 else 0.0
    a = pull(h, at[:3])
    return -k * x + a[0], -k * y + a[1], -k * z + a[2]


def step(h, mu, s, dt):
    """One step from the state s, a place and a velocity."""
    def ahead(at, k, by):
        return tuple(s[i] + by * at[3 + i] for i in range(3)) + tuple(s[3 + i] + by * k[i] for i in range(3))
    half = 0.5 * dt
    k1 = rate(h, mu, s)
    s2 = ahead(s, k1, half)
    k2 = rate(h, mu, s2)
    s3 = ahead(s2, k2, half)
    k3 = rate(h, mu, s3)
    s4 = ahead(s3, k3, dt)
    k4 = rate(h, mu, s4)
    sixth = dt / 6.0
    return (tuple(s[i] + sixth * (s[i + 3] + 2.0 * s2[i + 3] + 2.0 * s3[i + 3] + s4[i + 3]) for i in range(3))
            + tuple(s[3 + i] + sixth * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(3)))


def cowell(h, mu, s, total_time, dt):
    """falak_propagate_cowell's state after total_time, for a mu, a state, a time and a step that it takes."""
    if total_time == 0.0:
        return s
    n = int(max(math.ceil(abs(total_time) / dt - STEP_SNAP), 1.0))
    by = math.copysign(dt, total_time)
    for k in range(n):
        t0 = float(k) * by
        t1 = total_time if k + 1 == n else float(k + 1) * by
        s = step(h, mu, s, t1 - t0)
    if not all(map(math.isfinite, s)):
        raise FalakMath(BAD)
    return s
