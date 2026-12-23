"""The truths of src/orbital.cyr (ADR 009), in Real arithmetic: the halo and its pull, one step of falak's method about it, and whole orbits.

A halo is (μ_s, r_s, R, Λ): G M(<r) = μ_s m(r/r_s) with m(x) = ln(1 + x) − x/(1 + x), no mass past R, R = 0 for no edge, and a push Λ r.
An orbit is not integrated in time. Between its turning points the radial speed is a function of r alone, so the period from one
pericentre to the next and the angle it turns are two integrals (Binney & Tremaine 2008, Eqs. 3.17 to 3.19).
"""
import constants as P3

from . import halo as TH
from . import integrate as I
from . import real as T

G, M_SUN, KPC = (P3.value(n) for n in ("G", "M_SUN", "KPC_M"))


def halo(m, r_s, conc, edge_kpc, omega_lambda, h0):
    return [T.Real(G) * m * T.Real(M_SUN) / TH.nfw_factor(conc), r_s * T.Real(KPC), edge_kpc * T.Real(KPC), omega_lambda * h0 * h0]


def _edge(h, r):
    return h[2] if h[2] > 0 and r > h[2] else r


def pull(mu_s, r_s, edge, push, x, y, z):
    h = (mu_s, r_s, edge, push)
    r = T.sqrt(x * x + y * y + z * z)
    net = push - mu_s * TH.nfw_factor(_edge(h, r) / r_s) / r ** 3
    return [net * c for c in (x, y, z)]


def step(mu_s, r_s, edge, push, mu, x, y, z, vx, vy, vz, dt):
    """One step of the classical Runge-Kutta method about the halo and a mass μ at its centre."""
    s = [x, y, z, vx, vy, vz]

    def rate(at):
        r3 = T.sqrt(at[0] * at[0] + at[1] * at[1] + at[2] * at[2]) ** 3
        return at[3:] + [b - mu * a / r3 for a, b in zip(at, pull(mu_s, r_s, edge, push, *at[:3]))]

    def ahead(k, by):
        return [a + by * b for a, b in zip(s, k)]
    k1 = rate(s)
    k2 = rate(ahead(k1, dt / 2))
    k3 = rate(ahead(k2, dt / 2))
    k4 = rate(ahead(k3, dt))
    return [a + dt * (p + 2 * q + 2 * u + w) / 6 for a, p, q, u, w in zip(s, k1, k2, k3, k4)]


def potential(h, r):
    """The work to bring a unit mass from r to infinity, less than 0, and the push's −Λ r²/2 with it."""
    mu_s, r_s, edge, push = h
    if edge > 0 and r > edge:
        phi = -mu_s * TH.nfw_factor(edge / r_s) / r
    else:
        phi = -mu_s * T.log1p(r / r_s) / r
        if edge > 0:                                                 # what makes it meet the outside's at the edge
            phi = phi + mu_s / (r_s + edge)
    return phi - push * r * r / 2


def escape_speed(h, r):
    return T.sqrt(-2 * potential(h, r))


def _rise(h, a, d, out):
    """φ(a) − φ(a + d), both inside the edge or both out of it, without a subtraction of the two."""
    mu_s, r_s, edge, push = h
    x = a + d
    if out:
        part = -mu_s * TH.nfw_factor(edge / r_s) * d / (a * x)
    else:
        part = mu_s * (a * T.log1p(d / (r_s + a)) - d * T.log1p(a / r_s)) / (a * x)
    return part + push * d * (2 * a + d) / 2


def _leg(h, spin, end, to, about):
    """The time from the turning point `end` to the distance `to`, or the angle turned in it. The radial speed squared is 0 at `end`, where r is
    end ± u²: so nothing is infinite in u, and the distance from `end` keeps its digits. No edge may lie between the two."""
    sign = 1 if to > end else -1
    edge = h[2]
    out = edge > 0 and (to if sign < 0 else end) >= edge

    def f(u):
        d = sign * u * u
        r = end + d
        t = 2 * u / T.sqrt(2 * _rise(h, end, d, out) + spin * spin * d * (2 * end + d) / (end * end * r * r))
        return t * spin / (r * r) if about else t
    return I.tanh_sinh(f, 0, T.sqrt(abs(to - end)))


def _turn(left, r, by, most):
    """The turning point beyond r, by steps of the factor `by`: where the radial speed squared `left` becomes 0."""
    a = r
    while left(a) > 0:
        a, b = a * by, a
        if not 1 / T.Real(most) < a / r < most:
            raise ArithmeticError("no turning point")
    return T.bisect(left, *sorted((a, b), key=float), 2 * T.PREC)


def _left(h, energy, spin):
    return lambda r: 2 * (energy - potential(h, r)) - spin * spin / (r * r)


def orbit(h, near, speed):
    """(apocentre, the time from one pericentre to the next, the angle turned in it) from the pericentre `near` and the speed there."""
    spin, edge = near * speed, h[2]
    left = _left(h, speed * speed / 2 + potential(h, near), spin)
    if not left(near * T.Real("1.0001")) > 0:
        raise ArithmeticError("orbit: that is no pericentre")
    far = _turn(left, near * T.Real("1.0001"), T.Real("1.1"), 10 ** 6)
    meet = edge if edge > 0 and near < edge < far else (near + far) / 2
    return (far, *(2 * (_leg(h, spin, near, meet, about) + _leg(h, spin, far, meet, about)) for about in (False, True)))


def last_pericentre(h, r, v_rad, v_tan):
    """(the last pericentre of a body at r on its way out, how long ago it was there)."""
    spin = r * v_tan
    near = _turn(_left(h, (v_rad * v_rad + v_tan * v_tan) / 2 + potential(h, r), spin), r, 1 / T.Real("1.1"), 10 ** 6)
    if h[2] > 0 and near < h[2] < r:
        raise ArithmeticError("last_pericentre: the edge lies between")
    return near, _leg(h, spin, near, r, False)
