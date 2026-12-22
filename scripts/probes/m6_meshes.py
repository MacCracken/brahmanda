"""M6's probe: the rules of Limber's C_l, Halofit's moments and the integrated Sachs-Wolfe effect, P4's against the ones that replaced
them (R4, R12, R23; ADR 007).

    python3 -I -B scripts/probes/m6_meshes.py [--workers 6]          # about a minute

- limber: ∫ P/χ² dχ over s = ln(z_max/z), by the march and at other caps, and by P4's graded mesh over t = √(z/z_max). Four sets of
  cosmologies: the truth gate's usual draws; those of n_s above 2.8 on their own (the integral diverges at 3); ones tuned to loiter,
  whose E² nears 0 inside the range; and ones whose growth fit's denominator G comes down to 0.05 or 0.005 there. "no growth" leaves
  ln G's bend out of the panels' width. Held to a march of far finer panels.
- moments: S₀, S₁ and S₂ at radii of the search's range, at several panel widths. Held to panels of 1/8 up to kR = 9.
- isw: the closed form, and P4's integral of Φ′, against the exact mathematics. Radiation gives Φ a turning point, and beside it the difference
  passes through 0, where the last places of the redshifts are most of it: a rule's large errors there are not all its own, and
  truth_check.py, which allows for that, is the measure of the closed form.

A difference is in units of 2^-53, relative; for a loitering cosmology times the least share that E² has of its terms, since a rounding of
a term is 1/share of E². The first two run on glibc's functions, which are fast: the rules alone are measured.
"""
import argparse
import math
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle"))

from model import background as MB  # noqa: E402
from model import cosmology as MC  # noqa: E402
from model import num as N  # noqa: E402
from model import power as MP  # noqa: E402
from model.quad import gauss_legendre  # noqa: E402
from truth import background as TB  # noqa: E402
from truth import cases as C  # noqa: E402
from truth import real as T  # noqa: E402

CAPS = {"cap 0.5": 0.5, "march": 0.75, "cap 1.5": 1.5}
WIDTHS = (0.25, 0.5, 0.75, 1.0)
UNIT = 2.0 ** 53


def share(z, c):
    """The least E² over the size of its terms, from now to z."""
    end, best = math.log1p(z), 1.0
    for k in range(2001):
        x = math.exp(end * k / 2000)
        t = (c.omega_r * x ** 4, c.omega_m * x ** 3, c.omega_k * x * x, c.omega_lambda * MB.de_density_ratio(x - 1.0, c))
        best = min(best, sum(t) / sum(map(abs, t)))
    return best


def growth(z, c):
    """a over the growth fit's denominator, to a constant."""
    return 1.0 / (1.0 + z) / MB.growth_den(*MB.matter_shares(z, c))


def limber_f(l, z_max, c):
    """C_l's integrand over s, with A_s and the constants left out; an ArithmeticError at the growth fit's pole."""
    tf, g0 = MP.EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb), growth(0.0, c)

    def f(s):
        z = z_max * math.exp(-s)
        chi = MB.comoving_distance(z, c)
        d = growth(z, c) / g0
        if d < 0.0:
            raise ArithmeticError("pole")
        k = (l + 0.5) / chi / c.h
        t = tf.transfer(k) / chi
        # In the port's order: T² would underflow where k^n_s T² does not, and end the sum early for n_s near 3.
        return N.powf(k, c.n_s) * t * t * d * d * z / math.sqrt(MB.e2_of_z(z, c))
    return f


def limber_march(f, z_max, c, cap, bend=0.5, floor=MB.MARCH_FLOOR, growths=True):
    """(the sum, its panels) by the march's rule, or by the distances' alone, without the growth fit's bend."""
    old = MB.MARCH_BEND, MB.MARCH_FLOOR
    total, s, n = 0.0, 0.0, 0
    while True:
        z = z_max * math.exp(-s)
        a = 1.0 / (1.0 + z)
        MB.MARCH_BEND, MB.MARCH_FLOOR = bend, floor
        w = MB.march_width(a, z * a, c, cap)
        w = min(w, MB.halved(*MB.growth_bend(z, c), z * a, cap)) if growths else w
        MB.MARCH_BEND, MB.MARCH_FLOOR = old
        new, n = total + gauss_legendre(f, s, s + w, 1), n + 1
        if (new == total and z < MP.LIMBER_NEAR) or not math.isfinite(new) or n == MB.MARCH_PANELS:
            return new, n
        total, s = new, s + w


def limber_graded(f):
    """P4's: t = √(z/z_max) in octaves, 8, 4 and then 2 panels each, and one panel to 0."""
    g = lambda t: 0.0 if t == 0.0 else f(-2.0 * math.log(t)) * 2.0 / t  # noqa: E731
    total = gauss_legendre(g, 0.0, 2.0 ** -24, 1)
    for k in range(23, -1, -1):
        total += gauss_legendre(g, 2.0 ** -(k + 1), 2.0 ** -k, (8, 4, 2)[min(k, 2)])
    return total


def limber_rows(seed):
    N.use("libm")
    r, out = random.Random(seed), []
    for kind, count in (("drawn", 5), ("loitering", 5), ("grazing 0.05", 1), ("grazing 0.005", 1)):
        for _ in range(count):
            l = r.choice((1, 10, 100, r.randint(2, 2000)))
            if kind == "drawn":
                z, f = r.choice((1.0, 5.0, r.uniform(0.1, 6.0), 1100.0)), None
                f = C.cosmo_matter(r, z)
            elif kind == "loitering":
                z, *f = C.loitering(r)
                f[2] = 0.1 * f[1]
            else:                                                                   # the growth fit's denominator nearly 0
                z, f = C.grazing(C.lg(r, 0.005, 0.04), float(kind.split()[-1]))
                z = 2.0 * z + 0.1
            c = MC.Cosmology(*f)
            name = "drawn, n_s > 2.8" if kind == "drawn" and c.n_s > 2.8 else kind
            try:
                low = 1.0 if kind == "drawn" else share(z, c)
                g = limber_f(l, z, c)
                ref, _ = limber_march(g, z, c, 0.25, 0.03, 2.0 ** -18)
                got = {k: limber_march(g, z, c, cap) for k, cap in CAPS.items()}
                got["no growth"] = limber_march(g, z, c, 0.75, growths=False)
                got["P4's mesh"] = (limber_graded(g), 57)
            except ArithmeticError as e:
                out.append(("limber", f"{name}: {'pole' if str(e) == 'pole' else 'overflow'}", "", 0.0, 0))
                continue
            except N.BrahmandaError:
                continue
            out += [("limber", name, k, abs(v / ref - 1.0) * UNIT * low if math.isfinite(v) else math.inf, n) for k, (v, n) in got.items()]
    return out


def moment_rows(seed):
    N.use("libm")
    r, out = random.Random(seed), []

    def moments(c, tf, radius, width, top=7.5):
        lo = MP.MOMENT_LO
        n = math.ceil((math.log(top / radius) - lo) / width)
        y0 = (math.exp(lo) * radius) ** 2
        head = MP.delta2_raw(lo, c.n_s, tf) * math.exp(-y0)

        def g(p):
            def f(u):
                y2 = (math.exp(u) * radius) ** 2
                return MP.delta2_raw(u, c.n_s, tf) * y2 ** p * math.exp(-y2)
            return f
        return [head * y0 ** p / (3.0 + c.n_s + 2 * p) + gauss_legendre(g(p), lo, lo + n * width, n) for p in (0, 1, 2)], n
    for _ in range(9):
        c = MC.Cosmology(*C.cosmo_matter(r, 0.0))
        tf = MP.EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
        radius = r.choice((0.01, 3162.0, C.lg(r, 0.01, 3162.0), C.lg(r, 0.1, 10.0)))
        ref, _ = moments(c, tf, radius, 0.125, 9.0)
        for w in WIDTHS:
            got, n = moments(c, tf, radius, w)
            out.append(("moments", "drawn", f"width {w}", max(abs(a / b - 1.0) for a, b in zip(got, ref)) * UNIT, n))
    return out


def isw_rows(seed):
    r, out = random.Random(seed), []

    def integral(a, b, c):
        """P4's: −2∫ Φ′ dz over ln(1 + z), Φ′ = Φ(1 − f)/(1 + z), in panels no wider than 0.75."""
        g0, lo, hi = growth(0.0, c), N.ln_1p(a), N.ln_1p(b)

        def f(u):
            z = N.exp_m1(u)
            return (1.0 + z) * growth(z, c) / g0 * (1.0 - MB.growth_rate(z, c))
        return -2.0 * gauss_legendre(f, lo, hi, max(1, math.ceil((hi - lo) / 0.75)))
    for kind, sample, count in (("drawn", {c.name: c for c in C.CASES}["background.integrated_sachs_wolfe"].sample, 12),
                                ("loitering", C.isw_loitering, 6)):
        for _ in range(count):
            a, b, *f = sample(r)
            c = MC.Cosmology(*f)
            low = share(b, c) if kind == "loitering" else 1.0
            with T.wide_range():
                want = TB.integrated_sachs_wolfe(a, b, TB.Cosmo(f))
                for rule, g in (("closed form", MB.integrated_sachs_wolfe), ("P4's integral", integral)):
                    try:
                        v = g(a, b, c)
                        e = abs(float((T.Real(v) - want) / want)) * UNIT * low if math.isfinite(v) else math.inf
                    except N.BrahmandaError:                         # past the growth fit's pole: refused
                        continue
                    except ArithmeticError:
                        e = math.inf
                    out.append(("isw", kind, rule, e, 0))
    return out


def job(a):
    return a[0](a[1])


def main(argv):
    p = argparse.ArgumentParser(prog="m6_meshes.py")
    p.add_argument("--workers", type=int, default=6)
    a = p.parse_args(argv[1:])
    work = [(f, s) for f, n in ((limber_rows, 24), (moment_rows, 16), (isw_rows, 12)) for s in range(n)]
    with ProcessPoolExecutor(a.workers) as pool:
        rows = [x for part in pool.map(job, work) for x in part]
    print(f"{'what':8} {'cosmologies':20} {'rule':14} {'rows':>5} {'over 16':>7} {'median':>8} {'worst':>9} {'panels':>7}")
    for key in dict.fromkeys(x[:3] for x in rows):
        v = sorted(x[3] for x in rows if x[:3] == key)
        panels = sum(x[4] for x in rows if x[:3] == key) / len(v)
        print(f"{key[0]:8} {key[1]:20} {key[2]:14} {len(v):5} {sum(not x <= 16 for x in v):7} {v[len(v) // 2]:8.2g} {v[-1]:9.3g} {panels:7.1f}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
