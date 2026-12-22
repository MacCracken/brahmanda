"""R25's probe: the integrals over ln(1 + z) by hisab's rule, P4's fixed meshes against the march that follows E² (port plan §3; ADR 007).

    python3 -I -B scripts/probes/m5_meshes.py [--workers 6]          # about a minute

An integrand made of 1/E has its nearest singularities where E² = 0 in the complex plane. For some closed or evolving cosmologies E² dips
near 0 inside the range (they "loiter"), and a pair of zeros comes within any fixed panel. Two sets of cosmologies, both from the truth
gate's own samplers: its usual draws, and ones tuned to loiter, whose E² falls to between 0.1 and 1e-6 of its terms' size. Each rule
is held to a march of far finer panels, summed exactly. A difference is in units of 2^-53, relative, times that least share of E², since a rounding of a
term is 1/share of E². The rules alone are measured, so the model runs on glibc's functions, which are fast.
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
from model import web as MW  # noqa: E402
from model.quad import gauss_legendre  # noqa: E402
from truth import cases as C  # noqa: E402

PARTS = 24


def share(z, c):
    """The least E² over the size of its terms, from now to z."""
    end, best = math.log1p(z), 1.0
    for k in range(4001):
        x = math.exp(end * k / 4000)
        t = (c.omega_r * x ** 4, c.omega_m * x ** 3, c.omega_k * x * x, c.omega_lambda * MB.de_density_ratio(x - 1.0, c))
        best = min(best, sum(t) / sum(map(abs, t)))
    return best


def tuned(f, z, c, end, cap, bend, floor):
    old = MB.MARCH_BEND, MB.MARCH_FLOOR
    MB.MARCH_BEND, MB.MARCH_FLOOR = bend, floor
    try:
        return MB.march(f, 1.0 / (1.0 + z), c, end, cap)
    finally:
        MB.MARCH_BEND, MB.MARCH_FLOOR = old


def finest(f, c, end, cap):
    """The same march in panels a sixth as bent, their sum rounded once."""
    parts, t = [], 0.0
    while t < end:
        l2, l3 = MB.log_bend(math.exp(-t), c)
        w = cap / 2.0
        while w > 2.0 ** -20 and (l2 * w * w > 0.03 or l3 * w ** 3 > 0.03):
            w *= 0.5
        parts.append(gauss_legendre(f, t, min(t + w, end), 1))
        t += w
        if end == math.inf and not parts[-1] > 1e-22 * parts[0]:
            break
    return math.fsum(parts)


def old_age(c):
    """R9's: s = √a in octaves, 8, 4 and then 2 panels each, and one panel to 0."""
    def f(s):
        return 0.0 if s == 0.0 else 2.0 * s * s * s / N.sqrt(MB.a4_e2(s * s, c))
    total = gauss_legendre(f, 0.0, 2.0 ** -24, 1)
    for k in range(23, -1, -1):
        total += gauss_legendre(f, 2.0 ** -(k + 1), 2.0 ** -k, (8, 4, 2)[min(k, 2)])
    return total


def rows_of(z, c):
    """[(name, the finest value, {rule: value})] for the distance, the age and the stellar mass density."""
    end, h = N.ln_1p(z), c.h0_si * 3.15576e7

    def chi(u):
        zz = N.exp_m1(u)
        return (1.0 + zz) / N.sqrt(MB.e2_of_z(zz, c))

    def age(u):
        return 1.0 / N.sqrt(MB.e2_of_z(N.exp_m1(u), c))

    def stars(u):
        zz = N.exp_m1(u)
        return MW.sfr_density_madau_dickinson(zz) / (h * MB.hubble_parameter_ratio(zz, c))
    out = []
    for name, f, to, cap, fixed in (("distance", chi, end, 0.75, lambda: gauss_legendre(chi, 0.0, end, max(8, math.ceil(end / 0.75)))),
                                    ("age", age, math.inf, 0.75, lambda: old_age(c)),
                                    ("density", stars, N.ln_1p(10.0), 0.2, lambda: gauss_legendre(stars, 0.0, N.ln_1p(10.0), 12))):
        got = {"fixed": fixed(), "march": MB.march(f, 1.0, c, to, cap), "bend 1": tuned(f, 0.0, c, to, cap, 1.0, 2.0 ** -12),
               "cap doubled": tuned(f, 0.0, c, to, 2.0 * cap, 0.5, 2.0 ** -12)}
        out.append((name, finest(f, c, to, cap), got))
    return out


def job(seed):
    N.use("libm")
    usual = {c.name: c for c in C.CASES}["background.comoving_distance"].sample
    r, out = random.Random(seed), []
    for kind, sample, n in (("drawn", usual, 40), ("loitering", C.loitering, 12)):
        for _ in range(n):
            z, *f = sample(r)
            c = MC.Cosmology(*f)
            if not any(f[k] > 0.0 for k in (1, 3, 4)):
                continue                                                            # no age: dark energy alone
            low = share(max(z, 1e4), c)
            if low <= 0.0:
                continue
            try:
                for name, ref, got in rows_of(z, c):
                    out += [(name, kind, rule, abs(v / ref - 1.0) * 2.0 ** 53 * low) for rule, v in got.items()]
            except (N.BrahmandaError, ZeroDivisionError):
                continue
    return out


def main(argv):
    p = argparse.ArgumentParser(prog="m5_meshes.py")
    p.add_argument("--workers", type=int, default=6)
    a = p.parse_args(argv[1:])
    with ProcessPoolExecutor(a.workers) as pool:
        rows = [x for part in pool.map(job, range(PARTS)) for x in part]
    print(f"{'integral':9} {'cosmologies':11} {'rule':12} {'rows':>5} {'over 8':>6} {'worst':>9}")
    for key in dict.fromkeys(x[:3] for x in rows):
        v = sorted(x[3] for x in rows if x[:3] == key)
        print(f"{key[0]:9} {key[1]:11} {key[2]:12} {len(v):5} {sum(x > 8 for x in v):6} {v[-1]:9.3g}")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
