"""M5's probe of three meshes over cosmologies whose E² comes close to 0 (port plan §3; ADR 007).

    python3 -I -B scripts/probes/m5_meshes.py [--workers 8]          # about half a minute

Each integral by hisab's rule at the mesh in use, and at finer ones, against one several times finer still, over thousands of the
truth gate's own draws. P4 chose the meshes on tens to hundreds of rows. An integrand has 1/E, so its nearest singularity is where E² = 0:
for Ω_m above about 1.5 that is just below z = 0, and for some closed or evolving cosmologies, which "loiter", E² dips near 0 inside the
range. The rule alone is measured, so the model runs on glibc's functions, which are fast.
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

DRAWS, PARTS = 100, 48


def density(z, c):
    """(name, integrand, its end, the panels) of the stellar mass density's candidates: P4's in z, and widths in ln((1 + z′)/(1 + z))."""
    h = c.h0_si * 3.15576e7

    def even(zz):
        return MW.sfr_density_madau_dickinson(zz) / ((1.0 + zz) * h * MB.hubble_parameter_ratio(zz, c))

    def graded(u):
        zz = z + (1.0 + z) * N.exp_m1(u)
        return MW.sfr_density_madau_dickinson(zz) / (h * MB.hubble_parameter_ratio(zz, c))
    end = N.ln_1p((10.0 - z) / (1.0 + z))
    out = [("density, 8 in z", even, (z, 10.0), 8)]
    out += [(f"density, {w} wide", graded, (0.0, end), max(1, math.ceil(end / w))) for w in (0.4, 0.3, 0.25, 0.2)]
    return out, (graded, (0.0, end), 40)


def distance(z, c, name, f):
    end, n = N.ln_1p(z), MB.distance_panels(z)
    return [(f"{name}, {k} times R8's", f, (0.0, end), k * n) for k in (1, 2, 4)], (f, (0.0, end), 10 * n)


def job(seed):
    N.use("libm")
    cases = {c.name: c for c in C.CASES}
    r, out, refused = random.Random(seed), [], 0
    for name in ("galaxy.stellar_mass_density", "background.comoving_distance"):
        for _ in range(DRAWS):
            z, *f = cases[name].sample(r)
            c = MC.Cosmology(*f)
            if name.startswith("galaxy"):
                if z >= 10.0:
                    continue
                sets = [density(z, c)]
            else:
                sets = [distance(z, c, "χ", lambda u: math.exp(u) / N.sqrt(MB.e2_of_z(N.exp_m1(u), c))),
                        distance(z, c, "t_lb", lambda u: 1.0 / N.sqrt(MB.e2_of_z(N.exp_m1(u), c)))]
            for tried, (g, ends, n) in sets:
                try:
                    ref = gauss_legendre(g, *ends, n)
                    out += [(label, abs(gauss_legendre(h, *e, k) / ref - 1.0) * 2.0 ** 53, (z, c.omega_m, c.omega_k, c.w0, c.wa))
                            for label, h, e, k in tried]
                except N.BrahmandaError:                      # drawn with E² > 0 up to its z, but not up to z = 10
                    refused += 1
    return out, refused


def main(argv):
    p = argparse.ArgumentParser(prog="m5_meshes.py")
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args(argv[1:])
    with ProcessPoolExecutor(a.workers) as pool:
        parts = list(pool.map(job, range(PARTS)))
    rows = [x for part, _ in parts for x in part]
    print(f"{'mesh':22} {'rows':>5} {'over 8':>6} {'worst':>9}  its z, Ω_m, Ω_k, w₀, w_a; in units of 2^-53, relative")
    for label in dict.fromkeys(x[0] for x in rows):
        v = sorted((x[1], x[2]) for x in rows if x[0] == label)
        print(f"{label:22} {len(v):5} {sum(x[0] > 8 for x in v):6} {v[-1][0]:9.3g}  " + " ".join(f"{y:.3g}" for y in v[-1][1]))
    print(f"{sum(n for _, n in parts)} cosmologies refused: E² turns negative before z = 10")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
