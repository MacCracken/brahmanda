"""Probe P4, the rules: each candidate rule's own error on the background integrals, against the truth (port plan §3.1, R8, R9).

    python3 -I -B scripts/probes/p4_rules.py [--rows 400] [--workers 8]      # about 25 s

For each drawn cosmology and redshift, the truth's integral is computed once (truth/integrate.py, at 256 bits), then each candidate
rule of hisab's 16-point Gauss-Legendre (model/quad.py, bit for bit), and the error is counted in ulps of the exact value. The rule
alone is measured, without the input spread, so the figures are the strictest ones: a rule is good when its worst is well below 1.
- χ: ∫ (1+z)/E du over u = ln(1 + z), in max(8, ⌈u/w⌉) uniform panels, for panel widths w.
- lookback: ∫ 1/E du, the same.
- age: ∫ 2s³/√(a⁴E²) ds over s = √a, 1.0.1's variable: in uniform panels, or graded, in octaves halving toward s = 0 with more
  panels in the top ones (AGE_GRADED). The port takes "K24 8/4/2" (ADR 007). Panels in ln s fared worse: a steep dark energy term puts
  zeros of a⁴E² near the real axis there.
The cosmologies are drawn as the truth gate draws them, with E² positive over all of [0, ∞).
"""
import argparse
import math
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ORACLE = Path(__file__).resolve().parents[1] / "oracle"
sys.path.insert(0, str(ORACLE))

from model import background as MB  # noqa: E402
from model import cosmology as MC  # noqa: E402
from model.quad import gauss_legendre  # noqa: E402
from truth import background as TB  # noqa: E402
from truth import cases as TC  # noqa: E402
from truth import integrate as I  # noqa: E402
from truth import real as T  # noqa: E402

WIDTHS = (3.0, 2.0, 1.5, 1.0, 0.75, 0.5)
AGE_UNIFORM = (64,)
# Graded: octaves [s_max 2^-(k+1), s_max 2^-k], k = 0 … K − 1, with the panels listed from the top octave down (the last count
# repeats), then one panel over [0, s_max 2^-K].
AGE_GRADED = {"K20 8/4/2": (20, (8, 4, 2)), "K24 8/4/2": (24, (8, 4, 2)), "K30 8/4/1": (30, (8, 4, 1)),
              "K30 6/3/1": (30, (6, 3, 1)), "K40 8/4/1": (40, (8, 4, 1)), "K30 4/2/1": (30, (4, 2, 1))}


def exact_integrals(z, f):
    c = TB.Cosmo(f)
    with T.wide_range():
        zr = T.Real(z)
        chi = I.integrate(lambda x: 1 / T.sqrt(TB.e2(1 + x, c)), 0, zr, splits=TB._splits(zr))
        lb = I.integrate(lambda x: 1 / ((1 + x) * T.sqrt(TB.e2(1 + x, c))), 0, zr, splits=TB._splits(zr))
        a = 1 / (1 + zr)
        age = I.integrate(lambda x: 1 / (x * T.sqrt(TB.e2(1 / x, c))), 0, a,
                          splits=[10.0 ** -k for k in range(1, 7) if 10.0 ** -k < float(a)])
        return chi, lb, age


def ulps(got, exact):
    return float(abs(T.Real(got) - exact) / T.Real(math.ulp(float(exact))))


def graded(f, s_max, k_max, counts):
    """(the graded rule's sum, its evaluations): the bottom panel first, then each octave upward."""
    lo = s_max * 2.0 ** -k_max
    total, evals = gauss_legendre(f, 0.0, lo, 1), 16
    for k in range(k_max - 1, -1, -1):
        n = counts[min(k, len(counts) - 1)]
        total += gauss_legendre(f, s_max * 2.0 ** -(k + 1), s_max * 2.0 ** -k, n)
        evals += 16 * n
    return total, evals


def row(seed):
    r = random.Random(seed)
    z = TC.redshift(r)
    if z == 0.0:
        z = 1.0
    f = TC.cosmo_age(r, 0.0)                         # E² positive over all of [0, ∞): the three integrals' ranges
    c = MC.Cosmology(*f)
    try:
        chi, lb, age = exact_integrals(z, f)
    except ArithmeticError as e:
        return seed, None, str(e)
    u = MB.N.ln_1p(z)
    out = {}
    with T.wide_range():
        for w in WIDTHS:
            n = max(8, math.ceil(u / w))

            def fchi(x):
                zz = MB.N.exp_m1(x)
                return (1.0 + zz) / MB.N.sqrt(MB.e2_of_z(zz, c))
            out[("chi", w)] = (ulps(gauss_legendre(fchi, 0.0, u, n), chi), n * 16)
            out[("lookback", w)] = (ulps(gauss_legendre(lambda x: 1.0 / MB.N.sqrt(MB.e2_of_z(MB.N.exp_m1(x), c)), 0.0, u, n), lb),
                                    n * 16)
        s_max = MB.N.sqrt(1.0 / (1.0 + z))

        def fs(s):
            return 0.0 if s == 0.0 else 2.0 * s * s * s / MB.N.sqrt(MB.a4_e2(s * s, c))
        for n in AGE_UNIFORM:
            out[("age uniform", n)] = (ulps(gauss_legendre(fs, 0.0, s_max, n), age), n * 16)
        for name, (k_max, counts) in AGE_GRADED.items():
            got, evals = graded(fs, s_max, k_max, counts)
            out[("age graded", name)] = (ulps(got, age), evals)
    return seed, (z, f), out


def main(argv):
    p = argparse.ArgumentParser(prog="p4_rules.py")
    p.add_argument("--rows", type=int, default=400)
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args(argv[1:])
    worst, failed = {}, []
    with ProcessPoolExecutor(a.workers) as pool:
        for seed, where, out in pool.map(row, range(a.rows)):
            if where is None:
                failed.append((seed, out))
                continue
            for key, (e, evals) in out.items():
                w = worst.setdefault(key, [0.0, 0, None, []])
                w[3].append(e)
                w[1] = max(w[1], evals)
                if not e <= w[0]:
                    w[0], w[2] = e, where
    print(f"{'rule':34} {'median':>9} {'99 %':>9} {'worst':>10}  evaluations (most)  worst at z")
    for key, (e, evals, where, all_) in worst.items():
        all_.sort()
        print(f"{str(key):34} {all_[len(all_) // 2]:9.3g} {all_[int(0.99 * (len(all_) - 1))]:9.3g} {e:10.3g}  {evals:6}  "
              f"{where[0]:.4g}" + (f"  Ω_m {where[1][1]:.3g} Ω_k {where[1][3]:.3g} Ω_r {where[1][4]:.3g} w0 {where[1][7]:.3g}"
                                   f" wa {where[1][8]:.3g}" if e > 1 else ""))
    for seed, why in failed:
        print(f"  seed {seed}: the truth failed: {why}")
    print(f"p4_rules: {a.rows} rows, {len(failed)} without a truth")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
