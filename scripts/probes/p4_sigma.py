"""Probe P4, σ(R)'s rule: each part of the model's σ² and slope integrals against the truth's, in ulps of the whole (R5, R6).

    python3 -I -B scripts/probes/p4_sigma.py [--rows 40] [--workers 8]          # about a minute

For each drawn radius and cosmology the truth's parts are worked out once (truth/power.py at 256 bits: below x = kR = 4, the smooth
tail N and the oscillating tail O), then the model's parts (model/power.py, hisab's rule bit for bit) under each candidate setting.
A part's error is counted in ulps of the whole integral, so the parts' figures add up to the rule's.
"""
import argparse
import math
import random
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

ORACLE = Path(__file__).resolve().parents[1] / "oracle"
sys.path.insert(0, str(ORACLE))

from model import cosmology as MC  # noqa: E402
from model import num as N  # noqa: E402
from model import power as MP  # noqa: E402
from truth import background as TB  # noqa: E402
from truth import cases as TC  # noqa: E402
from truth import power as TP  # noqa: E402
from truth import real as T  # noqa: E402

LOW = ((1e-7, 1.0), (1e-7, 0.5))                              # (K_LO_Q, LOW_WIDTH); K_LO_X is 10 K_LO_Q
SMOOTH = ((45.0, 1.0), (60.0, 1.0))                            # (SMOOTH_NATS, SMOOTH_WIDTH)
OSC = ((32, 16), (48, 24), (64, 32), (80, 40))
POW = (False, True)                                            # 1.0.1's exp((3 + n_s) ln k), or pow (R21)


def draw(seed):
    r = random.Random(seed)
    radius = r.choice((8.0, 0.01, 300.0, TC.lg(r, 0.01, 300.0), TC.lg(r, 0.01, 300.0), TC.lg(r, 1e-3, 1e3)))
    p = list(TC.primaries(r))
    p[1] = max(p[1], r.choice((0.05, 0.1, 0.3)))
    p[2] = min(p[2], p[1])
    p[5] = r.choice((0.965, r.uniform(0.8, 1.2), r.uniform(-1.0, 3.0)))
    return radius, TC.record(p)


def parts_truth(radius, fields):
    c = TB.Cosmo(fields)
    with T.wide_range():
        rr = T.Real(radius)
        d2 = lambda k: TP.delta2(k, c)  # noqa: E731
        out = {}
        for name, w, n_, o_ in (("s2", lambda x: TB.tophat(x) ** 2, lambda x: Fraction(9, 2) * (x * x + 1) / x ** 7,
                                 lambda x: Fraction(9, 2) * ((x * x - 1) * T.cos(2 * x) - 2 * x * T.sin(2 * x)) / x ** 7),
                                ("ds2", lambda x: 2 * TB.tophat(x) * TB.tophat_deriv(x) * x, lambda x: -9 * (2 * x * x + 3) / x ** 7,
                                 lambda x: 9 * ((3 - 4 * x * x) * T.cos(2 * x) + (6 * x - x ** 3) * T.sin(2 * x)) / x ** 7)):
            low = TP._below(lambda k: d2(k) * w(k * rr), TP.X1 / rr)
            smooth = TP._smooth_tail(lambda x: d2(x / rr) * n_(x))
            osc = TP._oscillating_tail(lambda x: d2(x / rr) * o_(x))
            out[name] = (low, smooth, osc, low + smooth + osc)
        return out


def row(seed):
    radius, fields = draw(seed)
    c = MC.Cosmology(*fields)
    try:
        exact = parts_truth(radius, fields)
    except ArithmeticError as e:
        return seed, (radius, fields), None, str(e)
    tf = MP.EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    out = {}
    with T.wide_range():
        for name, p_, weight, n_, o_ in (
                ("s2", 0.0, lambda x: N.powi(MC.window(MC.TOPHAT, x), 2), lambda x: 4.5 * (x * x + 1.0) / N.powi(x, 6),
                 lambda x: 4.5 * ((x * x - 1.0) * N.cos(2.0 * x) - 2.0 * x * N.sin(2.0 * x)) / N.powi(x, 6)),
                ("ds2", 2.0, lambda x: 2.0 * MC.window(MC.TOPHAT, x) * MC.tophat_window_deriv(x) * x,
                 lambda x: -9.0 * (2.0 * x * x + 3.0) / N.powi(x, 6),
                 lambda x: 9.0 * ((3.0 - 4.0 * x * x) * N.cos(2.0 * x) + (6.0 * x - x * x * x) * N.sin(2.0 * x)) / N.powi(x, 6))):
            low_t, smooth_t, osc_t, whole = exact[name]
            unit = T.Real(math.ulp(float(whole)))

            def ulps(got, want):
                return float(abs(T.Real(got) - want) / unit)
            for pw in POW:
                MP.POW_FORM = pw
                for q, w in LOW:
                    MP.K_LO_Q, MP.K_LO_X, MP.LOW_WIDTH = q, 10.0 * q, w
                    out[(name, pw, "low", (q, w))] = ulps(MP._low(radius, tf, c.n_s, weight, p_), low_t)
                for nats, w in SMOOTH:
                    MP.SMOOTH_NATS = nats
                    s_max = MP.smooth_length(radius, c.n_s)

                    def fs(s):
                        x = MP.X1 * N.exp(s)
                        return MP.delta2_raw(N.ln(x / radius), c.n_s, tf) * n_(x)
                    out[(name, pw, "smooth", (nats, w))] = ulps(MP.gauss_legendre(fs, 0.0, s_max, MP._panels(s_max, w)), smooth_t)
                for halves, averages in OSC:
                    def fo(x):
                        return MP.delta2_raw(N.ln(x / radius), c.n_s, tf) * o_(x) / x
                    sums, total = [], 0.0
                    for j in range(halves):
                        a = MP.X1 + float(j) * (math.pi / 2.0)
                        total += MP.gauss_legendre(fo, a, a + math.pi / 2.0, 1)
                        sums.append(total)
                    out[(name, pw, "osc", (halves, averages))] = ulps(MP._euler(sums[-(averages + 1):], averages), osc_t)
    return seed, (radius, fields), out, None


def main(argv):
    p = argparse.ArgumentParser(prog="p4_sigma.py")
    p.add_argument("--rows", type=int, default=40)
    p.add_argument("--workers", type=int, default=8)
    a = p.parse_args(argv[1:])
    worst, failed = {}, []
    with ProcessPoolExecutor(a.workers) as pool:
        for seed, where, out, why in pool.map(row, range(a.rows)):
            if out is None:
                failed.append((seed, where, why))
                continue
            for key, e in out.items():
                w = worst.setdefault(key, [0.0, None, []])
                w[2].append(e)
                if not e <= w[0]:
                    w[0], w[1] = e, where
    print(f"{'part':36} {'median':>9} {'worst':>10}  worst at R, n_s, Ω_m, h")
    for key, (e, where, all_) in worst.items():
        all_.sort()
        print(f"{str(key):36} {all_[len(all_) // 2]:9.3g} {e:10.3g}  {where[0]:.4g} {where[1][5]:.3g} {where[1][1]:.3g} {where[1][0]:.3g}")
    for seed, where, why in failed:
        print(f"  seed {seed}: R {where[0]:.4g}, n_s {where[1][5]:.3g}: the truth failed: {why}")
    print(f"p4_sigma: {a.rows} rows, {len(failed)} without a truth")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
