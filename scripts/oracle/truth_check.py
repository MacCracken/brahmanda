"""Probe P4 and the truth gate: the model of every function against its exact value (ADR 004, port plan §3.1).

    python3 -I -B scripts/oracle/truth_check.py .                  # every case; exit 1 if a row is past K
    python3 -I -B scripts/oracle/truth_check.py . --rows 200       # fewer or more rows a case (default 1500, by cost)
    python3 -I -B scripts/oracle/truth_check.py . --floor 12       # the fewest a dear case gets (default 30)
    python3 -I -B scripts/oracle/truth_check.py . --only window    # the cases whose names hold this, or one of several: a,b
    python3 -I -B scripts/oracle/truth_check.py . --worst          # each case's worst arguments too
    python3 -I -B scripts/oracle/truth_check.py . --old            # 1.0.1's own formulas, where the port's differ
    python3 -I -B scripts/oracle/truth_check.py . --share 1/2      # the first of two halves of the cases, each case whole in one
    python3 -I -B scripts/oracle/truth_check.py . --engines        # σ's integrals by truth/sigma.c against the same in Python

A row's figure is |model − exact| / (1 ulp of the exact value + the input spread), the spread being how far the exact value
moves when each input moves by half an ulp, summed over the inputs. ADR 004 fixes the largest figure allowed, K = 16; a row past it
fails. (falak 2.0.1's truth_check.py, re-pointed: brahmanda's outputs are reals and states, and a case names the
inputs its function reads.)
"""
import argparse
import math
import os
import random
import sys
import time
import zlib
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from model.num import BrahmandaError  # noqa: E402
from truth import background as TB  # noqa: E402
from truth import cases as C  # noqa: E402
from truth import power as TP  # noqa: E402
from truth import real as T  # noqa: E402

K = 16.0                        # fixed by P4 on 2026-12-21 (ADR 004): the worst figure over the library is 11.6
ENGINES = 1e-60                 # the two engines' largest difference: both carry 256 bits, 77 digits
CASES = {c.name: c for c in C.CASES}


def as_list(x):
    return list(x) if isinstance(x, (list, tuple)) else [x]


def figure(case, args, model):
    """(worst figure, its output's index, the error there, the exact value there), or why the row has none."""
    try:
        got = as_list(model(*args))
    except BrahmandaError as e:
        return f"error {e.kind}"
    kinds = case.kinds
    if len(kinds) != len(got):
        return f"outputs: {len(got)} for kinds {kinds!r}"
    with T.wide_range():
        def truth(values):
            out = as_list(case.truth(*values))
            if len(out) != len(got):
                raise ArithmeticError(f"outputs {len(got)} and {len(out)}")
            return out
        real = tuple(T.Real(a) if isinstance(a, float) else a for a in args)    # each input exactly: no binary64 arithmetic on it
        exact = truth(real)
        for k, kind in enumerate(kinds):
            if kind == "s" and exact[k] != got[k]:
                return f"state {got[k]} and {exact[k]}"
        spread = [T.Real(0) for _ in got]
        moved = case.moved if case.moved is not None else range(len(args))
        for n in moved:
            x = args[n]
            if not isinstance(x, float) or x == 0.0 or not math.isfinite(x):
                continue
            half = T.Real(math.ulp(x)) / 2
            left = [k for k, kind in enumerate(kinds) if kind == "r"]
            for sign in (1, -1):
                if not left:
                    break
                try:
                    if case.loose:
                        with TP.loose():
                            other = truth((*real[:n], T.Real(x) + sign * half, *real[n + 1:]))
                    else:
                        other = truth((*real[:n], T.Real(x) + sign * half, *real[n + 1:]))
                except ArithmeticError:
                    continue
                undone = []
                for k in left:
                    move = abs(T.Real(other[k]) - exact[k])
                    if move.is_nan():
                        undone.append(k)
                    else:
                        spread[k] = spread[k] + move
                left = undone
        worst = (-1.0, 0, 0.0, 0.0)
        for k, kind in enumerate(kinds):
            if kind != "r":
                continue
            g, e = got[k], T.Real(exact[k])
            if e.is_nan() or math.isnan(g):
                if e.is_nan() != math.isnan(g):
                    return f"NaN in output {k}: {g!r} and {float(e)!r}"
                continue
            err = abs(T.Real(g) - e)
            f = float(err / (T.Real(math.ulp(float(e))) + spread[k]))
            if not f <= worst[0]:
                worst = (f, k, float(err), float(e))
        return worst


def job(name, seed, n, old, salt):
    case, began = CASES[name], time.process_time()
    rng = random.Random(f"{salt}:{name}:{seed}" if salt else zlib.crc32(name.encode()) * 1000 + seed)
    model = case.old if old else case.model
    out, refused = [], {}
    rows = [tuple(e) for e in case.edges] if seed == 0 else []
    for _ in range(n):
        rows.append(tuple(case.sample(rng)))
    for args in rows:
        try:
            f = figure(case, args, model)
        except ArithmeticError as e:
            f = f"the truth failed: {e}"
        if isinstance(f, str):
            refused.setdefault(f, []).append(args)
        else:
            out.append((*f, args))
    out.sort(key=lambda r: -r[0])
    return name, [r[0] for r in out], out[:3], {k: (len(v), v[0]) for k, v in refused.items()}, time.process_time() - began


def engine(kind, r, n_s):
    """How far truth/sigma.c is from truth/power.py on one integral, relative, for Planck's cosmology with this n_s."""
    values = [n_s if f == "n_s" else v for f, v in zip(TB.FIELDS, C.PLANCK)]
    with T.wide_range():
        c, python = TP.engines(kind, T.Real(r), TB.Cosmo([T.Real(v) for v in values]))
        return kind, r, n_s, float(abs(c - python) / abs(python))


def engines(workers):
    """Each of sigma.c's six kinds at three radii and slopes: a mild spectrum, a steep one, and one nearly as steep as σ allows."""
    jobs = [(kind, r, n_s) for r, n_s in ((8.0, 0.965), (0.3, -1.6), (40.0, -2.5)) for kind in (0, 3, 1, 4, 5, 2)]
    with ProcessPoolExecutor(workers) as pool:
        got = list(pool.map(engine, *zip(*jobs)))
    bad = [g for g in got if not g[3] <= ENGINES]
    for g in bad:
        print(f"  kind {g[0]} at R = {g[1]}, n_s = {g[2]}: {g[3]:.2e}")
    print(f"truth_check --engines: {len(got)} integrals, {max(g[3] for g in got):.1e} apart at worst, {len(bad)} past {ENGINES}")
    return 1 if bad else 0


def shares(names, rows, floor, n):
    """`names` in n shares of about equal work, each case whole in one: the dearest first, each to the share with the least so far."""
    out, load = [[] for _ in range(n)], [0] * n
    for name in sorted(names, key=lambda c: -max(floor, rows // CASES[c].cost) * CASES[c].cost):
        k = load.index(min(load))
        out[k].append(name)
        load[k] += max(floor, rows // CASES[name].cost) * CASES[name].cost
    return out


def main(argv):
    p = argparse.ArgumentParser(prog="truth_check.py")
    p.add_argument("root")
    p.add_argument("--rows", type=int, default=1500)
    p.add_argument("--floor", type=int, default=30, help="the fewest rows a case gets, however dear")
    p.add_argument("--only", default="")
    p.add_argument("--worst", action="store_true")
    p.add_argument("--old", action="store_true")
    p.add_argument("--times", action="store_true")
    p.add_argument("--share", default="1/1", help="k/n: the k-th of n shares of the cases, for n runs that make a whole one between them")
    p.add_argument("--salt", default="", help="other rows than the gate's, for an audit")
    p.add_argument("--engines", action="store_true")
    p.add_argument("--workers", type=int, default=max(2, (os.cpu_count() or 4) // 2))
    a = p.parse_args(argv[1:])
    if a.engines:
        return engines(a.workers)
    names = [c.name for c in C.CASES if any(x in c.name for x in a.only.split(",")) and (not a.old or c.old)]
    if not names:
        print(f"truth_check: no case is named like {a.only!r}")
        return 1
    k, n = map(int, a.share.split("/"))
    if not 1 <= k <= n:
        p.error(f"there is no share {a.share}")
    mine = set(shares(names, a.rows, a.floor, n)[k - 1])
    names = [name for name in names if name in mine]
    jobs = []
    for name in names:
        n = max(a.floor, a.rows // CASES[name].cost)
        parts = max(1, min(12, n * CASES[name].cost // 250))
        jobs += [(name, s, n // parts + (s < n % parts), a.old, a.salt) for s in range(parts)]
    jobs.sort(key=lambda j: -CASES[j[0]].cost)
    got, spent = {n: ([], [], {}) for n in names}, dict.fromkeys(names, 0.0)
    with ProcessPoolExecutor(a.workers) as pool:
        for name, figures, worst, refused, cpu in pool.map(job, *zip(*jobs)):
            spent[name] += cpu
            got[name][0].extend(figures)
            got[name][1].extend(worst)
            for k, (n, ex) in refused.items():
                got[name][2][k] = (got[name][2].get(k, (0, ex))[0] + n, ex)
    bad = rows = 0
    print(f"{'case':44} {'rows':>6} {'median':>7} {'99 %':>8} {'worst':>9}  worst output, its error and value")
    for name in names:
        figures, worst, refused = got[name]
        figures.sort()
        worst.sort(key=lambda r: -r[0])
        rows += len(figures)
        odd = {k: v for k, v in refused.items() if not k.startswith("error")}
        if not figures:
            print(f"{name:44} no rows: {refused}")
            bad += 1
            continue
        w = worst[0]
        flag = " *" if K and w[0] > K or odd else ""
        bad += bool(flag)
        print(f"{name:44} {len(figures):6} {figures[len(figures) // 2]:7.2f} {figures[int(0.99 * (len(figures) - 1))]:8.2f} {w[0]:9.3g}  "
              f"[{w[1]}] {w[2]:.2e} of {w[3]:.4g}{flag}")
        for k, (n, ex) in sorted(refused.items()):
            if not k.startswith("error") or a.worst:
                print(f"      {n} rows: {k}" + (f"  {ex}" if a.worst or not k.startswith("error") else ""))
        if a.worst:
            for r in worst[:2]:
                print(f"      {r[0]:.3g} at {r[4]}")
    if a.times:
        print("CPU seconds: " + ", ".join(f"{n} {s:.1f}" for n, s in sorted(spent.items(), key=lambda x: -x[1])[:20]))
    print(f"truth_check: {len(names)} cases, {rows} rows, {bad} past the bound" + (f" K = {K}" if K else " (K is not fixed yet)"))
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
