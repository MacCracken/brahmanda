"""More rows than the gate has, for an audit: the golden corpus drawn with other seeds, and every numeric function on extreme and random
arguments, the port against the model bit for bit.

    python3 -I -B scripts/oracle/sweep.py . --fresh 2 --hostile 4       # so many corpora of each; --salt moves them all; --workers 3

A fresh corpus is gen.py's, some 28,000 rows. A hostile one takes each function's own samples and makes one to all of their f64s a special, the
neighbour of one, random bits, or up to 2^600 times as large or as small, and their integers the ends of the machine types. The rows are built
under build/sweep/ and replayed on x86_64. The model's answers are held to "a success is finite numbers" besides. A row whose formula raises in
Python, where IEEE 754 has an infinity or a NaN, or that takes the model more than 5 s, has nothing to be held to: it is left out and counted, with
an example. truth_check.py --rows does for the truth gate what this does for the bits. (falak 2.0.1's scripts/oracle/sweep.py.)
"""
import argparse
import math
import random
import re
import shutil
import signal
import struct
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from multiprocessing import get_context
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import golden as G  # noqa: E402
from emit import physics as P  # noqa: E402

SPECIAL = [0.0, -0.0, math.inf, -math.inf, math.nan, 5e-324, -5e-324, 2.2250738585072014e-308, 1.7976931348623157e308, -1.7976931348623157e308, 1.0, -1.0,
           math.nextafter(1.0, 0), math.nextafter(1.0, 2), math.nextafter(-1.0, 0), 1e-300, 1e300, 1e155, 1e-155, 1e16, -1e16, 1e-9, 0.1, 0.5, 4.0, -3.0, 1e4]
WHOLE = [0, 1, -1, 2, 3, 2 ** 31, 2 ** 32 - 1, 2 ** 32, -2 ** 63, 2 ** 63 - 1]
MANY, SOME = 300, 60                     # a function's rows in a hostile corpus: of a closed form, and of an integral


def evil(r, x, kind):
    if kind == "i":
        return r.choice([x, *WHOLE])
    c = r.random()
    if c < 0.45:
        return r.choice(SPECIAL)
    if c < 0.65:
        return struct.unpack("<d", struct.pack("<Q", r.getrandbits(64)))[0]
    if c < 0.85:
        return x * 2.0 ** r.randrange(-600, 600) if math.isfinite(x) else x
    return math.nextafter(x, r.choice((-math.inf, math.inf))) if r.random() < 0.5 else -x


class Late(Exception):
    pass


def ring(*_):
    raise Late("the model takes more than 5 s")


def hostile(salt):
    """({path: text} of the hostile modules, {(function, what is odd): [how many, an example]})."""
    mods, odd = {}, {}
    signal.signal(signal.SIGALRM, ring)
    for fn in P.FNS:
        if not fn.ins:
            continue
        m, r = mods.setdefault(fn.module, G.Module(fn.module)), random.Random(f"{salt}:{fn.rust}")
        kinds = "".join(P.CELLS.get(k, k) for k in fn.ins)
        pool = [*P.draws(fn), *P.EDGES.get(fn.rust, ())]
        for _ in range(SOME if fn.cls in "QD" else MANY):
            flat = list(r.choice(pool))
            for k in r.sample(range(len(flat)), min(len(flat), r.choice((1, 1, 1, 1, 2, 2, 3, len(flat))))):
                flat[k] = evil(r, flat[k], kinds[k])
            signal.setitimer(signal.ITIMER_REAL, 5)
            try:
                refused, cells = P.answer(fn, flat)
            except (ArithmeticError, ValueError, Late) as e:
                note(odd, fn, f"left out: {type(e).__name__}: {e}", flat)
                continue
            finally:
                signal.setitimer(signal.ITIMER_REAL, 0)
            if fn.outs[0] == "!" and not refused and any(c.startswith("f:") and (int(c[2:], 16) >> 52) & 2047 == 2047 for c in cells):
                note(odd, fn, "NOT FINITE, with success", flat)
            m.row(fn.rust, fn.cls, [P.token(k, x) for k, x in zip(kinds, flat, strict=True)], cells)
    files = {f"tests/golden/{n}.tsv": m.render() for n, m in mods.items()}
    return {**files, "tests/golden/modules.txt": "".join(f"{n}\n" for n in mods)}, odd


def note(odd, fn, what, flat):
    odd.setdefault((fn.rust, what), [0, flat])[0] += 1


def fresh(salt):
    base = random.Random

    class Salted(base):
        def __init__(self, seed=None):
            super().__init__(f"{salt}:{seed}")
    random.Random = Salted
    P._pools.clear()                     # what main drew for the hostile ones
    import gen
    try:
        return gen.corpus(), {}
    finally:
        random.Random = base


def one(job):
    root, kind, salt = job
    files, odd = (hostile if kind == "hostile" else fresh)(salt)
    here = root / "build" / "sweep" / f"{kind}-{salt}"
    shutil.rmtree(here, ignore_errors=True)
    for p, t in files.items():
        (here / p).parent.mkdir(parents=True, exist_ok=True)
        (here / p).write_text(t, encoding="utf-8")
    try:
        r = subprocess.run([str(root / "build/sweep/parity")], cwd=here, capture_output=True, text=True, timeout=600)
    except subprocess.TimeoutExpired:
        return kind, salt, "the port did not come back within ten minutes", odd, False
    (here / "log").write_text(r.stdout, encoding="utf-8")
    said = re.search(r"parity summary: (\d+) rows, (\d+) ok, 0 failing", r.stdout)
    fails = [x for x in r.stdout.split("\n") if "FAIL" in x and "modules.txt lists" not in x]            # a hostile corpus has fewer modules
    good = bool(said) and said[1] == said[2] and not fails
    return kind, salt, said[0] if said else f"exit {r.returncode}, {r.stdout[-400:]}", odd, good


def main(argv):
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    p.add_argument("root")
    p.add_argument("--fresh", type=int, default=2)
    p.add_argument("--hostile", type=int, default=4)
    p.add_argument("--salt", default="sweep")
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args(argv[1:])
    root = Path(a.root).resolve()
    (root / "build" / "sweep").mkdir(parents=True, exist_ok=True)
    (root / "build/sweep/parity.cyr").write_text('include "lib/assert.cyr"\ninclude "tests/parity.tcyr"\n', encoding="utf-8")
    made = subprocess.run(["cyrius", "build", "--locked", "build/sweep/parity.cyr", "build/sweep/parity"], cwd=root, capture_output=True, text=True)
    if made.returncode:
        print(made.stdout + made.stderr)
        return 2
    jobs = [(root, "hostile", f"{a.salt}{k}") for k in range(a.hostile)] + [(root, "fresh", f"{a.salt}{k}") for k in range(a.fresh)]
    bad, out = 0, {}
    if a.hostile:
        for fn in P.FNS:
            P.draws(fn)                  # once, for every process to change as it likes: these take a minute or two, and are kept
    with ProcessPoolExecutor(a.workers, mp_context=get_context("fork")) as pool:
        for kind, salt, said, odd, good in pool.map(one, jobs):
            print(f"{kind} {salt}: {said}", flush=True)
            bad += not good
            for k, (n, ex) in odd.items():
                out[k] = [out.get(k, [0])[0] + n, ex]
    for (name, what), (n, ex) in sorted(out.items()):
        print(f"  {name}: {n} rows {what}, as at {ex}")
    print(f"sweep: {len(jobs)} corpora, {bad} with a difference (the rows and logs are in build/sweep/)")
    return 1 if bad or any(w.startswith("NOT") for _, w in out) else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
