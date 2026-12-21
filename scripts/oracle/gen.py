"""Writes the golden corpus and the generated Cyrius files, from the spec's facts and the accurate models (ADR 004).

    python3 -I -B scripts/oracle/gen.py --write .      # tests/golden/ (never committed) and the committed generated files
    python3 -I -B scripts/oracle/gen.py --check .      # regenerate in memory: every file on disk is byte-identical
    python3 -I -B scripts/oracle/gen.py --committed .  # the same for the committed files alone (before --write)
    python3 -I -B scripts/oracle/gen.py --digests .    # tests/golden/ against scripts/oracle/digests.txt
    python3 -I -B scripts/oracle/gen.py --record .     # record the digests (after --write, and a review of what changed)

Generated and committed: nothing yet. The constants join after probe P3 has checked them against their sources. src/special.cyr and
src/special_data.cyr are scripts/vendor_pramana.py's. No Rust is run.

The golden modules, one tests/golden/<name>.tsv each:
- `math`: the primitives 1.0.1 calls, and erfc, each rounded once by MPFR: specials, branch points and brahmanda's ranges;
- `text`: Rust's `{}`, `{:.0}`, `{:.1}` and `{:.4}` of an f64, and serde_json's, from the exact value.

The structure is falak's scripts/oracle/gen.py.
"""
import hashlib
import math
import random
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import golden as G  # noqa: E402
import mpfr_ref as M  # noqa: E402
import rustsrc as R  # noqa: E402


# ── the golden modules ──────────────────────────────────────────────────────────────────────────────────────────────

def ulps(x, k):
    """x moved k ulps along the number line, staying finite."""
    o = M.bits(x)
    o = o if o < 1 << 63 else -(o & (1 << 63) - 1)
    o += k
    y = M.from_bits(o if o >= 0 else -o | 1 << 63)
    return y if math.isfinite(y) else x


SPECIAL = [0.0, -0.0, math.inf, -math.inf, math.nan, 5e-324, -5e-324, 2.2250738585072014e-308, M.from_bits(0x000FFFFFFFFFFFFF),
           1.7976931348623157e308, -1.7976931348623157e308, 1.0, -1.0, 0.5, -0.5, 2.0, -2.0, 1e-10, 0.1, -0.1, 10.0]
# Where a kernel changes its way, each taken with its neighbours.
EDGES = {"exp": (2.0 ** -54, 709.782712893384, -745.1332191019411), "expm1": (2.0 ** -53, 2.0 ** -6, 709.782712893384, -37.42994775023704),
         "log": (1.0,), "log1p": (2.0 ** -60, 2.0 ** -10, -1.0), "log10": (1.0, 1000.0, 1e16), "sin": (2.0 ** -26, math.pi / 2, math.pi, 200.0),
         "cos": (2.0 ** -26, math.pi / 2, math.pi, 200.0), "cbrt": (1.0, 8.0, 27.0),
         "erfc": (2.0 ** -54, 0.0625, 0.47693627620447, 1.7092, 2.884556529, 5.863584748755168, 26.543258454250978, 27.226017111108362)}
RUST_NAME = {"expm1": "f64::exp_m1", "log": "f64::ln", "log1p": "f64::ln_1p", "erfc": "erfc"}
# brahmanda's own ranges: what the call sites pass (ln k, ln(1 + z), kR, masses, ν/√2 …).
RANGE = {"exp": (-60.0, 12.0), "expm1": (0.0, 11.6), "log": (1e-6, 1e5), "log1p": (-0.99, 1e5), "log10": (1e6, 1e17), "sin": (0.0, 1e4),
         "cos": (0.0, 200.0), "cbrt": (0.0, 1e70), "erfc": (-7.0, 28.0)}


def math_rows():
    m = G.Module("math")
    rng = random.Random(20261221)
    for name in M.ONE_ARG:
        fn = getattr(M, name)
        xs = list(SPECIAL)
        for e in EDGES[name]:
            xs += [s * ulps(e, d) for d in (-2, -1, 0, 1, 2) for s in (1.0, -1.0)]
        lo, hi = RANGE[name]
        xs += [rng.uniform(lo, hi) for _ in range(120)]
        xs += [math.copysign(2.0 ** rng.uniform(-40, 9), rng.random() - 0.5) for _ in range(60)]
        for x in dict.fromkeys(map(M.bits, xs)):
            x = M.from_bits(x)
            m.row(RUST_NAME.get(name, f"f64::{name}"), "C", [G.f(x)], [G.f(fn(x))])
    fixed = sorted({float(t) for f in R.FILES for _, t in R.powf_exponents(f)})              # every literal exponent the spec has
    pairs = [(a, b) for a in SPECIAL for b in SPECIAL] + [(10.0 ** rng.uniform(-6, 6), y) for y in fixed for _ in range(8)]
    pairs += [(10.0, rng.uniform(-12.0, 17.0)) for _ in range(150)] + [(10.0 ** rng.uniform(-6, 5), rng.uniform(-3.0, 5.0)) for _ in range(150)]
    for a, b in pairs:
        m.row("f64::powf", "C", [G.f(a), G.f(b)], [G.f(M.pow(a, b))])
    for n in M.POWI_N:
        for x in SPECIAL + [rng.uniform(-10.0, 10.0) for _ in range(60)] + [2.0 ** rng.uniform(-300, 300) for _ in range(60)]:
            m.row("f64::powi", "C", [G.f(x), G.i(n)], [G.f(M.powi(x, n))])
    return m


def text_values():
    """The f64s the text rows and probe P7 print: specials, ties, carries, powers, the spec's literals and random ones."""
    rng = random.Random(7)
    out = SPECIAL + [0.00005, 0.00015, 2.5, 0.125, 0.375, 0.99995, 9.99995, 9999.5, 99995.0, 0.25, 0.35, 0.05, 0.95, 0.03125,
                     203.5, 81.0, 0.6096, 1e15, 1e16, 1e21, 123456.789, 0.1 + 0.2, 1e-7, 1e-5, 9.999e-6, 2.0 ** 53 - 1]
    out += [(2 * k + 1) / 2.0 for k in range(40)] + [(2 * k + 1) / 4.0 for k in range(40)] + [(2 * k + 1) / 32.0 for k in range(40)]    # ties at 0, 1 and 4 places
    out += [2.0 ** e for e in range(-1074, 1024, 37)] + [M.from_decimal(f"1e{k}") for k in range(-323, 309, 9)]
    out += [M.from_decimal(t) for f in R.FILES for _, _, _, _, _, texts in R.consts(f) for t in (texts or [])]
    out += [M.from_bits(rng.getrandbits(64)) for _ in range(400)] + [rng.uniform(-180.0, 180.0) for _ in range(200)]
    return [M.from_bits(b) for b in dict.fromkeys(map(M.bits, out))]


def text_rows():
    m = G.Module("text")
    for x in text_values():
        m.row("{}", "A", [G.f(x)], [G.s(G.rust_display(x))])
        for places in (0, 1, 4):                                   # what examples/basic.rs prints
            m.row(f"{{:.{places}}}", "A", [G.f(x)], [G.s(G.rust_fixed(x, places))])
        m.row("serde_json", "A", [G.f(x)], [G.s(G.serde_text(x))])
    return m


# ── files ───────────────────────────────────────────────────────────────────────────────────────────────────────────

# Every committed generated file: path → its text's maker. literals.py reads this table.
COMMITTED = {}
MODULES = (math_rows, text_rows)


def committed():
    return {path: make() for path, make in COMMITTED.items()}


def corpus():
    return {f"tests/golden/{m.name}.tsv": m.render() for m in (make() for make in MODULES)}


def digests(files):
    return "".join(f"{hashlib.sha256(t.encode()).hexdigest()}  {p}\n" for p, t in sorted(files.items()))


def compare(root, files, what):
    bad = [p for p, text in files.items() if not (root / p).is_file() or (root / p).read_text(encoding="utf-8") != text]
    for p in bad:
        print(f"  not current: {p}")
    print(f"gen {what}: {len(files)} files, {len(bad)} not current")
    return 1 if bad else 0


def main(argv):
    if len(argv) != 3 or argv[1] not in ("--write", "--check", "--committed", "--digests", "--record"):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    M.self_checks()
    G.self_checks()
    what, root = argv[1], Path(argv[2])
    record = HERE / "digests.txt"
    if what == "--committed":
        return compare(root, committed(), what)
    if what in ("--digests", "--record"):
        files = {f"tests/golden/{p.name}": p.read_text(encoding="utf-8") for p in sorted((root / "tests/golden").glob("*.tsv"))}
        text = digests(files)
        if what == "--record":
            record.write_text(text, encoding="utf-8")
            print(f"gen --record: {len(files)} digests")
            return 0
        same = record.is_file() and record.read_text(encoding="utf-8") == text
        print(f"gen --digests: {len(files)} files, " + ("every digest as recorded" if same else "NOT as recorded"))
        return 0 if same else 1
    files = {**committed(), **corpus()}
    if what == "--check":
        stray = {f"tests/golden/{p.name}" for p in (root / "tests/golden").glob("*")} - files.keys()
        for p in sorted(stray):
            print(f"  stray: {p}")
        return compare(root, files, what) or (1 if stray else 0)
    for p, text in files.items():
        (root / p).parent.mkdir(parents=True, exist_ok=True)
        (root / p).write_text(text, encoding="utf-8")
    rows = sum(t.count("\n") - 4 for p, t in files.items() if p.startswith("tests/golden/"))
    print(f"gen --write: {len(files)} files, {rows} golden rows")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
