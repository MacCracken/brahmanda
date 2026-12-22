"""M4's probe of SHAM's halo abundance (port plan §3; ADR 007): how wide a panel of its march may be.

    python3 -I -B scripts/probes/m4_sham.py [cases]

n(>M_h) = ∫ (dn/d ln M) dt over t = ln(M/M_h) from 0. The integrand falls at the rate λ = 1 + (|d ln σ/d ln R|/3)(ν² − 1) in t, which at
high redshift is above a hundred. The march takes panels of `folds`/λ, no wider than `cap`, and stops at the first that adds less than
`least` of the sum. Each setting is held to a march of 2 e-folds and at most 0.5 a panel, in the port's own arithmetic, since one row
takes a thousand mass functions. The cosmologies, redshifts and masses are drawn as the truth gate draws them, and to z = 20. An
abundance below 1e-290 is left out: its mass functions reach the subnormals.

Over u = log₁₀ M, as 1.0.1 has it, every setting is 1e-14 off at the median: u is 8 to 16, so a node's rounding, and log₁₀ M_h's, are
2e-15 dex, times a decay of tens to hundreds.

A rounding of σ comes into the integrand times ν², which λ follows, whatever the rule; so a difference is counted over λ at M_h.
"""
import random
import struct
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "scripts/oracle")]

from model import cosmology as MC  # noqa: E402
from truth import cases as T  # noqa: E402

OUT = ROOT / "build/probes"
LEAST = 2.0 ** -60
SETTINGS = [(f, 2.5, LEAST) for f in (6.0, 8.0, 10.0, 12.0, 14.0, 18.0)] + [(10.0, cap, LEAST) for cap in (1.5, 3.0, 3.5, 4.5)] + [
    (10.0, 2.5, 2.0 ** -54), (2.0, 0.5, 2.0 ** -70)]
MODULES = ("constants special_data special mathx numtext owned error logging json cosmology_data cosmology background_data background "
           "transfer_data transfer power_data power halo_data halo mass_function").split()
WORKERS = 8


def bits(x):
    return struct.unpack("<q", struct.pack("<d", x))[0]


def value(h):
    return struct.unpack("<d", struct.pack("<Q", int(h, 16)))[0]


def draw(r):
    z = r.choice((0.0, r.uniform(0.0, 3.0), r.uniform(3.0, 10.0), r.uniform(10.0, 20.0)))
    u = r.choice((12.0, r.uniform(8.0, 16.0), r.uniform(11.0, 15.0), 15.9))
    preset = r.random() < 0.3
    c = tuple(MC.planck2018()) if preset else T.cosmo_matter(r, z)
    return (10.0 ** u, z, *c[:10])


def run(part, rows):
    cells = [bits(x) for row in rows for x in row]
    settings = [bits(x) for s in SETTINGS for x in s]
    src = "".join(f'include "src/{m}.cyr"\n' for m in MODULES)
    src += f"const CASES = {len(rows)};\nconst SETTINGS = {len(SETTINGS)};\n"
    src += f"var case_cells: i64[{len(cells)}] = {{ {', '.join(map(str, cells))} }};\n"
    src += f"var setting_cells: i64[{len(settings)}] = {{ {', '.join(map(str, settings))} }};\n"
    src += (ROOT / "scripts/probes/m4_sham.cyr").read_text(encoding="utf-8")
    f, exe = OUT / f"m4_sham_{part}.cyr", OUT / f"m4_sham_{part}"
    f.write_text(src, encoding="utf-8")
    subprocess.run(["cyrius", "build", "--locked", str(f.relative_to(ROOT)), str(exe.relative_to(ROOT))], cwd=ROOT, check=True, capture_output=True)
    text = subprocess.run([str(exe)], cwd=ROOT, check=True, capture_output=True, text=True).stdout
    got = {}
    for ln in text.splitlines():
        k, s, e, calls, h, lam = ln.split()
        got[int(k), int(s)] = (int(e), int(calls), value(h), value(lam))
    return got


def main(argv):
    n = int(argv[1]) if argv[1:] else 96
    OUT.mkdir(parents=True, exist_ok=True)
    r = random.Random("M4 sham")
    rows = [draw(r) for _ in range(n)]
    parts = [rows[w::WORKERS] for w in range(WORKERS)]
    with ThreadPoolExecutor(WORKERS) as pool:
        got = list(pool.map(run, range(WORKERS), parts))
    ref = len(SETTINGS) - 1
    print(f"{'folds':>6} {'cap':>5} {'calls':>6} {'most':>5} {'median':>9} {'worst':>9}  the worst's M, z, n_s")
    for s in range(ref):
        off, calls, refused = [], [], 0
        for part, g in zip(parts, got):
            for k, row in enumerate(part):
                (e, c, x, lam), (e0, _, x0, _) = g[k, s], g[k, ref]
                assert e == e0, (row, e, e0)
                if e or x0 < 1e-290:
                    refused += 1
                    continue
                calls.append(c)
                off.append((abs(x / x0 - 1.0) * 2.0 ** 53 / max(1.0, lam), row))
        off.sort(key=lambda t: t[0])
        w = off[-1]
        print(f"{SETTINGS[s][0]:6} {SETTINGS[s][1]:5} {sum(calls) / len(calls):6.0f} {max(calls):5} {off[len(off) // 2][0]:9.2f} {w[0]:9.1f}  "
              f"{w[1][0]:.3g} {w[1][1]:.2f} {w[1][7]:.3f}")
    print(f"{n} cases, {refused} refused or below 1e-290; the reference takes {max(g[k, ref][1] for g in got for k, s in g if s == ref)} calls at most; "
          "differences in units of λ 2^-53, relative")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
