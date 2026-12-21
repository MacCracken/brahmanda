"""P1, the quadrature half: hisab's rule under brahmanda's kinds of integrand, on three targets, against the golden model (D9, ADR 007).

    python3 -I -B scripts/probes/p1_quad.py [--targets elf,aarch64,pe]

scripts/probes/p1_quad.cyr prints each result's bits. Here the model (scripts/oracle/model/quad.py, on MPFR's functions) gives the same
integrals, and every line has to agree at 0 ulp, on every target. It also checks what the plan's §5 step 0 asked of a hisab release: the
bundle's nodes and weights are the nearest doubles to the exact ones, nothing is allocated, and a refusal leaves `out` alone. Run it
again, with the golden corpus, before taking a new hisab tag. Exit 1 on a difference.
"""
import math
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))

import mpfr_ref as M  # noqa: E402
import targets as T  # noqa: E402
from model import quad  # noqa: E402

WORK = ROOT / "build" / "p1-quad"
MAX = 1.7976931348623157e308
gl = quad.gauss_legendre


# ── the integrands, in the probe's operation order ──────────────────────────────────────────────────────────────────

class Cosmo:
    def __init__(self, om=0.3, ok=0.0, or_=0.00008, w0=-1.0, wa=0.0):
        self.om, self.ok, self.or_, self.w0, self.wa, self.ol = om, ok, or_, w0, wa, 1.0 - om - ok - or_
        self.constant = w0 == -1.0 and wa == 0.0

    def e2(self, z):
        o = 1.0 + z
        o2 = o * o
        de = 1.0 if self.constant else M.pow(o, 3.0 * (1.0 + self.w0 + self.wa)) * M.exp(-3.0 * self.wa * (1.0 - 1.0 / o))
        return self.or_ * o2 * o2 + self.om * o2 * o + self.ok * o2 + self.ol * de

    def distance(self, u):
        z = M.expm1(u)
        return (1.0 + z) / math.sqrt(self.e2(z))

    def lookback(self, u):
        return 1.0 / math.sqrt(self.e2(M.expm1(u)))

    def age(self, s):
        if s == 0.0:
            return 0.0
        a = s * s
        a2 = a * a
        de = a2 * a2 if self.constant else M.pow(a, 1.0 - 3.0 * (self.w0 + self.wa)) * M.exp(-3.0 * self.wa * (1.0 - a))
        return 2.0 * s * s * s / math.sqrt(self.or_ + self.om * a + self.ok * a2 + self.ol * de)

    def stars(self, z):
        o = 1.0 + z
        sfr = 0.015 * M.pow(o, 2.7) / (1.0 + M.pow(o / 2.9, 5.6))
        return sfr / (o * math.sqrt(self.e2(z)))


COSMOS = (Cosmo(om=0.315, or_=0.0000914), Cosmo(ok=0.02, w0=-0.9, wa=0.1), Cosmo(ok=-0.1, w0=-0.6, wa=-1.2), Cosmo(om=1.0, or_=0.0),
          Cosmo(om=0.05, or_=0.00009))


def eisenstein_hu(om, ob, h, t):
    theta = t / 2.7
    wm, wb, fb = om * h * h, ob * h * h, ob / om
    s = 44.5 * M.log(9.83 / wm) / math.sqrt(1.0 + 10.0 * M.pow(wb, 0.75))
    ag = 1.0 - 0.328 * M.log(431.0 * wm) * fb + 0.38 * M.log(22.3 * wm) * fb * fb
    theta2, omh = theta * theta, om * h

    def transfer(k):
        ks = 0.43 * k * h * s
        ks2 = ks * ks
        q = k * theta2 / (omh * (ag + (1.0 - ag) / (1.0 + ks2 * ks2)))
        l0 = M.log(2.0 * 2.718281828459045 + 1.8 * q)
        return l0 / (l0 + (14.2 + 731.0 / (1.0 + 62.5 * q)) * q * q)
    return transfer


def window(x):
    x2 = x * x
    if x < 0.1:
        return (1.0 + x2 * (-1.0 / 10.0 + x2 * (1.0 / 280.0 + x2 * (-1.0 / 15120.0 + x2 / 1330560.0))),
                x * (-1.0 / 5.0 + x2 * (1.0 / 70.0 + x2 * (-1.0 / 2520.0 + x2 / 166320.0))))
    s, c = M.sin(x), M.cos(x)
    return 3.0 * (s - x * c) / (x * x * x), 3.0 * ((x * x - 3.0) * s + 3.0 * x * c) / (x * x * x * x)


def model():
    """{(name, i, j): bits} of every line the probe prints."""
    out = {}

    def row(name, i, j, x):
        out[name, i, j] = M.bits(x)
    for j, c in enumerate(COSMOS):
        for i, z in enumerate((0.001, 0.1, 1.0, 3.0, 10.0, 100.0, 1100.0, 100000.0, 2.0 ** -1015, 2.0 ** -1019, 2.0 ** -1022, 0x1234 * 5e-324, 5e-324)):
            u = M.log1p(z)
            row("distance", i, j, gl(c.distance, 0.0, u, 8))
            row("lookback", i, j, gl(c.lookback, 0.0, u, 8))
            row("age", i, j, gl(c.age, 0.0, math.sqrt(1.0 / (1.0 + z)), 16))
        for k in range(4):
            row("stars", k, j, gl(c.stars, 3.0 * k, 10.0, 4))
    transfer, ns = eisenstein_hu(0.315, 0.049, 0.674, 2.725), 0.965
    for j, r in enumerate((0.01, 0.1, 1.0, 8.0, 30.0, 100.0, 300.0)):
        for slope in (0, 1):
            def lnk(u):
                k = M.exp(u)
                x, t = k * r, transfer(k)
                d = M.exp((3.0 + ns) * u) * t * t / (2.0 * math.pi * math.pi)
                w, dw = window(x)
                return 2.0 * d * w * dw * x if slope else d * w * w
            lo, mid = -4.0 * 2.302585092994046 - 9.0, M.log(1.0 / r)
            row("sigma-low", j, slope, gl(lnk, lo, mid, math.ceil((mid - lo) / 1.5)))
            row("sigma-high", j, slope, gl(lambda x: lnk(M.log(x / r)) / x, 1.0, 200.0, 50))
    row("nested", 0, 0, gl(lambda x: gl(M.exp, 0.0, x, 2), 0.0, 1.0, 2))
    row("five", 0, 0, gl(M.exp, 0.0, 1.0, 8, points=5))
    row("reversed", 0, 0, gl(M.exp, 1.0, 0.0, 8, points=5))
    row("symmetric", 0, 0, gl(lambda x: x * x * x, -2.0, 2.0, 3))
    row("wide", 0, 0, gl(lambda x: 1.5, -MAX, MAX, 2))
    row("wide", 1, 0, gl(M.exp, -MAX, 1.0, 2))
    row("quarter", 0, 0, gl(lambda x: 9e37 * x, 0.0, MAX / 1e39, 2))
    row("infinite", 0, 0, gl(M.exp, 0.0, 1000.0, 2))
    seen = []

    def failing(x):
        seen.append(x)
        return math.nan if x > 0.5 else x
    row("failed", 0, 0, gl(failing, 0.0, 1.0, 4))
    out["failed-code", 0, 0], out["failed-calls", 0, 0] = 7, len(seen)
    row("failed-at", 0, 0, next(x for x in seen if x > 0.5))
    row("zero", 0, 0, 0.0)
    row("repeated", 0, 0, gl(COSMOS[0].distance, 0.0, M.log1p(1.0), 1))
    for name, want in (("zero-calls", 0), ("refused-so-far", 0), ("panels-0", 1), ("points-7", 1), ("untouched", 77), ("heap-growth", 0)):
        out[name, 0, 0] = want
    return out


def tables():
    """How many of the bundle's node and weight constants are not the nearest double to the exact value, and how many there are."""
    text = (ROOT / "lib" / "hisab.cyr").read_text(encoding="utf-8")
    have = {k: int(v.replace("_", ""), 16) for k, v in re.findall(r"\b_CALC_(G(?:L16|5)_[NXW]\d) = (0x[0-9A-Fa-f_]+)", text)}
    want = {f"G5_N{i}": x for i, (x, _) in enumerate(quad.RULES[5]) if i != 2} | {f"G5_W{i}": w for i, (_, w) in enumerate(quad.RULES[5])}
    want |= {f"GL16_X{i}": x for i, (x, _) in enumerate(quad.RULES[16][8:])} | {f"GL16_W{i}": w for i, (_, w) in enumerate(quad.RULES[16][8:])}
    if any(-a != b or v != w for (a, v), (b, w) in zip(quad.RULES[16][:8][::-1], quad.RULES[16][8:])):
        raise SystemExit("p1_quad: the model's own rule is not symmetric")
    return sum(have.get(k) != M.bits(v) for k, v in want.items()), len(want)


def run(target):
    lines = [ln.split() for ln in T.run(target, WORK).read_text(encoding="ascii").splitlines()]
    return {(n, int(i), int(j)): int(w, 16) for n, i, j, w in lines}


def main(argv):
    targets = T.chosen(argv)
    M.self_checks()
    off, constants = tables()
    print(f"p1_quad: {constants} table constants of lib/hisab.cyr, {off} not the nearest double")
    bad = off
    T.build("scripts/probes/p1_quad.cyr", WORK, targets)
    want, every = model(), T.side_by_side(targets, run)
    for t in targets:
        got = every[t]
        wrong = [k for k in want if got.get(k) != want[k]] + [k for k in got if k not in want]
        for k in wrong[:5]:
            print(f"  {t} {k}: got {got.get(k, -1):x}, want {want.get(k, -1):x}")
        bad += len(wrong)
        print(f"p1_quad: {t}: {len(got)} results, {len(wrong)} differ from the model")
    return 1 if bad else 0


if __name__ == "__main__":
    try:
        sys.exit(main(sys.argv))
    except T.Failed as e:
        print(f"p1_quad: {e}")
        sys.exit(2)
