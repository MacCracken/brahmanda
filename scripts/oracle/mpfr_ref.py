"""Correctly rounded results from the system MPFR library: the primitives of brahmanda's bits gate (ADR 004, ADR 005).

    python3 -I -B scripts/oracle/mpfr_ref.py               # the self-checks
    python3 -I -B scripts/oracle/mpfr_ref.py --check .     # every class-C golden row of a single primitive against MPFR

MPFR (libmpfr.so.6, 4.x) is called through ctypes, so no Python package is needed. It runs at 53 bits with binary64's
exponent range (emin = -1073, emax = 1024) and `mpfr_subnormalize`, so subnormal results, overflow and exact ties round
once, exactly as IEEE round-to-nearest-even does. The binding is falak 2.0.1's scripts/oracle/mpfr_ref.py, cut to what
brahmanda calls, with log10, erfc and the regularized incomplete gamma added. No Rust anywhere.

Interface (binary64 in, binary64 out):
- `exp`, `expm1`, `log`, `log1p`, `log10`, `sin`, `cos`, `cbrt`, `erfc`, and `pow(x, y)`;
- `gamma_pq(a, x)`: P(a, x) and Q(a, x), each rounded once, with `gamma_ulps` for a computed value's error;
- `powi(x, n)`: x^n for an integer n, rounded once (D12);
- `from_decimal(text)`: a decimal text's nearest binary64, as rustc rounds a float literal;
- `round_exact(q)`: the nearest binary64 of an exact rational;
- `bits`, `from_bits`, `same` (bit-identical, or both NaN), `VERSION`.
"""
import ctypes
import ctypes.util
import math
import pathlib
import re
import struct
import sys
from decimal import Decimal, localcontext
from fractions import Fraction

_m = ctypes.CDLL(ctypes.util.find_library("mpfr") or "libmpfr.so.6")

# mpfr_t on LP64: _mpfr_prec (long), _mpfr_sign (int, padded), _mpfr_exp (long), _mpfr_d (limb *).
_T = ctypes.c_byte * 32
_P = ctypes.c_void_p
_RNDN = 0

ONE_ARG = ("exp", "expm1", "log", "log1p", "log10", "sin", "cos", "cbrt", "erfc")
TWO_ARG = ("pow",)

_m.mpfr_get_version.restype = ctypes.c_char_p
_m.mpfr_set_emin.argtypes = [ctypes.c_long]
_m.mpfr_set_emax.argtypes = [ctypes.c_long]
_m.mpfr_init2.argtypes = [_P, ctypes.c_long]
_m.mpfr_set_d.argtypes = [_P, ctypes.c_double, ctypes.c_int]
_m.mpfr_get_d.argtypes = [_P, ctypes.c_int]
_m.mpfr_get_d.restype = ctypes.c_double
_m.mpfr_subnormalize.argtypes = [_P, ctypes.c_int, ctypes.c_int]
_m.mpfr_subnormalize.restype = ctypes.c_int
# mpfr_strtofr returns the ternary value mpfr_subnormalize needs to round a subnormal text once.
_m.mpfr_strtofr.argtypes = [_P, ctypes.c_char_p, _P, ctypes.c_int, ctypes.c_int]
_m.mpfr_strtofr.restype = ctypes.c_int
for _n in ONE_ARG:
    getattr(_m, "mpfr_" + _n).argtypes = [_P, _P, ctypes.c_int]
    getattr(_m, "mpfr_" + _n).restype = ctypes.c_int
for _n in TWO_ARG:
    getattr(_m, "mpfr_" + _n).argtypes = [_P, _P, _P, ctypes.c_int]
    getattr(_m, "mpfr_" + _n).restype = ctypes.c_int

# The incomplete gamma, at 320 or 2,300 bits and MPFR's whole exponent range (Γ(a) passes 2^1024 at a = 171.6).
for _n, _args in (("gamma_inc", [_P, _P, _P, ctypes.c_int]), ("gamma", [_P, _P, ctypes.c_int]), ("div", [_P, _P, _P, ctypes.c_int]),
                  ("ui_sub", [_P, ctypes.c_ulong, _P, ctypes.c_int]), ("set", [_P, _P, ctypes.c_int]),
                  ("sub_d", [_P, _P, ctypes.c_double, ctypes.c_int]), ("div_2si", [_P, _P, ctypes.c_long, ctypes.c_int]),
                  ("check_range", [_P, ctypes.c_int, ctypes.c_int])):
    getattr(_m, "mpfr_" + _n).argtypes, getattr(_m, "mpfr_" + _n).restype = _args, ctypes.c_int
_m.mpfr_get_emin_min.restype = _m.mpfr_get_emax_max.restype = _m.mpfr_get_exp.restype = ctypes.c_long
_m.mpfr_get_exp.argtypes = _m.mpfr_zero_p.argtypes = [_P]

_a, _b, _r = _T(), _T(), _T()
for _v in (_a, _b, _r):
    _m.mpfr_init2(ctypes.byref(_v), 53)
PREC, EMIN, EMAX = 53, -1073, 1024
_m.mpfr_set_emin(EMIN)
_m.mpfr_set_emax(EMAX)

VERSION = _m.mpfr_get_version().decode()


def bits(x):
    return struct.unpack("<Q", struct.pack("<d", x))[0]


def from_bits(b):
    return struct.unpack("<d", struct.pack("<Q", b))[0]


def same(x, y):
    """Bit-identical, or both NaN (a NaN's payload is not a rounding)."""
    return (x != x and y != y) or bits(x) == bits(y)


def _one(name):
    fn, pa, pr = getattr(_m, "mpfr_" + name), ctypes.byref(_a), ctypes.byref(_r)

    def call(x):
        _m.mpfr_set_d(pa, x, _RNDN)
        _m.mpfr_subnormalize(pr, fn(pr, pa, _RNDN), _RNDN)
        return _m.mpfr_get_d(pr, _RNDN)
    call.__name__ = name
    return call


def _two(name):
    fn, pa, pb, pr = getattr(_m, "mpfr_" + name), ctypes.byref(_a), ctypes.byref(_b), ctypes.byref(_r)

    def call(x, y):
        _m.mpfr_set_d(pa, x, _RNDN)
        _m.mpfr_set_d(pb, y, _RNDN)
        _m.mpfr_subnormalize(pr, fn(pr, pa, pb, _RNDN), _RNDN)
        return _m.mpfr_get_d(pr, _RNDN)
    call.__name__ = name
    return call


for _n in ONE_ARG:
    globals()[_n] = _one(_n)
for _n in TWO_ARG:
    globals()[_n] = _two(_n)


def powi(x, n):
    """Rust's `x.powi(n)` at the accuracy standard (D12): x^n rounded once, for an i32 n."""
    if not isinstance(n, int) or not -(2 ** 31) <= n < 2 ** 31:
        raise ValueError(f"powi: {n!r} is not an i32")
    return pow(x, float(n))


_wa, _wx = _T(), _T()
for _v in (_wa, _wx):
    _m.mpfr_init2(ctypes.byref(_v), 53)
# (P, Q, scratch) at 320 bits, and at 2,300 for a P below 2^-200 (it can be as small as 2^-1074), which 1 − Q would lose.
_GAMMA = [tuple(_T() for _ in range(3)) for _ in range(2)]
for _vs, _bits in zip(_GAMMA, (320, 2300)):
    for _v in _vs:
        _m.mpfr_init2(ctypes.byref(_v), _bits)


def _gamma_wide(a, x):
    """(P, Q, scratch) as MPFR numbers: Q = Γ(a, x)/Γ(a), and P = 1 − Q, each to 100 bits or more. For finite a > 0 and x > 0."""
    _m.mpfr_set_emin(_m.mpfr_get_emin_min())
    _m.mpfr_set_emax(_m.mpfr_get_emax_max())
    pa, px = ctypes.byref(_wa), ctypes.byref(_wx)
    _m.mpfr_set_d(pa, a, _RNDN)
    _m.mpfr_set_d(px, x, _RNDN)
    for vs in _GAMMA:
        pp, pq, pg = map(ctypes.byref, vs)
        _m.mpfr_gamma_inc(pq, pa, px, _RNDN)
        _m.mpfr_gamma(pg, pa, _RNDN)
        _m.mpfr_div(pq, pq, pg, _RNDN)
        _m.mpfr_ui_sub(pp, 1, pq, _RNDN)
        if not _m.mpfr_zero_p(pp) and _m.mpfr_get_exp(pp) > -200:
            break
    return vs


def _narrow():
    _m.mpfr_set_emin(EMIN)
    _m.mpfr_set_emax(EMAX)


def _nearest(v):
    """v rounded to binary64 once, by its exact error against each neighbour of its double."""
    p = ctypes.byref(_r)
    t = _m.mpfr_set(p, v, _RNDN)
    _narrow()
    t = _m.mpfr_check_range(p, t, _RNDN)
    _m.mpfr_subnormalize(p, t, _RNDN)
    return _m.mpfr_get_d(p, _RNDN)


def gamma_pq(a, x):
    """(P(a, x), Q(a, x)), the regularized incomplete gammas, each rounded once. For finite a > 0 and x > 0."""
    vp, vq, _ = _gamma_wide(a, x)
    p = _nearest(ctypes.byref(vp))
    return p, _nearest(ctypes.byref(vq))


def gamma_ulps(a, x, p, q):
    """How far p and q are from the exact P(a, x) and Q(a, x), in ulps of the exact values. For finite a > 0 and x > 0."""
    vp, vq, scratch = _gamma_wide(a, x)
    out, d = [], ctypes.byref(scratch)
    for v, got in ((vp, p), (vq, q)):
        e = _m.mpfr_get_exp(ctypes.byref(v)) if not _m.mpfr_zero_p(ctypes.byref(v)) else -1074
        _m.mpfr_sub_d(d, ctypes.byref(v), got, _RNDN)
        _m.mpfr_div_2si(d, d, max(e - 53, -1074), _RNDN)
        out.append(abs(_m.mpfr_get_d(d, _RNDN)))
    _narrow()
    return tuple(out)


_DECIMAL = re.compile(r"[+-]?(\d+\.?\d*|\.\d+)([eE][+-]?\d+)?")


def from_decimal(text):
    if not _DECIMAL.fullmatch(text):
        raise ValueError(f"from_decimal: {text!r} is not a decimal text")
    p = ctypes.byref(_r)
    _m.mpfr_subnormalize(p, _m.mpfr_strtofr(p, text.encode(), None, 10, _RNDN), _RNDN)
    return _m.mpfr_get_d(p, _RNDN)


# ── an independent reference for the self-checks: exact rationals, and series in exact arithmetic ────────────────────

def round_exact(q):
    """The nearest binary64 to the exact rational q, ties to even, subnormals and overflow included."""
    if q == 0:
        return 0.0
    a = abs(q)
    e = a.numerator.bit_length() - a.denominator.bit_length()
    while Fraction(2) ** e > a:
        e -= 1
    while Fraction(2) ** (e + 1) <= a:
        e += 1
    unit = Fraction(2) ** (max(e + 1, EMIN + PREC - 1) - PREC)
    n, rem = divmod(a, unit)
    if rem * 2 > unit or (rem * 2 == unit and n % 2 == 1):
        n += 1
    v = n * unit
    v = math.inf if v >= Fraction(2) ** EMAX else float(v)
    return -v if q < 0 else v


def _dec_ref(fn, x, digits=90):
    """fn(x) in Decimal from exp, ln and sqrt alone, rounded exactly; refuses a value too close to a boundary."""
    with localcontext() as ctx:
        ctx.prec, ctx.Emax, ctx.Emin = digits + 40, 999999, -999999
        d = Decimal(x)
        v = {"exp": lambda: d.exp(), "expm1": lambda: d.exp() - 1, "log": lambda: d.ln(), "log1p": lambda: (1 + d).ln(),
             "log10": lambda: d.log10(), "cbrt": lambda: (abs(d).ln() / 3).exp().copy_sign(d)}[fn]()
    q = Fraction(v)
    slack = abs(q) * Fraction(1, 10 ** (digits - 25)) + Fraction(1, 10 ** digits)
    lo, hi = round_exact(q - slack), round_exact(q + slack)
    if lo != hi:
        raise AssertionError(f"_dec_ref: {fn}({x}) lies too close to a rounding boundary")
    return lo


def _pi(digits):
    """π to `digits` decimals, by Machin's formula in integers."""
    one = 10 ** (digits + 10)

    def atan_inv(n):
        total, term, k = 0, one // n, 0
        while term:
            total, term, k = total + (-1) ** k * (term // (2 * k + 1)), term // (n * n), k + 1
        return total
    return Fraction(4 * (4 * atan_inv(5) - atan_inv(239)), one)


def _erfc_ref(x):
    """erfc of a moderate x: 1 − (2/√π) Σ (−1)^k x^(2k+1)/(k! (2k + 1)), in exact rationals but for the root; rounded exactly."""
    q = Fraction(x)
    s, t, k = Fraction(0), q, 0
    while abs(t) > Fraction(1, 10 ** 90) or k < abs(q) * q:
        s, k = s + t / (2 * k + 1), k + 1
        t = -t * q * q / k
    with localcontext() as ctx:
        ctx.prec = 130
        pi = _pi(120)
        root = Fraction((Decimal(pi.numerator) / Decimal(pi.denominator)).sqrt())
    v = 1 - 2 * s / root
    slack = Fraction(1, 10 ** 75)
    lo, hi = round_exact(v - slack), round_exact(v + slack)
    if lo != hi:
        raise AssertionError(f"_erfc_ref: {x} lies too close to a rounding boundary")
    return lo


def _taylor_ref(fn, x):
    """sin or cos of a moderate x by its series in exact rationals; rounded exactly."""
    q = Fraction(x)
    k = 1 if fn == "sin" else 0
    s, t = Fraction(0), q if k else Fraction(1)
    while abs(t) > Fraction(1, 10 ** 60):
        s, t, k = s + t, -t * q * q / ((k + 1) * (k + 2)), k + 2
    slack = Fraction(1, 10 ** 58)
    lo, hi = round_exact(s - slack), round_exact(s + slack)
    if lo != hi:
        raise AssertionError(f"_taylor_ref: {fn}({x}) lies too close to a rounding boundary")
    return lo


POWI_N = (-4, -2, 2, 3, 4)          # the exponents 1.0.1 passes to powi (rustsrc.powi_exponents; cr_verify.py compares)


def self_checks():
    g = globals()
    inf, nan = math.inf, math.nan
    # Exact ties round to even; subnormal, overflow and −1 ends.
    assert bits(pow(3 * 2.0 ** -215, 5.0)) == 122 and pow(0.5, 1075.0) == 0.0 and bits(pow(0.5, 1074.0)) == 1
    assert bits(exp(-745.1332191019411)) == 1 and exp(-745.2) == 0.0 and exp(709.78) < inf and exp(709.8) == inf
    assert expm1(-40.0) == -1.0 and expm1(5e-324) == 5e-324
    assert erfc(27.226017111108362) == 5e-324 and erfc(27.3) == 0.0 and erfc(-6.0) == 2.0 and erfc(1e-300) == 1.0
    # Specials (C99 Annex F, as glibc's).
    for fn, x, want in (("log", 1.0, 0.0), ("log", 0.0, -inf), ("log", -0.0, -inf), ("log", -1.0, nan), ("log1p", -1.0, -inf),
                        ("log1p", -0.0, -0.0), ("exp", -inf, 0.0), ("exp", nan, nan), ("sin", -0.0, -0.0), ("sin", inf, nan),
                        ("cos", inf, nan), ("cos", 0.0, 1.0), ("log10", 1000.0, 3.0), ("log10", 0.0, -inf), ("log10", -1.0, nan),
                        ("erfc", inf, 0.0), ("erfc", -inf, 2.0), ("erfc", nan, nan), ("erfc", -0.0, 1.0),
                        ("cbrt", -0.0, -0.0), ("cbrt", -inf, -inf), ("cbrt", -27.0, -3.0), ("cbrt", nan, nan)):
        assert same(g[fn](x), want), (fn, x, g[fn](x))
    for x, y, want in ((-1.0, inf, 1.0), (nan, 0.0, 1.0), (-0.0, 3.0, -0.0), (-1.0, 0.5, nan), (0.0, 2.0, 0.0)):
        assert same(pow(x, y), want), (x, y)
    # powi and cbrt against exact rational arithmetic; n = 2 is x·x.
    for x in (0.3, 1.1, 1.0092592592592593, 1e-30, -2.7, 1.0 + 2.0 ** -52, 2.0 ** -200 / 3.0):
        for n in POWI_N:
            assert same(powi(x, n), round_exact(Fraction(x) ** n)), (x, n)
        assert same(powi(x, 2), x * x), x
        c = Fraction(cbrt(abs(x)))
        u = Fraction(math.ulp(float(c)))
        assert (c - u / 2) ** 3 <= Fraction(abs(x)) <= (c + u / 2) ** 3, x
    # The transcendentals against Decimal built from exp, ln and sqrt, and against exact series.
    for x in (1e-9, 0.001, 0.1, 0.37, -0.37, 0.7, 0.999, 1.0 - 2.0 ** -40):
        for fn in ("exp", "expm1", "log1p", "cbrt"):
            assert g[fn](x) == _dec_ref(fn, x), (fn, x)
    for x in (1.5, -3.7, 24.9, 300.0, 709.0):
        for fn in ("exp", "expm1", "cbrt"):
            assert g[fn](x) == _dec_ref(fn, x), (fn, x)
    for x in (1e-300, 0.37, 1.5, 24.9, 1e12, 2.72e77):
        for fn in ("log", "log10"):
            assert g[fn](x) == _dec_ref(fn, x), (fn, x)
    for x in (1e-9, 0.1, -0.7, 1.3, 2.5, -3.0, 5.0, 8.0):
        assert erfc(x) == _erfc_ref(x), x
    # P(a, x): 1 − e^-x at a = 1, erf(√x) at a = 1/2 (x = 4 and 1/4 have exact roots), and P + Q = 1 a step up: P(2, x) = 1 − (1 + x)e^-x.
    for x in (1e-12, 0.3, 1.0, 30.0):
        p, q = gamma_pq(1.0, x)
        assert p == -expm1(-x) and q == exp(-x), x
    for x, r in ((0.25, 0.5), (4.0, 2.0), (100.0, 10.0)):
        assert gamma_pq(0.5, x)[1] == erfc(r), x
    p, q = gamma_pq(8.0, 7.669249442500804)          # b_4 of a de Vaucouleurs profile: half the light
    assert abs(p - 0.5) < 1e-15 and abs(q - 0.5) < 1e-15 and p + q == 1.0
    assert gamma_ulps(1.0, 0.3, *gamma_pq(1.0, 0.3))[0] <= 0.5 and 1.4 < gamma_ulps(1.0, 0.3, -math.expm1(-0.3) + 2 * math.ulp(0.25), 0.7)[0] < 2.6
    assert gamma_pq(1e5, 1.0) == (0.0, 1.0) and gamma_pq(1000.0, 1000.0)[0] > 0.5
    for x in (2.0 ** -30, 0.1, 0.5, -0.55):
        for fn in ("sin", "cos"):
            assert g[fn](x) == _taylor_ref(fn, x), (fn, x)
    for x in (3.0, -10.0, 22.0):
        for fn in ("sin", "cos"):
            assert g[fn](x) == _taylor_ref(fn, x), (fn, x)
    # A decimal text rounds once: just above and below the midpoint 5·2^-1075.
    assert from_decimal("1.2351641146031164e-323") == 3 * 5e-324
    assert from_decimal("1.2351641146031163e-323") == 2 * 5e-324
    assert from_decimal("1.8e308") == inf and bits(from_decimal("-0.0")) == 1 << 63
    for bad in ("1_000.0", "1.0f64", "", "0x10", "1e"):
        try:
            from_decimal(bad)
        except ValueError:
            continue
        raise AssertionError(f"from_decimal accepted {bad!r}")


# ── the golden corpus's class-C rows ────────────────────────────────────────────────────────────────────────────────

# Golden function name → its model: one call of one primitive.
CR_FN = {**{f"f64::{n}": globals()[n] for n in ONE_ARG if n not in ("expm1", "log", "log1p", "erfc")},
         "f64::exp_m1": expm1, "f64::ln": log, "f64::ln_1p": log1p, "erfc": erfc, "f64::powf": pow, "f64::powi": powi}


def check(root):
    """Every class-C row of a single primitive, recomputed here. Rows of other functions are counted, not judged: their
    models are gen.py's. Returns the number of failures."""
    golden = pathlib.Path(root) / "tests" / "golden"
    if not golden.is_dir():
        raise SystemExit(f"mpfr_ref: no {golden} (write it first: scripts/oracle/gen.py --write .)")
    rows = bad = other = 0
    for path in sorted(golden.glob("*.tsv")):
        for n, line in enumerate(path.read_text(encoding="utf-8").split("\n"), 1):
            if not line or line.startswith("#"):
                continue
            fn, cls, ins, outs, _ = line.split("\t", 4)
            if cls != "C":
                continue
            if fn not in CR_FN:
                other += 1
                continue
            rows += 1
            args = [int(t[2:]) if t[0] == "i" else from_bits(int(t[2:], 16)) for t in ins.split(" ")]
            if not same(CR_FN[fn](*args), from_bits(int(outs[2:], 16))):
                bad += 1
                print(f"FAILED {path.name}:{n}: {fn}{tuple(args)}")
    print(f"mpfr_ref --check: {rows} single-primitive class C rows, {bad} failed; {other} others (MPFR {VERSION})")
    return bad


def main(argv):
    self_checks()
    if argv[1:2] == ["--check"]:
        return 1 if check(argv[2] if len(argv) > 2 else ".") else 0
    if argv[1:]:
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    print(f"mpfr_ref: self-checks pass (MPFR {VERSION})")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
