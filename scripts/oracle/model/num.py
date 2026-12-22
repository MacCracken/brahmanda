"""The model's primitives: what Rust's f64 methods mean at the accuracy standard (ADR 005), and brahmanda's error values.

Three backends, chosen per process with `use`:
- "cr" (the default, the reference): every transcendental correctly rounded by MPFR, `powi` as x^n rounded once;
- "libm": 1.0.1 as it ran on x86_64 Linux: glibc's functions, and compiler-builtins' square-and-multiply for `powi`.
  Measured, never gated (class F);
- "count": "cr", counting the calls of each primitive in COUNTS (P6).

`max_` and `min_` follow Rust: they ignore a NaN operand, and of equal operands (±0 included) give the second. `div` gives the
infinity or NaN that Python's `/` raises for. (falak 2.0.1's model/num.py, re-pointed.)
"""
import collections
import ctypes
import math

import golden as G
import mpfr_ref as M

PI, LN_10, LN_2, E = math.pi, 2.302585092994046, 0.6931471805599453, math.e
INFINITY, NAN = math.inf, math.nan
COUNTS = collections.Counter()
NAMES = {"sin": "sin", "cos": "cos", "exp": "exp", "exp_m1": "expm1", "ln": "log", "ln_1p": "log1p", "log10": "log10",
         "cbrt": "cbrt", "powf": "pow"}
_impl = {}


def powidf2(x, n):
    """compiler-builtins' `__powidf2`, which is also LLVM's expansion of a constant exponent: square and multiply."""
    a, k, r = x, abs(n), 1.0
    while True:
        if k & 1:
            r *= a
        k >>= 1
        if not k:
            return div(1.0, r) if n < 0 else r
        a *= a


def use(backend):
    if backend == "libm":
        lib = ctypes.CDLL("libm.so.6")
        for name, c in NAMES.items():
            fn = getattr(lib, c)
            fn.argtypes, fn.restype = [ctypes.c_double] * (2 if name == "powf" else 1), ctypes.c_double
            _impl[name] = fn
        _impl["powi"] = powidf2
        return
    for name, c in NAMES.items():
        _impl[name] = getattr(M, c)
    _impl["powi"] = M.powi
    if backend == "count":
        for name, fn in list(_impl.items()):
            def counted(*args, name=name, fn=fn):
                COUNTS[name] += 1
                return fn(*args)
            _impl[name] = counted


use("cr")


def sin(x): return _impl["sin"](x)
def cos(x): return _impl["cos"](x)
def exp(x): return _impl["exp"](x)
def exp_m1(x): return _impl["exp_m1"](x)
def ln(x): return _impl["ln"](x)
def ln_1p(x): return _impl["ln_1p"](x)
def log10(x): return _impl["log10"](x)
def cbrt(x): return _impl["cbrt"](x)
def powf(x, y): return _impl["powf"](x, y)
def powi(x, n): return _impl["powi"](x, n)
def sin_cos(x): return sin(x), cos(x)


def sqrt(x):
    return NAN if x != x or x < 0.0 else math.sqrt(x)


def div(a, b):
    if b != 0.0:
        return a / b
    if a == 0.0 or a != a or b != b:
        return NAN
    return math.copysign(INFINITY, math.copysign(1.0, a) * math.copysign(1.0, b))


def abs_(x):
    return math.fabs(x)


def ceil(x):
    return x if not math.isfinite(x) or x == 0.0 else math.copysign(float(math.ceil(x)), x)


def max_(a, b):
    return b if a != a else a if b != b or a > b else b


def min_(a, b):
    return b if a != a else a if b != b or a < b else b


def is_finite(x):
    return math.isfinite(x)


# ── errors (error.rs) ───────────────────────────────────────────────────────────────────────────────────────────────

class BrahmandaError(Exception):
    """An Err value: its variant, its payload, and the text Display writes (thiserror's formats in error.rs)."""

    def __init__(self, kind, message, iterations=0, value=None):
        self.kind, self.message, self.iterations, self.value = kind, message, iterations, value
        super().__init__(self.display())

    def display(self):
        if self.kind == "InvalidGalaxy":
            return f"invalid galaxy parameter: {self.message}"
        if self.kind == "InvalidStructure":
            return f"invalid structure parameter: {self.message}"
        if self.kind == "ConvergenceFailed":
            return f"convergence failure after {self.iterations} iterations: {self.message}"
        if self.kind == "Computation":
            return f"computation error: {self.message}"
        return f"non-finite input in {self.message}: {shown(self.value)}"


def shown(x):
    """Rust's `{}` of an f64."""
    return G.rust_display(x)


def require_finite(value, context):
    if not math.isfinite(value):
        raise BrahmandaError("NonFinite", context, value=value)


def require_all_finite(values, context):
    for v in values:
        require_finite(v, context)


def ensure_finite(value, context):
    if math.isfinite(value):
        return value
    raise BrahmandaError("Computation", f"{context}: result is {shown(value)}")


def invalid_structure(reason):
    return BrahmandaError("InvalidStructure", reason)


def invalid_galaxy(reason):
    return BrahmandaError("InvalidGalaxy", reason)


def computation(context, detail):
    return BrahmandaError("Computation", f"{context}: {detail}")


def not_converged(iterations, detail):
    return BrahmandaError("ConvergenceFailed", detail, iterations)
