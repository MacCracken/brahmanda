"""The golden module `error`: BrahmandaError's Display text, the checks of error.rs, its four constructors, and a message's
placeholders (D8). Class A, bytes.

The Display forms are read from the spec's own `#[error("…")]` attributes, and the checks are the model's (model/num.py).
(falak 2.0.1's emit/error.py.)
"""
import math
import random
import re

import golden as G
import mpfr_ref as M
import rustsrc as R
from model import num as N

TEXTS = ["", "nfw_density", "halofit_nl: σ_G(R_nl) = 1 root", "tab\tand newline\n", "{} {i} {s} braces", "quote \" and \\ slash", "a" * 300]
VALUES = [-1.0, 0.0, -0.0, math.nan, math.inf, -math.inf, 1e-7, 1e300, -5e-324, 1.7976931348623157e308, 0.1 + 0.2, 1e21, 2.72548, 42.0]
CODES = {"InvalidGalaxy": 1, "InvalidStructure": 2, "ConvergenceFailed": 3, "Computation": 4, "NonFinite": 5}


def shapes():
    """{variant: its Display form}, from the spec."""
    variants = next(e for e in R.enums("error.rs") if e[0] == "BrahmandaError")[4]
    return {name: next(a for a in attrs if a.startswith("error("))[7:-2] for name, _, attrs in variants}


def display(forms, kind, fields):
    """Rust's `{}` of the variant: its attribute's text with each `{field}` replaced."""
    return re.sub(r"\{(\w+)\}", lambda m: fields[m[1]], forms[kind])


def formatted(text, args):
    """The text of src/error.cyr's placeholders, each taking the next argument: f64s, ints and strs."""
    rest = iter(args)
    how = {"{}": G.rust_display, "{i}": str, "{s}": str}
    return re.sub(r"\{\}|\{i\}|\{s\}", lambda m: how[m[0]](next(rest)), text)


def refusal(e):
    """The tokens of an error: its variant and its Display text, which the model's and the spec's forms must both give."""
    fields = {"0": e.message, "detail": e.message, "context": e.message, "iterations": str(e.iterations),
              "value": G.rust_display(e.value if e.value is not None else 0.0)}
    text = display(shapes(), e.kind, fields)
    assert text == e.display(), (text, e.display())
    return [G.err(e.kind), G.s(text)]


def outcome(fn, *args):
    """What a check answers: the tokens of its Ok, or its error's."""
    try:
        got = fn(*args)
    except N.BrahmandaError as e:
        return refusal(e)
    return [G.i(0)] if got is None else [G.f(got)]


def emit():
    m = G.Module("error")
    forms = shapes()
    assert list(forms) == list(CODES), forms
    for name in forms:
        for t in TEXTS:
            pairs = {"ConvergenceFailed": [(k, 0.0) for k in (0, 1, 100, 2 ** 32 - 1)], "NonFinite": [(0, x) for x in VALUES]}.get(name, [(0, 0.0)])
            for n, x in pairs:
                fields = {"0": t, "detail": t, "context": t, "iterations": str(n), "value": G.rust_display(x)}
                m.row("BrahmandaError::to_string", "A", [G.e("BrahmandaError", name), G.s(t), G.i(n), G.f(x)],
                      [G.s(display(forms, name, fields))])
    rng = random.Random(4102)
    values = VALUES + [M.from_bits(rng.getrandbits(64)) for _ in range(40)] + [M.from_bits(0xFFF8000000000001), 5e-324]
    for x in values:
        for c in ("nfw_density", "comoving_distance"):
            m.row("error::require_finite", "A", [G.f(x), G.s(c)], outcome(N.require_finite, x, c))
            m.row("error::ensure_finite", "A", [G.f(x), G.s(c)], outcome(N.ensure_finite, x, c))
    nonfinite = [x for x in values if not math.isfinite(x)]
    lists = [[], [1.0], [math.nan], [1.0, 2.0, math.inf], [-math.inf, 1.0], [1.0, math.nan, 2.0]]
    lists += [[rng.uniform(-1e7, 1e7) for _ in range(k)] + [x] for k in (1, 2, 5) for x in nonfinite]          # the last alone
    for v in lists:
        m.row("error::require_all_finite", "A", [G.s("sham_stellar_mass")] + [G.f(x) for x in v], outcome(N.require_all_finite, v, "sham_stellar_mass"))
    for _ in range(80):
        v = [rng.choice(values) if rng.random() < 0.3 else rng.uniform(-1e7, 1e7) for _ in range(rng.randrange(5))]
        v += [rng.choice(values) for _ in range(rng.randrange(3))]
        m.row("error::require_all_finite", "A", [G.s("sham_stellar_mass")] + [G.f(x) for x in v], outcome(N.require_all_finite, v, "sham_stellar_mass"))
    # the constructors of error.rs, which every module calls
    for t in TEXTS:
        m.row("error::invalid_structure", "A", [G.s(t)], refusal(N.invalid_structure(t)))
        m.row("error::invalid_galaxy", "A", [G.s(t)], refusal(N.invalid_galaxy(t)))
        m.row("error::computation", "A", [G.s(t), G.s("integral is not finite")], refusal(N.computation(t, "integral is not finite")))
        for n in (0, 100, 2 ** 63 - 1):
            m.row("error::not_converged", "A", [G.i(n), G.s(t)], refusal(N.not_converged(n, t)))
    # 1.0.1's two formats, and what is none
    for text, kinds in (("{s}: result is {}", "sf"), ("{s}: {s}", "ss"), ("{}{}", "ff"), ("{i}{s}", "is"), ("", ""), ("no placeholder", ""),
                        ("{", ""), ("}{", ""), ("{x} {i", ""), ("{{}}", "f"), ("{s}", "s"), ("{i}", "i"), ("a{}b", "f")):
        for _ in range(12 if kinds else 1):
            args = [rng.choice(values) if k == "f" else rng.choice((0, 7, -7, 2 ** 63 - 1, -2 ** 63)) if k == "i" else rng.choice(("ctx::fn", "", "ü{}"))
                    for k in kinds]
            m.row("format!", "A", [G.s(text)] + [{"f": G.f, "i": G.i, "s": G.s}[k](a) for k, a in zip(kinds, args)], [G.s(formatted(text, args))])
    return m
