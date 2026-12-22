"""serde_json's text of 1.0.1's serde types, from their recorded Rust declarations (D7, ADR 006).

The types are the three records and four unit enums that derive Serialize, and CosmologyParams, the ten fields `Cosmology` is read
through (`#[serde(try_from = "CosmologyParams")]`). A field marked `serde(skip)` (the A_s cache) is neither written nor read.

A value is built from Python data by Rust type text: an f64 as a float, a unit enum as a str, a struct as a list of its fields in
order. `text` gives the document and its tape: one letter a leaf in document order, which says how the port's codec must print it
back (f: f64, s: string, n: null, which is how serde_json writes a NaN or an infinity). (falak 2.0.1's model/jsontext.py, for
brahmanda's types.)
"""
import golden as G
import rustsrc as R


def _serde(derives):
    return any(d.split("::")[-1] in ("Serialize", "Deserialize") for d in derives)


STRUCTS = {s[0]: [(f[0], f[2], f[3]) for f in s[4] if f[3] != "serde(skip)"] for f in R.FILES for s in R.structs(f) if _serde(s[2])}
ENUMS = {e[0]: [v[0] for v in e[4]] for f in R.FILES for e in R.enums(f) if _serde(e[2])}
TYPES = [*STRUCTS, *ENUMS]
READ_AS = {"Cosmology": "CosmologyParams"}          # what a type's reader takes, where it is not the type itself

_ESCAPES = {'"': '\\"', "\\": "\\\\", "\b": "\\b", "\f": "\\f", "\n": "\\n", "\r": "\\r", "\t": "\\t"}


def string(s):
    """serde_json's string: the two-letter escapes, `\\u00xx` for other controls, everything else as it is."""
    return '"' + "".join(_ESCAPES.get(c) or (f"\\u{ord(c):04x}" if c < " " else c) for c in s) + '"'


def text(ty, v):
    """(document, tape) of value `v` of Rust type `ty`."""
    if ty == "f64":
        t = G.serde_text(v)
        return t, "n" if t == "null" else "f"
    if ty in STRUCTS:
        parts = [(name, text(t, x)) for (name, t, _), x in zip(STRUCTS[ty], v, strict=True)]
        return "{" + ",".join(f"{string(n)}:{d}" for n, (d, _) in parts) + "}", "".join(t for _, (_, t) in parts)
    if ty in ENUMS:
        if v not in ENUMS[ty]:
            raise ValueError(f"{ty} has no variant {v}")
        return string(v), "s"
    raise ValueError(f"no serde form for {ty}")


def sample(ty, rng, f64):
    """A value of type `ty`: floats from `f64()`, the rest from `rng`."""
    if ty == "f64":
        return f64()
    if ty in STRUCTS:
        return [sample(t, rng, f64) for _, t, _ in STRUCTS[ty]]
    if ty in ENUMS:
        return rng.choice(ENUMS[ty])
    raise ValueError(f"no serde form for {ty}")
