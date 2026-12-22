"""How 1.0.1 reads JSON: serde_json 1.0.157's `from_str` into the serde types, by their recorded Rust declarations (ADR 006).

Transcribed from serde_json's src/de.rs and src/read.rs and serde_derive 1.0.230's visitors, the versions ADR 006 records. Values
are jsontext.py's: `text(ty, read(ty, doc)[0])` is the document 1.0.1 would write back. `Cosmology` is read as its
`#[serde(try_from = "CosmologyParams")]` says: the ten fields, then `Cosmology::new`, whose refusal is serde's error, and whose
record is what is written back. The one difference is meant (ADR 003): a float is the correctly rounded value of its text, where
serde_json, built without `float_roundtrip`, can be off in the last place. (falak 2.0.1's emit/jsonread.py, for brahmanda's
types: f64s, records and unit enums.)
"""
import math
import re

import mpfr_ref as M
from model import cosmology as MC
from model import jsontext as J
from model.num import BrahmandaError

assert not any(attr for fields in J.STRUCTS.values() for _, _, attr in fields), "a serde attribute this reader has not"
DEPTH = 128             # the open containers the port's parser allows (bayan's limit)
ESCAPES = {'"': '"', "\\": "\\", "/": "/", "b": "\b", "f": "\f", "n": "\n", "r": "\r", "t": "\t"}


class Refused(Exception):
    """serde_json returns an error."""


class Reader:
    """`mapped` collects what serde_json passes over, in a member it ignores, and the port refuses (ADR 003)."""

    def __init__(self, doc):
        self.s, self.i, self.depth, self.mapped = doc, 0, 0, set()

    def peek(self):
        return self.s[self.i] if self.i < len(self.s) else ""

    def next(self):
        c = self.peek()
        self.i += 1
        return c

    def blank(self):
        """parse_whitespace: skips blanks and peeks."""
        while self.peek() and self.peek() in " \n\t\r":
            self.i += 1
        return self.peek()

    def expect(self, c):
        if self.next() != c:
            raise Refused(f"expected {c!r} at {self.i - 1}")

    def word(self, w):
        for c in w:
            self.expect(c)

    # ── scalars ─────────────────────────────────────────────────────────────────────────────────────────────────────

    def number(self):
        """(kind, value, text): parse_integer and what follows it; kind is U64, I64 or F64."""
        start = self.i
        if self.peek() == "-":
            self.i += 1
        m = re.compile(r"(?:0|[1-9][0-9]*)(\.[0-9]+)?([eE][+-]?[0-9]+)?", re.ASCII).match(self.s, self.i)
        if not m or (m[0] == "0" and self.s[m.end():m.end() + 1].isascii() and self.s[m.end():m.end() + 1].isdigit()):
            raise Refused(f"invalid number at {start}")
        self.i = m.end()
        if self.peek() in (".", "e", "E") and not m[2]:
            raise Refused(f"invalid number at {start}")
        t = self.s[start:self.i]
        if not m[1] and not m[2]:
            n = int(t)
            if t[0] != "-" and n < 2 ** 64:
                return "U64", n, t
            if t[0] == "-" and -2 ** 63 <= n < 0:
                return "I64", n, t
        return "F64", None, t

    def f64(self):
        if self.blank() not in tuple("-0123456789"):
            raise Refused("not a number")
        kind, n, t = self.number()
        x = M.from_decimal(t)
        if math.isinf(x):
            raise Refused("number out of range")
        return x

    def hex4(self):
        h = self.s[self.i:self.i + 4]
        if not re.fullmatch(r"[0-9a-fA-F]{4}", h, re.ASCII):
            raise Refused("invalid escape")
        self.i += 4
        return int(h, 16)

    def string(self, read=True):
        """parse_str, or with `read` off ignore_str, which takes any four hex digits."""
        self.expect('"')
        out = []
        while True:
            c = self.next()
            if c == '"':
                return "".join(out)
            if c == "" or c < " ":
                raise Refused("end of text or a control character in a string")
            if c != "\\":
                out.append(c)
                continue
            c = self.next()
            if c != "u":
                if c not in ESCAPES:
                    raise Refused("invalid escape")
                out.append(ESCAPES[c])
                continue
            n = self.hex4()
            if 0xD800 <= n <= 0xDBFF and self.s[self.i:self.i + 2] == "\\u":
                back = self.i
                self.i += 2
                low = self.hex4()
                if 0xDC00 <= low <= 0xDFFF:
                    out.append(chr(0x10000 + (n - 0xD800 << 10) + low - 0xDC00))
                    continue
                self.i = back
            if 0xD800 <= n <= 0xDFFF:
                if read:
                    raise Refused("lone surrogate")
                self.mapped.add("a lone surrogate escape")
                continue
            out.append(chr(n))

    def ignore(self):
        """ignore_value: any JSON value, its strings unread and its nesting unlimited."""
        c = self.blank()
        if c == '"':
            self.string(read=False)
        elif c in ("n", "t", "f"):
            self.word({"n": "null", "t": "true", "f": "false"}[c])
        elif c and c in "-0123456789":
            self.number()
        elif c in ("[", "{"):
            self.open(c)
            first = True
            while self.more("]" if c == "[" else "}", first):
                first = False
                if c == "{":
                    if self.blank() != '"':
                        raise Refused("a key must be a string")
                    self.string(read=False)
                    self.colon()
                self.ignore()
            self.depth -= 1
        else:
            raise Refused("expected a value")

    # ── containers ──────────────────────────────────────────────────────────────────────────────────────────────────

    def open(self, c):
        self.expect(c)
        self.depth += 1
        if self.depth > DEPTH:
            self.mapped.add(f"nesting past {DEPTH} levels")

    def colon(self):
        self.blank()
        self.expect(":")

    def more(self, close, first):
        """Whether another element or key follows; consumes the comma, or the closing bracket."""
        c = self.blank()
        if c == close:
            self.i += 1
            return False
        if not first:
            self.expect(",")
            if self.blank() == close:
                raise Refused("trailing comma")
        return True

    def struct(self, ty):
        """serde_derive's visitor: an object by name, or an array by position."""
        fields = J.STRUCTS[ty]
        c = self.blank()
        if c not in ("{", "["):
            raise Refused("neither an object nor an array")
        self.open(c)
        got, first = {}, True
        while self.more("}" if c == "{" else "]", first):
            first = False
            if c == "[":
                if len(got) == len(fields):
                    raise Refused("too many elements")
                name, t, _ = fields[len(got)]
                got[name] = self.read(t)
                continue
            if self.blank() != '"':
                raise Refused("a key must be a string")
            name = self.string()
            if name in got:
                raise Refused(f"duplicate field {name}")
            self.colon()
            t = {f[0]: f[1] for f in fields}.get(name)
            if t is None:
                self.ignore()
            else:
                got[name] = self.read(t)
        self.depth -= 1
        for name, _, _ in fields:
            if name not in got:
                raise Refused(f"missing field {name}")
        return [got[name] for name, _, _ in fields]

    def enum(self, ty):
        c = self.blank()
        if c == '"':
            name = self.string()
        elif c == "{":
            self.open("{")
            if self.blank() != '"':
                raise Refused("a key must be a string")
            name = self.string()
            self.colon()
            self.blank()
            self.word("null")
            self.blank()
            self.expect("}")
            self.depth -= 1
        else:
            raise Refused("not an enum")
        if name not in J.ENUMS[ty]:
            raise Refused("unknown variant")
        return name

    def read(self, ty):
        if ty == "f64":
            return self.f64()
        if ty == "Cosmology":                                   # try_from = "CosmologyParams"
            v = self.struct("CosmologyParams")
            try:
                return list(MC.new(*v))
            except BrahmandaError as e:
                raise Refused(str(e)) from None
        if ty in J.STRUCTS:
            return self.struct(ty)
        if ty in J.ENUMS:
            return self.enum(ty)
        raise ValueError(f"no reader for {ty}")


def read(ty, doc):
    """(value, what the port refuses in it): the bytes `doc` as a Rust `ty`. Raises Refused as serde_json returns an error."""
    try:
        r = Reader(doc.decode())
    except UnicodeDecodeError:
        raise Refused("not UTF-8: no &str") from None
    v = r.read(ty)
    if r.blank():
        raise Refused("trailing characters")
    return v, r.mapped


def self_checks():
    for ty, doc, want in (("f64", b" -0 ", "-0.0"), ("f64", b"1E5", "100000.0"), ("FilterFunction", b'{"SharpK":null}', '"SharpK"'),
                          ("HaloProperties", b"[1,2,3,4]", '{"m_vir_msun":1.0,"r_vir_kpc":2.0,"r_s_kpc":3.0,"concentration":4.0}'),
                          ("HaloProperties", b'{"concentration":4,"r_s_kpc":3,"x":[{}],"r_vir_kpc":2,"m_vir_msun":1}',
                           '{"m_vir_msun":1.0,"r_vir_kpc":2.0,"r_s_kpc":3.0,"concentration":4.0}'),
                          ("GalaxyProperties", b'["Spiral",1,2,3,4]', '{"hubble_type":"Spiral","stellar_mass_msun":1.0,"effective_radius_kpc":2.0,'
                           '"sersic_index":3.0,"velocity_dispersion_km_s":4.0}')):
        v, _ = read(ty, doc)
        assert J.text(ty, v)[0] == want, (ty, doc, v)
    for ty, doc in (("f64", b"01"), ("f64", b"1."), ("f64", b"1e400"), ("f64", b"null"), ("HubbleType", b'{"Spiral":1}'), ("HubbleType", b'"spiral"'),
                    ("HaloProperties", b"{}"), ("HaloProperties", b"[1,2,3]"), ("HaloProperties", b"[1,2,3,4,5]"), ("HaloProperties", b'[1,2,3,"4"]'),
                    ("HaloProperties", b'{"m_vir_msun":1,"m_vir_msun":1,"r_vir_kpc":2,"r_s_kpc":3,"concentration":4}'), ("f64", b"1 2"), ("f64", b""),
                    ("Cosmology", b'{"h":0.7,"omega_m":-1,"omega_b":0,"omega_k":0,"omega_r":0,"n_s":1,"sigma_8":0.8,"w0":-1,"wa":0,"t_cmb":2.7}')):
        try:
            got = read(ty, doc)
        except Refused:
            continue
        raise AssertionError((ty, doc, got))
