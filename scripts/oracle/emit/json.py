"""The golden module `json`: the text serde_json writes, and what it reads (D7, ADR 006). Class A, bytes and bits.

A document's row gives the value as the text 1.0.1 would write back, or `E:Deserialize`. Where serde_json reads something the port
refuses, the row holds the refusal and its note says so (ADR 003). The types here are an f64, and 1.0.1's records and unit enums:
each through its own codec once its module has landed (Cosmology and FilterFunction, M2), and until then through the one
tests/parity_json.cyr writes out from the parts of src/json.cyr. (falak 2.0.1's emit/json.py, for brahmanda's types.)
"""
import random

import golden as G
import mpfr_ref as M
from emit import jsonread as JR
from model import jsontext as J
from truth import cases as T

TYPES = ["Cosmology", "HaloProperties", "GalaxyProperties", "CosmologyParams", "FilterFunction", "HubbleType", "WebEnvironment", "HessianMorphology"]
# A type whose reader refuses most values drawn at random: valid ones as the truth gate draws them.
SAMPLED = {"Cosmology": lambda rng: list(T.record(T.primaries(rng)))}
F64_EDGES = [0.0, -0.0, 1.0, -1.0, 0.1, 0.674, 2.72548, 1e15, 1e16, 1.5e16, 123456789012345680.0, 1e-5, 1e-6, 9.999e-6, 5e-324, -5e-324,
             2.2250738585072014e-308, 1.7976931348623157e308, float("nan"), float("inf"), float("-inf"), 2.0 ** 53, 0.1 + 0.2, 1.9884098706980507e30]
NUMBERS = """0 -0 0.0 -0.0 1 -1 10 1.0 1.5 0.1 -2.5e3 1e5 1E5 1e+5 1E-05 1e00005 0e5 0.000e-400 1e-400 -1e-400 5e-324 2e-324 3e-324
1.7976931348623157e308 1.7976931348623158e308 1.7976931348623159e308 1e308 1e309 -1e309 1e400 1e2147483647 1e2147483648
1e-2147483649 1e99999999999 0e99999999999 9007199254740993 9007199254740992.99999999999999999999 9223372036854775807
9223372036854775808 -9223372036854775808 -9223372036854775809 18446744073709551615 18446744073709551616 18446744073709550593
123456789012345678901234567890 0.30000000000000004 0.1000000000000000055511151231257827021181583404541015625
2.2250738585072011e-308 2.2250738585072014e-308 4.9406564584124654e-324 2.4703282292062328e-324 2.4703282292062327e-324
8.5 8.50 00 01 -01 1. .5 1.e5 1e 1e+ 1.5e- + +1 - -- -a 0x10 1_000 1,5 1f 1.5.5 1e5.5 NaN Infinity -Infinity inf nan null
true false "1" [1] {} {"a":1} 1a 1} 1] 1, 1:2""".split()
BLANKS = [b"", b" ", b" 1 ", b"\t1\n", b"\r\n1\r\n", b"\x0b1", b"\x0c1", b"1\x00", b"\xef\xbb\xbf1", b"\xc2\xa01", b"1 2", b"- 1", b"1 .5",
          b"1\xff", b"nul", b"nulll", b"/**/1", b"1//"]
EXTRA = ['"x":1', '"x":1,"x":2', '"x":{"mass":3}', '"x":{"a":1,"a":2}', '"x":[1,[2,{"b":null}],"c",true,false]', '"x":1e400', '"x":-1e999999999999',
         '"x":"\\ud800"', '"x":["\\udc00\\ud800"]', '"x":{"\\ud800":1}', '"\\ud800":1', '"x":"\\u00"', '"x":"a\tb"', '"x":01', '"x":[1,]', '"x":',
         '"x"', 'x:1', '"":0', '"M_vir_msun":9', '"m_vir_msun ":9', '"m_vir_msu\\u006e":9', '"m_vir_msun\\u0000":9', '"x":tru', '"x":nan',
         f'"x":{"[" * 126}{"]" * 126}', f'"x":{"[" * 127}{"]" * 127}', f'"x":{"[" * 128}{"]" * 128}', f'"x":{"[" * 300}1{"]" * 300}',
         f'"x":{"[" * 128}{"]" * 127}']


def halo_docs():
    """Documents of every form serde_derive's visitor tells apart, on HaloProperties."""
    parts = ['"m_vir_msun":1e12', '"r_vir_kpc":206.5', '"r_s_kpc":20.65', '"concentration":10.0']
    doc = lambda p: ("{" + ",".join(p) + "}").encode()             # noqa: E731
    arr = lambda r: ("[" + ",".join(r) + "]").encode()             # noqa: E731
    row = [p.split(":", 1)[1] for p in parts]
    out = [doc(parts), doc(parts[::-1]), (" { " + " , ".join(p.replace(":", " : ", 1) for p in parts) + " } ").encode(), arr(row)]
    out += [doc(parts[:k] + parts[k + 1:]) for k in range(4)] + [arr(row[:n]) for n in range(4)] + [arr(row + ["null"]), arr(row + ["1"])]
    out += [x for e in EXTRA for x in (doc(parts + [e]), doc([e] + parts))] + [doc(parts + [p]) for p in parts]
    out += [arr(row)[:-1] + b",]", arr(row)[:-1], doc(parts)[:-1], doc(parts)[:-1] + b",}", doc(parts) + b"1", b"{}", b"[]", b"null", b"1",
            b'"G"', b"", b"{", b"[", b"{,}", doc([p.replace(":", "=", 1) for p in parts]), doc(parts).replace(b",", b";", 1),
            doc(parts).replace(b'"m_vir_msun"', b"m_vir_msun"), b"[" + doc(parts) + b"]"]
    return out


def type_docs(ty, rng):
    """Documents of a type: values written, then for a struct each field missing, twice and of a wrong kind, and the array form."""
    if ty in J.ENUMS:
        names = J.ENUMS[ty]
        docs = [f'"{v}"' for v in names] + [f'{{"{v}":null}}' for v in names]
        docs += [f'"{names[0].lower()}"', f'"{names[-1]}x"', '""', "0", "null", f'["{names[0]}"]', f'{{"{names[0]}":0}}', "{}",
                 f' {{ "{names[1]}" : null }} ', f'{{"{names[0]}":null,"{names[1]}":null}}', f'{{"{names[0]}":null,"{names[0]}":null}}',
                 '{"Pluto":null}', f'"{names[0]}\\u0000"', f'"{names[0]}\\u0000{names[1]}"', f'{{"{names[0]}\\u0000":null}}',
                 f'"{names[0][:-1]}\\u{ord(names[0][-1]):04x}"']
        return [d.encode() for d in docs], mutations([d.encode() for d in docs[:len(names)]], rng, 30)
    number = lambda: M.from_bits(rng.getrandbits(64)) if rng.random() < 0.2 else M.pow(10.0, rng.uniform(-12, 12))       # noqa: E731
    docs, rows = [], []
    for _ in range(8):
        value = SAMPLED[ty](rng) if ty in SAMPLED else J.sample(ty, rng, number)
        rows.append([J.text(t, x)[0] for (_, t, _), x in zip(J.STRUCTS[ty], value)])
        docs.append(J.text(ty, value)[0])
    parts = [f'"{n}":{x}' for (n, _, _), x in zip(J.STRUCTS[ty], rows[0])]
    obj, arr = lambda p: "{" + ",".join(p) + "}", lambda p: "[" + ",".join(p) + "]"     # noqa: E731
    docs += [obj(parts[::-1]), obj(parts + ['"unknown":[1,{"a":null}]']), arr(rows[1] + ["0"])] + [arr(rows[1][:n]) for n in range(len(parts) + 1)]
    for k, (n, t, _) in enumerate(J.STRUCTS[ty]):
        swap = lambda x: obj(parts[:k] + [f'"{n}":{x}'] + parts[k + 1:])     # noqa: E731
        docs += [obj(parts[:k] + parts[k + 1:]), obj(parts + [parts[k]]), *map(swap, ("null", "true", "0", "-1", "1.5", '"1"', "{}", "[]", '"Spiral"'))]
    docs = [d.encode() for d in docs]
    return docs, mutations(docs[:8], rng, 60)


def mutations(docs, rng, n):
    """`n` documents, each one of `docs` with one to three bytes changed, dropped, doubled or inserted."""
    out = []
    for _ in range(n):
        d = bytearray(rng.choice(docs))
        for _ in range(rng.choice((1, 1, 1, 2, 3))):
            at = rng.randrange(len(d))
            what = rng.randrange(4)
            if what == 0:
                d[at] = rng.choice(b'{}[]:,"\\ntrue0123456789.eE+-_aM \t\x1f\xc3')
            elif what == 1 and len(d) > 1:
                del d[at]
            elif what == 2:
                d.insert(at, d[at])
            else:
                d.insert(at, rng.choice(b'{}[]:,"\\0123456789.eE+- \n'))
        out.append(bytes(d))
    return out


def random_number(rng):
    """A number's text: any digits, point and exponent, with the short forms of doubles among them."""
    if rng.random() < 0.3:
        return G.serde_text(M.from_bits(rng.getrandbits(64)))
    t = rng.choice(("", "-")) + str(rng.getrandbits(rng.choice((4, 20, 53, 54, 63, 64, 65, 120))))
    if rng.random() < 0.6:
        t += "." + "".join(rng.choice("0123456789") for _ in range(rng.choice((1, 3, 17, 40))))
    if rng.random() < 0.5:
        t += rng.choice("eE") + rng.choice(("", "+", "-")) + str(rng.choice((0, 1, 5, 22, 23, 290, 308, 320)))
    return t


def read_row(m, ty, doc):
    """One document of type `ty`, as the port answers it."""
    fn = f"serde_json::from_str<{ty}>"
    try:
        v, mapped = JR.read(ty, doc)
    except JR.Refused:
        m.row(fn, "A", [G.s(doc)], [G.err("Deserialize")])
        return
    if mapped:
        m.row(fn, "A", [G.s(doc)], [G.err("Deserialize")], "1.x reads it: " + ", ".join(sorted(mapped)))
        return
    m.row(fn, "A", [G.s(doc)], [G.f(v) if ty == "f64" else G.s(J.text(ty, v)[0])])


def emit():
    JR.self_checks()
    m = G.Module("json")
    rng = random.Random(4104)
    for x in F64_EDGES + [M.from_bits(rng.getrandbits(64)) for _ in range(300)]:
        m.row("serde_json::to_string<f64>", "A", [G.f(x)], [G.s(G.serde_text(x))])
    for doc in [t.encode() for t in NUMBERS] + BLANKS + [random_number(rng).encode() for _ in range(600)]:
        read_row(m, "f64", doc)
    docs = halo_docs()
    for doc in docs + mutations(docs[:4], rng, 400):
        read_row(m, "HaloProperties", doc)
    for ty in TYPES:
        for doc in sum(type_docs(ty, random.Random(ty)), []):
            read_row(m, ty, doc)
    return m
