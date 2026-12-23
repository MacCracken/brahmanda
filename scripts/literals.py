"""Every float literal in src/ has the binary64 value of a literal in its Rust counterpart (port plan §2 row 2).

    python3 -I -B scripts/literals.py --check .       # every src/*.cyr against the spec's facts
    python3 -I -B scripts/literals.py --complete .    # the gate: also, every literal of a named spec file is in src/, or in REPLACED
    python3 -I -B scripts/literals.py --self-test     # the checker catches each kind of slip it is for

Cyrius has no exponent form, so the spec's 55 exponent literals are rewritten positionally, where a dropped or an extra zero
is easy to miss and still compiles. A hand-written module names its spec files in a header line:

    # spec: halo.rs, cosmology.rs

Each of its float literals must then round to the same binary64 as a literal of those files: of the Rust fn it ports, when
the Cyrius fn's name ends with that fn's name (`brahmanda_halo_nfw_density` ports `nfw_density`), and otherwise of any fn or const in
the files. A literal the port needs and the spec does not spell, as in a formula ADR 003 repairs, carries `# lit: <reason>`
on its line. A module with no Rust text says so instead, `# own: <reason>`, and each of its literals must be exact: the
decimal is the binary64, with nothing rounded; or carry its reason in the same way. Files gen.py and vendor_pramana.py write are their own to check. The spec comes from
the record (spec_facts.txt). The checker is falak 2.0.1's scripts/literals.py (tara's before it).
"""
import re
import sys
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path[:0] = [str(HERE), str(HERE / "oracle")]

import gen  # noqa: E402
import mpfr_ref as M  # noqa: E402
import rustsrc as R  # noqa: E402
import vendor_pramana  # noqa: E402

# The spec's literals that no hand-written file has, by its file and fn: which ("*": all that are missing), and what is there instead.
# An entry that no missing literal needs is an error too.
REPLACED = {
    ("cosmic_web.rs", "classify_hessian_morphology"): ("1e-30", "ADR 003 row 60: the ratios alone, so no absolute cut"),
    ("cosmic_web.rs", "filamentarity"): ("1e-30", "ADR 003 row 60: the same"),
    ("cosmic_web.rs", "erfc"): ("*", "ADR 005: pramana's correctly rounded erfc"),
    ("cosmology.rs", "FilterFunction::window"): ("*", "ADR 003 row 24: the series to x^26, generated"),
    ("cosmology.rs", "Cosmology::planck2018"): ("*", "ADR 003 rows 19 to 21: the preset is generated from its source"),
    ("cosmology.rs", "Cosmology::wmap9"): ("*", "ADR 003 rows 17, 19 and 21: the preset is generated from its source"),
    ("halo.rs", "sham_stellar_mass"): ("16.0", "generated: _BRAHMANDA_LOG_M_HALO_MAX"),
    ("morphology.rs", "sersic_b"): ("*", "ADR 003 row 39: b_n's polynomials, generated"),
    ("morphology.rs", "sersic_b_exact"): ("*", "ADR 003 row 40: the same polynomials"),
    ("morphology.rs", "ln_gamma_1_to_3"): ("*", "ADR 003 row 40: b_n needs no ln Γ"),
    ("power_spectrum.rs", "growth_w_unnorm"): ("70.0", "ADR 003 rows 28 and 53: the denominator rearranged"),
    ("power_spectrum.rs", "growth_factor"): ("70.0", "ADR 003 row 28: the denominator rearranged"),
    ("power_spectrum.rs", "tophat_window_deriv"): ("*", "ADR 003 row 24: the series to x^26, generated"),
    ("power_spectrum.rs", "growth_rate"): ("1e-4", "ADR 003 row 25: the fit differentiated, so no step"),
    ("power_spectrum.rs", "GaussianMoments::moments"): ("700.0", "ADR 003 row 41: the whole moments, so no cut"),
}

_FLOAT = re.compile(r"(?<![\w.])\d[\d_]*\.\d[\d_]*(?![\w.])")
_STRING = re.compile(r'"(?:[^"\\]|\\.)*"')


def cyr_literals(text):
    """[(line number, fn name or "", literal text, the line's comment)] of a Cyrius file's float literals."""
    out, fn = [], ""
    for n, line in enumerate(text.splitlines(), 1):
        code = _STRING.sub('""', line)
        code, _, comment = code.partition("#")
        m = re.match(r"\s*(?:public |private |pub )?(?:const )?fn (\w+)", code)
        if m:
            fn = m.group(1)
        out += [(n, fn, t, comment.strip()) for t in _FLOAT.findall(code)]
        if line.startswith("}"):
            fn = ""
    return out


def value(text):
    return M.bits(M.from_decimal(text.replace("_", "").lstrip("-")))


def spec_literals(files):
    """({fn's last name: the set of its literals' bits}, the bits of every literal and const of the files)."""
    by_fn, every = {}, set()
    for f in files:
        for owner, texts in R.float_literals(f).items():
            by_fn.setdefault(owner.split("::")[-1], set()).update(map(value, texts))
            every.update(map(value, texts))
        for *_, texts in R.consts(f):
            every.update(map(value, texts or []))
    return by_fn, every


def ported_fn(cyr_fn, names):
    """The Rust fn a Cyrius fn is named after: the longest one its name ends with, after an underscore."""
    hits = [r for r in names if cyr_fn.endswith("_" + r)]
    return max(hits, key=len) if hits else None


def check_module(name, text, spec=None):
    """The problems of one hand-written file, and the literal bits it uses. `spec` stands in for the record in tests."""
    problems = []
    lits = cyr_literals(text)
    used = {value(t) for _, _, t, _ in lits}
    if re.search(r"^# own: \S", text, re.M):
        for n, _, t, comment in lits:
            if re.match(r"lit: \S", comment):
                continue
            if Fraction(t.replace("_", "")) != Fraction(M.from_decimal(t.replace("_", ""))):
                problems.append(f"{name}:{n}: {t} is not a binary64 exactly, in a file of its own literals")
        return problems, used
    m = re.search(r"^# spec: (.+)$", text, re.M)
    files = [f.strip() for f in m.group(1).split(",")] if m else []
    if spec is None and any(f not in R.FILES for f in files):
        return [f"{name}: `# spec:` names a file the spec has not: {files}"], set()
    by_fn, every = spec or spec_literals(files)
    for n, fn, t, comment in lits:
        if re.match(r"lit: \S", comment):
            continue
        if not files:
            problems.append(f"{name}:{n}: {t}, and the file has no `# spec:` or `# own:` line")
            continue
        port = ported_fn(fn, by_fn)
        if value(t) in (by_fn[port] if port else every):
            continue
        where = f"fn {port}" if port else ", ".join(files)
        near = [x for x in every if M.from_bits(x) and abs(M.from_decimal(t) / M.from_bits(x)) in (10.0, 0.1, 100.0, 0.01)]
        hint = f" ({M.from_bits(near[0])!r} is: a power of ten off)" if near else ""
        problems.append(f"{name}:{n}: {t} is no literal of the spec's {where}{hint}")
    return problems, used


def missing(spec, used, replaced):
    """What a named spec file's fns have that no ported file does, `spec` being {file: {fn: its literals}} and `used` {file: bits}:
    ([problem], how many literals `replaced` answers for)."""
    problems, answered, needed = [], 0, set()
    for f in sorted(used):
        for owner, texts in spec[f].items():
            which, _ = replaced.get((f, owner), ("", ""))
            for t in (t for t in texts if value(t) not in used[f]):
                if which in ("*", t):
                    answered += 1
                    needed.add((f, owner))
                else:
                    problems.append(f"{f}: fn {owner}'s literal {t} appears in no ported file")
    return problems + [f"REPLACED names {f}: {fn}, which lacks nothing" for f, fn in sorted(replaced.keys() - needed)], answered


def self_test():
    spec = ({"nfw_density": {value("6.67430e-11"), value("0.5")}, "bias": {value("1.2e-3")}},
            {value("6.67430e-11"), value("0.5"), value("1.2e-3"), value("7.25")})
    head = "# spec: halo.rs\n"
    cases = [  # (text, problems wanted)
        (head + "fn brahmanda_nfw_density(x: f64): f64 {\n    return 0.0000000000667430 * x;\n}\n", 0),
        (head + "fn brahmanda_nfw_density(x: f64): f64 {\n    return 0.000000000667430 * x;\n}\n", 1),     # a zero dropped
        (head + "fn brahmanda_nfw_density(x: f64): f64 {\n    return 0.0000000000667431 * x;\n}\n", 1),    # a digit changed
        (head + "fn brahmanda_nfw_density(x: f64): f64 {\n    return 0.0012 * x;\n}\n", 1),                # another fn's literal
        (head + "fn brahmanda_bias(x: f64): f64 {\n    return 0.0012 * x;\n}\n", 0),
        (head + "fn _brahmanda_other(x: f64): f64 {\n    return 7.25 * x;\n}\n", 0),                    # a const of the file
        (head + "fn brahmanda_bias(x: f64): f64 {\n    return 3.5 * x;   # lit: the port's own\n}\n", 0),
        (head + "fn brahmanda_bias(x: f64): f64 {\n    return 3.5 * x;   # lit:\n}\n", 1),            # no reason given
        (head + 'fn brahmanda_bias(): i64 {\n    return f("9.75");   # 9.75\n}\n', 0),                # strings and comments
        ("fn brahmanda_bias(x: f64): f64 {\n    return 0.0012 * x;\n}\n", 1),                         # neither header
        ("# own: a kernel\nfn k(x: f64): f64 {\n    return 2.001953125 * x;\n}\n", 0),
        ("# own: a kernel\nfn k(x: f64): f64 {\n    return 2.002 * x;\n}\n", 1),                     # rounded
        ("# own: a kernel\nfn k(x: f64): f64 {\n    return 2.002 * x;    # lit: said so\n}\n", 0),
        ("# own:\nfn k(x: f64): f64 {\n    return 0.5 * x;\n}\n", 1)]                                # no reason given
    for k, (text, want) in enumerate(cases):
        got, _ = check_module("case", text, spec)
        if len(got) != want:
            raise SystemExit(f"literals --self-test: case {k} gave {got}, wanted {want} problems")
    text, used = {"a.rs": {"f": ["0.5", "70.0"], "g": ["3.25", "1.5"]}}, {"a.rs": {value("0.5"), value("1.5")}}
    whole = [({}, 2, 0), ({("a.rs", "f"): ("70.0", "r"), ("a.rs", "g"): ("*", "r")}, 0, 2),
             ({("a.rs", "f"): ("71.0", "r"), ("a.rs", "g"): ("*", "r")}, 2, 1),                      # another literal's reason
             ({("a.rs", "f"): ("*", "r"), ("a.rs", "g"): ("*", "r"), ("a.rs", "h"): ("*", "r")}, 1, 2)]       # a stale one
    for table, want, answers in whole:
        got = missing(text, used, table)
        if (len(got[0]), got[1]) != (want, answers):
            raise SystemExit(f"literals --self-test: missing() with {table} gave {got}, wanted {want} problems and {answers} answered")
    print(f"literals --self-test: {len(cases) + len(whole)} cases pass")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if len(argv) != 3 or argv[1] not in ("--check", "--complete"):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    root = Path(argv[2])
    problems, used, count, hand = [], {}, 0, 0
    for path in sorted((root / "src").rglob("*.cyr")):
        rel, text = str(path.relative_to(root)), path.read_text(encoding="utf-8")
        lits = cyr_literals(text)
        count += len(lits)
        if rel in gen.COMMITTED or rel in vendor_pramana.WRITTEN or not lits:
            continue
        hand += 1
        found, bits = check_module(rel, text)
        problems += found
        m = re.search(r"^# spec: (.+)$", text, re.M)
        for f in (x.strip() for x in m.group(1).split(",")) if m else ():
            used.setdefault(f, set()).update(bits)
    note = ""
    if argv[1] == "--complete":
        found, answered = missing({f: R.float_literals(f) for f in used}, used, REPLACED)
        problems += found
        note = f", {answered} of the spec's replaced"
    for p in problems:
        print("  " + p)
    print(f"literals {argv[1]}: {count} float literals in src/ ({hand} hand-written files with any){note}, {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
