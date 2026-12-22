"""Surface parity (port plan §6): every public item of brahmanda 1.0.1 has its Cyrius name, or an ADR 003 row.

    python3 -I -B scripts/surface_parity.py .             # the gate: every landed milestone's items
    python3 -I -B scripts/surface_parity.py . --complete  # M7: a milestone that has not landed fails too
    python3 -I -B scripts/surface_parity.py --list        # every item and the name it gets
    python3 -I -B scripts/surface_parity.py --self-test

The spec is read from its recorded facts, so this runs without rust-old/. D5's names:

- `pub fn f`                              -> `fn brahmanda_f(`, power_spectrum.rs's too (D18 keeps the names)
- `impl T { pub fn m }`                   -> `fn brahmanda_<t>_m(`
- `pub struct T`                          -> `struct BrahmandaT `
- `pub enum T`                            -> `enum BrahmandaT `, its members `BRAHMANDA_<T>_<VARIANT>`, integers compared with `==`
- `BrahmandaError`                        -> `BRAHMANDA_ERR_<VARIANT>` codes, `struct BrahmandaError` and its display (D8)
- `PartialEq` on a record                 -> `fn brahmanda_<t>_eq(` (D16)
- `Clone` on Cosmology                    -> `fn brahmanda_cosmology_clone(`, a fresh A_s cache (D11)
- `Display`                               -> `fn brahmanda_<t>_display(` (D16)
- `Serialize` / `Deserialize`             -> `fn brahmanda_<t>_to_json(` / `fn brahmanda_<t>_from_json(` (D7)
- `pub const X`                           -> `BRAHMANDA_X`
- an `#[instrument]` span                 -> `_brahmanda_span(SK_TRACE, "brahmanda::halo::sham_stellar_mass");` (D14), with 1.0.1's
                                             module path, and on the next line the `defer` that closes it
- a tracing event                         -> the same level, target and message: `SK_WARN, "brahmanda::error", "…"`

RENAMED gives the names these rules do not, and NOT_CARRIED the items an ADR row drops; an entry that matches nothing is an error.
Milestones and the landed ones are scripts/oracle/milestones.py's. (falak 2.0.1's script, for brahmanda's surface.)
"""
import re
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE / "oracle"))

import milestones as MS  # noqa: E402
import rustsrc as R  # noqa: E402

RENAMED = {"fn logging.rs::init": "fn brahmanda_log_init(", "fn logging.rs::init_with_level": "fn brahmanda_log_init_with_level(",
           "FilterFunction::window": "fn brahmanda_filter_window("}                               # ADR 003 row 5
NOT_CARRIED = {"impl core::fmt::Debug for Cosmology": "ADR 003 row 11: Debug is not carried",
               "impl TryFrom<CosmologyParams> for Cosmology": "ADR 006: brahmanda_cosmology_from_json reads and validates"}
RECORDS = {"Cosmology", "HaloProperties", "GalaxyProperties"}


def snake(name):
    return re.sub(r"(?<=[a-z0-9])(?=[A-Z])", "_", name).lower()


def items():
    """[(what, spec file, owner for the milestone, the Cyrius text wanted)] of the whole public surface."""
    out = []
    for f in R.FILES:
        types = {}
        for name, vis, derives, _, _ in R.structs(f):
            if vis == "pub":
                types[name] = derives
                out.append((f"struct {name}", f, name, f"struct Brahmanda{name} "))
        for name, vis, derives, _, variants in R.enums(f):
            if vis != "pub":
                continue
            types[name] = derives
            if name == "BrahmandaError":
                out.append((f"enum {name}", f, name, "struct BrahmandaError "))
                out += [(f"{name}::{v}", f, name, f"BRAHMANDA_ERR_{snake(v).upper()} ") for v, *_ in variants]
                out.append((f"{name}'s Display", f, name, "fn brahmanda_error_display("))
                continue
            out.append((f"enum {name}", f, name, f"enum Brahmanda{name} "))
            out += [(f"{name}::{v}", f, name, f"BRAHMANDA_{snake(name).upper()}_{snake(v).upper()} ") for v, *_ in variants]
        for name, derives in types.items():
            plain = {x.rpartition("::")[2] for x in derives}
            for d, suffix in (("PartialEq", "eq"), ("Serialize", "to_json"), ("Deserialize", "from_json")):
                if d in plain and (d != "PartialEq" or name in RECORDS):
                    out.append((f"derive {d} for {name}", f, name, f"fn brahmanda_{snake(name)}_{suffix}("))
        for owner, trait, name, vis, *_ in R.fns(f):
            if trait:
                what = f"impl {trait} for {owner}"
                want = {"PartialEq": f"fn brahmanda_{snake(owner)}_eq(", "Clone": f"fn brahmanda_{snake(owner)}_clone(",
                        "core::fmt::Display": f"fn brahmanda_{snake(owner)}_display("}.get(trait, "no rule")
                if owner in types:
                    out.append((what, f, owner, want))
            elif vis == "pub" and owner in types:
                out.append((f"{owner}::{name}", f, f"{owner}::{name}", f"fn brahmanda_{snake(owner)}_{name}("))
            elif vis == "pub" and not owner:
                out.append((f"fn {f}::{name}", f, name, f"fn brahmanda_{name}("))
        out += [(f"type {f}::{a[0]}", f, a[0], "no rule") for a in R.aliases(f) if a[1] == "pub"]
        out += [(f"const {f}::{c[1]}", f, c[1], f"BRAHMANDA_{c[1]} ") for c in R.consts(f) if c[0] == "" and c[2] == "pub"]
        target = "brahmanda::" + f.removesuffix(".rs")
        out += [(f"span {f}::{fn}", f, fn, f'_brahmanda_span(SK_{level.upper()}, "{target}::{fn.rpartition("::")[2]}");')
                for fn, level, _ in R.spans(f)]
        out += [(f"event {f}::{fn}: {msg}", f, fn, f'SK_{level.upper()}, "{target}", "{msg}"') for fn, level, msg, _ in R.events(f)]
    return [(what, f, owner, None if what in NOT_CARRIED else RENAMED.get(what, want)) for what, f, owner, want in out]


def check(src, landed, complete=False):
    """(problems, {milestone: [carried, all]}) against the Cyrius text `src`, for the landed milestones."""
    problems, tally, taken = [], {}, {}
    every = items()
    code = re.sub(r"(?m)^\s*#.*$", "", src)                  # an example in a comment is no span
    flat = re.sub(r"\s+", " ", code)

    def has(what, want):
        if not what.startswith(("event ", "span ")):
            return re.search(r"(?m)^\s*(?:public |pub )?(?:const )?" + re.escape(want.rstrip(" (")) + r"(?=[\s(<{=;])", src)
        taken[want] = taken.get(want, 0) + 1                # two spans of one name each need their own
        return flat.count(want) >= taken[want]
    for what, f, owner, want in every:
        ms = MS.of_item(f, owner)
        t = tally.setdefault(ms, [0, 0])
        t[1] += 1
        if want is None:                                    # an ADR row
            t[0] += 1
        elif want == "no rule":
            problems.append(f"UNKNOWN: {what}: no naming rule covers it")
        elif has(what, want):
            t[0] += 1
        elif landed(ms):
            problems.append(f"MISSING: {what}: no `{want.strip()}` in src/")
        elif complete:
            problems.append(f"NOT LANDED ({ms}): {what}")
    # sakshi holds 16 open spans, so one that is never closed takes a place for good
    for m in re.finditer(r'_brahmanda_span\((SK_\w+), "([^"]*)"\);(.*\n\s*)(.*)', code):
        if m[4].strip() != f"defer {{ sakshi_span_exit_at({m[1]}); }}":
            problems.append(f"NOT CLOSED: the span {m[2]} has no `defer {{ sakshi_span_exit_at({m[1]}); }}` on the next line")
    whats = {w for w, *_ in every}
    problems += [f"STALE: {k} names no item of the spec" for k in (*RENAMED, *NOT_CARRIED) if k not in whats]
    names = [w for what, _, _, w in every if w and not what.startswith(("event ", "span "))]
    problems += [f"CLASH: two items want `{n.strip()}`" for n in sorted({n for n in names if names.count(n) > 1})]
    return problems, tally


def self_test():
    """The gate on made-up libraries: all of it, one name short, and nothing landed."""
    close = {f"_brahmanda_span({lv}": f"\n    defer {{ sakshi_span_exit_at({lv}); }}" for lv in ("SK_TRACE", "SK_DEBUG")}
    full = "\n".join(w + close[w.split(",")[0]] if w.startswith("_brahmanda_span(")
                     else f"{w} x" if not w.endswith("(") else f"{w})" for _, _, _, w in items() if w)
    assert check(full, lambda m: True, complete=True)[0] == [], check(full, lambda m: True)[0][:5]
    cases = 1
    for drop in ("fn brahmanda_comoving_distance(", "BRAHMANDA_HUBBLE_TYPE_BARRED_SPIRAL ", "fn brahmanda_cosmology_from_json(",
                 "fn brahmanda_cosmology_clone(", "BRAHMANDA_M_SUN ", "BRAHMANDA_ERR_NON_FINITE ", "fn brahmanda_log_init(",
                 "fn brahmanda_halo_properties_from_mass(", "fn brahmanda_filter_window(", "fn brahmanda_web_environment_display(",
                 '_brahmanda_span(SK_DEBUG, "brahmanda::halo::sham_stellar_mass");',
                 'SK_WARN, "brahmanda::error", "non-finite input rejected"'):
        assert drop in full, drop
        line = next(ln for ln in full.split("\n") if ln.startswith(drop))
        got = check(full.replace(line + "\n", "", 1), lambda m: True)[0]
        assert len(got) == 1 and got[0].startswith("MISSING"), (drop, got)
        cases += 1
    one = '_brahmanda_span(SK_TRACE, "brahmanda::halo::press_schechter_dndlnm");\n    '
    for wrong in (one + "return 0;", one + "defer { sakshi_span_exit_at(SK_DEBUG); }",
                  one + "# defer { sakshi_span_exit_at(SK_TRACE); }"):
        got = check(wrong + "\n", lambda m: False)[0]
        assert len(got) == 1 and got[0].startswith("NOT CLOSED"), (wrong, got)
        cases += 1
    assert check("", lambda m: False)[0] == []
    assert len(check("", lambda m: m == "M4")[0]) == sum(MS.of_item(f, o) == "M4" and w is not None for _, f, o, w in items())
    every = items()
    spans, events = (sum(w.startswith(k) for w, *_ in every) for k in ("span ", "event "))
    fns = sum(w.startswith("fn ") or re.match(r"\w+::[a-z]", w) is not None for w, *_ in every)
    consts = sum(w.startswith("const ") for w, *_ in every)
    assert (spans, events, fns, consts) == (12, 8, 69, 14), (spans, events, fns, consts)
    print(f"surface_parity --self-test: ok ({cases + 3} cases; 69 functions and methods, 14 constants, 12 spans, 8 events)")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if argv[1:] == ["--list"]:
        for what, f, owner, want in items():
            print(f"{MS.of_item(f, owner)}  {what:60} {'— ' + NOT_CARRIED[what] if want is None else want.strip(' (')}")
        return 0
    if not argv[1:] or argv[1].startswith("-") or argv[2:] not in ([], ["--complete"]):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    src = "\n".join(p.read_text(encoding="utf-8") for p in sorted((Path(argv[1]) / "src").rglob("*.cyr")))
    problems, tally = check(src, lambda m: m in MS.LANDED, complete=argv[2:] == ["--complete"])
    for p in problems:
        print("  " + p)
    parts = ", ".join(f"{m} {tally[m][0]}/{tally[m][1]}" for m in sorted(tally))
    print(f"surface parity: {sum(t[0] for t in tally.values())} of {sum(t[1] for t in tally.values())} items carried ({parts}); "
          f"{len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
