"""The upstream ledger (port plan §9) against the code and the upstream repositories.

    python3 -I -B scripts/upstream_ledger.py [--check]
    python3 -I -B scripts/upstream_ledger.py --self-test

§9's table has one row a gap: | Ln | upstream | request | stand-in | status |. A status begins with `filed` (the gap is open),
`closed` or `not filed`, bold or not. A filed request is written as its path, `<repo>/docs/development/issues/<file>.md`, with
`archived/` before the file once it is closed. The rules (falak 2.0.1's script, for a five-column table and paths):

1. every `UPSTREAM(Ln)` note in src/ or scripts/ names a filed row, so no stand-in outlives its gap or goes unrecorded;
2. every filed row names a request, and the request is still open there: one moved to `archived/` is closed, and its row must
   say so. A closed row's request is in `archived/`. Without the checkout beside this one (CI) this is reported as unverified;
3. no row is listed twice.
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PLAN = ROOT / "docs" / "development" / "brahmanda-port-plan.md"
NOTE = re.compile(r"UPSTREAM\((L\d+)\)")
REQUEST = re.compile(r"\b([a-z]+)/docs/development/issues/(?:archived/)?(\d{4}-\d{2}-\d{2}-[a-z0-9-]+)\.md")
STATUS = {"filed": "open", "closed": "resolved", "not filed": "not filed"}


def rows_of(plan):
    """({id: (status, [(repo, name)])}, problems)."""
    rows, problems = {}, []
    section = plan[plan.index("## 9. "):plan.index("## 10. ")]
    for line in section.splitlines():
        m = re.match(r"\| (L\d+) \|", line)
        if not m:
            continue
        cells = [c.strip() for c in line.strip().strip("|").split("|")]
        last = cells[-1].lstrip("*").lower()
        status = next((v for k, v in sorted(STATUS.items(), key=lambda kv: -len(kv[0])) if last.startswith(k)), None)
        if m[1] in rows:
            problems.append(f"{m[1]} is listed twice")
        if status is None or len(cells) != 5:
            problems.append(f"{m[1]}: its status is none of filed, closed, not filed, or it has not five columns")
        rows[m[1]] = (status, REQUEST.findall(line))
    return rows, problems


def check(plan, src, where):
    """The problems of a plan's text, {file: text} and `where(repo, name)`: "open", "archived", "missing", or None where there is
    no checkout."""
    rows, problems = rows_of(plan)
    if not rows:
        problems.append("§9 has no row")
    for path, text in sorted(src.items()):
        for n, line in enumerate(text.splitlines(), 1):
            problems += [f"{path}:{n}: UPSTREAM({r}) names no filed row" for r in NOTE.findall(line)
                         if rows.get(r, (None,))[0] != "open"]
    unverified = 0
    for rid, (status, requests) in rows.items():
        if status in ("open", "resolved") and not requests:
            problems.append(f"{rid} is {'filed' if status == 'open' else 'closed'} and names no request")
        for repo, name in requests if status in ("open", "resolved") else ():
            got = where(repo, name)
            unverified += got is None
            if got == "missing":
                problems.append(f"{rid}: no {name} in {repo}")
            elif status == "open" and got == "archived":
                problems.append(f"{rid}: {name} is archived in {repo}: closed, so the row and its stand-in are due a look")
            elif status == "resolved" and got == "open":
                problems.append(f"{rid}: the row is closed and {name} is still open in {repo}")
    return rows, problems, unverified


def upstream(repo, name):
    d = ROOT.parent / repo / "docs" / "development" / "issues"
    if not d.is_dir():
        return None
    return "open" if (d / f"{name}.md").exists() else "archived" if (d / "archived" / f"{name}.md").exists() else "missing"


def self_test():
    def plan(*rows): return "## 9. Upstream ledger\n" + "\n".join(rows) + "\n## 10. Risks\n"
    a = "| L1 | ganita | an ask | a stand-in | **filed 2026-01-01**: `ganita/docs/development/issues/2026-01-01-an-issue.md` |"
    b = "| L2 | hisab | another | none | **closed in 3.6.0**: `hisab/docs/development/issues/archived/2026-01-02-done.md` |"
    c = "| L3 | cyrius | a third | none | not filed: no need |"
    here = lambda r, n: "open" if n.endswith("an-issue") else "archived"           # noqa: E731
    cases = [((plan(a, b, c), {"src/x.cyr": "# UPSTREAM(L1)"}, here), 0),
             ((plan(a, b, c), {"src/x.cyr": "# UPSTREAM(L2)"}, here), 1),            # a note on a closed row
             ((plan(a, b, c), {"src/x.cyr": "# UPSTREAM(L3)"}, here), 1),            # and on one not filed
             ((plan(a, b), {"src/x.cyr": "# UPSTREAM(L9)"}, here), 1),
             ((plan(a, a), {}, here), 1), ((plan(a.replace("**filed", "**maybe")), {}, here), 1),
             ((plan(a.replace("| a stand-in ", "")), {}, here), 1),                   # four columns
             ((plan(a.replace("`ganita/docs/development/issues/2026-01-01-an-issue.md`", "soon")), {}, here), 1),
             ((plan(), {}, here), 1),
             ((plan(a), {}, lambda r, n: "archived"), 1), ((plan(a), {}, lambda r, n: "missing"), 1),
             ((plan(b), {}, lambda r, n: "open"), 1), ((plan(a, b), {}, lambda r, n: None), 0)]
    for k, (args, want) in enumerate(cases):
        got = check(*args)[1]
        assert len(got) == want, (k, got)
    assert check(plan(a, b, c), {}, here)[0] == {"L1": ("open", [("ganita", "2026-01-01-an-issue")]),
                                                 "L2": ("resolved", [("hisab", "2026-01-02-done")]), "L3": ("not filed", [])}
    print(f"upstream_ledger --self-test: ok ({len(cases) + 1} cases)")
    return 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    src = {str(p.relative_to(ROOT)): p.read_text(encoding="utf-8")
           for p in sorted([*(ROOT / "src").rglob("*.cyr"), *(ROOT / "scripts").rglob("*.py")]) if p.name != "upstream_ledger.py"}
    rows, problems, unverified = check(PLAN.read_text(encoding="utf-8"), src, upstream)
    for rid, (status, requests) in rows.items():
        notes = sum(len(re.findall(rf"UPSTREAM\({rid}\)", t)) for t in src.values())
        print(f"  {rid} {status}: {', '.join(f'{r}/{n}' for r, n in requests) or 'no request'}; {notes} notes")
    for p in problems:
        print("  PROBLEM: " + p)
    print(f"upstream ledger: {len(rows)} rows, {len(problems)} problems"
          + (f"; {unverified} requests unverified (no checkout beside this one)" if unverified else ""))
    return 1 if problems and argv[1:] == ["--check"] else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
