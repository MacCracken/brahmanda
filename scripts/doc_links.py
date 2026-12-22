"""Every relative link in the documentation names a file that exists, and a heading of it where it names one; and every name of brahmanda's that a reader is told to use is
one the library has.

    python3 -I -B scripts/doc_links.py .

Reads the Markdown files at the root and under docs/ and scripts/; links to other sites are not followed. The
names are those in the README and the guides, read against src/ and the names the surface gate will ask for. rust-old/ is
not read. (falak 2.0.1's script.)
"""
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))

import surface_parity  # noqa: E402


def slugs(text):
    """The names GitHub gives a Markdown text's headings: in lower case, without punctuation, a hyphen for a space, and −1, −2, … for the
    next of the same name."""
    text = re.sub(r"^```.*?^```", "", text, flags=re.M | re.S)
    out = {}
    for h in re.findall(r"^#+ +(.+?) *$", text, re.M):
        s = re.sub(r"[^\w\- ]", "", re.sub(r"\[(.+?)\]\(.*?\)", r"\1", h).lower()).replace(" ", "-")
        out[s] = out.get(s, -1) + 1
    return {s if k == 0 else f"{s}-{k}" for s, n in out.items() for k in range(n + 1)}


def main(argv):
    root = Path(argv[1] if len(argv) > 1 else ".")
    files = [*root.glob("*.md"), *(root / "docs").rglob("*.md"), *(root / "scripts").rglob("*.md")]
    links = [(f, m) for f in sorted(files) for m in re.findall(r"\]\(([^)\s]+)\)", f.read_text(encoding="utf-8"))
             if not re.match(r"[a-z]+:", m)]
    broken = []
    for f, m in links:
        path, _, heading = m.partition("#")
        to = f.parent / path if path else f
        if not to.exists() or (heading and to.suffix == ".md" and heading not in slugs(to.read_text(encoding="utf-8"))):
            broken.append((f, m))
    for f, m in broken:
        print(f"  {f}: {m}")
    # BRAHMANDA_LOG is a variable of the environment, BRAHMANDA_LOGGING a flag of the build; `brahmanda_*` and the like are patterns.
    has = set(re.findall(r"\w+", "\n".join(b.read_text(encoding="utf-8") for b in (root / "src").glob("*.cyr"))))
    has |= {"BRAHMANDA_LOG", "BRAHMANDA_LOGGING"}
    has |= set(re.findall(r"\w+", " ".join(want for *_, want in surface_parity.items() if want)))
    used = {(f, n) for f in (root / "README.md", *sorted((root / "docs" / "guides").glob("*.md")))
            for n in re.findall(r"\b(?:brahmanda_|Brahmanda(?=[A-Z])|BRAHMANDA_)\w+(?![\w*])", f.read_text(encoding="utf-8"))}
    unknown = sorted((str(f), n) for f, n in used if n not in has)
    for f, n in unknown:
        print(f"  {f}: {n} is no name of the library")
    print(f"doc links: {len(links)} relative links in {len(files)} files, {len(broken)} broken, {len({n for _, n in used})} names, "
          f"{len(unknown)} unknown")
    return 1 if broken or unknown or not links else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
