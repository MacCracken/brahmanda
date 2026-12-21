"""Builds a Cyrius program and runs it on the three targets: x86_64 ELF, aarch64 (qemu) and x86_64 PE (wine).

The three builds run at once, and then the three programs, each target in a folder of its own. That is safe because every build is
`--locked`: it only reads lib/, and refuses one that is not what cyrius.lock says. (A plain build writes lib/ again, so two of them must
not run together.) A program's output goes to a file, never to a pipe: the first wine program starts wineserver, which holds a pipe open
for a minute after the program is done. A run that fails, or that loses its result file, raises: it is never a pass.
"""
import os
import subprocess
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
TARGETS = {"elf": ([], []), "aarch64": (["--aarch64"], ["qemu-aarch64"]), "pe": (["--win"], ["wine"])}      # flags, runner


class Failed(RuntimeError):
    pass


def chosen(argv):
    """The targets a command line asks for with --targets a,b, or all three."""
    names = argv[argv.index("--targets") + 1].split(",") if "--targets" in argv else list(TARGETS)
    if set(names) - set(TARGETS):
        raise SystemExit(f"--targets: of {', '.join(TARGETS)}")
    return names


def build(src, work, targets):
    """Builds src to <work>/<target>/program. Any warning, error or refusal fails."""
    def one(t):
        (work / t).mkdir(parents=True, exist_ok=True)
        r = subprocess.run(["cyrius", "build", "--locked", *TARGETS[t][0], str(src), str(work / t / "program")], cwd=ROOT, capture_output=True, text=True)
        log = r.stdout + r.stderr
        if r.returncode or any(w in log.lower() for w in ("warning", "error", "refused")):
            raise Failed(f"{log}\n{src} did not build cleanly for {t}")
    side_by_side(targets, one)


def run(target, work, result=None):
    """Runs <work>/<target>/program in its folder, and returns the path of its output, or of the result file it writes there."""
    here = work / target
    want = here / (result or "output.txt")
    want.unlink(missing_ok=True)
    with open(here / "output.txt", "wb") as out, open(here / "errors.txt", "wb") as err:
        r = subprocess.run([*TARGETS[target][1], str(here / "program")], cwd=here, stdout=out, stderr=err, env=dict(os.environ, WINEDEBUG="-all"))
    if r.returncode or not want.exists():
        raise Failed(f"{here / 'program'} failed (exit {r.returncode}); see output.txt and errors.txt beside it")
    return want


def side_by_side(targets, fn):
    """{target: fn(target)}, one thread each."""
    with ThreadPoolExecutor(len(targets)) as side:
        return dict(zip(targets, side.map(fn, targets)))
