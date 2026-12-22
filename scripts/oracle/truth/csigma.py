"""The σ²(R) truth's integrals by truth/sigma.c: the same algorithm as truth/power.py, in C and MPFR at 256 bits, about ten times
faster. It is compiled once into build/oracle/ (by the hash of its source) and run as one process per Python process, a request a
line. `truth_check.py --engines` compares the two, and the gate runs it.
"""
import hashlib
import os
import shutil
import subprocess
from pathlib import Path

from . import real as T

SOURCE = Path(__file__).resolve().parent / "sigma.c"
BUILD = Path(__file__).resolve().parents[3] / "build" / "oracle"
_proc = {}


def available():
    return shutil.which("gcc") is not None


def _binary():
    digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()[:16]
    exe = BUILD / f"sigma-{digest}"
    if not exe.exists():
        BUILD.mkdir(parents=True, exist_ok=True)
        tmp = exe.with_suffix(f".{os.getpid()}.tmp")     # its own: the workers of a fresh checkout all come here at once
        subprocess.run(["gcc", "-O2", "-o", str(tmp), str(SOURCE), "-lmpfr", "-lgmp"], check=True)
        tmp.rename(exe)
    return exe


def _engine():
    if "p" not in _proc or _proc["p"].poll() is not None:
        _proc["p"] = subprocess.Popen([str(_binary())], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True, bufsize=1)
    return _proc["p"]


def raw(kind, r, c, tol, stop):
    """σ²/A_s (kind 0 top hat, 1 Gaussian, 2 sharp k), the top hat's slope integral (kind 3), or the Gaussian moments with y² and y⁴
    (kinds 4, 5), as a Real."""
    p = _engine()
    nums = [T.Real(x).text() for x in (r, c.omega_m, c.omega_b, c.h, c.t_cmb, c.n_s)]
    p.stdin.write(f"q {kind} {tol} {stop} {' '.join(nums)}\n")
    p.stdin.flush()
    reply = p.stdout.readline().split()
    if len(reply) != 2:
        raise ArithmeticError(f"sigma.c: {' '.join(reply[1:]) or 'no reply'}")
    return T.Real(reply[1])
