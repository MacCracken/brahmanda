"""The third reference (ADR 004): every integral of brahmanda in C `__float128` (ref128.c), against the truth, the port's model and
1.0.1's form. Measured, never gated, never a golden value's source.

    python3 -I -B scripts/oracle/ref128.py            # every integral (Limber's truth takes some 90 s a row: about 2 minutes)
    python3 -I -B scripts/oracle/ref128.py --quick    # no Limber, fewer rows

ref128.c shares nothing with the truth but the mathematics: tanh-sinh where the truth has adaptive Gauss-Legendre, Levin's
u-transform where it has Wynn's ε, a split at x = 6π where it splits at 4. Where the two agree far below binary64's resolution, the
truth's reading of the definitions is confirmed by a second one; where the model is then off, it is the model. Each row prints:

- truth: |truth − ref|/|ref|, which should be near the reference's own error (it reports an estimate, `est`);
- port and 1.0.1: |model − ref|/|ref|, and the same in ulps of the binary64 nearest the reference.

SHAM's halo abundance is left to M4, where its rule is chosen. The void abundance and Halofit are series and roots over these
integrals, not integrals of their own.
"""
import hashlib
import math
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from fractions import Fraction
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import constants as P3  # noqa: E402
import mpfr_ref as M  # noqa: E402
from model import background as MB, cosmology as MC, halo as MH, num as N, power as MP, web as MW  # noqa: E402
from truth import background as TB, halo as TH, power as TP, real as T, web as TW  # noqa: E402

SOURCE = HERE / "ref128.c"
BUILD = HERE.parents[1] / "build" / "oracle"


def binary():
    digest = hashlib.sha256(SOURCE.read_bytes()).hexdigest()[:16]
    exe = BUILD / f"ref128-{digest}"
    if not exe.exists():
        BUILD.mkdir(parents=True, exist_ok=True)
        tmp = exe.with_suffix(".tmp")
        subprocess.run(["gcc", "-O2", "-Wall", "-Wextra", "-Werror", "-o", str(tmp), str(SOURCE), "-lquadmath", "-lm"], check=True)
        tmp.rename(exe)
    return exe


def hexq(text):
    """An exact Fraction from quadmath's %Qa text."""
    sign = -1 if text.startswith("-") else 1
    mant, _, exp = text.lstrip("-")[2:].partition("p")
    whole, _, frac = mant.partition(".")
    return sign * Fraction(int(whole + frac, 16), 16 ** len(frac)) * Fraction(2) ** int(exp)


def word(x):
    return f"{M.bits(float(x)):016x}"


# ── the rows ────────────────────────────────────────────────────────────────────────────────────────────────────────

COSMOS = {"planck2018": tuple(MC.planck2018()), "wmap9": tuple(MC.wmap9()),
          "open, w0wa": tuple(MC.from_valid_params(0.7, 0.3, 0.045, 0.05, 8.5e-5, 0.96, 0.8, -0.9, 0.3, 2.7255)),
          "closed, w0wa": tuple(MC.from_valid_params(0.6, 0.5, 0.04, -0.05, 1e-4, 1.0, 0.9, -1.1, -0.4, 2.725)),
          "no radiation": tuple(MC.from_valid_params(0.8, 0.15, 0.02, 0.0, 0.0, 0.95, 0.7, -1.0, 0.0, 2.7255))}


def old_slope(r, c):
    """1.0.1's slope integral (model/power.py's sigma_and_log_slope, old=True)."""
    tf = MP.EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)

    def f(u):
        k = N.exp(u)
        x = k * r
        return 2.0 * MP.delta2_raw_k(k, u, c.n_s, tf) * MC.window_101(MC.TOPHAT, x) * MC.tophat_window_deriv_101(x) * x
    return MP._integrate_lnk_101(f, MP.LN_K_MIN, N.ln(MP.KR_MAX / r), "sigma_r slope")


def kinds():
    """{kind: (what, [(args, the port's, 1.0.1's, the truth)])}: args after the cosmology's 13 fields."""
    cs = lambda f: MC.Cosmology(*f)                                          # noqa: E731
    tc = lambda f: TB.Cosmo(f)                                               # noqa: E731
    radii = (0.01, 0.1, 1.0, 8.0, 30.0, 100.0, 300.0)
    out = {}
    for k, filt, what in (("s0", MC.TOPHAT, "σ²/A_s, top hat"), ("s1", MC.GAUSSIAN, "σ²/A_s, Gaussian"),
                          ("s2", MC.SHARP_K, "σ²/A_s, sharp k")):
        out[k] = (what, [((r,), lambda f, r, filt=filt: MP.sigma2_unnormalized(r, cs(f), filt),
                          lambda f, r, filt=filt: MP.sigma2_unnormalized_101(r, cs(f), filt),
                          lambda f, r, filt=filt: TP.sigma2_raw(r, tc(f), filt)) for r in radii])
    out["d0"] = ("d(σ²/A_s)/d ln R, top hat", [((r,), lambda f, r: MP.dsigma2_dlnr_unnormalized(r, cs(f)),
                                               lambda f, r: old_slope(r, cs(f)),
                                               lambda f, r: TP.dsigma2_dlnr_raw(r, tc(f))) for r in radii])
    for p in (0, 1, 2):
        out[f"m{p}"] = (f"Halofit's S_{p}/A_s", [((r,), lambda f, r, p=p: MP.Moments(cs(f), 1.0).at(r)[p],
                                                  lambda f, r, p=p: MP.Moments(cs(f), 1.0, True).at(r)[p],
                                                  lambda f, r, p=p: TP.gaussian_moment(p, r, tc(f))) for r in (0.1, 1.0, 3.0, 10.0)])
    late = (0.001, 0.1, 1.0, 10.0, 1100.0, 1e5)
    for k, fm, ft, what, zs in (("chi", MB.comoving_distance, TB.comoving_distance, "comoving distance", late + (1e10,)),
                                ("look", MB.lookback_time, TB.lookback_time, "lookback time", late),
                                ("age", MB.age_of_universe, TB.age_of_universe, "age", (0.0,) + late),
                                ("smd", MW.stellar_mass_density, TW.stellar_mass_density, "stellar mass density",
                                 (0.0, 0.5, 2.0, 5.0, 9.9))):
        out[k] = (what, [((z,), lambda f, z, fm=fm: fm(z, cs(f)), lambda f, z, fm=fm: fm(z, cs(f), old=True),
                          lambda f, z, ft=ft: ft(z, tc(f))) for z in zs])
    out["isw"] = ("ISW, ΔT/T over T", [((a, b), lambda f, a, b: MB.integrated_sachs_wolfe(a, b, cs(f)),
                                        lambda f, a, b: MB.integrated_sachs_wolfe(a, b, cs(f), True),
                                        lambda f, a, b: TB.integrated_sachs_wolfe(a, b, tc(f)))
                                       for a, b in ((0.0, 2.0), (0.5, 1.0), (0.0, 10.0), (1.0, 1.001))])
    out["lim"] = ("Limber's C_l", [((l, zm), lambda f, l, zm: MP.angular_power_spectrum_limber(int(l), zm, cs(f)),
                                    lambda f, l, zm: MP.angular_power_spectrum_limber(int(l), zm, cs(f), True),
                                    lambda f, l, zm: TP.limber(int(l), zm, tc(f))) for l, zm in ((100, 1.0), (10, 2.0), (1000, 0.5))])
    smf = ((8.0, 10.65, 4.5e-3, -1.2), (10.0, 10.65, 4.5e-3, -1.2), (11.5, 10.65, 4.5e-3, -1.2), (13.0, 10.65, 4.5e-3, -1.2),
           (6.0, 10.65, 4.5e-3, -1.5), (12.0, 11.0, 1e-3, -0.3))
    out["sch"] = ("Schechter's n(>M)", [(a, lambda f, *a: MH.schechter_cumulative(*a), lambda f, *a: MH.schechter_cumulative(*a, old=True),
                                         lambda f, *a: TH.schechter_cumulative(*a)) for a in smf])
    return out


def rows(quick):
    """[(kind, cosmology's name, args)] in the order they are run."""
    out = []
    for kind, (_, cases) in kinds().items():
        if quick and kind == "lim":
            continue
        names = ["none"] if kind == "sch" else ["planck2018", "wmap9", "open, w0wa"] if kind == "lim" else list(COSMOS)
        for k, (args, *_) in enumerate(cases):
            if quick and k % 2:
                continue
            for name in (names if kind != "lim" else [names[k]]):
                out.append((kind, name, args))
    return out


# ── running ─────────────────────────────────────────────────────────────────────────────────────────────────────────

def one(item):
    """The reference, the truth, the port's and 1.0.1's values of one row."""
    kind, name, args = item
    case = next(c for c in kinds()[kind][1] if c[0] == args)
    fields = COSMOS.get(name, (0.0,) * 13)
    consts = " ".join(word(P3.value(n)) for n in ("C_KM_S", "GYR_S")) + " " + word(3.15576e7)
    req = f"K {consts}\nr {kind} {' '.join(word(x) for x in fields)} {' '.join(word(x) for x in args)}\n"
    got = subprocess.run([str(binary())], input=req, capture_output=True, text=True, check=True).stdout.split()
    if len(got) != 3:
        raise RuntimeError(f"ref128: {kind} {name} {args}: {' '.join(got)}")
    ref, est = hexq(got[1]), float(got[2])
    values = []
    for k, fn in enumerate(case[1:]):
        try:
            if k == 2:                                      # the truth: inputs exactly, in MPFR's own exponent range
                with T.wide_range():
                    v = fn(tuple(T.Real(x) for x in fields), *(T.Real(x) if isinstance(x, float) else x for x in args))
            else:
                v = fn(fields, *args)
            values.append(Fraction(v.text()) if isinstance(v, T.Real) else Fraction(v) if math.isfinite(v) else None)
        except (N.BrahmandaError, ArithmeticError) as e:
            values.append(f"error {getattr(e, 'kind', e)}")
    return kind, name, args, ref, est, values


def rel(v, ref):
    return None if not isinstance(v, Fraction) else float(abs(v - ref) / abs(ref)) if ref else float(abs(v))


def ulps(v, ref):
    if not isinstance(v, Fraction):
        return None
    near = M.round_exact(ref)
    return float(abs(v - ref) / Fraction(math.ulp(near))) if near else 0.0


def shown(x, fmt):
    return "—" if x is None else format(x, fmt)


def main(argv):
    quick = "--quick" in argv
    binary()
    work = rows(quick)
    if "--kind" in argv:                                    # every row of one kind, for a closer look
        work = [w for w in work if w[0] == argv[argv.index("--kind") + 1]]
    with ProcessPoolExecutor(max_workers=min(12, os.cpu_count() or 1)) as pool:
        done = list(pool.map(one, work, chunksize=1))
    table = kinds()
    if "--kind" in argv:
        for kind, name, args, ref, est, values in done:
            print(f"  {name:13} {args!s:28} ref {float(ref):.17g} est {est:.1e}  truth {shown(rel(values[2], ref), '.1e')}"
                  f"  port {shown(ulps(values[0], ref), '.2f')} ulps  1.0.1 {shown(rel(values[1], ref), '.1e')}"
                  + "".join(f"  {v}" for v in values if isinstance(v, str)))
        return 0
    print(f"ref128: {len(done)} rows; relative differences from the __float128 reference, and ulps of binary64 where it says so\n")
    print("| Integral | Rows | reference's estimate | truth | the port | the port, ulps | 1.0.1 | 1.0.1, ulps |")
    print("|---|---:|---:|---:|---:|---:|---:|---:|")
    worst_truth = 0.0
    for kind, (what, _) in table.items():
        mine = [d for d in done if d[0] == kind]
        if not mine:
            continue
        est = max(d[4] for d in mine)
        cols = [[f(d[5][i], d[3]) for d in mine] for i, f in ((2, rel), (0, rel), (0, ulps), (1, rel), (1, ulps))]
        worst = [max((x for x in c if x is not None), default=None) for c in cols]
        worst_truth = max(worst_truth, worst[0] or 0.0)
        errors = sum(isinstance(v, str) for d in mine for v in d[5])
        print(f"| {what} | {len(mine)} | {est:.1e} | {shown(worst[0], '.1e')} | {shown(worst[1], '.1e')} | {shown(worst[2], '.2f')} | "
              f"{shown(worst[3], '.1e')} | {shown(worst[4], '.3g')} |" + (f" {errors} errors" if errors else ""))
    print(f"\nref128: the truth and the reference differ by at most {worst_truth:.1e} relative")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
