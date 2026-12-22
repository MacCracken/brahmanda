"""M7's record: how far 2.0.0's values are from 1.0.1's, at each preset and with 1.0.1's own parameters (docs/guides/migration-2.0.md).

    python3 -I -B scripts/probes/m7_moved.py             # every row
    python3 -I -B scripts/probes/m7_moved.py --check     # the guide's table is what this gives (scripts/gates.sh)

1.0.1's side is its formulas (the models' `old=True`), its constants and its presets, on the binary64 models with libm's functions.
Each line has 1.0.1's value, 2.0.0's, the relative change, and the change with 1.0.1's ten parameters given to 2.0.0. No Rust is run.
"""
import re
import sys
from multiprocessing import Pool
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle"))

from model import background as MB  # noqa: E402
from model import cosmology as MC  # noqa: E402
from model import halo as MH  # noqa: E402
from model import num as N  # noqa: E402
from model import power as MP  # noqa: E402
from model import web as MW  # noqa: E402

PRESETS = {"planck2018": (0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -1.0, 0.0, 2.725),          # 1.0.1's
           "wmap9": (0.693, 0.286, 0.047, 0.0, 8.5e-5, 0.965, 0.82, -1.0, 0.0, 2.725)}


def values(c, **old):
    """{what: its value} for the cosmology c; `old` goes to the functions that have a form of 1.0.1's."""
    m, cluster = 1e12, 1e15
    return {
        "A_s": MP.power_spectrum_amplitude(c, **old), "sigma_r, 30 Mpc/h": MP.sigma_r(30.0, 0.0, c, **old),
        "sigma_r, 300 Mpc/h": MP.sigma_r(300.0, 0.0, c, **old), "linear_power_spectrum, 0.1 h/Mpc": MP.linear_power_spectrum(0.1, 0.0, c, **old),
        "halofit_nl, 1 h/Mpc": MP.halofit_nl(1.0, 0.0, c, **old), "limber, l = 10, z_max = 1": MP.angular_power_spectrum_limber(10, 1.0, c, **old),
        "transfer_function_eh, 0.1 h/Mpc": MP.transfer_function_eh(0.1, c.omega_m, c.omega_b, c.h),
        "integrated_sachs_wolfe, 0 to 2": MB.integrated_sachs_wolfe(0.0, 2.0, c, **old), "comoving_distance, z = 1": MB.comoving_distance(1.0, c, **old),
        "age_of_universe": MB.age_of_universe(0.0, c, **old), "lookback_time, z = 1": MB.lookback_time(1.0, c, **old),
        "growth_factor, z = 1": MB.growth_factor(1.0, c), "virial_radius, 1e12": MH.virial_radius(m, c),
        "press_schechter_dndlnm, 1e12": MH.press_schechter_dndlnm(m, 0.0, c, **old), "press_schechter_dndlnm, 1e15": MH.press_schechter_dndlnm(cluster, 0.0, c, **old),
        "tinker08_dndlnm, 1e15": MH.tinker08_dndlnm(cluster, 0.0, c, **old), "bias_tinker10, 1e15": MH.bias_tinker10(cluster, 0.0, c, **old),
        "sham_stellar_mass, 1e12": MH.sham_stellar_mass(m, 0.0, 10.65, 4.5e-3, -1.2, c, **old),
        "void_abundance_svdw, 10 Mpc/h": MW.void_abundance_svdw(10.0, 0.0, c, **old), "void_abundance_svdw, 30 Mpc/h": MW.void_abundance_svdw(30.0, 0.0, c, **old),
        "stellar_mass_density": MW.stellar_mass_density(0.0, c, **old), "sersic_profile, 5 R_e, n = 1": MW.sersic_profile(5.0, 1.0, 1.0, **old)}


GUIDE = Path(__file__).resolve().parents[2] / "docs" / "guides" / "migration-2.0.md"
ROWS = {"A_s": "A_s", "`sigma_r` at 30 Mpc/h": "sigma_r, 30 Mpc/h", "`linear_power_spectrum` at 0.1 h/Mpc": "linear_power_spectrum, 0.1 h/Mpc",
        "`halofit_nl` at 1 h/Mpc": "halofit_nl, 1 h/Mpc", "`comoving_distance` to z = 1": "comoving_distance, z = 1", "`age_of_universe`": "age_of_universe",
        "`virial_radius` of 1e12 M☉": "virial_radius, 1e12", "`press_schechter_dndlnm` at 1e15 M☉": "press_schechter_dndlnm, 1e15",
        "`void_abundance_svdw` at 30 Mpc/h": "void_abundance_svdw, 30 Mpc/h", "`angular_power_spectrum_limber`, l = 10 to z = 1": "limber, l = 10, z_max = 1"}


def check(moved):
    """The guide's table against {preset: {what: (the change, the change with 1.0.1's parameters)}}: the number of rows that differ."""
    table = re.findall(r"^\| (.+?) \| ([+−]\S+) \| ([+−]\S+) \| ([+−]\S+) \|$", GUIDE.read_text(encoding="utf-8"), re.M)
    bad = sorted(ROWS.keys() ^ {name for name, *_ in table})
    for name, *told in table:
        if name in ROWS:
            what = ROWS[name]
            made = [f"{x:+.1e}" for x in (moved["planck2018"][what][0], moved["wmap9"][what][0], moved["planck2018"][what][1])]
            made = [re.sub(r"e([+-])0?(\d+)", lambda m: "e" + m[1].replace("+", "") + m[2], x) for x in made]
            if made != [x.replace("−", "-") for x in told]:
                bad.append(f"{name}: the guide has {told}, this gives {made}")
    for b in bad:
        print(f"  {b}")
    print(f"m7_moved --check: {len(table)} rows of the guide's table, {len(bad)} differ")
    return 1 if bad or not table else 0


def side(job):
    """One side's values, in a process of its own: 1.0.1's sets the models' constants."""
    preset, which = job
    N.use("libm")
    if which == "2.0.0":
        return values({"planck2018": MC.planck2018, "wmap9": MC.wmap9}[preset]())
    if which == "2.0.0 with 1.0.1's parameters":
        return values(MC.from_valid_params(*PRESETS[preset]))
    MC.MPC_KM, MH.M_SUN, MH.MPC_M, MH.KPC_M, MP.T_CMB_DEFAULT = 3.085677581e19, 1.989e30, 3.085677581e22, 3.085677581e19, 2.725
    return values(MC.from_valid_params(*PRESETS[preset]), old=True)


if __name__ == "__main__":
    SIDES = ("1.0.1", "2.0.0", "2.0.0 with 1.0.1's parameters")
    with Pool(3, maxtasksperchild=1) as pool:
        made = pool.map(side, [(p, s) for p in PRESETS for s in SIDES], chunksize=1)
    if sys.argv[1:] == ["--check"]:
        sys.exit(check({p: {w: tuple(made[3 * i + k][w] / made[3 * i][w] - 1.0 for k in (1, 2)) for w in made[3 * i]} for i, p in enumerate(PRESETS)}))
    for i, preset in enumerate(PRESETS):
        was, now, same = made[3 * i:3 * i + 3]
        print(f"{preset}: 1.0.1, 2.0.0, the change, and the change with 1.0.1's parameters")
        for what in was:
            print(f"  {what:34s} {was[what]:<16.10g} {now[what]:<16.10g} {now[what] / was[what] - 1.0:+.1e}  {same[what] / was[what] - 1.0:+.1e}")
