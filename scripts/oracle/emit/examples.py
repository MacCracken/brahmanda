"""What the examples print (docs/examples/*.expected): 1.0.1's examples/basic.rs, transcribed on the accurate models, and the bridges' own.

Python's `f` format rounds a double's exact value half to even, as Rust's does. `{:?}` of a unit variant is its name.
"""
from model import background as MB
from model import cosmology as MC
from model import halo as MH
from model import orbital as MO
from model import stellar as MS
from model import web as MW


def basic():
    c = MC.planck2018()
    _, r_vir, r_s, conc = MH.halo_properties(1e12, c)
    ratio = MW.faber_jackson_ratio(300.0, 100.0)
    node, void = (MW.WEB_ENVIRONMENT[MW.classify_web_environment(ev, 0.0)] for ev in ((2.0, 1.0, 0.5), (-0.5, -0.8, -1.0)))
    return ["Milky Way dark matter halo:", "  Virial mass:   1e12 M_sun", f"  Virial radius: {r_vir:.0f} kpc",
            f"  Scale radius:  {r_s:.0f} kpc", f"  Concentration: {conc:.1f}",
            "", f"Faber-Jackson: σ=300 vs σ=100 → L ratio = {ratio:.0f}×",
            "", f"Cosmic web: [2,1,0.5] → {node}, [-0.5,-0.8,-1] → {void}",
            "", "Growth factor D(z)/D(0):", *(f"  z={z:.1f}: D = {MB.growth_factor(z, c):.4f}" for z in (0.0, 0.5, 1.0, 2.0, 5.0))]


def turning_point(h, s, dt, limit):
    """Where a satellite at s turns, by steps of dt: its distance in metres, how long that takes, and whether it turned within `limit`."""
    def out(at):
        return at[0] * at[3] + at[1] * at[4] + at[2] * at[5] > 0.0

    def far(at):
        return MO.N.sqrt(at[0] * at[0] + at[1] * at[1] + at[2] * at[2])
    t, going = 0.0, out(s)
    while abs(t) < limit:
        n = MO.cowell(h, 1.0, s, dt, abs(dt))
        if out(n) != going:
            return far(s), abs(t), True
        s, t = n, t + dt
    return far(s), abs(t), False


def leo_i():
    c, myr = MC.planck2018(), 3.15576e13
    p, now = (1.5e12, 299.0, 299.0 / 9.56, 9.56), (260.6 * MH.KPC_M, 0.0, 0.0, 167900.0, 101000.0, 0.0)
    lines = ["Leo I, 261 kpc from the Milky Way and leaving, in a halo of 1.5e12 M_sun"]
    for name, edge, dark_energy in (("that ends at 299 kpc", 299.0, 0), ("that does not end", 0.0, 0),
                                    ("that ends at 299 kpc, with dark energy's push", 299.0, 1)):
        h = MO.orbital_halo(p, edge, dark_energy, c)
        near, ago, _ = turning_point(h, now, -2.0 * myr, 5000.0 * myr)
        far, ahead, turned = turning_point(h, now, 2.0 * myr, 50000.0 * myr)
        lines += ["", f"{name}:", f"  closest:  {near / MH.KPC_M:.1f} kpc, {ago / myr / 1000.0:.2f} Gyr ago",
                  f"  farthest: {far / MH.KPC_M:.0f} kpc, in {ahead / myr / 1000.0:.1f} Gyr" if turned else
                  f"  farthest: none, it is still leaving in {ahead / myr / 1000.0:.0f} Gyr"]
    return lines


def old_stars():
    c, solar = MC.planck2018(), 0.02
    lines = ["The heaviest stars left on the main sequence, in a galaxy that made its stars at z = 3:",
             *(f"  z = {z:.1f}: {MS.turnoff_mass(z, 3.0, solar, c):.2f} M_sun" for z in (2.0, 1.0, 0.5, 0.0)), "", "Stars that die at z = 1:"]
    for m in (25.0, 8.0, 3.0, 1.5, 1.0):
        try:
            lines.append(f"  {m:.1f} M_sun: born at z = {MS.birth_redshift(m, solar, 1.0, c):.3f}")
        except MS.N.BrahmandaError as e:
            if e.kind != "Computation":
                raise
            lines.append(f"  {m:.1f} M_sun: none has died yet")
    return lines


NAMES = {"basic": basic, "leo_i": leo_i, "old_stars": old_stars}


def text(name):
    return "".join(f"{line}\n" for line in NAMES[name]())
