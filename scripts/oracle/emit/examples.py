"""What the examples print (docs/examples/*.expected): 1.0.1's examples/basic.rs, transcribed on the accurate models.

Python's `f` format rounds a double's exact value half to even, as Rust's does. `{:?}` of a unit variant is its name.
"""
from model import background as MB
from model import cosmology as MC
from model import halo as MH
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


NAMES = {"basic": basic}


def text(name):
    return "".join(f"{line}\n" for line in NAMES[name]())
