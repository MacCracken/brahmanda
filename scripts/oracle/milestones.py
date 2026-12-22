"""Which milestone carries each item of the spec (port plan §4.1, §7), and which have landed.

`LANDED` is the one list a module's part edits: surface_parity.py then requires the milestone's whole surface, and
rust_test_ledger.py its tests and benches. power_spectrum.rs is split along its own sections (D18), so its items are placed one by
one: the background in M2, the transfer functions, P(k) and σ(R) in M3, Halofit, Limber and the Sachs-Wolfe effects in M6.
(falak 2.0.1's script, with milestones in place of landed files.)
"""

# Milestones whose part has landed; "M7" carries the integration tests, the doc tests and the example.
LANDED = ["M1", "M2", "M3", "M4", "M5", "M6", "M7"]

ORDER = ["M1", "M2", "M3", "M4", "M5", "M6", "M7"]
FILES = {"constants.rs": "M1", "error.rs": "M1", "logging.rs": "M1", "lib.rs": "M1", "cosmology.rs": "M2", "halo.rs": "M4",
         "cosmic_web.rs": "M5", "morphology.rs": "M5"}

# power_spectrum.rs, function by function (D18's five files: background, transfer, power, halofit, angular).
POWER = {
    **{f: "M2" for f in ("require_redshift", "simpson", "de_density_ratio", "e2_of_z", "growth_w_unnorm", "growth_w_norm",
                         "growth_factor", "dark_energy_eos", "dark_energy_density_ratio", "hubble_parameter_ratio",
                         "growth_factor_w",
                         "comoving_distance", "luminosity_distance", "distance_modulus", "angular_diameter_distance",
                         "comoving_volume_element", "lookback_time", "a4_e2", "age_of_universe", "growth_rate")},
    **{f: "M3" for f in ("integrate_lnk", "EhNoWiggle::new", "EhNoWiggle::transfer", "EhWiggle::new", "EhWiggle::t0_tilde",
                         "EhWiggle::transfer", "validate_transfer_inputs", "require_matter", "transfer_function_eh",
                         "transfer_function_eh_wiggle", "primordial_power", "linear_power_spectrum", "delta2_raw", "delta2_raw_k",
                         "sigma2_unnormalized", "tophat_window_deriv", "sigma_and_log_slope", "sigma_r", "sigma_r_filter")},
    **{f: "M6" for f in ("GaussianMoments::new", "GaussianMoments::moments", "nonlinear_scale", "halofit_nl",
                         "angular_power_spectrum_limber", "sachs_wolfe", "integrated_sachs_wolfe")}}
# Items of another file that need a later milestone: A_s needs σ(R).
LATER_ITEMS = {("cosmology.rs", "Cosmology::power_spectrum_amplitude"): "M3"}

# power_spectrum.rs's unit tests, by what they test: their names say it.
_M6 = ("halofit", "angular_power", "limber", "sachs_wolfe", "isw")
_M3 = ("transfer", "bao", "eh_", "sigma", "linear_power", "integrate_lnk", "tophat_window", "invalid_rejected")
# Tests of another file that call a later milestone's functions (read from the spec's test bodies).
LATER = {**{("src/cosmology.rs", t): "M3" for t in ("test_power_spectrum_amplitude_positive", "test_clone_fresh_cache",
                                                     "test_amplitude_nan_without_matter")},
         ("src/power_spectrum.rs", "test_dark_energy_invalid"): "M6"}            # it calls Limber's C_l too

# Benches whose name is not the function's, or whose function needs a later milestone.
BENCHES = {"Cosmology::power_spectrum_amplitude (cold)": "M3"}


def of_item(file, name):
    """The milestone of a surface item: `name` is a fn's `Owner::fn` or name, or a const's, span's or event's owner."""
    if (file, name) in LATER_ITEMS:
        return LATER_ITEMS[(file, name)]
    if file == "power_spectrum.rs":
        return POWER.get(name, POWER.get(name.rpartition("::")[2], "M2"))
    return FILES[file]


def of_power_test(test):
    if any(k in test for k in _M6):
        return "M6"
    if any(k in test for k in _M3):
        return "M3"
    return "M2"


def of_test(file, test):
    """(milestone, due) of a Rust test: its file's, a later one it calls, or M7 for an integration or doc test."""
    if not file.startswith("src/") or test.startswith("doc "):
        return "M7", "M7" in LANDED
    own = file.removeprefix("src/")
    ms = LATER.get((file, test)) or (of_power_test(test) if own == "power_spectrum.rs" else FILES[own])
    return ms, ms in LANDED


def of_bench(name, fns):
    """(milestone, due) of a criterion bench, `fns` being {fn name, also as `Type::fn`: its file}."""
    if name in BENCHES:
        return BENCHES[name], BENCHES[name] in LANDED
    base = name.removeprefix("slow/").split(" (")[0]
    file = fns.get(base, fns.get(base.rpartition("::")[2]))
    ms = of_item(file, base)
    return ms, ms in LANDED
