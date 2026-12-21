# Benchmarks: Rust 1.0.1 against the Cyrius port

The Rust column is brahmanda 1.0.1's own record: 25 criterion benches (50 samples each), recorded 2026-12-14T06:26:03Z at commit `c6d3ac4`
and copied as text from `rust-old/bench-history.csv`. No Rust is built or run for this file ([ADR 002](adr/002-cyrius-port-rust-spec-accuracy-reference.md)).
Each Cyrius twin lands with its module (port plan §7). Speed is measured, never gated; a claim of a speedup carries its numbers here and in
the CHANGELOG.

**Method for the twins**: the minimum of three runs on one pinned core, with nothing else running, read against a floor (the same loop with
no call).

Figures are ns per call. "—" is a twin not yet landed. `slow/` is the name of the criterion group.

| Bench | Rust 1.0.1 | Cyrius |
|---|---:|---:|
| `nfw_density` | 2.3 | — |
| `sersic_profile` | 22.0 | — |
| `growth_factor` | 32.7 | — |
| `growth_factor_w` | 35.0 | — |
| `growth_rate` | 56.0 | — |
| `transfer_function_eh` | 59.3 | — |
| `transfer_function_eh_wiggle` | 348 | — |
| `HaloProperties::from_mass` | 40.8 | — |
| `classify_hessian_morphology` | 6.1 | — |
| `minkowski_functionals` | 71.4 | — |
| `comoving_distance` | 3,262 | — |
| `lookback_time` | 3,286 | — |
| `age_of_universe` | 2,835 | — |
| `stellar_mass_density` | 12,998 | — |
| `Cosmology::power_spectrum_amplitude (cold)` | 36,461 | — |
| `linear_power_spectrum` | 106 | — |
| `sigma_r` | 36,444 | — |
| `slow/halofit_nl` | 48,391 | — |
| `slow/angular_power_spectrum_limber` | 10,693 | — |
| `slow/integrated_sachs_wolfe` | 71.1 | — |
| `slow/press_schechter_dndlnm` | 80,851 | — |
| `slow/tinker08_dndlnm` | 80,797 | — |
| `slow/bias_tinker10` | 38,983 | — |
| `slow/void_abundance_svdw` | 76,662 | — |
| `slow/sham_stellar_mass` | 16,538,000 | — |
