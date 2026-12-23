# Changelog

All notable changes to this project are documented in this file. The format
is based on [Keep a Changelog](https://keepachangelog.com/).

## [2.1.0] — 2026-12-22

The first two bridges to other AGNOS libraries, each in a bundle of its own: `orbital`, on falak, and `stellar`, on tara. The core computes what 2.0.1's does, to the bit, and needs neither: a program that uses no bridge changes only its tag.

### Added

- **orbital** — the first bridge, on falak 2.1.1, in a bundle of its own, `dist/brahmanda-orbital.cyr` ([ADR 009](docs/adr/009-orbital-bridge.md), [guide](docs/guides/bridges.md)). `brahmanda_orbital_halo` turns an NFW halo into falak's units, with an edge or without, and with dark energy's push or without. `brahmanda_orbital_pull` is its pull, for `falak_propagate_cowell`, so a satellite galaxy can be followed back and ahead. `BrahmandaOrbitalHalo` has `_eq`, `_to_json` and `_from_json` like the core's records. By it Leo I passed the Milky Way at 82.8 kpc 1.09 billion years ago, in a halo of 1.5e12 M☉; Sohn et al. (2013) have 90 ± 35 and 1.1 ± 0.1.
- **stellar** — the second bridge, on tara 2.1.2, in `dist/brahmanda-stellar.cyr` ([ADR 010](docs/adr/010-stellar-bridge.md), [guide](docs/guides/bridges.md)). `brahmanda_stellar_turnoff_mass` gives the mass of the stars that leave the main sequence at z, in a population born at an earlier redshift: 0.952 M☉ today for one of z = 10 and Z = 0.02. `brahmanda_stellar_birth_redshift` gives when a star that dies at z was born: at 2.027, for 8 M☉ and z = 2. Metallicities are mass fractions, and one outside tara's range is refused.
- **examples** — `docs/examples/leo_i.cyr`: Leo I's last closest approach and its next farthest one, in three halos. `docs/examples/old_stars.cyr`: the stars that a galaxy of z = 3 has left as it ages, and when the stars that die at z = 1 were born.
- **manifest** — falak 2.1.1 and tara 2.1.2 as optional dependencies, under the features `orbital` and `stellar` of this checkout, for the bridges ([ADR 008](docs/adr/008-how-bridges-are-built.md)).

### Changed

- **gates** — each bridge's bundle has to have a suite that replays all its golden rows, and `gen.py --check` refuses an example's `.expected` that no model gives. `doc_code.py` builds a guide's code with the bundles of the bridge it uses, four pieces at a time. With a checkout of tara beside this one, the lives that `stellar`'s rows stand on are worked out again by tara's own reference model.
- **tests** — the golden replay's buffers are allocated and not static, since falak's tables beside them passed the 128 KB at which the compiler warns. What records a result is in `tests/parity_code.cyr`, for the bridges' suites too.
- **sweep** — `scripts/oracle/sweep.py` replays the bridges' fresh rows by their own suites.
- **release** — a release's text names the library that each bridge's bundle needs, with its tag, by what `cyrius.cyml` says.
- **gates** — `cyrius deps --locked` is asked with every feature on, and what it resolves is counted; and once without, where hisab alone may be. Without the features it skips an optional dependency, and would pass a tag that had moved in `cyrius.cyml` alone.

### Fixed

- **the documents** — the guide and `brahmanda_sham_stellar_mass`'s comment said to divide a paper's φ* by h³, and not by whose h. It is the paper's, and the answer is in the paper's masses: by Planck's 0.674 for a paper's 0.7, and with the guide's φ* and α, the galaxy of a halo of 1e11 M☉ comes out 0.12 dex too heavy, and that of 1e14 M☉ 0.01. The guide also says now that Tremonti's metallicity fit is for 8.5 < log M* < 11.5, as its comment does, and the guide and the comment that Tinker's mass function is for 0.25 ≲ 1/σ ≲ 2.5: a halo of 1e15 M☉ at z = 1 is outside it.

## [2.0.1] — 2026-12-22

The [audit](docs/audit/2026-12-22-audit.md) of 2.0.0, and its repairs. The one to know of: **1.0.1 and 2.0.0 counted curvature as dark energy in the growth factor**. If a cosmology of yours is curved, its growth, σ(R, z), P(k, z), Halofit, C_l and halo abundances at z > 0 move, by 2 % in D at z = 1 for Ω_k = −0.05 and 7 % for 0.2. The presets are flat, and theirs move in the last digits alone. No name or signature has changed.

### Fixed

In 1.x too, and what each moves is in [ADR 003](docs/adr/003-port-divergences.md):

- **background** — `brahmanda_growth_factor_w`, `brahmanda_growth_rate` and all that stands on them keep curvature apart from Ω_Λ(z), as the fit of Carroll, Press & Turner does (R27, row 53). D(z) is within 0.4 % of the growth equation for Ω_k from −0.05 to 0.2 and z to 10, where it was up to 15 % off (`scripts/probes/audit_growth.py`).
- **background, power, halo, mass_function, cosmic_web** — where the growth fit has a pole between 0 and z, in a closed universe that all but bounced, the answer is `BRAHMANDA_ERR_COMPUTATION`. σ and the abundances could be negative there, with success (row 53). `brahmanda_growth_factor` refuses its own, which takes an Ω_Λ below 0.
- **background, morphology** — distances, times and the stellar mass density were up to 2.7e-4 off just short of a bounce, and were given for a z beyond one. The first are right, and the second is refused (R28, row 54). So are distances from z ≈ 1.3e154, whose square is past an f64.
- **background** — growth and σ were 0 from z ≈ 1e78 up.
- **cosmology** — `brahmanda_cosmology_new` refuses an h or densities so large that `h0_si`, `rho_crit` or `omega_lambda` is not finite. Ages and distances were 0 (row 58).
- **transfer** — `brahmanda_transfer_function_eh_wiggle` for very little matter: 5.9e-12 off at Ω_m h² = 1e-5 (R29, row 59).
- **power** — σ(R) for an R above 1e50 Mpc/h was too small, and then 0. It is refused, and below it a steep spectrum's was up to 3 % too small (R35, row 62). An n_s above 4 is refused by name for every filter, where two of them ended in a NaN.
- **morphology** — `brahmanda_sersic_profile` lost about n ulps, all of its digits by n = 1e17, and was 0 for n below 0.0005 (R30, row 55). `brahmanda_sfr_density_madau_dickinson` was 0 from z ≈ 5e55 (R32, row 56).
- **cosmic_web** — `brahmanda_classify_hessian_morphology` and `brahmanda_filamentarity` took eigenvalues under 1e-30 for 0, so a field in SI units had no structure. They go by the eigenvalues' ratios alone (R31, row 60).
- **halo** — `brahmanda_mass_accretion_wechsler` and `_mcbride` refuse z ≤ −1, where McBride's mass was negative, and McBride's takes γ = 0, as its paper does (row 63). `brahmanda_halo_properties_from_mass` refuses a scale radius that is not finite. Without matter, `brahmanda_lagrangian_radius` and all that stands on it say so (row 64).

In 2.0.0 and not in 1.x:

- **halofit** — `brahmanda_halofit_nl` crashed when memory was refused and `err` was 0. With a record used before, it gave the text of the error before.
- **sham** — `brahmanda_schechter_cumulative` was 1.4e-8 off for α = −10 and α = 50, and past its log M*₀ + 4 it took a φ* or an α that is no number (R33, row 57). Where only one factor of its integrand leaves an f64, it and `brahmanda_schechter_smf` were 0, as in 1.x: for α = 100 at log M* = 13.5. `brahmanda_sham_stellar_mass` refuses a match above 10³ M*₀, the end of its search (row 65).
- **background** — a distance or an age could be off by any factor where dark energy rises above everything and falls again, as for w₀ = 80 and w_a = −130 (R28). The age lost its digits from z ≈ 1e150, and is refused from 1e140, or 1e135 for dark energy alone.
- **angular** — `brahmanda_integrated_sachs_wolfe` lost digits where w(z) is next to 0: 1.5e-7 off over a dz of 1e-9.
- **power, halofit** — σ(R) and Halofit for very little matter: σ 6.6e-11 off at Ω_m = 1e-3, Halofit 5e-5 at 1e-8 (R34, row 61).
- **the documents** — this file and the migration guide said that every test of 1.0.1 was ported: 342 of 343 are, and the last tests a private function the port does not need. The guide's b_n, σ(R) and C_l paragraphs, and seven rows of ADR 003, said more than the code does. Comments say again what a caller must know: that SHAM's φ* is in (Mpc/h)⁻³, that Tinker's masses are 200 times the mean density, that `brahmanda_filamentarity` takes the density's Hessian, and each fit's range. Reading JSON takes up to 116 KB of stack.

### Performance

Old and new timed in turn on one core of a quiet host, the least of each ([benchmarks](docs/benchmarks-rust-v-cyrius.md#201-against-200)):

- σ(R) and its slope come from one pass over the power spectrum in place of two, with the same bits. The mass functions take 0.44 ms in place of 0.82, `brahmanda_void_abundance_svdw` 0.43 in place of 0.81, and `brahmanda_sham_stellar_mass` 54 ms in place of 101. σ(R), A_s and the bias alone take 11 % less.
- `brahmanda_halofit_nl` works out only the moments that a step needs, with the same bits: 0.53 ms in place of 0.64.
- `brahmanda_integrated_sachs_wolfe` takes 0.78 µs in place of 1.01, Sersic's profile 10 % less, and the wiggle fit 6 %. `brahmanda_growth_rate` takes 250 ns in place of 240 and `brahmanda_nfw_density` 36 in place of 33. Everything else moves by less than that.

### Added

- **the truth gate** — fourteen cases: bounces and humps of dark energy for the distances and times, the wiggle fit and Halofit for little matter, σ(R) far out, Schechter's function and its count for steep and rising slopes, and Sersic's profile for n past 20 and near 0. `truth_check.py --salt` draws other rows, and `scripts/oracle/sweep.py` takes the bits gate beyond the corpus, with hostile arguments.
- **the gate** — the guide's table of moved results is held to its probe, a link to a heading to the heading, and `BRAHMANDA_LOG=off` to level 0 on three targets. The A_s cache is raced by eight threads, and the JSON fuzzer reads each document without a record for the reason too.
- **a release** has `LICENSE` among its files, and says what the bundle by itself needs. The bundle names its own licence.

### Removed

- `src/angular_data.cyr`, which nothing used, and `_brahmanda_is_nan`.

## [2.0.0] — 2026-12-22

The port of the Rust crate 1.0.1 to Cyrius ([port plan](docs/development/brahmanda-port-plan.md)): every public item, test, benchmark and example, correct by two accuracy gates, and the same to the bit on x86_64, aarch64 and Windows.

### Breaking

- **brahmanda is a Cyrius library.** The Rust crate ends at 1.0.1, on crates.io. Names, results and errors are written another way, and corrections move values: the [migration guide](docs/guides/migration-2.0.md) takes them one by one, and [ADR 003](docs/adr/003-port-divergences.md) has both values of each. The presets move results the most: with `brahmanda_cosmology_wmap9`, A_s is 2.3% lower than 1.0.1's, and with `brahmanda_cosmology_planck2018` 0.5% higher.

### Added

- **M7, the release**: 1.0.1's four files of integration tests and the 71 tests in its documentation, in five suites on the bundle as a consumer takes it (`tests/adversarial.tcyr`, `tests/integration.tcyr`, `tests/invariants.tcyr`, `tests/roundtrip.tcyr` and `tests/documentation.tcyr`), with which all 343 tests, 25 benches and the example are accounted for; `docs/examples/basic.cyr`, whose output the gates compare with the accurate model's on three targets; the [migration guide](docs/guides/migration-2.0.md) and a new [getting-started guide](docs/guides/getting-started.md); and `scripts/doc_code.py`, which builds and runs every piece of Cyrius in the README and the guides, and holds the numbers they show to what they print.
- **M0 part 1, the scaffold** (`cyrius port`, toolchain 6.7.24): `cyrius.cyml` and its lock, the vendored stdlib leaves in `lib/`, the scaffold binary and its test, bench and fuzz stubs, and Cyrius CI and release workflows.
- ADRs 002–007: the port and its decisions, the divergence register, the two accuracy gates, correct rounding, JSON compatibility, and quadrature by hisab's 16-point rule, which supersedes ADR 001 for 2.0.0.
- `docs/benchmarks-rust-v-cyrius.md`, holding 1.0.1's recorded 25 benchmarks as the Rust column.
- **M0 part 2, the oracle's core** (`scripts/oracle/`): MPFR's correctly rounded functions, the golden row format, 1.0.1's facts frozen from its text, the corpus generator, a bit-exact model of hisab's quadrature rule, and the verifier of the math functions.
- **special** — `erfc`, correctly rounded, and the regularized incomplete gamma, within 0.67 ulp, copied from pramana 2.0.2 by script ([ADR 005](docs/adr/005-correct-rounding-and-rust-float-semantics.md)).
- hisab 3.6.0, the one git dependency ([ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md)).
- Probes P1, P2 and P7, with their records in `docs/development/port-parity.md`.
- **M6, Halofit and the angular functions**: `src/halofit.cyr`, Smith et al.'s (2003) nonlinear power with its Gaussian moments as whole integrals on one table of Δ² (R23); `src/angular.cyr`, Limber's C_l by the distances' march (R12), the Sachs-Wolfe effect, and the integrated one as a closed form that cancels nothing (R4); `src/halofit_data.cyr` and `src/angular_data.cyr`, generated ([ADR 003](docs/adr/003-port-divergences.md) rows 36, 38 and 41, [ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md)). C_l is refused where it diverges and 1.0.1 returns a number: for n_s from about 2.83 up, and where CPT92's growth fit has a pole below z_max (rows 50 and 51). It is right for a z_max from 1e-140 up, where 1.0.1 gives 0 below 1e-108 or so (row 52). power_spectrum.rs's last 16 tests are ported, and three benches have twins, all slower than 1.0.1: `halofit_nl` 685 µs (48), Limber's C_l 906 µs (10.7) and the integrated Sachs-Wolfe effect 1.11 µs (0.071) (`docs/benchmarks-rust-v-cyrius.md`).
- **R25, the distances of universes that loiter**: `brahmanda_comoving_distance` and what is built on it, `brahmanda_lookback_time`, `brahmanda_age_of_universe` and `brahmanda_stellar_mass_density` march in panels that narrow where E² nears 0 ([ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md), [ADR 003](docs/adr/003-port-divergences.md) rows 26, 27 and 37). For a closed or evolving cosmology whose expansion all but stopped, 1.0.1 is up to 1e-3 off in the tests' example. The age is now right for dark energy alone with w near −1, where 1.0.1 gives 138 Gyr for 233. A distance to z = 1 takes 2.8 µs, down from 9.9 and 0.86 times 1.0.1's; the age takes 45.9 µs, up from 24.2 (`docs/benchmarks-rust-v-cyrius.md`).
- **M5, the cosmic web and galaxies**: `src/cosmic_web.cyr`, classification by the tidal tensor and the Hessian, voids, the correlation function and the Minkowski functionals; `src/morphology.cyr`, Hubble types and `BrahmandaGalaxyProperties` with their JSON, Sersic's profile with b_n to the last place for every n (R13, R14), the scaling relations, and the star formation and stellar mass densities (R10); `src/morphology_data.cyr`, generated. 56 of the two files' 57 tests are ported, and five benches have twins (`docs/benchmarks-rust-v-cyrius.md`).
- **M4 part 2, SHAM, and M4's close**: `src/sham.cyr`, the Schechter stellar mass function, its cumulative count as the whole integral (R11), and subhalo abundance matching on the whole count of halos (R24, [ADR 003](docs/adr/003-port-divergences.md) row 49), where 1.0.1 stops at 10¹⁶ M☉ and is up to 9e-3 dex off in log M*. halo.rs's last seven tests are ported, and SHAM's bench has its twin: 101 ms, 6.1 times 1.0.1's (`docs/benchmarks-rust-v-cyrius.md`).
- **M4 part 1, halos**: `src/halo.cyr`, the NFW profile with R1's series near the centre ([ADR 003](docs/adr/003-port-divergences.md) row 29), the virial relations, `BrahmandaHaloProperties` with its JSON, the peak height and two accretion histories; `src/mass_function.cyr`, the mass functions of Press & Schechter, Sheth & Tormen and Tinker 2008 and three biases; `src/halo_data.cyr`, generated. halo.rs's 30 tests of them are ported, and five benches have twins: 37 ns to 847 µs, 7 to 16 times 1.0.1's (`docs/benchmarks-rust-v-cyrius.md`).
- **M3 part 2, σ(R), A_s and P(k), and M3's close**: `src/power.cyr`, σ(R, z) for the three filters and its logarithmic slope as whole integrals (R5, R6), the linear power spectrum, and A_s, kept per cosmology in a lock-free cache; `src/power_data.cyr`, generated. power_spectrum.rs's 15 tests of σ and P(k) and cosmology.rs's last three are ported, and three benches have twins: 425 µs, 411 µs and 740 ns, 11.6, 11.3 and 7 times 1.0.1's (`docs/benchmarks-rust-v-cyrius.md`). A number that is no filter, and an R below about 2e-308, are refused ([ADR 003](docs/adr/003-port-divergences.md) rows 6 and 48).
- **M3 part 1, the transfer functions**: `src/transfer.cyr`, Eisenstein & Hu's fits with and without the baryon wiggles at Fixsen's T_CMB (R17), Eq. 15's G(y) as R22's series of positive terms, and the primordial power; `src/transfer_data.cyr`, generated. power_spectrum.rs's 14 tests of the transfer functions are ported, three with the truth's reference values, and their two benches have twins: 363 ns and 3,465 ns, 6.1 and 10 times 1.0.1's (`docs/benchmarks-rust-v-cyrius.md`).
- **M2 part 2, the background, and M2's close**: `src/background.cyr`, E(z), CPL dark energy, CPT92's growth with R20's denominator, the growth rate as the fit differentiated (R3), the distances, the lookback time and the age by hisab's 16-point rule on P4's meshes (R8, R9; [ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md)), and `src/background_data.cyr`, generated. power_spectrum.rs's 42 tests of the background are ported, three of them with the truth's reference values, and its six benches have twins: 250 ns to 24.2 µs, 3 to 8.5 times 1.0.1's (`docs/benchmarks-rust-v-cyrius.md`).
- **M2 part 1, the cosmology record**: `src/cosmology.cyr`, `BrahmandaCosmology` with 1.0.1's validation and its messages, the Planck 2018 and WMAP9 presets at their sources' values ([ADR 003](docs/adr/003-port-divergences.md) rows 17–21), `_eq`, `_clone`, the filters' windows with the top hat's series to |x| = 2 (R2), and the JSON of `Cosmology` and `FilterFunction`; `src/cosmology_data.cyr`, generated. The golden replay calls functions now (`scripts/oracle/emit/physics.py` and its generated dispatcher), and cosmology.rs's 14 tests that need no A_s are ported.
- **M1 part 2, and M1's close**: `src/owned.cyr`, buffers whose refused allocation is a code; `src/error.cyr`, the `BRAHMANDA_ERR_*` codes, `BrahmandaError` with 1.0.1's Display text byte for byte, `brahmanda_require_finite`, `brahmanda_require_all_finite` and `brahmanda_ensure_finite`, and the constructors every module calls; `src/logging.cyr`, `brahmanda_log_init` and `brahmanda_log_init_with_level` on sakshi under `-D BRAHMANDA_LOGGING`, with 1.0.1's six error events; and `src/json.cyr`, the parts of the seven JSON codecs ([ADR 006](docs/adr/006-json-byte-compatible-with-1x.md)). Their divergences are [ADR 003](docs/adr/003-port-divergences.md) rows 42–47. M1's public surface is complete.
- **M1 part 1, the foundation's first modules**: `src/constants.cyr`, generated, with each published constant at its source's value ([ADR 003](docs/adr/003-port-divergences.md) rows 14–23); `src/mathx.cyr`, the correctly rounded primitives behind one name each, `powi` rounded once, and Rust's float rules ([ADR 005](docs/adr/005-correct-rounding-and-rust-float-semantics.md)); `src/numtext.cyr`; the first bundle, `dist/brahmanda.cyr`; and the golden replay, `tests/parity.tcyr`, 10,927 rows bit for bit on three targets.
- **M0 part 4d, the gates and the ledgers**: `scripts/gates.sh`, the whole gate run every milestone ends with; the surface parity, Rust test and upstream ledgers (`docs/development/rust-test-ledger.md`: 343 tests, 25 benches and the example, by milestone); probes P5 (1.x JSON documents read back byte for byte on three targets) and P6 (each bench's floor from its primitives' cost); and an independent `__float128` evaluation of every integral (`scripts/oracle/ref128.c`), which agrees with the truth to 7.4e-30 or better.
- **M0 part 4c, probe P4 over the rest, and K = 16**: truths and models of the cosmic web, galaxies, Halofit, the Sachs-Wolfe effects and Limber's C_l. The integrated Sachs-Wolfe effect, the stellar mass density, Limber's C_l, Sersic's b_n and Halofit's moments and R_nl are repaired in 2.0.0 ([ADR 003](docs/adr/003-port-divergences.md) rows 36–41); K = 16 ([ADR 004](docs/adr/004-two-gates-truth-and-bits.md)).
- **M0 part 4b, probe P4 over linear power and halos**: σ(R)'s truth as the whole integral, in Python and in C with MPFR (`truth/sigma.c`), and binary64 models of the transfer functions, P(k), σ, A_s and halo.rs. σ(R), its slope, A_s, NFW's mass, Schechter's count and Eisenstein & Hu's G(y) are repaired in 2.0.0 ([ADR 003](docs/adr/003-port-divergences.md) rows 29–34).
- **M0 part 4a, probe P4 over the background**: the truth gate's exact mathematics in 256-bit MPFR with a converging integrator, and binary64 models of the expansion, growth, distances, times and windows (`scripts/oracle/truth/`, `model/`, `truth_check.py`). The window's series, `growth_rate`, the distance and age integrals and the CPT92 denominator are repaired in 2.0.0 ([ADR 003](docs/adr/003-port-divergences.md) rows 24–28; the panels in [ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md)).
- **M0 part 3, probe P3**: the published sources of 1.0.1's constants, presets and fits, pinned by hash and read from their authors' LaTeX (`scripts/oracle/published.py`), and the audit against them (`scripts/oracle/constants.py`). Every fit coefficient is its paper's; 17 constants and preset values are not, and 2.0.0 takes the sources' values ([ADR 003](docs/adr/003-port-divergences.md) rows 14–23).

### Fixed

- **truth gate** — on a fresh checkout, as CI's always is, its workers could break each other's compile of `truth/sigma.c`, and the run failed at random. Each compiles under a name of its own now.
- **release workflow** — a release publishes the source tarball, the bundle with its dependency sidecar, and their checksums, in place of the scaffold binary. A tag with no section in this file is refused.
- **power** — A_s, σ(R) and its slope for n_s below about −2 (R26): up to 3e-11 off, relative, in M3's code, near the end of the range. For n_s of −1.5 and above, no bit has moved. 1.0.1's A_s is 59% too large at n_s = −2.8 ([ADR 003](docs/adr/003-port-divergences.md) row 32).

### Changed

- CI runs `scripts/gates.sh` whole, on the three targets, where it only built and ran the suites on x86_64. It runs the gate's six parts at once, each on a runner of its own.
- The Rust 1.0.1 crate moved to `rust-old/`, unchanged. It is the port's functional spec, read as text and never built.
- `CLAUDE.md`, `CONTRIBUTING.md`, the README, the roadmap and the architecture overview describe the port.

## [1.0.1] — 2026-12-13

P(-1) audit release: toolchain and dependency refresh, and a physics bug sweep. Every public signature is unchanged. Many numerical results change, because the fixed functions were wrong; see **Fixed**.

Each fix is pinned by a regression test against an independent stdlib-Python transcription of the cited paper (EH98, Smith+03 as in CAMB's `halofit_original`, Tinker+08/10, Wechsler+02, Sheth & van de Weygaert 04 / Jennings+13, Matsubara 03). The Python reproduces Planck 2018 sanity values: age 13.79 Gyr, χ(z=1) = 3401 Mpc, EH98 sound horizon 150 Mpc. A second, independent formula-by-formula review of the rewritten code against the papers found one problem (small-n Sersic b_n), which is fixed above.

### Changed

- **MSRV raised to 1.100** (edition 2024 remains the latest edition). The toolchain is stable 1.100.1. CI's MSRV job runs on 1.100.
- Dependencies set to their latest releases: serde 1.0.230, thiserror 2.0.21, tracing 0.1.44, tracing-subscriber 0.3.23. Dev-dependencies: criterion 0.8.2, serde_json 1.0.157.
- `hisab` 1.4.0 is now built with `default-features = false, features = ["calc"]`: brahmanda uses only its quadrature, so consumers no longer compile hisab's transforms, geometry and number-theory modules.
- **Tracing.** The `tracing` dependency was declared but never used. Every error is now built by a `#[cold]` helper in `error` that emits `warn!` for rejected inputs and `error!` for computational failures, as CONTRIBUTING.md asks. The expensive entry points (σ(R), Halofit, distances, ages, C_l, mass functions, voids, SHAM, stellar mass density) carry `#[instrument]` spans at `trace` level (`debug` for SHAM).
- **`Cosmology` deserialization validates.** It now reads the ten primary parameters and goes through `Cosmology::new`, so invalid parameters are rejected and `h0_si`, `rho_crit` and `omega_lambda` are always recomputed. Before, JSON with h < 0 or inconsistent derived fields deserialized as-is. The serialized form is unchanged, and 1.0.0 JSON still reads.
- `Cosmology::new` also rejects non-finite Ω_k, n_s, w₀, w_a and negative or non-finite Ω_r.
- `planck2018()` and `wmap9()` no longer go through `expect`. They build the struct directly, and a test checks that they pass `new`'s validation.
- `Cosmology::power_spectrum_amplitude` returns NaN, logged at `error!`, when the σ₈ integral cannot be formed (e.g. Ω_m = 0). Every P(k)-based function then returns an error. Before, it either panicked (`expect`) or silently used A_s = 1.
- `linear_power_spectrum`, `sigma_r`/`sigma_r_filter` and everything built on them (mass functions, biases, voids, Halofit) now use `growth_factor_w`, so w₀/w_a are honoured. For ΛCDM the change is < 10⁻³. The internal transfer function now uses the cosmology's `t_cmb`, which was previously unused; the public `transfer_function_eh*` keep 2.725 K.
- `transfer_function_eh` and `transfer_function_eh_wiggle` reject Ω_b < 0 and Ω_b > Ω_m. Functions defined on z > −1 reject z = −1 as `InvalidStructure`; before, it surfaced as a non-finite `Computation` error.
- `sersic_profile` rejects r < 0 with `InvalidGalaxy` (was a `Computation` error from NaN).
- `angular_power_spectrum_limber` no longer drops k > 100 h/Mpc. With the new z = z_max t² substitution the integrand vanishes smoothly at χ → 0, and the cutoff only added a discontinuity.
- `sham_stellar_mass` validates all its inputs. It errors (instead of clamping) when the halo mass is ≥ 10¹⁶ M_sun or the halo abundance is outside the Schechter search range. The docs state that `phi_star` must be per (Mpc/h)³ to match the halo densities.
- Docs: units section in `power_spectrum`; domain of the CPT92 growth fit (`growth_factor_w`, `growth_rate`: f(0) is ~3% below Linder's Ω_m^0.55, see roadmap); the Δ definitions of `virial_radius` (200c), `concentration_dutton_maccio` (200c, z = 0), Tinker (200m, z ≤ 2.5); return fraction of `stellar_mass_density`; flat-space caveat of the distances for Ω_k ≠ 0; CPT92 domain of `growth_rate`; Eulerian vs Lagrangian volume in `void_abundance_svdw`.
- CI: actions updated to `checkout` v7, `codecov-action` v7, `upload-artifact` v7, `download-artifact` v8, `action-gh-release` v3. Added `Swatinem/rust-cache`, `llvm-tools-preview` for coverage, and `fail-fast: false` on the test matrix.
- cargo-deny: `unused-allowed-license = "allow"`, so the permissive allow-list no longer warns for licenses no current dependency uses.
- Removed the redundant `package.homepage`, which cargo 1.100 lints because it equals `repository`.
- SECURITY.md lists 1.0.x as supported (it still listed only 0.1.x).

### Fixed

- **EH98 no-wiggle transfer function** (`transfer_function_eh`, and with it every P(k), σ(R), mass function and bias). The sound horizon was a made-up expression (3,680 Mpc/h instead of Eq. 26's 150 Mpc), α_Γ used ln(ω_b/ω_m) instead of ln(431 ω_m) and ln(22.3 ω_m) (Eq. 31), and T₀(q) was the BBKS form instead of EH98's L₀/(L₀ + C₀q²) (Eq. 29). T(k) was 5% high at k = 0.01 h/Mpc, 45% at 0.1 and 63% at 1. Now matches the paper to 10⁻¹².
- **EH98 BAO transfer function** (`transfer_function_eh_wiggle`):
  - k was used in h/Mpc against EH98's Mpc⁻¹ scales (k_eq, s, k_silk).
  - The second CDM term used T̃₀(k, α_c, 1) instead of T̃₀(k, α_c, β_c).
  - G(y) used z_eq/z_d instead of (1 + z_eq)/(1 + z_d).
  - It was 13% low at k = 0.01 h/Mpc and 50% low at k = 1. It now tracks the no-wiggle fit within ±6% everywhere, as BAO should.
  - Ω_b = 0 now returns the pure-CDM limit instead of an error.
- **Halofit** (`halofit_nl`), rewritten to Smith et al. (2003) Appendix C as in CAMB's `halofit_original`:
  - R_nl is now found with the Gaussian filter (it used the top-hat).
  - The spectral curvature C replaces the n_eff³ and n_eff⁵ terms that stood in its place in a_n, b_n and c_n.
  - Added the missing γ_n, f₁,₂,₃(Ω_m) and μ_n/y, ν_n/y² terms.
  - Δ²_L(k) is now exact; it was approximated by σ²(1/k).
  - Results: Δ²_NL(k = 1 h/Mpc, z = 0) was 1.09×10⁶ and is now 18.56; at z = 1 it was 2.1×10¹⁰ and is now 3.66.
  - When the field is linear down to R = 0.01 Mpc/h, it returns Δ²_L.
- **σ(R) quadrature.** Adaptive Simpson ran at an absolute tolerance of 10⁻⁸ on an integrand of order 10⁻⁵, so it could accept a coarse estimate after a few evaluations: σ(30 Mpc/h) was 13% low and the σ₈ normalization 0.4% off. σ², its slope and the normalization now use composite 5-point Gauss-Legendre in ln k from hisab, with 16 panels per e-fold. That is accurate to ≤ 3×10⁻⁸ in σ² for 0.01 ≤ R ≤ 30 Mpc/h ([ADR 001](docs/adr/001-sigma-quadrature.md)). Adaptive Simpson at a 10⁻⁷ relative tolerance reached only 1.5×10⁻⁶ at the same cost. σ(8) = σ₈ to 10⁻¹².
- **σ(R) k range**: the integral now runs to k = 200/R, where the top-hat tail is below 10⁻⁸ of σ². It stopped at k = 100 h/Mpc, which truncated σ(R ≲ 0.5 Mpc/h).
- **Top-hat window** (`FilterFunction::window`): the series branch now covers |x| < 0.1 and runs to x⁸. The closed form loses digits to cancellation (relative error 3×10⁻⁴ at x = 10⁻⁶, where the old branch switched).
- **Sharp-k σ(R)**: the window is no longer evaluated at its own cutoff, where rounding gives W(1 + ε) = 0.
- **Mass functions and void abundance**: d ln σ/d ln R now comes from its own integral (∫Δ² 2WW′x d ln k) instead of a finite difference of two σ values, which amplified quadrature noise. A Press-Schechter mass-conservation test checks the Jacobian to 10⁻⁵.
- **Tinker et al. (2008) mass function** (`tinker08_dndlnm`): α in b ∝ (1+z)^−α used (z/2.3)² + 1 where the paper has Δ/75, and lacked the ^1.2. α was ≈ 10⁻¹⁰ instead of 0.0107 (Δ = 200).
- **Tinker et al. (2010) bias** (`bias_tinker10`): a = 0.378 and A = 1.005 replaced by the Table 2 values for Δ = 200 (a = 0.1325, A = 1.00006, C = 0.2652). Bias was 11% high at ν = 0.5.
- **Wechsler et al. (2002) accretion rate** (`accretion_rate_from_concentration`): it returned c/4.1, the inverse of the paper's relation. Now α = 2a_c = 8.2/c, so more concentrated halos grow more slowly today.
- **Void size function** (`void_abundance_svdw`): it returned an unnormalized multiplicity times an ad-hoc exp(−δ_c²/2σ²) factor, and the documented formula did not match the code. It now implements Sheth & van de Weygaert (2004) in the form of Jennings, Li & Hu (2013): the two-barrier first-crossing distribution, r = 1.7 r_L, dn/d ln r = f/V(r_L) |d ln σ/d ln r_L|, in h³/Mpc³. dn/d ln r(10 Mpc/h) was 2.0×10⁻⁸ and is now 3.8×10⁻⁵.
- **Hessian morphology** (`classify_hessian_morphology`): a slightly positive small eigenvalue made filaments and walls `Background` (e.g. [−10, −8, +0.1]). Only the large eigenvalues now have to be negative.
- **Minkowski functionals** (`minkowski_functionals`): V₁–V₃ used the wrong normalization (V₁ −13%, V₂ +50%, V₃ ×3.5). They now follow Matsubara (2003) with λ = σ₁/(√3σ₀), and V₃ equals minus the Hamilton-Gott-Weinberg genus density.
- **erfc**: the absolute-error A&S 7.1.26 form became a 28-term Chebyshev expansion (NR3), with relative error < 2×10⁻¹³. It is used by V₀.
- **Integrated Sachs-Wolfe** (`integrated_sachs_wolfe`): the integrand had a spurious E(z) factor. It is now the exact linear-theory result 2[Φ(z_min) − Φ(z_max)] with Φ ∝ (1+z)D(z), in units of Φ₀; it is exactly zero in EdS.
- **Limber C_l** (`angular_power_spectrum_limber`):
  - It used an unnormalized P(k) (no A_s) in (Mpc/h)³ against distances in Mpc. It is now dimensionless C_l with P_lin in Mpc³ and W(χ) = 1/χ_max (documented).
  - The z = z_max t² substitution fixes slow convergence at z → 0.
  - It agrees with an independent per-node quadrature to 10⁻⁶.
- **Comoving distance** at high z: it used 200 Simpson panels in linear z, 1.7% high at z = 1100. It now integrates in ln(1+z), within 10⁻⁸.
- **Age of the universe**: it returned 0 for z ≥ 2000 and dropped the time before z = 2000. It now integrates over √a from the Big Bang. age(z) + t_lb(z) = age(0) holds to 10⁻⁸, also for w₀w_a with curvature.
- **Growth rate** (`growth_rate`): the finite difference clamped z ≥ 0, so f(−1 < z < 0) was a one-sided secant at the wrong point. It is now a central difference in ln a.
- **Sersic b_n** (`sersic_profile`): b_n is now solved exactly from γ(2n, b) = Γ(2n)/2 for n < 1, by Newton iteration with a Lanczos ln Γ, to ≈ 10⁻¹⁵. For n ≥ 1 it uses the Ciotti & Bertin (1999) series with the added 46/(25515n²) term, to ≤ 4×10⁻⁶. The b_n error fell from 1.1×10⁻³ to 5×10⁻⁷ at n = 1 and from 1% to 10⁻¹⁵ at n = 0.5. For 0.04 < n < 0.13 the old formula was negative, which made the profile rise outward.
- **Age for a pure-Λ past**: with Ω_m = Ω_r = Ω_k = 0 and w₀ + w_a ≤ −1 the age is infinite. `age_of_universe` now returns an error instead of a finite number.
- `bench-history.sh` computed nanoseconds with `bc`, which is often absent; µs and ms results were then written to `time_ns` unconverted. It now uses `awk`, and the affected rows of the 2026-12-14 baseline are corrected.

### Added

- Reference-value regression tests for every fix above, plus invariants:
  - σ(R) monotonicity and σ ∝ D(z).
  - Halofit above linear past k_nl.
  - Etherington duality.
  - EdS ISW = 0.
  - Press-Schechter mass conservation.
  - Minkowski parity.
  - Lagrangian void volume fraction < 1.
  - Ω_m = 0 failing fast.
  - Poison and extreme inputs for every rewritten function.
  - Serde compatibility with 1.0.0 JSON.
- Benchmarks for the integration-heavy paths: σ(R), the cold σ₈ normalization, Halofit, C_l, ISW, distances and ages, mass functions, biases, voids, SHAM, growth rate, BAO transfer function, Hessian and Minkowski functions. The extended 1.0.0 baseline is recorded in `bench-history.csv`.
- Public constant `cosmic_web::VOID_EXPANSION` (1.7).

### Performance

Measured as an A/B within one binary that links the published `brahmanda` 1.0.0 and this release, so both run under the same compiler (rustc 1.100.1) and criterion 0.8.2 (Planck 2018, A_s cache warm except where noted). The in-repo `bench-history.sh` before/after runs are in `bench-history.csv` and `BENCHMARKS.md`.

| Benchmark | 1.0.0 | 1.0.1 | Change |
|---|---:|---:|---|
| `integrated_sachs_wolfe` (0 → 2) | 127.5 µs | 71 ns | −99.9%: closed form replaces 600 growth-factor quadrature points |
| `angular_power_spectrum_limber` (l = 100) | 2.73 ms | 10.8 µs | −99.6%: χ accumulated along the grid instead of one χ integral per node |
| `age_of_universe` | 34.2 µs | 2.9 µs | −92%: √a integral, 801 instead of 1,800 E(z) evaluations |
| `halofit_nl` | 169 µs | 48 µs | −71%: one transfer-function table, Newton for R_nl |
| `lookback_time` | 11.4 µs | 3.3 µs | −71% |
| `comoving_distance` | 8.9 µs | 3.3 µs | −63%: shared Simpson endpoints, ΛCDM fast path in E(z) |
| `growth_rate` | 139 ns | 59 ns | −58% |
| `stellar_mass_density` | 25.1 µs | 13.0 µs | −48% |
| `growth_factor_w` | 60 ns | 37 ns | −39% |
| `transfer_function_eh` | 72 ns | 52 ns | −27% |
| `linear_power_spectrum` | 119 ns | 115 ns | −3% |
| `transfer_function_eh_wiggle` | 340 ns | 344 ns | +1% |
| `sersic_profile` (n = 4) | 21.9 ns | 22.3 ns | +2%; n < 1 now solves b_n exactly (~1 µs) |
| `classify_hessian_morphology` | 4.3 ns | 6.5 ns | +51%: sign-aware sort |
| `minkowski_functionals` | 25 ns | 73 ns | +187%: 28-term erfc, ~10⁶× more accurate in the tail |
| `sigma_r` | 2.7 µs | 36 µs | ×13: 1.0.0 stopped after ~50 evaluations (13% error at R = 30) |
| `power_spectrum_amplitude` (cold) | 2.6 µs | 36 µs | ×14: same quadrature, once per `Cosmology` |
| `bias_tinker10` | 3.6 µs | 39 µs | ×11: one σ(R) |
| `press_schechter_dndlnm`, `tinker08_dndlnm` | 10.7 µs | 81 µs | ×7.5: σ + slope integrals; 1.0.0 used three inaccurate σ |
| `void_abundance_svdw` | 1.4 µs | 77 µs | ×54: 1.0.0 skipped the slope and normalization |
| `sham_stellar_mass` | 4.0 ms | 16.6 ms | ×4.1: 201 mass-function evaluations (was 300) |

The slowdowns are the price of σ(R) being correct: an accurate σ integral needs ~1,000 integrand evaluations. Adaptive Simpson tuned to the same accuracy was slower (σ 43 µs, mass functions 139 µs, SHAM 41 ms); see [ADR 001](docs/adr/001-sigma-quadrature.md). Tabulating σ(R) per `Cosmology` (roadmap) would recover the speed for callers that evaluate many masses.

## 1.0.0 — 2026-03-31


### Added

- **`Cosmology` struct** — central parameter object with presets (`planck2018()`, `wmap9()`)
- **`FilterFunction` enum** — TopHat, Gaussian, SharpK window functions for σ(R)
- **`linear_power_spectrum(k, z, cosmo)`** — properly σ₈-normalized matter power spectrum
- **`sigma_r_filter(r, z, cosmo, filter)`** — exact σ(R) with configurable window function
- `angular_diameter_distance` — d_A(z) = χ(z)/(1+z)
- `comoving_volume_element` — dV/(dz dΩ) for survey volume calculations
- `lookback_time` — time elapsed since redshift z (Gyr)
- `age_of_universe` — cosmic age at redshift z (Gyr)
- `growth_rate` — f(z) = d ln D / d ln a, via numerical differentiation
- `tinker08_dndlnm` — Tinker et al. (2008) calibrated halo mass function (Δ=200)
- `bias_tinker10` — Tinker et al. (2010) calibrated halo bias (Δ=200)
- `Display` implementations for `HubbleType`, `WebEnvironment`, `HessianMorphology`
- `PartialEq` derives for `GalaxyProperties` and `HaloProperties`
- GitHub Actions CI workflow (fmt, clippy, test, deny, MSRV check)
- Benchmark runner script (`scripts/bench-history.sh`)
- 267 tests (140 unit + 56 integration + 71 doc)

### Changed

- **BREAKING**: All public functions now take `&Cosmology` instead of individual cosmological parameters
- **BREAKING**: `sigma_r` now uses exact adaptive Simpson integration of P(k)·W²(kR) instead of power-law approximation
- **BREAKING**: `constants.rs` no longer exports cosmological parameters (Ω_m, σ₈, etc.) — use `Cosmology` struct
- `hubble_parameter_ratio` now includes radiation density Ω_r(1+z)⁴ and curvature Ω_k(1+z)²
- Mass function dlnσ/dlnM computed via exact finite-difference of σ(R) instead of power-law
- `power_spectrum_amplitude()` cached via `OnceLock` for A_s normalization (computed once per Cosmology)
- `classify_hessian_morphology` eigenvalue sort uses `total_cmp()` and fixed-size array

### Fixed

- Unresolved rustdoc link `[Mpc]` in `distance_modulus` doc comment

## 0.1.0 — 2026-03-31

### Added

- `morphology` — Galaxy classification (Hubble types), Sersic profiles, Faber-Jackson, Tully-Fisher,
  mass-metallicity relation (Tremonti 2004 + z evolution), Madau-Dickinson SFR, stellar mass density
- `halo` — NFW dark matter halo profiles, virial radius, concentration-mass (Dutton & Maccio 2014),
  circular velocity, Press-Schechter & Sheth-Tormen mass functions, Mo & White / ST bias,
  mass accretion history (Wechsler, McBride), subhalo abundance matching (SHAM)
- `cosmic_web` — Tidal tensor classification (node/filament/sheet/void), density contrast,
  correlation function, HSW void profile, void excursion set (Sheth & van de Weygaert 2004),
  Hessian morphology, filamentarity, Minkowski functionals
- `power_spectrum` — Eisenstein-Hu transfer function (no-wiggle + BAO), growth factor (ΛCDM + w₀w_a),
  σ(R), dark energy EoS (CPL), comoving/luminosity distance, distance modulus, angular C_l (Limber),
  Halofit nonlinear P(k), Sachs-Wolfe (ordinary + ISW)
- `constants` — Planck 2018 cosmological parameters, physical constants (SI)
- `error` — `BrahmandaError` with input/output validation helpers
- Integration tests, criterion benchmarks, runnable example
