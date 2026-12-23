# brahmanda — Current State

> Refreshed every milestone part. `CLAUDE.md` is preferences, process and procedures (durable); this file is **state**
> (volatile).

## Version

**2.1.0**, set 2026-12-22 on the maintainer's word; the tag is the maintainer's. 2.0.1 was released the same day (`2b4d445`), after 2.0.0 (`9717f99`). The Rust
crate 1.0.1 (tag `1.0.1`, commit affa1b5, crates.io 2026-12-14) is the last Rust release and the port's functional spec.

## Port progress

The plan of record is [`brahmanda-port-plan.md`](brahmanda-port-plan.md); its decisions D1–D20 are in
[ADR 002](../adr/002-cyrius-port-rust-spec-accuracy-reference.md).

| Part | Status |
|---|---|
| M0 step 0: the start gate, hisab 3.6.0 | passed 2026-12-21 (plan §5) |
| M0 part 1: the scaffold, the documents, ADRs 002–007 | done 2026-12-21 (b39ed14) |
| M0 part 2: the oracle core (`mpfr_ref`, `golden`, `rustsrc`, `spec_facts`, `gen`, `literals`, `cr_verify`, `targets`); P1, P2, P7 | done 2026-12-21 (aa03bc8) |
| M0 part 3: P3, every constant, preset and fit coefficient against its published source | done 2026-12-21, decisions accepted (45685f6) |
| M0 part 4a: the truth and model machinery; P4 over the background and the windows | done 2026-12-21 |
| M0 part 4b: P4 over linear power and halos | done 2026-12-21 (ae71a41, and the n_s decision after it) |
| M0 part 4c: P4 over the web, galaxies, Halofit and the angular functions; K = 16 | done 2026-12-21 (4711602) |
| M0 part 4d: P5, P6, the `__float128` reference, `gates.sh` and the ledgers | done 2026-12-21 (b7df262). **M0 is complete** |
| M1 part 1: the constants, the math primitives, a number's text; the first bundle; the golden replay | done 2026-12-21 (4861884) |
| M1 part 2: owned buffers, the errors with Rust's text, the JSON parts, logging; M1's close | done 2026-12-21 (`0996f57`). **M1 is complete** |
| M2 part 1: the cosmology record, its presets, filters and JSON; the function rows' machinery | done 2026-12-21 (`4a9cf70`) |
| M2 part 2: E(z), dark energy, growth, distances and times; M2's close | done 2026-12-21 (`223f559`). **M2 is complete** |
| M3 part 1: Eisenstein & Hu's transfer functions and the primordial power | done 2026-12-21 (`c8c3567`) |
| M3 part 2: σ(R) and its slope, A_s and its cache, P(k); M3's close | done 2026-12-21 (`8fb7559`, `0e0707a`). **M3 is complete** |
| M4 part 1: the NFW profile, virial relations, `HaloProperties`, mass functions, biases, accretion | done 2026-12-21 (`b0d1eb3`) |
| M4 part 2: the Schechter function and SHAM; M4's close | done 2026-12-21 (`386c0bb`). **M4 is complete** |
| M5 Web and galaxies: classification, voids, Minkowski functionals; Sersic, scaling relations, star formation | done 2026-12-21 (`0b2b048`). **M5 is complete** |
| R25: the distances' and times' panels for loitering cosmologies, found by M5 | done 2026-12-21 (`8b4d472`) |
| M6 Nonlinear and angular: Halofit, Limber, Sachs-Wolfe; and R26, steep spectra | done 2026-12-22 (`ca51c6b`). **M6 is complete** |
| M7 Release: the integration and doc tests, the example, the guides, the workflows | done 2026-12-22 (`493998f`); `VERSION` 2.0.0 the same day. **M7 is complete, and with it the port** |

**P3 and P4 report to the maintainer before any module is written** (plan §5).

### 2.1.0 part 4, 2026-12-22: the guide's corrections and the release's text

- **φ\*** ([getting started](../guides/getting-started.md), `src/sham.cyr`): a paper's is divided by the cube of *its* h, not the cosmology's, and the answer is in the
  paper's masses. By the port, for φ* = 0.004 Mpc⁻³, log M*₀ = 10.65, α = −1.2 and a paper's 0.7, Planck's 0.674 puts log M* 0.12 too high for a halo of 1e11 M☉, 0.05
  for 1e12, 0.02 for 1e13 and 0.01 for 1e14. The guide has the case as code, which the gate builds and runs.
- **Tremonti's fit** is for 8.5 < log M* < 11.5, as the paper says after its Eq. 3, and the guide says so now too.
- **Tinker's fit** is for 0.25 ≲ 1/σ ≲ 2.5 too (their §4), which neither the guide nor the comment said: by Planck's cosmology that leaves out 1e15 M☉ at z = 1.
- **The core** is 2.0.1's: of its sources only two comments have changed, and of its rows none.
- **The release's text** names `falak.cyr` and `tara.cyr` with their tags, read from `cyrius.cyml`: a bridge's bundle with no feature of its name there, or a library with no tag, stops the release.
- **A rehearsal** in a scratch clone, with a cache of its own: `VERSION` 2.1.0 changes one line in each of the three bundles; the tag passes the release's steps up to the upload; and
  two projects that name that tag, one with the core alone and one with both bridges, print what the examples expect. The first has neither falak nor tara in its `lib/`.
- **The review**: two readers and two sceptics, seven findings. One mattered: the guide's new rule on ln 10 would have had the usual φ* divided by it, 0.42 dex off for its own case. Six are
  repaired and one fell: GitHub does turn a CHANGELOG's relative links into the tag's, by the text of 2.0.1's release. A reader more found nothing in the repairs.
- **The gate**: every gate passed, its six parts in three copies of the tree at once (29, 54 and 5 steps, 761 s for the longest) on a busy host, with nothing skipped: the 23 suites on ELF, with
  bounds, with logging, on aarch64 under qemu and as PE under wine, and the truth gate at 98 cases and 9,071 rows. It passed whole again
  with `VERSION` 2.1.0 (1,203 s, the host being busier), as did the rehearsal.

### 2.1.0 part 3, 2026-12-22: `stellar`, the bridge to tara

- **What it is** ([ADR 010](../adr/010-stellar-bridge.md), [guide](../guides/bridges.md)): the mass of the stars that leave the main sequence at z in a population born
  at z_form, and the redshift at which a star that dies at z was born. `src/stellar.cyr`, two functions and no record, in a bundle of its own. The core's sources,
  bundle and golden rows are as they were.
- **The truth gate** has five cases more, 98. Over two draws of 600 rows none is past K = 16: 2.2 for a turnoff and 2.9 for a birth, and 2.5 and 6.7 where the
  expansion loiters or dark energy all but stops the clock.
- **The bits**: 2,266 golden rows on the three targets, and 18,128 fresh ones on x86_64 with no difference. 515 of them hold tara itself: both lives of 515 stars, by tara's own reference model, run from the tag that
  `cyrius.cyml` names (`scripts/oracle/tara_lives.py`). With a checkout of tara beside this one the gate works them out again.
- **49 planted faults** are each caught: 48 by the golden rows, 35 of those by the suite's own checks or the fuzz harness too, and one by the suite alone. 600,000 random
  calls broke no property.
- **The review**: four readers and four sceptics, 22 findings. All stood, whole or in part, and are repaired. Two were wrong results, neither in a universe like ours: a
  birth past z = 1e158, in a universe of dark energy alone, came out wrong with success; and steep dark energy (w₀ above some 25) at a small z took both answers past K, by
  up to some 60 units, through the rounding of the 1/(1 + z) that they start from. The rest were sentences that said too much and checks that let a fault by: a refusal was
  held to nothing but the model's own, and is now held to the core's times and tara's lives by the fuzz harness.
- **The repairs' review**, two readers more: no wrong answer, and 7 findings in the checks and the wording, all repaired.
- **Left in the core**: `brahmanda_age_of_universe` starts from the same rounding, and is up to some 60 units off there. It is on the [roadmap](roadmap.md), since its bits
  would move.
- **A consumer's project** with the guide's manifest prints the example's output. Without its own tara it does not build.
- **The gate**: every gate passed, its six parts in three copies of the tree at once (29, 54 and 5 steps, 637 s for the longest) on a busy host, with
  nothing skipped: the 23 suites on ELF, with bounds, with logging, on aarch64 under qemu and as PE under wine, and the truth gate at 98 cases and 9,071 rows.

### 2.1.0 part 2, 2026-12-22: `orbital`, the bridge to falak

- **What it is** ([ADR 009](../adr/009-orbital-bridge.md), [guide](../guides/bridges.md)): an NFW halo's pull, and dark energy's push, for falak's integrator.
  `src/orbital.cyr`, one record and two functions, in a bundle of its own. The core's sources, bundle and golden rows are as they were.
- **The truth gate** has three cases more, 93. Over two draws of 10,000 rows (5,000 for a step) none is past K = 16: 2.7 for the record, 2.5 for a pull, 1.9
  for a step of falak's.
- **The bits**: 1,550 golden rows, whole runs by falak among them, on the three targets; and 62,000 fresh ones on x86_64 with no difference.
- **Whole orbits** end where the exact ones do (`tests/orbital_truth.cyr`, at 256 bits), and halving the step cuts the error by 16 where no edge is crossed.
- **Two papers on Leo I** ([published.py](../../scripts/oracle/published.py)): four speeds of escape, within 3 km/s; what the edge changes in Sohn et al.'s, 49 to 58 km/s where they have 45 to 55; and three last pericentres, inside the paper's errors.
- **19 planted faults** are each caught, all but one of them without the golden rows too: a pull that writes over the velocity it was given.
- **The review**: four readers and four sceptics, 16 findings. 14 stood, whole or in part, and are repaired. None was a wrong pull or orbit from a real halo. What they changed: a concentration
  whose square underflows (below 1e-154) took the mass wrong; the guide promised too much of the step near the centre and of dark energy; the example left z out; and
  two checks passed for the wrong reason (the gate's for a bridge's rows, and the sweep's).
- **A consumer's project** with the guide's manifest prints the example's output. Without its own falak it does not build.
- **The repairs' review**, two readers more: nothing in the bridge, and 6 findings in the checks and the guide, all repaired. The gate itself found one: the self-test
  that changes each published number by a digit did not follow the two new papers into the bridge's table. It does now, 541 numbers.
- **The gate**: every gate passed, its six parts in three copies of the tree at once (28, 47 and 5 steps, 645 s for the longest) on a busy host,
  with nothing skipped: the 22 suites on ELF, with bounds, with logging, on aarch64 under qemu and as PE under wine, and the truth gate at 93 cases and 9,023 rows.

### 2.0.1, 2026-12-22: the audit of 2.0.0 and its repairs

- **The record** is in [`docs/audit/2026-12-22-audit.md`](../audit/2026-12-22-audit.md): 63 findings by seven readers, each tried by a sceptic. 60 stood whole, 3 in part.
  The repairs were reviewed the same way, by four more: 23 findings, each repaired or, where the code was right, its record.
- **The one that matters**: the growth fit counted curvature as dark energy, in 1.0.1 and 2.0.0 (R27, ADR 003 row 53). The truth had been written from the
  same reading, so the gate agreed. The growth equation is a probe now, `scripts/probes/audit_growth.py`.
- **R28 to R35** (port plan §3.3, ADR 003 rows 54 to 65): the march beside a zero of E² and through a hump of dark energy, the wiggle fit for little matter,
  Sersic's profile, eigenvalues in SI units, star formation at far z, Schechter's count, and σ(R)'s range at both ends of matter and radius.
- **New refusals**, each where a number had meant nothing: D(z) past the fit's pole, a z beyond a bounce, derived fields that are not finite, σ(R) for R
  above 1e50, the age from z ≈ 1e140, accretion at z ≤ −1.
- **Speed**: the mass functions, the void count and SHAM take 46 to 47 % less time, Halofit 16 % ([benchmarks](../benchmarks-rust-v-cyrius.md#201-against-200)).
- **The golden replay** is at 29,723 rows on the three targets, and the truth gate at 90 cases.
- **The sweeps**: 92,465 rows drawn anew or hostile before the last repair and 79,279 after it, port against model, with no difference.
- **The gate**: every gate passed, 65 steps in 644 s on a busy host, with nothing skipped: the 21 suites on ELF, with bounds, on aarch64 under qemu and as PE
  under wine, and the truth gate at 90 cases and 8,523 rows, none past K = 16.

### The gate in six parts, 2026-12-22

- **Why**: CI's first whole gate took 24 min 8 s on a runner's four CPUs, and its log said nothing for 13 of them: on so few cores the truth gate
  held the one place for side steps, and a step was printed only when it had ended.
- **Now** `scripts/gates.sh` has six parts, which CI runs at once, each on a runner of its own: `reference`, `truth-1`, `truth-2`, `suites`, `foreign`
  and `last`. With no argument it is the whole run, as before. `reference` fails if ci.yml does not name every part. A step says when it starts,
  and one that takes more than 25 minutes is ended and named.
- **Times**, in a copy of the runner (Ubuntu 26.04, its qemu, wine and MPFR, four CPUs): 229 to 337 s a part on a busy host, where the old gate took
  1,391 s. GitHub has not run it yet.
- **Found**: on a fresh checkout the truth gate's workers compiled `truth/sigma.c` into one file, and could break each other's. Started together they
  did in 12 of 12 tries, and in one run of the gate; with a name each, in none of 40.
- **New checks**: `truth_check.py --engines` holds `truth/sigma.c` to the Python it was written from, on 18 integrals: 1.7e-67 apart at worst. The two
  Limber cases get the 8 rows the gate asks for, where they had 6: 7,778 rows in all.
- **The corpus** is drawn and worked out in even shares: 86 s where it took 125, on four full cores. Every file is the same to the byte.
- **The gate**: every gate passed, 61 steps in 860 s on eight cores of a busy host, with nothing skipped. The parts have the same steps between
  them, the truth gate's in two halves.

### M7, 2026-12-22: the release

- **The tests**: 1.0.1's 74 integration tests and 71 doc tests, in five suites on the bundle as a consumer takes it: `tests/adversarial.tcyr` (262
  assertions), `integration.tcyr` (20), `invariants.tcyr` (115), `roundtrip.tcyr` (45) and `documentation.tcyr` (89). The ledger is at 369 of 369:
  343 tests, 25 benches and the example. No port code changed in M7.
- **The example**, `docs/examples/basic.cyr`: its output is the model's on three targets (`scripts/oracle/emit/examples.py`).
- **The guides**: the [migration guide](../guides/migration-2.0.md), a new [getting-started guide](../guides/getting-started.md), and the README.
  `scripts/doc_code.py` builds and runs their nine pieces of Cyrius, and holds a number in a comment to what is printed.
- **How far results move** from 1.0.1's: `scripts/probes/m7_moved.py`, recorded in [port-parity.md](port-parity.md).
- **The gate asks for completeness** now: every test accounted for, every public item carried (156 of 156), and every literal of 1.0.1's in the
  port or in `scripts/literals.py`'s table of the 71 replaced, each with its reason. A missing example, guide checker or bundle fails, where
  it was skipped while the port was under way.
- **The workflows**: CI runs `scripts/gates.sh` whole. A release publishes the source, the bundle with its sidecar, and their checksums, and is
  refused without a CHANGELOG section. CI's first whole run on GitHub passed (`403f7b8`); no release has run yet.
- **The gate**: every gate passed, 60 steps in 674 s, and in 1,281 s on four cores, as a GitHub runner has, with nothing skipped: the 21 suites on ELF, with bounds, on aarch64 under qemu and as PE
  under wine, and with logging; the truth gate's 7,774 rows in 76 cases within K = 16; and coverage 97 of 97.

### M6, 2026-12-22: M6 is complete, and with it the surface

- **`src/halofit.cyr`**: Smith et al.'s (2003) Δ²_NL(k, z), its three Gaussian moments as whole integrals over one table of Δ² (R23), and
  the search for R_nl.
- **`src/angular.cyr`**: Limber's C_l, the Sachs-Wolfe effect and the integrated one. `src/halofit_data.cyr` and `src/angular_data.cyr` are
  generated.
- **Two of P4's rules replaced**, on more cosmologies than P4 had ([port-parity.md](port-parity.md), `scripts/probes/m6_meshes.py`): the
  integrated effect (R4) is a closed form that cancels nothing, and Limber (R12) takes the distances' march.
- **Refused, where 1.0.1 returns a number** ([ADR 003](../adr/003-port-divergences.md) rows 50 to 52): C_l for n_s from about 2.83 up, since
  the integral diverges from 3; and C_l across a pole of CPT92's growth fit, then at Ω_m(z) = 222.8 (2.0.1 moves it, row 53), which only a universe that all but stops
  expanding reaches. A z_max under some 1e-140 is refused too; from 1e-112 down 1.0.1 gives 0, where C_l is 0.045.
- **R26, found and settled**: A_s and σ(R), committed in M3, were past K = 16 for n_s below about −2.1, by up to 3e-11, relative. The truth
  gate had drawn n_s from −1 up. For n_s of −1.5 and above no bit has moved. Five new truth cases draw n_s from −2.8 to −1: 1.6 at worst.
  From about −2.9 to −3 the truth's own integral does not converge. There the port is held to the model's bits, and the model's S₀, which
  is σ² under another window, to a finer mesh, at 2.
- **The truth gate**: 76 cases, 7,774 rows, all within K = 16. In longer runs the integrated effect is at 3.9 at worst
  over 399 rows, C_l at 2.3 over 24, and Halofit at 2.6 over 10.
- **The golden replay** is at 28,511 rows on the three targets, `halofit` 102 and `angular` 396 of them.
- **The tests**: power_spectrum.rs's last 16, in `tests/halofit.tcyr` (30 assertions) and `tests/angular.tcyr` (37); and a fuzz harness,
  `tests/spectra.fcyr`, of 38,302 calls.
- **The benches**: `halofit_nl` 685 µs, C_l 906 µs and the integrated effect 1.11 µs: 14, 85 and 16 times 1.0.1's. Speed is not gated.
- **Planted faults**: 57, 48 caught at once. Five more are, since a test or golden rows were added for them. Two were in closed terms of S₁ and
  S₂ too small to matter, which went, and one in a test for a denormal T(k), which cannot occur, and went too. The one left, n_s = −1.5 itself taken for steep in Halofit, gave the same bits on nine spectra.
- **The gate**: every gate passed, 52 steps in 619 s on a busy host: the sixteen suites on ELF, with bounds, on aarch64 under qemu and as PE
  under wine, and with logging; and coverage 97 of 97.

### R25, 2026-12-21: distances in a universe that loiters

- **What was wrong**: M2's panels for the distances, the lookback time and the age were fixed. Where a closed or evolving cosmology all but
  stops expanding, E² dips towards 0, and no fixed panel is narrow enough there. In the tests' example (Ω_m = 0.05, Ω_k = −0.274391)
  χ(10) came out 4.3% low. Planck's and WMAP's cosmologies were not affected.
- **`_brahmanda_march`** (`src/background.cyr`): hisab's rule in panels that halve until ln E² bends little enough over each, from E²'s own
  terms ([ADR 007](../adr/007-quadrature-by-hisabs-rule.md)). The distances, both times and the stellar mass density use it.
- **The age**: M5 had not swept its mesh, and it had the same fault. Its integrand is over a²E² now, which holds from z = 0 to 1e140 (this said 1e154, which the audit refuted), and
  dark energy alone gets its tail in closed form: 1.0.1 gives 138 Gyr for w = −0.96, where the age is 233.
- **The truth gate** has five new cases: four that loiter, at 0.6 or less over 33 to 41 rows each, and the age at the ends of its range,
  at 2.4 over 120. K is 16. `scripts/probes/m5_meshes.py` compares the old panels with the march on 1,213 cosmologies.
- **The golden replay** is at 27,922 rows on the three targets, with `background`'s 3,469 and `morphology`'s 1,514.
- **The tests**: `tests/background.tcyr` has 85 assertions, 13 of them new.
- **The benches**: `comoving_distance` 9.9 → 2.8 µs, below 1.0.1's 3.3; `lookback_time` the same; `age_of_universe` 24.2 → 45.9 µs, 16 times
  1.0.1's; `stellar_mass_density` 58.3 → 63.2 µs.
- **Planted faults**: 38, 37 caught, one only once golden rows started the stellar mass density at z = 1 in a universe that loiters. The one
  left gives the same bits: an empty last panel.
- **For M6**: the integrated Sachs-Wolfe panels (R4) and Limber's mesh (R12) are P4's, and are to be swept the same way.
- **The gate**: every gate passed, 52 steps in 468 s on a busy host: the fourteen suites on ELF, with bounds, on aarch64 under qemu and as
  PE under wine, and with logging; the truth gate's 7,678 rows in 69 cases within K = 16; and coverage 93 of 93.

### M5, 2026-12-21: M5 is complete

- **`src/cosmic_web.cyr`**: the two classifications and their enums, with Display and JSON; filamentarity; the void radius, HSW's profile and
  Sheth & van de Weygaert's abundance; the density contrast, ξ(r) and the Minkowski functionals.
- **`src/morphology.cyr`**: Hubble types and `BrahmandaGalaxyProperties`, with their text; Sersic's profile; Faber-Jackson, Tully-Fisher and
  the mass-metallicity relation; ψ(z) and the stellar mass density.
- **`src/morphology_data.cyr`**, generated: b_n's 216 coefficients and the density's mesh.
- **Two of P4's rules replaced**, on more rows than P4 had ([port-parity.md](port-parity.md)): **Sersic's b_n** by polynomials, as accurate
  as the solver, with no incomplete gamma; and **the stellar mass density**'s panels, which reached 76, past K = 16.
- **Found (R25, settled since, above)**: R8's panels, committed in M2, are too coarse for cosmologies whose E² dips near 0 inside the range: 10 of
  4,800 drawn, by up to 1.5e-6, relative. Planck's and WMAP's are not affected. M6's Limber integral stands on these distances.
- **No caller left**: pramana's incomplete gamma stays vendored and tested, since D12 is the maintainer's decision.
- **The golden replay** is at 27,596 rows on the three targets, with 1,823 for `cosmic_web` and 1,482 for `morphology`; every JSON type is
  now read and written by its own codec.
- **The tests**: 56 of the two files' 57 are ported (`tests/cosmic_web.tcyr`, 72 assertions; `tests/morphology.tcyr`, 48).
  `test_ln_gamma_reference` is not carried (ADR 003 row 40). The void abundances take the truth's values: 1.0.1's are up to 1.2e-2 off.
- **The five bench twins** (`tests/web.bcyr`): 34 ns to 836 µs, 4.5 to 11.6 times 1.0.1's; `sersic_profile` takes 255 ns.
- **`tests/web.fcyr`**: 300,724 calls under the poisoned allocator, no property broken.
- **Surface parity**: M5 49 of 49. The test ledger: 204 of 204 due.
- **Planted faults**: 67 in the two modules, 63 caught, one only once a test held a galaxy's record through a refused document. The four
  left give the same bits: a doubling, two joins where neighbouring polynomials agree, and an integral of no width at z = 10.
- **The gate**: every gate passed, 52 steps in 412 s on a busy host: the fourteen suites on ELF, with bounds, on aarch64 under qemu and
  as PE under wine, and with logging; the truth gate's 7,630 rows within K = 16; and coverage 93 of 93. The examples and the guides'
  code wait for M7.

### M4 part 2, 2026-12-21: M4 is complete

- **`src/sham.cyr`**: `brahmanda_schechter_smf` and `_schechter_cumulative`, with R11's whole integral; `brahmanda_sham_stellar_mass`,
  1.0.1's 60 halvings on them; and `_brahmanda_halo_abundance`, the count of halos above a mass.
- **SHAM's rule, which P4 left to M4 (R24)**: the halo count is whole, over ln(M/M_h), in panels that march up with the mass function's
  own decay. 1.0.1's stops at 10¹⁶ M☉, so its count tends to 0 as M_h nears it; with its other cuts, log M* is up to 9e-3 dex off. The
  probe is `scripts/probes/m4_sham.py`, and its record is in [port-parity.md](port-parity.md).
- **The truth gate** has SHAM's rows, the last function P4 had left out: 0.76 at worst, of K = 16.
- **A range of more than 4,096 panels** gets one, and an error (ADR 003 row 48): a Schechter slope of a million asked for as many.
- **The golden replay** is at 24,075 rows on the three targets, with 418 for `sham`.
- **halo.rs's last seven tests** are ported (`tests/sham.tcyr`, 14 assertions), and a test that the abundances of two masses differ by the
  halos between them, on both sides of 10¹⁶ M☉.
- **The bench twin**: 101 ms, 6.1 times 1.0.1's 16.5: about 100 mass functions of two whole integrals each, where 1.0.1 takes 201.
- **`tests/sham.fcyr`**: 12,060 calls under the poisoned allocator, no property broken. A matched log M* has the halo's abundance within
  1e-12 dex.
- **Surface parity**: M4 32 of 32. The test ledger: 142 of 142 due.
- **Planted faults**: 38 in `src/sham.cyr` and the panel count, 36 caught, six of them only once rows or tests were added: a halo whose
  decay starts between 5 and 10, matches at log M* = 6.5 and in the flat end of a Schechter function, a φ* of 0 where the count is 0,
  and a count of a refused SHAM's events, one as in 1.0.1. The two left give the same bits: an integral of no width at x = 1, and
  the bracket's top, where the count has already underflowed.
- **The gate**: every gate passed, 52 steps in 361 s: the twelve suites on ELF, with bounds, on aarch64 under qemu and as PE under
  wine, and with logging; the truth gate's 7,630 rows within K = 16, SHAM's among them; and coverage 65 of 65. The examples and the
  guides' code wait for M7.

### M4 part 1, 2026-12-21

- **`src/halo.cyr`**: the NFW density, enclosed mass and circular velocity, with R1's series below r = r_s/2; the virial radius and Dutton
  & Macciò's concentration; `BrahmandaHaloProperties`, made from a mass, with `_eq` and its JSON; the Lagrangian radius and ν; and
  Wechsler's and McBride's accretion histories.
- **`src/mass_function.cyr`**: Press & Schechter, Sheth & Tormen (A at R18's value) and Tinker 2008, and the biases of Mo & White, Sheth &
  Tormen and Tinker 2010. 1.0.1's `mass_function` takes f(ν) as a closure; the port's gives what all three share, and each multiplies by
  its own f(ν), in the same order of operations (D10). The three spans are 1.0.1's.
- **`src/halo_data.cyr`**, generated: R1's 34 coefficients and its switch.
- **The model** (`model/halo.py`) divides by computed values with `N.div`, as the others do.
- **The golden replay** is at 23,657 rows on the three targets, with 2,108 for `halo` and 1,398 for `mass_function`. The seven functions on
  σ share M3's cosmologies, and the emitter keeps each σ² integral for all of them. `gen.py` makes its modules four at a time, so the
  corpus takes 31 s, where one at a time it had reached 61 s before these.
- **halo.rs's 30 tests of these functions** are ported (`tests/halo.tcyr`, 47 assertions), with every value as it was. SHAM's seven are
  part 2's.
- **The five bench twins** (`tests/halo.bcyr`): 37 ns, 302 ns, and 405 to 847 µs for those on σ, about 10 times 1.0.1's.
- **`tests/halo.fcyr`**: 32,625 calls under the poisoned allocator, no property broken; the properties of a halo read back from their
  JSON as they were.
- **Planted faults**: 52 in the two modules, all caught. The context a mass function's error names was checked only once a row had σ = 0,
  from a σ₈ of 1e-300, whose infinite ν makes f(ν) a NaN. The planter now works in four copies of the repository at once.
- **The gate**: every gate passed, 52 steps in 276 s: the eleven suites on ELF, with bounds, on aarch64 under qemu and as PE under
  wine, and with logging; the truth gate's 7,623 rows within K = 16; and coverage 62 of 62. The examples and the guides' code wait for
  M7. M4's surface is at 28 of 32; the milestone is required whole at part 2.

### M3 part 2, 2026-12-21: M3 is complete

- **`src/power.cyr`**: `brahmanda_sigma_r` and `_sigma_r_filter`, σ(R, z) for the three filters; `_brahmanda_sigma_and_log_slope`, σ and
  d ln σ/d ln R, for M4's halos; `brahmanda_linear_power_spectrum`; and `brahmanda_cosmology_power_spectrum_amplitude`, A_s, kept in the
  record as D11 has it: the value, then its flag with release order. σ² and its slope are whole integrals (R5, R6) in the truth's
  parts. The top hat refuses an n_s outside (−3, 4] (ADR 003 row 35). A_s's two error events and `sigma_r_filter`'s span are 1.0.1's.
- **`src/power_data.cyr`**, generated: the parts' ends, widths and counts, and the n_s range, from the model.
- **Two definitions the model lacked**: a number that is no filter is refused by `sigma_r_filter` (ADR 003 row 6), and an R so small
  that the range in k overflows gets one panel and an error (row 48), where 1.0.1's text asks for 2⁶⁴ − 1 panels.
- **The golden replay** is at 20,117 rows on the three targets, with `power`'s 961. Its functions share one draw of the truth gate's
  sampler, so that each cosmology's A_s is worked out once; `gen` takes a minute with it.
- **power_spectrum.rs's 15 tests of σ and P(k)** are ported (`tests/power.tcyr`, 43 assertions), and cosmology.rs's last three
  (`tests/cosmology.tcyr`). `test_sigma_reference` takes the truth's values: 1.0.1's miss them by up to 7.7e-4.
  `test_sigma_quadrature_converged` holds the port's σ² to its own parts at twice the panels, within its 1e-7. Held to 1.0.1's range
  instead, σ²(30) differs by 1.04e-7: the tail past 200/R, which 1.0.1's comment puts below 1e-8.
  `test_integrate_lnk_rejects_non_finite` keeps its scenario on hisab's rule and the finite check.
- **The three bench twins** (`tests/power.bcyr`): 425 µs for A_s cold, 411 µs for σ(8) and 740 ns for P(k), 11.6, 11.3 and 7 times
  1.0.1's; P6's floors are 231 µs and 557 ns.
- **`tests/power.fcyr`**: 3,135 calls under the poisoned allocator, no property broken. σ could be negative (2.0.1 refuses it), where CPT92's D(z)/D(0) is,
  for an Ω_m far above 1, as in 1.0.1; the harness checks that it has D's sign.
- **CI** could not pass from M1 part 1 on, when `tests/parity.tcyr` began to replay the corpus: it never wrote `tests/golden/`, which
  is generated and not committed. `ci.yml` now writes it with Python 3.14 and MPFR, and holds it to the committed digests, before
  `cyrius test`. A clean export of `c8c3567` passes its nine suites that way. `8fb7559` has the new step but not yet the digests of
  its corpus, so it stops there; the commit that follows has them.
- **Surface parity**: M3 10 of 10. The test ledger: 99 of 99 due.
- **Planted faults**: 48 in `src/power.cyr`, 47 caught, one of them by running past its time limit: without row 48's guard the port
  hangs. The panel count's floor of one was caught only with a direct test, since every range here is positive. The one left was a branch
  nothing reaches, for a sharp-k cutoff below k_lo, which is at most 1e-6/R: it is removed from the model and the port, and the corpus
  is the same to the byte.
- **The gate**: every gate passed, 52 steps in 305 s: the ten suites on ELF, with bounds, on aarch64 under qemu and as PE under wine,
  and with logging; the truth gate's 7,623 rows within K = 16; and coverage 42 of 42. The examples and the guides' code wait for M7.

### M3 part 1, 2026-12-21

- **`src/transfer.cyr`**: `brahmanda_transfer_function_eh` and `_eh_wiggle`, Eisenstein & Hu's fits at Fixsen's T_CMB (R17), with
  `BrahmandaEhNoWiggle` and `BrahmandaEhWiggle`, their k-independent parts, for σ and P(k) to come; Eq. 15's G(y) by R22's series from
  y = 0.5; and `brahmanda_primordial_power`. `_brahmanda_require_matter` waits for its first caller, in part 2.
- **`src/transfer_data.cyr`**, generated: R22's 90 coefficients and its switch.
- **The model** (`model/power.py`) divides with `N.div` wherever the fits divide by a computed value, as the background's does: an
  Ω_m h² that underflows gave Python's ZeroDivisionError where binary64 gives an infinity. No value it gave changes.
- **The golden replay** is at 19,156 rows on the three targets, with `transfer`'s 793: the truth gate's samplers and each input on both
  sides of what validation refuses, Ω_b = 0 and Ω_b = Ω_m, P4's sweep of k, the k where the wiggle fit's j₀ is taken as 1 (found by
  bisection in the model), and G(y) on both sides of R22's switch.
- **power_spectrum.rs's 14 tests of the transfer functions** are ported (`tests/transfer.tcyr`, 34 assertions), and
  `test_tophat_window_deriv`, whose function came in M2. Three take the truth's values at the port's Planck: the two fits' references
  and the sound horizons. 1.0.1's were made at its own preset and T_CMB of 2.725 K, and with G(y) as written, and miss the truth by up
  to 3.3e-3, past the tests' 1e-12 and 1e-8.
- **The two bench twins** (`tests/transfer.bcyr`): 363 ns and 3,465 ns, 6.1 and 10 times 1.0.1's; P6's floors are 252 and 2,919 ns.
- **`tests/transfer.fcyr`**: the three functions on random arguments under the poisoned allocator, 120,000 calls. A first property, that
  the no-wiggle T is in [0, 1], was wrong: with a baryon fraction near 1 and a small Ω_m h², 1.0.1's α_Γ turns negative, and so does
  Γ_eff at large k. The fit is then out of its domain; the port keeps it as 1.0.1 has it.
- **Planted faults**: 43 in `src/transfer.cyr`, all caught: each coefficient and order of both fits, validation, the CMB temperature,
  j₀'s shortcut, the primordial power and the messages. Dropping R22's last term was caught only once three arguments just above
  y = 0.5, where it changes G's bits, joined the edges: found by a search of the model, checked again by the emitter on each run.
- **The gate**: every gate passed, 52 steps in 234 s: the nine suites on ELF, with bounds, on aarch64 under qemu and as PE under wine,
  and with logging; the truth gate's 7,623 rows within K = 16, as before the model's `N.div`; and coverage 38 of 38. Surface parity
  carries M3's 3 of 10 so far; the milestone is required whole at part 2.

### M2 part 2, 2026-12-21: M2 is complete

- **`src/background.cyr`**: `brahmanda_dark_energy_eos`, `_dark_energy_density_ratio`, `_hubble_parameter_ratio`, `_growth_factor`,
  `_growth_factor_w`, `_growth_rate` (R3: the fit differentiated), and the distances and times, `_comoving_distance`,
  `_luminosity_distance`, `_distance_modulus`, `_angular_diameter_distance`, `_comoving_volume_element`, `_lookback_time` and
  `_age_of_universe`, with their spans. CPT92's denominator is R20's, and every integral is hisab's 16-point rule (ADR 007): the
  distances and the lookback time on R8's panels over ln(1 + z), the age on R9's graded mesh over √a.
- **`src/background_data.cyr`**, generated: R8's and R9's meshes, from the model, so the port cannot drift from them.
- **The model** (`model/background.py`) divides with `N.div` where a divisor can be 0, in the integrands and the results: binary64's
  infinity or NaN where Python's `/` raised. No value it gave changes. The golden rows met it at E² = 0.
- **The golden replay** is at 18,272 rows on the three targets, with `background`'s 3,175: the truth gate's samplers, drawn once for each
  of their three kinds (that saves 45 s of `gen`), its edges, and the branch points: z on both sides of −1 and 0 and at the extremes, R8's
  panel steps, ΛCDM's shortcut on both sides, the age's refusal on both sides, a cosmology without matter and one closed hard.
- **power_spectrum.rs's 42 tests of the background** are ported (`tests/background.tcyr`, 72 assertions). Three take the truth's values
  at the port's Planck: `test_distances_reference`, `test_times_reference` and `test_age_beyond_z2000`. 1.0.1's were made at its own
  preset and with its Simpson rules, and miss the truth by up to 3.5e-5 at χ(1100) and 2.2e-3 at age(3000), past the tests' bounds.
  `test_simpson_helper_exact_for_cubics` keeps its scenario on the port's quadrature helper, hisab's rule, since the port has no Simpson.
- **The six bench twins** (`tests/background.bcyr`): 250 to 295 ns for growth, 9.6 to 9.9 µs for the distances, 24.2 µs for the age,
  3 to 8.5 times 1.0.1's. P6 expected 3.4 to 6 times for growth and 1.1 for the distances; the rest is the cost of a call and of the
  compensated sums, about 26 to 49 ns an evaluation, which a hardening pass could take on (`docs/benchmarks-rust-v-cyrius.md`).
- **`tests/background.fcyr`**: every function on random cosmologies and redshifts under the poisoned allocator: a success is finite and a
  distance or time is not negative, and a refusal gives a code the function can give and leaves `out` as it was.
- **Surface parity**: M2 33 of 33. The test ledger: 62 of 62 due.
- **Planted faults**: 43 in `src/background.cyr`, all caught: each check, each order of operations, R8's and R9's meshes, the rule's
  points, the messages and the spans. The span's level was caught only after a test was added: tests/logging.tcyr now follows the
  three spans of the background at trace, nested and around a refusal, and finds none at debug.
- **The gate**: every gate passed, 52 steps in 213 s: the eight suites on ELF, with bounds, on aarch64 under qemu and as PE under wine,
  and with logging; the truth gate's 7,623 rows within K = 16; and coverage 35 of 35. The examples and the guides' code wait for M7.
  The repaired formulas' numbers that 1.0.1 never spells (R20's 1.5 and 140, R3's 4/7 and 3/7) carry `# lit:` reasons.

### M2 part 1, 2026-12-21

- **`src/cosmology.cyr`**: `BrahmandaCosmology`, the ten primary fields, the three derived ones and the A_s cache, which M3 fills;
  `brahmanda_cosmology_new`, 1.0.1's nine checks in their order with their messages; the presets, `_eq` (the primary fields, as 1.0.1's
  PartialEq) and `_clone` (an empty cache); `BrahmandaFilterFunction` and `brahmanda_filter_window`, the top hat by R2's series below
  |x| = 2, and its derivative; and the codecs of `Cosmology` (13 fields out, ten in through `new`) and `FilterFunction`.
- **`src/cosmology_data.cyr`**, generated: the presets at P3's values (ADR 003 rows 17 to 21) and R2's 14 and 13 series coefficients,
  each rounded once, with the switch-over.
- **The function rows' machinery** (`scripts/oracle/emit/physics.py`, falak's): a table of functions with their shapes, samples from the
  truth gate's own cases, the branch points of each, and the generated dispatcher `tests/parity_fns.cyr`. A cosmology argument becomes a
  record with an empty cache, and a function that fills a record is called again with its result laid over each record argument.
- **The golden replay** is at 15,096 rows on the three targets: `cosmology` (1,092: new on every check's both sides, the presets, `_eq`,
  `_clone`, the window of each filter and none, the derivative), and 228 `Cosmology` documents in `json`, read through the real codec.
  Six of the window's edges are arguments whose result the series' top term changes, about one in 800,000 near |x| = 2, found by a
  search of the model, which the emitter checks again on each run.
- **cosmology.rs's tests**: 14 of its 17 are ported (`tests/cosmology.tcyr`, 44 assertions); the other three need A_s (M3). Three take the oracle's
  value, as port plan §6 says: the presets' Ω_b, h and Ω_m, and the derived fields of a document of Planck's values.
- **Planted faults**: 31 in `src/cosmology.cyr`, 28 caught. Four were caught only after a test was added: the top coefficient of each
  series (the six edges above) and the clone's empty cache (a test of its own). The three left are rewrites to the same bits: the
  kiloparsec in metres for the megaparsec in kilometres, which are one number; 8π·G as 8·(πG), where the product by 8 is exact; and
  `from_json` filling its result where it cloned it.
- **ADR 003 row 6**: a number that is no filter gives `brahmanda_filter_window` a NaN, since it has no error code.
- **The gate**: every gate passed, 52 steps in 207 s: the seven suites on ELF, with bounds, on aarch64 under qemu and as PE under wine,
  and with logging; the truth gate's 7,623 rows within K = 16; and coverage 22 of 22. The examples and the guides' code wait for M7.

### M1 part 2, 2026-12-21: M1 is complete

- **`src/owned.cyr`**: `BrahmandaBuf`, an owned growable buffer whose refused allocation is a code, and `BrahmandaRegion`, scratch memory
  given back at once (falak 2.1.1's, with its repair for a buffer used for text and then longer elements).
- **`src/error.cyr`**: the codes, 1.0.1's five variants and the port's three; `BrahmandaError` with Rust's Display text, which the golden
  rows read from the spec's own `#[error("…")]` attributes and compare byte for byte; `brahmanda_require_finite`,
  `brahmanda_require_all_finite` and `brahmanda_ensure_finite`; and the four constructors every module calls, each with its event.
- **`src/logging.cyr`**, under `-D BRAHMANDA_LOGGING`: `brahmanda_log_init` and `_with_level`, which read `BRAHMANDA_LOG`; the span
  helper later modules call; and 1.0.1's six error events, as tracing-subscriber writes their fields. Events wait for an init, as 1.0.1's
  wait for a subscriber, so a program built with the flag prints nothing until it asks. One level serves the whole library (sakshi's).
- **`src/json.cyr`**: the parts of the seven codecs: names, f64s, records of f64s by their shape, unit variants, and serde's reading rules.
- **The golden replay** is at 14,282 rows on the three targets: `error` (612), `json` (2,189) and `logging` (554) join the three of part 1.
  `json` reads and writes back records and enums through stand-in codecs in `tests/parity_json.cyr` until their modules land; `logging`
  is replayed by `tests/logging.tcyr`, with the spans and the six events' texts.
- **New suites**: `tests/buffers.tcyr`, `tests/foundation.tcyr`, `tests/logging.tcyr`; and `tests/json.fcyr`, 60,000 damaged documents, a
  quarter of them with memory that runs out, none leaving a block behind.
- **Planted faults**: 50. Thirteen were missed at first: one no longer applied, two change no result (the bytes a growing buffer copies
  are clamped to its old block, and its growth is doubled, which only saves copies), and ten were gaps, each closed by a test written for
  it (a buffer whose elements fit its count but not its bytes, an 8-aligned piece after an odd one, one error record reused, a negative
  count, the last of several values, a 9-byte name that is not `brahmanda`, an event that runs out of memory part-way, and three JSON
  promises on a failure).
- **ADR 003 rows 42–47**: an error without memory, what serde reads and the port refuses, a refusal's message, one log level, an event's
  text, and a count. ADR 006 has P5's result.
- **M1 closes** with its surface at 26 of 26. It has none of 1.0.1's tests or benches. `LANDED` is M1.
- **The gate**: every gate passed, 52 steps in 209 s. The bundle builds and runs alone on the three targets with logging and
  without, and `BRAHMANDA_LOG` reaches it; coverage is 12 of 12 public functions; the suites give the same output with the spans and
  events compiled in. Two steps are SKIPped by name: `doc_code.py` (the first guide that shows a call) and the examples (M7). The bench
  of the primitives keeps its arguments on the heap: sakshi's statics, unused there, had pushed it past the compiler's large-data
  advisory.

### M1 part 1, 2026-12-21

- **`src/constants.cyr`**, generated (`gen.py`): 1.0.1's 14 public constants, its 6 private ones that 2.0.0 keeps, and the five of Rust's
  std that it uses. One with a published source is that source's exact value rounded once (R15–R19, ADR 003 rows 14–23); `LOG_M_HALO_MAX`
  is 1.0.1's guard. The guards that P4's repairs replace, and the tables of 1.0.1's own kernels, are not ported.
- **`src/mathx.cyr`**: the 11 transcendentals 1.0.1 calls, correctly rounded behind one name each (`_brahmanda_exp`, …); `erfc` and the
  incomplete gamma through `src/special.cyr`; `powi` in tara's integer form; and Rust's `max`, `min`, `total_cmp`, `is_finite` and
  `is_nan`. **`src/numtext.cyr`**: `{}` over bayan, which joins the stdlib leaves with `float_text`.
- **`dist/brahmanda.cyr`**, the first bundle. The gate checks that it is current, and builds and runs it alone on each target.
- **The golden replay** (`tests/parity.tcyr`): 10,927 rows, bit for bit on x86_64 ELF, aarch64 (qemu) and PE (wine): the 24 constants as
  the compiler reads them, the primitives and Rust's float methods (6,148), and a number's five texts (4,755).
- **P2 ran in full through the wrappers**, which are what the formulas will call, and with `powi`: 3,435,969 arguments a target,
  0 mismatches. `powi` alone: 400,861, bit for bit.
- **Planted faults**: 34. Three were missed, each in `powi`'s integer form and none able to change a result: the hand-off test for
  n = 2, which returns before it, and two comparisons at exactly the hand-off point, whose other side returns the same.
- **Tests**: `tests/mathx.tcyr` (the wrappers over `special`, `_brahmanda_same_f64s`, the room a number's text needs); the fuzz stub is now
  a harness, 200,000 rounds of random bits through every primitive and printer; `tests/mathx.bcyr` times the primitives. The scaffold's
  smoke test and empty bench are gone.
- **The gate**: every gate passed, 45 steps in 192 s. The bundle builds and runs alone on the three targets; the truth gate ran 63
  cases and 7,623 rows, 0 past K = 16. Four steps are SKIPped by name: the bundle with logging and coverage (part 2), `doc_code.py` (the
  first guide that shows a call) and the examples (M7). Surface parity: M1 8 of 26, and the 6 public constants of later files.

### M0 part 4d, 2026-12-21: M0 is done

The records are in [`port-parity.md`](port-parity.md) and [`rust-test-ledger.md`](rust-test-ledger.md).

- **`scripts/gates.sh`**, the whole gate run each milestone ends with, from falak's. **Every gate passed**: 38 steps in 175 s. The truth
  gate ran 63 cases and 7,623 rows (200 a case, at least 8 for the dear ones), 0 past K = 16, worst 8.9 (ψ(z)). Four steps are SKIPped by
  name until their milestone: the bundle and its consumers (M1), `doc_code.py` (M1), coverage (M1, when `src/` has a public function)
  and the examples (M7).
- **The ledgers.** Surface parity: 156 public items, by milestone M1 26, M2 33, M3 10, M4 32, M5 49, M6 6, two not carried (`Debug`,
  ADR 003 row 11; `TryFrom<CosmologyParams>`, ADR 006). The Rust test ledger: 343 tests, 25 benches and the example, each with its
  milestone; the Simpson helper's test is not carried (ADR 007), and nothing is due before M2. The upstream ledger: L1 open, L2 closed.
  `doc_links.py` and `hygiene.sh` are falak's, re-pointed.
- **P5**: 260 JSON documents of 8 types and 40,027 values read back through bayan byte for byte, on three targets. A 1.x `Cosmology`
  read by the port changes in `h0_si` and `rho_crit` only (R15), as ADR 006 says.
- **P6**: from the primitives' cost alone, most benches cannot come in under 1.1 to 8.4 times Rust's time. Sersic (1,646×), Halofit
  (110×), Limber (332×) and ISW (148×) carry their repairs' cost; M5 and M6 weigh each.
- **The `__float128` reference** (`ref128.c`): every integral by tanh-sinh and Levin's u-transform, which the truth does not use. It
  agrees with the truth to 7.4e-30 or better on 349 rows. The port's model is within 1.5e-15 but for two explained rows: an
  ill-conditioned ISW, and sharp-k σ² at R = 100 (about 9 in K's units, from rounding ln(1/R): an M3 note).
- **Found and fixed in the oracle**: the truth gate gave its exact evaluation binary64 arguments, so a truth that did arithmetic on one
  (1 + z, α + 1) rounded it. Every input now reaches the truth as an exact `Real`. `schechter_cumulative`'s worst is 2.8 on 1,506 rows
  (ADR 003 row 33).
- **What that exposed in the model, fixed**: NFW's mass and circular velocity underflowed early at tiny radii, through y² and the mass,
  where the results do not. R1's series now takes the scale in before its last factor y: worst 1.8 and 1.6 on 1,504 rows each (ADR 003
  row 29). The port follows the model in M4.
- **Not done here**: CI still runs the scaffold's build and test. `gates.sh` needs qemu, wine, MPFR and gcc on the runner, and joins CI
  when the maintainer chooses. (Since M3 part 2, CI also writes the golden corpus its suites read.)

### M0 part 4c, 2026-12-21

The record is in [`port-parity.md`](port-parity.md), K in [ADR 004](../adr/004-two-gates-truth-and-bits.md), and the rules in
[ADR 007](../adr/007-quadrature-by-hisabs-rule.md).

- **P4 over the rest of the library**: the cosmic web, voids, Minkowski functionals, Sersic, the scaling relations, star formation,
  Halofit, the Sachs-Wolfe effects and Limber's C_l. Every worst figure but one is at most 3.7; ψ(z) is at 11.6, from its exponents'
  rounding.
- **Settled**: R4, R10, R12, R13, R14 and R19. **Found**: R23, Halofit's moments and R_nl. ADR 003 rows 36–41.
- **K = 16.** Every function passes it with room.
- **Left to M4**: SHAM's halo integral. It is designed (panels that follow the mass function's cutoff), but choosing its counts needs
  thousands of mass functions, which only the port evaluates fast enough. Its parts pass the gate.
- **Checks**: the truth gate on every case above, with 1.0.1's forms beside the repaired ones; Limber's truth at 24 and 32 points; the
  C engine with its new moments. Another project held most of the CPUs throughout, so the costliest cases have few rows: the gate draws
  more in 4d. No Cyrius code changed.

### M0 part 4b, 2026-12-21

The record is in [`port-parity.md`](port-parity.md), and σ's rule in [ADR 007](../adr/007-quadrature-by-hisabs-rule.md).

- **σ(R)'s truth is the whole integral**, k from 0 to infinity: the oscillating top-hat tail is summed by half periods and extrapolated
  by Wynn's ε. `truth/sigma.c` runs the same algorithm in C and MPFR at 256 bits, agrees with the Python to 1e-67, and is 8 to 10 times
  faster. A gate row of σ costs some 3 s.
- **P4 over 26 functions** of linear power and halos: every worst figure is at most 5.9 in K's units. 1.0.1's forms reach 1e9 to 1e13
  in σ, A_s and the slope, 1.3e11 in Schechter's count, and 1e169 in NFW's mass at tiny radii.
- **Settled**: R1, R5, R6, R7, R11. **Found**: R22, Eisenstein & Hu's G(y). ADR 003 rows 29–34.
- **Decided**: the top hat refuses n_s outside (−3, 4], the Gaussian and sharp k n_s ≤ −3; A_s is NaN there (ADR 003 row 35).
- **Moved to 4c**: SHAM. Its halo integral must follow the mass function's cutoff, and its truth nests σ in an integral.
- **Checks**: the truth gate on every case above, with 1.0.1's forms beside the repaired ones; `p4_sigma.py`; the C engine against
  the Python truth. No Cyrius code changed.

### M0 part 4a, 2026-12-21

P4's record for this part is in [`port-parity.md`](port-parity.md), and the chosen panels in [ADR 007](../adr/007-quadrature-by-hisabs-rule.md).

- **The truth and the model** for the background and the windows. The truth is 256-bit MPFR, with a double-exponential integrator that
  raises if it does not converge. The models are binary64 in 1.0.1's order of operations, on P3's constants and presets.
- **P4 over 15 functions**: every worst figure is at most 6.4 in K's units, most below 2. 1.0.1's forms reach 26 to 1.1e12.
- **Settled**: R2 (the window's series to |x| = 2), R3 (`growth_rate` in closed form), R8 (distances in max(8, ⌈ln(1 + z)/0.75⌉) panels) and
  R9 (the age on a graded mesh of 912 evaluations). **Found**: R20, the CPT92 denominator's cancellation. ADR 003 rows 24–28.
- **For 4c**: a cosmology whose E² is negative inside a range still returns a number, in 1.0.1 and in the model.
- **Checks**: the truth gate over the 16 cases, with 1.0.1's forms beside them; `p4_rules.py`; the P3 checks. No Cyrius code changed.

### M0 part 3, 2026-12-21

P3's record and the list for the maintainer are in [`port-parity.md`](port-parity.md).

- **The sources are pinned**: 20 files at their sha256, CODATA 2022, three IAU resolutions and 16 papers' arXiv LaTeX
  (`scripts/oracle/published.py`). They go to `scripts/oracle/downloads/`, which is never committed. `published.txt` records the numbers
  read from them, so the audit needs neither the files nor the network.
- **The audit** (`scripts/oracle/constants.py`) accounts for all 582 float literals of 1.0.1. All 276 fit coefficients in 19 functions are
  their papers'. 17 values are not: 8 constants and 9 preset values (R15–R19, the last three new). Its self-test changes 505 numbers one at a
  time, and it reports every one.
- **Decided**: the maintainer accepted all 11 proposals ("Accept all"). R15–R19 are ADR 003 rows 14–23. `VOID_EXPANSION` 1.7,
  `DELTA_C` 1.686 and `mass_metallicity_z`'s −0.3 dex are kept, with their documentation corrected in M4 and M5. The constants are
  generated from the audit's values in M1.
- **Checks**: `published.py --check`, `constants.py --check` and `--self-test`, `spec_facts.py --check`. Nothing in Cyrius changed.

### M0 part 2, 2026-12-21

The probes' records are in [`port-parity.md`](port-parity.md).

- **The spec's facts are frozen** (D15): 132 of them in `scripts/oracle/spec_facts.txt`, read from the text of `rust-old/`. They agree with
  counts made another way: 69 public functions and methods, 14 public constants, 343 tests, 25 benches (the names of the recorded run), 7
  serde types, 12 spans and 8 events.
- **P1**: 42 language checks and 263 integrals over hisab's rule, 0 differ, on three targets. Eight threads racing for the A_s cache always get
  the same bits.
- **P2**: 3,035,108 arguments on each target. ganita's nine functions and `erfc` are correctly rounded on all; the incomplete gamma is within
  0.67 ulp.
- **P7**: 23,773 values in 8 forms, 0 differ. `lib/float_text.cyr` has every form brahmanda prints.
- **The first library files**: `src/special.cyr` and `src/special_data.cyr`, copied from pramana 2.0.2 by script. `[lib]` still waits for M1.
- **Checks**, at 6.7.24: `deps --locked`, `build` with no warning, and `test` on x86_64 ELF (`--bounds` too), aarch64 (qemu) and PE (wine);
  `bench`, `fuzz --poison`, `vet`, `audit`, and `fmt --check`, `lint` and `doc --check` on every Cyrius file. The corpus, its digests, the
  facts, the literals and the copies are current.

### M0 part 1, 2026-12-21

- **The scaffold**
  - `cargo clean` removed 2.0 GB of build output, then `cyrius port .` ran at 6.7.24. `BENCHMARKS.md` and the two Rust scripts were
    moved by hand.
  - **The spec is as tagged.** GitHub's tarball of tag `1.0.1` equals the local tag in all 38 files. The 26 of them that are now in
    `rust-old/` are byte for byte the tag's. Two more files are there: `LINES_OF_SOURCE.txt`, which the scaffold writes, and `Cargo.lock`,
    which is only on this host and stays untracked. ADR 006 records the versions that define 1.x's JSON bytes.
  - The scaffold's `.gitignore` lines would have tracked `rust-old/Cargo.lock`; they are gone.
- **The manifest** holds only the stdlib leaves the scaffold calls. The other leaves and hisab join with their first caller, and `[lib]`
  with the first module (M1).
- **The zugot recipe** (`marketplace/brahmanda.cyml`, D19) moved from 1.0.0 to 1.0.1, with the tag tarball's sha256 `3602547c…`. zugot's
  validator passes on all 571 recipes. Uncommitted in that repo. 1.0.1 needs Rust 1.100 and zugot has 1.96.0, so the recipe does not build
  there; it did not before either, because `cargo build` needs a network that takumi does not give.
- **Checks**, at 6.7.24: `deps --locked`, `deps --verify`, `build`, `test` and `test --bounds` on x86_64 ELF; `build` and `test` on aarch64
  (qemu) and PE (wine); `bench`, `fuzz --poison`, `fmt --check`, `lint`, `doc --check`, `vet` and `audit` pass with no warning. Every
  relative link in the documents resolves. The CI workflows parse but have not run: that needs a push.

### Found on the way

- **falak's `owned.cyr` at tag 2.0.1 has a heap overflow** when one buffer is used for text and then for longer elements. falak 2.1.1
  (2026-12-21) repairs it. That one file is copied from 2.1.1 and the rest from 2.0.1 (plan §1).
- **`#derive(Debug)` now writes Rust's `{:?}` text byte for byte** (cyrius 6.7.24). D16 drops `Debug`, and stands. It could be carried at
  little cost, if the maintainer wants it: a question for M1.

## Filed upstream

- **hisab**: L2, closed in 3.6.0.
- **ganita**: L1, `2026-12-21-erfc-and-incomplete-gamma-second-consumer`. Uncommitted in that repo, beside falak's request of 2026-12-18.

## Toolchain

- **Cyrius pin**: 6.7.24 (`cyrius.cyml` `[package].cyrius`)
- **Reference tooling**: Python 3.14, MPFR 4.2.2 through ctypes, and gcc 16.2.1 with libquadmath (from part 4). No Rust.
- **The gate run**: `bash scripts/gates.sh` needs qemu-aarch64, wine and gcc.

## Source

- **Rust spec**: 5,602 lines in `src/`, of which 1,987 are library code (plan, facts table), and 1,230 in `tests/`, `examples/` and
  `benches/`. Frozen at `rust-old/`.
- **Cyrius port**: 27 files in `dist/brahmanda.cyr`, 7,342 lines, of which 1,120 are pramana's special functions and 1,581 constants and tables,
  nearly all generated; and the scaffold binary (`src/main.cyr`).
- **The bridges**: `src/orbital.cyr`, 133 lines, in `dist/brahmanda-orbital.cyr`; and `src/stellar.cyr`, 204, in `dist/brahmanda-stellar.cyr`.

## Tests

23 suites with 1,965 assertions, among them the replay of 29,723 golden rows of the core, 1,550 of `orbital` and 2,266 of `stellar` on the three targets,
and of 554 log levels; 11 fuzz harnesses; and 9 bench files. The Rust test ledger ([`rust-test-ledger.md`](rust-test-ledger.md)) accounts for all 343 tests, one of them not carried,
all 25 benches and the example. The bridges' are not in it: 1.0.1 has none.

## Dependencies

hisab 3.6.0, by tag and lock; and for the bridges falak 2.1.1 and tara 2.1.2, which are optional (ADR 008). stdlib: string, fmt, alloc, vec, str, syscalls, io, math, ganita, fnptr, result, atomic, bayan,
float_text, freelist and sakshi (bayan brings hashseed and slice); for tests, assert, bench and thread.

## Consumers

kiran 1.0.0 (Rust, crates.io) requires `^1.0` and stays on 1.x. It re-exports brahmanda's modules and calls nothing. agnosai 2.8.7 (Cyrius) does not
mention brahmanda, and joshua has no repository here (read 2026-12-22). Consumer work follows the bridges (plan §11).

## Next

2.1.0, the bridges (plan §11), begun and finished 2026-12-22 on the maintainer's word. zugot's recipe (`marketplace/brahmanda.cyml`) moves when the maintainer says.

[ADR 008](../adr/008-how-bridges-are-built.md) says how they are built and gives the parts.

| Part of 2.1.0 | Status |
|---|---|
| 1: falak 2.1.1 and tara 2.1.2 as optional dependencies, and the gate made ready for bridges | done 2026-12-22 (`f42639b`) |
| 2: `orbital` ([009](../adr/009-orbital-bridge.md)) | done 2026-12-22 (`53ca002`) |
| 3: `stellar` ([010](../adr/010-stellar-bridge.md)) | done 2026-12-22 (`83dbf95`) |
| 4: the guide's two corrections, the release's text, the full gate, and `VERSION` on the maintainer's word | done 2026-12-22; `VERSION` 2.1.0 the same day. **2.1.0 is complete** |

What moved with `VERSION`, and will again: the three bundles' second line (`cyrius distlib --all`), the CHANGELOG's heading and date, the tags in README and in the guides, README's line on
what is new, SECURITY's table, and the version at the top of this file, with "done" in the plan's §11 and on the roadmap.

After the tag: consumers (plan §11), and the [roadmap](roadmap.md).

For the maintainer to decide: pramana's incomplete gamma has had no caller since M5, and is kept because D12 was accepted; and `LICENSE` is the GPL's short
notice and not its text, as in falak, hisab and cyrius.

`rust-old/` is still needed: `spec_facts.py --check` compares the record with it.
