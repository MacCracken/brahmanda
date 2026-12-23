# Benchmarks: Rust 1.0.1 against the Cyrius port

The Rust column is brahmanda 1.0.1's own record: 25 criterion benches (50 samples each), recorded 2026-12-14T06:26:03Z at commit `c6d3ac4`
and copied as text from `rust-old/bench-history.csv`. No Rust is built or run for this file ([ADR 002](adr/002-cyrius-port-rust-spec-accuracy-reference.md)).
Each bench has a Cyrius twin. Speed is measured, never gated; a claim of a speedup carries its numbers here and in
the CHANGELOG.

**Method for the twins**: the minimum of three runs on one pinned core, with nothing else running, read against a floor (the same loop with
no call).

Figures are ns per call. `slow/` is the name of the criterion group.

| Bench | Rust 1.0.1 | Cyrius |
|---|---:|---:|
| `nfw_density` | 2.3 | 37 |
| `sersic_profile` | 22.0 | 255 |
| `growth_factor` | 32.7 | 261 |
| `growth_factor_w` | 35.0 | 295 |
| `growth_rate` | 56.0 | 250 |
| `transfer_function_eh` | 59.3 | 363 |
| `transfer_function_eh_wiggle` | 348 | 3,465 |
| `HaloProperties::from_mass` | 40.8 | 302 |
| `classify_hessian_morphology` | 6.1 | 34 |
| `minkowski_functionals` | 71.4 | 432 |
| `comoving_distance` | 3,262 | 2,801 |
| `lookback_time` | 3,286 | 2,802 |
| `age_of_universe` | 2,835 | 45,892 |
| `stellar_mass_density` | 12,998 | 63,235 |
| `Cosmology::power_spectrum_amplitude (cold)` | 36,461 | 424,636 |
| `linear_power_spectrum` | 106 | 740 |
| `sigma_r` | 36,444 | 411,355 |
| `slow/halofit_nl` | 48,391 | 684,652 |
| `slow/angular_power_spectrum_limber` | 10,693 | 906,062 |
| `slow/integrated_sachs_wolfe` | 71.1 | 1,110 |
| `slow/press_schechter_dndlnm` | 80,851 | 824,332 |
| `slow/tinker08_dndlnm` | 80,797 | 847,460 |
| `slow/bias_tinker10` | 38,983 | 404,643 |
| `slow/void_abundance_svdw` | 76,662 | 836,019 |
| `slow/sham_stellar_mass` | 16,538,000 | 101,190,000 |

## 2.0.1 against 2.0.0

The table above is 2.0.0's. Here 2.0.0 was timed again beside 2.0.1, both programs in turn on one core of a quiet host (load average 1), the least time of
three rounds, in ns (2026-12-22, cyrius 6.7.24). What is not named is within 2 %, or a floor.

| Benchmark | 2.0.0 | 2.0.1 | |
|---|---:|---:|---:|
| `slow/void_abundance_svdw` | 812,036 | 430,629 | −47 % |
| `slow/sham_stellar_mass` | 101,414,000 | 54,224,000 | −47 % |
| `slow/press_schechter_dndlnm` | 823,308 | 440,929 | −46 % |
| `slow/tinker08_dndlnm` | 824,052 | 441,487 | −46 % |
| `slow/integrated_sachs_wolfe` | 1,011 | 776 | −23 % |
| `slow/halofit_nl` | 636,803 | 533,556 | −16 % |
| `slow/bias_tinker10` | 407,748 | 363,702 | −11 % |
| `Cosmology::power_spectrum_amplitude (cold)` | 401,946 | 358,702 | −11 % |
| `sigma_r` | 402,128 | 359,697 | −11 % |
| `sersic_profile` | 252 | 226 | −10 % |
| `classify_hessian_morphology` | 36 | 33 | −8 % |
| `growth_factor_w` | 282 | 259 | −8 % |
| `transfer_function_eh_wiggle` | 3,263 | 3,082 | −6 % |
| `linear_power_spectrum` | 700 | 672 | −4 % |
| `growth_rate` | 240 | 250 | +4 % |
| `nfw_density` | 33 | 36 | +9 % |

- **One pass for σ and its slope**: the pass for σ² leaves each node's part of the slope's integrand in a table, which the second reads.
- **Halofit's search** works out S₀ at its bracket's ends, S₀ and S₁ at each step, and all three moments once.

## The twins, by milestone

**M2, the background** (`tests/background.bcyr`, 2026-12-21, cyrius 6.7.24, hisab 3.6.0): on core 2 with the load average at 0.12;
the floor is 1 ns. Against P6's floors ([port-parity.md](development/port-parity.md#p6--what-it-will-cost-2026-12-21-cyrius-6724-ganita-151-pramana-202)):

- `growth_factor`, `growth_factor_w` and `growth_rate`, 8.0, 8.4 and 4.5 times Rust's time, are their two `powf` calls (189 to 211 ns)
  and about 60 ns more.
- The distances and the times are R25's now, below. On M2's panels `comoving_distance` took 9,938 ns, `lookback_time` 9,649 and
  `age_of_universe` 24,178.

**M3 part 1, the transfer functions** (`tests/transfer.bcyr`, 2026-12-21, cyrius 6.7.24): on core 2 with the load average at 0.38;
the floor is 1 ns.

- `transfer_function_eh`, 6.1 times Rust's time, is its 4 `ln` and 1 `powf` (P6's floor, 252 ns) and about 110 ns more: the fit's
  k-independent part is worked out again on every call, as in 1.0.1, and the inputs are checked.
- `transfer_function_eh_wiggle`, 10 times, is P6's 2,919 ns of `powf`, `ln`, `cbrt`, `sin` and `exp` and about 550 ns more, the
  same way. R22's series of G(y), 90 terms, is part of it.

**M3 part 2, A_s, P(k) and σ(R)** (`tests/power.bcyr`, 2026-12-21, cyrius 6.7.24): on core 2 with the load average at 0.33; the
floor is 3 ns.

- `Cosmology::power_spectrum_amplitude (cold)` and `sigma_r`, 11.6 and 11.3 times Rust's time, are one σ²(R) each. P6's floor for
  it is 230,700 ns: the whole integral (R5) calls `exp` 2,882 times, `ln` 2,183, `powi` 961 and `sin` and `cos` 778. The other
  180 to 190 µs are the calls between the rule, the integrand, Δ² and T(k), and the compensated sums.
- `linear_power_spectrum`, 7 times with A_s already kept, is P6's 557 ns and about 180 ns more.

**M4 part 1, halos** (`tests/halo.bcyr`, 2026-12-21, cyrius 6.7.24): on core 2 with the load average at 0.60; the floor is 3 ns.

- `nfw_density`, 16 times Rust's time, calls no transcendental: 1.0.1's is `#[inline]`, and the twin is a call that checks three
  arguments and its result, a call each.
- `HaloProperties::from_mass`, 7.4 times, is P6's 221 ns of `powf`, `cbrt` and `log10` and about 80 ns more.
- `slow/press_schechter_dndlnm` and `slow/tinker08_dndlnm`, 10.2 and 10.5 times, are σ² and its slope's integral, two of
  `sigma_r`'s; `slow/bias_tinker10`, 10.4 times, is one.

**M4 part 2, SHAM** (`tests/halo.bcyr`, 2026-12-21, cyrius 6.7.24): on core 2 with the load average at 1.05.

- `slow/sham_stellar_mass`, 6.1 times Rust's time, is about 100 mass functions of two whole integrals each, where 1.0.1 takes 201 of
  its cut ones, and 61 counts of the Schechter function. P6's floor on the provisional rule, 256 mass functions, was 121.9 ms.

**M5, the web and galaxies** (`tests/web.bcyr`, 2026-12-21, cyrius 6.7.24): on core 2 with the load average at 2.1; the floor is 4 ns.

- `sersic_profile`, 11.6 times Rust's time, is one `powf`, one `exp` and a polynomial of 24 terms. P6's floor for P4's solver, six
  incomplete gammas, was 36,206 ns.
- `classify_hessian_morphology`, 5.6 times, calls no transcendental; `minkowski_functionals`, 6.1 times, is pramana's `erfc` for the most
  part. P6's floor for it was 870 ns, at the arguments where `erfc` is dearest.
- `stellar_mass_density` evaluates ψ(z) and E(z) 192 times (1.0.1: 401), with two `powf` and an `expm1` each. It took 58,339 ns before
  R25.
- `slow/void_abundance_svdw`, 10.9 times, is σ² and its slope's integral.

**R25, the march** (`tests/background.bcyr`, `tests/web.bcyr`, 2026-12-21, cyrius 6.7.24): the best of three runs on core 2, on a host
busy with other work (load average 5.5); the runs are within 4% of each other.

- `comoving_distance` and `lookback_time` at z = 1, 0.86 and 0.85 times Rust's time, evaluate E² 32 times, where M2's panels took 128
  and 1.0.1 takes 401. An evaluation costs about 88 ns with its `exp_m1`, its share of the bends and hisab's compensated sums.
- `age_of_universe`, 16 times Rust's time, was 8.5 times on M2's mesh. It makes 496 evaluations in place of 912, but over ln(1 + z)
  each needs an `exp`, about 92 ns in all, where the mesh over √a needed no transcendental. That mesh is the one that fails for
  cosmologies that loiter.
- `stellar_mass_density`, 4.9 times, makes the 192 evaluations it did, and works out 12 bends besides.

**M6, the nonlinear spectrum and the angular functions** (`tests/spectra.bcyr`, 2026-12-22, cyrius 6.7.24): on core 2 with the load average
falling from 5.6 to 5.3; the three runs are within 0.6% of each other, and the floor is 3 ns. All three are slower than 1.0.1.

- `slow/halofit_nl`, 14 times Rust's time, is the search for R_nl: the three moments at each radius it tries, over one table of Δ², an
  `exp` a node.
- `slow/angular_power_spectrum_limber`, 85 times, is the dearest ratio in the port. It has 496 nodes, and each works out its own χ by the
  distances' march: 8,300 evaluations of E² in all. 1.0.1 has 201 nodes and carries χ from one to the next. Its C_l is up to 2.3e-5 off.
- `slow/integrated_sachs_wolfe`, 16 times, integrates nothing in either. It is 14 transcendentals, correctly rounded, and it is
  right between neighbouring redshifts, where 1.0.1 is up to 2e-6 off.
- `Cosmology::power_spectrum_amplitude (cold)`, `sigma_r` and `linear_power_spectrum` were run again after R26, at a load average of 1.5: 422,486,
  420,018 and 724 ns, against 424,636, 411,355 and 740 before it. An n_s of −1.5 or above costs what it did.

## The bridges

1.0.1 has none, so there is no Rust to read these against.

**`orbital`** (`tests/orbital.bcyr`, 2026-12-22, cyrius 6.7.24, falak 2.1.1): the least of three runs on core 3, on a host busy with other work
(load average 6); the floor, 6 ns, is not taken off.

| Bench | ns |
|---|---:|
| `brahmanda_orbital_halo`, with dark energy's push | 153 |
| `brahmanda_orbital_pull`, inside the halo and past its edge | 114 |
| a step of `falak_propagate_cowell` in a halo | 731 |
| the same with no perturbation | 190 |

A step asks for the pull four times. A billion years of a satellite's orbit, by steps of a million years, is under a millisecond.

**`stellar`** (`tests/stellar.bcyr`, 2026-12-22, cyrius 6.7.24, tara 2.1.2): the least of three runs on core 3, on a host busy with other work
(load average 8); the floor, 4 ns, is not taken off.

| Bench | ns |
|---|---:|
| `brahmanda_stellar_turnoff_mass`, z = 2, born at 10 | 39,182 |
| `brahmanda_stellar_birth_redshift`, 8 M☉ at z = 2 | 67,220 |
| the same, 1 M☉ today | 106,192 |
| `tara_sse_ms_lifetime_myr`, the main sequence alone | 562 |
| `tara_sse_timescales`, all of a star's life | 18,001 |
| `brahmanda_age_of_universe`, z = 2 | 43,535 |

A turnoff halves some 50 times, each by a life of tara's. A birth asks for the age of the universe first, to see that the star does not outlive it, and
for tara's life; the search itself is a few microseconds for a short life, and some 45 for one of 12 billion years.
