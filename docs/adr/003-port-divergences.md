# 003 — The divergence register from Rust 1.0.1

**Status**: Accepted (rows are appended as the port finds them, never renumbered)
**Date**: 2026-12-21

## Context

The port carries every 1.0.1 function and feature ([ADR 002](002-cyrius-port-rust-spec-accuracy-reference.md)), but Cyrius is not Rust,
and accuracy rather than 1.0.1 decides values. Consumers moving from 1.x need one list of what differs.

## Decision

Every observable difference from 1.0.1 has a row here. An item of 1.0.1's public surface with neither a Cyrius counterpart nor a row
fails the surface gate. `docs/guides/migration-2.0.md` (M7) is written from this register.

### The API

| # | Rust 1.0.1 | Cyrius 2.0.0 | Compared by |
|---|---|---|---|
| 1 | methods, `new`, presets, `HaloProperties::from_mass` | `brahmanda_<type>_<method>(p, …)`, results through `out`: `brahmanda_cosmology_new(out, …)`, `brahmanda_cosmology_planck2018(out)` | per function |
| 2 | `Result<T, BrahmandaError>` | the function returns a `BRAHMANDA_ERR_*` code, `BRAHMANDA_ERR_NONE` on success, fills its result through an out-pointer, and takes an `err: *BrahmandaError`, which may be 0, for the message | code and text, class A |
| 3 | `BrahmandaError`'s variants with data | one record with the code, the message or context, the iteration count and the value (D8) | class A |
| 4 | tuples of more than three values, `&[f64; 3]`, `&[f64]` | that many f64s at `out`, one after another; a pointer to three f64s; a pointer and a count | element-wise |
| 5 | `FilterFunction::window(self, x)` | `brahmanda_filter_window(filter, x)` | class C |
| 6 | the four public unit enums, three of them `#[non_exhaustive]` | integer `BRAHMANDA_*` members, append-only, matched with an `_ =>` arm. A number that is no member is refused: with an error code where the function has one, and with a NaN from `brahmanda_filter_window`, which has none (M2). `brahmanda_sigma_r_filter` gives `InvalidStructure`, "sigma_r_filter: filter must be TopHat, Gaussian or SharpK" (M3) | class A |
| 7 | `l: u32` | i64: a negative one, or one past `u32`'s range, is refused | tests |
| 8 | `Clone` and `PartialEq` | struct copies and `_eq`; `Cosmology` has `_clone`, because its cache starts empty in a copy (D11, D16) | tests |
| 9 | messages are owned `String`s | an allocation that fails gives `BRAHMANDA_ERR_OUT_OF_MEMORY` where Rust aborts | tests |
| 10 | glibc's functions, and `powi` by repeated multiplication | correctly rounded ([ADR 005](005-correct-rounding-and-rust-float-semantics.md)) | class F, listed |
| 11 | `Debug` text on every type | not carried: JSON is the text form (D16) | — |
| 12 | the `logging` feature and tracing's line format; `std` and `full` | `-D BRAHMANDA_LOGGING`, and sakshi's line format (D14); `std` and `full` have no meaning in Cyrius (D6) | each span's and event's level and name |
| 13 | a float read from JSON can be off in the last place when serde_json is built without `float_roundtrip`, its default (measured by tara, its ADR 002 row 15) | correctly rounded, so every value written reads back to the bit | class A |
| 42 | an error whose message cannot be allocated: Rust aborts | the error keeps its own code, with its message empty: the code is what a program acts on (M1) | tests |
| 43 | serde_json reads, inside a value of a field the type ignores, nesting of any depth and a lone surrogate escape (`\ud800`) | refused: bayan parses the whole document, to 128 levels, and refuses a lone surrogate | class A: the golden rows say "1.x reads it" |
| 44 | a refused document's message is serde's (`missing field `h` at line 1 column 9`) | `BRAHMANDA_ERR_DESERIALIZE` with the port's reason, `<field>: missing`, and a malformed document's byte | the code, class A; the text is not compared |
| 45 | `BRAHMANDA_LOG` and the default are tracing-subscriber's EnvFilter: a level for each target, span and field | one level for the whole library: a list of levels and `brahmanda` items. Any other item in `BRAHMANDA_LOG` (a module's, a span's, another library's) refuses the list with a warning, and the default applies; in a default it is passed over, and a default with nothing left is ERROR. Rust gives off where a default's items are all another target's (`"verbose"` names a target), so 2.0.0 then logs its five ERROR events where 1.0.1 logs none | the golden `logging` module |
| 46 | an event after tracing's prefix (time, level, thread, target), once a subscriber is installed | after sakshi's (its clock and level): `<target>: <message>` and the fields as tracing writes them, a `&str` in quotes, a `%` field bare, an f64 as `{:?}`; and only once `brahmanda_log_init` or `_with_level` has been called. The spans follow sakshi's level, which starts at info, above them | each event's text, `tests/logging.tcyr` |
| 47 | `require_all_finite(&[f64], …)` | a pointer and a count; a negative count is `InvalidStructure` (row 4) | class A |
| 48 | σ(R) for an R so small that the end of its range in k overflows (below about 2e-308 in the port): an infinite width, which `as usize` makes 2⁶⁴ − 1 panels | one panel, whose NaN is refused as a `Computation` error, so the call returns (M3). σ(R) is refused sooner, where k^(3 + n_s) overflows: from R ≈ 1e-73 Mpc/h down for Planck, 1e-24 for n_s = 4 | class Q |

### Accuracy

Values the port repairs (D4). The candidates are R1–R19 in the [port plan](../development/brahmanda-port-plan.md) §3.3. **A row is
added here when probe P3 or P4 confirms its candidate**, with 1.0.1's value or formula, the accurate one and the measured difference.

P3 confirmed R15–R19 against their sources at pinned hashes, and the maintainer accepted them on 2026-12-21 ("Accept all"). The record is in
[port-parity.md](../development/port-parity.md). Each 2.0.0 value is the source's exact value rounded once. Every function that uses one
moves with it; the modules' class F reports measure by how much.

| # | R | Rust 1.0.1 | Cyrius 2.0.0 | Change | Source |
|---|---|---|---|---:|---|
| 14 | R15 | `M_SUN` 1.989e30 | 1.9884098706980507e30, (GM)☉/G | −3.0e-4 | IAU 2015 B3; CODATA 2022 |
| 15 | R15 | `MPC_M` 3.085677581e22; `MPC_KM`, `KPC_M` 3.085677581e19 | 3.085677581491367e22 and e19, from 648000/π au | +1.6e-10 | IAU 2015 B2; IAU 2012 B2 |
| 16 | R15 | `HBAR` 1.054571817e-34 | 1.0545718176461565e-34, h/2π | +6.1e-10 | CODATA 2022, exact |
| 17 | R16 | `wmap9()`: h 0.693, Ω_m 0.286, Ω_b 0.047, n_s 0.965 | 0.6932, 0.2865 (1 − Ω_Λ), 0.04628, 0.9608 | +2.9e-4, +1.7e-3, −1.5e-2, −4.4e-3 | Hinshaw et al. 2013, Table 4, WMAP+eCMB+BAO+H₀ |
| 18 | R17 | `T_CMB_DEFAULT` 2.725 K, the public transfer functions' temperature | 2.72548 K | +1.8e-4 | Fixsen 2009 |
| 19 | R17 | both presets' T₀ 2.725 K | 2.7255 K (`planck2018()`), 2.72548 K (`wmap9()`) | +1.8e-4 | the temperature each paper takes |
| 20 | R17 | `planck2018()` Ω_b 0.049 | 0.04930923051184742, Ω_b h²/h² | +6.3e-3 | Planck 2018 VI, the abstract |
| 21 | R17 | Ω_r 9.14e-5 (`planck2018()`), 8.5e-5 (`wmap9()`) | 9.209605450980756e-5 and 8.706246563004867e-5 | +7.6e-3, +2.4e-2 | photons and 3.046 massless neutrino species at the paper's T₀. E(z) has no massive-neutrino term, so Planck's one massive neutrino is counted as radiation: a documented simplification |
| 22 | R18 | `ST_BIG_A` 0.3222 | 0.3221836349595294, the normalisation 1/(1 + 2^−p Γ(1/2 − p)/√π) | −5.1e-5 | Sheth & Tormen 1999 |
| 23 | R19 | `DELTA_V` −2.717 | −2.717180343837887, the EdS shell crossing | +6.6e-5 | Jennings, Li & Hu 2013, App. A |

P4's part 4a confirmed R2, R3, R8 and R9, and found R20 (2026-12-21). The figures are the truth gate's worst, in K's units: the error over
1 ulp plus the input spread ([port-parity.md](../development/port-parity.md)).

| # | R | Rust 1.0.1 | Cyrius 2.0.0 | Worst figure, 1.0.1 → 2.0.0 |
|---|---|---|---|---|
| 24 | R2 | `FilterFunction::window` (top hat) and its derivative: the series to x⁸ below \|x\| = 0.1, the closed form above | the series through x^26 below \|x\| = 2, each coefficient rounded once, by Horner's rule | W 233 → 1.9; W′ 2.8e5 → 2.6 |
| 25 | R3 | `growth_rate`: a central difference of ln D, step 1e-4 in ln a | the CPT92 fit differentiated in closed form | 1.1e12 → 6.4 |
| 26 | R8, R25 | `comoving_distance`, `lookback_time`, and the distances, modulus and volume element built on them: Simpson, 401 evaluations | hisab's 16-point rule over ln(1 + z) in a march of panels that follows E²: at most 0.75 wide, halved until ln E² bends by at most 1/2 over one, to 2^-45 at the least ([ADR 007](007-quadrature-by-hisabs-rule.md); 2^-12 in 2.0.0, row 54) | up to 1.8e8 → 2.0. Where a closed or evolving cosmology all but stops expanding, 1.0.1 is up to 1e-3 off, relative, in the tests' example, and M2's fixed panels 4e-2 |
| 27 | R9, R25 | `age_of_universe`: Simpson over √a, 801 evaluations | the same march over ln(1 + z) to the first panel that does not change the sum, 496 evaluations at Planck's z = 0; dark energy alone gets its tail in closed form ([ADR 007](007-quadrature-by-hisabs-rule.md)) | 1.1e5 → 1.8. For dark energy alone with w = −0.96, 138.4 Gyr → 232.8, which is 1/(0.06 H₀) |
| 28 | R20 | `growth_factor`, `growth_factor_w`: CPT92's denominator x^(4/7) − y + (1 + x/2)(1 + y/70) | the same, rearranged as x^(4/7) + 1.5x + y(2 + x)/140 | 34 → 2.9 |

P4's part 4b confirmed R1, R5, R6, R7 and R11, and found R22 (2026-12-21).

| # | R | Rust 1.0.1 | Cyrius 2.0.0 | Worst figure, 1.0.1 → 2.0.0 |
|---|---|---|---|---|
| 29 | R1 | `nfw_enclosed_mass`, `nfw_circular_velocity`: ln(1 + x) − x/(1 + x), which cancels for small x (14 % at x = 4e-8) | Σ_{n≥2} yⁿ/n, y = x/(1 + x), below x = 0.5, with the mass's scale taken in before the series' last factor y and the velocity's y after its division, so that nothing underflows where the result does not; ln_1p(x) − x/(1 + x) above | 3e175 → 1.8 |
| 30 | R5 | `sigma_r`, `sigma_r_filter`: 5-point Gauss-Legendre over ln k from 1e-4 to 200/R | the whole integral, from k = 0 to infinity: a closed leading term, ln k panels, the window's smooth tail and its oscillating tail by half periods ([ADR 007](007-quadrature-by-hisabs-rule.md)) | 3.3e9 → 1.7 |
| 31 | R6 | d ln σ/d ln R, in the mass functions, biases and voids: the same rule and range | the whole integral, in the same parts | 1.8e13 → 1.5 |
| 32 | R7 | A_s, and every P(k) and σ on it | from R5; NaN where σ² diverges | 2.3e9 → 2.1. For n_s = −2.8, near the end of the range, 1.0.1's A_s is 59 % too large (R26) |
| 33 | R11 | `schechter_cumulative`: 200 Simpson panels over log M up to log M*₀ + 4 | the whole integral, over ln x below x = 1 and x above | 1.3e11 → 2.8 |
| 34 | R22 | `transfer_function_eh_wiggle`: Eisenstein & Hu's G(y) as written | its series of positive terms from y = 0.5 | 72 → 4.6 |
| 35 | — | `sigma_r`, `sigma_r_filter`, and A_s with everything on it, for any finite n_s: a number its cut range sets, where the integral diverges | all three filters refuse n_s outside (−3, 4], with `InvalidStructure` (2.0.0's Gaussian and sharp k took one above 4 and failed on a NaN); A_s is NaN there, so the functions that need it fail (the maintainer's decision, 2026-12-21) | tests |

P4's part 4c confirmed R4, R10, R12, R13 and R14, and found R23 (2026-12-21). R19's δ_v is row 23.

| # | R | Rust 1.0.1 | Cyrius 2.0.0 | Worst figure, 1.0.1 → 2.0.0 |
|---|---|---|---|---|
| 36 | R4 | `integrated_sachs_wolfe`: 2[Φ(z_min) − Φ(z_max)], which cancels between neighbouring redshifts and where Φ is flat | the same difference in closed form, over a common denominator, its numerator two terms of one sign worked out from the differences of Ω_m(z)'s own terms ([ADR 007](007-quadrature-by-hisabs-rule.md)); right from Δz = 1e-300 to z_max = 1e300, where 1.0.1 fails from z ≈ 1e103 up (M6) | 1.2e12 → 3.9 |
| 37 | R10, R25 | `stellar_mass_density`: Simpson, 401 evaluations | hisab's rule over ln((1 + z′)/(1 + z)), by the distances' march with panels no wider than 0.2: 192 evaluations from z = 0 (M5, R25) | 4.2e7 → 1.3 |
| 38 | R12 | `angular_power_spectrum_limber`: 100 Simpson panels in t, χ carried node to node | the distances' march, down over ln z to the first panel that does not change the sum, each node's χ by the distances' rule (M6). At z_max = 1e70, 1.0.1 gives 2.2e-131 for l = 10, where C_l is 1.6e-6 | 2.1e10 → 2.3 |
| 39 | R13 | `sersic_profile`, n ≥ 1: b_n from Ciotti & Bertin's series to n⁻² | b_n from generated polynomials, good to the last place from n = ½ up, and below it as nearly as n itself fixes it: an ulp of n = 0.001 is 627 of b_n (M5; ADR 007) | 1.6e10 → 2.6 (b_n); 2.3e10 → 8.3 (the profile, for n to 20; its own arithmetic is row 55's) |
| 40 | R14 | `sersic_profile`, n < 1: Newton on a series, with a Lanczos ln Γ | the same polynomials as R13, so no ln Γ: `test_ln_gamma_reference` has no counterpart | within R13's figures, for n down to 0.001 |
| 41 | R23 | `halofit_nl`: the Gaussian moments by a 5-point table over a cut range; R_nl's search stopped at 1e-12 | the whole moments by hisab's rule, on one table of Δ² that every radius shares (M6); one Newton step more | 4.5e7 → 2.6 |

M4 settled SHAM, which P4 left to it, and found R24 (2026-12-21).

| # | R | Rust 1.0.1 | Cyrius 2.0.0 | Worst figure, 1.0.1 → 2.0.0 |
|---|---|---|---|---|
| 49 | R24 | `sham_stellar_mass`: the halos above M counted by 100 Simpson panels over log₁₀ M, up to 10¹⁶ M☉, so that the count tends to 0 as M does to 10¹⁶; and R5's and R11's cuts in both counts | the whole count, over ln M in panels of hisab's rule that march up with the mass function's own decay; 10¹⁶ M☉ and above still refused | 3.3e12 → 0.76: up to 9e-3 dex in log M* |

M6 found two kinds of cosmology whose C_l is no number, for which 1.0.1 returns one, and a range of z_max where it loses the number
(2026-12-22). R12's march meets all three.

| # | R | Rust 1.0.1 | Cyrius 2.0.0 | Compared by |
|---|---|---|---|---|
| 50 | R12 | `angular_power_spectrum_limber` for n_s ≥ 3, where the integral diverges at small χ: a number that its 100 panels set, 1.3e-2 at n_s = 3.5 for l = 10 and z_max = 1 | a `Computation` error. So from n_s ≈ 2.83 up, where the integral exists but k^n_s overflows before the sum has settled; sooner for a tiny z_max, at n_s = 2.5 for 1e-100 | class Q, tests |
| 51 | R12, R27 | the same where CPT92's denominator comes to 0 below z_max, in a closed universe that all but stopped expanding: D(z) has a pole there, and D², so the integral, diverges. Its panels step over it: 3.6e-7 for Ω_m = 0.3, l = 10 and z_max = 4.5, where Ω_m(z) peaks at 1,000. (With 1.0.1's closure, 2.0.0's too, the pole is at Ω_m(z) = 222.8; with row 53's it depends on the curvature) | a `Computation` error, "the growth fit has a pole below z_max" | class Q, tests |
| 52 | R12 | the same for a z_max under some 1e-108, where P(k) underflows: 0 at 1e-112 for Planck and l = 10, where C_l is 0.045 | C_l, down to a z_max of about 1e-140. Below that k² overflows, and T(k) is 0: a `Computation` error, "T(k) underflows for so small a z_max" | class Q, tests |

The audit of 2.0.0 found the following (2026-12-22, [the audit](../audit/2026-12-22-audit.md)). All are 2.0.1's. The first is in every
result of a curved cosmology away from z = 0; the others are at the ends of the range. "2.0.0 too" marks what the port had carried over.

| # | R | Rust 1.0.1 | Cyrius 2.0.1 | Change |
|---|---|---|---|---|
| 53 | R27 | `growth_factor_w`, and with it σ(R, z), P(k, z), Halofit, C_l, the integrated Sachs-Wolfe effect, `growth_rate` and every abundance and bias at z > 0: CPT92 with its Ω_Λ(z) taken as 1 − Ω_m(z), so that curvature counts as dark energy (2.0.0 too) | curvature apart, as the fit has it: Ω_Λ(z) is 1 − Ω_m(z) − Ω_k(z). The denominator over Ω_m(z) is G = s^(3/7) + 3/2 + κ + (ρ + λ)(2 + 1/s)/140, for radiation, curvature and dark energy over matter, ρ, κ and λ, and s = 1 + ρ + κ + λ. Radiation, which the fit does not know, stays with dark energy as in 1.0.1: apart too, it would put Planck's D 3.4 % low at z = 100 for 2.3 %. `growth_rate` is local, as E(z) is: it is refused only where G(z) itself is not positive | against the exact growth equation (`scripts/probes/audit_growth.py`), D for z from 0.5 to 10: 1.3 to 4.5 % too large at Ω_k = −0.05, 3.9 to 14.8 % too small at Ω_k = 0.2, and 37 % at Ω_k = 0.7 without radiation; now 0.21, 0.34 and 0.64 % at most. Flat cosmologies, the presets among them, move by their last digits |
| | | the same past the fit's pole: a negative D, σ, peak height and abundance, or a positive one beyond it (2.0.0 too) | a `Computation` error, "the growth fit has no value here: its denominator is not positive", also where the pole, or a bounce, is between 0 and z | D(3) = 1.44 for Ω_m = 0.025 and Ω_k = −0.17 |
| | | `growth_factor`, the fit without curvature: a negative D past its pole, which needs an Ω_Λ below 0 (2.0.0 too) | the same error where its denominator at z or at 0 is not positive | −9.3 at z = −0.395 for Ω_m = 1.283, just short of the turnaround |
| 54 | R28 | distances, times, the stellar mass density and C_l: a number for a z that the universe never had, before a bounce or beyond a stretch of E² < 0, where the rule's nodes miss it; and, in 2.0.0, a march that stopped in a hump of dark energy | the march's panels close in on a zero of E² down to 2^-45, a z with E² ≤ 0 between is refused, dark energy's own slope bounds a panel, and only an infinite range may end at a panel that adds nothing, once what is left is no more than about twice what is there. The age and the stellar mass density, which look only up from z, are refused for a z beyond such a stretch as well. The age is refused where its terms would leave an f64's range, from z ≈ 1.5e140 for Planck and 1e135 for dark energy alone; and every distance and time from z ≈ 1.3e154, whose square does | Ω_m = 0.05, Ω_k = −0.4, whose bounce is at z = 1.14797: χ just short of it was 1.9e-4 off, and beyond it 9,260 Mpc. w₀ = 80, w_a = −130: 2.0.0's age was 0.131 Gyr for 0.634 |
| 55 | R30 | `sersic_profile`: exp(−b_n((r/R_e)^(1/n) − 1)), whose difference cancels for a large n; and a b_n of 0 for n below 0.00047 (2.0.0 too) | the difference by `expm1` of ln(r/R_e)/n; and for a tiny n, ln b_n in the exponent | 0.111096797 for 0.111111111 at n = 1e12, r = 3 R_e, and 1 at n = 1e17; now within 7 units |
| 56 | R32 | `sfr_density_madau_dickinson` for a z above about 5e55: 0, and refused above 1e114, where (1 + z)^5.6 overflows (2.0.0 too) | the two powers as one, (1 + z)^−2.9, where the 1 in the denominator no longer counts | 0 for 5.8e-174 at z = 1e60 |
| 57 | R33 | `schechter_cumulative` for a steep or a rising slope: in 2.0.0 panels in x that x^α outran, and an end 50 past the peak; a φ* or α that is no number passed from log M*₀ + 4 on | panels over ln x that march up with the integrand's own slope, α + 1 − x; φ* and α are checked first; a peak past an f64 is refused, and an M*/M*₀ below 2^-1000. The integrand is taken over its value at its peak or its start, whose root comes in twice at the end, and so are `schechter_smf`'s two factors: apart, x^(α+1) or e^(−x) leaves an f64 where the product does not | α = −10: 1.4e-8 off, α = 50: 1.4e-8, now within 3 units. For α = 100 at log M* = 13.526 both functions gave 0, for 1.7e-39 and 2.6e-36. α = −1.2 moves by its last digits |
| 58 | — | `Cosmology::new` for an h or densities so large that `rho_crit` or `omega_lambda` is infinite: accepted, and ages and distances come out as 0 (2.0.0 too) | `InvalidStructure`; and an A_s whose σ₈² overflows is a NaN, as its comment says | h = 1e171 |
| 59 | R29 | `transfer_function_eh_wiggle`: the sound horizon's logarithm of a quotient near 1, for little matter (2.0.0 too) | the same by `log1p` of the quotient less 1, worked out without cancelling | 5.9e-12 at Ω_m h² = 1e-5; past K = 16 below 0.005 |
| 60 | R31 | `classify_hessian_morphology`, `filamentarity`: eigenvalues below 1e-30 count as 0, so a field in SI units has no structure (2.0.0 too) | only eigenvalues that are 0 do: the answer depends on their ratios alone | a filament of −8.4e-46 m⁻² was background, and its filamentarity 0 for 0.877 |
| 61 | R34 | σ(R), its slope and A_s, and Halofit's moments, for little matter: in 2.0.0 a lower end, k_lo or ln k = −22, that did not follow the turnover down | neither above 2e-6 Ω_m h/Θ² (2e-11 for n_s below −1.5) | σ²/A_s at R = 8 for n_s = −1.4: 1.3e-10 off at Ω_m = 1e-3, 17 % at 1e-6, and 350 times too small at 1e-8; for n_s = 0.965, 0.4 % at 1e-8. Δ²_NL(0.1) for n_s = 0.6: 5.4e-5 off at 1e-8 |
| 62 | R35 | σ(R) for an R above about 1e50 Mpc/h: too small, and then 0, as its square underflows | a `Computation` error for the top hat above 1e50 and for the other two filters above 1e150, where x⁶ and R² are about to overflow, and for every filter where σ² falls below 2^-960 of A_s. Below 1e50 the top hat's tail goes on by its leading term where x⁶ has overflowed | 3,000 times too small at R = 1e60 for n_s = 2, and 3 % at 1e50 for n_s = 4 |
| 63 | — | `mass_accretion_wechsler`, `mass_accretion_mcbride` at z ≤ −1: a mass, McBride's negative; γ = 0, which McBride et al. allow, refused (2.0.0 too) | z ≤ −1 is `InvalidStructure`, as everywhere else; γ = 0 is taken | — |
| 64 | — | `lagrangian_radius`, and the abundances and biases on it, for Ω_m = 0: a `Computation` error, "result is inf" (2.0.0 too) | `InvalidStructure`, "omega_m must be positive", as σ(R) says | — |
| 65 | — | `sham_stellar_mass` for a steep α and halos so rare that the match is past log M* = log M*₀ + 2.87, where the count's e^(−x) underflows: that log M*, whatever the halo (2.0.0 too) | the match (row 57's count), or, where it is past 10³ M*₀, the end of the range searched, a `Computation` error, "halo abundance is below n_gal(>10^3 M*_0); outside the search range" | α = 60, M = 10¹⁵ M☉: 13.522 at z = 14 and at 15, now 13.643 and the error |

Kept as published, by the same decision, with their documentation corrected where they are ported: `VOID_EXPANSION` 1.7 (Jennings, Li &
Hu's Eq. 14; 1.0.1's derivation gave 1.710), `DELTA_C` 1.686 (the value the fits were calibrated with), and `mass_metallicity_z`'s
−0.3 dex per unit z (a simplification; the paper 1.0.1 cites does not state it).

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
