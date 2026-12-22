# Port parity: the probes' records

What was measured, how, and what it decided. The plan's probe list is [§5 step 4](brahmanda-port-plan.md). The worst truth rows and class F
reports join as modules land.

## P1 — the language forms, and hisab's rule (2026-12-21, cyrius 6.7.24, hisab 3.6.0)

**Forms** (`scripts/probes/p1_lang.cyr`): 42 checks on raw bits, 0 failed, with the same output on x86_64 ELF, aarch64 (qemu) and PE (wine).
They cover plan §2: records of four values, copies and `_clone`; a pointer to three f64s, and a pointer with a count; a flag and fields for
an enum with data; `max`, `total_cmp` and `is_finite` on the stdlib's helpers; positional literals; an enum with a `_ =>` arm; `u32`'s range;
an error record that may be 0; and a result laid over its argument.

**The A_s cache** (D11): 8 threads meet at each of 500 empty caches, wait for one another, and ask for the value. In every run they filled
the 500 caches 2,000 to 4,000 times, so most were raced by several threads. Every thread read or worked out the same bits, and every cache
ended with them, on all three targets. No lock is needed. The aarch64 run is qemu on an x86 host, whose memory order is stronger than a
real aarch64's: the release and acquire pair is there by the language's contract, and this run cannot prove it needed.

**Two facts that shape the modules:**
- **On a `*T`, `p + n` steps n records, not n bytes, without a warning.** The probe's first version raised its flag at
  `c + offsetof(T, flag)`: that wrote 32 records past the cosmology, and crashed the PE build. A field's address is taken from an untyped
  copy: `var a = c; a + offsetof(T, flag)`. It is a rule in `CLAUDE.md` now.
- **hisab's public names have no prefix** (`minkowski` is one). A name of brahmanda's that equals one is a compile error, which D5's prefix
  avoids.

**Quadrature** (`scripts/probes/p1_quad.py`): **263 results on each target, 0 differ from the golden model** (`scripts/oracle/model/quad.py`),
at 0 ulp. The integrands are 1.0.1's: distance and lookback time at 13 redshifts in five cosmologies, age, stellar mass density, σ²(R) and
its slope at seven radii, and a rule inside a rule. The model is written from hisab's documented order of operations, with nodes and weights
solved to 100 digits.
- **The rule's frame for tiny intervals is covered now**, which §5 step 0 had left open: panels on both sides of DBL_MIN, down to z = 2^-1074.
  So are an interval wider than DBL_MAX, a sum that overflows, and an infinite sample.
- **An integrand is `f(ctx, x: f64): f64`.** It needs no word conversions, and gives the same bits as D10's form that returned a word.
- A failure inside an integrand reaches the result as a NaN, and the context keeps its code and place.
- Nothing is allocated: 0 bytes over every integral and 20,000 more.
- **Planted faults**: without the frame 12 rows move, without the compensation 117, with one weight an ulp off 12, without the rule for an
  overflowed sum 3. A changed `lib/hisab.cyr` does not compile at all, because builds are `--locked`.

## P2 — the math functions (2026-12-21, ganita 1.5.1 in cyrius 6.7.24, pramana 2.0.2, MPFR 4.2.2)

`scripts/oracle/cr_verify.py`, the full run: **3,035,108 arguments on each of the three targets, 0 mismatches**, and the same bits on every
target.

| Whose | Function | Arguments a target | Result |
|---|---|---:|---|
| ganita | `exp` | 181,108 | correctly rounded |
| ganita | `expm1` | 180,902 | correctly rounded |
| ganita | `ln` | 201,654 | correctly rounded |
| ganita | `log1p` | 200,622 | correctly rounded |
| ganita | `log10` | 201,654 | correctly rounded |
| ganita | `sin` | 200,723 | correctly rounded |
| ganita | `sincos` | 200,723 | correctly rounded |
| ganita | `cbrt` | 195,020 | correctly rounded |
| ganita | `pow` | 400,441 | correctly rounded; the spec's 24 literal exponents, 10^y, and `powi`'s −4, −2, 3 and 4 among them |
| pramana | `erfc` | 1,012,041 | correctly rounded, over the whole domain. The fast path declined 25,710; the accurate path was forced on 9,927 |
| pramana | P(a, x), Q(a, x) | 60,220 | within 0.66 and 0.67 ulp (mean 0.24 and 0.23), a from 1e-3 to 1e5, 45 % of them beside b_n |

- **The copies are made by a script** (`scripts/vendor_pramana.py`): 38 functions and 29 tables from the tag, at pinned hashes. The 27
  kernels under them are ganita's own, and the script checks that ganita's text is pramana's.
- **Planted faults**: 11 in the two copied files. The suite and the verifier catch six. The other five cannot change a result: a wider
  threshold only sends more arguments to the accurate path, 2 − 2^-53 rounds to 2 as 2 − 2^-54 does, either branch is accurate at x = 1.1, and
  two constants act below 2^-102. The files' recorded hashes catch all 11.
- The self-test (`--tamper`) reports a planted error and exits 1, for a rounded function and for the gamma.

**Again in M1 part 1, through the wrappers** (`src/mathx.cyr`), which are what the formulas call, and with `powi` (x^n rounded once:
tara's integer form for n from 3 to 40, ganita's pow beside it): 3,435,969 arguments on each target, 0 mismatches. `powi` alone had
400,861, over n from −4 to 40 and every binade that keeps the result in or beside the binary64 range. The gamma's worst is unchanged.

## P3 — constants, presets and fits against their sources (2026-12-21)

`scripts/oracle/published.py` reads **20 sources at pinned sha256**: CODATA 2022 and the IAU's resolutions on the au, the parsec and
(GM)☉, and 16 papers read from the LaTeX their authors put on arXiv, so a number is the text they typed. A reader finds each number by
the equation as written, and raises on no match or on two different ones. `published.txt` records what each reader found, and
`scripts/oracle/constants.py` judges 1.0.1 by that record, with neither the files nor the network. Every cited equation and table number
was counted in the LaTeX.

**All 582 float literals of the library are accounted for.** Each one is a constant, a preset value or a fit coefficient with its
source, or else a guard, a unit, or a formula's number for P4's truth gate.

**Every fit coefficient is its paper's.** 276 numbers in 19 functions, compared in the order the code writes them, with the code's
structure between them, so a digit, a sign or a swap would show. They are Eisenstein & Hu's fits (Eqs. 2–31), CPT92's growth as Eisenstein
& Hu write it, Smith et al.'s Eqs. C2–C18, Tinker et al. 2008 (Table 2, Eqs. 5–8) and 2010 (Table 2), Dutton & Macciò's Eq. 8, Wechsler
et al.'s c₁, the switch in Jennings, Li & Hu's Eq. 8, Tremonti et al.'s Eq. 3, Madau & Dickinson's Eq. 15, Ciotti & Bertin's Eq. 18, and
the top-hat window's Taylor series. **None differs.**

**17 values are not their source's: 8 constants and 9 preset values.** The maintainer accepted the source's value for each (the list
below); ADR 003 rows 14–23 hold them.

| 1.0.1 | has | the source's | change | source |
|---|---:|---:|---:|---|
| `HBAR` | 1.054571817e-34 | 1.0545718176461565e-34 | +6.1e-10 | h/2π, CODATA, exact |
| `MPC_M` | 3.085677581e22 | 3.085677581491367e22 | +1.6e-10 | 10⁶ × 648000/π au: IAU 2015 B2, IAU 2012 B2, exact |
| `MPC_KM`, `KPC_M` | 3.085677581e19 | 3.085677581491367e19 | +1.6e-10 | the same, in km and in kpc |
| `M_SUN` | 1.989e30 | 1.9884098706980507e30 | −3.0e-4 | (GM)☉/G: IAU 2015 B3, CODATA |
| `DELTA_V` | −2.717 | −2.717180343837887 | +6.6e-5 | the EdS shell crossing that Jennings, Li & Hu derive (App. A) |
| `ST_BIG_A` | 0.3222 | 0.3221836349595294 | −5.1e-5 | 1/(1 + 2^−p Γ(1/2 − p)/√π): Sheth & Tormen define A as the normalisation |
| `T_CMB_DEFAULT` | 2.725 | 2.72548 | +1.8e-4 | Fixsen 2009 |
| `planck2018` Ω_b | 0.049 | 0.04930923051184742 | +6.3e-3 | the abstract's Ω_b h² over h² |
| `planck2018` Ω_r | 9.14e-5 | 9.209605450980756e-5 | +7.6e-3 | photons and 3.046 massless neutrinos at T₀ = 2.7255 K |
| `planck2018` T₀ | 2.725 | 2.7255 | +1.8e-4 | the temperature the paper takes |
| `wmap9` h | 0.693 | 0.6932 | +2.9e-4 | Hinshaw et al. 2013, Table 4, WMAP+eCMB+BAO+H₀ |
| `wmap9` Ω_m | 0.286 | 0.2865 | +1.7e-3 | 1 − Ω_Λ of the same column |
| `wmap9` Ω_b | 0.047 | 0.04628 | −1.5e-2 | the same column |
| `wmap9` Ω_r | 8.5e-5 | 8.706246563004867e-5 | +2.4e-2 | photons and 3.046 massless neutrinos at T₀ = 2.72548 K |
| `wmap9` n_s | 0.965 | 0.9608 | −4.4e-3 | the same column; 0.965 is Planck's |
| `wmap9` T₀ | 2.725 | 2.72548 | +1.8e-4 | the temperature the paper takes |

Unchanged, each with its source: `C`, `G`, `K_B`, `C_KM_S`, `GYR_S`, `DELTA_C`, `ST_A`, `ST_P`, `TINKER_DELTA`, `VOID_EXPANSION`, and the
other eleven preset values. `G` is the same in CODATA 2018, which 1.0.1 cites, and in 2022.

- **Where two sources give the same number, they are compared.** Jennings, Li & Hu's η_sc, 1 + Δ_sc, expansion and δ_v are checked against
  their own formulas. δ_c is 1.686 in three papers, and Sheth & Tormen's 1.68647 is (3/20)(12π)^(2/3). The parsec and ħ as printed are
  checked against their definitions, and Wechsler's c₁ against 8.2/S. They all agree.
- **The self-test**: 505 numbers, each of 1.0.1's audited literals and each recorded source number the audit reads, had its last digit
  changed, one at a time. The audit reported every one.
- **Not compared, because 2.0 does not port them**: 1.0.1's own kernels and their tables. They are the Chebyshev `erfc` (D12), Simpson and
  the 5-point Gauss-Legendre nodes (D9), and the Lanczos ln Γ (R14).
- **The guards have no source.** These are σ(R)'s range and panels, the Halofit moments' range, `growth_rate`'s step and SHAM's 10¹⁶ M☉,
  among others. P4 settles each (R3, R5, R6, R11, R12) or ports 1.0.1's.
- **P4 checks the integer exponents.** 1.0.1 writes Θ⁻⁴, (ks/5.4)⁴ and (4/y)⁴ as `powi`, which have no float literal, so P4's truth gate
  checks them against the same records.

**Decided 2026-12-21**: the maintainer accepted every proposal ("Accept all").

| What | What P3 found | Accepted |
|---|---|---|
| `M_SUN` | 1.989e30, cited as "IAU 2015 nominal", is 3.0e-4 above (GM)☉/G = 1.98841e30, which falak and tara use | (GM)☉/G (R15) |
| `MPC_M`, `MPC_KM`, `KPC_M`, `HBAR` | each is cut after ten digits; the definitions are exact | the definitions, rounded once (R15) |
| `T_CMB_DEFAULT` and the presets' T₀ | 1.0.1 cites no source for 2.725 K. Fixsen 2009 measures 2.72548 K, which WMAP9 takes; Planck 2018 takes 2.7255 K | Fixsen's value for the default, and each preset its paper's (R17) |
| `planck2018()` Ω_b | 0.049, where the abstract's Ω_b h² = 0.0224 over h² = 0.674² is 0.04931 | Ω_b h²/h² (R17) |
| Both presets' Ω_r | 9.14e-5 and 8.5e-5 have no source. Photons and 3.046 massless neutrinos at each paper's T₀ give 9.21e-5 and 8.71e-5. Planck's baseline makes one neutrino massive (0.06 eV), which E(z) has no term for | photons and N_eff = 3.046 massless species, documented as E(z)'s simplification (R17) |
| `wmap9()` | n_s 0.965 and Ω_b 0.047 are not Table 4's; h and Ω_m are its values, cut | Table 4's column as printed (R16) |
| `ST_BIG_A` | Sheth & Tormen print no A: they define it as the normalisation, 0.3221836. 0.3222 is that to four digits, 5.1e-5 high | the normalisation, which is what the paper states (R18) |
| `DELTA_V` | −2.717 is the four digits Jennings, Li & Hu print of the EdS shell crossing they derive, −2.7171803. Sheth & van de Weygaert's −2.81 is the value they correct | the derived value (R19) |
| `VOID_EXPANSION` | 1.7 is what Jennings, Li & Hu's Eq. 14 and Sheth & van de Weygaert write. 1.0.1 documents it as (1 − 0.8)^(−1/3), which is 1.710; shell crossing, which gives δ_v, gives 1.697 | keep 1.7 as published, and correct the documentation |
| `DELTA_C` | 1.686 is the value the mass functions and biases were calibrated with (Tinker et al. 2010, Sheth & van de Weygaert, Jennings, Li & Hu); EdS's is 1.686470 | keep 1.686, and say so |
| `mass_metallicity_z`'s −0.3 dex per unit z | It is cited to Zahid et al. 2014, but that paper (arXiv:1310.4950) states no such rate. Its only "0.3 dex" are about calibrations and stellar masses | keep it as a documented simplification, and remove the citation |

## P4 — the conflict sweep (part 4a: the background and the windows, 2026-12-21)

P4 runs the truth gate over every function: the model, the binary64 formula the port will use, against the exact mathematics. It goes
in three parts along the milestones (4a here, 4b and 4c), and fixes K at the end from the whole distribution.

**The machinery**, from falak 2.0.1, re-pointed:
- `scripts/oracle/truth/real.py`: MPFR at 256 bits.
- `truth/integrate.py`: double-exponential quadrature in that arithmetic. A level is accepted when it agrees with the one before to
  1e-33, and no convergence raises: a truth that cannot be had is reported, never passed. It is good to 1e-73 on integrals with known
  values, endpoint branch points included.
- `truth/background.py`: the truths, written from the documented definitions, in variables of their own (z for distances, a for the age).
- `model/num.py`, `model/cosmology.py`, `model/background.py`: the models, in 1.0.1's order of operations except where a repair
  changes it.
- `truth/cases.py` and `truth_check.py`: the sampling and the gate. A row's figure is |model − exact| / (1 ulp + the input spread), and a
  cosmology's every field is an input.

**Results**, the worst figure in K's units, over the rows drawn:

| Function | Rows | Worst, 2.0 | Worst, 1.0.1's form | Change |
|---|---:|---:|---:|---|
| `dark_energy_eos`, `dark_energy_density_ratio`, `hubble_parameter_ratio` | 384 | 0.82 | the same | — |
| `growth_factor_w` | 950 | 3.0 | 26 | R20 |
| `growth_factor` | 937 | 2.9 | 34 | R20 |
| `growth_rate` | 478 | 6.4 | 1.1e12 | R3 |
| `comoving_distance` | 210 | 0.92 | 2.0e7 | R8 |
| `luminosity_distance`, `angular_diameter_distance`, `distance_modulus` | 159 | 1.6 | 1.8e8 | R8 |
| `comoving_volume_element` | 53 | 1.5 | 4.4e7 | R8 |
| `lookback_time` | 53 | 0.80 | 2.6e7 | R8 |
| `age_of_universe` | 212 | 1.3 | 1.1e5 | R9 |
| the top-hat window | 3,007 | 1.9 | 233 | R2 |
| its derivative | 307 | 2.6 | 2.8e5 | R2 |
| the Gaussian window | 3,000 | 0.50 | the same | — |
| `from_valid_params`'s H₀, ρ_crit and Ω_Λ | 3,000 | 2.3 | the same | — |

The rows reach z = 1e10 and the far future (z → −1), with cosmologies around and far from the presets: Ω_m from 0 to 2, Ω_k to ±0.2,
Ω_r from 0 to 1e-2, w₀ from −1.5 to −0.5, w_a to ±0.8, and each at its edges.

**What P4 settled:**
- **R2 (the top-hat window)**: the Taylor series through x^26, below |x| = 2, with each coefficient rounded once and summed by Horner's rule.
  1.0.1's switch at 0.1 leaves the closed form cancelling just above it, by up to 2.6e-14 in W and 6.8e-11 in W′, relative.
- **R3 (`growth_rate`)**: the CPT92 fit differentiated, in closed form. d ln Ω_m(z)/d ln a = (r₄ − k₂ + 3w l₀)/E², which does not cancel
  in matter domination. 1.0.1's central difference is 5.4e-10 off at Planck's z = 0, and far more elsewhere.
- **R8 (distances and lookback time; its panels, and R9's, are replaced by R25's march, below)**: hisab's rule over u = ln(1 + z), in max(8, ⌈u/0.75⌉) panels. That is 128 evaluations to z = 402,
  160 at z = 1100, and 496 at z = 1e10, against 1.0.1's 401. 1.0.1's Simpson is off by up to 3e-9 at z = 1e5, and by far more at 1e9.
- **R9 (the age)**: a graded mesh over s = √a, 912 evaluations (1.0.1: 801). No uniform mesh holds the rule within an ulp for every
  cosmology: 64 uniform panels still reach 1.1e3 ulp ([ADR 007](../adr/007-quadrature-by-hisabs-rule.md) has the probe's table).
- **R20, found by P4: the CPT92 denominator.** As written, x^(4/7) − y + (1 + x/2)(1 + y/70) with x + y = 1 is 1/70 at x = 0, from terms
  near 1. Where Ω_m(z) is small (early radiation domination, the far future, Ω_m near 0) it loses up to 34 ulp. The same expression as
  x^(4/7) + 1.5x + y(2 + x)/140 has no cancelling term for 0 ≤ x ≤ 1.

**The rules were chosen by measurement** (`scripts/probes/p4_rules.py`). It takes 400 cosmologies and redshifts, works out each truth
once, and counts each candidate rule's own error in ulps of the exact value, without the spread. The tables are in ADR 007.

**Outside the documented range**, and so not drawn:
- **E² < 0 inside the range.** Such a cosmology bounces, and the integral has no real value. A rule whose nodes miss the negative stretch
  returns a number anyway, in 1.0.1 and in the model; 4c takes this up with the rest of the edges.
- **The age of a universe of dark energy alone.** With no matter, radiation or positive curvature, its integrand goes like
  a^(3(1 + w₀ + w_a)/2 − 1) at a = 0, and 1.0.1 accepts it whenever w₀ + w_a > −1.

## P4, part 4b: linear power and halos (2026-12-21)

**σ(R)'s truth is the whole integral**, from k = 0 to infinity (`truth/power.py`):
- below x = kR = 4, Gauss-Legendre over decades of ln k, each piece checked against its halves to 2^-115;
- above, W² is split exactly into a smooth part, (9/2)(x² + 1)/x⁶, integrated to infinity, and an oscillating part, summed over half
  periods and extrapolated by Wynn's ε-algorithm, as QUADPACK's QAWF does. The slope's integrand splits the same way.

Split at kR = 4 and at kR = 10, it agrees with itself to 1e-37. `truth/sigma.c` is the same algorithm in C and MPFR, 8 to 10 times
faster. It agrees with the Python one to 1e-67 or better on 16 checks, and serves the gate. The moved truths of the input spread run at
2^-80, since only their difference from the row's truth counts.

**Results**, the worst figure in K's units:

| Function | Rows | Worst, 2.0 | Worst, 1.0.1's form | Change |
|---|---:|---:|---:|---|
| `transfer_function_eh` | 400 | 3.6 | — | the default T₀ (R17) |
| `transfer_function_eh_wiggle` | 798 | 4.6 | 59 | R22 |
| `primordial_power` | 400 | 0.36 | — | — |
| `power_spectrum_amplitude` (A_s) | 16 | 2.1 | 2.3e9 | R7 |
| `linear_power_spectrum` | 15 | 0.95 | — | R7 |
| `sigma_r`, top hat | 16 | 1.7 | 3.3e9 | R5 |
| `sigma_r_filter`, Gaussian and sharp k | 32 | 4.4 | — | R5 |
| σ and d ln σ/d ln R, for the mass functions | 16 | 1.5 | 1.8e13 | R6 |
| `nfw_density` | 404 | 1.0 | — | — |
| `nfw_enclosed_mass`, `nfw_circular_velocity` | 3,008 | 1.8 | 3e175 | R1 |
| `virial_radius`, `lagrangian_radius`, `concentration_dutton_maccio` | 1,200 | 2.9 | — | — |
| `peak_height` and the three mass functions | 41 | 2.7 | — | R5–R7, R18 |
| the three biases | 36 | 5.9 | — | R5–R7 |
| the accretion functions | 1,200 | 0.97 | — | — |
| `schechter_smf` | 1,500 | 0.70 | — | — |
| `schechter_cumulative` | 1,506 | 2.8 | 1.3e11 | R11 |

A row of σ costs some 3 s of truth, so those cases have 10 to 16 rows each. The gate draws more in 4d. The two Schechter rows were
run again in 4d, with the truth's inputs taken exactly (from 100 and 126 rows: 0.29 and 1.5).

**What P4 settled:**
- **R5 and R6, σ²(R) and its slope.** The model takes the truth's parts with hisab's rule, chosen by `scripts/probes/p4_sigma.py`:
  - below k_lo = min(1e-7, 1e-6/R) h/Mpc, the closed leading term;
  - to x = 4, panels in ln k no wider than 1;
  - the smooth part over s = ln(x/4), past the transfer function's turnover and then 45/(5 − n_s) e-folds;
  - the oscillating part over 48 half-periods, the partial sums averaged 24 times (Euler's transform).

  About 1,200 evaluations each, against 1.0.1's 1,000. The low range's few ulps come from evaluating T(k), not from the rule: writing
  k^(3+n_s) as a pow instead of 1.0.1's exp((3 + n_s) ln k) changed less than an ulp, so 1.0.1's form stays.
- **R7, A_s.** It follows from R5. A_s is NaN where σ² diverges, so P(k) fails there instead of returning a number.
- **R1, NFW's mass factor.** Below x = 0.5 it is Σ_{n≥2} yⁿ/n with y = x/(1 + x); above, ln_1p(x) − x/(1 + x). In 4d the series
  also stopped underflowing early: the mass takes its scale in before the series' last factor y, whose square alone is subnormal from
  x ≈ 1e-154, and the circular velocity takes that y after its division, since the mass underflows from x ≈ 1e-160 and the speed
  only near 1e-320. The rows of this table were run again in 4d, with the truth's inputs exact.
- **R11, Schechter's count.** The whole integral φ* ∫ x^α e^(−x) dx, over ln x below x = 1 and over x above, 50 e-folds past the peak.
  1.0.1's mesh could not follow the cutoff: 7 % at log M* = 13, and up to 1.3e11 in K's units.
- **R22, found by P4: Eisenstein & Hu's G(y)** (Eq. 15). Its two terms cancel to leading order, about 150× at Planck's y ≈ 3. With
  u = 1/√(1 + y), it is 8y Σ_{n≥1} n u^(2n+1)/((2n+1)(2n+3)), every term positive, summed from y = 0.5. The worst figure falls from
  59–72 to 4.6, and its 99th percentile from 19 to 2.8.
- **R18 applied.** Sheth & Tormen's A is the normalisation, in the model and the truth.

**Decided 2026-12-21** (the maintainer: "Accept the proposal"):
- **σ(R) outside convergence.** The whole integral exists only for −3 < n_s < 5 (top hat) or −3 < n_s (Gaussian, sharp k). 1.0.1
  returns a number for any finite n_s, set by its cut range. Past about n_s = 4.4 the smooth tail runs so far that k^(3+n_s) overflows;
  the gate has drawn n_s from −1 to 3. So the top hat refuses n_s outside **(−3, 4]**, and the Gaussian and sharp k refuse n_s ≤ −3,
  each with `InvalidStructure`. A_s is NaN there, so every function that needs it fails rather than returning a number (ADR 003 row 35).

**Moved:**
- **SHAM moves to 4c.** Its halo abundance integrates the mass function over mass, and at high z the integrand falls by hundreds of
  orders of magnitude across a uniform mesh. So its panels must follow the cutoff, as Schechter's do. Its truth also nests σ inside an
  integral, too costly at today's speed. It goes with Limber's C_l, which has the same nested shape.

## P4, part 4c: the web, galaxies, Halofit and the angular functions; K (2026-12-21)

**Results**, the worst figure in K's units:

| Function | Rows | Worst, 2.0 | Worst, 1.0.1's form | Change |
|---|---:|---:|---:|---|
| `void_radius_mpc`, `density_contrast`, `two_point_correlation_power_law`, `filamentarity` | 2,400 | 0.69 | — | — |
| `void_density_profile_hsw` | 600 | 1.2 | — | — |
| `minkowski_functionals` | 600 | 2.3 | — | erfc correctly rounded (D12) |
| `void_abundance_svdw` | 8 | 1.5 | — | R5, R6, R19 |
| Sersic's b_n | 82 | 1.6 | 1.6e10 | R13, R14 |
| `sersic_profile` | 75 | 3.7 | 2.3e10 | R13, R14 |
| `faber_jackson_ratio`, `tully_fisher_ratio` | 1,200 | 0.15 | — | — |
| `mass_metallicity_tremonti`, `mass_metallicity_z` | 1,200 | 3.2 | — | — |
| `sfr_density_madau_dickinson` | 600 | 11.6 | — | — |
| `stellar_mass_density` | 49 | 0.98 | 4.2e7 | R10 |
| `sachs_wolfe` | 600 | 0 | — | — |
| `integrated_sachs_wolfe` | 300 | 2.8 | 1.2e12 | R4 |
| `halofit_nl` | 6 | 2.6 | 4.5e7 | R23 |
| `angular_power_spectrum_limber` | 3 | 0.74 | 2.1e10 | R12 |

**What P4 settled:**
- **R4, the integrated Sachs-Wolfe effect.** It is 2[Φ(z_min) − Φ(z_max)], which cancels between neighbouring redshifts and where Φ is
  flat; near z ≈ 11, where radiation turns Φ over, 1.0.1 is 1.2e-4 off over Δz = 1e-7. The port computes −2∫ Φ′ dz with
  Φ′ = Φ(1 − f)/(1 + z), and 1 − f comes straight from R3's closed form, so no factor cancels. The truth carries the difference at
  192 bits beyond the redshifts' separation.
- **R10, the stellar mass density**: 8 panels of hisab's rule over z, 128 evaluations (1.0.1: 401).
- **R12, Limber's C_l.** The outer integral over t, with z = z_max t², takes the age's graded mesh, since the integrand goes as t³ ln²t
  at t = 0. Each node's χ comes from R8's rule. 1.0.1 is 2.3e-5 off at l = 1 and 7e-7 at l = 10. The truth carries χ exactly from
  panel to panel, and its 24- and 32-point rules agree to 6e-31 or better.
- **R13 and R14, Sersic's b_n**: solved for every n by Newton in ln b on P(2n, b) = 1/2. The slope a(P(a, b) − P(a + 1, b)) needs no Γ.
  It is within 2 ulp of the exact root from n = 0.05 to 10. 1.0.1 is 5.5e-7 off at n = 1 (its series) and 7e-15 at n = 0.05 (its
  Lanczos ln Γ). The model takes MPFR's P as a stand-in for pramana's, within 0.67 ulp (P2). The bits gate takes pramana's own bits in
  M5.
- **R19, δ_v**, as P3 derived it, in the void abundance.
- **R23, found by P4: Halofit's moments and R_nl.** 1.0.1 tabulates the Gaussian moments once with its own 5-point rule over a cut
  range, and stops the search for R_nl at |ln σ²| < 1e-12. The port takes the moments as whole integrals by hisab's rule (D9), with
  panels in ln k no wider than 0.25 up to kR = 7.5, and one Newton step more after 1.0.1's stop. The truth's R_nl is the exact root, on
  moments that `truth/sigma.c` now gives too.

**K is 16**, falak's value ([ADR 004](../adr/004-two-gates-truth-and-bits.md)). Over every function the worst is 11.6, ψ(z): its exponents
2.7 and 5.6 are not binary64 numbers, and their rounding grows with ln(1 + z). Then `growth_rate` 6.4, Tinker's bias 5.9, the BAO
transfer function 4.6, and every other function 4.4 or less.

**SHAM is left to M4.** Its halo abundance integrates the mass function over mass, and at high z the integrand falls by e^-70 a dex
where it starts. Its panels have to march up from log M_h with widths that follow the cutoff, and stop where the rest no longer counts.
Choosing their counts means comparing against a reference of thousands of mass functions. The Python model takes about 0.3 s for each,
and the truth nests σ in the integral. In M4 the port gives the speed, and the truth uses an interpolant of σ(R) per cosmology. Each
mass function, and the Schechter count it is matched to, already passes the gate.

**Settled in M4 (2026-12-21), R24.** `scripts/probes/m4_sham.py` holds the march to a much finer one, at the port's speed, over 200
halos from 1e8 M☉ to 1e16 and z = 0 to 20 in cosmologies drawn as the gate draws them:
- **The variable**: over log₁₀ M, as 1.0.1 has it, every setting is about 1e-14 off at the median, since a node near 12 is rounded to
  2e-15 dex and the integrand falls by tens to hundreds of e-folds a dex. Over t = ln(M/M_h) it is under 1e-15, and `exp` costs a
  quarter of `powf`.
- **The panels**: from 6 to 18 e-folds of decay each, and up to a cap of 3, the march is within the rounding of its mass functions.
  A cap of 3.5 is 1e4 times that off at z = 0. The port takes 10 e-folds and a cap of 2.
- **The range**: whole. 1.0.1 stops at 10¹⁶ M☉, a guard with no source (P3), where the count of halos above it is not 0.
- **The truth**: an exact n(>M) is some 200 exact mass functions, 20 s, so it needs no interpolant. Halving its panels moves it by
  1.4e-30 of itself at most, over four halos to z = 12. The gate's rows are at 0.76 or less, of K = 16; 1.0.1's form reaches 3.3e12,
  9e-3 dex in log M*.

**Revised in M5 (2026-12-21).** The truth gate was run over cosmic_web.rs and morphology.rs with up to twenty times P4's rows:
- **Sersic's b_n (R13, R14)**: P4's Newton solver called pramana's incomplete gamma six times, 36 µs, and the model could not give its
  bits. b_n is a smooth function of n once Ciotti & Bertin's a − 1/3, or −ln 2/a in ln b, is taken out, so nine polynomials of 24 terms
  give it (`scripts/oracle/sersic_fit.py`): 2.6 at worst for n from 0.001, where the solver was at 1.6 from 0.05. The gate now draws n
  from 0.001. That showed the truth's own Newton stopping early where b is below 1e-140; it now solves in ln b.
- **`stellar_mass_density` (R10)**: 76 at worst on 316 rows, where P4 saw 0.98 on fewer. Its 8 even panels in z are too coarse for Ω_m
  above about 1.5. Over ln((1 + z′)/(1 + z)), at most 0.2 a panel: 1.3.
- **R8's distances (R25)**: the same sweep over them found 10 of 4,800 cosmologies above 8 units of 2^-53, and up to 1.5e-6, relative,
  over two sweeps. In each E² dips near 0 between z = 0 and the redshift asked for. Settled next:

**R25, the march (2026-12-21).** The distances, the times and the stellar mass density no longer have fixed panels
([ADR 007](../adr/007-quadrature-by-hisabs-rule.md) says why the march follows ln E²):
- **The probe** (`scripts/probes/m5_meshes.py`, 10 s): P4's fixed panels and the march against panels far finer, over 925 of the truth
  gate's draws and 288 cosmologies tuned to loiter, whose E² falls to between 0.1 and 1e-6 of its terms' size. A unit is 2^-53,
  relative, times that share, since a term's rounding is 1/share of E².

  | Integral | Drawn, fixed → march | Loitering, fixed → march |
  |---|---|---|
  | distance | 6.7e7 → 5 | 1.2e11 → 0.18 |
  | age | 2.4e4 → 10 | 2.2e10 → 0.59 |
  | stellar mass density | 62 → 5 | 9.6e9 → 0.18 |

- **The truth gate** has four cases that loiter, two for the times, and all are at 0.6 or less, of K = 16. Its own integrals are now
  split at E²'s dips, without which tanh-sinh does not converge there.
- **The age's ends**: written over 1 + z, the march gave an age of 0 from z = 1e77 on, where E² overflows, and refused dark energy alone
  with w near −1. No row had reached either. Over a²E², with dark energy's tail in closed form, both are right, and a truth case,
  `background.age_of_universe.far`, draws them: 2.4 at worst, on 120 rows. 1.0.1 is right in the first and gives 138 Gyr for 233 in the second.
- **An example**: Ω_m = 0.05, Ω_k = −0.274391, h = 0.7. χ(10) is 95,519.907 Mpc; 1.0.1 gives 95,413.302, and M2's panels gave
  91,380.025, 4.3% low.

**M6: Limber, the integrated Sachs-Wolfe effect, Halofit's moments, and steep spectra (2026-12-22).** P4 had chosen these rules on a few
rows. Swept over more cosmologies (`scripts/probes/m6_meshes.py`, about a minute), two of the three failed. The figures are the rules' own
errors in units of 2^-53, for loitering cosmologies times the least share E² has of its terms:

  | What | Rows | P4's rule, worst | 2.0.0's, worst |
  |---|---:|---|---|
  | Limber (R12), drawn | 117 | 1.4e12 | 12 |
  | Limber, loitering | 50 | 3.4e12 | 3.3 |
  | Limber, Ω_m(z) peaking at 200 | 24 | 1.9e10 | 1.4 |
  | the integrated Sachs-Wolfe effect (R4), loitering | 72 | 8.8e18 | 3.5 |
  | Halofit's moments (R23), drawn | 144 | 6, on 92 panels | 10, on 46 |

- **The integrated Sachs-Wolfe effect** is a closed form now. On the drawn rows it passes 16 of these raw units 15 times in 144, P4's
  integral 70 times. Eleven of the 15 have z_max = 1.7e-316, where the value is a denormal number; in the others the inputs cancel. The
  truth gate, which allows for both, has it at 3.9 on 399 rows and 1.6 on 198 that loiter.
- **Limber's C_l** is at 2.3 in the truth gate on 24 drawn rows, a z_max of down to 1e-120 among them, and at 0.7 on 24 that loiter; a quarter of
  the second kind have Ω_m(z) peaking between 150 and 221, next to the growth fit's pole at 222.8. With Ω_m(z) peaking at 221, the march that
  leaves the pole out of its bend is 1.4e12 units off, and this one 119, at a depth where one ulp of an input is worth more. The truth takes 1 or
  2 s a row in place of over a minute, and its 24-point rule agrees with its 32-point one to 1e-41.
- **The `__float128` reference** still agrees with every truth, to 7.4e-30 at worst, over 354 rows. Against it M6's rules are 3.8 ulps off at
  most for the integrated Sachs-Wolfe effect (20 rows) and 7.8 for C_l (3 rows), and 11 for the three moments (20 rows each).
- **Found while testing the port**: the march first ended at the first panel that did not change the sum, even a sum of 0. From z_max = 1e70
  up D² underflows at the first nodes, so C_l came out as 0. The march now needs a sum before it may end. 1.0.1 gives
  2.2e-131 at z_max = 1e70, for l = 10, where C_l is 1.6e-6.
- **Found on a last read of the port**: that rule left nothing to end a sum that is 0 throughout, so the march ran on to a NaN. A σ₈ below
  1e-162, whose A_s is 0, was refused where 1.0.1 rightly gives 0; and so was a z_max under 1e-108, where P(k) underflows. A_s now
  comes in at the end, and T(k)/(χ χ_max) twice in place of P(k)/χ², so the integrand has C_l's own size. C_l is right down to a z_max of
  1e-140, 5 units at worst on 8 rows against the truth, where 1.0.1 gives 0 from 1e-112 down. Below that k² overflows, so T(k) is
  0, and at 1e-155 a value would be 35% off: C_l is refused.
- **R26, steep spectra**: a planted fault that no row caught led to n_s near −3, which the truth gate had never drawn: its n_s began at −1.
  A_s, σ(R) and Halofit's moments were past K from n_s ≈ −2.1 down:

  | n_s | A_s, before → after | σ(100), before → after |
  |---:|---|---|
  | −2.0 | 4.3 → 0.8 | 3.6 → 0.2 |
  | −2.3 | 275 → 0.6 | 138 → 1.5 |
  | −2.5 | 3.5e3 → 1.3 | 1.8e3 → 0.2 |
  | −2.8 | 1.5e5 → 0.5 | 7.6e4 → 1.4 |

  Five new cases, 1.6 at worst, hold it. The truth's own integral stops converging at n_s ≈ −2.9, so from there to −3 Halofit's moments
  are held to a longer and finer mesh instead: 2 units at n_s = −2.99. For n_s of −1.5 and above, no bit of A_s or σ(R) has moved.

## P5 — 1.x JSON documents read back (2026-12-21, bayan 1.11.7 in cyrius 6.7.24)

`scripts/probes/p5_json.py`, with the model's serde_json text of each type (`scripts/oracle/model/jsontext.py`):
- **serde_json's own text**: the model's text agrees with all 15,046 values of bayan's recorded fixture.
- **Round trips**: 260 documents of 8 types. The types are the three records, the four enums, and `CosmologyParams`, the ten fields
  `Cosmology` is read through. The documents use plain, special and random values, every enum variant, and 1.0.1's two presets as it
  writes and reads them. A Cyrius driver parses each with bayan, walks the tree in order and writes it back with serde_json's printers.
  **0 of 260 documents and 0 of 40,027 values differ, on x86_64 ELF, aarch64 (qemu) and PE (wine).**
- **A 1.x `Cosmology` read by the port and written again**: of 2,002 documents (the presets and 2,000 drawn cosmologies), `h0_si` and
  `rho_crit` change in every one, and nothing else changes. They are recomputed with R15's `MPC_KM`. The ten primary fields and
  `omega_lambda` come back as they were, as [ADR 006](../adr/006-json-byte-compatible-with-1x.md) says.

The codecs themselves (missing fields, wrong types, `Cosmology`'s validation on read) are M1's and M2's.

## P6 — what it will cost (2026-12-21, cyrius 6.7.24, ganita 1.5.1, pramana 2.0.2)

`scripts/probes/p6_cost.py` counts the transcendentals each of the 25 benches calls, in the model's form of the port with P4's repairs.
It then times each primitive in Cyrius on one pinned core. The load average was 2.2 before and after, above the probe's 1.5 mark, from
long-lived processes using little CPU. The seven processes' minima spread by 0 to 2 %, and the primitives falak also measures came in 3
to 6 % above falak's quiet-host figures. √ is an instruction and is not counted.

| Primitive | ns | Primitive | ns | Primitive | ns |
|---|---:|---|---:|---|---:|
| `exp` | 23 | `ln` | 39 | `sin`, `cos` | 66 |
| `exp_m1` | 28 | `ln_1p` | 59 | `sin_cos` | 86 |
| `powf` | 94 | `log10` | 49 | `erfc` (pramana's) | 836 |
| `powi`, n = 3 to 40 | 11 | `cbrt` | 78 | P and Q (pramana's incomplete gamma) | 5,992 |

| Bench | Rust 1.0.1, ns | Calls in the port | Floor in Cyrius, ns | Floor / Rust |
|---|---:|---|---:|---:|
| `nfw_density` | 2.3 | none | 0 | — |
| `sersic_profile` | 22.0 | 6 P and Q, 5 exp, 1 powf, 1 ln | 36,206 | 1,646× |
| `growth_factor` | 32.7 | 2 powf | 189 | 5.8× |
| `growth_factor_w` | 35.0 | 2 powf, 2 powi | 211 | 6.0× |
| `growth_rate` | 56.0 | 2 powf | 189 | 3.4× |
| `transfer_function_eh` | 59.3 | 4 ln, 1 powf | 252 | 4.2× |
| `transfer_function_eh_wiggle` | 348 | 27 powf, 4 ln, 4 powi, 1 cbrt, 1 sin, 1 exp | 2,919 | 8.4× |
| `HaloProperties::from_mass` | 40.8 | 1 powf, 1 cbrt, 1 log10 | 221 | 5.4× |
| `classify_hessian_morphology` | 6.1 | none | 0 | — |
| `minkowski_functionals` | 71.4 | 1 erfc, 1 exp, 1 powi | 870 | 12× |
| `comoving_distance`, `lookback_time` | 3,262, 3,286 | 128 exp_m1, 2 ln_1p | 3,650 | 1.1× |
| `age_of_universe` | 2,835 | none (912 √) | 0 | — |
| `stellar_mass_density` | 12,998 | 256 powf | 24,189 | 1.9× |
| `Cosmology::power_spectrum_amplitude (cold)`, `sigma_r` | 36,461, 36,444 | 2,882 exp, 2,183 ln, 961 powi, 778 sin_cos | 230,700 | 6.3× |
| `linear_power_spectrum` | 106 | 4 powf, 4 ln, 2 powi | 557 | 5.3× |
| `slow/halofit_nl` | 48,391 | 108,756 exp, 27,224 ln, 18,147 powf | 5,341,229 | 110× |
| `slow/angular_power_spectrum_limber` | 10,693 | 116,864 exp_m1, 1,826 powf, 1,826 ln_1p, 915 ln, 914 powi | 3,550,610 | 332× |
| `slow/integrated_sachs_wolfe` | 71.1 | 97 powf, 33 powi, 32 exp_m1, 2 ln_1p | 10,523 | 148× |
| `slow/press_schechter_dndlnm`, `slow/tinker08_dndlnm` | 80,851, 80,797 | 5,861 exp, 4,398 ln, 1,922 powi, 1,566 sin_cos | 466,000 | 5.8× |
| `slow/bias_tinker10` | 38,983 | 2,931 exp, 2,199 ln, 963 powi, 778 sin_cos | 233,153 | 6.0× |
| `slow/void_abundance_svdw` | 76,662 | 5,765 exp, 4,366 ln, 1,922 powi, 1,566 sin_cos | 462,382 | 6.0× |
| `slow/sham_stellar_mass` | 16,538,000 | 1,523,933 exp, 1,127,869 ln, 494,976 powi, 401,220 sin_cos, 21,367 powf | 121,901,905 | 7.4× |

- **Most benches cannot come in under 1.1 to 8.4 times Rust's time**, the price of correct rounding (D12), as in falak. σ, A_s, the
  mass functions, the biases and the void abundance sit at 5.8 to 6.3, and the distances at 1.1, because `exp_m1` is cheap.
- **Four rows stand out, each because of its repair, not the language:**
  - **`sersic_profile`, 1,646×.** R13 and R14's Newton steps call the incomplete gamma 6 times, at 6 µs each where x is near a.
    1.0.1 used a series. A start close enough to save one step saves 2 of the 6 calls: M5 weighs it.
  - **`halofit_nl`, 110×.** R23 takes S₀, S₁ and S₂ as three integrals over the same nodes, and each one evaluates Δ² again. Evaluating
    Δ² once per node for all three gives the same bits for about a third of the `ln` and `powf` calls: M6.
  - **`angular_power_spectrum_limber`, 332×.** R12 takes each of its 912 nodes' χ by R8's rule, 128 `exp_m1` each. Carrying χ across the
    mesh, as the truth does, would cost a fraction of that, but needs the truth gate's evidence: M6.
  - **`integrated_sachs_wolfe`, 148×.** R4 integrates where 1.0.1 subtracted two closed forms, and that subtraction was off by up to
    1.2e12 in K's units.
- **SHAM** is on the model's provisional rule (16 panels), which M4 replaces: its row is an order of magnitude, 0.12 s.
- `nfw_density`, the Hessian classification and the age call no transcendental. Arithmetic decides their cost, which only the twins
  will show.

## The `__float128` reference (2026-12-21, gcc 16.2.1's libquadmath)

[ADR 004](../adr/004-two-gates-truth-and-bits.md)'s third reference: `scripts/oracle/ref128.c`, driven by `ref128.py`. It computes every
integral of the port in `__float128`, by methods the truth does not use:
- tanh-sinh on every piece, its step halved until two levels agree to 2^-100;
- σ²'s oscillating tail summed over half periods from past k = 1 h/Mpc, and extrapolated by Levin's u-transform;
- Γ(α + 1, x) as its integral.

It is measured, never gated. 349 rows over 14 integrals and 5 cosmologies: the presets, an open and a closed one with w₀ and w_a, and
one with no radiation. Figures are relative differences from the reference, each the worst row.

| Integral | Rows | The truth | The port's model | 1.0.1's form |
|---|---:|---:|---:|---:|
| σ²/A_s, top hat | 35 | 1.5e-31 | 1.4e-15 | 4.6e-5 |
| σ²/A_s, Gaussian | 35 | 9.4e-34 | 1.4e-15 | 6.9e-7 |
| σ²/A_s, sharp k | 35 | 1.1e-33 | 3.7e-15 | 1.2e-6 |
| d(σ²/A_s)/d ln R | 35 | 9.0e-31 | 1.5e-15 | 7.1e-4 |
| Halofit's S₀, S₁, S₂ | 60 | 1.3e-33 | 1.4e-15 | 1.5e-14 |
| comoving distance, z to 1e10 | 35 | 9.1e-34 | 2.0e-16 | 7.8e-8 |
| lookback time | 30 | 7.6e-34 | 2.1e-16 | 8.7e-9 |
| age | 30 | 7.9e-34 | 4.4e-16 | 1.9e-11 |
| stellar mass density | 25 | 7.1e-33 | 9.1e-16 | 2.0e-9 |
| ISW | 20 | 7.4e-30 | 1.2e-13 | 1.8e-11 |
| Limber's C_l | 3 | 6.2e-33 | 7.2e-16 | 2.0e-6 |
| Schechter's n(>M) | 6 | 1.1e-32 | 2.3e-15 | 7.3e-2 |

- **The truth is confirmed by a second reading of the definitions.** It agrees with the reference to 1.5e-31 or better, except ISW's
  7.4e-30, which is the reference's own: it subtracts two closed forms in 113 bits.
- **The port's model is within 1.5e-15, with two exceptions, both explained:**
  - **ISW from z = 1 to 1.001: 1.2e-13.** The result is 1e-3 of its terms, and half an ulp of either redshift moves it by 1e-13. The truth
    gate counts that input spread and puts this row at 2.8.
  - **σ² with sharp k at R = 100: 22 to 30 ulps on every cosmology.** The integral ends at u = ln(1/R), which binary64 rounds by up to
    4.4e-16. The integrand there carries about 4 times the whole, so the endpoint alone gives 1.8e-15. In K's units this is about 9.
    `pow(k, 3 + n_s)` in place of `exp((3 + n_s)u)` moves it by 2 ulps either way. M3 may take the last panel over k itself, up to 1/R.
- **1.0.1's forms**, against the same reference, show §3.3's conflicts confirmed a third way: 7.1e-4 in the slope, 4.6e-5 in σ², 2.0e-6 in
  C_l, and 7 % in Schechter's count at log M* = 13.

**What it found in the oracle.** The truth's age was off by 4e-17 to 1.6e-16 wherever 1/(1 + z) is not a binary64 number. The cause was in
`truth_check.py`, not the truth: it handed the exact evaluation its arguments as binary64 floats. So a truth that did arithmetic on an
argument before it became a `Real` (1 + z, α + 1, log M − log M*₀) rounded there, while every moved evaluation was exact. The gate now
passes every float argument as an exact `Real`. The age's truth then agrees with the reference to 7.9e-34 on every row. The Schechter
truths also take their arguments exactly by themselves.

**What exact inputs then found in the model.** NFW's mass and circular velocity, which had passed at 1.7, came out at 5.7e10 and 4.4e15
at tiny radii. The truth had squared y in binary64 too, and so underflowed exactly as the model did. The model now orders R1's series
so that nothing underflows where the result does not (P4 4b above). Rerun on 1,504 rows each: the worst figures are 1.8 and 1.6.

## P7 — Rust's text of an f64 (2026-12-21, `float_text` and bayan in cyrius 6.7.24)

`scripts/probes/p7_text.py`: **23,773 values in 8 forms on each target, 0 differ** from `golden.py`'s exact arithmetic. `{}` and serde_json's
form are held by both libraries, and `{:.N}` by `float_text` at N = 0, 1, 4 and 17.
- **`lib/float_text.cyr` has every form brahmanda prints**, so M1 takes numbers' text from it alone. bayan stays for the JSON tree.
- 1.0.1 puts an f64 in a message in two places, and both times it is a NaN or an infinity. So no repaired value can appear in a message, and
  D8's exception for them is empty.

## M7 — how far results move from 1.0.1's (2026-12-22)

`scripts/probes/m7_moved.py` runs 1.0.1's formulas, constants and presets on the binary64 models (`old=True`), and 2.0.0's beside them: 22 values at
each preset, and once more with 1.0.1's ten parameters given to 2.0.0. The [migration guide](../guides/migration-2.0.md) has ten of them.

- **The presets move results the most** (R16, R17): A_s by +0.48 % for Planck's and −2.3 % for WMAP9's, and the voids of 30 Mpc/h by +1.2 % for Planck's.
- **With 1.0.1's parameters** the linear and nonlinear power are within 2.0e-8, and the distances and times within 1.8e-10. σ(300 Mpc/h) moves by
  5.6e-6, from 1.0.1's cut at k = 1e-4 (R5).
- **What is left past 1e-5** has three causes, each found by putting that one constant back: M☉ (R15), 9.9e-5 in a virial radius and up to 8.2e-4 in
  the halos of 1e15 M☉; T_CMB (R17), 4.1e-4 in the public transfer functions, which take no cosmology; and δ_v (R19), 4.3e-4 in the voids of
  10 Mpc/h and 2.5e-3 in those of 30.
