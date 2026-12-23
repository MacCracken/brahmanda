# Migrating from brahmanda 1.x (Rust) to 2.0 (Cyrius)

brahmanda 2.0 is the Cyrius port of the Rust crate 1.0.1. It has what 1.0.1 has: all 156 items of its public surface, 342 of its 343 tests (the
other one tests a private function that the port does not need), its 25 benchmarks and its example. Take 2.0.1 or later: 2.0.1 repairs 2.0.0, most of all
[growth in a curved universe](#growth-in-a-curved-universe-row-53). [ADR 003](../adr/003-port-divergences.md) lists every deliberate difference, row by row, and the rows are
cited below. The Rust crate stays on crates.io at 1.0.1 and gets no further releases.

## Getting the library

Name the bundle in your `cyrius.cyml`. `cyrius deps` vendors it into `lib/` with hisab, whose quadrature it uses, and the stdlib modules it
needs. `cyrius build` puts it before your program, so no `include` is needed. It needs Cyrius 6.7.24 or later. `dce = true` leaves out of your
program what it never calls.

```toml
[build]
dce = true

[deps]
stdlib = ["alloc", "fmt", "string", "syscalls"]

[deps.brahmanda]
git = "https://github.com/MacCracken/brahmanda.git"
tag = "2.1.0"
modules = ["dist/brahmanda.cyr"]
```

```cyrius
fn main() {
    alloc_init();
    var planck: BrahmandaCosmology;
    if (brahmanda_cosmology_planck2018(&planck) != BRAHMANDA_ERR_NONE) { return 1; }
    var sigma: f64 = 0.0;
    if (brahmanda_sigma_r(&sigma, 8.0, 0.0, &planck, 0) != BRAHMANDA_ERR_NONE) { return 1; }
    fmt_float(sigma, 3);                      # 0.811
    println("");
    return 0;
}
```

| Cargo feature of 1.0.1 | In 2.0 (row 12) |
|---|---|
| `logging` | build with `-D BRAHMANDA_LOGGING`, and add `sakshi` to your own stdlib list |
| `std`, `full` | have no meaning in Cyrius |

The [example](../examples/basic.cyr) is 1.0.1's `examples/basic.rs`.

## Names (rows 1, 5)

| Rust | Cyrius |
|---|---|
| a module's function, `halo::nfw_density(…)`, `power_spectrum::sigma_r(…)` | `brahmanda_nfw_density(…)`, `brahmanda_sigma_r(…)`: no module's name is in it |
| a type, `HaloProperties` | `BrahmandaHaloProperties`, the same fields in the same order |
| `Cosmology::new(…)` | `brahmanda_cosmology_new(&c, …, err)` |
| `Cosmology::planck2018()`, `Cosmology::wmap9()` | `brahmanda_cosmology_planck2018(&c)`, `brahmanda_cosmology_wmap9(&c)` |
| `HaloProperties::from_mass(m, &c)` | `brahmanda_halo_properties_from_mass(&halo, m, &c, err)` |
| `c.power_spectrum_amplitude()` | `brahmanda_cosmology_power_spectrum_amplitude(&c)` |
| `filter.window(x)` | `brahmanda_filter_window(filter, x)` |
| an enum's variant, `HubbleType::BarredSpiral` | `BRAHMANDA_HUBBLE_TYPE_BARRED_SPIRAL` |
| a constant, `constants::M_SUN`, `cosmic_web::DELTA_V` | `BRAHMANDA_M_SUN`, `BRAHMANDA_DELTA_V` |
| `.to_string()` of an enum, `==` of a record, `cosmo.clone()` | `brahmanda_<type>_display`, `brahmanda_<type>_eq`, `brahmanda_cosmology_clone` |

Names starting with `_brahmanda_` are private to the library.

## Results and errors (rows 2, 3, 9, 42)

A fallible function returns a code, `BRAHMANDA_ERR_NONE` when it succeeded, and puts its result at its first argument. When it fails, that is
as it was. It takes an `err: *BrahmandaError`, which may be 0, for the message:

```cyrius
var c: BrahmandaCosmology;
var why: BrahmandaError;
var text: BrahmandaBuf;
var mass: f64 = 0.0;
brahmanda_error_init(&why, 0);
brahmanda_buf_init(&text, 0);
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_virial_radius(&mass, -1.0, &c, &why) != BRAHMANDA_ERR_NONE) {
    # why.code is the code, BRAHMANDA_ERR_INVALID_STRUCTURE, and the text is 1.0.1's
    if (brahmanda_error_display(&why, &text) != BRAHMANDA_ERR_NONE) { return 1; }
}
brahmanda_buf_drop(&text);
brahmanda_error_drop(&why);
```

| Rust | Cyrius |
|---|---|
| `InvalidGalaxy(String)`, `InvalidStructure(String)` | `BRAHMANDA_ERR_INVALID_GALAXY`, `BRAHMANDA_ERR_INVALID_STRUCTURE` |
| `Computation(String)` | `BRAHMANDA_ERR_COMPUTATION` |
| `ConvergenceFailed { iterations, .. }` | `BRAHMANDA_ERR_CONVERGENCE_FAILED`, and `why.iterations` |
| `NonFinite { context, value }` | `BRAHMANDA_ERR_NON_FINITE`, and `why.value` |
| the process aborts when memory runs out | `BRAHMANDA_ERR_OUT_OF_MEMORY` |
| serde's error | `BRAHMANDA_ERR_DESERIALIZE` |

No library function aborts, and none returns a NaN or an infinity with `BRAHMANDA_ERR_NONE`. Two functions return their f64 itself, and give a NaN
for what has none: `brahmanda_filter_window` and `brahmanda_cosmology_power_spectrum_amplitude`.

## Arguments and results (rows 4, 6, 7, 47)

- **A cosmology** goes in by pointer, last but for `err`: `growth_factor(z, &cosmo)?` becomes `brahmanda_growth_factor(&d, z, &c, err)`.
- **Three eigenvalues**, `&[f64; 3]`, are a pointer to three f64s one after another. A slice, `&[f64]`, is a pointer and a count.
- **The four numbers** of `minkowski_functionals` go to four f64s one after another.
- **`l`** of `angular_power_spectrum_limber` is an integer: a negative one, or one past `u32`'s range, is refused.
- **An enum** is an integer with a fixed `BRAHMANDA_*` value, and new ones are only ever added at the end: match with a `_ =>` arm. An integer can
  hold a number that is no variant, and every function that takes an enum refuses one.

```cyrius
var tidal: f64[3];                            # the tidal tensor's eigenvalues
tidal[0] = 2.0;
tidal[1] = 1.0;
tidal[2] = -0.5;
var kind = 0;
if (brahmanda_classify_web_environment(&kind, &tidal, 0.0, 0) != BRAHMANDA_ERR_NONE) { return 1; }
if (kind != BRAHMANDA_WEB_ENVIRONMENT_FILAMENT) { return 1; }

var v: f64[4];                                # V₀ to V₃
if (brahmanda_minkowski_functionals(&v, 0.0, 1.0, 0.5, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(v[0], 1);                           # 0.5
```

## A cosmology and its A_s (row 8)

A cosmology works A_s out when it is first needed, and keeps it. That is as in 1.0.1, and any number of threads may share one. Three things
follow:

- Copy one with `brahmanda_cosmology_clone`, which starts without the kept value, as Rust's `clone()` does.
- Make a changed one with `brahmanda_cosmology_new`. A field written by hand changes neither the kept A_s nor the derived `h0_si`, `rho_crit` and
  `omega_lambda`.
- `brahmanda_cosmology_eq` compares the ten parameters and not what is kept.

## Text and JSON (rows 11, 13, 43, 44)

A `String` is a `BrahmandaBuf`, whose `ptr` and `len` you may read. It and `BrahmandaError` own memory: free each with its `_drop`. Every type has
`_to_json` and `_from_json`. They write 1.0.1's bytes and read the documents of 1.0.0 and 1.0.1. Four things differ:

- A float reads back to the bit. 1.0.1 could read its own a unit in the last place off.
- A document nested past 128 levels, or with a lone surrogate escape in a string, is refused even in a field brahmanda does not have.
- `Debug` text is gone. JSON is the text form of every type.
- Reading takes up to 116 KB of stack, more for a document nested deeper. A program's first thread has room; give one of your own that reads JSON
  256 KB or more.

```cyrius
var c: BrahmandaCosmology;
var halo: BrahmandaHaloProperties;
var text: BrahmandaBuf;
brahmanda_buf_init(&text, 0);
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_halo_properties_from_mass(&halo, 1000000000000.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_halo_properties_to_json(&halo, &text) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_halo_properties_from_json(&halo, text.ptr, text.len, 0) != BRAHMANDA_ERR_NONE) { return 1; }
brahmanda_buf_drop(&text);
```

A cosmology that 1.0.1 wrote reads back with 1.0.1's ten parameters, not with the new preset's.

## Logging (rows 45, 46)

`logging::init` is `brahmanda_log_init`, and `init_with_level` is `brahmanda_log_init_with_level`. Both return the level in force. They read
`BRAHMANDA_LOG` as before: a level (`debug`), or `brahmanda=debug`. A directive for one module is refused with a warning. The spans are 1.0.1's, by
the same names and at the same levels, and go through the stdlib's sakshi. A program built with them calls brahmanda from one thread at a time.

## What comes out different

**Past the last digits, every difference is a correction**, and the ADR has both values of each. If you pinned a number of 1.0.1's, look for its
cause here. 2.0's results are the same to the bit on every target, since every transcendental function is correctly rounded (row 10).

### The constants and the presets (rows 14 to 23)

They come from their published sources now, and move results the most.

| | 1.0.1 | 2.0 |
|---|---|---|
| `M_SUN` | 1.989e30 kg | 1.9884098706980507e30 |
| `MPC_M` (`MPC_KM` and `KPC_M` likewise) | 3.085677581e22 m | 3.085677581491367e22 |
| `HBAR` | 1.054571817e-34 | 1.0545718176461565e-34 |
| `DELTA_V` | −2.717 | −2.717180343837887 |
| `planck2018()` | Ω_b 0.049, Ω_r 9.14e-5, T₀ 2.725 K | 0.04930923051184742, 9.209605450980756e-5, 2.7255 K |
| `wmap9()` | h 0.693, Ω_m 0.286, Ω_b 0.047, Ω_r 8.5e-5, n_s 0.965, T₀ 2.725 K | 0.6932, 0.2865, 0.04628, 8.706246563004867e-5, 0.9608, 2.72548 K |
| the temperature in `transfer_function_eh` and `_wiggle` | 2.725 K | 2.72548 K |

What that makes of a result, for each preset at z = 0 unless it says otherwise:

| | `planck2018()` | `wmap9()` | with 1.0.1's parameters |
|---|---:|---:|---:|
| A_s | +4.8e-3 | −2.3e-2 | −1.3e-8 |
| `sigma_r` at 30 Mpc/h | +7.7e-4 | −1.2e-4 | +3.3e-8 |
| `linear_power_spectrum` at 0.1 h/Mpc | +4.2e-4 | +6.5e-4 | −1.3e-8 |
| `halofit_nl` at 1 h/Mpc | −2.4e-4 | −5.0e-4 | −2.0e-8 |
| `comoving_distance` to z = 1 | −7.3e-7 | −5.9e-4 | −2.9e-13 |
| `age_of_universe` | −3.0e-6 | −7.8e-4 | +1.8e-10 |
| `virial_radius` of 1e12 M☉ | −9.9e-5 | −2.9e-4 | −9.9e-5 |
| `press_schechter_dndlnm` at 1e15 M☉ | +1.5e-3 | +5.5e-3 | +8.1e-4 |
| `void_abundance_svdw` at 30 Mpc/h | +1.2e-2 | +1.1e-3 | −2.5e-3 |
| `angular_power_spectrum_limber`, l = 10 to z = 1 | +1.3e-3 | −4.5e-4 | +7.2e-7 |

These are relative changes, 2.0.1's value over 1.0.1's less 1, by `scripts/probes/m7_moved.py`. The last column is for Planck's: a cosmology made
with 1.0.1's ten parameters.
What is left there comes from `M_SUN`, from δ_v and from the integrals below. To compare with 1.0.1, or with a program that keeps its numbers, make
that cosmology:

```cyrius
# 1.0.1's planck2018()
var c: BrahmandaCosmology;
var code = brahmanda_cosmology_new(&c, 0.674, 0.315, 0.049, 0.0, 0.0000914, 0.965, 0.811, -1.0, 0.0, 2.725, 0);
if (code != BRAHMANDA_ERR_NONE) { return 1; }
```

### Growth in a curved universe (row 53)

1.0.1 and 2.0.0 put curvature into the growth fit (Carroll, Press & Turner 1992) as if it were dark energy. The fit has a separate Ω_Λ(z), and
2.0.1 keeps the two apart. It moves D(z), and with it σ(R, z), P(k, z), Halofit, C_l, the integrated Sachs-Wolfe effect, `growth_rate` and every
abundance and bias at z > 0. D(z)/D(0) against the growth equation itself, by `scripts/probes/audit_growth.py`, for Ω_m = 0.3 and Planck's radiation:

| | 1.0.1 and 2.0.0 | 2.0.1 |
|---|---:|---:|
| Ω_k = −0.05, z = 1 | +2.1 % | +0.08 % |
| Ω_k = −0.05, z = 10 | +4.5 % | −0.21 % |
| Ω_k = 0.2, z = 1 | −6.6 % | +0.34 % |
| Ω_k = 0.2, z = 10 | −14.8 % | +0.19 % |

A flat cosmology, as both presets are, keeps its growth to the last digits. The fit is for a cosmological constant: with w₀ = −0.9 it is 2 % low at
z = 1, in every version. Nor does it know what radiation does to growth: for Planck it is 0.6 % low at z = 30 and 2.3 % at z = 100.

### Integrals and formulas (rows 24 to 41, 49, 54 to 61)

They lost digits, stopped early or cut a range:

- **σ(R), A_s and P(k)** (rows 30 to 32) are whole integrals, where 1.0.1 stopped at k = 1e-4 and 200/R. At 300 Mpc/h σ moves by 5.6e-6, and for a
  steep spectrum, n_s = −2.8, 1.0.1's A_s was 59 % too large. By the sharp-k filter σ(1e5 Mpc/h) is 2.3e-8, where 1.0.1 has 0.
- **Distances, times and the stellar mass density** (rows 26, 27, 37) hold for a universe that all but stops expanding, where 1.0.1 was up to 1e-3 off
  in the tests' example, and for dark energy alone with w near −1, where its age was 138 Gyr for 233.
- **NFW's mass and circular velocity** (row 29) keep their digits near the centre. 1.0.1 lost 14 % at r = 4e-8 r_s.
- **Sersic's profile** (rows 39, 40, 55): b_n is right to the last place from n = ½ up, which moves the profile by 3.7e-6 at 5 R_e for n = 1.
- **Schechter's cumulative count** (rows 33, 57) goes on to infinity: 7 % at log M* = 13, far past the cutoff.
- **Subhalo abundance matching** (row 49) counts the halos past 10¹⁶ M☉ too: up to 9e-3 dex in log M*.
- **The integrated Sachs-Wolfe effect** (row 36) between neighbouring redshifts no longer cancels, and is 0 to the bit where nothing decays.
- **The Hessian's classification and filamentarity** (row 60) go by the eigenvalues' ratios alone. 1.0.1 took anything below 1e-30 for 0, so a field
  in SI units had no structure.

### What is refused now (rows 35, 48, 50 to 54, 58, 62 to 65)

1.0.1 returned a number where there is none, one that its cut range or its panels set:

- σ(R), and the mass functions, biases and voids on it, for n_s ≤ −3 or n_s > 4: `BRAHMANDA_ERR_INVALID_STRUCTURE`. A_s is a
  NaN there, so P(k), Halofit and C_l give `BRAHMANDA_ERR_COMPUTATION`.
- `brahmanda_angular_power_spectrum_limber` for n_s from about 2.83 up, and for a z_max under about 1e-140: `BRAHMANDA_ERR_COMPUTATION`.
- D(z), and all that is built on it, at a z beyond a pole of the fit or a bounce, in a closed universe that all but stops expanding:
  `BRAHMANDA_ERR_COMPUTATION`. Before, σ and the abundances could come out negative there.
- Distances, times and the stellar mass density for a z that the universe never had, before a bounce: `BRAHMANDA_ERR_COMPUTATION`. So are the age
  from z ≈ 1e140 up, or 1e135 for dark energy alone, and distances from 1.3e154.
- σ(R) where its integral or its square leaves an f64's range: for Planck an R below about 1e-73 Mpc/h or above 1e50, or some 1e72 with the other two
  filters. `BRAHMANDA_ERR_COMPUTATION`. Below 2e-308 1.0.1 did not return.
- A cosmology whose `h0_si`, `rho_crit` or `omega_lambda` is not finite, as for h = 1e171: `BRAHMANDA_ERR_INVALID_STRUCTURE`.
- `brahmanda_mass_accretion_wechsler` and `_mcbride` at z ≤ −1: `BRAHMANDA_ERR_INVALID_STRUCTURE`. McBride's γ = 0 is taken now.
- `brahmanda_schechter_cumulative` for a φ* that is not positive or an α that is no number, at any mass. Far past the cutoff 1.0.1 let them by.
- `brahmanda_sham_stellar_mass` where the match lies above 10³ M*₀, for a steep α or the rarest halos: `BRAHMANDA_ERR_COMPUTATION`.

## Speed

Correct rounding and whole integrals cost time. The [benchmarks](../benchmarks-rust-v-cyrius.md) set all 25 beside 1.0.1's: most take 4.5 to 16
times as long. `comoving_distance` and `lookback_time` are faster than 1.0.1's, and Limber's C_l, whose march goes on to where the sum settles, takes
85 times as long, 0.9 ms. A cosmology keeps its A_s, so the 0.4 ms for it are spent once.
