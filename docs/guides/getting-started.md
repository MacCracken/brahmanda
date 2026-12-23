# Getting started with brahmanda

## Use it

Add the bundle to your `cyrius.cyml` and call it. The [migration guide](migration-2.0.md#getting-the-library) has the manifest and a first
program, and says what each part of the Rust crate became. Every cosmological function takes a cosmology:

```cyrius
var c: BrahmandaCosmology;
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }

var age: f64 = 0.0;
if (brahmanda_age_of_universe(&age, 0.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(age, 2);                            # 13.79
println(" Gyr since the beginning");

var chi: f64 = 0.0;
if (brahmanda_comoving_distance(&chi, 1.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(chi, 0);                            # 3401.0
println(" Mpc to z = 1");
```

Or one of your own, whose dark energy evolves:

```cyrius
# h, Ω_m, Ω_b, Ω_k, Ω_r, n_s, σ₈, w₀, w_a, T₀
var c: BrahmandaCosmology;
var code = brahmanda_cosmology_new(&c, 0.7, 0.3, 0.045, 0.0, 0.00009, 0.96, 0.8, -0.9, 0.1, 2.7255, 0);
if (code != BRAHMANDA_ERR_NONE) { return 1; }

var clusters: f64 = 0.0;                      # halos of 1e15 M☉, per (Mpc/h)³ and ln M
code = brahmanda_tinker08_dndlnm(&clusters, 1000000000000000.0, 0.0, &c, 0);
if (code != BRAHMANDA_ERR_NONE) { return 1; }
```

The [example](../examples/basic.cyr) runs as it is from the root of this repository. It prints `basic.expected`, which comes from the accurate
model, and the gates compare the two on three targets:

```sh
cyrius build docs/examples/basic.cyr build/basic && ./build/basic
```

Where a satellite galaxy has been in its halo is a question for brahmanda and falak together, and which stars an old galaxy has left is one for brahmanda
and tara: see [the bridges](bridges.md).

**Units.** Masses are in M☉, a halo's lengths in kpc and velocities in km/s, distances in Mpc and times in Gyr. Wavenumbers are in h/Mpc, and the
radii of σ(R) and of the void abundance in Mpc/h. Each function's comment in `src/` names its own. Three that are easy to miss:

- `brahmanda_sham_stellar_mass` takes φ* in (Mpc/h)⁻³ per dex. Papers mostly print it in Mpc⁻³: divide that by h³.
- `brahmanda_tinker08_dndlnm` and `brahmanda_bias_tinker10` are for halos of 200 times the mean density, and calibrated to z = 2.5. A
  `BrahmandaHaloProperties` is 200 times the critical one.
- `brahmanda_classify_web_environment` takes the tidal tensor's eigenvalues, `brahmanda_classify_hessian_morphology` and `brahmanda_filamentarity` the
  density Hessian's, whose signs are the other way round.

**Growth** is Carroll, Press & Turner's (1992) fit, which is for a cosmological constant. With dark energy that evolves it is off by about 2 % at
z = 1 for each 0.1 of w₀ + 1.

## Work on it

```sh
cyrius deps                                     # resolve dependencies (vendors lib/)
python3 -I -B scripts/oracle/gen.py --write .   # write the golden corpus the tests replay
cyrius test                                     # run tests/*.tcyr
bash scripts/gates.sh                           # every gate, on three targets: what CI runs, in six parts
bash scripts/gates.sh suites                    # one part of it
```

- `src/<module>.cyr`: the library's modules, in dependency order in `cyrius.cyml` `[lib]`, and each bridge's in its own `[lib.<name>]`. No `src/` file includes another. `src/main.cyr` is a
  binary that links none of them.
- `tests/`: suites (`.tcyr`), benchmarks (`.bcyr`) and fuzz harnesses (`.fcyr`).
- `scripts/oracle/`: the reference, in Python and MPFR.
- `rust-old/`: the Rust crate 1.0.1, which says what the port had to carry. It is not the reference: correct values come from the two accuracy
  gates ([ADR 004](../adr/004-two-gates-truth-and-bits.md)).

To add a module:

1. Write its truth from definitions and cited sources, and its Python model, before any Cyrius.
2. Run the truth gate on the model.
3. Write `src/<module>.cyr` from the model and append it to `[lib]`.
4. Add its golden rows, tests, benches, JSON round trips and range edges.
5. Run the cleanliness check in [CONTRIBUTING.md](../../CONTRIBUTING.md), then update `state.md` and the CHANGELOG.
