# brahmanda

> **Brahmanda** (Sanskrit: ब्रह्माण्ड — the cosmic egg, the universe)

**Large-scale structure physics** — galaxy morphology, dark matter halos, cosmic web topology, and structure formation. Part of the [AGNOS](https://github.com/MacCracken) science stack, with quadrature from [hisab](https://github.com/MacCracken/hisab).

[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

## Status

**2.0 is the port of the Rust crate 1.0.1 to Cyrius.** It has every public item, benchmark and example of 1.0.1, and 342 of its 343 tests (the
other one tests a private function that the port does not need). Where 1.0.1 was not accurate, 2.0 is:
[ADR 003](docs/adr/003-port-divergences.md) lists every difference, with both values. Every transcendental function is correctly rounded, so
results are the same to the bit on x86_64, aarch64 and Windows.

**2.1.0 adds the first two [bridges](docs/guides/bridges.md)**, to falak and to tara, each in a bundle of its own. The core gives what 2.0.1's does, to the bit.

**2.0.1 is the [audit](docs/audit/2026-12-22-audit.md) of 2.0.0 and its repairs.** Take it or later if a cosmology of yours is curved: 2.0.0 and 1.0.1 counted
curvature as dark energy in the growth factor, which is 2 % off at z = 1 for Ω_k = −0.05 and 7 % for 0.2.

1.0.1 is the final Rust release. It stays on crates.io and receives no new features.

## Use it

```toml
[deps.brahmanda]
git = "https://github.com/MacCracken/brahmanda.git"
tag = "2.1.0"
modules = ["dist/brahmanda.cyr"]
```

- [Getting started](docs/guides/getting-started.md), and a runnable [example](docs/examples/basic.cyr)
- [Migrating from 1.x](docs/guides/migration-2.0.md), with what each part of the Rust crate became
- [The bridges](docs/guides/bridges.md) to other AGNOS libraries, each a bundle of its own

A function that can fail returns a code, `BRAHMANDA_ERR_NONE` (0) when it did not, and puts its result at its first argument. Every cosmological
function takes a cosmology.

### A halo like the Milky Way's

```cyrius
var c: BrahmandaCosmology;
var halo: BrahmandaHaloProperties;
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_halo_properties_from_mass(&halo, 1000000000000.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(halo.r_vir_kpc, 1);                 # 211.6
println(" kpc, its virial radius");
```

### How lumpy the universe is

```cyrius
var c: BrahmandaCosmology;
if (brahmanda_cosmology_planck2018(&c) != BRAHMANDA_ERR_NONE) { return 1; }

# σ(R) in spheres of 8 Mpc/h, today and at z = 1
var now: f64 = 0.0;
var then: f64 = 0.0;
if (brahmanda_sigma_r(&now, 8.0, 0.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
if (brahmanda_sigma_r(&then, 8.0, 1.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(now, 3);                            # 0.811
println("");
fmt_float(then, 3);                           # 0.493
println("");

# Δ²(k) at 1 h/Mpc, by Halofit
var d2: f64 = 0.0;
if (brahmanda_halofit_nl(&d2, 1.0, 0.0, &c, 0) != BRAHMANDA_ERR_NONE) { return 1; }
fmt_float(d2, 2);                             # 18.56
println("");
```

## Modules

### Cosmology (`cosmology`, `background`)

A cosmology of ten parameters with presets (Planck 2018, WMAP9). Expansion, CPL dark energy, growth factor and rate, distances (comoving,
luminosity, angular diameter), lookback time and the age of the universe.

### Power Spectrum (`transfer`, `power`, `halofit`, `angular`)

Eisenstein-Hu transfer functions (with BAO), σ(R) as the whole integral for three filters, linear P(k) normalized to σ₈, Halofit nonlinear P(k),
Limber's angular C_l, Sachs-Wolfe.

### Dark Matter Halos (`halo`, `mass_function`, `sham`)

NFW density profiles, enclosed mass, circular velocity curves, virial radius, concentration-mass (Dutton & Maccio 2014), mass accretion histories.
Mass functions (Press-Schechter, Sheth-Tormen, Tinker 2008), halo bias (Mo-White, ST, Tinker 2010), subhalo abundance matching.

### Cosmic Web (`cosmic_web`)

Tidal tensor eigenvalue classification (node/filament/sheet/void), density contrast, correlation function, void profiles and abundance, Hessian
morphology, Minkowski functionals.

### Galaxy Morphology (`morphology`)

Hubble classification, Sersic surface brightness profiles, Faber-Jackson (elliptical) and Tully-Fisher (spiral) scaling relations, mass-metallicity
relation, Madau-Dickinson star formation density, stellar mass density.

### Errors and logging (`error`, `logging`)

Codes, and `BrahmandaError` for the message of one. With `-D BRAHMANDA_LOGGING`, rejected inputs log at `warn` and failed computations at `error`, and
the expensive functions have spans, by way of the stdlib's sakshi and at the level `BRAHMANDA_LOG` asks for.

All of these are in one bundle, `dist/brahmanda.cyr`, and a program built with `dce = true` carries only what it calls.

### Bridges

- `orbital`, on falak: a satellite galaxy's past and future in a halo, with or without an edge and dark energy's push. It is
  `dist/brahmanda-orbital.cyr` ([guide](docs/guides/bridges.md)).
- `stellar`, on tara: the mass of the stars that leave the main sequence at a redshift, in a population all born at an earlier one, and when a star that dies there was born. It is
  `dist/brahmanda-stellar.cyr`.

## Building

```sh
cyrius deps                                     # vendors the pinned stdlib and hisab into lib/
python3 -I -B scripts/oracle/gen.py --write .   # the golden corpus that the suites replay (never committed)
cyrius test                                     # run the suites
bash scripts/gates.sh                           # every gate, on three targets
```

## Relationship to AGNOS Science Stack

```
hisab (math foundation)
  ├── hisab-mimamsa — theoretical physics (GR, QFT, cosmology, unified)
  │     └── unified::scale_bridge — Scale 5 consumes brahmanda outputs
  ├── brahmanda (this) — galactic / large-scale structure
  ├── tara — stellar astrophysics
  ├── jyotish — astronomical computation
  └── falak — orbital mechanics
```

## Dependencies

The Cyrius stdlib, and hisab 3.6.0 for its Gauss-Legendre rule ([ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md)). `cyrius deps` vendors both for a
program that names brahmanda in its manifest. A release's `brahmanda.cyr` by itself holds neither: beside the stdlib leaves its header names, it needs
the stdlib's `ganita` and hisab 3.6.0's bundle.

falak and tara are in `cyrius.cyml` as optional dependencies, for the bridges ([ADR 008](docs/adr/008-how-bridges-are-built.md)): `orbital` stands on falak, and
`stellar` on tara. A program that uses no bridge gets neither, and one that does lists the bridge's library itself.

## Documentation

- [Architecture overview](docs/architecture/overview.md): module map, data flow
- [Benchmarks](docs/benchmarks-rust-v-cyrius.md) beside 1.0.1's
- [Roadmap](docs/development/roadmap.md)
- [Port plan](docs/development/brahmanda-port-plan.md) and [state](docs/development/state.md): the move to Cyrius
- [Decision records](docs/adr/README.md)

## License

GPL-3.0-only

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines.
