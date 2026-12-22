# brahmanda

> **Brahmanda** (Sanskrit: ब्रह्माण्ड — the cosmic egg, the universe)

**Large-scale structure physics** — galaxy morphology, dark matter halos, cosmic web topology, and structure formation. Part of the [AGNOS](https://github.com/MacCracken) science stack, with quadrature from [hisab](https://github.com/MacCracken/hisab).

[![License: GPL-3.0-only](https://img.shields.io/badge/license-GPL--3.0--only-blue.svg)](LICENSE)

## Status

**Brahmanda is being ported from Rust to Cyrius. Every public item of 1.0.1 is carried in Cyrius now; the integration and doc tests, the
examples and the migration guide are still to come.** It ships as 2.0.0. Progress is in
[`state.md`](docs/development/state.md), and the [port plan](docs/development/brahmanda-port-plan.md) says what comes when.

Until then, use the Rust crate. 1.0.1 is the final Rust release; it stays on crates.io and receives no new features. Its documentation and
examples are on [docs.rs](https://docs.rs/brahmanda/1.0.1).

```toml
[dependencies]
brahmanda = { version = "1", features = ["logging"] }
```

The modules below are 1.0.1's, which is the port's functional spec. Where 1.0.1 is not accurate, 2.0.0 is:
[ADR 003](docs/adr/003-port-divergences.md) will list every difference.

## Modules

### Cosmology (`cosmology`)

Parameterized cosmology with presets (Planck 2018, WMAP9). Every cosmological function takes a cosmology.

### Galaxy Morphology (`morphology`)

Hubble classification, Sersic surface brightness profiles, Faber-Jackson (elliptical) and Tully-Fisher (spiral) scaling relations, mass-metallicity relation, Madau-Dickinson SFR density.

### Dark Matter Halos (`halo`)

NFW density profiles, enclosed mass, circular velocity curves, virial radius, concentration-mass (Dutton & Maccio 2014). Mass functions (Press-Schechter, Sheth-Tormen, Tinker 2008), halo bias (Mo-White, ST, Tinker 2010), mass accretion history, SHAM.

### Cosmic Web (`cosmic_web`)

Tidal tensor eigenvalue classification (node/filament/sheet/void), density contrast, correlation function, void profiles, Hessian morphology, Minkowski functionals.

### Power Spectrum (`power_spectrum`)

Eisenstein-Hu transfer function (with BAO), exact sigma(R) integration, linear P(k) normalized to sigma_8, Halofit nonlinear P(k), growth factor & rate, dark energy EoS, distances (comoving, luminosity, angular diameter), lookback time, age of universe, angular C_l, Sachs-Wolfe.

### Errors and logging (`error`, `logging`)

One error type with five kinds. Rejected inputs log at `warn` and failed computations at `error`, filtered by `BRAHMANDA_LOG`. In 1.0.1 the
`logging` feature turns the subscriber on; in 2.0.0 it is the build flag `-D BRAHMANDA_LOGGING`.

## Building the port

```sh
cyrius deps                                  # vendors the pinned stdlib into lib/
cyrius build src/main.cyr build/brahmanda    # compile
python3 -I -B scripts/oracle/gen.py --write . # the golden corpus that tests/parity.tcyr replays (never committed)
cyrius test                                  # run the suites
cyrius distlib                               # dist/brahmanda.cyr, the one bundle
bash scripts/gates.sh                        # every gate, as each milestone ends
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

2.0.0 depends on the Cyrius stdlib and on hisab 3.6.0, for its Gauss-Legendre rule ([ADR 007](docs/adr/007-quadrature-by-hisabs-rule.md)).

## Documentation

- [Architecture overview](docs/architecture/overview.md): module map, data flow
- [Roadmap](docs/development/roadmap.md)
- [Port plan](docs/development/brahmanda-port-plan.md) and [state](docs/development/state.md): the move to Cyrius
- [Decision records](docs/adr/README.md)

## License

GPL-3.0-only

## Contributing

See [CONTRIBUTING.md](CONTRIBUTING.md) for guidelines.
