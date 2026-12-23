# Architecture Overview

> Brahmanda — large-scale structure physics for AGNOS

This page gives the Cyrius library's modules, then the map of the Rust 1.0.1 crate they were ported from. How each milestone went is in
[`state.md`](../development/state.md).

## Module map: Cyrius 2.0

The core is one bundle, `dist/brahmanda.cyr`. The order is the dependency order in `cyrius.cyml` `[lib]`, and no `src/` file includes another.

| Module | Milestone | Content |
|---|---|---|
| `constants` | M1 | generated from the spec record, each value from its cited source |
| `mathx`, `special` | M1 | correctly rounded transcendentals and Rust's float rules; `erfc` and the incomplete gamma ([ADR 005](../adr/005-correct-rounding-and-rust-float-semantics.md)) |
| `numtext`, `owned` | M1 | Rust's text of an f64; owned byte strings |
| `error`, `json`, `logging` | M1 | `BRAHMANDA_ERR_*` and `BrahmandaError`; the JSON parts ([ADR 006](../adr/006-json-byte-compatible-with-1x.md)); spans and events under `-D BRAHMANDA_LOGGING` |
| `cosmology` | M2 | the parameter record, its presets and the filter functions |
| `background` | M2 | E(z), dark energy, growth, distances, volumes and times |
| `transfer`, `power` | M3 | Eisenstein-Hu; P(k), σ(R), its slope, and A_s with its cache |
| `halo`, `mass_function`, `sham` | M4 | NFW, virial relations and accretion; mass functions and biases; abundance matching |
| `cosmic_web`, `morphology` | M5 | one per Rust module |
| `halofit`, `angular` | M6 | the nonlinear P(k); Limber's C_l and Sachs-Wolfe |

Each bridge is a bundle of its own beside it, `dist/brahmanda-<name>.cyr`, on a library that the core does not need
([ADR 008](../adr/008-how-bridges-are-built.md)). It calls the core, and nothing in the core calls it.

| Bridge | Stands on | Content |
|---|---|---|
| `orbital` | falak 2.1.1 | an NFW halo's pull, and dark energy's push, for falak's integrator ([ADR 009](../adr/009-orbital-bridge.md)) |
| `stellar` | tara 2.1.2 | the mass that leaves the main sequence at a redshift, and the birth of a star that dies at one ([ADR 010](../adr/010-stellar-bridge.md)) |

**Every integral is hisab's** composite 16-point Gauss-Legendre rule, over a plain `f(ctx, x)` ([ADR 007](../adr/007-quadrature-by-hisabs-rule.md)).

## Central design

These hold in both languages.

- **Every cosmological function takes a cosmology.** `Cosmology` holds ten primary parameters (h, Ω_m, Ω_b, Ω_k, Ω_r, n_s, σ₈, w₀, w_a,
  T_CMB), three derived ones (H₀ in s⁻¹, ρ_crit, Ω_Λ) and the lazily cached amplitude A_s. Reading one from JSON goes through `new`, so it is
  always validated and its derived values recomputed.
- **Pure functions take only their physics inputs**: the NFW and Sersic profiles, the scaling relations, the classifications.
- **Constants are physical, never cosmological.** c, G, ħ, k_B, M☉ and the parsec live in `constants`; Ω_m and its kind live in `Cosmology`.

## The functional spec: Rust 1.0.1 (`rust-old/src/`)

| File | Content |
|---|---|
| `cosmology.rs` | `Cosmology` (Planck 2018 and WMAP9 presets), `FilterFunction`, the A_s cache in a `OnceLock` |
| `error.rs` | `BrahmandaError` (5 variants); `require_finite`, `require_all_finite`, `ensure_finite`; the `#[cold]` constructors that emit `tracing` events |
| `constants.rs` | c, G, ħ, k_B, M☉, Mpc, kpc |
| `morphology.rs` | Hubble types, Sersic profile, Faber-Jackson, Tully-Fisher, mass-metallicity (Tremonti, with z evolution), Madau-Dickinson star formation density, stellar mass density |
| `halo.rs` | NFW density, mass and circular velocity; virial radius; Dutton-Macciò concentration; Press-Schechter, Sheth-Tormen and Tinker (2008) mass functions; Mo-White, Sheth-Tormen and Tinker (2010) biases; Wechsler and McBride accretion histories; the Schechter function; subhalo abundance matching |
| `cosmic_web.rs` | tidal-tensor and Hessian classification, density contrast, power-law correlation function, HSW void profile, two-barrier void size function, filamentarity, Gaussian-field Minkowski functionals |
| `power_spectrum.rs` | Eisenstein-Hu transfer functions, linear P(k), σ(R) and its slope, CPT92 growth, CPL dark energy, distances, volume element, times, Limber C_l, Smith et al. (2003) Halofit, Sachs-Wolfe |
| `logging.rs` | a tracing subscriber with the `BRAHMANDA_LOG` filter (feature `logging`) |

```
constants ──► cosmology ──► power_spectrum ──┬──► halo
                  │         (growth, P(k),   ├──► cosmic_web (void_abundance_svdw)
                  │          σ(R), distances) └──► morphology (stellar_mass_density)
                  └── A_s, cached: the σ₈ integral, from power_spectrum
```

`cosmology` and `power_spectrum` need each other in Rust, for A_s. In Cyrius `power` fills the cache, so the order stays one-way.

### Observability

1.0.1 has 12 `#[instrument]` spans, 11 at `trace` and `sham_stellar_mass`'s at `debug`. It has 8 events: 3 `warn!` for rejected inputs, and
5 `error!` for failed computations, two of them for the σ₈ normalization. The port keeps each one's level and text (D14).

## Consumers

- **hisab-mimamsa**: its scale 5 bridge (`unified::scale_bridge`) takes brahmanda's outputs as plain f64 values and does not depend on the
  crate. A bridge that calls both is its own to build ([ADR 008](../adr/008-how-bridges-are-built.md))
- **kiran** and **joshua**: galaxy simulation
- **agnosai**: cosmological reasoning
