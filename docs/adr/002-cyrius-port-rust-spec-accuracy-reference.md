# 002 — Port to Cyrius as 2.0.0: Rust 1.0.1 is the functional spec, accuracy is the reference

**Status**: Accepted
**Date**: 2026-12-20 (the maintainer accepted the port plan's decisions D1–D20: "Accept, but keep hisab")

## Context

AGNOS libraries are moving from Rust to Cyrius. brahmanda 1.0.1, on crates.io since 2026-12-14, is the last Rust release. Its one AGNOS
dependency, hisab, is already Cyrius.

The maintainer's goal: "Rust is taken as functionality and features - accuracy is the oracle. Moving away from Rust do not make oracles
in that language. Bridges can be held until after primary port process."

## Decision

brahmanda 2.0.0 is a Cyrius library, and **everything ports**. The plan of record is
[`brahmanda-port-plan.md`](../development/brahmanda-port-plan.md).

- **Rust 1.0.1 is the functional spec.** It moves to `rust-old/` as tagged and is read as text only: never compiled, run, linked or
  edited. The maintainer deletes it after 2.0.
- **Accuracy is the reference**, by two gates ([ADR 004](004-two-gates-truth-and-bits.md)). A golden value is never what Rust printed.
- **Where the two disagree, accuracy wins.** The port repairs it, and [ADR 003](003-port-divergences.md) records it. Published fits and
  documented simplifications are not disagreements: they port as they are (D4).
- **No Rust in the tooling, from day one.** Oracles, generators, ledgers and probes are Python (standard library plus MPFR through
  ctypes) and C.
- **Functional parity is gated without running Rust**: surface parity (every public item has a counterpart or an ADR 003 row) and the
  test ledger (343 of 343 accounted for at M7, 342 of them carried).
- **Bridges and consumers wait** for the port, then its audit and the repairs (port plan §11).

The decisions, in short. The full text, and what was not chosen, are in plan §0.2.

| # | Decision |
|---|---|
| D1 | 2.0.0, f64 only |
| D2 | The golden corpus is generated, never committed; its sha256 digests are |
| D3 | Two gates on every numeric function, integrals and roots included; C `__float128` integrations, measured |
| D4 | Accuracy repairs formulas that lose digits, quadrature and root tests that stop early, integration ranges cut short, and constants that are not their cited source's. Published fits and documented simplifications port as they are |
| D5 | `brahmanda_*`, `Brahmanda*`, `_brahmanda_*`, `BRAHMANDA_*` |
| D6 | One bundle, `dist/brahmanda.cyr`; logging by `-D BRAHMANDA_LOGGING` |
| D7 | Hand-written JSON codecs, byte-compatible with 1.x ([ADR 006](006-json-byte-compatible-with-1x.md)) |
| D8 | `BRAHMANDA_ERR_*` codes with a `BrahmandaError` record; Display text byte for byte |
| D9 | hisab is kept, as the one source of quadrature: 3.6.0's 16-point rule ([ADR 007](007-quadrature-by-hisabs-rule.md)) |
| D10 | Integrands are plain functions `f(ctx, x: f64): f64`, internal only |
| D11 | A_s is cached lazily in the record, with a flag stored last in release order; `_clone` starts empty |
| D12 | ganita's correctly rounded tier; `erfc` and the incomplete gamma from pramana ([ADR 005](005-correct-rounding-and-rust-float-semantics.md)) |
| D13 | Constants and presets each come from one cited source, shown to the maintainer before M1 |
| D14 | sakshi; 1.0.1's 12 spans and 8 events; `BRAHMANDA_LOG` keeps its name |
| D15 | The spec's facts are recorded at M0, so `rust-old/` can be deleted without breaking a script |
| D16 | `_eq`, struct copies and `_clone`; `Debug` is not carried, `Display` of the three classification enums is |
| D17 | None of the roadmap's P7–P10 folds into 2.0.0 |
| D18 | `power_spectrum.rs` becomes `background`, `transfer`, `power`, `halofit` and `angular`; function names stay |
| D19 | crates.io keeps `brahmanda = "1"`; the zugot recipe moves to 1.0.1 now and to the bundle at 2.0.0 |
| D20 | The pin is 6.7.24; ADRs continue at 002; the start gate was hisab's rule, met by 3.6.0 on 2026-12-21 |

## Consequences

- **Positive**
  - The project verifies itself with Cyrius, Python, MPFR and C. No Rust toolchain is pinned.
  - Values are the accurate ones, with the same bits on every target.
- **Negative**
  - Some results differ from 1.0.1's by more than the last digit, and some published constants change. Each is a row in ADR 003 and in
    the migration guide.
  - Correctly rounded functions cost several times glibc's. Measured, not gated.
- **Neutral**
  - kiran 1.0.0, brahmanda's only crates.io dependent, stays on 1.x.

## Alternatives considered

- **A Rust oracle.** Rejected: it defines correct as what Rust printed, and the port exists to leave Rust.
- **Better physical models in the port** (exact growth, Takahashi's Halofit). Rejected (D17): parity with 1.0.1 could no longer prove
  the port.
- **No hisab dependency**, with a rule of brahmanda's own. This is what the plan first proposed; the maintainer kept hisab.
