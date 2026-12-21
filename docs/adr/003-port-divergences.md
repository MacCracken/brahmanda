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
| 4 | tuples of more than three values, `&[f64; 3]`, `&[f64]` | a record (`BrahmandaMinkowski`); a pointer to three f64s; a pointer and a count | element-wise |
| 5 | `FilterFunction::window(self, x)` | `brahmanda_filter_window(filter, x)` | class C |
| 6 | the four public unit enums, three of them `#[non_exhaustive]` | integer `BRAHMANDA_*` members, append-only, matched with an `_ =>` arm. A number that is no member is refused | class A |
| 7 | `l: u32` | i64: a negative one, or one past `u32`'s range, is refused | tests |
| 8 | `Clone` and `PartialEq` | struct copies and `_eq`; `Cosmology` has `_clone`, because its cache starts empty in a copy (D11, D16) | tests |
| 9 | messages are owned `String`s | an allocation that fails gives `BRAHMANDA_ERR_OUT_OF_MEMORY` where Rust aborts | tests |
| 10 | glibc's functions, and `powi` by repeated multiplication | correctly rounded ([ADR 005](005-correct-rounding-and-rust-float-semantics.md)) | class F, listed |
| 11 | `Debug` text on every type | not carried: JSON is the text form (D16) | — |
| 12 | the `logging` feature and tracing's line format; `std` and `full` | `-D BRAHMANDA_LOGGING`, and sakshi's line format (D14); `std` and `full` have no meaning in Cyrius (D6) | each span's and event's level and name |
| 13 | a float read from JSON can be off in the last place when serde_json is built without `float_roundtrip`, its default (measured by tara, its ADR 002 row 15) | correctly rounded, so every value written reads back to the bit | class A |

### Accuracy

Values the port repairs (D4). The candidates are R1–R16 in the [port plan](../development/brahmanda-port-plan.md) §3.3. **A row is added
here when probe P3 or P4 confirms its candidate**, with 1.0.1's value or formula, the accurate one and the measured difference. None is
confirmed yet.

## Consequences

- **Positive** — a consumer reads one table to migrate.
- **Negative** — the register has to be kept current in every part; the surface gate enforces the API half of it.

## Alternatives considered

- **Record differences in the CHANGELOG only.** Rejected: a gate cannot read prose.
