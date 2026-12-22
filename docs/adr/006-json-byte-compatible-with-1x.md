# 006 — JSON byte-compatible with 1.x

**Status**: Accepted (D7). P5 verified the forms before M1 (2026-12-21); its result is appended here.
**Date**: 2026-12-21

## Context

1.0.1 derives serde on 7 types, and stored documents exist in 1.x's form. Cyrius's `#derive(Serialize)` writes such records, but its reader
gives 0 for a missing key, a value of another type and a name that is no variant (language guide, 6.7.24), where serde refuses the document.

## Decision

Hand-written codecs on bayan's value tree, byte-compatible with 1.x's serde_json output in both directions, for every value its reader
keeps:

- the four unit enums (`FilterFunction`, `HubbleType`, `WebEnvironment`, `HessianMorphology`) as their variant names: `"TopHat"`,
  `"BarredSpiral"`. This is not `Display`'s text, which is `Barred Spiral`;
- `HaloProperties` (4 fields) and `GalaxyProperties` (5) with their field names and order as declared, and no validation on read, as in 1.x;
- **`Cosmology` writes 13 fields and reads ten**: the primary ones go through `new`, so an invalid document is refused with `new`'s message,
  and `h0_si`, `rho_crit` and `omega_lambda` are recomputed whatever the document says. The cached A_s is not written;
- floats as their shortest round-trip text (`bayan_f64_to_json_serde`); a non-finite float writes `null`, which no number field takes.

`BrahmandaError` has no JSON in 1.0.1 and gets none.

**The versions that define 1.x's bytes**, recorded from `rust-old/Cargo.lock` so they outlive it (the lockfile is not tracked in git):

| Crate | Version | sha256 in the lockfile |
|---|---|---|
| serde | 1.0.230 | `8437a8b4601ee770ce0c773480d21c760ee62f8fd64acfa662c4ab70a984f7a9` |
| serde_json | 1.0.157 | `debc07d7854b58dfc9e9b75c1ed833dbc8fa7e5a1458fc0c7e33d217567eb9cc` |
| zmij (serde_json's float formatter) | 1.0.23 | `29666d0abbfad1e3dc4dcf6144730dd3a3ab225bbbdac83319345b1b44ccfc1b` |

serde_json is a dev-dependency of 1.0.1, so a consumer's own version wrote its documents. These are the ones 1.0.1 was tested with.

## Consequences

- **Positive** — 1.x documents read unchanged.
- **Negative** — a document written by 1.x holds the derived values of 1.x's constants. Reading it recomputes them, so it writes back
  differently in those three fields wherever a constant or a rounding is repaired (R15). The ten primary fields do not change.
- **Negative** — 7 codecs to write and test by hand; each needs a byte round-trip test and a fuzzed reader.

## P5's result (2026-12-21)

260 documents of the 8 types (the seven, and `CosmologyParams`, the ten fields `Cosmology` is read through) and 40,027 values were
parsed by bayan and written back with serde_json's printers, byte for byte, on x86_64 ELF, aarch64 and PE. The model's float text
agrees with all 15,046 values of bayan's recording of serde_json. Of 2,002 1.x `Cosmology` documents read by the port and written again,
`h0_si` and `rho_crit` change in every one and nothing else does, as this ADR says. The record is in
[port-parity.md](../development/port-parity.md).

**M1 part 2** holds the parts every codec is made of (`src/json.cyr`), and the golden module `json` checks them on 2,189 documents and
numbers, read and written back, the refusals included. Each type's own codec lands with its module, and takes the place of the stand-in in
`tests/parity_json.cyr`.

## Alternatives considered

- **`#derive` JSON.** Rejected for its reader: a `HaloProperties` without its mass would read as one of mass 0, with success.
