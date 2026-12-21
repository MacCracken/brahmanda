# brahmanda — Current State

> Refreshed every milestone part. `CLAUDE.md` is preferences, process and procedures (durable); this file is **state**
> (volatile).

## Version

**1.0.1** in `VERSION`, which stays there until the port's release milestone (M7) sets 2.0.0. The Rust crate 1.0.1 (tag
`1.0.1`, commit affa1b5, crates.io 2026-12-14) is the last Rust release and the port's functional spec.

## Port progress

The plan of record is [`brahmanda-port-plan.md`](brahmanda-port-plan.md); its decisions D1–D20 are in
[ADR 002](../adr/002-cyrius-port-rust-spec-accuracy-reference.md).

| Part | Status |
|---|---|
| M0 step 0: the start gate, hisab 3.6.0 | passed 2026-12-21 (plan §5) |
| M0 part 1: the scaffold, the documents, ADRs 002–007 | done 2026-12-21, awaiting the maintainer's commit |
| M0 part 2: the oracle core (`mpfr_ref`, `golden`, `rustsrc`, `spec_facts`, `gen`, `literals`, `cr_verify`); P1, P2, P7 | next |
| M0 part 3: P3, every constant, preset and fit coefficient against its published source | — |
| M0 part 4: the truth and the model, and the conflict sweep P4, which fixes K; P5, P6; `gates.sh` and the ledgers | — |
| M1–M7 | — |

**P3 and P4 report to the maintainer before any module is written** (plan §5).

### M0 part 1, 2026-12-21

- **The scaffold**
  - `cargo clean` removed 2.0 GB of build output, then `cyrius port .` ran at 6.7.24. `BENCHMARKS.md` and the two Rust scripts were
    moved by hand.
  - **The spec is as tagged.** GitHub's tarball of tag `1.0.1` equals the local tag in all 38 files. The 26 of them that are now in
    `rust-old/` are byte for byte the tag's. Two more files are there: `LINES_OF_SOURCE.txt`, which the scaffold writes, and `Cargo.lock`,
    which is only on this host and stays untracked. ADR 006 records the versions that define 1.x's JSON bytes.
  - The scaffold's `.gitignore` lines would have tracked `rust-old/Cargo.lock`; they are gone.
- **The manifest** holds only the stdlib leaves the scaffold calls. The other leaves and hisab join with their first caller, and `[lib]`
  with the first module (M1).
- **The zugot recipe** (`marketplace/brahmanda.cyml`, D19) moved from 1.0.0 to 1.0.1, with the tag tarball's sha256 `3602547c…`. zugot's
  validator passes on all 571 recipes. Uncommitted in that repo. 1.0.1 needs Rust 1.100 and zugot has 1.96.0, so the recipe does not build
  there; it did not before either, because `cargo build` needs a network that takumi does not give.
- **Checks**, at 6.7.24: `deps --locked`, `deps --verify`, `build`, `test` and `test --bounds` on x86_64 ELF; `build` and `test` on aarch64
  (qemu) and PE (wine); `bench`, `fuzz --poison`, `fmt --check`, `lint`, `doc --check`, `vet` and `audit` pass with no warning. Every
  relative link in the documents resolves. The CI workflows parse but have not run: that needs a push.

### Found on the way

- **falak's `owned.cyr` at tag 2.0.1 has a heap overflow** when one buffer is used for text and then for longer elements. falak 2.1.1
  (2026-12-21) repairs it. That one file is copied from 2.1.1 and the rest from 2.0.1 (plan §1).
- **`#derive(Debug)` now writes Rust's `{:?}` text byte for byte** (cyrius 6.7.24). D16 drops `Debug`, and stands. It could be carried at
  little cost, if the maintainer wants it: a question for M1.

## Filed upstream

- **hisab**: L2, closed in 3.6.0.
- **ganita**: L1 (`erfc` and the incomplete gamma) goes in with P2's results, in part 2.

## Toolchain

- **Cyrius pin**: 6.7.24 (`cyrius.cyml` `[package].cyrius`)
- **Reference tooling** (from M0 part 2): Python 3, MPFR through ctypes, and gcc 16.2.1. No Rust.

## Source

- **Rust spec**: 5,602 lines in `src/`, of which 1,987 are library code (plan, facts table), and 1,230 in `tests/`, `examples/` and
  `benches/`. Frozen at `rust-old/`.
- **Cyrius port**: the scaffold only (`src/main.cyr` and the test, bench and fuzz stubs).

## Tests

The smoke suite has 2 assertions. The Rust test ledger stands at 0 of 343 (198 unit, 74 integration, 71 doc).

## Dependencies

stdlib only: string, fmt, alloc, vec, str, syscalls, io; for tests, assert and bench. hisab 3.6.0 joins in part 2.

## Consumers

kiran 1.0.0 (Rust, crates.io) requires `^1.0` and stays on 1.x. Consumer and bridge work waits until the port, its audit and the repairs are
done (plan §11).

## Next

M0 part 2: the oracle core, then P1 (language forms, records, integrands over hisab's rule, and threads racing for the A_s cache), P2 (the
math functions over brahmanda's arguments) and P7 (Rust's number text).
