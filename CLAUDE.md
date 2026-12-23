# Brahmanda — Claude Code Instructions

> **Core rule**: this file is **preferences, process, and procedures** — durable rules that change rarely. Volatile state
> (current version, port progress, test counts, consumers) lives in
> [`docs/development/state.md`](docs/development/state.md). Do not inline state here.

## Project Identity

**Brahmanda** (Sanskrit: ब्रह्माण्ड — the cosmic egg, the universe) — Large-scale structure physics for AGNOS

- **Type**: Flat library (Cyrius), ported from the Rust crate 1.0.1 as 2.0.0
- **License**: GPL-3.0-only
- **Language**: Cyrius. The toolchain is pinned in `cyrius.cyml` `[package].cyrius`
- **Version**: `VERSION` at the project root is the source of truth. Don't inline the number here
- **Functional spec**: brahmanda 1.0.1 (tag `1.0.1`), frozen at `rust-old/`. It says *what* to port. It is read as text: never
  compiled or run, never edited, never re-released. The maintainer deletes it after 2.0
- **Reference**: accuracy, by two gates (ADR 004). The truth is the exact mathematics in MPFR; the bits are the model's, with
  correctly rounded primitives. A golden value is never what any implementation printed
- **Precision**: f64 only
- **Plan of record**: [`docs/development/brahmanda-port-plan.md`](docs/development/brahmanda-port-plan.md), with the ADRs in
  [`docs/adr/`](docs/adr/)

## Consumers

hisab-mimamsa (unified::scale_bridge Scale 5), kiran/joshua (galaxy simulation), agnosai (cosmological reasoning). The current
list and pins are in `state.md`. The port, its audit and the repairs are done; **the bridges come first, then consumers** (port plan §11, ADR 008).

**Depends on**: the Cyrius stdlib, and hisab for quadrature (ADR 007). Nothing else in the core. The bridges stand on falak and tara, which
are optional (ADR 008).

## Development Reference

See [CONTRIBUTING.md](CONTRIBUTING.md) for the development process, the cleanliness check and coding standards, and
[`docs/architecture/`](docs/architecture/) for technical details.

## Key Design Decisions

- **All cosmological functions take a cosmology** (`c: *BrahmandaCosmology`) — never hardcode a parameter
- **Physical constants live in `src/constants.cyr`**, generated; cosmological parameters live in the cosmology record
- **Every integral is hisab's 16-point Gauss-Legendre rule** (`calc_integral_gauss_legendre`), with panels and splits fixed by
  probe P4 (ADR 007). brahmanda writes no rule of its own
- **A_s is cached per cosmology**, filled lazily, its flag stored last in release order (D11)
- **Pure functions take only physics inputs** (NFW, Sersic, classification), no cosmology

## Porting rules

- **Everything ports.** Every Rust module, feature, test, benchmark and example gets a Cyrius counterpart or an ADR 003 row.
  Nothing from the roadmap's P7–P10 folds into 2.0.0 (D17)
- **Accuracy wins a conflict** (D4). Where 1.0.1 loses digits, stops a quadrature rule or a solver early, cuts a range or a
  constant, or departs from its cited source, the port does it right, and an ADR 003 row records both values. A published fit
  or a documented simplification ports as it is
- **The truth and the model come first.** Both are written in Python *before* the Cyrius twin. The truth comes from
  definitions and cited sources, never from Rust's formula
- **Transcribe stateful and iterative code exactly**: same operation order, brackets, caps and termination tests. An
  algebraically equal rewrite is not a transcription; a change of formula needs the truth gate's evidence
- **Never widen a parity class, and never raise K**, to make a row pass
- **Constants and tables are generated**, never typed by hand
- **One part at a time**, in the plan's milestone order (§7). Each verified part ends with a summary and a request to commit
  before the next part starts

## Cyrius rules

- **Enums are append-only** `BRAHMANDA_*` integers, never renumbered, matched with an `_ =>` arm
- **`#must_use`** on all pure functions
- **No abort path in library code**: no `+?` / `-?` / `*?`, `assert_fatal`, `panic`, `unwrap` or `vec_push` in `src/`
- **Fallible functions** return a `BRAHMANDA_ERR_*` code (`BRAHMANDA_ERR_NONE` is 0), write results through out-pointers, and
  take `err: *BrahmandaError`, which may be 0, for the message
- **A success is finite numbers**: no function returns an infinity or a NaN with `BRAHMANDA_ERR_NONE`
- **Names** (D5): `brahmanda_*` functions, `Brahmanda*` structs, `_brahmanda_*` private helpers, `BRAHMANDA_*` constants
- **On a `*T`, `p + n` steps n records, not n bytes**, silently. Take a field's address from an untyped copy:
  `var a = c; a + offsetof(T, field)`
- **An integrand is `f(ctx, x: f64): f64`**, never a closure (D10)
- No `src/` file includes another; the order is `[lib] modules` in `cyrius.cyml`
- A stdlib leaf, or hisab, joins the manifest with its first caller

### f64 hygiene

- The **left** operand types the operator: write `2.0 * x`, never `2 * x`
- Bind every call result to a `: f64` local before using it in an operator or comparison
- Wherever Rust writes `-x`, write unary minus on a typed f64, never `0.0 - x`: the two differ in a zero's sign
- Never test an f64 for truth (`if (x)`): it tests bits, so −0.0 is true
- No exponent form in literals; write them positionally
- Transcendentals go through `src/mathx.cyr`'s `_brahmanda_*` wrappers, never the builtins (ADR 005)
- Every f64 type diagnostic is a warning, not an error, and each one is a bug

## DO NOT

- **Do not commit or push** — the user handles all git operations (commit, push, tag); this includes `git add`, `git mv` and
  anything that stages
- **NEVER use `gh` CLI** — use `curl` to GitHub API only
- **Do not touch `rust-old/`** — it is frozen, read as text, and the maintainer's to delete
- **Do not add Rust to the tooling** — no cargo step, crate or binary in `scripts/` or the gates
- **Do not commit `tests/golden/`** (generated; its digests are committed), `build/`, or the published sources
- Do not modify `lib/` (vendored by `cyrius deps`), `src/special*.cyr` (generated by `scripts/vendor_pramana.py`), or hisab's code:
  file issues in its `docs/development/issues/`
- **Do not run two plain `cyrius` builds at once**: each writes `lib/` again. `--locked` ones only read it, and may run together
- Do not add unnecessary dependencies — keep it lean
- Do not skip benchmarks before claiming performance improvements
- **Do not update VERSION without explicit user permission**

## Documentation Structure

```
Root files (required):
  README.md          — status, modules, consumers, license
  CHANGELOG.md       — per-version changes (Added/Changed/Fixed/Removed)
  CLAUDE.md          — this file (Claude Code behavior constraints)
  CONTRIBUTING.md    — development process, principles, PR workflow
  SECURITY.md        — supported versions, scope, reporting
  CODE_OF_CONDUCT.md — Contributor Covenant
  LICENSE            — GPL-3.0

docs/:
  development/brahmanda-port-plan.md — the port plan of record
  development/state.md               — live state: each part's status and checks
  development/roadmap.md             — completed, backlog, future
  development/port-parity.md         — the probes' records and class F reports
  benchmarks-rust-v-cyrius.md        — the Rust record and the Cyrius twins
  architecture/overview.md           — module map, data flow, consumers
  adr/NNN-title.md                   — architectural decision records
  guides/                            — task-oriented how-tos
  examples/                          — runnable Cyrius examples, each with the output it must print (from the model)
rust-old/ — the Rust 1.0.1 crate: the functional spec, read as text
```

ADRs follow [`docs/adr/template.md`](docs/adr/template.md).

## CHANGELOG Format

Follow [Keep a Changelog](https://keepachangelog.com/): `Added`, `Changed`, `Fixed`, `Removed`, `Security`, `Performance`.

- Every PR/commit that changes behavior gets a CHANGELOG entry
- Performance claims MUST include benchmark numbers
- Breaking changes get a **Breaking** section with migration guide
- Group by module when multiple changes in one release
- Link to ADR if a change was driven by an architectural decision
