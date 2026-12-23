# Architecture Decision Records

Decisions about brahmanda: what we chose, the context, and the consequences we accept.

- **Filename**: `NNN-kebab-case-title.md`, zero-padded to three digits. Never renumber.
- **One decision per ADR.** A later decision gets a new ADR, and the old one's status becomes `Superseded by NNN`.
- Accepted records are amended, never rewritten. Start from [`template.md`](template.md).

| ADR | Title | Status |
|---|---|---|
| [001](001-sigma-quadrature.md) | Gauss-Legendre quadrature for σ(R) | Accepted for the Rust crate; superseded by 007 for 2.0.0 |
| [002](002-cyrius-port-rust-spec-accuracy-reference.md) | Port to Cyrius as 2.0.0: Rust 1.0.1 is the functional spec, accuracy is the reference | Accepted |
| [003](003-port-divergences.md) | The divergence register from Rust 1.0.1 | Accepted (rows appended as the port finds them) |
| [004](004-two-gates-truth-and-bits.md) | Two gates: the truth and the bits | Accepted (K = 16, fixed by P4) |
| [005](005-correct-rounding-and-rust-float-semantics.md) | Correct rounding, and Rust's float semantics | Accepted (P2 verified) |
| [006](006-json-byte-compatible-with-1x.md) | JSON byte-compatible with 1.x | Accepted (P5 verified) |
| [007](007-quadrature-by-hisabs-rule.md) | Quadrature by hisab's 16-point rule, converged | Accepted (amended for 2.0.1) |
| [008](008-how-bridges-are-built.md) | How the bridges are built, and which 2.1.0 holds | Accepted |
| [009](009-orbital-bridge.md) | The orbital bridge: a satellite in a halo | Accepted |
| [010](010-stellar-bridge.md) | The stellar bridge: stars and cosmic time | Accepted |

The plan of record is the [port plan](../development/brahmanda-port-plan.md). Why a decision was made lives here; what is non-obvious about
the code lives in [`../architecture/`](../architecture/); how to do something lives in [`../guides/`](../guides/).
