# 005 — Correct rounding, and Rust's float semantics

**Status**: Accepted (D12). P2 verified the functions on 2026-12-21; its result is at the end.
**Date**: 2026-12-21

## Context

1.0.1 calls glibc's transcendentals, some of which misround a small fraction of arguments, and compiler-builtins' `powi`, which rounds at
every multiply. Cyrius's builtin `exp`, `ln`, `sin` and `cos` are within 1 ulp but not correctly rounded, and their bits differ between
x86_64 and aarch64. The bits gate needs one answer for every function and argument.

## Decision

- **Every transcendental is correctly rounded in binary64**, through thin private wrappers (`_brahmanda_exp`, `_brahmanda_powf`, …) so a
  later swap is one file:
  - ganita's `_cr` tier for `exp`, `expm1`, `ln`, `log1p`, `log10`, `pow`, `sin` and `sincos`;
  - `ganita_f64_cbrt`, which is correctly rounded for every f64;
  - **`erfc` is pramana's port of CORE-MATH**, with its MIT notice kept. 1.0.1's Chebyshev fit is 1.6e-13 off in the far tail.
- **The incomplete gamma function**, which solves Sersic's b_n, is pramana's. It is within 4 ulp and not correctly rounded, but it is
  built of correctly rounded parts, so its bits are the same on every target and the model can repeat them.
  Since M5 no function of the library calls it: Sersic's b_n comes from generated polynomials ([ADR 003](003-port-divergences.md) rows 39
  and 40), whose bits the Python model gives too. It stays vendored and tested until the maintainer decides.
- **Both of pramana's functions are copied and marked `UPSTREAM(L1)`** (port plan §9). ganita's roadmap takes them from pramana when a second
  consumer needs them, and brahmanda drops its copies when ganita has them.
- `sqrt` is the hardware's, already correctly rounded.
- **`powi(x, n)` is xⁿ, rounded once**: `x * x` at n = 2, and tara's integer form above it.
- **Rust's float rules hold**: `max` ignores a NaN on either side, and `total_cmp` orders every bit pattern. The stdlib's helpers do the
  same, behind typed wrappers.
- **Operation order is the spec's**, except where ADR 004's truth gate changes a formula. Inside an integral it is hisab's documented
  order ([ADR 007](007-quadrature-by-hisabs-rule.md)).

## Consequences

- **Positive** — the same bits on the three targets; classes B, C, D and Q are gated at 0 ulp.
- **Negative** — brahmanda holds copies of two functions until ganita has them. `pow`, `exp` and `ln` cost several times glibc's; P6
  measures it.
- **Neutral** — values differ from 1.0.1's in the last place on some rows. Class F lists them (ADR 003 row 10).

## P2's result (2026-12-21)

On 3,035,108 arguments on each of x86_64 ELF, aarch64 and PE, ganita's nine functions and `erfc` gave MPFR's value every time. The incomplete
gamma is within 0.67 ulp, and its bits are the same on the three targets. The [record](../development/port-parity.md) has the table. The two
functions are copied by `scripts/vendor_pramana.py`, and stand on ganita's kernels, which are pramana's word for word.

## Alternatives considered

- **1.0.1's Chebyshev `erfc`.** Rejected for its error above.
- **Wait for ganita.** Rejected: upstream requests never block the port. hisab was the one exception, by the maintainer's word (D20).
