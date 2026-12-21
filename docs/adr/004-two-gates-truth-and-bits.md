# 004 — Two gates: the truth and the bits

**Status**: Accepted (D3, D4). P4 fixes K and is recorded here.
**Date**: 2026-12-21

## Context

falak's two-gate oracle (its ADR 008) checks each formula against the exact mathematics, and each result against the formula's own bits.
Its weak spots were formulas. brahmanda's are mostly integrals: σ(R), distances, ages, number densities and C_l. 1.0.1 stops each at a
fixed rule. Measured on 2026-12-20 (port plan §3.3), the errors run from 1e-13 to 2e-4, and one tail is 7 % off. A gate that compared
an integral only with its own rule would pass all of them.

## Decision

Every numeric function passes two gates, integrals and roots included.

1. **Truth**, on the model. The exact mathematics that the function's documentation states, on the same binary64 inputs, in MPFR. For an
   integral that is the integral, not the rule; for a root it is the root, not the last iterate. It is written from definitions and
   cited sources, never from Rust's formula. For a published fit, the fit is the definition. The model's error must be at most

   `K · (1 ulp of the exact result + the input spread)`

   where the input spread is how far the exact result moves when an input moves by half an ulp. An ill-conditioned question is then not
   blamed on the formula, and an unstable formula is not excused by it.
2. **Bits**, on the port. The model is the binary64 formula the port uses, every `+ − × ÷ √` IEEE-rounded and every transcendental
   correctly rounded ([ADR 005](005-correct-rounding-and-rust-float-semantics.md)). The port equals it at 0 ulp on x86_64 ELF, x86_64 PE
   and aarch64.

- **P4 fixes K once**, from the measured distribution over the whole library. It is never raised for one function. falak's K is 16, and
  the worst sound formula measured here so far is at 12.
- **A row outside the bound is a conflict, and accuracy wins**: the model's formula or rule changes, then the port's, and
  [ADR 003](003-port-divergences.md) gets a row. Otherwise the formula is 1.0.1's, in 1.0.1's operation order.
- **An integral's rule is chosen so that its own error is far below the bound**, over the whole range the function accepts. Where that
  cannot be had at a sane cost, the function's documentation states the range, and the rest is measured and reported.
- **An independent C `__float128` evaluation of each integral** is a third reference: measured, never gated, never a golden value's source.

Who wins, in order: a published definition, constant or coefficient that 1.0.1 cites; the exact mathematics; then Rust 1.0.1, for
everything else.

## Consequences

- **Positive** — the port is right as well as reproducible, and the claim is checked rather than argued.
- **Negative** — every function is written three times: truth, model, port. The worst rows have to be published whether they pass or
  not, or a loose K could hide a weak formula.

## Alternatives considered

- **Gate integrals only against their own rule.** Rejected: it would pass a void count whose slope term is off by 1e-6, or a Schechter
  tail that is 7 % off.
- **A fixed ulp bound.** Rejected: subtracting nearly equal inputs loses digits that no formula can recover.
