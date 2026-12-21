# 007 — Quadrature by hisab's 16-point rule, converged

**Status**: Accepted (D4, D9, D10). Supersedes [001](001-sigma-quadrature.md) for 2.0.0. P4 chooses each integral's panels and splits, and
its table is appended here.
**Date**: 2026-12-21

## Context

1.0.1 has two rules: hisab's composite 5-point Gauss-Legendre for σ(R), its slope and A_s (ADR 001), and a composite Simpson helper of its
own for every other integral, with 200 or 400 panels. Measured against `__float128` (port plan §3.3), σ²(R) is off by 1.3e-8 at 8 Mpc/h and
1.1e-5 at 300, because its range is also cut at both ends; distances by up to 2.8e-8; C_l by 2.3e-5 at l = 1; and the Schechter tail by 7 %.

Under ADR 004 an integral's value is the integral's, so these rules have to converge.

## Decision

- **hisab is the one source of quadrature** (the maintainer: "Accept, but keep hisab"). brahmanda writes no rule of its own, and the
  Simpson helper is not ported.
- The rule is hisab 3.6.0's `calc_integral_gauss_legendre(f, ctx, a, b, points, panels, out)`, always with **16 points**.
- **An integrand is a plain function `f(ctx, x: f64): f64`**, internal to brahmanda, with a record for its context. A failure inside one is kept in
  the context and the integrand returns a NaN, which the rule carries to the result. No public function takes a callback.
- **Each integral has a fixed number of panels and fixed splits**, chosen in P4 so that the rule's own error is far below the truth gate's
  bound over the accepted range. σ(R) is split at kR = 1, and its two tails have closed leading terms.
- **The dependency is pinned by tag and lock.** hisab documents its order of operations as part of its contract, and the bits gate shows
  any change. A new tag is taken on purpose, with the checks of the plan's §5 step 0.

3.6.0 passed those checks on 2026-12-21: correctly rounded nodes and weights, the same bits on three targets, no allocation, and no warning
in a consumer. The golden model (`scripts/oracle/model/quad.py`) covers every branch of the rule, and probe P1 holds it to hisab's bundle at 0
ulp on 263 results a target.

## Consequences

- **Positive**
  - Measured on hisab's rule: σ²(R) and its slope within 3.4e-12, from up to 2.3e-4; distances, times, ages and the stellar mass density
    within 5.8e-15, from up to 2.8e-8. P4 can go further where the panels are the limit, and has C_l and the Schechter tail to settle.
  - Distances and ages need about a third of 1.0.1's evaluations, and the stellar mass density about a sixth.
  - The evaluation count is fixed, so there is no recursion depth to fail, and no tolerance to tune.
- **Negative** — values move from 1.0.1's, by its own errors above. Each is a row in ADR 003.
- **Neutral** — σ(R) still costs about a thousand evaluations, until it is tabulated per cosmology (roadmap).

## Alternatives considered

- **Keep 1.0.1's rules** and only measure them. Results would stay closer to 1.x, but they would stay wrong, and most would cost more.
- **An adaptive rule.** Rejected in ADR 001 for its error estimate on the oscillating tail, and its evaluation count depends on the data.
- **brahmanda's own `src/quad.cyr`.** The plan first proposed it; the maintainer kept hisab, and hisab 3.6.0 has the rule.
