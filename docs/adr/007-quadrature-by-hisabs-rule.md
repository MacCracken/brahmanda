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
  - At Planck's parameters a distance needs 32 evaluations to z = 1, 192 to 1100 and 528 to 1e10, against 1.0.1's 401, and the age 496,
    against its 801. A cosmology that all but stops expanding needs more, 496 for a distance in the tests' example.
  - The evaluation count follows from the cosmology and the redshift, not from the values the rule returns, so there is no recursion depth
    to fail, and no error estimate to mistrust. A march ends at its limit, or at a panel that no longer changes the sum.
- **Negative** — values move from 1.0.1's, by its own errors above. Each is a row in ADR 003.
- **Neutral** — σ(R) still costs about a thousand evaluations, until it is tabulated per cosmology (roadmap).

## The panels (P4)

Chosen by `scripts/probes/p4_rules.py`, which measures each candidate rule's own error against the truth's integral in ulps of the exact
value, without the input spread: the strictest figure. Then the truth gate holds the whole function within its bound
([port-parity.md](../development/port-parity.md)).

| Integral | Variable | Panels | Evaluations | The rule's worst, over 400 cosmologies and redshifts |
|---|---|---|---:|---|
| χ and the distances built on it (R8, R25) | u = ln(1 + z) | a march from u = 0: each panel 0.75 wide, halved until \|L″\| w² and \|L‴\| w³ are at most 1/2 where it starts, for L = ln E² as a function of u, and no narrower than 2^-12 | at Planck's: 32 at z = 1, 96 at 10, 192 at 1100, 528 at 1e10; 496 at 10 for the tests' loitering cosmology | 5 units of 2^-53 over 925 drawn cosmologies, and 0.2 units over the dip's depth for 288 that loiter (`scripts/probes/m5_meshes.py`). P4's max(8, ⌈u/0.75⌉) uniform panels reach 6.7e7 and 1.2e11 there |
| lookback time (R8, R25) | u = ln(1 + z) | the same | the same | the truth gate's 0.89, and 0.33 where it loiters |
| age (R9, R25) | t = ln((1 + z′)/(1 + z)) | the same march, to the first panel that does not change the sum; dark energy alone to t = 40, and then its closed tail | 496 at Planck's z = 0 | 10 units over the drawn cosmologies, 0.6 where they loiter. P4's graded mesh over √a, 912 evaluations, reaches 2.4e4 and 2.2e10 |

| σ²(R), top hat (R5) | u = ln k below kR = 4; s = ln(x/4) for the window's smooth tail; x for its oscillating tail | a closed leading term below k_lo = min(1e-7, 1e-6/R); ln k panels no wider than 1; the smooth tail past the turnover and 45/(5 − n_s) e-folds more, panels no wider than 1; 48 half periods, one panel each, the partial sums averaged 24 times | about 1,200 | each part within a few ulp of the whole, over 60 rows (`scripts/probes/p4_sigma.py`). The low range's 15–26 ulp at worst come from evaluating T(k), not from the rule |
| d σ²/d ln R (R6) | the same | the same, with the slope's weight | about 1,200 | 3.8 ulp from its oscillating tail |
| σ², Gaussian and sharp k | u = ln k | the closed leading term, then panels no wider than 1, to x = 6.5 (Gaussian) or 1 (sharp k) | under 400 | the truth gate's 4.4 |
| Schechter's count (R11) | u = ln x below x = 1; x above | panels no wider than 0.75 in u and 3 in x, to 50 past max(x_min, 1, α + 1) | under 300 | the truth gate's 1.5 |

| the stellar mass density (R10) | u = ln((1 + z′)/(1 + z)), from 0 | panels no wider than 0.2 to z = 10, 12 of them from z = 0 | 192 | the truth gate's 1.3 on 316 rows (M5). P4's 8 uniform panels in z reach 76 there, and 1.4e4 units of 2^-53 where E² nearly vanishes just below z = 0, for Ω_m above about 1.5 (`scripts/probes/m5_meshes.py`) |
| the integrated Sachs-Wolfe effect (R4) | ln(1 + z) | panels no wider than 0.75 | 16 and up | 2.8 |
| Halofit's Gaussian moments (R23) | ln k | a closed leading term below k_lo, then panels no wider than 0.25 up to kR = 7.5 | about 1,100 a moment and radius | 2.6 for `halofit_nl` |
| Limber's C_l (R12) | t, with z = z_max t² | the age's graded mesh, each node's χ by the distances' rule | 912, and each node's χ | 0.74, on 3 rows |
| SHAM's halo abundance (R24) | t = ln(M/M_h) | a march from t = 0: each panel 10 e-folds of the mass function's decay where it starts, 1 + (\|d ln σ/d ln R\|/3)(ν² − 1), and no wider than 2; to the first panel that does not change the sum | about 100 mass functions | the truth gate's 0.76, on 7 rows; the march's own error is within the rounding of its mass functions up to 18 e-folds and a cap of 3, and 1e4 times that at a cap of 3.5 (`scripts/probes/m4_sham.py`) |

**Why the march follows E² (R25).** The Gauss rule's error on a panel is set by the nearest singularity of the integrand in the complex plane,
and an integrand made of 1/E has them where E² = 0. A closed cosmology, or one whose dark energy evolves, can have an E² that dips
towards 0 at some past redshift: its expansion all but stopped there. A pair of complex zeros then sits beside the range, at a
distance of about the square root of the dip's depth, and no fixed panel is narrow enough. L = ln E² has a logarithmic singularity at each
zero, so |L″| is large as 1/distance² and |L‴| as 2/distance³ there. They come in closed form from E²'s four terms. Two derivatives are
needed: |L″| passes through 0 on the way into a dip. Panels twice as wide leave the tests' cases right but not the age's (1.7e3 units), and
a bend of 1 reaches 22 units over the dip's depth.

**Why the terms are a²E²'s.** E²'s radiation overflows from z = 1e77 on, where the age would be 0, and a⁴E²'s dark energy underflows there,
where a universe with a trace of matter would have no finite age. a²E²'s stay in range to z = 1e154.

## Alternatives considered

- **Keep 1.0.1's rules** and only measure them. Results would stay closer to 1.x, but they would stay wrong, and most would cost more.
- **An adaptive rule.** Rejected in ADR 001 for its error estimate on the oscillating tail, and its evaluation count depends on the data.
- **brahmanda's own `src/quad.cyr`.** The plan first proposed it; the maintainer kept hisab, and hisab 3.6.0 has the rule.
