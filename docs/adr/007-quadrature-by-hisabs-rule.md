# 007 — Quadrature by hisab's 16-point rule, converged

**Status**: Accepted (D4, D9, D10). Supersedes [001](001-sigma-quadrature.md) for 2.0.0. P4 chooses each integral's panels and splits, and
its table is below. Amended for 2.0.1, after the audit of 2.0.0: the march's floor and end, σ(R)'s lower end, Schechter's count, and what the
closed form of R4 and Limber's bend rest on (R27, R28, R33, R34).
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
| χ and the distances built on it (R8, R25) | u = ln(1 + z) | a march from u = 0: each panel 0.75 wide, halved until \|L″\| w² and \|L‴\| w³ are at most 1/2 where it starts, for L = ln E² as a function of u; no wider than 4 over dark energy's own slope there, unless dark energy is gone for good; and no narrower than 2^-45 (R28; 2^-12 in 2.0.0) | at Planck's: 32 at z = 1, 96 at 10, 192 at 1100, 528 at 1e10; 496 at 10 for the tests' loitering cosmology | 5 units of 2^-53 over 925 drawn cosmologies, and 0.2 units over the dip's depth for 288 that loiter (`scripts/probes/m5_meshes.py`). P4's max(8, ⌈u/0.75⌉) uniform panels reach 6.7e7 and 1.2e11 there |
| lookback time (R8, R25) | u = ln(1 + z) | the same | the same | the truth gate's 0.89, and 0.33 where it loiters |
| age (R9, R25) | t = ln((1 + z′)/(1 + z)) | the same march, to the first panel that does not change the sum, once no more than about twice its integrand is left (R28); dark energy alone to t = 40, and then its closed tail | 496 at Planck's z = 0 | 10 units over the drawn cosmologies, 0.6 where they loiter. P4's graded mesh over √a, 912 evaluations, reaches 2.4e4 and 2.2e10 |

| σ²(R), top hat (R5) | u = ln k below kR = 4; s = ln(x/4) for the window's smooth tail; x for its oscillating tail | a closed leading term below k_lo = min(1e-7, 1e-6/R, 2e-6 Ω_m h/Θ²), or min(1e-12, 1e-9/R, 2e-11 Ω_m h/Θ²) for n_s below −1.5 (R26, R34); ln k panels no wider than 1; the smooth tail past the turnover and 45/(5 − n_s) e-folds more, panels no wider than 1; 48 half periods, one panel each, the partial sums averaged 24 times | about 1,200 | each part within a few ulp of the whole, over 60 rows (`scripts/probes/p4_sigma.py`). The low range's 15–26 ulp at worst come from evaluating T(k), not from the rule |
| d σ²/d ln R (R6) | the same | the same, with the slope's weight | about 1,200 | 3.8 ulp from its oscillating tail |
| σ², Gaussian and sharp k | u = ln k | the closed leading term, then panels no wider than 1, to x = 6.5 (Gaussian) or 1 (sharp k) | under 400 | the truth gate's 4.4 |
| Schechter's count (R11, R33) | t = ln(x/r), r the greater of x_min and the peak, from x_min up | a march, over the integrand's value at r: each panel as wide as leaves the integrand's logarithm, whose slope is α + 1 − x, a change of 8 at most, and no wider than 0.75; past the peak, to the first that does not change the sum; short of it, from 64 e-folds below it at the earliest | 176 for α = −1.2 at log M* = 10, log M*₀ = 10.65 | the truth gate's 2.4, for α from −30 to 170 and log M* to 13.9. 2.0.0's panels, 3 wide in x to 50 past the peak, are past K = 16 for α above 12 and below −2.5 |

| the stellar mass density (R10) | u = ln((1 + z′)/(1 + z)), from 0 | panels no wider than 0.2 to z = 10, 12 of them from z = 0 | 192 | the truth gate's 1.3 on 316 rows (M5). P4's 8 uniform panels in z reach 76 there, and 1.4e4 units of 2^-53 where E² nearly vanishes just below z = 0, for Ω_m above about 1.5 (`scripts/probes/m5_meshes.py`) |
| the integrated Sachs-Wolfe effect (R4) | — | none: a closed form since M6, below | 0 | the truth gate's 3.9. P4's rule, ln(1 + z) in panels no wider than 0.75, is past 16 on 68 of 144 drawn rows, and by up to 1e13 where a cosmology loiters (`scripts/probes/m6_meshes.py`) |
| Halofit's Gaussian moments (R23) | u = ln k | a closed leading term below u = −22, or −30 for n_s below −1.5 (R26), or lower where the matter is thin (R34), then panels of exactly 0.5 to the first end past kR = 7.5 | up to 928 of Δ² a call, whatever the radii; as many of e^(−y²) a radius | 10 units of 2^-53 over 144 moments, as at 0.75; panels of 1 reach 1.3e3 (`scripts/probes/m6_meshes.py`). The truth gate's 2.6 for `halofit_nl` |
| Limber's C_l (R12) | s = ln(z_max/z), from 0 | the distances' march, to the first panel that does not change the sum; a panel is as narrow as the bend of ln E² or that of ln G asks, below; none but a panel below z = 2^-10 ends it (R28); each node's χ by the distances' rule | about 610, and each node's χ | 12 units of 2^-53 over 117 drawn rows, and 0.5 over the dip's depth for 39 that loiter (`scripts/probes/m6_meshes.py`); beside a pole of the growth fit 2.5 where G comes down to 0.05, and 30 at 0.005. P4's graded mesh over √(z/z_max), 912 evaluations, reaches 1.4e12 and 1.1e10 |
| SHAM's halo abundance (R24) | t = ln(M/M_h) | a march from t = 0: each panel 10 e-folds of the mass function's decay where it starts, 1 + (\|d ln σ/d ln R\|/3)(ν² − 1), and no wider than 2; to the first panel that does not change the sum | about 100 mass functions | the truth gate's 0.76, on 7 rows; the march's own error is within the rounding of its mass functions up to 18 e-folds and a cap of 3, and 1e4 times that at a cap of 3.5 (`scripts/probes/m4_sham.py`) |

**Why the march follows E² (R25).** The Gauss rule's error on a panel is set by the nearest singularity of the integrand in the complex plane,
and an integrand made of 1/E has them where E² = 0. A closed cosmology, or one whose dark energy evolves, can have an E² that dips
towards 0 at some past redshift: its expansion all but stopped there. A pair of complex zeros then sits beside the range, at a
distance of about the square root of the dip's depth, and no fixed panel is narrow enough. L = ln E² has a logarithmic singularity at each
zero, so |L″| is large as 1/distance² and |L‴| as 2/distance³ there. They come in closed form from E²'s four terms. Two derivatives are
needed: |L″| passes through 0 on the way into a dip. Panels twice as wide leave the tests' cases right but not the age's (1.7e3 units), and
a bend of 1 reaches 22 units over the dip's depth.

**Why the terms are a²E²'s.** E²'s radiation overflows from z = 1e77 on, where the age would be 0, and a⁴E²'s dark energy underflows there,
where a universe with a trace of matter would have no finite age. a²E²'s stay in range for a scale factor from 1e-150 up. The age's march goes
some 19 e-folds below its own, 40 for dark energy alone, so a start with √(a²E²) outside 2^-448 to 2^459 is refused: from z = 1.55e140 up for
Planck, and from about 1e135 for dark energy alone, which falls. The truth gate draws to 1e140 and 1e134. The distances and the lookback time go by
E² itself, and are refused from z ≈ 1.3e154, where (1 + z)² is past an f64.

**Why the floor is so low (R28).** Beside a zero of E² the panels shrink by a constant factor, so they reach 2^-45 in a few dozen, and only there.
A floor of 2^-12 stepped over the zero: a universe that bounced at z = 1.1479724 had a distance of 9,260 Mpc to z = 1.1479725. So near a zero, E² is what
its terms leave when they cancel, and it can come to 0 to the last bit at a panel's start, where the bend is 0/0 and says nothing. A march ends there
with a NaN, and Limber's does where G comes to 0. (The first form of R28 took the full width instead, and stepped over one shallow bounce in twenty.)

**Why a march ends only where little is left (R28).** Dark energy of w₀ = 80 and w_a = −130 rises above everything else by a hundred orders and
falls below it again, all below z = 3. In the hump a panel adds nothing, and what lies past it is most of the integral. So a range with an end is
marched to it, and an infinite one ends only where matter, radiation or curvature has the most of E², or dark energy that goes on rising, and where a
panel of the usual width would add nothing either. Where dark energy's density is negative it ends only once the terms that rise as fast as it, or
faster, have more: otherwise E² has a zero ahead, and the universe no beginning.

**Why the integrated Sachs-Wolfe effect needs no rule (R4, R27).** Φ(z) = (1 + z)D(z)/D(0) is G(0)/G(z), G being CPT92's denominator over
Ω_m(z), from E²'s terms over matter's: G = s^(3/7) + 3/2 + κ + (ρ + λ)(2 + 1/s)/140, s = 1 + ρ + κ + λ = 1/Ω_m(z). So Φ₁ − Φ₂ is
G(0)(G₂ − G₁)/(G₁G₂), and G₂ − G₁ is a sum of the differences of its own terms: Δρ and Δκ from z₂ − z₁, Δλ by `expm1` of dark energy's own
exponent, whose CPL part is the NFW mass's series (R1), and s₁^(3/7) expm1((3/7) ln(s₂/s₁)). Nothing cancels but what the inputs make cancel. (2.0.0's
closure had no κ, and a numerator of two terms of one sign.)

**Why a steep spectrum starts lower (R26).** Δ² goes as k^(3+n_s), so for n_s near −3 the part of σ² below any k_lo is most of it. The closed
term takes T(k) for 1 there, and it is 1 − 440 q²; at P4's k_lo that is 2e-10 off for a share of the whole that no longer vanishes.
P4 drew n_s from −1 up, where the share does. The rule was past K = 16 below n_s ≈ −2.1, and 3e-11 off, relative, at −2.85.

**Why σ(R)'s lower end follows the matter (R34).** The closed term takes T(k) for 1 below k_lo, and it is a function of q = kΘ²/(Ω_m h) but for the
baryons. So k_lo has to be a share of Ω_m h/Θ². A fixed 1e-7 h/Mpc is one for Ω_m h above 0.05, and 0.4 % off at 1e-8. Halofit's
moments start at the same share, or at ln k = −22 where that is lower.

**Why Limber's march watches the growth fit too (R12, R27).** D² has its own singularity, a double pole where G is 0, which is nearer than E²'s
zeros in a closed universe that all but stops expanding. The bend of ln|G| comes in closed form from the same terms as that of ln E². Where G
comes to 0 below z_max the integral diverges, and is refused. The same two bends walk from 0 to z for `growth_factor_w` where a pole is possible at all, a
closed universe with Ω_k below −Ω_m or a negative Ω_Λ, so that no D(z) is given from beyond one.

## Alternatives considered

- **Keep 1.0.1's rules** and only measure them. Results would stay closer to 1.x, but they would stay wrong, and most would cost more.
- **An adaptive rule.** Rejected in ADR 001 for its error estimate on the oscillating tail, and its evaluation count depends on the data.
- **brahmanda's own `src/quad.cyr`.** The plan first proposed it; the maintainer kept hisab, and hisab 3.6.0 has the rule.
