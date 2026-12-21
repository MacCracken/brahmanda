# ADR 001 — Gauss-Legendre quadrature for σ(R)

- **Status:** accepted for the Rust crate (1.0.1); superseded for 2.0.0 by [007](007-quadrature-by-hisabs-rule.md)
- **Supersedes:** the 1.0.0 design note "exact numerical integration via `hisab::calc::integral_adaptive_simpson` for sigma(R) and normalization"

## Context

σ²(R) = A_s ∫ k^(3+n_s) T²(k) W²(kR) d ln k / (2π²) feeds the σ₈ normalization, every mass function and bias, the void size function and (with a Gaussian window) Halofit. Its slope d ln σ / d ln R is a second integral of the same kind.

1.0.0 called `hisab::calc::integral_adaptive_simpson` with an absolute tolerance of 10⁻⁸ on an integrand of order 10⁻⁵. Simpson accepted coarse estimates after about 50 evaluations, which left σ(30 Mpc/h) 13% low. The audit compared the options on the Planck 2018 integrand with the top-hat window, against a 40,000-panel Gauss-Legendre reference. The table gives relative error in σ² and wall time per evaluation on the development machine.

| Method | Error, R = 1 | Error, R = 8 | Error, R = 30 | Time |
|---|---:|---:|---:|---:|
| adaptive Simpson, abs. tol 10⁻⁸ (1.0.0) | 1.0×10⁻⁴ | 0.8% | 25% | 2.7 µs |
| adaptive Simpson, rel. tol 10⁻⁷, 16 pieces | 1.5×10⁻⁷ | 4.2×10⁻⁷ | 1.5×10⁻⁶ | ~42 µs |
| composite 5-pt Gauss-Legendre, 16 panels / e-fold | 5×10⁻¹⁰ | 5.5×10⁻⁹ | 2.5×10⁻⁸ | 32–42 µs |
| composite 5-pt Gauss-Legendre, 32 panels / e-fold | 2×10⁻¹² | 9×10⁻¹² | 5×10⁻¹¹ | 62–82 µs |

At its nominal 10⁻⁷ tolerance, adaptive Simpson's realized error was 10–15× larger, because its Richardson estimate is not conservative on the oscillating top-hat tail. Raising the number of starting pieces from 16 to 64 did not help. For the slope integrand 2WW′x, Gauss-Legendre at 16 panels per e-fold is accurate to ≤ 4×10⁻⁶ for R ≤ 30 Mpc/h.

## Decision

σ², its slope and the σ₈ normalization use `hisab::calc::integral_gauss_legendre`, composite 5-point Gauss-Legendre, with 16 panels per e-fold of k from 10⁻⁴ h/Mpc to 200/R (1/R for sharp-k). The upper limit is set where the top-hat tail falls below 10⁻⁸ of σ².

## Consequences

- Same accuracy class as a 10⁻⁸-tolerance adaptive rule at the cost of the 10⁻⁷ one; quadrature still comes from hisab.
- The evaluation count is fixed (≈ 16 × 5 per e-fold), so there is no recursion-depth failure mode, and a NaN integrand is reported immediately.
- σ(R) costs ~40 µs instead of 2.7 µs. Callers that evaluate many radii (mass-function tables, SHAM) pay for that until σ(R) is tabulated per `Cosmology` (roadmap: interpolation tables / caching).
- Accuracy degrades for R ≫ 30 Mpc/h (3×10⁻⁶ in σ² at R = 300) because the integrand's features approach k_min. This is outside the halo and void mass range.
