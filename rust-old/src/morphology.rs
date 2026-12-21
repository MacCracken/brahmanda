//! Galaxy morphology — Hubble classification, structural parameters.
//!
//! Classification of galaxies by type and measurement of their
//! structural properties (effective radius, Sersic profile, mass-to-light).

use serde::{Deserialize, Serialize};

use crate::error::{BrahmandaError, ensure_finite, invalid_galaxy, require_finite};

/// Hubble classification of galaxy morphology.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[non_exhaustive]
pub enum HubbleType {
    /// Elliptical (E0–E7).
    Elliptical,
    /// Lenticular (S0).
    Lenticular,
    /// Spiral (Sa, Sb, Sc, Sd).
    Spiral,
    /// Barred spiral (SBa, SBb, SBc).
    BarredSpiral,
    /// Irregular.
    Irregular,
}

impl core::fmt::Display for HubbleType {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Elliptical => f.write_str("Elliptical"),
            Self::Lenticular => f.write_str("Lenticular"),
            Self::Spiral => f.write_str("Spiral"),
            Self::BarredSpiral => f.write_str("Barred Spiral"),
            Self::Irregular => f.write_str("Irregular"),
        }
    }
}

/// Structural parameters of a galaxy.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[must_use]
pub struct GalaxyProperties {
    /// Hubble morphological type.
    pub hubble_type: HubbleType,
    /// Total stellar mass (solar masses).
    pub stellar_mass_msun: f64,
    /// Effective (half-light) radius (kpc).
    pub effective_radius_kpc: f64,
    /// Sersic index n (1=exponential disk, 4=de Vaucouleurs elliptical).
    pub sersic_index: f64,
    /// Velocity dispersion (km/s) — for ellipticals / bulges.
    pub velocity_dispersion_km_s: f64,
}

/// Sersic surface brightness profile: I(R) = I_e exp{-b_n [(R/R_e)^(1/n) - 1]}.
///
/// Returns the intensity ratio I(R)/I_e.
///
/// b_n (defined by γ(2n, b_n) = Γ(2n)/2, so that R_e encloses half the
/// light) uses the Ciotti & Bertin (1999) expansion
/// b_n ≈ 2n − 1/3 + 4/(405n) + 46/(25515n²) for n ≥ 1 (relative error
/// ≤ 4×10⁻⁶; 5×10⁻⁷ at n = 1, 1.3×10⁻⁷ at n = 4) and is solved exactly
/// (≈ 10⁻¹⁵) for n < 1, where the asymptotic series degrades.
///
/// # Arguments
/// * `r` — Galactocentric radius (≥ 0).
/// * `r_e` — Effective (half-light) radius (same units as r).
/// * `n` — Sersic index (must be > 0).
///
/// ```
/// use brahmanda::morphology::sersic_profile;
///
/// // At R = R_e, the profile returns ~1.0
/// let i = sersic_profile(1.0, 1.0, 4.0).unwrap();
/// assert!((i - 1.0).abs() < 0.01);
///
/// // Intensity decreases outward
/// let i_outer = sersic_profile(3.0, 1.0, 4.0).unwrap();
/// assert!(i_outer < i);
/// ```
#[inline]
pub fn sersic_profile(r: f64, r_e: f64, n: f64) -> Result<f64, BrahmandaError> {
    require_finite(r, "sersic_profile")?;
    require_finite(r_e, "sersic_profile")?;
    require_finite(n, "sersic_profile")?;
    if r_e <= 0.0 || n <= 0.0 {
        return Err(invalid_galaxy("sersic_profile: r_e and n must be positive"));
    }
    if r < 0.0 {
        return Err(invalid_galaxy("sersic_profile: r must be non-negative"));
    }
    let b_n = sersic_b(n);
    let ratio = (r / r_e).powf(1.0 / n);
    ensure_finite((-b_n * (ratio - 1.0)).exp(), "sersic_profile")
}

/// Sersic b_n, defined by γ(2n, b_n) = Γ(2n)/2.
///
/// For n ≥ 1, the Ciotti & Bertin (1999) expansion through the n⁻² term
/// (relative error ≤ 4×10⁻⁶). Below n = 1 that asymptotic series degrades
/// (7×10⁻⁴ at n = 0.5), so b_n is solved exactly by Newton iteration in
/// ln b on the regularized incomplete gamma function (≤ 6 iterations).
#[inline]
fn sersic_b(n: f64) -> f64 {
    if n >= 1.0 {
        2.0 * n - 1.0 / 3.0 + 4.0 / (405.0 * n) + 46.0 / (25_515.0 * n * n)
    } else {
        sersic_b_exact(n)
    }
}

/// Solve P(2n, b) = 1/2 for b, with P the regularized lower incomplete gamma.
///
/// With a = 2n and S(x) = Σ_k x^k / ((a+1)…(a+k)),
/// ln P = a ln x − x − ln Γ(a+1) + ln S and d ln P / d ln x = a / S.
/// ln P is concave in ln x and the start point (the root of its small-x
/// linearization) lies left of the root, so Newton converges monotonically.
#[cold]
fn sersic_b_exact(n: f64) -> f64 {
    let a = 2.0 * n;
    let ln_gamma_a1 = ln_gamma_1_to_3(a + 1.0);
    let ln_half = -std::f64::consts::LN_2;
    let mut u = (ln_half + ln_gamma_a1) / a;
    for _ in 0..60 {
        let x = u.exp();
        // S(x); for b < a + 1 (always the case here) the terms shrink geometrically.
        let (mut term, mut sum, mut k) = (1.0_f64, 1.0_f64, 1.0_f64);
        while term > 1e-17 * sum {
            term *= x / (a + k);
            sum += term;
            k += 1.0;
        }
        let f = a * u - x - ln_gamma_a1 + sum.ln() - ln_half;
        let du = -f * sum / a;
        u += du;
        if du.abs() < 1e-14 {
            break;
        }
    }
    u.exp()
}

/// ln Γ(x) for 1 ≤ x ≤ 3: Lanczos approximation (g = 7, 9 terms), absolute
/// error < 5×10⁻¹⁵ on that range. (`f64::ln_gamma` is not stable in std.)
fn ln_gamma_1_to_3(x: f64) -> f64 {
    const G: f64 = 7.0;
    const P: [f64; 9] = [
        0.999_999_999_999_809_9,
        676.520_368_121_885_1,
        -1_259.139_216_722_402_8,
        771.323_428_777_653_1,
        -176.615_029_162_140_6,
        12.507_343_278_686_905,
        -0.138_571_095_265_720_12,
        9.984_369_578_019_572e-6,
        1.505_632_735_149_311_6e-7,
    ];
    let x = x - 1.0;
    let t = x + G + 0.5;
    let mut sum = P[0];
    for (i, &p) in P.iter().enumerate().skip(1) {
        sum += p / (x + i as f64);
    }
    0.5 * (2.0 * std::f64::consts::PI).ln() + (x + 0.5) * t.ln() - t + sum.ln()
}

/// Faber-Jackson relation: L ∝ σ⁴ (for elliptical galaxies).
///
/// Returns luminosity ratio L/L_ref = (σ/σ_ref)⁴.
///
/// # Arguments
/// * `sigma` — Velocity dispersion (km/s).
/// * `sigma_ref` — Reference velocity dispersion (km/s).
///
/// ```
/// use brahmanda::morphology::faber_jackson_ratio;
///
/// // Double the velocity dispersion → 16× the luminosity
/// let ratio = faber_jackson_ratio(400.0, 200.0).unwrap();
/// assert!((ratio - 16.0).abs() < 1e-6);
/// ```
#[inline]
pub fn faber_jackson_ratio(sigma: f64, sigma_ref: f64) -> Result<f64, BrahmandaError> {
    require_finite(sigma, "faber_jackson_ratio")?;
    require_finite(sigma_ref, "faber_jackson_ratio")?;
    if sigma <= 0.0 || sigma_ref <= 0.0 {
        return Err(invalid_galaxy(
            "faber_jackson_ratio: dispersions must be positive",
        ));
    }
    ensure_finite((sigma / sigma_ref).powi(4), "faber_jackson_ratio")
}

/// Tully-Fisher relation: L ∝ v_rot^α (for spiral galaxies).
///
/// Returns luminosity ratio L/L_ref = (v/v_ref)^alpha.
/// Typical α ≈ 4 (B-band) or α ≈ 3.5 (infrared).
///
/// ```
/// use brahmanda::morphology::tully_fisher_ratio;
///
/// let ratio = tully_fisher_ratio(300.0, 150.0, 4.0).unwrap();
/// assert!((ratio - 16.0).abs() < 1e-6);
/// ```
#[inline]
pub fn tully_fisher_ratio(v_rot: f64, v_ref: f64, alpha: f64) -> Result<f64, BrahmandaError> {
    require_finite(v_rot, "tully_fisher_ratio")?;
    require_finite(v_ref, "tully_fisher_ratio")?;
    require_finite(alpha, "tully_fisher_ratio")?;
    if v_rot <= 0.0 || v_ref <= 0.0 {
        return Err(invalid_galaxy(
            "tully_fisher_ratio: velocities must be positive",
        ));
    }
    ensure_finite((v_rot / v_ref).powf(alpha), "tully_fisher_ratio")
}

/// Mass-metallicity relation — Tremonti et al. (2004).
///
/// 12 + log₁₀(O/H) as a function of stellar mass, with an asymptotic
/// turnover at high mass. Calibrated for z ≈ 0 star-forming galaxies.
///
/// Uses the polynomial fit:
/// 12 + log(O/H) = -1.492 + 1.847 x - 0.08026 x²
/// where x = log₁₀(M* / M_sun).
///
/// # Arguments
/// * `log_m_star` — log₁₀(M*/M_sun), valid range ~8–12.
///
/// ```
/// use brahmanda::morphology::mass_metallicity_tremonti;
///
/// // Solar neighborhood: M* ~ 10^10.5 → 12+log(O/H) ≈ 8.9
/// let z_met = mass_metallicity_tremonti(10.5).unwrap();
/// assert!(z_met > 8.5 && z_met < 9.3, "MZR at 10.5: {z_met}");
///
/// // Dwarf galaxy: lower metallicity
/// let z_dwarf = mass_metallicity_tremonti(8.0).unwrap();
/// assert!(z_dwarf < z_met);
/// ```
pub fn mass_metallicity_tremonti(log_m_star: f64) -> Result<f64, BrahmandaError> {
    require_finite(log_m_star, "mass_metallicity_tremonti")?;
    let x = log_m_star;
    let oh = -1.492 + 1.847 * x - 0.08026 * x * x;
    ensure_finite(oh, "mass_metallicity_tremonti")
}

/// Mass-metallicity relation with redshift evolution.
///
/// Extends the Tremonti (2004) z=0 relation to higher redshift using
/// the observed ~0.3 dex offset per unit redshift (Zahid et al. 2014):
///
/// 12 + log(O/H)(z) ≈ MZR(z=0) - 0.3 × z
///
/// ```
/// use brahmanda::morphology::mass_metallicity_z;
///
/// let z0 = mass_metallicity_z(10.5, 0.0).unwrap();
/// let z1 = mass_metallicity_z(10.5, 1.0).unwrap();
/// assert!(z0 > z1, "higher z → lower metallicity");
/// assert!((z0 - z1 - 0.3).abs() < 0.01);
/// ```
pub fn mass_metallicity_z(log_m_star: f64, z: f64) -> Result<f64, BrahmandaError> {
    require_finite(z, "mass_metallicity_z")?;
    if z < 0.0 {
        return Err(invalid_galaxy("mass_metallicity_z: z must be non-negative"));
    }
    let mzr_0 = mass_metallicity_tremonti(log_m_star)?;
    ensure_finite(mzr_0 - 0.3 * z, "mass_metallicity_z")
}

/// Cosmic star formation rate density — Madau & Dickinson (2014).
///
/// ρ_SFR(z) = 0.015 × (1+z)^2.7 / [1 + ((1+z)/2.9)^5.6]
///
/// Returns the star formation rate density in M_sun yr⁻¹ Mpc⁻³.
///
/// ```
/// use brahmanda::morphology::sfr_density_madau_dickinson;
///
/// // SFR peaks at z ≈ 2
/// let sfr_0 = sfr_density_madau_dickinson(0.0).unwrap();
/// let sfr_2 = sfr_density_madau_dickinson(2.0).unwrap();
/// let sfr_5 = sfr_density_madau_dickinson(5.0).unwrap();
/// assert!(sfr_2 > sfr_0, "SFR peaks around z~2");
/// assert!(sfr_2 > sfr_5, "SFR declines at high z");
/// ```
pub fn sfr_density_madau_dickinson(z: f64) -> Result<f64, BrahmandaError> {
    require_finite(z, "sfr_density_madau_dickinson")?;
    if z < 0.0 {
        return Err(invalid_galaxy(
            "sfr_density_madau_dickinson: z must be non-negative",
        ));
    }
    let opz = 1.0 + z;
    let rho_sfr = 0.015 * opz.powf(2.7) / (1.0 + (opz / 2.9).powf(5.6));
    ensure_finite(rho_sfr, "sfr_density_madau_dickinson")
}

/// Cumulative stellar mass density — integrated Madau-Dickinson SFR.
///
/// ρ*(z) = ∫_z^∞ ρ_SFR(z') |dt/dz'| dz'
///
/// Approximate: integrates from z to z_max=10 using the SFR density
/// and cosmic time relation |dt/dz| = 1/((1+z)H(z)). Returns 0 for z ≥ 10.
///
/// Returns the stellar mass formed, in M_sun Mpc⁻³. No return fraction is
/// applied: Madau & Dickinson's (2014) surviving stellar mass density is
/// (1 − R) times this, with R = 0.27 for a Salpeter IMF.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::morphology::stellar_mass_density;
///
/// let cosmo = Cosmology::planck2018();
/// let rho_0 = stellar_mass_density(0.0, &cosmo).unwrap();
/// let rho_2 = stellar_mass_density(2.0, &cosmo).unwrap();
/// assert!(rho_0 > rho_2, "more stars at z=0 than z=2");
/// assert!(rho_0 > 1e7, "ρ*(z=0) should be substantial");
/// ```
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn stellar_mass_density(
    z: f64,
    cosmo: &crate::cosmology::Cosmology,
) -> Result<f64, BrahmandaError> {
    require_finite(z, "stellar_mass_density")?;
    if z < 0.0 {
        return Err(invalid_galaxy(
            "stellar_mass_density: z must be non-negative",
        ));
    }

    let z_max = 10.0;
    if z >= z_max {
        return Ok(0.0);
    }

    let h0_per_yr = cosmo.h0_si * 3.155_76e7; // s⁻¹ → yr⁻¹
    let sum = crate::power_spectrum::simpson(
        |zz| {
            let sfr = sfr_density_madau_dickinson(zz)?;
            let e = crate::power_spectrum::hubble_parameter_ratio(zz, cosmo)?;
            Ok(sfr / ((1.0 + zz) * h0_per_yr * e))
        },
        z,
        z_max,
        200,
    )?;

    ensure_finite(sum, "stellar_mass_density")
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_sersic_at_effective_radius() {
        // At R = R_e, profile should return ~1.0 (I/I_e = 1)
        let i = sersic_profile(1.0, 1.0, 4.0).unwrap();
        assert!((i - 1.0).abs() < 0.01, "Sersic at R_e: {i}");
    }

    #[test]
    fn test_sersic_decreases_outward() {
        let i1 = sersic_profile(1.0, 1.0, 4.0).unwrap();
        let i2 = sersic_profile(3.0, 1.0, 4.0).unwrap();
        assert!(i2 < i1);
    }

    #[test]
    fn test_faber_jackson_scaling() {
        // Double σ → 16× luminosity
        let ratio = faber_jackson_ratio(400.0, 200.0).unwrap();
        assert!((ratio - 16.0).abs() < 1e-6);
    }

    #[test]
    fn test_tully_fisher_scaling() {
        let ratio = tully_fisher_ratio(300.0, 150.0, 4.0).unwrap();
        assert!((ratio - 16.0).abs() < 1e-6);
    }

    #[test]
    fn test_invalid_inputs_rejected() {
        assert!(sersic_profile(1.0, -1.0, 4.0).is_err());
        assert!(sersic_profile(1.0, 1.0, 0.0).is_err());
        assert!(faber_jackson_ratio(-1.0, 200.0).is_err());
        assert!(tully_fisher_ratio(f64::NAN, 150.0, 4.0).is_err());
    }

    // -- mass-metallicity --

    #[test]
    fn test_mzr_increases_with_mass() {
        let z8 = mass_metallicity_tremonti(8.0).unwrap();
        let z10 = mass_metallicity_tremonti(10.0).unwrap();
        let z11 = mass_metallicity_tremonti(11.0).unwrap();
        // MZR has turnover, but should increase from 8 → 10
        assert!(z10 > z8, "metallicity should increase with mass");
        // Near turnover at high mass
        assert!(z11 > z8);
    }

    #[test]
    fn test_mzr_solar_neighborhood() {
        let z = mass_metallicity_tremonti(10.5).unwrap();
        assert!(z > 8.5 && z < 9.3, "solar neighborhood: {z}");
    }

    #[test]
    fn test_mzr_z_evolution() {
        let z0 = mass_metallicity_z(10.0, 0.0).unwrap();
        let z1 = mass_metallicity_z(10.0, 1.0).unwrap();
        let z2 = mass_metallicity_z(10.0, 2.0).unwrap();
        assert!(z0 > z1 && z1 > z2, "metallicity decreases with z");
    }

    #[test]
    fn test_mzr_invalid() {
        assert!(mass_metallicity_tremonti(f64::NAN).is_err());
        assert!(mass_metallicity_z(10.0, -1.0).is_err());
    }

    // -- SFR density --

    #[test]
    fn test_sfr_peaks_around_z2() {
        let sfr_0 = sfr_density_madau_dickinson(0.0).unwrap();
        let sfr_2 = sfr_density_madau_dickinson(2.0).unwrap();
        let sfr_5 = sfr_density_madau_dickinson(5.0).unwrap();
        assert!(sfr_2 > sfr_0 && sfr_2 > sfr_5, "SFR should peak near z~2");
    }

    #[test]
    fn test_sfr_z0_value() {
        let sfr = sfr_density_madau_dickinson(0.0).unwrap();
        // ρ_SFR(z=0) ≈ 0.015 M_sun/yr/Mpc³
        assert!(sfr > 0.005 && sfr < 0.03, "ρ_SFR(z=0) = {sfr}");
    }

    #[test]
    fn test_sfr_positive() {
        for z in [0.0, 1.0, 3.0, 6.0, 10.0] {
            let sfr = sfr_density_madau_dickinson(z).unwrap();
            assert!(sfr > 0.0);
        }
    }

    #[test]
    fn test_sfr_invalid() {
        assert!(sfr_density_madau_dickinson(-1.0).is_err());
        assert!(sfr_density_madau_dickinson(f64::NAN).is_err());
    }

    // -- stellar mass density --

    #[test]
    fn test_stellar_mass_density_decreases_with_z() {
        let cosmo = crate::Cosmology::planck2018();
        let rho_0 = stellar_mass_density(0.0, &cosmo).unwrap();
        let rho_1 = stellar_mass_density(1.0, &cosmo).unwrap();
        let rho_3 = stellar_mass_density(3.0, &cosmo).unwrap();
        assert!(rho_0 > rho_1 && rho_1 > rho_3);
    }

    #[test]
    fn test_stellar_mass_density_positive() {
        let cosmo = crate::Cosmology::planck2018();
        let rho = stellar_mass_density(0.0, &cosmo).unwrap();
        assert!(rho > 0.0);
    }

    #[test]
    fn test_stellar_mass_density_invalid() {
        let cosmo = crate::Cosmology::planck2018();
        assert!(stellar_mass_density(-1.0, &cosmo).is_err());
    }

    #[test]
    fn test_sersic_b_reference() {
        // Exact b_n from γ(2n, b) = Γ(2n)/2 (bisection on the incomplete gamma
        // in stdlib Python with math.lgamma).
        for (n, exact, tol) in [
            (0.02, 1.728_164_683_942_634_2e-8, 1e-12),
            (0.05, 5.933_911_044_602_232e-4, 1e-12),
            (0.1, 0.020_746_339_192_824_793, 1e-12),
            (0.2, 0.145_078_141_643_435_35, 1e-12),
            (0.3, 0.315_702_017_016_108, 1e-12),
            (0.36, 0.426_062_166_786_737_14, 1e-12),
            (0.5, std::f64::consts::LN_2, 1e-12),
            (0.75, 1.182_986_942_187_668_9, 1e-12),
            (0.99, 1.658_482_609_081_207_5, 1e-12),
            (1.0, 1.678_346_990_017, 1e-6),
            (2.0, 3.672_060_748_851, 2e-6),
            (4.0, 7.669_249_442_501, 2e-7),
            (8.0, 15.667_929_544_317, 1e-8),
        ] {
            let b = sersic_b(n);
            assert!((b / exact - 1.0).abs() < tol, "b({n}) = {b}, exact {exact}");
        }
    }

    #[test]
    fn test_sersic_b_positive_and_monotonic() {
        // The 1.0.0 series was negative for 0.04 < n < 0.13, making the
        // profile rise outward.
        let mut prev = 0.0;
        for i in 1..=300 {
            let n = f64::from(i) * 0.01;
            let b = sersic_b(n);
            assert!(b > prev, "b({n}) = {b} not increasing");
            prev = b;
        }
        // Switch-over at n = 1 is continuous to the series' accuracy.
        let jump = sersic_b(1.0) / sersic_b(1.0 - 1e-12) - 1.0;
        assert!(jump.abs() < 1e-6, "jump at n = 1: {jump:e}");
    }

    #[test]
    fn test_ln_gamma_reference() {
        // Γ(1) = Γ(2) = 1, Γ(3) = 2, Γ(1.5) = √π/2
        assert!(ln_gamma_1_to_3(1.0).abs() < 5e-15);
        assert!(ln_gamma_1_to_3(2.0).abs() < 5e-15);
        assert!((ln_gamma_1_to_3(3.0) - std::f64::consts::LN_2).abs() < 5e-15);
        let half_sqrt_pi = (std::f64::consts::PI.sqrt() / 2.0).ln();
        assert!((ln_gamma_1_to_3(1.5) - half_sqrt_pi).abs() < 5e-15);
    }

    #[test]
    fn test_sersic_half_light_at_re() {
        // n = 0.5 is a Gaussian with b = ln 2 exactly: I(0)/I_e = 2.
        let i0 = sersic_profile(0.0, 1.0, 0.5).unwrap();
        assert!((i0 - 2.0).abs() < 2e-3, "I(0)/I_e = {i0}");
    }

    #[test]
    fn test_sersic_negative_radius_rejected() {
        assert!(matches!(
            sersic_profile(-1.0, 1.0, 4.0),
            Err(BrahmandaError::InvalidGalaxy(_))
        ));
    }
}
