//! Cosmic web topology — filaments, voids, sheets, nodes.
//!
//! Classification and statistical characterization of large-scale structure.

use serde::{Deserialize, Serialize};

use crate::error::{
    BrahmandaError, ensure_finite, invalid_structure, require_all_finite, require_finite,
};

/// Classification of cosmic web environments.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[non_exhaustive]
pub enum WebEnvironment {
    /// Dense intersection of filaments; galaxy clusters.
    Node,
    /// Elongated overdensity connecting nodes.
    Filament,
    /// Two-dimensional overdense surface.
    Sheet,
    /// Underdense region between filaments.
    Void,
}

impl core::fmt::Display for WebEnvironment {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Node => f.write_str("Node"),
            Self::Filament => f.write_str("Filament"),
            Self::Sheet => f.write_str("Sheet"),
            Self::Void => f.write_str("Void"),
        }
    }
}

/// Classify environment from eigenvalues of the tidal tensor.
///
/// The tidal (deformation) tensor has 3 eigenvalues (λ₁ ≥ λ₂ ≥ λ₃).
/// Classification by counting eigenvalues above threshold δ_th:
/// - 3 above → Node
/// - 2 above → Filament
/// - 1 above → Sheet
/// - 0 above → Void
///
/// # Arguments
/// * `lambda` — Three eigenvalues of the tidal tensor [λ₁, λ₂, λ₃] (order does not matter).
/// * `threshold` — Classification threshold δ_th (typically 0.0 or density-dependent).
///
/// ```
/// use brahmanda::cosmic_web::{classify_web_environment, WebEnvironment};
///
/// let env = classify_web_environment(&[2.0, 1.0, 0.5], 0.0).unwrap();
/// assert_eq!(env, WebEnvironment::Node);
///
/// let env = classify_web_environment(&[-0.1, -0.5, -0.8], 0.0).unwrap();
/// assert_eq!(env, WebEnvironment::Void);
/// ```
pub fn classify_web_environment(
    lambda: &[f64; 3],
    threshold: f64,
) -> Result<WebEnvironment, BrahmandaError> {
    for &l in lambda {
        require_finite(l, "classify_web_environment")?;
    }
    require_finite(threshold, "classify_web_environment")?;

    let count = lambda.iter().filter(|&&l| l > threshold).count();
    Ok(match count {
        3 => WebEnvironment::Node,
        2 => WebEnvironment::Filament,
        1 => WebEnvironment::Sheet,
        _ => WebEnvironment::Void,
    })
}

/// Void radius from void volume (Mpc).
///
/// Assumes spherical void: R = (3V / 4π)^(1/3).
///
/// ```
/// use brahmanda::cosmic_web::void_radius_mpc;
///
/// let r = void_radius_mpc(1000.0).unwrap();
/// assert!(r > 5.0 && r < 7.0); // ~6.2 Mpc
/// ```
#[inline]
pub fn void_radius_mpc(volume_mpc3: f64) -> Result<f64, BrahmandaError> {
    require_finite(volume_mpc3, "void_radius_mpc")?;
    if volume_mpc3 <= 0.0 {
        return Err(invalid_structure(
            "void_radius_mpc: volume must be positive",
        ));
    }
    ensure_finite(
        (3.0 * volume_mpc3 / (4.0 * std::f64::consts::PI)).cbrt(),
        "void_radius_mpc",
    )
}

/// Density contrast δ = (ρ - ρ̄) / ρ̄.
///
/// δ > 0 for overdense regions (nodes, filaments).
/// δ < 0 for underdense regions (voids).
/// δ = 0 for mean density.
///
/// ```
/// use brahmanda::cosmic_web::density_contrast;
///
/// let delta = density_contrast(2.0, 1.0).unwrap();
/// assert!((delta - 1.0).abs() < 1e-10); // overdense
///
/// let delta = density_contrast(0.5, 1.0).unwrap();
/// assert!((delta - (-0.5)).abs() < 1e-10); // underdense
/// ```
#[inline]
pub fn density_contrast(rho: f64, rho_mean: f64) -> Result<f64, BrahmandaError> {
    require_finite(rho, "density_contrast")?;
    require_finite(rho_mean, "density_contrast")?;
    if rho_mean <= 0.0 {
        return Err(invalid_structure(
            "density_contrast: mean density must be positive",
        ));
    }
    ensure_finite((rho - rho_mean) / rho_mean, "density_contrast")
}

/// Two-point correlation function ξ(r) — power-law approximation.
///
/// ξ(r) = (r₀/r)^γ where r₀ ≈ 5 h⁻¹ Mpc, γ ≈ 1.8 for galaxies.
///
/// Returns the excess probability of finding a galaxy pair at separation r
/// relative to a uniform distribution.
///
/// ```
/// use brahmanda::cosmic_web::two_point_correlation_power_law;
///
/// // At r = r₀, ξ = 1
/// let xi = two_point_correlation_power_law(5.0, 5.0, 1.8).unwrap();
/// assert!((xi - 1.0).abs() < 1e-10);
///
/// // Correlation decreases with distance
/// let xi_far = two_point_correlation_power_law(10.0, 5.0, 1.8).unwrap();
/// assert!(xi_far < xi);
/// ```
#[inline]
pub fn two_point_correlation_power_law(
    r_mpc: f64,
    r0_mpc: f64,
    gamma: f64,
) -> Result<f64, BrahmandaError> {
    require_finite(r_mpc, "two_point_correlation")?;
    require_finite(r0_mpc, "two_point_correlation")?;
    require_finite(gamma, "two_point_correlation")?;
    if r_mpc <= 0.0 || r0_mpc <= 0.0 {
        return Err(invalid_structure(
            "two_point_correlation: distances must be positive",
        ));
    }
    ensure_finite((r0_mpc / r_mpc).powf(gamma), "two_point_correlation")
}

/// HSW void density profile — Hamaus, Sutter & Wandelt (2014).
///
/// Empirical model for the radial density contrast of cosmic voids:
///
/// δ(r) = δ_c × (1 - (r/r_s)^α) / (1 + (r/r_v)^β)
///
/// where r_s is the scale radius and r_v is the void radius.
/// The profile is underdense (δ < 0) in the interior and has a
/// compensating overdense ridge near the void edge.
///
/// # Arguments
/// * `r_mpc` — Distance from void center (Mpc).
/// * `r_v_mpc` — Void effective radius (Mpc).
/// * `delta_c` — Central density contrast (typically -0.8 to -0.4).
/// * `alpha` — Inner slope (typically ~2.0).
/// * `beta` — Outer steepness (typically ~6.0–10.0).
/// * `r_s_mpc` — Scale radius, transition point (typically ~0.9 × r_v).
///
/// ```
/// use brahmanda::cosmic_web::void_density_profile_hsw;
///
/// // Interior of a void: underdense
/// let d_center = void_density_profile_hsw(0.0, 20.0, -0.8, 2.0, 8.0, 18.0).unwrap();
/// assert!(d_center < 0.0);
///
/// // Far outside the void: approaches mean density (δ → 0)
/// let d_far = void_density_profile_hsw(100.0, 20.0, -0.8, 2.0, 8.0, 18.0).unwrap();
/// assert!(d_far.abs() < 0.1);
/// ```
pub fn void_density_profile_hsw(
    r_mpc: f64,
    r_v_mpc: f64,
    delta_c: f64,
    alpha: f64,
    beta: f64,
    r_s_mpc: f64,
) -> Result<f64, BrahmandaError> {
    require_finite(r_mpc, "void_density_profile_hsw")?;
    require_finite(r_v_mpc, "void_density_profile_hsw")?;
    require_finite(delta_c, "void_density_profile_hsw")?;
    require_finite(alpha, "void_density_profile_hsw")?;
    require_finite(beta, "void_density_profile_hsw")?;
    require_finite(r_s_mpc, "void_density_profile_hsw")?;
    if r_mpc < 0.0 {
        return Err(invalid_structure(
            "void_density_profile_hsw: radius must be non-negative",
        ));
    }
    if r_v_mpc <= 0.0 || r_s_mpc <= 0.0 {
        return Err(invalid_structure(
            "void_density_profile_hsw: r_v and r_s must be positive",
        ));
    }
    if alpha <= 0.0 || beta <= 0.0 {
        return Err(invalid_structure(
            "void_density_profile_hsw: alpha and beta must be positive",
        ));
    }

    let x_s = r_mpc / r_s_mpc;
    let x_v = r_mpc / r_v_mpc;
    let delta = delta_c * (1.0 - x_s.powf(alpha)) / (1.0 + x_v.powf(beta));
    ensure_finite(delta, "void_density_profile_hsw")
}

// ============================================================
// Void-in-void excursion set (Sheth & van de Weygaert 2004)
// ============================================================

/// Shell-crossing threshold for void formation (linear theory).
pub const DELTA_V: f64 = -2.717;

/// Lagrangian-to-Eulerian radius ratio of a void at shell crossing,
/// (1 + δ_NL)^(−1/3) with δ_NL = −0.8 (Sheth & van de Weygaert 2004).
pub const VOID_EXPANSION: f64 = 1.7;

/// Void size function — Sheth & van de Weygaert (2004).
///
/// Comoving number density of voids per unit ln r (h³/Mpc³), where r is the
/// Eulerian void radius. In linear theory a void reaches shell crossing at
/// δ_v = −2.717, having expanded by [`VOID_EXPANSION`] = 1.7 from its
/// Lagrangian radius r_L. The two-barrier excursion set (void barrier δ_v,
/// collapse barrier δ_c = 1.686, which removes voids-in-clouds) gives
///
/// dn/d ln r = f_lnσ(σ) / V(r_L) × |d ln σ / d ln r_L|,  r_L = r / 1.7,
/// V(r_L) = 4π r_L³ / 3, σ = σ(r_L, z),
///
/// with the first-crossing distribution in the form of Jennings, Li & Hu
/// (2013, MNRAS 434, 2167), Eqs. 8–9, where D = |δ_v| / (δ_c + |δ_v|) and
/// x = D σ / |δ_v|:
///
/// - x ≤ 0.276: f_lnσ = √(2/π) (|δ_v|/σ) exp(−δ_v²/(2σ²))
/// - x > 0.276: f_lnσ = 2 Σ_{j=1}^{4} exp(−(jπx)²/2) jπ x² sin(jπD)
///
/// SvdW conserves the number of voids, not their volume: the Lagrangian
/// volume fraction ∫ V(r_L) dn is below 1, but the Eulerian one (1.7³ times
/// larger) can exceed it. Jennings, Li & Hu's volume-conserving "Vdn"
/// variant fits simulations better and is on the roadmap.
///
/// # Arguments
/// * `r_mpc` — Eulerian void radius in Mpc/h.
/// * `z` — Redshift.
/// * `cosmo` — Cosmological parameters.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::cosmic_web::void_abundance_svdw;
///
/// let cosmo = Cosmology::planck2018();
/// let n = void_abundance_svdw(10.0, 0.0, &cosmo).unwrap();
/// assert!(n > 1e-6 && n < 1e-3, "void abundance: {n} h³/Mpc³");
///
/// let n_big = void_abundance_svdw(30.0, 0.0, &cosmo).unwrap();
/// assert!(n_big < n);
/// ```
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn void_abundance_svdw(
    r_mpc: f64,
    z: f64,
    cosmo: &crate::cosmology::Cosmology,
) -> Result<f64, BrahmandaError> {
    require_finite(r_mpc, "void_abundance_svdw")?;
    require_finite(z, "void_abundance_svdw")?;
    if r_mpc <= 0.0 {
        return Err(invalid_structure(
            "void_abundance_svdw: radius must be positive",
        ));
    }

    let r_l = r_mpc / VOID_EXPANSION;
    let (sigma, dlns_dlnr) = crate::power_spectrum::sigma_and_log_slope(r_l, z, cosmo)?;

    let volume = 4.0 / 3.0 * std::f64::consts::PI * r_l * r_l * r_l;
    ensure_finite(
        svdw_first_crossing(sigma) / volume * dlns_dlnr.abs(),
        "void_abundance_svdw",
    )
}

/// Two-barrier first-crossing distribution f_lnσ(σ) for voids
/// (Jennings, Li & Hu 2013, Eqs. 8–9).
fn svdw_first_crossing(sigma: f64) -> f64 {
    use std::f64::consts::PI;
    let dv = DELTA_V.abs();
    let d = dv / (crate::halo::DELTA_C + dv);
    let x = d * sigma / dv;
    if x <= 0.276 {
        (2.0 / PI).sqrt() * (dv / sigma) * (-dv * dv / (2.0 * sigma * sigma)).exp()
    } else {
        let mut sum = 0.0;
        for j in 1..=4 {
            let jpi = f64::from(j) * PI;
            sum += (-(jpi * x).powi(2) / 2.0).exp() * jpi * x * x * (jpi * d).sin();
        }
        2.0 * sum
    }
}

// ============================================================
// Filament spine extraction (Hessian-based)
// ============================================================

/// Filament classification from density Hessian eigenvalues.
///
/// Classifies the local geometry based on the eigenvalues of the
/// density Hessian matrix (second derivatives of the density field).
///
/// Filaments are detected where one eigenvalue is much larger than
/// the other two (ridge condition).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
#[non_exhaustive]
pub enum HessianMorphology {
    /// Blob/cluster: all eigenvalues large and negative (local max).
    Blob,
    /// Filament: one eigenvalue ~ 0, two large negative (ridge).
    Filament,
    /// Sheet/wall: two eigenvalues ~ 0, one large negative (plane).
    Wall,
    /// Void: all eigenvalues ~ 0 or positive (local min/saddle).
    Background,
}

impl core::fmt::Display for HessianMorphology {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        match self {
            Self::Blob => f.write_str("Blob"),
            Self::Filament => f.write_str("Filament"),
            Self::Wall => f.write_str("Wall"),
            Self::Background => f.write_str("Background"),
        }
    }
}

/// Classify local morphology from Hessian eigenvalues.
///
/// Uses the ratio of eigenvalues to distinguish filaments from blobs,
/// walls, and background. The eigenvalues are ranked internally by absolute
/// value, |λ₁| ≥ |λ₂| ≥ |λ₃|, so their order does not matter. An eigenvalue
/// is "large" when |λᵢ|/|λ₁| > `ridge_threshold`; only large eigenvalues
/// must be negative (density decreasing away from the structure), while
/// small ones may have either sign:
///
/// - three large, all negative → [`HessianMorphology::Blob`]
/// - two large and negative, one small → [`HessianMorphology::Filament`]
/// - one large and negative, two small → [`HessianMorphology::Wall`]
/// - anything else (a large positive eigenvalue: minimum or saddle, or all
///   eigenvalues zero) → [`HessianMorphology::Background`]
///
/// # Arguments
/// * `eigenvalues` — Three eigenvalues of the density Hessian, in any order.
/// * `ridge_threshold` — Ratio threshold for ridge detection (typical: 0.5).
///
/// ```
/// use brahmanda::cosmic_web::{classify_hessian_morphology, HessianMorphology};
///
/// // Filament: one small eigenvalue, two large negative
/// let m = classify_hessian_morphology(&[-10.0, -8.0, -0.1], 0.5).unwrap();
/// assert_eq!(m, HessianMorphology::Filament);
///
/// // The small eigenvalue's sign does not matter
/// let m = classify_hessian_morphology(&[-10.0, -8.0, 0.1], 0.5).unwrap();
/// assert_eq!(m, HessianMorphology::Filament);
///
/// // Blob: all eigenvalues large and negative
/// let m = classify_hessian_morphology(&[-10.0, -9.0, -8.0], 0.5).unwrap();
/// assert_eq!(m, HessianMorphology::Blob);
/// ```
pub fn classify_hessian_morphology(
    eigenvalues: &[f64; 3],
    ridge_threshold: f64,
) -> Result<HessianMorphology, BrahmandaError> {
    require_all_finite(eigenvalues, "classify_hessian_morphology")?;
    require_finite(ridge_threshold, "classify_hessian_morphology")?;
    if ridge_threshold <= 0.0 || ridge_threshold >= 1.0 {
        return Err(invalid_structure(
            "classify_hessian_morphology: ridge_threshold must be in (0, 1)",
        ));
    }

    // Rank by |λ| descending, keeping signs.
    let mut ev = *eigenvalues;
    ev.sort_by(|a, b| b.abs().total_cmp(&a.abs()));

    let lam_max = ev[0].abs();
    if lam_max < 1e-30 {
        return Ok(HessianMorphology::Background);
    }

    let large = |l: f64| l.abs() / lam_max > ridge_threshold;
    let n_large = 1 + usize::from(large(ev[1])) + usize::from(large(ev[2]));
    // Large eigenvalues are ranked first, so they are ev[..n_large].
    let large_all_negative = ev[..n_large].iter().all(|&l| l < 0.0);

    Ok(match (n_large, large_all_negative) {
        (3, true) => HessianMorphology::Blob,
        (2, true) => HessianMorphology::Filament,
        (1, true) => HessianMorphology::Wall,
        _ => HessianMorphology::Background,
    })
}

/// Filamentarity parameter: F = (λ₂ - λ₃) / (λ₁ - λ₃).
///
/// Measures how filament-like the local geometry is.
/// F → 1 for perfect filaments, F → 0 for sheets or blobs.
///
/// # Arguments
/// * `eigenvalues` — Three Hessian eigenvalues sorted: λ₁ ≤ λ₂ ≤ λ₃ (most negative first).
///
/// ```
/// use brahmanda::cosmic_web::filamentarity;
///
/// // Strong filament: λ₁ ≈ λ₂ << λ₃
/// let f = filamentarity(&[-10.0, -9.0, -0.1]).unwrap();
/// assert!(f > 0.8);
///
/// // Isotropic (blob): λ₁ ≈ λ₂ ≈ λ₃
/// let f = filamentarity(&[-10.0, -10.0, -10.0]).unwrap();
/// assert!(f < 0.01);
/// ```
pub fn filamentarity(eigenvalues: &[f64; 3]) -> Result<f64, BrahmandaError> {
    require_all_finite(eigenvalues, "filamentarity")?;

    // Sort ascending (most negative first)
    let mut ev = *eigenvalues;
    ev.sort_by(|a, b| a.total_cmp(b));

    let denom = ev[0] - ev[2]; // λ₁ - λ₃ (negative for overdensities)
    if denom.abs() < 1e-30 {
        return Ok(0.0); // isotropic
    }
    ensure_finite((ev[1] - ev[2]) / denom, "filamentarity")
}

// ============================================================
// Minkowski functionals
// ============================================================

/// Minkowski functionals for a Gaussian random field excursion set.
///
/// For a 3D Gaussian field with RMS σ₀ and gradient moment σ₁, the four
/// Minkowski functionals per unit volume of the excursion set above
/// threshold ν = δ/σ₀ are (Tomita 1986; Matsubara 2003, Eq. 5)
///
/// V_k = 1/(2π)^((k+1)/2) · ω₃/(ω_{3−k} ω_k) · λ^k · e^(−ν²/2) H_{k−1}(ν),
/// λ = σ₁/(√3 σ₀),
///
/// with ω₀ = 1, ω₁ = 2, ω₂ = π, ω₃ = 4π/3 and Hermite polynomials
/// H₀ = 1, H₁ = ν, H₂ = ν² − 1:
///
/// - V₀ = ½ erfc(ν/√2) — volume fraction
/// - V₁ = λ/(3π) e^(−ν²/2) — surface area / 6
/// - V₂ = (2/3) λ²/(2π)^(3/2) ν e^(−ν²/2) — integrated mean curvature / (3π)
/// - V₃ = λ³/(2π)² (ν² − 1) e^(−ν²/2) — Euler characteristic
///
/// V₃ is minus the genus density of Hamilton, Gott & Weinberg (1986).
///
/// # Arguments
/// * `nu` — Threshold in units of σ₀ (ν = δ/σ₀).
/// * `sigma0` — RMS fluctuation σ₀ = ⟨δ²⟩^(1/2).
/// * `sigma1` — Gradient moment σ₁ = ⟨|∇δ|²⟩^(1/2) = ⟨k²⟩^(1/2) σ₀, in inverse
///   length units; V₁…V₃ carry the corresponding powers of that unit.
///
/// ```
/// use brahmanda::cosmic_web::minkowski_functionals;
///
/// let (v0, v1, v2, v3) = minkowski_functionals(0.0, 1.0, 0.5).unwrap();
/// // At ν=0, half the volume is above threshold
/// assert!((v0 - 0.5).abs() < 1e-15);
/// assert!(v1 > 0.0); // non-zero surface area
/// assert!(v2.abs() < 1e-15 && v3 < 0.0);
/// ```
pub fn minkowski_functionals(
    nu: f64,
    sigma0: f64,
    sigma1: f64,
) -> Result<(f64, f64, f64, f64), BrahmandaError> {
    use std::f64::consts::PI;
    require_finite(nu, "minkowski_functionals")?;
    require_finite(sigma0, "minkowski_functionals")?;
    require_finite(sigma1, "minkowski_functionals")?;
    if sigma0 <= 0.0 || sigma1 <= 0.0 {
        return Err(invalid_structure(
            "minkowski_functionals: sigma0 and sigma1 must be positive",
        ));
    }

    let lambda = sigma1 / (3.0_f64.sqrt() * sigma0);
    let gauss = (-nu * nu / 2.0).exp();
    let two_pi = 2.0 * PI;

    let v0 = 0.5 * erfc(nu / std::f64::consts::SQRT_2);
    let v1 = lambda / (3.0 * PI) * gauss;
    let v2 = 2.0 / 3.0 * lambda * lambda / (two_pi * two_pi.sqrt()) * nu * gauss;
    let v3 = lambda.powi(3) / (two_pi * two_pi) * (nu * nu - 1.0) * gauss;

    Ok((
        ensure_finite(v0, "minkowski_functionals:V0")?,
        ensure_finite(v1, "minkowski_functionals:V1")?,
        ensure_finite(v2, "minkowski_functionals:V2")?,
        ensure_finite(v3, "minkowski_functionals:V3")?,
    ))
}

/// Complementary error function erfc(x) = 1 − erf(x).
///
/// Chebyshev expansion of Press et al. (Numerical Recipes, 3rd ed., §6.2.2)
/// for x ≥ 0, reflected through erfc(−x) = 2 − erfc(x). Relative error
/// < 2×10⁻¹³ over x ∈ [−6, 26] (< 10⁻¹⁵ for |x| ≤ 6), unlike the
/// absolute-error A&S 7.1.26 form used before 1.0.1, which was 10⁻³ off in the
/// far tail.
fn erfc(x: f64) -> f64 {
    if x < 0.0 {
        return 2.0 - erfc(-x);
    }
    const COF: [f64; 28] = [
        -1.302_653_719_781_709_4,
        6.419_697_923_564_902e-1,
        1.947_647_320_418_583_6e-2,
        -9.561_514_786_808_63e-3,
        -9.465_953_444_820_36e-4,
        3.668_394_978_527_61e-4,
        4.252_332_480_690_7e-5,
        -2.027_857_811_253_4e-5,
        -1.624_290_004_647e-6,
        1.303_655_835_580e-6,
        1.562_644_172_2e-8,
        -8.523_809_591_5e-8,
        6.529_054_439e-9,
        5.059_343_495e-9,
        -9.913_641_56e-10,
        -2.273_651_22e-10,
        9.646_791_1e-11,
        2.394_038e-12,
        -6.886_027e-12,
        8.944_87e-13,
        3.130_92e-13,
        -1.127_08e-13,
        3.81e-16,
        7.106e-15,
        -1.523e-15,
        -9.4e-17,
        1.21e-16,
        -2.8e-17,
    ];
    let t = 2.0 / (2.0 + x);
    let ty = 4.0 * t - 2.0;
    let (mut d, mut dd) = (0.0_f64, 0.0_f64);
    for &c in COF[1..].iter().rev() {
        let tmp = d;
        d = ty * d - dd + c;
        dd = tmp;
    }
    t * (-x * x + 0.5 * (COF[0] + ty * d) - dd).exp()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_classify_node() {
        let env = classify_web_environment(&[1.0, 0.5, 0.3], 0.0).unwrap();
        assert_eq!(env, WebEnvironment::Node);
    }

    #[test]
    fn test_classify_filament() {
        let env = classify_web_environment(&[1.0, 0.5, -0.3], 0.0).unwrap();
        assert_eq!(env, WebEnvironment::Filament);
    }

    #[test]
    fn test_classify_sheet() {
        let env = classify_web_environment(&[1.0, -0.5, -0.3], 0.0).unwrap();
        assert_eq!(env, WebEnvironment::Sheet);
    }

    #[test]
    fn test_classify_void() {
        let env = classify_web_environment(&[-0.1, -0.5, -0.8], 0.0).unwrap();
        assert_eq!(env, WebEnvironment::Void);
    }

    #[test]
    fn test_density_contrast_overdense() {
        let delta = density_contrast(2.0, 1.0).unwrap();
        assert!((delta - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_density_contrast_void() {
        let delta = density_contrast(0.5, 1.0).unwrap();
        assert!((delta - (-0.5)).abs() < 1e-10);
    }

    #[test]
    fn test_correlation_decreases_with_distance() {
        let xi1 = two_point_correlation_power_law(5.0, 5.0, 1.8).unwrap();
        let xi2 = two_point_correlation_power_law(10.0, 5.0, 1.8).unwrap();
        assert!(xi1 > xi2);
    }

    #[test]
    fn test_correlation_at_r0() {
        // At r = r₀: ξ = 1
        let xi = two_point_correlation_power_law(5.0, 5.0, 1.8).unwrap();
        assert!((xi - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_void_radius() {
        // 1000 Mpc³ → R ≈ 6.2 Mpc
        let r = void_radius_mpc(1000.0).unwrap();
        assert!(r > 5.0 && r < 7.0);
    }

    #[test]
    fn test_hsw_center_underdense() {
        let d = void_density_profile_hsw(0.0, 20.0, -0.8, 2.0, 8.0, 18.0).unwrap();
        assert!((d - (-0.8)).abs() < 1e-10, "center should be δ_c: {d}");
    }

    #[test]
    fn test_hsw_far_field_approaches_zero() {
        let d = void_density_profile_hsw(200.0, 20.0, -0.8, 2.0, 8.0, 18.0).unwrap();
        assert!(d.abs() < 0.01, "far field should be near 0: {d}");
    }

    #[test]
    fn test_hsw_compensation_ridge() {
        // Near the void edge (r ~ r_s), the profile should cross zero
        // and become slightly positive (compensating overdensity)
        let d_inner = void_density_profile_hsw(10.0, 20.0, -0.8, 2.0, 8.0, 18.0).unwrap();
        let d_edge = void_density_profile_hsw(20.0, 20.0, -0.8, 2.0, 8.0, 18.0).unwrap();
        assert!(d_inner < d_edge, "density should increase toward edge");
    }

    #[test]
    fn test_hsw_invalid_inputs() {
        assert!(void_density_profile_hsw(-1.0, 20.0, -0.8, 2.0, 8.0, 18.0).is_err());
        assert!(void_density_profile_hsw(5.0, 0.0, -0.8, 2.0, 8.0, 18.0).is_err());
        assert!(void_density_profile_hsw(5.0, 20.0, -0.8, 0.0, 8.0, 18.0).is_err());
        assert!(void_density_profile_hsw(f64::NAN, 20.0, -0.8, 2.0, 8.0, 18.0).is_err());
    }

    // -- void excursion set --

    #[test]
    fn test_void_abundance_positive() {
        let cosmo = crate::Cosmology::planck2018();
        let n = void_abundance_svdw(10.0, 0.0, &cosmo).unwrap();
        assert!(n > 0.0, "void abundance should be positive: {n}");
    }

    #[test]
    fn test_void_abundance_decreases_with_size() {
        let cosmo = crate::Cosmology::planck2018();
        let n1 = void_abundance_svdw(5.0, 0.0, &cosmo).unwrap();
        let n2 = void_abundance_svdw(15.0, 0.0, &cosmo).unwrap();
        let n3 = void_abundance_svdw(30.0, 0.0, &cosmo).unwrap();
        assert!(n1 > n2 && n2 > n3, "larger voids should be rarer");
    }

    #[test]
    fn test_void_abundance_invalid() {
        let cosmo = crate::Cosmology::planck2018();
        assert!(void_abundance_svdw(0.0, 0.0, &cosmo).is_err());
        assert!(void_abundance_svdw(-1.0, 0.0, &cosmo).is_err());
        assert!(void_abundance_svdw(f64::NAN, 0.0, &cosmo).is_err());
    }

    // -- hessian morphology --

    #[test]
    fn test_hessian_blob() {
        let m = classify_hessian_morphology(&[-10.0, -9.0, -8.0], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Blob);
    }

    #[test]
    fn test_hessian_filament() {
        let m = classify_hessian_morphology(&[-10.0, -8.0, -0.1], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Filament);
    }

    #[test]
    fn test_hessian_wall() {
        let m = classify_hessian_morphology(&[-10.0, -0.1, -0.1], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Wall);
    }

    #[test]
    fn test_hessian_background() {
        let m = classify_hessian_morphology(&[1.0, 0.5, 0.1], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Background);
    }

    #[test]
    fn test_hessian_invalid() {
        assert!(classify_hessian_morphology(&[f64::NAN, 0.0, 0.0], 0.5).is_err());
        assert!(classify_hessian_morphology(&[1.0, 0.0, 0.0], 0.0).is_err());
        assert!(classify_hessian_morphology(&[1.0, 0.0, 0.0], 1.0).is_err());
    }

    #[test]
    fn test_filamentarity_strong() {
        let f = filamentarity(&[-10.0, -9.0, -0.1]).unwrap();
        assert!(f > 0.8, "strong filament: {f}");
    }

    #[test]
    fn test_filamentarity_isotropic() {
        let f = filamentarity(&[-5.0, -5.0, -5.0]).unwrap();
        assert!(f.abs() < 0.01, "isotropic: {f}");
    }

    #[test]
    fn test_filamentarity_sheet() {
        // Sheet: λ₁ << λ₂ ≈ λ₃
        let f = filamentarity(&[-10.0, -0.1, -0.1]).unwrap();
        assert!(f < 0.02, "sheet should have low filamentarity: {f}");
    }

    // -- minkowski functionals --

    #[test]
    fn test_minkowski_v0_at_zero() {
        let (v0, _, _, _) = minkowski_functionals(0.0, 1.0, 0.5).unwrap();
        assert!((v0 - 0.5).abs() < 0.01, "V₀(ν=0) ≈ 0.5: {v0}");
    }

    #[test]
    fn test_minkowski_v0_monotonic() {
        let (v0_neg, _, _, _) = minkowski_functionals(-1.0, 1.0, 0.5).unwrap();
        let (v0_zero, _, _, _) = minkowski_functionals(0.0, 1.0, 0.5).unwrap();
        let (v0_pos, _, _, _) = minkowski_functionals(1.0, 1.0, 0.5).unwrap();
        assert!(
            v0_neg > v0_zero && v0_zero > v0_pos,
            "V₀ should decrease with ν"
        );
    }

    #[test]
    fn test_minkowski_v3_genus() {
        // V₃ ∝ (ν²-1), so V₃(ν=0) < 0, V₃(ν=±√2) ≈ 0
        let (_, _, _, v3_0) = minkowski_functionals(0.0, 1.0, 0.5).unwrap();
        assert!(v3_0 < 0.0, "V₃(ν=0) should be negative: {v3_0}");

        let (_, _, _, v3_high) = minkowski_functionals(2.0, 1.0, 0.5).unwrap();
        assert!(v3_high > 0.0, "V₃(ν=2) should be positive: {v3_high}");
    }

    #[test]
    fn test_minkowski_invalid() {
        assert!(minkowski_functionals(0.0, 0.0, 0.5).is_err());
        assert!(minkowski_functionals(0.0, 1.0, -1.0).is_err());
        assert!(minkowski_functionals(f64::NAN, 1.0, 0.5).is_err());
    }

    // -- 1.0.1 regression / reference tests --

    #[test]
    fn test_void_abundance_reference() {
        // Independent stdlib-Python evaluation of the same SvdW/Jennings form.
        let cosmo = crate::Cosmology::planck2018();
        for (r, want) in [
            (5.0, 1.314_277_27e-3),
            (10.0, 3.795_557_42e-5),
            (20.0, 2.143_123_14e-8),
            (30.0, 9.645_642_89e-13),
        ] {
            let n = void_abundance_svdw(r, 0.0, &cosmo).unwrap();
            assert!(
                (n / want - 1.0).abs() < 1e-5,
                "dn/dlnr({r}) = {n:e}, want {want:e}"
            );
        }
    }

    #[test]
    fn test_svdw_first_crossing_branches_agree() {
        // Jennings et al. switch forms at x = 0.276 because they agree there.
        let dv = DELTA_V.abs();
        let d = dv / (crate::halo::DELTA_C + dv);
        let sigma_switch = 0.276 * dv / d;
        let below = svdw_first_crossing(sigma_switch * (1.0 - 1e-9));
        let above = svdw_first_crossing(sigma_switch * (1.0 + 1e-9));
        assert!((below / above - 1.0).abs() < 2e-3, "{below} vs {above}");
    }

    #[test]
    fn test_hessian_small_eigenvalue_sign_ignored() {
        // 1.0.0 returned Background whenever any eigenvalue was positive.
        let f = classify_hessian_morphology(&[-10.0, -8.0, 0.1], 0.5).unwrap();
        assert_eq!(f, HessianMorphology::Filament);
        let w = classify_hessian_morphology(&[-10.0, 0.1, -0.2], 0.5).unwrap();
        assert_eq!(w, HessianMorphology::Wall);
        let w = classify_hessian_morphology(&[0.3, -10.0, 0.2], 0.5).unwrap();
        assert_eq!(w, HessianMorphology::Wall);
    }

    #[test]
    fn test_hessian_large_positive_is_background() {
        // Saddle: a large positive eigenvalue disqualifies every structure.
        let m = classify_hessian_morphology(&[-10.0, 8.0, -0.1], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Background);
        let m = classify_hessian_morphology(&[-10.0, -9.0, 8.0], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Background);
        let m = classify_hessian_morphology(&[0.0, 0.0, 0.0], 0.5).unwrap();
        assert_eq!(m, HessianMorphology::Background);
    }

    #[test]
    fn test_hessian_order_independent() {
        let perms = [[-10.0, -8.0, 0.1], [0.1, -10.0, -8.0], [-8.0, 0.1, -10.0]];
        for p in perms {
            assert_eq!(
                classify_hessian_morphology(&p, 0.5).unwrap(),
                HessianMorphology::Filament
            );
        }
    }

    #[test]
    fn test_minkowski_reference() {
        // Matsubara (2003) normalization; 1.0.0 had V₁ 13% low, V₂ 50% high,
        // V₃ 3.5× too large.
        let (v0, v1, v2, v3) = minkowski_functionals(1.0, 1.0, 0.5).unwrap();
        assert!((v0 - 0.158_655_253_931_457_07).abs() < 1e-15);
        assert!((v1 / 0.018_577_659_925_489_837 - 1.0).abs() < 1e-14);
        assert!((v2 / 0.002_139_490_938_374_942 - 1.0).abs() < 1e-14);
        assert!(v3.abs() < 1e-18);
        let (_, v1, _, v3) = minkowski_functionals(0.0, 1.0, 0.5).unwrap();
        assert!((v1 / 0.030_629_383_078_988_45 - 1.0).abs() < 1e-14);
        assert!((v3 / -0.000_609_352_215_109_533_9 - 1.0).abs() < 1e-14);
    }

    #[test]
    fn test_minkowski_genus_matches_hgw86() {
        // V₃ = −g with g = (1/4π²) (⟨k²⟩/3)^{3/2} (1 − ν²) e^{−ν²/2}
        let (s0, s1) = (2.0, 0.7);
        for nu in [-2.0, -0.5, 0.0, 1.5, 3.0] {
            let (_, _, _, v3) = minkowski_functionals(nu, s0, s1).unwrap();
            let k2 = (s1 / s0) * (s1 / s0);
            let g = (k2 / 3.0).powf(1.5) / (4.0 * std::f64::consts::PI.powi(2))
                * (1.0 - nu * nu)
                * (-nu * nu / 2.0).exp();
            assert!((v3 + g).abs() < 1e-15, "ν={nu}: V₃={v3}, −g={}", -g);
        }
    }

    #[test]
    fn test_erfc_reference() {
        // Values from Python's math.erfc (correctly rounded libm).
        for (x, want) in [
            (0.0, 1.0),
            (std::f64::consts::FRAC_1_SQRT_2, 0.317_310_507_862_914_15),
            (5.0, 1.537_459_794_428_035e-12),
            (-1.0, 1.842_700_792_949_715),
            (10.0, 2.088_487_583_762_545e-45),
        ] {
            let got = erfc(x);
            assert!(
                (got / want - 1.0).abs() < 1e-14,
                "erfc({x}) = {got:e}, want {want:e}"
            );
        }
    }
}
