//! Cosmological parameter struct and presets.
//!
//! The [`Cosmology`] struct encapsulates all cosmological parameters needed
//! by brahmanda's functions. Use presets like [`Cosmology::planck2018()`] or
//! construct a custom cosmology with [`Cosmology::new()`].

use std::f64::consts::PI;
use std::sync::OnceLock;

use serde::{Deserialize, Serialize};

use crate::constants::{G, MPC_KM};
use crate::error::{BrahmandaError, invalid_structure};

/// A complete set of cosmological parameters.
///
/// Contains both primary parameters (set by the user or a preset) and
/// derived quantities computed at construction time.
///
/// # Presets
///
/// ```
/// use brahmanda::cosmology::Cosmology;
///
/// let cosmo = Cosmology::planck2018();
/// assert!((cosmo.h - 0.674).abs() < 1e-10);
/// assert!((cosmo.omega_m - 0.315).abs() < 1e-10);
/// ```
///
/// # Custom cosmology
///
/// ```
/// use brahmanda::cosmology::Cosmology;
///
/// let cosmo = Cosmology::new(
///     0.7, 0.3, 0.045, 0.0, 9e-5, 0.96, 0.8, -1.0, 0.0, 2.725,
/// ).unwrap();
/// assert!(cosmo.omega_lambda > 0.69);
/// ```
///
/// # Field mutation
///
/// The fields are public for reading. The derived quantities (`h0_si`,
/// `rho_crit`, `omega_lambda`) and the cached A_s are computed by
/// [`Cosmology::new`]; assigning to a primary field afterwards does not update
/// them. To vary a parameter, build a new value with [`Cosmology::new`].
///
/// # Serialization
///
/// Serialization writes the primary and derived fields. Deserialization reads
/// only the primary parameters and passes them through [`Cosmology::new`], so
/// invalid parameters are rejected and the derived fields are always
/// recomputed.
#[derive(Serialize, Deserialize)]
#[serde(try_from = "CosmologyParams")]
pub struct Cosmology {
    /// Dimensionless Hubble parameter h = H_0 / (100 km/s/Mpc).
    pub h: f64,
    /// Total matter density parameter (CDM + baryons).
    pub omega_m: f64,
    /// Baryon density parameter.
    pub omega_b: f64,
    /// Curvature density parameter.
    pub omega_k: f64,
    /// Radiation density parameter.
    pub omega_r: f64,
    /// Scalar spectral index.
    pub n_s: f64,
    /// RMS mass fluctuations in 8 Mpc/h spheres.
    pub sigma_8: f64,
    /// Dark energy equation of state at z=0.
    pub w0: f64,
    /// Dark energy equation of state evolution parameter.
    pub wa: f64,
    /// CMB temperature today (K).
    pub t_cmb: f64,

    // -- derived --
    /// Hubble constant in SI (s^-1).
    pub h0_si: f64,
    /// Critical density today (kg/m^3).
    pub rho_crit: f64,
    /// Dark energy density parameter (derived from flatness).
    pub omega_lambda: f64,

    // -- cached --
    /// Power spectrum amplitude A_s, lazy-computed to match sigma_8.
    #[serde(skip)]
    a_s_cache: OnceLock<f64>,
}

impl core::fmt::Debug for Cosmology {
    fn fmt(&self, f: &mut core::fmt::Formatter<'_>) -> core::fmt::Result {
        f.debug_struct("Cosmology")
            .field("h", &self.h)
            .field("omega_m", &self.omega_m)
            .field("omega_b", &self.omega_b)
            .field("omega_k", &self.omega_k)
            .field("omega_r", &self.omega_r)
            .field("n_s", &self.n_s)
            .field("sigma_8", &self.sigma_8)
            .field("w0", &self.w0)
            .field("wa", &self.wa)
            .field("t_cmb", &self.t_cmb)
            .field("h0_si", &self.h0_si)
            .field("rho_crit", &self.rho_crit)
            .field("omega_lambda", &self.omega_lambda)
            .finish()
    }
}

impl Clone for Cosmology {
    fn clone(&self) -> Self {
        Self {
            h: self.h,
            omega_m: self.omega_m,
            omega_b: self.omega_b,
            omega_k: self.omega_k,
            omega_r: self.omega_r,
            n_s: self.n_s,
            sigma_8: self.sigma_8,
            w0: self.w0,
            wa: self.wa,
            t_cmb: self.t_cmb,
            h0_si: self.h0_si,
            rho_crit: self.rho_crit,
            omega_lambda: self.omega_lambda,
            a_s_cache: OnceLock::new(),
        }
    }
}

impl PartialEq for Cosmology {
    fn eq(&self, other: &Self) -> bool {
        self.h == other.h
            && self.omega_m == other.omega_m
            && self.omega_b == other.omega_b
            && self.omega_k == other.omega_k
            && self.omega_r == other.omega_r
            && self.n_s == other.n_s
            && self.sigma_8 == other.sigma_8
            && self.w0 == other.w0
            && self.wa == other.wa
            && self.t_cmb == other.t_cmb
    }
}

/// Window (filter) functions for smoothing the density field.
///
/// Used in the computation of σ(R) to select the smoothing kernel.
///
/// ```
/// use brahmanda::cosmology::FilterFunction;
///
/// let w = FilterFunction::TopHat.window(0.0);
/// assert!((w - 1.0).abs() < 1e-10);
/// ```
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize, Deserialize)]
pub enum FilterFunction {
    /// Real-space top-hat: W(x) = 3(sin x - x cos x) / x^3.
    TopHat,
    /// Gaussian: W(x) = exp(-x^2/2).
    Gaussian,
    /// Sharp k-space filter: W(x) = 1 if x < 1, else 0.
    SharpK,
}

impl FilterFunction {
    /// Evaluate the window function at x = kR.
    ///
    /// ```
    /// use brahmanda::cosmology::FilterFunction;
    ///
    /// // Top-hat at x=0 → 1
    /// assert!((FilterFunction::TopHat.window(0.0) - 1.0).abs() < 1e-10);
    ///
    /// // Gaussian at x=0 → 1
    /// assert!((FilterFunction::Gaussian.window(0.0) - 1.0).abs() < 1e-10);
    /// ```
    #[inline]
    #[must_use]
    pub fn window(self, x: f64) -> f64 {
        match self {
            Self::TopHat => {
                // The closed form loses ~ε/x² to cancellation for small x
                // (relative error 3e-4 at x = 1e-6, 4e-12 at x = 0.01). The
                // Taylor series to x⁸ is exact to < 1e-18 for |x| < 0.1.
                if x.abs() < 0.1 {
                    let x2 = x * x;
                    1.0 + x2
                        * (-1.0 / 10.0
                            + x2 * (1.0 / 280.0 + x2 * (-1.0 / 15_120.0 + x2 / 1_330_560.0)))
                } else {
                    let (sin, cos) = x.sin_cos();
                    3.0 * (sin - x * cos) / (x * x * x)
                }
            }
            Self::Gaussian => (-x * x / 2.0).exp(),
            Self::SharpK => {
                if x < 1.0 {
                    1.0
                } else {
                    0.0
                }
            }
        }
    }
}

impl Cosmology {
    /// Create a new cosmology with the given parameters.
    ///
    /// # Arguments
    /// * `h` — Dimensionless Hubble parameter (must be > 0).
    /// * `omega_m` — Matter density parameter (must be >= 0).
    /// * `omega_b` — Baryon density parameter (must be >= 0 and <= omega_m).
    /// * `omega_k` — Curvature density parameter.
    /// * `omega_r` — Radiation density parameter (must be >= 0).
    /// * `n_s` — Scalar spectral index.
    /// * `sigma_8` — RMS fluctuations at 8 Mpc/h (must be > 0).
    /// * `w0` — Dark energy EoS at z=0.
    /// * `wa` — Dark energy EoS evolution.
    /// * `t_cmb` — CMB temperature (K, must be > 0).
    ///
    /// ```
    /// use brahmanda::cosmology::Cosmology;
    ///
    /// let c = Cosmology::new(0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -1.0, 0.0, 2.725);
    /// assert!(c.is_ok());
    /// ```
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        h: f64,
        omega_m: f64,
        omega_b: f64,
        omega_k: f64,
        omega_r: f64,
        n_s: f64,
        sigma_8: f64,
        w0: f64,
        wa: f64,
        t_cmb: f64,
    ) -> Result<Self, BrahmandaError> {
        if !(h.is_finite() && h > 0.0) {
            return Err(invalid_structure(
                "Cosmology: h must be positive and finite",
            ));
        }
        if !(omega_m.is_finite() && omega_m >= 0.0) {
            return Err(invalid_structure(
                "Cosmology: omega_m must be non-negative and finite",
            ));
        }
        if !(omega_b.is_finite() && (0.0..=omega_m).contains(&omega_b)) {
            return Err(invalid_structure(
                "Cosmology: omega_b must be in [0, omega_m]",
            ));
        }
        if !omega_k.is_finite() {
            return Err(invalid_structure("Cosmology: omega_k must be finite"));
        }
        if !(omega_r.is_finite() && omega_r >= 0.0) {
            return Err(invalid_structure(
                "Cosmology: omega_r must be non-negative and finite",
            ));
        }
        if !n_s.is_finite() {
            return Err(invalid_structure("Cosmology: n_s must be finite"));
        }
        if !(sigma_8.is_finite() && sigma_8 > 0.0) {
            return Err(invalid_structure(
                "Cosmology: sigma_8 must be positive and finite",
            ));
        }
        if !(w0.is_finite() && wa.is_finite()) {
            return Err(invalid_structure("Cosmology: w0 and wa must be finite"));
        }
        if !(t_cmb.is_finite() && t_cmb > 0.0) {
            return Err(invalid_structure(
                "Cosmology: t_cmb must be positive and finite",
            ));
        }

        Ok(Self::from_valid_params(
            h, omega_m, omega_b, omega_k, omega_r, n_s, sigma_8, w0, wa, t_cmb,
        ))
    }

    /// Build from parameters already known to satisfy [`Cosmology::new`]'s
    /// checks (the presets), computing the derived quantities.
    #[allow(clippy::too_many_arguments)]
    fn from_valid_params(
        h: f64,
        omega_m: f64,
        omega_b: f64,
        omega_k: f64,
        omega_r: f64,
        n_s: f64,
        sigma_8: f64,
        w0: f64,
        wa: f64,
        t_cmb: f64,
    ) -> Self {
        let h0_si = h * 100.0 / MPC_KM;
        let rho_crit = 3.0 * h0_si * h0_si / (8.0 * PI * G);
        let omega_lambda = 1.0 - omega_m - omega_k - omega_r;

        Self {
            h,
            omega_m,
            omega_b,
            omega_k,
            omega_r,
            n_s,
            sigma_8,
            w0,
            wa,
            t_cmb,
            h0_si,
            rho_crit,
            omega_lambda,
            a_s_cache: OnceLock::new(),
        }
    }

    /// Planck 2018 TT,TE,EE+lowE+lensing best-fit cosmology.
    ///
    /// ```
    /// use brahmanda::cosmology::Cosmology;
    ///
    /// let c = Cosmology::planck2018();
    /// assert!((c.sigma_8 - 0.811).abs() < 1e-10);
    /// ```
    #[must_use]
    pub fn planck2018() -> Self {
        Self::from_valid_params(
            0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -1.0, 0.0, 2.725,
        )
    }

    /// WMAP 9-year best-fit cosmology.
    ///
    /// ```
    /// use brahmanda::cosmology::Cosmology;
    ///
    /// let c = Cosmology::wmap9();
    /// assert!((c.h - 0.693).abs() < 1e-10);
    /// ```
    #[must_use]
    pub fn wmap9() -> Self {
        Self::from_valid_params(
            0.693, 0.286, 0.047, 0.0, 8.5e-5, 0.965, 0.82, -1.0, 0.0, 2.725,
        )
    }

    /// Power spectrum amplitude A_s, normalized so that σ(8 Mpc/h) = σ_8.
    ///
    /// A_s multiplies k^n_s T²(k), with k in h/Mpc and P(k) in (Mpc/h)³.
    /// Lazily computed and cached. The first call performs a numerical
    /// integration; subsequent calls return the cached value.
    ///
    /// Returns NaN when the normalization integral cannot be formed (for
    /// example Ω_m = 0, where the transfer function is undefined). Every
    /// function that uses A_s then returns an error instead of a value.
    ///
    /// ```
    /// use brahmanda::cosmology::Cosmology;
    ///
    /// let c = Cosmology::planck2018();
    /// let a_s = c.power_spectrum_amplitude();
    /// assert!(a_s > 0.0);
    /// ```
    ///
    /// Not `#[must_use]`: calling it only to warm the cache is a valid use.
    pub fn power_spectrum_amplitude(&self) -> f64 {
        *self.a_s_cache.get_or_init(|| {
            match crate::power_spectrum::sigma2_unnormalized(8.0, self, FilterFunction::TopHat) {
                Ok(raw) if raw > 0.0 && raw.is_finite() => self.sigma_8 * self.sigma_8 / raw,
                Ok(raw) => {
                    tracing::error!(raw, "sigma_8 normalization integral is not positive");
                    f64::NAN
                }
                Err(e) => {
                    tracing::error!(error = %e, "sigma_8 normalization integral failed");
                    f64::NAN
                }
            }
        })
    }
}

/// Primary parameters, the deserialization form of [`Cosmology`].
///
/// Unknown fields (such as the derived `h0_si`, `rho_crit` and
/// `omega_lambda` written by serialization) are ignored.
#[derive(Deserialize)]
struct CosmologyParams {
    h: f64,
    omega_m: f64,
    omega_b: f64,
    omega_k: f64,
    omega_r: f64,
    n_s: f64,
    sigma_8: f64,
    w0: f64,
    wa: f64,
    t_cmb: f64,
}

impl TryFrom<CosmologyParams> for Cosmology {
    type Error = BrahmandaError;

    fn try_from(p: CosmologyParams) -> Result<Self, Self::Error> {
        Self::new(
            p.h, p.omega_m, p.omega_b, p.omega_k, p.omega_r, p.n_s, p.sigma_8, p.w0, p.wa, p.t_cmb,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_planck2018_preset() {
        let c = Cosmology::planck2018();
        assert!((c.h - 0.674).abs() < 1e-10);
        assert!((c.omega_m - 0.315).abs() < 1e-10);
        assert!((c.omega_b - 0.049).abs() < 1e-10);
        assert!((c.omega_lambda - 0.6849086).abs() < 1e-4);
        assert!(c.h0_si > 0.0);
        assert!(c.rho_crit > 0.0);
    }

    #[test]
    fn test_wmap9_preset() {
        let c = Cosmology::wmap9();
        assert!((c.h - 0.693).abs() < 1e-10);
        assert!((c.omega_m - 0.286).abs() < 1e-10);
    }

    #[test]
    fn test_invalid_h() {
        assert!(Cosmology::new(0.0, 0.3, 0.04, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).is_err());
        assert!(Cosmology::new(-1.0, 0.3, 0.04, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).is_err());
        assert!(Cosmology::new(f64::NAN, 0.3, 0.04, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).is_err());
    }

    #[test]
    fn test_invalid_omega_b() {
        // omega_b > omega_m
        assert!(Cosmology::new(0.7, 0.3, 0.5, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).is_err());
    }

    #[test]
    fn test_invalid_sigma_8() {
        assert!(Cosmology::new(0.7, 0.3, 0.04, 0.0, 0.0, 0.96, 0.0, -1.0, 0.0, 2.7).is_err());
        assert!(Cosmology::new(0.7, 0.3, 0.04, 0.0, 0.0, 0.96, -1.0, -1.0, 0.0, 2.7).is_err());
    }

    #[test]
    fn test_power_spectrum_amplitude_positive() {
        let c = Cosmology::planck2018();
        let a_s = c.power_spectrum_amplitude();
        assert!(a_s > 0.0, "A_s = {a_s}");
    }

    #[test]
    fn test_filter_tophat_at_zero() {
        assert!((FilterFunction::TopHat.window(0.0) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_filter_gaussian_at_zero() {
        assert!((FilterFunction::Gaussian.window(0.0) - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_filter_sharpk() {
        assert!((FilterFunction::SharpK.window(0.5) - 1.0).abs() < 1e-10);
        assert!((FilterFunction::SharpK.window(1.5)).abs() < 1e-10);
    }

    #[test]
    fn test_clone_fresh_cache() {
        let c = Cosmology::planck2018();
        let _ = c.power_spectrum_amplitude(); // populate cache
        let c2 = c.clone();
        // The clone's cache is fresh (empty), but calling it should give the same value
        let a1 = c.power_spectrum_amplitude();
        let a2 = c2.power_spectrum_amplitude();
        assert!((a1 - a2).abs() / a1 < 1e-6);
    }

    #[test]
    fn test_presets_pass_validation() {
        for c in [Cosmology::planck2018(), Cosmology::wmap9()] {
            let v = Cosmology::new(
                c.h, c.omega_m, c.omega_b, c.omega_k, c.omega_r, c.n_s, c.sigma_8, c.w0, c.wa,
                c.t_cmb,
            )
            .unwrap();
            assert_eq!(c, v);
            assert_eq!(c.h0_si, v.h0_si);
            assert_eq!(c.rho_crit, v.rho_crit);
            assert_eq!(c.omega_lambda, v.omega_lambda);
        }
    }

    #[test]
    fn test_invalid_secondary_params() {
        let ok =
            |ok_, or_, ns, w0, wa| Cosmology::new(0.7, 0.3, 0.04, ok_, or_, ns, 0.8, w0, wa, 2.7);
        assert!(ok(0.0, 0.0, 0.96, -1.0, 0.0).is_ok());
        assert!(ok(f64::NAN, 0.0, 0.96, -1.0, 0.0).is_err());
        assert!(ok(0.0, -1e-5, 0.96, -1.0, 0.0).is_err());
        assert!(ok(0.0, f64::INFINITY, 0.96, -1.0, 0.0).is_err());
        assert!(ok(0.0, 0.0, f64::NAN, -1.0, 0.0).is_err());
        assert!(ok(0.0, 0.0, 0.96, f64::NAN, 0.0).is_err());
        assert!(ok(0.0, 0.0, 0.96, -1.0, f64::INFINITY).is_err());
    }

    #[test]
    fn test_amplitude_nan_without_matter() {
        // Ω_m = 0 is a valid background (de Sitter) but has no transfer function.
        let c = Cosmology::new(0.7, 0.0, 0.0, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).unwrap();
        assert!(c.power_spectrum_amplitude().is_nan());
    }

    #[test]
    fn test_filter_tophat_series_continuity() {
        // Series branch and closed form must agree at the switch-over point.
        let below = FilterFunction::TopHat.window(0.1 - 1e-12);
        let above = FilterFunction::TopHat.window(0.1 + 1e-12);
        assert!((below - above).abs() < 1e-13, "{below} vs {above}");
        // Exact value at small x: 1 - x²/10 + x⁴/280 (closed form is inaccurate here)
        let x: f64 = 1e-5;
        let w = FilterFunction::TopHat.window(x);
        assert!((w - (1.0 - x * x / 10.0)).abs() < 1e-18);
    }

    #[test]
    fn test_deserialize_validates() {
        // h < 0 used to deserialize into an unusable Cosmology.
        let bad = r#"{"h":-0.7,"omega_m":0.3,"omega_b":0.04,"omega_k":0.0,"omega_r":0.0,
            "n_s":0.96,"sigma_8":0.8,"w0":-1.0,"wa":0.0,"t_cmb":2.7}"#;
        assert!(serde_json::from_str::<Cosmology>(bad).is_err());
    }

    #[test]
    fn test_deserialize_recomputes_derived() {
        // Inconsistent derived fields in the input are ignored.
        let json = r#"{"h":0.674,"omega_m":0.315,"omega_b":0.049,"omega_k":0.0,
            "omega_r":9.14e-5,"n_s":0.965,"sigma_8":0.811,"w0":-1.0,"wa":0.0,"t_cmb":2.725,
            "h0_si":1.0,"rho_crit":1.0,"omega_lambda":5.0}"#;
        let c: Cosmology = serde_json::from_str(json).unwrap();
        let p = Cosmology::planck2018();
        assert_eq!(c.h0_si, p.h0_si);
        assert_eq!(c.rho_crit, p.rho_crit);
        assert_eq!(c.omega_lambda, p.omega_lambda);
    }

    #[test]
    fn test_serde_roundtrip() {
        let c = Cosmology::planck2018();
        let json = serde_json::to_string(&c).unwrap();
        let back: Cosmology = serde_json::from_str(&json).unwrap();
        assert_eq!(c, back);
    }
}
