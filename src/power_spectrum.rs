//! Matter power spectrum — structure formation, transfer functions.
//!
//! The power spectrum P(k) describes the amplitude of density fluctuations
//! as a function of wavenumber k. Combined with the growth factor, it
//! predicts structure at all scales and redshifts.
//!
//! All functions take a [`Cosmology`] reference instead of individual
//! cosmological parameters.
//!
//! # Units
//!
//! - Wavenumbers `k_mpc` are in h/Mpc and smoothing radii `r_mpc` in Mpc/h.
//! - P(k) is in (Mpc/h)³; Δ²(k) = k³P(k)/(2π²) is dimensionless.
//! - Distances are in Mpc (no h), times in Gyr.
//!
//! # Accuracy
//!
//! σ(R), its slope and the σ₈ normalization use composite Gauss-Legendre
//! quadrature in ln k (~10⁻⁸ relative in σ²). Distances and times use composite Simpson
//! in ln(1+z) or √a, accurate to better than 10⁻⁸ for z ≤ 1100.

use std::f64::consts::{E as EULER, LN_10, PI};

use crate::constants::C;
use crate::cosmology::{Cosmology, FilterFunction};
use crate::error::{
    BrahmandaError, computation, ensure_finite, invalid_structure, not_converged, require_finite,
};

/// Speed of light in km/s.
const C_KM_S: f64 = C / 1e3;

/// One Julian gigayear in seconds.
const GYR_S: f64 = 3.155_76e16;

/// CMB temperature used by the public transfer-function entry points, which
/// take no [`Cosmology`]. Functions that do take one use `cosmo.t_cmb`.
const T_CMB_DEFAULT: f64 = 2.725;

/// Lower wavenumber limit of P(k) integrals, ln(10⁻⁴ h/Mpc).
const LN_K_MIN: f64 = -4.0 * LN_10;

/// Top-hat and Gaussian σ(R) integrals run to k = `KR_MAX`/R. Beyond kR = X
/// the top-hat tail contributes ≈ (9/8) X⁻⁴ Δ²(X/R)/σ² of σ²: below 10⁻⁸
/// at X = 200 for every radius used here (the Gaussian window is e^(−X²)).
const KR_MAX: f64 = 200.0;

/// Gauss-Legendre panels per e-fold of k in the σ(R) quadratures.
///
/// Composite 5-point Gauss-Legendre (exact to degree 9 per panel) with 16
/// panels per e-fold is accurate to ≤ 3×10⁻⁸ in σ² and ≤ 4×10⁻⁶ in
/// d ln σ / d ln R for 0.01 ≤ R ≤ 30 Mpc/h. At equal cost, hisab's adaptive
/// Simpson reached only 1.5×10⁻⁶ in σ² (see docs/adr/001-sigma-quadrature.md).
const GL_PANELS_PER_EFOLD: f64 = 16.0;

/// Validate a redshift for functions defined on z > −1.
#[inline]
fn require_redshift(
    z: f64,
    context: &'static str,
    reason: &'static str,
) -> Result<(), BrahmandaError> {
    require_finite(z, context)?;
    if z <= -1.0 {
        return Err(invalid_structure(reason));
    }
    Ok(())
}

// ── Quadrature helpers ──────────────────────────────────────────────────────

/// Composite Simpson rule over `n` panels: 2n + 1 evaluations, with each
/// interior panel boundary evaluated once.
pub(crate) fn simpson<F>(mut f: F, a: f64, b: f64, n: usize) -> Result<f64, BrahmandaError>
where
    F: FnMut(f64) -> Result<f64, BrahmandaError>,
{
    let h = (b - a) / n as f64;
    let mut sum = f(a)? + f(b)?;
    for i in 0..n {
        let x0 = a + i as f64 * h;
        if i > 0 {
            sum += 2.0 * f(x0)?;
        }
        sum += 4.0 * f(x0 + 0.5 * h)?;
    }
    Ok(sum * h / 6.0)
}

/// ∫ f(u) du over u = ln k by composite 5-point Gauss-Legendre with
/// [`GL_PANELS_PER_EFOLD`] panels per e-fold (at least 16 panels).
///
/// The evaluation count is fixed, so a non-finite integrand surfaces as an
/// error at once.
fn integrate_lnk(
    f: impl Fn(f64) -> f64,
    a: f64,
    b: f64,
    context: &'static str,
) -> Result<f64, BrahmandaError> {
    let panels = (((b - a) * GL_PANELS_PER_EFOLD).ceil() as usize).max(16);
    let v = hisab::calc::integral_gauss_legendre(f, a, b, panels)
        .map_err(|e| computation(context, e))?;
    if v.is_finite() {
        Ok(v)
    } else {
        Err(computation(context, "integral is not finite"))
    }
}

// ── Eisenstein & Hu (1998) transfer functions ──────────────────────────────

/// k-independent part of the EH98 zero-baryon ("no-wiggle") fit, Eqs. 26–31.
#[derive(Debug, Clone, Copy)]
struct EhNoWiggle {
    h: f64,
    theta2: f64,
    omega_m_h: f64,
    alpha_gamma: f64,
    /// Approximate sound horizon (Mpc), Eq. 26.
    s_mpc: f64,
}

impl EhNoWiggle {
    fn new(omega_m: f64, omega_b: f64, h: f64, t_cmb: f64) -> Self {
        let theta = t_cmb / 2.7;
        let wm = omega_m * h * h;
        let wb = omega_b * h * h;
        let fb = omega_b / omega_m;
        let s_mpc = 44.5 * (9.83 / wm).ln() / (1.0 + 10.0 * wb.powf(0.75)).sqrt();
        let alpha_gamma = 1.0 - 0.328 * (431.0 * wm).ln() * fb + 0.38 * (22.3 * wm).ln() * fb * fb;
        Self {
            h,
            theta2: theta * theta,
            omega_m_h: omega_m * h,
            alpha_gamma,
            s_mpc,
        }
    }

    /// T(k) for k in h/Mpc.
    #[inline]
    fn transfer(&self, k_h: f64) -> f64 {
        let ks = 0.43 * k_h * self.h * self.s_mpc;
        let ks2 = ks * ks;
        let gamma_eff =
            self.omega_m_h * (self.alpha_gamma + (1.0 - self.alpha_gamma) / (1.0 + ks2 * ks2));
        let q = k_h * self.theta2 / gamma_eff;
        let l0 = (2.0 * EULER + 1.8 * q).ln();
        let c0 = 14.2 + 731.0 / (1.0 + 62.5 * q);
        l0 / (l0 + c0 * q * q)
    }
}

/// k-independent part of the full EH98 fit with baryon acoustic
/// oscillations, Eqs. 2–24.
#[derive(Debug, Clone, Copy)]
struct EhWiggle {
    h: f64,
    f_b: f64,
    f_c: f64,
    k_eq: f64,
    s: f64,
    k_silk: f64,
    alpha_c: f64,
    beta_c: f64,
    alpha_b: f64,
    beta_b: f64,
    beta_node: f64,
}

impl EhWiggle {
    fn new(omega_m: f64, omega_b: f64, h: f64, t_cmb: f64) -> Self {
        let theta = t_cmb / 2.7;
        let wm = omega_m * h * h;
        let wb = omega_b * h * h;
        let f_b = omega_b / omega_m;
        let f_c = 1.0 - f_b;

        // Eqs. 2–3: matter-radiation equality (k_eq in Mpc⁻¹)
        let z_eq = 2.5e4 * wm * theta.powi(-4);
        let k_eq = 7.46e-2 * wm * theta.powi(-2);

        // Eq. 11–12: CDM suppression and shift (also needed without baryons)
        let a1 = (46.9 * wm).powf(0.670) * (1.0 + (32.1 * wm).powf(-0.532));
        let a2 = (12.0 * wm).powf(0.424) * (1.0 + (45.0 * wm).powf(-0.582));
        let alpha_c = a1.powf(-f_b) * a2.powf(-f_b.powi(3));
        let b1_c = 0.944 / (1.0 + (458.0 * wm).powf(-0.708));
        let b2_c = (0.395 * wm).powf(-0.0266);
        let beta_c = 1.0 / (1.0 + b1_c * (f_c.powf(b2_c) - 1.0));

        let mut w = Self {
            h,
            f_b,
            f_c,
            k_eq,
            s: 0.0,
            k_silk: 0.0,
            alpha_c,
            beta_c,
            alpha_b: 0.0,
            beta_b: 0.0,
            beta_node: 0.0,
        };
        if f_b == 0.0 {
            // No baryons: T = T̃₀(k, 1, 1); the baryon quantities are unused.
            return w;
        }

        // Eq. 4: drag epoch
        let b1_d = 0.313 * wm.powf(-0.419) * (1.0 + 0.607 * wm.powf(0.674));
        let b2_d = 0.238 * wm.powf(0.223);
        let z_d =
            1291.0 * wm.powf(0.251) / (1.0 + 0.659 * wm.powf(0.828)) * (1.0 + b1_d * wb.powf(b2_d));

        // Eq. 5: baryon-to-photon momentum ratio R(z) = 31.5 ω_b Θ⁻⁴ (10³/z)
        let r_coeff = 31.5e3 * wb * theta.powi(-4);
        let r_eq = r_coeff / z_eq;
        let r_d = r_coeff / z_d;

        // Eq. 6: sound horizon at the drag epoch (Mpc)
        w.s = (2.0 / (3.0 * k_eq))
            * (6.0 / r_eq).sqrt()
            * (((1.0 + r_d).sqrt() + (r_d + r_eq).sqrt()) / (1.0 + r_eq.sqrt())).ln();

        // Eq. 7: Silk damping scale (Mpc⁻¹)
        w.k_silk = 1.6 * wb.powf(0.52) * wm.powf(0.73) * (1.0 + (10.4 * wm).powf(-0.95));

        // Eqs. 14–15: baryon suppression, with y = (1 + z_eq)/(1 + z_d)
        let y = (1.0 + z_eq) / (1.0 + z_d);
        let sqrt_1py = (1.0 + y).sqrt();
        let g_y =
            y * (-6.0 * sqrt_1py + (2.0 + 3.0 * y) * ((sqrt_1py + 1.0) / (sqrt_1py - 1.0)).ln());
        w.alpha_b = 2.07 * k_eq * w.s * (1.0 + r_d).powf(-0.75) * g_y;

        // Eqs. 23–24
        w.beta_node = 8.41 * wm.powf(0.435);
        w.beta_b = 0.5 + f_b + (3.0 - 2.0 * f_b) * ((17.2 * wm).powi(2) + 1.0).sqrt();
        w
    }

    /// T̃₀(k; α, β), Eqs. 19–20, with k in Mpc⁻¹.
    #[inline]
    fn t0_tilde(&self, k: f64, alpha: f64, beta: f64) -> f64 {
        let q = k / (13.41 * self.k_eq);
        let c = 14.2 / alpha + 386.0 / (1.0 + 69.9 * q.powf(1.08));
        let l = (EULER + 1.8 * beta * q).ln();
        l / (l + c * q * q)
    }

    /// T(k) for k in h/Mpc.
    fn transfer(&self, k_h: f64) -> f64 {
        let k = k_h * self.h; // Mpc⁻¹, the unit of every EH98 scale
        if self.f_b == 0.0 {
            return self.t0_tilde(k, 1.0, 1.0);
        }

        // Eqs. 17–18: CDM
        let ks = k * self.s;
        let f = 1.0 / (1.0 + (ks / 5.4).powi(4));
        let t_c = f * self.t0_tilde(k, 1.0, self.beta_c)
            + (1.0 - f) * self.t0_tilde(k, self.alpha_c, self.beta_c);

        // Eqs. 19–22: baryons
        let s_tilde = self.s / (1.0 + (self.beta_node / ks).powi(3)).cbrt();
        let x = k * s_tilde;
        let j0 = if x.abs() < 1e-8 { 1.0 } else { x.sin() / x };
        let t_b = (self.t0_tilde(k, 1.0, 1.0) / (1.0 + (ks / 5.2).powi(2))
            + self.alpha_b / (1.0 + (self.beta_b / ks).powi(3))
                * (-(k / self.k_silk).powf(1.4)).exp())
            * j0;

        // Eq. 16
        self.f_b * t_b + self.f_c * t_c
    }
}

fn validate_transfer_inputs(
    k_mpc: f64,
    omega_m: f64,
    omega_b: f64,
    h: f64,
    context: &'static str,
) -> Result<(), BrahmandaError> {
    require_finite(k_mpc, context)?;
    require_finite(omega_m, context)?;
    require_finite(omega_b, context)?;
    require_finite(h, context)?;
    if k_mpc <= 0.0 || omega_m <= 0.0 || h <= 0.0 {
        return Err(invalid_structure(
            "transfer function: k, omega_m, h must be positive",
        ));
    }
    if !(0.0..=omega_m).contains(&omega_b) {
        return Err(invalid_structure(
            "transfer function: omega_b must be in [0, omega_m]",
        ));
    }
    Ok(())
}

/// Matter content needed by every P(k)-based function.
#[inline]
fn require_matter(cosmo: &Cosmology) -> Result<(), BrahmandaError> {
    if cosmo.omega_m > 0.0 {
        Ok(())
    } else {
        Err(invalid_structure(
            "power spectrum: omega_m must be positive",
        ))
    }
}

/// Eisenstein-Hu transfer function T(k) — no-wiggle approximation.
///
/// The zero-baryon-oscillation fit of Eisenstein & Hu (1998, ApJ 496, 605),
/// Eqs. 26–31: baryon suppression of the shape parameter (Γ_eff) without
/// the BAO wiggles. Uses T_CMB = 2.725 K; [`linear_power_spectrum`] and
/// [`sigma_r`] use the cosmology's `t_cmb`.
///
/// # Arguments
/// * `k_mpc` — Wavenumber in h/Mpc.
/// * `omega_m` — Matter density parameter.
/// * `omega_b` — Baryon density parameter (0 ≤ Ω_b ≤ Ω_m).
/// * `h` — Dimensionless Hubble parameter (H₀/100).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::transfer_function_eh;
///
/// let cosmo = Cosmology::planck2018();
/// let t = transfer_function_eh(0.001, cosmo.omega_m, cosmo.omega_b, cosmo.h).unwrap();
/// assert!(t > 0.8);
/// ```
pub fn transfer_function_eh(
    k_mpc: f64,
    omega_m: f64,
    omega_b: f64,
    h: f64,
) -> Result<f64, BrahmandaError> {
    validate_transfer_inputs(k_mpc, omega_m, omega_b, h, "transfer_function_eh")?;
    ensure_finite(
        EhNoWiggle::new(omega_m, omega_b, h, T_CMB_DEFAULT).transfer(k_mpc),
        "transfer_function_eh",
    )
}

/// Eisenstein-Hu transfer function T(k) — full version with BAO wiggles.
///
/// Implements the baryon + CDM transfer function from Eisenstein & Hu (1998)
/// including baryon acoustic oscillations. Uses T_CMB = 2.725 K.
///
/// # Arguments
/// * `k_mpc` — Wavenumber in h/Mpc.
/// * `omega_m` — Matter density parameter.
/// * `omega_b` — Baryon density parameter (0 ≤ Ω_b ≤ Ω_m).
/// * `h` — Dimensionless Hubble parameter (H₀/100).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::transfer_function_eh_wiggle;
///
/// let cosmo = Cosmology::planck2018();
/// let t = transfer_function_eh_wiggle(0.001, cosmo.omega_m, cosmo.omega_b, cosmo.h).unwrap();
/// assert!(t > 0.8);
/// ```
pub fn transfer_function_eh_wiggle(
    k_mpc: f64,
    omega_m: f64,
    omega_b: f64,
    h: f64,
) -> Result<f64, BrahmandaError> {
    validate_transfer_inputs(k_mpc, omega_m, omega_b, h, "transfer_function_eh_wiggle")?;
    ensure_finite(
        EhWiggle::new(omega_m, omega_b, h, T_CMB_DEFAULT).transfer(k_mpc),
        "transfer_function_eh_wiggle",
    )
}

/// Primordial power spectrum: P_prim(k) ∝ k^n_s.
///
/// Returns the unnormalized primordial power at wavenumber k.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::primordial_power;
///
/// let cosmo = Cosmology::planck2018();
/// let p = primordial_power(1.0, &cosmo).unwrap();
/// assert!((p - 1.0).abs() < 1e-10);
/// ```
#[inline]
pub fn primordial_power(k_mpc: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(k_mpc, "primordial_power")?;
    if k_mpc <= 0.0 {
        return Err(invalid_structure("primordial_power: k must be positive"));
    }
    ensure_finite(k_mpc.powf(cosmo.n_s), "primordial_power")
}

// ── Background expansion ────────────────────────────────────────────────────

/// ρ_DE(z)/ρ_DE(0) without validation; exactly 1 for a cosmological constant.
#[inline]
fn de_density_ratio(z: f64, cosmo: &Cosmology) -> f64 {
    if cosmo.w0 == -1.0 && cosmo.wa == 0.0 {
        return 1.0;
    }
    let a = 1.0 / (1.0 + z);
    (1.0 + z).powf(3.0 * (1.0 + cosmo.w0 + cosmo.wa)) * (-3.0 * cosmo.wa * (1.0 - a)).exp()
}

/// E²(z) = H²(z)/H₀² without validation.
#[inline]
fn e2_of_z(z: f64, cosmo: &Cosmology) -> f64 {
    let opz = 1.0 + z;
    let opz2 = opz * opz;
    cosmo.omega_r * opz2 * opz2
        + cosmo.omega_m * opz2 * opz
        + cosmo.omega_k * opz2
        + cosmo.omega_lambda * de_density_ratio(z, cosmo)
}

/// CPT92 growth D(z) for w₀w_a dark energy, unnormalized, without validation.
#[inline]
fn growth_w_unnorm(z: f64, cosmo: &Cosmology) -> f64 {
    let a = 1.0 / (1.0 + z);
    let om_z = cosmo.omega_m * (1.0 + z).powi(3) / e2_of_z(z, cosmo);
    let ol_z = 1.0 - om_z;
    2.5 * om_z / (om_z.powf(4.0 / 7.0) - ol_z + (1.0 + om_z / 2.0) * (1.0 + ol_z / 70.0)) * a
}

/// D(z)/D(0) from [`growth_w_unnorm`], checked to be finite.
#[inline]
fn growth_w_norm(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    ensure_finite(
        growth_w_unnorm(z, cosmo) / growth_w_unnorm(0.0, cosmo),
        "growth_factor_w",
    )
}

/// Linear growth factor D(z) — Carroll, Press & Turner (1992) approximation.
///
/// D(z) / D(0) for a flat ΛCDM cosmology: uses Ω_Λ but ignores w₀/w_a,
/// radiation and curvature. [`growth_factor_w`] includes all of them and is
/// what [`linear_power_spectrum`] and [`sigma_r`] use.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::growth_factor;
///
/// let cosmo = Cosmology::planck2018();
/// let d = growth_factor(0.0, &cosmo).unwrap();
/// assert!((d - 1.0).abs() < 1e-10);
///
/// let d1 = growth_factor(1.0, &cosmo).unwrap();
/// assert!(d1 < d);
/// ```
pub fn growth_factor(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_redshift(z, "growth_factor", "growth_factor: z must be > -1")?;

    let omega_m = cosmo.omega_m;
    let omega_lambda = cosmo.omega_lambda;

    let growth_at = |zz: f64| -> f64 {
        let a = 1.0 / (1.0 + zz);
        let a3 = a * a * a;
        let om_z = omega_m / (omega_m + omega_lambda * a3);
        let ol_z = omega_lambda * a3 / (omega_m + omega_lambda * a3);
        // CPT92 approximation
        let d =
            2.5 * om_z / (om_z.powf(4.0 / 7.0) - ol_z + (1.0 + om_z / 2.0) * (1.0 + ol_z / 70.0));
        d * a
    };

    let d_z = growth_at(z);
    let d_0 = growth_at(0.0);
    ensure_finite(d_z / d_0, "growth_factor")
}

/// Linear power spectrum P_lin(k, z) in (Mpc/h)³.
///
/// P_lin(k, z) = A_s × k^n_s × T²(k) × D²(z)
///
/// with the EH98 no-wiggle T(k) at the cosmology's T_CMB, D(z) from
/// [`growth_factor_w`], and A_s normalized to σ_8
/// ([`Cosmology::power_spectrum_amplitude`]).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::linear_power_spectrum;
///
/// let cosmo = Cosmology::planck2018();
/// let p = linear_power_spectrum(0.1, 0.0, &cosmo).unwrap();
/// assert!(p > 0.0);
/// ```
#[must_use = "returns the linear power spectrum P(k,z)"]
pub fn linear_power_spectrum(k_mpc: f64, z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(k_mpc, "linear_power_spectrum")?;
    require_redshift(
        z,
        "linear_power_spectrum",
        "linear_power_spectrum: z must be > -1",
    )?;
    if k_mpc <= 0.0 {
        return Err(invalid_structure(
            "linear_power_spectrum: k must be positive",
        ));
    }
    require_matter(cosmo)?;
    let a_s = cosmo.power_spectrum_amplitude();
    let t = EhNoWiggle::new(cosmo.omega_m, cosmo.omega_b, cosmo.h, cosmo.t_cmb).transfer(k_mpc);
    let d = growth_w_norm(z, cosmo)?;
    ensure_finite(
        a_s * k_mpc.powf(cosmo.n_s) * t * t * d * d,
        "linear_power_spectrum",
    )
}

/// Unnormalized dimensionless power k^(3+n_s) T²(k) / (2π²) at u = ln k.
#[inline]
fn delta2_raw(u: f64, n_s: f64, tf: &EhNoWiggle) -> f64 {
    delta2_raw_k(u.exp(), u, n_s, tf)
}

/// [`delta2_raw`] when k = e^u is already known.
#[inline]
fn delta2_raw_k(k: f64, u: f64, n_s: f64, tf: &EhNoWiggle) -> f64 {
    let t = tf.transfer(k);
    ((3.0 + n_s) * u).exp() * t * t / (2.0 * PI * PI)
}

/// ∫ Δ²_raw(k) W²(kR) d ln k: σ²(R, z = 0) / A_s.
///
/// Shared by [`sigma_r_filter`] and the σ_8 normalization in
/// [`Cosmology::power_spectrum_amplitude`], so both use the same quadrature.
pub(crate) fn sigma2_unnormalized(
    r_mpc: f64,
    cosmo: &Cosmology,
    filter: FilterFunction,
) -> Result<f64, BrahmandaError> {
    require_matter(cosmo)?;
    let tf = EhNoWiggle::new(cosmo.omega_m, cosmo.omega_b, cosmo.h, cosmo.t_cmb);
    // The sharp-k window is exactly zero above k = 1/R.
    let ln_k_max = match filter {
        FilterFunction::SharpK => (1.0 / r_mpc).ln(),
        _ => (KR_MAX / r_mpc).ln(),
    };
    if ln_k_max <= LN_K_MIN {
        return Ok(0.0);
    }
    let n_s = cosmo.n_s;
    match filter {
        // W = 1 on the whole range. Evaluating it at the cutoff would give
        // W(1 + ε) = 0, a jump adaptive quadrature cannot converge on.
        FilterFunction::SharpK => {
            integrate_lnk(|u| delta2_raw(u, n_s, &tf), LN_K_MIN, ln_k_max, "sigma_r")
        }
        _ => integrate_lnk(
            |u| {
                let k = u.exp();
                let w = filter.window(k * r_mpc);
                delta2_raw_k(k, u, n_s, &tf) * w * w
            },
            LN_K_MIN,
            ln_k_max,
            "sigma_r",
        ),
    }
}

/// dW/dx of the real-space top-hat window W(x) = 3(sin x − x cos x)/x³.
#[inline]
fn tophat_window_deriv(x: f64) -> f64 {
    if x.abs() < 0.1 {
        // Derivative of the x⁸ series used by FilterFunction::window.
        let x2 = x * x;
        x * (-1.0 / 5.0 + x2 * (1.0 / 70.0 + x2 * (-1.0 / 2_520.0 + x2 / 166_320.0)))
    } else {
        let (sin, cos) = x.sin_cos();
        3.0 * ((x * x - 3.0) * sin + 3.0 * x * cos) / (x * x * x * x)
    }
}

/// σ(R, z) and its logarithmic slope d ln σ / d ln R for the top-hat filter.
///
/// The slope comes from its own integral,
/// d σ²/d ln R = ∫ Δ²(k) 2 W(x) W′(x) x d ln k (x = kR), instead of a finite
/// difference of two σ values, which would amplify the quadrature error by
/// the inverse step size. Used by the halo mass functions and the void size
/// function.
pub(crate) fn sigma_and_log_slope(
    r_mpc: f64,
    z: f64,
    cosmo: &Cosmology,
) -> Result<(f64, f64), BrahmandaError> {
    require_finite(r_mpc, "sigma_and_log_slope")?;
    require_redshift(z, "sigma_and_log_slope", "sigma_r: z must be > -1")?;
    if r_mpc <= 0.0 {
        return Err(invalid_structure("sigma_r: radius must be positive"));
    }
    let a_s = cosmo.power_spectrum_amplitude();
    let raw = sigma2_unnormalized(r_mpc, cosmo, FilterFunction::TopHat)?;

    let tf = EhNoWiggle::new(cosmo.omega_m, cosmo.omega_b, cosmo.h, cosmo.t_cmb);
    let n_s = cosmo.n_s;
    let draw = integrate_lnk(
        |u| {
            let k = u.exp();
            let x = k * r_mpc;
            2.0 * delta2_raw_k(k, u, n_s, &tf)
                * FilterFunction::TopHat.window(x)
                * tophat_window_deriv(x)
                * x
        },
        LN_K_MIN,
        (KR_MAX / r_mpc).ln(),
        "sigma_r slope",
    )?;

    let d = growth_w_norm(z, cosmo)?;
    let sigma = ensure_finite((a_s * raw).sqrt() * d, "sigma_r")?;
    let slope = ensure_finite(0.5 * draw / raw, "sigma_r slope")?;
    Ok((sigma, slope))
}

/// σ(R, z) — RMS mass fluctuation in a top-hat sphere of radius R (Mpc/h).
///
/// Exact computation by Gauss-Legendre quadrature of the power spectrum
/// with a real-space top-hat window function (see [`sigma_r_filter`]).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::sigma_r;
///
/// let cosmo = Cosmology::planck2018();
/// let s = sigma_r(8.0, 0.0, &cosmo).unwrap();
/// assert!((s - 0.811).abs() < 1e-6, "σ(8,0) = {s}");
/// ```
pub fn sigma_r(r_mpc: f64, z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    sigma_r_filter(r_mpc, z, cosmo, FilterFunction::TopHat)
}

/// σ(R, z) with a specified filter function.
///
/// Computes σ²(R) = A_s ∫ k³ k^n_s T²(k) W²(kR) dk / (2π²) in log-k space,
/// then multiplies by D²(z) ([`growth_factor_w`]) and takes the square root.
/// The integral runs from k = 10⁻⁴ h/Mpc to 200/R h/Mpc (1/R for the
/// sharp-k filter) by composite Gauss-Legendre quadrature in ln k (16
/// panels per e-fold), accurate to ~10⁻⁸ in σ² for 0.01 ≤ R ≤ 30 Mpc/h.
///
/// ```
/// use brahmanda::{Cosmology, FilterFunction};
/// use brahmanda::power_spectrum::sigma_r_filter;
///
/// let cosmo = Cosmology::planck2018();
/// let s = sigma_r_filter(8.0, 0.0, &cosmo, FilterFunction::TopHat).unwrap();
/// assert!((s - cosmo.sigma_8).abs() < 1e-6);
/// ```
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn sigma_r_filter(
    r_mpc: f64,
    z: f64,
    cosmo: &Cosmology,
    filter: FilterFunction,
) -> Result<f64, BrahmandaError> {
    require_finite(r_mpc, "sigma_r_filter")?;
    require_redshift(z, "sigma_r_filter", "sigma_r_filter: z must be > -1")?;
    if r_mpc <= 0.0 {
        return Err(invalid_structure("sigma_r_filter: radius must be positive"));
    }

    let a_s = cosmo.power_spectrum_amplitude();
    let sigma_sq_raw = sigma2_unnormalized(r_mpc, cosmo, filter)?;
    let d = growth_w_norm(z, cosmo)?;
    ensure_finite((a_s * sigma_sq_raw).sqrt() * d, "sigma_r_filter")
}

/// Dark energy equation of state — CPL parameterization.
///
/// w(z) = w₀ + w_a × z/(1+z)
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::dark_energy_eos;
///
/// let cosmo = Cosmology::planck2018();
/// let w = dark_energy_eos(0.5, &cosmo).unwrap();
/// assert!((w - (-1.0)).abs() < 1e-10);
/// ```
#[inline]
pub fn dark_energy_eos(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_redshift(z, "dark_energy_eos", "dark_energy_eos: z must be > -1")?;
    ensure_finite(cosmo.w0 + cosmo.wa * z / (1.0 + z), "dark_energy_eos")
}

/// Dark energy density evolution factor for CPL parameterization.
///
/// ρ_DE(z)/ρ_DE(0) = (1+z)^(3(1+w₀+w_a)) × exp(-3 w_a z/(1+z))
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::dark_energy_density_ratio;
///
/// let cosmo = Cosmology::planck2018();
/// let ratio = dark_energy_density_ratio(1.0, &cosmo).unwrap();
/// assert!((ratio - 1.0).abs() < 1e-10); // ΛCDM
/// ```
pub fn dark_energy_density_ratio(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_redshift(
        z,
        "dark_energy_density_ratio",
        "dark_energy_density_ratio: z must be > -1",
    )?;
    ensure_finite(de_density_ratio(z, cosmo), "dark_energy_density_ratio")
}

/// Hubble parameter E(z) = H(z)/H₀ for w₀w_a dark energy.
///
/// E²(z) = Ω_r(1+z)⁴ + Ω_m(1+z)³ + Ω_k(1+z)² + Ω_DE × (ρ_DE(z)/ρ_DE(0))
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::hubble_parameter_ratio;
///
/// let cosmo = Cosmology::planck2018();
/// let e = hubble_parameter_ratio(0.0, &cosmo).unwrap();
/// assert!((e - 1.0).abs() < 1e-6);
/// ```
pub fn hubble_parameter_ratio(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_redshift(
        z,
        "hubble_parameter_ratio",
        "hubble_parameter_ratio: z must be > -1",
    )?;
    ensure_finite(e2_of_z(z, cosmo).sqrt(), "hubble_parameter_ratio")
}

/// Linear growth factor for w₀w_a dark energy — CPT92 fitting formula.
///
/// Returns D(z)/D(0), with Ω_m(z) = Ω_m(1+z)³/E²(z) and Ω_DE(z) = 1 − Ω_m(z)
/// in the Carroll, Press & Turner (1992) formula.
/// CPT92 is a fit for Ω_m(z) ≳ 0.1 (about 0.3% accurate in D for ΛCDM).
/// For Planck 2018 it stops being valid below z ≈ −0.5, in the far future,
/// where it makes D decrease with time.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::growth_factor_w;
///
/// let cosmo = Cosmology::planck2018();
/// let d = growth_factor_w(1.0, &cosmo).unwrap();
/// assert!(d > 0.0 && d < 1.0);
/// ```
pub fn growth_factor_w(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_redshift(z, "growth_factor_w", "growth_factor_w: z must be > -1")?;
    growth_w_norm(z, cosmo)
}

/// Comoving distance χ(z) in Mpc (physical, not h⁻¹ Mpc).
///
/// χ(z) = (c/H₀) ∫₀ᶻ dz'/E(z'), evaluated as (c/H₀) ∫ (1+z')/E du over
/// u = ln(1+z') with 200 Simpson panels.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::comoving_distance;
///
/// let cosmo = Cosmology::planck2018();
/// let chi = comoving_distance(0.0, &cosmo).unwrap();
/// assert!(chi.abs() < 1e-10);
///
/// let chi = comoving_distance(1.0, &cosmo).unwrap();
/// assert!(chi > 2000.0 && chi < 5000.0);
/// ```
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn comoving_distance(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(z, "comoving_distance")?;
    if z < 0.0 {
        return Err(invalid_structure(
            "comoving_distance: z must be non-negative",
        ));
    }
    if z == 0.0 {
        return Ok(0.0);
    }

    let integral = simpson(
        |u| {
            let zz = u.exp_m1();
            Ok((1.0 + zz) / e2_of_z(zz, cosmo).sqrt())
        },
        0.0,
        z.ln_1p(),
        200,
    )?;
    ensure_finite(C_KM_S / (100.0 * cosmo.h) * integral, "comoving_distance")
}

/// Angular power spectrum C_l of the linear matter density — Limber approximation.
///
/// C_l = ∫₀^χ_max dχ W²(χ) P_lin(k = (l + ½)/χ, z(χ)) / χ²
///
/// for a selection uniform in comoving distance out to z_max,
/// W(χ) = 1/χ_max. P_lin is [`linear_power_spectrum`] converted to Mpc³, so
/// C_l is dimensionless. The integral is evaluated over z = z_max t² with
/// 100 Simpson panels in t.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::angular_power_spectrum_limber;
///
/// let cosmo = Cosmology::planck2018();
/// let cl = angular_power_spectrum_limber(10, 1.0, &cosmo).unwrap();
/// assert!(cl > 0.0);
/// ```
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn angular_power_spectrum_limber(
    l: u32,
    z_max: f64,
    cosmo: &Cosmology,
) -> Result<f64, BrahmandaError> {
    require_finite(z_max, "angular_power_spectrum_limber")?;
    if l == 0 {
        return Err(invalid_structure(
            "angular_power_spectrum_limber: l must be > 0",
        ));
    }
    if z_max <= 0.0 {
        return Err(invalid_structure(
            "angular_power_spectrum_limber: z_max must be positive",
        ));
    }
    require_matter(cosmo)?;

    // The integrand behaves like z ln²z as z → 0 (P ∝ k⁻³ ln²k at large k),
    // which Simpson in z resolves poorly. With z = z_max t² it becomes
    // ~t³ ln²t. Nodes t_j = j/(2N), j = 0..=2N; χ(t_j) is accumulated node to
    // node with a Simpson step on each half panel, so the whole integral
    // costs O(N) evaluations of E(z) instead of one χ integral per node.
    const N: usize = 100;
    let n_nodes = 2 * N + 1;
    let half = 1.0 / (2 * N) as f64;
    let c_over_h0 = C_KM_S / (100.0 * cosmo.h);
    // dχ/dt = (c/H₀) · 2 z_max t / E(z_max t²)
    let dchi_dt = |t: f64| c_over_h0 * 2.0 * z_max * t / e2_of_z(z_max * t * t, cosmo).sqrt();

    let a_s = cosmo.power_spectrum_amplitude();
    let tf = EhNoWiggle::new(cosmo.omega_m, cosmo.omega_b, cosmo.h, cosmo.t_cmb);
    let h3 = cosmo.h.powi(3);
    let g0 = growth_w_unnorm(0.0, cosmo);
    let l_half = f64::from(l) + 0.5;

    let mut chi = 0.0;
    let mut deriv_prev = dchi_dt(0.0);
    let mut sum = 0.0;
    for j in 1..n_nodes {
        let t = j as f64 * half;
        let deriv = dchi_dt(t);
        chi += half / 6.0 * (deriv_prev + 4.0 * dchi_dt(t - 0.5 * half) + deriv);
        deriv_prev = deriv;

        // The t = 0 node contributes zero: P/χ² · dχ/dt ~ t³ ln²t.
        let k_h = l_half / chi / cosmo.h;
        let z = z_max * t * t;
        let tk = tf.transfer(k_h);
        let d = growth_w_unnorm(z, cosmo) / g0;
        let p_mpc3 = a_s * k_h.powf(cosmo.n_s) * tk * tk * d * d / h3;
        let integrand = p_mpc3 / (chi * chi) * deriv;

        let weight = if j == n_nodes - 1 {
            1.0
        } else if j % 2 == 1 {
            4.0
        } else {
            2.0
        };
        sum += weight * integrand;
    }
    // Simpson panel width is 2·half; Σ w f × (2·half)/6.
    let integral = sum * (2.0 * half) / 6.0;
    let chi_max = chi;
    ensure_finite(
        integral / (chi_max * chi_max),
        "angular_power_spectrum_limber",
    )
}

/// Luminosity distance d_L(z) in Mpc.
///
/// d_L = (1+z) × χ(z) for a flat universe. For Ω_k ≠ 0 the expansion rate
/// includes curvature but the transverse distance is still taken as χ.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::luminosity_distance;
///
/// let cosmo = Cosmology::planck2018();
/// let dl = luminosity_distance(0.0, &cosmo).unwrap();
/// assert!(dl.abs() < 1e-10);
/// ```
pub fn luminosity_distance(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    let chi = comoving_distance(z, cosmo)?;
    ensure_finite((1.0 + z) * chi, "luminosity_distance")
}

/// Distance modulus μ(z) for SN Ia cosmology.
///
/// μ = 5 log₁₀(d_L \[Mpc\]) + 25
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::distance_modulus;
///
/// let cosmo = Cosmology::planck2018();
/// let mu = distance_modulus(1.0, &cosmo).unwrap();
/// assert!(mu > 42.0 && mu < 46.0);
/// ```
pub fn distance_modulus(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(z, "distance_modulus")?;
    if z <= 0.0 {
        return Err(invalid_structure("distance_modulus: z must be positive"));
    }
    let dl = luminosity_distance(z, cosmo)?;
    ensure_finite(5.0 * dl.log10() + 25.0, "distance_modulus")
}

/// Angular diameter distance d_A(z) in Mpc.
///
/// d_A = χ(z) / (1+z) for a flat universe (see [`luminosity_distance`] for
/// Ω_k ≠ 0).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::angular_diameter_distance;
///
/// let cosmo = Cosmology::planck2018();
/// let da = angular_diameter_distance(1.0, &cosmo).unwrap();
/// assert!(da > 1000.0 && da < 2500.0);
/// ```
#[must_use = "returns the angular diameter distance"]
pub fn angular_diameter_distance(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    let chi = comoving_distance(z, cosmo)?;
    ensure_finite(chi / (1.0 + z), "angular_diameter_distance")
}

/// Comoving volume element dV/dz per steradian (Mpc³/sr).
///
/// dV/(dz dΩ) = (c/H₀) χ²(z) / E(z) for a flat universe.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::comoving_volume_element;
///
/// let cosmo = Cosmology::planck2018();
/// let dv = comoving_volume_element(1.0, &cosmo).unwrap();
/// assert!(dv > 0.0);
/// ```
#[must_use = "returns the comoving volume element"]
pub fn comoving_volume_element(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(z, "comoving_volume_element")?;
    if z < 0.0 {
        return Err(invalid_structure(
            "comoving_volume_element: z must be non-negative",
        ));
    }
    let chi = comoving_distance(z, cosmo)?;
    let e = hubble_parameter_ratio(z, cosmo)?;
    let c_over_h0 = C_KM_S / (100.0 * cosmo.h);
    ensure_finite(c_over_h0 * chi * chi / e, "comoving_volume_element")
}

/// Lookback time t_lb(z) in Gyr — how far back in time we observe redshift z.
///
/// t_lb(z) = (1/H₀) ∫₀ᶻ dz' / ((1+z') E(z'))
///
/// This is the elapsed time between redshift z and today (z=0).
/// Related to age: age(z) + t_lb(z) = age(0).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::lookback_time;
///
/// let cosmo = Cosmology::planck2018();
/// let t = lookback_time(1.0, &cosmo).unwrap();
/// assert!(t > 6.0 && t < 10.0);
/// ```
#[must_use = "returns the lookback time in Gyr"]
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn lookback_time(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(z, "lookback_time")?;
    if z < 0.0 {
        return Err(invalid_structure("lookback_time: z must be non-negative"));
    }
    if z == 0.0 {
        return Ok(0.0);
    }

    // dt = dz / ((1+z) H) = du / H with u = ln(1+z)
    let integral = simpson(
        |u| Ok(1.0 / e2_of_z(u.exp_m1(), cosmo).sqrt()),
        0.0,
        z.ln_1p(),
        200,
    )?;
    ensure_finite(integral / (cosmo.h0_si * GYR_S), "lookback_time")
}

/// a⁴E²(a) = Ω_r + Ω_m a + Ω_k a² + Ω_DE a⁴ ρ_DE(a)/ρ_DE(1), finite as a → 0.
#[inline]
fn a4_e2(a: f64, cosmo: &Cosmology) -> f64 {
    let a2 = a * a;
    let de = if cosmo.w0 == -1.0 && cosmo.wa == 0.0 {
        a2 * a2
    } else {
        // a⁴ · a^(−3(1+w₀+w_a)) · exp(−3 w_a (1 − a))
        a.powf(1.0 - 3.0 * (cosmo.w0 + cosmo.wa)) * (-3.0 * cosmo.wa * (1.0 - a)).exp()
    };
    cosmo.omega_r + cosmo.omega_m * a + cosmo.omega_k * a2 + cosmo.omega_lambda * de
}

/// Age of the universe at redshift z in Gyr — cosmic time elapsed since the Big Bang.
///
/// t(z) = (1/H₀) ∫₀^a da' / (a' E(a')), a = 1/(1+z)
///
/// Integrated over s = √a', where the integrand 2s³/√(a⁴E²) is smooth
/// through radiation and matter domination, so it holds at any redshift.
/// At z=0 this gives the current age (~13.8 Gyr for Planck 2018 ΛCDM).
/// Related to lookback time: age(z) + t_lb(z) = age(0).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::age_of_universe;
///
/// let cosmo = Cosmology::planck2018();
/// let age = age_of_universe(0.0, &cosmo).unwrap();
/// assert!(age > 12.0 && age < 15.0);
/// ```
#[must_use = "returns the age of the universe in Gyr"]
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn age_of_universe(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(z, "age_of_universe")?;
    if z < 0.0 {
        return Err(invalid_structure("age_of_universe: z must be non-negative"));
    }

    // With no matter, radiation or curvature, a⁴E² ∝ a^(1−3(w₀+w_a)) as
    // a → 0, and the integrand ∝ s^(2+3(w₀+w_a)) is not integrable at s = 0
    // when w₀ + w_a ≤ −1: a de Sitter-like past is infinitely old.
    if cosmo.omega_m == 0.0
        && cosmo.omega_r == 0.0
        && cosmo.omega_k == 0.0
        && cosmo.w0 + cosmo.wa <= -1.0
    {
        return Err(invalid_structure(
            "age_of_universe: infinite without matter, radiation or curvature",
        ));
    }

    let s_max = (1.0 / (1.0 + z)).sqrt();
    let integral = simpson(
        |s| {
            if s == 0.0 {
                return Ok(0.0);
            }
            Ok(2.0 * s * s * s / a4_e2(s * s, cosmo).sqrt())
        },
        0.0,
        s_max,
        400,
    )?;
    ensure_finite(integral / (cosmo.h0_si * GYR_S), "age_of_universe")
}

/// Linear growth rate f(z) = d ln D / d ln a.
///
/// Central difference of ln [`growth_factor_w`] in ln a (step 10⁻⁴). This
/// differentiates the CPT92 fit, whose slope is less accurate than its value:
/// for Planck 2018, f(0) = 0.514 against 0.530 from Linder's Ω_m(z)^0.55
/// (exact ΛCDM lies within ~0.5% of Linder). The result turns negative below
/// z ≈ −0.55, outside CPT92's domain (see [`growth_factor_w`]).
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::growth_rate;
///
/// let cosmo = Cosmology::planck2018();
/// let f = growth_rate(0.0, &cosmo).unwrap();
/// assert!(f > 0.4 && f < 0.7);
/// ```
#[must_use = "returns the linear growth rate f(z)"]
pub fn growth_rate(z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_redshift(z, "growth_rate", "growth_rate: z must be > -1")?;

    const H_LN_A: f64 = 1e-4;
    let opz = 1.0 + z;
    // ln a ± h  ⇔  1 + z' = (1 + z) e^∓h
    let z_late = opz * (-H_LN_A).exp() - 1.0;
    let z_early = opz * H_LN_A.exp() - 1.0;
    let f = (growth_w_unnorm(z_late, cosmo).ln() - growth_w_unnorm(z_early, cosmo).ln())
        / (2.0 * H_LN_A);
    ensure_finite(f, "growth_rate")
}

// ── Halofit (Smith et al. 2003) ─────────────────────────────────────────────

/// 5-point Gauss-Legendre nodes on [−1, 1].
const GL5_NODES: [f64; 5] = [
    -0.906_179_845_938_664,
    -0.538_469_310_105_683_1,
    0.0,
    0.538_469_310_105_683_1,
    0.906_179_845_938_664,
];
/// 5-point Gauss-Legendre weights.
const GL5_WEIGHTS: [f64; 5] = [
    0.236_926_885_056_189_1,
    0.478_628_670_499_366_47,
    0.568_888_888_888_888_9,
    0.478_628_670_499_366_47,
    0.236_926_885_056_189_1,
];

/// Gaussian-window moments of the linear Δ²(k), tabulated once per call.
///
/// The integrand Δ²(k) (kR)^{2p} e^{−k²R²} is smooth in ln k, so a fixed
/// 5-point Gauss-Legendre grid (0.1 e-fold panels over 10⁻⁵…10⁴ h/Mpc,
/// error < 10⁻¹⁰) lets every trial radius reuse the same transfer-function
/// evaluations.
struct GaussianMoments {
    /// (k², weight × Δ²_L(k, z)) at each node, k ascending.
    nodes: Vec<(f64, f64)>,
}

impl GaussianMoments {
    const LN_K_LO: f64 = -5.0 * LN_10;
    const LN_K_HI: f64 = 4.0 * LN_10;
    const PANEL: f64 = 0.1;

    fn new(cosmo: &Cosmology, amplitude: f64) -> Self {
        let tf = EhNoWiggle::new(cosmo.omega_m, cosmo.omega_b, cosmo.h, cosmo.t_cmb);
        let panels = ((Self::LN_K_HI - Self::LN_K_LO) / Self::PANEL).round() as usize;
        let half = 0.5 * (Self::LN_K_HI - Self::LN_K_LO) / panels as f64;
        let mut nodes = Vec::with_capacity(5 * panels);
        for p in 0..panels {
            let mid = Self::LN_K_LO + (2 * p + 1) as f64 * half;
            for (x, w) in GL5_NODES.iter().zip(GL5_WEIGHTS) {
                let u = mid + half * x;
                let k = u.exp();
                nodes.push((k * k, w * half * amplitude * delta2_raw(u, cosmo.n_s, &tf)));
            }
        }
        Self { nodes }
    }

    /// (S₀, S₁, S₂) with S_p = ∫ Δ²(k) y^{2p} e^{−y²} d ln k, y = kR.
    fn moments(&self, r: f64) -> (f64, f64, f64) {
        let r2 = r * r;
        let (mut s0, mut s1, mut s2) = (0.0, 0.0, 0.0);
        for &(k2, wd) in &self.nodes {
            let y2 = k2 * r2;
            if y2 > 700.0 {
                break; // e^{−y²} underflows; nodes are in ascending k
            }
            let g = wd * (-y2).exp();
            s0 += g;
            s1 += g * y2;
            s2 += g * y2 * y2;
        }
        (s0, s1, s2)
    }
}

/// Nonlinear scale of Halofit: σ_G(R_nl) = 1 for the Gaussian filter.
enum NonlinearScale {
    /// σ_G < 1 already at R = 0.01 Mpc/h: the field is linear on all scales
    /// of interest (CAMB's convention).
    Linear,
    /// R_nl (Mpc/h), n_eff and curvature C at R_nl.
    Found {
        r_nl: f64,
        n_eff: f64,
        curvature: f64,
    },
}

/// Solve σ_G(R) = 1 by safeguarded Newton iteration in ln R.
fn nonlinear_scale(table: &GaussianMoments) -> Result<NonlinearScale, BrahmandaError> {
    // Search range as in CAMB's halofit: 10⁻² … 10^3.5 Mpc/h.
    let mut lo = -2.0 * LN_10;
    let mut hi = 3.5 * LN_10;
    let ln_sigma2 = |x: f64| -> (f64, f64, f64, f64) {
        let (s0, s1, s2) = table.moments(x.exp());
        (s0.ln(), s0, s1, s2)
    };
    if ln_sigma2(lo).0 <= 0.0 {
        return Ok(NonlinearScale::Linear);
    }
    if ln_sigma2(hi).0 >= 0.0 {
        return Err(computation(
            "halofit_nl",
            "σ(R) > 1 at R = 10^3.5 Mpc/h; amplitude out of range",
        ));
    }

    let mut x = 0.5 * (lo + hi);
    for _ in 0..100 {
        let (f, s0, s1, s2) = ln_sigma2(x);
        if f > 0.0 {
            lo = x;
        } else {
            hi = x;
        }
        // d ln σ²/d ln R = −2 S₁/S₀
        let df = -2.0 * s1 / s0;
        if f.abs() < 1e-12 || hi - lo < 1e-12 {
            let ratio = 2.0 * s1 / s0;
            return Ok(NonlinearScale::Found {
                r_nl: x.exp(),
                n_eff: -3.0 + ratio,
                curvature: ratio * ratio + 4.0 * (s1 - s2) / s0,
            });
        }
        let newton = x - f / df;
        x = if df < 0.0 && newton > lo && newton < hi {
            newton
        } else {
            0.5 * (lo + hi)
        };
    }
    Err(not_converged(100, "halofit_nl: σ_G(R_nl) = 1 root"))
}

/// Nonlinear power spectrum — Smith et al. (2003) Halofit.
///
/// Returns the nonlinear dimensionless power spectrum Δ²_NL(k) = k³ P_NL(k) / (2π²)
/// for k in h/Mpc.
///
/// Implements Smith et al. (2003, MNRAS 341, 1311), Appendix C, as in CAMB's
/// `halofit_original`: the nonlinear scale R_nl from σ_G(R_nl) = 1 with a
/// Gaussian filter, the effective index n_eff and curvature C of σ_G at
/// R_nl, and the Ω_m(z)/Ω_DE(z) interpolation of f₁, f₂, f₃ between the
/// open and flat fits. Δ²_L comes from [`linear_power_spectrum`]. When the
/// field is linear down to R = 0.01 Mpc/h (very high z), Δ²_L is returned.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::halofit_nl;
///
/// let cosmo = Cosmology::planck2018();
/// let dnl = halofit_nl(0.1, 0.0, &cosmo).unwrap();
/// assert!(dnl > 0.0);
/// ```
#[tracing::instrument(level = "trace", skip(cosmo))]
pub fn halofit_nl(k_mpc: f64, z: f64, cosmo: &Cosmology) -> Result<f64, BrahmandaError> {
    require_finite(k_mpc, "halofit_nl")?;
    require_redshift(z, "halofit_nl", "halofit_nl: z must be > -1")?;
    if k_mpc <= 0.0 {
        return Err(invalid_structure("halofit_nl: k must be positive"));
    }
    require_matter(cosmo)?;

    let d = growth_w_norm(z, cosmo)?;
    let amplitude = cosmo.power_spectrum_amplitude() * d * d;
    if !amplitude.is_finite() {
        return Err(computation(
            "halofit_nl",
            "power spectrum amplitude is not finite",
        ));
    }
    let tf = EhNoWiggle::new(cosmo.omega_m, cosmo.omega_b, cosmo.h, cosmo.t_cmb);
    let delta2_lin = amplitude * delta2_raw(k_mpc.ln(), cosmo.n_s, &tf);

    let table = GaussianMoments::new(cosmo, amplitude);
    let (r_nl, n, c) = match nonlinear_scale(&table)? {
        NonlinearScale::Linear => return ensure_finite(delta2_lin, "halofit_nl"),
        NonlinearScale::Found {
            r_nl,
            n_eff,
            curvature,
        } => (r_nl, n_eff, curvature),
    };

    // Smith et al. 2003, Eqs. C9–C16
    let n2 = n * n;
    let a_n = 10.0_f64
        .powf(1.4861 + 1.8369 * n + 1.6762 * n2 + 0.7940 * n * n2 + 0.1670 * n2 * n2 - 0.6206 * c);
    let b_n = 10.0_f64.powf(0.9463 + 0.9466 * n + 0.3084 * n2 - 0.9400 * c);
    let c_n = 10.0_f64.powf(-0.2807 + 0.6669 * n + 0.3214 * n2 - 0.0793 * c);
    let gamma_n = 0.8649 + 0.2989 * n + 0.1631 * c;
    let alpha_n = 1.3884 + 0.3700 * n - 0.1452 * n2;
    let beta_n = 0.8291 + 0.9854 * n + 0.3401 * n2;
    let mu_n = 10.0_f64.powf(-3.5442 + 0.1908 * n);
    let nu_n = 10.0_f64.powf(0.9589 + 1.2857 * n);

    // Eqs. C17–C18 with the Ω_Λ interpolation between the open and flat fits
    let e2 = e2_of_z(z, cosmo);
    let om = cosmo.omega_m * (1.0 + z).powi(3) / e2;
    let ov = cosmo.omega_lambda * de_density_ratio(z, cosmo) / e2;
    let (f1, f2, f3) = if (1.0 - om).abs() > 0.01 {
        let frac = ov / (1.0 - om);
        let mix = |flat: f64, open: f64| frac * om.powf(flat) + (1.0 - frac) * om.powf(open);
        (
            mix(-0.0307, -0.0732),
            mix(-0.0585, -0.1423),
            mix(0.0743, 0.0725),
        )
    } else {
        (1.0, 1.0, 1.0)
    };

    let y = k_mpc * r_nl;

    // Quasi-linear (two-halo) term, Eq. C2
    let f_y = y / 4.0 + y * y / 8.0;
    let delta2_q =
        delta2_lin * (1.0 + delta2_lin).powf(beta_n) / (1.0 + alpha_n * delta2_lin) * (-f_y).exp();

    // One-halo term, Eqs. C3–C4
    let delta2_h_prime =
        a_n * y.powf(3.0 * f1) / (1.0 + b_n * y.powf(f2) + (f3 * c_n * y).powf(3.0 - gamma_n));
    let delta2_h = delta2_h_prime / (1.0 + mu_n / y + nu_n / (y * y));

    ensure_finite(delta2_q + delta2_h, "halofit_nl")
}

/// Ordinary Sachs-Wolfe effect: ΔT/T from gravitational potential.
///
/// (ΔT/T)_SW = Φ / 3
///
/// ```
/// use brahmanda::power_spectrum::sachs_wolfe;
///
/// let dt_t = sachs_wolfe(1e-5).unwrap();
/// assert!((dt_t - 1e-5 / 3.0).abs() < 1e-15);
/// ```
#[inline]
pub fn sachs_wolfe(phi: f64) -> Result<f64, BrahmandaError> {
    require_finite(phi, "sachs_wolfe")?;
    ensure_finite(phi / 3.0, "sachs_wolfe")
}

/// Integrated Sachs-Wolfe effect: ΔT/T from time-varying potentials.
///
/// For linear perturbations the potential evolves as Φ(z) = Φ₀ (1+z) D(z)/D(0),
/// so ΔT/T = 2 ∫ Φ̇ dt = 2 [Φ(z_min) − Φ(z_max)]. The result is in units of
/// the present-day potential Φ₀: multiply by Φ₀ (negative in a potential
/// well) for ΔT/T. It is exactly zero in Einstein–de Sitter, where D ∝ a,
/// and negative in ΛCDM, where potentials decay. D is [`growth_factor_w`].
/// This is the change of a single linear potential mode between the two
/// epochs, not a line-of-sight integral through a specific structure.
///
/// ```
/// use brahmanda::Cosmology;
/// use brahmanda::power_spectrum::integrated_sachs_wolfe;
///
/// let cosmo = Cosmology::planck2018();
/// let isw = integrated_sachs_wolfe(0.0, 2.0, &cosmo).unwrap();
/// assert!(isw < 0.0);
/// ```
pub fn integrated_sachs_wolfe(
    z_min: f64,
    z_max: f64,
    cosmo: &Cosmology,
) -> Result<f64, BrahmandaError> {
    require_finite(z_min, "integrated_sachs_wolfe")?;
    require_finite(z_max, "integrated_sachs_wolfe")?;
    if z_min < 0.0 || z_max <= z_min {
        return Err(invalid_structure(
            "integrated_sachs_wolfe: need 0 <= z_min < z_max",
        ));
    }

    let g0 = growth_w_unnorm(0.0, cosmo);
    let phi = |z: f64| (1.0 + z) * growth_w_unnorm(z, cosmo) / g0;
    ensure_finite(2.0 * (phi(z_min) - phi(z_max)), "integrated_sachs_wolfe")
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Cosmology;

    fn cosmo() -> Cosmology {
        Cosmology::planck2018()
    }

    #[test]
    fn test_transfer_function_small_k() {
        let c = cosmo();
        let t = transfer_function_eh(0.001, c.omega_m, c.omega_b, c.h).unwrap();
        assert!(t > 0.8, "T(k→0) should approach 1, got {t}");
    }

    #[test]
    fn test_transfer_function_large_k() {
        let c = cosmo();
        let t = transfer_function_eh(1.0, c.omega_m, c.omega_b, c.h).unwrap();
        assert!(t < 0.5, "T(k=1) should be suppressed, got {t}");
    }

    #[test]
    fn test_growth_factor_z0() {
        let c = cosmo();
        let d = growth_factor(0.0, &c).unwrap();
        assert!((d - 1.0).abs() < 1e-10);
    }

    #[test]
    fn test_growth_factor_decreases_with_z() {
        let c = cosmo();
        let d0 = growth_factor(0.0, &c).unwrap();
        let d1 = growth_factor(1.0, &c).unwrap();
        let d5 = growth_factor(5.0, &c).unwrap();
        assert!(d0 > d1);
        assert!(d1 > d5);
    }

    #[test]
    fn test_sigma_8_at_z0() {
        let c = cosmo();
        let s = sigma_r(8.0, 0.0, &c).unwrap();
        assert!(
            (s - c.sigma_8).abs() < 0.01,
            "σ(8,0) = {s}, expected {}",
            c.sigma_8
        );
    }

    #[test]
    fn test_sigma_decreases_with_z() {
        let c = cosmo();
        let s0 = sigma_r(8.0, 0.0, &c).unwrap();
        let s1 = sigma_r(8.0, 1.0, &c).unwrap();
        assert!(s0 > s1, "fluctuations should decrease at higher z");
    }

    #[test]
    fn test_invalid_rejected() {
        let c = cosmo();
        assert!(transfer_function_eh(-1.0, c.omega_m, c.omega_b, c.h).is_err());
        assert!(growth_factor(-2.0, &c).is_err());
        assert!(sigma_r(0.0, 0.0, &c).is_err());
    }

    #[test]
    fn test_bao_transfer_small_k() {
        let c = cosmo();
        let t = transfer_function_eh_wiggle(0.001, c.omega_m, c.omega_b, c.h).unwrap();
        assert!(t > 0.8, "T_BAO(k→0) should approach 1, got {t}");
    }

    #[test]
    fn test_bao_transfer_large_k() {
        let c = cosmo();
        let t = transfer_function_eh_wiggle(1.0, c.omega_m, c.omega_b, c.h).unwrap();
        assert!(
            t < 0.5 && t > 0.0,
            "T_BAO(k=1) should be suppressed, got {t}"
        );
    }

    #[test]
    fn test_bao_wiggle_feature() {
        let c = cosmo();
        let mut diffs = Vec::new();
        for i in 1..50 {
            let k = 0.01 * i as f64;
            let t_nw = transfer_function_eh(k, c.omega_m, c.omega_b, c.h).unwrap();
            let t_w = transfer_function_eh_wiggle(k, c.omega_m, c.omega_b, c.h).unwrap();
            diffs.push((t_w - t_nw).abs());
        }
        let max_diff = diffs.iter().cloned().fold(0.0_f64, f64::max);
        assert!(
            max_diff > 0.001,
            "BAO wiggles should produce visible differences, max_diff={max_diff}"
        );
    }

    #[test]
    fn test_bao_transfer_bounded() {
        let c = cosmo();
        for i in 1..100 {
            let k = 0.005 * i as f64;
            let t = transfer_function_eh_wiggle(k, c.omega_m, c.omega_b, c.h).unwrap();
            assert!((0.0..=1.5).contains(&t), "T_BAO(k={k}) = {t} out of bounds");
        }
    }

    // -- dark energy --

    #[test]
    fn test_eos_lcdm() {
        let c = cosmo();
        for z in [0.0, 0.5, 1.0, 5.0] {
            let w = dark_energy_eos(z, &c).unwrap();
            assert!((w - (-1.0)).abs() < 1e-10, "ΛCDM w at z={z}: {w}");
        }
    }

    #[test]
    fn test_eos_cpl_variation() {
        let c = Cosmology::new(
            0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -0.9, 0.1, 2.725,
        )
        .unwrap();
        let w0 = dark_energy_eos(0.0, &c).unwrap();
        assert!((w0 - (-0.9)).abs() < 1e-10);
        let w1 = dark_energy_eos(1.0, &c).unwrap();
        assert!(w1 > -0.9, "w should increase at z>0 for positive wa");
    }

    #[test]
    fn test_de_density_lcdm_constant() {
        let c = cosmo();
        for z in [0.5, 1.0, 3.0] {
            let r = dark_energy_density_ratio(z, &c).unwrap();
            assert!((r - 1.0).abs() < 1e-10, "ΛCDM density ratio at z={z}: {r}");
        }
    }

    #[test]
    fn test_hubble_ratio_z0() {
        let c = cosmo();
        let e = hubble_parameter_ratio(0.0, &c).unwrap();
        assert!((e - 1.0).abs() < 1e-3, "E(0) = {e}");
    }

    #[test]
    fn test_hubble_ratio_increases_with_z() {
        let c = cosmo();
        let e0 = hubble_parameter_ratio(0.0, &c).unwrap();
        let e1 = hubble_parameter_ratio(1.0, &c).unwrap();
        let e3 = hubble_parameter_ratio(3.0, &c).unwrap();
        assert!(e3 > e1 && e1 > e0);
    }

    #[test]
    fn test_growth_w_lcdm_matches_standard() {
        let c = cosmo();
        for z in [0.0, 0.5, 1.0, 2.0] {
            let d_std = growth_factor(z, &c).unwrap();
            let d_w = growth_factor_w(z, &c).unwrap();
            assert!(
                (d_std - d_w).abs() < 0.02,
                "ΛCDM growth mismatch at z={z}: std={d_std}, w={d_w}"
            );
        }
    }

    #[test]
    fn test_growth_w_phantom_faster() {
        let c_lcdm = cosmo();
        let c_phantom = Cosmology::new(
            0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -1.2, 0.0, 2.725,
        )
        .unwrap();
        let d_lcdm = growth_factor_w(1.0, &c_lcdm).unwrap();
        let d_phantom = growth_factor_w(1.0, &c_phantom).unwrap();
        assert!(d_phantom > d_lcdm, "phantom DE should slow growth less");
    }

    #[test]
    fn test_comoving_distance_z0() {
        let c = cosmo();
        let chi = comoving_distance(0.0, &c).unwrap();
        assert!(chi.abs() < 1e-10);
    }

    #[test]
    fn test_comoving_distance_z1() {
        let c = cosmo();
        let chi = comoving_distance(1.0, &c).unwrap();
        assert!(chi > 2500.0 && chi < 4000.0, "χ(z=1) = {chi} Mpc");
    }

    #[test]
    fn test_comoving_distance_monotonic() {
        let c = cosmo();
        let c1 = comoving_distance(0.5, &c).unwrap();
        let c2 = comoving_distance(1.0, &c).unwrap();
        let c3 = comoving_distance(2.0, &c).unwrap();
        assert!(c3 > c2 && c2 > c1);
    }

    #[test]
    fn test_angular_power_spectrum_positive() {
        let c = cosmo();
        let cl = angular_power_spectrum_limber(10, 1.0, &c).unwrap();
        assert!(cl > 0.0, "C_l should be positive: {cl}");
    }

    #[test]
    fn test_angular_power_spectrum_decreases_with_l() {
        let c = cosmo();
        let cl10 = angular_power_spectrum_limber(10, 1.0, &c).unwrap();
        let cl1000 = angular_power_spectrum_limber(1000, 1.0, &c).unwrap();
        assert!(cl10 > cl1000, "C_10={cl10} should be > C_1000={cl1000}");
    }

    // -- distance modulus --

    #[test]
    fn test_luminosity_distance_z0() {
        let c = cosmo();
        let dl = luminosity_distance(0.0, &c).unwrap();
        assert!(dl.abs() < 1e-10);
    }

    #[test]
    fn test_luminosity_distance_increases() {
        let c = cosmo();
        let d1 = luminosity_distance(0.5, &c).unwrap();
        let d2 = luminosity_distance(1.0, &c).unwrap();
        let d3 = luminosity_distance(2.0, &c).unwrap();
        assert!(d3 > d2 && d2 > d1);
    }

    #[test]
    fn test_distance_modulus_monotonic() {
        let c = cosmo();
        let m1 = distance_modulus(0.01, &c).unwrap();
        let m2 = distance_modulus(0.1, &c).unwrap();
        let m3 = distance_modulus(1.0, &c).unwrap();
        assert!(m3 > m2 && m2 > m1, "μ should increase with z");
    }

    #[test]
    fn test_distance_modulus_z0_invalid() {
        let c = cosmo();
        assert!(distance_modulus(0.0, &c).is_err());
        assert!(distance_modulus(-1.0, &c).is_err());
    }

    // -- halofit --

    #[test]
    fn test_halofit_positive() {
        let c = cosmo();
        for k in [0.01, 0.1, 1.0, 10.0] {
            let d = halofit_nl(k, 0.0, &c).unwrap();
            assert!(d > 0.0, "Δ²_NL(k={k}) should be positive: {d}");
        }
    }

    #[test]
    fn test_halofit_increases_with_k() {
        let c = cosmo();
        let d1 = halofit_nl(0.1, 0.0, &c).unwrap();
        let d2 = halofit_nl(1.0, 0.0, &c).unwrap();
        assert!(d2 > d1, "Δ²_NL should increase with k");
    }

    #[test]
    fn test_halofit_invalid() {
        let c = cosmo();
        assert!(halofit_nl(0.0, 0.0, &c).is_err());
        assert!(halofit_nl(-1.0, 0.0, &c).is_err());
        assert!(halofit_nl(f64::NAN, 0.0, &c).is_err());
    }

    // -- sachs-wolfe --

    #[test]
    fn test_sachs_wolfe_scaling() {
        let dt = sachs_wolfe(3e-5).unwrap();
        assert!((dt - 1e-5).abs() < 1e-15);
    }

    #[test]
    fn test_isw_lcdm_nonzero() {
        let c = cosmo();
        let isw = integrated_sachs_wolfe(0.0, 2.0, &c).unwrap();
        assert!(isw.abs() > 1e-6, "ΛCDM ISW should be nonzero: {isw}");
    }

    #[test]
    fn test_isw_eds_negligible() {
        let c = Cosmology::new(
            0.674, 0.999, 0.049, 0.0, 0.0, 0.965, 0.811, -1.0, 0.0, 2.725,
        )
        .unwrap();
        let isw = integrated_sachs_wolfe(0.0, 2.0, &c).unwrap();
        assert!(isw.abs() < 0.01, "EdS ISW should be ~0: {isw}");
    }

    #[test]
    fn test_isw_invalid() {
        let c = cosmo();
        assert!(integrated_sachs_wolfe(-1.0, 2.0, &c).is_err());
        assert!(integrated_sachs_wolfe(2.0, 1.0, &c).is_err());
    }

    #[test]
    fn test_dark_energy_invalid() {
        let c = cosmo();
        assert!(dark_energy_eos(-2.0, &c).is_err());
        assert!(hubble_parameter_ratio(-2.0, &c).is_err());
        assert!(comoving_distance(-1.0, &c).is_err());
        assert!(angular_power_spectrum_limber(0, 1.0, &c).is_err());
    }

    // -- angular diameter distance --

    #[test]
    fn test_angular_diameter_distance_z0() {
        let c = cosmo();
        let da = angular_diameter_distance(0.0, &c).unwrap();
        assert!(da.abs() < 1e-10);
    }

    #[test]
    fn test_angular_diameter_distance_relation() {
        let c = cosmo();
        let z = 1.0;
        let da = angular_diameter_distance(z, &c).unwrap();
        let dl = luminosity_distance(z, &c).unwrap();
        let ratio = dl / da;
        assert!(
            (ratio - (1.0 + z).powi(2)).abs() < 1e-6,
            "d_L/d_A = {ratio}, expected {}",
            (1.0 + z).powi(2)
        );
    }

    // -- comoving volume element --

    #[test]
    fn test_comoving_volume_element_z0() {
        let c = cosmo();
        let dv = comoving_volume_element(0.0, &c).unwrap();
        assert!(dv.abs() < 1e-6, "dV/dz at z=0 should be ~0: {dv}");
    }

    #[test]
    fn test_comoving_volume_element_positive() {
        let c = cosmo();
        for z in [0.5, 1.0, 2.0, 5.0] {
            let dv = comoving_volume_element(z, &c).unwrap();
            assert!(dv > 0.0, "dV/dz should be positive at z={z}");
        }
    }

    // -- lookback time --

    #[test]
    fn test_lookback_time_z0() {
        let c = cosmo();
        let t = lookback_time(0.0, &c).unwrap();
        assert!(t.abs() < 1e-10);
    }

    #[test]
    fn test_lookback_time_monotonic() {
        let c = cosmo();
        let t1 = lookback_time(0.5, &c).unwrap();
        let t2 = lookback_time(1.0, &c).unwrap();
        let t3 = lookback_time(2.0, &c).unwrap();
        assert!(t3 > t2 && t2 > t1, "lookback time should increase with z");
    }

    #[test]
    fn test_lookback_time_z1_value() {
        let c = cosmo();
        let t = lookback_time(1.0, &c).unwrap();
        assert!(t > 6.0 && t < 10.0, "t_lb(z=1) = {t} Gyr");
    }

    // -- age of universe --

    #[test]
    fn test_age_of_universe_planck() {
        let c = cosmo();
        let age = age_of_universe(0.0, &c).unwrap();
        assert!(age > 12.0 && age < 15.0, "age = {age} Gyr, expected ~13.8");
    }

    #[test]
    fn test_age_decreases_with_z() {
        let c = cosmo();
        let a0 = age_of_universe(0.0, &c).unwrap();
        let a1 = age_of_universe(1.0, &c).unwrap();
        let a5 = age_of_universe(5.0, &c).unwrap();
        assert!(a0 > a1 && a1 > a5);
    }

    #[test]
    fn test_age_plus_lookback_equals_total() {
        let c = cosmo();
        let total = age_of_universe(0.0, &c).unwrap();
        for z in [0.5, 1.0, 2.0] {
            let age_z = age_of_universe(z, &c).unwrap();
            let tlb = lookback_time(z, &c).unwrap();
            assert!(
                (age_z + tlb - total).abs() / total < 1e-8,
                "age({z}) + t_lb({z}) = {} ≠ {total}",
                age_z + tlb
            );
        }
    }

    // -- growth rate --

    #[test]
    fn test_growth_rate_z0() {
        let c = cosmo();
        let f = growth_rate(0.0, &c).unwrap();
        let expected = c.omega_m.powf(0.55);
        assert!(
            (f - expected).abs() / expected < 0.1,
            "f(z=0) = {f}, expected ~{expected}"
        );
    }

    #[test]
    fn test_growth_rate_high_z() {
        let c = cosmo();
        let f = growth_rate(10.0, &c).unwrap();
        assert!(f > 0.95, "f(z=10) = {f}, expected ~1");
    }

    #[test]
    fn test_growth_rate_increases_with_z() {
        let c = cosmo();
        let f0 = growth_rate(0.0, &c).unwrap();
        let f1 = growth_rate(1.0, &c).unwrap();
        let f5 = growth_rate(5.0, &c).unwrap();
        assert!(
            f5 > f1 && f1 > f0,
            "f should increase toward 1 at high z: f(0)={f0}, f(1)={f1}, f(5)={f5}"
        );
    }

    #[test]
    fn test_growth_rate_invalid() {
        let c = cosmo();
        assert!(growth_rate(-2.0, &c).is_err());
    }

    // -- linear power spectrum --

    #[test]
    fn test_linear_power_spectrum_positive() {
        let c = cosmo();
        let p = linear_power_spectrum(0.1, 0.0, &c).unwrap();
        assert!(p > 0.0);
    }

    #[test]
    fn test_linear_power_spectrum_decreases_with_z() {
        let c = cosmo();
        let p0 = linear_power_spectrum(0.1, 0.0, &c).unwrap();
        let p1 = linear_power_spectrum(0.1, 1.0, &c).unwrap();
        assert!(p0 > p1);
    }

    #[test]
    fn test_linear_power_spectrum_small_k() {
        let c = cosmo();
        // P(k) should be positive and finite at very small k
        let p = linear_power_spectrum(1e-3, 0.0, &c).unwrap();
        assert!(p > 0.0 && p.is_finite());
    }

    #[test]
    fn test_linear_power_spectrum_invalid() {
        let c = cosmo();
        assert!(linear_power_spectrum(0.0, 0.0, &c).is_err());
        assert!(linear_power_spectrum(-1.0, 0.0, &c).is_err());
        assert!(linear_power_spectrum(f64::NAN, 0.0, &c).is_err());
    }

    // -- sigma_r_filter --

    #[test]
    fn test_sigma_r_filter_gaussian() {
        let c = cosmo();
        let s_th = sigma_r_filter(8.0, 0.0, &c, crate::FilterFunction::TopHat).unwrap();
        let s_g = sigma_r_filter(8.0, 0.0, &c, crate::FilterFunction::Gaussian).unwrap();
        // Gaussian window is narrower → less power → smaller sigma at same R
        assert!(
            s_g < s_th,
            "Gaussian sigma={s_g} should be < TopHat sigma={s_th}"
        );
        assert!(s_g > 0.0);
    }

    #[test]
    fn test_sigma_r_filter_sharpk() {
        let c = cosmo();
        let s_th = sigma_r_filter(8.0, 0.0, &c, crate::FilterFunction::TopHat).unwrap();
        let s_sk = sigma_r_filter(8.0, 0.0, &c, crate::FilterFunction::SharpK).unwrap();
        // Sharp-k cuts off at k=1/R so captures less power
        assert!(s_sk > 0.0);
        // Both should be finite and of similar order
        assert!(
            s_sk / s_th > 0.1 && s_sk / s_th < 10.0,
            "SharpK/TopHat ratio = {}",
            s_sk / s_th
        );
    }

    // -- edge cases --

    #[test]
    fn test_lookback_time_high_z() {
        let c = cosmo();
        let t = lookback_time(100.0, &c).unwrap();
        let age = age_of_universe(0.0, &c).unwrap();
        // Lookback to z=100 should be most of the age of the universe
        assert!(t > 0.9 * age, "t_lb(z=100)={t} should be ~age={age}");
    }

    #[test]
    fn test_growth_rate_nan_rejected() {
        let c = cosmo();
        assert!(growth_rate(-2.0, &c).is_err());
        assert!(growth_rate(f64::NAN, &c).is_err());
    }

    #[test]
    fn test_comoving_volume_element_invalid() {
        let c = cosmo();
        assert!(comoving_volume_element(-1.0, &c).is_err());
        assert!(comoving_volume_element(f64::NAN, &c).is_err());
    }

    #[test]
    fn test_lookback_time_invalid() {
        let c = cosmo();
        assert!(lookback_time(-1.0, &c).is_err());
    }

    #[test]
    fn test_age_of_universe_invalid() {
        let c = cosmo();
        assert!(age_of_universe(-1.0, &c).is_err());
    }

    #[test]
    fn test_transfer_function_eh_small_k_guard() {
        // Very small k should still work (q → 0 guard)
        let c = cosmo();
        let t = transfer_function_eh(1e-6, c.omega_m, c.omega_b, c.h).unwrap();
        assert!(t > 0.9 && t <= 1.01, "T(k→0) = {t}");
    }

    // -- reference values (independent stdlib-Python transcription of the
    //    papers; see CHANGELOG 1.0.1) --

    fn assert_rel(got: f64, want: f64, tol: f64, what: &str) {
        let rel = (got / want - 1.0).abs();
        assert!(
            rel < tol,
            "{what}: got {got}, want {want}, rel. err {rel:e}"
        );
    }

    #[test]
    fn test_eh_no_wiggle_reference() {
        let c = cosmo();
        for (k, want) in [
            (0.001, 0.992_229_790_216_212),
            (0.01, 0.788_800_178_995_744_3),
            (0.1, 0.135_867_496_275_159_2),
            (1.0, 0.004_780_143_568_257_75),
            (10.0, 9.144_167_446_269_554e-5),
        ] {
            let t = transfer_function_eh(k, c.omega_m, c.omega_b, c.h).unwrap();
            assert_rel(t, want, 1e-12, "T_nw");
        }
    }

    #[test]
    fn test_eh_wiggle_reference() {
        let c = cosmo();
        for (k, want) in [
            (0.001, 0.992_413_920_300_775),
            (0.01, 0.782_889_486_844_368_8),
            (0.1, 0.133_853_008_877_545_62),
            (0.2, 0.056_287_078_836_872_03),
            (1.0, 0.004_811_543_699_049_589),
            (10.0, 9.242_643_784_589_348e-5),
        ] {
            let t = transfer_function_eh_wiggle(k, c.omega_m, c.omega_b, c.h).unwrap();
            assert_rel(t, want, 1e-12, "T_w");
        }
    }

    #[test]
    fn test_eh_wiggle_tracks_no_wiggle() {
        // The BAO fit oscillates around the no-wiggle fit by a few per cent.
        // 1.0.0 mixed h/Mpc and Mpc⁻¹ and was 50% off at k = 1.
        let c = cosmo();
        for i in 0..=60 {
            let k = 10f64.powf(-3.0 + i as f64 / 20.0);
            let nw = transfer_function_eh(k, c.omega_m, c.omega_b, c.h).unwrap();
            let w = transfer_function_eh_wiggle(k, c.omega_m, c.omega_b, c.h).unwrap();
            assert!((w / nw - 1.0).abs() < 0.06, "k={k}: T_w/T_nw = {}", w / nw);
        }
    }

    #[test]
    fn test_eh_sound_horizons_agree() {
        // Eq. 6 (full fit) and Eq. 26 (no-wiggle approximation) differ by < 1%.
        let c = cosmo();
        let nw = EhNoWiggle::new(c.omega_m, c.omega_b, c.h, c.t_cmb);
        let w = EhWiggle::new(c.omega_m, c.omega_b, c.h, c.t_cmb);
        assert_rel(nw.s_mpc, 149.916_486_6, 1e-8, "s (Eq. 26)");
        assert_rel(w.s, 151.002_001_9, 1e-8, "s (Eq. 6)");
    }

    #[test]
    fn test_eh_zero_baryons() {
        let c = cosmo();
        let t = transfer_function_eh_wiggle(0.1, c.omega_m, 0.0, c.h).unwrap();
        let t_nw = transfer_function_eh(0.1, c.omega_m, 0.0, c.h).unwrap();
        assert!(t.is_finite() && t > 0.0);
        // Without baryons both fits reduce to the same CDM form up to their fitting constants.
        assert_rel(t, t_nw, 0.05, "Ω_b = 0");
    }

    #[test]
    fn test_transfer_rejects_bad_baryons() {
        let c = cosmo();
        assert!(transfer_function_eh(0.1, c.omega_m, -0.01, c.h).is_err());
        assert!(transfer_function_eh(0.1, c.omega_m, 0.5, c.h).is_err());
        assert!(transfer_function_eh_wiggle(0.1, c.omega_m, 0.5, c.h).is_err());
    }

    #[test]
    fn test_sigma_reference() {
        let c = cosmo();
        // References integrate to k = 200/R like the library (tail < 1e-8).
        assert_rel(
            sigma_r(1.0, 0.0, &c).unwrap(),
            2.419_510_561_459,
            1e-7,
            "σ(1)",
        );
        assert_rel(sigma_r(8.0, 0.0, &c).unwrap(), 0.811, 1e-12, "σ(8)");
        // 1.0.0's quadrature stopped early and gave σ(30) 13% low.
        assert_rel(
            sigma_r(30.0, 0.0, &c).unwrap(),
            0.267_843_522_807,
            1e-7,
            "σ(30)",
        );
        assert_rel(
            sigma_r(8.0, 1.0, &c).unwrap(),
            0.492_739_396,
            1e-6,
            "σ(8, z=1)",
        );
    }

    #[test]
    fn test_sigma_small_radius_includes_high_k() {
        // R = 0.01 Mpc/h needs k ≫ 100 h/Mpc; 1.0.0 truncated at k = 100.
        let c = cosmo();
        let s_small = sigma_r(0.01, 0.0, &c).unwrap();
        let s_tiny = sigma_r(0.005, 0.0, &c).unwrap();
        assert!(s_tiny > s_small && s_small > sigma_r(0.1, 0.0, &c).unwrap());
    }

    #[test]
    fn test_linear_power_uses_w_growth() {
        // A wCDM cosmology must change P(k, z>0) through D(z).
        let lcdm = cosmo();
        let wcdm = Cosmology::new(
            0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -0.8, 0.0, 2.725,
        )
        .unwrap();
        let p_l = linear_power_spectrum(0.1, 1.0, &lcdm).unwrap();
        let p_w = linear_power_spectrum(0.1, 1.0, &wcdm).unwrap();
        assert!(
            (p_w / p_l - 1.0).abs() > 1e-3,
            "w0 had no effect: {p_l} vs {p_w}"
        );
        let d = growth_factor_w(1.0, &wcdm).unwrap();
        let p0 = linear_power_spectrum(0.1, 0.0, &wcdm).unwrap();
        assert_rel(p_w, p0 * d * d, 1e-12, "P(k,z) = P(k,0) D²");
    }

    #[test]
    fn test_distances_reference() {
        let c = cosmo();
        for (z, want) in [
            (0.5, 1_951.291_460),
            (1.0, 3_400.938_111),
            (3.0, 6_504.597_517),
            // 1.0.0 used 200 linear-z panels here and was 1.7% high.
            (1100.0, 13_866.675_102),
        ] {
            assert_rel(comoving_distance(z, &c).unwrap(), want, 1e-8, "χ(z)");
        }
    }

    #[test]
    fn test_times_reference() {
        let c = cosmo();
        assert_rel(
            age_of_universe(0.0, &c).unwrap(),
            13.790_728_12,
            1e-8,
            "age(0)",
        );
        assert_rel(
            age_of_universe(1.0, &c).unwrap(),
            5.840_778_25,
            1e-8,
            "age(1)",
        );
        assert_rel(
            lookback_time(1.0, &c).unwrap(),
            7.949_949_874,
            1e-8,
            "t_lb(1)",
        );
    }

    #[test]
    fn test_age_beyond_z2000() {
        // 1.0.0 returned 0 for z ≥ 2000.
        let c = cosmo();
        let t = age_of_universe(3000.0, &c).unwrap();
        assert_rel(t, 6.403e-5, 1e-3, "age(3000)");
        assert!(age_of_universe(1e5, &c).unwrap() > 0.0);
        assert!(age_of_universe(2500.0, &c).unwrap() > t);
    }

    #[test]
    fn test_growth_rate_negative_z() {
        // f must stay a centered derivative for −1 < z < 0 (1.0.0 clamped to z ≥ 0).
        let c = cosmo();
        let f = growth_rate(-0.5, &c).unwrap();
        let f0 = growth_rate(0.0, &c).unwrap();
        assert!(f > 0.0 && f < f0, "f(-0.5) = {f}, f(0) = {f0}");
        // Compare with a direct secant in ln a.
        let d = |z: f64| growth_factor_w(z, &c).unwrap().ln();
        let (z1, z2) = (-0.5005, -0.4995);
        let secant = -(d(z2) - d(z1)) / ((1.0f64 + z2).ln() - (1.0f64 + z1).ln());
        assert!((f - secant).abs() < 1e-5, "f={f}, secant={secant}");
    }

    #[test]
    fn test_redshift_minus_one_rejected() {
        let c = cosmo();
        assert!(growth_factor(-1.0, &c).is_err());
        assert!(growth_factor_w(-1.0, &c).is_err());
        assert!(hubble_parameter_ratio(-1.0, &c).is_err());
        assert!(dark_energy_eos(-1.0, &c).is_err());
        assert!(dark_energy_density_ratio(-1.0, &c).is_err());
        assert!(growth_rate(-1.0, &c).is_err());
    }

    #[test]
    fn test_halofit_reference() {
        let c = cosmo();
        for (k, z, want) in [
            (0.1, 0.0, 0.285_302_59),
            (1.0, 0.0, 18.563_606),
            (10.0, 0.0, 353.254_55),
            (0.1, 1.0, 0.108_116_53),
            (1.0, 1.0, 3.655_179_5),
            (10.0, 1.0, 78.865_284),
        ] {
            assert_rel(halofit_nl(k, z, &c).unwrap(), want, 1e-5, "Δ²_NL");
        }
    }

    #[test]
    fn test_halofit_nonlinear_scale_reference() {
        let c = cosmo();
        let amp = c.power_spectrum_amplitude();
        let table = GaussianMoments::new(&c, amp);
        match nonlinear_scale(&table).unwrap() {
            NonlinearScale::Found {
                r_nl,
                n_eff,
                curvature,
            } => {
                assert_rel(r_nl, 2.734_89, 1e-5, "R_nl");
                assert!((n_eff - (-1.753_183)).abs() < 1e-5, "n_eff = {n_eff}");
                assert!((curvature - 0.349_661).abs() < 1e-5, "C = {curvature}");
            }
            NonlinearScale::Linear => panic!("z = 0 must be nonlinear"),
        }
    }

    #[test]
    fn test_halofit_linear_limits() {
        let c = cosmo();
        // Large scales: Δ²_NL → Δ²_L
        let k: f64 = 0.005;
        let lin = k.powi(3) * linear_power_spectrum(k, 0.0, &c).unwrap()
            / (2.0 * std::f64::consts::PI.powi(2));
        assert_rel(halofit_nl(k, 0.0, &c).unwrap(), lin, 0.01, "Δ²_NL(k→0)");
        // Very high z: linear everywhere above 0.01 Mpc/h → exactly Δ²_L
        let z = 200.0;
        let lin = linear_power_spectrum(1.0, z, &c).unwrap() / (2.0 * std::f64::consts::PI.powi(2));
        assert_rel(halofit_nl(1.0, z, &c).unwrap(), lin, 1e-12, "Δ²_NL(z=200)");
    }

    #[test]
    fn test_isw_closed_form() {
        let c = cosmo();
        let isw = integrated_sachs_wolfe(0.0, 2.0, &c).unwrap();
        let d2 = growth_factor_w(2.0, &c).unwrap();
        assert_rel(isw, 2.0 * (1.0 - 3.0 * d2), 1e-12, "ISW");
        assert!(isw < 0.0, "ΛCDM potentials decay");
        // Additive over adjacent redshift ranges
        let a = integrated_sachs_wolfe(0.0, 1.0, &c).unwrap();
        let b = integrated_sachs_wolfe(1.0, 2.0, &c).unwrap();
        assert_rel(a + b, isw, 1e-12, "ISW additivity");
    }

    #[test]
    fn test_limber_normalized() {
        // C_l must scale as σ_8² (1.0.0 used an unnormalized P(k)).
        let c1 = cosmo();
        let c2 = Cosmology::new(
            0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 1.622, -1.0, 0.0, 2.725,
        )
        .unwrap();
        let cl1 = angular_power_spectrum_limber(100, 1.0, &c1).unwrap();
        let cl2 = angular_power_spectrum_limber(100, 1.0, &c2).unwrap();
        assert_rel(cl2 / cl1, 4.0, 1e-6, "C_l ∝ σ_8²");
    }

    #[test]
    fn test_limber_matches_direct_quadrature() {
        // Independent evaluation with comoving_distance() at each node.
        let c = cosmo();
        let (l, z_max) = (50_u32, 1.0);
        let chi_max = comoving_distance(z_max, &c).unwrap();
        // z = z_max t², dz = 2 z_max t dt, dχ = (c/H₀) dz / E
        let f = |t: f64| -> Result<f64, BrahmandaError> {
            if t == 0.0 {
                return Ok(0.0);
            }
            let z = z_max * t * t;
            let chi = comoving_distance(z, &c)?;
            let k_h = (f64::from(l) + 0.5) / chi / c.h;
            let p = linear_power_spectrum(k_h, z, &c)? / c.h.powi(3);
            let e = hubble_parameter_ratio(z, &c)?;
            Ok(p / (chi * chi) * C_KM_S / (100.0 * c.h) / e * 2.0 * z_max * t)
        };
        let direct = simpson(f, 0.0, 1.0, 800).unwrap() / (chi_max * chi_max);
        let cl = angular_power_spectrum_limber(l, z_max, &c).unwrap();
        assert_rel(cl, direct, 1e-6, "C_l");
    }

    #[test]
    fn test_simpson_helper_exact_for_cubics() {
        let v = simpson(|x| Ok(x * x * x - 2.0 * x + 1.0), 0.0, 2.0, 3).unwrap();
        assert!((v - 2.0).abs() < 1e-14, "∫₀² x³−2x+1 = 2, got {v}");
    }

    #[test]
    fn test_integrate_lnk_rejects_non_finite() {
        assert!(integrate_lnk(|_| f64::NAN, 0.0, 1.0, "test").is_err());
        let v = integrate_lnk(|u| u.exp(), 0.0, 2.0, "test").unwrap();
        assert!((v - (2.0f64.exp() - 1.0)).abs() < 1e-13);
    }

    #[test]
    fn test_sigma_quadrature_converged() {
        // Doubling the panel density must not change σ² beyond 1e-7.
        let c = cosmo();
        let tf = EhNoWiggle::new(c.omega_m, c.omega_b, c.h, c.t_cmb);
        for r in [0.01_f64, 1.0, 8.0, 30.0] {
            let hi = (KR_MAX / r).ln();
            let f = |u: f64| {
                let k = u.exp();
                let w = FilterFunction::TopHat.window(k * r);
                delta2_raw_k(k, u, c.n_s, &tf) * w * w
            };
            let n = ((hi - LN_K_MIN) * 2.0 * GL_PANELS_PER_EFOLD).ceil() as usize;
            let fine = hisab::calc::integral_gauss_legendre(f, LN_K_MIN, hi, n).unwrap();
            let used = sigma2_unnormalized(r, &c, FilterFunction::TopHat).unwrap();
            assert!(
                (used / fine - 1.0).abs() < 1e-7,
                "R={r}: {:e}",
                used / fine - 1.0
            );
        }
    }

    #[test]
    fn test_tophat_window_deriv() {
        // Against a central difference of the window, on both branches.
        for x in [1e-4_f64, 0.05, 0.0999, 0.1001, 0.5, 2.0, 7.0, 30.0] {
            let h = 1e-5 * x.max(1.0);
            let fd = (FilterFunction::TopHat.window(x + h) - FilterFunction::TopHat.window(x - h))
                / (2.0 * h);
            let d = tophat_window_deriv(x);
            assert!((d - fd).abs() < 1e-8, "x={x}: W'={d}, fd={fd}");
        }
    }

    #[test]
    fn test_sigma_log_slope() {
        // Matches a wide central difference (where quadrature noise is negligible)
        // and the same σ as sigma_r.
        let c = cosmo();
        for r in [0.5, 2.94, 8.0, 30.0] {
            let (s, slope) = sigma_and_log_slope(r, 0.0, &c).unwrap();
            assert_rel(s, sigma_r(r, 0.0, &c).unwrap(), 1e-14, "σ");
            let e = 0.02;
            let fd = (sigma_r(r * (1.0 + e), 0.0, &c).unwrap().ln()
                - sigma_r(r * (1.0 - e), 0.0, &c).unwrap().ln())
                / ((1.0 + e).ln() - (1.0 - e).ln());
            assert!(
                (slope - fd).abs() < 2e-4 * fd.abs(),
                "R={r}: {slope} vs {fd}"
            );
            assert!(slope < 0.0);
        }
    }

    #[test]
    fn test_age_infinite_for_pure_lambda() {
        let ds = Cosmology::new(0.7, 0.0, 0.0, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).unwrap();
        assert!(age_of_universe(0.0, &ds).is_err());
        // Milne (curvature only): a ∝ t, so the age is exactly 1/H₀.
        let milne = Cosmology::new(0.7, 0.0, 0.0, 1.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).unwrap();
        let t = age_of_universe(0.0, &milne).unwrap();
        let hubble_time = 1.0 / (milne.h0_si * GYR_S);
        assert_rel(t, hubble_time, 1e-10, "Milne age");
    }
}
