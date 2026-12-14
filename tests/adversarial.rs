//! Adversarial input tests — NaN, Inf, edge cases.

use brahmanda::Cosmology;
use brahmanda::cosmic_web;
use brahmanda::halo::{self, HaloProperties};
use brahmanda::morphology;
use brahmanda::power_spectrum;

fn cosmo() -> Cosmology {
    Cosmology::planck2018()
}

const POISON: [f64; 3] = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY];

// -- morphology --

#[test]
fn sersic_nan_inf() {
    for &bad in &POISON {
        assert!(morphology::sersic_profile(bad, 1.0, 4.0).is_err());
        assert!(morphology::sersic_profile(1.0, bad, 4.0).is_err());
        assert!(morphology::sersic_profile(1.0, 1.0, bad).is_err());
    }
}

#[test]
fn sersic_zero_and_negative() {
    assert!(morphology::sersic_profile(1.0, 0.0, 4.0).is_err());
    assert!(morphology::sersic_profile(1.0, -1.0, 4.0).is_err());
    assert!(morphology::sersic_profile(1.0, 1.0, 0.0).is_err());
    assert!(morphology::sersic_profile(1.0, 1.0, -1.0).is_err());
}

#[test]
fn sersic_r_zero_ok() {
    // Central intensity I(0)/I_e = e^{b_n}; b_4 ≈ 7.669.
    let i0 = morphology::sersic_profile(0.0, 1.0, 4.0).unwrap();
    assert!(
        (i0.ln() - 7.669_249).abs() < 1e-5,
        "ln I(0)/I_e = {}",
        i0.ln()
    );
}

#[test]
fn faber_jackson_nan_inf() {
    for &bad in &POISON {
        assert!(morphology::faber_jackson_ratio(bad, 200.0).is_err());
        assert!(morphology::faber_jackson_ratio(200.0, bad).is_err());
    }
}

#[test]
fn faber_jackson_zero_negative() {
    assert!(morphology::faber_jackson_ratio(0.0, 200.0).is_err());
    assert!(morphology::faber_jackson_ratio(200.0, 0.0).is_err());
    assert!(morphology::faber_jackson_ratio(-1.0, 200.0).is_err());
}

#[test]
fn tully_fisher_nan_inf() {
    for &bad in &POISON {
        assert!(morphology::tully_fisher_ratio(bad, 150.0, 4.0).is_err());
        assert!(morphology::tully_fisher_ratio(150.0, bad, 4.0).is_err());
        assert!(morphology::tully_fisher_ratio(150.0, 150.0, bad).is_err());
    }
}

// -- halo --

#[test]
fn nfw_density_nan_inf() {
    for &bad in &POISON {
        assert!(halo::nfw_density(bad, 1e7, 20.0).is_err());
        assert!(halo::nfw_density(10.0, bad, 20.0).is_err());
        assert!(halo::nfw_density(10.0, 1e7, bad).is_err());
    }
}

#[test]
fn nfw_density_zero_negative() {
    assert!(halo::nfw_density(0.0, 1e7, 20.0).is_err());
    assert!(halo::nfw_density(10.0, 0.0, 20.0).is_err());
    assert!(halo::nfw_density(10.0, 1e7, 0.0).is_err());
    assert!(halo::nfw_density(-5.0, 1e7, 20.0).is_err());
}

#[test]
fn nfw_enclosed_mass_nan_inf() {
    for &bad in &POISON {
        assert!(halo::nfw_enclosed_mass(bad, 1e7, 20.0).is_err());
        assert!(halo::nfw_enclosed_mass(10.0, bad, 20.0).is_err());
        assert!(halo::nfw_enclosed_mass(10.0, 1e7, bad).is_err());
    }
}

#[test]
fn nfw_circular_velocity_nan_inf() {
    for &bad in &POISON {
        assert!(halo::nfw_circular_velocity(bad, 1e7, 20.0).is_err());
        assert!(halo::nfw_circular_velocity(10.0, bad, 20.0).is_err());
        assert!(halo::nfw_circular_velocity(10.0, 1e7, bad).is_err());
    }
}

#[test]
fn virial_radius_nan_inf() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(halo::virial_radius(bad, &c).is_err());
    }
    assert!(halo::virial_radius(0.0, &c).is_err());
    assert!(halo::virial_radius(-1e12, &c).is_err());
}

#[test]
fn concentration_nan_inf() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(halo::concentration_dutton_maccio(bad, &c).is_err());
    }
    assert!(halo::concentration_dutton_maccio(0.0, &c).is_err());
    assert!(halo::concentration_dutton_maccio(-1e12, &c).is_err());
}

#[test]
fn halo_properties_nan_inf() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(HaloProperties::from_mass(bad, &c).is_err());
    }
}

// -- cosmic_web --

#[test]
fn classify_web_nan_inf() {
    for &bad in &POISON {
        assert!(cosmic_web::classify_web_environment(&[bad, 1.0, 0.5], 0.0).is_err());
        assert!(cosmic_web::classify_web_environment(&[1.0, 1.0, 0.5], bad).is_err());
    }
}

#[test]
fn density_contrast_nan_inf() {
    for &bad in &POISON {
        assert!(cosmic_web::density_contrast(bad, 1.0).is_err());
        assert!(cosmic_web::density_contrast(1.0, bad).is_err());
    }
    assert!(cosmic_web::density_contrast(1.0, 0.0).is_err());
    assert!(cosmic_web::density_contrast(1.0, -1.0).is_err());
}

#[test]
fn void_radius_nan_inf() {
    for &bad in &POISON {
        assert!(cosmic_web::void_radius_mpc(bad).is_err());
    }
    assert!(cosmic_web::void_radius_mpc(0.0).is_err());
    assert!(cosmic_web::void_radius_mpc(-100.0).is_err());
}

#[test]
fn two_point_correlation_nan_inf() {
    for &bad in &POISON {
        assert!(cosmic_web::two_point_correlation_power_law(bad, 5.0, 1.8).is_err());
        assert!(cosmic_web::two_point_correlation_power_law(5.0, bad, 1.8).is_err());
        assert!(cosmic_web::two_point_correlation_power_law(5.0, 5.0, bad).is_err());
    }
}

// -- power_spectrum --

#[test]
fn transfer_function_nan_inf() {
    for &bad in &POISON {
        assert!(power_spectrum::transfer_function_eh(bad, 0.315, 0.049, 0.674).is_err());
        assert!(power_spectrum::transfer_function_eh(0.1, bad, 0.049, 0.674).is_err());
        assert!(power_spectrum::transfer_function_eh(0.1, 0.315, bad, 0.674).is_err());
        assert!(power_spectrum::transfer_function_eh(0.1, 0.315, 0.049, bad).is_err());
    }
}

#[test]
fn transfer_function_zero_negative() {
    assert!(power_spectrum::transfer_function_eh(0.0, 0.315, 0.049, 0.674).is_err());
    assert!(power_spectrum::transfer_function_eh(-1.0, 0.315, 0.049, 0.674).is_err());
    assert!(power_spectrum::transfer_function_eh(0.1, 0.0, 0.049, 0.674).is_err());
    assert!(power_spectrum::transfer_function_eh(0.1, 0.315, 0.049, 0.0).is_err());
}

#[test]
fn primordial_power_nan_inf() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(power_spectrum::primordial_power(bad, &c).is_err());
    }
    assert!(power_spectrum::primordial_power(0.0, &c).is_err());
    assert!(power_spectrum::primordial_power(-1.0, &c).is_err());
}

#[test]
fn growth_factor_nan_inf() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(power_spectrum::growth_factor(bad, &c).is_err());
    }
    assert!(power_spectrum::growth_factor(-2.0, &c).is_err());
}

#[test]
fn sigma_r_nan_inf() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(power_spectrum::sigma_r(bad, 0.0, &c).is_err());
    }
    assert!(power_spectrum::sigma_r(0.0, 0.0, &c).is_err());
    assert!(power_spectrum::sigma_r(-1.0, 0.0, &c).is_err());
}

// -- extreme but valid inputs --

#[test]
fn extreme_halo_masses() {
    let c = cosmo();
    let dwarf = HaloProperties::from_mass(1e8, &c).unwrap();
    assert!(dwarf.r_vir_kpc > 0.0);
    assert!(dwarf.concentration > 0.0);

    let cluster = HaloProperties::from_mass(1e15, &c).unwrap();
    assert!(cluster.r_vir_kpc > dwarf.r_vir_kpc);
    assert!(cluster.concentration > 0.0);
}

#[test]
fn extreme_sersic_indices() {
    let i_low = morphology::sersic_profile(1.0, 1.0, 0.5).unwrap();
    assert!(i_low.is_finite());

    let i_high = morphology::sersic_profile(1.0, 1.0, 10.0).unwrap();
    assert!(i_high.is_finite());
}

#[test]
fn growth_factor_boundary() {
    // a = 1/(1+z) diverges at z = −1: rejected as an invalid input, not a
    // computation error.
    let c = cosmo();
    for f in [
        power_spectrum::growth_factor,
        power_spectrum::growth_factor_w,
        power_spectrum::growth_rate,
        power_spectrum::hubble_parameter_ratio,
    ] {
        assert!(matches!(
            f(-1.0, &c),
            Err(brahmanda::BrahmandaError::InvalidStructure(_))
        ));
    }
    assert!(power_spectrum::growth_factor(-0.999, &c).is_ok());
}

#[test]
fn very_high_redshift() {
    let c = cosmo();
    let d = power_spectrum::growth_factor(100.0, &c).unwrap();
    assert!(d > 0.0 && d < 0.1, "growth factor at z=100: {d}");
}

// -- 1.0.1: cosmology construction and deserialization --

#[test]
fn cosmology_new_rejects_poison_in_every_parameter() {
    let good = [
        0.674, 0.315, 0.049, 0.0, 9.14e-5, 0.965, 0.811, -1.0, 0.0, 2.725,
    ];
    let build =
        |p: [f64; 10]| Cosmology::new(p[0], p[1], p[2], p[3], p[4], p[5], p[6], p[7], p[8], p[9]);
    assert!(build(good).is_ok());
    for i in 0..10 {
        for &bad in &POISON {
            let mut p = good;
            p[i] = bad;
            assert!(build(p).is_err(), "parameter {i} = {bad} accepted");
        }
    }
    let mut p = good;
    p[4] = -1e-6; // Ω_r < 0
    assert!(build(p).is_err());
}

#[test]
fn cosmology_deserialize_rejects_invalid() {
    let base = r#"{"h":0.7,"omega_m":0.3,"omega_b":0.04,"omega_k":0.0,"omega_r":0.0,"n_s":0.96,"sigma_8":0.8,"w0":-1.0,"wa":0.0,"t_cmb":2.7}"#;
    assert!(serde_json::from_str::<Cosmology>(base).is_ok());
    for (field, bad) in [
        ("\"h\":0.7", "\"h\":-0.7"),
        ("\"omega_b\":0.04", "\"omega_b\":0.5"),
        ("\"sigma_8\":0.8", "\"sigma_8\":0.0"),
        ("\"t_cmb\":2.7", "\"t_cmb\":-2.7"),
        ("\"omega_r\":0.0", "\"omega_r\":-0.1"),
    ] {
        let json = base.replace(field, bad);
        assert!(serde_json::from_str::<Cosmology>(&json).is_err(), "{json}");
    }
    // Missing primary field
    let json = base.replace(",\"t_cmb\":2.7", "");
    assert!(serde_json::from_str::<Cosmology>(&json).is_err());
}

// -- 1.0.1: matter-free (de Sitter) background --

#[test]
fn no_matter_fails_fast_for_power_spectrum() {
    // Ω_m = 0 is a valid background but has no P(k). Every P(k)-based
    // function must return an error (1.0.0 silently used A_s = 1).
    let ds = Cosmology::new(0.7, 0.0, 0.0, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.7).unwrap();
    assert!(ds.power_spectrum_amplitude().is_nan());
    assert!(power_spectrum::sigma_r(8.0, 0.0, &ds).is_err());
    assert!(power_spectrum::linear_power_spectrum(0.1, 0.0, &ds).is_err());
    assert!(power_spectrum::halofit_nl(0.1, 0.0, &ds).is_err());
    assert!(power_spectrum::angular_power_spectrum_limber(10, 1.0, &ds).is_err());
    assert!(halo::press_schechter_dndlnm(1e12, 0.0, &ds).is_err());
    assert!(cosmic_web::void_abundance_svdw(10.0, 0.0, &ds).is_err());
    // Distances do not need matter: χ = (c/H₀) z in de Sitter.
    let chi = power_spectrum::comoving_distance(1.0, &ds).unwrap();
    let c_over_h0 = 299_792.458 / 70.0;
    assert!((chi / c_over_h0 - 1.0).abs() < 1e-12, "χ = {chi}");
}

// -- 1.0.1: functions rewritten or newly validated --

#[test]
fn integrals_reject_poison() {
    let c = cosmo();
    for &bad in &POISON {
        assert!(power_spectrum::halofit_nl(bad, 0.0, &c).is_err());
        assert!(power_spectrum::halofit_nl(1.0, bad, &c).is_err());
        assert!(power_spectrum::linear_power_spectrum(0.1, bad, &c).is_err());
        assert!(power_spectrum::sigma_r(8.0, bad, &c).is_err());
        assert!(power_spectrum::comoving_distance(bad, &c).is_err());
        assert!(power_spectrum::age_of_universe(bad, &c).is_err());
        assert!(power_spectrum::lookback_time(bad, &c).is_err());
        assert!(power_spectrum::integrated_sachs_wolfe(bad, 2.0, &c).is_err());
        assert!(power_spectrum::integrated_sachs_wolfe(0.0, bad, &c).is_err());
        assert!(power_spectrum::angular_power_spectrum_limber(10, bad, &c).is_err());
        assert!(halo::tinker08_dndlnm(bad, 0.0, &c).is_err());
        assert!(halo::sheth_tormen_dndlnm(1e12, bad, &c).is_err());
        assert!(halo::bias_tinker10(bad, 0.0, &c).is_err());
        assert!(cosmic_web::void_abundance_svdw(bad, 0.0, &c).is_err());
        assert!(cosmic_web::void_abundance_svdw(10.0, bad, &c).is_err());
        assert!(cosmic_web::minkowski_functionals(bad, 1.0, 0.5).is_err());
        assert!(cosmic_web::classify_hessian_morphology(&[bad, 1.0, 1.0], 0.5).is_err());
        assert!(halo::sham_stellar_mass(1e12, 0.0, 10.65, bad, -1.2, &c).is_err());
        assert!(halo::sham_stellar_mass(1e12, 0.0, 10.65, 4.5e-3, bad, &c).is_err());
        assert!(morphology::stellar_mass_density(bad, &c).is_err());
    }
}

#[test]
fn extreme_redshifts_stay_finite() {
    let c = cosmo();
    let chi = power_spectrum::comoving_distance(1e4, &c).unwrap();
    assert!(chi > 13_000.0 && chi < 15_000.0, "χ(1e4) = {chi}");
    let t = power_spectrum::age_of_universe(1e6, &c).unwrap();
    assert!(t > 0.0 && t < 1e-8, "age(1e6) = {t} Gyr");
    let d = power_spectrum::halofit_nl(1.0, 1000.0, &c).unwrap();
    assert!(d.is_finite() && d > 0.0);
    // Mildly negative z (future) is within the CPT92 fit's domain. Below
    // z ≈ −0.55 (Ω_m(z) < 0.04) the fit breaks down; see growth_rate docs.
    let f = power_spectrum::growth_rate(-0.4, &c).unwrap();
    assert!(f.is_finite() && f > 0.0 && f < 0.5, "f(-0.4) = {f}");
    assert!(power_spectrum::growth_rate(-0.9, &c).unwrap().is_finite());
}

#[test]
fn sharp_k_sigma_converges() {
    // The sharp-k window must not be evaluated at its own cutoff, where
    // rounding makes it 0 and adaptive quadrature cannot converge.
    let c = cosmo();
    for r in [0.1, 1.0, 8.0, 100.0] {
        let s = power_spectrum::sigma_r_filter(r, 0.0, &c, brahmanda::FilterFunction::SharpK);
        assert!(s.is_ok(), "R = {r}: {s:?}");
    }
    let s = power_spectrum::sigma_r_filter(1e5, 0.0, &c, brahmanda::FilterFunction::SharpK);
    assert_eq!(s.unwrap(), 0.0, "1/R below k_min");
}
