//! Physical invariant tests — monotonicity, bounds, scaling relations.

use brahmanda::Cosmology;
use brahmanda::cosmic_web;
use brahmanda::halo;
use brahmanda::morphology;
use brahmanda::power_spectrum;

fn cosmo() -> Cosmology {
    Cosmology::planck2018()
}

#[test]
fn nfw_enclosed_mass_monotonic() {
    let rho_s = 1e7;
    let r_s = 20.0;
    let radii = [1.0, 5.0, 10.0, 50.0, 100.0, 500.0];
    let masses: Vec<f64> = radii
        .iter()
        .map(|&r| halo::nfw_enclosed_mass(r, rho_s, r_s).unwrap())
        .collect();
    for i in 1..masses.len() {
        assert!(
            masses[i] > masses[i - 1],
            "enclosed mass not monotonic: M({})={} <= M({})={}",
            radii[i],
            masses[i],
            radii[i - 1],
            masses[i - 1]
        );
    }
}

#[test]
fn nfw_density_monotonic_decreasing() {
    let rho_s = 1e7;
    let r_s = 20.0;
    let radii = [1.0, 5.0, 10.0, 50.0, 100.0, 500.0];
    let densities: Vec<f64> = radii
        .iter()
        .map(|&r| halo::nfw_density(r, rho_s, r_s).unwrap())
        .collect();
    for i in 1..densities.len() {
        assert!(
            densities[i] < densities[i - 1],
            "NFW density not decreasing: rho({})={} >= rho({})={}",
            radii[i],
            densities[i],
            radii[i - 1],
            densities[i - 1]
        );
    }
}

#[test]
fn growth_factor_monotonically_decreasing_with_z() {
    let c = cosmo();
    let redshifts = [0.0, 0.1, 0.5, 1.0, 2.0, 5.0, 10.0, 50.0];
    let growths: Vec<f64> = redshifts
        .iter()
        .map(|&z| power_spectrum::growth_factor(z, &c).unwrap())
        .collect();
    for i in 1..growths.len() {
        assert!(
            growths[i] < growths[i - 1],
            "growth factor not decreasing: D(z={})={} >= D(z={})={}",
            redshifts[i],
            growths[i],
            redshifts[i - 1],
            growths[i - 1]
        );
    }
}

#[test]
fn growth_factor_bounded() {
    let c = cosmo();
    let d0 = power_spectrum::growth_factor(0.0, &c).unwrap();
    assert!((d0 - 1.0).abs() < 1e-10);

    for z in [0.0, 1.0, 10.0, 100.0] {
        let d = power_spectrum::growth_factor(z, &c).unwrap();
        assert!(d > 0.0, "growth factor negative at z={z}: {d}");
    }
}

#[test]
fn sigma_r_scales_with_radius() {
    let c = cosmo();
    let s_small = power_spectrum::sigma_r(2.0, 0.0, &c).unwrap();
    let s_8 = power_spectrum::sigma_r(8.0, 0.0, &c).unwrap();
    let s_large = power_spectrum::sigma_r(32.0, 0.0, &c).unwrap();
    assert!(s_small > s_8, "sigma(2) > sigma(8)");
    assert!(s_8 > s_large, "sigma(8) > sigma(32)");
}

#[test]
fn sigma_r_decreases_with_redshift() {
    let c = cosmo();
    let radii = [2.0, 8.0, 32.0];
    for &r in &radii {
        let s0 = power_spectrum::sigma_r(r, 0.0, &c).unwrap();
        let s1 = power_spectrum::sigma_r(r, 1.0, &c).unwrap();
        let s3 = power_spectrum::sigma_r(r, 3.0, &c).unwrap();
        assert!(s0 > s1, "sigma({r}, z=0) > sigma({r}, z=1)");
        assert!(s1 > s3, "sigma({r}, z=1) > sigma({r}, z=3)");
    }
}

#[test]
fn virial_radius_increases_with_mass() {
    let c = cosmo();
    let masses = [1e8, 1e10, 1e12, 1e14, 1e15];
    let radii: Vec<f64> = masses
        .iter()
        .map(|&m| halo::virial_radius(m, &c).unwrap())
        .collect();
    for i in 1..radii.len() {
        assert!(
            radii[i] > radii[i - 1],
            "virial radius not increasing: R({})={} <= R({})={}",
            masses[i],
            radii[i],
            masses[i - 1],
            radii[i - 1]
        );
    }
}

#[test]
fn concentration_decreases_with_mass() {
    let c = cosmo();
    let masses = [1e10, 1e12, 1e14, 1e15];
    let concs: Vec<f64> = masses
        .iter()
        .map(|&m| halo::concentration_dutton_maccio(m, &c).unwrap())
        .collect();
    for i in 1..concs.len() {
        assert!(
            concs[i] < concs[i - 1],
            "concentration not decreasing: c({})={} >= c({})={}",
            masses[i],
            concs[i],
            masses[i - 1],
            concs[i - 1]
        );
    }
}

#[test]
fn sersic_profile_at_r_e_is_unity() {
    for n in [0.5, 1.0, 2.0, 4.0, 8.0] {
        let i = morphology::sersic_profile(10.0, 10.0, n).unwrap();
        assert!(
            (i - 1.0).abs() < 0.05,
            "Sersic at R_e for n={n}: got {i}, expected ~1.0"
        );
    }
}

#[test]
fn transfer_function_bounded() {
    let ks = [0.001, 0.01, 0.1, 1.0, 10.0];
    for &k in &ks {
        let t = power_spectrum::transfer_function_eh(k, 0.315, 0.049, 0.674).unwrap();
        assert!(t > 0.0 && t <= 1.01, "T(k={k}) = {t}, expected (0, 1]");
    }
}

#[test]
fn correlation_function_at_r0_is_unity() {
    for gamma in [1.0, 1.5, 1.8, 2.0, 3.0] {
        let xi = cosmic_web::two_point_correlation_power_law(5.0, 5.0, gamma).unwrap();
        assert!((xi - 1.0).abs() < 1e-10, "xi(r0) for gamma={gamma}: {xi}");
    }
}

#[test]
fn void_radius_scales_as_cube_root() {
    let r1 = cosmic_web::void_radius_mpc(1000.0).unwrap();
    let r2 = cosmic_web::void_radius_mpc(2000.0).unwrap();
    let ratio = r2 / r1;
    let expected = 2.0_f64.cbrt();
    assert!(
        (ratio - expected).abs() < 1e-6,
        "void radius scaling: {ratio}, expected {expected}"
    );
}

#[test]
fn comoving_distance_planck_z1() {
    let c = cosmo();
    let chi = power_spectrum::comoving_distance(1.0, &c).unwrap();
    assert!(
        (chi - 3364.0).abs() / 3364.0 < 0.05,
        "chi(z=1) = {chi}, expected ~3364 Mpc"
    );
}

#[test]
fn luminosity_distance_z1() {
    let c = cosmo();
    let dl = power_spectrum::luminosity_distance(1.0, &c).unwrap();
    assert!(
        (dl - 6728.0).abs() / 6728.0 < 0.05,
        "d_L(z=1) = {dl}, expected ~6728 Mpc"
    );
}

#[test]
fn nfw_circular_velocity_mw() {
    let c = cosmo();
    let halo = halo::HaloProperties::from_mass(1e12, &c).unwrap();
    let conc = halo.concentration;
    let r_s = halo.r_s_kpc;
    let g_c = (1.0 + conc).ln() - conc / (1.0 + conc);
    let rho_s = halo.m_vir_msun / (4.0 * std::f64::consts::PI * r_s.powi(3) * g_c);
    let v = halo::nfw_circular_velocity(8.0, rho_s, r_s).unwrap();
    assert!(
        v > 100.0 && v < 400.0,
        "MW v_c at 8 kpc: {v} km/s, expected ~220"
    );
}

#[test]
fn press_schechter_value_range() {
    let c = cosmo();
    let n = halo::press_schechter_dndlnm(1e12, 0.0, &c).unwrap();
    assert!(n > 1e-6 && n < 1.0, "PS dn/dlnM(10^12, z=0) = {n}");
}

#[test]
fn sfr_density_z0_value() {
    let sfr = morphology::sfr_density_madau_dickinson(0.0).unwrap();
    assert!(
        (sfr - 0.015).abs() / 0.015 < 0.3,
        "rho_SFR(z=0) = {sfr}, expected ~0.015"
    );
}

// -- 1.0.1 invariants --

#[test]
fn sigma_r_strictly_decreasing_in_radius() {
    let c = cosmo();
    let radii = [0.05, 0.2, 1.0, 4.0, 8.0, 16.0, 32.0, 64.0, 128.0];
    let s: Vec<f64> = radii
        .iter()
        .map(|&r| power_spectrum::sigma_r(r, 0.0, &c).unwrap())
        .collect();
    for i in 1..s.len() {
        assert!(
            s[i] < s[i - 1],
            "σ({}) = {} ≥ σ({}) = {}",
            radii[i],
            s[i],
            radii[i - 1],
            s[i - 1]
        );
    }
}

#[test]
fn sigma_r_scales_with_growth() {
    let c = cosmo();
    for z in [0.5, 1.0, 3.0] {
        let d = power_spectrum::growth_factor_w(z, &c).unwrap();
        for r in [1.0, 8.0, 30.0] {
            let s0 = power_spectrum::sigma_r(r, 0.0, &c).unwrap();
            let sz = power_spectrum::sigma_r(r, z, &c).unwrap();
            assert!(
                (sz / (s0 * d) - 1.0).abs() < 1e-12,
                "σ({r}, {z}) ≠ σ({r}, 0) D({z})"
            );
        }
    }
}

#[test]
fn halofit_exceeds_linear_on_small_scales() {
    // Nonlinear collapse boosts power above k_nl, and Δ²_NL grows with k.
    let c = cosmo();
    let two_pi2 = 2.0 * std::f64::consts::PI.powi(2);
    let mut prev = 0.0;
    for k in [0.3, 0.5, 1.0, 3.0, 10.0] {
        let nl = power_spectrum::halofit_nl(k, 0.0, &c).unwrap();
        let lin = k.powi(3) * power_spectrum::linear_power_spectrum(k, 0.0, &c).unwrap() / two_pi2;
        assert!(nl > lin, "k={k}: Δ²_NL = {nl} ≤ Δ²_L = {lin}");
        assert!(nl > prev);
        prev = nl;
    }
    // Clustering grows with time
    assert!(
        power_spectrum::halofit_nl(1.0, 0.0, &c).unwrap()
            > power_spectrum::halofit_nl(1.0, 1.0, &c).unwrap()
    );
}

#[test]
fn age_plus_lookback_constant_wcdm() {
    // Holds for any background, including CPL dark energy and curvature.
    let c = Cosmology::new(0.7, 0.3, 0.045, 0.02, 8e-5, 0.96, 0.8, -0.9, 0.2, 2.725).unwrap();
    let t0 = power_spectrum::age_of_universe(0.0, &c).unwrap();
    for z in [0.1, 0.5, 2.0, 10.0] {
        let sum = power_spectrum::age_of_universe(z, &c).unwrap()
            + power_spectrum::lookback_time(z, &c).unwrap();
        assert!((sum / t0 - 1.0).abs() < 1e-8, "z={z}: {sum} vs {t0}");
    }
}

#[test]
fn etherington_distance_duality() {
    let c = cosmo();
    for z in [0.1, 1.0, 5.0, 1100.0] {
        let dl = power_spectrum::luminosity_distance(z, &c).unwrap();
        let da = power_spectrum::angular_diameter_distance(z, &c).unwrap();
        assert!((dl / da / (1.0 + z).powi(2) - 1.0).abs() < 1e-12);
    }
}

#[test]
fn isw_zero_in_einstein_de_sitter() {
    // D ∝ a exactly when Ω_m = 1, so potentials are constant.
    let eds = Cosmology::new(0.7, 1.0, 0.05, 0.0, 0.0, 0.96, 0.8, -1.0, 0.0, 2.725).unwrap();
    let isw = power_spectrum::integrated_sachs_wolfe(0.0, 5.0, &eds).unwrap();
    assert!(isw.abs() < 1e-12, "EdS ISW = {isw}");
}

#[test]
fn mass_functions_ordered_at_cluster_scale() {
    // Sheth-Tormen and Tinker08 both exceed Press-Schechter for rare halos.
    let c = cosmo();
    let ps = halo::press_schechter_dndlnm(1e15, 0.0, &c).unwrap();
    let st = halo::sheth_tormen_dndlnm(1e15, 0.0, &c).unwrap();
    let t08 = halo::tinker08_dndlnm(1e15, 0.0, &c).unwrap();
    assert!(st > ps && t08 > ps, "PS={ps:e} ST={st:e} T08={t08:e}");
}

#[test]
fn press_schechter_mass_conservation() {
    // Changing variables from ln M to ν, ∫ (M/ρ̄) dn/dlnM dlnM over
    // [M₁, M₂] must equal ∫ f(ν) dlnν = erf(ν₂/√2) − erf(ν₁/√2) for
    // Press-Schechter. This checks the |dlnσ/dlnM| Jacobian exactly.
    let c = cosmo();
    let rho_m = c.omega_m * c.rho_crit * brahmanda::constants::MPC_M.powi(3)
        / brahmanda::constants::M_SUN
        / c.h.powi(3);
    let (lo, hi, n) = (8.0_f64, 16.0_f64, 320);
    let h = (hi - lo) / n as f64;
    let mut total = 0.0;
    for i in 0..=n {
        let m = 10f64.powf(lo + i as f64 * h);
        let w = if i == 0 || i == n {
            1.0
        } else if i % 2 == 1 {
            4.0
        } else {
            2.0
        };
        total += w * m / rho_m * halo::press_schechter_dndlnm(m, 0.0, &c).unwrap();
    }
    total *= h / 3.0 * std::f64::consts::LN_10;

    // erf(ν/√2) = 1 − 2 V₀(ν), with V₀ the Minkowski volume fraction.
    let v0 = |m: f64| {
        let nu = halo::peak_height(m, 0.0, &c).unwrap();
        cosmic_web::minkowski_functionals(nu, 1.0, 1.0).unwrap().0
    };
    let expected = 2.0 * (v0(10f64.powf(lo)) - v0(10f64.powf(hi)));
    assert!(
        (total / expected - 1.0).abs() < 1e-5,
        "∫ f dlnν = {total}, expected {expected}"
    );
}

#[test]
fn minkowski_parity() {
    for nu in [0.3, 1.0, 2.5] {
        let (a0, a1, a2, a3) = cosmic_web::minkowski_functionals(nu, 1.0, 0.4).unwrap();
        let (b0, b1, b2, b3) = cosmic_web::minkowski_functionals(-nu, 1.0, 0.4).unwrap();
        assert!((a0 + b0 - 1.0).abs() < 1e-15, "V₀(ν) + V₀(−ν) = 1");
        assert!((a1 - b1).abs() < 1e-18, "V₁ even");
        assert!((a2 + b2).abs() < 1e-18, "V₂ odd");
        assert!((a3 - b3).abs() < 1e-18, "V₃ even");
    }
}

#[test]
fn void_volume_fraction_below_unity() {
    // The excursion set conserves Lagrangian volume: ∫ V(r_L) dn/dln r dln r
    // over 1–60 Mpc/h (Eulerian) must be a fraction of space. The Eulerian
    // volume, 1.7³ times larger, exceeds 1: a known property of SvdW.
    let c = cosmo();
    let expansion3 = cosmic_web::VOID_EXPANSION.powi(3);
    let (lo, hi, n) = (0.0_f64, 60.0_f64.ln(), 120);
    let h = (hi - lo) / n as f64;
    let mut frac = 0.0;
    for i in 0..=n {
        let r = (lo + i as f64 * h).exp();
        let w = if i == 0 || i == n { 0.5 } else { 1.0 };
        let v = 4.0 / 3.0 * std::f64::consts::PI * r.powi(3);
        frac += w * v / expansion3 * cosmic_web::void_abundance_svdw(r, 0.0, &c).unwrap();
    }
    frac *= h;
    assert!(
        frac > 0.01 && frac < 1.0,
        "Lagrangian void volume fraction = {frac}"
    );
}
