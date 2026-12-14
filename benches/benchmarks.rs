use std::hint::black_box;

use criterion::{Criterion, criterion_group, criterion_main};

use brahmanda::Cosmology;
use brahmanda::{cosmic_web, halo, morphology, power_spectrum};

// ── Pure functions (ns scale) ───────────────────────────────────────────────

fn bench_nfw_density(c: &mut Criterion) {
    c.bench_function("nfw_density", |b| {
        b.iter(|| halo::nfw_density(black_box(10.0), black_box(1e7), black_box(20.0)).unwrap())
    });
}

fn bench_sersic_profile(c: &mut Criterion) {
    c.bench_function("sersic_profile", |b| {
        b.iter(|| {
            morphology::sersic_profile(black_box(5.0), black_box(10.0), black_box(4.0)).unwrap()
        })
    });
}

fn bench_growth_factor(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("growth_factor", |b| {
        b.iter(|| power_spectrum::growth_factor(black_box(1.0), &cosmo).unwrap())
    });
}

fn bench_growth_factor_w(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("growth_factor_w", |b| {
        b.iter(|| power_spectrum::growth_factor_w(black_box(1.0), &cosmo).unwrap())
    });
}

fn bench_growth_rate(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("growth_rate", |b| {
        b.iter(|| power_spectrum::growth_rate(black_box(0.5), &cosmo).unwrap())
    });
}

fn bench_transfer_function(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("transfer_function_eh", |b| {
        b.iter(|| {
            power_spectrum::transfer_function_eh(
                black_box(0.1),
                black_box(cosmo.omega_m),
                black_box(cosmo.omega_b),
                black_box(cosmo.h),
            )
            .unwrap()
        })
    });
}

fn bench_transfer_function_wiggle(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("transfer_function_eh_wiggle", |b| {
        b.iter(|| {
            power_spectrum::transfer_function_eh_wiggle(
                black_box(0.1),
                black_box(cosmo.omega_m),
                black_box(cosmo.omega_b),
                black_box(cosmo.h),
            )
            .unwrap()
        })
    });
}

fn bench_halo_properties(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("HaloProperties::from_mass", |b| {
        b.iter(|| halo::HaloProperties::from_mass(black_box(1e12), &cosmo).unwrap())
    });
}

fn bench_classify_hessian(c: &mut Criterion) {
    c.bench_function("classify_hessian_morphology", |b| {
        b.iter(|| {
            cosmic_web::classify_hessian_morphology(black_box(&[-10.0, -8.0, 0.1]), black_box(0.5))
                .unwrap()
        })
    });
}

fn bench_minkowski(c: &mut Criterion) {
    c.bench_function("minkowski_functionals", |b| {
        b.iter(|| {
            cosmic_web::minkowski_functionals(black_box(1.0), black_box(1.0), black_box(0.5))
                .unwrap()
        })
    });
}

// ── Distances and times (µs scale) ─────────────────────────────────────────

fn bench_comoving_distance(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("comoving_distance", |b| {
        b.iter(|| power_spectrum::comoving_distance(black_box(1.0), &cosmo).unwrap())
    });
}

fn bench_lookback_time(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("lookback_time", |b| {
        b.iter(|| power_spectrum::lookback_time(black_box(1.0), &cosmo).unwrap())
    });
}

fn bench_age_of_universe(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("age_of_universe", |b| {
        b.iter(|| power_spectrum::age_of_universe(black_box(0.0), &cosmo).unwrap())
    });
}

fn bench_stellar_mass_density(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("stellar_mass_density", |b| {
        b.iter(|| morphology::stellar_mass_density(black_box(0.0), &cosmo).unwrap())
    });
}

// ── Power-spectrum integrals (µs–ms scale) ──────────────────────────────────

fn bench_power_spectrum_amplitude(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    c.bench_function("Cosmology::power_spectrum_amplitude (cold)", |b| {
        // Clone resets the cache, so every iteration pays for the integral.
        b.iter(|| black_box(cosmo.clone()).power_spectrum_amplitude())
    });
}

fn bench_linear_power_spectrum(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    let _ = cosmo.power_spectrum_amplitude();
    c.bench_function("linear_power_spectrum", |b| {
        b.iter(|| {
            power_spectrum::linear_power_spectrum(black_box(0.1), black_box(0.5), &cosmo).unwrap()
        })
    });
}

fn bench_sigma_r(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    let _ = cosmo.power_spectrum_amplitude();
    c.bench_function("sigma_r", |b| {
        b.iter(|| power_spectrum::sigma_r(black_box(8.0), black_box(0.0), &cosmo).unwrap())
    });
}

fn bench_slow_group(c: &mut Criterion) {
    let cosmo = Cosmology::planck2018();
    let _ = cosmo.power_spectrum_amplitude();
    let mut g = c.benchmark_group("slow");
    g.sample_size(10);
    g.bench_function("halofit_nl", |b| {
        b.iter(|| power_spectrum::halofit_nl(black_box(1.0), black_box(0.0), &cosmo).unwrap())
    });
    g.bench_function("angular_power_spectrum_limber", |b| {
        b.iter(|| {
            power_spectrum::angular_power_spectrum_limber(black_box(100), black_box(1.0), &cosmo)
                .unwrap()
        })
    });
    g.bench_function("integrated_sachs_wolfe", |b| {
        b.iter(|| {
            power_spectrum::integrated_sachs_wolfe(black_box(0.0), black_box(2.0), &cosmo).unwrap()
        })
    });
    g.bench_function("press_schechter_dndlnm", |b| {
        b.iter(|| halo::press_schechter_dndlnm(black_box(1e13), black_box(0.0), &cosmo).unwrap())
    });
    g.bench_function("tinker08_dndlnm", |b| {
        b.iter(|| halo::tinker08_dndlnm(black_box(1e13), black_box(0.0), &cosmo).unwrap())
    });
    g.bench_function("bias_tinker10", |b| {
        b.iter(|| halo::bias_tinker10(black_box(1e13), black_box(0.0), &cosmo).unwrap())
    });
    g.bench_function("void_abundance_svdw", |b| {
        b.iter(|| cosmic_web::void_abundance_svdw(black_box(10.0), black_box(0.0), &cosmo).unwrap())
    });
    g.bench_function("sham_stellar_mass", |b| {
        b.iter(|| {
            halo::sham_stellar_mass(black_box(1e12), 0.0, 10.65, 4.5e-3, -1.2, &cosmo).unwrap()
        })
    });
    g.finish();
}

criterion_group!(
    benches,
    bench_nfw_density,
    bench_sersic_profile,
    bench_growth_factor,
    bench_growth_factor_w,
    bench_growth_rate,
    bench_transfer_function,
    bench_transfer_function_wiggle,
    bench_halo_properties,
    bench_classify_hessian,
    bench_minkowski,
    bench_comoving_distance,
    bench_lookback_time,
    bench_age_of_universe,
    bench_stellar_mass_density,
    bench_power_spectrum_amplitude,
    bench_linear_power_spectrum,
    bench_sigma_r,
    bench_slow_group,
);
criterion_main!(benches);
