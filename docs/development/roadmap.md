# Brahmanda Roadmap

> **The port to Cyrius is done** (M0 to M7, 2026-12-21 to 2026-12-22, released as 2.0.0), and so are its audit (2.0.1) and the first two bridges (2.1.0). 1.0.1 is the final Rust release;
> it stays on crates.io and receives no new features. The plan of record is [`brahmanda-port-plan.md`](brahmanda-port-plan.md), and the state
> is in [`state.md`](state.md). Nothing from P7 on is in the port (D17): each item lands afterwards with its own ADR, golden rows and
> benchmark numbers.

## 2.0.0 — the Cyrius port (complete)

Everything 1.0.1 does, accurate by two gates ([ADR 004](../adr/004-two-gates-truth-and-bits.md)), f64 only.

| Milestone | Content |
|---|---|
| M0 | Scaffold, the oracle (truth, model, `__float128` integrations), probes P1–P7 |
| M1 | Foundation: math, special functions, constants, errors, logging, JSON |
| M2 | Cosmology and background: expansion, growth, distances, times |
| M3 | Linear power: transfer functions, P(k), σ(R), A_s |
| M4 | Halos: NFW, mass functions, biases, accretion, abundance matching |
| M5 | The cosmic web and galaxies |
| M6 | Nonlinear and angular: Halofit, Limber C_l, Sachs-Wolfe |
| M7 | Release |

Three items of the old lists are part of the port itself: adversarial inputs (every milestone's range-edge rows and fuzzers, in place of
`proptest`), an independent reference for every function (the truth gate), and σ(R)'s accuracy at large radii.

## After the port

- **2.0.1** — the [post-release audit](../audit/2026-12-22-audit.md) and its repairs (done). `rust-old/` goes when the maintainer says
- **2.1.0, the bridges** ([ADR 008](../adr/008-how-bridges-are-built.md)), each with its own ADR and bundle: `orbital`, on falak
  ([009](../adr/009-orbital-bridge.md)), and `stellar`, on tara ([010](../adr/010-stellar-bridge.md)) (done)
- **Scale 5** is hisab-mimamsa's to build, once it is ported: it is the library that takes brahmanda's numbers in
- **Consumers**: kiran, joshua and agnosai, when they have a Cyrius repository that needs it

## From the bridges' study

Each lands with its own ADR, and none in 2.1.0. What the core lacks ([ADR 008](../adr/008-how-bridges-are-built.md)):

- [ ] The redshift a given time before z. The stellar bridge carries it as a private helper, `_brahmanda_stellar_born`, until then
- [ ] The rounding of 1/(1 + z), from which `brahmanda_age_of_universe` starts. The lookback time and the distances start from today, and do not have it.
  With steep dark energy (w₀ above some 25) and a small z that is not 0, the age is up to some 60 units off, against the K = 16 of [ADR 004](../adr/004-two-gates-truth-and-bits.md). The stellar bridge carries the sliver
  ([010](../adr/010-stellar-bridge.md)); the core could in the same way, and its bits would move
- [ ] The Local Group, for bhava: its mass and next meeting from the approach of Andromeda (Kahn & Woltjer's timing argument), on hisab's rule; then a
  catalogue of its galaxies
- [ ] Dutton & Macciò's c(M, z) above z = 0, with R₂₀₀ and r_s at that z and the paper's ranges. The core's fit is for z = 0: 8.36 for 1e12 M☉, where
  theirs at z = 2 is 4.18

What the bridges could carry next ([009](../adr/009-orbital-bridge.md), [010](../adr/010-stellar-bridge.md)):

- [ ] `orbital`: dynamical friction, for heavy satellites such as the Magellanic Clouds
- [ ] `stellar`: the rate of core collapses, after tara's 2.5 (remnants); the remnants of a population and the census of all stars, after its 2.5 and
  2.10 (populations)

Not planned until someone takes them up, though bhava's roadmap asks brahmanda for both: the Milky Way's structure (arms, bar, the Sun's place) and the
Laniakea flow.

## P7 — Halo Infrastructure

- [ ] Mass definition system: M200c, M200m, M500c, Mvir with Bryan-Norman Delta_vir(z) + conversions
- [ ] Einasto profile: rho(r), M(<r), alpha-mass relation (Navarro+ 2004, Gao+ 2008)
- [ ] Additional c(M,z) models: Diemer-Joyce 2019, Ishiyama+ 2021, Duffy+ 2008, Bullock+ 2001
- [ ] NFW Fourier transform u(k|M) — analytic Si/Ci form (Cooray & Sheth 2002)
- [ ] Splashback radius fitting functions (Diemer & Kravtsov 2014, More+ 2015)
- [ ] Additional mass functions: Watson 2013, Despali 2016, Bocquet 2016, Comparat 2017

## P8 — Halo Model & Galaxy Connection

- [ ] Halo model power spectrum: P_1h(k) + P_2h(k) (Cooray & Sheth 2002)
- [ ] HOD framework: Zheng+ 2005 5-parameter model (N_cen, N_sat)
- [ ] xi(r) from P(k) via numerical Hankel transform
- [ ] Redshift-space distortions: Kaiser P_s(k,mu) and multipoles P_0, P_2, P_4

## P8.5 — Accuracy follow-ups from the 1.0.1 audit

- [ ] Exact linear growth: solve the growth ODE (w₀w_a, curvature) once per `Cosmology` and cache D(a), f(a). CPT92 puts f(z=0) ~3% below Linder's Ω_m^0.55 for Planck 2018 and turns negative below z ≈ −0.55; it is 2 % off at z = 1 for each 0.1 of w₀ + 1, and 2.3 % low at z = 100, where radiation counts (`scripts/probes/audit_growth.py`). Needs the caching item below, because growth is evaluated inside every P(k) integrand.
- [ ] Takahashi et al. (2012) revised Halofit alongside Smith et al. (2003): same structure, recalibrated for modern cosmologies
- [ ] Volume-conserving void size function (Jennings, Li & Hu 2013 "Vdn"). SvdW conserves void number, so its Eulerian volume fraction can exceed 1.
- [ ] Cache the Halofit nonlinear scale (R_nl, n_eff, C) per (Cosmology, z): every `halofit_nl` call re-solves it

## P9 — Observables & Survey Science

- [ ] Weak lensing convergence power spectrum C_l^kk with lensing efficiency kernel
- [ ] HMCode-2020 nonlinear P(k) (Mead+ 2021) — replaces Smith+ 2003 Halofit
- [ ] Curvature support (Omega_k != 0) in all distance functions
- [ ] Massive neutrino effects on P(k) and H(z) (N_eff, sum m_nu)
- [ ] Alcock-Paczynski geometric distortions

## P10 — Advanced / Niche

- [ ] Perturbation theory: SPT 1-loop P(k), EFTofLSS counter-terms
- [ ] Fisher matrix forecasting utilities
- [ ] Thermal SZ pressure profile (Arnaud+ 2010) and tSZ power spectrum
- [ ] Conditional mass function / conditional luminosity function
- [ ] Halo exclusion corrections for 2-halo term
- [ ] Excursion set merger rates and progenitor mass functions
- [ ] Lyman-alpha forest transmission F(z), tau_eff(z)

## Quality & Infrastructure

- [ ] Interpolation tables / caching for expensive integrals (growth factor, distance, sigma(R))
- [ ] Vectorized / batch interfaces for key functions (accept &[f64] -> Vec<f64>)
- [ ] Cross-validation tests against CCL/Colossus reference values at fixed tolerance (1.0.1 pins the EH98, σ(R), Halofit, distance/age, Tinker and SvdW reference values from an independent stdlib-Python transcription of the papers; CCL/Colossus comparisons are still to do)
