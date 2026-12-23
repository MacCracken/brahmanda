# brahmanda Rust → Cyrius port plan

> **Plan of record.** The maintainer accepted D1–D20 (§0.2) on 2026-12-20, with D9 changed ("Accept, but keep hisab").
>
> **M0 to M7 are done (2026-12-22), and released as 2.0.0.** hisab **3.6.0** has the rule this port asked for and
> passed every check of §5, step 0. The Rust tree is in `rust-old/`. How each part went is in [`state.md`](state.md).
>
> **The goal**, in the maintainer's words (2026-12-20): "Rust is taken as functionality and features - accuracy is the oracle.
> Moving away from Rust do not make oracles in that language. Bridges can be held until after primary port process."
>
> **Two references, each with its own job:**
> - **Functionality** comes from Rust **1.0.1**, read as text. It says which functions, types, defaults, guards, check orders,
>   messages and tests exist. Nothing compiles, runs or links it.
> - **Correct values** come from accuracy: the exact mathematics, in MPFR and C's `__float128`. No golden value is "what Rust
>   printed". Where the two disagree, accuracy wins and the divergence register records it.
>
> **What is different from falak.** falak's weak spots were formulas. brahmanda's are mostly **integrals**: σ(R), distances, ages,
> number densities and C_l. 1.0.1 stops each at a fixed rule, with errors from 1e-13 to 2e-4, and 7 % in one tail (§3.3). The port
> converges them (D4), with hisab 3.6.0's `calc_integral_gauss_legendre` (D9).

| Thing | Value | Source |
|---|---|---|
| Rust source (spec) | brahmanda **1.0.1** (tag `1.0.1`, commit affa1b5; `main` has added only this plan since; crates.io 2026-12-14)<br>• **1,987** library code lines (no tests, comments or blanks) in 9 files: `power_spectrum` 805, `halo` 368, `cosmic_web` 278, `cosmology` 249, `morphology` 174, `error` 80; `logging`, `lib` and `constants` 33 together<br>• **69** public functions and methods, 3 public structs, 5 public enums (one carries data: `BrahmandaError`, 5 variants), 14 public constants<br>• **7** serde types | counted 2026-12-20 over the non-test part of each file |
| Rust tests | **343**: 198 unit, 74 integration (32 adversarial, 27 invariants, 8 serde, 7 cross-module), 71 doc. 1 example | `#[test]` and doc-block counts; not run for this plan |
| Rust's math | f64 only. Call sites: `powf` 65, `exp` 29, `sqrt` 21, `ln` 20, `powi` 16, `log10` 5, `cbrt` 4, and two each of `exp_m1`, `ln_1p`, `sin_cos`, `sin`. 618 float literals, 55 with an exponent | pattern counts over the same text |
| Rust's state | One lazily filled value, `Cosmology`'s cached A_s (`OnceLock`). One `Vec`, the Halofit table, freed inside the call | `src/` |
| Rust benchmark record | **25 criterion benches**, 2026-12-14T06:26:03Z, commit `c6d3ac4` | `bench-history.csv`, `BENCHMARKS.md` |
| AGNOS dependency | **hisab 1.4.0**, for one function: composite 5-point Gauss-Legendre. Its Cyrius counterpart is in hisab **3.6.0** (tag `3.6.0`, commit 4b40cac, 2026-12-20): 5 or 16 points, with a context word (D9) | `Cargo.toml`, `src/power_spectrum.rs`; hisab's CHANGELOG |
| Dependents | **kiran** is the only crates.io dependent. hisab-mimamsa's scale 5 bridge takes plain f64 values and names brahmanda only in comments and documents. agnosai does not name it, and kiran and joshua have no local repository. The zugot recipe still names 1.0.0 | crates.io API, `~/Repos` |
| Toolchain | cyrius **6.7.24**, as falak and hisab 3.6.0. hisab 3.6.0 needs 6.7.23 or later | `cyrius --version`; hisab's CHANGELOG |
| Oracle tooling on this host | Python 3, gcc 16.2.1 with libquadmath, wine, `qemu-aarch64`, and MPFR, which falak's oracle calls. Not installed: mpmath | checked 2026-12-20 |

---

## 0. Decisions

### 0.1 Carried from the sibling ports (already the maintainer's rules)

- **1.0.1 is the last Rust release** and the spec is frozen. A defect is fixed in the port, never in Rust.
- **No Rust in the tooling, from day one.** Generators, models, ledgers and probes are Python (standard library, and MPFR through
  ctypes) and C.
- **Everything ports.** An item leaves the 2.0 scope only for a reason written in the divergence register.
- **Correctly rounded primitives**, so x86_64 ELF, x86_64 PE and aarch64 give the same bits. Three targets at every milestone.
- **Range edges are swept inside each milestone**, not afterwards.
- **An upstream gap gets a local stand-in** marked `UPSTREAM(Ln)` and a ledger row (§9). It never blocks the port. **hisab is the
  exception**, by the maintainer's word (D20).
- **Performance is measured, not gated.** The Rust column is 1.0.1's recorded run.
- **The maintainer does all git.** Each verified part ends with a summary and a request to commit. `VERSION` changes only with the
  maintainer's word.
- **Bridges and consumers wait** for the port, then its audit and repairs (§11).

### 0.2 Accepted 2026-12-20 (the maintainer: "Accept, but keep hisab")

**D3, D4, D9 and D13 are the ones particular to brahmanda.** The rest follow falak and tara.

| # | Question | Decision | Not chosen |
|---|---|---|---|
| D1 | Version and precision | **2.0.0, f64 only.** 1.0.1 has no f32. | An f32 tier: a new library. |
| D2 | The golden corpus in git | Generated by `gen.py --write`, not committed. Its sha256 digests are committed and gated. | Commit it. |
| D3 | **The oracle** | **falak's two gates, with integrals and roots inside them.**<br>• **Truth**: the exact mathematics on the same binary64 inputs. For an integral that is the integral, not the rule.<br>• **Bits**: the port against a Python binary64 model with correctly rounded primitives, 0 ulp on three targets.<br>• **Measured only**: an independent C `__float128` evaluation of each integral. | Gating integrals only against their own rule: it would pass a void count whose slope term is off by 1e-6, or a Schechter tail that is 7 % off. |
| D4 | **What "accuracy wins" covers** | **Repaired in 2.0.0:**<br>• a formula that loses digits its inputs determine;<br>• **a quadrature rule or root test that stops before it has converged, and an integration range that cuts the integral short**;<br>• a constant or preset that is not its cited source's;<br>• the Sersic b_n series at n ≥ 1, since 1.0.1 already solves b_n exactly below 1.<br>**Ported as they are:** published fits and documented simplifications: Eisenstein-Hu, CPT92 growth, Smith 2003 Halofit, the mass functions, biases and scaling relations, and flat-space distances when Ω_k ≠ 0. Better models are roadmap items (§11). | **Keep 1.0.1's rules** (Simpson with 200 or 400 panels, 5-point Gauss with 16 panels an e-fold) and only measure them. Results would stay closer to 1.x, and a 16-point rule needs fewer evaluations for most of them anyway (§3.3). |
| D5 | Names | `brahmanda_*`, `Brahmanda*`, `_brahmanda_*`, `BRAHMANDA_*`. No Cyrius file under `~/Repos` outside brahmanda uses them (checked 2026-12-20). | A short prefix. |
| D6 | Features → bundles | One bundle, `dist/brahmanda.cyr`. `logging` becomes `-D BRAHMANDA_LOGGING`. `std` and `full` have no meaning in Cyrius. The bridges (§11) add a bundle and a feature each. | — |
| D7 | JSON | Hand-written codecs on bayan, byte-compatible with 1.x both ways for all 7 types. `Cosmology` writes 13 fields, reads the ten primary ones, validates them and recomputes the rest, as 1.0.1 does. | `#derive` JSON. |
| D8 | Errors | `BRAHMANDA_ERR_*`, append-only: 1.0.1's five variants in order, then the port's own (`OUT_OF_MEMORY`, `DESERIALIZE`, `BUFFER_TOO_SMALL`). A `BrahmandaError` record holds the message, iteration count and value. Display text matches 1.0.1 byte for byte, except where a repaired value is printed. | Codes with no text. |
| D9 | **The hisab dependency** | **Kept, as the one source of quadrature.** brahmanda writes no rule of its own, and the design decision in `CLAUDE.md` stands. The rule is hisab 3.6.0's `calc_integral_gauss_legendre(f, ctx, a, b, points, panels, out)`: 5 or 16 points a panel, a context word, nothing on the heap, and an order of operations that its comment fixes as part of the contract. The port uses 16 points. `[deps.hisab]` names the tag **3.6.0**. (3.5.0 had only the 5-point rule on one interval, with a callback that takes `x` alone; L2 asked for this one.) | brahmanda's own `src/quad.cyr`, which this plan first proposed. A stand-in until hisab had the rule: the port waited instead (D20). |
| D10 | Integrands | Internal only: a plain function `f(ctx, x: f64): f64`, hisab's order, with a record for the context. No public function takes a callback. The form gives the same bits on three targets (P1). | Capturing closures: they allocate and are never freed. |
| D11 | The A_s cache | Lazy, as in Rust: a value and a flag in `BrahmandaCosmology`, the flag stored last with release order. Two threads that race work out the same bits, so no lock is needed. A copy made by `_clone` starts empty; JSON and `_eq` leave it out. | Compute it in `_new`: every background-only caller would pay for a σ integral. |
| D12 | Math functions | ganita's correctly rounded tier has everything 1.0.1 calls. **`erfc` is pramana's port of CORE-MATH** (correctly rounded, MIT notice kept). Sersic's b_n uses pramana's incomplete gamma (≤ 4 ulp). Both are copied and marked `UPSTREAM(L1)`: ganita has agreed to take them when a second consumer asks, and brahmanda is that consumer. | 1.0.1's Chebyshev `erfc`: 1.6e-13 off in the far tail. |
| D13 | **Constants and presets** | Each comes from one cited source, checked in P3 and shown to the maintainer before M1 (R15, R16). It changes published values, so each gets a register row. | Keep 1.0.1's values. |
| D14 | Logging | sakshi: the 12 spans (11 trace, 1 debug) and 8 events (3 warn, 5 error) with their levels and texts. `BRAHMANDA_LOG` keeps its name; the default is `info`. | — |
| D15 | Freeze the spec's facts at M0 | `spec_facts.py` records every constant, signature, message, default and test name, so `rust-old/` can be deleted after 2.0. `Cargo.lock` is not in git, so the serde_json version goes into the JSON ADR. | — |
| D16 | `Debug`, `PartialEq`, `Clone` | `_eq` for each; struct copies, and `_clone` for `Cosmology`. `Debug` is not carried. `Display` of the three classification enums is. | — |
| D17 | The roadmap | **None of P7 to P10 folds into 2.0.0**, nor the 1.0.1 audit's follow-ups (exact growth, Takahashi Halofit, caching). Parity could no longer prove the port. | Exact growth now: the most tempting, and a new model. |
| D18 | Files and order | `power_spectrum.rs` (805 lines) becomes five files along its own section headers: `background`, `transfer`, `power`, `halofit`, `angular`. Dependency order (§7). Function names stay: `brahmanda_comoving_distance`. | One file. |
| D19 | Rust users meanwhile | crates.io keeps `brahmanda = "1"` for kiran. The zugot recipe moves from 1.0.0 to 1.0.1 now, and to the bundle at 2.0.0. | — |
| D20 | Pin, ADRs, start | cyrius **6.7.24**, following its releases through the port. ADR 001 (the σ(R) quadrature) stays and is superseded; new ADRs continue at **002**. **Start gate: a hisab release with L2, checked by §5 step 0. Met by 3.6.0 on 2026-12-21.** | No gate, with a stand-in. |

---

## 1. Porting models

- **falak** is the template: the newest port, on the same pin, with the two-gate oracle. Its `scripts/oracle/`, `gates.sh`,
  ledgers, `mathx.cyr`, `owned.cyr`, `error.cyr`, `json.cyr`, `numtext.cyr` and `logging.cyr` are copied and re-pointed.
  **Copy from the tag `2.0.1`**: 2.1.0 (2026-12-20) removed `rust-old/`, and with it the reader of the Rust text in `rustsrc.py` and
  `spec_facts.py`, which brahmanda needs until its own facts are frozen (D15). What 2.1.0 adds is two bridges, with the same core.
  **`owned.cyr` is the exception: copy it from 2.1.1** (2026-12-21), with `tests/buffers.tcyr`. Up to 2.1.0 a buffer's capacity counted
  elements and not bytes, so one that had held text and was then filled with longer elements was written past its end.
- **tara** for `powi` in integers and for fits ported as fits; **pramana** for special functions; **vidya**'s
  `field_notes/language/*.cyml`, read before each milestone's first module.

**Lessons from falak's audit, adopted from the start:**
- **A success is finite numbers.** 22 of falak's functions could return an infinity with success. 1.0.1 mostly checks this
  already; the port checks it everywhere.
- **Four of falak's faults came in with its own accuracy repairs**, at the ends of ranges the truth gate did not draw. Each repair
  here brings rows on both sides of its switch-over point and at the ends of its range.
- **Results may be laid over arguments**; tests cover it.
- The suites also run with the logging compiled in.

---

## 2. Cyrius against brahmanda's Rust surface

| # | brahmanda needs | Cyrius | Handling |
|---|---|---|---|
| 1 | f64 parameters and operators | the **left** operand types the operator | `2.0 * x`, never `2 * x`; every float warning fails the gate |
| 2 | 55 exponent literals | no exponent form | positional, held to the spec's bits by `literals.py`; tables generated |
| 3 | `Fn(f64) -> Result<f64, _>` integrands | a held callee returns one word; a capturing closure allocates | `f(ctx, x: f64): f64` (D10). A failure is kept in the context, and the integrand returns a NaN, which hisab's rule carries to the result |
| 4 | `OnceLock<f64>` | `atomic_load_acquire`, `atomic_store_release` | D11 |
| 5 | `(f64, f64, f64, f64)` from `minkowski_functionals` | at most 3 return values | a `BrahmandaMinkowski` record (as built: four f64s at `out`, ADR 003 row 4) |
| 6 | `&[f64; 3]`, `&[f64]` | no array parameter | a pointer to three f64s; a pointer and a count |
| 7 | `l: u32` | i64 | a negative value, or one past `u32`, is refused |
| 8 | `enum NonlinearScale` with data | sum types exist | a flag and fields in the caller's record |
| 9 | `total_cmp`, `is_finite`, `max` | in `math.cyr` with Rust's rules | typed wrappers, as falak's |
| 10 | a field's address, for the cache's flag | on a `*T`, `p + n` steps n **records**, silently (P1) | `var a = c; a + offsetof(T, field)` |

---

## 3. Accuracy

### 3.1 The two gates

1. **Truth**, on the model. The error must be at most `K · (1 ulp of the exact result + the input spread)`, where the spread is how
   far the exact result moves when an input moves by half an ulp. **P4 fixes K once** and it is never raised for one function.
   falak's K is 16. The worst sound formula measured here is at 12, so 16 is expected to hold.
2. **Bits**, on the port. It equals the model at 0 ulp on three targets.

An integral's rule is chosen so that its own error is far below that bound, over the whole range the function accepts. Where that
cannot be had at a sane cost, the function's documentation states the range, and the rest is measured and reported.

### 3.2 Who wins

1. A published definition, constant or coefficient, where 1.0.1 cites one.
2. The exact mathematics of what the function says it returns.
3. Rust 1.0.1, for everything else: signatures, guards, check order, defaults, messages and the choice of model.

### 3.3 The conflicts found so far

Measured 2026-12-20 with C probes: 1.0.1's formulas as read from its text, in `double` on glibc at `-ffp-contract=off`, against the
same mathematics in `__float128`, on up to 100,000 random rows each. They ran no Rust and were scratch programs; **P4 repeats this
over every function**, so the list will grow. Errors are relative unless they say otherwise. The 16-point column was repeated
on 2026-12-21 with hisab's own rule for R5, R6 and R8 to R10 (§5, step 0); R11 and R12 were not.

**Formulas**

| # | Where | What 1.0.1 does | Measured | The accurate form |
|---|---|---|---|---|
| R1 | `nfw_enclosed_mass`, `nfw_circular_velocity` | `ln(1 + x) − x/(1 + x)`, x = r/r_s | 1.8e-13 at x = 0.01, 2.2e-10 at 0.001, **14 % at 4e-8** | Σ yⁿ/n from n = 2, y = x/(1 + x), below x = 0.5: 1.2e-15 |
| R2 | the top-hat window and its derivative | the closed form from x = 0.1 | 4.7e-14 for W, **1.3e-10** for W′, both just above 0.1 | the series up to x ≈ 2: 1.4e-16 and 2.8e-16 |
| R3 | `growth_rate` | a central difference, step 1e-4 | 1.5e-9 | the same fit, differentiated: 2.5e-15 |
| R4 | `integrated_sachs_wolfe` | the difference of two potentials | 6e-16 from z = 0 to 2, but 1.3e-8 between neighbouring redshifts near 1e-4 and **up to 2e-6 around z ≈ 11**, where radiation gives the potential a turning point | **settled** by P4 4c as an integral, and by M6 in closed form, which cancels nothing: 3.9 ([ADR 007](../adr/007-quadrature-by-hisabs-rule.md)) |
| R20 | `growth_factor`, `growth_factor_w`, and so P(k), σ(R) and A_s (found by P4) | CPT92's denominator as written, x^(4/7) − y + (1 + x/2)(1 + y/70), which with x + y = 1 is 1/70 at x = 0 from terms near 1 | up to 34 ulp where Ω_m(z) is small | x^(4/7) + 1.5x + y(2 + x)/140: no term cancels for 0 ≤ x ≤ 1. **Settled by P4 4a**: 2.9 |
| R22 | `transfer_function_eh_wiggle` (found by P4) | Eisenstein & Hu's G(y), Eq. 15, as written: its two terms cancel to leading order, about 150× at y ≈ 3 | 59–72 ulp, its 99th percentile 19 | with u = 1/√(1 + y), 8y Σ_{n≥1} n u^(2n+1)/((2n+1)(2n+3)), all terms positive, from y = 0.5. **Settled by P4 4b**: 4.6 |
| R23 | `halofit_nl` (found by P4) | the Gaussian moments tabulated once by its own 5-point rule over 1e-5 to 1e4 h/Mpc; R_nl's search stopped at \|ln σ²\| < 1e-12 | 4.5e7 in K's units, with A_s's error | the whole moments by hisab's rule, and one Newton step more. **Settled by P4 4c**: 2.6. M6 puts them on one table of Δ² |
| R24 | `sham_stellar_mass` (found by M4) | the halo count cut at 10¹⁶ M☉, by Simpson over log₁₀ M | up to 9e-3 dex in log M*, 3.3e12 in K's units | the whole count, by panels that march with the mass function's decay. **Settled by M4**: 0.76 |
| R25 | `comoving_distance`, `lookback_time`, `age_of_universe`, `stellar_mass_density`, and what is built on them (found by M5) | P4's fixed panels are too coarse where E² dips near 0 inside the range: closed or evolving cosmologies that loiter | above 8 units of 2^-53 in 10 of 4,800 drawn cosmologies; in one tuned to loiter, the tests' example, a distance is 4e-2 off, relative. Planck's and WMAP's are not among them | **settled** 2026-12-21, before M6: a march of panels that halves where ln E² bends ([ADR 007](../adr/007-quadrature-by-hisabs-rule.md)); the truth gate has rows that loiter. M6 replaced R4's and R12's, which failed the same way |
| R26 | `cosmology_power_spectrum_amplitude`, `sigma_r`, the slope, and Halofit's moments (found by M6) | for n_s near −3 most of σ² comes from below k_lo, where R5's closed term takes T(k) for 1, which it is only to 440 q² | past K = 16 below n_s ≈ −2.1, to 2.8e5 at −2.85, 3e-11 relative; 1.0.1, which cuts the range at k = 1e-4, is 59 % off in A_s at −2.8. The truth gate drew n_s from −1 up | **settled** by M6: k_lo is 1e5 times lower for n_s below −1.5. Bits and cost above it are as they were. The truth gate has five cases of steep spectra: 1.6 at worst |
| R27 | `growth_factor_w`, `growth_rate`, and all that is built on D(z) (found by the 2.0.0 audit) | CPT92's Ω_Λ(z) taken as 1 − Ω_m(z), so that curvature counts as dark energy | D 1.3 to 4.5 % too large at Ω_k = −0.05, 3.9 to 14.8 % too small at 0.2 | **settled** in 2.0.1: Ω_Λ(z) is 1 − Ω_m(z) − Ω_k(z), and D is refused past the fit's pole. At most 0.34 % there now (ADR 003 row 53) |
| R28 | the distances, the times, `stellar_mass_density` and C_l (audit) | R25's march stopped halving at 2^-12, stepped over a stretch of E² < 0, and could stop in a hump of dark energy | 2.7e-4 just short of a bounce, and a number for a z beyond it | **settled** in 2.0.1: down to 2^-45, a bounce refused, dark energy's own slope in the width (row 54) |
| R29 | `transfer_function_eh_wiggle` (audit) | the sound horizon's logarithm of a quotient near 1 | 5.9e-12 at Ω_m h² = 1e-5 | **settled**: `log1p` (row 59) |
| R30 | `sersic_profile` (audit) | x^(1/n) − 1 cancels for a large n, and b_n is 0 for a tiny one | about n ulps: 1 for 0.111 at n = 1e17 | **settled**: `expm1`, and ln b_n in the exponent (row 55) |
| R31 | `classify_hessian_morphology`, `filamentarity` (audit) | eigenvalues under 1e-30 count as 0 | a field in SI units has no structure | **settled**: by their ratios alone (row 60) |
| R32 | `sfr_density_madau_dickinson` (audit) | its two powers overflow apart | 0 from z ≈ 5e55 | **settled**: one power (row 56) |
| R33 | `schechter_cumulative` (audit) | R11's panels in x, and an end 50 past the peak | 1.4e-8 at α = −10 and at α = 50 | **settled**: a march over ln x by the integrand's own slope (row 57) |
| R34 | σ(R), its slope and A_s for little matter (audit) | R5's k_lo did not follow the turnover down | 6.6e-11 at Ω_m = 1e-3 | **settled**: k_lo scales with Ω_m h/Θ² (row 61) |
| R35 | σ(R) for an enormous R (audit) | its square underflows | 3,000 times too small at 1e60 Mpc/h | **settled**: refused (row 62) |

**Integrals and roots.** P4's part 4c settled R4, R10, R12, R13, R14 and R19, found R23, and fixed K = 16 (ADR 004); M4 chose
SHAM's rule (R24). Part 4b settled R1, R5, R6, R7 and R11 (σ(R) as the whole integral, about 1,200 evaluations for σ² and as
many for its slope; the rules in ADR 007), and part 4a settled R2, R3, R8 and R9, with the figures in [port-parity.md](port-parity.md) and the
panels in [ADR 007](../adr/007-quadrature-by-hisabs-rule.md). R8 needs max(8, ⌈ln(1 + z)/0.75⌉) panels, and R9 a graded mesh of 912
evaluations, not the 256 below: no uniform mesh holds the age within an ulp for every cosmology. R25 has since replaced both, and M6
P4's rules for R4 and R12.

| # | Where | 1.0.1's rule, and its error | 16-point Gauss-Legendre |
|---|---|---|---|
| R5 | σ²(R), top-hat | 5-point Gauss, 705 to 1,530 evaluations: 5.5e-9 at R = 8, 2.5e-8 at 30, 3.2e-6 at 300 Mpc/h. The range also stops at k = 1e-4 and 200/R; against the whole integral the errors are **1.3e-8, 7.9e-8 and 1.1e-5** | split at kR = 1, 944 to 1,056 evaluations: at most 3.4e-12. The two tails have closed leading terms |
| R6 | d ln σ/d ln R | the same rule: 1.1e-6 at R = 8, 4.1e-6 at 30, **2.3e-4 at 300** | the same split: at most 2.2e-12 |
| R7 | A_s, and what stands on R5 and R6 | 1.1e-8 in A_s, so in every P(k); 2.8e-7 to 1.7e-6 in `press_schechter_dndlnm` from 1e10 to 1e15 M☉; up to 3.5e-7 dex in `sham_stellar_mass` | follows from R5 and R6 |
| R8 | `comoving_distance`, `lookback_time`, and the distances built on them | Simpson, 401 evaluations: 5.1e-10 and 3.8e-9 at z = 1100, 2.8e-8 at 1e5 | 128 evaluations: at most 1.0e-15 to z = 1100, 4.9e-15 at 1e5 |
| R9 | `age_of_universe` | Simpson, 801 evaluations: up to 1.9e-11 | 256 evaluations: at most 7.2e-16 |
| R10 | `stellar_mass_density` | Simpson, 401 evaluations: up to 2.5e-9 | 192 evaluations, over ln((1 + z′)/(1 + z)). **Settled by M5**: 1.3 |
| R11 | `schechter_cumulative` | Simpson over a range fixed at log M*₀ + 4: 7.8e-5 at log M* = 12 and **7 % at 13** (log M*₀ = 10.65) | a fixed 256 evaluations: 2.1e-14 and 7.0e-8. The range has to follow the cutoff, or the incomplete gamma function gives it directly |
| R12 | `angular_power_spectrum_limber` | Simpson: **2.3e-5** at l = 1 and 9.7e-6 at l = 10 (z_max = 5), where 1.0.1's changelog claims 1e-6. With 100 times the panels its own rule reaches the reference to 2.5e-11 | about 610 evaluations, over ln(z_max/z). **Settled by M6**: a march of panels, 2.3 |
| R13 | `sersic_profile`, n ≥ 1 | b_n from a series: 3.8e-6 at n ≈ 1.2, so the profile is off by 3.7e-6 at 5 R_e for n = 1, and by up to 5.8e-5 farther out | b_n to the last place for every n. **Settled by M5**: generated polynomials, not P4's solver, at 1/70 of its cost |
| R14 | `sersic_profile`, n < 1 | b_n by Newton: 1.4e-14 at n = 0.058, which is 27 in K's units | the same polynomials |

**Constants**, confirmed by P3 against their sources at pinned hashes ([port-parity.md](port-parity.md)), and accepted by the maintainer
on 2026-12-21: ADR 003 rows 14–23

| # | Where | 1.0.1 | The cited source |
|---|---|---|---|
| R15 | `constants.rs` | • `M_SUN` 1.989e30, cited as "IAU 2015 nominal"<br>• `MPC_M`, `MPC_KM`, `KPC_M` cut to ten digits<br>• `HBAR` cut to ten digits, cited as exact | • GM☉ / G = 1.988410e30, which falak and tara use: 1.0.1 is **3.0e-4 high**<br>• 648000/π au: 1.0.1 is 1.6e-10 low<br>• h/2π: 1.0.1 is 6.1e-10 low |
| R16 | `wmap9()` | n_s **0.965**, Ω_b **0.047**, Ω_m 0.286, h 0.693, σ₈ 0.82 | Hinshaw et al. (2013), Table 4, WMAP+eCMB+BAO+H₀, the column whose H₀ and σ₈ these are: n_s 0.9608, Ω_b 0.04628, Ω_m = 1 − 0.7135, H₀ 69.32, σ₈ 0.820 |
| R17 | `T_CMB_DEFAULT`; `planck2018()`'s Ω_b; both presets' Ω_r and T₀ | • 2.725 K, with no source<br>• Ω_b 0.049<br>• Ω_r 9.14e-5 and 8.5e-5, with no source | • Fixsen (2009): 2.72548 K, which WMAP9 takes; Planck 2018 takes 2.7255 K<br>• the abstract's Ω_b h² = 0.0224 over h²: 0.04931<br>• photons and 3.046 massless neutrinos at each paper's T₀: 9.21e-5 and 8.71e-5 |
| R18 | `ST_BIG_A` | 0.3222 | Sheth & Tormen (1999) print no A; they define it as the normalisation, 1/(1 + 2^−p Γ(1/2 − p)/√π) = 0.3221836: 1.0.1 is 5.1e-5 high |
| R19 | `DELTA_V` | −2.717 | Jennings, Li & Hu (2013), App. A: the EdS shell crossing, which they derive and print to four digits, is −2.7171803 |

**To check, in P3 or P4.** P3 settled the first three, with its results in [port-parity.md](port-parity.md).
- `planck2018()`: Ω_b and Ω_r are R17. h, Ω_m, n_s and σ₈ are the abstract's values, as 1.0.1 says.
- `VOID_EXPANSION` is 1.7, which is what the published model writes (Jennings, Li & Hu's Eq. 14, and Sheth & van de Weygaert). 1.0.1's
  documentation derives it as (1 − 0.8)^(−1/3), which is 1.710; shell crossing gives 1.697. **Decided**: keep 1.7, and correct the
  documentation in M5.
- `DELTA_C` is 1.686, which the three papers that calibrate with it print; Einstein–de Sitter's value is 1.686470. **Decided**: keep it,
  and say so in M4.
- `mass_metallicity_z`'s −0.3 dex per unit z is cited to Zahid et al. (2014), which states no such rate. **Decided**: keep it as a
  documented simplification, and remove the citation in M5.
- Halofit's search for R_nl stops at 1e-12; one Newton step more would settle it. **Settled by P4 4c** (R23).
- σ(R) over the whole integral exists only for −3 < n_s < 5 (top-hat). 1.0.1 takes any finite n_s and returns a value that its cut
  range decides. **Decided 2026-12-21**: the top hat refuses n_s outside (−3, 4] (sound to about 4.4), the Gaussian and sharp k refuse
  n_s ≤ −3, and A_s is NaN there (ADR 003 row 35).
- `sham_stellar_mass`'s halo abundance: its integrand falls by hundreds of orders of magnitude at high z, so its panels must follow the
  cutoff. Moved from 4b to 4c, and to M4, which settled it (R24).

**Measured and found good** (the worst K): E(z) 1.6, dark energy density 2.2, the no-wiggle transfer function 1.6 and the wiggle one 11.5,
`growth_factor` 8.5, `growth_factor_w` 5.6, `schechter_smf` 1.1, the HSW void profile 1.3, Tinker's bias 1.9,
`mass_accretion_mcbride` 2.6, the star formation density 12, Minkowski's V₀ 4.0. Halofit's moments are good to 4.1e-15 for R up to 10.

---

## 4. Scope

### 4.1 Everything, by milestone

| Milestone | From Rust | Cyrius files |
|---|---|---|
| M1 | `constants`, `error`, `logging` | `constants` (generated), `mathx`, `special`, `numtext`, `owned`, `error`, `json`, `logging` |
| M2 | `cosmology`; `power_spectrum`'s expansion, growth, distances and times | `cosmology`, `background` |
| M3 | `power_spectrum`'s transfer functions, P(k), σ(R), A_s | `transfer`, `power` |
| M4 | `halo` | `halo`, `mass_function`, `sham` |
| M5 | `cosmic_web`, `morphology` | one each |
| M6 | `power_spectrum`'s Halofit, Limber C_l and Sachs-Wolfe | `halofit`, `angular` |
| M7 | the example, the remaining integration and doc tests | `docs/examples/*.cyr` with `.expected` |

**Totals to reach:** 69 functions and methods, 8 types, 14 constants, 343 tests, 25 benches, 1 example. Each module's JSON, `_eq`,
truth rows and range-edge rows land in that module's part.

### 4.2 API changes (the seed of the divergence register)

| # | Rust 1.0.1 | Cyrius 2.0.0 |
|---|---|---|
| 1 | methods, `new`, presets | `brahmanda_cosmology_new(out, …)`, `brahmanda_cosmology_planck2018(out)` |
| 2 | `Result<T, BrahmandaError>` | a `BRAHMANDA_ERR_*` code, the result through an out-pointer, and `err: *BrahmandaError`, which may be 0 |
| 3 | `filter.window(x)` | `brahmanda_filter_window(filter, x)` |
| 4 | tuples and arrays | records, pointers and counts (§2) |
| 5 | `FilterFunction` and the other enums | `BRAHMANDA_*` integers, append-only. A number that is no member is refused |
| 6 | `power_spectrum_amplitude` returns NaN without matter | the same |
| 7 | glibc's functions, and `powi` by repeated multiplication | correctly rounded |
| 8 | the §3.3 conflicts | repaired: one row each, with both values |
| 9 | `Debug` text; the `std` and `full` features | not carried |

---

## 5. M0: prep

M0 is done in four parts, each ending with a request to commit: **1**, the scaffold and the documents (steps 1 and 2); **2**, the oracle core
(step 3) with P1, P2 and P7; **3**, P3; **4**, the truth and the model with P4, P5 and P6, `gates.sh` and the ledgers. Part 4 is done in
four steps, each ending the same way: **4a**, the truth and model machinery with the background and the windows; **4b**, linear power and
halos; **4c**, the web, galaxies, Halofit and the angular functions, and K; **4d**, P5, P6, the `__float128` reference, `gates.sh` and the
ledgers.

0. **The gate: hisab first. Open since 2026-12-21.** M0 waited for a hisab release with L2 that passes the checks below, which need no
   port code. They ran on the published **3.6.0** (its `dist/hisab.cyr`, sha256 `70ebf3fd…`), resolved by tag into a scratch consumer
   on cyrius 6.7.24. The consumer has the spec's own integrands, on ganita's correctly rounded functions.

   | Check | Result |
   |---|---|
   | The nodes and weights are the correctly rounded ones | all 25 constants of the 5- and 16-point tables are the double nearest MPFR's 400-bit value |
   | σ(R), its slope, distances and ages reach §3.3's figures | they do, two of them to within 10 %: the table below |
   | The same bits on three targets | byte-identical output on x86_64 ELF, aarch64 (qemu) and PE (wine): 154 integrals, a nested one and the edges L2 asked for |
   | No heap growth | 0 bytes over 100,000 integrals, and 0 over everything before them |
   | A consumer builds without a warning | none, on all three. 3.5.0 gave 32 |
   | The documented order of operations can be modelled (asked in L2; the bits gate needs it) | a Python model written from hisab's comment, with MPFR's functions, gives all 154 integrals at 0 ulp |

   | Integral, against `__float128` | §3.3, in C | hisab 3.6.0 |
   |---|---|---|
   | σ²(R), R = 0.01 to 300 Mpc/h | 3.4e-12 | 3.4e-12 |
   | d ln σ/d ln R's integral, the same radii | 2.2e-12 | 2.2e-12 |
   | distance and lookback time to z = 1100, 5 cosmologies | 1.0e-15 | 1.8e-16 |
   | the same at z = 1e5 | 4.9e-15 | 5.1e-15 |
   | age, z = 0.001 to 1e5 | 7.2e-16 | 3.9e-16 |
   | stellar mass density's integral | 5.4e-15 | 5.8e-15 |

   The rows that did not improve are the rule's own error with these panels, not rounding: with panels half as wide they fall (in C).
   For σ(R) only the range above kR = 1 matters. Its 50 panels made 100, at 800 more evaluations, take the two worst radii from 3.4e-12
   to at most 4.6e-15 for σ², and from 2.2e-12 to 3.0e-15 for the slope. That is P4's first candidate.

   **The rule's second branch**, which these checks left open, is covered since part 2. Where a panel's half-width is below DBL_MIN (z under
   3.6e-307 with 8 panels) hisab scales the interval by 2^600. The golden model (`scripts/oracle/model/quad.py`) has that branch and the one
   for intervals wider than DBL_MAX, and `scripts/probes/p1_quad.py` holds it to hisab's rule at 0 ulp on 263 results a target. Run that
   probe again before taking a new hisab tag.
1. **Scaffold. Done 2026-12-21.** `cargo clean` first: `target/` was 2.0 GB and `cyrius port` would have moved it. Then `cyrius port .`, whose dry
   run on 2026-12-20 keeps `CLAUDE.md`, `VERSION` and the roadmap, and moves the Rust tree and both workflows to `rust-old/`. It does not
   list `BENCHMARKS.md` or the two scripts, so those move by hand.
2. **Documents. Done 2026-12-21.** `CLAUDE.md` and `CONTRIBUTING.md` get Cyrius rules. New ADRs: **002** the port and D1–D20; **003** the divergence
   register; **004** the two gates and K; **005** correct rounding; **006** JSON; **007** quadrature by hisab's rule, which supersedes 001.
   `VERSION` stayed 1.0.1 until M7.
3. **The oracle**: falak's core re-pointed, `spec_facts.txt`, `truth/`, `model/`, the published sources at pinned hashes, `gates.sh`. The core
   and the facts are **done 2026-12-21**, and the sources with P3 the same day (`published.py`, `published.txt`); `truth/` and the rest
   of `model/` with P4 (4a–4c); `gates.sh`, the ledgers and the `__float128` reference (`ref128.c`) in 4d, the same day.
4. **Probes**, each a script with its result in `docs/development/port-parity.md`:

   | # | Question |
   |---|---|
   | P1 | Language forms on three targets, integrands over hisab's rule, and threads racing for the cache. **Done 2026-12-21**: 42 forms and 263 integrals, 0 differ; no lock is needed |
   | P2 | The math functions over brahmanda's arguments, against MPFR: ganita's, `erfc`, the incomplete gamma. **Done 2026-12-21**: 3.0 million arguments a target; all correctly rounded, the gamma within 0.67 ulp |
   | P3 | Every constant, preset and fit coefficient against its published source, ending in a list for the maintainer. **Done 2026-12-21**: 582 literals accounted for; all 276 fit coefficients are their papers'; 17 constants and preset values are not, R15–R19, all accepted |
   | P4 | **The conflict sweep** over every function and its edges. Fixes K, settles R1–R14 and chooses each integral's panels and splits for hisab's 16-point rule. In three parts, done 2026-12-21: **K = 16**; **4a** (the background and the windows: R2, R3, R8, R9 settled, R20 found); **4b** (linear power and halos: R1, R5, R6, R7, R11 settled, R22 found); **4c** (the web, galaxies, Halofit and the angular functions: R4, R10, R12, R13, R14, R19 settled, R23 found; SHAM's rule left to M4) |
   | P5 | Do 1.x JSON documents read back and write the same bytes? **Done 2026-12-21**: yes, 260 documents of 8 types and 40,027 values on three targets; a 1.x `Cosmology` read by the port changes only `h0_si` and `rho_crit` (R15) |
   | P6 | What will it cost? Primitive calls per function, timed alone on the host. **Done 2026-12-21**: most benches no faster than 1.1 to 8.4 times Rust; Sersic (1,646×), Halofit (110×), Limber (332×) and ISW (148×) carry their repairs' cost |
   | P7 | Is the text of an f64 in a message Rust's? **Done 2026-12-21**: yes, on 23,773 values in 8 forms. 1.0.1 only ever prints a NaN or an infinity in one |

**P3 and P4 report before any module is written.**

---

## 6. Parity policy

| Class | Tolerance | Examples |
|---|---|---|
| **A, exact** | identical bits, codes and bytes | constants; validation outcomes and messages; JSON; classifications |
| **B, C, D** | 0 ulp against the model; equal iteration counts for D | arithmetic; transcendentals; b_n, R_nl, SHAM's bisection |
| **Q, quadrature** | 0 ulp against the model, and the truth gate on the integral | σ(R), distances, ages, C_l, number densities |
| **V, truth** | the bound of §3.1, on the model | every function of B, C, D and Q |
| **F, measured** | not gated | 1.0.1's values; the `__float128` integrations |

- **Never widen a class, and never raise K, to make a row pass.**
- **Branch points to draw on both sides:** x = 0.1 and the new switch-overs of the window; Ω_b = 0; w₀ = −1 with w_a = 0; z = 0 and
  z → −1; |1 − Ω_m(z)| = 0.01 in Halofit; σ_G < 1 at R = 0.01; n = 1 in Sersic; x = 0.276 in the void barrier; eigenvalue ties;
  log M = 16 and the search limits in SHAM; a panel half-width of DBL_MIN, where hisab's rule changes branch.
- **Functional parity, without running Rust:** surface parity (every public item has a counterpart or a register row) and the test
  ledger (343 of 343 at M7). A test whose expected value came from something §3.3 repairs keeps its scenario and takes the oracle's
  value.
- **Invariants** in the model and the port: σ(8) = σ₈; age(z) + lookback(z) = age(0); d_L = (1 + z)² d_A; ISW is 0 in Einstein–de
  Sitter; Press-Schechter conserves mass; half the light of a Sersic profile lies within R_e.

---

## 7. Milestones

**Every milestone ends with the full gate run** (`scripts/gates.sh`, from falak's): build, bundle check, suites on three targets, the
corpus and its digests, both gates, literals, surface parity, the ledgers, `vet`, `lint`, `fmt --check`, `audit`, coverage at 80 % or
more, fuzzing under `--poison`, planted faults, benches, the CHANGELOG and `state.md`.

| Milestone | Key work | Repairs | Parts |
|---|---|---|---|
| **M0** | §5 | finds them | 4 |
| **M1 Foundation** | math, special functions, errors, JSON parts, logging | R15 | 2 |
| **M2 Cosmology and background** | the parameter record, presets, filters; E(z), dark energy, growth, distances, ages | R2, R3, R8, R9, R16, R17 | 2 |
| **M3 Linear power** | Eisenstein-Hu, P(k), σ(R) and its slope, A_s and its cache | R5–R7, R17 | 1 |
| **M4 Halos** | NFW, virial relations, mass functions, biases, accretion, SHAM | R1, R11, R18 | 2 |
| **M5 Web and galaxies** | classification, voids, Minkowski functionals; Sersic, scaling relations, star formation | R10, R13, R14, R19 | 1 |
| **M6 Nonlinear and angular** | Halofit, Limber, Sachs-Wolfe | R4, R12 | 1 |
| **M7 Release 2.0.0** | the ledger at 343 of 343, the example, 25 bench twins, the migration guide, the release workflow, `VERSION` | — | 1 |

M2 to M6 run in order, but M5 needs only M3, so it can change places with M4. About 14 verified parts in all; falak, at 2.6 times the
code, took 22.

---

## 8. Performance expectations

- falak's twins run at 2.0 to 13.5 times Rust's time, because correctly rounded functions dominate. brahmanda calls `pow`, `exp` and
  `ln` far more than trigonometry, so it should land in the same range. P6 gives floors of 1.1 to 8.4 times Rust's time for most
  benches, from the primitives' cost alone (port-parity.md).
- **D4 changes the count of evaluations**: distances take 128 to z = 402 and 496 at z = 1e10 (1.0.1: 401), the age 912 (801), and the
  stellar mass density about a sixth of 1.0.1's (P4 4c settles it).
  σ(R) stays about the same.
- **The watch list**: `sham_stellar_mass` (16.5 ms in Rust, 201 mass functions of two integrals each, then up to 61 number densities),
  the mass functions (81 µs) and Halofit (48 µs). P6 adds `sersic_profile` (six incomplete gammas, 36 µs), Limber (912 distance
  integrals, 3.6 ms) and Halofit's moments (three integrals over the same nodes, 5.3 ms): M5 and M6 weigh each.

---

## 9. Upstream ledger

| # | Upstream | Request | Stand-in | Status |
|---|---|---|---|---|
| L1 | ganita | `erfc` and the incomplete gamma. Its roadmap takes them from pramana "when a second consumer needs them" | pramana's functions, copied by `scripts/vendor_pramana.py` | **filed 2026-12-21**: `ganita/docs/development/issues/2026-12-21-erfc-and-incomplete-gamma-second-consumer.md`. The copies are `src/special.cyr` and `src/special_data.cyr` |
| L2 | hisab | a composite Gauss-Legendre rule of 16 points, with a context word, no allocation and a documented order of operations | none: the port waited (D20) | **closed in hisab 3.6.0** (2026-12-20) as `calc_integral_gauss_legendre`, and checked here on 2026-12-21 (§5, step 0). The filing is `hisab/docs/development/issues/archived/2026-12-20-no-composite-gauss-legendre-with-a-context.md` |

---

## 10. Risks

| Risk | Handling |
|---|---|
| A repair moves a value that a consumer pinned | a register row with both values, and the migration guide. `M_SUN` moves radii by 1e-4 and mean densities by 3e-4; the WMAP9 preset moves more |
| The truth and the model share a misreading | the truth is written from the papers; the `__float128` integrals and 1.0.1's ported tests are independent |
| No K bound can be met for some integral at extreme arguments | §3.1: the documented range, and the rest measured |
| A fit is evaluated far outside its calibration | ported as it is; the documentation keeps its stated domain |
| A later hisab release changes the rule's last bits | the dependency is pinned to 3.6.0 by tag and lock, hisab documents the order of operations as part of its contract, and the bits gate shows any change. A new tag is taken on purpose, with step 0's checks and the golden corpus |
| SHAM becomes slow | P6: a floor of 0.12 s on the provisional rule, 7.4 times Rust's. **Settled by M4**: a march of about 100 mass functions, where 1.0.1 took 201; 0.10 s, 6.1 times Rust's |

---

## 11. After 2.0.0

1. **2.0.1**: the [post-release audit](../audit/2026-12-22-audit.md) and its repairs, done 2026-12-22. `rust-old/` goes when the maintainer says.
2. **2.1.0, the bridges**, each with its own ADR and bundle, as falak 2.1.0's (its ADR 012): `orbital` on falak and `stellar` on tara
   ([ADR 008](../adr/008-how-bridges-are-built.md) to 010), done 2026-12-22. *(Amended 2026-12-22. This named one bridge, hisab-mimamsa's scale 5, "once it is ported". It is Rust
   1.0.1 still, and the bridge is its own to build.)*
3. **Consumers**: kiran, joshua and agnosai, when they have a Cyrius repository that needs it.
4. **Today's roadmap**, starting with what the 1.0.1 audit left: exact linear growth, a σ(R) table per cosmology, Takahashi's Halofit.

---

## 12. Decision record

- **2026-12-20**: the maintainer set the goal (quoted at the top). This plan followed.
- **2026-12-20**: the maintainer accepted D1–D20 with D9 changed: "Accept, but keep hisab". The draft had proposed a rule of brahmanda's
  own.
- **2026-12-20**: the port does not start yet: "do not start the port just update the plan right now".
- **2026-12-20**: hisab comes first: "hisab will be updated before any porting, if there are issues that need to be filed and repair
  make sure they are done". L2 was filed the same day. The repair is for the agent already working on hisab: "have an agent already working on
  hisab, so just file the issue for now".
- **2026-12-21**: hisab 3.6.0 is released with L2 closed, and the maintainer asked for this plan to be updated to it. Step 0's checks
  all passed the same day, so the gate is open.
- **2026-12-21**: M0 began, on the maintainer's word: "continue with M0 work". Part 1 is done: the scaffold, the documents and ADRs 002–007.
- **2026-12-21**: M0 part 2 is done: the oracle's core, the spec's facts, P1, P2 and P7, and L1 filed with ganita.
- **2026-12-21**: the maintainer committed part 2 ("Committed, go on"). Part 3 is done: P3, with R17–R19 added and its list of
  proposals for the maintainer.
- **2026-12-21**: the maintainer accepted all 11 of P3's proposals: "Accept all". R15–R19 are ADR 003 rows 14–23, and `VOID_EXPANSION`,
  `DELTA_C` and `mass_metallicity_z`'s rate are kept with their documentation corrected.
- **2026-12-21**: the maintainer committed part 3 ("Committed, go on"). Part 4 is split into 4a–4d. 4a is done: the truth and model
  machinery, P4 over the background and the windows, R2, R3, R8 and R9 settled, and R20 found.
- **2026-12-21**: the maintainer committed 4a ("Committed, go on"). 4b is done: σ(R) as the whole integral, with a C engine for its
  truth, R1, R5, R6, R7 and R11 settled, R22 found, and a proposal on σ's n_s range. SHAM moves to 4c.
- **2026-12-21**: the maintainer accepted the n_s proposal ("Accept the proposal"): the top hat refuses n_s outside (−3, 4].
- **2026-12-21**: the maintainer committed the n_s decision. 4c is done: P4 over the web, galaxies, Halofit and the angular functions, R4,
  R10, R12, R13, R14 and R19 settled, R23 found, and **K = 16**. SHAM's halo integral is designed, and its counts are chosen in M4.
- **2026-12-21**: the maintainer committed 4c ("Committed, go on"). 4d is done: P5 and P6, the `__float128` reference, `gates.sh` and the
  three ledgers. The reference found that the truth gate gave its exact evaluation binary64 arguments, so a truth that did arithmetic on
  one rounded it; the gate now passes them exactly. That exposed early underflow in NFW's mass and velocity at tiny radii, which R1's
  series now avoids by its order of operations. **M0 is done.**
- **2026-12-21**: the maintainer committed 4d ("Committed, go on"). M1 is done in two parts: **1**, the constants, `mathx`, `numtext`,
  the first bundle and the golden replay; **2**, `owned`, `error`, the JSON parts and logging. Part 1 is done.
- **2026-12-21**: the maintainer committed M1 part 1 ("Committed, go on"). Part 2 is done, and with it **M1**: its surface is complete
  (26 of 26), and ADR 003 rows 42–47 record what differs from 1.0.1 in errors, JSON and logging.
- **2026-12-21**: the maintainer committed M1 part 2 ("Committed, go on"). M2 is done in two parts: **1**, the cosmology record, its
  presets, filters and JSON, and the function rows' machinery; **2**, the background functions. Part 1 is done.
- **2026-12-21**: the maintainer committed M2 part 1 ("Committed, go on"). Part 2 is done, and with it **M2**: its surface is complete
  (33 of 33), and its 42 tests and 6 bench twins are ported.
- **2026-12-21**: the maintainer committed M2 part 2 ("Committed, go on"). M3 is done in two parts, where the plan had one: **1**, the
  transfer functions; **2**, σ(R), A_s and P(k). Part 1 is done.
- **2026-12-21**: the maintainer committed M3 part 1 ("Committed, go on"), reported that CI was failing, and asked for a pause during
  part 2, whose work so far is `8fb7559`. CI now writes the golden corpus before it tests. Part 2 is done, and with it **M3**: its
  surface is complete (10 of 10), and its 32 tests and 5 bench twins are ported.
- **2026-12-21**: the maintainer committed M3 ("Committed, go on"). M4 is in two parts, as planned: **1**, the profiles, virial relations,
  mass functions, biases and accretion; **2**, the Schechter function and SHAM. Part 1 is done.
- **2026-12-21**: the maintainer committed M4 part 1 ("Committed, go on"). Part 2 is done, and with it **M4**: its surface is complete
  (32 of 32), with its 37 tests and 6 bench twins. SHAM's halo count, which P4 left to M4, is whole (R24): under D4, 1.0.1's cut at
  10¹⁶ M☉ goes, and its refusal of halos of 10¹⁶ M☉ and more stays.
- **2026-12-21**: the maintainer committed M4 ("Committed, go on"). **M5** is done in one part: its surface is complete (49 of 49), with its
  57 tests, one of them not carried, and 5 bench twins. It replaced two of P4's rules on wider evidence, Sersic's b_n and the stellar mass
  density, and found that R8's panels are too coarse for loitering cosmologies (R25, open).
- **2026-12-21**: the maintainer committed M5 and chose R25 before M6 ("Committed, fix first"). **R25 is settled**: the distances, the times and
  the stellar mass density march in panels that follow E². The age's mesh (R9), which M5 had not swept, had the same fault, and is
  replaced too. M6's integrated Sachs-Wolfe and Limber panels (R4, R12) are P4's still, and are to be swept in M6.
- **2026-12-22**: the maintainer committed R25 ("Committed, go on"). **M6** is done in one part: its surface is complete (6 of 6), with its 16
  tests and 3 bench twins. P4's rules for R4 and R12 failed on wider evidence, as R25 foresaw, and are replaced: the first by a closed form,
  the second by the distances' march. M6 found R26, a weakness of R5's rule for n_s below −2, and settled it; and two kinds of cosmology
  whose C_l diverges, which are refused (ADR 003 rows 50 and 51).
- **2026-12-22**: the maintainer committed M6 ("Committed, go on"). **M7** is done in one part but for `VERSION`, which waits for the
  maintainer's word: the 145 integration and doc tests, the example, the guides, the migration guide and the release workflow. The test
  ledger, the surface parity and the literals are checked for completeness in every gate run now, and CI runs the whole gate.
- **2026-12-22**: the maintainer committed M7 (`493998f`) and gave the word for the version ("Committed, set 2.0.0"). `VERSION`, the bundle and the
  CHANGELOG's section are 2.0.0's. **The port is complete**; what follows is in §11.
- **2026-12-22**: the maintainer committed that (`403f7b8`). CI's first whole gate passed there in 24 minutes, 13 of them silent, and the
  maintainer asked for better. The gate has six parts now, which CI runs at once, and says what it is doing.
- **2026-12-22**: the maintainer tagged 2.0.0 (`9717f99`), and asked for 2.0.1: "do what other ports have done a P(-1) code audit / hardening / bug sweep
  and repairs", with the bridges to follow as 2.1.0 once it is released. The [audit](../audit/2026-12-22-audit.md) found 63 things, and R27 to R35 are its
  numerical repairs (ADR 003 rows 53 to 65).
- **2026-12-22**: the maintainer tagged 2.0.1 (`2b4d445`) and began 2.1.0: "Committed, tag sent, start 2.1.0 bridge work". ADRs 008 to 010 were proposed after a
  study of three bridges, and accepted the same day: "Accept all, start part 1".
- **2026-12-22**: the maintainer committed the bridges' first three parts (`f42639b`, `53ca002`, `83dbf95`), and set `VERSION` 2.1.0 after the fourth: "Set 2.1.0".
