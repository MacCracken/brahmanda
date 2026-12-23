# scripts/oracle — brahmanda's reference

The reference is **accuracy**, by two gates ([ADR 004](../../docs/adr/004-two-gates-truth-and-bits.md)). Rust 1.0.1 says what to port and is
read as text; nothing here compiles or runs it. Python 3's standard library and MPFR through ctypes, and C where a fast independent
integration needs it. The core is falak 2.0.1's, re-pointed.

```sh
python3 -I -B scripts/oracle/mpfr_ref.py                   # the MPFR binding's self-checks
python3 -I -B scripts/oracle/golden.py                     # the row format's and the number texts' self-checks
python3 -I -B scripts/oracle/spec_facts.py --check .       # the record equals rust-old/, and rust-old/ is unedited
python3 -I -B scripts/oracle/gen.py --write .              # write tests/golden/ and the generated files
python3 -I -B scripts/oracle/gen.py --check .              # every generated file is current
python3 -I -B scripts/oracle/gen.py --digests .            # the corpus matches digests.txt
python3 -I -B scripts/oracle/mpfr_ref.py --check .         # every single-primitive class-C row against MPFR
python3 -I -B scripts/oracle/cr_verify.py --quick          # P2: the math functions on three targets (about 10 s; the full run, 2 min)
python3 -I -B scripts/vendor_pramana.py --check ../pramana # src/special*.cyr are what pramana 2.0.2 and ganita's kernels give
python3 -I -B scripts/oracle/published.py --check .       # the sources' numbers equal the record (--fetch downloads them)
python3 -I -B scripts/oracle/constants.py --check .       # P3: every constant, preset and fit against its source
python3 -I -B scripts/oracle/constants.py --self-test     # one digit changed anywhere is reported (about 5 s)
python3 -I -B scripts/oracle/truth_check.py . --rows 200  # P4 and the truth gate: every model against its exact value
python3 -I -B scripts/oracle/truth_check.py . --old       # the same for 1.0.1's own forms, where the port's differ
python3 -I -B scripts/oracle/truth_check.py . --rows 200 --salt x  # other draws than the gate's
python3 -I -B scripts/oracle/truth_check.py . --engines   # truth/sigma.c against truth/power.py, integral by integral (about 20 s)
python3 -I -B scripts/probes/p4_rules.py                  # each candidate integration rule's own error, in ulps (about 25 s)
python3 -I -B scripts/probes/p4_sigma.py                  # σ²(R)'s rule, part by part, against the truth (about 50 s)
python3 -I -B scripts/literals.py --check .                # every float literal in src/ has the spec's value
bash scripts/probes/run.sh                                 # the gated probes, P1 and P7 (about 12 s)
python3 -I -B scripts/probes/p5_json.py                    # P5: 1.x JSON documents through bayan, on three targets (about 15 s)
python3 -I -B scripts/probes/p6_cost.py                    # P6: each bench's primitive calls and their cost (about 35 s, alone)
python3 -I -B scripts/oracle/ref128.py                     # the __float128 integrals against the truth and the model (about 2 min)
python3 -I -B scripts/oracle/sweep.py . --fresh 2 --hostile 4  # the bits gate on rows outside the corpus: fresh draws, and hostile ones
python3 -I -B scripts/probes/audit_growth.py               # the growth fit against the growth equation, for three closures (about 2 s)
bash scripts/gates.sh                                      # the whole gate run, with the ledgers (logs in build/gates/)
```

| File | What it holds |
|---|---|
| `mpfr_ref.py` | the ten transcendentals 1.0.1 calls, `erfc`, `powi` and decimal texts, each rounded once; the incomplete gamma, and a value's error in ulps |
| `golden.py` | the golden row format (its docstring is the specification), and Rust's `{}` and `{:.N}` and serde_json's text by exact arithmetic |
| `rustsrc.py` | the readers of `rust-old/`: a tokenizer and an item parser that raise on any form they do not know |
| `spec_facts.py`, `spec_facts.txt` | the readers' recorded answers (D15). Every tool reads the record, so deleting `rust-old/` breaks nothing |
| `gen.py`, `digests.txt` | the golden corpus and the generated Cyrius files; the corpus is never committed, its digests are |
| `model/quad.py` | hisab's quadrature rule, bit for bit, from its documented order of operations; its nodes and weights are solved here |
| `model/num.py`, `model/cosmology.py`, `model/background.py` | the bits gate's models: the primitives and errors, the parameter record, presets and windows, and the expansion, growth, distances and times |
| `truth/` | the truth gate's exact mathematics: `real.py` (MPFR at 256 bits), `integrate.py` (double-exponential quadrature to 1e-33), `background.py`, and `cases.py`, what the gate draws |
| `truth_check.py` | P4 and the truth gate: each model against its truth, in K's units |
| `sweep.py` | the bits gate beyond the corpus: rows drawn afresh, or from the ends of every input's range, worked out by the model and replayed by the port |
| `model/power.py`, `model/halo.py` | the models of the transfer functions, P(k), σ(R) and A_s, and of halo.rs |
| `truth/power.py`, `truth/halo.py` | their truths: the fits exactly, σ(R) as the whole integral, Schechter's count as φ* Γ(α + 1, x_min) |
| `truth/sigma.c`, `truth/csigma.py` | σ(R)'s integrals and Halofit's Gaussian moments in C and MPFR at 256 bits, the same algorithm as `truth/power.py`; compiled into `build/oracle/` on first use |
| `model/web.py`, `truth/web.py` | cosmic_web.rs and morphology.rs: voids, Minkowski functionals, Sersic, the scaling relations and star formation |
| `model/orbital.py`, `truth/orbital.py` | the bridge to falak: the halo's record, its pull and falak's integrator about it; and the exact pull, single steps, and whole orbits by their integrals |
| `model/stellar.py`, `truth/stellar.py` | the bridge to tara: tara's main-sequence life and the two searches; and the exact life, turnoff and birth |
| `tara_lives.py`, `tara_lives.txt` | how long 515 stars live, on the main sequence and in all, by tara's own reference model, run from its pinned tag: what a turnoff and a birth stand on. `--check ../tara` works them out again |
| `sersic_fit.py` | Sersic's b_n as nine polynomials, fitted in 256-bit arithmetic to the truth's (M5) |
| `cr_verify.py` | probe P2: ganita's functions over brahmanda's arguments, and `erfc` and the incomplete gamma, against MPFR |
| `targets.py` | builds a program and runs it on ELF, aarch64 and PE, side by side |
| `published.py`, `published.txt` | the 22 published sources at pinned hashes, and the numbers read from them; the files themselves go to `downloads/`, never committed |
| `constants.py` | probe P3: each constant, preset and fit coefficient of 1.0.1 against its source, and every other float literal accounted for |
| `ref128.c`, `ref128.py` | the third reference: every integral in C `__float128`, by tanh-sinh and Levin's u-transform, which the truth does not use. Measured, never gated |
| `model/jsontext.py` | serde_json's text of 1.0.1's serde types, from their recorded declarations: P5's documents, and the JSON golden rows from M1 |
| `milestones.py` | which milestone carries each item, test and bench of the spec, and which have landed: the ledgers read it |
| `emit/` | the golden modules `error`, `json` and `logging`, and the models of serde_json's reader and tracing-subscriber's filter they rest on; `emit/physics.py`, the numeric functions' modules, one a Cyrius file, and `tests/parity_fns.cyr`, the dispatcher that calls them; `emit/orbital.py`, the first bridge's module, and `tests/orbital_truth.cyr`, the exact orbits and two papers' numbers that its suite uses; `emit/stellar.py`, the second's, and `tests/stellar_truth.cyr`, its exact answers; and `emit/examples.py`, what each example prints |

K = 16 since P4 (ADR 004). The truth gate passes every input to a truth as an exact `Real` (4d).
The ledgers are `scripts/surface_parity.py`, `scripts/rust_test_ledger.py` (which writes `docs/development/rust-test-ledger.md`) and
`scripts/upstream_ledger.py`; `scripts/gates.sh` runs them all.

**To change a generated file**, change the generator: `--write`, read the diff, then `--record` and commit `digests.txt`.
**To read something new from the spec**, add a `@fact` reader to `rustsrc.py`, then `spec_facts.py --freeze .`.
**To take a new hisab tag**, change it in `cyrius.cyml`, run `scripts/probes/p1_quad.py`, and compare the golden corpus.

## The golden corpus

| Module | Rows | Class | What it is |
|---|---:|---|---|
| `constants` | 414 | A | the bits of each generated constant, so the replay shows that the compiler reads every literal alike |
| `math` | 6,002 | C, B, A | each primitive 1.0.1 calls, and `erfc`, on specials, the ends of the kernels' branches and brahmanda's ranges; `sin_cos`; and Rust's float methods (`max`, `min`, `total_cmp`, `is_finite`, `sqrt`, `ceil`, `abs`) |
| `text` | 4,755 | A | `{}`, `{:.0}`, `{:.1}`, `{:.4}` and serde_json's text of an f64. P7 prints the same values on every target |
| `error` | 612 | A | BrahmandaError's Display text, read from the spec's `#[error]` attributes; the checks and constructors of error.rs; a message's placeholders (`emit/error.py`) |
| `json` | 2,417 | A | what serde_json writes and reads: an f64 both ways, and 1.0.1's records and unit enums read and written back, refusals included (`emit/json.py`, on `emit/jsonread.py`'s model of serde_json 1.0.157) |
| `logging` | 554 | A | the level that `BRAHMANDA_LOG` and a default give, by `emit/logfilter.py`'s model of tracing-subscriber 0.3.23. `tests/logging.tcyr` replays it |
| `cosmology` | 1,098 | A, B, C | `Cosmology::new` on both sides of each check, the presets, `_eq` and `_clone`; each filter's window and the top hat's derivative on the truth gate's samples and the series' switch-over (`emit/physics.py`) |
| `background` | 3,840 | B, C, Q | E(z), dark energy, growth, the distances and the times: 150 draws of the truth gate's samplers, each kind drawn once for the functions that share it, its edges, and the branch points: z on both sides of −1 and 0, cosmologies that loiter (R25), ages where E² overflows, ΛCDM's shortcut and the age's refusal (`emit/physics.py`) |
| `transfer` | 817 | C | the two Eisenstein & Hu fits and the primordial power on the truth gate's samples, each input on both sides of what validation refuses, Ω_b = 0 and Ω_b = Ω_m, the k where j₀ is taken as 1; and G(y) on both sides of R22's switch (`emit/physics.py`) |
| `power` | 1,340 | Q | A_s, P(k, z), σ(R, z) for each filter, and σ with its slope, on one draw of the truth gate's sampler that they share, so that each cosmology's A_s is worked out once; R at 0, below 2e-308 and at the extremes, z on both sides of −1, n_s on both sides of −3, of R26's −1.5 and of 4, no matter, and numbers that are no filter (`emit/physics.py`) |
| `halo` | 2,131 | A, B, C, Q | the NFW profile on both sides of R1's switch and down to where the mass underflows, the virial relations, `HaloProperties` and its `_eq`, the peak height and the accretion histories (`emit/physics.py`) |
| `mass_function` | 1,398 | C, Q | the three mass functions and three biases, on σ's shared cosmologies and redshifts with masses drawn as the truth gate draws them, and Tinker's two private fits (`emit/physics.py`) |
| `sham` | 644 | C, Q, D | the Schechter function and its count on the truth gate's samples, both sides of where the count is 0 and of x = 1, and slopes whose integral overflows; a halo's abundance, near 1e16 M☉ and at z = 6.5 too; and SHAM's match, its refusals and brackets (`emit/physics.py`) |
| `cosmic_web` | 1,886 | A, B, C, Q | the classifications over every order of their eigenvalues, ties, zeros of both signs, eigenvalues in SI units and both sides of the thresholds; the void functions, on both sides of the first crossing's x = 0.276; ξ, δ and the Minkowski functionals (`emit/physics.py`) |
| `morphology` | 1,586 | A, B, C, Q | Sersic's b_n on both sides of each piece's end and at the extremes, the profile, the scaling relations, ψ(z), the stellar mass density, and GalaxyProperties' `_eq` (`emit/physics.py`) |
| `halofit` | 121 | Q | Halofit's P(k, z) on the truth gate's samples: k and z at their edges, spectra that never go nonlinear, and n_s on both sides of −1.5 and down to −2.95 (`emit/physics.py`) |
| `angular` | 662 | B, C, Q | Limber's C_l, with l and z_max at their edges, universes that loiter, and what ADR 003's rows 50 to 52 refuse; the Sachs-Wolfe effect; and the integrated one, between neighbouring redshifts too (`emit/physics.py`) |
| `orbital` | 1,550 | A, C | the bridge to falak: the record on the truth gate's samples, on both sides of each refusal, and where the concentration's square underflows; the pull inside, at and past the edge, at the centre, and of records that are no halo; runs by falak, forwards and back; `_eq`, and the record's JSON (`emit/orbital.py`). `tests/orbital.tcyr` replays it, since `modules.txt` lists the core's |
| `stellar` | 2,266 | C | the bridge to tara: the main-sequence and whole lives of 515 stars, which hold tara itself to what the other rows stand on; turnoffs and births on the truth gate's samples, some in cosmologies that loiter or have a hump, births in universes of dark energy alone and of a star as old as the universe, and both sides of each refusal (`emit/stellar.py`). `tests/stellar.tcyr` replays it |

`tests/parity.tcyr` replays every module that `modules.txt` lists, bit for bit on the three targets (M1). `src/constants.cyr`,
the `src/*_data.cyr` files, `tests/parity_const.cyr`, `tests/parity_fns.cyr`, `tests/orbital_truth.cyr` and `tests/stellar_truth.cyr` are generated by `gen.py` and committed.
