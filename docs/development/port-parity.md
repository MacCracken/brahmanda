# Port parity: the probes' records

What was measured, how, and what it decided. The plan's probe list is [§5 step 4](brahmanda-port-plan.md). The worst truth rows and class F
reports join as modules land.

## P1 — the language forms, and hisab's rule (2026-12-21, cyrius 6.7.24, hisab 3.6.0)

**Forms** (`scripts/probes/p1_lang.cyr`): 42 checks on raw bits, 0 failed, with the same output on x86_64 ELF, aarch64 (qemu) and PE (wine).
They cover plan §2: records of four values, copies and `_clone`; a pointer to three f64s, and a pointer with a count; a flag and fields for
an enum with data; `max`, `total_cmp` and `is_finite` on the stdlib's helpers; positional literals; an enum with a `_ =>` arm; `u32`'s range;
an error record that may be 0; and a result laid over its argument.

**The A_s cache** (D11): 8 threads meet at each of 500 empty caches, wait for one another, and ask for the value. In every run they filled
the 500 caches 2,000 to 4,000 times, so most were raced by several threads. Every thread read or worked out the same bits, and every cache
ended with them, on all three targets. No lock is needed. The aarch64 run is qemu on an x86 host, whose memory order is stronger than a
real aarch64's: the release and acquire pair is there by the language's contract, and this run cannot prove it needed.

**Two facts that shape the modules:**
- **On a `*T`, `p + n` steps n records, not n bytes, without a warning.** The probe's first version raised its flag at
  `c + offsetof(T, flag)`: that wrote 32 records past the cosmology, and crashed the PE build. A field's address is taken from an untyped
  copy: `var a = c; a + offsetof(T, flag)`. It is a rule in `CLAUDE.md` now.
- **hisab's public names have no prefix** (`minkowski` is one). A name of brahmanda's that equals one is a compile error, which D5's prefix
  avoids.

**Quadrature** (`scripts/probes/p1_quad.py`): **263 results on each target, 0 differ from the golden model** (`scripts/oracle/model/quad.py`),
at 0 ulp. The integrands are 1.0.1's: distance and lookback time at 13 redshifts in five cosmologies, age, stellar mass density, σ²(R) and
its slope at seven radii, and a rule inside a rule. The model is written from hisab's documented order of operations, with nodes and weights
solved to 100 digits.
- **The rule's frame for tiny intervals is covered now**, which §5 step 0 had left open: panels on both sides of DBL_MIN, down to z = 2^-1074.
  So are an interval wider than DBL_MAX, a sum that overflows, and an infinite sample.
- **An integrand is `f(ctx, x: f64): f64`.** It needs no word conversions, and gives the same bits as D10's form that returned a word.
- A failure inside an integrand reaches the result as a NaN, and the context keeps its code and place.
- Nothing is allocated: 0 bytes over every integral and 20,000 more.
- **Planted faults**: without the frame 12 rows move, without the compensation 117, with one weight an ulp off 12, without the rule for an
  overflowed sum 3. A changed `lib/hisab.cyr` does not compile at all, because builds are `--locked`.

## P2 — the math functions (2026-12-21, ganita 1.5.1 in cyrius 6.7.24, pramana 2.0.2, MPFR 4.2.2)

`scripts/oracle/cr_verify.py`, the full run: **3,035,108 arguments on each of the three targets, 0 mismatches**, and the same bits on every
target.

| Whose | Function | Arguments a target | Result |
|---|---|---:|---|
| ganita | `exp` | 181,108 | correctly rounded |
| ganita | `expm1` | 180,902 | correctly rounded |
| ganita | `ln` | 201,654 | correctly rounded |
| ganita | `log1p` | 200,622 | correctly rounded |
| ganita | `log10` | 201,654 | correctly rounded |
| ganita | `sin` | 200,723 | correctly rounded |
| ganita | `sincos` | 200,723 | correctly rounded |
| ganita | `cbrt` | 195,020 | correctly rounded |
| ganita | `pow` | 400,441 | correctly rounded; the spec's 24 literal exponents, 10^y, and `powi`'s −4, −2, 3 and 4 among them |
| pramana | `erfc` | 1,012,041 | correctly rounded, over the whole domain. The fast path declined 25,710; the accurate path was forced on 9,927 |
| pramana | P(a, x), Q(a, x) | 60,220 | within 0.66 and 0.67 ulp (mean 0.24 and 0.23), a from 1e-3 to 1e5, 45 % of them beside b_n |

- **The copies are made by a script** (`scripts/vendor_pramana.py`): 38 functions and 29 tables from the tag, at pinned hashes. The 27
  kernels under them are ganita's own, and the script checks that ganita's text is pramana's.
- **Planted faults**: 11 in the two copied files. The suite and the verifier catch six. The other five cannot change a result: a wider
  threshold only sends more arguments to the accurate path, 2 − 2^-53 rounds to 2 as 2 − 2^-54 does, either branch is accurate at x = 1.1, and
  two constants act below 2^-102. The files' recorded hashes catch all 11.
- The self-test (`--tamper`) reports a planted error and exits 1, for a rounded function and for the gamma.

## P7 — Rust's text of an f64 (2026-12-21, `float_text` and bayan in cyrius 6.7.24)

`scripts/probes/p7_text.py`: **23,773 values in 8 forms on each target, 0 differ** from `golden.py`'s exact arithmetic. `{}` and serde_json's
form are held by both libraries, and `{:.N}` by `float_text` at N = 0, 1, 4 and 17.
- **`lib/float_text.cyr` has every form brahmanda prints**, so M1 takes numbers' text from it alone. bayan stays for the JSON tree.
- 1.0.1 puts an f64 in a message in two places, and both times it is a NaN or an infinity. So no repaired value can appear in a message, and
  D8's exception for them is empty.
