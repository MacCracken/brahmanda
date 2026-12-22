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
python3 -I -B scripts/literals.py --check .                # every float literal in src/ has the spec's value
bash scripts/probes/run.sh                                 # the gated probes, P1 and P7 (about 12 s)
```

| File | What it holds |
|---|---|
| `mpfr_ref.py` | the ten transcendentals 1.0.1 calls, `erfc`, `powi` and decimal texts, each rounded once; the incomplete gamma, and a value's error in ulps |
| `golden.py` | the golden row format (its docstring is the specification), and Rust's `{}` and `{:.N}` and serde_json's text by exact arithmetic |
| `rustsrc.py` | the readers of `rust-old/`: a tokenizer and an item parser that raise on any form they do not know |
| `spec_facts.py`, `spec_facts.txt` | the readers' recorded answers (D15). Every tool reads the record, so deleting `rust-old/` breaks nothing |
| `gen.py`, `digests.txt` | the golden corpus and the generated Cyrius files; the corpus is never committed, its digests are |
| `model/quad.py` | hisab's quadrature rule, bit for bit, from its documented order of operations; its nodes and weights are solved here |
| `cr_verify.py` | probe P2: ganita's functions over brahmanda's arguments, and `erfc` and the incomplete gamma, against MPFR |
| `targets.py` | builds a program and runs it on ELF, aarch64 and PE, side by side |
| `published.py`, `published.txt` | the 20 published sources at pinned hashes, and the numbers read from them; the files themselves go to `downloads/`, never committed |
| `constants.py` | probe P3: each constant, preset and fit coefficient of 1.0.1 against its source, and every other float literal accounted for |

To come in M0: `truth/` (the truth gate's exact models), the rest of `model/`, and the `__float128` integrations (P4).

**To change a generated file**, change the generator: `--write`, read the diff, then `--record` and commit `digests.txt`.
**To read something new from the spec**, add a `@fact` reader to `rustsrc.py`, then `spec_facts.py --freeze .`.
**To take a new hisab tag**, change it in `cyrius.cyml`, run `scripts/probes/p1_quad.py`, and compare the golden corpus.

## The golden corpus

| Module | Rows | Class | What it is |
|---|---:|---|---|
| `math` | 3,769 | C | each primitive 1.0.1 calls, and `erfc`, on specials, the ends of the kernels' branches and brahmanda's ranges. M1's `mathx` replays it |
| `text` | 4,755 | A | `{}`, `{:.0}`, `{:.1}`, `{:.4}` and serde_json's text of an f64. P7 prints the same values on every target |
