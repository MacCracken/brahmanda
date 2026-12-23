#!/usr/bin/env bash
# brahmanda — the full gate run (port plan §7): the lock, the reference and both gates, the build and bundle, the suites on three
# targets, the probes, hygiene, the ledgers, then benches, fuzzing, coverage and the audit. Every milestone ends with it whole.
#
#   bash scripts/gates.sh                                                          # everything; logs in build/gates/
#   mkdir -p build/gates && bash scripts/gates.sh > build/gates/gates.log 2>&1     # the whole run in one file
#   bash scripts/gates.sh suites                                                   # one part, or several
#
# The parts are for CI, which gives each a runner of its own (.github/workflows/ci.yml): reference (the corpus, the records and the
# ledgers), truth-1 and truth-2 (half the truth gate's cases each), suites (the build, the bundle, the examples, the suites on ELF,
# and the probes), foreign (the suites on aarch64 and as PE, held to ELF's output) and last (benches, fuzzing, coverage, the audit).
# Between them they are the whole run, and `reference` fails if ci.yml does not name every one.
#
# Rules (CLAUDE.md, port plan §7), falak 2.0.1's gates.sh re-pointed:
# - the lock is checked first: a build re-vendors lib/, so a later check would pass a lib/ a build had already repaired;
# - the gate verifies and never repairs: a stale generated file or bundle fails, and stays as it was;
# - cyrius steps run one at a time (builds share lib/ and build/), so wine and qemu never run together;
# - the read-only Python and C checks run beside them, a few at once, and every one is joined before anything that benchmarks.
#   A step's order in the log is not its order in time: ">>>" says when one starts, "===" is its verdict;
# - a wine run can lose its output and still exit 0, so each target's test log must equal ELF's, and every warning counts;
# - a check whose sources are not here (rust-old/, the published ones, a checkout of pramana or tara) is SKIPped by name, never passed
#   silently; a part of the library that is missing fails;
# - everything is written under build/ and tests/golden/; nothing is staged; no Rust is compiled or run.
#
# Not here, because they are measured and never gated: scripts/oracle/ref128.py (the __float128 integrals, ADR 004),
# scripts/probes/p4_rules.py and p4_sigma.py (P4's records of how the rules were chosen) and p6_cost.py (speed). The truth gate
# runs at 200 rows a case and at least 8 for the dear ones; the record's runs are larger (port-parity.md).
set -u
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
cd "$ROOT" || exit 2
ALL="reference truth-1 truth-2 suites foreign last"
for p in "$@"; do
    case " $ALL " in *" $p "*) ;; *) echo "usage: bash scripts/gates.sh [part ...], of: $ALL"; exit 2 ;; esac
done
PARTS=${*:-$ALL}
want() { # want <part ...> : is one of them asked for?
    local p
    for p in "$@"; do
        case " $ALL " in *" $p "*) ;; *) echo "gates.sh: there is no part $p"; exit 2 ;; esac # misspelt here, its steps would never run
        case " $PARTS " in *" $p "*) return 0 ;; esac
    done
    return 1
}
OUT=$ROOT/build/gates
mkdir -p "$OUT"
rm -rf "$OUT/steps"
mkdir -p "$OUT/steps"
export WINEDEBUG=-all
for v in $(compgen -e); do # the gate builds what the manifest says
    case $v in CYRIUS_HOME) ;; CYRIUS_*) unset "$v" ;; esac
done
ulimit -c 0 # a crash under qemu would leave a core of about 270 MB
shopt -s nullglob
PY="python3 -I -B"
CORES=$(nproc)
BESIDE=$((CORES / 4 > 1 ? CORES / 4 : 1)) # how many checks run beside the cyrius chain at once
HALF=$((CORES / 2 > 1 ? CORES / 2 : 1))   # the truth gate's workers: the host is shared

LIMIT=${LIMIT:-1500}                      # seconds a step may take: over twice the longest, the truth gate on four cores

FAILED=()
SKIPPED=()
TIMES=()
T0=$(date +%s)
fail() { # fail <what> [its log]
    FAILED+=("$1")
    echo "--- FAILED: $1"
    if [ -n "${2:-}" ] && [ -s "$2" ]; then tail -15 "$2" | sed 's/^/    | /'; fi
}
skip() { SKIPPED+=("$1"); echo "=== SKIP: $1"; }
starts() { printf '>>> %(%H:%M:%S)T %s\n' -1 "$1"; }
took() { awk -v a="$1" -v b="$2" 'BEGIN { printf "%.1f", b - a }'; }
warnings() { grep -ci 'warning' "$1"; }

report() { # report <name> <want rc> <pattern that must appear> : the step's verdict, from its log, status and times
    local log=$OUT/steps/$1.out rc start end
    read -r rc start end < "$OUT/steps/$1.rc"
    echo "=== $1"
    grep -E "$3" "$log" | tail -3
    echo "--- exit $rc ($(took "$start" "$end") s)"
    TIMES+=("$(printf '%7.1f' "$(took "$start" "$end")") s  $1")
    if [ "$rc" -ne "$2" ]; then
        fail "$1 (exit $rc, want $2)" "$log"
    elif ! grep -qE "$3" "$log"; then
        fail "$1 (no verdict: nothing matches /$3/)" "$log"
    elif grep -q 'Traceback (most recent call last)' "$log"; then
        fail "$1 (a Python traceback)" "$log"
    fi
    while read -r rc; do skip "$1, in part: $rc"; done < <(grep -E '(^|: )SKIP |[1-9][0-9]* .*unverified' "$log") # what it could not look at
}
do_step() { # do_step <name> <cmd...> : run it, keeping its log, status and times
    local name=$1 start rc
    shift
    start=$(date +%s.%N)
    timeout --foreground -k 10 "$LIMIT" "$@" > "$OUT/steps/$name.out" 2>&1 # a step that hangs ends with 124, by its name
    rc=$?
    echo "$rc $start $(date +%s.%N)" > "$OUT/steps/$name.rc"
}
run() { # [WANT=rc] run <name> <pattern> <cmd...>
    local name=$1 pat=$2
    shift 2
    starts "$name"
    do_step "$name" "$@"
    report "$name" "${WANT:-0}" "$pat"
}
clean() { # clean <step> : no warning in its log
    local n
    n=$(warnings "$OUT/steps/$1.out")
    [ "$n" -eq 0 ] || fail "$1 ($n warnings)" "$OUT/steps/$1.out"
}
BG=()
beside() { # beside <name> <pattern> <cmd...> : a read-only step that runs beside the chain; `join` reports it
    local name=$1
    BG+=("$name|$2")
    shift 2
    while [ "$(jobs -rp | wc -l)" -ge "$BESIDE" ]; do wait -n; done
    starts "$name, beside the rest"
    do_step "$name" nice -n 5 "$@" &
}
join() {
    local b left=
    for b in "${BG[@]}"; do [ -f "$OUT/steps/${b%%|*}.rc" ] || left+=" ${b%%|*}"; done
    [ -z "$left" ] || starts "waiting for$left"
    wait
    for b in "${BG[@]}"; do report "${b%%|*}" 0 "${b#*|}"; done
    BG=()
}
lib_digest() { { find lib -type f | LC_ALL=C sort; echo cyrius.lock; } | xargs sha256sum | sha256sum; }
staged() { git diff --cached 2> /dev/null | sha256sum; } # the maintainer may have staged work; a run must not
stop_if_failed() {
    [ "${#FAILED[@]}" -eq 0 ] && return
    echo "=== stopped: $1"
    printf '=== FAILED: %s\n' "${FAILED[@]}"
    exit 1
}

echo "=== brahmanda gates at $(git rev-parse --short HEAD 2> /dev/null): $(cyrius version 2>&1 | head -1), $(python3 --version)"
for tool in qemu-aarch64 wine gcc; do
    command -v "$tool" > /dev/null || { echo "gates.sh: $tool is required (three targets; the truth's C engine)"; exit 2; }
done

# ── 0. The lock ─────────────────────────────────────────────────────────────────────────────────────────────────────
LIB0=$(lib_digest)
STAGED0=$(staged)
# With every feature on: without them an optional dependency is skipped, and its tag could move in cyrius.cyml alone. cyrius says nothing of
# one that no feature reaches, or of a feature whose dependency is misspelt, so they are counted. Then without: hisab alone. A bridge's
# library that is no longer optional would go to every consumer, and take the core's list of stdlib leaves with it.
FEATURES=$(sed -n '/^\[features\]/,/^\[/s/^[[:space:]]*\([A-Za-z0-9_-]*\)[[:space:]]*=.*/\1/p' cyrius.cyml | grep -v '^default$' | paste -sd,)
run deps-locked "^$(grep -c '^\[deps\.' cyrius.cyml) deps resolved\$" cyrius deps --locked --features "$FEATURES"
run deps-locked-core '^1 deps resolved$' cyrius deps --locked
stop_if_failed "lib/ or cyrius.lock is not what the pin resolves, and a build would write over it"

# ── 1. The corpus, while the library is built ───────────────────────────────────────────────────────────────────────
run gen-committed '^gen --committed: .* 0 not current$' $PY scripts/oracle/gen.py --committed .
stop_if_failed "a committed generated file is stale, and writing the corpus would repair it"
if want reference suites foreign last; then # it writes only what differs, so no build beside it reads half a file
    beside gen-write '^gen --write: ' $PY scripts/oracle/gen.py --write .
fi

# ── 2. The build and the bundle ─────────────────────────────────────────────────────────────────────────────────────
if want suites; then
    run build 'OK \(' cyrius build src/main.cyr build/brahmanda
    clean build
    run scaffold-runs '^brahmanda ready$' ./build/brahmanda
    if grep -q '^\[lib' cyrius.cyml; then
        run distlib-check 'current: dist/brahmanda.cyr' cyrius distlib --check
        # It only warns of a name that nothing defines, and a consumer would meet it at a call. The core, which is checked first, has none. A
        # bridge's are the core's and its library's (ADR 008), so an example has to build each bridge, and below it must do so without a warning.
        sed '/current: dist\/brahmanda\.cyr/q' "$OUT/steps/distlib-check.out" > "$OUT/steps/distlib-check-core.out"
        if grep -q 'undefined' "$OUT/steps/distlib-check-core.out"; then
            fail "distlib-check (the bundle uses a name nothing defines)" "$OUT/steps/distlib-check-core.out"
        fi
        for f in dist/brahmanda-*.cyr; do # what is in dist/ is what a release publishes
            grep -qxF "  current: $f" "$OUT/steps/distlib-check.out" || fail "$f (no [lib.<name>] in cyrius.cyml makes it, or it is not current)"
            built=
            for e in $(grep -lxF "include \"$f\"" docs/examples/*.cyr /dev/null); do [ -f "${e%.cyr}.expected" ] && built=$e; done
            [ -n "$built" ] || fail "$f (no example with an .expected includes it)"
        done
        # The bundle as a consumer takes it: included alone, built without a warning, and run on each target, with events and without.
        cat > "$OUT/consumer.cyr" << 'EOF'
include "dist/brahmanda.cyr"

alloc_init();
#ifdef BRAHMANDA_LOGGING
print_num(brahmanda_log_init());
println(" is the level");
#endif
println("brahmanda bundle ready");
sys_exit_group(0);
EOF
        for t in elf aarch64 pe; do
            case $t in
                elf) flag=() how=() ;;
                aarch64) flag=(--aarch64) how=(qemu-aarch64) ;;
                pe) flag=(--win) how=(wine) ;;
            esac
            for d in plain logging; do
                if [ $d = logging ] && ! [ -f src/logging.cyr ]; then
                    [ $t = elf ] && fail "the bundle with logging (there is no src/logging.cyr)"
                    continue
                fi
                [ $d = plain ] && define=() || define=(-D BRAHMANDA_LOGGING)
                run "consumer-$t-$d-build" 'OK \(' cyrius build "${flag[@]}" "${define[@]}" build/gates/consumer.cyr "build/gates/consumer-$t-$d"
                clean "consumer-$t-$d-build"
                run "consumer-$t-$d" '^brahmanda bundle ready' env BRAHMANDA_LOG=warn,brahmanda=debug "${how[@]}" "build/gates/consumer-$t-$d"
                if [ $d = logging ] && ! grep -q '^4 is the level' "$OUT/steps/consumer-$t-$d.out"; then
                    fail "consumer-$t-$d (BRAHMANDA_LOG did not reach brahmanda)" "$OUT/steps/consumer-$t-$d.out"
                fi
                if [ $d = logging ]; then # "off" asks for level 0, which must not be taken for no request
                    run "consumer-$t-off" '^0 is the level' env BRAHMANDA_LOG=off "${how[@]}" "build/gates/consumer-$t-$d"
                fi
            done
        done
    else
        fail "the bundle and its consumers (cyrius.cyml has no [lib])"
    fi

    # The examples, as a consumer builds them: no warning, and on each target the output the model gives.
    examples=(docs/examples/*.expected)
    [ "${#examples[@]}" -gt 0 ] || fail "the examples (docs/examples has no .expected)"
    for e in "${examples[@]}"; do
        e=$(basename "$e" .expected)
        for t in elf aarch64 pe; do
            case $t in
                elf) flag=() how=() ;;
                aarch64) flag=(--aarch64) how=(qemu-aarch64) ;;
                pe) flag=(--win) how=(wine) ;;
            esac
            run "example-$e-$t-build" 'OK \(' cyrius build "${flag[@]}" "docs/examples/$e.cyr" "build/gates/$e-$t"
            clean "example-$e-$t-build"
            run "example-$e-$t" '.' "${how[@]}" "build/gates/$e-$t"
            if ! diff <(tr -d '\r' < "$OUT/steps/example-$e-$t.out") "docs/examples/$e.expected" > "$OUT/steps/example-$e-$t.diff"; then
                fail "example-$e-$t (its output is not docs/examples/$e.expected)" "$OUT/steps/example-$e-$t.diff"
            fi
        done
    done
    run doc-code-self-test '^doc_code --self-test: [1-9][0-9]* of [1-9][0-9]* cases pass$' $PY scripts/doc_code.py . --self-test
    run doc-code '^doc code: [1-9][0-9]* blocks, 0 problems$' $PY scripts/doc_code.py .
fi
join
stop_if_failed "the corpus or the build is not right, and what follows stands on both"

# ── 2b. The reference: the light checks first, since a dear one holds its place beside the chain for minutes ────────
if want reference; then
    ci=$(sed -n 's/^ *part: \[\(.*\)\]$/\1/p' .github/workflows/ci.yml | tr -d ',') # a part CI does not name would never run there
    [ "$ci" = "$ALL" ] || fail "ci.yml's parts are \"$ci\", and the gate's \"$ALL\""
    # Not beside the chain: it reads lib/, which a build writes again.
    if [ -d ../pramana ]; then # src/special*.cyr against the pinned tag; without the checkout, the kernels and the sums (and a SKIP)
        run vendor-check '^vendor_pramana --check: [0-9]+ files.*, 0 not (as recorded|current)' $PY scripts/vendor_pramana.py --check ../pramana
    else
        run vendor-check '^vendor_pramana --check: [0-9]+ files.*, 0 not (as recorded|current)' $PY scripts/vendor_pramana.py --check
    fi
    if [ -d ../tara ]; then # the lives that the stellar bridge's rows stand on, against the pinned tag's own model
        beside tara-lives '^tara_lives --check: [1-9][0-9]* stars of tara .*, as recorded$' $PY scripts/oracle/tara_lives.py --check ../tara
    else
        skip "tara_lives.py --check (no checkout of tara beside this one)"
    fi
    beside gen-digests 'every digest as recorded$' $PY scripts/oracle/gen.py --digests .
    beside mpfr-self '^mpfr_ref: self-checks pass' $PY scripts/oracle/mpfr_ref.py
    beside mpfr-ref '^mpfr_ref --check: [1-9][0-9]* .* 0 failed' $PY scripts/oracle/mpfr_ref.py --check .
    beside golden-self '^golden: self-checks pass' $PY scripts/oracle/golden.py
    if [ -d rust-old ]; then # the spec is read as text until the maintainer deletes it after 2.0; its facts are recorded
        beside spec-facts '^spec_facts --check: [1-9][0-9]* facts .* 0 differ from the record$' $PY scripts/oracle/spec_facts.py --check .
    else
        skip "spec_facts.py --check (rust-old/ is gone: the record stands for it)"
    fi
    beside constants '^constants: .* 0 problems$' $PY scripts/oracle/constants.py --check .
    beside constants-self-test '^constants --self-test: [1-9][0-9]* numbers .* 0 not reported$' $PY scripts/oracle/constants.py --self-test
    beside literals-self-test 'cases pass$' $PY scripts/literals.py --self-test
    beside literals '^literals --complete: .* 0 problems$' $PY scripts/literals.py --complete .
    beside surface-self-test 'ok \(' $PY scripts/surface_parity.py --self-test
    beside surface-parity '^surface parity: .* 0 problems$' $PY scripts/surface_parity.py . --complete
    beside test-ledger-self-test 'ok \(' $PY scripts/rust_test_ledger.py --self-test
    beside test-ledger '^rust test ledger: .* 0 problems$' $PY scripts/rust_test_ledger.py . --complete
    beside upstream-self-test 'ok \(' $PY scripts/upstream_ledger.py --self-test
    beside upstream-ledger '^upstream ledger: .* 0 problems' $PY scripts/upstream_ledger.py --check
    beside doc-moved '^m7_moved --check: [1-9][0-9]* rows .* 0 differ$' $PY scripts/probes/m7_moved.py --check
    beside doc-links '^doc links: [1-9][0-9]* .* 0 broken, [0-9]* names, 0 unknown$' $PY scripts/doc_links.py .
    if [ -d scripts/oracle/downloads ]; then
        beside published '^published --check: .* 0 differ from the record$' $PY scripts/oracle/published.py --check .
    else
        skip "published.py --check (the published sources are not here: scripts/oracle/published.py --fetch .)"
    fi
    beside gen-check '^gen --check: .* 0 not current$' $PY scripts/oracle/gen.py --check .
fi
# The truth gate (ADR 004): every formula of the port's model against its exact value, within K. In CI each half has a runner to itself.
truth() { # truth <step> <workers> <share>
    beside "$1" '^truth_check: [1-9][0-9]* cases, [1-9][0-9]* rows, 0 past the bound K = 16\.0$' \
        $PY scripts/oracle/truth_check.py . --rows 200 --floor 8 --workers "$2" --share "$3"
}
if want truth-2; then # the exact integrals of σ come from C: the same ones by the Python they were written from
    beside truth-engines '^truth_check --engines: [1-9][0-9]* integrals, .* 0 past 1e-60$' $PY scripts/oracle/truth_check.py . --engines --workers "$HALF"
fi
if want truth-1 && want truth-2; then
    truth truth-check "$HALF" 1/1
elif want truth-1; then
    truth truth-check-1 "$CORES" 1/2
elif want truth-2; then
    truth truth-check-2 "$CORES" 2/2
fi

# ── 3. The suites: ELF, ELF --bounds, aarch64 (qemu), PE (wine) ─────────────────────────────────────────────────────
suites=$(find tests -name '*.tcyr' | wc -l)
told() { tr -d '\r' < "$1" | grep -vE '^note:|^ +note:'; } # a log less the compiler's own notes
targets=()
if want suites foreign; then targets+=(elf); fi # ELF's output is what the others are held to
if want suites; then targets+=(bounds); fi
if want foreign; then targets+=(aarch64 win); fi
for t in "${targets[@]}"; do
    [ $t = elf ] && flag=() || flag=("--$t")
    run "test-$t" "^$suites passed, 0 failed\$" cyrius test "${flag[@]}"
    log=$OUT/steps/test-$t.out
    clean "test-$t"
    # Each suite's own summary: one that asserted nothing, or whose output was lost, has none.
    n=$(tr -d '\r' < "$log" | grep -cE '^[1-9][0-9]* passed, 0 failed \([1-9][0-9]* total\)$')
    [ "$n" -eq "$suites" ] || fail "test-$t ($n of $suites suites have a clean summary)" "$log"
    if [ $t != elf ] && ! diff <(told "$OUT/steps/test-elf.out") <(told "$log") > "$OUT/steps/test-$t.diff"; then
        fail "test-$t (its output differs from ELF's)" "$OUT/steps/test-$t.diff"
    fi
done

if want suites; then
    for f in dist/brahmanda-*.cyr; do # modules.txt lists the core's golden rows alone: a bridge's own suite has to replay the bridge's, every one
        name=${f#dist/brahmanda-} name=${name%.cyr}
        n=$(sed -n 's/^# rows: \([1-9][0-9]*\)$/\1/p' "tests/golden/$name.tsv" 2> /dev/null)
        run "replay-$name" "^parity summary: ${n:-(no golden)} rows, ${n:-(no golden)} ok, 0 failing\$" cyrius test "tests/$name.tcyr"
    done
    # The suites again with the spans compiled in: every one is built, on every way out of its function, and no result changes.
    run test-logging "^$suites passed, 0 failed\$" cyrius test -D BRAHMANDA_LOGGING
    clean test-logging
    diff <(told "$OUT/steps/test-elf.out") <(told "$OUT/steps/test-logging.out") > "$OUT/steps/test-logging.diff" \
        || fail "test-logging (its output differs from ELF's)" "$OUT/steps/test-logging.diff"

    # ── 4. The probes and the correctly rounded functions, on the three targets ─────────────────────────────────────────
    run probes '^probes: all pass$' bash scripts/probes/run.sh
    run json '^p5_json pe: [1-9][0-9,]* documents of 8 types and [1-9][0-9,]* values, 0 differ$' $PY scripts/probes/p5_json.py
    run cr-verify '^cr_verify: [1-9][0-9,]* arguments on each of 3 targets, 0 problems$' $PY scripts/oracle/cr_verify.py --quick
    WANT=1 run cr-verify-tampered ', 1 problems \(one result tampered\)$' $PY scripts/oracle/cr_verify.py --quick --only ln --tamper ln --targets elf
    run hygiene '^hygiene: .* 0 failures$' bash scripts/hygiene.sh
fi
join

# ── 5. Alone: benches, fuzzing, coverage, the audit ─────────────────────────────────────────────────────────────────
if want last; then
    run bench '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius bench
    clean bench
    run fuzz '^=== [1-9][0-9]* passed, 0 failed ===$' cyrius fuzz --poison=ab --bounds
    clean fuzz
    if grep -qE '^(pub(lic)? )?fn brahmanda_' src/*.cyr; then
        run coverage 'Functions executed' cyrius coverage --exec --min 80
    else
        fail "coverage (src/ has no public function: there is nothing to measure)"
    fi
    run audit 'ok: lint clean' cyrius audit
fi

# ── 6. What the run must not have changed ───────────────────────────────────────────────────────────────────────────
[ "$LIB0" = "$(lib_digest)" ] || fail "lib/ or cyrius.lock changed during the run"
[ "$STAGED0" = "$(staged)" ] || fail "the run changed what is staged (the maintainer does all git)"

echo "=== step times"
printf '%s\n' "${TIMES[@]}" | sort -rn | head -12
echo "=== total $(($(date +%s) - T0)) s, ${#TIMES[@]} steps"
[ "${#SKIPPED[@]}" -eq 0 ] || printf '=== SKIPPED: %s\n' "${SKIPPED[@]}"
if [ "${#FAILED[@]}" -gt 0 ]; then
    printf '=== FAILED: %s\n' "${FAILED[@]}"
    exit 1
fi
if [ "$PARTS" = "$ALL" ]; then echo "=== every gate passed"; else echo "=== every gate of $PARTS passed"; fi
