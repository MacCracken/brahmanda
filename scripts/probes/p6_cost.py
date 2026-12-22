"""P6 (port plan §5 step 4): what brahmanda will cost in Cyrius: a floor for each of 1.0.1's 25 benches, before any module exists.

    python3 -I -B scripts/probes/p6_cost.py            # count, time the primitives, predict (run it alone on the host)
    python3 -I -B scripts/probes/p6_cost.py --counts   # the counts alone

The model counts every transcendental a bench's call makes, in the port's form of each function (the repairs of P4 included). A sine
and a cosine of one argument are one sin_cos; `powi` is counted by its exponent: n = 2 is one product and costs nothing here, 3 to 40
is the integer form ADR 005 takes from tara, and the rest go to `pow`. √ is an instruction and is not counted. Each primitive is
then timed in Cyrius on x86_64 ELF over 1,024 arguments of the size brahmanda passes: ganita's functions, pramana's `erfc` and
incomplete gamma as `src/special.cyr` has them, and `powi` as falak's `src/mathx.cyr` has it, which M1 copies. The figure is the
least of 7 processes on one pinned core, each the least of 51 rounds that alternate the primitives, less the loop's own floor. The
prediction is counts × cost: arithmetic, calls and branches come on top, so a twin cannot beat it without fewer calls. The run
prints the host's load before and after, and says so when the host was not quiet. (falak 2.0.1's script, re-pointed.)

SHAM's halo abundance was on a provisional rule when this ran, 16 panels over log M; M4 settled it (R24), at under half the mass functions.
"""
import array
import os
import random
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "scripts" / "oracle"))

import mpfr_ref as M  # noqa: E402
from model import background as MB, cosmology as MC, halo as MH, num, power as MP, web as MW  # noqa: E402

WORK = ROOT / "build" / "p6"
QUIET = 1.5                                 # the 1-minute load average above which the timings are an order and not figures
# primitive → (the Cyrius call, how its arguments are drawn)
PRIMS = {
    "exp": ("ganita_f64_exp_cr(x)", lambda r: r.uniform(-20.0, 5.0)),
    "exp_m1": ("ganita_f64_expm1_cr(x)", lambda r: r.uniform(-3.0, 0.0)),
    "ln": ("ganita_f64_ln_cr(x)", lambda r: r.uniform(1e-3, 1e3)),
    "ln_1p": ("ganita_f64_log1p_cr(x)", lambda r: r.uniform(0.0, 10.0)),
    "log10": ("ganita_f64_log10_cr(x)", lambda r: r.uniform(1e6, 1e16)),
    "cbrt": ("ganita_f64_cbrt(x)", lambda r: r.uniform(1e6, 1e16)),
    "powf": ("ganita_f64_pow_cr(x, -0.763)", lambda r: r.uniform(0.01, 100.0)),
    "powi 3–40": ("_p6_powi(x, 3)", lambda r: r.uniform(0.1, 10.0)),
    "sin": ("ganita_f64_sin_cr(x)", lambda r: r.uniform(0.0, 100.0)),
    "cos": ("ganita_f64_cos_cr(x)", lambda r: r.uniform(0.0, 100.0)),
    "sin_cos": ("", lambda r: r.uniform(0.0, 100.0)),
    "erfc": ("_brahmanda_cm_erfc(x)", lambda r: r.uniform(0.0, 5.0)),
    "gamma_pq": ("", lambda r: r.uniform(0.5, 20.0))}
GAMMA_X = (0.8, 1.2)                        # the incomplete gamma's x over its a, as Sersic's root asks for it


def benches():
    """[(criterion name, the call, the call that warms what the bench warms)] with benches/benchmarks.rs's inputs."""
    c = MC.planck2018()
    warm = lambda: MP.power_spectrum_amplitude(c)                                    # noqa: E731
    cold = lambda: MP._A_S.clear()                                                   # noqa: E731
    none = lambda: None                                                              # noqa: E731
    return [
        ("nfw_density", lambda: MH.nfw_density(10.0, 1e7, 20.0), none),
        ("sersic_profile", lambda: MW.sersic_profile(5.0, 10.0, 4.0), none),
        ("growth_factor", lambda: MB.growth_factor(1.0, c), none),
        ("growth_factor_w", lambda: MB.growth_factor_w(1.0, c), none),
        ("growth_rate", lambda: MB.growth_rate(0.5, c), none),
        ("transfer_function_eh", lambda: MP.transfer_function_eh(0.1, c.omega_m, c.omega_b, c.h), none),
        ("transfer_function_eh_wiggle", lambda: MP.transfer_function_eh_wiggle(0.1, c.omega_m, c.omega_b, c.h), none),
        ("HaloProperties::from_mass", lambda: MH.halo_properties(1e12, c), none),
        ("classify_hessian_morphology", lambda: None, none),                           # comparisons and |λ| only
        ("minkowski_functionals", lambda: MW.minkowski_functionals(1.0, 1.0, 0.5), none),
        ("comoving_distance", lambda: MB.comoving_distance(1.0, c), none),
        ("lookback_time", lambda: MB.lookback_time(1.0, c), none),
        ("age_of_universe", lambda: MB.age_of_universe(0.0, c), none),
        ("stellar_mass_density", lambda: MW.stellar_mass_density(0.0, c), none),
        ("Cosmology::power_spectrum_amplitude (cold)", lambda: MP.power_spectrum_amplitude(c), cold),
        ("linear_power_spectrum", lambda: MP.linear_power_spectrum(0.1, 0.5, c), warm),
        ("sigma_r", lambda: MP.sigma_r(8.0, 0.0, c), warm),
        ("slow/halofit_nl", lambda: MP.halofit_nl(1.0, 0.0, c), warm),
        ("slow/angular_power_spectrum_limber", lambda: MP.angular_power_spectrum_limber(100, 1.0, c), warm),
        ("slow/integrated_sachs_wolfe", lambda: MB.integrated_sachs_wolfe(0.0, 2.0, c), warm),
        ("slow/press_schechter_dndlnm", lambda: MH.press_schechter_dndlnm(1e13, 0.0, c), warm),
        ("slow/tinker08_dndlnm", lambda: MH.tinker08_dndlnm(1e13, 0.0, c), warm),
        ("slow/bias_tinker10", lambda: MH.bias_tinker10(1e13, 0.0, c), warm),
        ("slow/void_abundance_svdw", lambda: MW.void_abundance_svdw(10.0, 0.0, c), warm),
        ("slow/sham_stellar_mass", lambda: MH.sham_stellar_mass(1e12, 0.0, 10.65, 4.5e-3, -1.2, c), warm)]


def rust_record():
    """{bench: 1.0.1's ns}, from the benchmarks document."""
    out = {}
    for line in (ROOT / "docs" / "benchmarks-rust-v-cyrius.md").read_text(encoding="utf-8").splitlines():
        c = [x.strip() for x in line.split("|")]
        if len(c) > 3 and c[1].startswith("`"):
            out[c[1].strip("`")] = float(c[2].replace(",", ""))
    return out


def count_one(k):
    """{primitive: calls} of the k-th bench, in a process of its own."""
    name, call, warm = benches()[k]
    warm()
    num.use("count")
    calls, powi, special = [], {}, {}
    for n in ("sin", "cos"):
        fn = num._impl[n]
        num._impl[n] = lambda x, n=n, fn=fn: (calls.append((n, x)), fn(x))[1]
    plain_powi = num._impl["powi"]

    def counted_powi(x, n):
        kind = "powi 2" if n == 2 else "powi 3–40" if 3 <= n <= 40 else "powf"
        powi[kind] = powi.get(kind, 0) + 1
        return plain_powi(x, n)
    num._impl["powi"] = counted_powi
    for n in ("erfc", "gamma_pq"):
        fn = getattr(M, n)
        setattr(M, n, lambda *a, n=n, fn=fn: (special.__setitem__(n, special.get(n, 0) + 1), fn(*a))[1])
    num.COUNTS.clear()
    call()
    got = {k: v for k, v in num.COUNTS.items() if k not in ("sin", "cos", "powi")}
    sins, coss = {}, {}
    for n, x in calls:
        (sins if n == "sin" else coss)[x] = (sins if n == "sin" else coss).get(x, 0) + 1
    both = sum(min(c, coss.get(x, 0)) for x, c in sins.items())
    got |= {"sin_cos": both, "sin": sum(sins.values()) - both, "cos": sum(coss.values()) - both}
    for kind, v in powi.items():
        got[kind] = got.get(kind, 0) + v
    got |= special
    got.pop("powi 2", None)                                     # one product
    return name, {k: v for k, v in got.items() if v}


def counts():
    """[(bench, {primitive: calls})], the benches side by side."""
    n = len(benches())
    with ProcessPoolExecutor(max_workers=min(8, os.cpu_count() or 1)) as pool:
        return list(pool.map(count_one, range(n)))


DRIVER = """# GENERATED by scripts/probes/p6_cost.py; the script rewrites it on every run.
# job.bin: for each form, 1,024 pairs of f64 (x, y). Prints each form's least round in picoseconds a call.
include "lib/chrono.cyr"
include "lib/ganita.cyr"
include "src/special_data.cyr"
include "src/special.cyr"

const N = 1024;
const REPS = 4;
const ROUNDS = 51;
const FORMS = @FORMS@;

# falak 2.0.1's _falak_powi (src/mathx.cyr): x^n rounded once, by integer products, for n from 3 to 40.
fn _p6_powi(x: f64, n): f64 {
    if (n == 2) { return x * x; }
    var bits = load64(&x);
    var e = ((bits >> 52) & 0x7FF) - 1023;
    if (n < 3 || n > 40 || e * n < -900 || e * n > 900) { return ganita_f64_pow_cr(x, f64_from(n)); }
    var one = (bits << 11) | (1 << 63);
    var held = one;
    var exponent = e;
    var k = n;
    while (k > 1) {
        var high = mulh64(held, one);
        exponent = exponent + e;
        if (high < 0) {
            exponent = exponent + 1;
        } else {
            high = high << 1;
        }
        held = high;
        k = k - 1;
    }
    var rest = held & 0x7FF;
    if (rest <= 1024 && rest + 4 * n >= 1024) { return ganita_f64_pow_cr(x, f64_from(n)); }
    var out = ((exponent + 1022) << 52) + (held >> 11) + (rest > 1024);
    if (bits < 0 && (n & 1) == 1) { out = out | (1 << 63); }
    return load64(&out);
}

# One round of one form: (nanoseconds, the results' xor, so no call is dropped).
fn round_of(form, p): (i64, i64) {
    var seen = 0;
    var rep = 0;
    var r: f64 = 0.0;
    var t0 = clock_now_ns();
    while (rep < REPS) {
        var i = 0;
        while (i < N) {
            var x: f64 = load64(p + i * 16);
            var y: f64 = load64(p + i * 16 + 8);
            if (form == 0) { r = floor_fn(x, y); }
@CASES@
            seen = seen ^ load64(&r);
            i = i + 1;
        }
        rep = rep + 1;
    }
    var t1 = clock_now_ns();
    return (t1 - t0, seen);
}

# The loop's own cost: a call that returns its argument.
fn floor_fn(x: f64, y: f64): f64 { return x; }

fn main(): i64 {
    alloc_init();
    var size = 0;
    var job = file_read_whole("job.bin", &size);
    if (job <= 0 || size != FORMS * N * 16) { return 2; }
    var best: i64[FORMS];
    var form = 0;
    var round = 0;
    var mix = 0;
    while (round < ROUNDS) {
        form = 0;
        while (form < FORMS) {
            var ns, seen = round_of(form, job + form * N * 16);
            if (round == 0 || ns < best[form]) { best[form] = ns; }
            mix = mix ^ seen;
            form = form + 1;
        }
        round = round + 1;
    }
    form = 0;
    while (form < FORMS) {
        print_num(best[form] * 1000 / (N * REPS));
        println("");
        form = form + 1;
    }
    if (mix == 1) { println("mix"); }
    return 0;
}

var p6_status = main();
sys_exit_group(p6_status);
"""


def timed():
    """{primitive: ns a call}, less the floor; the spread of the processes' minima; the floor."""
    WORK.mkdir(parents=True, exist_ok=True)
    rng, rows, cases = random.Random(606), [[(1.0, 1.0)] * 1024], []
    for k, (name, (call, draw)) in enumerate(PRIMS.items(), 1):
        body = {"sin_cos": "var s, c = ganita_f64_sincos_cr(x); r = s + c;",
                "gamma_pq": "var p, q = _brahmanda_gi_gamma_inc(x, y); r = p + q;"}.get(name, f"r = {call};")
        cases.append(f"            if (form == {k}) {{ {body} }}")
        if name == "gamma_pq":
            pairs = [(a, a * rng.uniform(*GAMMA_X)) for a in (draw(rng) for _ in range(1024))]
        else:
            pairs = [(draw(rng), draw(rng)) for _ in range(1024)]
        rows.append(pairs)
    driver = DRIVER.replace("@FORMS@", str(len(rows))).replace("@CASES@", "\n".join(cases))
    (WORK / "p6.cyr").write_text(driver, encoding="utf-8")
    (WORK / "job.bin").write_bytes(array.array("Q", (M.bits(v) for form in rows for a in form for v in a)).tobytes())
    b = subprocess.run(["cyrius", "build", "--locked", "build/p6/p6.cyr", "build/p6/p6"], cwd=ROOT, capture_output=True, text=True)
    if b.returncode or "warning" in (b.stdout + b.stderr).lower():
        raise SystemExit(b.stdout + b.stderr + "p6_cost: the driver did not build cleanly")
    runs = []
    for _ in range(7):
        r = subprocess.run(["taskset", "-c", "10", str(WORK / "p6")], cwd=WORK, capture_output=True, text=True, check=True)
        runs.append([int(x) / 1000 for x in r.stdout.split()])
    low, high = [min(c) for c in zip(*runs)], [max(c) for c in zip(*runs)]
    names = list(PRIMS)
    cost = {p: max(low[k + 1] - low[0], 0.0) for k, p in enumerate(names)}
    return cost, {p: high[k + 1] / low[k + 1] - 1 for k, p in enumerate(names)}, low[0]


def main(argv):
    rust = rust_record()
    if {n for n, *_ in benches()} != set(rust):
        raise SystemExit(f"p6_cost: the benches are not the record's: {({n for n, *_ in benches()} ^ set(rust))}")
    table = counts()
    if not {p for _, n in table for p in n} <= set(PRIMS):
        raise SystemExit(f"p6_cost: a primitive with no timing: {({p for _, n in table for p in n} - set(PRIMS))}")
    if argv[1:] == ["--counts"]:
        for name, n in table:
            print(f"  {name:46} " + "  ".join(f"{p} {c}" for p, c in sorted(n.items())))
        return 0
    before = os.getloadavg()[0]
    cost, wobble, floor = timed()
    after = os.getloadavg()[0]
    print(f"load average before and after: {before:.1f}, {after:.1f}"
          + ("" if max(before, after) <= QUIET else f"  (the host was not quiet, above {QUIET}: the figures below are an order)"))
    print(f"ns a call, less the {floor:.1f} ns floor (spread of 7 processes' minima):")
    print("  " + ", ".join(f"{p} {cost[p]:.0f} ({wobble[p]:.0%})" for p in PRIMS))
    print("\n| Bench | Rust 1.0.1, ns | Calls | floor in Cyrius, ns | floor / Rust |\n|---|---:|---|---:|---:|")
    for name, n in table:
        t = sum(c * cost[p] for p, c in n.items())
        calls = ", ".join(f"{c:,} {p}" for p, c in sorted(n.items(), key=lambda x: -x[1] * cost[x[0]])) or "none"
        print(f"| `{name}` | {rust[name]:,.1f} | {calls} | {t:,.0f} | {t / rust[name]:.1f}× |")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
