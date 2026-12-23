"""Probe P3: every constant, preset and fit coefficient of brahmanda 1.0.1 against its published source (port plan §5).

    python3 -I -B scripts/oracle/constants.py --check .     # the audit: nothing differs but the listed changes
    python3 -I -B scripts/oracle/constants.py --list        # the same as Markdown tables, for port-parity.md
    python3 -I -B scripts/oracle/constants.py --self-test   # one digit changed in any audited number is reported

1.0.1's numbers come from spec_facts.txt and the sources' from published.txt, so this needs neither rust-old/ nor the
network. Each constant and preset value has one source and one exact value, an expression in what the source prints. The
port's value is that exact value rounded once to binary64 (`value(name)`), which gen.py writes from M1 on. Where 1.0.1's
bits differ, the row says why and names 1.0.1's text. A difference without a reason fails, and so does a reason without a
difference. A row whose change the maintainer has not yet accepted is a proposal, and --list marks it so.

A fit's coefficients are compared in the order 1.0.1's code writes them, with the numbers of the code's own structure
between them (the 1 of 1 + x, the 10 of 10^x), against the source's numbers in the same order: a digit, a sign or a swap
is reported. Every other float literal of the library is accounted for too: a guard (a threshold, a tolerance, a range,
where no source exists and 1.0.1's number is ported or P4 repairs it), a unit, or a formula's number, which the truth gate
derives again in P4.
"""
import ctypes
import functools
import re
import sys
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D, localcontext
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
from typing import NamedTuple

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

import mpfr_ref as M  # noqa: E402
import published as P  # noqa: E402
import rustsrc as R  # noqa: E402

DIGITS = 80


# ── exact mathematics ───────────────────────────────────────────────────────────────────────────────────────────────

def _atan_inverse(n):
    x = term = Q(1, n)
    total, k = Q(0), 0
    while term > Q(1, 10 ** 100):
        total += (-1) ** k * term / (2 * k + 1)
        term, k = term * x * x, k + 1
    return total


PI = 4 * (4 * _atan_inverse(5) - _atan_inverse(239))          # Machin; the error is below 1e-99


def dec(q):
    """A rational as a Decimal of DIGITS digits."""
    with localcontext() as ctx:
        ctx.prec = DIGITS
        return D(q.numerator) / D(q.denominator)


def near(d):
    """A Decimal good to DIGITS − 2 digits as an exact rational, refused if it lies too near a binary64 rounding boundary
    for that accuracy to decide the rounding."""
    q = Q(d)
    r = M.round_exact(q)
    for neighbour in (M.from_bits(M.bits(r) - 1), M.from_bits(M.bits(r) + 1)):
        edge = (Q(r) + Q(neighbour)) / 2
        if abs(q - edge) < abs(q) * Q(1, 10 ** (DIGITS - 10)):
            raise ArithmeticError(f"{float(q)!r} is too near a rounding boundary to round from {DIGITS} digits")
    return q


def powd(x, y):
    """x^y for rationals x > 0 and y, to DIGITS digits."""
    with localcontext() as ctx:
        ctx.prec = DIGITS + 10
        return (dec(x).ln() * dec(y)).exp()


def gamma(x):
    """Γ(x) by MPFR at 400 bits, as a Decimal: the only function here that Decimal does not have."""
    lib, t = M._m, (ctypes.c_byte * 32)()
    lib.mpfr_init2(ctypes.byref(t), 400)
    lib.mpfr_strtofr(ctypes.byref(t), str(dec(x)).encode(), None, 10, 0)
    lib.mpfr_gamma(ctypes.byref(t), ctypes.byref(t), 0)
    lib.mpfr_get_str.restype = ctypes.c_void_p
    lib.mpfr_get_str.argtypes = [ctypes.c_char_p, ctypes.POINTER(ctypes.c_long), ctypes.c_int, ctypes.c_size_t, ctypes.c_void_p,
                                 ctypes.c_int]
    e = ctypes.c_long()
    p = lib.mpfr_get_str(None, ctypes.byref(e), 10, DIGITS + 10, ctypes.byref(t), 0)
    digits = ctypes.string_at(p).decode()
    lib.mpfr_free_str.argtypes = [ctypes.c_void_p]
    lib.mpfr_free_str(p)
    lib.mpfr_clear(ctypes.byref(t))
    return D(f"{digits[0]}0.{digits.lstrip('-')}E{e.value}" if digits.startswith("-") else f"0.{digits}E{e.value}")


@functools.cache
def shell_crossing():
    """The Einstein-de Sitter top-hat void at shell crossing (JLH13 Appendix A): η solves sinh η (sinh η − η)/(cosh η − 1)²
    = 8/9; then δ_v = −(3/20)[6(sinh η − η)]^(2/3), 1 + Δ = (9/2)(sinh η − η)²/(cosh η − 1)³ and the expansion (1 + Δ)^(−1/3)."""
    num, den = (Q(x) for x in P.jlh13()["condition"])
    with localcontext() as ctx:
        ctx.prec = DIGITS + 20

        def f(eta):
            e = eta.exp()
            sh, ch = (e - 1 / e) / 2, (e + 1 / e) / 2
            return sh * (sh - eta) / (ch - 1) ** 2 - dec(num / den), sh, ch
        lo, hi = D(3), D(4)
        if not f(lo)[0] < 0 < f(hi)[0]:
            raise ArithmeticError("shell crossing: no root in [3, 4]")
        for _ in range(int(DIGITS * 3.4) + 10):
            mid = (lo + hi) / 2
            lo, hi = (mid, hi) if f(mid)[0] < 0 else (lo, mid)
        eta = (lo + hi) / 2
        _, sh, ch = f(eta)
        dv = -D(3) / 20 * ((6 * (sh - eta)).ln() * 2 / 3).exp()
        one_plus = D(9) / 2 * (sh - eta) ** 2 / (ch - 1) ** 3
        return {"eta": eta, "delta_v": dv, "one_plus_delta": one_plus, "expansion": (-(one_plus.ln()) / 3).exp()}


@functools.cache
def st_normalisation():
    """Sheth & Tormen's A: the integral of f(ν) over all ν is 1, so A = 1/(1 + 2^(−p) Γ(1/2 − p)/√π)."""
    p = Q(P.st99()["p"])
    with localcontext() as ctx:
        ctx.prec = DIGITS + 10
        return 1 / (1 + powd(Q(2), -p) * gamma(Q(1, 2) - p) / dec(PI).sqrt())


def parsec_m():
    num, name = P.iau2015_b2()["au"]
    if name != "pi":
        raise ValueError("the parsec's divisor")
    return Q(num) / PI * Q(P.iau2012_b2())


def omega_r(t0, n_eff, little_h):
    """Ω_r: photons at T₀ (aT⁴/c², a = π²k⁴/15ħ³c³) and n_eff massless neutrino species at (4/11)^(1/3) T₀, over the
    critical density 3H₀²/8πG, H₀ = 100h km/s/Mpc: the radiation of E(z), which has no massive-neutrino term."""
    c = P.codata()
    g, cl, k, h = (Q(c[n]) for n in ("Newtonian constant of gravitation", "speed of light in vacuum", "Boltzmann constant",
                                     "Planck constant"))
    hbar = h / (2 * PI)
    h100 = Q(100000) / (Q(10 ** 6) * parsec_m())
    photons = 8 * PI * g * PI ** 2 * k ** 4 * Q(t0) ** 4 / (45 * hbar ** 3 * cl ** 5 * h100 ** 2)
    with localcontext() as ctx:
        ctx.prec = DIGITS + 10
        nu = dec(Q(7, 8) * Q(n_eff)) * powd(Q(4, 11), Q(4, 3))
        return dec(photons) * (1 + nu) / dec(little_h ** 2)


def eds_delta_c():
    """δ_c of a top-hat collapsing in Einstein-de Sitter: (3/20)(12π)^(2/3)."""
    with localcontext() as ctx:
        ctx.prec = DIGITS + 10
        return D(3) / 20 * powd(12 * PI, Q(2, 3))


# ── the constants ───────────────────────────────────────────────────────────────────────────────────────────────────

class Const(NamedTuple):
    file: str
    name: str            # `fn.NAME` for a const inside a fn
    exact: Q             # the value the port rounds
    how: str             # the expression, in the source's terms
    source: str
    was: str = ""        # 1.0.1's text, when the port's value differs
    why: str = ""
    port: str = ""       # and the port's value, as reviewed: a slip in the source's record or in `exact` then shows
    proposed: bool = False   # a change the maintainer has not yet accepted; P3's were all accepted on 2026-12-21


@functools.cache
def constants():
    nist, b2 = P.codata(), P.iau2015_b2()
    g, c, k, h = (Q(nist[n]) for n in ("Newtonian constant of gravitation", "speed of light in vacuum", "Boltzmann constant",
                                       "Planck constant"))
    pc, sc = parsec_m(), shell_crossing()
    if not re.fullmatch(r"\d\.\d+\.\.\.e\d+", b2["metres"]) or not str(dec(pc)).replace(".", "").startswith(
            b2["metres"].split("...")[0].replace(".", "")):
        raise ValueError("the parsec the note prints is not 648000/π au")
    eds = "the Einstein-de Sitter top hat at shell crossing (JLH13 App. A)"
    return [
        Const("constants.rs", "C", c, "c", "CODATA 2022 (and 2018), exact"),
        Const("constants.rs", "G", g, "G", "CODATA 2022; 2018 has the same value"),
        Const("constants.rs", "HBAR", h / (2 * PI), "h/2π", "CODATA 2022 (and 2018), exact", "1.054571817e-34",
              "cut after ten digits; h is exact, so ħ = h/2π is", "1.0545718176461565e-34"),
        Const("constants.rs", "K_B", k, "k", "CODATA 2022 (and 2018), exact"),
        Const("constants.rs", "MPC_M", 10 ** 6 * pc, "10⁶ × 648000/π au", "IAU 2015 B2; IAU 2012 B2, exact", "3.085677581e22",
              "cut after ten digits", "3.085677581491367e+22"),
        Const("constants.rs", "MPC_KM", 10 ** 3 * pc, "10⁶ × 648000/π au, in km", "IAU 2015 B2; IAU 2012 B2, exact",
              "3.085677581e19", "cut after ten digits", "3.085677581491367e+19"),
        Const("constants.rs", "KPC_M", 10 ** 3 * pc, "10³ × 648000/π au", "IAU 2015 B2; IAU 2012 B2, exact", "3.085677581e19",
              "cut after ten digits", "3.085677581491367e+19"),
        Const("constants.rs", "M_SUN", Q(P.iau2015_b3()["GM"]) / g, "(GM)☉ / G", "IAU 2015 B3; CODATA 2022", "1.989e30",
              "four digits, cited as \"IAU 2015 nominal\", which defines (GM)☉ and no mass", "1.9884098706980507e+30"),
        Const("cosmic_web.rs", "DELTA_V", near(sc["delta_v"]), "−(3/20)[6(sinh η − η)]^(2/3) at η_sc", eds,
              "-2.717", "the four digits JLH13 print of the value they derive", "-2.717180343837887"),
        Const("cosmic_web.rs", "VOID_EXPANSION", Q(P.jlh13()["expansion_text"]), "r_L = r/1.7",
              "JLH13 Eq. 14, the SvdW model as they write it; SvdW04 has ≈ 1.7"),
        Const("halo.rs", "DELTA_C", Q(P.tinker10()["delta_c"]), "δ_c", "Tinker et al. 2010, with which its fits were calibrated"),
        Const("halo.rs", "ST_A", Q(P.st99()["a"]), "a", "Sheth & Tormen 1999"),
        Const("halo.rs", "ST_P", Q(P.st99()["p"]), "p", "Sheth & Tormen 1999"),
        Const("halo.rs", "ST_BIG_A", near(st_normalisation()), "1/(1 + 2^−p Γ(1/2 − p)/√π)",
              "Sheth & Tormen 1999: A makes ∫f(ν)dν = 1", "0.3222", "four digits of the normalisation the paper defines",
              "0.3221836349595294"),
        Const("halo.rs", "TINKER_DELTA", Q(200), "Δ = 200", "Tinker et al. 2008, Table 2's first row; Tinker et al. 2010"),
        Const("power_spectrum.rs", "C_KM_S", c / 1000, "c in km/s", "CODATA 2022, exact"),
        Const("power_spectrum.rs", "GYR_S", Q(10 ** 9 * 36525 * 864), "10⁹ × 365.25 × 86400", "the Julian year, by definition"),
        Const("power_spectrum.rs", "T_CMB_DEFAULT", Q(P.fixsen09()), "T₀", "Fixsen 2009", "2.725",
              "no source given; Fixsen 2009 is the measurement Planck 2018 and WMAP9 both take", "2.72548"),
    ]


# The consts with no published source: ranges, panels, steps. P4 settles each (R3, R5, R6), or 1.0.1's value is ported.
GUARDS = {
    "halo.rs": "sham_stellar_mass.LOG_M_HALO_MAX",
    "power_spectrum.rs": "LN_K_MIN KR_MAX GL_PANELS_PER_EFOLD GaussianMoments.LN_K_LO GaussianMoments.LN_K_HI "
                         "GaussianMoments.PANEL growth_rate.H_LN_A",
}
# 1.0.1's own numerical kernels, which 2.0 does not port: their tables go with them.
KERNELS = {
    ("cosmic_web.rs", "erfc"): "a Chebyshev erfc; 2.0 takes CORE-MATH's, correctly rounded (D12)",
    ("power_spectrum.rs", "simpson"): "composite Simpson; 2.0 integrates with hisab's rule (D9, ADR 007)",
    ("morphology.rs", "ln_gamma_1_to_3"): "Lanczos ln Γ (g = 7, n = 9); b_n's solver takes pramana's functions (D12, R14)",
}
KERNEL_CONSTS = {("cosmic_web.rs", "erfc.COF"), ("morphology.rs", "ln_gamma_1_to_3.G"), ("morphology.rs", "ln_gamma_1_to_3.P"),
                 ("power_spectrum.rs", "GL5_NODES"), ("power_spectrum.rs", "GL5_WEIGHTS")}


# ── the presets ─────────────────────────────────────────────────────────────────────────────────────────────────────

PRESET_FIELDS = ("h", "omega_m", "omega_b", "omega_k", "omega_r", "n_s", "sigma_8", "w0", "wa", "t_cmb")


class Preset(NamedTuple):
    fn: str              # Cosmology::<fn>
    source: str
    want: dict           # field → (exact, how)
    changes: dict        # field → (1.0.1's text, why, the port's value as reviewed)
    proposed: bool = False


@functools.cache
def presets():
    pl, wm = P.planck18(), P.wmap9()
    h_pl, h_wm = Q(pl["H0"]) / 100, Q(wm["H0"]) / 100
    lcdm = {"omega_k": (Q(0), "flat"), "w0": (Q(-1), "Λ"), "wa": (Q(0), "Λ")}
    return [
        Preset("planck2018", "Planck 2018 VI, the abstract's values (TT,TE,EE+lowE+lensing); T₀ and N_eff as the paper takes them", {
            "h": (h_pl, "H₀/100"), "omega_m": (Q(pl["omega_m"]), "Ω_m"),
            "omega_b": (Q(pl["omega_b_h2"]) / h_pl ** 2, "Ω_b h² / h²"),
            "omega_r": (near(omega_r(pl["T0"], pl["N_eff"], h_pl)), "photons and 3.046 massless ν at T₀"),
            "n_s": (Q(pl["n_s"]), "n_s"), "sigma_8": (Q(pl["sigma_8"]), "σ₈"), "t_cmb": (Q(pl["T0"]), "T₀"), **lcdm}, {
            "omega_b": ("0.049", "two digits: the abstract's Ω_b h² = 0.0224 and h = 0.674 give 0.0493", "0.04930923051184742"),
            "omega_r": ("9.14e-5", "no source; it equals Ω_r h² = 4.15e-5 over h², rounded", "9.209605450980756e-05"),
            "t_cmb": ("2.725", "not the T₀ = 2.7255 K the paper takes (Fixsen 2009)", "2.7255")}),
        Preset("wmap9", "Hinshaw et al. 2013, Table 4, WMAP+eCMB+BAO+H₀ (the column of 1.0.1's h and σ₈); T₀ and N_eff as taken", {
            "h": (h_wm, "H₀/100"), "omega_m": (1 - Q(wm["omega_lambda"]), "1 − Ω_Λ"), "omega_b": (Q(wm["omega_b"]), "Ω_b"),
            "omega_r": (near(omega_r(wm["T0"], wm["N_nu"], h_wm)), "photons and 3.046 massless ν at T₀"),
            "n_s": (Q(wm["n_s"]), "n_s"), "sigma_8": (Q(wm["sigma_8"]), "σ₈"), "t_cmb": (Q(wm["T0"]), "T₀"), **lcdm}, {
            "h": ("0.693", "cut: H₀ = 69.32", "0.6932"), "omega_m": ("0.286", "cut: Ω_Λ = 0.7135", "0.2865"),
            "omega_b": ("0.047", "not the column's 0.04628", "0.04628"),
            "omega_r": ("8.5e-5", "no source; the paper's T₀ and N_eff give 8.71e-5", "8.706246563004867e-05"),
            "n_s": ("0.965", "not the column's 0.9608; 0.965 is Planck's", "0.9608"),
            "t_cmb": ("2.725", "not the T₀ = 2.72548 K the paper takes", "2.72548")}),
    ]


# ── the fits ────────────────────────────────────────────────────────────────────────────────────────────────────────

class Fit(NamedTuple):
    file: str
    fn: str
    want: list           # every float literal of the fn, in its order: the source's numbers and the code's structure
    source: str
    changes: dict = {}   # index → why, where 1.0.1's literal is not the source's


def _q(*xs):
    return [Q(x) for x in xs]


def _fractions(coefficients):
    """±1/d as the code writes it: the sign's 1 (none for a +1 after the last x², which divides directly), then d."""
    out = []
    for k, c in enumerate(coefficients):
        if c.numerator not in (1, -1):
            raise ArithmeticError(f"{c} is not a unit fraction")
        out += ([] if k == len(coefficients) - 1 and c > 0 else [Q(c.numerator)]) + [Q(c.denominator)]
    return out


def taylor_tophat(deriv=False):
    """W(x) = 3(sin x − x cos x)/x³ = Σ (−1)^k 3(2k + 2)/(2k + 3)! x^2k: the coefficients to x⁸, or of W′ to x⁷."""
    w = [(-1) ** k * Q(3 * (2 * k + 2), factorial(2 * k + 3)) for k in range(5)]
    return [2 * k * w[k] for k in range(1, 5)] if deriv else w


@functools.cache
def fits():
    eh, sm, t8, t10 = P.eh98(), P.smith03(), P.tinker08(), P.tinker10()
    e = {k: [Q(x) for x in v] for k, v in eh.items()}
    s = {k: [Q(x) for x in v] for k, v in sm.items()}
    one = Q(1)
    zd, ac, bc = e["zd"], e["alphac"], e["betac"]
    cpt = [Q(e["cpt92"][0]) / e["cpt92"][1], *e["cpt92"][2:4], one, e["cpt92"][4], one, e["cpt92"][5]]
    w, dw = taylor_tophat(), taylor_tophat(True)
    a10, c10 = [Q(x) for x in t10["A"]], [Q(x) for x in t10["C"]]
    md, cb = [Q(x) for x in P.md14()], [Q(x) for x in P.cb99()]
    return [
        Fit("power_spectrum.rs", "EhNoWiggle::new",
            [e["zeq"][1], *e["sfit"][:2], one, e["sfit"][2], e["sfit"][3] / e["sfit"][4], one, *e["alphagamma"]],
            "Eisenstein & Hu 1998, Θ₂.₇, Eqs. 26 and 31"),
        Fit("power_spectrum.rs", "EhNoWiggle::transfer",
            [e["gammaeff"][0], one, one, *e["T0"][:3], e["T0"][3], one, e["T0"][4]], "Eisenstein & Hu 1998, Eqs. 28-30"),
        Fit("power_spectrum.rs", "EhWiggle::new", [
            e["zeq"][1], one, e["zeq"][0], e["keq"][0],
            ac[0], ac[1], one, ac[2], ac[3], ac[4], ac[5], one, ac[6], ac[7],
            bc[0], one, bc[1], bc[2], bc[3], bc[4], one, one, -one, *[Q(0)] * 6,
            zd[4], zd[5], one, zd[6], zd[7], zd[8], zd[9], zd[0], zd[1], one, zd[2], zd[3], one,
            e["R"][0] * 10 ** int(e["R"][2]), *e["s"], one, one,
            *e["ksilk"][:3], one, *e["ksilk"][3:], one, one, one, -e["G"][0], e["G"][1], e["G"][2], one, -one,
            e["alphab"][0], one, Q(-3, 4), *e["betanode"], e["betab"][0], e["betab"][1], -e["betab"][2], e["betab"][3], one],
            "Eisenstein & Hu 1998, Θ₂.₇ and Eqs. 2-4, 6-7, 11-12, 14-15, 23-24"),
        Fit("power_spectrum.rs", "EhWiggle::t0_tilde",
            [e["q"][0], e["T0tilde"][2], e["T0tilde"][3], one, *e["T0tilde"][4:], e["T0tilde"][0]],
            "Eisenstein & Hu 1998, Eqs. 10, 19-20"),
        Fit("power_spectrum.rs", "EhWiggle::transfer",
            _q(0, 1, 1, 1, 1) + [e["f"][0]] + _q(1, 1, 1, "1e-8", 1, 1, 1, 1) + [e["Tb"][0], one, e["Tb"][1]],
            "Eisenstein & Hu 1998, Eqs. 17-18 and 21; |x| < 1e-8 is j₀'s guard"),
        Fit("power_spectrum.rs", "growth_w_unnorm", _q(1, 1, 1, 1) + cpt,
            "Carroll, Press & Turner 1992, as Eisenstein & Hu 1998 write it"),
        Fit("power_spectrum.rs", "growth_factor", _q(1, 1) + cpt + _q(0),
            "Carroll, Press & Turner 1992, as Eisenstein & Hu 1998 write it"),
        Fit("power_spectrum.rs", "halofit_nl", _q(0, 10) + s["a"] + _q(10) + s["b"] + _q(10) + s["c"] + s["gamma"] + s["alpha"]
            + s["beta"] + _q(10) + s["mu"] + _q(10) + s["nu"] + _q(1, 1, "0.01", 1, 1)
            + [x for pair in zip(s["f_flat"], s["f_open"]) for x in pair] + _q(1, 1, 1) + s["fy"] + _q(1, 1, 3, 1, 3, 1),
            "Smith et al. 2003, Eqs. C2-C4, C9-C18; |1 − Ω_m(z)| > 0.01 is CAMB's guard"),
        Fit("halo.rs", "tinker08_dndlnm", _q(0) + [Q(x) for x in t8["200"]] + _q(1, t8["A_z"], 1, t8["a_z"], 1, 1),
            "Tinker et al. 2008, Table 2 (Δ = 200) and Eqs. 5-7"),
        Fit("halo.rs", "tinker08_alpha", _q(10) + [Q(x) for x in t8["alpha"]], "Tinker et al. 2008, Eq. 8"),
        Fit("halo.rs", "tinker10_bias_nu", [a10[2], a10[0], a10[1], *[Q(x) for x in t10["a"]], Q(t10["B"]), Q(t10["b"]),
                                            *c10[:3], Q(t10["c"]), one], "Tinker et al. 2010, Table 2"),
        Fit("halo.rs", "concentration_dutton_maccio",
            _q(0, 10 ** int(P.dm14()["pivot_exp"]), P.dm14()["a"], P.dm14()["b"], 10), "Dutton & Macciò 2014, Eq. 8 and Table 3"),
        Fit("halo.rs", "accretion_rate_from_concentration", _q(0, P.wechsler02()["S"], P.wechsler02()["c1"]),
            "Wechsler et al. 2002: c₁ = 8.2/S with S = 2"),
        Fit("cosmic_web.rs", "svdw_first_crossing", _q(P.jlh13()["switch"], 2, 2, 0, 2, 2), "Jennings, Li & Hu 2013, Eq. 8"),
        Fit("morphology.rs", "mass_metallicity_tremonti", [Q(x) for x in P.tremonti04()], "Tremonti et al. 2004, Eq. 3"),
        Fit("morphology.rs", "sfr_density_madau_dickinson", _q(0, 1) + md[:2] + _q(1) + md[2:], "Madau & Dickinson 2014, Eq. 15"),
        Fit("morphology.rs", "sersic_b", _q(1) + [cb[0], -cb[1], cb[2], *cb[3:7]],
            "Ciotti & Bertin 1999, Eq. 18 to m⁻²; n ≥ 1 is 1.0.1's switch"),
        Fit("cosmology.rs", "FilterFunction::window", _q("0.1") + [w[0]] + _fractions(w[1:]) + _q(3, 2, 1, 1, 0),
            "mathematics: the Taylor series of 3(sin x − x cos x)/x³ to x⁸; x < 0.1 is 1.0.1's switch (R2)"),
        Fit("power_spectrum.rs", "tophat_window_deriv", _q("0.1") + _fractions(dw) + _q(3, -3, 3),
            "mathematics: that series differentiated (R2)"),
    ]


# ── every other literal ─────────────────────────────────────────────────────────────────────────────────────────────

TRIVIAL = {Q(x) for x in ("0", "0.5", "1", "2", "3", "4")}
# (file, fn) → its literals with no source: thresholds, ranges and units; and its formula's numbers.
REST = {
    ("cosmic_web.rs", "void_radius_mpc"): ("", ""),
    ("cosmic_web.rs", "density_contrast"): ("", ""),
    ("cosmic_web.rs", "two_point_correlation_power_law"): ("", ""),
    ("cosmic_web.rs", "void_density_profile_hsw"): ("", ""),
    ("cosmic_web.rs", "void_abundance_svdw"): ("", ""),
    ("cosmic_web.rs", "classify_hessian_morphology"): ("1e-30", ""),
    ("cosmic_web.rs", "filamentarity"): ("1e-30", ""),
    ("cosmic_web.rs", "minkowski_functionals"): ("", "-1.0"),             # Matsubara 2003's V₀-V₃: P4's truth
    ("cosmology.rs", "Cosmology::new"): ("", ""),
    ("cosmology.rs", "Cosmology::from_valid_params"): ("", "100.0 8.0"),  # H₀ = 100h km/s/Mpc; ρ_crit = 3H₀²/8πG
    ("cosmology.rs", "Cosmology::power_spectrum_amplitude"): ("", "8.0"),  # σ₈'s 8 Mpc/h
    ("halo.rs", "nfw_density"): ("", ""),
    ("halo.rs", "nfw_enclosed_mass"): ("", ""),                           # R1
    ("halo.rs", "nfw_circular_velocity"): ("", "1e3"),                    # m/s to km/s
    ("halo.rs", "virial_radius"): ("", "200.0"),                          # Δ = 200c, Dutton & Macciò's definition
    ("halo.rs", "lagrangian_radius"): ("", ""),
    ("halo.rs", "mass_function"): ("", ""),
    ("halo.rs", "press_schechter_dndlnm"): ("", ""),
    ("halo.rs", "bias_mo_white"): ("", "-1.0"),
    ("halo.rs", "sheth_tormen_dndlnm"): ("", ""),
    ("halo.rs", "bias_sheth_tormen"): ("", "-1.0"),
    ("halo.rs", "mass_accretion_wechsler"): ("", ""),
    ("halo.rs", "mass_accretion_mcbride"): ("", ""),
    ("halo.rs", "schechter_smf"): ("", "10.0"),
    ("halo.rs", "schechter_cumulative"): ("", ""),                         # log M*₀ + 4: R11
    ("halo.rs", "sham_stellar_mass"): ("16.0 6.0", "10.0"),               # the halo range's top and the search's bottom
    ("morphology.rs", "sersic_profile"): ("", "-1.0"),
    ("morphology.rs", "sersic_b_exact"): ("1e-17 1e-14", ""),             # R14
    ("morphology.rs", "faber_jackson_ratio"): ("", ""),
    ("morphology.rs", "tully_fisher_ratio"): ("", ""),
    ("morphology.rs", "mass_metallicity_z"): ("", "-0.3"),                # PROPOSALS: no source states it
    ("morphology.rs", "stellar_mass_density"): ("10.0", "3.15576e7"),     # z_max; the Julian year
    ("power_spectrum.rs", "require_redshift"): ("-1.0", ""),
    ("power_spectrum.rs", "validate_transfer_inputs"): ("", ""),
    ("power_spectrum.rs", "require_matter"): ("", ""),
    ("power_spectrum.rs", "primordial_power"): ("", ""),
    ("power_spectrum.rs", "de_density_ratio"): ("", "-1.0 -3.0"),         # CPL: (1+z)^3(1+w₀+w_a) e^−3w_a(1−a)
    ("power_spectrum.rs", "e2_of_z"): ("", ""),
    ("power_spectrum.rs", "growth_w_norm"): ("", ""),
    ("power_spectrum.rs", "linear_power_spectrum"): ("", ""),
    ("power_spectrum.rs", "delta2_raw_k"): ("", ""),
    ("power_spectrum.rs", "sigma2_unnormalized"): ("", ""),
    ("power_spectrum.rs", "sigma_and_log_slope"): ("", ""),
    ("power_spectrum.rs", "sigma_r_filter"): ("", ""),
    ("power_spectrum.rs", "dark_energy_eos"): ("", ""),
    ("power_spectrum.rs", "comoving_distance"): ("", "100.0"),            # c/H₀ with H₀ = 100h km/s/Mpc
    ("power_spectrum.rs", "angular_power_spectrum_limber"): ("6.0 -0.5", "100.0"),  # its own Simpson rule: R12
    ("power_spectrum.rs", "luminosity_distance"): ("", ""),
    ("power_spectrum.rs", "distance_modulus"): ("", "5.0 25.0"),
    ("power_spectrum.rs", "angular_diameter_distance"): ("", ""),
    ("power_spectrum.rs", "comoving_volume_element"): ("", "100.0"),
    ("power_spectrum.rs", "lookback_time"): ("", ""),
    ("power_spectrum.rs", "a4_e2"): ("", "-1.0 -3.0"),
    ("power_spectrum.rs", "age_of_universe"): ("-1.0", ""),
    ("power_spectrum.rs", "growth_rate"): ("1e-4", "-1.0"),                # R3
    ("power_spectrum.rs", "GaussianMoments::new"): ("", ""),
    ("power_spectrum.rs", "GaussianMoments::moments"): ("700.0", ""),     # e^−700 underflows
    ("power_spectrum.rs", "nonlinear_scale"): ("-2.0 3.5 1e-12", "-3.0"),  # CAMB's range; the stop (P4)
    ("power_spectrum.rs", "sachs_wolfe"): ("", ""),
    ("power_spectrum.rs", "integrated_sachs_wolfe"): ("", ""),
}


def unaccounted():
    """(problems, how many literals): the literals of library fns that no fit, preset, kernel or REST row accounts for."""
    problems, count, used = [], 0, set()
    fitted = {(f.file, f.fn) for f in fits()} | {("cosmology.rs", f"Cosmology::{p.fn}") for p in presets()} | set(KERNELS)
    for file in R.FILES:
        for fn, texts in R.float_literals(file).items():
            count += len(texts)
            if (file, fn) in fitted:
                continue
            guards, formula = REST.get((file, fn), ("", ""))
            known = {Q(x) for x in (guards + " " + formula).split()}
            used.add((file, fn))
            if (file, fn) not in REST:
                problems.append(f"{file} {fn}: a fn with literals and no row")
            seen = {Q(x) for x in R.signed_literals(file)[fn]} - TRIVIAL
            problems += [f"{file} {fn}: the literal {float(x)!r} has no source, guard or formula" for x in sorted(seen - known)]
            problems += [f"{file} {fn}: {float(x)!r} is listed and not there" for x in sorted(known - seen)]
    problems += [f"{f} {fn}: listed, and 1.0.1 has no such fn" for f, fn in REST.keys() - used]
    return problems, count


# ── the audit ───────────────────────────────────────────────────────────────────────────────────────────────────────

def spec_values():
    """{(file, name or fn.name): (value, literal texts)} of every const of the library."""
    return {(f, f"{owner}.{name}" if owner else name): (value, texts)
            for f in R.FILES for owner, name, _, _, value, texts in R.consts(f)}


def value(name):
    """The port's constant: the exact value rounded once."""
    return M.round_exact(next(c.exact for c in constants() if c.name.split(".")[-1] == name))


def preset_value(fn, field):
    """The port's preset value: the source's, rounded once."""
    return M.round_exact(next(p.want[field][0] for p in presets() if p.fn == fn))


def _rel(new, old):
    return float((Q(new) - Q(old)) / Q(old)) if old else 0.0


def audit():
    """(problems, rows): a row is (where, 1.0.1's number, the port's, relative change, why, source, how, proposed)."""
    problems, rows, spec = [], [], spec_values()
    left = {k for k, (v, _) in spec.items() if not isinstance(v, (str, int))}
    left -= {(f, n) for f, names in GUARDS.items() for n in names.split()} | KERNEL_CONSTS
    for c in constants():
        key = (c.file, c.name)
        if key not in spec:
            problems.append(f"{c.file} {c.name}: 1.0.1 has no such const")
            continue
        left.discard(key)
        got, texts = spec[key]
        want = M.round_exact(c.exact)
        differs = M.bits(got) != M.bits(want)
        if c.was and repr(want) != c.port:
            problems.append(f"{c.file} {c.name}: the source gives {want!r}, and the reviewed value is {c.port}")
        if differs != bool(c.was) or texts and c.was and texts != [c.was]:
            problems.append(f"{c.file} {c.name}: 1.0.1 has {texts or got!r}, the source gives {want!r}; listed as "
                            f"{'changed from ' + c.was if c.was else 'unchanged'}")
        rows.append((f"`{c.name}`", got, want, _rel(want, got), c.why, c.source, c.how, c.proposed))
    problems += [f"{f} {n}: a const with no source and no guard" for f, n in sorted(left)]
    for p in presets():
        texts = R.signed_literals("cosmology.rs")[f"Cosmology::{p.fn}"]
        if len(texts) != len(PRESET_FIELDS) or set(p.want) != set(PRESET_FIELDS):
            problems.append(f"{p.fn}: {len(texts)} literals, {len(p.want)} fields")
            continue
        for field, text in zip(PRESET_FIELDS, texts):
            exact, how = p.want[field]
            got, want = M.from_decimal(text), M.round_exact(exact)
            was, why, port = p.changes.get(field, ("", "", ""))
            if (M.bits(got) != M.bits(want)) != bool(why) or why and text != was:
                problems.append(f"{p.fn}.{field}: 1.0.1 has {text}, the source gives {want!r}; listed as "
                                f"{'changed from ' + was if why else 'unchanged'}")
            if why and repr(want) != port:
                problems.append(f"{p.fn}.{field}: the source gives {want!r}, and the reviewed value is {port}")
            rows.append((f"`{p.fn}` {field}", got, want, _rel(want, got), why, p.source, how, p.proposed and bool(why)))
    for f in fits():
        got = [Q(x) for x in R.signed_literals(f.file).get(f.fn, [])]
        if len(got) != len(f.want):
            problems.append(f"{f.file} {f.fn}: {len(got)} literals, the source and the code's structure {len(f.want)}")
            continue
        for k, (a, b) in enumerate(zip(got, f.want)):
            if (a != b) != (k in f.changes):
                problems.append(f"{f.file} {f.fn}[{k}]: 1.0.1 has {float(a)!r}, the source {float(b)!r}")
        rows += [(f"`{f.fn}`[{k}]", float(got[k]), float(f.want[k]), _rel(f.want[k], got[k]), why, f.source, "", True)
                 for k, why in f.changes.items()]
    more, count = unaccounted()
    return problems + more + sources_agree(), rows, count


def sources_agree():
    """The same number from two sources, or a printed number and the mathematics it comes from: what one transcription got
    wrong the other would show."""
    problems = []

    def same(what, a, b):
        if a != b:
            problems.append(f"two sources differ: {what}: {a} and {b}")
    sc, jl, sv = shell_crossing(), P.jlh13(), P.svdw04()
    rd = lambda d, n: round(Q(d), n)  # noqa: E731
    same("JLH13's η_sc, and the root of their condition", rd(sc["eta"], 3), Q(jl["eta_sc"]))
    same("JLH13's 1 + Δ_sc, and its formula", rd(sc["one_plus_delta"], 4), Q(jl["one_plus_delta_sc"]))
    same("JLH13's expansion at shell crossing, and its formula", rd(sc["expansion"], 3), Q(jl["expansion_sc"]))
    same("JLH13's δ_v, and its formula", rd(sc["delta_v"], 3), Q(jl["delta_v_eds"]))
    same("the expansion of JLH13's text and of SvdW04", Q(jl["expansion_text"]), Q(sv["expansion"]))
    same("δ_c in Tinker et al. 2010, SvdW04 and JLH13", {P.tinker10()["delta_c"], sv["delta_c"], jl["delta_c_vir"]}, {"1.686"})
    same("Sheth & Tormen's EdS δ_c, and (3/20)(12π)^(2/3)", rd(eds_delta_c(), 5), Q(P.st99()["delta_c"]))
    same("the Wechsler c₁: 8.2/S", Q(P.wechsler02()["c1_times_S"]) / Q(P.wechsler02()["S"]), Q(P.wechsler02()["c1"]))
    printed = P.iau2015_b2()["metres"].split("...")[0].replace(".", "")
    same("the parsec in metres, as the IAU note prints it", re.sub(r"\D", "", str(dec(parsec_m()))).lstrip("0")[:len(printed)],
         printed)
    nist_hbar = P.codata()["reduced Planck constant"]
    same("ħ as NIST prints it, and h/2π", str(dec(Q(P.codata()["Planck constant"]) / (2 * PI) * Q(10) ** 34))[:11],
         nist_hbar.split("...")[0])
    wm = P.wmap9()
    if abs(Q(wm["omega_b"]) * (Q(wm["H0"]) / 100) ** 2 - Q(wm["omega_b_h2"])) > Q(1, 10 ** 5):
        problems.append("two sources differ: WMAP9's Ω_b and its Ω_b h²")
    cb = [Q(x) for x in P.cb99()]
    if [cb[2] / cb[1], cb[4] / cb[3], cb[6] / cb[5]] != [Q(3), Q(405, 4), Q(25515, 46)]:
        problems.append("Ciotti & Bertin's series: the terms read are not 1/3, 4/405, 46/25515")
    return problems


# ── the maintainer's list ───────────────────────────────────────────────────────────────────────────────────────────

def _sci(x, digits=3):
    """1.23e-5, not 1.23e-05."""
    m, e = f"{x:.{digits - 1}e}".split("e")
    return f"{m}e{int(e)}"


def decisions():
    """[(what, what P3 found, the proposal)]: P3's list, its numbers computed here. The maintainer accepted all of it on
    2026-12-21 ("Accept all")."""
    sun = Q(P.iau2015_b3()["GM"]) / Q(P.codata()["Newtonian constant of gravitation"])
    sc, a_st, pl = shell_crossing(), st_normalisation(), {p.fn: p for p in presets()}
    omr = {fn: float(pl[fn].want["omega_r"][0]) for fn in pl}
    return [
        ("`M_SUN`", f"1.989e30, cited as IAU 2015 nominal, is {_sci(float((Q('1.989e30') - sun) / sun), 2)} above (GM)☉/G"
         f" = {_sci(float(sun), 6)}, which falak and tara use", "(GM)☉/G (R15)"),
        ("`MPC_M`, `MPC_KM`, `KPC_M`, `HBAR`", "each cut after ten digits; the definitions are exact",
         "the definitions rounded once (R15)"),
        ("`T_CMB_DEFAULT` and both presets' T₀", f"1.0.1 cites no source for 2.725 K; Fixsen 2009 measures {P.fixsen09()} K, which"
         f" WMAP9 takes ({P.wmap9()['T0']}), and Planck 2018 takes {P.planck18()['T0']} K",
         "Fixsen's value for the default; each preset its paper's"),
        ("`planck2018()` Ω_b", f"0.049; the abstract's Ω_b h² = {P.planck18()['omega_b_h2']} over h² = 0.674² is"
         f" {float(pl['planck2018'].want['omega_b'][0]):.4g}", "Ω_b h²/h²"),
        ("both presets' Ω_r", f"9.14e-5 and 8.5e-5 have no source. Photons and 3.046 massless neutrinos at each paper's T₀ give"
         f" {_sci(omr['planck2018'])} and {_sci(omr['wmap9'])}. Planck's baseline makes one neutrino massive (0.06 eV), which"
         " E(z) has no term for", "photons and N_eff = 3.046 massless species, documented as E(z)'s simplification"),
        ("`wmap9()`", "n_s 0.965 and Ω_b 0.047 are not Table 4's; h and Ω_m are its values cut", "Table 4's column as printed (R16)"),
        ("`ST_BIG_A`", f"Sheth & Tormen print no A: they define it as the normalisation, {float(a_st):.7f}. 0.3222 is that to four"
         f" digits, {_sci(float((Q('0.3222') - near(a_st)) / near(a_st)), 2)} high",
         "the normalisation, which is what the paper states"),
        ("`DELTA_V`", f"−2.717 is JLH13's four digits of the EdS shell crossing they derive, −{-float(sc['delta_v']):.7f}"
         f" (SvdW04's −{P.svdw04()['delta_v'].lstrip('-')} is the value JLH13 correct)", "the derived value"),
        ("`VOID_EXPANSION`", f"1.7 is what JLH13's Eq. 14 and SvdW04 write. 1.0.1 documents it as (1 − 0.8)^(−1/3) ="
         f" {float(powd(Q(1, 5), Q(-1, 3))):.3f}; shell crossing, which gives δ_v, gives {float(sc['expansion']):.3f}",
         "keep 1.7 as published, and correct the documentation"),
        ("`DELTA_C`", "1.686 is the value the mass functions and biases were calibrated with (Tinker et al. 2010, SvdW04,"
         f" JLH13); EdS's is {float(eds_delta_c()):.6f}", "keep 1.686, and say so"),
        ("`mass_metallicity_z`'s −0.3 dex per unit z", "cited to Zahid et al. 2014; that paper (arXiv:1310.4950) states no"
         " such rate: its only \"0.3 dex\" are about calibrations and stellar masses",
         "keep it as a documented simplification, its citation removed"),
    ]


# ── the self-test ───────────────────────────────────────────────────────────────────────────────────────────────────

def _bump(x):
    """A decimal text with its last digit one higher; past 15 significant digits, the fifteenth."""
    mantissa = x.split("e")[0]
    places = [i for i, ch in enumerate(mantissa) if ch.isdigit()]
    places = places[next((n for n, i in enumerate(places) if mantissa[i] != "0"), 0):]
    k = places[min(len(places), 15) - 1]
    return x[:k] + str((int(x[k]) + 1) % 10) + x[k + 1:]


def _clear():
    for fn in (constants, presets, fits, shell_crossing, st_normalisation):
        fn.cache_clear()


# The sources that no number of 1.0.1 is from: a bridge's suite holds it to them, by a table that gen.py keeps current.
BRIDGED = {"sohn13", "bk13"}


def _bridge_table():
    from emit import orbital                            # here, since its models read this file
    return orbital.papers()


_table_as_is = functools.cache(_bridge_table)


def _tampered(job):
    """Whether one changed number is reported, a literal of a fn, a const's literal, or a number of the sources: by the audit, or, for what a
    bridge is checked with, by gen.py --committed, whose table it changes."""
    kind, a, b, k = job
    real = {"signed": R.signed_literals, "consts": R.consts, "source": P.recorded}
    try:
        if kind == "signed":
            base = real[kind](a)
            new = {**base, b: base[b][:k] + [_bump(base[b][k])] + base[b][k + 1:]}
            R.signed_literals = lambda f: new if f == a else real["signed"](f)
        elif kind == "consts":
            rows = list(real[kind](a))
            owner, name, vis, ty, val, texts = rows[b]
            if texts:
                texts = texts[:k] + [_bump(texts[k])] + texts[k + 1:]
                val = M.from_decimal(texts[0])
            else:
                val = M.from_bits(M.bits(val) + 1)
            rows[b] = (owner, name, vis, ty, val, texts)
            R.consts = lambda f: rows if f == a else real["consts"](f)
        else:
            _clear()
            line = real[kind]()[a]
            m = list(re.finditer(_NUMBER, line))[k]
            new = {**real[kind](), a: line[:m.start(1)] + _bump(m[1]) + line[m.end(1):]}
            if a in BRIDGED:
                as_is = _table_as_is()
                P.recorded = lambda: new
                return job, _bridge_table() != as_is
            P.recorded = lambda: new
        return job, bool(audit()[0])
    except (ArithmeticError, ValueError, ZeroDivisionError, KeyError):
        return job, True                                # the change broke a reading: reported too
    finally:
        R.signed_literals, R.consts, P.recorded = real["signed"], real["consts"], real["source"]
        _clear()


# Numbers a reader records that no 1.0.1 number depends on, by key or (key, index): kept for the record and the remarks.
# The integer exponents 1.0.1 writes as `powi` (Θ⁻⁴, (ks/5.4)⁴, (4/y)⁴) are P4's truth's to check, not a float literal's.
UNREAD = {"jlh13": {"delta_v_text", "delta_v_lcdm", "terms"}, "zahid14": {"*"}, "planck18": {"omega_c_h2"},
          "wmap9": {"omega_c_h2", "omega_c", "omega_b_h2"}, "svdw04": {"delta_v"}, "cb99": {7, 8, 9, 10},
          "eh98": {("zeq", 2), ("keq", 1), ("R", 1), ("R", 3), ("f", 1), ("T0tilde", 1)},
          "tinker10": {("A", 3), ("C", 3), ("C", 4)}}
_NUMBER = r"'(-?\d[\d.e+-]*)'"


def _labels(value):
    """A label for each quoted number of a record line, in its order: an index, a key, or (key, index)."""
    if isinstance(value, dict):
        out = []
        for key, v in value.items():
            out += [("key", key)] * len(re.findall(_NUMBER, repr(key)))
            n = len(re.findall(_NUMBER, repr(v)))
            out += [(key, i) for i in range(n)] if isinstance(v, (list, tuple)) else [key] * n
        return out
    return list(range(len(re.findall(_NUMBER, repr(value)))))


def _source_jobs():
    jobs = []
    for name, line in P.recorded().items():
        skip = UNREAD.get(name, set())
        labels = _labels(__import__("ast").literal_eval(line))
        if len(labels) != len(re.findall(_NUMBER, line)):
            raise ValueError(f"{name}: the record's numbers and their labels")
        jobs += [("source", name, "", k) for k, lab in enumerate(labels)
                 if "*" not in skip and lab not in skip and not (isinstance(lab, tuple) and lab[0] in skip)]
    return jobs


def self_test():
    """Each audited number of 1.0.1, and each number of a source that the audit reads, gets its last digit changed."""
    fitted = [(f.file, f.fn) for f in fits()] + [("cosmology.rs", f"Cosmology::{p.fn}") for p in presets()]
    jobs = [("signed", f, fn, k) for f, fn in fitted for k in range(len(R.signed_literals(f)[fn]))]
    for f in R.FILES:
        for n, (owner, name, _, _, val, texts) in enumerate(R.consts(f)):
            full = f"{owner}.{name}" if owner else name
            if not isinstance(val, (str, int)) and full not in GUARDS.get(f, "").split() and (f, full) not in KERNEL_CONSTS:
                jobs += [("consts", f, n, k) for k in range(len(texts or [0]))]
    jobs += _source_jobs()
    with ProcessPoolExecutor(8) as pool:
        missed = [job for job, seen in pool.map(_tampered, jobs, chunksize=8) if not seen]
    for m in missed[:60]:
        print(f"  not reported: {m}")
    print(f"constants --self-test: {len(jobs)} numbers changed one at a time, {len(missed)} not reported")
    return 1 if missed else 0


def main(argv):
    if argv[1:] == ["--self-test"]:
        return self_test()
    if argv[1:] != ["--list"] and (len(argv) != 3 or argv[1] != "--check"):
        print(__doc__.split("\n\n")[1], file=sys.stderr)
        return 2
    problems, rows, count = audit()
    for p in problems:
        print("  " + p)
    changed = [r for r in rows if r[4]]
    if argv[1] == "--list":
        print("| 1.0.1 | has | the source's | change | why | source |\n|---|---:|---:|---:|---|---|")
        for where, got, want, rel, why, source, how, proposed in changed:
            print(f"| {where} | {got!r} | {want!r} | {rel:+.1e} | {why}{' (proposed)' if proposed else ''} | "
                  f"{how + ', ' if how else ''}{source} |")
        print("\n| Unchanged | value | source |\n|---|---:|---|")
        for where, got, _, _, why, source, how, _ in rows:
            if not why:
                print(f"| {where} | {got!r} | {how + ', ' if how else ''}{source} |")
        print("\n| Fit | numbers | source |\n|---|---:|---|")
        for f in fits():
            print(f"| `{f.fn}` | {len(f.want)} | {f.source} |")
        print("\n| Decided 2026-12-21 | what P3 found | accepted |\n|---|---|---|")
        for what, found, proposal in decisions():
            print(f"| {what} | {found} | {proposal} |")
    numbers = sum(len(f.want) for f in fits())
    print(f"constants: {len(constants())} constants, {sum(len(p.want) for p in presets())} preset values and {numbers} numbers"
          f" of {len(fits())} fits against their sources, {count} literals accounted for: {len(changed)} changed"
          f" ({sum(1 for r in changed if r[7])} proposed), {len(problems)} problems")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
