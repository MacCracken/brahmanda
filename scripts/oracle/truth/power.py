"""The truths of the transfer functions, P(k) and σ(R) (ADR 004): the published fits evaluated exactly, and σ²(R) as the whole integral.

σ²(R)/A_s = ∫₀^∞ Δ²(k) W²(kR) d ln k, with Δ²(k) = k^(3+n_s) T²(k)/2π², is the integral from k = 0 to infinity, not a rule's sum over a
cut range (R5). In x = kR it is taken in three parts:
- below x = X1, by tanh-sinh, split at each decade of k;
- above, the top-hat window is split exactly as W² = N(x) + O(x), with N = (9/2)(x² + 1)/x⁶ smooth and
  O = (9/2)((x² − 1) cos 2x − 2x sin 2x)/x⁶ oscillating. The N part is integrated to infinity in x = X1 e^s, piece by piece, until a piece
  is below 2^-140 of the sum;
- the O part is summed over half periods [X1 + jπ/2, X1 + (j + 1)π/2], each by 24-point Gauss-Legendre at 256 bits, and the partial
  sums, whose terms alternate, are extrapolated by Wynn's ε-algorithm until two estimates agree to 2^-115 (QUADPACK's QAWF does the same).
The slope's integrand 2W W′ x splits the same way, as N′ = −9(2x² + 3)/x⁶ and O′ = 9((3 − 4x²) cos 2x + (6x − x³) sin 2x)/x⁶ (R6).
"""
import math
from fractions import Fraction

from . import background as TB
from . import csigma as CS
from . import real as T

X1 = 4                          # where the top-hat tail is split into its smooth and oscillating parts


# ── Eisenstein & Hu (1998) ──────────────────────────────────────────────────────────────────────────────────────────

def no_wiggle_parts(omega_m, omega_b, h, t_cmb):
    """The k-independent part of Eqs. 26-31: (Θ², Ω_m h, α_Γ, 0.43 h s)."""
    theta = t_cmb / T.Real(Fraction(27, 10))
    wm, wb, fb = omega_m * h * h, omega_b * h * h, omega_b / omega_m
    s = T.Real("44.5") * T.log(T.Real("9.83") / wm) / T.sqrt(1 + 10 * T.power(wb, T.Real(Fraction(3, 4))))
    ag = 1 - T.Real("0.328") * T.log(431 * wm) * fb + T.Real("0.38") * T.log(T.Real("22.3") * wm) * fb * fb
    return theta * theta, omega_m * h, ag, T.Real("0.43") * h * s


def no_wiggle_at(k_h, parts):
    theta2, omh, ag, ks_per_k = parts
    ks = ks_per_k * k_h
    gamma = omh * (ag + (1 - ag) / (1 + ks ** 4))
    q = k_h * theta2 / gamma
    l0 = T.log(2 * T.exp(T.Real(1)) + T.Real("1.8") * q)
    c0 = T.Real("14.2") + 731 / (1 + T.Real("62.5") * q)
    return l0 / (l0 + c0 * q * q)


def no_wiggle(k_h, omega_m, omega_b, h, t_cmb):
    """T(k), Eqs. 26-31, k in h/Mpc."""
    return no_wiggle_at(k_h, no_wiggle_parts(omega_m, omega_b, h, t_cmb))


def _t0_tilde(k, k_eq, alpha, beta):
    q = k / (T.Real("13.41") * k_eq)
    c = T.Real("14.2") / alpha + 386 / (1 + T.Real("69.9") * T.power(q, T.Real("1.08")))
    l = T.log(T.exp(T.Real(1)) + T.Real("1.8") * beta * q)
    return l / (l + c * q * q)


def wiggle(k_h, omega_m, omega_b, h, t_cmb):
    """T(k), Eqs. 2-24, k in h/Mpc (each scale of the paper in Mpc⁻¹)."""
    theta = t_cmb / T.Real(Fraction(27, 10))
    wm, wb = omega_m * h * h, omega_b * h * h
    fb = omega_b / omega_m
    fc = 1 - fb
    k = k_h * h
    z_eq = T.Real("2.50e4") * wm / theta ** 4
    k_eq = T.Real("7.46e-2") * wm / theta ** 2
    a1 = T.power(T.Real("46.9") * wm, T.Real("0.670")) * (1 + T.power(T.Real("32.1") * wm, T.Real("-0.532")))
    a2 = T.power(T.Real("12.0") * wm, T.Real("0.424")) * (1 + T.power(T.Real("45.0") * wm, T.Real("-0.582")))
    alpha_c = T.power(a1, -fb) * T.power(a2, -fb ** 3)
    b1 = T.Real("0.944") / (1 + T.power(458 * wm, T.Real("-0.708")))
    b2 = T.power(T.Real("0.395") * wm, T.Real("-0.0266"))
    beta_c = 1 / (1 + b1 * (T.power(fc, b2) - 1))
    if fb == 0:
        return _t0_tilde(k, k_eq, T.Real(1), T.Real(1))
    b1d = T.Real("0.313") * T.power(wm, T.Real("-0.419")) * (1 + T.Real("0.607") * T.power(wm, T.Real("0.674")))
    b2d = T.Real("0.238") * T.power(wm, T.Real("0.223"))
    z_d = 1291 * T.power(wm, T.Real("0.251")) / (1 + T.Real("0.659") * T.power(wm, T.Real("0.828"))) * (1 + b1d * T.power(wb, b2d))
    r_eq = T.Real("31.5") * wb / theta ** 4 * 1000 / z_eq
    r_d = T.Real("31.5") * wb / theta ** 4 * 1000 / z_d
    s = 2 / (3 * k_eq) * T.sqrt(6 / r_eq) * T.log((T.sqrt(1 + r_d) + T.sqrt(r_d + r_eq)) / (1 + T.sqrt(r_eq)))
    k_silk = T.Real("1.6") * T.power(wb, T.Real("0.52")) * T.power(wm, T.Real("0.73")) * (1 + T.power(T.Real("10.4") * wm, T.Real("-0.95")))
    y = (1 + z_eq) / (1 + z_d)
    g = y * (-6 * T.sqrt(1 + y) + (2 + 3 * y) * T.log((T.sqrt(1 + y) + 1) / (T.sqrt(1 + y) - 1)))
    alpha_b = T.Real("2.07") * k_eq * s * T.power(1 + r_d, T.Real(Fraction(-3, 4))) * g
    beta_node = T.Real("8.41") * T.power(wm, T.Real("0.435"))
    beta_b = T.Real("0.5") + fb + (3 - 2 * fb) * T.sqrt((T.Real("17.2") * wm) ** 2 + 1)
    ks = k * s
    f = 1 / (1 + (ks / T.Real("5.4")) ** 4)
    t_c = f * _t0_tilde(k, k_eq, T.Real(1), beta_c) + (1 - f) * _t0_tilde(k, k_eq, alpha_c, beta_c)
    s_tilde = s / T.cbrt(1 + (beta_node / ks) ** 3)
    x = k * s_tilde
    j0 = T.sin(x) / x if x != 0 else T.Real(1)
    t_b = (_t0_tilde(k, k_eq, T.Real(1), T.Real(1)) / (1 + (ks / T.Real("5.2")) ** 2)
           + alpha_b / (1 + (beta_b / ks) ** 3) * T.exp(-T.power(k / k_silk, T.Real("1.4")))) * j0
    return fb * t_b + fc * t_c


# ── P(k) and σ(R) ───────────────────────────────────────────────────────────────────────────────────────────────────

def delta2(k, c):
    """Δ²(k)/A_s = k^(3 + n_s) T²(k)/2π², with the cosmology's T_CMB."""
    parts = getattr(c, "_nw", None)
    if parts is None:
        parts = c._nw = (no_wiggle_parts(c.omega_m, c.omega_b, c.h, c.t_cmb), 3 + c.n_s, 2 * T.pi() ** 2)
    t = no_wiggle_at(k, parts[0])
    return T.power(k, parts[1]) * t * t / parts[2]


_GL = {}


def _gauss_legendre_nodes(n):
    """[(node, weight)] of the n-point rule on [−1, 1] at the working precision, by Newton on the recurrence."""
    key = (T.PREC, n)
    if key in _GL:
        return _GL[key]
    out = []
    for i in range(n):
        x = T.cos(T.pi() * (i + Fraction(3, 4)) / (n + Fraction(1, 2)))
        for _ in range(100):
            p0, p1 = T.Real(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            step = p1 / dp
            x = x - step
            if abs(step) < T.Real(Fraction(1, 2 ** (T.PREC + 8))):
                break
        p0, p1 = T.Real(1), x
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        dp = n * (x * p1 - p0) / (x * x - 1)
        out.append((x, 2 / ((1 - x * x) * dp * dp)))
    _GL[key] = out
    return out


def _gl(f, a, b, n=24):
    half, mid = (b - a) / 2, (a + b) / 2
    return half * sum((w * f(mid + half * x) for x, w in _gauss_legendre_nodes(n)), T.Real(0))


MODE = {"tol": 115, "stop": 140}    # tight: the truth itself; loose (80, 95): an input moved by half an ulp, where only the
                                    # difference from the tight value counts, and 1e-25 of it is ample


class loose:
    """Within it, the integrals stop at 2^-80 and 2^-95: for the input spread's moved truths."""

    def __enter__(self):
        self.old = dict(MODE)
        MODE.update(tol=80, stop=95)

    def __exit__(self, *exc):
        MODE.update(self.old)


def _tol():
    return T.Real(Fraction(1, 2 ** MODE["tol"]))


def _stop():
    return T.Real(Fraction(1, 2 ** MODE["stop"]))


def _gl_adaptive(f, a, b, whole=None, depth=0):
    """∫ f over [a, b] by 24-point Gauss-Legendre, accepted when it agrees with the sum over the two halves to 2^-115 (then the
    halves' sum, far better still, is returned); otherwise each half is taken the same way."""
    whole = _gl(f, a, b) if whole is None else whole
    mid = (a + b) / 2
    left, right = _gl(f, a, mid), _gl(f, mid, b)
    both = left + right
    if abs(both - whole) <= _tol() * abs(both) + T.Real(Fraction(1, 2 ** 600)):
        return both
    if depth > 40:
        raise ArithmeticError("Gauss-Legendre: no convergence")
    return _gl_adaptive(f, a, mid, left, depth + 1) + _gl_adaptive(f, mid, b, right, depth + 1)


def wynn(sums):
    """The limit Wynn's ε-algorithm extrapolates from a sequence of partial sums (its last even column's last entry)."""
    prev, cur = [T.Real(0)] * (len(sums) + 1), list(sums)
    best = cur[-1]
    for col in range(1, len(sums)):
        nxt = []
        for i in range(len(cur) - 1):
            d = cur[i + 1] - cur[i]
            if d == 0:
                return cur[i + 1]
            nxt.append(prev[i + 1] + 1 / d)
        prev, cur = cur, nxt
        if col % 2 == 0 and cur:
            best = cur[-1]
        if len(cur) < 2:
            break
    return best


def _oscillating_tail(f):
    """∫_X1^∞ f(x) dx for f oscillating with half period π/2 and alternating half-period integrals."""
    sums, total, previous = [], T.Real(0), None
    half = T.pi() / 2
    for j in range(400):
        a = X1 + j * half
        total = total + _gl(f, a, a + half, 16)
        sums.append(total)
        if j >= 12 and j % 4 == 3:
            est = wynn(sums[-24:] if len(sums) > 24 else sums)
            if previous is not None and abs(est - previous) <= abs(est) * _tol() + T.Real(Fraction(1, 2 ** 400)):
                return est
            previous = est
    raise ArithmeticError("oscillating tail: Wynn's ε did not settle")


def _smooth_tail(f):
    """∫_X1^∞ f(x) dx for f smooth and decaying, in x = X1 e^s, pieces s ∈ [0, 1], [1, 2], [2, 4], … until one is below 2^-140 of
    the sum."""
    g = lambda s: f(X1 * T.exp(s)) * X1 * T.exp(s)  # noqa: E731
    total, lo = _gl_adaptive(g, T.Real(0), T.Real(1)), T.Real(1)
    for j in range(60):
        piece = _gl_adaptive(g, lo, lo * 2)
        total = total + piece
        if abs(piece) <= abs(total) * _stop():
            return total
        lo = lo * 2
    raise ArithmeticError("smooth tail: no convergence")


def _below(f, k_hi):
    """∫₀^k_hi f(k) dk/k, over u = ln k, a decade (ln 10) at a time downward from ln k_hi, until a decade is below 2^-140 of the sum."""
    g = lambda u: f(T.exp(u))  # noqa: E731
    hi, step = T.log(k_hi), T.log(T.Real(10))
    total = T.Real(0)
    for j in range(400):
        piece = _gl_adaptive(g, hi - step, hi)
        total = total + piece
        if j >= 2 and abs(piece) <= abs(total) * _stop():
            return total
        hi = hi - step
    raise ArithmeticError("below: no convergence")


def _exact(x):
    """A key for a number that tells a Real moved by half an ulp from the float it was."""
    if isinstance(x, T.Real):
        f = float(x)
        return (f, float((x - T.Real(f)) * T.Real(2) ** 80))
    return (x, 0.0)


_CACHE = {}


def _cached(name, fn, *key):
    k = (name, MODE["tol"], *(_exact(x) for x in key))
    if k not in _CACHE:
        if len(_CACHE) > 512:
            _CACHE.clear()
        _CACHE[k] = fn()
    return _CACHE[k]


def _shape(c):
    return c.omega_m, c.omega_b, c.h, c.t_cmb, c.n_s


ENGINE = "c" if CS.available() else "python"     # truth/sigma.c, the same algorithm in C, held to this one by truth_check.py --engines


def sigma2_raw(r, c, filter_=0):
    """σ²(R)/A_s, cached by R, the filter and the fields Δ² reads."""
    if ENGINE == "c":
        return _cached(("s2", filter_), lambda: CS.raw(filter_, r, c, MODE["tol"], MODE["stop"]), r, *_shape(c))
    return _cached(("s2py", filter_), lambda: _sigma2_raw(r, c, filter_), r, *_shape(c))


def dsigma2_dlnr_raw(r, c):
    if ENGINE == "c":
        return _cached("ds2", lambda: CS.raw(3, r, c, MODE["tol"], MODE["stop"]), r, *_shape(c))
    return _cached("ds2py", lambda: _dsigma2_dlnr_raw(r, c), r, *_shape(c))


def _sigma2_raw(r, c, filter_=0):
    """σ²(R)/A_s, the whole integral, for the top hat (0), the Gaussian (1) or sharp k (2)."""
    d2 = lambda k: delta2(k, c)  # noqa: E731
    if filter_ == 2:
        return _below(d2, 1 / r)
    if filter_ == 1:
        return _below(lambda k: d2(k) * T.exp(-(k * r) ** 2), T.Real(30) / r)
    low = _below(lambda k: d2(k) * TB.tophat(k * r) ** 2, X1 / r)
    smooth = _smooth_tail(lambda x: d2(x / r) * Fraction(9, 2) * (x * x + 1) / x ** 7)
    osc = _oscillating_tail(lambda x: d2(x / r) * Fraction(9, 2) * ((x * x - 1) * T.cos(2 * x) - 2 * x * T.sin(2 * x)) / x ** 7)
    return low + smooth + osc


def _dsigma2_dlnr_raw(r, c):
    """d(σ²/A_s)/d ln R = ∫ Δ²(k) 2W(x)W′(x) x d ln k, the whole integral (top hat)."""
    d2 = lambda k: delta2(k, c)  # noqa: E731
    low = _below(lambda k: d2(k) * 2 * TB.tophat(k * r) * TB.tophat_deriv(k * r) * k * r, X1 / r)
    smooth = _smooth_tail(lambda x: d2(x / r) * (-9) * (2 * x * x + 3) / x ** 7)
    osc = _oscillating_tail(lambda x: d2(x / r) * 9 * ((3 - 4 * x * x) * T.cos(2 * x) + (6 * x - x ** 3) * T.sin(2 * x)) / x ** 7)
    return low + smooth + osc


def _gaussian_moment_raw(p, r, c):
    """S_p(R)/A_s, the whole integral, as `gaussian_moment` has it from C."""
    return _below(lambda k: delta2(k, c) * (k * r) ** (2 * p) * T.exp(-(k * r) ** 2), T.Real(30) / r)


def engines(kind, r, c):
    """One integral of truth/sigma.c's six kinds by C and by this file."""
    mine = _dsigma2_dlnr_raw(r, c) if kind == 3 else _gaussian_moment_raw(kind - 3, r, c) if kind > 3 else _sigma2_raw(r, c, kind)
    return CS.raw(kind, r, c, MODE["tol"], MODE["stop"]), mine


def a_s(c):
    """A_s = σ₈²/(σ²(8 Mpc/h)/A_s)."""
    return c.sigma_8 ** 2 / sigma2_raw(T.Real(8), c)


def gaussian_moment(p, r, c):
    """S_p(R)/A_s = ∫ Δ²(k) y^(2p) e^(−y²) d ln k, y = kR, the whole integral (truth/sigma.c's kinds 1, 4 and 5)."""
    kind = (1, 4, 5)[p]
    return _cached(("mom", p), lambda: CS.raw(kind, r, c, MODE["tol"], MODE["stop"]), r, *_shape(c))


_RNL = {}


def nonlinear_scale(z, c, amplitude):
    """(R_nl, n_eff, C) with σ_G(R_nl) = 1 exactly, or None where σ_G < 1 already at R = 0.01 (Halofit's linear regime): Newton on
    ln S₀ in ln R with the whole moments, until a step is below 2^-(tol − 10) of ln R. Cached by the row's exact inputs."""
    key = ("rnl", MODE["tol"], *(_exact(x) for x in (z, *[getattr(c, f) for f in TB.FIELDS])))
    if key in _RNL:
        return _RNL[key]
    s = lambda p, x: amplitude * gaussian_moment(p, T.exp(x), c)  # noqa: E731
    if s(0, T.log(T.Real("0.01"))) <= 1:
        _RNL[key] = None
        return None
    x, tol = T.Real(0), T.Real(Fraction(1, 2 ** (MODE["tol"] - 10)))
    lo, hi = T.log(T.Real("0.01")), T.log(T.Real(10)) * T.Real("3.5")
    for _ in range(80):
        s0, s1 = s(0, x), s(1, x)
        f = T.log(s0)
        if f > 0:
            lo = x
        else:
            hi = x
        step = f / (-2 * s1 / s0)
        nxt = x - step
        if not lo < nxt < hi:
            nxt = (lo + hi) / 2
        if abs(nxt - x) <= tol * (1 + abs(x)):
            x = nxt
            break
        x = nxt
    else:
        raise ArithmeticError("Halofit's R_nl: no convergence")
    s0, s1, s2 = s(0, x), s(1, x), s(2, x)
    ratio = 2 * s1 / s0
    out = (T.exp(x), ratio - 3, ratio * ratio + 4 * (s1 - s2) / s0)
    if len(_RNL) > 256:
        _RNL.clear()
    _RNL[key] = out
    return out


def halofit(k, z, c):
    """Smith et al. (2003), Appendix C, on exact R_nl, n_eff and C, with 1.0.1's documented interpolation of f₁, f₂, f₃."""
    d = TB.growth_factor_w(z, c)
    amplitude = a_s(c) * d * d
    lin = amplitude * delta2(k, c)
    found = nonlinear_scale(z, c, amplitude)
    if found is None:
        return lin
    r_nl, n, cc = found
    R = T.Real
    ten = R(10)
    a_n = T.power(ten, R("1.4861") + R("1.8369") * n + R("1.6762") * n ** 2 + R("0.7940") * n ** 3 + R("0.1670") * n ** 4 - R("0.6206") * cc)
    b_n = T.power(ten, R("0.9463") + R("0.9466") * n + R("0.3084") * n ** 2 - R("0.9400") * cc)
    c_n = T.power(ten, R("-0.2807") + R("0.6669") * n + R("0.3214") * n ** 2 - R("0.0793") * cc)
    gamma_n = R("0.8649") + R("0.2989") * n + R("0.1631") * cc
    alpha_n = R("1.3884") + R("0.3700") * n - R("0.1452") * n ** 2
    beta_n = R("0.8291") + R("0.9854") * n + R("0.3401") * n ** 2
    mu_n = T.power(ten, R("-3.5442") + R("0.1908") * n)
    nu_n = T.power(ten, R("0.9589") + R("1.2857") * n)
    opz = 1 + z
    e2 = TB.e2(opz, c)
    om = c.omega_m * opz ** 3 / e2
    ov = c.omega_lambda * TB.de_ratio(opz, c) / e2
    if abs(1 - om) > R("0.01"):
        frac = ov / (1 - om)
        mix = lambda flat, open_: frac * T.power(om, R(flat)) + (1 - frac) * T.power(om, R(open_))  # noqa: E731
        f1, f2, f3 = mix("-0.0307", "-0.0732"), mix("-0.0585", "-0.1423"), mix("0.0743", "0.0725")
    else:
        f1 = f2 = f3 = R(1)
    y = k * r_nl
    q = lin * T.power(1 + lin, beta_n) / (1 + alpha_n * lin) * T.exp(-(y / 4 + y * y / 8))
    hp = a_n * T.power(y, 3 * f1) / (1 + b_n * T.power(y, f2) + T.power(f3 * c_n * y, 3 - gamma_n))
    return q + hp / (1 + mu_n / y + nu_n / (y * y))


LIMBER_BITS = 110               # what the octaves leave out is below 2^-LIMBER_BITS of the whole


def _limber_edges(z_max, c):
    """The mesh over t: octaves, and each panel split until ln(E² − Ω_m(1 + z)³/x*) bends little over it, x* where the growth fit's
    denominator is 0. As floats: a mesh may be any."""
    x_pole = 222.8
    om, ok, orad, ol, w0, wa = (float(getattr(c, k)) for k in ("omega_m", "omega_k", "omega_r", "omega_lambda", "w0", "wa"))

    def bend(t):
        x = 1.0 + z_max * t * t
        d2 = 3 * wa / x
        d1 = 3 * (1 + w0 + wa) - d2
        terms = ((orad * x * x, 4.0), (om * (1 - 1 / x_pole) * x, 3.0), (ok, 2.0))         # each over x²
        l0 = ol * x ** (1 + 3 * (w0 + wa)) * math.exp(-3 * wa * (1 - 1 / x))
        f = sum(v for v, _ in terms) + l0
        a = (sum(v * n for v, n in terms) + d1 * l0) / f
        b = (sum(v * n * n for v, n in terms) + (d1 * d1 + d2) * l0) / f
        return abs(b - a * a)
    out = []

    def split(a, b, depth):
        wide = math.log((1 + z_max * b * b) / (1 + z_max * a * a))
        if depth < 40 and any(bend(a + (b - a) * k / 8) * wide * wide > 0.25 for k in range(9)):
            split(a, (a + b) / 2, depth + 1)
            split((a + b) / 2, b, depth + 1)
        else:
            out.append(b)
    octaves = max(24, math.ceil(LIMBER_BITS / 2 / (3 - float(c.n_s)))) + max(0, math.ceil(math.log2(z_max) / 2))
    lo = 2.0 ** -octaves
    out.append(lo)
    for j in range(octaves - 1, -1, -1):
        n = 8 if j == 0 else 4 if j == 1 else 2
        for i in range(n):
            split(2.0 ** -(j + 1) * (1 + i / n), 2.0 ** -(j + 1) * (1 + (i + 1) / n), 0)
    return [T.Real(0)] + [T.Real(t) for t in out]


_UPTO = {}


def _integrals_to_nodes(points):
    """M with Σⱼ M[i][j] f(xⱼ) = ∫₋₁^xᵢ of the polynomial through f at the rule's nodes: by its Legendre coefficients, which the rule gives
    exactly, and ∫₋₁^x P_n = (P_(n+1)(x) − P_(n−1)(x))/(2n + 1)."""
    if points not in _UPTO:
        nodes = _gauss_legendre_nodes(points)
        table = []
        for x, _ in nodes:
            p = [T.Real(1), x]
            for n in range(1, points):
                p.append(((2 * n + 1) * x * p[n] - n * p[n - 1]) / (n + 1))
            table.append(p)
        _UPTO[points] = [[w / 2 * (1 + pi[1] + sum((pj[n] * (pi[n + 1] - pi[n - 1]) for n in range(1, points)), T.Real(0)))
                          for (_, w), pj in zip(nodes, table)] for pi in table]
    return _UPTO[points]


def limber(l, z_max, c, points=24):
    """C_l = (1/χ_max²) ∫₀^z_max P(k = (l + ½)/χ(z), z)/χ(z)² dχ/dz dz, over t with z = z_max t². The t range is cut into octaves
    [2^-(j+1), 2^-j] (8, 4 and then 2 panels each, from the top), split further where E² bends, below which the integrand, which goes as
    t^(5 − 2n_s) ln²t, leaves less than 2^-110; each panel by `points`-point Gauss-Legendre, and χ carried from panel to panel, each node's by the
    integral of the polynomial through dχ/dt at its panel's nodes. The self-check compares 24 points with 32."""
    c_h0 = T.Real(MB_C_KM_S()) / (100 * c.h)
    zm = T.Real(z_max)
    lh = T.Real(l) + Fraction(1, 2)
    d0 = TB.growth_factor_w(T.Real(0), c)
    amp = a_s(c)
    dchi = lambda t: c_h0 * 2 * zm * t / T.sqrt(TB.e2(1 + zm * t * t, c))  # noqa: E731

    def integrand(t, chi):
        z = zm * t * t
        k = lh / chi / c.h
        tk = no_wiggle(k, c.omega_m, c.omega_b, c.h, c.t_cmb)
        d = TB.growth_factor_w(z, c) / d0
        p = amp * T.power(k, c.n_s) * tk * tk * d * d / c.h ** 3
        return p / (chi * chi) * dchi(t)
    edges = _limber_edges(float(z_max), c)
    nodes, upto = _gauss_legendre_nodes(points), _integrals_to_nodes(points)
    chi_start, total = T.Real(0), T.Real(0)
    for a, b in zip(edges, edges[1:]):
        half, mid = (b - a) / 2, (a + b) / 2
        slopes = [dchi(mid + half * x) for x, _ in nodes]
        for (x, w), row in zip(nodes, upto):
            chi = chi_start + half * sum((m * v for m, v in zip(row, slopes)), T.Real(0))
            total = total + w * half * integrand(mid + half * x, chi)
        chi_start = chi_start + half * sum((w * v for (_, w), v in zip(nodes, slopes)), T.Real(0))
    return total / (chi_start * chi_start)


def MB_C_KM_S():
    import constants as P3
    return P3.value("C_KM_S")
