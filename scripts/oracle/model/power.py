"""power_spectrum.rs's transfer functions, P(k), σ(R) and A_s in binary64 (ADR 004): 1.0.1's formulas in its operation order, but
for the repairs P4 settled. σ²(R) is the whole integral (R5), and so is its slope's (R6), each in the parts the truth uses:
- below k_lo the closed leading term Δ²(k_lo) w(k_lo R)/(3 + n_s + p), where Δ² goes as k^(3+n_s) and the window's weight w as x^p;
  T(k) ≈ 1 − 440q² there, so k_lo has to be small enough for 440 q² times the head's share of the integral to vanish. For n_s near −3
  that share is most of it, so a steep spectrum's k_lo is lower (R26);
- from k_lo to x = kR = X1, hisab's rule over u = ln k, in panels no wider than LOW_WIDTH;
- above X1 the top hat's W² = N + O exactly: N = (9/2)(x² + 1)/x⁶ by hisab's rule over s = ln(x/X1), in panels no wider than
  SMOOTH_WIDTH, up to S = ln(max(1, R K_TURN/X1)) + SMOOTH_NATS/(5 − n_s): past the transfer function's turnover, then as far as the
  integrand, which falls as x^(n_s − 5), takes to drop SMOOTH_NATS e-folds;
- O = (9/2)((x² − 1) cos 2x − 2x sin 2x)/x⁶ by hisab's rule over half periods of length π/2, OSC_HALVES of them, whose partial sums
  are then averaged OSC_AVERAGES times (Euler's transform of an alternating series).
`_101` keeps 1.0.1's own σ² (5-point Gauss-Legendre over a cut range) for --old. In the Eisenstein & Hu fits a division by a
computed value is N.div: binary64's infinity or NaN where Python's `/` raises.
"""
import math

import constants as P3

from . import background as MB
from . import cosmology as MC
from . import num as N
from .quad import gauss_legendre

PI, EULER, LN_10 = math.pi, math.e, 2.302585092994046
T_CMB_DEFAULT = P3.value("T_CMB_DEFAULT")       # R17: Fixsen 2009
LN_K_MIN, KR_MAX, GL_PANELS_PER_EFOLD = -4.0 * LN_10, 200.0, 16.0

X1 = 4.0                        # where the top-hat tail is split (P4)
K_LO_Q = 1e-7                   # k_lo = min(K_LO_Q, K_LO_X / R) h/Mpc (P4)
K_LO_X = 1e-6
STEEP_BELOW = -1.5              # for an n_s below this, k_lo = min(STEEP_K_LO_Q, STEEP_K_LO_X / R), and MOMENT_LO_STEEP (R26, M6)
STEEP_K_LO_Q = 1e-12
STEEP_K_LO_X = 1e-9
K_LO_TURN = 2e-6                # R34: nor is k_lo above this share of Ω_m h/Θ², where T(k) turns; a steep one's is STEEP_K_LO_TURN. They
STEEP_K_LO_TURN = 2e-11         # are felt for Ω_m h below about 0.05
R_MOST = 1e50                   # R35: from about 1e51 Mpc/h the tail's first x⁶ overflows
R_MOST_SMOOTH = 1e150           # the other filters' bound: from about 1e154 R² overflows
SIGMA2_LEAST = 2.0 ** -960      #      and a σ²/A_s below this has lost digits, or is 0
LOW_WIDTH = 1.0                 # the widest ln k panel below X1 (P4)
MOST_PANELS = 4096.0            # no range that has a value takes a third of this
K_TURN = 1.0                    # h/Mpc, past the transfer function's turnover
SMOOTH_NATS = 45.0              # N's tail stops where the integrand has fallen this many e-folds (P4)
SMOOTH_WIDTH = 1.0
OSC_HALVES = 48                 # half periods of O summed, then averaged (P4)
OSC_AVERAGES = 24
GAUSSIAN_X = 6.5                # the Gaussian's integral stops at x = kR = 6.5, where e^(−x²) is 4.5e-19 (P4)
N_S_RANGE = (-3.0, 4.0)        # the top hat's documented range, decided 2026-12-21: (−3, 4]. Its integral converges to 5, but past
                                # about 4.4 the smooth tail's k^(3+n_s) overflows


# ── Eisenstein & Hu ─────────────────────────────────────────────────────────────────────────────────────────────────

class EhNoWiggle:
    def __init__(self, omega_m, omega_b, h, t_cmb):
        theta = t_cmb / 2.7
        wm = omega_m * h * h
        wb = omega_b * h * h
        fb = N.div(omega_b, omega_m)
        self.s_mpc = N.div(44.5 * N.ln(N.div(9.83, wm)), N.sqrt(1.0 + 10.0 * N.powf(wb, 0.75)))
        self.alpha_gamma = 1.0 - 0.328 * N.ln(431.0 * wm) * fb + 0.38 * N.ln(22.3 * wm) * fb * fb
        self.h, self.theta2, self.omega_m_h = h, theta * theta, omega_m * h

    def transfer(self, k_h):
        ks = 0.43 * k_h * self.h * self.s_mpc
        ks2 = ks * ks
        gamma_eff = self.omega_m_h * (self.alpha_gamma + N.div(1.0 - self.alpha_gamma, 1.0 + ks2 * ks2))
        q = N.div(k_h * self.theta2, gamma_eff)
        l0 = N.ln(2.0 * EULER + 1.8 * q)
        c0 = 14.2 + N.div(731.0, 1.0 + 62.5 * q)
        return N.div(l0, l0 + c0 * q * q)


class EhWiggle:
    def __init__(self, omega_m, omega_b, h, t_cmb):
        theta = t_cmb / 2.7
        wm = omega_m * h * h
        wb = omega_b * h * h
        f_b = N.div(omega_b, omega_m)
        f_c = 1.0 - f_b
        z_eq = 2.5e4 * wm * N.powi(theta, -4)
        k_eq = 7.46e-2 * wm * N.powi(theta, -2)
        a1 = N.powf(46.9 * wm, 0.670) * (1.0 + N.powf(32.1 * wm, -0.532))
        a2 = N.powf(12.0 * wm, 0.424) * (1.0 + N.powf(45.0 * wm, -0.582))
        alpha_c = N.powf(a1, -f_b) * N.powf(a2, -N.powi(f_b, 3))
        b1_c = N.div(0.944, 1.0 + N.powf(458.0 * wm, -0.708))
        b2_c = N.powf(0.395 * wm, -0.0266)
        beta_c = N.div(1.0, 1.0 + b1_c * (N.powf(f_c, b2_c) - 1.0))
        self.h, self.f_b, self.f_c, self.k_eq = h, f_b, f_c, k_eq
        self.s = self.k_silk = self.alpha_b = self.beta_b = self.beta_node = 0.0
        self.alpha_c, self.beta_c = alpha_c, beta_c
        if f_b == 0.0:
            return
        b1_d = 0.313 * N.powf(wm, -0.419) * (1.0 + 0.607 * N.powf(wm, 0.674))
        b2_d = 0.238 * N.powf(wm, 0.223)
        z_d = N.div(1291.0 * N.powf(wm, 0.251), 1.0 + 0.659 * N.powf(wm, 0.828)) * (1.0 + b1_d * N.powf(wb, b2_d))
        r_coeff = 31.5e3 * wb * N.powi(theta, -4)
        r_eq = N.div(r_coeff, z_eq)
        r_d = N.div(r_coeff, z_d)
        # R29: ln((√(1 + R_d) + √(R_d + R_eq))/(1 + √R_eq)), whose argument comes down to 1 in little matter, by what it is over 1.
        root = N.sqrt(r_eq)
        over = N.div(N.div(r_d, N.sqrt(1.0 + r_d) + 1.0) + N.div(r_d, N.sqrt(r_d + r_eq) + root), 1.0 + root)
        self.s = N.div(2.0, 3.0 * k_eq) * N.sqrt(N.div(6.0, r_eq)) * N.ln_1p(over)
        self.k_silk = 1.6 * N.powf(wb, 0.52) * N.powf(wm, 0.73) * (1.0 + N.powf(10.4 * wm, -0.95))
        y = N.div(1.0 + z_eq, 1.0 + z_d)
        g_y = eh_g(y) if not OLD_G else eh_g_101(y)
        self.alpha_b = 2.07 * k_eq * self.s * N.powf(1.0 + r_d, -0.75) * g_y
        self.beta_node = 8.41 * N.powf(wm, 0.435)
        self.beta_b = 0.5 + f_b + (3.0 - 2.0 * f_b) * N.sqrt(N.powi(17.2 * wm, 2) + 1.0)

    def t0_tilde(self, k, alpha, beta):
        q = N.div(k, 13.41 * self.k_eq)
        c = N.div(14.2, alpha) + N.div(386.0, 1.0 + 69.9 * N.powf(q, 1.08))          # the port works q, c's second term and l out
        l = N.ln(EULER + 1.8 * beta * q)  # noqa: E741                                 once for the three T̃₀ of a k
        return N.div(l, l + c * q * q)

    def transfer(self, k_h):
        k = k_h * self.h
        if self.f_b == 0.0:
            return self.t0_tilde(k, 1.0, 1.0)
        ks = k * self.s
        f = N.div(1.0, 1.0 + N.powi(ks / 5.4, 4))
        t_c = f * self.t0_tilde(k, 1.0, self.beta_c) + (1.0 - f) * self.t0_tilde(k, self.alpha_c, self.beta_c)
        s_tilde = N.div(self.s, N.cbrt(1.0 + N.powi(N.div(self.beta_node, ks), 3)))
        x = k * s_tilde
        j0 = 1.0 if abs(x) < 1e-8 else N.div(N.sin(x), x)
        t_b = (N.div(self.t0_tilde(k, 1.0, 1.0), 1.0 + N.powi(ks / 5.2, 2))
               + N.div(self.alpha_b, 1.0 + N.powi(N.div(self.beta_b, ks), 3)) * N.exp(-N.powf(N.div(k, self.k_silk), 1.4))) * j0
        return self.f_b * t_b + self.f_c * t_c


OLD_G = False
G_SERIES_FROM = 0.5             # R22: G(y) by its series from y = 0.5; below, the closed form cancels at most 11× (P4)
G_TERMS = 90                    # u² ≤ 2/3 there, and term n is under (2/3)^n / n of the first


def eh_g_101(y):
    sqrt_1py = N.sqrt(1.0 + y)
    return y * (-6.0 * sqrt_1py + (2.0 + 3.0 * y) * N.ln(N.div(sqrt_1py + 1.0, sqrt_1py - 1.0)))


_G_C = [P3.M.round_exact(P3.Q(4 * n, (2 * n + 1) * (2 * n + 3))) for n in range(1, 1 + G_TERMS)]


def eh_g(y):
    """EH98 Eq. 15's G(y) = y[−6√(1+y) + (2 + 3y) ln((√(1+y) + 1)/(√(1+y) − 1))]. R22: its two terms cancel to leading order (by
    150× at Planck's y ≈ 3, more as y grows). With u = 1/√(1+y), ln(…) = 2 atanh u and 2 + 3y = 3/u² − 1, so the bracket is
    2 Σ_{n≥1} 4n u^(2n+1)/((2n+1)(2n+3)), every term positive. From G_SERIES_FROM up it is summed by Horner's rule in u²."""
    if y < G_SERIES_FROM:
        return eh_g_101(y)
    u = N.div(1.0, N.sqrt(1.0 + y))
    u2 = u * u
    acc = _G_C[-1]
    for coef in reversed(_G_C[:-1]):
        acc = acc * u2 + coef
    return 2.0 * y * acc * u2 * u


def validate_transfer_inputs(k, omega_m, omega_b, h, context):
    for v in (k, omega_m, omega_b, h):
        N.require_finite(v, context)
    if k <= 0.0 or omega_m <= 0.0 or h <= 0.0:
        raise N.invalid_structure("transfer function: k, omega_m, h must be positive")
    if not 0.0 <= omega_b <= omega_m:
        raise N.invalid_structure("transfer function: omega_b must be in [0, omega_m]")


def require_matter(c):
    if not c.omega_m > 0.0:
        raise N.invalid_structure("power spectrum: omega_m must be positive")


def transfer_function_eh(k, omega_m, omega_b, h):
    validate_transfer_inputs(k, omega_m, omega_b, h, "transfer_function_eh")
    return N.ensure_finite(EhNoWiggle(omega_m, omega_b, h, T_CMB_DEFAULT).transfer(k), "transfer_function_eh")


def transfer_function_eh_wiggle(k, omega_m, omega_b, h):
    validate_transfer_inputs(k, omega_m, omega_b, h, "transfer_function_eh_wiggle")
    return N.ensure_finite(EhWiggle(omega_m, omega_b, h, T_CMB_DEFAULT).transfer(k), "transfer_function_eh_wiggle")


def primordial_power(k, c):
    N.require_finite(k, "primordial_power")
    if k <= 0.0:
        raise N.invalid_structure("primordial_power: k must be positive")
    return N.ensure_finite(N.powf(k, c.n_s), "primordial_power")


def delta2_raw_k(k, u, n_s, tf):
    """Δ²/A_s = k^(3+n_s) T²(k)/2π², with the power as 1.0.1 writes it, exp((3 + n_s) u). (P4 measured pow(k, 3 + n_s) instead:
    the integrals moved by under an ulp, so the form stays.)"""
    t = tf.transfer(k)
    power = N.exp((3.0 + n_s) * u)
    return power * t * t / (2.0 * PI * PI)


def delta2_raw(u, n_s, tf):
    return delta2_raw_k(N.exp(u), u, n_s, tf)


# ── σ²(R), whole (R5, R6) ───────────────────────────────────────────────────────────────────────────────────────────

def _panels(width_needed, width):
    """Panels no wider than `width` over `width_needed`, at least one. A range that is not finite, an end of it having
    overflowed (R below about 2e-308), or that would take more than MOST_PANELS (a Schechter slope in the tens of thousands, whose
    integral overflows), gets one panel, over which the rule gives a NaN or an infinity."""
    if not width_needed <= MOST_PANELS * width:
        return 1
    return max(1, int(N.ceil(width_needed / width)))


def _euler(sums, times):
    """Averages a sequence of partial sums of an alternating series `times` times, each time pairwise, and gives the last entry."""
    s = list(sums)
    for _ in range(times):
        s = [(a + b) * 0.5 for a, b in zip(s, s[1:])]
    return s[-1]


def smooth_length(r, n_s):
    return N.ln(N.max_(1.0, r * K_TURN / X1)) + SMOOTH_NATS / (5.0 - n_s)


def _tail(r, tf, n_s, smooth, osc):
    """∫ over x ≥ X1 of Δ²(x/R) (N + O)(x) dx/x, for N and O given as functions of x."""
    def fs(s):
        x = X1 * N.exp(s)
        return delta2_raw(N.ln(x / r), n_s, tf) * smooth(x)

    def fo(x):
        return delta2_raw(N.ln(x / r), n_s, tf) * osc(x) / x
    s_max = smooth_length(r, n_s)
    part_s = gauss_legendre(fs, 0.0, s_max, _panels(s_max, SMOOTH_WIDTH))
    half = PI / 2.0
    sums, total = [], 0.0
    for j in range(OSC_HALVES):
        a = X1 + float(j) * half
        total += gauss_legendre(fo, a, a + half, 1)
        sums.append(total)
    return part_s + _euler(sums[-(OSC_AVERAGES + 1):], OSC_AVERAGES)


def _k_lo(r, n_s, tf):
    turn = tf.omega_m_h / tf.theta2
    if n_s < STEEP_BELOW:
        return N.min_(N.min_(STEEP_K_LO_Q, STEEP_K_LO_X / r), STEEP_K_LO_TURN * turn)
    return N.min_(N.min_(K_LO_Q, K_LO_X / r), K_LO_TURN * turn)


def _low(r, tf, n_s, weight, p):
    """∫₀^(X1/R) Δ²(k) weight(kR) d ln k, the weight going as x^p at 0: the leading term below k_lo, then the rule over ln k."""
    k_lo = _k_lo(r, n_s, tf)
    u_lo, u_hi = N.ln(k_lo), N.ln(X1 / r)
    head = delta2_raw(u_lo, n_s, tf) * weight(k_lo * r) / (3.0 + n_s + p)
    body = gauss_legendre(lambda u: delta2_raw(u, n_s, tf) * weight(N.exp(u) * r), u_lo, u_hi, _panels(u_hi - u_lo, LOW_WIDTH))
    return head + body


def smooth_weight(x):
    """N = (9/2)(x² + 1)/x⁶, the top hat's smooth part; where x⁶ overflows, its leading term, which is all of it (R35)."""
    x6 = N.powi(x, 6)
    return 4.5 / N.powi(x, 4) if x6 == math.inf else 4.5 * (x * x + 1.0) / x6


def smooth_weight_deriv(x):
    """N′ = −9(2x² + 3)/x⁶."""
    x6 = N.powi(x, 6)
    return -18.0 / N.powi(x, 4) if x6 == math.inf else -9.0 * (2.0 * x * x + 3.0) / x6


def sigma2_unnormalized(r, c, filter_=MC.TOPHAT):
    require_matter(c)
    _n_s_ok(c, "sigma_r", filter_ == MC.TOPHAT)           # outside, the integral diverges: A_s is then NaN
    if r > (R_MOST if filter_ == MC.TOPHAT else R_MOST_SMOOTH):
        raise N.computation("sigma_r", "R is too large for the integral")
    value = _sigma2_whole(r, c, filter_)
    if value < SIGMA2_LEAST:
        raise N.computation("sigma_r", "sigma is too small for the integral")
    return value


def _sigma2_whole(r, c, filter_):
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    n_s = c.n_s
    if filter_ == MC.SHARP_K:
        k_lo = _k_lo(r, n_s, tf)
        u_lo, u_hi = N.ln(k_lo), N.ln(1.0 / r)               # k_lo ≤ K_LO_X/R, always below 1/R
        return delta2_raw(u_lo, n_s, tf) / (3.0 + n_s) + gauss_legendre(
            lambda u: delta2_raw(u, n_s, tf), u_lo, u_hi, _panels(u_hi - u_lo, LOW_WIDTH))
    if filter_ == MC.GAUSSIAN:
        k_lo = _k_lo(r, n_s, tf)
        u_lo, u_hi = N.ln(k_lo), N.ln(GAUSSIAN_X / r)
        return delta2_raw(u_lo, n_s, tf) / (3.0 + n_s) + gauss_legendre(
            lambda u: delta2_raw(u, n_s, tf) * N.exp(-N.exp(2.0 * u) * r * r), u_lo, u_hi, _panels(u_hi - u_lo, LOW_WIDTH))
    low = _low(r, tf, n_s, lambda x: N.powi(MC.window(MC.TOPHAT, x), 2), 0.0)
    tail = _tail(r, tf, n_s, smooth_weight,
                 lambda x: 4.5 * ((x * x - 1.0) * N.cos(2.0 * x) - 2.0 * x * N.sin(2.0 * x)) / N.powi(x, 6))
    return low + tail


def dsigma2_dlnr_unnormalized(r, c):
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    n_s = c.n_s
    low = _low(r, tf, n_s, lambda x: 2.0 * MC.window(MC.TOPHAT, x) * MC.tophat_window_deriv(x) * x, 2.0)
    tail = _tail(r, tf, n_s, smooth_weight_deriv,
                 lambda x: 9.0 * ((3.0 - 4.0 * x * x) * N.cos(2.0 * x) + (6.0 * x - x * x * x) * N.sin(2.0 * x)) / N.powi(x, 6))
    return low + tail


def _n_s_ok(c, context, tophat=True):
    """The whole integral exists for −3 < n_s, and for the top hat below 5; the top hat's documented range is (−3, 4], the
    maintainer's decision of 2026-12-21 (ADR 003 row 35). Outside, the function refuses, and A_s is NaN."""
    if tophat and not N_S_RANGE[0] < c.n_s <= N_S_RANGE[1]:
        raise N.invalid_structure(f"{context}: n_s must be in (-3, 4] for the top-hat integral")
    if not N_S_RANGE[0] < c.n_s <= N_S_RANGE[1]:          # the other filters' own integrals want n_s > −3 alone, but σ₈'s wants this
        raise N.invalid_structure(f"{context}: n_s must be in (-3, 4] for sigma_8's normalization")


# ── 1.0.1's σ² and slope, for --old ─────────────────────────────────────────────────────────────────────────────────

def _integrate_lnk_101(f, a, b, context):
    panels = max(int(N.ceil((b - a) * GL_PANELS_PER_EFOLD)), 16)
    v = gauss_legendre(f, a, b, panels, points=5)
    if not math.isfinite(v):
        raise N.computation(context, "integral is not finite")
    return v


def delta2_raw_k_101(k, u, n_s, tf):
    t = tf.transfer(k)
    return N.exp((3.0 + n_s) * u) * t * t / (2.0 * PI * PI)


def sigma2_unnormalized_101(r, c, filter_=MC.TOPHAT):
    require_matter(c)
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    ln_k_max = N.ln(1.0 / r) if filter_ == MC.SHARP_K else N.ln(KR_MAX / r)
    if ln_k_max <= LN_K_MIN:
        return 0.0
    n_s = c.n_s
    if filter_ == MC.SHARP_K:
        return _integrate_lnk_101(lambda u: delta2_raw(u, n_s, tf), LN_K_MIN, ln_k_max, "sigma_r")

    def f(u):
        k = N.exp(u)
        w = MC.window_101(filter_, k * r)
        return delta2_raw_k(k, u, n_s, tf) * w * w
    return _integrate_lnk_101(f, LN_K_MIN, ln_k_max, "sigma_r")


# ── A_s, P(k), σ(R) ─────────────────────────────────────────────────────────────────────────────────────────────────

_A_S = {}


def power_spectrum_amplitude(c, old=False):
    """A_s = σ₈²/σ²_raw(8), NaN when the integral is not positive and finite; filled once per record (D11)."""
    key = (tuple(c), old)
    if key not in _A_S:
        try:
            raw = sigma2_unnormalized_101(8.0, c) if old else sigma2_unnormalized(8.0, c)
            value = c.sigma_8 * c.sigma_8 / raw if raw > 0.0 and math.isfinite(raw) else math.nan
            value = value if math.isfinite(value) else math.nan
        except N.BrahmandaError:
            value = math.nan
        if len(_A_S) > 256:
            _A_S.clear()
        _A_S[key] = value
    return _A_S[key]


def linear_power_spectrum(k, z, c, old=False):
    N.require_finite(k, "linear_power_spectrum")
    MB.require_redshift(z, "linear_power_spectrum", "linear_power_spectrum: z must be > -1")
    if k <= 0.0:
        raise N.invalid_structure("linear_power_spectrum: k must be positive")
    require_matter(c)
    a_s = power_spectrum_amplitude(c, old)
    t = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb).transfer(k)
    d = MB.growth_w_norm(z, c, old)
    return N.ensure_finite(a_s * N.powf(k, c.n_s) * t * t * d * d, "linear_power_spectrum")


def sigma_r_filter(r, z, c, filter_=MC.TOPHAT, old=False):
    N.require_finite(r, "sigma_r_filter")
    MB.require_redshift(z, "sigma_r_filter", "sigma_r_filter: z must be > -1")
    if r <= 0.0:
        raise N.invalid_structure("sigma_r_filter: radius must be positive")
    if filter_ not in (MC.TOPHAT, MC.GAUSSIAN, MC.SHARP_K):
        # A number that is no FilterFunction, which the port's integer can be and 1.0.1's enum cannot (ADR 003 row 6).
        raise N.invalid_structure("sigma_r_filter: filter must be TopHat, Gaussian or SharpK")
    if not old:
        _n_s_ok(c, "sigma_r_filter", filter_ == MC.TOPHAT)
    a_s = power_spectrum_amplitude(c, old)
    raw = sigma2_unnormalized_101(r, c, filter_) if old else sigma2_unnormalized(r, c, filter_)
    d = MB.growth_w_norm(z, c, old)
    return N.ensure_finite(N.sqrt(a_s * raw) * d, "sigma_r_filter")


def sigma_r(r, z, c, old=False):
    return sigma_r_filter(r, z, c, MC.TOPHAT, old)


def sigma_and_log_slope(r, z, c, old=False):
    """(σ(R, z), d ln σ/d ln R) for the top hat."""
    N.require_finite(r, "sigma_and_log_slope")
    MB.require_redshift(z, "sigma_and_log_slope", "sigma_r: z must be > -1")
    if r <= 0.0:
        raise N.invalid_structure("sigma_r: radius must be positive")
    if not old:
        _n_s_ok(c, "sigma_r")
    a_s = power_spectrum_amplitude(c, old)
    if old:
        raw = sigma2_unnormalized_101(r, c)
        tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
        n_s = c.n_s

        def f(u):
            k = N.exp(u)
            x = k * r
            return 2.0 * delta2_raw_k(k, u, n_s, tf) * MC.window_101(MC.TOPHAT, x) * MC.tophat_window_deriv_101(x) * x
        draw = _integrate_lnk_101(f, LN_K_MIN, N.ln(KR_MAX / r), "sigma_r slope")
        d = MB.growth_w_norm(z, c, True)
    else:
        raw = sigma2_unnormalized(r, c)
        draw = dsigma2_dlnr_unnormalized(r, c)
        d = MB.growth_w_norm(z, c)
    sigma = N.ensure_finite(N.sqrt(a_s * raw) * d, "sigma_r")
    slope = N.ensure_finite(0.5 * draw / raw, "sigma_r slope")
    return sigma, slope


# ── Halofit (Smith et al. 2003) ─────────────────────────────────────────────────────────────────────────────────────

MOMENT_LO = -22.0               # the Gaussian moments' panels start at ln k = MOMENT_LO; below it, the closed leading term (M6)
MOMENT_LO_STEEP = -30.0         # and at this for an n_s below STEEP_BELOW
MOMENT_WIDTH = 0.5              # each this wide, all exact in binary64, so that every radius shares its nodes with every other
MOMENT_Y = 7.5                  # up to the first panel's end past y = kR = 7.5, where y⁴ e^(−y²) is below 1e-21 (P4)
GL5_NODES = (-0.906179845938664, -0.5384693101056831, 0.0, 0.5384693101056831, 0.906179845938664)
GL5_WEIGHTS = (0.2369268850561891, 0.47862867049936647, 0.5688888888888889, 0.47862867049936647, 0.2369268850561891)


def moment_lo(n_s, tf):
    """ln k where the panels start: MOMENT_LO, and no higher than k_lo's share of the turnover (R34), at a multiple of the width."""
    steep = n_s < STEEP_BELOW
    lo = MOMENT_LO_STEEP if steep else MOMENT_LO
    turn = N.ln((STEEP_K_LO_TURN if steep else K_LO_TURN) * (tf.omega_m_h / tf.theta2))
    return MOMENT_WIDTH * float(math.floor(turn / MOMENT_WIDTH)) if turn < lo else lo


class Moments:
    """(S₀, S₁, S₂)(R), S_p = A ∫ Δ²(k) y^(2p) e^(−y²) d ln k: the whole integral by hisab's rule on panels that no radius moves, so that Δ²
    is worked out once a node, as in 1.0.1's fixed table (`old`), and e^(−y²) once a node and radius (M6)."""

    def __init__(self, c, amplitude, old=False):
        self.tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
        self.n_s, self.amplitude, self.old, self.table = c.n_s, amplitude, old, {}
        self.lo = None if old else moment_lo(self.n_s, self.tf)
        if old:
            lo, hi = -5.0 * LN_10, 4.0 * LN_10
            panels = int(round((hi - lo) / 0.1))
            half = 0.5 * (hi - lo) / float(panels)
            self.nodes = []
            for p in range(panels):
                mid = lo + float(2 * p + 1) * half
                for x, w in zip(GL5_NODES, GL5_WEIGHTS):
                    u = mid + half * x
                    k = N.exp(u)
                    self.nodes.append((k * k, w * half * amplitude * delta2_raw(u, self.n_s, self.tf)))

    def at(self, r):
        if self.old:
            r2 = r * r
            s0 = s1 = s2 = 0.0
            for k2, wd in self.nodes:
                y2 = k2 * r2
                if y2 > 700.0:
                    break
                g = wd * N.exp(-y2)
                s0 += g
                s1 += g * y2
                s2 += g * y2 * y2
            return s0, s1, s2
        lo = self.lo
        panels = int(N.ceil((N.ln(MOMENT_Y / r) - lo) / MOMENT_WIDTH))
        r2, u_hi, seen = r * r, lo + float(panels) * MOMENT_WIDTH, {}

        def g(u):
            if u not in self.table:
                k = N.exp(u)
                self.table[u] = (k * k, delta2_raw(u, self.n_s, self.tf))
            k2, d2 = self.table[u]
            y2 = k2 * r2
            seen[u] = (d2 * N.exp(-y2), y2)
            return seen[u]
        weights = (lambda u: g(u)[0], lambda u: seen[u][0] * seen[u][1], lambda u: seen[u][0] * seen[u][1] * seen[u][1])
        head = delta2_raw(lo, self.n_s, self.tf) / (3.0 + self.n_s)   # S₁'s and S₂'s are 1e-19 of their own and less
        s0, s1, s2 = (gauss_legendre(f, lo, u_hi, panels) for f in weights)
        return self.amplitude * (head + s0), self.amplitude * s1, self.amplitude * s2


def nonlinear_scale(moments, old=False):
    """σ_G(R_nl) = 1 by 1.0.1's safeguarded Newton in ln R. Its stop at |ln σ²| < 1e-12 or a bracket of 1e-12 leaves R_nl good to
    about 1e-12; the port takes one Newton step more from there (port plan §3.3), and the moments at that point."""
    lo, hi = -2.0 * LN_10, 3.5 * LN_10

    def ln_s2(x):
        s0, s1, s2 = moments.at(N.exp(x))
        return N.ln(s0), s0, s1, s2
    if ln_s2(lo)[0] <= 0.0:
        return None
    if ln_s2(hi)[0] >= 0.0:
        raise N.computation("halofit_nl", "σ(R) > 1 at R = 10^3.5 Mpc/h; amplitude out of range")
    x = 0.5 * (lo + hi)
    for _ in range(100):
        f, s0, s1, s2 = ln_s2(x)
        if f > 0.0:
            lo = x
        else:
            hi = x
        df = N.div(-2.0 * s1, s0)
        if abs(f) < 1e-12 or hi - lo < 1e-12:
            if not old:
                newton = x - N.div(f, df)
                if df < 0.0 and lo <= newton <= hi:
                    x = newton
                    f, s0, s1, s2 = ln_s2(x)
            ratio = N.div(2.0 * s1, s0)
            return N.exp(x), -3.0 + ratio, ratio * ratio + N.div(4.0 * (s1 - s2), s0)
        newton = x - N.div(f, df)
        x = newton if df < 0.0 and lo < newton < hi else 0.5 * (lo + hi)
    raise N.not_converged(100, "halofit_nl: σ_G(R_nl) = 1 root")


def halofit_nl(k, z, c, old=False):
    N.require_finite(k, "halofit_nl")
    MB.require_redshift(z, "halofit_nl", "halofit_nl: z must be > -1")
    if k <= 0.0:
        raise N.invalid_structure("halofit_nl: k must be positive")
    require_matter(c)
    d = MB.growth_w_norm(z, c, old)
    amplitude = power_spectrum_amplitude(c, old) * d * d
    if not math.isfinite(amplitude):
        raise N.computation("halofit_nl", "power spectrum amplitude is not finite")
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    delta2_lin = amplitude * delta2_raw(N.ln(k), c.n_s, tf)
    found = nonlinear_scale(Moments(c, amplitude, old), old)
    if found is None:
        return N.ensure_finite(delta2_lin, "halofit_nl")
    r_nl, n, cc = found
    n2 = n * n
    a_n = N.powf(10.0, 1.4861 + 1.8369 * n + 1.6762 * n2 + 0.7940 * n * n2 + 0.1670 * n2 * n2 - 0.6206 * cc)
    b_n = N.powf(10.0, 0.9463 + 0.9466 * n + 0.3084 * n2 - 0.9400 * cc)
    c_n = N.powf(10.0, -0.2807 + 0.6669 * n + 0.3214 * n2 - 0.0793 * cc)
    gamma_n = 0.8649 + 0.2989 * n + 0.1631 * cc
    alpha_n = 1.3884 + 0.3700 * n - 0.1452 * n2
    beta_n = 0.8291 + 0.9854 * n + 0.3401 * n2
    mu_n = N.powf(10.0, -3.5442 + 0.1908 * n)
    nu_n = N.powf(10.0, 0.9589 + 1.2857 * n)
    e2 = MB.e2_of_z(z, c)
    om = N.div(c.omega_m * N.powi(1.0 + z, 3), e2)
    ov = N.div(c.omega_lambda * MB.de_density_ratio(z, c), e2)
    if abs(1.0 - om) > 0.01:
        frac = ov / (1.0 - om)
        mix = lambda flat, open_: frac * N.powf(om, flat) + (1.0 - frac) * N.powf(om, open_)  # noqa: E731
        f1, f2, f3 = mix(-0.0307, -0.0732), mix(-0.0585, -0.1423), mix(0.0743, 0.0725)
    else:
        f1 = f2 = f3 = 1.0
    y = k * r_nl
    f_y = y / 4.0 + y * y / 8.0
    delta2_q = N.div(delta2_lin * N.powf(1.0 + delta2_lin, beta_n), 1.0 + alpha_n * delta2_lin) * N.exp(-f_y)
    delta2_hp = N.div(a_n * N.powf(y, 3.0 * f1), 1.0 + b_n * N.powf(y, f2) + N.powf(f3 * c_n * y, 3.0 - gamma_n))
    delta2_h = N.div(delta2_hp, 1.0 + N.div(mu_n, y) + N.div(nu_n, y * y))
    return N.ensure_finite(delta2_q + delta2_h, "halofit_nl")


# ── Limber's C_l (R12) ──────────────────────────────────────────────────────────────────────────────────────────────

LIMBER_NEAR = 2.0 ** -10        # R28: the march down in z ends at a panel that adds nothing, and not above this z


NO_LIMBER = "the growth fit has a pole below z_max"


def angular_power_spectrum_limber(l, z_max, c, old=False):
    """C_l = (1/χ_max²) ∫₀^χ_max P_lin(k = (l + ½)/χ, z(χ))/χ² dχ. R12: 1.0.1 used 100 Simpson panels over t = √(z/z_max) with χ carried from
    node to node (2.3e-5 at l = 1). The port marches down over s = ln(z_max/z), in which the integrand falls as e^(−(3 − n_s)s) ln²k in the
    end, by the distances' panels: to the first that does not change the sum, once there is one (from z_max ≈ 1e70 up D² underflows at the
    first nodes), each node's χ by the distances' own march (M6; P4's graded mesh over t fails for n_s near 3, and where E² dips). D² has a
    double pole where the growth fit's denominator G comes down to 0, in some closed universes that all but stopped expanding: the integral
    then diverges, and is refused. The march sees a pole coming by the bend of ln G besides that of ln E² (R27). From n_s ≈ 2.83 up, k^n_s
    overflows before the sum has settled, a refusal too.
    T/(χ χ_max) comes in twice, and A_s at the end, so that the integrand has C_l/A_s's own size: T² or P alone underflows, for a large n_s or
    a z_max below 1e-60, and an A_s that is 0 would leave no sum to end the march. Where T(k) itself comes to 0, its k² having
    overflowed, for a z_max under some 1e-140, C_l is refused."""
    N.require_finite(z_max, "angular_power_spectrum_limber")
    if l <= 0:
        raise N.invalid_structure("angular_power_spectrum_limber: l must be > 0")
    if l > 0xFFFFFFFF:                                               # 1.0.1's l is a u32 (ADR 003 row 7)
        raise N.invalid_structure("angular_power_spectrum_limber: l must be below 2^32")
    if z_max <= 0.0:
        raise N.invalid_structure("angular_power_spectrum_limber: z_max must be positive")
    require_matter(c)
    if old:
        return _limber_101(l, z_max, c)
    c_over_h0 = MB.C_KM_S / (100.0 * c.h)
    a_s = power_spectrum_amplitude(c)
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    h3 = N.powi(c.h, 3)
    g0 = MB.growth_den(*MB.matter_shares(0.0, c))
    l_half = float(l) + 0.5
    chi_of = lambda z: c_over_h0 * MB._chi_integral(z, c, False)  # noqa: E731
    chi_max = chi_of(z_max)
    trouble = [""]

    def f(s):
        z = z_max * N.exp(-s)
        g = MB.growth_den(*MB.matter_shares(z, c))
        if g <= 0.0 or g0 <= 0.0:
            trouble[0] = NO_LIMBER
            return math.nan
        d = N.div(g0, g) / (1.0 + z)
        chi = chi_of(z)
        k_h = N.div(N.div(l_half, chi), c.h)
        fall = tf.transfer(k_h)
        if fall == 0.0:
            trouble[0] = "T(k) underflows for so small a z_max"
            return math.nan
        t = N.div(N.div(fall, chi), chi_max)
        p = N.div(N.powf(k_h, c.n_s) * t * t * d * d, h3)
        return N.div(p * c_over_h0 * z, N.sqrt(MB.e2_of_z(z, c)))
    total = s = 0.0
    if not math.isfinite(a_s):
        return N.ensure_finite(a_s, "angular_power_spectrum_limber")
    for _ in range(MB.MARCH_PANELS):
        z = z_max * N.exp(-s)
        a = 1.0 / (1.0 + z)
        w = MB.march_width(a, z * a, c, MB.MARCH_CAP)
        if w <= 0.0 or MB.no_growth_at(z, c):
            raise N.computation("angular_power_spectrum_limber", NO_LIMBER)
        hi = s + min(w, MB.halved(*MB.growth_bend(z, c), z * a, MB.MARCH_CAP))
        new = total + gauss_legendre(f, s, hi, 1)
        if trouble[0]:
            raise N.computation("angular_power_spectrum_limber", trouble[0])
        if (new == total and total != 0.0 and z < LIMBER_NEAR) or not math.isfinite(new):       # dark energy of w₀ = 50 falls by itself
            return N.ensure_finite(new * a_s, "angular_power_spectrum_limber")                   # and then comes back
        total, s = new, hi
    return N.ensure_finite(N.NAN, "angular_power_spectrum_limber")


def _limber_101(l, z_max, c):
    n = 100
    n_nodes = 2 * n + 1
    half = 1.0 / float(2 * n)
    c_over_h0 = MB.C_KM_S / (100.0 * c.h)
    dchi_dt = lambda t: c_over_h0 * 2.0 * z_max * t / N.sqrt(MB.e2_of_z(z_max * t * t, c))  # noqa: E731
    a_s = power_spectrum_amplitude(c, True)
    tf = EhNoWiggle(c.omega_m, c.omega_b, c.h, c.t_cmb)
    h3 = N.powi(c.h, 3)
    g0 = MB.growth_w_unnorm_101(0.0, c)
    l_half = float(l) + 0.5
    chi, deriv_prev, total = 0.0, dchi_dt(0.0), 0.0
    for j in range(1, n_nodes):
        t = float(j) * half
        deriv = dchi_dt(t)
        chi += half / 6.0 * (deriv_prev + 4.0 * dchi_dt(t - 0.5 * half) + deriv)
        deriv_prev = deriv
        k_h = l_half / chi / c.h
        z = z_max * t * t
        tk = tf.transfer(k_h)
        d = MB.growth_w_unnorm_101(z, c) / g0
        p_mpc3 = a_s * N.powf(k_h, c.n_s) * tk * tk * d * d / h3
        integrand = p_mpc3 / (chi * chi) * deriv
        weight = 1.0 if j == n_nodes - 1 else (4.0 if j % 2 == 1 else 2.0)
        total += weight * integrand
    integral = total * (2.0 * half) / 6.0
    return N.ensure_finite(integral / (chi * chi), "angular_power_spectrum_limber")
